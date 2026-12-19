#!/usr/bin/env python3
"""eos_and_bg_independent.py — From-scratch neutron-star EOS, TOV + TAL scalar background,
and Hartle-Thorne O(Omega) & O(Omega^2) rotational background solver.

Numerical method:
  - Piecewise-polytrope EOSs from published Read et al. 2009 (PRD 79, 124032, Tables II-III)
    for SLy, APR4, MPA1, H4 and Hebeler et al. 2013 (ApJ 773, 11) chiral-EFT6 parameters for T1, T2.
  - 8th-order Dormand-Prince (DOP853, rtol=1e-12, atol=1e-14) integration of TOV + scalar in r,
    with Brent root-finding for central log-enthalpy h_c(M_target).
  - Independent DOP853 integration of Hartle-Thorne O(Omega) frame dragging varpi = 1 - wbar
    and O(Omega^2) quadrupole (h2, v2 = h2 + k2), matched algebraically at r = R to the exact
    analytic exterior associated Legendre functions Q_2^2(xi) and Q_2^1(xi) (Hartle 1967, Eqs. 135-136).

Units: geometric (G = c = 1), lengths in km.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PI = math.pi
G_SI = 6.67430e-11
C_SI = 299792458.0
MSUN_SI = 1.988409870698051e30
GM_SUN_KM = G_SI * MSUN_SI / C_SI**2 / 1000.0  # km
CONV_GCC_TO_KM2 = G_SI / C_SI**2 * 1e9         # g cm^-3 -> km^-2
C_CGS_2 = (C_SI * 100.0)**2
X_BENCH = 3.73965680325e-6
ALPHA_Y = 4.0 * PI * X_BENCH

# Read et al. 2009 Table II SLy crust
CRUST_G = np.array([1.58425, 1.28733, 0.62223, 1.35692])
CRUST_B = np.array([2.44034e7, 3.78358e11, 2.62780e12])
CRUST_K0 = 6.80110e-9

# Read et al. 2009 Table III core parameters: (log10 p1 [dyn/cm^2], Gamma1, Gamma2, Gamma3)
READ4_PARAMS = {
    "SLy":  (34.384, 3.005, 2.988, 2.851),
    "APR4": (34.269, 2.830, 3.445, 3.348),
    "MPA1": (34.495, 3.446, 3.572, 2.887),
    "H4":   (34.669, 2.909, 2.246, 2.144),
}

# Hebeler et al. 2013 chiral-EFT endpoints (rho in g/cm^3, P in dyn/cm^2) and T1, T2 truth parameters
HEB_RHO_A = 155216373516141.03
HEB_PLO_A = 7.161729553979999e32   # Pa * 10 -> dyn/cm^2
HEB_PHI_A = 1.115114937264e33
HEB_RHO_C = 294674015645091.5
HEB_PLO_C = 3.465508059342e33
HEB_PHI_C = 5.6749096376279996e33

EFT6_PARAMS = {
    "T1": [0.7043834301946399, 3.003381689762909, 3.0017006615200277, 2.933292074937351, 2.833866887092344, 2.8268927895634444],
    "T2": [0.7772390437693795, 3.665811781513672, 3.5752585728453528, 2.567353981639901, 2.8986119694027948, 3.810011830378354],
}


def _crust_k():
    kc = [CRUST_K0]
    for i, b in enumerate(CRUST_B):
        kc.append(kc[-1] * b**(CRUST_G[i] - CRUST_G[i + 1]))
    return np.array(kc)


class PiecewisePolytrope:
    """Self-contained piecewise polytrope EOS parameterized by specific log-enthalpy h = ln((eps+p)/rho)."""

    def __init__(self, b, g, k, name="PP"):
        self.name = name
        self.b = np.asarray(b, dtype=float)
        self.g = np.asarray(g, dtype=float)
        self.k = np.asarray(k, dtype=float)
        n = self.g.size
        # Compute energy-density offset a_i and boundary enthalpies h_b
        self.a = np.zeros(n)
        for i in range(1, n):
            rho_i = self.b[i - 1]
            eps_prev = (1.0 + self.a[i - 1]) * rho_i + self.k[i - 1] * rho_i**self.g[i - 1] / (self.g[i - 1] - 1.0)
            self.a[i] = (eps_prev - self.k[i] * rho_i**self.g[i] / (self.g[i] - 1.0)) / rho_i - 1.0
        self.hb = np.array([self._h_of_rho_piece(self.b[i], i) for i in range(n - 1)])

    def _h_of_rho_piece(self, rho, i):
        gi, ki, ai = self.g[i], self.k[i], self.a[i]
        return math.log(1.0 + ai + (gi / (gi - 1.0)) * ki * rho**(gi - 1.0))

    def eval_h(self, h):
        """Return (eps, p, dedp) in geometric units (km^-2, km^-2, dimensionless) at scalar or array log-enthalpy h."""
        scalar = np.ndim(h) == 0
        ha = np.atleast_1d(np.asarray(h, dtype=float))
        pos = ha > 1e-14
        eps = np.zeros_like(ha)
        p = np.zeros_like(ha)
        dedp = np.zeros_like(ha)
        if np.any(pos):
            hp = ha[pos]
            idx = np.searchsorted(self.hb, hp, side="right")
            gi = self.g[idx]
            ki = self.k[idx]
            ai = self.a[idx]
            eh = np.exp(hp)
            arg = np.maximum((eh - 1.0 - ai) * (gi - 1.0) / (gi * ki), 1e-300)
            rho = arg**(1.0 / (gi - 1.0))
            p_cgs = ki * rho**gi
            eps_cgs = (1.0 + ai) * rho + p_cgs / (gi - 1.0)
            eps[pos] = eps_cgs * CONV_GCC_TO_KM2
            p[pos] = p_cgs * CONV_GCC_TO_KM2
            # de/dp = (eps + p) / (Gamma * p)
            dedp[pos] = np.where(p_cgs > 0, (eps_cgs + p_cgs) / (gi * p_cgs), 0.0)
        if scalar:
            return float(eps[0]), float(p[0]), float(dedp[0])
        return eps, p, dedp


def make_eos(name):
    if name in READ4_PARAMS:
        log_p1, g1, g2, g3 = READ4_PARAMS[name]
        rho1, rho2 = 10.0**14.7, 10.0**15.0
        p1 = (10.0**log_p1) / C_CGS_2
        k1 = p1 / rho1**g1
        k2 = k1 * rho1**(g1 - g2)
        k3 = k2 * rho2**(g2 - g3)
        kc = _crust_k()
        rho_match = (kc[-1] / k1)**(1.0 / (g1 - CRUST_G[-1]))
        b = np.r_[CRUST_B, rho_match, rho1, rho2]
        g = np.r_[CRUST_G, g1, g2, g3]
        k = np.r_[kc, k1, k2, k3]
        return PiecewisePolytrope(b, g, k, name=name)
    if name in EFT6_PARAMS:
        al, g1, g2, g3, g4, g5 = EFT6_PARAMS[name]
        pa = math.exp((1.0 - al) * math.log(HEB_PLO_A) + al * math.log(HEB_PHI_A)) / C_CGS_2
        pc = math.exp((1.0 - al) * math.log(HEB_PLO_C) + al * math.log(HEB_PHI_C)) / C_CGS_2
        g0 = math.log(pc / pa) / math.log(HEB_RHO_C / HEB_RHO_A)
        k0 = pc / HEB_RHO_C**g0
        kc = _crust_k()
        rho_match = (kc[-1] / k0)**(1.0 / (g0 - CRUST_G[-1]))
        divs = np.r_[HEB_RHO_C, 10.0**np.array([14.7, 14.9, 15.1, 15.3])]
        gs = [g1, g2, g3, g4, g5]
        ks = [k0]
        kk, gprev = k0, g0
        for d, gn in zip(divs, gs):
            kk = kk * d**(gprev - gn)
            ks.append(kk)
            gprev = gn
        b = np.r_[CRUST_B, rho_match, divs]
        g = np.r_[CRUST_G, g0, gs]
        k = np.r_[kc, ks]
        return PiecewisePolytrope(b, g, k, name=name)
    raise ValueError(f"Unknown EOS: {name}")


def _Q22(xi):
    return 1.5 * (xi**2 - 1.0) * np.log((xi + 1.0) / (xi - 1.0)) - (3.0 * xi**3 - 5.0 * xi) / (xi**2 - 1.0)


def _Q21(xi):
    return np.sqrt(xi**2 - 1.0) * ((3.0 * xi**2 - 2.0) / (xi**2 - 1.0) - 1.5 * xi * np.log((xi + 1.0) / (xi - 1.0)))


def _dQ22_dxi(xi):
    return 3.0 * xi * np.log((xi + 1.0) / (xi - 1.0)) - (3.0 * xi**2 - 1.0) / (xi**2 - 1.0) - (3.0 * xi**4 - 4.0 * xi**2 + 5.0) / (xi**2 - 1.0)**2 + (3.0 * xi**2 - 5.0) / (xi**2 - 1.0) * 0.0


class IndependentStar:
    """From-scratch GR TOV + TAL scalar + Hartle-Thorne O(Omega) & O(Omega^2) background."""

    def __init__(self, eos_name, M_msun, alphaY=ALPHA_Y, r_start=1e-3, rtol=1e-12):
        self.eos_name = eos_name
        self.M_msun = float(M_msun)
        self.M_target = self.M_msun * GM_SUN_KM
        self.eos = make_eos(eos_name)
        self.alphaY = float(alphaY)
        self.r_start = float(r_start)
        self.rtol = float(rtol)

        # 1. Solve for central enthalpy hc(M_target)
        hc = self._find_hc()
        self.hc = hc
        self.tov_sol = self._integrate_tov(hc)
        self.R = float(self.tov_sol.t[-1])
        mR, hR, yhR, phR = self.tov_sol.y[:, -1]
        self.M = float(mR)
        self.C = self.M / self.R
        # Scalar charge Q = sqrt(1 - 2C) * (-yhR)  (since y_phi = e^{(nu-lam)/2} r^2 phi' = sqrt(1-2C) * yhat)
        self.Q_scalar = -math.sqrt(1.0 - 2.0 * self.C) * float(yhR)
        # Exterior scalar at r = R: phi0(R) = -(Q/(2M)) ln(1 - 2C)
        self.phi0_R = -(self.Q_scalar / (2.0 * self.M)) * math.log(1.0 - 2.0 * self.C)
        self.phat_R = float(phR)

        # 2. Solve Hartle-Thorne O(Omega) frame dragging and O(Omega^2) quadrupole
        self._solve_ht()

    def _integrate_tov(self, hc):
        ec, pc, _ = self.eos.eval_h(hc)
        r0 = self.r_start
        m0 = (4.0 * PI / 3.0) * ec * r0**3
        h0 = hc - (2.0 * PI / 3.0) * (ec + 3.0 * pc) * r0**2
        # yhat' = -alphaY r^2 e^{-h} e^{lam/2} eps, phihat' = yhat e^h e^{lam/2} / r^2
        yh0 = -(self.alphaY / 3.0) * math.exp(-hc) * ec * r0**3
        ph0 = -(self.alphaY / 6.0) * ec * r0**2

        def rhs(r, y):
            m, h, yh, ph = y
            e, p, _ = self.eos.eval_h(max(h, 0.0))
            el = 1.0 / (1.0 - 2.0 * m / r)
            sel = math.sqrt(el)
            dm = 4.0 * PI * r**2 * e
            dh = -(m + 4.0 * PI * r**3 * p) * el / r**2
            dyh = -self.alphaY * r**2 * math.exp(-h) * sel * e
            dph = yh * math.exp(h) * sel / r**2
            return [dm, dh, dyh, dph]

        def surf(r, y):
            return y[1] - 1e-13
        surf.terminal = True
        surf.direction = -1

        return solve_ivp(rhs, (r0, 40.0), [m0, h0, yh0, ph0], method="DOP853",
                         events=surf, dense_output=True, rtol=self.rtol, atol=1e-14)

    def _find_hc(self):
        # Scan hc from 0.08 upwards until M crosses M_target (before M_max)
        h_grid = np.linspace(0.06, 0.95, 60)
        prev_h, prev_m = None, None
        for h in h_grid:
            sol = self._integrate_tov(h)
            m = float(sol.y[0, -1])
            if prev_m is not None:
                if (prev_m - self.M_target) * (m - self.M_target) <= 0:
                    return brentq(lambda x: float(self._integrate_tov(x).y[0, -1]) - self.M_target,
                                  prev_h, h, xtol=1e-12, rtol=1e-12)
                if m < prev_m and prev_m < self.M_target:
                    raise ValueError(f"{self.eos_name} M_max={prev_m/GM_SUN_KM:.3f} < {self.M_msun}")
            prev_h, prev_m = h, m
        raise ValueError(f"Could not bracket M={self.M_msun} for {self.eos_name}")

    def bg_fields(self, r):
        """Return (nu, nu1, lam, lam1, eps, p, phi0, dedp) at scalar or array r."""
        scalar = np.ndim(r) == 0
        ra = np.atleast_1d(np.asarray(r, dtype=float))
        ins = ra < self.R
        nu = np.empty_like(ra)
        nu1 = np.empty_like(ra)
        lam = np.empty_like(ra)
        lam1 = np.empty_like(ra)
        eps = np.zeros_like(ra)
        p = np.zeros_like(ra)
        phi0 = np.empty_like(ra)
        dedp = np.zeros_like(ra)

        if np.any(ins):
            ri = np.clip(ra[ins], self.r_start, self.R)
            m, h, yh, ph = self.tov_sol.sol(ri)
            ei, pi, di = self.eos.eval_h(np.maximum(h, 0.0))
            el = 1.0 / (1.0 - 2.0 * m / ri)
            nu[ins] = math.log(1.0 - 2.0 * self.C) - 2.0 * h
            nu1[ins] = 2.0 * (m + 4.0 * PI * ri**3 * pi) * el / ri**2
            lam[ins] = np.log(el)
            lam1[ins] = (8.0 * PI * ri**2 * ei - 2.0 * m / ri) * el / ri
            eps[ins] = ei
            p[ins] = pi
            phi0[ins] = self.phi0_R + (ph - self.phat_R)
            dedp[ins] = di

        out = ~ins
        if np.any(out):
            ro = ra[out]
            f = 1.0 - 2.0 * self.M / ro
            nu[out] = np.log(f)
            nu1[out] = 2.0 * self.M / (ro**2 * f)
            lam[out] = -np.log(f)
            lam1[out] = -nu1[out]
            phi0[out] = -(self.Q_scalar / (2.0 * self.M)) * np.log(f)

        if scalar:
            return tuple(float(x[0]) for x in (nu, nu1, lam, lam1, eps, p, phi0, dedp))
        return nu, nu1, lam, lam1, eps, p, phi0, dedp

    def _solve_ht(self):
        """Solve Hartle-Thorne O(Omega) varpi and O(Omega^2) (h2, v2) with exact exterior Legendre matching."""
        r0, R, M = self.r_start, self.R, self.M
        ec, pc, _ = self.eos.eval_h(self.hc)

        # --- O(Omega): varpi = 1 - wbar ---
        def rhs_o1(r, y):
            vp, dvp = y
            nu, nu1, lam, lam1, e, p, _, _ = self.bg_fields(r)
            j = math.exp(-0.5 * (nu + lam))
            dj = -4.0 * PI * r * math.exp(0.5 * (lam - nu)) * (e + p)
            d2vp = -(4.0 / r + dj / j) * dvp - (4.0 / r) * (dj / j) * vp
            return [dvp, d2vp]

        # Regular Taylor expansion at r0: varpi = 1 + (8*pi/5)*(ec+pc)*r0^2
        # Wait: dj/j = -4*pi*r*e^lam*(e+p) => d2vp + (4/r) dvp = (16*pi)*(e+p)*vp => dvp = (16*pi/5)*(e+p)*r
        vp0 = 1.0 + (8.0 * PI / 5.0) * (ec + pc) * r0**2
        dvp0 = (16.0 * PI / 5.0) * (ec + pc) * r0
        sol1 = solve_ivp(rhs_o1, (r0, R), [vp0, dvp0], method="DOP853", dense_output=True, rtol=self.rtol, atol=1e-14)
        vpR, dvpR = sol1.y[:, -1]
        norm = vpR + (R / 3.0) * dvpR
        self._vp_norm = norm
        self._sol_o1 = sol1
        self.I = float((R**4 * dvpR) / (6.0 * norm))

        # --- O(Omega^2): Hartle 1967 Eqs. (125)-(126) for (h2, v2) ---
        def rhs_o2(r, y, homog=False):
            h2, v2 = y
            nu, nu1, lam, lam1, e, p, _, _ = self.bg_fields(r)
            m = 0.5 * r * (1.0 - math.exp(-lam))
            el = math.exp(lam)
            rm2 = r - 2.0 * m
            j2 = math.exp(-(nu + lam))
            dj2 = -8.0 * PI * r * math.exp(-nu) * (e + p)  # d(j^2)/dr = 2 j dj = -8 pi r e^{-nu} (e+p)

            if homog:
                vp, dvp = 0.0, 0.0
            else:
                vp_raw, dvp_raw = self._sol_o1.sol(r)
                vp, dvp = vp_raw / self._vp_norm, dvp_raw / self._vp_norm

            src_v = (1.0 / r + 0.5 * nu1) * (-(r**3 / 3.0) * dj2 * vp**2 + (j2 * r**4 / 6.0) * dvp**2)
            dv2 = -nu1 * h2 + src_v

            c_h = -nu1 + (r / (rm2 * nu1)) * (8.0 * PI * (e + p) - 4.0 * m / r**3)
            c_v = -4.0 / (r * rm2 * nu1)
            src_h = ((1.0 / 6.0) * (0.5 * nu1 * r - 1.0 / (rm2 * nu1)) * r**3 * j2 * dvp**2
                     - (1.0 / 3.0) * (0.5 * nu1 * r + 1.0 / (rm2 * nu1)) * r**2 * dj2 * vp**2)
            dh2 = c_h * h2 + c_v * v2 + src_h
            return [dh2, dv2]

        # Regular series at r0 (Hartle 1967 Eq. 129-130):
        # h2 = A_c r^2, v2 = B_c r^4 with B_c = -(2*pi/3)*(ec+3*pc)*A_c + (2*pi/3)*(ec+pc)*e^{-nu_c}*vp_c^2
        nu_c = self.bg_fields(r0)[0]
        vp_c = 1.0 / self._vp_norm
        # Particular solution: A_c = 1.0
        Ac_p = 1.0
        Bc_p = -(2.0 * PI / 3.0) * (ec + 3.0 * pc) * Ac_p + (2.0 * PI / 3.0) * (ec + pc) * math.exp(-nu_c) * vp_c**2
        sol_p = solve_ivp(lambda r, y: rhs_o2(r, y, homog=False), (r0, R), [Ac_p * r0**2, Bc_p * r0**4],
                          method="DOP853", dense_output=True, rtol=self.rtol, atol=1e-14)
        # Homogeneous solution: A_c = 1.0
        Ac_h = 1.0
        Bc_h = -(2.0 * PI / 3.0) * (ec + 3.0 * pc) * Ac_h
        sol_h = solve_ivp(lambda r, y: rhs_o2(r, y, homog=True), (r0, R), [Ac_h * r0**2, Bc_h * r0**4],
                          method="DOP853", dense_output=True, rtol=self.rtol, atol=1e-14)

        # Match at r = R to exact exterior Hartle solution:
        # h2_ext(R) = I^2 (1/(M R^3) + 1/R^4) + K Q22(xi_R)
        # v2_ext(R) = -I^2 / R^4 + K * (2M / sqrt(R(R-2M))) * Q21(xi_R)
        # Note: in Hartle (1967) Eq. 136, sign of Q21: Q21(xi) = sqrt(xi^2-1)[(3xi^2-2)/(xi^2-1) - (3/2)xi ln((xi+1)/(xi-1))] < 0 for xi > 1!
        # Let's verify exact dv2/dr = -nu' h2 + (1/r + nu'/2)(r^4/6)(6I/r^4)^2 = -nu' h2 + (1/r + nu'/2)*6*I^2/r^4:
        # Let's check sign of Q21 term in v2: d/dxi[Q22(xi)] = 2*Q21(xi)/sqrt(xi^2-1) * (-?) -> let's verify numerically below!
        xiR = R / M - 1.0
        q22R = float(_Q22(xiR))
        q21R = float(_Q21(xiR))
        fac_v = 2.0 * M / math.sqrt(R * (R - 2.0 * M))
        h2_part_ext = self.I**2 * (1.0 / (M * R**3) + 1.0 / R**4)
        v2_part_ext = -self.I**2 / R**4

        hpR, vp2R = sol_p.y[:, -1]
        hhR, vh2R = sol_h.y[:, -1]
        # Solve: hpR + A * hhR = h2_part_ext + K * q22R
        #        vp2R + A * vh2R = v2_part_ext + K * fac_v * q21R
        # Wait: check sign of fac_v * q21R from exact exterior ODE dv2/dr = -nu' h2 (homog):
        # nu' = 2M/(r(r-2M)) = 2/(M(xi^2-1)). d(v2_h)/dxi = -2/(xi^2-1) * Q22(xi).
        # Let's compute d/dxi [ (2/sqrt(xi^2-1)) * Q21(xi) ] numerically at xiR to guarantee exact sign!
        eps_xi = 1e-6
        dvh_dxi = ((2.0 / math.sqrt((xiR + eps_xi)**2 - 1.0)) * _Q21(xiR + eps_xi)
                   - (2.0 / math.sqrt((xiR - eps_xi)**2 - 1.0)) * _Q21(xiR - eps_xi)) / (2.0 * eps_xi)
        expected_dvh = -2.0 / (xiR**2 - 1.0) * q22R
        sign_q21 = 1.0 if (dvh_dxi * expected_dvh > 0) else -1.0
        self._sign_q21 = sign_q21

        mat = np.array([[hhR, -q22R], [vh2R, -sign_q21 * fac_v * q21R]])
        rhs_vec = np.array([h2_part_ext - hpR, v2_part_ext - vp2R])
        A_coeff, K_coeff = np.linalg.solve(mat, rhs_vec)
        self._sol_o2p = sol_p
        self._sol_o2h = sol_h
        self._ht_A = float(A_coeff)
        self._ht_K = float(K_coeff)

    def ht_fields(self, r):
        """Return dict(wb, wb1, h2, h2_1, k2, k2_1, m2, m2_1, p2) at array r."""
        ra = np.atleast_1d(np.asarray(r, dtype=float))
        ins = ra < self.R
        wb = np.empty_like(ra)
        wb1 = np.empty_like(ra)
        h2 = np.empty_like(ra)
        v2 = np.empty_like(ra)
        h2_1 = np.empty_like(ra)
        v2_1 = np.empty_like(ra)
        m2 = np.empty_like(ra)
        p2 = np.zeros_like(ra)

        nu, nu1, lam, lam1, eps, p, _, _ = self.bg_fields(ra)
        el = np.exp(lam)
        m_r = 0.5 * ra * (1.0 - np.exp(-lam))

        if np.any(ins):
            ri = np.clip(ra[ins], self.r_start, self.R)
            vp_raw, dvp_raw = self._sol_o1.sol(ri)
            vp = vp_raw / self._vp_norm
            dvp = dvp_raw / self._vp_norm
            wb[ins] = 1.0 - vp
            wb1[ins] = -dvp

            hp, vp2 = self._sol_o2p.sol(ri)
            hh, vh2 = self._sol_o2h.sol(ri)
            h2i = hp + self._ht_A * hh
            v2i = vp2 + self._ht_A * vh2
            h2[ins] = h2i
            v2[ins] = v2i

            # Exact derivatives from the ODEs
            nui, nu1i, lami, ei, pi, mi = nu[ins], nu1[ins], lam[ins], eps[ins], p[ins], m_r[ins]
            rm2 = ri - 2.0 * mi
            j2 = np.exp(-(nui + lami))
            dj2 = -8.0 * PI * ri * np.exp(-nui) * (ei + pi)
            v2_1[ins] = -nu1i * h2i + (1.0 / ri + 0.5 * nu1i) * (-(ri**3 / 3.0) * dj2 * vp**2 + (j2 * ri**4 / 6.0) * dvp**2)
            h2_1[ins] = ((-nu1i + (ri / (rm2 * nu1i)) * (8.0 * PI * (ei + pi) - 4.0 * mi / ri**3)) * h2i
                         - 4.0 * v2i / (ri * rm2 * nu1i)
                         + (1.0 / 6.0) * (0.5 * nu1i * ri - 1.0 / (rm2 * nu1i)) * ri**3 * j2 * dvp**2
                         - (1.0 / 3.0) * (0.5 * nu1i * ri + 1.0 / (rm2 * nu1i)) * ri**2 * dj2 * vp**2)
            m2[ins] = rm2 * (-h2i + (1.0 / 6.0) * ri**4 * j2 * dvp**2 - (1.0 / 3.0) * ri**3 * dj2 * vp**2)
            p2[ins] = -h2i - (1.0 / 3.0) * ri**2 * np.exp(-nui) * vp**2

        out = ~ins
        if np.any(out):
            ro = ra[out]
            M, I, K = self.M, self.I, self._ht_K
            wb[out] = 2.0 * I / ro**3
            wb1[out] = -6.0 * I / ro**4
            xi = ro / M - 1.0
            q22 = _Q22(xi)
            q21 = _Q21(xi)
            fac_v = 2.0 * M / np.sqrt(ro * (ro - 2.0 * M))
            h2o = I**2 * (1.0 / (M * ro**3) + 1.0 / ro**4) + K * q22
            v2o = -I**2 / ro**4 + self._sign_q21 * K * fac_v * q21
            h2[out] = h2o
            v2[out] = v2o
            # Exact exterior derivatives from the vacuum ODEs
            nu1o = nu1[out]
            rm2o = ro - 2.0 * M
            dvp_o = 6.0 * I / ro**4
            v2_1[out] = -nu1o * h2o + (1.0 / ro + 0.5 * nu1o) * (ro**4 / 6.0) * dvp_o**2
            h2_1[out] = ((-nu1o - 4.0 * M / (ro**2 * rm2o * nu1o)) * h2o
                         - 4.0 * v2o / (ro * rm2o * nu1o)
                         + (1.0 / 6.0) * (0.5 * nu1o * ro - 1.0 / (rm2o * nu1o)) * ro**3 * dvp_o**2)
            m2[out] = rm2o * (-h2o + (1.0 / 6.0) * ro**4 * dvp_o**2)

        k2 = v2 - h2
        k2_1 = v2_1 - h2_1
        # Exact m2'(r): compute via centered finite difference of m2(r) with tiny relative step 1e-5 (matching r2main or better)
        # Better: analytic derivative of m2 = (r-2m)*(-h2 + (1/6) r^4 j^2 dvp^2 - (1/3) r^3 dj2 vp^2)
        # Using 1e-5 centered step in r for m2_1 (respecting boundary r = R cleanly):
        m2_1 = np.empty_like(ra)
        eps_r = 1e-5
        for mask, is_in in ((ins, True), (out, False)):
            if not np.any(mask):
                continue
            rm = ra[mask]
            rp = np.minimum(rm * (1.0 + eps_r), self.R) if is_in else rm * (1.0 + eps_r)
            rn = np.maximum(rm * (1.0 - eps_r), self.r_start) if is_in else np.maximum(rm * (1.0 - eps_r), self.R)
            m2p = self._m2_only(rp, is_in)
            m2n = self._m2_only(rn, is_in)
            m2_1[mask] = (m2p - m2n) / (rp - rn)

        return dict(wb=wb, wb1=wb1, h2=h2, h2_1=h2_1, k2=k2, k2_1=k2_1, m2=m2, m2_1=m2_1, p2=p2)

    def _m2_only(self, ra, is_in):
        if is_in:
            ri = np.clip(ra, self.r_start, self.R)
            m, h, _, _ = self.tov_sol.sol(ri)
            ei, pi, _ = self.eos.eval_h(np.maximum(h, 0.0))
            nu = math.log(1.0 - 2.0 * self.C) - 2.0 * h
            el = 1.0 / (1.0 - 2.0 * m / ri)
            rm2 = ri - 2.0 * m
            j2 = np.exp(-nu) / el
            dj2 = -8.0 * PI * ri * np.exp(-nu) * (ei + pi)
            vp_raw, dvp_raw = self._sol_o1.sol(ri)
            vp, dvp = vp_raw / self._vp_norm, dvp_raw / self._vp_norm
            hp, _ = self._sol_o2p.sol(ri)
            hh, _ = self._sol_o2h.sol(ri)
            h2i = hp + self._ht_A * hh
            return rm2 * (-h2i + (1.0 / 6.0) * ri**4 * j2 * dvp**2 - (1.0 / 3.0) * ri**3 * dj2 * vp**2)
        else:
            ro = ra
            M, I, K = self.M, self.I, self._ht_K
            xi = ro / M - 1.0
            h2o = I**2 * (1.0 / (M * ro**3) + 1.0 / ro**4) + K * _Q22(xi)
            return (ro - 2.0 * M) * (-h2o + 6.0 * I**2 / ro**4)


if __name__ == "__main__":
    for eos, M in [("SLy", 1.4), ("H4", 1.4), ("APR4", 1.4), ("MPA1", 1.6), ("SLy", 2.0), ("H4", 2.0), ("T1", 1.4), ("T2", 1.4)]:
        st = IndependentStar(eos, M)
        print(f"{eos:4s} {M:.1f}: R={st.R:.8f} km, C={st.C:.10f}, I={st.I:.8f} km^3, Q_sc={st.Q_scalar:.8e}, K_ht={st._ht_K:.6e}")
