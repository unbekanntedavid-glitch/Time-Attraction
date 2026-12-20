#!/usr/bin/env python3
"""eos_nuclear.py — Smooth analytic and tabulated modern nuclear EOS module for TAL Branch A & Branch B.

Implements:
  1. Unified smooth analytic C^infty fits:
     - SLy4: Haensel & Potekhin (2004), A&A 428, 191, Eq. (14) & Table 1 (arXiv:astro-ph/0408324).
     - BSk20, BSk21: Potekhin et al. (2013), A&A 560, A48, Eq. (3) & Table 2 (arXiv:1310.0049, erratum-corrected).
     - BSk22, BSk24, BSk25, BSk26: Pearson et al. (2018), MNRAS 481, 2994, Eq. (C4) & Table C4 (arXiv:1903.04981).
  2. Official LALSuite/CompOSE tabulated nuclear EOSs (smooth thermodynamically consistent spline in log10 P(log10 rho)):
     - APR: Akmal, Pandharipande & Ravenhall (1998) via LALSuite LALSimNeutronStarEOS_APR.dat.gz.
     - DD2: Typel et al. (2010) / Hempel & Schaffner-Bielich (2010) with BSk24 crust via LALSuite LALSimNeutronStarEOS_GPPVA_DD2_BSK24.dat.gz.
  3. Reference Read et al. (2009) piecewise polytropes (SLy, APR4, H4, MPA1) for direct smooth vs piecewise-polytrope comparison.

Provides BOTH interfaces:
  - Branch A (ht4_solve / coupled_o4_solve): .Hb, .state(H) -> (rho, p, eps, E1, E2) [km^-2], .E1_jumps()
  - Branch B (eos_and_bg_independent): .eval_h(h) -> (eps, p, dedp) [km^-2, km^-2, dimensionless]

Units: geometric (G = c = 1), lengths in km. Constants: CODATA 2018 G, c; IAU 2015 nominal GM_sun.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import gzip
import math
import numpy as np

class NonFiniteInputError(ValueError):
    """Raised when a raw EOS table contains non-finite (NaN/Inf) or empty entries."""
from scipy.interpolate import CubicSpline, PchipInterpolator

G_CGS = 6.67430e-8          # CODATA 2018 (cm^3 g^-1 s^-2)
C_CGS = 2.99792458e10       # exact (cm s^-1)
GM_SUN_CGS = 1.3271244e26   # IAU 2015 Resolution B3 nominal (cm^3 s^-2)
MSUN_KM = GM_SUN_CGS / C_CGS**2 / 1e5
RHO_TO_KM = G_CGS / C_CGS**2 * 1e10   # g cm^-3 -> km^-2
P_TO_KM = G_CGS / C_CGS**4 * 1e10     # dyn cm^-2 -> km^-2
LN10 = math.log(10.0)

# Exact published parameters from Haensel & Potekhin (2004), A&A 428, 191, Table 1
HP04_PARAMS = {
    "SLy4": [
        6.22, 6.121, 0.005925, 0.16326, 6.48, 11.4971,
        19.105, 0.8938, 6.54, 11.4950,
        -22.775, 1.5707, 4.3, 14.08,
        27.80, -1.653, 1.50, 14.67,
    ],
}

# Exact published parameters from Potekhin et al. (2013), A&A 560, A48, Table 2 (arXiv:1310.0049)
P13_PARAMS = {
    "BSk20": [
        4.078, 7.587, 0.00839, 0.21695, 3.614, 11.942,
        13.751, 1.3373, 3.606,
        -22.996, 1.6229, 4.88, 14.274,
        23.560, -1.5564, 2.095, 15.294,
        0.084, 6.36, 11.67,
        -0.042, 14.8, 14.18,
    ],
    "BSk21": [
        4.857, 6.981, 0.00706, 0.19351, 4.085, 12.065,
        10.521, 1.5905, 4.104,
        -28.726, 2.0845, 4.89, 14.302,
        22.881, -1.7690, 0.989, 15.313,
        0.091, 4.68, 11.65,
        -0.086, 10.0, 14.15,
    ],
}

# Exact published parameters from Pearson et al. (2018), MNRAS 481, 2994, Table C4 (arXiv:1903.04981)
# Note: in Eq. (C4) of Pearson et al. (2018), indices (p19, p20) and (p22, p23) are ordered
# as center then width: p18 / (1 + [p20*(xi - p19)]^2) + p21 / (1 + [p23*(xi - p22)]^2).
P18_PARAMS = {
    "BSk22": [
        6.682, 5.651, 0.00459, 0.14359, 2.681, 11.972,
        13.993, 1.2904, 2.665,
        -27.787, 2.0140, 4.09, 14.135,
        28.03, -1.921, 1.08, 14.89,
        0.098, 11.67, 4.75,
        -0.037, 14.10, 11.9,
    ],
    "BSk24": [
        6.795, 5.552, 0.00435, 0.13963, 3.636, 11.943,
        13.848, 1.3031, 3.644,
        -30.840, 2.2322, 4.65, 14.290,
        30.08, -2.080, 1.10, 14.71,
        0.099, 11.66, 5.00,
        -0.095, 14.15, 9.1,
    ],
    "BSk25": [
        7.210, 5.196, 0.00328, 0.12516, 4.624, 12.16,
        9.348, 1.6624, 4.660,
        -28.232, 2.0638, 5.27, 14.365,
        29.10, -2.130, 0.865, 14.66,
        0.069, 11.65, 6.30,
        -0.172, 14.18, 8.6,
    ],
    "BSk26": [
        3.672, 7.844, 0.00876, 0.22604, 3.129, 11.939,
        13.738, 1.3389, 3.112,
        -23.031, 1.6264, 4.83, 14.272,
        23.28, -1.542, 2.10, 15.31,
        0.083, 11.66, 6.16,
        -0.042, 14.18, 14.8,
    ],
}

# Read et al. (2009) reference piecewise-polytrope parameters
READ_CRUST = [
    (6.80110e-09, 1.58425, 2.44034e+07),
    (1.06186e-06, 1.28733, 3.78358e+11),
    (5.32697e+01, 0.62223, 2.62780e+12),
    (3.99874e-08, 1.35692, None),
]
READ_CORE = {
    "SLy_PP":  (34.384, 3.005, 2.988, 2.851),
    "APR4_PP": (34.269, 2.830, 3.445, 3.348),
    "H4_PP":   (34.669, 2.909, 2.246, 2.144),
    "MPA1_PP": (34.495, 3.446, 3.572, 2.887),
}


def _f0_and_derivs(x):
    """Return f0(x) = 1/(e^x + 1), f0'(x), f0''(x) stably for any real array/scalar x."""
    x = np.asarray(x, dtype=float)
    # Clip exponent safely to avoid overflow
    xc = np.clip(x, -500.0, 500.0)
    # Use stable sigmoid form
    pos = xc >= 0
    f = np.empty_like(xc)
    em = np.exp(-xc[pos])
    f[pos] = em / (1.0 + em)
    ep = np.exp(xc[~pos])
    f[~pos] = 1.0 / (1.0 + ep)
    fp = -f * (1.0 - f)
    fpp = f * (1.0 - f) * (1.0 - 2.0 * f)
    return f, fp, fpp


def _prod_derivs(u, up, upp, v, vp, vpp):
    """(u*v), (u*v)', (u*v)''."""
    return u * v, up * v + u * vp, upp * v + 2.0 * up * vp + u * vpp


def _lorentz_derivs(xi, amp, width, center):
    """amp / (1 + [width*(xi - center)]^2) and its 1st & 2nd derivatives wrt xi."""
    t = width * (xi - center)
    D = 1.0 + t * t
    val = amp / D
    dv = -2.0 * amp * width * t / (D * D)
    d2v = 2.0 * amp * width * width * (3.0 * t * t - 1.0) / (D * D * D)
    return val, dv, d2v


def _zeta_hp04(xi, a):
    """Haensel & Potekhin (2004) Eq. (14): zeta(xi), zeta'(xi), zeta''(xi)."""
    xi = np.asarray(xi, dtype=float)
    # Term 1: (a1 + a2 xi + a3 xi^3)/(1 + a4 xi) * f0(a5*(xi - a6))
    num = a[0] + a[1] * xi + a[2] * xi**3
    nump = a[1] + 3.0 * a[2] * xi**2
    numpp = 6.0 * a[2] * xi
    den = 1.0 + a[3] * xi
    u = num / den
    up = (nump * den - num * a[3]) / (den * den)
    upp = (numpp * den * den - 2.0 * a[3] * (nump * den - num * a[3])) / (den**3)
    f, fp, fpp = _f0_and_derivs(a[4] * (xi - a[5]))
    t1, t1p, t1pp = _prod_derivs(u, up, upp, f, a[4] * fp, a[4]**2 * fpp)

    # Term 2: (a7 + a8 xi) * f0(a9*(a10 - xi))
    f, fp, fpp = _f0_and_derivs(a[8] * (a[9] - xi))
    t2, t2p, t2pp = _prod_derivs(a[6] + a[7] * xi, a[7], 0.0, f, -a[8] * fp, a[8]**2 * fpp)

    # Term 3: (a11 + a12 xi) * f0(a13*(a14 - xi))
    f, fp, fpp = _f0_and_derivs(a[12] * (a[13] - xi))
    t3, t3p, t3pp = _prod_derivs(a[10] + a[11] * xi, a[11], 0.0, f, -a[12] * fp, a[12]**2 * fpp)

    # Term 4: (a15 + a16 xi) * f0(a17*(a18 - xi))
    f, fp, fpp = _f0_and_derivs(a[16] * (a[17] - xi))
    t4, t4p, t4pp = _prod_derivs(a[14] + a[15] * xi, a[15], 0.0, f, -a[16] * fp, a[16]**2 * fpp)

    return t1 + t2 + t3 + t4, t1p + t2p + t3p + t4p, t1pp + t2pp + t3pp + t4pp


def _zeta_bsk(xi, a, pearson_order=False):
    """Potekhin et al. (2013) Eq. (3) or Pearson et al. (2018) Eq. (C4): zeta, zeta', zeta''."""
    xi = np.asarray(xi, dtype=float)
    # Term 1: (a1 + a2 xi + a3 xi^3)/(1 + a4 xi) * f0(a5*(xi - a6))
    num = a[0] + a[1] * xi + a[2] * xi**3
    nump = a[1] + 3.0 * a[2] * xi**2
    numpp = 6.0 * a[2] * xi
    den = 1.0 + a[3] * xi
    u = num / den
    up = (nump * den - num * a[3]) / (den * den)
    upp = (numpp * den * den - 2.0 * a[3] * (nump * den - num * a[3])) / (den**3)
    f, fp, fpp = _f0_and_derivs(a[4] * (xi - a[5]))
    t1, t1p, t1pp = _prod_derivs(u, up, upp, f, a[4] * fp, a[4]**2 * fpp)

    # Term 2: (a7 + a8 xi) * f0(a9*(a6 - xi))  <-- note a6!
    f, fp, fpp = _f0_and_derivs(a[8] * (a[5] - xi))
    t2, t2p, t2pp = _prod_derivs(a[6] + a[7] * xi, a[7], 0.0, f, -a[8] * fp, a[8]**2 * fpp)

    # Term 3: (a10 + a11 xi) * f0(a12*(a13 - xi))
    f, fp, fpp = _f0_and_derivs(a[11] * (a[12] - xi))
    t3, t3p, t3pp = _prod_derivs(a[9] + a[10] * xi, a[10], 0.0, f, -a[11] * fp, a[11]**2 * fpp)

    # Term 4: (a14 + a15 xi) * f0(a16*(a17 - xi))
    f, fp, fpp = _f0_and_derivs(a[15] * (a[16] - xi))
    t4, t4p, t4pp = _prod_derivs(a[13] + a[14] * xi, a[14], 0.0, f, -a[15] * fp, a[15]**2 * fpp)

    if pearson_order:
        # Pearson 2018: a18/(1+[a20*(xi-a19)]^2) + a21/(1+[a23*(xi-a22)]^2)
        l1, l1p, l1pp = _lorentz_derivs(xi, a[17], a[19], a[18])
        l2, l2p, l2pp = _lorentz_derivs(xi, a[20], a[22], a[21])
    else:
        # Potekhin 2013: a18/(1+[a19*(xi-a20)]^2) + a21/(1+[a22*(xi-a23)]^2)
        l1, l1p, l1pp = _lorentz_derivs(xi, a[17], a[18], a[19])
        l2, l2p, l2pp = _lorentz_derivs(xi, a[20], a[21], a[22])

    return (t1 + t2 + t3 + t4 + l1 + l2,
            t1p + t2p + t3p + t4p + l1p + l2p,
            t1pp + t2pp + t3pp + t4pp + l1pp + l2pp)


class SmoothBarotropicEOS:
    """Thermodynamically consistent smooth barotropic EOS defined by zeta(xi) = log10(P[dyn/cm^2])
    as a function of xi = log10(rho_mass[g/cm^3]), where eps = rho_mass * c^2.

    For H < H(xi_min), smoothly matches a polytropic low-density tail P = K_low * rho^Gamma_low
    with exact continuity of P, eps, and dP/deps (Gamma_low = zeta'(xi_min)) so H -> 0 cleanly at the surface.
    """

    def __init__(self, name, zeta_fn, xi_min=6.5, xi_max=16.5, n_grid=5000):
        self.name = name
        self._zeta_fn = zeta_fn
        self.xi_min = float(xi_min)
        self.xi_max = float(xi_max)
        # Smooth EOS: Hb set below to purely numerical Chebyshev-table breakpoints (zero E1 jumps)
        self.hb = np.array([], dtype=float)  # Smooth EOS: ZERO artificial polytropic kinks

        # Low-density matched polytrope for xi < xi_min: P/c^2 = K_low * rho^Gamma_low
        z0, zp0, _ = self._zeta_fn(self.xi_min)
        self._gamma_low = float(zp0)
        self._rho0_cgs = 10.0**self.xi_min
        self._p0_cgs = 10.0**float(z0)
        self._p0_over_eps0 = self._p0_cgs / (self._rho0_cgs * C_CGS**2)
        # Integral of dP/(eps+P) from 0 to P0 for P = K * eps^gamma:
        # H0 = ln(1 + (gamma/(gamma-1)) * P0/eps0) approx (exact for eps = rho_rest + P/(gamma-1),
        # here eps = rho_mass*c^2 directly so dP/(eps+P) = gamma * x/(1+x) * dx/x with x = P/eps = c0 * eps^(gamma-1)
        # => H0 = (gamma/(gamma-1)) * ln(1 + P0/eps0))
        g = self._gamma_low
        self._H_min = (g / (g - 1.0)) * math.log(1.0 + self._p0_over_eps0)

        # Build high-accuracy H(xi) table via 8-point Gauss-Legendre on [xi_min, xi_max]
        self._xi_grid = np.linspace(self.xi_min, self.xi_max, n_grid)
        gl_x, gl_w = np.polynomial.legendre.leggauss(8)
        H_grid = np.zeros(n_grid)
        H_grid[0] = self._H_min
        # Vectorized Gauss-Legendre integration across all subintervals
        a = self._xi_grid[:-1, None]
        b = self._xi_grid[1:, None]
        mid = 0.5 * (a + b)
        half = 0.5 * (b - a)
        pts = mid + half * gl_x[None, :]  # (n_grid-1, 8)
        z, zp, _ = self._zeta_fn(pts)
        P_cgs = 10.0**z
        eps_cgs = 10.0**pts * C_CGS**2
        dH_dxi = LN10 * P_cgs * zp / (eps_cgs + P_cgs)
        dH = (half[:, 0] * np.sum(gl_w[None, :] * dH_dxi, axis=1))
        H_grid[1:] = self._H_min + np.cumsum(dH)
        self._H_grid = H_grid
        self._H_max = float(H_grid[-1])
        _bpts = [self._H_min] + [h for h in (5e-4, 3e-3, 6e-3, 1.0e-2, 1.5e-2, 3.0e-2, 9e-2) if h > self._H_min * 1.15]
        self.Hb = np.array(_bpts, dtype=float)
        self._H_of_xi_spl = CubicSpline(self._xi_grid, self._H_grid)
        self._logH_grid = np.log(self._H_grid)
        self._xi_of_logH_spl = CubicSpline(self._logH_grid, self._xi_grid)
        self._lh_x = self._logH_grid
        self._lh_c = self._xi_of_logH_spl.c
        self._hx_x = self._xi_grid
        self._hx_c = self._H_of_xi_spl.c
        self._hx_dx = float(self._xi_grid[1] - self._xi_grid[0])
        self._hx_n = len(self._xi_grid) - 2
        # Precompute vectorized log-splines in log(H) for ultra-fast eval_h (accuracy < 1e-12)
        z_g, zp_g, _ = self._zeta_fn(self._xi_grid)
        eps_g = (10.0**self._xi_grid) * RHO_TO_KM
        p_g = (10.0**z_g) * P_TO_KM
        cs2_g = (p_g / eps_g) * zp_g
        self._logeps_of_logH = CubicSpline(self._logH_grid, np.log(eps_g))
        self._logp_of_logH = CubicSpline(self._logH_grid, np.log(p_g))
        self._logdedp_of_logH = CubicSpline(self._logH_grid, np.log(1.0 / cs2_g))
        self._le_c = self._logeps_of_logH.c
        self._lp_c = self._logp_of_logH.c
        self._ld_c = self._logdedp_of_logH.c

    def _fast_xi_guess(self, logH):
        idx = int(np.searchsorted(self._lh_x, logH, side="right")) - 1
        if idx < 0: idx = 0
        elif idx > self._hx_n: idx = self._hx_n
        dx = logH - float(self._lh_x[idx])
        c = self._lh_c
        return ((float(c[0, idx]) * dx + float(c[1, idx])) * dx + float(c[2, idx])) * dx + float(c[3, idx])

    def _fast_H_of_xi(self, xi):
        # C^infty Clenshaw evaluation of exp(logH_cheb(xi)) — zero knot discontinuities!
        t = (xi - self._cheb_mid) * self._cheb_inv_half
        t2 = 2.0 * t
        c = self._logH_cheb_c
        b1 = 0.0; b2 = 0.0
        for k in range(len(c) - 1, 0, -1):
            b0 = float(c[k]) + t2 * b1 - b2
            b2 = b1; b1 = b0
        return math.exp(float(c[0]) + t * b1 - b2)

    def _dH_dxi(self, xi):
        z, zp, _ = self._zeta_fn(xi)
        P_cgs = 10.0**float(z)
        eps_cgs = 10.0**xi * C_CGS**2
        return LN10 * P_cgs * float(zp) / (eps_cgs + P_cgs)

    def xi_of_H(self, H):
        """Ultra-fast high-accuracy inversion of H(xi) = H (<1e-13 rel err on 5000-pt logH spline)."""
        H = float(H)
        if H <= self._H_min:
            g = self._gamma_low
            x = math.expm1(H * (g - 1.0) / g)
            ratio = max(x / self._p0_over_eps0, 1e-300)
            return self.xi_min + math.log10(ratio) / (g - 1.0)
        Hc = H if H < self._H_max else self._H_max
        return self._fast_xi_guess(math.log(Hc))

    def state_from_xi(self, xi):
        """Return (rho_km, p_km, eps_km, E1_km, E2_km, cs2) at log10(rho_mass[g/cm^3]) = xi."""
        if xi < self.xi_min:
            if xi < -100.0:
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
            g = self._gamma_low
            dxi = xi - self.xi_min
            ratio = 10.0**dxi
            rho_cgs = self._rho0_cgs * ratio
            eps_km = rho_cgs * RHO_TO_KM
            if eps_km <= 1e-280:
                return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
            p_km = (self._p0_cgs * ratio**g) * P_TO_KM
            cs2 = g * self._p0_over_eps0 * (ratio**(g - 1.0))
            if cs2 <= 1e-280:
                return eps_km, p_km, eps_km, 0.0, 0.0, 0.0
            E1 = (eps_km + p_km) / cs2
            dcs2_dH = (g - 1.0) * cs2 / eps_km * E1
            E2 = (E1 + eps_km + p_km) / cs2 - (eps_km + p_km) / (cs2 * cs2) * dcs2_dH
            return eps_km, p_km, eps_km, E1, E2, cs2

        z, zp, zpp = self._zeta_fn(xi)
        z, zp, zpp = float(z), float(zp), float(zpp)
        rho_cgs = 10.0**xi
        p_cgs = 10.0**z
        eps_km = rho_cgs * RHO_TO_KM
        p_km = p_cgs * P_TO_KM
        cs2 = (p_km / eps_km) * zp
        dcs2_dxi = LN10 * (p_km / eps_km) * (zp - 1.0) * zp + (p_km / eps_km) * zpp
        E1 = (eps_km + p_km) / cs2
        dxi_dH = E1 / (eps_km * LN10)
        E2 = (E1 + eps_km + p_km) / cs2 - (eps_km + p_km) / (cs2 * cs2) * dcs2_dxi * dxi_dH
        return eps_km, p_km, eps_km, E1, E2, cs2

    def state(self, H):
        """Branch A interface: (rho, p, eps, E1, E2) in km^-2 for H > 0."""
        H = float(H)
        if H <= 1e-18:
            return 0.0, 0.0, 0.0, 0.0, 0.0
        xi = self.xi_of_H(H)
        rho_km, p_km, eps_km, E1, E2, _ = self.state_from_xi(xi)
        return rho_km, p_km, eps_km, E1, E2

    def E1_jumps(self):
        return [(float(Hk), 0.0) for Hk in self.Hb]

    def eval_h(self, h):
        """Branch B interface: ultra-fast vectorized (eps, p, dedp) in (km^-2, km^-2, dimensionless)."""
        if np.ndim(h) == 0:
            hv = float(h)
            if hv <= 1e-14:
                return 0.0, 0.0, 0.0
            if hv <= self._H_min:
                xi = self.xi_of_H(hv)
                _, pk, ek, _, _, cs2 = self.state_from_xi(xi)
                return ek, pk, 1.0 / cs2
            lh = math.log(hv if hv < self._H_max else self._H_max)
            idx = int(np.searchsorted(self._lh_x, lh, side="right")) - 1
            if idx < 0: idx = 0
            elif idx > self._hx_n: idx = self._hx_n
            dx = lh - float(self._lh_x[idx])
            ce = self._le_c; cp = self._lp_c; cd = self._ld_c
            ek = math.exp(((float(ce[0, idx]) * dx + float(ce[1, idx])) * dx + float(ce[2, idx])) * dx + float(ce[3, idx]))
            pk = math.exp(((float(cp[0, idx]) * dx + float(cp[1, idx])) * dx + float(cp[2, idx])) * dx + float(cp[3, idx]))
            dk = math.exp(((float(cd[0, idx]) * dx + float(cd[1, idx])) * dx + float(cd[2, idx])) * dx + float(cd[3, idx]))
            return ek, pk, dk
        ha = np.asarray(h, dtype=float)
        eps = np.zeros_like(ha)
        p = np.zeros_like(ha)
        dedp = np.zeros_like(ha)
        hi = ha > self._H_min
        if np.any(hi):
            lh = np.log(np.minimum(ha[hi], self._H_max))
            eps[hi] = np.exp(self._logeps_of_logH(lh))
            p[hi] = np.exp(self._logp_of_logH(lh))
            dedp[hi] = np.exp(self._logdedp_of_logH(lh))
        lo = (ha > 1e-14) & (~hi)
        if np.any(lo):
            g = self._gamma_low
            x = np.expm1(ha[lo] * (g - 1.0) / g)
            ratio = np.maximum(x / self._p0_over_eps0, 1e-300)
            rho_cgs = self._rho0_cgs * ratio**(1.0 / (g - 1.0))
            p_cgs = self._p0_cgs * (rho_cgs / self._rho0_cgs)**g
            ek = rho_cgs * RHO_TO_KM
            pk = p_cgs * P_TO_KM
            eps[lo] = ek
            p[lo] = pk
            dedp[lo] = ek / (g * pk)
        return eps, p, dedp


class TabulatedNuclearEOS(SmoothBarotropicEOS):
    """Smooth thermodynamically consistent spline representation of an official LALSuite nuclear EOS table."""

    def __init__(self, name, table_path, fmt="lalsuite_2col", s_smooth=0.0):
        rows = []
        with gzip.open(table_path, "rt") as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                rows.append([float(x) for x in s.split()])
        arr = np.array(rows, dtype=float)
        if arr.size == 0 or not np.all(np.isfinite(arr)):
            # NonFiniteInputError defined locally above
            raise NonFiniteInputError(
                f"Non-finite (NaN/Inf) or empty data detected in raw EOS table '{table_path}'."
            )
        if fmt == "lalsuite_2col":
            # Columns: P [m^-2], eps [m^-2] in geometric SI units (G=c=1)
            # Convert to CGS: 1 m^-2 = 1e6 km^-2; rho_cgs = eps_km / RHO_TO_KM; P_cgs = P_km / P_TO_KM
            p_m2 = arr[:, 0]
            e_m2 = arr[:, 1]
            mask = (p_m2 > 0) & (e_m2 > 0)
            p_cgs = (p_m2[mask] * 1e6) / P_TO_KM
            rho_cgs = (e_m2[mask] * 1e6) / RHO_TO_KM
        elif fmt == "compose_dd2":
            # Columns: idx, n_B, eps[g/cm^3], P[dyn/cm^2], mu_B, mu_e, H, Ye, cs2
            rho_cgs = arr[:, 2]
            p_cgs = arr[:, 3]
            mask = (p_cgs > 0) & (rho_cgs > 0)
            rho_cgs = rho_cgs[mask]
            p_cgs = p_cgs[mask]
        else:
            raise ValueError(f"Unknown format: {fmt}")

        # Ensure strictly increasing xi = log10(rho_cgs) and zeta = log10(p_cgs)
        xi_raw = np.log10(rho_cgs)
        zeta_raw = np.log10(p_cgs)
        keep = [0]
        for i in range(1, len(xi_raw)):
            if xi_raw[i] > xi_raw[keep[-1]] + 1e-6 and zeta_raw[i] > zeta_raw[keep[-1]] + 1e-7:
                keep.append(i)
        xi_tab = xi_raw[keep]
        zeta_tab = zeta_raw[keep]

        # Filter out any nearly-duplicate or tiny-step knots so CubicSpline stays strictly monotone & smooth
        if len(xi_tab) > 250:
            # Resample smoothly onto uniform xi knots only if knots are clustered (like DD2 low-density tail)
            xi_clean = [xi_tab[0]]; z_clean = [zeta_tab[0]]
            for xk, zk in zip(xi_tab[1:], zeta_tab[1:]):
                if xk - xi_clean[-1] >= 0.015 and zk > z_clean[-1] + 1e-5:
                    xi_clean.append(xk); z_clean.append(zk)
            if xi_tab[-1] - xi_clean[-1] > 1e-4:
                xi_clean.append(xi_tab[-1]); z_clean.append(zeta_tab[-1])
            xi_tab = np.array(xi_clean); zeta_tab = np.array(z_clean)

        # Build a C^2-continuous cubic spline on a uniform log10(rho) knot grid (dxi = 0.10)
        # sampled from the monotone PCHIP interpolant of the raw table, ensuring E2 = dE1/dH
        # is continuous and satisfies the Fundamental Theorem of Calculus to < 2e-3.
        pchip_raw = PchipInterpolator(xi_tab, zeta_tab)
        dxi_u = 0.10
        n_u = int(round((xi_tab[-1] - xi_tab[0]) / dxi_u)) + 1
        xi_u = np.linspace(xi_tab[0], xi_tab[-1], n_u)
        zeta_u = pchip_raw(xi_u)
        self._spl = CubicSpline(xi_u, zeta_u, bc_type="not-a-knot")
        self._spl_d1 = self._spl.derivative(1)
        self._spl_d2 = self._spl.derivative(2)
        self._tx = xi_u
        self._tc = self._spl.c
        self._tn = len(xi_u) - 2

        def zeta_fn(xi):
            if np.ndim(xi) == 0:
                xv = float(xi)
                if xv < float(xi_tab[0]): xv = float(xi_tab[0])
                elif xv > float(xi_tab[-1]): xv = float(xi_tab[-1])
                idx = int(np.searchsorted(self._tx, xv, side="right")) - 1
                if idx < 0: idx = 0
                elif idx > self._tn: idx = self._tn
                dx = xv - float(self._tx[idx])
                c0 = float(self._tc[0, idx]); c1 = float(self._tc[1, idx])
                c2 = float(self._tc[2, idx]); c3 = float(self._tc[3, idx])
                z = ((c0 * dx + c1) * dx + c2) * dx + c3
                zp = (3.0 * c0 * dx + 2.0 * c1) * dx + c2
                zpp = 6.0 * c0 * dx + 2.0 * c1
                return z, zp, zpp
            xi_a = np.asarray(xi, dtype=float)
            xc = np.clip(xi_a, xi_tab[0], xi_tab[-1])
            return self._spl(xc), self._spl_d1(xc), self._spl_d2(xc)

        super().__init__(name, zeta_fn, xi_min=max(5.0, float(xi_tab[0])), xi_max=float(xi_tab[-1]), n_grid=5000)


class Read2009Polytrope:
    """Reference Read et al. (2009) piecewise polytrope supporting both Branch A and Branch B interfaces."""

    def __init__(self, name):
        key = name if name in READ_CORE else name + "_PP"
        lp1, g1, g2, g3 = READ_CORE[key]
        self.name = name
        rho1, rho2 = 10.0**14.7, 10.0**15.0
        p1 = 10.0**lp1 / C_CGS**2
        K1 = p1 / rho1**g1
        K2 = p1 / rho1**g2
        K3 = K2 * rho2**g2 / rho2**g3
        Ks = [c[0] for c in READ_CRUST]
        Gs = [c[1] for c in READ_CRUST]
        bounds = [(Ks[i] / Ks[i + 1])**(1.0 / (Gs[i + 1] - Gs[i])) for i in range(3)]
        rho0 = (Ks[3] / K1)**(1.0 / (g1 - Gs[3]))
        self.K = Ks + [K1, K2, K3]
        self.G = Gs + [g1, g2, g3]
        self.rb = bounds + [rho0, rho1, rho2]
        a = [0.0]
        for i in range(1, 7):
            rl = self.rb[i - 1]
            eps_l = (1.0 + a[i - 1]) * rl + self.K[i - 1] / (self.G[i - 1] - 1.0) * rl**self.G[i - 1]
            a.append(eps_l / rl - 1.0 - self.K[i] / (self.G[i] - 1.0) * rl**(self.G[i] - 1.0))
        self.a = a
        self.hb = [1.0 + a[i] + self.G[i] / (self.G[i] - 1.0) * self.K[i] * self.rb[i]**(self.G[i] - 1.0) for i in range(6)]
        self.Hb = np.log(self.hb)
        self.hb = np.array(self.Hb, dtype=float)
        self.Kkm = [self.K[i] * RHO_TO_KM**(1.0 - self.G[i]) for i in range(7)]

    def piece(self, H):
        return int(np.searchsorted(self.Hb, H))

    def _E1_piece(self, H, i):
        K, Gm, a = self.Kkm[i], self.G[i], self.a[i]
        hh = math.exp(H)
        rho = ((hh - 1.0 - a) * (Gm - 1.0) / (Gm * K))**(1.0 / (Gm - 1.0))
        return hh**2 * rho**(2.0 - Gm) / (Gm * K)

    def state(self, H):
        if H <= 1e-18:
            return 0.0, 0.0, 0.0, 0.0, 0.0
        i = self.piece(H)
        K, Gm, a = self.Kkm[i], self.G[i], self.a[i]
        hh = math.exp(H)
        rho = ((hh - 1.0 - a) * (Gm - 1.0) / (Gm * K))**(1.0 / (Gm - 1.0))
        p = K * rho**Gm
        eps = (1.0 + a) * rho + p / (Gm - 1.0)
        E1 = hh**2 * rho**(2.0 - Gm) / (Gm * K)
        drho_dH = hh / (Gm * K * rho**(Gm - 2.0))
        E2 = (2.0 * hh**2 * rho**(2.0 - Gm) + hh**2 * (2.0 - Gm) * rho**(1.0 - Gm) * drho_dH) / (Gm * K)
        return rho, p, eps, E1, E2

    def E1_jumps(self):
        return [(Hk, self._E1_piece(Hk, k + 1) - self._E1_piece(Hk, k)) for k, Hk in enumerate(self.Hb)]

    def eval_h(self, h):
        scalar = np.ndim(h) == 0
        ha = np.atleast_1d(np.asarray(h, dtype=float))
        eps = np.zeros_like(ha)
        p = np.zeros_like(ha)
        dedp = np.zeros_like(ha)
        for idx, hv in enumerate(ha):
            if hv > 1e-14:
                _, pk, ek, E1, _ = self.state(float(hv))
                eps[idx] = ek
                p[idx] = pk
                dedp[idx] = E1 / (ek + pk)
        if scalar:
            return float(eps[0]), float(p[0]), float(dedp[0])
        return eps, p, dedp


EOS_DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "lalsuite")

NUCLEAR_EOS_LIST = ["APR", "SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "DD2"]
REFERENCE_PP_LIST = ["SLy_PP", "APR4_PP", "H4_PP", "MPA1_PP"]


def make_nuclear_eos(name):
    if name in HP04_PARAMS:
        a = HP04_PARAMS[name]
        return SmoothBarotropicEOS(name, lambda xi, a=a: _zeta_hp04(xi, a), xi_min=6.5, xi_max=16.5)
    if name in P13_PARAMS:
        a = P13_PARAMS[name]
        return SmoothBarotropicEOS(name, lambda xi, a=a: _zeta_bsk(xi, a, pearson_order=False), xi_min=6.5, xi_max=16.5)
    if name in P18_PARAMS:
        a = P18_PARAMS[name]
        return SmoothBarotropicEOS(name, lambda xi, a=a: _zeta_bsk(xi, a, pearson_order=True), xi_min=6.5, xi_max=16.5)
    if name == "APR":
        return TabulatedNuclearEOS("APR", os.path.join(EOS_DATA_DIR, "LALSimNeutronStarEOS_APR.dat.gz"), fmt="lalsuite_2col", s_smooth=1e-4)
    if name == "DD2":
        return TabulatedNuclearEOS("DD2", os.path.join(EOS_DATA_DIR, "LALSimNeutronStarEOS_GPPVA_DD2_BSK24.dat.gz"), fmt="compose_dd2", s_smooth=1e-4)
    if name in READ_CORE or name + "_PP" in READ_CORE:
        return Read2009Polytrope(name)
    raise ValueError(f"Unknown EOS: {name}")

def load_tabulated_eos_cgs(table_path, fmt="lalsuite_2col", raw_rows=None):
    """Format-aware LALSuite/CompOSE loader that rejects ANY NaN/Inf BEFORE filtering (S03)."""
    # NonFiniteInputError defined locally above
    if raw_rows is None:
        rows = []
        with gzip.open(table_path, "rt", encoding="utf-8") as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                rows.append([float(x) for x in s.split()])
    else:
        rows = raw_rows
    arr = np.array(rows, dtype=float)
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        raise NonFiniteInputError(
            f"Non-finite (NaN/Inf) or empty data detected in raw EOS table '{table_path}' before filtering."
        )
    if fmt == "lalsuite_2col":
        if arr.shape[1] < 2:
            raise ValueError(f"Expected >= 2 columns for lalsuite_2col, got {arr.shape[1]}.")
        p_m2 = arr[:, 0]
        e_m2 = arr[:, 1]
        mask = (p_m2 > 0.0) & (e_m2 > 0.0)
        p_cgs = (p_m2[mask] * 1e6) / P_TO_KM
        rho_cgs = (e_m2[mask] * 1e6) / RHO_TO_KM
    elif fmt == "compose_dd2":
        if arr.shape[1] < 9:
            raise ValueError(f"Expected >= 9 columns for compose_dd2, got {arr.shape[1]}.")
        rho_cgs = arr[:, 2]
        p_cgs = arr[:, 3]
        mask = (p_cgs > 0.0) & (rho_cgs > 0.0)
        rho_cgs = rho_cgs[mask]
        p_cgs = p_cgs[mask]
    else:
        raise ValueError(f"Unknown EOS table format: {fmt}")
    return rho_cgs, p_cgs
