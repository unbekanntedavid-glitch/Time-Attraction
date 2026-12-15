#!/usr/bin/env python3
"""sp_core.py - neutron-star aether sensitivities sigma and sigma' (Foster 2007 / Gupta et al. 2021 definitions)
at linear order in the Einstein-aether couplings, with the TAL scalar coupling of matter to the aether.

Method (see the PDF, section 3):
  mu(gamma) = -L_total of the stationary star in its rest frame with the aether flowing past it.
  At linear order in c_i and x, mu - m_GR = E[w] = (1/16 pi) int sqrt(-g) K du du d^3x + Delta E_TAL[w], evaluated on the
  GR (TOV) background, stationary in the aether tilt w (orthonormal spatial components, u^0 fixed by u.u = -1).
  w = p W1 + p^3 W3 + ..., p = gamma v; E = m + Q2 p^2 + Q4 p^4 with Q4 = q4[W1] (2n+1 theorem, W3 -> 0 at infinity).
  sigma = -2 Q2/m ; sigma' = -sigma + 8 Q4/m  (from mu = m[1 + sigma(1-gamma) + sigma'(1-gamma)^2/2]).
Geometric units G = c = 1; EOS stars in km, Tolman VII in units of R.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X); CC BY-NC 4.0 International.
"""
import json, math, os, sys, time
import numpy as np
from scipy.integrate import solve_ivp, solve_bvp
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "inputs", "code"))
import eosfam as F
PI = math.pi
SCALE = 1e-6          # couplings are passed to the linear solver divided by SCALE (the problem is linear in them)

# ============================================================================================ symbolic derivation
def symbolic(verbose=False):
    """sympy derivation of the angle-integrated aether Lagrangian density at orders p^0, p^2, p^4 and its checks.
    Returns (exprs, checks). Every check is an exact sympy identity; a failure raises AssertionError."""
    import sympy as sp
    t0 = time.time(); checks = {}
    def chk(cond, key, info=True):
        if not bool(cond):
            raise AssertionError("sympy assertion failed: " + key)
        checks[key] = info
    r, th, ep = sp.symbols("r theta epsilon", positive=True)
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4", real=True)
    nu = sp.Function("nu")(r); lam = sp.Function("lam")(r)
    f = sp.Function("f")(r); g = sp.Function("g")(r)
    X = [sp.Symbol("t"), r, th, sp.Symbol("ph")]
    Gm = sp.diag(-sp.exp(nu), sp.exp(lam), r ** 2, r ** 2 * sp.sin(th) ** 2); Gi = Gm.inv()
    def d(e, a):
        return 0 if a in (0, 3) else sp.diff(e, X[a])
    Gam = [[[sp.simplify(sum(Gi[m, k] * (d(Gm[k, a], b) + d(Gm[k, b], a) - d(Gm[a, b], k)) for k in range(4)) / 2)
             for b in range(4)] for a in range(4)] for m in range(4)]
    wr = ep * f * sp.cos(th); wt = -ep * g * sp.sin(th)
    U = [sp.exp(-nu / 2) * sp.sqrt(1 + wr ** 2 + wt ** 2), sp.exp(-lam / 2) * wr, wt / r, 0]
    chk(sp.simplify(sum(Gm[m, m] * U[m] ** 2 for m in range(4)) + 1) == 0, "S0_unit_aether_u.u=-1")
    D = [[d(U[m], a) + sum(Gam[m][a][b] * U[b] for b in range(4)) for m in range(4)] for a in range(4)]   # D[a][m] = nabla_a u^m
    T1 = sum(Gi[a, a] * Gm[m, m] * D[a][m] ** 2 for a in range(4) for m in range(4))
    T2 = sum(D[a][a] for a in range(4)) ** 2
    T3 = sum(D[a][m] * D[m][a] for a in range(4) for m in range(4))
    T4 = sum(Gm[m, m] * (sum(U[a] * D[a][m] for a in range(4))) ** 2 for m in range(4))
    Lae = c1 * T1 + c2 * T2 + c3 * T3 - c4 * T4                       # K^{ab}_{mn} nabla_a u^m nabla_b u^n
    # Maxwell form of the c1 - c3 combination: T1 - T3 = F_ab F^ab / 2, F_ab = nabla_a u_b - nabla_b u_a
    Dl = [[Gm[b, b] * D[a][b] for b in range(4)] for a in range(4)]
    F2 = sum(Gi[a, a] * Gi[b, b] * (Dl[a][b] - Dl[b][a]) ** 2 for a in range(4) for b in range(4))
    nu1, lam1, f0, g0, f1, g1, xx, lamv, nuv = sp.symbols("nu1 lam1 f0 g0 f1 g1 x lam nu", real=True)
    rep = {sp.Derivative(nu, r): nu1, sp.Derivative(lam, r): lam1, sp.Derivative(f, r): f1, sp.Derivative(g, r): g1}
    def coeffs(expr, orders):
        ser = sp.series(expr, ep, 0, max(orders) + 1).removeO()
        out = {}
        for k in orders:
            ck = sp.expand(ser.coeff(ep, k)).subs(rep).subs({f: f0, g: g0, lam: lamv, nu: nuv})
            out[k] = ck
        return out
    raw = coeffs(Lae, (0, 1, 2, 3, 4))
    def thint(ck):
        ck = sp.expand(sp.expand_trig(ck))
        ck = sp.expand(ck.subs({sp.cos(th): xx}).subs(sp.sin(th), sp.sqrt(1 - xx ** 2)))
        if th in ck.free_symbols:
            raise AssertionError("angular substitution left theta in the integrand")
        return sp.simplify(sp.expand(sp.integrate(ck, (xx, -1, 1))))
    chk(sp.simplify(raw[1]) == 0 and sp.simplify(raw[3]) == 0, "S1_odd_orders_p1_p3_vanish_pointwise")
    q = {k: thint(raw[k]) for k in (0, 2, 4)}
    chk(all(th not in q[k].free_symbols and xx not in q[k].free_symbols for k in q), "S1b_angle_fully_integrated_no_theta_left")
    if verbose:
        print("  sympy series + angular integration", round(time.time() - t0, 1), "s")
    chk(sp.simplify(q[0] + (c1 + c4) * nu1 ** 2 * sp.exp(-lamv) / 2) == 0, "S2_static_aether_K=-c14_a^2_(angle_factor_2)")
    flat = {nu1: 0, lam1: 0, lamv: 0, nuv: 0, f0: 1, g0: 1, f1: 0, g1: 0}
    chk(sp.simplify(q[2].subs(flat)) == 0 and sp.simplify(q[4].subs(flat)) == 0, "S3_uniform_flow_in_flat_space_costs_no_energy_p2_p4")
    q2 = sp.expand(q[2])
    chk(sp.simplify(q2.coeff(f1, 2) - sp.Rational(2, 3) * (c1 + c2 + c3) * sp.exp(-lamv)) == 0, "S4a_radial_gradient_coefficient_(2/3)c123_e^-lam")
    chk(sp.simplify(q2.coeff(g1, 2) - sp.Rational(4, 3) * c1 * sp.exp(-lamv)) == 0, "S4b_tangential_gradient_coefficient_(4/3)c1_e^-lam")
    chk(sp.simplify(sp.expand(q2).coeff(f1, 1).coeff(g1, 1)) == 0, "S4c_no_f'g'_cross_term")
    m2 = coeffs(c1 * (T1 - T3) - c1 * F2 / 2, (0, 2))
    chk(sp.simplify(m2[0]) == 0 and sp.simplify(thint(m2[2])) == 0, "S5_c1(T1-T3)=c1_F^2/2_at_p0_p2")
    # TAL coupling: point mass on g~ = g + (1 - e^{-2phi}) u u, at rest in the star frame, aether tilt w:
    # L = -m sqrt(-g~(V,V)) = -m sqrt(e^{-2phi} - (1 - e^{-2phi}) w^2); energy shift -L - m e^{-phi} = -m phi w^2 + O(phi^2, w^4 phi^2)
    phi, w, mm = sp.symbols("phi w m", real=True)
    Lp = -mm * sp.sqrt(sp.exp(-2 * phi) - (1 - sp.exp(-2 * phi)) * w ** 2)
    dE = sp.series(sp.series(-Lp - mm * sp.exp(-phi), w, 0, 5).removeO(), phi, 0, 2).removeO()
    chk(sp.simplify(sp.expand(dE) + mm * phi * w ** 2) == 0, "S6_TAL_energy_shift_-m_phi_w^2_at_O(phi)_all_orders_w4")
    tal_ang = sp.integrate((f0 ** 2 * xx ** 2 + g0 ** 2 * (1 - xx ** 2)), (xx, -1, 1))
    chk(sp.simplify(tal_ang - (sp.Rational(2, 3) * f0 ** 2 + sp.Rational(4, 3) * g0 ** 2)) == 0, "S7_angle_integral_|w|^2")
    # mu(gamma) -> sigma, sigma'
    gm_, Q2s, Q4s, ms, sg, sgp, Ls = sp.symbols("gamma Q2 Q4 m sigma sigma_p L", real=True)
    pp2 = gm_ ** 2 - 1
    mu = ms + Q2s * pp2 + Q4s * pp2 ** 2
    lnmu = sp.log(mu.subs(gm_, sp.exp(Ls)))
    sig_def = sp.simplify(-sp.diff(lnmu, Ls).subs(Ls, 0))
    sigp_def = sp.simplify((sig_def + sig_def ** 2 + sp.diff(lnmu, Ls, 2)).subs(Ls, 0))
    eps_ = sp.Symbol("eta")
    lin = lambda e: sp.series(e.subs({Q2s: eps_ * Q2s, Q4s: eps_ * Q4s}), eps_, 0, 2).removeO().subs(eps_, 1)
    chk(sp.simplify(lin(sig_def) + 2 * Q2s / ms) == 0, "S8a_sigma=-2Q2/m")
    chk(sp.simplify(lin(sigp_def) - (2 * Q2s / ms + 8 * Q4s / ms)) == 0, "S8b_sigma'=-sigma+8Q4/m")
    # Gupta eq. (15) form reproduced: mu = m[1 + sigma (1-gamma) + sigma'(1-gamma)^2/2] to second order in (gamma - 1)
    dg = sp.Symbol("dg"); mu_d = sp.expand(sp.series(mu.subs(gm_, 1 + dg), dg, 0, 3).removeO())
    chk(sp.simplify(mu_d - ms * (1 + (-2 * Q2s / ms) * (-dg) + (2 * Q2s / ms + 8 * Q4s / ms) * dg ** 2 / 2)) == 0, "S8c_Gupta_eq15_expansion")
    # scalar exterior: phi = -(Q/2M) ln(1 - 2M/r) solves (r^2 (1-2M/r) phi')' = 0 with flux r^2(1-2M/r) phi' = -Q
    Qc, Mc = sp.symbols("Q M", positive=True)
    phx = -(Qc / (2 * Mc)) * sp.log(1 - 2 * Mc / r)
    flux = sp.simplify(r ** 2 * (1 - 2 * Mc / r) * sp.diff(phx, r))
    chk(sp.simplify(flux + Qc) == 0 and sp.simplify(sp.diff(flux, r)) == 0, "S9_scalar_exterior_solution")
    chk(sp.simplify(sp.limit(phx * r, r, sp.oo) - Qc) == 0, "S9b_scalar_far_field_Q/r")
    # radial Lagrangian l2 = (1/8) e^{(nu+lam)/2} r^2 q2 + TAL ; quadratic form l2 = y1.A.y1/2 + y1.B.y0 + y0.C.y0/2
    epsv, pv, phv, kT = sp.symbols("eps p phi_s kT", real=True)
    vol = sp.exp((nuv + lamv) / 2) * r ** 2
    l2 = vol * q[2] / 8 - kT * 2 * PI_S * vol * (epsv + pv) * phv * (sp.Rational(2, 3) * f0 ** 2 + sp.Rational(4, 3) * g0 ** 2)
    l4 = vol * q[4] / 8
    y0 = [f0, g0]; y1 = [f1, g1]
    A = [[sp.diff(l2, a, b) for b in y1] for a in y1]
    B = [[sp.diff(l2, a, b) for b in y0] for a in y1]
    C = [[sp.diff(l2, a, b) for b in y0] for a in y0]
    quad = sum(A[i][j] * y1[i] * y1[j] for i in range(2) for j in range(2)) / 2 + sum(B[i][j] * y1[i] * y0[j] for i in range(2) for j in range(2)) \
        + sum(C[i][j] * y0[i] * y0[j] for i in range(2) for j in range(2)) / 2
    chk(sp.simplify(sp.expand(l2 - quad)) == 0, "S10_l2_is_a_pure_quadratic_form")
    chk(A[0][1] == 0 and A[1][0] == 0, "S11_A_diagonal")
    exprs = dict(q0=q[0], q2=q[2], q4=q[4], l2=l2, l4=l4, A=A, B=B, C=C)
    syms = dict(r=r, nu=nuv, nu1=nu1, lam=lamv, lam1=lam1, f0=f0, g0=g0, f1=f1, g1=g1, c1=c1, c2=c2, c3=c3, c4=c4,
                eps=epsv, p=pv, phi=phv, kT=kT)
    if verbose:
        print("  sympy total", round(time.time() - t0, 1), "s;", len(checks), "assertions")
    return exprs, syms, checks

import sympy as _sp
PI_S = _sp.pi

def lambdify_all(exprs, syms):
    import sympy as sp
    bg = [syms[k] for k in ("r", "nu", "nu1", "lam", "lam1", "eps", "p", "phi")]
    cp = [syms[k] for k in ("c1", "c2", "c3", "c4", "kT")]
    yy = [syms[k] for k in ("f0", "g0", "f1", "g1")]
    mat = lambda M: [[sp.lambdify(bg + cp, M[i][j], "numpy") for j in range(2)] for i in range(2)]
    return dict(A=mat(exprs["A"]), B=mat(exprs["B"]), C=mat(exprs["C"]),
                l2=sp.lambdify(bg + cp + yy, exprs["l2"], "numpy"), l4=sp.lambdify(bg + cp + yy, exprs["l4"], "numpy"),
                q0=sp.lambdify(bg + cp, exprs["q0"], "numpy"))

# ============================================================================================ backgrounds
class Background:
    """GR star: interior from a dense ODE solution, exterior Schwarzschild. Provides vectorised fields at radius r."""
    def __init__(self, sol, R, M, eos=None, eps_fn=None, p_index=None, alphaY=1.0, label=""):
        self.sol, self.R, self.M, self.eos, self.eps_fn, self.label = sol, R, M, eos, eps_fn, label
        self.C = M / R; self.alphaY = alphaY
        st = sol.sol(R)
        self.nuhatR = st[1] if eos is None else -2 * 0.0
        self.r_start = sol.t[0]
        y_R = st[2]; phat_R = st[3]
        self.yflux = math.sqrt(1 - 2 * self.C) * y_R * (1.0 if eos is not None else math.exp(st[1] / 2) * 0 + 1.0)
        self._st_R = st
    def interior_state(self, r):
        rr = np.clip(r, self.r_start, self.R)
        return self.sol.sol(rr)

def tov_eos(E, hc, alphaY, r_start=1e-3, rtol=1e-12):
    """TOV in r with the log-enthalpy h (e^{nu/2} = sqrt(1-2C) e^{-h}), plus the scalar: yhat' = -alphaY r^2 e^{-h} e^{lam/2} eps,
    phihat' = yhat e^{h} e^{lam/2} / r^2 (the sqrt(1-2C) factors cancel). State (m, h, yhat, phihat)."""
    ec, pc = E.at(hc)[:2]
    def rhs(r, y):
        m, h, yh, ph = y
        e, p = E.at(max(h, 1e-14))[:2]
        el = 1.0 / math.sqrt(1 - 2 * m / r)
        dh = -(m + 4 * PI * r ** 3 * p) / (r * (r - 2 * m))
        return [4 * PI * r * r * e, dh, -alphaY * r * r * math.exp(-h) * el * e, yh * math.exp(h) * el / r ** 2]
    r0 = r_start
    m0 = 4 * PI * ec * r0 ** 3 / 3; h0 = hc - 2 * PI / 3 * (ec + 3 * pc) * r0 ** 2
    y00 = -alphaY * ec * r0 ** 3 / 3 * math.exp(-hc); ph0 = 0.0
    ev = lambda r, y: y[1] - 1e-13
    ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, [r0, 100.0], [m0, h0, y00, ph0], method="DOP853", rtol=rtol, atol=1e-30, events=ev, dense_output=True)
    R = float(sol.t_events[0][0]); M = float(sol.y_events[0][0][0])
    return sol, R, M

class StarEOS:
    def __init__(self, E, M_target_sun, alphaY, r_start=1e-3, rtol=1e-12, name=""):
        self.E, self.name = E, name
        GM = F.GM
        def mass(hc):
            return tov_eos(E, hc, alphaY, r_start, rtol)[2] / GM - M_target_sun
        hs = np.linspace(0.05, 0.6, 23); ms = [mass(h) for h in hs]
        k = next(i for i in range(len(hs) - 1) if ms[i] < 0 <= ms[i + 1])
        self.hc = brentq(mass, hs[k], hs[k + 1], xtol=1e-14, rtol=1e-14)
        self.sol, self.R, self.M = tov_eos(E, self.hc, alphaY, r_start, rtol)
        self.C = self.M / self.R; self.r_start = r_start; self.alphaY = alphaY
        st = self.sol.sol(self.R); self.yR = math.sqrt(1 - 2 * self.C) * st[2]; self.phatR = st[3]
        self.Qs = -self.yR; self.phiR = -(self.Qs / (2 * self.M)) * math.log(1 - 2 * self.C)
    def fields(self, r):
        """returns nu, nu1, lam, lam1, eps, p, phi at radii r (array)."""
        r = np.asarray(r, float); out = [np.zeros_like(r) for _ in range(7)]
        ins = r <= self.R; ri = np.clip(r[ins], self.r_start, self.R)
        if ins.any():
            self._interior_eos(r, ins, ri, out)
        self._exterior(r, ins, out)
        return out
    def _interior_eos(self, r, ins, ri, out):
        st = self.sol.sol(ri); m, h, yh, ph = st
        h = np.maximum(h, 1e-14)
        e, p = self.E.at(h)[:2]
        e = np.where(st[1] > 1e-13, e, 0.0); p = np.where(st[1] > 1e-13, p, 0.0)
        out[0][ins] = math.log(1 - 2 * self.C) - 2 * st[1]
        out[1][ins] = 2 * (m + 4 * PI * ri ** 3 * p) / (ri * (ri - 2 * m))
        out[2][ins] = -np.log(1 - 2 * m / ri)
        out[3][ins] = 2 * (4 * PI * ri ** 3 * e - m) / (ri * (ri - 2 * m))
        out[4][ins] = e; out[5][ins] = p
        out[6][ins] = self.phiR + ph - self.phatR
    def _exterior(self, r, ins, out):
        ro = r[~ins]; M = self.M
        out[0][~ins] = np.log(1 - 2 * M / ro); out[1][~ins] = 2 * M / (ro * (ro - 2 * M))
        out[2][~ins] = -np.log(1 - 2 * M / ro); out[3][~ins] = -2 * M / (ro * (ro - 2 * M))
        return out
    def omega_newton(self):
        """Newtonian self-energy -int m eps / r dV of the profile (weak-field reference)."""
        r = np.linspace(self.r_start, self.R, 20001); st = self.sol.sol(r)
        e = self.E.at(np.maximum(st[1], 1e-14))[0]
        return -np.trapezoid(4 * PI * r * st[0] * e, r)

class StarTolman:
    """Tolman VII density eps = eps_c (1 - r^2/R^2), R = 1, M = 8 pi eps_c / 15 = C. TOV for p and nu-hat."""
    def __init__(self, C, alphaY, r_start=1e-4, rtol=1e-12):
        self.R = 1.0; self.M = C; self.C = C; self.ec = 15 * C / (8 * PI); self.alphaY = alphaY; self.r_start = r_start
        ec = self.ec
        eps = lambda r: ec * (1 - r * r)
        mfun = lambda r: 4 * PI * ec * (r ** 3 / 3 - r ** 5 / 5)
        def rhs(r, y):
            p, nh, yh, ph = y
            m = mfun(r); e = eps(r); el = 1.0 / math.sqrt(1 - 2 * m / r)
            nu1 = 2 * (m + 4 * PI * r ** 3 * p) / (r * (r - 2 * m))
            return [-(e + p) * nu1 / 2, nu1, -alphaY * r * r * math.exp(nh / 2) * el * e, yh * math.exp(-nh / 2) * el / r ** 2]
        def surf(pc):
            s = solve_ivp(rhs, [r_start, 1.0], [pc, 0.0, -alphaY * ec * r_start ** 3 / 3, 0.0], method="DOP853", rtol=rtol, atol=1e-30)
            return s.y[0, -1]
        # p(R) = 0 fixes p_c
        pc = brentq(surf, 1e-14 * ec, 5 * ec, xtol=1e-18, rtol=1e-14)
        self.pc = pc
        self.sol = solve_ivp(rhs, [r_start, 1.0], [pc, 0.0, -alphaY * ec * r_start ** 3 / 3, 0.0], method="DOP853", rtol=rtol, atol=1e-30, dense_output=True)
        st = self.sol.sol(1.0); self.nhR = st[1]
        self.yR = math.sqrt(1 - 2 * C) * math.exp(-st[1] / 2) * st[2] * 1.0
        # y = r^2 e^{(nu-lam)/2} phi' with e^{nu/2} = e^{nuhat/2} k, k = sqrt(1-2C) e^{-nhR/2}; yhat uses e^{nuhat/2}
        k = math.sqrt(1 - 2 * C) * math.exp(-st[1] / 2); self.yR = k * st[2]
        self.Qs = -self.yR; self.phiR = -(self.Qs / (2 * self.M)) * math.log(1 - 2 * C); self.phatR = st[3]
        self.eps, self.mfun = eps, mfun
    def fields(self, r):
        r = np.asarray(r, float); out = [np.zeros_like(r) for _ in range(7)]
        ins = r <= self.R; ri = np.clip(r[ins], self.r_start, self.R)
        if ins.any():
            self._interior_tol(r, ins, ri, out)
        self._exterior(r, ins, out)
        return out
    def _interior_tol(self, r, ins, ri, out):
        st = self.sol.sol(ri); p = np.maximum(st[0], 0.0); m = self.mfun(ri); e = self.eps(ri)
        out[0][ins] = math.log(1 - 2 * self.C) + st[1] - self.nhR
        out[1][ins] = 2 * (m + 4 * PI * ri ** 3 * p) / (ri * (ri - 2 * m))
        out[2][ins] = -np.log(1 - 2 * m / ri)
        out[3][ins] = 2 * (4 * PI * ri ** 3 * e - m) / (ri * (ri - 2 * m))
        out[4][ins] = e; out[5][ins] = p; out[6][ins] = self.phiR + st[3] - self.phatR
    def _exterior(self, r, ins, out):
        ro = r[~ins]; M = self.M
        out[0][~ins] = np.log(1 - 2 * M / ro); out[1][~ins] = 2 * M / (ro * (ro - 2 * M))
        out[2][~ins] = -np.log(1 - 2 * M / ro); out[3][~ins] = -2 * M / (ro * (ro - 2 * M))
        return out
    def omega_newton(self):
        return -(26.0 / 49.0) * self.M ** 2 / self.R * 0 - 4 * PI * self.ec * 0 + _tolman_omega(self.M, self.R)

def _tolman_omega(M, R):
    # Newtonian self-energy of eps_c (1 - r^2/R^2): Omega = -int m eps / r dV, analytic = -(5/7) M^2/R
    return -5.0 / 7.0 * M ** 2 / R

# ============================================================================================ linear BVP and energies
def solve_star(star, L, cpl, kT, r0=None, rout_fac=1e5, tol=1e-9, nodes=2000):
    """Solve the dipole problem for W1 = (f, g) and return Q2, Q4 (geometric units of the star, couplings in absolute units)."""
    c = [cpl["c1"] / SCALE, cpl["c2"] / SCALE, cpl["c3"] / SCALE, cpl["c4"] / SCALE, kT / SCALE]
    # kT multiplies the TAL density, whose phi already carries alphaY in absolute units: dividing by SCALE keeps the
    # aether and TAL parts on the same scaled footing.
    r0 = r0 if r0 is not None else star.r_start
    rout = rout_fac * star.R
    t0, t1, tR = math.log(r0), math.log(rout), math.log(star.R)
    def coef(r):
        fl = star.fields(r)
        args = fl[:1] and [r] + list(fl)
        A = np.array([[np.broadcast_to(L["A"][i][j](*args, *c), r.shape) for j in range(2)] for i in range(2)], float)
        B = np.array([[np.broadcast_to(L["B"][i][j](*args, *c), r.shape) for j in range(2)] for i in range(2)], float)
        Cm = np.array([[np.broadcast_to(L["C"][i][j](*args, *c), r.shape) for j in range(2)] for i in range(2)], float)
        return A, B, Cm, args
    def rhs(t, y):
        r = np.exp(t); A, B, Cm, _ = coef(r)
        y0 = y[:2]; P = y[2:]
        z = P - np.einsum("ijn,jn->in", B, y0)
        y1 = np.array([z[0] / A[0, 0], z[1] / A[1, 1]])
        dP = np.einsum("jin,jn->in", B, y1) + np.einsum("ijn,jn->in", Cm, y0)
        return np.vstack([r * y1, r * dP])
    def bc(ya, yb):
        ra = np.array([r0]); A, B, Cm, _ = coef(ra)
        z = ya[2:] - B[:, :, 0] @ ya[:2]
        return np.array([z[0], z[1], yb[0] - 1.0, yb[1] - 1.0])
    tt = np.unique(np.r_[np.linspace(t0, tR, nodes // 2), np.linspace(tR, t1, nodes // 2), tR + np.linspace(-0.05, 0.05, 41)])
    y_init = np.zeros((4, tt.size)); y_init[0] = 1.0; y_init[1] = 1.0
    res = solve_bvp(rhs, bc, tt, y_init, tol=tol, max_nodes=3000000, bc_tol=1e-12)
    if res.status != 0:
        raise RuntimeError("solve_bvp failed: " + res.message)
    # energies: quadrature on a dense log grid, split at R
    def quad(fn, a, b, n=40001):
        t = np.linspace(a, b, n); r = np.exp(t); y = res.sol(t)
        A, B, Cm, args = coef(r)
        z = y[2:] - np.einsum("ijn,jn->in", B, y[:2]); y1 = np.array([z[0] / A[0, 0], z[1] / A[1, 1]])
        v = fn(*args, *c, y[0], y[1], y1[0], y1[1]) * r
        return float(np.sum((v[:-1] + v[1:]) / 2 * np.diff(t))), (t, r, y, y1)
    def simpson(fn, a, b, n=40001):
        t = np.linspace(a, b, n); r = np.exp(t); y = res.sol(t)
        A, B, Cm, args = coef(r)
        z = y[2:] - np.einsum("ijn,jn->in", B, y[:2]); y1 = np.array([z[0] / A[0, 0], z[1] / A[1, 1]])
        v = fn(*args, *c, y[0], y[1], y1[0], y1[1]) * r
        h = (b - a) / (n - 1)
        return float(h / 3 * (v[0] + v[-1] + 4 * v[1:-1:2].sum() + 2 * v[2:-1:2].sum()))
    Q2q = simpson(L["l2"], t0, tR) + simpson(L["l2"], tR, t1)
    Q4 = simpson(L["l4"], t0, tR) + simpson(L["l4"], tR, t1)
    ya, yb = res.sol(t0), res.sol(t1)
    Q2b = 0.5 * (yb[0] * yb[2] + yb[1] * yb[3] - ya[0] * ya[2] - ya[1] * ya[3])
    M = star.M
    out = dict(Q2=Q2b * SCALE, Q2_quad=Q2q * SCALE, Q4=Q4 * SCALE, sigma=-2 * Q2b * SCALE / M, f0=float(ya[0]), g0=float(ya[1]),
               nodes=int(res.x.size), rms=float(np.max(res.rms_residuals)))
    out["sigma_prime"] = -out["sigma"] + 8 * out["Q4"] / M
    out["res"] = res
    return out


def solve_star_shoot(star, L, cpl, kT, r0=None, rout_fac=1e5, rtol=1e-11, method="DOP853", nq=40001, atol=None):
    """Independent integration scheme: superposition shooting. Two interior solutions from r0 outward (f'=g'=0),
    three exterior solutions from r_out inward (Dirichlet f=g=1 plus two homogeneous directions), matched at R."""
    c = [cpl["c1"] / SCALE, cpl["c2"] / SCALE, cpl["c3"] / SCALE, cpl["c4"] / SCALE, kT / SCALE]
    r0 = r0 if r0 is not None else star.r_start
    rout = rout_fac * star.R; tR = math.log(star.R); t0 = math.log(r0); t1 = math.log(rout)
    def coef(r):
        fl = star.fields(r); args = [r] + list(fl)
        A = np.array([[np.broadcast_to(L["A"][i][j](*args, *c), r.shape) for j in range(2)] for i in range(2)], float)
        B = np.array([[np.broadcast_to(L["B"][i][j](*args, *c), r.shape) for j in range(2)] for i in range(2)], float)
        Cm = np.array([[np.broadcast_to(L["C"][i][j](*args, *c), r.shape) for j in range(2)] for i in range(2)], float)
        return A, B, Cm, args
    def rhs_k(t, Y):
        r = np.array([math.exp(t)]); A, B, Cm, _ = coef(r)
        A, B, Cm = A[:, :, 0], B[:, :, 0], Cm[:, :, 0]
        Y = Y.reshape(-1, 4); out = np.empty_like(Y)
        for k in range(Y.shape[0]):
            y0 = Y[k, :2]; P = Y[k, 2:]; z = P - B @ y0; y1 = np.array([z[0] / A[0, 0], z[1] / A[1, 1]])
            out[k, :2] = r[0] * y1; out[k, 2:] = r[0] * (B.T @ y1 + Cm @ y0)
        return out.ravel()
    def Pof(r, y0, y1):
        A, B, Cm, _ = coef(np.array([r])); A, B = A[:, :, 0], B[:, :, 0]
        return A @ np.asarray(y1) + B @ np.asarray(y0)
    AT = atol if atol is not None else 1e-13 * min(1.0, star.C) ** 2
    Yi0 = np.r_[[1.0, 0.0], Pof(r0, [1, 0], [0, 0]), [0.0, 1.0], Pof(r0, [0, 1], [0, 0])]
    si = solve_ivp(rhs_k, [t0, tR], Yi0, method=method, rtol=rtol, atol=AT, dense_output=True)
    sc = 1.0 / rout
    Ye0 = np.r_[[1.0, 1.0], Pof(rout, [1, 1], [0, 0]), [0.0, 0.0], Pof(rout, [0, 0], [sc, 0]), [0.0, 0.0], Pof(rout, [0, 0], [0, sc])]
    se = solve_ivp(rhs_k, [t1, tR], Ye0, method=method, rtol=rtol, atol=AT, dense_output=True)
    I = si.y[:, -1].reshape(2, 4); Ex = se.y[:, -1].reshape(3, 4)
    Mx = np.column_stack([I[0], I[1], -Ex[1], -Ex[2]])
    a, b, ea, eb = np.linalg.solve(Mx, Ex[0])
    def state(t):
        t = np.atleast_1d(t); out = np.zeros((4, t.size)); ins = t <= tR
        if ins.any():
            Y = si.sol(t[ins]).reshape(2, 4, -1); out[:, ins] = a * Y[0] + b * Y[1]
        if (~ins).any():
            Y = se.sol(t[~ins]).reshape(3, 4, -1); out[:, ~ins] = Y[0] + ea * Y[1] + eb * Y[2]
        return out
    def simpson(fn, a_, b_, n=nq):
        t = np.linspace(a_, b_, n); r = np.exp(t); y = state(t)
        A, B, Cm, args = coef(r)
        z = y[2:] - np.einsum("ijn,jn->in", B, y[:2]); y1 = np.array([z[0] / A[0, 0], z[1] / A[1, 1]])
        v = fn(*args, *c, y[0], y[1], y1[0], y1[1]) * r; h = (b_ - a_) / (n - 1)
        return float(h / 3 * (v[0] + v[-1] + 4 * v[1:-1:2].sum() + 2 * v[2:-1:2].sum()))
    ya, yb = state(t0)[:, 0], state(t1)[:, 0]
    Q2b = 0.5 * (yb[0] * yb[2] + yb[1] * yb[3] - ya[0] * ya[2] - ya[1] * ya[3])
    Q2q = simpson(L["l2"], t0, tR) + simpson(L["l2"], tR, t1)
    Q4 = simpson(L["l4"], t0, tR) + simpson(L["l4"], tR, t1)
    M = star.M
    out = dict(Q2=Q2b * SCALE, Q2_quad=Q2q * SCALE, Q4=Q4 * SCALE, sigma=-2 * Q2b * SCALE / M, f0=float(ya[0]), g0=float(ya[1]),
               nfev=int(si.nfev + se.nfev), cond=float(np.linalg.cond(Mx)))
    out["sigma_prime"] = -out["sigma"] + 8 * out["Q4"] / M
    out["state"] = state
    return out

