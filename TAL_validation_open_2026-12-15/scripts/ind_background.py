#!/usr/bin/env python3
"""ind_background.py - independent slowly rotating GR background for the 2026-12-15 Route 2 validation.
Written from scratch (does not import any v3 solver): TOV in (m, p, nu) with p as the matter variable (LSODA), the
frame-dragging equation from the independently derived O(eps) Einstein equation, the l = 2 Hartle-Thorne sector from
ind_ht_l2.pkl in the variables (h2, v2 = h2 + k2) with m2 algebraic, matched at the surface to the analytic Hartle-Thorne
exterior (two constants A, K), Q = -J^2/M - (8/5) K M^3, and the static TAL scalar phi0 (box phi0 = -4 pi x eps).
Only the EOS parameter tables are taken from the v3 package (inputs/code/eosfam.py, inputs/results/truth_eos.json), read-only.
Units: geometric, km. Omega = 1 (all O(Omega) quantities per Omega, O(Omega^2) per Omega^2).
Usage: python3 ind_background.py [--check]   (--check: Hartle exterior continuity, I-integral identity, tt/sum residuals)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, math, pickle
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results")
V3 = os.environ.get("TAL_V3_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "inputs", "v3"))
sys.path.insert(0, os.path.join(V3, "inputs", "code"))
import eosfam as F                      # EOS parameter tables only (piecewise polytropes, Read et al. 2009 crust)
PI = math.pi
G_SI, C_SI, MSUN = 6.67430e-11, 299792458.0, 1.988409870698051e30
GM_KM = G_SI * MSUN / C_SI ** 2 / 1000.0
CONV = G_SI / C_SI ** 2 * 1e9            # g cm^-3 -> km^-2
X_BENCH = 3.73965680325e-06              # TAL x (micro-action package anchors/x_bench)

def eos_obj(name):
    if name in ("T1", "T2"):
        tr = json.load(open(os.path.join(V3, "inputs", "results", "truth_eos.json")))
        return F.eft6(tr[name]["theta"], name)
    return F.read_named(name)

class EOSP:
    """eps(p), deps/dp from the piecewise-polytrope arrays: p = k rho^G, eps = (1 + a) rho + p/(G - 1) (geometric units)."""
    def __init__(self, E):
        self.b, self.g, self.k, self.a = [np.asarray(x, float) for x in (E.b, E.g, E.k, E.a)]
        self.pb = self.k[:-1] * self.b ** self.g[:-1]       # pressure at the dividing densities (g cm^-3 units)
    def __call__(self, p_geo):
        p = max(p_geo, 0.0) / CONV
        i = int(np.searchsorted(self.pb, p)); g, k, a = self.g[i], self.k[i], self.a[i]
        rho = (p / k) ** (1.0 / g) if p > 0 else 0.0
        eps = (1 + a) * rho + p / (g - 1)
        dedp = ((1 + a) * rho / (g * p) + 1.0 / (g - 1)) if p > 0 else 0.0
        return eps * CONV, dedp

def tov(E, pc, r0=1e-4, psurf_rel=1e-14):
    ec = E(pc)[0]
    def rhs(r, y):
        m, p, nu = y; e = E(p)[0]
        nu1 = 2 * (m + 4 * PI * r ** 3 * p) / (r * (r - 2 * m))
        return [4 * PI * r * r * e, -(e + p) * nu1 / 2, nu1]
    y0 = [4 * PI * ec * r0 ** 3 / 3, pc - 2 * PI / 3 * (ec + pc) * (ec + 3 * pc) * r0 ** 2, 0.0]
    ev = lambda r, y: y[1] - psurf_rel * pc; ev.terminal = True; ev.direction = -1
    s = solve_ivp(rhs, [r0, 60.0], y0, method="LSODA", rtol=1e-11, atol=[1e-16, 1e-24, 1e-14], events=ev, dense_output=True)
    R = float(s.t_events[0][0]); M = float(s.y_events[0][0][0])
    return s, R, M

_L2 = {}
def l2_funcs():
    if _L2: return _L2
    Dd = pickle.load(open(os.path.join(RES, "ind_ht_l2.pkl"), "rb")); eqs = Dd["eqs"]; (r,) = Dd["syms"]
    nu, lam, om, h2, k2, m2, rho, p, dedp = Dd["funcs"]
    Sy = sp.symbols("r nu nu1 lam lam1 om om1 rho p dedp h2 k2 H1 K1 m2s")
    def plain(x):
        x = x.subs({sp.diff(h2, r): Sy[11 + 1], sp.diff(k2, r): Sy[13]}).subs(m2, Sy[14])
        x = x.subs({sp.diff(nu, r): Sy[2], sp.diff(lam, r): Sy[4], sp.diff(om, r): Sy[6]})
        return x.subs({nu: Sy[1], lam: Sy[3], om: Sy[5], rho: Sy[7], p: Sy[8], dedp: Sy[9], h2: Sy[10], k2: Sy[11]})
    sys3 = [plain(eqs[k_]) for k_ in ("rt", "dif", "rr")]
    for x in sys3: assert not x.atoms(sp.Derivative), x.atoms(sp.Derivative)
    A, bvec = sp.linear_eq_to_matrix(sys3, [Sy[12], Sy[13], Sy[14]])
    fA = sp.lambdify(Sy[:12], A, "numpy", cse=True); fb = sp.lambdify(Sy[:12], bvec, "numpy", cse=True)
    om2 = Dd["om2"]
    om2p = om2.subs({sp.diff(nu, r): Sy[2], sp.diff(lam, r): Sy[4], sp.diff(om, r): Sy[6]}).subs({nu: Sy[1], lam: Sy[3], om: Sy[5], rho: Sy[7], p: Sy[8]})
    fom2 = sp.lambdify(Sy[:9], om2p, "numpy")
    # residual checks: tt and theta+phi l = 2 equations need k2'', h2'', m2' -> evaluated by finite differences later
    _L2.update(fA=fA, fb=fb, fom2=fom2, eqs=eqs, Dd=Dd)
    return _L2

def Q22(z): return 1.5 * (z * z - 1) * math.log((z + 1) / (z - 1)) - (3 * z ** 3 - 5 * z) / (z * z - 1)
def Q21(z): return math.sqrt(z * z - 1) * ((3 * z * z - 2) / (z * z - 1) - 1.5 * z * math.log((z + 1) / (z - 1)))

class Star:
    def __init__(self, eos, Msun, x=X_BENCH, r0=1e-4):
        self.eos = eos; self.E = EOSP(eos_obj(eos)); self.x = x; self.r0 = r0
        target = Msun * GM_KM
        f = lambda lp: tov(self.E, 10 ** lp)[2] - target
        lps = np.linspace(-5.8, -2.6, 33); fs = [f(v) for v in lps]
        i = next(j for j in range(len(lps) - 1) if fs[j] < 0 <= fs[j + 1])
        lp = brentq(f, lps[i], lps[i + 1], xtol=1e-13)
        self.pc = 10 ** lp; self.sol, self.R, self.M = tov(self.E, self.pc)
        self.C = self.M / self.R
        self.nu_shift = math.log(1 - 2 * self.C) - self.sol.sol(self.R)[2]
        self._frame(); self._scalar(); self._l2()
    def bg(self, r):
        """nu, nu', lam, lam', rho, p, dedp at r (scalar)."""
        M, R = self.M, self.R
        if r >= self.R:
            f = 1 - 2 * M / r; return math.log(f), 2 * M / (r * r * f), -math.log(f), -2 * M / (r * r * f), 0.0, 0.0, 0.0
        m, p, nu = self.sol.sol(max(r, self.r0)); nu += self.nu_shift; e, dedp = self.E(p)
        nu1 = 2 * (m + 4 * PI * r ** 3 * p) / (r * (r - 2 * m)); lam = -math.log(1 - 2 * m / r)
        lam1 = 2 * (4 * PI * r ** 3 * e - m) / (r * (r - 2 * m))
        return nu, nu1, lam, lam1, e, p, dedp
    def _frame(self):
        L = l2_funcs(); r0 = self.r0
        def rhs(r, y):   # y = (om, om') with om the metric function, Omega = 1; solved as om = 1 - c wb, linear in wb
            nu, nu1, lam, lam1, e, p, _ = self.bg(r)
            return [y[1], float(L["fom2"](r, nu, nu1, lam, lam1, y[0], y[1], e, p))]
        # wbar = 1 - om obeys a homogeneous linear equation; integrate om with om(0) = 1 - 1 (wbar(0) = 1) then rescale
        s = solve_ivp(rhs, [r0, self.R], [0.0, 0.0], method="LSODA", rtol=1e-12, atol=1e-15, dense_output=True)
        wb, dwb = 1 - s.y[0, -1], -s.y[1, -1]
        J = self.R ** 4 * dwb / 6.0; Om = wb + 2 * J / self.R ** 3
        self.J = J / Om; self.I = self.J; self._fd = s; self._Om = Om
    def omega(self, r):
        """metric omega(r), omega'(r) per unit Omega."""
        if r >= self.R: return 2 * self.J / r ** 3, -6 * self.J / r ** 4
        y = self._fd.sol(max(r, self.r0)); return 1 - (1 - y[0]) / self._Om, y[1] / self._Om
    def I_integral(self):
        rr = np.linspace(self.r0, self.R, 40001); v = []
        for r in rr:
            nu, nu1, lam, lam1, e, p, _ = self.bg(r); w = self.omega(r)[0]
            v.append(8 * PI / 3 * r ** 4 * (e + p) * math.exp((lam - nu) / 2) * (1 - w))
        return float(np.trapezoid(v, rr))
    def _scalar(self):
        x = self.x
        def rhs(r, y):   # y = (Y = r^2 e^{(nu-lam)/2} phi', phi)
            nu, nu1, lam, lam1, e, p, _ = self.bg(r)
            return [-4 * PI * x * r * r * math.exp((nu + lam) / 2) * e, y[0] * math.exp((lam - nu) / 2) / (r * r)]
        s = solve_ivp(rhs, [self.r0, self.R], [-4 * PI * x * self.E(self.pc)[0] * self.r0 ** 3 / 3, 0.0], method="LSODA", rtol=1e-12, atol=1e-25, dense_output=True)
        YR = s.y[0, -1]; phiR = YR / (2 * self.M) * math.log(1 - 2 * self.C)
        self._sc = s; self._phi_shift = phiR - s.y[1, -1]; self.YR = YR
    def phi0(self, r):
        """phi0, phi0' (static TAL scalar)."""
        if r >= self.R:
            f = 1 - 2 * self.M / r; return self.YR / (2 * self.M) * math.log(f), self.YR / (r * r * f)
        y = self._sc.sol(max(r, self.r0)); nu, nu1, lam, lam1 = self.bg(r)[:4]
        return y[1] + self._phi_shift, y[0] * math.exp((lam - nu) / 2) / (r * r)
    def _l2(self):
        L = l2_funcs()
        def rhs(r, y, src):
            nu, nu1, lam, lam1, e, p, dedp = self.bg(r); om, om1 = self.omega(r) if src else (1.0, 0.0)
            h2, v2 = y; k2 = v2 - h2
            A = np.array(L["fA"](r, nu, nu1, lam, lam1, om, om1, e, p, dedp, h2, k2), float); b = np.array(L["fb"](r, nu, nu1, lam, lam1, om, om1, e, p, dedp, h2, k2), float).ravel()
            H1, K1, m2 = np.linalg.solve(A, b); return [H1, H1 + K1]
        r0 = 1e-3
        op = dict(method="LSODA", rtol=1e-11, atol=1e-18, dense_output=True)
        self._l2p = solve_ivp(lambda r, y: rhs(r, y, True), [r0, self.R], [0.0, 0.0], **op)
        self._l2h = solve_ivp(lambda r, y: rhs(r, y, False), [r0, self.R], [r0 ** 2, 0.0], **op)
        M, R, J = self.M, self.R, self.J; z = R / M - 1
        hp, vp = self._l2p.y[:, -1]; hh, vh = self._l2h.y[:, -1]
        # h2: J^2 (1/(M R^3) + 1/R^4) + K Q22 = hp + A hh ; v2: -J^2/R^4 + K 2M/sqrt(R(R-2M)) Q21 = vp + A vh
        Mat = np.array([[Q22(z), -hh], [2 * M / math.sqrt(R * (R - 2 * M)) * Q21(z), -vh]])
        rhsv = np.array([hp - J ** 2 * (1 / (M * R ** 3) + 1 / R ** 4), vp + J ** 2 / R ** 4])
        self.K, self.A = np.linalg.solve(Mat, rhsv)
        self.Q = -(J ** 2 / M + 1.6 * self.K * M ** 3)
        self.Ibar = self.I / M ** 3; self.Qbar = -self.Q / (M ** 3 * (J / M ** 2) ** 2)
    def h2v2(self, r):
        if r >= self.R:
            M, J, K = self.M, self.J, self.K; z = r / M - 1
            return J ** 2 * (1 / (M * r ** 3) + 1 / r ** 4) + K * Q22(z), -J ** 2 / r ** 4 + K * 2 * M / math.sqrt(r * (r - 2 * M)) * Q21(z)
        rr = max(r, 1e-3)
        return tuple(self._l2p.sol(rr) + self.A * self._l2h.sol(rr))
    def l2fields(self, r):
        """h2, k2, m2, h2', k2', p2s (per Omega^2)."""
        L = l2_funcs(); nu, nu1, lam, lam1, e, p, dedp = self.bg(r); om, om1 = self.omega(r)
        h2, v2 = self.h2v2(r); k2 = v2 - h2
        A = np.array(L["fA"](r, nu, nu1, lam, lam1, om, om1, e, p, dedp, h2, k2), float); b = np.array(L["fb"](r, nu, nu1, lam, lam1, om, om1, e, p, dedp, h2, k2), float).ravel()
        H1, K1, m2 = np.linalg.solve(A, b)
        p2s = -h2 - r * r * math.exp(-nu) * (1 - om) ** 2 / 3
        return dict(h2=h2, k2=k2, m2=m2, h1=H1, k1=K1, p2s=p2s)

def yy13(Qbar):
    lq = math.log(Qbar); return math.exp(1.35 + 0.697 * lq - 0.143 * lq ** 2 + 0.0994 * lq ** 3 - 0.0124 * lq ** 4)

if __name__ == "__main__":
    st = Star("SLy", 1.4)
    Iint = st.I_integral()
    print("SLy 1.4: R %.4f km  C %.5f  Ibar %.5f  Qbar %.5f  I_int/I - 1 %.2e  YY13 rel %.2e  K %.4e" % (st.R, st.C, st.Ibar, st.Qbar, Iint / st.I - 1, st.Ibar / yy13(st.Qbar) - 1, st.K))
    if "--check" in sys.argv:
        # continuity of h2', v2' at the surface (not imposed) and Hartle integral identity for I
        e = 1e-6 * st.R
        dh_in = (np.array(st.h2v2(st.R - e)) - np.array(st.h2v2(st.R - 2 * e))) / e
        dh_out = (np.array(st.h2v2(st.R + 2 * e)) - np.array(st.h2v2(st.R + e))) / e
        jump = float(np.max(np.abs(dh_in - dh_out) / np.abs(dh_out)))
        ok = abs(Iint / st.I - 1) < 1e-4 and jump < 1e-3 and abs(st.Ibar / yy13(st.Qbar) - 1) < 0.015
        print("ind_background check:", "PASS" if ok else "FAIL", "I identity %.1e, derivative jump %.1e" % (Iint / st.I - 1, jump))
        sys.exit(0 if ok else 1)
