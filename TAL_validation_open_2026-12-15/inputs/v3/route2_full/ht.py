#!/usr/bin/env python3
"""ht.py - Hartle-Thorne O(Omega^2) quadrupole (l = 2) sector from the sympy-derived Einstein equations (ht_sym.py).
Unknowns h2, k2 (ODEs), m2 (algebraic, from E^th_th - E^ph_ph), p2 = -h2 - r^2 e^-nu (1 - wbar)^2 / 3 (rigid-rotation Euler equation,
derived here from ln u^t); the remaining l = 2 projection (of E^t_t) is used as an independent residual check.
Regularity at the centre; at large r the growing mode is removed (h2 -> particular + A * homogeneous with h2(r_big) = 0).
Validation: Hartle's exterior solution (fitted K at several radii must agree), the Yagi-Yunes 2013 I-Q relation
(ln I = 1.35 + 0.697 ln Q - 0.143 ln^2 Q + 0.0994 ln^3 Q - 0.0124 ln^4 Q), and the equations at second angles (shape residuals).
Units: geometric (km), Omega = 1 (all O(Omega^2) quantities are per Omega^2).
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math, os, pickle, sys
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, "gaps_2026-12-14"))
_C = {}

def equations():
    if _C: return _C
    D = pickle.load(open(os.path.join(HERE, "ht_sym.pkl"), "rb")); E = D["E"]; r, th, s = D["syms"]
    nu, lam, w, h2, k2, m2, p2, eps, P, dedp = D["funcs"]
    mu = sp.Symbol("mu"); P2 = (3 * mu ** 2 - 1) / 2
    nu2 = sp.solve(E[(2, 2)][0], sp.diff(nu, r, 2))[0]; w2 = sp.solve(E[(3, 0)][1], sp.diff(w, r, 2))[0]
    bsub = lambda e: e.subs(sp.diff(w, r, 2), w2).subs(sp.diff(nu, r, 2), nu2)
    E = {k_: [bsub(x) for x in v] for k_, v in E.items()}
    xs = [sp.Rational(2 * i - 9, 10) for i in range(10)]
    Vm = sp.Matrix(10, 10, lambda k_, i: xs[i] ** k_); mom = sp.Matrix(10, 1, lambda k_, _: sp.Rational(2, k_ + 1) if k_ % 2 == 0 else 0)
    ws = list(Vm.LUsolve(mom))                                  # exact rational weights, exact for degree <= 9
    def at(e, mu0):
        return sp.expand(e.subs({sp.tan(th): sp.sqrt(1 - mu0 ** 2) / mu0, sp.cot(th): mu0 / sp.sqrt(1 - mu0 ** 2)}).subs({sp.sin(th): sp.sqrt(1 - mu0 ** 2), sp.cos(th): mu0}).subs(th, sp.acos(mu0)))
    def proj(e):     # exact l = 2 projection (integrand polynomial in cos(theta) of degree <= 9)
        return sp.expand(sum(sp.Rational(5, 2) * wi * (3 * xi ** 2 - 1) / 2 * at(e, xi) for xi, wi in zip(xs, ws)))
    nrm = sp.exp(nu) * (1 + 2 * s ** 2 * h2 * P2) - r ** 2 * (1 - mu ** 2) * s ** 2 * (1 - w) ** 2
    lnut = sp.expand(sp.series(-sp.log(nrm) / 2, s, 0, 3).removeO()).coeff(s, 2)
    p2expr = sp.simplify(sp.Rational(5, 2) * sp.integrate(sp.expand(lnut * P2), (mu, -1, 1)))
    mu0 = sp.Rational(3, 10); mu1 = sp.Rational(7, 10)
    dP2 = lambda m: -3 * m * sp.sqrt(1 - m * m)          # dP2/dtheta
    eq_rt = at(E[(1, 2)][2], mu0) / dP2(mu0); eq_rt_b = at(E[(1, 2)][2], mu1) / dP2(mu1)
    dif = E[(2, 2)][2] - E[(3, 3)][2]
    eq_dif = at(dif, mu0) / (1 - mu0 ** 2); eq_dif_b = at(dif, mu1) / (1 - mu1 ** 2)
    P2v = lambda m: (3 * m * m - 1) / 2
    rr0, rr1, rr2 = [at(E[(1, 1)][2], m_) for m_ in (mu0, mu1, sp.Rational(1, 2))]
    eq_rr = sp.expand((rr0 - rr1) / (P2v(mu0) - P2v(mu1)))            # l = 2 part (O(Omega^2) has only l = 0, 2)
    eq_rr_b = sp.expand((rr0 - rr2) / (P2v(mu0) - P2v(sp.Rational(1, 2))))
    subsP = {p2: p2expr}
    H1, K1 = sp.symbols("H1 K1"); Msym = sp.Symbol("m2s")
    rep = {sp.diff(h2, r): H1, sp.diff(k2, r): K1, m2: Msym}
    sy = sp.symbols("r nu nu1 lam lam1 w w1 eps P dedp h2 k2")
    def plain(e):
        e = e.subs(subsP).subs(rep)
        e = e.subs({sp.diff(nu, r): sy[2], sp.diff(lam, r): sy[4], sp.diff(w, r): sy[6]})
        return e.subs({nu: sy[1], lam: sy[3], w: sy[5], eps: sy[7], P: sy[8], dedp: sy[9], h2: sy[10], k2: sy[11]})
    eqs = [plain(e) for e in (eq_rt, eq_dif, eq_rr)]; chk = [plain(e) for e in (eq_rt_b, eq_dif_b, eq_rr_b)]
    for e in eqs + chk:
        assert not e.atoms(sp.Derivative) and not e.has(th), e.atoms(sp.Derivative)
    Am, bm = sp.linear_eq_to_matrix(eqs, [H1, K1, Msym])
    fA = sp.lambdify(sy, Am, "numpy", cse=True); fb = sp.lambdify(sy, bm, "numpy", cse=True)
    fc = sp.lambdify(list(sy) + [H1, K1, Msym], sp.Matrix(chk + eqs), "numpy", cse=True)
    fp2 = sp.lambdify(sy, plain(p2expr), "numpy")
    def solve3(*a):
        return np.linalg.solve(np.array(fA(*a), float), np.array(fb(*a), float).ravel())
    _C.update(solve3=solve3, check=fc, P2=fp2, p2expr=p2expr)
    return _C

def Q22(z):
    return 1.5 * (z * z - 1) * math.log((z + 1) / (z - 1)) - (3 * z ** 3 - 5 * z) / (z * z - 1)

class HT:
    def __init__(self, st, rbig_fac=300.0):
        import route2_tal as R2
        C = equations(); self.st = st; varpi, I = R2.frame_drag(st); self.I = I; self.J = I     # Omega = 1
        M, R = st.M, st.R
        def wbar(r):   # omega / Omega and derivative
            if r <= R:
                e = 1e-6 * r; return 1 - varpi(r), -(varpi(r + e) - varpi(r - e)) / (2 * e)
            return 2 * I / r ** 3, -6 * I / r ** 4
        self.wbar = wbar
        def bgf(r):
            fl = st.fields(np.array([r])); nu, nu1, lam, lam1, eps, p = [float(x[0]) for x in fl[:6]]
            if r < R and eps > 0:
                e = 1e-5 * r; f2 = st.fields(np.array([r - e, r + e])); de = f2[4][1] - f2[4][0]; dp = f2[5][1] - f2[5][0]
                dedp = de / dp if dp != 0 else 0.0
            else:
                dedp = 0.0; eps = 0.0; p = 0.0
            w, w1 = wbar(r); return nu, nu1, lam, lam1, w, w1, eps, p, dedp
        self.bgf = bgf
        def rhs(r, y, src):
            nu, nu1, lam, lam1, w, w1, eps, p, dedp = bgf(r)
            if not src: w, w1 = 1.0, 0.0      # homogeneous: no rotation source (wbar = 1 -> varpi = 0)
            a = (r, nu, nu1, lam, lam1, w, w1, eps, p, dedp, y[0], y[1])
            x = C["solve3"](*a); return [x[0], x[1]]
        r0 = st.r_start * 10; rb = rbig_fac * R; opts = dict(method="DOP853", rtol=1e-11, atol=1e-16, dense_output=True)
        pts = [r0, R, rb]
        def integ(y0, src):
            s1 = solve_ivp(lambda r, y: rhs(r, y, src), pts[:2], y0, **opts); s2 = solve_ivp(lambda r, y: rhs(r, y, src), pts[1:], s1.y[:, -1], **opts)
            return s1, s2
        self.part = integ([0.0, 0.0], True); self.hom = integ([r0 ** 2, -r0 ** 2], False)
        hp = self.part[1].y[0, -1]; hh = self.hom[1].y[0, -1]; self.A = -hp / hh
        # Hartle exterior fit: h2 = J^2 (1/(M r^3) + 1/r^4) + K Q22(r/M - 1)
        Ks = []
        for fac in (1.5, 2.0, 3.0, 5.0):
            rr = fac * R; h = self.h2k2(rr)[0]; Ks.append((h - self.J ** 2 * (1 / (M * rr ** 3) + 1 / rr ** 4)) / Q22(rr / M - 1))
        self.K = float(np.mean(Ks)); self.K_spread = float((max(Ks) - min(Ks)) / abs(np.mean(Ks)))
        self.Q = -(self.J ** 2 / M + 1.6 * self.K * M ** 3)
        chi = self.J / M ** 2; self.Qbar = -self.Q / (M ** 3 * chi ** 2); self.Ibar = I / M ** 3
        lq = math.log(self.Qbar); self.Ibar_YY = math.exp(1.35 + 0.697 * lq - 0.143 * lq ** 2 + 0.0994 * lq ** 3 - 0.0124 * lq ** 4)   # Yagi & Yunes 2013 I-Q fit
    def h2k2(self, r):
        i = 0 if r <= self.st.R else 1
        return self.part[i].sol(r) + self.A * self.hom[i].sol(r)
    def fields(self, r):
        """h2, k2, m2, p2, h2', k2' at r (per Omega^2)."""
        C = equations(); nu, nu1, lam, lam1, w, w1, eps, p, dedp = self.bgf(r); h, k = self.h2k2(r)
        a = (r, nu, nu1, lam, lam1, w, w1, eps, p, dedp, h, k)
        x = C["solve3"](*a); res = np.array(C["check"](*a, *x), float).ravel()
        return dict(h2=h, k2=k, m2=float(x[2]), p2=float(C["P2"](*a)), h1=float(x[0]), k1=float(x[1]), dedp=dedp, shape_res=res)

if __name__ == "__main__":
    import sigma_prime as SPm, sp_core as S, json, sys
    if "--check" in sys.argv:     # Ibar, Qbar of all 24 stars against r2full.json; I-Q fit (Yagi-Yunes 2013, quoted accuracy about 1 %) and exterior constant
        rows = [q for q in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "r2full.json")))["rows"] if q["bench"] == "new"]; bad = 0
        for q in rows:
            st = S.StarEOS(SPm.make_eos(q["eos"]), q["M"], SPm.ALPHA_Y, name=q["eos"]); ht = HT(st)
            good = abs(ht.Ibar / q["Ibar"] - 1) < 1e-8 and abs(ht.Qbar / q["Qbar"] - 1) < 1e-8 and abs(ht.Ibar / ht.Ibar_YY - 1) < 1.5e-2 and ht.K_spread < 1e-6
            bad += not good
        print("ht check", "PASS" if not bad else "FAIL", "%d stars" % len(rows)); sys.exit(1 if bad else 0)
    for e, m in (("SLy", 1.4), ("SLy", 2.0), ("H4", 1.2)):
        st = S.StarEOS(SPm.make_eos(e), m, SPm.ALPHA_Y, name=e); ht = HT(st)
        rs = max(float(np.max(np.abs(ht.fields(x)["shape_res"][:3]))) / (1e-30 + max(abs(ht.fields(x)["h2"]), 1e-30)) for x in (0.3 * st.R, 0.7 * st.R, 1.5 * st.R))
        print(e, m, "C %.3f Ibar %.3f Qbar %.4f Ibar(YY13 fit of Qbar) %.3f rel %.2e  K-spread %.1e  shape-res %.1e" % (st.C, ht.Ibar, ht.Qbar, ht.Ibar_YY, ht.Ibar / ht.Ibar_YY - 1, ht.K_spread, rs))
