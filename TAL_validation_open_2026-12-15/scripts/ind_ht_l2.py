#!/usr/bin/env python3
"""ind_ht_l2.py - exact l = 2 projections of the independently derived O(eps^2) equations (ind_ht_sym.pkl) and the
O(eps) frame-dragging equation, reduced to a first-order system for (h2, v2 = h2 + k2) with m2 algebraic.
Equations used: r-theta (E12), theta-theta minus phi-phi (E22 - E33), rr (E11) - l = 2 parts by exact Legendre projection;
tt (E00) and theta-theta + phi-phi are kept as independent residual checks. Second derivatives of nu and om are removed with
the TOV and frame-dragging equations. Output: results/ind_ht_l2.pkl (lambdified-ready sympy expressions).
--check: Hartle-Thorne exterior solution (both the J^2 part and the K Q22 part) satisfies the reduced system exactly.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results")
D = pickle.load(open(os.path.join(RES, "ind_ht_sym.pkl"), "rb")); res = D["res"]; r, th, e = D["syms"]
nu, lam, om, h2, k2, m2, rho, p, p2s, dedp = D["funcs"]; mu = sp.Symbol("mu")
def proj(ex):
    ex = ex.subs({sp.tan(th): sp.sqrt(1 - mu ** 2) / mu, sp.cot(th): mu / sp.sqrt(1 - mu ** 2)}).subs({sp.sin(th): sp.sqrt(1 - mu ** 2), sp.cos(th): mu})
    return sp.expand(sp.Rational(5, 2) * sp.integrate(sp.expand(ex * (3 * mu ** 2 - 1) / 2), (mu, -1, 1)))
def build():
    # frame dragging: O(eps) t-phi equation; omega here is the metric function, wbar = 1 - om (Omega = 1)
    fd = sp.expand(res["tphi_1"])
    fd = fd.subs({sp.sin(th): sp.Symbol("S")}).subs(sp.Symbol("S"), 1)   # angular factor sin^2 cancels
    om2 = sp.solve(fd, sp.diff(om, r, 2))[0]
    # background: e^-lam = 1 - 2 m/r ; nu' from the rr O(1) equation
    nu1 = sp.solve(res["E11_0"], sp.diff(nu, r))[0]
    # p' = -(rho + p) nu'/2 ; lam' from tt O(1): lam' = (8 pi r^2 rho e^lam + 1 - e^lam)/r
    lam1 = sp.solve(res["E00_0"], sp.diff(lam, r))[0]
    nu2 = sp.diff(nu1, r).subs({sp.diff(p, r): -(rho + p) * nu1 / 2, sp.diff(lam, r): lam1})
    def red(x):
        x = x.subs(sp.diff(om, r, 2), om2).subs(sp.diff(nu, r, 2), nu2)
        return x
    rt = red(res["E12_2"].subs(th, sp.Symbol("TH")))
    rt = sp.simplify(rt / (-3 * sp.cos(sp.Symbol("TH")) * sp.sin(sp.Symbol("TH"))))
    dif = red(proj(res["E22_2"] - res["E33_2"])); rr = red(proj(res["E11_2"]))
    tt = red(proj(res["E00_2"])); sm = red(proj(res["E22_2"] + res["E33_2"]))
    # fluid: p2s from the rigid-rotation first integral, delta p/(rho+p) = delta ln u^t (l = 2 part)
    p2e = -h2 - r ** 2 * sp.exp(-nu) * (1 - om) ** 2 / 3
    out = {}
    for k_, v in (("rt", rt), ("dif", dif), ("rr", rr), ("tt", tt), ("sum", sm)):
        out[k_] = sp.expand(v.subs(p2s, p2e))
    return out, p2e, nu1, lam1, om2
if __name__ == "__main__":
    out, p2e, nu1, lam1, om2 = build()
    for k_, v in out.items():
        print(k_, sorted(str(a) for a in v.atoms(sp.Derivative)))
    pickle.dump(dict(eqs=out, p2e=p2e, nu1=nu1, lam1=lam1, om2=om2, syms=(r,), funcs=(nu, lam, om, h2, k2, m2, rho, p, dedp)), open(os.path.join(RES, "ind_ht_l2.pkl"), "wb"))
    if "--check" in sys.argv:
        M = sp.Symbol("M", positive=True); J, K = sp.symbols("J K"); z = r / M - 1
        Q22 = sp.Rational(3, 2) * (z ** 2 - 1) * sp.log((z + 1) / (z - 1)) - (3 * z ** 3 - 5 * z) / (z ** 2 - 1)
        Q21 = sp.sqrt(z ** 2 - 1) * ((3 * z ** 2 - 2) / (z ** 2 - 1) - sp.Rational(3, 2) * z * sp.log((z + 1) / (z - 1)))
        h2e = J ** 2 * (1 / (M * r ** 3) + 1 / r ** 4) + K * Q22
        v2e = -J ** 2 / r ** 4 + K * 2 * M / sp.sqrt(r * (r - 2 * M)) * Q21
        sub = {nu: sp.log(1 - 2 * M / r), lam: -sp.log(1 - 2 * M / r), om: 2 * J / r ** 3, rho: 0, p: 0, dedp: 0}
        s2 = {h2: h2e, k2: v2e - h2e}
        exd = out["dif"].subs(sub).subs(s2).doit(); m2sol = -exd.subs(m2, 0) / sp.diff(exd, m2)
        mx = 0.0
        import random
        for k_ in ("rt", "rr", "tt", "sum"):
            ex = out[k_].subs(sub).subs(s2).subs(m2, m2sol).doit()
            f = sp.lambdify((r, M, J, K), ex, "mpmath")
            for rv, Jv, Kv in ((3.1, 0.37, 0.81), (7.0, 0.2, -0.5), (25.0, 0.9, 0.3)):
                mx = max(mx, abs(complex(f(rv, 1.0, Jv, Kv))))
        print("ind_ht_l2 check:", "PASS" if mx < 1e-12 else "FAIL", "max exterior residual %.2e" % mx)
        sys.exit(0 if mx < 1e-12 else 1)
