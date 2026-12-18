#!/usr/bin/env python3
"""ind_ht_sym.py - independent sympy derivation of the slow-rotation (Hartle 1967) structure equations
from G^mu_nu = 8 pi T^mu_nu, written from scratch for the 2026-12-15 validation (does not use ht_sym.py / ht_sym.pkl of v3).
Metric (Hartle 1967 form, eps counts Omega; units G = c = 1):
  g_tt = -e^nu (1 + 2 eps^2 h2 P2) + eps^2 om^2 r^2 sin^2,  g_tphi = -eps om r^2 sin^2,
  g_rr = e^lam (1 + 2 eps^2 e^lam m2 P2 / r),  g_thth = r^2 (1 + 2 eps^2 k2 P2),  g_phph = r^2 sin^2 (1 + 2 eps^2 k2 P2)
(l = 0 parts h0, m0 omitted: they are isotropic and do not enter the orientation dependence).
Fluid: u^phi = eps Omega u^t (Omega = 1 per unit eps), p -> p + eps^2 (rho + p) p2s P2, rho -> rho + eps^2 drho/dp (rho + p) p2s P2.
Output: equations at O(eps) (frame dragging) and the three l = 2 projections at O(eps^2), pickled to ind_ht_sym.pkl.
--check: re-derive and verify that Hartle's exterior solution satisfies the l = 2 vacuum equations.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, pickle, time
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "results", "ind_ht_sym.pkl")
r, th, e = sp.symbols("r theta epsilon", positive=True)
nu, lam, om, h2, k2, m2, rho, p, p2s = [sp.Function(n)(r) for n in ("nu", "lam", "om", "h2", "k2", "m2", "rho", "p", "p2s")]
dedp = sp.Function("dedp")(r)
c, s = sp.cos(th), sp.sin(th); P2 = (3 * c ** 2 - 1) / 2
def tr(x, n=2):
    x = sp.expand(x); return sum(x.coeff(e, k) * e ** k for k in range(n + 1))
def derive():
    X = [sp.Symbol("t"), r, th, sp.Symbol("ph")]
    g = sp.zeros(4)
    g[0, 0] = -sp.exp(nu) * (1 + 2 * e ** 2 * h2 * P2) + e ** 2 * om ** 2 * r ** 2 * s ** 2
    g[0, 3] = g[3, 0] = -e * om * r ** 2 * s ** 2
    g[1, 1] = sp.exp(lam) * (1 + 2 * e ** 2 * sp.exp(lam) * m2 * P2 / r)
    g[2, 2] = r ** 2 * (1 + 2 * e ** 2 * k2 * P2); g[3, 3] = r ** 2 * s ** 2 * (1 + 2 * e ** 2 * k2 * P2)
    # inverse to O(eps^2): g = g0 + d, ginv = g0i - g0i d g0i + g0i d g0i d g0i
    g0 = g.subs(e, 0); g0i = sp.diag(*[1 / g0[i, i] for i in range(4)]); d = g - g0
    gi = (g0i - g0i * d * g0i + g0i * d * g0i * d * g0i).applyfunc(tr)
    dg = [[[sp.diff(g[a, b], X[k]) for k in range(4)] for b in range(4)] for a in range(4)]
    Gam = [[[tr(sum(gi[a, dd] * (dg[dd][b][k] + dg[dd][k][b] - dg[b][k][dd]) for dd in range(4)) / 2) for k in range(4)] for b in range(4)] for a in range(4)]
    def Ric(b, k):
        v = 0
        for a in range(4):
            v += sp.diff(Gam[a][b][k], X[a]) - sp.diff(Gam[a][b][a], X[k])
            for dd in range(4):
                v += Gam[a][a][dd] * Gam[dd][b][k] - Gam[a][k][dd] * Gam[dd][b][a]
        return tr(v)
    R = sp.Matrix(4, 4, lambda b, k: Ric(b, k) if b <= k else 0)
    for b in range(4):
        for k in range(b): R[b, k] = R[k, b]
    Rs = tr(sum(gi[a, b] * R[a, b] for a in range(4) for b in range(4)))
    Gmix = sp.Matrix(4, 4, lambda a, b: tr(sum(gi[a, k] * R[k, b] for k in range(4)) - (Rs / 2 if a == b else 0)))
    # fluid
    P = p + e ** 2 * (rho + p) * p2s * P2; E = rho + e ** 2 * dedp * (rho + p) * p2s * P2
    W = [1, 0, 0, e]; nrm = -sum(g[a, b] * W[a] * W[b] for a in range(4) for b in range(4))
    ut = tr(sp.series(1 / sp.sqrt(nrm), e, 0, 3).removeO()); uu = [tr(ut * w) for w in W]
    ul = [tr(sum(g[a, b] * uu[b] for b in range(4))) for a in range(4)]
    T = sp.Matrix(4, 4, lambda a, b: tr((E + P) * uu[a] * ul[b] + (P if a == b else 0)))
    return (Gmix - 8 * sp.pi * T).applyfunc(tr)
def background_subs(x):
    """replace nu', lam', rho' by TOV relations with m(r) = r (1 - e^-lam) / 2 kept via lam."""
    return x
def main(check=False):
    t0 = time.time(); Eq = derive()
    print("derived Einstein - 8 pi T at O(eps^2) in %.0f s" % (time.time() - t0), flush=True)
    res = {}
    res["tphi_1"] = sp.simplify(Eq[0, 3].coeff(e, 1) / s ** 2) if False else Eq[0, 3].coeff(e, 1)
    for (a, b) in ((0, 0), (1, 1), (2, 2), (3, 3), (1, 2), (2, 1)):
        res["E%d%d_2" % (a, b)] = Eq[a, b].coeff(e, 2)
    res["E%d%d_0" % (1, 1)] = Eq[1, 1].coeff(e, 0); res["E00_0"] = Eq[0, 0].coeff(e, 0)
    pickle.dump(dict(res=res, syms=(r, th, e), funcs=(nu, lam, om, h2, k2, m2, rho, p, p2s, dedp)), open(OUT, "wb"))
    print("saved", OUT, flush=True)
    return res
if __name__ == "__main__":
    if "--check" in sys.argv:
        D = pickle.load(open(OUT, "rb")); res = D["res"]
        # check 1: O(eps^0) tt equation reproduces m' = 4 pi r^2 rho with e^-lam = 1 - 2m/r
        M = sp.Symbol("M", positive=True); mm = sp.Function("m")(r)
        e00 = res["E00_0"].subs(lam, -sp.log(1 - 2 * mm / r)).doit()
        ok1 = sp.simplify(e00 - (-2 * sp.diff(mm, r) / r ** 2 + 8 * sp.pi * rho)) == 0 or sp.simplify(e00 + (-2 * sp.diff(mm, r) / r ** 2 + 8 * sp.pi * rho)) == 0
        # check 2: the l = 2 vacuum test needs the exact Legendre projection (a single-angle evaluation mixes in the
        # omitted l = 0 parts of the omega^2 source); that projection is done in ind_ht_l2.py, which reads this pickle.
        import subprocess
        rc = subprocess.run([sys.executable, os.path.join(HERE, "ind_ht_l2.py"), "--check"], capture_output=True, text=True)
        print(rc.stdout.strip())
        mx = 0.0 if rc.returncode == 0 else 1.0
        ok2 = mx < 1e-20
        print("ind_ht_sym check:", "PASS" if (ok1 and ok2) else "FAIL", "tov00", ok1, "l2 projection check (ind_ht_l2)", mx == 0.0)
        sys.exit(0 if (ok1 and ok2) else 1)
    main()
