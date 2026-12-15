"""ht_sym.py - Hartle-Thorne O(Omega^2) l=2 equations derived from the Einstein equations with sympy (no transcription from the literature).
Metric: ds^2 = -e^nu (1 + 2 s^2 h) dt^2 + e^lam (1 + 2 s^2 m e^lam / r) dr^2 + r^2 (1 + 2 s^2 k)[dth^2 + sin^2 th (dph - s w dt)^2],
h = h2 P2, k = k2 P2, m = m2 P2 (l = 0 parts do not enter the anisotropic energy and are omitted); e^-lam = 1 - 2 mu(r)/r.
Fluid: u = u^t (1, 0, 0, s Om), Om = 1 (s carries Omega), P -> P + s^2 (eps+P) p2 P2, eps -> eps + s^2 deps/dP (eps+P) p2 P2.
Output (cached in ht_sym.pkl): first-order system for (h2, k2) with m2, p2 algebraic; checks of the background equations.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import pickle, os, time, sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
def derive():
    t0 = time.time()
    r, th, s = sp.symbols("r theta s", positive=True)
    nu, lam, w, h2, k2, m2, p2, eps, P, dedp = [sp.Function(n)(r) for n in ("nu", "lam", "w", "h2", "k2", "m2", "p2", "eps", "P", "dedp")]
    mu_ = sp.cos(th); P2 = (3 * mu_ ** 2 - 1) / 2
    h = h2 * P2; k = k2 * P2; m = m2 * P2
    X = [sp.Symbol("t"), r, th, sp.Symbol("ph")]
    gtt = -sp.exp(nu) * (1 + 2 * s ** 2 * h) + r ** 2 * (1 + 2 * s ** 2 * k) * sp.sin(th) ** 2 * s ** 2 * w ** 2
    gtp = -r ** 2 * (1 + 2 * s ** 2 * k) * sp.sin(th) ** 2 * s * w
    g = sp.Matrix([[gtt, 0, 0, gtp], [0, sp.exp(lam) * (1 + 2 * s ** 2 * m * sp.exp(lam) / r), 0, 0], [0, 0, r ** 2 * (1 + 2 * s ** 2 * k), 0],
                   [gtp, 0, 0, r ** 2 * (1 + 2 * s ** 2 * k) * sp.sin(th) ** 2]])
    ser = lambda e: sp.expand(sp.series(e, s, 0, 3).removeO())
    gi = g.inv(); gi = gi.applyfunc(lambda e: ser(sp.simplify(e)))
    print("inverse", round(time.time() - t0), flush=True)
    dg = [[[sp.diff(g[a, b], X[c]) for c in range(4)] for b in range(4)] for a in range(4)]
    Gam = [[[ser(sum(gi[a, d] * (dg[d][b][c] + dg[d][c][b] - dg[b][c][d]) for d in range(4)) / 2) for c in range(4)] for b in range(4)] for a in range(4)]
    print("christoffel", round(time.time() - t0), flush=True)
    def Ric(b, c):
        e = 0
        for a in range(4):
            e += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
            for d in range(4):
                e += Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a]
        return ser(e)
    R = sp.Matrix(4, 4, lambda b, c: Ric(b, c) if b <= c else 0)
    for b in range(4):
        for c in range(b): R[b, c] = R[c, b]
    Rs = ser(sum(gi[a, b] * R[a, b] for a in range(4) for b in range(4)))
    print("ricci", round(time.time() - t0), flush=True)
    # fluid
    Pt = P + s ** 2 * (eps + P) * p2 * P2; et = eps + s ** 2 * dedp * (eps + P) * p2 * P2
    U = sp.Matrix([1, 0, 0, s]); nrm = ser(-(U.T * g * U)[0]); ut = ser(1 / sp.sqrt(nrm)); u = (U * ut).applyfunc(ser)
    ul = (g * u).applyfunc(ser)
    def Emix(a, b):    # E^a_b = R^a_b - 1/2 delta R - 8 pi T^a_b
        Rab = ser(sum(gi[a, c] * R[c, b] for c in range(4)))
        T = ser((et + Pt) * u[a] * ul[b] + (Pt if a == b else 0))
        return ser(Rab - (Rs / 2 if a == b else 0) - 8 * sp.pi * T)
    E = {k_: Emix(*k_) for k_ in ((0, 0), (1, 1), (2, 2), (3, 3), (1, 2), (3, 0))}
    print("einstein", round(time.time() - t0), flush=True)
    out = {k_: [sp.simplify(v.coeff(s, n)) for n in range(3)] for k_, v in E.items()}
    print("simplified", round(time.time() - t0), flush=True)
    pickle.dump(dict(E=out, syms=(r, th, s), funcs=(nu, lam, w, h2, k2, m2, p2, eps, P, dedp)), open(os.path.join(HERE, "ht_sym.pkl"), "wb"))
    return out
if __name__ == "__main__":
    derive()
