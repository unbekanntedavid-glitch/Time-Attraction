#!/usr/bin/env python3
"""r2f_sym.py - pointwise Einstein-aether Lagrangian density on a general stationary, axisymmetric metric
    ds^2 = A dt^2 + 2 E dt dphi + B dr^2 + Ct dth^2 + D dphi^2,   A, B, Ct, D, E functions of (r, th),
for an aether u^r = Wr/sqrt(B), u^th = Wt/sqrt(Ct), u^phi = Wp/sqrt(D), u^t from u.u = -1 (future directed).
Returns the density  ell = sqrt(-g) K^{ab}_{mn} nabla_a u^m nabla_b u^n  (stationary fields, d_t = 0) as a function of the 12 local
variables (W, d_r W, d_th W, d_phi W) and the metric parameters (values and first r, th derivatives), with its gradient and Hessian
in the local variables (lambdified, common subexpressions eliminated).  The stationary aether extremises int ell dr dth dphi.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, pickle, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "r2f_sym_cache.pkl")
MET = ["A", "B", "Ct", "D", "E"]

def derive():
    t0 = time.time()
    r, th, ph = sp.symbols("r th ph", real=True)
    X = [sp.Symbol("t"), r, th, ph]
    Mf = {k: sp.Function(k)(r, th) for k in MET}
    Wf = [sp.Function(k)(r, th, ph) for k in ("Wr", "Wt", "Wp")]
    A, B, Ct, D, E = [Mf[k] for k in MET]
    G = sp.Matrix([[A, 0, 0, E], [0, B, 0, 0], [0, 0, Ct, 0], [E, 0, 0, D]])
    det_tp = A * D - E ** 2
    Gi = sp.Matrix([[D / det_tp, 0, 0, -E / det_tp], [0, 1 / B, 0, 0], [0, 0, 1 / Ct, 0], [-E / det_tp, 0, 0, A / det_tp]])
    def d(e, a):
        return 0 if a == 0 else sp.diff(e, X[a])
    Gam = [[[sum(Gi[m, k] * (d(G[k, a], b) + d(G[k, b], a) - d(G[a, b], k)) for k in range(4)) / 2 for b in range(4)] for a in range(4)] for m in range(4)]
    up = Wf[2] / sp.sqrt(D)
    W2 = Wf[0] ** 2 + Wf[1] ** 2 + Wf[2] ** 2
    tau = (-E * up - sp.sqrt(E ** 2 * up ** 2 - A * (1 + W2))) / A
    U = [tau, Wf[0] / sp.sqrt(B), Wf[1] / sp.sqrt(Ct), up]
    Dm = [[d(U[m], a) + sum(Gam[m][a][b] * U[b] for b in range(4)) for m in range(4)] for a in range(4)]   # Dm[a][m] = nabla_a u^m
    Dl = [[sum(G[m, n] * Dm[a][n] for n in range(4)) for m in range(4)] for a in range(4)]                 # nabla_a u_m
    T1 = sum(Gi[a, b] * Dm[a][m] * Dl[b][m] for a in range(4) for b in range(4) for m in range(4) if Gi[a, b] != 0)
    T2 = sum(Dm[a][a] for a in range(4)) ** 2
    T3 = sum(Dm[a][m] * Dm[m][a] for a in range(4) for m in range(4))
    acc = [sum(U[a] * Dm[a][m] for a in range(4)) for m in range(4)]
    T4 = sum(G[m, n] * acc[m] * acc[n] for m in range(4) for n in range(4) if G[m, n] != 0)
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4", real=True)
    sqg = sp.sqrt(-det_tp * B * Ct)
    ell = sqg * (c1 * T1 + c2 * T2 + c3 * T3 - c4 * T4)
    # replace functions and derivatives by plain symbols
    loc = sp.symbols("Wr Wt Wp Wr_r Wt_r Wp_r Wr_th Wt_th Wp_th Wr_ph Wt_ph Wp_ph", real=True)
    rep = {}
    for i, w in enumerate(Wf):
        rep[sp.Derivative(w, r)] = loc[3 + i]; rep[sp.Derivative(w, th)] = loc[6 + i]; rep[sp.Derivative(w, ph)] = loc[9 + i]
    par = []
    for k in MET:
        s0, sr, st = sp.symbols("%s %s_r %s_th" % (k, k, k), real=True)
        rep[sp.Derivative(Mf[k], r)] = sr; rep[sp.Derivative(Mf[k], th)] = st; par += [s0, sr, st]
    rep2 = {Wf[i]: loc[i] for i in range(3)}; rep2.update({Mf[k]: sp.Symbol(k, real=True) for k in MET})
    ell = ell.subs(rep).subs(rep2)
    # sanity: no functions left
    assert not ell.atoms(sp.Function) - {f for f in ell.atoms(sp.Function) if f.func in (sp.sin, sp.cos)}, ell.atoms(sp.Function)
    print("ell built %.1f s, ops %d" % (time.time() - t0, sp.count_ops(ell)))
    return dict(ell=ell, loc=list(loc), par=par, c=[c1, c2, c3, c4], tau=tau, r=r, th=th)

def lambdified():
    """(ell, grad, hess) numpy functions of (loc..., par..., c...) ; cached on disk as sympy objects."""
    if os.path.exists(CACHE):
        S = pickle.load(open(CACHE, "rb"))
    else:
        t0 = time.time(); d = derive()
        ell, loc = d["ell"], d["loc"]
        grad = [sp.diff(ell, v) for v in loc]
        hess = [[sp.diff(grad[i], loc[j]) for j in range(i, 12)] for i in range(12)]
        S = dict(ell=ell, grad=grad, hess=hess, loc=loc, par=d["par"], c=d["c"])
        pickle.dump(S, open(CACHE, "wb")); print("derivatives %.1f s" % (time.time() - t0))
    args = S["loc"] + S["par"] + S["c"]
    fe = sp.lambdify(args, S["ell"], "numpy", cse=True)
    fg = sp.lambdify(args, S["grad"], "numpy", cse=True)
    flat = [h for row in S["hess"] for h in row]
    fh = sp.lambdify(args, flat, "numpy", cse=True)
    return fe, fg, fh, S

if __name__ == "__main__":
    t0 = time.time(); fe, fg, fh, S = lambdified(); print("ready %.1f s" % (time.time() - t0))
