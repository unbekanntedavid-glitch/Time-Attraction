#!/usr/bin/env python3
"""Resonance diagnostic for the (0,3) aether field a3 of o4_route2.py (H4 new benchmark, item 1).
Builds the same discretised a3 problem as O4.solve_a3 (no b solve), and decomposes the a3 response
energy S* = 1/2 G.c = -1/2 sum_k (u_k.G)^2/lambda_k over the eigenmodes of the diagonally scaled
symmetric stiffness matrix. Reports the dominant mode (eigenvalue, share of S*, radial node count),
the number of negative eigenvalues (an eigenvalue crossing zero changes this count) and S*.
Usage: python3 o4_resonance.py --eos H4 --M 1.27 [--grid g2|g3|g4]   ;  --check (fast SLy 1.4 coarse run)
Writes results/item1_o4/resonance_<eos>_<M>_<grid>.json"""
import os, sys, json, time, argparse, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import o4_route3 as O
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "item1_o4")
GRIDS = dict(g2=dict(nth=12, nph=8, npan=6, nout=20, nseg=160), g3=dict(nth=16, nph=8, npan=8, nout=30, nseg=200),
             g4=dict(nth=20, nph=12, npan=10, nout=40, nseg=260), chk=dict(nth=8, nph=8, npan=4, nout=12, nseg=120))
def analyse(eos, M, grid, bench="new", cpl=None, aether_only=False):
    t0 = time.time(); gp = GRIDS[grid]
    o = O.O4(eos, M, bench, rout=200.0, verbose=False, cpl=cpl, aether_only=aether_only, **gp); o.scalar_fields()
    # identical Q, g as O4.solve_a3
    base = o.cfg_known()
    def mk2(vals, ders, slot):
        if slot: return dict(phi=True, a3slot=(0, 1), a31=vals[0], a33=vals[1], a31_1=ders[0], a33_1=ders[1])
        c = dict(base); c.update(a31=vals[0], a33=vals[1], a31_1=ders[0], a33_1=ders[1]); return c
    Q, g = o.quad_form(mk2, 2, 0.0, 1, 7, 1, (1, 3, (0, 2)), (0, 6), base)
    K = 2; Bv, Bd = o.basis(); nb = Bv.shape[1]
    Mq = np.zeros((o.n, 2 * K, K * nb))
    for k in range(K): Mq[:, k, k * nb:(k + 1) * nb] = Bv; Mq[:, K + k, k * nb:(k + 1) * nb] = Bd
    Kmat = np.einsum("q,qai,abq,qbj->ij", o.wr, Mq, Q, Mq, optimize=True); Gv = np.einsum("q,qai,aq->i", o.wr, Mq, g, optimize=True)
    Ks = 0.5 * (Kmat + Kmat.T); d = 1 / np.sqrt(np.abs(np.diag(Ks))); A = Ks * d[:, None] * d[None, :]; Gs = Gv * d
    lam, U = np.linalg.eigh(A); proj = U.T @ Gs
    contrib = -0.5 * proj ** 2 / lam; Sstar = float(contrib.sum())
    c = d * np.linalg.solve(A, -Gs); S_direct = float(0.5 * Gv @ c)      # Jacobi-scaled direct solve
    order = np.argsort(-np.abs(contrib)); k0 = int(order[0])
    # radial profile of the dominant mode inside the star: nodes of a31 and a33
    cm = d * U[:, k0]; rin = np.linspace(0.02, 0.999, 400) * o.st.R
    from scipy.interpolate import BSpline
    # knot vector exactly as in O4.basis (o4_route3: degree spline_k, repeated interior knots from knot_mult)
    e = o.edges; kd = getattr(o, "spline_k", 3); mult = getattr(o, "knot_mult", None)
    inner = list(e[1:-1]) if mult is None else [x for x in e[1:-1] for _ in range(int(mult(x)))]
    t = np.concatenate([[e[0]] * (kd + 1), inner, [e[-1]] * (kd + 1)])
    prof = []
    for k in range(K):
        cc = np.zeros(len(t) - kd - 1); cc[:nb] = cm[k * nb:(k + 1) * nb]; prof.append(BSpline(t, cc, kd, extrapolate=False)(rin))
    nodes = [int(np.sum(np.diff(np.sign(p[np.abs(p) > 1e-12 * np.max(np.abs(p))])) != 0)) for p in prof]
    # interior peak location of the dominant mode (fraction of R)
    amp = np.sqrt(prof[0] ** 2 + prof[1] ** 2); rpk = float(rin[int(np.argmax(amp))] / o.st.R)
    res = dict(eos=eos, M=M, grid=grid, gp=gp, cpl=list(o.m.cpl), aether_only=aether_only, n=int(lam.size), n_neg=int(np.sum(lam < 0)), S_star=Sstar, S_star_direct=S_direct,
               dom_lambda=float(lam[k0]), dom_share=float(contrib[k0] / Sstar), dom_nodes_a31_a33=nodes, dom_peak_r_over_R=rpk,
               second_lambda=float(lam[order[1]]), second_share=float(contrib[order[1]] / Sstar),
               min_abs_lambda=float(np.min(np.abs(lam))), lam_sorted_abs_5=[float(x) for x in sorted(np.abs(lam))[:5]],
               C=o.st.C, R=o.st.R, t=time.time() - t0)
    return res
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--eos", default="H4"); ap.add_argument("--M", type=float, default=1.27)
    ap.add_argument("--grid", default="g3"); ap.add_argument("--cpl", default=""); ap.add_argument("--tag", default=""); ap.add_argument("--aether_only", action="store_true"); ap.add_argument("--check", action="store_true"); ap.add_argument("--write-ref", action="store_true")
    a = ap.parse_args(); os.makedirs(RES, exist_ok=True)
    if a.check:
        r = analyse("SLy", 1.4, "chk"); fn = os.path.join(RES, "resonance_check_ref.json")
        if a.write_ref: json.dump(r, open(fn, "w"), indent=1)
        ref = json.load(open(fn))
        ok = abs(r["S_star"] / ref["S_star"] - 1) < 1e-8 and abs(r["S_star"] / r["S_star_direct"] - 1) < 1e-6 and r["n_neg"] == ref["n_neg"]
        print("o4_resonance check:", "PASS" if ok else "FAIL", r["S_star"], ref["S_star"]); sys.exit(0 if ok else 1)
    r = analyse(a.eos, a.M, a.grid, cpl=[float(v) for v in a.cpl.split(",")] if a.cpl else None, aether_only=a.aether_only)
    json.dump(r, open(os.path.join(RES, "resonance_%s_%.3f.%s%s.json" % (a.eos, a.M, a.grid, ("_" + a.tag) if a.tag else "")), "w"), indent=1)
    print(json.dumps({k: v for k, v in r.items() if k != "gp"}), flush=True)
