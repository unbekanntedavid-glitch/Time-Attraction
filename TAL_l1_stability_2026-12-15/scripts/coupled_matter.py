#!/usr/bin/env python3
"""coupled_matter.py - does the matter response change the l = 1 growth rates?  Gyroscopic aether-matter model.
derive_l1_dynamics.py D3: the TAL coupling of a fluid element (velocity v relative to the static observer, v = e^{-nu/2} d xi/dt for a
displacement xi) to the aether tilt w is, at O(phi) and quadratic order, L_c = m phi |w - v|^2 - (m phi / 2) |v|^2 per unit rest mass;
m -> (eps + p) as in the scan's TAL term.  The w^2 part is already in H (the scan's static operator); the new pieces are the cross term
-2 m phi w.v (velocity-coordinate coupling: gyroscopic) and a small change of the matter inertia.  Matter displacement
xi = U(r) cos th e_r - V(r) sin th e_th on the interior nodes, inertia (eps + p) e^{-nu}, restoring potential (eps + p) e^{-nu} Omega_f^2 |xi|^2
with one model frequency Omega_f (the true l = 1 fluid operator is not built; Omega_f is scanned over 0 .. 1 km^-1, which spans
g-modes to p-modes; Omega_f = 0 is a free fluid with the translation zero mode).
Equations: M_a w'' + H w + K^T xi' = 0 ,  M_m xi'' - K w' + V_m xi = 0.  For a real growth rate s > 0, eliminating xi gives the
symmetric nonlinear problem T(s) w = 0,  T(s) = H + s^2 M_a + s^2 K^T (s^2 M_m + V_m)^{-1} K , T increasing in s.
  (i) first-order shift (exact to O(K^2)): ds = - s v.dT.v / (2 s^2 v.M_a.v) with v the uncoupled mode (sparse solves only);
  (ii) direct: the number of negative eigenvalues of T(s) equals inertia(S(s)) - n_m for the symmetric block matrix
       S = [[H + s^2 M_a, s K^T], [s K, -(s^2 M_m + V_m)]]; bisection in s on that count (dense Jacobi-scaled eigvalsh).
'boost' multiplies K (1, 10, 30) to show that the shift scales as K^2 (second order in the TAL coupling); at boost 1000 the first-order
shift exceeds the rate itself (work/t9.py), so larger boosts are not used.
(Shift-invert Arnoldi on the linearised pencil did not converge here: the matter block has n_m-fold degenerate eigenvalues +-i Omega_f.)
Usage: python3 coupled_matter.py -> results/coupled_matter.json;  python3 coupled_matter.py --check (first-order shift of one case, 1e-8)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spla, scipy.linalg as sla
import l1core as C
OUT = os.path.join(TOP, "results", "coupled_matter.json")
PTS = [("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), ("SLy", 1.4, 1e-5, 1e-8, 1.228741e-7), ("H4", 1.4, 1e-5, 1e-8, 1.7366e-7), ("H4", 1.4, 1e-5, 1e-8, 2.441524e-7)]
OMF = [0.0, 1e-3, 1e-2, 1e-1, 1.0]
DIRECT = [(0.0, 1.0), (0.0, 10.0), (0.0, 30.0), (1e-1, 10.0)]     # (Omega_f, boost) for the direct bisection

def element_matrix(st, t, dens_fn, comps):
    n = 2 * t.size; rows, cols, vals = [], [], []; dt = np.diff(t); idx = np.arange(t.size - 1)
    for s in (0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3)):
        r = np.exp(t[:-1] + s * dt); base = dens_fn(r) * (0.5 * dt * r); Nf = (1 - s, s)
        for a in range(2):
            for b in range(2):
                for comp, fac in comps:
                    rows.append(2 * (idx + a) + comp); cols.append(2 * (idx + b) + comp); vals.append(fac * base * Nf[a] * Nf[b])
    return sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))

def build(p, N=1200):
    s = C.System(p[0], p[1], C.cpl_from(*p[2:5]), N=N); st = s.st; t = s.t; nb = s.H.shape[0]
    fl = st.fields
    ep = lambda r: np.where(r < st.R, fl(r)[4] + fl(r)[5], 0.0)
    vol = lambda r: np.exp(0.5 * (fl(r)[0] + fl(r)[2])) * r * r
    enu = lambda r: np.exp(-fl(r)[0])
    phi = lambda r: np.where(r < st.R, fl(r)[6], 0.0)
    ang = [(0, 2.0 / 3.0), (1, 4.0 / 3.0)]
    Mm = element_matrix(st, t, lambda r: 2 * math.pi * ep(r) * vol(r) * enu(r), ang) / C.SCALE
    kap = lambda r: 2 * math.pi * vol(r) * ep(r) * phi(r)
    Kc = element_matrix(st, t, lambda r: 2.0 * kap(r) * np.exp(-0.5 * fl(r)[0]), ang) / C.SCALE
    dM = element_matrix(st, t, lambda r: kap(r) * enu(r), ang) / C.SCALE
    im = np.where(np.repeat(s.r < st.R, 2))[0]
    return s, Mm[im][:, im].tocsc(), dM[im][:, im].tocsc(), Kc[im][:, :nb].tocsc()

def first_order_shift(s, Mm, dM, Kc, v, sig, omf, boost=1.0):
    K = boost * Kc; A = (sig ** 2 * (Mm + dM) + omf ** 2 * Mm).tocsc()
    u = K @ v; z = spla.spsolve(A, u); dT = sig ** 2 * float(u @ z)
    return -dT / (2.0 * sig * float(v @ (s.Mm @ v)))

def neg_T(s, Mm, dM, Kc, sv, omf, boost):
    H = s.H + sv ** 2 * s.Mm; K = (boost * Kc).toarray(); B = (sv ** 2 * (Mm + dM) + omf ** 2 * Mm).toarray()
    S = np.block([[H, sv * K.T], [sv * K, -B]]); d = np.sqrt(np.abs(np.diag(S))); ev = sla.eigvalsh(S / d[:, None] / d[None, :])
    return int(np.sum(ev < 0)) - B.shape[0]

def direct_rate(s, Mm, dM, Kc, sig0, omf, boost, j=0, rel=1e-9):
    lo, hi = 0.5 * sig0, 1.5 * sig0
    assert neg_T(s, Mm, dM, Kc, lo, omf, boost) > j and neg_T(s, Mm, dM, Kc, hi, omf, boost) <= j
    while hi - lo > rel * hi:
        mid = 0.5 * (lo + hi)
        if neg_T(s, Mm, dM, Kc, mid, omf, boost) > j: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def run_point(p):
    s, Mm, dM, Kc = build(p); n0, ev = s.lowest_omega2(None, rel=1e-12)
    neg = [e for e in ev if e < 0]; sig0 = [math.sqrt(-e) for e in neg]
    F = s.st.fields(np.linspace(s.st.r_start, s.st.R * 0.999, 2000))
    o = dict(eos=p[0], M=p[1], c1=p[2], c14=p[3], c2=p[4], sturm_n0=n0, sigma_uncoupled_per_km=sig0, phi_max_in_star=float(np.max(np.abs(F[6]))),
             first_order=[], direct=[])
    if not sig0:      # stable point: T(s) = H + s^2 M_a + (PSD) has no negative eigenvalue for any s > 0 when H > 0; checked on a grid
        o["neg_T_on_s_grid"] = {("%.0e" % sv): neg_T(s, Mm, dM, Kc, sv, 0.0, 30.0) for sv in (1e-4, 1e-3, 1e-2, 1e-1, 1.0)}
        return o
    for j, (e, sg) in enumerate(zip(neg, sig0)):
        v, rq, res = s.eigvec(e) if j == 0 else (None, None, None)
        if j > 0:              # j-th mode: inverse iteration at its own eigenvalue
            v, rq, res = s.eigvec(e)
        for omf in OMF:
            ds = first_order_shift(s, Mm, dM, Kc, v, sg, omf)
            o["first_order"].append(dict(mode=j, Omega_f=omf, sigma0=sg, dsigma=ds, rel_shift=ds / sg))
    for omf, b in DIRECT:
        if True:
            sd = direct_rate(s, Mm, dM, Kc, sig0[0], omf, b, rel=1e-8)
            v, _, _ = s.eigvec(neg[0]); ds1 = first_order_shift(s, Mm, dM, Kc, v, sig0[0], omf, b)
            o["direct"].append(dict(Omega_f=omf, boost=b, sigma_direct=sd, rel_shift_direct=sd / sig0[0] - 1, rel_shift_first_order=ds1 / sig0[0]))
    return o

if __name__ == "__main__":
    if "--check" in sys.argv:
        ref = json.load(open(OUT)); k = "%s_%.1f_c1=%.3e_c14=%.3e_c2=%.6e" % PTS[0]; r = ref[k]
        s, Mm, dM, Kc = build(PTS[0]); n0, ev = s.lowest_omega2(1, rel=1e-12); sg = math.sqrt(-ev[0]); v, _, _ = s.eigvec(ev[0])
        ds = first_order_shift(s, Mm, dM, Kc, v, sg, 1e-2); rr = [q for q in r["first_order"] if q["mode"] == 0 and q["Omega_f"] == 1e-2][0]["dsigma"]
        ok = abs(ds / rr - 1) < 1e-6; print("coupled_matter check", "PASS" if ok else "FAIL", ds, rr); sys.exit(0 if ok else 1)
    D = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for p in PTS:
        k = "%s_%.1f_c1=%.3e_c14=%.3e_c2=%.6e" % p
        if k in D: continue
        t0 = time.time(); o = run_point(p); o["runtime_s"] = time.time() - t0; D[k] = o
        tmp = OUT + ".tmp"; json.dump(D, open(tmp, "w"), indent=1); os.replace(tmp, OUT)
        print(time.strftime("%H:%M:%S"), k, json.dumps(o), flush=True)
