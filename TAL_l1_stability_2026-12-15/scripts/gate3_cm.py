#!/usr/bin/env python3
"""Gate 3, attempt 6: the remaining largest real no-aether eigenvalue and the l = 1 translation (zero mode).
For both stars and N = 1200, 2400, 4800 (scheme of attempt 5: SBP staggered fluid, regular-centre metric, TAL_CORE = 1e-3):
  - residual of the discrete s = 0 operator Q0 on the GR translation (coupled_mol.translation_vector), relative to the term sizes,
  - overlap (mass-weighted cosine, fluid part; plain cosine, H2) of the eigenvector of the largest real no-aether eigenvalue with it,
  - largest no-aether eigenvalues without and with the centre-of-mass condition (coupled_mol.cm_condition),
  - aether-on pencil eigenvalue next to the Laplace-domain s_coupled without and with it.
Output results/gate3_cm.json (run per N: python3 gate3_cm.py 1200 ...; merged); --check recomputes H4 N = 1200.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys, warnings, numpy as np; warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "gate3_cm.json")

def tops(CM, Q, targets=(0.002, 0.01, 0.05), k=10):
    z = []
    for tg in targets:
        try: s, V = CM.eig_near(Q, tg, k=k); z += [(complex(a), V[:, i]) for i, a in enumerate(s)]
        except Exception: pass
    z.sort(key=lambda q: -q[0].real); return z

def one(star, N):
    import coupled_mol as CM
    CM.STAG = CM.REG = CM.FIX0 = True; CM.CORE = 1e-3; CM.CMC = False
    P, O = CM.point(star, N); Q = CM.pencil(O); y = CM.translation_vector(P, O)
    res = float(np.linalg.norm(Q[0] @ y) / np.linalg.norm(abs(Q[0]) @ abs(y)))
    T = tops(CM, Q); real = [t for t in T if abs(t[0].imag) < 1e-7]   # real part of the complex pair allowed to be found as +-1e-8 i
    o = dict(N=N, translation_residual_Q0=res, top_plain=[[t[0].real, t[0].imag] for t in T[:4]])
    oW, mW = O["cols"]["W"]; oV, mV = O["cols"]["Vh"]; o2, m2 = O["cols"]["H2"]; ns = O["ns"]; r = P.rg
    w = (P.bg["eps0"][:ns] + P.bg["p0"][:ns]) * r[:ns] ** 3
    if real:
        s, v = real[0]; v = v.real
        wf = np.r_[np.interp(O["rW"], r[:ns], w), w]; a = np.r_[v[oW:oW + mW], v[oV:oV + mV]]; b = np.r_[y[oW:oW + mW], y[oV:oV + mV]]
        o["largest_real_no_aether"] = s.real
        o["cos_fluid_translation"] = float(abs(np.sum(wf * a * b)) / np.sqrt(np.sum(wf * a * a) * np.sum(wf * b * b)))
        o["cos_H2_translation"] = float(abs(v[o2:o2 + m2] @ y[o2:o2 + m2]) / np.linalg.norm(v[o2:o2 + m2]) / np.linalg.norm(y[o2:o2 + m2]))
    try: s0, sc = CM.s_coupled(P)
    except ValueError: sc = None     # no real coupled Laplace root at this N (SLy N = 1200)
    o["s_coupled_laplace"] = sc
    if sc is not None:
        s, V = CM.eig_near(CM.pencil(O, aether=True), sc, k=12); o["pencil_plain"] = float(s[np.argmin(abs(s - sc))].real)
    CM.cm_condition(P, O)
    o["top_cm"] = [[t[0].real, t[0].imag] for t in tops(CM, CM.pencil(O))[:4]]
    if sc is not None:
        s, V = CM.eig_near(CM.pencil(O, aether=True), sc, k=12); o["pencil_cm"] = float(s[np.argmin(abs(s - sc))].real)
        o["rel_pencil_cm_vs_plain"] = o["pencil_cm"] / o["pencil_plain"] - 1
    return o

if __name__ == "__main__":
    if "--check" in sys.argv:
        R = json.load(open(OUT)); k = "H4_c1=1e-3/N=1200"; a = one("H4_c1=1e-3", 1200); b = R[k]
        ok = all(abs(a[x] - b[x]) <= 1e-9 + 1e-6 * abs(b[x]) for x in ("translation_residual_Q0", "pencil_cm"))
        print("gate3_cm check", "PASS" if ok else "FAIL", "(largest no-aether eigenvalue and its overlap: see gate3_topeigs)"); sys.exit(0 if ok else 1)
    Ns = [int(x) for x in sys.argv[1:]] or [1200, 2400, 4800]; part = {}
    for star in ("H4_c1=1e-3", "SLy_c1=1e-2"):
        for N in Ns:
            part["%s/N=%d" % (star, N)] = one(star, N); print(star, N, json.dumps(part["%s/N=%d" % (star, N)]), flush=True)
    import fcntl
    with open(OUT + ".lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX); D = json.load(open(OUT)) if os.path.exists(OUT) else {}; D.update(part)
        json.dump(dict(sorted(D.items())), open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)
    print("gate3_cm done")
