"""Gate 3, attempt 3 diagnostic: is the fluid block of the no-aether pencil (fluid rows, fluid columns; metric columns dropped)
symmetric and semi-definite in the energy weights?  SBP staggered fluid (coupled_mol.staggerize) vs the colocated fluid of attempt 2.
Output results/gate3_attempts.json; --check recomputes and compares (rel. 1e-6 on the asymmetry, abs 1e-12 on eigenvalues)."""
import json, os, sys, warnings, numpy as np; warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "gate3_attempts.json")

def fluid_block(stag, star="H4_c1=1e-3", N=1200):
    import coupled_mol as CM
    CM.STAG = stag; CM.REG = stag; CM.FIX0 = stag; CM.CORE = 0.0; CM.CMC = False   # attempt-3 diagnostic: fluid block without the core rows
    P, O = CM.point(star, N); Q = CM.pencil(O); n, ns = O["n"], O["ns"]; nr = len(CM.USE) * n
    K = Q[0][nr:, 3 * n:].toarray(); M = Q[2][nr:, 3 * n:].toarray(); d = np.diag(M).copy()
    bg = P.bg; r = P.rg[:ns]; w0 = bg["eps0"][:ns] + bg["p0"][:ns]
    if stag:
        Bn = w0 * r ** 2 * np.exp((bg["lam0"][:ns] + bg["nu0"][:ns]) / 2)
        D = np.r_[O["stag_weights"]["face"], O["stag_weights"]["node"] * 2 * Bn / np.exp(bg["nu0"][:ns])]
    else:
        wq = np.zeros(ns); dr = np.diff(r); wq[:-1] += 0.5 * dr; wq[1:] += 0.5 * dr; D = np.r_[wq, wq]
    keep = np.abs(d) > 0
    S = (D[keep] / d[keep])[:, None] * K[np.ix_(keep, keep)]
    asym = float(np.linalg.norm(S - S.T) / np.linalg.norm(S)); ev = np.linalg.eigvalsh(0.5 * (S + S.T))
    return dict(rel_asymmetry=asym, sym_part_eig_min=float(ev.min()), sym_part_eig_max=float(ev.max()), rows=int(keep.sum()))

def run():
    return {"H4_c1=1e-3/N=1200": {"sbp_staggered": fluid_block(True), "colocated_attempt2": fluid_block(False)}}

if __name__ == "__main__":
    D = run()
    if "--check" in sys.argv:
        R = json.load(open(OUT)); ok = True
        for k in D:
            for s in D[k]:
                a, b = D[k][s], R[k][s]
                ok &= abs(a["rel_asymmetry"] - b["rel_asymmetry"]) <= 1e-6 * max(abs(b["rel_asymmetry"]), 1e-12) + 1e-14
                ok &= abs(a["sym_part_eig_min"] - b["sym_part_eig_min"]) <= 1e-12 + 1e-6 * abs(b["sym_part_eig_min"])
        print("gate3_attempts check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(D, open(OUT, "w"), indent=1); print(json.dumps(D))
