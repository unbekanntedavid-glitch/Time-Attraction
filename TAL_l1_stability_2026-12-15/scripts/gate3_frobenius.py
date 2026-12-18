"""Gate 3, attempt 5: local Frobenius analysis of the E_H0 constraint for H2 at the centre (l = 1, gauge K = h0 = h1 = 0).
Near r0:  alpha r H2' + c0 H2 = S,  S = c_W (W - Vh) + c_W1 W' + ...  The indicial exponent of the homogeneous branch is -c0 r / c1
(= -2: the irregular branch); the fluid enters S as c_W (W - Vh) with c_Vh = -c_W, so a violation of the l = 1 regularity W - Vh = O(r^2)
at single nodes drives the r^-2 branch outward of them.  The regular branch is the forced solution: c_W ~ r with W - Vh = O(r^2) and c_W1 ~ r^2 with
W' = O(r) give S ~ r^3 and H2 ~ r^3.  Output results/gate3_frobenius.json; --check recomputes."""
import json, os, sys, warnings, numpy as np; warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "gate3_frobenius.json")
def run():
    import coupled_mol as CM, l1metric as L1, extra_checks as EC
    out = {}
    for st in CM.CASES:
        P = L1.Point(EC.MS_(), *CM.CASES[st], N=1200); CM.fix_first_node(P); r = P.rg; i = np.arange(20)
        co = lambda f, k: P.MS.coef("E_H0", (f, k), r, 0.0, P.bg, P.cpl, P.kT)
        c0, c1, cw, cv, cw1 = co("H2", 0), co("H2", 1), co("W", 0), co("Vh", 0), co("W", 1)
        ind = -(c0 * r / c1)[i]
        pw = lambda c: float(np.polyfit(np.log(r[i]), np.log(np.abs(c[i])), 1)[0])
        out[st] = dict(indicial_exponent_min=float(ind.min()), indicial_exponent_max=float(ind.max()),
                       W_minus_Vh_structure=float(np.max(np.abs(cw[i] + cv[i]) / np.abs(cw[i]))),
                       power_of_c_W=pw(cw), power_of_c_W1=pw(cw1), power_of_c1_H2=pw(c1))
    return out
if __name__ == "__main__":
    D = run()
    if "--check" in sys.argv:
        R = json.load(open(OUT)); ok = all(abs(D[s][k] - R[s][k]) <= 1e-9 + 1e-6 * abs(R[s][k]) for s in D for k in D[s])
        print("gate3_frobenius check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(D, open(OUT, "w"), indent=1); print(json.dumps(D))
