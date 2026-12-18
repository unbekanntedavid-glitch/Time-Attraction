"""Gate 3, attempt 5 credibility check of the centre regularity rows (coupled_mol.core_regular: Vh = W for r < TAL_CORE R).
For TAL_CORE = 0 (pre-remedy), 5e-4, 1e-3, 2e-3 at N = 2400, 4800, both stars:
  - number of fluid nodes inside the core (the regularity statement W - Vh = O(r^2) needs the core to be resolved),
  - largest real eigenvalue of the no-aether pencil,
  - frozen-metric sigma (independent of the fluid rows by construction) and Laplace-domain s_coupled,
  - eigenvalue of the aether-on pencil next to s_coupled (physical coupled mode).
Output results/gate3_core_sensitivity.json; --check recomputes H4 N=2400 at TAL_CORE = 1e-3."""
import json, os, sys, time, warnings, numpy as np; warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "gate3_core_sensitivity.json")
CORES = (0.0, 5e-4, 1e-3, 2e-3); NS = (2400, 4800)

def one(star, N, core):
    import coupled_mol as CM
    CM.STAG = CM.REG = CM.FIX0 = True; CM.CORE = core; CM.CMC = False   # attempt-5 scheme (before the centre-of-mass condition)
    P, O = CM.point(star, N); s0, sc = CM.s_coupled(P)
    top = CM.top_eigs(O, targets=(0.002, 0.01, 0.05), k=10)
    Q = CM.pencil(O, aether=True); s, V = CM.eig_near(Q, sc, k=12); i = int(np.argmin(np.abs(s - sc)))
    r = P.rg[:P.ns]; R = P.R
    return dict(core=core, N=N, core_nodes=int(O.get("core_nodes", 0)), core_r_over_R=core, first_node_r_over_R=float(r[0] / R),
                top_real_eig_no_aether=max(z[0] for z in top), sigma_frozen=s0, s_coupled_laplace=sc,
                pencil_eig_near_s_coupled=[float(s[i].real), float(s[i].imag)], rel_pencil_vs_laplace=float(s[i].real / sc - 1))

TOL_PHYS = 1e-4     # tolerance for the physical eigenvalues (relative)
def summarize(D):
    """Generated summary: (1) spread of the no-aether top eigenvalue over TAL_CORE > 0, (2) physical eigenvalues vs pre-remedy (core = 0),
    (3) core node count per N (the grid is uniform in ln r, so a fixed core radius holds a node count proportional to N)."""
    S = {}
    for star in ("H4_c1=1e-3", "SLy_c1=1e-2"):
        for N in NS:
            rows = {c: D.get("%s/N=%d/core=%g" % (star, N, c)) for c in CORES}
            if any(v is None for v in rows.values()): continue
            b = rows[0.0]; on = [rows[c] for c in CORES if c > 0]
            tops = [v["top_real_eig_no_aether"] for v in on]
            S["%s/N=%d" % (star, N)] = dict(
                top_no_aether_by_core={("%g" % c): rows[c]["top_real_eig_no_aether"] for c in CORES},
                top_spread_ratio=max(tops) / min(tops),
                core_nodes_by_core={("%g" % c): rows[c]["core_nodes"] for c in CORES if c > 0},
                min_core_nodes=min(v["core_nodes"] for v in on),
                max_rel_sigma_frozen_vs_pre=max(abs(v["sigma_frozen"] / b["sigma_frozen"] - 1) for v in on),
                max_rel_pencil_vs_pre=max(abs(v["pencil_eig_near_s_coupled"][0] / b["pencil_eig_near_s_coupled"][0] - 1) for v in on),
                max_abs_rel_pencil_vs_laplace=max(abs(v["rel_pencil_vs_laplace"]) for v in rows.values()),
                pre_remedy_abs_rel_pencil_vs_laplace=abs(b["rel_pencil_vs_laplace"]))
    if not S: return {}
    V = list(S.values())
    return dict(cases=S, tol_phys=TOL_PHYS,
                physical_unchanged=all(v["max_rel_sigma_frozen_vs_pre"] <= TOL_PHYS and v["max_rel_pencil_vs_pre"] <= TOL_PHYS for v in V),
                max_rel_physical_vs_pre=max(max(v["max_rel_sigma_frozen_vs_pre"], v["max_rel_pencil_vs_pre"]) for v in V),
                max_abs_rel_pencil_vs_laplace=max(v["max_abs_rel_pencil_vs_laplace"] for v in V),
                max_pre_remedy_abs_rel_pencil_vs_laplace=max(v["pre_remedy_abs_rel_pencil_vs_laplace"] for v in V),
                top_insensitive=all(v["top_spread_ratio"] <= 1.25 for v in V),
                max_top_spread_ratio=max(v["top_spread_ratio"] for v in V),
                min_core_nodes=min(v["min_core_nodes"] for v in V))

def run(D):
    for star in ("H4_c1=1e-3", "SLy_c1=1e-2"):
        for N in NS:
            for c in CORES:
                k = "%s/N=%d/core=%g" % (star, N, c)
                if k in D or k == "summary": continue
                t0 = time.time(); D[k] = one(star, N, c); D[k]["seconds"] = round(time.time() - t0)
                print(k, json.dumps(D[k]), flush=True); json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)
    return D

if __name__ == "__main__":
    if "--check" in sys.argv:
        # reproducible quantities only: the shift-invert lists of the largest no-aether eigenvalues depend on the ARPACK start vector
        # (before it was fixed in coupled_mol.eig_near), so top_real_eig_no_aether is not compared; the reproducible extraction of the
        # largest real part is checked by gate3_topeigs.py --check.
        R = json.load(open(OUT)); ok0 = R.get("summary") == summarize({x: y for x, y in R.items() if x != "summary"})
        import coupled_mol as CM
        a_ = one("H4_c1=1e-3", 2400, 1e-3); b_ = R["H4_c1=1e-3/N=2400/core=0.001"]
        ok = ok0 and a_["core_nodes"] == b_["core_nodes"] and all(abs(a_[x] - b_[x]) <= 1e-9 + 1e-6 * abs(b_[x]) for x in ("s_coupled_laplace", "sigma_frozen"))
        for c in (0.0, 5e-4, 2e-3):     # physical aether-on pencil eigenvalue unchanged across the core sizes (tolerance 1e-4)
            x_ = one("H4_c1=1e-3", 2400, c); y_ = one("H4_c1=1e-3", 2400, 1e-3)
            ok = ok and abs(x_["pencil_eig_near_s_coupled"][0] / y_["pencil_eig_near_s_coupled"][0] - 1) <= 1e-4
        print("gate3_core_sensitivity check", "PASS" if ok else "FAIL", "physical_unchanged", R["summary"].get("physical_unchanged"), "min_core_nodes", R["summary"].get("min_core_nodes"))
        sys.exit(0 if ok else 1)
    D = json.load(open(OUT)) if os.path.exists(OUT) else {}
    D.pop("summary", None)
    if "--summarize" not in sys.argv: run(D)
    D["summary"] = summarize(D); json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)
    print(json.dumps({k: v for k, v in D["summary"].items() if k != "cases"})); print("core sensitivity done")
