#!/usr/bin/env python3
"""item3_analyse.py - item 3: cause of the 0.1-0.4 % residual between the v3 total (DOI 10.5281/zenodo.25229897) and the
independent Route 2 code.  Reads results/item3/*.json (v3 code re-run with panel edges at the EOS boundaries, finer
quadrature, halved Richardson steps; produced by item3_v3_panels.py), the 48-case comparison table of the 2026-12-15
validation (read-only input copied to inputs/validation/comparison_48.csv) and the independent radial-refinement runs
(results/ind_route2_*_e16.json).  Writes results/item3_summary.json.  --check: recompute and compare with the stored summary.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, csv, glob
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results"); INP = os.path.join(HERE, "..", "inputs", "validation")
def load():
    rows = list(csv.DictReader(open(os.path.join(INP, "comparison_48.csv"))))
    out = []
    for r in rows:
        tag = "%s_%s_%s" % (r["eos"], r["M"], r["bench"]); f = os.path.join(RES, "item3", tag + "_eosb1_h1_v3.json")
        if not os.path.exists(f): continue
        d = json.load(open(f)); mine = float(r["total_coord"]); v3 = float(r["total_v3"]); v3b = d["self"]["total"]
        e = dict(eos=r["eos"], M=float(r["M"]), bench=r["bench"], mine_coord=mine, mine_v3param=float(r["total_v3param"]), v3_original=v3, v3_eos_edges=v3b,
                 rel_v3_original=v3 / mine - 1, rel_v3_eos_edges=v3b / mine - 1,
                 btal_diff_original=(float(r["b_tal_v3"]) - float(r["b_tal"])) / mine, btal_diff_eos_edges=(d["self"]["b_tal"] - float(r["b_tal"])) / mine)
        fe = os.path.join(RES, "ind_route2_%s_%.2f_%s_e16.json" % (r["eos"], float(r["M"]), r["bench"]))
        if os.path.exists(fe):
            de = json.load(open(fe)); e["mine_e16_coord"] = de["decomposition"]["coord/self"]["total"]; e["mine_e16_v3param"] = de["decomposition"]["v3/self"]["total"]
            e["rel_v3_eos_edges_vs_e16"] = v3b / e["mine_e16_coord"] - 1
        out.append(e)
    extra = {}
    for f in sorted(glob.glob(os.path.join(RES, "item3", "*.json"))):
        n = os.path.basename(f)[:-5]
        if n.endswith("eosb1_h1_v3"): continue
        extra[n] = json.load(open(f))["self"]["total"]
    import statistics as S
    a = [abs(e["rel_v3_original"]) for e in out]; b = [abs(e["rel_v3_eos_edges"]) for e in out]
    summ = dict(n_cases=len(out), max_abs_rel_original=max(a), max_abs_rel_eos_edges=max(b), mean_rel_original=S.mean(e["rel_v3_original"] for e in out),
                mean_rel_eos_edges=S.mean(e["rel_v3_eos_edges"] for e in out), rms_rel_original=(S.mean(x * x for x in a)) ** 0.5, rms_rel_eos_edges=(S.mean(x * x for x in b)) ** 0.5,
                max_abs_btal_original=max(abs(e["btal_diff_original"]) for e in out), max_abs_btal_eos_edges=max(abs(e["btal_diff_eos_edges"]) for e in out))
    return dict(summary=summ, cases=out, v3_variants=extra)
if __name__ == "__main__":
    fn = os.path.join(RES, "item3_summary.json"); d = load()
    if "--check" in sys.argv:
        ref = json.load(open(fn)); ok = abs(ref["summary"]["max_abs_rel_eos_edges"] - d["summary"]["max_abs_rel_eos_edges"]) < 1e-12 and ref["summary"]["n_cases"] == d["summary"]["n_cases"]
        print("item3_analyse check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(d, open(fn, "w"), indent=1); print(json.dumps(d["summary"], indent=1)); print(json.dumps(d["v3_variants"], indent=1))
    for e in d["cases"]:
        if abs(e["rel_v3_eos_edges"]) > 1e-3 or "mine_e16_coord" in e: print(e["eos"], e["M"], e["bench"], "%.4f%% -> %.4f%%" % (100 * e["rel_v3_original"], 100 * e["rel_v3_eos_edges"]), "e16: %.4f%%" % (100 * e["rel_v3_eos_edges_vs_e16"]) if "mine_e16_coord" in e else "")
