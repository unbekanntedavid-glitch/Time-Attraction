#!/usr/bin/env python3
"""item2_summary.py - item 2 summary: aether-only alpha2-hat at the new benchmark.  Reads results/item2/*.json (coupling scan and
grid refinement, item2_aether_only.py), inputs/validation/comparison_48.csv (24 new-benchmark cases, independent code and v3) and
inputs/rescue/floor_refine.json (converged-floor study of the rescue package, copied read-only).  Fits A(c14) = a0 + a1 c14 for
SLy 1.4.  Writes results/item2_summary.json.  --check: recompute and compare.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, csv, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results"); INP = os.path.join(HERE, "..", "inputs")
def build():
    runs = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(RES, "item2", "*.json"))) if "check_ref" not in f]
    scan = sorted([r for r in runs if r["eos"] == "SLy" and abs(r["M"] - 1.4) < 1e-9 and r["grid"] == "base" and abs(r["c"][1] - 4e-6) < 1e-15], key=lambda r: r["c14"])
    x = np.array([r["c14"] for r in scan]); y = np.array([r["aether_only_coord"] for r in scan]); A = np.vstack([np.ones_like(x), x]).T
    co, res, *_ = np.linalg.lstsq(A, y, rcond=None); fit_rms = float(np.sqrt(np.mean((A @ co - y) ** 2)))
    rows = [r for r in csv.DictReader(open(os.path.join(INP, "validation", "comparison_48.csv"))) if r["bench"] == "new"]
    mine = [float(r["aether_only"]) for r in rows]; v3 = [float(r["aether_only_v3"]) for r in rows]
    fr = json.load(open(os.path.join(INP, "rescue", "floor_refine.json")))
    return dict(scan=[dict(c14=r["c14"], c2=r["c"][1], A_coord=r["aether_only_coord"], A_v3param=r["aether_only_v3param"]) for r in scan],
                fit=dict(a0=float(co[0]), slope=float(co[1]), rms=fit_rms), other_runs=[{k: r[k] for k in ("eos", "M", "c14", "c", "grid", "aether_only_coord", "aether_only_v3param")} for r in runs if r not in scan],
                new_bench_24=dict(mine_min=min(mine), mine_max=max(mine), n_negative_mine=sum(v < 0 for v in mine), v3_min=min(v3), v3_max=max(v3), n_positive_v3=sum(v > 0 for v in v3),
                                  cases=[dict(eos=r["eos"], M=float(r["M"]), mine=float(r["aether_only"]), v3=float(r["aether_only_v3"])) for r in rows]),
                rescue_floor_refine=fr)
if __name__ == "__main__":
    fn = os.path.join(RES, "item2_summary.json"); d = build()
    if "--check" in sys.argv:
        ref = json.load(open(fn)); ok = abs(ref["fit"]["slope"] / d["fit"]["slope"] - 1) < 1e-10
        print("item2_summary check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(d, open(fn, "w"), indent=1)
    print(json.dumps({k: d[k] for k in ("scan", "fit", "other_runs")}, indent=0)); print({k: v for k, v in d["new_bench_24"].items() if k != "cases"})
