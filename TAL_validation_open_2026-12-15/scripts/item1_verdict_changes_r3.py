#!/usr/bin/env python3
"""item1_verdict_changes_r3.py - verdict changes between revision r2 (o4_route2.py, limits 1.5e-8 / 2.5e-8) and revision r3
(o4_route3.py, limits 1.64e-8 / 2.61e-8) for the 14-point rescue grid (36 stars) and the benchmarks.
Inputs: results/r2_reference/item1_rescue_summary_r2.json, results/r2_reference/item1_o4_summary_r2.json (the r2 summaries, as
generated in r2) and the current results/item1_rescue/summary.json, results/item1_o4/summary.json.
For the single-pulsar tests the r3 worst-star ratio is also given at the r2 limits, so that a change caused by the code can be told
apart from a change caused by the limits.  The combined test uses the same Monte Carlo in both revisions (1.6e-9 for equal values).
Output: results/verdict_changes_r3.json.   Usage: python3 item1_verdict_changes_r3.py [--check]
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.join(HERE, "..")
LIM2 = {"J1744": 1.5e-8, "B1937": 2.5e-8}
def J(p): return json.load(open(os.path.join(TOP, p)))
def point(v, lim):
    o = {}
    for p in ("J1744", "B1937"):
        o[p] = dict(status=v[p + "_status"], worst_ratio=v[p + "_max_ratio"], n_reliable=v.get(p + "_n_reliable"), worst_star=v[p + "_worst"]["star"],
                    worst_total=v[p + "_worst"]["total"], ratio_at_r2_limit=v[p + "_max_ratio"] * lim[p] / LIM2[p])
    o["combined"] = dict(status=v["comb_status"], min_ratio=v["comb_min_ratio"], max_ratio=v["comb_max_ratio"])
    o["combined_noae4"] = dict(status=v.get("comb_noae4_status"), min_ratio=v.get("comb_noae4_min_ratio"), max_ratio=v.get("comb_noae4_max_ratio"))
    o["max_abs_ae4_J1744"] = v.get("max_abs_ae4_J1744"); o["max_abs_ae4_B1937"] = v.get("max_abs_ae4_B1937")
    o["max_abs_k4TI_Om2_B1937"] = v.get("max_abs_k4TI_Om2_B1937")
    return o
def build():
    R2, R3 = J("results/r2_reference/item1_rescue_summary_r2.json"), J("results/item1_rescue/summary.json")
    l3 = {"J1744": R3["limits"]["J1744-1134"], "B1937": R3["limits"]["B1937+21"]}
    out = dict(limits_r2=dict(J1744=1.5e-8, B1937=2.5e-8, combined=1.6e-9), limits_r3=dict(J1744=l3["J1744"], B1937=l3["B1937"], combined=1.6e-9),
               rescue={}, changes=[], benchmarks={})
    for key in R2["points"]:
        if key not in R3["points"] or "all36" not in R3["points"][key]:
            out["rescue"][key] = dict(r3="missing"); out["changes"].append(dict(point=key, test="all", r2="present", r3="missing")); continue
        a = point(R2["points"][key]["all36"]["verdict"], {"J1744": 1.5e-8, "B1937": 2.5e-8}); b = point(R3["points"][key]["all36"]["verdict"], l3)
        out["rescue"][key] = dict(r2=a, r3=b)
        for t in ("J1744", "B1937", "combined", "combined_noae4"):
            if a[t]["status"] != b[t]["status"]:
                out["changes"].append(dict(point=key, test=t, r2=a[t]["status"], r3=b[t]["status"]))
    B2, B3 = J("results/r2_reference/item1_o4_summary_r2.json"), J("results/item1_o4/summary.json")
    for k in ("verdict_bench_new", "verdict_bench_old", "verdict_zs", "verdict_mm"):
        v2, v3 = B2.get(k), B3.get(k)
        def red(v, limJ, limB):
            if not v: return None
            return dict(n=v["n"], J1744_ratio=[v["J1744_min_abs"] / limJ, v["J1744_max_abs"] / limJ], B1937_ratio=[v["B1937_min_abs"] / limB, v["B1937_max_abs"] / limB],
                        combined_ratio=[v["combined_ratio_min"], v["combined_ratio_max"]], n_unreliable_J1744=v["n_unreliable_J1744"], n_unreliable_B1937=v["n_unreliable_B1937"])
        out["benchmarks"][k] = dict(r2=red(v2, 1.5e-8, 2.5e-8), r3=red(v3, l3["J1744"], l3["B1937"]))
    out["n_changes"] = len(out["changes"])
    return out
if __name__ == "__main__":
    fn = os.path.join(TOP, "results", "verdict_changes_r3.json"); cur = build()
    if "--check" in sys.argv:
        ref = json.load(open(fn)); ok = json.dumps(ref["changes"]) == json.dumps(cur["changes"]) and ref["n_changes"] == cur["n_changes"]
        print("item1_verdict_changes_r3 check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(cur, open(fn, "w"), indent=1); print("changes:", cur["n_changes"])
    for c in cur["changes"]: print(" ", c)
