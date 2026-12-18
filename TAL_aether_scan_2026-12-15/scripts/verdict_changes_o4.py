#!/usr/bin/env python3
"""verdict_changes_o4.py - per-pulsar verdict changes caused by the O(Omega^4) code fix: the verdict rules of omega4_verdicts.py
applied once to the o4_route3 rows (o4_bench3.jsonl, o4_crosscheck3.jsonl, o4_grid3.jsonl) and once to the superseded o4_route2
rows (o4_bench.jsonl, o4_crosscheck.jsonl, results/o4_grid_route2_superseded.jsonl), at the same validity.json points.  Each pulsar
is compared with its own limit first; the combined 1.6e-9 statement is conditional on Shao et al. 2013.  The c2-robustness flag uses
the R2 of the o4_route3 null test for both.  Output results/verdict_changes_o4.json.
Usage: python3 verdict_changes_o4.py [--check]
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys, tempfile
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
OUT = os.path.join(RES, "verdict_changes_o4.json")
OLDGRID = os.path.join(RES, "o4_grid_route2_superseded.jsonl")
sys.path.insert(0, HERE)
import omega4_verdicts as OV
def run_old():
    td = tempfile.mkdtemp(prefix="vc_o4_")
    for f in os.listdir(RES):
        if f not in ("o4_crosscheck3.jsonl", "o4_grid3.jsonl", "o4_bench3.jsonl", "o4_grid_route2_superseded.jsonl") and os.path.isfile(os.path.join(RES, f)): os.symlink(os.path.join(RES, f), os.path.join(td, f))
    os.symlink(os.path.join(RES, "o4_crosscheck.jsonl"), os.path.join(td, "o4_crosscheck3.jsonl"))
    if os.path.exists(OLDGRID): os.symlink(OLDGRID, os.path.join(td, "o4_grid3.jsonl"))
    keep = (OV.RES, dict(OV.BENCH)); OV.RES = td; OV.BENCH.clear()
    for l in open(os.path.join(RES, "o4_bench.jsonl")):
        if l.strip(): b = json.loads(l); OV.BENCH[(b["case"], b["eos"], round(b["M"], 3))] = b
    def restore():
        OV.RES = keep[0]; OV.BENCH.clear(); OV.BENCH.update(keep[1])
        for f in os.listdir(td): os.remove(os.path.join(td, f))
        os.rmdir(td)
    try: R = OV.compute()
    except BaseException: restore(); raise
    restore(); return R
def key(x): return (x.get("eos"), x.get("M"), x.get("c1"), x.get("c14"), x.get("c2"))
def compute():
    new = OV.compute(); old = run_old(); out = {"limits_used": new["limits_used"], "cases": {}}
    for case in new["cases"]:
        N = {key(x): x for x in new["cases"][case]}; O = {key(x): x for x in old["cases"].get(case, [])}
        d = {"n_new": len(N), "n_old": len(O), "n_common": len(set(N) & set(O))}
        for p in ("J1744-1134", "B1937+21"):
            cn, co = {}, {}
            for x in N.values(): cn[x[p]["verdict"]] = cn.get(x[p]["verdict"], 0) + 1
            for x in O.values(): co[x[p]["verdict"]] = co.get(x[p]["verdict"], 0) + 1
            ch = {}
            for k in set(N) & set(O):
                t = "%s -> %s" % (O[k][p]["verdict"], N[k][p]["verdict"])
                if O[k][p]["verdict"] != N[k][p]["verdict"]: ch[t] = ch.get(t, 0) + 1
            d[p] = dict(counts_old=co, counts_new=cn, changes_on_common_points=ch)
        cn, co, ch = {}, {}, {}
        for x in N.values(): cn[x["combined"]] = cn.get(x["combined"], 0) + 1
        for x in O.values(): co[x["combined"]] = co.get(x["combined"], 0) + 1
        for k in set(N) & set(O):
            if O[k]["combined"] != N[k]["combined"]: t = "%s -> %s" % (O[k]["combined"], N[k]["combined"]); ch[t] = ch.get(t, 0) + 1
        d["combined_conditional_on_Shao2013"] = dict(counts_old=co, counts_new=cn, changes_on_common_points=ch)
        out["cases"][case] = d
    out["grid_valid_inferred_new"] = new["grid_valid_inferred"]; out["grid_valid_inferred_old"] = old["grid_valid_inferred"]
    return out
if __name__ == "__main__":
    R = json.loads(json.dumps(compute()))
    if "--check" in sys.argv:
        ok = os.path.exists(OUT) and json.dumps(json.load(open(OUT)), sort_keys=True) == json.dumps(R, sort_keys=True)
        print("verdict_changes_o4 check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(R, open(OUT, "w"), indent=1)
    for c, d in R["cases"].items():
        print(c, d["n_old"], "->", d["n_new"], {p: d[p]["changes_on_common_points"] for p in ("J1744-1134", "B1937+21")}, d["combined_conditional_on_Shao2013"]["changes_on_common_points"])
