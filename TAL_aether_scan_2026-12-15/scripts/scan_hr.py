#!/usr/bin/env python3
"""scan_hr.py - re-evaluates scan points (results/scan_main.jsonl) with the v3 Route 2 machinery at raised resolution
(scan_core.MID_RES or HIGH_RES: finer radial quadrature panels, dipole-profile mesh and aether-rotation mesh).  The static
stability data are not recomputed (they come from stab.py, which does not use these meshes) and are copied from scan_main.
Output results/scan_hr.jsonl (resumable).  Usage: python3 scan_hr.py --c1 3.6e-6,1e-5 --res MID --stable-only --min-maxc 1e-4 ;  python3 scan_hr.py --c1 1e-4 --res MID --stable-only --max-c2 9.99e-5 ;  python3 scan_hr.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
sys.path.insert(0, HERE)
OUT = os.path.join(RES, "scan_hr.jsonl")
COPY = ("polar_morse_kT1", "polar_evmin_kT1", "polar_kT_crit", "polar_morse_ae", "axial_n_pos", "axial_n_neg", "axial_n", "axial_asym")
def key(r, res): return "%s|%s|%.6g|%.6g|%.12g|%s" % (r["eos"], r["M"], r["c1"], r["c14"], r["c2"], res)
def main(c1s, res, stable_only, min_maxc=0.0, max_c2=float("inf")):
    import scan_core as SC
    cfg = SC.HIGH_RES if res == "HIGH" else SC.MID_RES
    R = [json.loads(l) for l in open(os.path.join(RES, "scan_main.jsonl"))]
    todo = [r for r in R if any(abs(r["c1"] / c - 1) < 1e-9 for c in c1s) and (r.get("polar_morse_kT1") == 0 or not stable_only) and max(r["c1"], r["c2"]) >= min_maxc and r["c2"] <= max_c2]
    todo.sort(key=lambda r: (r.get("polar_morse_kT1") != 0, r["eos"], r["c1"], r["c14"], r["c2"]))     # stable points first
    dn = set(json.loads(l)["key"] for l in open(OUT)) if os.path.exists(OUT) else set()
    stars = {}
    for r in todo:
        k = key(r, res)
        if k in dn: continue
        sk = (r["eos"], r["M"])
        if sk not in stars: stars[sk] = SC.Star(r["eos"], r["M"], cfg["grid"], w1=cfg["w1"], a_n=cfg["a_n"])
        o = stars[sk].eval(dict(c1=r["c1"], c2=r["c2"], c3=r["c3"], c4=r["c4"]), want_ae_only=True, want_terms=True, want_stab=False)
        o.update({q: r.get(q) for q in COPY}); o.update(key=k, res=res, c14=r["c14"], c13=r.get("c13", 0.0), scan_total=r["total"], scan_aether_only=r["aether_only"])
        open(OUT, "a").write(json.dumps(o) + "\n"); print(k, "%.4e (scan %.4e)" % (o["total"], r["total"]), "%.0f s" % o["runtime_s"], flush=True)
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--c1", default="1e-4"); ap.add_argument("--res", default="MID"); ap.add_argument("--stable-only", action="store_true"); ap.add_argument("--check", action="store_true"); ap.add_argument("--min-maxc", type=float, default=0.0); ap.add_argument("--max-c2", type=float, default=float("inf")); a = ap.parse_args()
    if a.check:
        rows = [json.loads(l) for l in open(OUT)]
        main_keys = set("%s|%s|%.6g|%.6g|%.12g" % (r["eos"], r["M"], r["c1"], r["c14"], r["c2"]) for r in map(json.loads, open(os.path.join(RES, "scan_main.jsonl"))))
        ok = len(rows) > 0 and all(r["key"].rsplit("|", 1)[0] in main_keys and math.isfinite(r["total"]) for r in rows)
        print("scan_hr check", "PASS" if ok else "FAIL", len(rows)); sys.exit(0 if ok else 1)
    main([float(v) for v in a.c1.split(",")], a.res, a.stable_only, a.min_maxc, a.max_c2)
