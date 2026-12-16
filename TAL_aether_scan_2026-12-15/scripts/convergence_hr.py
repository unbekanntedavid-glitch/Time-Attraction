#!/usr/bin/env python3
"""convergence_hr.py - convergence of the v3 Route 2 alpha2-hat (total and aether-only) on a subsample of affected scan points,
at the scan setting and three raised resolutions (MID_RES, HIGH_RES and a finer check level), to justify the resolution used in
scan_hr.py.  Output results/convergence_hr.jsonl (resumable).  Usage: python3 convergence_hr.py ;  python3 convergence_hr.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results"); sys.path.insert(0, HERE)
OUT = os.path.join(RES, "convergence_hr.jsonl")
LEVELS = {"SCAN": dict(grid=dict(nth=12, nph=12, npan=(64, 48)), w1=1600, a_n=(300, 300)),
          "MID": dict(grid=dict(nth=12, nph=12, npan=(256, 192)), w1=3200, a_n=(2400, 2400)),
          "HIGH": dict(grid=dict(nth=12, nph=12, npan=(512, 384)), w1=3200, a_n=(2400, 2400)),
          "HIGHER": dict(grid=dict(nth=16, nph=16, npan=(768, 576)), w1=6400, a_n=(3000, 3000))}
PTS = [("H4", 1.4, 1e-2, 4e-6, 4.105296665093531e-06), ("SLy", 1.4, 1e-3, 2e-6, 2.22223185189358e-06), ("H4", 1.4, 1e-4, 2e-6, 2.000008000032e-06),
       ("SLy", 1.4, 3.6e-6, 2e-7, 1e-2), ("H4", 1.4, 1e-2, 5.5e-6, 5.500060500665507e-06), ("SLy", 1.4, 3.6e-6, 2e-7, 0.09), ("H4", 1.4, 1e-5, 1e-10, 0.09)]
def key(p, lv): return "%s|%s|%.6g|%.6g|%.12g|%s" % (p + (lv,))
if __name__ == "__main__":
    if "--check" in sys.argv:
        rows = [json.loads(l) for l in open(OUT)]; ks = set(r["key"] for r in rows)
        ok = all(key(p, lv) in ks for p in PTS for lv in ("SCAN", "MID", "HIGH")) and all(math.isfinite(r["total"]) for r in rows)
        print("convergence_hr check", "PASS" if ok else "FAIL", len(rows)); sys.exit(0 if ok else 1)
    import scan_core as SC
    dn = set(json.loads(l)["key"] for l in open(OUT)) if os.path.exists(OUT) else set()
    levels = sys.argv[1].split(",") if len(sys.argv) > 1 else ["SCAN", "MID", "HIGH", "HIGHER"]
    for lv in levels:
        for p in PTS:
            if key(p, lv) in dn: continue
            c = LEVELS[lv]; t0 = time.time(); s = SC.Star(p[0], p[1], c["grid"], w1=c["w1"], a_n=c["a_n"])
            o = s.eval(SC.cpl_from(*p[2:]), want_ae_only=True, want_terms=False, want_stab=False)
            rec = dict(key=key(p, lv), level=lv, eos=p[0], M=p[1], c1=p[2], c14=p[3], c2=p[4], total=o["total"], aether_only=o["aether_only"], t=time.time() - t0)
            open(OUT, "a").write(json.dumps(rec) + "\n"); print(rec, flush=True)
