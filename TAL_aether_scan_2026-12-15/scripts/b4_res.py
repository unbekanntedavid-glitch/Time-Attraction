#!/usr/bin/env python3
"""b4_res.py - resolution and conditioning probe for the aether-only c14 = 0 B4 of the fixed o4 code (imported read-only).
Usage: python3 b4_res.py LABEL NTH NPAN C14ZERO(0/1) ; python3 b4_res.py --check.  Output results/b4_res.jsonl (TAL off in every row).
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "b4_res.jsonl"); VAL = "/workspace/tal_validation_open_2026-12-15/scripts"
if "--check" in sys.argv:
    R = [json.loads(l) for l in open(OUT)] if os.path.exists(OUT) else []
    ok = bool(R) and all(math.isfinite(r["B4"]) and r["tal_on"] is False for r in R)
    print("b4_res check", "PASS" if ok else "FAIL", len(R), "rows"); sys.exit(0 if ok else 1)
sys.path.insert(0, VAL); import o4_route2 as O, ind_route2 as R2
lab, nth, npan, z = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4] == "1"
c = R2.Model("SLy", 1.4, "new").cpl; cpl = (c[0], c[1], c[2], -c[0]) if z else tuple(c)
t0 = time.time(); o = O.O4("SLy", 1.4, "new", cpl=cpl, aether_only=True, verbose=False, nth=nth, npan=npan)
o.scalar_fields(); o.solve_a3(); o.solve_b(); r = o.observable()
rec = dict(label=lab, eos="SLy", M=1.4, tal_on=False, cpl=list(cpl), nth=nth, npan=npan, B2=r["B2"], B4=r["B4"], a3_cond=o.a3info["cond"],
           a3_eig=[o.a3info["eig_min_abs"], o.a3info["n_neg"], o.a3info["n"]], b_cond=o.binfo["cond"], t=time.time() - t0)
open(OUT, "a").write(json.dumps(rec) + "\n"); print(json.dumps(rec))
