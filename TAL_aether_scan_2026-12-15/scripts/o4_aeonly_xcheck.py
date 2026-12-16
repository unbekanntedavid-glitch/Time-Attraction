#!/usr/bin/env python3
"""o4_aeonly_xcheck.py - aether-only (TAL off) runs of the fixed o4 code (imported read-only) at the H4 1.4 c14 = 2e-6 points used
by the independent O(Omega^4) check, for a like-for-like comparison (the o4_crosscheck/o4_grid/o4_bench rows have TAL on).
Usage: python3 o4_aeonly_xcheck.py EOS M c1 c14 c2 ; python3 o4_aeonly_xcheck.py --check.  Output results/o4_aeonly_xcheck.jsonl.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time, hashlib
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "o4_aeonly_xcheck.jsonl"); VAL = "/workspace/tal_validation_open_2026-12-15/scripts"
if "--check" in sys.argv:
    R = [json.loads(l) for l in open(OUT)] if os.path.exists(OUT) else []
    ok = bool(R) and all(math.isfinite(r["B4"]) and r["tal_on"] is False for r in R)
    print("o4_aeonly_xcheck check", "PASS" if ok else "FAIL", len(R), "rows"); sys.exit(0 if ok else 1)
sys.path.insert(0, VAL); import o4_route2 as O
eos, M, c1, c14, c2 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
cpl = (c1, c2, -c1, c14 - c1); t0 = time.time()
o = O.O4(eos, M, "new", cpl=cpl, aether_only=True, verbose=False); o.scalar_fields(); o.solve_a3(); o.solve_b(); r = o.observable()
sha = hashlib.sha256(open(os.path.join(VAL, "o4_route2.py"), "rb").read()).hexdigest()[:16]
rec = dict(eos=eos, M=M, c1=c1, c14=c14, c2=c2, cpl=list(cpl), tal_on=False, B2=r["B2"], B4=r["B4"], I=r["I"], J3=r["J3"], alpha2hat_2=r["alpha2hat_2"],
           k4=r["k4"], k4_B=r["k4_B"], o4_route2_sha16=sha, t=time.time() - t0)
open(OUT, "a").write(json.dumps(rec) + "\n"); print(json.dumps(rec))
