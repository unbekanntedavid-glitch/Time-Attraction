#!/usr/bin/env python3
"""b4_diag.py - decomposition of the aether-only O(Omega^4) numerator B4 of the fixed o4 code (imported read-only) at c14 = 0:
B4 with (a3, b) solved; a3 = 0 and b re-solved; a3 = b = 0; a3 solved and b = 0.  Output results/b4_diag.json.
Usage: python3 b4_diag.py [EOS M] ; python3 b4_diag.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "b4_diag.json"); VAL = "/workspace/tal_validation_open_2026-12-15/scripts"
if "--check" in sys.argv:
    D = json.load(open(OUT)) if os.path.exists(OUT) else {}
    ok = bool(D) and all(math.isfinite(v["B4"]) for s in D.values() for v in s["variants"].values())
    print("b4_diag check", "PASS" if ok else "FAIL", list(D)); sys.exit(0 if ok else 1)
import numpy as np
sys.path.insert(0, VAL); import o4_route2 as O, ind_route2 as R2
eos, M = (sys.argv[1], float(sys.argv[2])) if len(sys.argv) > 2 else ("SLy", 1.4)
c = R2.Model(eos, M, "new").cpl; cpl = (c[0], c[1], c[2], -c[0])
o = O.O4(eos, M, "new", cpl=cpl, aether_only=True, verbose=False); o.scalar_fields()
V = {}
def obs(tag):
    r = o.observable(); V[tag] = dict(B2=r["B2"], B4=r["B4"]); print(tag, "B2 %.4e B4 %.4e" % (r["B2"], r["B4"]), flush=True)
a3 = o.solve_a3(); o.solve_b(); obs("a3_b_solved")
a3max = {k: float(np.abs(v).max()) for k, v in a3.items()}; print("a3 max", a3max, "cond %.2e" % o.a3info["cond"], flush=True)
b = o.b
o.b = dict(b=[0 * x for x in b["b"]], b1=[0 * x for x in b["b1"]]); obs("a3_solved_b0")
o.a3 = {k: 0 * v for k, v in a3.items()}; obs("a3_0_b0")
o.solve_b(); obs("a3_0_b_resolved")
D = json.load(open(OUT)) if os.path.exists(OUT) else {}
D["%s|%.1f" % (eos, M)] = dict(cpl=list(cpl), tal_on=False, a3_max_abs=a3max, variants=V)
json.dump(D, open(OUT, "w"), indent=1); print("written")
