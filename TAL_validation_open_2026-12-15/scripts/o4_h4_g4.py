#!/usr/bin/env python3
"""o4_h4_g4.py - H4 1.27 M_sun (new benchmark) with o4_route3.py on the fine radial grid g4 (npan 10, nout 40, nth 20, nph 12,
nseg 260).  In r2 this run stopped in the O(Omega^2) dipole boundary value problem of ind_route2.py (scipy solve_bvp: maximum
number of mesh nodes exceeded at max_nodes = 2e5).  Here the solver call is wrapped (ind_route2.py itself is not edited): first
max_nodes = 2e6 at the original tolerance 1e-9; only if that also fails, tolerance 1e-8.  The attempt that produced the result is
recorded in the output (bvp_attempt).  Output: results/item1_o4/H4_1.270_new_g4mn.json; log of all attempts on stdout.
Usage: python3 o4_h4_g4.py [--g3tol8 | --check]   (--g3tol8: control run on grid g3 at tolerance 1e-8 -> H4_1.270_new_g3tol8.json)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
if "--check" in sys.argv:      # no new run: the stored g4 and g3 (tol 1e-8) results must agree to 1e-4 in k4
    R = os.path.join(HERE, "..", "results", "item1_o4"); a = json.load(open(os.path.join(R, "H4_1.270_new_g4mn.json"))); b = json.load(open(os.path.join(R, "H4_1.270_new_g3tol8.json")))
    ok = abs(a["k4"] / b["k4"] - 1) < 1e-4 and a["bvp_attempt"]["tol"] == b["bvp_attempt"]["tol"]
    print("o4_h4_g4 check:", "PASS" if ok else "FAIL", "k4 g4 %.4f g3 %.4f" % (a["k4"], b["k4"])); sys.exit(0 if ok else 1)
import ind_route2 as R2, o4_route3 as O
_orig = R2.solve_bvp
G4 = dict(nth=20, nph=12, npan=10, nout=40, rout=200.0, nseg=260); TAG = "g4mn"
attempts = [dict(max_nodes=2000000, tol=1e-9), dict(max_nodes=2000000, tol=1e-8)]
if "--g3tol8" in sys.argv:      # control run: grid g3 with the relaxed tolerance, to separate the grid effect from the tolerance effect
    G4 = dict(nth=16, nph=8, npan=8, nout=30, rout=200.0, nseg=200); TAG = "g3tol8"; attempts = [dict(max_nodes=2000000, tol=1e-8)]
res = None
for k, at in enumerate(attempts):
    def patched(fun, bc, x, y, **kw):
        kw["max_nodes"] = at["max_nodes"]; kw["tol"] = at["tol"]; return _orig(fun, bc, x, y, **kw)
    R2.solve_bvp = patched
    try:
        res = O.run("H4", 1.27, "new", tag=TAG, **G4)
    except RuntimeError as ex:
        print("attempt %d %s: %s" % (k, json.dumps(at), ex), flush=True); res = None
    R2.solve_bvp = _orig
    if res is not None:
        fn = os.path.join(HERE, "..", "results", "item1_o4", "H4_1.270_new_%s.json" % TAG)
        d = json.load(open(fn)); d["bvp_attempt"] = at; json.dump(d, open(fn, "w"), indent=1)
        print("attempt %d %s: success, k4 = %.6g" % (k, json.dumps(at), d["k4"]), flush=True); break
if res is None: print("all attempts failed", flush=True); sys.exit(1)
