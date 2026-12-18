#!/usr/bin/env python3
"""item2_aether_only.py - item 2 of the 2026-12-15 open-items study: sign and size of the aether-only alpha2-hat at the proposed
("new") benchmark. Uses the independent route (ind_route2.py, copied from the 2026-12-15 validation package) with
(i) a grid-refinement ladder and (ii) a coupling scan in c14 = c1 + c4 at fixed c1, c2, c3 (c13 = 0), which tests whether the
aether-only value is proportional to c14 (and hence vanishes at c14 = 0).
Usage: python3 item2_aether_only.py --eos SLy --M 1.4 --c14 5e-10 [--grid base|fine]  -> results/item2/<tag>.json
       python3 item2_aether_only.py --check   (re-runs the coarse check grid at the benchmark and compares with the stored value)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, argparse, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); OUTD = os.path.join(HERE, "..", "results", "item2")
import ind_route2 as R2
GRIDS = {"base": dict(nth=16, nph=8, rout=200.0, npan=8, nout=30), "fine": dict(nth=32, nph=16, rout=400.0, npan=16, nout=60),
         "check": dict(nth=8, nph=8, rout=100.0, npan=6, nout=12)}
def run(eos, M, c14, grid, c2=4e-6):
    c1, c3 = 5e-6, -5e-6; c4 = c14 - c1
    m = R2.Model(eos, M, "new", **GRIDS[grid]); m.cpl = (c1, c2, c3, c4)
    t0 = time.time(); r = m.run(); dv = r["decomposition"]
    out = dict(eos=eos, M=M, c=(c1, c2, c3, c4), c14=c14, grid=grid, C=r["C"], aether_only_coord=dv["coord/aether_only_total"],
               aether_only_v3param=dv["v3/aether_only_total"], total_coord=dv["coord/self"]["total"], runtime_s=time.time() - t0)
    return out
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--eos", default="SLy"); ap.add_argument("--M", type=float, default=1.4)
    ap.add_argument("--c14", type=float, default=5e-10); ap.add_argument("--c2", type=float, default=4e-6); ap.add_argument("--grid", default="base"); ap.add_argument("--check", action="store_true")
    a = ap.parse_args(); os.makedirs(OUTD, exist_ok=True)
    if a.check:
        fn = os.path.join(OUTD, "check_ref.json"); r = run("SLy", 1.4, 5e-10, "check")
        if not os.path.exists(fn): json.dump(r, open(fn, "w"), indent=1); print("check reference written")
        ref = json.load(open(fn)); ok = abs(r["aether_only_coord"] / ref["aether_only_coord"] - 1) < 1e-6
        print("item2 check:", "PASS" if ok else "FAIL", r["aether_only_coord"]); sys.exit(0 if ok else 1)
    r = run(a.eos, a.M, a.c14, a.grid, a.c2)
    tag = "%s_%.2f_c14_%.3g_c2_%.3g_%s" % (a.eos, a.M, a.c14, a.c2, a.grid)
    json.dump(r, open(os.path.join(OUTD, tag + ".json"), "w"), indent=1)
    print(tag, "aether-only coord %.5e v3param %.5e total %.5e" % (r["aether_only_coord"], r["aether_only_v3param"], r["total_coord"]), flush=True)
