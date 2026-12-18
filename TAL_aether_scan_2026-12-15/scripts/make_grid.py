#!/usr/bin/env python3
"""make_grid.py - the scan grid in (c1, c14, c2) with c13 = 0, restricted to points that satisfy every constraint of
constraints.py except the TAL spin precession itself and the dynamical stability (both are computed per point).
Usage: python3 make_grid.py --stars SLy:1.4,H4:1.4 --out ../work/grid_main.json ;  python3 make_grid.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import constraints as CN
C1 = [3.6e-6, 1e-5, 1e-4, 1e-3, 1e-2]
C14_SMALL = [1e-10, 1e-8, 1e-7, 2e-7]
C14_LARGE = [5e-7, 1e-6, 2e-6, 4e-6, 5.5e-6]
C2_ABS = [1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.09]
def grid():
    pts = []
    for c14 in C14_SMALL + C14_LARGE:
        lo = CN.c2_min(c14); hi = min(CN.c2_for_alpha2(c14, -1e-7) if c14 > 2e-7 else 0.09, 0.09)
        c2s = [lo] + ([v for v in C2_ABS if lo < v <= hi] if c14 <= 2e-7 else [lo + 0.5 * (hi - lo), hi])
        for c1 in C1:
            for c2 in c2s:
                ok = CN.checks(c1, c14, c2)
                if all(ok.values()): pts.append((c1, c14, c2))
    return pts
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--stars", default="SLy:1.4,H4:1.4"); ap.add_argument("--out"); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    g = grid()
    if a.check:
        ok = len(g) > 100 and all(all(CN.checks(*p).values()) for p in g)
        print("make_grid check", "PASS" if ok else "FAIL", len(g)); sys.exit(0 if ok else 1)
    stars = [(s.split(":")[0], float(s.split(":")[1])) for s in a.stars.split(",")]
    pts = [[e, m, c1, c14, c2] for (e, m) in stars for (c1, c14, c2) in g]
    json.dump(dict(points=pts), open(a.out, "w")); print(len(g), "couplings,", len(pts), "points")
