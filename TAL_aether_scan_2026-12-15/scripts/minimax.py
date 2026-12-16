#!/usr/bin/env python3
"""minimax.py - on the zero-crossing surface at c1 = 3.6e-6 (c2 in the middle of the alpha2 window), 6 EOS x 4 masses
(results/scan_eos24.jsonl, two c14 values per star): linear root r_i and slope s_i per star, then
  (1) the spread of the roots, (2) min over c14 of max_i |s_i (c14 - r_i)| (best single coupling for all stars),
  (3) the same restricted to each EOS (masses 1.2-2.0) and to each mass (6 EOS).
Linearity check: the zero_surface.py Brent roots for the same stars must agree with the linear roots within 1e-8 (curvature of alpha2-hat in c14).
Output results/minimax.json.  Usage: python3 minimax.py [--check]
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
def run():
    R = [json.loads(l) for l in open(os.path.join(RES, "scan_eos24.jsonl"))]; S = {}
    for q in R: S.setdefault((q["eos"], q["M"]), []).append(q)
    rows = []
    for (e, m), L in sorted(S.items()):
        L.sort(key=lambda q: q["c14"]); a, b = L[0], L[1]; s = (b["total"] - a["total"]) / (b["c14"] - a["c14"]); r = a["c14"] - a["total"] / s
        rows.append(dict(eos=e, M=m, root_c14=r, slope=s, stable=all(q["polar_morse_kT1"] == 0 for q in L), kTc_min=min(q["polar_kT_crit"] for q in L)))
    def mm(sub):
        xs = np.linspace(min(z["root_c14"] for z in sub) - 2e-8, max(z["root_c14"] for z in sub) + 2e-8, 400001)
        worst = np.max(np.abs(np.array([z["slope"] for z in sub])[:, None] * (xs[None, :] - np.array([z["root_c14"] for z in sub])[:, None])), axis=0)
        i = int(np.argmin(worst)); return dict(c14_best=float(xs[i]), max_abs_alpha2hat=float(worst[i]), ratio_to_1p6e9=float(worst[i] / 1.6e-9))
    out = dict(c1=3.6e-6, rows=rows, root_spread=[min(z["root_c14"] for z in rows), max(z["root_c14"] for z in rows)], all_24=mm(rows),
               per_eos={e: mm([z for z in rows if z["eos"] == e]) for e in sorted({z["eos"] for z in rows})},
               per_mass={str(m): mm([z for z in rows if z["M"] == m]) for m in sorted({z["M"] for z in rows})},
               masses_1p2_1p6={**mm([z for z in rows if z["M"] <= 1.6])})
    lin = {}
    for fn in glob.glob(os.path.join(RES, "zero_surface_*.jsonl")):
        for l in open(fn):
            z = json.loads(l)
            if z.get("kind") == "root" and z.get("root_c14") and z["c1"] == 3.6e-6:
                mine = [w for w in rows if w["eos"] == z["eos"] and w["M"] == z["M"]]
                if mine: lin["%s %.1f" % (z["eos"], z["M"])] = abs(mine[0]["root_c14"] - z["root_c14"])
    out["linear_vs_brent_root_diff"] = lin
    return out
if __name__ == "__main__":
    o = run(); fn = os.path.join(RES, "minimax.json")
    if "--check" in sys.argv:
        ok = json.dumps(o, sort_keys=True) == json.dumps(json.load(open(fn)), sort_keys=True) and all(v < 1e-8 for v in o["linear_vs_brent_root_diff"].values())
        print("minimax check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(o, open(fn, "w"), indent=1)
    for z in o["rows"]: print(z)
    print("spread", o["root_spread"]); print("all", o["all_24"]); print("per eos", o["per_eos"]); print("per mass", o["per_mass"]); print("1.2-1.6", o["masses_1p2_1p6"]); print("lin vs brent", o["linear_vs_brent_root_diff"])
