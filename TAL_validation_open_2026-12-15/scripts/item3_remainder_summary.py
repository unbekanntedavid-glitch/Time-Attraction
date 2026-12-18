#!/usr/bin/env python3
"""item3_remainder_summary.py - item 3 remainder: summary of the innermost-node test.
Reads results/item3_remainder/*.json (written by item3_remainder.py) and tabulates, per star, the v3 code total at TOV start
radius r_start = 1e-3 km (as published) and 1e-4 km, and this package's total at r0 = 1e-4 km (and 1e-3 km where run).
Usage: python3 item3_remainder_summary.py [--check]  -> results/item3_remainder/summary.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, glob
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "..", "results", "item3_remainder")
def build():
    rows = {}
    for fn in glob.glob(os.path.join(D, "*_*_new_*.json")):
        d = json.load(open(fn)); case = d["case"]; b = os.path.basename(fn)[:-5]
        r = rows.setdefault(case, {})
        if "_v3_rs" in b: r["v3_rs%g" % d["rstart"]] = d["total"]
        elif "_mine_r0" in b: r["mine_r0%g" % d["r0"]] = d["total"]
    out = []
    for case, r in sorted(rows.items()):
        v1, v4, m4 = r.get("v3_rs0.001"), r.get("v3_rs0.0001"), r.get("mine_r00.0001")
        row = dict(case=case, **r)
        if v1 and v4: row["v3_rstart_change_pct"] = 100 * (v4 / v1 - 1)
        if v1 and m4: row["mine_vs_v3_rs1e-3_pct"] = 100 * (m4 / v1 - 1)
        if v4 and m4: row["mine_vs_v3_rs1e-4_pct"] = 100 * (m4 / v4 - 1)
        if r.get("mine_r00.001") and m4: row["mine_r0_change_pct"] = 100 * (r["mine_r00.001"] / m4 - 1)
        out.append(row)
    return dict(rows=out, note="v3 r_start = 1e-2 km gives NaN for APR4 (start radius beyond the series validity of the v3 centre expansion).")
if __name__ == "__main__":
    s = build(); fn = os.path.join(D, "summary.json")
    if "--check" in sys.argv:
        ref = json.load(open(fn)); ok = json.dumps(ref["rows"], sort_keys=True) == json.dumps(s["rows"], sort_keys=True)
        print("item3_remainder_summary check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(s, open(fn, "w"), indent=1)
    for r in s["rows"]: print(r)
