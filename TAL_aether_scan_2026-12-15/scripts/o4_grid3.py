#!/usr/bin/env python3
"""o4_grid3.py - O(Omega^4) coefficient k4 of the fixed o4 code of this package (scripts/o4_route3.py, through o4_crosscheck3.run_point;
TAL on, recorded per row) at every statically stable grid point inside the valid range (c1 <= c1_valid, c2 < 1e-4, from
results/validity.json), ordered by increasing |alpha2-hat|.  Points already in o4_crosscheck3.jsonl are not repeated.
Output results/o4_grid3.jsonl (resumable).  Usage: python3 o4_grid3.py [--worker i/n] ;  python3 o4_grid3.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results"); sys.path.insert(0, HERE)
OUT = os.path.join(RES, "o4_grid3.jsonl")
import o4_crosscheck3 as X
def targets():
    V = json.load(open(os.path.join(RES, "validity.json")))
    rows = [r for r in V["rows"] if r["stable"] and r["cls"].startswith("valid")]
    return sorted(rows, key=lambda r: abs(r["value"] if r["value"] is not None else r["scan_total"]))
def done():
    d = set()
    for fn in (OUT, X.OUT):
        if os.path.exists(fn): d |= set(json.loads(l)["key"] for l in open(fn) if l.strip())
    return d
if __name__ == "__main__":
    T = targets(); key = lambda r: X.key((r["eos"], r["M"], r["c1"], r["c14"], r["c2"]))
    if "--check" in sys.argv:
        rows = [json.loads(l) for l in open(OUT)] if os.path.exists(OUT) else []
        ok = all(math.isfinite(r["k4_km2"]) for r in rows) and set(r["key"] for r in rows) <= set(key(t) for t in T)
        d = done(); print("o4_grid3 check", "PASS" if ok else "FAIL", "computed", sum(1 for t in T if key(t) in d), "of", len(T)); sys.exit(0 if ok else 1)
    wi, wn = (int(x) for x in sys.argv[sys.argv.index("--worker") + 1].split("/")) if "--worker" in sys.argv else (0, 1)
    for n, t in enumerate(T):
        if n % wn != wi: continue
        if key(t) in done(): continue
        p = (t["eos"], t["M"], t["c1"], t["c14"], t["c2"]); t0 = time.time()
        try: o = X.run_point(p); err = None
        except Exception as e: o = None; err = repr(e)[:200]
        if o is None: print("FAILED", key(t), err, flush=True); continue
        rec = dict(key=key(t), eos=p[0], M=p[1], c1=p[2], c14=p[3], c2=p[4], **o, t=time.time() - t0)
        open(OUT, "a").write(json.dumps(rec) + "\n"); print(json.dumps(rec)[:200], flush=True)
