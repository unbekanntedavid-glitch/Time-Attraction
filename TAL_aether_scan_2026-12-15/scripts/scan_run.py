#!/usr/bin/env python3
"""scan_run.py - parallel driver: evaluates scan_core.Star.eval on a list of (eos, M, c1, c14, c2) points.
Input: a JSON file with {"points": [[eos, M, c1, c14, c2], ...]}; output: JSON lines appended to --out (resumable:
points already present in --out are skipped).  c13 = 0 exactly (c3 = -c1), c4 = c14 - c1.
Usage: python3 scan_run.py --points P.json --out R.jsonl [--workers 6] [--terms]
       python3 scan_run.py --check   (runs one cheap point twice through the pool and checks determinism)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, os, sys, time, multiprocessing as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
_STARS = {}
GRID = os.environ.get("TAL_SCAN_GRID", "fast")       # "fast" (scan) or "v3" (confirmation runs)
def work(args):
    eos, M, c1, c14, c2, terms = args
    import scan_core as SC
    key = (eos, M)
    if key not in _STARS:
        _STARS.clear(); _STARS[key] = SC.Star(eos, M, grid=SC.GRID_FAST if GRID == "fast" else SC.GRID_V3)
    try:
        o = _STARS[key].eval(SC.cpl_from(c1, c14, c2), want_ae_only=True, want_terms=terms)
        o.update(c14=c14, c13=0.0, ok=True, grid=GRID)
    except Exception as e:
        o = dict(eos=eos, M=M, c1=c1, c14=c14, c2=c2, ok=False, err=repr(e))
    return o

def keyof(eos, M, c1, c14, c2): return "%s|%.4f|%.6e|%.6e|%.6e" % (eos, M, c1, c14, c2)

def run(points, out, workers, terms):
    done = set()
    if os.path.exists(out):
        for ln in open(out):
            q = json.loads(ln); done.add(keyof(q["eos"], q["M"], q["c1"], q["c14"], q["c2"]))
    todo = [tuple(p) + (terms,) for p in points if keyof(*p) not in done]
    todo.sort(key=lambda p: (p[0], p[1]))           # group by star so each worker reuses its background
    print("points %d, to do %d" % (len(points), len(todo)), flush=True)
    with mp.Pool(workers) as pool, open(out, "a") as f:
        for o in pool.imap_unordered(work, todo, chunksize=1):
            f.write(json.dumps(o) + "\n"); f.flush()
            print(time.strftime("%H:%M:%S"), o.get("eos"), o.get("M"), "c1 %.2e c14 %.2e c2 %.2e" % (o["c1"], o["c14"], o["c2"]),
                  ("tot %.3e ae %.3e" % (o["total"], o["aether_only"])) if o["ok"] else o["err"], flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--points"); ap.add_argument("--out"); ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--terms", action="store_true"); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    if a.check:
        p = ("SLy", 1.4, 5e-6, 5e-10, 4e-6, False)
        with mp.Pool(2) as pool: r = pool.map(work, [p, p])
        ok = r[0]["ok"] and r[1]["ok"] and r[0]["total"] == r[1]["total"] and abs(r[0]["total"] / 8.0e-7 - 1) < 0.5
        print("scan_run check", "PASS" if ok else "FAIL", r[0].get("total"), r[1].get("total")); sys.exit(0 if ok else 1)
    run([tuple(p) for p in json.load(open(a.points))["points"]], a.out, a.workers, a.terms)
