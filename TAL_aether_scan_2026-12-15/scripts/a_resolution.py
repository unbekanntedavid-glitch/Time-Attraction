#!/usr/bin/env python3
"""a_resolution.py - resolution study of the self-consistent aether rotation a(r) in the v3 Route 2 code at scan points.
v3 r2main.Model.solve_a builds the axial (0,1) aether-rotation equation on its own log-r finite-element mesh with n = (300, 300)
nodes inside / outside the star (the v3 and scan default).  This script re-evaluates alpha2-hat (total and aether-only) with
n = (300,300), (600,600), (1200,1200), (2400,2400) at representative stable scan couplings for every c1 level, and optionally the
independent ind_route2 code of /workspace/tal_validation_open_2026-12-15 (imported read-only, no bytecode written there).
Output: results/a_resolution.jsonl (resumable).  Usage: python3 a_resolution.py [--ind] ;  python3 a_resolution.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import functools, json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
sys.path.insert(0, HERE)
import numpy as np
OUT = os.path.join(RES, "a_resolution.jsonl")
NS = [(300, 300), (600, 600), (1200, 1200), (2400, 2400)]
VAL = "/workspace/tal_validation_open_2026-12-15/scripts"
def points():
    """per star and c1 level: the stable scan point with the smallest |total| and the stable points at c14 = 1e-8 and 2e-6 with the smallest c2."""
    R = [json.loads(l) for l in open(os.path.join(RES, "scan_main.jsonl"))]
    st = [r for r in R if r.get("polar_morse_kT1") == 0]
    P = []
    for star in (("H4", 1.4), ("SLy", 1.4)):
        for c1 in sorted(set(r["c1"] for r in R)):
            L = [r for r in st if (r["eos"], r["M"]) == star and r["c1"] == c1]
            sel = [min(L, key=lambda r: abs(r["total"]))]
            for c14 in (1e-8, 2e-6):
                Q = sorted([r for r in L if r["c14"] == c14], key=lambda r: r["c2"])
                if Q: sel.append(Q[0])
            seen = set()
            for r in sel:
                k = (r["c1"], r["c14"], r["c2"])
                if k not in seen: seen.add(k); P.append(dict(eos=star[0], M=star[1], c1=r["c1"], c14=r["c14"], c2=r["c2"], scan_total=r["total"], scan_aether_only=r["aether_only"]))
    return P
def key(d, n, code): return "%s|%s|%.6g|%.6g|%.12g|%s|%s" % (d["eos"], d["M"], d["c1"], d["c14"], d["c2"], n, code)
def done():
    if not os.path.exists(OUT): return set()
    return set(json.loads(l)["key"] for l in open(OUT) if l.strip())
def v3_eval(star, d, n):
    import scan_core as SC
    star.a_n = tuple(n)                              # aether-rotation mesh (scan_core.Star option); other meshes at scan (fast-grid) values
    o = star.eval(SC.cpl_from(d["c1"], d["c14"], d["c2"]), want_ae_only=True, want_terms=False, want_stab=False)
    star.a_n = (300, 300)
    return dict(total=o["total"], aether_only=o["aether_only"], H_ae=o["H_ae"], T_ae=o["T_ae"])
def ind_eval(d):
    sys.path.insert(0, VAL)
    import ind_route2 as R2
    m = R2.Model(d["eos"], d["M"], "new"); m.cpl = (d["c1"], d["c2"], -d["c1"], d["c14"] - d["c1"])
    o = m.run()
    return dict(total=o["decomposition"]["v3/self"]["total"], aether_only=o["decomposition"]["v3/aether_only_total"])
def main(with_ind):
    import scan_core as SC
    P = points(); dn = done(); stars = {}
    for d in P:
        for n in NS:
            k = key(d, n, "v3")
            if k in dn: continue
            sk = (d["eos"], d["M"])
            if sk not in stars: stars[sk] = SC.Star(d["eos"], d["M"], SC.GRID_FAST)
            t0 = time.time(); o = v3_eval(stars[sk], d, n)
            rec = dict(d, key=k, code="v3", grid="fast", n=list(n), **o, t=time.time() - t0)
            open(OUT, "a").write(json.dumps(rec) + "\n"); print(k, "%.4e %.4e" % (o["total"], o["aether_only"]), flush=True)
        if with_ind:
            k = key(d, None, "ind")
            if k in dn: continue
            t0 = time.time()
            try: o = ind_eval(d)
            except Exception as e: o = dict(total=None, aether_only=None, error=str(e)[:200])
            rec = dict(d, key=k, code="ind_route2", grid="ind default (nth 16, nph 8, npan 8, rout 200 R)", n=None, **o, t=time.time() - t0)
            open(OUT, "a").write(json.dumps(rec) + "\n"); print(k, o, flush=True)
if __name__ == "__main__":
    if "--check" in sys.argv:
        import scan_core as SC
        rows = [json.loads(l) for l in open(OUT)]
        d = dict(eos="SLy", M=1.4, c1=5e-6, c14=5e-10, c2=4e-6)
        s = SC.Star("SLy", 1.4, SC.GRID_FAST); a = v3_eval(s, d, (300, 300)); b = s.eval(SC.cpl_from(5e-6, 5e-10, 4e-6), want_terms=False, want_stab=False)
        ok = abs(a["total"] / b["total"] - 1) < 1e-12 and len(rows) >= len(points()) * len(NS)
        print("a_resolution check", "PASS" if ok else "FAIL", len(rows)); sys.exit(0 if ok else 1)
    main("--ind" in sys.argv)
