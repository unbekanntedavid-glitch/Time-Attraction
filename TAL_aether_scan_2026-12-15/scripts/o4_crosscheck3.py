#!/usr/bin/env python3
"""o4_crosscheck3.py - (o4_route3 version: fixed O(Omega^4) code of this package, scripts/o4_route3.py; TAL on, recorded per row)
evaluates the O(Omega^2) coefficient and the O(Omega^4) coefficient B4 / k4 of the independent o4 code
(/workspace/tal_validation_open_2026-12-15/scripts/o4_route2.py, imported read-only; its run() is NOT called because it writes
into that folder, the same steps are called directly and nothing is written there) at representative scan couplings along
c1, to locate where the slow-rotation expansion stops being usable.  k4 = B4/B2 - J3/I (km^2); the relative Omega^4
correction for a pulsar is k4 (Omega/c)^2.  Output results/o4_crosscheck.jsonl (resumable).
Usage: python3 o4_crosscheck3.py [--worker i/n] ;  python3 o4_crosscheck3.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
OUT = os.path.join(RES, "o4_crosscheck3.jsonl"); VAL = "/workspace/tal_validation_open_2026-12-15/scripts"
C = 299792458.0
OMEGA = {"B1937+21": 2 * math.pi / 1.5578e-3, "J1744-1134": 2 * math.pi / 4.0748e-3}   # rad/s
PTS = [("H4", 1.4, c1, 2e-6, 2.000008000032e-06) for c1 in (3.6e-6, 1e-5, 1e-4, 1e-3, 1e-2)] + [("H4", 1.4, 3e-3, 2e-6, 2.000008000032e-06), ("H4", 1.4, 3e-4, 2e-6, 2.000008000032e-06), ("H4", 1.4, 3e-5, 2e-6, 2.000008000032e-06),
       ("SLy", 1.4, 1e-5, 2e-6, 2.000008000032e-06), ("SLy", 1.4, 1e-4, 2e-6, 2.22223185189358e-06), ("SLy", 1.4, 3.6e-6, 2e-7, 1e-3), ("SLy", 1.4, 3.6e-6, 2e-7, 1e-2)]
# Omega^4 subsample inside the valid range (smallest |alpha2-hat| and largest c2 = 1e-5 per star), added for the per-pulsar verdicts
PTS += [("SLy", 1.4, 1e-5, 2e-6, 2.22223185189358e-06), ("H4", 1.4, 3.6e-6, 2e-7, 1e-5), ("SLy", 1.4, 3.6e-6, 2e-7, 1e-5), ("H4", 1.4, 3.6e-6, 1e-10, 1e-5), ("SLy", 1.4, 3.6e-6, 1e-10, 1e-5), ("H4", 1.4, 3.6e-6, 1e-7, 1e-5)]
def key(p): return "%s|%s|%.6g|%.6g|%.12g" % p
def run_point(p):
    sys.path.insert(0, HERE); sys.path.insert(1, VAL); import o4_route3 as O
    eos, M, c1, c14, c2 = p
    o = O.O4(eos, M, "new", cpl=(c1, c2, -c1, c14 - c1), verbose=False)
    o.scalar_fields(); o.solve_a3(); o.solve_b(); r = o.observable()
    rel = {k: r["k4"] * (w / C * 1e3) ** 2 for k, w in OMEGA.items()}      # (Omega/c)^2 in km^-2
    import hashlib
    sha = hashlib.sha256(open(os.path.join(HERE, "o4_route3.py"), "rb").read()).hexdigest()[:16]
    return dict(alpha2hat_2=r["alpha2hat_2"], B2=r["B2"], B4=r["B4"], k4_km2=r["k4"], rel_O4=rel, a3_cond_scaled=o.a3info["cond_scaled"], b_cond_scaled=o.binfo["cond_scaled"], spline_k=o.spline_k, refine=o.refine, o4_route3_sha16=sha, tal_on=not o.aether_only)
if __name__ == "__main__":
    if "--check" in sys.argv:
        rows = [json.loads(l) for l in open(OUT)]
        ok = set(r["key"] for r in rows) >= set(key(p) for p in PTS) and all(math.isfinite(r["k4_km2"]) for r in rows)
        print("o4_crosscheck3 check", "PASS" if ok else "FAIL", len(rows)); sys.exit(0 if ok else 1)
    wi, wn = (int(x) for x in sys.argv[sys.argv.index("--worker") + 1].split("/")) if "--worker" in sys.argv else (0, 1)
    for n, p in enumerate(PTS):
        if n % wn != wi: continue
        dn = set(json.loads(l)["key"] for l in open(OUT)) if os.path.exists(OUT) else set()
        if key(p) in dn: continue
        t0 = time.time(); o = run_point(p)
        rec = dict(key=key(p), eos=p[0], M=p[1], c1=p[2], c14=p[3], c2=p[4], **o, t=time.time() - t0)
        open(OUT, "a").write(json.dumps(rec) + "\n"); print(json.dumps(rec), flush=True)
