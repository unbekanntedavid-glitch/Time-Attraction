#!/usr/bin/env python3
"""o4_bench.py - O(Omega^4) coefficient of the FIXED o4 code (/workspace/tal_validation_open_2026-12-15/scripts/o4_route2.py,
imported read-only; its run() is not called, nothing is written there) for the 24 stars (APR4, H4, MPA1, SLy, T1, T2 x 1.2, 1.4,
1.6, 2.0 Msun) at: the proposed benchmark ('new'), the old benchmark ('old'), and the o4 code's own minimax coupling ('mm') and
zero-crossing roots ('zs') at c1 = 3.6e-6 (couplings read from the validation folder's *_new_mm / *_new_zs files; those
couplings come from the O(Omega^2) part, which the quad_form defect did not affect).  Same grid as the validation 'g3' runs
(o4_route2 defaults).  Replaces the pre-fix item1_o4 values (written before the quad_form fix).
Output results/o4_bench.jsonl (resumable).  Usage: python3 o4_bench.py [--worker i/n] ;  python3 o4_bench.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time, hashlib
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
OUT = os.path.join(RES, "o4_bench.jsonl"); VAL = "/workspace/tal_validation_open_2026-12-15/scripts"; O4D = "/workspace/tal_validation_open_2026-12-15/results/item1_o4"
# the validation folder moved its pre-fix files (couplings from the unaffected O(Omega^2) part) here at 20:43:
O4D_MOVED = "/workspace/tal_validation_open_2026-12-15_scratch/superseded_prefix2/item1_o4"
C = 299792458.0; OMEGA = {"B1937+21": 2 * math.pi / 1.5578e-3, "J1744-1134": 2 * math.pi / 4.0748e-3}
STARS = [(e, m) for e in ("APR4", "H4", "MPA1", "SLy", "T1", "T2") for m in (1.2, 1.4, 1.6, 2.0)]
CASES = ("new", "old", "mm", "zs")
def jobs():
    J = []
    for case in CASES:
        for e, m in STARS:
            cpl = None
            if case in ("mm", "zs"):
                fn = os.path.join(O4D, "%s_%.1f_new_%s.json" % (e, m, case))
                if not os.path.exists(fn): fn = os.path.join(O4D_MOVED, "%s_%.1f_new_%s.json" % (e, m, case))
                if not os.path.exists(fn): continue
                cpl = json.load(open(fn))["cpl"]
            J.append(dict(key="%s|%s|%.1f" % (case, e, m), case=case, eos=e, M=m, cpl=cpl))
    return J
def run(j):
    sys.path.insert(0, VAL); import o4_route2 as O
    bench = "old" if j["case"] == "old" else "new"
    o = O.O4(j["eos"], j["M"], bench, cpl=tuple(j["cpl"]) if j["cpl"] else None, verbose=False)
    o.scalar_fields(); o.solve_a3(); o.solve_b(); r = o.observable()
    rel = {k: r["k4"] * (w / C * 1e3) ** 2 for k, w in OMEGA.items()}
    sha = hashlib.sha256(open(os.path.join(VAL, "o4_route2.py"), "rb").read()).hexdigest()[:16]
    return dict(alpha2hat_2=r["alpha2hat_2"], B2=r["B2"], B4=r["B4"], I=r["I"], J3=r["J3"], k4=r["k4"], rel_O4=rel, cpl=list(o.m.cpl), o4_route2_sha16=sha, tal_on=not o.aether_only)
if __name__ == "__main__":
    J = jobs()
    if "--check" in sys.argv:
        rows = [json.loads(l) for l in open(OUT)] if os.path.exists(OUT) else []
        ok = all(math.isfinite(r["k4"]) for r in rows) and set(r["key"] for r in rows) <= set(j["key"] for j in J)
        print("o4_bench check", "PASS" if ok else "FAIL", "computed", len(set(r["key"] for r in rows)), "of", len(J)); sys.exit(0 if ok else 1)
    wi, wn = (int(x) for x in sys.argv[sys.argv.index("--worker") + 1].split("/")) if "--worker" in sys.argv else (0, 1)
    for n, j in enumerate(J):
        if n % wn != wi: continue
        dn = set(json.loads(l)["key"] for l in open(OUT)) if os.path.exists(OUT) else set()
        if j["key"] in dn: continue
        t0 = time.time()
        try: o = run(j)
        except Exception as e: print("FAILED", j["key"], repr(e)[:200], flush=True); continue
        rec = dict(key=j["key"], case=j["case"], eos=j["eos"], M=j["M"], **o, t=time.time() - t0)
        with open(OUT, "a") as f: f.write(json.dumps(rec) + "\n")
        print(json.dumps(rec)[:220], flush=True)
