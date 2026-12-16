#!/usr/bin/env python3
"""b4_null_test.py - null test of the O(Omega^4) numerator B4 of the FIXED o4 code (o4_route2.py in
/workspace/tal_validation_open_2026-12-15/scripts, imported read-only; run() not called, nothing written there).
Requested after the independent check (/workspace/tal_omega4_independent_2026-12-15/) found B4 nearly coupling-independent.
Expectation: with TAL off (aether-only) B4 and B2 must go to 0 as the preferred-frame couplings go to 0
(c14 = c1 + c4 = 0, and c1 -> 0).  Stars SLy 1.4 and H4 1.4, proposed-benchmark ('new') model; every row records tal_on.
Output results/b4_null_test.jsonl (resumable).  Usage: python3 b4_null_test.py [--worker i/n] ; python3 b4_null_test.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time, hashlib
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "b4_null_test.jsonl"); VAL = "/workspace/tal_validation_open_2026-12-15/scripts"
STARS = [("SLy", 1.4), ("H4", 1.4)]
# (label, tal_on, coupling recipe from benchmark (c1,c2,c3,c4))
VARIANTS = [("ae_bench", False, lambda c: c), ("ae_c14_0", False, lambda c: (c[0], c[1], c[2], -c[0])),
            ("ae_c1_0_c14_0", False, lambda c: (0.0, c[1], c[2], 0.0)), ("ae_zero", False, lambda c: (0.0, 0.0, 0.0, 0.0)),
            ("tal_c14_0", True, lambda c: (c[0], c[1], c[2], -c[0])), ("tal_zero", True, lambda c: (0.0, 0.0, 0.0, 0.0))]
def jobs():
    return [dict(key="%s|%s|%.1f" % (v, e, m), var=v, tal_on=t, eos=e, M=m, n=i) for i, (v, t, f) in enumerate(VARIANTS) for e, m in STARS]
def run(j):
    sys.path.insert(0, VAL); import o4_route2 as O, ind_route2 as R2
    base = R2.Model(j["eos"], j["M"], "new").cpl
    cpl = tuple(float(x) for x in VARIANTS[j["n"]][2](base))
    o = O.O4(j["eos"], j["M"], "new", cpl=cpl, aether_only=not j["tal_on"], verbose=False)
    o.scalar_fields(); o.solve_a3(); o.solve_b(); r = o.observable()
    sha = hashlib.sha256(open(os.path.join(VAL, "o4_route2.py"), "rb").read()).hexdigest()[:16]
    a3max = max(float(abs(o.a3[k]).max()) for k in ("a31", "a33"))
    return dict(cpl=list(cpl), bench_cpl=list(base), B2=r["B2"], B4=r["B4"], B4_smooth=r["B4_smooth"], B4_delta=r["B4_delta"],
                alpha2hat_2=r["alpha2hat_2"], k4=r["k4"], k4_B=r["k4_B"], I=r["I"], J3=r["J3"], a3_max_abs=a3max,
                slot_const_max=float(abs(o.slot_const).max()), o4_route2_sha16=sha)
if __name__ == "__main__":
    J = jobs()
    if "--check" in sys.argv:
        rows = [json.loads(l) for l in open(OUT)] if os.path.exists(OUT) else []
        ok = all(math.isfinite(r["B4"]) and "tal_on" in r for r in rows) and set(r["key"] for r in rows) <= set(j["key"] for j in J)
        bad = [r["key"] for r in rows if r["var"] == "ae_zero" and (r["B4"] != 0 and abs(r["B4"]) > 1e-12)]
        print("b4_null_test check", "PASS" if ok else "FAIL", "computed", len(rows), "of", len(J), "ae_zero B4 nonzero:", bad); sys.exit(0 if ok else 1)
    wi, wn = (int(x) for x in sys.argv[sys.argv.index("--worker") + 1].split("/")) if "--worker" in sys.argv else (0, 1)
    for n, j in enumerate(J):
        if n % wn != wi: continue
        dn = set(json.loads(l)["key"] for l in open(OUT)) if os.path.exists(OUT) else set()
        if j["key"] in dn: continue
        t0 = time.time()
        try: o = run(j)
        except Exception as e: print("FAILED", j["key"], repr(e)[:300], flush=True); continue
        rec = dict(key=j["key"], var=j["var"], tal_on=j["tal_on"], eos=j["eos"], M=j["M"], **o, t=time.time() - t0)
        with open(OUT, "a") as f: f.write(json.dumps(rec) + "\n")
        print(json.dumps(rec)[:300], flush=True)
