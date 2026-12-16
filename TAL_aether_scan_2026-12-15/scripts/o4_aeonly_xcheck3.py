#!/usr/bin/env python3
"""o4_aeonly_xcheck3.py - aether-only (TAL off) comparison of the fixed O(Omega^4) code o4_route3.py with the independent code
(/workspace/tal_omega4_independent_2026-12-15/results/summary_mine.json, read only).  Compared quantity: k4_B = B4 / B2 (km^2,
convention independent) and B2 (km^3).  Tolerances on k4_B taken from the independent check's own convergence statements
(progress.md there): bench-1 ('new') SLy +-20 % (spread 507..760), APR4 +-40 %, H4 +-20 % (SLy value used, no own H4 study);
bench-2 ('old') and the H4 c14 = 2e-6 points +-1 % (convergence < 1e-4 / Nth 20 change 0.05 %, M4bar effect < 1 %);
SLy c14 = 2e-9: +-20 % (bench-1 neighbourhood).  Output results/o4_aeonly_xcheck3.jsonl.
The --check mode passes when every row is present and TAL is off in every row; it prints, and does not hide, every case outside its
tolerance (the agreement itself is reported, not enforced).
Usage: python3 o4_aeonly_xcheck3.py [--worker i/n] ; python3 o4_aeonly_xcheck3.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time, hashlib
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "o4_aeonly_xcheck3.jsonl"); VAL = "/workspace/tal_validation_open_2026-12-15/scripts"
IND = "/workspace/tal_omega4_independent_2026-12-15/results/summary_mine.json"
B1 = (5e-6, 4e-6, -5e-6, -4.9995e-6); B2c = (5e-06, 4.001032e-06, -4.9999999995e-06, -1e-06); C2H = 2.000008000032e-06
CASES = [("SLy_1.4_b1", "SLy", B1, 0.20), ("H4_1.4_b1", "H4", B1, 0.20), ("APR4_1.4_b1", "APR4", B1, 0.40),
         ("SLy_1.4_b2", "SLy", B2c, 0.01), ("H4_1.4_b2", "H4", B2c, 0.01), ("APR4_1.4_b2", "APR4", B2c, 0.01),
         ("SLy_1.4_c14_2e-9", "SLy", (5e-6, 4e-6, -5e-6, -4.998e-6), 0.20),
         ("H4_1.4_c14_2e-6_c1_1e-5", "H4", (1e-5, C2H, -1e-5, 2e-6 - 1e-5), 0.01),
         ("H4_1.4_c14_2e-6_c1_1e-4", "H4", (1e-4, C2H, -1e-4, 2e-6 - 1e-4), 0.01),
         ("H4_1.4_c14_2e-6_c1_1e-3", "H4", (1e-3, C2H, -1e-3, 2e-6 - 1e-3), 0.01)]
def jobs():
    J = [dict(key="%s|1" % t, tag=t, eos=e, cpl=c, tol=tol, refine=1) for t, e, c, tol in CASES]
    J += [dict(key="%s|2" % t, tag=t, eos=e, cpl=c, tol=tol, refine=2) for t, e, c, tol in CASES if t in ("SLy_1.4_b1", "SLy_1.4_b2", "H4_1.4_c14_2e-6_c1_1e-4", "H4_1.4_b1", "H4_1.4_c14_2e-6_c1_1e-3")]
    return J
def ind():
    return {x["tag"]: x for x in json.load(open(IND))}
def run(j):
    sys.path.insert(0, HERE); sys.path.insert(1, VAL); import o4_route3 as O
    o = O.O4(j["eos"], 1.4, "new", cpl=j["cpl"], aether_only=True, verbose=False, refine=j["refine"])
    o.scalar_fields(); o.solve_a3(); o.solve_b(); r = o.observable()
    sha = hashlib.sha256(open(os.path.join(HERE, "o4_route3.py"), "rb").read()).hexdigest()[:16]
    return dict(B2=r["B2"], B4=r["B4"], k4_B=r["k4_B"], k4=r["k4"], I=r["I"], J3=r["J3"], o4_route3_sha16=sha)
if __name__ == "__main__":
    J = jobs()
    if "--check" in sys.argv:
        rows = [json.loads(l) for l in open(OUT)] if os.path.exists(OUT) else []; D = ind(); ok = len(rows) == len(J); out = {}
        fin = {}
        for r in rows:
            if r["tag"] not in fin or r["refine"] > fin[r["tag"]]["refine"]: fin[r["tag"]] = r
        for t, r in sorted(fin.items()):
            x = D[t]; dk = r["k4_B"] / x["k4_B_km2"] - 1; db = r["B2"] / x["B2_theirs_km3"] - 1
            good = abs(dk) <= r["tol"]; ok = ok and r["tal_on"] is False
            out[t] = dict(refine=r["refine"], k4B_ours=round(r["k4_B"], 1), k4B_ind=round(x["k4_B_km2"], 1), rel=round(dk, 4), tol=r["tol"], B2_rel=round(db, 4), within=good)
        bad = ["%s %+.1f%% (tol %d%%)" % (t, 100 * v["rel"], round(100 * v["tol"])) for t, v in sorted(out.items()) if not v["within"]]
        print(json.dumps(out, indent=0))
        print("o4_aeonly_xcheck3 check", "PASS" if ok else "FAIL", "(rows", len(rows), "of", len(J), "all TAL off); k4_B within tolerance", len(out) - len(bad), "of", len(out), "; outside:", "; ".join(bad) or "none")
        sys.exit(0 if ok else 1)
    wi, wn = (int(x) for x in sys.argv[sys.argv.index("--worker") + 1].split("/")) if "--worker" in sys.argv else (0, 1)
    for n, j in enumerate(J):
        if n % wn != wi: continue
        dn = set(json.loads(l)["key"] for l in open(OUT)) if os.path.exists(OUT) else set()
        if j["key"] in dn: continue
        t0 = time.time()
        try: o = run(j)
        except Exception as e: print("FAILED", j["key"], repr(e)[:300], flush=True); continue
        rec = dict(key=j["key"], tag=j["tag"], eos=j["eos"], M=1.4, refine=j["refine"], cpl=list(j["cpl"]), tol=j["tol"], tal_on=False, **o, t=time.time() - t0)
        with open(OUT, "a") as f: f.write(json.dumps(rec) + "\n")
        print(json.dumps(rec)[:240], flush=True)
