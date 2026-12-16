#!/usr/bin/env python3
"""b4_null_test3.py - acceptance null test of the fixed O(Omega^4) code o4_route3.py (this package).  In the sector
c13 = c1 + c3 = 0, c14 = c1 + c4 = 0 the aether Lagrangian is -2 c1 twist^2 - c2 expansion^2, the exact aether solution is
twist- and expansion-free, so L(psi) carries no psi dependence and B2 = B4 = 0 for any c2.  Aether-only (TAL off) runs for
SLy, H4, APR4 at 1.4 Msun; variants: benchmark c1 with c2 = 4e-6 and c2 = 1e-3, c1 = c3 = c4 = 0 (gauge-fixed), all couplings 0;
radial refinement 1, 2 (and 3 for SLy) for convergence.  Output results/b4_null_test3.jsonl (resumable).
Usage: python3 b4_null_test3.py [--worker i/n] ; python3 b4_null_test3.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time, hashlib
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "b4_null_test3.jsonl"); VAL = "/workspace/tal_validation_open_2026-12-15/scripts"
C1 = 5e-6
VARIANTS = {"c2_4e-6": (C1, 4e-6, -C1, -C1), "c2_1e-3": (C1, 1e-3, -C1, -C1), "c1_0_c2_4e-6": (0.0, 4e-6, 0.0, 0.0), "zero": (0.0, 0.0, 0.0, 0.0),
            "ref_c14_2e-9": (C1, 4e-6, -C1, 2e-9 - C1)}
def jobs():
    J = []
    for ref in (1, 2, 3):
        for e in ("SLy", "H4", "APR4"):
            if ref == 3 and e != "SLy": continue
            for v in VARIANTS:
                if ref == 3 and v not in ("c2_4e-6", "c2_1e-3"): continue
                J.append(dict(key="%s|%s|%d" % (v, e, ref), var=v, eos=e, M=1.4, refine=ref, cpl=VARIANTS[v]))
    return J
def run(j):
    sys.path.insert(0, HERE); sys.path.insert(1, VAL); import o4_route3 as O
    o = O.O4(j["eos"], j["M"], "new", cpl=j["cpl"], aether_only=True, verbose=False, refine=j["refine"])
    o.scalar_fields(); o.solve_a3(); o.solve_b(); r = o.observable()
    sha = hashlib.sha256(open(os.path.join(HERE, "o4_route3.py"), "rb").read()).hexdigest()[:16]
    return dict(B2=r["B2"], B4=r["B4"], I=r["I"], J3=r["J3"], gauge_fixed=o.gauge_fixed, a3_cond_scaled=o.a3info.get("cond_scaled"),
                b_cond_scaled=o.binfo.get("cond_scaled"), a3_null=o.a3info.get("n_null"), b_null=o.binfo.get("n_null"), n_r=int(o.n), spline_k=o.spline_k, o4_route3_sha16=sha)
def summary(rows):
    S = {}
    for r in rows:
        if r["var"] == "ref_c14_2e-9": continue
        S.setdefault(r["var"] + "|" + r["eos"], {})[r["refine"]] = r["B4"]
    return S
if __name__ == "__main__":
    J = jobs()
    if "--check" in sys.argv:
        rows = [json.loads(l) for l in open(OUT)] if os.path.exists(OUT) else []
        ok = bool(rows) and all(math.isfinite(r["B4"]) and r["tal_on"] is False for r in rows) and set(r["key"] for r in rows) <= set(j["key"] for j in J)
        # acceptance (fixed in advance): (i) all-zero couplings give B2 = B4 = 0 exactly; (ii) for every star and null variant with
        # c2 > 0 the residual per unit c2, |B4| / c2, at the finest refinement is <= 0.1 km^5 (o4_route2: 130 SLy, 268 H4) and
        # not larger than at refinement 1; (iii) at the finest refinement |B4_null(c2 = 4e-6)| <= 1e-2 |B4(c14 = 2e-9)| of the same star.
        by = {}
        for r in rows: by.setdefault((r["var"], r["eos"]), {})[r["refine"]] = r
        res = {}; okz = True; ok2 = True; ok3 = True
        for (v, e), d in by.items():
            if v == "ref_c14_2e-9": continue
            fin = d[max(d)]
            if v == "zero": okz = okz and fin["B4"] == 0.0 and fin["B2"] == 0.0; res["%s|%s" % (v, e)] = fin["B4"]; continue
            c2 = fin["cpl"][1]; q = abs(fin["B4"]) / c2; res["%s|%s" % (v, e)] = q
            ok2 = ok2 and q <= 0.1 and (1 not in d or abs(fin["B4"]) <= abs(d[1]["B4"]) * (1 + 1e-12))
            if v == "c2_4e-6" and ("ref_c14_2e-9", e) in by:
                rf = by[("ref_c14_2e-9", e)]; ok3 = ok3 and abs(fin["B4"]) <= 1e-2 * abs(rf[max(rf)]["B4"])
        full = len(rows) == len(J); passed = full and okz and ok2 and ok3
        print("b4_null_test3 check", "PASS" if ok and passed else "FAIL", "rows", len(rows), "of", len(J), "zero exact", okz, "residual/c2 <= 0.1", ok2, "vs ref <= 1e-2", ok3)
        print(json.dumps({k: float("%.3g" % v) for k, v in res.items()}))
        sys.exit(0 if ok and passed else 1)
    wi, wn = (int(x) for x in sys.argv[sys.argv.index("--worker") + 1].split("/")) if "--worker" in sys.argv else (0, 1)
    for n, j in enumerate(J):
        if n % wn != wi: continue
        dn = set(json.loads(l)["key"] for l in open(OUT)) if os.path.exists(OUT) else set()
        if j["key"] in dn: continue
        t0 = time.time()
        try: o = run(j)
        except Exception as e: print("FAILED", j["key"], repr(e)[:300], flush=True); continue
        rec = dict(key=j["key"], var=j["var"], eos=j["eos"], M=j["M"], refine=j["refine"], cpl=list(j["cpl"]), tal_on=False, **o, t=time.time() - t0)
        with open(OUT, "a") as f: f.write(json.dumps(rec) + "\n")
        print(json.dumps(rec)[:260], flush=True)
