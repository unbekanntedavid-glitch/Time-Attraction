#!/usr/bin/env python3
"""Gate 3: reproducible extraction of the no-aether eigenvalues with the largest real part (work/topeigs.py method).
The stored lists of the controls (coupled_mol.top_eigs: shift-invert searches at 0.002, 0.01, 0.05 km^-1, k = 10, four eigenvalues kept)
were computed with ARPACK's random start vector; repeated runs returned different subsets (e.g. H4 N = 2400, TAL_CORE = 0, attempt-5 scheme:
2.99e-3 in results/gate3_core_sensitivity.json, 5.76e-3 in the union below).  Here the start vector is fixed (coupled_mol.eig_near) and the
searches use k = 12 and k = 24; the union of all eigenvalues with real part > 1e-5 km^-1 is kept, and the largest real part is reported.
Cases: attempt-6 control (centre-of-mass condition on, TAL_CORE = 1e-3, N = 1200/2400/4800, both stars) and the TAL_CORE sensitivity
(condition off, TAL_CORE = 0, 5e-4, 1e-3, 2e-3, N = 2400/4800) with the aether-on pencil eigenvalue next to the Laplace-domain s_coupled.
Output results/gate3_topeigs.json; --check recomputes the attempt-6 H4 N = 1200 case.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import sys, os, json, time, numpy as np, warnings; warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "gate3_topeigs.json")

def one(star, N, scheme, core):
    import coupled_mol as CM
    CM.STAG = CM.REG = CM.FIX0 = True; CM.CORE = core; CM.CMC = scheme == "cm"
    t0 = time.time(); P, O = CM.point(star, N); Q = CM.pencil(O); U = []
    for tg in (0.002, 0.01, 0.05):
        for k in (12, 24):
            s, V = CM.eig_near(Q, tg, k=k)
            for z in s:
                if z.real > 1e-5 and not any(abs(z - w) < 1e-7 * max(1.0, abs(z)) for w in U): U.append(complex(z))
    U.sort(key=lambda z: -z.real)
    o = dict(star=star, N=N, scheme=scheme, core=core, union=[[z.real, z.imag] for z in U[:12]], max_real_part=U[0].real if U else None,
             core_nodes=int(O.get("core_nodes", 0)))
    try:
        s0, sc = CM.s_coupled(P); s, V = CM.eig_near(CM.pencil(O, aether=True), sc, k=12); i = int(np.argmin(np.abs(s - sc)))
        o.update(s_coupled_laplace=sc, sigma_frozen=s0, pencil_eig_near_s_coupled=[float(s[i].real), float(s[i].imag)], rel_pencil_vs_laplace=float(s[i].real / sc - 1))
    except ValueError: o["s_coupled_laplace"] = None
    o["seconds"] = round(time.time() - t0); return o

def key(star, N, scheme, core): return "%s/N=%d/%s/core=%g" % (star, N, "attempt6_cm" if scheme == "cm" else "attempt5_nocm", core)

CASES = [(st, N, "cm", 1e-3) for st in ("H4_c1=1e-3", "SLy_c1=1e-2") for N in (1200, 2400, 4800)] + \
        [(st, N, "nocm", c) for st in ("H4_c1=1e-3", "SLy_c1=1e-2") for N in (2400, 4800) for c in (0.0, 5e-4, 1e-3, 2e-3)]

def summary(D):
    C = {k: v for k, v in D.items() if k != "summary"}
    S = {}
    for st in ("H4_c1=1e-3", "SLy_c1=1e-2"):
        e = [C.get(key(st, N, "cm", 1e-3)) for N in (1200, 2400, 4800)]
        if all(e): S["control_attempt6/" + st] = dict(N=[1200, 2400, 4800], max_real_part=[x["max_real_part"] for x in e])
        for N in (2400, 4800):
            r = [C.get(key(st, N, "nocm", c)) for c in (0.0, 5e-4, 1e-3, 2e-3)]
            if all(r):
                tops = [x["max_real_part"] for x in r]; on = tops[1:]; b = r[0]
                S["sensitivity/%s/N=%d" % (st, N)] = dict(
                    max_real_part_by_core={("%g" % c): x["max_real_part"] for c, x in zip((0.0, 5e-4, 1e-3, 2e-3), r)},
                    core_nodes_by_core={("%g" % c): x["core_nodes"] for c, x in zip((5e-4, 1e-3, 2e-3), r[1:])},
                    top_spread_ratio_over_cores=max(on) / min(on), top_ratio_largest_over_smallest_core=on[-1] / on[0],
                    monotone_decreasing_with_core=all(x > y for x, y in zip(tops, tops[1:])),
                    rel_pencil_vs_laplace_by_core={("%g" % c): x.get("rel_pencil_vs_laplace") for c, x in zip((0.0, 5e-4, 1e-3, 2e-3), r)},
                    s_coupled_laplace=r[0].get("s_coupled_laplace"),
                    max_rel_pencil_vs_pre=max(abs(x["pencil_eig_near_s_coupled"][0] / b["pencil_eig_near_s_coupled"][0] - 1) for x in r[1:]),
                    max_rel_sigma_frozen_vs_pre=max(abs(x["sigma_frozen"] / b["sigma_frozen"] - 1) for x in r[1:]))
    sv = [v for k, v in S.items() if k.startswith("sensitivity/")]
    if sv:
        S["physical_unchanged"] = all(v["max_rel_pencil_vs_pre"] <= 1e-4 and v["max_rel_sigma_frozen_vs_pre"] <= 1e-4 for v in sv)
        S["max_rel_physical_vs_pre"] = max(max(v["max_rel_pencil_vs_pre"], v["max_rel_sigma_frozen_vs_pre"]) for v in sv)
        S["top_insensitive"] = all(v["top_spread_ratio_over_cores"] <= 1.25 for v in sv)
        S["max_top_spread_ratio"] = max(v["top_spread_ratio_over_cores"] for v in sv)
        S["min_core_nodes"] = min(min(v["core_nodes_by_core"].values()) for v in sv)
    return S

if __name__ == "__main__":
    if "--check" in sys.argv:
        R = json.load(open(OUT)); a = one("H4_c1=1e-3", 1200, "cm", 1e-3); b = R[key("H4_c1=1e-3", 1200, "cm", 1e-3)]
        ok = abs(a["max_real_part"] - b["max_real_part"]) <= 1e-9 + 1e-6 * abs(b["max_real_part"]) and R.get("summary") == summary({k: v for k, v in R.items() if k != "summary"})
        print("gate3_topeigs check", "PASS" if ok else "FAIL", a["max_real_part"], b["max_real_part"]); sys.exit(0 if ok else 1)
    only = sys.argv[1:]   # optional: keys to compute, e.g. "H4 4800 cm"
    D = json.load(open(OUT)) if os.path.exists(OUT) else {}
    import fcntl
    for star, N, scheme, core in CASES:
        kk = key(star, N, scheme, core)
        if only and not (star.split("_")[0] == only[0] and str(N) == only[1] and scheme == only[2] and (len(only) < 4 or float(only[3]) == core)): continue
        if kk in D: continue
        D[kk] = one(star, N, scheme, core); print(kk, json.dumps(D[kk]), flush=True)
        with open(OUT + ".lock", "w") as lk:
            fcntl.flock(lk, fcntl.LOCK_EX); E = json.load(open(OUT)) if os.path.exists(OUT) else {}; E[kk] = D[kk]
            E = {k: v for k, v in E.items() if k != "summary"}; E["summary"] = summary(E)
            json.dump(dict(sorted(E.items())), open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)
    print("gate3_topeigs done")
