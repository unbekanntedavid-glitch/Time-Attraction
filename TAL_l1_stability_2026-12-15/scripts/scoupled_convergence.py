#!/usr/bin/env python3
"""scoupled_convergence.py - grid convergence of the static negative mode and of the Laplace-domain s_coupled (l1metric.run_point:
frozen-metric Sturm eigenvalue omega^2 and the metric-coupled omega^2 after one iteration in s), the same operator that gate 3 uses
(coupled_mol.s_coupled; the fluid rows, TAL_CORE and the centre-of-mass condition act only on the time-domain system, not on it).
N is the number of finite elements of the aether grid (l1core.System, uniform in ln r) in every script.
Series: H4 1.4, c1 = 1e-3 (c14 = c2 = 2e-7): N = 1200, 2400, 4800, 9600, 19200; SLy 1.4, c1 = 1e-2 (c14 = c2 = 2e-7): N = 2400 ... 38400.
Richardson extrapolation of omega^2 from the three finest N (observed order p = log2(d1/d2)); error bar = |extrapolated - finest|
plus the change of the extrapolate under p -> 2; compared with the independent ODE shooting value (results/shooting_scaled.json).
Output results/scoupled_convergence.json (runs sequentially, resumable: python3 scoupled_convergence.py [H4|SLy]); --check recomputes H4 N = 2400.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time, warnings; warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "scoupled_convergence.json")
SER = {"H4_c1=1e-3": (("H4", 1.4, 1e-3, 2e-7, 2e-7), (1200, 2400, 4800, 9600, 19200), "validate_H4_c1=1e-3"),
       "SLy_c1=1e-2": (("SLy", 1.4, 1e-2, 2e-7, 2e-7), (2400, 4800, 9600, 19200, 38400), "SLy_c1=1e-2_rout1e4")}

def one(par, N):
    import l1metric as L1, extra_checks as EC
    t0 = time.time(); o, P = L1.run_point(EC.MS_(), *par, N=N); m = o["modes"][0] if o["modes"] else {}
    return dict(N=N, sturm_n0=o["sturm_n0"], omega2_frozen=m.get("omega2_frozen"), omega2_coupled=m.get("omega2_coupled"),
                s_coupled=m.get("sigma_coupled_per_km"), sigma_frozen=m.get("sigma_frozen_per_km"), rel_shift_omega2=m.get("rel_shift_omega2"),
                ls_rel_residual=m.get("ls_rel_residual"), seconds=round(time.time() - t0))

def rich(Ns, w):
    w3 = w[-3:]; d1, d2 = w3[1] - w3[0], w3[2] - w3[1]; r = d1 / d2 if d2 else float("inf"); p = math.log2(r) if r > 1 else None
    if p is None: return dict(converging=False, ratio=r)
    ext = w3[2] + d2 / (r - 1); ext2 = w3[2] + d2 / 3.0
    err = abs(ext - w3[2]) + abs(ext - ext2)
    return dict(converging=True, observed_order=p, ratio=r, omega2_extrapolated=ext, omega2_error=err, omega2_extrapolated_p2=ext2,
                sigma_extrapolated=math.sqrt(-ext), sigma_error=0.5 * err / math.sqrt(-ext))

def analyse(D):
    S = json.load(open(os.path.join(TOP, "results", "shooting_scaled.json"))); A = {}
    for st, (par, Ns, sk) in SER.items():
        rows = [D.get("%s/N=%d" % (st, N)) for N in Ns]; rows = [x for x in rows if x and x["omega2_frozen"] is not None and x["omega2_frozen"] < 0]
        if len(rows) < 3: continue
        N_ = [x["N"] for x in rows]; wf = [x["omega2_frozen"] for x in rows]; wc = [x["omega2_coupled"] for x in rows]
        orders = [math.log2((wf[i + 1] - wf[i]) / (wf[i + 2] - wf[i + 1])) for i in range(len(wf) - 2) if (wf[i + 1] - wf[i]) / (wf[i + 2] - wf[i + 1]) > 0]
        sh = S[sk]["runs"]; ws = sh[sorted(sh, key=int)[-1]]["omega2"]
        rf, rc = rich(N_, wf), rich(N_, wc)
        A[st] = dict(N=N_, omega2_frozen=wf, omega2_coupled=wc, s_coupled=[x["s_coupled"] for x in rows], sigma_frozen=[x["sigma_frozen"] for x in rows],
                     rel_shift_omega2=[x["rel_shift_omega2"] for x in rows], observed_orders_frozen=orders, richardson_frozen=rf, richardson_coupled=rc,
                     shooting_omega2=ws, shooting_sigma=math.sqrt(-ws),
                     rel_richardson_frozen_vs_shooting=(rf["omega2_extrapolated"] / ws - 1) if rf.get("converging") else None,
                     negative_at_all_N=all(x < 0 for x in wf), sturm_n0=[x["sturm_n0"] for x in rows])
    return A

if __name__ == "__main__":
    D = json.load(open(OUT)) if os.path.exists(OUT) else {}
    if "--check" in sys.argv:
        a = one(SER["H4_c1=1e-3"][0], 2400); b = D["H4_c1=1e-3/N=2400"]
        ok = all(abs(a[x] - b[x]) <= 1e-12 + 1e-7 * abs(b[x]) for x in ("omega2_frozen", "omega2_coupled")) and D.get("analysis") == analyse({k: v for k, v in D.items() if k != "analysis"})
        print("scoupled_convergence check", "PASS" if ok else "FAIL", a["s_coupled"], b["s_coupled"]); sys.exit(0 if ok else 1)
    only = sys.argv[1:]
    for st, (par, Ns, sk) in SER.items():
        if only and st.split("_")[0] not in only: continue
        for N in Ns:
            k = "%s/N=%d" % (st, N)
            if k in D: continue
            D[k] = one(par, N); print(k, json.dumps(D[k]), flush=True)
            D["analysis"] = analyse({x: y for x, y in D.items() if x != "analysis"})
            json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)
    D["analysis"] = analyse({x: y for x, y in D.items() if x != "analysis"}); json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)
    print(json.dumps(D["analysis"], indent=1)); print("scoupled convergence done")
