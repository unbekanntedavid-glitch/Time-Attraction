#!/usr/bin/env python3
"""time_domain.py - linear time evolution of the l = 1 aether tilt (l1core.System, Newmark average acceleration) on representative
stars, growth-rate fits, time-step convergence and comparison with the static spectrum (sigma^2 = -omega^2_min); outer-boundary study.
Cases (c13 = 0, kT = 1, i.e. the TAL benchmark coupling):
  row     c1 = 1e-5, c14 = 1e-8, H4 1.4 and SLy 1.4, c2 on both sides of the static Morse-index change and at the two true zeros
  grid    stable / unstable scan points with other c1 (and SLy 2.0), the smallest stable |alpha2-hat| point, the v3 proposed benchmark
  bc      Dirichlet / Neumann / Robin / Sommerfeld / sponge and r_out = 1e5, 1e6, 1e7 R at six points
Every case is written to results/time_domain_<row|grid|bc>.json as soon as it is done (resumable: finished cases are skipped).
Usage: python3 time_domain.py [--only row|grid|bc]     python3 time_domain.py --check (re-runs one short case, compares the fit, 1e-9)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import l1core as C
OUT = os.path.join(TOP, "results", "time_domain_%s.json")
TRACE = os.path.join(TOP, "results", "time_traces")

ROW = [("H4", 1.4, 1e-5, 1e-8, c2) for c2 in (1.7366e-7, 2.128241e-7, 2.279507e-7, 2.441524e-7, 3.0e-7)] + \
      [("SLy", 1.4, 1e-5, 1e-8, c2) for c2 in (1.228741e-7, 1.316074e-7, 2.4843e-7, 3.0e-7, 3.6e-7)]
GRID = [("H4", 1.4, 1e-2, 4e-6, 4.105296665093531e-06), ("H4", 1.4, 1e-3, 2e-7, 2e-7), ("H4", 1.4, 1e-3, 1e-8, 1e-7),
        ("SLy", 1.4, 1e-4, 1e-7, 1e-7), ("SLy", 1.4, 1e-2, 2e-7, 2e-7), ("SLy", 2.0, 1e-5, 1e-8, 1e-7), ("SLy", 1.4, 5e-6, 5e-10, 4e-6)]
BCP = [("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), ("H4", 1.4, 1e-5, 1e-8, 2.279507e-7), ("SLy", 1.4, 1e-5, 1e-8, 1.228741e-7), ("H4", 1.4, 1e-5, 1e-8, 2.441524e-7),
       ("H4", 1.4, 1e-3, 2e-7, 2e-7), ("SLy", 1.4, 1e-2, 2e-7, 2e-7)]     # the last two: scan 'stable' (Jacobi eigenvalue above -1e-9), Sturm count 1
BCS = [("dirichlet", 1e5, 1200), ("neumann", 1e5, 1200), ("robin", 1e5, 1200), ("sommerfeld", 1e5, 1200), ("sponge", 1e5, 1200),
       ("dirichlet", 1e6, 1440), ("dirichlet", 1e7, 1680), ("sommerfeld", 1e6, 1440), ("neumann", 1e6, 1440)]

def name(p, bc="dirichlet", rout=1e5, N=1200): return "%s_%.1f_c1=%.3e_c14=%.3e_c2=%.6e_%s_rout%.0e_N%d" % (p + (bc, rout, N))

def run_case(p, bc="dirichlet", rout=1e5, N=1200, dts=None, T=None, save_trace=True):
    eos, M, c1, c14, c2 = p; t0 = time.time()
    s = C.System(eos, M, C.cpl_from(c1, c14, c2), N=N, rout_fac=rout, bc=bc)
    o = dict(eos=eos, M=M, c1=c1, c14=c14, c2=c2, bc=bc, rout_fac=rout, N=N, R_km=s.st.R, v_out=list(map(float, s.v_out)))
    o["morse_dense"] = s.morse()[0] if bc in ("dirichlet", "sponge") else None
    n0, ev = s.lowest_omega2(None, rel=1e-11)
    o["sturm_n0"] = n0; o["omega2_negative_or_lowest"] = ev
    sig_static = math.sqrt(-ev[0]) if ev[0] < 0 else 0.0; o["sigma_static_per_km"] = sig_static
    if n0 > 0 or ev[0] < 0:
        x, rq, res = s.eigvec(ev[0]); pr = s.mode_profile(x)
        o.update(mode_rq=rq, mode_residual=res, mode_frac_in_R=pr["frac_in_R"], mode_frac_in_2R=pr["frac_in_2R"], mode_frac_beyond_100R=pr["frac_beyond_100R"])
    if s.damped:                     # real growth rates of the damped system (Sturm bisection on H + s C + s^2 M)
        dr = s.damped_rates(); o["damped_real_rates_per_km"] = dr; o["sigma_damped_per_km"] = float(dr[0]) if dr else 0.0
    # time domain
    rate_ref = sig_static if sig_static > 0 else None
    if T is None:
        T = 30.0 / rate_ref if rate_ref else 2.0e4
    if dts is None:
        base = 0.02 / rate_ref if rate_ref else 2.0
        dts = [2 * base, base, base / 2]
    z0, v0 = C.initial_data(s); runs = []
    for dt in dts:
        nst = int(round(T / dt)); every = max(1, nst // 600)
        tt, lnN, En = s.evolve(z0, v0, dt, nst, every)
        s1, s0 = C.fit_rate(tt, lnN)
        run = dict(dt=dt, nsteps=nst, T=float(tt[-1]), fit_last30=s1, fit_prev30=s0, growth_lnN=float(lnN[-1] - lnN[0]),
                   max_lnN=float(lnN.max() - lnN[0]), energy_rel_change_max=float(np.max(np.abs(En))))
        run["fit_corrected"] = C.newmark_correct(s1, dt) if s1 > 0 else s1
        runs.append(run)
        if save_trace and dt == dts[1]:
            os.makedirs(TRACE, exist_ok=True)
            np.savez_compressed(os.path.join(TRACE, name(p, bc, rout, N) + ".npz"), t=tt, lnN=lnN, E=En)
    o["runs"] = runs
    if len(runs) >= 3 and runs[0]["fit_last30"] > 0:          # Richardson in dt^2 on the raw fits
        a, b, c = runs[0]["fit_last30"], runs[1]["fit_last30"], runs[2]["fit_last30"]
        o["fit_richardson"] = c + (c - b) / 3.0; o["dt_order_observed"] = math.log(abs(a - b) / abs(b - c), 2) if abs(b - c) > 0 else None
    o["runtime_s"] = time.time() - t0
    return o

def load(part):
    fn = OUT % part
    return json.load(open(fn)) if os.path.exists(fn) else {}

def save(D, part):
    fn = OUT % part; tmp = fn + ".tmp"; json.dump(D, open(tmp, "w"), indent=1, default=float); os.replace(tmp, fn)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--only"); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    if a.check:
        D = load("row"); k = name(ROW[1]); ref = D[k]
        o = run_case(ROW[1], dts=[ref["runs"][1]["dt"]], T=ref["runs"][1]["T"], save_trace=False)
        ok = abs(o["runs"][0]["fit_last30"] / ref["runs"][1]["fit_last30"] - 1) < 1e-9 and o["sturm_n0"] == ref["sturm_n0"]
        print("time_domain check", "PASS" if ok else "FAIL", o["runs"][0]["fit_last30"], ref["runs"][1]["fit_last30"]); sys.exit(0 if ok else 1)
    parts = [a.only] if a.only else ["row", "grid", "bc"]
    for part in parts:
      D = load(part)
      jobs = {"row": [(p, "dirichlet", 1e5, 1200) for p in ROW], "grid": [(p, "dirichlet", 1e5, 1200) for p in GRID],
              "bc": [(p, bc, ro, N) for p in BCP for (bc, ro, N) in BCS]}[part]
      for (p, bc, ro, N) in jobs:
        k = name(p, bc, ro, N)
        if k in D: continue
        o = run_case(p, bc, ro, N); D[k] = o; save(D, part)
        r = o["runs"][1]
        print(time.strftime("%H:%M:%S"), k, "n0", o["sturm_n0"], "sig_static %.6e" % o["sigma_static_per_km"], "fit %.6e corr %.6e" % (r["fit_last30"], r["fit_corrected"]),
              "damped", o.get("sigma_damped_per_km"), "%.0fs" % o["runtime_s"], flush=True)
