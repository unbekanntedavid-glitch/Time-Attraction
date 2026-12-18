#!/usr/bin/env python3
"""rout_study.py - outer-boundary dependence of the l = 1 spectrum with the interior grid held fixed (720 nodes inside the star,
96 nodes per decade outside), r_out = 1e3 .. 1e7 R, outer conditions Dirichlet / Neumann / Robin (Sturm count and all negative
omega^2) and Sommerfeld (real growth rates of the damped system by Sturm bisection).  Separates boundary effects from resolution effects.
Usage: python3 rout_study.py -> results/rout_study.json (resumable per point);  --check recomputes one Dirichlet value (1e-9)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
import l1core as C
OUT = os.path.join(TOP, "results", "rout_study.json")
PTS = [("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), ("H4", 1.4, 1e-5, 1e-8, 2.279507e-7), ("SLy", 1.4, 1e-5, 1e-8, 1.228741e-7),
       ("H4", 1.4, 1e-5, 1e-8, 2.441524e-7), ("H4", 1.4, 1e-3, 2e-7, 2e-7), ("SLy", 1.4, 1e-2, 2e-7, 2e-7)]
DEC = (3, 4, 5, 6, 7)
def key(p): return "%s_%.1f_c1=%.3e_c14=%.3e_c2=%.6e" % p
def system(p, k, bc):
    N = 720 + 96 * k; return C.System(p[0], p[1], C.cpl_from(*p[2:5]), N=N, rout_fac=10.0 ** k, bc=bc, frac_in=(720 + 0.5) / N)
if __name__ == "__main__":
    if "--check" in sys.argv:
        D = json.load(open(OUT)); p = PTS[0]; n0, ev = system(p, 5, "dirichlet").lowest_omega2(None, rel=1e-11)
        ok = abs(ev[0] / D[key(p)]["dirichlet"]["5"]["omega2"][0] - 1) < 1e-9; print("rout_study check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    D = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for p in PTS:
        if key(p) in D: continue
        t0 = time.time(); o = dict(eos=p[0], M=p[1], c1=p[2], c14=p[3], c2=p[4])
        for bc in ("dirichlet", "neumann", "robin", "sommerfeld"):
            o[bc] = {}
            for k in DEC:
                s = system(p, k, bc); n0, ev = s.lowest_omega2(None, rel=1e-11); row = dict(n0=n0, omega2=ev, nin=int(s.N * (720 + 0.5) / s.N))
                if bc == "sommerfeld":
                    row["damped_real_rates"] = s.damped_rates()
                o[bc][str(k)] = row
        o["runtime_s"] = time.time() - t0; D[key(p)] = o
        tmp = OUT + ".tmp"; json.dump(D, open(tmp, "w"), indent=1); os.replace(tmp, OUT); print(time.strftime("%H:%M:%S"), key(p), json.dumps(o), flush=True)
