#!/usr/bin/env python3
"""mode_profiles.py - radial profiles f(r), g(r) of the unstable l = 1 mode (inverse iteration, Dirichlet, r_out = 1e5 R, N = 2400 and 4800)
and where its kinetic norm sits: fractions inside R, 2 R, beyond 100 R, and the radius of the kinetic-density peak.
Usage: python3 mode_profiles.py -> results/mode_profiles.json and results/mode_profiles.npz;  --check recomputes one Rayleigh quotient (1e-9)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import l1core as C
OUT = os.path.join(TOP, "results", "mode_profiles.json")
PTS = [("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), ("H4", 1.4, 1e-5, 1e-8, 2.279507e-7), ("SLy", 1.4, 1e-5, 1e-8, 2.4843e-7),
       ("H4", 1.4, 1e-3, 2e-7, 2e-7), ("SLy", 1.4, 1e-2, 2e-7, 2e-7), ("SLy", 1.4, 1e-4, 1e-10, 3e-7)]
def key(p): return "%s_%.1f_c1=%.3e_c14=%.3e_c2=%.6e" % p
def run(p, N):
    s = C.System(p[0], p[1], C.cpl_from(*p[2:5]), N=N); n0, ev = s.lowest_omega2(1, rel=1e-11); x, rq, res = s.eigvec(ev[0]); pr = s.mode_profile(x)
    n = x.size // 2; dens = x * (s.Mm @ x); dn = dens[0::2] + dens[1::2]; ipk = int(np.argmax(dn))
    return s, dict(N=N, n0=n0, omega2=ev[0], rq=rq, residual=res, frac_in_R=pr["frac_in_R"], frac_in_2R=pr["frac_in_2R"], frac_beyond_100R=pr["frac_beyond_100R"],
                r_peak_over_R=float(s.r[ipk] / s.st.R), R_km=s.st.R), pr
if __name__ == "__main__":
    if "--check" in sys.argv:
        D = json.load(open(OUT)); p = PTS[0]; _, o, _ = run(p, 2400); ok = abs(o["rq"] / D[key(p)]["N2400"]["rq"] - 1) < 1e-9
        print("mode_profiles check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    D = {}; arrs = {}
    for i, p in enumerate(PTS):
        D[key(p)] = {}
        for N in (2400, 4800):
            s, o, pr = run(p, N); D[key(p)]["N%d" % N] = o
            if N == 2400:
                sc = max(np.max(np.abs(pr["f"])), np.max(np.abs(pr["g"])))
                arrs["r_%d" % i] = pr["r"] / s.st.R; arrs["f_%d" % i] = pr["f"] / sc; arrs["g_%d" % i] = pr["g"] / sc
            del s
        print(key(p), json.dumps(D[key(p)]), flush=True)
        json.dump(D, open(OUT, "w"), indent=1)
    np.savez_compressed(os.path.join(TOP, "results", "mode_profiles.npz"), keys=np.array([key(p) for p in PTS]), **arrs)
