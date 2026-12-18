#!/usr/bin/env python3
"""convergence.py - grid convergence of the finite-element growth rates (Dirichlet, r_out = 1e5 R): N = 600, 1200, 2400, 4800 elements,
observed order and Richardson extrapolation, compared with the Magnus shooting value (results/shooting.json, no finite elements).
Also the grid distribution: 40 % / 60 % / 80 % of the elements inside the star at N = 2400.
Usage: python3 convergence.py -> results/convergence.json (resumable per point);  --check recomputes N = 600 of the first point (1e-9)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
import l1core as C
OUT = os.path.join(TOP, "results", "convergence.json")
PTS = [("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), ("H4", 1.4, 1e-5, 1e-8, 2.279507e-7), ("H4", 1.4, 1e-5, 1e-8, 1.7366e-7),
       ("SLy", 1.4, 1e-5, 1e-8, 1.228741e-7), ("SLy", 1.4, 1e-5, 1e-8, 2.4843e-7), ("H4", 1.4, 1e-3, 2e-7, 2e-7), ("SLy", 1.4, 1e-2, 2e-7, 2e-7), ("SLy", 1.4, 1e-4, 1e-10, 3e-7)]
NS = (600, 1200, 2400, 4800)
def key(p): return "%s_%.1f_c1=%.3e_c14=%.3e_c2=%.6e" % p
if __name__ == "__main__":
    if "--check" in sys.argv:
        D = json.load(open(OUT)); p = PTS[0]; n0, ev = C.System(p[0], p[1], C.cpl_from(*p[2:5]), N=600).lowest_omega2(None, rel=1e-11)
        ok = abs(ev[0] / D[key(p)]["N600"]["omega2"][0] - 1) < 1e-9; print("convergence check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    D = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for p in PTS:
        if key(p) in D: continue
        t0 = time.time(); o = dict(eos=p[0], M=p[1], c1=p[2], c14=p[3], c2=p[4])
        for N in NS:
            s = C.System(p[0], p[1], C.cpl_from(*p[2:5]), N=N); n0, ev = s.lowest_omega2(None, rel=1e-11)
            o["N%d" % N] = dict(n0=n0, omega2=ev); del s
        for fr in (0.4, 0.8):
            s = C.System(p[0], p[1], C.cpl_from(*p[2:5]), N=2400, frac_in=fr); n0, ev = s.lowest_omega2(None, rel=1e-11)
            o["N2400_frac%.1f" % fr] = dict(n0=n0, omega2=ev); del s
        nm = min(len(o["N%d" % N]["omega2"]) for N in NS); o["richardson"] = []; o["order"] = []
        for j in range(nm):
            a, b, c = (o["N%d" % N]["omega2"][j] for N in NS[1:])
            pp = math.log(abs(a - b) / abs(b - c), 2); o["order"].append(pp); o["richardson"].append(c + (c - b) / (2 ** pp - 1))
        o["runtime_s"] = time.time() - t0; D[key(p)] = o
        tmp = OUT + ".tmp"; json.dump(D, open(tmp, "w"), indent=1); os.replace(tmp, OUT); print(time.strftime("%H:%M:%S"), key(p), json.dumps(o), flush=True)
