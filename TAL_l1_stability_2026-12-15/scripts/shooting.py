#!/usr/bin/env python3
"""shooting.py - independent second method for the l = 1 growth rates: ODE shooting with a Magnus integrator.
For a trial value s2 = omega^2 the shifted functional E2[y] - (s2/2) int m |y|^2 dr has the Euler-Lagrange system
   (A y' + B y)' - B^T y' - (C - s2 m) y = 0 ,   first-order form in t = ln r with P = A y' + B y:
   d/dt (y, P) = r [ A^-1 (P - B y) ,  B^T A^-1 (P - B y) + (C - s2 m) y ].
The two solutions regular at the centre (y = e1, e2, P = B y) are propagated by the fourth-order Magnus method (two Gauss points per
step, matrix exponential of the 4x4 generator, exact for the exponential growth/decay in the far zone where an explicit integrator is
stiff), re-orthonormalised after every step by a QR of the row-weighted frame (rows y and 1e-6 r A^-1 P, so that the large P of the
exponentially growing far zone does not swamp the y-block) with positive diagonal: a column operation with det R > 0, so the sign of det(y-block) is preserved.
  * conjugate-point count: sign changes of det(y-block) along r  ->  number of generalised eigenvalues below s2 (Morse index theorem);
  * eigenvalue condition with the scan's outer Dirichlet condition: D(s2) = det(y-block at r_out) = 0, solved with Brent's method
    inside the bracket found by the count.
No finite-element matrix is used: an independent discretisation of the same operator (A, B, C from the scan's symbolic Lagrangian,
m from derive_l1_dynamics.py D1).  Step-size convergence: n = 40000, 80000, 160000 steps (uniform in ln r); the three agree to the
rounding level (~1e-7 relative), so the 160000-step value is quoted with the spread of the three as its step-size uncertainty.
Usage: python3 shooting.py   -> results/shooting.json (resumable per point);  python3 shooting.py --check (counts at s2 = 0, two points)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
import l1core as C
from stab import coefs
OUT = os.path.join(TOP, "results", "shooting.json")
POINTS = [("H4", 1.4, 1e-5, 1e-8, 2.128241e-7, 1), ("H4", 1.4, 1e-5, 1e-8, 2.279507e-7, 1), ("H4", 1.4, 1e-5, 1e-8, 1.7366e-7, 1),
          ("SLy", 1.4, 1e-5, 1e-8, 1.228741e-7, 2), ("SLy", 1.4, 1e-5, 1e-8, 2.4843e-7, 1), ("H4", 1.4, 1e-5, 1e-8, 2.441524e-7, 0),
          ("SLy", 1.4, 1e-4, 1e-7, 1e-7, 2), ("SLy", 2.0, 1e-5, 1e-8, 1e-7, 4),
          ("H4", 1.4, 1e-3, 2e-7, 2e-7, 1), ("SLy", 1.4, 1e-2, 2e-7, 2e-7, 1)]      # last two: scan 'stable', Sturm count 1

class Shooter:
    def __init__(self, eos, M, cpl, kT=1.0, nsteps=80000, rout_fac=1e5):
        st = C.star(eos, M); L = C.sym(); self.st = st
        t0, t1 = math.log(st.r_start), math.log(rout_fac * st.R); self.tn = np.linspace(t0, t1, nsteps + 1); h = np.diff(self.tn); self.h = h
        g = 0.5 / math.sqrt(3.0); c14 = cpl["c1"] + cpl["c4"]; self.parts = []
        for s in (0.5 - g, 0.5 + g):
            r = np.exp(self.tn[:-1] + s * h); A, B, Cc = coefs(st, L, cpl, kT, r); m = C.kinetic_density(st, r, c14)
            Ai = np.moveaxis(1.0 / np.array([A[0, 0], A[1, 1]]), 0, -1)          # (n, 2)
            B = np.moveaxis(B, 2, 0); Cc = np.moveaxis(Cc, 2, 0); m = np.moveaxis(m, 0, -1)
            F0 = np.zeros((r.size, 4, 4)); Ainv = np.zeros((r.size, 2, 2)); Ainv[:, 0, 0] = Ai[:, 0]; Ainv[:, 1, 1] = Ai[:, 1]
            AB = Ainv @ B
            F0[:, :2, :2] = -AB; F0[:, :2, 2:] = Ainv
            F0[:, 2:, :2] = Cc - np.transpose(B, (0, 2, 1)) @ AB; F0[:, 2:, 2:] = np.transpose(B, (0, 2, 1)) @ Ainv
            Fm = np.zeros((r.size, 4, 4)); Fm[:, 2, 0] = -m[:, 0]; Fm[:, 3, 1] = -m[:, 1]       # d F / d s2
            self.parts.append((r[:, None, None] * F0, r[:, None, None] * Fm))
        rn = np.exp(self.tn); An, _, _ = coefs(st, L, cpl, kT, rn)
        # row weights (y, 1e-6 r A^-1 P): the orthonormalisation is y-dominated, so det(y-block) stays O(1) away from conjugate points
        # (unweighted or r A^-1 weighting lets the P rows dominate in the exponentially growing far zone; work/t6.py, t7.py)
        self.W = np.stack([np.ones_like(rn), np.ones_like(rn), 1e-6 * rn / An[0, 0], 1e-6 * rn / An[1, 1]], axis=1)
        A0, B0, _ = coefs(st, L, cpl, kT, np.array([st.r_start])); B0 = B0[:, :, 0]
        self.Y0 = np.array([np.r_[1.0, 0.0, B0 @ [1.0, 0.0]], np.r_[0.0, 1.0, B0 @ [0.0, 1.0]]]).T     # columns = solutions

    def propagate(self, s2):
        (F1, G1), (F2, G2) = self.parts; A1 = F1 + s2 * G1; A2 = F2 + s2 * G2; h = self.h[:, None, None]
        Om = 0.5 * h * (A1 + A2) + (math.sqrt(3.0) / 12.0) * h * h * (A2 @ A1 - A1 @ A2)
        E = expm(Om)
        W = self.W
        Y = self.Y0.copy(); Q, R = np.linalg.qr(W[0][:, None] * Y); Y = (Q * np.sign(np.diag(R))[None, :]) / W[0][:, None]
        sgn = np.sign(np.linalg.det(Y[:2, :])); zeros = 0
        for k in range(E.shape[0]):
            Y = E[k] @ Y; w = W[k + 1][:, None]
            Q, R = np.linalg.qr(w * Y); Y = (Q * np.sign(np.diag(R))[None, :]) / w     # weighted QR: column operations with det R > 0
            s = np.sign(np.linalg.det(Y[:2, :]))
            if s != sgn and s != 0: zeros += 1; sgn = s
        return zeros, float(np.linalg.det(Y[:2, :]))

def rout_for(guesses):
    """outer radius of the shooting: 1e5 R (the scan's) unless the mode is strongly bound (omega^2 < -0.01 km^-2); then 1e3 R, because
    the far-zone growth exp(sigma r / v) over 1e5 R makes the y-block of the frame lose all digits (work/t10.py: 966 spurious sign
    changes at s2 = -0.5).  rout_study.py shows that such modes do not change between r_out = 1e3 R and 1e7 R (relative < 1e-9)."""
    return 1e3 if guesses and min(guesses) < -0.01 else 1e5

def solve_point(p, guesses, nsteps):
    eos, M, c1, c14, c2 = p[:5]; sh = Shooter(eos, M, C.cpl_from(c1, c14, c2), nsteps=nsteps, rout_fac=rout_for(guesses))
    out = dict(count_at_0=sh.propagate(0.0)[0], omega2=[])
    for j, g in enumerate(guesses):
        lo, hi = 1.02 * g, 0.98 * g
        while sh.propagate(lo)[0] > j: lo *= 1.1
        while sh.propagate(hi)[0] <= j: hi *= 0.9
        root = brentq(lambda z: sh.propagate(z)[1], lo, hi, xtol=1e-16, rtol=1e-12, maxiter=100)
        out["omega2"].append(root)
    return out

if __name__ == "__main__":
    if "--check" in sys.argv:
        ok = True
        for p in (POINTS[1], POINTS[5]):
            n = Shooter(p[0], p[1], C.cpl_from(*p[2:5]), nsteps=40000).propagate(0.0)[0]; ok &= (n == p[5]); print(p[:5], "count", n, "expected", p[5])
        print("shooting check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    D = json.load(open(OUT)) if os.path.exists(OUT) else {}
    for p in POINTS:
        k = "%s_%.1f_c1=%.3e_c14=%.3e_c2=%.6e" % p[:5]
        if k in D: continue
        t0 = time.time()
        s = C.System(p[0], p[1], C.cpl_from(*p[2:5]), N=2400); n0, fem = s.lowest_omega2(None, rel=1e-11); fem = [e for e in fem if e < 0]
        o = dict(eos=p[0], M=p[1], c1=p[2], c14=p[3], c2=p[4], expected_morse=p[5], fem_N2400_sturm=n0, fem_N2400_omega2=fem, runs={}, rout_fac=rout_for(fem))
        for ns in (40000, 80000, 160000):
            o["runs"][str(ns)] = solve_point(p, fem, ns)
        if fem:
            w = [[o["runs"][str(ns)]["omega2"][j] for ns in (40000, 80000, 160000)] for j in range(len(fem))]
            o["omega2_160000"] = [x[2] for x in w]; o["step_spread_rel"] = [(max(x) - min(x)) / abs(x[2]) for x in w]   # 40k/80k/160k agree to rounding
            o["sigma_per_km"] = [math.sqrt(-x) for x in o["omega2_160000"]]
        o["runtime_s"] = time.time() - t0
        D[k] = o; tmp = OUT + ".tmp"; json.dump(D, open(tmp, "w"), indent=1); os.replace(tmp, OUT)
        print(time.strftime("%H:%M:%S"), k, json.dumps(o), flush=True)
