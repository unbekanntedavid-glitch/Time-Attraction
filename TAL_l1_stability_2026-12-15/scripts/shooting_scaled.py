#!/usr/bin/env python3
"""shooting_scaled.py - retry of the shooting cross-check for the point the plain Magnus shooting could not finish
(SLy 1.4, c1 = 1e-2, c14 = 2e-7, c2 = 2e-7).  Cause found: the per-step Magnus generator Omega_k is extremely non-normal in the far
zone (||Omega_k|| up to ~1e12 while its eigenvalues are O(10-100)), because the flux rows P = r A y' carry the factor A ~ c/SCALE;
expm of such a matrix overflows in scaling-and-squaring even though the true growth per step is modest.
Scaled formulation: per step a diagonal similarity D_k (scipy matrix_balance, no permutation) gives Omega~ = D^-1 Omega D with a norm
of the size of its eigenvalues; exp(Omega) = D exp(Omega~) D^-1 is applied in balanced coordinates, followed by a y-weighted QR.
The y-block determinant (zero counting and the Dirichlet condition) is unchanged by the row scaling of the flux rows.
Written for this study. (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.linalg import expm, matrix_balance
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
import l1core as C, shooting as S
OUT = os.path.join(TOP, "results", "shooting_scaled.json")

class ScaledShooter(S.Shooter):
    def propagate(self, s2):
        (F1, G1), (F2, G2) = self.parts; A1 = F1 + s2 * G1; A2 = F2 + s2 * G2; h = self.h[:, None, None]
        Om = 0.5 * h * (A1 + A2) + (math.sqrt(3.0) / 12.0) * h * h * (A2 @ A1 - A1 @ A2)
        Y = self.Y0.copy(); Y = Y / np.linalg.norm(Y, axis=0)
        sgn = np.sign(np.linalg.det(Y[:2, :])); zeros = 0; maxbal = 0.0
        for k in range(Om.shape[0]):
            B, d = matrix_balance(Om[k], permute=False, separate=True); dv = d[0]
            maxbal = max(maxbal, float(np.linalg.norm(B)))
            Yb = Y / dv[:, None]                              # balanced coordinates
            Yb = expm(B) @ Yb
            Y = Yb * dv[:, None]
            # QR with y-dominant weights (flux rows scaled to the y rows by the balancing factors of the current step)
            w = np.r_[1.0, 1.0, 1.0 / dv[2] * dv[0], 1.0 / dv[3] * dv[1]][:, None]
            Q, R = np.linalg.qr(w * Y); Y = (Q * np.sign(np.diag(R))[None, :]) / w
            s = np.sign(np.linalg.det(Y[:2, :]))
            if s != sgn and s != 0: zeros += 1; sgn = s
        self.maxbal = maxbal
        return zeros, float(np.linalg.det(Y[:2, :]) / np.prod(np.linalg.norm(Y[:2, :], axis=0)))

def solve(p, guess, nsteps, rout_fac=1e5):
    sh = ScaledShooter(p[0], p[1], C.cpl_from(*p[2:5]), nsteps=nsteps, rout_fac=rout_fac)
    n0 = sh.propagate(0.0)[0]; lo, hi = 1.5 * guess, 0.5 * guess; it = 0
    while sh.propagate(lo)[0] > 0 and it < 30: lo *= 1.5; it += 1
    while sh.propagate(hi)[0] == 0 and it < 60: hi *= 0.5; it += 1
    root = brentq(lambda z: sh.propagate(z)[1], lo, hi, xtol=1e-14, rtol=1e-10, maxiter=100)
    return dict(nsteps=nsteps, count_at_0=n0, omega2=root, bracket=[lo, hi], max_balanced_norm=sh.maxbal)

if __name__ == "__main__":
    if "--check" in sys.argv:
        D = json.load(open(OUT)); o = D["SLy_c1=1e-2_rout1e4"]["runs"]["20000"]; root = o["omega2"]
        sh = ScaledShooter("SLy", 1.4, C.cpl_from(1e-2, 2e-7, 2e-7), nsteps=20000, rout_fac=1e4)
        a = sh.propagate(1.001 * root)[0]; b = sh.propagate(0.999 * root)[0]
        ok = (a, b) == (0, 1); print("counts at 1.001*root (more negative, below) and 0.999*root (above)", a, b); print("shooting_scaled check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    D = json.load(open(OUT)) if os.path.exists(OUT) else {}
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    pts = {"validate_H4_c1=1e-3": (("H4", 1.4, 1e-3, 2e-7, 2e-7), -1.45e-4, 1e5), "SLy_c1=1e-2": (("SLy", 1.4, 1e-2, 2e-7, 2e-7), -6.7e-3, 1e5),
           "SLy_c1=1e-2_rout1e4": (("SLy", 1.4, 1e-2, 2e-7, 2e-7), -7.8e-3, 1e4), "SLy_c1=1e-2_rout1e3": (("SLy", 1.4, 1e-2, 2e-7, 2e-7), -7.8e-3, 1e3)}
    for name, (p, g, rf) in pts.items():
        if which not in ("all", name): continue
        D.setdefault(name, {"point": list(p), "runs": {}, "rout_fac": rf})
        for ns in (int(a) for a in (sys.argv[2].split(",") if len(sys.argv) > 2 else ["20000", "40000", "80000"])):
            if str(ns) in D[name]["runs"]: continue
            t0 = time.time()
            if name == "SLy_c1=1e-2" and ns != 20000: continue      # r_out = 1e5 R: overflow, documented once
            try: o = solve(p, g, ns, rout_fac=rf)
            except Exception as e: o = dict(nsteps=ns, error=repr(e))
            o["runtime_s"] = round(time.time() - t0, 1); D[name]["runs"][str(ns)] = o
            json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT); print(name, o, flush=True)
