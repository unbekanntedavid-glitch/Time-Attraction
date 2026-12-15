#!/usr/bin/env python3
"""growth.py - review point 4: growth rate of the static l = 1 negative mode(s), frozen-matter / fixed-metric test-field estimate.
Time-dependent l = 1 aether perturbation W(t, r, th) = f(t,r) cos th e_r - g(t,r) sin th e_th on the static star.  The aether action
(-ell/16 pi) contains the time derivatives only through T1 (g^tt g_ii (d_t u^i)^2) and T4 (acceleration a^i = u^t d_t u^i):
-ell/16 pi > + c14/(16 pi) sqrt(-g) e^-nu |dW/dt|^2 (c2, c3: no quadratic time-derivative terms at linear order; T-invariance excludes
gyroscopic terms).  After the angle integral T = (c14/12) int vol e^-nu (f_t^2 + 2 g_t^2) dr.  With E2 = (1/2) y.H.y (stab.assemble),
the modes are e^{-i omega t} with omega^2 = eig(H, M); negative omega^2 gives the growth rate Gamma = sqrt(-omega^2).
Not included (open): matter and metric perturbations (the full time-dependent constrained Einstein-aether-TAL system).
Usage: python3 growth.py [--check]  -> growth.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys
import numpy as np, scipy.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, "gaps_2026-12-14"))
import sigma_prime as SPm, sp_core as S, stab
C_KM = 299792.458

def mass_matrix(st, t, c14):
    n = 2 * t.size; Mm = np.zeros((n, n))
    for s in (0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3)):
        tm = t[:-1] + s * np.diff(t); dt = np.diff(t); r = np.exp(tm); fl = st.fields(r); nu, lam = fl[0], fl[2]
        w = (c14 / 12) * np.exp((nu + lam) / 2) * r * r * np.exp(-nu) * 0.5 * dt * r * 2      # x2: T = 1/2 ydot M ydot
        N = (1 - s, s)
        for a in range(2):
            for b in range(2):
                for comp, fac in ((0, 1.0), (1, 2.0)):
                    i = 2 * (np.arange(t.size - 1) + a) + comp; j = 2 * (np.arange(t.size - 1) + b) + comp
                    np.add.at(Mm, (i, j), fac * w * N[a] * N[b])
    return Mm

def growth(eos, M, cpl, kT, N=800):
    st = S.StarEOS(SPm.make_eos(eos), M, SPm.ALPHA_Y, name=eos); L = SPm.sym()["L"]
    H, t = stab.assemble(st, L, cpl, kT, N, 1e5); H = H * S.SCALE; c14 = cpl["c1"] + cpl["c4"]
    Mm = mass_matrix(st, t, c14); k = H.shape[0] - 2
    Hf, Mf = H[:k, :k], Mm[:k, :k]; d = np.sqrt(np.abs(np.diag(Hf)))
    ev = sla.eigh(Hf / d[:, None] / d[None, :], Mf / d[:, None] / d[None, :], eigvals_only=True)
    neg = ev[ev < 0]
    return dict(eos=eos, M=M, kT=kT, N=N, n_negative=int(neg.size), omega2_min_per_km2=float(ev.min()),
                growth_rate_per_s=float(math.sqrt(-ev.min()) * C_KM) if ev.min() < 0 else 0.0,
                e_folding_time_ms=float(1e3 / (math.sqrt(-ev.min()) * C_KM)) if ev.min() < 0 else None, R_km=st.R)

if __name__ == "__main__":
    cp = lambda c14, c2, c1: dict(c1=c1, c2=c2, c3=-c1, c4=c14 - c1)
    rows = [growth("SLy", 2.0, cp(1e-7, 1e-7 / 3, 5e-6), 1.0, N) for N in (800, 1200)]
    rows.append(growth("SLy", 2.0, cp(1e-7, 1e-7 / 3, 5e-6), 0.0, 800))
    if "--check" in sys.argv:
        ref = json.load(open(os.path.join(HERE, "growth.json")))["rows"][0]
        ok = rows[0]["n_negative"] == ref["n_negative"] and abs(rows[0]["growth_rate_per_s"] / ref["growth_rate_per_s"] - 1) < 1e-6
        print("growth check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(dict(rows=rows), open(os.path.join(HERE, "growth.json"), "w"), indent=1, default=float)
    for r in rows: print(r)
