#!/usr/bin/env python3
"""item1_rotation_order4.py - item 1 of the 2026-12-15 open-items study: the computable parts of the next order in Omega.
Computes, for the 6 EOS x 4 masses of the validation set and the two pulsars B1937+21 (641.93 Hz) and J1744-1134 (245.43 Hz):
  * the expansion parameters chi = I Omega / M^2 and (Omega/Omega_K)^2 with Omega_K = sqrt(M/R^3);
  * the Hartle (1967) l = 0 second-order quantities m0, p0* (fixed central pressure) and the mass shift
    delta M = m0(R) + J^2/R^3 per Omega^2, with the exterior identity m0(r) = delta M - J^2/r^3 as a numerical check;
  * the mass-renormalisation part of the O(Omega^4) correction to alpha2-hat at fixed observed mass:
    Delta_M = -Omega^2 delta M * d ln|alpha2-hat| / dM, using the O(Omega^2) totals of the validation (comparison_48.csv).
The remaining O(Omega^4) parts (aether and scalar response on the fourth-order Hartle-Thorne background, the Omega^3 frame
dragging that changes J, the l = 4 sector) are NOT computed here; see the report.
Units: G = c = 1, lengths in km; Omega_geo = 2 pi f / c.
Usage: python3 item1_rotation_order4.py  -> results/item1_rotation_order4.json ;  --check : SLy 1.4 against the stored values.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, math, csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); RES = os.path.join(HERE, "..", "results"); INP = os.path.join(HERE, "..", "inputs", "validation")
import ind_background as BG
PI = math.pi; C_KMS = 299792.458; MSUN_KM = 1.4766250614046494
PULSARS = {"B1937+21": 641.928, "J1744-1134": 245.426}
def hartle_l0(st):
    """returns delta M (per Omega^2, km) and the exterior-identity residual."""
    def wb(r):   # varpi-bar = 1 - omega/Omega and derivative
        om, om1 = st.omega(r); return 1 - om, -om1
    def rhs(r, y):
        m0, p0 = y; nu, nu1, lam, lam1, e, p, dedp = st.bg(r)
        m = r * (1 - math.exp(-lam)) / 2; j = math.exp(-(nu + lam) / 2); dj = -0.5 * (nu1 + lam1) * j
        w, w1 = wb(r)
        dm0 = 4 * PI * r * r * dedp * (e + p) * p0 + j * j * r ** 4 * w1 * w1 / 12 - r ** 3 * 2 * j * dj * w * w / 3
        f = r ** 3 * j * j * w * w / (r - 2 * m)
        df = (3 * r * r * j * j * w * w + r ** 3 * 2 * j * dj * w * w + r ** 3 * j * j * 2 * w * w1) / (r - 2 * m) - f * (1 - 8 * PI * r * r * e) / (r - 2 * m)
        dp0 = -m0 * (1 + 8 * PI * r * r * p) / (r - 2 * m) ** 2 - 4 * PI * (e + p) * r * r / (r - 2 * m) * p0 + r ** 4 * j * j * w1 * w1 / (12 * (r - 2 * m)) + df / 3
        return [dm0, dp0]
    r0 = st.r0 * 10
    s = solve_ivp(rhs, [r0, st.R], [0.0, 0.0], method="LSODA", rtol=1e-10, atol=1e-20)
    J = st.J; dM = s.y[0, -1] + J * J / st.R ** 3
    se = solve_ivp(rhs, [st.R, 50 * st.R], [s.y[0, -1], s.y[1, -1]], method="LSODA", rtol=1e-11, atol=1e-22)
    resid = (se.y[0, -1] + J * J / (50 * st.R) ** 3) / dM - 1
    return dM, resid
def totals():
    rows = list(csv.DictReader(open(os.path.join(INP, "comparison_48.csv")))); out = {}
    for r in rows: out.setdefault((r["eos"], r["bench"]), []).append((float(r["M"]), float(r["total_coord"])))
    return {k: sorted(v) for k, v in out.items()}
def run(cases=None):
    T = totals(); res = []
    for (eos, bench), lst in sorted(T.items()):
        if bench != "new": continue
        Ms = np.array([m for m, _ in lst]); A = {b: np.array([a for _, a in T[(eos, b)]]) for b in ("new", "old")}
        for M in Ms:
            if cases and (eos, M) not in cases: continue
            st = BG.Star(eos, M); dM, resid = hartle_l0(st)
            e = dict(eos=eos, M=M, C=st.C, R_km=st.R, I_km3=st.I, dM_per_Om2=dM, exterior_identity_resid=resid, pulsars={})
            for b in ("new", "old"):
                sp = CubicSpline(Ms, A[b]); e["dlnA_dMsun_" + b] = float(sp(M, 1) / sp(M))
            for nm, f in PULSARS.items():
                Om = 2 * PI * f / C_KMS; OmK = math.sqrt(st.M / st.R ** 3)
                q = dict(Omega_per_km=Om, chi=st.I * Om / st.M ** 2, OmOK2=(Om / OmK) ** 2, dM_over_M=dM * Om * Om / st.M)
                for b in ("new", "old"): q["Delta_M_" + b] = -dM * Om * Om / MSUN_KM * e["dlnA_dMsun_" + b]
                e["pulsars"][nm] = q
            res.append(e); print(eos, M, "C %.4f chi(B1937) %.4f (Om/OmK)^2 %.4f dM/M %.3e Delta_M new %.2e old %.2e | ext.id %.1e" % (st.C, e["pulsars"]["B1937+21"]["chi"], e["pulsars"]["B1937+21"]["OmOK2"], e["pulsars"]["B1937+21"]["dM_over_M"], e["pulsars"]["B1937+21"]["Delta_M_new"], e["pulsars"]["B1937+21"]["Delta_M_old"], resid), flush=True)
    return res
if __name__ == "__main__":
    fn = os.path.join(RES, "item1_rotation_order4.json")
    if "--check" in sys.argv:
        ref = {(q["eos"], q["M"]): q for q in json.load(open(fn))["rows"]}; q = run({("SLy", 1.4)})[0]
        ok = abs(q["dM_per_Om2"] / ref[("SLy", 1.4)]["dM_per_Om2"] - 1) < 1e-6 and abs(q["exterior_identity_resid"]) < 1e-6
        print("item1 check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(dict(rows=run(), pulsars_Hz=PULSARS), open(fn, "w"), indent=1)
