#!/usr/bin/env python3
"""scalar_boost.py - review point 1: scalar boost response of the TAL field at O(p^2).
For an aether tilted with velocity p W1 (W1 = f cos(th) e_r - g sin(th) e_th, orthonormal), the TAL source J = eps + (eps+P)|W|^2 changes
by p^2 J2, J2 = (eps+P)(f^2 cos^2 th + g^2 sin^2 th) = S0 + S2 P2(cos th), S0 = (eps+P)(f^2+2g^2)/3, S2 = (2/3)(eps+P)(f^2-g^2).
The scalar answers with phi = phi0 + p^2 phi2, box phi2 = -alphaY J2 (same action, same normalisation as phi0, checked against the stored
phi0 of the background). By the 2n+1 rule (W3 not needed; W2 = 0) the on-shell energy gains
   dQ4 = -(1/2) int sqrt(-g) phi2 J2 d^3x = -(1/2) int vol 4 pi [S0 phi2_0 + S2 phi2_2 / 5] dr,   d sigma' = 8 dQ4 / M  (< 0).
Weak field (W = 1, phi2 = phi0): dQ4 = Q2_T/2, so sigma'_T = -sigma_T - 2 sigma_T = -3 sigma_T (replaces the v2 identity W12).
Radial operator: (e^{(nu-lam)/2} r^2 phi_l')' - l(l+1) e^{(nu+lam)/2} phi_l = -alphaY e^{(nu+lam)/2} r^2 S_l; linear FEM in ln r, regular centre,
Dirichlet at r_out = 1e5 R (l = 0 tail error ~ R/r_out, removed by r_out Richardson 1e5/1e6).
Metric response at O(p^2) is of order x * c or x^2 and is not included (stated in the docs).
Usage: python3 scalar_boost.py [--stars ...] [--check]    -> scalar_boost.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spl
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, "gaps_2026-12-14"))
import sigma_prime as SPm, sp_core as S, stab, gaps_scan
SC = S.SCALE; PI = math.pi
BENCH = {"old": dict(SPm.BENCH), "new": dict(c1=5e-6, c2=4e-6, c3=-5e-6, c4=-4.9995e-6)}

def W1(st, L, cpl, kT, N=1600, rout_fac=1e5):
    H, t = stab.assemble(st, L, cpl, kT, N, rout_fac); nd = H.shape[0]
    yf = np.linalg.solve(H[:nd - 2, :nd - 2], -H[:nd - 2, nd - 2:] @ np.ones(2)); y = np.r_[yf, 1.0, 1.0]
    return t, y[0::2], y[1::2]

def solve_l(st, l, src, t):
    """src(r) -> S_l(r); returns phi_l at nodes t (Dirichlet 0 at last node)."""
    n = t.size; g = np.array([0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3)])
    rows, cols, vals = [], [], []; b = np.zeros(n)
    for s in g:
        tm = t[:-1] + s * np.diff(t); dt = np.diff(t); r = np.exp(tm)
        nu, nu1, lam = st.fields(r)[:3]
        a = np.exp((nu - lam) / 2) * r * r; c = l * (l + 1) * np.exp((nu + lam) / 2); vol = np.exp((nu + lam) / 2) * r * r
        N0 = 1 - s; N1 = s; d0 = -1 / (r * dt); d1 = 1 / (r * dt); w = 0.5 * dt * r
        for (i, Ni, di) in ((0, N0, d0), (1, N1, d1)):
            for (j, Nj, dj) in ((0, N0, d0), (1, N1, d1)):
                rows.append(np.arange(n - 1) + i); cols.append(np.arange(n - 1) + j); vals.append(w * (a * di * dj + c * Ni * Nj))
            np.add.at(b, np.arange(n - 1) + i, w * SPm.ALPHA_Y * vol * src(r, tm) * Ni)
    K = sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    phi = np.zeros(n); phi[:-1] = spl.spsolve(K[:-1, :-1].tocsc(), b[:-1]); return phi

def grid(st, N, rout_fac):
    t0, tR, t1 = math.log(st.r_start), math.log(st.R), math.log(rout_fac * st.R); nin = int(N * 0.6)
    return np.unique(np.r_[np.linspace(t0, tR, nin), np.linspace(tR, t1, N - nin + 1)])

def dQ4(st, tw, f, g, N=1600, rout_fac=1e5):
    """scalar response energy for the aether profile (tw, f, g) (nodes); returns dQ4, Q2_T (TAL p^2 energy) and the l=0 phi0 check."""
    fi = lambda tm: np.interp(tm, tw, f); gi = lambda tm: np.interp(tm, tw, g)
    def epsP(r):
        fl = st.fields(r); return fl[4] + fl[5]
    S0 = lambda r, tm: epsP(r) * (fi(tm) ** 2 + 2 * gi(tm) ** 2) / 3
    S2 = lambda r, tm: (2.0 / 3) * epsP(r) * (fi(tm) ** 2 - gi(tm) ** 2)
    t = grid(st, N, rout_fac); p0 = solve_l(st, 0, S0, t); p2 = solve_l(st, 2, S2, t)
    pe = solve_l(st, 0, lambda r, tm: st.fields(r)[4], t)                      # phi0 from J0 = eps (check of normalisation)
    out = dict(dQ4=0.0, Q2T=0.0)
    for s, wq in ((0.5 - math.sqrt(15) / 10, 5 / 18), (0.5, 8 / 18), (0.5 + math.sqrt(15) / 10, 5 / 18)):
        tm = t[:-1] + s * np.diff(t); dt = np.diff(t); r = np.exp(tm); fl = st.fields(r); vol = np.exp((fl[0] + fl[2]) / 2) * r * r
        P0 = (1 - s) * p0[:-1] + s * p0[1:]; P2 = (1 - s) * p2[:-1] + s * p2[1:]
        out["dQ4"] += float(np.sum(wq * dt * r * (-0.5) * vol * 4 * PI * (S0(r, tm) * P0 + S2(r, tm) * P2 / 5)))
        out["Q2T"] += float(np.sum(wq * dt * r * (-1.0) * vol * 4 * PI * S0(r, tm) * fl[6]))
    rc = np.exp(t[: int(N * 0.3)]); out["phi0_check"] = float(np.max(np.abs(np.interp(np.log(rc), t, pe) / st.fields(rc)[6] - 1)))
    return out

def run(st, L, bench, N=1600):
    cpl = BENCH[bench]; res = {}
    for kT in (1.0, 0.0):
        tw, f, g = W1(st, L, cpl, kT, N)
        a = dQ4(st, tw, f, g, N, 1e5); b = dQ4(st, tw, f, g, int(N * 6 // 5), 1e6)
        d = {k: b[k] + (b[k] - a[k]) / 9.0 for k in ("dQ4", "Q2T")}; d["phi0_check"] = a["phi0_check"]
        res["kT%d" % int(kT)] = d
    u = dQ4(st, np.array([math.log(st.r_start), math.log(1e7 * st.R)]), np.ones(2), np.ones(2), N, 1e5)   # uniform W = 1
    M = st.M
    out = dict(dsigma_prime=8 * res["kT1"]["dQ4"] / M, dQ4=res["kT1"]["dQ4"], Q2T=res["kT1"]["Q2T"], phi0_check=res["kT1"]["phi0_check"],
               uniform_ratio_dQ4_over_Q2T=u["dQ4"] / u["Q2T"], profile_ratio_dQ4_over_Q2T=res["kT1"]["dQ4"] / res["kT1"]["Q2T"],
               dsigma_prime_aetherprofile=8 * res["kT0"]["dQ4"] / M)
    return out

def load_v2(bench):
    if bench == "new":
        return {(q["eos"], q["M"]): q for q in json.load(open(os.path.join(TOP, "gaps_2026-12-14", "bench_results.json")))["rows"]}
    R = json.load(open(os.path.join(TOP, "sigma_prime_results.json")))
    return R

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--stars", default=""); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    L = SPm.sym()["L"]
    if a.check:
        st = S.StarEOS(SPm.make_eos("SLy"), 1.4, SPm.ALPHA_Y, name="SLy"); r = run(st, L, "new", 800)
        ref = [q for q in json.load(open(os.path.join(HERE, "scalar_boost.json")))["rows"] if q["eos"] == "SLy" and q["M"] == 1.4 and q["bench"] == "new"][0]
        ok = abs(r["dsigma_prime"] / ref["dsigma_prime"] - 1) < 2e-3 and r["phi0_check"] < 1e-3 and r["dsigma_prime"] < 0
        print("scalar_boost check", "PASS" if ok else "FAIL", r["dsigma_prime"], ref["dsigma_prime"]); sys.exit(0 if ok else 1)
    stars = [tuple(s.split(":")) for s in a.stars.split(",")] if a.stars else [(e, m) for e in SPm.EOS for m in (1.2, 1.4, 1.6, 2.0)]
    rows = []
    for e, m in stars:
        m = float(m); st = S.StarEOS(SPm.make_eos(e), m, SPm.ALPHA_Y, name=e)
        for bench in ("old", "new"):
            t0 = time.time(); r = run(st, L, bench); r.update(eos=e, M=m, C=st.C, bench=bench, sigma_T_weak=None); rows.append(r)
            json.dump(dict(rows=rows), open(os.path.join(HERE, "scalar_boost.json"), "w"), indent=1, default=float)
            SPm.log(e, m, bench, "dsig' %.4e  dQ4/Q2T %.4f (uniform %.4f)  phi0chk %.1e  %.0fs" % (r["dsigma_prime"], r["profile_ratio_dQ4_over_Q2T"], r["uniform_ratio_dQ4_over_Q2T"], r["phi0_check"], time.time() - t0))
