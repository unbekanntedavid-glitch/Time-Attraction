#!/usr/bin/env python3
"""bench_pf.py - aether-only sensitivities at the proposed benchmark (c1 = 5e-6, c2 = 4e-6, c3 = -5e-6, c14 = 5e-10), where
c14/c1 = 1e-4 makes the direct FEM ill-conditioned (raw cond(H) ~ 1e17, Jacobi-scaled ~ 7e7; see logs/stab_conv.json).
Method A (sigma, c14 -> 0 limit): the c1 and c2 parts of q2 are exact squares, c1*(2 f e^{3l/4} - e^{l/4}(2 r g' - g(r nu' - 2)))^2 e^{-3l/2}/(3r^2)
and c2*e^{-l}(f(r nu'+4) + 2 r f' - 4 g e^{l/2})^2/(6 r^2); at c14 -> 0 the minimiser obeys both constraints (two regular first-order ODEs,
unique up to scale, f, g -> 1 at infinity) and E2 = c14 * int l2_acc dr + O(c14^2/c1): no cancellation.
Method B (sigma and sigma'): direct FEM (stab.fem_rich, N = 3200) at c14/c1 = 0.1, 0.03, 0.01 where it is well conditioned, sensitivities
divided by c14 and extrapolated quadratically to c14/c1 = 1e-4. sigma' needs B because the O(c14/c1) correction of the flow enters q4 through
the c1 quartic terms at the same order (q4[flow] alone is 1.48x too large; logs/pf_vs_fem.json).
Coupled (kT = 1) values: fem_rich at N = 3200 compared with the stored N = 1600 values.
Usage: python3 bench_pf.py [--stars SLy:1.4,...] [--check]    -> bench_pf.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
import numpy as np
from scipy.integrate import solve_ivp, simpson
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, "gaps_2026-12-14"))
import sigma_prime as SPm, sp_core as S, stab
SC = S.SCALE
BN = dict(c1=5e-6, c2=4e-6, c14=5e-10)
RATIOS = (0.1, 0.03, 0.01)

def flow(st):
    def rhs(t, y):
        r = math.exp(t); fl = st.fields(np.array([r])); nu1, lam = fl[1][0], fl[2][0]; f, g = y; el = math.exp(lam / 2)
        return [(4 * g * el - f * (nu1 * r + 4)) / 2, f * el + g * (nu1 * r / 2 - 1)]
    so = solve_ivp(rhs, [math.log(st.r_start), math.log(1e6 * st.R)], [1.0, 1.0], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    ra, rb = 1e5 * st.R, 1e6 * st.R; fa, fb = so.sol(math.log(ra))[0], so.sol(math.log(rb))[0]
    finf = fb + (fb - fa) * (1 / rb) / (1 / ra - 1 / rb)
    return so, rhs, finf

def sigma_pf(st, L, c14=BN["c14"], c1=BN["c1"], c2=BN["c2"]):
    so, rhs, finf = flow(st)
    c = [c1 / SC, c2 / SC, -c1 / SC, (c14 - c1) / SC, 0.0]; tot = 0.0; tot4 = 0.0
    edges = [math.log(st.r_start), math.log(st.R), math.log(1e6 * st.R)]
    for a, b, n in ((edges[0], edges[1], 40001), (edges[1], edges[2], 40001)):
        t = np.linspace(a, b, n); r = np.exp(t); y = so.sol(t) / finf
        d = np.array([rhs(ti, yi) for ti, yi in zip(t, y.T)]).T / r
        bg = [r] + list(st.fields(r))
        tot += simpson(L["l2"](*bg, *c, y[0], y[1], d[0], d[1]) * r, x=t); tot4 += simpson(L["l4"](*bg, *c, y[0], y[1], d[0], d[1]) * r, x=t)
    Q2 = tot * SC; Q4 = tot4 * SC
    return dict(sigma=-2 * Q2 / st.M, sigma_prime_flow_only=2 * Q2 / st.M + 8 * Q4 / st.M, finf=float(finf))

def extrap(xs, ys, x0):
    return float(np.polyval(np.polyfit(xs, ys, len(xs) - 1), x0))

def a2hat(sig, sigp, m, c14, c2, c1):
    import gaps_scan
    return gaps_scan.a2hat(sig, sigp, m, c14, c2, c1)

def run_star(e, m, L, N=3200):
    st = S.StarEOS(SPm.make_eos(e), m, SPm.ALPHA_Y, name=e); st.E = SPm.make_eos(e)
    out = dict(eos=e, M=m, C=st.C); out.update({k + "_pf": v for k, v in sigma_pf(st, L).items()})
    s_over, sp_over = [], []
    for q in RATIOS:
        c14 = q * BN["c1"]; c = dict(c1=BN["c1"], c2=BN["c2"], c3=-BN["c1"], c4=c14 - BN["c1"])
        r = stab.fem_rich(st, L, c, 0.0, N); s_over.append(r["sigma"] / c14); sp_over.append(r["sigma_prime"] / c14)
    x0 = BN["c14"] / BN["c1"]
    out["sigma_ae_fem_extrap"] = extrap(RATIOS, s_over, x0) * BN["c14"]; out["sigma_prime_ae"] = extrap(RATIOS, sp_over, x0) * BN["c14"]
    out["sigma_prime_ae_lin2"] = extrap(RATIOS[1:], sp_over[1:], x0) * BN["c14"]   # extrapolation-order spread
    out["sigma_ae"] = out["sigma_pf"]
    out["sigma_ae_A_vs_B"] = out["sigma_ae_fem_extrap"] / out["sigma_pf"] - 1
    out["sigma_prime_extrap_spread"] = out["sigma_prime_ae_lin2"] / out["sigma_prime_ae"] - 1
    c = dict(c1=BN["c1"], c2=BN["c2"], c3=-BN["c1"], c4=BN["c14"] - BN["c1"])
    rc = stab.fem_rich(st, L, c, 1.0, N); out["sigma_cpl_N3200"] = rc["sigma"]; out["sigma_prime_cpl_N3200"] = rc["sigma_prime"]
    out["a2hat_ae"] = a2hat(out["sigma_ae"], out["sigma_prime_ae"], m, BN["c14"], BN["c2"], BN["c1"])
    return out

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--stars", default=""); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    L = SPm.sym()["L"]
    if a.check:
        st = S.StarEOS(SPm.make_eos("SLy"), 1.4, SPm.ALPHA_Y, name="SLy")
        r = sigma_pf(st, L); ref = json.load(open(os.path.join(HERE, "bench_pf.json")))["rows"]
        ref = [q for q in ref if q["eos"] == "SLy" and q["M"] == 1.4][0]
        ok = abs(r["sigma"] / ref["sigma_pf"] - 1) < 1e-6
        # sigma is linear in c14 on the constrained flow up to the residual of the c1, c2 terms on the numerically integrated flow
        # (measured 1.8e-5 for SLy 1.4; the same order as the O(c14/c1) = 1e-4 accuracy of the limit itself)
        r2 = sigma_pf(st, L, c14=2 * BN["c14"]); ok &= abs(r2["sigma"] / r["sigma"] - 2) < 1e-4
        print("bench_pf check", "PASS" if ok else "FAIL", r["sigma"], ref["sigma_pf"]); sys.exit(0 if ok else 1)
    stars = [tuple(s.split(":")) for s in a.stars.split(",")] if a.stars else [(e, m) for e in SPm.EOS for m in (1.2, 1.4, 1.6, 2.0)]
    BR = {(q["eos"], q["M"]): q for q in json.load(open(os.path.join(TOP, "gaps_2026-12-14", "bench_results.json")))["rows"]}
    rows = []
    for e, m in stars:
        m = float(m); t0 = time.time(); r = run_star(e, m, L); old = BR.get((e, m), {})
        for k in ("sigma_ae", "sigma_prime_ae", "sigma_cpl", "sigma_prime_cpl", "a2hat_ae", "a2hat_cpl"):
            if k in old: r["v2_" + k] = old[k]
        rows.append(r); json.dump(dict(bench=BN, ratios=RATIOS, rows=rows), open(os.path.join(HERE, "bench_pf.json"), "w"), indent=1, default=float)
        SPm.log(e, m, "sig %.5e (B/A-1 %.1e) sig' %.5e (spread %.1e) v2 %.4e %.4e  cpl %.4e vs %.4e  %.0fs" % (r["sigma_ae"], r["sigma_ae_A_vs_B"], r["sigma_prime_ae"], r["sigma_prime_extrap_spread"], old.get("sigma_ae", 0), old.get("sigma_prime_ae", 0), r["sigma_cpl_N3200"], old.get("sigma_cpl", 0), time.time() - t0))
