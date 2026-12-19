#!/usr/bin/env python3
"""crosscheck_dual_solver.py — Independent dual-solver cross-check for:
  1. Nonlinear TAL-Einstein-aether spontaneous scalarization (Radau @ r_ext=220 km vs DOP853 @ 160 km)
  2. Exact O(V) boosted-star Einstein-aether vector sensitivity sigma_A (Radau @ r_ext=220 km vs DOP853 @ 160 km)
  3. Zero-mode eigenvalue vs direct nonlinear shooting bifurcation check
  4. Weak-field C -> 0 PPN limit verification on n=1.0 and n=1.5 polytropes
  5. r_ext invariance (120, 160, 220, 280 km) and tolerance convergence (rtol=1e-9..1e-12)

Outputs:
  results/dual_solver_crosscheck.json

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys
import time
import numpy as np

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

import eos_nuclear as EN
import solve_scalarization_and_boosted_aether as S


class PolytropeEOS:
    """Exact polytropic EOS P = K * rho^(1 + 1/n) with enthalpy h = ln(1 + (n+1) P / rho)."""
    def __init__(self, n=1.0, K=100.0):
        self.n = float(n)
        self.K = float(K)

    def eval_h(self, h):
        if h <= 0.0:
            return 0.0, 0.0, 0.0
        x = (math.exp(h) - 1.0) / (self.n + 1.0)
        rho = (x / self.K) ** self.n
        P = rho * x
        eps = rho + self.n * P
        return eps, P, rho


def main():
    t0 = time.time()
    with open(os.path.join(RES_DIR, "scalarization_scan.json"), "r", encoding="utf-8") as fh:
        sc = json.load(fh)
    with open(os.path.join(RES_DIR, "boosted_aether_sensitivities.json"), "r", encoding="utf-8") as fh:
        ba = json.load(fh)

    eos_map = {nm: EN.make_nuclear_eos(nm) for nm in S.EOS_LIST}

    # 1. Independent Radau @ r_ext=220 km cross-check for beta_crit(c14) at hc_crit
    beta_crit_checks = []
    max_bc_rel = 0.0
    for nm in S.EOS_LIST:
        eos = eos_map[nm]
        for idx, c14_v in [(0, 0.0), (4, 0.05)]:
            ref = sc["beta_crit_vs_c14"][nm][idx]
            b_rad, M_rad, R_rad = S.find_beta_zero_for_hc(
                eos, ref["hc_crit"], c14=c14_v, r_ext=220.0, method="Radau", beta_guess=ref["beta_crit"]
            )
            rel = abs(b_rad - ref["beta_crit"]) / abs(ref["beta_crit"])
            max_bc_rel = max(max_bc_rel, rel)
            beta_crit_checks.append({
                "eos": nm, "c14": c14_v, "hc_crit": ref["hc_crit"],
                "dop853_160": ref["beta_crit"],
                "radau_220": float(b_rad),
                "rel_diff": float(rel),
            })
    print(f"[1/6] beta_crit Radau@220 vs DOP853@160 max rel diff = {max_bc_rel:.3e} ({time.time()-t0:.1f}s)", flush=True)

    # 2. Independent Radau @ r_ext=220 km cross-check for nonlinear scalarized stars
    nl_scalar_checks = []
    max_alphaA_rel = 0.0
    max_M_rel = 0.0
    for nm in S.EOS_LIST:
        eos = eos_map[nm]
        hc_test = 0.30
        for label, a0, b0, c14_v in [
            ("spontaneous_a0_0_b-5.0_c0", 0.0, -5.0, 0.0),
            ("spontaneous_a0_0_b-5.0_c0.05", 0.0, -5.0, 0.05),
            ("tal_aTAL_b-4.5_c0", S.ALPHA0_TAL, -4.5, 0.0),
        ]:
            d_st = S.solve_nonlinear_scalarized_star(eos, hc_test, a0, b0, c14_v, r_ext=160.0, method="DOP853")
            r_st = S.solve_nonlinear_scalarized_star(eos, hc_test, a0, b0, c14_v, r_ext=220.0, method="Radau", phi_c_guess=d_st["phi_c"])
            rel_M = abs(r_st["M_Msun"] - d_st["M_Msun"]) / max(abs(d_st["M_Msun"]), 1e-15)
            rel_al = abs(r_st["alpha_A"] - d_st["alpha_A"]) / max(abs(d_st["alpha_A"]), 1e-15)
            rel_Qs = abs(r_st["Qs_km"] - d_st["Qs_km"]) / max(abs(d_st["Qs_km"]), 1e-15)
            max_M_rel = max(max_M_rel, rel_M)
            max_alphaA_rel = max(max_alphaA_rel, rel_al)
            nl_scalar_checks.append({
                "eos": nm, "case": label, "hc": hc_test,
                "M_dop853": d_st["M_Msun"], "M_radau220": r_st["M_Msun"], "rel_M": rel_M,
                "alphaA_dop853": d_st["alpha_A"], "alphaA_radau220": r_st["alpha_A"], "rel_alphaA": rel_al,
                "Qs_dop853": d_st["Qs_km"], "Qs_radau220": r_st["Qs_km"], "rel_Qs": rel_Qs,
            })
    print(f"[2/6] NL scalarized Radau@220 vs DOP853@160 max rel M={max_M_rel:.3e}, alpha_A={max_alphaA_rel:.3e} ({time.time()-t0:.1f}s)", flush=True)

    # 3. Independent Radau @ r_ext=220 km cross-check for exact O(V) boosted-star sigma_A
    boost_checks = []
    max_sigmaA_rel = 0.0
    for nm in S.EOS_LIST:
        eos = eos_map[nm]
        row14 = [r for r in ba["mass_profile"][nm] if abs(r["M_Msun"] - 1.40) < 1e-3][0]
        hc14 = row14["hc"]
        for c14_v in [1e-6, 0.05]:
            d_st = S.solve_boosted_aether_star(eos, hc14, c14_v, w1sq=1.0, r_ext=160.0, method="DOP853", rtol=1e-11, atol=1e-14)
            r_st = S.solve_boosted_aether_star(eos, hc14, c14_v, w1sq=1.0, r_ext=220.0, method="Radau", rtol=1e-10, atol=1e-13)
            rel_sh = abs(r_st["s_hat_A"] - d_st["s_hat_A"]) / abs(d_st["s_hat_A"])
            rel_sig = abs(r_st["sigma_A"] - d_st["sigma_A"]) / abs(d_st["sigma_A"])
            max_sigmaA_rel = max(max_sigmaA_rel, rel_sig)
            boost_checks.append({
                "eos": nm, "c14": c14_v, "hc": hc14,
                "s_hat_dop853_160": d_st["s_hat_A"],
                "s_hat_radau_220": r_st["s_hat_A"],
                "rel_s_hat": rel_sh,
                "sigmaA_dop853_160": d_st["sigma_A"],
                "sigmaA_radau_220": r_st["sigma_A"],
                "rel_sigmaA": rel_sig,
            })
    print(f"[3/6] Boosted sigma_A Radau@220 vs DOP853@160 max rel = {max_sigmaA_rel:.3e} ({time.time()-t0:.1f}s)", flush=True)

    # 4. Zero-mode vs nonlinear bifurcation check (SLy4, c14=0 & 0.05)
    bifurcation_checks = []
    eos_sly = eos_map["SLy4"]
    for idx, c14_v in [(0, 0.0), (4, 0.05)]:
        bc_row = sc["beta_crit_vs_c14"]["SLy4"][idx]
        hc_c = bc_row["hc_crit"]
        b_lin = bc_row["beta_crit"]
        pts = []
        for db in [0.005, 0.01, 0.02, 0.04]:
            st = S.solve_nonlinear_scalarized_star(eos_sly, hc_c, 0.0, b_lin - db, c14_v)
            pts.append({"delta_beta": db, "phi_c": st["phi_c"], "phi_c_sq": st["phi_c"] ** 2, "alpha_A": st["alpha_A"]})
        p1, p2 = pts[0]["phi_c_sq"], pts[1]["phi_c_sq"]
        db1, db2 = pts[0]["delta_beta"], pts[1]["delta_beta"]
        b_nl = (b_lin - db1) + (db2 - db1) * p1 / max(p2 - p1, 1e-30)
        bifurcation_checks.append({
            "eos": "SLy4", "c14": c14_v,
            "beta_crit_zero_mode": b_lin,
            "beta_crit_nl_extrap": b_nl,
            "abs_diff": abs(b_lin - b_nl),
            "points": pts,
        })
    print(f"[4/6] Zero-mode vs NL bifurcation diff = {[round(x['abs_diff'], 6) for x in bifurcation_checks]} ({time.time()-t0:.1f}s)", flush=True)

    # 5. Weak-field C -> 0 PPN limit verification on n=1.0 and n=1.5 polytropes
    ppn_checks = []
    for n_poly, K_poly, h_list in [
        (1.0, 100.0, [0.008, 0.015, 0.03, 0.06, 0.12, 0.22]),
        (1.5, 6.0, [0.008, 0.015, 0.03, 0.06, 0.12, 0.22]),
    ]:
        peos = PolytropeEOS(n=n_poly, K=K_poly)
        rows = []
        for hc_p in h_list:
            b_st = S.solve_boosted_aether_star(peos, hc_p, 1e-6, w1sq=1.0, r_ext=260.0, method="DOP853", rtol=1e-11, atol=1e-14)
            C_val = b_st["C"]
            ebind = b_st["binding_frac"]
            omega_wf_over_M = (3.0 / (5.0 - n_poly)) * C_val
            rows.append({
                "hc": hc_p,
                "R_km": b_st["R_km"],
                "C": C_val,
                "binding_frac": ebind,
                "s_hat_A": b_st["s_hat_A"],
                "omega_wf_over_M": omega_wf_over_M,
                "s_hat_over_ebind": b_st["s_hat_A"] / max(ebind, 1e-15),
                "s_hat_over_omega_wf": b_st["s_hat_A"] / max(omega_wf_over_M, 1e-15),
                "target_virial_ratio_3_over_3_minus_n": 3.0 / (3.0 - n_poly),
            })
        ppn_checks.append({"polytrope_n": n_poly, "K": K_poly, "rows": rows})
    print(f"[5/6] PPN C -> 0 polytrope checks done ({time.time()-t0:.1f}s)", flush=True)

    # 6. r_ext invariance (120, 160, 220, 280 km) & tolerance convergence (1e-9..1e-12) on SLy4 1.4 Msun
    row14_sly = [r for r in ba["mass_profile"]["SLy4"] if abs(r["M_Msun"] - 1.40) < 1e-3][0]
    hc14_sly = row14_sly["hc"]
    rext_conv = []
    ref_rext = S.solve_boosted_aether_star(eos_sly, hc14_sly, 1e-6, w1sq=1.0, r_ext=280.0, method="DOP853", rtol=1e-12, atol=1e-15)
    for rext_v in [120.0, 160.0, 220.0, 280.0]:
        st_r = S.solve_boosted_aether_star(eos_sly, hc14_sly, 1e-6, w1sq=1.0, r_ext=rext_v, method="DOP853", rtol=1e-11, atol=1e-14)
        rext_conv.append({
            "r_ext_km": rext_v,
            "s_hat_A": st_r["s_hat_A"],
            "rel_diff_vs_280_1e12": abs(st_r["s_hat_A"] - ref_rext["s_hat_A"]) / abs(ref_rext["s_hat_A"]),
        })
    tol_conv = []
    for rt_v, at_v in [(1e-9, 1e-12), (1e-10, 1e-13), (1e-11, 1e-14), (1e-12, 1e-15)]:
        st_t = S.solve_boosted_aether_star(eos_sly, hc14_sly, 1e-6, w1sq=1.0, r_ext=220.0, method="DOP853", rtol=rt_v, atol=at_v)
        tol_conv.append({
            "rtol": rt_v, "atol": at_v,
            "s_hat_A": st_t["s_hat_A"],
            "rel_diff_vs_280_1e12": abs(st_t["s_hat_A"] - ref_rext["s_hat_A"]) / abs(ref_rext["s_hat_A"]),
        })

    credibility_boundaries = [
        "Static spherical background for spontaneous scalarization; spin-induced scalarization and dynamical binary descalarization during merger are not modeled.",
        "Einstein-aether parameter slice restricted to the luminal tensor-speed and alpha_2=0 subspace: c_13 = 0 (c_T = 1), c_2 = c_14 / (1 - 2 c_14), with default vector speed w_1^2 = c_1 / c_14 = 1 (w_1^2 = 2, 4 sensitivity variation documented at ~2.7%-4.2%).",
        "Exact O(V) boosted-star BVP captures the first-order velocity perturbation in the star rest frame; O(V^2) nonlinear boost effects and orbital backreaction beyond leading -1PN dipolar radiation are neglected.",
        "Binary-pulsar 95% CL bounds are conditional on the 4 tested nuclear EOSs (SLy4, BSk24, DD2, APR), cold beta-equilibrated barotropic matter, and the Damour-Esposito-Farese quadratic conformal coupling A(phi) = exp(alpha_0 phi + 0.5 beta_0 phi^2).",
        "At c_14 = 0.05-0.10, SLy4 maximum mass drops slightly below 2.01 Msun, so PSR J0348+0432 has no valid SLy4 solution at c_14 >= 0.05 (explicitly flagged in the scan output).",
    ]

    out = {
        "meta": {
            "elapsed_s": round(time.time() - t0, 2),
            "primary_solver": "DOP853 @ r_ext=160 km",
            "independent_solver": "Radau @ r_ext=220 km",
        },
        "summary_max_rel_diffs": {
            "beta_crit_radau220_vs_dop853_160": max_bc_rel,
            "nl_scalar_M_radau220_vs_dop853_160": max_M_rel,
            "nl_scalar_alphaA_radau220_vs_dop853_160": max_alphaA_rel,
            "boosted_sigmaA_radau220_vs_dop853_160": max_sigmaA_rel,
            "rext_160_vs_280_rel": rext_conv[1]["rel_diff_vs_280_1e12"],
        },
        "beta_crit_checks": beta_crit_checks,
        "nl_scalar_checks": nl_scalar_checks,
        "boosted_sigmaA_checks": boost_checks,
        "bifurcation_checks": bifurcation_checks,
        "ppn_weak_field_checks": ppn_checks,
        "rext_convergence": rext_conv,
        "tol_convergence": tol_conv,
        "credibility_boundaries": credibility_boundaries,
    }

    out_path = os.path.join(RES_DIR, "dual_solver_crosscheck.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)

    print("Dual-solver cross-check summary:")
    for k, v in out["summary_max_rel_diffs"].items():
        print(f"  {k}: {v:.3e}")
    print("PPN C -> 0 polytrope checks:")
    for p in ppn_checks:
        print(f"  Polytrope n={p['polytrope_n']} (3/(3-n)={3.0/(3.0-p['polytrope_n']):.3f}):")
        for r in p["rows"]:
            print(f"    C={r['C']:.4f} R={r['R_km']:.2f} ebind={r['binding_frac']:.5f} s_hat={r['s_hat_A']:.5f} s_hat/ebind={r['s_hat_over_ebind']:.4f} s_hat/Omega_wf={r['s_hat_over_omega_wf']:.4f}")
    print(f"Saved -> {out_path} in {out['meta']['elapsed_s']}s")


if __name__ == "__main__":
    main()
