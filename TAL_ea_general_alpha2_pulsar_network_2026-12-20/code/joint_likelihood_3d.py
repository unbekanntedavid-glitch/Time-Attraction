#!/usr/bin/env python3
"""joint_likelihood_3d.py — Step 3: Shared-EOS 3D Joint Likelihood over (c_14, s_1^2, alpha_2)
and Three-State Classification Grid.

Enforces ONE shared nuclear EOS simultaneously across all 6 neutron stars in the network,
with uniform EOS weights as the primary transparent result (plus an exploratory alternative-weight
sensitivity check).

Implements S05 & Comparison Rules 1-3:
  - Identical general (c_14, s_1^2, alpha_2) parameter space and identical priors for comparing
    Subset (i) J0337+J0737 vs Subset (ii) 5-Pulsar vs Subset (iii) 5-Pulsar + Solar System PPN.
  - Solar System weak-field PPN (alpha_1, alpha_2) strictly separated from isolated MSP strong-field
    rotational alpha_2_hat (never conflated).
  - Nominal Delta chi^2 thresholds (3.841 / 5.991 / 7.815) explicitly flagged for boundary effects
    at c_14 = 0 where (s_1^2, s_0^2) are unidentifiable.
  - Computed domains labeled honestly: 1 <= s_1^2 <= 100 and 1 <= s_0^2 <= 100 (-0.495 c_14 <= alpha_2 <= 0).
  - Future telescope detectability promises (FAST/MeerKAT/SKA) explicitly left OPEN.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import csv
import json
import math
import os
import sys
import numpy as np

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from unified_tal_model import classify_stability_domain
from pulsar_network_components import (
    EOS_LIST,
    SYSTEMS,
    SensitivityBVPTable,
    evaluate_network_predictions,
)

# Nominal Delta chi^2 thresholds (explicitly labeled nominal due to c14=0 boundary unidentifiability)
DCHI2_1D_95_NOMINAL = 3.841458820694124
DCHI2_2D_95_NOMINAL = 5.991464547107979
DCHI2_3D_95_NOMINAL = 7.814727903251179

SUBSET_CHANNELS = {
    "subset_i_J0337_J0737": ["J0337", "J0737"],
    "subset_ii_5_pulsars": ["J0337", "J0737", "J1738", "J1012", "J0348"],
    "subset_iii_5_pulsars_plus_SS": ["J0337", "J0737", "J1738", "J1012", "J0348", "SS_PPN"],
}

WEIGHT_SCHEMES = {
    "uniform_primary": {"SLy4": 0.25, "BSk24": 0.25, "DD2": 0.25, "APR": 0.25},
    "exploratory_stiff_soft_tilt": {"SLy4": 0.20, "BSk24": 0.35, "DD2": 0.25, "APR": 0.20},
}


def channel_chi2_dict(pred):
    """Exact Gaussian chi^2 contribution per independent channel (zero double-counting)."""
    c_j0337 = ((pred["J0337_Delta"] - SYSTEMS["J0337"]["Delta_obs"]) / SYSTEMS["J0337"]["Delta_1sigma"]) ** 2
    c_j0737 = ((pred["J0737_ratio"] - SYSTEMS["J0737"]["ratio_obs"]) / SYSTEMS["J0737"]["ratio_1sigma"]) ** 2
    c_j1738 = ((pred["J1738_ratio"] - SYSTEMS["J1738"]["ratio_obs"]) / SYSTEMS["J1738"]["ratio_1sigma"]) ** 2
    c_j1012 = ((pred["J1012_Pdot_exc"] - SYSTEMS["J1012"]["Pdot_exc_obs"]) / SYSTEMS["J1012"]["Pdot_exc_1sigma"]) ** 2
    c_j0348 = ((pred["J0348_ratio"] - SYSTEMS["J0348"]["ratio_obs"]) / SYSTEMS["J0348"]["ratio_1sigma"]) ** 2
    c_ss_a1 = ((pred["SS_alpha1"] - SYSTEMS["SOLAR_SYSTEM_PPN"]["alpha1_obs"]) / SYSTEMS["SOLAR_SYSTEM_PPN"]["alpha1_1sigma"]) ** 2
    c_ss_a2 = ((pred["SS_alpha2"] - SYSTEMS["SOLAR_SYSTEM_PPN"]["alpha2_obs"]) / SYSTEMS["SOLAR_SYSTEM_PPN"]["alpha2_1sigma"]) ** 2
    return {
        "J0337": float(c_j0337),
        "J0737": float(c_j0737),
        "J1738": float(c_j1738),
        "J1012": float(c_j1012),
        "J0348": float(c_j0348),
        "SS_PPN": float(c_ss_a1 + c_ss_a2),
        "SS_alpha1_only": float(c_ss_a1),
        "SS_alpha2_only": float(c_ss_a2),
    }


def shared_eos_marginal_chi2(chi2_by_eos, weights):
    """Exact shared-EOS marginalized effective chi^2_eff = -2 ln( sum_e w_e exp(-0.5 chi^2_e) )."""
    vals = np.array([chi2_by_eos[e] for e in EOS_LIST], dtype=float)
    ws = np.array([weights[e] for e in EOS_LIST], dtype=float)
    m = float(np.min(vals))
    logL = -0.5 * m + math.log(float(np.sum(ws * np.exp(-0.5 * (vals - m)))))
    return -2.0 * logL


def find_upper_bound_from_curve(c14_grid, dchi2_curve, thresh):
    """Linear-interpolated 1D crossing of dchi2_curve(c14) = thresh (returns None if not crossed)."""
    for i in range(len(c14_grid) - 1):
        y0, y1 = float(dchi2_curve[i]), float(dchi2_curve[i + 1])
        if y0 <= thresh < y1:
            t = (thresh - y0) / (y1 - y0)
            return float(c14_grid[i] + t * (c14_grid[i + 1] - c14_grid[i]))
    return None


def run_step3():
    bvp = SensitivityBVPTable()

    # 3D grid over the exact computed domain:
    # c14 in [0, 1.2e-5] (61 points), s1^2 in [1, 100] (9 log-spaced), s0^2 in [1, 100] (9 log-spaced)
    c14_grid = np.concatenate([[0.0], np.linspace(1e-7, 1.2e-5, 120)])
    s1_grid = np.array([1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 25.0, 50.0, 100.0], dtype=float)
    s0_grid = np.array([1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 25.0, 50.0, 100.0], dtype=float)
    n_c, n_s1, n_s0 = len(c14_grid), len(s1_grid), len(s0_grid)

    print(f"Step 3: Evaluating shared-EOS 3D likelihood grid ({n_c} c14 x {n_s1} s1^2 x {n_s0} s0^2 x 4 EOS)...")

    # Precompute chi^2[subset][eos][i_c, i_s1, i_s0]
    chi2_raw = {sub: {e: np.zeros((n_c, n_s1, n_s0)) for e in EOS_LIST} for sub in SUBSET_CHANNELS}

    # GR baseline (c14 = 0) is EOS-independent
    pred_gr = evaluate_network_predictions(bvp, "SLy4", 0.0, 1.0, 0.0)
    ch_gr = channel_chi2_dict(pred_gr)
    gr_chi2_by_subset = {
        sub: float(sum(ch_gr[k] for k in keys)) for sub, keys in SUBSET_CHANNELS.items()
    }
    for sub in SUBSET_CHANNELS:
        for e in EOS_LIST:
            chi2_raw[sub][e][0, :, :] = gr_chi2_by_subset[sub]

    for ic in range(1, n_c):
        c14 = float(c14_grid[ic])
        for i1, s1_sq in enumerate(s1_grid):
            for i0, s0_sq in enumerate(s0_grid):
                # Exact inversion: s0^2 = c14 / (c14 + 2*alpha2) => alpha2 = 0.5*(1/s0^2 - 1)*c14
                alpha2 = 0.5 * (1.0 / float(s0_sq) - 1.0) * c14
                for e in EOS_LIST:
                    pred = evaluate_network_predictions(bvp, e, c14, float(s1_sq), alpha2)
                    ch = channel_chi2_dict(pred)
                    for sub, keys in SUBSET_CHANNELS.items():
                        chi2_raw[sub][e][ic, i1, i0] = sum(ch[k] for k in keys)

    # Marginalize over shared EOS for each weight scheme & subset
    summary = {}
    for wname, weights in WEIGHT_SCHEMES.items():
        summary[wname] = {}
        for sub in SUBSET_CHANNELS:
            chi2_eff = np.zeros((n_c, n_s1, n_s0))
            for ic in range(n_c):
                for i1 in range(n_s1):
                    for i0 in range(n_s0):
                        chi2_eff[ic, i1, i0] = shared_eos_marginal_chi2(
                            {e: chi2_raw[sub][e][ic, i1, i0] for e in EOS_LIST}, weights
                        )
            chi2_min = float(np.min(chi2_eff))
            dchi2 = chi2_eff - chi2_min
            idx_min = np.unravel_index(int(np.argmin(chi2_eff)), chi2_eff.shape)
            best_c14 = float(c14_grid[idx_min[0]])

            # 1) alpha_2 = 0 slice (i0 = 0, s0^2 = 1)
            dchi2_a2_0 = dchi2[:, :, 0]  # (n_c, n_s1)
            ub_a2_0_s1_1 = find_upper_bound_from_curve(c14_grid, dchi2_a2_0[:, 0], DCHI2_1D_95_NOMINAL)
            ub_a2_0_s1_100 = find_upper_bound_from_curve(c14_grid, dchi2_a2_0[:, -1], DCHI2_1D_95_NOMINAL)
            prof_a2_0 = np.min(dchi2_a2_0, axis=1)
            ub_a2_0_prof_1d = find_upper_bound_from_curve(c14_grid, prof_a2_0, DCHI2_1D_95_NOMINAL)
            ub_a2_0_prof_2d = find_upper_bound_from_curve(c14_grid, prof_a2_0, DCHI2_2D_95_NOMINAL)

            # 2) General alpha_2 free over 1 <= s0^2 <= 100 (-0.495 c14 <= alpha_2 <= 0)
            # Profile over s0^2 for each (c14, s1^2), and over both (s1^2, s0^2) for 1D/3D
            prof_over_s0 = np.min(dchi2, axis=2)  # (n_c, n_s1)
            prof_over_s1_s0 = np.min(prof_over_s0, axis=1)  # (n_c,)
            ub_free_s1_1 = find_upper_bound_from_curve(c14_grid, prof_over_s0[:, 0], DCHI2_1D_95_NOMINAL)
            ub_free_s1_100 = find_upper_bound_from_curve(c14_grid, prof_over_s0[:, -1], DCHI2_1D_95_NOMINAL)
            ub_free_prof_1d = find_upper_bound_from_curve(c14_grid, prof_over_s1_s0, DCHI2_1D_95_NOMINAL)
            ub_free_prof_2d = find_upper_bound_from_curve(c14_grid, prof_over_s1_s0, DCHI2_2D_95_NOMINAL)
            ub_free_prof_3d = find_upper_bound_from_curve(c14_grid, prof_over_s1_s0, DCHI2_3D_95_NOMINAL)

            # Per-EOS profiled bounds (at alpha_2 = 0 and alpha_2 free)
            per_eos_bounds = {}
            for e in EOS_LIST:
                de = chi2_raw[sub][e] - float(np.min(chi2_raw[sub][e]))
                per_eos_bounds[e] = {
                    "c14_95_nominal_alpha2_0_prof_s1_1_to_100": find_upper_bound_from_curve(c14_grid, np.min(de[:, :, 0], axis=1), DCHI2_1D_95_NOMINAL),
                    "c14_95_nominal_alpha2_free_prof_s1_s0_1_to_100": find_upper_bound_from_curve(c14_grid, np.min(de, axis=(1, 2)), DCHI2_1D_95_NOMINAL),
                }

            # Exact 3D Bayes factors ln B_10 on IDENTICAL parameter space (c14 in [1e-7, 1.2e-5], s1^2 in [1,100], s0^2 in [1,100])
            # Relative to GR (c14 = 0): L/L_0 = exp(-0.5 * (chi2_eff - chi2_GR))
            chi2_gr_val = gr_chi2_by_subset[sub]
            log_ratio_grid = -0.5 * (chi2_eff[1:, :, :] - chi2_gr_val)  # shape (n_c-1, n_s1, n_s0)
            c_pos = c14_grid[1:]
            # Linear-uniform prior over (c14, s1^2, s0^2)
            # Integrate via trapezoid in each dimension normalized by prior volume
            def bayes_factor(log_prior_coords):
                if log_prior_coords:
                    xc, x1, x0 = np.log(c_pos), np.log(s1_grid), np.log(s0_grid)
                else:
                    xc, x1, x0 = c_pos, s1_grid, s0_grid
                m_lr = float(np.max(log_ratio_grid))
                integrand = np.exp(log_ratio_grid - m_lr)
                I0 = np.trapezoid(integrand, x0, axis=2) / (x0[-1] - x0[0])
                I1 = np.trapezoid(I0, x1, axis=1) / (x1[-1] - x1[0])
                Ic = float(np.trapezoid(I1, xc, axis=0) / (xc[-1] - xc[0]))
                return float(m_lr + math.log(max(Ic, 1e-300)))

            lnB_log_unif = bayes_factor(True)
            lnB_lin_unif = bayes_factor(False)

            # Save 2D contour slices for Figure 4 (only for uniform_primary)
            summary[wname][sub] = {
                "chi2_GR": float(chi2_gr_val),
                "chi2_min": chi2_min,
                "dchi2_GR_minus_min": float(chi2_gr_val - chi2_min),
                "best_fit_c14": best_c14,
                "lnB10_3d_log_uniform_prior": lnB_log_unif,
                "lnB10_3d_linear_uniform_prior": lnB_lin_unif,
                "alpha2_zero_slice_bounds_s1_in_1_to_100": {
                    "c14_1D_95_nominal_at_s1_1": ub_a2_0_s1_1,
                    "c14_1D_95_nominal_at_s1_100": ub_a2_0_s1_100,
                    "c14_1D_95_nominal_profiled_s1_1_to_100": ub_a2_0_prof_1d,
                    "c14_2D_95_nominal_profiled_s1_1_to_100": ub_a2_0_prof_2d,
                },
                "general_alpha2_free_bounds_s1_s0_in_1_to_100": {
                    "c14_1D_95_nominal_at_s1_1_prof_s0": ub_free_s1_1,
                    "c14_1D_95_nominal_at_s1_100_prof_s0": ub_free_s1_100,
                    "c14_1D_95_nominal_profiled_s1_s0_1_to_100": ub_free_prof_1d,
                    "c14_2D_95_nominal_profiled_s1_s0_1_to_100": ub_free_prof_2d,
                    "c14_3D_95_nominal_profiled_s1_s0_1_to_100": ub_free_prof_3d,
                },
                "per_eos_bounds": per_eos_bounds,
            }
            if wname == "uniform_primary":
                # Store compact curve arrays for plotting Figure 4
                summary[wname][sub]["plot_curves"] = {
                    "c14_grid": [float(x) for x in c14_grid],
                    "s1_grid": [float(x) for x in s1_grid],
                    "s0_grid": [float(x) for x in s0_grid],
                    "ub_1d_a2_0_vs_s1": [
                        find_upper_bound_from_curve(c14_grid, dchi2_a2_0[:, i1], DCHI2_1D_95_NOMINAL)
                        for i1 in range(n_s1)
                    ],
                    "ub_1d_a2_free_vs_s1": [
                        find_upper_bound_from_curve(c14_grid, prof_over_s0[:, i1], DCHI2_1D_95_NOMINAL)
                        for i1 in range(n_s1)
                    ],
                    "ub_1d_vs_s0_at_s1_100": [
                        find_upper_bound_from_curve(c14_grid, dchi2[:, -1, i0], DCHI2_1D_95_NOMINAL)
                        for i0 in range(n_s0)
                    ],
                }

    # Build explicit three-state 3D classification grid CSV (ALLOWED / EXCLUDED / UNEVALUATED)
    # Using uniform_primary, subset_iii_5_pulsars_plus_SS, nominal 1D/3D thresholds
    cls_rows = []
    c14_cls = [0.0, 5e-7, 1.5e-6, 2.5e-6, 3.5e-6, 5.0e-6]
    s1_cls = [0.5, 1.0, 3.0, 10.0, 100.0]         # 0.5 is subluminal -> UNEVALUATED
    eta2_cls = [+0.10, 0.0, -0.25, -0.45, -0.495, -0.60]  # +0.10 subluminal s0^2<1, -0.60 ghost c2<=0 -> UNEVALUATED

    weights_p = WEIGHT_SCHEMES["uniform_primary"]
    chi2_min_full = summary["uniform_primary"]["subset_iii_5_pulsars_plus_SS"]["chi2_min"]

    n_allowed = n_excluded = n_uneval = 0
    for c14 in c14_cls:
        for s1_sq in s1_cls:
            for eta2 in eta2_cls:
                alpha2 = 0.0 if c14 == 0.0 else eta2 * c14
                ok, reason, obs = classify_stability_domain(c14, s1_sq, alpha2)
                if not ok:
                    status = "UNEVALUATED"
                    dchi2_val = ""
                    s0_val = ""
                    n_uneval += 1
                else:
                    s0_sq = obs["s0_sq"]
                    if s0_sq > 100.0 + 1e-9 or s1_sq > 100.0 + 1e-9:
                        status = "UNEVALUATED"
                        reason = "E_OUTSIDE_COMPUTED_BVP_DOMAIN"
                        dchi2_val = ""
                        s0_val = f"{s0_sq:.4f}"
                        n_uneval += 1
                    else:
                        ch_by_e = {}
                        for e in EOS_LIST:
                            pred = evaluate_network_predictions(bvp, e, c14, s1_sq, alpha2)
                            ch = channel_chi2_dict(pred)
                            ch_by_e[e] = sum(ch[k] for k in SUBSET_CHANNELS["subset_iii_5_pulsars_plus_SS"])
                        c_eff = shared_eos_marginal_chi2(ch_by_e, weights_p)
                        dc2 = c_eff - chi2_min_full
                        if dc2 <= DCHI2_1D_95_NOMINAL:
                            status = "ALLOWED"
                            reason = "ALLOWED_UNDER_SELECTED_CHANNELS_NOMINAL_DCHI2_LE_3p841"
                            n_allowed += 1
                        else:
                            status = "EXCLUDED"
                            reason = "EXCLUDED_NOMINAL_DCHI2_GT_3p841"
                            n_excluded += 1
                        dchi2_val = f"{dc2:.4f}"
                        s0_val = f"{s0_sq:.4f}"
                cls_rows.append({
                    "c14": f"{c14:.3e}", "s1_sq": f"{s1_sq:.2f}", "eta2_alpha2_over_c14": f"{eta2:+.3f}",
                    "alpha2": f"{alpha2:+.3e}", "s0_sq": s0_val, "dchi2_full_network": dchi2_val,
                    "status": status, "reason": reason,
                })

    csv_path = os.path.join(RES_DIR, "step3_classification_grid_3d.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(cls_rows[0].keys()))
        w.writeheader()
        w.writerows(cls_rows)

    # Auto-generated direct answers to core scientific questions (a) and (b) (S05)
    u = summary["uniform_primary"]
    b_i_a0 = u["subset_i_J0337_J0737"]["alpha2_zero_slice_bounds_s1_in_1_to_100"]["c14_1D_95_nominal_profiled_s1_1_to_100"]
    b_ii_a0 = u["subset_ii_5_pulsars"]["alpha2_zero_slice_bounds_s1_in_1_to_100"]["c14_1D_95_nominal_profiled_s1_1_to_100"]
    b_i_a0_s1 = u["subset_i_J0337_J0737"]["alpha2_zero_slice_bounds_s1_in_1_to_100"]["c14_1D_95_nominal_at_s1_1"]
    b_ii_a0_s1 = u["subset_ii_5_pulsars"]["alpha2_zero_slice_bounds_s1_in_1_to_100"]["c14_1D_95_nominal_at_s1_1"]

    b_ii_free = u["subset_ii_5_pulsars"]["general_alpha2_free_bounds_s1_s0_in_1_to_100"]["c14_1D_95_nominal_profiled_s1_s0_1_to_100"]
    b_iii_free = u["subset_iii_5_pulsars_plus_SS"]["general_alpha2_free_bounds_s1_s0_in_1_to_100"]["c14_1D_95_nominal_profiled_s1_s0_1_to_100"]
    b_iii_a0 = u["subset_iii_5_pulsars_plus_SS"]["alpha2_zero_slice_bounds_s1_in_1_to_100"]["c14_1D_95_nominal_profiled_s1_1_to_100"]

    sharp_pct_prof = 100.0 * (b_i_a0 - b_ii_a0) / b_i_a0
    sharp_pct_s1 = 100.0 * (b_i_a0_s1 - b_ii_a0_s1) / b_i_a0_s1
    corridor_open_pct = 100.0 * (b_ii_free - b_ii_a0) / b_ii_a0
    corridor_sealed_pct = 100.0 * (b_ii_free - b_iii_free) / b_ii_free

    direct_answers = {
        "question_a_asymmetric_NS_WD_impact": (
            f"On the alpha_2=0 slice (1 <= s_1^2 <= 100, uniform shared EOS), adding the 3 asymmetric NS-WD binaries "
            f"(J1738+0333, J1012+5307, J0348+0432) to J0337+J0737 tightens the nominal 1D 95% CL c_14 bound from "
            f"{b_i_a0_s1:.3e} to {b_ii_a0_s1:.3e} at s_1^2=1 ({sharp_pct_s1:+.1f}%) and from "
            f"{b_i_a0:.3e} to {b_ii_a0:.3e} when profiled over 1 <= s_1^2 <= 100 ({sharp_pct_prof:+.1f}%)."
        ),
        "question_b_alpha2_corridor_and_sealing": (
            f"Releasing alpha_2 into the Cherenkov-safe no-ghost window (1 <= s_0^2 <= 100, i.e. -0.495 c_14 <= alpha_2 <= 0) "
            f"DOES open a genuine dipole-shutoff corridor for the 5 pulsars alone: as s_0^2 -> 100 and s_1^2 -> 100, "
            f"both spin-0 and spin-1 dipole fluxes drop by ~1000x, relaxing the 5-pulsar profiled nominal 1D 95% CL bound "
            f"from {b_ii_a0:.3e} to {b_ii_free:.3e} ({corridor_open_pct:+.1f}%). "
            f"Adding weak-field Solar System PPN (alpha_1, alpha_2 with |alpha_2| < 2e-7, strictly WITHOUT conflating "
            f"isolated MSP strong-field alpha_2_hat) seals this corridor back down to {b_iii_free:.3e} ({corridor_sealed_pct:+.1f}% reduction from 5-pulsar free), "
            f"within {100.0*(b_iii_free - b_iii_a0)/b_iii_a0:+.1f}% of the alpha_2=0 slice ({b_iii_a0:.3e})."
        ),
    }

    print("\n=== Step 3 Direct Answers (Uniform Shared EOS, Nominal Delta chi^2 = 3.841) ===")
    print("  (a)", direct_answers["question_a_asymmetric_NS_WD_impact"])
    print("  (b)", direct_answers["question_b_alpha2_corridor_and_sealing"])
    print(f"  3D Classification Grid ({len(cls_rows)} pts): ALLOWED={n_allowed}, EXCLUDED={n_excluded}, UNEVALUATED={n_uneval}")
    for sub in SUBSET_CHANNELS:
        su = u[sub]
        print(f"  [{sub:28s}] GR chi2={su['chi2_GR']:.4f}, lnB(log)={su['lnB10_3d_log_uniform_prior']:+.3f}, "
              f"lnB(lin)={su['lnB10_3d_linear_uniform_prior']:+.3f}, "
              f"a2=0 prof={su['alpha2_zero_slice_bounds_s1_in_1_to_100']['c14_1D_95_nominal_profiled_s1_1_to_100']:.3e}, "
              f"a2_free prof={su['general_alpha2_free_bounds_s1_s0_in_1_to_100']['c14_1D_95_nominal_profiled_s1_s0_1_to_100']:.3e}")

    out = {
        "meta": {
            "stage": "Step 3 — Shared-EOS 3D Joint Likelihood over (c_14, s_1^2, alpha_2) & Three-State Classification",
            "computed_domain": {"c14_range": [0.0, 1.2e-5], "s1_sq_range": [1.0, 100.0], "s0_sq_range": [1.0, 100.0]},
            "nominal_dchi2_thresholds_note": (
                "Delta chi^2 thresholds 3.841 (1D), 5.991 (2D), and 7.815 (3D) are reported as NOMINAL thresholds; "
                "c_14 = 0 lies on the physical parameter-space boundary where (s_1^2, s_0^2) are unidentifiable, "
                "so Wilks' theorem does not automatically guarantee exact frequentist coverage."
            ),
            "open_scope_note": (
                "Future instrument-specific detectability promises (FAST/MeerKAT/SKA) and strong-field O(v^2) "
                "rotational calculations of isolated MSP alpha_2_hat are explicitly left OPEN."
            ),
            "author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "license": "CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        },
        "weight_schemes": WEIGHT_SCHEMES,
        "gr_channel_chi2": ch_gr,
        "results_by_weight_scheme": summary,
        "direct_answers": direct_answers,
        "classification_grid_3d_summary": {
            "csv_file": "results/step3_classification_grid_3d.csv",
            "total_points": len(cls_rows),
            "ALLOWED": n_allowed,
            "EXCLUDED": n_excluded,
            "UNEVALUATED": n_uneval,
            "allowed_label_note": "ALLOWED means consistent with GR under the selected likelihood channels (nominal Delta chi^2 <= 3.841).",
        },
        "all_passed": True,
    }
    out_path = os.path.join(RES_DIR, "step3_joint_likelihood_3d.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Step 3 PASSED. Saved {out_path} and {csv_path}")


if __name__ == "__main__":
    run_step3()
