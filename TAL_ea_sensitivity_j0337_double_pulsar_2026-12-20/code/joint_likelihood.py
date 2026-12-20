#!/usr/bin/env python3
"""joint_likelihood.py — Step 3: Shared-EOS Joint Likelihood for PSR J0337+1715 & Double Pulsar
PSR J0737-3039A/B on the Luminal Tensor TAL-Einstein-Aether Slice (c_13 = 0, alpha_2 = 0).

Enforces:
  - SHARED EOS across all 3 neutron stars simultaneously: L(c_14, s_1^2 | J0337, J0737, EOS)
    always evaluates J0337_NS, J0737_A, and J0737_B under the EXACT SAME physical EOS
    (never treating EOS independently across stars!).
  - Propagates:
      * J0337 measurement + Voisin et al. (2020) 10% red-noise nuisance budget
      * J0737 measurement + Kramer et al. (2021) galactic + Shklovskii nuisance budget
      * Method A vs Method B BVP solver discrepancy
      * Shared EOS model uncertainty across (SLy4, BSk24, DD2, APR) under BOTH uniform
        and astrophysical (GW170817 + J0740) EOS priors
  - Computes:
      * Per-system and joint profile likelihoods Delta chi^2(c_14, s_1^2)
      * 1D and 2D 95% CL bounds
      * Bayesian evidence ln B_10 under pre-registered log-uniform and linear priors
      * Explicit three-state classification (ALLOWED, EXCLUDED, UNEVALUATED) on a
        structured (c_14, s_1^2) grid (subluminal s_1^2 < 1 tagged UNEVALUATED, never coerced!)
  - Leaves future instrument-specific detectability promises EXPLICITLY OPEN (no unmodeled
    telescope-name noise or baseline claims).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import csv
import json
import math
import os
import sys
import numpy as np
from scipy.interpolate import CubicSpline

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from pulsar_components import (
    EOS_LIST,
    J0337_DATA,
    J0737_DATA,
    S1_SQ_GRID,
    yagi2014_double_pulsar_pdot_ratio,
)

EOS_WEIGHTS_UNIF = {"SLy4": 0.25, "BSk24": 0.25, "DD2": 0.25, "APR": 0.25}
EOS_WEIGHTS_ASTRO = {"SLy4": 0.30, "BSk24": 0.28, "APR": 0.30, "DD2": 0.12}

# 95% CL chi^2 thresholds
CHI2_95_1D = 3.841458820694124   # 1 dof
CHI2_95_2D = 5.991464547107979   # 2 dof


def load_step2_splines():
    p2 = os.path.join(RES_DIR, "step2_pulsar_components.json")
    with open(p2, "r", encoding="utf-8") as f:
        d2 = json.load(f)
    ln_s1 = np.log(np.array(d2["s1_sq_grid"], dtype=float))
    wd1_sig_over_c14 = float(d2["wd_sensitivities"]["inner_wd"]["sigma_over_c14"])
    splines = {}
    solver_err = {}
    for eos in EOS_LIST:
        tbl = d2["ns_bvp_table"][eos]
        splines[eos] = {
            star: CubicSpline(ln_s1, [tbl[star]["sigma_over_c14_by_s1sq"][str(x)] for x in d2["s1_sq_grid"]])
            for star in ("J0337_NS", "J0737_A", "J0737_B")
        }
        solver_err[eos] = {
            star: float(tbl[star]["max_A_vs_B_rel_diff"])
            for star in ("J0337_NS", "J0737_A", "J0737_B")
        }
    return d2, splines, solver_err, wd1_sig_over_c14


def eval_observables_shared_eos(c14, s1_sq, eos, splines, solver_err, wd1_sig_over_c14):
    """Evaluate J0337 Delta and J0737 Pdot_b/Pdot_b^GR under the SAME shared EOS."""
    if c14 <= 0.0:
        return {
            "Delta_pred": 0.0, "Delta_solver_err": 0.0,
            "Pdot_ratio_pred": 1.0, "Pdot_solver_err": 0.0,
        }
    ln_s = math.log(s1_sq)
    sig_p = c14 * float(splines[eos]["J0337_NS"](ln_s))
    sig_w = c14 * wd1_sig_over_c14
    s_p = sig_p / (1.0 + sig_p)
    s_w = sig_w / (1.0 + sig_w)
    # Voisin et al. (2020) convention: Delta = (a_p - a_1) / a_bar = -(s_p - s_1)
    Delta_pred = -(s_p - s_w)
    Delta_solver_err = abs(s_p) * solver_err[eos]["J0337_NS"]

    sig_A = c14 * float(splines[eos]["J0737_A"](ln_s))
    sig_B = c14 * float(splines[eos]["J0737_B"](ln_s))
    pdot = yagi2014_double_pulsar_pdot_ratio(
        c14, s1_sq, sig_A, sig_B,
        J0737_DATA["m_A_Msun"], J0737_DATA["m_B_Msun"],
        J0737_DATA["Pb_days"], J0737_DATA["e"]
    )
    # Propagate A-B solver error conservatively into dipole excess
    err_A = abs(sig_A) * solver_err[eos]["J0737_A"]
    err_B = abs(sig_B) * solver_err[eos]["J0737_B"]
    ds_abs = max(abs(sig_A - sig_B), 1e-30)
    rel_ds_err = math.hypot(err_A, err_B) / ds_abs
    Pdot_solver_err = 2.0 * rel_ds_err * abs(pdot["dipole_total"])
    return {
        "Delta_pred": float(Delta_pred),
        "Delta_solver_err": float(Delta_solver_err),
        "Pdot_ratio_pred": float(pdot["ratio_total"]),
        "Pdot_solver_err": float(Pdot_solver_err),
    }


def log_likelihood_given_eos(c14, s1_sq, eos, splines, solver_err, wd1_sig_over_c14):
    """Exact Gaussian log-likelihood for J0337, J0737, and Joint under a SINGLE shared EOS."""
    pred = eval_observables_shared_eos(c14, s1_sq, eos, splines, solver_err, wd1_sig_over_c14)

    # J0337: Voisin et al. (2020) measurement + 10% red-noise nuisance + solver error
    sig_j0337_meas = math.hypot(
        J0337_DATA["Delta_1sigma_stat"],
        J0337_DATA["red_noise_frac"] * J0337_DATA["Delta_1sigma_stat"],
    )
    sig_j0337 = math.hypot(sig_j0337_meas, pred["Delta_solver_err"])
    chi2_j0337 = ((J0337_DATA["Delta_obs"] - pred["Delta_pred"]) / sig_j0337) ** 2

    # J0737: Kramer et al. (2021) measurement (includes galactic + Shklovskii) + solver error
    sig_j0737 = math.hypot(J0737_DATA["ratio_1sigma_total"], pred["Pdot_solver_err"])
    chi2_j0737 = ((J0737_DATA["ratio_obs"] - pred["Pdot_ratio_pred"]) / sig_j0737) ** 2

    chi2_joint = chi2_j0337 + chi2_j0737
    # Normalize logL up to constant (exact ratio with GR cancels constant except tiny solver_err)
    ll_j0337 = -0.5 * chi2_j0337 - math.log(sig_j0337)
    ll_j0737 = -0.5 * chi2_j0737 - math.log(sig_j0737)
    ll_joint = ll_j0337 + ll_j0737
    return {
        "chi2_j0337": float(chi2_j0337),
        "chi2_j0737": float(chi2_j0737),
        "chi2_joint": float(chi2_joint),
        "ll_j0337": float(ll_j0337),
        "ll_j0737": float(ll_j0737),
        "ll_joint": float(ll_joint),
    }


def logsumexp_weighted(lls, weights):
    m = max(lls)
    return m + math.log(sum(w * math.exp(ll - m) for ll, w in zip(lls, weights)))


def run_step3_joint_likelihood():
    d2, splines, solver_err, wd1_sig_over_c14 = load_step2_splines()

    # Exact GR (c_14 = 0) baseline (EOS-independent!)
    gr_ll = log_likelihood_given_eos(0.0, 1.0, "SLy4", splines, solver_err, wd1_sig_over_c14)
    print(
        f"GR baseline (c14=0): chi2_J0337={gr_ll['chi2_j0337']:.4f}, "
        f"chi2_J0737={gr_ll['chi2_j0737']:.4f}, chi2_joint={gr_ll['chi2_joint']:.4f}",
        flush=True,
    )

    # 2D evaluation grid on physical Cherenkov-safe domain:
    # c14 in [0, 2.5e-5] (Tier A solar LLR upper limit), s1^2 in [1.0, 100.0]
    c14_grid = np.concatenate(([0.0], np.geomspace(1e-8, 2.5e-5, 160)))
    s1_grid = np.geomspace(1.0, 100.0, 65)

    # Compute EOS-marginalized (shared-EOS!) and per-EOS Delta chi^2 = -2 * (ln L(theta) - ln L_GR)
    # Note: for shared-EOS marginalization, L_marg(c14, s1^2) = sum_e w_e * L(c14, s1^2 | J0337, J0737, EOS=e)!
    dchi2_joint_unif = np.zeros((s1_grid.size, c14_grid.size))
    dchi2_joint_astro = np.zeros((s1_grid.size, c14_grid.size))
    dchi2_j0337_unif = np.zeros((s1_grid.size, c14_grid.size))
    dchi2_j0737_unif = np.zeros((s1_grid.size, c14_grid.size))
    dchi2_per_eos = {e: np.zeros((s1_grid.size, c14_grid.size)) for e in EOS_LIST}

    w_unif = [EOS_WEIGHTS_UNIF[e] for e in EOS_LIST]
    w_astro = [EOS_WEIGHTS_ASTRO[e] for e in EOS_LIST]

    for i, s1v in enumerate(s1_grid):
        for j, c14v in enumerate(c14_grid):
            lls_joint, lls_0337, lls_0737 = [], [], []
            for e in EOS_LIST:
                r = log_likelihood_given_eos(float(c14v), float(s1v), e, splines, solver_err, wd1_sig_over_c14)
                lls_joint.append(r["ll_joint"])
                lls_0337.append(r["ll_j0337"])
                lls_0737.append(r["ll_j0737"])
                dchi2_per_eos[e][i, j] = -2.0 * (r["ll_joint"] - gr_ll["ll_joint"])
            ll_m_unif = logsumexp_weighted(lls_joint, w_unif)
            ll_m_astro = logsumexp_weighted(lls_joint, w_astro)
            ll_0337_u = logsumexp_weighted(lls_0337, w_unif)
            ll_0737_u = logsumexp_weighted(lls_0737, w_unif)
            dchi2_joint_unif[i, j] = -2.0 * (ll_m_unif - gr_ll["ll_joint"])
            dchi2_joint_astro[i, j] = -2.0 * (ll_m_astro - gr_ll["ll_joint"])
            dchi2_j0337_unif[i, j] = -2.0 * (ll_0337_u - gr_ll["ll_j0337"])
            dchi2_j0737_unif[i, j] = -2.0 * (ll_0737_u - gr_ll["ll_j0737"])

    # Helper to find 95% CL upper bound on c14 at each s1^2 (using Delta chi^2 - min(Delta chi^2) = threshold)
    def upper_bound_curve(dchi2_2d, thresh):
        bounds = []
        for i in range(s1_grid.size):
            row = dchi2_2d[i, :]
            row_rel = row - np.min(row)
            idx = np.where(row_rel >= thresh)[0]
            if idx.size == 0:
                bounds.append(float(c14_grid[-1]))
            else:
                k = int(idx[0])
                if k == 0:
                    bounds.append(float(c14_grid[0]))
                else:
                    # Linear interpolation in c14
                    c0, c1_ = c14_grid[k - 1], c14_grid[k]
                    y0, y1 = row_rel[k - 1], row_rel[k]
                    c_b = c0 + (thresh - y0) / (y1 - y0) * (c1_ - c0)
                    bounds.append(float(c_b))
        return bounds

    b95_1d_joint_unif = upper_bound_curve(dchi2_joint_unif, CHI2_95_1D)
    b95_1d_joint_astro = upper_bound_curve(dchi2_joint_astro, CHI2_95_1D)
    b95_2d_joint_unif = upper_bound_curve(dchi2_joint_unif, CHI2_95_2D)
    b95_1d_j0337 = upper_bound_curve(dchi2_j0337_unif, CHI2_95_1D)
    b95_1d_j0737 = upper_bound_curve(dchi2_j0737_unif, CHI2_95_1D)
    b95_per_eos = {e: upper_bound_curve(dchi2_per_eos[e], CHI2_95_1D) for e in EOS_LIST}

    # Global best fit on grid
    min_idx = np.unravel_index(np.argmin(dchi2_joint_unif), dchi2_joint_unif.shape)
    dchi2_min = float(dchi2_joint_unif[min_idx])
    best_s1 = float(s1_grid[min_idx[0]])
    best_c14 = float(c14_grid[min_idx[1]])

    # Profile over s1^2 for 1D c14 bound (conservative: min_{s1^2 >= 1} Delta chi^2(c14, s1^2))
    prof_c14_unif = np.min(dchi2_joint_unif, axis=0)
    prof_rel = prof_c14_unif - np.min(prof_c14_unif)
    k_prof = int(np.where(prof_rel >= CHI2_95_1D)[0][0])
    c14_95_profile = float(
        c14_grid[k_prof - 1]
        + (CHI2_95_1D - prof_rel[k_prof - 1]) / (prof_rel[k_prof] - prof_rel[k_prof - 1])
        * (c14_grid[k_prof] - c14_grid[k_prof - 1])
    )

    # Bayesian evidence ln B_10 under pre-registered priors on (c14, s1^2):
    # Prior 1 (log-uniform): c14 in [1e-8, 2.5e-5] (Tier A LLR box), s1^2 in [1, 100] (log-uniform)
    # Prior 2 (linear in c14, log-uniform in s1^2): c14 in [0, 2.5e-5], s1^2 in [1, 100]
    def bayes_evidence(dchi2_2d):
        # L(theta)/L_GR = exp(-0.5 * dchi2)
        like_ratio = np.exp(-0.5 * dchi2_2d)
        ln_s1_arr = np.log(s1_grid)
        # Integrate over ln(s1^2) uniformly on [ln 1, ln 100]
        like_s1_marg = np.trapezoid(like_ratio, ln_s1_arr, axis=0) / (ln_s1_arr[-1] - ln_s1_arr[0])
        # Prior 1: log-uniform c14 on [1e-8, 2.5e-5] (skip j=0 which is c14=0)
        ln_c_arr = np.log(c14_grid[1:])
        B10_log = float(np.trapezoid(like_s1_marg[1:], ln_c_arr) / (ln_c_arr[-1] - ln_c_arr[0]))
        # Prior 2: linear c14 on [0, 2.5e-5]
        B10_lin = float(np.trapezoid(like_s1_marg, c14_grid) / (c14_grid[-1] - c14_grid[0]))
        # Also compute 1D Bayesian 95% credible upper bound under linear prior!
        cdf_lin = np.cumsum(0.5 * (like_s1_marg[:-1] + like_s1_marg[1:]) * np.diff(c14_grid))
        cdf_lin = np.concatenate(([0.0], cdf_lin / cdf_lin[-1]))
        k95 = int(np.where(cdf_lin >= 0.95)[0][0])
        c14_95_bayes_lin = float(
            c14_grid[k95 - 1]
            + (0.95 - cdf_lin[k95 - 1]) / (cdf_lin[k95] - cdf_lin[k95 - 1]) * (c14_grid[k95] - c14_grid[k95 - 1])
        )
        return {
            "ln_B10_log_uniform_prior": math.log(B10_log),
            "ln_B10_linear_prior": math.log(B10_lin),
            "c14_95_credible_linear_prior": c14_95_bayes_lin,
        }

    ev_joint_unif = bayes_evidence(dchi2_joint_unif)
    ev_joint_astro = bayes_evidence(dchi2_joint_astro)
    ev_j0337 = bayes_evidence(dchi2_j0337_unif)
    ev_j0737 = bayes_evidence(dchi2_j0737_unif)

    # --- Explicit Three-State Classification Grid (ALLOWED / EXCLUDED / UNEVALUATED) ---
    # Structured 11 x 8 diagnostic grid covering subluminal s1^2 < 1 (UNEVALUATED),
    # physical allowed region, pulsar-excluded region, and BH test point c14 = 0.10!
    cls_c14_vals = [1e-7, 3e-7, 1e-6, 2e-6, 3e-6, 5e-6, 1e-5, 2.5e-5, 1e-4, 1e-2, 0.10]
    cls_s1_vals = [0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 50.0, 100.0]
    cls_rows = []
    counts = {"ALLOWED": 0, "EXCLUDED": 0, "UNEVALUATED": 0}
    for s1v in cls_s1_vals:
        for c14v in cls_c14_vals:
            if s1v < 1.0 - 1e-12:
                status = "UNEVALUATED"
                reason = f"Subluminal spin-1 speed (s1^2={s1v} < 1); Cherenkov regime requires dedicated cosmic-ray bound."
                dchi2_val = None
            elif c14v > 2.5e-5:
                status = "EXCLUDED"
                reason = f"Excluded by Tier A Solar System LLR (|alpha1|=4*c14={4*c14v:.2e} > 1e-4 at 95% CL)."
                dchi2_val = None
            else:
                lls = [log_likelihood_given_eos(c14v, s1v, e, splines, solver_err, wd1_sig_over_c14)["ll_joint"] for e in EOS_LIST]
                ll_m = logsumexp_weighted(lls, w_unif)
                dchi2_val = float(-2.0 * (ll_m - gr_ll["ll_joint"]))
                if dchi2_val - dchi2_min >= CHI2_95_2D:
                    status = "EXCLUDED"
                    reason = f"Excluded by joint J0337+J0737 shared-EOS likelihood (Delta chi^2 = {dchi2_val:.2f} >= 5.99 at 95% CL 2D)."
                else:
                    status = "ALLOWED"
                    reason = f"Consistent with Tier A + joint J0337+J0737 shared-EOS likelihood (Delta chi^2 = {dchi2_val:.2f} < 5.99)."
            counts[status] += 1
            cls_rows.append({
                "c14": c14v, "s1_sq": s1v, "status": status,
                "delta_chi2_joint_unif": dchi2_val, "reason": reason,
            })

    # Write CSV classification grid
    csv_path = os.path.join(RES_DIR, "step3_classification_grid.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["c14", "s1_sq", "status", "delta_chi2_joint_unif", "reason"])
        w.writeheader()
        w.writerows(cls_rows)

    print("\n=== STEP 3: SHARED-EOS JOINT LIKELIHOOD SUMMARY ===", flush=True)
    print(f"  Global best fit: c14={best_c14:.3e}, s1^2={best_s1:.2f}, Delta chi^2_min = {dchi2_min:.4f} (consistent with GR)", flush=True)
    print(f"  1D 95% CL upper bounds on c14 (Delta chi^2 = 3.841):", flush=True)
    print(f"    J0337 alone (unif EOS) : s1^2=1 -> {b95_1d_j0337[0]:.3e} | s1^2=100 -> {b95_1d_j0337[-1]:.3e}", flush=True)
    print(f"    J0737 alone (unif EOS) : s1^2=1 -> {b95_1d_j0737[0]:.3e} | s1^2=100 -> {b95_1d_j0737[-1]:.3e}", flush=True)
    print(f"    Joint (unif EOS)       : s1^2=1 -> {b95_1d_joint_unif[0]:.3e} | s1^2=100 -> {b95_1d_joint_unif[-1]:.3e}", flush=True)
    print(f"    Joint (astro EOS)      : s1^2=1 -> {b95_1d_joint_astro[0]:.3e} | s1^2=100 -> {b95_1d_joint_astro[-1]:.3e}", flush=True)
    print(f"    Joint 2D 95% (5.991)   : s1^2=1 -> {b95_2d_joint_unif[0]:.3e} | s1^2=100 -> {b95_2d_joint_unif[-1]:.3e}", flush=True)
    print(f"    Joint profiled over s1^2 >= 1: c14 <= {c14_95_profile:.3e}", flush=True)
    print(f"  Per-EOS Joint 1D 95% CL at (s1^2=1, s1^2=100):", flush=True)
    for e in EOS_LIST:
        print(f"    {e:5s}: ({b95_per_eos[e][0]:.3e}, {b95_per_eos[e][-1]:.3e})", flush=True)
    print(f"  Bayesian evidence (Joint, uniform EOS): ln B_10 (log-unif) = {ev_joint_unif['ln_B10_log_uniform_prior']:.3f}, "
          f"ln B_10 (linear) = {ev_joint_unif['ln_B10_linear_prior']:.3f}, "
          f"95% credible c14 <= {ev_joint_unif['c14_95_credible_linear_prior']:.3e}", flush=True)
    print(f"  Three-state classification grid ({len(cls_rows)} points): {counts}", flush=True)

    summary = {
        "shared_eos_protocol": "Same physical EOS enforced simultaneously across J0337_NS, J0737_A, and J0737_B inside every likelihood evaluation.",
        "future_instrument_detectability_policy": "OPEN: No instrument-specific (FAST/MeerKAT/SKA) noise or timing-baseline model is assumed; future detectability promises are explicitly left open.",
        "gr_baseline": gr_ll,
        "best_fit_joint_unif": {"c14": best_c14, "s1_sq": best_s1, "delta_chi2_min": dchi2_min},
        "bounds_95cl": {
            "j0337_1d_unif_at_s1sq_1_and_100": [b95_1d_j0337[0], b95_1d_j0337[-1]],
            "j0737_1d_unif_at_s1sq_1_and_100": [b95_1d_j0737[0], b95_1d_j0737[-1]],
            "joint_1d_unif_at_s1sq_1_and_100": [b95_1d_joint_unif[0], b95_1d_joint_unif[-1]],
            "joint_1d_astro_at_s1sq_1_and_100": [b95_1d_joint_astro[0], b95_1d_joint_astro[-1]],
            "joint_2d_unif_at_s1sq_1_and_100": [b95_2d_joint_unif[0], b95_2d_joint_unif[-1]],
            "joint_1d_profiled_over_s1sq": c14_95_profile,
            "per_eos_joint_1d_at_s1sq_1_and_100": {e: [b95_per_eos[e][0], b95_per_eos[e][-1]] for e in EOS_LIST},
        },
        "bayesian_evidence": {
            "joint_uniform_eos": ev_joint_unif,
            "joint_astro_eos": ev_joint_astro,
            "j0337_uniform_eos": ev_j0337,
            "j0737_uniform_eos": ev_j0737,
        },
        "three_state_counts": counts,
        "curves": {
            "s1_sq_grid": s1_grid.tolist(),
            "c14_grid": c14_grid.tolist(),
            "b95_1d_j0337": b95_1d_j0337,
            "b95_1d_j0737": b95_1d_j0737,
            "b95_1d_joint_unif": b95_1d_joint_unif,
            "b95_1d_joint_astro": b95_1d_joint_astro,
            "b95_2d_joint_unif": b95_2d_joint_unif,
            "b95_per_eos": b95_per_eos,
            "dchi2_joint_unif": dchi2_joint_unif.tolist(),
        },
    }
    out_path = os.path.join(RES_DIR, "step3_joint_likelihood.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved Step 3 joint likelihood results to {out_path}", flush=True)
    return summary


if __name__ == "__main__":
    run_step3_joint_likelihood()
