#!/usr/bin/env python3
"""
TAL T07 Third-Order Stellar-Sensitivity Quantification & 2PN EIH/SPA Impact Audit.

Computes directly from the verified SGR v3 v2 BVP solver:
  1. Exact fixed-baryon-mass (M_b) adiabatic third-order sensitivities entering T07
     in the O(eps^6) TAL worldline expansion ln m_A(phi_inf, ln gamma_A):
       - beta'_A  = d^3(ln m_A)/d(phi_inf)^3|_{M_b} = d^2(alpha_A)/d(phi_inf)^2|_{M_b}
       - kppg_A   = -(d^3 ln m_A / d phi_inf^2 d ln gamma_A)|_{M_b} = +(d^2 sigma_A / d phi_inf^2)|_{M_b}
       - kpgg_A   = +(d^3 ln m_A / d phi_inf d (ln gamma_A)^2)|_{M_b} = +(d sigma2_A / d phi_inf)|_{M_b}
     (evaluated for both sigma2_direct and on-shell sigma2_on_shell, with h vs h/2
      step-halving verification on both published polytropes and all 4 realistic EOSs at 1.40 M_sun).
  2. Equilibrium mass-sequence derivatives along phi_inf = 0:
       - d(beta_A)/d(ln M), d(kappa_A)/d(ln M), d(alpha_A)/d(ln M), d(s_A)/d(ln M)
     with h_M vs h_M/2 step-halving verification on all 6 canonical stars.
  3. Exact propagation of the computed T07 block (beta'_A, kppg_A, kpgg_A) into the
     2PN EIH conservative energy (Delta e_4), 2PN Kepler radius (Delta rho_2),
     2PN SPA degeneracy residual (R_4^{(x)}), and LVK (20 Hz -> f_ISCO) / ET-CE (5 Hz -> f_ISCO)
     band-integrated gravitational-wave phase shifts across 11 binaries.

Explicitly open blocks preserved without silent zeroing:
  - sigma_A^{(3)} = -(d^3 ln m_A / d (ln gamma_A)^3)|_{M_b} (O(v^6) 3rd-order boost BVP in T07)
  - T08 (O(c_i) 2PN nonlinear Einstein-aether bulk Fokker integrals)
  - R08-R10 (1PN/2PN EA and disformal non-dipole wave-zone radiation)
  - D09-D10 (1PN/2PN EA and disformal dipole wave-zone radiation)

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import json
import math
import multiprocessing
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import brentq

import tal_2pn_spa_core as spa
import tal_sgr_bvp_core as bvp

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "tal_t07_sensitivities_results.json"

EOS_NAMES = ("SLy4", "APR4", "MPA1", "H4")
CANONICAL_MASSES_MSUN = (1.27, 1.40, 1.46)

# Published SGR v3 v2 (10.5281/zenodo.25645001) & 2PN SPA regression targets
POLY_REF: Dict[str, Dict[str, float]] = {
    "G2_hc0.25": {
        "alpha": -0.0016367211569341459,
        "sigma": 2.2296223379852503e-6,
        "L4_on_shell": 3.464690384128465e-7,
        "sigma2_on_shell": -6.372269448623888e-6,
        "beta_A": -1.798711507617903e-6,
        "kappa_A": 1.8882194260828693e-3,
    },
    "G1p8_hc0.20": {
        "alpha": -0.0017056738371302763,
        "sigma": 1.955720009589308e-6,
        "L4_on_shell": 3.9306080979422073e-7,
        "sigma2_on_shell": -5.995124349617219e-6,
        "beta_A": -1.5503969770215087e-6,
        "kappa_A": 2.081069800518874e-3,
    },
}

SPA_POLY_REF: Dict[str, Dict[str, float]] = {
    "G2_hc0.25 + G2_hc0.25": {
        "R_4_x_linear": 1.1309558424425514e-3,
        "lvk_post_no15_rad": -9.923008e-4,
    },
    "G2_hc0.25 + G1p8_hc0.20": {
        "R_4_x_linear": 1.1073144722e-3,
        "lvk_post_no15_rad": 6.893646e-3,
    },
    "G1p8_hc0.20 + G1p8_hc0.20": {
        "R_4_x_linear": 1.1375732789e-3,
        "lvk_post_no15_rad": -9.811298e-4,
    },
}

# Stencil step-size configuration (calibrated for balanced truncation & roundoff error)
H_BP_COARSE = 0.16
H_BP_FINE = 0.08
H_K_COARSE = 2.0e-5
H_K_FINE = 1.0e-5
H_MASS_COARSE = 1.0e-2
H_MASS_FINE = 5.0e-3
H_BETA_MASS_FD = 1.0e-3
H_KAPPA_MASS_FD = 2.0e-5

# Convergence gate thresholds
THRESHOLDS = {
    "bp_step_halving_rel_max": 2.0e-2,
    "kppg_step_halving_rel_max": 1.0e-3,
    "kpgg_dir_step_halving_rel_max": 1.0e-3,
    "kpgg_on_step_halving_rel_max": 5.0e-3,
    "dbeta_dlnM_step_halving_rel_max": 1.0e-2,
    "dkappa_dlnM_step_halving_rel_max": 1.0e-2,
    "dalpha_dlnM_step_halving_rel_max": 1.0e-2,
    "ds_dlnM_step_halving_rel_max": 1.0e-2,
    "e4_t07_linear_vs_exact_rel_max": 1.0e-8,
}

_SHARED_EVALUATORS: Dict[str, Any] = {}


def _solve_boost_robust(
    bg: bvp.Background,
    ev: Dict[str, Any],
    n_quad: int = 800,
    rmax_mult: float = 600.0,
    return_sol: bool = True,
    is_polytrope: bool = False,
) -> Dict[str, Any]:
    """Solve boost BVP via collocation with graceful tolerance fallback."""
    tols = (1.0e-9, 1.0e-8, 5.0e-8) if is_polytrope else (1.0e-8, 5.0e-8)
    for tol in tols:
        try:
            return bvp.solve_boost_and_sigma2(
                bg, ev, rmax_mult=rmax_mult, tol=tol, n_quad=n_quad, method="collocation", return_sol=return_sol
            )
        except RuntimeError:
            continue
    return bvp.solve_boost_and_sigma2(
        bg, ev, rmax_mult=rmax_mult, tol=1.0e-9, n_quad=n_quad, method="shooting", return_sol=return_sol
    )


def _solve_psi2_robust(
    bg: bvp.Background,
    bc: Dict[str, Any],
    ev: Dict[str, Any],
) -> Dict[str, Any]:
    """Solve SGR Psi^(2) on-shell response with graceful eps_fd fallback near EOS knots."""
    last_err: Optional[Exception] = None
    for eps_fd in (1.0e-4, 2.0e-4, 5.0e-5, 3.0e-4):
        try:
            return bvp.solve_psi2_sgr(bg, bc, ev, eps_fd=eps_fd)
        except RuntimeError as exc:
            last_err = exc
            continue
    raise RuntimeError(f"solve_psi2_sgr failed for all eps_fd candidates: {last_err}")


def _find_hc_for_mass(
    eos: Any,
    target_msun: float,
    cp: bvp.Couplings,
    hc_lo: float,
    hc_hi: float,
) -> float:
    return float(
        brentq(
            lambda h: bvp.solve_phiinf_zero(eos, h, cp).m0 / bvp.GM_SUN_KM - target_msun,
            hc_lo,
            hc_hi,
            xtol=1.0e-11,
            rtol=1.0e-11,
        )
    )


def _rel_diff(a: float, b: float) -> float:
    denom = max(abs(a), abs(b), 1.0e-30)
    return abs(a - b) / denom


def _compute_beta_kappa_fast(
    bg: bvp.Background,
    ev: Dict[str, Any],
    n_quad: int = 800,
    is_polytrope: bool = False,
) -> Tuple[float, float, float, float]:
    """Fast central-difference (beta_A, kappa_A, alpha_A, s_A) at an equilibrium star."""
    eos = bg.eos
    cp = bg.cp
    Mb0 = bg.Mb

    bg_bp = bvp.solve_fixed_Mb_phiinf(eos, Mb0, +H_BETA_MASS_FD, cp, [bg.hc, bg.phic + H_BETA_MASS_FD])
    bg_bm = bvp.solve_fixed_Mb_phiinf(eos, Mb0, -H_BETA_MASS_FD, cp, [bg.hc, bg.phic - H_BETA_MASS_FD])
    beta_val = (bg_bp.alpha - bg_bm.alpha) / (2.0 * H_BETA_MASS_FD)

    bg_kp = bvp.solve_fixed_Mb_phiinf(eos, Mb0, +H_KAPPA_MASS_FD, cp, [bg.hc, bg.phic + H_KAPPA_MASS_FD])
    bg_km = bvp.solve_fixed_Mb_phiinf(eos, Mb0, -H_KAPPA_MASS_FD, cp, [bg.hc, bg.phic - H_KAPPA_MASS_FD])
    bc_kp = _solve_boost_robust(bg_kp, ev, n_quad=n_quad, return_sol=False, is_polytrope=is_polytrope)
    bc_km = _solve_boost_robust(bg_km, ev, n_quad=n_quad, return_sol=False, is_polytrope=is_polytrope)
    kappa_val = (bc_kp["sigma"] - bc_km["sigma"]) / (2.0 * H_KAPPA_MASS_FD)

    bc0 = _solve_boost_robust(bg, ev, n_quad=n_quad, return_sol=False, is_polytrope=is_polytrope)
    sig0 = float(bc0["sigma"])
    s_val = sig0 / (1.0 + sig0)
    return float(beta_val), float(kappa_val), float(bg.alpha), float(s_val)


def _solve_t07_for_star(task: Dict[str, Any]) -> Dict[str, Any]:
    """Compute base SGR v3 v2 state, exact fixed-M_b T07 sensitivities, and mass-sequence derivatives."""
    ev = _SHARED_EVALUATORS
    cp = bvp.Couplings()
    kind = task["kind"]
    is_poly = (kind == "polytrope")
    label = task["label"]
    n_quad = int(task.get("n_quad", 800))
    do_step_halving = bool(task.get("do_step_halving", True))

    if is_poly:
        eos = bvp.RelPolytrope(float(task["Gamma"]), float(task["K"]), str(task["eos_name"]))
        hc0 = float(task["hc"])
        bg0 = bvp.solve_phiinf_zero(eos, hc0, cp)
        hc_bracket_lo = hc0 * 0.80
        hc_bracket_hi = hc0 * 1.25
    else:
        eos = bvp.PiecewisePolytropeEOS.from_read2009(str(task["eos_name"]))
        target_msun = float(task["target_M_Msun"])
        hc_bracket_lo = float(task["hc_lo"])
        hc_bracket_hi = float(task["hc_hi"])
        hc0 = _find_hc_for_mass(eos, target_msun, cp, hc_bracket_lo, hc_bracket_hi)
        bg0 = bvp.solve_phiinf_zero(eos, hc0, cp)

    Mb0 = bg0.Mb
    m0_msun = bg0.m0 / bvp.GM_SUN_KM

    # --- 1) Base SGR v3 v2 state ---
    bc0 = _solve_boost_robust(bg0, ev, n_quad=n_quad, return_sol=True, is_polytrope=is_poly)
    psi0 = _solve_psi2_robust(bg0, bc0, ev)
    if is_poly:
        bk0 = bvp.extract_beta_kappa_two_routes(bg0, ev, boost_tol=1.0e-8)
        beta0 = float(bk0["beta_route1_direct"])
        kappa0 = float(bk0["kappa_route1_collocation"])
    else:
        beta0, kappa0, _, _ = _compute_beta_kappa_fast(bg0, ev, n_quad=n_quad, is_polytrope=False)

    sig0 = float(bc0["sigma"])
    alp0 = float(bg0.alpha)
    q0 = alp0 / (1.0 + sig0)
    s0 = sig0 / (1.0 + sig0)
    sig2_dir0 = float(bc0["sigma2_direct"])
    sig2_on0 = float(psi0["sigma2_on_shell"])

    def _d2_5pt(d: Dict[float, float], h: float) -> float:
        return (-d[-2.0 * h] + 16.0 * d[-h] - 30.0 * d[0.0] + 16.0 * d[h] - d[2.0 * h]) / (12.0 * h * h)

    def _d1_5pt(d: Dict[float, float], h: float) -> float:
        return (d[-2.0 * h] - 8.0 * d[-h] + 8.0 * d[h] - d[2.0 * h]) / (12.0 * h)

    def _d3_5pt(d: Dict[float, float], h: float) -> float:
        return (-d[-2.0 * h] + 2.0 * d[-h] - 2.0 * d[h] + d[2.0 * h]) / (2.0 * h**3)

    # --- 2) Exact fixed-M_b scalar 3rd-order sensitivity: beta'_A = d^2(alpha_A)/d(phi_inf)^2|_{M_b} ---
    bp_offsets = (
        (-2.0 * H_BP_COARSE, -H_BP_COARSE, -H_BP_FINE, H_BP_FINE, H_BP_COARSE, 2.0 * H_BP_COARSE)
        if do_step_halving
        else (-H_BP_FINE, H_BP_FINE)
    )
    bp_alpha: Dict[float, float] = {0.0: alp0}
    bp_lnm: Dict[float, float] = {0.0: math.log(bg0.m0)}
    bp_max_mb_err = 0.0
    for phi_t in bp_offsets:
        bg_k = bvp.solve_fixed_Mb_phiinf(eos, Mb0, phi_t, cp, [bg0.hc, bg0.phic + phi_t], rtol=1.0e-12)
        bp_alpha[phi_t] = float(bg_k.alpha)
        bp_lnm[phi_t] = math.log(float(bg_k.m0))
        bp_max_mb_err = max(bp_max_mb_err, abs(bg_k.Mb - Mb0) / Mb0)

    if do_step_halving:
        betap_coarse: Optional[float] = _d2_5pt(bp_alpha, H_BP_COARSE)
        betap_fine = _d2_5pt(bp_alpha, H_BP_FINE)
        betap_lnm_check: Optional[float] = _d3_5pt(bp_lnm, H_BP_COARSE)
        betap_step_halving_rel: Optional[float] = _rel_diff(betap_coarse, betap_fine)
        beta_from_bp_stencil_rel: Optional[float] = _rel_diff(beta0, _d1_5pt(bp_alpha, H_BP_FINE))
    else:
        betap_coarse = None
        betap_fine = (bp_alpha[H_BP_FINE] - 2.0 * bp_alpha[0.0] + bp_alpha[-H_BP_FINE]) / (H_BP_FINE**2)
        betap_lnm_check = None
        betap_step_halving_rel = None
        beta_from_bp_stencil_rel = _rel_diff(beta0, (bp_alpha[H_BP_FINE] - bp_alpha[-H_BP_FINE]) / (2.0 * H_BP_FINE))

    # --- 3) Exact fixed-M_b mixed 3rd-order sensitivities: kppg_A and kpgg_A ---
    k_offsets = (
        (-2.0 * H_K_COARSE, -H_K_COARSE, -H_K_FINE, H_K_FINE, H_K_COARSE, 2.0 * H_K_COARSE)
        if do_step_halving
        else (-H_K_FINE, H_K_FINE)
    )
    k_sig: Dict[float, float] = {0.0: sig0}
    k_s2dir: Dict[float, float] = {0.0: sig2_dir0}
    k_s2on: Dict[float, float] = {0.0: sig2_on0}
    k_max_mb_err = 0.0
    for phi_t in k_offsets:
        bg_k = bvp.solve_fixed_Mb_phiinf(eos, Mb0, phi_t, cp, [bg0.hc, bg0.phic + phi_t], rtol=3.0e-12)
        k_max_mb_err = max(k_max_mb_err, abs(bg_k.Mb - Mb0) / Mb0)
        need_psi2 = abs(phi_t) in (H_K_FINE, H_K_COARSE)
        bc_k = _solve_boost_robust(bg_k, ev, n_quad=n_quad, return_sol=need_psi2, is_polytrope=is_poly)
        k_sig[phi_t] = float(bc_k["sigma"])
        k_s2dir[phi_t] = float(bc_k["sigma2_direct"])
        if need_psi2:
            psi_k = _solve_psi2_robust(bg_k, bc_k, ev)
            k_s2on[phi_t] = float(psi_k["sigma2_on_shell"])

    if do_step_halving:
        kppg_coarse: Optional[float] = _d2_5pt(k_sig, H_K_COARSE)
        kppg_fine = _d2_5pt(k_sig, H_K_FINE)
        kppg_step_halving_rel: Optional[float] = _rel_diff(kppg_coarse, kppg_fine)

        kpgg_dir_coarse: Optional[float] = _d1_5pt(k_s2dir, H_K_COARSE)
        kpgg_dir_fine = _d1_5pt(k_s2dir, H_K_FINE)
        kpgg_dir_step_halving_rel: Optional[float] = _rel_diff(kpgg_dir_coarse, kpgg_dir_fine)

        kpgg_on_coarse: Optional[float] = (k_s2on[H_K_COARSE] - k_s2on[-H_K_COARSE]) / (2.0 * H_K_COARSE)
        kpgg_on_fine = (k_s2on[H_K_FINE] - k_s2on[-H_K_FINE]) / (2.0 * H_K_FINE)
        kpgg_on_best = (4.0 * kpgg_on_fine - kpgg_on_coarse) / 3.0
        kpgg_on_step_halving_rel: Optional[float] = _rel_diff(kpgg_on_coarse, kpgg_on_fine)
    else:
        kppg_coarse = None
        kppg_fine = (k_sig[H_K_FINE] - 2.0 * k_sig[0.0] + k_sig[-H_K_FINE]) / (H_K_FINE**2)
        kppg_step_halving_rel = None

        kpgg_dir_coarse = None
        kpgg_dir_fine = (k_s2dir[H_K_FINE] - k_s2dir[-H_K_FINE]) / (2.0 * H_K_FINE)
        kpgg_dir_step_halving_rel = None

        kpgg_on_coarse = None
        kpgg_on_fine = (k_s2on[H_K_FINE] - k_s2on[-H_K_FINE]) / (2.0 * H_K_FINE)
        kpgg_on_best = kpgg_on_fine
        kpgg_on_step_halving_rel = None

    # --- 4) Equilibrium mass-sequence derivatives along phi_inf = 0 ---
    m_offsets = (-H_MASS_COARSE, -H_MASS_FINE, H_MASS_FINE, H_MASS_COARSE) if do_step_halving else (-H_MASS_FINE, H_MASS_FINE)
    m_nodes: Dict[float, Tuple[float, float, float, float]] = {}
    for dlnm in m_offsets:
        m_t = m0_msun * math.exp(dlnm)
        lo_m = max(0.03, hc0 * (0.90 if dlnm < 0 else 0.995))
        hi_m = min(0.95, hc0 * (1.005 if dlnm < 0 else 1.12))
        f_lo = bvp.solve_phiinf_zero(eos, lo_m, cp).m0 / bvp.GM_SUN_KM - m_t
        f_hi = bvp.solve_phiinf_zero(eos, hi_m, cp).m0 / bvp.GM_SUN_KM - m_t
        if f_lo * f_hi > 0:
            lo_m, hi_m = hc_bracket_lo, hc_bracket_hi
        hc_m = _find_hc_for_mass(eos, m_t, cp, lo_m, hi_m)
        bg_m = bvp.solve_phiinf_zero(eos, hc_m, cp)
        m_nodes[dlnm] = _compute_beta_kappa_fast(bg_m, ev, n_quad=n_quad, is_polytrope=is_poly)

    def _mass_deriv(idx: int) -> Dict[str, Optional[float]]:
        df = (m_nodes[H_MASS_FINE][idx] - m_nodes[-H_MASS_FINE][idx]) / (2.0 * H_MASS_FINE)
        if do_step_halving:
            dc = (m_nodes[H_MASS_COARSE][idx] - m_nodes[-H_MASS_COARSE][idx]) / (2.0 * H_MASS_COARSE)
            drich = (4.0 * df - dc) / 3.0
            return {
                "coarse_h": float(dc),
                "fine_h_half": float(df),
                "richardson_5pt": float(drich),
                "step_halving_rel_diff": float(_rel_diff(dc, df)),
            }
        return {
            "coarse_h": None,
            "fine_h_half": float(df),
            "richardson_5pt": float(df),
            "step_halving_rel_diff": None,
        }

    dbeta_dlnM = _mass_deriv(0)
    dkappa_dlnM = _mass_deriv(1)
    dalpha_dlnM = _mass_deriv(2)
    ds_dlnM = _mass_deriv(3)

    # Polytropic regression check
    poly_reg_ok = True
    poly_reg_metrics: Optional[Dict[str, float]] = None
    if is_poly:
        ref = POLY_REF[label]
        reg_tol = 1.0e-7
        poly_reg_metrics = {
            "alpha_rel_err": abs(alp0 - ref["alpha"]) / abs(ref["alpha"]),
            "sigma_rel_err": abs(sig0 - ref["sigma"]) / abs(ref["sigma"]),
            "sigma2_on_shell_rel_err": abs(sig2_on0 - ref["sigma2_on_shell"]) / abs(ref["sigma2_on_shell"]),
            "beta_rel_err": abs(beta0 - ref["beta_A"]) / abs(ref["beta_A"]),
            "kappa_rel_err": abs(kappa0 - ref["kappa_A"]) / abs(ref["kappa_A"]),
        }
        poly_reg_ok = all(v < reg_tol for v in poly_reg_metrics.values())

    if do_step_halving:
        t07_conv_ok = bool(
            betap_step_halving_rel is not None and betap_step_halving_rel < THRESHOLDS["bp_step_halving_rel_max"]
            and kppg_step_halving_rel is not None and kppg_step_halving_rel < THRESHOLDS["kppg_step_halving_rel_max"]
            and kpgg_dir_step_halving_rel is not None and kpgg_dir_step_halving_rel < THRESHOLDS["kpgg_dir_step_halving_rel_max"]
            and kpgg_on_step_halving_rel is not None and kpgg_on_step_halving_rel < THRESHOLDS["kpgg_on_step_halving_rel_max"]
        )
        mass_conv_ok = bool(
            dbeta_dlnM["step_halving_rel_diff"] is not None and dbeta_dlnM["step_halving_rel_diff"] < THRESHOLDS["dbeta_dlnM_step_halving_rel_max"]
            and dkappa_dlnM["step_halving_rel_diff"] is not None and dkappa_dlnM["step_halving_rel_diff"] < THRESHOLDS["dkappa_dlnM_step_halving_rel_max"]
            and dalpha_dlnM["step_halving_rel_diff"] is not None and dalpha_dlnM["step_halving_rel_diff"] < THRESHOLDS["dalpha_dlnM_step_halving_rel_max"]
            and ds_dlnM["step_halving_rel_diff"] is not None and ds_dlnM["step_halving_rel_diff"] < THRESHOLDS["ds_dlnM_step_halving_rel_max"]
        )
    else:
        t07_conv_ok = bool(math.isfinite(betap_fine) and math.isfinite(kppg_fine) and math.isfinite(kpgg_on_best))
        mass_conv_ok = bool(
            math.isfinite(dbeta_dlnM["fine_h_half"] or float("nan"))
            and math.isfinite(dkappa_dlnM["fine_h_half"] or float("nan"))
        )

    out = {
        "label": label,
        "kind": kind,
        "eos": str(task["eos_name"]),
        "step_halving_verified": do_step_halving,
        "hc": float(hc0),
        "M_Msun": float(m0_msun),
        "Mb_Msun": float(Mb0 / bvp.GM_SUN_KM),
        "R_km": float(bg0.R),
        "C": float(bg0.C),
        "base_sensitivities": {
            "alpha_A": alp0,
            "q_A": q0,
            "sigma_A": sig0,
            "s_A": s0,
            "sigma2_direct": sig2_dir0,
            "sigma2_on_shell": sig2_on0,
            "beta_A": beta0,
            "kappa_A": kappa0,
        },
        "t07_fixed_Mb_third_order": {
            "betap_A": float(betap_fine),
            "betap_A_coarse_h0p16": float(betap_coarse) if betap_coarse is not None else None,
            "betap_A_fine_h0p08": float(betap_fine),
            "betap_A_lnm_route2_h0p16": float(betap_lnm_check) if betap_lnm_check is not None else None,
            "betap_A_step_halving_rel_diff": float(betap_step_halving_rel) if betap_step_halving_rel is not None else None,
            "beta_from_bp_stencil_rel_diff": float(beta_from_bp_stencil_rel) if beta_from_bp_stencil_rel is not None else None,
            "kppg_A": float(kppg_fine),
            "kppg_A_coarse_h2e5": float(kppg_coarse) if kppg_coarse is not None else None,
            "kppg_A_fine_h1e5": float(kppg_fine),
            "kppg_A_step_halving_rel_diff": float(kppg_step_halving_rel) if kppg_step_halving_rel is not None else None,
            "kpgg_A_direct": float(kpgg_dir_fine),
            "kpgg_A_direct_coarse_h2e5": float(kpgg_dir_coarse) if kpgg_dir_coarse is not None else None,
            "kpgg_A_direct_fine_h1e5": float(kpgg_dir_fine),
            "kpgg_A_direct_step_halving_rel_diff": float(kpgg_dir_step_halving_rel) if kpgg_dir_step_halving_rel is not None else None,
            "kpgg_A_on_shell": float(kpgg_on_best),
            "kpgg_A_on_shell_coarse_h2e5": float(kpgg_on_coarse) if kpgg_on_coarse is not None else None,
            "kpgg_A_on_shell_fine_h1e5": float(kpgg_on_fine),
            "kpgg_A_on_shell_step_halving_rel_diff": float(kpgg_on_step_halving_rel) if kpgg_on_step_halving_rel is not None else None,
            "sigma3_A_status": "open_O_v6_3rd_order_boost_BVP_not_derived",
            "max_fixed_Mb_rel_err": float(max(bp_max_mb_err, k_max_mb_err)),
            "passed": t07_conv_ok,
        },
        "mass_sequence_derivatives_phiinf_0": {
            "d_beta_d_lnM": dbeta_dlnM,
            "d_kappa_d_lnM": dkappa_dlnM,
            "d_alpha_d_lnM": dalpha_dlnM,
            "d_s_d_lnM": ds_dlnM,
            "passed": mass_conv_ok,
        },
        "polytrope_regression": poly_reg_metrics,
        "passed": bool(poly_reg_ok and t07_conv_ok and mass_conv_ok),
    }
    bvp.assert_all_finite(out, f"t07_{label}")
    return out


def _evaluate_binary_t07_impact(
    spa_calc: spa.TAL2PNSPACalculator,
    row1: Dict[str, Any],
    row2: Dict[str, Any],
    cp_dict: Dict[str, float],
    label: str,
) -> Dict[str, Any]:
    """Evaluate closed-sector 2PN EIH/SPA baseline and exact T07 propagation."""
    b1 = row1["base_sensitivities"]
    b2 = row2["base_sensitivities"]
    t1 = row1["t07_fixed_Mb_third_order"]
    t2 = row2["t07_fixed_Mb_third_order"]

    s1_closed = {
        "m0_Msun": row1["M_Msun"],
        "alpha": b1["alpha_A"],
        "sigma": b1["sigma_A"],
        "sigma2": b1["sigma2_on_shell"],
        "beta": b1["beta_A"],
        "kappa": b1["kappa_A"],
    }
    s2_closed = {
        "m0_Msun": row2["M_Msun"],
        "alpha": b2["alpha_A"],
        "sigma": b2["sigma_A"],
        "sigma2": b2["sigma2_on_shell"],
        "beta": b2["beta_A"],
        "kappa": b2["kappa_A"],
    }

    closed_res = spa_calc.evaluate_binary(s1_closed, s2_closed, cp_dict, label)

    G_v = float(cp_dict["G"])
    c1_v = float(cp_dict["c1"])
    c2_v = float(cp_dict["c2"])
    c14_v = float(cp_dict["c14"])
    cV_v = math.sqrt(c1_v / c14_v)
    cS_v = math.sqrt((2.0 - c14_v) * c2_v / ((2.0 + 3.0 * c2_v) * c14_v))

    m1_0, m2_0 = row1["M_Msun"], row2["M_Msun"]
    sig1, sig2 = b1["sigma_A"], b2["sigma_A"]
    sig2_1, sig2_2 = b1["sigma2_on_shell"], b2["sigma2_on_shell"]
    alp1, alp2 = b1["alpha_A"], b2["alpha_A"]
    be1, be2 = b1["beta_A"], b2["beta_A"]
    ka1, ka2 = b1["kappa_A"], b2["kappa_A"]

    bp1, bp2 = t1["betap_A"], t2["betap_A"]
    kppg1, kppg2 = t1["kppg_A"], t2["kppg_A"]
    kpgg1, kpgg2 = t1["kpgg_A_on_shell"], t2["kpgg_A_on_shell"]

    m1_I = m1_0 * (1.0 + sig1)
    m2_I = m2_0 * (1.0 + sig2)
    M_tot_0 = m1_0 + m2_0
    X1_v = m1_I / (m1_I + m2_I)
    X2_v = m2_I / (m1_I + m2_I)
    nu_v = X1_v * X2_v
    q1_v = alp1 / (1.0 + sig1)
    q2_v = alp2 / (1.0 + sig2)

    eih_closed_args = (
        G_v, c1_v, c2_v, c14_v, X2_v,
        sig1, sig2, sig2_1, sig2_2, 0.0, 0.0,
        q1_v, q2_v, be1, be2, 0.0, 0.0,
        ka1, ka2, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0,
    )
    eih_t07_args = (
        G_v, c1_v, c2_v, c14_v, X2_v,
        sig1, sig2, sig2_1, sig2_2, 0.0, 0.0,
        q1_v, q2_v, be1, be2, bp1, bp2,
        ka1, ka2, kppg1, kppg2, kpgg1, kpgg2,
        0.0, 0.0, 0.0,
    )
    eih_gr_args = (
        1.0, 1.0, 1.0, 0.0, X2_v,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0,
    )

    abs_cl = (X2_v,) + tuple(fn(*eih_closed_args) for fn in spa_calc.eih["f_abs_coeffs"])
    abs_t07 = (X2_v,) + tuple(fn(*eih_t07_args) for fn in spa_calc.eih["f_abs_coeffs"])
    abs_gr = (X2_v,) + tuple(fn(*eih_gr_args) for fn in spa_calc.eih["f_abs_coeffs"])

    e2_cl = spa_calc.eih["f_e2_abs"](*abs_cl)
    e4_cl = spa_calc.eih["f_e4_abs"](*abs_cl)
    rho1_cl = spa_calc.eih["f_rho1_abs"](*abs_cl)
    rho2_cl = spa_calc.eih["f_rho2_abs"](*abs_cl)

    e2_t07 = spa_calc.eih["f_e2_abs"](*abs_t07)
    e4_t07 = spa_calc.eih["f_e4_abs"](*abs_t07)
    rho1_t07 = spa_calc.eih["f_rho1_abs"](*abs_t07)
    rho2_t07 = spa_calc.eih["f_rho2_abs"](*abs_t07)
    rho2_gr = spa_calc.eih["f_rho2_abs"](*abs_gr)
    rho1_gr = -1.0 + nu_v / 3.0

    Delta_e4_exact = e4_t07 - e4_cl
    Delta_rho2_exact = rho2_t07 - rho2_cl

    de4_dbp1 = spa_calc.eih["f_de4_dbp1"](*eih_closed_args)
    de4_dbp2 = spa_calc.eih["f_de4_dbp2"](*eih_closed_args)
    de4_dkppg1 = spa_calc.eih["f_de4_dkppg1"](*eih_closed_args)
    de4_dkpgg1 = spa_calc.eih["f_de4_dkpgg1"](*eih_closed_args)
    eih_swap_args = (
        G_v, c1_v, c2_v, c14_v, X1_v,
        sig2, sig1, sig2_2, sig2_1, 0.0, 0.0,
        q2_v, q1_v, be2, be1, 0.0, 0.0,
        ka2, ka1, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0,
    )
    de4_dkppg2 = spa_calc.eih["f_de4_dkppg1"](*eih_swap_args)
    de4_dkpgg2 = spa_calc.eih["f_de4_dkpgg1"](*eih_swap_args)

    comp_e4_bp = de4_dbp1 * bp1 + de4_dbp2 * bp2
    comp_e4_kppg = de4_dkppg1 * kppg1 + de4_dkppg2 * kppg2
    comp_e4_kpgg = de4_dkpgg1 * kpgg1 + de4_dkpgg2 * kpgg2
    Delta_e4_linear = comp_e4_bp + comp_e4_kppg + comp_e4_kpgg
    e4_lin_vs_exact_rel = _rel_diff(Delta_e4_exact, Delta_e4_linear)

    nd_args = (
        G_v, c1_v, c2_v, c14_v, cV_v, cS_v, X2_v,
        sig1, sig2, sig2_1, sig2_2,
        q1_v, q2_v, be1, be2, ka1, ka2,
    )
    f0_tal = spa_calc.nd["f_f0"](*nd_args)
    hat_f2_tal = spa_calc.nd["f_hat_f2"](*nd_args)
    Delta_f0 = f0_tal - 1.0

    f3_gr = 4.0 * math.pi
    f4_gr = -44711.0 / 9072.0 + 9271.0 * nu_v / 504.0 + 65.0 * nu_v**2 / 18.0
    hat_f4_t07 = f4_gr + 4.0 * (rho2_t07 - rho2_gr) + 6.0 * (rho1_t07**2 - rho1_gr**2)

    dip_t07_args = (
        G_v, c1_v, c2_v, c14_v, cV_v, cS_v, X2_v,
        q1_v, q2_v, sig1, sig2, sig2_1, sig2_2, be1, be2, ka1, ka2, bp1, bp2,
        rho2_t07, rho2_gr,
    )
    d2_tal = (
        spa_calc.dip["f_d2_S"](*dip_t07_args)
        + spa_calc.dip["f_d2_EA_S1"](*dip_t07_args)
        + spa_calc.dip["f_d2_EA_S0"](*dip_t07_args)
    )
    d4_tot = (
        spa_calc.dip["f_d4_S_pure"](*dip_t07_args)
        + spa_calc.dip["f_d4_EA"](*dip_t07_args)
        + spa_calc.dip["f_d4_qd"](*dip_t07_args)
    )
    d5_tal = spa_calc.dip["f_d5"](*dip_t07_args)
    d6_t07 = spa_calc.dip["f_d6_ST_reg"](*dip_t07_args) + spa_calc.dip["f_d6_orb"](*dip_t07_args)

    p_t07_args = (e2_t07, e4_t07, f0_tal, hat_f2_tal, f3_gr, hat_f4_t07, d2_tal, d4_tot, d5_tal, d6_t07)
    phi_m2_t07 = spa_calc.spa["phi_B1"][-2](*p_t07_args)
    phi0_t07 = spa_calc.spa["phi_B0"][0](*p_t07_args) + spa_calc.spa["phi_B1"][0](*p_t07_args)
    phi1_t07 = spa_calc.spa["phi_B1"][1](*p_t07_args)
    phi2_t07 = spa_calc.spa["phi_B0"][2](*p_t07_args) + spa_calc.spa["phi_B1"][2](*p_t07_args)
    phi3_t07 = spa_calc.spa["phi_B0"][3](*p_t07_args) + spa_calc.spa["phi_B1"][3](*p_t07_args)
    phi4_t07 = spa_calc.spa["phi_B0"][4](*p_t07_args) + spa_calc.spa["phi_B1"][4](*p_t07_args)

    phi0_gr = 1.0
    phi2_gr = 3715.0 / 756.0 + 55.0 * nu_v / 9.0
    phi3_gr = -16.0 * math.pi
    phi4_gr = 15293365.0 / 508032.0 + 27145.0 * nu_v / 504.0 + 3085.0 * nu_v**2 / 72.0

    J_42_val = spa_calc.spa["J_42"](nu_v)
    J_32_val = spa_calc.spa["J_32"](nu_v)
    DPhi2_t07 = (phi2_t07 - phi2_gr) - (3.0 / 5.0) * phi2_gr * (phi0_t07 - phi0_gr) - (2.0 / 5.0) * phi2_gr * Delta_f0
    DPhi3_t07 = (phi3_t07 - phi3_gr) - (2.0 / 5.0) * phi3_gr * (phi0_t07 - phi0_gr) - (3.0 / 5.0) * phi3_gr * Delta_f0
    DPhi4_t07 = (phi4_t07 - phi4_gr) - (1.0 / 5.0) * phi4_gr * (phi0_t07 - phi0_gr) - (4.0 / 5.0) * phi4_gr * Delta_f0

    R_4_closed = float(closed_res["degeneracy_audit_closed_sector_conditional"]["R_4_x_linear"])
    R_4_t07_full = float(DPhi4_t07 - J_42_val * DPhi2_t07)
    R_3_t07_full = float(DPhi3_t07 - J_32_val * DPhi2_t07)

    Delta_R4_t07_e4_only = 30.0 * Delta_e4_exact
    Delta_R4_t07_rho2_orb = -40.0 * Delta_rho2_exact
    Delta_R4_t07_full = R_4_t07_full - R_4_closed

    frac_R4_e4_only = abs(Delta_R4_t07_e4_only) / abs(R_4_closed)
    frac_R4_full = abs(Delta_R4_t07_full) / abs(R_4_closed)

    f_isco = 1.0 / (6.0**1.5 * math.pi * M_tot_0 * spa.T_SUN_SEC)
    x_isco = 1.0 / 6.0
    bands_out: Dict[str, Any] = {}
    for bname, f_low in (("lvk_20Hz", 20.0), ("et_ce_5Hz", 5.0)):
        x_low = (math.pi * M_tot_0 * spa.T_SUN_SEC * f_low) ** (2.0 / 3.0)

        def dpsi(coeff: float, k_half: int) -> float:
            p = (k_half - 5) / 2.0
            return (3.0 / (128.0 * nu_v)) * coeff * (x_isco**p - x_low**p)

        cl_post = closed_res["band_phase_shifts_closed_sector_conditional"][bname]["post_Mc_nu_absorption"]
        dpsi_t07_2pn_e4 = dpsi(Delta_R4_t07_e4_only, 4)
        dpsi_t07_2pn_full = dpsi(Delta_R4_t07_full, 4)

        post_t07_no15 = dpsi(phi_m2_t07, -2) + dpsi(phi1_t07, 1) + dpsi(R_4_t07_full, 4)
        post_t07_w15 = post_t07_no15 + dpsi(R_3_t07_full, 3)

        cl_no15 = float(cl_post["sum_without_1p5PN_rad"])
        cl_w15 = float(cl_post["sum_with_1p5PN_induced_rad"])

        bands_out[bname] = {
            "f_low_Hz": f_low,
            "f_ISCO_Hz": float(f_isco),
            "closed_post_without_1p5PN_rad": cl_no15,
            "closed_post_with_1p5PN_rad": cl_w15,
            "t07_post_without_1p5PN_rad": float(post_t07_no15),
            "t07_post_with_1p5PN_rad": float(post_t07_w15),
            "Delta_psi_T07_e4_only_rad": float(dpsi_t07_2pn_e4),
            "Delta_psi_T07_full_rad": float(post_t07_no15 - cl_no15),
            "abs_Delta_psi_T07_over_closed_no15": float(abs(post_t07_no15 - cl_no15) / abs(cl_no15)),
            "abs_Delta_psi_T07_over_closed_w15": float(abs(post_t07_w15 - cl_w15) / abs(cl_w15)),
            "Delta_psi_T07_2PN_only_rad": float(dpsi_t07_2pn_full),
        }

    is_sym = bool(closed_res["is_symmetric_binary"])
    sym_ok = bool(abs(phi_m2_t07) == 0.0 and abs(phi1_t07) == 0.0) if is_sym else True

    passed = bool(
        e4_lin_vs_exact_rel < THRESHOLDS["e4_t07_linear_vs_exact_rel_max"]
        and abs(e2_t07 - e2_cl) < 1.0e-14
        and abs(rho1_t07 - rho1_cl) < 1.0e-14
        and sym_ok
    )

    out = {
        "binary": label,
        "star1": row1["label"],
        "star2": row2["label"],
        "eos": row1["eos"] if row1["eos"] == row2["eos"] else f"{row1['eos']}+{row2['eos']}",
        "is_symmetric_binary": is_sym,
        "m1_Msun": m1_0,
        "m2_Msun": m2_0,
        "nu": nu_v,
        "eih_2pn_t07_impact": {
            "e4_closed": float(e4_cl),
            "e4_with_T07": float(e4_t07),
            "Delta_e4_T07_exact": float(Delta_e4_exact),
            "Delta_e4_T07_linear": float(Delta_e4_linear),
            "Delta_e4_linear_vs_exact_rel_err": float(e4_lin_vs_exact_rel),
            "Delta_e4_from_betap": float(comp_e4_bp),
            "Delta_e4_from_kppg": float(comp_e4_kppg),
            "Delta_e4_from_kpgg": float(comp_e4_kpgg),
            "Delta_rho2_T07_exact": float(Delta_rho2_exact),
        },
        "spa_2pn_t07_impact": {
            "R_4_closed": R_4_closed,
            "R_4_with_T07_full": R_4_t07_full,
            "Delta_R4_T07_e4_only": float(Delta_R4_t07_e4_only),
            "Delta_R4_T07_rho2_orb": float(Delta_R4_t07_rho2_orb),
            "Delta_R4_T07_full": float(Delta_R4_t07_full),
            "Delta_R4_from_betap": float(30.0 * comp_e4_bp),
            "Delta_R4_from_kppg": float(30.0 * comp_e4_kppg),
            "Delta_R4_from_kpgg": float(30.0 * comp_e4_kpgg),
            "abs_Delta_R4_e4_over_R4_closed": float(frac_R4_e4_only),
            "abs_Delta_R4_full_over_R4_closed": float(frac_R4_full),
        },
        "band_phase_shifts": bands_out,
        "remaining_open_blocks": {
            "sigma3_A_dR4_sensitivities": {
                "dR4_dsigma3_1": float(30.0 * spa_calc.eih["f_de4_dsig3_1"](*eih_closed_args)),
                "dR4_dsigma3_2": float(30.0 * spa_calc.eih["f_de4_dsig3_2"](*eih_closed_args)),
            },
            "T08_R08_R10_D09_D10_status": "open_unclosed_4D_bulk_and_wave_zone_terms",
            "open_sensitivities_summary": {
                "Delta_c2_ae_bulk_dR4": -60.0,
                "Delta_f4_rad_open_dR4": -10.0,
                "Delta_f2_T_ae_bulk_dR4": float(
                    closed_res["open_parameter_sensitivities"]["Delta_f2_T_ae_bulk"]["d_R4_x"]
                ),
            },
        },
        "passed": passed,
    }
    bvp.assert_all_finite(out, f"binary_{label}")
    return out


def _bracket_realistic_eos_masses() -> Dict[str, Dict[float, Tuple[float, float]]]:
    cp_gr = bvp.Couplings(alphaY=0.0, c1=0.0, c2=0.0, c14=0.0, c13=0.0)
    brackets: Dict[str, Dict[float, Tuple[float, float]]] = {}
    for name in EOS_NAMES:
        eos = bvp.PiecewisePolytropeEOS.from_read2009(name)
        hcs = np.linspace(0.06, 0.90, 45)
        ms = [bvp.Background(eos, float(h), 0.0, cp_gr).m0 / bvp.GM_SUN_KM for h in hcs]
        idx_max = int(np.argmax(ms))
        eos_b: Dict[float, Tuple[float, float]] = {}
        for tm in CANONICAL_MASSES_MSUN:
            found = None
            for j in range(idx_max):
                if ms[j] <= tm <= ms[j + 1]:
                    found = (max(0.04, float(hcs[j]) * 0.97), min(float(hcs[idx_max]), float(hcs[j + 1]) * 1.03))
                    break
            if found is None:
                raise RuntimeError(f"Could not bracket M={tm} Msun for {name}")
            eos_b[tm] = found
        brackets[name] = eos_b
    return brackets


def run_pipeline(out_json: Path = OUT_JSON, max_workers: int = 8) -> Dict[str, Any]:
    t0 = time.perf_counter()

    _, sg_ev = bvp.run_gate1_symbolic()
    _, sgr_ev = bvp.build_symbolic_sgr(sg_ev)
    _SHARED_EVALUATORS.clear()
    _SHARED_EVALUATORS.update(sg_ev)
    _SHARED_EVALUATORS.update(sgr_ev)

    spa_calc = spa.TAL2PNSPACalculator()
    cp = bvp.Couplings()
    cp_dict = cp.as_dict()
    brackets = _bracket_realistic_eos_masses()

    tasks: List[Dict[str, Any]] = [
        {"kind": "polytrope", "label": "G2_hc0.25", "eos_name": "Poly_Gamma2_K100", "Gamma": 2.0, "K": 100.0, "hc": 0.25, "n_quad": 800, "do_step_halving": True},
        {"kind": "polytrope", "label": "G1p8_hc0.20", "eos_name": "Poly_Gamma1p8_K30", "Gamma": 1.8, "K": 30.0, "hc": 0.20, "n_quad": 800, "do_step_halving": True},
    ]
    for eos_name in EOS_NAMES:
        for tm in CANONICAL_MASSES_MSUN:
            lo, hi = brackets[eos_name][tm]
            tasks.append({
                "kind": "realistic_eos",
                "label": f"{eos_name}_M{tm:.2f}",
                "eos_name": eos_name,
                "target_M_Msun": tm,
                "hc_lo": lo,
                "hc_hi": hi,
                "n_quad": 800,
                "do_step_halving": (abs(tm - 1.40) < 1.0e-9),
            })

    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=max_workers, mp_context=ctx) as ex:
        futs = [ex.submit(_solve_t07_for_star, t) for t in tasks]
        star_rows = [f.result() for f in futs]

    by_lbl = {r["label"]: r for r in star_rows}
    sh_rows = [r for r in star_rows if r["step_halving_verified"]]

    # Gate 1: Polytropic regression
    poly_stars_ok = all(by_lbl[k]["passed"] for k in ("G2_hc0.25", "G1p8_hc0.20"))
    spa_poly_reg: List[Dict[str, Any]] = []
    for k1, k2 in (("G2_hc0.25", "G2_hc0.25"), ("G2_hc0.25", "G1p8_hc0.20"), ("G1p8_hc0.20", "G1p8_hc0.20")):
        blbl = f"{k1} + {k2}"
        ev_b = _evaluate_binary_t07_impact(spa_calc, by_lbl[k1], by_lbl[k2], cp_dict, blbl)
        ref = SPA_POLY_REF[blbl]
        r4_err = abs(ev_b["spa_2pn_t07_impact"]["R_4_closed"] - ref["R_4_x_linear"]) / abs(ref["R_4_x_linear"])
        psi_err = abs(
            ev_b["band_phase_shifts"]["lvk_20Hz"]["closed_post_without_1p5PN_rad"] - ref["lvk_post_no15_rad"]
        ) / abs(ref["lvk_post_no15_rad"])
        spa_poly_reg.append({
            "binary": blbl,
            "R_4_closed_rel_err": float(r4_err),
            "lvk_post_no15_rel_err": float(psi_err),
            "passed": bool(r4_err < 1.0e-8 and psi_err < 1.0e-5),
        })
    gate1_ok = bool(poly_stars_ok and all(x["passed"] for x in spa_poly_reg))

    # Gate 2 & 3: Step-halving convergence across all 6 canonical stars + finite checks on all 14
    gate2_ok = bool(len(sh_rows) == 6 and len(star_rows) == 14 and all(r["t07_fixed_Mb_third_order"]["passed"] for r in star_rows))
    gate3_ok = bool(len(sh_rows) == 6 and len(star_rows) == 14 and all(r["mass_sequence_derivatives_phiinf_0"]["passed"] for r in star_rows))

    # Gate 4: 11 binaries
    binary_specs: List[Tuple[str, str, str]] = [
        ("G2_hc0.25", "G2_hc0.25", "G2 + G2"),
        ("G2_hc0.25", "G1p8_hc0.20", "G2 + G1p8"),
        ("G1p8_hc0.20", "G1p8_hc0.20", "G1p8 + G1p8"),
    ]
    for eos_name in EOS_NAMES:
        binary_specs.append((f"{eos_name}_M1.46", f"{eos_name}_M1.27", f"{eos_name}_GW170817_1.46+1.27"))
        binary_specs.append((f"{eos_name}_M1.40", f"{eos_name}_M1.40", f"{eos_name}_Sym_1.40+1.40"))

    binary_rows = [
        _evaluate_binary_t07_impact(spa_calc, by_lbl[k1], by_lbl[k2], cp_dict, blbl)
        for (k1, k2, blbl) in binary_specs
    ]
    gate4_ok = bool(len(binary_rows) == 11 and all(b["passed"] for b in binary_rows))

    max_step_halving = {
        "step_halving_verified_star_count": len(sh_rows),
        "total_star_count": len(star_rows),
        "max_betap_step_halving_rel_diff": float(max(r["t07_fixed_Mb_third_order"]["betap_A_step_halving_rel_diff"] for r in sh_rows)),
        "max_kppg_step_halving_rel_diff": float(max(r["t07_fixed_Mb_third_order"]["kppg_A_step_halving_rel_diff"] for r in sh_rows)),
        "max_kpgg_dir_step_halving_rel_diff": float(max(r["t07_fixed_Mb_third_order"]["kpgg_A_direct_step_halving_rel_diff"] for r in sh_rows)),
        "max_kpgg_on_step_halving_rel_diff": float(max(r["t07_fixed_Mb_third_order"]["kpgg_A_on_shell_step_halving_rel_diff"] for r in sh_rows)),
        "max_dbeta_dlnM_step_halving_rel_diff": float(max(r["mass_sequence_derivatives_phiinf_0"]["d_beta_d_lnM"]["step_halving_rel_diff"] for r in sh_rows)),
        "max_dkappa_dlnM_step_halving_rel_diff": float(max(r["mass_sequence_derivatives_phiinf_0"]["d_kappa_d_lnM"]["step_halving_rel_diff"] for r in sh_rows)),
        "max_e4_lin_vs_exact_rel_err": float(max(b["eih_2pn_t07_impact"]["Delta_e4_linear_vs_exact_rel_err"] for b in binary_rows)),
    }

    gates = {
        "G1_polytrope_sgr_v3_v2_and_spa_regression": gate1_ok,
        "G2_t07_fixed_Mb_step_halving_canonical_and_14_stars": gate2_ok,
        "G3_mass_sequence_step_halving_canonical_and_14_stars": gate3_ok,
        "G4_t07_eih_spa_exact_propagation_11_binaries": gate4_ok,
        "G5_all_stars_and_binaries_passed": bool(all(r["passed"] for r in star_rows) and all(b["passed"] for b in binary_rows)),
    }
    all_passed = all(gates.values())

    payload = {
        "module": "TAL_T07_harmadrendu_erzekenyseg_2026-12-26",
        "license": "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        "couplings": cp_dict,
        "stencil_config": {
            "h_bp_coarse": H_BP_COARSE,
            "h_bp_fine": H_BP_FINE,
            "h_k_coarse": H_K_COARSE,
            "h_k_fine": H_K_FINE,
            "h_mass_coarse": H_MASS_COARSE,
            "h_mass_fine": H_MASS_FINE,
            "step_halving_stars": [r["label"] for r in sh_rows],
        },
        "thresholds": THRESHOLDS,
        "definitions": {
            "betap_A": "d^3(ln m_A)/d(phi_inf)^3|_{M_b} = d^2(alpha_A)/d(phi_inf)^2|_{M_b}",
            "kppg_A": "-(d^3 ln m_A / d phi_inf^2 d ln gamma_A)|_{M_b} = +(d^2 sigma_A / d phi_inf^2)|_{M_b}",
            "kpgg_A": "+(d^3 ln m_A / d phi_inf d (ln gamma_A)^2)|_{M_b} = +(d sigma2_A / d phi_inf)|_{M_b}",
            "sigma3_A": "-(d^3 ln m_A / d (ln gamma_A)^3)|_{M_b} [OPEN: requires O(v^6) 3rd-order boost BVP]",
            "d_beta_d_lnM": "d(beta_A)/d(ln M)|_{phi_inf=0} [equilibrium mass-sequence derivative]",
            "d_kappa_d_lnM": "d(kappa_A)/d(ln M)|_{phi_inf=0} [equilibrium mass-sequence derivative]",
        },
        "honest_scope_note": (
            "Directly computed from the verified SGR v3 v2 BVP at fixed M_b: beta'_A, kppg_A, kpgg_A "
            "(plus equilibrium mass-sequence derivatives d(beta_A)/d(ln M), d(kappa_A)/d(ln M)). "
            "Explicitly still open: sigma_A^{(3)} (O(v^6) 3rd-order boost BVP in T07), "
            "T08 (2PN nonlinear Einstein-aether bulk Fokker integrals), R08-R10, and D09-D10."
        ),
        "gates": gates,
        "all_passed": all_passed,
        "polytrope_spa_regression": spa_poly_reg,
        "max_step_halving_diagnostics": max_step_halving,
        "stars": star_rows,
        "binaries": binary_rows,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }

    bvp.assert_all_finite(payload, "t07_payload")
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload



def main(out_json: Path = OUT_JSON) -> int:
    try:
        res = run_pipeline(out_json=out_json)
    except Exception as exc:
        err_payload = {
            "module": "TAL_T07_harmadrendu_erzekenyseg_2026-12-26",
            "license": "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "all_passed": False,
            "error": f"{type(exc).__name__}: {exc}",
            "traceback": traceback.format_exc(),
            "gates": {},
        }
        out_json.write_text(json.dumps(err_payload, indent=2) + "\n", encoding="utf-8")
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1
    print(f"all_passed={res['all_passed']} elapsed={res['elapsed_sec']}s gates={res['gates']}")
    print("max_step_halving:", json.dumps(res["max_step_halving_diagnostics"], indent=2))
    return 0 if res["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
