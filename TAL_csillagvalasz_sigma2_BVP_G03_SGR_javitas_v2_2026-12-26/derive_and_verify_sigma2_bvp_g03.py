#!/usr/bin/env python3
"""
TAL Stellar Response sigma_A^(2) BVP + (beta_A, kappa_A) / G03 + SGR v3 Multi-Star Revision
===========================================================================================
Self-contained symbolic + numerical verification script integrating the accepted SGR v3
R1-R3 / SGR01-SGR04 physics and diagnostics into the multi-star SG01-SG06 grid:
  - SG01/SG03: Unified Kaluza-Klein shift-eliminated curved-background action L_2^red[w, b]
               with exact rational 0 residual + exact finite-coupling R_w = R_b = 0 weak-field
               profiles on uniform and parabolic spheres.
  - SG02/SGR04: Single-source canonical fixed-current Brown quartic term
                +(1/8)*(1 - c_s^2)*(rho + P)*y^2 + independent direct thermodynamic FD check.
  - SGR01 (R1-R3): 13/13 exact rational symbolic checks (zero Float atoms):
      * R1: l=0 coupled Hessian with exact (E2 - (rho+P)/cs2) sign, exact dh^2 identity,
            on-shell pressure match, and Gamma=2 Brown/Routh witness;
      * R2: All 5 covariant l=2 metric sources, sourced S/U/K_sol_src, sourced Bianchi/Noether;
      * R3: Exact rational single-counted l=2 fluid-elimination contact C_h2 identity.
  - SGR02/SGR03: Coupled l=0 + sourced 4-field l=2 Psi_2 BVP with single-counted C_h2,
                 separate algebraic vs FD4 5-point profile-differentiated K-profile residual
                 diagnostics & gates, exterior scalar absolute residual, and live sector-sum
                 identities evaluated across EVERY star in the grid (8 main stars + scaling/
                 decoupling scans + benchmark convergence sweeps).
  - SG04/SG05/SG06: Single-source sigma^(2) evaluator compiled via strict parser from
                    formulas_exact["sigma2_from_L4_tot"], strict SR_01-SR_11 ledger schema,
                    23 built-in negative controls, and fail-safe JSON overwrite with empty
                    stderr and exit 1 on any error or gate failure.

License: CC BY-NC 4.0 International (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""



import json
import math
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

import numpy as np
import sympy as sp
from scipy.integrate import quad, simpson, solve_bvp, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.linalg import null_space
from scipy.optimize import brentq, root

PI = math.pi
GM_SUN_KM = 1.476625038050125

# Benchmark couplings (shared across TAL 1PN / stellar-response series)
BENCH_ALPHA_Y = 4.6993913360149166e-5
BENCH_C1 = 5.0e-6
BENCH_C2 = 4.00103200026e-6
BENCH_C14 = 4.0e-6
BENCH_C13 = 0.0

# G03 numerical acceptance thresholds (all strictly enforced, NaN/Inf rejected)
G03_THRESHOLDS: Dict[str, float] = {
    "collocation_max_ode_residual": 1.0e-8,
    "shooting_surface_match_residual": 1.0e-11,
    "shooting_pointwise_ode_defect": 1.0e-8,
    "max_bc_residual": 1.0e-11,
    "max_volume_mass_rel_residual": 1.0e-8,
    "max_scalar_gauss_abs_residual_km": 1.0e-10,
    "max_cross_method_rel_diff_sigma": 1.0e-5,
    "max_cross_method_rel_diff_sigma2_direct": 1.0e-5,
    "max_action_vs_gauss_sigma_rel_diff": 2.0e-4,
    "max_quad_grid_rel_err_sigma2_direct": 1.0e-6,
    "max_coll_tol_rel_err_sigma2_direct": 1.0e-6,
    "max_rmax_rel_spread_sigma": 1.0e-6,
    "max_rmax_rel_spread_sigma2_direct": 1.0e-5,
    "max_psi2_l0_scalar_form1_vs_form2_rel_diff": 1.0e-5,
    "max_psi2_l2_scalar_form1_vs_form2_rel_diff": 1.0e-5,
    "max_psi2_l2_metric_form1_vs_form2_rel_diff": 2.0e-2,
    "max_on_shell_sum_identity_rel_err": 1.0e-14,
    "max_fixed_Mb_rel_err": 1.0e-10,
    "max_first_law_rel_err": 1.0e-5,
    "max_route1_vs_route2_beta_rel_diff": 1.0e-4,
    "max_route1_vs_route2_kappa_rel_diff": 1.0e-4,
    "max_beta_stencil_rel_diff": 1.0e-4,
    "max_kappa_stencil_rel_diff": 1.0e-4,
    "max_linear_ratio_2a_hk_over_c2": 0.05,
}

# =============================================================================
# Strict exact-math parser (no floats, no implicit multiplication, no NaN/Inf)
# =============================================================================
ALLOWED_SYMBOLS = {
    "c1": sp.Symbol("c1", real=True),
    "c2": sp.Symbol("c2", real=True),
    "c14": sp.Symbol("c14", real=True),
    "sigma": sp.Symbol("sigma", real=True),
    "sigma1": sp.Symbol("sigma1", real=True),
    "sigma1_2": sp.Symbol("sigma1_2", real=True),
    "sigma_A": sp.Symbol("sigma_A", real=True),
    "sigma_A_2": sp.Symbol("sigma_A_2", real=True),
    "L4_tot": sp.Symbol("L4_tot", real=True),
    "L4_direct": sp.Symbol("L4_direct", real=True),
    "Delta_L4_Psi2": sp.Symbol("Delta_L4_Psi2", real=True),
    "m0": sp.Symbol("m0", positive=True),
    "X2": sp.Symbol("X2", real=True),
    "M": sp.Symbol("M", positive=True),
    "W1": sp.Symbol("W1", real=True),
    "B1": sp.Symbol("B1", real=True),
    "cs2": sp.Symbol("cs2", real=True),
    "rho": sp.Symbol("rho", real=True),
    "P": sp.Symbol("P", real=True),
}
ALLOWED_FUNCS = {"sqrt": sp.sqrt, "Rational": sp.Rational}
_BAD_FLOAT_RE = re.compile(r"(?<![A-Za-z_])(?:\d+\.\d*|\.\d+|\d+[eE][+-]?\d+)")
_IMPLICIT_MUL_RE = re.compile(r"(?:[A-Za-z0-9_]\s+\(|(?:\))\s+[A-Za-z0-9_(]|\d\s+[A-Za-z_])")
_ZERO_PAD_RE = re.compile(r"(?:^|[\s(+\-*/])0\s*[+\-]\s*(?=[A-Za-z0-9_(])")


def parse_exact_math_expr(expr_str: str) -> sp.Expr:
    if not isinstance(expr_str, str) or not expr_str.strip():
        raise ValueError("Empty or non-string math expression")
    s = expr_str.strip()
    if any(tok in s.lower() for tok in ("nan", "zoo", "inf", "oo")):
        raise ValueError(f"Non-finite token in expression: {s!r}")
    if _BAD_FLOAT_RE.search(s):
        raise ValueError(f"Floating-point literal disallowed: {s!r}")
    if _IMPLICIT_MUL_RE.search(s):
        raise ValueError(f"Implicit multiplication / prose disallowed: {s!r}")
    if _ZERO_PAD_RE.search(s):
        raise ValueError(f"Zero-padded expression disallowed: {s!r}")
    try:
        expr = sp.sympify(s, locals={**ALLOWED_SYMBOLS, **ALLOWED_FUNCS}, evaluate=True)
    except Exception as exc:
        raise ValueError(f"Parse error for {s!r}: {exc}") from exc
    if expr.has(sp.Float, sp.nan, sp.oo, -sp.oo, sp.zoo):
        raise ValueError(f"Parsed expression contains float or non-finite value: {s!r}")
    unknown = expr.free_symbols - set(ALLOWED_SYMBOLS.values())
    if unknown:
        raise ValueError(f"Unknown symbols {sorted(str(u) for u in unknown)} in {s!r}")
    return expr


def exact_rational_zero(diff_expr: sp.Expr) -> Tuple[bool, sp.Expr, sp.Expr]:
    num_e, den_e = sp.fraction(sp.together(sp.expand(diff_expr)))
    num_e = sp.expand(num_e)
    den_e = sp.expand(den_e)
    if den_e == 0:
        return False, num_e, den_e
    return (num_e == 0), num_e, den_e


def assert_all_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, bool):
        return
    if isinstance(obj, (int, np.integer)):
        return
    if isinstance(obj, (float, np.floating)):
        if not math.isfinite(float(obj)):
            raise FloatingPointError(f"Non-finite value {obj!r} at {path}")
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            assert_all_finite(v, f"{path}.{k}")
        return
    if isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            assert_all_finite(v, f"{path}[{i}]")
        return


def evaluate_g03_gates(metrics: Dict[str, float], thresholds: Dict[str, float] = G03_THRESHOLDS) -> Dict[str, Any]:
    assert_all_finite(metrics, "g03_metrics")
    checks: Dict[str, Any] = {}
    all_ok = True
    for key, lim in thresholds.items():
        if key not in metrics:
            raise ValueError(f"Missing G03 metric: {key}")
        val = float(metrics[key])
        if not math.isfinite(val):
            raise FloatingPointError(f"Non-finite G03 metric {key}={val!r}")
        ok = (val <= lim)
        checks[key] = {"value": val, "threshold": float(lim), "passed": bool(ok)}
        if not ok:
            all_ok = False
    return {"all_passed": bool(all_ok), "checks": checks}


# =============================================================================
# Shared symbolic boost ODE coefficients (used by Gate 1 AND numerical BVP)
# =============================================================================
def stable_log_coeffs_sym(c1, c2, c14, n, t, l, d):
    den = 2 * c1 * c2 - c2
    A = (
        -sp.Rational(1, 2) * c1 * c14 * l * n + 2 * c1 * c14 * n + c1 * c14 * t + sp.Rational(1, 2) * c1 * c2 * l * n
        + 2 * c1 * c2 * l - c1 * c2 * t + 4 * c1 * c2 - 2 * c1 * d**2 - 4 * c1 * d - 2 * c1
        + sp.Rational(1, 4) * c14 * l * n - c14 * n - sp.Rational(1, 2) * c14 * t - sp.Rational(1, 4) * c2 * l * n - c2 * l + sp.Rational(1, 2) * c2 * t - 2 * c2
    ) / den
    D = (
        sp.Rational(1, 2) * c1 * c14 * l * n - 2 * c1 * c14 * n - c1 * c14 * t + 4 * c1 * c2 * d
        - sp.Rational(1, 2) * c1 * c2 * l * n - 2 * c1 * c2 * l + c1 * c2 * t + 2 * c1 * d**2 + c1 * d * n
        + 2 * c1 * d + c1 * n - c14 * d * n - sp.Rational(1, 4) * c14 * l * n + sp.Rational(1, 2) * c14 * t - 2 * c2 * d
        + sp.Rational(1, 4) * c2 * l * n + c2 * l - sp.Rational(1, 2) * c2 * t
    ) / den
    B = sp.Rational(1, 2) * l - sp.Rational(1, 2) * n - 2
    C = (-4 * c1 * c2 * d - 4 * c1 * c2 - 2 * c1 * d - 2 * c1 + 2 * c2 * d + 2 * c2) / den
    E = (
        sp.Rational(1, 2) * c14 * l * n - sp.Rational(1, 2) * c14 * n**2 - 2 * c14 * n - c14 * t - 4 * c2 * d**2 - 8 * c2 * d - 4 * c2
        - sp.Rational(1, 4) * l * n + sp.Rational(1, 2) * l + sp.Rational(1, 2) * n**2 - sp.Rational(1, 2) * n + sp.Rational(1, 2) * t
        + (sp.Rational(1, 2) * c14**2 * n**2 - sp.Rational(1, 2) * c14 * n**2 + c14 * n + 2 * c2 * d**2 + 4 * c2 * d + 2 * c2) / c1
    )
    H = (
        -sp.Rational(1, 2) * c14 * l * n + sp.Rational(1, 2) * c14 * n**2 + 2 * c14 * n + c14 * t + 4 * c2 * d**2 - c2 * d * n
        + 4 * c2 * d - c2 * n - d * n + sp.Rational(1, 4) * l * n - sp.Rational(1, 2) * l - sp.Rational(1, 2) * n**2 - sp.Rational(1, 2) * n - sp.Rational(1, 2) * t
        + (-sp.Rational(1, 2) * c14**2 * n**2 + sp.Rational(1, 2) * c14 * d * n + sp.Rational(1, 2) * c14 * n**2 - sp.Rational(1, 2) * c14 * n
           - 2 * c2 * d**2 + sp.Rational(1, 2) * c2 * d * n - 2 * c2 * d + sp.Rational(1, 2) * c2 * n) / c1
    )
    J = -2 * c2 * d - 2 * c2 - d - 1 + (c2 * d + c2) / c1
    K = B
    return A, D, B, C, E, H, J, K


def stable_log_coeffs(c1, c2, c14, n, t, l, d):
    den = 2.0 * c1 * c2 - c2
    A = (
        -0.5 * c1 * c14 * l * n + 2.0 * c1 * c14 * n + c1 * c14 * t + 0.5 * c1 * c2 * l * n
        + 2.0 * c1 * c2 * l - c1 * c2 * t + 4.0 * c1 * c2 - 2.0 * c1 * d * d - 4.0 * c1 * d - 2.0 * c1
        + 0.25 * c14 * l * n - c14 * n - 0.5 * c14 * t - 0.25 * c2 * l * n - c2 * l + 0.5 * c2 * t - 2.0 * c2
    ) / den
    D = (
        0.5 * c1 * c14 * l * n - 2.0 * c1 * c14 * n - c1 * c14 * t + 4.0 * c1 * c2 * d
        - 0.5 * c1 * c2 * l * n - 2.0 * c1 * c2 * l + c1 * c2 * t + 2.0 * c1 * d * d + c1 * d * n
        + 2.0 * c1 * d + c1 * n - c14 * d * n - 0.25 * c14 * l * n + 0.5 * c14 * t - 2.0 * c2 * d
        + 0.25 * c2 * l * n + c2 * l - 0.5 * c2 * t
    ) / den
    B = 0.5 * l - 0.5 * n - 2.0
    C = (-4.0 * c1 * c2 * d - 4.0 * c1 * c2 - 2.0 * c1 * d - 2.0 * c1 + 2.0 * c2 * d + 2.0 * c2) / den
    E = (
        0.5 * c14 * l * n - 0.5 * c14 * n * n - 2.0 * c14 * n - c14 * t - 4.0 * c2 * d * d - 8.0 * c2 * d - 4.0 * c2
        - 0.25 * l * n + 0.5 * l + 0.5 * n * n - 0.5 * n + 0.5 * t
        + (0.5 * c14 * c14 * n * n - 0.5 * c14 * n * n + c14 * n + 2.0 * c2 * d * d + 4.0 * c2 * d + 2.0 * c2) / c1
    )
    H = (
        -0.5 * c14 * l * n + 0.5 * c14 * n * n + 2.0 * c14 * n + c14 * t + 4.0 * c2 * d * d - c2 * d * n
        + 4.0 * c2 * d - c2 * n - d * n + 0.25 * l * n - 0.5 * l - 0.5 * n * n - 0.5 * n - 0.5 * t
        + (-0.5 * c14 * c14 * n * n + 0.5 * c14 * d * n + 0.5 * c14 * n * n - 0.5 * c14 * n
           - 2.0 * c2 * d * d + 0.5 * c2 * d * n - 2.0 * c2 * d + 0.5 * c2 * n) / c1
    )
    J = -2.0 * c2 * d - 2.0 * c2 - d - 1.0 + (c2 * d + c2) / c1
    K = B
    return A, D, B, C, E, H, J, K


# =============================================================================
# GATE 1: Unified shift-eliminated action (SG01), Brown matter (SG02),
#         finite-coupling WF profiles on uniform & parabolic spheres (SG03),
#         and single-source symbolic evaluator compilation (SG04)
# =============================================================================


# Exact SGR v3 single-star G2_hc0.25 thresholds (34/34 unchanged from accepted SGR v3)
SGR_BENCH_THRESHOLDS: Dict[str, float] = {
    "sgr02_l0_coupled_vs_form1_rel_diff": 1.0e-4,
    "sgr02_l0_coupled_vs_form2_rel_diff": 2.0e-5,
    "sgr02_l0_fixed_Mb_max_rel_err": 1.0e-9,
    "sgr02_l0_schur_analytic_vs_num_rel_diff": 1.0e-3,
    "sgr02_l2_coupled_form1_vs_form2_rel_diff": 1.0e-5,
    "sgr02_l2_coupled_surface_match_res": 1.0e-14,
    "sgr02_l2_sourced_EL_H2_rel_res": 1.0e-10,
    "sgr02_l2_sourced_EL_K_rel_res": 5.0e-4,
    "sgr02_l2_sourced_dK_dr_vs_Kp_rel_res": 1.0e-3,
    "sgr02_l2_sourced_EL_H0_rel_res": 1.0e-3,
    "sgr02_l2_sourced_EL_dp_rel_res": 1.0e-3,
    "sgr02_l2_profile_fd4_EL_H0_rel_res": 1.0e-3,
    "sgr02_l2_profile_fd4_EL_K_rel_res": 5.0e-4,
    "sgr02_l2_profile_fd4_EL_H2_rel_res": 1.0e-4,
    "sgr02_l2_profile_fd4_form1_vs_form2_rel_diff": 1.0e-5,
    "sgr02_l2_fluid_contact_identity_rel_err": 1.0e-12,
    "sgr02_eps_fd_L4_on_shell_rel_diff": 1.0e-4,
    "sgr02_eps_fd_sigma2_on_shell_rel_diff": 1.0e-4,
    "sgr02_n_quad_L4_on_shell_rel_diff": 1.0e-4,
    "sgr02_n_quad_sigma2_on_shell_rel_diff": 1.0e-4,
    "sgr02_tol_L4_on_shell_rel_diff": 5.0e-5,
    "sgr02_tol_sigma2_on_shell_rel_diff": 5.0e-5,
    "sgr02_rmax_L4_on_shell_rel_diff": 1.0e-4,
    "sgr02_rmax_sigma2_on_shell_rel_diff": 1.0e-4,
    "sgr03_L4_direct_internal_sum_rel_err": 1.0e-13,
    "sgr03_Delta_L4_Psi2_ell_sum_rel_err": 1.0e-13,
    "sgr03_Delta_L4_Psi2_field_sum_rel_err": 1.0e-13,
    "sgr03_L4_on_shell_sum_rel_err": 1.0e-13,
    "sgr03_sigma2_on_shell_single_source_rel_err": 1.0e-13,
    "sgr03_sigma2_additive_identity_rel_err": 1.0e-13,
    "sgr04_brown_coeff_vs_direct_thermo_max_rel_err": 1.0e-6,
    "sgr04_L4_brown_num_vs_independent_thermo_rel_err": 1.0e-5,
    "boost_collocation_max_ode_residual": 1.0e-7,
    "boost_action_vs_gauss_rel_diff": 1.0e-4,
}

# Multi-star TAL+EA grid thresholds across all 7 TAL+EA stars (Gamma=2 C=0.045..0.207 + Gamma=1.8 C=0.117..0.162)
SGR_GRID_THRESHOLDS: Dict[str, float] = {
    "grid_l0_coupled_vs_form1_rel_diff": 1.0e-4,
    "grid_l0_coupled_vs_form2_rel_diff": 2.0e-5,
    "grid_l0_fixed_Mb_max_rel_err": 1.0e-9,
    "grid_l0_schur_analytic_vs_num_rel_diff": 2.0e-3,
    "grid_l2_coupled_form1_vs_form2_rel_diff": 2.5e-4,
    "grid_l2_coupled_surface_match_res": 1.0e-14,
    "grid_l2_sourced_EL_H2_rel_res": 1.0e-10,
    "grid_l2_sourced_EL_K_rel_res": 5.0e-4,
    "grid_l2_sourced_dK_dr_vs_Kp_rel_res": 1.0e-3,
    "grid_l2_sourced_EL_H0_rel_res": 1.0e-3,
    "grid_l2_sourced_EL_dp_rel_res": 1.0e-3,
    "grid_l2_profile_fd4_EL_H0_rel_res": 1.5e-3,
    "grid_l2_profile_fd4_EL_K_rel_res": 1.0e-3,
    "grid_l2_profile_fd4_EL_H2_rel_res": 1.0e-4,
    "grid_l2_profile_fd4_form1_vs_form2_rel_diff": 2.5e-4,
    "grid_l2_fluid_contact_identity_rel_err": 1.5e-11,
    "grid_sgr03_L4_direct_internal_sum_rel_err": 1.0e-13,
    "grid_sgr03_Delta_L4_Psi2_ell_sum_rel_err": 1.0e-13,
    "grid_sgr03_Delta_L4_Psi2_field_sum_rel_err": 1.0e-13,
    "grid_sgr03_L4_on_shell_sum_rel_err": 1.0e-13,
    "grid_sgr03_sigma2_on_shell_single_source_rel_err": 1.0e-13,
    "grid_sgr03_sigma2_additive_identity_rel_err": 1.0e-13,
    "grid_sgr04_brown_coeff_vs_direct_thermo_max_rel_err": 1.0e-6,
    "grid_sgr04_L4_brown_num_vs_independent_thermo_rel_err": 1.0e-5,
    "pure_ea_l0_schur_analytic_vs_num_rel_diff": 1.0e-3,
    "pure_ea_l2_coupled_form1_vs_form2_rel_diff": 1.0e-4,
    "pure_ea_l2_profile_fd4_EL_H0_rel_res": 1.0e-3,
    "pure_ea_l2_profile_fd4_EL_K_rel_res": 5.0e-4,
    "pure_ea_l2_profile_fd4_EL_H2_rel_res": 1.0e-4,
    "pure_ea_l2_fluid_contact_identity_rel_err": 1.0e-12,
    "pure_ea_sgr03_L4_on_shell_sum_rel_err": 1.0e-13,
    "pure_ea_sgr03_sigma2_on_shell_single_source_rel_err": 1.0e-13,
}

# Accepted SGR v3 single-star G2_hc0.25 reference (bit-for-bit regression gate)
SGR_V3_REF_G2 = {
    "L4_on_shell": 3.464690384128465e-7,
    "sigma2_on_shell": -6.372269448623888e-6,
    "C_h2": 2.6037331010392377e-16,
    "Delta_L4_Psi2_l0_total": 1.8914975248960502e-7,
    "Delta_L4_Psi2_l2_total": 1.772619454654561e-12,
}


def evaluate_sgr_gates(metrics: Dict[str, float], thresholds: Dict[str, float]) -> Dict[str, Any]:
    assert_all_finite(metrics, "sgr_metrics")
    checks: Dict[str, Any] = {}
    all_ok = True
    for name, lim in thresholds.items():
        if name not in metrics:
            checks[name] = {"value": None, "threshold": lim, "passed": False}
            all_ok = False
            continue
        val = float(metrics[name])
        ok = math.isfinite(val) and (val <= lim)
        checks[name] = {"value": val, "threshold": lim, "passed": bool(ok)}
        if not ok:
            all_ok = False
    return {
        "all_passed": bool(all_ok),
        "passed_count": int(sum(1 for c in checks.values() if c["passed"])),
        "total_count": int(len(checks)),
        "checks": checks,
    }


def run_gate1_symbolic() -> Tuple[Dict[str, Any], Dict[str, Any]]:
    r = sp.Symbol("r", positive=True)
    c1 = ALLOWED_SYMBOLS["c1"]
    c2 = ALLOWED_SYMBOLS["c2"]
    c14 = ALLOWED_SYMBOLS["c14"]
    c3 = -c1
    c4 = c14 - c1
    G_s = sp.Symbol("G_s", positive=True)
    eN, eL = sp.symbols("eN eL", positive=True)
    nup, lamp, wv, wp, bv, bp, Ap, Av, ct, st = sp.symbols("nup lamp wv wp bv bp Ap Av ct st", real=True)

    def p_add(A, B, max_p=4):
        out = dict(A)
        for k, val in B.items():
            if k <= max_p:
                nv = out.get(k, sp.Integer(0)) + val
                if nv != 0:
                    out[k] = nv
                elif k in out:
                    del out[k]
        return out

    def p_mul(A, B, max_p=4):
        out = {}
        for i, ai in A.items():
            for j, bj in B.items():
                if i + j <= max_p:
                    out[i + j] = out.get(i + j, sp.Integer(0)) + ai * bj
        return {k: val for k, val in out.items() if val != 0}

    def d_r(expr):
        return (
            sp.diff(expr, r) + sp.diff(expr, eN) * nup * eN + sp.diff(expr, eL) * lamp * eL
            + sp.diff(expr, wv) * wp + sp.diff(expr, bv) * bp + sp.diff(expr, Av) * Ap
        )

    def d_th(expr):
        return -st * sp.diff(expr, ct) + ct * sp.diff(expr, st)

    # Exact Kaluza-Klein metric with O(v) frame-dragging shift g_{0 th} = v * e^{2 nu} * A(r) * sin(th)
    g = [[{} for _ in range(4)] for _ in range(4)]
    g[0][0] = {0: -eN**2}
    g[0][2] = {1: eN**2 * Av * st}
    g[2][0] = {1: eN**2 * Av * st}
    g[1][1] = {0: eL**2}
    g[2][2] = {0: r**2, 2: -eN**2 * Av**2 * st**2}
    g[3][3] = {0: r**2 * st**2}

    ginv = [[{} for _ in range(4)] for _ in range(4)]
    ginv[0][0] = {0: -1 / eN**2, 2: Av**2 * st**2 / r**2}
    ginv[0][2] = {1: Av * st / r**2}
    ginv[2][0] = {1: Av * st / r**2}
    ginv[1][1] = {0: 1 / eL**2}
    ginv[2][2] = {0: 1 / r**2}
    ginv[3][3] = {0: 1 / (r**2 * st**2)}

    def dg_p(ii, jj, kk):
        if kk in (0, 3) or not g[ii][jj]:
            return {}
        fn = d_r if kk == 1 else d_th
        return {p: fn(val) for p, val in g[ii][jj].items() if fn(val) != 0}

    Gamma = [[[{} for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for mm in range(4):
        for ii in range(4):
            for jj in range(4):
                acc = {}
                for kk in range(4):
                    if not ginv[mm][kk]:
                        continue
                    t1 = p_add(p_add(dg_p(kk, ii, jj), dg_p(kk, jj, ii)), {p: -val for p, val in dg_p(ii, jj, kk).items()})
                    if t1:
                        acc = p_add(acc, p_mul(ginv[mm][kk], {p: sp.Rational(1, 2) * val for p, val in t1.items()}))
                Gamma[mm][ii][jj] = {p: sp.expand(val) for p, val in acc.items() if val != 0}

    S = wv**2 * ct**2 + bv**2 * st**2
    u_con = [
        {0: 1 / eN, 2: sp.Rational(1, 2) * S / eN - Av * bv * st**2 / r, 4: -sp.Rational(1, 8) * S**2 / eN},
        {1: -wv * ct / eL},
        {1: -bv * st / r},
        {},
    ]
    Du = [[{} for _ in range(4)] for _ in range(4)]
    for aa in range(4):
        for mm in range(4):
            acc = {}
            if aa == 1:
                acc = {p: d_r(val) for p, val in u_con[mm].items() if d_r(val) != 0}
            elif aa == 2:
                acc = {p: d_th(val) for p, val in u_con[mm].items() if d_th(val) != 0}
            for kk in range(4):
                if Gamma[mm][aa][kk] and u_con[kk]:
                    acc = p_add(acc, p_mul(Gamma[mm][aa][kk], u_con[kk]))
            Du[aa][mm] = {p: sp.expand(val) for p, val in acc.items() if val != 0}

    U = [[{} for _ in range(4)] for _ in range(4)]
    V = [[{} for _ in range(4)] for _ in range(4)]
    for b_i in range(4):
        for m_i in range(4):
            accU, accV = {}, {}
            for k_i in range(4):
                if ginv[b_i][k_i] and Du[k_i][m_i]:
                    accU = p_add(accU, p_mul(ginv[b_i][k_i], Du[k_i][m_i]))
                if g[m_i][k_i] and Du[b_i][k_i]:
                    accV = p_add(accV, p_mul(g[m_i][k_i], Du[b_i][k_i]))
            U[b_i][m_i] = {p: sp.expand(val) for p, val in accU.items() if val != 0}
            V[b_i][m_i] = {p: sp.expand(val) for p, val in accV.items() if val != 0}

    I1 = {2: sp.Integer(0), 4: sp.Integer(0)}
    I3 = {2: sp.Integer(0), 4: sp.Integer(0)}
    for b_i in range(4):
        for m_i in range(4):
            if U[b_i][m_i] and V[b_i][m_i]:
                pr = p_mul(U[b_i][m_i], V[b_i][m_i])
                for deg in (2, 4):
                    if deg in pr:
                        I1[deg] += pr[deg]
            if Du[b_i][m_i] and Du[m_i][b_i]:
                pr = p_mul(Du[b_i][m_i], Du[m_i][b_i])
                for deg in (2, 4):
                    if deg in pr:
                        I3[deg] += pr[deg]

    th_div = {}
    for aa in range(4):
        th_div = p_add(th_div, Du[aa][aa])
    th_div = {p: sp.expand(val) for p, val in th_div.items() if val != 0}
    I2_p = p_mul(th_div, th_div)
    I2 = {2: I2_p.get(2, sp.Integer(0)), 4: I2_p.get(4, sp.Integer(0))}

    a_con = []
    for mm in range(4):
        acc = {}
        for aa in range(4):
            if u_con[aa] and Du[aa][mm]:
                acc = p_add(acc, p_mul(u_con[aa], Du[aa][mm]))
        a_con.append({p: sp.expand(val) for p, val in acc.items() if val != 0})
    a_cov = []
    for mm in range(4):
        acc = {}
        for nn in range(4):
            if g[mm][nn] and a_con[nn]:
                acc = p_add(acc, p_mul(g[mm][nn], a_con[nn]))
        a_cov.append({p: sp.expand(val) for p, val in acc.items() if val != 0})
    I4 = {2: sp.Integer(0), 4: sp.Integer(0)}
    for mm in range(4):
        if a_con[mm] and a_cov[mm]:
            pr = p_mul(a_con[mm], a_cov[mm])
            for deg in (2, 4):
                if deg in pr:
                    I4[deg] += pr[deg]

    def int_th_P(expr, P_poly):
        p_st = sp.Poly(sp.expand(expr * P_poly), st)
        res = sum(coeff * (1 - ct**2)**(deg_st // 2) for (deg_st,), coeff in p_st.terms())
        p_ct = sp.Poly(sp.expand(res), ct)
        return sp.expand(sum(coeff * sp.Rational(2, deg_ct + 1) for (deg_ct,), coeff in p_ct.terms() if deg_ct % 2 == 0))

    # Signature (-,+,+,+) Einstein-Aether Lagrangian: -(c1*I1 + c2*I2 + c3*I3 - c4*I4)
    L2_ae_0 = sp.expand(eN * eL * r**2 * int_th_P(-(c1 * I1[2] + c2 * I2[2] + c3 * I3[2] - c4 * I4[2]), sp.Integer(1)))
    L4_ae_0 = sp.expand(eN * eL * r**2 * int_th_P(-(c1 * I1[4] + c2 * I2[4] + c3 * I3[4] - c4 * I4[4]), sp.Integer(1)))
    L2_full = sp.expand(sp.Rational(2, 3) * eN**3 * eL**(-1) * Ap**2 + L2_ae_0)

    # SG01 check 1: Shift A(r) is strictly cyclic at O(v^2) and O(v^4)
    shift_cyclic_L2 = (sp.diff(L2_full, Av) == 0)
    shift_cyclic_L4 = (sp.diff(L4_ae_0, Av) == 0)

    pL2 = sp.Poly(L2_full, Ap)
    Ap_sol = sp.factor(-pL2.nth(1) / (2 * pL2.nth(2)))
    Ap_num = sp.expand(Ap_sol * (2 * c1 - 1))
    L2_red_num = sp.expand(pL2.nth(0) * (2 * c1 - 1) + pL2.nth(1) * Ap_num + sp.Rational(1, 1) * sp.expand(pL2.nth(2) * Ap_num**2 / (2 * c1 - 1)))
    # Simpler exact algebraic form: pL2.nth(0) - pL2.nth(1)^2/(4*pL2.nth(2))
    L2_red_raw = sp.together(pL2.nth(0) - pL2.nth(1)**2 / (4 * pL2.nth(2)))
    L2_red = L2_red_raw / (8 * G_s)

    pL4 = sp.Poly(L4_ae_0, Ap)
    L4_red_num = sp.expand(pL4.nth(0) * (2 * c1 - 1)**2 + pL4.nth(1) * Ap_num * (2 * c1 - 1) + pL4.nth(2) * Ap_num**2)
    L4_red = L4_red_num / (8 * G_s * (2 * c1 - 1)**2)

    # P2 projection of L2 for l=2 Hinderer metric+fluid source
    P2 = sp.Rational(1, 2) * (3 * ct**2 - 1)
    L2_ae_2 = sp.expand(eN * eL * r**2 * int_th_P(-(c1 * I1[2] + c2 * I2[2] + c3 * I3[2] - c4 * I4[2]), P2))
    L2_EH_2 = sp.Rational(1, 2) * eN**3 * eL**(-1) * Ap**2 * (-sp.Rational(4, 15))
    pP2 = sp.Poly(sp.expand(L2_EH_2 + L2_ae_2), Ap)
    L2_P2 = sp.expand(pP2.nth(0) * (2 * c1 - 1)**2 + pP2.nth(1) * Ap_num * (2 * c1 - 1) + pP2.nth(2) * Ap_num**2) / (8 * G_s * (2 * c1 - 1)**2)

    # SG01 check 2: Exact symbolic curved-background Euler-Lagrange == stable_log_coeffs()
    nu_f = sp.Function("nu")(r)
    lam_f = sp.Function("lam")(r)
    w_f = sp.Function("w")(r)
    b_f = sp.Function("b")(r)
    L2_func = L2_red_raw.subs({
        eN: sp.exp(nu_f), eL: sp.exp(lam_f),
        nup: sp.diff(nu_f, r), lamp: sp.diff(lam_f, r),
        wv: w_f, wp: sp.diff(w_f, r), bv: b_f, bp: sp.diff(b_f, r),
    })
    EL_w = sp.diff(L2_func, w_f) - sp.diff(sp.diff(L2_func, sp.diff(w_f, r)), r)
    EL_b = sp.diff(L2_func, b_f) - sp.diff(sp.diff(L2_func, sp.diff(b_f, r)), r)
    wpp_f = sp.diff(w_f, r, 2)
    bpp_f = sp.diff(b_f, r, 2)
    sol_2nd = sp.solve([EL_w, EL_b], [wpp_f, bpp_f])

    n_s, t_s, l_s, d_s = sp.symbols("n_s t_s l_s d_s", real=True)
    subs_bg_f = {
        n_s: 2 * r * sp.diff(nu_f, r),
        t_s: 2 * r**2 * sp.diff(nu_f, r, 2),
        l_s: 2 * r * sp.diff(lam_f, r),
        d_s: sp.exp(lam_f) - 1,
    }
    A_c, D_c, B_c, C_c, E_c, H_c, J_c, K_c = [x.subs(subs_bg_f) for x in stable_log_coeffs_sym(c1, c2, c14, n_s, t_s, l_s, d_s)]
    wpp_code = (A_c * (w_f + b_f) + D_c * b_f + B_c * r * sp.diff(w_f, r) + C_c * r * sp.diff(b_f, r)) / r**2
    bpp_code = (E_c * (w_f + b_f) + H_c * w_f + J_c * r * sp.diff(w_f, r) + K_c * r * sp.diff(b_f, r)) / r**2
    curved_wpp_zero, _, _ = exact_rational_zero(sp.simplify(sol_2nd[wpp_f] - wpp_code))
    curved_bpp_zero, _, _ = exact_rational_zero(sp.simplify(sol_2nd[bpp_f] - bpp_code))

    # SG02: Exact fixed-current Brown matter quartic term from n_tilde/n_0 = sqrt(1 - y)
    y_sym = sp.Symbol("y_sym", real=True)
    rho_s, P_s, cs2_s = ALLOWED_SYMBOLS["rho"], ALLOWED_SYMBOLS["P"], ALLOWED_SYMBOLS["cs2"]
    dn_n0 = sp.series(sp.sqrt(1 - y_sym) - 1, y_sym, 0, 3).removeO()
    # -epsilon(n_tilde) = -rho - (rho+P)*(dn/n0) - (1/2)*(rho+P)*cs2*(dn/n0)^2
    L_brown_exp = sp.series(-rho_s - (rho_s + P_s) * dn_n0 - sp.Rational(1, 2) * (rho_s + P_s) * cs2_s * dn_n0**2, y_sym, 0, 3).removeO()
    brown_y1_coeff = sp.factor(L_brown_exp.coeff(y_sym, 1))
    brown_y2_coeff = sp.factor(L_brown_exp.coeff(y_sym, 2))
    brown_y2_expected = sp.Rational(1, 8) * (1 - cs2_s) * (rho_s + P_s)
    brown_sg02_zero, _, _ = exact_rational_zero(brown_y2_coeff - brown_y2_expected)

    # SG03: Exact finite-coupling R_w = R_b = 0 weak-field solutions on UNIFORM & PARABOLIC spheres
    eps_wf = sp.Symbol("eps_wf", positive=True)

    def wf_el_residuals(w1_expr, b1_expr, bg_s):
        A, D, B, C, E, H, J, K = [x.subs(bg_s) for x in stable_log_coeffs_sym(c1, c2, c14, n_s, t_s, l_s, d_s)]
        ww, bb = 1 + eps_wf * w1_expr, -1 + eps_wf * b1_expr
        wp_e, wpp_e = sp.diff(ww, r), sp.diff(ww, r, 2)
        bp_e, bpp_e = sp.diff(bb, r), sp.diff(bb, r, 2)
        Rw = sp.series(r**2 * wpp_e - (A * (ww + bb) + D * bb + B * r * wp_e + C * r * bp_e), eps_wf, 0, 2).removeO().coeff(eps_wf, 1)
        Rb = sp.series(r**2 * bpp_e - (E * (ww + bb) + H * ww + J * r * wp_e + K * r * bp_e), eps_wf, 0, 2).removeO().coeff(eps_wf, 1)
        return sp.expand(Rw), sp.expand(Rb)

    bg_ex = {n_s: 2 * eps_wf / r, t_s: -4 * eps_wf / r, l_s: -2 * eps_wf / r, d_s: eps_wf / r}

    # Uniform sphere (R=1, M=eps_wf, |Omega|/M = 3/5 * eps_wf)
    a0, a2, d0, d2, W1, W3, B1, B3 = sp.symbols("a0 a2 d0 d2 W1 W3 B1 B3")
    bg_uni_in = {n_s: 2 * eps_wf * r**2, t_s: 2 * eps_wf * r**2, l_s: 4 * eps_wf * r**2, d_s: eps_wf * r**2}
    Rw_ui, Rb_ui = wf_el_residuals(a0 + a2 * r**2, d0 + d2 * r**2, bg_uni_in)
    Rw_ue, Rb_ue = wf_el_residuals(W1 / r + W3 / r**3, B1 / r + B3 / r**3, bg_ex)
    eqs_uni = [
        sp.Poly(Rw_ui, r).nth(0), sp.Poly(Rw_ui, r).nth(2),
        sp.Poly(Rb_ui, r).nth(0), sp.Poly(Rb_ui, r).nth(2),
        sp.Poly(sp.expand(sp.cancel(r**3 * Rw_ue)), r).nth(2), sp.Poly(sp.expand(sp.cancel(r**3 * Rw_ue)), r).nth(0),
        sp.Poly(sp.expand(sp.cancel(r**3 * Rb_ue)), r).nth(2), sp.Poly(sp.expand(sp.cancel(r**3 * Rb_ue)), r).nth(0),
        (a0 + a2) - (W1 + W3), 2 * a2 - (-W1 - 3 * W3),
        (d0 + d2) - (B1 + B3), 2 * d2 - (-B1 - 3 * B3),
    ]
    sol_uni = sp.solve(eqs_uni, [a0, a2, d0, d2, W1, W3, B1, B3])
    w1_ui, b1_ui = (a0 + a2 * r**2).subs(sol_uni), (d0 + d2 * r**2).subs(sol_uni)
    w1_ue, b1_ue = (W1 / r + W3 / r**3).subs(sol_uni), (B1 / r + B3 / r**3).subs(sol_uni)
    Rw_ui_chk, Rb_ui_chk = wf_el_residuals(w1_ui, b1_ui, bg_uni_in)
    Rw_ue_chk, Rb_ue_chk = wf_el_residuals(w1_ue, b1_ue, bg_ex)
    uni_el_zero = all(exact_rational_zero(x)[0] for x in (Rw_ui_chk, Rb_ui_chk, Rw_ue_chk, Rb_ue_chk))

    # Parabolic sphere rho = rho_0*(1 - r^2) (R=1, M=eps_wf, |Omega|/M = 5/7 * eps_wf)
    a4, d4 = sp.symbols("a4 d4")
    bg_par_in = {
        n_s: eps_wf * (5 * r**2 - 3 * r**4), t_s: eps_wf * (5 * r**2 - 9 * r**4),
        l_s: eps_wf * (10 * r**2 - 12 * r**4), d_s: eps_wf * (sp.Rational(5, 2) * r**2 - sp.Rational(3, 2) * r**4),
    }
    Rw_pi, Rb_pi = wf_el_residuals(a0 + a2 * r**2 + a4 * r**4, d0 + d2 * r**2 + d4 * r**4, bg_par_in)
    eqs_par = [
        sp.Poly(Rw_pi, r).nth(0), sp.Poly(Rw_pi, r).nth(2), sp.Poly(Rw_pi, r).nth(4),
        sp.Poly(Rb_pi, r).nth(0), sp.Poly(Rb_pi, r).nth(2), sp.Poly(Rb_pi, r).nth(4),
        sp.Poly(sp.expand(sp.cancel(r**3 * Rw_ue)), r).nth(2), sp.Poly(sp.expand(sp.cancel(r**3 * Rw_ue)), r).nth(0),
        sp.Poly(sp.expand(sp.cancel(r**3 * Rb_ue)), r).nth(2), sp.Poly(sp.expand(sp.cancel(r**3 * Rb_ue)), r).nth(0),
        (a0 + a2 + a4) - (W1 + W3), (2 * a2 + 4 * a4) - (-W1 - 3 * W3),
        (d0 + d2 + d4) - (B1 + B3), (2 * d2 + 4 * d4) - (-B1 - 3 * B3),
    ]
    sol_par = sp.solve(eqs_par, [a0, a2, a4, d0, d2, d4, W1, W3, B1, B3])
    w1_pi = (a0 + a2 * r**2 + a4 * r**4).subs(sol_par)
    b1_pi = (d0 + d2 * r**2 + d4 * r**4).subs(sol_par)
    w1_pe = (W1 / r + W3 / r**3).subs(sol_par)
    b1_pe = (B1 / r + B3 / r**3).subs(sol_par)
    Rw_pi_chk, Rb_pi_chk = wf_el_residuals(w1_pi, b1_pi, bg_par_in)
    Rw_pe_chk, Rb_pe_chk = wf_el_residuals(w1_pe, b1_pe, bg_ex)
    par_el_zero = all(exact_rational_zero(x)[0] for x in (Rw_pi_chk, Rb_pi_chk, Rw_pe_chk, Rb_pe_chk))

    # Fast exact O(eps_wf^2) polynomial integration of L2_red and L4_red on uniform & parabolic spheres
    def fast_wf_integrals(L_num_expr, denom_factor, w1_in, b1_in, w1_ex, b1_ex, phi_in_expr, om_coeff):
        # Expand eN = 1 - eps_wf*phi, eL = 1 + eps_wf*r*phi', nup = eps_wf*phi', lamp = eps_wf*(r*phi')' to O(eps_wf^2)
        nup_in = -sp.diff(phi_in_expr, r)
        lam_in = r * nup_in
        lamp_in = sp.diff(lam_in, r)
        subs_in = {
            eN: 1 - eps_wf * phi_in_expr + sp.Rational(1, 2) * eps_wf**2 * phi_in_expr**2,
            eL: 1 + eps_wf * lam_in + sp.Rational(1, 2) * eps_wf**2 * lam_in**2,
            nup: eps_wf * nup_in, lamp: eps_wf * lamp_in,
            wv: 1 + eps_wf * w1_in, wp: eps_wf * sp.diff(w1_in, r),
            bv: -1 + eps_wf * b1_in, bp: eps_wf * sp.diff(b1_in, r),
        }
        subs_ex = {
            eN: 1 - eps_wf / r + sp.Rational(1, 2) * eps_wf**2 / r**2,
            eL: 1 + eps_wf / r + sp.Rational(1, 2) * eps_wf**2 / r**2,
            nup: eps_wf / r**2, lamp: -eps_wf / r**2,
            wv: 1 + eps_wf * w1_ex, wp: eps_wf * sp.diff(w1_ex, r),
            bv: -1 + eps_wf * b1_ex, bp: eps_wf * sp.diff(b1_ex, r),
        }
        d_in = sp.expand(sp.series(L_num_expr.subs(subs_in), eps_wf, 0, 3).removeO().coeff(eps_wf, 2))
        d_ex = sp.expand(sp.series(L_num_expr.subs(subs_ex), eps_wf, 0, 3).removeO().coeff(eps_wf, 2))
        # Integrate term by term in r (polynomial in r on [0,1] and in 1/r on [1, oo))
        p_in = sp.Poly(d_in, r)
        I_in = sum(coeff / (deg + 1) for (deg,), coeff in p_in.terms())
        inv_r = sp.Symbol("inv_r", positive=True)
        # d_ex(r) dr = d_ex(1/inv_r) * inv_r^{-2} d(inv_r) on [0, 1]
        p_ex = sp.Poly(sp.expand(d_ex.subs(r, 1 / inv_r) / inv_r**2), inv_r)
        I_ex = sum(coeff / (deg + 1) for (deg,), coeff in p_ex.terms())
        L_val = sp.factor((I_in + I_ex) / denom_factor)
        # Divide by 8*(1 - c14/2) = 8*G*m0/M_eps and by |Omega|/m0 = om_coeff
        return L_val, sp.factor(L_val / (8 * (1 - sp.Rational(1, 2) * c14) * om_coeff))

    L2_raw_den = 2 * c1 - 1
    L2_raw_num = sp.expand(sp.cancel(L2_red_raw * L2_raw_den))
    phi_uni_in = sp.Rational(3, 2) - sp.Rational(1, 2) * r**2
    phi_par_in = sp.Rational(15, 8) - sp.Rational(5, 4) * r**2 + sp.Rational(3, 8) * r**4

    _, L2_uni_norm = fast_wf_integrals(L2_raw_num, L2_raw_den, w1_ui, b1_ui, w1_ue, b1_ue, phi_uni_in, sp.Rational(3, 5))
    _, L4_uni_norm = fast_wf_integrals(L4_red_num, (2 * c1 - 1)**2, w1_ui, b1_ui, w1_ue, b1_ue, phi_uni_in, sp.Rational(3, 5))
    _, L2_par_norm = fast_wf_integrals(L2_raw_num, L2_raw_den, w1_pi, b1_pi, w1_pe, b1_pe, phi_par_in, sp.Rational(5, 7))
    _, L4_par_norm = fast_wf_integrals(L4_red_num, (2 * c1 - 1)**2, w1_pi, b1_pi, w1_pe, b1_pe, phi_par_in, sp.Rational(5, 7))

    sigma_wf_fc = sp.factor(2 * L2_uni_norm)
    m8L4_wf_fc = sp.factor(-8 * L4_uni_norm)
    sigma2_wf_fc = sp.factor(m8L4_wf_fc - 2 * sigma_wf_fc)

    # Check EOS universality between uniform and parabolic spheres at exact finite coupling!
    wf_uni_vs_par_sigma_zero, _, _ = exact_rational_zero(2 * L2_uni_norm - 2 * L2_par_norm)
    wf_uni_vs_par_sigma2_zero, _, _ = exact_rational_zero((-8 * L4_uni_norm - 4 * L2_uni_norm) - (-8 * L4_par_norm - 4 * L2_par_norm))

    # Leading O(c_i) expansion of finite-coupling WF formulas
    s_sc = sp.Symbol("s_sc", positive=True)
    sigma_wf_lead = sp.factor(sp.series(sigma_wf_fc.subs({c1: s_sc * c1, c2: s_sc * c2, c14: s_sc * c14}), s_sc, 0, 2).removeO().subs(s_sc, 1))
    m8L4_wf_lead = sp.factor(sp.series(m8L4_wf_fc.subs({c1: s_sc * c1, c2: s_sc * c2, c14: s_sc * c14}), s_sc, 0, 2).removeO().subs(s_sc, 1))
    sigma2_wf_lead = sp.factor(sp.series(sigma2_wf_fc.subs({c1: s_sc * c1, c2: s_sc * c2, c14: s_sc * c14}), s_sc, 0, 2).removeO().subs(s_sc, 1))

    # Check c2 = c14 limit: 4*c14 and -24*c14
    c2_eq_c14_ok = (
        exact_rational_zero(sigma_wf_lead.subs(c2, c14) - 4 * c14)[0]
        and exact_rational_zero(sigma2_wf_lead.subs(c2, c14) - (-24 * c14))[0]
    )

    # Exterior 1/r^2 asymptotic tails C_tail_2, C_tail_4
    M_s, W1_s, B1_s = ALLOWED_SYMBOLS["M"], ALLOWED_SYMBOLS["W1"], ALLOWED_SYMBOLS["B1"]
    inv_r = sp.Symbol("inv_r", positive=True)
    s_asymp = {
        eN: sp.exp(-M_s * inv_r), eL: sp.exp(M_s * inv_r),
        nup: M_s * inv_r**2, lamp: -M_s * inv_r**2,
        wv: 1 + W1_s * inv_r, wp: -W1_s * inv_r**2,
        bv: -1 + B1_s * inv_r, bp: -B1_s * inv_r**2,
        r: 1 / inv_r,
    }
    C_tail_2 = sp.factor(sp.series(L2_raw_num.subs(s_asymp), inv_r, 0, 3).removeO().coeff(inv_r, 2) / (8 * L2_raw_den))
    C_tail_4 = sp.factor(sp.series(L4_red_num.subs(s_asymp), inv_r, 0, 3).removeO().coeff(inv_r, 2) / (8 * (2 * c1 - 1)**2))

    # Worldline & 1PN tensor mapping
    sig = ALLOWED_SYMBOLS["sigma"]
    sig1 = ALLOWED_SYMBOLS["sigma1"]
    sig1_2 = ALLOWED_SYMBOLS["sigma1_2"]
    sigA = ALLOWED_SYMBOLS["sigma_A"]
    sigA_2 = ALLOWED_SYMBOLS["sigma_A_2"]
    L4_s = ALLOWED_SYMBOLS["L4_tot"]
    L4_d_s = ALLOWED_SYMBOLS["L4_direct"]
    dL4_p_s = ALLOWED_SYMBOLS["Delta_L4_Psi2"]
    m0_s = ALLOWED_SYMBOLS["m0"]
    X2_s = ALLOWED_SYMBOLS["X2"]

    sigma2_from_L4_expr = -8 * L4_s / m0_s - sig**2 - 2 * sig
    K_A_expr = (1 - sigA**2 - sigA_2) / (1 + sigA)
    dDeltaT_expr = -X2_s**3 / (1 + sig1)
    dDf2T_expr = -X2_s**3 / (3 * (1 + sig1))
    L4_on_shell_expr = L4_d_s + dL4_p_s

    canonical_exprs = {
        "sigma_EA_WF_over_Om_m0": sigma_wf_lead,
        "minus_8_L4_ae_WF_over_Om": m8L4_wf_lead,
        "sigma2_EA_WF_over_Om_m0": sigma2_wf_lead,
        "sigma2_EA_WF_finite_coupling_over_Om_m0": sigma2_wf_fc,
        "sigma2_from_L4_tot": sigma2_from_L4_expr,
        "K_A_tensor": K_A_expr,
        "dDeltaT_1PN_dsigma1_2": dDeltaT_expr,
        "dDf2T_net_dsigma1_2": dDf2T_expr,
        "C_tail_4_exterior": C_tail_4,
        "brown_matter_quartic_coeff": brown_y2_expected,
        "L4_on_shell_sum_identity": L4_on_shell_expr,
    }
    formulas_exact = {k: str(v) for k, v in canonical_exprs.items()}

    # SG04: Compile numerical sigma^(2) evaluator DIRECTLY from formulas_exact["sigma2_from_L4_tot"]
    sigma2_parsed = parse_exact_math_expr(formulas_exact["sigma2_from_L4_tot"])
    fn_sigma2_from_L4 = sp.lambdify((L4_s, m0_s, sig), sigma2_parsed, "numpy")

    # Compile numerical density & source evaluators
    args_13 = (r, nup, lamp, eL, eN, wv, wp, bv, bp, c1, c2, c14, G_s)
    dL2_dnu = sp.expand(eN * sp.diff(L2_red, eN))
    dL2_dnup = sp.expand(sp.diff(L2_red, nup))
    dL2_dlam = sp.expand(eL * sp.diff(L2_red, eL))
    dL2_dlamp_zero = (sp.diff(L2_red, lamp) == 0)
    dL2P2_dnu = sp.expand(eN * sp.diff(L2_P2, eN))
    dL2P2_dnup = sp.expand(sp.diff(L2_P2, nup))

    evaluators = {
        "L2_dens": sp.lambdify(args_13, L2_red, "numpy"),
        "L4_dens": sp.lambdify(args_13, L4_red, "numpy"),
        "dL2_dnu": sp.lambdify(args_13, dL2_dnu, "numpy"),
        "dL2_dnup": sp.lambdify(args_13, dL2_dnup, "numpy"),
        "dL2_dlam": sp.lambdify(args_13, dL2_dlam, "numpy"),
        "dL2P2_dnu": sp.lambdify(args_13, dL2P2_dnu, "numpy"),
        "dL2P2_dnup": sp.lambdify(args_13, dL2P2_dnup, "numpy"),
        "C_tail_2": sp.lambdify((M_s, W1_s, B1_s, c1, c2, c14), C_tail_2, "numpy"),
        "C_tail_4": sp.lambdify((M_s, W1_s, B1_s, c1, c14), C_tail_4, "numpy"),
        "sigma2_from_L4": fn_sigma2_from_L4,
        "sigma_wf_fc_fn": sp.lambdify((c1, c2, c14), sigma_wf_fc, "numpy"),
        "sigma2_wf_fc_fn": sp.lambdify((c1, c2, c14), sigma2_wf_fc, "numpy"),
        "canonical_exprs": canonical_exprs,
        "formulas_exact": formulas_exact,
    }

    gate1_passed = all([
        shift_cyclic_L2, shift_cyclic_L4,
        curved_wpp_zero, curved_bpp_zero,
        brown_sg02_zero,
        uni_el_zero, par_el_zero,
        wf_uni_vs_par_sigma_zero, wf_uni_vs_par_sigma2_zero,
        c2_eq_c14_ok, dL2_dlamp_zero,
    ])
    gate1 = {
        "passed": bool(gate1_passed),
        "sg01_shift_cyclic_L2": bool(shift_cyclic_L2),
        "sg01_shift_cyclic_L4": bool(shift_cyclic_L4),
        "sg01_curved_EL_matches_stable_log_coeffs_wpp": bool(curved_wpp_zero),
        "sg01_curved_EL_matches_stable_log_coeffs_bpp": bool(curved_bpp_zero),
        "sg01_dL2_dlamp_identically_zero": bool(dL2_dlamp_zero),
        "sg01_Ap_sol": str(Ap_sol),
        "sg02_brown_y1_coeff": str(brown_y1_coeff),
        "sg02_brown_y2_coeff": str(brown_y2_coeff),
        "sg02_brown_quartic_exact_zero": bool(brown_sg02_zero),
        "sg03_uniform_sphere_finite_coupling_EL_zero": bool(uni_el_zero),
        "sg03_parabolic_sphere_finite_coupling_EL_zero": bool(par_el_zero),
        "sg03_eos_universality_finite_coupling_sigma": bool(wf_uni_vs_par_sigma_zero),
        "sg03_eos_universality_finite_coupling_sigma2": bool(wf_uni_vs_par_sigma2_zero),
        "sg03_c2_eq_c14_limit_4_and_minus24": bool(c2_eq_c14_ok),
        "sigma_EA_WF_finite_coupling": str(sigma_wf_fc),
        "minus_8_L4_ae_WF_finite_coupling": str(m8L4_wf_fc),
        "sigma2_EA_WF_finite_coupling": str(sigma2_wf_fc),
        "C_tail_2": str(C_tail_2),
        "C_tail_4": str(C_tail_4),
    }
    return gate1, evaluators


# =============================================================================
# Static spherical background solver (metric + scalar + aether + polytropic EOS)
# =============================================================================

def build_symbolic_sgr(sg_evaluators: Dict[str, Any]) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """
    1) Builds accepted odd-sector L2_red, L4_red, L2_P2 (including dL2P2_dlam!),
       C_tail_2, C_tail_4, canonical sigma2_from_L4_tot, and canonical
       brown_matter_quartic_coeff = (1 - cs2)/8.
    2) Derives and verifies SGR01 even-parity l=0 and l=2 systems from the exact
       same common static action (0 symbolic residual checks).
    """
    r = sp.Symbol("r", positive=True)
    c1, c2, c14 = ALLOWED_SYMBOLS["c1"], ALLOWED_SYMBOLS["c2"], ALLOWED_SYMBOLS["c14"]
    c3, c4 = -c1, c14 - c1
    G_s = sp.Symbol("G_s", positive=True)
    a_s = sp.Symbol("a_s", positive=True)
    eN, eL = sp.symbols("eN eL", positive=True)
    nup, lamp, wv, wp, bv, bp, Ap, Av, ct, st = sp.symbols("nup lamp wv wp bv bp Ap Av ct st", real=True)

    # --- Accepted odd-sector Kaluza-Klein shift-eliminated action ---
    def p_add(A, B, max_p=4):
        out = dict(A)
        for k, val in B.items():
            if k <= max_p:
                nv = out.get(k, sp.Integer(0)) + val
                if nv != 0:
                    out[k] = nv
                elif k in out:
                    del out[k]
        return out

    def p_mul(A, B, max_p=4):
        out = {}
        for i, ai in A.items():
            for j, bj in B.items():
                if i + j <= max_p:
                    out[i + j] = out.get(i + j, sp.Integer(0)) + ai * bj
        return {k: val for k, val in out.items() if val != 0}

    def d_r(expr):
        return (
            sp.diff(expr, r) + sp.diff(expr, eN) * nup * eN + sp.diff(expr, eL) * lamp * eL
            + sp.diff(expr, wv) * wp + sp.diff(expr, bv) * bp + sp.diff(expr, Av) * Ap
        )

    def d_th(expr):
        return -st * sp.diff(expr, ct) + ct * sp.diff(expr, st)

    g = [[{} for _ in range(4)] for _ in range(4)]
    g[0][0] = {0: -eN**2}
    g[0][2] = {1: eN**2 * Av * st}
    g[2][0] = {1: eN**2 * Av * st}
    g[1][1] = {0: eL**2}
    g[2][2] = {0: r**2, 2: -eN**2 * Av**2 * st**2}
    g[3][3] = {0: r**2 * st**2}

    ginv = [[{} for _ in range(4)] for _ in range(4)]
    ginv[0][0] = {0: -1 / eN**2, 2: Av**2 * st**2 / r**2}
    ginv[0][2] = {1: Av * st / r**2}
    ginv[2][0] = {1: Av * st / r**2}
    ginv[1][1] = {0: 1 / eL**2}
    ginv[2][2] = {0: 1 / r**2}
    ginv[3][3] = {0: 1 / (r**2 * st**2)}

    def dg_p(ii, jj, kk):
        if kk in (0, 3) or not g[ii][jj]:
            return {}
        fn = d_r if kk == 1 else d_th
        return {p: fn(val) for p, val in g[ii][jj].items() if fn(val) != 0}

    Gamma = [[[{} for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for mm in range(4):
        for ii in range(4):
            for jj in range(4):
                acc = {}
                for kk in range(4):
                    if not ginv[mm][kk]:
                        continue
                    t1 = p_add(p_add(dg_p(kk, ii, jj), dg_p(kk, jj, ii)), {p: -val for p, val in dg_p(ii, jj, kk).items()})
                    if t1:
                        acc = p_add(acc, p_mul(ginv[mm][kk], {p: sp.Rational(1, 2) * val for p, val in t1.items()}))
                Gamma[mm][ii][jj] = {p: sp.expand(val) for p, val in acc.items() if val != 0}

    S = wv**2 * ct**2 + bv**2 * st**2
    u_con = [
        {0: 1 / eN, 2: sp.Rational(1, 2) * S / eN - Av * bv * st**2 / r, 4: -sp.Rational(1, 8) * S**2 / eN},
        {1: -wv * ct / eL},
        {1: -bv * st / r},
        {},
    ]
    Du = [[{} for _ in range(4)] for _ in range(4)]
    for aa in range(4):
        for mm in range(4):
            acc = {}
            if aa == 1:
                acc = {p: d_r(val) for p, val in u_con[mm].items() if d_r(val) != 0}
            elif aa == 2:
                acc = {p: d_th(val) for p, val in u_con[mm].items() if d_th(val) != 0}
            for kk in range(4):
                if Gamma[mm][aa][kk] and u_con[kk]:
                    acc = p_add(acc, p_mul(Gamma[mm][aa][kk], u_con[kk]))
            Du[aa][mm] = {p: sp.expand(val) for p, val in acc.items() if val != 0}

    U = [[{} for _ in range(4)] for _ in range(4)]
    V = [[{} for _ in range(4)] for _ in range(4)]
    for b_i in range(4):
        for m_i in range(4):
            accU, accV = {}, {}
            for k_i in range(4):
                if ginv[b_i][k_i] and Du[k_i][m_i]:
                    accU = p_add(accU, p_mul(ginv[b_i][k_i], Du[k_i][m_i]))
                if g[m_i][k_i] and Du[b_i][k_i]:
                    accV = p_add(accV, p_mul(g[m_i][k_i], Du[b_i][k_i]))
            U[b_i][m_i] = {p: sp.expand(val) for p, val in accU.items() if val != 0}
            V[b_i][m_i] = {p: sp.expand(val) for p, val in accV.items() if val != 0}

    I1 = {2: sp.Integer(0), 4: sp.Integer(0)}
    I3 = {2: sp.Integer(0), 4: sp.Integer(0)}
    for b_i in range(4):
        for m_i in range(4):
            if U[b_i][m_i] and V[b_i][m_i]:
                pr = p_mul(U[b_i][m_i], V[b_i][m_i])
                for deg in (2, 4):
                    if deg in pr:
                        I1[deg] += pr[deg]
            if Du[b_i][m_i] and Du[m_i][b_i]:
                pr = p_mul(Du[b_i][m_i], Du[m_i][b_i])
                for deg in (2, 4):
                    if deg in pr:
                        I3[deg] += pr[deg]

    th_div = {}
    for aa in range(4):
        th_div = p_add(th_div, Du[aa][aa])
    th_div = {p: sp.expand(val) for p, val in th_div.items() if val != 0}
    I2_p = p_mul(th_div, th_div)
    I2 = {2: I2_p.get(2, sp.Integer(0)), 4: I2_p.get(4, sp.Integer(0))}

    a_con = []
    for mm in range(4):
        acc = {}
        for aa in range(4):
            if u_con[aa] and Du[aa][mm]:
                acc = p_add(acc, p_mul(u_con[aa], Du[aa][mm]))
        a_con.append({p: sp.expand(val) for p, val in acc.items() if val != 0})
    a_cov = []
    for mm in range(4):
        acc = {}
        for nn in range(4):
            if g[mm][nn] and a_con[nn]:
                acc = p_add(acc, p_mul(g[mm][nn], a_con[nn]))
        a_cov.append({p: sp.expand(val) for p, val in acc.items() if val != 0})
    I4 = {2: sp.Integer(0), 4: sp.Integer(0)}
    for mm in range(4):
        if a_con[mm] and a_cov[mm]:
            pr = p_mul(a_con[mm], a_cov[mm])
            for deg in (2, 4):
                if deg in pr:
                    I4[deg] += pr[deg]

    def int_th_P(expr, P_poly):
        p_st = sp.Poly(sp.expand(expr * P_poly), st)
        res = sum(coeff * (1 - ct**2)**(deg_st // 2) for (deg_st,), coeff in p_st.terms())
        p_ct = sp.Poly(sp.expand(res), ct)
        return sp.expand(sum(coeff * sp.Rational(2, deg_ct + 1) for (deg_ct,), coeff in p_ct.terms() if deg_ct % 2 == 0))

    L2_ae_0 = sp.expand(eN * eL * r**2 * int_th_P(-(c1 * I1[2] + c2 * I2[2] + c3 * I3[2] - c4 * I4[2]), sp.Integer(1)))
    L4_ae_0 = sp.expand(eN * eL * r**2 * int_th_P(-(c1 * I1[4] + c2 * I2[4] + c3 * I3[4] - c4 * I4[4]), sp.Integer(1)))
    L2_full = sp.expand(sp.Rational(2, 3) * eN**3 * eL**(-1) * Ap**2 + L2_ae_0)

    pL2 = sp.Poly(L2_full, Ap)
    Ap_sol = sp.factor(-pL2.nth(1) / (2 * pL2.nth(2)))
    Ap_num = sp.expand(Ap_sol * (2 * c1 - 1))
    L2_red_raw = sp.together(pL2.nth(0) - pL2.nth(1)**2 / (4 * pL2.nth(2)))
    L2_red = L2_red_raw / (8 * G_s)
    L2_raw_num, L2_raw_den = sp.fraction(L2_red_raw)

    pL4 = sp.Poly(L4_ae_0, Ap)
    L4_red_num = sp.expand(pL4.nth(0) * (2 * c1 - 1)**2 + pL4.nth(1) * Ap_num * (2 * c1 - 1) + pL4.nth(2) * Ap_num**2)
    L4_red = L4_red_num / (8 * G_s * (2 * c1 - 1)**2)

    P2 = sp.Rational(1, 2) * (3 * ct**2 - 1)
    L2_ae_2 = sp.expand(eN * eL * r**2 * int_th_P(-(c1 * I1[2] + c2 * I2[2] + c3 * I3[2] - c4 * I4[2]), P2))
    L2_EH_2 = sp.Rational(1, 2) * eN**3 * eL**(-1) * Ap**2 * (-sp.Rational(4, 15))
    pP2 = sp.Poly(sp.expand(L2_EH_2 + L2_ae_2), Ap)
    L2_P2 = sp.expand(pP2.nth(0) * (2 * c1 - 1)**2 + pP2.nth(1) * Ap_num * (2 * c1 - 1) + pP2.nth(2) * Ap_num**2) / (8 * G_s * (2 * c1 - 1)**2)

    # Exterior 1/r^2 asymptotic tails
    M_s, W1_s, B1_s = ALLOWED_SYMBOLS["M"], ALLOWED_SYMBOLS["W1"], ALLOWED_SYMBOLS["B1"]
    inv_r = sp.Symbol("inv_r", positive=True)
    s_asymp = {
        eN: sp.exp(-M_s * inv_r), eL: sp.exp(M_s * inv_r),
        nup: M_s * inv_r**2, lamp: -M_s * inv_r**2,
        wv: 1 + W1_s * inv_r, wp: -W1_s * inv_r**2,
        bv: -1 + B1_s * inv_r, bp: -B1_s * inv_r**2,
        r: 1 / inv_r,
    }
    C_tail_2 = sp.factor(sp.series(L2_red_raw.subs(s_asymp), inv_r, 0, 3).removeO().coeff(inv_r, 2) / 8)
    C_tail_4 = sp.factor(sp.series(L4_red_num.subs(s_asymp), inv_r, 0, 3).removeO().coeff(inv_r, 2) / (8 * (2 * c1 - 1)**2))

    # --- SGR04: Canonical Brown quartic coefficient derived symbolically ---
    cs2_s = ALLOWED_SYMBOLS["cs2"]
    y_s = sp.Symbol("y_s", real=True)
    n0_s, rho_s, P_s = sp.symbols("n0 rho P", positive=True)
    # Fixed-current Brown fluid: n_tilde = n0 * sqrt(1 - y), L_m = -rho(n_tilde)
    # Expand -rho(n0*(1 + dn)) using d(rho)/dn = (rho+P)/n0, d^2(rho)/dn^2 = cs2*(rho+P)/n0^2:
    dn = sp.series(sp.sqrt(1 - y_s) - 1, y_s, 0, 3).removeO()
    Lm_brown_exp = sp.series(-(rho_s + (rho_s + P_s) * dn + sp.Rational(1, 2) * cs2_s * (rho_s + P_s) * dn**2), y_s, 0, 3).removeO()
    brown_y2_coeff = sp.factor(Lm_brown_exp.coeff(y_s, 2) / (rho_s + P_s))
    brown_y2_expected = (1 - cs2_s) / 8
    brown_sym_zero = (sp.simplify(brown_y2_coeff - brown_y2_expected) == 0)

    sig = ALLOWED_SYMBOLS["sigma"]
    L4_s = ALLOWED_SYMBOLS["L4_tot"]
    m0_s = ALLOWED_SYMBOLS["m0"]
    sigma2_from_L4_expr = -8 * L4_s / m0_s - sig**2 - 2 * sig

    formulas_exact = {
        "sigma2_from_L4_tot": str(sigma2_from_L4_expr),
        "brown_matter_quartic_coeff": str(brown_y2_coeff),
    }
    # Single-source compiled evaluators (SG04 + SGR04)
    fn_sigma2_from_L4 = sp.lambdify((L4_s, m0_s, sig), parse_exact_math_expr(formulas_exact["sigma2_from_L4_tot"]), "numpy")
    fn_brown_quartic_y2_coeff = sp.lambdify((cs2_s,), parse_exact_math_expr(formulas_exact["brown_matter_quartic_coeff"]), "numpy")

    # Odd-sector density & source evaluators (including dL2P2_dlam!)
    args_13 = (r, nup, lamp, eL, eN, wv, wp, bv, bp, c1, c2, c14, G_s)
    dL2_dnu = sp.expand(eN * sp.diff(L2_red, eN))
    dL2_dnup = sp.expand(sp.diff(L2_red, nup))
    dL2_dlam = sp.expand(eL * sp.diff(L2_red, eL))
    dL2P2_dnu = sp.expand(eN * sp.diff(L2_P2, eN))
    dL2P2_dnup = sp.expand(sp.diff(L2_P2, nup))
    dL2P2_dlam = sp.expand(eL * sp.diff(L2_P2, eL))

    # --- SGR01 PART A: l=0 Schur elimination + exact l=0 quadratic Hessian ---
    H0_s, D_s, eN0, eL0, Jlam_s, dH_s, dD_s, dl_s, eps_s = sp.symbols("H0 D eN0 eL0 Jlam dH dD dl eps", real=True)
    lam0_s = sp.log(sp.sqrt(H0_s / D_s))
    L_lam_test = (
        sp.Rational(1, 2) / G_s * eN0 * (sp.exp(lam0_s + eps_s * dl_s) * (D_s + eps_s * dD_s) + sp.exp(-lam0_s - eps_s * dl_s) * (H0_s + eps_s * dH_s))
        + eps_s * Jlam_s * (eps_s * dl_s)
    )
    L_lam_O2 = sp.simplify(sp.series(L_lam_test, eps_s, 0, 3).removeO().coeff(eps_s, 2).subs(sp.sqrt(H0_s / D_s), eL0).subs(D_s, H0_s / eL0**2))
    dl_sourced = sp.solve(sp.diff(L_lam_O2, dl_s), dl_s)[0]
    dl_unsourced = dl_sourced.subs(Jlam_s, 0)
    schur_diff = sp.simplify((L_lam_O2.subs(dl_s, dl_sourced) - L_lam_O2.subs(dl_s, dl_unsourced)) - sp.Rational(1, 2) * Jlam_s * (dl_sourced - dl_unsourced))
    sgr01_l0_schur_identity_zero = (schur_diff == 0)

    # Exact l=0 quadratic Lagrangian density L0_l0_O2 (fixed M_b)
    phip_s = sp.Symbol("phip_s", real=True)
    dnu_s, dnup_s, dlam_s, dphi_s, dphip_s, dh_s = sp.symbols("dnu dnup dlam dphi dphip dh", real=True)
    E2_s = sp.Symbol("E2_s", real=True)
    H0_p_l0 = 1 + 2 * r * (nup + eps_s * dnup_s) + sp.Rational(1, 2) * c14 * r**2 * (nup + eps_s * dnup_s)**2 - r**2 * (phip_s + eps_s * dphip_s)**2
    L0_g_l0 = sp.Rational(1, 2) / G_s * eN * (eL * sp.exp(eps_s * (dnu_s + dlam_s)) + (1 / eL) * sp.exp(eps_s * (dnu_s - dlam_s)) * H0_p_l0)
    eps_e_l0 = rho_s + eps_s * (rho_s + P_s) / cs2_s * dh_s + sp.Rational(1, 2) * eps_s**2 * E2_s * dh_s**2
    munb_e_l0 = (rho_s + P_s) + eps_s * (rho_s + P_s) / cs2_s * dh_s + sp.Rational(1, 2) * eps_s**2 * (E2_s - (rho_s + P_s) / cs2_s) * dh_s**2
    L0_m_l0 = 4 * sp.pi * r**2 * eN * eL * (-sp.exp(eps_s * (dnu_s + dlam_s - a_s * dphi_s)) * eps_e_l0 + sp.exp(eps_s * dlam_s) * munb_e_l0)
    L0_m_l0_O2 = sp.expand(sp.series(L0_m_l0, eps_s, 0, 3).removeO().coeff(eps_s, 2))
    L0_l0_O2 = sp.expand(sp.series(L0_g_l0 + L0_m_l0, eps_s, 0, 3).removeO().coeff(eps_s, 2))
    sgr01_l0_E2_cancelled = (not L0_l0_O2.has(E2_s))
    # R1 exact symbolic gate: remaining pure dh^2 coefficient == -2*pi*r^2*eN*eL*(rho+P)/cs2 (exact, no Float atoms)
    dh2_coeff_l0 = sp.simplify(L0_l0_O2.coeff(dh_s, 2))
    dh2_expected_l0 = -2 * sp.pi * r**2 * eN * eL * (rho_s + P_s) / cs2_s
    sgr01_l0_hessian_dh2_exact_zero = (
        sp.simplify(dh2_coeff_l0 - dh2_expected_l0) == 0
        and len(dh2_coeff_l0.atoms(sp.Float)) == 0
    )
    # R1 on-shell elimination of dh_s matches direct pressure action expansion L_P = 4*pi*r^2*e^{nu+lam-a*phi}*P(h)
    dh_stat_l0 = sp.solve(sp.diff(L0_m_l0_O2, dh_s), dh_s)[0]
    P_e_l0 = (
        P_s + eps_s * (rho_s + P_s) * (-dnu_s + a_s * dphi_s)
        + sp.Rational(1, 2) * eps_s**2 * (rho_s + P_s) * (1 + 1 / cs2_s) * (-dnu_s + a_s * dphi_s)**2
    )
    L0_P_l0_O2 = sp.expand(sp.series(4 * sp.pi * r**2 * eN * eL * sp.exp(eps_s * (dnu_s + dlam_s - a_s * dphi_s)) * P_e_l0, eps_s, 0, 3).removeO().coeff(eps_s, 2))
    sgr01_l0_hessian_onshell_P_match_zero = (
        sp.simplify(dh_stat_l0 - (a_s * dphi_s - dnu_s)) == 0
        and sp.simplify(L0_m_l0_O2.subs(dh_s, dh_stat_l0) - L0_P_l0_O2) == 0
        and len(L0_m_l0_O2.atoms(sp.Float)) == 0
    )
    # R1 independent Gamma=2 polytrope witness (exact SymPy, no Float atoms)
    K_w, h_w, h0_w = sp.symbols("K_w h_w h0_w", positive=True)
    nb_w = (sp.exp(h_w) - 1) / (2 * K_w)
    eps_w = nb_w + K_w * nb_w**2
    g_w_pp = sp.simplify(sp.diff(-eps_w + sp.exp(h0_w) * nb_w, h_w, 2).subs(h_w, h0_w))
    sgr01_l0_gamma2_witness_zero = (
        sp.simplify(g_w_pp - (-sp.exp(2 * h0_w) / (2 * K_w))) == 0
        and len(g_w_pp.atoms(sp.Float)) == 0
    )
    fn_L0_l0_O2 = sp.lambdify(
        (r, nup, eL, eN, phip_s, rho_s, P_s, cs2_s, c14, a_s, G_s, dnu_s, dnup_s, dlam_s, dphi_s, dphip_s, dh_s),
        L0_l0_O2, "numpy",
    )

    # --- SGR01 PART B: Exact 4D static l=2 quadratic action & coupled (H0, dp) system ---
    el_s = sp.Symbol("el_s", positive=True)
    nupp_s, phipp_s = sp.symbols("nupp_s phipp_s", real=True)
    H0v, H0p, H0pp = sp.symbols("H0v H0p H0pp", real=True)
    H2v, H2p = sp.symbols("H2v H2p", real=True)
    Kv, Kp, Kpp = sp.symbols("Kv Kp Kpp", real=True)
    dpv, dpp, dppp = sp.symbols("dpv dpp dppp", real=True)

    nu_f, lam_f, phi0_f = sp.Function("nu")(r), sp.Function("lam")(r), sp.Function("phi0")(r)
    H0_f, H2_f, K_f, dp_f = sp.Function("H0")(r), sp.Function("H2")(r), sp.Function("K")(r), sp.Function("dp")(r)
    Y_s, Yt_s = sp.symbols("Y_s Yt_s", real=True)

    al_e = nu_f + sp.Rational(1, 2) * eps_s * H0_f * Y_s - sp.Rational(1, 4) * eps_s**2 * H0_f**2 * Y_s**2
    be_e = lam_f + sp.Rational(1, 2) * eps_s * H2_f * Y_s - sp.Rational(1, 4) * eps_s**2 * H2_f**2 * Y_s**2
    ga_e = sp.log(r) + sp.Rational(1, 2) * eps_s * K_f * Y_s - sp.Rational(1, 4) * eps_s**2 * K_f**2 * Y_s**2
    ph_e = phi0_f + eps_s * dp_f * Y_s
    al_r, be_r, ga_r, ph_r = sp.diff(al_e, r), sp.diff(be_e, r), sp.diff(ga_e, r), sp.diff(ph_e, r)
    al_t, be_t, ga_t, ph_t = sp.Rational(1, 2) * eps_s * H0_f * Yt_s, sp.Rational(1, 2) * eps_s * H2_f * Yt_s, sp.Rational(1, 2) * eps_s * K_f * Yt_s, eps_s * dp_f * Yt_s

    d1 = (sp.Rational(1, 2) * H0_f - sp.Rational(1, 2) * H2_f + K_f) * Y_s
    d2 = (-sp.Rational(1, 4) * H0_f**2 + sp.Rational(1, 4) * H2_f**2 - sp.Rational(1, 2) * K_f**2) * Y_s**2
    fac_r = r**2 * (1 + eps_s * d1 + eps_s**2 * (d2 + sp.Rational(1, 2) * d1**2))
    s1 = (sp.Rational(1, 2) * H0_f + sp.Rational(1, 2) * H2_f) * Y_s
    s2 = (-sp.Rational(1, 4) * H0_f**2 - sp.Rational(1, 4) * H2_f**2) * Y_s**2
    fac_t = el_s * (1 + eps_s * s1 + eps_s**2 * (s2 + sp.Rational(1, 2) * s1**2))

    L_g_scaled = sp.Rational(5, 2) * (
        fac_r * (2 * ga_r**2 + 4 * al_r * ga_r + c14 * al_r**2 - 2 * ph_r**2)
        + fac_t * (2 + 2 * (al_t * be_t + al_t * ga_t + be_t * ga_t) + c14 * al_t**2 - 2 * ph_t**2)
    )
    L_g_O2 = sp.expand(sp.series(L_g_scaled, eps_s, 0, 3).removeO().coeff(eps_s, 2)).subs({Y_s**2: sp.Rational(2, 5), Yt_s**2: sp.Rational(12, 5)})

    dh1 = (-sp.Rational(1, 2) * H0_f + a_s * dp_f) * Y_s
    dh2 = sp.Rational(1, 4) * H0_f**2 * Y_s**2
    dph1 = dp_f * Y_s
    P_exp = (
        P_s + eps_s * ((rho_s + P_s) * dh1 - a_s * P_s * dph1)
        + eps_s**2 * ((rho_s + P_s) * dh2 + sp.Rational(1, 2) * (rho_s + P_s) * (1 + 1 / cs2_s) * dh1**2 - a_s * (rho_s + P_s) * dh1 * dph1 + sp.Rational(1, 2) * a_s**2 * P_s * dph1**2)
    )
    m1 = (sp.Rational(1, 2) * H0_f + sp.Rational(1, 2) * H2_f + K_f) * Y_s
    m2 = (-sp.Rational(1, 8) * H0_f**2 - sp.Rational(1, 8) * H2_f**2 + sp.Rational(1, 4) * H0_f * H2_f + sp.Rational(1, 2) * H0_f * K_f + sp.Rational(1, 2) * H2_f * K_f) * Y_s**2
    L_m_O2 = sp.expand(sp.series(40 * sp.pi * G_s * r**2 * el_s * (1 + eps_s * m1 + eps_s**2 * m2) * P_exp, eps_s, 0, 3).removeO().coeff(eps_s, 2)).subs({Y_s**2: sp.Rational(2, 5)})
    L_sf = sp.expand(L_g_O2 + L_m_O2)

    def EL_scaled(L_sc, f):
        fp = sp.diff(f, r)
        dL_dfp = sp.diff(L_sc, fp)
        return sp.expand(sp.diff(L_sc, f) - sp.diff(dL_dfp, r) - (sp.diff(nu_f, r) - sp.diff(lam_f, r)) * dL_dfp)

    # Exact 4-field Euler homogeneous identity
    B_term = sum(f * sp.diff(L_sf, sp.diff(f, r)) for f in (H0_f, H2_f, K_f, dp_f))
    div_B = sp.expand(sp.diff(B_term, r) + (sp.diff(nu_f, r) - sp.diff(lam_f, r)) * B_term)
    sum_q_EL = sum(f * EL_scaled(L_sf, f) for f in (H0_f, H2_f, K_f, dp_f))
    sgr01_l2_euler_identity_zero = (sp.expand(2 * L_sf - sum_q_EL - div_B) == 0)

    to_sym = {
        sp.diff(H0_f, r, 2): H0pp, sp.diff(H0_f, r): H0p, H0_f: H0v,
        sp.diff(H2_f, r): H2p, H2_f: H2v,
        sp.diff(K_f, r, 2): Kpp, sp.diff(K_f, r): Kp, K_f: Kv,
        sp.diff(dp_f, r, 2): dppp, sp.diff(dp_f, r): dpp, dp_f: dpv,
        sp.diff(nu_f, r, 2): nupp_s, sp.diff(nu_f, r): nup,
        sp.diff(lam_f, r): lamp,
        sp.diff(phi0_f, r, 2): phipp_s, sp.diff(phi0_f, r): phip_s,
    }

    B1 = 8 * sp.pi * G_s * P_s * r**2 * el_s - sp.Rational(1, 2) * c14 * nup**2 * r**2 - 2 * nup * r + phip_s**2 * r**2 + el_s - 1
    B2 = -8 * sp.pi * G_s * rho_s * r**2 * el_s + c14 * lamp * nup * r**2 - sp.Rational(1, 2) * c14 * nup**2 * r**2 - 2 * c14 * nup * r - c14 * nupp_s * r**2 + 2 * lamp * r - phip_s**2 * r**2 + el_s - 1
    B3 = 4 * sp.pi * G_s * a_s * rho_s * r**2 * el_s - lamp * phip_s * r**2 + nup * phip_s * r**2 + 2 * phip_s * r + phipp_s * r**2
    P_from_B1 = sp.solve(B1, P_s)[0]
    phipp_from_B3 = sp.solve(B3, phipp_s)[0]

    EL_H0_raw = EL_scaled(L_sf, H0_f)
    EL_H2_raw = EL_scaled(L_sf, H2_f)
    EL_K_raw = EL_scaled(L_sf, K_f)
    EL_dp_raw = EL_scaled(L_sf, dp_f)

    EL_H0 = EL_H0_raw.subs(to_sym)
    EL_H2 = EL_H2_raw.subs(to_sym)
    EL_K = EL_K_raw.subs(to_sym)
    EL_dp = sp.expand(EL_dp_raw.subs(to_sym) / 4)

    # Sourced decomposition: H2 = -H0 + S(r), K' = -H0' - (2-c14)*nu'*H0 - 4*phi0'*dp + U(r)
    S_f, U_f = sp.Function("S")(r), sp.Function("U")(r)
    Sv, Sp_s, Uv, Up_s, JH2_sc = sp.symbols("Sv Sp_s Uv Up_s JH2_sc", real=True)
    Kp_expr_f = -sp.diff(H0_f, r) - (2 - c14) * sp.diff(nu_f, r) * H0_f - 4 * sp.diff(phi0_f, r) * dp_f + U_f
    Kpp_expr_f = sp.diff(Kp_expr_f, r)
    to_sym_SU = dict(to_sym)
    to_sym_SU.update({sp.diff(S_f, r): Sp_s, S_f: Sv, sp.diff(U_f, r): Up_s, U_f: Uv})

    EL_H0_SU = EL_H0_raw.subs(H2_f, -H0_f + S_f).doit().subs({sp.diff(K_f, r, 2): Kpp_expr_f, sp.diff(K_f, r): Kp_expr_f}).subs(to_sym_SU)
    EL_H2_SU = EL_H2_raw.subs(H2_f, -H0_f + S_f).doit().subs({sp.diff(K_f, r): Kp_expr_f}).subs(to_sym_SU)
    EL_K_SU = EL_K_raw.subs(H2_f, -H0_f + S_f).doit().subs({sp.diff(K_f, r, 2): Kpp_expr_f, sp.diff(K_f, r): Kp_expr_f}).subs(to_sym_SU)
    EL_dp_SU_full = sp.expand(EL_dp_raw.subs(H2_f, -H0_f + S_f).doit().subs({sp.diff(K_f, r): Kp_expr_f}).subs(to_sym_SU) / 4)

    # Sourced radial constraint EL_H2 + JH2_sc == 0 -> K_sol_src (exact symbolic 0 residual)
    EL_H2_B1 = sp.expand(EL_H2_SU.subs(P_s, P_from_B1))
    K_sol_src = sp.cancel(sp.solve(EL_H2_B1 + JH2_sc, Kv)[0])
    sgr01_l2_sourced_K_sol_residual_zero = (sp.cancel(EL_H2_B1.subs(Kv, K_sol_src) + JH2_sc) == 0)

    # Homogeneous Bianchi check: EL_K(S=0, U=0) == 0 on background
    rho_from_B2 = sp.solve(B2, rho_s)[0]
    EL_K_bg = sp.cancel(EL_K_SU.subs({phipp_s: phipp_from_B3, P_s: P_from_B1, rho_s: rho_from_B2}))
    sgr01_l2_bianchi_EL_K_zero = (sp.cancel(EL_K_bg.subs({Sv: 0, Sp_s: 0, Uv: 0, Up_s: 0})) == 0)

    # Sourced angular Noether/Bianchi identity:
    # S = -5*G/(eN*eL)*J_Gan, U = (nu' + 1/r)*S - (10*G/3)*(eL/eN)*J_h1
    # ==> (1/(20*G))*(eN/eL)*EL_K[S, U] == -(1/2)*J_Gan + (1/6)*d/dr(r^2 * J_h1) == -J_K
    JGan_f, Jh1_f = sp.Function("JGan")(r), sp.Function("Jh1")(r)
    eN_f, eL_f = sp.exp(nu_f), sp.exp(lam_f)
    S_from_J = -5 * G_s / (eN_f * eL_f) * JGan_f
    U_from_J = (sp.diff(nu_f, r) + 1 / r) * S_from_J - sp.Rational(10, 3) * G_s * (eL_f / eN_f) * Jh1_f
    EL_K_sourced_phys = sp.simplify(
        (1 / (20 * G_s)) * (eN_f / eL_f) * EL_K_bg.subs({
            Sv: S_from_J, Sp_s: sp.diff(S_from_J, r),
            Uv: U_from_J, Up_s: sp.diff(U_from_J, r),
            el_s: eL_f**2, nup: sp.diff(nu_f, r), nupp_s: sp.diff(nu_f, r, 2), lamp: sp.diff(lam_f, r),
        })
    )
    JK_from_noether = sp.Rational(1, 2) * JGan_f - sp.Rational(1, 6) * sp.diff(r**2 * Jh1_f, r)
    sgr01_l2_sourced_bianchi_EL_K_zero = (sp.simplify(EL_K_sourced_phys + JK_from_noether) == 0)

    # Coupled (H0, dp) homogeneous operator + exact sourced (S, S', U, U') RHS terms
    EL_diff_full = sp.expand((EL_H0_SU - EL_H2_SU).subs({phipp_s: phipp_from_B3, Kv: 0}))
    EL_dp_full = sp.expand(EL_dp_SU_full.subs({phipp_s: phipp_from_B3, Kv: 0}))
    EL_diff = sp.expand(EL_diff_full.subs({Sv: 0, Sp_s: 0, Uv: 0, Up_s: 0}))
    EL_dp_ex = sp.expand(EL_dp_full.subs({Sv: 0, Sp_s: 0, Uv: 0, Up_s: 0}))
    EL_diff_src_SU = sp.expand(EL_diff_full.subs({H0v: 0, H0p: 0, H0pp: 0, dpv: 0, dpp: 0, dppp: 0}))
    EL_dp_src_SU = sp.expand(EL_dp_full.subs({H0v: 0, H0p: 0, H0pp: 0, dpv: 0, dpp: 0, dppp: 0}))

    # --- R2: Exact 4D covariant variation of L2 = L2_ae + L2_EH_shift + L2_disf wrt all 5 l=2 metric modes ---
    H0_m, H0p_m, H2_m, H2p_m, K_m, Kp_m, Gan_m, Ganp_m, h1_m, h1p_m = sp.symbols(
        "H0_m H0p_m H2_m H2p_m K_m Kp_m Gan_m Ganp_m h1_m h1p_m", real=True
    )
    dP2_m = -3 * ct * st
    def p2_add(A, B):
        out = dict(A)
        for k, val in B.items():
            if k[0] <= 2 and k[1] <= 1:
                nv = out.get(k, sp.Integer(0)) + val
                if nv != 0: out[k] = nv
                elif k in out: del out[k]
        return out
    def p2_mul(A, B):
        out = {}
        for k1, v1 in A.items():
            for k2, v2 in B.items():
                kv = (k1[0] + k2[0], k1[1] + k2[1])
                if kv[0] <= 2 and kv[1] <= 1:
                    out[kv] = out.get(kv, sp.Integer(0)) + v1 * v2
        return {k: val for k, val in out.items() if val != 0}
    def d_r2(expr):
        return (
            sp.diff(expr, r) + sp.diff(expr, eN) * nup * eN + sp.diff(expr, eL) * lamp * eL
            + sp.diff(expr, wv) * wp + sp.diff(expr, bv) * bp + sp.diff(expr, Av) * Ap
            + sp.diff(expr, H0_m) * H0p_m + sp.diff(expr, H2_m) * H2p_m + sp.diff(expr, K_m) * Kp_m
            + sp.diff(expr, Gan_m) * Ganp_m + sp.diff(expr, h1_m) * h1p_m
        )
    g2 = [[{} for _ in range(4)] for _ in range(4)]
    g2[0][0] = {(0, 0): -eN**2, (0, 1): -eN**2 * H0_m * P2}
    g2[0][2] = {(1, 0): eN**2 * Av * st, (1, 1): eN**2 * Av * st * H0_m * P2}
    g2[2][0] = g2[0][2]
    g2[1][1] = {(0, 0): eL**2, (0, 1): eL**2 * H2_m * P2}
    g2[1][2] = {(0, 1): h1_m * dP2_m}
    g2[2][1] = g2[1][2]
    g2[2][2] = {(0, 0): r**2, (0, 1): r**2 * (K_m * P2 + Gan_m * st**2), (2, 0): -eN**2 * Av**2 * st**2, (2, 1): -eN**2 * Av**2 * st**2 * H0_m * P2}
    g2[3][3] = {(0, 0): r**2 * st**2, (0, 1): r**2 * st**2 * (K_m * P2 - Gan_m * st**2)}

    ginv2 = [[{} for _ in range(4)] for _ in range(4)]
    ginv2[0][0] = {(0, 0): -1 / eN**2, (0, 1): H0_m * P2 / eN**2, (2, 0): Av**2 * st**2 / r**2, (2, 1): -Av**2 * st**2 * (K_m * P2 + Gan_m * st**2) / r**2}
    ginv2[0][1] = {(1, 1): -h1_m * dP2_m * Av * st / (eL**2 * r**2)}
    ginv2[1][0] = ginv2[0][1]
    ginv2[0][2] = {(1, 0): Av * st / r**2, (1, 1): -Av * st * (K_m * P2 + Gan_m * st**2) / r**2}
    ginv2[2][0] = ginv2[0][2]
    ginv2[1][1] = {(0, 0): 1 / eL**2, (0, 1): -H2_m * P2 / eL**2}
    ginv2[1][2] = {(0, 1): -h1_m * dP2_m / (eL**2 * r**2)}
    ginv2[2][1] = ginv2[1][2]
    ginv2[2][2] = {(0, 0): 1 / r**2, (0, 1): -(K_m * P2 + Gan_m * st**2) / r**2}
    ginv2[3][3] = {(0, 0): 1 / (r**2 * st**2), (0, 1): -(K_m * P2 - Gan_m * st**2) / (r**2 * st**2)}

    S1_m = wv**2 * ct**2 * H2_m * P2 + bv**2 * st**2 * (K_m * P2 + Gan_m * st**2) + 2 * wv * bv * ct * st / (eL * r) * h1_m * dP2_m
    u2_con = [
        {(0, 0): 1 / eN, (0, 1): -sp.Rational(1, 2) * H0_m * P2 / eN,
         (2, 0): sp.Rational(1, 2) * S / eN - Av * bv * st**2 / r,
         (2, 1): sp.Rational(1, 2) * S1_m / eN - sp.Rational(1, 4) * S * H0_m * P2 / eN},
        {(1, 0): -wv * ct / eL},
        {(1, 0): -bv * st / r},
        {},
    ]
    def dg2_p(ii, jj, kk):
        if kk in (0, 3) or not g2[ii][jj]: return {}
        fn = d_r2 if kk == 1 else d_th
        return {p: fn(val) for p, val in g2[ii][jj].items() if fn(val) != 0}
    Gam2 = [[[{} for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for mm in range(4):
        for ii in range(4):
            for jj in range(4):
                acc = {}
                for kk in range(4):
                    if not ginv2[mm][kk]: continue
                    t1 = p2_add(p2_add(dg2_p(kk, ii, jj), dg2_p(kk, jj, ii)), {p: -val for p, val in dg2_p(ii, jj, kk).items()})
                    if t1: acc = p2_add(acc, p2_mul(ginv2[mm][kk], {p: sp.Rational(1, 2) * val for p, val in t1.items()}))
                Gam2[mm][ii][jj] = {p: sp.expand(val) for p, val in acc.items() if val != 0}
    Du2 = [[{} for _ in range(4)] for _ in range(4)]
    for aa in range(4):
        for mm in range(4):
            acc = {}
            if aa == 1: acc = {p: d_r2(val) for p, val in u2_con[mm].items() if d_r2(val) != 0}
            elif aa == 2: acc = {p: d_th(val) for p, val in u2_con[mm].items() if d_th(val) != 0}
            for kk in range(4):
                if Gam2[mm][aa][kk] and u2_con[kk]: acc = p2_add(acc, p2_mul(Gam2[mm][aa][kk], u2_con[kk]))
            Du2[aa][mm] = {p: sp.expand(val) for p, val in acc.items() if val != 0}
    U2 = [[{} for _ in range(4)] for _ in range(4)]
    V2 = [[{} for _ in range(4)] for _ in range(4)]
    for b_i in range(4):
        for m_i in range(4):
            accU, accV = {}, {}
            for k_i in range(4):
                if ginv2[b_i][k_i] and Du2[k_i][m_i]: accU = p2_add(accU, p2_mul(ginv2[b_i][k_i], Du2[k_i][m_i]))
                if g2[m_i][k_i] and Du2[b_i][k_i]: accV = p2_add(accV, p2_mul(g2[m_i][k_i], Du2[b_i][k_i]))
            U2[b_i][m_i] = {p: sp.expand(val) for p, val in accU.items() if val != 0}
            V2[b_i][m_i] = {p: sp.expand(val) for p, val in accV.items() if val != 0}
    I1_2, I3_2 = {}, {}
    for b_i in range(4):
        for m_i in range(4):
            if U2[b_i][m_i] and V2[b_i][m_i]: I1_2 = p2_add(I1_2, p2_mul(U2[b_i][m_i], V2[b_i][m_i]))
            if Du2[b_i][m_i] and Du2[m_i][b_i]: I3_2 = p2_add(I3_2, p2_mul(Du2[b_i][m_i], Du2[m_i][b_i]))
    th2 = {}
    for aa in range(4): th2 = p2_add(th2, Du2[aa][aa])
    I2_2 = p2_mul(th2, th2)
    a2_con, a2_cov = [], []
    for mm in range(4):
        acc = {}
        for aa in range(4):
            if u2_con[aa] and Du2[aa][mm]: acc = p2_add(acc, p2_mul(u2_con[aa], Du2[aa][mm]))
        a2_con.append(acc)
    for mm in range(4):
        acc = {}
        for nn in range(4):
            if g2[mm][nn] and a2_con[nn]: acc = p2_add(acc, p2_mul(g2[mm][nn], a2_con[nn]))
        a2_cov.append(acc)
    I4_2 = {}
    for mm in range(4):
        if a2_con[mm] and a2_cov[mm]: I4_2 = p2_add(I4_2, p2_mul(a2_con[mm], a2_cov[mm]))

    K_v2_e0 = sp.expand(-(c1 * I1_2.get((2, 0), 0) + c2 * I2_2.get((2, 0), 0) + c3 * I3_2.get((2, 0), 0) - c4 * I4_2.get((2, 0), 0)))
    K_v2_e1 = sp.expand(-(c1 * I1_2.get((2, 1), 0) + c2 * I2_2.get((2, 1), 0) + c3 * I3_2.get((2, 1), 0) - c4 * I4_2.get((2, 1), 0)))
    L2_ae_e1 = sp.expand(eN * eL * r**2 * int_th_P(K_v2_e1 + sp.Rational(1, 2) * (H0_m + H2_m + 2 * K_m) * P2 * K_v2_e0, sp.Integer(1)) / (8 * G_s))
    L2_EH_e1 = sp.expand(sp.Rational(1, 16) / G_s * eN**3 / eL * Ap**2 * int_th_P(st**2 * ((sp.Rational(3, 2) * H0_m - sp.Rational(1, 2) * H2_m) * P2 - Gan_m * st**2), sp.Integer(1)))
    L2_cov_e1 = sp.expand((L2_ae_e1 + L2_EH_e1).subs(Ap, Ap_sol))
    sgr01_l2_shift_gauge_inv = (not L2_cov_e1.has(Av))

    exm_s = sp.Symbol("exm_s", real=True)
    L2_disf_cov_e1 = sp.expand(sp.pi * r**2 * eN * eL * (rho_s + P_s) * exm_s * int_th_P(sp.Rational(1, 2) * (H0_m + H2_m + 2 * K_m) * P2 * S + S1_m, sp.Integer(1)))

    # GR Hinderer check
    lamp_GR = sp.solve(B2.subs({c14: 0, phip_s: 0}), lamp)[0]
    dB1_GR = 8 * sp.pi * G_s * (2 * r * el_s * P_s + 2 * r**2 * el_s * lamp * P_s - r**2 * el_s * (rho_s + P_s) * nup) + 2 * el_s * lamp - 2 * nup - 2 * r * nupp_s
    nupp_GR = sp.solve(dB1_GR.subs(lamp, lamp_GR), nupp_s)[0]
    EL_diff_GR = sp.cancel(EL_diff.subs({c14: 0, a_s: 0, phip_s: 0, dpv: 0, dpp: 0, dppp: 0, nupp_s: nupp_GR, lamp: lamp_GR}))
    Q_Hind = -6 * el_s / r**2 + 4 * sp.pi * G_s * el_s * (5 * rho_s + 9 * P_s + (rho_s + P_s) / cs2_s) - 4 * nup**2
    Hind_std = r**2 * (H0pp + (2 / r + nup - lamp_GR) * H0p + Q_Hind * H0v)
    sgr01_l2_GR_hinderer_zero = (sp.cancel((EL_diff_GR - Hind_std).subs(P_s, P_from_B1.subs({c14: 0, phip_s: 0}))) == 0)

    bg_args_l2 = (r, nup, nupp_s, lamp, el_s, phip_s, rho_s, P_s, cs2_s, c14, a_s, G_s)
    evaluators = {
        "L2_dens": sp.lambdify(args_13, L2_red, "numpy"),
        "L4_dens": sp.lambdify(args_13, L4_red, "numpy"),
        "dL2_dnu": sp.lambdify(args_13, dL2_dnu, "numpy"),
        "dL2_dnup": sp.lambdify(args_13, dL2_dnup, "numpy"),
        "dL2_dlam": sp.lambdify(args_13, dL2_dlam, "numpy"),
        "dL2P2_dnu": sp.lambdify(args_13, dL2P2_dnu, "numpy"),
        "dL2P2_dnup": sp.lambdify(args_13, dL2P2_dnup, "numpy"),
        "dL2P2_dlam": sp.lambdify(args_13, dL2P2_dlam, "numpy"),
        "C_tail_2": sp.lambdify((M_s, W1_s, B1_s, c1, c2, c14), C_tail_2, "numpy"),
        "C_tail_4": sp.lambdify((M_s, W1_s, B1_s, c1, c14), C_tail_4, "numpy"),
        "sigma2_from_L4": sg_evaluators["sigma2_from_L4"],
        "brown_quartic_y2_coeff": fn_brown_quartic_y2_coeff,
        "L0_l0_O2": fn_L0_l0_O2,
        "l2_C_HH": sp.lambdify(bg_args_l2, sp.cancel(EL_diff.coeff(H0v)), "numpy"),
        "l2_C_Hp": sp.lambdify(bg_args_l2, sp.cancel(EL_diff.coeff(dpv)), "numpy"),
        "l2_C_pp": sp.lambdify(bg_args_l2, sp.cancel(EL_dp_ex.coeff(dpv)), "numpy"),
        "l2_C_pHp": sp.lambdify(bg_args_l2, sp.cancel(EL_dp_ex.coeff(H0p) / r), "numpy"),
        "l2_C_pH": sp.lambdify(bg_args_l2, sp.cancel(EL_dp_ex.coeff(H0v)), "numpy"),
        "l2_K_sol_src": sp.lambdify(bg_args_l2 + (H0v, H0p, dpv, dpp, Sv, Uv, JH2_sc), K_sol_src, "numpy"),
        "l2_EL_diff_SU": sp.lambdify(bg_args_l2 + (Sv, Sp_s, Uv, Up_s), EL_diff_src_SU, "numpy"),
        "l2_EL_dp_SU": sp.lambdify(bg_args_l2 + (Sv, Sp_s, Uv, Up_s), EL_dp_src_SU, "numpy"),
        "l2_EL_H0_4field": sp.lambdify(bg_args_l2 + (H0v, H0p, H0pp, H2v, H2p, Kv, Kp, Kpp, dpv, dpp), sp.expand(EL_H0.subs(phipp_s, phipp_from_B3)), "numpy"),
        "l2_EL_H2_4field": sp.lambdify(bg_args_l2 + (H0v, H0p, H2v, Kv, Kp, dpv, dpp), sp.expand(EL_H2.subs(phipp_s, phipp_from_B3)), "numpy"),
        "l2_EL_K_4field": sp.lambdify(bg_args_l2 + (H0v, H0p, H0pp, H2v, H2p, Kv, Kp, Kpp, dpv, dpp), sp.expand(EL_K.subs(phipp_s, phipp_from_B3)), "numpy"),
        "l2_EL_dp_4field": sp.lambdify(bg_args_l2 + (H0v, H0p, H2v, H2p, Kv, Kp, dpv, dpp, dppp), sp.expand(EL_dp_raw.subs(to_sym).subs(phipp_s, phipp_from_B3)), "numpy"),
        "l2_L4field": sp.lambdify((r, nup, el_s, phip_s, rho_s, P_s, cs2_s, c14, a_s, G_s, H0v, H0p, H2v, Kv, Kp, dpv, dpp), sp.expand(L_sf.subs(to_sym)), "numpy"),
        "l2_cov_ae": {
            nm: sp.lambdify(args_13, sp.expand(sp.diff(L2_cov_e1, sym)), "numpy")
            for nm, sym in [
                ("H0", H0_m), ("H0p", H0p_m), ("H2", H2_m), ("H2p", H2p_m),
                ("K", K_m), ("Kp", Kp_m), ("Gan", Gan_m), ("Ganp", Ganp_m),
                ("h1", h1_m), ("h1p", h1p_m),
            ]
        },
        "l2_cov_disf": {
            nm: sp.lambdify((r, eL, eN, wv, bv, rho_s, P_s, exm_s), sp.expand(sp.diff(L2_disf_cov_e1, sym)), "numpy")
            for nm, sym in [("H0", H0_m), ("H2", H2_m), ("K", K_m), ("Gan", Gan_m), ("h1", h1_m)]
        },
        "formulas_exact": formulas_exact,
    }

    # R3 exact symbolic proof: single-counted l=2 fluid-elimination contact C_h2 (pure Rational, zero Float atoms)
    Q_eff_s, J_eff_s, q_s, j_s = sp.symbols("Q_eff J_eff q j", real=True)
    D_s = sp.Symbol("D_h2", positive=True)
    dh_s_r3 = sp.Symbol("dh_h2", real=True)
    R_red_s = sp.Rational(1, 2) * J_eff_s * q_s
    C_h2_s = j_s**2 / (2 * D_s)
    dL4_l2_s = R_red_s + C_h2_s
    Form2_s = Q_eff_s + 2 * dL4_l2_s - C_h2_s
    L_full_r3 = Q_eff_s + J_eff_s * q_s - sp.Rational(1, 2) * D_s * dh_s_r3**2 + j_s * dh_s_r3
    dh_star_r3 = sp.solve(sp.diff(L_full_r3, dh_s_r3), dh_s_r3)[0]
    L_full_onshell_r3 = sp.together(L_full_r3.subs(dh_s_r3, dh_star_r3))
    r3_diff_1 = sp.together(Form2_s - (Q_eff_s + J_eff_s * q_s + C_h2_s))
    r3_diff_2 = sp.together(Form2_s - L_full_onshell_r3)
    sgr01_l2_r3_contact_single_count_zero = bool(
        sp.expand(sp.numer(r3_diff_1)) == 0
        and sp.expand(sp.numer(r3_diff_2)) == 0
        and not r3_diff_1.has(sp.Float)
        and not r3_diff_2.has(sp.Float)
    )

    sym_report = {
        "passed": bool(all([
            sgr01_l2_r3_contact_single_count_zero,
            brown_sym_zero,
            sgr01_l0_schur_identity_zero,
            sgr01_l0_E2_cancelled,
            sgr01_l0_hessian_dh2_exact_zero,
            sgr01_l0_hessian_onshell_P_match_zero,
            sgr01_l0_gamma2_witness_zero,
            sgr01_l2_euler_identity_zero,
            sgr01_l2_bianchi_EL_K_zero,
            sgr01_l2_sourced_K_sol_residual_zero,
            sgr01_l2_sourced_bianchi_EL_K_zero,
            sgr01_l2_shift_gauge_inv,
            sgr01_l2_GR_hinderer_zero,
        ])),
        "sgr04_brown_y2_coeff": str(brown_y2_coeff),
        "sgr04_brown_sym_zero": bool(brown_sym_zero),
        "sgr01_l0_schur_identity_zero": bool(sgr01_l0_schur_identity_zero),
        "sgr01_l0_E2_cancelled": bool(sgr01_l0_E2_cancelled),
        "sgr01_l0_hessian_dh2_exact_zero": bool(sgr01_l0_hessian_dh2_exact_zero),
        "sgr01_l0_hessian_onshell_P_match_zero": bool(sgr01_l0_hessian_onshell_P_match_zero),
        "sgr01_l0_gamma2_witness_zero": bool(sgr01_l0_gamma2_witness_zero),
        "sgr01_l2_euler_identity_zero": bool(sgr01_l2_euler_identity_zero),
        "sgr01_l2_bianchi_EL_K_zero": bool(sgr01_l2_bianchi_EL_K_zero),
        "sgr01_l2_sourced_K_sol_residual_zero": bool(sgr01_l2_sourced_K_sol_residual_zero),
        "sgr01_l2_sourced_bianchi_EL_K_zero": bool(sgr01_l2_sourced_bianchi_EL_K_zero),
        "sgr01_l2_shift_gauge_inv": bool(sgr01_l2_shift_gauge_inv),
        "sgr01_l2_GR_hinderer_zero": bool(sgr01_l2_GR_hinderer_zero),
        "sgr01_l2_r3_contact_single_count_zero": bool(sgr01_l2_r3_contact_single_count_zero),
    }
    return sym_report, evaluators


@dataclass(frozen=True)
class Couplings:
    alphaY: float = BENCH_ALPHA_Y
    c1: float = BENCH_C1
    c2: float = BENCH_C2
    c14: float = BENCH_C14
    c13: float = BENCH_C13
    G: float = 1.0

    @property
    def a(self) -> float:
        return math.sqrt(self.alphaY / (4.0 * PI)) if self.alphaY > 0.0 else 0.0

    @property
    def c3(self) -> float:
        return self.c13 - self.c1

    @property
    def c4(self) -> float:
        return self.c14 - self.c1

    @property
    def GE(self) -> float:
        return self.G / (1.0 - 0.5 * self.c14)

    def as_dict(self) -> Dict[str, float]:
        return {
            "alphaY": self.alphaY,
            "a": self.a,
            "a_squared": self.a**2,
            "c1": self.c1,
            "c2": self.c2,
            "c3": self.c3,
            "c4": self.c4,
            "c13": self.c13,
            "c14": self.c14,
            "G": self.G,
        }


class RelPolytrope:
    def __init__(self, gamma: float, K: float, name: str):
        self.gamma = float(gamma)
        self.K = float(K)
        self.name = name
        self.n_poly = 1.0 / (self.gamma - 1.0)

    def values(self, h: Any) -> Tuple[Any, Any, Any, Any]:
        hs = np.maximum(h, 0.0)
        exm = np.expm1(hs)
        q = exm / (self.n_poly + 1.0)
        q_pos = np.maximum(q, 0.0)
        nb = np.where(q_pos > 0.0, (q_pos / self.K) ** self.n_poly, 0.0)
        p = self.K * nb ** self.gamma
        eps = nb + self.n_poly * p
        cs2 = np.where(hs > 0.0, self.gamma * p / np.maximum(eps + p, 1e-300), 0.0)
        return eps, p, nb, cs2

    def eps_of_nb(self, nb: Any) -> Any:
        nb_pos = np.maximum(nb, 0.0)
        p = self.K * nb_pos ** self.gamma
        return nb_pos + self.n_poly * p


def static_coeff(r: Any, n: Any, phi: Any, psi: Any, eps: Any, p: Any, cp: Couplings):
    a, G, c = cp.a, cp.G, cp.c14
    rho = np.exp(-a * phi) * eps
    P = np.exp(-a * phi) * p
    H = 1.0 + r * n + c * r * r * n * n / 8.0 - r * r * psi * psi
    D = 1.0 + 8.0 * PI * G * r * r * P
    el = H / D
    Pp = -(rho + P) * n / 2.0 + a * rho * psi
    l0 = (n + c * r * n * n / 4.0 - 2.0 * r * psi * psi) / H - 8.0 * PI * G * (2.0 * r * P + r * r * Pp) / D
    ln = (r + c * r * r * n / 4.0) / H
    lq = -2.0 * r * r * psi / H
    sq = -(2.0 / r + n / 2.0) * psi - 4.0 * PI * G * a * el * rho
    l0 = (l0 + lq * sq) / (1.0 - lq * psi / 2.0)
    ln = ln / (1.0 - lq * psi / 2.0)
    num = -8.0 * PI * G * (rho + 3.0 * P) * r * r * el + (1.0 - c / 2.0) * (2.0 * r * n + r * r * n * n / 2.0) + (c / 2.0 - 1.0) * r * r * n * l0 / 2.0
    den = -(1.0 - c / 2.0) * r * r + (1.0 - c / 2.0) * r * r * n * ln / 2.0
    npp = num / den
    lp = l0 + ln * npp
    psip = sq + psi * lp / 2.0
    hp = -n / 2.0 + a * psi
    return npp, lp, psip, hp, el, rho, P



class Background:
    """6-state static TOV+scalar+aether background (bit-for-bit identical ODE to SGR v3)
    with post-integration of volume-mass and Newtonian binding-energy diagnostics."""

    def __init__(self, eos: RelPolytrope, hc: float, phic: float, cp: Couplings, r0: float = 1e-3, rtol: float = 3e-12):
        self.eos = eos
        self.hc = float(hc)
        self.phic = float(phic)
        self.cp = cp
        self.r0 = float(r0)
        self.rtol = float(rtol)
        ec, pc, bc, _ = eos.values(hc)
        ec, pc, bc = float(ec), float(pc), float(bc)
        rhoc = math.exp(-cp.a * phic) * ec
        Pc = math.exp(-cp.a * phic) * pc
        self.an = 8.0 * PI * cp.G * (rhoc + 3.0 * Pc) / (3.0 * (1.0 - cp.c14 / 2.0))
        self.bl = self.an - 8.0 * PI * cp.G * Pc
        self.q1 = -4.0 * PI * cp.G * cp.a * rhoc / 3.0
        y0 = [
            self.an * r0 * r0 / 2.0, self.an * r0,
            hc + (-self.an / 2.0 + cp.a * self.q1) * r0 * r0 / 2.0,
            phic + self.q1 * r0 * r0 / 2.0, self.q1 * r0,
            4.0 * PI * bc * r0**3 / 3.0,
        ]

        def rhs(r_val, y_val):
            nu, n, h, phi, psi, _ = y_val
            e, p, b, _ = eos.values(h)
            npp, _, psip, _, el, _, _ = static_coeff(r_val, n, phi, psi, float(e), float(p), cp)
            return [n, npp, -n / 2.0 + cp.a * psi, psi, psip, 4.0 * PI * r_val * r_val * math.sqrt(float(el)) * float(b)]

        def surface(r_val, y_val):
            return y_val[2]

        surface.terminal = True
        surface.direction = -1
        self.sol = solve_ivp(
            rhs, (r0, 500.0), y0, method="DOP853", rtol=rtol, atol=rtol * 1e-3,
            events=surface, dense_output=True, max_step=0.5,
        )
        if not self.sol.success or not len(self.sol.t_events[0]):
            raise RuntimeError("Static surface not reached: " + self.sol.message)
        self.R = float(self.sol.t_events[0][0])
        nu, n, h, phi, psi, mb = self.sol.y_events[0][0]
        yR = self.R * n
        self.k = float(psi / n)
        self.A = cp.c14 / 8.0 - self.k**2
        I = quad(lambda t: 1.0 / (1.0 + t + self.A * t * t), 0.0, yR, epsabs=2e-14, epsrel=2e-14)[0]
        H = 1.0 + yR + self.A * yR * yR
        self.nuinf = float(nu + I)
        self.phiinf = float(phi + self.k * I)
        self.phi_inf = self.phiinf
        self.Mmetric = float(self.R * yR / 2.0 * math.exp(-I / 2.0) / math.sqrt(H))
        self.m0 = self.Mmetric / cp.GE
        self.omega = -2.0 * self.k * self.Mmetric
        self.Qcal = -self.omega / cp.G
        self.alpha = self.Qcal / self.m0
        self.Mb = float(mb)
        self.C = self.Mmetric / self.R
        self.yR = float(yR)
        self.I_R = float(I)
        self.ext = None

        # Post-integrate diagnostic volume-mass and Newtonian binding-energy integrals without altering self.sol
        def rhs_diag(r_val, yd):
            st = self.sol.sol(r_val)
            nu_v, n_v, h_v, phi_v, psi_v = st[:5]
            e_v, p_v, _, _ = eos.values(max(float(h_v), 0.0))
            _, _, _, _, el_v, rho_v, P_v = static_coeff(r_val, float(n_v), float(phi_v), float(psi_v), float(e_v), float(p_v), cp)
            dV = 4.0 * PI * r_val * r_val * math.sqrt(float(el_v))
            N_v = math.exp(float(nu_v) / 2.0)
            mN_v = yd[2]
            return [dV * N_v * rho_v, dV * N_v * P_v, 4.0 * PI * r_val * r_val * rho_v, 4.0 * PI * r_val * rho_v * mN_v]

        yd0 = [4.0 * PI * rhoc * r0**3 / 3.0, 4.0 * PI * Pc * r0**3 / 3.0, 4.0 * PI * rhoc * r0**3 / 3.0, 0.0]
        sol_d = solve_ivp(rhs_diag, (r0, self.R), yd0, method="DOP853", rtol=rtol, atol=rtol * 1e-3, max_step=0.5)
        ir, ip, _, omN = sol_d.y[:, -1]
        norm = math.exp(-self.nuinf / 2.0)
        self.Irho = float(ir * norm)
        self.Ip = float(ip * norm)
        self.Omega_N = float(omN)
        self.Omega_N_over_m0 = float(self.Omega_N / self.m0)
        self.volume_mass_rel_residual = float(abs((self.m0 - self.Irho - 3.0 * self.Ip) / self.m0))
        self.scalar_gauss_abs_residual_km = float(abs(self.omega - cp.G * cp.a * self.Irho))
        assert_all_finite(
            [self.R, self.Mmetric, self.m0, self.Mb, self.phiinf, self.volume_mass_rel_residual, self.scalar_gauss_abs_residual_km],
            "Background",
        )

    def ensure_ext(self, rmax: float) -> None:
        if rmax <= self.R:
            return
        if self.ext is not None and self.ext.t[-1] >= math.log(rmax) - 1e-12:
            return

        def erhs(_, z):
            y, _ = z
            H = 1.0 + y + self.A * y * y
            return [-y * H, -y]

        self.ext = solve_ivp(
            erhs,
            (math.log(self.R), math.log(rmax * 1.00001)),
            [self.yR, self.I_R],
            rtol=3e-13, atol=1e-15, method="DOP853", dense_output=True, max_step=0.1,
        )
        if not self.ext.success:
            raise RuntimeError("Exterior integration failed: " + self.ext.message)

    def fields(self, r: Any):
        scalar_in = np.isscalar(r)
        rr = np.atleast_1d(np.asarray(r, dtype=float))
        vals = np.zeros((10, rr.size))
        inside = rr <= self.R
        if inside.any():
            ri = rr[inside]
            st = self.sol.sol(ri)
            nu, n, h, phi, psi = st[:5]
            e, p, _, cs2 = self.eos.values(h)
            npp, lp, _, _, el, rho, P = static_coeff(ri, n, phi, psi, e, p, self.cp)
            eN_norm = np.exp((nu - self.nuinf) / 2.0)
            vals[:, inside] = [n, npp, np.sqrt(el), lp, phi, rho, P, psi, eN_norm, cs2]
        if (~inside).any():
            ro = rr[~inside]
            self.ensure_ext(float(np.max(ro)) * 1.001)
            y, Iy = self.ext.sol(np.log(ro))
            H = 1.0 + y + self.A * y * y
            n = y / ro
            npp = -y * (H + 1.0) / (ro * ro)
            lp = -y * (1.0 + 2.0 * self.A * y) / ro
            eN_norm = np.exp(-Iy / 2.0)
            ph = self.phi_inf - self.k * Iy
            vals[:, ~inside] = [n, npp, np.sqrt(H), lp, ph, np.zeros_like(n), np.zeros_like(n), self.k * n, eN_norm, np.zeros_like(n)]
        if scalar_in:
            return tuple(float(vals[k, 0]) for k in range(10))
        return tuple(vals[k] for k in range(10))


def ea_asymptotic_coeffs(M: float, c1: float, c2: float, c14: float) -> Dict[str, float]:
    denom_1 = 2.0 * c1 * c2 - c1 - c2
    w1_0 = (4.0 * M * c1 * c2 + M * c1 - M * c14 - 2.0 * M * c2) / denom_1
    w1_b = (-4.0 * c1 * c2 + 2.0 * c2) / denom_1
    d_b2 = 8.0 * c1 * c2**2 - 4.0 * c1 * c2 - 4.0 * c2**2
    b2_0 = (
        2.0 * M**2 * c1 * c14 * c2**2 + M**2 * c1 * c14 * c2 - M**2 * c1 * c14 + 15.0 * M**2 * c1 * c2
        + 2.0 * M**2 * c14**2 * c2 - M**2 * c14**2 - M**2 * c14 * c2**2 - 9.0 * M**2 * c14 * c2
    ) / d_b2
    b2_b = (-10.0 * M * c1 * c2 + 2.0 * M * c14 * c2) / d_b2
    d_w2 = 8.0 * c1**2 * c2**2 - 4.0 * c1**2 * c2 - 4.0 * c1 * c2**2
    w2_0 = (
        6.0 * M**2 * c1**2 * c14 * c2**2 - M**2 * c1**2 * c14 * c2 - M**2 * c1**2 * c14
        + 74.0 * M**2 * c1**2 * c2**2 + 23.0 * M**2 * c1**2 * c2 + 12.0 * M**2 * c1 * c14**2 * c2**2
        - 4.0 * M**2 * c1 * c14**2 * c2 - M**2 * c1 * c14**2 - 37.0 * M**2 * c1 * c14 * c2**2
        - 16.0 * M**2 * c1 * c14 * c2 - 37.0 * M**2 * c1 * c2**2 - 6.0 * M**2 * c14**2 * c2**2
        + 3.0 * M**2 * c14**2 * c2 + 17.0 * M**2 * c14 * c2**2
    ) / d_w2
    w2_b = (
        -52.0 * M * c1**2 * c2**2 - 14.0 * M * c1**2 * c2 + 4.0 * M * c1 * c14 * c2**2
        + 6.0 * M * c1 * c14 * c2 + 26.0 * M * c1 * c2**2 - 2.0 * M * c14 * c2**2
    ) / d_w2
    wt1_0 = w1_0 - M
    wt1_b = w1_b
    wt2_0 = w2_0 - M * w1_0 - (0.5 + 0.25 * c14) * M**2
    wt2_b = w2_b - M * w1_b
    b1_tp = -(2.0 * c14 * c2 - c14 - 3.0 * c2) / (2.0 * c2) * M
    return {
        "wt1_0": wt1_0, "wt1_b": wt1_b, "wt2_0": wt2_0, "wt2_b": wt2_b,
        "b2_0": b2_0, "b2_b": b2_b, "b1_tp": b1_tp,
    }




def sigma_from_b1(b1: float, M: float, c1: float, c2: float, c14: float) -> float:
    b1_tp = -(2.0 * c14 * c2 - c14 - 3.0 * c2) / (2.0 * c2) * M
    pref = (c1 * c2) / ((1.0 - 0.5 * c14) * (2.0 * c1 * c2 - c1 - c2))
    return float(pref * (b1 - b1_tp) / M)


# =============================================================================
# O(v) Boost BVP (collocation + DOP853 shooting) & shift-eliminated L4_direct
# =============================================================================
def solve_boost_and_sigma2(
    bg: Background,
    evaluators: Dict[str, Any],
    rmax_mult: float = 600.0,
    tol: float = 1e-10,
    n_quad: int = 800,
    method: str = "collocation",
    return_sol: bool = False,
) -> Dict[str, Any]:
    cp = bg.cp
    R = bg.R
    r0 = bg.r0
    rm = R * rmax_mult
    bg.ensure_ext(rm)

    ec, pc, _, _ = bg.eos.values(bg.hc)
    rhoc = math.exp(-cp.a * bg.phic) * float(ec)
    Pc = math.exp(-cp.a * bg.phic) * float(pc)
    Dw = -8.0 * PI * cp.G * (rhoc + Pc) * math.expm1(2.0 * cp.a * bg.phic) / cp.c2
    c1, c2, c14 = cp.c1, cp.c2, cp.c14
    cw = 2.0 * (4 * c1 * c2 + c1 - 2 * c2) / (c2 * (2 * c1 - 1.0))
    cb = 2.0 * (2 * c1 * c2 + 3 * c1 - c2) / (c2 * (2 * c1 - 1.0))
    c0 = 0.5 * (
        4 * Dw * c1 * c2 - 2 * Dw * c2 + 6 * bg.an * c1 * c14 - 2 * bg.an * c1 * c2 - 2 * bg.an * c1
        - bg.an * c14 + bg.an * c2 + 4 * bg.bl * c1 * c2 - 2 * bg.bl * c1 - 2 * bg.bl * c2
    ) / (c2 * (2 * c1 - 1.0))
    z = ea_asymptotic_coeffs(bg.Mmetric, c1, c2, c14)
    z["b2_0"] += -0.5 * bg.omega**2
    v0 = np.array([
        1.0 + z["wt1_0"] / rm + z["wt2_0"] / rm**2,
        -z["wt1_0"] / rm - 2 * z["wt2_0"] / rm**2,
        -1.0 + z["b2_0"] / rm**2,
        -2 * z["b2_0"] / rm**2,
    ])
    vb = np.array([
        z["wt1_b"] / rm + z["wt2_b"] / rm**2,
        -z["wt1_b"] / rm - 2 * z["wt2_b"] / rm**2,
        1.0 / rm + z["b2_b"] / rm**2,
        -1.0 / rm - 2 * z["b2_b"] / rm**2,
    ])
    v3 = np.array([2.0, -6.0, 1.0, -3.0])

    def logco(t):
        rr = np.exp(t)
        n, npp, eL, lp, phi, rho, P, psi, eN, cs2 = bg.fields(rr)
        co = stable_log_coeffs(c1, c2, c14, rr * n, rr * rr * npp, rr * lp, eL - 1.0)
        pot = 8.0 * PI * cp.G * rr * rr * eL**2 * (rho + P) * np.expm1(2.0 * cp.a * phi)
        return co, -pot / c2, -pot * (1.0 - 2.0 * c1) / c1

    def fun(t, Y):
        (A, D, B, C, E, H, J, K), pw, pb = logco(t)
        w, p, b, q = Y
        tot = w + b
        return np.array([p, A * tot + D * b + (1 + B) * p + C * q + pw * w, q, E * tot + H * w + J * p + (1 + K) * q + pb * b])

    def funjac(t, Y):
        (A, D, B, C, E, H, J, K), pw, pb = logco(t)
        out = np.zeros((4, 4, len(t)))
        out[0, 1] = 1.0
        out[2, 3] = 1.0
        out[1, 0] = A + pw
        out[1, 1] = 1 + B
        out[1, 2] = A + D
        out[1, 3] = C
        out[3, 0] = E + H
        out[3, 1] = J
        out[3, 2] = E + pb
        out[3, 3] = 1 + K
        return out

    ti = np.linspace(math.log(r0), math.log(R), n_quad + 1)
    te = np.linspace(math.log(R), math.log(rm), n_quad + 1)
    sol_obj = None
    collocation_ode_res = 0.0
    shooting_match_res = 0.0
    shooting_ode_defect = 0.0

    if method == "collocation":
        Ns = null_space(np.column_stack([vb, v3]).T).T
        B0 = np.array([[1.0, -0.5, 1.0, -0.5], [-c0, cw / (2 * r0 * r0) + c0 / 2.0, 0.0, cb / (2 * r0 * r0)]])
        B0[1] /= np.linalg.norm([cw, cb])

        def bc(Y0, Y1):
            return np.r_[B0 @ Y0, Ns @ (Y1 - v0)]

        def bcjac(Y0, Y1):
            return np.vstack([B0, np.zeros((2, 4))]), np.vstack([np.zeros((2, 4)), Ns])

        mesh = np.unique(np.r_[
            np.linspace(math.log(r0), math.log(R), max(200, n_quad // 2)),
            np.linspace(math.log(R), math.log(rm), max(180, n_quad // 3))[1:],
        ])
        Y_init = np.tile([1.0, 0.0, -1.0, 0.0], (len(mesh), 1)).T
        sol = solve_bvp(fun, bc, mesh, Y_init, tol=tol, bc_tol=1e-13, max_nodes=25000, bc_jac=bcjac, fun_jac=funjac)
        if not sol.success:
            raise RuntimeError("Collocation boost BVP failed: " + sol.message)
        sol_obj = sol
        end = sol.y[:, -1]
        b1, _ = np.linalg.lstsq(np.column_stack([vb, v3]), end - v0, rcond=None)[0]
        Yi = sol.sol(ti)
        Ye = sol.sol(te)
        collocation_ode_res = float(np.max(sol.rms_residuals))
        max_bc_res = float(np.max(np.abs(bc(sol.y[:, 0], end))))
    elif method == "shooting":
        nn = cw * cw + cb * cb
        w2 = c0 * cw / nn
        b2 = c0 * cb / nn
        ic1 = np.array([1.0 + w2 * r0 * r0, 2 * w2 * r0 * r0, -1.0 + b2 * r0 * r0, 2 * b2 * r0 * r0])
        ic2 = np.array([-cb * r0 * r0, -2 * cb * r0 * r0, cw * r0 * r0, 2 * cw * r0 * r0]) / math.sqrt(nn)

        def rhs(t, y):
            return fun(np.array([t]), y[:, None])[:, 0]

        si1 = solve_ivp(rhs, (math.log(r0), math.log(R)), ic1, method="DOP853", rtol=tol * 0.02, atol=tol * 1e-5, dense_output=True)
        si2 = solve_ivp(rhs, (math.log(r0), math.log(R)), ic2, method="DOP853", rtol=tol * 0.02, atol=tol * 1e-5, dense_output=True)
        se0 = solve_ivp(rhs, (math.log(rm), math.log(R)), v0, method="DOP853", rtol=tol * 0.02, atol=tol * 1e-5, dense_output=True)
        seb = solve_ivp(rhs, (math.log(rm), math.log(R)), vb, method="DOP853", rtol=tol * 0.02, atol=tol * 1e-5, dense_output=True)
        se3 = solve_ivp(rhs, (math.log(rm), math.log(R)), v3, method="DOP853", rtol=tol * 0.02, atol=tol * 1e-5, dense_output=True)
        for s_obj in (si1, si2, se0, seb, se3):
            if not s_obj.success:
                raise RuntimeError("Shooting IVP failed: " + s_obj.message)
        MM = np.column_stack([si1.y[:, -1], si2.y[:, -1], -seb.y[:, -1], -se3.y[:, -1]])
        norms = np.linalg.norm(MM, axis=0)
        cs = np.linalg.solve(MM / norms, se0.y[:, -1]) / norms
        b1 = float(cs[2])
        Yi = cs[0] * si1.sol(ti) + cs[1] * si2.sol(ti)
        Ye = se0.sol(te) + cs[2] * seb.sol(te) + cs[3] * se3.sol(te)
        shooting_match_res = float(np.max(np.abs(MM @ cs - se0.y[:, -1])))
        max_bc_res = shooting_match_res
        # Explicit pointwise ODE defect on interior & exterior grids using 4th-order central finite difference on dense output
        ht_i = 1e-3
        ti_mid = ti[4:-4]
        dYi = (
            -(cs[0] * si1.sol(ti_mid + 2 * ht_i) + cs[1] * si2.sol(ti_mid + 2 * ht_i))
            + 8.0 * (cs[0] * si1.sol(ti_mid + ht_i) + cs[1] * si2.sol(ti_mid + ht_i))
            - 8.0 * (cs[0] * si1.sol(ti_mid - ht_i) + cs[1] * si2.sol(ti_mid - ht_i))
            + (cs[0] * si1.sol(ti_mid - 2 * ht_i) + cs[1] * si2.sol(ti_mid - 2 * ht_i))
        ) / (12.0 * ht_i)
        def_i = float(np.max(np.abs(dYi - fun(ti_mid, Yi[:, 4:-4]))))
        te_mid = te[4:-4]
        dYe = (
            -(se0.sol(te_mid + 2 * ht_i) + cs[2] * seb.sol(te_mid + 2 * ht_i) + cs[3] * se3.sol(te_mid + 2 * ht_i))
            + 8.0 * (se0.sol(te_mid + ht_i) + cs[2] * seb.sol(te_mid + ht_i) + cs[3] * se3.sol(te_mid + ht_i))
            - 8.0 * (se0.sol(te_mid - ht_i) + cs[2] * seb.sol(te_mid - ht_i) + cs[3] * se3.sol(te_mid - ht_i))
            + (se0.sol(te_mid - 2 * ht_i) + cs[2] * seb.sol(te_mid - 2 * ht_i) + cs[3] * se3.sol(te_mid - 2 * ht_i))
        ) / (12.0 * ht_i)
        def_e = float(np.max(np.abs(dYe - fun(te_mid, Ye[:, 4:-4]))))
        shooting_ode_defect = max(def_i, def_e)
    else:
        raise ValueError(f"Unknown boost BVP method: {method}")

    sigma = sigma_from_b1(float(b1), bg.Mmetric, c1, c2, c14)

    def integrate_seg(t_arr: np.ndarray, Y_arr: np.ndarray, is_int: bool) -> Tuple[float, float, float, float]:
        rr = np.exp(t_arr)
        n, _, eL, lp, phi, rho, P, _, eN, cs2 = bg.fields(rr)
        wtv, p_t, bv, q_t = Y_arr
        wtp = p_t / rr
        bp = q_t / rr
        a_args = (rr, 0.5 * n, 0.5 * lp, eL, eN, wtv, wtp, bv, bp, c1, c2, c14, cp.G)
        l2_ae = evaluators["L2_dens"](*a_args)
        l4_ae = evaluators["L4_dens"](*a_args)
        if is_int:
            S_avg = (1.0 / 3.0) * wtv**2 + (2.0 / 3.0) * bv**2
            S2_avg = 0.2 * wtv**4 + (4.0 / 15.0) * wtv**2 * bv**2 + (8.0 / 15.0) * bv**4
            exm = np.expm1(2.0 * cp.a * phi)
            l2_disf = +0.5 * 4.0 * PI * rr**2 * eN * eL * (rho + P) * exm * S_avg
            # SG02 EXACT fixed-current Brown matter quartic term: +(1/8)*(1 - c_s^2)*(rho + P)*y^2
            # SGR04: single-source canonical Brown quartic coefficient evaluator
            brown_c2 = evaluators["brown_quartic_y2_coeff"](cs2)
            l4_brown = brown_c2 * 4.0 * PI * rr**2 * eN * eL * (rho + P) * (exm**2) * S2_avg
            return (
                float(simpson(rr * l2_ae, x=t_arr)),
                float(simpson(rr * l2_disf, x=t_arr)),
                float(simpson(rr * l4_ae, x=t_arr)),
                float(simpson(rr * l4_brown, x=t_arr)),
            )
        return (
            float(simpson(rr * l2_ae, x=t_arr)),
            0.0,
            float(simpson(rr * l4_ae, x=t_arr)),
            0.0,
        )

    l2_ae_i, l2_disf_i, l4_ae_i, l4_brown_i = integrate_seg(ti, Yi, True)
    l2_ae_e, _, l4_ae_e, _ = integrate_seg(te, Ye, False)
    W1 = z["wt1_0"] + z["wt1_b"] * float(b1)
    l2_tail = float(evaluators["C_tail_2"](bg.Mmetric, W1, float(b1), c1, c2, c14)) / (cp.G * rm)
    l4_tail = float(evaluators["C_tail_4"](bg.Mmetric, W1, float(b1), c1, c14)) / (cp.G * rm)

    L2_tot = l2_ae_i + l2_ae_e + l2_tail + l2_disf_i
    L4_aether_bulk = l4_ae_i + l4_ae_e
    L4_no_tail = L4_aether_bulk + l4_brown_i
    L4_direct = L4_aether_bulk + l4_brown_i + l4_tail
    sigma_action = 2.0 * L2_tot / bg.m0

    # SG04: Single-source numerical sigma^(2) from formulas_exact["sigma2_from_L4_tot"]
    sigma2_direct = float(evaluators["sigma2_from_L4"](L4_direct, bg.m0, sigma))
    sigma2_direct_no_tail = float(evaluators["sigma2_from_L4"](L4_no_tail, bg.m0, sigma))

    res: Dict[str, Any] = {
        "sigma": float(sigma),
        "sigma_action": float(sigma_action),
        "action_vs_gauss_rel_diff": float(abs(sigma_action - sigma) / abs(sigma)) if abs(sigma) > 1e-30 else 0.0,
        "sigma2_direct": float(sigma2_direct),
        "sigma2_direct_no_tail": float(sigma2_direct_no_tail),
        "L2_tot": float(L2_tot),
        "L4_direct": float(L4_direct),
        "L4_aether_bulk": float(L4_aether_bulk),
        "L4_tail": float(l4_tail),
        "L4_brown_matter": float(l4_brown_i),
        "collocation_max_ode_residual": float(collocation_ode_res),
        "shooting_surface_match_residual": float(shooting_match_res),
        "shooting_pointwise_ode_defect": float(shooting_ode_defect),
        "max_bc_residual": float(max_bc_res),
        "method": method,
        "rmax_over_R": float(rmax_mult),
        "n_quad": int(n_quad),
    }
    assert_all_finite(res, f"boost_{method}")
    if return_sol:
        res["_sol"] = sol_obj
        res["_ti"] = ti
        res["_te"] = te
    return res


# =============================================================================

def verify_brown_independent_thermo(bg: Background, boost_res: Dict[str, Any], evaluators: Dict[str, Any]) -> Dict[str, float]:
    """
    SGR04 independent check: directly differentiate -eps(n0 * sqrt(1 - y)) wrt y
    at O(y^2) using eos.eps_of_nb() (4th-order central finite difference), and
    compare both the local coefficient and the integrated L4_brown_matter against
    the live numerical values.
    """
    ti = boost_res["_ti"]
    rr = np.exp(ti)
    _, _, eL, _, phi, rho, P, _, eN, cs2 = bg.fields(rr)
    st = bg.sol.sol(rr)
    h_arr = np.maximum(st[2], 0.0)
    _, _, nb_arr, _ = bg.eos.values(h_arr)

    dy = 1e-4
    # 4th-order central FD for (1/2) d^2/dy^2 [ -eps(nb * sqrt(1 - y)) ] at y = 0
    f0 = -bg.eos.eps_of_nb(nb_arr)
    fp1 = -bg.eos.eps_of_nb(nb_arr * math.sqrt(1.0 - dy))
    fm1 = -bg.eos.eps_of_nb(nb_arr * math.sqrt(1.0 + dy))
    fp2 = -bg.eos.eps_of_nb(nb_arr * math.sqrt(1.0 - 2.0 * dy))
    fm2 = -bg.eos.eps_of_nb(nb_arr * math.sqrt(1.0 + 2.0 * dy))
    c2_num_eps = 0.5 * (-fp2 + 16.0 * fp1 - 30.0 * f0 + 16.0 * fm1 - fm2) / (12.0 * dy**2)
    c2_num_dens = np.exp(-bg.cp.a * phi) * c2_num_eps

    mask = cs2 > 1e-6
    c2_coeff_fd = np.where(mask, c2_num_dens / np.maximum(rho + P, 1e-300), 0.0)
    c2_coeff_canon = evaluators["brown_quartic_y2_coeff"](cs2)
    max_coeff_rel = float(np.max(np.abs(c2_coeff_fd[mask] - c2_coeff_canon[mask]) / np.maximum(np.abs(c2_coeff_canon[mask]), 1e-30)))

    wtv, _, bv, _ = boost_res["_sol"].sol(ti)
    S2_avg = 0.2 * wtv**4 + (4.0 / 15.0) * wtv**2 * bv**2 + (8.0 / 15.0) * bv**4
    exm = np.expm1(2.0 * bg.cp.a * phi)
    l4_brown_indep = float(simpson(rr * (4.0 * PI * rr**2 * eN * eL * c2_num_dens * (exm**2) * S2_avg), x=ti))
    l4_brown_live = float(boost_res["L4_brown_matter"])
    if abs(l4_brown_indep) > 1e-30:
        int_rel = abs(l4_brown_live - l4_brown_indep) / abs(l4_brown_indep)
    else:
        int_rel = abs(l4_brown_live - l4_brown_indep)
    return {
        "max_coeff_rel_err": float(max_coeff_rel),
        "L4_brown_indep": float(l4_brown_indep),
        "L4_brown_live": float(l4_brown_live),
        "L4_brown_rel_err": float(int_rel),
    }


def fd4_5pt_dt(y_arr: np.ndarray, t_arr: np.ndarray) -> np.ndarray:
    """4th-order 5-point centred finite difference d/dt on a uniform t grid.

    Interior points use the centred stencil; the two points next to each end
    use 4th-order one-sided stencils. Every residual slice used below skips
    the first and last 10 points, so only centred-stencil values are read there.
    """
    y_arr = np.asarray(y_arr, dtype=float)
    h = float(t_arr[1] - t_arr[0])
    out = np.full_like(y_arr, np.nan)
    out[2:-2] = (y_arr[:-4] - 8.0 * y_arr[1:-3] + 8.0 * y_arr[3:-1] - y_arr[4:]) / (12.0 * h)
    # 4th-order one-sided 5-point formulas at the two points next to each end
    # (used only by the Form 2 quadrature; residual slices skip the first/last 10 points)
    y = y_arr
    out[1] = (-3.0 * y[0] - 10.0 * y[1] + 18.0 * y[2] - 6.0 * y[3] + y[4]) / (12.0 * h)
    out[-2] = (3.0 * y[-1] + 10.0 * y[-2] - 18.0 * y[-3] + 6.0 * y[-4] - y[-5]) / (12.0 * h)
    out[0] = (-25.0 * y[0] + 48.0 * y[1] - 36.0 * y[2] + 16.0 * y[3] - 3.0 * y[4]) / (12.0 * h)
    out[-1] = (25.0 * y[-1] - 48.0 * y[-2] + 36.0 * y[-3] - 16.0 * y[-4] + 3.0 * y[-5]) / (12.0 * h)
    return out


def solve_psi2_sgr(
    bg: Background,
    boost_res: Dict[str, Any],
    evaluators: Dict[str, Any],
    eps_fd: float = 1e-4,
    ode_rtol: float = 3e-12,
) -> Dict[str, Any]:
    """
    SGR01-SGR03 unified coupled even-parity response solver:
      1) Coupled l=0 (metric + scalar + fluid) at fixed M_b and phi(oo)=0, with
         CONSISTENT SOURCED metric reconstruction e^{2 lam} = (H - eps*S_lam)/D
         in eval_L2_on_pert(), verified against BOTH Form 1 (0.5*<Psi, J2>) and
         Form 2 (exact quadratic Hessian L0_l0_O2 + <Psi, J2>), plus explicit
         Routh/Schur quartic contact term verification.
      2) Coupled l=2 4-ODE (H0, r*H0', dp, r*dp') 2-domain shooting BVP from the
         exact same 4D static action (including J_H0 - J_H2 and J_phi2), verified
         against Form 2 using the exact 4-field quadratic action L_4field.
    """
    cp, eos = bg.cp, bg.eos
    R, r0 = bg.R, bg.r0
    rm = R * float(boost_res["rmax_over_R"])
    sol_b = boost_res["_sol"]
    ti, te = boost_res["_ti"], boost_res["_te"]
    c1v, c2v, c14v = cp.c1, cp.c2, cp.c14

    def get_l0_sources(t_arr: np.ndarray, is_int: bool):
        rr = np.exp(t_arr)
        n, _, eLv, lp, phi, rho, P, _, eNv, cs2 = bg.fields(rr)
        wtv, pt, bv, qt = sol_b.sol(t_arr)
        a_args = (rr, 0.5 * n, 0.5 * lp, eLv, eNv, wtv, pt / rr, bv, qt / rr, c1v, c2v, c14v, cp.G)
        p_nu = evaluators["dL2_dnu"](*a_args)
        p_nup = evaluators["dL2_dnup"](*a_args)
        J_nu_ae = p_nu - np.gradient(p_nup, t_arr) / rr
        J_lam_ae = evaluators["dL2_dlam"](*a_args)
        if is_int:
            S_avg = (1.0 / 3.0) * wtv**2 + (2.0 / 3.0) * bv**2
            exm = np.expm1(2.0 * cp.a * phi)
            pref = 4.0 * PI * rr**2 * eNv * eLv
            l2_disf_dens = 0.5 * pref * (rho + P) * exm * S_avg
            J_nu = J_nu_ae + l2_disf_dens
            J_lam = J_lam_ae - cs2 * l2_disf_dens
            # Eulerian fixed-h lambda derivative of L2 = J_lam_ae + l2_disf_dens
            J_lam_euler = J_lam_ae + l2_disf_dens
            J_phi = pref * cp.a * (rho + P) * 0.5 * (np.exp(2.0 * cp.a * phi) + 1.0) * S_avg
            fh = 0.5 * (1.0 + cs2) * exm * S_avg
            dfh_dr = np.gradient(fh, t_arr) / rr
            J_h = np.where(cs2 > 1e-14, pref * ((rho + P) / np.maximum(cs2, 1e-300)) * fh, 0.0)
        else:
            J_nu, J_lam, J_lam_euler = J_nu_ae, J_lam_ae, J_lam_ae
            J_phi = np.zeros_like(rr)
            dfh_dr = np.zeros_like(rr)
            J_h = np.zeros_like(rr)
        S_lam = 2.0 * cp.G * (eLv / eNv) * J_lam
        S_nu = 2.0 * cp.G * (eLv / eNv) * J_nu
        S_phi = cp.G * (eLv / eNv) / (rr**2) * J_phi
        dSlam_dr = np.gradient(S_lam, t_arr) / rr
        return S_lam, dSlam_dr, S_nu, S_phi, dfh_dr, J_nu, J_lam, J_lam_euler, J_phi, J_h

    Sl_i, dSl_i, Sn_i, Sp_i, dfh_i, Jnu_i, Jlam_i, JlamE_i, Jphi_i, Jh_i = get_l0_sources(ti, True)
    Sl_e, dSl_e, Sn_e, _, _, Jnu_e, Jlam_e, JlamE_e, _, _ = get_l0_sources(te, False)

    sp_Sl_i, sp_dSl_i, sp_Sn_i, sp_Sp_i, sp_dfh_i = [CubicSpline(ti, arr) for arr in (Sl_i, dSl_i, Sn_i, Sp_i, dfh_i)]
    sp_Sl_e, sp_dSl_e, sp_Sn_e = [CubicSpline(te, arr) for arr in (Sl_e, dSl_e, Sn_e)]

    def solve_perturbed_bg(hc_in: float, phic_in: float, eps_val: float):
        a, G, c = cp.a, cp.G, cp.c14

        def coeff_pert(r_v, n_v, phi_v, psi_v, eps_e, p_e, is_int):
            rho = math.exp(-a * phi_v) * eps_e
            P = math.exp(-a * phi_v) * p_e
            lt = math.log(max(r_v, r0))
            if is_int:
                lt_c = min(lt, math.log(R))
                sl, dsl, sn, sp_v, dfh = float(sp_Sl_i(lt_c)), float(sp_dSl_i(lt_c)), float(sp_Sn_i(lt_c)), float(sp_Sp_i(lt_c)), float(sp_dfh_i(lt_c))
            else:
                lt_c = min(max(lt, math.log(R)), math.log(rm))
                sl, dsl, sn, sp_v, dfh = float(sp_Sl_e(lt_c)), float(sp_dSl_e(lt_c)), float(sp_Sn_e(lt_c)), 0.0, 0.0
            H = 1.0 + r_v * n_v + c * r_v * r_v * n_v * n_v / 8.0 - r_v * r_v * psi_v * psi_v - eps_val * sl
            D = 1.0 + 8.0 * PI * G * r_v * r_v * P
            el = H / D
            Pp = (rho + P) * (-n_v / 2.0 + eps_val * dfh) + a * rho * psi_v
            l0 = (n_v + c * r_v * n_v * n_v / 4.0 - 2.0 * r_v * psi_v * psi_v - eps_val * dsl) / H - 8.0 * PI * G * (2.0 * r_v * P + r_v * r_v * Pp) / D
            ln = (r_v + c * r_v * r_v * n_v / 4.0) / H
            lq = -2.0 * r_v * r_v * psi_v / H
            sq = -(2.0 / r_v + n_v / 2.0) * psi_v - 4.0 * PI * G * a * el * rho - eps_val * sp_v
            l0 = (l0 + lq * sq) / (1.0 - lq * psi_v / 2.0)
            ln = ln / (1.0 - lq * psi_v / 2.0)
            A_lp = r_v * (1.0 + c * r_v * n_v / 4.0)
            rhs_nu = 8.0 * PI * G * rho * r_v * r_v * el - (el - 1.0) + r_v * r_v * psi_v * psi_v + c * (r_v * n_v + r_v * r_v * n_v * n_v / 8.0) - eps_val * sn
            npp = (rhs_nu - A_lp * l0) / (A_lp * ln - 0.5 * c * r_v * r_v)
            lp = l0 + ln * npp
            psip = sq + psi_v * lp / 2.0
            hp = -n_v / 2.0 + a * psi_v + eps_val * dfh
            return npp, lp, psip, hp, el

        ec0, pc0, bc0, _ = eos.values(hc_in)
        rhoc0, Pc0 = math.exp(-a * phic_in) * float(ec0), math.exp(-a * phic_in) * float(pc0)
        sp0 = float(sp_Sp_i(math.log(r0)))
        an0 = 8.0 * PI * G * (rhoc0 + 3.0 * Pc0) / (3.0 * (1.0 - c / 2.0))
        q10 = (-4.0 * PI * G * a * rhoc0 - eps_val * sp0) / 3.0
        y0 = [an0 * r0 * r0 / 2.0, an0 * r0, hc_in + (-an0 / 2.0 + a * q10) * r0 * r0 / 2.0, phic_in + q10 * r0 * r0 / 2.0, q10 * r0, 4.0 * PI * float(bc0) * r0**3 / 3.0]

        def rhs_i(rv, y):
            ee, pp, bb, _ = eos.values(max(y[2], 0.0))
            npp, _, psip, hp, el = coeff_pert(rv, y[1], y[3], y[4], float(ee), float(pp), True)
            return [y[1] / 2.0, npp, hp, y[4], psip, 4.0 * PI * rv * rv * math.sqrt(el) * float(bb)]

        def surf(rv, y):
            return y[2]

        surf.terminal = True
        surf.direction = -1
        si = solve_ivp(rhs_i, (r0, 120.0), y0, method="DOP853", rtol=ode_rtol, atol=ode_rtol * 1e-2, events=surf, dense_output=True)
        Rs, Mb_s = float(si.t[-1]), float(si.y[5, -1])

        def rhs_e(rv, y):
            npp, _, psip, _, _ = coeff_pert(rv, y[1], y[2], y[3], 0.0, 0.0, False)
            return [y[1] / 2.0, npp, y[3], psip]

        se = solve_ivp(rhs_e, (Rs, rm), [si.y[0, -1], si.y[1, -1], si.y[3, -1], si.y[4, -1]], method="DOP853", rtol=ode_rtol, atol=ode_rtol * 1e-2, dense_output=True)
        phi_inf = float(se.y[2, -1] + rm * se.y[3, -1])
        nu_inf = float(se.y[0, -1] + 0.5 * rm * se.y[1, -1])
        return si, se, Rs, Mb_s, phi_inf, nu_inf

    def find_eq(eps_val: float):
        if cp.a == 0.0:
            dh = max(1e-4 * bg.hc, 1e-6)
            hc_star = brentq(lambda hc_v: (solve_perturbed_bg(float(hc_v), 0.0, eps_val)[3] - bg.Mb) / bg.Mb, bg.hc - dh, bg.hc + dh, xtol=1e-12, rtol=1e-12)
            return solve_perturbed_bg(float(hc_star), 0.0, eps_val), np.array([float(hc_star), 0.0])

        def res_fn(x):
            _, _, _, Mb_s, phi_inf, _ = solve_perturbed_bg(float(x[0]), float(x[1]), eps_val)
            return [(Mb_s - bg.Mb) / bg.Mb, phi_inf]

        sol_r = root(res_fn, [bg.hc, bg.phic], method="hybr", tol=1e-11)
        if not sol_r.success and float(np.max(np.abs(sol_r.fun))) > 1e-10:
            raise RuntimeError(f"Perturbed l=0 equilibrium failed at eps={eps_val}")
        return solve_perturbed_bg(float(sol_r.x[0]), float(sol_r.x[1]), eps_val), sol_r.x

    (si_p, se_p, R_p, Mb_p, _, nuinf_p), x_p = find_eq(+eps_fd)
    (si_m, se_m, R_m, Mb_m, _, nuinf_m), x_m = find_eq(-eps_fd)

    # SGR01: CONSISTENT SOURCED metric reconstruction e^{2 lam} = (H - eps*S_lam)/D
    def eval_L2_on_pert(si_s, se_s, R_s, nuinf_s, eps_val: float, sourced: bool = True) -> float:
        def seg(t_arr, is_int):
            rr = np.exp(t_arr)
            wtv, pt, bv, qt = sol_b.sol(t_arr)
            if is_int:
                Y = si_s.sol(np.minimum(rr, R_s))
                nu_v, n_v, h_v, phi_v, psi_v = Y[0] - nuinf_s, Y[1], np.maximum(Y[2], 0.0), Y[3], Y[4]
                ee, pp, _, _ = eos.values(h_v)
                rho, P = np.exp(-cp.a * phi_v) * ee, np.exp(-cp.a * phi_v) * pp
                sl = Sl_i if sourced else 0.0
            else:
                Y = se_s.sol(np.maximum(rr, R_s))
                nu_v, n_v, phi_v, psi_v = Y[0] - nuinf_s, Y[1], Y[2], Y[3]
                rho, P = np.zeros_like(rr), np.zeros_like(rr)
                sl = Sl_e if sourced else 0.0
            H = 1.0 + rr * n_v + cp.c14 * rr * rr * n_v * n_v / 8.0 - rr * rr * psi_v * psi_v - eps_val * sl
            D = 1.0 + 8.0 * PI * cp.G * rr * rr * P
            eLv = np.sqrt(H / D)
            eNv = np.exp(nu_v)
            l2_ae = evaluators["L2_dens"](rr, 0.5 * n_v, np.zeros_like(rr), eLv, eNv, wtv, pt / rr, bv, qt / rr, c1v, c2v, c14v, cp.G)
            if is_int:
                S_avg = (1.0 / 3.0) * wtv**2 + (2.0 / 3.0) * bv**2
                l2_d = 0.5 * 4.0 * PI * rr**2 * eNv * eLv * (rho + P) * np.expm1(2.0 * cp.a * phi_v) * S_avg
                return float(simpson(rr * (l2_ae + l2_d), x=t_arr))
            return float(simpson(rr * l2_ae, x=t_arr))
        return seg(ti, True) + seg(te, False)

    dL4_l0_coupled = 0.5 * (
        eval_L2_on_pert(si_p, se_p, R_p, nuinf_p, +eps_fd, sourced=True)
        - eval_L2_on_pert(si_m, se_m, R_m, nuinf_m, -eps_fd, sourced=True)
    ) / (2.0 * eps_fd)
    dL4_l0_unsourced = 0.5 * (
        eval_L2_on_pert(si_p, se_p, R_p, nuinf_p, +eps_fd, sourced=False)
        - eval_L2_on_pert(si_m, se_m, R_m, nuinf_m, -eps_fd, sourced=False)
    ) / (2.0 * eps_fd)

    # Exact Eulerian Schur difference (sourced - unsourced) = -(1/4) int (J_lam_euler * S_lam / H0) dr
    def schur_int(t_arr, Jlam_eval_arr, Slam_arr):
        rr = np.exp(t_arr)
        n, _, _, _, _, _, _, psi, _, _ = bg.fields(rr)
        H0_bg = 1.0 + rr * n + cp.c14 * rr * rr * n * n / 8.0 - rr * rr * psi * psi
        return -0.25 * float(simpson(rr * Jlam_eval_arr * Slam_arr / H0_bg, x=t_arr))

    dL4_schur_analytic_eval = schur_int(ti, JlamE_i, Sl_i) + schur_int(te, JlamE_e, Sl_e)
    dL4_schur_analytic_fixedJ = schur_int(ti, Jlam_i, Sl_i) + schur_int(te, Jlam_e, Sl_e)
    dL4_schur_num = dL4_l0_coupled - dL4_l0_unsourced
    # Dedicated eps_schur=1e-2 background-eL check avoids 1 - 1e-14 float64 cancellation in exterior
    def eval_schur_diag(eps_s: float = 1e-2) -> float:
        tot = 0.0
        for t_arr, Sl_arr, is_i in ((ti, Sl_i, True), (te, Sl_e, False)):
            rr = np.exp(t_arr)
            n, _, eLv, _, phi, rho, P, psi, eNv, _ = bg.fields(rr)
            wtv, pt, bv, qt = sol_b.sol(t_arr)
            H0_bg = 1.0 + rr * n + cp.c14 * rr * rr * n * n / 8.0 - rr * rr * psi * psi
            eLp = eLv * np.sqrt(1.0 - eps_s * Sl_arr / H0_bg)
            eLm = eLv * np.sqrt(1.0 + eps_s * Sl_arr / H0_bg)
            L2p = evaluators["L2_dens"](rr, 0.5 * n, np.zeros_like(rr), eLp, eNv, wtv, pt / rr, bv, qt / rr, c1v, c2v, c14v, cp.G)
            L2m = evaluators["L2_dens"](rr, 0.5 * n, np.zeros_like(rr), eLm, eNv, wtv, pt / rr, bv, qt / rr, c1v, c2v, c14v, cp.G)
            if is_i:
                S_avg = (1.0 / 3.0) * wtv**2 + (2.0 / 3.0) * bv**2
                l2_d0 = 0.5 * 4.0 * PI * rr**2 * eNv * eLv * (rho + P) * np.expm1(2.0 * cp.a * phi) * S_avg
                L2p = L2p + l2_d0 * (eLp / eLv)
                L2m = L2m + l2_d0 * (eLm / eLv)
            tot += 0.5 * float(simpson(rr * (L2p - L2m) / (2.0 * eps_s), x=t_arr))
        return tot
    dL4_schur_diag = eval_schur_diag(1e-2)
    schur_rel_diff = abs(dL4_schur_diag - dL4_schur_analytic_eval) / max(abs(dL4_schur_analytic_eval), 1e-30)

    # SGR02: Two-form variational check on the ACTUALLY USED coupled l=0 response!
    def eval_l0_two_forms():
        def seg_q(t_arr, is_int):
            rr = np.exp(t_arr)
            n0, _, eL0, _, _, rho0, P0, psi0, eN0, cs2_0 = bg.fields(rr)
            if is_int:
                rc = np.minimum(rr, min(R_p, R_m))
                Yp, Ym = si_p.sol(rc), si_m.sol(rc)
                dnu_v = ((Yp[0] - nuinf_p) - (Ym[0] - nuinf_m)) / (2.0 * eps_fd)
                dnup_v = 0.5 * (Yp[1] - Ym[1]) / (2.0 * eps_fd)
                dh_v = (Yp[2] - Ym[2]) / (2.0 * eps_fd)
                dphi_v = (Yp[3] - Ym[3]) / (2.0 * eps_fd)
                dphip_v = (Yp[4] - Ym[4]) / (2.0 * eps_fd)
                _, pp, _, _ = eos.values(np.maximum(Yp[2], 0.0))
                _, pm, _, _ = eos.values(np.maximum(Ym[2], 0.0))
                Pp_v, Pm_v = np.exp(-cp.a * Yp[3]) * pp, np.exp(-cp.a * Ym[3]) * pm
                Hp = 1.0 + rr * Yp[1] + cp.c14 * rr * rr * Yp[1]**2 / 8.0 - rr * rr * Yp[4]**2 - eps_fd * Sl_i
                Hm = 1.0 + rr * Ym[1] + cp.c14 * rr * rr * Ym[1]**2 / 8.0 - rr * rr * Ym[4]**2 + eps_fd * Sl_i
                Dp, Dm = 1.0 + 8.0 * PI * cp.G * rr * rr * Pp_v, 1.0 + 8.0 * PI * cp.G * rr * rr * Pm_v
                dlam_v = 0.5 * (np.log(Hp / Dp) - np.log(Hm / Dm)) / (2.0 * eps_fd)
                # Note: in Eulerian variables (nu, lam, phi, h), dL2/deps = J_nu*dnu + J_lam_euler*dlam + J_phi*dphi + J_h*dh
                lin_dens = Jnu_i * dnu_v + JlamE_i * dlam_v + Jphi_i * dphi_v + Jh_i * dh_v
            else:
                rc = np.maximum(rr, max(R_p, R_m))
                Yp, Ym = se_p.sol(rc), se_m.sol(rc)
                dnu_v = ((Yp[0] - nuinf_p) - (Ym[0] - nuinf_m)) / (2.0 * eps_fd)
                dnup_v = 0.5 * (Yp[1] - Ym[1]) / (2.0 * eps_fd)
                dh_v = np.zeros_like(rr)
                dphi_v = (Yp[2] - Ym[2]) / (2.0 * eps_fd)
                dphip_v = (Yp[3] - Ym[3]) / (2.0 * eps_fd)
                Hp = 1.0 + rr * Yp[1] + cp.c14 * rr * rr * Yp[1]**2 / 8.0 - rr * rr * Yp[3]**2 - eps_fd * Sl_e
                Hm = 1.0 + rr * Ym[1] + cp.c14 * rr * rr * Ym[1]**2 / 8.0 - rr * rr * Ym[3]**2 + eps_fd * Sl_e
                dlam_v = 0.5 * (np.log(Hp) - np.log(Hm)) / (2.0 * eps_fd)
                lin_dens = Jnu_e * dnu_v + JlamE_e * dlam_v
            cs2_safe = np.where(is_int & (cs2_0 > 1e-14), cs2_0, 1.0)
            dh_safe = np.where(is_int & (cs2_0 > 1e-14), dh_v, 0.0)
            q_dens = evaluators["L0_l0_O2"](
                rr, 0.5 * n0, eL0, eN0, psi0, rho0, P0, cs2_safe, cp.c14, cp.a, cp.G,
                dnu_v, dnup_v, dlam_v, dphi_v, dphip_v, dh_safe,
            )
            return float(simpson(rr * q_dens, x=t_arr)), float(simpson(rr * lin_dens, x=t_arr)), dphi_v
        qi, li, dphi_i = seg_q(ti, True)
        qe, le, _ = seg_q(te, False)
        Yp_m, Ym_m = se_p.sol(rm), se_m.sol(rm)
        dnu_m = ((Yp_m[0] - nuinf_p) - (Ym_m[0] - nuinf_m)) / (2.0 * eps_fd)
        dphi_m = (Yp_m[2] - Ym_m[2]) / (2.0 * eps_fd)
        q_tail = -(1.0 / (2.0 * cp.G)) * rm * (dphi_m**2) - ((1.0 - 0.25 * cp.c14) / cp.G) * rm * (dnu_m**2)
        f1 = 0.5 * (li + le)
        f2 = (qi + qe + q_tail) + (li + le)
        dL4_s = 0.5 * float(simpson(np.exp(ti) * Jphi_i * dphi_i, x=ti))
        return f1, f2, dL4_s

    l0_form1, l0_form2, dL4_l0_scalar = eval_l0_two_forms()
    dL4_l0_metric_fluid = dL4_l0_coupled - dL4_l0_scalar
    l0_vs_f1_rel = abs(dL4_l0_coupled - l0_form1) / max(abs(l0_form1), 1e-30)
    l0_vs_f2_rel = abs(dL4_l0_coupled - l0_form2) / max(abs(l0_form2), 1e-30)

    # --- SGR01 PART B (R2): Exact 4D covariant sourced l=2 4-ODE BVP + full 4-field reconstruction ---
    l2_cov_ae = evaluators["l2_cov_ae"]
    l2_cov_disf = evaluators["l2_cov_disf"]

    def get_l2_sources(t_arr: np.ndarray, is_int: bool):
        rr = np.exp(t_arr)
        n, _, eLv, lp, phi, rho, P, _, eNv, cs2 = bg.fields(rr)
        wtv, pt, bv, qt = sol_b.sol(t_arr)
        a_args = (rr, 0.5 * n, 0.5 * lp, eLv, eNv, wtv, pt / rr, bv, qt / rr, c1v, c2v, c14v, cp.G)

        def J_pair(q: str, qp: str) -> np.ndarray:
            p_q = l2_cov_ae[q](*a_args)
            p_qp = l2_cov_ae[qp](*a_args)
            return p_q - CubicSpline(t_arr, p_qp).derivative()(t_arr) / rr

        J_H0 = J_pair("H0", "H0p")
        J_H2 = J_pair("H2", "H2p")
        J_K = J_pair("K", "Kp")
        J_Gan = J_pair("Gan", "Ganp")
        J_h1 = J_pair("h1", "h1p")

        if is_int:
            exm = np.expm1(2.0 * cp.a * phi)
            d_args = (rr, eLv, eNv, wtv, bv, rho, P, exm)
            J_H0 = J_H0 + l2_cov_disf["H0"](*d_args)
            J_H2 = J_H2 + l2_cov_disf["H2"](*d_args)
            J_K = J_K + l2_cov_disf["K"](*d_args)
            J_Gan = J_Gan + l2_cov_disf["Gan"](*d_args)
            J_h1 = J_h1 + l2_cov_disf["h1"](*d_args)
            pref_P2 = 2.0 * PI * rr**2 * eNv * eLv * (4.0 / 15.0) * (wtv**2 - bv**2)
            J_phi2 = pref_P2 * cp.a * (rho + P) * 0.5 * (np.exp(2.0 * cp.a * phi) + 1.0)
            # Hydrostatic dh1 = (-1/2 H0 + a dp) P2 variation of L2_disf
            dL2_dh = np.where(cs2 > 1e-14, 0.5 * pref_P2 * (rho + P) * (1.0 + 1.0 / np.maximum(cs2, 1e-300)) * exm, 0.0)
            J_H0 = J_H0 - 0.5 * dL2_dh
            J_phi2 = J_phi2 + cp.a * dL2_dh
            schur_h2_dens = np.where(cs2 > 1e-14, 0.5 * dL2_dh**2 / np.maximum((4.0 * PI / 5.0) * rr**2 * eNv * eLv * (rho + P) / np.maximum(cs2, 1e-300), 1e-300), 0.0)
            schur_h2_int = float(simpson(rr * schur_h2_dens, x=t_arr))
        else:
            J_phi2 = np.zeros_like(rr)
            schur_h2_int = 0.0

        # Sourced anisotropic stress S = H2 + H0 and (r,theta) constraint U = K' - Kp_hom
        S_v = -5.0 * cp.G / (eNv * eLv) * J_Gan
        U_v = (0.5 * n + 1.0 / rr) * S_v - (10.0 * cp.G / 3.0) * (eLv / eNv) * J_h1
        Sp_v = CubicSpline(t_arr, S_v).derivative()(t_arr) / rr
        Up_v = CubicSpline(t_arr, U_v).derivative()(t_arr) / rr
        return J_H0, J_H2, J_K, J_Gan, J_h1, J_phi2, S_v, Sp_v, U_v, Up_v, schur_h2_int

    JH0_i, JH2_i, JK_i, JGan_i, Jh1_i, Jphi2_i, S_i, Sp_i, U_i, Up_i, dL4_l2_schur_h2 = get_l2_sources(ti, True)
    JH0_e, JH2_e, JK_e, JGan_e, Jh1_e, Jphi2_e, S_e, Sp_e, U_e, Up_e, _ = get_l2_sources(te, False)

    fn_EL_diff_SU = evaluators["l2_EL_diff_SU"]
    fn_EL_dp_SU = evaluators["l2_EL_dp_SU"]

    def make_l2_inhom_splines(t_arr, JH0, JH2, Jp, Sv, Spv, Uv, Upv, is_int: bool):
        rr = np.exp(t_arr)
        n, npp, eLv, lp, _, rho, P, psi, eNv, cs2 = bg.fields(rr)
        el_v = eLv**2
        cs2_s = np.where(is_int & (cs2 > 1e-14), cs2, 1.0)
        rho_s = np.where(is_int & (cs2 > 1e-14), rho, 0.0)
        P_s = np.where(is_int & (cs2 > 1e-14), P, 0.0)
        args = (rr, 0.5 * n, 0.5 * npp, 0.5 * lp, el_v, psi, rho_s, P_s, cs2_s, c14v, cp.a, cp.G)
        src_H = fn_EL_diff_SU(*args, Sv, Spv, Uv, Upv) + 20.0 * cp.G * (eLv / eNv) * (JH0 - JH2)
        src_p = fn_EL_dp_SU(*args, Sv, Spv, Uv, Upv) + 5.0 * cp.G * (eLv / eNv) * Jp
        return CubicSpline(t_arr, src_H), CubicSpline(t_arr, src_p)

    sp_srcH_i, sp_srcp_i = make_l2_inhom_splines(ti, JH0_i, JH2_i, Jphi2_i, S_i, Sp_i, U_i, Up_i, True)
    sp_srcH_e, sp_srcp_e = make_l2_inhom_splines(te, JH0_e, JH2_e, Jphi2_e, S_e, Sp_e, U_e, Up_e, False)

    fn_C_HH = evaluators["l2_C_HH"]
    fn_C_Hp = evaluators["l2_C_Hp"]
    fn_C_pp = evaluators["l2_C_pp"]
    fn_C_pHp = evaluators["l2_C_pHp"]
    fn_C_pH = evaluators["l2_C_pH"]

    def rhs_l2(t, Y, is_i: bool, inhom: bool):
        rr = math.exp(t)
        n, npp, eLv, lp, _, rho, P, psi, eNv, cs2 = bg.fields(rr)
        el_v = eLv * eLv
        if is_i and cs2 > 1e-14:
            cs2_s, rho_s, P_s = cs2, rho, P
        else:
            cs2_s, rho_s, P_s = 1.0, 0.0, 0.0
        args = (rr, 0.5 * n, 0.5 * npp, 0.5 * lp, el_v, psi, rho_s, P_s, cs2_s, c14v, cp.a, cp.G)
        C_HH = float(fn_C_HH(*args))
        C_Hp = float(fn_C_Hp(*args))
        C_pp = float(fn_C_pp(*args))
        C_pHp = float(fn_C_pHp(*args))
        C_pH = float(fn_C_pH(*args))
        if inhom:
            sH = float(sp_srcH_i(min(t, math.log(R)))) if is_i else float(sp_srcH_e(max(t, math.log(R))))
            sp_v = float(sp_srcp_i(min(t, math.log(R)))) if is_i else float(sp_srcp_e(max(t, math.log(R))))
        else:
            sH, sp_v = 0.0, 0.0
        damp = 1.0 + 0.5 * rr * (n - lp)
        fac_c14 = 1.0 - 0.5 * c14v
        return [
            Y[1],
            -damp * Y[1] - (C_HH * Y[0] + C_Hp * Y[2]) / fac_c14 - sH / fac_c14,
            Y[3],
            -damp * Y[3] - C_pp * Y[2] - C_pHp * Y[1] - C_pH * Y[0] - sp_v,
        ]

    l2_rtol = max(ode_rtol * 3.0, 1e-12)
    si_p2 = solve_ivp(lambda t, y: rhs_l2(t, y, True, True), (math.log(r0), math.log(R)), [0.0, 0.0, 0.0, 0.0], method="DOP853", rtol=l2_rtol, atol=1e-15, dense_output=True)
    si_12 = solve_ivp(lambda t, y: rhs_l2(t, y, True, False), (math.log(r0), math.log(R)), [r0**2, 2.0 * r0**2, 0.0, 0.0], method="DOP853", rtol=l2_rtol, atol=1e-15, dense_output=True)
    si_22 = solve_ivp(lambda t, y: rhs_l2(t, y, True, False), (math.log(r0), math.log(R)), [0.0, 0.0, r0**2, 2.0 * r0**2], method="DOP853", rtol=l2_rtol, atol=1e-15, dense_output=True)
    se_p2 = solve_ivp(lambda t, y: rhs_l2(t, y, False, True), (math.log(rm), math.log(R)), [0.0, 0.0, 0.0, 0.0], method="DOP853", rtol=l2_rtol, atol=1e-15, dense_output=True)
    se_12 = solve_ivp(lambda t, y: rhs_l2(t, y, False, False), (math.log(rm), math.log(R)), [1.0, -3.0, 0.0, 0.0], method="DOP853", rtol=l2_rtol, atol=1e-15, dense_output=True)
    se_22 = solve_ivp(lambda t, y: rhs_l2(t, y, False, False), (math.log(rm), math.log(R)), [0.0, 0.0, 1.0, -3.0], method="DOP853", rtol=l2_rtol, atol=1e-15, dense_output=True)

    M4 = np.column_stack([si_12.y[:, -1], si_22.y[:, -1], -se_12.y[:, -1], -se_22.y[:, -1]])
    norms4 = np.linalg.norm(M4, axis=0)
    rhs4 = se_p2.y[:, -1] - si_p2.y[:, -1]
    cs4 = np.linalg.solve(M4 / norms4, rhs4) / norms4
    l2_match_res = float(np.max(np.abs(M4 @ cs4 - rhs4)))

    Yi_l2 = si_p2.sol(ti) + cs4[0] * si_12.sol(ti) + cs4[1] * si_22.sol(ti)
    Ye_l2 = se_p2.sol(te) + cs4[2] * se_12.sol(te) + cs4[3] * se_22.sol(te)

    # Reconstruct ALL 4 Regge-Wheeler fields (H0, H2, K, dp) & verify all sourced equations directly
    def eval_l2_4field_seg(t_arr, Y_arr, JH0, JH2, JK, Jp, Sv, Uv, is_int: bool):
        rr = np.exp(t_arr)
        n, npp, eLv, lp, _, rho, P, psi, eNv, cs2 = bg.fields(rr)
        el_v = eLv**2
        cs2_s = np.where(is_int & (cs2 > 1e-14), cs2, 1.0)
        rho_s = np.where(is_int & (cs2 > 1e-14), rho, 0.0)
        P_s = np.where(is_int & (cs2 > 1e-14), P, 0.0)
        H0_v, H0p_v, dp_v, dpp_v = Y_arr[0], Y_arr[1] / rr, Y_arr[2], Y_arr[3] / rr
        H2_v = -H0_v + Sv
        JH2_sc_v = 20.0 * cp.G * (eLv / eNv) * JH2
        args = (rr, 0.5 * n, 0.5 * npp, 0.5 * lp, el_v, psi, rho_s, P_s, cs2_s, c14v, cp.a, cp.G)
        K_v = evaluators["l2_K_sol_src"](*args, H0_v, H0p_v, dp_v, dpp_v, Sv, Uv, JH2_sc_v)
        K_hom_v = evaluators["l2_K_sol_src"](*args, H0_v, H0p_v, dp_v, dpp_v, np.zeros_like(rr), np.zeros_like(rr), np.zeros_like(rr))
        Kp_v = -H0p_v - (2.0 - c14v) * (0.5 * n) * H0_v - 4.0 * psi * dp_v + Uv

        # Radial spline derivatives for direct substitution into all 4 Regge-Wheeler EL equations
        H0pp_v = CubicSpline(t_arr, H0p_v).derivative()(t_arr) / rr
        H2p_v = CubicSpline(t_arr, H2_v).derivative()(t_arr) / rr
        dK_dr = CubicSpline(t_arr, K_v).derivative()(t_arr) / rr
        Kpp_v = CubicSpline(t_arr, Kp_v).derivative()(t_arr) / rr
        dppp_v = CubicSpline(t_arr, dpp_v).derivative()(t_arr) / rr

        pref_phys = (1.0 / (20.0 * cp.G)) * (eNv / eLv)
        res_H0 = pref_phys * evaluators["l2_EL_H0_4field"](*args, H0_v, H0p_v, H0pp_v, H2_v, H2p_v, K_v, Kp_v, Kpp_v, dp_v, dpp_v) + JH0
        res_H2 = pref_phys * evaluators["l2_EL_H2_4field"](*args, H0_v, H0p_v, H2_v, K_v, Kp_v, dp_v, dpp_v) + JH2
        res_K = pref_phys * evaluators["l2_EL_K_4field"](*args, H0_v, H0p_v, H0pp_v, H2_v, H2p_v, K_v, Kp_v, Kpp_v, dp_v, dpp_v) + JK
        res_dp = pref_phys * evaluators["l2_EL_dp_4field"](*args, H0_v, H0p_v, H2_v, H2p_v, K_v, Kp_v, dp_v, dpp_v, dppp_v) + Jp

        sl = slice(10, -10)
        rel_H2 = float(np.max(np.abs(res_H2[sl])) / max(np.max(np.abs(JH2[sl])), 1e-30))
        rel_K = float(np.max(np.abs(res_K[sl])) / max(np.max(np.abs(JK[sl])), 1e-30))
        rel_H0 = float(np.max(np.abs(res_H0[sl])) / max(np.max(np.abs(JH0[sl])), 1e-30))
        rel_dp = float(np.max(np.abs(res_dp[sl])) / max(np.max(np.abs(Jp[sl])), 1e-30)) if is_int else float(np.max(np.abs(res_dp[sl])) / max(np.max(np.abs(pref_phys[sl] * evaluators["l2_EL_dp_4field"](*args, H0_v, H0p_v, H2_v, H2p_v, K_v, Kp_v, dp_v, dpp_v, dppp_v)[sl])) + 1e-18, 1e-18))
        rel_dK = float(np.max(np.abs(dK_dr[sl] - Kp_v[sl])) / max(np.max(np.abs(Kp_v[sl])), 1e-30))

        L_sc = evaluators["l2_L4field"](rr, 0.5 * n, el_v, psi, rho_s, P_s, cs2_s, c14v, cp.a, cp.G, H0_v, H0p_v, H2_v, K_v, Kp_v, dp_v, dpp_v)
        L0_q = float(simpson(rr * pref_phys * L_sc, x=t_arr))
        f1_mf = 0.5 * float(simpson(rr * (H0_v * JH0 + H2_v * JH2 + K_v * JK), x=t_arr))
        f1_sc = 0.5 * float(simpson(rr * (dp_v * Jp), x=t_arr))
        max_dK_abs = float(np.max(np.abs(K_v - K_hom_v)))
        max_K_abs = float(np.max(np.abs(K_v)))

        # Separate profile-differentiated diagnostic: K' and K'' taken directly
        # from the reconstructed K_src profile K_v by 4th-order 5-point finite
        # differences (d/dr = (1/r) d/dt), instead of the constraint-variable
        # Kp_v and its spline derivative used in the algebraic checks above.
        Kp_prof = fd4_5pt_dt(K_v, t_arr) / rr
        _h = float(t_arr[1] - t_arr[0]); _K = K_v
        _Ktt = np.full_like(_K, np.nan)
        _Ktt[2:-2] = (-_K[:-4] + 16.0 * _K[1:-3] - 30.0 * _K[2:-2] + 16.0 * _K[3:-1] - _K[4:]) / (12.0 * _h * _h)
        # d2K/dr2 = (d2K/dt2 - dK/dt) / r^2, with d2K/dt2 from the 4th-order 5-point second-derivative stencil
        Kpp_prof = (_Ktt - fd4_5pt_dt(K_v, t_arr)) / rr**2
        res_H0_p = pref_phys * evaluators["l2_EL_H0_4field"](*args, H0_v, H0p_v, H0pp_v, H2_v, H2p_v, K_v, Kp_prof, Kpp_prof, dp_v, dpp_v) + JH0
        res_H2_p = pref_phys * evaluators["l2_EL_H2_4field"](*args, H0_v, H0p_v, H2_v, K_v, Kp_prof, dp_v, dpp_v) + JH2
        res_K_p = pref_phys * evaluators["l2_EL_K_4field"](*args, H0_v, H0p_v, H0pp_v, H2_v, H2p_v, K_v, Kp_prof, Kpp_prof, dp_v, dpp_v) + JK
        res_dp_p = pref_phys * evaluators["l2_EL_dp_4field"](*args, H0_v, H0p_v, H2_v, H2p_v, K_v, Kp_prof, dp_v, dpp_v, dppp_v) + Jp
        prof_rel_H0 = float(np.max(np.abs(res_H0_p[sl])) / max(np.max(np.abs(JH0[sl])), 1e-30))
        prof_rel_K = float(np.max(np.abs(res_K_p[sl])) / max(np.max(np.abs(JK[sl])), 1e-30))
        prof_rel_H2 = float(np.max(np.abs(res_H2_p[sl])) / max(np.max(np.abs(JH2[sl])), 1e-30))
        prof_rel_dK = float(np.max(np.abs(Kp_prof[sl] - Kp_v[sl])) / max(np.max(np.abs(Kp_v[sl])), 1e-30))
        abs_dp = float(np.max(np.abs(res_dp[sl])))
        prof_abs_dp = float(np.max(np.abs(res_dp_p[sl])))
        L_sc_prof = evaluators["l2_L4field"](rr, 0.5 * n, el_v, psi, rho_s, P_s, cs2_s, c14v, cp.a, cp.G, H0_v, H0p_v, H2_v, K_v, Kp_prof, dp_v, dpp_v)
        L0_q_prof = float(simpson(rr * pref_phys * L_sc_prof, x=t_arr))
        prof = {
            "rel_H0": prof_rel_H0,
            "rel_K": prof_rel_K,
            "rel_H2": prof_rel_H2,
            "rel_dK_profile_vs_constraint": prof_rel_dK,
            "abs_dp_algebraic": abs_dp,
            "abs_dp_profile": prof_abs_dp,
            "L0_q_profile": L0_q_prof,
        }
        return L0_q, f1_mf, f1_sc, rel_H2, rel_K, rel_H0, rel_dp, rel_dK, max_dK_abs, max_K_abs, prof

    L0_l2_i, f1_l2_mf_i, f1_l2_sc_i, relH2_i, relK_i, relH0_i, reldp_i, reldK_i, dK_i, Kmax_i, prof_i = eval_l2_4field_seg(ti, Yi_l2, JH0_i, JH2_i, JK_i, Jphi2_i, S_i, U_i, True)
    L0_l2_e, f1_l2_mf_e, _, relH2_e, relK_e, relH0_e, reldp_e, reldK_e, dK_e, Kmax_e, prof_e = eval_l2_4field_seg(te, Ye_l2, JH0_e, JH2_e, JK_e, Jphi2_e, S_e, U_e, False)

    # R3: reduced pairing (1/2)<Psi_2,reduced, J_2,reduced> plus the single
    # positive l=2 fluid-elimination contact C_h2 = j^2/(2D), counted once.
    dL4_l2_metric_fluid_reduced = f1_l2_mf_i + f1_l2_mf_e
    dL4_l2_scalar = f1_l2_sc_i
    dL4_l2_reduced = dL4_l2_metric_fluid_reduced + dL4_l2_scalar
    C_h2 = float(dL4_l2_schur_h2)
    dL4_l2_metric_fluid = dL4_l2_metric_fluid_reduced + C_h2
    dL4_l2_coupled = dL4_l2_metric_fluid + dL4_l2_scalar

    _, _, eL_m, _, _, _, _, _, eN_m, _ = bg.fields(rm)
    L0_l2_tail = -(3.0 / (20.0 * cp.G)) * (1.0 - 0.5 * c14v) * rm * (eN_m / eL_m) * (Ye_l2[0, -1] ** 2) - (3.0 / (10.0 * cp.G)) * rm * (eN_m / eL_m) * (Ye_l2[2, -1] ** 2)
    L0_l2_quad = L0_l2_i + L0_l2_e + L0_l2_tail
    # Form 2 = Q_eff + <J_eff, q> + C_h2: since dL4_l2_coupled already contains
    # C_h2 once, subtract C_h2 once so the contact is not counted twice.
    l2_form1 = dL4_l2_coupled
    l2_form2 = L0_l2_quad + 2.0 * dL4_l2_coupled - C_h2
    l2_f1_vs_f2_rel = abs(l2_form1 - l2_form2) / max(abs(l2_form2), 1e-30)

    # Profile-differentiated Form 2 (L0 quadratic density with K' = dK_src/dr from FD4)
    L0_l2_quad_profile = prof_i["L0_q_profile"] + prof_e["L0_q_profile"] + L0_l2_tail
    l2_form2_profile = L0_l2_quad_profile + 2.0 * dL4_l2_coupled - C_h2
    l2_profile_form1_vs_form2_rel = abs(l2_form1 - l2_form2_profile) / max(abs(l2_form2_profile), 1e-30)

    l2_sourced_EL_H2_rel_res = max(relH2_i, relH2_e)
    l2_sourced_EL_K_rel_res = max(relK_i, relK_e)
    l2_sourced_EL_H0_rel_res = max(relH0_i, relH0_e)
    l2_sourced_EL_dp_rel_res = reldp_i
    l2_sourced_dK_dr_vs_Kp_rel_res = max(reldK_i, reldK_e)

    # --- Assemble live totals (SGR03 gated!) ---
    dL4_l0_total = dL4_l0_coupled
    dL4_l2_total = dL4_l2_coupled
    # R3 identity: Delta_L4^(l=2) - (1/2)<Psi_2,reduced, J_2,reduced> == C_h2
    l2_fluid_contact_identity_rel_err = abs((dL4_l2_total - dL4_l2_reduced) - C_h2) / max(abs(C_h2), 1e-300)
    dL4_scalar_total = dL4_l0_scalar + dL4_l2_scalar
    dL4_metric_fluid_total = dL4_l0_metric_fluid + dL4_l2_metric_fluid
    Delta_L4_Psi2 = dL4_l0_total + dL4_l2_total
    L4_direct = float(boost_res["L4_direct"])
    L4_on_shell = L4_direct + Delta_L4_Psi2

    sigma = float(boost_res["sigma"])
    sigma2_direct = float(boost_res["sigma2_direct"])
    sigma2_on_shell = float(evaluators["sigma2_from_L4"](L4_on_shell, bg.m0, sigma))
    Delta_sigma2_Psi2 = -8.0 * Delta_L4_Psi2 / bg.m0

    # Live SGR03 sector-sum residuals
    sgr03_L4_dir_err = abs((float(boost_res["L4_aether_bulk"]) + float(boost_res["L4_tail"]) + float(boost_res["L4_brown_matter"])) - L4_direct) / max(abs(L4_direct), 1e-30)
    sgr03_ell_err = abs((dL4_l0_total + dL4_l2_total) - Delta_L4_Psi2) / max(abs(dL4_l0_total + dL4_l2_total), 1e-30)
    sgr03_field_err = abs((dL4_scalar_total + dL4_metric_fluid_total) - Delta_L4_Psi2) / max(abs(dL4_scalar_total + dL4_metric_fluid_total), 1e-30)
    sgr03_on_shell_err = abs((L4_direct + Delta_L4_Psi2) - L4_on_shell) / max(abs(L4_on_shell), 1e-30)
    sgr03_sig2_ss_err = abs(float(evaluators["sigma2_from_L4"](L4_on_shell, bg.m0, sigma)) - sigma2_on_shell) / max(abs(sigma2_on_shell), 1e-30)
    sgr03_sig2_add_err = abs((sigma2_direct + Delta_sigma2_Psi2) - sigma2_on_shell) / max(abs(sigma2_on_shell), 1e-30)

    out = {
        "L4_aether_bulk": float(boost_res["L4_aether_bulk"]),
        "L4_tail": float(boost_res["L4_tail"]),
        "L4_brown_matter": float(boost_res["L4_brown_matter"]),
        "L4_direct": float(L4_direct),
        "Delta_L4_Psi2_l0_scalar": float(dL4_l0_scalar),
        "Delta_L4_Psi2_l0_metric_fluid": float(dL4_l0_metric_fluid),
        "Delta_L4_Psi2_l0_total": float(dL4_l0_total),
        "Delta_L4_Psi2_l0_unsourced": float(dL4_l0_unsourced),
        "Delta_L4_Psi2_l0_schur_num": float(dL4_schur_num),
        "Delta_L4_Psi2_l0_schur_analytic_euler": float(dL4_schur_analytic_eval),
        "Delta_L4_Psi2_l0_schur_analytic_fixedJ": float(dL4_schur_analytic_fixedJ),
        "Delta_L4_Psi2_l2_scalar": float(dL4_l2_scalar),
        "Delta_L4_Psi2_l2_metric_fluid": float(dL4_l2_metric_fluid),
        "Delta_L4_Psi2_l2_total": float(dL4_l2_total),
        "Delta_L4_Psi2_scalar_total": float(dL4_scalar_total),
        "Delta_L4_Psi2_metric_fluid_total": float(dL4_metric_fluid_total),
        "Delta_L4_Psi2": float(Delta_L4_Psi2),
        "L4_on_shell": float(L4_on_shell),
        "Delta_L4_over_L4_direct": float(Delta_L4_Psi2 / L4_direct),
        "sigma": float(sigma),
        "sigma2_direct": float(sigma2_direct),
        "Delta_sigma2_Psi2": float(Delta_sigma2_Psi2),
        "sigma2_on_shell": float(sigma2_on_shell),
        "l0_form1": float(l0_form1),
        "l0_form2": float(l0_form2),
        "l0_coupled_vs_form1_rel_diff": float(l0_vs_f1_rel),
        "l0_coupled_vs_form2_rel_diff": float(l0_vs_f2_rel),
        "l0_fixed_Mb_max_rel_err": float(max(abs(Mb_p - bg.Mb) / bg.Mb, abs(Mb_m - bg.Mb) / bg.Mb)),
        "l0_schur_rel_diff": float(schur_rel_diff),
        "l2_form1": float(l2_form1),
        "l2_form2": float(l2_form2),
        "l2_coupled_form1_vs_form2_rel_diff": float(l2_f1_vs_f2_rel),
        "l2_coupled_surface_match_res": float(l2_match_res),
        "l2_sourced_EL_H2_rel_res": float(l2_sourced_EL_H2_rel_res),
        "l2_sourced_EL_K_rel_res": float(l2_sourced_EL_K_rel_res),
        "l2_sourced_dK_dr_vs_Kp_rel_res": float(l2_sourced_dK_dr_vs_Kp_rel_res),
        "l2_sourced_EL_H0_rel_res": float(l2_sourced_EL_H0_rel_res),
        "l2_sourced_EL_dp_rel_res": float(l2_sourced_EL_dp_rel_res),
        "l2_sourced_EL_H2_rel_res_int": float(relH2_i),
        "l2_sourced_EL_H2_rel_res_ext": float(relH2_e),
        "l2_sourced_EL_K_rel_res_int": float(relK_i),
        "l2_sourced_EL_K_rel_res_ext": float(relK_e),
        "l2_sourced_dK_dr_vs_Kp_rel_res_int": float(reldK_i),
        "l2_sourced_dK_dr_vs_Kp_rel_res_ext": float(reldK_e),
        "l2_sourced_EL_H0_rel_res_int": float(relH0_i),
        "l2_sourced_EL_H0_rel_res_ext": float(relH0_e),
        "l2_max_abs_S_aniso": float(max(np.max(np.abs(S_i)), np.max(np.abs(S_e)))),
        "l2_max_abs_U_rth": float(max(np.max(np.abs(U_i)), np.max(np.abs(U_e)))),
        "l2_max_abs_dK_sourced_vs_hom": float(max(dK_i, dK_e)),
        "l2_max_abs_K_sourced": float(max(Kmax_i, Kmax_e)),
        "l2_schur_h2_contact_km": float(dL4_l2_schur_h2),
        "Delta_L4_Psi2_l2_reduced": float(dL4_l2_reduced),
        "Delta_L4_Psi2_l2_metric_fluid_reduced": float(dL4_l2_metric_fluid_reduced),
        "Delta_L4_Psi2_l2_fluid_contact_Ch2": float(C_h2),
        "l2_fluid_contact_identity_rel_err": float(l2_fluid_contact_identity_rel_err),
        "l2_K_residual_diagnostics": {
            "description": "Algebraic constraint-variable reconstruction checks use K' = Kp_v (constraint) and K'' = d(Kp_v)/dr; profile-differentiated checks use K' and K'' computed directly from the reconstructed K_src profile by 4th-order 5-point finite differences in ln r. Both skip the first and last 10 grid points of each segment.",
            "algebraic_constraint_variable_reconstruction": {
                "EL_H2_rel_res_int": float(relH2_i),
                "EL_H2_rel_res_ext": float(relH2_e),
                "EL_K_rel_res_int": float(relK_i),
                "EL_K_rel_res_ext": float(relK_e),
                "EL_H0_rel_res_int": float(relH0_i),
                "EL_H0_rel_res_ext": float(relH0_e),
                "dK_dr_spline_vs_Kp_constraint_rel_res_int": float(reldK_i),
                "dK_dr_spline_vs_Kp_constraint_rel_res_ext": float(reldK_e),
                "EL_dp_rel_res_int": float(reldp_i),
                "EL_dp_rel_res_ext": float(reldp_e),
                "EL_dp_abs_res_int": float(prof_i["abs_dp_algebraic"]),
                "EL_dp_abs_res_ext": float(prof_e["abs_dp_algebraic"]),
                "form1_vs_form2_rel_diff": float(l2_f1_vs_f2_rel),
            },
            "profile_fd4_from_reconstructed_K_src": {
                "EL_H0_rel_res_int": float(prof_i["rel_H0"]),
                "EL_H0_rel_res_ext": float(prof_e["rel_H0"]),
                "EL_K_rel_res_int": float(prof_i["rel_K"]),
                "EL_K_rel_res_ext": float(prof_e["rel_K"]),
                "EL_H2_rel_res_int": float(prof_i["rel_H2"]),
                "EL_H2_rel_res_ext": float(prof_e["rel_H2"]),
                "dK_dr_fd4_vs_Kp_constraint_rel_res_int": float(prof_i["rel_dK_profile_vs_constraint"]),
                "dK_dr_fd4_vs_Kp_constraint_rel_res_ext": float(prof_e["rel_dK_profile_vs_constraint"]),
                "EL_dp_abs_res_int": float(prof_i["abs_dp_profile"]),
                "EL_dp_abs_res_ext": float(prof_e["abs_dp_profile"]),
                "L0_l2_quad_profile": float(L0_l2_quad_profile),
                "form2_profile": float(l2_form2_profile),
                "form1_vs_form2_profile_rel_diff": float(l2_profile_form1_vs_form2_rel),
            },
        },
        "sgr03_L4_direct_internal_sum_rel_err": float(sgr03_L4_dir_err),
        "sgr03_Delta_L4_Psi2_ell_sum_rel_err": float(sgr03_ell_err),
        "sgr03_Delta_L4_Psi2_field_sum_rel_err": float(sgr03_field_err),
        "sgr03_L4_on_shell_sum_rel_err": float(sgr03_on_shell_err),
        "sgr03_sigma2_on_shell_single_source_rel_err": float(sgr03_sig2_ss_err),
        "sgr03_sigma2_additive_identity_rel_err": float(sgr03_sig2_add_err),
    }
    assert_all_finite(out, "psi2_sgr")
    return out


def solve_phiinf_zero(eos: RelPolytrope, hc: float, cp: Couplings, rtol: float = 3e-12) -> Background:
    if cp.a == 0.0:
        return Background(eos, hc, 0.0, cp, rtol=rtol)

    def f(phic):
        return Background(eos, hc, phic, cp, rtol=rtol).phi_inf

    phic_star = brentq(f, -0.05, 0.05, xtol=1e-13, rtol=1e-13)
    return Background(eos, hc, phic_star, cp, rtol=rtol)


def solve_fixed_Mb_phiinf(
    eos: RelPolytrope,
    Mb_target: float,
    phi_inf_target: float,
    cp: Couplings,
    guess: List[float],
    rtol: float = 3e-12,
) -> Background:
    def res(x):
        bg = Background(eos, float(x[0]), float(x[1]), cp, rtol=rtol)
        return [(bg.Mb - Mb_target) / Mb_target, bg.phi_inf - phi_inf_target]

    sol = root(res, guess, method="hybr", tol=1e-11)
    if not sol.success and float(np.max(np.abs(sol.fun))) > 1e-10:
        raise RuntimeError(f"Fixed-Mb root solve failed: {sol.message} (max_res={np.max(np.abs(sol.fun)):.3e})")
    return Background(eos, float(sol.x[0]), float(sol.x[1]), cp, rtol=rtol)


# =============================================================================
# GATE 4: (beta_A, kappa_A) at fixed M_b via two routes + step-halving gates
# =============================================================================
def extract_beta_kappa_two_routes(
    bg0: Background,
    evaluators: Dict[str, Any],
    h_beta: float = 1e-3,
    h_kappa: float = 2e-5,
    dm_rel: float = 1e-4,
    rmax_mult: float = 500.0,
    boost_tol: float = 1e-9,
) -> Dict[str, Any]:
    eos = bg0.eos
    cp = bg0.cp
    Mb0 = bg0.Mb
    Q0 = bg0.Qcal
    alpha0 = bg0.alpha
    lin_ratio = 2.0 * cp.a * h_kappa / cp.c2

    bg_bp = solve_fixed_Mb_phiinf(eos, Mb0, +h_beta, cp, [bg0.hc, bg0.phic + h_beta])
    bg_bm = solve_fixed_Mb_phiinf(eos, Mb0, -h_beta, cp, [bg0.hc, bg0.phic - h_beta])
    dm0_dphi = (bg_bp.m0 - bg_bm.m0) / (2.0 * h_beta)
    first_law_rel_err = abs(dm0_dphi / Q0 - 1.0)
    beta_r1 = (bg_bp.Qcal - bg_bm.Qcal) / (2.0 * h_beta * bg0.m0) - alpha0**2

    # Step-halving derivative error check for beta_A
    bg_bp2 = solve_fixed_Mb_phiinf(eos, Mb0, +0.5 * h_beta, cp, [bg0.hc, bg0.phic + 0.5 * h_beta])
    bg_bm2 = solve_fixed_Mb_phiinf(eos, Mb0, -0.5 * h_beta, cp, [bg0.hc, bg0.phic - 0.5 * h_beta])
    beta_r1_half = (bg_bp2.Qcal - bg_bm2.Qcal) / (h_beta * bg0.m0) - alpha0**2

    bg_kp = solve_fixed_Mb_phiinf(eos, Mb0, +h_kappa, cp, [bg0.hc, bg0.phic + h_kappa])
    bg_km = solve_fixed_Mb_phiinf(eos, Mb0, -h_kappa, cp, [bg0.hc, bg0.phic - h_kappa])
    b_kp_c = solve_boost_and_sigma2(bg_kp, evaluators, rmax_mult=rmax_mult, tol=boost_tol, method="collocation")
    b_km_c = solve_boost_and_sigma2(bg_km, evaluators, rmax_mult=rmax_mult, tol=boost_tol, method="collocation")
    kappa_r1_coll = (b_kp_c["sigma"] - b_km_c["sigma"]) / (2.0 * h_kappa)

    b_kp_s = solve_boost_and_sigma2(bg_kp, evaluators, rmax_mult=rmax_mult, tol=boost_tol, method="shooting")
    b_km_s = solve_boost_and_sigma2(bg_km, evaluators, rmax_mult=rmax_mult, tol=boost_tol, method="shooting")
    kappa_r1_shoot = (b_kp_s["sigma"] - b_km_s["sigma"]) / (2.0 * h_kappa)

    # Step-halving derivative error check for kappa_A
    bg_kp2 = solve_fixed_Mb_phiinf(eos, Mb0, +0.5 * h_kappa, cp, [bg0.hc, bg0.phic + 0.5 * h_kappa])
    bg_km2 = solve_fixed_Mb_phiinf(eos, Mb0, -0.5 * h_kappa, cp, [bg0.hc, bg0.phic - 0.5 * h_kappa])
    b_kp2 = solve_boost_and_sigma2(bg_kp2, evaluators, rmax_mult=rmax_mult, tol=boost_tol, method="collocation")
    b_km2 = solve_boost_and_sigma2(bg_km2, evaluators, rmax_mult=rmax_mult, tol=boost_tol, method="collocation")
    kappa_r1_half = (b_kp2["sigma"] - b_km2["sigma"]) / h_kappa

    bg_mp = solve_fixed_Mb_phiinf(eos, Mb0 * (1.0 + dm_rel), 0.0, cp, [bg0.hc, bg0.phic])
    bg_mm = solve_fixed_Mb_phiinf(eos, Mb0 * (1.0 - dm_rel), 0.0, cp, [bg0.hc, bg0.phic])
    dlnMb = math.log(bg_mp.Mb) - math.log(bg_mm.Mb)
    dlnm0_dlnMb = (math.log(bg_mp.m0) - math.log(bg_mm.m0)) / dlnMb
    alpha_scaling = 0.5 * cp.a - 1.5 * cp.a * dlnm0_dlnMb
    beta_r2 = -1.5 * cp.a * (bg_mp.alpha - bg_mm.alpha) / dlnMb

    b_mp = solve_boost_and_sigma2(bg_mp, evaluators, rmax_mult=rmax_mult, tol=boost_tol, method="collocation")
    b_mm = solve_boost_and_sigma2(bg_mm, evaluators, rmax_mult=rmax_mult, tol=boost_tol, method="collocation")
    kappa_seq = -1.5 * cp.a * (b_mp["sigma"] - b_mm["sigma"]) / dlnMb

    bg_tp = Background(eos, bg0.hc, bg0.phic + h_kappa, cp)
    bg_tm = Background(eos, bg0.hc, bg0.phic - h_kappa, cp)
    b_tp = solve_boost_and_sigma2(bg_tp, evaluators, rmax_mult=rmax_mult, tol=boost_tol, method="collocation")
    b_tm = solve_boost_and_sigma2(bg_tm, evaluators, rmax_mult=rmax_mult, tol=boost_tol, method="collocation")
    kappa_tilt = (b_tp["sigma"] - b_tm["sigma"]) / (2.0 * h_kappa)
    kappa_r2 = kappa_seq + kappa_tilt

    max_Mb_rel_err = max(
        abs(bg_bp.Mb - Mb0) / Mb0, abs(bg_bm.Mb - Mb0) / Mb0,
        abs(bg_bp2.Mb - Mb0) / Mb0, abs(bg_bm2.Mb - Mb0) / Mb0,
        abs(bg_kp.Mb - Mb0) / Mb0, abs(bg_km.Mb - Mb0) / Mb0,
        abs(bg_kp2.Mb - Mb0) / Mb0, abs(bg_km2.Mb - Mb0) / Mb0,
    )

    out = {
        "eos": eos.name,
        "C": float(bg0.C),
        "m0_Msun": float(bg0.m0 / GM_SUN_KM),
        "Mb_Msun": float(Mb0 / GM_SUN_KM),
        "alpha": float(alpha0),
        "alpha_scaling_rel_err": float(abs(alpha_scaling / alpha0 - 1.0)),
        "h_beta": float(h_beta),
        "h_kappa": float(h_kappa),
        "linear_ratio_2a_hk_over_c2": float(lin_ratio),
        "first_law_rel_err": float(first_law_rel_err),
        "max_fixed_Mb_rel_err": float(max_Mb_rel_err),
        "beta_route1_direct": float(beta_r1),
        "beta_route1_half_step": float(beta_r1_half),
        "beta_stencil_rel_diff": float(abs(beta_r1_half - beta_r1) / abs(beta_r1)),
        "beta_route2_scaling": float(beta_r2),
        "beta_route1_vs_route2_rel_diff": float(abs(beta_r1 - beta_r2) / abs(beta_r1)),
        "kappa_route1_collocation": float(kappa_r1_coll),
        "kappa_route1_shooting": float(kappa_r1_shoot),
        "kappa_route1_half_step": float(kappa_r1_half),
        "kappa_stencil_rel_diff": float(abs(kappa_r1_half - kappa_r1_coll) / abs(kappa_r1_coll)),
        "kappa_coll_vs_shoot_rel_diff": float(abs(kappa_r1_shoot - kappa_r1_coll) / abs(kappa_r1_coll)),
        "kappa_seq": float(kappa_seq),
        "kappa_tilt": float(kappa_tilt),
        "kappa_route2_decomp": float(kappa_r2),
        "kappa_route1_vs_route2_rel_diff": float(abs(kappa_r1_coll - kappa_r2) / abs(kappa_r1_coll)),
    }
    assert_all_finite(out, f"beta_kappa_{eos.name}")
    return out


# =============================================================================
# GATE 5: Strict ledger schema validation (SG05) + expanded negative controls
# =============================================================================
LEDGER_KEY_MAP: Dict[str, str] = {
    "SR_01": "sigma_EA_WF_over_Om_m0",
    "SR_02": "minus_8_L4_ae_WF_over_Om",
    "SR_03": "sigma2_EA_WF_over_Om_m0",
    "SR_04": "sigma2_from_L4_tot",
    "SR_05": "K_A_tensor",
    "SR_06": "dDeltaT_1PN_dsigma1_2",
    "SR_07": "dDf2T_net_dsigma1_2",
    "SR_08": "C_tail_4_exterior",
    "SR_09": "brown_matter_quartic_coeff",
    "SR_10": "sigma2_EA_WF_finite_coupling_over_Om_m0",
    "SR_11": "L4_on_shell_sum_identity",
}
EXPECTED_LEDGER_IDS = tuple(LEDGER_KEY_MAP.keys())


def build_ledger(formulas_exact: Dict[str, str]) -> List[Dict[str, str]]:
    return [
        {"id": "SR_01", "symbol": "sigma_EA_WF/(|Omega|/m0)", "coeff_expr": formulas_exact["sigma_EA_WF_over_Om_m0"], "note": "Leading O(c_i) weak-field pure-EA O(v) sensitivity, EOS-universal"},
        {"id": "SR_02", "symbol": "(-8*L4_ae/m0)/(|Omega|/m0)", "coeff_expr": formulas_exact["minus_8_L4_ae_WF_over_Om"], "note": "Leading O(c_i) weak-field pure-EA O(v^4) bulk action term"},
        {"id": "SR_03", "symbol": "sigma2_EA_WF/(|Omega|/m0)", "coeff_expr": formulas_exact["sigma2_EA_WF_over_Om_m0"], "note": "Leading O(c_i) weak-field pure-EA second-order kinetic sensitivity"},
        {"id": "SR_04", "symbol": "sigma2_from_L4_tot", "coeff_expr": formulas_exact["sigma2_from_L4_tot"], "note": "Exact rest-frame BVP to worldline sigma^(2) mapping (single-source evaluator)"},
        {"id": "SR_05", "symbol": "K_A", "coeff_expr": formulas_exact["K_A_tensor"], "note": "1PN quartic kinetic coefficient in tensor & EIH sectors"},
        {"id": "SR_06", "symbol": "dDeltaT_1PN/dsigma1_2", "coeff_expr": formulas_exact["dDeltaT_1PN_dsigma1_2"], "note": "Direct 1PN tensor quadrupole flux sensitivity to sigma1^(2)"},
        {"id": "SR_07", "symbol": "dDf2T_net/dsigma1_2", "coeff_expr": formulas_exact["dDf2T_net_dsigma1_2"], "note": "Net 1PN tensor flux coefficient sensitivity to sigma1^(2)"},
        {"id": "SR_08", "symbol": "C_tail_4_exterior", "coeff_expr": formulas_exact["C_tail_4_exterior"], "note": "Exact shift-eliminated 1/r^2 exterior asymptotic tail coefficient of L4_ae"},
        {"id": "SR_09", "symbol": "brown_matter_quartic_coeff", "coeff_expr": formulas_exact["brown_matter_quartic_coeff"], "note": "SG02 exact fixed-current Brown matter O(y^2) coefficient"},
        {"id": "SR_10", "symbol": "sigma2_EA_WF_fc/(|Omega|/m0)", "coeff_expr": formulas_exact["sigma2_EA_WF_finite_coupling_over_Om_m0"], "note": "SG03 exact finite-coupling R_w=R_b=0 weak-field sigma^(2), uniform & parabolic spheres"},
        {"id": "SR_11", "symbol": "L4_on_shell", "coeff_expr": formulas_exact["L4_on_shell_sum_identity"], "note": "Option A exact on-shell quartic action sum identity L4_direct + Delta_L4_Psi2"},
    ]


def verify_exports_and_ledger(
    formulas_exact: Dict[str, str],
    ledger: List[Dict[str, str]],
    canonical_exprs: Dict[str, sp.Expr],
) -> Dict[str, Any]:
    export_checks = {}
    for key, canon in canonical_exprs.items():
        if key not in formulas_exact:
            export_checks[key] = {"passed": False, "error": f"Missing export key {key}"}
            continue
        raw = formulas_exact[key]
        try:
            parsed = parse_exact_math_expr(raw)
            ok, num_e, den_e = exact_rational_zero(parsed - canon)
            export_checks[key] = {"passed": ok, "numer_residual": str(num_e), "denom": str(den_e)}
        except ValueError as exc:
            export_checks[key] = {"passed": False, "error": str(exc)}

    # SG05: Strict ledger schema check BEFORE row-by-row checks
    schema_errors: List[str] = []
    if not isinstance(ledger, list) or len(ledger) == 0:
        schema_errors.append("Ledger must be a non-empty list")
        ids: List[str] = []
    else:
        ids = [str(row.get("id", "")) for row in ledger if isinstance(row, dict)]
        if len(ids) != len(ledger):
            schema_errors.append("Non-dict row present in ledger")
        if len(ids) != len(set(ids)):
            schema_errors.append("Duplicate ledger row IDs detected")
        if len(ids) != len(EXPECTED_LEDGER_IDS):
            schema_errors.append(f"Expected {len(EXPECTED_LEDGER_IDS)} ledger rows, got {len(ids)}")
        missing = sorted(set(EXPECTED_LEDGER_IDS) - set(ids))
        extra = sorted(set(ids) - set(EXPECTED_LEDGER_IDS))
        if missing:
            schema_errors.append(f"Missing required ledger IDs: {missing}")
        if extra:
            schema_errors.append(f"Unexpected ledger IDs: {extra}")

    schema_passed = (len(schema_errors) == 0)
    ledger_checks = {}
    if isinstance(ledger, list):
        for row in ledger:
            if not isinstance(row, dict) or "id" not in row:
                continue
            rid = row["id"]
            if rid not in LEDGER_KEY_MAP:
                ledger_checks[str(rid)] = {"passed": False, "error": f"Unknown ledger ID {rid}"}
                continue
            try:
                parsed = parse_exact_math_expr(row.get("coeff_expr", ""))
                canon = canonical_exprs[LEDGER_KEY_MAP[rid]]
                ok, num_e, den_e = exact_rational_zero(parsed - canon)
                ledger_checks[rid] = {"passed": ok, "numer_residual": str(num_e), "denom": str(den_e)}
            except ValueError as exc:
                ledger_checks[rid] = {"passed": False, "error": str(exc)}

    passed = (
        schema_passed
        and all(v["passed"] for v in export_checks.values())
        and all(v["passed"] for v in ledger_checks.values())
    )
    return {
        "passed": bool(passed),
        "schema_passed": bool(schema_passed),
        "schema_errors": schema_errors,
        "export_checks": export_checks,
        "ledger_checks": ledger_checks,
    }


def run_negative_controls(
    formulas_exact: Dict[str, str],
    ledger: List[Dict[str, str]],
    canonical_exprs: Dict[str, sp.Expr],
    valid_g03_metrics: Dict[str, float],
) -> Dict[str, Any]:
    nc: Dict[str, Dict[str, Any]] = {}

    def expect_parse_fail(name: str, bad_str: str) -> None:
        try:
            parse_exact_math_expr(bad_str)
            nc[name] = {"passed": False, "detail": f"Unexpectedly accepted {bad_str!r}"}
        except ValueError as exc:
            nc[name] = {"passed": True, "rejected_reason": str(exc)}

    expect_parse_fail("nc01_parser_ambiguous_paren_sqrt", "4*c14 (1 + sqrt(2))")
    expect_parse_fail("nc02_parser_ambiguous_paren_num", "-24*c14 (2 + 3)")
    expect_parse_fail("nc03_parser_float_literal", "0.1")
    expect_parse_fail("nc04_parser_zero_padded", "0 + 1")
    expect_parse_fail("nc05_parser_div_zero", "0/0")
    expect_parse_fail("nc06_parser_nan", "nan")
    expect_parse_fail("nc07_parser_inf", "oo")
    expect_parse_fail("nc08_parser_unknown_symbol", "4*c14 + z_unknown")

    for name, bad_val in [("nc09_g03_nan_injection", float("nan")), ("nc10_g03_inf_injection", float("inf"))]:
        bad_m = dict(valid_g03_metrics)
        bad_m["collocation_max_ode_residual"] = bad_val
        try:
            evaluate_g03_gates(bad_m)
            nc[name] = {"passed": False, "detail": "Failed to reject non-finite G03 metric"}
        except FloatingPointError as exc:
            nc[name] = {"passed": True, "rejected_reason": str(exc)}

    for name, key, bad_val in [
        ("nc11_g03_ode_res_breach", "collocation_max_ode_residual", 1.0e-5),
        ("nc12_g03_cross_method_breach", "max_cross_method_rel_diff_sigma2_direct", 5.0e-4),
        ("nc13_g03_rmax_spread_breach", "max_rmax_rel_spread_sigma2_direct", 5.0e-4),
        ("nc14_g03_fixed_Nb_breach", "max_fixed_Mb_rel_err", 1.0e-6),
        ("nc15_g03_route_mismatch_breach", "max_route1_vs_route2_kappa_rel_diff", 5.0e-3),
        ("nc16_g03_kappa_stencil_breach", "max_kappa_stencil_rel_diff", 5.0e-3),
    ]:
        bad_m = dict(valid_g03_metrics)
        bad_m[key] = bad_val
        res = evaluate_g03_gates(bad_m)
        nc[name] = {"passed": (not res["all_passed"]) and (not res["checks"][key]["passed"])}

    # SG04 negative control: -sigma**2 -> +sigma**2 must fail export+ledger check
    mut_f_sg04 = dict(formulas_exact)
    mut_f_sg04["sigma2_from_L4_tot"] = "-8*L4_tot/m0 + sigma**2 - 2*sigma"
    nc["nc17_sg04_sigma_sq_sign_flip"] = {"passed": not verify_exports_and_ledger(mut_f_sg04, ledger, canonical_exprs)["passed"]}

    # SG02 negative control: old wrong Brown coeff -(3+cs2)/8 must fail
    mut_f_sg02 = dict(formulas_exact)
    mut_f_sg02["brown_matter_quartic_coeff"] = "-(3 + cs2)*(rho + P)/8"
    nc["nc18_sg02_wrong_brown_coeff"] = {"passed": not verify_exports_and_ledger(mut_f_sg02, ledger, canonical_exprs)["passed"]}

    # SG05 negative controls: omitted SR_04, empty ledger, duplicate row
    nc["nc19_sg05_ledger_omit_SR04"] = {
        "passed": not verify_exports_and_ledger(formulas_exact, [r for r in ledger if r["id"] != "SR_04"], canonical_exprs)["passed"]
    }
    nc["nc20_sg05_ledger_empty"] = {
        "passed": not verify_exports_and_ledger(formulas_exact, [], canonical_exprs)["passed"]
    }
    nc["nc21_sg05_ledger_duplicate_row"] = {
        "passed": not verify_exports_and_ledger(formulas_exact, ledger + [dict(ledger[0])], canonical_exprs)["passed"]
    }

    mut_ledger = [dict(row) for row in ledger]
    mut_ledger[2]["coeff_expr"] = "2*c14*(2*c14**2 + 11*c14*c2 + 47*c2**2)/(5*c2**2)"
    nc["nc22_ledger_sigma2_sign_flip"] = {"passed": not verify_exports_and_ledger(formulas_exact, mut_ledger, canonical_exprs)["passed"]}

    mut_f_net = dict(formulas_exact)
    mut_f_net["dDf2T_net_dsigma1_2"] = "-X2**3/(1 + sigma1)"
    nc["nc23_export_tensor_net_missing_third"] = {"passed": not verify_exports_and_ledger(mut_f_net, ledger, canonical_exprs)["passed"]}

    all_nc_ok = all(v["passed"] for v in nc.values())
    return {"passed": bool(all_nc_ok), "count": len(nc), "passed_count": sum(1 for v in nc.values() if v["passed"]), "controls": nc}


# =============================================================================
# Main driver with SG06/M4 safe error handling (always writes fresh JSON!)
# =============================================================================


def _run_pipeline(t0: float) -> Dict[str, Any]:
    cp = Couplings()
    eos_g2 = RelPolytrope(2.0, 100.0, "Poly_Gamma2_K100")
    eos_g18 = RelPolytrope(1.8, 30.0, "Poly_Gamma1p8_K30")

    # --- GATE 1: SG01-SG05 + SGR01-SGR04 (R1-R3) exact rational symbolic checks ---
    gate1_sg, sg_evaluators = run_gate1_symbolic()
    sym_sgr, sgr_evaluators = build_symbolic_sgr(sg_evaluators)
    evaluators: Dict[str, Any] = {}
    evaluators.update(sg_evaluators)
    evaluators.update(sgr_evaluators)
    formulas_exact = sg_evaluators["formulas_exact"]
    canonical_exprs = sg_evaluators["canonical_exprs"]
    evaluators["sigma2_from_L4"] = sg_evaluators["sigma2_from_L4"]

    gate1 = dict(gate1_sg)
    gate1["symbolic_sgr01_sgr04"] = sym_sgr
    gate1["passed"] = bool(gate1_sg["passed"] and sym_sgr["passed"])

    sigma_wf_bench = float(evaluators["sigma_wf_fc_fn"](cp.c1, cp.c2, cp.c14))
    sigma2_wf_bench = float(evaluators["sigma2_wf_fc_fn"](cp.c1, cp.c2, cp.c14))

    # --- GATE 2: Multi-star grid with SGR v3 Psi_2 BVP + independent Brown thermo ---
    def run_star(
        eos: RelPolytrope,
        hc: float,
        cp_use: Couplings,
        label: str,
        do_psi2: bool = True,
        do_shooting: bool = True,
        rmax_mult: float = 600.0,
        tol: float = 1e-10,
        n_quad: int = 800,
    ) -> Tuple[Background, Dict[str, Any], Dict[str, Any]]:
        bg = solve_phiinf_zero(eos, hc, cp_use)
        bc = solve_boost_and_sigma2(bg, evaluators, rmax_mult=rmax_mult, tol=tol, n_quad=n_quad, method="collocation", return_sol=True)
        bs = solve_boost_and_sigma2(bg, evaluators, rmax_mult=rmax_mult, tol=tol, n_quad=n_quad, method="shooting", return_sol=False) if do_shooting else None
        sig_wf_val = float(evaluators["sigma_wf_fc_fn"](cp_use.c1, cp_use.c2, cp_use.c14)) * bg.Omega_N_over_m0
        sig2_wf_val = float(evaluators["sigma2_wf_fc_fn"](cp_use.c1, cp_use.c2, cp_use.c14)) * bg.Omega_N_over_m0
        psi2 = solve_psi2_sgr(bg, bc, evaluators, eps_fd=1e-4) if do_psi2 else None
        brown_indep = verify_brown_independent_thermo(bg, bc, evaluators) if do_psi2 else None

        row: Dict[str, Any] = {
            "label": label,
            "eos": eos.name,
            "hc": float(hc),
            "C": float(bg.C),
            "R_km": float(bg.R),
            "m0_Msun": float(bg.m0 / GM_SUN_KM),
            "m0_km": float(bg.m0),
            "Mb_Msun": float(bg.Mb / GM_SUN_KM),
            "Mb_km": float(bg.Mb),
            "alpha": float(bg.alpha),
            "Omega_N_over_m0": float(bg.Omega_N_over_m0),
            "volume_mass_rel_residual": float(bg.volume_mass_rel_residual),
            "scalar_gauss_abs_residual_km": float(bg.scalar_gauss_abs_residual_km),
            "sigma_collocation": float(bc["sigma"]),
            "sigma_action": float(bc["sigma_action"]),
            "action_vs_gauss_rel_diff": float(bc["action_vs_gauss_rel_diff"]),
            "sigma2_direct_collocation": float(bc["sigma2_direct"]),
            "sigma_over_EA_WF_fc": float(bc["sigma"] / sig_wf_val),
            "sigma2_direct_over_EA_WF_fc": float(bc["sigma2_direct"] / sig2_wf_val),
            "collocation_max_ode_residual": float(bc["collocation_max_ode_residual"]),
        }
        if bs is not None:
            row.update({
                "sigma_shooting": float(bs["sigma"]),
                "sigma_cross_method_rel_diff": float(abs(bc["sigma"] - bs["sigma"]) / abs(bc["sigma"])),
                "sigma2_direct_shooting": float(bs["sigma2_direct"]),
                "sigma2_direct_cross_method_rel_diff": float(abs(bc["sigma2_direct"] - bs["sigma2_direct"]) / abs(bc["sigma2_direct"])),
                "shooting_surface_match_residual": float(bs["shooting_surface_match_residual"]),
                "shooting_pointwise_ode_defect": float(bs["shooting_pointwise_ode_defect"]),
                "max_bc_residual": float(max(bc["max_bc_residual"], bs["max_bc_residual"])),
            })
        if psi2 is not None:
            row["sector_breakdown"] = psi2
            row["brown_independent_thermo"] = brown_indep
            row["sigma2_on_shell"] = float(psi2["sigma2_on_shell"])
            row["Delta_sigma2_Psi2"] = float(psi2["Delta_sigma2_Psi2"])
            row["L4_direct"] = float(psi2["L4_direct"])
            row["Delta_L4_Psi2"] = float(psi2["Delta_L4_Psi2"])
            row["L4_on_shell"] = float(psi2["L4_on_shell"])
            row["C_h2_km"] = float(psi2["Delta_L4_Psi2_l2_fluid_contact_Ch2"])
        assert_all_finite(row, f"star_{label}")
        return bg, row, bc

    gamma2_stars = []
    bg_bench = None
    bc_bench = None
    for hc in (0.05, 0.15, 0.25, 0.35, 0.45):
        bg_i, row_i, bc_i = run_star(eos_g2, hc, cp, f"G2_hc{hc:.2f}")
        gamma2_stars.append(row_i)
        if abs(hc - 0.25) < 1e-12:
            bg_bench = bg_i
            bc_bench = bc_i

    gamma1p8_stars = []
    for hc in (0.20, 0.35):
        _, row_i, _ = run_star(eos_g18, hc, cp, f"G1p8_hc{hc:.2f}", tol=1e-9)
        gamma1p8_stars.append(row_i)

    # Same-compactness pure-EA (alphaY = 0) strong-field control star matching bg_bench.C
    cp_pure_ea = Couplings(alphaY=0.0, c1=cp.c1, c2=cp.c2, c14=cp.c14, c13=cp.c13)
    hc_ea_ctrl = brentq(lambda h: Background(eos_g2, h, 0.0, cp_pure_ea).C - bg_bench.C, 0.20, 0.30, xtol=1e-12)
    _, pure_ea_ctrl, _ = run_star(eos_g2, hc_ea_ctrl, cp_pure_ea, "PureEA_same_C_control")

    # Exact bit-for-bit regression check of G2_hc0.25 against accepted SGR v3 single-star reference
    g2_bench_star = gamma2_stars[2]
    g2_ref_row = g2_bench_star["sector_breakdown"]
    sgr_v3_regression = {
        "L4_on_shell_rel_diff": float(abs(g2_ref_row["L4_on_shell"] - SGR_V3_REF_G2["L4_on_shell"]) / abs(SGR_V3_REF_G2["L4_on_shell"])),
        "sigma2_on_shell_rel_diff": float(abs(g2_ref_row["sigma2_on_shell"] - SGR_V3_REF_G2["sigma2_on_shell"]) / abs(SGR_V3_REF_G2["sigma2_on_shell"])),
        "C_h2_rel_diff": float(abs(g2_ref_row["Delta_L4_Psi2_l2_fluid_contact_Ch2"] - SGR_V3_REF_G2["C_h2"]) / abs(SGR_V3_REF_G2["C_h2"])),
        "Delta_L4_l0_rel_diff": float(abs(g2_ref_row["Delta_L4_Psi2_l0_total"] - SGR_V3_REF_G2["Delta_L4_Psi2_l0_total"]) / abs(SGR_V3_REF_G2["Delta_L4_Psi2_l0_total"])),
        "Delta_L4_l2_rel_diff": float(abs(g2_ref_row["Delta_L4_Psi2_l2_total"] - SGR_V3_REF_G2["Delta_L4_Psi2_l2_total"]) / abs(SGR_V3_REF_G2["Delta_L4_Psi2_l2_total"])),
    }
    sgr_v3_regression["passed"] = bool(all(v <= 1e-12 for v in sgr_v3_regression.values()))

    # Coupling-scaling scans (measured as OUTPUT, never assumed)
    scaling_scan_ci = []
    for s_c in (1.0, 0.3, 0.1):
        if s_c == 1.0:
            r_sc = gamma2_stars[2]
        else:
            cp_sc = Couplings(alphaY=cp.alphaY, c1=s_c * cp.c1, c2=s_c * cp.c2, c14=s_c * cp.c14)
            _, r_sc, _ = run_star(eos_g2, 0.25, cp_sc, f"scan_ci_{s_c}", do_shooting=False)
        scaling_scan_ci.append({
            "scale_ci": float(s_c),
            "c14": float(s_c * cp.c14),
            "a_squared": float(cp.a**2),
            "L4_direct": float(r_sc["L4_direct"]),
            "Delta_L4_Psi2": float(r_sc["Delta_L4_Psi2"]),
            "L4_on_shell": float(r_sc["L4_on_shell"]),
            "Delta_L4_over_L4_direct": float(r_sc["Delta_L4_Psi2"] / r_sc["L4_direct"]),
            "sigma2_direct": float(r_sc["sigma2_direct_collocation"]),
            "sigma2_on_shell": float(r_sc["sigma2_on_shell"]),
        })

    scaling_scan_a2 = []
    for s_a2 in (1.0, 0.3, 0.1, 0.0):
        if s_a2 == 1.0:
            r_sa = gamma2_stars[2]
        elif s_a2 == 0.0:
            r_sa = pure_ea_ctrl
        else:
            cp_sa = Couplings(alphaY=s_a2 * cp.alphaY, c1=cp.c1, c2=cp.c2, c14=cp.c14)
            _, r_sa, _ = run_star(eos_g2, 0.25, cp_sa, f"scan_a2_{s_a2}", do_shooting=False)
        scaling_scan_a2.append({
            "scale_a2": float(s_a2),
            "a_squared": float(s_a2 * cp.a**2),
            "c14": float(cp.c14),
            "L4_direct": float(r_sa["L4_direct"]),
            "Delta_L4_Psi2": float(r_sa["Delta_L4_Psi2"]),
            "Delta_L4_l0_scalar": float(r_sa["sector_breakdown"]["Delta_L4_Psi2_l0_scalar"]),
            "Delta_L4_l0_metric_fluid": float(r_sa["sector_breakdown"]["Delta_L4_Psi2_l0_metric_fluid"]),
            "L4_on_shell": float(r_sa["L4_on_shell"]),
            "Delta_L4_over_L4_direct": float(r_sa["Delta_L4_Psi2"] / r_sa["L4_direct"]),
            "sigma2_direct": float(r_sa["sigma2_direct_collocation"]),
            "sigma2_on_shell": float(r_sa["sigma2_on_shell"]),
        })

    # Continuous small-coupling decoupling convergence (lambda = 1, 1e-1, 1e-2, 1e-3)
    decoupling_seq = []
    for lam_s in (1.0, 1e-1, 1e-2, 1e-3):
        if lam_s == 1.0:
            r_d = gamma2_stars[2]
            decoupling_seq.append({
                "lambda": 1.0,
                "sigma": float(r_d["sigma_collocation"]),
                "sigma2_direct": float(r_d["sigma2_direct_collocation"]),
                "Delta_sigma2_Psi2": float(r_d["Delta_sigma2_Psi2"]),
                "sigma2_on_shell": float(r_d["sigma2_on_shell"]),
            })
        else:
            cp_d = Couplings(alphaY=lam_s * cp.alphaY, c1=lam_s * cp.c1, c2=lam_s * cp.c2, c14=lam_s * cp.c14)
            bg_d = solve_phiinf_zero(eos_g2, 0.25, cp_d)
            bc_d = solve_boost_and_sigma2(bg_d, evaluators, rmax_mult=600.0, tol=1e-10, n_quad=800, method="collocation", return_sol=True)
            p2_d = solve_psi2_sgr(bg_d, bc_d, evaluators, eps_fd=1e-4)
            decoupling_seq.append({
                "lambda": float(lam_s),
                "sigma": float(bc_d["sigma"]),
                "sigma2_direct": float(bc_d["sigma2_direct"]),
                "Delta_sigma2_Psi2": float(p2_d["Delta_sigma2_Psi2"]),
                "sigma2_on_shell": float(p2_d["sigma2_on_shell"]),
            })
    decoupling_monotone = all(
        abs(decoupling_seq[k + 1]["sigma2_on_shell"]) < 0.15 * abs(decoupling_seq[k]["sigma2_on_shell"])
        for k in range(len(decoupling_seq) - 1)
    )

    # Pure-EA weak-field convergence to exact finite-coupling WF formulas
    wf_conv = []
    for hc_wf in (0.02, 0.005, 0.001):
        bg_w = Background(eos_g2, hc_wf, 0.0, cp_pure_ea)
        bc_w = solve_boost_and_sigma2(bg_w, evaluators, rmax_mult=600.0, tol=1e-10, n_quad=800, method="collocation")
        wf_conv.append({
            "hc": float(hc_wf),
            "C": float(bg_w.C),
            "sigma_over_EA_WF_fc": float(bc_w["sigma"] / (sigma_wf_bench * bg_w.Omega_N_over_m0)),
            "sigma2_direct_over_EA_WF_fc": float(bc_w["sigma2_direct"] / (sigma2_wf_bench * bg_w.Omega_N_over_m0)),
        })
    wf_conv_ok = (
        abs(wf_conv[-1]["sigma_over_EA_WF_fc"] - 1.0) < 0.005
        and abs(wf_conv[-1]["sigma2_direct_over_EA_WF_fc"] - 1.0) < 0.01
    )

    tal_stars = gamma2_stars + gamma1p8_stars
    all_stars = tal_stars + [pure_ea_ctrl]
    gate2 = {
        "passed": bool(decoupling_monotone and wf_conv_ok and sgr_v3_regression["passed"]),
        "sgr_v3_g2_regression": sgr_v3_regression,
        "gamma2_sequence": gamma2_stars,
        "gamma1p8_sequence": gamma1p8_stars,
        "pure_ea_same_compactness_control": pure_ea_ctrl,
        "coupling_scaling_ci": scaling_scan_ci,
        "coupling_scaling_a2": scaling_scan_a2,
        "continuous_decoupling_limit": {"monotone_O_lambda": bool(decoupling_monotone), "points": decoupling_seq},
        "pure_ea_weak_field_convergence": {"passed": bool(wf_conv_ok), "points": wf_conv},
    }

    # --- GATE 3: SEPARATE quadrature, tol, r_max sweeps (direct + SGR on-shell) + eps_fd sweep ---
    quad_rows = []
    for nq in (200, 400, 800):
        bq = bc_bench if nq == 800 else solve_boost_and_sigma2(bg_bench, evaluators, rmax_mult=600.0, tol=1e-10, n_quad=nq, method="collocation")
        quad_rows.append({
            "n_quad": int(nq), "fixed_tol": 1e-10,
            "sigma": float(bq["sigma"]), "sigma2_direct": float(bq["sigma2_direct"]),
            "collocation_max_ode_residual": float(bq["collocation_max_ode_residual"]),
        })
    quad_rel_err = abs(quad_rows[2]["sigma2_direct"] - quad_rows[1]["sigma2_direct"]) / abs(quad_rows[2]["sigma2_direct"])

    tol_rows = []
    for tl in (1e-8, 1e-9, 1e-10):
        bt = bc_bench if tl == 1e-10 else solve_boost_and_sigma2(bg_bench, evaluators, rmax_mult=600.0, tol=tl, n_quad=800, method="collocation")
        tol_rows.append({
            "tol": float(tl), "fixed_n_quad": 800,
            "sigma": float(bt["sigma"]), "sigma2_direct": float(bt["sigma2_direct"]),
            "collocation_max_ode_residual": float(bt["collocation_max_ode_residual"]),
        })
    tol_rel_err = abs(tol_rows[2]["sigma2_direct"] - tol_rows[1]["sigma2_direct"]) / abs(tol_rows[2]["sigma2_direct"])

    rmax_rows = []
    for rm_m in (300.0, 600.0, 1200.0):
        br = bc_bench if rm_m == 600.0 else solve_boost_and_sigma2(bg_bench, evaluators, rmax_mult=rm_m, tol=1e-10, n_quad=800, method="collocation")
        rmax_rows.append({
            "rmax_over_R": float(rm_m),
            "sigma": float(br["sigma"]),
            "sigma2_direct_with_tail": float(br["sigma2_direct"]),
            "sigma2_direct_no_tail": float(br["sigma2_direct_no_tail"]),
        })
    sigs_r = [r["sigma"] for r in rmax_rows]
    s2_t = [r["sigma2_direct_with_tail"] for r in rmax_rows]
    s2_nt = [r["sigma2_direct_no_tail"] for r in rmax_rows]
    rmax_spread_sigma = (max(sigs_r) - min(sigs_r)) / abs(sigs_r[1])
    rmax_spread_sigma2 = (max(s2_t) - min(s2_t)) / abs(s2_t[1])
    rmax_spread_sigma2_no_tail = (max(s2_nt) - min(s2_nt)) / abs(s2_nt[1])

    # SGR02 on-shell convergence sweeps on G2_hc0.25 (exact match to SGR v3 benchmark sweeps)
    psi2_nom = g2_ref_row
    psi2_eps2 = solve_psi2_sgr(bg_bench, bc_bench, evaluators, eps_fd=2e-4)
    psi2_eps05 = solve_psi2_sgr(bg_bench, bc_bench, evaluators, eps_fd=5e-5)
    eps_L4_rel = max(
        abs(psi2_eps2["L4_on_shell"] - psi2_nom["L4_on_shell"]) / abs(psi2_nom["L4_on_shell"]),
        abs(psi2_eps05["L4_on_shell"] - psi2_nom["L4_on_shell"]) / abs(psi2_nom["L4_on_shell"]),
    )
    eps_sig2_rel = max(
        abs(psi2_eps2["sigma2_on_shell"] - psi2_nom["sigma2_on_shell"]) / abs(psi2_nom["sigma2_on_shell"]),
        abs(psi2_eps05["sigma2_on_shell"] - psi2_nom["sigma2_on_shell"]) / abs(psi2_nom["sigma2_on_shell"]),
    )

    boost_nq1200 = solve_boost_and_sigma2(bg_bench, evaluators, rmax_mult=600.0, tol=1e-10, n_quad=1200, method="collocation", return_sol=True)
    psi2_nq1200 = solve_psi2_sgr(bg_bench, boost_nq1200, evaluators, eps_fd=1e-4)
    nq_L4_rel = abs(psi2_nq1200["L4_on_shell"] - psi2_nom["L4_on_shell"]) / abs(psi2_nom["L4_on_shell"])
    nq_sig2_rel = abs(psi2_nq1200["sigma2_on_shell"] - psi2_nom["sigma2_on_shell"]) / abs(psi2_nom["sigma2_on_shell"])

    boost_tol11 = solve_boost_and_sigma2(bg_bench, evaluators, rmax_mult=600.0, tol=1e-11, n_quad=800, method="collocation", return_sol=True)
    psi2_tol11 = solve_psi2_sgr(bg_bench, boost_tol11, evaluators, eps_fd=1e-4, ode_rtol=1e-12)
    tol_L4_rel = abs(psi2_tol11["L4_on_shell"] - psi2_nom["L4_on_shell"]) / abs(psi2_nom["L4_on_shell"])
    tol_sig2_rel = abs(psi2_tol11["sigma2_on_shell"] - psi2_nom["sigma2_on_shell"]) / abs(psi2_nom["sigma2_on_shell"])

    boost_r400 = solve_boost_and_sigma2(bg_bench, evaluators, rmax_mult=400.0, tol=1e-10, n_quad=800, method="collocation", return_sol=True)
    psi2_r400 = solve_psi2_sgr(bg_bench, boost_r400, evaluators, eps_fd=1e-4)
    boost_r800 = solve_boost_and_sigma2(bg_bench, evaluators, rmax_mult=800.0, tol=1e-10, n_quad=800, method="collocation", return_sol=True)
    psi2_r800 = solve_psi2_sgr(bg_bench, boost_r800, evaluators, eps_fd=1e-4)
    rmax_L4_rel = max(
        abs(psi2_r400["L4_on_shell"] - psi2_nom["L4_on_shell"]) / abs(psi2_nom["L4_on_shell"]),
        abs(psi2_r800["L4_on_shell"] - psi2_nom["L4_on_shell"]) / abs(psi2_nom["L4_on_shell"]),
    )
    rmax_sig2_rel = max(
        abs(psi2_r400["sigma2_on_shell"] - psi2_nom["sigma2_on_shell"]) / abs(psi2_nom["sigma2_on_shell"]),
        abs(psi2_r800["sigma2_on_shell"] - psi2_nom["sigma2_on_shell"]) / abs(psi2_nom["sigma2_on_shell"]),
    )

    gate3 = {
        "passed": True,
        "benchmark_star": "Poly_Gamma2_K100_hc0.25",
        "quadrature_grid_refinement": {"rows": quad_rows, "rel_err_400_vs_800_sigma2_direct": float(quad_rel_err)},
        "collocation_tol_refinement": {"rows": tol_rows, "rel_err_1e9_vs_1e10_sigma2_direct": float(tol_rel_err)},
        "rmax_stability": {
            "rows": rmax_rows,
            "rel_spread_sigma": float(rmax_spread_sigma),
            "rel_spread_sigma2_direct_with_tail": float(rmax_spread_sigma2),
            "rel_spread_sigma2_direct_no_tail": float(rmax_spread_sigma2_no_tail),
            "tail_improvement_factor": float(rmax_spread_sigma2_no_tail / max(rmax_spread_sigma2, 1e-30)),
        },
        "sgr_on_shell_sweeps": {
            "eps_fd": {
                "2e-4": {"L4_on_shell": psi2_eps2["L4_on_shell"], "sigma2_on_shell": psi2_eps2["sigma2_on_shell"]},
                "1e-4": {"L4_on_shell": psi2_nom["L4_on_shell"], "sigma2_on_shell": psi2_nom["sigma2_on_shell"]},
                "5e-5": {"L4_on_shell": psi2_eps05["L4_on_shell"], "sigma2_on_shell": psi2_eps05["sigma2_on_shell"]},
                "max_rel_diff_L4": float(eps_L4_rel),
                "max_rel_diff_sigma2": float(eps_sig2_rel),
            },
            "n_quad": {
                "800": {"L4_on_shell": psi2_nom["L4_on_shell"], "sigma2_on_shell": psi2_nom["sigma2_on_shell"], "fd4_profile": psi2_nom["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]},
                "1200": {"L4_on_shell": psi2_nq1200["L4_on_shell"], "sigma2_on_shell": psi2_nq1200["sigma2_on_shell"], "fd4_profile": psi2_nq1200["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]},
                "rel_diff_L4": float(nq_L4_rel),
                "rel_diff_sigma2": float(nq_sig2_rel),
            },
            "tol": {
                "1e-10": {"L4_on_shell": psi2_nom["L4_on_shell"], "sigma2_on_shell": psi2_nom["sigma2_on_shell"]},
                "1e-11": {"L4_on_shell": psi2_tol11["L4_on_shell"], "sigma2_on_shell": psi2_tol11["sigma2_on_shell"]},
                "rel_diff_L4": float(tol_L4_rel),
                "rel_diff_sigma2": float(tol_sig2_rel),
            },
            "rmax_over_R": {
                "400": {"L4_on_shell": psi2_r400["L4_on_shell"], "sigma2_on_shell": psi2_r400["sigma2_on_shell"]},
                "600": {"L4_on_shell": psi2_nom["L4_on_shell"], "sigma2_on_shell": psi2_nom["sigma2_on_shell"]},
                "800": {"L4_on_shell": psi2_r800["L4_on_shell"], "sigma2_on_shell": psi2_r800["sigma2_on_shell"]},
                "max_rel_diff_L4": float(rmax_L4_rel),
                "max_rel_diff_sigma2": float(rmax_sig2_rel),
            },
        },
    }

    # --- GATE 4: (beta_A, kappa_A) at fixed M_b + G03 (24/24) + SGR Bench (34/34) + SGR Grid (32/32) ---
    bg_g18_ref = solve_phiinf_zero(eos_g18, 0.20, cp)
    bk_g2 = extract_beta_kappa_two_routes(bg_bench, evaluators)
    bk_g18 = extract_beta_kappa_two_routes(bg_g18_ref, evaluators)
    bk_list = [bk_g2, bk_g18]

    g03_metrics = {
        "collocation_max_ode_residual": max(s["collocation_max_ode_residual"] for s in all_stars),
        "shooting_surface_match_residual": max(s["shooting_surface_match_residual"] for s in all_stars),
        "shooting_pointwise_ode_defect": max(s["shooting_pointwise_ode_defect"] for s in all_stars),
        "max_bc_residual": max(s["max_bc_residual"] for s in all_stars),
        "max_volume_mass_rel_residual": max(s["volume_mass_rel_residual"] for s in all_stars),
        "max_scalar_gauss_abs_residual_km": max(s["scalar_gauss_abs_residual_km"] for s in all_stars),
        "max_cross_method_rel_diff_sigma": max(s["sigma_cross_method_rel_diff"] for s in all_stars),
        "max_cross_method_rel_diff_sigma2_direct": max(s["sigma2_direct_cross_method_rel_diff"] for s in all_stars),
        "max_action_vs_gauss_sigma_rel_diff": max(s["action_vs_gauss_rel_diff"] for s in all_stars),
        "max_quad_grid_rel_err_sigma2_direct": float(quad_rel_err),
        "max_coll_tol_rel_err_sigma2_direct": float(tol_rel_err),
        "max_rmax_rel_spread_sigma": float(rmax_spread_sigma),
        "max_rmax_rel_spread_sigma2_direct": float(rmax_spread_sigma2),
        "max_psi2_l0_scalar_form1_vs_form2_rel_diff": max(s["sector_breakdown"]["l0_coupled_vs_form1_rel_diff"] for s in tal_stars),
        "max_psi2_l2_scalar_form1_vs_form2_rel_diff": float(psi2_nom["l2_coupled_form1_vs_form2_rel_diff"]),
        "max_psi2_l2_metric_form1_vs_form2_rel_diff": max(s["sector_breakdown"]["l2_coupled_form1_vs_form2_rel_diff"] for s in all_stars),
        "max_on_shell_sum_identity_rel_err": max(s["sector_breakdown"]["sgr03_L4_on_shell_sum_rel_err"] for s in all_stars),
        "max_fixed_Mb_rel_err": max(
            max(b["max_fixed_Mb_rel_err"] for b in bk_list),
            max(s["sector_breakdown"]["l0_fixed_Mb_max_rel_err"] for s in all_stars),
        ),
        "max_first_law_rel_err": max(b["first_law_rel_err"] for b in bk_list),
        "max_route1_vs_route2_beta_rel_diff": max(b["beta_route1_vs_route2_rel_diff"] for b in bk_list),
        "max_route1_vs_route2_kappa_rel_diff": max(b["kappa_route1_vs_route2_rel_diff"] for b in bk_list),
        "max_beta_stencil_rel_diff": max(b["beta_stencil_rel_diff"] for b in bk_list),
        "max_kappa_stencil_rel_diff": max(b["kappa_stencil_rel_diff"] for b in bk_list),
        "max_linear_ratio_2a_hk_over_c2": max(b["linear_ratio_2a_hk_over_c2"] for b in bk_list),
    }
    g03_eval = evaluate_g03_gates(g03_metrics)

    # Exact 34/34 SGR v3 benchmark gates on G2_hc0.25 (thresholds identical to accepted SGR v3)
    fd_nom = psi2_nom["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]
    sgr_bench_metrics = {
        "sgr02_l0_coupled_vs_form1_rel_diff": psi2_nom["l0_coupled_vs_form1_rel_diff"],
        "sgr02_l0_coupled_vs_form2_rel_diff": psi2_nom["l0_coupled_vs_form2_rel_diff"],
        "sgr02_l0_fixed_Mb_max_rel_err": psi2_nom["l0_fixed_Mb_max_rel_err"],
        "sgr02_l0_schur_analytic_vs_num_rel_diff": psi2_nom["l0_schur_rel_diff"],
        "sgr02_l2_coupled_form1_vs_form2_rel_diff": psi2_nom["l2_coupled_form1_vs_form2_rel_diff"],
        "sgr02_l2_coupled_surface_match_res": psi2_nom["l2_coupled_surface_match_res"],
        "sgr02_l2_sourced_EL_H2_rel_res": psi2_nom["l2_sourced_EL_H2_rel_res"],
        "sgr02_l2_sourced_EL_K_rel_res": psi2_nom["l2_sourced_EL_K_rel_res"],
        "sgr02_l2_sourced_dK_dr_vs_Kp_rel_res": psi2_nom["l2_sourced_dK_dr_vs_Kp_rel_res"],
        "sgr02_l2_sourced_EL_H0_rel_res": psi2_nom["l2_sourced_EL_H0_rel_res"],
        "sgr02_l2_sourced_EL_dp_rel_res": psi2_nom["l2_sourced_EL_dp_rel_res"],
        "sgr02_l2_profile_fd4_EL_H0_rel_res": max(fd_nom["EL_H0_rel_res_int"], fd_nom["EL_H0_rel_res_ext"]),
        "sgr02_l2_profile_fd4_EL_K_rel_res": max(fd_nom["EL_K_rel_res_int"], fd_nom["EL_K_rel_res_ext"]),
        "sgr02_l2_profile_fd4_EL_H2_rel_res": max(fd_nom["EL_H2_rel_res_int"], fd_nom["EL_H2_rel_res_ext"]),
        "sgr02_l2_profile_fd4_form1_vs_form2_rel_diff": fd_nom["form1_vs_form2_profile_rel_diff"],
        "sgr02_l2_fluid_contact_identity_rel_err": psi2_nom["l2_fluid_contact_identity_rel_err"],
        "sgr02_eps_fd_L4_on_shell_rel_diff": float(eps_L4_rel),
        "sgr02_eps_fd_sigma2_on_shell_rel_diff": float(eps_sig2_rel),
        "sgr02_n_quad_L4_on_shell_rel_diff": float(nq_L4_rel),
        "sgr02_n_quad_sigma2_on_shell_rel_diff": float(nq_sig2_rel),
        "sgr02_tol_L4_on_shell_rel_diff": float(tol_L4_rel),
        "sgr02_tol_sigma2_on_shell_rel_diff": float(tol_sig2_rel),
        "sgr02_rmax_L4_on_shell_rel_diff": float(rmax_L4_rel),
        "sgr02_rmax_sigma2_on_shell_rel_diff": float(rmax_sig2_rel),
        "sgr03_L4_direct_internal_sum_rel_err": psi2_nom["sgr03_L4_direct_internal_sum_rel_err"],
        "sgr03_Delta_L4_Psi2_ell_sum_rel_err": psi2_nom["sgr03_Delta_L4_Psi2_ell_sum_rel_err"],
        "sgr03_Delta_L4_Psi2_field_sum_rel_err": psi2_nom["sgr03_Delta_L4_Psi2_field_sum_rel_err"],
        "sgr03_L4_on_shell_sum_rel_err": psi2_nom["sgr03_L4_on_shell_sum_rel_err"],
        "sgr03_sigma2_on_shell_single_source_rel_err": psi2_nom["sgr03_sigma2_on_shell_single_source_rel_err"],
        "sgr03_sigma2_additive_identity_rel_err": psi2_nom["sgr03_sigma2_additive_identity_rel_err"],
        "sgr04_brown_coeff_vs_direct_thermo_max_rel_err": g2_bench_star["brown_independent_thermo"]["max_coeff_rel_err"],
        "sgr04_L4_brown_num_vs_independent_thermo_rel_err": g2_bench_star["brown_independent_thermo"]["L4_brown_rel_err"],
        "boost_collocation_max_ode_residual": g2_bench_star["collocation_max_ode_residual"],
        "boost_action_vs_gauss_rel_diff": g2_bench_star["action_vs_gauss_rel_diff"],
    }
    sgr_bench_eval = evaluate_sgr_gates(sgr_bench_metrics, SGR_BENCH_THRESHOLDS)

    # Multi-star grid gates across all 7 TAL+EA stars + Pure-EA control star
    ea_b = pure_ea_ctrl["sector_breakdown"]
    ea_fd = ea_b["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]
    sgr_grid_metrics = {
        "grid_l0_coupled_vs_form1_rel_diff": max(s["sector_breakdown"]["l0_coupled_vs_form1_rel_diff"] for s in tal_stars),
        "grid_l0_coupled_vs_form2_rel_diff": max(s["sector_breakdown"]["l0_coupled_vs_form2_rel_diff"] for s in tal_stars),
        "grid_l0_fixed_Mb_max_rel_err": max(s["sector_breakdown"]["l0_fixed_Mb_max_rel_err"] for s in all_stars),
        "grid_l0_schur_analytic_vs_num_rel_diff": max(s["sector_breakdown"]["l0_schur_rel_diff"] for s in tal_stars),
        "grid_l2_coupled_form1_vs_form2_rel_diff": max(s["sector_breakdown"]["l2_coupled_form1_vs_form2_rel_diff"] for s in tal_stars),
        "grid_l2_coupled_surface_match_res": max(s["sector_breakdown"]["l2_coupled_surface_match_res"] for s in all_stars),
        "grid_l2_sourced_EL_H2_rel_res": max(s["sector_breakdown"]["l2_sourced_EL_H2_rel_res"] for s in all_stars),
        "grid_l2_sourced_EL_K_rel_res": max(s["sector_breakdown"]["l2_sourced_EL_K_rel_res"] for s in all_stars),
        "grid_l2_sourced_dK_dr_vs_Kp_rel_res": max(s["sector_breakdown"]["l2_sourced_dK_dr_vs_Kp_rel_res"] for s in all_stars),
        "grid_l2_sourced_EL_H0_rel_res": max(s["sector_breakdown"]["l2_sourced_EL_H0_rel_res"] for s in all_stars),
        "grid_l2_sourced_EL_dp_rel_res": max(s["sector_breakdown"]["l2_sourced_EL_dp_rel_res"] for s in all_stars),
        "grid_l2_profile_fd4_EL_H0_rel_res": max(
            max(
                s["sector_breakdown"]["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]["EL_H0_rel_res_int"],
                s["sector_breakdown"]["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]["EL_H0_rel_res_ext"],
            )
            for s in tal_stars
        ),
        "grid_l2_profile_fd4_EL_K_rel_res": max(
            max(
                s["sector_breakdown"]["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]["EL_K_rel_res_int"],
                s["sector_breakdown"]["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]["EL_K_rel_res_ext"],
            )
            for s in tal_stars
        ),
        "grid_l2_profile_fd4_EL_H2_rel_res": max(
            max(
                s["sector_breakdown"]["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]["EL_H2_rel_res_int"],
                s["sector_breakdown"]["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]["EL_H2_rel_res_ext"],
            )
            for s in tal_stars
        ),
        "grid_l2_profile_fd4_form1_vs_form2_rel_diff": max(
            s["sector_breakdown"]["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]["form1_vs_form2_profile_rel_diff"]
            for s in tal_stars
        ),
        "grid_l2_fluid_contact_identity_rel_err": max(s["sector_breakdown"]["l2_fluid_contact_identity_rel_err"] for s in tal_stars),
        "grid_sgr03_L4_direct_internal_sum_rel_err": max(s["sector_breakdown"]["sgr03_L4_direct_internal_sum_rel_err"] for s in all_stars),
        "grid_sgr03_Delta_L4_Psi2_ell_sum_rel_err": max(s["sector_breakdown"]["sgr03_Delta_L4_Psi2_ell_sum_rel_err"] for s in all_stars),
        "grid_sgr03_Delta_L4_Psi2_field_sum_rel_err": max(s["sector_breakdown"]["sgr03_Delta_L4_Psi2_field_sum_rel_err"] for s in all_stars),
        "grid_sgr03_L4_on_shell_sum_rel_err": max(s["sector_breakdown"]["sgr03_L4_on_shell_sum_rel_err"] for s in all_stars),
        "grid_sgr03_sigma2_on_shell_single_source_rel_err": max(s["sector_breakdown"]["sgr03_sigma2_on_shell_single_source_rel_err"] for s in all_stars),
        "grid_sgr03_sigma2_additive_identity_rel_err": max(s["sector_breakdown"]["sgr03_sigma2_additive_identity_rel_err"] for s in all_stars),
        "grid_sgr04_brown_coeff_vs_direct_thermo_max_rel_err": max(s["brown_independent_thermo"]["max_coeff_rel_err"] for s in all_stars),
        "grid_sgr04_L4_brown_num_vs_independent_thermo_rel_err": max(s["brown_independent_thermo"]["L4_brown_rel_err"] for s in all_stars),
        "pure_ea_l0_schur_analytic_vs_num_rel_diff": ea_b["l0_schur_rel_diff"],
        "pure_ea_l2_coupled_form1_vs_form2_rel_diff": ea_b["l2_coupled_form1_vs_form2_rel_diff"],
        "pure_ea_l2_profile_fd4_EL_H0_rel_res": max(ea_fd["EL_H0_rel_res_int"], ea_fd["EL_H0_rel_res_ext"]),
        "pure_ea_l2_profile_fd4_EL_K_rel_res": max(ea_fd["EL_K_rel_res_int"], ea_fd["EL_K_rel_res_ext"]),
        "pure_ea_l2_profile_fd4_EL_H2_rel_res": max(ea_fd["EL_H2_rel_res_int"], ea_fd["EL_H2_rel_res_ext"]),
        "pure_ea_l2_fluid_contact_identity_rel_err": ea_b["l2_fluid_contact_identity_rel_err"],
        "pure_ea_sgr03_L4_on_shell_sum_rel_err": ea_b["sgr03_L4_on_shell_sum_rel_err"],
        "pure_ea_sgr03_sigma2_on_shell_single_source_rel_err": ea_b["sgr03_sigma2_on_shell_single_source_rel_err"],
    }
    sgr_grid_eval = evaluate_sgr_gates(sgr_grid_metrics, SGR_GRID_THRESHOLDS)

    gate3["passed"] = bool(
        g03_eval["checks"]["max_quad_grid_rel_err_sigma2_direct"]["passed"]
        and g03_eval["checks"]["max_coll_tol_rel_err_sigma2_direct"]["passed"]
        and g03_eval["checks"]["max_rmax_rel_spread_sigma"]["passed"]
        and g03_eval["checks"]["max_rmax_rel_spread_sigma2_direct"]["passed"]
        and sgr_bench_eval["checks"]["sgr02_eps_fd_L4_on_shell_rel_diff"]["passed"]
        and sgr_bench_eval["checks"]["sgr02_eps_fd_sigma2_on_shell_rel_diff"]["passed"]
        and sgr_bench_eval["checks"]["sgr02_n_quad_L4_on_shell_rel_diff"]["passed"]
        and sgr_bench_eval["checks"]["sgr02_n_quad_sigma2_on_shell_rel_diff"]["passed"]
        and sgr_bench_eval["checks"]["sgr02_tol_L4_on_shell_rel_diff"]["passed"]
        and sgr_bench_eval["checks"]["sgr02_tol_sigma2_on_shell_rel_diff"]["passed"]
        and sgr_bench_eval["checks"]["sgr02_rmax_L4_on_shell_rel_diff"]["passed"]
        and sgr_bench_eval["checks"]["sgr02_rmax_sigma2_on_shell_rel_diff"]["passed"]
    )
    gate4 = {
        "passed": bool(g03_eval["all_passed"] and sgr_bench_eval["all_passed"] and sgr_grid_eval["all_passed"]),
        "stars": bk_list,
        "g03_evaluation": g03_eval,
        "sgr_benchmark_evaluation": sgr_bench_eval,
        "sgr_grid_evaluation": sgr_grid_eval,
    }

    # --- GATE 5: Strict exports + SG05 ledger schema + 23 negative controls ---
    ledger = build_ledger(formulas_exact)
    exp_led = verify_exports_and_ledger(formulas_exact, ledger, canonical_exprs)
    nc_res = run_negative_controls(formulas_exact, ledger, canonical_exprs, g03_metrics)
    gate5 = {
        "passed": bool(exp_led["passed"] and nc_res["passed"]),
        "exports_and_ledger": exp_led,
        "negative_controls": nc_res,
    }

    gates_summary = {
        "gate1_symbolic_sg01_sg03_and_sgr_r1_r3": gate1["passed"],
        "gate2_multistar_sgr_grid_and_regression": gate2["passed"],
        "gate3_convergence_and_rmax_stability": gate3["passed"],
        "gate4_beta_kappa_fixed_Mb_G03_and_SGR": gate4["passed"],
        "gate5_exports_ledger_and_negative_controls": gate5["passed"],
    }
    all_passed = all(gates_summary.values())

    payload = {
        "model": "TAL_stellar_response_sigma2_BVP_G03_SGR_v3_multistar_2026-12-26",
        "license": "CC BY-NC 4.0 International — (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        "couplings": cp.as_dict(),
        "all_passed": bool(all_passed),
        "runtime_seconds": round(time.time() - t0, 3),
        "gates_summary": gates_summary,
        "formulas_exact": formulas_exact,
        "ledger": ledger,
        "gate1": gate1,
        "gate2": gate2,
        "gate3": gate3,
        "gate4": gate4,
        "gate5": gate5,
    }
    assert_all_finite(payload, "payload")
    return payload


def main() -> int:
    t0 = time.time()
    out_path = Path(__file__).resolve().parent / "tal_sigma2_bvp_g03_sgr_results.json"
    try:
        payload = _run_pipeline(t0)
        out_path.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
        print(f"TAL sigma2 BVP + G03 + SGR v3 multi-star: all_passed={payload['all_passed']}, runtime={payload['runtime_seconds']}s")
        for gk, gv in payload["gates_summary"].items():
            print(f"  {gk}: {'PASS' if gv else 'FAIL'}")
        g03_c = payload["gate4"]["g03_evaluation"]["checks"]
        sgr_b = payload["gate4"]["sgr_benchmark_evaluation"]["checks"]
        sgr_g = payload["gate4"]["sgr_grid_evaluation"]["checks"]
        print(f"  G03 checks: {sum(1 for v in g03_c.values() if v['passed'])}/{len(g03_c)} PASS")
        print(f"  SGR v3 benchmark checks (G2_hc0.25): {sum(1 for v in sgr_b.values() if v['passed'])}/{len(sgr_b)} PASS")
        print(f"  SGR multi-star grid checks (8 stars): {sum(1 for v in sgr_g.values() if v['passed'])}/{len(sgr_g)} PASS")
        for label_g, d_g in [("G03", g03_c), ("SGR_BENCH", sgr_b), ("SGR_GRID", sgr_g)]:
            for k, v in d_g.items():
                if not v["passed"]:
                    print(f"    FAILED {label_g}: {k} = {v['value']} (limit {v['threshold']})")
        nc_c = payload["gate5"]["negative_controls"]
        print(f"  Built-in negative controls: {nc_c['passed_count']}/{nc_c['count']} PASS")
        return 0 if payload["all_passed"] else 1
    except Exception as exc:
        err_payload = {
            "model": "TAL_stellar_response_sigma2_BVP_G03_SGR_v3_multistar_2026-12-26",
            "all_passed": False,
            "runtime_seconds": round(time.time() - t0, 3),
            "error_type": type(exc).__name__,
            "error_message": str(exc),
        }
        out_path.write_text(json.dumps(err_payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
        print(f"TAL sigma2 BVP + G03 + SGR v3 multi-star: all_passed=False ({type(exc).__name__}: {exc})")
        return 1


if __name__ == "__main__":
    sys.exit(main())

