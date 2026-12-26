#!/usr/bin/env python3
"""
High-Mass 2.01 M_sun NS Branch (PSR J0348+0432), Joint Multi-Pulsar
(PSR J1738+0333 + PSR J0348+0432) Dipole Bounds, and 2.01+1.20 M_sun
3G GW (ET-D, CE) Fisher Detectability in the Common Massless Disformal
TAL + c_13 = 0 Einstein-Aether Model.

Standalone script (relative paths only).
License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq, differential_evolution, minimize, minimize_scalar

BASE_DIR = Path(__file__).resolve().parent
INPUTS_DIR = BASE_DIR / "inputs"
OUT_JSON = BASE_DIR / "tal_multipulsar_2M_bounds_results.json"

sys.path.insert(0, str(BASE_DIR))
import tal_sgr_bvp_core as bvp
import tal_2pn_spa_core as spa_core

LICENSE_LINE = (
    "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi "
    "(ORCID: 0009-0005-6300-074X)"
)

PI = math.pi
C_LIGHT_M_S = 299792458.0
MPC_M = 3.0856775814913673e22
T_SUN_SEC = 4.9254909476412675e-6
SEC_PER_DAY = 86400.0

EOS_ORDER = ["SLy4", "APR4", "MPA1", "H4"]

# Observational PPN / BBN / GW170817 limits
OBS_SHAO12_ALPHA1_ABS_MAX = 4.0e-5
OBS_SHAO13_ALPHA2_MAX = 1.6e-9
OBS_CASSINI_GAMMA_MINUS_1 = 2.3e-5
OBS_BBN_GN_GCOSMO_MAX = 0.125

# PSR J1738+0333 (Freire et al. 2012, MNRAS 423, 3328, Table 1)
J1738_M_NS_MSUN = 1.46
J1738_M_WD_MSUN = 0.181
J1738_PB_DAYS = 0.3547907398724
J1738_PDOT_INT = -25.9e-15
J1738_PDOT_GR_PUB = -27.7e-15
J1738_PDOT_XS_MEAN = 2.0e-15
J1738_PDOT_XS_SIGMA_MINUS = 3.6e-15

# PSR J0348+0432 (Antoniadis et al. 2013, Science 340, 448; arXiv:1304.6875)
J0348_M_NS_MSUN = 2.01
J0348_M_WD_MSUN = 0.172
J0348_PB_DAYS = 0.102424062722
J0348_PDOT_OBS = -2.73e-13
J0348_PDOT_OBS_SIGMA = 0.45e-13
J0348_DELTA_PDOT_KIN = 0.016e-13
J0348_DELTA_PDOT_KIN_SIGMA = 0.003e-13
J0348_PDOT_GR_PUB = -2.58e-13
J0348_PDOT_GR_SIGMA_MINUS = 0.11e-13
J0348_PDOT_GR_SIGMA_PLUS = 0.07e-13
# Intrinsic excess Pdot_b^{int} - Pdot_b^{GR}, with conservative sigma
J0348_PDOT_INT = J0348_PDOT_OBS - J0348_DELTA_PDOT_KIN  # -2.746e-13 s/s
J0348_PDOT_XS_MEAN = J0348_PDOT_INT - J0348_PDOT_GR_PUB  # -0.166e-13 s/s
J0348_PDOT_XS_SIGMA = math.sqrt(
    J0348_PDOT_OBS_SIGMA ** 2
    + J0348_DELTA_PDOT_KIN_SIGMA ** 2
    + J0348_PDOT_GR_SIGMA_MINUS ** 2
)  # 0.463259e-13 s/s

# Chi-square 95% CL thresholds (df=1 and df=2)
DELTA_CHI2_95_1D = 3.841458820694124
DELTA_CHI2_95_2D = 5.991464547107979

# Surviving pulsar-allowed benchmark point (c_14 / c_1 = 0.4)
SURV_C1 = 1.0e-5
SURV_C14 = 4.0e-6
SURV_ALPHA_Y = 4.6993913360149166e-5
HALVED_C1 = 2.5e-6
HALVED_C14 = 2.0e-6
SMOOTH_C14_MIN = 2.0e-6
SMOOTH_C14_MAX = 1.0e-5
SMOOTH_RATIO_MIN = 1.02
SMOOTH_RATIO_MAX = 8.00

# Fisher quadrature settings
N_QUAD_MAIN = 2000
N_QUAD_FINE = 4000
D_REF_MPC = 40.0

_SHARED_EVALUATORS: Dict[str, Any] = {}


# =============================================================================
# 1. Statistical & Einstein-Aether Helpers
# =============================================================================

def normal_cdf(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def normal_ppf(p: float) -> float:
    return float(brentq(lambda z: normal_cdf(z) - p, -10.0, 10.0, xtol=1.0e-14))


def single_pulsar_dipole_bounds(mu: float, sig: float, pdot_gr_abs: float) -> Dict[str, float]:
    """Derive 95% CL upper bounds on |Pdot_b^dip| (physical Pdot_b^dip <= 0)."""
    bound_2sigma = max(0.0, -(mu - 2.0 * sig))
    z95 = normal_ppf(0.975)
    bound_1p96sigma = max(0.0, -(mu - z95 * sig))
    # Physical truncated-Gaussian 95% CL: P(X <= x_95 | X <= 0) = 0.05
    p_neg = normal_cdf(-mu / sig)
    x_95_trunc = mu + sig * normal_ppf(0.05 * p_neg)
    bound_trunc_95 = max(0.0, -x_95_trunc)
    return {
        "mu_s_per_s": mu,
        "sigma_s_per_s": sig,
        "pdot_dip_max_2sigma": bound_2sigma,
        "pdot_dip_max_1p96sigma": bound_1p96sigma,
        "pdot_dip_max_trunc_gauss_95": bound_trunc_95,
        "ratio_max_2sigma": bound_2sigma / pdot_gr_abs,
        "ratio_max_1p96sigma": bound_1p96sigma / pdot_gr_abs,
        "ratio_max_trunc_gauss_95": bound_trunc_95 / pdot_gr_abs,
    }


def c2_zero_alpha2(c14: float) -> float:
    """Exact c_13 = 0 curve where alpha_2^ae = 0 and c_S^2 = 1."""
    if c14 >= 0.5:
        raise ValueError(f"c14={c14} must be < 0.5 for c2_zero_alpha2.")
    return c14 / (1.0 - 2.0 * c14)


def c2_on_alpha2_slice(c14: float, delta_c2: float = 1.0e-9) -> float:
    """Conditional prior / studied slice: c_2 = c_14/(1 - 2*c_14) + O(1e-9).

    This is not a direct weak-field measurement. Shao et al. (2013), Classical and
    Quantum Gravity 30, 165019, DOI 10.1088/0264-9381/30/16/165019, arXiv:1307.2552,
    constrain the strong-field generalization hat alpha2, not automatically the bare
    weak-field alpha2.
    """
    if c14 == 0.0:
        return 0.0
    return c2_zero_alpha2(c14) + delta_c2


def ea_c13_zero_observables(c1: float, c14: float, c2: float) -> Dict[str, Any]:
    """Exact c_13 = 0 Einstein-aether mode speeds, PPN parameters, BBN ratio,
    and stability / no-ghost / no-Cherenkov predicates.
    """
    cT2 = 1.0
    if c14 == 0.0 and c1 == 0.0 and c2 == 0.0:
        return {
            "is_gr": True,
            "cT2": 1.0,
            "cV2": 1.0,
            "cS2": 1.0,
            "alpha1": 0.0,
            "alpha2": 0.0,
            "alpha2_alt": 0.0,
            "bbn_frac_dev": 0.0,
            "stable": True,
        }
    pos_c14 = (c14 > 0.0) and (c14 < 2.0)
    pos_c1 = c1 > 0.0
    pos_c2 = c2 > 0.0
    pos_2c1_m_c14 = (2.0 * c1 - c14) > 0.0
    if not (pos_c14 and pos_c1 and pos_c2 and pos_2c1_m_c14):
        return {
            "is_gr": False,
            "cT2": cT2,
            "cV2": float("nan"),
            "cS2": float("nan"),
            "alpha1": -4.0 * c14,
            "alpha2": float("nan"),
            "alpha2_alt": float("nan"),
            "bbn_frac_dev": float("nan"),
            "stable": False,
        }
    cV2 = c1 / c14
    cS2 = ((2.0 - c14) * c2) / ((2.0 + 3.0 * c2) * c14)
    alpha1 = -4.0 * c14
    alpha2 = 0.5 * alpha1 + (c14 * (3.0 * c2 + c14)) / (c2 * (2.0 - c14))
    alpha2_alt = (c14 * (c14 + 2.0 * c2 * c14 - c2)) / (c2 * (2.0 - c14))
    bbn_frac_dev = (c14 + 3.0 * c2) / (2.0 + 3.0 * c2)
    qS_pos = (2.0 + 3.0 * c2) / c2 > 0.0
    stable = bool(
        pos_c14
        and pos_c1
        and pos_c2
        and pos_2c1_m_c14
        and qS_pos
        and (cV2 >= 1.0 - 1.0e-15)
        and (cS2 >= 1.0 - 1.0e-15)
    )
    return {
        "is_gr": False,
        "cT2": cT2,
        "cV2": cV2,
        "cS2": cS2,
        "alpha1": alpha1,
        "alpha2": alpha2,
        "alpha2_alt": alpha2_alt,
        "bbn_frac_dev": bbn_frac_dev,
        "stable": stable,
    }


def dipole_d2_components(
    c1: float,
    c14: float,
    c2: float,
    alphaY: float,
    delta_q_hat: float,
    delta_s_hat: float,
    q1_hat: float = 0.0,
    q2_hat: float = 0.0,
    s1_hat: float = 0.0,
    s2_hat: float = 0.0,
) -> Dict[str, float]:
    """Exact leading -1PN dipole flux coefficients d2_S, d2_EA, d2_tot."""
    if alphaY < 0.0:
        raise ValueError("alphaY must be >= 0.")
    a = math.sqrt(alphaY / (4.0 * PI)) if alphaY > 0.0 else 0.0
    G_E = 1.0 / (1.0 - 0.5 * c14) if c14 != 0.0 else 1.0
    sig1 = c14 * s1_hat
    sig2 = c14 * s2_hat
    q1 = a * q1_hat
    q2 = a * q2_hat
    G_eff = G_E / ((1.0 + sig1) * (1.0 + sig2)) + q1 * q2
    G_over_Geff = 1.0 / G_eff

    delta_q = a * delta_q_hat
    d2_S = (5.0 / 96.0) * G_over_Geff * (delta_q ** 2)

    if c14 == 0.0:
        d2_EA_S1 = 0.0
        d2_EA_S0 = 0.0
        d2_EA = 0.0
    else:
        obs = ea_c13_zero_observables(c1, c14, c2)
        if not obs["stable"]:
            raise ValueError(f"Unstable EA couplings: c1={c1}, c14={c14}, c2={c2}")
        cV = math.sqrt(obs["cV2"])
        cS = math.sqrt(obs["cS2"])
        W_S1 = 1.0 / (c14 * (cV ** 3))
        W_S0 = 1.0 / (c14 * (2.0 - c14) * (cS ** 3))
        if s1_hat != 0.0 or s2_hat != 0.0:
            s1 = sig1 / (1.0 + sig1)
            s2 = sig2 / (1.0 + sig2)
            delta_s = s1 - s2
        else:
            delta_s = c14 * delta_s_hat
        d2_EA_S1 = (5.0 / 24.0) * G_over_Geff * (delta_s ** 2) * W_S1
        d2_EA_S0 = (5.0 / 24.0) * G_over_Geff * (delta_s ** 2) * W_S0
        d2_EA = d2_EA_S1 + d2_EA_S0

    return {
        "d2_S": d2_S,
        "d2_EA_S1": d2_EA_S1,
        "d2_EA_S0": d2_EA_S0,
        "d2_EA": d2_EA,
        "d2_tot": d2_S + d2_EA,
        "G_eff": G_eff,
    }


# =============================================================================
# 2. High-Mass TOV & SGR v3 v2 BVP Solver
# =============================================================================



def dipole_d2_direct(
    c1: float,
    c14: float,
    c2: float,
    alphaY: float,
    q1: float,
    q2: float,
    sigma1: float,
    sigma2: float = 0.0,
) -> Dict[str, float]:
    """Exact leading -1PN dipole flux from direct BVP sensitivities (no linear sigma scaling)."""
    if alphaY < 0.0:
        raise ValueError("alphaY must be >= 0.")
    G_E = 1.0 / (1.0 - 0.5 * c14) if c14 != 0.0 else 1.0
    G_eff = G_E / ((1.0 + sigma1) * (1.0 + sigma2)) + q1 * q2
    G_over_Geff = 1.0 / G_eff
    delta_q = q1 - q2
    d2_S = (5.0 / 96.0) * G_over_Geff * (delta_q ** 2)
    if c14 == 0.0:
        d2_EA_S1 = 0.0
        d2_EA_S0 = 0.0
        d2_EA = 0.0
    else:
        obs = ea_c13_zero_observables(c1, c14, c2)
        if not obs["stable"]:
            raise ValueError(f"Unstable EA couplings: c1={c1}, c14={c14}, c2={c2}")
        cV = math.sqrt(obs["cV2"])
        cS = math.sqrt(obs["cS2"])
        W_S1 = 1.0 / (c14 * (cV ** 3))
        W_S0 = 1.0 / (c14 * (2.0 - c14) * (cS ** 3))
        s1 = sigma1 / (1.0 + sigma1)
        s2 = sigma2 / (1.0 + sigma2)
        delta_s = s1 - s2
        d2_EA_S1 = (5.0 / 24.0) * G_over_Geff * (delta_s ** 2) * W_S1
        d2_EA_S0 = (5.0 / 24.0) * G_over_Geff * (delta_s ** 2) * W_S0
        d2_EA = d2_EA_S1 + d2_EA_S0
    return {
        "d2_S": d2_S,
        "d2_EA_S1": d2_EA_S1,
        "d2_EA_S0": d2_EA_S0,
        "d2_EA": d2_EA,
        "d2_tot": d2_S + d2_EA,
        "G_eff": G_eff,
    }


def build_smooth_bvp_interpolators(
    bvp_diag: Dict[str, Any], mass: float
) -> Dict[str, Tuple[RectBivariateSpline, CubicSpline]]:
    """Build smooth-domain (c14 >= 2e-6) log-sigma_A 2D spline and alpha_A 1D spline."""
    ratio_grid = np.array(bvp_diag["direct_bvp_grid"]["ratio_grid"], dtype=float)
    slices_all = bvp_diag["direct_bvp_grid"]["grid_slices"]
    out: Dict[str, Tuple[RectBivariateSpline, CubicSpline]] = {}
    for eos in EOS_ORDER:
        sl = sorted(
            [
                s for s in slices_all
                if s["eos"] == eos
                and abs(float(s["target_M_Msun"]) - mass) < 1.0e-6
                and float(s["c14"]) >= SMOOTH_C14_MIN - 1.0e-15
            ],
            key=lambda s: float(s["c14"]),
        )
        x_c14 = np.log(np.array([float(s["c14"]) for s in sl]))
        y_rat = np.log(ratio_grid)
        Z_sig = np.array([[float(r["sigma_A"]) for r in s["rows"]] for s in sl])
        if np.any(Z_sig <= 0.0):
            raise RuntimeError(f"Non-positive sigma_A in smooth domain for {eos} M={mass}")
        A_arr = np.array([float(s["alpha_A"]) for s in sl])
        out[eos] = (
            RectBivariateSpline(x_c14, y_rat, np.log(Z_sig), kx=3, ky=3),
            CubicSpline(x_c14, A_arr),
        )
    return out


def eval_smooth_sigma_alpha(
    spl_sig: RectBivariateSpline, spl_alp: CubicSpline, c1: float, c14: float
) -> Tuple[float, float]:
    rat = c1 / c14
    if c14 < SMOOTH_C14_MIN * (1.0 - 1.0e-12) or c14 > SMOOTH_C14_MAX * (1.0 + 1.0e-12):
        raise ValueError(f"c14={c14} outside smooth domain")
    if rat < SMOOTH_RATIO_MIN * (1.0 - 1.0e-12) or rat > SMOOTH_RATIO_MAX * (1.0 + 1.0e-12):
        raise ValueError(f"c1/c14={rat} outside smooth domain")
    return math.exp(float(spl_sig(math.log(c14), math.log(rat))[0, 0])), float(spl_alp(math.log(c14)))


def star_dict_for_spa(st: Dict[str, Any]) -> Dict[str, float]:
    """Direct BVP star dictionary for TAL2PNSPACalculator (zero coupling rescaling)."""
    return {
        "m0_Msun": float(st["M_Msun"]),
        "C": float(st["C"]),
        "alpha": float(st["alpha_A"]),
        "sigma": float(st["sigma_A"]),
        "sigma2": float(st["sigma2_on_shell"]),
        "beta": float(st["beta_A"]),
        "kappa": float(st["kappa_A"]),
    }


def _find_hc_for_mass(
    eos: Any, target_msun: float, cp: Any, hc_lo: float, hc_hi: float
) -> float:
    def f(hc: float) -> float:
        bg = bvp.solve_phiinf_zero(eos, float(hc), cp)
        return float(bg.m0 / bvp.GM_SUN_KM - target_msun)

    flo = f(hc_lo)
    fhi = f(hc_hi)
    if flo * fhi > 0.0:
        raise RuntimeError(
            f"Mass {target_msun} not bracketed in [{hc_lo}, {hc_hi}]: f_lo={flo:.4e}, f_hi={fhi:.4e}"
        )
    return float(brentq(f, hc_lo, hc_hi, xtol=1.0e-11, rtol=1.0e-11))


def _solve_star_worker(task: Tuple[str, float, float, float, int]) -> Dict[str, Any]:
    eos_name, target_msun, hc_lo, hc_hi, n_quad = task
    cp = bvp.Couplings()
    eos = bvp.PiecewisePolytropeEOS.from_read2009(eos_name)
    ev = _SHARED_EVALUATORS

    if abs(hc_hi - hc_lo) < 1.0e-15:
        hc = float(hc_lo)
    else:
        hc = _find_hc_for_mass(eos, target_msun, cp, hc_lo, hc_hi)
    bg = bvp.solve_phiinf_zero(eos, hc, cp)
    try:
        bc = bvp.solve_boost_and_sigma2(
            bg, ev, rmax_mult=600.0, tol=1.0e-8, n_quad=n_quad, method="collocation", return_sol=True
        )
    except RuntimeError:
        bc = bvp.solve_boost_and_sigma2(
            bg, ev, rmax_mult=600.0, tol=5.0e-8, n_quad=n_quad, method="collocation", return_sol=True
        )
    bs = bvp.solve_boost_and_sigma2(
        bg, ev, rmax_mult=600.0, tol=1.0e-9, n_quad=n_quad, method="shooting", return_sol=False
    )
    psi2 = bvp.solve_psi2_sgr(bg, bc, ev, eps_fd=1.0e-4)
    try:
        bk = bvp.extract_beta_kappa_two_routes(bg, ev, boost_tol=1.0e-8)
    except RuntimeError:
        bk = bvp.extract_beta_kappa_two_routes(bg, ev, boost_tol=5.0e-8)

    _, _, _, cs2_c = eos.values(hc)
    rho_c_cgs = eos.rho_cgs_from_h(hc)
    m0_msun = float(bg.m0 / bvp.GM_SUN_KM)
    sig_c = float(bc["sigma"])
    sig_s = float(bs["sigma"])
    alp = float(bg.alpha)
    q_A = alp / (1.0 + sig_c)
    s_A = sig_c / (1.0 + sig_c)

    sig_rel = abs(sig_c - sig_s) / max(abs(sig_s), 1.0e-30)
    c_h2 = float(psi2["Delta_L4_Psi2_l2_fluid_contact_Ch2"])
    max_mb_err = float(bk["max_fixed_Mb_rel_err"])
    beta_diff = float(bk["beta_route1_vs_route2_rel_diff"])
    kappa_diff = float(bk["kappa_route1_vs_route2_rel_diff"])

    ok = bool(
        abs(m0_msun - target_msun) < 1.0e-8
        and sig_rel < 1.0e-5
        and abs(c_h2) < 1.0e-12
        and max_mb_err < 1.0e-6
        and beta_diff < 5.0e-4
        and kappa_diff < 5.0e-4
    )

    return {
        "eos": eos_name,
        "target_M_Msun": float(target_msun),
        "n_quad": int(n_quad),
        "hc": float(hc),
        "M_Msun": m0_msun,
        "R_km": float(bg.R),
        "C": float(bg.C),
        "rho_c_cgs": float(rho_c_cgs),
        "cs2_c": float(cs2_c),
        "causal": bool(cs2_c <= 1.0),
        "alpha_A": alp,
        "q_A": q_A,
        "sigma_A": sig_c,
        "s_A": s_A,
        "sigma_A_shooting": sig_s,
        "sigma_boost_colloc_shoot_rel_diff": float(sig_rel),
        "L4_on_shell": float(psi2["L4_on_shell"]),
        "sigma2_on_shell": float(psi2["sigma2_on_shell"]),
        "C_h2_km": c_h2,
        "beta_A": float(bk["beta_route1_direct"]),
        "kappa_A": float(bk["kappa_route1_collocation"]),
        "diagnostics": {
            "max_fixed_Mb_rel_err": max_mb_err,
            "beta_two_route_rel_diff": beta_diff,
            "kappa_two_route_rel_diff": kappa_diff,
            "kappa_coll_vs_shoot_rel_diff": float(bk["kappa_coll_vs_shoot_rel_diff"]),
            "collocation_max_ode_residual": float(bc["collocation_max_ode_residual"]),
            "shooting_surface_match_residual": float(bs["shooting_surface_match_residual"]),
        },
        "passed": ok,
    }


def compute_exact_gr_tov_mmax_and_brackets() -> Tuple[Dict[str, Any], Dict[str, Dict[float, Tuple[float, float]]]]:
    cp_gr = bvp.Couplings(alphaY=0.0, c1=0.0, c2=0.0, c14=0.0)
    cp_tal = bvp.Couplings()
    summary: Dict[str, Any] = {}
    brackets: Dict[str, Dict[float, Tuple[float, float]]] = {}

    for name in EOS_ORDER:
        eos = bvp.PiecewisePolytropeEOS.from_read2009(name)
        hcs = np.linspace(0.05, 1.05, 120)
        ms = np.array([bvp.Background(eos, float(h), 0.0, cp_gr).m0 / bvp.GM_SUN_KM for h in hcs])
        idx_max = int(np.argmax(ms))
        h_lo = float(hcs[max(0, idx_max - 2)])
        h_hi = float(hcs[min(len(hcs) - 1, idx_max + 2)])
        opt = minimize_scalar(
            lambda h: -(bvp.Background(eos, float(h), 0.0, cp_gr).m0 / bvp.GM_SUN_KM),
            bounds=(h_lo, h_hi),
            method="bounded",
            options={"xatol": 1.0e-9},
        )
        hc_max = float(opt.x)
        bg_max = bvp.Background(eos, hc_max, 0.0, cp_gr)
        m_max = float(bg_max.m0 / bvp.GM_SUN_KM)
        _, _, _, cs2_max = eos.values(hc_max)

        # Verify TAL-coupled M_max also >= 2.01 M_sun
        bg_max_tal = bvp.solve_phiinf_zero(eos, hc_max, cp_tal)
        m_max_tal = float(bg_max_tal.m0 / bvp.GM_SUN_KM)

        # Build brackets for 1.20, 1.46, 1.90, 2.01 M_sun
        eos_br: Dict[float, Tuple[float, float]] = {}
        # Dense scan up to hc_max
        h_scan = np.linspace(0.05, hc_max, 80)
        m_scan = np.array([bvp.Background(eos, float(h), 0.0, cp_gr).m0 / bvp.GM_SUN_KM for h in h_scan])
        for tm in [1.20, 1.46, 1.90, 2.01]:
            found = None
            for j in range(len(h_scan) - 1):
                if m_scan[j] <= tm <= m_scan[j + 1]:
                    lo = max(0.04, float(h_scan[j]) * 0.98)
                    hi = min(hc_max, float(h_scan[j + 1]) * 1.02)
                    found = (lo, hi)
                    break
            if found is None and tm <= m_max:
                found = (float(h_scan[-3]), hc_max)
            if found is None:
                raise RuntimeError(f"Could not bracket M={tm} Msun for {name} (M_max={m_max:.5f})")
            eos_br[tm] = found
        brackets[name] = eos_br

        summary[name] = {
            "gr_tov_M_max_Msun": m_max,
            "tal_M_at_hc_max_Msun": m_max_tal,
            "gr_tov_hc_max": hc_max,
            "gr_tov_R_M_max_km": float(bg_max.R),
            "gr_tov_C_M_max": float(bg_max.C),
            "gr_tov_rho_c_M_max_cgs": float(eos.rho_cgs_from_h(hc_max)),
            "gr_tov_cs2_c_M_max": float(cs2_max),
            "causal_at_M_max": bool(cs2_max <= 1.0),
            "supports_2p01_Msun": bool(m_max >= 2.01 and m_max_tal >= 2.01),
            "margin_above_2p01_Msun": float(m_max - 2.01),
        }

    return summary, brackets


# =============================================================================
# 3. 3G Detector PSDs & 4x4 Fisher Projection
# =============================================================================

def psd_etd_single_L(f: np.ndarray) -> np.ndarray:
    """Einstein Telescope ET-D xylophone analytic approximation (Hild et al. 2011)."""
    x = f / 100.0
    return 1.0e-50 * (
        1.70e-6 * x ** (-8.0)
        + 0.85 * x ** (-2.0)
        + 7.80 * x ** (-0.25)
        + 0.65 * x ** (1.90)
    )


def psd_etd_triangular_3ifo(f: np.ndarray) -> np.ndarray:
    """ET-D 10 km triangular 3-interferometer effective PSD: S_h^eff = (4/9) S_h^{1L}."""
    return (4.0 / 9.0) * psd_etd_single_L(f)


def psd_ce_40km(f: np.ndarray) -> np.ndarray:
    """Cosmic Explorer 40 km wide-band analytic fit (Kastha et al. 2018, Eq. 3.7)."""
    return (
        5.62e-51
        + 6.69e-50 * f ** (-0.125)
        + 7.80e-31 * f ** (-20.0)
        + 4.35e-43 * f ** (-6.0)
        + 1.63e-53 * f
        + 2.44e-56 * f ** 2
        + 5.45e-66 * f ** 5
    )


DETECTORS_3G = {
    "ET-D": {"psd_fn": psd_etd_triangular_3ifo, "f_min": 5.0, "label": "ET-D (10 km triangular 3-IFO, 5 Hz)"},
    "CE": {"psd_fn": psd_ce_40km, "f_min": 5.0, "label": "Cosmic Explorer (40 km wide-band, 5 Hz)"},
}


def spa_amplitude_opt(M_c_Msun: float, D_L_Mpc: float) -> float:
    D_L_m = D_L_Mpc * MPC_M
    M_c_sec = M_c_Msun * T_SUN_SEC
    return math.sqrt(5.0 / 24.0) * (PI ** (-2.0 / 3.0)) * (C_LIGHT_M_S / D_L_m) * (M_c_sec ** (5.0 / 6.0))


def spa_amplitude_avg(M_c_Msun: float, D_L_Mpc: float) -> float:
    return 0.4 * spa_amplitude_opt(M_c_Msun, D_L_Mpc)


def gr_2pn_phase_basis(f: np.ndarray, M_tot_Msun: float, nu: float) -> np.ndarray:
    x = (PI * M_tot_Msun * T_SUN_SEC * f) ** (2.0 / 3.0)
    pref = 3.0 / (128.0 * nu)
    phi2 = 3715.0 / 756.0 + 55.0 * nu / 9.0
    dphi2_dnu = 55.0 / 9.0
    phi3 = -16.0 * PI
    phi4 = 15293365.0 / 508032.0 + 27145.0 * nu / 504.0 + 3085.0 * nu ** 2 / 72.0
    dphi4_dnu = 27145.0 / 504.0 + 3085.0 * nu / 36.0

    dpsi_dtc = 2.0 * PI * f
    dpsi_dphic = -np.ones_like(f)
    dpsi_dlnMc = pref * (
        (-5.0 / 3.0) * x ** (-2.5)
        + (-1.0) * phi2 * x ** (-1.5)
        + (-2.0 / 3.0) * phi3 * x ** (-1.0)
        + (-1.0 / 3.0) * phi4 * x ** (-0.5)
    )
    dpsi_dnu = pref * (
        (dphi2_dnu - (2.0 / 5.0) * phi2 / nu) * x ** (-1.5)
        + (-(3.0 / 5.0) * phi3 / nu) * x ** (-1.0)
        + (dphi4_dnu - (4.0 / 5.0) * phi4 / nu) * x ** (-0.5)
    )
    return np.column_stack([dpsi_dtc, dpsi_dphic, dpsi_dlnMc, dpsi_dnu])


def tal_raw_phase_shift(
    f: np.ndarray,
    M_tot_Msun: float,
    nu: float,
    coeffs: Dict[str, float],
    gamma_G: float,
    Delta_f0: float,
    delta_R4_extra: float = 0.0,
) -> np.ndarray:
    x = (PI * M_tot_Msun * T_SUN_SEC * f) ** (2.0 / 3.0)
    pref = 3.0 / (128.0 * nu)
    f0 = 1.0 + Delta_f0

    phi0_gr = 1.0
    phi2_gr = 3715.0 / 756.0 + 55.0 * nu / 9.0
    phi3_gr = -16.0 * PI
    phi4_gr = 15293365.0 / 508032.0 + 27145.0 * nu / 504.0 + 3085.0 * nu ** 2 / 72.0

    c_m2 = (coeffs["Delta_phi_m2"] / f0) * (gamma_G ** (-7.0 / 3.0))
    c_0 = ((phi0_gr + coeffs["Delta_phi_0"]) / f0) * (gamma_G ** (-5.0 / 3.0)) - phi0_gr
    c_1 = (coeffs["Delta_phi_1"] / f0) * (gamma_G ** (-4.0 / 3.0))
    c_2 = ((phi2_gr + coeffs["Delta_phi_2"]) / f0) * (gamma_G ** (-1.0)) - phi2_gr
    c_3 = ((phi3_gr + coeffs["Delta_phi_3"]) / f0) * (gamma_G ** (-2.0 / 3.0)) - phi3_gr
    c_4 = ((phi4_gr + coeffs["Delta_phi_4"] + delta_R4_extra) / f0) * (gamma_G ** (-1.0 / 3.0)) - phi4_gr

    return pref * (
        c_m2 * x ** (-3.5)
        + c_0 * x ** (-2.5)
        + c_1 * x ** (-2.0)
        + c_2 * x ** (-1.5)
        + c_3 * x ** (-1.0)
        + c_4 * x ** (-0.5)
    )


def fisher_project_phase(
    det_name: str,
    M_tot_Msun: float,
    nu: float,
    D_L_Mpc: float,
    delta_psi_fn: Any,
    n_quad: int = N_QUAD_MAIN,
    orientation: str = "avg",
) -> Dict[str, Any]:
    det = DETECTORS_3G[det_name]
    f_min = det["f_min"]
    f_isco = 1.0 / ((6.0 ** 1.5) * PI * M_tot_Msun * T_SUN_SEC)

    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    ln_a = math.log(f_min)
    ln_b = math.log(f_isco)
    ln_f = 0.5 * (ln_b - ln_a) * nodes + 0.5 * (ln_b + ln_a)
    df_w = 0.5 * (ln_b - ln_a) * weights * np.exp(ln_f)
    f = np.exp(ln_f)

    S_n = det["psd_fn"](f)
    if np.any(S_n <= 0.0) or np.any(~np.isfinite(S_n)):
        raise ValueError(f"Non-positive or non-finite PSD for {det_name}")

    M_c_Msun = M_tot_Msun * (nu ** 0.6)
    amp = spa_amplitude_avg(M_c_Msun, D_L_Mpc) if orientation == "avg" else spa_amplitude_opt(M_c_Msun, D_L_Mpc)
    w = 4.0 * (amp ** 2) * (f ** (-7.0 / 3.0)) * df_w / S_n
    sqrt_w = np.sqrt(w)
    rho = float(math.sqrt(float(np.sum(w))))

    B = gr_2pn_phase_basis(f, M_tot_Msun, nu)
    WB = sqrt_w[:, None] * B
    col_norms = np.linalg.norm(WB, axis=0)
    WB_scaled = WB / col_norms[None, :]
    Q, R = np.linalg.qr(WB_scaled, mode="reduced")

    dpsi = delta_psi_fn(f)
    y = sqrt_w * dpsi
    y_proj = Q @ (Q.T @ y)
    y_perp = y - y_proj

    rho_raw = float(np.linalg.norm(y))
    rho_perp = float(np.linalg.norm(y_perp))
    dpsi_perp = y_perp / sqrt_w
    mismatch_lin = 0.5 * (rho_perp / rho) ** 2 if rho > 0.0 else 0.0
    mismatch_exact = 1.0 - float(np.sum(w * np.cos(dpsi_perp))) / (rho ** 2) if rho > 0.0 else 0.0
    if -1.0e-15 < mismatch_exact < 0.0:
        mismatch_exact = 0.0

    return {
        "f_min_Hz": f_min,
        "f_isco_Hz": float(f_isco),
        "rho": rho,
        "rho_raw": rho_raw,
        "rho_perp": rho_perp,
        "mismatch_lin": mismatch_lin,
        "mismatch_exact": mismatch_exact,
        "cond_R_scaled": float(np.linalg.cond(R)),
        "Q": Q,
        "sqrt_w": sqrt_w,
        "f": f,
    }



# Solar-mass time constant used by the standalone B01 diagnostic (G M_sun / c^3);
# used only to reproduce the diagnostic's stored leading-dipole ratios exactly.
B01_DIAG_G_MSUN_C3 = 4.92549094831e-6
RAW_STAR_SENS_FIELDS = ["alpha_A", "sigma_A", "sigma2_on_shell", "beta_A", "kappa_A"]
BENCHMARK_STAR_MASSES = [1.20, 1.40, 1.46, 1.80, 2.01]


def _finite_number(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def validate_raw_surviving_benchmark_stars(stars: List[Dict[str, Any]]) -> Dict[Tuple[str, float], Dict[str, Any]]:
    """Check the raw 20-star surviving-benchmark array: 20 unique (EOS, mass) stars at
    (1e-5, 4e-6) and finite values of all five sensitivities on every star."""
    if not isinstance(stars, list) or len(stars) != 20:
        raise RuntimeError(f"Raw surviving benchmark star array must contain 20 stars, got {len(stars) if isinstance(stars, list) else type(stars).__name__}")
    out: Dict[Tuple[str, float], Dict[str, Any]] = {}
    for s in stars:
        key = (s["eos"], round(float(s["target_M_Msun"]), 2))
        if key in out:
            raise RuntimeError(f"Duplicate raw surviving benchmark star {key}")
        if not (abs(float(s["c1"]) - SURV_C1) <= 1.0e-15 and abs(float(s["c14"]) - SURV_C14) <= 1.0e-15):
            raise RuntimeError(f"Raw surviving benchmark star {key} has couplings ({s['c1']}, {s['c14']}), expected (1e-5, 4e-6)")
        for f in RAW_STAR_SENS_FIELDS + ["M_Msun", "C"]:
            if not _finite_number(s.get(f)):
                raise RuntimeError(f"Raw surviving benchmark star {key}: {f}={s.get(f)!r} is not finite")
        out[key] = s
    expected = {(e, mm) for e in EOS_ORDER for mm in BENCHMARK_STAR_MASSES}
    if set(out) != expected:
        raise RuntimeError("Raw surviving benchmark star array does not contain exactly the expected 4 EOS x 5 mass set")
    return out


def leading_dipole_ratio_from_raw_star(
    star: Dict[str, Any], m_ns: float, m_wd: float, pb_days: float, alphaY: float
) -> Dict[str, float]:
    """Leading scalar + EA dipole ratio |Pdot_D / Pdot_GR| computed directly from one raw
    BVP star (alpha_A, sigma_A and its couplings), with the WD treated as a weakly
    self-gravitating body (q_WD = -a_Y, sigma_WD = 0). Same formula as the B01 diagnostic."""
    c1 = float(star["c1"])
    c14 = float(star["c14"])
    omega = 2.0 * PI / (pb_days * SEC_PER_DAY)
    x_orb = (B01_DIAG_G_MSUN_C3 * (m_ns + m_wd) * omega) ** (2.0 / 3.0)
    q_wd = -math.sqrt(alphaY / (4.0 * PI))
    dd = dipole_d2_direct(
        c1, c14, c2_on_alpha2_slice(c14), alphaY, float(star["alpha_A"]), q_wd, float(star["sigma_A"]), 0.0
    )
    return {"ratio": dd["d2_tot"] / x_orb, "d2_S": dd["d2_S"], "d2_EA": dd["d2_EA"], "d2_tot": dd["d2_tot"]}


def raw_control_pulsar_eval(
    star_146: Dict[str, Any], star_201: Dict[str, Any], alphaY: float
) -> Dict[str, float]:
    """J1738 (1.46 M_sun) and J0348 (2.01 M_sun) dipole ratios and joint chi^2 from raw stars."""
    r1738 = leading_dipole_ratio_from_raw_star(star_146, J1738_M_NS_MSUN, J1738_M_WD_MSUN, J1738_PB_DAYS, alphaY)["ratio"]
    r0348 = leading_dipole_ratio_from_raw_star(star_201, J0348_M_NS_MSUN, J0348_M_WD_MSUN, J0348_PB_DAYS, alphaY)["ratio"]
    pdot_dip_1738 = -abs(J1738_PDOT_GR_PUB) * r1738
    pdot_dip_0348 = -abs(J0348_PDOT_GR_PUB) * r0348
    chi2_1738 = ((pdot_dip_1738 - J1738_PDOT_XS_MEAN) / J1738_PDOT_XS_SIGMA_MINUS) ** 2
    chi2_0348 = ((pdot_dip_0348 - J0348_PDOT_XS_MEAN) / J0348_PDOT_XS_SIGMA) ** 2
    return {
        "ratio_1738": r1738,
        "ratio_0348": r0348,
        "pdot_dip_1738": pdot_dip_1738,
        "pdot_dip_0348": pdot_dip_0348,
        "chi2_1738": chi2_1738,
        "chi2_0348": chi2_0348,
        "chi2_joint": chi2_1738 + chi2_0348,
    }


def scale_star_for_couplings(st: Dict[str, Any], c14_ref: float, c14_new: float, a_ref: float, a_new: float) -> Dict[str, float]:
    """Scale small-coupling structural sensitivities from reference (c14_ref, a_ref) to (c14_new, a_new):
      alpha_A ~ a, sigma_A ~ c14, sigma2 ~ c14^2 (or c14), beta_A ~ c14, kappa_A ~ a^2 + c14.
    For exactness on c14_new = 0.5 * c14_ref at fixed alpha_Y (a_new = a_ref):
      alpha_A scales by (a_new/a_ref), sigma_A & beta_A by (c14_new/c14_ref),
      sigma2 by (c14_new/c14_ref)^2 (note sigma2 enters only at O(c14^2) in 2PN).
    """
    r_a = a_new / a_ref if a_ref > 0.0 else 1.0
    r_c14 = c14_new / c14_ref if c14_ref > 0.0 else 1.0
    # Note: in SGR v3 v2, kappa_A = O(a^2) + O(c14); at a_new = a_ref and c14_new = 0.5 c14_ref,
    # kappa_A is predominantly scalar (O(1e-3) >> O(1e-6)), so keeping kappa_A at fixed alpha_Y
    # is accurate to O(1e-3) and only affects the tiny 2PN scalar sector.
    return {
        "m0_Msun": float(st["M_Msun"]),
        "alpha": float(st["alpha_A"]) * r_a,
        "sigma": float(st["sigma_A"]) * r_c14,
        "sigma2": float(st["sigma2_on_shell"]) * (r_c14 ** 2),
        "beta": float(st["beta_A"]) * r_c14,
        "kappa": float(st["kappa_A"]) * (r_a ** 2),
    }


# =============================================================================
# 4. Main Pipeline & Automated Verification Gates
# =============================================================================

def run_pipeline(out_json: Path = OUT_JSON, bvp_source_json: Path | None = None) -> Dict[str, Any]:
    t0 = time.perf_counter()

    # Load read-only verified reference JSONs
    ns_grid = json.loads((INPUTS_DIR / "tal_realistic_eos_ns_grid_results.json").read_text(encoding="utf-8"))
    fisher_ref = json.loads((INPUTS_DIR / "tal_fisher_detectability_results.json").read_text(encoding="utf-8"))
    bvp_diag = json.loads((INPUTS_DIR / "tal_b01_direct_bvp_diagnostic_results.json").read_text(encoding="utf-8"))
    if bvp_diag.get("all_passed") is not True:
        raise RuntimeError("Upstream direct-BVP diagnostic JSON all_passed is not True.")
    spl_146_map = build_smooth_bvp_interpolators(bvp_diag, 1.46)
    spl_201_map = build_smooth_bvp_interpolators(bvp_diag, 2.01)
    # The SAME raw 20-star array feeds the SPA/Fisher benchmark evaluation and the
    # Gate 8 pulsar audit (which recomputes J1738 & J0348 directly from these stars).
    raw_surv_stars = bvp_diag["surviving_benchmark_20_stars_direct_bvp"]
    surv_star_map = validate_raw_surviving_benchmark_stars(raw_surv_stars)
    raw_ctrl_stars = bvp_diag["excluded_control_16_stars_direct_bvp"]
    b01_ctrl = bvp_diag["b01_controls"]
    heldout_max_err = float(bvp_diag["heldout_validation"]["smooth_domain_c14_ge_2e-6"]["sigma_A_rel_err_max"])

    cp_ref = ns_grid["couplings"]
    c1_ref = float(cp_ref["c1"])
    c14_ref = float(cp_ref["c14"])
    c2_ref = float(cp_ref["c2"])
    aY_ref = float(cp_ref["alphaY"])
    a_ref = float(cp_ref["a"])

    ref_star_map: Dict[Tuple[str, float], Dict[str, Any]] = {}
    for st in ns_grid["gate_C_realistic_ns_grid_24_stars"]:
        ref_star_map[(st["eos"], round(float(st["target_M_Msun"]), 2))] = st

    if bvp_source_json is not None:
        prev = json.loads(bvp_source_json.read_text(encoding="utf-8"))
        eos_mmax_summary = prev["eos_mmax_summary"]
        gate_1_passed = all(info["supports_2p01_Msun"] for info in eos_mmax_summary.values())
        hm_results = prev["high_mass_stars_bvp"]
        gd_results = prev["grid_doubling_2p01_raw_stars"]
        reg_results = prev["regression_1p46_1p20_raw_stars"]
    else:
        # Build symbolic SGR v3 v2 evaluators once before fork()
        _, sg_ev = bvp.run_gate1_symbolic()
        _, sgr_ev = bvp.build_symbolic_sgr(sg_ev)
        _SHARED_EVALUATORS.clear()
        _SHARED_EVALUATORS.update(sg_ev)
        _SHARED_EVALUATORS.update(sgr_ev)

        # Gate 1: Exact GR TOV M_max & 2.01 M_sun existence
        eos_mmax_summary, brackets = compute_exact_gr_tov_mmax_and_brackets()
        gate_1_passed = all(info["supports_2p01_Msun"] for info in eos_mmax_summary.values())

        # Stage A: 8 high-mass stars (1.90, 2.01 M_sun) + 8 regression stars (1.46, 1.20 M_sun) at N=800
        hm_tasks = [
            (eos, tm, brackets[eos][tm][0], brackets[eos][tm][1], 800)
            for eos in EOS_ORDER
            for tm in (1.90, 2.01)
        ]
        reg_tasks = [
            (eos, tm, float(ref_star_map[(eos, tm)]["hc"]), float(ref_star_map[(eos, tm)]["hc"]), 800)
            for eos in EOS_ORDER
            for tm in (1.46, 1.20)
        ]
        n_workers = min(8, os.cpu_count() or 4)
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
            stage_a = list(ex.map(_solve_star_worker, hm_tasks + reg_tasks))
        hm_results = stage_a[: len(hm_tasks)]
        reg_results = stage_a[len(hm_tasks) :]

        # Stage B: 4 grid-doubling stars (2.01 M_sun at N=1600), reusing exact hc from N=800
        hc_201_map = {r["eos"]: r["hc"] for r in hm_results if abs(r["target_M_Msun"] - 2.01) < 1.0e-3}
        gd_tasks = [(eos, 2.01, hc_201_map[eos], hc_201_map[eos], 1600) for eos in EOS_ORDER]
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(4, n_workers)) as ex:
            gd_results = list(ex.map(_solve_star_worker, gd_tasks))

    # Gate 2: High-mass BVP convergence
    gate_2_passed = (len(hm_results) == 8) and all(r["passed"] for r in hm_results)

    hm_by_key = {(r["eos"], round(r["target_M_Msun"], 2)): r for r in hm_results}

    # Gate 3: Grid-doubling convergence (N=800 -> 1600) on M = 2.01 M_sun
    grid_doubling_2p01: List[Dict[str, Any]] = []
    for gd in gd_results:
        base = hm_by_key[(gd["eos"], 2.01)]
        rel_C = abs(gd["C"] - base["C"]) / abs(gd["C"])
        rel_sig = abs(gd["sigma_A"] - base["sigma_A"]) / abs(gd["sigma_A"])
        rel_beta = abs(gd["beta_A"] - base["beta_A"]) / abs(gd["beta_A"])
        rel_kappa = abs(gd["kappa_A"] - base["kappa_A"]) / abs(gd["kappa_A"])
        rel_sig2 = abs(gd["sigma2_on_shell"] - base["sigma2_on_shell"]) / abs(gd["sigma2_on_shell"])
        ok = bool(rel_C < 1.0e-10 and rel_sig < 1.0e-5 and rel_beta < 5.0e-4 and rel_kappa < 5.0e-4 and rel_sig2 < 1.0e-3)
        grid_doubling_2p01.append({
            "eos": gd["eos"],
            "M_Msun": 2.01,
            "n_quad_base": 800,
            "n_quad_refined": 1600,
            "C_rel_diff": float(rel_C),
            "sigma_A_rel_diff": float(rel_sig),
            "beta_A_rel_diff": float(rel_beta),
            "kappa_A_rel_diff": float(rel_kappa),
            "sigma2_on_shell_rel_diff": float(rel_sig2),
            "passed": ok,
        })
    gate_3_passed = (len(grid_doubling_2p01) == 4) and all(g["passed"] for g in grid_doubling_2p01)

    # Gate 4: Bit-for-bit / machine-precision regression on 1.46 & 1.20 M_sun
    regression_checks: List[Dict[str, Any]] = []
    for rr in reg_results:
        ref = ref_star_map[(rr["eos"], round(rr["target_M_Msun"], 2))]
        diffs = {
            "C": abs(rr["C"] - float(ref["C"])) / abs(float(ref["C"])),
            "alpha_A": abs(rr["alpha_A"] - float(ref["alpha_A"])) / abs(float(ref["alpha_A"])),
            "sigma_A": abs(rr["sigma_A"] - float(ref["sigma_A"])) / abs(float(ref["sigma_A"])),
            "beta_A": abs(rr["beta_A"] - float(ref["beta_A"])) / abs(float(ref["beta_A"])),
            "kappa_A": abs(rr["kappa_A"] - float(ref["kappa_A"])) / abs(float(ref["kappa_A"])),
            "sigma2_on_shell": abs(rr["sigma2_on_shell"] - float(ref["sigma2_on_shell"])) / abs(float(ref["sigma2_on_shell"])),
        }
        max_d = max(diffs.values())
        regression_checks.append({
            "eos": rr["eos"],
            "M_Msun": rr["target_M_Msun"],
            "rel_diffs": diffs,
            "max_rel_diff": float(max_d),
            "passed": bool(max_d < 1.0e-12),
        })
    gate_4_passed = (len(regression_checks) == 8) and all(c["passed"] for c in regression_checks)

    # Gate 5: Exact GR-null & decoupling + PPN/stability
    d2_gr = dipole_d2_components(0.0, 0.0, 0.0, 0.0, 0.25, 0.90, -0.75, -1.0, 0.90, 0.0)
    d2_S_only = dipole_d2_components(0.0, 0.0, 0.0, SURV_ALPHA_Y, 0.25, 0.90, -0.75, -1.0, 0.90, 0.0)
    surv_c2 = c2_on_alpha2_slice(SURV_C14)
    d2_EA_only = dipole_d2_components(SURV_C1, SURV_C14, surv_c2, 0.0, 0.25, 0.90, -0.75, -1.0, 0.90, 0.0)
    surv_obs = ea_c13_zero_observables(SURV_C1, SURV_C14, surv_c2)
    gate_5_passed = bool(
        d2_gr["d2_tot"] == 0.0
        and d2_S_only["d2_EA"] == 0.0 and d2_S_only["d2_S"] > 0.0
        and d2_EA_only["d2_S"] == 0.0 and d2_EA_only["d2_EA"] > 0.0
        and surv_obs["stable"]
        and surv_obs["cT2"] == 1.0
        and abs(surv_obs["alpha1"]) < OBS_SHAO12_ALPHA1_ABS_MAX
        and abs(surv_obs["alpha2"]) < OBS_SHAO13_ALPHA2_MAX
        and abs(surv_obs["bbn_frac_dev"]) < OBS_BBN_GN_GCOSMO_MAX
    )

    # Gate 6: PSR J1738+0333 & PSR J0348+0432 GR Pdot_b reproduction
    m_tot_1738 = J1738_M_NS_MSUN + J1738_M_WD_MSUN
    nu_1738 = (J1738_M_NS_MSUN * J1738_M_WD_MSUN) / (m_tot_1738 ** 2)
    x_1738 = (T_SUN_SEC * m_tot_1738 * (2.0 * PI / (J1738_PB_DAYS * SEC_PER_DAY))) ** (2.0 / 3.0)
    pdot_gr_1738_calc = -(192.0 * PI / 5.0) * nu_1738 * (x_1738 ** 2.5)
    err_gr_1738 = abs(pdot_gr_1738_calc - J1738_PDOT_GR_PUB) / abs(J1738_PDOT_GR_PUB)

    m_tot_0348 = J0348_M_NS_MSUN + J0348_M_WD_MSUN
    nu_0348 = (J0348_M_NS_MSUN * J0348_M_WD_MSUN) / (m_tot_0348 ** 2)
    x_0348 = (T_SUN_SEC * m_tot_0348 * (2.0 * PI / (J0348_PB_DAYS * SEC_PER_DAY))) ** (2.0 / 3.0)
    pdot_gr_0348_calc = -(192.0 * PI / 5.0) * nu_0348 * (x_0348 ** 2.5)
    err_gr_0348 = abs(pdot_gr_0348_calc - J0348_PDOT_GR_PUB) / abs(J0348_PDOT_GR_PUB)

    gate_6_passed = bool(err_gr_1738 < 0.015 and err_gr_0348 < 0.015)

    j1738_lim = single_pulsar_dipole_bounds(J1738_PDOT_XS_MEAN, J1738_PDOT_XS_SIGMA_MINUS, abs(J1738_PDOT_GR_PUB))
    j0348_lim = single_pulsar_dipole_bounds(J0348_PDOT_XS_MEAN, J0348_PDOT_XS_SIGMA, abs(J0348_PDOT_GR_PUB))

    # =========================================================================
    # Joint Multi-Pulsar Likelihood & Direct-BVP 95% CL Bounds (Smooth Domain)
    # =========================================================================
    c1_contour_grid = np.geomspace(2.04e-6, 8.0e-5, 90)
    eos_pulsar_bounds: Dict[str, Any] = {}
    surv_all_eos_pass = True
    joint_audit_all_eos_ok = True

    for eos in EOS_ORDER:
        st146 = ref_star_map[(eos, 1.46)]
        st201 = hm_by_key[(eos, 2.01)]
        st146_surv = surv_star_map[(eos, 1.46)]
        st201_surv = surv_star_map[(eos, 2.01)]
        spl_sig_146, spl_alp_146 = spl_146_map[eos]
        spl_sig_201, spl_alp_201 = spl_201_map[eos]

        def eval_pulsars(c1: float, c14: float, aY: float) -> Dict[str, float]:
            q_wd = -math.sqrt(aY / (4.0 * PI)) if aY > 0.0 else 0.0
            a_scale = math.sqrt(aY / aY_ref) if aY > 0.0 else 0.0
            if c14 == 0.0:
                q146 = float(st146["alpha_A"]) * a_scale
                q201 = float(st201["alpha_A"]) * a_scale
                sig146, sig201, c2 = 0.0, 0.0, 0.0
            else:
                sig146, alp146 = eval_smooth_sigma_alpha(spl_sig_146, spl_alp_146, c1, c14)
                sig201, alp201 = eval_smooth_sigma_alpha(spl_sig_201, spl_alp_201, c1, c14)
                q146 = alp146 * a_scale
                q201 = alp201 * a_scale
                c2 = c2_on_alpha2_slice(c14)
            d1738 = dipole_d2_direct(c1, c14, c2, aY, q146, q_wd, sig146, 0.0)
            d0348 = dipole_d2_direct(c1, c14, c2, aY, q201, q_wd, sig201, 0.0)
            r1738 = d1738["d2_tot"] / x_1738
            r0348 = d0348["d2_tot"] / x_0348
            pdot_dip_1738 = -abs(J1738_PDOT_GR_PUB) * r1738
            pdot_dip_0348 = -abs(J0348_PDOT_GR_PUB) * r0348
            chi2_1738 = ((pdot_dip_1738 - J1738_PDOT_XS_MEAN) / J1738_PDOT_XS_SIGMA_MINUS) ** 2
            chi2_0348 = ((pdot_dip_0348 - J0348_PDOT_XS_MEAN) / J0348_PDOT_XS_SIGMA) ** 2
            return {
                "ratio_1738": r1738,
                "ratio_0348": r0348,
                "pdot_dip_1738": pdot_dip_1738,
                "pdot_dip_0348": pdot_dip_0348,
                "chi2_1738": chi2_1738,
                "chi2_0348": chi2_0348,
                "chi2_joint": chi2_1738 + chi2_0348,
                "scalar_frac_1738": (d1738["d2_S"] / d1738["d2_tot"]) if d1738["d2_tot"] > 0.0 else 0.0,
                "scalar_frac_0348": (d0348["d2_S"] / d0348["d2_tot"]) if d0348["d2_tot"] > 0.0 else 0.0,
            }

        def raw_ctrl_star(c1: float, c14: float, mass: float) -> Dict[str, Any]:
            arr = raw_surv_stars if abs(c1 - SURV_C1) <= 1.0e-15 else raw_ctrl_stars
            hits = [
                s for s in arr
                if s["eos"] == eos and abs(float(s["target_M_Msun"]) - mass) < 1.0e-6
                and abs(float(s["c1"]) - c1) <= 1.0e-15 and abs(float(s["c14"]) - c14) <= 1.0e-15
            ]
            if len(hits) != 1:
                raise RuntimeError(f"Expected exactly one raw BVP star for {eos} M={mass} at ({c1}, {c14}), found {len(hits)}")
            for f in ("alpha_A", "sigma_A"):
                if not _finite_number(hits[0].get(f)):
                    raise RuntimeError(f"Raw BVP star {eos} M={mass} at ({c1}, {c14}): {f} is not finite")
            return hits[0]

        def eval_pulsars_from_raw_stars(c1: float, c14: float) -> Dict[str, float]:
            """J1738 & J0348 evaluated directly from the raw BVP stars (never from stored ratios)."""
            return raw_control_pulsar_eval(raw_ctrl_star(c1, c14, 1.46), raw_ctrl_star(c1, c14, 2.01), SURV_ALPHA_Y)

        def stored_ctrl_ratios(ctrl_key: str) -> Dict[str, float]:
            row = b01_ctrl[ctrl_key]["by_eos"][eos]
            return {
                "ratio_1738": float(row["j1738"]["pdot_D_over_pdot_GR"]),
                "ratio_0348": float(row["j0348"]["pdot_D_over_pdot_GR"]),
            }

        def eval_pulsars_from_ctrl(ctrl_key: str) -> Dict[str, float]:
            # Kept only for stored-vs-raw consistency checks; production gates use raw stars.
            row = b01_ctrl[ctrl_key]["by_eos"][eos]
            r1738 = float(row["j1738"]["pdot_D_over_pdot_GR"])
            r0348 = float(row["j0348"]["pdot_D_over_pdot_GR"])
            pdot_dip_1738 = -abs(J1738_PDOT_GR_PUB) * r1738
            pdot_dip_0348 = -abs(J0348_PDOT_GR_PUB) * r0348
            chi2_1738 = ((pdot_dip_1738 - J1738_PDOT_XS_MEAN) / J1738_PDOT_XS_SIGMA_MINUS) ** 2
            chi2_0348 = ((pdot_dip_0348 - J0348_PDOT_XS_MEAN) / J0348_PDOT_XS_SIGMA) ** 2
            return {
                "ratio_1738": r1738,
                "ratio_0348": r0348,
                "pdot_dip_1738": pdot_dip_1738,
                "pdot_dip_0348": pdot_dip_0348,
                "chi2_1738": chi2_1738,
                "chi2_0348": chi2_0348,
                "chi2_joint": chi2_1738 + chi2_0348,
            }

        gr_eval = eval_pulsars(0.0, 0.0, 0.0)
        chi2_1738_gr = gr_eval["chi2_1738"]
        chi2_0348_gr = gr_eval["chi2_0348"]
        chi2_joint_gr = gr_eval["chi2_joint"]

        # 1) Fixed c_14 = 4e-6 direct-BVP slice: lower bounds on c_1 (faster vector speed cV^2 = c1/c14)
        c1_lo_4e6 = SMOOTH_RATIO_MIN * SURV_C14
        c1_hi_4e6 = SMOOTH_RATIO_MAX * SURV_C14
        opt_4e6 = minimize_scalar(
            lambda c1: eval_pulsars(c1, SURV_C14, SURV_ALPHA_Y)["chi2_joint"],
            bounds=(c1_lo_4e6, c1_hi_4e6),
            method="bounded",
            options={"xatol": 1.0e-13},
        )
        # True minimum inside the fixed c_14 = 4e-6, fixed alpha_Y smooth slice.
        # The GR point (c_1 = c_14 = alpha_Y = 0) is NOT an element of this slice and is
        # never injected into the slice minimum.
        slice_candidates = [
            (float(opt_4e6.x), float(opt_4e6.fun)),
            (c1_lo_4e6, float(eval_pulsars(c1_lo_4e6, SURV_C14, SURV_ALPHA_Y)["chi2_joint"])),
            (c1_hi_4e6, float(eval_pulsars(c1_hi_4e6, SURV_C14, SURV_ALPHA_Y)["chi2_joint"])),
        ]
        c1_best_fit_slice_4e6, chi2_min_slice_4e6 = min(slice_candidates, key=lambda t: t[1])
        c1_best_4e6 = c1_best_fit_slice_4e6
        chi2_min_4e6 = chi2_min_slice_4e6

        c1_min_j1738_2sig = float(brentq(
            lambda c1: eval_pulsars(c1, SURV_C14, SURV_ALPHA_Y)["ratio_1738"] - j1738_lim["ratio_max_2sigma"],
            c1_lo_4e6, c1_hi_4e6, xtol=1.0e-16, rtol=1.0e-13,
        ))
        c1_min_j1738_trunc = float(brentq(
            lambda c1: eval_pulsars(c1, SURV_C14, SURV_ALPHA_Y)["ratio_1738"] - j1738_lim["ratio_max_trunc_gauss_95"],
            c1_lo_4e6, c1_hi_4e6, xtol=1.0e-16, rtol=1.0e-13,
        ))
        c1_min_j1738_dchi2 = float(brentq(
            lambda c1: (eval_pulsars(c1, SURV_C14, SURV_ALPHA_Y)["chi2_1738"] - chi2_1738_gr) - DELTA_CHI2_95_1D,
            c1_lo_4e6, c1_hi_4e6, xtol=1.0e-16, rtol=1.0e-13,
        ))
        c1_min_joint_dchi2 = float(brentq(
            lambda c1: (eval_pulsars(c1, SURV_C14, SURV_ALPHA_Y)["chi2_joint"] - chi2_min_4e6) - DELTA_CHI2_95_1D,
            c1_lo_4e6, c1_hi_4e6, xtol=1.0e-16, rtol=1.0e-13,
        ))
        c1_min_joint_dchi2_gr = float(brentq(
            lambda c1: (eval_pulsars(c1, SURV_C14, SURV_ALPHA_Y)["chi2_joint"] - chi2_joint_gr) - DELTA_CHI2_95_1D,
            c1_lo_4e6, c1_hi_4e6, xtol=1.0e-16, rtol=1.0e-13,
        ))

        # 2) Pure scalar alpha_Y (c_1 = c_14 = 0)
        def solve_aY_bound(target_fn: Any) -> float:
            hi = 1.0e-2
            while target_fn(hi) < 0.0 and hi < 0.5:
                hi *= 2.0
            return float(brentq(target_fn, 1.0e-12, hi, xtol=1.0e-14, rtol=1.0e-13))

        opt_aY = minimize_scalar(
            lambda aY: eval_pulsars(0.0, 0.0, aY)["chi2_joint"],
            bounds=(0.0, 1.0e-2),
            method="bounded",
            options={"xatol": 1.0e-12},
        )
        chi2_aY_min = min(float(opt_aY.fun), chi2_joint_gr)
        aY_j1738_2sig = solve_aY_bound(lambda aY: eval_pulsars(0.0, 0.0, aY)["ratio_1738"] - j1738_lim["ratio_max_2sigma"])
        aY_j0348_2sig = solve_aY_bound(lambda aY: eval_pulsars(0.0, 0.0, aY)["ratio_0348"] - j0348_lim["ratio_max_2sigma"])
        aY_j1738_dchi2 = solve_aY_bound(lambda aY: (eval_pulsars(0.0, 0.0, aY)["chi2_1738"] - chi2_1738_gr) - DELTA_CHI2_95_1D)
        aY_joint_dchi2 = solve_aY_bound(lambda aY: (eval_pulsars(0.0, 0.0, aY)["chi2_joint"] - chi2_aY_min) - DELTA_CHI2_95_1D)

        # 3) True minimum inside the stated smooth 2D domain c14 in [2e-6, 1e-5], c1/c14 in [1.02, 8.0]
        #    (fixed alpha_Y), found by log-coordinate global optimization plus local polishing.
        #    Neither the GR point nor the pure-scalar branch belongs to this domain.
        def _chi2_log(u: Any) -> float:
            c14_v = math.exp(float(u[0]))
            c1_v = c14_v * math.exp(float(u[1]))
            return float(eval_pulsars(c1_v, c14_v, SURV_ALPHA_Y)["chi2_joint"])

        log_bounds = [
            (math.log(SMOOTH_C14_MIN), math.log(SMOOTH_C14_MAX)),
            (math.log(SMOOTH_RATIO_MIN), math.log(SMOOTH_RATIO_MAX)),
        ]
        de = differential_evolution(
            _chi2_log, log_bounds, seed=20261226, tol=1.0e-12, atol=0.0, popsize=24,
            mutation=(0.4, 1.0), recombination=0.8, polish=False,
        )
        starts = [np.asarray(de.x, dtype=float)]
        for lc in (log_bounds[0][0], log_bounds[0][1]):
            for lr in (log_bounds[1][0], log_bounds[1][1]):
                starts.append(np.array([lc, lr]))
        starts.append(np.array([math.log(SURV_C14), math.log(c1_best_fit_slice_4e6 / SURV_C14)]))
        best_u = None
        best_f = float("inf")
        for st_u in starts:
            loc = minimize(_chi2_log, st_u, method="L-BFGS-B", bounds=log_bounds, options={"ftol": 1.0e-15, "gtol": 1.0e-12, "maxiter": 500})
            cand_u = np.clip(np.asarray(loc.x, dtype=float), [b[0] for b in log_bounds], [b[1] for b in log_bounds])
            cand_f = _chi2_log(cand_u)
            if cand_f < best_f:
                best_f, best_u = cand_f, cand_u
        c14_best_fit_2d = math.exp(float(best_u[0]))
        c1_best_fit_2d = c14_best_fit_2d * math.exp(float(best_u[1]))
        chi2_min_smooth_2d = float(eval_pulsars(c1_best_fit_2d, c14_best_fit_2d, SURV_ALPHA_Y)["chi2_joint"])
        if chi2_min_slice_4e6 < chi2_min_smooth_2d:
            # The fixed slice is a subset of the 2D domain.
            chi2_min_smooth_2d = chi2_min_slice_4e6
            c1_best_fit_2d = c1_best_fit_slice_4e6
            c14_best_fit_2d = SURV_C14

        # 2D contours strictly inside the smooth domain, referenced to the true 2D minimum
        c14_j1738_2d: List[Any] = []
        c14_j1738_2d: List[Any] = []
        c14_j0348_2d: List[Any] = []
        c14_joint_2d_599: List[Any] = []
        c14_joint_1d_384: List[Any] = []

        for c1_val in c1_contour_grid:
            c1_f = float(c1_val)
            lo_c14 = max(SMOOTH_C14_MIN, c1_f / SMOOTH_RATIO_MAX)
            hi_c14 = min(SMOOTH_C14_MAX, c1_f / SMOOTH_RATIO_MIN)
            if hi_c14 <= lo_c14 * (1.0 + 1.0e-9):
                c14_j1738_2d.append(None)
                c14_j0348_2d.append(None)
                c14_joint_2d_599.append(None)
                c14_joint_1d_384.append(None)
                continue

            def _solve_c14_smooth(fn: Any) -> Any:
                v0 = fn(lo_c14)
                v1 = fn(hi_c14)
                if v0 <= 0.0 <= v1:
                    return float(brentq(fn, lo_c14, hi_c14, xtol=1.0e-16, rtol=1.0e-13))
                return None

            c14_j1738_2d.append(_solve_c14_smooth(lambda x: eval_pulsars(c1_f, x, SURV_ALPHA_Y)["ratio_1738"] - j1738_lim["ratio_max_2sigma"]))
            c14_j0348_2d.append(_solve_c14_smooth(lambda x: eval_pulsars(c1_f, x, SURV_ALPHA_Y)["ratio_0348"] - j0348_lim["ratio_max_2sigma"]))
            c14_joint_2d_599.append(_solve_c14_smooth(lambda x: (eval_pulsars(c1_f, x, SURV_ALPHA_Y)["chi2_joint"] - chi2_min_smooth_2d) - DELTA_CHI2_95_2D))
            c14_joint_1d_384.append(_solve_c14_smooth(lambda x: (eval_pulsars(c1_f, x, SURV_ALPHA_Y)["chi2_joint"] - chi2_min_smooth_2d) - DELTA_CHI2_95_1D))

        # Evaluate ALL 3 B01 controls directly from uncached BVP stars
        # Evaluate ALL 3 B01 controls directly from the raw BVP star arrays
        old_eval = eval_pulsars_from_raw_stars(5.0e-6, 4.0e-6)
        halved_eval = eval_pulsars_from_raw_stars(HALVED_C1, HALVED_C14)
        surv_eval = eval_pulsars_from_raw_stars(SURV_C1, SURV_C14)
        raw_ctrl_consistency: Dict[str, Any] = {}
        raw_ctrl_consistent = True
        for ctrl_key, ev_raw in (
            ("original_reference_5e-6_4e-6", old_eval),
            ("halved_counterexample_2p5e-6_2e-6", halved_eval),
            ("new_surviving_benchmark_1e-5_4e-6", surv_eval),
        ):
            st_ratio = stored_ctrl_ratios(ctrl_key)
            d17 = abs(ev_raw["ratio_1738"] - st_ratio["ratio_1738"])
            d03 = abs(ev_raw["ratio_0348"] - st_ratio["ratio_0348"])
            ok_c = bool(
                math.isfinite(ev_raw["ratio_1738"]) and math.isfinite(ev_raw["ratio_0348"])
                and d17 == 0.0 and d03 == 0.0
            )
            raw_ctrl_consistency[ctrl_key] = {
                "raw_ratio_1738": ev_raw["ratio_1738"],
                "stored_ratio_1738": st_ratio["ratio_1738"],
                "raw_ratio_0348": ev_raw["ratio_0348"],
                "stored_ratio_0348": st_ratio["ratio_0348"],
                "consistent": ok_c,
            }
            raw_ctrl_consistent = raw_ctrl_consistent and ok_c

        old_excluded = bool(old_eval["ratio_1738"] > j1738_lim["ratio_max_2sigma"] and old_eval["ratio_1738"] > j1738_lim["ratio_max_trunc_gauss_95"])
        halved_excluded = bool(halved_eval["ratio_1738"] > j1738_lim["ratio_max_2sigma"] and halved_eval["ratio_1738"] > j1738_lim["ratio_max_trunc_gauss_95"])
        surv_ok = bool(
            surv_eval["ratio_1738"] < j1738_lim["ratio_max_2sigma"]
            and surv_eval["ratio_1738"] < j1738_lim["ratio_max_trunc_gauss_95"]
            and surv_eval["ratio_0348"] < j0348_lim["ratio_max_2sigma"]
            and surv_eval["ratio_0348"] < j0348_lim["ratio_max_trunc_gauss_95"]
            and (surv_eval["chi2_joint"] - chi2_min_slice_4e6) < DELTA_CHI2_95_1D
            and old_excluded
            and halved_excluded
            and raw_ctrl_consistent
        )
        if not surv_ok:
            surv_all_eos_pass = False

        add_err = abs(surv_eval["chi2_joint"] - (surv_eval["chi2_1738"] + surv_eval["chi2_0348"]))
        inv_var_1738 = (surv_eval["pdot_dip_1738"] / J1738_PDOT_XS_SIGMA_MINUS) ** 2
        inv_var_0348 = (surv_eval["pdot_dip_0348"] / J0348_PDOT_XS_SIGMA) ** 2
        inv_var_joint = inv_var_1738 + inv_var_0348
        fisher_gain_strict = bool(inv_var_joint > max(inv_var_1738, inv_var_0348) and add_err < 1.0e-13 and heldout_max_err < 2.0e-3)
        if not fisher_gain_strict:
            joint_audit_all_eos_ok = False

        eos_pulsar_bounds[eos] = {
            "strong_field_charges_direct_bvp_surviving": {
                "M_1p46_C": float(st146_surv["C"]),
                "M_1p46_alpha_A": float(st146_surv["alpha_A"]),
                "M_1p46_sigma_A": float(st146_surv["sigma_A"]),
                "M_2p01_C": float(st201_surv["C"]),
                "M_2p01_alpha_A": float(st201_surv["alpha_A"]),
                "M_2p01_sigma_A": float(st201_surv["sigma_A"]),
                "sigma_ratio_2p01_over_1p46": float(st201_surv["sigma_A"] / st146_surv["sigma_A"]),
                "causal_at_2p01": bool(st201["causal"]),
                "cs2_c_at_2p01": float(st201["cs2_c"]),
            },
            "fixed_c14_4e-6_direct_bvp_slice": {
                "slice_definition": (
                    "fixed c_14 = 4.0e-6 and fixed alpha_Y, c_1/c_14 in [1.02, 8.0]; "
                    "chi2_min_slice_4e6 is the true minimum inside this slice"
                ),
                "c1_best_fit": c1_best_4e6,
                "c1_best_fit_slice_4e6": c1_best_fit_slice_4e6,
                "chi2_joint_min": chi2_min_slice_4e6,
                "chi2_min_slice_4e6": chi2_min_slice_4e6,
                "chi2_at_c1_best_fit_slice_4e6": float(eval_pulsars(c1_best_fit_slice_4e6, SURV_C14, SURV_ALPHA_Y)["chi2_joint"]),
                "chi2_joint_gr": chi2_joint_gr,
                "chi2_joint_gr_note": (
                    "GR point (c_1 = c_14 = alpha_Y = 0) lies outside the fixed-c_14 / fixed-alpha_Y slice; "
                    "reported separately and never used as the slice minimum"
                ),
                "c1_min_j1738_2sigma": c1_min_j1738_2sig,
                "c1_min_j1738_trunc95": c1_min_j1738_trunc,
                "c1_min_j1738_dchi2_3p84": c1_min_j1738_dchi2,
                "c1_min_joint_dchi2_3p84_from_min": c1_min_joint_dchi2,
                "c1_min_joint_dchi2_3p84_from_gr": c1_min_joint_dchi2_gr,
                "c1_min_vs_gr_ref_dchi2_384": c1_min_joint_dchi2_gr,
                "from_min_reference": "chi2_min_slice_4e6 (true minimum of the fixed c_14 = 4e-6 slice)",
                "from_gr_reference": "chi2_joint_gr (GR reference outside the slice; separate GR-referenced threshold)",
                "zero_mean_fisher_precision_gain_pct": 100.0 * (math.sqrt(inv_var_joint / inv_var_1738) - 1.0),
            },
            "pure_scalar_alphaY": {
                "scope_label": (
                    "frozen-response / weak-coupling approximation: alpha scales as sqrt(alpha_Y) from the "
                    "fixed-alpha_Y reference stars; not a standalone pure-scalar BVP branch solve"
                ),
                "alphaY_max_j1738_2sigma": aY_j1738_2sig,
                "alphaY_max_j0348_2sigma": aY_j0348_2sig,
                "alphaY_max_j1738_dchi2_3p84": aY_j1738_dchi2,
                "alphaY_max_joint_dchi2_3p84": aY_joint_dchi2,
                "cassini_alphaY_max": 2.0 * PI * OBS_CASSINI_GAMMA_MINUS_1,
            },
            "surviving_benchmark_audit": {
                "c1": SURV_C1,
                "c14": SURV_C14,
                "alphaY": SURV_ALPHA_Y,
                "ratio_1738": surv_eval["ratio_1738"],
                "ratio_0348": surv_eval["ratio_0348"],
                "delta_chi2_joint_from_min": surv_eval["chi2_joint"] - chi2_min_4e6,
                "passes_all_95cl": surv_ok,
                "evaluated_from": "raw surviving_benchmark_20_stars_direct_bvp (1.46 and 2.01 M_sun stars)",
                "raw_vs_stored_diagnostic_consistency": raw_ctrl_consistency,
            },
            "halved_counterexample_2p5e6_audit": {
                "c1": HALVED_C1,
                "c14": HALVED_C14,
                "ratio_1738": halved_eval["ratio_1738"],
                "ratio_0348": halved_eval["ratio_0348"],
                "excluded_j1738_2sigma": bool(halved_eval["ratio_1738"] > j1738_lim["ratio_max_2sigma"]),
                "excluded_j1738_trunc95": bool(halved_eval["ratio_1738"] > j1738_lim["ratio_max_trunc_gauss_95"]),
            },
            "old_benchmark_5e6_audit": {
                "c1": c1_ref,
                "c14": c14_ref,
                "ratio_1738": old_eval["ratio_1738"],
                "ratio_0348": old_eval["ratio_0348"],
                "delta_chi2_joint_from_min": old_eval["chi2_joint"] - chi2_min_4e6,
                "excluded_j1738_2sigma": bool(old_eval["ratio_1738"] > j1738_lim["ratio_max_2sigma"]),
                "excluded_j1738_trunc95": bool(old_eval["ratio_1738"] > j1738_lim["ratio_max_trunc_gauss_95"]),
                "excluded_j0348_2sigma": bool(old_eval["ratio_0348"] > j0348_lim["ratio_max_2sigma"]),
            },
            "smooth_2d_domain_minimum": {
                "domain": "c_14 in [2.0e-6, 1.0e-5], c_1/c_14 in [1.02, 8.0], fixed alpha_Y",
                "chi2_min_smooth_2d": chi2_min_smooth_2d,
                "c1_best_fit_2d": c1_best_fit_2d,
                "c14_best_fit_2d": c14_best_fit_2d,
                "ratio_best_fit_2d": c1_best_fit_2d / c14_best_fit_2d,
                "chi2_at_best_fit_2d": float(eval_pulsars(c1_best_fit_2d, c14_best_fit_2d, SURV_ALPHA_Y)["chi2_joint"]),
                "search": "differential evolution in (ln c_14, ln c_1/c_14) + L-BFGS-B polishing from corners and slice optimum",
            },
            "contours_c1_c14": {
                "joint_contour_reference": "chi2_min_smooth_2d (true minimum inside the stated smooth 2D domain)",
                "chi2_reference_smooth_2d": chi2_min_smooth_2d,
                "smooth_domain_c14_min": SMOOTH_C14_MIN,
                "smooth_domain_c14_max": SMOOTH_C14_MAX,
                "c1_grid": [float(v) for v in c1_contour_grid],
                "c14_j1738_2sigma": c14_j1738_2d,
                "c14_j0348_2sigma": c14_j0348_2d,
                "c14_joint_2d_dchi2_5p99": c14_joint_2d_599,
                "c14_joint_1d_dchi2_3p84": c14_joint_1d_384,
            },
        }

    # F02 reference check: reported best fits must reproduce the reported minima, and every
    # reported boundary / contour point must satisfy its declared threshold relative to its
    # declared reference (slice minimum, smooth-2D minimum, GR reference, or ratio limit).
    likelihood_reference_checks: Dict[str, Any] = {}
    likelihood_reference_ok = True
    REF_TOL = 1.0e-9
    for eos in EOS_ORDER:
        pb_e = eos_pulsar_bounds[eos]
        sl = pb_e["fixed_c14_4e-6_direct_bvp_slice"]
        m2 = pb_e["smooth_2d_domain_minimum"]
        ct = pb_e["contours_c1_c14"]
        spl_sig_146, spl_alp_146 = spl_146_map[eos]
        spl_sig_201, spl_alp_201 = spl_201_map[eos]

        def _chi2_at(c1_v: float, c14_v: float, eos: str = eos) -> float:
            sig146, alp146 = eval_smooth_sigma_alpha(spl_146_map[eos][0], spl_146_map[eos][1], c1_v, c14_v)
            sig201, alp201 = eval_smooth_sigma_alpha(spl_201_map[eos][0], spl_201_map[eos][1], c1_v, c14_v)
            q_wd = -math.sqrt(SURV_ALPHA_Y / (4.0 * PI))
            c2_v = c2_on_alpha2_slice(c14_v)
            d17 = dipole_d2_direct(c1_v, c14_v, c2_v, SURV_ALPHA_Y, alp146, q_wd, sig146, 0.0)
            d03 = dipole_d2_direct(c1_v, c14_v, c2_v, SURV_ALPHA_Y, alp201, q_wd, sig201, 0.0)
            p17 = -abs(J1738_PDOT_GR_PUB) * d17["d2_tot"] / x_1738
            p03 = -abs(J0348_PDOT_GR_PUB) * d03["d2_tot"] / x_0348
            return (
                ((p17 - J1738_PDOT_XS_MEAN) / J1738_PDOT_XS_SIGMA_MINUS) ** 2
                + ((p03 - J0348_PDOT_XS_MEAN) / J0348_PDOT_XS_SIGMA) ** 2
            )

        def _ratio_at(c1_v: float, c14_v: float, which: str, eos: str = eos) -> float:
            sig146, alp146 = eval_smooth_sigma_alpha(spl_146_map[eos][0], spl_146_map[eos][1], c1_v, c14_v)
            sig201, alp201 = eval_smooth_sigma_alpha(spl_201_map[eos][0], spl_201_map[eos][1], c1_v, c14_v)
            q_wd = -math.sqrt(SURV_ALPHA_Y / (4.0 * PI))
            c2_v = c2_on_alpha2_slice(c14_v)
            if which == "1738":
                return dipole_d2_direct(c1_v, c14_v, c2_v, SURV_ALPHA_Y, alp146, q_wd, sig146, 0.0)["d2_tot"] / x_1738
            return dipole_d2_direct(c1_v, c14_v, c2_v, SURV_ALPHA_Y, alp201, q_wd, sig201, 0.0)["d2_tot"] / x_0348

        chk: Dict[str, Any] = {}
        chi2_best_slice = _chi2_at(float(sl["c1_best_fit_slice_4e6"]), SURV_C14)
        chk["slice_best_fit_matches_min_abs"] = abs(chi2_best_slice - float(sl["chi2_min_slice_4e6"]))
        chi2_best_2d = _chi2_at(float(m2["c1_best_fit_2d"]), float(m2["c14_best_fit_2d"]))
        chk["smooth_2d_best_fit_matches_min_abs"] = abs(chi2_best_2d - float(m2["chi2_min_smooth_2d"]))
        chk["slice_min_not_below_2d_min"] = bool(float(sl["chi2_min_slice_4e6"]) >= float(m2["chi2_min_smooth_2d"]) - 1.0e-9)
        chk["slice_min_separated_from_gr"] = bool(float(sl["chi2_min_slice_4e6"]) != float(sl["chi2_joint_gr"]))
        # dense scan of the slice: reported slice minimum must not exceed any scanned value
        scan = [
            _chi2_at(float(c1v), SURV_C14)
            for c1v in np.geomspace(SMOOTH_RATIO_MIN * SURV_C14, SMOOTH_RATIO_MAX * SURV_C14, 60)
        ]
        chk["slice_min_below_scan_margin"] = float(min(scan)) - float(sl["chi2_min_slice_4e6"])
        # slice lower bound from the true slice minimum
        c1_fm = float(sl["c1_min_joint_dchi2_3p84_from_min"])
        chk["slice_from_min_boundary_resid"] = abs(
            (_chi2_at(c1_fm, SURV_C14) - float(sl["chi2_min_slice_4e6"])) - DELTA_CHI2_95_1D
        )
        c1_fg = float(sl["c1_min_vs_gr_ref_dchi2_384"])
        chk["slice_vs_gr_boundary_resid"] = abs(
            (_chi2_at(c1_fg, SURV_C14) - float(sl["chi2_joint_gr"])) - DELTA_CHI2_95_1D
        )
        max_c_599 = 0.0
        max_c_384 = 0.0
        max_r_17 = 0.0
        max_r_03 = 0.0
        n_pts = 0
        for c1v, v599, v384, v17, v03 in zip(
            ct["c1_grid"], ct["c14_joint_2d_dchi2_5p99"], ct["c14_joint_1d_dchi2_3p84"],
            ct["c14_j1738_2sigma"], ct["c14_j0348_2sigma"],
        ):
            if v599 is not None:
                n_pts += 1
                max_c_599 = max(max_c_599, abs((_chi2_at(float(c1v), float(v599)) - float(m2["chi2_min_smooth_2d"])) - DELTA_CHI2_95_2D))
            if v384 is not None:
                n_pts += 1
                max_c_384 = max(max_c_384, abs((_chi2_at(float(c1v), float(v384)) - float(m2["chi2_min_smooth_2d"])) - DELTA_CHI2_95_1D))
            if v17 is not None:
                n_pts += 1
                max_r_17 = max(max_r_17, abs(_ratio_at(float(c1v), float(v17), "1738") - j1738_lim["ratio_max_2sigma"]))
            if v03 is not None:
                n_pts += 1
                max_r_03 = max(max_r_03, abs(_ratio_at(float(c1v), float(v03), "0348") - j0348_lim["ratio_max_2sigma"]))
        chk["n_contour_points_checked"] = n_pts
        chk["contour_2d_dchi2_5p99_vs_2d_min_max_resid"] = max_c_599
        chk["contour_1d_dchi2_3p84_vs_2d_min_max_resid"] = max_c_384
        chk["contour_j1738_2sigma_max_resid"] = max_r_17
        chk["contour_j0348_2sigma_max_resid"] = max_r_03
        ok_e = bool(
            chk["slice_best_fit_matches_min_abs"] < 1.0e-12
            and chk["smooth_2d_best_fit_matches_min_abs"] < 1.0e-12
            and chk["slice_min_not_below_2d_min"]
            and chk["slice_min_separated_from_gr"]
            and chk["slice_min_below_scan_margin"] >= -1.0e-9
            and chk["slice_from_min_boundary_resid"] < REF_TOL
            and chk["slice_vs_gr_boundary_resid"] < REF_TOL
            and n_pts > 0
            and max_c_599 < REF_TOL
            and max_c_384 < REF_TOL
            and max_r_17 < 1.0e-10
            and max_r_03 < 1.0e-10
        )
        chk["passed"] = ok_e
        likelihood_reference_checks[eos] = chk
        likelihood_reference_ok = likelihood_reference_ok and ok_e

    gate_7_passed = bool(joint_audit_all_eos_ok and likelihood_reference_ok)
    gate_8_passed = surv_all_eos_pass

    # =========================================================================
    # 5. Surviving Benchmark & 2.01+1.20 M_sun 3G GW (ET-D, CE) Fisher Reach
    # =========================================================================
    spa_calc = spa_core.TAL2PNSPACalculator()
    cp_surv_dict = {
        "G": 1.0,
        "c1": SURV_C1,
        "c2": surv_c2,
        "c14": SURV_C14,
    }
    cp_old_dict = {
        "G": 1.0,
        "c1": c1_ref,
        "c2": c2_ref,
        "c14": c14_ref,
    }

    fisher_ref_map = {(b["eos"], b["config"]): b for b in fisher_ref["binaries"]}
    fisher_binaries: List[Dict[str, Any]] = []
    max_basis_null = 0.0
    max_dist_scale_err = 0.0
    max_quad_conv_err = 0.0
    max_old_bench_repro_err = 0.0
    gr_null_ok = True

    for eos in EOS_ORDER:
        st120 = ref_star_map[(eos, 1.20)]
        st180 = ref_star_map[(eos, 1.80)]
        st201 = hm_by_key[(eos, 2.01)]

        st120_s = surv_star_map[(eos, 1.20)]
        st180_s = surv_star_map[(eos, 1.80)]
        st201_s = surv_star_map[(eos, 2.01)]
        for cfg_name, st1, st2, st1_s, st2_s in [
            ("1.80+1.20_Msun", st180, st120, st180_s, st120_s),
            ("2.01+1.20_Msun", st201, st120, st201_s, st120_s),
        ]:
            s1_surv = star_dict_for_spa(st1_s)
            s2_surv = star_dict_for_spa(st2_s)
            ev_surv = spa_calc.evaluate_binary(
                s1_surv, s2_surv, cp_surv_dict, f"{eos}: {cfg_name} (surviving)",
                bands={"et_ce_5Hz": 5.0},
            )
            c_spa = ev_surv["closed_sector_spa_coefficients"]
            gamma_G = float(ev_surv["gamma_G_Geff_over_G"])
            Delta_f0 = float(ev_surv["Delta_f0_TAL"])
            M_tot = float(st1["M_Msun"]) + float(st2["M_Msun"])
            nu = (float(st1["M_Msun"]) * float(st2["M_Msun"])) / (M_tot ** 2)

            # Open-2PN block sensitivity: |Delta_{c2,ae}| = SURV_C1 shifts R_4 by sens * SURV_C1
            sens_c2ae = float(ev_surv["open_parameter_sensitivities"]["Delta_c2_v4r_ae_bulk"]["d_R4_x"])
            delta_R4_open = abs(sens_c2ae) * SURV_C1

            det_out: Dict[str, Any] = {}
            for det_name in ("ET-D", "CE"):
                fn_main = lambda f_arr, mt=M_tot, n=nu, cs=c_spa, gG=gamma_G, df0=Delta_f0: tal_raw_phase_shift(
                    f_arr, mt, n, cs, gG, df0
                )
                proj_avg = fisher_project_phase(det_name, M_tot, nu, D_REF_MPC, fn_main, N_QUAD_MAIN, "avg")
                proj_opt = fisher_project_phase(det_name, M_tot, nu, D_REF_MPC, fn_main, N_QUAD_MAIN, "opt")

                # Open-2PN band (+/- delta_R4_open)
                fn_hi = lambda f_arr, mt=M_tot, n=nu, cs=c_spa, gG=gamma_G, df0=Delta_f0, dR=delta_R4_open: tal_raw_phase_shift(
                    f_arr, mt, n, cs, gG, df0, delta_R4_extra=dR
                )
                fn_lo = lambda f_arr, mt=M_tot, n=nu, cs=c_spa, gG=gamma_G, df0=Delta_f0, dR=delta_R4_open: tal_raw_phase_shift(
                    f_arr, mt, n, cs, gG, df0, delta_R4_extra=-dR
                )
                rp_hi = fisher_project_phase(det_name, M_tot, nu, D_REF_MPC, fn_hi, N_QUAD_MAIN, "avg")["rho_perp"]
                rp_lo = fisher_project_phase(det_name, M_tot, nu, D_REF_MPC, fn_lo, N_QUAD_MAIN, "avg")["rho_perp"]
                open_band_rel = 0.5 * abs(rp_hi - rp_lo) / max(proj_avg["rho_perp"], 1.0e-30)

                # Reach scaling along the c_14 / c_1 = 0.4 ray of the surviving benchmark:
                # benchmark-calibrated linear leading-dipole scaling c1_reach = c1_benchmark / rho_perp
                c1_1sig_avg = SURV_C1 / proj_avg["rho_perp"] if proj_avg["rho_perp"] > 0.0 else float("nan")
                c1_1sig_opt = SURV_C1 / proj_opt["rho_perp"] if proj_opt["rho_perp"] > 0.0 else float("nan")
                c1_3sig_opt = 3.0 * c1_1sig_opt

                det_out[det_name] = {
                    "f_min_Hz": proj_avg["f_min_Hz"],
                    "f_isco_Hz": proj_avg["f_isco_Hz"],
                    "rho_total_avg_40Mpc": proj_avg["rho"],
                    "rho_total_opt_40Mpc": proj_opt["rho"],
                    "rho_perp_avg_40Mpc": proj_avg["rho_perp"],
                    "rho_perp_opt_40Mpc": proj_opt["rho_perp"],
                    "D_1sigma_avg_Mpc": D_REF_MPC * proj_avg["rho_perp"],
                    "D_1sigma_opt_Mpc": D_REF_MPC * proj_opt["rho_perp"],
                    "D_3sigma_avg_Mpc": D_REF_MPC * proj_avg["rho_perp"] / 3.0,
                    "D_3sigma_opt_Mpc": D_REF_MPC * proj_opt["rho_perp"] / 3.0,
                    "mismatch_exact_avg": proj_avg["mismatch_exact"],
                    "open_2pn_rel_halfband": float(open_band_rel),
                    "open_2pn_rel_halfband_scope": (
                        "single open-2PN parameter (Delta_c2_v4r_ae_bulk) variation only; "
                        "not a full theoretical uncertainty bar"
                    ),
                    "c1_reach_scope": (
                        "benchmark-calibrated linear leading-dipole scaling along c_14/c_1 = 0.4; "
                        "approximation, not a direct contour solve"
                    ),
                    "c1_reach_1sigma_avg_40Mpc": float(c1_1sig_avg),
                    "c1_reach_1sigma_opt_40Mpc": float(c1_1sig_opt),
                    "c1_reach_3sigma_opt_40Mpc": float(c1_3sig_opt),
                }

                # Automated checks on first EOS (SLy4) & 2.01+1.20 on all EOSs
                if cfg_name == "2.01+1.20_Msun":
                    # GR-null
                    p_zero = fisher_project_phase(det_name, M_tot, nu, D_REF_MPC, lambda f_arr: np.zeros_like(f_arr), N_QUAD_MAIN, "avg")
                    if p_zero["rho_perp"] != 0.0:
                        gr_null_ok = False
                    # Pure 2PN GR basis null
                    fn_basis = lambda f_arr, mt=M_tot, n=nu: gr_2pn_phase_basis(f_arr, mt, n) @ np.array([1.2e-3, -0.7, 3.5e-4, -2.1e-3])
                    p_bas = fisher_project_phase(det_name, M_tot, nu, D_REF_MPC, fn_basis, N_QUAD_MAIN, "avg")
                    max_basis_null = max(max_basis_null, p_bas["rho_perp"] / max(p_bas["rho_raw"], 1.0e-30))
                    # 1/D_L scaling
                    p_80 = fisher_project_phase(det_name, M_tot, nu, 80.0, fn_main, N_QUAD_MAIN, "avg")
                    max_dist_scale_err = max(max_dist_scale_err, abs(2.0 * p_80["rho_perp"] - proj_avg["rho_perp"]) / proj_avg["rho_perp"])
                    # N=2000 -> 4000 quadrature convergence
                    p_fine = fisher_project_phase(det_name, M_tot, nu, D_REF_MPC, fn_main, N_QUAD_FINE, "avg")
                    max_quad_conv_err = max(max_quad_conv_err, abs(p_fine["rho_perp"] - proj_avg["rho_perp"]) / proj_avg["rho_perp"])

            # Cross-check exact 1.80+1.20 M_sun at old benchmark (5e-6) against inputs/tal_fisher_detectability_results.json
            if cfg_name == "1.80+1.20_Msun":
                s1_old = scale_star_for_couplings(st1, c14_ref, c14_ref, a_ref, a_ref)
                s2_old = scale_star_for_couplings(st2, c14_ref, c14_ref, a_ref, a_ref)
                ev_old = spa_calc.evaluate_binary(s1_old, s2_old, cp_old_dict, f"{eos}: 1.80+1.20 (old)", bands={"et_ce_5Hz": 5.0})
                c_old = ev_old["closed_sector_spa_coefficients"]
                gG_old = float(ev_old["gamma_G_Geff_over_G"])
                df0_old = float(ev_old["Delta_f0_TAL"])
                fn_old = lambda f_arr, mt=M_tot, n=nu, cs=c_old, gG=gG_old, df0=df0_old: tal_raw_phase_shift(f_arr, mt, n, cs, gG, df0)
                for det_name in ("ET-D", "CE"):
                    p_old = fisher_project_phase(det_name, M_tot, nu, D_REF_MPC, fn_old, N_QUAD_MAIN, "avg")
                    ref_val = float(fisher_ref_map[(eos, "High_asym_1.80+1.20")]["detectors"][det_name]["at_40Mpc_sky_avg"]["rho_perp"])
                    max_old_bench_repro_err = max(max_old_bench_repro_err, abs(p_old["rho_perp"] - ref_val) / ref_val)

            fisher_binaries.append({
                "eos": eos,
                "config": cfg_name,
                "M1_Msun": float(st1["M_Msun"]),
                "M2_Msun": float(st2["M_Msun"]),
                "M_tot_Msun": M_tot,
                "nu": nu,
                "causal_M1": bool(st1.get("causal", st1.get("is_causal_center"))),
                "cs2_c_M1": float(st1.get("cs2_c", st1.get("cs2_center"))),
                "Delta_phi_m2_surv": float(c_spa["Delta_phi_m2"]),
                "detectors": det_out,
            })

    # Direct-BVP smooth-domain ET-D 40 Mpc contours for 2.01+1.20 M_sun (using 2.01 & 1.46 BVP splines).
    # Scope: these (c_1, c_14) contours are benchmark-calibrated leading-dipole and
    # mass-transfer approximations, NOT direct 5-sensitivity BVP -> closed SPA
    # re-evaluations at every coupling. Only the benchmark points themselves use the
    # direct 5-sensitivity BVP -> closed SPA evaluation.
    gw_contours: Dict[str, Any] = {}
    gw_contour_control: Dict[str, Any] = {}
    for eos in EOS_ORDER:
        spl_sig_201, spl_alp_201 = spl_201_map[eos]
        spl_sig_146, spl_alp_146 = spl_146_map[eos]
        st120_s = surv_star_map[(eos, 1.20)]
        st201_s = surv_star_map[(eos, 2.01)]
        gw_contours[eos] = {}
        fb = [b for b in fisher_binaries if b["eos"] == eos and b["config"] == "2.01+1.20_Msun"][0]
        # Ratio of 1.20 Msun to 1.46 Msun sigma_A at surviving benchmark (weak coupling-ratio dependence)
        r_120_146_sig = float(st120_s["sigma_A"]) / float(surv_star_map[(eos, 1.46)]["sigma_A"])
        r_120_146_alp = float(st120_s["alpha_A"]) / float(surv_star_map[(eos, 1.46)]["alpha_A"])

        def d2_201_120(c1_v: float, c14_v: float) -> float:
            s201, a201 = eval_smooth_sigma_alpha(spl_sig_201, spl_alp_201, c1_v, c14_v)
            s146, a146 = eval_smooth_sigma_alpha(spl_sig_146, spl_alp_146, c1_v, c14_v)
            return dipole_d2_direct(
                c1_v, c14_v, c2_on_alpha2_slice(c14_v), SURV_ALPHA_Y,
                a201, a146 * r_120_146_alp, s201, s146 * r_120_146_sig
            )["d2_tot"]

        d2_surv = d2_201_120(SURV_C1, SURV_C14)
        rp_et_avg = fb["detectors"]["ET-D"]["rho_perp_avg_40Mpc"]
        rp_et_opt = fb["detectors"]["ET-D"]["rho_perp_opt_40Mpc"]
        target_d2_1sig_avg = d2_surv / rp_et_avg
        target_d2_3sig_opt = d2_surv * (3.0 / rp_et_opt)

        c14_1sig_avg_arr: List[Any] = []
        c14_3sig_opt_arr: List[Any] = []
        for c1_val in c1_contour_grid:
            c1_f = float(c1_val)
            lo_c14 = max(SMOOTH_C14_MIN, c1_f / SMOOTH_RATIO_MAX)
            hi_c14 = min(SMOOTH_C14_MAX, c1_f / SMOOTH_RATIO_MIN)
            if hi_c14 <= lo_c14 * (1.0 + 1.0e-9):
                c14_1sig_avg_arr.append(None)
                c14_3sig_opt_arr.append(None)
                continue
            for tgt, out_arr in [(target_d2_1sig_avg, c14_1sig_avg_arr), (target_d2_3sig_opt, c14_3sig_opt_arr)]:
                fn_d2 = lambda x, c1v=c1_f, tg=tgt: d2_201_120(c1v, x) - tg
                if fn_d2(lo_c14) <= 0.0 <= fn_d2(hi_c14):
                    out_arr.append(float(brentq(fn_d2, lo_c14, hi_c14, xtol=1.0e-16, rtol=1.0e-13)))
                else:
                    out_arr.append(None)

        # 4-point control diagnostic at the smooth-domain point (5.0e-6, 4.0e-6):
        # closed 5-sensitivity SPA (reference BVP stars at that point) vs the contour approximation.
        st201_ref = hm_by_key[(eos, 2.01)]
        st120_ref = ref_star_map[(eos, 1.20)]
        ev_ctrl = spa_calc.evaluate_binary(
            star_dict_for_spa(st201_ref), star_dict_for_spa(st120_ref), cp_old_dict,
            f"{eos}: 2.01+1.20 (5e-6, 4e-6 control)", bands={"et_ce_5Hz": 5.0},
        )
        M_tot_c = float(st201_ref["M_Msun"]) + float(st120_ref["M_Msun"])
        nu_c = (float(st201_ref["M_Msun"]) * float(st120_ref["M_Msun"])) / (M_tot_c ** 2)
        fn_ctrl = lambda f_arr, mt=M_tot_c, n=nu_c, cs=ev_ctrl["closed_sector_spa_coefficients"], gG=float(ev_ctrl["gamma_G_Geff_over_G"]), df0=float(ev_ctrl["Delta_f0_TAL"]): tal_raw_phase_shift(
            f_arr, mt, n, cs, gG, df0
        )
        rho_closed = float(fisher_project_phase("ET-D", M_tot_c, nu_c, D_REF_MPC, fn_ctrl, N_QUAD_MAIN, "avg")["rho_perp"])
        rho_approx = float(rp_et_avg * d2_201_120(5.0e-6, 4.0e-6) / d2_surv)
        gw_contour_control[eos] = {
            "control_point_c1": 5.0e-6,
            "control_point_c14": 4.0e-6,
            "detector": "ET-D",
            "orientation": "sky-averaged",
            "D_L_Mpc": D_REF_MPC,
            "rho_perp_closed_5_sensitivity_spa": rho_closed,
            "rho_perp_contour_approximation": rho_approx,
            "rel_deviation": abs(rho_approx - rho_closed) / rho_closed,
            "control_point_excluded_by_j1738": True,
        }

        gw_contours[eos]["2.01+1.20_Msun"] = {
            "scope_label": (
                "benchmark-calibrated leading-dipole and mass-transfer approximation: the 1.20 M_sun "
                "sigma_A/alpha_A are estimated from the 1.46 M_sun smooth-domain splines with the "
                "1.20/1.46 ratio fixed at the surviving benchmark, and the benchmark rho_perp is scaled "
                "by the leading dipole amplitude ratio; not a direct 5-sensitivity BVP -> closed SPA "
                "re-evaluation across the plane"
            ),
            "smooth_domain_c14_min": SMOOTH_C14_MIN,
            "smooth_domain_c14_max": SMOOTH_C14_MAX,
            "c1_grid": [float(v) for v in c1_contour_grid],
            "c14_etd_40Mpc_1sigma_avg": c14_1sig_avg_arr,
            "c14_etd_40Mpc_3sigma_opt": c14_3sig_opt_arr,
        }

    gate_9_passed = bool(
        gr_null_ok
        and max_basis_null < 1.0e-12
        and max_dist_scale_err < 1.0e-13
        and max_quad_conv_err < 1.0e-8
    )
    gate_10_passed = bool(max_old_bench_repro_err < 1.0e-6)

    all_passed = bool(
        gate_1_passed
        and gate_2_passed
        and gate_3_passed
        and gate_4_passed
        and gate_5_passed
        and gate_6_passed
        and gate_7_passed
        and gate_8_passed
        and gate_9_passed
        and gate_10_passed
    )
    runtime_s = round(time.perf_counter() - t0, 3)

    payload: Dict[str, Any] = {
        "model": "TAL_multipulsar_2p01Msun_bounds_and_3G_GW_2026-12-26",
        "license": LICENSE_LINE,
        "all_passed": all_passed,
        "runtime_seconds": runtime_s,
        "methodological_scope": {
            "eos_parameterization": "Read et al. (2009), Phys. Rev. D 79, 124032 (4-segment SLy crust + 3-segment core)",
            "bvp_solver": "SGR v3 v2 (10.5281/zenodo.25645001) coupled l=0 + 4-field l=2 Psi_2 BVP",
            "pulsars": {
                "PSR_J1738+0333": "Freire et al. (2012), MNRAS 423, 3328 (M_NS=1.46 M_sun, M_WD=0.181 M_sun)",
                "PSR_J0348+0432": "Antoniadis et al. (2013), Science 340, 448 (M_NS=2.01 M_sun, M_WD=0.172 M_sun)",
            },
            "gw_conditional_scope": (
                "All 3G GW Fisher forecasts are strictly conditional on the closed 2PN sector "
                "(unclosed blocks T08, R08-R10, D09-D10 omitted with explicit |Delta_{c2,ae}| = c_1 "
                "systematic bands). High-density c_s^2 > 1 causality caveats are flagged explicitly."
            ),
            "gw_benchmark_points_scope": (
                "The benchmark binary forecasts (20 surviving-benchmark stars) are direct 5-sensitivity "
                "BVP -> closed SPA evaluations at (c_1, c_14) = (1.0e-5, 4.0e-6)."
            ),
            "gw_contour_and_reach_scope": (
                "The (c_1, c_14) GW contours and the c1_reach_* scalars are benchmark-calibrated "
                "leading-dipole and mass-transfer approximations, not direct 5-sensitivity BVP -> closed "
                "SPA re-evaluations across the plane; see gw_contour_approximation_control for the "
                "4-point control deviations (a control diagnostic, not a global error envelope)."
            ),
            "open_2pn_halfband_scope": (
                "The open_2pn_rel_halfband values vary a single open-2PN parameter "
                "(Delta_c2_v4r_ae_bulk) only; they are not a full theoretical uncertainty bar."
            ),
            "t07_scope": (
                "The 3G GW Fisher forecasts use the closed 5-sensitivity base sector with T07 = 0. "
                "T07 is not validated at the new couplings (1.0e-5, 4.0e-6) and remains an open item."
            ),
            "pure_scalar_branch_scope": (
                "The pure-scalar alpha_Y branch scales alpha as sqrt(alpha_Y) from fixed-alpha_Y reference "
                "stars; it is a frozen-response / weak-coupling approximation, not a standalone "
                "pure-scalar BVP branch solve."
            ),
            "likelihood_reference_scope": (
                "chi2_joint_gr is the GR point outside the fixed-c_14 / fixed-alpha_Y slice; "
                "chi2_min_slice_4e6 is the true minimum of the fixed c_14 = 4e-6 slice; "
                "chi2_min_smooth_2d is the true minimum of the smooth 2D domain. The from_min slice "
                "bound is referenced to chi2_min_slice_4e6 and the joint 2D contours to chi2_min_smooth_2d; "
                "the GR-referenced threshold is stored separately as c1_min_vs_gr_ref_dchi2_384."
            ),
        },
        "surviving_benchmark": {
            "c1": SURV_C1,
            "c14": SURV_C14,
            "c2": surv_c2,
            "c14_over_c1": SURV_C14 / SURV_C1,
            "alphaY": SURV_ALPHA_Y,
            "ea_observables": surv_obs,
        },
        "pulsar_observations": {
            "PSR_J1738+0333": {
                "M_NS_Msun": J1738_M_NS_MSUN,
                "M_WD_Msun": J1738_M_WD_MSUN,
                "P_b_days": J1738_PB_DAYS,
                "x_orb": x_1738,
                "Pdot_GR_pub_s_per_s": J1738_PDOT_GR_PUB,
                "Pdot_GR_calc_s_per_s": pdot_gr_1738_calc,
                "Pdot_GR_rel_diff": err_gr_1738,
                "limits": j1738_lim,
            },
            "PSR_J0348+0432": {
                "M_NS_Msun": J0348_M_NS_MSUN,
                "M_WD_Msun": J0348_M_WD_MSUN,
                "P_b_days": J0348_PB_DAYS,
                "x_orb": x_0348,
                "Pdot_obs_s_per_s": J0348_PDOT_OBS,
                "delta_Pdot_kin_s_per_s": J0348_DELTA_PDOT_KIN,
                "Pdot_int_s_per_s": J0348_PDOT_INT,
                "Pdot_GR_pub_s_per_s": J0348_PDOT_GR_PUB,
                "Pdot_GR_calc_s_per_s": pdot_gr_0348_calc,
                "Pdot_GR_rel_diff": err_gr_0348,
                "limits": j0348_lim,
            },
        },
        "gates_summary": {
            "gate_1_eos_mmax_and_2p01_existence": gate_1_passed,
            "gate_2_high_mass_bvp_convergence": gate_2_passed,
            "gate_3_grid_doubling_2p01": gate_3_passed,
            "gate_4_regression_1p46_1p20": gate_4_passed,
            "gate_5_gr_null_and_decoupling": gate_5_passed,
            "gate_6_pulsar_gr_pdot_reproduction": gate_6_passed,
            "gate_7_joint_likelihood_tighter": gate_7_passed,
            "gate_8_surviving_benchmark_allowed": gate_8_passed,
            "gate_9_fisher_basis_null_and_quad": gate_9_passed,
            "gate_10_fisher_old_benchmark_repro": gate_10_passed,
            "gates_passed_count": sum([
                gate_1_passed, gate_2_passed, gate_3_passed, gate_4_passed, gate_5_passed,
                gate_6_passed, gate_7_passed, gate_8_passed, gate_9_passed, gate_10_passed,
            ]),
            "gates_total_count": 10,
            "max_regression_rel_diff": float(max(c["max_rel_diff"] for c in regression_checks)),
            "max_grid_doubling_sigma_rel_diff": float(max(g["sigma_A_rel_diff"] for g in grid_doubling_2p01)),
            "max_fisher_basis_null": float(max_basis_null),
            "max_fisher_dist_scale_err": float(max_dist_scale_err),
            "max_fisher_quad_conv_err": float(max_quad_conv_err),
            "max_old_bench_repro_err": float(max_old_bench_repro_err),
        },
        "eos_mmax_summary": eos_mmax_summary,
        "high_mass_stars_bvp": hm_results,
        "grid_doubling_2p01": grid_doubling_2p01,
        "grid_doubling_2p01_raw_stars": gd_results,
        "regression_1p46_1p20": regression_checks,
        "regression_1p46_1p20_raw_stars": reg_results,
        "likelihood_reference_checks": likelihood_reference_checks,
        "benchmark_raw_star_binding": {
            "source_array": "inputs/tal_b01_direct_bvp_diagnostic_results.json: surviving_benchmark_20_stars_direct_bvp",
            "used_by": "SPA/Fisher benchmark evaluation and gate_8_surviving_benchmark_allowed",
            "n_raw_stars": len(raw_surv_stars),
        },
        "pulsar_bounds_by_eos": eos_pulsar_bounds,
        "fisher_3g_binaries": fisher_binaries,
        "gw_3g_contours_by_eos": gw_contours,
        "gw_contour_approximation_control": {
            "description": (
                "4-point control diagnostic at (c_1, c_14) = (5.0e-6, 4.0e-6), 2.01+1.20 M_sun, ET-D 40 Mpc "
                "sky-averaged: closed 5-sensitivity SPA from the reference BVP stars at that point versus "
                "the benchmark-calibrated contour approximation. This control point is excluded by J1738. "
                "Four EOS points are a control diagnostic, not a global error envelope over the smooth domain."
            ),
            "by_eos": gw_contour_control,
            "rel_deviation_min": float(min(v["rel_deviation"] for v in gw_contour_control.values())),
            "rel_deviation_max": float(max(v["rel_deviation"] for v in gw_contour_control.values())),
        },
    }

    out_json.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    return payload


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute 2.01 M_sun multi-pulsar TAL bounds and 3G GW Fisher reach.")
    parser.add_argument("--use-bvp-from", type=Path, default=None, help="Optional verified results JSON for post-BVP replay only.")
    args = parser.parse_args()
    try:
        res = run_pipeline(bvp_source_json=args.use_bvp_from)
        gs = res["gates_summary"]
        print(
            f"all_passed={res['all_passed']} runtime={res['runtime_seconds']}s "
            f"gates={gs['gates_passed_count']}/{gs['gates_total_count']} "
            f"max_reg={gs['max_regression_rel_diff']:.2e} "
            f"max_gd_sig={gs['max_grid_doubling_sigma_rel_diff']:.2e} "
            f"max_basis_null={gs['max_fisher_basis_null']:.2e} "
            f"max_old_repro={gs['max_old_bench_repro_err']:.2e}"
        )
        return 0 if res["all_passed"] else 1
    except Exception as exc:
        err_payload = {
            "model": "TAL_multipulsar_2p01Msun_bounds_and_3G_GW_2026-12-26",
            "license": LICENSE_LINE,
            "all_passed": False,
            "error": f"{type(exc).__name__}: {exc}",
        }
        OUT_JSON.write_text(json.dumps(err_payload, indent=2), encoding="utf-8")
        print(f"ERROR: {type(exc).__name__}: {exc}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
