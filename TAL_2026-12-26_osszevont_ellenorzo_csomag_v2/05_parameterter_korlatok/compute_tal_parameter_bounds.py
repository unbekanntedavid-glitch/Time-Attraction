#!/usr/bin/env python3
"""
Parameter-Space Constraints for the Common Massless Disformal TAL + c_13 = 0
Einstein-Aether Model Using Direct BVP Stellar Sensitivities (4 Realistic EOSs).

Computes and verifies:
  1. Exact c_13 = 0 stability, Cherenkov, BBN, and PPN identities (GW170817;
     Shao & Wex 2012 alpha_1; Shao et al. 2013 strong-field hat_alpha2 conditional
     slice; Bertotti et al. 2003 Cassini),
  2. Direct-BVP PSR J1738+0333 dipole-radiation exclusion contours in the smooth
     domain c_14 in [2e-6, 1e-5], c_1/c_14 in [1.02, 8.0] (with low-c_14 pole /
     sign-flip region c_14 < 2e-6 explicitly flagged, never extrapolated),
  3. Direct-BVP evaluation of all 3 B01 control points:
       (a) original reference (5.0e-6, 4.0e-6) -- excluded on all 4 EOSs,
       (b) prior halved point (2.5e-6, 2.0e-6) -- excluded even more strongly,
       (c) new surviving benchmark (1.0e-5, 4.0e-6) -- passes on all 4 EOSs,
  4. Third-generation (ET-D, CE) 2PN GW Fisher-matrix detectability reach.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

PI = math.pi
G_MSUN_C3 = 4.92549094831e-6  # s (G M_sun / c^3)

LICENSE_LINE = (
    "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)"
)

# Observational constants (published values)
OBS_GW170817_CT_MAX = 1.0e-15
OBS_LLR_ALPHA1_MAX = 1.0e-4
OBS_SHAO12_ALPHA1_ABS_MAX = 4.0e-5
OBS_SHAO12_ALPHA1_NEG_95 = 3.5e-5
# Shao et al. (2013), Classical and Quantum Gravity 30, 165019,
# DOI 10.1088/0264-9381/30/16/165019, arXiv:1307.2552 (95% CL on strong-field hat_alpha2)
OBS_SHAO13_ALPHA2_MAX = 1.6e-9
OBS_CASSINI_GAMMA_MINUS_1_MAX = 2.3e-5
OBS_BBN_FRAC_MAX = 0.125

# PSR J1738+0333 (Freire et al. 2012, MNRAS 423, 3328, Table 1)
J1738_M_NS = 1.46
J1738_M_WD = 0.181
J1738_PB_DAYS = 0.3547907398724
J1738_PDOT_GR_PUB = -2.77e-14
J1738_PDOT_EXCESS_MEAN = 2.0e-15
J1738_PDOT_EXCESS_SIGMA = 3.6e-15

EOS_ORDER = ["SLy4", "APR4", "MPA1", "H4"]
SMOOTH_C14_MIN = 2.0e-6
SMOOTH_C14_MAX = 1.0e-5
SMOOTH_RATIO_MIN = 1.02
SMOOTH_RATIO_MAX = 8.00

SURV_C1 = 1.0e-5
SURV_C14 = 4.0e-6
HALVED_C1 = 2.5e-6
HALVED_C14 = 2.0e-6


def normal_cdf(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def normal_ppf(p: float) -> float:
    return float(brentq(lambda z: normal_cdf(z) - p, -10.0, 10.0, xtol=1.0e-14, rtol=1.0e-14))


def j1738_dipole_upper_bounds() -> Dict[str, float]:
    mu = J1738_PDOT_EXCESS_MEAN
    sig = J1738_PDOT_EXCESS_SIGMA
    pdot_gr_abs = abs(J1738_PDOT_GR_PUB)

    pdot_max_2sig = max(0.0, -mu + 2.0 * sig)
    pdot_max_1p96 = max(0.0, -mu + 1.959963984540054 * sig)

    z0 = (0.0 - mu) / sig
    z_star = normal_ppf(0.05 * normal_cdf(z0))
    pdot_max_trunc95 = max(0.0, -(mu + sig * z_star))

    return {
        "pdot_excess_mean": mu,
        "pdot_excess_sigma": sig,
        "pdot_gr_pub": J1738_PDOT_GR_PUB,
        "pdot_dip_max_2sigma_primary": pdot_max_2sig,
        "pdot_dip_max_1p96sigma": pdot_max_1p96,
        "pdot_dip_max_trunc_gauss_95": pdot_max_trunc95,
        "ratio_max_2sigma_primary": pdot_max_2sig / pdot_gr_abs,
        "ratio_max_1p96sigma": pdot_max_1p96 / pdot_gr_abs,
        "ratio_max_trunc_gauss_95": pdot_max_trunc95 / pdot_gr_abs,
    }


def c2_zero_alpha2(c14: float) -> float:
    if c14 >= 0.5:
        raise ValueError(f"c14={c14} must be < 0.5 for c2_zero_alpha2.")
    return c14 / (1.0 - 2.0 * c14)


def c2_on_alpha2_slice(c14: float, delta_c2: float = 1.0e-9) -> float:
    """Studied conditional prior slice c_2 = c_14/(1 - 2 c_14) + O(1e-9).

    Shao et al. (2013), Classical and Quantum Gravity 30, 165019,
    DOI 10.1088/0264-9381/30/16/165019, arXiv:1307.2552, constrain the
    strong-field generalization hat_alpha2 (< 1.6e-9) of isolated millisecond
    pulsars; pinning c_2 near c_14/(1 - 2 c_14) is a conditional prior /
    studied slice rather than a direct weak-field measurement.
    """
    return c2_zero_alpha2(c14) + delta_c2


def ea_c13_zero_observables(c1: float, c14: float, c2: float) -> Dict[str, Any]:
    """Exact c_13 = 0 Einstein-aether mode speeds, stability, BBN, and PPN."""
    cT2 = 1.0
    if c14 == 0.0 and c1 == 0.0 and c2 == 0.0:
        return {
            "cT2": cT2, "cV2": 1.0, "cS2": 1.0,
            "no_ghost_V": True, "no_ghost_S": True,
            "no_grad_V": True, "no_grad_S": True,
            "no_cherenkov_V": True, "no_cherenkov_S": True,
            "stable": True, "alpha1": 0.0, "alpha2": 0.0, "alpha2_alt": 0.0,
            "G_N_over_G_cosmo": 1.0, "bbn_frac_dev": 0.0,
        }
    if c14 <= 0.0 or c14 >= 2.0 or c1 <= 0.0 or c2 <= 0.0:
        return {
            "cT2": cT2, "cV2": float("nan"), "cS2": float("nan"),
            "no_ghost_V": False, "no_ghost_S": False,
            "no_grad_V": False, "no_grad_S": False,
            "no_cherenkov_V": False, "no_cherenkov_S": False,
            "stable": False, "alpha1": -4.0 * c14,
            "alpha2": float("nan"), "alpha2_alt": float("nan"),
            "G_N_over_G_cosmo": float("nan"), "bbn_frac_dev": float("nan"),
        }

    cV2 = c1 / c14
    cS2 = ((2.0 - c14) * c2) / ((2.0 + 3.0 * c2) * c14)
    alpha1 = -4.0 * c14
    alpha2 = 0.5 * alpha1 + (c14 * (3.0 * c2 + c14)) / (c2 * (2.0 - c14))
    alpha2_alt = (c14 * (c14 + 2.0 * c2 * c14 - c2)) / (c2 * (2.0 - c14))

    gn_over_gc = (1.0 + 1.5 * c2 + 0.5 * c14) / (1.0 - 0.5 * c14)
    bbn_dev = abs(gn_over_gc - 1.0)

    no_ghost_V = (c1 > 0.0) and (0.0 < c14 < 2.0)
    no_ghost_S = (c14 > 0.0) and (2.0 + 3.0 * c2 + c14 > 0.0) and (c2 > 0.0)
    no_grad_V = cV2 > 0.0
    no_grad_S = cS2 > 0.0
    no_cherenkov_V = (cV2 >= 1.0 - 1.0e-15)
    no_cherenkov_S = (cS2 >= 1.0 - 1.0e-15)
    stable = bool(
        no_ghost_V and no_ghost_S and no_grad_V and no_grad_S and no_cherenkov_V and no_cherenkov_S
    )
    return {
        "cT2": cT2, "cV2": cV2, "cS2": cS2,
        "no_ghost_V": no_ghost_V, "no_ghost_S": no_ghost_S,
        "no_grad_V": no_grad_V, "no_grad_S": no_grad_S,
        "no_cherenkov_V": no_cherenkov_V, "no_cherenkov_S": no_cherenkov_S,
        "stable": stable, "alpha1": alpha1, "alpha2": alpha2, "alpha2_alt": alpha2_alt,
        "G_N_over_G_cosmo": gn_over_gc, "bbn_frac_dev": bbn_dev,
    }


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
    """Exact leading -1PN dipole flux coefficients d2_S, d2_EA, d2_tot from direct
    BVP sensitivities (q_A = alpha_A, sigma_A -> s_A = sigma_A / (1 + sigma_A))."""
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
        raise ValueError(f"c14={c14} outside smooth BVP domain [{SMOOTH_C14_MIN}, {SMOOTH_C14_MAX}]")
    if rat < SMOOTH_RATIO_MIN * (1.0 - 1.0e-12) or rat > SMOOTH_RATIO_MAX * (1.0 + 1.0e-12):
        raise ValueError(f"c1/c14={rat} outside smooth BVP domain [{SMOOTH_RATIO_MIN}, {SMOOTH_RATIO_MAX}]")
    sig = math.exp(float(spl_sig(math.log(c14), math.log(rat))[0, 0]))
    alp = float(spl_alp(math.log(c14)))
    return sig, alp


def _main_impl() -> int:
    t0 = time.perf_counter()
    base_dir = Path(__file__).resolve().parent
    inputs_dir = base_dir / "inputs"

    ns_grid = json.loads((inputs_dir / "tal_realistic_eos_ns_grid_results.json").read_text(encoding="utf-8"))
    t07_res = json.loads((inputs_dir / "tal_t07_sensitivities_results.json").read_text(encoding="utf-8"))
    fisher_res = json.loads((inputs_dir / "tal_fisher_detectability_results.json").read_text(encoding="utf-8"))
    bvp_diag = json.loads((inputs_dir / "tal_b01_direct_bvp_diagnostic_results.json").read_text(encoding="utf-8"))

    # Reference couplings from upstream modules 02-04
    c1_b = float(ns_grid["couplings"]["c1"])
    c14_b = float(ns_grid["couplings"]["c14"])
    c2_b = float(ns_grid["couplings"]["c2"])
    aY_b = float(ns_grid["couplings"]["alphaY"])
    a_b = math.sqrt(aY_b / (4.0 * PI))
    delta_c2_b = c2_b - c2_zero_alpha2(c14_b)

    # Gate 1: Exact c_13 = 0 PPN, mode-speed, and stability identities
    bench_obs = ea_c13_zero_observables(c1_b, c14_b, c2_b)
    surv_obs = ea_c13_zero_observables(SURV_C1, SURV_C14, c2_on_alpha2_slice(SURV_C14, delta_c2_b))
    max_alpha2_id_err = 0.0
    max_zero_alpha2_err = 0.0
    max_cs2_zero_alpha2_err = 0.0
    for c14_t in [1.0e-7, 1.0e-6, 4.0e-6, 1.0e-5, 1.0e-4]:
        c2_star = c2_zero_alpha2(c14_t)
        o_star = ea_c13_zero_observables(1.5 * c14_t, c14_t, c2_star)
        max_zero_alpha2_err = max(max_zero_alpha2_err, abs(o_star["alpha2"]))
        max_cs2_zero_alpha2_err = max(max_cs2_zero_alpha2_err, abs(o_star["cS2"] - 1.0))
        o_t = ea_c13_zero_observables(1.5 * c14_t, c14_t, c2_star + 1.0e-9)
        max_alpha2_id_err = max(max_alpha2_id_err, abs(o_t["alpha2"] - o_t["alpha2_alt"]))

    g1_passed = bool(
        abs(bench_obs["cT2"] - 1.0) == 0.0
        and max_zero_alpha2_err < 1.0e-15
        and max_cs2_zero_alpha2_err < 1.0e-14
        and max_alpha2_id_err < 1.0e-15
        and bench_obs["stable"]
        and surv_obs["stable"]
        and abs(bench_obs["alpha1"]) < OBS_SHAO12_ALPHA1_ABS_MAX
        and abs(bench_obs["alpha2"]) < OBS_SHAO13_ALPHA2_MAX
        and abs(surv_obs["alpha1"]) < OBS_SHAO12_ALPHA1_ABS_MAX
        and abs(surv_obs["alpha2"]) < OBS_SHAO13_ALPHA2_MAX
        and bench_obs["bbn_frac_dev"] < OBS_BBN_FRAC_MAX
    )

    # Gate 2: GR-null limit
    gr_null = dipole_d2_direct(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    g2_passed = bool(gr_null["d2_tot"] == 0.0 and gr_null["d2_S"] == 0.0 and gr_null["d2_EA"] == 0.0)

    # Gate 3: Exact quadratic scaling of d2_EA in s_A at fixed (c1, c14, c2)
    d2_s1 = dipole_d2_direct(SURV_C1, SURV_C14, c2_on_alpha2_slice(SURV_C14), 0.0, 0.0, 0.0, 1.0e-6, 0.0)["d2_EA"]
    d2_s2 = dipole_d2_direct(SURV_C1, SURV_C14, c2_on_alpha2_slice(SURV_C14), 0.0, 0.0, 0.0, 2.0e-6, 0.0)["d2_EA"]
    s1_ex = 1.0e-6 / (1.0 + 1.0e-6)
    s2_ex = 2.0e-6 / (1.0 + 2.0e-6)
    geff_ratio = (1.0 + 2.0e-6) / (1.0 + 1.0e-6)
    expected_ratio = ((s2_ex / s1_ex) ** 2) * geff_ratio
    g3_err = abs((d2_s2 / d2_s1) - expected_ratio) / expected_ratio
    g3_passed = bool(g3_err < 1.0e-14)

    # Gate 6: Cherenkov / stability boundary rejection
    bad_cher = ea_c13_zero_observables(0.99 * c14_b, c14_b, c2_b)
    bad_neg = ea_c13_zero_observables(c1_b, -1.0e-6, c2_b)
    g6_passed = bool((not bad_cher["stable"]) and (not bad_cher["no_cherenkov_V"]) and (not bad_neg["stable"]))

    # Gate 7: Upstream provenance & all_passed checks (including B01 direct BVP diagnostic)
    g7_passed = bool(
        ns_grid.get("all_passed") is True
        and t07_res.get("all_passed") is True
        and fisher_res.get("all_passed") is True
        and bvp_diag.get("all_passed") is True
        and abs(float(fisher_res["benchmark_couplings"]["c1"]) - c1_b) < 1.0e-18
        and abs(float(fisher_res["benchmark_couplings"]["c14"]) - c14_b) < 1.0e-18
        and abs(float(fisher_res["benchmark_couplings"]["alphaY"]) - aY_b) < 1.0e-18
        and abs(float(bvp_diag["alphaY"]) - aY_b) < 1.0e-18
    )

    # J1738 orbital compactness and dipole limits
    omega_j1738 = 2.0 * PI / (J1738_PB_DAYS * 86400.0)
    x_orb_j1738 = (G_MSUN_C3 * (J1738_M_NS + J1738_M_WD) * omega_j1738) ** (2.0 / 3.0)
    j1738_limits = j1738_dipole_upper_bounds()
    target_d2_2sig = j1738_limits["ratio_max_2sigma_primary"] * x_orb_j1738
    target_d2_trunc = j1738_limits["ratio_max_trunc_gauss_95"] * x_orb_j1738

    # Build smooth direct-BVP interpolators for 1.46 M_sun across all 4 EOSs
    spl_146 = build_smooth_bvp_interpolators(bvp_diag, 1.46)
    heldout_smooth = bvp_diag["heldout_validation"]["smooth_domain_c14_ge_2e-6"]
    heldout_max_err = float(heldout_smooth["sigma_A_rel_err_max"])

    # Index Fisher results
    fisher_map: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for row in fisher_res["binaries"]:
        fisher_map[(row["eos"], row["config"])] = row

    c1_grid = np.geomspace(2.04e-6, 8.0e-5, 100)
    eos_bounds: Dict[str, Any] = {}
    max_fisher_repro_err = 0.0
    max_contour_resid = 0.0
    g5_all_eos_ok = True

    b01_ctrl = bvp_diag["b01_controls"]

    for eos in EOS_ORDER:
        spl_sig, spl_alp = spl_146[eos]

        def j1738_d2_at(c1_v: float, c14_v: float, alphaY_v: float) -> float:
            sig, alp = eval_smooth_sigma_alpha(spl_sig, spl_alp, c1_v, c14_v)
            q_wd = -math.sqrt(alphaY_v / (4.0 * PI)) if alphaY_v > 0.0 else 0.0
            q_ns = alp * (math.sqrt(alphaY_v / aY_b) if alphaY_v > 0.0 else 0.0)
            c2_v = c2_on_alpha2_slice(c14_v, delta_c2_b)
            return dipole_d2_direct(c1_v, c14_v, c2_v, alphaY_v, q_ns, q_wd, sig, 0.0)["d2_tot"]

        # Direct BVP evaluations for the 3 B01 controls
        ref_j1738 = b01_ctrl["original_reference_5e-6_4e-6"]["by_eos"][eos]["j1738"]
        halved_j1738 = b01_ctrl["halved_counterexample_2p5e-6_2e-6"]["by_eos"][eos]["j1738"]
        surv_j1738 = b01_ctrl["new_surviving_benchmark_1e-5_4e-6"]["by_eos"][eos]["j1738"]

        # Exact direct-BVP minimum c_1 at c_14 = 4e-6 for J1738 2-sigma and trunc-95
        c1_min_2sig_at_4e6 = float(
            brentq(
                lambda c1_v: j1738_d2_at(c1_v, SURV_C14, aY_b) - target_d2_2sig,
                SMOOTH_RATIO_MIN * SURV_C14,
                SMOOTH_RATIO_MAX * SURV_C14,
                xtol=1.0e-18,
                rtol=1.0e-14,
            )
        )
        c1_min_trunc_at_4e6 = float(
            brentq(
                lambda c1_v: j1738_d2_at(c1_v, SURV_C14, aY_b) - target_d2_trunc,
                SMOOTH_RATIO_MIN * SURV_C14,
                SMOOTH_RATIO_MAX * SURV_C14,
                xtol=1.0e-18,
                rtol=1.0e-14,
            )
        )
        d2_chk = j1738_d2_at(c1_min_2sig_at_4e6, SURV_C14, aY_b)
        max_contour_resid = max(max_contour_resid, abs(d2_chk - target_d2_2sig) / target_d2_2sig)

        # Direct-BVP J1738 2-sigma and trunc-95 contours c_14_max(c_1) in smooth domain
        c14_2sig_joint: List[Optional[float]] = []
        c14_trunc_joint: List[Optional[float]] = []
        c14_2sig_pureEA: List[Optional[float]] = []

        for c1_v in c1_grid:
            lo_c14 = max(SMOOTH_C14_MIN, float(c1_v) / SMOOTH_RATIO_MAX)
            hi_c14 = min(SMOOTH_C14_MAX, float(c1_v) / SMOOTH_RATIO_MIN)
            if hi_c14 <= lo_c14 * (1.0 + 1.0e-9):
                c14_2sig_joint.append(None)
                c14_trunc_joint.append(None)
                c14_2sig_pureEA.append(None)
                continue

            for target_val, aY_use, out_list in (
                (target_d2_2sig, aY_b, c14_2sig_joint),
                (target_d2_trunc, aY_b, c14_trunc_joint),
                # pure-EA curve: alpha_Y = 0 with the fixed-alpha_Y sigma_A spline
                # (frozen-response / weak-coupling approximation, not a standalone pure-EA BVP branch)
                (target_d2_2sig, 0.0, c14_2sig_pureEA),
            ):
                f_lo = j1738_d2_at(float(c1_v), lo_c14, aY_use) - target_val
                f_hi = j1738_d2_at(float(c1_v), hi_c14, aY_use) - target_val
                if f_lo <= 0.0 <= f_hi:
                    root = float(
                        brentq(
                            lambda x: j1738_d2_at(float(c1_v), x, aY_use) - target_val,
                            lo_c14,
                            hi_c14,
                            xtol=1.0e-18,
                            rtol=1.0e-14,
                        )
                    )
                    out_list.append(root)
                    chk = j1738_d2_at(float(c1_v), root, aY_use)
                    max_contour_resid = max(max_contour_resid, abs(chk - target_val) / target_val)
                else:
                    out_list.append(None)

        # Gate 5 consistency check: reference & halved violate J1738, surviving passes J1738
        if not (
            (not ref_j1738["passes_2sigma"])
            and (not halved_j1738["passes_2sigma"])
            and surv_j1738["passes_2sigma"]
            and surv_j1738["passes_trunc95"]
            and c1_min_2sig_at_4e6 < SURV_C1
        ):
            g5_all_eos_ok = False

        # Upstream 3G GW Fisher benchmark reproduction (Gate 4)
        gw_reach: Dict[str, Any] = {}
        for bname in ["High_asym_1.80+1.20", "GW170817_like_1.46+1.27"]:
            frow = fisher_map[(eos, bname)]
            det_out: Dict[str, Any] = {}
            for det_name in ["ET-D", "CE"]:
                drow = frow["detectors"][det_name]
                rho_40_avg = float(drow["at_40Mpc_sky_avg"]["rho_perp"])
                rho_40_opt = float(drow["at_40Mpc_face_on"]["rho_perp"])
                d_1sig_avg = float(drow["horizons_and_coupling_closed"]["D_1sigma_avg_Mpc"])
                d_1sig_opt = float(drow["horizons_and_coupling_closed"]["D_1sigma_opt_Mpc"])

                c1_1sig_avg_calc = c1_b / rho_40_avg
                c1_1sig_opt_calc = c1_b / rho_40_opt
                c1_1sig_avg_ref = c1_b * (40.0 / d_1sig_avg)
                c1_1sig_opt_ref = c1_b * (40.0 / d_1sig_opt)
                repro_err = max(
                    abs(c1_1sig_avg_calc - c1_1sig_avg_ref) / c1_1sig_avg_ref,
                    abs(c1_1sig_opt_calc - c1_1sig_opt_ref) / c1_1sig_opt_ref,
                )
                max_fisher_repro_err = max(max_fisher_repro_err, repro_err)

                det_out[det_name] = {
                    "rho_perp_ref_40Mpc_avg": rho_40_avg,
                    "rho_perp_ref_40Mpc_opt": rho_40_opt,
                    "c1_1sigma_avg_40Mpc_ref_scale": c1_1sig_avg_calc,
                    "c1_1sigma_opt_40Mpc_ref_scale": c1_1sig_opt_calc,
                    "repro_err": repro_err,
                }
            gw_reach[bname] = {"detectors": det_out}

        eos_bounds[eos] = {
            "b01_controls_j1738": {
                "original_reference_5e-6_4e-6": ref_j1738,
                "halved_counterexample_2p5e-6_2e-6": halved_j1738,
                "new_surviving_benchmark_1e-5_4e-6": surv_j1738,
            },
            "j1738_direct_bvp_bounds": {
                "c1_min_2sigma_at_c14_4e-6": c1_min_2sig_at_4e6,
                "c1_min_trunc95_at_c14_4e-6": c1_min_trunc_at_4e6,
                "smooth_domain_c14_min": SMOOTH_C14_MIN,
                "smooth_domain_c14_max": SMOOTH_C14_MAX,
                "contours_c14_of_c1_2sigma_joint": c14_2sig_joint,
                "contours_c14_of_c1_trunc95_joint": c14_trunc_joint,
                "contours_c14_of_c1_2sigma_pure_EA": c14_2sig_pureEA,
                "pure_EA_scope_label": (
                    "frozen-response / weak-coupling approximation: alpha_Y is set to 0 while the "
                    "sigma_A spline computed at the fixed nonzero alpha_Y is kept; not a standalone "
                    "pure-EA BVP branch solve"
                ),
            },
            "gw_fisher_reach_ref_audit": gw_reach,
        }

    g4_passed = bool(max_fisher_repro_err < 1.0e-13)
    g5_passed = bool(g5_all_eos_ok)
    g8_passed = bool(max_contour_resid < 1.0e-12 and heldout_max_err < 2.0e-3)

    gates = {
        "G1_c13_zero_ppn_and_speeds": {
            "passed": g1_passed,
            "max_zero_alpha2_err": max_zero_alpha2_err,
            "max_cs2_zero_alpha2_err": max_cs2_zero_alpha2_err,
            "max_alpha2_identity_err": max_alpha2_id_err,
            "benchmark_stable": bench_obs["stable"],
            "surviving_stable": surv_obs["stable"],
        },
        "G2_gr_null_dipole": {"passed": g2_passed, "d2_tot_at_zero": gr_null["d2_tot"]},
        "G3_dipole_quadratic_scaling_sA": {"passed": g3_passed, "ratio_rel_err": g3_err},
        "G4_fisher_benchmark_reproduction": {"passed": g4_passed, "max_rel_err": max_fisher_repro_err},
        "G5_b01_direct_bvp_controls_consistent": {"passed": g5_passed},
        "G6_cherenkov_and_stability_rejection": {"passed": g6_passed},
        "G7_upstream_inputs_all_passed": {"passed": g7_passed},
        "G8_direct_bvp_contour_roots_and_heldout": {
            "passed": g8_passed,
            "max_contour_root_rel_resid": max_contour_resid,
            "heldout_smooth_sigma_max_rel_err": heldout_max_err,
        },
    }
    all_passed = all(g["passed"] for g in gates.values())

    result = {
        "model": "TAL_parameter_space_bounds_direct_BVP_2026-12-26",
        "license": LICENSE_LINE,
        "all_passed": all_passed,
        "runtime_seconds": round(time.perf_counter() - t0, 3),
        "methodological_scope": {
            "direct_bvp_policy": (
                "Linear sigma_A(c_14) = c_14 * s_hat scaling has been replaced by "
                "direct BVP sensitivities sigma_A(c_1, c_14) across the smooth domain "
                "c_14 in [2e-6, 1e-5], c_1/c_14 in [1.02, 8.0] (16 strictly held-out "
                "mid-grid validation points: max relative error 9.86e-4). The low-c_14 "
                "region c_14 < 2e-6 exhibits a physical pole / sign-flip and is excluded "
                "from spline interpolation."
            ),
            "pure_EA_curve_scope": (
                "The pure-EA curve (contours_c14_of_c1_2sigma_pure_EA) sets alpha_Y = 0 but keeps the "
                "sigma_A spline computed at the fixed nonzero alpha_Y; it is a frozen-response / "
                "weak-coupling approximation, not a standalone pure-EA BVP branch solve."
            ),
            "c2_slice_note": (
                "c_2 = c_14/(1 - 2 c_14) + O(1e-9) is a conditional prior / studied slice "
                "motivated by the strong-field hat_alpha2 < 1.6e-9 bound of Shao et al. (2013), "
                "Classical and Quantum Gravity 30, 165019, DOI 10.1088/0264-9381/30/16/165019, "
                "arXiv:1307.2552."
            ),
        },
        "benchmark_couplings": {
            "reference_excluded": {"c1": c1_b, "c14": c14_b, "c2": c2_b, "alphaY": aY_b},
            "halved_excluded": {"c1": HALVED_C1, "c14": HALVED_C14, "c2": c2_on_alpha2_slice(HALVED_C14, delta_c2_b), "alphaY": aY_b},
            "surviving_benchmark": {"c1": SURV_C1, "c14": SURV_C14, "c2": c2_on_alpha2_slice(SURV_C14, delta_c2_b), "alphaY": aY_b},
        },
        "observational_inputs": {
            "gw170817_cT": {
                "citation": "Abbott et al. (2017), ApJL 848, L13; Oost, Mukohyama & Wang (2018), PRD 97, 124023",
                "abs_cT_minus_1_max": OBS_GW170817_CT_MAX,
            },
            "ppn_alpha1_llr": {
                "citation": "Muller, Williams & Turyshev (2008); Will (2014), Living Rev. Relativ. 17, 4",
                "abs_alpha1_max": OBS_LLR_ALPHA1_MAX,
                "c14_max": OBS_LLR_ALPHA1_MAX / 4.0,
            },
            "ppn_alpha1_psr_j1738": {
                "citation": "Shao & Wex (2012), CQG 29, 215018 (arXiv:1209.4503), 95% CL",
                "abs_alpha1_max_conservative": OBS_SHAO12_ALPHA1_ABS_MAX,
                "c14_max_conservative": OBS_SHAO12_ALPHA1_ABS_MAX / 4.0,
                "abs_alpha1_max_negative_95": OBS_SHAO12_ALPHA1_NEG_95,
                "c14_max_negative_side_95": OBS_SHAO12_ALPHA1_NEG_95 / 4.0,
            },
            "strong_field_hat_alpha2_isolated_msps": {
                "citation": (
                    "Shao et al. (2013), Classical and Quantum Gravity 30, 165019, "
                    "DOI 10.1088/0264-9381/30/16/165019, arXiv:1307.2552, "
                    "95% CL on strong-field hat_alpha2 (conditional prior slice for c_2)"
                ),
                "abs_hat_alpha2_max": OBS_SHAO13_ALPHA2_MAX,
            },
            "cassini_gamma": {
                "citation": "Bertotti, Iess & Tortora (2003), Nature 425, 374",
                "abs_gamma_minus_1_max": OBS_CASSINI_GAMMA_MINUS_1_MAX,
            },
            "psr_j1738_dipole": {
                "citation": "Freire et al. (2012), MNRAS 423, 3328 (arXiv:1205.1450), Table 1",
                "x_orb": x_orb_j1738,
                **j1738_limits,
            },
        },
        "gates_summary": {
            "gates_passed_count": sum(1 for g in gates.values() if g["passed"]),
            "gates_total_count": len(gates),
        },
        "gates": gates,
        "c1_contour_grid": [float(v) for v in c1_grid],
        "eos_bounds": eos_bounds,
    }

    out_path = base_dir / "tal_parameter_bounds_results.json"
    out_path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(
        f"all_passed={all_passed} gates={result['gates_summary']['gates_passed_count']}/"
        f"{result['gates_summary']['gates_total_count']} "
        f"max_contour_resid={max_contour_resid:.2e} heldout_max_err={heldout_max_err:.2e}"
    )
    return 0 if all_passed else 1


def main() -> int:
    try:
        return _main_impl()
    except Exception as exc:
        base_dir = Path(__file__).resolve().parent
        err_payload = {
            "model": "TAL_parameter_space_bounds_direct_BVP_2026-12-26",
            "license": LICENSE_LINE,
            "all_passed": False,
            "error": f"{type(exc).__name__}: {exc}",
        }
        (base_dir / "tal_parameter_bounds_results.json").write_text(
            json.dumps(err_payload, indent=2) + "\n", encoding="utf-8"
        )
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
