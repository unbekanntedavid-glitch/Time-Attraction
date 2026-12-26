#!/usr/bin/env python3
"""
Standalone B01 Direct-BVP Coupling-Dependence Diagnostic for TAL + c_13 = 0 Einstein-Aether.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)

Modes:
  python3 tal_b01_direct_bvp_diagnostic.py --verify-json
      Fast verification of the saved diagnostic JSON (recomputes all spline fits,
      held-out validation errors, B01 control checks, and sensitivity transfer
      tables directly from the raw BVP arrays: grid_slices, validation raw_points,
      surviving_benchmark_20_stars_direct_bvp and excluded_control_16_stars_direct_bvp.
      Stored summaries, ratios, passes_* booleans and transfer rows are compared
      against these recomputations; no hardcoded passing checks).

  python3 tal_b01_direct_bvp_diagnostic.py --assemble-from /tmp/direct_bvp_grid_v2.json
      Assembles tal_b01_direct_bvp_diagnostic_results.json from the raw BVP grid
      output, solves the APR4 (8.2e-6, 4.0e-6) audit control point directly via
      BVP (both collocation and shooting), compares all 5 stellar sensitivities
      (alpha_A, sigma_A, sigma2_on_shell, beta_A, kappa_A) against the upstream
      (5.0e-6, 4.0e-6) reference BVP solutions, and runs every verification gate.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline

LICENSE_LINE = (
    "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)"
)
HERE = Path(__file__).resolve().parent
DEFAULT_JSON = HERE / "tal_b01_direct_bvp_diagnostic_results.json"
CSOMAG_DIR = HERE.parent if (HERE.parent / "06_multipulzar_2M_korlatok").is_dir() else (HERE.parent / "csomag")
MOD06_DIR = CSOMAG_DIR / "06_multipulzar_2M_korlatok"
MOD02_JSON = CSOMAG_DIR / "02_realisztikus_EOS_NS_racs" / "tal_realistic_eos_ns_grid_results.json"
MOD06_JSON = MOD06_DIR / "tal_multipulsar_2M_bounds_results.json"

EOS_ORDER = ["SLy4", "APR4", "MPA1", "H4"]
BENCHMARK_MASSES = [1.20, 1.40, 1.46, 1.80, 2.01]
SMOOTH_C14_MIN = 2.0e-6

# Observational pulsar parameters (Freire et al. 2012; Antoniadis et al. 2013)
G_MSUN_C3 = 4.92549094831e-6  # s
J1738 = {
    "name": "PSR J1738+0333",
    "m_ns": 1.46,
    "m_wd": 0.181,
    "pb_days": 0.3547907398724,
    "pdot_gr": -2.77e-14,
    "pdot_xs_mean": 2.0e-15,
    "pdot_xs_sigma": 3.6e-15,
}
J0348 = {
    "name": "PSR J0348+0432",
    "m_ns": 2.01,
    "m_wd": 0.172,
    "pb_days": 0.102424062722,
    "pdot_gr": -2.58e-13,
    "pdot_xs_mean": -1.66e-14,
    "pdot_xs_sigma": math.hypot(4.5e-14, 1.1e-14, 3.0e-16),
}


def normal_cdf(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def normal_ppf(p: float) -> float:
    from scipy.optimize import brentq
    return float(brentq(lambda z: normal_cdf(z) - p, -10.0, 10.0, xtol=1.0e-14, rtol=1.0e-14))


def pulsar_bounds(p: Dict[str, Any]) -> Dict[str, float]:
    mu = float(p["pdot_xs_mean"])
    sig = float(p["pdot_xs_sigma"])
    pdot_gr_abs = abs(float(p["pdot_gr"]))
    omega = 2.0 * math.pi / (float(p["pb_days"]) * 86400.0)
    x_orb = (G_MSUN_C3 * (float(p["m_ns"]) + float(p["m_wd"])) * omega) ** (2.0 / 3.0)
    pdot_2sig = max(0.0, -mu + 2.0 * sig)
    pdot_1p96 = max(0.0, -mu + 1.959963984540054 * sig)
    z0 = (0.0 - mu) / sig
    z_star = normal_ppf(0.05 * normal_cdf(z0))
    pdot_trunc95 = max(0.0, -(mu + sig * z_star))
    return {
        "x_orb": x_orb,
        "pdot_gr_abs": pdot_gr_abs,
        "pdot_dip_max_2sigma": pdot_2sig,
        "pdot_dip_max_1p96sigma": pdot_1p96,
        "pdot_dip_max_trunc_gauss_95": pdot_trunc95,
        "ratio_max_2sigma": pdot_2sig / pdot_gr_abs,
        "ratio_max_1p96sigma": pdot_1p96 / pdot_gr_abs,
        "ratio_max_trunc_gauss_95": pdot_trunc95 / pdot_gr_abs,
    }


def c2_on_alpha2_slice(c14: float, delta_c2: float = 1.0e-9) -> float:
    return c14 / (1.0 - 2.0 * c14) + delta_c2


def ea_c13_zero_observables(c1: float, c14: float, c2: float) -> Dict[str, float]:
    cV2 = c1 / c14
    cS2 = ((2.0 - c14) * c2) / ((2.0 + 3.0 * c2) * c14)
    alpha1 = -4.0 * c14
    alpha2 = 0.5 * alpha1 + (c14 * (3.0 * c2 + c14)) / (c2 * (2.0 - c14))
    return {"cT2": 1.0, "cV2": cV2, "cS2": cS2, "alpha1": alpha1, "alpha2": alpha2}


def eval_direct_pulsar_dipole(
    c1: float,
    c14: float,
    alphaY: float,
    sigma_A: float,
    alpha_A: float,
    p_info: Dict[str, Any],
) -> Dict[str, Any]:
    bnds = pulsar_bounds(p_info)
    c2 = c2_on_alpha2_slice(c14)
    obs = ea_c13_zero_observables(c1, c14, c2)
    cV = math.sqrt(obs["cV2"])
    cS = math.sqrt(obs["cS2"])
    a_Y = math.sqrt(alphaY / (4.0 * math.pi))
    G_E = 1.0 / (1.0 - 0.5 * c14)
    q_NS = alpha_A
    q_WD = -a_Y
    G_eff = G_E / (1.0 + sigma_A) + q_NS * q_WD
    G_over_Geff = 1.0 / G_eff
    delta_q = q_NS - q_WD
    s_A = sigma_A / (1.0 + sigma_A)
    d2_S = (5.0 / 96.0) * G_over_Geff * (delta_q ** 2)
    W_S1 = 1.0 / (c14 * (cV ** 3))
    W_S0 = 1.0 / (c14 * (2.0 - c14) * (cS ** 3))
    d2_EA_S1 = (5.0 / 24.0) * G_over_Geff * (s_A ** 2) * W_S1
    d2_EA_S0 = (5.0 / 24.0) * G_over_Geff * (s_A ** 2) * W_S0
    d2_EA = d2_EA_S1 + d2_EA_S0
    d2_tot = d2_S + d2_EA
    ratio_gr = d2_tot / bnds["x_orb"]
    pdot_D = bnds["pdot_gr_abs"] * ratio_gr
    return {
        "c1": c1,
        "c14": c14,
        "c2": c2,
        "alpha_A": alpha_A,
        "sigma_A": sigma_A,
        "s_A": s_A,
        "d2_S": d2_S,
        "d2_EA": d2_EA,
        "d2_tot": d2_tot,
        "pdot_D_over_pdot_GR": ratio_gr,
        "pdot_D_abs": pdot_D,
        "ratio_to_2sigma": pdot_D / bnds["pdot_dip_max_2sigma"],
        "ratio_to_trunc95": pdot_D / bnds["pdot_dip_max_trunc_gauss_95"],
        "passes_2sigma": bool(pdot_D < bnds["pdot_dip_max_2sigma"]),
        "passes_trunc95": bool(pdot_D < bnds["pdot_dip_max_trunc_gauss_95"]),
    }


def evaluate_heldout_validation(
    grid_slices: List[Dict[str, Any]],
    ratio_grid: List[float],
    val_points: List[Dict[str, Any]],
    min_c14: float,
) -> Dict[str, Any]:
    """Fit 2D spline ONLY on grid_slices (c14 >= min_c14) and test on strictly
    held-out mid-grid val_points (never used in fitting)."""
    rows: List[Dict[str, Any]] = []
    use_log = True
    for mass in (1.46, 2.01):
        for eos in EOS_ORDER:
            slices = sorted(
                [
                    s
                    for s in grid_slices
                    if s["eos"] == eos
                    and abs(float(s["target_M_Msun"]) - mass) < 1.0e-6
                    and float(s["c14"]) >= min_c14 - 1.0e-15
                ],
                key=lambda s: float(s["c14"]),
            )
            x_c14 = np.log(np.array([float(s["c14"]) for s in slices]))
            y_rat = np.log(np.array([float(r) for r in ratio_grid]))
            Z_sig = np.array([[float(r["sigma_A"]) for r in s["rows"]] for s in slices])
            A_arr = np.array([float(s["alpha_A"]) for s in slices])
            local_log = bool(np.all(Z_sig > 0.0))
            if not local_log:
                use_log = False
            spl_sig = (
                RectBivariateSpline(x_c14, y_rat, np.log(Z_sig), kx=3, ky=3)
                if local_log
                else RectBivariateSpline(x_c14, y_rat, Z_sig, kx=3, ky=3)
            )
            spl_alp = CubicSpline(x_c14, A_arr)
            for v in val_points:
                if v["eos"] == eos and abs(float(v["target_M_Msun"]) - mass) < 1.0e-6:
                    c1_v = float(v["c1"])
                    c14_v = float(v["c14"])
                    raw = float(spl_sig(math.log(c14_v), math.log(c1_v / c14_v))[0, 0])
                    pred_sig = math.exp(raw) if local_log else raw
                    pred_alp = float(spl_alp(math.log(c14_v)))
                    sig_true = float(v["sigma_A"])
                    alp_true = float(v["alpha_A"])
                    rows.append({
                        "eos": eos,
                        "target_M_Msun": mass,
                        "c1": c1_v,
                        "c14": c14_v,
                        "sigma_A_direct": sig_true,
                        "sigma_A_interp": pred_sig,
                        "sigma_A_rel_err": abs(pred_sig - sig_true) / abs(sig_true),
                        "alpha_A_direct": alp_true,
                        "alpha_A_interp": pred_alp,
                        "alpha_A_rel_err": abs(pred_alp - alp_true) / abs(alp_true),
                    })
    sig_errs = [r["sigma_A_rel_err"] for r in rows]
    alp_errs = [r["alpha_A_rel_err"] for r in rows]
    worst = max(rows, key=lambda r: r["sigma_A_rel_err"])
    return {
        "min_c14": min_c14,
        "used_log_sigma_spline": use_log,
        "n_heldout_points": len(rows),
        "sigma_A_rel_err_min": float(min(sig_errs)),
        "sigma_A_rel_err_max": float(max(sig_errs)),
        "alpha_A_rel_err_min": float(min(alp_errs)),
        "alpha_A_rel_err_max": float(max(alp_errs)),
        "worst_point": {
            "eos": worst["eos"],
            "target_M_Msun": worst["target_M_Msun"],
            "c1": worst["c1"],
            "c14": worst["c14"],
            "sigma_A_rel_err": worst["sigma_A_rel_err"],
        },
        "points": rows,
    }


def solve_apr4_audit_control(alphaY: float, hc_apr4_146: float) -> Dict[str, Any]:
    sys.path.insert(0, str(MOD06_DIR))
    import tal_sgr_bvp_core as bvp

    _, sg_ev = bvp.run_gate1_symbolic()
    _, sgr_ev = bvp.build_symbolic_sgr(sg_ev)
    ev_all = {**sg_ev, **sgr_ev}
    eos_apr = bvp.PiecewisePolytropeEOS.from_read2009("APR4")
    c1_aud, c14_aud = 8.2e-6, 4.0e-6
    c2_aud = c2_on_alpha2_slice(c14_aud)
    cp = bvp.Couplings(alphaY=alphaY, c1=c1_aud, c2=c2_aud, c14=c14_aud)
    bg = bvp.solve_phiinf_zero(eos_apr, hc_apr4_146, cp)
    bc = bvp.solve_boost_and_sigma2(
        bg, ev_all, rmax_mult=600.0, tol=1.0e-8, n_quad=800, method="collocation", return_sol=False
    )
    bs = bvp.solve_boost_and_sigma2(
        bg, ev_all, rmax_mult=600.0, tol=1.0e-9, n_quad=800, method="shooting", return_sol=False
    )
    sig_c = float(bc["sigma"])
    sig_s = float(bs["sigma"])
    rel_cs = abs(sig_c - sig_s) / max(abs(sig_s), 1.0e-30)
    ev_j1738 = eval_direct_pulsar_dipole(c1_aud, c14_aud, alphaY, sig_c, float(bg.alpha), J1738)
    return {
        "eos": "APR4",
        "target_M_Msun": 1.46,
        "M_Msun": float(bg.m0 / bvp.GM_SUN_KM),
        "hc": hc_apr4_146,
        "c1": c1_aud,
        "c14": c14_aud,
        "c2": c2_aud,
        "alpha_A": float(bg.alpha),
        "sigma_A": sig_c,
        "sigma_A_shooting": sig_s,
        "sigma_boost_colloc_shoot_rel_diff": rel_cs,
        "j1738": ev_j1738,
    }


G1_MASS_ERR_MAX = 1.0e-8
G1_CS_REL_DIFF_MAX = 1.0e-5
SENS_FIELDS = ["alpha_A", "sigma_A", "sigma2_on_shell", "beta_A", "kappa_A"]
GRID_MASSES = [1.46, 2.01]
GRID_C14 = [5.0e-7, 1.0e-6, 2.0e-6, 3.0e-6, 4.0e-6, 6.0e-6, 8.0e-6, 1.0e-5]
GRID_RATIOS = [1.02, 1.25, 1.6, 2.2, 3.2, 5.0, 8.0]
HELDOUT_COUPLINGS = [(7.0e-6, 3.5e-6), (9.0e-6, 2.5e-6)]
CONTROL_COUPLINGS = [(5.0e-6, 4.0e-6), (2.5e-6, 2.0e-6)]
SURV_COUPLING = (1.0e-5, 4.0e-6)
PULSAR_EVAL_FIELDS = [
    "c1", "c14", "c2", "alpha_A", "sigma_A", "s_A", "d2_S", "d2_EA", "d2_tot",
    "pdot_D_over_pdot_GR", "pdot_D_abs", "ratio_to_2sigma", "ratio_to_trunc95",
]
PULSAR_PASS_FIELDS = ["passes_2sigma", "passes_trunc95"]


def _is_number(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def _finite(x: Any) -> bool:
    return _is_number(x) and math.isfinite(float(x))


def _close_id(a: Any, b: float) -> bool:
    return _finite(a) and abs(float(a) - float(b)) <= 1.0e-12 * max(1.0, abs(float(b)))


DERIVED_NUMERIC_RTOL = 1.0e-12


def _exact_bool(a: Any, b: Any) -> bool:
    """Strict boolean equality: both operands must be bool and equal."""
    return isinstance(a, bool) and isinstance(b, bool) and a == b


def _exact_int(a: Any, b: Any) -> bool:
    """Strict integer equality: both operands must be non-bool int and equal."""
    return isinstance(a, int) and not isinstance(a, bool) and isinstance(b, int) and not isinstance(b, bool) and a == b


def _derived_numeric_close(a: Any, b: Any, rtol: float = DERIVED_NUMERIC_RTOL) -> bool:
    """Finite, purely relative comparator (rtol=1e-12, atol=0.0) for derived numeric JSON values.

    Booleans are checked first and compared strictly (bool != int). Non-finite
    numbers are rejected. Exact zero remains exact (0.0 vs nonzero is False).
    """
    if isinstance(a, bool) or isinstance(b, bool):
        return isinstance(a, bool) and isinstance(b, bool) and a == b
    if not (_finite(a) and _finite(b)):
        return False
    fa, fb = float(a), float(b)
    if fa == 0.0 or fb == 0.0:
        return fa == fb
    return abs(fa - fb) <= rtol * max(abs(fa), abs(fb))


def _nonfinite_paths(obj: Any, path: str = "") -> List[str]:
    bad: List[str] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            bad.extend(_nonfinite_paths(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            bad.extend(_nonfinite_paths(v, f"{path}[{i}]"))
    elif isinstance(obj, float) and not math.isfinite(obj):
        bad.append(path)
    elif isinstance(obj, str) and obj.strip().lower() in {"nan", "inf", "-inf", "+inf", "infinity", "-infinity"}:
        bad.append(path)
    return bad


def _cs_rel_diff(sig_c: Any, sig_s: Any) -> float:
    return abs(float(sig_c) - float(sig_s)) / max(abs(float(sig_s)), 1.0e-30)


def _check_raw_identity_sets(payload: Dict[str, Any], problems: List[str]) -> Dict[str, Any]:
    """Exact expected EOS / mass / coupling sets and uniqueness of every raw array."""
    grid = payload["direct_bvp_grid"]
    slices = grid["grid_slices"]
    vals = payload["heldout_validation"]["raw_points"]
    surv = payload["surviving_benchmark_20_stars_direct_bvp"]
    ctrl = payload["excluded_control_16_stars_direct_bvp"]

    if not all(_close_id(a, b) for a, b in zip(grid["c14_grid"], GRID_C14)) or len(grid["c14_grid"]) != len(GRID_C14):
        problems.append("direct_bvp_grid.c14_grid differs from the expected 8-point c14 grid")
    if not all(_close_id(a, b) for a, b in zip(grid["ratio_grid"], GRID_RATIOS)) or len(grid["ratio_grid"]) != len(GRID_RATIOS):
        problems.append("direct_bvp_grid.ratio_grid differs from the expected 7-point ratio grid")

    slice_ids = []
    n_rows = 0
    for s in slices:
        sid = (s["eos"], round(float(s["target_M_Msun"]), 2), float(s["c14"]))
        slice_ids.append(sid)
        ratios = [float(r["ratio"]) for r in s["rows"]]
        n_rows += len(ratios)
        if len(ratios) != len(GRID_RATIOS) or len(set(ratios)) != len(ratios) or not all(
            any(_close_id(r, e) for r in ratios) for e in GRID_RATIOS
        ):
            problems.append(f"slice {sid}: ratio rows are not exactly the 7 expected unique ratios")
        for r in s["rows"]:
            if not (_close_id(r["c14"], s["c14"]) and _close_id(float(r["c1"]) / float(r["c14"]), r["ratio"])):
                problems.append(f"slice {sid}: row coupling (c1, c14, ratio) inconsistent")
                break
    expected_slices = {(e, m, c) for e in EOS_ORDER for m in GRID_MASSES for c in GRID_C14}
    got_slices = {(e, m, round(c, 12)) for e, m, c in slice_ids}
    exp_slices_r = {(e, m, round(c, 12)) for e, m, c in expected_slices}
    if len(slices) != 64 or len(set(slice_ids)) != len(slice_ids) or got_slices != exp_slices_r:
        problems.append(
            f"grid_slices: n={len(slices)}, unique={len(set(slice_ids))}, expected 64 unique (EOS, mass, c14) slices"
        )

    val_ids = [(v["eos"], round(float(v["target_M_Msun"]), 2), float(v["c1"]), float(v["c14"])) for v in vals]
    exp_vals = {(e, m, c1, c14) for e in EOS_ORDER for m in GRID_MASSES for c1, c14 in HELDOUT_COUPLINGS}
    if len(vals) != 16 or len(set(val_ids)) != len(val_ids) or set(val_ids) != exp_vals:
        problems.append(f"held-out validation: n={len(vals)}, unique={len(set(val_ids))}, expected 16 unique points")

    surv_ids = [(s["eos"], round(float(s["target_M_Msun"]), 2)) for s in surv]
    exp_surv = {(e, m) for e in EOS_ORDER for m in BENCHMARK_MASSES}
    if (
        len(surv) != 20
        or len(set(surv_ids)) != len(surv_ids)
        or set(surv_ids) != exp_surv
        or not all(_close_id(s["c1"], SURV_COUPLING[0]) and _close_id(s["c14"], SURV_COUPLING[1]) for s in surv)
    ):
        problems.append(
            f"surviving_benchmark_stars: n={len(surv)}, unique={len(set(surv_ids))}, "
            "expected 20 unique (EOS, mass) stars at (1e-5, 4e-6)"
        )

    ctrl_ids = [(s["eos"], round(float(s["target_M_Msun"]), 2), float(s["c1"]), float(s["c14"])) for s in ctrl]
    exp_ctrl = {(e, m, c1, c14) for e in EOS_ORDER for m in GRID_MASSES for c1, c14 in CONTROL_COUPLINGS}
    if len(ctrl) != 16 or len(set(ctrl_ids)) != len(ctrl_ids) or set(ctrl_ids) != exp_ctrl:
        problems.append(f"excluded control stars: n={len(ctrl)}, unique={len(set(ctrl_ids))}, expected 16 unique stars")

    return {
        "n_slices": len(slices),
        "n_grid_rows": n_rows,
        "n_heldout_val": len(vals),
        "n_surviving_benchmark_stars": len(surv),
        "n_excluded_control_stars": len(ctrl),
    }


def _recompute_controls_from_raw(payload: Dict[str, Any], problems: List[str]) -> Dict[str, Any]:
    """Rebuild the 3 B01 controls from the raw star arrays with the leading scalar+EA dipole formula."""
    alphaY = float(payload["alphaY"])
    surv = payload["surviving_benchmark_20_stars_direct_bvp"]
    ctrl = payload["excluded_control_16_stars_direct_bvp"]
    stored = payload["b01_controls"]

    def find(arr: List[Dict[str, Any]], eos: str, mass: float, c1: float, c14: float) -> Dict[str, Any]:
        hits = [
            s for s in arr
            if s["eos"] == eos
            and abs(float(s["target_M_Msun"]) - mass) < 1.0e-6
            and _close_id(s["c1"], c1)
            and _close_id(s["c14"], c14)
        ]
        if len(hits) != 1:
            raise KeyError(f"expected exactly one raw star for {eos} M={mass} (c1={c1}, c14={c14}), found {len(hits)}")
        return hits[0]

    spec = [
        ("original_reference_5e-6_4e-6", 5.0e-6, 4.0e-6, ctrl),
        ("halved_counterexample_2p5e-6_2e-6", 2.5e-6, 2.0e-6, ctrl),
        ("new_surviving_benchmark_1e-5_4e-6", 1.0e-5, 4.0e-6, surv),
    ]
    recomputed: Dict[str, Dict[str, Dict[str, Dict[str, Any]]]] = {}
    n_field_mismatch = 0
    for key, c1, c14, arr in spec:
        recomputed[key] = {}
        blk = stored[key]
        if not (_close_id(blk["c1"], c1) and _close_id(blk["c14"], c14)):
            problems.append(f"{key}: stored control couplings differ from ({c1}, {c14})")
        if set(blk["by_eos"].keys()) != set(EOS_ORDER):
            problems.append(f"{key}: stored EOS set differs from {EOS_ORDER}")
        for eos in EOS_ORDER:
            s146 = find(arr, eos, 1.46, c1, c14)
            s201 = find(arr, eos, 2.01, c1, c14)
            ev17 = eval_direct_pulsar_dipole(c1, c14, alphaY, float(s146["sigma_A"]), float(s146["alpha_A"]), J1738)
            ev03 = eval_direct_pulsar_dipole(c1, c14, alphaY, float(s201["sigma_A"]), float(s201["alpha_A"]), J0348)
            recomputed[key][eos] = {"j1738": ev17, "j0348": ev03}
            row = blk["by_eos"][eos]
            for pname, ev, star in (("j1738", ev17, s146), ("j0348", ev03, s201)):
                st = row[pname]
                for f in PULSAR_EVAL_FIELDS:
                    if not _derived_numeric_close(st.get(f), ev[f]):
                        n_field_mismatch += 1
                        problems.append(f"{key}/{eos}/{pname}.{f}: stored {st.get(f)!r} != recomputed {ev[f]!r}")
                for f in PULSAR_PASS_FIELDS:
                    if not _exact_bool(st.get(f), ev[f]):
                        n_field_mismatch += 1
                        problems.append(f"{key}/{eos}/{pname}.{f}: stored {st.get(f)!r} != recomputed {ev[f]!r}")
            for fld, star in (
                ("sigma_A_1p46_colloc_shoot_rel_diff", s146),
                ("sigma_A_2p01_colloc_shoot_rel_diff", s201),
            ):
                if not _derived_numeric_close(row.get(fld), float(star["sigma_boost_colloc_shoot_rel_diff"])):
                    n_field_mismatch += 1
                    problems.append(f"{key}/{eos}/{fld}: stored value differs from raw star")
    return {"recomputed": recomputed, "n_field_mismatch": n_field_mismatch}


def _recompute_transfer_from_raw(payload: Dict[str, Any], problems: List[str]) -> Dict[str, Any]:
    """Rebuild the 20-star x 5-sensitivity transfer table from raw surviving stars and reference values."""
    transfer = payload["sensitivity_coupling_transfer_20_stars"]
    rows = transfer["per_star"]
    surv = payload["surviving_benchmark_20_stars_direct_bvp"]
    surv_map: Dict[Tuple[str, float], Dict[str, Any]] = {}
    for s in surv:
        surv_map[(s["eos"], round(float(s["target_M_Msun"]), 2))] = s

    ids = [(r["eos"], round(float(r["target_M_Msun"]), 2)) for r in rows]
    exp_ids = {(e, m) for e in EOS_ORDER for m in BENCHMARK_MASSES}
    unique_ok = len(rows) == 20 and len(set(ids)) == 20 and set(ids) == exp_ids
    if not unique_ok:
        problems.append(f"transfer table: n={len(rows)}, unique (EOS, mass)={len(set(ids))}, expected 20 unique stars")

    raw_finite = True
    for s in surv:
        for f in SENS_FIELDS:
            if not _finite(s.get(f)):
                raw_finite = False
                problems.append(f"raw surviving star {s.get('eos')} {s.get('target_M_Msun')}: {f}={s.get(f)!r} not finite")

    rebuilt: List[Dict[str, Any]] = []
    n_mismatch = 0
    for r in rows:
        k = (r["eos"], round(float(r["target_M_Msun"]), 2))
        if k not in surv_map:
            problems.append(f"transfer row {k}: no matching raw surviving star")
            continue
        if not (_close_id(r["ref_c1"], 5.0e-6) and _close_id(r["new_c1"], 1.0e-5) and _close_id(r["c14"], 4.0e-6)):
            n_mismatch += 1
            problems.append(f"transfer row {k}: coupling labels differ from reference/surviving points")
        entry: Dict[str, Any] = {"eos": k[0], "target_M_Msun": k[1]}
        for f in SENS_FIELDS:
            v_ref = r[f]["ref_5e-6_4e-6"]
            v_new_raw = surv_map[k].get(f)
            if not (_finite(v_ref) and _finite(v_new_raw)) or float(v_ref) == 0.0:
                n_mismatch += 1
                problems.append(f"transfer row {k}/{f}: non-finite or zero reference/raw value")
                continue
            v_ref = float(v_ref)
            v_new = float(v_new_raw)
            ratio = v_new / v_ref
            rel = abs(v_new - v_ref) / abs(v_ref)
            entry[f] = {"ref": v_ref, "new": v_new, "ratio": ratio, "rel_diff": rel}
            checks = {
                "new_1e-5_4e-6": v_new,
                "ratio_new_over_ref": ratio,
                "rel_diff": rel,
            }
            for fld, val in checks.items():
                if not _derived_numeric_close(r[f].get(fld), val):
                    n_mismatch += 1
                    problems.append(f"transfer row {k}/{f}.{fld}: stored {r[f].get(fld)!r} != recomputed {val!r}")
        rebuilt.append(entry)

    summary_mismatch = 0
    summary_recomputed: Dict[str, Any] = {}
    stored_summary = transfer["summary_by_sensitivity"]
    if len(rebuilt) == 20 and all(all(f in e for f in SENS_FIELDS) for e in rebuilt):
        for f in SENS_FIELDS:
            rels = [e[f]["rel_diff"] for e in rebuilt]
            rats = [e[f]["ratio"] for e in rebuilt]
            worst = max(rebuilt, key=lambda e: e[f]["rel_diff"])
            summ = {
                "rel_diff_min": float(min(rels)),
                "rel_diff_max": float(max(rels)),
                "ratio_min": float(min(rats)),
                "ratio_max": float(max(rats)),
                "worst_star": f"{worst['eos']} {worst['target_M_Msun']:.2f} Msun",
                "worst_ref": worst[f]["ref"],
                "worst_new": worst[f]["new"],
            }
            summary_recomputed[f] = summ
            st = stored_summary.get(f, {})
            for fld, val in summ.items():
                if isinstance(val, str):
                    ok = st.get(fld) == val
                else:
                    ok = _derived_numeric_close(st.get(fld), val)
                if not ok:
                    summary_mismatch += 1
                    problems.append(f"transfer summary {f}.{fld}: stored {st.get(fld)!r} != recomputed {val!r}")
    else:
        summary_mismatch += 1
        problems.append("transfer summary cannot be rebuilt from 20 valid rows")

    return {
        "unique_ok": unique_ok,
        "raw_finite": raw_finite,
        "n_unique_pairs": len(set(ids)),
        "n_row_mismatch": n_mismatch,
        "n_summary_mismatch": summary_mismatch,
        "summary_recomputed": summary_recomputed,
    }


def run_verification_gates(payload: Dict[str, Any]) -> Dict[str, Any]:
    """Recompute every diagnostic gate directly from the raw data arrays in payload.

    Raw arrays: direct_bvp_grid.grid_slices, heldout_validation.raw_points,
    surviving_benchmark_20_stars_direct_bvp, excluded_control_16_stars_direct_bvp.
    Stored summary fields, stored control ratios / passes_* booleans and stored
    transfer rows are only compared against these recomputations; they are never
    trusted on their own. No hardcoded passing checks.
    """
    alphaY = float(payload["alphaY"])
    grid_slices = payload["direct_bvp_grid"]["grid_slices"]
    ratio_grid = payload["direct_bvp_grid"]["ratio_grid"]
    val_points = payload["heldout_validation"]["raw_points"]
    surv_stars = payload["surviving_benchmark_20_stars_direct_bvp"]
    ctrl_stars = payload["excluded_control_16_stars_direct_bvp"]

    # ---------------- G1: raw grid / star accuracy, identities, finiteness ----------------
    g1_problems: List[str] = []
    counts = _check_raw_identity_sets(payload, g1_problems)
    nonfinite = []
    for label, arr in (
        ("grid_slices", grid_slices),
        ("validation_points", val_points),
        ("surviving_benchmark_stars", surv_stars),
        ("control_stars", ctrl_stars),
        ("audit_control", payload["audit_control_apr4_8p2e-6_4e-6"]),
    ):
        nonfinite.extend(_nonfinite_paths(arr, label))
    if not _finite(payload.get("alphaY")):
        nonfinite.append("alphaY")
    if nonfinite:
        g1_problems.append(f"{len(nonfinite)} non-finite raw numeric fields, e.g. {nonfinite[:5]}")

    mass_errs: List[float] = []
    cs_diffs: List[float] = []
    derived_mismatch = 0
    for s in grid_slices:
        me = abs(float(s["M_Msun"]) - float(s["target_M_Msun"]))
        mass_errs.append(me)
        if not _derived_numeric_close(s.get("mass_err"), me):
            derived_mismatch += 1
        for r in s["rows"]:
            cd = _cs_rel_diff(r["sigma_A"], r["sigma_A_shooting"])
            cs_diffs.append(cd)
            if not _derived_numeric_close(r.get("cs_rel_diff"), cd):
                derived_mismatch += 1
    for s in list(val_points) + list(surv_stars) + list(ctrl_stars):
        me = abs(float(s["M_Msun"]) - float(s["target_M_Msun"]))
        mass_errs.append(me)
        if not _derived_numeric_close(s.get("mass_err"), me):
            derived_mismatch += 1
        cd = _cs_rel_diff(s["sigma_A"], s["sigma_A_shooting"])
        cs_diffs.append(cd)
        if not _derived_numeric_close(s.get("sigma_boost_colloc_shoot_rel_diff"), cd):
            derived_mismatch += 1
    aud0 = payload["audit_control_apr4_8p2e-6_4e-6"]
    mass_errs.append(abs(float(aud0["M_Msun"]) - float(aud0["target_M_Msun"])))
    cs_diffs.append(_cs_rel_diff(aud0["sigma_A"], aud0["sigma_A_shooting"]))
    if not _derived_numeric_close(aud0.get("sigma_boost_colloc_shoot_rel_diff"), cs_diffs[-1]):
        derived_mismatch += 1

    finite_errs = [x for x in mass_errs if math.isfinite(x)]
    finite_cs = [x for x in cs_diffs if math.isfinite(x)]
    max_mass_err = max(finite_errs) if finite_errs else float("inf")
    max_cs = max(finite_cs) if finite_cs else float("inf")
    stored_max_mass = payload["direct_bvp_grid"].get("max_mass_err")
    stored_max_cs = payload["direct_bvp_grid"].get("max_colloc_shoot_rel_diff")
    grid_only_mass = max(abs(float(s["M_Msun"]) - float(s["target_M_Msun"])) for s in grid_slices)
    grid_only_cs = max(_cs_rel_diff(r["sigma_A"], r["sigma_A_shooting"]) for s in grid_slices for r in s["rows"])
    summary_agree = _derived_numeric_close(stored_max_mass, grid_only_mass) and _derived_numeric_close(stored_max_cs, grid_only_cs)
    if not summary_agree:
        g1_problems.append(
            f"stored summary maxima (mass {stored_max_mass!r}, cs {stored_max_cs!r}) != raw grid maxima "
            f"(mass {grid_only_mass!r}, cs {grid_only_cs!r})"
        )
    if derived_mismatch:
        g1_problems.append(f"{derived_mismatch} stored per-row mass_err / colloc-shoot fields differ from raw recomputation")
    g1_passed = bool(
        not g1_problems
        and len(finite_errs) == len(mass_errs)
        and len(finite_cs) == len(cs_diffs)
        and max_mass_err < G1_MASS_ERR_MAX
        and max_cs < G1_CS_REL_DIFF_MAX
    )

    # ---------------- G2: pole region and held-out validation (recomputed) ----------------
    g2_problems: List[str] = []
    val_all = evaluate_heldout_validation(grid_slices, ratio_grid, val_points, min_c14=0.0)
    val_smooth = evaluate_heldout_validation(grid_slices, ratio_grid, val_points, min_c14=SMOOTH_C14_MIN)
    nonpos_low = [
        (s["eos"], s["target_M_Msun"], s["c14"], r["ratio"], r["sigma_A"])
        for s in grid_slices
        for r in s["rows"]
        if float(r["sigma_A"]) <= 0.0
    ]
    nonpos_smooth = [x for x in nonpos_low if float(x[2]) >= SMOOTH_C14_MIN - 1.0e-15]
    hv = payload["heldout_validation"]
    for key, rec in (("full_grid_including_low_c14_pole", val_all), ("smooth_domain_c14_ge_2e-6", val_smooth)):
        st = hv.get(key, {})
        for f in (
            "sigma_A_rel_err_min", "sigma_A_rel_err_max", "alpha_A_rel_err_min", "alpha_A_rel_err_max",
        ):
            if not _derived_numeric_close(st.get(f), rec[f]):
                g2_problems.append(f"heldout_validation.{key}.{f}: stored {st.get(f)!r} != recomputed {rec[f]!r}")
        if not _exact_int(st.get("n_heldout_points"), rec["n_heldout_points"]):
            g2_problems.append(f"heldout_validation.{key}.n_heldout_points: stored {st.get('n_heldout_points')!r} != recomputed {rec['n_heldout_points']!r}")

    if len(hv.get("low_c14_nonpositive_sigma_rows", [])) != len(nonpos_low):
        g2_problems.append("heldout_validation.low_c14_nonpositive_sigma_rows count differs from raw grid")
    g2_passed = bool(
        not g2_problems
        and len(nonpos_low) > 0
        and len(nonpos_smooth) == 0
        and val_smooth["sigma_A_rel_err_max"] < 2.0e-3
        and val_smooth["alpha_A_rel_err_max"] < 1.0e-7
    )

    # ---------------- G3: three B01 controls rebuilt from raw stars ----------------
    g3_problems: List[str] = []
    ctrl_re = _recompute_controls_from_raw(payload, g3_problems)
    rc = ctrl_re["recomputed"]
    ref_key, hlv_key, srv_key = (
        "original_reference_5e-6_4e-6",
        "halved_counterexample_2p5e-6_2e-6",
        "new_surviving_benchmark_1e-5_4e-6",
    )
    ref_all_violate = all(
        (not rc[ref_key][e]["j1738"]["passes_2sigma"]) and (not rc[ref_key][e]["j1738"]["passes_trunc95"]) for e in EOS_ORDER
    )
    halved_all_violate = all(
        (not rc[hlv_key][e]["j1738"]["passes_2sigma"]) and (not rc[hlv_key][e]["j1738"]["passes_trunc95"]) for e in EOS_ORDER
    )
    halved_worse_than_ref = all(
        rc[hlv_key][e]["j1738"]["pdot_D_over_pdot_GR"] > rc[ref_key][e]["j1738"]["pdot_D_over_pdot_GR"] for e in EOS_ORDER
    )
    surv_all_pass = all(
        rc[srv_key][e]["j1738"]["passes_2sigma"]
        and rc[srv_key][e]["j1738"]["passes_trunc95"]
        and rc[srv_key][e]["j0348"]["passes_2sigma"]
        and rc[srv_key][e]["j0348"]["passes_trunc95"]
        for e in EOS_ORDER
    )
    # Raw surviving benchmark stars themselves must satisfy the J1738 & J0348 limits.
    raw_surv_limits_ok = True
    raw_surv_ratios: Dict[str, Dict[str, float]] = {}
    for eos in EOS_ORDER:
        s146 = [s for s in surv_stars if s["eos"] == eos and abs(float(s["target_M_Msun"]) - 1.46) < 1e-6]
        s201 = [s for s in surv_stars if s["eos"] == eos and abs(float(s["target_M_Msun"]) - 2.01) < 1e-6]
        if len(s146) != 1 or len(s201) != 1:
            raw_surv_limits_ok = False
            continue
        e17 = eval_direct_pulsar_dipole(
            float(s146[0]["c1"]), float(s146[0]["c14"]), alphaY, float(s146[0]["sigma_A"]), float(s146[0]["alpha_A"]), J1738
        )
        e03 = eval_direct_pulsar_dipole(
            float(s201[0]["c1"]), float(s201[0]["c14"]), alphaY, float(s201[0]["sigma_A"]), float(s201[0]["alpha_A"]), J0348
        )
        raw_surv_ratios[eos] = {"j1738": e17["pdot_D_over_pdot_GR"], "j0348": e03["pdot_D_over_pdot_GR"]}
        if not (
            e17["passes_2sigma"] and e17["passes_trunc95"] and e03["passes_2sigma"] and e03["passes_trunc95"]
            and _close_id(s146[0]["c1"], 1.0e-5) and _close_id(s201[0]["c1"], 1.0e-5)
        ):
            raw_surv_limits_ok = False
    if not raw_surv_limits_ok:
        g3_problems.append("raw surviving benchmark stars do not satisfy the J1738 & J0348 limits")
    g3_passed = bool(
        not g3_problems
        and ref_all_violate
        and halved_all_violate
        and halved_worse_than_ref
        and surv_all_pass
        and raw_surv_limits_ok
    )

    # ---------------- G4: APR4 audit control point (8.2e-6, 4.0e-6) ----------------
    g4_problems: List[str] = []
    aud = payload["audit_control_apr4_8p2e-6_4e-6"]
    if not (
        aud.get("eos") == "APR4"
        and _close_id(aud["target_M_Msun"], 1.46)
        and _close_id(aud["c1"], 8.2e-6)
        and _close_id(aud["c14"], 4.0e-6)
    ):
        g4_problems.append("audit control identity differs from APR4 1.46 Msun at (8.2e-6, 4.0e-6)")
    aud_re = eval_direct_pulsar_dipole(
        float(aud["c1"]), float(aud["c14"]), alphaY, float(aud["sigma_A"]), float(aud["alpha_A"]), J1738
    )
    aud_repro_err = abs(aud_re["pdot_D_over_pdot_GR"] - float(aud["j1738"]["pdot_D_over_pdot_GR"]))
    for f in PULSAR_EVAL_FIELDS:
        if not _derived_numeric_close(aud["j1738"].get(f), aud_re[f]):
            g4_problems.append(f"audit control j1738.{f}: stored {aud['j1738'].get(f)!r} != recomputed {aud_re[f]!r}")
    for f in PULSAR_PASS_FIELDS:
        if not _exact_bool(aud["j1738"].get(f), aud_re[f]):
            g4_problems.append(f"audit control j1738.{f}: stored {aud['j1738'].get(f)!r} != recomputed {aud_re[f]!r}")
    aud_passes = bool(
        not g4_problems
        and aud_re["passes_2sigma"]
        and aud_re["passes_trunc95"]
        and aud_repro_err < 1.0e-14
    )

    # ---------------- G5: 20-star x 5-sensitivity transfer rebuilt from raw stars ----------------
    g5_problems: List[str] = []
    tr = _recompute_transfer_from_raw(payload, g5_problems)
    g5_passed = bool(
        not g5_problems and tr["unique_ok"] and tr["raw_finite"] and tr["n_row_mismatch"] == 0 and tr["n_summary_mismatch"] == 0
    )

    def _short(lst: List[str]) -> List[str]:
        return lst[:12]

    gates = {
        "G1_grid_and_solver_accuracy": {
            "passed": g1_passed,
            **counts,
            "max_mass_err": max_mass_err,
            "max_colloc_shoot_rel_diff": max_cs,
            "stored_max_mass_err": stored_max_mass,
            "stored_max_colloc_shoot_rel_diff": stored_max_cs,
            "stored_summary_agrees_with_raw": summary_agree,
            "n_nonfinite_raw_fields": len(nonfinite),
            "recomputed_from": "raw grid_slices, validation raw_points, surviving_benchmark_stars, control_stars",
            "problems": _short(g1_problems),
        },
        "G2_pole_region_and_smooth_domain_validation": {
            "passed": g2_passed,
            "nonpositive_sigma_rows_low_c14": len(nonpos_low),
            "nonpositive_sigma_rows_smooth_domain": len(nonpos_smooth),
            "full_grid_sigma_rel_err_max": val_all["sigma_A_rel_err_max"],
            "smooth_domain_sigma_rel_err_min": val_smooth["sigma_A_rel_err_min"],
            "smooth_domain_sigma_rel_err_max": val_smooth["sigma_A_rel_err_max"],
            "problems": _short(g2_problems),
        },
        "G3_b01_three_controls": {
            "passed": g3_passed,
            "ref_5e-6_4e-6_all_violate_j1738": ref_all_violate,
            "halved_2p5e-6_2e-6_all_violate_j1738": halved_all_violate,
            "halved_strictly_worse_than_ref_on_all_eos": halved_worse_than_ref,
            "surviving_1e-5_4e-6_all_pass_j1738_and_j0348": surv_all_pass,
            "raw_surviving_stars_satisfy_j1738_and_j0348": raw_surv_limits_ok,
            "n_stored_control_fields_mismatching_raw": ctrl_re["n_field_mismatch"],
            "recomputed_surviving_ratios_from_raw": raw_surv_ratios,
            "recomputed_from": "raw excluded_control_16_stars and surviving_benchmark_20_stars (alpha_A, sigma_A, couplings)",
            "problems": _short(g3_problems),
        },
        "G4_apr4_audit_control_point": {
            "passed": aud_passes,
            "pdot_D_over_pdot_GR": aud_re["pdot_D_over_pdot_GR"],
            "repro_err": aud_repro_err,
            "problems": _short(g4_problems),
        },
        "G5_all_5_sensitivities_coupling_transfer": {
            "passed": g5_passed,
            "n_stars": len(payload["sensitivity_coupling_transfer_20_stars"]["per_star"]),
            "n_unique_eos_mass_pairs": tr["n_unique_pairs"],
            "raw_surviving_sensitivities_finite": tr["raw_finite"],
            "n_transfer_row_fields_mismatching_raw": tr["n_row_mismatch"],
            "n_summary_fields_mismatching_raw": tr["n_summary_mismatch"],
            "sensitivities_checked": SENS_FIELDS,
            "recomputed_rel_diff_max": {
                f: tr["summary_recomputed"][f]["rel_diff_max"] for f in SENS_FIELDS if f in tr["summary_recomputed"]
            },
            "problems": _short(g5_problems),
        },
    }
    all_passed = all(g["passed"] for g in gates.values())
    return {"all_passed": all_passed, "gates": gates}


def assemble_diagnostic(raw_grid_path: Path, out_path: Path) -> Dict[str, Any]:
    t0 = time.perf_counter()
    raw = json.loads(raw_grid_path.read_text(encoding="utf-8"))
    g02 = json.loads(MOD02_JSON.read_text(encoding="utf-8"))
    g06 = json.loads(MOD06_JSON.read_text(encoding="utf-8"))
    alphaY = float(raw["alphaY"])

    ref_map: Dict[Tuple[str, float], Dict[str, Any]] = {}
    for st in g02["gate_C_realistic_ns_grid_24_stars"]:
        ref_map[(st["eos"], round(float(st["target_M_Msun"]), 2))] = st
    for st in g06["high_mass_stars_bvp"]:
        ref_map[(st["eos"], round(float(st["target_M_Msun"]), 2))] = st

    # 1. Three B01 controls
    all_ctrl_stars = list(raw["excluded_benchmark_stars"]) + [
        s for s in raw["surviving_benchmark_stars"] if round(float(s["target_M_Msun"]), 2) in (1.46, 2.01)
    ]

    def build_control_block(c1: float, c14: float, label: str) -> Dict[str, Any]:
        by_eos: Dict[str, Any] = {}
        for eos in EOS_ORDER:
            s146 = [
                x for x in all_ctrl_stars
                if x["eos"] == eos and abs(float(x["target_M_Msun"]) - 1.46) < 1.0e-6
                and abs(float(x["c1"]) - c1) < 1.0e-12 and abs(float(x["c14"]) - c14) < 1.0e-12
            ][0]
            s201 = [
                x for x in all_ctrl_stars
                if x["eos"] == eos and abs(float(x["target_M_Msun"]) - 2.01) < 1.0e-6
                and abs(float(x["c1"]) - c1) < 1.0e-12 and abs(float(x["c14"]) - c14) < 1.0e-12
            ][0]
            by_eos[eos] = {
                "j1738": eval_direct_pulsar_dipole(c1, c14, alphaY, float(s146["sigma_A"]), float(s146["alpha_A"]), J1738),
                "j0348": eval_direct_pulsar_dipole(c1, c14, alphaY, float(s201["sigma_A"]), float(s201["alpha_A"]), J0348),
                "sigma_A_1p46_colloc_shoot_rel_diff": float(s146["sigma_boost_colloc_shoot_rel_diff"]),
                "sigma_A_2p01_colloc_shoot_rel_diff": float(s201["sigma_boost_colloc_shoot_rel_diff"]),
            }
        return {"label": label, "c1": c1, "c14": c14, "c2": c2_on_alpha2_slice(c14), "by_eos": by_eos}

    b01_controls = {
        "original_reference_5e-6_4e-6": build_control_block(5.0e-6, 4.0e-6, "Original reference benchmark (excluded by J1738)"),
        "halved_counterexample_2p5e-6_2e-6": build_control_block(2.5e-6, 2.0e-6, "Prior linear-scaling halved point (violates J1738 more strongly under direct BVP)"),
        "new_surviving_benchmark_1e-5_4e-6": build_control_block(1.0e-5, 4.0e-6, "New direct-BVP surviving benchmark (passes J1738 & J0348 on all 4 EOSs)"),
    }

    # 2. APR4 audit control point (8.2e-6, 4.0e-6)
    apr4_hc = float(ref_map[("APR4", 1.46)]["hc"])
    audit_ctrl = solve_apr4_audit_control(alphaY, apr4_hc)

    # 3. Held-out validation (full vs smooth c14 >= 2e-6)
    val_all = evaluate_heldout_validation(raw["grid_slices"], raw["ratio_grid"], raw["midgrid_validation"], min_c14=0.0)
    val_smooth = evaluate_heldout_validation(raw["grid_slices"], raw["ratio_grid"], raw["midgrid_validation"], min_c14=SMOOTH_C14_MIN)

    low_c14_pole_rows = [
        {
            "eos": s["eos"],
            "target_M_Msun": float(s["target_M_Msun"]),
            "c14": float(s["c14"]),
            "ratio": float(r["ratio"]),
            "c1": float(r["c1"]),
            "sigma_A": float(r["sigma_A"]),
        }
        for s in raw["grid_slices"]
        for r in s["rows"]
        if float(r["sigma_A"]) <= 0.0
    ]

    # 4. Separate coupling-transfer audit for all 5 sensitivities across 4 EOS x 5 masses
    sens_fields = ["alpha_A", "sigma_A", "sigma2_on_shell", "beta_A", "kappa_A"]
    per_star_transfer: List[Dict[str, Any]] = []
    summary_by_sens: Dict[str, Any] = {}
    for st in raw["surviving_benchmark_stars"]:
        k = (st["eos"], round(float(st["target_M_Msun"]), 2))
        ref = ref_map[k]
        entry: Dict[str, Any] = {
            "eos": k[0],
            "target_M_Msun": k[1],
            "ref_c1": 5.0e-6,
            "new_c1": 1.0e-5,
            "c14": 4.0e-6,
        }
        for f in sens_fields:
            v_ref = float(ref[f])
            v_new = float(st[f])
            entry[f] = {
                "ref_5e-6_4e-6": v_ref,
                "new_1e-5_4e-6": v_new,
                "ratio_new_over_ref": v_new / v_ref,
                "rel_diff": abs(v_new - v_ref) / abs(v_ref),
            }
        per_star_transfer.append(entry)

    for f in sens_fields:
        rels = [row[f]["rel_diff"] for row in per_star_transfer]
        rats = [row[f]["ratio_new_over_ref"] for row in per_star_transfer]
        worst_row = max(per_star_transfer, key=lambda r: r[f]["rel_diff"])
        summary_by_sens[f] = {
            "rel_diff_min": float(min(rels)),
            "rel_diff_max": float(max(rels)),
            "ratio_min": float(min(rats)),
            "ratio_max": float(max(rats)),
            "worst_star": f"{worst_row['eos']} {worst_row['target_M_Msun']:.2f} Msun",
            "worst_ref": worst_row[f]["ref_5e-6_4e-6"],
            "worst_new": worst_row[f]["new_1e-5_4e-6"],
        }

    payload: Dict[str, Any] = {
        "model": "TAL_B01_direct_BVP_coupling_dependence_diagnostic_2026-12-26",
        "license": LICENSE_LINE,
        "alphaY": alphaY,
        "smooth_interpolation_domain": {
            "c14_min": SMOOTH_C14_MIN,
            "c14_max": float(max(raw["c14_grid"])),
            "ratio_min": float(min(raw["ratio_grid"])),
            "ratio_max": float(max(raw["ratio_grid"])),
            "low_c14_pole_note": (
                "At c14 in [5e-7, 1e-6], sigma_A exhibits a physical pole / sign-flip "
                f"({len(low_c14_pole_rows)} non-positive rows across the 64-slice grid), "
                "which degrades global spline interpolation up to 14.95%. Restricting the "
                "smooth log-spline domain to c14 >= 2e-6 yields strictly positive sigma_A "
                "and held-out mid-grid relative errors of 2.91e-5 to 9.86e-4."
            ),
        },
        "b01_controls": b01_controls,
        "audit_control_apr4_8p2e-6_4e-6": audit_ctrl,
        "heldout_validation": {
            "strictly_excluded_from_fit": True,
            "full_grid_including_low_c14_pole": val_all,
            "smooth_domain_c14_ge_2e-6": val_smooth,
            "low_c14_nonpositive_sigma_rows": low_c14_pole_rows,
            "raw_points": raw["midgrid_validation"],
        },
        "sensitivity_coupling_transfer_20_stars": {
            "reference_point": {"c1": 5.0e-6, "c14": 4.0e-6, "alphaY": alphaY},
            "surviving_point": {"c1": 1.0e-5, "c14": 4.0e-6, "alphaY": alphaY},
            "summary_by_sensitivity": summary_by_sens,
            "per_star": per_star_transfer,
        },
        "direct_bvp_grid": {
            "c14_grid": raw["c14_grid"],
            "ratio_grid": raw["ratio_grid"],
            "max_mass_err": raw["max_mass_err"],
            "max_colloc_shoot_rel_diff": raw["max_colloc_shoot_rel_diff"],
            "grid_slices": raw["grid_slices"],
        },
        "surviving_benchmark_20_stars_direct_bvp": raw["surviving_benchmark_stars"],
        "excluded_control_16_stars_direct_bvp": raw["excluded_benchmark_stars"],
        "assembly_runtime_seconds": round(time.perf_counter() - t0, 3),
    }

    gate_out = run_verification_gates(payload)
    payload["all_passed"] = gate_out["all_passed"]
    payload["gates"] = gate_out["gates"]

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


def main() -> int:
    parser = argparse.ArgumentParser(description="TAL B01 Direct-BVP Diagnostic")
    parser.add_argument("--verify-json", action="store_true", help="Verify saved diagnostic JSON from scratch.")
    parser.add_argument("--assemble-from", type=Path, default=None, help="Assemble diagnostic JSON from raw BVP grid JSON.")
    parser.add_argument("--json-path", type=Path, default=DEFAULT_JSON, help="Diagnostic JSON path.")
    args = parser.parse_args()

    try:
        if args.assemble_from is not None:
            payload = assemble_diagnostic(args.assemble_from, args.json_path)
        else:
            payload = json.loads(args.json_path.read_text(encoding="utf-8"))
        ver = run_verification_gates(payload)
        for name, g in ver["gates"].items():
            print(f"{name}: passed={g['passed']}")
            for p in g.get("problems", [])[:10]:
                print(f"  PROBLEM: {p}")
        print(f"ALL_GATES_PASSED={ver['all_passed']}")
        return 0 if ver["all_passed"] else 1
    except Exception as exc:
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
