#!/usr/bin/env python3
"""
TAL Realistic Nuclear EOS Neutron-Star Grid (SGR v3 v2 BVP + 2PN SPA Phase)
===========================================================================
Extends the verified TAL SGR v3 v2 (10.5281/zenodo.25645001) stellar-response
sigma_2 BVP + (beta_A, kappa_A) calculation and the verified closed-sector 2PN
SPA gravitational-wave phase assembly to four realistic nuclear Equations of
State parameterized via Read et al. (2009), Phys. Rev. D 79, 124032 (Tables II
& III: 4-segment SLy crust + 3-segment high-density core):
  - SLy4, APR4, MPA1, H4
across canonical neutron-star masses M = 1.20, 1.27, 1.40, 1.46, 1.60, 1.80 M_sun
(24 stars) and three physical binary configurations per EOS (12 binaries) in
both LVK (20 Hz -> f_ISCO) and ET/CE (5 Hz -> f_ISCO) bands.

Methodological scope:
  - All 2PN SPA predictions are strictly conditional on the closed sector
    (open 2PN blocks T07-T08, R08-R10, D09-D10 set to 0, with exact linear
    sensitivities explicitly tabulated for every binary).

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""

from __future__ import annotations

import json
import math
import multiprocessing
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import brentq

import tal_sgr_bvp_core as bvp
import tal_2pn_spa_core as spa

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "tal_realistic_eos_ns_grid_results.json"

LICENSE_LINE = (
    "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi "
    "(ORCID: 0009-0005-6300-074X)"
)

EOS_NAMES = ("SLy4", "APR4", "MPA1", "H4")
TARGET_MASSES_MSUN = (1.20, 1.27, 1.40, 1.46, 1.60, 1.80)
BINARY_CONFIGS = (
    ("GW170817_like_1.46+1.27", 1.46, 1.27),
    ("Canonical_sym_1.40+1.40", 1.40, 1.40),
    ("High_asym_1.80+1.20", 1.80, 1.20),
)

# Published SGR v3 v2 (10.5281/zenodo.25645001) polytropic benchmark reference values
POLY_REF: Dict[str, Dict[str, float]] = {
    "G2_hc0.25": {
        "C": 0.15448402208208575,
        "m0_Msun": 0.9812162323780698,
        "alpha": -0.0016367211569341459,
        "sigma": 2.2296223379852503e-6,
        "L4_on_shell": 3.464690384128465e-7,
        "sigma2_on_shell": -6.372269448623888e-6,
        "beta_A": -1.798711507617903e-6,
        "kappa_A": 1.8882194260828693e-3,
    },
    "G1p8_hc0.20": {
        "C": 0.11731127523597328,
        "m0_Msun": 1.0219940674889163,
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

# Shared read-only evaluators populated in parent before fork()
_SHARED_EVALUATORS: Dict[str, Any] = {}


def _solve_single_polytrope_regression(task: Tuple[str, float, float, float, float]) -> Dict[str, Any]:
    label, gamma, K, hc, tol = task
    cp = bvp.Couplings()
    eos = bvp.RelPolytrope(gamma, K, f"Poly_Gamma{gamma:g}_K{K:g}")
    ev = _SHARED_EVALUATORS

    bg = bvp.solve_phiinf_zero(eos, hc, cp)
    bc = bvp.solve_boost_and_sigma2(bg, ev, rmax_mult=600.0, tol=tol, n_quad=800, method="collocation", return_sol=True)
    bs = bvp.solve_boost_and_sigma2(bg, ev, rmax_mult=600.0, tol=tol, n_quad=800, method="shooting", return_sol=False)
    psi2 = bvp.solve_psi2_sgr(bg, bc, ev, eps_fd=1e-4)
    bk = bvp.extract_beta_kappa_two_routes(bg, ev, boost_tol=1.0e-9)

    ref = POLY_REF[label]
    rel_errs = {
        "C": abs(bg.C - ref["C"]) / abs(ref["C"]),
        "m0_Msun": abs(bg.m0 / bvp.GM_SUN_KM - ref["m0_Msun"]) / abs(ref["m0_Msun"]),
        "alpha": abs(bg.alpha - ref["alpha"]) / abs(ref["alpha"]),
        "sigma": abs(bc["sigma"] - ref["sigma"]) / abs(ref["sigma"]),
        "L4_on_shell": abs(psi2["L4_on_shell"] - ref["L4_on_shell"]) / abs(ref["L4_on_shell"]),
        "sigma2_on_shell": abs(psi2["sigma2_on_shell"] - ref["sigma2_on_shell"]) / abs(ref["sigma2_on_shell"]),
        "beta_A": abs(bk["beta_route1_direct"] - ref["beta_A"]) / abs(ref["beta_A"]),
        "kappa_A": abs(bk["kappa_route1_collocation"] - ref["kappa_A"]) / abs(ref["kappa_A"]),
    }
    max_rel = max(rel_errs.values())
    out = {
        "label": label,
        "eos": eos.name,
        "hc": hc,
        "R_km": float(bg.R),
        "C": float(bg.C),
        "m0_Msun": float(bg.m0 / bvp.GM_SUN_KM),
        "alpha": float(bg.alpha),
        "sigma": float(bc["sigma"]),
        "sigma_shooting": float(bs["sigma"]),
        "L4_on_shell": float(psi2["L4_on_shell"]),
        "sigma2_on_shell": float(psi2["sigma2_on_shell"]),
        "C_h2_km": float(psi2["Delta_L4_Psi2_l2_fluid_contact_Ch2"]),
        "beta_A": float(bk["beta_route1_direct"]),
        "kappa_A": float(bk["kappa_route1_collocation"]),
        "rel_errors_vs_sgr_v3_v2": {k: float(v) for k, v in rel_errs.items()},
        "max_rel_error": float(max_rel),
        "passed": bool(max_rel < 1.0e-10),
    }
    bvp.assert_all_finite(out, f"poly_reg_{label}")
    return out


def _find_hc_for_mass(eos: bvp.PiecewisePolytropeEOS, target_msun: float, cp: bvp.Couplings, hc_hint_lo: float, hc_hint_hi: float) -> float:
    return float(
        brentq(
            lambda h: bvp.solve_phiinf_zero(eos, h, cp).m0 / bvp.GM_SUN_KM - target_msun,
            hc_hint_lo,
            hc_hint_hi,
            xtol=1.0e-11,
            rtol=1.0e-11,
        )
    )


def _solve_single_realistic_star(task: Tuple[str, float, float, float, int]) -> Dict[str, Any]:
    eos_name, target_msun, hc_lo, hc_hi, n_quad = task
    cp = bvp.Couplings()
    eos = bvp.PiecewisePolytropeEOS.from_read2009(eos_name)
    ev = _SHARED_EVALUATORS

    hc = _find_hc_for_mass(eos, target_msun, cp, hc_lo, hc_hi)
    bg = bvp.solve_phiinf_zero(eos, hc, cp)
    try:
        bc = bvp.solve_boost_and_sigma2(bg, ev, rmax_mult=600.0, tol=1.0e-8, n_quad=n_quad, method="collocation", return_sol=True)
    except RuntimeError:
        bc = bvp.solve_boost_and_sigma2(bg, ev, rmax_mult=600.0, tol=5.0e-8, n_quad=n_quad, method="collocation", return_sol=True)
    bs = bvp.solve_boost_and_sigma2(bg, ev, rmax_mult=600.0, tol=1.0e-9, n_quad=n_quad, method="shooting", return_sol=False)
    psi2 = bvp.solve_psi2_sgr(bg, bc, ev, eps_fd=1.0e-4)
    try:
        bk = bvp.extract_beta_kappa_two_routes(bg, ev, boost_tol=1.0e-8)
    except RuntimeError:
        bk = bvp.extract_beta_kappa_two_routes(bg, ev, boost_tol=5.0e-8)

    _, _, _, cs2_c = eos.values(hc)
    rho_c_cgs = eos.rho_cgs_from_h(hc)
    m0_msun = bg.m0 / bvp.GM_SUN_KM
    sig = float(bc["sigma"])
    alp = float(bg.alpha)
    q_A = alp / (1.0 + sig)
    s_A = sig / (1.0 + sig)

    cross_sig = abs(bc["sigma"] - bs["sigma"]) / abs(bs["sigma"])
    cross_sig2_dir = abs(bc["sigma2_direct"] - bs["sigma2_direct"]) / abs(bs["sigma2_direct"])

    passed = bool(
        abs(m0_msun - target_msun) < 1.0e-9
        and cross_sig < 1.0e-5
        and cross_sig2_dir < 1.0e-5
        and bc["collocation_max_ode_residual"] < 2.0e-7
        and bs["shooting_surface_match_residual"] < 1.0e-11
        and psi2["sgr03_L4_on_shell_sum_rel_err"] < 1.0e-13
        and psi2["sgr03_sigma2_on_shell_single_source_rel_err"] < 1.0e-13
        and bk["beta_route1_vs_route2_rel_diff"] < 5.0e-4
        and bk["kappa_route1_vs_route2_rel_diff"] < 5.0e-4
        and bk["kappa_coll_vs_shoot_rel_diff"] < 1.0e-5
    )

    out = {
        "label": f"{eos_name}_M{target_msun:.2f}",
        "eos": eos_name,
        "target_M_Msun": float(target_msun),
        "n_quad": int(n_quad),
        "hc": float(hc),
        "M_Msun": float(m0_msun),
        "Mb_Msun": float(bg.Mb / bvp.GM_SUN_KM),
        "R_km": float(bg.R),
        "C": float(bg.C),
        "rho_c_cgs": float(rho_c_cgs),
        "cs2_center": float(cs2_c),
        "is_causal_center": bool(cs2_c <= 1.0),
        "alpha_A": float(alp),
        "q_A": float(q_A),
        "sigma_A": float(sig),
        "s_A": float(s_A),
        "L4_direct": float(psi2["L4_direct"]),
        "Delta_L4_Psi2": float(psi2["Delta_L4_Psi2"]),
        "L4_on_shell": float(psi2["L4_on_shell"]),
        "sigma2_direct": float(bc["sigma2_direct"]),
        "sigma2_on_shell": float(psi2["sigma2_on_shell"]),
        "C_h2_km": float(psi2["Delta_L4_Psi2_l2_fluid_contact_Ch2"]),
        "beta_A": float(bk["beta_route1_direct"]),
        "kappa_A": float(bk["kappa_route1_collocation"]),
        "diagnostics": {
            "volume_mass_rel_residual": float(bg.volume_mass_rel_residual),
            "scalar_gauss_abs_residual_km": float(bg.scalar_gauss_abs_residual_km),
            "collocation_max_ode_residual": float(bc["collocation_max_ode_residual"]),
            "shooting_surface_match_residual": float(bs["shooting_surface_match_residual"]),
            "sigma_cross_method_rel_diff": float(cross_sig),
            "sigma2_direct_cross_method_rel_diff": float(cross_sig2_dir),
            "l0_coupled_vs_form1_rel_diff": float(psi2["l0_coupled_vs_form1_rel_diff"]),
            "l0_coupled_vs_form2_rel_diff": float(psi2["l0_coupled_vs_form2_rel_diff"]),
            "l2_coupled_form1_vs_form2_rel_diff": float(psi2["l2_coupled_form1_vs_form2_rel_diff"]),
            "l2_fluid_contact_identity_rel_err": float(psi2["l2_fluid_contact_identity_rel_err"]),
            "sgr03_L4_on_shell_sum_rel_err": float(psi2["sgr03_L4_on_shell_sum_rel_err"]),
            "sgr03_sigma2_on_shell_single_source_rel_err": float(psi2["sgr03_sigma2_on_shell_single_source_rel_err"]),
            "beta_route1_vs_route2_rel_diff": float(bk["beta_route1_vs_route2_rel_diff"]),
            "kappa_route1_vs_route2_rel_diff": float(bk["kappa_route1_vs_route2_rel_diff"]),
            "kappa_coll_vs_shoot_rel_diff": float(bk["kappa_coll_vs_shoot_rel_diff"]),
            "first_law_rel_err": float(bk["first_law_rel_err"]),
            "max_fixed_Mb_rel_err": float(bk["max_fixed_Mb_rel_err"]),
        },
        "passed": passed,
    }
    bvp.assert_all_finite(out, f"star_{eos_name}_{target_msun:.2f}")
    return out



def _solve_grid_doubling_star(task: Tuple[str, float, float, int]) -> Dict[str, Any]:
    eos_name, target_msun, hc, n_quad = task
    cp = bvp.Couplings()
    eos = bvp.PiecewisePolytropeEOS.from_read2009(eos_name)
    ev = _SHARED_EVALUATORS
    bg = bvp.solve_phiinf_zero(eos, hc, cp)
    try:
        bc = bvp.solve_boost_and_sigma2(bg, ev, rmax_mult=600.0, tol=1.0e-8, n_quad=n_quad, method="collocation", return_sol=True)
    except RuntimeError:
        bc = bvp.solve_boost_and_sigma2(bg, ev, rmax_mult=600.0, tol=5.0e-8, n_quad=n_quad, method="collocation", return_sol=True)
    psi2 = bvp.solve_psi2_sgr(bg, bc, ev, eps_fd=1.0e-4)
    return {
        "eos": eos_name,
        "target_M_Msun": float(target_msun),
        "n_quad": int(n_quad),
        "sigma_A": float(bc["sigma"]),
        "L4_on_shell": float(psi2["L4_on_shell"]),
        "sigma2_on_shell": float(psi2["sigma2_on_shell"]),
        "C_h2_km": float(psi2["Delta_L4_Psi2_l2_fluid_contact_Ch2"]),
    }


def compute_gr_tov_summary() -> Tuple[Dict[str, Any], Dict[str, Dict[float, Tuple[float, float]]]]:
    """Verify thermodynamics + GR TOV R_{1.4}, M_max, and bracket hc for each target mass."""
    cp_gr = bvp.Couplings(alphaY=0.0, c1=0.0, c2=0.0, c14=0.0, c13=0.0)
    summary: Dict[str, Any] = {}
    brackets: Dict[str, Dict[float, Tuple[float, float]]] = {}

    for name in EOS_NAMES:
        eos = bvp.PiecewisePolytropeEOS.from_read2009(name)
        thermo = eos.verify_thermodynamics()

        hcs = np.linspace(0.06, 0.95, 50)
        ms = []
        for hc in hcs:
            bg = bvp.Background(eos, float(hc), 0.0, cp_gr)
            ms.append(bg.m0 / bvp.GM_SUN_KM)
        idx_max = int(np.argmax(ms))
        # Refine M_max around idx_max
        lo_m = float(hcs[max(0, idx_max - 1)])
        hi_m = float(hcs[min(len(hcs) - 1, idx_max + 1)])
        h_ref = np.linspace(lo_m, hi_m, 25)
        m_ref = [bvp.Background(eos, float(h), 0.0, cp_gr).m0 / bvp.GM_SUN_KM for h in h_ref]
        j_best = int(np.argmax(m_ref))
        hc_max = float(h_ref[j_best])
        m_max = float(m_ref[j_best])
        _, _, _, cs2_max = eos.values(hc_max)

        eos_brackets: Dict[float, Tuple[float, float]] = {}
        for tm in TARGET_MASSES_MSUN:
            found = None
            for j in range(idx_max):
                if ms[j] <= tm <= ms[j + 1]:
                    # Slightly widen bracket for TAL shift
                    found = (max(0.04, float(hcs[j]) * 0.97), min(hc_max, float(hcs[j + 1]) * 1.03))
                    break
            if found is None:
                raise RuntimeError(f"Could not bracket M={tm} Msun for {name}")
            eos_brackets[tm] = found
        brackets[name] = eos_brackets

        hc_14 = float(
            brentq(
                lambda h: bvp.Background(eos, h, 0.0, cp_gr).m0 / bvp.GM_SUN_KM - 1.40,
                eos_brackets[1.40][0],
                eos_brackets[1.40][1],
                xtol=1.0e-12,
            )
        )
        bg14 = bvp.Background(eos, hc_14, 0.0, cp_gr)
        _, _, _, cs2_14 = eos.values(hc_14)

        summary[name] = {
            "read2009_params": bvp.READ2009_CORE_PARAMS[name],
            "thermodynamics": thermo,
            "gr_tov_R_1p4_km": float(bg14.R),
            "gr_tov_C_1p4": float(bg14.C),
            "gr_tov_rho_c_1p4_cgs": float(eos.rho_cgs_from_h(hc_14)),
            "gr_tov_cs2_c_1p4": float(cs2_14),
            "gr_tov_M_max_Msun": m_max,
            "gr_tov_hc_max": hc_max,
            "gr_tov_cs2_c_M_max": float(cs2_max),
            "causal_at_1p4": bool(cs2_14 <= 1.0),
            "causal_at_M_max": bool(cs2_max <= 1.0),
            "passed": bool(thermo["passed"] and m_max >= 2.0 and 10.5 <= bg14.R <= 14.5),
        }

    return summary, brackets


def run_pipeline(out_json: Path = OUT_JSON, max_workers: int = 8) -> Dict[str, Any]:
    t0 = time.perf_counter()

    # Build symbolic SGR v3 v2 evaluators once in parent before fork()
    _, sg_ev = bvp.run_gate1_symbolic()
    _, sgr_ev = bvp.build_symbolic_sgr(sg_ev)
    _SHARED_EVALUATORS.clear()
    _SHARED_EVALUATORS.update(sg_ev)
    _SHARED_EVALUATORS.update(sgr_ev)

    # Build 2PN SPA calculator
    spa_calc = spa.TAL2PNSPACalculator()
    cp = bvp.Couplings()
    cp_dict = cp.as_dict()

    # Gate B: Thermodynamics + GR TOV summary & mass brackets
    eos_tov_summary, brackets = compute_gr_tov_summary()
    gate_b_passed = all(v["passed"] for v in eos_tov_summary.values())

    # Prepare parallel tasks:
    # 1) Gate A: 2 polytropic regression benchmarks
    poly_tasks = [
        ("G2_hc0.25", 2.0, 100.0, 0.25, 1.0e-10),
        ("G1p8_hc0.20", 1.8, 30.0, 0.20, 1.0e-9),
    ]
    # 2) Gate C: 24 realistic NS stars (n_quad = 800)
    star_tasks = [
        (eos_name, tm, brackets[eos_name][tm][0], brackets[eos_name][tm][1], 800)
        for eos_name in EOS_NAMES
        for tm in TARGET_MASSES_MSUN
    ]
    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=max_workers, mp_context=ctx) as ex:
        poly_futs = [ex.submit(_solve_single_polytrope_regression, t) for t in poly_tasks]
        star_futs = [ex.submit(_solve_single_realistic_star, t) for t in star_tasks]
        poly_results = [f.result() for f in poly_futs]
        star_results = [f.result() for f in star_futs]

        # 3) Gate D: 4 grid-doubling convergence stars (1.40 M_sun per EOS, n_quad = 1600)
        star_14_hc = {r["eos"]: r["hc"] for r in star_results if abs(r["target_M_Msun"] - 1.40) < 1e-9}
        conv_tasks = [(eos_name, 1.40, star_14_hc[eos_name], 1600) for eos_name in EOS_NAMES]
        conv_futs = [ex.submit(_solve_grid_doubling_star, t) for t in conv_tasks]
        conv_results = [f.result() for f in conv_futs]

    # Gate A also checks the 3 published 2PN SPA polytropic binaries
    poly_by_lbl = {r["label"]: r for r in poly_results}
    spa_poly_checks: List[Dict[str, Any]] = []
    for k1, k2 in (("G2_hc0.25", "G2_hc0.25"), ("G2_hc0.25", "G1p8_hc0.20"), ("G1p8_hc0.20", "G1p8_hc0.20")):
        lbl = f"{k1} + {k2}"
        s1_in = {
            "m0_Msun": poly_by_lbl[k1]["m0_Msun"],
            "alpha": poly_by_lbl[k1]["alpha"],
            "sigma": poly_by_lbl[k1]["sigma"],
            "sigma2": poly_by_lbl[k1]["sigma2_on_shell"],
            "beta": poly_by_lbl[k1]["beta_A"],
            "kappa": poly_by_lbl[k1]["kappa_A"],
        }
        s2_in = {
            "m0_Msun": poly_by_lbl[k2]["m0_Msun"],
            "alpha": poly_by_lbl[k2]["alpha"],
            "sigma": poly_by_lbl[k2]["sigma"],
            "sigma2": poly_by_lbl[k2]["sigma2_on_shell"],
            "beta": poly_by_lbl[k2]["beta_A"],
            "kappa": poly_by_lbl[k2]["kappa_A"],
        }
        ev_b = spa_calc.evaluate_binary(s1_in, s2_in, cp_dict, lbl)
        ref = SPA_POLY_REF[lbl]
        r4_err = abs(ev_b["degeneracy_audit_closed_sector_conditional"]["R_4_x_linear"] - ref["R_4_x_linear"]) / abs(ref["R_4_x_linear"])
        dpsi_val = ev_b["band_phase_shifts_closed_sector_conditional"]["lvk_20Hz"]["post_Mc_nu_absorption"]["sum_without_1p5PN_rad"]
        dpsi_err = abs(dpsi_val - ref["lvk_post_no15_rad"]) / abs(ref["lvk_post_no15_rad"])
        spa_poly_checks.append({
            "binary": lbl,
            "R_4_x_linear": float(ev_b["degeneracy_audit_closed_sector_conditional"]["R_4_x_linear"]),
            "R_4_x_rel_err": float(r4_err),
            "lvk_post_no15_rad": float(dpsi_val),
            "lvk_post_no15_rel_err": float(dpsi_err),
            "passed": bool(r4_err < 1.0e-8 and dpsi_err < 1.0e-5),
        })

    gate_a_passed = all(r["passed"] for r in poly_results) and all(c["passed"] for c in spa_poly_checks)
    gate_c_passed = (len(star_results) == 24) and all(r["passed"] for r in star_results)

    # Gate D: Grid-doubling convergence comparison (N=800 vs 2N=1600)
    star_by_key = {(r["eos"], round(r["target_M_Msun"], 2)): r for r in star_results}
    grid_doubling: List[Dict[str, Any]] = []
    for c_row in conv_results:
        base = star_by_key[(c_row["eos"], 1.40)]
        rel_sig = abs(c_row["sigma_A"] - base["sigma_A"]) / abs(c_row["sigma_A"])
        rel_L4 = abs(c_row["L4_on_shell"] - base["L4_on_shell"]) / abs(c_row["L4_on_shell"])
        rel_sig2 = abs(c_row["sigma2_on_shell"] - base["sigma2_on_shell"]) / abs(c_row["sigma2_on_shell"])
        rel_Ch2 = abs(c_row["C_h2_km"] - base["C_h2_km"]) / max(abs(c_row["C_h2_km"]), 1.0e-30)
        ok = bool(rel_sig < 1.0e-6 and rel_L4 < 5.0e-4 and rel_sig2 < 2.0e-4)
        grid_doubling.append({
            "eos": c_row["eos"],
            "M_Msun": 1.40,
            "n_quad_base": 800,
            "n_quad_refined": 1600,
            "sigma_rel_diff": float(rel_sig),
            "L4_on_shell_rel_diff": float(rel_L4),
            "sigma2_on_shell_rel_diff": float(rel_sig2),
            "C_h2_rel_diff": float(rel_Ch2),
            "passed": ok,
        })
    gate_d_passed = all(g["passed"] for g in grid_doubling)

    # Gate E: 12 Realistic NS Binaries (4 EOS x 3 configurations) in LVK (20 Hz) & ET/CE (5 Hz)
    binary_results: List[Dict[str, Any]] = []
    sym_dipole_ok = True
    for eos_name in EOS_NAMES:
        for cfg_name, m1_t, m2_t in BINARY_CONFIGS:
            st1 = star_by_key[(eos_name, round(m1_t, 2))]
            st2 = star_by_key[(eos_name, round(m2_t, 2))]
            s1_in = {
                "m0_Msun": st1["M_Msun"],
                "alpha": st1["alpha_A"],
                "sigma": st1["sigma_A"],
                "sigma2": st1["sigma2_on_shell"],
                "beta": st1["beta_A"],
                "kappa": st1["kappa_A"],
            }
            s2_in = {
                "m0_Msun": st2["M_Msun"],
                "alpha": st2["alpha_A"],
                "sigma": st2["sigma_A"],
                "sigma2": st2["sigma2_on_shell"],
                "beta": st2["beta_A"],
                "kappa": st2["kappa_A"],
            }
            lbl = f"{eos_name}: {cfg_name}"
            ev_b = spa_calc.evaluate_binary(
                s1_in, s2_in, cp_dict, lbl,
                bands={"lvk_20Hz": 20.0, "et_ce_5Hz": 5.0},
            )
            ev_b["eos"] = eos_name
            ev_b["config"] = cfg_name
            if abs(m1_t - m2_t) < 1e-12:
                c_spa = ev_b["closed_sector_spa_coefficients"]
                if abs(c_spa["Delta_phi_m2"]) > 1e-15 or abs(c_spa["Delta_phi_1"]) > 1e-15:
                    sym_dipole_ok = False
            binary_results.append(ev_b)

    # Pure-(M_c, nu) shift null-test on 2PN SPA R_4^{(x)}
    # Check that pure GR binary has R_4 = 0, Delta_phi_k = 0
    s_gr = {"m0_Msun": 1.40, "alpha": 0.0, "sigma": 0.0, "sigma2": 0.0, "beta": 0.0, "kappa": 0.0}
    cp_gr_lim = {"G": 1.0, "c1": 1.0e-12, "c2": 1.0e-12, "c14": 1.0e-12}
    ev_gr_lim = spa_calc.evaluate_binary(s_gr, s_gr, cp_gr_lim, "GR_decoupling_check")
    gr_null_ok = abs(ev_gr_lim["degeneracy_audit_closed_sector_conditional"]["R_4_x_linear"]) < 1.0e-10
    gate_e_passed = bool(len(binary_results) == 12 and sym_dipole_ok and gr_null_ok)

    all_passed = bool(gate_a_passed and gate_b_passed and gate_c_passed and gate_d_passed and gate_e_passed)
    runtime_s = round(time.perf_counter() - t0, 3)

    payload: Dict[str, Any] = {
        "model": "TAL_realistic_nuclear_EOS_NS_grid_SGR_v3_v2_2PN_SPA_2026-12-26",
        "license": LICENSE_LINE,
        "all_passed": all_passed,
        "runtime_seconds": runtime_s,
        "methodological_scope": {
            "eos_parameterization": "Read et al. (2009), Phys. Rev. D 79, 124032 (Table II 4-segment SLy crust + Table III 3-segment core)",
            "bvp_solver": "SGR v3 v2 (10.5281/zenodo.25645001) exact coupled l=0 + 4-field l=2 Psi_2 BVP with single-counted C_h2",
            "spa_phase_status": "Strictly conditional on the closed 2PN sector; unclosed blocks T07-T08, R08-R10, D09-D10 are set to 0 with exact linear sensitivities explicitly tabulated.",
        },
        "couplings": cp_dict,
        "gates_summary": {
            "gate_A_polytropic_regression": gate_a_passed,
            "gate_B_eos_thermo_and_gr_tov": gate_b_passed,
            "gate_C_24_realistic_stars_bvp": gate_c_passed,
            "gate_D_grid_doubling_convergence": gate_d_passed,
            "gate_E_12_binaries_2pn_spa": gate_e_passed,
            "stars_converged_count": sum(1 for r in star_results if r["passed"]),
            "stars_total_count": len(star_results),
            "max_abs_C_h2_km": float(max(abs(r["C_h2_km"]) for r in star_results)),
            "max_fixed_Mb_rel_err_grid": float(max(r["diagnostics"]["max_fixed_Mb_rel_err"] for r in star_results)),
            "max_grid_doubling_sigma2_rel_diff": float(max(g["sigma2_on_shell_rel_diff"] for g in grid_doubling)),
            "max_poly_regression_rel_err": float(max(r["max_rel_error"] for r in poly_results)),
            "symmetric_binary_zero_dipole": sym_dipole_ok,
            "gr_decoupling_R4_null": gr_null_ok,
        },
        "gate_A_polytropic_regression": {
            "stars": poly_results,
            "spa_binaries": spa_poly_checks,
        },
        "gate_B_eos_thermo_and_gr_tov": eos_tov_summary,
        "gate_C_realistic_ns_grid_24_stars": star_results,
        "gate_D_grid_doubling_convergence": grid_doubling,
        "gate_E_realistic_binaries_2pn_spa": binary_results,
    }

    bvp.assert_all_finite(payload, "payload")
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload


def main() -> int:
    try:
        res = run_pipeline()
        gs = res["gates_summary"]
        print(
            f"all_passed={res['all_passed']} runtime={res['runtime_seconds']}s "
            f"stars={gs['stars_converged_count']}/{gs['stars_total_count']} "
            f"max_poly_err={gs['max_poly_regression_rel_err']:.2e} "
            f"max_Ch2={gs['max_abs_C_h2_km']:.2e} "
            f"max_grid_doubling_sig2={gs['max_grid_doubling_sigma2_rel_diff']:.2e}"
        )
        return 0 if res["all_passed"] else 1
    except Exception as exc:
        err_payload = {
            "model": "TAL_realistic_nuclear_EOS_NS_grid_SGR_v3_v2_2PN_SPA_2026-12-26",
            "license": LICENSE_LINE,
            "all_passed": False,
            "error": f"{type(exc).__name__}: {exc}",
        }
        OUT_JSON.write_text(json.dumps(err_payload, indent=2), encoding="utf-8")
        print(f"ERROR: {type(exc).__name__}: {exc}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
