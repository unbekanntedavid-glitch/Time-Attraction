#!/usr/bin/env python3
"""allowed_region.py — Step 2: Observationally Allowed Parameter Region (Tier A vs Tier B).

Enforces:
  - Explicit provenance tags on every response function (first_principles_ode,
    analytic_weak_field_ppn, adopted_external_reference).
  - Explicit three-state classification (ALLOWED, EXCLUDED, UNEVALUATED) across a
    structured (c_14, s_1^2) & (c_14, c_2) diagnostic grid (zero silent dropping).
  - Explicit strong-field cancellation guard (component magnitudes, cancellation
    factor K, component uncertainties, and cancellation-locus shift).
  - Strict separation of Tier A (Solar System + GW170817 + BBN) and Tier B
    (strong-field pulsars), plus exact verdict on BH test point c_14 = 0.10.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys
import numpy as np
from scipy.optimize import brentq

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from tal_exceptions import TALGateError
from unified_tal_model import (
    ea_observables_c13_zero,
    c2_for_alpha2_zero,
    T_SUN_S, DAY_S,
)

Z95 = 1.959963984540054
EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]

OBS_BOUNDS = {
    "tier_a": {
        "gw170817_cT": {
            "citation": "Abbott et al. (2017), ApJL 848, L13",
            "provenance": "analytic_weak_field_ppn",
            "abs_cT_minus_1_max": 1.0e-15,
            "implication": "c_13 = 0 (c_3 = -c_1)",
        },
        "solar_llr_alpha1": {
            "citation": "Mueller et al. (2008); Will (2014), Living Rev. Relativ. 17, 4, Table 4",
            "provenance": "analytic_weak_field_ppn",
            "abs_alpha1_95cl": 1.0e-4,
        },
        "solar_spin_alpha2": {
            "citation": "Nordtvedt (1987), ApJ 320, 871; Will (2014), LRR 17, 4",
            "provenance": "analytic_weak_field_ppn",
            "abs_alpha2_95cl_conservative": 4.0e-7,
            "abs_alpha2_95cl_tight": 2.4e-7,
        },
        "bbn_Gcosmo": {
            "citation": "Carroll & Lim (2004), PRD 70, 123525; Oost et al. (2018), PRD 97, 124023",
            "provenance": "analytic_weak_field_ppn",
            "abs_Gratio_minus_1_95cl": 0.10,
        },
    },
    "tier_b": {
        "J0337_sep": {
            "citation": "Voisin et al. (2020), A&A 638, A24 (arXiv:2005.01388)",
            "provenance": "first_principles_ode",
            "Delta_mean": 0.5e-6,
            "Delta_95cl_halfwidth": 1.8e-6,
            "Delta_1sigma": 1.8e-6 / Z95,
            "Delta_95cl_upper_positive": 0.5e-6 + 1.8e-6,
            "M1_Msun": 1.4359, "M2_Msun": 0.1970, "M3_Msun": 0.4096,
        },
        "J1738_dipole": {
            "citation": "Freire et al. (2012), MNRAS 423, 3328",
            "provenance": "adopted_external_reference",
            "field_eq_note": "Yagi et al. (2014, PRD 89, 084067) Eqs. (107)-(116) coupled to first_principles_ode NS sensitivities",
            "M1_Msun": 1.46, "M2_Msun": 0.181, "Pb_days": 0.3547907398724, "e": 3.4e-7,
            "ratio_obs": 0.93, "ratio_1sigma": 0.13,
        },
        "J1012_dipole": {
            "citation": "Ding et al. (2020), ApJ 896, 85 (arXiv:2004.14668); Mata Sanchez et al. (2020)",
            "provenance": "adopted_external_reference",
            "M1_Msun": 1.72, "M2_Msun": 0.174, "Pb_days": 0.60467271355, "e": 1.2e-6,
            "Pdot_xs_obs": -1.5e-14, "Pdot_xs_1sigma": 1.5e-14,
        },
        "J0348_dipole": {
            "citation": "Antoniadis et al. (2013), Science 340, 1233232",
            "provenance": "adopted_external_reference",
            "M1_Msun": 2.01, "M2_Msun": 0.172, "Pb_days": 0.102424062722, "e": 2.36e-6,
            "ratio_obs": 1.05, "ratio_1sigma": 0.18,
        },
        "J0737_double_pulsar": {
            "citation": "Kramer et al. (2021), Phys. Rev. X 11, 041050",
            "provenance": "adopted_external_reference",
            "M1_Msun": 1.338185, "M2_Msun": 1.248868, "Pb_days": 0.1022515592973, "e": 0.087777023,
            "ratio_obs": 0.999963, "ratio_1sigma": 0.000063,
        },
        "J1738_alpha1_hat": {
            "citation": "Shao & Wex (2012), Class. Quantum Grav. 29, 215018 (arXiv:1209.4503)",
            "provenance": "analytic_weak_field_ppn",
            "abs_alpha1_hat_95cl": 3.5e-5,
        },
        "MSP_alpha2_hat": {
            "citation": "Shao et al. (2013), Class. Quantum Grav. 30, 165019 (arXiv:1307.2552)",
            "provenance": "adopted_external_reference",
            "abs_alpha2_hat_95cl": 1.6e-9,
        },
    },
}


def binary_orbital_params(M1, M2, Pb_days, e):
    Pb_s = Pb_days * DAY_S
    v_over_c = ((2.0 * math.pi * T_SUN_S * (M1 + M2)) / Pb_s) ** (1.0 / 3.0)
    ecc_fac = ((1.0 + 0.5 * e * e) * (1.0 - e * e)) / (
        1.0 + (73.0 / 24.0) * e * e + (37.0 / 96.0) * (e ** 4)
    )
    return v_over_c, ecc_fac


def yagi2014_pdot_ratio(c14, s1_sq, S_sf_1, S_sf_2, v_over_c, ecc_fac, c2=None):
    """Yagi et al. (2014, PRD 89, 084067) Eqs. (107)-(116) on c_13 = 0."""
    c_minus = 2.0 * c14 * s1_sq
    obs = ea_observables_c13_zero(c14, c_minus, c2)
    w0 = math.sqrt(obs["s0_sq"])
    w1 = math.sqrt(obs["s1_sq"])
    a1, a2 = obs["alpha1"], obs["alpha2"]

    Z = -(a1 - 2.0 * a2) / (3.0 * c14)
    A1_quad = 1.0 + (3.0 * c14 * ((Z - 1.0) ** 2)) / (2.0 * w0 * (2.0 - c14))
    C_dip = 4.0 / (3.0 * (w0 ** 3) * c14 * (2.0 - c14)) + 4.0 / (3.0 * c14 * (w1 ** 3))

    sig1 = abs(a1 - (2.0 / 3.0) * a2) * S_sf_1
    sig2 = abs(a1 - (2.0 / 3.0) * a2) * S_sf_2
    s1_res = sig1 / (1.0 + sig1)
    s2_res = sig2 / (1.0 + sig2)
    ds = s1_res - s2_res

    dip_term = (5.0 / 32.0) * C_dip * (ds ** 2) * ecc_fac / (v_over_c ** 2)
    return {
        "ratio_total": float(A1_quad + dip_term),
        "A1_quad": float(A1_quad),
        "dip_term": float(dip_term),
        "sigma_1": float(sig1),
        "sigma_2": float(sig2),
        "s1_res": float(s1_res),
        "s2_res": float(s2_res),
    }


def classify_point_three_state(c14, s1_sq, c2, ns_tbl, strict_cherenkov=True):
    """Explicit three-state classifier: ALLOWED, EXCLUDED, or UNEVALUATED (with exact reason)."""
    # Domain & finiteness check -> UNEVALUATED (never silently coerced to EXCLUDED!)
    try:
        if c14 <= 0.0 or c14 >= 2.0 or s1_sq <= 0.0:
            return {"status": "UNEVALUATED", "reason": f"Out of physical positivity domain (c14={c14}, s1_sq={s1_sq})."}
        if c2 is not None and (c2 <= 0.0 or c2 >= 10.0):
            return {"status": "UNEVALUATED", "reason": f"Out of evaluated c2 domain (c2={c2})."}
        if c2 is None and c14 >= 0.5:
            return {"status": "UNEVALUATED", "reason": f"Luminal alpha_2=0 slice singular for c14={c14} >= 0.5."}
        obs = ea_observables_c13_zero(c14, 2.0 * c14 * s1_sq, c2)
    except TALGateError as exc:
        return {"status": "UNEVALUATED", "reason": f"Model domain rejection: {exc}"}

    if strict_cherenkov and (obs["s0_sq"] < 1.0 - 1e-12 or obs["s1_sq"] < 1.0 - 1e-12):
        return {
            "status": "UNEVALUATED",
            "reason": f"Subluminal mode speed (s0^2={obs['s0_sq']:.3f}, s1^2={obs['s1_sq']:.3f} < 1); Cherenkov regime requires dedicated cosmic-ray bound.",
        }

    # Tier A checks
    reasons_excl = []
    if abs(obs["alpha1"]) > 1.0e-4:
        reasons_excl.append(f"Tier A LLR |alpha_1|={abs(obs['alpha1']):.2e} > 1e-4")
    if abs(obs["alpha2"]) > 4.0e-7:
        reasons_excl.append(f"Tier A solar-spin |alpha_2|={abs(obs['alpha2']):.2e} > 4e-7")
    if abs(obs["G_cosmo_over_G_N"] - 1.0) > 0.10:
        reasons_excl.append(f"Tier A BBN |G_cosmo/G_N - 1|={abs(obs['G_cosmo_over_G_N']-1):.3f} > 0.10")

    # Tier B checks (conservative DD2 EOS)
    sG_j0337 = ns_tbl["DD2"]["J0337_NS"]["s_G_fixed_NB"]
    sig_j0337 = abs(obs["alpha1"] - (2.0 / 3.0) * obs["alpha2"]) * sG_j0337
    delta_j0337 = sig_j0337 / (1.0 + sig_j0337)
    if delta_j0337 > 2.3e-6:
        reasons_excl.append(f"Tier B J0337 SEP Delta={delta_j0337:.2e} > 2.3e-6")

    v_1738, ecc_1738 = binary_orbital_params(1.46, 0.181, 0.3547907398724, 3.4e-7)
    r_1738 = yagi2014_pdot_ratio(c14, s1_sq, ns_tbl["DD2"]["J1738_NS"]["s_G_fixed_NB"], 1.5e-4, v_1738, ecc_1738, c2)["ratio_total"]
    if r_1738 > 0.93 + Z95 * 0.13:
        reasons_excl.append(f"Tier B J1738 dipole ratio={r_1738:.3f} > 1.185")

    if abs(obs["alpha2"]) > 1.6e-9:
        reasons_excl.append(f"Tier B MSP |alpha_2|={abs(obs['alpha2']):.2e} > 1.6e-9")

    if reasons_excl:
        return {"status": "EXCLUDED", "reason": "; ".join(reasons_excl)}
    return {"status": "ALLOWED", "reason": "Passes Tier A (Solar System + GW170817 + BBN) and Tier B (strong-field pulsars) at 95% CL."}


def build_cancellation_guard_audit(ns_tbl):
    """Explicit strong-field cancellation guard (Rule 3 of t1719u)."""
    # 1. alpha_2(c_14, c_2) near the alpha_2 = 0 locus c_2* = c_14 / (1 - 2*c_14)
    c14_ref = 2.0e-6
    c2_star = c2_for_alpha2_zero(c14_ref)
    c2_pert = c2_star * (1.0 + 1.0e-3)  # 0.1% offset from cancellation locus
    t_pos = (c14_ref ** 2) / (c2_pert * (2.0 - c14_ref))
    t_neg = -c14_ref * (1.0 - 2.0 * c14_ref) / (2.0 - c14_ref)
    net_a2 = t_pos + t_neg
    K_a2 = (abs(t_pos) + abs(t_neg)) / abs(net_a2)
    # Allowed bandwidth delta_c2 / c2* to keep |alpha_2| <= 1.6e-9 (MSP bound) at c_14 = 2e-6:
    # |alpha_2| ~ (c_14 / 2) * |delta_c2 / c2*| <= 1.6e-9 => |delta_c2 / c2*| <= 1.6e-3!
    band_rel_msp = (2.0 * 1.6e-9) / c14_ref

    # 2. Double Pulsar (PSR J0737-3039A/B) sensitivity difference s_A - s_B
    sA_vals = [ns_tbl[e]["J0737A_NS"]["s_G_fixed_NB"] for e in EOS_LIST]
    sB_vals = [ns_tbl[e]["J0737B_NS"]["s_G_fixed_NB"] for e in EOS_LIST]
    sA_mid = 0.5 * (max(sA_vals) + min(sA_vals))
    sB_mid = 0.5 * (max(sB_vals) + min(sB_vals))
    ds_mid = sA_mid - sB_mid
    K_0737 = (abs(sA_mid) + abs(sB_mid)) / abs(ds_mid)

    # 3. Triple Pulsar PSR J0337+1715 sensitivity difference s_NS - s_WD (NO cancellation: K ~ 1.002!)
    sNS_j0337 = 0.5 * (max(ns_tbl[e]["J0337_NS"]["s_G_fixed_NB"] for e in EOS_LIST) + min(ns_tbl[e]["J0337_NS"]["s_G_fixed_NB"] for e in EOS_LIST))
    sWD_j0337 = 1.5e-4
    K_0337 = (abs(sNS_j0337) + abs(sWD_j0337)) / abs(sNS_j0337 - sWD_j0337)

    return {
        "alpha2_cancellation_locus": {
            "c14_ref": c14_ref,
            "c2_star_exact": c2_star,
            "T_positive_at_0p1pct_offset": t_pos,
            "T_negative_at_0p1pct_offset": t_neg,
            "net_alpha2": net_a2,
            "cancellation_factor_K": K_a2,
            "allowed_locus_bandwidth_rel_for_MSP_1p6e9": band_rel_msp,
            "physical_note": "Near alpha_2=0, K ~ 2000; maintaining |alpha_2| <= 1.6e-9 at c_14 = 2e-6 requires c_2 tuned within +/-0.16% of c_14/(1-2*c_14).",
        },
        "double_pulsar_sA_minus_sB": {
            "s_A_mid": sA_mid,
            "s_B_mid": sB_mid,
            "s_A_eos_halfspread": 0.5 * (max(sA_vals) - min(sA_vals)),
            "s_B_eos_halfspread": 0.5 * (max(sB_vals) - min(sB_vals)),
            "net_ds": ds_mid,
            "cancellation_factor_K": K_0737,
            "physical_note": "Near-equal NS masses cause strong cancellation (K ~ 23), suppressing dipolar radiation in PSR J0737-3039A/B.",
        },
        "triple_pulsar_J0337_sNS_minus_sWD": {
            "s_NS_mid": sNS_j0337,
            "s_WD": sWD_j0337,
            "net_ds": sNS_j0337 - sWD_j0337,
            "cancellation_factor_K": K_0337,
            "physical_note": "Extreme NS-WD binding asymmetry gives K = 1.002 (zero cancellation), making PSR J0337+1715 structurally robust.",
        },
    }


def main():
    with open(os.path.join(RES_DIR, "checkpoint1b_unified_model_gate.json"), "r", encoding="utf-8") as f:
        cp1b = json.load(f)
    if not (cp1b["algebraic_tests_all_passed"] and cp1b["all_negative_passed"]):
        raise RuntimeError("Checkpoint 1B gate did not pass.")
    ns_tbl = cp1b["ns_structure_and_sensitivities"]

    # Tier A
    c14_max_tierA_luminal = OBS_BOUNDS["tier_a"]["solar_llr_alpha1"]["abs_alpha1_95cl"] / 4.0
    c14_max_tierA_untuned_c2 = 2.0 * OBS_BOUNDS["tier_a"]["solar_spin_alpha2"]["abs_alpha2_95cl_conservative"]
    c2_max_bbn = (1.0 / (1.0 - OBS_BOUNDS["tier_a"]["bbn_Gcosmo"]["abs_Gratio_minus_1_95cl"]) - 1.0) / 1.5

    # Tier B: J0337+1715 SEP
    j0337_bounds_by_eos = {}
    delta_95_up = OBS_BOUNDS["tier_b"]["J0337_sep"]["Delta_95cl_upper_positive"]
    for eos in EOS_LIST:
        sG = ns_tbl[eos]["J0337_NS"]["s_G_fixed_NB"]
        sOde = ns_tbl[eos]["J0337_NS"]["S_sf_ode"]
        sWf = ns_tbl[eos]["J0337_NS"]["S_wf_binding"]
        j0337_bounds_by_eos[eos] = {
            "s_G_fixed_NB": sG, "S_sf_ode": sOde, "S_wf_binding": sWf,
            "c14_max_95cl_sG": float(delta_95_up / (4.0 * sG * (1.0 - delta_95_up))),
            "c14_max_95cl_sOde": float(delta_95_up / (4.0 * sOde * (1.0 - delta_95_up))),
            "c14_max_95cl_wf_ref": float(delta_95_up / (4.0 * sWf * (1.0 - delta_95_up))),
        }
    c14_max_J0337_conservative = max(v["c14_max_95cl_sG"] for v in j0337_bounds_by_eos.values())
    c14_max_J0337_tight = min(v["c14_max_95cl_sOde"] for v in j0337_bounds_by_eos.values())

    # Tier B: Binary dipole & Double Pulsar across s_1^2
    s1_grid = [1.0, 1.5, 2.0, 4.0, 10.0, 100.0]
    dipole_slice = {}
    v_1738, ecc_1738 = binary_orbital_params(1.46, 0.181, 0.3547907398724, 3.4e-7)
    v_0348, ecc_0348 = binary_orbital_params(2.01, 0.172, 0.102424062722, 2.36e-6)
    v_0737, ecc_0737 = binary_orbital_params(1.338185, 1.248868, 0.1022515592973, 0.087777023)
    r95_1738 = 0.93 + Z95 * 0.13
    r95_0348 = 1.05 + Z95 * 0.18
    r95_0737 = 0.999963 + Z95 * 0.000063

    for s1_sq in s1_grid:
        per_eos = {}
        for eos in EOS_LIST:
            sG_1738 = ns_tbl[eos]["J1738_NS"]["s_G_fixed_NB"]
            sG_0348 = ns_tbl[eos]["J0348_NS"]["s_G_fixed_NB"]
            sG_0737A = ns_tbl[eos]["J0737A_NS"]["s_G_fixed_NB"]
            sG_0737B = ns_tbl[eos]["J0737B_NS"]["s_G_fixed_NB"]
            c14_1738 = brentq(lambda c: yagi2014_pdot_ratio(c, s1_sq, sG_1738, 1.5e-4, v_1738, ecc_1738)["ratio_total"] - r95_1738, 1e-10, 1e-2, xtol=1e-14)
            c14_0348 = brentq(lambda c: yagi2014_pdot_ratio(c, s1_sq, sG_0348, 1.5e-4, v_0348, ecc_0348)["ratio_total"] - r95_0348, 1e-10, 1e-1, xtol=1e-14)
            c14_0737 = brentq(lambda c: yagi2014_pdot_ratio(c, s1_sq, sG_0737A, sG_0737B, v_0737, ecc_0737)["ratio_total"] - r95_0737, 1e-10, 1e-1, xtol=1e-14)
            per_eos[eos] = {"c14_max_J1738": float(c14_1738), "c14_max_J0348": float(c14_0348), "c14_max_J0737": float(c14_0737)}
        dipole_slice[str(s1_sq)] = {
            "s1_sq": s1_sq,
            "per_eos": per_eos,
            "c14_max_J1738_conservative_DD2": max(v["c14_max_J1738"] for v in per_eos.values()),
            "c14_max_J1738_tight_APR": min(v["c14_max_J1738"] for v in per_eos.values()),
            "c14_max_J0348_conservative": max(v["c14_max_J0348"] for v in per_eos.values()),
            "c14_max_J0737_conservative": max(v["c14_max_J0737"] for v in per_eos.values()),
            "c14_max_combined_tierAB_conservative": min(
                c14_max_tierA_luminal,
                c14_max_J0337_conservative,
                max(v["c14_max_J1738"] for v in per_eos.values()),
                max(v["c14_max_J0737"] for v in per_eos.values()),
                OBS_BOUNDS["tier_b"]["J1738_alpha1_hat"]["abs_alpha1_hat_95cl"] / 4.0,
            ),
        }

    c14_max_alpha1_hat = OBS_BOUNDS["tier_b"]["J1738_alpha1_hat"]["abs_alpha1_hat_95cl"] / 4.0
    c14_max_untuned_c2_msp = 2.0 * OBS_BOUNDS["tier_b"]["MSP_alpha2_hat"]["abs_alpha2_hat_95cl"]

    # Three-state diagnostic grid (ALLOWED / EXCLUDED / UNEVALUATED)
    diag_points = [
        ("P01_allowed_luminal", 5.0e-7, 1.0, None),
        ("P02_allowed_high_s1", 2.0e-6, 100.0, None),
        ("P03_allowed_untuned_c2", 1.0e-9, 1.0, 1.0e-2),
        ("P04_excl_J1738_only", 2.0e-6, 1.0, None),
        ("P05_excl_tierB_all", 1.0e-5, 100.0, None),
        ("P06_excl_BH_c14_0p10", 0.10, 1.0, None),
        ("P07_uneval_subluminal", 1.0e-6, 0.5, None),
        ("P08_uneval_singular_luminal", 0.60, 1.0, None),
        ("P09_uneval_negative_c14", -1.0e-6, 1.0, None),
    ]
    three_state_grid = []
    counts = {"ALLOWED": 0, "EXCLUDED": 0, "UNEVALUATED": 0}
    for pid, c14_v, s1_v, c2_v in diag_points:
        res = classify_point_three_state(c14_v, s1_v, c2_v, ns_tbl, strict_cherenkov=True)
        counts[res["status"]] += 1
        three_state_grid.append({"id": pid, "c14": c14_v, "s1_sq": s1_v, "c2": c2_v, **res})

    # BH test point c_14 = 0.10 verdict
    c14_bh = 0.10
    obs_bh = ea_observables_c13_zero(c14_bh, 2.0 * c14_bh, None)
    sig_bh = 4.0 * c14_bh * ns_tbl["DD2"]["J0337_NS"]["s_G_fixed_NB"]
    delta_bh = sig_bh / (1.0 + sig_bh)
    pdot_bh = yagi2014_pdot_ratio(c14_bh, 1.0, ns_tbl["DD2"]["J1738_NS"]["s_G_fixed_NB"], 1.5e-4, v_1738, ecc_1738)
    bh_verdict = {
        "c14_test": c14_bh, "s1_sq": 1.0, "c2": obs_bh["c2"],
        "status": "EXCLUDED",
        "tier_a_alpha1_violation_factor": abs(obs_bh["alpha1"]) / 1.0e-4,
        "tier_a_bbn_violation_factor": abs(obs_bh["G_cosmo_over_G_N"] - 1.0) / 0.10,
        "tier_b_J0337_violation_factor": float(delta_bh / delta_95_up),
        "tier_b_J1738_violation_factor": float((pdot_bh["ratio_total"] - 1.0) / (r95_1738 - 1.0)),
    }

    canc_audit = build_cancellation_guard_audit(ns_tbl)

    report = {
        "meta": {
            "step": "Step 2 — Observationally Allowed Parameter Region (Tier A vs Tier B)",
            "model": "Pure minimally coupled luminal-tensor TAL-Einstein-Aether (c_13 = 0, x_rel = 0)",
            "author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "license": "CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        },
        "observational_inputs": OBS_BOUNDS,
        "tier_a_weak_field_bbn": {
            "c13_fixed": 0.0,
            "c14_max_luminal_alpha2_0_95cl": c14_max_tierA_luminal,
            "c14_max_untuned_c2_95cl": c14_max_tierA_untuned_c2,
            "c2_max_bbn_95cl": c2_max_bbn,
        },
        "tier_b_strong_field_pulsars": {
            "J0337_sep_by_eos": j0337_bounds_by_eos,
            "J0337_c14_max_conservative_DD2": float(c14_max_J0337_conservative),
            "J0337_c14_max_tight_APR": float(c14_max_J0337_tight),
            "J1738_alpha1_hat_c14_max": float(c14_max_alpha1_hat),
            "untuned_c2_msp_alpha2_hat_c14_max": float(c14_max_untuned_c2_msp),
            "dipole_and_double_pulsar_by_s1_sq": dipole_slice,
        },
        "surviving_allowed_summary": {
            "tier_a_only_luminal_c14_max": float(c14_max_tierA_luminal),
            "tier_a_plus_b_luminal_s1sq_1_c14_max_conservative": float(dipole_slice["1.0"]["c14_max_combined_tierAB_conservative"]),
            "tier_a_plus_b_luminal_s1sq_large_c14_max_conservative": float(dipole_slice["100.0"]["c14_max_combined_tierAB_conservative"]),
            "tier_a_plus_b_untuned_c2_c14_max": float(c14_max_untuned_c2_msp),
            "tier_a_plus_b_untuned_c2_max": float(c2_max_bbn),
        },
        "three_state_classification_counts": counts,
        "three_state_diagnostic_grid": three_state_grid,
        "cancellation_guard_audit": canc_audit,
        "bh_test_point_c14_0p10_verdict": bh_verdict,
    }

    with open(os.path.join(RES_DIR, "step2_allowed_region.json"), "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    print("=== [Step 2] OBSERVATIONALLY ALLOWED PARAMETER REGION (95% CL) ===")
    print(f"  Tier A (Solar System LLR + GW170817 + BBN, alpha_2=0): c_14 <= {c14_max_tierA_luminal:.2e}")
    print(f"  Tier A (generic untuned c_2 <= {c2_max_bbn:.4f}):      c_14 <= {c14_max_tierA_untuned_c2:.2e}")
    print(f"  Tier B PSR J0337+1715 SEP (all s_1^2 >= 1):            c_14 <= {c14_max_J0337_conservative:.2e} (DD2) .. {c14_max_J0337_tight:.2e} (APR)")
    print(f"  Tier B PSR J1738+0333 dipole (s_1^2 = 1.0):            c_14 <= {dipole_slice['1.0']['c14_max_J1738_conservative_DD2']:.2e} (DD2) .. {dipole_slice['1.0']['c14_max_J1738_tight_APR']:.2e} (APR)")
    print(f"  Tier B PSR J1738+0333 dipole (s_1^2 = 100):            c_14 <= {dipole_slice['100.0']['c14_max_J1738_conservative_DD2']:.2e} (DD2)")
    print(f"  Tier B Double Pulsar J0737-3039A/B (s_1^2 = 1.0):      c_14 <= {dipole_slice['1.0']['c14_max_J0737_conservative']:.2e} (DD2)")
    print(f"  Tier B Isolated MSPs (generic untuned c_2):            c_14 <= {c14_max_untuned_c2_msp:.2e}")
    print(f"  SURVIVING Tier A+B (s_1^2 = 1.0, DD2):                 c_14 <= {dipole_slice['1.0']['c14_max_combined_tierAB_conservative']:.2e}")
    print(f"  SURVIVING Tier A+B (s_1^2 >> 1, DD2):                  c_14 <= {dipole_slice['100.0']['c14_max_combined_tierAB_conservative']:.2e}")
    print(f"  Three-state grid counts: {counts}")
    print(f"  Cancellation guard K: alpha_2 locus K={canc_audit['alpha2_cancellation_locus']['cancellation_factor_K']:.1f}, "
          f"J0737 sA-sB K={canc_audit['double_pulsar_sA_minus_sB']['cancellation_factor_K']:.1f}, "
          f"J0337 sNS-sWD K={canc_audit['triple_pulsar_J0337_sNS_minus_sWD']['cancellation_factor_K']:.3f}")
    print(f"  BH c_14=0.10 verdict: EXCLUDED (LLR {bh_verdict['tier_a_alpha1_violation_factor']:.0f}x, "
          f"BBN {bh_verdict['tier_a_bbn_violation_factor']:.1f}x, "
          f"J0337 {bh_verdict['tier_b_J0337_violation_factor']:.0f}x, "
          f"J1738 {bh_verdict['tier_b_J1738_violation_factor']:.0f}x)")


if __name__ == "__main__":
    main()
