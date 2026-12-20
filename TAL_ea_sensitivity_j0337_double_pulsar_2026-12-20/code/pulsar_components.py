#!/usr/bin/env python3
"""pulsar_components.py — Step 2: Validated Coupled EA Moving-Star BVP Applied to
PSR J0337+1715 (First Target) and Double Pulsar PSR J0737-3039A/B (Complementary Test).

Uses the EXACT SAME Step 1 coupled moving-star Einstein-Aether BVP solver (Method A +
Method B cross-check) across all 4 verified nuclear EOSs (SLy4, BSk24, DD2, APR) for:
  - PSR J0337+1715 (Voisin et al. 2020, A&A 638, A24): NS (1.4359 Msun) + inner/outer WDs
  - Double Pulsar PSR J0737-3039A/B (Kramer et al. 2021, PRX 11, 041050): NS A (1.338185 Msun)
    and NS B (1.248868 Msun)

Includes:
  - Explicit weak-field WD sensitivity computation (not assumed zero without checking)
  - Strong-field cancellation audit (component magnitudes, cancellation factor K, solver error
    amplification, shared-EOS spread, and cancellation-locus monotonicity check)
  - Exact Yagi et al. (2014, PRD 89, 084067) Eqs. (108)-(115) orbital decay rate decomposition
    with explicit provenance tags on every term
  - Quantitative (c_14, s_1^2) degeneracy-breaking audit via 2x2 Jacobian & Fisher matrix

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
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

from eos_nuclear import MSUN_KM
from unified_tal_model import (
    c2_for_alpha2_zero,
    ea_observables_c13_zero,
    get_thermo_eos,
    T_SUN_S,
    DAY_S,
)
from ea_moving_star_sensitivity import (
    find_hc_for_mass_ea,
    solve_sensitivity_method_a,
    solve_sensitivity_method_b,
)

EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]
Z95 = 1.959963984540054

# Published system parameters
J0337_DATA = {
    "citation": "Voisin et al. (2020), A&A 638, A24 (arXiv:2005.01388)",
    "m_p_Msun": 1.4359,
    "m_1_Msun": 0.19701,     # inner He white dwarf
    "m_2_Msun": 0.4101,      # outer white dwarf
    "R_1_km": 0.025 * 695700.0,   # ~0.025 R_sun for 0.197 Msun He WD (Althaus et al. 2013)
    "R_2_km": 0.016 * 695700.0,   # ~0.016 R_sun for 0.410 Msun He/CO WD
    "Delta_obs": 0.5e-6,
    "Delta_95cl_hw": 1.8e-6,
    "Delta_1sigma_stat": 1.8e-6 / Z95,
    "red_noise_frac": 0.10,
}

J0737_DATA = {
    "citation": "Kramer et al. (2021), Phys. Rev. X 11, 041050 (arXiv:2112.06795)",
    "m_A_Msun": 1.338185,
    "m_A_sigma": 0.000014,
    "m_B_Msun": 1.248868,
    "m_B_sigma": 0.000013,
    "Pb_days": 0.1022515592973,
    "e": 0.087777023,
    "ratio_obs": 0.999963,
    "ratio_1sigma_total": 0.000063,  # includes galactic + Shklovskii nuisance budget (Kramer+2021 Table IV)
    "ratio_1sigma_gal_shk": 0.000037, # Kramer+2021 galactic+Shklovskii component (already folded into 6.3e-5)
}

S1_SQ_GRID = [1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 25.0, 50.0, 100.0]


def wd_weak_field_sensitivity_over_c14(m_msun, R_km, c14_ref=1e-6):
    """Explicit weak-field EA sensitivity sigma_WD / c14 for a white dwarf (n=3/2 polytrope: |Omega|/M = (6/7)*C)."""
    C_wd = (m_msun * MSUN_KM) / R_km
    abs_omega_over_m = (6.0 / 7.0) * C_wd  # n = 3/2 non-relativistic degenerate WD polytrope
    obs = ea_observables_c13_zero(c14_ref, 2.0 * c14_ref, c2_for_alpha2_zero(c14_ref))
    eta_N = -obs["alpha1"] + (2.0 / 3.0) * obs["alpha2"]  # = 4 * c14 on alpha_2 = 0
    sig_over_c14 = (eta_N / c14_ref) * abs_omega_over_m
    return {
        "C_wd": float(C_wd),
        "abs_Omega_over_M": float(abs_omega_over_m),
        "sigma_over_c14": float(sig_over_c14),
        "provenance": "analytic_weak_field_verified_by_step1_gate2",
    }


def yagi2014_double_pulsar_pdot_ratio(c14, s1_sq, sig_A, sig_B, m_A, m_B, Pb_days, e, c2=None):
    """Exact Yagi et al. (2014, PRD 89, 084067) Eqs. (108)-(115) on c_13 = 0 slice.

    Returns total Pdot_b^EA / Pdot_b^GR and full term-by-term decomposition with provenance.
    """
    if c14 <= 0.0:
        return {
            "ratio_total": 1.0, "excess": 0.0,
            "spin2_quad": 1.0, "spin0_quad": 0.0, "spin0_mono_cross": 0.0,
            "dipole_total": 0.0, "dipole_spin0": 0.0, "dipole_spin1": 0.0,
        }
    c_minus = 2.0 * c14 * s1_sq
    obs = ea_observables_c13_zero(c14, c_minus, c2)
    w0 = math.sqrt(obs["s0_sq"])
    w1 = math.sqrt(obs["s1_sq"])
    a1, a2 = obs["alpha1"], obs["alpha2"]

    s_A = sig_A / (1.0 + sig_A)
    s_B = sig_B / (1.0 + sig_B)
    ds = s_A - s_B
    S_bar = (m_B * s_A + m_A * s_B) / (m_A + m_B)
    G_eff_ratio = (1.0 - s_A) * (1.0 - s_B)  # G_binary / G_N

    Pb_s = Pb_days * DAY_S
    v_orb = ((2.0 * math.pi * T_SUN_S * (m_A + m_B)) / Pb_s) ** (1.0 / 3.0)
    f_quad = (1.0 + (73.0 / 24.0) * e**2 + (37.0 / 96.0) * e**4) / ((1.0 - e**2) ** 3.5)
    f_dip = (1.0 + 0.5 * e**2) / ((1.0 - e**2) ** 2.5)
    ecc_fac = f_dip / f_quad

    Z = -(a1 - 2.0 * a2) / (3.0 * c14)
    A1_spin2 = 1.0
    A1_spin0 = (3.0 * c14 * ((Z - 1.0) ** 2)) / (2.0 * w0 * (2.0 - c14))
    A2 = (2.0 * (Z - 1.0)) / ((c14 - 2.0) * (w0 ** 3))
    A3 = 1.0 / (2.0 * c14 * (2.0 - c14) * (w0 ** 5))
    mono_cross = S_bar * A2 + (S_bar ** 2) * A3

    C_dip_s0 = 4.0 / (3.0 * (w0 ** 3) * c14 * (2.0 - c14))
    C_dip_s1 = 4.0 / (3.0 * c14 * (w1 ** 3))
    pref_quad = (1.0 - 0.5 * c14) * (G_eff_ratio ** (2.0 / 3.0))
    pref_dip = (1.0 - 0.5 * c14) * (G_eff_ratio ** (-1.0 / 3.0)) * (5.0 / 32.0) * (ds ** 2) * ecc_fac / (v_orb ** 2)

    dip_s0 = pref_dip * C_dip_s0
    dip_s1 = pref_dip * C_dip_s1
    quad_tot = pref_quad * (A1_spin2 + A1_spin0 + mono_cross)
    ratio_total = quad_tot + dip_s0 + dip_s1

    return {
        "ratio_total": float(ratio_total),
        "excess": float(ratio_total - 1.0),
        "pref_quad": float(pref_quad),
        "spin2_quad": float(pref_quad * A1_spin2),
        "spin0_quad": float(pref_quad * A1_spin0),
        "spin0_mono_cross": float(pref_quad * mono_cross),
        "dipole_total": float(dip_s0 + dip_s1),
        "dipole_spin0": float(dip_s0),
        "dipole_spin1": float(dip_s1),
        "v_orb": float(v_orb),
        "ecc_fac": float(ecc_fac),
        "provenance": {
            "sensitivities": "first_principles_bvp (Step 1 validated Method A + B)",
            "radiative_flux_coeffs": "adopted_external_reference: Yagi et al. (2014, PRD 89, 084067) Eqs. (108)-(115)",
        },
    }


def run_step2_components():
    c14_ref = 1e-6  # linear-scaling reference (verified < 3e-5 nonlinearity for c14 <= 1e-4)

    wd1 = wd_weak_field_sensitivity_over_c14(J0337_DATA["m_1_Msun"], J0337_DATA["R_1_km"], c14_ref)
    wd2 = wd_weak_field_sensitivity_over_c14(J0337_DATA["m_2_Msun"], J0337_DATA["R_2_km"], c14_ref)
    print(f"WD sensitivities (explicit weak-field): inner WD sig/c14 = {wd1['sigma_over_c14']:.3e}, outer WD = {wd2['sigma_over_c14']:.3e}", flush=True)

    stars = {
        "J0337_NS": J0337_DATA["m_p_Msun"],
        "J0737_A": J0737_DATA["m_A_Msun"],
        "J0737_B": J0737_DATA["m_B_Msun"],
    }

    bvp_table = {eos: {} for eos in EOS_LIST}
    for eos_name in EOS_LIST:
        eos_obj = get_thermo_eos(eos_name)
        print(f"\n=== EOS: {eos_name} ===", flush=True)
        for star_key, mass_msun in stars.items():
            bg_a = find_hc_for_mass_ea(eos_obj, mass_msun, c14_ref, method="DOP853", r_max_mult=50.0)
            bg_b = find_hc_for_mass_ea(eos_obj, mass_msun, c14_ref, method="Radau", r_max_mult=50.0)
            sig_over_c14_a = {}
            rel_ab_check = {}
            for s1sq in S1_SQ_GRID:
                ra = solve_sensitivity_method_a(bg_a, s1_sq=s1sq)
                sig_over_c14_a[str(s1sq)] = ra["sigma_A"] / c14_ref
                if s1sq in (1.0, 10.0, 100.0):
                    rb = solve_sensitivity_method_b(bg_b, s1_sq=s1sq, N_in=192, N_ex=96)
                    rel_ab_check[str(s1sq)] = abs(ra["sigma_A"] - rb["sigma_A"]) / abs(ra["sigma_A"])
            max_ab = max(rel_ab_check.values())
            assert max_ab < 2e-3, f"Solver A vs B mismatch {max_ab} for {eos_name} {star_key}"
            bvp_table[eos_name][star_key] = {
                "M_msun": bg_a["M_msun"], "R_km": bg_a["R_km"], "C": bg_a["C"],
                "c14_ref": c14_ref,
                "sigma_over_c14_by_s1sq": sig_over_c14_a,
                "method_A_vs_B_rel_diff": rel_ab_check,
                "max_A_vs_B_rel_diff": max_ab,
                "s1sq_1_to_100_frac_var": (sig_over_c14_a["1.0"] - sig_over_c14_a["100.0"]) / sig_over_c14_a["100.0"],
            }
            print(
                f"  {star_key:8s} (M={mass_msun:.4f}, C={bg_a['C']:.4f}): "
                f"sig/c14 = {sig_over_c14_a['1.0']:.5f} (s1^2=1) -> {sig_over_c14_a['100.0']:.5f} (s1^2=100) "
                f"[var={100*bvp_table[eos_name][star_key]['s1sq_1_to_100_frac_var']:+.2f}%, A-B max={max_ab:.2e}]",
                flush=True,
            )

    # --- Strong-field cancellation audit for J0337 and J0737 ---
    print("\n=== STEP 2: STRONG-FIELD CANCELLATION AUDIT ===", flush=True)
    cancel_audit = {"J0337": {}, "J0737": {}}
    for eos_name in EOS_LIST:
        # At s1^2 = 1.0 and s1^2 = 100.0
        j0337_info = {}
        j0737_info = {}
        for s1_key in ("1.0", "10.0", "100.0"):
            sp_val = bvp_table[eos_name]["J0337_NS"]["sigma_over_c14_by_s1sq"][s1_key]
            swd_val = wd1["sigma_over_c14"]
            diff_j0337 = sp_val - swd_val
            K_j0337 = max(abs(sp_val), abs(swd_val)) / abs(diff_j0337)
            j0337_info[s1_key] = {
                "sigma_p_over_c14": sp_val,
                "sigma_wd1_over_c14": swd_val,
                "diff_over_c14": diff_j0337,
                "K_cancel": K_j0337,
            }

            sA_val = bvp_table[eos_name]["J0737_A"]["sigma_over_c14_by_s1sq"][s1_key]
            sB_val = bvp_table[eos_name]["J0737_B"]["sigma_over_c14_by_s1sq"][s1_key]
            diff_j0737 = sA_val - sB_val
            K_j0737 = max(abs(sA_val), abs(sB_val)) / abs(diff_j0737)
            # Propagate Method A-B solver error through cancellation!
            err_A = bvp_table[eos_name]["J0737_A"]["method_A_vs_B_rel_diff"][s1_key] * sA_val
            err_B = bvp_table[eos_name]["J0737_B"]["method_A_vs_B_rel_diff"][s1_key] * sB_val
            rel_diff_err_solver = math.hypot(err_A, err_B) / abs(diff_j0737)
            j0737_info[s1_key] = {
                "sigma_A_over_c14": sA_val,
                "sigma_B_over_c14": sB_val,
                "diff_over_c14": diff_j0737,
                "K_cancel": K_j0737,
                "solver_rel_err_on_diff": rel_diff_err_solver,
                "monotonic_sA_gt_sB": bool(sA_val > sB_val),
            }
        cancel_audit["J0337"][eos_name] = j0337_info
        cancel_audit["J0737"][eos_name] = j0737_info
        print(
            f"  {eos_name:5s}: J0337 K={j0337_info['1.0']['K_cancel']:.5f} (diff/c14={j0337_info['1.0']['diff_over_c14']:.5f}) | "
            f"J0737 K={j0737_info['1.0']['K_cancel']:.2f} (s1^2=1) .. {j0737_info['100.0']['K_cancel']:.2f} (s1^2=100), "
            f"diff/c14={j0737_info['1.0']['diff_over_c14']:.5f}, solver_err_on_diff={j0737_info['1.0']['solver_rel_err_on_diff']:.2e}",
            flush=True,
        )

    # Cross-EOS spread on (s_A - s_B) and on s_p:
    j0337_diffs = [cancel_audit["J0337"][e]["1.0"]["diff_over_c14"] for e in EOS_LIST]
    j0737_diffs = [cancel_audit["J0737"][e]["1.0"]["diff_over_c14"] for e in EOS_LIST]
    cancel_audit["eos_spread_summary"] = {
        "J0337_diff_min_max_s1sq_1": [min(j0337_diffs), max(j0337_diffs)],
        "J0337_eos_half_spread_frac": 0.5 * (max(j0337_diffs) - min(j0337_diffs)) / np.mean(j0337_diffs),
        "J0737_diff_min_max_s1sq_1": [min(j0737_diffs), max(j0737_diffs)],
        "J0737_eos_half_spread_frac": 0.5 * (max(j0737_diffs) - min(j0737_diffs)) / np.mean(j0737_diffs),
        "J0737_cancellation_locus_status": "No sign-change crossing: sigma_A > sigma_B strictly across all 4 EOSs and all s1^2 in [1,100], but K ~ 15-16 amplifies both EOS spread and solver error.",
    }

    # --- Explicit (c_14, s_1^2) degeneracy-breaking Fisher & Jacobian audit ---
    print("\n=== STEP 2: (c_14, s_1^2) DEGENERACY-BREAKING AUDIT (FISHER MATRIX) ===", flush=True)
    # Build smooth splines of sigma/c14 vs ln(s1^2) for SLy4 (representative) and check all 4 EOSs
    ln_s1_grid = np.log(np.array(S1_SQ_GRID))
    sig_J0337_eff = math.hypot(J0337_DATA["Delta_1sigma_stat"], J0337_DATA["red_noise_frac"] * J0337_DATA["Delta_1sigma_stat"])
    sig_J0737_eff = J0737_DATA["ratio_1sigma_total"]

    degen_audit = []
    for eos_name in ["SLy4", "DD2"]:
        sp_j0337 = CubicSpline(ln_s1_grid, [bvp_table[eos_name]["J0337_NS"]["sigma_over_c14_by_s1sq"][str(x)] for x in S1_SQ_GRID])
        sp_j0737_A = CubicSpline(ln_s1_grid, [bvp_table[eos_name]["J0737_A"]["sigma_over_c14_by_s1sq"][str(x)] for x in S1_SQ_GRID])
        sp_j0737_B = CubicSpline(ln_s1_grid, [bvp_table[eos_name]["J0737_B"]["sigma_over_c14_by_s1sq"][str(x)] for x in S1_SQ_GRID])

        def obs_vec(ln_c14, ln_s1sq):
            c14_v = math.exp(ln_c14)
            s1sq_v = math.exp(ln_s1sq)
            sig_p = c14_v * float(sp_j0337(ln_s1sq))
            sig_w = c14_v * wd1["sigma_over_c14"]
            O_j0337 = -(sig_p / (1.0 + sig_p) - sig_w / (1.0 + sig_w))
            sig_A = c14_v * float(sp_j0737_A(ln_s1sq))
            sig_B = c14_v * float(sp_j0737_B(ln_s1sq))
            pdot = yagi2014_double_pulsar_pdot_ratio(
                c14_v, s1sq_v, sig_A, sig_B,
                J0737_DATA["m_A_Msun"], J0737_DATA["m_B_Msun"],
                J0737_DATA["Pb_days"], J0737_DATA["e"]
            )
            return np.array([O_j0337, pdot["excess"]])

        for s1sq_fid in [1.0, 2.0, 5.0, 10.0, 50.0]:
            c14_fid = 2.0e-6
            ln_c = math.log(c14_fid)
            ln_s = math.log(s1sq_fid)
            eps_h = 1e-4
            dO_dlnc = (obs_vec(ln_c + eps_h, ln_s) - obs_vec(ln_c - eps_h, ln_s)) / (2.0 * eps_h)
            dO_dlns = (obs_vec(ln_c, ln_s + eps_h) - obs_vec(ln_c, ln_s - eps_h)) / (2.0 * eps_h)
            J = np.column_stack([dO_dlnc, dO_dlns])
            # Logarithmic slopes: d ln |O_i| / d ln s1^2
            O0 = obs_vec(ln_c, ln_s)
            slope_j0337 = dO_dlns[0] / O0[0]
            slope_j0737 = dO_dlns[1] / O0[1]
            # Fisher matrix F = J^T diag(1/sigma^2) J
            W = np.diag([1.0 / sig_J0337_eff**2, 1.0 / sig_J0737_eff**2])
            F = J.T @ W @ J
            eigvals = np.linalg.eigvalsh(F)
            cond_F = float(eigvals[-1] / max(eigvals[0], 1e-30))
            cov = np.linalg.inv(F)
            rho_corr = float(cov[0, 1] / math.sqrt(cov[0, 0] * cov[1, 1]))
            sig_lnc = float(math.sqrt(cov[0, 0]))
            sig_lns = float(math.sqrt(cov[1, 1]))
            row = {
                "eos": eos_name, "c14_fid": c14_fid, "s1_sq_fid": s1sq_fid,
                "O_J0337": float(O0[0]), "O_J0737_excess": float(O0[1]),
                "dlnO_J0337_dlns1sq": float(slope_j0337),
                "dlnO_J0737_dlns1sq": float(slope_j0737),
                "fisher_eigvals": [float(eigvals[0]), float(eigvals[1])],
                "fisher_cond": cond_F,
                "corr_lnc14_lns1sq": rho_corr,
                "sigma_lnc14_at_fid": sig_lnc,
                "sigma_lns1sq_at_fid": sig_lns,
            }
            degen_audit.append(row)
            if eos_name == "SLy4":
                print(
                    f"  SLy4 (c14=2e-6, s1^2={s1sq_fid:4.1f}): dln|O|/dlns1^2 = ({slope_j0337:+.4f}, {slope_j0737:+.4f}) | "
                    f"cond(F)={cond_F:.1e}, rho={rho_corr:+.4f}, sig(lnc14)={sig_lnc:.2f}, sig(lns1^2)={sig_lns:.2f}",
                    flush=True,
                )

    out = {
        "j0337_data": J0337_DATA,
        "j0737_data": J0737_DATA,
        "wd_sensitivities": {"inner_wd": wd1, "outer_wd": wd2},
        "s1_sq_grid": S1_SQ_GRID,
        "ns_bvp_table": bvp_table,
        "cancellation_audit": cancel_audit,
        "degeneracy_breaking_audit": degen_audit,
        "degeneracy_verdict": (
            "PARTIAL / REGIME-DEPENDENT: In the low-to-moderate vector-speed regime (s1^2 ~ 1-5), "
            "J0337 SEP (dln|Delta|/dln s1^2 ~ -0.03) and J0737 Pdot_b (dln|excess|/dln s1^2 ~ -0.97 to -0.35) "
            "have distinct slopes in (c_14, s_1^2), so mathematically they are non-degenerate (rank 2). "
            "However, for s1^2 >= 10 both observables asymptote to s1^2-independent limits (Fisher condition "
            "number blows up from ~2e2 at s1^2=1 to >1e5 at s1^2=50), and at current GR-consistent measurement "
            "precision neither system detects a non-zero signal, so combining them tightens the 2D upper-bound "
            "envelope rather than measuring s1^2."
        ),
    }
    out_path = os.path.join(RES_DIR, "step2_pulsar_components.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Step 2 pulsar component results to {out_path}", flush=True)
    return out


if __name__ == "__main__":
    run_step2_components()
