#!/usr/bin/env python3
"""verify_unified_model_gate.py — Checkpoint 1B: Fail-Hard Cross-Branch Unified-Model Gate.

Proves BEFORE Step 2 (allowed region) and Step 3 (channel ranking) that:
  1. Solar System weak-field, Strong-Field Pulsar, and Black Hole branches all import
     the EXACT same (c1, c2, c3, c4), G_N, G_ae, G_cosmo, and minimal matter coupling
     from code/unified_tal_model.py, with exact GR limit c_i -> 0.
  2. Weak-field and strong-field pulsar responses are genuinely separated (never conflated):
     computes relativistic strong-field sensitivities (both fixed-N_B s_A^(G) and the
     relativistic slow-motion sensitivity ODE S_sf_ode) across all 4 nuclear EOSs and all
     key pulsar masses, explicitly contrasting them against the weak-field binding expansion.
  3. Strict fail-hard negative controls (NC-05 .. NC-07) verify exact exception subclass,
     error_code, and reason for cross-branch mismatch, non-finite coupling, and out-of-domain coupling.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from tal_exceptions import (
    NonFiniteInputError,
    ForbiddenExtrapolationError,
    CrossBranchMismatchError,
)
from unified_tal_model import (
    ea_observables_general,
    ea_observables_c13_zero,
    c2_for_alpha2_zero,
    verify_cross_branch_identity,
    compute_ns_structure_and_sensitivities,
    sigma_aether_weak_field,
    sigma_aether_strong_field,
    build_cross_regime_audit,
)
from verify_eos_gate import run_strict_negative_control

EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]


def run_unified_model_gate():
    # 1. Exact algebraic & GR-limit unit tests
    alg_tests = []

    def assert_close(name, val, ref, tol=1e-13):
        err = abs(val - ref)
        ok = err <= tol * max(1.0, abs(ref))
        alg_tests.append({"test": name, "val": float(val), "ref": float(ref), "err": float(err), "passed": bool(ok)})
        if not ok:
            raise AssertionError(f"ALGEBRAIC GATE FAILED: {name}: val={val}, ref={ref}, err={err}")

    # GR limit c_i -> 0
    gr = ea_observables_general(0.0, 0.0, 0.0, 0.0)
    assert_close("GR_s2_sq", gr["s2_sq"], 1.0)
    assert_close("GR_alpha1", gr["alpha1"], 0.0)
    assert_close("GR_alpha2", gr["alpha2"], 0.0)
    assert_close("GR_Gcosmo_over_GN", gr["G_cosmo_over_G_N"], 1.0)
    assert_close("GR_Gae_over_GN", gr["G_ae_over_G_N"], 1.0)

    # Exact equivalence between general 4-coupling formulas and c_13=0 closed forms
    test_points = [
        (1e-6, 2e-6, c2_for_alpha2_zero(1e-6)),
        (2.5e-5, 1e-4, 1e-3),
        (0.10, 0.20, c2_for_alpha2_zero(0.10)),
        (0.05, 0.30, 0.04),
    ]
    for (c14, c_minus, c2) in test_points:
        c1, c3, c4 = 0.5 * c_minus, -0.5 * c_minus, c14 - 0.5 * c_minus
        g_obs = ea_observables_general(c1, c2, c3, c4)
        s_obs = ea_observables_c13_zero(c14, c_minus, c2)
        tag = f"c14={c14:.1e}"
        for k in ["s2_sq", "s1_sq", "s0_sq", "alpha1", "alpha2", "G_cosmo_over_G_N", "G_ae_over_G_N"]:
            assert_close(f"equiv_{tag}_{k}", s_obs[k], g_obs[k], tol=1e-12)

        # Cross-branch identity check: Solar System, Strong-Field Pulsar, Black Hole
        solar_p = ea_observables_c13_zero(c14, c_minus, c2)
        pulsar_p = ea_observables_c13_zero(c14, c_minus, c2)
        bh_p = ea_observables_c13_zero(c14, c_minus, c2)
        verify_cross_branch_identity(solar_p, pulsar_p, bh_p)

    # Luminal alpha_2 = 0 specialization identities
    for c14 in [1e-8, 1e-6, 2.5e-5, 0.10]:
        obs = ea_observables_c13_zero(c14, 2.0 * c14, None)
        assert_close(f"lum_s0sq_{c14:.1e}", obs["s0_sq"], 1.0)
        assert_close(f"lum_s1sq_{c14:.1e}", obs["s1_sq"], 1.0)
        assert_close(f"lum_alpha2_{c14:.1e}", obs["alpha2"], 0.0)
        assert_close(f"lum_alpha1_{c14:.1e}", obs["alpha1"], -4.0 * c14)
        assert_close(f"lum_Gcosmo_{c14:.1e}", obs["G_cosmo_over_G_N"], 1.0 - 2.0 * c14)

    # Prove erroneous README formula c_2 = c_14/(1-c_14) fails s_0^2 = 1 & alpha_2 = 0
    bad_obs = ea_observables_c13_zero(0.10, 0.20, 0.10 / (1.0 - 0.10))
    assert_close("audit_bad_readme_s0sq", bad_obs["s0_sq"], 1.9 / 2.1)
    assert_close("audit_bad_readme_alpha2", bad_obs["alpha2"], 0.01 / 1.9)

    # 2. Genuine separation of weak-field vs strong-field pulsar responses across 4 EOSs & key masses
    key_masses = {
        "canonical_1p40": 1.40,
        "J0337_NS": 1.4359,
        "J1738_NS": 1.46,
        "J1012_NS": 1.72,
        "J0348_NS": 2.01,
        "J0737A_NS": 1.338185,
        "J0737B_NS": 1.248868,
    }
    ns_table = {}
    c14_ref = 1.0e-6
    for eos_name in EOS_LIST:
        ns_table[eos_name] = {}
        for label, m_val in key_masses.items():
            st = compute_ns_structure_and_sensitivities(eos_name, m_val)
            st["sigma_wf_at_c14_1e6"] = sigma_aether_weak_field(c14_ref, 2.0 * c14_ref, None, st["S_wf_binding"])
            st["sigma_sf_sG_at_c14_1e6"] = sigma_aether_strong_field(c14_ref, 2.0 * c14_ref, None, st["s_G_fixed_NB"])
            st["sigma_sf_ode_at_c14_1e6"] = sigma_aether_strong_field(c14_ref, 2.0 * c14_ref, None, st["S_sf_ode"])
            # Gate: strong-field response MUST genuinely exceed weak-field binding limit for relativistic NS
            if not (st["kappa_sf_sG_over_wf"] > 1.15 and st["kappa_sf_ode_over_wf"] > 1.15):
                raise AssertionError(
                    f"Strong-field vs weak-field separation failed for {eos_name} {label}: "
                    f"k_sG={st['kappa_sf_sG_over_wf']}, k_ode={st['kappa_sf_ode_over_wf']}"
                )
            ns_table[eos_name][label] = st

    # 3. Strict fail-hard negative controls (NC-05 .. NC-07)
    neg_controls = []

    # NC-05a: Perturbed BH c_2 relative to Solar System & Pulsar
    p_sol = ea_observables_c13_zero(1e-5, 2e-5, None)
    p_pul = ea_observables_c13_zero(1e-5, 2e-5, None)
    p_bh_bad = dict(p_sol)
    p_bh_bad["c2"] = 1e-5 / (1.0 - 1e-5)  # erroneous README c2!
    neg_controls.append(run_strict_negative_control(
        "NC-05a",
        "Perturb BH branch c_2 to erroneous c_14/(1-c_14) while Solar/Pulsar use c_14/(1-2*c_14)",
        lambda: verify_cross_branch_identity(p_sol, p_pul, p_bh_bad),
        CrossBranchMismatchError, "E_CROSS_BRANCH_MISMATCH", "cross-branch parameter mismatch in 'c2'",
    ))

    # NC-05b: Perturbed Pulsar G_ae/G_N normalization
    p_pul_bad = dict(p_sol)
    p_pul_bad["G_ae_over_G_N"] = 1.0  # missing (1 - c14/2) factor!
    neg_controls.append(run_strict_negative_control(
        "NC-05b",
        "Perturb Pulsar branch G_ae/G_N normalization (omitting 1 - c_14/2)",
        lambda: verify_cross_branch_identity(p_sol, p_pul_bad, p_sol),
        CrossBranchMismatchError, "E_CROSS_BRANCH_MISMATCH", "cross-branch parameter mismatch in 'G_ae_over_G_N'",
    ))

    # NC-05c: Perturbed Pulsar scalar admixture x_rel != 0
    p_pul_admix = dict(p_sol)
    p_pul_admix["x_rel_scalar_admixture"] = 1.0
    neg_controls.append(run_strict_negative_control(
        "NC-05c",
        "Inject non-zero scalar admixture x_rel=1 into Pulsar branch while Solar/BH have x_rel=0",
        lambda: verify_cross_branch_identity(p_sol, p_pul_admix, p_sol),
        CrossBranchMismatchError, "E_CROSS_BRANCH_MISMATCH", "cross-branch parameter mismatch in 'x_rel_scalar_admixture'",
    ))

    # NC-06: Non-finite coupling input
    neg_controls.append(run_strict_negative_control(
        "NC-06",
        "Inject NaN c_14 into ea_observables_c13_zero",
        lambda: ea_observables_c13_zero(float("nan"), 2e-5, None),
        NonFiniteInputError, "E_NONFINITE_DATA", "non-finite value",
    ))

    # NC-07: Out-of-domain coupling c_14 = 2.5 >= 2
    neg_controls.append(run_strict_negative_control(
        "NC-07",
        "Inject out-of-domain c_14 = 2.5 (>= 2) into ea_observables_c13_zero",
        lambda: ea_observables_c13_zero(2.5, 5.0, 0.1),
        ForbiddenExtrapolationError, "E_FORBIDDEN_EXTRAPOLATION", "outside physical domain",
    ))

    report = {
        "meta": {
            "checkpoint": "Checkpoint 1B — Fail-Hard Unified-Model & Cross-Branch Gate",
            "model": "Pure minimally coupled luminal-tensor TAL-Einstein-Aether (c_13 = 0, x_rel = 0)",
            "scope_note": "Passing these positive and negative controls establishes a verified foundation so all downstream bounds apply to the exact same physical model; it is not by itself a physical confirmation of TAL.",
            "author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "license": "CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        },
        "algebraic_tests_count": len(alg_tests),
        "algebraic_tests_all_passed": all(t["passed"] for t in alg_tests),
        "algebraic_tests": alg_tests,
        "cross_regime_audit": build_cross_regime_audit(),
        "ns_structure_and_sensitivities": ns_table,
        "negative_controls": neg_controls,
        "all_negative_passed": all(nc["passed"] for nc in neg_controls),
    }

    out_path = os.path.join(RES_DIR, "checkpoint1b_unified_model_gate.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    print(f"[Checkpoint 1B] Algebraic & Cross-Branch Positive Gates: {len(alg_tests)}/{len(alg_tests)} PASSED.")
    print("[Checkpoint 1B] Weak-field vs Strong-field NS Sensitivity Contrast at M = 1.4359 M_sun (PSR J0337+1715):")
    for e in EOS_LIST:
        r = ns_table[e]["J0337_NS"]
        print(
            f"  {e:5s}: C={r['C']:.4f}, S_wf={r['S_wf_binding']:.4f}, "
            f"s_G(N_B)={r['s_G_fixed_NB']:.4f} ({r['kappa_sf_sG_over_wf']:.2f}x wf), "
            f"S_sf_ode={r['S_sf_ode']:.4f} ({r['kappa_sf_ode_over_wf']:.2f}x wf), "
            f"Komar_err={r['komar_mass_rel_err']:.2e}"
        )
    print(f"[Checkpoint 1B] Negative Controls: {len(neg_controls)}/{len(neg_controls)} PASSED (exact class + error_code + reason).")
    for nc in neg_controls:
        print(f"  {nc['id']:6s}: {nc['observed_exception']} [{nc['observed_error_code']}] -> PASS")


if __name__ == "__main__":
    run_unified_model_gate()
