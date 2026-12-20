#!/usr/bin/env python3
"""verify_package.py — Standalone clean-room verification suite with 10 fail-hard typed-exception
negative controls for TAL_ea_reachable_window_roadmap_2026-12-20.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from roadmap_analysis import (
    SensitivityBVPTable,
    channel_sigma_tot,
    check_scenario_monotonicity,
    compute_calibration_only_likelihood,
    evaluate_predictions_at_joint_point,
    evaluate_scenario_at_joint_point,
)
from roadmap_config import (
    CHANNELS,
    FORBIDDEN_J0348_GR_DERIVED_MASS_RECORD,
    RES_DIR,
    validate_alpha2_separation,
    validate_channel_mass_provenance,
    validate_heldout_split,
)
from tal_exceptions import (
    Alpha2ConflationError,
    AstrophysicalFloorError,
    ForbiddenExtrapolationError,
    GRDerivedMassCircularityError,
    HeldOutLeakageError,
    LikelihoodSNRConsistencyError,
    NonFiniteInputError,
    StabilityDomainError,
)


def assert_raises(exc_cls, fn, label):
    try:
        fn()
    except exc_cls as e:
        print(f"  [PASS] {label}: raised {exc_cls.__name__} ({e.error_code})")
        return True
    raise AssertionError(f"[FAIL] {label}: expected {exc_cls.__name__}, got no exception!")


def main():
    print("=" * 74)
    print("VERIFY_PACKAGE — TAL REACHABLE WINDOW & EA CONSISTENCY ROADMAP")
    print("=" * 74)
    bvp = SensitivityBVPTable()

    j1012 = CHANNELS["J1012"]
    assert math.isclose(j1012["sigma_obs"], 4.0e-15, rel_tol=1e-12), "FIX 1 J1012 sigma_obs != 4.0 fs/s"
    assert math.isclose(j1012["sigma_astro"], math.sqrt(6.1e-15**2 - 4.0e-15**2), rel_tol=1e-12), "FIX 1 J1012 sigma_astro mismatch"
    assert math.isclose(math.hypot(j1012["sigma_obs"], j1012["sigma_astro"]), 6.1e-15, rel_tol=1e-12), "FIX 1 J1012 sigma_tot != 6.1 fs/s"
    print("  [PASS] FIX 1 (Ding+2020 J1012): sigma_obs=4.00 fs/s, sigma_astro=4.6054 fs/s, sigma_tot=6.100 fs/s")

    ev0 = evaluate_scenario_at_joint_point(bvp, "SLy4", 0.0, 1.0, 0.0, "S0_CURRENT", "J0348_ANT13", "J0348_ANT13")
    assert ev0["snr_joint_4ch"] == 0.0 and ev0["channels"]["J0337"]["pred"] == 0.0
    print("  [PASS] NC-1 (GR limit = 0): exact zero signal and SNR at c_14=0, alpha_2=0")

    assert_raises(StabilityDomainError, lambda: evaluate_predictions_at_joint_point(bvp, "SLy4", -1e-6, 1.0, 0.0), "NC-2 (negative c_14)")
    assert_raises(ForbiddenExtrapolationError, lambda: bvp.sigma_over_c14("SLy4", "J0337_NS", 500.0, 1.0), "NC-3 (s1_sq=500 extrapolation)")
    assert_raises(Alpha2ConflationError, lambda: validate_alpha2_separation(True), "NC-4 (alpha_2 conflation)")
    assert_raises(GRDerivedMassCircularityError, lambda: validate_channel_mass_provenance(FORBIDDEN_J0348_GR_DERIVED_MASS_RECORD), "NC-5 (J0348 GR-mass circularity)")
    assert_raises(HeldOutLeakageError, lambda: validate_heldout_split(["J0337", "J0348"], ["J0348", "J0737"]), "NC-6a (held-out overlap)")

    cal_chs = ["J0337", "J1738", "J1012"]
    chi2_nom, _ = compute_calibration_only_likelihood(bvp, "SLy4", 1.0e-6, 1.0, 0.0, cal_chs, j0348_key="J0348_FRESH_OBS")
    ho_overrides = {
        "J0348": {"obs_value": 999.0e-12, "sigma_obs": 1e-18, "sigma_astro": 1e-18},
        "J0737": {"obs_value": -888.0e-12, "sigma_obs": 1e-18, "sigma_astro": 1e-18},
        "SOLAR_SYSTEM_PPN": {"alpha1_obs": 123.0, "sigma_alpha1_curr": 1e-12},
    }
    chi2_ho_pert, _ = compute_calibration_only_likelihood(
        bvp, "SLy4", 1.0e-6, 1.0, 0.0, cal_chs, j0348_key="J0348_FRESH_OBS", channel_overrides=ho_overrides
    )
    diff_ho = abs(chi2_nom - chi2_ho_pert)
    assert diff_ho == 0.0, f"NC-6b FAILED: held-out perturbation changed calibration chi^2 by {diff_ho}!"
    cal_overrides = {"J0337": {"obs_value": 1e-3}}
    chi2_cal_pert, _ = compute_calibration_only_likelihood(
        bvp, "SLy4", 1.0e-6, 1.0, 0.0, cal_chs, j0348_key="J0348_FRESH_OBS", channel_overrides=cal_overrides
    )
    assert abs(chi2_nom - chi2_cal_pert) > 1.0, "NC-6b FAILED: calibration perturbation had no effect!"
    print(f"  [PASS] NC-6b (FIX 3 held-out 1000x perturbation invariance): max_abs_diff = {diff_ho:.1f} (exact zero), cal_shift > 0")

    assert_raises(AstrophysicalFloorError, lambda: channel_sigma_tot(bvp, "SLy4", "J1012", "J0348_ANT13", 1e-15, F_obs=1.0, F_astro=0.0), "NC-7 (F_astro=0 floor guard)")
    assert_raises(NonFiniteInputError, lambda: evaluate_predictions_at_joint_point(bvp, "SLy4", float("nan"), 1.0, 0.0), "NC-8 (NaN input rejected)")
    assert_raises(
        LikelihoodSNRConsistencyError,
        lambda: evaluate_scenario_at_joint_point(bvp, "SLy4", 1.0e-6, 1.0, 0.0, "S0_CURRENT", "J0348_ANT13", "J0348_FRESH_OBS"),
        "NC-9 (FIX 2 likelihood/SNR J0348 mismatch)",
    )
    assert check_scenario_monotonicity() is True
    print("  [PASS] NC-10 (Scenario monotonicity): S0 <= R1 <= R2 <= R3 verified on all channels")

    summ_path = os.path.join(RES_DIR, "roadmap_summary.json")
    assert os.path.exists(summ_path), f"Missing {summ_path}"
    with open(summ_path, "r", encoding="utf-8") as f:
        summ = json.load(f)
    assert summ["gr_limit_verified_zero"] is True
    for k, v in summ["leakproof_calibration_only_audit"].items():
        assert v["heldout_1000x_perturbation_max_abs_diff"] == 0.0, f"Leakage in {k}"
    print("  [PASS] Summary JSON consistency & leak-proof audit verified.")
    print("=" * 74)
    print("ALL 10 NEGATIVE CONTROLS & CONSISTENCY CHECKS PASSED (0 ERRORS).")
    print("=" * 74)


if __name__ == "__main__":
    main()
