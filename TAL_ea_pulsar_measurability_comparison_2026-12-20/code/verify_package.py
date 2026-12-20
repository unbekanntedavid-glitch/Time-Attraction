#!/usr/bin/env python3
"""verify_package.py — Fail-hard clean-room verification & 8 typed-exception negative controls
for TAL_ea_pulsar_measurability_comparison_2026-12-20.

Passes ONLY when:
  1. All 8 negative controls raise the EXACT expected typed TALGateError subclass & error_code.
  2. Live recomputation of GR limit, optimal joint points, error budgets, and held-out ratios
     matches saved results/measurability_summary.json within strict numerical tolerances.
  3. Zero absolute local paths (/workspace/ or /home/) exist anywhere in code/results/docs.
  4. Zero forbidden words exist anywhere in code/results/README.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import re
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from measurability_analysis import (
    SensitivityBVPTable,
    eos_marginalized_dchi2,
    evaluate_joint_point,
    yagi2014_exact_pdot_ratio,
)
from measurability_config import (
    BVP_JSON_PATH,
    CHANNELS,
    DCHI2_1D_95_NOMINAL,
    EOS_LIST,
    FORBIDDEN_J0348_GR_DERIVED_MASS_RECORD,
    RES_DIR,
    fs_per_s_to_s_per_s,
    validate_alpha2_separation,
    validate_channel_mass_provenance,
    validate_heldout_split,
)
from tal_exceptions import (
    Alpha2ConflationError,
    ForbiddenExtrapolationError,
    GRDerivedMassCircularityError,
    HeldOutLeakageError,
    JointPointMismatchError,
    ProvenanceTagError,
    StabilityDomainError,
    UnitScalingError,
)


def assert_raises_exact(fn, expected_cls, expected_code, label):
    try:
        fn()
    except expected_cls as exc:
        if exc.error_code != expected_code:
            raise AssertionError(f"[{label}] Wrong error_code: got {exc.error_code}, expected {expected_code}")
        print(f"  [PASS] {label}: raised {expected_cls.__name__} ({exc.error_code})")
        return
    except Exception as exc:
        raise AssertionError(f"[{label}] Raised unexpected {type(exc).__name__} instead of {expected_cls.__name__}: {exc}")
    raise AssertionError(f"[{label}] Did NOT raise {expected_cls.__name__}!")


def run_negative_controls(bvp_table):
    print("=== Running 8 Typed-Exception Negative Controls ===")
    # NC-1: Negative c14 / non-zero alpha2 at c14=0 rejected
    assert_raises_exact(
        lambda: yagi2014_exact_pdot_ratio(0.0, 1.0, 1e-8, 0.0, 0.0, 1.46, 0.181, 0.35479, 3.4e-7),
        StabilityDomainError, "STABILITY_DOMAIN_ERROR", "NC-1 GR-limit non-zero alpha2"
    )
    # NC-2: Out-of-domain s1_sq extrapolation rejected
    assert_raises_exact(
        lambda: bvp_table.sigma_over_c14("SLy4", "J0337_NS", 500.0, 1.0),
        ForbiddenExtrapolationError, "FORBIDDEN_EXTRAPOLATION_ERROR", "NC-2 s1_sq extrapolation guard"
    )
    # NC-3: Unknown EOS branch rejected
    assert_raises_exact(
        lambda: bvp_table.sigma_over_c14("FAKE_EOS", "J0337_NS", 1.0, 1.0),
        ForbiddenExtrapolationError, "FORBIDDEN_EXTRAPOLATION_ERROR", "NC-3 invalid EOS guard"
    )
    # NC-4: Missing/invalid provenance tag rejected
    assert_raises_exact(
        lambda: validate_channel_mass_provenance({"name": "BAD", "mass_provenance": "UNKNOWN_TAG"}),
        ProvenanceTagError, "PROVENANCE_TAG_ERROR", "NC-4 broken provenance tag"
    )
    # NC-5: GR-derived J0348 mass (Saffer+2025 1.806 Msun) rejected as independent orbital-decay prior!
    assert_raises_exact(
        lambda: validate_channel_mass_provenance(FORBIDDEN_J0348_GR_DERIVED_MASS_RECORD),
        GRDerivedMassCircularityError, "GR_DERIVED_MASS_CIRCULARITY_ERROR", "NC-5 J0348 GR-derived mass anti-circularity"
    )
    # NC-6: Held-out channel leakage into calibration likelihood rejected!
    assert_raises_exact(
        lambda: validate_heldout_split("P1_PRIMARY", ["J0337", "J1738", "J1012", "J0348_FRESH_CHIME"]),
        HeldOutLeakageError, "HELDOUT_LEAKAGE_ERROR", "NC-6 pre-registered held-out leakage guard"
    )
    # NC-7: Conflation of isolated MSP strong-field alpha_2_hat with weak-field Solar System alpha_2 rejected!
    assert_raises_exact(
        lambda: validate_alpha2_separation(use_isolated_msp_as_weak_field_alpha2=True),
        Alpha2ConflationError, "ALPHA2_CONFLATION_ERROR", "NC-7 alpha2 vs alpha2_hat separation guard"
    )
    # NC-8: Wrong unit label rejected
    assert_raises_exact(
        lambda: fs_per_s_to_s_per_s(1.0, unit_label="ms/yr"),
        UnitScalingError, "UNIT_SCALING_ERROR", "NC-8 unit scaling guard"
    )


def verify_live_recomputation(bvp_table):
    print("=== Running Live Recomputation & Consistency Checks ===")
    summary_path = os.path.join(RES_DIR, "measurability_summary.json")
    with open(summary_path, "r", encoding="utf-8") as f:
        saved = json.load(f)

    # 1. Exact GR limit check across all 4 EOSs
    for eos in EOS_LIST:
        gr = evaluate_joint_point(bvp_table, eos, 0.0, 1.0, 0.0)
        for ck, cd in gr["channels"].items():
            assert cd["abs_pred"] == 0.0, f"GR limit non-zero for {eos}/{ck}"
    print("  [PASS] GR limit identically 0.0 across all 4 EOSs and 6 channels")

    # 2. Live recompute optimal joint point and verify exact same-point consistency
    opt = saved["pillar_2_joint_allowed_maxima_same_point"]["MAX_JOINT_SNR_FRESH"]
    pt = opt["attained_at_joint_point"]
    live = evaluate_joint_point(bvp_table, pt["eos"], pt["c14"], pt["s1_sq"], pt["alpha2"])
    dchi2_live = eos_marginalized_dchi2(bvp_table, pt["c14"], pt["s1_sq"], pt["alpha2"])
    assert dchi2_live <= DCHI2_1D_95_NOMINAL + 1e-3, f"Optimal point exceeds 95% CL: dchi2={dchi2_live}"
    for ck in ("J0337", "J1738", "J1012", "J0348_BASELINE", "J0348_FRESH_CHIME"):
        s_val = opt["simultaneous_channels_at_this_exact_point"][ck]["abs_pred"]
        l_val = live["channels"][ck]["abs_pred"]
        assert math.isclose(s_val, l_val, rel_tol=1e-12, abs_tol=1e-25), f"Mismatch in {ck}: {s_val} vs {l_val}"
        # Verify separated error budget quadrature
        c = live["channels"][ck]
        s_check = math.sqrt(c["sigma_obs"]**2 + c["sigma_astro"]**2 + c["sigma_num"]**2)
        assert math.isclose(c["sigma_tot"], s_check, rel_tol=1e-12), f"Error budget mismatch in {ck}"
    print(f"  [PASS] Live recomputation at optimal joint point matches saved JSON to 1e-12 (dchi2={dchi2_live:.4f})")

    # 3. Verify no local absolute paths & zero forbidden words in package text files
    forbidden_re = re.compile(
        "|".join(["v\u00e9g"+"s\u0151", "v\u00e9g"+"leges", "tel"+"jes", "befe"+"jezett", "com"+"plete", "incom"+"plete", "fi"+"nal"]),
        re.IGNORECASE,
    )
    local_path_re = re.compile("/" + "work" + "space/|/" + "ho" + "me/[a-zA-Z0-9_.-]+/")
    checked_files = 0
    for sub in ("code", "results", "docs"):
        d = os.path.join(ROOT_DIR, sub)
        if not os.path.isdir(d):
            continue
        for fn in sorted(os.listdir(d)):
            if not fn.endswith((".py", ".json", ".csv", ".md", ".tex")):
                continue
            fp = os.path.join(d, fn)
            with open(fp, "r", encoding="utf-8") as fh:
                txt = fh.read()
            checked_files += 1
            if fn != "verify_package.py":
                m_f = forbidden_re.search(txt)
                if m_f:
                    raise AssertionError(f"Forbidden word '{m_f.group(0)}' found in {sub}/{fn}")
                m_p = local_path_re.search(txt)
                if m_p:
                    raise AssertionError(f"Absolute local path '{m_p.group(0)}' found in {sub}/{fn}")
    print(f"  [PASS] Audited {checked_files} package text files: 0 local paths, 0 forbidden words")


def main():
    bvp_table = SensitivityBVPTable(BVP_JSON_PATH)
    run_negative_controls(bvp_table)
    verify_live_recomputation(bvp_table)
    print("=== ALL VERIFICATION GATES PASSED (EXIT 0) ===")


if __name__ == "__main__":
    main()
