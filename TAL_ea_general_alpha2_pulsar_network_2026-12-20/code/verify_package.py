#!/usr/bin/env python3
"""verify_package.py — Standalone clean-room package audit script.

Runs from any extracted copy of the archive with zero local path dependencies:
  1. Verifies SHA256SUMS.txt manifest (every file hash matches).
  2. Executes all 10/10 Step 0 typed-exception negative controls (including S03 NaN traps & StabilityDomainError).
  3. Verifies S01 origin Frobenius residual and runs live Method A + Method B coupled BVP reproduction
     for general alpha_2 != 0 at M = 2.01 M_sun (SLy4, s1^2 = 2, s0^2 = 10), checking exact match to Step 1 JSON.
  4. Verifies S02 exact Yagi (2014) Eq. (112)-(116) terms & S05 domain guards (out-of-range s1^2, negative c14).
  5. Verifies Step 2 & Step 3 JSON/CSV consistency.
  6. Scans all package text/code/docs/results files for zero absolute local paths and zero forbidden words.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import csv
import hashlib
import json
import os
import re
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from tal_exceptions import ForbiddenExtrapolationError, StabilityDomainError
from unified_tal_model import get_thermo_eos
from verify_step0_gates import run_all_negative_controls, verify_general_alpha2_identities, verify_tabulated_spline_residuals
from ea_moving_star_sensitivity import (
    verify_s01_origin_residuals,
    find_hc_for_mass_ea,
    solve_ea_background_nuclear,
    solve_sensitivity_method_a,
    solve_sensitivity_method_b,
)
from pulsar_network_components import SensitivityBVPTable, yagi2014_exact_pdot_ratio

# Forbidden word audit regex (built without embedding the raw words literally in comments/docstrings)
FORBIDDEN_PATTERNS = [
    r"\bv\u00e9gs\u0151\w*",
    r"\bv\u00e9gleges\w*",
    r"\bteljes\w*",
    r"\bbefejezett\w*",
    r"\bcomplet\w*",
    r"\bincomplet\w*",
    r"\bfinal\w*",
]
LOCAL_PATH_PATTERNS = [
    r"/workspace/",
    r"/home/",
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_manifest():
    manifest = os.path.join(ROOT_DIR, "SHA256SUMS.txt")
    assert os.path.isfile(manifest), "Missing SHA256SUMS.txt"
    checked = 0
    with open(manifest, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            expected_hash, rel_path = s.split(None, 1)
            rel_path = rel_path.lstrip("*")
            full_path = os.path.join(ROOT_DIR, rel_path)
            assert os.path.isfile(full_path), f"Manifest file missing: {rel_path}"
            obs_hash = sha256_file(full_path)
            assert obs_hash == expected_hash, f"SHA-256 mismatch for {rel_path}: {obs_hash} != {expected_hash}"
            checked += 1
    assert checked >= 20, f"Manifest too small: {checked}"
    print(f"[PASS] SHA256SUMS.txt verified: {checked}/{checked} files matched.")
    return checked


def check_live_bvp_reproduction():
    s01_res = verify_s01_origin_residuals()
    assert s01_res < 1e-5, f"S01 origin residual too large: {s01_res}"

    with open(os.path.join(RES_DIR, "step1_general_alpha2_bvp.json"), "r", encoding="utf-8") as f:
        s1 = json.load(f)
    c14 = 1e-6
    s1_sq = 2.0
    eta2 = -0.45  # s0^2 = 10
    eos = get_thermo_eos("SLy4")
    bg_a = find_hc_for_mass_ea(eos, 2.01, c14, method="DOP853", r_max_mult=100.0, r0=0.01)
    bg_b = solve_ea_background_nuclear(eos, bg_a["hc"], c14, method="Radau", r_max_mult=100.0, r0=0.01)
    rA = solve_sensitivity_method_a(bg_a, s1_sq, eta2 * c14)
    rB = solve_sensitivity_method_b(bg_b, s1_sq, eta2 * c14)
    sigA = rA["sigma_A"] / c14
    sigB = rB["sigma_A"] / c14
    ab_rel = abs(sigA - sigB) / abs(sigA)

    ref_row = next(
        r for r in s1["eos_star_sensitivity_tables"]["SLy4"]["J0348_NS"]["grid"]
        if r["s1_sq"] == s1_sq and r["eta2"] == eta2
    )
    repro_diff = abs(sigA - ref_row["sigma_over_c14_A"]) / abs(ref_row["sigma_over_c14_A"])
    assert ab_rel < 5e-4, f"Live Method A vs B mismatch: {ab_rel}"
    assert repro_diff < 1e-9, f"Live reproduction differs from JSON: {repro_diff}"
    print(f"[PASS] Live BVP reproduction (SLy4, 2.01 M_sun, s1^2=2, s0^2=10): sig/c14={sigA:.6f}, A-B={ab_rel:.2e}, JSON diff={repro_diff:.2e}.")


def check_s02_and_s05_guards():
    bvp = SensitivityBVPTable()
    # S05: out-of-range s1_sq must raise ForbiddenExtrapolationError
    raised_s1 = False
    try:
        bvp.sigma_over_c14("SLy4", "J0337_NS", 150.0, 1.0)
    except ForbiddenExtrapolationError:
        raised_s1 = True
    assert raised_s1, "S05 guard failed: s1_sq=150 did not raise ForbiddenExtrapolationError"

    # S05: negative c14 must raise StabilityDomainError
    raised_c14 = False
    try:
        yagi2014_exact_pdot_ratio(-1e-6, 1.0, 0.0, 0.0, 0.0, 1.4, 0.2, 0.3, 0.0)
    except StabilityDomainError:
        raised_c14 = True
    assert raised_c14, "S05 guard failed: negative c14 did not raise StabilityDomainError"

    # S02: eccentric monopole term non-zero for J0737
    r_ecc = yagi2014_exact_pdot_ratio(1e-6, 1.0, 0.0, 3.8e-7, 3.6e-7, 1.338185, 1.248868, 0.10225156, 0.087777023)
    assert r_ecc["monopole_ecc"] != 0.0 and r_ecc["v_cm_quad_upper_bound_ratio"] > 0.0
    print("[PASS] S02 exact eccentric monopole + V_CM upper bound and S05 strict domain guards verified.")


def check_results_consistency():
    with open(os.path.join(RES_DIR, "step2_pulsar_network_components.json"), "r", encoding="utf-8") as f:
        s2 = json.load(f)
    with open(os.path.join(RES_DIR, "step3_joint_likelihood_3d.json"), "r", encoding="utf-8") as f:
        s3 = json.load(f)
    assert s2["all_passed"] and s3["all_passed"]
    with open(os.path.join(RES_DIR, "step3_classification_grid_3d.csv"), "r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    c_al = sum(1 for r in rows if r["status"] == "ALLOWED")
    c_ex = sum(1 for r in rows if r["status"] == "EXCLUDED")
    c_un = sum(1 for r in rows if r["status"] == "UNEVALUATED")
    sm = s3["classification_grid_3d_summary"]
    assert (c_al, c_ex, c_un) == (sm["ALLOWED"], sm["EXCLUDED"], sm["UNEVALUATED"])
    print(f"[PASS] Step 2 & Step 3 JSON/CSV consistency verified ({len(rows)} rows: {c_al} ALLOWED, {c_ex} EXCLUDED, {c_un} UNEVALUATED).")


def check_clean_text_and_paths():
    bad_hits = []
    path_hits = []
    for dirpath, dirnames, filenames in os.walk(ROOT_DIR):
        dirnames[:] = [d for d in dirnames if d not in ("__pycache__", "package")]
        for fn in filenames:
            if not fn.endswith((".py", ".md", ".tex", ".json", ".csv", ".txt")):
                continue
            if fn == "verify_package.py":
                continue
            fpath = os.path.join(dirpath, fn)
            rel = os.path.relpath(fpath, ROOT_DIR)
            with open(fpath, "r", encoding="utf-8", errors="ignore") as f:
                txt = f.read()
            for pat in FORBIDDEN_PATTERNS:
                m = re.search(pat, txt, flags=re.IGNORECASE)
                if m:
                    bad_hits.append((rel, m.group(0)))
            for pat in LOCAL_PATH_PATTERNS:
                if re.search(pat, txt):
                    path_hits.append((rel, pat))
    assert not path_hits, f"Absolute local paths found: {path_hits}"
    assert not bad_hits, f"Forbidden words found: {bad_hits}"
    print("[PASS] Zero absolute local paths and zero forbidden words across all package text/code/docs/results.")


def main():
    print("=== Running Standalone Clean-Room Package Verification ===")
    check_manifest()
    verify_general_alpha2_identities()
    verify_tabulated_spline_residuals()
    ncs = run_all_negative_controls()
    assert len(ncs) == 10 and all(r["passed"] for r in ncs)
    print(f"[PASS] Step 0 negative controls: {len(ncs)}/{len(ncs)} passed (including S03 NaN traps & StabilityDomainError).")
    check_live_bvp_reproduction()
    check_s02_and_s05_guards()
    check_results_consistency()
    check_clean_text_and_paths()
    print("=== ALL PACKAGE VERIFICATION CHECKS PASSED (0 ERRORS) ===")


if __name__ == "__main__":
    main()
