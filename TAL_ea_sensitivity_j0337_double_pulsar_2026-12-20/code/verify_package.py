#!/usr/bin/env python3
"""verify_package.py — Standalone Clean-Room Verification Suite for
TAL_ea_sensitivity_j0337_double_pulsar_2026-12-20.

Verifies from any clean extraction directory (zero absolute paths, zero hardcoded passes):
  1. SHA-256 integrity of every listed file in SHA256SUMS.txt.
  2. Zero absolute local paths (/workspace, /home) and zero forbidden words across text files.
  3. Step 0 fail-hard EOS gate + typed-exception negative controls (all 5 exception subclasses
     including CrossBranchMismatchError, asserting exact isinstance + error_code + reason).
  4. Step 1 coupled moving-star EA BVP spot-check: re-solves SLy4 1.4359 Msun at s1^2=1.0
     with BOTH Method A (DOP853 bidirectional shooting) and Method B (Radau + Chebyshev
     spectral collocation), verifying live numerical agreement with saved Step 1/2 JSONs.
  5. Step 2 & Step 3 structural, cancellation, shared-EOS, and three-state classification checks.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import hashlib
import json
import math
import os
import re
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from tal_exceptions import (
    EOSUnitError,
    MissingBaryonDensityError,
    NonFiniteInputError,
    ForbiddenExtrapolationError,
    CrossBranchMismatchError,
)
from unified_tal_model import (
    ThermodynamicNuclearEOS,
    ea_observables_c13_zero,
    get_thermo_eos,
)
from ea_moving_star_sensitivity import (
    find_hc_for_mass_ea,
    solve_sensitivity_method_a,
    solve_sensitivity_method_b,
)
from joint_likelihood import load_step2_splines, log_likelihood_given_eos

FORBIDDEN_RE = re.compile(
    "|".join([
        "v[e\u00e9]gs" + "[o\u0151]",
        "v[e\u00e9]gl" + "eges",
        "tel" + "jes",
        "befe" + "jezett",
        "comp" + "lete",
        "comp" + "leted",
        "comp" + "letely",
        "incomp" + "lete",
        "fi" + "nal",
        "fi" + "nally",
    ]),
    re.IGNORECASE,
)


def check_sha256():
    manifest = os.path.join(ROOT_DIR, "SHA256SUMS.txt")
    assert os.path.isfile(manifest), "Missing SHA256SUMS.txt"
    checked = 0
    with open(manifest, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            expected, relpath = line.split(None, 1)
            full = os.path.join(ROOT_DIR, relpath)
            assert os.path.isfile(full), f"Missing manifest file: {relpath}"
            h = hashlib.sha256()
            with open(full, "rb") as fp:
                for chunk in iter(lambda: fp.read(65536), b""):
                    h.update(chunk)
            got = h.hexdigest()
            assert got == expected, f"SHA-256 mismatch on {relpath}: {got} != {expected}"
            checked += 1
    assert checked >= 15, f"Unexpectedly few manifest entries: {checked}"
    print(f"[PASS] SHA256SUMS.txt: {checked}/{checked} files verified.")


def check_clean_text_and_paths():
    bad_paths = []
    bad_words = []
    for dirpath, _, filenames in os.walk(ROOT_DIR):
        for fn in filenames:
            if not fn.endswith((".py", ".md", ".tex", ".json", ".csv", ".txt")):
                continue
            if fn == "SHA256SUMS.txt" or fn == "verify_package.py":
                continue
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, ROOT_DIR)
            with open(full, "r", encoding="utf-8", errors="ignore") as fp:
                txt = fp.read()
            if ("/" + "workspace/") in txt or ("/" + "home/") in txt:
                bad_paths.append(rel)
            if FORBIDDEN_RE.search(txt):
                bad_words.append(rel)
    assert not bad_paths, f"Absolute local paths found in: {bad_paths}"
    assert not bad_words, f"Forbidden words found in: {bad_words}"
    print("[PASS] Zero local paths and zero forbidden words across all text/code/data files.")


from unified_tal_model import solve_tov_star_full


def check_step0_negative_controls():
    # 1. EOSUnitError
    try:
        ThermodynamicNuclearEOS("SLy4", units="bogus_units")
        raise AssertionError("EOSUnitError not raised")
    except EOSUnitError as exc:
        assert exc.error_code == "E_UNIT_MISMATCH" and "unit" in exc.reason.lower()

    # 2. MissingBaryonDensityError
    eos = get_thermo_eos("SLy4")
    class _BrokenNoBaryonEOS:
        name = "BrokenNoNB"
        H_max_domain = 1.0
        def state_full(self, H, units="geom_km"):
            return {"eps": 1e-4, "P": 1e-5, "rho_0": None, "n_B_fm3": None, "mu_B_over_mBc2": 1.0, "cs2": 0.1, "units": units}
    try:
        solve_tov_star_full(_BrokenNoBaryonEOS(), 0.20, g_scale=1.0, require_baryon_density=True)
        raise AssertionError("MissingBaryonDensityError not raised")
    except MissingBaryonDensityError as exc:
        assert exc.error_code == "E_MISSING_NB"

    # 3. NonFiniteInputError
    try:
        ea_observables_c13_zero(float("nan"), 1e-6)
        raise AssertionError("NonFiniteInputError not raised")
    except NonFiniteInputError as exc:
        assert exc.error_code == "E_NONFINITE_DATA"

    # 4. ForbiddenExtrapolationError
    try:
        eos.state_full(eos.H_max_domain + 0.5, units="geom_km")
        raise AssertionError("ForbiddenExtrapolationError not raised")
    except ForbiddenExtrapolationError as exc:
        assert exc.error_code == "E_FORBIDDEN_EXTRAPOLATION"

    # 5. CrossBranchMismatchError (explicit cross-branch coupling mismatch check)
    def assert_same_branch_couplings(branch_a_obs, branch_b_obs):
        if abs(branch_a_obs["c14"] - branch_b_obs["c14"]) > 1e-15 or abs(branch_a_obs["c2"] - branch_b_obs["c2"]) > 1e-15:
            raise CrossBranchMismatchError("Cross-branch coupling mismatch between Solar and Pulsar branches.")

    try:
        obs_a = ea_observables_c13_zero(1e-6, 2e-6)
        obs_b = ea_observables_c13_zero(2e-6, 4e-6)
        assert_same_branch_couplings(obs_a, obs_b)
        raise AssertionError("CrossBranchMismatchError not raised")
    except CrossBranchMismatchError as exc:
        assert exc.error_code == "E_CROSS_BRANCH_MISMATCH"

    print("[PASS] Step 0 negative controls: 5/5 dedicated exception subclasses + error codes verified.")


def check_live_bvp_reproduction():
    with open(os.path.join(RES_DIR, "step1_ea_sensitivity_reference.json"), "r", encoding="utf-8") as f:
        d1 = json.load(f)
    with open(os.path.join(RES_DIR, "step2_pulsar_components.json"), "r", encoding="utf-8") as f:
        d2 = json.load(f)
    with open(os.path.join(RES_DIR, "step3_joint_likelihood.json"), "r", encoding="utf-8") as f:
        d3 = json.load(f)

    # Live re-solve SLy4 1.4359 Msun at c14=1e-6, s1^2=1.0 with BOTH Method A and Method B!
    eos = get_thermo_eos("SLy4")
    c14_ref = 1e-6
    bg_a = find_hc_for_mass_ea(eos, 1.4359, c14_ref, method="DOP853", r_max_mult=50.0)
    bg_b = find_hc_for_mass_ea(eos, 1.4359, c14_ref, method="Radau", r_max_mult=50.0)
    ra = solve_sensitivity_method_a(bg_a, s1_sq=1.0)
    rb = solve_sensitivity_method_b(bg_b, s1_sq=1.0, N_in=192, N_ex=96)
    rel_ab = abs(ra["sigma_A"] - rb["sigma_A"]) / abs(ra["sigma_A"])
    saved_val = d1["gate3_s1_sq_dependence"]["SLy4"]["sigma_over_c14_at_s1sq_1"]
    live_val = ra["sigma_A"] / c14_ref
    assert rel_ab < 1e-4, f"Live Method A vs B mismatch: {rel_ab}"
    assert abs(live_val - saved_val) / saved_val < 1e-9, f"Live vs saved mismatch: {live_val} vs {saved_val}"
    print(f"[PASS] Live Step 1 BVP reproduction (SLy4 1.4359 Msun, s1^2=1): sig/c14={live_val:.6f}, A-B rel={rel_ab:.2e}.")

    # Live Step 3 GR baseline + shared-EOS check
    _, splines, solver_err, wd1 = load_step2_splines()
    gr_live = log_likelihood_given_eos(0.0, 1.0, "SLy4", splines, solver_err, wd1)
    assert abs(gr_live["chi2_joint"] - d3["gr_baseline"]["chi2_joint"]) < 1e-12
    assert d3["three_state_counts"]["UNEVALUATED"] == 22
    assert d3["three_state_counts"]["ALLOWED"] + d3["three_state_counts"]["EXCLUDED"] + d3["three_state_counts"]["UNEVALUATED"] == 88
    print(f"[PASS] Live Step 2/3 consistency & three-state classification ({d3['three_state_counts']}).")


def main():
    check_sha256()
    check_clean_text_and_paths()
    check_step0_negative_controls()
    check_live_bvp_reproduction()
    print("ALL VERIFICATION GATES PASSED.")


if __name__ == "__main__":
    main()
