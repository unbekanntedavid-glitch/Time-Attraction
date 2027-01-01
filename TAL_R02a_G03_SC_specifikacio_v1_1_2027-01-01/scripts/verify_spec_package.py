#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
Read-only specification verification script for TAL R02a G03-SC Specification v1.1.

Checks ONLY:
  1. SHA-256 hashes of frozen reference inputs.
  2. Internal consistency of spec/g03_sc_spec_and_criteria_v1_0.json against stored inputs.
  3. EOS thermodynamic identities, SLy4 table continuity of p and eps, the sound-speed jump, and stored segment widths.
     This does not prove the background-to-M-to-component-jump chain, the nu/n class statement, or an FD4 remainder theorem.
     Section 3.2 as a whole is not symbolically verified.
  4. Consistency of the v1.1 JSON operative supplement and disclosures.
  4. Package SHA-256 manifest (unless --skip-manifest is passed).

NO ODE, BVP, shooting, or stellar solver is executed.
"""

from __future__ import annotations
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_NAME = "SHA256SUMS_G03_SC_specifikacio_v1_1"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_reference_hashes(spec: dict) -> list[tuple[str, bool, str]]:
    out = []
    ref = spec["section3_1_frozen_original_gate"]["reference_hashes"]
    for rel in (
        "inputs/tal_sgr_bvp_core.py",
        "inputs/m5d_reference_star_v1_1.json",
        "inputs/acceptance_criteria_g03_diagnozis_v1_0.json",
        "inputs/g03_diagnozis_results.json",
    ):
        p = ROOT / rel
        expected = ref[rel]
        actual = sha256_file(p) if p.is_file() else "MISSING"
        ok = actual == expected
        out.append((f"hash:{rel}", ok, f"actual={actual[:16]}... expected={expected[:16]}..."))
    return out


def check_spec_consistency(spec: dict) -> list[tuple[str, bool, str]]:
    out = []
    m5d = json.loads((ROOT / "inputs/m5d_reference_star_v1_1.json").read_text(encoding="utf-8"))
    diag = json.loads((ROOT / "inputs/g03_diagnozis_results.json").read_text(encoding="utf-8"))

    # Original G03 preserved FAIL
    orig_m5d = float(m5d["reference_calibrated"]["shooting_pointwise_ode_defect"])
    orig_spec = float(spec["section3_1_frozen_original_gate"]["recorded_value"])
    ok_orig = (orig_m5d == orig_spec) and (orig_spec > 1e-8) and (spec["section3_1_frozen_original_gate"]["recorded_status"] == "FAIL")
    out.append(("consistency:original_g03_fail", ok_orig, f"orig={orig_spec:.16g} > 1e-8"))

    # Authorial governance flags
    gov = spec["authorial_governance"]
    ok_gov = (
        gov["original_g03_status"] == "FAIL"
        and gov["g03_sc_adopted"] is False
        and gov["candidate_computation_executed"] is False
        and gov["candidate_computation_requires_separate_author_approval"] is True
    )
    out.append(("consistency:authorial_governance", ok_gov, "not_adopted, not_run, requires_approval"))

    # Known results at freeze time match accepted diagnosis v1.0.1
    kr = spec["known_results_at_freeze_time"]["g03_diagnosis_v1_0_1_accepted_results"]
    ok_kr = (
        math.isclose(kr["original_g03_fd4_fail"], diag["step1_identification"]["orig_value"], rel_tol=0.0, abs_tol=1e-16)
        and math.isclose(kr["smooth_region_fd4_ht1e3_truncation"], diag["step2b_ht_sweep"][1]["smooth_only_max"], rel_tol=0.0, abs_tol=1e-16)
        and math.isclose(kr["knot_split_exact_dense_defect"], diag["step3b_pw_both"]["exact_dense_overall"], rel_tol=0.0, abs_tol=1e-16)
        and math.isclose(kr["knot_split_onesided_fd4_ht1e5_int"], diag["step3b_pw_both"]["onesided_fd4_ht1e5_int"], rel_tol=0.0, abs_tol=1e-16)
        and math.isclose(kr["dR_km_vs_unsplit"], diag["step3b_pw_both"]["dR_km_vs_unsplit"], rel_tol=0.0, abs_tol=1e-16)
        and math.isclose(kr["dM_km_vs_unsplit"], diag["step3b_pw_both"]["dM_km_vs_unsplit"], rel_tol=0.0, abs_tol=1e-16)
        and len(spec["known_results_at_freeze_time"]["epistemological_caveat"]) > 80
    )
    out.append(("consistency:known_results_at_freeze_time", ok_kr, "all 6 diagnosis v1.0.1 numbers match stored JSON"))

    # Planned minimal computation list marked NOT RUN
    pmc = spec["planned_minimal_computation_list"]
    ok_pmc = (
        pmc["execution_status"] == "NOT_RUN_REQUIRES_SEPARATE_AUTHOR_APPROVAL"
        and all("[NOT RUN]" in item for item in pmc["items"])
        and len(pmc["items"]) >= 5
    )
    out.append(("consistency:planned_computations_not_run", ok_pmc, f"{len(pmc['items'])} items marked [NOT RUN]"))

    # Exit code 2 reserved for comparison mismatch
    ec = spec["section4_g03_sc_candidate_spec_and_criteria"]["exit_codes_for_future_approved_runner"]
    ok_ec = "COMPARISON_MISMATCH" in ec.get("2", "")
    out.append(("consistency:exit_code_2_reserved", ok_ec, ec.get("2", "")[:50]))

    # Disclosure of the superseded freeze and of the crust-width finding.
    se = spec.get("superseded_earlier_freeze", {})
    expected_se = {'inputs/acceptance_criteria_g03_szegmens_jelolt_v1_0.json': '3692c1e2df3a5c15f3f6d3d66fdb5061d3c6f3d63da9e453995addc71fb7cc6e', 'spec/G03_SC_specification_EN.md': 'e870a428317c60c64b440c3315f3bc81b61944a89c7f95758d10a38c990e1804', 'spec/G03_SC_specifikacio_HU.md': '3b839a8de97971ca4b6f09e9543e35f0bf554a1f8abb53c7d1ba23da988b29fd'}
    text_docs = [
        "spec/G03_SC_decision_protocol_and_spec_EN.md",
        "spec/G03_SC_dontesi_jegyzokonyv_es_specifikacio_HU.md",
        "README_EN.md",
        "README_HU.md",
    ]
    doc_texts = {rel: (ROOT / rel).read_text(encoding="utf-8") for rel in text_docs}
    ok_se = (
        se.get("freeze_timestamp_cet") == "2027-01-01T18:00:11+01:00"
        and se.get("superseded_by") == "2027-01-01T18:11:29+01:00"
        and se.get("preserved_unchanged_outside_package") is True
        and se.get("files_sha256") == expected_se
        and len(se.get("substantive_differences", [])) == 8
        and all(h in txt for txt in doc_texts.values() for h in expected_se.values())
    )
    out.append(("consistency:superseded_earlier_freeze", ok_se, "earlier 18:00:11 CET freeze disclosed with three SHA-256 values"))

    cw = spec["known_results_at_freeze_time"].get("aborted_trial_crust_segment_width", {})
    stored_outer_width = math.log(float(diag["step1_identification"]["R_km"]) / max(float(k["r_km"]) for k in diag["eos_knots"]))
    ok_cw = (
        cw.get("informed_specification") is True
        and cw.get("five_point_onesided_fd4_fits") is False
        and abs(float(cw.get("segment_width_t", 0.0)) - stored_outer_width) < 1e-6
        and float(cw.get("segment_width_t", 0.0)) < 4.0 * float(cw.get("fd4_ht", 0.0))
        and all(("0.001397" in txt) or ("0,001397" in txt) for txt in doc_texts.values())
        and all("ValueError" in txt for txt in doc_texts.values())
    )
    out.append(("consistency:known_crust_width_finding", ok_cw, f"outer crust width from stored diagnosis={stored_outer_width:.6f}"))

    return out


def check_regularity_derivation() -> list[tuple[str, bool, str]]:
    """
    Checks EOS thermodynamic identities, SLy4 table continuity, the sound-speed jump and stored segment widths.
    It does not prove the background-to-M-to-component-jump chain, the nu/n class statement, or an FD4 remainder theorem.
    NO ODE or BVP solve is executed.
    """
    out = []

    # 1. Symbolic thermodynamic identities on any polytropic segment
    nb, K, G, a = sp.symbols("nb K Gamma a", positive=True)
    p = K * nb**G
    eps = (1 + a) * nb + p / (G - 1)
    h = sp.log((eps + p) / nb)

    dp_dnb = sp.diff(p, nb)
    deps_dnb = sp.diff(eps, nb)
    dh_dnb = sp.simplify(sp.diff(h, nb))

    dp_dh = sp.simplify(dp_dnb / dh_dnb)
    deps_dh = sp.simplify(deps_dnb / dh_dnb)
    cs2 = sp.simplify(dp_dnb / deps_dnb)
    d2p_dh2 = sp.simplify(sp.diff(dp_dh, nb) / dh_dnb)

    ok_dp = sp.simplify(dp_dh - (eps + p)) == 0
    ok_deps = sp.simplify(deps_dh - (eps + p) / cs2) == 0
    ok_cs2 = sp.simplify(cs2 - G * p / (eps + p)) == 0
    ok_d2p = sp.simplify(d2p_dh2 - (eps + p) * (1 + 1 / cs2)) == 0

    out.append(("regularity:sym_dp_dh_eq_eps_plus_p", ok_dp, "p(h) is C^1 across knots"))
    out.append(("regularity:sym_deps_dh_eq_eps_plus_p_over_cs2", ok_deps, r"eps(h) is C^0 \ C^1 across knots"))
    out.append(("regularity:sym_cs2_formula", ok_cs2, "cs2 = Gamma*p/(eps+p) jumps when Gamma jumps"))
    out.append(("regularity:sym_d2p_dh2_jumps", ok_d2p, "p''(h) = (eps+p)*(1 + 1/cs2) jumps"))

    # 2. Algebraic continuity & cs2 jump check on SLy4 EOS table (no solver!)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(ROOT / "inputs"))
    import tal_sgr_bvp_core as bvp  # noqa: E402

    eos = bvp.PiecewisePolytropeEOS.from_read2009("SLy4")
    max_p_jump = 0.0
    max_e_jump = 0.0
    min_cs2_rel_jump = float("inf")
    for i in range(1, 6):
        nb_b = float(eos.nb_bounds[i])
        gL, KL, aL = float(eos.gammas[i - 1]), float(eos.K_geom[i - 1]), float(eos.a_consts[i - 1])
        gR, KR, aR = float(eos.gammas[i]), float(eos.K_geom[i]), float(eos.a_consts[i])
        pL = KL * nb_b**gL
        pR = KR * nb_b**gR
        eL = (1.0 + aL) * nb_b + pL / (gL - 1.0)
        eR = (1.0 + aR) * nb_b + pR / (gR - 1.0)
        cs2L = gL * pL / (eL + pL)
        cs2R = gR * pR / (eR + pR)
        max_p_jump = max(max_p_jump, abs(pR - pL) / max(pL, 1e-300))
        max_e_jump = max(max_e_jump, abs(eR - eL) / max(eL, 1e-300))
        min_cs2_rel_jump = min(min_cs2_rel_jump, abs(cs2R - cs2L) / max(cs2L, cs2R))

    ok_eos = (max_p_jump < 1e-13) and (max_e_jump < 1e-13) and (min_cs2_rel_jump > 5e-3)
    out.append((
        "regularity:sly4_knot_jumps",
        ok_eos,
        f"max_p_rel_jump={max_p_jump:.2e}, max_e_rel_jump={max_e_jump:.2e}, min_cs2_rel_jump={min_cs2_rel_jump:.4f}",
    ))

    # 3. Segment width check from stored diagnosis v1.0.1 knot radii (no solver!)
    diag = json.loads((ROOT / "inputs/g03_diagnozis_results.json").read_text(encoding="utf-8"))
    R_km = float(diag["step1_identification"]["R_km"])
    knot_r = sorted(float(k["r_km"]) for k in diag["eos_knots"])
    t_edges = [math.log(1e-3)] + [math.log(r) for r in knot_r] + [math.log(R_km)]
    widths = [b - a for a, b in zip(t_edges[:-1], t_edges[1:])]
    min_w = min(widths)
    ok_widths = (min_w < 4.0e-3) and (min_w > 4.0e-5)
    out.append((
        "regularity:segment_widths_vs_4ht",
        ok_widths,
        f"min_seg_width={min_w:.6f} (< 4e-3 for ht=1e-3, > 4e-5 for ht=1e-5)",
    ))

    return out


def check_v11() -> list[tuple[str, bool, str]]:
    out = []
    v10 = ROOT / "spec/g03_sc_spec_and_criteria_v1_0.json"
    v11p = ROOT / "spec/g03_sc_spec_and_criteria_v1_1.json"
    h10 = sha256_file(v10)
    ok10 = h10 == "7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488"
    out.append(("v11:preserved_v1_0_json", ok10, h10))
    d = json.loads(v11p.read_text(encoding="utf-8"))
    label = "18:58 CET = 17:58 UTC"
    ok_label = (
        d["decision_time"]["label"] == label
        and d["decision_time"].get("operative_supplement_timestamp_label") == label
        and d["operative_supplement_2027-01-01_1858CET"]["dated"] == label
        and d["known_results_at_decision_time"]["decision_time"] == label
    )
    out.append(("v11:supplement_timestamp_label", ok_label, label))
    st = d["verifier_logs_statement"]
    ok_stmt = (
        "NOT a G03-SC numerical validation" in st["en"]
        and "Original G03 remains FAIL" in st["en"]
        and "No candidate computation is started" in st["en"]
        and "NEM a G03-SC numerikus validációja" in st["hu"]
        and "továbbra is FAIL" in st["hu"]
        and "nem indul" in st["hu"]
        and d["status"]["original_g03"] == "FAIL"
        and d["status"]["candidate_computation_started"] is False
    )
    out.append(("v11:verifier_logs_not_numerical_validation", ok_stmt, "logs are not numerical validation; G03 FAIL; no candidate start"))
    sup = d["operative_supplement_2027-01-01_1858CET"]
    ps = sup["point_set"]
    ok_pts = ps["interior_count"] == 5994 and ps["exterior_count"] == 993 and ps["dropping_points_afterwards_forbidden"] is True
    out.append(("v11:point_set", ok_pts, "5994 interior, 993 exterior, no later dropping"))
    fd = sup["fd4"]
    ok_fd = fd["h_t"] == 1e-5 and len(fd["selection_order"]) == 4 and fd["exterior_same_rule"] is True
    out.append(("v11:fd4_rule", ok_fd, "h_t=1e-5, four-step stencil selection"))
    yv = sup["fd4_y_values"]
    ok_y = yv["integrator"] == "DOP853" and yv["tested_dense_solution_not_called"] is True
    out.append(("v11:fd4_y_source", ok_y, "DOP853 endpoint sampling, tested interpolant not called"))
    ok_p05 = sup["p05"]["tolerance_sweep"]["s_fixed"] == 0.005 and sup["p05"]["step_sweep"]["tau_fixed"] == 1e-12
    out.append(("v11:p05_sweeps", ok_p05, "tolerance sweep s=0.005; step sweep tau=1e-12"))
    guards = [c["expected_guard"] for c in sup["p08"]["controls"]]
    ok_p08 = guards == [
        "PARTITION_STRUCTURE_GUARD",
        "STENCIL_COVERAGE_GUARD",
        "PARTITION_TRUE_KNOT_GUARD",
        "P02_RESIDUAL_THRESHOLD_GUARD",
    ] and sup["p08"]["arbitrary_exception_or_ValueError_is_not_success"] is True
    out.append(("v11:p08_guards", ok_p08, ",".join(guards)))
    docs = [
        "README_EN.md", "README_HU.md",
        "spec/G03_SC_decision_protocol_and_spec_v1_1_EN.md",
        "spec/G03_SC_dontesi_jegyzokonyv_es_specifikacio_v1_1_HU.md",
    ]
    texts = [(ROOT / rel).read_text(encoding="utf-8") for rel in docs]
    ok_docs = all(label in t for t in texts)
    ok_docs = ok_docs and all(("numerical validation" in t) or ("numerikus validációja" in t) for t in texts)
    ok_docs = ok_docs and all(("remains FAIL" in t) or ("remains **FAIL**" in t) or ("továbbra is FAIL" in t) or ("továbbra is **FAIL**" in t) for t in texts)
    out.append(("v11:docs_timestamp_and_verifier_statement", ok_docs, "label and verifier-log statement present"))
    pmc = d["planned_minimal_computation_list"]
    ok_m = pmc["execution_status"] == "NOT_RUN_REQUIRES_SEPARATE_AUTHOR_APPROVAL"
    out.append(("v11:planned_computations_not_run", ok_m, pmc["execution_status"]))
    return out


def verify_manifest() -> tuple[bool, str]:
    mf = ROOT / MANIFEST_NAME
    if not mf.is_file():
        return False, f"Missing manifest {MANIFEST_NAME}"
    lines = [ln.strip() for ln in mf.read_text(encoding="utf-8").splitlines() if ln.strip()]
    seen = set()
    entries = {}
    for ln in lines:
        parts = ln.split("  ", 1)
        if len(parts) != 2:
            return False, f"Malformed manifest line: {ln}"
        h, rel = parts
        if rel in seen:
            return False, f"Duplicate manifest entry: {rel}"
        seen.add(rel)
        entries[rel] = h

    disk_files = {
        p.relative_to(ROOT).as_posix()
        for p in ROOT.rglob("*")
        if p.is_file() and p != mf and "__pycache__" not in p.parts
    }
    missing = sorted(disk_files - seen)
    extra = sorted(seen - disk_files)
    if missing or extra:
        return False, f"Manifest file set mismatch: missing={missing}, extra={extra}"

    bad = []
    for rel, expected in sorted(entries.items()):
        actual = sha256_file(ROOT / rel)
        if actual != expected:
            bad.append(rel)
    if bad:
        return False, f"Hash mismatch for: {bad}"
    return True, f"{len(entries)}/{len(entries)} files verified"


def main() -> int:
    ap = argparse.ArgumentParser(description="Read-only verification of TAL R02a G03-SC Specification v1.1.")
    ap.add_argument("--skip-manifest", action="store_true", help="Skip SHA-256 manifest verification.")
    args = ap.parse_args()

    spec = json.loads((ROOT / "spec/g03_sc_spec_and_criteria_v1_0.json").read_text(encoding="utf-8"))
    checks = []
    checks.extend(check_reference_hashes(spec))
    checks.extend(check_spec_consistency(spec))
    checks.extend(check_regularity_derivation())
    checks.extend(check_v11())

    if not args.skip_manifest:
        ok_m, msg_m = verify_manifest()
        checks.append(("manifest:sha256", ok_m, msg_m))

    n_pass = sum(1 for _, ok, _ in checks if ok)
    for name, ok, detail in checks:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    print(f"Summary: {n_pass}/{len(checks)} checks passed (read-only; zero ODE/BVP solves).")
    print("The fresh read-only verifier logs are NOT a G03-SC numerical validation. Original G03 remains FAIL. No candidate computation is started.")
    return 0 if n_pass == len(checks) else 3


if __name__ == "__main__":
    raise SystemExit(main())
