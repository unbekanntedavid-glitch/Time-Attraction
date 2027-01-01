#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""TAL R02a DE7: O(v^6, s^2, eps2^2) mixed-term bookkeeping (EH + aether + GHY, bulk and boundary separately,
both KA-2 levels in parallel, both prescribed surface options xi2=0 and xi2=1/4 in parallel)."""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
import hashlib
import json
from pathlib import Path

import level1_s0_e2
import level2_s2e22
import numeric_crosscheck
import mixed_coverage
from fields import limiting_cases

ROOT = Path(__file__).resolve().parent.parent

def main():
    m5d = json.loads((ROOT / "inputs" / "m5d_reference_star_v1_1.json").read_text(encoding="utf-8"))
    v11_ref = json.loads((ROOT / "inputs" / "de7_l2_bulk_v1_1_reference.json").read_text(encoding="utf-8"))
    komb_ref = json.loads((ROOT / "inputs" / "de7_kombinalt_l2_eps2_v1_0_reference.json").read_text(encoding="utf-8"))
    criteria = json.loads((ROOT / "inputs" / "acceptance_criteria_v1_0.json").read_text(encoding="utf-8"))
    checks = {}

    l1 = level1_s0_e2.run(komb_ref)
    checks.update(l1.pop("checks"))
    l1_raw_orig = l1.pop("_raw_orig")
    print("[level 1] s=0, O(v^6, eps2^2) on xi2=0 and xi2=1/4 done", flush=True)

    l2 = level2_s2e22.run(l1_raw_orig, v11_ref, komb_ref)
    checks.update(l2.pop("checks"))
    print("[level 2] O(v^6, s^2, eps2^2) mixed terms on xi2=0 and xi2=1/4 done", flush=True)

    num1, num1_checks = numeric_crosscheck.run_level1(l1["records"], criteria)
    checks.update(num1_checks)
    print("[numeric] level-1 2D FFT crosscheck done", flush=True)

    num2, num2_checks = numeric_crosscheck.run_level2(l2["records"], criteria, include_stability=True)
    checks.update(num2_checks)
    print("[numeric] level-2 3D FFT + mpmath (wp=30/40/60) stability sweeps done", flush=True)

    checks.update(limiting_cases())

    mixed = mixed_coverage.build(l1["records"], l2, criteria, numeric_crosscheck.CAPTURE)
    print(f"[mixed] added per-monomial checks: {sum(1 for v in mixed['checks'].values() if v is True)} passed of {mixed['added_checks']}", flush=True)

    g03 = m5d["g03_acceptance"]
    input_hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                    for p in sorted((ROOT / "inputs").iterdir()) if p.is_file()}

    result = dict(
        version="1.0",
        date="2026-12-31",
        author="Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)",
        license="CC BY-NC 4.0",
        scope=dict(
            de6="partially carried out, not closed",
            de7="partially carried out, not closed",
            sigma_A_3="open",
            stellar_perturbation_solved=False,
            stellar_matching_claimed=False,
            branch_selection=False,
            ranking=False,
            new_D_number=False,
            d4_selection=False,
            xi2_selection=False,
            role="same-author internal control, not external independent validation",
        ),
        conventions=dict(
            density="Each stored bulk density includes sin(theta). I1-I4 are density-weighted aether invariants; K_ae = -c1*I1 - c2*I2 - c3*I3 + c4*I4.",
            bulk_boundary_separation="Bulk densities (EH, I1-I4) and boundary densities (bare GHY K*sqrt(|gamma|), GHY_ref_kov_diag, K0_ref_kov_diag, gauss_tf, R3_gamma, sqrt_gamma) are stored in separate sub-dictionaries. Gauss-Codazzi identity K*sqrt(|gamma|) == norm_F * d_mu(sqrt(-g)*n^mu) verified algebraically to zero; zero double counting.",
            surface_treatment="Prescribed surface r_Sigma(theta) = r0 + eps2*xi2*P2(cos(theta)) evaluated in parallel for xi2=0 and xi2=1/4 without choosing or ranking; not a matched stellar surface.",
            d4_ref_kov="Illustrative 3D-diffeomorphism-covariant diagnostic K0_diag[gamma] = sqrt(2*R3[gamma]) (equals 2/r in flat space and Schwarzschild); canonical (Ref-K0) remains open.",
            d4_ref_mink="Spherical reference K0=2/r applies at eps2=0, s=0; at eps2!=0 (H0!=0) the smooth 4D flat Minkowski embedding faces the nonzero Gauss obstruction recorded in gauss_tf, so no Minkowski-subtracted value is fabricated at eps2!=0.",
            taylor_coefficients="Every v^n eps2^j s^i coefficient is tracked separately under key vN_eM_sK. Quadratic s^2 and eps2^2 entries are Taylor coefficients c (second partial derivative is 2c; mixed s^2 eps2^2 fourth partial derivative is 4c).",
            reductions="Exact s=0, eps2=0, and eps2<=1 reductions are necessary boundary checks and do NOT verify the O(s^1 eps2^2) or O(s^2 eps2^2) mixed terms.",
            test_fields="Prescribed off-shell length-dimension test profiles matching DE7 l=2 bulk v1.1 and combined v1.0, not solutions of stellar field equations.",
        ),
        level1_s0_e2=l1,
        level2_s2e22=l2,
        numerical_crosscheck=dict(
            level1_2d_fft=num1,
            level2_3d_fft_and_mpmath=num2,
        ),
        mixed_term_coverage=mixed,
        acceptance_criteria_ref=dict(
            file="inputs/acceptance_criteria_v1_0.json",
            prefix_log="inputs/acceptance_criteria_prefix_log.txt",
            fixed_at_utc_plus_1=criteria["fixed_at_utc_plus_1"],
        ),
        subtask_checks_all_passed=all(checks.values()),
        inherited_g03=g03,
        input_sha256=input_hashes,
        checks={k: bool(v) for k, v in checks.items()},
    )
    out = ROOT / "results" / "de7_s2e22.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    failed = [k for k, v in checks.items() if not v]
    print(f"[compute] checks: {len(checks)-len(failed)}/{len(checks)}; failed: {failed}", flush=True)
    added = mixed["checks"]
    added_failed = [k for k, v in added.items() if v is not True]
    print(f"[compute] added per-monomial checks: {len(added)-len(added_failed)}/{len(added)}; failed: {added_failed[:12]}", flush=True)
    if failed or added_failed:
        return 1
    return 0 if g03["overall_g03_pass"] else 2

if __name__ == "__main__":
    import warnings
    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter("always")
        rc = main()
    for w in recorded:
        print(f"[compute] unexpected warning: {Path(w.filename).name}:{w.lineno}: {w.category.__name__}: {w.message}", file=sys.stderr)
    print(f"[compute] warnings in normal computation: {len(recorded)}", flush=True)
    raise SystemExit(1 if recorded else rc)
