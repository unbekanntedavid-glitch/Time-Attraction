#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""TAL R02a DE7: combined KA-2 level-2 x eps2 (O(s^2, eps2^1)) and level-1 O(v^6, eps2^2) calculation."""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
import hashlib
import json
from pathlib import Path

import symbolic_eps2
import level1_eps2
import level2_combined
import numeric_crosscheck
from fields import limiting_cases

ROOT = Path(__file__).resolve().parent.parent

def main():
    m5d = json.loads((ROOT / "inputs" / "m5d_reference_star_v1_1.json").read_text(encoding="utf-8"))
    v11_ref = json.loads((ROOT / "inputs" / "de7_l2_bulk_v1_1_reference.json").read_text(encoding="utf-8"))
    criteria = json.loads((ROOT / "inputs" / "acceptance_criteria_v1_0.json").read_text(encoding="utf-8"))
    checks = {}

    sym = symbolic_eps2.run()
    checks.update(sym.pop("checks"))
    print("[symbolic] O(eps2^2) EH and 3D boundary geometry done", flush=True)

    l1 = level1_eps2.run(v11_ref)
    checks.update(l1.pop("checks"))
    print("[level 1] O(v^6, eps2^2) done", flush=True)

    l2 = level2_combined.run(v11_ref)
    checks.update(l2.pop("checks"))
    print("[level 2] combined O(v^6, s^2, eps2^1) done", flush=True)

    num1, num1_checks = numeric_crosscheck.run_level1(l1["records"], criteria)
    checks.update(num1_checks)
    print("[numeric] level-1 2D FFT crosscheck done", flush=True)

    num2, num2_checks = numeric_crosscheck.run_level2(l2, criteria, include_stability=True)
    checks.update(num2_checks)
    print("[numeric] level-2 combined 3D FFT crosscheck done", flush=True)

    checks.update(limiting_cases())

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
            branch_selection=False,
            ranking=False,
            new_D_number=False,
            d4_selection=False,
            role="internal control, not external independent validation",
        ),
        conventions=dict(
            density="Each stored bulk density includes sin(theta). I1-I4 are density-weighted aether invariants; K_ae = -c1*I1 - c2*I2 - c3*I3 + c4*I4.",
            ghy_bare="Bare GHY density K*sqrt(|gamma|) on constant r, without an overall factor 2, matching DE7 l=2 bulk v1.1.",
            d4_ref_kov="Illustrative 3D-diffeomorphism-covariant diagnostic K0_diag[gamma] = sqrt(2*R3[gamma]) (equals 2/r in flat space and Schwarzschild); canonical (Ref-K0) remains open.",
            d4_ref_mink="Spherical reference K0=2/r applies at eps2=0, s=0; at eps2!=0 (H0!=0) the smooth 4D flat Minkowski embedding faces the nonzero Gauss obstruction recorded in gauss_obstruction_tf, so no Minkowski-subtracted value is fabricated at eps2!=0.",
            taylor_coefficients="Quadratic entries (eps2^2 or s^2) are Taylor coefficients c; the corresponding second partial derivative is 2c.",
            coefficient_keys="vN_eM denotes v**N * eps2**M; vN_eM_sK denotes v**N * eps2**M * s**K.",
            test_fields="Prescribed off-shell length-dimension test profiles matching DE7 l=2 bulk v1.1, not solutions of stellar field equations.",
        ),
        symbolic_eps2=sym,
        level1_eps2=l1,
        level2_combined=l2,
        numerical_crosscheck=dict(
            level1_eps2=num1,
            level2_combined=num2,
        ),
        acceptance_criteria_ref=dict(file="inputs/acceptance_criteria_v1_0.json", fixed_at_utc_plus_1=criteria["fixed_at_utc_plus_1"]),
        subtask_checks_all_passed=all(checks.values()),
        inherited_g03=g03,
        input_sha256=input_hashes,
        checks={k: bool(v) for k, v in checks.items()},
    )
    out = ROOT / "results" / "de7_kombinalt_l2_eps2.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    failed = [k for k, v in checks.items() if not v]
    print(f"[compute] checks: {len(checks)-len(failed)}/{len(checks)}; failed: {failed}", flush=True)
    if failed:
        return 1
    return 0 if g03["overall_g03_pass"] else 2

if __name__ == "__main__":
    raise SystemExit(main())
