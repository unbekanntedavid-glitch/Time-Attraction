#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Master compute script for DE7 surface variation and junction conditions to O(v^6, s^2, eps2^2).
Derivation only: no stellar computation, no EOS grid, no GW fit, no author branch selection."""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
import hashlib
import json
from pathlib import Path

import decision_inventory
import covariant_variation
import ansatz_verification
import closure_analysis
import negative_controls

ROOT = Path(__file__).resolve().parent.parent

def compute_payload() -> dict:
    m5d = json.loads((ROOT / "inputs" / "m5d_reference_star_v1_1.json").read_text(encoding="utf-8"))
    israel_ref = json.loads((ROOT / "inputs" / "israel_v1_2_reference_summary.json").read_text(encoding="utf-8"))

    step1 = decision_inventory.run()
    step2a = covariant_variation.run()
    step2b = ansatz_verification.run(israel_ref)
    step3 = closure_analysis.run()
    neg_math = negative_controls.run_mathematical_and_structural_mutations()

    checks = {}
    checks.update(step1["checks"])
    checks.update(step2a["checks"])
    checks.update(step2b["checks"])
    checks.update(step3["checks"])
    checks.update(neg_math)

    g03 = m5d["g03_acceptance"]
    input_hashes = {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted((ROOT / "inputs").iterdir())
        if p.is_file()
    }

    return {
        "package": "TAL_l2_R02a_DE7_felulet_variacio_v1_0",
        "version": "1.0",
        "date": "2027-01-01",
        "author": "Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)",
        "license": "CC BY-NC 4.0",
        "scope": {
            "phase": "DE7: surface variation and junction conditions to O(v^6, s^2, eps2^2)",
            "derivation_only": True,
            "stellar_computation_performed": False,
            "eos_grid_performed": False,
            "gw_fit_performed": False,
            "branch_selection": False,
            "ranking_or_recommendation": False,
            "new_D_number_invented": False,
            "g03_closed_by_this_work": False,
            "role": "same-author internal control (covariant + direct component derivation), NOT external independent validation",
        },
        "input_hashes": input_hashes,
        "step1_decision_inventory": step1,
        "step2a_covariant_variation": step2a,
        "step2b_ansatz_verification": step2b,
        "step3_closure_analysis": step3,
        "mathematical_negative_controls": neg_math,
        "inherited_g03_gate": {
            "source": "inputs/m5d_reference_star_v1_1.json",
            "overall_g03_pass": bool(g03["overall_g03_pass"]),
            "shooting_pointwise_ode_defect": g03["checks"]["shooting_pointwise_ode_defect"]["value"],
            "threshold": g03["checks"]["shooting_pointwise_ode_defect"]["threshold"],
            "status": "PASS" if g03["overall_g03_pass"] else "FAIL",
        },
        "summary": {
            "total_checks": len(checks),
            "passed_checks": sum(1 for v in checks.values() if v is True),
            "failed_checks": [k for k, v in checks.items() if v is not True],
        },
        "checks": checks,
    }

def main() -> int:
    payload = compute_payload()
    out_p = ROOT / "results" / "de7_felulet_variacio.json"
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    s = payload["summary"]
    print(f"[compute] wrote {out_p.name}: {s['passed_checks']}/{s['total_checks']} checks PASS; inherited G03={payload['inherited_g03_gate']['status']}", flush=True)
    if s["failed_checks"]:
        print("[compute] FAILED:", s["failed_checks"], flush=True)
        return 1
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
