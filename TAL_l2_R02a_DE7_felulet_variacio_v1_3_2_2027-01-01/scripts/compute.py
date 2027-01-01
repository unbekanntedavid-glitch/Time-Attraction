#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Main computation driver for TAL R02a DE7 surface variation v1.3 package."""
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

def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def compute_payload() -> dict:
    inputs_dir = ROOT / "inputs"
    israel_p = inputs_dir / "israel_v1_2_reference_summary.json"
    m5d_p = inputs_dir / "m5d_reference_star_v1_1.json"
    crit_p = inputs_dir / "acceptance_criteria_v1_3.json"
    israel_ref = json.loads(israel_p.read_text(encoding="utf-8"))
    m5d_ref = json.loads(m5d_p.read_text(encoding="utf-8"))
    g03 = m5d_ref["g03_acceptance"]

    input_hashes = {
        "israel_v1_2_reference_summary.json": _sha256(israel_p),
        "m5d_reference_star_v1_1.json": _sha256(m5d_p),
        "acceptance_criteria_v1_3.json": _sha256(crit_p),
    }

    step1 = decision_inventory.run()
    step2a = covariant_variation.run()
    step2b = ansatz_verification.run(israel_ref)
    step3 = closure_analysis.run()
    neg_math = negative_controls.run_mathematical_and_structural_mutations()

    checks = {}
    for prefix, block in (
        ("step1", step1["checks"]),
        ("step2a", step2a["checks"]),
        ("step2b", step2b["checks"]),
        ("step3", step3["checks"]),
        ("neg_math", neg_math),
    ):
        for k, v in block.items():
            checks[f"{prefix}__{k}"] = bool(v)

    return {
        "package": "TAL_l2_R02a_DE7_felulet_variacio_v1_3_2027-01-01",
        "version": "1.3",
        "date": "2027-01-01",
        "author": "Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)",
        "license": "CC BY-NC 4.0 International",
        "scope_flags": {
            "stellar_solution_performed": False,
            "eos_grid_performed": False,
            "gw_fit_performed": False,
            "branch_selection": False,
            "ranking_or_recommendation": False,
            "new_D_number_invented": False,
            "g03_closed_by_this_work": False,
            "role": "same-author internal control (covariant + direct component-level EL derivation), NOT external independent validation",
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
