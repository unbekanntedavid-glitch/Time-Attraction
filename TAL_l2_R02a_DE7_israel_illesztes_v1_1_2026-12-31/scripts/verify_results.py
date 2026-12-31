#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Independent verifier: checks pre-fixing log, recomputes in a temporary copy, verifies manifest,
and runs 20 negative controls (10 stored-data mutations + 10 running numeric injections)."""
from __future__ import annotations
import copy
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
from contextlib import ExitStack
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import numeric_negative

MANIFEST = "SHA256SUMS_DE7_israel_v1_1"

def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def validate_payload(data: dict, crit: dict):
    """Strict structural and value validation (used for real payload and stored-data negative controls)."""
    if not isinstance(data, dict):
        raise ValueError("payload not a dict")
    for req in ("symbolic_israel", "level1_israel", "level2_combined_israel", "numeric_crosscheck", "checks", "summary", "gate"):
        if req not in data:
            raise ValueError(f"missing section: {req}")
    checks = data["checks"]
    if not isinstance(checks, dict) or not checks:
        raise ValueError("checks missing or empty")
    for k, v in checks.items():
        if type(v) is not bool:
            raise ValueError(f"check {k} is not strict bool: {type(v).__name__}")
        if not v:
            raise ValueError(f"check {k} is False")
    if data["summary"]["subtask_checks_passed"] != len(checks) or not data["summary"]["subtask_checks_all_passed"]:
        raise ValueError("summary count mismatch")
    g03 = data["gate"]["inherited_G03"]
    defect = g03["shooting_pointwise_ode_defect"]
    if not (isinstance(defect, (int, float)) and type(defect) is not bool and math.isfinite(defect)):
        raise ValueError("non-finite G03 defect")
    thr = float(crit["inherited_gate"]["G03_shooting_ode_defect_threshold"])
    if type(g03["passed"]) is not bool or g03["passed"] != (defect <= thr):
        raise ValueError("G03 passed flag inconsistent with defect/threshold")
    # Spot-check key scientific fields exist and are non-empty
    if not data["level1_israel"]["records"]["general_jump"]["original"]["jump_K_trace"]:
        raise ValueError("empty level-1 jump_K_trace")
    if not data["level2_combined_israel"]["records"]["general_jump"]["all"]["jump_K_trace"]:
        raise ValueError("empty level-2 jump_K_trace")
    # IJ-01: label guard. general_jump ([gamma_ab] != 0) stores Q-type formal diagnostics only;
    # continuous-induced-metric configurations keep the bare EH+GHY 8*pi*S keys.
    s_keys = ("eight_pi_S_ab_pb", "eight_pi_S_trace", "eight_pi_S_sq")
    q_keys = ("Q_ab_pb_formal_diagnostic", "Q_trace_formal_diagnostic", "Q_sq_formal_diagnostic")
    l1r = data["level1_israel"]["records"]
    l2r = data["level2_combined_israel"]["records"]
    gj_recs = [l1r["general_jump"]["original"], l1r["general_jump"]["naive_difference"]] + [v for k, v in l2r["general_jump"].items() if k != "quantity_label"]
    for rec in gj_recs:
        if any(k in rec for k in s_keys) or not all(k in rec for k in q_keys if not (rec is l1r["general_jump"]["naive_difference"] and k != "Q_trace_formal_diagnostic")):
            raise ValueError("IJ-01 label guard: general_jump record key set inconsistent")
    cont_recs = [l1r[c]["original"] for c in ("flat_limit", "schwarzschild_limit", "spherical_shell_exact", "matched_metric")] + [v for k, v in l2r["matched_metric"].items() if k != "quantity_label"]
    for rec in cont_recs:
        if not all(k in rec for k in s_keys) or any(k in rec for k in q_keys):
            raise ValueError("IJ-01 label guard: continuous-metric record key set inconsistent")
    if "gamma_thth_e2" not in data["symbolic_israel"]["deformed_surface_induced_metric"]:
        raise ValueError("missing symbolic gamma_thth_e2")
    if "Jn_t_static" not in data["symbolic_israel"]["static_spherical_aether_flux"]:
        raise ValueError("missing symbolic Jn_t_static")

def run_stored_negative_controls(ref_data: dict, fresh_data: dict, crit: dict):
    """Ten stored-data negative controls verifying both schema checks and exact recomputation comparison."""
    def check_mutation(name, mut_fn):
        bad = copy.deepcopy(ref_data)
        mut_fn(bad)
        detected = False
        try:
            validate_payload(bad, crit)
            if bad != fresh_data:
                detected = True
        except (ValueError, KeyError, TypeError):
            detected = True
        if not detected:
            raise RuntimeError(f"Stored negative control {name} was NOT detected!")
        print(f"[negative control] {name}: detected")

    check_mutation("change_l1_jump_K_trace", lambda d: d["level1_israel"]["records"]["general_jump"]["original"]["jump_K_trace"].__setitem__("v0_e0", "999"))
    check_mutation("change_l2_combined_Q_trace", lambda d: d["level2_combined_israel"]["records"]["general_jump"]["all"]["Q_trace_formal_diagnostic"].__setitem__("v2_e1_s1", "1/7"))
    check_mutation("change_sym_gamma_thth_e2", lambda d: d["symbolic_israel"]["deformed_surface_induced_metric"].__setitem__("gamma_thth_e2", "0"))
    check_mutation("change_sym_aether_flux", lambda d: d["symbolic_israel"]["static_spherical_aether_flux"].__setitem__("Jn_t_static", "0"))
    check_mutation("NaN_in_G03", lambda d: d["gate"]["inherited_G03"].__setitem__("shooting_pointwise_ode_defect", float("nan")))
    check_mutation("missing_level2_combined", lambda d: d.pop("level2_combined_israel"))
    check_mutation("false_check", lambda d: d["checks"].__setitem__("sym_flat_limit_zero", False))
    check_mutation("remove_checks", lambda d: d["checks"].clear())
    check_mutation("change_G03_pass", lambda d: d["gate"]["inherited_G03"].__setitem__("passed", True))
    check_mutation("boolean_as_integer", lambda d: d["checks"].__setitem__("sym_flat_limit_zero", 1))

def verify_manifest():
    mp = ROOT / MANIFEST
    if not mp.exists():
        return
    for line in mp.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        h, rel = line.split("  ", 1)
        p = ROOT / rel
        if not p.exists() or _sha256(p) != h:
            raise RuntimeError(f"Manifest mismatch: {rel}")

def main():
    crit_path = ROOT / "inputs" / "acceptance_criteria_v1_0.json"
    log_path = ROOT / "inputs" / "acceptance_criteria_prefix_log.txt"
    res_path = ROOT / "results" / "de7_israel_illesztes.json"

    crit = json.loads(crit_path.read_text(encoding="utf-8"))
    if _sha256(crit_path) not in log_path.read_text(encoding="utf-8"):
        raise RuntimeError("acceptance_criteria_v1_0.json SHA-256 does not match prefix log!")

    stored = json.loads(res_path.read_text(encoding="utf-8"))
    validate_payload(stored, crit)
    verify_manifest()

    # Recompute in a clean temporary copy
    with ExitStack() as stack:
        td = Path(stack.enter_context(tempfile.TemporaryDirectory(prefix="de7_israel_ver_")))
        shutil.copytree(ROOT / "inputs", td / "inputs")
        shutil.copytree(ROOT / "scripts", td / "scripts")
        (td / "results").mkdir()
        r = subprocess.run([sys.executable, str(td / "scripts" / "compute.py")],
                           cwd=str(td), text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if r.returncode != 0:
            raise RuntimeError("Recomputation failed:\n" + r.stdout)
        fresh = json.loads((td / "results" / "de7_israel_illesztes.json").read_text(encoding="utf-8"))

    if stored != fresh:
        raise RuntimeError("Recomputed JSON differs from stored results/de7_israel_illesztes.json!")

    # 10 stored-data negative controls + 10 running numerical negative controls
    run_stored_negative_controls(stored, fresh, crit)
    _, restore = numeric_negative.run_numeric_negative_controls(stored["level1_israel"], stored["level2_combined_israel"], crit)
    for lab, rr in restore.items():
        print(f"[verify] restore {lab}: max_abs_err={rr['max_abs_err']:.6e}, max_scaled_err={rr['max_scaled_err']:.6e}, tolerance={rr['tolerance']:.1e}, abs_within_tol={rr['abs_within_tol']}, scaled_within_tol={rr['scaled_within_tol']}")

    n = stored["summary"]["subtask_checks_passed"]
    g03_status = stored["gate"]["inherited_G03"]["status"]
    print(f"[verify] recomputation agrees; {n} checks passed.")
    print(f"[verify] inherited G03: {g03_status} (unchanged)")
    sys.exit(0 if stored["gate"]["inherited_G03"]["passed"] else 2)

if __name__ == "__main__":
    main()
