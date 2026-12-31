#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Recompute the calculation in a temporary copy, compare all stored fields, check manifest and negative controls."""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
import argparse
import copy
import hashlib
import json
import math
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULT = Path("results/de7_kombinalt_l2_eps2.json")
MANIFEST_NAME = "SHA256SUMS_DE7_kombinalt_v1_0"

def compare(a, b, path=""):
    if type(a) is not type(b):
        return [f"{path}: type mismatch"]
    if isinstance(a, dict):
        errors = []
        if set(a) != set(b):
            errors.append(f"{path}: key mismatch")
        for k in sorted(set(a) & set(b)):
            errors.extend(compare(a[k], b[k], path + "/" + k))
        return errors
    if isinstance(a, list):
        if len(a) != len(b):
            return [f"{path}: length mismatch"]
        errors = []
        for i, (x, y) in enumerate(zip(a, b)):
            errors.extend(compare(x, y, f"{path}/{i}"))
        return errors
    if isinstance(a, float) and (not math.isfinite(a) or not math.isfinite(b)):
        return [f"{path}: non-finite value"]
    return [] if a == b else [f"{path}: value mismatch"]

def validate(stored, fresh):
    errors = compare(stored, fresh)
    if not isinstance(stored, dict):
        return errors + ["result is not an object"]
    checks = stored.get("checks")
    if not isinstance(checks, dict) or not checks:
        errors.append("missing checks")
    else:
        for k, v in checks.items():
            if v is not True:
                errors.append(f"check failed: {k}")
    g = stored.get("inherited_g03")
    inp = json.loads((ROOT / "inputs" / "m5d_reference_star_v1_1.json").read_text(encoding="utf-8"))
    if g != inp["g03_acceptance"]:
        errors.append("inherited G03 differs from input")
    if stored.get("subtask_checks_all_passed") is not True:
        errors.append("subtask_checks_all_passed is not True")
    return errors

def manifest_check():
    mf = ROOT / MANIFEST_NAME
    if not mf.exists():
        return [f"missing {MANIFEST_NAME}"]
    errors = []
    entries = {}
    for line in mf.read_text(encoding="utf-8").splitlines():
        parts = line.split("  ", 1)
        if len(parts) != 2:
            errors.append("malformed manifest line"); continue
        h, name = parts
        p = Path(name)
        if p.is_absolute() or ".." in p.parts or name in entries:
            errors.append(f"invalid manifest path: {name}"); continue
        entries[name] = h
        target = ROOT / p
        if not target.is_file() or hashlib.sha256(target.read_bytes()).hexdigest() != h:
            errors.append(f"manifest mismatch: {name}")
    actual = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*")
              if p.is_file() and p != mf and "__pycache__" not in p.parts}
    if actual != set(entries):
        errors.append("manifest file set mismatch: " + str(sorted(actual.symmetric_difference(entries))))
    return errors

def mutate(data, name):
    d = copy.deepcopy(data)
    if name == "change_l1_e2_EH":
        d["level1_eps2"]["records"]["case0_all"]["naive_difference"]["EH"]["v6_e2"] = "0"
    elif name == "change_l2_combined_EH":
        d["level2_combined"]["differences"]["case0_all"]["EH"]["v6_e1_s2"] = "0"
    elif name == "change_d4_gauss_tf":
        d["level1_eps2"]["records"]["case0_all"]["d4_diagnostics"]["gauss_obstruction_tf"]["v0_e1"] = "0"
    elif name == "change_d4_K0_diag":
        d["level2_combined"]["differences"]["case0_all"]["GHY_ref_kov_diag"]["v0_e1_s1"] = "0"
    elif name == "NaN_in_G03":
        d["inherited_g03"]["checks"]["shooting_pointwise_ode_defect"]["value"] = float("nan")
    elif name == "missing_level2_combined":
        del d["level2_combined"]
    elif name == "false_check":
        d["checks"][next(iter(d["checks"]))] = False
    elif name == "remove_checks":
        d["checks"] = {}
    elif name == "change_G03_pass":
        d["inherited_g03"]["overall_g03_pass"] = True
    elif name == "boolean_as_integer":
        d["checks"][next(iter(d["checks"]))] = 1
    return d

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test-negative", action="store_true")
    args = ap.parse_args()
    stored = json.loads((ROOT / RESULT).read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory(prefix="tal_de7_komb_") as tmp:
        temp = Path(tmp)
        shutil.copytree(ROOT / "scripts", temp / "scripts", ignore=shutil.ignore_patterns("__pycache__"))
        shutil.copytree(ROOT / "inputs", temp / "inputs")
        p = subprocess.run([sys.executable, str(temp / "scripts" / "compute.py")], cwd=temp)
        if p.returncode not in (0, 2):
            print("[verify] recomputation failed")
            return 1
        fresh = json.loads((temp / RESULT).read_text(encoding="utf-8"))
    errors = validate(stored, fresh)
    errors += manifest_check()
    if args.self_test_negative:
        names = [
            "change_l1_e2_EH", "change_l2_combined_EH", "change_d4_gauss_tf", "change_d4_K0_diag",
            "NaN_in_G03", "missing_level2_combined", "false_check", "remove_checks",
            "change_G03_pass", "boolean_as_integer",
        ]
        for name in names:
            detected = bool(validate(mutate(stored, name), fresh))
            print(f"[negative control] {name}: {'detected' if detected else 'NOT detected'}")
            if not detected:
                errors.append(f"negative control not detected: {name}")
        sys.path.insert(0, str(ROOT / "scripts"))
        import numeric_negative
        criteria = json.loads((ROOT / "inputs" / "acceptance_criteria_v1_0.json").read_text(encoding="utf-8"))
        errors.extend(numeric_negative.run_controls(fresh, criteria))
    if errors:
        for e in errors:
            print("[verify]", e)
        return 1
    print(f"[verify] recomputation agrees; {len(stored['checks'])} checks passed.")
    g03 = stored["inherited_g03"]["overall_g03_pass"]
    print("[verify] inherited G03:", "PASS" if g03 else "FAIL (unchanged)")
    return 0 if g03 else 2

if __name__ == "__main__":
    raise SystemExit(main())
