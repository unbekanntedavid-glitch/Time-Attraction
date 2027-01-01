#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Verifier for DE7 surface variation v1.2 package.
Exit codes:
  0: all checks pass, stored result matches, negative controls caught, inherited G03 PASS (not expected)
  1: structural, runtime, manifest, criteria-hash, or negative-control error
  2: all checks pass, stored result matches, negative controls caught, inherited G03 FAIL (expected)
  3: recomputed result disagrees with stored results/de7_felulet_variacio.json (checked before G03)
"""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
import argparse
import hashlib
import json
import math
from pathlib import Path

import compute
import negative_controls

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_NAME = "SHA256SUMS_DE7_felulet_variacio_v1_2"
CRITERIA_REL = "inputs/acceptance_criteria_v1_2.json"
FLOAT_TOL = 1e-12

def compare_with_tolerance(a, b, tol: float = FLOAT_TOL, path: str = "$") -> tuple[bool, str]:
    """Compare JSON structures: exact for bool/int/str/None/keys, tolerance-based for floats."""
    if type(a) is bool or type(b) is bool:
        if type(a) is not type(b) or a != b:
            return False, f"bool mismatch at {path}: {a!r} vs {b!r}"
        return True, ""
    if isinstance(a, float) or isinstance(b, float):
        if not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
            return False, f"numeric type mismatch at {path}: {a!r} vs {b!r}"
        if not (math.isfinite(a) and math.isfinite(b)):
            return False, f"non-finite float at {path}: {a!r} vs {b!r}"
        if abs(float(a) - float(b)) > tol:
            return False, f"float mismatch at {path}: {a!r} vs {b!r} (diff={abs(float(a)-float(b))})"
        return True, ""
    if type(a) is not type(b):
        return False, f"type mismatch at {path}: {type(a).__name__} vs {type(b).__name__}"
    if isinstance(a, dict):
        if set(a.keys()) != set(b.keys()):
            return False, f"key mismatch at {path}: {sorted(set(a)-set(b))} / {sorted(set(b)-set(a))}"
        for k in sorted(a.keys()):
            ok, msg = compare_with_tolerance(a[k], b[k], tol=tol, path=f"{path}.{k}")
            if not ok:
                return False, msg
        return True, ""
    if isinstance(a, list):
        if len(a) != len(b):
            return False, f"list length mismatch at {path}: {len(a)} vs {len(b)}"
        for i, (x, y) in enumerate(zip(a, b)):
            ok, msg = compare_with_tolerance(x, y, tol=tol, path=f"{path}[{i}]")
            if not ok:
                return False, msg
        return True, ""
    if a != b:
        return False, f"value mismatch at {path}: {a!r} vs {b!r}"
    return True, ""

def check_manifest(root: Path) -> tuple[bool, str]:
    mp = root / MANIFEST_NAME
    if not mp.is_file():
        return False, f"missing manifest: {MANIFEST_NAME}"
    lines = [ln.strip() for ln in mp.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if not lines:
        return False, "empty manifest"
    seen = set()
    checked = 0
    for ln in lines:
        parts = ln.split(None, 1)
        if len(parts) != 2:
            return False, f"malformed manifest line: {ln}"
        expected_h, rel = parts[0], parts[1].lstrip("*")
        if rel in seen:
            return False, f"duplicate manifest entry: {rel}"
        seen.add(rel)
        fp = root / rel
        if not fp.is_file():
            return False, f"manifest file missing: {rel}"
        actual_h = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual_h != expected_h:
            return False, f"manifest hash mismatch for {rel}: expected {expected_h}, got {actual_h}"
        checked += 1
    return True, f"manifest OK ({checked}/{checked} files)"

def check_criteria_prefix(root: Path) -> tuple[bool, str]:
    crit_p = root / CRITERIA_REL
    log_p = root / "inputs" / "acceptance_criteria_prefix_log.txt"
    if not crit_p.is_file() or not log_p.is_file():
        return False, "missing acceptance criteria or prefix log"
    actual_h = hashlib.sha256(crit_p.read_bytes()).hexdigest()
    logged_h = None
    for ln in log_p.read_text(encoding="utf-8").splitlines():
        if ln.startswith("sha256:"):
            logged_h = ln.split(":", 1)[1].strip()
    if logged_h != actual_h:
        return False, f"criteria hash mismatch: logged {logged_h}, actual {actual_h}"
    return True, f"criteria hash OK ({actual_h[:16]}...)"

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--build-skip-manifest", action="store_true",
                    help="Skip manifest check ONLY when this switch is given AND the manifest file does not yet exist (never used by run_all.py).")
    ap.add_argument("--skip-cli-negatives", action="store_true",
                    help="Internal flag to avoid recursion during CLI negative-control subprocesses.")
    args = ap.parse_args()

    # 1. Manifest check (FV03-B: skipped ONLY if --build-skip-manifest AND manifest is missing!)
    manifest_exists = (ROOT / MANIFEST_NAME).is_file()
    effective_skip_manifest = bool(args.build_skip_manifest and not manifest_exists)
    if not effective_skip_manifest:
        if args.build_skip_manifest and manifest_exists:
            print("[verify] --build-skip-manifest ignored because manifest exists (FV03-B enforcement)", flush=True)
        ok_m, msg_m = check_manifest(ROOT)
        print(f"[verify] {msg_m}", flush=True)
        if not ok_m:
            return 1
    else:
        print("[verify] --build-skip-manifest active (manifest not yet created, build-time only)", flush=True)

    # 2. Pre-fixed acceptance criteria hash check
    ok_c, msg_c = check_criteria_prefix(ROOT)
    print(f"[verify] {msg_c}", flush=True)
    if not ok_c:
        return 1

    # 3. Recompute and compare against stored results/de7_felulet_variacio.json BEFORE G03!
    res_p = ROOT / "results" / "de7_felulet_variacio.json"
    if not res_p.is_file():
        print("[verify] ERROR: missing results/de7_felulet_variacio.json", flush=True)
        return 1
    stored = json.loads(res_p.read_text(encoding="utf-8"))
    fresh = compute.compute_payload()

    ok_cmp, msg_cmp = compare_with_tolerance(fresh, stored)
    if not ok_cmp:
        print(f"[verify] COMPARISON FAILURE (exit 3): recomputed payload disagrees with stored results/de7_felulet_variacio.json ({msg_cmp})", flush=True)
        return 3
    print(f"[verify] tolerance-aware JSON comparison OK ({fresh['summary']['passed_checks']}/{fresh['summary']['total_checks']} checks)", flush=True)

    if fresh["summary"]["failed_checks"]:
        print("[verify] ERROR: failed checks:", fresh["summary"]["failed_checks"], flush=True)
        return 1

    # 4. CLI negative controls
    if not args.skip_cli_negatives:
        cli_neg = negative_controls.run_verifier_cli_mutations(ROOT, skip_manifest_controls=effective_skip_manifest)
        for k, v in sorted(cli_neg.items()):
            print(f"[verify] negative control {k}: {'DETECTED' if v else 'MISSED'}", flush=True)
        if not all(cli_neg.values()):
            print("[verify] ERROR: one or more CLI negative controls missed", flush=True)
            return 1

    # 5. Inherited G03 gate (never masks comparison failure or structural errors)
    g03 = fresh["inherited_g03_gate"]
    print(f"[verify] inherited G03 status: {g03['status']} (defect={g03['shooting_pointwise_ode_defect']} > {g03['threshold']})", flush=True)
    if not g03["overall_g03_pass"]:
        return 2
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
