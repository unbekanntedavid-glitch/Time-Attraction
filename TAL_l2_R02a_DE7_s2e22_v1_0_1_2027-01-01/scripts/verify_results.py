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
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULT = Path("results/de7_s2e22.json")
MANIFEST_NAME = "SHA256SUMS_DE7_s2e22_v1_0_1"

FLOAT_TOLERANCES = json.loads((ROOT / "inputs" / "verifier_float_tolerances.json").read_text(encoding="utf-8"))

FLOAT_GROUPS = (
    "level1_float64",
    "level2_A",
    "level2_B",
    "level2_C_EH",
    "level2_C_aether",
    "level2_C_boundary",
    "level2_float64_raw",
    "stability_A_B",
    "stability_A_C_EH",
    "stability_A_C_aether",
    "stability_A_C_boundary",
    "stability_A_mpmath40",
    "mpmath_deviations",
    "precision_wp30_wp40",
    "precision_wp40_wp60",
    "scales",
    "settings",
    "inherited_g03",
)

def float_group(path):
    parts = path.strip("/").split("/")
    leaf = parts[-1]
    quantity = parts[-2] if len(parts) > 1 else ""
    def shifted(prefix):
        if quantity == "EH":
            return prefix + "_EH"
        if quantity in ("I1", "I2", "I3", "I4"):
            return prefix + "_aether"
        if quantity in ("GHY", "GHY_ref_kov_diag"):
            return prefix + "_boundary"
        raise ValueError(f"ungrouped floating-point value: {path}")
    if parts[0] == "mixed_term_coverage":
        leaf = parts[-1]
        if leaf == "scale":
            return "scales"
        if leaf == "limit":
            return "settings"
        # Row values are stored as rows/<i>/numeric/<label>/<quantity>/<field>.
        # Summary maxima are stored as summary/blocks/<block>/<label>/<field> and
        # aggregate several quantities, so they use the loosest existing tolerance
        # of that label. The per-monomial row values remain checked in their own groups.
        if len(parts) >= 3 and parts[1] == "rows":
            label = parts[-3]
            quantity = parts[-2]
        elif len(parts) >= 3 and parts[1] == "summary":
            label = parts[-2]
            quantity = ""
        else:
            raise ValueError(f"ungrouped floating-point value: {path}")
        if label == "exact_orig_eq_tilde":
            return "settings"
        if label == "float64_A":
            return "level2_A"
        if label in ("float64_orig", "float64_tilde"):
            return "level1_float64"
        if label == "float64_B":
            return "level2_B"
        if label == "float64_C":
            if quantity == "":
                return "level2_C_EH"
            return shifted("level2_C")
        if label == "stability_A_vs_B":
            return "stability_A_B"
        if label == "stability_A_vs_C":
            if quantity == "":
                return "stability_A_C_EH"
            return shifted("stability_A_C")
        if label == "stability_A_vs_mpmath40":
            return "stability_A_mpmath40"
        if label.startswith("mpmath_"):
            return "mpmath_deviations"
        if label == "precision_wp30_vs_wp40":
            return "precision_wp30_wp40"
        if label == "precision_wp40_vs_wp60":
            return "precision_wp40_wp60"
        raise ValueError(f"ungrouped floating-point value: {path}")
    if parts[0] == "inherited_g03":
        return "inherited_g03"
    if parts[0] == "numerical_crosscheck":
        if "settings" in parts:
            return "settings"
        if leaf == "scale":
            return "scales"
        if "isolated_precision_wp30_vs_wp40" in parts:
            return "precision_wp30_wp40"
        if "isolated_precision_wp40_vs_wp60" in parts:
            return "precision_wp40_wp60"
        if "inter_setting_stability" in parts:
            label = parts[parts.index("inter_setting_stability") + 1]
            if label == "A_vs_B_sample_sweep":
                return "stability_A_B"
            if label == "A_vs_C_radius_sweep":
                return shifted("stability_A_C")
            if label == "A_vs_mpmath40":
                return "stability_A_mpmath40"
        if "level1_2d_fft" in parts:
            return "level1_float64"
        if "D_mpmath" in parts:
            return "mpmath_deviations"
        if "raw_deviations_e2_s_ge_1" in parts:
            return "level2_float64_raw"
        if "settings_results" in parts:
            setting = parts[parts.index("settings_results") + 1]
            if setting == "A_baseline":
                return "level2_A"
            if setting == "B_higher_samples":
                return "level2_B"
            if setting == "C_shifted_radii":
                return shifted("level2_C")
    raise ValueError(f"ungrouped floating-point value: {path}")

def deviation_report(stored, fresh):
    report = {g: dict(count=0, changed=0, max_abs=0.0, max_rel=0.0, max_abs_path="", max_rel_path="") for g in FLOAT_GROUPS}
    def walk(a, b, path):
        if isinstance(a, dict) and isinstance(b, dict):
            for k in sorted(set(a) & set(b)):
                walk(a[k], b[k], path + "/" + k)
        elif isinstance(a, list) and isinstance(b, list):
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, path + "/" + str(i))
        elif type(a) is float and type(b) is float:
            if not (math.isfinite(a) and math.isfinite(b)):
                return
            g = report[float_group(path)]
            d = abs(a - b)
            den = max(abs(a), abs(b))
            rel = d / den if den else 0.0
            g["count"] += 1
            g["changed"] += int(d != 0)
            if d > g["max_abs"]:
                g["max_abs"] = d
                g["max_abs_path"] = path
            if rel > g["max_rel"]:
                g["max_rel"] = rel
                g["max_rel_path"] = path
    walk(stored, fresh, "")
    return report

def float_tolerance(path):
    return FLOAT_TOLERANCES["groups"][float_group(path)]

def exit_code(structural_errors, comparison_errors, g03):
    """0 reproduction OK and G03 pass; 2 reproduction OK and inherited G03 FAIL;
    3 result comparison failure; 1 execution, structural, manifest, criteria-hash
    or negative-control failure. Structural failures take precedence over comparison failures."""
    if structural_errors:
        return 1
    if comparison_errors:
        return 3
    return 0 if g03["overall_g03_pass"] is True else 2

def print_deviations(stored, fresh):
    print("[verify] float deviations, recomputed vs stored (relative = abs(a-b)/max(abs(a),abs(b)), 0 if both zero):", flush=True)
    for g, v in deviation_report(stored, fresh).items():
        print("[verify] " + json.dumps({"group": g, **v}, sort_keys=True), flush=True)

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
    if isinstance(a, float):
        if not math.isfinite(a) or not math.isfinite(b):
            return [f"{path}: non-finite value"]
        try:
            tol = float_tolerance(path)
        except ValueError as exc:
            return [str(exc)]
        limit = max(float(tol["abs_tol"]), float(tol["rel_tol"]) * max(abs(a), abs(b)))
        return [] if abs(a - b) <= limit else [f"{path}: float value mismatch ({a} vs {b})"]
    return [] if a == b else [f"{path}: value mismatch"]

def numerical_limits(data):
    """Independently check stored or recomputed numerical summaries against the acceptance criteria."""
    errors = []
    criteria = json.loads((ROOT / "inputs" / "acceptance_criteria_v1_0.json").read_text(encoding="utf-8"))
    tols = criteria["numeric_crosscheck_tolerances"]
    stab = criteria["stability_between_settings"]
    try:
        num = data["numerical_crosscheck"]
        l1 = num["level1_2d_fft"]["records"]
        l2 = num["level2_3d_fft_and_mpmath"]
        sr = l2["settings_results"]
        base = sr["A_baseline"]["records"]
        items = []

        def add(label, recs, tol, scales=None):
            for sec in ("bulk", "boundary"):
                for key in (("EH", "I1", "I2", "I3", "I4") if sec == "bulk" else ("GHY", "GHY_ref_kov_diag")):
                    rec = recs[sec][key]
                    sc = rec["scale"] if scales is None else scales[sec][key]["scale"]
                    ab, scaled = rec["max_absolute_difference"], rec["max_scaled_difference"]
                    vals = (ab, scaled, sc)
                    if any(isinstance(v, float) and not math.isfinite(v) for v in vals):
                        # A non-finite stored or recomputed float is a result-comparison failure
                        # (reported by compare() as "non-finite value", exit code 3), not a structural error.
                        pass
                    elif not all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) for v in vals):
                        errors.append(f"{label}/{sec}/{key}: non-finite numerical summary")
                    elif sc < 1 or ab < 0 or scaled < 0:
                        errors.append(f"{label}/{sec}/{key}: invalid numerical summary")
                    # Stored summaries are rounded to six significant digits.
                    elif ab > tol * sc * (1 + 1e-5) or scaled > tol * (1 + 1e-5):
                        errors.append(f"{label}/{sec}/{key}: acceptance tolerance exceeded")

        for tag, modes in l1.items():
            for mode, recs in modes.items():
                add(f"level1/{tag}/{mode}", recs, float(tols["level1_2d_fft_float64_max_scaled_difference"]))
        for setting, key in (
            ("A_baseline", "level2_float64_A_baseline_max_scaled_difference"),
            ("B_higher_samples", "level2_float64_B_higher_samples_max_scaled_difference"),
            ("C_shifted_radii", "level2_float64_C_shifted_radii_max_scaled_difference"),
        ):
            for tag, recs in sr[setting]["records"].items():
                add(f"{setting}/{tag}", recs, float(tols[key]))
        for wp, block in sr["D_mpmath"].items():
            for tag, recs in block["records"].items():
                add(f"D_mpmath/{wp}/{tag}", recs, float(tols[f"level2_mpmath_{wp}_max_scaled_difference"]))
        mapping = {
            "A_vs_B_sample_sweep": "float64_A_vs_B_sample_sweep_max_scaled_difference",
            "A_vs_C_radius_sweep": "float64_A_vs_C_radius_sweep_max_scaled_difference",
            "A_vs_mpmath40": "float64_A_vs_mpmath40_max_scaled_difference",
            "isolated_precision_wp30_vs_wp40": "isolated_precision_wp30_vs_wp40_max_scaled_difference",
            "isolated_precision_wp40_vs_wp60": "isolated_precision_wp40_vs_wp60_max_scaled_difference",
        }
        stability = l2["inter_setting_stability"]
        if set(stability) != set(mapping):
            errors.append("stability sweep set mismatch")
        for label, key in mapping.items():
            for tag, recs in stability[label].items():
                if label == "isolated_precision_wp30_vs_wp40":
                    scales = sr["D_mpmath"]["wp40"]["records"][tag]
                elif label == "isolated_precision_wp40_vs_wp60":
                    scales = sr["D_mpmath"]["wp60"]["records"][tag]
                else:
                    scales = base[tag]
                add(f"stability/{label}/{tag}", recs, float(stab[key]), scales)
        raw = sr["A_baseline"]["raw_deviations_e2_s_ge_1"]
        raw_tol = float(tols["level2_float64_A_baseline_max_scaled_difference"])
        for tag, secs in raw.items():
            for sec, quantities in secs.items():
                for key, coeffs in quantities.items():
                    for ck, rec in coeffs.items():
                        for field in ("abs_err", "scaled_err"):
                            v = rec[field]
                            if isinstance(v, float) and not math.isfinite(v):
                                pass  # left to the result comparison (exit code 3)
                            elif not isinstance(v, (int, float)) or isinstance(v, bool) or not math.isfinite(v) or v < 0 or v > raw_tol * (1 + 1e-5):
                                errors.append(f"raw/{tag}/{sec}/{key}/{ck}/{field}: invalid or above tolerance")
    except (KeyError, TypeError, AttributeError) as exc:
        errors.append(f"numerical summary structure error: {exc}")
    return errors

def validate_split(stored, fresh):
    comparison = compare(stored, fresh)
    errors = []
    # The location of the largest rounding error can move between environments.
    # Both results must still record their own exact maximum location.
    argmax_errors = []
    if isinstance(stored, dict):
        argmax_errors.extend(mixed_summary_errors(stored))
    if isinstance(fresh, dict):
        argmax_errors.extend("recomputed " + e for e in mixed_summary_errors(fresh))
    comparison.extend(argmax_errors)
    if not argmax_errors:
        def allowed_argmax_difference(error):
            if not error.endswith(": value mismatch"):
                return False
            path = error[:-len(": value mismatch")]
            parts = path.split("/")
            if len(parts) == 7 and parts[:4] == ["", "mixed_term_coverage", "summary", "blocks"] and parts[6] == "max_scaled_at":
                a = stored["mixed_term_coverage"]["summary"]["blocks"][parts[4]][parts[5]]["max_scaled_at"]
                b = fresh["mixed_term_coverage"]["summary"]["blocks"][parts[4]][parts[5]]["max_scaled_at"]
                return type(a) is str and type(b) is str and parts[5] != "exact_orig_eq_tilde"
            return False
        comparison = [e for e in comparison if not allowed_argmax_difference(e)]
    if not isinstance(stored, dict):
        return ["result is not an object"], comparison
    errors.extend(numerical_limits(stored))
    errors.extend(f"recomputed {e}" for e in numerical_limits(fresh))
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
    errors.extend(mixed_structure(stored))
    errors.extend(f"recomputed {e}" for e in mixed_structure(fresh))
    return errors, comparison

def mixed_summary_errors(data):
    """Each mixed-term summary, including the location of its maximum, must be
    exactly reconstructible from that result's own per-monomial rows."""
    try:
        from mixed_coverage import summarize
        mixed = data["mixed_term_coverage"]
        rebuilt = summarize(mixed["rows"], mixed["checks"])
        stored_summary = mixed["summary"]
        errors = []
        def walk(a, b, path):
            if type(a) is not type(b):
                errors.append(path + ": summary type differs from rows")
            elif isinstance(a, dict):
                if a.keys() != b.keys():
                    errors.append(path + ": summary keys differ from rows")
                for k in a.keys() & b.keys():
                    walk(a[k], b[k], path + "/" + k)
            elif a != b:
                errors.append(path + ": summary differs from rows")
        walk(stored_summary, rebuilt, "/mixed_term_coverage/summary")
        return errors
    except (KeyError, TypeError, ValueError, AttributeError, ImportError) as exc:
        return [f"mixed-term summary cannot be reconstructed from rows: {type(exc).__name__}: {exc}"]

def validate(stored, fresh):
    structural, comparison = validate_split(stored, fresh)
    return structural + comparison

def mixed_structure(data):
    errors = []
    checks = data.get("checks")
    if isinstance(checks, dict) and len(checks) != 1002:
        errors.append(f"original check count is {len(checks)}, expected 1002")
    mixed = data.get("mixed_term_coverage")
    if not isinstance(mixed, dict):
        return errors + ["missing mixed_term_coverage"]
    added = mixed.get("checks")
    if not isinstance(added, dict) or not added:
        return errors + ["missing mixed-term checks"]
    if mixed.get("added_checks") != len(added):
        errors.append("mixed-term added_checks count mismatch")
    if mixed.get("original_checks") != 1002:
        errors.append("mixed-term original_checks is not 1002")
    for k, v in added.items():
        if v is not True:
            errors.append(f"mixed-term check failed: {k}")
    if mixed.get("added_checks_all_passed") is not True:
        errors.append("mixed-term added_checks_all_passed is not True")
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
        d["level1_s0_e2"]["records"]["case0_xi0_all"]["naive_difference"]["bulk"]["EH"]["v6_e2"] = "0"
    elif name == "change_l2_s2e22_bulk_EH":
        d["level2_s2e22"]["records"]["case0_xi0_all"]["variations_s_ge_1"]["bulk"]["EH"]["v6_e2_s2"] = "0"
    elif name == "change_l2_s2e22_boundary_GHY_xi1_4":
        d["level2_s2e22"]["records"]["case0_xi1_4_all"]["variations_s_ge_1"]["boundary"]["GHY"]["v6_e2_s2"] = "0"
    elif name == "change_d4_gauss_tf":
        d["level1_s0_e2"]["records"]["case0_xi0_all"]["original"]["boundary"]["gauss_tf"]["v0_e1"] = "0"
    elif name == "NaN_in_G03":
        d["inherited_g03"]["checks"]["shooting_pointwise_ode_defect"]["value"] = float("nan")
    elif name == "missing_level2_s2e22":
        del d["level2_s2e22"]
    elif name == "false_check":
        d["checks"][next(iter(d["checks"]))] = False
    elif name == "remove_checks":
        d["checks"] = {}
    elif name == "change_G03_pass":
        d["inherited_g03"]["overall_g03_pass"] = True
    elif name == "boolean_as_integer":
        d["checks"][next(iter(d["checks"]))] = 1
    return d

def exit_code_controls(stored, fresh):
    """Run the actual verifier CLI on temporary copies with replayed recomputation.
    Manifests are regenerated so that only the intended failure can reject the data."""
    errors = []
    nl = chr(10)
    cases = [
        ("stored_float_beyond_tolerance", "perturb"),
        ("stored_float_NaN", float("nan")),
        ("stored_float_positive_Inf", float("inf")),
        ("stored_float_negative_Inf", float("-inf")),
        ("compute_failure_with_G03_fail", "compute_failure"),
    ]
    path = "/numerical_crosscheck/level2_3d_fft_and_mpmath/settings_results/A_baseline/records/case0_xi0_all/bulk/EH/max_scaled_difference"

    def target(data):
        return data["numerical_crosscheck"]["level2_3d_fft_and_mpmath"]["settings_results"]["A_baseline"]["records"]["case0_xi0_all"]["bulk"]["EH"]

    with tempfile.TemporaryDirectory() as td:
        base = Path(td)
        pkg = base / "package"
        pkg.mkdir()
        for folder in ("inputs", "scripts"):
            shutil.copytree(ROOT / folder, pkg / folder, ignore=shutil.ignore_patterns("__pycache__"))
        (pkg / "results").mkdir()
        (base / "fresh.json").write_text(json.dumps(fresh), encoding="utf-8")
        stub_lines = [
            "import shutil",
            "from pathlib import Path",
            "here = Path(__file__).resolve().parent.parent",
            "(here / 'results').mkdir(exist_ok=True)",
            "shutil.copyfile(" + repr(str(base / "fresh.json")) + ", here / 'results' / 'de7_s2e22.json')",
        ]
        fresh_rc = 0 if fresh["inherited_g03"]["overall_g03_pass"] is True else 2

        def run(data, compute_rc):
            (pkg / RESULT).write_text(json.dumps(data), encoding="utf-8")
            (pkg / "scripts" / "compute.py").write_text(
                nl.join(stub_lines + [f"raise SystemExit({compute_rc})", ""]), encoding="utf-8")
            files = sorted(q for q in pkg.rglob("*") if q.is_file() and q != pkg / MANIFEST_NAME)
            lines = [f"{hashlib.sha256(q.read_bytes()).hexdigest()}  {q.relative_to(pkg).as_posix()}" for q in files]
            (pkg / MANIFEST_NAME).write_text(nl.join(lines) + nl, encoding="utf-8")
            return subprocess.run([sys.executable, str(pkg / "scripts" / "verify_results.py")],
                                  text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

        positive = run(copy.deepcopy(stored), fresh_rc)
        expected_positive = exit_code([], [], stored["inherited_g03"])
        if positive.returncode != expected_positive:
            errors.append(f"exit-code control baseline returned {positive.returncode}, expected {expected_positive}: {positive.stderr[-1000:]}")
        print(f"[verify] exit-code control baseline (unmodified stored data): exit {positive.returncode}", flush=True)

        caught = 0
        for name, change in cases:
            d = copy.deepcopy(stored)
            rec = target(d)
            ref = target(fresh)["max_scaled_difference"]
            compute_rc = fresh_rc
            if change == "perturb":
                tol = float_tolerance(path)
                allowed = max(float(tol["abs_tol"]), float(tol["rel_tol"]) * abs(ref))
                # Three times the comparison tolerance: beyond it, but still within
                # the original numerical acceptance limit.
                delta = 3.0 * allowed if allowed > 0 else 1e-12
                rec["max_scaled_difference"] = ref + delta
                if numerical_limits(d):
                    errors.append(f"{name}: perturbation also violates physics acceptance limits")
                    continue
            elif change == "compute_failure":
                compute_rc = 1
            else:
                rec["max_scaled_difference"] = change
            result = run(d, compute_rc)
            if change == "compute_failure":
                expected_message = "compute.py failed"
            elif change == "perturb":
                expected_message = path + ": float value mismatch"
            else:
                expected_message = path + ": non-finite value"
            expected_code = 1 if change == "compute_failure" else 3
            ok = (result.returncode == expected_code and expected_message in result.stderr
                  and "manifest mismatch" not in result.stderr
                  and "Traceback" not in result.stderr
                  and "manifest mismatch" not in result.stderr)
            if ok:
                caught += 1
            else:
                errors.append(f"exit-code negative control missed: {name}; exit {result.returncode}; {result.stderr[-1000:]}")
            print(f"[verify] exit-code negative control {name}: exit {result.returncode}; detected={ok}", flush=True)
        # S22-02 control: the manifest is removed from an otherwise unmodified temporary copy.
        # The unmodified copy (with its manifest) must return the baseline code; the copy
        # without the manifest must return 1 and report the missing manifest.
        baseline = run(copy.deepcopy(stored), fresh_rc)
        (pkg / MANIFEST_NAME).rename(pkg / (MANIFEST_NAME + ".removed_for_control"))
        missing = subprocess.run([sys.executable, str(pkg / "scripts" / "verify_results.py")],
                                 text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        ok = (baseline.returncode == expected_positive and missing.returncode == 1
              and f"missing {MANIFEST_NAME}" in missing.stderr and "Traceback" not in missing.stderr)
        if ok:
            caught += 1
        else:
            errors.append(f"exit-code negative control missed: missing_manifest; baseline exit {baseline.returncode}; "
                          f"exit {missing.returncode}; {missing.stderr[-1000:]}")
        print(f"[verify] exit-code negative control missing_manifest: baseline exit {baseline.returncode}; "
              f"exit {missing.returncode}; detected={ok}", flush=True)
        (pkg / (MANIFEST_NAME + ".removed_for_control")).rename(pkg / MANIFEST_NAME)
    return len(cases) + 1, caught, errors


def group_float_probes(fresh):
    """Probe one representative float per group, including priority over a hypothetical G03 pass."""
    representatives = {}
    def walk(x, path):
        if isinstance(x, dict):
            for k in sorted(x):
                walk(x[k], path + "/" + k)
        elif isinstance(x, list):
            for i, v in enumerate(x):
                walk(v, path + "/" + str(i))
        elif type(x) is float:
            g = float_group(path)
            # Prefer a nonzero representative.
            if g not in representatives or (representatives[g][1] == 0 and x != 0):
                representatives[g] = (path, x)
    walk(fresh, "")
    errors = []
    for g in FLOAT_GROUPS:
        if g not in representatives:
            errors.append(f"no representative float for group {g}")
            continue
        path, x = representatives[g]
        tol = float_tolerance(path)
        allowed = max(float(tol["abs_tol"]), float(tol["rel_tol"]) * abs(x))
        delta = 100.0 * allowed if allowed > 0 else (abs(x) + 1.0)
        for bad in (x + delta, float("nan"), float("inf"), float("-inf")):
            errs = compare(bad, x, path)
            if not errs or any(exit_code([], errs, {"overall_g03_pass": state}) != 3 for state in (False, True)):
                errors.append(f"float probe failed for group {g}: {bad}")
        if compare(x, x, path):
            errors.append(f"identical float rejected for group {g}")
    return errors

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test-negative", action="store_true")
    ap.add_argument(
        "--build-without-manifest",
        action="store_true",
        help=("Build-only option: skip the manifest check while the manifest does not exist yet. "
              "Not used by scripts/run_all.py. Without this option a missing manifest is a structural error (exit code 1)."),
    )
    args = ap.parse_args()

    stored = json.loads((ROOT / RESULT).read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        shutil.copytree(ROOT / "inputs", tmp / "inputs")
        shutil.copytree(ROOT / "scripts", tmp / "scripts")
        p = subprocess.run([sys.executable, str(tmp / "scripts" / "compute.py")])
        if p.returncode not in (0, 2):
            print(f"[verify] compute.py failed with exit {p.returncode}", file=sys.stderr)
            return 1
        fresh = json.loads((tmp / RESULT).read_text(encoding="utf-8"))
        export = os.environ.get("DE7_S2E22_RECOMPUTED_JSON")
        if export:
            # Optional export of the recomputed result for the environment records; does not affect verification.
            shutil.copyfile(tmp / RESULT, export)

    structural, comparison = validate_split(stored, fresh)
    print_deviations(stored, fresh)
    expected_compute = 0 if fresh.get("inherited_g03", {}).get("overall_g03_pass") is True else 2
    if p.returncode != expected_compute:
        structural.append(f"compute.py exit {p.returncode} inconsistent with recomputed G03 status")
    log = ROOT / "inputs" / "verifier_float_tolerances_log.txt"
    tol_file = ROOT / "inputs" / "verifier_float_tolerances.json"
    expected_line = hashlib.sha256(tol_file.read_bytes()).hexdigest() + "  inputs/verifier_float_tolerances.json"
    if not log.is_file() or expected_line not in log.read_text(encoding="utf-8").splitlines():
        structural.append("verifier float tolerance file differs from its log")
    crit = ROOT / "inputs" / "acceptance_criteria_v1_0.json"
    crit_log = ROOT / "inputs" / "acceptance_criteria_prefix_log.txt"
    if not crit_log.is_file() or hashlib.sha256(crit.read_bytes()).hexdigest() not in crit_log.read_text(encoding="utf-8"):
        structural.append("acceptance criteria SHA-256 does not match its prefix log")
    # S22-02: a missing manifest is a structural error (exit code 1). It is skipped only
    # with the explicit build-only option, and only while the manifest is absent.
    if args.build_without_manifest and not (ROOT / MANIFEST_NAME).exists():
        print(f"[verify] build-only option: {MANIFEST_NAME} is absent; manifest check skipped", flush=True)
    else:
        structural.extend(manifest_check())

    if args.self_test_negative:
        muts = [
            "change_l1_e2_EH",
            "change_l2_s2e22_bulk_EH",
            "change_l2_s2e22_boundary_GHY_xi1_4",
            "change_d4_gauss_tf",
            "NaN_in_G03",
            "missing_level2_s2e22",
            "false_check",
            "remove_checks",
            "change_G03_pass",
            "boolean_as_integer",
        ]
        caught = 0
        for m in muts:
            if validate(mutate(stored, m), fresh):
                caught += 1
            else:
                structural.append(f"stored negative control missed: {m}")
        # Positive and negative self-tests of the float comparison rule, outside the 20 required controls.
        probe = copy.deepcopy(fresh)
        rec = probe["numerical_crosscheck"]["level2_3d_fft_and_mpmath"]["settings_results"]["A_baseline"]["records"]["case0_xi0_all"]["bulk"]["EH"]
        original_scaled = rec["max_scaled_difference"]
        probe_path = "/numerical_crosscheck/level2_3d_fft_and_mpmath/settings_results/A_baseline/records/case0_xi0_all/bulk/EH/max_scaled_difference"
        probe_tol = float_tolerance(probe_path)
        probe_ref = target_value = fresh["numerical_crosscheck"]["level2_3d_fft_and_mpmath"]["settings_results"]["A_baseline"]["records"]["case0_xi0_all"]["bulk"]["EH"]["max_scaled_difference"]
        small = max(float(probe_tol["abs_tol"]), float(probe_tol["rel_tol"]) * abs(probe_ref)) / 2
        rec["max_scaled_difference"] = probe_ref + small
        small_ok = not validate(probe, fresh)
        rejected = 0
        probes = []
        for bad in (original_scaled + 1e-3, float("nan"), float("inf")):
            rec["max_scaled_difference"] = bad
            probes.append(bool(validate(probe, fresh)))
        hp = probe["numerical_crosscheck"]["level2_3d_fft_and_mpmath"]["inter_setting_stability"]["isolated_precision_wp40_vs_wp60"]["case0_xi0_all"]["bulk"]["EH"]
        rec["max_scaled_difference"] = original_scaled
        hp["max_absolute_difference"] = 1e-12
        probes.append(bool(validate(probe, fresh)))
        rejected = sum(probes)
        if not small_ok or rejected != len(probes):
            structural.append(f"float comparison self-test failed: small difference accepted={small_ok}, rejected={rejected}/{len(probes)}")
        group_errors = group_float_probes(fresh)
        structural.extend(group_errors)
        n_exit, caught_exit, exit_errors = exit_code_controls(stored, fresh)
        structural.extend(exit_errors)
        print(f"[verify] float comparison self-test: small finite difference accepted={small_ok}; excess/non-finite differences rejected={rejected}/{len(probes)}", flush=True)

        import numeric_negative
        criteria = json.loads((ROOT / "inputs" / "acceptance_criteria_v1_0.json").read_text(encoding="utf-8"))
        n_num, num_errs = numeric_negative.run_controls(fresh, criteria)
        structural.extend(num_errs)
        detected = caught + (n_num - len(num_errs)) + caught_exit
        total = len(muts) + n_num + n_exit
        print(f"[verify] negative controls: {caught}/{len(muts)} stored + {n_num - len(num_errs)}/{n_num} running numeric + {caught_exit}/{n_exit} exit-code; total {detected}/{total}", flush=True)

    if structural or comparison:
        for e in (structural + comparison)[:20]:
            print(f"[verify] ERROR: {e}", file=sys.stderr)
        rc = exit_code(structural, comparison, stored.get("inherited_g03", {}))
        print(f"[verify] exit code {rc}", flush=True)
        return rc

    n_checks = len(stored["checks"])
    added = stored["mixed_term_coverage"]["checks"]
    g03 = stored["inherited_g03"]
    print(f"[verify] PASS: {n_checks}/{n_checks} original checks, {len(added)}/{len(added)} added per-monomial checks, match with recomputed result (exact for rational, boolean and other discrete data, except validated mixed-summary maximum locations; tolerance-based for floats); inherited G03 overall_g03_pass={g03['overall_g03_pass']}", flush=True)
    return exit_code(structural, comparison, g03)

if __name__ == "__main__":
    try:
        rc = main()
    except Exception as exc:
        print(f"[verify] ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        rc = 1
    raise SystemExit(rc)
