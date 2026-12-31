#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""v1.2 result comparison: exact for rational data, labels, keys, settings and G03;
tolerance-based (pre-fixed in inputs/acceptance_criteria_v1_2_verifier.json) with finiteness checks
only for floating-point numeric results under numeric_crosscheck/ (max_abs_err, max_scaled_err,
max_abs_diff, max_scaled_diff). Float settings such as contour radii are compared exactly.
"""
from __future__ import annotations
import math

FLOAT_PREFIX = "numeric_crosscheck"
FLOAT_RESULT_KEYS = ("max_abs_err", "max_scaled_err", "max_abs_diff", "max_scaled_diff")

def _is_float_result(path, a, b):
    return (len(path) > 1 and path[0] == FLOAT_PREFIX
            and path[-1] in FLOAT_RESULT_KEYS
            and type(a) is float and type(b) is float)

def compare_results(stored, fresh, abs_tol: float, rel_tol: float):
    """Return (problems, stats).

    problems: list of strings, empty if the fresh result reproduces the stored reference.
    stats: per-group maximum absolute and relative deviations of the tolerance-compared floats,
           plus counts of exactly compared leaves.
    """
    problems = []
    groups = {}
    exact_leaves = 0
    float_leaves = 0

    def group_of(path):
        return "/".join(str(p) for p in path[:-1])

    def walk(a, b, path):
        nonlocal exact_leaves, float_leaves
        pstr = "/".join(str(p) for p in path)
        if isinstance(a, dict) or isinstance(b, dict):
            if not (isinstance(a, dict) and isinstance(b, dict)):
                problems.append(f"type mismatch at {pstr}")
                return
            if set(a) != set(b):
                problems.append(f"key set differs at {pstr}: {sorted(set(a) ^ set(b))}")
            for k in a:
                if k in b:
                    walk(a[k], b[k], path + (k,))
            return
        if isinstance(a, list) or isinstance(b, list):
            if not (isinstance(a, list) and isinstance(b, list)):
                problems.append(f"type mismatch at {pstr}")
                return
            if len(a) != len(b):
                problems.append(f"list length differs at {pstr}: {len(a)} vs {len(b)}")
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, path + (i,))
            return
        if _is_float_result(path, a, b):
            float_leaves += 1
            g = groups.setdefault(group_of(path), dict(n=0, max_abs_dev=0.0, max_rel_dev=0.0, max_abs_path=None))
            g["n"] += 1
            if not (math.isfinite(a) and math.isfinite(b)):
                problems.append(f"non-finite floating-point result at {pstr}: stored={a!r}, fresh={b!r}")
                return
            dev = abs(b - a)
            rel = dev / abs(a) if a != 0.0 else (0.0 if dev == 0.0 else math.inf)
            if dev > g["max_abs_dev"]:
                g["max_abs_dev"] = dev
                g["max_abs_path"] = pstr
            if rel > g["max_rel_dev"]:
                g["max_rel_dev"] = rel
            if dev > abs_tol + rel_tol * abs(a):
                problems.append(f"floating-point result beyond tolerance at {pstr}: stored={a!r}, fresh={b!r}, abs dev={dev:.3e}")
            return
        exact_leaves += 1
        if type(a) is not type(b) or a != b:
            problems.append(f"exact mismatch at {pstr}: stored={a!r}, fresh={b!r}")

    walk(stored, fresh, ())
    return problems, dict(float_leaves_compared=float_leaves, exact_leaves_compared=exact_leaves, groups=groups)
