#!/usr/bin/env python3
"""gaps_check.py - shared comparison helper for the --check modes of the gap scripts.
Numbers are compared with a relative tolerance, strings, booleans and None exactly, NaN equals NaN, infinities must match.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, sys

def compare(a, b, tol, path=""):
    bad = []
    if isinstance(a, dict):
        if not isinstance(b, dict) or set(a) != set(b):
            return [path + ": keys differ"]
        for k in a:
            bad += compare(a[k], b[k], tol, path + "/" + str(k))
    elif isinstance(a, list):
        if not isinstance(b, list) or len(a) != len(b):
            return [path + ": length differs"]
        for i, (x, y) in enumerate(zip(a, b)):
            bad += compare(x, y, tol, path + "[%d]" % i)
    elif isinstance(a, bool) or a is None or isinstance(a, str):
        if a != b:
            bad.append(path + ": %r vs %r" % (a, b))
    elif isinstance(a, (int, float)):
        if isinstance(b, bool) or not isinstance(b, (int, float)):
            bad.append(path + ": type differs")
        elif math.isnan(a) or math.isnan(b):
            if not (math.isnan(a) and math.isnan(b)):
                bad.append(path + ": nan mismatch")
        elif math.isinf(a) or math.isinf(b):
            if a != b:
                bad.append(path + ": inf mismatch")
        elif abs(a - b) > tol * max(abs(a), abs(b)) + 1e-300:
            bad.append(path + ": %r vs %r" % (a, b))
    else:
        bad.append(path + ": unsupported type %s" % type(a).__name__)
    return bad

def tol_from_argv(default):
    return float(sys.argv[sys.argv.index("--check-tol") + 1]) if "--check-tol" in sys.argv else default

def check(stored_path, new_obj, tol, label):
    new = json.loads(json.dumps(new_obj, default=float))
    bad = compare(json.load(open(stored_path)), new, tol)
    print(("%s CHECK FAILED (%d differences): %s" % (label, len(bad), bad[:5])) if bad else "%s CHECK PASSED within relative tolerance %g" % (label, tol))
    return not bad

if __name__ == "__main__":
    # self-test of the comparison rules
    assert compare({"a": 1.0, "b": [1, "x"]}, {"a": 1.0 + 1e-12, "b": [1, "x"]}, 1e-9) == []
    assert compare({"a": 1.0}, {"a": 1.1}, 1e-3) != []
    assert compare([float("nan"), float("inf")], [float("nan"), float("inf")], 1e-9) == []
    assert compare({"a": 1}, {"b": 1}, 1e-9) != [] and compare("x", "y", 1) != [] and compare(True, False, 1) != []
    print("gaps_check self-test passed (5 assertions)")
