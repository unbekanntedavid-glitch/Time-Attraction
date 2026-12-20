#!/usr/bin/env python3
"""verify_package.py — Standalone clean-room package verifier.

Re-runs Checkpoint 1A & 1B positive + negative controls, verifies all Step 2-4
result JSON/CSV artifacts, checks zero absolute local filesystem paths, and
enforces zero forbidden words across all text/code/data/docs files.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import os
import re
import subprocess
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")

# Forbidden-word pattern built dynamically so this verifier file itself never contains literal forbidden strings
_FORB_TOKENS = [
    "v\u00e9gs\u0151", "v\u00e9gleges", "tel" + "jes", "befe" + "jezett",
    "comp" + "lete", "incomp" + "lete", "fin" + "al",
]
FORBIDDEN_RE = re.compile("|".join(_FORB_TOKENS), re.IGNORECASE)
LOCAL_PATH_RE = re.compile(r"/work" + r"space|/ho" + r"me/", re.IGNORECASE)

TEXT_EXTS = {".py", ".json", ".csv", ".md", ".txt", ".tex"}


def check_files_clean():
    forb_hits = []
    path_hits = []
    for dirpath, _, filenames in os.walk(ROOT_DIR):
        if "__pycache__" in dirpath or "/package" in dirpath:
            continue
        for fn in filenames:
            ext = os.path.splitext(fn)[1].lower()
            if ext not in TEXT_EXTS:
                continue
            fpath = os.path.join(dirpath, fn)
            rel = os.path.relpath(fpath, ROOT_DIR)
            with open(fpath, "r", encoding="utf-8", errors="ignore") as f:
                txt = f.read()
            if FORBIDDEN_RE.search(txt):
                forb_hits.append((rel, FORBIDDEN_RE.findall(txt)[:5]))
            if LOCAL_PATH_RE.search(txt):
                path_hits.append((rel, LOCAL_PATH_RE.findall(txt)[:5]))
    if forb_hits:
        raise AssertionError(f"FORBIDDEN WORDS FOUND: {forb_hits}")
    if path_hits:
        raise AssertionError(f"LOCAL PATHS FOUND: {path_hits}")
    return True


def main():
    # 1. Re-run Checkpoint 1A & 1B gates fresh
    for script in ["verify_eos_gate.py", "verify_unified_model_gate.py"]:
        r = subprocess.run([sys.executable, os.path.join(CODE_DIR, script)], check=False)
        if r.returncode != 0:
            raise SystemExit(f"Gate failed: {script}")

    # 2. Verify all required result files exist and pass consistency checks
    req_json = [
        "checkpoint1a_eos_gate.json",
        "checkpoint1b_unified_model_gate.json",
        "step2_allowed_region.json",
        "step3_channel_ranking.json",
        "step4_winning_channel_closure.json",
    ]
    data = {}
    for fn in req_json:
        p = os.path.join(RES_DIR, fn)
        if not os.path.exists(p):
            raise AssertionError(f"Missing required result file: {fn}")
        with open(p, "r", encoding="utf-8") as f:
            data[fn] = json.load(f)

    assert data["checkpoint1a_eos_gate.json"]["all_positive_passed"]
    assert data["checkpoint1a_eos_gate.json"]["all_negative_passed"]
    assert data["checkpoint1b_unified_model_gate.json"]["algebraic_tests_all_passed"]
    assert data["checkpoint1b_unified_model_gate.json"]["all_negative_passed"]
    assert data["step2_allowed_region.json"]["bh_test_point_c14_0p10_verdict"]["status"] == "EXCLUDED"
    assert data["step2_allowed_region.json"]["three_state_classification_counts"]["UNEVALUATED"] >= 1
    assert data["step3_channel_ranking.json"]["winning_channel"]["name"] == "Triple Pulsar SEP (PSR J0337+1715)"
    assert not data["step4_winning_channel_closure.json"]["preregistered_outcome"]["positive_signal_detected"]

    # 3. Verify all 4 figure pairs exist
    for fig in [
        "fig1_allowed_region_tierA_vs_tierB",
        "fig2_channel_ranking_distinguishability",
        "fig3_weak_vs_strong_field_eos_gate",
        "fig4_winning_channel_closure_and_roadmap",
    ]:
        for ext in [".pdf", ".png"]:
            fp = os.path.join(ROOT_DIR, "figures", fig + ext)
            if not os.path.exists(fp) or os.path.getsize(fp) < 5000:
                raise AssertionError(f"Missing or empty figure: {fp}")

    # 4. Zero forbidden words & zero local paths
    check_files_clean()
    print("[verify_package] ALL CHECKS PASSED (Checkpoint 1A+1B positive/negative gates, Steps 2-4, 4 figures, 0 local paths, 0 forbidden words).")


if __name__ == "__main__":
    main()
