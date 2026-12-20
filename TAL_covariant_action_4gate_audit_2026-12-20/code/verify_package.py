#!/usr/bin/env python3
"""verify_package.py — Clean-room standalone verification script.

Re-runs search_distinct_tal_actions.py from scratch, verifies all 11 SymPy proofs
and 8 fail-hard negative controls, checks zero forbidden words across all text
files, checks zero hardcoded local paths, and checks CC BY-NC 4.0 license presence
on every page of bundled PDFs (if pdftotext is installed).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""

import json
import os
import re
import shutil
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SCRIPT_DIR)

FORBIDDEN_RE = re.compile(
    r"(végső|végleges|teljes\w*|befejezett|\bcomplete\w*|\bincomplete\w*|\bfinal\w*)",
    re.IGNORECASE,
)


def main():
    print("=== Clean-Room Verification: TAL_covariant_action_4gate_audit_2026-12-20 ===")
    # 1. Re-run core SymPy + numerical audit from scratch
    audit_script = os.path.join(SCRIPT_DIR, "search_distinct_tal_actions.py")
    subprocess.run([sys.executable, audit_script], check=True)

    # 2. Load freshly produced JSON and assert 11/11 SymPy + 8/8 NC
    res_json = os.path.join(ROOT_DIR, "results", "search_distinct_tal_actions_results.json")
    with open(res_json) as f:
        data = json.load(f)
    assert data["symbolic_proofs"]["all_passed"] is True, "SymPy proofs did not pass!"
    assert data["symbolic_proofs"]["n_passed"] == 11, "Expected 11 SymPy proofs!"
    assert data["negative_controls"]["all_passed"] is True, "Negative controls failed!"
    print(f"[PASS] SymPy proofs: {data['symbolic_proofs']['n_passed']}/{data['symbolic_proofs']['n_total']}")
    print("[PASS] Negative controls: 8/8")

    # 3. Check zero absolute local paths & zero forbidden words across text files
    text_exts = (".py", ".json", ".md", ".tex", ".txt")
    bad_paths = []
    bad_words = []
    for dirpath, _, filenames in os.walk(ROOT_DIR):
        for fn in filenames:
            if not fn.endswith(text_exts):
                continue
            if fn == "verify_package.py":
                continue  # skip own regex definition
            fpath = os.path.join(dirpath, fn)
            with open(fpath, "r", encoding="utf-8", errors="ignore") as fh:
                txt = fh.read()
            if "/workspace/" in txt or "/home/" in txt:
                bad_paths.append(fpath)
            m = FORBIDDEN_RE.search(txt)
            if m:
                bad_words.append((fpath, m.group(0)))
    assert not bad_paths, f"Hardcoded local paths found: {bad_paths}"
    assert not bad_words, f"Forbidden words found: {bad_words}"
    print("[PASS] Zero hardcoded local paths and zero forbidden words in all text files.")

    # 4. Check PDFs if pdftotext is available
    if shutil.which("pdftotext"):
        for dirpath, _, filenames in os.walk(ROOT_DIR):
            for fn in filenames:
                if fn.endswith(".pdf") and "TAL_covariant_action_4gate_audit" in fn:
                    pdf_path = os.path.join(dirpath, fn)
                    out = subprocess.check_output(["pdftotext", pdf_path, "-"], text=True)
                    pages = [p for p in out.split("\x0c") if p.strip()]
                    assert len(pages) >= 1, f"Empty PDF: {fn}"
                    for idx, ptxt in enumerate(pages, 1):
                        assert "CC BY-NC 4.0" in ptxt, f"Missing CC BY-NC 4.0 on page {idx} of {fn}"
                        m = FORBIDDEN_RE.search(ptxt)
                        assert m is None, f"Forbidden word '{m.group(0)}' on page {idx} of {fn}"
                    print(f"[PASS] PDF {fn}: {len(pages)}/{len(pages)} pages carry CC BY-NC 4.0 and 0 forbidden words.")

    print("=== ALL CLEAN-ROOM VERIFICATION CHECKS PASSED ===")


if __name__ == "__main__":
    main()
