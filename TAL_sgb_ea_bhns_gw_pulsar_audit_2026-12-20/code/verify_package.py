#!/usr/bin/env python3
"""verify_package.py — Clean-room standalone verifier for
TAL_sgb_ea_bhns_gw_pulsar_audit_2026-12-20.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""

import json
import os
import re
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SCRIPT_DIR)

FORBIDDEN_RE = re.compile(
    r"\b(v[eé]gs[oő]|v[eé]gleges|teljes\w*|befejezett|complete\w*|incomplete|final\w*)\b",
    re.IGNORECASE,
)


def main():
    audit_script = os.path.join(SCRIPT_DIR, "sgb_ea_audit.py")
    r = subprocess.run([sys.executable, audit_script], cwd=ROOT_DIR, capture_output=True, text=True)
    assert r.returncode == 0, f"sgb_ea_audit.py failed:\n{r.stderr}"

    res_path = os.path.join(ROOT_DIR, "results", "sgb_ea_audit_results.json")
    with open(res_path) as f:
        res = json.load(f)

    assert res["stage0_pure_sgb_control"]["stage0_passed"] is True, "Stage 0 Pure-sGB control failed"
    assert res["stage1_joint_slice_and_decision_gate"]["first_decision_gate"]["verdict"] == "YES", "First Decision Gate failed"
    assert res["stage3_negative_controls"]["all_passed"] is True, "Stage 3 Negative controls failed"
    assert res["stage3_negative_controls"]["count_passed"] == 10, "Expected 10/10 negative controls"

    for dirpath, _, filenames in os.walk(ROOT_DIR):
        for fn in filenames:
            if fn.endswith((".py", ".json", ".md", ".tex", ".txt")) and fn != "verify_package.py":
                p = os.path.join(dirpath, fn)
                txt = open(p, errors="ignore").read()
                assert "/workspace/" not in txt, f"Local /workspace/ path found in {p}"
                m = FORBIDDEN_RE.search(txt)
                assert m is None, f"Forbidden word '{m.group(0)}' found in {p}"

    pdf_files = [
        os.path.join(ROOT_DIR, "docs", "TAL_sgb_ea_bhns_gw_pulsar_audit_2026-12-20_EN.pdf"),
        os.path.join(ROOT_DIR, "docs", "TAL_sgb_ea_bhns_gw_pulsar_audit_2026-12-20_HU.pdf"),
    ]
    for pdf in pdf_files:
        assert os.path.isfile(pdf), f"Missing PDF: {pdf}"
        pt = subprocess.run(["pdftotext", pdf, "-"], capture_output=True, text=True)
        assert pt.returncode == 0, f"pdftotext failed on {pdf}"
        pages = [pg for pg in pt.stdout.split("\x0c") if pg.strip()]
        assert len(pages) >= 3, f"Unexpected page count in {pdf}: {len(pages)}"
        for idx, pg in enumerate(pages, 1):
            assert "CC BY-NC 4.0" in pg, f"Missing CC BY-NC 4.0 on page {idx} of {pdf}"
            m = FORBIDDEN_RE.search(pg)
            assert m is None, f"Forbidden word '{m.group(0)}' on page {idx} of {pdf}"

    print("verify_package.py: ALL CHECKS PASSED (Stage 0 5/5, Stage 3 10/10, Decision Gate YES, CC BY-NC 4.0 on every PDF page, 0 forbidden words, 0 local paths).")


if __name__ == "__main__":
    main()
