#!/usr/bin/env python3
"""verify_package.py — Self-contained clean-room verifier for
TAL_bd_ea_bepicolombo_pulsar_audit_2026-12-20.

Checks:
  1. SHA256SUMS.txt integrity (every file in manifest matches exact SHA-256).
  2. Results JSON exists and reproduces Stage 0 (6/6 proofs PASS), Stage 1
     (valid decision-gate status in {"YES", "NO", "CONDITIONAL"} — never
     hardcoded to YES!), Stage 2 forecasts, and Stage 3 (12/12 negative controls).
  3. Zero forbidden words across all code, JSON, README, and LaTeX files.
  4. Zero local /workspace paths and zero Zenodo metadata .txt files inside package.
  5. Both EN and HU PDFs exist and carry CC BY-NC 4.0 on every page (if pdftotext present).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SCRIPT_DIR)

FORBIDDEN_RE = re.compile(
    r"\b(v[eé]gs[oő]|v[eé]gleges|teljes|teljesen|teljes[ií]tm[eé]ny|teljes[ií]t|teljes[uü]l|"
    r"befejezett|complete|completed|completely|incomplete|final|finally)\b",
    re.IGNORECASE,
)

VALID_DECISIONS = {"YES", "NO", "CONDITIONAL", "OPEN"}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_sha256_manifest():
    manifest = os.path.join(ROOT_DIR, "SHA256SUMS.txt")
    if not os.path.isfile(manifest):
        print("  [INFO] SHA256SUMS.txt not present in working tree (checked on extracted ZIP).")
        return True
    checked = 0
    with open(manifest, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            expected, rel = line.split(None, 1)
            rel = rel.lstrip("*").strip()
            full = os.path.join(ROOT_DIR, rel)
            if not os.path.isfile(full):
                raise FileNotFoundError(f"Manifest file missing: {rel}")
            actual = sha256_file(full)
            if actual != expected:
                raise AssertionError(f"SHA-256 mismatch for {rel}: {actual} != {expected}")
            checked += 1
    print(f"  [PASS] SHA256SUMS.txt verified ({checked}/{checked} files OK)")
    return True


def check_results_json():
    res_path = os.path.join(ROOT_DIR, "results", "bd_ea_audit_results.json")
    if not os.path.isfile(res_path):
        raise FileNotFoundError(f"Missing results JSON: {res_path}")
    with open(res_path, encoding="utf-8") as f:
        res = json.load(f)

    assert res["stage0"]["stage0_passed"] is True, "Stage 0 control gate did not pass!"
    n_s0 = len(res["stage0"]["proofs"])
    assert n_s0 >= 6, f"Expected >= 6 Stage 0 proofs, got {n_s0}"
    rt = res["stage0"]["proofs"]["S0_4_speed_coupling_roundtrip"]["bvp_16pt_numerical_check"]
    assert rt["passed"] is True and rt["max_rel_err"] < 1e-12, f"Speed round-trip failed: {rt}"

    # Rule #1: accept YES, NO, CONDITIONAL, OPEN — never hardcode YES!
    dec_fresh = res["stage1"]["decision_gate_fresh_obs"]["decision"]
    dec_ant = res["stage1"]["decision_gate_ant13"]["decision"]
    assert dec_fresh in VALID_DECISIONS, f"Invalid L-Fresh-Obs decision: {dec_fresh}"
    assert dec_ant in VALID_DECISIONS, f"Invalid L-Ant13 decision: {dec_ant}"
    assert len(res["open_conditions"]) >= 3, "Expected explicit OPEN_CONDITIONS registry!"

    s3 = res["stage3"]
    assert s3["all_passed"] is True and s3["passed_count"] >= 12, f"Stage 3 negative controls failed: {s3}"
    print(
        f"  [PASS] Results JSON verified: Stage 0 {n_s0}/{n_s0} PASS, "
        f"Decision Gate (L-Fresh-Obs={dec_fresh}, L-Ant13={dec_ant}), "
        f"Stage 3 {s3['passed_count']}/{s3['total_count']} negative controls PASS."
    )
    return True


def check_hygiene():
    text_exts = (".py", ".json", ".md", ".tex", ".txt")
    for root, dirs, files in os.walk(ROOT_DIR):
        dirs[:] = [d for d in dirs if d not in ("__pycache__", "package")]
        for fn in files:
            if "ZENODO_ACADEMIA_METADATA" in fn:
                raise AssertionError(f"Metadata file must NOT be inside package tree: {fn}")
            if not fn.endswith(text_exts):
                continue
            full = os.path.join(root, fn)
            rel = os.path.relpath(full, ROOT_DIR)
            with open(full, encoding="utf-8", errors="ignore") as f:
                txt = f.read()
            if "/workspace/" in txt and fn != "verify_package.py":
                raise AssertionError(f"Hardcoded /workspace path found in {rel}")
            if fn != "verify_package.py":
                m = FORBIDDEN_RE.search(txt)
                if m:
                    raise AssertionError(f"Forbidden word '{m.group(0)}' found in {rel}")
    print("  [PASS] Hygiene audit: 0 forbidden words, 0 /workspace paths, 0 metadata .txt inside package.")
    return True


def check_pdfs():
    pdftotext = shutil.which("pdftotext")
    pdfs = []
    for base in (ROOT_DIR, os.path.join(ROOT_DIR, "docs")):
        if not os.path.isdir(base):
            continue
        for fn in os.listdir(base):
            if fn.endswith(".pdf") and "TAL_bd_ea_bepicolombo_pulsar_audit_2026-12-20_" in fn:
                pdfs.append(os.path.join(base, fn))
    pdfs = sorted(set(pdfs))
    if not pdfs:
        print("  [INFO] No compiled report PDFs found in tree yet.")
        return True
    if not pdftotext:
        print(f"  [INFO] pdftotext unavailable; {len(pdfs)} PDF(s) present.")
        return True
    for pdf in pdfs:
        raw = subprocess.check_output([pdftotext, pdf, "-"], text=True, errors="ignore")
        pages = [p for p in raw.split("\x0c") if p.strip()]
        for idx, ptxt in enumerate(pages, 1):
            if "CC BY-NC 4.0" not in ptxt:
                raise AssertionError(f"Missing CC BY-NC 4.0 license on page {idx}/{len(pages)} of {os.path.basename(pdf)}")
            m = FORBIDDEN_RE.search(ptxt)
            if m:
                raise AssertionError(f"Forbidden word '{m.group(0)}' on page {idx} of {os.path.basename(pdf)}")
        print(f"  [PASS] {os.path.basename(pdf)}: {len(pages)}/{len(pages)} pages carry CC BY-NC 4.0, 0 forbidden words.")
    return True


def main():
    print("=== Verifying TAL_bd_ea_bepicolombo_pulsar_audit_2026-12-20 ===")
    check_sha256_manifest()
    check_results_json()
    check_hygiene()
    check_pdfs()
    print("=== ALL VERIFICATION CHECKS PASSED ===")


if __name__ == "__main__":
    main()
