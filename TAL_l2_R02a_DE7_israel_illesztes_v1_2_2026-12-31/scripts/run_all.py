#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Run the v1.2 verification end-to-end without rewriting the stored reference.

The verifier checks the manifest of the stored package, recomputes the results in a temporary copy
(running scripts/compute.py there) and compares the recomputation with the unchanged stored reference.
Expected exit code on successful reproduction: 2 (inherited G03 FAIL).
Exit codes: 0 reproduction ok and inherited G03 PASS; 1 execution, structural, manifest, criteria-hash
or negative-control failure; 2 reproduction ok and inherited G03 FAIL; 3 result comparison failure.
"""
from __future__ import annotations
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from env_versions import print_environment

def main():
    print_environment("[run_all env]")
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "verify_results.py")], cwd=str(ROOT))
    print(f"[run_all] verifier exit code: {r.returncode}")
    sys.exit(r.returncode)

if __name__ == "__main__":
    main()
