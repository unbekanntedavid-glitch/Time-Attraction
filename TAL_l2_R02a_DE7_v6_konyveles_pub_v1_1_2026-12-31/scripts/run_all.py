#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
Top-level runner for TAL R02a DE7 O(v^6) action bookkeeping package.
Runs:
  1. scripts/run_de7_v6_bookkeeping.py (expected exit code 2 due to unmodified G03 FAIL)
  2. scripts/verify_results.py (expected exit code 0)
  3. scripts/verify_results.py --self-test-negative (expected exit code 0)
Propagates exit code 2 when all DE7 & verification gates pass and unmodified G03 is FAIL.
"""
from __future__ import annotations
import subprocess
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent


def main() -> int:
    r1 = subprocess.run([sys.executable, str(SCRIPTS / "run_de7_v6_bookkeeping.py")])
    if r1.returncode not in (0, 2):
        print(f"[run_all] run_de7_v6_bookkeeping.py failed with exit code {r1.returncode}")
        return 1

    r2 = subprocess.run([sys.executable, str(SCRIPTS / "verify_results.py")])
    if r2.returncode != 0:
        print(f"[run_all] verify_results.py failed with exit code {r2.returncode}")
        return 1

    r3 = subprocess.run([sys.executable, str(SCRIPTS / "verify_results.py"), "--self-test-negative"])
    if r3.returncode != 0:
        print(f"[run_all] negative self-test failed with exit code {r3.returncode}")
        return 1

    print(f"[run_all] done — propagating exit code {r1.returncode}")
    return r1.returncode


if __name__ == "__main__":
    raise SystemExit(main())
