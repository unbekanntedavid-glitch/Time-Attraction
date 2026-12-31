#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Run computation and verification end-to-end. Expected exit code: 2 (inherited G03 FAIL)."""
from __future__ import annotations
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

def main():
    r1 = subprocess.run([sys.executable, str(ROOT / "scripts" / "compute.py")], cwd=str(ROOT))
    if r1.returncode != 0:
        sys.exit(r1.returncode)
    r2 = subprocess.run([sys.executable, str(ROOT / "scripts" / "verify_results.py")], cwd=str(ROOT))
    sys.exit(r2.returncode)

if __name__ == "__main__":
    main()
