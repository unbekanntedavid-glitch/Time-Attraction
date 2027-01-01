#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Run verification of DE7 surface variation v1.3 package from clean extraction (never passes --build-skip-manifest)."""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

def main() -> int:
    p = subprocess.run([sys.executable, str(ROOT / "scripts" / "verify_results.py")], cwd=str(ROOT))
    return p.returncode

if __name__ == "__main__":
    raise SystemExit(main())
