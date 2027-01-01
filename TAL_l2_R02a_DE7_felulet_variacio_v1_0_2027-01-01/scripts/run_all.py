#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Top-level runner for DE7 surface variation package. Captures and returns verify_results.py exit code directly."""
from __future__ import annotations
import sys
sys.dont_write_bytecode = True
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

def main() -> int:
    cmd = [sys.executable, str(ROOT / "scripts" / "verify_results.py")]
    p = subprocess.run(cmd, cwd=str(ROOT))
    print(f"[run_all] directly captured exit code: {p.returncode}", flush=True)
    return p.returncode

if __name__ == "__main__":
    raise SystemExit(main())
