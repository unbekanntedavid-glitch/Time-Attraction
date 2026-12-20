#!/usr/bin/env python3
"""
Master Runner for TAL_bh_polar_qnm_love_2026-12-20.

Usage:
  python3 code/run_all.py          # Regenerates figures + runs all verification & live smoke gates
  python3 code/run_all.py --full   # Re-runs symbolic derivation, Solver A, Solver B, figures, and verification
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def run_step(script: str) -> None:
    print(f"\n>>> Running {script} ...", flush=True)
    subprocess.run([sys.executable, str(ROOT / "code" / script)], check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run TAL_bh_polar_qnm_love_2026-12-20 pipeline.")
    parser.add_argument("--full", action="store_true", help="Re-run symbolic derivation and both numerical solvers from scratch.")
    args = parser.parse_args()

    if args.full:
        run_step("derive_bh_polar_love.py")
        run_step("solve_bh_tidal_love.py")
        run_step("solve_bh_polar_qnm.py")

    run_step("make_figures.py")
    run_step("verify_package.py")


if __name__ == "__main__":
    main()
