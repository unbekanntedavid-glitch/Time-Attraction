#!/usr/bin/env python3
"""Master end-to-end runner for the hardened TAL-Einstein-Aether BH package.
Runs Steps 1-4 fail-hard FIRST, then Step 5, then figures, then package audit.
Any failed GR gate or closure check aborts immediately with a non-zero exit code.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CODE = ROOT / "code"


def run_step(script: str) -> None:
    t0 = time.time()
    print(f"\n>>> Running code/{script} ...", flush=True)
    proc = subprocess.run([sys.executable, "-u", str(CODE / script)], cwd=str(ROOT))
    if proc.returncode != 0:
        raise SystemExit(f"FAIL-HARD ABORT: code/{script} exited with code {proc.returncode}")
    print(f"<<< code/{script} PASSED in {time.time() - t0:.1f}s.", flush=True)


def main() -> None:
    t_all = time.time()
    run_step("step1_2_4_love_horizon_closure.py")
    run_step("step1_3_qnm_closure.py")
    run_step("step5_hardened_grid_and_lvk.py")
    run_step("make_figures.py")
    run_step("verify_package.py")
    print(f"\nALL 5 STEPS + FIGURES + AUDIT PASSED in {time.time() - t_all:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
