#!/usr/bin/env python3
"""run_all.py — Master reproducible pipeline for TAL Empirical Detectability Study.

Executes in strict order:
  1. Checkpoint 1A: code/verify_eos_gate.py
  2. Checkpoint 1B: code/verify_unified_model_gate.py
  3. Step 2:        code/allowed_region.py
  4. Step 3:        code/channel_ranking.py
  5. Step 4:        code/winning_channel_closure.py
  6. Figures:       code/make_figures.py

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import subprocess
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))

STEPS = [
    "verify_eos_gate.py",
    "verify_unified_model_gate.py",
    "allowed_region.py",
    "channel_ranking.py",
    "winning_channel_closure.py",
    "make_figures.py",
]


def main():
    for script in STEPS:
        path = os.path.join(CODE_DIR, script)
        print(f"\n>>> Running {script} ...")
        res = subprocess.run([sys.executable, path], check=False)
        if res.returncode != 0:
            raise SystemExit(f"ABORTED: {script} exited with code {res.returncode}")
    print("\n[run_all] ALL pipeline stages passed with exit code 0.")


if __name__ == "__main__":
    main()
