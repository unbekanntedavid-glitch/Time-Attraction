#!/usr/bin/env python3
"""Regenerate all symbolic derivations, numerical BH solutions, QNMs,
dual-solver cross-checks, and publication figures from scratch.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "code/derive_bh_aether.py",
    "code/solve_bh_metric_and_shadow.py",
    "code/solve_bh_qnm.py",
    "code/crosscheck_dual_solver.py",
    "code/generate_figures.py",
]

for script in SCRIPTS:
    path = os.path.join(ROOT, script)
    print(f"\n>>> Running {script} ...")
    subprocess.check_call([sys.executable, path], cwd=ROOT)

print("\nAll 5 pipeline scripts succeeded.")
