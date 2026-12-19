#!/usr/bin/env python3
"""run_all.py — End-to-end pipeline runner from a clean extraction:
  1. code/derive_scalarization_and_boosted_aether.py (17/17 SymPy checks + kernel generation)
  2. code/solve_scalarization_and_boosted_aether.py (4-core DOP853 4-EOS scan)
  3. code/crosscheck_dual_solver.py (independent Radau @ 220 km + PPN C->0 verification)
  4. code/generate_figures.py (4 publication-grade 300-DPI figures)

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
STEPS = [
    "code/derive_scalarization_and_boosted_aether.py",
    "code/solve_scalarization_and_boosted_aether.py",
    "code/crosscheck_dual_solver.py",
    "code/generate_figures.py",
]

for script in STEPS:
    path = os.path.join(ROOT, script)
    print(f"\n=== Running {script} ===", flush=True)
    subprocess.run([sys.executable, path], cwd=ROOT, check=True)

print("\nAll pipeline stages finished cleanly.")
