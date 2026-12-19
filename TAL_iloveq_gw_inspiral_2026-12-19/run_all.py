#!/usr/bin/env python3
"""run_all.py — End-to-end reproducible pipeline for the TAL I-Love-Q & GW Inspiral package.

Executes in order:
  1. code/derive_iloveq_and_gw.py       (18/18 SymPy checks + kernel codegen)
  2. code/solve_iloveq_tal.py           (Module A: I-Love-Q across 4 EOSs & 9 branches)
  3. code/solve_gw_inspiral_fisher.py   (Module B: O(V) s_hat_A + 6-param Fisher forecasts)
  4. code/crosscheck_dual_solver.py     (Independent DOP853 vs Radau + quadrature checks)
  5. code/generate_figures.py           (4 publication-grade 300-DPI figures)

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "code/derive_iloveq_and_gw.py",
    "code/solve_iloveq_tal.py",
    "code/solve_gw_inspiral_fisher.py",
    "code/crosscheck_dual_solver.py",
    "code/generate_figures.py",
]


def main():
    for rel in SCRIPTS:
        print(f"\n>>> Running {rel} ...", flush=True)
        subprocess.run([sys.executable, os.path.join(ROOT, rel)], cwd=ROOT, check=True)
    print("\nPipeline finished successfully.", flush=True)


if __name__ == "__main__":
    main()
