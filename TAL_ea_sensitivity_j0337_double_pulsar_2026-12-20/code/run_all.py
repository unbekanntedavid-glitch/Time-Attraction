#!/usr/bin/env python3
"""run_all.py — End-to-end reproduction runner for Steps 0, 1, 2, 3, and figures.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import subprocess
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "verify_step0_gates.py",
    "ea_moving_star_sensitivity.py",
    "pulsar_components.py",
    "joint_likelihood.py",
    "make_figures.py",
]

for sc in SCRIPTS:
    print(f"\n>>> Running {sc} ...", flush=True)
    subprocess.run([sys.executable, os.path.join(CODE_DIR, sc)], check=True)
print("\nAll pipeline scripts executed successfully.")
