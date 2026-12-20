#!/usr/bin/env python3
"""run_all.py — Execute Steps 0, 1, 2, 3 and regenerate fig1..fig4 from relative paths.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import subprocess
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "verify_step0_gates.py",
    "ea_moving_star_sensitivity.py",
    "pulsar_network_components.py",
    "joint_likelihood_3d.py",
    "make_figures.py",
]


def main():
    for sc in SCRIPTS:
        path = os.path.join(CODE_DIR, sc)
        print(f"\n=== Running {sc} ===", flush=True)
        subprocess.run([sys.executable, path], check=True)
    print("\nAll stages (Steps 0-3 + figures) executed cleanly.")


if __name__ == "__main__":
    main()
