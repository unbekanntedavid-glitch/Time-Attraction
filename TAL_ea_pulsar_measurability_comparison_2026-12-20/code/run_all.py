#!/usr/bin/env python3
"""run_all.py — Master standalone runner for TAL_ea_pulsar_measurability_comparison_2026-12-20.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import subprocess
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))


def run_step(script_name):
    path = os.path.join(CODE_DIR, script_name)
    print("\n>>> Running " + script_name + " ...")
    subprocess.run([sys.executable, path], check=True)


def main():
    run_step("measurability_analysis.py")
    run_step("make_figures.py")
    run_step("verify_package.py")
    print("\n=== MASTER PIPELINE SUCCEEDED (EXIT 0) ===")


if __name__ == "__main__":
    main()
