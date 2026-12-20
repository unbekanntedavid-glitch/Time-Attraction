#!/usr/bin/env python3
"""run_all.py — End-to-end driver for TAL_ea_reachable_window_roadmap_2026-12-20.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import subprocess
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    for script in ("roadmap_analysis.py", "make_figures.py", "verify_package.py"):
        path = os.path.join(CODE_DIR, script)
        print(f"\n>>> Running {script} ...")
        res = subprocess.run([sys.executable, path], check=False)
        if res.returncode != 0:
            sys.exit(res.returncode)
    print("\nAll scripts exited 0.")


if __name__ == "__main__":
    main()
