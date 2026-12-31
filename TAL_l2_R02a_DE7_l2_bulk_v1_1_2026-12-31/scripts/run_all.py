#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
import subprocess
import sys
from pathlib import Path

HERE=Path(__file__).resolve().parent

def main():
    # The verifier recomputes every result without overwriting the stored result.
    p=subprocess.run([sys.executable,str(HERE/"verify_results.py"),"--self-test-negative"])
    return p.returncode

if __name__=="__main__":
    raise SystemExit(main())
