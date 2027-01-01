#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
import os
import platform
import subprocess
import sys
from importlib import metadata
from pathlib import Path

HERE = Path(__file__).resolve().parent

def versions():
    out = {"Python": platform.python_version()}
    for label, name in (("NumPy", "numpy"), ("SymPy", "sympy"), ("mpmath", "mpmath")):
        try:
            mod = __import__(name)
            out[label] = str(mod.__version__)
        except (ImportError, AttributeError):
            try:
                out[label] = metadata.version(name)
            except metadata.PackageNotFoundError:
                out[label] = "not installed"
    return out

def main():
    print("[run_all] versions: " + "; ".join(f"{k} {v}" for k, v in versions().items()), flush=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    p = subprocess.run([sys.executable, str(HERE / "verify_results.py"), "--self-test-negative"], env=env)
    # S22-01 erratum check of the GHY density identity and its multiplicative normalisation (not a Gauss-Codazzi proof).
    q = subprocess.run([sys.executable, str(HERE / "check_ghy_density_identity.py")], env=env)
    print(f"[run_all] verify_results.py exit {p.returncode}; check_ghy_density_identity.py exit {q.returncode}", flush=True)
    if q.returncode != 0:
        return 1
    return p.returncode

if __name__ == "__main__":
    raise SystemExit(main())
