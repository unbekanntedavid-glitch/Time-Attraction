#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Print the interpreter and library versions of the environment that runs the package."""
from __future__ import annotations
import platform
import sys

def environment_line() -> str:
    import numpy
    import sympy
    import mpmath
    return (f"Python {platform.python_version()} ({platform.python_implementation()}), "
            f"NumPy {numpy.__version__}, SymPy {sympy.__version__}, mpmath {mpmath.__version__}")

def print_environment(prefix: str = "[env]") -> None:
    print(f"{prefix} {environment_line()}")

if __name__ == "__main__":
    print_environment()
    sys.exit(0)
