#!/usr/bin/env python3
"""
Unified standalone verification runner for the 2PN TAL gravitational-wave phase
derivation suite (EIH conservative -> nondipole flux -> dipole d2/d4/d5/d6 -> SPA phase).

By default, runs in an isolated temporary directory so package files are never
mutated. Pass --with-mutations to also execute all 4 isolated mutation suites
(8 + 10 + 9 + 10 = 37 mutations). Pass --in-place to regenerate JSON outputs
and mutation logs directly inside the package directory.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import argparse
import contextlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import sympy as sp

HERE = Path(__file__).resolve().parent

SOLVERS: List[Tuple[str, str, str, int]] = [
    ("EIH_2PN", "derive_and_verify_tal_2pn_eih.py", "tal_2pn_eih_results.json", 47),
    ("NONDIPOLE_1PN", "derive_and_verify_tal_nondipole_flux.py", "tal_nondipole_flux_results.json", 57),
    ("DIPOLE_D4_2PN", "derive_and_verify_tal_dipole_d4.py", "tal_dipole_d4_results.json", 71),
    ("SPA_2PN", "derive_and_verify_tal_2pn_spa_phase.py", "tal_2pn_spa_phase_results.json", 43),
]

MUTATION_SUITES: List[Tuple[str, str, str, int]] = [
    ("EIH_2PN", "run_2pn_eih_mutations.py", "TAL_2PN_EIH_MUTATION_LOG_2026-12-26.txt", 8),
    ("NONDIPOLE_1PN", "run_nondipole_flux_mutations.py", "TAL_NONDIPOLE_FLUX_MUTATION_LOG_2026-12-26.txt", 10),
    ("DIPOLE_D4_2PN", "run_dipole_d4_mutations.py", "TAL_DIPOL_D4_MUTATION_LOG_2026-12-26.txt", 9),
    ("SPA_2PN", "run_2pn_spa_mutations.py", "TAL_2PN_SPA_MUTATION_LOG_2026-12-26.txt", 10),
]


def count_float_atoms_in_formulas(obj: Any) -> int:
    """Recursively parse symbolic formula strings and count SymPy Float atoms."""
    if isinstance(obj, dict):
        return sum(count_float_atoms_in_formulas(v) for v in obj.values())
    if isinstance(obj, list):
        return sum(count_float_atoms_in_formulas(v) for v in obj)
    if isinstance(obj, str):
        # Skip prose/descriptions; only sympify algebraic expressions
        if any(tok in obj for tok in (" ", "==", ":")) and not re.search(r"[+\-*/^()]", obj):
            return 0
        try:
            expr = sp.sympify(obj)
            if isinstance(expr, sp.Basic):
                return len(expr.atoms(sp.Float))
        except Exception:
            return 0
    return 0


def inspect_solver_json(tag: str, data: Dict[str, Any], expected_gates: int) -> Tuple[bool, int, int, int, str]:
    all_passed = bool(data.get("all_passed", False))
    passed_count = 0
    total_count = 0
    float_atoms = count_float_atoms_in_formulas(data.get("exact_symbolic_formulas", {}))

    if tag in ("EIH_2PN", "NONDIPOLE_1PN"):
        summary = data.get("symbolic_gates_summary", {})
        passed_count = int(summary.get("passed_checks", 0))
        total_count = int(summary.get("total_checks", 0))
    elif tag == "DIPOLE_D4_2PN":
        passed_count = int(data.get("passed_gates_count", 0))
        total_count = int(data.get("total_gates_count", 0))
        g7 = data.get("gates", {}).get("gate7_provenance_ledger_and_zero_float_audit", {})
        if g7.get("zero_float_atoms_across_all_symbolic_expressions") is not True:
            float_atoms += 1
    elif tag == "SPA_2PN":
        passed_count = int(data.get("passed_gates_count", 0))
        total_count = int(data.get("total_gates_count", 0))
        float_atoms += int(data.get("float_atoms_in_symbolic_expressions", 1))

    ok = (
        all_passed
        and passed_count == expected_gates
        and total_count == expected_gates
        and float_atoms == 0
    )
    detail = f"all_passed={all_passed} gates={passed_count}/{total_count} float_atoms={float_atoms}"
    return ok, passed_count, total_count, float_atoms, detail


def count_mutations_from_log(log_text: str) -> Tuple[int, int]:
    m = re.findall(r"SUMMARY:\s*(\d+)/(\d+)\s+(?:isolated\s+scratch\s+)?mutations", log_text, flags=re.IGNORECASE)
    if m:
        return int(m[-1][0]), int(m[-1][1])
    rej_lines = re.findall(r"^\[REJECTED\]\s+M\d+", log_text, flags=re.MULTILINE)
    all_m_lines = re.findall(r"^\[(?:REJECTED|FAILED|FAIL|UNEXPECTED)\]\s+M\d+", log_text, flags=re.MULTILINE)
    if all_m_lines:
        return len(rej_lines), len(all_m_lines)
    return 0, 0


def run_suite(with_mutations: bool, in_place: bool) -> int:
    t0 = time.perf_counter()

    with contextlib.ExitStack() as stack:
        if in_place:
            work_dir = HERE
        else:
            tmp_name = stack.enter_context(tempfile.TemporaryDirectory(prefix="tal_2pn_clean_run_"))
            work_dir = Path(tmp_name)
            for _, script, _, _ in SOLVERS:
                shutil.copy2(HERE / script, work_dir / script)
            if with_mutations:
                for _, script, _, _ in MUTATION_SUITES:
                    shutil.copy2(HERE / script, work_dir / script)
            shutil.copytree(HERE / "inputs", work_dir / "inputs")
        total_passed = 0
        total_expected = 0
        total_float_atoms = 0
        all_ok = True

        print("=== 2PN TAL EXACT RATIONAL SYMBOLIC VERIFICATION SUITE ===")
        print(f"Mode: {'in-place' if in_place else 'isolated-scratch (package files untouched)'}")

        for tag, script, out_json, expected in SOLVERS:
            ts = time.perf_counter()
            proc = subprocess.run(
                [sys.executable, script],
                cwd=str(work_dir),
                capture_output=True,
                text=True,
                check=False,
            )
            dt = time.perf_counter() - ts
            json_path = work_dir / out_json
            if proc.returncode != 0 or proc.stderr.strip() != "" or not json_path.is_file():
                all_ok = False
                print(
                    f"[FAIL] {tag}: rc={proc.returncode} stderr_len={len(proc.stderr)} "
                    f"json_exists={json_path.is_file()} ({dt:.2f}s)"
                )
                if proc.stderr.strip():
                    print(proc.stderr.strip(), file=sys.stderr)
                return 1

            data = json.loads(json_path.read_text(encoding="utf-8"))
            ok, passed, total, float_atoms, detail = inspect_solver_json(tag, data, expected)
            total_passed += passed
            total_expected += total
            total_float_atoms += max(float_atoms, 0)
            status = "PASS" if ok else "FAIL"
            print(f"[{status}] {tag:14s} | {detail} | {dt:.2f}s")
            if not ok:
                all_ok = False

        print(
            f"--- Symbolic summary: {total_passed}/{total_expected} exact rational gates passed, "
            f"{total_float_atoms} Float atoms ---"
        )
        if not all_ok or total_passed != 218 or total_float_atoms != 0:
            return 1

        if with_mutations:
            print("\n=== 2PN TAL ISOLATED MUTATION SUITES ===")
            mut_passed_total = 0
            mut_expected_total = 0
            for tag, script, log_name, expected_m in MUTATION_SUITES:
                tm = time.perf_counter()
                proc = subprocess.run(
                    [sys.executable, script],
                    cwd=str(work_dir),
                    capture_output=True,
                    text=True,
                    check=False,
                )
                dt = time.perf_counter() - tm
                log_path = work_dir / log_name
                if proc.returncode != 0 or proc.stderr.strip() != "" or not log_path.is_file():
                    print(
                        f"[FAIL] {tag} mutations: rc={proc.returncode} stderr_len={len(proc.stderr)} "
                        f"log_exists={log_path.is_file()} ({dt:.2f}s)"
                    )
                    if proc.stderr.strip():
                        print(proc.stderr.strip(), file=sys.stderr)
                    return 1
                log_txt = log_path.read_text(encoding="utf-8")
                mp, mt = count_mutations_from_log(log_txt)
                ok_m = (proc.returncode == 0) and (mp == expected_m) and (mt == expected_m)
                mut_passed_total += mp
                mut_expected_total += expected_m
                print(f"[{'PASS' if ok_m else 'FAIL'}] {tag:14s} | mutations_rejected={mp}/{expected_m} | {dt:.2f}s")
                if not ok_m:
                    all_ok = False

            print(f"--- Mutation summary: {mut_passed_total}/{mut_expected_total} isolated mutations rejected cleanly ---")
            if not all_ok or mut_passed_total != 37:
                return 1

        print(f"\nALL CHECKS PASSED ({time.perf_counter() - t0:.2f}s total).")
        return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Run all 2PN TAL exact rational verification scripts.")
    parser.add_argument(
        "--with-mutations",
        action="store_true",
        help="Also run all 4 isolated mutation suites (37 mutations total).",
    )
    parser.add_argument(
        "--in-place",
        action="store_true",
        help="Write regenerated JSON outputs and mutation logs directly into the package directory.",
    )
    args = parser.parse_args()
    return run_suite(with_mutations=args.with_mutations, in_place=args.in_place)


if __name__ == "__main__":
    sys.exit(main())
