#!/usr/bin/env python3
"""
Isolated /tmp scratch mutation harness for the TAL 2PN + T07 Fisher-matrix
detectability module.

Runs 8 targeted mutations (M01-M08) in isolated temporary directories without
modifying the production directory, verifying that every mutation exits non-zero
and writes a fresh JSON report with all_passed == False.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Callable, List, Tuple


def _replace_once(src: str, old: str, new: str) -> str:
    if old not in src:
        raise RuntimeError(f"Mutation anchor not found: {old[:80]!r}")
    return src.replace(old, new, 1)


MUTATIONS: List[Tuple[str, str, Callable[[str], str], str, bool]] = [
    (
        "M01_gr_null_corruption",
        "Inject 1e-8 rad phase offset into GR-null test (Delta_psi == 0)",
        lambda s: _replace_once(
            s,
            "proj_zero = fisher_orthogonal_projection(f, df_w, psd, amp_avg_40, basis_2pn, np.zeros_like(f))",
            "proj_zero = fisher_orthogonal_projection(f, df_w, psd, amp_avg_40, basis_2pn, 1e-8 * (f / 100.0) ** (-3.5))",
        ),
        "gate_1_gr_null",
        False,
    ),
    (
        "M02_pure_1pn_basis_leakage",
        "Drop 1PN f^(-1) term from basis_1pn to induce pure-(t_c,phi_c,M_c,nu) leakage",
        lambda s: _replace_once(
            s,
            "(f / 100.0) ** (-1.0),",
            "(f / 100.0) ** (-0.5),",
        ),
        "gate_2_pure_1pn_basis_null",
        False,
    ),
    (
        "M03_pure_2pn_gr_basis_leakage",
        "Corrupt dpsi_dnu in 2PN GR Fisher basis by +2% on test vector",
        lambda s: _replace_once(
            s,
            "pure_2pn = basis_2pn @ test_dtheta",
            "pure_2pn = basis_2pn @ test_dtheta + 1e-3 * (f / 100.0) ** (-3.5)",
        ),
        "gate_3_pure_2pn_gr_basis_null",
        False,
    ),
    (
        "M04_psd_corruption",
        "Inject negative noise PSD into aLIGO analytic fit",
        lambda s: _replace_once(
            s,
            "+ 17.7622",
            "- 1000.0",
        ),
        "gate_0_psd_positivity_and_finiteness",
        False,
    ),
    (
        "M05_distance_scaling_break",
        "Break 1/D_L amplitude scaling (D_m -> D_m**1.05)",
        lambda s: _replace_once(
            s,
            "* (C_LIGHT_M_S / (math.pi ** (2.0 / 3.0) * D_m))",
            "* (C_LIGHT_M_S / (math.pi ** (2.0 / 3.0) * (D_m ** 1.05)))",
        ),
        "gate_4_distance_and_orientation_scaling",
        False,
    ),
    (
        "M06_t07_sign_flip",
        "Flip sign of Delta_R4_T07_full in T07 propagation",
        lambda s: _replace_once(
            s,
            'float(t07_entry["spa_2pn_t07_impact"]["Delta_R4_T07_full"])',
            '-float(t07_entry["spa_2pn_t07_impact"]["Delta_R4_T07_full"])',
        ),
        "gate_8_t07_sign_and_directional_consistency",
        False,
    ),
    (
        "M07_quadrature_convergence_break",
        "Degrade main quadrature grid from N=2000 to N=12",
        lambda s: _replace_once(
            s,
            "N_QUAD_MAIN = 2000",
            "N_QUAD_MAIN = 12",
        ),
        "gate_5_quadrature_grid_doubling_N2000_vs_N4000",
        False,
    ),
    (
        "M08_stale_passing_json_overwrite",
        "Pre-seed stale all_passed=True JSON and verify M02 overwrites it with fresh all_passed=False",
        lambda s: _replace_once(
            s,
            "(f / 100.0) ** (-1.0),",
            "(f / 100.0) ** (-0.5),",
        ),
        "gate_2_pure_1pn_basis_null",
        True,
    ),
    (
        "M09_production_runtime_error_stale_json",
        "Pre-seed stale all_passed=True JSON and inject early RuntimeError in run_study(); verify real CLI overwrites JSON with all_passed=False and error",
        lambda code: _replace_once(
            code,
            "def run_study() -> Dict[str, Any]:\n    t0 = time.perf_counter()",
            "def run_study() -> Dict[str, Any]:\n    t0 = time.perf_counter()\n    raise RuntimeError('injected_production_failure_M09')",
        ),
        "__RUNTIME_ERROR__",
        True,
    ),
]


def main() -> int:
    t0 = time.perf_counter()
    base_dir = Path(__file__).resolve().parent
    src_script = base_dir / "compute_tal_fisher_detectability.py"
    src_inputs = base_dir / "inputs"
    log_path = base_dir / "TAL_FISHER_MUTATION_LOG_2026-12-26.txt"

    orig_code = src_script.read_text(encoding="utf-8")
    lines: List[str] = [
        "TAL 2PN + T07 Fisher-Matrix Detectability -- Isolated Scratch Mutation Audit",
        "License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        "=" * 82,
    ]

    rejected_count = 0
    for mid, desc, mutator, expected_gate, seed_stale in MUTATIONS:
        tmp_dir = Path(tempfile.mkdtemp(prefix=f"tal_fisher_{mid}_"))
        t_m0 = time.perf_counter()
        ok = False
        detail = ""
        try:
            shutil.copytree(src_inputs, tmp_dir / "inputs")
            mut_code = mutator(orig_code)
            mut_script = tmp_dir / "compute_tal_fisher_detectability.py"
            mut_script.write_text(mut_code, encoding="utf-8")
            out_json = tmp_dir / "tal_fisher_detectability_results.json"

            if seed_stale:
                out_json.write_text(
                    json.dumps({"all_passed": True, "stale_marker": True}),
                    encoding="utf-8",
                )

            proc = subprocess.run(
                [sys.executable, str(mut_script)],
                cwd=str(tmp_dir),
                capture_output=True,
                text=True,
                timeout=120,
            )

            fresh_exists = out_json.exists()
            parsed = json.loads(out_json.read_text(encoding="utf-8")) if fresh_exists else {}
            stale_gone = "stale_marker" not in parsed
            all_passed_false = parsed.get("all_passed") is False
            if expected_gate == "__RUNTIME_ERROR__":
                gate_failed = "injected_production_failure_M09" in str(parsed.get("error", ""))
            else:
                gate_failed = parsed.get("gates", {}).get(expected_gate, {}).get("passed") is False

            ok = (proc.returncode != 0) and fresh_exists and stale_gone and all_passed_false and gate_failed
            detail = (
                f"exit={proc.returncode} | fresh_json={fresh_exists} | stale_gone={stale_gone} | "
                f"all_passed={parsed.get('all_passed')} | {expected_gate}.passed="
                f"{parsed.get('gates', {}).get(expected_gate, {}).get('passed')}"
            )
        except Exception as exc:
            detail = f"HARNESS_ERROR: {exc!r}"
        shutil.rmtree(tmp_dir, ignore_errors=True)

        dt = time.perf_counter() - t_m0
        status = "REJECTED_OK" if ok else "UNEXPECTED_PASS"
        if ok:
            rejected_count += 1
        line = f"[{status}] {mid} ({dt:.2f}s) -- {desc} || {detail}"
        lines.append(line)
        print(line)

    total_dt = time.perf_counter() - t0
    summary = f"SUMMARY: {rejected_count}/{len(MUTATIONS)} isolated scratch mutations rejected cleanly ({total_dt:.2f}s)."
    lines.append("=" * 82)
    lines.append(summary)
    log_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(summary)
    return 0 if rejected_count == len(MUTATIONS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
