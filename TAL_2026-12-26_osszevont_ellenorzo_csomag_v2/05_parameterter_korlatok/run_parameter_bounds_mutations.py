#!/usr/bin/env python3
"""
Isolated /tmp scratch mutation audit for direct-BVP compute_tal_parameter_bounds.py.
Every mutation runs in a fresh temporary directory and must be rejected with
non-zero exit code and a freshly written all_passed=False JSON.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Callable, List, Tuple


def mut_code(old: str, new: str) -> Callable[[Path], None]:
    def _apply(work: Path) -> None:
        p = work / "compute_tal_parameter_bounds.py"
        txt = p.read_text(encoding="utf-8")
        if old not in txt:
            raise RuntimeError(f"Mutation anchor not found: {old!r}")
        p.write_text(txt.replace(old, new, 1), encoding="utf-8")
    return _apply


def mut_input_json(rel_path: str, old: str, new: str) -> Callable[[Path], None]:
    def _apply(work: Path) -> None:
        p = work / rel_path
        txt = p.read_text(encoding="utf-8")
        if old not in txt:
            raise RuntimeError(f"Input JSON anchor not found: {old!r}")
        p.write_text(txt.replace(old, new, 1), encoding="utf-8")
    return _apply


MUTATIONS: List[Tuple[str, str, Callable[[Path], None]]] = [
    (
        "M01_wrong_alpha1_factor",
        "Change alpha1 = -4*c14 to -2*c14 (breaks G1 alpha2 identity)",
        mut_code("alpha1 = -4.0 * c14", "alpha1 = -2.0 * c14"),
    ),
    (
        "M02_corrupt_cT2",
        "Perturb cT2 from 1.0 to 1.0 + 1e-6 (breaks G1 GW170817 identity)",
        mut_code("cT2 = 1.0", "cT2 = 1.0 + 1.0e-6"),
    ),
    (
        "M03_break_gr_null",
        "Add constant 1e-12 offset to d2_S (breaks G2 GR-null)",
        mut_code("d2_S = (5.0 / 96.0) * G_over_Geff * (delta_q ** 2)", "d2_S = (5.0 / 96.0) * G_over_Geff * (delta_q ** 2) + 1.0e-12"),
    ),
    (
        "M04_corrupt_quadratic_sA_scaling",
        "Perturb delta_s**2 with cubic term in d2_EA (breaks G3 quadratic scaling)",
        mut_code("d2_EA_S1 = (5.0 / 24.0) * G_over_Geff * (delta_s ** 2) * W_S1", "d2_EA_S1 = (5.0 / 24.0) * G_over_Geff * (delta_s ** 2) * (1.0 + 100.0 * abs(delta_s)) * W_S1"),
    ),
    (
        "M05_corrupt_fisher_repro",
        "Perturb c1_1sig_avg_calc by 5% (breaks G4 Fisher benchmark reproduction)",
        mut_code("c1_1sig_avg_calc = c1_b / rho_40_avg", "c1_1sig_avg_calc = 1.05 * c1_b / rho_40_avg"),
    ),
    (
        "M06_disable_cherenkov_cV2",
        "Allow cV2 < 1 in stability predicate (breaks G6 Cherenkov rejection)",
        mut_code("(cV2 >= 1.0 - 1.0e-15)", "(cV2 >= 0.0)"),
    ),
    (
        "M07_corrupt_bvp_input_all_passed",
        "Flip all_passed to false in scratch direct-BVP diagnostic input JSON (breaks G7 input gate)",
        mut_input_json("inputs/tal_b01_direct_bvp_diagnostic_results.json", '"all_passed": true', '"all_passed": false'),
    ),
    (
        "M08_corrupt_contour_root_check",
        "Scale d2_chk by 1.01 in contour root verification (breaks G8 root residual)",
        mut_code("max_contour_resid = max(max_contour_resid, abs(d2_chk - target_d2_2sig) / target_d2_2sig)", "max_contour_resid = max(max_contour_resid, abs(1.01 * d2_chk - target_d2_2sig) / target_d2_2sig)"),
    ),
    (
        "M09_production_runtime_error_stale_json",
        "Pre-seed stale all_passed=True JSON and inject early RuntimeError in _main_impl; verify real CLI overwrites JSON with all_passed=False and error",
        mut_code(
            "def _main_impl() -> int:\n    t0 = time.perf_counter()\n",
            "def _main_impl() -> int:\n    t0 = time.perf_counter()\n    raise RuntimeError('injected_production_failure_M09')\n",
        ),
    ),
]


def main() -> int:
    base_dir = Path(__file__).resolve().parent
    lines: List[str] = [
        "TAL Parameter-Space Constraints (Direct BVP) -- Isolated /tmp Mutation Audit Log",
        "License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        "=" * 78,
    ]
    rejected = 0
    for mid, desc, fn in MUTATIONS:
        with tempfile.TemporaryDirectory(prefix=f"tal_pb_{mid}_") as tmp:
            work = Path(tmp)
            shutil.copy2(base_dir / "compute_tal_parameter_bounds.py", work / "compute_tal_parameter_bounds.py")
            shutil.copytree(base_dir / "inputs", work / "inputs")
            out_json = work / "tal_parameter_bounds_results.json"
            if mid == "M09_production_runtime_error_stale_json":
                out_json.write_text(json.dumps({"all_passed": True, "stale_marker": True}), encoding="utf-8")
            fn(work)
            proc = subprocess.run(
                [sys.executable, "-B", "compute_tal_parameter_bounds.py"],
                cwd=work,
                capture_output=True,
                text=True,
            )
            failed_gates: List[str] = []
            json_all_passed = None
            stale_gone = True
            error_kept = True
            if out_json.exists():
                data = json.loads(out_json.read_text(encoding="utf-8"))
                json_all_passed = data.get("all_passed")
                failed_gates = [k for k, v in data.get("gates", {}).items() if isinstance(v, dict) and not v.get("passed")]
                stale_gone = "stale_marker" not in data
                if mid == "M09_production_runtime_error_stale_json":
                    error_kept = "injected_production_failure_M09" in str(data.get("error", ""))
            if mid == "M09_production_runtime_error_stale_json":
                is_rejected = (proc.returncode != 0) and (json_all_passed is False) and stale_gone and error_kept
            else:
                is_rejected = (proc.returncode != 0) and (json_all_passed is False) and (len(failed_gates) >= 1)
            if is_rejected:
                rejected += 1
            status = "REJECTED_OK" if is_rejected else "MISSED_FAIL"
            lines.append(
                f"{mid}: {status} | rc={proc.returncode} | all_passed={json_all_passed} | "
                f"failed_gates={failed_gates} | {desc}"
            )

    lines.append("=" * 78)
    lines.append(f"Summary: {rejected}/{len(MUTATIONS)} isolated mutations rejected cleanly.")
    log_text = "\n".join(lines) + "\n"
    (base_dir / "TAL_PARAMETERTER_MUTATION_LOG_2026-12-26.txt").write_text(log_text, encoding="utf-8")
    print(log_text)
    return 0 if rejected == len(MUTATIONS) else 1


if __name__ == "__main__":
    sys.exit(main())
