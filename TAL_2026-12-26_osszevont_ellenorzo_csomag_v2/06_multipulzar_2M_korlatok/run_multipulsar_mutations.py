#!/usr/bin/env python3
"""
Isolated /tmp Mutation Audit Suite for TAL 2.01 M_sun Multi-Pulsar & 3G GW Bounds.
Verifies that >= 8 deliberate physics/numerical corruptions are rejected cleanly
(non-zero exit code + fresh all_passed=False JSON).

Standalone script (relative paths only).
License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import concurrent.futures
import json
import os
import time
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

BASE_DIR = Path(__file__).resolve().parent
MAIN_SCRIPT = BASE_DIR / "compute_tal_multipulsar_2M_bounds.py"
MAIN_JSON = BASE_DIR / "tal_multipulsar_2M_bounds_results.json"
LOG_OUT = BASE_DIR / "TAL_MULTIPULZAR_2M_MUTATION_LOG_2026-12-26.txt"

LICENSE_LINE = (
    "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi "
    "(ORCID: 0009-0005-6300-074X)"
)


def _replace_exact(text: str, old: str, new: str, tag: str) -> str:
    if old not in text:
        raise RuntimeError(f"Mutation {tag} target snippet not found.")
    return text.replace(old, new, 1)


MUTATIONS: List[Tuple[str, str, bool, Callable[[str], str]]] = [
    (
        "M01_uncached_tov_2p01_support_broken",
        "Uncached Gate 1: corrupt 2.01 M_sun existence check to require M_max >= 2.25 M_sun (fails SLy4/APR4/H4 uncached)",
        True,  # uncached!
        lambda s: _replace_exact(
            s,
            '"supports_2p01_Msun": bool(m_max >= 2.01 and m_max_tal >= 2.01),',
            '"supports_2p01_Msun": bool(m_max >= 2.25 and m_max_tal >= 2.25),',
            "M01",
        ),
    ),
    (
        "M02_grid_doubling_2p01_corrupted",
        "Gate 3: perturb N=1600 refined sigma_A by +1% so grid-doubling convergence fails",
        False,
        lambda s: _replace_exact(
            s,
            'rel_sig = abs(gd["sigma_A"] - base["sigma_A"]) / abs(gd["sigma_A"])',
            'rel_sig = abs(1.01 * gd["sigma_A"] - base["sigma_A"]) / abs(gd["sigma_A"])',
            "M02",
        ),
    ),
    (
        "M03_regression_1p46_1p20_perturbed",
        "Gate 4: perturb 1.46/1.20 M_sun regression sigma_A by +1e-5 so machine-precision regression fails",
        False,
        lambda s: _replace_exact(
            s,
            '"sigma_A": abs(rr["sigma_A"] - float(ref["sigma_A"])) / abs(float(ref["sigma_A"])),',
            '"sigma_A": abs(1.00001 * rr["sigma_A"] - float(ref["sigma_A"])) / abs(float(ref["sigma_A"])),',
            "M03",
        ),
    ),
    (
        "M04_gr_null_spurious_floor",
        "Gate 5: inject spurious 1e-12 floor into scalar dipole d2_S so exact GR-null fails",
        False,
        lambda s: _replace_exact(
            s,
            'd2_S = (5.0 / 96.0) * G_over_Geff * (delta_q ** 2)',
            'd2_S = (5.0 / 96.0) * G_over_Geff * (delta_q ** 2) + 1.0e-12',
            "M04",
        ),
    ),
    (
        "M05_j0348_orbital_period_corrupted",
        "Gate 6: corrupt PSR J0348+0432 orbital period by +5% so GR Pdot_b reproduction fails",
        False,
        lambda s: _replace_exact(
            s,
            'J0348_PB_DAYS = 0.102424062722',
            'J0348_PB_DAYS = 0.102424062722 * 1.05',
            "M05",
        ),
    ),
    (
        "M06_joint_likelihood_additivity_broken",
        "Gate 7: drop PSR J0348+0432 term from chi2_joint so joint likelihood additivity fails",
        False,
        lambda s: s.replace('"chi2_joint": chi2_1738 + chi2_0348,', '"chi2_joint": chi2_1738,'),
    ),
    (
        "M07_excluded_old_benchmark_as_surviving",
        "Gate 8: substitute excluded (5.0e-6, 4.0e-6) point as surviving benchmark so pulsar 95% CL audit fails",
        False,
        lambda s: _replace_exact(
            s,
            'surv_eval = eval_pulsars_from_raw_stars(SURV_C1, SURV_C14)',
            'surv_eval = eval_pulsars_from_raw_stars(5.0e-6, 4.0e-6)',
            "M07",
        ),
    ),
    (
        "M09_production_runtime_error_stale_json",
        "B03: pre-seed stale all_passed=True JSON and inject early RuntimeError in run_pipeline; verify real CLI overwrites JSON with all_passed=False and error",
        False,
        lambda s: _replace_exact(
            s,
            'def run_pipeline(out_json: Path = OUT_JSON, bvp_source_json: Path | None = None) -> Dict[str, Any]:\n    t0 = time.perf_counter()',
            'def run_pipeline(out_json: Path = OUT_JSON, bvp_source_json: Path | None = None) -> Dict[str, Any]:\n    t0 = time.perf_counter()\n    raise RuntimeError("injected_production_failure_M09")',
            "M09",
        ),
    ),
    (
        "M08_fisher_2pn_basis_sign_broken",
        "Gate 10: flip sign of dpsi_dlnMc 1PN term in 4x4 Fisher basis so the old Fisher benchmark reproduction fails",
        False,
        lambda s: _replace_exact(
            s,
            '+ (-1.0) * phi2 * x ** (-1.5)',
            '+ (+1.0) * phi2 * x ** (-1.5)',
            "M08",
        ),
    ),
]


def _run_one_mutation(spec: Tuple[str, str, bool, Callable[[str], str]]) -> Dict[str, Any]:
    mut_id, desc, uncached, mut_fn = spec
    tmp_dir = Path(tempfile.mkdtemp(prefix=f"tal_mp2m_{mut_id}_"))
    try:
        for fname in ("tal_sgr_bvp_core.py", "tal_2pn_spa_core.py"):
            shutil.copy2(BASE_DIR / fname, tmp_dir / fname)
        shutil.copytree(BASE_DIR / "inputs", tmp_dir / "inputs")
        bvp_copy = tmp_dir / "verified_bvp_source.json"
        shutil.copy2(MAIN_JSON, bvp_copy)

        orig_src = MAIN_SCRIPT.read_text(encoding="utf-8")
        mut_src = mut_fn(orig_src)
        # For M01 uncached fast-fail: stop right after Gate 1 if Gate 1 fails so we test real uncached TOV
        if mut_id == "M01_uncached_tov_2p01_support_broken":
            mut_src = _replace_exact(
                mut_src,
                '# Gate 1: Exact GR TOV M_max & 2.01 M_sun existence\n        eos_mmax_summary, brackets = compute_exact_gr_tov_mmax_and_brackets()\n        gate_1_passed = all(info["supports_2p01_Msun"] for info in eos_mmax_summary.values())',
                '# Gate 1: Exact GR TOV M_max & 2.01 M_sun existence\n        eos_mmax_summary, brackets = compute_exact_gr_tov_mmax_and_brackets()\n        gate_1_passed = all(info["supports_2p01_Msun"] for info in eos_mmax_summary.values())\n        if not gate_1_passed:\n            raise RuntimeError("Gate 1 uncached TOV M_max check failed")',
                "M01_fastfail",
            )
        (tmp_dir / "compute_tal_multipulsar_2M_bounds.py").write_text(mut_src, encoding="utf-8")
        if mut_id == "M09_production_runtime_error_stale_json":
            (tmp_dir / "tal_multipulsar_2M_bounds_results.json").write_text(
                json.dumps({"all_passed": True, "stale_marker": True}), encoding="utf-8"
            )

        cmd = [sys.executable, "compute_tal_multipulsar_2M_bounds.py"]
        if not uncached:
            cmd.extend(["--use-bvp-from", str(bvp_copy)])

        env = dict(os.environ)
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            env[key] = "1"
        t_start = time.perf_counter()
        proc = subprocess.run(
            cmd,
            cwd=str(tmp_dir),
            capture_output=True,
            text=True,
            timeout=1800,
            env=env,
        )
        elapsed = time.perf_counter() - t_start
        out_json = tmp_dir / "tal_multipulsar_2M_bounds_results.json"
        fresh_json_exists = out_json.exists()
        all_passed_val = None
        err_msg = ""
        failed_gates: List[str] = []
        if fresh_json_exists:
            payload = json.loads(out_json.read_text(encoding="utf-8"))
            all_passed_val = payload.get("all_passed")
            err_msg = str(payload.get("error", ""))
            gs = payload.get("gates_summary", {})
            for k, v in gs.items():
                if k.startswith("gate_") and v is False:
                    failed_gates.append(k)

        if mut_id == "M09_production_runtime_error_stale_json":
            stale_gone = fresh_json_exists and ("stale_marker" not in payload)
            err_kept = "injected_production_failure_M09" in err_msg
            rejected = bool(proc.returncode != 0 and fresh_json_exists and all_passed_val is False and stale_gone and err_kept)
        else:
            rejected = bool(proc.returncode != 0 and fresh_json_exists and all_passed_val is False)
        result = {
            "id": mut_id,
            "description": desc,
            "mode": "uncached_TOV" if uncached else "isolated_replay",
            "exit_code": proc.returncode,
            "fresh_json_exists": fresh_json_exists,
            "all_passed": all_passed_val,
            "failed_gates": failed_gates,
            "error": err_msg,
            "rejected": rejected,
            "elapsed_seconds": round(elapsed, 2),
        }
    except BaseException:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        raise
    shutil.rmtree(tmp_dir, ignore_errors=True)
    return result


def main() -> int:
    if not MAIN_JSON.exists():
        print("ERROR: Main results JSON missing. Run compute_tal_multipulsar_2M_bounds.py first.")
        return 1

    # Each cached replay is single-process; at most 2 run side by side, each with
    # single-threaded BLAS, so the isolated runs do not oversubscribe the CPU.
    # The uncached M01 stops right after Gate 1 (real TOV solve, no BVP stage).
    n_par = max(1, min(2, (os.cpu_count() or 2) // 2))
    with concurrent.futures.ThreadPoolExecutor(max_workers=n_par) as ex:
        results = list(ex.map(_run_one_mutation, MUTATIONS))

    n_rej = sum(1 for r in results if r["rejected"])
    n_tot = len(results)

    lines = [
        "TAL 2.01 M_sun Multi-Pulsar & 3G GW Mutation Audit Log (2026-12-26)",
        f"License: {LICENSE_LINE}",
        f"Summary: {n_rej}/{n_tot} isolated /tmp mutations rejected (non-zero exit + fresh all_passed=False JSON)",
        "=" * 88,
    ]
    for r in results:
        detail = f"failed_gates={r['failed_gates']}" if r["failed_gates"] else f"error={r['error']}"
        lines.append(
            f"[{ 'REJECTED' if r['rejected'] else 'MISSED' }] {r['id']} ({r['mode']}): "
            f"exit={r['exit_code']} all_passed={r['all_passed']} fresh_json={r['fresh_json_exists']} runtime={r['elapsed_seconds']}s | {detail}"
        )
        lines.append(f"    {r['description']}")
    lines.append("=" * 88)
    LOG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"mutations_rejected={n_rej}/{n_tot}")
    return 0 if n_rej == n_tot else 1


if __name__ == "__main__":
    sys.exit(main())
