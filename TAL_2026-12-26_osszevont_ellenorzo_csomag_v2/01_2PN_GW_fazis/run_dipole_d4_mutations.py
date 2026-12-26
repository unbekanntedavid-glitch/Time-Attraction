#!/usr/bin/env python3
"""Isolated scratch-mutation suite for derive_and_verify_tal_dipole_d4.py.

Each mutation runs in a fresh temporary directory without touching any delivered
file. Every mutation must fail cleanly: exit code 1, empty stderr, and a freshly
written tal_dipole_d4_results.json with all_passed == False (including overwriting
a pre-seeded stale passing JSON).

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from concurrent.futures import ThreadPoolExecutor
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOLVER = HERE / "derive_and_verify_tal_dipole_d4.py"
LOG_PATH = HERE / "TAL_DIPOL_D4_MUTATION_LOG_2026-12-26.txt"

MUTATIONS = [
    (
        "M01_sign_flip_d2_S",
        '    d2_S_A = (G / G_eff) * ra["c_S_dip0"] * Delta_q**2',
        '    d2_S_A = -(G / G_eff) * ra["c_S_dip0"] * Delta_q**2',
        False,
    ),
    (
        "M02_corrupt_ST_d4_rad_coeff",
        '    c_S_rad1pn_A = 4 * ra["c_S_interf_13_ratio"] - 2 * nu',
        '    c_S_rad1pn_A = 4 * ra["c_S_interf_13_ratio"] - 3 * nu',
        False,
    ),
    (
        "M03_corrupt_EA_d2_YBBY_coeff",
        "    C_EA_ybby = sp.Rational(4, 3) * (W_EA_dip_S1 + W_EA_dip_S0)",
        "    C_EA_ybby = sp.Rational(5, 3) * (W_EA_dip_S1 + W_EA_dip_S0)",
        False,
    ),
    (
        "M04_break_symmetric_binary_zero",
        "    d4_TAL_pure_A = d4_S_pure_A + d4_EA_A + d4_cross",
        "    d4_TAL_pure_A = d4_S_pure_A + d4_EA_A + d4_cross + sp.Rational(1, 100) * G / G_eff",
        False,
    ),
    (
        "M05_omit_provenance_ledger_entry",
        "    ledger = build_provenance_ledger()",
        "    ledger = build_provenance_ledger()[:-1]",
        False,
    ),
    (
        "M06_double_count_quadrupole_dipole_bridge",
        "    Delta_d4_qd_interf = sp.Rational(1, 6) * (G / G_eff) * (q_plus**2 - q_bar**2)",
        "    Delta_d4_qd_interf = sp.Rational(1, 3) * (G / G_eff) * (q_plus**2 - q_bar**2)",
        False,
    ),
    (
        "M07_corrupt_1p5pn_scalar_dipole_tail_pi",
        "    d5_S_A = d2_S_A * (2 + gbar_TAL) * sp.pi",
        "    d5_S_A = d2_S_A * (3 + gbar_TAL) * sp.pi",
        False,
    ),
    (
        "M08_corrupt_spa_QD_d4_coupling",
        "        + eps_dip * (d2_p * v_spa ** (-2) + d4_p + d5_p * v_spa + d6_p * v_spa**2) / f0_p",
        "        + eps_dip * (d2_p * v_spa ** (-2) + 2 * d4_p + d5_p * v_spa + d6_p * v_spa**2) / f0_p",
        True,
    ),
    (
        "M09_float_atom_rejection_and_stale_json_overwrite",
        "        phi_m2_qd, phi_0_qd, phi_1_qd, phi_2_qd, rho2_dd, rho3_dd, rho4_dd,",
        '        phi_m2_qd, phi_0_qd, phi_1_qd, phi_2_qd, rho2_dd, rho3_dd, rho4_dd, sp.Float("0.5"),',
        True,
    ),
]


def run_one_mutation(src: str, name: str, old: str, new: str, seed_passing_json: bool):
    if old not in src:
        return False, f"{name}: PATCH_TARGET_NOT_FOUND"
    mutated = src.replace(old, new, 1)
    tmp_dir = Path(tempfile.mkdtemp(prefix=f"tal_dip_mut_{name}_"))
    try:
        script_path = tmp_dir / "derive_and_verify_tal_dipole_d4.py"
        json_path = tmp_dir / "tal_dipole_d4_results.json"
        script_path.write_text(mutated, encoding="utf-8")
        if seed_passing_json:
            json_path.write_text(
                json.dumps({"all_passed": True, "stale_marker": True}) + "\n",
                encoding="utf-8",
            )
        t0 = time.perf_counter()
        proc = subprocess.run(
            [sys.executable, str(script_path)],
            cwd=str(tmp_dir),
            capture_output=True,
            text=True,
            timeout=180,
        )
        dt = time.perf_counter() - t0
        exit_one = proc.returncode == 1
        stderr_empty = proc.stderr == ""
        json_ok = False
        stale_cleared = True
        if json_path.exists():
            data = json.loads(json_path.read_text(encoding="utf-8"))
            json_ok = data.get("all_passed") is False
            if seed_passing_json and "stale_marker" in data:
                stale_cleared = False
        ok = exit_one and stderr_empty and json_ok and stale_cleared
        msg = (
            f"{name}: {'PASS_REJECTED' if ok else 'FAIL'} | "
            f"exit={proc.returncode} | stderr_empty={stderr_empty} | "
            f"json_all_passed_false={json_ok} | stale_cleared={stale_cleared} | "
            f"time={dt:.2f}s | stdout={proc.stdout.strip()}"
        )
        shutil.rmtree(tmp_dir, ignore_errors=True)
        return ok, msg
    except Exception as exc:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        return False, f"{name}: EXCEPTION {type(exc).__name__}: {exc}"


def main() -> int:
    t_all = time.perf_counter()
    src = SOLVER.read_text(encoding="utf-8")
    lines = [
        "TAL Higher-Order Dipole Radiation (d_2, d_4, d_5, d_6) Isolated Mutation Log (2026-12-26)",
        "License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        "=" * 78,
    ]
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [
            pool.submit(run_one_mutation, src, name, old, new, seed)
            for name, old, new, seed in MUTATIONS
        ]
        results = [f.result() for f in futures]
    passed = 0
    for ok, msg in results:
        lines.append(msg)
        if ok:
            passed += 1
    dt_all = time.perf_counter() - t_all
    lines.append("=" * 78)
    lines.append(
        f"SUMMARY: {passed}/{len(MUTATIONS)} mutations cleanly rejected "
        f"(exit=1, empty stderr, fresh all_passed=False JSON, wall={dt_all:.2f}s)."
    )
    LOG_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0 if passed == len(MUTATIONS) else 1


if __name__ == "__main__":
    sys.exit(main())
