#!/usr/bin/env python3
"""Isolated scratch-mutation suite for derive_and_verify_tal_nondipole_flux.py.

Runs 10 targeted mutations in isolated temporary scratch directories without
touching any production file. Every mutation must fail cleanly:
  - exit code == 1
  - empty stderr
  - fresh tal_nondipole_flux_results.json with all_passed == False
  - Mutation M10 additionally pre-populates a stale all_passed=True JSON to
    verify overwrite-on-error behavior.

License: CC BY-NC 4.0 International — (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOLVER = HERE / "derive_and_verify_tal_nondipole_flux.py"
LOG_PATH = HERE / "TAL_NONDIPOLE_FLUX_MUTATION_LOG_2026-12-26.txt"

MUTATIONS = [
    (
        "M01_routeB_rho1_sign_flip",
        "w1_coeff_abs = -sp.Rational(1, 2) * c_v4_abs - c_v2r_abs / Ge_s - c_r2_abs / Ge_s**2",
        "w1_coeff_abs = -sp.Rational(1, 2) * c_v4_abs - c_v2r_abs / Ge_s + c_r2_abs / Ge_s**2",
        False,
    ),
    (
        "M02_gr_f2_coeff_corrupt",
        "f2_GR_expected = -sp.Rational(1247, 336) - sp.Rational(35, 12) * nu",
        "f2_GR_expected = -sp.Rational(1245, 336) - sp.Rational(35, 12) * nu",
        False,
    ),
    (
        "M03_st_scalar_quad_coeff_corrupt",
        "c_S_I2_m2 = sp.cancel(sp.Rational(1, 30) * 2 * (2**6) * norm2_tensor2(I2_m2) / sp.Rational(32, 5))",
        "c_S_I2_m2 = sp.cancel(sp.Rational(1, 28) * 2 * (2**6) * norm2_tensor2(I2_m2) / sp.Rational(32, 5))",
        False,
    ),
    (
        "M04_st_beta_dipole_sign_flip",
        "+ dip_to_squad_A * beta_asym_comb**2",
        "- dip_to_squad_A * beta_asym_comb**2",
        False,
    ),
    (
        "M05_ea_sum_of_squares_sign_corrupt",
        "W_EA_S0 = (c14 - 2 * S_bar) ** 2 / (6 * c14 * (2 - c14) * cS**5)",
        "W_EA_S0 = (c14 + 2 * S_bar) ** 2 / (6 * c14 * (2 - c14) * cS**5)",
        False,
    ),
    (
        "M06_sigma2_double_counting",
        "+ 2 * (c_I2_GR_1pn + c_I2_TAL_dK)",
        "+ 2 * (c_I2_GR_1pn + 2 * c_I2_TAL_dK)",
        False,
    ),
    (
        "M07_provenance_ledger_omission",
        "ledger = build_provenance_ledger()",
        "ledger = build_provenance_ledger()[:-1]",
        False,
    ),
    (
        "M08_provenance_ledger_invalid_status",
        '"status": "open_parameterized_unclosed_1pn_flux_term",',
        '"status": "unclassified_custom_status",',
        False,
    ),
    (
        "M09_spa_phase_coupling_corrupt",
        'sp.diff(phi2_B1, f4_p) - sp.Rational(40, 9), "d_phi2_B1_df4"',
        'sp.diff(phi2_B1, f4_p) - sp.Rational(41, 9), "d_phi2_B1_df4"',
        False,
    ),
    (
        "M10_float_atom_and_stale_json_overwrite",
        "cT2 = sp.Integer(1)",
        "cT2 = sp.Float(1.0)",
        True,
    ),
]


def run_one_mutation(src: str, name: str, old: str, new: str, seed_passing_json: bool):
    if old not in src:
        return False, f"{name}: pattern not found in solver source"
    mutated = src.replace(old, new, 1)
    tmp_dir = Path(tempfile.mkdtemp(prefix=f"tal_nd_mut_{name}_"))
    try:
        mut_solver = tmp_dir / "derive_and_verify_tal_nondipole_flux.py"
        mut_json = tmp_dir / "tal_nondipole_flux_results.json"
        mut_solver.write_text(mutated, encoding="utf-8")
        if seed_passing_json:
            mut_json.write_text(
                json.dumps({"all_passed": True, "stale_marker": "MUST_BE_OVERWRITTEN"}),
                encoding="utf-8",
            )
        t0 = time.time()
        proc = subprocess.run(
            [sys.executable, str(mut_solver)],
            cwd=str(tmp_dir),
            capture_output=True,
            text=True,
            timeout=120,
        )
        dt = time.time() - t0
        stderr_empty = proc.stderr.strip() == ""
        exit_one = proc.returncode == 1
        json_ok = False
        stale_cleared = True
        if mut_json.exists():
            data = json.loads(mut_json.read_text(encoding="utf-8"))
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
    src = SOLVER.read_text(encoding="utf-8")
    lines = [
        "TAL 0PN/1PN Non-Dipole Radiation Flux Isolated Mutation Log (2026-12-26)",
        "License: CC BY-NC 4.0 International — (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        "=" * 78,
    ]
    passed = 0
    for name, old, new, seed in MUTATIONS:
        ok, msg = run_one_mutation(src, name, old, new, seed)
        lines.append(msg)
        if ok:
            passed += 1
    lines.append("=" * 78)
    lines.append(f"SUMMARY: {passed}/{len(MUTATIONS)} mutations cleanly rejected (exit=1, empty stderr, all_passed=False JSON).")
    LOG_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0 if passed == len(MUTATIONS) else 1


if __name__ == "__main__":
    sys.exit(main())
