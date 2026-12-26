#!/usr/bin/env python3
"""Run 17 isolated scratch-directory mutations (M1-M10 from SG01-SG06 + A1-A7 from SGR v3)
against derive_and_verify_sigma2_bvp_g03.py.
Every mutation runs in an isolated temporary directory pre-populated with both the mutated
script AND a pre-existing valid all_passed=True JSON file, and must:
  1. exit with returncode == 1
  2. produce empty stderr
  3. overwrite tal_sigma2_bvp_g03_sgr_results.json with a fresh payload having all_passed == False
Relative paths only; zero local absolute paths written to logs.
"""
from __future__ import annotations

import concurrent.futures
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC_PY = HERE / "derive_and_verify_sigma2_bvp_g03.py"
SRC_JSON = HERE / "tal_sigma2_bvp_g03_sgr_results.json"
LOG_PATH = HERE / "SGR_COMBINED_MUTATION_LOG_2026-12-26.txt"

MUTATIONS = [
    # --- SG01-SG06 mutations (M1-M10) ---
    (
        "M1_sigma2_minus2s_to_minuss",
        "Mutate formulas_exact['sigma2_from_L4_tot'] linear term -2*sigma -> -sigma",
        '    sigma2_parsed = parse_exact_math_expr(formulas_exact["sigma2_from_L4_tot"])',
        '    formulas_exact["sigma2_from_L4_tot"] = "-8*L4_tot/m0 - sigma**2 - sigma"\n    sigma2_parsed = parse_exact_math_expr(formulas_exact["sigma2_from_L4_tot"])',
    ),
    (
        "M2_SG04_sigma2_sign_flip",
        "Flip sign of -sigma**2 -> +sigma**2 in formulas_exact['sigma2_from_L4_tot']",
        '    sigma2_parsed = parse_exact_math_expr(formulas_exact["sigma2_from_L4_tot"])',
        '    formulas_exact["sigma2_from_L4_tot"] = "-8*L4_tot/m0 + sigma**2 - 2*sigma"\n    sigma2_parsed = parse_exact_math_expr(formulas_exact["sigma2_from_L4_tot"])',
    ),
    (
        "M3_SG05_omit_SR04",
        "Omit row SR_04 from the SR_01-SR_11 ledger",
        '    ledger = build_ledger(formulas_exact)',
        '    ledger = [r for r in build_ledger(formulas_exact) if r["id"] != "SR_04"]',
    ),
    (
        "M4_SG05_empty_ledger",
        "Replace SR_01-SR_11 ledger with empty list",
        '    ledger = build_ledger(formulas_exact)',
        '    ledger = []',
    ),
    (
        "M5_SG06_M4_nan_preexisting_json",
        "Inject NaN into star collocation_max_ode_residual with pre-existing passing JSON",
        '            "collocation_max_ode_residual": float(bc["collocation_max_ode_residual"]),',
        '            "collocation_max_ode_residual": float("nan"),',
    ),
    (
        "M6_SG02_brown_quartic_old_wrong_coeff",
        "Restore old wrong Brown quartic symbolic coefficient -1/8*(3+cs2)",
        '    brown_y2_expected = sp.Rational(1, 8) * (1 - cs2_s) * (rho_s + P_s)',
        '    brown_y2_expected = -sp.Rational(1, 8) * (3 + cs2_s) * (rho_s + P_s)',
    ),
    (
        "M7_SG01_drop_shift_in_L2",
        "Drop Kaluza-Klein shift elimination term in L_2^red",
        '    # Simpler exact algebraic form: pL2.nth(0) - pL2.nth(1)^2/(4*pL2.nth(2))\n    L2_red_raw = sp.together(pL2.nth(0) - pL2.nth(1)**2 / (4 * pL2.nth(2)))',
        '    # Simpler exact algebraic form (mutated: drop shift)\n    L2_red_raw = sp.together(pL2.nth(0))',
    ),
    (
        "M8_g03_ode_residual_breach",
        "Force G03 collocation_max_ode_residual above 1e-8 threshold",
        '        "collocation_max_ode_residual": max(s["collocation_max_ode_residual"] for s in all_stars),',
        '        "collocation_max_ode_residual": 1.0e-7,',
    ),
    (
        "M9_fixed_Mb_breach",
        "Force G03 max_fixed_Mb_rel_err above 1e-10 threshold",
        '        "max_fixed_Mb_rel_err": max(',
        '        "max_fixed_Mb_rel_err": 1.0e-8 + 0.0 * max(',
    ),
    (
        "M10_parser_ambiguous_expr",
        "Inject implicit-multiplication string into formulas_exact to verify strict parser rejection",
        '    exp_led = verify_exports_and_ledger(formulas_exact, ledger, canonical_exprs)',
        '    formulas_exact["sigma_EA_WF_over_Om_m0"] = "4*c14 (1 + sqrt(2))"\n    exp_led = verify_exports_and_ledger(formulas_exact, ledger, canonical_exprs)',
    ),
    # --- SGR v3 mutations (A1-A7) ---
    (
        "A1_brown_old_numeric_coeff",
        "Restore old wrong Brown quartic coefficient -0.125*(3+cs2) directly in numerical integrand",
        '            brown_c2 = evaluators["brown_quartic_y2_coeff"](cs2)',
        '            brown_c2 = -0.125 * (3.0 + cs2)',
    ),
    (
        "A2_zero_Delta_L4_Psi2",
        "Zero out assembled Delta_L4_Psi2 while leaving sector breakdowns nonzero",
        '    Delta_L4_Psi2 = dL4_l0_total + dL4_l2_total',
        '    Delta_L4_Psi2 = 0.0 * (dL4_l0_total + dL4_l2_total)',
    ),
    (
        "A3_flip_sign_dL4_l0_coupled",
        "Flip sign of actually used coupled l=0 quartic response dL4_l0_coupled",
        '    l0_form1, l0_form2, dL4_l0_scalar = eval_l0_two_forms()',
        '    dL4_l0_coupled = -dL4_l0_coupled\n    l0_form1, l0_form2, dL4_l0_scalar = eval_l0_two_forms()',
    ),
    (
        "A4_l0_hessian_old_plus_sign",
        "Restore old wrong E2 + (rho+P)/cs2 sign in munb_e_l0 (R1 regression)",
        '    munb_e_l0 = (rho_s + P_s) + eps_s * (rho_s + P_s) / cs2_s * dh_s + sp.Rational(1, 2) * eps_s**2 * (E2_s - (rho_s + P_s) / cs2_s) * dh_s**2',
        '    munb_e_l0 = (rho_s + P_s) + eps_s * (rho_s + P_s) / cs2_s * dh_s + sp.Rational(1, 2) * eps_s**2 * (E2_s + (rho_s + P_s) / cs2_s) * dh_s**2',
    ),
    (
        "A5_l2_homogeneous_K_sol_drop_JH2",
        "Drop J_H2 from K_sol_src (revert to homogeneous radial constraint, R2 regression)",
        '        K_v = evaluators["l2_K_sol_src"](*args, H0_v, H0p_v, dp_v, dpp_v, Sv, Uv, JH2_sc_v)',
        '        K_v = evaluators["l2_K_sol_src"](*args, H0_v, H0p_v, dp_v, dpp_v, Sv, Uv, 0.0 * JH2_sc_v)',
    ),
    (
        "A6_drop_l2_fluid_contact_Ch2",
        "Drop C_h2 ONLY from production dL4_l2_metric_fluid / dL4_l2_total sum while leaving diagnostic C_h2 intact (R3 regression)",
        '    dL4_l2_metric_fluid = dL4_l2_metric_fluid_reduced + C_h2',
        '    dL4_l2_metric_fluid = dL4_l2_metric_fluid_reduced + 0.0 * C_h2',
    ),
    (
        "A7_early_NaN_L4_direct",
        "Inject NaN into L4_direct with pre-existing all_passed=True JSON present",
        '    L4_direct = L4_aether_bulk + l4_brown_i + l4_tail',
        '    L4_direct = float("nan")',
    ),
]


def run_one(item):
    mid, desc, old_s, new_s = item
    t0 = time.time()
    src_text = SRC_PY.read_text(encoding="utf-8")
    count = src_text.count(old_s)
    if count != 1:
        return {
            "id": mid,
            "description": desc,
            "ok": False,
            "error": f"Expected 1 occurrence of patch target, found {count}",
        }
    mut_text = src_text.replace(old_s, new_s, 1)

    with tempfile.TemporaryDirectory(prefix=f"tal_sgr_mut_{mid}_") as tmp_dir:
        work = Path(tmp_dir)
        (work / "derive_and_verify_sigma2_bvp_g03.py").write_text(mut_text, encoding="utf-8")
        pre_json_path = work / "tal_sigma2_bvp_g03_sgr_results.json"
        shutil.copy2(SRC_JSON, pre_json_path)
        pre_bytes = pre_json_path.read_bytes()
        pre_data = json.loads(pre_bytes.decode("utf-8"))
        assert pre_data.get("all_passed") is True, "Pre-existing JSON must have all_passed=True"

        proc = subprocess.run(
            [sys.executable, "derive_and_verify_sigma2_bvp_g03.py"],
            cwd=str(work),
            capture_output=True,
            text=True,
            timeout=900,
        )

        post_bytes = pre_json_path.read_bytes()
        overwritten = (post_bytes != pre_bytes)
        post_data = json.loads(post_bytes.decode("utf-8"))
        post_all_passed = post_data.get("all_passed")

        tripped_g03 = []
        tripped_sgr_b = []
        tripped_sgr_g = []
        tripped_sym = []
        a6_details = None
        if "gate4" in post_data:
            tripped_g03 = [k for k, v in post_data["gate4"]["g03_evaluation"]["checks"].items() if not v["passed"]]
            tripped_sgr_b = [k for k, v in post_data["gate4"]["sgr_benchmark_evaluation"]["checks"].items() if not v["passed"]]
            tripped_sgr_g = [k for k, v in post_data["gate4"]["sgr_grid_evaluation"]["checks"].items() if not v["passed"]]
        if "gate1" in post_data and "symbolic_sgr01_sgr04" in post_data["gate1"]:
            tripped_sym = [k for k, v in post_data["gate1"]["symbolic_sgr01_sgr04"].items() if v is False]
        if mid == "A6_drop_l2_fluid_contact_Ch2" and "gate2" in post_data:
            g2_b = post_data["gate2"]["gamma2_sequence"][2]["sector_breakdown"]
            a6_details = {
                "diag_l2_schur_h2_contact_km": g2_b["l2_schur_h2_contact_km"],
                "diag_Delta_L4_Psi2_l2_fluid_contact_Ch2": g2_b["Delta_L4_Psi2_l2_fluid_contact_Ch2"],
                "prod_Delta_L4_Psi2_l2_reduced": g2_b["Delta_L4_Psi2_l2_reduced"],
                "prod_Delta_L4_Psi2_l2_total": g2_b["Delta_L4_Psi2_l2_total"],
                "contact_identity_rel_err": g2_b["l2_fluid_contact_identity_rel_err"],
                "alg_l2_form1_vs_form2": g2_b["l2_coupled_form1_vs_form2_rel_diff"],
                "fd4_l2_form1_vs_form2": g2_b["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]["form1_vs_form2_profile_rel_diff"],
            }

        ok = (
            proc.returncode == 1
            and proc.stderr == ""
            and overwritten
            and (post_all_passed is False)
        )
        return {
            "id": mid,
            "description": desc,
            "ok": ok,
            "returncode": proc.returncode,
            "stderr_empty": proc.stderr == "",
            "overwritten": overwritten,
            "post_all_passed": post_all_passed,
            "error_type": post_data.get("error_type"),
            "gates_summary": post_data.get("gates_summary"),
            "tripped_sym": tripped_sym,
            "tripped_g03": tripped_g03,
            "tripped_sgr_bench": tripped_sgr_b,
            "tripped_sgr_grid": tripped_sgr_g,
            "a6_details": a6_details,
            "wall_seconds": round(time.time() - t0, 2),
        }


def main() -> int:
    max_workers = min(len(MUTATIONS), max(2, min(8, os.cpu_count() or 4)))
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        results = list(ex.map(run_one, MUTATIONS))
    all_ok = all(r["ok"] for r in results)
    passed_count = sum(1 for r in results if r["ok"])
    wall = round(time.time() - t0, 2)

    lines = [
        "=== TAL SGR v3 + SG01-SG06 COMBINED ISOLATED SCRATCH MUTATION LOG (2026-12-26) ===",
        "Source script: derive_and_verify_sigma2_bvp_g03.py",
        f"Summary: {passed_count}/{len(results)} mutations rejected cleanly (exit=1, empty stderr, fresh all_passed=False JSON)",
        f"Wall time: {wall} s (workers={max_workers})",
        "",
    ]
    for r in results:
        status = "PASS" if r["ok"] else "FAIL"
        lines.append(f"--- {r['id']} : {status} ---")
        lines.append(f"  Description: {r.get('description')}")
        if "error" in r:
            lines.append(f"  Error: {r['error']}")
            continue
        lines.append(
            f"  exit={r['returncode']} | stderr_empty={r['stderr_empty']} | overwritten={r['overwritten']} "
            f"| post_all_passed={r['post_all_passed']} | error_type={r['error_type']} | t={r['wall_seconds']}s"
        )
        if r["gates_summary"]:
            failed_top = [k for k, v in r["gates_summary"].items() if not v]
            lines.append(f"  Failed top gates: {failed_top}")
        if r["tripped_sym"]:
            lines.append(f"  Tripped SGR symbolic checks: {r['tripped_sym']}")
        if r["tripped_g03"]:
            lines.append(f"  Tripped G03 checks: {r['tripped_g03']}")
        if r["tripped_sgr_bench"]:
            lines.append(f"  Tripped SGR benchmark checks: {r['tripped_sgr_bench']}")
        if r["tripped_sgr_grid"]:
            lines.append(f"  Tripped SGR grid checks: {r['tripped_sgr_grid']}")
        if r["a6_details"]:
            lines.append(f"  A6 G2_hc0.25 details: {json.dumps(r['a6_details'])}")
        lines.append("")

    log_text = "\n".join(lines) + "\n"
    LOG_PATH.write_text(log_text, encoding="utf-8")
    print(log_text)
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
