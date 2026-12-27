#!/usr/bin/env python3
"""
Negative-control mutation suite for TAL sigma_A^(3) reference-star verification (javitott v2: S3-R02 + S3-R03).
Runs 10 targeted mutations in isolated temporary sandboxes without modifying the workspace,
respecting PYTHON_CPU_COUNT (default 2 workers) to avoid CPU contention.
Every mutation MUST exit with code 1, trigger its expected gate failure(s), and produce 0 tracebacks.

License: Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)
"""
import concurrent.futures
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time


MUTATIONS = [
    (
        "M01_corrupt_logged_G0_reporting",
        "G0_val = float(fem_obj.cp.G)",
        "G0_val = float(fem_obj.cp.G) * (1.0 + 1e-6 * x)",
        "G02_fixed_G0_across_all_stencil_points",
        "Corrupts only the logged G0_val variable (tests G0 reporting audit, not actual coupling retuning).",
    ),
    (
        "M02_corrupt_faa_di_bruno_sign",
        "s3_expected = 48 * L6_s / m0 - s1**3 - 6 * s1**2 - 3 * s1 * s2 - 8 * s1 - 6 * s2",
        "s3_expected = 48 * L6_s / m0 - s1**3 - 6 * s1**2 - 3 * s1 * s2 - 8 * s1 + 6 * s2",
        "G01_symbolic_worldline_and_K6_exact",
        "Flips the sign of the -6*s2 term in the symbolic worldline/Faa di Bruno target identity.",
    ),
    (
        "M03_corrupt_6pt_stencil_weight",
        "s3_6pt = -(-17.0 * g0 + 71.0 * g1 - 118.0 * g2 + 98.0 * g3 - 41.0 * g4 + 7.0 * g5) / (4.0 * h**3)",
        "s3_6pt = -(-17.0 * g0 + 70.5 * g1 - 118.0 * g2 + 98.0 * g3 - 41.0 * g4 + 7.0 * g5) / (4.0 * h**3)",
        "G06_stencil_plateau_and_richardson",
        "Perturbs a 6-point third-derivative stencil weight from 71.0 to 70.5.",
    ),
    (
        "M04_omit_Psi3_l1_in_route1",
        "L6_tot_no_tail = L6_direct_no_tail + dL6_31_f1 + dL6_33_f1 + dL6_phi_q",
        "L6_tot_no_tail = L6_direct_no_tail + dL6_33_f1 + dL6_phi_q",
        "G11_route1_vs_route2_on_shell_cross_check",
        "Drops the O(v^3) l=1 odd-parity aether backreaction dL6_31_f1 in Route 1.",
    ),
    (
        "M05_inject_sympy_float_atom",
        "x_v = sp.Rational(1, 2) * sp.series(sp.log(1 + v**2), v, 0, 8).removeO()",
        'x_v = sp.Float("0.5") * sp.series(sp.log(1 + v**2), v, 0, 8).removeO()',
        "G03_zero_symbolic_float_atoms",
        "Injects an explicit SymPy Float atom into the symbolic boost-rapidity expansion.",
    ),
    (
        "M06_corrupt_m0_normalization",
        "dg = _safe_log1p_neg_ratio(S_val, fem_obj.bg.m0)",
        "dg = _safe_log1p_neg_ratio(S_val, 1.005 * fem_obj.bg.m0)",
        "G05_lower_order_regression_sigma1_sigma2",
        "Corrupts the reference mass m0 denominator normalization by +0.5% (does not vary Brown baryon number).",
    ),
    (
        "M07_drop_lower_order_faa_di_bruno_term",
        "g3_fdb = sp.expand(fppp0 * up0**3 + 3 * fpp0 * up0 * upp0 + fp0 * uppp0)",
        "g3_fdb = sp.expand(fppp0 * up0**3)",
        "G01_symbolic_worldline_and_K6_exact",
        "Drops the lower-order derivative terms 3*f''(0)*u'(0)*u''(0) + f'(0)*u'''(0) from the third-order chain rule.",
    ),
    (
        "M08_real_retune_fem_cp_G",
        "G0_solve_log.append(float(fem_obj.cp.G))",
        'object.__setattr__(fem_obj.cp, "G", G0_CALIBRATED * (1.0 + 1e-6 * x)); G0_solve_log.append(float(fem_obj.cp.G))',
        "G02_fixed_G0_across_all_stencil_points",
        "Retunes the frozen Couplings.G via object.__setattr__ before solve(), testing real point-by-point coupling retuning (plain assignment raises FrozenInstanceError).",
    ),
    (
        "M09_fem_solve_constant_grad_max_iter",
        '_, Q_lin, _, _, _, _ = fem_prod.solve(1.0e-4, tol=1e-16, max_iter=10, label="frozen_Psi1_lin")',
        (
            "class _ConstGradDouble(NonlinearBoostFEM):\n"
            "        def __init__(self, base_fem):\n"
            "            self.n_nodes = base_fem.n_nodes; self.n_dof = base_fem.n_dof; self.fixed = base_fem.fixed; self.conv_tracker = base_fem.conv_tracker\n"
            "        def action_and_grad(self, v, Q): return 1.0, np.ones_like(Q)\n"
            "        def assemble_hessian(self, v, Q): return csc_matrix(np.eye(self.n_dof))\n"
            '    _ConstGradDouble(fem_prod).solve(1.0e-4, tol=1e-16, max_iter=2, label="test_double_const_grad")\n'
            '    _, Q_lin, _, _, _, _ = fem_prod.solve(1.0e-4, tol=1e-16, max_iter=10, label="frozen_Psi1_lin")'
        ),
        "G15_all_fem_solves_converged_and_finite",
        "Runs the real NonlinearBoostFEM.solve() on a constant-gradient test double hitting max_iter without convergence.",
    ),
    (
        "M10_fem_solve_nan_grad",
        '_, Q_lin, _, _, _, _ = fem_prod.solve(1.0e-4, tol=1e-16, max_iter=10, label="frozen_Psi1_lin")',
        (
            "class _NaNGradDouble(NonlinearBoostFEM):\n"
            "        def __init__(self, base_fem):\n"
            "            self.n_nodes = base_fem.n_nodes; self.n_dof = base_fem.n_dof; self.fixed = base_fem.fixed; self.conv_tracker = base_fem.conv_tracker\n"
            "        def action_and_grad(self, v, Q):\n"
            "            g = np.zeros_like(Q); g[2, 1] = float('nan'); return 1.0, g\n"
            '    _NaNGradDouble(fem_prod).solve(1.0e-4, tol=1e-16, max_iter=2, label="test_double_nan_grad")\n'
            '    _, Q_lin, _, _, _, _ = fem_prod.solve(1.0e-4, tol=1e-16, max_iter=10, label="frozen_Psi1_lin")'
        ),
        "G15_all_fem_solves_converged_and_finite",
        "Runs the real NonlinearBoostFEM.solve() on a NaN-gradient test double triggering immediate non-finite rejection.",
    ),
]


def run_one_mutation(args):
    here, name, old_str, new_str, expected_gate, scope_note = args
    t0 = time.time()
    with tempfile.TemporaryDirectory(prefix=f"tal_mut_{name}_") as tmp:
        shutil.copy2(os.path.join(here, "tal_sgr_bvp_core.py"), os.path.join(tmp, "tal_sgr_bvp_core.py"))
        src_path = os.path.join(here, "compute_tal_sigmaA3_reference_star.py")
        dst_path = os.path.join(tmp, "compute_tal_sigmaA3_reference_star.py")
        with open(src_path, "r", encoding="utf-8") as f:
            code = f.read()
        if old_str not in code:
            return {
                "name": name,
                "scope_note": scope_note,
                "returncode": -1,
                "expected_gate": expected_gate,
                "has_traceback": False,
                "failed_gates": [],
                "passed_control": False,
                "stdout": "Target pattern not found",
                "stderr": "",
                "elapsed": round(time.time() - t0, 2),
            }
        mutated = code.replace(old_str, new_str, 1)
        with open(dst_path, "w", encoding="utf-8") as f:
            f.write(mutated)

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "1"
        env["OPENBLAS_NUM_THREADS"] = "1"
        env["MKL_NUM_THREADS"] = "1"
        env["NUMEXPR_NUM_THREADS"] = "1"

        proc = subprocess.run(
            [sys.executable, dst_path],
            cwd=tmp,
            env=env,
            capture_output=True,
            text=True,
            timeout=900,
        )
        has_tb = ("Traceback" in proc.stderr) or ("Traceback" in proc.stdout)
        failed_gates = []
        res_path = os.path.join(tmp, "tal_sigmaA3_reference_star_results.json")
        if os.path.exists(res_path):
            with open(res_path, "r", encoding="utf-8") as f:
                res_data = json.load(f)
            failed_gates = [k for k, v in res_data.get("gates", {}).items() if not v]

        passed_control = (
            proc.returncode == 1
            and (not has_tb)
            and (expected_gate in failed_gates)
        )
        return {
            "name": name,
            "scope_note": scope_note,
            "expected_gate": expected_gate,
            "returncode": proc.returncode,
            "has_traceback": has_tb,
            "failed_gates": failed_gates,
            "passed_control": passed_control,
            "stdout": proc.stdout.strip(),
            "stderr": proc.stderr.strip(),
            "elapsed": round(time.time() - t0, 2),
        }


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    t0 = time.time()
    workers = int(os.environ.get("PYTHON_CPU_COUNT", "2"))
    workers = max(1, min(workers, len(MUTATIONS)))
    tasks = [(here, *m) for m in MUTATIONS]
    results = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(run_one_mutation, tasks):
            results.append(res)

    all_ok = all(r.get("passed_control", False) for r in results)
    lines = [
        "TAL sigma_A^(3) Reference-Star Negative-Control Mutation Suite (2026-12-27, javitott v2)",
        "License: Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)",
        f"Parallel workers: {workers} (PYTHON_CPU_COUNT)",
        f"Total wall time: {time.time() - t0:.2f} s",
        f"Controls passed: {sum(1 for r in results if r.get('passed_control'))}/{len(results)}",
        "-" * 78,
    ]
    for r in results:
        lines.append(f"[{r['name']}]")
        lines.append(f"  scope          : {r['scope_note']}")
        lines.append(f"  expected_gate  : {r['expected_gate']}")
        lines.append(f"  returncode     : {r['returncode']} (required: 1)")
        lines.append(f"  has_traceback  : {r['has_traceback']} (required: False)")
        lines.append(f"  failed_gates   : {', '.join(r['failed_gates'])}")
        lines.append(f"  control_status : {'PASS' if r['passed_control'] else 'FAIL'} ({r['elapsed']} s)")
        lines.append(f"  stdout_summary : {r['stdout'].splitlines()[0] if r['stdout'] else ''}")
        lines.append("")

    log_text = "\n".join(lines) + "\n"
    log_path = os.path.join(here, "TAL_SIGMAA3_MUTATION_LOG_2026-12-27_javitott_v2.txt")
    with open(log_path, "w", encoding="utf-8") as f:
        f.write(log_text)
    print(log_text)
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
