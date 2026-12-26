#!/usr/bin/env python3
"""
Isolated Scratch-Mutation Verification Suite for TAL T07 Third-Order Sensitivities
==================================================================================
Runs 7 independent mutations (M01-M07) in fresh /tmp scratch directories without
modifying any real file in the working directory. Proves that each distinct stencil,
sign, regression, propagation, step-halving, or stale-JSON corruption is rejected
with non-zero exit code and fresh all_passed=False JSON output.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

HERE = Path(__file__).resolve().parent
OUT_LOG = HERE / "TAL_T07_MUTATION_LOG_2026-12-26.txt"
SRC_FILES = (
    "tal_sgr_bvp_core.py",
    "tal_2pn_spa_core.py",
    "compute_tal_t07_sensitivities.py",
)


def _patch_file(path: Path, old: str, new: str) -> None:
    txt = path.read_text(encoding="utf-8")
    if old not in txt:
        raise RuntimeError(f"Mutation anchor not found in {path.name}: {old!r}")
    path.write_text(txt.replace(old, new, 1), encoding="utf-8")


def _run_one_mutation(
    mut_id: str,
    desc: str,
    mutator: Callable[[Path], None],
    harness_code: str,
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix=f"tal_t07_{mut_id}_") as tmp:
        td = Path(tmp)
        for fn in SRC_FILES:
            shutil.copy2(HERE / fn, td / fn)
        mutator(td)
        hp = td / f"run_{mut_id}.py"
        hp.write_text(harness_code, encoding="utf-8")
        proc = subprocess.run(
            [sys.executable, str(hp)],
            cwd=str(td),
            capture_output=True,
            text=True,
            timeout=300,
        )
        out_json = td / "mut_result.json"
        parsed = json.loads(out_json.read_text(encoding="utf-8")) if out_json.exists() else None
        all_passed_val = parsed.get("all_passed") if isinstance(parsed, dict) else None
        rejected = bool(proc.returncode != 0 and all_passed_val is False)
        return {
            "id": mut_id,
            "description": desc,
            "exit_code": proc.returncode,
            "json_all_passed": all_passed_val,
            "rejected": rejected,
            "elapsed_s": round(time.perf_counter() - t0, 2),
            "stdout_tail": proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else "",
            "stderr_tail": proc.stderr.strip().splitlines()[-1] if proc.stderr.strip() else "",
        }


def build_mutations() -> List[Tuple[str, str, Callable[[Path], None], str]]:
    # Fast BVP single-star harness (G2_hc0.25)
    h_star = """
import json, sys
from pathlib import Path
import tal_sgr_bvp_core as bvp
import compute_tal_t07_sensitivities as drv
_, sg_ev = bvp.run_gate1_symbolic()
_, sgr_ev = bvp.build_symbolic_sgr(sg_ev)
drv._SHARED_EVALUATORS.update(sg_ev)
drv._SHARED_EVALUATORS.update(sgr_ev)
task = {"kind": "polytrope", "label": "G2_hc0.25", "eos_name": "Poly_Gamma2_K100", "Gamma": 2.0, "K": 100.0, "hc": 0.25, "n_quad": 800}
row = drv._solve_t07_for_star(task)
out = {
    "all_passed": bool(row["passed"]),
    "t07_ok": bool(row["t07_fixed_Mb_third_order"]["passed"]),
    "mass_ok": bool(row["mass_sequence_derivatives_phiinf_0"]["passed"]),
    "betap_rel": row["t07_fixed_Mb_third_order"]["betap_A_step_halving_rel_diff"],
    "kppg_rel": row["t07_fixed_Mb_third_order"]["kppg_A_step_halving_rel_diff"],
}
Path("mut_result.json").write_text(json.dumps(out), encoding="utf-8")
print(f"M_STAR all_passed={out['all_passed']} t07_ok={out['t07_ok']} mass_ok={out['mass_ok']} bp_rel={out['betap_rel']:.3e}")
sys.exit(0 if out["all_passed"] else 1)
"""

    # Fast EIH/SPA T07 propagation harness (no symbolic SGR BVP needed -> ~2s!)
    h_spa_prop = """
import json, sys
from pathlib import Path
import tal_2pn_spa_core as spa
import compute_tal_t07_sensitivities as drv
calc = spa.TAL2PNSPACalculator()
cp = {"G": 1.0, "c1": 5.0e-6, "c2": 4.00103200026e-6, "c14": 4.0e-6}
r1 = {
    "label": "G2_hc0.25", "eos": "Poly_Gamma2_K100", "M_Msun": 0.9812162323780698,
    "base_sensitivities": {
        "alpha_A": -0.0016367211569341459, "sigma_A": 2.2296223379852503e-6,
        "sigma2_on_shell": -6.372269448623888e-6, "beta_A": -1.798711507617903e-6,
        "kappa_A": 1.8882194260828693e-3,
    },
    "t07_fixed_Mb_third_order": {
        "betap_A": 2.454978e-8, "kppg_A": 1.257610, "kpgg_A_on_shell": -2.254001e-3,
    },
}
r2 = {
    "label": "G1p8_hc0.20", "eos": "Poly_Gamma1p8_K30", "M_Msun": 1.0219940674889163,
    "base_sensitivities": {
        "alpha_A": -0.0017056738371302763, "sigma_A": 1.955720009589308e-6,
        "sigma2_on_shell": -5.995124349617219e-6, "beta_A": -1.5503969770215087e-6,
        "kappa_A": 2.081069800518874e-3,
    },
    "t07_fixed_Mb_third_order": {
        "betap_A": 1.85e-8, "kppg_A": 1.38, "kpgg_A_on_shell": -2.10e-3,
    },
}
ev = drv._evaluate_binary_t07_impact(calc, r1, r2, cp, "G2 + G1p8")
out = {
    "all_passed": bool(ev["passed"]),
    "e4_lin_vs_exact_rel_err": ev["eih_2pn_t07_impact"]["Delta_e4_linear_vs_exact_rel_err"],
}
Path("mut_result.json").write_text(json.dumps(out), encoding="utf-8")
print(f"M_SPA all_passed={out['all_passed']} e4_rel={out['e4_lin_vs_exact_rel_err']:.3e}")
sys.exit(0 if out["all_passed"] else 1)
"""

    # Stale passing JSON overwrite harness
    h_stale = """
import json, sys
from pathlib import Path
import tal_2pn_spa_core as spa
import compute_tal_t07_sensitivities as drv
stale_path = Path("tal_t07_sensitivities_results.json")
stale_path.write_text(json.dumps({"all_passed": True, "stale_marker": True}), encoding="utf-8")
calc = spa.TAL2PNSPACalculator()
cp = {"G": 1.0, "c1": 5.0e-6, "c2": 4.00103200026e-6, "c14": 4.0e-6}
r1 = {
    "label": "G2_hc0.25", "eos": "Poly_Gamma2_K100", "M_Msun": 0.9812162323780698,
    "base_sensitivities": {
        "alpha_A": -0.0016367211569341459, "sigma_A": 2.2296223379852503e-6,
        "sigma2_on_shell": -6.372269448623888e-6, "beta_A": -1.798711507617903e-6,
        "kappa_A": 1.8882194260828693e-3,
    },
    "t07_fixed_Mb_third_order": {
        "betap_A": 2.454978e-8, "kppg_A": 1.257610, "kpgg_A_on_shell": -2.254001e-3,
    },
}
ev = drv._evaluate_binary_t07_impact(calc, r1, r1, cp, "G2 + G2")
fresh = {"all_passed": bool(ev["passed"]), "stale_marker": False, "binary": ev["binary"]}
stale_path.write_text(json.dumps(fresh, indent=2), encoding="utf-8")
data = json.loads(stale_path.read_text(encoding="utf-8"))
Path("mut_result.json").write_text(json.dumps(data), encoding="utf-8")
print(f"M_STALE all_passed={data['all_passed']} stale_marker={data['stale_marker']}")
sys.exit(0 if data["all_passed"] else 1)
"""

    return [
        (
            "M01_stencil_order_corrupt",
            "Corrupt 5-point second-derivative stencil center weight (-30.0 -> -28.0) in _d2_5pt",
            lambda td: _patch_file(
                td / "compute_tal_t07_sensitivities.py",
                "return (-d[-2.0 * h] + 16.0 * d[-h] - 30.0 * d[0.0] + 16.0 * d[h] - d[2.0 * h]) / (12.0 * h * h)",
                "return (-d[-2.0 * h] + 16.0 * d[-h] - 28.0 * d[0.0] + 16.0 * d[h] - d[2.0 * h]) / (12.0 * h * h)",
            ),
            h_star,
        ),
        (
            "M02_betap_sign_flip",
            "Flip sign of fine-step betap_A in _solve_t07_for_star (breaks fixed-Mb step-halving gate)",
            lambda td: _patch_file(
                td / "compute_tal_t07_sensitivities.py",
                "betap_fine = _d2_5pt(bp_alpha, H_BP_FINE)",
                "betap_fine = -_d2_5pt(bp_alpha, H_BP_FINE)",
            ),
            h_star,
        ),
        (
            "M03_polytrope_regression_corrupt",
            "Corrupt polytropic benchmark K (100.0 -> 105.0) in _solve_t07_for_star",
            lambda td: _patch_file(
                td / "compute_tal_t07_sensitivities.py",
                'eos = bvp.RelPolytrope(float(task["Gamma"]), float(task["K"]), str(task["eos_name"]))',
                'eos = bvp.RelPolytrope(float(task["Gamma"]), float(task["K"]) * 1.05, str(task["eos_name"]))',
            ),
            h_star,
        ),
        (
            "M04_t07_kppg_spa_sign_flip",
            "Flip sign of mixed 3rd-order sensitivity kppg_A (-kppg1, -kppg2) in EIH/SPA propagation",
            lambda td: _patch_file(
                td / "compute_tal_t07_sensitivities.py",
                "ka1, ka2, kppg1, kppg2, kpgg1, kpgg2,",
                "ka1, ka2, -kppg1, -kppg2, kpgg1, kpgg2,",
            ),
            h_spa_prop,
        ),
        (
            "M05_step_halving_gate_corrupt",
            "Inject +5% bias into fine-step kppg_fine to break step-halving convergence gate",
            lambda td: _patch_file(
                td / "compute_tal_t07_sensitivities.py",
                "kppg_fine = _d2_5pt(k_sig, H_K_FINE)",
                "kppg_fine = 1.05 * _d2_5pt(k_sig, H_K_FINE)",
            ),
            h_star,
        ),
        (
            "M06_mass_deriv_step_halving_corrupt",
            "Corrupt fine mass-step denominator (2.0 -> 1.9) in _mass_deriv to break mass step-halving gate",
            lambda td: _patch_file(
                td / "compute_tal_t07_sensitivities.py",
                "df = (m_nodes[H_MASS_FINE][idx] - m_nodes[-H_MASS_FINE][idx]) / (2.0 * H_MASS_FINE)",
                "df = (m_nodes[H_MASS_FINE][idx] - m_nodes[-H_MASS_FINE][idx]) / (1.9 * H_MASS_FINE)",
            ),
            h_star,
        ),
        (
            "M07_production_runtime_error_stale_json",
            "Pre-seed stale all_passed=True JSON, inject early RuntimeError in run_pipeline, invoke real CLI entry point",
            lambda td: _patch_file(
                td / "compute_tal_t07_sensitivities.py",
                "    t0 = time.perf_counter()",
                "    t0 = time.perf_counter()\n    raise RuntimeError('injected_production_failure_M07')",
            ),
            """
import json, subprocess, sys
from pathlib import Path
out_j = Path("tal_t07_sensitivities_results.json")
out_j.write_text(json.dumps({"all_passed": True, "stale_marker": True}), encoding="utf-8")
proc = subprocess.run([sys.executable, "compute_tal_t07_sensitivities.py"], capture_output=True, text=True, timeout=60)
d = json.loads(out_j.read_text(encoding="utf-8"))
assert proc.returncode != 0, f"Expected non-zero exit, got {proc.returncode}"
assert "stale_marker" not in d, "Stale JSON was NOT overwritten!"
assert d.get("all_passed") is False, f"Expected all_passed=False, got {d.get('all_passed')}"
assert "injected_production_failure_M07" in str(d.get("error", "")), f"Missing error detail: {d.get('error')}"
Path("mut_result.json").write_text(out_j.read_text(encoding="utf-8"), encoding="utf-8")
print("M07_PRODUCTION_STALE_JSON_OVERWRITTEN_OK")
sys.exit(1)
""",
        ),
    ]


def main() -> int:
    t0 = time.perf_counter()
    muts = build_mutations()
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(_run_one_mutation, mid, desc, fn, h) for (mid, desc, fn, h) in muts]
        results = [f.result() for f in futs]

    rejected_cnt = sum(1 for r in results if r["rejected"])
    total_cnt = len(results)
    elapsed = round(time.perf_counter() - t0, 2)

    lines = [
        "TAL T07 Third-Order Sensitivity Isolated Scratch-Mutation Audit Log",
        "License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        f"Summary: {rejected_cnt}/{total_cnt} mutations rejected cleanly in {elapsed:.2f} s",
        "-" * 88,
    ]
    for r in results:
        lines.append(
            f"[{r['id']}] rejected={r['rejected']} exit_code={r['exit_code']} "
            f"json_all_passed={r['json_all_passed']} elapsed={r['elapsed_s']:.2f}s"
        )
        lines.append(f"  desc:   {r['description']}")
        if r["stdout_tail"]:
            lines.append(f"  stdout: {r['stdout_tail']}")
        if r["stderr_tail"]:
            lines.append(f"  stderr: {r['stderr_tail']}")
    lines.append("-" * 88)
    OUT_LOG.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Mutations rejected: {rejected_cnt}/{total_cnt} ({elapsed:.2f}s)")
    return 0 if rejected_cnt == total_cnt else 1


if __name__ == "__main__":
    raise SystemExit(main())
