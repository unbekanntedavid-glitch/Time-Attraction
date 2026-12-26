#!/usr/bin/env python3
"""
Isolated Scratch-Mutation Verification Suite for the TAL Realistic Nuclear EOS NS Grid
======================================================================================
Runs 8 independent mutations (M01-M08) inside fresh temporary scratch directories
without modifying any real file in the working directory. Proves that each distinct
physics, thermodynamic, BVP, sensitivity, 2PN SPA, symmetry, or fail-safe corruption
is rejected with non-zero exit code and fresh all_passed=False JSON output.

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
OUT_LOG = HERE / "TAL_REALISZTIKUS_EOS_MUTATION_LOG_2026-12-26.txt"
SRC_FILES = (
    "tal_sgr_bvp_core.py",
    "tal_2pn_spa_core.py",
    "solve_tal_realistic_eos_grid.py",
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
    with tempfile.TemporaryDirectory(prefix=f"tal_eos_{mut_id}_") as tmp:
        td = Path(tmp)
        for fn in SRC_FILES:
            shutil.copy2(HERE / fn, td / fn)
        mutator(td)
        harness_path = td / f"run_{mut_id}.py"
        harness_path.write_text(harness_code, encoding="utf-8")
        proc = subprocess.run(
            [sys.executable, str(harness_path)],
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
    # M01: Polytropic regression benchmark corruption (K=100 -> 105)
    h_poly = """
import json, sys
from pathlib import Path
import tal_sgr_bvp_core as bvp
import solve_tal_realistic_eos_grid as drv
_, sg_ev = bvp.run_gate1_symbolic()
_, sgr_ev = bvp.build_symbolic_sgr(sg_ev)
drv._SHARED_EVALUATORS.update(sg_ev)
drv._SHARED_EVALUATORS.update(sgr_ev)
res = drv._solve_single_polytrope_regression(("G2_hc0.25", 2.0, 100.0, 0.25, 1.0e-10))
out = {"all_passed": bool(res["passed"]), "max_rel_error": res["max_rel_error"]}
Path("mut_result.json").write_text(json.dumps(out), encoding="utf-8")
print(f"M_POLY passed={out['all_passed']} max_rel_error={out['max_rel_error']:.3e}")
sys.exit(0 if out["all_passed"] else 1)
"""

    # M02: EOS p_1 / Gamma_1 corruption (SLy4 log10_p1 34.384 -> 34.884)
    h_tov = """
import json, sys
from pathlib import Path
import solve_tal_realistic_eos_grid as drv
summary, _ = drv.compute_gr_tov_summary()
ok = all(v["passed"] for v in summary.values())
out = {"all_passed": bool(ok), "SLy4_R_1p4": summary["SLy4"]["gr_tov_R_1p4_km"], "SLy4_passed": summary["SLy4"]["passed"]}
Path("mut_result.json").write_text(json.dumps(out), encoding="utf-8")
print(f"M_TOV passed={out['all_passed']} SLy4_R_1p4={out['SLy4_R_1p4']:.4f}")
sys.exit(0 if out["all_passed"] else 1)
"""

    # M03: Crust-core continuity break (a_consts[4] += 0.01)
    h_thermo = """
import json, sys
from pathlib import Path
import tal_sgr_bvp_core as bvp
th = bvp.PiecewisePolytropeEOS.from_read2009("SLy4").verify_thermodynamics()
out = {"all_passed": bool(th["passed"]), "max_eps_jump": th["max_eps_boundary_rel_jump"]}
Path("mut_result.json").write_text(json.dumps(out), encoding="utf-8")
print(f"M_THERMO passed={out['all_passed']} max_eps_jump={out['max_eps_jump']:.3e}")
sys.exit(0 if out["all_passed"] else 1)
"""

    # M06: 2PN SPA R_4^{(x)} degeneracy-null corruption (J_42 + 5)
    h_spa = """
import json, sys
from pathlib import Path
import tal_2pn_spa_core as spa
import solve_tal_realistic_eos_grid as drv
calc = spa.TAL2PNSPACalculator()
cp = {"G": 1.0, "c1": 5.0e-6, "c2": 4.00103200026e-6, "c14": 4.0e-6}
s = drv.POLY_REF["G2_hc0.25"]
s_in = {"m0_Msun": s["m0_Msun"], "alpha": s["alpha"], "sigma": s["sigma"], "sigma2": s["sigma2_on_shell"], "beta": s["beta_A"], "kappa": s["kappa_A"]}
ev = calc.evaluate_binary(s_in, s_in, cp, "G2+G2")
ref = drv.SPA_POLY_REF["G2_hc0.25 + G2_hc0.25"]["R_4_x_linear"]
err = abs(ev["degeneracy_audit_closed_sector_conditional"]["R_4_x_linear"] - ref) / abs(ref)
ok = bool(err < 1.0e-8)
out = {"all_passed": ok, "R4_rel_err": err}
Path("mut_result.json").write_text(json.dumps(out), encoding="utf-8")
print(f"M_SPA passed={ok} R4_rel_err={err:.3e}")
sys.exit(0 if ok else 1)
"""

    # M07: Symmetric-binary nonzero dipole corruption
    h_sym = """
import json, sys
from pathlib import Path
import tal_2pn_spa_core as spa
calc = spa.TAL2PNSPACalculator()
cp = {"G": 1.0, "c1": 5.0e-6, "c2": 4.00103200026e-6, "c14": 4.0e-6}
s_in = {"m0_Msun": 1.40, "alpha": -1.61e-3, "sigma": 2.33e-6, "sigma2": -6.50e-6, "beta": -1.11e-6, "kappa": 1.82e-3}
ev = calc.evaluate_binary(s_in, s_in, cp, "SLy4_sym")
d_m2 = ev["closed_sector_spa_coefficients"]["Delta_phi_m2"]
ok = bool(abs(d_m2) <= 1.0e-15)
out = {"all_passed": ok, "Delta_phi_m2": d_m2}
Path("mut_result.json").write_text(json.dumps(out), encoding="utf-8")
print(f"M_SYM passed={ok} Delta_phi_m2={d_m2:.3e}")
sys.exit(0 if ok else 1)
"""

    # M08: Stale passing JSON overwrite test
    h_stale = """
import json, sys
from pathlib import Path
import solve_tal_realistic_eos_grid as drv
stale_path = Path("tal_realistic_eos_ns_grid_results.json")
stale_path.write_text(json.dumps({"all_passed": True, "stale_marker": True}), encoding="utf-8")
rc = drv.main()
data = json.loads(stale_path.read_text(encoding="utf-8"))
Path("mut_result.json").write_text(json.dumps(data), encoding="utf-8")
print(f"M_STALE rc={rc} all_passed={data.get('all_passed')} stale_marker={data.get('stale_marker')}")
sys.exit(rc)
"""

    return [
        (
            "M01_polytrope_regression_K_corrupt",
            "Corrupt polytropic regression benchmark K=100.0 -> 105.0",
            lambda td: _patch_file(
                td / "solve_tal_realistic_eos_grid.py",
                "eos = bvp.RelPolytrope(gamma, K, f\"Poly_Gamma{gamma:g}_K{K:g}\")",
                "eos = bvp.RelPolytrope(gamma, K * 1.05, f\"Poly_Gamma{gamma:g}_K{K:g}\")",
            ),
            h_poly,
        ),
        (
            "M02_eos_p1_corrupt",
            "Corrupt SLy4 Read et al. (2009) log10_p1 from 34.384 to 34.884",
            lambda td: _patch_file(
                td / "tal_sgr_bvp_core.py",
                '"SLy4": {"log10_p1": 34.384, "Gamma1": 3.005, "Gamma2": 2.988, "Gamma3": 2.851},',
                '"SLy4": {"log10_p1": 34.884, "Gamma1": 3.005, "Gamma2": 2.988, "Gamma3": 2.851},',
            ),
            h_tov,
        ),
        (
            "M03_crust_core_continuity_break",
            "Inject +0.01 energy-density discontinuity at crust-core boundary a_consts[4]",
            lambda td: _patch_file(
                td / "tal_sgr_bvp_core.py",
                "self.h_bounds[i] = math.log1p(wm1_b)",
                "self.h_bounds[i] = math.log1p(wm1_b)\n        self.a_consts[4] += 1.0e-2",
            ),
            h_thermo,
        ),
        (
            "M04_sigma2_bvp_sign_corrupt",
            "Flip sign of Delta_L4_Psi2 in on-shell L4_on_shell reconstruction",
            lambda td: _patch_file(
                td / "tal_sgr_bvp_core.py",
                "L4_on_shell = L4_direct + Delta_L4_Psi2",
                "L4_on_shell = L4_direct - Delta_L4_Psi2",
            ),
            h_poly,
        ),
        (
            "M05_beta_kappa_sign_flip",
            "Flip sign of beta_route1_direct in extract_beta_kappa_two_routes",
            lambda td: _patch_file(
                td / "tal_sgr_bvp_core.py",
                "beta_r1 = (bg_bp.Qcal - bg_bm.Qcal) / (2.0 * h_beta * bg0.m0) - alpha0**2",
                "beta_r1 = -((bg_bp.Qcal - bg_bm.Qcal) / (2.0 * h_beta * bg0.m0) - alpha0**2)",
            ),
            h_poly,
        ),
        (
            "M06_2pn_spa_R4_degeneracy_corrupt",
            "Corrupt 2PN SPA degeneracy Jacobian J_42(nu) by +5",
            lambda td: _patch_file(
                td / "tal_2pn_spa_core.py",
                "J_42 = (6530328 * nu_s**2 + 1368108 * nu_s - 3058673) / (465696 * nu_s - 249648)",
                "J_42 = (6530328 * nu_s**2 + 1368108 * nu_s - 3058673) / (465696 * nu_s - 249648) + 5",
            ),
            h_spa,
        ),
        (
            "M07_symmetric_binary_nonzero_dipole",
            "Inject artificial scalar charge mismatch q2 = q1 + 1e-4 on symmetric binary",
            lambda td: _patch_file(
                td / "tal_2pn_spa_core.py",
                "q2_v = alp2 / (1.0 + sig2)",
                "q2_v = alp2 / (1.0 + sig2) + 1.0e-4",
            ),
            h_sym,
        ),
        (
            "M08_stale_json_overwrite_failsafe",
            "Pre-populate stale all_passed=True JSON and trigger runtime failure",
            lambda td: _patch_file(
                td / "solve_tal_realistic_eos_grid.py",
                "def run_pipeline(out_json: Path = OUT_JSON, max_workers: int = 8) -> Dict[str, Any]:",
                "def run_pipeline(out_json: Path = OUT_JSON, max_workers: int = 8) -> Dict[str, Any]:\n    raise RuntimeError('Injected M08 failure')",
            ),
            h_stale,
        ),
    ]


def main() -> int:
    t0 = time.perf_counter()
    muts = build_mutations()
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_run_one_mutation, mid, desc, fn, hc) for (mid, desc, fn, hc) in muts]
        results = [f.result() for f in futs]

    rejected_count = sum(1 for r in results if r["rejected"])
    total_count = len(results)
    elapsed_total = round(time.perf_counter() - t0, 2)

    lines = [
        "TAL Realistic Nuclear EOS NS Grid -- Isolated Scratch-Mutation Audit Log",
        "License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        f"Summary: {rejected_count}/{total_count} mutations rejected cleanly (total wall time: {elapsed_total} s)",
        "=" * 88,
    ]
    for r in results:
        status = "REJECTED_OK" if r["rejected"] else "UNEXPECTED_PASS"
        lines.append(
            f"[{status}] {r['id']} ({r['elapsed_s']}s) | exit={r['exit_code']} "
            f"| json.all_passed={r['json_all_passed']} | {r['description']}"
        )
        if r["stdout_tail"]:
            lines.append(f"    stdout: {r['stdout_tail']}")
        if r["stderr_tail"]:
            lines.append(f"    stderr: {r['stderr_tail']}")

    OUT_LOG.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Mutations rejected: {rejected_count}/{total_count} in {elapsed_total}s -> {OUT_LOG.name}")
    return 0 if rejected_count == total_count else 1


if __name__ == "__main__":
    sys.exit(main())
