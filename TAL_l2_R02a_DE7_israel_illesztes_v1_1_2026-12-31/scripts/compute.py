#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Main driver: compute perturbed Israel and Einstein-aether junction conditions and write results/de7_israel_illesztes.json."""
from __future__ import annotations
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import symbolic_israel
import israel_level1
import israel_level2
import numeric_crosscheck

def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()

def _check_prefix_log(crit_path: Path, log_path: Path):
    h = _sha256(crit_path)
    txt = log_path.read_text(encoding="utf-8")
    return (h in txt), h

def _inherited_g03(star_data: dict, crit: dict):
    ref = star_data["reference_calibrated"]
    thr = float(crit["inherited_gate"]["G03_shooting_ode_defect_threshold"])
    defect = float(ref["shooting_pointwise_ode_defect"])
    if not math.isfinite(defect):
        raise ValueError("non-finite inherited G03 defect")
    passed = defect <= thr
    return dict(
        id="G03",
        source="inputs/m5d_reference_star_v1_1.json",
        shooting_pointwise_ode_defect=defect,
        threshold=thr,
        eos=star_data["benchmark"]["eos"],
        passed=passed,
        status="PASS" if passed else "FAIL",
        note="Inherited G03 is a numerical/mathematical gate, not a free convention choice; tracked separately from the perturbed Israel subtask checks and kept FAIL until adequate new evidence satisfies it.",
    )

def main():
    crit_path = ROOT / "inputs" / "acceptance_criteria_v1_0.json"
    log_path = ROOT / "inputs" / "acceptance_criteria_prefix_log.txt"
    star_path = ROOT / "inputs" / "m5d_reference_star_v1_1.json"

    crit = json.loads(crit_path.read_text(encoding="utf-8"))
    star = json.loads(star_path.read_text(encoding="utf-8"))
    prefix_ok, crit_sha = _check_prefix_log(crit_path, log_path)

    sym = symbolic_israel.run()
    l1 = israel_level1.run()
    l2 = israel_level2.run(l1)
    num = numeric_crosscheck.run(l1, l2, crit)
    print("[numeric] level-1 2D FFT and level-2 3D FFT/mpmath isolated sweeps done")

    all_checks = {"criteria_prefix_log_sha256_matches": prefix_ok}
    for block in (sym, l1, l2, num):
        all_checks.update(block["checks"])
    failed = [k for k, v in all_checks.items() if v is not True]
    n_pass = len(all_checks) - len(failed)
    print(f"[compute] checks: {n_pass}/{len(all_checks)}; failed: {failed}")

    g03 = _inherited_g03(star, crit)

    payload = dict(
        package="TAL_l2_R02a_DE7_israel_illesztes_v1_1_2026-12-31",
        version="1.1",
        date="2026-12-31",
        author="David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        license="CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        role="internal_technical_control_not_external_independent_validation",
        assumptions_and_scope=dict(
            geometric_jumps_vs_stellar_solution="Computed geometric jumps on the prescribed surface Sigma for prescribed off-shell interior/exterior test profiles are strictly separate from whether actual interior/exterior stellar BVP solutions satisfy matching (no stellar BVP is solved here).",
            action_terms="Bare Einstein-Hilbert + GHY boundary action (without factor 2 in half-density K*sqrt(|gamma|)) plus the four canonical bulk Einstein-aether flux basis tensors J^{(1..4)}_{n,mu} with c1..c4 kept symbolic; no aether boundary counterterm or canonical K0 convention is selected.",
            surface_source_assumptions="Implied GR surface stress-energy 8*pi*S_ab = -([K_ab] - bar_gamma_ab*[K]) and aether flux jumps [J^{(k)}_{n,mu}] are reported as conditional diagnostics of the prescribed profiles; GR shell-free Israel conditions ([K_ab]=0) do NOT automatically replace full Einstein-aether junction conditions, which depend on the fixed action and whether a surface stress S_ab and surface aether source are allowed or set to zero.",
            gauss_and_g03_note="Gauss compatibility and inherited G03 are mathematical/numerical questions, not free convention choices. No branch selection, ranking, or new D-number is made; DE6/DE7 remain partially carried out and not closed; sigma_A^(3) remains open.",
            audit_reading_limits_respected=[
                "The SHA-256 of inputs/acceptance_criteria_v1_0.json is recorded in inputs/acceptance_criteria_prefix_log.txt and is checked on every run. The log timestamp 2026-12-31T19:23:19+01:00 is 101 s earlier than the criteria fixed_at 2026-12-31T19:25:00+01:00; this metadata discrepancy is unexplained. Temporal pre-registration is an author statement, not an independently verified historical fact.",
                "mpmath precision (30/40/60 digits) is working precision, not claimed correct output digits, and is varied in isolation at fixed grid and radii.",
                "Ref-Mink Gauss obstruction is a local necessary diagnostic, not an embedding theorem.",
                "K_RW cancellation to all orders in eps2 in L_EH_shift holds only for the used linear-in-eps2 multiplicative parametrization.",
            ],
        ),
        inputs=dict(
            acceptance_criteria_sha256=crit_sha,
            acceptance_criteria_fixed_at=crit["fixed_at_utc_plus_1"],
            m5d_reference_star_sha256=_sha256(star_path),
        ),
        v1_1_corrections=dict(
            audit="Author's targeted read-only audit of DE7 Israel junction v1.0 (Academia Co-scientist, 2026-12-31); report TAL_R02a_DE7_Israel_v1_0_celzott_audit_HU.md, SHA-256 31fb346413671080f4b459b05beea6464abeb85d545f2fa55eb92c8cebb142e6; audit JSON received as e9d2722b297909b7cbfeea1029acb53c66c4a149fc9577cbfbb2f7a6f7d8af77.json, SHA-256 006c71b1a2c26ab2b389529267ec24cb0067986f27acffc9db415eab4f75de75.",
            IJ_01="general_jump ([gamma_ab] != 0) S-labelled quantities are stored as Q-type formal diagnostics (Q_ab_pb_formal_diagnostic, Q_trace_formal_diagnostic, Q_sq_formal_diagnostic); trace uses bar_gi3 = average of inverse induced metrics. 8*pi*S names kept only for continuous-induced-metric configurations in bare EH+GHY scope. Numeric values unchanged.",
            IJ_02="D30/E40/F60 inter-precision comparison uses retained high-precision mpmath coefficients; only the summary difference is converted to binary64. Post-restoration negative-control guard checks finiteness and both abs and scaled tolerances.",
            IJ_03="Rational multivariate data are local jets at fixed cos(theta0)=3/5, sin(theta0)=4/5; the numeric route uses the same angle. Level-1: five configurations. Level-2: two configurations x five variations. Level-2 wired orig-tilde covariance gates: jump_gamma_pb, jump_K_ab_pb, jump_K_trace, S_ab_pb (Q_ab for general_jump), S_trace (Q_trace for general_jump), GHY_jump_density, J1..J4 tan_pb, J1..J4 norm. Not separate level-2 gates: S_sq (Q_sq), jump_n_dot_u, jump_Jn_u orig-tilde, and level-2 normal-tangent orthogonality.",
            acceptance_criteria="inputs/acceptance_criteria_v1_0.json unchanged (SHA-256 152831944b8e977ca9980ef16ef13be0949d52d3dd3738a63fb6634842b1e7df); no criterion or tolerance changed.",
        ),
        symbolic_israel=sym,
        level1_israel=l1,
        level2_combined_israel=l2,
        numeric_crosscheck=num,
        checks=all_checks,
        summary=dict(
            subtask_checks_passed=n_pass,
            subtask_checks_total=len(all_checks),
            subtask_checks_all_passed=(len(failed) == 0),
            failed_checks=failed,
        ),
        gate=dict(
            inherited_G03=g03,
            overall_exit_code=0 if (len(failed) == 0 and g03["passed"]) else (2 if len(failed) == 0 else 1),
        ),
    )

    out_path = ROOT / "results" / "de7_israel_illesztes.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    if failed:
        sys.exit(1)

if __name__ == "__main__":
    main()
