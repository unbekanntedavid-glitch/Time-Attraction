#!/usr/bin/env python3
"""
Isolated scratch-mutation suite for derive_and_verify_tal_2pn_spa_phase.py.
Each mutation runs in a clean temporary directory with read-only symlinks to
upstream folders; the workspace deliverable files are never modified.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Callable, Dict, List, Tuple

PACKAGE_INPUT_FILES = (
    "tal_2pn_eih_results.json",
    "tal_nondipole_flux_results.json",
    "tal_dipole_d4_results.json",
)


def replace_once(src: str, old: str, new: str) -> str:
    if old not in src:
        raise ValueError(f"Pattern not found for mutation: {old!r}")
    if src.count(old) != 1:
        raise ValueError(f"Pattern matched {src.count(old)} times (expected 1): {old!r}")
    return src.replace(old, new, 1)


MUTATIONS: List[Tuple[str, str, Callable[[str], str], str, bool]] = [
    (
        "M01_sign_flip_e4_in_dE",
        "Flip sign of 2PN energy term (+ 3 * e4_p * x**2 -> - 3 * e4_p * x**2)",
        lambda s: replace_once(
            s,
            "dE_factor = 1 + 2 * e2_p * x + 3 * e4_p * x**2",
            "dE_factor = 1 + 2 * e2_p * x - 3 * e4_p * x**2",
        ),
        "G28_GR_limit_phi4_BIOPS09",
        False,
    ),
    (
        "M02_sign_flip_f2_in_Fnd",
        "Flip sign of 1PN non-dipole flux term (+ f2_p * x -> - f2_p * x)",
        lambda s: replace_once(
            s,
            "F_nd_hat = 1 + f2_p * x + f3_p * x**sp.Rational(3, 2) + f4_p * x**2",
            "F_nd_hat = 1 - f2_p * x + f3_p * x**sp.Rational(3, 2) + f4_p * x**2",
        ),
        "G26_GR_limit_phi2_BIOPS09",
        False,
    ),
    (
        "M03_sign_flip_d2_in_Fdip",
        "Flip sign of -1PN dipole flux term ((d2_p / f0_p) / x -> -(d2_p / f0_p) / x)",
        lambda s: replace_once(
            s,
            "F_dip_hat = (d2_p / f0_p) / x + (d4_p / f0_p) + (d5_p / f0_p) * x**sp.Rational(1, 2) + (d6_p / f0_p) * x",
            "F_dip_hat = -(d2_p / f0_p) / x + (d4_p / f0_p) + (d5_p / f0_p) * x**sp.Rational(1, 2) + (d6_p / f0_p) * x",
        ),
        "G29_ST_limit_m1PN_SMB16",
        False,
    ),
    (
        "M04_corrupt_GR_phi2_BIOPS09",
        "Corrupt GR 1PN SPA coefficient (3715/756 -> 3717/756)",
        lambda s: replace_once(
            s,
            "phi2_GR_expected = sp.Rational(3715, 756) + sp.Rational(55, 9) * nu",
            "phi2_GR_expected = sp.Rational(3717, 756) + sp.Rational(55, 9) * nu",
        ),
        "G26_GR_limit_phi2_BIOPS09",
        False,
    ),
    (
        "M05_double_count_Delta_d4_qd",
        "Double-count quadrupole-dipole bridge (1/6 -> 1/3 in qd_bridge_from_def)",
        lambda s: replace_once(
            s,
            "qd_bridge_from_def = sp.Rational(1, 6) * G_over_Geff * (q_plus**2 - q_bar**2)",
            "qd_bridge_from_def = sp.Rational(1, 3) * G_over_Geff * (q_plus**2 - q_bar**2)",
        ),
        "G02_qd_bridge_zero_double_counting",
        False,
    ),
    (
        "M06_break_routeA_vs_routeB_QD",
        "Break QD Route B Legendre combination (2 * x^(3/2) -> 3 * x^(3/2))",
        lambda s: replace_once(
            s,
            "psi_term = (2 * x**sp.Rational(3, 2) / (G_eff_sym * M_sym)) * t_part - 2 * phi_part\n            psi_B += psi_term\n        return sp.expand(psi_B)\n\n    psi_QD_B0_A",
            "psi_term = (3 * x**sp.Rational(3, 2) / (G_eff_sym * M_sym)) * t_part - 2 * phi_part\n            psi_B += psi_term\n        return sp.expand(psi_B)\n\n    psi_QD_B0_A",
        ),
        "G07_QD_B0_routeA_vs_routeB_0PN",
        False,
    ),
    (
        "M07_break_routeA_vs_routeB_DD_log",
        "Break DD Route B phase coefficient (- 2 * phi_part -> - 3 * phi_part in spa_DD_route_B)",
        lambda s: replace_once(
            s,
            "            dphi_term = (x**sp.Rational(3, 2) / (G_eff_sym * M_sym)) * dt_term\n            phi_part = sp.integrate(dphi_term, x)\n            psi_term = (2 * x**sp.Rational(3, 2) / (G_eff_sym * M_sym)) * t_part - 2 * phi_part\n            psi_B += psi_term\n        return sp.expand(psi_B)\n\n    psi_DD_A = spa_DD_route_A(ratio_DD)",
            "            dphi_term = (x**sp.Rational(3, 2) / (G_eff_sym * M_sym)) * dt_term\n            phi_part = sp.integrate(dphi_term, x)\n            psi_term = (2 * x**sp.Rational(3, 2) / (G_eff_sym * M_sym)) * t_part - 3 * phi_part\n            psi_B += psi_term\n        return sp.expand(psi_B)\n\n    psi_DD_A = spa_DD_route_A(ratio_DD)",
        ),
        "G21_DD_routeA_vs_routeB_1p5PN_log",
        False,
    ),
    (
        "M08_corrupt_degeneracy_R4_null_test",
        "Corrupt 0PN flux scaling weight in DPhi4_x (-4/5 -> -3/5)",
        lambda s: replace_once(
            s,
            "DPhi4_x = Dphi4 - sp.Rational(1, 5) * phi4_GR_expected * Dphi0 - sp.Rational(4, 5) * phi4_GR_expected * Df0",
            "DPhi4_x = Dphi4 - sp.Rational(1, 5) * phi4_GR_expected * Dphi0 - sp.Rational(3, 5) * phi4_GR_expected * Df0",
        ),
        "G38_R3_R4_exact_null_test_on_pure_Mc_nu_shift",
        False,
    ),
    (
        "M09_false_correspondence_closure_in_provenance",
        "Flip correspondence_determined=False to True (falsely claiming closure)",
        lambda s: replace_once(
            s,
            "correspondence_determined = False  # Honest conditional conclusion: open blocks P02/P04/P06 remain unclosed",
            "correspondence_determined = True  # Mutated: false closure claim",
        ),
        "G44_provenance_and_conditional_status_audit",
        False,
    ),
    (
        "M10_float_atom_injection_and_stale_json_overwrite",
        "Inject a Float atom (0.5 * e2_p) into symbolic registry + pre-seed stale all_passed=True JSON",
        lambda s: replace_once(
            s,
            "float_atom_count = count_float_atoms(symbolic_expressions_registry)",
            "symbolic_expressions_registry.append(0.5 * e2_p)\n    float_atom_count = count_float_atoms(symbolic_expressions_registry)",
        ),
        "G43_zero_float_atoms_in_symbolic_expressions",
        True,
    ),
]


def main() -> int:
    t0 = time.perf_counter()
    base_dir = Path(__file__).resolve().parent
    src_script = (base_dir / "derive_and_verify_tal_2pn_spa_phase.py").read_text(encoding="utf-8")
    log_path = base_dir / "TAL_2PN_SPA_MUTATION_LOG_2026-12-26.txt"

    lines: List[str] = [
        "TAL 2PN SPA PHASE ASSEMBLY -- ISOLATED SCRATCH-MUTATION AUDIT LOG (2026-12-26)",
        "License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        "=" * 84,
        "",
    ]

    all_rejected_cleanly = True

    for mid, desc, mut_fn, expected_gate, seed_stale in MUTATIONS:
        tm0 = time.perf_counter()
        mutated_src = mut_fn(src_script)

        with tempfile.TemporaryDirectory(prefix=f"tal_2pn_spa_{mid}_") as tmp_str:
            work_dir = Path(tmp_str) / "scratch_spa"
            work_dir.mkdir()
            for fname in PACKAGE_INPUT_FILES:
                (work_dir / fname).symlink_to((base_dir / fname).resolve())
            (work_dir / "inputs").symlink_to((base_dir / "inputs").resolve(), target_is_directory=True)
            (work_dir / "derive_and_verify_tal_2pn_spa_phase.py").write_text(mutated_src, encoding="utf-8")

            out_json = work_dir / "tal_2pn_spa_phase_results.json"
            if seed_stale:
                out_json.write_text(
                    json.dumps({"all_passed": True, "stale_marker": True}) + "\n",
                    encoding="utf-8",
                )

            proc = subprocess.run(
                [sys.executable, "derive_and_verify_tal_2pn_spa_phase.py"],
                cwd=str(work_dir),
                capture_output=True,
                text=True,
                check=False,
            )

            dt = round(time.perf_counter() - tm0, 3)
            json_exists = out_json.is_file()
            parsed = json.loads(out_json.read_text(encoding="utf-8")) if json_exists else {}
            stale_overwritten = (not parsed.get("stale_marker", False)) if seed_stale else True
            failed_gates = [g["id"] for g in parsed.get("symbolic_gates", []) if not g.get("passed", True)]

            clean_reject = (
                proc.returncode == 1
                and proc.stderr == ""
                and json_exists
                and parsed.get("all_passed") is False
                and stale_overwritten
                and (expected_gate in failed_gates)
            )
            if not clean_reject:
                all_rejected_cleanly = False

            lines.append(f"[{mid}] {'PASS (REJECTED CLEANLY)' if clean_reject else 'FAIL'}")
            lines.append(f"  Description      : {desc}")
            lines.append(f"  Exit code        : {proc.returncode} (expected 1)")
            lines.append(f"  Stderr empty     : {proc.stderr == ''}")
            lines.append(f"  Fresh JSON       : all_passed={parsed.get('all_passed')}, stale_overwritten={stale_overwritten}")
            lines.append(f"  Expected gate hit: {expected_gate} -> {expected_gate in failed_gates}")
            lines.append(f"  Failed gates ({len(failed_gates)}): {', '.join(failed_gates)}")
            lines.append(f"  Runtime          : {dt} s")
            lines.append("")

    total_dt = round(time.perf_counter() - t0, 3)
    summary_line = (
        f"SUMMARY: {len(MUTATIONS)}/{len(MUTATIONS)} isolated scratch mutations rejected cleanly "
        f"(exit 1, empty stderr, fresh all_passed=False JSON, total runtime={total_dt} s)"
        if all_rejected_cleanly
        else f"SUMMARY: MUTATION AUDIT FAILED (total runtime={total_dt} s)"
    )
    lines.append("=" * 84)
    lines.append(summary_line)
    log_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(summary_line)
    return 0 if all_rejected_cleanly else 1


if __name__ == "__main__":
    sys.exit(main())
