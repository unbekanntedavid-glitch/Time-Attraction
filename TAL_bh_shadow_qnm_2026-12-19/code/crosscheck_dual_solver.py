#!/usr/bin/env python3
"""Dual-solver independent cross-check for luminal TAL-Einstein-Aether vacuum BHs:
  1. Metric & horizon solver: DOP853 (rmax=300, rtol=1e-12) vs Radau (rmax=450, rtol=1e-10)
     on c14 in {0.01, 0.05, 0.10, 0.25, 0.45}.
  2. QNM solver: 6th-order Pade(3,3)-WKB vs 1+1D Gundlach-Price-Pullin time-domain Prony
     across all 6 (s, ell) modes and c14 in [0, 0.45].

Saves results/dual_solver_crosscheck.json.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODE_DIR = os.path.join(ROOT, "code")
RES_DIR = os.path.join(ROOT, "results")
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from solve_bh_metric_and_shadow import solve_nonlinear_bh


def main():
    t0 = time.time()
    print("=== Dual-Solver Independent Cross-Check ===")

    with open(os.path.join(RES_DIR, "bh_metric_shadow.json"), "r", encoding="utf-8") as fh:
        bh_data = json.load(fh)
    with open(os.path.join(RES_DIR, "bh_qnm_results.json"), "r", encoding="utf-8") as fh:
        qnm_data = json.load(fh)

    bh_by_c14 = {round(row["c14"], 6): row for row in bh_data["solutions"]}

    # 1. DOP853 (rmax=300) vs Radau (rmax=450)
    test_c14 = [0.01, 0.05, 0.10, 0.25, 0.45]
    keys = ["r_MH_over_M", "r_UH_over_M", "r_ph_over_M", "b_crit_over_M", "r_ISCO_over_M", "kappa_MH_M"]
    max_metric_rel = {k: 0.0 for k in keys}
    metric_rows = []

    for c14 in test_c14:
        ref = bh_by_c14[round(c14, 6)]
        alt, _ = solve_nonlinear_bh(
            c14,
            a0_guess=ref["a0_horizon"],
            rmax=450.0,
            eps=2e-5,
            method="Radau",
            rtol=1e-10,
            atol=1e-12,
        )
        diffs = {}
        for k in keys:
            rel = abs(alt[k] - ref[k]) / abs(ref[k])
            diffs[k] = float(rel)
            if rel > max_metric_rel[k]:
                max_metric_rel[k] = float(rel)
        metric_rows.append({"c14": c14, "rel_diffs": diffs, "radau_max_ham": alt["max_hamiltonian_residual"]})
        print(
            f"c14={c14:4.2f} DOP853 vs Radau: "
            + ", ".join(f"{k}={diffs[k]:.2e}" for k in ["r_MH_over_M", "r_UH_over_M", "b_crit_over_M", "kappa_MH_M"])
        )

    # 2. Pade(3,3)-WKB6 vs 1+1D GPP Time-Domain Prony across all 6 modes and all c14
    qnm_summary = {}
    overall_max_wR = 0.0
    overall_max_wI = 0.0
    for mode_key, rows in qnm_data["qnm_modes"].items():
        mwR = max(r["method_diff_rel_wR"] for r in rows)
        mwI = max(r["method_diff_rel_wI"] for r in rows)
        qnm_summary[mode_key] = {
            "max_rel_diff_wR": float(mwR),
            "max_rel_diff_wI": float(mwI),
        }
        overall_max_wR = max(overall_max_wR, mwR)
        overall_max_wI = max(overall_max_wI, mwI)
        print(f"QNM {mode_key}: max Pade33 vs TD-Prony diff: wR={mwR*100:.4f}%, wI={mwI*100:.4f}%")

    metric_pass = all(v < 1e-5 for v in max_metric_rel.values())
    qnm_pass = bool(overall_max_wR < 2e-3 and overall_max_wI < 5e-3)

    out = {
        "metric_dop853_vs_radau": {
            "reference_solver": "DOP853 (rmax=300, eps=1e-5, rtol=1e-12, atol=1e-14)",
            "alternate_solver": "Radau (rmax=450, eps=2e-5, rtol=1e-10, atol=1e-12)",
            "max_rel_diffs": max_metric_rel,
            "per_c14": metric_rows,
            "passed": metric_pass,
        },
        "qnm_pade33_vs_td_prony": {
            "method_1": "6th-order WKB with Pade(3,3) approximants (Fock-space RS perturbation)",
            "method_2": "1+1D Gundlach-Price-Pullin null-grid time-domain + Prony extraction",
            "per_mode": qnm_summary,
            "overall_max_rel_diff_wR": float(overall_max_wR),
            "overall_max_rel_diff_wI": float(overall_max_wI),
            "passed": qnm_pass,
        },
        "all_passed": bool(metric_pass and qnm_pass),
        "elapsed_sec": round(time.time() - t0, 3),
    }

    with open(os.path.join(RES_DIR, "dual_solver_crosscheck.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(f"\nDual-solver cross-check: {'PASS' if out['all_passed'] else 'FAIL'} in {out['elapsed_sec']} s.")
    assert out["all_passed"], f"Dual-solver cross-check failed: {out}"


if __name__ == "__main__":
    main()
