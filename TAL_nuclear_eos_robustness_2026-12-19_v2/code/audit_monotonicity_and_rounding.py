#!/usr/bin/env python3
"""audit_monotonicity_and_rounding.py — Programmatic monotonicity audit (Spearman rho_s,
Kendall tau, exact unrounded adjacent-pair reversals) across all 9 smooth nuclear EOSs
(and the 8 B4-converged smooth nuclear EOSs excluding tabulated APR).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import json
import numpy as np
from scipy.stats import spearmanr, kendalltau

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")


def check_series(label, rows, x_key, y_key, eos_key="eos", expected_sign=+1):
    ordered = sorted(rows, key=lambda r: float(r[x_key]))
    xs = np.array([float(r[x_key]) for r in ordered])
    ys = np.array([float(r[y_key]) for r in ordered])
    rho_s, p_s = spearmanr(xs, ys)
    tau, p_t = kendalltau(xs, ys)
    reversals = []
    for i in range(len(ordered) - 1):
        dy = ys[i + 1] - ys[i]
        if expected_sign > 0 and dy <= 0:
            reversals.append({
                "eos_a": ordered[i][eos_key], "x_a": float(xs[i]), "y_a": float(ys[i]),
                "eos_b": ordered[i + 1][eos_key], "x_b": float(xs[i + 1]), "y_b": float(ys[i + 1]),
                "dy": float(dy),
            })
        elif expected_sign < 0 and dy >= 0:
            reversals.append({
                "eos_a": ordered[i][eos_key], "x_a": float(xs[i]), "y_a": float(ys[i]),
                "eos_b": ordered[i + 1][eos_key], "x_b": float(xs[i + 1]), "y_b": float(ys[i + 1]),
                "dy": float(dy),
            })
    return {
        "series": label,
        "n": len(ordered),
        "x_key": x_key,
        "y_key": y_key,
        "expected_sign": expected_sign,
        "strictly_monotonic": (len(reversals) == 0),
        "spearman_rho": float(rho_s),
        "spearman_p": float(p_s),
        "kendall_tau": float(tau),
        "kendall_p": float(p_t),
        "n_reversals": len(reversals),
        "reversals": reversals,
        "ordered_eos": [r[eos_key] for r in ordered],
    }


def main():
    o4 = json.load(open(os.path.join(RES, "branch_a_o4_nuclear.json")))
    l1 = json.load(open(os.path.join(RES, "branch_b_l1_nuclear.json")))
    mm = json.load(open(os.path.join(RES, "branch_b_minimax_nuclear.json")))

    o4_9 = [r for r in o4 if r["group"] == "core_14"]
    o4_8 = [r for r in o4_9 if r["b4_converged"]]
    l1_9 = [r for r in l1 if r["M_msun"] == 1.4 and not r["eos"].endswith("_PP")]

    # Single-EOS minimax rows aligned with R_1.4
    r14_map = {r["eos"]: r["R_km"] for r in l1_9}
    mm_single = []
    for m in mm:
        if m["subset"].startswith("Single-EOS mass spread: "):
            eos = m["subset"].split(":")[1].strip().split()[0]
            mm_single.append({
                "eos": eos,
                "R_14": r14_map[eos],
                "nl1d_minimax": m["nonlinear_1d_abs_alpha2"],
            })

    checks = [
        check_series("All 9 nuclear EOSs: B4 vs R_1.4", o4_9, "R", "B4", expected_sign=+1),
        check_series("8 B4-converged nuclear EOSs (excl. APR): B4 vs R_1.4", o4_8, "R", "B4", expected_sign=+1),
        check_series("All 9 nuclear EOSs: k4 [km^2] vs R_1.4", o4_9, "R", "k4_km2", expected_sign=+1),
        check_series("8 B4-converged nuclear EOSs (excl. APR): k4 [km^2] vs R_1.4", o4_8, "R", "k4_km2", expected_sign=+1),
        check_series("All 9 nuclear EOSs: k4_K (dimensionless) vs R_1.4", o4_9, "R", "k4_K", expected_sign=+1),
        check_series("8 B4-converged nuclear EOSs (excl. APR): k4_K vs R_1.4", o4_8, "R", "k4_K", expected_sign=+1),
        check_series("All 9 nuclear EOSs: f_break_B [Hz] vs R_1.4", o4_9, "R", "f_break_B_Hz", expected_sign=-1),
        check_series("8 B4-converged nuclear EOSs (excl. APR): f_break_B [Hz] vs R_1.4", o4_8, "R", "f_break_B_Hz", expected_sign=-1),
        check_series("All 9 nuclear EOSs: c2_crit(1.4 Msun) vs R_1.4", l1_9, "R_km", "c2_crit", expected_sign=-1),
        check_series("All 9 nuclear EOSs: Single-EOS Route 2 minimax vs R_1.4", mm_single, "R_14", "nl1d_minimax", expected_sign=-1),
    ]

    out = {"checks": checks}
    with open(os.path.join(RES, "monotonicity_and_rounding_audit.json"), "w") as f:
        json.dump(out, f, indent=2)

    print("=== MONOTONICITY AUDIT (EXACT UNROUNDED FLOATS) ===")
    for c in checks:
        flag = "STRICT" if c["strictly_monotonic"] else f"NON-MONOTONIC ({c['n_reversals']} rev)"
        print(f"  {c['series']:62s} | rho_s={c['spearman_rho']:+.4f} tau={c['kendall_tau']:+.4f} | {flag}")
        for rv in c["reversals"]:
            print(f"      REV: {rv['eos_a']}({rv['x_a']:.4f}) -> {rv['eos_b']}({rv['x_b']:.4f}): {rv['y_a']:.6e} -> {rv['y_b']:.6e}")


if __name__ == "__main__":
    main()
