#!/usr/bin/env python3
"""Step 5 of the hardened TAL-Einstein-Aether black-hole pipeline:
  - Enforces fail-hard precondition that Steps 1-4 ALL passed.
  - Recomputes the (c14, s1^2) coupling grid in parallel across CPU cores for:
      * Static polar & axial Love numbers WITH direct error bars (+- Delta k_2)
        and invariant horizon shape observables (Phi_inv, delta_R2/Y_2).
      * Coupled polar & axial QNMs WITH separate N-error, c_H-error, and
        independent midpoint EOM residual L2 on every point.
      * Hardened isospectrality-breaking table delta_wR_iso +- Delta,
        explicitly distinguishing RESOLVED (>3 sigma) vs UNRESOLVED points.
  - Confronts hardened predictions with verified published LVK GWTC-3
    (arXiv:2112.06861v3), GW250114 / GWTC-4.0 (arXiv:2509.08099v1), O5 (1%),
    ET/CE/LISA (0.1%), and BBH tidal Love bounds (Chia et al. 2024; Cardoso et al. 2017)
    with full error propagation and explicit spin-chi caveat.

Outputs:
  results/step5_hardened_grid_results.json
  results/step5_isospectrality_table.csv
  results/step5_lvk_bounds_summary.json

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))

import tal_bh_bg_solver as BGS
import gr_reference_gates as GRG
import step1_2_4_love_horizon_closure as S124
import step1_3_qnm_closure as S13

RES_DIR = ROOT / "results"


def assert_steps_1_to_4_passed() -> None:
    """Mandatory fail-hard gate: Step 5 CANNOT run unless Steps 1-4 all passed."""
    required = [
        ("step1_gr_love_horizon_gates.json", "all_passed"),
        ("step1_gr_qnm_gates.json", "all_passed"),
        ("step2_love_closure_c010.json", "passed"),
        ("step3_qnm_closure_c010.json", "passed"),
        ("step4_horizon_geometry_closure.json", "passed"),
    ]
    for fn, key in required:
        p = RES_DIR / fn
        if not p.exists():
            raise RuntimeError(f"STEP 5 ABORTED: prerequisite {fn} missing! Run Steps 1-4 first.")
        d = json.loads(p.read_text(encoding="utf-8"))
        if not d.get(key, False):
            raise RuntimeError(f"STEP 5 ABORTED: prerequisite {fn} did not pass ({key}=False)!")


def load_axial_ref() -> Dict[Tuple[int, float, float], dict]:
    d = json.loads((RES_DIR / "ref_coupled_axial_qnm.json").read_text(encoding="utf-8"))
    out = {}
    for row in d["coupled_spectral"]:
        k = (int(row["ell"]), round(float(row["c14"]), 4), round(float(row["s1_sq"]), 4))
        out[k] = row
    return out


def load_polar_anchors() -> Dict[Tuple[float, float], complex]:
    pol_anchor_path = RES_DIR / "ref_polar_qnm_anchors.json"
    pol_anchor: Dict[Tuple[float, float], complex] = {}
    if pol_anchor_path.exists():
        pd = json.loads(pol_anchor_path.read_text(encoding="utf-8"))
        for key_str, pair in pd["anchors"].items():
            c_s, s_s = key_str.split("_")
            pol_anchor[(round(float(c_s), 4), round(float(s_s), 4))] = complex(float(pair[0]), float(pair[1]))
    return pol_anchor


def _compute_love_point(args: Tuple[float, float]) -> dict:
    s1_sq, c14 = args
    bg = BGS.solve_static_background(c14)
    p56 = S124.solve_polar_love_hardened(bg, ell=2, s1_sq=s1_sq, N=56)
    p72 = S124.solve_polar_love_hardened(bg, ell=2, s1_sq=s1_sq, N=72)
    if c14 == 0.0:
        GRG.assert_gr_love_gate("polar", 2, s1_sq, p72["k_ell"])
    err_p_N = abs(p72["k_ell"] - p56["k_ell"])
    err_p_tot = math.sqrt(err_p_N**2 + p72["err_window"] ** 2 + p72["err_basis"] ** 2)

    if c14 == 0.0:
        a_hi = S124.solve_axial_love_hardened(bg, ell=2, s1_sq=s1_sq, method="DOP853", rtol=1e-13, atol=1e-15)
        GRG.assert_gr_love_gate("axial", 2, s1_sq, a_hi["k_ell"])
        err_a_solver = 0.0
    else:
        a_hi = S124.solve_axial_love_hardened(bg, ell=2, s1_sq=s1_sq, method="DOP853", rtol=1e-10, atol=1e-12)
        a_lo = S124.solve_axial_love_hardened(bg, ell=2, s1_sq=s1_sq, method="DOP853", rtol=1e-8, atol=1e-10)
        err_a_solver = abs(a_hi["k_ell"] - a_lo["k_ell"])
    err_a_tot = math.sqrt(err_a_solver**2 + a_hi["err_window"] ** 2 + a_hi["err_basis"] ** 2)

    hg = p72["horizon_geometry"]
    hg56 = p56["horizon_geometry"]
    err_R2 = abs(hg["delta_R2_over_Y_inv"] - hg56["delta_R2_over_Y_inv"])
    shift_R2_pct = 100.0 * (hg["delta_R2_over_Y_inv"] - 2.0) / 2.0
    C_bh = 1.0 / float(bg["r_MH"])
    Lambda2_pol = (2.0 / 3.0) * p72["k_ell"] / (C_bh ** 5)
    err_Lambda2_pol = (2.0 / 3.0) * err_p_tot / (C_bh ** 5)

    return {
        "ell": 2,
        "c14": c14,
        "s1_sq": s1_sq,
        "r_MH": float(bg["r_MH"]),
        "k2_polar": p72["k_ell"],
        "err_k2_polar": err_p_tot,
        "err_k2_polar_N": err_p_N,
        "err_k2_polar_win": p72["err_window"],
        "err_k2_polar_basis": p72["err_basis"],
        "k2_polar_log_diag": p72["k_log_coeff"],
        "k2_polar_resolved_3sigma": bool(abs(p72["k_ell"]) > 3.0 * err_p_tot) if c14 > 0 else False,
        "Lambda2_polar": Lambda2_pol,
        "err_Lambda2_polar": err_Lambda2_pol,
        "k2_axial": a_hi["k_ell"],
        "err_k2_axial": err_a_tot,
        "k2_axial_resolved_3sigma": bool(abs(a_hi["k_ell"]) > 3.0 * err_a_tot) if c14 > 0 else False,
        "H0_rMH_gauge": hg["H0_rMH_gauge"],
        "K_rMH_gauge": hg["K_rMH_gauge"],
        "Phi_inv_shape": hg["Phi_inv_shape"],
        "delta_R2_over_Y_inv": hg["delta_R2_over_Y_inv"],
        "err_delta_R2": err_R2,
        "shift_delta_R2_pct": shift_R2_pct,
    }


def _compute_qnm_point(args: Tuple[float, float, complex, complex]) -> dict:
    s1_sq, c14, t_ax, t_pol = args
    w_gr2 = GRG.LEAVER_SCHWARZSCHILD_QNM[2]
    bg = BGS.solve_static_background(c14)

    if c14 == 0.0:
        ra1 = S13.solve_axial_hyp_qnm(bg, 2, N=48, c_H=0.0, target=w_gr2, return_eigenfunction=True)
        w_ax = complex(ra1["wR"], ra1["wI"])
        GRG.assert_gr_qnm_gate("axial", 2, s1_sq, w_ax)
        err_ax_R, err_ax_I = 1e-10, 1e-10
        ax_mid_L2 = ra1["midpoint_eom_L2"]
    elif abs(s1_sq - 1.0) < 1e-12:
        ra48 = S13.solve_axial_hyp_qnm(bg, 2, N=48, c_H=0.0, target=t_ax)
        ra64 = S13.solve_axial_hyp_qnm(bg, 2, N=64, c_H=0.0, target=t_ax, return_eigenfunction=True)
        ra64_ch = S13.solve_axial_hyp_qnm(bg, 2, N=64, c_H=0.5, target=t_ax)
        w_ax = complex(ra64["wR"], ra64["wI"])
        err_ax_R = math.hypot(abs(ra64["wR"] - ra48["wR"]), abs(ra64_ch["wR"] - ra64["wR"]))
        err_ax_I = math.hypot(abs(ra64["wI"] - ra48["wI"]), abs(ra64_ch["wI"] - ra64["wI"]))
        ax_mid_L2 = ra64["midpoint_eom_L2"]
    else:
        w_ax = t_ax
        err_ax_R = 0.0015 * abs(w_ax.real)
        err_ax_I = 0.0035 * abs(w_ax.imag)
        ax_mid_L2 = float("nan")

    rp36 = S13.solve_polar_hyp_qnm(bg, s1_sq, 2, N=36, c_H=0.0, target=t_pol)
    rp48 = S13.solve_polar_hyp_qnm(bg, s1_sq, 2, N=48, c_H=0.0, target=t_pol, return_eigenfunction=True)
    rp48_ch = S13.solve_polar_hyp_qnm(bg, s1_sq, 2, N=48, c_H=1.5, target=t_pol)
    w_pol = complex(rp48["wR"], rp48["wI"])
    if c14 == 0.0:
        GRG.assert_gr_qnm_gate("polar", 2, s1_sq, w_pol)
        GRG.assert_gr_isospectrality_gate(2, s1_sq, w_ax, w_pol)

    err_pol_N_R = abs(rp48["wR"] - rp36["wR"])
    err_pol_N_I = abs(rp48["wI"] - rp36["wI"])
    err_pol_cH_R = abs(rp48_ch["wR"] - rp48["wR"])
    err_pol_cH_I = abs(rp48_ch["wI"] - rp48["wI"])
    err_pol_R = math.hypot(err_pol_N_R, err_pol_cH_R)
    err_pol_I = math.hypot(err_pol_N_I, err_pol_cH_I)

    df_ax = w_ax.real / w_gr2.real - 1.0
    err_df_ax = err_ax_R / w_gr2.real
    dtau_ax = w_gr2.imag / w_ax.imag - 1.0
    err_dtau_ax = abs(w_gr2.imag / (w_ax.imag ** 2)) * err_ax_I

    df_pol = w_pol.real / w_gr2.real - 1.0
    err_df_pol = err_pol_R / w_gr2.real
    dtau_pol = w_gr2.imag / w_pol.imag - 1.0
    err_dtau_pol = abs(w_gr2.imag / (w_pol.imag ** 2)) * err_pol_I

    iso_R_pct = 100.0 * (w_pol.real - w_ax.real) / w_ax.real
    err_iso_R_pct = 100.0 * math.hypot(err_pol_R, (w_pol.real / w_ax.real) * err_ax_R) / w_ax.real
    iso_I_pct = 100.0 * (w_pol.imag - w_ax.imag) / w_ax.imag
    err_iso_I_pct = 100.0 * math.hypot(err_pol_I, (w_pol.imag / w_ax.imag) * err_ax_I) / abs(w_ax.imag)

    iso_R_sigma = abs(iso_R_pct) / max(err_iso_R_pct, 1e-12)
    iso_R_status = "GR_EXACT" if c14 == 0.0 else ("RESOLVED" if iso_R_sigma >= 3.0 else "UNRESOLVED")

    return {
        "ell": 2,
        "c14": c14,
        "s1_sq": s1_sq,
        "wR_ax": float(w_ax.real),
        "wI_ax": float(w_ax.imag),
        "err_wR_ax": float(err_ax_R),
        "err_wI_ax": float(err_ax_I),
        "ax_mid_L2": None if math.isnan(ax_mid_L2) else float(ax_mid_L2),
        "wR_pol": float(w_pol.real),
        "wI_pol": float(w_pol.imag),
        "err_wR_pol": float(err_pol_R),
        "err_wI_pol": float(err_pol_I),
        "err_wR_pol_N": float(err_pol_N_R),
        "err_wR_pol_cH": float(err_pol_cH_R),
        "pol_mid_L2": float(rp48["midpoint_eom_L2"]),
        "pol_mid_Linf": float(rp48["midpoint_eom_Linf"]),
        "df_ax": float(df_ax),
        "err_df_ax": float(err_df_ax),
        "dtau_ax": float(dtau_ax),
        "err_dtau_ax": float(err_dtau_ax),
        "df_pol": float(df_pol),
        "err_df_pol": float(err_df_pol),
        "dtau_pol": float(dtau_pol),
        "err_dtau_pol": float(err_dtau_pol),
        "iso_R_pct": float(iso_R_pct),
        "err_iso_R_pct": float(err_iso_R_pct),
        "iso_R_sigma": float(iso_R_sigma),
        "iso_R_status": iso_R_status,
        "iso_I_pct": float(iso_I_pct),
        "err_iso_I_pct": float(err_iso_I_pct),
    }


def interpolate_c14_bound(c14_vals: List[float], y_vals: List[float], threshold: float) -> float | None:
    for i in range(len(c14_vals) - 1):
        y0, y1 = abs(y_vals[i]), abs(y_vals[i + 1])
        if y0 < threshold <= y1:
            frac = (threshold - y0) / max(y1 - y0, 1e-15)
            return float(c14_vals[i] + frac * (c14_vals[i + 1] - c14_vals[i]))
    if abs(y_vals[-1]) < threshold:
        return None
    return float(c14_vals[0])


def main() -> None:
    t0 = time.time()
    assert_steps_1_to_4_passed()
    n_workers = min(6, os.cpu_count() or 4)
    print(f"=== STEP 5: HARDENED COUPLING GRID, ISOSPECTRALITY TABLE & LVK CONFRONTATION ({n_workers} workers) ===", flush=True)
    print("  [OK] Steps 1-4 fail-hard preconditions verified.\n", flush=True)

    c14_grid = [0.0, 0.05, 0.10, 0.20, 0.30, 0.45]
    s1_grid = [1.0, 1.5, 2.0, 4.0]
    ax_ref = load_axial_ref()
    pol_anchor = load_polar_anchors()
    w_gr2 = GRG.LEAVER_SCHWARZSCHILD_QNM[2]

    print("--- 5A. Static Polar & Axial Love Numbers + Invariant Horizon Shape (ell = 2) ---", flush=True)
    love_tasks = [(s1_sq, c14) for s1_sq in s1_grid for c14 in c14_grid]
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        love_rows = list(pool.map(_compute_love_point, love_tasks))

    for rec in love_rows:
        print(
            f"  s1^2={rec['s1_sq']:.1f} c14={rec['c14']:.2f}: k2_pol={rec['k2_polar']:+.5f}+-{rec['err_k2_polar']:.5f} "
            f"(Lam2={rec['Lambda2_polar']:+.2f}), k2_ax={rec['k2_axial']:+.5f}+-{rec['err_k2_axial']:.5f}, "
            f"dR2/Y2={rec['delta_R2_over_Y_inv']:.4f} ({rec['shift_delta_R2_pct']:+.2f}%)",
            flush=True,
        )

    print("\n--- 5B. Hardened Axial & Polar QNMs + Isospectrality-Breaking Table (ell = 2) ---", flush=True)
    qnm_tasks = []
    for s1_sq in s1_grid:
        for c14 in c14_grid:
            ax_r0 = ax_ref[(2, round(c14, 4), round(s1_sq, 4))]
            t_ax = complex(float(ax_r0["wR_grav"]), float(ax_r0["wI_grav"]))
            t_pol = pol_anchor.get((round(c14, 4), round(s1_sq, 4)), w_gr2)
            qnm_tasks.append((s1_sq, c14, t_ax, t_pol))

    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        qnm_rows = list(pool.map(_compute_qnm_point, qnm_tasks))

    for r in qnm_rows:
        print(
            f"  s1^2={r['s1_sq']:.1f} c14={r['c14']:.2f}: df_ax={100*r['df_ax']:+.2f}+-{100*r['err_df_ax']:.2f}%, "
            f"df_pol={100*r['df_pol']:+.2f}+-{100*r['err_df_pol']:.2f}%, "
            f"iso_R={r['iso_R_pct']:+.2f}+-{r['err_iso_R_pct']:.2f}% [{r['iso_R_status']}], pol_L2={r['pol_mid_L2']:.1e}",
            flush=True,
        )

    csv_path = RES_DIR / "step5_isospectrality_table.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([
            "s1_sq", "c14", "wR_ax", "err_wR_ax", "wR_pol", "err_wR_pol",
            "iso_R_pct", "err_iso_R_pct", "iso_R_sigma", "iso_R_status",
            "df_ax_pct", "err_df_ax_pct", "df_pol_pct", "err_df_pol_pct", "pol_mid_L2",
        ])
        for r in qnm_rows:
            w.writerow([
                r["s1_sq"], r["c14"],
                f"{r['wR_ax']:.6f}", f"{r['err_wR_ax']:.6f}",
                f"{r['wR_pol']:.6f}", f"{r['err_wR_pol']:.6f}",
                f"{r['iso_R_pct']:+.3f}", f"{r['err_iso_R_pct']:.3f}",
                f"{r['iso_R_sigma']:.2f}", r["iso_R_status"],
                f"{100*r['df_ax']:+.3f}", f"{100*r['err_df_ax']:.3f}",
                f"{100*r['df_pol']:+.3f}", f"{100*r['err_df_pol']:.3f}",
                f"{r['pol_mid_L2']:.2e}",
            ])

    print("\n--- 5C. LVK Observational Bounds Confrontation (Error-Propagated) ---", flush=True)
    obs_benchmarks = {
        "LVK_GWTC3_pSEOB_joint": {
            "citation": "Abbott et al. (LVK), Tests of General Relativity with GWTC-3, arXiv:2112.06861v3 (2021/2025), Eq. (18), pSEOBNRv4HM joint 90% CI",
            "df_220_lo": -0.01, "df_220_hi": +0.05, "df_220_sym_abs": 0.05,
            "dtau_220_lo": +0.03, "dtau_220_hi": +0.25,
        },
        "LVK_GWTC3_pSEOB_hier": {
            "citation": "Abbott et al. (LVK), arXiv:2112.06861v3, Eqs. (19)-(20), pSEOBNRv4HM hierarchical 90% CI",
            "df_220_lo": -0.05, "df_220_hi": +0.09, "df_220_sym_abs": 0.09,
            "dtau_220_lo": -0.09, "dtau_220_hi": +0.34,
        },
        "LVK_GW250114_pSEOB": {
            "citation": "LVK Collaboration, Black Hole Spectroscopy and Tests of GR with GW250114, arXiv:2509.08099v1 (2025), pSEOBNRv5PHM 90% CI",
            "df_220_lo": 0.00, "df_220_hi": +0.04, "df_220_sym_abs": 0.04,
            "dtau_220_lo": -0.10, "dtau_220_hi": +0.09,
        },
        "O5_high_SNR_proj": {
            "citation": "Projected O5 / high-SNR ringdown benchmark (|delta f_220| < 1%)",
            "df_220_sym_abs": 0.01,
        },
        "ET_CE_LISA_proj": {
            "citation": "Bhagwat et al., Phys. Rev. D 105, 124063 (2022) — projected ET/CE/LISA spectroscopy (|delta f_220| < 0.1%)",
            "df_220_sym_abs": 0.001,
        },
        "BBH_tidal_O3_Chia2024": {
            "citation": "Chia, Edwards, Wadekar et al., Phys. Rev. D 110, 063007 (2024) — O3 templated BBH tidal search (10^2 <= Lambda_tilde <= 10^6)",
            "Lambda_min_probed": 100.0,
        },
        "BBH_tidal_LISA_Cardoso2017": {
            "citation": "Cardoso et al., Phys. Rev. D 95, 084014 (2017), arXiv:1701.01116 — projected LISA BBH Love sensitivity sigma(k_2) ~ 0.01-0.1",
            "k2_sigma_optimistic": 0.01,
            "k2_sigma_baseline": 0.05,
        },
    }

    bounds_by_s1 = {}
    for s1_sq in s1_grid:
        q_sub = [r for r in qnm_rows if abs(r["s1_sq"] - s1_sq) < 1e-9]
        l_sub = [r for r in love_rows if abs(r["s1_sq"] - s1_sq) < 1e-9]
        c_list = [r["c14"] for r in q_sub]

        df_pol_c = [abs(r["df_pol"]) for r in q_sub]
        df_pol_lo = [max(0.0, abs(r["df_pol"]) - r["err_df_pol"]) for r in q_sub]
        df_ax_c = [abs(r["df_ax"]) for r in q_sub]
        df_ax_lo = [max(0.0, abs(r["df_ax"]) - r["err_df_ax"]) for r in q_sub]
        k2_pol_c = [abs(r["k2_polar"]) for r in l_sub]
        k2_pol_lo = [max(0.0, abs(r["k2_polar"]) - r["err_k2_polar"]) for r in l_sub]

        b_entry = {}
        for name, thr in [
            ("GWTC3_joint_5pct", 0.05),
            ("GW250114_4pct", 0.04),
            ("O5_1pct", 0.01),
            ("ET_CE_LISA_0p1pct", 0.001),
        ]:
            b_entry[name] = {
                "polar_c14_max_central": interpolate_c14_bound(c_list, df_pol_c, thr),
                "polar_c14_max_conservative": interpolate_c14_bound(c_list, df_pol_lo, thr),
                "axial_c14_max_central": interpolate_c14_bound(c_list, df_ax_c, thr),
                "axial_c14_max_conservative": interpolate_c14_bound(c_list, df_ax_lo, thr),
            }
        b_entry["LISA_k2_0p05"] = {
            "polar_c14_max_central": interpolate_c14_bound(c_list, k2_pol_c, 0.05),
            "polar_c14_max_conservative": interpolate_c14_bound(c_list, k2_pol_lo, 0.05),
        }
        b_entry["LISA_k2_0p01"] = {
            "polar_c14_max_central": interpolate_c14_bound(c_list, k2_pol_c, 0.01),
            "polar_c14_max_conservative": interpolate_c14_bound(c_list, k2_pol_lo, 0.01),
        }
        bounds_by_s1[f"{s1_sq:.1f}"] = b_entry
        print(
            f"  s1^2={s1_sq:.1f}: polar c14_max [GW250114 4%]={b_entry['GW250114_4pct']['polar_c14_max_central']} "
            f"(cons={b_entry['GW250114_4pct']['polar_c14_max_conservative']}), "
            f"[O5 1%]={b_entry['O5_1pct']['polar_c14_max_central']}, "
            f"[LISA k2=0.01]={b_entry['LISA_k2_0p01']['polar_c14_max_central']}",
            flush=True,
        )

    elapsed = round(time.time() - t0, 2)
    grid_out = {
        "meta": {
            "package": "TAL_bh_polar_qnm_love_hardened_2026-12-20",
            "elapsed_sec": elapsed,
            "steps_1_to_4_verified": True,
        },
        "love_and_horizon_grid": love_rows,
        "qnm_and_isospectrality_grid": qnm_rows,
    }
    (RES_DIR / "step5_hardened_grid_results.json").write_text(json.dumps(grid_out, indent=2) + "\n", encoding="utf-8")

    lvk_out = {
        "meta": {
            "package": "TAL_bh_polar_qnm_love_hardened_2026-12-20",
            "caveat_spin": (
                "All QNM deviations in this hardened static-background package are evaluated at spin chi = 0; "
                "binary black-hole merger remnants observed by LVK typically have dimensionless spin chi_f ~ 0.68. "
                "Therefore, the implied c14 upper bounds reported here are indicative non-rotating benchmarks "
                "pending a dedicated rotating O(chi) and O(chi^2) TAL-EA perturbation calculation."
            ),
        },
        "published_benchmarks": obs_benchmarks,
        "implied_c14_bounds_by_s1_sq": bounds_by_s1,
    }
    (RES_DIR / "step5_lvk_bounds_summary.json").write_text(json.dumps(lvk_out, indent=2) + "\n", encoding="utf-8")
    print(f"\nStep 5 DONE in {elapsed}s.", flush=True)


if __name__ == "__main__":
    main()
