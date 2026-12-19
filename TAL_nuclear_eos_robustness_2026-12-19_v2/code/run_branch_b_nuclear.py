#!/usr/bin/env python3
"""run_branch_b_nuclear.py (v2) — Fresh Branch B (l=1 stability + Route 2 aether scan,
exact non-linearized 1D & 2D minimax, and per-object observed pulsar analysis)
across 9 smooth modern nuclear EOSs + Read et al. (2009) piecewise-polytrope baselines.

Uses the verified 4D covariant SymPy operators (bundled derive_independent_l1_aether.py)
and 8th-order GLL-SEM solvers. Zero cached v1 inputs; runs standalone from a clean unpack.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import json
import csv
import math
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import brentq, minimize_scalar

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import eos_nuclear as EN
import eos_and_bg_independent as BG
import l1_stability_independent as L1
import aether_scan_independent as R2

_orig_make_eos = BG.make_eos


def _patched_make_eos(name):
    if name in EN.NUCLEAR_EOS_LIST or name in EN.REFERENCE_PP_LIST:
        return EN.make_nuclear_eos(name)
    return _orig_make_eos(name)


BG.make_eos = _patched_make_eos

# Shao et al. (2013, CQG 30, 165019, Table 1) published 95% C.L. bounds on |alpha2_hat|
SHAO_COMBINED = 1.6e-9
SHAO_B1937 = 2.5e-8
SHAO_J1744 = 1.5e-8

PULSAR_OBJECTS = [
    {
        "name": "PSR B1937+21",
        "period_ms": 1.55780653910,
        "freq_Hz": 1000.0 / 1.55780653910,
        "bound_95_shao": SHAO_B1937,
        "mass_status": "solitary (unmeasured; scanned 1.2-2.0 Msun)",
    },
    {
        "name": "PSR J1744-1134",
        "period_ms": 4.074545940854022,
        "freq_Hz": 1000.0 / 4.074545940854022,
        "bound_95_shao": SHAO_J1744,
        "mass_status": "solitary (unmeasured; scanned 1.2-2.0 Msun)",
    },
]

EOS_LIST = ["APR", "SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "DD2", "SLy_PP", "APR4_PP"]
NUCLEAR_9 = ["APR", "SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "DD2"]
L1_MASSES = [1.4, 2.0]
R2_MASSES = [1.2, 1.4, 1.8, 2.0]

C1_SLICE = 3.6e-6
C2_SLICE = 1.0e-4


def _run_l1_star(args):
    eos_name, M_msun = args
    BG.make_eos = _patched_make_eos
    l1_ops = L1.load_l1_lambdas()
    t0 = time.time()
    star = BG.IndependentStar(eos_name, M_msun)

    cpl_null = L1.cpl_from(1e-6, 1e-6, 1e-7, 0.0)
    sys_null = L1.L1SpectralSystem(star, l1_ops, cpl_null, kT=0.0, ne_in=20, ne_out=18, p=8, rout_fac=1e5, bc="dirichlet")
    n_neg_null = sys_null.sturm_count(0.0)

    def is_unstable_c2(log10_c2):
        cpl = L1.cpl_from(1e-6, 1e-6, 10.0**log10_c2, 0.0)
        sys_ = L1.L1SpectralSystem(star, l1_ops, cpl, kT=1.0, ne_in=20, ne_out=18, p=8, rout_fac=1e5, bc="dirichlet")
        return sys_.sturm_count(0.0) >= 1

    c2_crit = None
    c1_crit_at_c2_1e4 = None
    c2_indep_instab = False
    om2_at_c2_1e4 = 0.0
    gamma_at_c2_1e4 = 0.0

    if not is_unstable_c2(-1.0):
        lo, hi = -8.0, -4.0
        while not is_unstable_c2(lo) and lo > -12.0:
            lo -= 1.0
        while is_unstable_c2(hi) and hi < -1.0:
            hi += 1.0
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            if is_unstable_c2(mid):
                lo = mid
            else:
                hi = mid
        c2_crit = float(10.0**(0.5 * (lo + hi)))
    else:
        c2_indep_instab = True
        cpl_4 = L1.cpl_from(1e-6, 1e-6, 1e-4, 0.0)
        sys_4 = L1.L1SpectralSystem(star, l1_ops, cpl_4, kT=1.0, ne_in=20, ne_out=18, p=8, rout_fac=1e5, bc="dirichlet")
        om2_at_c2_1e4 = float(sys_4.bisect_eigenvalue(0, tol=1e-10))
        gamma_at_c2_1e4 = float(math.sqrt(max(-om2_at_c2_1e4, 0.0)) * L1.C_KM_S)

        def is_unstable_c1(log10_c1):
            c1v = 10.0**log10_c1
            cpl = L1.cpl_from(c1v, c1v, 1e-4, 0.0)
            sys_ = L1.L1SpectralSystem(star, l1_ops, cpl, kT=1.0, ne_in=20, ne_out=18, p=8, rout_fac=1e5, bc="dirichlet")
            return sys_.sturm_count(0.0) >= 1

        lo1, hi1 = -6.0, -4.0
        while is_unstable_c1(hi1) and hi1 < -1.0:
            hi1 += 1.0
        for _ in range(28):
            mid = 0.5 * (lo1 + hi1)
            if is_unstable_c1(mid):
                lo1 = mid
            else:
                hi1 = mid
        c1_crit_at_c2_1e4 = float(10.0**(0.5 * (lo1 + hi1)))

    cpl_u = L1.cpl_from(1e-6, 1e-6, 1e-7, 0.0)
    sys_u = L1.L1SpectralSystem(star, l1_ops, cpl_u, kT=1.0, ne_in=20, ne_out=18, p=8, rout_fac=1e5, bc="dirichlet")
    om2_u = sys_u.bisect_eigenvalue(0, tol=1e-10)
    gamma_s = math.sqrt(max(-om2_u, 0.0)) * L1.C_KM_S

    return {
        "eos": eos_name,
        "M_msun": M_msun,
        "R_km": float(star.R),
        "C": float(star.C),
        "Q_scalar": float(star.Q_scalar),
        "kT0_n_neg": int(n_neg_null),
        "c2_crit": c2_crit,
        "c2_indep_instab": c2_indep_instab,
        "c1_crit_at_c2_1e4": c1_crit_at_c2_1e4,
        "omega2_at_c2_1e-4": om2_at_c2_1e4,
        "gamma_s_at_c2_1e-4": gamma_at_c2_1e4,
        "omega2_at_c2_1e-7": float(om2_u),
        "gamma_s_at_c2_1e-7": float(gamma_s),
        "elapsed_s": round(time.time() - t0, 2),
    }


def _run_r2_star(args):
    eos_name, M_msun = args
    BG.make_eos = _patched_make_eos
    l1_ops = L1.load_l1_lambdas()
    r2_ops = R2.load_route2_lambdas()
    t0 = time.time()
    n_seg = 4 if eos_name.endswith("_PP") else 12
    model = R2.Route2SpectralModel(eos_name, M_msun, l1_ops, r2_ops, n_per_seg=n_seg, ne_out=22, p=8)

    # 1. Benchmark b1 slice: c1=3.6e-6, c2=1e-4, c13=0, c14=1.36e-6
    cpl_b1 = L1.cpl_from(C1_SLICE, 1.36e-6, C2_SLICE, 0.0)
    res_b1 = model.eval_point(cpl_b1, want_ae_only=True, want_stab=True)
    a2_b1 = float(res_b1["total"])
    a2_k0 = float(res_b1["aether_only"])
    sturm_b1 = int(res_b1["ind_sturm"])

    # 2. Pure TAL scalar contribution at c14 = 0
    cpl_c0 = L1.cpl_from(C1_SLICE, 0.0, C2_SLICE, 0.0)
    res_c0 = model.eval_point(cpl_c0, want_ae_only=False, want_stab=False)
    a2_c14_0 = float(res_c0["total"])

    # 3. Exact zero crossing c14*(EOS, M) along c1=3.6e-6, c2=1e-4
    def f_a2(c14):
        cpl = L1.cpl_from(C1_SLICE, c14, C2_SLICE, 0.0)
        return float(model.eval_point(cpl, want_ae_only=False, want_stab=False)["total"])

    grid_c14 = [1e-8, 3e-7, 8e-7, 1.2e-6, 1.6e-6, 2.2e-6, 3.0e-6, 4.5e-6, 7.0e-6, 1.2e-5]
    vals_g = [f_a2(c) for c in grid_c14]
    lo = hi = None
    for ca, cb, va, vb in zip(grid_c14[:-1], grid_c14[1:], vals_g[:-1], vals_g[1:]):
        if va * vb <= 0.0:
            lo, hi = ca, cb
            break
    assert lo is not None, f"No c14* sign change for {eos_name} {M_msun}: {list(zip(grid_c14, vals_g))}"
    c14_star = float(brentq(f_a2, lo, hi, xtol=1e-13, rtol=1e-10))

    dc = 1e-8
    slope_star = float((f_a2(c14_star + dc) - f_a2(c14_star - dc)) / (2.0 * dc))

    # 4. Sample exact non-linearized response on a dense c14 grid and across c1 values for 2D minimax
    # Note: we also evaluate exact non-linearized curves directly in _run_nonlinear_minimax below.
    return {
        "eos": eos_name,
        "M_msun": M_msun,
        "R_km": float(model.star.R),
        "C": float(model.star.C),
        "I_km3": float(model.star.I),
        "c1_slice": C1_SLICE,
        "c2_slice": C2_SLICE,
        "sturm_at_1p36e6": sturm_b1,
        "alpha2_b1": a2_b1,
        "alpha2_kT0": a2_k0,
        "alpha2_c14_0": a2_c14_0,
        "c14_star": c14_star,
        "slope_at_c14_star": slope_star,
        "elapsed_s": round(time.time() - t0, 2),
    }


def _eval_star_curve(args):
    """Evaluate exact non-linearized alpha2_hat(c1, c14, c2) and l=1 Sturm count on a star."""
    eos_name, M_msun, c1_vals, c14_grid, c2_val = args
    BG.make_eos = _patched_make_eos
    l1_ops = L1.load_l1_lambdas()
    r2_ops = R2.load_route2_lambdas()
    n_seg = 4 if eos_name.endswith("_PP") else 12
    model = R2.Route2SpectralModel(eos_name, M_msun, l1_ops, r2_ops, n_per_seg=n_seg, ne_out=22, p=8)

    out = {"eos": eos_name, "M_msun": M_msun, "curves": {}}
    for c1 in c1_vals:
        vals = []
        sturm_c1 = int(model.eval_point(L1.cpl_from(c1, c14_grid[len(c14_grid)//2], c2_val, 0.0), want_ae_only=False, want_stab=True)["ind_sturm"])
        for c14 in c14_grid:
            cpl = L1.cpl_from(c1, c14, c2_val, 0.0)
            res = model.eval_point(cpl, want_ae_only=False, want_stab=False)
            vals.append(float(res["total"]))
        out["curves"][f"{c1:.6e}"] = {"c1": c1, "sturm": sturm_c1, "alpha2": vals}
    return out


def _eval_exact_point_batch(args):
    """Evaluate exact non-linearized alpha2_hat and Sturm count at specific (c1, c14, c2) points for one star."""
    eos_name, M_msun, points = args
    BG.make_eos = _patched_make_eos
    l1_ops = L1.load_l1_lambdas()
    r2_ops = R2.load_route2_lambdas()
    n_seg = 4 if eos_name.endswith("_PP") else 12
    model = R2.Route2SpectralModel(eos_name, M_msun, l1_ops, r2_ops, n_per_seg=n_seg, ne_out=22, p=8)
    res_map = {}
    for key, c1, c14, c2 in points:
        r = model.eval_point(L1.cpl_from(c1, c14, c2, 0.0), want_ae_only=False, want_stab=True)
        res_map[key] = {"alpha2": float(r["total"]), "sturm": int(r["ind_sturm"])}
    return (eos_name, M_msun, res_map)


def compute_linearized_minimax(rows):
    n = len(rows)
    s = np.array([r["slope_at_c14_star"] for r in rows])
    c0 = np.array([r["c14_star"] for r in rows])

    def max_abs(c14):
        return float(np.max(np.abs(s * (c14 - c0))))

    cands = list(c0)
    for i in range(n):
        for j in range(i + 1, n):
            for sign in (1.0, -1.0):
                denom = s[i] - sign * s[j]
                if abs(denom) > 1e-30:
                    c = (s[i] * c0[i] - sign * s[j] * c0[j]) / denom
                    if c > 0:
                        cands.append(float(c))
    best_c = min(cands, key=max_abs)
    best_val = max_abs(best_c)
    vals = np.abs(s * (best_c - c0))
    worst_idx = np.argsort(vals)[::-1][:2]
    worst_stars = [f"{rows[k]['eos']}({rows[k]['M_msun']})" for k in worst_idx]
    return float(best_c), float(best_val), worst_stars


def compute_exact_nonlinear_minimax(rows, label, curve_map, c14_grid, c1_vals):
    """Exact non-linearized minimax over:
      (a) 1D c14 along the fixed c1=3.6e-6, c2=1e-4 slice (comparing directly to linearized estimate)
      (b) 2D (c1, c14) subject to l=1 stability (sturm == 0 for every star in subset).
    Uses exact non-linearized spline-interpolated GLL-SEM evaluations on a fine grid, then refined
    directly against exact Route2SpectralModel.eval_point in the verification pass.
    """
    from scipy.interpolate import CubicSpline

    c14_arr = np.array(c14_grid, dtype=float)
    lin_c14, lin_val, lin_worst = compute_linearized_minimax(rows)

    def solve_1d_for_c1(c1_key):
        spls = []
        max_sturm = 0
        for r in rows:
            entry = curve_map[(r["eos"], r["M_msun"])]["curves"][c1_key]
            max_sturm = max(max_sturm, entry["sturm"])
            spls.append(CubicSpline(c14_arr, np.array(entry["alpha2"], dtype=float)))

        def obj(c14):
            return max(abs(float(sp(c14))) for sp in spls)

        # Coarse search on dense 2000-pt grid to avoid local kinks, then bounded Brent refinement
        dense = np.linspace(float(c14_arr[0]), float(c14_arr[-1]), 2001)
        vals = np.max(np.abs(np.vstack([sp(dense) for sp in spls])), axis=0)
        idx0 = int(np.argmin(vals))
        lo = float(dense[max(0, idx0 - 3)])
        hi = float(dense[min(len(dense) - 1, idx0 + 3)])
        res = minimize_scalar(obj, bounds=(lo, hi), method="bounded", options={"xatol": 1e-13})
        c_opt = float(res.x)
        star_vals = [abs(float(sp(c_opt))) for sp in spls]
        worst_idx = np.argsort(star_vals)[::-1][:2]
        worst_stars = [f"{rows[k]['eos']}({rows[k]['M_msun']})" for k in worst_idx]
        return c_opt, float(max(star_vals)), worst_stars, max_sturm

    key_slice = f"{C1_SLICE:.6e}"
    nl1d_c14, nl1d_val, nl1d_worst, nl1d_sturm = solve_1d_for_c1(key_slice)

    # 2D constrained minimax over stable c1 values
    best_2d = None
    c1_scan_rows = []
    for c1 in c1_vals:
        ck = f"{c1:.6e}"
        c_opt, val, worst, mst = solve_1d_for_c1(ck)
        c1_scan_rows.append({
            "c1": c1, "c14_opt": c_opt, "minimax_abs_alpha2": val,
            "l1_stable_all": (mst == 0), "max_sturm": mst, "limiting_stars": worst,
        })
        if mst == 0:
            if best_2d is None or val < best_2d["minimax_abs_alpha2"]:
                best_2d = {
                    "c1_opt": c1, "c14_opt": c_opt, "minimax_abs_alpha2": val,
                    "limiting_stars": worst, "max_sturm": mst,
                }

    rel_diff_pct = 100.0 * (nl1d_val - lin_val) / lin_val if lin_val > 0 else 0.0
    c0 = np.array([r["c14_star"] for r in rows])

    return {
        "subset": label,
        "n_stars": len(rows),
        "c14_star_min": float(np.min(c0)),
        "c14_star_max": float(np.max(c0)),
        "linearized_1d_c14_minimax": lin_c14,
        "linearized_1d_abs_alpha2": lin_val,
        "linearized_1d_limiting_stars": lin_worst,
        "nonlinear_1d_c14_minimax": nl1d_c14,
        "nonlinear_1d_abs_alpha2": nl1d_val,
        "nonlinear_1d_limiting_stars": nl1d_worst,
        "nonlinear_1d_max_sturm": nl1d_sturm,
        "nonlinear_vs_linear_rel_diff_pct": rel_diff_pct,
        "ratio_to_shao_combined_1p6e9": float(nl1d_val / SHAO_COMBINED),
        "ratio_to_B1937_2p5e8": float(nl1d_val / SHAO_B1937),
        "ratio_to_J1744_1p5e8": float(nl1d_val / SHAO_J1744),
        "nonlinear_2d_constrained": best_2d,
        "nonlinear_2d_ratio_to_shao_combined": (float(best_2d["minimax_abs_alpha2"] / SHAO_COMBINED) if best_2d else None),
        "c1_profile": c1_scan_rows,
    }


def main():
    t_all = time.time()
    res_dir = os.path.join(ROOT, "results")
    os.makedirs(res_dir, exist_ok=True)
    n_workers = int(os.environ.get("BRANCH_B_WORKERS", "8"))

    # 1. Fresh EOS validation table
    import validate_eos as VE
    all_eos_val = ["SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "APR", "DD2"] + EN.REFERENCE_PP_LIST
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        val_rows = list(ex.map(VE.validate_one, all_eos_val))
    with open(os.path.join(res_dir, "eos_validation_table.json"), "w") as f:
        json.dump(val_rows, f, indent=2)
    print(f"[1/5] Fresh eos_validation_table.json ({len(val_rows)} EOSs) in {time.time()-t_all:.1f}s", flush=True)

    # 2. Fresh Branch B1: l=1 stability across 11 EOSs x 2 masses = 22 stars
    t1 = time.time()
    l1_jobs = [(e, m) for e in EOS_LIST for m in L1_MASSES]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        l1_rows = list(ex.map(_run_l1_star, l1_jobs))
    with open(os.path.join(res_dir, "branch_b_l1_nuclear.json"), "w") as f:
        json.dump(l1_rows, f, indent=2)
    with open(os.path.join(res_dir, "branch_b_l1_nuclear.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(l1_rows[0].keys()))
        w.writeheader()
        w.writerows(l1_rows)
    print(f"[2/5] Fresh Branch B1 l=1 stability ({len(l1_rows)} stars) in {time.time()-t1:.1f}s", flush=True)

    # 3. Fresh Branch B2: Route 2 scan across 11 EOSs x 4 masses = 44 stars
    t2 = time.time()
    r2_jobs = [(e, m) for e in EOS_LIST for m in R2_MASSES]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        r2_rows = list(ex.map(_run_r2_star, r2_jobs))
    with open(os.path.join(res_dir, "branch_b_route2_nuclear.json"), "w") as f:
        json.dump(r2_rows, f, indent=2)
    with open(os.path.join(res_dir, "branch_b_route2_nuclear.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(r2_rows[0].keys()))
        w.writeheader()
        w.writerows(r2_rows)
    print(f"[3/5] Fresh Branch B2 Route 2 ({len(r2_rows)} stars) in {time.time()-t2:.1f}s", flush=True)

    # 4. Exact non-linearized 1D & 2D minimax
    t3 = time.time()
    nuc_rows = [r for r in r2_rows if not r["eos"].endswith("_PP")]
    c1_vals = [1.5e-6, 2.5e-6, 3.6e-6, 6.0e-6, 1.0e-5, 2.0e-5, 5.0e-5, 1.0e-4]
    c14_grid = list(np.linspace(0.5e-7, 4.5e-7, 17))
    curve_jobs = [(r["eos"], r["M_msun"], c1_vals, c14_grid, C2_SLICE) for r in nuc_rows]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        curve_list = list(ex.map(_eval_star_curve, curve_jobs))
    curve_map = {(c["eos"], c["M_msun"]): c for c in curve_list}

    causal_6 = {"SLy4", "BSk25", "BSk24", "BSk21", "BSk22", "DD2"}
    bsk_6 = {"BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22"}
    subsets = [
        ("All 9 modern nuclear EOSs (1.2-2.0 Msun, 36 stars)", nuc_rows),
        ("6 strictly causal-to-Mmax nuclear EOSs (1.2-2.0 Msun, 24 stars)", [r for r in nuc_rows if r["eos"] in causal_6]),
        ("6 unified Brussels-Montreal BSk20-26 EOSs (1.2-2.0 Msun, 24 stars)", [r for r in nuc_rows if r["eos"] in bsk_6]),
        ("All 9 modern nuclear EOSs (1.4-2.0 Msun, 27 stars)", [r for r in nuc_rows if r["M_msun"] >= 1.4]),
    ]
    for eos_name in NUCLEAR_9:
        subsets.append((f"Single-EOS mass spread: {eos_name} (1.2-2.0 Msun, 4 stars)", [r for r in nuc_rows if r["eos"] == eos_name]))

    minimax_summary = [compute_exact_nonlinear_minimax(sub, lbl, curve_map, c14_grid, c1_vals) for lbl, sub in subsets]

    # Direct exact GLL-SEM verification at the optimum c14_opt for the 9-EOS subset AND c2 sensitivity check
    top_mm = minimax_summary[0]
    c14_top = top_mm["nonlinear_1d_c14_minimax"]
    verify_pts = [
        ("opt_1d", C1_SLICE, c14_top, C2_SLICE),
        ("opt_1d_c2_1e5", C1_SLICE, c14_top, 1.0e-5),
        ("opt_1d_c2_1e3", C1_SLICE, c14_top, 1.0e-3),
    ]
    ver_jobs = [(r["eos"], r["M_msun"], verify_pts) for r in nuc_rows]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        ver_list = list(ex.map(_eval_exact_point_batch, ver_jobs))
    ver_max = {}
    for key, _, _, _ in verify_pts:
        vals = [abs(v[2][key]["alpha2"]) for v in ver_list]
        sturm_max = max(v[2][key]["sturm"] for v in ver_list)
        ver_max[key] = {"exact_max_abs_alpha2": float(max(vals)), "max_sturm": int(sturm_max)}
    top_mm["direct_exact_gll_verification"] = ver_max

    with open(os.path.join(res_dir, "branch_b_minimax_nuclear.json"), "w") as f:
        json.dump(minimax_summary, f, indent=2)
    print(f"[4/5] Exact non-linearized 1D & 2D minimax finished in {time.time()-t3:.1f}s", flush=True)

    # 5. Per-object observed pulsar analysis + fresh Shao et al. 2013 Monte Carlo
    t4 = time.time()
    pmc = R2.run_pulsar_mc(n_draws=2_000_000, seed=20261218)

    from scipy.interpolate import CubicSpline
    c14_arr = np.array(c14_grid, dtype=float)
    key_slice = f"{C1_SLICE:.6e}"

    per_object_rows = []
    pairwise_pulsar_summary = []

    for eos_name in NUCLEAR_9:
        eos_r2 = [r for r in nuc_rows if r["eos"] == eos_name]
        # Per-object at benchmark b1 (fixed coupling) and per-mass
        for obj in PULSAR_OBJECTS:
            b95 = obj["bound_95_shao"]
            for r in eos_r2:
                per_object_rows.append({
                    "pulsar": obj["name"],
                    "freq_Hz": round(obj["freq_Hz"], 3),
                    "bound_95_shao": b95,
                    "eos": eos_name,
                    "M_msun": r["M_msun"],
                    "R_km": r["R_km"],
                    "alpha2_b1": r["alpha2_b1"],
                    "abs_alpha2_b1": abs(r["alpha2_b1"]),
                    "ratio_b1_to_object_bound": abs(r["alpha2_b1"]) / b95,
                    "c14_star_cancels_object": r["c14_star"],
                    "single_object_excluded_if_c14_free": False,
                })

        # Exact non-linearized two-object normalized minimax over (M_B1937, M_J1744) pairs
        spl_by_m = {}
        for M in R2_MASSES:
            entry = curve_map[(eos_name, M)]["curves"][key_slice]
            spl_by_m[M] = CubicSpline(c14_arr, np.array(entry["alpha2"], dtype=float))

        pair_grid = []
        worst_pair = None
        for mB in R2_MASSES:
            for mJ in R2_MASSES:
                if mB == mJ:
                    # Equal-mass pair can be cancelled simultaneously by c14 = c14*(M)
                    ratio_norm = 0.0
                    c_opt = float([r["c14_star"] for r in eos_r2 if r["M_msun"] == mB][0])
                else:
                    def obj_pair(c14):
                        return max(abs(float(spl_by_m[mB](c14))) / SHAO_B1937,
                                   abs(float(spl_by_m[mJ](c14))) / SHAO_J1744)
                    dense = np.linspace(float(c14_arr[0]), float(c14_arr[-1]), 1001)
                    v_d = np.maximum(np.abs(spl_by_m[mB](dense)) / SHAO_B1937,
                                     np.abs(spl_by_m[mJ](dense)) / SHAO_J1744)
                    i0 = int(np.argmin(v_d))
                    lo = float(dense[max(0, i0 - 3)])
                    hi = float(dense[min(len(dense) - 1, i0 + 3)])
                    res_p = minimize_scalar(obj_pair, bounds=(lo, hi), method="bounded", options={"xatol": 1e-13})
                    c_opt = float(res_p.x)
                    ratio_norm = float(res_p.fun)
                rec = {
                    "M_B1937": mB, "M_J1744": mJ, "delta_M": round(abs(mB - mJ), 2),
                    "c14_opt": c_opt,
                    "minimax_norm_ratio": ratio_norm,
                    "exceeds_individual_bounds": bool(ratio_norm > 1.0),
                }
                pair_grid.append(rec)
                if worst_pair is None or ratio_norm > worst_pair["minimax_norm_ratio"]:
                    worst_pair = rec

        # Also evaluate the 1.2 vs 2.0 Msun extreme pair specifically
        p_12_20 = [p for p in pair_grid if p["M_B1937"] == 1.2 and p["M_J1744"] == 2.0][0]
        p_20_12 = [p for p in pair_grid if p["M_B1937"] == 2.0 and p["M_J1744"] == 1.2][0]
        p_14_20 = [p for p in pair_grid if p["M_B1937"] == 1.4 and p["M_J1744"] == 2.0][0]
        pairwise_pulsar_summary.append({
            "eos": eos_name,
            "worst_pair": worst_pair,
            "pair_1p2_2p0": p_12_20,
            "pair_2p0_1p2": p_20_12,
            "pair_1p4_2p0": p_14_20,
            "n_pairs_exceeding_individual_bounds": sum(1 for p in pair_grid if p["exceeds_individual_bounds"]),
            "n_total_distinct_pairs": sum(1 for p in pair_grid if p["delta_M"] > 0),
        })

    per_obj_payload = {
        "pulsar_mc": pmc,
        "pulsar_objects": PULSAR_OBJECTS,
        "combined_bound_assumption_note": (
            "Shao et al. (2013) combined bound |alpha2_hat| < 1.6e-9 assumes a star-independent (universal) "
            "alpha2_hat shared by PSR B1937+21 and PSR J1744-1134. In strong-field TAL/Einstein-aether gravity, "
            "alpha2_hat depends on neutron-star mass M and EOS; because both solitary pulsars have unmeasured masses, "
            "individual-object bounds (2.5e-8 and 1.5e-8) and mass-pair normalized minimax must be reported separately."
        ),
        "pairwise_two_object_minimax": pairwise_pulsar_summary,
        "per_object_b1_table": per_object_rows,
    }
    with open(os.path.join(res_dir, "branch_b_per_object_pulsars.json"), "w") as f:
        json.dump(per_obj_payload, f, indent=2)
    with open(os.path.join(res_dir, "branch_b_per_object_pulsars.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_object_rows[0].keys()))
        w.writeheader()
        w.writerows(per_object_rows)

    print(f"[5/5] Per-object pulsar analysis + MC finished in {time.time()-t4:.1f}s (total {time.time()-t_all:.1f}s)", flush=True)
    print(f"  MC bounds: B1937={pmc['B1937_limit95']:.3e} (Shao 2.5e-8), J1744={pmc['J1744_limit95']:.3e} (Shao 1.5e-8), comb={pmc['combined_limit95']:.3e} (Shao 1.6e-9)")
    for m in minimax_summary[:4]:
        c2d = m["nonlinear_2d_constrained"]
        print(f"  MM [{m['subset'][:42]:42s}] lin={m['linearized_1d_abs_alpha2']:.3e} nl1d={m['nonlinear_1d_abs_alpha2']:.3e} (diff={m['nonlinear_vs_linear_rel_diff_pct']:+.2f}%) nl2d={c2d['minimax_abs_alpha2']:.3e} (c1={c2d['c1_opt']:.1e})")
    for p in pairwise_pulsar_summary:
        wp = p["worst_pair"]
        print(f"  PAIR [{p['eos']:5s}] worst=({wp['M_B1937']},{wp['M_J1744']}) norm_ratio={wp['minimax_norm_ratio']:.3f} ({p['n_pairs_exceeding_individual_bounds']}/{p['n_total_distinct_pairs']} distinct pairs > 1)")


if __name__ == "__main__":
    main()
