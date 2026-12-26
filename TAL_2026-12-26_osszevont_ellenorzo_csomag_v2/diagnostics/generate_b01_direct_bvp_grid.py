#!/usr/bin/env python3
"""
B01 direct-BVP grid and star generator for the TAL + c_13 = 0 Einstein-Aether diagnostic.

Generates, with the unchanged SGR v3 v2 BVP core of module 06:
  - 64 background slices (4 EOS x 2 masses 1.46, 2.01 M_sun x 8 c_14 values), each with
    7 boost-BVP rows over c_1/c_14 (448 boost-grid entries), collocation and shooting;
  - 16 strictly held-out mid-grid validation stars at (7e-6, 3.5e-6) and (9e-6, 2.5e-6);
  - 20 surviving-benchmark stars at (1.0e-5, 4.0e-6) with all 5 sensitivities
    (alpha_A, sigma_A, sigma2_on_shell, beta_A, kappa_A);
  - 16 excluded control stars at (5.0e-6, 4.0e-6) and (2.5e-6, 2.0e-6).

All paths are relative to this script:
  module 06 cores and inputs:  ../csomag/06_multipulzar_2M_korlatok/
  default output:              ./direct_bvp_grid_v2.json
  default checkpoint folder:   ./b01_grid_checkpoints/

Usage:
  python3 generate_b01_direct_bvp_grid.py [--out PATH] [--checkpoint-dir DIR] [--workers N] [--no-resume]

The output can then be assembled into the diagnostic JSON:
  python3 tal_b01_direct_bvp_diagnostic.py --assemble-from direct_bvp_grid_v2.json

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
import argparse
import concurrent.futures
import json
import math
import sys
import time
from pathlib import Path
from scipy.interpolate import RectBivariateSpline, CubicSpline
from scipy.optimize import brentq
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT_06 = HERE.parent / "06_multipulzar_2M_korlatok" if (HERE.parent / "06_multipulzar_2M_korlatok").is_dir() else (HERE.parent / "csomag" / "06_multipulzar_2M_korlatok")
sys.path.insert(0, str(ROOT_06))
import tal_sgr_bvp_core as bvp
import compute_tal_multipulsar_2M_bounds as m06

ALPHA_Y = 4.6993913360149166e-5
EOS_ORDER = ["SLy4", "APR4", "MPA1", "H4"]
C14_GRID = [0.5e-6, 1.0e-6, 2.0e-6, 3.0e-6, 4.0e-6, 6.0e-6, 8.0e-6, 10.0e-6]
RATIO_GRID = [1.02, 1.25, 1.60, 2.20, 3.20, 5.00, 8.00]  # c1 / c14 = cV^2

_EV = {}

def _init_worker(ev_dict):
    _EV.clear()
    _EV.update(ev_dict)

def _match_hc(eos, target_m, cp, hc_guess):
    def f(hc):
        return float(bvp.solve_phiinf_zero(eos, float(hc), cp).m0 / bvp.GM_SUN_KM - target_m)
    lo, hi = hc_guess * 0.985, hc_guess * 1.015
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        lo, hi = hc_guess * 0.95, hc_guess * 1.05
    return float(brentq(f, lo, hi, xtol=1e-12, rtol=1e-12))

def _solve_boost_both(bg, ev, n_quad=800):
    try:
        bc = bvp.solve_boost_and_sigma2(bg, ev, rmax_mult=600.0, tol=1.0e-8, n_quad=n_quad, method="collocation", return_sol=True)
    except RuntimeError:
        bc = bvp.solve_boost_and_sigma2(bg, ev, rmax_mult=600.0, tol=5.0e-8, n_quad=n_quad, method="collocation", return_sol=True)
    bs = bvp.solve_boost_and_sigma2(bg, ev, rmax_mult=600.0, tol=1.0e-9, n_quad=n_quad, method="shooting", return_sol=False)
    sig_c = float(bc["sigma"])
    sig_s = float(bs["sigma"])
    rel = abs(sig_c - sig_s) / max(abs(sig_s), 1e-30)
    return bc, sig_c, sig_s, rel

def _worker_c14_slice(args):
    """Solve static bg ONCE for (eos, mass, c14), then boost BVP for all ratios in RATIO_GRID."""
    eos_name, target_m, c14, hc_guess = args
    c2 = m06.c2_on_alpha2_slice(c14)
    eos = bvp.PiecewisePolytropeEOS.from_read2009(eos_name)
    cp_bg = bvp.Couplings(alphaY=ALPHA_Y, c1=RATIO_GRID[0] * c14, c2=c2, c14=c14)
    hc = _match_hc(eos, target_m, cp_bg, hc_guess)
    bg0 = bvp.solve_phiinf_zero(eos, hc, cp_bg)
    m0 = float(bg0.m0 / bvp.GM_SUN_KM)
    alp = float(bg0.alpha)
    rows = []
    for rat in RATIO_GRID:
        c1 = rat * c14
        # Background object carries cp; update cp with new c1 (static fields identical!)
        bg0.cp = bvp.Couplings(alphaY=ALPHA_Y, c1=c1, c2=c2, c14=c14)
        _, sig_c, sig_s, rel = _solve_boost_both(bg0, _EV, n_quad=800)
        rows.append({
            "ratio": rat,
            "c1": c1,
            "c14": c14,
            "c2": c2,
            "sigma_A": sig_c,
            "sigma_A_shooting": sig_s,
            "cs_rel_diff": rel,
            "q_A": alp / (1.0 + sig_c),
            "s_A": sig_c / (1.0 + sig_c),
        })
    return {
        "eos": eos_name,
        "target_M_Msun": target_m,
        "c14": c14,
        "c2": c2,
        "hc": hc,
        "M_Msun": m0,
        "mass_err": abs(m0 - target_m),
        "alpha_A": alp,
        "rows": rows,
    }

def _worker_full_star(args):
    """Full uncached BVP solve (colloc + shoot + Psi_2 + two-route beta/kappa) at (c1, c14)."""
    eos_name, target_m, c1, c14, hc_guess, full_2pn = args
    c2 = m06.c2_on_alpha2_slice(c14)
    cp = bvp.Couplings(alphaY=ALPHA_Y, c1=c1, c2=c2, c14=c14)
    eos = bvp.PiecewisePolytropeEOS.from_read2009(eos_name)
    hc = _match_hc(eos, target_m, cp, hc_guess)
    bg = bvp.solve_phiinf_zero(eos, hc, cp)
    bc, sig_c, sig_s, rel = _solve_boost_both(bg, _EV, n_quad=800)
    m0 = float(bg.m0 / bvp.GM_SUN_KM)
    alp = float(bg.alpha)
    _, _, _, cs2_c = eos.values(hc)
    out = {
        "eos": eos_name,
        "target_M_Msun": target_m,
        "c1": c1,
        "c14": c14,
        "c2": c2,
        "alphaY": ALPHA_Y,
        "hc": hc,
        "M_Msun": m0,
        "mass_err": abs(m0 - target_m),
        "R_km": float(bg.R),
        "C": float(bg.C),
        "cs2_c": float(cs2_c),
        "causal": bool(cs2_c <= 1.0),
        "alpha_A": alp,
        "q_A": alp / (1.0 + sig_c),
        "sigma_A": sig_c,
        "s_A": sig_c / (1.0 + sig_c),
        "sigma_A_shooting": sig_s,
        "sigma_boost_colloc_shoot_rel_diff": rel,
    }
    if full_2pn:
        psi2 = bvp.solve_psi2_sgr(bg, bc, _EV, eps_fd=1.0e-4)
        bk = None
        last_err = None
        for kwargs in (
            {"boost_tol": 1.0e-8},
            {"boost_tol": 5.0e-8},
            {"boost_tol": 1.0e-8, "dm_rel": 2.0e-4},
            {"boost_tol": 5.0e-8, "dm_rel": 5.0e-5},
            {"boost_tol": 1.0e-7, "h_kappa": 4.0e-5},
        ):
            try:
                bk = bvp.extract_beta_kappa_two_routes(bg, _EV, **kwargs)
                break
            except RuntimeError as exc:
                last_err = exc
        if bk is None:
            raise RuntimeError(f"beta/kappa extraction failed for {eos_name} M={target_m} c1={c1} c14={c14}: {last_err}")
        out.update({
            "L4_on_shell": float(psi2["L4_on_shell"]),
            "sigma2_on_shell": float(psi2["sigma2_on_shell"]),
            "C_h2_km": float(psi2["Delta_L4_Psi2_l2_fluid_contact_Ch2"]),
            "beta_A": float(bk["beta_route1_direct"]),
            "kappa_A": float(bk["kappa_route1_collocation"]),
            "max_fixed_Mb_rel_err": float(bk["max_fixed_Mb_rel_err"]),
            "beta_two_route_rel_diff": float(bk["beta_route1_vs_route2_rel_diff"]),
            "kappa_two_route_rel_diff": float(bk["kappa_route1_vs_route2_rel_diff"]),
        })
    return out


def _map_save(ex, fn, tasks, partial_name):
    done = _load_ckpt(partial_name) or {}
    # done maps str(index) -> result
    pending = [i for i in range(len(tasks)) if str(i) not in done]
    futs = {ex.submit(fn, tasks[i]): i for i in pending}
    errors = []
    for fut in futs:
        i = futs[fut]
        try:
            done[str(i)] = fut.result()
            _save_ckpt(partial_name, done)
            print(f"saved {partial_name} index {i} ({len(done)}/{len(tasks)})", flush=True)
        except Exception as exc:
            errors.append((i, tasks[i], repr(exc)))
            print(f"FAILED {partial_name} index {i} task={tasks[i]} err={exc}", flush=True)
    if errors:
        _save_ckpt(partial_name + ".errors.json", errors)
        raise RuntimeError(f"{len(errors)} tasks failed in {partial_name}: {errors}")
    return [done[str(i)] for i in range(len(tasks))]

CKPT = HERE / "b01_grid_checkpoints"
RESUME = True

def _save_ckpt(name, obj):
    CKPT.mkdir(parents=True, exist_ok=True)
    (CKPT / name).write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")
    print(f"CKPT {name}", flush=True)

def _load_ckpt(name):
    if not RESUME:
        return None
    p = CKPT / name
    if p.is_file():
        return json.loads(p.read_text(encoding="utf-8"))
    return None

SMOOTH_C14_MIN = 2.0e-6


def _evaluate_heldout_domain(grid_res, val_res, ratio_grid, min_c14, require_positive_log=False):
    """Evaluate strictly held-out mid-grid spline errors without taking log on non-positive sigma_A.

    On slices where every sigma_A > 0, fits a 2D spline in log(sigma_A). On sign-changing
    slices (low-c14 pole region), fits a sign-safe linear spline directly in sigma_A.
    All predictions and relative errors are verified finite; any non-finite value raises ValueError.
    """
    sig_errs = []
    alp_errs = []
    used_log_all = True
    for mass in (1.46, 2.01):
        for eos_name in EOS_ORDER:
            slices = sorted(
                [
                    g for g in grid_res
                    if g["eos"] == eos_name
                    and abs(float(g["target_M_Msun"]) - mass) < 1.0e-6
                    and float(g["c14"]) >= min_c14 - 1.0e-15
                ],
                key=lambda x: float(x["c14"]),
            )
            if len(slices) < 4:
                raise ValueError(f"Insufficient slices ({len(slices)}) for {eos_name} {mass} M_sun with c14 >= {min_c14}")
            x_c14 = np.log(np.array([float(s["c14"]) for s in slices], dtype=float))
            y_rat = np.log(np.array([float(r) for r in ratio_grid], dtype=float))
            Z_sig = np.array([[float(r["sigma_A"]) for r in s["rows"]] for s in slices], dtype=float)
            A_arr = np.array([float(s["alpha_A"]) for s in slices], dtype=float)
            if not (np.all(np.isfinite(Z_sig)) and np.all(np.isfinite(A_arr))):
                raise ValueError(f"Non-finite grid values for {eos_name} {mass} M_sun")
            local_log = bool(np.all(Z_sig > 0.0))
            if require_positive_log and not local_log:
                raise ValueError(f"Non-positive sigma_A encountered in smooth domain for {eos_name} {mass} M_sun")
            if not local_log:
                used_log_all = False
            spl_sig = (
                RectBivariateSpline(x_c14, y_rat, np.log(Z_sig), kx=3, ky=3)
                if local_log
                else RectBivariateSpline(x_c14, y_rat, Z_sig, kx=3, ky=3)
            )
            spl_alp = CubicSpline(x_c14, A_arr)
            for v in val_res:
                if v["eos"] == eos_name and abs(float(v["target_M_Msun"]) - mass) < 1.0e-6:
                    c1_v = float(v["c1"])
                    c14_v = float(v["c14"])
                    raw = float(spl_sig(math.log(c14_v), math.log(c1_v / c14_v))[0, 0])
                    pred_sig = math.exp(raw) if local_log else raw
                    pred_alp = float(spl_alp(math.log(c14_v)))
                    sig_true = float(v["sigma_A"])
                    alp_true = float(v["alpha_A"])
                    if not all(math.isfinite(val) for val in (pred_sig, pred_alp, sig_true, alp_true)):
                        raise ValueError(f"Non-finite prediction or target at {eos_name} {mass} M_sun ({c1_v}, {c14_v})")
                    if sig_true == 0.0 or alp_true == 0.0:
                        raise ValueError(f"Zero target sensitivity at {eos_name} {mass} M_sun ({c1_v}, {c14_v})")
                    es = abs(pred_sig - sig_true) / abs(sig_true)
                    ea = abs(pred_alp - alp_true) / abs(alp_true)
                    if not (math.isfinite(es) and math.isfinite(ea)):
                        raise ValueError(f"Non-finite relative error at {eos_name} {mass} M_sun ({c1_v}, {c14_v})")
                    sig_errs.append(es)
                    alp_errs.append(ea)
    sig_arr = np.array(sig_errs, dtype=float)
    alp_arr = np.array(alp_errs, dtype=float)
    if len(sig_arr) == 0 or not (np.all(np.isfinite(sig_arr)) and np.all(np.isfinite(alp_arr))):
        raise ValueError("Empty or non-finite held-out error array")
    return {
        "min_c14": float(min_c14),
        "used_log_sigma_spline": bool(used_log_all),
        "n_heldout_points": int(len(sig_arr)),
        "sigma_A_rel_err_min": float(np.min(sig_arr)),
        "sigma_A_rel_err_max": float(np.max(sig_arr)),
        "alpha_A_rel_err_min": float(np.min(alp_arr)),
        "alpha_A_rel_err_max": float(np.max(alp_arr)),
    }


def summarize_direct_bvp_grid(grid_res, val_res, ratio_grid=RATIO_GRID, smooth_c14_min=SMOOTH_C14_MIN):
    """Sign-safe, finite-checked postprocessing summary for the direct-BVP grid."""
    mass_errs = []
    cs_diffs = []
    n_nonpos_full = 0
    n_nonpos_smooth = 0
    for g in grid_res:
        me = float(g["mass_err"])
        if not math.isfinite(me):
            raise ValueError(f"Non-finite mass_err in slice {g.get('eos')} {g.get('target_M_Msun')}")
        mass_errs.append(me)
        c14_g = float(g["c14"])
        for r in g["rows"]:
            cd = float(r["cs_rel_diff"])
            sg = float(r["sigma_A"])
            if not (math.isfinite(cd) and math.isfinite(sg)):
                raise ValueError(f"Non-finite row value in slice {g.get('eos')} {g.get('target_M_Msun')}")
            cs_diffs.append(cd)
            if sg <= 0.0:
                n_nonpos_full += 1
                if c14_g >= smooth_c14_min - 1.0e-15:
                    n_nonpos_smooth += 1
    full_sum = _evaluate_heldout_domain(grid_res, val_res, ratio_grid, min_c14=0.0, require_positive_log=False)
    smooth_sum = _evaluate_heldout_domain(grid_res, val_res, ratio_grid, min_c14=smooth_c14_min, require_positive_log=True)
    return {
        "max_mass_err": float(max(mass_errs)),
        "max_colloc_shoot_rel_diff": float(max(cs_diffs)),
        "n_nonpositive_sigma_rows_full_grid": int(n_nonpos_full),
        "n_nonpositive_sigma_rows_smooth_domain": int(n_nonpos_smooth),
        "full_grid_including_low_c14_pole": full_sum,
        "smooth_domain_c14_ge_2e-6": smooth_sum,
    }


def main() -> int:
    global CKPT, RESUME, OUT_PATH
    parser = argparse.ArgumentParser(description="Generate the B01 direct-BVP grid and star arrays.")
    parser.add_argument("--out", type=Path, default=HERE / "direct_bvp_grid_v2.json", help="Output raw grid JSON (default: ./direct_bvp_grid_v2.json).")
    parser.add_argument("--checkpoint-dir", type=Path, default=HERE / "b01_grid_checkpoints", help="Checkpoint folder (default: ./b01_grid_checkpoints).")
    parser.add_argument("--workers", type=int, default=3, help="Worker processes (default: 3).")
    parser.add_argument("--no-resume", action="store_true", help="Ignore existing checkpoints and recompute every task.")
    parser.add_argument("--verify-postproc-from", type=Path, default=None, help="Verify postprocessing summary on an existing diagnostic or raw grid JSON without running BVP solves.")
    args = parser.parse_args()
    if args.verify_postproc_from is not None:
        raw_doc = json.loads(args.verify_postproc_from.read_text(encoding="utf-8"))
        if "direct_bvp_grid" in raw_doc and "heldout_validation" in raw_doc:
            g_slices = raw_doc["direct_bvp_grid"]["grid_slices"]
            v_pts = raw_doc["heldout_validation"]["raw_points"]
            r_grid = raw_doc["direct_bvp_grid"]["ratio_grid"]
        else:
            g_slices = raw_doc["grid_slices"]
            v_pts = raw_doc["midgrid_validation"]
            r_grid = raw_doc["ratio_grid"]
        summary = summarize_direct_bvp_grid(g_slices, v_pts, ratio_grid=r_grid, smooth_c14_min=SMOOTH_C14_MIN)
        strict_json = json.dumps(summary, indent=2, allow_nan=False)
        print(strict_json)
        return 0
    CKPT = args.checkpoint_dir.resolve()
    RESUME = not args.no_resume
    OUT_PATH = args.out.resolve()
    t0 = time.time()
    # Load hc guesses from 02 and 06 stored JSONs
    eos_json = json.loads((ROOT_06 / "inputs/tal_realistic_eos_ns_grid_results.json").read_text())
    m06_json = json.loads((ROOT_06 / "tal_multipulsar_2M_bounds_results.json").read_text())
    hc_map = {}
    for s in eos_json["gate_C_realistic_ns_grid_24_stars"]:
        hc_map[(s["eos"], round(s["target_M_Msun"], 2))] = s["hc"]
    for s in m06_json["high_mass_stars_bvp"]:
        hc_map[(s["eos"], round(s["target_M_Msun"], 2))] = s["hc"]

    _, sg_ev = bvp.run_gate1_symbolic()
    _, sgr_ev = bvp.build_symbolic_sgr(sg_ev)
    ev_all = {**sg_ev, **sgr_ev}
    print(f"Symbolic init: {time.time()-t0:.1f}s", flush=True)

    # 1. Build 2D BVP response grid for 1.46 and 2.01 Msun across all 4 EOSs
    grid_tasks = []
    for mass in [1.46, 2.01]:
        for eos_name in EOS_ORDER:
            for c14 in C14_GRID:
                grid_tasks.append((eos_name, mass, c14, hc_map[(eos_name, mass)]))

    # 2. Mid-grid validation points (NOT on C14_GRID or RATIO_GRID!)
    val_tasks = []
    for mass in [1.46, 2.01]:
        for eos_name in EOS_ORDER:
            val_tasks.append((eos_name, mass, 7.0e-6, 3.5e-6, hc_map[(eos_name, mass)], False))
            val_tasks.append((eos_name, mass, 9.0e-6, 2.5e-6, hc_map[(eos_name, mass)], False))

    # 3. Direct full uncached BVP stars for surviving benchmark (1.0e-5, 4.0e-6) at 1.20, 1.40, 1.46, 1.80, 2.01 Msun
    surv_tasks = []
    for eos_name in EOS_ORDER:
        for mass in [1.20, 1.40, 1.46, 1.80, 2.01]:
            surv_tasks.append((eos_name, mass, 1.0e-5, 4.0e-6, hc_map[(eos_name, mass)], True))

    # 4. Direct uncached BVP stars for excluded counterexample (2.5e-6, 2.0e-6) and reference (5.0e-6, 4.0e-6) at 1.46 & 2.01 Msun
    excl_tasks = []
    for (c1, c14) in [(5.0e-6, 4.0e-6), (2.5e-6, 2.0e-6)]:
        for eos_name in EOS_ORDER:
            for mass in [1.46, 2.01]:
                excl_tasks.append((eos_name, mass, c1, c14, hc_map[(eos_name, mass)], False))

    print(f"Launching 3 workers: {len(grid_tasks)} c14-slices, {len(val_tasks)} mid-grid val, {len(surv_tasks)} full surv stars, {len(excl_tasks)} excl stars", flush=True)
    grid_res = _load_ckpt("grid.json")
    val_res = _load_ckpt("val.json")
    surv_res = _load_ckpt("surv.json")
    excl_res = _load_ckpt("excl.json")
    with concurrent.futures.ProcessPoolExecutor(max_workers=max(1, args.workers), initializer=_init_worker, initargs=(ev_all,)) as ex:
        if grid_res is None:
            grid_res = list(ex.map(_worker_c14_slice, grid_tasks))
            _save_ckpt("grid.json", grid_res)
        print(f"Grid done at {time.time()-t0:.1f}s", flush=True)
        if val_res is None:
            val_res = list(ex.map(_worker_full_star, val_tasks))
            _save_ckpt("val.json", val_res)
        print(f"Validation done at {time.time()-t0:.1f}s", flush=True)
        if surv_res is None:
            surv_res = _map_save(ex, _worker_full_star, surv_tasks, "surv_partial.json")
            _save_ckpt("surv.json", surv_res)
        print(f"Surviving benchmark stars done at {time.time()-t0:.1f}s", flush=True)
        if excl_res is None:
            excl_res = _map_save(ex, _worker_full_star, excl_tasks, "excl_partial.json")
            _save_ckpt("excl.json", excl_res)
        print(f"Excluded benchmark stars done at {time.time()-t0:.1f}s", flush=True)

    summary = summarize_direct_bvp_grid(grid_res, val_res, ratio_grid=RATIO_GRID, smooth_c14_min=SMOOTH_C14_MIN)

    out_path = OUT_PATH
    payload = {
        "alphaY": ALPHA_Y,
        "c14_grid": C14_GRID,
        "ratio_grid": RATIO_GRID,
        "smooth_c14_min": SMOOTH_C14_MIN,
        "max_mass_err": summary["max_mass_err"],
        "max_colloc_shoot_rel_diff": summary["max_colloc_shoot_rel_diff"],
        "n_nonpositive_sigma_rows_full_grid": summary["n_nonpositive_sigma_rows_full_grid"],
        "n_nonpositive_sigma_rows_smooth_domain": summary["n_nonpositive_sigma_rows_smooth_domain"],
        "heldout_full_grid_summary": summary["full_grid_including_low_c14_pole"],
        "heldout_smooth_domain_summary": summary["smooth_domain_c14_ge_2e-6"],
        "max_midgrid_sigma_interp_rel_err_full_grid": summary["full_grid_including_low_c14_pole"]["sigma_A_rel_err_max"],
        "max_midgrid_alpha_interp_rel_err_full_grid": summary["full_grid_including_low_c14_pole"]["alpha_A_rel_err_max"],
        "max_midgrid_sigma_interp_rel_err_smooth_domain": summary["smooth_domain_c14_ge_2e-6"]["sigma_A_rel_err_max"],
        "max_midgrid_alpha_interp_rel_err_smooth_domain": summary["smooth_domain_c14_ge_2e-6"]["alpha_A_rel_err_max"],
        "grid_slices": grid_res,
        "midgrid_validation": val_res,
        "surviving_benchmark_stars": surv_res,
        "excluded_benchmark_stars": excl_res,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"SAVED {out_path} in {payload['elapsed_sec']}s")
    print(f"  max_mass_err={summary['max_mass_err']:.3e}")
    print(f"  max_cs_diff={summary['max_colloc_shoot_rel_diff']:.3e}")
    print(f"  full_grid max_midgrid_sigma_interp_rel_err={summary['full_grid_including_low_c14_pole']['sigma_A_rel_err_max']:.6e}")
    print(f"  smooth_domain max_midgrid_sigma_interp_rel_err={summary['smooth_domain_c14_ge_2e-6']['sigma_A_rel_err_max']:.6e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
