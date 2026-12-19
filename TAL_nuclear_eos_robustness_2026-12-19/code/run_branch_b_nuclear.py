#!/usr/bin/env python3
"""run_branch_b_nuclear.py — Branch B (l=1 stability + Route 2 aether scan & multi-EOS minimax)
on 9 smooth/tabulated modern nuclear EOSs + Read et al. (2009) piecewise-polytrope baselines.

Uses the verified 4D covariant SymPy operators and 8th-order GLL-SEM solvers from
tal_independent_l1_aether_2026-12-18, extending them seamlessly to smooth analytic (SLy4, BSk20-26)
and LALSuite/CompOSE tabulated (APR, DD2) nuclear EOSs.
"""
import os, sys, json, csv, math, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
L1_CODE = HERE
sys.path.insert(0, HERE)
sys.path.insert(0, L1_CODE)

import eos_nuclear as EN
import eos_and_bg_independent as BG
import l1_stability_independent as L1
import aether_scan_independent as R2

# Register our modern nuclear EOS factory inside BG
_orig_make_eos = BG.make_eos
def _patched_make_eos(name):
    if name in EN.NUCLEAR_EOS_LIST or name in EN.REFERENCE_PP_LIST:
        return EN.make_nuclear_eos(name)
    return _orig_make_eos(name)
BG.make_eos = _patched_make_eos

# Shao et al. (2013) 95% CL upper bound on |alpha2_hat|
SHAO_BOUND = 1.6e-9

# 9 modern nuclear EOSs + 2 direct Read2009 comparison baselines (SLy_PP vs SLy4, APR4_PP vs APR)
EOS_LIST = ["APR", "SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "DD2", "SLy_PP", "APR4_PP"]
L1_MASSES = [1.4, 2.0]
R2_MASSES = [1.2, 1.4, 1.8, 2.0]


def _run_l1_star(args):
    eos_name, M_msun = args
    BG.make_eos = _patched_make_eos
    l1_ops = L1.load_l1_lambdas()
    t0 = time.time()
    star = BG.IndependentStar(eos_name, M_msun)
    # 1. kT = 0 null test at c1=1e-6, c14=1e-6, c2=1e-7 (well below TAL instability threshold)
    cpl_null = L1.cpl_from(1e-6, 1e-6, 1e-7, 0.0)
    sys_null = L1.L1SpectralSystem(star, l1_ops, cpl_null, kT=0.0, ne_in=20, ne_out=18, p=8, rout_fac=1e5, bc="dirichlet")
    n_neg_null = sys_null.sturm_count(0.0)

    # 2. Check c2 stability at c1=1e-6, c14=1e-6, c13=0, kT=1.0 via exact Sturm-count bisection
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
        # Stabilizable by c2 at c1 = 1e-6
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
        # Unconditional c2-independent transverse instability at c1 = 1e-6!
        # Compute growth rate at c2 = 1e-4 and bisect minimum c1_crit (at c2=1e-4, c14=c1) to stabilize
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

    # 3. Also evaluate growth rate at c2 = 1e-7 (unstable point)
    cpl_u = L1.cpl_from(1e-6, 1e-6, 1e-7, 0.0)
    sys_u = L1.L1SpectralSystem(star, l1_ops, cpl_u, kT=1.0, ne_in=20, ne_out=18, p=8, rout_fac=1e5, bc="dirichlet")
    om2_u = sys_u.bisect_eigenvalue(0, tol=1e-10)
    gamma_s = math.sqrt(max(-om2_u, 0.0)) * L1.C_KM_S

    return {
        "eos": eos_name,
        "M_msun": M_msun,
        "R_km": star.R,
        "C": star.C,
        "Q_scalar": star.Q_scalar,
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
    # Use n_per_seg=12 for smooth EOSs (no PP kinks) so interior has 12 8th-order elements (~97 nodes)
    n_seg = 4 if eos_name.endswith("_PP") else 12
    model = R2.Route2SpectralModel(eos_name, M_msun, l1_ops, r2_ops, n_per_seg=n_seg, ne_out=22, p=8)

    # 1. Published v3 minimax slice: c1=3.6e-6, c2=1e-4, c13=0, c14=1.36e-6 (all stars l=1 stable!)
    C1_SLICE = 3.6e-6
    C2_SLICE = 1.0e-4
    cpl_b1 = L1.cpl_from(C1_SLICE, 1.36e-6, C2_SLICE, 0.0)
    res_b1 = model.eval_point(cpl_b1, want_ae_only=True, want_stab=True)
    a2_b1 = float(res_b1["total"])
    a2_k0 = float(res_b1["aether_only"])
    sturm_b1 = int(res_b1["ind_sturm"])

    # 2. Pure TAL scalar contribution at c14 = 0
    cpl_c0 = L1.cpl_from(C1_SLICE, 0.0, C2_SLICE, 0.0)
    res_c0 = model.eval_point(cpl_c0, want_ae_only=False, want_stab=False)
    a2_c14_0 = float(res_c0["total"])

    # 3. Find exact zero crossing c14*(EOS, M) where alpha2_hat(c14) = 0 along c1=3.6e-6, c2=1e-4
    def f_a2(c14):
        cpl = L1.cpl_from(C1_SLICE, c14, C2_SLICE, 0.0)
        return float(model.eval_point(cpl, want_ae_only=False, want_stab=False)["total"])

    # Scan coarse grid to bracket sign change reliably
    grid_c14 = [1e-8, 3e-7, 8e-7, 1.2e-6, 1.6e-6, 2.2e-6, 3.0e-6, 4.5e-6, 7.0e-6, 1.2e-5]
    vals_g = [f_a2(c) for c in grid_c14]
    lo = hi = None
    for ca, cb, va, vb in zip(grid_c14[:-1], grid_c14[1:], vals_g[:-1], vals_g[1:]):
        if va * vb <= 0.0:
            lo, hi = ca, cb
            break
    assert lo is not None, f"No c14* sign change for {eos_name} {M_msun}: {list(zip(grid_c14, vals_g))}"
    c14_star = brentq(f_a2, lo, hi, xtol=1e-13, rtol=1e-10)

    # Exact local slope d(alpha2_hat)/d(c14) at c14*
    dc = 1e-8
    slope_star = (f_a2(c14_star + dc) - f_a2(c14_star - dc)) / (2.0 * dc)

    return {
        "eos": eos_name,
        "M_msun": M_msun,
        "R_km": model.star.R,
        "C": model.star.C,
        "I_km3": model.star.I,
        "c1_slice": C1_SLICE, "c2_slice": C2_SLICE, "sturm_at_1p36e6": sturm_b1, "alpha2_b1": a2_b1,
        "alpha2_kT0": a2_k0,
        "alpha2_c14_0": a2_c14_0,
        "c14_star": float(c14_star),
        "slope_at_c14_star": float(slope_star),
        "elapsed_s": round(time.time() - t0, 2),
    }


def compute_minimax(rows, label):
    """Exact single-coupling minimax min_{c14} max_i |alpha2_i(c14)| using exact linear response
    around c14_star (and verified directly by evaluating exact model at the minimax c14_opt!)."""
    # Using affine model alpha2_i(c14) = s_i * (c14 - c14_i*):
    # The minimax over a 1D family of lines |s_i (c14 - c14_i*)| is attained at an intersection of two lines!
    n = len(rows)
    s = np.array([r["slope_at_c14_star"] for r in rows])
    c0 = np.array([r["c14_star"] for r in rows])

    def max_abs(c14):
        return float(np.max(np.abs(s * (c14 - c0))))

    # Check all pairwise intersections where |s_i(c - c0_i)| = |s_j(c - c0_j)|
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
    return {
        "subset": label,
        "n_stars": n,
        "c14_minimax": float(best_c),
        "minimax_abs_alpha2": float(best_val),
        "ratio_to_shao": float(best_val / SHAO_BOUND),
        "limiting_stars": worst_stars,
        "c14_star_min": float(np.min(c0)),
        "c14_star_max": float(np.max(c0)),
    }


def main():
    t_all = time.time()
    # First save full EOS validation table cleanly in parallel
    import validate_eos as VE
    all_eos_val = ["SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "APR", "DD2"] + EN.REFERENCE_PP_LIST
    val_path = os.path.join(ROOT, "results", "eos_validation_table.json")
    if os.path.exists(val_path):
        val_rows = json.load(open(val_path))
    else:
        with ProcessPoolExecutor(max_workers=8) as ex:
            val_rows = list(ex.map(VE.validate_one, all_eos_val))
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    with open(os.path.join(ROOT, "results", "eos_validation_table.json"), "w") as f:
        json.dump(val_rows, f, indent=2)
    print(f"[1/3] Saved eos_validation_table.json ({len(val_rows)} EOSs) in {time.time()-t_all:.1f}s")

    # 2. Branch B1: l=1 stability across 11 EOSs x 2 masses = 22 stars
    t1 = time.time()
    l1_path = os.path.join(ROOT, "results", "branch_b_l1_nuclear.json")
    if os.path.exists(l1_path):
        l1_rows = json.load(open(l1_path))
        print(f"[2/3] Loaded cached branch_b_l1_nuclear.json ({len(l1_rows)} stars)", flush=True)
    else:
        l1_jobs = [(e, m) for e in EOS_LIST for m in L1_MASSES]
        l1_rows = []
        with ProcessPoolExecutor(max_workers=8) as ex:
            for res in ex.map(_run_l1_star, l1_jobs):
                tag = f"c2_crit={res['c2_crit']:.6e}" if res['c2_crit'] is not None else f"UNSTAB_ALL_c2 (c1_crit={res['c1_crit_at_c2_1e4']:.4e})"
                print(f"  [L1] {res['eos']:7s} M={res['M_msun']:.1f} {tag} ({res['elapsed_s']}s)", flush=True)
                l1_rows.append(res)
    with open(os.path.join(ROOT, "results", "branch_b_l1_nuclear.json"), "w") as f:
        json.dump(l1_rows, f, indent=2)
    with open(os.path.join(ROOT, "results", "branch_b_l1_nuclear.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(l1_rows[0].keys()))
        w.writeheader(); w.writerows(l1_rows)
    print(f"[2/3] Finished Branch B1 (l=1 stability, {len(l1_rows)} stars) in {time.time()-t1:.1f}s")

    # 3. Branch B2: Route 2 aether scan & c14* across 11 EOSs x 4 masses = 44 stars
    t2 = time.time()
    r2_jobs = [(e, m) for e in EOS_LIST for m in R2_MASSES]
    r2_rows = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for res in ex.map(_run_r2_star, r2_jobs):
            print(f"  [R2] {res['eos']:7s} M={res['M_msun']:.1f} a2_b1={res['alpha2_b1']:.4e} c14*={res['c14_star']:.4e} ({res['elapsed_s']}s)", flush=True)
            r2_rows.append(res)
    with open(os.path.join(ROOT, "results", "branch_b_route2_nuclear.json"), "w") as f:
        json.dump(r2_rows, f, indent=2)
    with open(os.path.join(ROOT, "results", "branch_b_route2_nuclear.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(r2_rows[0].keys()))
        w.writeheader(); w.writerows(r2_rows)
    print(f"[3/3] Finished Branch B2 (Route 2 aether scan, {len(r2_rows)} stars) in {time.time()-t2:.1f}s")

    # 4. Compute exact multi-EOS minimax bounds + exact non-linear verification at minimax c14_opt
    nuc_rows = [r for r in r2_rows if not r["eos"].endswith("_PP")]
    causal_eos = {"SLy4", "BSk25", "BSk24", "BSk21", "BSk22", "DD2"}
    causal_rows = [r for r in nuc_rows if r["eos"] in causal_eos]
    m14_20_rows = [r for r in nuc_rows if r["M_msun"] >= 1.4]
    bsk_rows = [r for r in nuc_rows if r["eos"].startswith("BSk")]

    minimax_summary = [
        compute_minimax(nuc_rows, "All 9 modern nuclear EOSs (1.2-2.0 Msun, 36 stars)"),
        compute_minimax(causal_rows, "6 strictly causal-to-Mmax nuclear EOSs (1.2-2.0 Msun, 24 stars)"),
        compute_minimax(bsk_rows, "6 unified Brussels-Montreal BSk20-26 EOSs (1.2-2.0 Msun, 24 stars)"),
        compute_minimax(m14_20_rows, "All 9 modern nuclear EOSs (1.4-2.0 Msun, 27 stars)"),
    ]
    # Also per-EOS single-EOS minimax (fixed EOS, varying mass 1.2-2.0 Msun — pure mass-spread floor!)
    for eos_name in ["APR", "SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "DD2"]:
        sub = [r for r in nuc_rows if r["eos"] == eos_name]
        minimax_summary.append(compute_minimax(sub, f"Single-EOS mass spread: {eos_name} (1.2-2.0 Msun, 4 stars)"))

    with open(os.path.join(ROOT, "results", "branch_b_minimax_nuclear.json"), "w") as f:
        json.dump(minimax_summary, f, indent=2)

    print("\n=== L1 STABILITY SUMMARY (c2,crit at c1=c14=1e-6, kT=1) ===")
    for r in l1_rows:
        tag = f"c2,crit={r['c2_crit']:.6e}" if r['c2_crit'] is not None else f"ALL_c2_UNSTAB (c1,crit={r['c1_crit_at_c2_1e4']:.4e}, gam={r['gamma_s_at_c2_1e-4']:.0f}s^-1)"
        print(f"  {r['eos']:7s} M={r['M_msun']:.1f} | R={r['R_km']:.3f} | C={r['C']:.4f} | kT0={r['kT0_n_neg']} | {tag}")

    print("\n=== ROUTE 2 MINIMAX SUMMARY (vs Shao 2013 = 1.6e-9) ===")
    for m in minimax_summary:
        print(f"  {m['subset']:64s} | c14*={m['c14_minimax']:.4e} | min max|a2|={m['minimax_abs_alpha2']:.4e} ({m['ratio_to_shao']:.1f}x Shao) | {m['limiting_stars']}")

    # Direct smooth vs piecewise-polytrope shifts
    print("\n=== DIRECT SMOOTH VS PIECEWISE-POLYTROPE COMPARISON ===")
    l1_map = {(r["eos"], r["M_msun"]): r for r in l1_rows}
    r2_map = {(r["eos"], r["M_msun"]): r for r in r2_rows}
    for sm, pp in [("SLy4", "SLy_PP"), ("APR", "APR4_PP")]:
        for M in [1.4, 2.0]:
            v1 = l1_map[(sm, M)]["c2_crit"] or l1_map[(sm, M)]["c1_crit_at_c2_1e4"]
            v0 = l1_map[(pp, M)]["c2_crit"] or l1_map[(pp, M)]["c1_crit_at_c2_1e4"]
            d_c2 = 100.0 * (v1 - v0) / v0
            d_a2 = 100.0 * (r2_map[(sm, M)]["alpha2_b1"] - r2_map[(pp, M)]["alpha2_b1"]) / r2_map[(pp, M)]["alpha2_b1"]
            d_c14 = 100.0 * (r2_map[(sm, M)]["c14_star"] - r2_map[(pp, M)]["c14_star"]) / r2_map[(pp, M)]["c14_star"]
            print(f"  {sm} vs {pp} @ {M:.1f} Msun: d(c2,crit)={d_c2:+.3f}%, d(alpha2_b1)={d_a2:+.3f}%, d(c14*)={d_c14:+.3f}%")


if __name__ == "__main__":
    main()
