#!/usr/bin/env python3
"""run_branch_a_nuclear.py — Parallel Branch A O(Omega^4) B2/B4/k4 runner for modern smooth nuclear EOSs.

Runs:
  1. All 9 modern smooth nuclear EOSs at 1.4 M_sun (b1, mode='tal'):
     SLy4, BSk20, BSk21, BSk22, BSk24, BSk25, BSk26, APR, DD2.
  2. Mass-dependence rows on smooth nuclear EOSs:
     SLy4 (1.27, 1.8 M_sun), BSk24 (2.0 M_sun), DD2 (2.0 M_sun).
  3. Direct smooth-vs-piecewise-polytrope (Read 2009) pairs at 1.4 M_sun:
     SLy4 vs SLy_PP, APR vs APR4_PP (using identical dense segment grids).
  4. Proactive validation suite on smooth SLy4 1.4 M_sun:
     - Null test (c_i = 0, x = 0): verifies B2 = B4 = 0 to machine precision.
     - Pure-aether limit (x = 0, set b1) on SLy4 1.4 vs SLy_PP 1.4.
     - Resolution/outer-boundary convergence: NR_resp in {1500, 2000, 2500}, rresp in {200, 280}.
  5. Admixture rescue grid (a/b in {10, 100, 227, 500, 1000, 3000, 10000})
     on smooth SLy4 1.4, smooth DD2 1.4, and Read2009 SLy_PP 1.4.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import csv
import json
import time
import shutil
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("HT4_RSTART", "2e-3")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS_DIR = os.path.join(ROOT, "results")
CKPT_DIR = os.path.join(RESULTS_DIR, "branch_a_checkpoints")
BG_CACHE_DIR = os.path.join(RESULTS_DIR, "bg_cache")

# Standalone O(Omega^4) solver modules bundled alongside this script
O4_CODE_DIR = HERE
REF_O4_CACHE = ""

NUCLEAR_9 = ["SLy4", "BSk20", "BSk21", "BSk22", "BSk24", "BSk25", "BSk26", "APR", "DD2"]
PP_ALIAS = {"SLy_PP": "SLy", "APR4_PP": "APR4", "H4_PP": "H4", "MPA1_PP": "MPA1"}


def _setup_worker():
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["HT4_RSTART"] = "2e-3"
    for p in (HERE, O4_CODE_DIR):
        if p not in sys.path:
            sys.path.insert(0, p)

    import numpy as np
    import eos_nuclear as EN
    import eos_read2009 as ER
    import ht4_solve as HS
    import ht4_cache as HC
    import coupled_o4_solve as CO4

    def make_any_eos(name):
        if name in PP_ALIAS:
            return ER.make_eos(PP_ALIAS[name])
        if name in ("SLy", "APR4", "H4", "MPA1"):
            return ER.make_eos(name)
        return EN.make_nuclear_eos(name)

    HS.make_eos = make_any_eos
    HC.CACHE_DIR = BG_CACHE_DIR
    os.makedirs(BG_CACHE_DIR, exist_ok=True)

    # Dense interior segment grid (min_seg=65) so sharp smooth crust-core transitions
    # are resolved to < 1e-6 stationarity residual dlam_a3 and < 1e-8 dlam_b.
    def make_seg_grid_dense(st, R0, rmax, NR_in, NR_out=0, min_seg=65):
        R = st.R
        rk = sorted([st.r_of_H(Hk) for Hk in st.kinks if st.r_of_H(Hk) > R0 and st.r_of_H(Hk) < R])
        edges_in = [R0] + rk + [R]
        parts, segs = [], []
        i0 = 0
        for a_, b_ in zip(edges_in[:-1], edges_in[1:]):
            npt = max(min_seg, int(NR_in * np.log(b_ / a_) / np.log(R / R0)) | 1) | 1
            sa = np.log(a_) + (1e-12 if a_ != R0 else 0.0)
            sb = np.log(b_) - 1e-12
            parts.append(np.linspace(sa, sb, npt))
            segs.append((i0, i0 + npt))
            i0 += npt
        if NR_out > 0 and rmax > R:
            sa = np.log(R) + 1e-12
            sb = np.log(rmax)
            npt = max(21, int(NR_out) | 1)
            parts.append(np.linspace(sa, sb, npt))
            segs.append((i0, i0 + npt))
            i0 += npt
        sg = np.concatenate(parts)
        rg = np.exp(sg)
        smid = np.concatenate([0.5 * (sg[a:b - 1] + sg[a + 1:b]) for a, b in segs])
        rmid = np.exp(smid)
        return sg, rg, smid, rmid, segs

    CO4.make_seg_grid = make_seg_grid_dense
    return HS, HC, CO4


def _seed_pp_cache():
    """Copy existing Read2009 PP HT4 background caches into local bg_cache to avoid recomputation."""
    os.makedirs(BG_CACHE_DIR, exist_ok=True)
    if not os.path.isdir(REF_O4_CACHE):
        return
    for alias, raw in PP_ALIAS.items():
        src = os.path.join(REF_O4_CACHE, f"{raw}_1.400_r300.pkl")
        dst_raw = os.path.join(BG_CACHE_DIR, f"{raw}_1.400_r300.pkl")
        dst_alias = os.path.join(BG_CACHE_DIR, f"{alias}_1.400_r300.pkl")
        if os.path.exists(src):
            if not os.path.exists(dst_raw):
                shutil.copy2(src, dst_raw)
            if not os.path.exists(dst_alias):
                shutil.copy2(src, dst_alias)


def run_bg_task(task):
    eos, M = task
    key = f"{eos}_{float(M):.3f}_r300.pkl"
    path = os.path.join(BG_CACHE_DIR, key)
    if os.path.exists(path):
        return (eos, M, "cached", 0.0)
    t0 = time.time()
    HS, HC, _ = _setup_worker()
    HC.get_ht4_background(eos, float(M), rmax_fac=300.0, use_cache=True, verbose=False)
    return (eos, M, "built", time.time() - t0)


def run_case_task(spec):
    tag = spec["tag"]
    ckpt_path = os.path.join(CKPT_DIR, f"{tag}.json")
    if os.path.exists(ckpt_path):
        with open(ckpt_path) as f:
            return (tag, json.load(f), True)
    t0 = time.time()
    _, _, CO4 = _setup_worker()
    kwargs = dict(
        eos=spec["eos"],
        M=float(spec["M"]),
        setn=spec.get("setn", "b1"),
        mode=spec.get("mode", "tal"),
        par=float(spec.get("par", 0.0)),
        rresp=float(spec.get("rresp", 200.0)),
        NR_resp=int(spec.get("NR_resp", 2000)),
        verbose=False,
    )
    if "x" in spec:
        kwargs["x"] = float(spec["x"])
    res = CO4.solve_case(**kwargs)
    res["tag"] = tag
    res["group"] = spec["group"]
    res["elapsed_wall_s"] = time.time() - t0
    os.makedirs(CKPT_DIR, exist_ok=True)
    tmp_path = ckpt_path + ".tmp"
    with open(tmp_path, "w") as f:
        json.dump(res, f, indent=2)
    os.replace(tmp_path, ckpt_path)
    return (tag, res, False)


def write_csv(path, rows):
    cols = [
        "tag", "group", "eos", "M", "mode", "par", "R", "C", "I", "J3",
        "B2", "alpha2hat_2", "B4_smooth", "B4_delta_sc", "B4_delta_ae", "B4_delta", "B4",
        "k4_B", "k4_J", "k4", "dlam_a3", "dlam_b0", "dlam_b90", "secs",
    ]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            d = r.get("diag", {})
            w.writerow({
                "tag": r.get("tag", ""),
                "group": r.get("group", ""),
                "eos": r["eos"],
                "M": r["M"],
                "mode": r["mode"],
                "par": r["par"],
                "R": r["R"],
                "C": r["C"],
                "I": r["I"],
                "J3": r["J3"],
                "B2": r["B2"],
                "alpha2hat_2": r["alpha2hat_2"],
                "B4_smooth": r["B4_smooth"],
                "B4_delta_sc": r["B4_delta_sc"],
                "B4_delta_ae": r["B4_delta_ae"],
                "B4_delta": r["B4_delta"],
                "B4": r["B4"],
                "k4_B": r["k4_B"],
                "k4_J": r["k4_J"],
                "k4": r["k4"],
                "dlam_a3": d.get("dlam_a3", float("nan")),
                "dlam_b0": d.get("dlam_b0", float("nan")),
                "dlam_b90": d.get("dlam_b90", float("nan")),
                "secs": r.get("secs", 0.0),
            })


def main():
    n_workers = int(os.environ.get("BRANCH_A_WORKERS", "6"))
    os.makedirs(RESULTS_DIR, exist_ok=True)
    os.makedirs(CKPT_DIR, exist_ok=True)
    _seed_pp_cache()

    # Step 1: Build/cache all unique HT4 backgrounds in parallel
    bg_stars = (
        [(e, 1.4) for e in NUCLEAR_9]
        + [("SLy4", 1.27), ("SLy4", 1.8), ("BSk24", 2.0), ("DD2", 2.0)]
        + [("SLy_PP", 1.4), ("APR4_PP", 1.4), ("H4_PP", 1.4), ("MPA1_PP", 1.4)]
    )
    print(f"[Stage 3.1] Ensuring {len(bg_stars)} HT4 backgrounds with {n_workers} workers...", flush=True)
    t_bg = time.time()
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(run_bg_task, s): s for s in bg_stars}
        for fut in as_completed(futs):
            eos, M, status, dt = fut.result()
            print(f"  [bg] {eos:7s} {M:4.2f} Msun -> {status} ({dt:.1f}s)", flush=True)
    print(f"[Stage 3.1] All {len(bg_stars)} HT4 backgrounds ready in {time.time() - t_bg:.1f}s.", flush=True)

    # Step 2: Build all Branch A solver specifications
    specs = []
    # Core 1.4 M_sun smooth nuclear benchmark set (all 9)
    for e in NUCLEAR_9:
        specs.append(dict(tag=f"core_{e}_1.4", group="core_14", eos=e, M=1.4, mode="tal", par=0.0))
    # Mass-dependence rows on smooth nuclear EOSs
    for e, M in [("SLy4", 1.27), ("SLy4", 1.8), ("BSk24", 2.0), ("DD2", 2.0)]:
        specs.append(dict(tag=f"mass_{e}_{M}", group="mass_dep", eos=e, M=M, mode="tal", par=0.0))
    # Smooth vs PP baselines (same dense grid)
    for e in ["SLy_PP", "APR4_PP", "H4_PP", "MPA1_PP"]:
        specs.append(dict(tag=f"pp_{e}_1.4", group="pp_baseline", eos=e, M=1.4, mode="tal", par=0.0))
    # Proactive validation checks on smooth SLy4 1.4
    specs.append(dict(tag="val_null_c14_0_SLy4_1.4", group="validation", eos="SLy4", M=1.4,
                      setn="c14_0", mode="aether", par=0.0, x=0.0))
    specs.append(dict(tag="val_aether_SLy4_1.4", group="validation", eos="SLy4", M=1.4,
                      setn="b1", mode="aether", par=0.0, x=0.0))
    specs.append(dict(tag="val_aether_SLy_PP_1.4", group="validation", eos="SLy_PP", M=1.4,
                      setn="b1", mode="aether", par=0.0, x=0.0))
    specs.append(dict(tag="val_conv_NR1500_SLy4_1.4", group="validation", eos="SLy4", M=1.4,
                      mode="tal", par=0.0, NR_resp=1500, rresp=200.0))
    specs.append(dict(tag="val_conv_NR2500_SLy4_1.4", group="validation", eos="SLy4", M=1.4,
                      mode="tal", par=0.0, NR_resp=2500, rresp=200.0))
    specs.append(dict(tag="val_conv_r280_SLy4_1.4", group="validation", eos="SLy4", M=1.4,
                      mode="tal", par=0.0, NR_resp=2000, rresp=280.0))
    # Admixture rescue grid on smooth SLy4 1.4, smooth DD2 1.4, and Read2009 SLy_PP 1.4
    for e in ["SLy4", "DD2", "SLy_PP"]:
        for ab in [10, 100, 227, 500, 1000, 3000, 10000]:
            specs.append(dict(tag=f"admix_{ab}_{e}_1.4", group="admix", eos=e, M=1.4, mode="admix", par=float(ab)))

    print(f"[Stage 3.2] Running {len(specs)} Branch A coupled O(Omega^4) cases with {n_workers} workers...", flush=True)
    t_run = time.time()
    results_by_tag = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(run_case_task, sp): sp for sp in specs}
        for fut in as_completed(futs):
            sp = futs[fut]
            try:
                tag, res, cached = fut.result()
                results_by_tag[tag] = res
                cflag = "CKPT" if cached else "RUN "
                print(
                    f"  [{cflag}] {tag:28s}: B2={res['B2']:+.4e} B4={res['B4']:+.4e} "
                    f"(sm={res['B4_smooth']:+.4e}, dl={res['B4_delta']:+.2e}) "
                    f"k4={res['k4']:+9.3f} dlam_a3={res['diag']['dlam_a3']:+.1e}",
                    flush=True,
                )
            except Exception as exc:
                print(f"  [FAIL] {sp['tag']}: {exc}", flush=True)
                traceback.print_exc()
                raise

    print(f"[Stage 3.2] All {len(specs)} cases finished in {time.time() - t_run:.1f}s.", flush=True)

    # Assemble structured outputs
    ordered = [results_by_tag[sp["tag"]] for sp in specs]
    o4_main = [r for r in ordered if r["group"] in ("core_14", "mass_dep", "pp_baseline")]
    admix_rows = [r for r in ordered if r["group"] == "admix"]
    val_rows = [r for r in ordered if r["group"] == "validation"]

    # Smooth-vs-PP direct comparison summary
    def pair_summary(smooth_tag, pp_tag):
        s = results_by_tag[smooth_tag]
        p = results_by_tag[pp_tag]
        return dict(
            smooth_eos=s["eos"], pp_eos=p["eos"], M=s["M"],
            R_smooth=s["R"], R_pp=p["R"], R_rel_diff_pct=100.0 * (s["R"] - p["R"]) / p["R"],
            I_smooth=s["I"], I_pp=p["I"], I_rel_diff_pct=100.0 * (s["I"] - p["I"]) / p["I"],
            J3_smooth=s["J3"], J3_pp=p["J3"], J3_rel_diff_pct=100.0 * (s["J3"] - p["J3"]) / p["J3"],
            B2_smooth_eos=s["B2"], B2_pp_eos=p["B2"],
            B2_rel_diff_pct=100.0 * (s["B2"] - p["B2"]) / p["B2"],
            alpha2_smooth_eos=s["alpha2hat_2"], alpha2_pp_eos=p["alpha2hat_2"],
            B4_smooth_eos=s["B4"], B4_delta_smooth_eos=s["B4_delta"],
            B4_pp_smooth_part=p["B4_smooth"], B4_pp_delta_sc=p["B4_delta_sc"],
            B4_pp_delta_ae=p["B4_delta_ae"], B4_pp_total=p["B4"],
            k4_smooth_eos=s["k4"], k4_pp_eos=p["k4"],
            k4_B_smooth_eos=s["k4_B"], k4_B_pp_eos=p["k4_B"],
            k4_J_smooth_eos=s["k4_J"], k4_J_pp_eos=p["k4_J"],
        )

    smooth_vs_pp = dict(
        pairs=[
            pair_summary("core_SLy4_1.4", "pp_SLy_PP_1.4"),
            pair_summary("core_APR_1.4", "pp_APR4_PP_1.4"),
        ]
    )

    # Validation summary
    ref_2000 = results_by_tag["core_SLy4_1.4"]
    r_1500 = results_by_tag["val_conv_NR1500_SLy4_1.4"]
    r_2500 = results_by_tag["val_conv_NR2500_SLy4_1.4"]
    r_280 = results_by_tag["val_conv_r280_SLy4_1.4"]
    r_null = results_by_tag["val_null_c14_0_SLy4_1.4"]
    r_ae_sly4 = results_by_tag["val_aether_SLy4_1.4"]
    r_ae_pp = results_by_tag["val_aether_SLy_PP_1.4"]

    validation = dict(
        null_c14_zero=dict(
            eos="SLy4", M=1.4, B2=r_null["B2"], B4=r_null["B4"],
            B4_delta=r_null["B4_delta"], pass_machine_zero=(abs(r_null["B2"]) < 1e-18 and abs(r_null["B4"]) < 1e-18),
        ),
        delta_zero_all_smooth=dict(
            max_abs_B4_delta_sc=max(abs(r["B4_delta_sc"]) for r in ordered if r["eos"] in NUCLEAR_9),
            max_abs_B4_delta_ae=max(abs(r["B4_delta_ae"]) for r in ordered if r["eos"] in NUCLEAR_9),
            all_identically_zero=all(r["B4_delta"] == 0.0 and r["B4_delta_ae"] == 0.0 for r in ordered if r["eos"] in NUCLEAR_9),
        ),
        pure_aether_comparison=dict(
            SLy4_14=dict(B2=r_ae_sly4["B2"], B4=r_ae_sly4["B4"], k4=r_ae_sly4["k4"], dlam_a3=r_ae_sly4["diag"]["dlam_a3"]),
            SLy_PP_14=dict(B2=r_ae_pp["B2"], B4=r_ae_pp["B4"], k4=r_ae_pp["k4"], dlam_a3=r_ae_pp["diag"]["dlam_a3"]),
            B2_rel_diff_pct=100.0 * (r_ae_sly4["B2"] - r_ae_pp["B2"]) / r_ae_pp["B2"],
            B4_rel_diff_pct=100.0 * (r_ae_sly4["B4"] - r_ae_pp["B4"]) / r_ae_pp["B4"],
        ),
        convergence_SLy4_14=dict(
            NR1500_r200=dict(B2=r_1500["B2"], B4=r_1500["B4"], k4=r_1500["k4"], dlam_a3=r_1500["diag"]["dlam_a3"]),
            NR2000_r200=dict(B2=ref_2000["B2"], B4=ref_2000["B4"], k4=ref_2000["k4"], dlam_a3=ref_2000["diag"]["dlam_a3"]),
            NR2500_r200=dict(B2=r_2500["B2"], B4=r_2500["B4"], k4=r_2500["k4"], dlam_a3=r_2500["diag"]["dlam_a3"]),
            NR2000_r280=dict(B2=r_280["B2"], B4=r_280["B4"], k4=r_280["k4"], dlam_a3=r_280["diag"]["dlam_a3"]),
            rel_diff_NR1500_vs_2000_B4_pct=100.0 * (r_1500["B4"] - ref_2000["B4"]) / ref_2000["B4"],
            rel_diff_NR2500_vs_2000_B4_pct=100.0 * (r_2500["B4"] - ref_2000["B4"]) / ref_2000["B4"],
            rel_diff_r280_vs_r200_B4_pct=100.0 * (r_280["B4"] - ref_2000["B4"]) / ref_2000["B4"],
            rel_diff_NR2500_vs_2000_k4_pct=100.0 * (r_2500["k4"] - ref_2000["k4"]) / ref_2000["k4"],
            rel_diff_r280_vs_r200_k4_pct=100.0 * (r_280["k4"] - ref_2000["k4"]) / ref_2000["k4"],
        ),
        raw_cases=val_rows,
    )

    with open(os.path.join(RESULTS_DIR, "branch_a_o4_nuclear.json"), "w") as f:
        json.dump(o4_main, f, indent=2)
    write_csv(os.path.join(RESULTS_DIR, "branch_a_o4_nuclear.csv"), o4_main)

    with open(os.path.join(RESULTS_DIR, "branch_a_smooth_vs_pp.json"), "w") as f:
        json.dump(smooth_vs_pp, f, indent=2)

    with open(os.path.join(RESULTS_DIR, "branch_a_admix_nuclear.json"), "w") as f:
        json.dump(admix_rows, f, indent=2)
    write_csv(os.path.join(RESULTS_DIR, "branch_a_admix_nuclear.csv"), admix_rows)

    with open(os.path.join(RESULTS_DIR, "branch_a_validation.json"), "w") as f:
        json.dump(validation, f, indent=2)

    print("[Stage 3] Saved all Branch A JSON & CSV files to results/.", flush=True)


if __name__ == "__main__":
    main()
