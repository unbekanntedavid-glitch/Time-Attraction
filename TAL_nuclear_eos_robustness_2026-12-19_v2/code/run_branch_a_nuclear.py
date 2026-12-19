#!/usr/bin/env python3
"""run_branch_a_nuclear.py (v2) — Parallel Branch A O(Omega^4) B2/B4/k4 runner for modern smooth
nuclear EOSs with explicit dimensional units (geometric [km^2 = Omega^-2] and SI [s^2/rad^2]),
dimensionless frequency-dependent ratios rho42(f) = |B4 Omega^4|/|B2 Omega^2| and delta42(f) = |k4 Omega^2|
at 100, 245.43, 300, 641.93, 716.36 Hz and f_K, signed Kepler ratio k4_K, and crossover frequency f_break.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import csv
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("HT4_RSTART", "2e-3")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS_DIR = os.path.join(ROOT, "results")
CKPT_DIR = os.path.join(RESULTS_DIR, "branch_a_checkpoints")
BG_CACHE_DIR = os.path.join(RESULTS_DIR, "bg_cache")

C_KM_S = 299792.458
M_SUN_KM = 1.476625038
KM2_TO_S2 = 1.0 / (C_KM_S ** 2)

FREQ_BENCHMARKS = [
    ("100Hz", 100.0),
    ("245Hz", 1000.0 / 4.074545940854022),   # PSR J1744-1134 (245.426 Hz)
    ("300Hz", 300.0),
    ("642Hz", 1000.0 / 1.55780653910),       # PSR B1937+21   (641.928 Hz)
    ("716Hz", 716.35556),                    # PSR J1748-2446ad (fastest known MSP)
]

NUCLEAR_9 = ["SLy4", "BSk20", "BSk21", "BSk22", "BSk24", "BSk25", "BSk26", "APR", "DD2"]
PP_ALIAS = {"SLy_PP": "SLy", "APR4_PP": "APR4", "H4_PP": "H4", "MPA1_PP": "MPA1"}


def enrich_o4_row(r):
    """Attach exact dimensional SI/geometric units and dimensionless frequency-dependent ratios."""
    out = dict(r)
    M = float(out["M"])
    R = float(out["R"])
    k4_B = float(out["k4_B"])
    k4_J = float(out["k4_J"])
    k4 = float(out["k4"])

    # Geometric [km^2 = Omega_geom^-2] and SI [s^2/rad^2]
    out["k4_B_km2"] = k4_B
    out["k4_J_km2"] = k4_J
    out["k4_km2"] = k4
    out["k4_B_SI_s2"] = k4_B * KM2_TO_S2
    out["k4_SI_s2"] = k4 * KM2_TO_S2

    # Relativistic empirical Kepler mass-shedding frequency (Haensel et al. 2009) & Newtonian reference
    f_K = 1080.0 * math.sqrt(M) * ((R / 10.0) ** (-1.5))
    om_K = 2.0 * math.pi * f_K / C_KM_S
    f_K_newt = (C_KM_S / (2.0 * math.pi)) * math.sqrt((M * M_SUN_KM) / (R ** 3))
    out["f_K_Hz"] = f_K
    out["f_K_Newt_Hz"] = f_K_newt
    out["Omega_K_km_inv"] = om_K

    # Signed dimensionless Kepler ratios
    out["k4_B_K"] = k4_B * (om_K ** 2)
    out["k4_K"] = k4 * (om_K ** 2)

    # Dimensionless frequency-dependent ratios rho42(f) = |B4 Omega^4|/|B2 Omega^2| and delta42(f) = |k4 Omega^2|
    for lbl, freq in FREQ_BENCHMARKS:
        om = 2.0 * math.pi * freq / C_KM_S
        om2 = om * om
        out[f"rho42_{lbl}"] = abs(k4_B) * om2
        out[f"delta42_{lbl}"] = abs(k4) * om2
    out["rho42_fK"] = abs(k4_B) * (om_K ** 2)
    out["delta42_fK"] = abs(k4) * (om_K ** 2)

    # Exact perturbative crossover frequencies (Hz)
    out["f_break_B_Hz"] = (C_KM_S / (2.0 * math.pi)) / math.sqrt(abs(k4_B)) if abs(k4_B) > 1e-30 else float("inf")
    out["f_break_tot_Hz"] = (C_KM_S / (2.0 * math.pi)) / math.sqrt(abs(k4)) if abs(k4) > 1e-30 else float("inf")

    # Convergence status flag based on Step 3A audit
    out["b4_converged"] = (out.get("eos") != "APR")
    return out


def _setup_worker():
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["HT4_RSTART"] = "2e-3"
    if HERE not in sys.path:
        sys.path.insert(0, HERE)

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


def run_case_task(spec):
    _, _, CO4 = _setup_worker()
    tag = spec["tag"]
    ckpt_path = os.path.join(CKPT_DIR, f"{tag}.json")
    if os.path.exists(ckpt_path):
        with open(ckpt_path) as f:
            return enrich_o4_row(json.load(f))
    t0 = time.time()
    kwargs = dict(
        eos=spec["eos"], M=spec["M"], setn=spec.get("setn", "b1"),
        mode=spec["mode"], par=spec.get("par", 0.0),
        NR_resp=spec.get("NR_resp", 2000), rresp=spec.get("rresp", 200.0),
        verbose=False,
    )
    if "x" in spec:
        kwargs["x"] = float(spec["x"])
    res = CO4.solve_case(**kwargs)
    res["tag"] = tag
    res["group"] = spec["group"]
    res["elapsed_wall_s"] = time.time() - t0
    res = enrich_o4_row(res)
    os.makedirs(CKPT_DIR, exist_ok=True)
    tmp_path = ckpt_path + ".tmp"
    with open(tmp_path, "w") as f:
        json.dump(res, f, indent=2)
    os.replace(tmp_path, ckpt_path)
    return res


def write_csv(path, rows):
    cols = [
        "tag", "group", "eos", "M", "mode", "par", "R", "C", "I", "J3",
        "B2", "alpha2hat_2", "B4_smooth", "B4_delta_sc", "B4_delta_ae", "B4_delta", "B4",
        "k4_B_km2", "k4_J_km2", "k4_km2", "k4_B_SI_s2", "k4_SI_s2",
        "f_K_Hz", "k4_B_K", "k4_K", "f_break_B_Hz", "f_break_tot_Hz",
        "rho42_100Hz", "rho42_245Hz", "rho42_300Hz", "rho42_642Hz", "rho42_716Hz", "rho42_fK",
        "delta42_100Hz", "delta42_245Hz", "delta42_300Hz", "delta42_642Hz", "delta42_716Hz", "delta42_fK",
        "b4_converged", "dlam_a3", "dlam_b0", "dlam_b90",
    ]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            d = r.get("diag", {})
            row_out = {k: r.get(k, "") for k in cols}
            row_out["dlam_a3"] = d.get("dlam_a3", r.get("dlam_a3", float("nan")))
            row_out["dlam_b0"] = d.get("dlam_b0", r.get("dlam_b0", float("nan")))
            row_out["dlam_b90"] = d.get("dlam_b90", r.get("dlam_b90", float("nan")))
            w.writerow(row_out)


def main():
    n_workers = int(os.environ.get("BRANCH_A_WORKERS", "6"))
    os.makedirs(RESULTS_DIR, exist_ok=True)
    os.makedirs(CKPT_DIR, exist_ok=True)

    specs = []
    for e in NUCLEAR_9:
        nr = 3000 if e == "BSk25" else 2000
        specs.append(dict(tag=f"core_{e}_1.4", group="core_14", eos=e, M=1.4, mode="tal", par=0.0, NR_resp=nr))
    for e, M in [("SLy4", 1.27), ("SLy4", 1.8), ("BSk24", 2.0), ("DD2", 2.0)]:
        specs.append(dict(tag=f"mass_{e}_{M}", group="mass_dep", eos=e, M=M, mode="tal", par=0.0))
    for e in ["SLy_PP", "APR4_PP", "H4_PP", "MPA1_PP"]:
        specs.append(dict(tag=f"pp_{e}_1.4", group="pp_baseline", eos=e, M=1.4, mode="tal", par=0.0))
    specs.append(dict(tag="val_null_c14_0_SLy4_1.4", group="validation", eos="SLy4", M=1.4, setn="c14_0", mode="aether", par=0.0, x=0.0))
    specs.append(dict(tag="val_aether_SLy4_1.4", group="validation", eos="SLy4", M=1.4, setn="b1", mode="aether", par=0.0, x=0.0))
    specs.append(dict(tag="val_aether_SLy_PP_1.4", group="validation", eos="SLy_PP", M=1.4, setn="b1", mode="aether", par=0.0, x=0.0))
    specs.append(dict(tag="val_conv_NR1500_SLy4_1.4", group="validation", eos="SLy4", M=1.4, mode="tal", par=0.0, NR_resp=1500, rresp=200.0))
    specs.append(dict(tag="val_conv_NR2500_SLy4_1.4", group="validation", eos="SLy4", M=1.4, mode="tal", par=0.0, NR_resp=2500, rresp=200.0))
    specs.append(dict(tag="val_conv_r280_SLy4_1.4", group="validation", eos="SLy4", M=1.4, mode="tal", par=0.0, NR_resp=2000, rresp=280.0))
    for e in ["SLy4", "DD2", "SLy_PP"]:
        for ab in [10, 100, 227, 500, 1000, 3000, 10000]:
            specs.append(dict(tag=f"admix_{ab}_{e}_1.4", group="admix", eos=e, M=1.4, mode="admix", par=float(ab)))

    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        ordered = list(ex.map(run_case_task, specs))

    o4_main = [r for r in ordered if r["group"] in ("core_14", "mass_dep", "pp_baseline")]
    admix_rows = [r for r in ordered if r["group"] == "admix"]
    val_rows = [r for r in ordered if r["group"] == "validation"]

    with open(os.path.join(RESULTS_DIR, "branch_a_o4_nuclear.json"), "w") as f:
        json.dump(o4_main, f, indent=2)
    write_csv(os.path.join(RESULTS_DIR, "branch_a_o4_nuclear.csv"), o4_main)

    with open(os.path.join(RESULTS_DIR, "branch_a_admix_nuclear.json"), "w") as f:
        json.dump(admix_rows, f, indent=2)
    write_csv(os.path.join(RESULTS_DIR, "branch_a_admix_nuclear.csv"), admix_rows)

    with open(os.path.join(RESULTS_DIR, "branch_a_validation.json"), "w") as f:
        json.dump(val_rows, f, indent=2)

    by_tag = {r["tag"]: r for r in ordered}
    def pair_summary(sm_tag, pp_tag):
        s, p = by_tag[sm_tag], by_tag[pp_tag]
        return dict(
            smooth_eos=s["eos"], pp_eos=p["eos"], M=s["M"],
            R_smooth=s["R"], R_pp=p["R"],
            B2_smooth=s["B2"], B2_pp=p["B2"],
            B4_smooth_eos=s["B4"], B4_pp_smooth_part=p["B4_smooth"],
            B4_pp_delta_part=p["B4_delta"], B4_pp_total=p["B4"],
            k4_smooth_km2=s["k4_km2"], k4_pp_km2=p["k4_km2"],
            k4_smooth_K=s["k4_K"], k4_pp_K=p["k4_K"],
            f_break_B_smooth_Hz=s["f_break_B_Hz"], f_break_B_pp_Hz=p["f_break_B_Hz"],
            b4_converged_smooth=s["b4_converged"],
        )
    svp = [
        pair_summary("core_SLy4_1.4", "pp_SLy_PP_1.4"),
        pair_summary("core_APR_1.4", "pp_APR4_PP_1.4"),
    ]
    with open(os.path.join(RESULTS_DIR, "branch_a_smooth_vs_pp.json"), "w") as f:
        json.dump(svp, f, indent=2)
    print(f"Saved enriched Branch A v2 results ({len(o4_main)} main, {len(admix_rows)} admix, {len(val_rows)} val).")


if __name__ == "__main__":
    main()
