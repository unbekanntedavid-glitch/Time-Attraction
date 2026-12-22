#!/usr/bin/env python3
"""run_massive_gwdata.py — End-to-end real-data Bayesian audit of nonlinear
massive-scalar + c_13=0 EA TAL channels (F2A Massive DEF + EA, F1 Massive BD + EA)
against real public LVK / GWOSC data for GW170817, GW190425, and GW230529_181500.

Preserves:
  1. Per-event breakdown (GW170817, GW190425 low-spin & high-spin, GW230529_181500)
     with individual matched-filter SNRs, Delta ln L, Bayes factors, and 90%/95% CL bounds.
  2. Per-EOS breakdown (SLy4, BSk24, DD2, APR) with individual survival/exclusion regions,
     surviving (beta0, lambda_phi) points, and EOS spread alongside uniform EOS weighting.
  3. Explicit documentation of LVK posterior datasets, priors, importance-reweighting
     marginalization, Kish effective sample size N_eff, and low-spin vs. high-spin sensitivity.
  4. Off-source real-noise negative controls (O3a L1 & O4a L1) and real-noise software
     injection-recovery recovering both |Delta_alpha| and f_c.
"""
import gzip
import json
import math
import os
import sys
import tarfile
import time
from concurrent.futures import ProcessPoolExecutor
import h5py
import numpy as np

from pathlib import Path
CODE_DIR = Path(__file__).resolve().parent
PKG_ROOT = CODE_DIR.parent
BASE_DIR = str(PKG_ROOT / "results")
DATA_DIR = str(PKG_ROOT / "data" / "gwosc")

if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

from real_gw_massive_likelihood import (
    C_KM_S,
    T_SUN_S,
    compute_da2_profile_curve,
    load_all_three_events,
    load_gwosc_strain_segment,
    massive_dipole_unit_phase,
    profile_log_likelihood_event,
    taylorf2_phase_3p5pn,
)
from nonlinear_massive_tov import EOS_NAMES, find_m_max, solve_for_target_mass
from common_physics import get_eos_object
from family1_massive_scalar_ea import (
    check_superradiance_allowed,
    compute_gw_fisher_and_distinguishability,
    yukawa_screening_factor,
)
from joint_2d_massive_audit import _check_pulsars_massive, AU_KM, CASSINI_GAMMA_2SIG


PRIOR_AND_REWEIGHTING_SPEC = {
    "method": (
        "Importance-reweighting marginalization over real LVK GR mass posterior samples "
        "p(m_1, m_2 | d, GR). For each theory point (beta0 or alpha0^2, lambda_phi) and EOS, "
        "we map each posterior sample (m1_src, m2_src) to its exact nonlinear TOV scalar charges "
        "alpha_NS(m_1), alpha_NS(m_2) (setting alpha=0 for m > M_max(EOS) and alpha_1=0 for the "
        "GW230529 primary BH), compute the conservative same-sign dipole charge difference "
        "|Delta_alpha|_i = | |alpha_1| - |alpha_2| |, evaluate the real-strain profile log-likelihood "
        "Delta ln L_e(|Delta_alpha|_i^2; f_c(lambda_phi)), and compute the importance-weighted "
        "Bayes factor B_e = (1/N) sum_i exp(Delta ln L_e,i) together with the Kish effective "
        "sample size N_eff = (sum_i w_i)^2 / sum_i w_i^2 where w_i = exp(Delta ln L_e,i)."
    ),
    "dipole_likelihood_prior_for_per_event_BF": (
        "Uniform prior on (Delta_alpha)^2 in [0, da_max^2] for per-event model-independent "
        "ln B_massive_GR and 90%/95% CL upper bounds."
    ),
    "survival_threshold": "ln B_joint >= -2.3026 (Bayes odds B_joint >= 0.10, i.e., not excluded at 90% Bayes odds).",
    "datasets": {
        "GW170817_low_spin": {
            "file": "GW170817_low_spin_PhenomPNRT.dat.gz",
            "source": "LIGO-P1800061-v11 (Abbott et al. 2019 PRX 9, 011001)",
            "prior": "IMRPhenomPv2_NRTidal, low-spin |chi_{1,2}| <= 0.05, z = 0.0099",
        },
        "GW170817_high_spin": {
            "file": "GW170817_high_spin_PhenomPNRT.dat.gz",
            "source": "LIGO-P1800061-v11 (Abbott et al. 2019 PRX 9, 011001)",
            "prior": "IMRPhenomPv2_NRTidal, high-spin |chi_{1,2}| <= 0.89, z = 0.0099",
        },
        "GW190425_low_spin": {
            "file": "GW190425_P2000026_posterior_samples.h5",
            "group": "PhenomPNRT-LS",
            "source": "LIGO-P2000026-v2 (Abbott et al. 2020 ApJL 892, L3)",
            "prior": "IMRPhenomPv2_NRTidal, low-spin |chi_{1,2}| <= 0.05",
        },
        "GW190425_high_spin": {
            "file": "GW190425_P2000026_posterior_samples.h5",
            "group": "PhenomPNRT-HS",
            "source": "LIGO-P2000026-v2 (Abbott et al. 2020 ApJL 892, L3)",
            "prior": "IMRPhenomPv2_NRTidal, high-spin |chi_{1,2}| <= 0.89",
        },
        "GW230529_low_spin": {
            "file": "GW230529_posterior_samples.h5",
            "group": "Combined_PHM_lowSecondarySpin",
            "source": "LVK O4a Zenodo 10.5281/zenodo.10845779 (Abac et al. 2024 ApJL 970, L34)",
            "prior": "Combined IMRPhenomXPHM + SEOBNRv5PHM, low secondary spin |chi_2| <= 0.05",
        },
        "GW230529_high_spin": {
            "file": "GW230529_posterior_samples.h5",
            "group": "Combined_PHM_highSpin",
            "source": "LVK O4a Zenodo 10.5281/zenodo.10845779 (Abac et al. 2024 ApJL 970, L34)",
            "prior": "Combined IMRPhenomXPHM + SEOBNRv5PHM, high spin |chi_{1,2}| <= 0.99",
        },
    },
}


def load_real_lvk_posteriors(n_sub: int = 2000, seed: int = 20261221) -> dict:
    rng = np.random.default_rng(seed)
    out = {}

    z17 = 0.0099
    for label, fname in [
        ("GW170817_low_spin", "GW170817_low_spin_PhenomPNRT.dat.gz"),
        ("GW170817_high_spin", "GW170817_high_spin_PhenomPNRT.dat.gz"),
    ]:
        with gzip.open(os.path.join(DATA_DIR, fname), "rt") as f:
            hdr = f.readline().strip().split()
            arr = np.loadtxt(f)
        i1 = hdr.index("m1_detector_frame_Msun")
        i2 = hdr.index("m2_detector_frame_Msun")
        m1_s = arr[:, i1] / (1.0 + z17)
        m2_s = arr[:, i2] / (1.0 + z17)
        idx = rng.choice(len(m1_s), size=min(n_sub, len(m1_s)), replace=False)
        out[label] = {"m1_src": m1_s[idx], "m2_src": m2_s[idx], "n_total": int(len(m1_s))}

    with h5py.File(os.path.join(DATA_DIR, "GW190425_P2000026_posterior_samples.h5"), "r") as f:
        for label, grp in [
            ("GW190425_low_spin", "PhenomPNRT-LS"),
            ("GW190425_high_spin", "PhenomPNRT-HS"),
        ]:
            ps = f[grp]["posterior_samples"]
            m1_s = np.asarray(ps["mass_1_source"], dtype=float)
            m2_s = np.asarray(ps["mass_2_source"], dtype=float)
            idx = rng.choice(len(m1_s), size=min(n_sub, len(m1_s)), replace=False)
            out[label] = {"m1_src": m1_s[idx], "m2_src": m2_s[idx], "n_total": int(len(m1_s))}

    with h5py.File(os.path.join(DATA_DIR, "GW230529_posterior_samples.h5"), "r") as f:
        for label, grp in [
            ("GW230529_low_spin", "Combined_PHM_lowSecondarySpin"),
            ("GW230529_high_spin", "Combined_PHM_highSpin"),
        ]:
            ps = f[grp]["posterior_samples"]
            m1_s = np.asarray(ps["mass_1_source"], dtype=float)
            m2_s = np.asarray(ps["mass_2_source"], dtype=float)
            idx = rng.choice(len(m1_s), size=min(n_sub, len(m1_s)), replace=False)
            out[label] = {"m1_src": m1_s[idx], "m2_src": m2_s[idx], "n_total": int(len(m1_s))}

    with tarfile.open(os.path.join(DATA_DIR, "GW170817_TGR_phenompnrt.tar.gz"), "r:gz") as tf:
        f = tf.extractfile("phenompnrt_dchiminus2.dat")
        hdr = f.readline().decode().strip().split()
        arr = np.loadtxt(f)
    dchi = arr[:, hdr.index("dchiminus2")]
    neg_dchi = -dchi[dchi <= 0.0]
    da2_90_onesided = (168.0 / 5.0) * float(np.percentile(neg_dchi, 90.0)) if len(neg_dchi) > 10 else float("nan")
    da2_90_abs = (168.0 / 5.0) * float(np.percentile(np.abs(dchi), 90.0))
    out["GW170817_TGR_ref"] = {
        "n_samples": int(len(dchi)),
        "dchiminus2_median": float(np.median(dchi)),
        "dchiminus2_5pct": float(np.percentile(dchi, 5.0)),
        "dchiminus2_95pct": float(np.percentile(dchi, 95.0)),
        "dchiminus2_abs_90pct": float(np.percentile(np.abs(dchi), 90.0)),
        "da_90_from_abs": math.sqrt(da2_90_abs),
        "da_90_onesided_physical": math.sqrt(da2_90_onesided),
    }
    return out


FC_SCAN_HZ = [0.0, 5.0, 10.0, 15.0, 19.0854, 23.62, 35.0, 50.0, 80.0, 120.0, 200.0, 350.0]


def _scan_one_event_fc(args):
    ev_name, f_c = args
    evts = load_all_three_events()
    ed = evts[ev_name]
    gr_fit = profile_log_likelihood_event(ed["detectors"], ed["init"], 0.0, 0.0, maxiter=200, thorough=True)
    if f_c <= 35.0:
        da_grid = np.array([0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.065, 0.08, 0.10, 0.13, 0.16, 0.20, 0.25, 0.32])
    elif f_c <= 120.0:
        da_grid = np.array([0.0, 0.02, 0.04, 0.06, 0.09, 0.12, 0.16, 0.22, 0.30, 0.40, 0.55])
    else:
        da_grid = np.array([0.0, 0.05, 0.10, 0.16, 0.24, 0.35, 0.50, 0.70, 1.00])
    curve = compute_da2_profile_curve(
        ed["detectors"], gr_fit, ed["init"], f_c_hz=f_c, da_grid=da_grid, maxiter=110,
    )
    return ev_name, f_c, gr_fit, curve


def run_real_strain_likelihood_scans() -> dict:
    jobs = [(ev, fc) for ev in ("GW170817", "GW190425", "GW230529_181500") for fc in FC_SCAN_HZ]
    results = {"gr_lockon": {}, "curves": {ev: {} for ev in ("GW170817", "GW190425", "GW230529_181500")}}
    with ProcessPoolExecutor(max_workers=6) as ex:
        for ev_name, f_c, gr_fit, curve in ex.map(_scan_one_event_fc, jobs):
            if ev_name not in results["gr_lockon"]:
                results["gr_lockon"][ev_name] = gr_fit
            results["curves"][ev_name][f"{f_c:.4f}"] = curve
    return results


BETA_GRID_F2A = [-4.70, -4.60, -4.55, -4.50, -4.45, -4.40, -4.35, -4.30, -4.25]
LAM_GRID_EVAL = [4040.0, 5000.0, 6362.0, 9543.0, 19085.0, 1909.0]
FC_FOR_LAM = {
    4040.0: "23.6200",
    5000.0: "19.0854",
    6362.0: "15.0000",
    9543.0: "10.0000",
    19085.0: "5.0000",
    1909.0: "50.0000",
}


def _solve_f2a_eos_beta_curve(args):
    eos, b0, lam_km = args
    eos_obj = get_eos_object(eos)
    m_gr_max = find_m_max(eos_obj, "DEF", 0.0, lam_km)["M_ADM_msun"]
    m_top = min(m_gr_max - 0.02, 2.38)
    m_grid = np.linspace(1.10, m_top, 17)
    alphas = []
    for m in m_grid:
        s = solve_for_target_mass(eos_obj, float(m), "DEF", b0, lam_km)
        alphas.append(float(abs(s["alpha_NS"])))
    return eos, b0, lam_km, m_gr_max, m_grid.tolist(), alphas


def precompute_f2a_tov_curves() -> dict:
    jobs = [(eos, b0, 5000.0) for eos in EOS_NAMES for b0 in BETA_GRID_F2A]
    jobs += [(eos, b0, lam) for eos in EOS_NAMES for b0 in (-4.55, -4.45, -4.40) for lam in (4040.0, 19085.0)]
    out = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        for eos, b0, lam_km, m_max, mg, al in ex.map(_solve_f2a_eos_beta_curve, jobs):
            out.setdefault(eos, {}).setdefault(f"{lam_km:.0f}", {})[f"{b0:.2f}"] = {
                "m_max_gr": m_max,
                "m_grid": mg,
                "abs_alpha_grid": al,
            }
    return out


def interp_alpha(curve_dict: dict, m_arr: np.ndarray) -> np.ndarray:
    mg = np.asarray(curve_dict["m_grid"], dtype=float)
    ag = np.asarray(curve_dict["abs_alpha_grid"], dtype=float)
    m_max = float(curve_dict["m_max_gr"])
    res = np.interp(m_arr, mg, ag, left=0.0, right=0.0)
    res = np.where(m_arr > m_max, 0.0, res)
    return res


def eval_dlogL_from_curve(like_curve: dict, da2_arr: np.ndarray) -> np.ndarray:
    da2_g = np.asarray(like_curve["da2_grid"], dtype=float)
    dl_g = np.asarray(like_curve["dlogL_grid"], dtype=float)
    dl = np.interp(da2_arr, da2_g, dl_g)
    if len(da2_g) >= 2:
        slope = (dl_g[-1] - dl_g[-2]) / max(da2_g[-1] - da2_g[-2], 1e-12)
        slope = min(slope, -1.0)
        over = da2_arr > da2_g[-1]
        if np.any(over):
            dl[over] = dl_g[-1] + slope * (da2_arr[over] - da2_g[-1])
    return dl


def importance_summary(dl: np.ndarray) -> tuple:
    """Return (lnB, n_eff, eff_frac) from log-likelihood ratios dl."""
    dl_m = float(np.max(dl))
    w = np.exp(np.clip(dl - dl_m, -700.0, 0.0))
    s1 = float(np.sum(w))
    s2 = float(np.sum(w * w))
    n = len(dl)
    lnB = dl_m + math.log(max(s1 / n, 1e-300))
    n_eff = (s1 * s1) / s2 if s2 > 0.0 else 0.0
    return lnB, n_eff, n_eff / n


def marginalize_f2a_over_real_posteriors(tov_curves: dict, strain_scans: dict, posteriors: dict) -> dict:
    rows = []
    for b0 in BETA_GRID_F2A:
        bkey = f"{b0:.2f}"
        for lam_km in LAM_GRID_EVAL:
            fckey = FC_FOR_LAM[lam_km]
            f_c = float(fckey)
            sr = check_superradiance_allowed(lam_km)

            per_eos = {}
            for eos in EOS_NAMES:
                lkey = f"{lam_km:.0f}"
                if lkey in tov_curves[eos] and bkey in tov_curves[eos][lkey]:
                    c_eos = tov_curves[eos][lkey][bkey]
                else:
                    c_eos = tov_curves[eos]["5000"][bkey]

                def alpha_fn(m, _c=c_eos):
                    return float(interp_alpha(_c, np.array([m]))[0])
                pulsars = _check_pulsars_massive(lam_km, alpha_fn)

                a140 = alpha_fn(1.40)
                a174 = alpha_fn(1.74)
                a180 = alpha_fn(1.80)
                a190 = alpha_fn(1.90)
                a200 = alpha_fn(2.00)

                spin_res = {}
                for spin_mode in ("low_spin", "high_spin"):
                    lnB_ev = {}
                    neff_ev = {}
                    frac_scalarized = {}
                    med_da = {}
                    for ev_short, ev_full in [
                        ("GW170817", "GW170817"),
                        ("GW190425", "GW190425"),
                        ("GW230529", "GW230529_181500"),
                    ]:
                        p = posteriors[f"{ev_short}_{spin_mode}"]
                        a1 = interp_alpha(c_eos, p["m1_src"])
                        a2 = interp_alpha(c_eos, p["m2_src"])
                        if ev_short == "GW230529":
                            a1 = np.zeros_like(a1)
                        da = np.abs(a1 - a2)
                        dl = eval_dlogL_from_curve(strain_scans["curves"][ev_full][fckey], da ** 2)
                        lnB, n_eff, _ = importance_summary(dl)
                        lnB_ev[ev_short] = lnB
                        neff_ev[ev_short] = round(n_eff, 1)
                        frac_scalarized[ev_short] = float(np.mean(da > 1e-3))
                        med_da[ev_short] = float(np.median(da))

                    lnB_joint = lnB_ev["GW170817"] + lnB_ev["GW190425"] + lnB_ev["GW230529"]
                    gw_pass = bool(lnB_joint >= -2.3026)
                    spin_res[spin_mode] = {
                        "lnB_GW170817": lnB_ev["GW170817"],
                        "lnB_GW190425": lnB_ev["GW190425"],
                        "lnB_GW230529": lnB_ev["GW230529"],
                        "lnB_joint": lnB_joint,
                        "N_eff": neff_ev,
                        "frac_scalarized": frac_scalarized,
                        "median_da": med_da,
                        "gw_pass_90": gw_pass,
                        "joint_pass": bool(sr["allowed"] and pulsars["all_pass"] and gw_pass),
                    }

                per_eos[eos] = {
                    "m_max_gr": float(c_eos["m_max_gr"]),
                    "pulsars_pass": pulsars["all_pass"],
                    "abs_alpha_1p40": a140,
                    "abs_alpha_1p74": a174,
                    "abs_alpha_1p80": a180,
                    "abs_alpha_1p90": a190,
                    "abs_alpha_2p00": a200,
                    "low_spin": spin_res["low_spin"],
                    "high_spin": spin_res["high_spin"],
                }

            eos_avg = {}
            for spin_mode in ("low_spin", "high_spin"):
                lnBs = [per_eos[e][spin_mode]["lnB_joint"] for e in EOS_NAMES]
                m_lnB = max(lnBs)
                lnB_u = m_lnB + math.log(float(np.mean([math.exp(max(x - m_lnB, -700.0)) for x in lnBs])))
                n_eos_pass = sum(1 for e in EOS_NAMES if per_eos[e][spin_mode]["joint_pass"])
                eos_avg[spin_mode] = {
                    "lnB_uniform_EOS": lnB_u,
                    "lnB_min_EOS": float(min(lnBs)),
                    "lnB_max_EOS": float(max(lnBs)),
                    "n_eos_joint_pass": n_eos_pass,
                    "passing_eos_list": [e for e in EOS_NAMES if per_eos[e][spin_mode]["joint_pass"]],
                    "n_eos_sig_1p80": sum(1 for e in EOS_NAMES if per_eos[e]["abs_alpha_1p80"] > 1e-3),
                    "n_eos_sig_1p90": sum(1 for e in EOS_NAMES if per_eos[e]["abs_alpha_1p90"] > 1e-3),
                    "n_eos_sig_2p00": sum(1 for e in EOS_NAMES if per_eos[e]["abs_alpha_2p00"] > 1e-3),
                }

            rows.append({
                "beta0": b0,
                "lambda_phi_km": lam_km,
                "f_c_hz": f_c,
                "sr_allowed": sr["allowed"],
                "sr_max_efolds": sr["max_efolds"],
                "per_eos": per_eos,
                "eos_avg": eos_avg,
            })

    # Per-EOS summary of surviving (beta0, lambda_phi) points with nonzero high-mass signal
    per_eos_summary = {}
    for eos in EOS_NAMES:
        surv_ls = [
            {"beta0": r["beta0"], "lambda_phi_km": r["lambda_phi_km"], "alpha_1p80": r["per_eos"][eos]["abs_alpha_1p80"],
             "alpha_1p90": r["per_eos"][eos]["abs_alpha_1p90"], "alpha_2p00": r["per_eos"][eos]["abs_alpha_2p00"],
             "lnB_joint": r["per_eos"][eos]["low_spin"]["lnB_joint"]}
            for r in rows if r["per_eos"][eos]["low_spin"]["joint_pass"] and r["per_eos"][eos]["abs_alpha_2p00"] > 1e-3
        ]
        surv_hs = [
            {"beta0": r["beta0"], "lambda_phi_km": r["lambda_phi_km"], "alpha_1p80": r["per_eos"][eos]["abs_alpha_1p80"],
             "alpha_1p90": r["per_eos"][eos]["abs_alpha_1p90"], "alpha_2p00": r["per_eos"][eos]["abs_alpha_2p00"],
             "lnB_joint": r["per_eos"][eos]["high_spin"]["lnB_joint"]}
            for r in rows if r["per_eos"][eos]["high_spin"]["joint_pass"] and r["per_eos"][eos]["abs_alpha_2p00"] > 1e-3
        ]
        per_eos_summary[eos] = {
            "n_surviving_with_2p0_signal_low_spin": len(surv_ls),
            "n_surviving_with_2p0_signal_high_spin": len(surv_hs),
            "surviving_low_spin": surv_ls,
            "surviving_high_spin": surv_hs,
        }

    return {"f2a_real_data_grid": rows, "per_eos_summary": per_eos_summary}


def marginalize_f1_over_real_posteriors(strain_scans: dict, posteriors: dict) -> dict:
    a0sq_grid = [1.0e-5, 1.0e-4, 5.0e-4, 1.0e-3, 2.0e-3, 5.0e-3, 1.0e-2]
    rows = []
    for a0sq in a0sq_grid:
        a0 = math.sqrt(a0sq)
        for lam_km in LAM_GRID_EVAL:
            fckey = FC_FOR_LAM[lam_km]
            f_c = float(fckey)
            sr = check_superradiance_allowed(lam_km)
            y_au = yukawa_screening_factor(AU_KM, lam_km)
            gamma_dev = (2.0 * a0sq / (1.0 + a0sq)) * y_au
            cassini_pass = bool(gamma_dev <= CASSINI_GAMMA_2SIG)

            def alpha_bd(m_arr):
                s = np.clip(0.115 * m_arr + 0.003, 0.05, 0.35)
                a = a0 * (1.0 - 2.0 * s)
                return np.where(m_arr > 2.20, 0.0, a)

            pulsars = _check_pulsars_massive(lam_km, lambda m: float(alpha_bd(np.array([m]))[0]))

            spin_res = {}
            for spin_mode in ("low_spin", "high_spin"):
                lnB_ev = {}
                neff_ev = {}
                for ev_short, ev_full in [
                    ("GW170817", "GW170817"),
                    ("GW190425", "GW190425"),
                    ("GW230529", "GW230529_181500"),
                ]:
                    p = posteriors[f"{ev_short}_{spin_mode}"]
                    a1 = alpha_bd(p["m1_src"])
                    a2 = alpha_bd(p["m2_src"])
                    if ev_short == "GW230529":
                        a1 = np.zeros_like(a1)
                    da = np.abs(a1 - a2)
                    dl = eval_dlogL_from_curve(strain_scans["curves"][ev_full][fckey], da ** 2)
                    lnB, n_eff, _ = importance_summary(dl)
                    lnB_ev[ev_short] = lnB
                    neff_ev[ev_short] = round(n_eff, 1)
                lnB_joint = lnB_ev["GW170817"] + lnB_ev["GW190425"] + lnB_ev["GW230529"]
                gw_pass = bool(lnB_joint >= -2.3026)
                spin_res[spin_mode] = {
                    "lnB_GW170817": lnB_ev["GW170817"],
                    "lnB_GW190425": lnB_ev["GW190425"],
                    "lnB_GW230529": lnB_ev["GW230529"],
                    "lnB_joint": lnB_joint,
                    "N_eff": neff_ev,
                    "gw_pass_90": gw_pass,
                    "joint_pass": bool(sr["allowed"] and cassini_pass and pulsars["all_pass"] and gw_pass),
                }

            rows.append({
                "alpha0_sq": a0sq,
                "lambda_phi_km": lam_km,
                "f_c_hz": f_c,
                "sr_allowed": sr["allowed"],
                "cassini_pass": cassini_pass,
                "pulsars_pass": pulsars["all_pass"],
                "low_spin": spin_res["low_spin"],
                "high_spin": spin_res["high_spin"],
            })
    return {"f1_real_data_grid": rows}


def run_negative_and_injection_controls() -> dict:
    # A1. Off-source real O3a L1 noise control (GW190425 file, shifted -500 s)
    off_o3a = load_gwosc_strain_segment(
        os.path.join(DATA_DIR, "L-L1_GWOSC_O3a_4KHZ_R1-1240211456-4096.hdf5"),
        t_center=1240215503.01 - 500.0, duration_s=64.0, post_merger_s=4.0,
        psd_offset_s=-1300.0, psd_duration_s=1024.0,
        f_low=20.0, f_high=1024.0,
    )
    init_o3a = {
        "mc_det": 1.4868, "eta": 0.248, "chi_eff": 0.015, "lambda_tilde": 100.0,
        "mc_span": 0.010, "eta_bounds": (0.18, 0.25), "chi_bounds": (-0.25, 0.35),
    }
    off_o3a_gr = profile_log_likelihood_event([off_o3a], init_o3a, 0.0, 0.0, maxiter=180, thorough=True)
    off_o3a_curve = compute_da2_profile_curve(
        [off_o3a], off_o3a_gr, init_o3a, f_c_hz=19.0854,
        da_grid=np.array([0.0, 0.05, 0.10, 0.15, 0.20, 0.30]), maxiter=50,
    )

    # A2. Off-source real O4a L1 noise control (GW230529 file, shifted -500 s)
    off_o4a = load_gwosc_strain_segment(
        os.path.join(DATA_DIR, "L-L1_GWOSC_O4a_4KHZ_R1-1369415680-4096.hdf5"),
        t_center=1369419318.745 - 500.0, duration_s=64.0, post_merger_s=4.0,
        psd_offset_s=-1300.0, psd_duration_s=1024.0,
        f_low=20.0, f_high=1024.0,
    )
    init_o4a = {
        "mc_det": 2.0260, "eta": 0.202, "chi_eff": -0.10, "lambda_tilde": 0.0,
        "mc_span": 0.015, "eta_bounds": (0.14, 0.25), "chi_bounds": (-0.45, 0.25),
    }
    off_o4a_gr = profile_log_likelihood_event([off_o4a], init_o4a, 0.0, 0.0, maxiter=180, thorough=True)
    off_o4a_curve = compute_da2_profile_curve(
        [off_o4a], off_o4a_gr, init_o4a, f_c_hz=19.0854,
        da_grid=np.array([0.0, 0.05, 0.10, 0.15, 0.20, 0.30]), maxiter=50,
    )

    # B. Real-noise software injection-recovery (Delta_alpha = 0.15, f_c = 19.0854 Hz, optimal SNR = 20)
    #    Recover BOTH |Delta_alpha| AND f_c!
    inj_det = dict(off_o3a)
    inj_det["d_tilde"] = off_o3a["d_tilde"].copy()
    freqs = inj_det["freqs"]
    band = inj_det["band"]
    f_b = freqs[band]
    psd_b = inj_det["psd"][band]
    df = inj_det["df"]

    mc_true, eta_true, chi_true = 1.4868, 0.248, 0.015
    da_true, fc_true = 0.15, 19.0854
    M_det = mc_true * (eta_true ** (-0.6))
    f_isco = 1.0 / (6.0 ** 1.5 * math.pi * M_det * T_SUN_S)
    m_i = f_b <= f_isco
    f_use = f_b[m_i]
    amp = f_use ** (-7.0 / 6.0)
    psi_inj = (
        taylorf2_phase_3p5pn(f_use, mc_true, eta_true, chi_true, lambda_tilde=100.0)
        + (da_true ** 2) * massive_dipole_unit_phase(f_use, mc_true, eta_true, fc_true)
        + 2.0 * math.pi * f_use * inj_det["t_center_rel"]
    )
    sigma = math.sqrt(4.0 * df * float(np.sum((amp ** 2) / psd_b[m_i])))
    snr_inj_target = 20.0
    h_inj = (snr_inj_target / sigma) * amp * np.exp(-1j * psi_inj)
    idx_band = np.where(band)[0][m_i]
    inj_det["d_tilde"][idx_band] += h_inj

    inj_gr = profile_log_likelihood_event([inj_det], init_o3a, 0.0, 0.0, maxiter=180, thorough=True)
    da_grid_inj = np.array([0.0, 0.05, 0.09, 0.12, 0.14, 0.15, 0.16, 0.18, 0.21, 0.25])
    inj_curve = compute_da2_profile_curve(
        [inj_det], inj_gr, init_o3a, f_c_hz=fc_true, da_grid=da_grid_inj, maxiter=70,
    )
    best_idx = int(np.argmax(inj_curve["dlogL_grid"]))
    da_recovered = float(da_grid_inj[best_idx])

    # Also scan f_c at fixed da_recovered to confirm cutoff-frequency recovery
    fc_scan_inj = [0.0, 10.0, 15.0, 19.0854, 25.0, 35.0, 50.0]
    fc_dlogL = {}
    for fc_try in fc_scan_inj:
        fit_fc = profile_log_likelihood_event([inj_det], init_o3a, da_recovered ** 2, fc_try, maxiter=70)
        fc_dlogL[f"{fc_try:.2f}"] = float(fit_fc["logL"] - inj_gr["logL"])
    fc_best_key = max(fc_dlogL, key=lambda k: fc_dlogL[k])
    fc_recovered = float(fc_best_key)

    return {
        "off_source_O3a_L1": {
            "gps_center": 1240215503.01 - 500.0,
            "gr_snr": off_o3a_gr["network_snr"],
            "max_dlogL": off_o3a_curve["max_dlogL"],
            "ln_B_massive_GR": off_o3a_curve["ln_B_massive_GR"],
            "no_false_detection": bool(off_o3a_gr["network_snr"] < 6.5 and off_o3a_curve["ln_B_massive_GR"] < 2.0),
        },
        "off_source_O4a_L1": {
            "gps_center": 1369419318.745 - 500.0,
            "gr_snr": off_o4a_gr["network_snr"],
            "max_dlogL": off_o4a_curve["max_dlogL"],
            "ln_B_massive_GR": off_o4a_curve["ln_B_massive_GR"],
            "no_false_detection": bool(off_o4a_gr["network_snr"] < 6.5 and off_o4a_curve["ln_B_massive_GR"] < 2.0),
        },
        "real_noise_injection_recovery": {
            "da_injected": da_true,
            "f_c_injected_hz": fc_true,
            "target_snr": snr_inj_target,
            "gr_only_snr": inj_gr["network_snr"],
            "da_recovered": da_recovered,
            "f_c_recovered_hz": fc_recovered,
            "fc_profile_dlogL": fc_dlogL,
            "max_dlogL_over_GR": inj_curve["max_dlogL"],
            "ln_B_massive_GR": inj_curve["ln_B_massive_GR"],
            "recovery_pass": bool(
                abs(da_recovered - da_true) <= 0.03
                and abs(fc_recovered - fc_true) <= 6.5
                and inj_curve["ln_B_massive_GR"] > 5.0
            ),
        },
    }


def compute_surviving_forecasts(f2a_res: dict, f1_res: dict) -> dict:
    forecasts = {"F2A_surviving": {}, "F1_surviving": {}}
    for row in f2a_res["f2a_real_data_grid"]:
        if row["lambda_phi_km"] == 5000.0 and row["beta0"] in (-4.55, -4.45, -4.40, -4.35, -4.30):
            bkey = f"beta0_{row['beta0']:.2f}_lam5000"
            a18 = {e: row["per_eos"][e]["abs_alpha_1p80"] for e in EOS_NAMES}
            a19 = {e: row["per_eos"][e]["abs_alpha_1p90"] for e in EOS_NAMES}
            a20 = {e: row["per_eos"][e]["abs_alpha_2p00"] for e in EOS_NAMES}
            mean_a20 = float(np.mean(list(a20.values())))
            entry = {
                "beta0": row["beta0"],
                "lambda_phi_km": 5000.0,
                "n_eos_pass_low_spin": row["eos_avg"]["low_spin"]["n_eos_joint_pass"],
                "n_eos_pass_high_spin": row["eos_avg"]["high_spin"]["n_eos_joint_pass"],
                "passing_eos_low_spin": row["eos_avg"]["low_spin"]["passing_eos_list"],
                "passing_eos_high_spin": row["eos_avg"]["high_spin"]["passing_eos_list"],
                "lnB_uniform_low_spin": row["eos_avg"]["low_spin"]["lnB_uniform_EOS"],
                "lnB_uniform_high_spin": row["eos_avg"]["high_spin"]["lnB_uniform_EOS"],
                "per_eos_alpha_1p80": a18,
                "per_eos_alpha_1p90": a19,
                "per_eos_alpha_2p00": a20,
                "mean_abs_alpha_2p00": mean_a20,
                "detectors": {},
            }
            if mean_a20 > 1e-4:
                for label, det, m1, m2, dL, da in [
                    ("aLIGO_Aplus_BHNS_6p0_2p0_300Mpc", "aLIGO_Aplus", 6.0, 2.0, 300.0, mean_a20),
                    ("ET_D_BHNS_6p0_2p0_300Mpc", "ET_D", 6.0, 2.0, 300.0, mean_a20),
                    ("CE2_40km_BHNS_6p0_2p0_300Mpc", "CE2_40km", 6.0, 2.0, 300.0, mean_a20),
                ]:
                    r = compute_gw_fisher_and_distinguishability(
                        detector=det, m1_msun=m1, m2_msun=m2, dL_Mpc=dL,
                        alpha0_sq=da ** 2, lambda_phi_km=5000.0, s_ns=0.0,
                    )
                    entry["detectors"][label] = {
                        "gr_snr": r["snr_gr"],
                        "marg_snr": r["snr_alpha0sq_marg"],
                        "gate3_profiled_snr": r["snr_dist_vs_massless"],
                    }
            forecasts["F2A_surviving"][bkey] = entry

    for row in f1_res["f1_real_data_grid"]:
        if row["lambda_phi_km"] == 5000.0 and row["alpha0_sq"] in (1.0e-4, 5.0e-4, 1.0e-3, 2.0e-3):
            akey = f"a0sq_{row['alpha0_sq']:.0e}_lam5000"
            a0sq = row["alpha0_sq"]
            det_res = {}
            for label, det, m1, m2, dL, is_lisa, lam_use in [
                ("aLIGO_Aplus_BHNS_3p6_1p4_200Mpc", "aLIGO_Aplus", 3.6, 1.4, 200.0, False, 5000.0),
                ("ET_D_BHNS_3p6_1p4_200Mpc", "ET_D", 3.6, 1.4, 200.0, False, 5000.0),
                ("CE2_40km_BHNS_3p6_1p4_200Mpc", "CE2_40km", 3.6, 1.4, 200.0, False, 5000.0),
                ("LISA_IMBH_NS_1000_1p4_100Mpc_lam5e6", "LISA", 1000.0, 1.4, 100.0, True, 5.0e6),
            ]:
                r = compute_gw_fisher_and_distinguishability(
                    detector=det, m1_msun=m1, m2_msun=m2, dL_Mpc=dL,
                    alpha0_sq=a0sq, lambda_phi_km=lam_use, s_ns=0.164, is_lisa=is_lisa,
                )
                det_res[label] = {
                    "gr_snr": r["snr_gr"],
                    "marg_snr": r["snr_alpha0sq_marg"],
                    "gate3_profiled_snr": r["snr_dist_vs_massless"],
                }
            forecasts["F1_surviving"][akey] = {
                "alpha0_sq": a0sq,
                "lambda_phi_km": 5000.0,
                "low_spin_pass": row["low_spin"]["joint_pass"],
                "high_spin_pass": row["high_spin"]["joint_pass"],
                "lnB_low_spin": row["low_spin"]["lnB_joint"],
                "lnB_high_spin": row["high_spin"]["lnB_joint"],
                "detectors": det_res,
            }
    return forecasts


def write_report(summary: dict) -> None:
    lines = []
    lines.append("# Real LVK / GWOSC Observational Test of Massive-Scalar + EA TAL Channels")
    lines.append("")
    lines.append("Pure research audit on real public LIGO-Virgo-KAGRA (OSDF GWOSC / LIGO DCC) data for **GW170817**, **GW190425**, and **GW230529_181500**.")
    lines.append("")
    lines.append("## 1. Per-Event Real-Strain Lock-On, Likelihood, Bayes Factors & 90%/95% CL Bounds")
    lines.append("| Event | Detectors | GR SNR | Best-fit Mc_det | eta | chi_eff | |da|_90% (f_c=0) | |da|_90% (19.1 Hz) | |da|_95% (19.1 Hz) | max Delta ln L (19.1 Hz) | ln B_massive_GR (19.1 Hz) |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for ev, fit in summary["strain_scans"]["gr_lockon"].items():
        dets = "H1+L1" if ev == "GW170817" else "L1"
        c0 = summary["strain_scans"]["curves"][ev]["0.0000"]
        c19 = summary["strain_scans"]["curves"][ev]["19.0854"]
        lines.append(
            f"| {ev} | {dets} | {fit['network_snr']:.2f} | {fit['mc_det']:.5f} | {fit['eta']:.4f} | {fit['chi_eff']:.4f} "
            f"| {c0['da_90_cl']:.4f} | {c19['da_90_cl']:.4f} | {c19['da_95_cl']:.4f} | {c19['max_dlogL']:.3f} | {c19['ln_B_massive_GR']:.3f} |"
        )

    lines.append("")
    lines.append("### Full f_c Scan (90% CL Upper Bounds on |Delta_alpha|)")
    lines.append("| f_c [Hz] | lambda_phi [km] | SR allowed? | GW170817 90% CL | GW190425 90% CL | GW230529 90% CL |")
    lines.append("|---:|---:|:---:|---:|---:|---:|")
    for fc in FC_SCAN_HZ:
        k = f"{fc:.4f}"
        lam = C_KM_S / (math.pi * fc) if fc > 0 else float("inf")
        sr_str = "YES" if (fc == 0 or check_superradiance_allowed(lam)["allowed"]) else "NO (SR)"
        c17 = summary["strain_scans"]["curves"]["GW170817"][k]
        c19 = summary["strain_scans"]["curves"]["GW190425"][k]
        c23 = summary["strain_scans"]["curves"]["GW230529_181500"][k]
        lam_s = "inf" if fc == 0 else f"{lam:.0f}"
        lines.append(f"| {fc:.2f} | {lam_s} | {sr_str} | {c17['da_90_cl']:.4f} | {c19['da_90_cl']:.4f} | {c23['da_90_cl']:.4f} |")

    tgr = summary["posteriors_meta"]["GW170817_TGR_ref"]
    c17_0 = summary["strain_scans"]["curves"]["GW170817"]["0.0000"]["da_90_cl"]
    lines.append("")
    lines.append(
        f"Massless-limit cross-check: official LVK GW170817 TGR (phenompnrt_dchiminus2.dat, N={tgr['n_samples']}) "
        f"gives |Delta_alpha|_90% = {tgr['da_90_from_abs']:.4f} (one-sided physical: {tgr['da_90_onesided_physical']:.4f}) "
        f"vs. our real-strain f_c = 0 bound {c17_0:.4f}."
    )

    lines.append("")
    lines.append("## 2. Per-EOS Breakdown of F2A (Massive DEF + EA) at lambda_phi = 5000 km (f_c = 19.09 Hz)")
    lines.append("| beta0 | EOS | |alpha(1.40)| | |alpha(1.80)| | |alpha(2.00)| | lnB_17 (LS) | lnB_19 (LS) | lnB_23 (LS) | lnB_joint (LS) | N_eff_19 (LS) | Pass LS? | lnB_joint (HS) | Pass HS? |")
    lines.append("|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|:---:|")
    for row in summary["f2a_marginalized"]["f2a_real_data_grid"]:
        if row["lambda_phi_km"] == 5000.0:
            for eos in EOS_NAMES:
                pe = row["per_eos"][eos]
                ls = pe["low_spin"]
                hs = pe["high_spin"]
                lines.append(
                    f"| {row['beta0']:.2f} | {eos} | {pe['abs_alpha_1p40']:.4f} | {pe['abs_alpha_1p80']:.4f} | {pe['abs_alpha_2p00']:.4f} "
                    f"| {ls['lnB_GW170817']:.2f} | {ls['lnB_GW190425']:.2f} | {ls['lnB_GW230529']:.2f} | {ls['lnB_joint']:.2f} "
                    f"| {ls['N_eff']['GW190425']:.0f} | {'YES' if ls['joint_pass'] else 'NO'} "
                    f"| {hs['lnB_joint']:.2f} | {'YES' if hs['joint_pass'] else 'NO'} |"
                )

    lines.append("")
    lines.append("## 3. Prior & Posterior-Reweighting Procedure")
    lines.append(summary["prior_and_reweighting_spec"]["method"])
    lines.append("")
    for ds_k, ds_v in summary["prior_and_reweighting_spec"]["datasets"].items():
        lines.append(f"- **{ds_k}**: {ds_v['file']} ({ds_v.get('group', 'ASCII')}) — {ds_v['prior']} [{ds_v['source']}].")

    lines.append("")
    lines.append("## 4. Off-Source Real-Noise Negative Controls & Software Injection-Recovery")
    nc1 = summary["controls"]["off_source_O3a_L1"]
    nc2 = summary["controls"]["off_source_O4a_L1"]
    ic = summary["controls"]["real_noise_injection_recovery"]
    lines.append(f"- **Off-source O3a L1** (GPS {nc1['gps_center']:.2f}): GR SNR = {nc1['gr_snr']:.2f}, max Delta ln L = {nc1['max_dlogL']:.3f}, ln B_massive_GR = {nc1['ln_B_massive_GR']:.3f}, pass = {nc1['no_false_detection']}.")
    lines.append(f"- **Off-source O4a L1** (GPS {nc2['gps_center']:.2f}): GR SNR = {nc2['gr_snr']:.2f}, max Delta ln L = {nc2['max_dlogL']:.3f}, ln B_massive_GR = {nc2['ln_B_massive_GR']:.3f}, pass = {nc2['no_false_detection']}.")
    lines.append(
        f"- **Real-noise injection-recovery** (O3a L1 noise, injected |Delta_alpha| = {ic['da_injected']:.3f}, "
        f"f_c = {ic['f_c_injected_hz']:.2f} Hz, target SNR = {ic['target_snr']:.1f}): "
        f"GR-only SNR = {ic['gr_only_snr']:.2f}, recovered |Delta_alpha| = {ic['da_recovered']:.3f}, "
        f"recovered f_c = {ic['f_c_recovered_hz']:.2f} Hz, max Delta ln L = {ic['max_dlogL_over_GR']:.2f}, "
        f"ln B_massive_GR = {ic['ln_B_massive_GR']:.2f}, pass = {ic['recovery_pass']}."
    )

    with open(os.path.join(BASE_DIR, "REPORT_SUMMARY.md"), "w") as f:
        f.write("\n".join(lines) + "\n")


def main():
    t0 = time.time()
    print("[1/5] Loading real LVK posterior samples & official GW170817 TGR reference...", flush=True)
    posteriors = load_real_lvk_posteriors(n_sub=2000)
    print("  GW170817 TGR ref:", posteriors["GW170817_TGR_ref"], flush=True)

    scan_cache = os.path.join(BASE_DIR, "cache_strain_scans.json")
    if os.path.exists(scan_cache):
        print("[2/5] Loading cached real-strain massive-scalar profile likelihood scans...", flush=True)
        with open(scan_cache) as f:
            strain_scans = json.load(f)
    else:
        print("[2/5] Running real-strain massive-scalar profile likelihood scans across 3 events x 12 f_c...", flush=True)
        strain_scans = run_real_strain_likelihood_scans()
        with open(scan_cache, "w") as f:
            json.dump(strain_scans, f)
    for ev, fit in strain_scans["gr_lockon"].items():
        c0 = strain_scans["curves"][ev]["0.0000"]
        c19 = strain_scans["curves"][ev]["19.0854"]
        print(f"  {ev}: GR SNR={fit['network_snr']:.3f}, |da|_90%(f_c=0)={c0['da_90_cl']:.4f}, |da|_90%(19.1Hz)={c19['da_90_cl']:.4f}, max_dlogL(19.1Hz)={c19['max_dlogL']:.3f}", flush=True)

    tov_cache = os.path.join(BASE_DIR, "cache_tov_curves.json")
    if os.path.exists(tov_cache):
        print("[3/5] Loading cached nonlinear 4-EOS relativistic TOV curves...", flush=True)
        with open(tov_cache) as f:
            tov_curves = json.load(f)
    else:
        print("[3/5] Computing nonlinear 4-EOS relativistic TOV curves for F2A...", flush=True)
        tov_curves = precompute_f2a_tov_curves()
        with open(tov_cache, "w") as f:
            json.dump(tov_curves, f)

    print("[4/5] Marginalizing F2A and F1 over real LVK mass posteriors + pulsars + superradiance...", flush=True)
    f2a_res = marginalize_f2a_over_real_posteriors(tov_curves, strain_scans, posteriors)
    f1_res = marginalize_f1_over_real_posteriors(strain_scans, posteriors)

    print("[5/5] Running off-source real-noise negative controls, injection-recovery, and surviving forecasts...", flush=True)
    controls = run_negative_and_injection_controls()
    forecasts = compute_surviving_forecasts(f2a_res, f1_res)

    posteriors_meta = {
        k: (v if k == "GW170817_TGR_ref" else {"n_total": v["n_total"], "n_used": int(len(v["m1_src"]))})
        for k, v in posteriors.items()
    }
    summary = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_s": round(time.time() - t0, 2),
        "prior_and_reweighting_spec": PRIOR_AND_REWEIGHTING_SPEC,
        "posteriors_meta": posteriors_meta,
        "strain_scans": strain_scans,
        "f2a_marginalized": f2a_res,
        "f1_marginalized": f1_res,
        "controls": controls,
        "forecasts": forecasts,
    }
    with open(os.path.join(BASE_DIR, "results_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    write_report(summary)
    print(f"Done in {summary['elapsed_s']:.1f} s. Saved results_summary.json and REPORT_SUMMARY.md.", flush=True)


if __name__ == "__main__":
    main()
