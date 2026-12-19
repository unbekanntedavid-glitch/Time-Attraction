#!/usr/bin/env python3
"""independent_quadrature_and_evidences_v3.py — Independent deterministic Gauss-Legendre
quadrature verification of MCMC posterior quantiles AND independent Sobol QMC Bayesian
evidence integration (ln Z, |Delta ln Z|, common-data Bayes factors) + v1->v2->v3 comparison.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import qmc, norm
from tal_multichannel_model_v3 import TALMultiChannelModelV3, X_B1

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES_DIR = os.path.join(ROOT, "results")


def gl_nodes_weights(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (a + b), 0.5 * (b - a) * w


def trunc_normal_ppf(u, mu, sig, lo, hi):
    a = norm.cdf((lo - mu) / sig)
    b = norm.cdf((hi - mu) / sig)
    return norm.ppf(a + u * (b - a)) * sig + mu


def deterministic_gl_quadrature_branch_b(m, c2_mode="tuned", ppn_mode="solar_only_v2", model_mode="universal_common_data"):
    """Independent deterministic 3D Gauss-Legendre quadrature over (log10_c14, log10_c1, log10_xrel)."""
    n_c14, n_c1, n_x = 96, 16, 72
    c14_nodes, c14_w = gl_nodes_weights(-11.0, -3.0, n_c14)
    x_nodes, x_w = gl_nodes_weights(-4.0, 1.0, n_x)
    u_nodes, u_w = gl_nodes_weights(0.0, 1.0, n_c1)

    log_post_grid = np.full((n_c14, n_x), -np.inf, dtype=float)
    m_pts = np.array([1.25, 1.40, 1.55, 1.72])
    m_wts = np.exp(-0.5 * ((m_pts - 1.4) / 0.2) ** 2)
    m_wts /= np.sum(m_wts)

    for i, lc14 in enumerate(c14_nodes):
        c14 = 10.0 ** lc14
        span_c1 = -1.0 - lc14
        ll_bin_u = np.zeros((n_c1, m.n_eos), dtype=float)
        for k, uk in enumerate(u_nodes):
            lc1 = lc14 + uk * span_c1
            ll_bin_u[k] = m.binary_pulsar_loglike(c14, 10.0 ** lc1, c2_mode=c2_mode, kappa_s=1.0)
        max_b = np.max(ll_bin_u, axis=0)
        log_bin_marg = max_b + np.log(np.maximum(np.sum(np.exp(ll_bin_u - max_b[None, :]) * (span_c1 * u_w[:, None]), axis=0), 1e-300))
        ll_ppn = m.ppn_loglike(c14, c2_mode=c2_mode, ppn_mode=ppn_mode)

        for j, lx in enumerate(x_nodes):
            x_rel = 10.0 ** lx
            if model_mode == "universal_common_data":
                ll_msp = m.msp_loglike(c14, x_rel, 1.4, 1.4, branch="B", c2_mode=c2_mode, model_mode="universal_common_data")
            else:
                ll1_arr = np.array([m.shao_like.loglike("PSR B1937+21", m.unified_alpha2_hat(c14, x_rel, M, m.f_B1937, "B", c2_mode)) for M in m_pts])
                ll2_arr = np.array([m.shao_like.loglike("PSR J1744-1134", m.unified_alpha2_hat(c14, x_rel, M, m.f_J1744, "B", c2_mode)) for M in m_pts])
                m1max = np.max(ll1_arr, axis=0)
                m2max = np.max(ll2_arr, axis=0)
                ll1_m = m1max + np.log(np.sum(np.exp(ll1_arr - m1max[None, :]) * m_wts[:, None], axis=0))
                ll2_m = m2max + np.log(np.sum(np.exp(ll2_arr - m2max[None, :]) * m_wts[:, None], axis=0))
                ll_msp = ll1_m + ll2_m
            ll_tot_eos = log_bin_marg + ll_msp
            log_post_grid[i, j] = m.marginalize_eos(ll_tot_eos, eos_weight_mode="gw170817_j0740") + ll_ppn

    W2d = c14_w[:, None] * x_w[None, :]
    mmax = float(np.max(log_post_grid))
    P2d = np.exp(log_post_grid - mmax) * W2d
    P2d /= np.sum(P2d)

    p_c14 = np.sum(P2d, axis=1)
    p_x = np.sum(P2d, axis=0)

    def weighted_quantiles(nodes, probs, qs=(0.05, 0.16, 0.50, 0.84, 0.95)):
        cdf = (np.cumsum(probs) - 0.5 * probs) / np.sum(probs)
        return {f"q{int(q*100):02d}": float(np.interp(q, cdf, nodes)) for q in qs}

    return {
        "log10_c14": weighted_quantiles(c14_nodes, p_c14),
        "log10_xrel": weighted_quantiles(x_nodes, p_x),
        "gl_grid": [n_c14, n_c1, n_x],
    }


def deterministic_gl_quadrature_branch_a_xb1(m, model_mode="per_object"):
    """Independent deterministic 3D Gauss-Legendre quadrature for Branch A at x_TAL = x_b1
    over (log10_ab, log10_c14, log10_c1).
    """
    n_ab, n_c14, n_c1 = 120, 64, 14
    ab_nodes, ab_w = gl_nodes_weights(-1.0, 4.0, n_ab)
    c14_nodes, c14_w = gl_nodes_weights(-11.0, -3.0, n_c14)
    u_nodes, u_w = gl_nodes_weights(0.0, 1.0, n_c1)

    m_pts = np.array([1.25, 1.40, 1.55, 1.72])
    m_wts = np.exp(-0.5 * ((m_pts - 1.4) / 0.2) ** 2)
    m_wts /= np.sum(m_wts)

    # Precompute binary + PPN marginal over c1 for each c14
    log_bin_marg = np.zeros((n_c14, m.n_eos), dtype=float)
    ll_ppn_arr = np.zeros(n_c14, dtype=float)
    for i, lc14 in enumerate(c14_nodes):
        c14 = 10.0 ** lc14
        span_c1 = -1.0 - lc14
        ll_bin_u = np.zeros((n_c1, m.n_eos), dtype=float)
        for k, uk in enumerate(u_nodes):
            lc1 = lc14 + uk * span_c1
            ll_bin_u[k] = m.binary_pulsar_loglike(c14, 10.0 ** lc1, c2_mode="tuned", kappa_s=1.0)
        max_b = np.max(ll_bin_u, axis=0)
        log_bin_marg[i] = max_b + np.log(np.maximum(np.sum(np.exp(ll_bin_u - max_b[None, :]) * (span_c1 * u_w[:, None]), axis=0), 1e-300))
        ll_ppn_arr[i] = m.ppn_loglike(c14, c2_mode="tuned", ppn_mode="solar_only_v2")

    log_post_grid = np.full((n_ab, n_c14), -np.inf, dtype=float)
    for ia, lab in enumerate(ab_nodes):
        ab = 10.0 ** lab
        for ic, lc14 in enumerate(c14_nodes):
            c14 = 10.0 ** lc14
            if model_mode == "universal_common_data":
                ll_msp = m.msp_loglike(c14, 1.0, 1.4, 1.4, branch="A", c2_mode="tuned", a_over_b=ab, model_mode="universal_common_data")
            else:
                ll1_arr = np.array([m.shao_like.loglike("PSR B1937+21", m.unified_alpha2_hat(c14, 1.0, M, m.f_B1937, "A", "tuned", a_over_b=ab)) for M in m_pts])
                ll2_arr = np.array([m.shao_like.loglike("PSR J1744-1134", m.unified_alpha2_hat(c14, 1.0, M, m.f_J1744, "A", "tuned", a_over_b=ab)) for M in m_pts])
                m1max = np.max(ll1_arr, axis=0)
                m2max = np.max(ll2_arr, axis=0)
                ll1_m = m1max + np.log(np.sum(np.exp(ll1_arr - m1max[None, :]) * m_wts[:, None], axis=0))
                ll2_m = m2max + np.log(np.sum(np.exp(ll2_arr - m2max[None, :]) * m_wts[:, None], axis=0))
                ll_msp = ll1_m + ll2_m
            ll_tot_eos = log_bin_marg[ic] + ll_msp
            log_post_grid[ia, ic] = m.marginalize_eos(ll_tot_eos, eos_weight_mode="gw170817_j0740") + ll_ppn_arr[ic]

    W2d = ab_w[:, None] * c14_w[None, :]
    mmax = float(np.max(log_post_grid))
    P2d = np.exp(log_post_grid - mmax) * W2d
    P2d /= np.sum(P2d)
    p_ab = np.sum(P2d, axis=1)
    p_c14 = np.sum(P2d, axis=0)

    def weighted_quantiles(nodes, probs, qs=(0.05, 0.16, 0.50, 0.84, 0.95)):
        cdf = (np.cumsum(probs) - 0.5 * probs) / np.sum(probs)
        return {f"q{int(q*100):02d}": float(np.interp(q, cdf, nodes)) for q in qs}

    return {
        "log10_ab": weighted_quantiles(ab_nodes, p_ab),
        "log10_c14": weighted_quantiles(c14_nodes, p_c14),
        "gl_grid": [n_ab, n_c14, n_c1],
    }


def _sobol_evidence_worker(spec):
    name, branch, model_mode, c2_mode, ppn_mode, eos_weight_mode, like_kind, fix_xrel_1, nuisance_mode, n_pow2, seed = spec
    m = TALMultiChannelModelV3()
    n_tot = 1 << n_pow2
    if branch == "B":
        dim = 8 if model_mode == "per_object" else 6
    else:
        dim = (9 if not fix_xrel_1 else 8) if model_mode == "per_object" else (7 if not fix_xrel_1 else 6)

    sampler = qmc.Sobol(d=dim, scramble=True, seed=seed)
    U = sampler.random(n_tot)
    sig_sc = m.error_budget["sigma_sc_branch_B" if branch == "B" else "sigma_sc_branch_A"]
    sig_ae = m.error_budget["sigma_ae_branch_B" if branch == "B" else "sigma_ae_branch_A"]

    logL = np.empty(n_tot, dtype=float)
    for idx in range(n_tot):
        u = U[idx]
        lc14 = -1.0 - math.sqrt(100.0 - 96.0 * u[0])
        lc1 = lc14 + u[1] * (-1.0 - lc14)
        c14 = 10.0 ** lc14
        c1 = 10.0 ** lc1

        if branch == "B":
            lx = -4.0 + 5.0 * u[2]
            x_rel = 10.0 ** lx
            ab = 0.0
            k_start = 3
        else:
            lab = -1.0 + 5.0 * u[2]
            ab = 10.0 ** lab
            if not fix_xrel_1:
                lx = -4.0 + 5.0 * u[3]
                x_rel = 10.0 ** lx
                k_start = 4
            else:
                x_rel = 1.0
                k_start = 3

        if model_mode == "per_object":
            M1 = trunc_normal_ppf(u[k_start], 1.4, 0.2, 1.2, 2.0)
            M2 = trunc_normal_ppf(u[k_start + 1], 1.4, 0.2, 1.2, 2.0)
            kappa_s = trunc_normal_ppf(u[k_start + 2], 1.0, 0.20, 0.5, 1.5)
            delta_sc = trunc_normal_ppf(u[k_start + 3], 0.0, sig_sc, -4.0 * sig_sc, 4.0 * sig_sc)
            delta_ae = trunc_normal_ppf(u[k_start + 4], 0.0, sig_ae, -4.0 * sig_ae, 4.0 * sig_ae)
        else:
            M1, M2 = 1.4, 1.4
            kappa_s = trunc_normal_ppf(u[k_start], 1.0, 0.20, 0.5, 1.5)
            delta_sc = trunc_normal_ppf(u[k_start + 1], 0.0, sig_sc, -4.0 * sig_sc, 4.0 * sig_sc)
            delta_ae = trunc_normal_ppf(u[k_start + 2], 0.0, sig_ae, -4.0 * sig_ae, 4.0 * sig_ae)

        ll_eos = m.msp_loglike(
            c14, x_rel, M1=M1, M2=M2, branch=branch, c2_mode=c2_mode, a_over_b=ab,
            delta_sc=delta_sc, delta_ae=delta_ae, model_mode=model_mode,
            like_kind=like_kind, nuisance_mode=nuisance_mode,
        )
        ll_eos += m.binary_pulsar_loglike(c14, c1, c2_mode=c2_mode, kappa_s=kappa_s)
        ll = m.marginalize_eos(ll_eos, eos_weight_mode=eos_weight_mode)
        ll += m.ppn_loglike(c14, c2_mode=c2_mode, ppn_mode=ppn_mode)
        logL[idx] = ll

    def logmeanexp(arr):
        mx = float(np.max(arr))
        return mx + math.log(float(np.mean(np.exp(arr - mx))))

    lnZ_all = logmeanexp(logL)
    lnZ_h1 = logmeanexp(logL[:n_tot // 2])
    lnZ_h2 = logmeanexp(logL[n_tot // 2:])
    err = 0.5 * abs(lnZ_h1 - lnZ_h2)
    return name, {"lnZ": lnZ_all, "lnZ_half1": lnZ_h1, "lnZ_half2": lnZ_h2, "abs_delta_lnZ": err, "n_sobol": n_tot}


def main():
    t0 = time.time()
    m = TALMultiChannelModelV3()
    with open(os.path.join(RES_DIR, "bayesian_mcmc_summary_v3.json"), "r", encoding="utf-8") as f:
        mcmc = json.load(f)

    # 1. Deterministic Gauss-Legendre Quadrature verification vs MCMC (Branch B + Branch A)
    print("Running deterministic Gauss-Legendre quadrature checks (Branch B + Branch A)...", flush=True)
    quad_res = {}
    for label, c2m, ppnm, mm in [
        ("branch_b_joint_per_object_tuned", "tuned", "solar_only_v2", "per_object"),
        ("branch_b_joint_universal_common_data_tuned", "tuned", "solar_only_v2", "universal_common_data"),
        ("branch_b_joint_per_object_generic_c2", "generic", "solar_only_v2", "per_object"),
    ]:
        q = deterministic_gl_quadrature_branch_b(m, c2_mode=c2m, ppn_mode=ppnm, model_mode=mm)
        mc = mcmc[label]["summary"]
        diffs = {}
        for p in ("log10_c14", "log10_xrel"):
            diffs[p] = {
                "mcmc_median": mc[p]["median"],
                "quad_median": q[p]["q50"],
                "abs_diff_median": abs(mc[p]["median"] - q[p]["q50"]),
                "mcmc_q95": mc[p]["q95"],
                "quad_q95": q[p]["q95"],
                "abs_diff_q95": abs(mc[p]["q95"] - q[p]["q95"]),
            }
        quad_res[label] = {"quadrature": q, "mcmc_comparison": diffs}
        print(
            f"  GL vs MCMC [{label}]: |d_med(c14)|={diffs['log10_c14']['abs_diff_median']:.4f}, "
            f"|d_q95(c14)|={diffs['log10_c14']['abs_diff_q95']:.4f}, "
            f"|d_q95(xrel)|={diffs['log10_xrel']['abs_diff_q95']:.4f}",
            flush=True,
        )

    # Branch A at x_TAL = x_b1 quadrature check
    qa = deterministic_gl_quadrature_branch_a_xb1(m, model_mode="per_object")
    mc_a = mcmc["branch_a_admix_at_xb1_per_object"]["summary"]
    diffs_a = {
        "log10_ab": {
            "mcmc_q05": mc_a["log10_ab"]["q05"],
            "quad_q05": qa["log10_ab"]["q05"],
            "abs_diff_q05": abs(mc_a["log10_ab"]["q05"] - qa["log10_ab"]["q05"]),
            "mcmc_median": mc_a["log10_ab"]["median"],
            "quad_median": qa["log10_ab"]["q50"],
            "abs_diff_median": abs(mc_a["log10_ab"]["median"] - qa["log10_ab"]["q50"]),
        },
        "log10_c14": {
            "mcmc_median": mc_a["log10_c14"]["median"],
            "quad_median": qa["log10_c14"]["q50"],
            "abs_diff_median": abs(mc_a["log10_c14"]["median"] - qa["log10_c14"]["q50"]),
            "mcmc_q95": mc_a["log10_c14"]["q95"],
            "quad_q95": qa["log10_c14"]["q95"],
            "abs_diff_q95": abs(mc_a["log10_c14"]["q95"] - qa["log10_c14"]["q95"]),
        },
    }
    quad_res["branch_a_admix_at_xb1_per_object"] = {"quadrature": qa, "mcmc_comparison": diffs_a}
    print(
        f"  GL vs MCMC [branch_a_admix_at_xb1_per_object]: |d_q05(ab)|={diffs_a['log10_ab']['abs_diff_q05']:.4f}, "
        f"|d_med(ab)|={diffs_a['log10_ab']['abs_diff_median']:.4f}",
        flush=True,
    )

    with open(os.path.join(RES_DIR, "independent_quadrature_verification_v3.json"), "w", encoding="utf-8") as f:
        json.dump(quad_res, f, indent=2)

    # 2. Independent Sobol QMC Evidences (N = 2^17 = 131,072) on COMMON DATA
    print("Running Sobol QMC evidence integration (N=131,072 per model) across parallel workers...", flush=True)
    ev_jobs = [
        ("B_per_tuned_solar", "B", "per_object", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, "component_wise_v3", 17, 3001),
        ("B_uni_tuned_solar", "B", "universal_common_data", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, "component_wise_v3", 17, 3002),
        ("B_per_generic_solar", "B", "per_object", "generic", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, "component_wise_v3", 17, 3003),
        ("B_per_generic_v1_double_counted", "B", "per_object", "generic", "v1_legacy_double_counted", "gw170817_j0740", "shao2013_heavy_tail", False, "component_wise_v3", 17, 3004),
        ("B_per_tuned_uniform_eos", "B", "per_object", "tuned", "solar_only_v2", "uniform", "shao2013_heavy_tail", False, "component_wise_v3", 17, 3005),
        ("A_per_tuned_solar", "A", "per_object", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, "component_wise_v3", 17, 3006),
        ("A_uni_tuned_solar", "A", "universal_common_data", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, "component_wise_v3", 17, 3007),
        ("A_xb1_per_tuned_solar", "A", "per_object", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", True, "component_wise_v3", 17, 3008),
        ("A_xb1_uni_tuned_solar", "A", "universal_common_data", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", True, "component_wise_v3", 17, 3009),
        ("A_xb1_per_v2mult_ablation", "A", "per_object", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", True, "multiplicative_v2_ablation", 17, 3010),
        ("B_per_generic_v2mult_ablation", "B", "per_object", "generic", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, "multiplicative_v2_ablation", 17, 3011),
    ]
    n_workers = min(len(ev_jobs), max(1, (os.cpu_count() or 4) - 1))
    ev = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for name, res in ex.map(_sobol_evidence_worker, ev_jobs):
            ev[name] = res
            print(f"  Sobol lnZ [{name:34s}] = {res['lnZ']:10.5f} +/- {res['abs_delta_lnZ']:.5f}", flush=True)

    def make_bf(num_k, den_k, desc):
        lnB = ev[num_k]["lnZ"] - ev[den_k]["lnZ"]
        err = math.hypot(ev[num_k]["abs_delta_lnZ"], ev[den_k]["abs_delta_lnZ"])
        return {"lnB": lnB, "B": math.exp(lnB), "err_lnB": err, "description": desc}

    bfs = {
        "B_branchB_per_over_universal_common_data": make_bf(
            "B_per_tuned_solar", "B_uni_tuned_solar",
            "Per-object vs universal alpha2_hat on identical two-pulsar Shao (2013) data in Branch B (v3)."
        ),
        "B_branchA_per_over_universal_common_data": make_bf(
            "A_per_tuned_solar", "A_uni_tuned_solar",
            "Per-object vs universal alpha2_hat on identical two-pulsar Shao (2013) data in Branch A (v3)."
        ),
        "B_branchA_xb1_per_over_universal_common_data": make_bf(
            "A_xb1_per_tuned_solar", "A_xb1_uni_tuned_solar",
            "Per-object vs universal alpha2_hat at fixed x_TAL=x_b1 on identical two-pulsar data (v3)."
        ),
        "B_branchB_tuned_over_generic_c2_solar_only": make_bf(
            "B_per_tuned_solar", "B_per_generic_solar",
            "Tuned c2 (alpha2_PPN=0) vs generic c2=1e-4 under genuine Solar-System |alpha2|<2.4e-7 (v3)."
        ),
        "B_branchB_tuned_over_generic_c2_v1_double_counted_audit": make_bf(
            "B_per_tuned_solar", "B_per_generic_v1_double_counted",
            "B01 audit: Tuned c2 vs generic c2=1e-4 under legacy v1 double-counted |alpha2|<2e-9."
        ),
        "B_branchA_over_branchB_per_object_common_data": make_bf(
            "A_per_tuned_solar", "B_per_tuned_solar",
            "Branch A (EOS-specific signed admixture) vs Branch B (Route 2, kT=0) on identical data (v3)."
        ),
        "B_EOS_gw170817_over_uniform_branchB": make_bf(
            "B_per_tuned_solar", "B_per_tuned_uniform_eos",
            "GW170817+PSR J0740+6620 weighted EOS marginalization vs uniform 1/9 EOS weights (v3)."
        ),
        "B_v3_component_over_v2mult_branchA_xb1": make_bf(
            "A_xb1_per_tuned_solar", "A_xb1_per_v2mult_ablation",
            "V3-2 ablation: component-wise (delta_sc, delta_ae) vs multiplicative delta_mod on Branch A at x_TAL=x_b1."
        ),
        "B_v3_component_over_v2mult_branchB_generic_c2": make_bf(
            "B_per_generic_solar", "B_per_generic_v2mult_ablation",
            "V3-2 ablation: component-wise (delta_sc, delta_ae) vs multiplicative delta_mod on Branch B generic c2."
        ),
    }

    bf_out = {"evidences": ev, "bayes_factors": bfs}
    with open(os.path.join(RES_DIR, "bayes_factors_and_evidences_v3.json"), "w", encoding="utf-8") as f:
        json.dump(bf_out, f, indent=2)

    # 3. Embedded v1 (DOI 10.5281/zenodo.25416921) and v2 (DOI 10.5281/zenodo.25419554) snapshots
    #    for standalone reproduction on any machine without external folder dependencies.
    v1_snapshot = {
        "branch_b_per_tuned_log10_c14_q95": -7.902403240304253,
        "branch_b_per_tuned_log10_xrel_q95": -1.242433790337841,
        "branch_b_generic_c2_log10_c14_q95": -8.716691651536069,
        "branch_b_generic_c2_log10_xrel_q95": -1.3640375066887507,
        "branch_a_xb1_per_log10_ab_q05": 1.7550120081136906,
        "branch_a_xb1_per_log10_ab_med": 2.8495046023731305,
        "branch_b_lnB_per_over_univ": 0.6192863700422138,
        "branch_a_lnB_per_over_univ": 0.22304843578587152,
        "branch_b_lnB_tuned_over_generic_c2": 0.2727339985336079,
        "branch_a_over_branch_b_lnB": 0.3782582189167272,
    }
    v2_snapshot = {
        "branch_b_per_tuned_log10_c14_q95": -7.72444081498396,
        "branch_b_per_tuned_log10_xrel_q95": -1.8041284019047041,
        "branch_b_generic_c2_log10_c14_q95": -8.396777306563727,
        "branch_b_generic_c2_log10_xrel_q95": -1.7550439051476978,
        "branch_a_xb1_per_log10_ab_q05": 2.1499309500275956,
        "branch_a_xb1_per_log10_ab_med": 3.1867420070700474,
        "branch_b_lnB_per_over_univ": -0.02261925512326446,
        "branch_a_lnB_per_over_univ": -0.011509460689342887,
        "branch_b_lnB_tuned_over_generic_c2": 0.21685779090202484,
        "branch_a_over_branch_b_lnB": 0.4520643580263721,
    }
    v3_snapshot = {
        "branch_b_per_tuned_log10_c14_q95": float(mcmc["branch_b_joint_per_object_tuned"]["summary"]["log10_c14"]["q95"]),
        "branch_b_per_tuned_log10_xrel_q95": float(mcmc["branch_b_joint_per_object_tuned"]["summary"]["log10_xrel"]["q95"]),
        "branch_b_generic_c2_log10_c14_q95": float(mcmc["branch_b_joint_per_object_generic_c2"]["summary"]["log10_c14"]["q95"]),
        "branch_b_generic_c2_log10_xrel_q95": float(mcmc["branch_b_joint_per_object_generic_c2"]["summary"]["log10_xrel"]["q95"]),
        "branch_a_xb1_per_log10_ab_q05": float(mcmc["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["q05"]),
        "branch_a_xb1_per_log10_ab_med": float(mcmc["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["median"]),
        "branch_b_lnB_per_over_univ": float(bfs["B_branchB_per_over_universal_common_data"]["lnB"]),
        "branch_a_lnB_per_over_univ": float(bfs["B_branchA_per_over_universal_common_data"]["lnB"]),
        "branch_b_lnB_tuned_over_generic_c2": float(bfs["B_branchB_tuned_over_generic_c2_solar_only"]["lnB"]),
        "branch_a_over_branch_b_lnB": float(bfs["B_branchA_over_branchB_per_object_common_data"]["lnB"]),
    }

    ablation_summary = {
        "branch_a_xb1_component_wise_v3": {
            "log10_ab_q05": float(mcmc["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["q05"]),
            "log10_ab_median": float(mcmc["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["median"]),
            "log10_ab_q95": float(mcmc["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["q95"]),
            "lnZ": float(ev["A_xb1_per_tuned_solar"]["lnZ"]),
        },
        "branch_a_xb1_multiplicative_v2_ablation": {
            "log10_ab_q05": float(mcmc["branch_a_ablation_v2_mult_at_xb1_per_object"]["summary"]["log10_ab"]["q05"]),
            "log10_ab_median": float(mcmc["branch_a_ablation_v2_mult_at_xb1_per_object"]["summary"]["log10_ab"]["median"]),
            "log10_ab_q95": float(mcmc["branch_a_ablation_v2_mult_at_xb1_per_object"]["summary"]["log10_ab"]["q95"]),
            "lnZ": float(ev["A_xb1_per_v2mult_ablation"]["lnZ"]),
        },
        "branch_b_generic_c2_component_wise_v3": {
            "log10_c14_q95": float(mcmc["branch_b_joint_per_object_generic_c2"]["summary"]["log10_c14"]["q95"]),
            "log10_xrel_q95": float(mcmc["branch_b_joint_per_object_generic_c2"]["summary"]["log10_xrel"]["q95"]),
            "lnZ": float(ev["B_per_generic_solar"]["lnZ"]),
        },
        "branch_b_generic_c2_multiplicative_v2_ablation": {
            "log10_c14_q95": float(mcmc["branch_b_ablation_v2_mult_generic_c2"]["summary"]["log10_c14"]["q95"]),
            "log10_xrel_q95": float(mcmc["branch_b_ablation_v2_mult_generic_c2"]["summary"]["log10_xrel"]["q95"]),
            "lnZ": float(ev["B_per_generic_v2mult_ablation"]["lnZ"]),
        },
    }

    comp = {"v1": v1_snapshot, "v2": v2_snapshot, "v3": v3_snapshot, "v3_nuisance_ablation": ablation_summary}
    with open(os.path.join(RES_DIR, "v1_v2_v3_comparison.json"), "w", encoding="utf-8") as f:
        json.dump(comp, f, indent=2)

    print("\n=== COMMON-DATA BAYES FACTORS (v3) ===")
    for k, v in bfs.items():
        print(f"  {k:55s}: lnB = {v['lnB']:+.4f} +/- {v['err_lnB']:.4f} (B = {v['B']:.3f})")
    print("\n=== v1 -> v2 -> v3 COMPARISON ===")
    for k in v3_snapshot:
        print(f"  {k:38s}: v1={v1_snapshot[k]:+.4f} | v2={v2_snapshot[k]:+.4f} | v3={v3_snapshot[k]:+.4f} (v3-v2={v3_snapshot[k]-v2_snapshot[k]:+.4f})")
    print(f"\nDONE in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
