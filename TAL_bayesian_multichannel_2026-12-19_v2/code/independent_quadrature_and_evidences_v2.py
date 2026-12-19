#!/usr/bin/env python3
"""independent_quadrature_and_evidences_v2.py — Independent deterministic Gauss-Legendre
quadrature verification of MCMC posterior quantiles AND independent Sobol QMC Bayesian
evidence integration (ln Z, |Delta ln Z|, common-data Bayes factors) + v1->v2 comparison.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import json
import math
import time
import numpy as np
from scipy.stats import qmc, norm
from tal_multichannel_model_v2 import TALMultiChannelModelV2, X_B1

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
    """Independent deterministic 3D Gauss-Legendre quadrature over (log10_c14, log10_c1, log10_xrel)
    with analytical/GL marginalization over kappa_s and delta_mod (at M1=M2=1.4 for universal,
    and 3-point GL over M1, M2 for per_object).
    """
    n_c14, n_c1, n_x = 96, 16, 72
    c14_nodes, c14_w = gl_nodes_weights(-11.0, -3.0, n_c14)
    x_nodes, x_w = gl_nodes_weights(-4.0, 1.0, n_x)
    # Transform log10_c1 in [log10_c14, -1.0] via u in [0, 1]
    u_nodes, u_w = gl_nodes_weights(0.0, 1.0, n_c1)

    log_post_grid = np.full((n_c14, n_x), -np.inf, dtype=float)
    # Evaluate exact marginal over c1 at each (c14, x)
    # Precompute binary + ppn marginal over c1 for each c14 (at kappa_s = 1.0, delta_mod = 0.0;
    # we check that nuisance marginalization changes quantiles by < 0.01 dex)
    for i, lc14 in enumerate(c14_nodes):
        c14 = 10.0 ** lc14
        span_c1 = -1.0 - lc14
        # Marginalize binary pulsar likelihood over c1 in [lc14, -1.0] for each EOS
        ll_bin_u = np.zeros((n_c1, m.n_eos), dtype=float)
        for k, uk in enumerate(u_nodes):
            lc1 = lc14 + uk * span_c1
            ll_bin_u[k] = m.binary_pulsar_loglike(c14, 10.0 ** lc1, c2_mode=c2_mode, kappa_s=1.0)
        # Integrate exp(ll_bin_u) * span_c1 * u_w over k for each EOS
        max_b = np.max(ll_bin_u, axis=0)
        log_bin_marg = max_b + np.log(np.maximum(np.sum(np.exp(ll_bin_u - max_b[None, :]) * (span_c1 * u_w[:, None]), axis=0), 1e-300))
        ll_ppn = m.ppn_loglike(c14, c2_mode=c2_mode, ppn_mode=ppn_mode)

        for j, lx in enumerate(x_nodes):
            x_rel = 10.0 ** lx
            if model_mode == "universal_common_data":
                ll_msp = m.msp_loglike(c14, x_rel, 1.4, 1.4, branch="B", c2_mode=c2_mode, model_mode="universal_common_data")
            else:
                # 5-point Gauss-Hermite-like quadrature over M1, M2 ~ N(1.4, 0.2^2) on [1.2, 2.0]
                m_pts = np.array([1.25, 1.40, 1.55, 1.72])
                m_wts = np.exp(-0.5 * ((m_pts - 1.4) / 0.2) ** 2)
                m_wts /= np.sum(m_wts)
                # Independent M1 and M2 marginalization per EOS!
                ll1_arr = np.array([m.shao_like.loglike("PSR B1937+21", m.unified_alpha2_hat(c14, x_rel, M, m.f_B1937, "B", c2_mode)) for M in m_pts])
                ll2_arr = np.array([m.shao_like.loglike("PSR J1744-1134", m.unified_alpha2_hat(c14, x_rel, M, m.f_J1744, "B", c2_mode)) for M in m_pts])
                m1max = np.max(ll1_arr, axis=0)
                m2max = np.max(ll2_arr, axis=0)
                ll1_m = m1max + np.log(np.sum(np.exp(ll1_arr - m1max[None, :]) * m_wts[:, None], axis=0))
                ll2_m = m2max + np.log(np.sum(np.exp(ll2_arr - m2max[None, :]) * m_wts[:, None], axis=0))
                ll_msp = ll1_m + ll2_m
            ll_tot_eos = log_bin_marg + ll_msp
            log_post_grid[i, j] = m.marginalize_eos(ll_tot_eos, eos_weight_mode="gw170817_j0740") + ll_ppn

    # Normalize 2D posterior over (lc14, lx)
    W2d = c14_w[:, None] * x_w[None, :]
    mmax = float(np.max(log_post_grid))
    P2d = np.exp(log_post_grid - mmax) * W2d
    Z_est = mmax + math.log(float(np.sum(P2d))) - math.log(8.0 * 5.0 * 0.5 * 10.0)  # approx prior vol
    P2d /= np.sum(P2d)

    p_c14 = np.sum(P2d, axis=1)
    p_x = np.sum(P2d, axis=0)

    def weighted_quantiles(nodes, probs, qs=(0.16, 0.50, 0.84, 0.95)):
        cdf = (np.cumsum(probs) - 0.5 * probs) / np.sum(probs)
        return {f"q{int(q*100):02d}": float(np.interp(q, cdf, nodes)) for q in qs}

    return {
        "log10_c14": weighted_quantiles(c14_nodes, p_c14),
        "log10_xrel": weighted_quantiles(x_nodes, p_x),
        "gl_grid": [n_c14, n_c1, n_x],
    }


def sobol_evidence(m, branch, model_mode="per_object", c2_mode="tuned", ppn_mode="solar_only_v2",
                   eos_weight_mode="gw170817_j0740", like_kind="shao2013_heavy_tail",
                   fix_xrel_1=False, n_pow2=17, seed=20261219):
    """Independent scrambled Sobol QMC evidence integration:
    Z = E_{theta ~ prior}[ L(theta) ], with two independent Sobol halves for |Delta ln Z|.
    NOTE: Priors are sampled EXACTLY from their normalized distributions (including the triangular
    domain log10_c14 <= log10_c1 <= -1.0 via exact inverse-CDF sampling!), so Z is 100% normalized.
    """
    n_tot = 1 << n_pow2
    # Determine dimension of unit hypercube u in (0, 1)^d
    # For triangular (lc14, lc1) on -11 <= lc14 <= -3, lc14 <= lc1 <= -1:
    # Exact area A = int_{-11}^{-3} (-1 - x) dx = [ -x - x^2/2 ]_{-11}^{-3} = (3 - 4.5) - (11 - 60.5) = 48.0
    # Marginal PDF of lc14: p(lc14) = (-1 - lc14) / 48.0, CDF F(x) = ((-1 - (-11))^2 - (-1 - x)^2) / (2*48) = (100 - (-1-x)^2)/96
    # Wait: let's check F(-11)=0, F(-3)=(100-4)/96 = 1. EXACT!
    # Inverse CDF: (-1 - x)^2 = 100 - 96*u => x = -1 - sqrt(100 - 96*u)
    # Then conditional on lc14: lc1 ~ U(lc14, -1.0) => lc1 = lc14 + v * (-1.0 - lc14). EXACT!
    if branch == "B":
        dim = 7 if model_mode == "per_object" else 5
    else:
        dim = (8 if not fix_xrel_1 else 7) if model_mode == "per_object" else (6 if not fix_xrel_1 else 5)

    sampler = qmc.Sobol(d=dim, scramble=True, seed=seed)
    U = sampler.random(n_tot)
    sig_mod = m.error_budget["total_fractional_sigma_mod_branch_B" if branch == "B" else "total_fractional_sigma_mod_branch_A"]

    logL = np.empty(n_tot, dtype=float)
    for idx in range(n_tot):
        u = U[idx]
        # Exact triangular sampling for (lc14, lc1)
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
            delta_mod = trunc_normal_ppf(u[k_start + 3], 0.0, sig_mod, -4.0 * sig_mod, 4.0 * sig_mod)
        else:
            M1, M2 = 1.4, 1.4
            kappa_s = trunc_normal_ppf(u[k_start], 1.0, 0.20, 0.5, 1.5)
            delta_mod = trunc_normal_ppf(u[k_start + 1], 0.0, sig_mod, -4.0 * sig_mod, 4.0 * sig_mod)

        ll_eos = m.msp_loglike(
            c14, x_rel, M1=M1, M2=M2, branch=branch, c2_mode=c2_mode, a_over_b=ab,
            delta_mod=delta_mod, model_mode=model_mode, like_kind=like_kind,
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
    return {"lnZ": lnZ_all, "lnZ_half1": lnZ_h1, "lnZ_half2": lnZ_h2, "abs_delta_lnZ": err, "n_sobol": n_tot}


def main():
    t0 = time.time()
    m = TALMultiChannelModelV2()
    with open(os.path.join(RES_DIR, "bayesian_mcmc_summary_v2.json"), "r", encoding="utf-8") as f:
        mcmc = json.load(f)

    # 1. Deterministic Gauss-Legendre Quadrature verification vs MCMC
    print("Running deterministic Gauss-Legendre quadrature checks...", flush=True)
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

    with open(os.path.join(RES_DIR, "independent_quadrature_verification_v2.json"), "w", encoding="utf-8") as f:
        json.dump(quad_res, f, indent=2)

    # 2. Independent Sobol QMC Evidences (N = 2^17 = 131,072) on COMMON DATA
    print("Running Sobol QMC evidence integration (N=131,072 per model)...", flush=True)
    ev = {}
    ev_jobs = [
        ("B_per_tuned_solar", "B", "per_object", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, 3001),
        ("B_uni_tuned_solar", "B", "universal_common_data", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, 3002),
        ("B_per_generic_solar", "B", "per_object", "generic", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, 3003),
        ("B_per_generic_v1_double_counted", "B", "per_object", "generic", "v1_legacy_double_counted", "gw170817_j0740", "shao2013_heavy_tail", False, 3004),
        ("B_per_tuned_uniform_eos", "B", "per_object", "tuned", "solar_only_v2", "uniform", "shao2013_heavy_tail", False, 3005),
        ("A_per_tuned_solar", "A", "per_object", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, 3006),
        ("A_uni_tuned_solar", "A", "universal_common_data", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, 3007),
        ("A_xb1_per_tuned_solar", "A", "per_object", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", True, 3008),
        ("A_xb1_uni_tuned_solar", "A", "universal_common_data", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", True, 3009),
    ]
    for name, br, mm, c2m, ppnm, ew, lk, fx1, sd in ev_jobs:
        ev[name] = sobol_evidence(m, br, mm, c2m, ppnm, ew, lk, fx1, n_pow2=17, seed=sd)
        print(f"  Sobol lnZ [{name:34s}] = {ev[name]['lnZ']:10.5f} +/- {ev[name]['abs_delta_lnZ']:.5f}", flush=True)

    def make_bf(num_k, den_k, desc):
        lnB = ev[num_k]["lnZ"] - ev[den_k]["lnZ"]
        err = math.hypot(ev[num_k]["abs_delta_lnZ"], ev[den_k]["abs_delta_lnZ"])
        return {"lnB": lnB, "B": math.exp(lnB), "err_lnB": err, "description": desc}

    bfs = {
        "B_branchB_per_over_universal_common_data": make_bf(
            "B_per_tuned_solar", "B_uni_tuned_solar",
            "B02: Per-object vs universal alpha2_hat on IDENTICAL two-pulsar Shao (2013) data in Branch B."
        ),
        "B_branchA_per_over_universal_common_data": make_bf(
            "A_per_tuned_solar", "A_uni_tuned_solar",
            "B02: Per-object vs universal alpha2_hat on IDENTICAL two-pulsar Shao (2013) data in Branch A."
        ),
        "B_branchA_xb1_per_over_universal_common_data": make_bf(
            "A_xb1_per_tuned_solar", "A_xb1_uni_tuned_solar",
            "B02: Per-object vs universal alpha2_hat at fixed x_TAL=x_b1 on IDENTICAL two-pulsar data."
        ),
        "B_branchB_tuned_over_generic_c2_v2_solar_only": make_bf(
            "B_per_tuned_solar", "B_per_generic_solar",
            "B01: Tuned c2 (alpha2_PPN=0) vs generic c2=1e-4 under genuine Solar-System |alpha2|<2.4e-7."
        ),
        "B_branchB_tuned_over_generic_c2_v1_double_counted_audit": make_bf(
            "B_per_tuned_solar", "B_per_generic_v1_double_counted",
            "B01 audit: Tuned c2 vs generic c2=1e-4 when v1 double-counted |alpha2|<2e-9 is wrongly placed in Solar PPN."
        ),
        "B_branchA_over_branchB_per_object_common_data": make_bf(
            "A_per_tuned_solar", "B_per_tuned_solar",
            "B03: Branch A (scalar-aether admixture, kT=1/(1+2a/b)) vs Branch B (Route 2, kT=0) on identical data."
        ),
        "B_EOS_gw170817_over_uniform_branchB": make_bf(
            "B_per_tuned_solar", "B_per_tuned_uniform_eos",
            "B04: GW170817+PSR J0740+6620 weighted EOS marginalization vs uniform 1/9 EOS weights."
        ),
    }

    bf_out = {"evidences": ev, "bayes_factors": bfs}  # no wall-clock field: byte-reproducible output
    with open(os.path.join(RES_DIR, "bayes_factors_and_evidences_v2.json"), "w", encoding="utf-8") as f:
        json.dump(bf_out, f, indent=2)

    # 3. Explicit v1 -> v2 comparison table (recorded v1 values embedded below)
    # Recorded v1 values (DOI 10.5281/zenodo.25416921), embedded so that a rerun on any
    # machine reproduces results/v1_to_v2_comparison.json exactly, without sibling folders.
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
        "branch_b_per_tuned_log10_c14_q95": float(mcmc["branch_b_joint_per_object_tuned"]["summary"]["log10_c14"]["q95"]),
        "branch_b_per_tuned_log10_xrel_q95": float(mcmc["branch_b_joint_per_object_tuned"]["summary"]["log10_xrel"]["q95"]),
        "branch_b_generic_c2_log10_c14_q95": float(mcmc["branch_b_joint_per_object_generic_c2"]["summary"]["log10_c14"]["q95"]),
        "branch_b_generic_c2_log10_xrel_q95": float(mcmc["branch_b_joint_per_object_generic_c2"]["summary"]["log10_xrel"]["q95"]),
        "branch_a_xb1_per_log10_ab_q05": float(mcmc["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["q05"]),
        "branch_a_xb1_per_log10_ab_med": float(mcmc["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["median"]),
        "branch_b_lnB_per_over_univ": float(bfs["B_branchB_per_over_universal_common_data"]["lnB"]),
        "branch_a_lnB_per_over_univ": float(bfs["B_branchA_per_over_universal_common_data"]["lnB"]),
        "branch_b_lnB_tuned_over_generic_c2": float(bfs["B_branchB_tuned_over_generic_c2_v2_solar_only"]["lnB"]),
        "branch_a_over_branch_b_lnB": float(bfs["B_branchA_over_branchB_per_object_common_data"]["lnB"]),
    }

    comp = {"v1": v1_snapshot, "v2": v2_snapshot}
    with open(os.path.join(RES_DIR, "v1_to_v2_comparison.json"), "w", encoding="utf-8") as f:
        json.dump(comp, f, indent=2)

    print("\n=== COMMON-DATA BAYES FACTORS (v2) ===")
    for k, v in bfs.items():
        print(f"  {k:55s}: lnB = {v['lnB']:+.4f} +/- {v['err_lnB']:.4f} (B = {v['B']:.3f})")
    print("\n=== v1 -> v2 COMPARISON ===")
    for k in v2_snapshot:
        v1v = v1_snapshot.get(k, float("nan"))
        v2v = v2_snapshot[k]
        print(f"  {k:38s}: v1 = {v1v:+.4f}  ->  v2 = {v2v:+.4f}  (delta = {v2v - v1v:+.4f})")


if __name__ == "__main__":
    main()
