#!/usr/bin/env python3
"""run_bayesian_mcmc.py — Pure numpy/scipy Affine-Invariant Ensemble MCMC (Goodman & Weare 2010
stretch move) for Joint Bayesian Multi-Channel Inference of TAL-Einstein-Aether Neutron-Star
Observables across 9 Modern Nuclear Equations of State.

Runs 4 independent ensembles per configuration, computes split-chain Gelman-Rubin R-hat (< 1.01),
autocorrelation time tau_int and Effective Sample Size (ESS > 2000), posterior medians and
68%/95% credible intervals, single-channel vs joint comparisons, per-object vs universal alpha_hat_2,
EOS-marginalized vs fixed-EOS posteriors, and log-uniform vs linear-uniform prior sensitivity.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import json
import math
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from tal_multichannel_model import TALMultiChannelModel, X_B1


def stretch_move_ensemble(logpost_fn, p0, n_burn=800, n_steps=2000, a=2.0, seed=42):
    """Goodman & Weare (2010) Affine-Invariant Ensemble Sampler in pure numpy.
    Uses red-black parallel half-ensemble updates for exact detailed balance.
    Returns chain of shape (n_steps, n_walkers, ndim) and acceptance fraction.
    """
    rng = np.random.default_rng(seed)
    pos = np.array(p0, dtype=float, copy=True)
    n_walkers, ndim = pos.shape
    half = n_walkers // 2
    lp = np.array([logpost_fn(pos[k]) for k in range(n_walkers)], dtype=float)

    total = n_burn + n_steps
    chain = np.empty((n_steps, n_walkers, ndim), dtype=float)
    n_acc = 0
    n_prop = 0

    for step in range(total):
        for grp in (0, 1):
            if grp == 0:
                active = range(0, half)
                comp_lo, comp_hi = half, n_walkers
            else:
                active = range(half, n_walkers)
                comp_lo, comp_hi = 0, half

            for k in active:
                j = int(rng.integers(comp_lo, comp_hi))
                u = rng.random()
                z = ((a - 1.0) * u + 1.0) ** 2 / a
                prop = pos[j] + z * (pos[k] - pos[j])
                lp_prop = logpost_fn(prop)
                n_prop += 1
                if np.isfinite(lp_prop):
                    log_acc = (ndim - 1) * math.log(z) + (lp_prop - lp[k])
                    if log_acc >= 0.0 or math.log(rng.random()) < log_acc:
                        pos[k] = prop
                        lp[k] = lp_prop
                        n_acc += 1
        if step >= n_burn:
            chain[step - n_burn] = pos

    return chain, float(n_acc / max(n_prop, 1))


def split_rhat(chains_4):
    """Compute Gelman-Rubin split-R-hat across independent chains.
    chains_4: list of M arrays each of shape (N_samples, ndim) -> splits each into 2 halves => 2M chains.
    """
    split = []
    for c in chains_4:
        n = c.shape[0]
        h = n // 2
        split.append(c[:h])
        split.append(c[h : 2 * h])
    arr = np.asarray(split, dtype=float)  # (m, n, d)
    m, n, d = arr.shape
    chain_means = np.mean(arr, axis=1)  # (m, d)
    chain_vars = np.var(arr, axis=1, ddof=1)  # (m, d)
    W = np.mean(chain_vars, axis=0)
    B = n * np.var(chain_means, axis=0, ddof=1)
    var_hat = ((n - 1.0) / n) * W + (1.0 / n) * B
    rhat = np.sqrt(np.maximum(var_hat / np.maximum(W, 1e-30), 1.0))
    return rhat


def estimate_ess_ensemble(chains_4_raw):
    """Compute integrated autocorrelation time tau_int (Sokal window) and ESS across
    all walkers and 4 independent ensembles.
    chains_4_raw: list of 4 arrays each of shape (n_steps, n_walkers, ndim).
    """
    n_chains = len(chains_4_raw)
    n_steps, n_walkers, ndim = chains_4_raw[0].shape
    ess_out = np.zeros(ndim, dtype=float)
    tau_out = np.zeros(ndim, dtype=float)
    for d in range(ndim):
        # Average normalized ACF across walkers & chains via FFT
        acf_sum = np.zeros(n_steps, dtype=float)
        cnt = 0
        nfft = 1 << (2 * n_steps - 1).bit_length()
        for c in chains_4_raw:
            for w in range(n_walkers):
                x = c[:, w, d] - np.mean(c[:, w, d])
                v = np.dot(x, x)
                if v <= 1e-30:
                    continue
                fx = np.fft.rfft(x, n=nfft)
                ac = np.fft.irfft(fx * np.conj(fx), n=nfft)[:n_steps]
                acf_sum += ac / ac[0]
                cnt += 1
        acf = acf_sum / max(cnt, 1)
        # Initial positive sequence / Sokal window (c=5)
        tau = 1.0
        for lag in range(1, n_steps // 2):
            if acf[lag] <= 0.0:
                break
            tau += 2.0 * acf[lag]
            if lag >= 5.0 * tau:
                break
        tau = max(tau, 1.0)
        tau_out[d] = tau
        ess_out[d] = (n_chains * n_walkers * n_steps) / tau
    return ess_out, tau_out


def summarize_samples(flat, param_names):
    out = {}
    for i, name in enumerate(param_names):
        x = flat[:, i]
        q025, q05, q16, q50, q84, q95, q975 = np.percentile(x, [2.5, 5.0, 16.0, 50.0, 84.0, 95.0, 97.5])
        out[name] = {
            "mean": float(np.mean(x)),
            "std": float(np.std(x)),
            "q025": float(q025),
            "q05": float(q05),
            "q16": float(q16),
            "median": float(q50),
            "q84": float(q84),
            "q95": float(q95),
            "q975": float(q975),
        }
    return out


def init_walkers_branch_b(center, spread, n_walkers, seed, logpost_fn):
    rng = np.random.default_rng(seed)
    ndim = len(center)
    p0 = []
    attempts = 0
    while len(p0) < n_walkers and attempts < 50000:
        attempts += 1
        cand = center + spread * rng.standard_normal(ndim)
        if cand[1] < cand[0]:
            cand[1] = cand[0] + abs(rng.normal(0.3, 0.3))
        if np.isfinite(logpost_fn(cand)):
            p0.append(cand)
    assert len(p0) == n_walkers, f"Failed to initialize {n_walkers} walkers (got {len(p0)})"
    return np.array(p0, dtype=float)


def init_walkers_branch_a(center, spread, n_walkers, seed, logpost_fn):
    rng = np.random.default_rng(seed)
    ndim = len(center)
    p0 = []
    attempts = 0
    while len(p0) < n_walkers and attempts < 50000:
        attempts += 1
        cand = center + spread * rng.standard_normal(ndim)
        if np.isfinite(logpost_fn(cand)):
            p0.append(cand)
    assert len(p0) == n_walkers, f"Failed to initialize {n_walkers} walkers (got {len(p0)})"
    return np.array(p0, dtype=float)


def run_4chain_config(label, logpost_fn, param_names, init_fn, center, spread,
                      n_walkers=20, n_burn=700, n_steps=1800, base_seed=1000):
    t0 = time.time()
    raw_chains = []
    flat_chains = []
    accs = []
    for cid in range(4):
        p0 = init_fn(center, spread, n_walkers, base_seed + cid * 97, logpost_fn)
        ch, acc = stretch_move_ensemble(logpost_fn, p0, n_burn=n_burn, n_steps=n_steps, a=2.0, seed=base_seed + cid * 131 + 17)
        raw_chains.append(ch)
        flat_chains.append(ch.reshape(-1, len(param_names)))
        accs.append(acc)
    rhat = split_rhat(flat_chains)
    ess, tau = estimate_ess_ensemble(raw_chains)
    all_flat = np.vstack(flat_chains)
    stats = summarize_samples(all_flat, param_names)
    elapsed = time.time() - t0
    print(f"[{label}] {elapsed:.1f}s | acc={np.mean(accs):.3f} | max Rhat={np.max(rhat):.4f} | min ESS={np.min(ess):.0f}")
    return {
        "label": label,
        "n_chains": 4,
        "n_walkers": n_walkers,
        "n_burn": n_burn,
        "n_steps": n_steps,
        "total_samples": int(all_flat.shape[0]),
        "mean_acceptance": float(np.mean(accs)),
        "rhat": {k: float(v) for k, v in zip(param_names, rhat)},
        "max_rhat": float(np.max(rhat)),
        "ess": {k: float(v) for k, v in zip(param_names, ess)},
        "min_ess": float(np.min(ess)),
        "tau_int": {k: float(v) for k, v in zip(param_names, tau)},
        "summary": stats,
        "elapsed_s": float(elapsed),
    }, all_flat, raw_chains


def main():
    t_start = time.time()
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    model = TALMultiChannelModel()

    pnames_b = ["log10_c14", "log10_c1", "log10_xrel", "M_B1937", "M_J1744"]
    pnames_a = ["log10_ab", "log10_xrel", "log10_c14", "M_B1937", "M_J1744"]

    center_b = np.array([-7.2, -5.5, -1.5, 1.45, 1.45])
    spread_b = np.array([0.8, 0.8, 0.8, 0.12, 0.12])

    center_b_gen = np.array([-9.5, -6.5, -2.5, 1.45, 1.45])
    spread_b_gen = np.array([0.6, 0.8, 0.7, 0.12, 0.12])

    center_a = np.array([2.2, -1.0, -7.5, 1.45, 1.45])
    spread_a = np.array([0.7, 0.8, 0.8, 0.12, 0.12])

    results = {}
    samples_save = {}

    # 1. Branch B Joint (All 4 channels, per-object MSP bounds, tuned c2, EOS-marginalized, log-uniform)
    res, flat, raw = run_4chain_config(
        "branch_b_joint_per_object_tuned",
        lambda th: model.branch_b_logpost(th, msp_mode="per_object", c2_mode="tuned", prior_type="log_uniform"),
        pnames_b, init_walkers_branch_b, center_b, spread_b, n_walkers=28, n_burn=1000, n_steps=4000, base_seed=2026
    )
    results["branch_b_joint_per_object_tuned"] = res
    samples_save["b_joint_per_obj"] = flat[::8]
    samples_save["b_joint_trace_c14"] = np.array([c[:, 0, 0] for c in raw])
    samples_save["b_joint_trace_xrel"] = np.array([c[:, 0, 2] for c in raw])

    # 2. Branch B Joint with Universal alpha_hat_2 (1.6e-9)
    res, flat, _ = run_4chain_config(
        "branch_b_joint_universal_tuned",
        lambda th: model.branch_b_logpost(th, msp_mode="universal", c2_mode="tuned", prior_type="log_uniform"),
        pnames_b, init_walkers_branch_b, np.array([-8.0, -6.0, -2.5, 1.45, 1.45]), spread_b,
        n_walkers=28, n_burn=1000, n_steps=4000, base_seed=2126
    )
    results["branch_b_joint_universal_tuned"] = res
    samples_save["b_joint_univ"] = flat[::8]

    # 3. Branch B Joint with Generic c_2 = 1e-4 (solar-system |alpha_2| < 2e-9 active)
    res, flat, _ = run_4chain_config(
        "branch_b_joint_per_object_generic_c2",
        lambda th: model.branch_b_logpost(th, msp_mode="per_object", c2_mode="generic", prior_type="log_uniform"),
        pnames_b, init_walkers_branch_b, center_b_gen, spread_b_gen,
        n_walkers=28, n_burn=1000, n_steps=4000, base_seed=2226
    )
    results["branch_b_joint_per_object_generic_c2"] = res
    samples_save["b_joint_gen_c2"] = flat[::8]

    # 4. Branch B Single-Channel: Ch1 (Isolated MSPs only, per-object)
    res, flat, _ = run_4chain_config(
        "branch_b_ch1_msp_only",
        lambda th: model.branch_b_logpost(th, msp_mode="per_object", c2_mode="tuned", channels=("ch1", "ch3")),
        pnames_b, init_walkers_branch_b, center_b, spread_b,
        n_walkers=28, n_burn=1000, n_steps=3600, base_seed=2326
    )
    results["branch_b_ch1_msp_only"] = res
    samples_save["b_ch1_only"] = flat[::8]

    # 5. Branch B Single-Channel: Ch2 + Ch4 (Binary pulsars + PPN only, no isolated MSPs)
    res, flat, _ = run_4chain_config(
        "branch_b_ch2_ch4_binary_ppn_only",
        lambda th: model.branch_b_logpost(th, msp_mode="per_object", c2_mode="tuned", channels=("ch2", "ch3", "ch4")),
        pnames_b, init_walkers_branch_b, center_b, spread_b,
        n_walkers=28, n_burn=1000, n_steps=3600, base_seed=2426
    )
    results["branch_b_ch2_ch4_binary_ppn_only"] = res
    samples_save["b_ch2_ch4_only"] = flat[::8]

    # 6. Branch B Prior Sensitivity: Linear-Uniform prior vs Log-Uniform prior
    res, flat, _ = run_4chain_config(
        "branch_b_joint_per_object_linear_prior",
        lambda th: model.branch_b_logpost(th, msp_mode="per_object", c2_mode="tuned", prior_type="linear_uniform"),
        pnames_b, init_walkers_branch_b, np.array([-5.8, -3.8, -1.2, 1.45, 1.45]), np.array([0.4, 0.4, 0.4, 0.12, 0.12]),
        n_walkers=28, n_burn=1000, n_steps=4000, base_seed=2526
    )
    results["branch_b_joint_per_object_linear_prior"] = res
    samples_save["b_joint_lin_prior"] = flat[::8]

    # 7. Branch B Fixed-EOS comparisons (APR, SLy4, BSk24, DD2)
    fixed_eos_res = {}
    for idx_e, eos_name in enumerate(["APR", "SLy4", "BSk24", "DD2"]):
        res, _, _ = run_4chain_config(
            f"branch_b_fixed_{eos_name}",
            lambda th, en=eos_name: model.branch_b_logpost(th, msp_mode="per_object", c2_mode="tuned", fixed_eos=en),
            pnames_b, init_walkers_branch_b, center_b, spread_b,
            n_walkers=24, n_burn=1000, n_steps=3600, base_seed=2600 + idx_e * 100
        )
        fixed_eos_res[eos_name] = res
    results["branch_b_fixed_eos"] = fixed_eos_res

    # 8. Branch A Admixture Joint (per-object MSP bounds)
    res, flat, _ = run_4chain_config(
        "branch_a_admix_joint_per_object",
        lambda th: model.branch_a_logpost(th, msp_mode="per_object", prior_type="log_uniform"),
        pnames_a, init_walkers_branch_a, center_a, spread_a,
        n_walkers=28, n_burn=1000, n_steps=4000, base_seed=3026
    )
    results["branch_a_admix_joint_per_object"] = res
    samples_save["a_joint_per_obj"] = flat[::8]

    # 9. Branch A Admixture Joint (universal alpha_hat_2)
    res, flat, _ = run_4chain_config(
        "branch_a_admix_joint_universal",
        lambda th: model.branch_a_logpost(th, msp_mode="universal", prior_type="log_uniform"),
        pnames_a, init_walkers_branch_a, np.array([2.8, -1.5, -7.5, 1.45, 1.45]), spread_a,
        n_walkers=28, n_burn=1000, n_steps=4000, base_seed=3126
    )
    results["branch_a_admix_joint_universal"] = res
    samples_save["a_joint_univ"] = flat[::8]

    # 10. Branch A Admixture at benchmark x_TAL = x_b1 (4D: log10_ab, log10_c14, M1, M2) -> exact 95% lower bound on a/b!
    pnames_ab1 = ["log10_ab", "log10_c14", "M_B1937", "M_J1744"]
    res, flat, _ = run_4chain_config(
        "branch_a_admix_at_xb1_per_object",
        lambda th: model.branch_a_logpost([th[0], 0.0, th[1], th[2], th[3]], msp_mode="per_object"),
        pnames_ab1, init_walkers_branch_a, np.array([2.2, -7.5, 1.45, 1.45]), np.array([0.4, 0.8, 0.12, 0.12]),
        n_walkers=24, n_burn=1000, n_steps=3600, base_seed=3226
    )
    results["branch_a_admix_at_xb1_per_object"] = res
    samples_save["a_xb1_per_obj"] = flat[::8]

    res, flat, _ = run_4chain_config(
        "branch_a_admix_at_xb1_universal",
        lambda th: model.branch_a_logpost([th[0], 0.0, th[1], th[2], th[3]], msp_mode="universal"),
        pnames_ab1, init_walkers_branch_a, np.array([3.2, -7.5, 1.45, 1.45]), np.array([0.3, 0.8, 0.12, 0.12]),
        n_walkers=24, n_burn=1000, n_steps=3600, base_seed=3326
    )
    results["branch_a_admix_at_xb1_universal"] = res
    samples_save["a_xb1_univ"] = flat[::8]

    # Save summary JSON and compressed posterior samples
    results["meta"] = {
        "x_b1": X_B1,
        "total_runtime_s": float(time.time() - t_start),
        "eos_names": model.eos_names,
        "eos_weights": {e: float(w) for e, w in zip(model.eos_names, model.eos_weights)},
    }
    with open(os.path.join(ROOT, "results", "bayesian_mcmc_summary.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    np.savez_compressed(os.path.join(ROOT, "results", "posterior_samples.npz"), **samples_save)
    print(f"\nSaved bayesian_mcmc_summary.json and posterior_samples.npz in {time.time() - t_start:.1f}s.")


if __name__ == "__main__":
    main()
