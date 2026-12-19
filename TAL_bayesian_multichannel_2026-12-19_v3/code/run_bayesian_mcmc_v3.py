#!/usr/bin/env python3
"""run_bayesian_mcmc_v3.py — Pure numpy/scipy 4-chain affine-invariant ensemble MCMC
(Goodman & Weare 2010) for Joint Multi-Channel Bayesian Inference of TAL-Einstein-Aether
Neutron-Star Observables (v3: EOS-specific signed 2D response + component-level nuisances).

Produces:
  results/bayesian_mcmc_summary_v3.json
  results/posterior_samples_v3.npz

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import time
import json
import math
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from tal_multichannel_model_v3 import TALMultiChannelModelV3, X_B1

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES_DIR = os.path.join(ROOT, "results")


def split_rhat(chains_3d):
    """Split Gelman-Rubin R-hat for shape (n_chains, n_samples, n_dim)."""
    n_c, n_s, n_d = chains_3d.shape
    half = n_s // 2
    splits = np.concatenate([chains_3d[:, :half, :], chains_3d[:, half:2 * half, :]], axis=0)
    m, n, _ = splits.shape
    chain_means = np.mean(splits, axis=1)
    chain_vars = np.var(splits, axis=1, ddof=1)
    W = np.mean(chain_vars, axis=0)
    B = n * np.var(chain_means, axis=0, ddof=1)
    var_hat = ((n - 1.0) / n) * W + (1.0 / n) * B
    return np.sqrt(np.maximum(var_hat / np.maximum(W, 1e-30), 1.0))


def run_affine_ensemble(log_prob_fn, init_center, init_scale, n_chains=4, n_walkers=32, n_burn=1000, n_steps=4500, seed=20261219, a_stretch=2.0):
    """4 independent chains of Goodman-Weare stretch-move ensemble MCMC."""
    ndim = len(init_center)
    rng = np.random.default_rng(seed)
    all_chains = np.zeros((n_chains, n_steps * n_walkers, ndim), dtype=float)
    acc_rates = []
    half = n_walkers // 2

    for c in range(n_chains):
        pos = np.zeros((n_walkers, ndim), dtype=float)
        lp = np.full(n_walkers, -np.inf, dtype=float)
        for w in range(n_walkers):
            for _ in range(500):
                cand = init_center + rng.normal(0.0, init_scale)
                val = log_prob_fn(cand)
                if np.isfinite(val):
                    pos[w] = cand
                    lp[w] = val
                    break
            else:
                raise RuntimeError(f"Failed to initialize walker {w} in chain {c}")

        accepted = 0
        total_moves = 0
        chain_store = np.zeros((n_steps, n_walkers, ndim), dtype=float)

        for step in range(n_burn + n_steps):
            for g in (0, 1):
                if g == 0:
                    active = range(0, half)
                    comp = pos[half:n_walkers]
                else:
                    active = range(half, n_walkers)
                    comp = pos[0:half]
                n_comp = comp.shape[0]
                for w in active:
                    j = rng.integers(0, n_comp)
                    u = rng.random()
                    z = ((a_stretch - 1.0) * u + 1.0) ** 2 / a_stretch
                    prop = comp[j] + z * (pos[w] - comp[j])
                    lp_prop = log_prob_fn(prop)
                    total_moves += 1
                    if np.isfinite(lp_prop):
                        log_acc = (ndim - 1.0) * math.log(z) + lp_prop - lp[w]
                        if log_acc >= 0.0 or math.log(rng.random()) < log_acc:
                            pos[w] = prop
                            lp[w] = lp_prop
                            accepted += 1
            if step >= n_burn:
                chain_store[step - n_burn] = pos

        acc_rates.append(accepted / max(total_moves, 1))
        all_chains[c] = chain_store.reshape(n_steps * n_walkers, ndim)

    reshaped = all_chains.reshape(n_chains, n_steps, n_walkers, ndim)
    rhat = split_rhat(all_chains)
    ess_exact = np.zeros(ndim, dtype=float)
    for d in range(ndim):
        taus = []
        for c in range(n_chains):
            acf_mean = np.zeros(n_steps, dtype=float)
            valid_w = 0
            for w in range(n_walkers):
                x = reshaped[c, :, w, d]
                x = x - np.mean(x)
                v = np.dot(x, x) / n_steps
                if v <= 1e-30:
                    continue
                nfft = 1 << (2 * n_steps - 1).bit_length()
                fx = np.fft.rfft(x, n=nfft)
                acf_mean += np.fft.irfft(fx * np.conj(fx), n=nfft)[:n_steps] / (n_steps * v)
                valid_w += 1
            if valid_w > 0:
                acf_mean /= valid_w
                tau = 1.0
                for k in range(1, min(n_steps // 2, 1000), 2):
                    s = acf_mean[k] + (acf_mean[k + 1] if k + 1 < n_steps else 0.0)
                    if s <= 0.0:
                        break
                    tau += 2.0 * s
                taus.append(max(tau, 1.0))
        tau_avg = float(np.mean(taus)) if taus else 1.0
        ess_exact[d] = (n_chains * n_walkers * n_steps) / tau_avg

    flat = all_chains.reshape(-1, ndim)
    return flat, rhat, ess_exact, float(np.mean(acc_rates))


def summarize_samples(flat, names, rhat, ess, acc, label):
    summary = {}
    for i, nm in enumerate(names):
        col = flat[:, i]
        qs = np.quantile(col, [0.025, 0.05, 0.16, 0.50, 0.84, 0.95, 0.975])
        summary[nm] = {
            "mean": float(np.mean(col)),
            "std": float(np.std(col, ddof=1)),
            "q025": float(qs[0]),
            "q05": float(qs[1]),
            "q16": float(qs[2]),
            "median": float(qs[3]),
            "q84": float(qs[4]),
            "q95": float(qs[5]),
            "q975": float(qs[6]),
        }
    return {
        "label": label,
        "total_samples": int(flat.shape[0]),
        "mean_acceptance": acc,
        "rhat": {nm: float(rhat[i]) for i, nm in enumerate(names)},
        "max_rhat": float(np.max(rhat)),
        "ess": {nm: float(ess[i]) for i, nm in enumerate(names)},
        "min_ess": float(np.min(ess)),
        "summary": summary,
    }


def _run_one_job(spec):
    label, branch, kwargs, center, scale, names, nw, nb, ns, seed, save_flag = spec
    m = TALMultiChannelModelV3()
    ts = time.time()
    if branch == "B":
        fn = lambda th: m.log_posterior_branch_b(th, **kwargs)
    else:
        fn = lambda th: m.log_posterior_branch_a(th, **kwargs)
    flat, rhat, ess, acc = run_affine_ensemble(
        fn, np.asarray(center, dtype=float), np.asarray(scale, dtype=float),
        n_chains=4, n_walkers=nw, n_burn=nb, n_steps=ns, seed=seed,
    )
    res = summarize_samples(flat, names, rhat, ess, acc, label)
    res["runtime_s"] = time.time() - ts
    thinned = None
    if save_flag:
        stride = max(1, flat.shape[0] // 40000)
        thinned = flat[::stride].astype(np.float32)
    return label, res, thinned


def main():
    t0 = time.time()
    m = TALMultiChannelModelV3()
    os.makedirs(RES_DIR, exist_ok=True)
    # Also ensure accuracy & root-sensitivity audits are generated cleanly
    m.run_accuracy_and_root_audits(out_dir=RES_DIR)

    names_B_per = ["log10_c14", "log10_c1", "log10_xrel", "M1", "M2", "kappa_s", "delta_sc", "delta_ae"]
    names_B_uni = ["log10_c14", "log10_c1", "log10_xrel", "kappa_s", "delta_sc", "delta_ae"]
    c_B_per = [-8.5, -5.0, -2.0, 1.4, 1.4, 1.0, 0.0, 0.0]
    s_B_per = [0.5, 0.6, 0.5, 0.08, 0.08, 0.08, 0.008, 0.008]
    c_B_uni = [-8.5, -5.0, -2.0, 1.0, 0.0, 0.0]
    s_B_uni = [0.5, 0.6, 0.5, 0.08, 0.008, 0.008]

    names_A_per = ["log10_ab", "log10_xrel", "log10_c14", "log10_c1", "M1", "M2", "kappa_s", "delta_sc", "delta_ae"]
    names_A_uni = ["log10_ab", "log10_xrel", "log10_c14", "log10_c1", "kappa_s", "delta_sc", "delta_ae"]
    c_A_per = [2.2, -1.5, -8.5, -5.0, 1.4, 1.4, 1.0, 0.0, 0.0]
    s_A_per = [0.4, 0.5, 0.5, 0.6, 0.08, 0.08, 0.08, 0.006, 0.008]
    c_A_uni = [2.2, -1.5, -8.5, -5.0, 1.0, 0.0, 0.0]
    s_A_uni = [0.4, 0.5, 0.5, 0.6, 0.08, 0.006, 0.008]

    names_A1_per = ["log10_ab", "log10_c14", "log10_c1", "M1", "M2", "kappa_s", "delta_sc", "delta_ae"]
    names_A1_uni = ["log10_ab", "log10_c14", "log10_c1", "kappa_s", "delta_sc", "delta_ae"]
    c_A1_per = [3.2, -8.5, -5.0, 1.4, 1.4, 1.0, 0.0, 0.0]
    s_A1_per = [0.25, 0.5, 0.6, 0.08, 0.08, 0.08, 0.006, 0.008]
    c_A1_uni = [3.2, -8.5, -5.0, 1.0, 0.0, 0.0]
    s_A1_uni = [0.25, 0.5, 0.6, 0.08, 0.006, 0.008]

    jobs = [
        # Core v3 Branch B runs
        ("branch_b_joint_per_object_tuned", "B", dict(model_mode="per_object", c2_mode="tuned", ppn_mode="solar_only_v2"), c_B_per, s_B_per, names_B_per, 32, 1000, 4500, 1001, True),
        ("branch_b_joint_universal_common_data_tuned", "B", dict(model_mode="universal_common_data", c2_mode="tuned", ppn_mode="solar_only_v2"), c_B_uni, s_B_uni, names_B_uni, 32, 1000, 4500, 1002, True),
        ("branch_b_joint_per_object_generic_c2", "B", dict(model_mode="per_object", c2_mode="generic", ppn_mode="solar_only_v2"), c_B_per, s_B_per, names_B_per, 32, 1000, 4500, 1003, True),
        ("branch_b_joint_per_object_generic_c2_cons4e7", "B", dict(model_mode="per_object", c2_mode="generic", ppn_mode="solar_conservative_4e7"), c_B_per, s_B_per, names_B_per, 32, 1000, 4200, 1004, False),
        # B01 audit
        ("branch_b_audit_B01_v1_double_counted_generic_c2", "B", dict(model_mode="per_object", c2_mode="generic", ppn_mode="v1_legacy_double_counted"), [-9.2, -5.0, -2.5, 1.4, 1.4, 1.0, 0.0, 0.0], s_B_per, names_B_per, 32, 1000, 4200, 1005, True),
        # B02 audit
        ("branch_b_audit_B02_gaussian_msp_tuned", "B", dict(model_mode="per_object", c2_mode="tuned", ppn_mode="solar_only_v2", like_kind="gaussian_v1_audit"), c_B_per, s_B_per, names_B_per, 32, 1000, 4200, 1006, True),
        # B04 audits
        ("branch_b_audit_B04_uniform_eos_tuned", "B", dict(model_mode="per_object", c2_mode="tuned", ppn_mode="solar_only_v2", eos_weight_mode="uniform"), c_B_per, s_B_per, names_B_per, 32, 1000, 4200, 1007, False),
        ("branch_b_audit_B04_weak_field_sens_tuned", "B", dict(model_mode="per_object", c2_mode="tuned", ppn_mode="solar_only_v2", marginalize_kappa_s=False), c_B_per, s_B_per, names_B_per, 32, 1000, 4200, 1008, False),
        # Single-channel and prior ablations
        ("branch_b_ch1_msp_only", "B", dict(model_mode="per_object", c2_mode="tuned", use_ch1=True, use_ch2=False, use_ch4=False), c_B_per, s_B_per, names_B_per, 32, 1000, 4200, 1009, True),
        ("branch_b_ch2_ch4_binary_ppn_only", "B", dict(model_mode="per_object", c2_mode="tuned", use_ch1=False, use_ch2=True, use_ch4=True), c_B_per, s_B_per, names_B_per, 32, 1000, 4200, 1010, True),
        ("branch_b_joint_per_object_linear_prior", "B", dict(model_mode="per_object", c2_mode="tuned", prior_type="linear_uniform"), [-6.0, -4.0, -0.3, 1.4, 1.4, 1.0, 0.0, 0.0], s_B_per, names_B_per, 32, 1000, 4500, 1011, False),
        # V3-2 ablation: multiplicative delta_mod on Branch B generic c2 (cancellation-root test)
        ("branch_b_ablation_v2_mult_generic_c2", "B", dict(model_mode="per_object", c2_mode="generic", ppn_mode="solar_only_v2", nuisance_mode="multiplicative_v2_ablation"), c_B_per, s_B_per, names_B_per, 32, 1000, 4500, 1012, False),
        # Core v3 Branch A runs
        ("branch_a_admix_joint_per_object", "A", dict(model_mode="per_object", fix_xrel_1=False), c_A_per, s_A_per, names_A_per, 32, 1000, 4500, 2001, True),
        ("branch_a_admix_joint_universal_common_data", "A", dict(model_mode="universal_common_data", fix_xrel_1=False), c_A_uni, s_A_uni, names_A_uni, 32, 1000, 4500, 2002, True),
        ("branch_a_admix_at_xb1_per_object", "A", dict(model_mode="per_object", fix_xrel_1=True), c_A1_per, s_A1_per, names_A1_per, 32, 1000, 4500, 2003, True),
        ("branch_a_admix_at_xb1_universal_common_data", "A", dict(model_mode="universal_common_data", fix_xrel_1=True), c_A1_uni, s_A1_uni, names_A1_uni, 32, 1000, 4500, 2004, True),
        # V3-2 ablation: multiplicative delta_mod on Branch A at x_TAL = x_b1 (across a/b* ~ 1950 root)
        ("branch_a_ablation_v2_mult_at_xb1_per_object", "A", dict(model_mode="per_object", fix_xrel_1=True, nuisance_mode="multiplicative_v2_ablation"), c_A1_per, s_A1_per, names_A1_per, 32, 1000, 4500, 2005, True),
    ]

    n_workers = min(len(jobs), max(1, (os.cpu_count() or 4) - 1))
    print(f"Launching {len(jobs)} 4-chain ensemble MCMC runs across {n_workers} workers...", flush=True)

    results = {}
    saved_samples = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for label, res, thinned in ex.map(_run_one_job, jobs):
            results[label] = res
            if thinned is not None:
                saved_samples[label] = thinned
            print(
                f"[{label:48s}] max_Rhat={res['max_rhat']:.5f} min_ESS={res['min_ess']:8.1f} acc={res['mean_acceptance']:.3f} ({res['runtime_s']:.1f}s)",
                flush=True,
            )

    results["meta"] = {
        "version": "v3",
        "x_b1": X_B1,
        "total_runtime_s": time.time() - t0,
        "eos_names": m.eos_names,
        "eos_weights_gw170817_j0740": {e: float(w) for e, w in zip(m.eos_names, m.eos_weights_gw)},
        "error_budget": m.error_budget,
    }

    with open(os.path.join(RES_DIR, "bayesian_mcmc_summary_v3.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    np.savez_compressed(os.path.join(RES_DIR, "posterior_samples_v3.npz"), **saved_samples)
    print(f"ALL 17 MCMC RUNS DONE in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
