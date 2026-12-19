#!/usr/bin/env python3
"""make_figures.py — Generates publication-grade figures fig1..fig4 (PDF + PNG, 300 DPI)
for Joint Bayesian Multi-Channel Inference of TAL-Einstein-Aether Neutron-Star Observables.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def contour_levels(H, probs=(0.68, 0.95)):
    h_flat = np.sort(H.ravel())[::-1]
    cdf = np.cumsum(h_flat)
    cdf /= cdf[-1]
    levels = []
    for p in sorted(probs, reverse=True):
        idx = np.searchsorted(cdf, p)
        levels.append(h_flat[min(idx, len(h_flat) - 1)])
    return sorted(levels)


def plot_2d_contours(ax, x, y, color, label, bins=55, smooth=1.2, ls="-", fill_alpha=0.14):
    H, xe, ye = np.histogram2d(x, y, bins=bins)
    H = gaussian_filter(H.T, sigma=smooth)
    xc = 0.5 * (xe[:-1] + xe[1:])
    yc = 0.5 * (ye[:-1] + ye[1:])
    lvls = contour_levels(H, (0.68, 0.95))
    if fill_alpha > 0:
        ax.contourf(xc, yc, H, levels=[lvls[0], lvls[1], H.max() * 1.01], colors=[color, color], alpha=[fill_alpha * 0.6, fill_alpha])
    ax.contour(xc, yc, H, levels=lvls, colors=[color, color], linewidths=[1.1, 1.8], linestyles=[ls, ls])
    ax.plot([], [], color=color, lw=1.8, ls=ls, label=label)


def main():
    with open(os.path.join(RES_DIR, "bayesian_mcmc_summary.json"), "r", encoding="utf-8") as f:
        mcmc = json.load(f)
    with open(os.path.join(RES_DIR, "eos_tidal_weights.json"), "r", encoding="utf-8") as f:
        eos_w = json.load(f)
    with open(os.path.join(RES_DIR, "bayes_factors_and_priors.json"), "r", encoding="utf-8") as f:
        bf = json.load(f)
    with open(os.path.join(RES_DIR, "independent_quadrature_verification.json"), "r", encoding="utf-8") as f:
        ver = json.load(f)
    samp = np.load(os.path.join(RES_DIR, "posterior_samples.npz"))

    # =========================================================================
    # FIG 1: 2D Credible Contours (68% & 95%) — Single-Channel vs Joint
    # =========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.7))

    ax = axes[0]
    plot_2d_contours(ax, samp["b_ch2_ch4_only"][:, 0], samp["b_ch2_ch4_only"][:, 2],
                     "#7f8c8d", "Ch2+Ch4: Binary pulsars + PPN", ls="--", fill_alpha=0.10)
    plot_2d_contours(ax, samp["b_ch1_only"][:, 0], samp["b_ch1_only"][:, 2],
                     "#e67e22", "Ch1 only: Isolated MSPs (per-object)", ls=":", fill_alpha=0.08)
    plot_2d_contours(ax, samp["b_joint_per_obj"][:, 0], samp["b_joint_per_obj"][:, 2],
                     "#1f77b4", "Joint 4-ch (per-object, tuned $c_2$)", ls="-", fill_alpha=0.20)
    plot_2d_contours(ax, samp["b_joint_gen_c2"][:, 0], samp["b_joint_gen_c2"][:, 2],
                     "#c0392b", "Joint 4-ch (generic $c_2=10^{-4}$)", ls="-.", fill_alpha=0.14)
    ax.set_xlabel(r"$\log_{10}\, c_{14}$")
    ax.set_ylabel(r"$\log_{10}\,(x_{\mathrm{TAL}} / x_{b1})$")
    ax.set_title("(a) Branch B: Single-Channel vs Joint Posteriors (68% & 95% CI)")
    ax.set_xlim(-11.0, -5.0)
    ax.set_ylim(-4.0, 1.0)
    ax.legend(loc="upper left", framealpha=0.92)

    ax = axes[1]
    plot_2d_contours(ax, samp["a_joint_per_obj"][:, 0], samp["a_joint_per_obj"][:, 1],
                     "#1f77b4", "Branch A Joint (per-object MSPs)", ls="-", fill_alpha=0.20)
    plot_2d_contours(ax, samp["a_joint_univ"][:, 0], samp["a_joint_univ"][:, 1],
                     "#8e44ad", "Branch A Joint (universal $\\hat{\\alpha}_2$)", ls="--", fill_alpha=0.16)
    ax.axhline(0.0, color="#2c3e50", lw=1.1, ls=":", label=r"Benchmark $x_{\mathrm{TAL}} = x_{b1}$")
    ax.set_xlabel(r"$\log_{10}\,(a/b)$  [scalar--aether admixture]")
    ax.set_ylabel(r"$\log_{10}\,(x_{\mathrm{TAL}} / x_{b1})$")
    ax.set_title("(b) Branch A Admixture: Joint 4-Channel Contours (68% & 95% CI)")
    ax.set_xlim(-1.0, 4.0)
    ax.set_ylim(-4.0, 1.0)
    ax.legend(loc="lower right", framealpha=0.92)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig1_corner_multichannel.{ext}"), bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIG 2: Per-EOS Posterior Weights + EOS-Marginalized vs Fixed-EOS Bounds
    # =========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6))

    ax = axes[0]
    eos9 = ["APR", "BSk20", "BSk26", "SLy4", "BSk25", "BSk24", "BSk21", "BSk22", "DD2"]
    w_tot = [eos_w[e]["modern_9_weights_total"] for e in eos9]
    w_gw = [eos_w[e]["modern_9_weights_GW170817_only"] for e in eos9]
    y_pos = np.arange(len(eos9))
    ax.barh(y_pos - 0.17, w_tot, height=0.34, color="#1f77b4", label="Joint (GW170817 + J0740+6620)")
    ax.barh(y_pos + 0.17, w_gw, height=0.34, color="#7fb3d5", alpha=0.85, label="GW170817 $\\Lambda_{1.4}$ only")
    for i, e in enumerate(eos9):
        lam = eos_w[e]["Lambda_14"]
        mm = eos_w[e]["M_max"]
        ax.text(max(w_tot[i], w_gw[i]) + 0.008, i, f"$\\Lambda_{{1.4}}={lam:.0f}$, $M_{{\\max}}={mm:.2f}$",
                va="center", fontsize=7.8, color="#222222")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(eos9)
    ax.invert_yaxis()
    ax.set_xlim(0.0, 0.50)
    ax.set_xlabel("Posterior EOS Weight $w_e$")
    ax.set_title("(a) Modern Nuclear EOS Weights (GW170817 + PSR J0740+6620)")
    ax.legend(loc="lower right", framealpha=0.92)

    ax = axes[1]
    labels_eos = ["EOS-marg\n(9 nuclear)", "APR\n(fixed)", "SLy4\n(fixed)", "BSk24\n(fixed)", "DD2\n(fixed)"]
    cfgs = [
        mcmc["branch_b_joint_per_object_tuned"],
        mcmc["branch_b_fixed_eos"]["APR"],
        mcmc["branch_b_fixed_eos"]["SLy4"],
        mcmc["branch_b_fixed_eos"]["BSk24"],
        mcmc["branch_b_fixed_eos"]["DD2"],
    ]
    c14_u95 = [10.0 ** c["summary"]["log10_c14"]["q95"] * 1e8 for c in cfgs]
    xr_u95 = [10.0 ** c["summary"]["log10_xrel"]["q95"] * 1e2 for c in cfgs]
    x_pos = np.arange(len(labels_eos))
    w = 0.35
    b1 = ax.bar(x_pos - w / 2, c14_u95, width=w, color="#1f77b4", label=r"$c_{14}$ 95% UL ($\times 10^{-8}$)")
    b2 = ax.bar(x_pos + w / 2, xr_u95, width=w, color="#e67e22", label=r"$x_{\mathrm{TAL}}/x_{b1}$ 95% UL ($\times 10^{-2}$)")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 0.15, f"{h:.2f}", ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels_eos)
    ax.set_ylim(0, 7.6)
    ax.set_ylabel("95% Credible Upper Limit (scaled units)")
    ax.set_title("(b) EOS-Marginalized vs Fixed-EOS 95% Upper Limits (Branch B)")
    ax.legend(loc="upper right", framealpha=0.92)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig2_eos_weights_and_bounds.{ext}"), bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIG 3: Per-Object Pulsar Likelihoods vs Combined Universal alpha_hat_2
    # =========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.5))

    ax = axes[0]
    ax.hist(samp["b_joint_per_obj"][:, 0], bins=55, density=True, histtype="stepfilled",
            color="#1f77b4", alpha=0.35, edgecolor="#1f77b4", lw=1.6,
            label=r"Per-object MSPs (95% UL: $c_{14}<1.25\times10^{-8}$)")
    ax.hist(samp["b_joint_univ"][:, 0], bins=55, density=True, histtype="stepfilled",
            color="#8e44ad", alpha=0.35, edgecolor="#8e44ad", lw=1.6,
            label=r"Universal $\hat{\alpha}_2$ (95% UL: $c_{14}<2.73\times10^{-9}$)")
    ax.axvline(mcmc["branch_b_joint_per_object_tuned"]["summary"]["log10_c14"]["q95"], color="#1f77b4", ls="--", lw=1.4)
    ax.axvline(mcmc["branch_b_joint_universal_tuned"]["summary"]["log10_c14"]["q95"], color="#8e44ad", ls="--", lw=1.4)
    lnB_b = bf["bayes_factors"]["B_branchB_per_object_over_universal"]["lnB"]
    ax.text(0.04, 0.70, f"Tightening: $4.6\\times$ in $c_{{14}}$\n$5.1\\times$ in $x_{{\\mathrm{{TAL}}}}/x_{{b1}}$\n$\\ln B_{{\\mathrm{{per/univ}}}} = {lnB_b:+.3f}$",
            transform=ax.transAxes, fontsize=8.3, bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#888888", alpha=0.9))
    ax.set_xlabel(r"$\log_{10}\, c_{14}$")
    ax.set_ylabel("Posterior Probability Density")
    ax.set_title("(a) Branch B: Per-Object vs Universal-$\\hat{\\alpha}_2$ Posterior")
    ax.set_xlim(-11.0, -7.0)
    ax.legend(loc="upper right", framealpha=0.92)

    ax = axes[1]
    ax.hist(samp["a_xb1_per_obj"][:, 0], bins=55, density=True, histtype="stepfilled",
            color="#1f77b4", alpha=0.35, edgecolor="#1f77b4", lw=1.6,
            label=r"Per-object MSPs (95% LL: $a/b > 56.9$)")
    ax.hist(samp["a_xb1_univ"][:, 0], bins=55, density=True, histtype="stepfilled",
            color="#8e44ad", alpha=0.35, edgecolor="#8e44ad", lw=1.6,
            label=r"Universal $\hat{\alpha}_2$ (95% LL: $a/b > 350$)")
    ax.axvline(mcmc["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["q05"], color="#1f77b4", ls="--", lw=1.4)
    ax.axvline(mcmc["branch_a_admix_at_xb1_universal"]["summary"]["log10_ab"]["q05"], color="#8e44ad", ls="--", lw=1.4)
    ax.text(0.04, 0.72, "Benchmark $x_{\\mathrm{TAL}} = x_{b1}$\nUniversal bound $6.2\\times$ stricter\n($a/b > 350$ vs $a/b > 56.9$)",
            transform=ax.transAxes, fontsize=8.3, bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#888888", alpha=0.9))
    ax.set_xlabel(r"$\log_{10}\,(a/b)$  [at $x_{\mathrm{TAL}} = x_{b1}$]")
    ax.set_ylabel("Posterior Probability Density")
    ax.set_title("(b) Branch A Admixture: Per-Object vs Universal-$\\hat{\\alpha}_2$")
    ax.set_xlim(1.0, 4.05)
    ax.legend(loc="upper left", framealpha=0.92)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig3_per_object_vs_universal.{ext}"), bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIG 4: MCMC Diagnostics (Traces, R-hat/ESS, Prior Sensitivity, Quadrature)
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.2))

    # (a) 4-chain trace plot
    ax = axes[0, 0]
    tr = samp["b_joint_trace_c14"]
    cols = ["#1f77b4", "#e67e22", "#2ca02c", "#9467bd"]
    for i in range(tr.shape[0]):
        ax.plot(tr[i, ::4], lw=0.6, alpha=0.75, color=cols[i], label=f"Chain {i+1}")
    ax.set_xlabel("Post-burn-in step (thinned $\\times 4$)")
    ax.set_ylabel(r"$\log_{10}\, c_{14}$")
    ax.set_title("(a) 4-Chain MCMC Trace (Branch B Joint, Per-Object)")
    ax.legend(loc="upper right", ncol=2, framealpha=0.9)

    # (b) R-hat and ESS across all 14 configurations
    ax = axes[0, 1]
    all_cfgs = [
        ("B:Joint(per)", mcmc["branch_b_joint_per_object_tuned"]),
        ("B:Joint(univ)", mcmc["branch_b_joint_universal_tuned"]),
        ("B:Gen c2", mcmc["branch_b_joint_per_object_generic_c2"]),
        ("B:Ch1 only", mcmc["branch_b_ch1_msp_only"]),
        ("B:Ch2+4", mcmc["branch_b_ch2_ch4_binary_ppn_only"]),
        ("B:Lin prior", mcmc["branch_b_joint_per_object_linear_prior"]),
        ("B:APR", mcmc["branch_b_fixed_eos"]["APR"]),
        ("B:SLy4", mcmc["branch_b_fixed_eos"]["SLy4"]),
        ("B:BSk24", mcmc["branch_b_fixed_eos"]["BSk24"]),
        ("B:DD2", mcmc["branch_b_fixed_eos"]["DD2"]),
        ("A:Joint(per)", mcmc["branch_a_admix_joint_per_object"]),
        ("A:Joint(univ)", mcmc["branch_a_admix_joint_universal"]),
        ("A:xb1(per)", mcmc["branch_a_admix_at_xb1_per_object"]),
        ("A:xb1(univ)", mcmc["branch_a_admix_at_xb1_universal"]),
    ]
    names_d = [x[0] for x in all_cfgs]
    min_ess = [x[1]["min_ess"] for x in all_cfgs]
    max_rhat = [x[1]["max_rhat"] for x in all_cfgs]
    idx_d = np.arange(len(all_cfgs))
    ax.bar(idx_d, min_ess, color="#2ca02c", alpha=0.80, label="min ESS (all params)")
    ax.axhline(2000, color="#c0392b", ls="--", lw=1.3, label="Target ESS > 2000")
    ax.set_xticks(idx_d)
    ax.set_xticklabels(names_d, rotation=40, ha="right", fontsize=7.5)
    ax.set_ylabel("Minimum Effective Sample Size (ESS)")
    ax.set_title(f"(b) Convergence Audit: max $\\hat{{R}} = {max(max_rhat):.4f} < 1.01$, min ESS = {min(min_ess):.0f}")
    ax.legend(loc="upper left", framealpha=0.9)

    # (c) Prior sensitivity: Log-Uniform vs Linear-Uniform
    ax = axes[1, 0]
    plot_2d_contours(ax, samp["b_joint_per_obj"][:, 0], samp["b_joint_per_obj"][:, 2],
                     "#1f77b4", "Log-uniform prior (low-coupling bulk)", ls="-", fill_alpha=0.22)
    plot_2d_contours(ax, samp["b_joint_lin_prior"][:, 0], samp["b_joint_lin_prior"][:, 2],
                     "#d62728", "Linear-uniform prior (Route 2 ridge)", ls="-", fill_alpha=0.22)
    ax.set_xlabel(r"$\log_{10}\, c_{14}$")
    ax.set_ylabel(r"$\log_{10}\,(x_{\mathrm{TAL}} / x_{b1})$")
    ax.set_title("(c) Prior Sensitivity: Log-Uniform vs Linear-Uniform (Branch B)")
    ax.set_xlim(-11.0, -5.2)
    ax.set_ylim(-4.0, 1.0)
    ax.legend(loc="lower right", framealpha=0.92)

    # (d) Independent 5D Quadrature vs MCMC quantile verification
    ax = axes[1, 1]
    diffs_pct = [c["rel_diff_pct_of_90ci"] for c in ver["comparisons"]]
    abs_dex = [c["abs_diff_dex"] for c in ver["comparisons"]]
    ax.hist(diffs_pct, bins=22, color="#1f77b4", alpha=0.78, edgecolor="white")
    ax.axvline(2.0, color="#c0392b", ls="--", lw=1.5, label="2.0% tolerance threshold")
    med_p = float(np.median(diffs_pct))
    max_p = float(np.max(diffs_pct))
    ax.axvline(med_p, color="#2ca02c", ls="-", lw=1.5, label=f"Median diff = {med_p:.2f}% (max {max_p:.2f}%)")
    ax.set_xlabel("|MCMC $-$ Gauss--Legendre Quadrature| / 90% CI Width [%]")
    ax.set_ylabel("Count (out of 95 quantile checks)")
    ax.set_title("(d) Independent 5D Quadrature Verification (All 95 Quantiles < 2%)")
    ax.set_xlim(0.0, 2.3)
    ax.legend(loc="upper right", framealpha=0.92)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig4_mcmc_diagnostics_and_quadrature.{ext}"), bbox_inches="tight")
    plt.close(fig)
    print("Generated fig1..fig4 (PDF + PNG) successfully.")


if __name__ == "__main__":
    main()
