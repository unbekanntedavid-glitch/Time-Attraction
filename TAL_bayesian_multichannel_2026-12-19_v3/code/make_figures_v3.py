#!/usr/bin/env python3
"""make_figures_v3.py — Publication-quality figures for the TAL Bayesian Multi-Channel v3 package.

Produces:
  figures/fig1_v3_accuracy_and_root_shift.png
  figures/fig2_branch_b_posteriors_v3.png
  figures/fig3_branch_a_admixture_v3.png
  figures/fig4_bayes_factors_v1_v2_v3.png
  figures/fig5_convergence_and_quadrature_v3.png

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import json
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from tal_multichannel_model_v3 import TALMultiChannelModelV3, F_2D_REF_HZ

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def load_results():
    with open(os.path.join(RES_DIR, "response_accuracy_audit_v3.json"), "r", encoding="utf-8") as f:
        acc = json.load(f)
    with open(os.path.join(RES_DIR, "cancellation_root_sensitivity_v3.json"), "r", encoding="utf-8") as f:
        roots = json.load(f)
    with open(os.path.join(RES_DIR, "bayesian_mcmc_summary_v3.json"), "r", encoding="utf-8") as f:
        mcmc = json.load(f)
    with open(os.path.join(RES_DIR, "independent_quadrature_verification_v3.json"), "r", encoding="utf-8") as f:
        quad = json.load(f)
    with open(os.path.join(RES_DIR, "bayes_factors_and_evidences_v3.json"), "r", encoding="utf-8") as f:
        bfs = json.load(f)
    with open(os.path.join(RES_DIR, "v1_v2_v3_comparison.json"), "r", encoding="utf-8") as f:
        comp = json.load(f)
    samples = np.load(os.path.join(RES_DIR, "posterior_samples_v3.npz"))
    return acc, roots, mcmc, quad, bfs, comp, samples


def fig1_accuracy_and_root_shift(m, acc, roots):
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.4))

    # --- Panel (a): v2 vs v3 relative error against bundled 2D 642 Hz references ---
    ax = axes[0, 0]
    ab_pos = [0.0, 10.0, 30.0, 100.0, 227.0, 500.0, 1000.0]
    x_idx = np.arange(len(ab_pos))
    om642 = 2.0 * math.pi * F_2D_REF_HZ
    sly_rows = sorted(m._admix_2d_raw["eos"]["SLy4"], key=lambda r: r["a_over_b"])
    sly_abs_map = {float(r["a_over_b"]): float(r["abs_alpha2hat"]) for r in sly_rows}
    sly_0 = sly_abs_map[0.0]

    colors = {"SLy4": "#1f77b4", "BSk24": "#2ca02c", "DD2": "#d62728"}
    for eos in ["SLy4", "BSk24", "DD2"]:
        rows = {float(r["a_over_b"]): float(r["alpha2hat"]) for r in m._admix_2d_raw["eos"][eos]}
        v2_errs = []
        v3_errs = []
        ie = m.eos_names.index(eos)
        for ab in ab_pos:
            ref = rows[ab]
            v2_pred = m.a2_branchA_14[eos] * (sly_abs_map[ab] / sly_0) * (1.0 + m.k4_14_si[eos] * om642 * om642)
            v3_pred = float(m.unified_alpha2_hat(0.0, 1.0, 1.4, F_2D_REF_HZ, branch="A", c2_mode="tuned", a_over_b=ab)[ie])
            v2_errs.append(abs(v2_pred - ref) / abs(ref) * 100.0)
            v3_errs.append(max(abs(v3_pred - ref) / abs(ref) * 100.0, 1e-4))
        ax.plot(x_idx, v2_errs, "o--", color=colors[eos], lw=1.6, ms=5, label=f"v2 {eos}")
        ax.plot(x_idx, v3_errs, "s-", color=colors[eos], lw=1.8, ms=4.5, alpha=0.85, label=f"v3 {eos} (<0.0002%)")

    # Add BSk24 LOO curve
    loo_errs = [acc["loo_bsk24_by_ab"][f"ab_{int(ab)}"] * 100.0 for ab in ab_pos]
    ax.plot(x_idx, loo_errs, "^:", color="#9467bd", lw=1.6, ms=5.5, label="v3 BSk24 LOO transfer")
    ax.axhline(3.48, color="k", ls="-.", lw=1.2, label="v2 quoted $\\sigma_{\\mathrm{mod},A} = 3.48\\%$")
    ax.annotate("DD2 v2: 8.93%\n(2.56x budget!)", xy=(6, 8.93), xytext=(4.05, 5.45),
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
                fontsize=8.2, color="#d62728", fontweight="bold")
    ax.set_xticks(x_idx)
    ax.set_xticklabels([str(int(v)) for v in ab_pos])
    ax.set_xlabel("Admixture ratio $a/b$")
    ax.set_ylabel("Relative error vs 2D 642 Hz reference [%]")
    ax.set_ylim(-0.4, 10.2)
    ax.set_title("(a) Per-EOS 2D Accuracy Audit: v2 vs v3")
    ax.legend(ncol=2, fontsize=7.0, loc="upper left")

    # --- Panel (b): Signed Branch A response near cancellation root (DD2, 642 Hz) ---
    ax = axes[0, 1]
    ab_dense = np.geomspace(200.0, 10000.0, 400)
    dd2_ie = m.eos_names.index("DD2")
    sig_sc_A = m.error_budget["sigma_sc_branch_A"]
    sig_ae_A = m.error_budget["sigma_ae_branch_A"]

    y_nom = np.array([m.unified_alpha2_hat(0.0, 1.0, 1.4, F_2D_REF_HZ, branch="A", a_over_b=ab)[dd2_ie] for ab in ab_dense]) * 1e10
    y_hi = np.array([m.unified_alpha2_hat(0.0, 1.0, 1.4, F_2D_REF_HZ, branch="A", a_over_b=ab, delta_sc=+2*sig_sc_A, delta_ae=-2*sig_ae_A)[dd2_ie] for ab in ab_dense]) * 1e10
    y_lo = np.array([m.unified_alpha2_hat(0.0, 1.0, 1.4, F_2D_REF_HZ, branch="A", a_over_b=ab, delta_sc=-2*sig_sc_A, delta_ae=+2*sig_ae_A)[dd2_ie] for ab in ab_dense]) * 1e10

    # Ref 2D points for DD2
    dd2_pts = [r for r in m._admix_2d_raw["eos"]["DD2"] if r["a_over_b"] >= 200.0]
    ax.fill_between(ab_dense, y_lo, y_hi, color="#1f77b4", alpha=0.20, label="v3 $\\pm 2\\sigma$ $(\\delta_{\\mathrm{sc}}, \\delta_{\\mathrm{ae}})$ band")
    ax.plot(ab_dense, y_nom, "-", color="#1f77b4", lw=2.0, label="v3 signed $\\hat\\alpha_2(a/b)$ (DD2, 642 Hz)")
    ax.scatter([r["a_over_b"] for r in dd2_pts], [r["alpha2hat"] * 1e10 for r in dd2_pts],
               color="#d62728", s=38, zorder=5, label="Bundled 2D reference (DD2)")
    # Show v2 unsigned abs error at a/b=3000, 10000
    v2_dd2_ab = [500.0, 1000.0, 3000.0, 10000.0]
    v2_dd2_y = [m.a2_branchA_14["DD2"] * (sly_abs_map[ab] / sly_0) * (1.0 + m.k4_14_si["DD2"] * om642 * om642) * 1e10 for ab in v2_dd2_ab]
    ax.scatter(v2_dd2_ab, v2_dd2_y, marker="x", color="k", s=45, zorder=6, label="v2 unsigned prediction (sign lost)")
    ax.axhline(0.0, color="k", lw=0.9, ls="--")
    r_dd2 = roots["branch_a_admix_cancellation_roots"]["DD2"]["ab_root_nominal_642Hz"]
    ax.axvline(r_dd2, color="#2ca02c", lw=1.2, ls=":", label=f"Cancellation root $(a/b)^* = {r_dd2:.1f}$")
    ax.set_xscale("log")
    ax.set_xlabel("Admixture ratio $a/b$")
    ax.set_ylabel("Signed $\\hat\\alpha_2 \\times 10^{10}$")
    ax.set_ylim(-2.4, 7.5)
    ax.set_title("(b) Branch A Sign Crossing & Root Band (DD2, 642 Hz)")
    ax.legend(fontsize=7.3, loc="upper right")

    # --- Panel (c): Branch A cancellation-root shift distribution (DD2, 642 Hz) ---
    ax = axes[1, 0]
    rng = np.random.default_rng(20261219)
    n_mc = 2000
    dsc_A = np.clip(rng.normal(0.0, sig_sc_A, n_mc), -4 * sig_sc_A, 4 * sig_sc_A)
    dae_A = np.clip(rng.normal(0.0, sig_ae_A, n_mc), -4 * sig_ae_A, 4 * sig_ae_A)
    ab_roots = np.array([m.find_branch_a_cancellation_root("DD2", 1.4, 642.0, float(dsc_A[i]), float(dae_A[i])) for i in range(n_mc)])
    ax.hist(ab_roots, bins=38, density=True, color="#1f77b4", alpha=0.65, edgecolor="white",
            label=f"v3 component-wise ($\\sigma = {np.std(ab_roots, ddof=1):.1f}$, {np.std(ab_roots, ddof=1)/r_dd2*100:.2f}%)")
    ax.axvline(r_dd2, color="#d62728", lw=2.4, ls="-", label="v2 multiplicative $\\delta_{\\mathrm{mod}}$: $\\Delta(a/b)^* \\equiv 0$")
    ax.set_xlabel("Branch A cancellation root $(a/b)^*$ (DD2, 642 Hz)")
    ax.set_ylabel("Probability density")
    ax.set_title("(c) Branch A Root Shift: v2 Multiplicative vs v3 Component-Wise")
    ax.legend(fontsize=7.8, loc="upper right")

    # --- Panel (d): Branch B generic-c2 cancellation-root shift distribution (SLy4) ---
    ax = axes[1, 1]
    sig_sc_B = m.error_budget["sigma_sc_branch_B"]
    sig_ae_B = m.error_budget["sigma_ae_branch_B"]
    dsc_B = np.clip(rng.normal(0.0, sig_sc_B, n_mc), -4 * sig_sc_B, 4 * sig_sc_B)
    dae_B = np.clip(rng.normal(0.0, sig_ae_B, n_mc), -4 * sig_ae_B, 4 * sig_ae_B)
    c14_roots = np.array([m.find_branch_b_cancellation_root("SLy4", 1.4, 0.0, 1.0, float(dsc_B[i]), float(dae_B[i])) for i in range(n_mc)]) * 1e7
    c0_sly = roots["branch_b_generic_c2_cancellation_roots"]["SLy4"]["c14_root_nominal_generic_c2"] * 1e7
    ax.hist(c14_roots, bins=38, density=True, color="#2ca02c", alpha=0.65, edgecolor="white",
            label=f"v3 component-wise ($\\sigma = {np.std(c14_roots, ddof=1):.3f}\\times 10^{{-7}}$, {np.std(c14_roots, ddof=1)/c0_sly*100:.2f}%)")
    ax.axvline(c0_sly, color="#d62728", lw=2.4, ls="-", label="v2 multiplicative $\\delta_{\\mathrm{mod}}$: $\\Delta c_{14}^* \\equiv 0$")
    ax.set_xlabel("Branch B generic-$c_2$ root $c_{14}^* \\times 10^7$ (SLy4, $x_{\\mathrm{rel}}=1$)")
    ax.set_ylabel("Probability density")
    ax.set_title("(d) Branch B Root Shift: v2 Multiplicative vs v3 Component-Wise")
    ax.legend(fontsize=7.8, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_v3_accuracy_and_root_shift.png"), dpi=300)
    plt.close(fig)


def fig2_branch_b_posteriors(mcmc, samples, comp):
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.0))

    # Panel (a): 2D contours of (log10_c14, log10_xrel) for tuned vs generic c2
    ax = axes[0]
    for key, col, lbl in [
        ("branch_b_joint_per_object_tuned", "#1f77b4", "Joint v3 (tuned $c_2$)"),
        ("branch_b_joint_per_object_generic_c2", "#d62728", "Joint v3 (generic $c_2=10^{-4}$)"),
    ]:
        s = samples[key]
        x, y = s[:, 0], s[:, 2]
        H, xe, ye = np.histogram2d(x, y, bins=45, range=[[-11.0, -6.5], [-4.0, 0.5]], density=True)
        xc = 0.5 * (xe[:-1] + xe[1:])
        yc = 0.5 * (ye[:-1] + ye[1:])
        h_flat = np.sort(H.ravel())[::-1]
        cdf = np.cumsum(h_flat) / np.sum(h_flat)
        lv68 = h_flat[np.searchsorted(cdf, 0.68)]
        lv95 = h_flat[np.searchsorted(cdf, 0.95)]
        ax.contour(xc, yc, H.T, levels=[lv95, lv68], colors=[col, col], linestyles=["--", "-"], linewidths=[1.3, 1.9])
        ax.plot([], [], color=col, lw=1.8, label=lbl)
    ax.set_xlabel("$\\log_{10} c_{14}$")
    ax.set_ylabel("$\\log_{10}(x_{\\mathrm{TAL}} / x_{b1})$")
    ax.set_title("(a) Branch B 68% / 95% Posteriors (v3)")
    ax.legend(loc="upper right", fontsize=8.0)

    # Panel (b): Marginalized log10_c14 across channels
    ax = axes[1]
    for key, col, ls, lbl in [
        ("branch_b_ch1_msp_only", "#2ca02c", ":", "Ch1 MSP only"),
        ("branch_b_ch2_ch4_binary_ppn_only", "#ff7f0e", "--", "Ch2+Ch4 Binary+PPN"),
        ("branch_b_joint_per_object_tuned", "#1f77b4", "-", "Joint v3 (tuned $c_2$)"),
        ("branch_b_joint_per_object_generic_c2", "#d62728", "-.", "Joint v3 (generic $c_2$)"),
    ]:
        s = samples[key][:, 0]
        ax.hist(s, bins=55, range=(-11.0, -6.5), density=True, histtype="step", color=col, ls=ls, lw=1.8, label=lbl)
    ax.axvline(comp["v3"]["branch_b_per_tuned_log10_c14_q95"], color="#1f77b4", lw=1.0, ls=":")
    ax.set_xlabel("$\\log_{10} c_{14}$")
    ax.set_ylabel("Posterior density")
    ax.set_title("(b) Channel Decomposition ($\\log_{10} c_{14}$)")
    ax.legend(loc="upper right", fontsize=7.6)

    # Panel (c): Marginalized log10_xrel (v3 vs Gaussian B02 audit)
    ax = axes[2]
    for key, col, ls, lbl in [
        ("branch_b_joint_per_object_tuned", "#1f77b4", "-", "Joint v3 (Shao heavy-tail)"),
        ("branch_b_joint_per_object_generic_c2", "#d62728", "-.", "Joint v3 (generic $c_2$)"),
        ("branch_b_audit_B02_gaussian_msp_tuned", "#7f7f7f", "--", "B02 audit (Gaussian MSP)"),
    ]:
        s = samples[key][:, 2]
        ax.hist(s, bins=55, range=(-4.0, 0.2), density=True, histtype="step", color=col, ls=ls, lw=1.8, label=lbl)
    ax.axvline(comp["v3"]["branch_b_per_tuned_log10_xrel_q95"], color="#1f77b4", lw=1.0, ls=":")
    ax.set_xlabel("$\\log_{10}(x_{\\mathrm{TAL}} / x_{b1})$")
    ax.set_ylabel("Posterior density")
    ax.set_title("(c) Coupling Ratio Posterior (Branch B)")
    ax.legend(loc="upper right", fontsize=7.6)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_branch_b_posteriors_v3.png"), dpi=300)
    plt.close(fig)


def fig3_branch_a_admixture(mcmc, samples, roots, comp):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))

    # Panel (a): 2D posterior (log10 a/b, log10 x_rel)
    ax = axes[0]
    s = samples["branch_a_admix_joint_per_object"]
    H, xe, ye = np.histogram2d(s[:, 0], s[:, 1], bins=50, range=[[-1.0, 4.0], [-4.0, 1.0]], density=True)
    xc = 0.5 * (xe[:-1] + xe[1:])
    yc = 0.5 * (ye[:-1] + ye[1:])
    h_flat = np.sort(H.ravel())[::-1]
    cdf = np.cumsum(h_flat) / np.sum(h_flat)
    lv68 = h_flat[np.searchsorted(cdf, 0.68)]
    lv95 = h_flat[np.searchsorted(cdf, 0.95)]
    ax.contourf(xc, yc, H.T, levels=[lv95, lv68, H.max()], colors=["#aec7e8", "#1f77b4"], alpha=0.65)
    ax.contour(xc, yc, H.T, levels=[lv95, lv68], colors=["#1f77b4", "#08306b"], linewidths=[1.3, 1.8])
    ax.axhline(0.0, color="#d62728", ls="--", lw=1.2, label="$x_{\\mathrm{TAL}} = x_{b1}$")
    r_sly = math.log10(roots["branch_a_admix_cancellation_roots"]["SLy4"]["ab_root_nominal_642Hz"])
    ax.axvline(r_sly, color="#2ca02c", ls=":", lw=1.4, label=f"Sign-crossing root $\\log_{{10}}(a/b)^* \\approx {r_sly:.2f}$")
    ax.set_xlabel("$\\log_{10}(a/b)$")
    ax.set_ylabel("$\\log_{10}(x_{\\mathrm{TAL}} / x_{b1})$")
    ax.set_title("(a) Branch A Joint 68% / 95% Posterior (v3)")
    ax.legend(loc="lower left", fontsize=8.0)

    # Panel (b): 1D log10(a/b) at x_TAL = x_b1 comparing v3 component-wise, v2 mult ablation, universal
    ax = axes[1]
    for key, col, ls, lbl in [
        ("branch_a_admix_at_xb1_per_object", "#1f77b4", "-", "v3 per-object ($\\delta_{\\mathrm{sc}}, \\delta_{\\mathrm{ae}}$)"),
        ("branch_a_ablation_v2_mult_at_xb1_per_object", "#d62728", "--", "v2-mult ablation ($\\delta_{\\mathrm{mod}}$)"),
        ("branch_a_admix_at_xb1_universal_common_data", "#2ca02c", ":", "v3 universal $\\hat\\alpha_2$ (same data)"),
    ]:
        col_s = samples[key][:, 0]
        ax.hist(col_s, bins=55, range=(1.2, 4.0), density=True, histtype="step", color=col, ls=ls, lw=1.8, label=lbl)
    q05 = comp["v3"]["branch_a_xb1_per_log10_ab_q05"]
    ax.axvline(q05, color="#1f77b4", lw=1.2, ls="-.", label=f"v3 95% lower limit: $a/b > {10**q05:.0f}$")
    ax.axvline(r_sly, color="#2ca02c", lw=1.2, ls=":", label="Cancellation root $(a/b)^* \\approx 1935$–$1976$")
    ax.set_xlabel("$\\log_{10}(a/b)$ at $x_{\\mathrm{TAL}} = x_{b1}$")
    ax.set_ylabel("Posterior density")
    ax.set_title("(b) Branch A Admixture Posterior & Root Ablation")
    ax.legend(loc="upper left", fontsize=7.5)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_branch_a_admixture_v3.png"), dpi=300)
    plt.close(fig)


def fig4_bayes_factors(bfs, comp):
    fig, ax = plt.subplots(figsize=(9.8, 4.6))
    labels = [
        "Branch B:\nper-obj / univ",
        "Branch A:\nper-obj / univ",
        "Branch B:\ntuned / generic $c_2$",
        "Branch A /\nBranch B (per-obj)",
        "Branch A ($x_{b1}$):\nv3-comp / v2-mult",
        "Branch B (gen $c_2$):\nv3-comp / v2-mult",
    ]
    v1_vals = [
        comp["v1"]["branch_b_lnB_per_over_univ"],
        comp["v1"]["branch_a_lnB_per_over_univ"],
        comp["v1"]["branch_b_lnB_tuned_over_generic_c2"],
        comp["v1"]["branch_a_over_branch_b_lnB"],
        np.nan,
        np.nan,
    ]
    v2_vals = [
        comp["v2"]["branch_b_lnB_per_over_univ"],
        comp["v2"]["branch_a_lnB_per_over_univ"],
        comp["v2"]["branch_b_lnB_tuned_over_generic_c2"],
        comp["v2"]["branch_a_over_branch_b_lnB"],
        np.nan,
        np.nan,
    ]
    v3_vals = [
        comp["v3"]["branch_b_lnB_per_over_univ"],
        comp["v3"]["branch_a_lnB_per_over_univ"],
        comp["v3"]["branch_b_lnB_tuned_over_generic_c2"],
        comp["v3"]["branch_a_over_branch_b_lnB"],
        bfs["bayes_factors"]["B_v3_component_over_v2mult_branchA_xb1"]["lnB"],
        bfs["bayes_factors"]["B_v3_component_over_v2mult_branchB_generic_c2"]["lnB"],
    ]

    x = np.arange(len(labels))
    w = 0.25
    ax.bar(x[:4] - w, v1_vals[:4], width=w, color="#bcbd22", alpha=0.85, label="v1 (legacy)")
    ax.bar(x[:4], v2_vals[:4], width=w, color="#ff7f0e", alpha=0.85, label="v2 (B01–B04)")
    ax.bar(x[:4] + w, v3_vals[:4], width=w, color="#1f77b4", alpha=0.90, label="v3 (EOS-2D + comp. nuis.)")
    ax.bar(x[4:], v3_vals[4:], width=w, color="#2ca02c", alpha=0.90, label="v3 nuisance ablation ($\\ln B \\approx 0$)")
    ax.axhline(0.0, color="k", lw=1.0)
    ax.axhspan(-1.0, 1.0, color="gray", alpha=0.08, label="Jeffreys inconclusive band ($|\\ln B| < 1$)")
    for i, val in enumerate(v3_vals):
        x_pos = (x[i] + w) if i < 4 else x[i]
        ax.text(x_pos, val + (0.025 if val >= 0 else -0.055), f"{val:+.3f}", ha="center", fontsize=7.6, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.3)
    ax.set_ylabel("Log Bayes factor $\\ln B$")
    ax.set_ylim(-0.22, 0.78)
    ax.set_title("Common-Data Log Bayes Factors: v1 vs v2 vs v3 (Sobol QMC $N=131{,}072$, $|\\Delta\\ln Z| \\leq 4.5\\times 10^{-4}$)")
    ax.legend(ncol=3, fontsize=7.8, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_bayes_factors_v1_v2_v3.png"), dpi=300)
    plt.close(fig)


def fig5_convergence_and_quadrature(mcmc, quad):
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))

    # Panel (a): max R-hat and min ESS across all 17 runs
    ax = axes[0]
    run_keys = [k for k in mcmc.keys() if k != "meta"]
    rhats = [mcmc[k]["max_rhat"] - 1.0 for k in run_keys]
    esses = [mcmc[k]["min_ess"] for k in run_keys]
    y = np.arange(len(run_keys))
    ax.barh(y, np.array(rhats) * 1e3, color="#1f77b4", alpha=0.80)
    ax.axvline(10.0, color="#d62728", ls="--", lw=1.3, label="Threshold $\\hat R - 1 = 0.01$")
    short_lbls = [k.replace("branch_", "Br").replace("_joint", "").replace("_per_object", "_per").replace("_universal_common_data", "_uni") for k in run_keys]
    ax.set_yticks(y)
    ax.set_yticklabels(short_lbls, fontsize=7.0)
    ax.set_xlabel("$(\\max\\hat R - 1) \\times 10^3$")
    ax.set_xlim(0.0, 11.2)
    ax.set_title(f"(a) 4-Chain MCMC Convergence (17 Runs, min ESS = {min(esses):.0f})")
    ax.legend(loc="lower right", fontsize=8.0)

    # Panel (b): Independent deterministic GL quadrature vs MCMC quantile residuals
    ax = axes[1]
    q_labels = []
    q_diffs = []
    for rkey, entry in quad.items():
        short_r = rkey.replace("branch_b_joint_", "BrB ").replace("branch_a_admix_", "BrA ").replace("_per_object", " per").replace("_universal_common_data", " uni")
        for pname, d in entry["mcmc_comparison"].items():
            for qk in ("abs_diff_q05", "abs_diff_median", "abs_diff_q95"):
                if qk in d:
                    q_labels.append(f"{short_r}: {pname} ({qk.replace('abs_diff_', '')})")
                    q_diffs.append(d[qk])
    yq = np.arange(len(q_labels))
    ax.barh(yq, q_diffs, color="#2ca02c", alpha=0.82)
    ax.axvline(0.08, color="#d62728", ls="--", lw=1.2, label="0.08 dex tolerance")
    ax.set_yticks(yq)
    ax.set_yticklabels(q_labels, fontsize=7.0)
    ax.set_xlabel("$|q_{\\mathrm{MCMC}} - q_{\\mathrm{GL}}|$ [dex]")
    ax.set_xlim(0.0, 0.09)
    ax.set_title(f"(b) GL Quadrature vs MCMC ({len(q_diffs)} Quantiles)")
    ax.legend(loc="lower right", fontsize=8.0)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig5_convergence_and_quadrature_v3.png"), dpi=300)
    plt.close(fig)


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    m = TALMultiChannelModelV3()
    acc, roots, mcmc, quad, bfs, comp, samples = load_results()
    fig1_accuracy_and_root_shift(m, acc, roots)
    fig2_branch_b_posteriors(mcmc, samples, comp)
    fig3_branch_a_admixture(mcmc, samples, roots, comp)
    fig4_bayes_factors(bfs, comp)
    fig5_convergence_and_quadrature(mcmc, quad)
    print("Generated all 5 v3 figures in", FIG_DIR)


if __name__ == "__main__":
    main()
