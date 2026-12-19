#!/usr/bin/env python3
"""make_figures_v2.py — Publication figures for the Bayesian multi-channel TAL v2 package (B01-B04).

Reads only files inside this package (paths relative to this script) and writes PNG (300 dpi) + PDF
figures to ../figures/.

Figures:
  fig1_shao2013_msp_likelihoods          B02: authentic Shao et al. (2013) heavy-tailed MSP likelihoods
  fig2_posteriors_and_v1_vs_v2            posterior marginals, channel contributions, v1 -> v2 shifts
  fig3_unified_response_and_eos_weights   B03: unified response model + error budget; B04: EOS weights
  fig4_bayes_factors_and_quadrature_check B01/B02/B04 Bayes factors, GL quadrature and MCMC diagnostics
  fig5_channel_corner_branch_b_branch_a   2D credible contours for Branch B and Branch A

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import json
import math

sys.dont_write_bytecode = True
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT, "data")
RES_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")
sys.path.insert(0, HERE)

from tal_multichannel_model_v2 import TALMultiChannelModelV2, X_B1  # noqa: E402

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.6,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_BLUE = "#1f4e9e"
C_RED = "#c0392b"
C_GREEN = "#1e8449"
C_ORANGE = "#e67e22"
C_PURPLE = "#7d3c98"
C_GREY = "#555555"


def load_json(path):
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def save(fig, name):
    os.makedirs(FIG_DIR, exist_ok=True)
    for ext in ("png", "pdf"):
        kw = {"metadata": {"CreationDate": None}} if ext == "pdf" else {}  # reproducible PDF bytes
        fig.savefig(os.path.join(FIG_DIR, f"{name}.{ext}"), dpi=300, bbox_inches="tight", facecolor="white", **kw)
    plt.close(fig)
    print("wrote", name)


def sci(x, digits=2):
    if x == 0:
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    m = x / 10 ** e
    return rf"{m:.{digits}f}\times10^{{{e}}}"


def panel_label(ax, txt):
    ax.set_title(txt, loc="left", fontweight="bold")


# ----------------------------------------------------------------------------------------------
def fig1(model, shao):
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.3))
    a2 = np.array(shao["a2_grid"])
    ver = shao["verification_vs_shao2013"]
    names = ["PSR B1937+21", "PSR J1744-1134"]
    cols = [C_BLUE, C_RED]
    sig_g = [model.sig_B1937_gauss, model.sig_J1744_gauss]
    pub = [2.5e-8, 1.5e-8]

    ax = axes[0]
    for nm, c, sg, pb in zip(names, cols, sig_g, pub):
        L = np.exp(np.array(shao["pulsars"][nm]["logL_grid"]))
        L0 = math.exp(shao["pulsars"][nm]["logL_at_0"])
        ax.plot(a2 * 1e8, L / L0, color=c, label=nm.replace("-", "$-$") + r" Shao et al. (2013) $\mathcal{L}_i$")
        g = np.exp(-0.5 * (a2 / sg) ** 2)
        ax.plot(a2 * 1e8, g, color=c, ls="--", lw=1.1, label=nm.replace("-", "$-$") + " Gaussian approx. (v1)")
    ax.set_xlim(-12, 12)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel(r"$\hat\alpha_2\ [10^{-8}]$")
    ax.set_ylabel(r"$\mathcal{L}(\hat\alpha_2)\,/\,\mathcal{L}(0)$")
    panel_label(ax, "(a) Per-object MSP likelihoods (linear)")
    ax.legend(loc="upper right", frameon=False)
    ax.grid(alpha=0.25)

    ax = axes[1]
    pos = a2 > 0
    for nm, c in zip(names, cols):
        L = np.exp(np.array(shao["pulsars"][nm]["logL_grid"]))
        L0 = math.exp(shao["pulsars"][nm]["logL_at_0"])
        ax.loglog(a2[pos], (L / L0)[pos], color=c, label=nm.replace("-", "$-$") + r" ($+\hat\alpha_2$)")
        neg = a2 < 0
        ax.loglog(-a2[neg][::-1], (L / L0)[neg][::-1], color=c, ls=":", lw=1.3,
                  label=nm.replace("-", "$-$") + r" ($-\hat\alpha_2$)")
        Ct = shao["pulsars"][nm]["asymptotic_C_tail"]
        tt = np.geomspace(2e-5, 1e-4, 20)
        ax.loglog(tt, Ct / tt / L0, color=C_GREY, lw=0.9)
    ref = np.geomspace(1e-7, 1e-4, 10)
    ax.loglog(ref, 3e-9 / ref * 0.3, color="k", ls="--", lw=0.8)
    ax.text(4e-7, 0.012, r"$\propto 1/|\hat\alpha_2|$ tail", fontsize=8.5, rotation=-38)
    for pb, c in zip(pub, cols):
        ax.axvline(pb, color=c, lw=0.8, alpha=0.6)
    ax.set_xlim(1e-10, 1e-4)
    ax.set_ylim(1e-6, 2)
    ax.set_xlabel(r"$|\hat\alpha_2|$")
    ax.set_ylabel(r"$\mathcal{L}(\hat\alpha_2)\,/\,\mathcal{L}(0)$")
    panel_label(ax, "(b) Heavy tails (log-log)")
    ax.legend(loc="lower left", frameon=False)
    ax.grid(alpha=0.25, which="both")

    ax = axes[2]
    labels = ["B1937+21\nEq. (13)", "J1744$-$1134\nEq. (14)", "combined\nEq. (15)"]
    published = [ver["B1937_shao_eq13_95cl"], ver["J1744_shao_eq14_95cl"], ver["combined_shao_eq15_95cl"]]
    repro = [ver["B1937_mc_inv_95cl"], ver["J1744_mc_inv_95cl"], ver["combined_mc_inv_product_95cl"]]
    x = np.arange(3)
    w = 0.36
    b1 = ax.bar(x - w / 2, np.array(published) * 1e9, w, color="#aab7c4", label="Shao et al. (2013) published 95% CL")
    b2 = ax.bar(x + w / 2, np.array(repro) * 1e9, w, color=C_GREEN, label="this work: MC inversion of Eqs. (5)-(15)")
    for bars, vals in ((b1, published), (b2, repro)):
        for bb, v in zip(bars, vals):
            ax.text(bb.get_x() + bb.get_width() / 2, bb.get_height() + 0.4, f"{v*1e9:.1f}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel(r"$|\hat\alpha_2|$ 95% CL  $[10^{-9}]$")
    ax.set_ylim(0, 46)
    panel_label(ax, "(c) Reproduction of published bounds")
    ax.legend(loc="upper right", frameon=False)
    fwd = ver["forward_likelihood_product_flat_prior_95cl"]
    ax.text(0.03, 0.76, "Forward product likelihood\n" + r"(flat prior on $\hat\alpha_2$): "
            + rf"$|\hat\alpha_2| < {fwd*1e9:.1f}\times10^{{-9}}$", transform=ax.transAxes, fontsize=8.2, va="top")
    ax.grid(alpha=0.25, axis="y")
    fig.tight_layout(w_pad=2.0)
    save(fig, "fig1_shao2013_msp_likelihoods")


# ----------------------------------------------------------------------------------------------
def kde_log(samples, grid):
    from scipy.stats import gaussian_kde
    k = gaussian_kde(samples)
    return k(grid)


def fig2(S, Z, comp):
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8))

    ax = axes[0, 0]
    grid = np.linspace(-11, -5.5, 500)
    curves = [
        ("branch_b_joint_per_object_tuned", "v2 joint, per-object, tuned $c_2$", C_BLUE, "-"),
        ("branch_b_joint_universal_common_data_tuned", r"v2 joint, universal $\hat\alpha_2$ (same data)", C_GREEN, "-"),
        ("branch_b_audit_B02_gaussian_msp_tuned", "v2 audit: Gaussian MSP likelihood", C_ORANGE, "-."),
        ("branch_b_ch2_ch4_binary_ppn_only", "v2 binary pulsars + PPN only", C_GREY, "--"),
        ("branch_b_joint_per_object_generic_c2", r"v2 generic $c_2=10^{-4}$, Solar $|\alpha_2|<2.4\times10^{-7}$", C_RED, "-"),
        ("branch_b_audit_B01_v1_double_counted_generic_c2", r"v1-style generic $c_2$, $|\alpha_2|<2\times10^{-9}$ (audit)", C_PURPLE, ":"),
    ]
    for key, lab, c, ls in curves:
        ax.plot(grid, kde_log(Z[key][:, 0].astype(float), grid), color=c, ls=ls, label=lab)
        q95 = S[key]["summary"]["log10_c14"]["q95"]
        ax.axvline(q95, color=c, lw=0.7, alpha=0.55)
    ax.set_xlabel(r"$\log_{10} c_{14}$")
    ax.set_ylabel("posterior density")
    ax.set_xlim(-11, -5.5)
    ax.set_ylim(0, None)
    panel_label(ax, r"(a) Branch B marginal posteriors of $c_{14}$")
    ax.legend(loc="upper left", frameon=False)
    ax.grid(alpha=0.25)

    ax = axes[0, 1]
    grid = np.linspace(-4, 1.0, 500)
    curves = [
        ("branch_b_joint_per_object_tuned", "v2 joint, per-object, tuned $c_2$", C_BLUE, "-"),
        ("branch_b_joint_universal_common_data_tuned", r"v2 joint, universal $\hat\alpha_2$ (same data)", C_GREEN, "-"),
        ("branch_b_audit_B02_gaussian_msp_tuned", "v2 audit: Gaussian MSP likelihood", C_ORANGE, "-."),
        ("branch_b_ch1_msp_only", "v2 MSP only (Shao likelihoods)", C_PURPLE, ":"),
        ("branch_b_ch2_ch4_binary_ppn_only", "v2 binary pulsars + PPN only", C_GREY, "--"),
    ]
    for key, lab, c, ls in curves:
        ax.plot(grid, kde_log(Z[key][:, 2].astype(float), grid), color=c, ls=ls, label=lab)
        q95 = S[key]["summary"]["log10_xrel"]["q95"]
        ax.axvline(q95, color=c, lw=0.7, alpha=0.55)
    ax.set_xlabel(r"$\log_{10}(x_{\mathrm{TAL}}/x_{b1})$,  $x_{b1}=3.7397\times10^{-6}$")
    ax.set_ylabel("posterior density")
    ax.set_xlim(-4, 1.0)
    ax.set_ylim(0, None)
    panel_label(ax, r"(b) Branch B marginal posteriors of $x_{\mathrm{TAL}}/x_{b1}$")
    ax.legend(loc="upper right", frameon=False)
    ax.grid(alpha=0.25)

    ax = axes[1, 0]
    grid = np.linspace(-1, 4.0, 500)
    curves = [
        ("branch_a_admix_at_xb1_per_object", r"Branch A at $x_{\mathrm{TAL}}=x_{b1}$, per-object", C_BLUE, "-"),
        ("branch_a_admix_at_xb1_universal_common_data", r"Branch A at $x_{\mathrm{TAL}}=x_{b1}$, universal (same data)", C_GREEN, "--"),
        ("branch_a_admix_joint_per_object", r"Branch A, $x_{\mathrm{TAL}}$ free, per-object", C_ORANGE, "-."),
    ]
    for key, lab, c, ls in curves:
        ax.plot(grid, kde_log(Z[key][:, 0].astype(float), grid), color=c, ls=ls, label=lab)
    q05_v2 = S["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["q05"]
    q05_v1 = comp["v1"]["branch_a_xb1_per_log10_ab_q05"]
    ax.axvline(q05_v2, color=C_BLUE, lw=0.9)
    ax.axvline(q05_v1, color=C_RED, lw=0.9, ls=":")
    ymax = ax.get_ylim()[1]
    ax.text(q05_v2 + 0.06, ymax * 0.62, f"v2 5%:\n$a/b>{10**q05_v2:.0f}$", color=C_BLUE, fontsize=8.2)
    ax.text(q05_v1 - 0.08, ymax * 0.40, f"v1 5%:\n$a/b>{10**q05_v1:.0f}$", color=C_RED, fontsize=8.2, ha="right")
    ax.set_xlabel(r"$\log_{10}(a/b)$")
    ax.set_ylabel("posterior density")
    ax.set_xlim(-1, 4)
    ax.set_ylim(0, ymax * 1.05)
    panel_label(ax, "(c) Branch A scalar-aether admixture $a/b$")
    ax.legend(loc="upper left", frameon=False)
    ax.grid(alpha=0.25)

    ax = axes[1, 1]
    items = [
        (r"B: $c_{14}$ 95% UL (per-obj., tuned)", "branch_b_per_tuned_log10_c14_q95", True),
        (r"B: $x_{\rm TAL}/x_{b1}$ 95% UL (per-obj., tuned)", "branch_b_per_tuned_log10_xrel_q95", True),
        (r"B: $c_{14}$ 95% UL (generic $c_2$)", "branch_b_generic_c2_log10_c14_q95", True),
        (r"B: $x_{\rm TAL}/x_{b1}$ 95% UL (generic $c_2$)", "branch_b_generic_c2_log10_xrel_q95", True),
        (r"A($x_{b1}$): $a/b$ 5% LL", "branch_a_xb1_per_log10_ab_q05", False),
        (r"A($x_{b1}$): $a/b$ median", "branch_a_xb1_per_log10_ab_med", False),
    ]
    y = np.arange(len(items))[::-1]
    for yi, (lab, key, upper) in zip(y, items):
        v1 = 10 ** comp["v1"][key]
        v2 = 10 ** comp["v2"][key]
        ax.plot([v1, v2], [yi, yi], color="#999999", lw=1.4, zorder=1)
        ax.scatter([v1], [yi], color=C_RED, marker="s", s=42, zorder=2, label="v1 (10.5281/zenodo.25416921)" if yi == y[0] else None)
        ax.scatter([v2], [yi], color=C_BLUE, marker="o", s=42, zorder=2, label="v2 (this work)" if yi == y[0] else None)
        ratio = v2 / v1
        xr = max(v1, v2) * 1.6
        ax.text(xr, yi, rf"$\times{ratio:.2f}$", va="center", fontsize=8.4)
    ax.set_yticks(y)
    ax.set_yticklabels([it[0] for it in items])
    ax.set_xscale("log")
    ax.set_xlim(8e-10, 3e5)
    ax.set_ylim(-0.6, len(items) - 0.4 + 1.2)
    ax.set_xlabel("value (linear scale)")
    panel_label(ax, "(d) v1 $\\to$ v2 shifts of headline bounds")
    ax.legend(loc="upper right", frameon=False, ncol=2)
    ax.grid(alpha=0.25, axis="x", which="both")
    fig.tight_layout(h_pad=2.2, w_pad=2.5)
    save(fig, "fig2_posteriors_and_v1_vs_v2")


# ----------------------------------------------------------------------------------------------
def fig3(model, S):
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8))

    ax = axes[0, 0]
    c14 = np.geomspace(1e-11, 1e-5, 300)
    for eos, c in zip(["SLy4", "BSk24", "DD2", "APR"], [C_BLUE, C_GREEN, C_RED, C_ORANGE]):
        ie = model.eos_names.index(eos)
        vals_t = np.array([model.unified_alpha2_hat(x, 1.0, 1.4, 0.0, "B", "tuned")[ie] for x in c14])
        vals_g = np.array([model.unified_alpha2_hat(x, 1.0, 1.4, 0.0, "B", "generic")[ie] for x in c14])
        ax.loglog(c14, np.abs(vals_t), color=c, label=f"{eos}, tuned $c_2$")
        ax.loglog(c14, np.abs(vals_g), color=c, ls="--", lw=1.1, label=f"{eos}, generic $c_2=10^{{-4}}$")
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"$|\hat\alpha_2|$  ($x_{\rm TAL}=x_{b1}$, $1.4\,M_\odot$, $f=0$)")
    panel_label(ax, "(a) Branch B response vs $c_{14}$ (Route 2, $k_T=0$)")
    ax.legend(loc="upper left", frameon=False, ncol=2, fontsize=7.4)
    ax.grid(alpha=0.25, which="both")

    ax = axes[0, 1]
    ab = np.geomspace(0.1, 1e4, 200)
    for xrel, ls in [(1.0, "-"), (0.01, "--")]:
        for eos, c in zip(["SLy4", "DD2"], [C_BLUE, C_RED]):
            ie = model.eos_names.index(eos)
            vals = np.array([abs(model.unified_alpha2_hat(1e-10, xrel, 1.4, 641.93, "A", "tuned", a_over_b=a)[ie]) for a in ab])
            ax.loglog(ab, vals, color=c, ls=ls, label=rf"{eos}, $x_{{\rm TAL}}/x_{{b1}}={xrel:g}$")
    ax.axhline(1.6e-9, color="k", lw=0.9, ls=":")
    ax.text(0.12, 1.9e-9, r"Shao et al. (2013) Eq. (15): $1.6\times10^{-9}$", fontsize=8)
    ax.set_xlabel(r"scalar-aether admixture ratio $a/b$")
    ax.set_ylabel(r"$|\hat\alpha_2|$ at $641.93\,$Hz, $1.4\,M_\odot$")
    panel_label(ax, "(b) Branch A response vs $a/b$")
    ax.legend(loc="lower left", frameon=False)
    ax.grid(alpha=0.25, which="both")

    ax = axes[1, 0]
    Ms = np.linspace(1.2, 2.0, 81)
    for eos, c in zip(["SLy4", "BSk24", "DD2"], [C_BLUE, C_GREEN, C_RED]):
        ie = model.eos_names.index(eos)
        b = np.array([model.unified_alpha2_hat(1e-10, 1.0, M, 0.0, "B", "tuned")[ie] for M in Ms])
        a0 = np.array([model.unified_alpha2_hat(1e-10, 1.0, M, 0.0, "A", "tuned")[ie] for M in Ms])
        a6 = np.array([model.unified_alpha2_hat(1e-10, 1.0, M, 641.93, "A", "tuned")[ie] for M in Ms])
        ax.plot(Ms, b * 1e7, color=c, ls="--", label=f"{eos} Branch B, $f=0$")
        ax.plot(Ms, a0 * 1e7, color=c, label=f"{eos} Branch A, $f=0$")
        ax.plot(Ms, a6 * 1e7, color=c, ls=":", lw=2.0, label=f"{eos} Branch A, $f=641.93$ Hz")
    ax.set_xlabel(r"neutron-star mass $M\ [M_\odot]$")
    ax.set_ylabel(r"$\hat\alpha_2\ [10^{-7}]$  ($x_{\rm TAL}=x_{b1}$, $c_{14}=10^{-10}$)")
    panel_label(ax, "(c) Mass, EOS and spin dependence")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), frameon=False, fontsize=7.2, ncol=3)
    ax.grid(alpha=0.25)
    eb = model.error_budget
    txt = ("B03 fractional error budget\n"
           + rf"spline (PCHIP vs Akima) B: {100*eb['max_pchip_vs_akima_branch_B_1p2_1p8']:.2f}%" + "\n"
           + rf"$O(\Omega^4)$ shift max: {100*eb['max_o4_shift_642Hz']:.2f}% (642 Hz), {100*eb['max_o4_shift_245Hz']:.2f}% (245 Hz)" + "\n"
           + rf"$O(\Omega^4)$ truncation/mass: {100*eb['o4_truncation_and_mass_scale_642Hz']:.2f}%" + "\n"
           + rf"slice tolerance: {100*eb['coupling_slice_tolerance_branch_B']:.1f}% (B), {100*eb['coupling_slice_tolerance_branch_A']:.1f}% (A)" + "\n"
           + rf"total $\sigma_{{\rm mod}}$: {100*eb['total_fractional_sigma_mod_branch_B']:.2f}% (B), {100*eb['total_fractional_sigma_mod_branch_A']:.2f}% (A)" + "\n"
           + rf"$\kappa_s = 1.00 \pm {eb['strong_field_sensitivity_kappa_s_sigma']:.2f}$")
    ax.text(0.985, 0.30, txt, transform=ax.transAxes, ha="right", va="bottom", fontsize=7.4,
            bbox=dict(boxstyle="round,pad=0.35", fc="#f7f7f7", ec="#bbbbbb"))

    ax = axes[1, 1]
    names = model.eos_names
    wgw = model.eos_weights_gw
    order = np.argsort(-wgw)
    x = np.arange(len(names))
    w = 0.38
    ax.bar(x - w / 2, wgw[order], w, color=C_BLUE, label="GW170817 $\\Lambda_{1.4}$ + PSR J0740+6620")
    ax.bar(x + w / 2, np.full(len(names), 1 / 9), w, color="#c8c8c8", label="uniform $1/9$ (B04 audit)")
    for xi, v in zip(x, wgw[order]):
        ax.text(xi - w / 2, v + 0.006, f"{v:.3f}", ha="center", fontsize=7.4)
    ax.set_xticks(x)
    ax.set_xticklabels([names[i] for i in order])
    ax.set_ylabel("EOS weight")
    ax.set_ylim(0, 0.40)
    panel_label(ax, "(d) Nuclear EOS weights (B04)")
    ax.legend(loc="upper right", frameon=False)
    ax.grid(alpha=0.25, axis="y")
    s_gw = S["branch_b_joint_per_object_tuned"]["summary"]["log10_c14"]["q95"]
    s_un = S["branch_b_audit_B04_uniform_eos_tuned"]["summary"]["log10_c14"]["q95"]
    ax.text(0.40, 0.70, "Branch B, per-object, tuned $c_2$\n"
            + rf"$c_{{14}}$ 95% UL: ${sci(10**s_gw)}$ (GW+J0740)" + "\n"
            + rf"$c_{{14}}$ 95% UL: ${sci(10**s_un)}$ (uniform)",
            transform=ax.transAxes, fontsize=8.2, va="top")
    fig.tight_layout(h_pad=2.2, w_pad=2.5)
    save(fig, "fig3_unified_response_and_eos_weights")


# ----------------------------------------------------------------------------------------------
def fig4(S, Q, BF, comp):
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.8))

    ax = axes[0, 0]
    bfs = BF["bayes_factors"]
    rows = [
        ("B02: B per-obj./universal\n(same data)", bfs["B_branchB_per_over_universal_common_data"], comp["v1"]["branch_b_lnB_per_over_univ"]),
        ("B02: A per-obj./universal\n(same data)", bfs["B_branchA_per_over_universal_common_data"], comp["v1"]["branch_a_lnB_per_over_univ"]),
        ("B02: A($x_{b1}$) per-obj./universal", bfs["B_branchA_xb1_per_over_universal_common_data"], None),
        ("B01: tuned/generic $c_2$\nSolar $|\\alpha_2|<2.4\\times10^{-7}$", bfs["B_branchB_tuned_over_generic_c2_v2_solar_only"], comp["v1"]["branch_b_lnB_tuned_over_generic_c2"]),
        ("B01 audit: tuned/generic $c_2$\nv1 $|\\alpha_2|<2\\times10^{-9}$ in Solar", bfs["B_branchB_tuned_over_generic_c2_v1_double_counted_audit"], None),
        ("B03: Branch A / Branch B\n(same data)", bfs["B_branchA_over_branchB_per_object_common_data"], comp["v1"]["branch_a_over_branch_b_lnB"]),
        ("B04: GW+J0740 / uniform\nEOS weights", bfs["B_EOS_gw170817_over_uniform_branchB"], None),
    ]
    y = np.arange(len(rows))[::-1]
    for yi, (lab, bf, v1) in zip(y, rows):
        ax.errorbar(bf["lnB"], yi + 0.12, xerr=bf["err_lnB"], fmt="o", color=C_BLUE, ms=6, capsize=3,
                    label="v2" if yi == y[0] else None)
        ax.text(0.80, yi + 0.12, rf"$B={bf['B']:.3f}$", va="center", fontsize=8)
        if v1 is not None:
            ax.scatter([v1], [yi - 0.18], marker="s", color=C_RED, s=36, label="v1 (not common-data for B02)" if yi == y[0] else None)
    ax.axvline(0.0, color="k", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8)
    ax.set_xlabel(r"$\ln B$")
    ax.set_xlim(-0.15, 1.0)
    panel_label(ax, "(a) Bayes factors (Sobol evidence, $2^{17}$ points)")
    ax.legend(loc="lower right", frameon=False)
    ax.grid(alpha=0.25, axis="x")

    ax = axes[0, 1]
    keys = list(Q.keys())
    labels_q = {"branch_b_joint_per_object_tuned": "B per-obj.\ntuned",
                "branch_b_joint_universal_common_data_tuned": "B universal\ntuned",
                "branch_b_joint_per_object_generic_c2": "B per-obj.\ngeneric $c_2$"}
    x = np.arange(len(keys))
    series = [("log10_c14", "mcmc_median", "quad_median", r"median $\log_{10}c_{14}$", C_BLUE, -0.3),
              ("log10_c14", "mcmc_q95", "quad_q95", r"95% $\log_{10}c_{14}$", C_GREEN, -0.1),
              ("log10_xrel", "mcmc_median", "quad_median", r"median $\log_{10}x_{\rm rel}$", C_ORANGE, 0.1),
              ("log10_xrel", "mcmc_q95", "quad_q95", r"95% $\log_{10}x_{\rm rel}$", C_RED, 0.3)]
    for p, mk, qk, lab, c, off in series:
        mc = [Q[k]["mcmc_comparison"][p][mk] for k in keys]
        qq = [Q[k]["quadrature"][p]["q50" if qk == "quad_median" else "q95"] for k in keys]
        ax.scatter(x + off, mc, color=c, marker="o", s=40, label=lab + " MCMC")
        ax.scatter(x + off, qq, facecolors="none", edgecolors=c, marker="D", s=55, label=lab + " GL quad.")
    ax.set_xticks(x)
    ax.set_xticklabels([labels_q[k] for k in keys])
    ax.set_ylabel(r"$\log_{10}$ quantile")
    ax.set_ylim(-10.6, -0.8)
    panel_label(ax, "(b) Independent Gauss-Legendre quadrature vs MCMC")
    ax.legend(loc="center right", frameon=False, ncol=2, fontsize=7.2)
    ax.grid(alpha=0.25, axis="y")

    ax = axes[1, 0]
    allk = [k for k in S.keys() if k != "meta"]
    diffs, labels = [], []
    for k in keys:
        for p in ("log10_c14", "log10_xrel"):
            for qn, dk in (("median", "abs_diff_median"), ("95%", "abs_diff_q95")):
                diffs.append(Q[k]["mcmc_comparison"][p][dk])
                labels.append(f"{labels_q[k].replace(chr(10), ' ')}: {p.replace('log10_', '')} {qn}")
    y = np.arange(len(diffs))[::-1]
    ax.barh(y, diffs, color=C_BLUE, height=0.65)
    for yi, d in zip(y, diffs):
        ax.text(d + 0.001, yi, f"{d:.3f}", va="center", fontsize=7.6)
    ax.axvline(0.05, color=C_RED, ls="--", lw=1.0)
    ax.text(0.0505, len(diffs) - 0.6, "0.05 dex", color=C_RED, fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.4)
    ax.set_xlabel("absolute difference MCMC vs GL quadrature [dex]")
    ax.set_xlim(0, 0.065)
    panel_label(ax, "(c) Quadrature agreement per quantile")
    ax.grid(alpha=0.25, axis="x")

    ax = axes[1, 1]
    rh = [S[k]["max_rhat"] for k in allk]
    es = [S[k]["min_ess"] for k in allk]
    x = np.arange(len(allk))
    ax.bar(x, es, color="#9ec3e6", label=r"min ESS")
    ax.axhline(2000, color=C_BLUE, ls=":", lw=1.0)
    ax.set_ylabel("minimum ESS", color=C_BLUE)
    ax.set_ylim(0, max(es) * 1.35)
    ax2 = ax.twinx()
    ax2.plot(x, rh, "o-", color=C_RED, ms=4, label=r"max $\hat R$")
    ax2.axhline(1.01, color=C_RED, ls="--", lw=0.9)
    ax2.set_ylim(1.0, 1.012)
    ax2.set_ylabel(r"max split $\hat R$", color=C_RED)
    short = [k.replace("branch_", "").replace("_joint", "").replace("audit_", "") for k in allk]
    ax.set_xticks(x)
    ax.set_xticklabels(short, rotation=55, ha="right", fontsize=6.6)
    panel_label(ax, f"(d) MCMC convergence, {len(allk)} configurations")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", frameon=False)
    fig.tight_layout(h_pad=2.2, w_pad=2.5)
    save(fig, "fig4_bayes_factors_and_quadrature_check")


# ----------------------------------------------------------------------------------------------
def contour2d(ax, xs, ys, xr, yr, color, label, bins=70):
    from scipy.ndimage import gaussian_filter
    from scipy.stats import gaussian_kde
    kde = gaussian_kde(np.vstack([xs, ys]))
    gx = np.linspace(xr[0], xr[1], 160)
    gy = np.linspace(yr[0], yr[1], 160)
    GX, GY = np.meshgrid(gx, gy)
    H = kde(np.vstack([GX.ravel(), GY.ravel()])).reshape(GX.shape)
    xe = np.concatenate([[gx[0] - 0.5 * (gx[1] - gx[0])], 0.5 * (gx[1:] + gx[:-1]), [gx[-1] + 0.5 * (gx[1] - gx[0])]])
    ye = np.concatenate([[gy[0] - 0.5 * (gy[1] - gy[0])], 0.5 * (gy[1:] + gy[:-1]), [gy[-1] + 0.5 * (gy[1] - gy[0])]])
    Hs = np.sort(H.ravel())[::-1]
    cs = np.cumsum(Hs)
    cs /= cs[-1]
    l68 = Hs[np.searchsorted(cs, 0.68)]
    l95 = Hs[np.searchsorted(cs, 0.95)]
    xc = 0.5 * (xe[1:] + xe[:-1])
    yc = 0.5 * (ye[1:] + ye[:-1])
    rgb = matplotlib.colors.to_rgb(color)
    ax.contourf(xc, yc, H, levels=[l95, l68, H.max()], colors=[rgb + (0.18,), rgb + (0.38,)])
    ax.contour(xc, yc, H, levels=[l95, l68], colors=[color], linewidths=[1.0, 1.3])
    return Line2D([0], [0], color=color, lw=1.6, label=label)


def fig5(Z):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.2))
    ax = axes[0]
    xr, yr = (-11, -5.5), (-4, 1.0)
    hs = []
    for key, c, lab in [
        ("branch_b_ch2_ch4_binary_ppn_only", C_GREY, "binary pulsars + PPN only"),
        ("branch_b_joint_per_object_tuned", C_BLUE, "joint, per-object, tuned $c_2$"),
        ("branch_b_joint_per_object_generic_c2", C_RED, r"joint, per-object, generic $c_2=10^{-4}$"),
    ]:
        hs.append(contour2d(ax, Z[key][:, 0].astype(float), Z[key][:, 2].astype(float), xr, yr, c, lab))
    ax.set_xlim(*xr)
    ax.set_ylim(*yr)
    ax.set_xlabel(r"$\log_{10} c_{14}$")
    ax.set_ylabel(r"$\log_{10}(x_{\mathrm{TAL}}/x_{b1})$")
    panel_label(ax, "(a) Branch B: 68% and 95% credible contours")
    ax.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, -0.14), frameon=False, ncol=2)
    ax.grid(alpha=0.2)

    ax = axes[1]
    xr, yr = (-1, 4.0), (-4, 1.0)
    hs = []
    for key, c, lab in [
        ("branch_a_admix_joint_per_object", C_ORANGE, r"Branch A, $x_{\rm TAL}$ free, per-object"),
        ("branch_a_admix_joint_universal_common_data", C_GREEN, r"Branch A, $x_{\rm TAL}$ free, universal (same data)"),
    ]:
        hs.append(contour2d(ax, Z[key][:, 0].astype(float), Z[key][:, 1].astype(float), xr, yr, c, lab))
    ax.set_xlim(*xr)
    ax.set_ylim(*yr)
    ax.set_xlabel(r"$\log_{10}(a/b)$")
    ax.set_ylabel(r"$\log_{10}(x_{\mathrm{TAL}}/x_{b1})$")
    panel_label(ax, "(b) Branch A: 68% and 95% credible contours")
    ax.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, -0.14), frameon=False, ncol=2)
    ax.grid(alpha=0.2)
    fig.tight_layout(w_pad=2.5)
    save(fig, "fig5_channel_corner_branch_b_branch_a")


def main():
    model = TALMultiChannelModelV2()
    shao = load_json(os.path.join(RES_DIR, "shao2013_likelihood_table.json"))
    S = load_json(os.path.join(RES_DIR, "bayesian_mcmc_summary_v2.json"))
    Q = load_json(os.path.join(RES_DIR, "independent_quadrature_verification_v2.json"))
    BF = load_json(os.path.join(RES_DIR, "bayes_factors_and_evidences_v2.json"))
    comp = load_json(os.path.join(RES_DIR, "v1_to_v2_comparison.json"))
    Z = dict(np.load(os.path.join(RES_DIR, "posterior_samples_v2.npz")))
    fig1(model, shao)
    fig2(S, Z, comp)
    fig3(model, S)
    fig4(S, Q, BF, comp)
    fig5(Z)


if __name__ == "__main__":
    main()
