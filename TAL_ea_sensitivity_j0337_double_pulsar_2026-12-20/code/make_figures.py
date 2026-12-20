#!/usr/bin/env python3
"""make_figures.py — Generate 4 publication-quality figures (PDF + PNG) for Steps 1, 2, and 3.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
FIG_DIR = os.path.join(ROOT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 180,
    "savefig.bbox": "tight",
})

EOS_COLORS = {"SLy4": "#1b6ca8", "BSk24": "#2a9d8f", "DD2": "#e76f51", "APR": "#6d597a"}


def load_json(name):
    with open(os.path.join(RES_DIR, name), "r", encoding="utf-8") as f:
        return json.load(f)


def save_fig(fig, stem):
    fig.savefig(os.path.join(FIG_DIR, f"{stem}.pdf"))
    fig.savefig(os.path.join(FIG_DIR, f"{stem}.png"), dpi=200)
    plt.close(fig)


def make_fig1(d1):
    """Fig 1: Step 1 EA Moving-Star BVP validation (weak-field convergence + s1^2 dependence vs surrogate)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

    # Panel A: Weak-field convergence
    wf = d1["gate2_weak_field_convergence"]
    c_a0 = [r["C"] for r in wf if abs(r["alpha2"]) < 1e-12]
    r_a0 = [r["ratio_bvp_to_wf"] for r in wf if abs(r["alpha2"]) < 1e-12]
    c_an = [r["C"] for r in wf if abs(r["alpha2"]) >= 1e-12]
    r_an = [r["ratio_bvp_to_wf"] for r in wf if abs(r["alpha2"]) >= 1e-12]

    ax1.semilogx(c_a0, r_a0, "o-", color="#1b6ca8", lw=2, ms=6, label=r"$\alpha_2 = 0$ ($n=1$ polytrope)")
    ax1.semilogx(c_an, r_an, "s", color="#e76f51", ms=7, label=r"$\alpha_2 \neq 0$ ($c_2 = 2 c_{14}$)")
    ax1.axhline(1.0, color="#333333", ls="--", lw=1.1, label=r"Foster/YBBY weak-field limit ($1.000$)")
    ax1.set_xlabel(r"Compactness $C = G_N M / (c^2 R)$")
    ax1.set_ylabel(r"$\sigma_A^{\rm BVP} \,/\, [(-\alpha_1 + \frac{2}{3}\alpha_2)|\Omega|/M]$")
    ax1.set_title("(a) Weak-Field Convergence & Strong-Field Suppression")
    ax1.set_ylim(0.84, 1.03)
    ax1.grid(True, alpha=0.3, which="both")
    ax1.legend(loc="lower left", frameon=True)

    # Panel B: s1^2 dependence across 4 EOSs + comparison with prior static surrogate
    for eos, col in EOS_COLORS.items():
        sw = d1["gate3_s1_sq_dependence"][eos]["sweep"]
        s1s = [r["s1_sq"] for r in sw]
        vals = [r["sigma_A_over_c14_A"] for r in sw]
        ax2.semilogx(s1s, vals, "o-", color=col, lw=1.9, ms=5, label=f"{eos} BVP")
        old_tk = d1["gate5_surrogate_comparison"][eos]["old_surrogate_4x_TK_over_c14"]
        ax2.axhline(old_tk, color=col, ls=":", lw=1.1, alpha=0.75)

    ax2.plot([], [], ":", color="#555555", lw=1.2, label="Prior static TK surrogate ($4 S_{\\rm sf,ode}$)")
    ax2.set_xlabel(r"Vector mode speed squared $s_1^2 = c_- / (2 c_{14})$")
    ax2.set_ylabel(r"Normalized sensitivity $\sigma_A / c_{14}$ ($1.4359\,M_\odot$)")
    ax2.set_title(r"(b) Genuine $s_1^2$ Dependence vs. Prior Static Surrogate")
    ax2.set_ylim(0.30, 0.82)
    ax2.grid(True, alpha=0.3, which="both")
    ax2.legend(loc="center right", ncol=1, frameon=True, fontsize=8)

    fig.tight_layout()
    save_fig(fig, "fig1_step1_ea_bvp_validation")


def make_fig2(d2):
    """Fig 2: Step 2 J0337 & J0737A/B component sensitivities and strong-field cancellation."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    eos_list = ["SLy4", "BSk24", "DD2", "APR"]
    x = np.arange(len(eos_list))
    w = 0.25

    j0337_s1 = [d2["ns_bvp_table"][e]["J0337_NS"]["sigma_over_c14_by_s1sq"]["1.0"] for e in eos_list]
    j0737A_s1 = [d2["ns_bvp_table"][e]["J0737_A"]["sigma_over_c14_by_s1sq"]["1.0"] for e in eos_list]
    j0737B_s1 = [d2["ns_bvp_table"][e]["J0737_B"]["sigma_over_c14_by_s1sq"]["1.0"] for e in eos_list]

    ax1.bar(x - w, j0337_s1, w, color="#1b6ca8", label=r"J0337 NS ($1.4359\,M_\odot$)")
    ax1.bar(x, j0737A_s1, w, color="#2a9d8f", label=r"J0737 A ($1.3382\,M_\odot$)")
    ax1.bar(x + w, j0737B_s1, w, color="#e76f51", label=r"J0737 B ($1.2489\,M_\odot$)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(eos_list)
    ax1.set_ylabel(r"Coupled BVP $\sigma_A / c_{14}$ at $s_1^2 = 1$")
    ax1.set_title("(a) Coupled Moving-Star Sensitivities Across 4 EOSs")
    ax1.set_ylim(0.0, 0.48)
    ax1.grid(True, axis="y", alpha=0.3)
    ax1.legend(loc="upper right", frameon=True)

    # Panel B: Cancellation factor K for J0737 at s1^2=1 vs s1^2=100 (and J0337 reference)
    K_j0737_1 = [d2["cancellation_audit"]["J0737"][e]["1.0"]["K_cancel"] for e in eos_list]
    K_j0737_100 = [d2["cancellation_audit"]["J0737"][e]["100.0"]["K_cancel"] for e in eos_list]
    K_j0337_1 = [d2["cancellation_audit"]["J0337"][e]["1.0"]["K_cancel"] for e in eos_list]

    ax2.bar(x - 0.18, K_j0737_1, 0.34, color="#264653", label=r"J0737 A/B ($s_1^2 = 1$)")
    ax2.bar(x + 0.18, K_j0737_100, 0.34, color="#e9c46a", edgecolor="#333333", label=r"J0737 A/B ($s_1^2 = 100$)")
    ax2.axhline(np.mean(K_j0337_1), color="#1b6ca8", ls="--", lw=1.6, label=r"J0337 NS–WD ($K = 1.00015$)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(eos_list)
    ax2.set_ylabel(r"Cancellation factor $K = \max(|s_1|,|s_2|)/|s_1 - s_2|$")
    ax2.set_title("(b) Strong-Field Cancellation Audit (Genuine BVP)")
    ax2.set_ylim(0, 27)
    ax2.grid(True, axis="y", alpha=0.3)
    ax2.legend(loc="upper left", frameon=True)

    fig.tight_layout()
    save_fig(fig, "fig2_step2_pulsar_sensitivities_cancellation")


def make_fig3(d2):
    """Fig 3: Step 2 (c_14, s_1^2) degeneracy-breaking audit (log-slopes and Fisher conditioning)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    sly_rows = [r for r in d2["degeneracy_breaking_audit"] if r["eos"] == "SLy4"]
    dd2_rows = [r for r in d2["degeneracy_breaking_audit"] if r["eos"] == "DD2"]

    s1s = [r["s1_sq_fid"] for r in sly_rows]
    sl_0337 = [abs(r["dlnO_J0337_dlns1sq"]) for r in sly_rows]
    sl_0737 = [abs(r["dlnO_J0737_dlns1sq"]) for r in sly_rows]

    ax1.loglog(s1s, sl_0737, "o-", color="#e76f51", lw=2, ms=6, label=r"J0737 $|\partial\ln|\delta\dot{P}_b|/\partial\ln s_1^2|$")
    ax1.loglog(s1s, sl_0337, "s-", color="#1b6ca8", lw=2, ms=6, label=r"J0337 $|\partial\ln|\Delta|/\partial\ln s_1^2|$")
    ax1.set_xlabel(r"Vector mode speed squared $s_1^2$")
    ax1.set_ylabel(r"Logarithmic sensitivity to $s_1^2$")
    ax1.set_title(r"(a) Observable Slopes vs. $s_1^2$ (SLy4, $c_{14}=2\times10^{-6}$)")
    ax1.grid(True, alpha=0.3, which="both")
    ax1.legend(loc="lower left", frameon=True)

    cond_sly = [r["fisher_cond"] for r in sly_rows]
    cond_dd2 = [r["fisher_cond"] for r in dd2_rows]
    ax2.loglog(s1s, cond_sly, "o-", color="#1b6ca8", lw=2, ms=6, label="SLy4 Fisher cond$(F)$")
    ax2.loglog(s1s, cond_dd2, "s--", color="#e76f51", lw=1.8, ms=6, label="DD2 Fisher cond$(F)$")
    ax2.axhline(1e3, color="#666666", ls=":", lw=1.2, label=r"Asymptotic degeneracy threshold ($10^3$)")
    ax2.set_xlabel(r"Vector mode speed squared $s_1^2$")
    ax2.set_ylabel(r"2D Fisher condition number $\mathrm{cond}(F)$")
    ax2.set_title(r"(b) $(c_{14}, s_1^2)$ Degeneracy-Breaking Conditioning")
    ax2.grid(True, alpha=0.3, which="both")
    ax2.legend(loc="upper left", frameon=True)

    fig.tight_layout()
    save_fig(fig, "fig3_step2_degeneracy_fisher")


def make_fig4(d3):
    """Fig 4: Step 3 shared-EOS joint likelihood 95% CL bounds & 3-state classification in (s_1^2, c_14)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))

    s1 = np.array(d3["curves"]["s1_sq_grid"])
    b_0337 = np.array(d3["curves"]["b95_1d_j0337"])
    b_0737 = np.array(d3["curves"]["b95_1d_j0737"])
    b_joint = np.array(d3["curves"]["b95_1d_joint_unif"])
    b_joint_2d = np.array(d3["curves"]["b95_2d_joint_unif"])

    # Panel A: 95% CL upper bounds vs s1^2
    ax1.axvspan(0.2, 1.0, color="#cccccc", alpha=0.55, label=r"UNEVALUATED ($s_1^2 < 1$, Cherenkov)")
    ax1.axhline(2.5e-5, color="#8d99ae", ls="-.", lw=1.4, label=r"Tier A Solar LLR ($2.5\times10^{-5}$)")
    ax1.loglog(s1, b_0737, "--", color="#e76f51", lw=2.0, label="J0737 alone (1D 95% CL)")
    ax1.loglog(s1, b_0337, ":", color="#2a9d8f", lw=2.2, label="J0337 alone (1D 95% CL)")
    ax1.loglog(s1, b_joint, "-", color="#1b6ca8", lw=2.4, label="Joint shared-EOS (1D 95% CL)")
    ax1.loglog(s1, b_joint_2d, "-.", color="#023047", lw=1.7, label="Joint shared-EOS (2D 95% CL)")
    ax1.fill_between(s1, 1e-7, b_joint, color="#1b6ca8", alpha=0.12)
    ax1.set_xlim(0.25, 100.0)
    ax1.set_ylim(5e-7, 4e-5)
    ax1.set_xlabel(r"Vector mode speed squared $s_1^2$")
    ax1.set_ylabel(r"95% CL upper bound on $c_{14}$")
    ax1.set_title("(a) Shared-EOS Joint 95% CL Bounds vs. Individual Systems")
    ax1.grid(True, alpha=0.3, which="both")
    ax1.legend(loc="lower right", fontsize=7.8, frameon=True)

    # Panel B: Per-EOS shared-EOS joint 1D 95% CL envelope
    for eos, col in EOS_COLORS.items():
        ax2.loglog(s1, d3["curves"]["b95_per_eos"][eos], "-", color=col, lw=1.9, label=f"{eos} (shared EOS)")
    ax2.loglog(s1, b_joint, "k--", lw=2.1, label="Marginalized (uniform EOS)")
    ax2.loglog(s1, d3["curves"]["b95_1d_joint_astro"], "k:", lw=1.9, label="Marginalized (astro EOS)")
    ax2.set_xlim(1.0, 100.0)
    ax2.set_ylim(1.8e-6, 5.0e-6)
    ax2.set_xlabel(r"Vector mode speed squared $s_1^2$")
    ax2.set_ylabel(r"Joint 1D 95% CL upper bound on $c_{14}$")
    ax2.set_title("(b) Shared-EOS Model Uncertainty Envelope (4 Nuclear EOSs)")
    ax2.grid(True, alpha=0.3, which="both")
    ax2.legend(loc="lower right", fontsize=8.0, frameon=True)

    fig.tight_layout()
    save_fig(fig, "fig4_step3_joint_likelihood_2d")


def main():
    d1 = load_json("step1_ea_sensitivity_reference.json")
    d2 = load_json("step2_pulsar_components.json")
    d3 = load_json("step3_joint_likelihood.json")
    make_fig1(d1)
    make_fig2(d2)
    make_fig3(d2)
    make_fig4(d3)
    print("Generated 4 PDF+PNG figures in", FIG_DIR)


if __name__ == "__main__":
    main()
