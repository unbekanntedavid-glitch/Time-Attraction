#!/usr/bin/env python3
"""make_figures.py — Generate 4 publication-grade figures (PDF + PNG) for the TAL empirical detectability study.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
FIG_DIR = os.path.join(ROOT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 200,
    "savefig.bbox": "tight",
})


def load_json(name):
    with open(os.path.join(RES_DIR, name), "r", encoding="utf-8") as f:
        return json.load(f)


def fig1_allowed_region(step2):
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    s1_vals = np.logspace(0.0, 2.0, 80)
    # Interpolate dipole bounds from step2
    s1_nodes = np.array([1.0, 1.5, 2.0, 4.0, 10.0, 100.0])
    c_j1738 = np.array([step2["tier_b_strong_field_pulsars"]["dipole_and_double_pulsar_by_s1_sq"][str(s)]["c14_max_J1738_conservative_DD2"] for s in s1_nodes])
    c_j0737 = np.array([step2["tier_b_strong_field_pulsars"]["dipole_and_double_pulsar_by_s1_sq"][str(s)]["c14_max_J0737_conservative"] for s in s1_nodes])
    c_j0337 = step2["tier_b_strong_field_pulsars"]["J0337_c14_max_conservative_DD2"]
    c_tierA = step2["tier_a_weak_field_bbn"]["c14_max_luminal_alpha2_0_95cl"]

    c_j1738_i = np.interp(np.log10(s1_vals), np.log10(s1_nodes), c_j1738)
    c_j0737_i = np.interp(np.log10(s1_vals), np.log10(s1_nodes), c_j0737)
    c_surv = np.minimum(np.minimum(c_j1738_i, c_j0737_i), c_j0337)

    # Subluminal UNEVALUATED strip s_1^2 < 1
    ax.axvspan(0.4, 1.0, color="#e0e0e0", alpha=0.8, label="UNEVALUATED (subluminal $s_1^2 < 1$)")
    # Allowed region
    ax.fill_between(s1_vals, 1e-8, c_surv, color="#c8e6c9", alpha=0.75, label="ALLOWED (Tier A + Tier B, 95% CL)")
    # Tier A excluded above 2.5e-5
    ax.axhspan(c_tierA, 0.3, color="#ffcdd2", alpha=0.45, label="EXCLUDED by Tier A (Solar System LLR)")

    ax.axhline(c_tierA, color="#b71c1c", lw=2.0, ls="--", label=r"Tier A: Solar System LLR $|\alpha_1|\leq 10^{-4}$ ($c_{14}\leq 2.5\times 10^{-5}$)")
    ax.axhline(c_j0337, color="#1565c0", lw=2.0, ls="-.", label=r"Tier B: PSR J0337+1715 SEP ($c_{14}\leq 3.95\times 10^{-6}$, all $s_1^2$)")
    ax.plot(s1_vals, c_j1738_i, color="#ef6c00", lw=2.0, label="Tier B: PSR J1738+0333 dipole (DD2)")
    ax.plot(s1_vals, c_j0737_i, color="#2e7d32", lw=2.2, label="Tier B: Double Pulsar J0737-3039A/B (DD2)")

    # BH test point c_14 = 0.10
    ax.scatter([1.0], [0.10], color="#880e4f", s=70, marker="X", zorder=6, label=r"BH numerical test point $c_{14}=0.10$ ($4000\times$ Tier A excl.)")
    ax.annotate("BH test point\n$c_{14}=0.10$\n(EXCLUDED)", xy=(1.05, 0.10), xytext=(2.8, 0.045),
                arrowprops=dict(arrowstyle="->", color="#880e4f", lw=1.2), fontsize=8.5, color="#880e4f", fontweight="bold")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.4, 100.0)
    ax.set_ylim(1e-7, 0.3)
    ax.set_xlabel(r"Spin-1 squared speed $s_1^2 = c_- / (2 c_{14})$")
    ax.set_ylabel(r"Aether coupling $c_{14} = c_1 + c_4$ (on $c_{13}=0, \alpha_2=0$ slice)")
    ax.set_title("Step 2: Observationally Allowed Parameter Region (Tier A vs Tier B)")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.6)
    fig.savefig(os.path.join(FIG_DIR, "fig1_allowed_region_tierA_vs_tierB.pdf"))
    fig.savefig(os.path.join(FIG_DIR, "fig1_allowed_region_tierA_vs_tierB.png"))
    plt.close(fig)


def fig2_channel_ranking(step3):
    rows = step3["ranking_TierAB_general_s1"]
    labels = [f"#{r['rank']} {r['channel']}" for r in rows][::-1]
    D_vals = [r["D_distinguishability"] for r in rows][::-1]
    colors = []
    for r in rows[::-1]:
        if r["rank"] == 1:
            colors.append("#1565c0")
        elif r["D_distinguishability"] >= 0.1:
            colors.append("#43a047")
        else:
            colors.append("#9e9e9e")

    fig, ax = plt.subplots(figsize=(8.0, 4.8))
    y = np.arange(len(labels))
    bars = ax.barh(y, D_vals, color=colors, edgecolor="black", linewidth=0.6)
    ax.axvline(3.0, color="#b71c1c", ls="--", lw=1.6, label=r"Decisive threshold $\mathcal{D} = 3$")
    ax.axvline(1.0, color="#ef6c00", ls=":", lw=1.4, label=r"$\mathcal{D} = 1$ (marginal $1\sigma$)")
    for bar, val in zip(bars, D_vals):
        ax.text(val * 1.25, bar.get_y() + bar.get_height() / 2.0, f"{val:.2e}", va="center", fontsize=8.0)

    ax.set_xscale("log")
    ax.set_xlim(1e-8, 30.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel(r"Distinguishability $\mathcal{D} = |\Delta\mathcal{O}_{\mathrm{TAL-GR}}| / \sqrt{\sigma_{\mathrm{meas}}^2 + \sigma_{\mathrm{model}}^2 + \sigma_{\mathrm{degen}}^2}$")
    ax.set_title(r"Step 3: Channel Ranking Inside Surviving Tier A+B Allowed Region ($c_{14}=2.43\times 10^{-6}$)")
    ax.grid(True, axis="x", which="both", alpha=0.25)
    ax.legend(loc="lower right", frameon=True)
    fig.savefig(os.path.join(FIG_DIR, "fig2_channel_ranking_distinguishability.pdf"))
    fig.savefig(os.path.join(FIG_DIR, "fig2_channel_ranking_distinguishability.png"))
    plt.close(fig)


def fig3_weak_vs_strong_eos(cp1b, step4):
    eos_names = ["DD2", "BSk24", "SLy4", "APR"]
    x = np.arange(len(eos_names))
    w = 0.25
    s_wf = [cp1b["ns_structure_and_sensitivities"][e]["J0337_NS"]["S_wf_binding"] for e in eos_names]
    s_g = [cp1b["ns_structure_and_sensitivities"][e]["J0337_NS"]["s_G_fixed_NB"] for e in eos_names]
    s_ode = [step4["two_method_solver_crosscheck"][e]["S_sf_methodB_ODE_Radau"] for e in eos_names]

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.bar(x - w, s_wf, width=w, color="#90a4ae", edgecolor="black", label=r"Weak-field binding $S_{\mathrm{wf}} = (M_b - M)/M$")
    ax.bar(x, s_g, width=w, color="#1976d2", edgecolor="black", label=r"Method A (DOP853 $r$-coord): fixed-$N_B$ $s_A^{(G)}$")
    ax.bar(x + w, s_ode, width=w, color="#2e7d32", edgecolor="black", label=r"Method B (Radau $h$-coord): relativistic ODE $S_{\mathrm{sf,ode}}$")

    for i in range(len(eos_names)):
        ax.text(x[i], s_g[i] + 0.004, f"{s_g[i]/s_wf[i]:.2f}x", ha="center", fontsize=8.0, color="#0d47a1", fontweight="bold")
        ax.text(x[i] + w, s_ode[i] + 0.004, f"{s_ode[i]/s_wf[i]:.2f}x", ha="center", fontsize=8.0, color="#1b5e20", fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels([f"{e}\n(C={cp1b['ns_structure_and_sensitivities'][e]['J0337_NS']['C']:.3f})" for e in eos_names])
    ax.set_ylim(0, 0.23)
    ax.set_ylabel(r"Dimensionless sensitivity coefficient $S = \sigma_A / |\alpha_1|$")
    ax.set_title(r"Checkpoint 1 & Step 4: Weak-Field vs Strong-Field NS Sensitivity ($M = 1.4359\,M_\odot$)")
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="upper left", frameon=True)
    fig.savefig(os.path.join(FIG_DIR, "fig3_weak_vs_strong_field_eos_gate.pdf"))
    fig.savefig(os.path.join(FIG_DIR, "fig3_weak_vs_strong_field_eos_gate.png"))
    plt.close(fig)


def fig4_winning_closure_roadmap(step4):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.3))

    # Panel A: Profile Delta chi^2(c_14) for Method A vs Method B on Voisin et al. (2020)
    c_grid = np.linspace(0.0, 5.5e-6, 400)
    d_obs = 0.5e-6
    sig_eff = math.hypot(1.8e-6 / 1.959963984540054, 0.10 * 1.8e-6 / 1.959963984540054)

    def dchi2_curve(S_dict):
        out = []
        for c in c_grid:
            best = min((((4.0 * c * s / (1.0 + 4.0 * c * s)) - d_obs) / math.hypot(sig_eff, 0.06 * 4.0 * c * s)) ** 2 for s in S_dict.values())
            out.append(best)
        arr = np.array(out)
        return arr - np.min(arr)

    S_A = {e: step4["two_method_solver_crosscheck"][e]["S_sf_methodA_fixed_NB"] for e in ["SLy4", "BSk24", "DD2", "APR"]}
    S_B = {e: step4["two_method_solver_crosscheck"][e]["S_sf_methodB_ODE_Radau"] for e in ["SLy4", "BSk24", "DD2", "APR"]}

    ax1.plot(c_grid * 1e6, dchi2_curve(S_A), color="#1976d2", lw=2.0, label="Method A (DOP853 fixed-$N_B$ $s_G$)")
    ax1.plot(c_grid * 1e6, dchi2_curve(S_B), color="#2e7d32", lw=2.0, ls="--", label="Method B (Radau $h$-coord $S_{\\mathrm{sf,ode}}$)")
    ax1.axhline(3.841, color="#b71c1c", ls=":", lw=1.5, label=r"95% CL ($\Delta\chi^2 = 3.84$)")
    ax1.axvline(step4["method_a_bayesian_sG_astro_weights"]["c14_95cl_upper_linear_prior"] * 1e6, color="#1976d2", ls=":", lw=1.2)
    ax1.set_xlabel(r"$c_{14} \times 10^6$")
    ax1.set_ylabel(r"Profile $\Delta\chi^2(c_{14})$")
    ax1.set_title("Step 4A: PSR J0337+1715 Pre-Registered Data Test")
    ax1.set_ylim(0, 8.0)
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper left", fontsize=8.0)

    # Panel B: Future-instrument roadmap to D >= 3
    c_line = np.logspace(-7.2, -5.4, 100)
    S_mid = 0.168
    d_line = 4.0 * c_line * S_mid
    # D(c_14) for different timing precisions sigma_Delta
    for sig_val, lbl, col, ls in [
        (0.918e-6, "Voisin et al. (2020) Nancay (current)", "#616161", "-"),
        (0.50e-6, "FAST / MeerKAT + Nancay (1.8x)", "#ef6c00", "--"),
        (0.167e-6, "SKA1-Mid / ngVLA (5.5x)", "#1976d2", "-."),
        (0.0206e-6, "SKA2 regime (45x)", "#2e7d32", ":"),
    ]:
        sig_tot = np.sqrt(sig_val**2 + (0.10 * sig_val)**2 + (0.12 * d_line)**2)
        ax2.plot(c_line, d_line / sig_tot, color=col, lw=2.0, ls=ls, label=lbl)

    ax2.axhline(3.0, color="#b71c1c", lw=1.6, ls="--", label=r"Decisive $\mathcal{D} = 3$")
    ax2.axvline(2.43e-6, color="#880e4f", lw=1.2, ls=":", label=r"Allowed max ($s_1^2 \gg 1$)")
    ax2.axvline(8.12e-7, color="#00695c", lw=1.2, ls=":", label=r"Allowed max ($s_1^2 = 1$)")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(6e-8, 4e-6)
    ax2.set_ylim(0.1, 20.0)
    ax2.set_xlabel(r"Allowed coupling $c_{14}$")
    ax2.set_ylabel(r"PSR J0337+1715 Distinguishability $\mathcal{D}$")
    ax2.set_title("Step 4B: Next-Generation Discovery/Exclusion Roadmap")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="lower right", fontsize=7.3)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_winning_channel_closure_and_roadmap.pdf"))
    fig.savefig(os.path.join(FIG_DIR, "fig4_winning_channel_closure_and_roadmap.png"))
    plt.close(fig)


def main():
    cp1b = load_json("checkpoint1b_unified_model_gate.json")
    step2 = load_json("step2_allowed_region.json")
    step3 = load_json("step3_channel_ranking.json")
    step4 = load_json("step4_winning_channel_closure.json")
    fig1_allowed_region(step2)
    fig2_channel_ranking(step3)
    fig3_weak_vs_strong_eos(cp1b, step4)
    fig4_winning_closure_roadmap(step4)
    print("[Figures] Generated 4 PDF+PNG figure pairs in figures/.")


if __name__ == "__main__":
    main()
