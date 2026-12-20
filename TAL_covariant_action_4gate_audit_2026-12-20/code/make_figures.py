#!/usr/bin/env python3
"""make_figures.py — Publication-grade figures for the 4-gate covariant TAL action audit.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SCRIPT_DIR)
RES_JSON = os.path.join(ROOT_DIR, "results", "search_distinct_tal_actions_results.json")
FIG_DIR = os.path.join(ROOT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def make_fig1_4gate_matrix(data):
    """Figure 1: Sequential 4-Gate Survival Matrix across all 13 tested candidates."""
    catalog = data["candidate_catalog"]
    labels = [
        "(a1) Conformal Linear BD + EA",
        "(a2m) Massless Quadratic DEF",
        "(a2M) Massive Quadratic DEF",
        "(a3) Gradient-Disformal (C=1)",
        "(a4) Shift-Sym Linear sGB + EA",
        "(a5a) Disformal X-Coupled T",
        "(a5b) Conformal X-Coupled T",
        "(a6) Hybrid / R phi^2 / phi u u G",
        "(b1) Pure Maxwell Aether (c2=0)",
        "(b2) Exact alpha_2 = 0 Subset",
        "(b3) Fixed c_2 = kappa c_14",
        "(b4) Bumblebee / c_T=1 GP",
        "(b5) Khronometric Fixed lam/alp",
    ]
    # Codes: 2 = PASS, 1 = CONDITIONAL / CRUSHED, 0 = FAIL, -1 = STOPPED PRIOR
    matrix = np.array([
        [2,  2,  2,  2],   # a1
        [2,  2,  2,  0],   # a2_massless
        [2,  2,  2,  1],   # a2_massive (conditional on nonlinear BVP)
        [2,  1,  0, -1],   # a3
        [2,  2,  2,  2],   # a4
        [1,  0, -1, -1],   # a5a
        [2,  2,  1,  0],   # a5b (crushed < 0.03 sigma MORE)
        [1,  0, -1, -1],   # a6
        [0, -1, -1, -1],   # b1
        [2,  2,  0, -1],   # b2
        [2,  2,  0, -1],   # b3
        [0,  2,  0, -1],   # b4
        [2,  2,  0, -1],   # b5
    ], dtype=float)

    cell_text = [
        ["PASS", "PASS", "PASS", "PASS (3.95 sig)"],
        ["PASS", "PASS", "PASS", "FAIL (pulsars)"],
        ["PASS", "PASS", "PASS", "COND (BVP req)"],
        ["PASS", "FAIL/ST", "FAIL (0 hair)", "STOPPED"],
        ["PASS", "PASS", "PASS", "PASS (ET>>100s)"],
        ["K-ESS*", "FAIL (GW)", "STOPPED", "STOPPED"],
        ["PASS", "PASS", "WEAK (Uw^2)", "CRUSH (<0.03s)"],
        ["MIXED", "FAIL (GW)", "STOPPED", "STOPPED"],
        ["FAIL (s0=0)", "STOPPED", "STOPPED", "STOPPED"],
        ["PASS", "PASS", "FAIL (subset)", "STOPPED"],
        ["PASS", "PASS", "FAIL (subset)", "STOPPED"],
        ["FAIL (Bumb)", "PASS (GP)", "FAIL (0/WEP)", "STOPPED"],
        ["PASS", "PASS", "FAIL (subset)", "STOPPED"],
    ]

    cmap_colors = {
        2: "#2e7d32",   # green PASS
        1: "#ef6c00",   # amber CONDITIONAL/WEAK
        0: "#c62828",   # red FAIL
        -1: "#cfd8dc",  # grey STOPPED
    }

    fig, ax = plt.subplots(figsize=(9.5, 6.2))
    nrows, ncols = matrix.shape
    for i in range(nrows):
        for j in range(ncols):
            val = int(matrix[i, j])
            rect = plt.Rectangle((j, nrows - 1 - i), 1, 1, facecolor=cmap_colors[val], edgecolor="white", linewidth=1.5)
            ax.add_patch(rect)
            tcol = "white" if val in (2, 1, 0) else "#455a64"
            ax.text(j + 0.5, nrows - 1 - i + 0.5, cell_text[i][j], ha="center", va="center", fontsize=8.5, fontweight="bold", color=tcol)

    # Separator line between Family (a) and Family (b)
    ax.axhline(nrows - 8, color="#1a237e", linewidth=2.5, linestyle="--")
    ax.text(4.06, nrows - 4, "Family (a)\nNon-EA\nChannels", va="center", ha="left", fontsize=9, fontweight="bold", color="#1a237e")
    ax.text(4.06, 2.5, "Family (b)\nc_i Subsets\non c_13=0", va="center", ha="left", fontsize=9, fontweight="bold", color="#1a237e")

    ax.set_xlim(0, 4.0)
    ax.set_ylim(0, nrows)
    ax.set_xticks([0.5, 1.5, 2.5, 3.5])
    ax.set_xticklabels(["Gate 1\nDynamics & K", "Gate 2\nJordan c_T/c_gam", "Gate 3\nEA Distinct", "Gate 4\nJoint Bounds & SNR"], fontsize=9.5, fontweight="bold")
    ax.xaxis.tick_top()
    ax.set_yticks(np.arange(nrows) + 0.5)
    ax.set_yticklabels(labels[::-1], fontsize=9)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    legend_elems = [
        Patch(facecolor="#2e7d32", label="PASS"),
        Patch(facecolor="#ef6c00", label="Conditional / Partial"),
        Patch(facecolor="#c62828", label="FAIL / Crushed"),
        Patch(facecolor="#cfd8dc", label="Stopped at Prior Gate"),
    ]
    ax.legend(handles=legend_elems, loc="lower center", bbox_to_anchor=(0.5, -0.11), ncol=4, frameon=False, fontsize=8.5)
    ax.set_title("Sequential 4-Gate Covariant TAL Action Audit (13 Candidates)", fontsize=12, fontweight="bold", pad=28)

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_4gate_survival_matrix.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, "fig1_4gate_survival_matrix.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def make_fig2_gate4_signals(data):
    """Figure 2: Gate 4 Joint-Point Observables & Measurability (a1 BD+EA vs a4 sGB+EA vs S_micro / a5b)."""
    a1 = data["gate4_detailed"]["a1_conformal_linear_bd_plus_ea"]
    a4 = data["gate4_detailed"]["a4_shift_symmetric_sgb_plus_ea"]["concrete_joint_point"]
    a5b = data["gate4_detailed"]["a5b_conformal_X_ceiling"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4))

    # Left panel: 1 - gamma_PPN ceilings vs BepiColombo/MORE
    names_l = [
        "Old S_micro\n(Shao+2013)",
        "(a5b) Conf. X\n(Shao+2013)",
        "(a1) Bench Pt\n(a0^2=1.5e-6)",
        "(a1) 95% Max\n(L-Fresh-Obs)",
        "(a1) 95% Max\n(L-Ant13)",
    ]
    vals_l = [
        8.725e-9,
        a5b["max_1_minus_gamma_approx"],
        a1["concrete_joint_point"]["eval_L_Fresh_Obs"]["one_minus_gamma_PPN"],
        a1["J0348_FRESH_OBS"]["pure_bd_c14_0_max_1_minus_gamma"],
        a1["J0348_ANT13"]["pure_bd_c14_0_max_1_minus_gamma"],
    ]
    colors_l = ["#b71c1c", "#d84315", "#1565c0", "#2e7d32", "#00695c"]
    x_l = np.arange(len(names_l))
    bars = ax1.bar(x_l, vals_l, color=colors_l, width=0.6, edgecolor="black", linewidth=0.7)
    ax1.set_yscale("log")
    ax1.set_ylim(1e-9, 5e-5)
    ax1.axhline(2.3e-5, color="#424242", linestyle="-.", linewidth=1.2, label="Cassini 95% CL (2.3e-5)")
    ax1.axhline(2.0e-6, color="#ef6c00", linestyle="--", linewidth=1.4, label="MORE Conservative (2.0e-6)")
    ax1.axhline(7.6e-7, color="#1b5e20", linestyle=":", linewidth=1.6, label="MORE Formal (7.6e-7)")
    for b, v in zip(bars, vals_l):
        ax1.text(b.get_x() + b.get_width() / 2.0, v * 1.25, f"{v:.2e}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax1.set_xticks(x_l)
    ax1.set_xticklabels(names_l, fontsize=7.8)
    ax1.set_ylabel(r"Surviving $|1 - \gamma_{\rm PPN}|$", fontsize=9.5, fontweight="bold")
    ax1.set_title("Solar System Non-EA Signal vs. MORE", fontsize=10, fontweight="bold")
    ax1.legend(loc="lower right", fontsize=7.5, frameon=True)
    ax1.grid(axis="y", alpha=0.3)

    # Right panel: SNR comparison across channels for surviving concrete points (a1 vs a4)
    names_r = [
        "(a5b)\nMORE form.",
        "(a1) Bench\nMORE cons.",
        "(a1) Bench\nMORE form.",
        "(a4) Bench\nLVK O3",
        "(a4) Bench\nET/CE 3G",
    ]
    snrs_r = [
        a5b["more_snr_formal"],
        a1["concrete_joint_point"]["eval_L_Fresh_Obs"]["more_snr_conservative"],
        a1["concrete_joint_point"]["eval_L_Fresh_Obs"]["more_snr_formal"],
        a4["current_LVK_O3_SNR"],
        a4["nextgen_ET_CE_SNR"],
    ]
    colors_r = ["#d84315", "#1976d2", "#0d47a1", "#6a1b9a", "#2e7d32"]
    x_r = np.arange(len(names_r))
    bars2 = ax2.bar(x_r, snrs_r, color=colors_r, width=0.6, edgecolor="black", linewidth=0.7)
    ax2.set_yscale("log")
    ax2.set_ylim(1e-2, 2e4)
    ax2.axhline(3.0, color="#c62828", linestyle="--", linewidth=1.3, label="3 sigma threshold")
    ax2.axhline(5.0, color="#1b5e20", linestyle=":", linewidth=1.5, label="5 sigma discovery")
    for b, v in zip(bars2, snrs_r):
        ax2.text(b.get_x() + b.get_width() / 2.0, v * 1.25, f"{v:.2g} sig", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    ax2.set_xticks(x_r)
    ax2.set_xticklabels(names_r, fontsize=7.8)
    ax2.set_ylabel("Predicted Non-EA SNR (sigma)", fontsize=9.5, fontweight="bold")
    ax2.set_title("Gate 4 Concrete-Point Measurability (SNR)", fontsize=10, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.5, frameon=True)
    ax2.grid(axis="y", alpha=0.3)

    plt.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_gate4_joint_signal_snr.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, "fig2_gate4_joint_signal_snr.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def main():
    with open(RES_JSON) as f:
        data = json.load(f)
    make_fig1_4gate_matrix(data)
    make_fig2_gate4_signals(data)
    print("Generated fig1_4gate_survival_matrix and fig2_gate4_joint_signal_snr (PDF + PNG).")


if __name__ == "__main__":
    main()
