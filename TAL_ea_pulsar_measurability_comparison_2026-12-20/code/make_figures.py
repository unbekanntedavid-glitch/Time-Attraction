#!/usr/bin/env python3
"""make_figures.py — Publication-quality figures for the TAL targeted measurability comparison.

Generates 3 high-DPI PNG + PDF figures in figures/:
  1. fig1_signal_envelopes_vs_precision.png/.pdf — Simultaneous signals at exact optimal jointly ALLOWED
     points vs separated error budgets (sigma_obs, sigma_astro, sigma_tot).
  2. fig2_required_precision_and_joint_test.png/.pdf — Required 3-sigma & 5-sigma improvement factors
     and reachable c_14 discovery thresholds (total-budget vs timing-only systematics floor).
  3. fig3_tal_vs_ea_consistency_ratios.png/.pdf — TAL vs generic-EA cross-system structural ratio bands
     and pre-registered held-out P1 out-of-sample predictions across all 4 nuclear EOSs.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import csv
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from measurability_config import FIG_DIR, FS_PER_S_TO_S_PER_S, RES_DIR

os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 200,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.28,
})


def make_fig1(summary):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), constrained_layout=True)

    pt_s1_1 = summary["pillar_2_joint_allowed_maxima_same_point"]["MAX_JOINT_SNR_FRESH"]
    pt_s1_100 = summary["pillar_2_joint_allowed_maxima_same_point"]["J0337"]

    labels = ["J0337\n(SEP)", "J1738\n(NS-WD)", "J1012\n(NS-WD)", "J0348\n(Ant13)", "J0348\n(Saffer25+opt)", "Joint\n(Fresh)"]
    keys = ["J0337", "J1738", "J1012", "J0348_BASELINE", "J0348_FRESH_CHIME"]

    snr_pt1 = [pt_s1_1["simultaneous_channels_at_this_exact_point"][k]["snr_curr"] for k in keys] + [
        pt_s1_1["simultaneous_joint_snr"]["snr_joint_J0337_plus_nswd_fresh"]
    ]
    snr_pt2 = [pt_s1_100["simultaneous_channels_at_this_exact_point"][k]["snr_curr"] for k in keys] + [
        pt_s1_100["simultaneous_joint_snr"]["snr_joint_J0337_plus_nswd_fresh"]
    ]

    x = np.arange(len(labels))
    w = 0.36
    b1 = ax1.bar(x - w / 2, snr_pt1, width=w, color="#1f77b4", label=r"Point A: $c_{14}=1.82\times 10^{-6},\; s_1^2=1$ (SLy4)")
    b2 = ax1.bar(x + w / 2, snr_pt2, width=w, color="#ff7f0e", label=r"Point B: $c_{14}=3.20\times 10^{-6},\; s_1^2=100$ (APR)")
    ax1.axhline(3.0, color="#d62728", linestyle="--", linewidth=1.3, label=r"$3\sigma$ separation threshold")
    ax1.axhline(1.0, color="#555555", linestyle=":", linewidth=1.0, label=r"$1\sigma$ level")
    for bar in list(b1) + list(b2):
        h = bar.get_height()
        ax1.text(bar.get_x() + bar.get_width() / 2, h + 0.05, f"{h:.2f}", ha="center", va="bottom", fontsize=7.5)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels)
    ax1.set_ylim(0, 3.55)
    ax1.set_ylabel(r"Simultaneous $\mathrm{SNR} = |\mathrm{signal}| / \sigma_{\mathrm{tot}}$")
    ax1.set_title("(a) Simultaneous SNR at Exact Jointly Allowed 95% CL Points")
    ax1.legend(loc="upper left", frameon=True)

    nswd_keys = ["J1738", "J1012", "J0348_BASELINE", "J0348_FRESH_CHIME"]
    nswd_labels = ["J1738\n(Freire+12)", "J1012\n(Ding+20)", "J0348\n(Antoniadis+13)", "J0348 Fresh\n(Saffer+25 + opt)"]
    s_obs = [pt_s1_1["simultaneous_channels_at_this_exact_point"][k]["sigma_obs"] / FS_PER_S_TO_S_PER_S for k in nswd_keys]
    s_ast = [pt_s1_1["simultaneous_channels_at_this_exact_point"][k]["sigma_astro"] / FS_PER_S_TO_S_PER_S for k in nswd_keys]
    sig_pt1 = [pt_s1_1["simultaneous_channels_at_this_exact_point"][k]["abs_pred"] / FS_PER_S_TO_S_PER_S for k in nswd_keys]

    x2 = np.arange(len(nswd_labels))
    w2 = 0.25
    ax2.bar(x2 - w2, s_obs, width=w2, color="#2ca02c", label=r"$\sigma_{\mathrm{obs}}$ (radio timing)")
    ax2.bar(x2, s_ast, width=w2, color="#9467bd", label=r"$\sigma_{\mathrm{astro}}$ (distance / Galactic / WD mass)")
    ax2.bar(x2 + w2, sig_pt1, width=w2, color="#1f77b4", label=r"Max allowed $|\dot{P}_b^{\mathrm{exc}}|$ (Point A)")
    ax2.set_yscale("log")
    ax2.set_ylim(0.3, 120)
    ax2.set_xticks(x2)
    ax2.set_xticklabels(nswd_labels)
    ax2.set_ylabel(r"Magnitude $[\mathrm{fs\,s^{-1}}]$")
    ax2.set_title("(b) NS-WD Error-Budget Breakdown vs. Max Allowed Signal")
    ax2.legend(loc="upper left", frameon=True)

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG_DIR, f"fig1_signal_envelopes_vs_precision.{ext}"))
    plt.close(fig)


def make_fig2(summary):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), constrained_layout=True)

    bms = [ev for ev in summary["pillar_2_benchmark_joint_points"] if ev["point"]["s1_sq"] == 1.0 and ev["point"]["c14"] > 0]
    bms.sort(key=lambda r: r["point"]["c14"])
    c14_arr = np.array([r["point"]["c14"] for r in bms])
    f3_j0337 = np.array([r["channels"]["J0337"]["f_imp_3sigma"] for r in bms])
    f3_j1738 = np.array([r["channels"]["J1738"]["f_imp_3sigma"] for r in bms])
    f3_j1012 = np.array([r["channels"]["J1012"]["f_imp_3sigma"] for r in bms])
    f3_j0348f = np.array([r["channels"]["J0348_FRESH_CHIME"]["f_imp_3sigma"] for r in bms])
    f3_joint = np.array([r["joint_snr"]["f_imp_joint_3sigma_fresh"] for r in bms])

    ax1.loglog(c14_arr, f3_j1012, "s--", color="#8c564b", label=r"J1012 alone ($3\sigma$)")
    ax1.loglog(c14_arr, f3_j1738, "^--", color="#2ca02c", label=r"J1738 alone ($3\sigma$)")
    ax1.loglog(c14_arr, f3_j0337, "o-", color="#ff7f0e", label=r"J0337 SEP alone ($3\sigma$)")
    ax1.loglog(c14_arr, f3_j0348f, "d-", color="#9467bd", label=r"J0348 fresh+opt alone ($3\sigma$)")
    ax1.loglog(c14_arr, f3_joint, "k-", linewidth=2.2, label=r"Joint J0337 + NS-WD ($3\sigma$)")
    ax1.axvline(1.824e-6, color="#d62728", linestyle=":", linewidth=1.3, label=r"95% CL limit ($s_1^2=1$)")
    ax1.axhline(1.0, color="#666666", linestyle="-.", linewidth=0.9)
    ax1.set_xlabel(r"Coupling $c_{14}$ ($s_1^2=1$, $\alpha_2=0$, SLy4)")
    ax1.set_ylabel(r"Required Total-Error Improvement $F_{\mathrm{imp}}(3\sigma)$")
    ax1.set_title(r"(a) Required $3\sigma$ Improvement Factor vs. $c_{14}$")
    ax1.legend(loc="lower left", frameon=True)

    dt = summary["pillar_3_discovery_thresholds"]
    f_vals = np.array([x["f_imp"] for x in dt["total_budget_scaling"]["JOINT_FRESH"]["s1_sq_1"]])
    c_jnt_tot = np.array([x["c14_3sigma"] for x in dt["total_budget_scaling"]["JOINT_FRESH"]["s1_sq_1"]])
    c_jnt_tim = np.array([x["c14_3sigma"] for x in dt["timing_only_scaling"]["JOINT_FRESH"]["s1_sq_1"]])
    c_0337_tim = np.array([x["c14_3sigma"] for x in dt["timing_only_scaling"]["J0337"]["s1_sq_1"]])
    c_0348_tim = np.array([x["c14_3sigma"] for x in dt["timing_only_scaling"]["J0348_FRESH_CHIME"]["s1_sq_1"]])
    c_1012_tim = np.array([x["c14_3sigma"] for x in dt["timing_only_scaling"]["J1012"]["s1_sq_1"]])

    ax2.loglog(f_vals, c_1012_tim, "s:", color="#8c564b", label="J1012 timing-only (astro floor)")
    ax2.loglog(f_vals, c_0348_tim, "d:", color="#9467bd", label="J0348 fresh timing-only (WD mass floor)")
    ax2.loglog(f_vals, c_0337_tim, "o--", color="#ff7f0e", label="J0337 SEP timing-only")
    ax2.loglog(f_vals, c_jnt_tim, "b--", linewidth=1.6, label="Joint J0337+NS-WD (timing-only)")
    ax2.loglog(f_vals, c_jnt_tot, "k-", linewidth=2.2, label="Joint J0337+NS-WD (full error reduction)")
    ax2.axhline(1.824e-6, color="#d62728", linestyle=":", linewidth=1.3, label=r"Current 95% CL ($s_1^2=1$)")
    ax2.set_xlabel(r"Precision Improvement Factor $F$")
    ax2.set_ylabel(r"Reachable $3\sigma$ Threshold $c_{14}$")
    ax2.set_title(r"(b) Reachable $c_{14}$: Total-Budget vs. Timing-Only Floor")
    ax2.legend(loc="lower left", frameon=True, fontsize=7.8)

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG_DIR, f"fig2_required_precision_and_joint_test.{ext}"))
    plt.close(fig)


def make_fig3(summary):
    rows = []
    with open(os.path.join(RES_DIR, "tal_vs_ea_ratio_bands.csv"), "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append(r)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8), constrained_layout=True)

    eos_colors = {"SLy4": "#1f77b4", "BSk24": "#2ca02c", "DD2": "#ff7f0e", "APR": "#d62728"}
    eos_markers = {"SLy4": "o", "BSk24": "s", "DD2": "^", "APR": "d"}

    for eos in ("SLy4", "BSk24", "DD2", "APR"):
        sub = [r for r in rows if r["eos"] == eos]
        s1 = [float(r["s1_sq"]) for r in sub]
        val = [float(r["R_J0337_per_J1738_fs"]) * 1e6 for r in sub]
        ax1.semilogx(s1, val, marker=eos_markers[eos], color=eos_colors[eos], linewidth=1.8, label=eos)
    ax1.set_xlabel(r"Spin-1 Speed Squared $s_1^2$ (luminal slice $c_{13}=0$, $\alpha_2=0$)")
    ax1.set_ylabel(r"$|\Delta_{\mathrm{J0337}}| / (|\dot{P}_{b,\mathrm{J1738}}^{\mathrm{exc}}| / \mathrm{fs\,s^{-1}})\; [\times 10^{-6}]$")
    ax1.set_title(r"(a) SEP-to-Dipole Ratio ($c_{14}$ Cancels; Pinpoints $s_1^2$)")
    ax1.legend(loc="upper left", frameon=True, title="Nuclear EOS")

    for eos in ("SLy4", "BSk24", "DD2", "APR"):
        sub = [r for r in rows if r["eos"] == eos]
        x_val = [float(r["R_J1012_over_J1738"]) for r in sub]
        y_val = [float(r["R_J0348_over_J1738"]) for r in sub]
        ax2.plot(x_val, y_val, marker=eos_markers[eos], color=eos_colors[eos], linewidth=1.8, markersize=6, label=eos)
    ax2.axhspan(5.06, 6.42, color="#1f77b4", alpha=0.10, label="TAL H1 band [5.06, 6.42]")
    ax2.axvspan(0.763, 0.858, color="#2ca02c", alpha=0.10, label="TAL J1012/J1738 [0.763, 0.858]")
    ax2.set_xlabel(r"Pairwise Ratio $|\dot{P}_{b,\mathrm{J1012}}^{\mathrm{exc}}| / |\dot{P}_{b,\mathrm{J1738}}^{\mathrm{exc}}|$")
    ax2.set_ylabel(r"Held-Out Ratio $|\dot{P}_{b,\mathrm{J0348}}^{\mathrm{exc}}| / |\dot{P}_{b,\mathrm{J1738}}^{\mathrm{exc}}|$")
    ax2.set_title("(b) Pre-Registered TAL Consistency Box (Held-Out H1)")
    ax2.legend(loc="lower right", frameon=True, fontsize=8.0)

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG_DIR, f"fig3_tal_vs_ea_consistency_ratios.{ext}"))
    plt.close(fig)


def main():
    with open(os.path.join(RES_DIR, "measurability_summary.json"), "r", encoding="utf-8") as f:
        summary = json.load(f)
    make_fig1(summary)
    make_fig2(summary)
    make_fig3(summary)
    print("Generated 3 publication figures (PNG + PDF) in", FIG_DIR)


if __name__ == "__main__":
    main()
