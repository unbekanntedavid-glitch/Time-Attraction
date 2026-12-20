#!/usr/bin/env python3
"""make_figures.py — Publication-quality figures (PNG + PDF) for the TAL luminal-tensor EA (c_13=0)
reachable-window forecast and EA consistency test in the fixed TAL realization.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from roadmap_config import CHANNELS, FIG_DIR, FS_PER_S_TO_S_PER_S, RES_DIR

os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 220,
    "savefig.dpi": 220,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def load_summary():
    with open(os.path.join(RES_DIR, "roadmap_summary.json"), "r", encoding="utf-8") as f:
        return json.load(f)


def make_fig1(summ):
    """Fig 1: 2D reachability contours (F_obs, F_astro) for J0348, J1738, J1012 vs J0337 systematics-free scaling."""
    fig, axes = plt.subplots(1, 4, figsize=(14.5, 3.8), constrained_layout=True)

    nswd_specs = [
        ("J0348_FRESH", "J0348_FRESH_OBS", "PSR J0348+0432\n(CHIME + non-GR opt)"),
        ("J1738",       "J1738",           "PSR J1738+0333\n(NS-WD)"),
        ("J1012",       "J1012",           "PSR J1012+5307\n(FIX 1: Ding+2020)"),
    ]
    pred_at_1e6 = {}
    for r in summ["pillar2_nswd_2d_requirements"]:
        if abs(r["c14"] - 1.0e-6) < 1e-12:
            pred_at_1e6[r["channel"]] = r["abs_pred_fs"]

    F_grid = np.geomspace(1.0, 250.0, 180)
    Fo, Fa = np.meshgrid(F_grid, F_grid)
    c_levels = [1.824e-6, 1.0e-6, 5.0e-7, 3.0e-7, 1.0e-7]
    c_colors = ["#1b9e77", "#2b8cbe", "#756bb1", "#d95f02", "#e31a1c"]
    c_labels = [r"$1.82\times 10^{-6}$", r"$1.0\times 10^{-6}$", r"$5.0\times 10^{-7}$",
                r"$3.0\times 10^{-7}$", r"$1.0\times 10^{-7}$"]

    rm_pts = {
        "J0348_FRESH": [("R1", 3, 2), ("R2", 10, 5), ("R3", 30, 15)],
        "J1738":       [("R1", 3, 2), ("R2", 10, 5), ("R3", 30, 15)],
        "J1012":       [("R1", 2, 2), ("R2", 5, 5),  ("R3", 10, 15)],
    }

    for idx, (alias, ch_key, title) in enumerate(nswd_specs):
        ax = axes[idx]
        ch = CHANNELS[ch_key]
        s_obs0 = ch["sigma_obs"] / FS_PER_S_TO_S_PER_S
        s_ast0 = ch["sigma_astro"] / FS_PER_S_TO_S_PER_S
        sig_tot = np.hypot(s_obs0 / Fo, s_ast0 / Fa)
        p1 = pred_at_1e6[alias]
        c_req = 3.0 * sig_tot / (p1 / 1.0e-6)

        for cl, col, lab in zip(c_levels, c_colors, c_labels):
            ax.contour(Fo, Fa, c_req, levels=[cl], colors=[col], linewidths=1.8)
            if idx == 0:
                ax.plot([], [], color=col, lw=1.8, label="$c_{14}=$" + lab)

        for rname, fx, fy in rm_pts[alias]:
            ax.scatter([fx], [fy], color="black", s=28, zorder=6)
            ax.annotate(rname, (fx, fy), xytext=(4, -10), textcoords="offset points",
                        fontsize=8, fontweight="bold")

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1, 250)
        ax.set_ylim(1, 250)
        ax.set_xlabel(r"Timing gain $F_{\rm obs}$")
        if idx == 0:
            ax.set_ylabel(r"Astrophysical gain $F_{\rm astro}$")
        ax.set_title(title)
        ax.text(0.96, 0.05, r"$\sigma_{\rm obs,0}=$" + f"{s_obs0:.1f}\n" + r"$\sigma_{\rm ast,0}=$" + f"{s_ast0:.2f} fs/s",
                transform=ax.transAxes, fontsize=7.3, ha="right", va="bottom",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", alpha=0.9))

    ax4 = axes[3]
    f_arr = np.geomspace(1.0, 150.0, 120)
    s_obs_337 = CHANNELS["J0337"]["sigma_obs"]
    s_ast_337 = CHANNELS["J0337"]["sigma_astro"]
    p1_j0337 = summ["pillar1_j0337_scenarios"][0]
    slope_337 = p1_j0337["c14_3sigma_SLy4_s1_1"] / p1_j0337["sigma_tot"]
    c3_337 = slope_337 * np.hypot(s_obs_337 / f_arr, s_ast_337)

    for alias, ch_key, col, ls in [
        ("J0348_FRESH", "J0348_FRESH_OBS", "#e41a1c", "--"),
        ("J1738",       "J1738",           "#377eb8", "-."),
        ("J1012",       "J1012",           "#984ea3", ":"),
    ]:
        ch = CHANNELS[ch_key]
        s_o = ch["sigma_obs"] / FS_PER_S_TO_S_PER_S
        s_a = ch["sigma_astro"] / FS_PER_S_TO_S_PER_S
        c3_to = 3.0 * np.hypot(s_o / f_arr, s_a) / (pred_at_1e6[alias] / 1.0e-6)
        ax4.plot(f_arr, c3_to, color=col, ls=ls, lw=1.7, label=f"{alias.replace('_FRESH','')} (timing only)")

    ax4.plot(f_arr, c3_337, color="#1b9e77", lw=2.3, label="J0337+1715 (timing only)")
    ax4.axhspan(1.0e-7, 1.658e-6, color="#d9f0d3", alpha=0.45, label="Allowed (L-Ant13)")
    ax4.axhline(5.559e-7, color="#e31a1c", ls="--", lw=1.0, alpha=0.8)
    ax4.text(1.3, 4.1e-7, "L-Fresh-Obs max", fontsize=7.2, color="#b2182b")
    ax4.set_xscale("log")
    ax4.set_yscale("log")
    ax4.set_xlim(1, 150)
    ax4.set_ylim(8e-8, 3e-5)
    ax4.set_xlabel(r"Timing-only gain $F_{\rm obs}$ ($F_{\rm astro}=1$)")
    ax4.set_ylabel(r"$3\sigma$ threshold in $c_{14}$ (SLy4, $s_1^2=1$)")
    ax4.set_title("Timing-Only Scaling vs.\nAstrophysical Walls")
    ax4.legend(loc="upper right", fontsize=6.9, framealpha=0.9)

    axes[0].legend(loc="upper right", fontsize=6.7, title=r"$3\sigma$ contours", title_fontsize=7.0, framealpha=0.93)
    fig.suptitle(r"Breaking the Astrophysical Systematics Wall in NS-WD Binaries vs. J0337+1715 ($3\sigma$, SLy4, $s_1^2=1$, $\alpha_2=0$)", fontsize=11, fontweight="bold")
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG_DIR, f"fig1_2d_reachability_and_astro_wall.{ext}"))
    plt.close(fig)


def make_fig2(summ):
    """Fig 2: Concrete future roadmap (S0 -> R1 -> R2 -> R3) 3-sigma & 5-sigma c_14 thresholds across branches."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.6), sharey=True, constrained_layout=True)

    scen_order = ["S0_CURRENT", "R1_NEAR_2030", "R2_MID_2035", "R3_LONG_2040"]
    scen_labels = ["S0\n(2026)", "R1\n(~2030)", "R2\n(~2035)", "R3\n(~2040)"]
    x = np.arange(len(scen_order))

    panels = [
        (ax1, "L_ANT13",     "Branch L-Ant13 (Baseline J0348 Likelihood & SNR)"),
        (ax2, "L_FRESH_OBS", "Branch L-Fresh-Obs (Self-Consistent Saffer+2025+opt)"),
    ]

    ch_styles = [
        ("J0337",     "J0337+1715 (SEP)",          "#1b9e77", "o", "-"),
        ("J1738",     "J1738+0333 (NS-WD)",        "#377eb8", "s", "--"),
        ("J1012",     "J1012+5307 (FIX 1)",        "#984ea3", "^", ":"),
        ("J0348",     "J0348+0432 (NS-WD)",        "#e41a1c", "D", "-."),
        ("JOINT_4CH", r"Joint 4-Channel ($3\sigma$)", "#000000", "*", "-"),
    ]

    rows = summ["pillar2_roadmap_thresholds"]
    for ax, bkey, title in panels:
        sub = {r["scenario"]: r for r in rows if r["branch"] == bkey and r["s1_sq"] == 1.0}
        c_max = sub["S0_CURRENT"]["c14_allowed_95cl"]

        ax.axhspan(1.0e-7, c_max, color="#ccebc5", alpha=0.45, label=f"95% CL Allowed (<= {c_max:.2e})")
        ax.axhline(c_max, color="#006837", lw=1.6, ls="--")

        for ch, lab, col, mk, ls in ch_styles:
            y3 = [sub[sc][f"c14_3s_{ch}"] for sc in scen_order]
            lw = 2.4 if ch == "JOINT_4CH" else 1.6
            ms = 8 if ch == "JOINT_4CH" else 5.5
            ax.plot(x, y3, color=col, marker=mk, ls=ls, lw=lw, markersize=ms, label=lab)

        y5 = [sub[sc]["c14_5s_JOINT_4CH"] for sc in scen_order]
        ax.plot(x, y5, color="#444444", marker="x", ls="--", lw=1.4, markersize=5.5, label=r"Joint 4-Channel ($5\sigma$)")

        ax.set_xticks(x)
        ax.set_xticklabels(scen_labels)
        ax.set_yscale("log")
        ax.set_ylim(9e-8, 3.5e-5)
        ax.set_title(title, fontsize=10.2, fontweight="bold")
        ax.legend(loc="upper right", fontsize=7.4, framealpha=0.92)

    ax1.set_ylabel(r"Reachable $c_{14}$ discovery threshold (SLy4, $s_1^2=1$, $\alpha_2=0$)")
    fig.suptitle(r"Next-Generation Pulsar Roadmap: Self-Consistent $3\sigma$ & $5\sigma$ Reach in $c_{14}$", fontsize=11.5, fontweight="bold")
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG_DIR, f"fig2_roadmap_discovery_thresholds.{ext}"))
    plt.close(fig)


def make_fig3(summ):
    """Fig 3: 3-Zone Discovery vs. Out-of-Sample EA Consistency Test in the Fixed TAL Realization."""
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.5), sharey=True, constrained_layout=True)

    scen_order = ["S0_CURRENT", "R1_NEAR_2030", "R2_MID_2035", "R3_LONG_2040"]
    scen_labels = ["S0\n(2026)", "R1\n(~2030)", "R2\n(~2035)", "R3\n(~2040)"]
    branches = [
        ("L_ANT13",             "Branch L-Ant13\n(c14 <= 1.66e-6)"),
        ("L_FRESH_OBS",         "Branch L-Fresh-Obs\n(Real +42.3 fs/s, c14 <= 5.56e-7)"),
        ("L_FRESH_ZERO_OFFSET", "Branch L-Fresh-ZeroOffset\n(Sensitivity proj., c14 <= 1.40e-6)"),
    ]

    p3_sly4 = [
        r for r in summ["pillar3_three_zone_boundaries_sly4_s1_1"]
        if r["protocol"] == "P1_PRIMARY"
    ]

    y_min, y_max = 1.0e-7, 3.2e-6
    col_z1 = "#e0e0e0"
    col_z2 = "#fee08b"
    col_z3 = "#66c2a5"
    col_ex = "#f4cccc"

    for ax, (bkey, title) in zip(axes, branches):
        sub = {r["scenario"]: r for r in p3_sly4 if r["branch"] == bkey}
        for i, sc in enumerate(scen_order):
            r = sub[sc]
            c_max = r["c14_allowed_95cl"]
            z12 = min(r["c14_zone_I_II_3sigma"], c_max)
            z23 = min(r["c14_zone_II_III_3sigma"], c_max)
            z12 = max(z12, y_min)
            z23 = max(z23, z12)

            if z12 > y_min:
                ax.bar(i, z12 - y_min, bottom=y_min, width=0.68, color=col_z1, edgecolor="#666666", lw=0.8)
            if z23 > z12:
                ax.bar(i, z23 - z12, bottom=z12, width=0.68, color=col_z2, edgecolor="#b38600", lw=0.9)
            if c_max > z23:
                ax.bar(i, c_max - z23, bottom=z23, width=0.68, color=col_z3, edgecolor="#1b7837", lw=1.0)
                trig = r["first_heldout_trigger_3sigma"].replace("SOLAR_SYSTEM_PPN", "PPN a1")
                ax.text(i, math.sqrt(z23 * c_max), f"Zone III\n({trig})", ha="center", va="center",
                        fontsize=7.3, fontweight="bold", color="#00441b")
            if y_max > c_max:
                ax.bar(i, y_max - c_max, bottom=c_max, width=0.68, color=col_ex, edgecolor="#cc0000", lw=0.7, hatch="//", alpha=0.55)

            if z23 > z12 * 1.25:
                ax.text(i, math.sqrt(z12 * z23), "Zone II", ha="center", va="center",
                        fontsize=7.5, fontweight="bold", color="#7f5200")

        ax.axhline(sub["S0_CURRENT"]["c14_allowed_95cl"], color="#990000", lw=1.4, ls="--")
        ax.set_xticks(range(len(scen_order)))
        ax.set_xticklabels(scen_labels)
        ax.set_yscale("log")
        ax.set_ylim(y_min, y_max)
        ax.set_title(title, fontsize=9.6, fontweight="bold")

    axes[0].set_ylabel(r"Coupling $c_{14}$ (SLy4, $s_1^2=1$, $\alpha_2=0$, Protocol P1)")
    legend_handles = [
        Patch(fc=col_z1, ec="#666666", label=r"Zone I: Undetectable ($<3\sigma$ on calibration)"),
        Patch(fc=col_z2, ec="#b38600", label=r"Zone II: GR Deviation Detected, Generic-EA Ambiguous (held-out $<3\sigma$)"),
        Patch(fc=col_z3, ec="#1b7837", label=r"Zone III: EA Consistency Test in Fixed TAL Realization ($c_{13}=0$; not unique vs generic $c_{13}=0$ EA)"),
        Patch(fc=col_ex, ec="#cc0000", hatch="//", alpha=0.55, label="Excluded at 95% CL (self-consistent branch ceiling)"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", ncol=2, fontsize=7.6,
               bbox_to_anchor=(0.5, -0.15), framealpha=0.95)
    fig.suptitle(r"3-Zone Map: GR-Deviation Discovery vs. Out-of-Sample EA Consistency Test in the Fixed TAL Realization ($3\sigma$, Protocol P1)",
                 fontsize=10.6, fontweight="bold")
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG_DIR, f"fig3_three_zone_ea_consistency_map.{ext}"), bbox_inches="tight")
    plt.close(fig)


def main():
    summ = load_summary()
    make_fig1(summ)
    make_fig2(summ)
    make_fig3(summ)
    print("Generated Fig 1, Fig 2, Fig 3 (PNG + PDF) in", FIG_DIR)


if __name__ == "__main__":
    main()
