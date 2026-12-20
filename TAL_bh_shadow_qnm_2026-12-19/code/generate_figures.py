#!/usr/bin/env python3
"""Generate 4 publication-grade 300-DPI figures for the luminal TAL-Einstein-Aether
vacuum black-hole shadow and quasinormal ringdown study.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

NAVY = "#183A62"
TEAL = "#1B7F79"
CRIMSON = "#B03030"
AMBER = "#C97A1A"
PURPLE = "#6A3D9A"
SLATE = "#4A5568"


def main():
    with open(os.path.join(RES_DIR, "bh_metric_shadow.json"), "r", encoding="utf-8") as fh:
        bh = json.load(fh)
    with open(os.path.join(RES_DIR, "bh_qnm_results.json"), "r", encoding="utf-8") as fh:
        qnm = json.load(fh)
    wf = np.load(os.path.join(RES_DIR, "td_waveforms.npz"))

    sols = bh["solutions"]
    o1 = bh["o1_analytic_perturbation"]
    c14 = np.array([r["c14"] for r in sols])
    r_mh = np.array([r["r_MH_over_M"] for r in sols])
    r_uh = np.array([r["r_UH_over_M"] for r in sols])
    uh_mh = np.array([r["r_UH_over_r_MH"] for r in sols])
    r_ph = np.array([r["r_ph_over_M"] for r in sols])
    b_crit = np.array([r["b_crit_over_M"] for r in sols])
    db_pct = np.array([r["delta_b_crit_rel"] * 100.0 for r in sols])
    r_isco = np.array([r["r_ISCO_over_M"] for r in sols])
    th_rat = np.array([r["T_H_over_T_H_GR"] for r in sols])

    # -------------------------------------------------------------------------
    # Figure 1: Metric Horizon, Universal Horizon & Hawking Temperature
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))

    ax1.plot(c14, r_mh, color=NAVY, lw=2.2, marker="o", ms=4, label=r"$r_{\rm MH}/M \equiv r_{s0}/M$")
    ax1.plot(c14, r_uh, color=CRIMSON, lw=2.2, marker="s", ms=4, label=r"Universal horizon $r_{\rm UH}/M$")
    ax1.axhline(2.0, color=SLATE, ls=":", lw=1.0, alpha=0.7)
    ax1.set_xlabel(r"Luminal aether coupling $c_{14}$")
    ax1.set_ylabel(r"Horizon radius / $M$")
    ax1.set_title("Metric (= Spin-0) & Universal Horizons")
    ax1.set_xlim(-0.01, 0.47)
    ax1.set_ylim(1.35, 2.08)

    ax1_r = ax1.twinx()
    ax1_r.plot(c14, uh_mh, color=TEAL, lw=1.8, ls="--", marker="^", ms=3.5, label=r"Ratio $r_{\rm UH}/r_{\rm MH}$")
    ax1_r.set_ylabel(r"Ratio $r_{\rm UH} / r_{\rm MH}$", color=TEAL)
    ax1_r.tick_params(axis="y", labelcolor=TEAL)
    ax1_r.set_ylim(0.695, 0.765)
    ax1_r.grid(False)

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1_r.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="center right", frameon=True, facecolor="white", framealpha=0.9)

    ax2.plot(c14, (th_rat - 1.0) * 100.0, color=CRIMSON, lw=2.2, marker="o", ms=4, label=r"$\Delta T_H / T_{H,\rm GR}$ (%)")
    ax2.plot(c14, (r_mh / 2.0 - 1.0) * 100.0, color=NAVY, lw=2.0, marker="s", ms=3.5, label=r"$\Delta r_{\rm MH} / r_{\rm MH,GR}$ (%)")
    ax2.plot(c14, (r_ph / 3.0 - 1.0) * 100.0, color=TEAL, lw=2.0, marker="^", ms=3.5, label=r"$\Delta r_{\rm ph} / r_{\rm ph,GR}$ (%)")
    ax2.plot(c14, (r_isco / 6.0 - 1.0) * 100.0, color=AMBER, lw=2.0, marker="d", ms=3.5, label=r"$\Delta r_{\rm ISCO} / r_{\rm ISCO,GR}$ (%)")
    ax2.plot(c14, 4.0 * o1["d_kappa_M_dc14"] * c14 * 100.0, color=CRIMSON, ls=":", lw=1.4, label=r"$O(c_{14})$ analytic $T_H$ slope")
    ax2.axhline(0.0, color=SLATE, lw=0.8)
    ax2.set_xlabel(r"Luminal aether coupling $c_{14}$")
    ax2.set_ylabel("Relative shift vs Schwarzschild (%)")
    ax2.set_title("Horizon Thermodynamics & Orbital Shifts")
    ax2.set_xlim(-0.01, 0.47)
    ax2.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_bh_horizons_and_thermodynamics.png"))
    plt.close(fig)

    # -------------------------------------------------------------------------
    # Figure 2: EHT Shadow Radius Comparison (Sgr A* & M87*)
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))

    ax1.axhspan(4.31, 6.08, color=AMBER, alpha=0.14, label=r"M87* EHT $1\sigma$ $[4.31, 6.08]$")
    ax1.axhspan(4.21, 5.56, color=TEAL, alpha=0.12, label=r"Sgr A* EHT $2\sigma$ $[4.21, 5.56]$")
    ax1.axhspan(4.55, 5.22, color=TEAL, alpha=0.25, label=r"Sgr A* EHT $1\sigma$ $[4.55, 5.22]$")
    ax1.axhline(3.0 * math.sqrt(3.0), color=SLATE, ls="--", lw=1.2, label=r"Schwarzschild $3\sqrt{3} \approx 5.196$")
    ax1.plot(c14, b_crit, color=NAVY, lw=2.5, marker="o", ms=4, label=r"Luminal TAL-EA $b_{\rm crit}(c_{14})/M$")
    ax1.axvline(0.5, color=CRIMSON, ls=":", lw=1.5, label=r"Stability bound $c_{14}=0.5$")
    ax1.set_xlabel(r"Luminal aether coupling $c_{14}$")
    ax1.set_ylabel(r"Shadow radius $b_{\rm crit} / M$")
    ax1.set_title("Shadow Radius vs EHT Sgr A* & M87* Bounds")
    ax1.set_xlim(-0.01, 0.52)
    ax1.set_ylim(4.10, 6.20)
    ax1.legend(loc="lower left", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)

    o1_db_pct = (o1["d_bcrit_over_M_dc14"] / (3.0 * math.sqrt(3.0))) * c14 * 100.0
    ax2.plot(c14, db_pct, color=NAVY, lw=2.3, marker="o", ms=4.5, label=r"Exact nonlinear $\Delta b_{\rm crit}/b_{\rm crit,GR}$")
    ax2.plot(c14, o1_db_pct, color=CRIMSON, lw=1.7, ls="--", label=r"Exact $O(c_{14})$ slope ($-0.3256\% \times c_{14}$)")
    ax2.axhline(0.0, color=SLATE, lw=0.8)
    ann_txt = "Max shift at c14 = 0.45:\n%.4f%%" % db_pct[-1]
    ax2.annotate(
        ann_txt,
        xy=(0.45, db_pct[-1]),
        xytext=(0.22, -0.125),
        arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.2),
        fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F4F7FB", ec=NAVY, lw=0.8),
    )
    ax2.set_xlabel(r"Luminal aether coupling $c_{14}$")
    ax2.set_ylabel(r"Fractional shadow shift $\Delta b_{\rm crit} / b_{\rm crit,GR}$ (%)")
    ax2.set_title(r"Zoomed Shadow Shift & $O(c_{14})$ Perturbative Check")
    ax2.set_xlim(-0.01, 0.47)
    ax2.set_ylim(-0.165, 0.015)
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_eht_shadow_comparison.png"))
    plt.close(fig)

    # -------------------------------------------------------------------------
    # Figure 3: QNM Shifts (Pade-WKB vs 1+1D TD-Prony) & Ringdown Waveform
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))

    styles = [
        ("s2_l2_n0", r"$s=2, \ell=2$ (axial, decoupled)", NAVY),
        ("s0_l2_n0", r"$s=0, \ell=2$ (scalar)", TEAL),
        ("s1_l2_n0", r"$s=1, \ell=2$ (EM)", AMBER),
    ]
    for mkey, lbl, col in styles:
        rows_m = qnm["qnm_modes"][mkey]
        xc = np.array([r["c14"] for r in rows_m])
        dtau_p = np.array([r["delta_tau_rel_pade33"] * 100.0 for r in rows_m])
        dtau_t = np.array([r["delta_tau_rel_td"] * 100.0 for r in rows_m])
        dwR_p = np.array([r["delta_wR_rel_pade33"] * 100.0 for r in rows_m])
        ax1.plot(xc, dtau_p, color=col, lw=2.0, label=lbl + r" $\Delta\tau/\tau$ (Padé)")
        ax1.scatter(xc, dtau_t, color=col, s=22, marker="x", zorder=5)
        ax1.plot(xc, dwR_p, color=col, lw=1.3, ls=":")

    ax1.scatter([], [], color=SLATE, s=24, marker="x", label="1+1D GPP TD-Prony markers")
    ax1.plot([], [], color=SLATE, lw=1.4, ls=":", label=r"Frequency shift $\Delta\omega_R/\omega_R$ ($\leq +0.32\%$)")
    ax1.set_xlabel(r"Luminal aether coupling $c_{14}$")
    ax1.set_ylabel("Relative QNM shift vs Schwarzschild (%)")
    ax1.set_title(r"QNM Damping Time $\Delta\tau/\tau$ vs Frequency $\Delta\omega_R/\omega_R$ ($\ell=2$)")
    ax1.set_xlim(-0.01, 0.47)
    ax1.set_ylim(-0.15, 4.45)
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)

    t0 = wf["t_c14_0p000"]
    y0 = np.abs(wf["y_c14_0p000"])
    t45 = wf["t_c14_0p450"]
    y45 = np.abs(wf["y_c14_0p450"])
    mask0 = (t0 >= 15.0) & (t0 <= 85.0)
    mask45 = (t45 >= 15.0) & (t45 <= 85.0)
    ax2.semilogy(t0[mask0], np.maximum(y0[mask0], 1e-10), color=NAVY, lw=1.5, label=r"GR ($c_{14}=0$)")
    ax2.semilogy(t45[mask45], np.maximum(y45[mask45], 1e-10), color=CRIMSON, lw=1.4, ls="--", label=r"Luminal TAL-EA ($c_{14}=0.45$)")
    ax2.axvspan(35.0, 68.0, color=TEAL, alpha=0.10, label="Prony extraction window")
    ax2.set_xlabel(r"Coordinate time $t / M$ (at $r_*^{\rm obs} = 15 M$)")
    ax2.set_ylabel(r"Ringdown amplitude $|\Psi(t)|$")
    ax2.set_title(r"1+1D GPP Time-Domain Ringdown ($s=2, \ell=2$)")
    ax2.set_xlim(15.0, 85.0)
    ax2.set_ylim(1e-5, 2.0)
    ax2.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_qnm_shifts_and_ringdown.png"))
    plt.close(fig)

    # -------------------------------------------------------------------------
    # Figure 4: Multi-Regime Luminal TAL-EA Constraint Hierarchy
    # -------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(9.6, 4.3))

    labels = [
        "Stability domain ($c_2 > 0$)",
        "EHT Shadow: M87* & Sgr A*\n(vacuum BH, no EOS dep.)",
        "LVK BH Ringdown (~10%)\n(vacuum BH, decoupled $s=2$)",
        "ET / CE BH Ringdown ($\\sim 1\\%\\,\\tau_{220}$)\n(vacuum BH, decoupled $s=2$)",
        "GW170817 BNS Inspiral (90% CL)\n(4 nuclear EOSs)",
        "LISA SMBH Ringdown ($\\sim 0.1\\%\\,\\tau_{220}$)\n(vacuum BH, decoupled $s=2$)",
        "ET-D / CE BNS Inspiral ($1.6+1.2\\,M_\\odot$)\n(100 Mpc, 4 nuclear EOSs)",
        "Double Pulsar PSR J0737-3039A/B\n(95% CL, 4 nuclear EOSs)",
    ]
    vals = [0.50, 0.50, 0.50, 0.11, 0.0342, 0.011, 1.30e-5, 5.14e-6]
    colors = [SLATE, AMBER, AMBER, TEAL, PURPLE, TEAL, NAVY, CRIMSON]
    y_pos = np.arange(len(labels))[::-1]

    ax.barh(y_pos, vals, height=0.58, color=colors, alpha=0.82, edgecolor="black", linewidth=0.6)
    ax.set_xscale("log")
    ax.set_xlim(1e-6, 1.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel(r"Upper bound on luminal TAL-Einstein-Aether coupling $c_{14}$")
    ax.set_title(r"Multi-Regime Constraints on Luminal TAL-Einstein-Aether Gravity ($c_{13}=0, \alpha_2=0, s_0^2=1$)")

    annots = [
        "Theory bound: $c_{14} < 0.50$",
        "Unconstrained in $[0, 0.5)$ ($|\\Delta b/b| \\leq 0.14\\%$)",
        "Unconstrained in $[0, 0.5)$ ($\\Delta\\tau/\\tau \\leq 4.0\\%$)",
        "$c_{14} \\lesssim 0.11$ (from $1\\%$ $\\tau_{220}$)",
        "$c_{14} < (2.31\\text{--}3.42)\\times 10^{-2}$",
        "$c_{14} \\lesssim 0.011$ (from $0.1\\%$ $\\tau_{220}$)",
        "$c_{14} < 8.58\\times 10^{-6}$ (SLy4) / $1.30\\times 10^{-5}$ (DD2)",
        "$c_{14} < (3.59\\text{--}5.14)\\times 10^{-6}$",
    ]
    for yp, v, txt in zip(y_pos, vals, annots):
        if v >= 0.49:
            ax.text(0.45, yp, txt, va="center", ha="right", fontsize=7.8, color="white", fontweight="bold")
        else:
            ax.text(v * 1.18, yp, txt, va="center", ha="left", fontsize=8.0, color="#1A202C", fontweight="bold")

    ax.axvline(0.5, color=CRIMSON, ls="--", lw=1.2, alpha=0.7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_multi_regime_c14_constraints.png"))
    plt.close(fig)

    print("Generated 4 figures in figures/.")


if __name__ == "__main__":
    main()
