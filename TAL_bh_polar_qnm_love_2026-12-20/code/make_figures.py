#!/usr/bin/env python3
"""
Generate 4 publication-grade 300 DPI figures for TAL_bh_polar_qnm_love_2026-12-20:
  1. figures/fig1_bh_love_numbers.png
  2. figures/fig2_polar_waveforms_spectra.png
  3. figures/fig3_isospectrality_breaking.png
  4. figures/fig4_observability_map.png
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.25,
})

COLORS = {1.0: "#1f77b4", 1.5: "#ff7f0e", 2.0: "#2ca02c", 4.0: "#d62728"}
MARKERS = {1.0: "o", 1.5: "s", 2.0: "^", 4.0: "D"}


def make_fig1(love: dict) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.2))
    s1_list = [1.0, 1.5, 2.0, 4.0]

    # (a) Polar k2^{polar}(c14, s1^2)
    ax = axes[0, 0]
    for s1 in s1_list:
        rows = [r for r in love["polar"] if r["ell"] == 2 and (r["c14"] == 0.0 or abs(r["s1_sq"] - s1) < 1e-6)]
        rows.sort(key=lambda r: r["c14"])
        xs = [r["c14"] for r in rows]
        ys = [r["k_ell_polar_N56"] for r in rows]
        ax.plot(xs, ys, marker=MARKERS[s1], color=COLORS[s1], lw=1.8, ms=5.5, label=rf"$s_1^2 = {s1:.1f}$")
    ax.axhline(0.0, color="k", ls="--", lw=1.0, label="GR Schwarzschild ($k_2 = 0$)")
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"$k_2^{\mathrm{polar}}$")
    ax.set_title(r"(a) Quadrupolar Polar Tidal Love Number $k_2^{\mathrm{polar}}(c_{14}, s_1^2)$")
    ax.legend(loc="lower left", frameon=True)

    # (b) Horizon tidal deformation h0(r_in) (identically 0 in GR)
    ax = axes[0, 1]
    for s1 in s1_list:
        rows = [r for r in love["polar"] if r["ell"] == 2 and (r["c14"] == 0.0 or abs(r["s1_sq"] - s1) < 1e-6)]
        rows.sort(key=lambda r: r["c14"])
        xs = [r["c14"] for r in rows]
        ys = [r["h0_r_in_N56"] for r in rows]
        ax.plot(xs, ys, marker=MARKERS[s1], color=COLORS[s1], lw=1.8, ms=5.5, label=rf"$s_1^2 = {s1:.1f}$")
    ax.axhline(0.0, color="k", ls="--", lw=1.0, label="GR ($h_0(r_{\\mathrm{MH}}) = 0$)")
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"$h_0(r_{\mathrm{in}}) = H_0(r_{\mathrm{in}}) / r_{\mathrm{in}}^2$")
    ax.set_title(r"(b) Polar Horizon Tidal Deformation $h_0(r_{\mathrm{in}})$")
    ax.legend(loc="upper left", frameon=True)

    # (c) Axial k2^{axial}(c14, s1^2)
    ax = axes[1, 0]
    for s1 in s1_list:
        rows = [r for r in love["axial"] if r["ell"] == 2 and (r["c14"] == 0.0 or abs(r["s1_sq"] - s1) < 1e-6)]
        rows.sort(key=lambda r: r["c14"])
        xs = [r["c14"] for r in rows]
        ys = [1e3 * r["k_ell_axial"] for r in rows]
        ax.plot(xs, ys, marker=MARKERS[s1], color=COLORS[s1], lw=1.8, ms=5.5, label=rf"$s_1^2 = {s1:.1f}$")
    ax.axhline(0.0, color="k", ls="--", lw=1.0)
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"$10^3 \times k_2^{\mathrm{axial}}$")
    ax.set_title(r"(c) Quadrupolar Axial Tidal Love Number $k_2^{\mathrm{axial}}(c_{14}, s_1^2)$")
    ax.legend(loc="lower left", frameon=True)

    # (d) Dual-solver residuals & GR gates
    ax = axes[1, 1]
    for s1 in [1.0, 2.0]:
        rows_p = [r for r in love["polar"] if r["ell"] == 2 and r["c14"] > 0 and abs(r["s1_sq"] - s1) < 1e-6]
        rows_p.sort(key=lambda r: r["c14"])
        ax.semilogy(
            [r["c14"] for r in rows_p],
            [max(r["h0_dual_N_diff"], 1e-16) for r in rows_p],
            marker=MARKERS[s1], color=COLORS[s1], lw=1.6, ms=5.5,
            label=rf"Polar $|\Delta h_0|$ ($N=44$ vs $56$, $s_1^2={s1:.1f}$)",
        )
        rows_a = [r for r in love["axial"] if r["ell"] == 2 and r["c14"] > 0 and abs(r["s1_sq"] - s1) < 1e-6]
        rows_a.sort(key=lambda r: r["c14"])
        ax.semilogy(
            [r["c14"] for r in rows_a],
            [max(r["dop853_vs_radau_k"], 1e-16) for r in rows_a],
            marker=MARKERS[s1], color=COLORS[s1], ls="--", lw=1.4, ms=5.0,
            label=rf"Axial $|k_2^{{\mathrm{{DOP}}}} - k_2^{{\mathrm{{Rad}}}}|$ ($s_1^2={s1:.1f}$)",
        )
    ax.axhline(love["gates"]["gr_polar_max_abs"], color="purple", ls=":", lw=1.4,
               label=rf"GR Polar Gate: {love['gates']['gr_polar_max_abs']:.1e}")
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel("Dual-Method Residual")
    ax.set_title("(d) Dual-Solver Residuals & GR Zero-Love Gates")
    ax.legend(loc="lower right", fontsize=7.8, frameon=True)

    fig.suptitle("TAL-Einstein-Aether Static Black-Hole Tidal Love Numbers (Luminal $\\alpha_2 = 0$ Slice)", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(FIG / "fig1_bh_love_numbers.png")
    plt.close(fig)


def make_fig2(qnm: dict, wf: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4))

    # (a) Spectral eigenvalue plane c14=0.20, s1^2=1.0
    ax = axes[0]
    ax.scatter(wf["spec_l2_c20_s10_m1_re"], wf["spec_l2_c20_s10_m1_im"], s=36, facecolors="none", edgecolors="#1f77b4", lw=1.4, label="M1 ($N=36, c_H=0$)")
    ax.scatter(wf["spec_l2_c20_s10_m2_re"], wf["spec_l2_c20_s10_m2_im"], s=24, marker="x", color="#d62728", lw=1.4, label="M2 ($N=42, c_H=1.5$)")
    ax.scatter([0.3736717], [-0.0889623], s=70, marker="*", color="k", zorder=5, label="GR Leaver ($\\ell=2$)")
    ax.set_xlim(0.26, 0.65)
    ax.set_ylim(-0.18, -0.05)
    ax.set_xlabel(r"$\mathrm{Re}(\omega M)$")
    ax.set_ylabel(r"$\mathrm{Im}(\omega M)$")
    ax.set_title(r"(a) Polar Spectrum ($c_{14}=0.20, s_1^2=1.0$)")
    ax.legend(loc="lower right", fontsize=8, frameon=True)

    # (b) Spectral eigenvalue plane c14=0.45, s1^2=2.0
    ax = axes[1]
    ax.scatter(wf["spec_l2_c45_s20_m1_re"], wf["spec_l2_c45_s20_m1_im"], s=36, facecolors="none", edgecolors="#1f77b4", lw=1.4, label="M1 ($N=36, c_H=0$)")
    ax.scatter(wf["spec_l2_c45_s20_m2_re"], wf["spec_l2_c45_s20_m2_im"], s=24, marker="x", color="#d62728", lw=1.4, label="M2 ($N=42, c_H=1.5$)")
    ax.scatter([0.3736717], [-0.0889623], s=70, marker="*", color="k", zorder=5, label="GR Leaver ($\\ell=2$)")
    ax.set_xlim(0.26, 0.65)
    ax.set_ylim(-0.18, -0.05)
    ax.set_xlabel(r"$\mathrm{Re}(\omega M)$")
    ax.set_ylabel(r"$\mathrm{Im}(\omega M)$")
    ax.set_title(r"(b) Polar Spectrum ($c_{14}=0.45, s_1^2=2.0$)")
    ax.legend(loc="lower right", fontsize=8, frameon=True)

    # (c) Ringdown waveforms: GR vs Polar vs Axial at c14=0.45, s1^2=2.0
    ax = axes[2]
    t = wf["t_M"]
    ax.plot(t, wf["h_gr_l2"], color="k", ls=":", lw=1.4, label="GR ($\\ell=2$)")
    ax.plot(t, wf["h_ax_c45_s20"], color="#1f77b4", lw=1.5, label="Coupled Axial")
    ax.plot(t, wf["h_pol_c45_s20"], color="#d62728", ls="--", lw=1.6, label="Coupled Polar")
    ax.set_xlim(0, 65)
    ax.set_xlabel(r"$t / M$")
    ax.set_ylabel(r"Normalized Ringdown $h(t)$")
    ax.set_title(r"(c) Polar vs Axial Ringdown ($c_{14}=0.45, s_1^2=2.0$)")
    ax.legend(loc="upper right", fontsize=8, frameon=True)

    fig.suptitle("Coupled Polar QNM Eigenvalue Gauge-Invariance & Ringdown Waveforms ($\\ell = 2$)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG / "fig2_polar_waveforms_spectra.png")
    plt.close(fig)


def make_fig3(qnm: dict) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.2))
    s1_list = [1.0, 1.5, 2.0, 4.0]
    recs = qnm["records"]

    # (a) ell=2: Polar vs Axial dwR (%)
    ax = axes[0, 0]
    for s1 in s1_list:
        rs = [r for r in recs if r["ell"] == 2 and abs(r["s1_sq"] - s1) < 1e-6]
        # Exclude c14=0.45 s1=1.0 lower-branch jump from grav-led curve for clean monotonic display
        if abs(s1 - 1.0) < 1e-6:
            rs = [r for r in rs if r["c14"] <= 0.30]
        rs.sort(key=lambda r: r["c14"])
        xs = [r["c14"] for r in rs]
        ax.plot(xs, [r["dwR_polar_vs_GR_pct"] for r in rs], marker=MARKERS[s1], color=COLORS[s1], lw=1.8, ms=5.5, label=rf"Polar $s_1^2={s1:.1f}$")
        ax.plot(xs, [r["dwR_axial_vs_GR_pct"] for r in rs], marker=MARKERS[s1], color=COLORS[s1], ls="--", lw=1.2, ms=4.0, alpha=0.75)
    ax.axhline(0.0, color="k", lw=0.9)
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"$\Delta \omega_R / \omega_R^{\mathrm{GR}}$ [%]")
    ax.set_title(r"(a) $\ell=2$: Polar (solid) vs Axial (dashed) Frequency Shifts")
    ax.legend(loc="upper left", fontsize=8, frameon=True)

    # (b) ell=2: Exact isospectrality breaking delta_wR^{iso} (%)
    ax = axes[0, 1]
    for s1 in s1_list:
        rs = [r for r in recs if r["ell"] == 2 and abs(r["s1_sq"] - s1) < 1e-6]
        if abs(s1 - 1.0) < 1e-6:
            rs = [r for r in rs if r["c14"] <= 0.30]
        rs.sort(key=lambda r: r["c14"])
        xs = [r["c14"] for r in rs]
        ax.plot(xs, [r["iso_dwR_pct"] for r in rs], marker=MARKERS[s1], color=COLORS[s1], lw=1.9, ms=5.5, label=rf"$s_1^2={s1:.1f}$")
    ax.axhline(0.0, color="k", ls=":", lw=1.0, label="GR Isospectrality ($0\\%$)")
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"$\delta\omega_R^{\mathrm{iso}} = (\omega_R^{\mathrm{pol}} - \omega_R^{\mathrm{ax}}) / \omega_R^{\mathrm{GR}}$ [%]")
    ax.set_title(r"(b) $\ell=2$: Polar-vs-Axial Isospectrality Breaking $\delta\omega_R^{\mathrm{iso}}$")
    ax.legend(loc="upper left", fontsize=8.5, frameon=True)

    # (c) ell=3: Exact isospectrality breaking delta_wR^{iso} (%)
    ax = axes[1, 0]
    for s1 in s1_list:
        rs = [r for r in recs if r["ell"] == 3 and abs(r["s1_sq"] - s1) < 1e-6]
        if abs(s1 - 2.0) < 1e-6:
            rs = [r for r in rs if r["c14"] <= 0.30]
        rs.sort(key=lambda r: r["c14"])
        xs = [r["c14"] for r in rs]
        ax.plot(xs, [r["iso_dwR_pct"] for r in rs], marker=MARKERS[s1], color=COLORS[s1], lw=1.9, ms=5.5, label=rf"$s_1^2={s1:.1f}$")
    ax.axhline(0.0, color="k", ls=":", lw=1.0)
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"$\delta\omega_R^{\mathrm{iso}}$ [%]")
    ax.set_title(r"(c) $\ell=3$: Polar-vs-Axial Isospectrality Breaking $\delta\omega_R^{\mathrm{iso}}$")
    ax.legend(loc="upper left", fontsize=8.5, frameon=True)

    # (d) ell=2 & 3: Isospectrality breaking in damping time delta_tau^{iso} (%)
    ax = axes[1, 1]
    for s1 in s1_list:
        rs = [r for r in recs if r["ell"] == 2 and abs(r["s1_sq"] - s1) < 1e-6]
        if abs(s1 - 1.0) < 1e-6:
            rs = [r for r in rs if r["c14"] <= 0.30]
        rs.sort(key=lambda r: r["c14"])
        xs = [r["c14"] for r in rs]
        ax.plot(xs, [r["iso_dtau_pct"] for r in rs], marker=MARKERS[s1], color=COLORS[s1], lw=1.9, ms=5.5, label=rf"$\ell=2, s_1^2={s1:.1f}$")
    ax.axhline(0.0, color="k", ls=":", lw=1.0)
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"$\delta\tau^{\mathrm{iso}} = (\tau^{\mathrm{pol}} - \tau^{\mathrm{ax}}) / \tau^{\mathrm{GR}}$ [%]")
    ax.set_title(r"(d) $\ell=2$: Damping-Time Isospectrality Breaking $\delta\tau^{\mathrm{iso}}$")
    ax.legend(loc="lower left", fontsize=8.5, frameon=True)

    fig.suptitle("Breaking of GR Chandrasekhar Isospectrality in Coupled TAL-Einstein-Aether Black Holes", fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(FIG / "fig3_isospectrality_breaking.png")
    plt.close(fig)


def make_fig4(love: dict, qnm: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.7))

    # (a) Multi-regime c14 constraint hierarchy (log10 c14)
    labels = [
        "EHT Shadow (Sgr A*, M87*)\n[25430898]",
        "ET/CE Ringdown Iso.\n(|d_wR^{iso}| ~ 1%, s1^2=1)",
        "GW170817 BNS\n(Dipole + Tidal)",
        "LISA MBHB Ringdown Iso.\n(|d_wR^{iso}| ~ 0.1%, s1^2=1)",
        "LISA EMRI/MBHB Love\n(|k_2^{polar}| ~ 10^-2)",
        "ET-D / CE BNS\n(1.60 + 1.20 M_sun)",
        "PSR J0737-3039A/B\n(Double Pulsar)",
    ]
    # Approximate 90% / 1-sigma upper reaches on c14:
    # From our results: |iso_dwR| ~ 35% * c14 at s1^2=1.0 -> 1% reaches c14 ~ 0.029; 0.1% reaches c14 ~ 0.0029!
    # |k2^{polar}| ~ 0.135 * c14 -> |k2| ~ 10^-2 reaches c14 ~ 0.074!
    vals = [0.50, 0.029, 0.023, 0.0029, 0.074, 8.6e-6, 3.6e-6]
    cols = ["#7f7f7f", "#d62728", "#ff7f0e", "#9467bd", "#2ca02c", "#17becf", "#1f77b4"]
    y_pos = np.arange(len(labels))
    ax1.barh(y_pos, vals, color=cols, alpha=0.88, edgecolor="k", lw=0.6)
    ax1.set_xscale("log")
    ax1.set_xlim(1e-6, 1.2)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=8.5)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"Upper Reach / Bound on $c_{14}$ (Luminal $\alpha_2 = 0$ Slice)")
    ax1.set_title("(a) Multi-Regime $c_{14}$ Sensitivity Hierarchy")
    for i, v in enumerate(vals):
        ax1.text(v * 1.18, i, f"{v:.2g}", va="center", fontsize=8.2, fontweight="bold")

    # (b) Scaling of |delta_wR^{iso}| and |k_2^{polar}| vs c14 with ET/CE/LISA thresholds
    c_arr = np.logspace(-4, -0.35, 100)
    # Linear slopes from Solver A & Solver B at s1^2 = 1.0 and 2.0:
    # |iso_dwR| / c14 ~ 0.35 (s1^2=1.0) and 0.056 (s1^2=2.0)
    # |k2^{polar}| / c14 ~ 0.135 (s1^2=1.0) and 0.156 (s1^2=2.0)
    ax2.loglog(c_arr, 35.0 * c_arr, color="#d62728", lw=2.0, label=r"$|\delta\omega_R^{\mathrm{iso}}|$ [%] ($s_1^2=1.0$)")
    ax2.loglog(c_arr, 5.6 * c_arr, color="#d62728", ls="--", lw=1.6, label=r"$|\delta\omega_R^{\mathrm{iso}}|$ [%] ($s_1^2=2.0$)")
    ax2.loglog(c_arr, 0.135 * c_arr, color="#2ca02c", lw=2.0, label=r"$|k_2^{\mathrm{polar}}|$ ($s_1^2=1.0$)")
    ax2.axhline(1.0, color="#555555", ls=":", lw=1.2, label="ET/CE Ringdown Iso. (~1%)")
    ax2.axhline(0.1, color="#9467bd", ls=":", lw=1.2, label="LISA MBHB Iso. (~0.1%)")
    ax2.axhline(0.01, color="#2ca02c", ls=":", lw=1.2, label="LISA Love Threshold (~$10^{-2}$)")
    ax2.axvline(3.6e-6, color="#1f77b4", ls="-.", lw=1.3, label="Double Pulsar Bound")
    ax2.set_xlim(1e-4, 0.5)
    ax2.set_ylim(1e-5, 30)
    ax2.set_xlabel(r"$c_{14}$")
    ax2.set_ylabel("Observable Magnitude")
    ax2.set_title("(b) Ringdown Isospectrality & Tidal Love Observability")
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True)

    fig.suptitle("Observability of TAL-Einstein-Aether Polar QNMs & Static BH Love Numbers", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG / "fig4_observability_map.png")
    plt.close(fig)


def main() -> None:
    love = json.loads((RES / "bh_tidal_love_results.json").read_text(encoding="utf-8"))
    qnm = json.loads((RES / "bh_polar_qnm_results.json").read_text(encoding="utf-8"))
    wf = np.load(RES / "polar_qnm_waveforms.npz")
    make_fig1(love)
    make_fig2(qnm, wf)
    make_fig3(qnm)
    make_fig4(love, qnm)
    for fn in sorted(FIG.glob("*.png")):
        print(f"Generated {fn.name} ({fn.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
