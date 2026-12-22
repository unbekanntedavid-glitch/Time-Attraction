#!/usr/bin/env python3
"""make_figures.py — Publication-grade figures for the TAL Massive-Scalar + c_13=0 EA
real-LVK/GWOSC-data audit (F2A Massive Quadratic DEF + EA and F1 Massive Linear BD + EA).

Reads strictly from bundled results/results_summary.json and results/cache_tov_curves.json.
Generates 300 DPI PNG and vector PDF figures in figures/.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International
"""

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

PKG_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = PKG_ROOT / "results"
FIG_DIR = PKG_ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]
EOS_COLORS = {
    "SLy4": "#1b6ca8",
    "BSk24": "#d95f02",
    "DD2": "#2ca02c",
    "APR": "#9467bd",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
})


def make_fig1(rs: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7), dpi=300)

    # --- Panel (a): Real GWOSC 90% CL upper bounds |Delta alpha|_90%(f_c) ---
    curves = rs["strain_scans"]["curves"]
    ev_styles = {
        "GW170817": ("GW170817 (H1+L1, SNR 32.3)", "#1b6ca8", "o", "-"),
        "GW190425": ("GW190425 (L1, SNR 12.6)", "#d95f02", "s", "-"),
        "GW230529_181500": ("GW230529 (L1, SNR 11.5)", "#2ca02c", "^", "-"),
    }
    for ev, (label, col, mk, ls) in ev_styles.items():
        pts = sorted(
            [(float(k), v["da_90_cl"]) for k, v in curves[ev].items()],
            key=lambda x: x[0],
        )
        fc_vals = np.array([p[0] for p in pts])
        da_vals = np.array([p[1] for p in pts])
        ax1.plot(fc_vals, da_vals, color=col, marker=mk, markersize=4.5, lw=1.8, ls=ls, label=label)

    # LVK TGR GW170817 massless anchor
    tgr_da90 = rs["posteriors_meta"]["GW170817_TGR_ref"]["da_90_onesided_physical"]
    ax1.scatter([0.0], [tgr_da90], color="#c0392b", marker="*", s=110, zorder=6,
                label=f"LVK GW170817 TGR ($f_c=0$): {tgr_da90:.4f}")

    # Detweiler BH superradiance exclusion band (f_c > 23.62 Hz)
    ax1.axvspan(23.62, 365.0, color="#e74c3c", alpha=0.11, zorder=0)
    ax1.axvline(23.62, color="#c0392b", ls=":", lw=1.3)
    ax1.text(28.0, 0.088, "Detweiler BH superradiance\nexcluded ($f_c > 23.62$ Hz)",
             color="#922b21", fontsize=8.0, fontweight="bold", va="top")

    # Benchmark f_c = 19.09 Hz line
    ax1.axvline(19.0854, color="#34495e", ls="--", lw=1.1, alpha=0.8)
    ax1.text(26.5, 0.0046, "$f_c = 19.09$ Hz\n($\\lambda_\\phi=5000$ km)",
             color="#2c3e50", fontsize=7.6, ha="left", va="bottom",
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#bdc3c7", alpha=0.9))

    ax1.set_yscale("log")
    ax1.set_xlim(-8, 360)
    ax1.set_ylim(0.004, 0.14)
    ax1.set_xlabel("Compton cutoff frequency $f_c = c / (\\pi \\lambda_\\phi)$ [Hz]")
    ax1.set_ylabel("90% CL upper bound $|\\Delta\\alpha|_{90\\%}$")
    ax1.set_title("(a) Real GWOSC Strain 90% CL Bounds vs. $f_c$")
    ax1.legend(loc="lower right", framealpha=0.93)

    # --- Panel (b): Per-EOS F2A joint ln B(beta_0) at lambda_phi = 5000 km ---
    rows_5000 = sorted(
        [r for r in rs["f2a_marginalized"]["f2a_real_data_grid"] if abs(r["lambda_phi_km"] - 5000.0) < 1.0],
        key=lambda x: x["beta0"],
    )
    betas = np.array([r["beta0"] for r in rows_5000])

    # Shade surviving band [-4.45, -4.40]
    ax2.axvspan(-4.455, -4.395, color="#2ecc71", alpha=0.14, zorder=0)
    ax2.text(-4.425, 0.35, "Surviving\nF2A band", color="#1e8449", fontsize=8.0,
             fontweight="bold", ha="center", va="bottom")

    for eos in EOS_LIST:
        col = EOS_COLORS[eos]
        ls_vals = np.array([r["per_eos"][eos]["low_spin"]["lnB_joint"] for r in rows_5000])
        hs_vals = np.array([r["per_eos"][eos]["high_spin"]["lnB_joint"] for r in rows_5000])
        ax2.plot(betas, ls_vals, color=col, lw=1.9, marker="o", markersize=4.5, ls="-", label=f"{eos} (LS)")
        ax2.plot(betas, hs_vals, color=col, lw=1.3, marker="o", markersize=3.2, ls="--", alpha=0.72)

    # Exclusion threshold ln B = -2.3026
    ax2.axhline(-2.3026, color="#c0392b", ls=":", lw=1.5)
    ax2.text(-4.70, -2.18, "90% Bayes exclusion ($\\ln B = -2.303$)",
             color="#922b21", fontsize=7.8, fontweight="bold", va="bottom",
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#e6b0aa", alpha=0.92))

    # Annotate excluded beta0 = -4.55
    ax2.axvline(-4.55, color="#7f8c8d", ls="-.", lw=1.0, alpha=0.7)
    ax2.text(-4.558, -4.85, "$\\beta_0=-4.55$\n(0/4 LS pass)", color="#566573",
             fontsize=7.5, ha="right", va="bottom",
             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#d5d8dc", alpha=0.92))

    # Custom legend combining EOS colors + LS/HS line styles
    handles = [
        Line2D([0], [0], color=EOS_COLORS[e], lw=2.0, marker="o", markersize=4.5, label=e)
        for e in EOS_LIST
    ] + [
        Line2D([0], [0], color="black", lw=1.8, ls="-", label="Low-spin prior (solid)"),
        Line2D([0], [0], color="black", lw=1.3, ls="--", alpha=0.75, label="High-spin prior (dashed)"),
    ]
    ax2.set_xlim(-4.71, -4.29)
    ax2.set_ylim(-5.0, 0.85)
    ax2.set_xlabel("Quadratic scalarization coupling $\\beta_0$ ($\\lambda_\\phi = 5000$ km)")
    ax2.set_ylabel("Joint real-data $\\ln B^{\\mathrm{F2A}}_{\\mathrm{GR}}$ (3 LVK events)")
    ax2.set_title("(b) F2A Per-EOS Real-Data Joint Bayes Factor")
    ax2.legend(handles=handles, loc="lower right", ncol=2, framealpha=0.93, fontsize=7.6)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_real_lvk_bounds_and_eos_bayes.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig1_real_lvk_bounds_and_eos_bayes.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2(rs: dict, tov: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7), dpi=300)

    # --- Panel (a): Nonlinear 4-EOS scalarization curves |alpha_NS(M)| at beta0 = -4.45 & -4.40 ---
    # Shade GW170817 (LS ~ 1.18 - 1.58 Msun) and GW190425 (LS m1 ~ 1.65 - 1.92 Msun) mass bands
    ax1.axvspan(1.17, 1.60, color="#3498db", alpha=0.11, zorder=0)
    ax1.text(1.385, 0.181, "GW170817\n(LS mass band)", color="#1f618d", fontsize=7.6,
             ha="center", va="top", fontweight="bold")
    ax1.axvspan(1.65, 1.92, color="#e67e22", alpha=0.12, zorder=0)
    ax1.text(1.785, 0.181, "GW190425 $m_1$\n(LS band)", color="#a04000", fontsize=7.6,
             ha="center", va="top", fontweight="bold")

    for eos in EOS_LIST:
        col = EOS_COLORS[eos]
        c45 = tov[eos]["5000"]["-4.45"]
        c40 = tov[eos]["5000"]["-4.40"]
        ax1.plot(c45["m_grid"], c45["abs_alpha_grid"], color=col, lw=1.9, ls="-", label=f"{eos} ($\\beta_0=-4.45$)")
        ax1.plot(c40["m_grid"], c40["abs_alpha_grid"], color=col, lw=1.4, ls="--", alpha=0.8)

    # Real-noise null & injection-recovery summary box
    ctrl = rs["controls"]
    o3 = ctrl["off_source_O3a_L1"]
    o4 = ctrl["off_source_O4a_L1"]
    inj = ctrl["real_noise_injection_recovery"]
    summary_txt = (
        "Real-noise controls (PASS):\n"
        f"• O3a L1 off-source: $\\ln B={o3['ln_B_massive_GR']:+.2f}$\n"
        f"• O4a L1 off-source: $\\ln B={o4['ln_B_massive_GR']:+.2f}$\n"
        f"• Inj. $|\\Delta\\alpha|={inj['da_injected']:.3f} \\to {inj['da_recovered']:.3f}$,\n"
        f"  $f_c={inj['f_c_recovered_hz']:.2f}$ Hz, $\\Delta\\ln\\mathcal{{L}}={inj['max_dlogL_over_GR']:+.1f}$"
    )
    ax1.text(1.12, 0.088, summary_txt, fontsize=7.4, va="center", ha="left",
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#7f8c8d", alpha=0.94))

    handles1 = [
        Line2D([0], [0], color=EOS_COLORS[e], lw=2.0, label=e) for e in EOS_LIST
    ] + [
        Line2D([0], [0], color="black", lw=1.9, ls="-", label="$\\beta_0=-4.45$ (3/4 LS, 4/4 HS)"),
        Line2D([0], [0], color="black", lw=1.4, ls="--", label="$\\beta_0=-4.40$ (4/4 LS & HS)"),
    ]
    ax1.set_xlim(1.10, 2.42)
    ax1.set_ylim(-0.004, 0.188)
    ax1.set_xlabel("Neutron-star gravitational mass $M$ [$M_\\odot$]")
    ax1.set_ylabel("Nonlinear scalar charge $|\\alpha_{\\mathrm{NS}}(M)|$")
    ax1.set_title("(a) Nonlinear 4-EOS Scalarization & Real-Noise Controls")
    ax1.legend(handles=handles1, loc="lower right", ncol=1, framealpha=0.93, fontsize=7.4)

    # --- Panel (b): Gate-3 profiled vs marginalized SNR across detectors ---
    f2a_fc = rs["forecasts"]["F2A_surviving"]
    f1_fc = rs["forecasts"]["F1_surviving"]

    benchmarks = [
        ("F2A $\\beta_0=-4.40$\n(4/4 LS & HS)", f2a_fc["beta0_-4.40_lam5000"]["detectors"],
         "aLIGO_Aplus_BHNS_6p0_2p0_300Mpc", "ET_D_BHNS_6p0_2p0_300Mpc", "CE2_40km_BHNS_6p0_2p0_300Mpc", None),
        ("F2A $\\beta_0=-4.45$\n(3/4 LS, 4/4 HS)", f2a_fc["beta0_-4.45_lam5000"]["detectors"],
         "aLIGO_Aplus_BHNS_6p0_2p0_300Mpc", "ET_D_BHNS_6p0_2p0_300Mpc", "CE2_40km_BHNS_6p0_2p0_300Mpc", None),
        ("F1 $\\alpha_0^2=5\\times 10^{-4}$\n(4/4 LS & HS)", f1_fc["a0sq_5e-04_lam5000"]["detectors"],
         "aLIGO_Aplus_BHNS_3p6_1p4_200Mpc", "ET_D_BHNS_3p6_1p4_200Mpc", "CE2_40km_BHNS_3p6_1p4_200Mpc",
         "LISA_IMBH_NS_1000_1p4_100Mpc_lam5e6"),
        ("F1 $\\alpha_0^2=10^{-3}$\n(4/4 LS & HS)", f1_fc["a0sq_1e-03_lam5000"]["detectors"],
         "aLIGO_Aplus_BHNS_3p6_1p4_200Mpc", "ET_D_BHNS_3p6_1p4_200Mpc", "CE2_40km_BHNS_3p6_1p4_200Mpc",
         "LISA_IMBH_NS_1000_1p4_100Mpc_lam5e6"),
    ]

    x = np.arange(len(benchmarks))
    w = 0.19
    det_specs = [
        ("aLIGO A+", 2, "#7f8c8d", -1.5 * w),
        ("ET-D", 3, "#1b6ca8", -0.5 * w),
        ("CE2 40 km", 4, "#d95f02", +0.5 * w),
        ("LISA (IMBH-NS)", 5, "#2ca02c", +1.5 * w),
    ]

    for det_label, idx_key, col, offset in det_specs:
        g3_vals = []
        marg_vals = []
        xs = []
        for i, bm in enumerate(benchmarks):
            k = bm[idx_key]
            if k is not None and k in bm[1]:
                xs.append(x[i] + offset)
                g3_vals.append(bm[1][k]["gate3_profiled_snr"])
                marg_vals.append(bm[1][k]["marg_snr"])
        ax2.bar(xs, g3_vals, width=w * 0.92, color=col, alpha=0.88, edgecolor="black", lw=0.5, label=f"{det_label} (Gate-3)")
        ax2.scatter(xs, marg_vals, color="black", marker="D", s=18, zorder=5)

    ax2.axhline(5.0, color="#c0392b", ls=":", lw=1.3)
    ax2.text(-0.42, 6.2, "SNR = 5 threshold", color="#922b21", fontsize=7.8, ha="left", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#e6b0aa", alpha=0.92))

    ax2.set_yscale("log")
    ax2.set_ylim(0.15, 7e4)
    ax2.set_xticks(x)
    ax2.set_xticklabels([b[0] for b in benchmarks], fontsize=8.0)
    ax2.set_ylabel("Forecast SNR (bars: Gate-3 profiled; $\\diamond$: marg.)")
    ax2.set_title("(b) Real-Data-Cleared Forecast SNRs (aLIGO A+ / ET / CE2 / LISA)")

    handles2, labels2 = ax2.get_legend_handles_labels()
    handles2.append(Line2D([0], [0], color="black", marker="D", ls="None", markersize=4.5, label="Marginalized SNR ($\\diamond$)"))
    ax2.legend(handles=handles2, loc="upper left", ncol=2, framealpha=0.93, fontsize=7.3)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_nonlinear_tov_injection_and_forecasts.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig2_nonlinear_tov_injection_and_forecasts.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    rs = json.loads((RESULTS_DIR / "results_summary.json").read_text())
    tov = json.loads((RESULTS_DIR / "cache_tov_curves.json").read_text())
    make_fig1(rs)
    make_fig2(rs, tov)
    print("Generated fig1 and fig2 (PDF + 300 DPI PNG) in", FIG_DIR)


if __name__ == "__main__":
    main()
