#!/usr/bin/env python3
"""
Generate publication-quality figures for the TAL realistic nuclear EOS NS grid:
  1. tal_eos_beta_kappa_vs_mass.png
  2. tal_eos_2pn_spa_phase_bands.png

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
IN_JSON = HERE / "tal_realistic_eos_ns_grid_results.json"
FIG_BK = HERE / "tal_eos_beta_kappa_vs_mass.png"
FIG_SPA = HERE / "tal_eos_2pn_spa_phase_bands.png"

EOS_ORDER = ("APR4", "SLy4", "MPA1", "H4")
EOS_COLORS = {
    "APR4": "#1b4f72",
    "SLy4": "#1e8449",
    "MPA1": "#b9770e",
    "H4":   "#922b21",
}
EOS_MARKERS = {
    "APR4": "o",
    "SLy4": "s",
    "MPA1": "^",
    "H4":   "D",
}


def make_beta_kappa_plot(data: dict) -> None:
    stars = data["gate_C_realistic_ns_grid_24_stars"]
    polys = data["gate_A_polytropic_regression"]["stars"]

    plt.rcParams.update({
        "font.size": 10.5,
        "axes.titlesize": 11.5,
        "axes.labelsize": 11,
        "legend.fontsize": 9.0,
        "xtick.labelsize": 9.8,
        "ytick.labelsize": 9.8,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.8), dpi=220)

    for eos in EOS_ORDER:
        sub = sorted([s for s in stars if s["eos"] == eos], key=lambda x: x["M_Msun"])
        ms = [s["M_Msun"] for s in sub]
        betas = [s["beta_A"] * 1.0e6 for s in sub]
        kappas = [s["kappa_A"] * 1.0e3 for s in sub]
        r14 = data["gate_B_eos_thermo_and_gr_tov"][eos]["gr_tov_R_1p4_km"]
        lbl = f"{eos} ($R_{{1.4}} = {r14:.2f}$ km)"
        ax1.plot(ms, betas, color=EOS_COLORS[eos], marker=EOS_MARKERS[eos], lw=2.0, ms=6.0, label=lbl)
        ax2.plot(ms, kappas, color=EOS_COLORS[eos], marker=EOS_MARKERS[eos], lw=2.0, ms=6.0, label=lbl)

    poly_styles = {
        "G2_hc0.25": ("*", "#34495e", r"SGR v3 v2 $\Gamma=2,\,K=100$"),
        "G1p8_hc0.20": ("P", "#7d3c98", r"SGR v3 v2 $\Gamma=1.8,\,K=30$"),
    }
    for p in polys:
        mk, col, lbl = poly_styles[p["label"]]
        ax1.scatter([p["m0_Msun"]], [p["beta_A"] * 1.0e6], marker=mk, color=col, s=115, zorder=6, edgecolors="black", linewidths=0.6, label=lbl)
        ax2.scatter([p["m0_Msun"]], [p["kappa_A"] * 1.0e3], marker=mk, color=col, s=115, zorder=6, edgecolors="black", linewidths=0.6, label=lbl)

    ax1.set_title(r"Scalar Sensitivity $\beta_A(M)$ across Realistic EOSs")
    ax1.set_xlabel(r"Gravitational Mass $M\,[M_\odot]$")
    ax1.set_ylabel(r"$\beta_A \times 10^{6}$")
    ax1.set_xlim(0.92, 1.88)
    ax1.grid(True, ls="--", alpha=0.35)

    ax2.set_title(r"Mixed Sensitivity $\kappa_A(M)$ across Realistic EOSs")
    ax2.set_xlabel(r"Gravitational Mass $M\,[M_\odot]$")
    ax2.set_ylabel(r"$\kappa_A \times 10^{3}$")
    ax2.set_xlim(0.92, 1.88)
    ax2.grid(True, ls="--", alpha=0.35)
    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.925), ncol=3, frameon=True, framealpha=0.95, fontsize=9.0)

    fig.suptitle(
        r"TAL SGR v3 v2 Stellar Sensitivities: Read et al. (2009) Nuclear EOSs vs. Polytropic Benchmarks",
        fontsize=12.4,
        y=0.98,
    )
    fig.text(
        0.5, 0.012,
        "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) | "
        r"Couplings: $\alpha_Y = 4.699\times 10^{-5},\, c_1 = 5\times 10^{-6},\, c_2 = 4.001\times 10^{-6},\, c_{14} = 4\times 10^{-6},\, c_{13} = 0$",
        ha="center", fontsize=8.5, color="#444444",
    )
    plt.tight_layout(rect=[0.0, 0.04, 1.0, 0.82])
    fig.savefig(FIG_BK, dpi=220)
    plt.close(fig)


def make_spa_bands_plot(data: dict) -> None:
    bins = data["gate_E_realistic_binaries_2pn_spa"]
    cfgs = [
        ("GW170817_like_1.46+1.27", "GW170817-like\n" + r"$(1.46 + 1.27\,M_\odot)$"),
        ("Canonical_sym_1.40+1.40", "Canonical sym.\n" + r"$(1.40 + 1.40\,M_\odot)$"),
        ("High_asym_1.80+1.20", "High asymmetry\n" + r"$(1.80 + 1.20\,M_\odot)$"),
    ]

    plt.rcParams.update({
        "font.size": 10.2,
        "axes.titlesize": 11.2,
        "axes.labelsize": 10.8,
        "legend.fontsize": 9.2,
        "xtick.labelsize": 9.4,
        "ytick.labelsize": 9.6,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.5), dpi=220, sharey=True)
    x = np.arange(len(cfgs))
    width = 0.19

    for ax, band_key, btitle in (
        (ax1, "lvk_20Hz", r"LVK Band ($20\,\mathrm{Hz} \to f_{\mathrm{ISCO}}$)"),
        (ax2, "et_ce_5Hz", r"ET / CE Band ($5\,\mathrm{Hz} \to f_{\mathrm{ISCO}}$)"),
    ):
        for i, eos in enumerate(EOS_ORDER):
            vals = []
            for cfg_key, _ in cfgs:
                row = next(b for b in bins if b["eos"] == eos and b["config"] == cfg_key)
                dpsi = row["band_phase_shifts_closed_sector_conditional"][band_key]["post_Mc_nu_absorption"]["sum_without_1p5PN_rad"]
                vals.append(abs(dpsi))
            offset = (i - 1.5) * width
            bars = ax.bar(x + offset, vals, width=width * 0.92, color=EOS_COLORS[eos], label=eos, edgecolor="#222222", linewidth=0.5)
            for bar, v in zip(bars, vals):
                ax.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    v * 1.18,
                    f"{v:.2g}",
                    ha="center", va="bottom", fontsize=7.5, rotation=90, color="#222222",
                )
        ax.set_yscale("log")
        ax.set_ylim(2.0e-4, 3.0)
        ax.set_xticks(x)
        ax.set_xticklabels([c[1] for c in cfgs])
        ax.set_title(btitle)
        ax.grid(True, which="both", axis="y", ls="--", alpha=0.35)
        ax.legend(loc="upper left", frameon=True, framealpha=0.92, ncol=2)

    ax1.set_ylabel(r"Post-Degeneracy $|\Delta\psi|$ [rad] (Closed Sector, excl. induced 1.5PN)")
    fig.suptitle(
        r"TAL 2PN SPA Post-$(\mathcal{M}_c,\nu)$-Absorption Phase Shift (Strictly Conditional on Closed Sector)",
        fontsize=12.1,
        y=0.98,
    )
    fig.text(
        0.5, 0.012,
        "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) | "
        "Open 2PN blocks (T07-T08, R08-R10, D09-D10) set to 0; linear sensitivities tabulated in JSON/note",
        ha="center", fontsize=8.4, color="#444444",
    )
    plt.tight_layout(rect=[0.0, 0.04, 1.0, 0.94])
    fig.savefig(FIG_SPA, dpi=220)
    plt.close(fig)


def main() -> int:
    data = json.loads(IN_JSON.read_text(encoding="utf-8"))
    make_beta_kappa_plot(data)
    make_spa_bands_plot(data)
    print(f"Wrote {FIG_BK.name} and {FIG_SPA.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
