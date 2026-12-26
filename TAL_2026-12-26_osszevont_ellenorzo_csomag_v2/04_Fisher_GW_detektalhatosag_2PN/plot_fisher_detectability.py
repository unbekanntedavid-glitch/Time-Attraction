#!/usr/bin/env python3
"""
Generate publication-quality 2-panel figure for the TAL 2PN + T07
matched-filter & 4x4 Fisher-matrix gravitational-wave detectability study.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np


def main() -> int:
    base_dir = Path(__file__).resolve().parent
    res_path = base_dir / "tal_fisher_detectability_results.json"
    out_png = base_dir / "tal_fisher_detectability_bands.png"

    with res_path.open("r", encoding="utf-8") as fh:
        data = json.load(fh)

    binaries: List[Dict[str, Any]] = data["binaries"]
    by_key = {(b["eos"], b["config"]): b for b in binaries}

    eos_list = ["SLy4", "APR4", "MPA1", "H4"]
    eos_colors = {
        "SLy4": "#1b4f72",
        "APR4": "#b03a2e",
        "MPA1": "#1e8449",
        "H4": "#b7950b",
    }
    eos_markers = {
        "SLy4": "o",
        "APR4": "s",
        "MPA1": "^",
        "H4": "D",
    }

    configs = [
        ("Canonical_sym_1.40+1.40", "1.40+1.40\n(sym)"),
        ("GW170817_like_1.46+1.27", "1.46+1.27\n(GW170817)"),
        ("High_asym_1.80+1.20", "1.80+1.20\n(asym)"),
    ]
    dets = ["aLIGO", "ET-D", "CE"]

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.2, 6.5), dpi=200)
    fig.subplots_adjust(left=0.065, right=0.985, top=0.86, bottom=0.17, wspace=0.22)

    # =========================================================================
    # Panel A: Orthogonal residual SNR rho_perp at D_L = 40 Mpc
    # =========================================================================
    x_centers = []
    x_labels = []
    slot = 0.0
    det_spans = []
    for det in dets:
        start_x = slot
        for c_key, c_lbl in configs:
            x_centers.append((det, c_key, slot))
            x_labels.append(c_lbl)
            slot += 1.25
        det_spans.append((det, start_x, slot - 1.25))
        slot += 0.55

    offsets = np.linspace(-0.24, 0.24, len(eos_list))
    for det, c_key, xc in x_centers:
        for e_idx, eos in enumerate(eos_list):
            row = by_key[(eos, c_key)]["detectors"][det]
            rp_avg = row["at_40Mpc_sky_avg"]["rho_perp"]
            rp_opt = row["at_40Mpc_face_on"]["rho_perp"]
            xp = xc + offsets[e_idx]
            col = eos_colors[eos]
            mk = eos_markers[eos]
            ax1.plot([xp, xp], [rp_avg, rp_opt], color=col, lw=1.3, alpha=0.65, zorder=2)
            ax1.scatter(
                [xp], [rp_avg], color=col, marker=mk, s=28, zorder=4,
                label=eos if (det == "aLIGO" and c_key == configs[0][0]) else None,
            )
            ax1.scatter(
                [xp], [rp_opt], facecolors="white", edgecolors=col, marker=mk,
                s=30, linewidths=1.2, zorder=4,
            )

    for d_idx, (det, x0, x1) in enumerate(det_spans):
        if d_idx % 2 == 1:
            ax1.axvspan(x0 - 0.45, x1 + 0.45, color="#f0f3f7", zorder=0)
        ax1.text(
            0.5 * (x0 + x1), 16.0, det, ha="center", va="bottom",
            fontsize=10, fontweight="bold", color="#222222",
        )

    ax1.axhline(1.0, color="#c0392b", ls="--", lw=1.2, zorder=1)
    ax1.axhline(3.0, color="#7d3c98", ls=":", lw=1.3, zorder=1)
    ax1.text(0.0, 1.15, r"$1\sigma\ (\rho_\perp=1)$", color="#c0392b", fontsize=8.3, ha="left", va="bottom")
    ax1.text(0.0, 3.45, r"$3\sigma\ (\rho_\perp=3)$", color="#7d3c98", fontsize=8.3, ha="left", va="bottom")

    ax1.set_yscale("log")
    ax1.set_ylim(1.0e-5, 32.0)
    ax1.set_xlim(-0.55, slot - 0.1)
    ax1.set_xticks([xc for _, _, xc in x_centers])
    ax1.set_xticklabels(x_labels, fontsize=7.1)
    ax1.set_ylabel(r"Post-degeneracy residual SNR $\rho_\perp$ at $D_L = 40\ \mathrm{Mpc}$")
    ax1.set_title("A. Orthogonal Residual SNR (4x4 2PN-GR Fisher Projection)")
    ax1.grid(True, which="major", axis="y", ls="-", alpha=0.25)

    h_eos, _ = ax1.get_legend_handles_labels()
    extra_handles = [
        Line2D([0], [0], marker="o", color="#444444", markerfacecolor="#444444", ls="None", markersize=5.5, label="Filled: sky-avg"),
        Line2D([0], [0], marker="o", color="#444444", markerfacecolor="white", ls="None", markersize=5.5, markeredgewidth=1.2, label="Open: face-on"),
    ]
    ax1.legend(
        handles=h_eos + extra_handles,
        loc="lower right", ncol=2, frameon=True, framealpha=0.93, edgecolor="#cccccc",
    )

    # =========================================================================
    # Panel B: 1-sigma & 3-sigma Distinguishability Horizons D_L [Mpc] + T07 Shift
    # =========================================================================
    panel_b_groups = [
        ("aLIGO", "High_asym_1.80+1.20", "aLIGO\n1.80+1.20"),
        ("ET-D", "GW170817_like_1.46+1.27", "ET-D\n1.46+1.27"),
        ("CE", "GW170817_like_1.46+1.27", "CE\n1.46+1.27"),
        ("ET-D", "High_asym_1.80+1.20", "ET-D\n1.80+1.20"),
        ("CE", "High_asym_1.80+1.20", "CE\n1.80+1.20"),
    ]

    xb = np.arange(len(panel_b_groups), dtype=float)
    bar_w = 0.17
    bar_offsets = np.linspace(-1.5 * bar_w, 1.5 * bar_w, len(eos_list))

    for g_idx, (det, c_key, _) in enumerate(panel_b_groups):
        for e_idx, eos in enumerate(eos_list):
            row = by_key[(eos, c_key)]["detectors"][det]
            hor = row["horizons_and_coupling_closed"]
            d1_avg = hor["D_1sigma_avg_Mpc"]
            d1_opt = hor["D_1sigma_opt_Mpc"]
            d3_opt = hor["D_3sigma_opt_Mpc"]
            xp = xb[g_idx] + bar_offsets[e_idx]
            col = eos_colors[eos]

            ax2.bar(
                xp, d1_opt, width=bar_w * 0.88, color=col, alpha=0.25,
                edgecolor=col, lw=0.9, zorder=2,
            )
            ax2.bar(
                xp, d1_avg, width=bar_w * 0.88, color=col, alpha=0.85,
                edgecolor=col, lw=0.9, zorder=3,
            )
            ax2.scatter(
                [xp], [d3_opt], marker="_", s=55, linewidths=2.0, color="#111111", zorder=5,
            )

    ax2.axhline(40.0, color="#2e4053", ls="--", lw=1.1, zorder=1)
    ax2.text(-0.42, 35.5, "GW170817 (40 Mpc)", color="#2e4053", fontsize=8.3, ha="left", va="top")

    ax2.set_yscale("log")
    ax2.set_ylim(0.08, 480.0)
    ax2.set_xticks(xb)
    ax2.set_xticklabels([lbl for _, _, lbl in panel_b_groups], fontsize=8.5)
    ax2.set_ylabel(r"Distinguishability horizon $D_L\ [\mathrm{Mpc}]$")
    ax2.set_title(r"B. $1\sigma$ / $3\sigma$ Distance Horizons (Closed vs Closed+T07)")
    ax2.grid(True, which="major", axis="y", ls="-", alpha=0.25)

    t07_box_text = (
        "Closed vs Closed+T07 shift on rho_perp:\n"
        "  1.46+1.27 (ET-D/CE): +0.016% .. +0.026%\n"
        "  1.46+1.27 (aLIGO):   +0.17% .. +0.22%\n"
        "  1.40+1.40 (aLIGO):   -1.62% .. -2.07%\n"
        "  1.40+1.40 (ET-D/CE): +0.50% .. +0.64%\n"
        "Open 2PN (|Delta_c2_ae| = 5e-6):\n"
        "  asym (ET-D/CE): 0.1% .. 0.7% (dipole-led)\n"
        "  sym  (ET-D/CE): 13% .. 17% (conditional)"
    )
    ax2.text(
        0.025, 0.97, t07_box_text, transform=ax2.transAxes,
        ha="left", va="top", fontsize=7.5, family="monospace",
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#fdfefe", edgecolor="#b2babb", alpha=0.95),
        zorder=6,
    )

    b_handles = [
        Patch(facecolor="#555555", alpha=0.85, edgecolor="#555555", label=r"$D_{1\sigma}$ (sky-avg)"),
        Patch(facecolor="#555555", alpha=0.25, edgecolor="#555555", label=r"$D_{1\sigma}$ (face-on)"),
        Line2D([0], [0], marker="_", color="#111111", ls="None", markersize=8, markeredgewidth=2.0, label=r"$D_{3\sigma}$ (face-on)"),
    ]
    ax2.legend(
        handles=b_handles, loc="lower right", frameon=True, framealpha=0.93, edgecolor="#cccccc",
    )

    fig.suptitle(
        r"TAL 2PN + T07 Gravitational-Wave Detectability Across Realistic Nuclear EOSs ($c_1 = 5\times10^{-6},\ c_{14}=4\times10^{-6},\ c_{13}=0$)",
        fontsize=12.0, fontweight="bold", y=0.955,
    )
    fig.text(
        0.5, 0.022,
        "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) | "
        "Conditional on closed 2PN (+ T07) TAL sector; analytic detector PSD approximations (aLIGO, ET-D 3x60 deg, CE 40 km).",
        ha="center", va="bottom", fontsize=8.0, color="#444444",
    )

    fig.savefig(out_png, dpi=200)
    plt.close(fig)
    print(f"Saved {out_png.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
