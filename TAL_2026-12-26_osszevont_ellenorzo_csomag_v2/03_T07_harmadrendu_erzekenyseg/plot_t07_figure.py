#!/usr/bin/env python3
"""
Generate publication-quality 2-panel figure for TAL T07 third-order sensitivities
and their exact quantitative impact on 2PN SPA R_4^{(x)} and LVK/ET-CE Delta psi.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
IN_JSON = HERE / "tal_t07_sensitivities_results.json"
OUT_PNG = HERE / "tal_t07_sensitivity_impact.png"


def main() -> None:
    data = json.loads(IN_JSON.read_text(encoding="utf-8"))
    by_lbl = {s["label"]: s for s in data["stars"]}

    star_keys = [
        ("SLy4_M1.40", "SLy4\n1.40 Msun"),
        ("APR4_M1.40", "APR4\n1.40 Msun"),
        ("MPA1_M1.40", "MPA1\n1.40 Msun"),
        ("H4_M1.40", "H4\n1.40 Msun"),
        ("G2_hc0.25", "Poly G2\nhc=0.25"),
        ("G1p8_hc0.20", "Poly G1.8\nhc=0.20"),
    ]
    x_pos = np.arange(len(star_keys))
    bp_vals = [abs(by_lbl[k]["t07_fixed_Mb_third_order"]["betap_A"]) for k, _ in star_keys]
    kppg_vals = [abs(by_lbl[k]["t07_fixed_Mb_third_order"]["kppg_A"]) for k, _ in star_keys]
    kpgg_vals = [abs(by_lbl[k]["t07_fixed_Mb_third_order"]["kpgg_A_on_shell"]) for k, _ in star_keys]
    bp_coarse = [abs(by_lbl[k]["t07_fixed_Mb_third_order"]["betap_A_coarse_h0p16"]) for k, _ in star_keys]
    kppg_coarse = [abs(by_lbl[k]["t07_fixed_Mb_third_order"]["kppg_A_coarse_h2e5"]) for k, _ in star_keys]
    kpgg_coarse = [abs(by_lbl[k]["t07_fixed_Mb_third_order"]["kpgg_A_on_shell_coarse_h2e5"]) for k, _ in star_keys]

    bin_by_lbl = {b["binary"]: b for b in data["binaries"]}
    bin_keys = [
        ("G2 + G1p8", "Poly\nG2+G1.8"),
        ("SLy4_GW170817_1.46+1.27", "SLy4\n1.46+1.27"),
        ("APR4_GW170817_1.46+1.27", "APR4\n1.46+1.27"),
        ("MPA1_GW170817_1.46+1.27", "MPA1\n1.46+1.27"),
        ("H4_GW170817_1.46+1.27", "H4\n1.46+1.27"),
        ("SLy4_Sym_1.40+1.40", "SLy4\n1.40+1.40"),
    ]
    xb = np.arange(len(bin_keys))
    r4_pct = [100.0 * bin_by_lbl[k]["spa_2pn_t07_impact"]["abs_Delta_R4_full_over_R4_closed"] for k, _ in bin_keys]
    lvk_pct = [100.0 * bin_by_lbl[k]["band_phase_shifts"]["lvk_20Hz"]["abs_Delta_psi_T07_over_closed_no15"] for k, _ in bin_keys]
    et_pct = [100.0 * bin_by_lbl[k]["band_phase_shifts"]["et_ce_5Hz"]["abs_Delta_psi_T07_over_closed_no15"] for k, _ in bin_keys]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.8), dpi=200)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.85, bottom=0.19, wspace=0.25)

    w = 0.25
    ax1.bar(x_pos - w, kppg_vals, width=w, color="#1f77b4", alpha=0.88, label=r"$|\kappa_A^{(\phi\phi\gamma)}|$ (fine $h/2$)")
    ax1.bar(x_pos, kpgg_vals, width=w, color="#ff7f0e", alpha=0.88, label=r"$|\kappa_A^{(\phi\gamma\gamma)}|$ (on-shell)")
    ax1.bar(x_pos + w, bp_vals, width=w, color="#2ca02c", alpha=0.88, label=r"$|\beta'_A|$ (fine $h/2$)")
    ax1.scatter(x_pos - w, kppg_coarse, marker="o", s=30, facecolors="none", edgecolors="#0b2e4c", linewidths=1.2, zorder=5, label="Step-halving check (coarse $h$)")
    ax1.scatter(x_pos, kpgg_coarse, marker="o", s=30, facecolors="none", edgecolors="#0b2e4c", linewidths=1.2, zorder=5)
    ax1.scatter(x_pos + w, bp_coarse, marker="o", s=30, facecolors="none", edgecolors="#0b2e4c", linewidths=1.2, zorder=5)

    ax1.set_yscale("log")
    ax1.set_ylim(1e-10, 6e1)
    ax1.set_xticks(x_pos)
    ax1.set_xticklabels([lbl for _, lbl in star_keys], fontsize=8.5)
    ax1.set_ylabel("Magnitude of fixed-$M_b$ third-order sensitivity", fontsize=10)
    ax1.set_title("(a) Fixed-$M_b$ T07 Third-Order Sensitivities (Step-Halved)", fontsize=10.5, fontweight="bold", pad=8)
    ax1.grid(True, which="major", axis="y", linestyle="--", alpha=0.35)
    ax1.legend(loc="upper right", fontsize=7.8, frameon=True, ncol=2)

    wb = 0.25
    ax2.bar(xb - wb, r4_pct, width=wb, color="#d62728", alpha=0.88, label=r"$|\Delta R_4^{(\mathrm{T07})} / R_4^{(\mathrm{closed})}|$ (%)")
    ax2.bar(xb, lvk_pct, width=wb, color="#9467bd", alpha=0.88, label=r"LVK 20 Hz $|\Delta\psi^{(\mathrm{T07})} / \Delta\psi^{(\mathrm{closed})}|$ (%)")
    ax2.bar(xb + wb, et_pct, width=wb, color="#17becf", alpha=0.88, label=r"ET/CE 5 Hz $|\Delta\psi^{(\mathrm{T07})} / \Delta\psi^{(\mathrm{closed})}|$ (%)")

    ax2.set_yscale("log")
    ax2.set_ylim(3e-3, 40.0)
    ax2.axhline(1.0, color="#444444", linestyle=":", linewidth=1.1, label="1% reference level")
    ax2.set_xticks(xb)
    ax2.set_xticklabels([lbl for _, lbl in bin_keys], fontsize=8.5)
    ax2.set_ylabel("Fractional T07 shift vs closed-sector signal (%)", fontsize=10)
    ax2.set_title(r"(b) Exact T07 Shift on 2PN SPA $R_4^{(x)}$ & Band $\Delta\psi$", fontsize=10.5, fontweight="bold", pad=8)
    ax2.grid(True, which="major", axis="y", linestyle="--", alpha=0.35)
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True, ncol=1)

    fig.suptitle(
        "TAL T07 Third-Order Stellar Sensitivities & 2PN SPA Phase Impact (SGR v3 v2 BVP)",
        fontsize=12.2, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.025,
        "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) | "
        "Open blocks: sigma_A^(3), T08, R08-R10, D09-D10",
        ha="center", fontsize=8.2, color="#333333",
    )
    fig.savefig(OUT_PNG, dpi=200)
    plt.close(fig)
    print(f"Saved {OUT_PNG.name}")


if __name__ == "__main__":
    main()
