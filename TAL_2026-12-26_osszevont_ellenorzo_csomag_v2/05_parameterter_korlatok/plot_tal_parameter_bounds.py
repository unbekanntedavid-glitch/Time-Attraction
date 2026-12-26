#!/usr/bin/env python3
"""
Generate 2-panel publication-quality figure tal_parameter_bounds_contours.png
from direct-BVP tal_parameter_bounds_results.json.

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


def main() -> int:
    base_dir = Path(__file__).resolve().parent
    data = json.loads((base_dir / "tal_parameter_bounds_results.json").read_text(encoding="utf-8"))

    c1_grid = np.array(data["c1_contour_grid"], dtype=float)
    eos_order = ["SLy4", "APR4", "MPA1", "H4"]
    eb = data["eos_bounds"]
    bench = data["benchmark_couplings"]
    obs = data["observational_inputs"]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.3,
        "axes.titlesize": 10.6,
        "axes.labelsize": 9.8,
        "legend.fontsize": 7.4,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 6.0), dpi=220)
    fig.subplots_adjust(left=0.068, right=0.985, top=0.875, bottom=0.145, wspace=0.22)

    # Left panel: (c_1, c_14) plane with direct-BVP J1738 smooth domain & low-c_14 pole band
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1.5e-6, 9.0e-5)
    ax1.set_ylim(8.0e-7, 2.5e-5)

    c1_cher = np.geomspace(8.0e-7, 2.5e-5, 200)
    ax1.fill_between(
        c1_cher, c1_cher, 2.5e-5,
        color="#d9d9d9", alpha=0.65, hatch="///", edgecolor="#7a7a7a", linewidth=0.5,
        label=r"Cherenkov unstable ($c_{14} > c_1,\ c_V^2 < 1$)",
    )
    ax1.plot(c1_cher, c1_cher, color="#4d4d4d", lw=1.2)

    ax1.axhspan(
        8.0e-7, 2.0e-6,
        color="#f5eef8", alpha=0.80, hatch="...", edgecolor="#7d3c98", linewidth=0.5, zorder=1,
        label=r"Low-$c_{14}$ pole / sign-flip ($c_{14} < 2\times 10^{-6}$, no spline)",
    )

    c14_sw = obs["ppn_alpha1_psr_j1738"]["c14_max_conservative"]
    ax1.axhspan(c14_sw, 2.5e-5, color="#f4c2c2", alpha=0.30, zorder=1)
    ax1.axhline(c14_sw, color="#c0392b", ls="--", lw=1.5, label=r"PPN PSR J1738 ($|\alpha_1| < 4\times 10^{-5},\ c_{14} < 10^{-5}$)")

    j_mat = np.vstack([
        np.array([np.nan if v is None else float(v) for v in eb[e]["j1738_direct_bvp_bounds"]["contours_c14_of_c1_2sigma_joint"]])
        for e in eos_order
    ])
    valid_j = np.all(np.isfinite(j_mat), axis=0)
    j_min = np.min(j_mat[:, valid_j], axis=0)
    j_max = np.max(j_mat[:, valid_j], axis=0)
    ax1.fill_between(c1_grid[valid_j], j_max, c14_sw, color="#e67e22", alpha=0.16, zorder=2)
    ax1.fill_between(
        c1_grid[valid_j], j_min, j_max,
        color="#e67e22", alpha=0.45, zorder=3,
        label=r"Direct-BVP J1738 $2\sigma$ boundary (4 EOS: APR4--H4)",
    )
    ax1.plot(c1_grid[valid_j], j_min, color="#b94a00", lw=1.6, zorder=4)
    ax1.plot(c1_grid[valid_j], j_max, color="#d35400", lw=1.1, ls="-.", zorder=4)

    ref_p = bench["reference_excluded"]
    hlv_p = bench["halved_excluded"]
    srv_p = bench["surviving_benchmark"]
    ax1.scatter([ref_p["c1"]], [ref_p["c14"]], marker="X", s=115, color="#c0392b", edgecolor="#111111", lw=0.8, zorder=8,
                label=r"Excluded ref ($5\times 10^{-6},\ 4\times 10^{-6}$)")
    ax1.scatter([hlv_p["c1"]], [hlv_p["c14"]], marker="X", s=115, color="#e67e22", edgecolor="#111111", lw=0.8, zorder=8,
                label=r"Excluded halved ($2.5\times 10^{-6},\ 2\times 10^{-6}$)")
    ax1.scatter([srv_p["c1"]], [srv_p["c14"]], marker="*", s=190, color="#27ae60", edgecolor="#111111", lw=0.8, zorder=9,
                label=r"Surviving benchmark ($10^{-5},\ 4\times 10^{-6}$)")

    ax1.annotate(
        "Direct-BVP\nAllowed\n(PPN + J1738)",
        xy=(4.0e-5, 5.5e-6), fontsize=8.4, fontweight="bold", color="#1b4f72",
        ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#1b4f72", alpha=0.92, lw=0.7),
        zorder=7,
    )

    ax1.set_xlabel(r"Einstein--aether coupling $c_1$  ($c_{13}=0$, conditional $c_2$ slice)")
    ax1.set_ylabel(r"Preferred-frame coupling $c_{14} = c_1 + c_4$")
    ax1.set_title(r"Direct-BVP $(c_1, c_{14})$ Exclusion Plane ($c_{14}\geq 2\times 10^{-6}$)")
    ax1.grid(True, which="major", ls=":", alpha=0.45)
    ax1.legend(loc="lower right", framealpha=0.95, borderpad=0.30, labelspacing=0.22)

    # Right panel: EOS-by-EOS J1738 |Pdot_D / Pdot_GR| for all 3 B01 controls
    x = np.arange(len(eos_order))
    w = 0.25
    v_ref = [eb[e]["b01_controls_j1738"]["original_reference_5e-6_4e-6"]["pdot_D_over_pdot_GR"] for e in eos_order]
    v_hlv = [eb[e]["b01_controls_j1738"]["halved_counterexample_2p5e-6_2e-6"]["pdot_D_over_pdot_GR"] for e in eos_order]
    v_srv = [eb[e]["b01_controls_j1738"]["new_surviving_benchmark_1e-5_4e-6"]["pdot_D_over_pdot_GR"] for e in eos_order]

    ax2.bar(x - w, v_hlv, width=w, color="#e67e22", edgecolor="#7e3800", lw=0.7, label=r"Halved $(2.5\times 10^{-6}, 2\times 10^{-6})$ — EXCLUDED")
    ax2.bar(x, v_ref, width=w, color="#c0392b", edgecolor="#641e16", lw=0.7, label=r"Original ref $(5\times 10^{-6}, 4\times 10^{-6})$ — EXCLUDED")
    ax2.bar(x + w, v_srv, width=w, color="#27ae60", edgecolor="#145a32", lw=0.7, label=r"Surviving $(10^{-5}, 4\times 10^{-6})$ — PASSES")

    lim_2s = obs["psr_j1738_dipole"]["ratio_max_2sigma_primary"]
    lim_tr = obs["psr_j1738_dipole"]["ratio_max_trunc_gauss_95"]
    ax2.axhline(lim_2s, color="#1f618d", ls="--", lw=1.6, label=rf"J1738 $2\sigma$ upper limit ({lim_2s:.4f})")
    ax2.axhline(lim_tr, color="#7d3c98", ls=":", lw=1.6, label=rf"J1738 trunc-Gauss 95% CL ({lim_tr:.4f})")

    ax2.set_ylim(0.0, 0.42)
    ax2.set_xticks(x)
    ax2.set_xticklabels(eos_order, fontweight="bold")
    ax2.set_ylabel(r"PSR J1738+0333 dipole ratio $|\dot{P}_D / \dot{P}_{\rm GR}|$")
    ax2.set_title(r"Direct-BVP B01 Control Audit Across All 4 Realistic EOSs")
    ax2.grid(True, which="major", axis="y", ls=":", alpha=0.45)
    ax2.legend(loc="upper right", fontsize=7.6, framealpha=0.95, borderpad=0.35)

    fig.suptitle(
        r"Common Disformal TAL + $c_{13}=0$ Einstein--Aether Parameter-Space Bounds (Direct BVP, 4 Realistic EOSs)",
        fontsize=12.0, fontweight="bold", y=0.965,
    )
    fig.text(
        0.5, 0.062,
        r"Pure-EA curve (JSON only, $\alpha_Y = 0$ with the fixed-$\alpha_Y$ $\sigma_A$ spline): frozen-response / weak-coupling approximation, not a standalone pure-EA BVP branch solve.",
        ha="center", va="center", fontsize=7.4, color="#333333",
    )
    fig.text(
        0.5, 0.025,
        "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        ha="center", va="center", fontsize=8.0, color="#333333",
    )

    out_png = base_dir / "tal_parameter_bounds_contours.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"Saved {out_png.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
