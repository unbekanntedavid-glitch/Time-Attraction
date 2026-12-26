#!/usr/bin/env python3
"""
Generate 2-panel publication-quality figure tal_multipulsar_2M_bounds.png
from direct-BVP tal_multipulsar_2M_bounds_results.json.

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
    data = json.loads((base_dir / "tal_multipulsar_2M_bounds_results.json").read_text(encoding="utf-8"))

    eos_order = ["SLy4", "APR4", "MPA1", "H4"]
    pb = data["pulsar_bounds_by_eos"]
    gw = data["gw_3g_contours_by_eos"]
    fb_list = data["fisher_3g_binaries"]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 10.6,
        "axes.labelsize": 9.8,
        "legend.fontsize": 7.3,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 6.1), dpi=220)
    fig.subplots_adjust(left=0.068, right=0.985, top=0.875, bottom=0.145, wspace=0.22)

    # Left panel: Direct-BVP (c1, c14) Multi-Pulsar & 3G GW plane
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1.5e-6, 8.5e-5)
    ax1.set_ylim(8.0e-7, 2.5e-5)

    c1_cher = np.geomspace(8.0e-7, 2.5e-5, 200)
    ax1.fill_between(
        c1_cher, c1_cher, 2.5e-5,
        facecolor="#d9d9d9", alpha=0.65, hatch="///", edgecolor="#7a7a7a", linewidth=0.5,
        label=r"Cherenkov unstable ($c_{14} > c_1,\ c_V^2 < 1$)",
    )
    ax1.plot(c1_cher, c1_cher, color="#4d4d4d", lw=1.2)

    ax1.axhspan(
        8.0e-7, 2.0e-6,
        facecolor="#f5eef8", alpha=0.82, hatch="...", edgecolor="#7d3c98", linewidth=0.5, zorder=1,
        label=r"Low-$c_{14}$ pole / sign-flip ($c_{14} < 2\times 10^{-6}$, no spline)",
    )

    c14_sw = 1.0e-5
    ax1.axhspan(c14_sw, 2.5e-5, facecolor="#f4c2c2", alpha=0.30, zorder=1)
    ax1.axhline(c14_sw, color="#c0392b", ls="--", lw=1.5, label=r"PPN PSR J1738 ($|\alpha_1| < 4\times 10^{-5},\ c_{14} < 10^{-5}$)")

    c1_grid = np.array(pb["SLy4"]["contours_c1_c14"]["c1_grid"], dtype=float)
    j17_mat = np.vstack([
        np.array([np.nan if v is None else float(v) for v in pb[e]["contours_c1_c14"]["c14_j1738_2sigma"]])
        for e in eos_order
    ])
    vj = np.all(np.isfinite(j17_mat), axis=0)
    ax1.fill_between(c1_grid[vj], np.max(j17_mat[:, vj], axis=0), c14_sw, facecolor="#e67e22", alpha=0.14, zorder=2)
    ax1.fill_between(
        c1_grid[vj], np.min(j17_mat[:, vj], axis=0), np.max(j17_mat[:, vj], axis=0),
        facecolor="#e67e22", alpha=0.42, zorder=3,
        label=r"Direct-BVP J1738 $2\sigma$ (4 EOS: APR4--H4)",
    )
    ax1.plot(c1_grid[vj], np.min(j17_mat[:, vj], axis=0), color="#b94a00", lw=1.5, zorder=4)

    jnt_sly = np.array([np.nan if v is None else float(v) for v in pb["SLy4"]["contours_c1_c14"]["c14_joint_1d_dchi2_3p84"]])
    vjn = np.isfinite(jnt_sly)
    ax1.plot(c1_grid[vjn], jnt_sly[vjn], color="#8e44ad", lw=1.5, ls="-.", zorder=5,
             label=r"Joint J1738+J0348 $\Delta\chi^2=3.84$ vs smooth-2D min (SLy4)")

    et_sly = np.array([np.nan if v is None else float(v) for v in gw["SLy4"]["2.01+1.20_Msun"]["c14_etd_40Mpc_1sigma_avg"]])
    ve = np.isfinite(et_sly)
    if np.any(ve):
        ax1.plot(c1_grid[ve], et_sly[ve], color="#1f77b4", lw=1.7, ls="-", zorder=6,
                 label=r"ET-D $2.01{+}1.20\,M_\odot$ $1\sigma$ sky-avg, 40 Mpc (SLy4)" + "\n" + r"benchmark-calibrated leading-dipole / mass-transfer approx.")

    # All 3 B01 controls
    ax1.scatter([5.0e-6], [4.0e-6], marker="X", s=115, color="#c0392b", edgecolor="#111111", lw=0.8, zorder=8,
                label=r"Excluded ref ($5\times 10^{-6},\ 4\times 10^{-6}$)")
    ax1.scatter([2.5e-6], [2.0e-6], marker="X", s=115, color="#e67e22", edgecolor="#111111", lw=0.8, zorder=8,
                label=r"Excluded halved ($2.5\times 10^{-6},\ 2\times 10^{-6}$)")
    ax1.scatter([1.0e-5], [4.0e-6], marker="*", s=195, color="#27ae60", edgecolor="#111111", lw=0.8, zorder=9,
                label=r"Surviving benchmark ($10^{-5},\ 4\times 10^{-6}$)")

    ax1.set_xlabel(r"Einstein--aether coupling $c_1$  ($c_{13}=0$, conditional $c_2$ slice)")
    ax1.set_ylabel(r"Preferred-frame coupling $c_{14} = c_1 + c_4$")
    ax1.set_title(r"Multi-Pulsar Plane ($c_{14}\geq 2\times 10^{-6}$); ET-D curve = benchmark-calibrated approx.")
    ax1.grid(True, which="major", ls=":", alpha=0.45)
    ax1.legend(loc="lower right", framealpha=0.95, borderpad=0.28, labelspacing=0.20)

    # Right panel: Direct-BVP 3G GW Fisher rho_perp at 40 Mpc at surviving benchmark (1e-5, 4e-6)
    x = np.arange(len(eos_order))
    w = 0.20

    def get_rp(eos: str, cfg: str, det: str, orient: str) -> float:
        row = [b for b in fb_list if b["eos"] == eos and b["config"] == cfg][0]
        return float(row["detectors"][det][f"rho_perp_{orient}_40Mpc"])

    et_180_avg = [get_rp(e, "1.80+1.20_Msun", "ET-D", "avg") for e in eos_order]
    et_201_avg = [get_rp(e, "2.01+1.20_Msun", "ET-D", "avg") for e in eos_order]
    et_180_opt = [get_rp(e, "1.80+1.20_Msun", "ET-D", "opt") for e in eos_order]
    et_201_opt = [get_rp(e, "2.01+1.20_Msun", "ET-D", "opt") for e in eos_order]
    ce_201_avg = [get_rp(e, "2.01+1.20_Msun", "CE", "avg") for e in eos_order]

    ax2.bar(x - 1.5 * w, et_180_avg, width=w, color="#85c1e9", edgecolor="#1b4f72", lw=0.7, label=r"ET-D $1.80{+}1.20\,M_\odot$ sky-avg")
    ax2.bar(x - 0.5 * w, et_201_avg, width=w, color="#1f77b4", edgecolor="#0d3b66", lw=0.7, label=r"ET-D $2.01{+}1.20\,M_\odot$ sky-avg")
    ax2.bar(x + 0.5 * w, et_180_opt, width=w, color="#76d7c4", edgecolor="#0e6251", lw=0.7, label=r"ET-D $1.80{+}1.20\,M_\odot$ face-on")
    ax2.bar(x + 1.5 * w, et_201_opt, width=w, color="#16a085", edgecolor="#0b5345", lw=0.7, label=r"ET-D $2.01{+}1.20\,M_\odot$ face-on")
    ax2.scatter(x - 0.5 * w, ce_201_avg, marker="D", s=36, color="#6c3483", edgecolor="white", lw=0.5, zorder=6,
                label=r"CE $2.01{+}1.20\,M_\odot$ sky-avg")

    ax2.axhline(1.0, color="#c0392b", ls="--", lw=1.4, label=r"$1\sigma$ threshold ($\rho_\perp = 1$)")
    ax2.axhline(3.0, color="#2c3e50", ls=":", lw=1.4, label=r"$3\sigma$ threshold ($\rho_\perp = 3$)")

    ax2.set_ylim(0.0, 5.4)
    ax2.set_xticks(x)
    ax2.set_xticklabels(eos_order, fontweight="bold")
    ax2.set_ylabel(r"Orthogonal 2PN Fisher SNR $\rho_\perp$ at $D_L = 40\,$Mpc")
    ax2.set_title(r"Direct 5-sensitivity BVP $\to$ closed SPA at Benchmark ($10^{-5},\ 4\times 10^{-6}$), T07 = 0")
    ax2.grid(True, which="major", axis="y", ls=":", alpha=0.45)
    ax2.legend(loc="upper left", ncol=2, fontsize=7.2, framealpha=0.95, borderpad=0.30, columnspacing=0.7)

    fig.suptitle(
        r"TAL + $c_{13}=0$ Einstein--Aether: Direct-BVP Multi-Pulsar Bounds & $2.01\,M_\odot$ 3G GW Reach",
        fontsize=12.0, fontweight="bold", y=0.965,
    )
    fig.text(
        0.5, 0.064,
        r"GW $(c_1, c_{14})$ contour: benchmark-calibrated leading-dipole and mass-transfer approximation; control deviation vs closed 5-sensitivity SPA at $(5\times 10^{-6}, 4\times 10^{-6})$: 5.63%--10.52% (4-point control, not a global error envelope).",
        ha="center", va="center", fontsize=7.2, color="#333333",
    )
    fig.text(
        0.5, 0.025,
        "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        ha="center", va="center", fontsize=8.0, color="#333333",
    )

    out_png = base_dir / "tal_multipulsar_2M_bounds.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"Saved {out_png.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
