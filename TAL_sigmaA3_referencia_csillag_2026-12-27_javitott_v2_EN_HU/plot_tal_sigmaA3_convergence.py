#!/usr/bin/env python3
"""
Plot step-size convergence plateau and U-shaped error curve for TAL sigma_A^(3)
on the SLy4 1.40 M_sun reference star at the surviving T07 coupling benchmark.

License: Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "tal_sigmaA3_reference_star_results.json"), "r", encoding="utf-8") as f:
        data = json.load(f)

    scan = data["route2_primary_nonlinear_fem"]["step_size_scan"]
    plat = data["route2_primary_nonlinear_fem"]["plateau_selection"]
    r1_val = data["route1_verification_perturbative_bvp"]["sigma3_on_shell_matched_bulk"]
    h_star = plat["selected_h_x"]
    s3_star = data["headline_result_and_error_budget"]["sigma3_A"]
    err_star = data["headline_result_and_error_budget"]["combined_total_error_abs"]

    hx = np.array([row["h_x"] for row in scan], dtype=float)
    s4 = np.array([row["sigma3_A_4pt"] for row in scan], dtype=float)
    s5 = np.array([row["sigma3_A_5pt"] for row in scan], dtype=float)
    s6 = np.array([row["sigma3_A_6pt"] for row in scan], dtype=float)
    rel65 = np.array([row["rel_diff_6pt_vs_5pt"] for row in scan], dtype=float)
    rel54 = np.abs(s5 - s4) / np.maximum(np.abs(s5), 1e-30)

    plt.rcParams.update({
        "font.size": 10,
        "axes.labelsize": 11,
        "axes.titlesize": 11.5,
        "legend.fontsize": 8.6,
        "figure.dpi": 180,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.0), constrained_layout=True)

    # Panel A: sigma_A^(3) vs h_x
    ax1.axvspan(0.004, 0.016, color="#e6f2ff", alpha=0.80, label="Plateau window $[4\\times 10^{-3}, 1.6\\times 10^{-2}]$")
    ax1.axhline(r1_val * 1e5, color="#1b7837", linestyle="--", linewidth=1.6,
                label=f"Route 1 (SymPy $O(v^6)$ BVP): {r1_val*1e5:.5f}$\\times 10^{{-5}}$")
    ax1.semilogx(hx, s4 * 1e5, "o-", color="#888888", markersize=4.5, linewidth=1.1, label="4-pt $O(h_x)$ stencil")
    ax1.semilogx(hx, s5 * 1e5, "s-", color="#d95f02", markersize=5.0, linewidth=1.3, label="5-pt $O(h_x^2)$ stencil")
    ax1.semilogx(hx, s6 * 1e5, "D-", color="#08519c", markersize=5.5, linewidth=1.7, label="6-pt $O(h_x^3)$ stencil (primary)")
    ax1.axvline(h_star, color="#08519c", linestyle=":", linewidth=1.4, label=f"Selected $h_x^\\star = {h_star:.3f}$")

    ax1.set_ylim(0.95, 1.15)
    ax1.set_xlabel(r"Boost-rapidity step size $h_x = \Delta(\ln \gamma_A)$")
    ax1.set_ylabel(r"$\sigma_A^{(3)} \times 10^{5}$")
    ax1.set_title(r"(a) $\sigma_A^{(3)}$ vs. $h_x$ on calibrated SLy4 ($1.40\,M_\odot$)")
    ax1.grid(True, which="both", linestyle=":", alpha=0.45)
    ax1.legend(loc="lower left", framealpha=0.93)

    # Panel B: U-shaped relative stencil difference
    ax2.axvspan(0.004, 0.016, color="#e6f2ff", alpha=0.80, label="Plateau window")
    ax2.loglog(hx, rel54, "s--", color="#d95f02", markersize=5.0, linewidth=1.3,
               label=r"$|\sigma_5^{(3)} - \sigma_4^{(3)}| / |\sigma_5^{(3)}|$")
    ax2.loglog(hx, rel65, "D-", color="#08519c", markersize=5.8, linewidth=1.8,
               label=r"$|\sigma_6^{(3)} - \sigma_5^{(3)}| / |\sigma_6^{(3)}|$ (selection metric)")
    ax2.axvline(h_star, color="#08519c", linestyle=":", linewidth=1.4,
                label=f"$h_x^\\star = {h_star:.3f}$ (min = {plat['selected_rel_diff_6pt_vs_5pt']:.2e})")
    ax2.axhline(1e-3, color="#b2182b", linestyle="-.", linewidth=1.1, label="Gate threshold $10^{-3}$")

    ax2.annotate("Solver / roundoff\nnoise ($\\propto h_x^{-3}$)", xy=(5e-5, rel65[1]), xytext=(1.2e-4, 2.5e-1),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=0.9), fontsize=8.5, color="#333333")
    ax2.annotate("Truncation drift\n($\\propto h_x^{2}$)", xy=(0.032, rel65[-1]), xytext=(0.0085, 6e-2),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=0.9), fontsize=8.5, color="#333333")

    ax2.set_xlabel(r"Boost-rapidity step size $h_x = \Delta(\ln \gamma_A)$")
    ax2.set_ylabel("Relative stencil difference")
    ax2.set_title("(b) Step-size error curve and plateau selection")
    ax2.grid(True, which="both", linestyle=":", alpha=0.45)
    ax2.legend(loc="lower left", framealpha=0.93)

    fig.suptitle(
        f"TAL Third-Order Boost Sensitivity $\\sigma_A^{{(3)}} = {s3_star:.6e} \\pm {err_star:.2e}$ "
        f"(SLy4 $1.40\\,M_\\odot$, T07 Benchmark, Fixed $G_N/G_0 = 1.0000057397$)  |  CC BY-NC 4.0",
        fontsize=10.2,
        fontweight="bold",
    )

    out_png = os.path.join(here, "tal_sigmaA3_convergence.png")
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"Saved {out_png}")


if __name__ == "__main__":
    main()
