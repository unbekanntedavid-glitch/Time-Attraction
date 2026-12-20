#!/usr/bin/env python3
"""make_figures.py — Publication-grade figures for TAL_sgb_ea_bhns_gw_pulsar_audit_2026-12-20.

Generates:
  1. figures/fig1_joint_2d_slice_and_bounds.{pdf,png}:
     Left: Joint 2D allowed region on the (sqrt(alpha_GB), c_14) slice
           (c_13=0, s_1^2=1, alpha_2=0, SLy4) showing published Bayesian LVK bounds
           (GW200105, GW200115, O1-O3 combined, GW230529 Sanger+2024 & Gao+2024),
           5-pulsar L-Fresh-Obs & L-Ant13 95% CL bounds, EFT horizon limit, and P_bench.
     Right: Spin-prior sensitivity of GW230529 90% CL bound across chi_1 in [0, 0.7]
            and EOS / s_1^2 slice sensitivity of c_14.
  2. figures/fig2_forecasts_fisher_and_ska.{pdf,png}:
     Left: Local Gaussian 7-parameter marginalized TaylorF2 Fisher SNR vs sqrt(alpha_GB)
           for GW230529-like (3.6+1.4 M_sun, 200 Mpc) and canonical (5.0+1.4 M_sun, 200 Mpc)
           in ET-D, CE2-40km, and aLIGO O5 (contrasting unmarginalized vs 7-param marginalized).
     Right: Hypothetical SKA 5 M_sun - 1.4 M_sun BH-pulsar (d=3 kpc, 10 yr) SNR vs P_b,
            showing timing-only vs realistic Shklovskii+Galactic astrophysical error floor.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""

import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SCRIPT_DIR)
RESULTS_PATH = os.path.join(ROOT_DIR, "results", "sgb_ea_audit_results.json")
FIG_DIR = os.path.join(ROOT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

with open(RESULTS_PATH) as f:
    RES = json.load(f)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10.0,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "figure.dpi": 180,
})


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7), constrained_layout=True)

    # --- Panel A: Joint 2D slice (sqrt_alpha_GB, c14) ---
    c14_fresh = RES["stage1_joint_slice_and_decision_gate"]["pure_ea_c14_95cl_by_eos"]["SLy4"]["L-Fresh-Obs"]["c14_95cl"]
    c14_ant13 = RES["stage1_joint_slice_and_decision_gate"]["pure_ea_c14_95cl_by_eos"]["SLy4"]["L-Ant13"]["c14_95cl"]
    sa_seobhm = RES["published_lvk_events"]["GW230529"]["sanger_SEOBHM_sqrt_alpha_90cl_km_exact"]
    sa_gao_hi = RES["published_lvk_events"]["GW230529"]["gao_higher_pn_90cl_km"]
    sa_o3 = RES["published_lvk_events"]["O1_O3_COMBINED_LYU2022"]["bayesian_90cl_leading_km"]
    sa_115 = RES["published_lvk_events"]["GW200115"]["bayesian_90cl_leading_km"]
    sa_eft = RES["stage0_pure_sgb_control"]["small_coupling_limits_km"]["GW230529_m1_3p6Msun"]

    # Allowed shaded regions (jointly allowed under GW230529 SEOBHM + 5-pulsar)
    ax1.fill_between([0, sa_seobhm], 0, c14_ant13 * 1e6, color="#c6dbef", alpha=0.55, label="Jointly allowed (L-Ant13 + GW230529 SEOBHM)")
    ax1.fill_between([0, sa_gao_hi], 0, c14_fresh * 1e6, color="#6baed6", alpha=0.65, label="Jointly allowed (L-Fresh-Obs + Gao+2024 HO)")

    # Vertical LVK Bayesian 90% CL lines
    ax1.axvline(sa_gao_hi, color="#08519c", lw=1.9, ls="-", label=f"GW230529 Gao+2024 HO ({sa_gao_hi:.3f} km)")
    ax1.axvline(sa_seobhm, color="#2171b5", lw=1.7, ls="--", label=f"GW230529 Sanger+2024 SEOBHM ({sa_seobhm:.3f} km)")
    ax1.axvline(sa_o3, color="#6a51a3", lw=1.6, ls="-.", label=f"O1-O3 combined Lyu+2022 ({sa_o3:.2f} km)")
    ax1.axvline(sa_115, color="#9e9ac8", lw=1.3, ls=":", label=f"GW200115 Lyu+2022 ({sa_115:.2f} km)")
    ax1.axvline(sa_eft, color="#cb181d", lw=1.6, ls="-", label=f"EFT zeta=0.5 (3.6 M_sun: {sa_eft:.2f} km)")

    # Horizontal 5-pulsar 95% CL lines
    ax1.axhline(c14_fresh * 1e6, color="#238b45", lw=1.8, ls="-", label=f"5-pulsar L-Fresh-Obs 95% CL ({c14_fresh*1e6:.2f}e-6)")
    ax1.axhline(c14_ant13 * 1e6, color="#74c476", lw=1.6, ls="--", label=f"5-pulsar L-Ant13 95% CL ({c14_ant13*1e6:.2f}e-6)")

    # Concrete surviving benchmark point P_bench
    ax1.scatter([0.15], [0.20], s=85, color="#d94801", edgecolor="black", zorder=10, marker="*", label=r"$P_{\rm bench}$ (0.15 km, $2\times 10^{-7}$)")
    ax1.annotate(r"$P_{\rm bench}$", xy=(0.15, 0.20), xytext=(0.34, 0.32),
                 arrowprops=dict(arrowstyle="->", color="#d94801", lw=1.1),
                 fontsize=9.2, fontweight="bold", color="#a63603")

    ax1.set_xlim(0.0, 1.85)
    ax1.set_ylim(0.0, 2.25)
    ax1.set_xlabel(r"Canonical sGB coupling $\sqrt{\alpha_{\rm GB}}$ [km]  ($\ell_{\rm GB}=(16\pi)^{1/4}\sqrt{\alpha_{\rm GB}}$)")
    ax1.set_ylabel(r"Einstein-Aether $c_{14}\times 10^{6}$  (slice: $c_{13}=0,\, s_1^2=1,\, \alpha_2=0$)")
    ax1.set_title("(a) Joint 2D Slice: Published LVK Bayesian + 5-Pulsar Bounds")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)

    # --- Panel B: Spin sensitivity of GW230529 bound + EOS sensitivity of c14 ---
    spin_rows = RES["stage1_joint_slice_and_decision_gate"]["spin_sensitivity_gw230529"]
    chis = [r["chi1"] for r in spin_rows]
    hm_km = [r["SEOBHM_90cl_km"] for r in spin_rows]
    gao_km = [r["Gao_higherPN_90cl_km"] for r in spin_rows]
    s_bh = [r["s_BH"] for r in spin_rows]

    ax2.plot(chis, hm_km, "o-", color="#2171b5", lw=2.0, label="GW230529 SEOBHM 90% CL [km]")
    ax2.plot(chis, gao_km, "s--", color="#08519c", lw=1.8, label="GW230529 Gao+2024 HO 90% CL [km]")
    ax2.axhline(0.15, color="#d94801", lw=1.5, ls=":", label=r"$P_{\rm bench}$ ($\sqrt{\alpha_{\rm GB}}=0.15$ km)")
    ax2.fill_between(chis, 0.0, gao_km, color="#6baed6", alpha=0.22)
    ax2.set_xlabel(r"Primary BH dimensionless spin $\chi_1$ (perturbative Kerr approx.)")
    ax2.set_ylabel(r"90% CL upper bound on $\sqrt{\alpha_{\rm GB}}$ [km]")
    ax2.set_title(r"(b) Kerr-Spin Dependence of GW230529 Bound ($\chi_1 \in [0, 0.7]$)")
    ax2.set_xlim(0.0, 0.72)
    ax2.set_ylim(0.0, 0.38)
    ax2.grid(True, alpha=0.25)

    ax2_r = ax2.twinx()
    ax2_r.plot(chis, s_bh, "^-.", color="#b30000", lw=1.5, alpha=0.85, label=r"Kerr charge factor $s_{\rm BH}(\chi_1)$")
    ax2_r.set_ylabel(r"Kerr scalar charge factor $s_{\rm BH}(\chi_1)$", color="#b30000")
    ax2_r.tick_params(axis="y", labelcolor="#b30000")
    ax2_r.set_ylim(0.75, 1.04)

    lines1, labels1 = ax2.get_legend_handles_labels()
    lines2, labels2 = ax2_r.get_legend_handles_labels()
    ax2.legend(lines1 + lines2, labels1 + labels2, loc="lower left", frameon=True, framealpha=0.92, fontsize=7.8)

    fig.savefig(os.path.join(FIG_DIR, "fig1_joint_2d_slice_and_bounds.pdf"))
    fig.savefig(os.path.join(FIG_DIR, "fig1_joint_2d_slice_and_bounds.png"), dpi=200)
    plt.close(fig)


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7), constrained_layout=True)

    # --- Panel A: Local Gaussian 7-param marginalized Fisher SNR vs sqrt(alpha_GB) ---
    fcs = RES["stage2_forecasts_local_gaussian_fisher_and_ska"]["gw_fisher_forecasts"]
    by_key = {(fc["label"], fc["detector"]): fc for fc in fcs}

    sa_grid = np.linspace(0.04, 0.32, 200)
    # SNR scales as (sqrt_alpha / 0.15)^4 because delta_phihat_{-2} ~ (sqrt_alpha)^4
    curves = [
        (("GW230529_like_3p6_1p4", "ET_D"), "ET-D (3.6+1.4 M_sun, 200 Mpc, 7-param marg)", "#08519c", "-", 2.2, 1.0),
        (("GW230529_like_3p6_1p4", "ET_D"), "ET-D triangle x1.5 (3.6+1.4 M_sun, 200 Mpc)", "#2171b5", "--", 1.7, 1.5),
        (("GW230529_like_3p6_1p4", "CE2_40km"), "CE2-40km (3.6+1.4 M_sun, 200 Mpc, 7-param marg)", "#238b45", "-", 2.0, 1.0),
        (("Canonical_BHNS_5p0_1p4_200Mpc", "ET_D"), "ET-D (5.0+1.4 M_sun, 200 Mpc, 7-param marg)", "#6a51a3", "-.", 1.7, 1.0),
        (("GW230529_like_3p6_1p4", "aLIGO_O5"), "aLIGO O5 A+ (3.6+1.4 M_sun, 200 Mpc, 7-param)", "#cb181d", ":", 1.8, 1.0),
    ]
    for key, label, col, ls, lw, mult in curves:
        snr_015 = by_key[key]["local_fisher_snr_marg_7param_at_P_bench"] * mult
        snr_curve = snr_015 * ((sa_grid / 0.15) ** 4)
        ax1.semilogy(sa_grid, np.maximum(snr_curve, 1e-3), color=col, ls=ls, lw=lw, label=label)

    ax1.axhline(5.0, color="black", lw=1.0, ls="--", alpha=0.65, label=r"5$\sigma$ local Fisher reference")
    ax1.axvline(0.15, color="#d94801", lw=1.4, ls=":", label=r"$P_{\rm bench}$ (0.15 km)")
    ax1.axvline(0.2828, color="#525252", lw=1.3, ls="-.", label="GW230529 SEOBHM 90% CL (0.283 km)")
    ax1.axvspan(0.2828, 0.32, color="#d9d9d9", alpha=0.55)

    ax1.set_xlim(0.04, 0.32)
    ax1.set_ylim(1e-2, 5e2)
    ax1.set_xlabel(r"Canonical sGB coupling $\sqrt{\alpha_{\rm GB}}$ [km]")
    ax1.set_ylabel(r"Local Gaussian 7-param Fisher SNR  $|\delta\hat{\varphi}_{-2}| / \sigma_{\rm marg}$")
    ax1.set_title("(a) 7-Param Marginalized TaylorF2 Fisher Forecast (200 Mpc)")
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.3)

    # --- Panel B: Realistic SKA BH-Pulsar SNR vs P_b (timing-only vs astro floor) ---
    # Recompute smooth curve over P_b in [0.5, 12] days for 5 M_sun - 1.4 M_sun at P_bench (0.15 km), d=3 kpc, 10 yr, 1 us
    import sys
    sys.path.insert(0, SCRIPT_DIR)
    import sgb_ea_audit as aud

    pb_grid = np.geomspace(0.5, 12.0, 120)
    snr_tot_5 = []
    snr_tim_5 = []
    ratio_gr_5 = []
    snr_tot_10 = []
    for pb in pb_grid:
        r5 = aud.bh_pulsar_ska_forecast(0.15, 5.0, 1.4, float(pb), e=0.0, chi_bh=0.0, T_obs_yr=10.0, sigma_toa_us=1.0, d_kpc=3.0)
        r10 = aud.bh_pulsar_ska_forecast(0.15, 10.0, 1.4, float(pb), e=0.0, chi_bh=0.0, T_obs_yr=10.0, sigma_toa_us=1.0, d_kpc=3.0)
        snr_tot_5.append(r5["snr_total"])
        snr_tim_5.append(r5["snr_timing_only"])
        ratio_gr_5.append(r5["ratio_sgb_over_gr"])
        snr_tot_10.append(r10["snr_total"])

    ax2.loglog(pb_grid, snr_tot_5, "-", color="#08519c", lw=2.2, label=r"$5\,M_\odot$ BH-PSR: total SNR (timing + astro floor)")
    ax2.loglog(pb_grid, snr_tot_10, "--", color="#6a51a3", lw=1.8, label=r"$10\,M_\odot$ BH-PSR: total SNR (timing + astro floor)")
    ax2.loglog(pb_grid, ratio_gr_5, "-.", color="#d94801", lw=1.7, label=r"$5\,M_\odot$ ratio $|\dot{P}_b^{\rm sGB}/\dot{P}_b^{\rm GR}|$ (NOT SNR!)")
    ax2.axhline(5.0, color="black", lw=1.0, ls="--", alpha=0.65, label=r"5$\sigma$ detection threshold")
    ax2.scatter([1.0, 3.0, 10.0], [9.06, 1.01, 0.09], color="#08519c", s=38, zorder=6)
    ax2.annotate("Pb=1d: 9.1σ", xy=(1.0, 9.06), xytext=(1.25, 16.0), arrowprops=dict(arrowstyle="->", lw=0.9), fontsize=8.0)
    ax2.annotate("Pb=3d: 1.0σ", xy=(3.0, 1.01), xytext=(3.6, 2.2), arrowprops=dict(arrowstyle="->", lw=0.9), fontsize=8.0)
    ax2.annotate("Pb=10d: 0.09σ\n(ratio=1.19!)", xy=(10.0, 0.09), xytext=(3.2, 0.06), arrowprops=dict(arrowstyle="->", lw=0.9), fontsize=7.8, color="#a63603")

    ax2.set_xlim(0.5, 12.0)
    ax2.set_ylim(0.03, 50.0)
    ax2.set_xlabel(r"Hypothetical BH-pulsar orbital period $P_b$ [days]")
    ax2.set_ylabel(r"Total SNR (with Shklovskii+Galactic floor) / $|\dot{P}_b^{\rm sGB}/\dot{P}_b^{\rm GR}|$")
    ax2.set_title(r"(b) SKA BH-Pulsar Forecast at $P_{\rm bench}$ (d=3 kpc, 10 yr, 5% VLBI)")
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.4)

    fig.savefig(os.path.join(FIG_DIR, "fig2_forecasts_fisher_and_ska.pdf"))
    fig.savefig(os.path.join(FIG_DIR, "fig2_forecasts_fisher_and_ska.png"), dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Generated fig1 and fig2 in", FIG_DIR)
