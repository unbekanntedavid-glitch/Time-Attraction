#!/usr/bin/env python3
"""make_figures.py — Publication-grade figures for Candidate (a1):
Conformal Linear Brans-Dicke (BD) + c_13 = 0 Einstein-Aether (EA) audit.

Generates:
  - figures/fig1_bd_ea_joint_2d_slice.pdf / .png
      Left:  True 2D joint iso-Delta-chi^2 contours (90% & 95% CL) in (alpha_0^2, c_14)
             for L-Fresh-Obs and L-Ant13 (NO rectangular 1D stitching!), with P_bench^a1
             and BepiColombo MORE reach.
      Right: 4-EOS (SLy4, BSk24, DD2, APR) 95% CL upper bounds on alpha_0^2 comparing
             profile likelihood vs Bayesian flat-in-alpha_0^2 vs flat-in-alpha_0 priors.
  - figures/fig2_more_ska_forecasts_and_a1_vs_a4.pdf / .png
      Left:  BepiColombo MORE (formal & conservative) and SKA J0337 / J1738 SNR forecasts
             at P_bench^a1 and at the 95% CL ceilings (with explicit astro floors).
      Right: Smoking-gun experimental discriminator across 4 orthogonal channels comparing
             Candidate (a1) BD+EA, Candidate (a4) sGB+EA, and generic c_13 = 0 EA.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SCRIPT_DIR)
RES_PATH = os.path.join(ROOT_DIR, "results", "bd_ea_audit_results.json")
FIG_DIR = os.path.join(ROOT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

with open(RES_PATH, encoding="utf-8") as f:
    res = json.load(f)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 200,
})

# =============================================================================
# FIGURE 1: TRUE 2D JOINT ISO-DELTA-CHI^2 CONTOURS & 4-EOS PRIOR AUDIT
# =============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5), constrained_layout=True)

cgrid = res["stage1"]["contour_2d_grid"]
a2 = np.array(cgrid["a2_axis"]) * 1e6     # units of 10^-6
c14 = np.array(cgrid["c14_axis"]) * 1e7   # units of 10^-7
A2, C14 = np.meshgrid(a2, c14)
Z_fresh = np.array(cgrid["dchi2_fresh_obs"])
Z_ant = np.array(cgrid["dchi2_ant13"])

# Shaded 90% CL joint region for L-Fresh-Obs and L-Ant13
ax1.contourf(A2, C14, Z_ant, levels=[0.0, 4.605], colors=["#d4e6f1"], alpha=0.55)
ax1.contourf(A2, C14, Z_fresh, levels=[0.0, 4.605], colors=["#a9dfbf"], alpha=0.65)

cs_fresh_90 = ax1.contour(A2, C14, Z_fresh, levels=[4.605], colors=["#196f3d"], linewidths=2.0)
cs_fresh_95 = ax1.contour(A2, C14, Z_fresh, levels=[5.991], colors=["#196f3d"], linewidths=1.4, linestyles="--")
cs_ant_90 = ax1.contour(A2, C14, Z_ant, levels=[4.605], colors=["#1f618d"], linewidths=2.0)
cs_ant_95 = ax1.contour(A2, C14, Z_ant, levels=[5.991], colors=["#1f618d"], linewidths=1.4, linestyles="--")

# BepiColombo MORE formal 2-sigma and 3-sigma lines: 1 - gamma = 2 alpha_0^2 => alpha_0^2 = SNR * sigma_gamma / 2
more_2sig = 2.0 * 0.76 / 2.0   # 0.76e-6
more_3sig = 3.0 * 0.76 / 2.0   # 1.14e-6
ax1.axvline(more_2sig, color="#b9770e", linestyle=":", linewidth=1.3, label=r"MORE formal $2\sigma$ ($\alpha_0^2=0.76\times 10^{-6}$)")
ax1.axvline(more_3sig, color="#c0392b", linestyle="-.", linewidth=1.3, label=r"MORE formal $3\sigma$ ($\alpha_0^2=1.14\times 10^{-6}$)")

# Benchmark point P_bench^a1
bp = res["stage1"]["benchmark_point"]
ax1.plot(bp["alpha0_sq"] * 1e6, bp["c14"] * 1e7, marker="*", markersize=12, color="#c0392b",
         markeredgecolor="black", markeredgewidth=0.7, zorder=10,
         label=r"$P_{\rm bench}^{\rm a1}$ ($\alpha_0^2=1.2\times 10^{-6},\,c_{14}=1.5\times 10^{-7}$)")

# Legend proxies for contours
from matplotlib.lines import Line2D
handles, labels = ax1.get_legend_handles_labels()
handles.extend([
    Line2D([0], [0], color="#196f3d", lw=2.0, label="L-Fresh-Obs 90% CL (dashed: 95%)"),
    Line2D([0], [0], color="#1f618d", lw=2.0, label="L-Ant13 90% CL (dashed: 95%)"),
])
ax1.legend(handles=handles, loc="upper right", framealpha=0.92, fontsize=7.5)
ax1.set_xlim(0.0, 4.2)
ax1.set_ylim(0.0, 8.5)
ax1.set_xlabel(r"$\alpha_0^2 \times 10^{6}$  (linear in $1-\gamma_{\rm PPN}\approx 2\alpha_0^2$)")
ax1.set_ylabel(r"$c_{14} \times 10^{7}$  ($c_{13}=0,\,s_1^2=1,\,\alpha_2=0$)")
ax1.set_title(r"(a) True 2D Joint Iso-$\Delta\chi^2_{\rm joint}$ Contours (SLy4)")
ax1.grid(True, alpha=0.25)

# Right panel: 4-EOS 95% CL bounds comparing profile vs flat-a2 vs flat-a0 priors
eos_names = ["SLy4", "APR", "BSk24", "DD2"]
x = np.arange(len(eos_names))
w = 0.25
fresh = res["stage1"]["eos_branch_summary"]["J0348_FRESH_OBS"]
ant = res["stage1"]["eos_branch_summary"]["J0348_ANT13"]

p_prof = [fresh[e]["alpha0_sq_profile_95cl"] * 1e6 for e in eos_names]
p_ba2 = [fresh[e]["alpha0_sq_bayes_flat_a2_95cl"] * 1e6 for e in eos_names]
p_ba0 = [fresh[e]["alpha0_sq_bayes_flat_a0_95cl"] * 1e6 for e in eos_names]
p_ant_ba2 = [ant[e]["alpha0_sq_bayes_flat_a2_95cl"] * 1e6 for e in eos_names]

ax2.bar(x - w, p_prof, width=w, color="#2e86c1", label="L-Fresh-Obs Profile 95% CL")
ax2.bar(x, p_ba2, width=w, color="#28b463", label=r"L-Fresh-Obs Bayes (flat $\alpha_0^2\geq 0$)")
ax2.bar(x + w, p_ba0, width=w, color="#d4ac0d", label=r"L-Fresh-Obs Bayes (flat $\alpha_0\geq 0$)")
ax2.plot(x, p_ant_ba2, "o--", color="#7d3c98", linewidth=1.6, markersize=5.5,
         label=r"L-Ant13 Bayes (flat $\alpha_0^2\geq 0$)")
ax2.axhline(3.57, color="#7f8c8d", linestyle=":", linewidth=1.3, label=r"Voisin+2020 pure-BD ($\omega_{\rm BD}>1.4\times 10^5$)")

ax2.set_xticks(x)
ax2.set_xticklabels(eos_names)
ax2.set_ylabel(r"95% CL Upper Bound on $\alpha_0^2 \times 10^{6}$")
ax2.set_ylim(0.0, 4.9)
ax2.set_title(r"(b) 4-EOS & Prior Sensitivity Near GR Boundary ($\alpha_0^2 \geq 0$)")
ax2.legend(loc="upper left", fontsize=7.2, framealpha=0.92)
ax2.grid(True, axis="y", alpha=0.25)

fig.savefig(os.path.join(FIG_DIR, "fig1_bd_ea_joint_2d_slice.pdf"))
fig.savefig(os.path.join(FIG_DIR, "fig1_bd_ea_joint_2d_slice.png"), dpi=220)
plt.close(fig)

# =============================================================================
# FIGURE 2: MORE & SKA FORECASTS + (a1) vs (a4) SMOKING-GUN DISCRIMINATOR
# =============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5), constrained_layout=True)

m = res["stage2"]["bepicolombo_more"]
j337 = res["stage2"]["ska_j0337"]
j1738 = res["stage2"]["ska_j1738"]

labels_f = [
    "MORE\n(formal)",
    "MORE\n(conserv.)",
    "SKA J0337\n(realist.)",
    "SKA J0337\n(optimist.)",
    "SKA J1738\n(w/ astro floor)",
]
snr_bench = [
    m["P_bench_a1"]["snr_formal_7p6e-7"],
    m["P_bench_a1"]["snr_conservative_2p0e-6"],
    j337["ska_realistic_sigma_2p5e-7"]["snr_total"],
    j337["ska_optimistic_sigma_1p0e-7"]["snr_total"],
    j1738["snr_total"],
]
# 95% CL ceiling (L-Fresh-Obs Bayesian flat-a2) scaled for MORE and J0337/J1738 BD-only
scale_ceil = m["ceiling_95cl_bayes_flat_a2_FreshObs"]["alpha0_sq"] / m["P_bench_a1"]["alpha0_sq"]
snr_ceil_fresh = [
    m["ceiling_95cl_bayes_flat_a2_FreshObs"]["snr_formal_7p6e-7"],
    m["ceiling_95cl_bayes_flat_a2_FreshObs"]["snr_conservative_2p0e-6"],
    j337["ska_realistic_sigma_2p5e-7"]["snr_bd_only"] * scale_ceil,
    j337["ska_optimistic_sigma_1p0e-7"]["snr_bd_only"] * scale_ceil,
    j1738["snr_bd_only"] * scale_ceil,
]

xf = np.arange(len(labels_f))
wf = 0.34
b1 = ax1.bar(xf - wf / 2, snr_bench, width=wf, color="#1f618d", label=r"At $P_{\rm bench}^{\rm a1}$ ($\alpha_0^2=1.2\times 10^{-6}$)")
b2 = ax1.bar(xf + wf / 2, snr_ceil_fresh, width=wf, color="#52be80", label=r"At 95% CL L-Fresh-Obs ceiling ($\alpha_0^2=2.23\times 10^{-6}$)")
ax1.axhline(3.0, color="#c0392b", linestyle="--", linewidth=1.2, label=r"$3\sigma$ threshold")
ax1.axhline(1.0, color="#7f8c8d", linestyle=":", linewidth=1.0)

for bars in (b1, b2):
    for bar in bars:
        h = bar.get_height()
        ax1.text(bar.get_x() + bar.get_width() / 2, h + 0.14, f"{h:.2f}", ha="center", va="bottom", fontsize=7.5)

ax1.set_xticks(xf)
ax1.set_xticklabels(labels_f, fontsize=8.0)
ax1.set_ylabel(r"Forecast Signal-to-Noise Ratio ($\sigma$)")
ax1.set_ylim(0.0, 10.6)
ax1.set_title("(a) Observation-Specific Forecasts (Local Linear Model)")
ax1.legend(loc="upper left", fontsize=7.5, framealpha=0.92)
ax1.grid(True, axis="y", alpha=0.25)

# Right panel: Smoking-gun discriminator (a1) BD+EA vs (a4) sGB+EA vs generic c_13=0 EA
disc = res["stage2"]["discriminator_a1_vs_a4"]
channels = [
    "MORE\n" + r"$1-\gamma_{\rm PPN}$",
    "SKA J0337\n" + r"SEP $|\Delta|$",
    "SKA J1738\n" + r"NS-WD $|\dot{P}_b|$",
    "ET-D BH-NS\n" + r"$|\delta\hat{\varphi}_{-2}|$",
]
snr_a1 = [
    m["P_bench_a1"]["snr_formal_7p6e-7"],
    j337["ska_realistic_sigma_2p5e-7"]["snr_bd_only"],
    j1738["snr_bd_only"],
    disc["a1_BD_EA_pattern"]["BH_NS_GW_ET_D_200Mpc_SNR_approx"],
]
snr_a4 = [0.0, 0.0, 0.0, disc["a4_sGB_EA_pattern_ref"]["BH_NS_GW_ET_D_200Mpc_SNR"]]
snr_ea = [
    0.0,
    abs(j337["Delta_ea_at_Pbench"]) / 2.5e-7,
    abs(j1738["pdot_ea_at_Pbench_fs"]) / j1738["sigma_total_ska_fs"],
    0.04,  # EA BH-NS dipole at c_14 = 1.5e-7 is ~0.04 sigma on ET-D
]

xc = np.arange(len(channels))
wc = 0.25
ax2.bar(xc - wc, snr_a1, width=wc, color="#2980b9", label=r"Candidate (a1) BD sector ($\alpha_{\rm BH}=0,\alpha_{\rm NS}\neq 0$)")
ax2.bar(xc, snr_a4, width=wc, color="#c0392b", label=r"Candidate (a4) sGB sector ($d_{\rm BH}\neq 0,d_{\rm NS}=0$)")
ax2.bar(xc + wc, snr_ea, width=wc, color="#7f8c8d", label=r"Generic $c_{13}=0$ EA ($c_{14}=1.5\times 10^{-7}$)")
ax2.axhline(3.0, color="#34495e", linestyle="--", linewidth=1.1, alpha=0.7)

ax2.set_xticks(xc)
ax2.set_xticklabels(channels, fontsize=8.0)
ax2.set_ylabel(r"Channel-Specific Forecast SNR ($\sigma$)")
ax2.set_ylim(0.0, 8.2)
ax2.set_title("(b) Orthogonal Discriminator: (a1) BD+EA vs (a4) sGB+EA vs EA")
ax2.legend(loc="upper left", fontsize=7.3, framealpha=0.92)
ax2.grid(True, axis="y", alpha=0.25)

fig.savefig(os.path.join(FIG_DIR, "fig2_more_ska_forecasts_and_a1_vs_a4.pdf"))
fig.savefig(os.path.join(FIG_DIR, "fig2_more_ska_forecasts_and_a1_vs_a4.png"), dpi=220)
plt.close(fig)
print("Figures generated successfully in", FIG_DIR)
