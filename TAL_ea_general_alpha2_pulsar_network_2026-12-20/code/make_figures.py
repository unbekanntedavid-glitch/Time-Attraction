#!/usr/bin/env python3
"""make_figures.py — Publication-grade figures (fig1..fig4, PDF + PNG) for the
General-alpha_2 Coupled Moving-Star EA & 6-System Pulsar Network package.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
FIG_DIR = os.path.join(ROOT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 200,
    "savefig.bbox": "tight",
})

EOS_COLORS = {"SLy4": "#1b6ca8", "BSk24": "#d95f02", "DD2": "#1b9e77", "APR": "#7570b3"}
EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]


def load_json(name):
    with open(os.path.join(RES_DIR, name), "r", encoding="utf-8") as f:
        return json.load(f)


def make_fig1(s1):
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.9))
    star_order = ["J0737_B", "J0737_A", "J0337_NS", "J1738_NS", "J1012_NS", "J0348_NS"]

    ax = axes[0]
    for eos in EOS_LIST:
        tbl = s1["eos_star_sensitivity_tables"][eos]
        ms = [tbl[k]["M_msun"] for k in star_order]
        y0 = [tbl[k]["sigma_over_c14_s1_1_a2_0"] for k in star_order]
        yneg = [tbl[k]["sigma_over_c14_s1_1_a2_m0p495"] for k in star_order]
        ax.plot(ms, y0, "o-", color=EOS_COLORS[eos], lw=1.8, ms=4.5, label=eos + r" ($\alpha_2=0$)")
        ax.plot(ms, yneg, "--", color=EOS_COLORS[eos], lw=1.1, alpha=0.75)
    ax.set_xlabel(r"Neutron-Star Mass $M\,[M_\odot]$")
    ax.set_ylabel(r"Coupled BVP $\sigma_A / c_{14}$ ($s_1^2=1$)")
    ax.set_title(r"(a) Mass & $\alpha_2$ Dependence (dashed: $s_0^2=100$)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", frameon=True)

    ax = axes[1]
    for eos in EOS_LIST:
        grid = s1["eos_star_sensitivity_tables"][eos]["J0348_NS"]["grid"]
        pts_s1 = sorted([r for r in grid if r["s1_sq"] == 1.0], key=lambda r: r["s0_sq"])
        pts_s100 = sorted([r for r in grid if r["s1_sq"] == 100.0], key=lambda r: r["s0_sq"])
        ax.semilogx([r["s0_sq"] for r in pts_s1], [r["sigma_over_c14_A"] for r in pts_s1],
                    "o-", color=EOS_COLORS[eos], lw=1.7, ms=4.5, label=eos + r" ($s_1^2=1$)")
        ax.semilogx([r["s0_sq"] for r in pts_s100], [r["sigma_over_c14_A"] for r in pts_s100],
                    "s:", color=EOS_COLORS[eos], lw=1.2, ms=3.8, alpha=0.75)
    ax.set_xlabel(r"Spin-0 Speed Squared $s_0^2 = c_{14}/(c_{14}+2\alpha_2)$")
    ax.set_ylabel(r"$\sigma_A / c_{14}$ at $M=2.01\,M_\odot$")
    ax.set_title(r"(b) General-$\alpha_2$ Variation (dotted: $s_1^2=100$)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(loc="best", frameon=True)

    ax = axes[2]
    for idx, eos in enumerate(EOS_LIST):
        tbl = s1["eos_star_sensitivity_tables"][eos]
        ab_all = [r["ab_rel_diff"] for k in star_order for r in tbl[k]["grid"]]
        ax.semilogy([idx + 1] * len(ab_all), ab_all, "o", color=EOS_COLORS[eos], alpha=0.55, ms=4)
        ax.semilogy(idx + 1, max(ab_all), "D", color=EOS_COLORS[eos], ms=6.5, mec="black", mew=0.6)
    rm_dr = s1["s04_convergence_audit"]["r_max_rel_drift_100_to_200"]
    r0_dr = s1["s04_convergence_audit"]["r0_rel_drift_0p003_to_0p03"]
    ax.axhline(rm_dr, color="gray", ls="--", lw=1.2, label=f"S04 $r_{{\\max}}/R$ drift ({rm_dr:.1e})")
    ax.axhline(r0_dr, color="black", ls=":", lw=1.2, label=f"S04 $r_0$ drift ({r0_dr:.1e})")
    ax.set_xticks([1, 2, 3, 4])
    ax.set_xticklabels(EOS_LIST)
    ax.set_ylabel("Relative Discrepancy / Drift")
    ax.set_title("(c) Method A vs B (384 pts) & S04 Drifts")
    ax.set_ylim(1e-8, 5e-3)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(loc="lower right", frameon=True)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig1_step1_general_alpha2_bvp.{ext}"))
    plt.close(fig)


def make_fig2(s2):
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.1))

    ax = axes[0]
    sys_keys = ["J0337", "J0737", "J1738", "J1012", "J0348"]
    x = np.arange(len(sys_keys))
    k_max = [s2["cancellation_audit_all_64_points_S04"][k]["K_max"] for k in sys_keys]
    ab_max = [s2["cancellation_audit_all_64_points_S04"][k]["true_max_post_cancellation_ab_rel_err_all_points"] for k in sys_keys]

    ax2 = ax.twinx()
    b1 = ax.bar(x - 0.18, k_max, width=0.34, color="#1b6ca8", alpha=0.85, label=r"Max Cancellation $K=(|s_A|+|s_B|)/|s_A-s_B|$")
    b2 = ax2.bar(x + 0.18, ab_max, width=0.34, color="#d95f02", alpha=0.85, label=r"True Max A-B Error in $\Delta s$ (S04)")
    ax.set_yscale("log")
    ax2.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(sys_keys)
    ax.set_ylabel(r"Cancellation Factor $K$", color="#1b6ca8")
    ax2.set_ylabel(r"Max Post-Cancellation Rel. Error", color="#d95f02")
    ax.set_title(r"(a) Cancellation Audit Across All 64 $(\mathrm{EOS}, s_1^2, s_0^2)$ Points")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend([b1, b2], [b1.get_label(), b2.get_label()], loc="upper right", frameon=True)

    ax = axes[1]
    regimes = ["s1_1_s0_1_alpha2_0", "s1_100_s0_1_alpha2_0", "s1_100_s0_100_alpha2_neg"]
    rlabels = [r"$s_1^2=1, s_0^2=1$" + "\n" + r"($\alpha_2=0$)",
               r"$s_1^2=100, s_0^2=1$" + "\n" + r"($\alpha_2=0$)",
               r"$s_1^2=100, s_0^2=100$" + "\n" + r"($\alpha_2=-0.495\,c_{14}$)"]
    xr = np.arange(len(regimes))
    j1738_s0 = [s2["radiative_decomposition_and_Vcm_bounds_S02"][r]["J1738"]["dipole_spin0"] for r in regimes]
    j1738_s1 = [s2["radiative_decomposition_and_Vcm_bounds_S02"][r]["J1738"]["dipole_spin1"] for r in regimes]
    j0348_tot = [s2["radiative_decomposition_and_Vcm_bounds_S02"][r]["J0348"]["dipole_total"] for r in regimes]
    j1738_vcm = [s2["radiative_decomposition_and_Vcm_bounds_S02"][r]["J1738"]["v_cm_quad_upper_bound_ratio"] for r in regimes]

    ax.semilogy(xr, j1738_s0, "o-", color="#1b6ca8", lw=2.0, ms=6, label="J1738 Spin-0 Dipole")
    ax.semilogy(xr, j1738_s1, "s--", color="#d95f02", lw=2.0, ms=6, label="J1738 Spin-1 Dipole")
    ax.semilogy(xr, j0348_tot, "^-.", color="#1b9e77", lw=1.8, ms=6, label=r"J0348 Total Dipole ($2.01\,M_\odot$)")
    ax.semilogy(xr, j1738_vcm, "d:", color="#7570b3", lw=1.6, ms=5.5, label=r"J1738 $V_{\mathrm{CM}}$ Upper Bound (S02)")
    ax.set_xticks(xr)
    ax.set_xticklabels(rlabels)
    ax.set_ylabel(r"Fractional Contribution to $\dot{P}_b^{\mathrm{EA}} / \dot{P}_b^{\mathrm{GR}}$")
    ax.set_title(r"(b) Dipole Shutoff Corridor & $V_{\mathrm{CM}}$ Bound ($c_{14}=2\times 10^{-6}$, SLy4)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(loc="lower left", frameon=True)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig2_step2_network_cancellation_flux.{ext}"))
    plt.close(fig)


def make_fig3(s2):
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.0))

    ax = axes[0]
    s1_pts = [1, 2, 5, 10, 50]
    for sub, lbl, col, mk in [
        ("subset_i_J0337_J0737", "(i) J0337 + J0737", "#1b6ca8", "o-"),
        ("subset_ii_5_pulsars", "(ii) 5-Pulsar Network", "#d95f02", "s--"),
        ("subset_iii_5_pulsars_plus_SS", "(iii) 5-Pulsar + Solar System", "#1b9e77", "^:"),
    ]:
        conds = [s2["fisher_2d_c14_s1sq_on_alpha2_0"][sub][f"s1_{v}"]["cond_F"] for v in s1_pts]
        ax.loglog(s1_pts, conds, mk, color=col, lw=1.9, ms=5.5, label=lbl)
    ax.set_xlabel(r"Spin-1 Speed Squared $s_1^2$ (on $\alpha_2 = 0$)")
    ax.set_ylabel(r"2D Fisher Condition Number $\mathrm{cond}(F_{2\times 2})$")
    ax.set_title(r"(a) 2D $(c_{14}, \log_{10} s_1^2)$ Fisher Conditioning")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(loc="upper left", frameon=True)

    ax = axes[1]
    pts_3d = ["s1_1.5_s0_2.0", "s1_2.0_s0_5.0", "s1_10.0_s0_10.0", "s1_50.0_s0_50.0"]
    plabels = ["(1.5, 2)", "(2, 5)", "(10, 10)", "(50, 50)"]
    x3 = np.arange(len(pts_3d))
    for sub, lbl, col, mk in [
        ("subset_ii_5_pulsars", "(ii) 5-Pulsar Network (rank 3)", "#d95f02", "s-"),
        ("subset_iii_5_pulsars_plus_SS", "(iii) 5-Pulsar + Solar System (rank 3)", "#1b9e77", "^--"),
    ]:
        conds = [s2["fisher_3d_c14_s1sq_alpha2"][sub][k]["cond_F"] for k in pts_3d]
        ax.semilogy(x3, conds, mk, color=col, lw=2.0, ms=6, label=lbl)
    ax.annotate("Subset (i) J0337+J0737:\nrank 2 < 3 (singular in 3D)",
                xy=(0.05, 0.82), xycoords="axes fraction",
                bbox=dict(boxstyle="round,pad=0.35", fc="#f7f7f7", ec="#666666"), fontsize=8.3)
    ax.set_xticks(x3)
    ax.set_xticklabels(plabels)
    ax.set_xlabel(r"Evaluation Point $(s_1^2, s_0^2)$ at $c_{14}=2\times 10^{-6}$")
    ax.set_ylabel(r"3D Fisher Condition Number $\mathrm{cond}(F_{3\times 3})$")
    ax.set_title(r"(b) 3D $(c_{14}, \log_{10} s_1^2, \alpha_2)$ Fisher Conditioning")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(loc="lower right", frameon=True)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig3_step2_fisher_degeneracy_2d_3d.{ext}"))
    plt.close(fig)


def make_fig4(s3):
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.2))
    u = s3["results_by_weight_scheme"]["uniform_primary"]
    s1_grid = np.array(u["subset_i_J0337_J0737"]["plot_curves"]["s1_grid"])
    s0_grid = np.array(u["subset_i_J0337_J0737"]["plot_curves"]["s0_grid"])

    ax = axes[0]
    ax.semilogx(s1_grid, np.array(u["subset_i_J0337_J0737"]["plot_curves"]["ub_1d_a2_0_vs_s1"]) * 1e6,
                "o-", color="#1b6ca8", lw=1.9, ms=5, label=r"(i) J0337+J0737 ($\alpha_2=0$)")
    ax.semilogx(s1_grid, np.array(u["subset_ii_5_pulsars"]["plot_curves"]["ub_1d_a2_0_vs_s1"]) * 1e6,
                "s-", color="#d95f02", lw=2.0, ms=5, label=r"(ii) 5-Pulsar ($\alpha_2=0$)")
    ax.semilogx(s1_grid, np.array(u["subset_ii_5_pulsars"]["plot_curves"]["ub_1d_a2_free_vs_s1"]) * 1e6,
                "s--", color="#d95f02", lw=1.6, ms=4.5, alpha=0.8, label=r"(ii) 5-Pulsar ($\alpha_2$ free, $s_0^2\in[1,100]$)")
    ax.semilogx(s1_grid, np.array(u["subset_iii_5_pulsars_plus_SS"]["plot_curves"]["ub_1d_a2_free_vs_s1"]) * 1e6,
                "^-", color="#1b9e77", lw=2.2, ms=5.5, label=r"(iii) 5-Pulsar + Solar System ($\alpha_2$ free)")
    ax.set_xlabel(r"Spin-1 Speed Squared $s_1^2 \in [1, 100]$")
    ax.set_ylabel(r"Nominal 1D 95% CL Upper Bound $c_{14}\,[10^{-6}]$")
    ax.set_title(r"(a) Shared-EOS Bounds vs $s_1^2$ (Nominal $\Delta\chi^2 = 3.841$)")
    ax.set_ylim(1.4, 4.35)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(loc="lower right", frameon=True)

    ax = axes[1]
    ub_ii_s0 = np.array(u["subset_ii_5_pulsars"]["plot_curves"]["ub_1d_vs_s0_at_s1_100"]) * 1e6
    ub_iii_s0 = np.array(u["subset_iii_5_pulsars_plus_SS"]["plot_curves"]["ub_1d_vs_s0_at_s1_100"]) * 1e6
    ub_i_s0 = np.array(u["subset_i_J0337_J0737"]["plot_curves"]["ub_1d_vs_s0_at_s1_100"]) * 1e6

    ax.semilogx(s0_grid, ub_i_s0, "o:", color="#1b6ca8", lw=1.7, ms=4.5, label=r"(i) J0337+J0737 ($s_1^2=100$)")
    ax.semilogx(s0_grid, ub_ii_s0, "s--", color="#d95f02", lw=2.0, ms=5, label=r"(ii) 5-Pulsar Only ($s_1^2=100$)")
    ax.semilogx(s0_grid, ub_iii_s0, "^-", color="#1b9e77", lw=2.2, ms=5.5, label=r"(iii) 5-Pulsar + Solar System ($s_1^2=100$)")
    ax.fill_between(s0_grid, ub_iii_s0, ub_ii_s0, where=(ub_ii_s0 > ub_iii_s0),
                    color="#1b9e77", alpha=0.15, label=r"Corridor Sealed by Solar System $|\alpha_2|<2\times 10^{-7}$")
    ax.set_xlabel(r"Spin-0 Speed Squared $s_0^2 = c_{14}/(c_{14}+2\alpha_2) \in [1, 100]$")
    ax.set_ylabel(r"Nominal 1D 95% CL Upper Bound $c_{14}\,[10^{-6}]$")
    ax.set_title(r"(b) Dipole-Shutoff Corridor & Solar System Sealing")
    ax.set_ylim(0.0, 4.35)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(loc="lower left", frameon=True)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR, f"fig4_step3_joint_likelihood_3d.{ext}"))
    plt.close(fig)


def main():
    s1 = load_json("step1_general_alpha2_bvp.json")
    s2 = load_json("step2_pulsar_network_components.json")
    s3 = load_json("step3_joint_likelihood_3d.json")
    make_fig1(s1)
    make_fig2(s2)
    make_fig3(s2)
    make_fig4(s3)
    print("Generated fig1..fig4 (PDF + PNG) cleanly in", FIG_DIR)


if __name__ == "__main__":
    main()
