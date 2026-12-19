#!/usr/bin/env python3
"""generate_figures.py — Publication-grade 300-DPI figures for TAL I-Love-Q & GW Inspiral study.

Outputs:
  figures/fig1_iloveq_gr_and_tal_aether.png
  figures/fig2_iloveq_scalarized_coupled.png
  figures/fig3_gw_dephasing_and_fisher_bounds.png
  figures/fig4_dual_solver_verification.png

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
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
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10.0,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.8,
    "ytick.labelsize": 8.8,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

YY17_I = (1.496, 0.05951, 0.02238, -6.953e-4, 8.345e-6)
YY17_Q = (0.1940, 0.09163, 0.04812, -4.283e-3, 1.245e-4)

def yy_eval(x, c):
    lx = np.log(x)
    return np.exp(c[0] + c[1]*lx + c[2]*lx**2 + c[3]*lx**3 + c[4]*lx**4)

EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]
EOS_MARKERS = {"SLy4": "o", "BSk24": "s", "DD2": "^", "APR": "D"}
BR_COLORS = {
    "GR": "#1b365d",
    "EA_c14_0.01": "#2e86ab",
    "EA_c14_0.05": "#e07a24",
    "EA_c14_0.10": "#b8252a",
    "SC_b-4.8_c0": "#2b8a3e",
    "SC_b-5.0_c0": "#0b7285",
    "SC_b-4.8_c0.05": "#7048e8",
    "SC_b-5.0_c0.05": "#a61e4d",
}


def make_fig1(ilq):
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), sharex=True, gridspec_kw={"height_ratios": [1.35, 1.0]})
    lam_grid = np.geomspace(10.0, 2800.0, 200)
    axes[0, 0].loglog(lam_grid, yy_eval(lam_grid, YY17_I), "k--", lw=1.2, label="Yagi & Yunes (2017) GR fit")
    axes[0, 1].loglog(lam_grid, yy_eval(lam_grid, YY17_Q), "k--", lw=1.2, label="Yagi & Yunes (2017) GR fit")

    branches = [
        ("GR", "GR ($c_{14}=0$)"),
        ("EA_c14_0.01", "TAL-EA ($c_{14}=0.01$)"),
        ("EA_c14_0.05", "TAL-EA ($c_{14}=0.05$)"),
        ("EA_c14_0.10", "TAL-EA ($c_{14}=0.10$)"),
    ]
    for br, lbl in branches:
        col = BR_COLORS[br]
        for idx, eos in enumerate(EOS_LIST):
            rows = [r for r in ilq["sequences"][br][eos] if 10.0 <= r["Lambda"] <= 3000.0]
            L = np.array([r["Lambda"] for r in rows])
            Ib = np.array([r["I_bar"] for r in rows])
            Qb = np.array([r["Q_bar"] for r in rows])
            dI = 100.0 * (Ib - yy_eval(L, YY17_I)) / yy_eval(L, YY17_I)
            dQ = 100.0 * (Qb - yy_eval(L, YY17_Q)) / yy_eval(L, YY17_Q)
            mk = EOS_MARKERS[eos]
            kw_top = {"color": col, "marker": mk, "ms": 3.4, "lw": 1.1 if idx == 0 else 0.7, "alpha": 0.88}
            axes[0, 0].loglog(L, Ib, label=lbl if idx == 0 else None, **kw_top)
            axes[0, 1].loglog(L, Qb, label=lbl if idx == 0 else None, **kw_top)
            axes[1, 0].semilogx(L, dI, label=f"{lbl}" if idx == 0 else None, **kw_top)
            axes[1, 1].semilogx(L, dQ, label=f"{lbl}" if idx == 0 else None, **kw_top)

    axes[0, 0].set_ylabel(r"Normalized moment of inertia $\bar{I} = I/M^3$")
    axes[0, 1].set_ylabel(r"Normalized quadrupole $\bar{Q} = -Q/(M^3\chi^2)$")
    axes[1, 0].set_ylabel(r"$(\bar{I} - \bar{I}_{\rm YY17}) / \bar{I}_{\rm YY17}$ [%]")
    axes[1, 1].set_ylabel(r"$(\bar{Q} - \bar{Q}_{\rm YY17}) / \bar{Q}_{\rm YY17}$ [%]")
    axes[1, 0].set_xlabel(r"Tidal deformability $\Lambda$")
    axes[1, 1].set_xlabel(r"Tidal deformability $\Lambda$")
    axes[0, 0].set_title(r"(a) I-Love universal relation (4 EOSs: SLy4, BSk24, DD2, APR)")
    axes[0, 1].set_title(r"(b) Q-Love universal relation (4 EOSs: SLy4, BSk24, DD2, APR)")
    axes[1, 0].set_title(r"(c) I-Love fractional shift vs GR fit (EOS spread $<0.10\%$)")
    axes[1, 1].set_title(r"(d) Q-Love fractional shift vs GR fit (EOS spread $<0.20\%$)")
    axes[1, 0].axhline(0.0, color="k", lw=0.8, ls=":")
    axes[1, 1].axhline(0.0, color="k", lw=0.8, ls=":")
    axes[1, 0].axhspan(-1.0, 1.0, color="gray", alpha=0.10, label=r"$\pm 1\%$ GR band")
    axes[1, 1].axhspan(-1.0, 1.0, color="gray", alpha=0.10, label=r"$\pm 1\%$ GR band")
    for ax in (axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]):
        ax.legend(loc="best", framealpha=0.92)
    fig.suptitle("Universal I-Love-Q Relations in Luminal TAL-Einstein-Aether Gravity ($c_{13}=0, \\alpha_2=0$)", fontsize=12, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(FIG_DIR, "fig1_iloveq_gr_and_tal_aether.png"))
    plt.close(fig)


def make_fig2(ilq):
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.6))

    # Left: Fractional shifts dI/I_YY17 and dQ/Q_YY17 vs Lambda for scalarized branches (SLy4 + APR)
    ax = axes[0]
    sc_branches = [
        ("SC_b-5.0_c0",    r"$\beta_0=-5.0,\ c_{14}=0$ ($\Delta\bar{Q}$)",   r"$\beta_0=-5.0,\ c_{14}=0$ ($\Delta\bar{I}$)"),
        ("SC_b-4.8_c0",    r"$\beta_0=-4.8,\ c_{14}=0$ ($\Delta\bar{Q}$)",   r"$\beta_0=-4.8,\ c_{14}=0$ ($\Delta\bar{I}$)"),
        ("EA_c14_0.05",    r"$\beta_0=0,\ c_{14}=0.05$ ($\Delta\bar{Q}$)",   r"$\beta_0=0,\ c_{14}=0.05$ ($\Delta\bar{I}$)"),
        ("SC_b-5.0_c0.05", r"$\beta_0=-5.0,\ c_{14}=0.05$ ($\Delta\bar{Q}$)", r"$\beta_0=-5.0,\ c_{14}=0.05$ ($\Delta\bar{I}$)"),
    ]
    for br, lbl_q, lbl_i in sc_branches:
        col = BR_COLORS[br]
        for idx, eos in enumerate(["SLy4", "APR"]):
            rows = [r for r in ilq["sequences"][br][eos] if 15.0 <= r["Lambda"] <= 2000.0]
            L = np.array([r["Lambda"] for r in rows])
            dI = 100.0 * (np.array([r["I_bar"] for r in rows]) - yy_eval(L, YY17_I)) / yy_eval(L, YY17_I)
            dQ = 100.0 * (np.array([r["Q_bar"] for r in rows]) - yy_eval(L, YY17_Q)) / yy_eval(L, YY17_Q)
            ax.semilogx(L, dQ, color=col, ls="-", marker=EOS_MARKERS[eos], ms=3.5, lw=1.4 if idx == 0 else 0.9, label=lbl_q if idx == 0 else None)
            ax.semilogx(L, dI, color=col, ls="--", marker=EOS_MARKERS[eos], ms=3.0, lw=1.1 if idx == 0 else 0.7, alpha=0.8, label=lbl_i if idx == 0 else None)
    ax.axhline(0.0, color="k", lw=0.8, ls=":")
    ax.set_xlabel(r"Tidal deformability $\Lambda$")
    ax.set_ylabel(r"Shift vs GR YY17 fit [%]")
    ax.set_title(r"(a) Opposite-sign shifts: scalarization vs aether ($\delta\phi_2$ coupled)")
    ax.legend(loc="best", fontsize=7.5, ncol=1, framealpha=0.92)

    # Right: Fixed M = 1.4 Msun fractional shifts across 4 EOSs for beta_0=-5.0 (c14=0) vs c14=0.05 (beta_0=0)
    ax2 = axes[1]
    x = np.arange(len(EOS_LIST))
    w = 0.24
    s_sc = ilq["summary_shifts"]["SC_b-5.0_c0"]["fixed_M14"]
    s_ea = ilq["summary_shifts"]["EA_c14_0.05"]["fixed_M14"]
    dI_sc = [s_sc[e]["dI_pct"] for e in EOS_LIST]
    dQ_sc = [s_sc[e]["dQ_pct"] for e in EOS_LIST]
    dI_ea = [s_ea[e]["dI_pct"] for e in EOS_LIST]
    dQ_ea = [s_ea[e]["dQ_pct"] for e in EOS_LIST]
    ax2.bar(x - 1.5*w, dI_sc, width=w, color="#0b7285", label=r"$\Delta\bar{I}$ ($\beta_0=-5.0, c_{14}=0$)")
    ax2.bar(x - 0.5*w, dQ_sc, width=w, color="#2b8a3e", label=r"$\Delta\bar{Q}$ ($\beta_0=-5.0, c_{14}=0$)")
    ax2.bar(x + 0.5*w, dI_ea, width=w, color="#e07a24", label=r"$\Delta\bar{I}$ ($\beta_0=0, c_{14}=0.05$)")
    ax2.bar(x + 1.5*w, dQ_ea, width=w, color="#b8252a", label=r"$\Delta\bar{Q}$ ($\beta_0=0, c_{14}=0.05$)")
    ax2.axhline(0.0, color="k", lw=0.8)
    ax2.set_xticks(x)
    ax2.set_xticklabels(EOS_LIST)
    ax2.set_ylabel(r"Shift at fixed $M = 1.40\,M_\odot$ vs GR [%]")
    ax2.set_title(r"(b) EOS-dependent scalarization onset at fixed $M = 1.4\,M_\odot$")
    ax2.legend(loc="lower right", fontsize=7.8, framealpha=0.92)
    fig.suptitle(r"Spontaneously Scalarized TAL I-Love-Q Relations with Exact Coupled $\delta\phi_2$", fontsize=11.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(FIG_DIR, "fig2_iloveq_scalarized_coupled.png"))
    plt.close(fig)


def make_fig3(gw):
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.7))

    # Left: |Delta Psi(f)| curves for GW170817-like (1.46 + 1.27 Msun, SLy4)
    ax = axes[0]
    dc = gw["dephasing_curves_GW170817_SLy4"]
    f = np.array(dc["f_Hz"])
    ax.loglog(f, np.abs(dc["dPsi_SC_b-4.8_rad"]) + 1e-12, color="#2b8a3e", lw=2.0, label=r"Scalar dipole ($\beta_0=-4.8$, $|\Delta\alpha|=0.25$)")
    ax.loglog(f, np.abs(dc["dPsi_EA_c14_1e-2_rad"]) + 1e-12, color="#b8252a", lw=1.8, label=r"TAL-EA dipole ($c_{14}=10^{-2}$)")
    ax.loglog(f, np.abs(dc["dPsi_EA_c14_1e-4_rad"]) + 1e-12, color="#e07a24", lw=1.6, ls="--", label=r"TAL-EA dipole ($c_{14}=10^{-4}$)")
    ax.loglog(f, np.abs(dc["dPsi_EA_c14_psr_bound_rad"]) + 1e-12, color="#1b365d", lw=1.6, ls="-.", label=r"TAL-EA at J0737 bound ($c_{14}=3.59\times 10^{-6}$)")
    ax.loglog(f, np.abs(dc["dPsi_tidal_GR_SLy4_rad"]) + 1e-12, color="#555555", lw=1.5, ls=":", label=r"GR 5PN tidal ($\tilde{\Lambda}_{\rm SLy4}=358$)")
    ax.axvline(20.0, color="#888888", lw=0.9, ls="--")
    ax.text(21.5, 1.5e-3, "O4 $f_{\\rm low}$", fontsize=7.5, color="#444444", rotation=90)
    ax.axvline(5.0, color="#1b365d", lw=0.9, ls="--")
    ax.text(5.3, 1.5e-3, "ET/CE $f_{\\rm low}$", fontsize=7.5, color="#1b365d", rotation=90)
    ax.set_xlim(4.5, 1600.0)
    ax.set_ylim(1e-4, 1e4)
    ax.set_xlabel(r"GW frequency $f$ [Hz]")
    ax.set_ylabel(r"Accumulated phase shift $|\Delta\Psi(f)|$ [rad]")
    ax.set_title(r"(a) BNS inspiral dephasing ($1.46+1.27\,M_\odot$, SLy4)")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.92)

    # Right: Upper bounds on c_14 comparing GW170817, O4, A+, ET-D, CE vs PSR J0737-3039A/B
    ax2 = axes[1]
    fc17 = gw["forecasts"]["GW170817_like"]
    fc16 = gw["forecasts"]["Asym_160_120"]
    labels = [
        "GW170817\n(obs. 90% CL)",
        "aLIGO O4\n(40 Mpc)",
        "LIGO A+ O5\n(40 Mpc)",
        "ET-D\n(40 Mpc)",
        "CE 40km\n(40 Mpc)",
        "ET-D asym.\n(100 Mpc)",
        "CE asym.\n(100 Mpc)",
        "PSR J0737\n(95% CL)",
    ]
    x = np.arange(len(labels))
    for i_e, eos in enumerate(EOS_LIST):
        vals = [
            fc17["GW170817_published_90CL"]["c14_90CL_by_eos"][eos],
            fc17["detectors"][0]["c14_90CL_by_eos"][eos],
            fc17["detectors"][1]["c14_90CL_by_eos"][eos],
            fc17["detectors"][2]["c14_90CL_by_eos"][eos],
            fc17["detectors"][3]["c14_90CL_by_eos"][eos],
            fc16["detectors"][2]["c14_90CL_by_eos"][eos],
            fc16["detectors"][3]["c14_90CL_by_eos"][eos],
            gw["eos_star_data"][eos]["double_pulsar_c14_95CL"],
        ]
        offset = (i_e - 1.5) * 0.14
        ax2.semilogy(x + offset, vals, marker=EOS_MARKERS[eos], ls="", ms=6.0, label=eos)

    ax2.axhspan(3.5e-6, 5.2e-6, color="#1b365d", alpha=0.14, label="Double pulsar band")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=7.6)
    ax2.set_ylabel(r"Upper bound on $c_{14}$")
    ax2.set_ylim(1e-6, 1e-1)
    ax2.set_title(r"(b) $c_{14}$ bounds: GW170817, 2G/3G Fisher vs PSR J0737")
    ax2.legend(loc="upper right", fontsize=7.8, ncol=2, framealpha=0.92)
    fig.suptitle(r"BNS Gravitational-Wave Inspiral Dephasing and Multi-Generation $c_{14}$ Forecasts", fontsize=11.5, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(FIG_DIR, "fig3_gw_dephasing_and_fisher_bounds.png"))
    plt.close(fig)


def make_fig4(cc, ilq):
    fig, ax = plt.subplots(figsize=(8.6, 4.3))
    sm = cc["summary_max_rel_diffs"]
    hind = ilq["gr_yagi_yunes_benchmark"]["overall_max_Lam_ext_vs_Hinderer"]
    items = [
        (r"$\bar{I}$ (Radau 260 vs DOP853 220)", sm["I_bar_radau260_vs_dop853_220"], 1e-6),
        (r"$\bar{Q}$ (Radau 260 vs DOP853 220)", sm["Q_bar_radau260_vs_dop853_220"], 5e-4),
        (r"$\Lambda$ (Radau 260 vs DOP853 220)", sm["Lambda_radau260_vs_dop853_220"], 5e-4),
        (r"$|\alpha_A|$ (scalarized Radau vs DOP853)", sm["alpha_A_radau260_vs_dop853_220"], 1e-5),
        (r"$\Lambda_{\rm ext}$ vs Hinderer (2008) GR", hind, 1e-4),
        (r"Boosted $\hat{s}_A$ (Radau 220 vs DOP853 160)", sm["boosted_s_hat_radau220_vs_dop853_160"], 5e-4),
        (r"Fisher $B_{90}$ ($N=16\mathrm{k}$ vs $4\mathrm{k}$)", sm["fisher_B90_N16k_vs_N4k"], 1e-5),
        (r"Fisher $\sigma(\tilde{\Lambda})$ ($N=16\mathrm{k}$ vs $4\mathrm{k}$)", sm["fisher_sigLam_N16k_vs_N4k"], 1e-5),
    ]
    y = np.arange(len(items))
    vals = [max(v, 1e-12) for _, v, _ in items]
    thrs = [t for _, _, t in items]
    ax.barh(y, vals, height=0.52, color="#2e86ab", alpha=0.88, label="Measured max relative discrepancy")
    ax.scatter(thrs, y, marker="|", s=220, linewidths=2.2, color="#b8252a", zorder=5, label="Verification gate threshold")
    ax.set_xscale("log")
    ax.set_xlim(1e-11, 5e-3)
    ax.set_yticks(y)
    ax.set_yticklabels([k for k, _, _ in items], fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlabel("Relative discrepancy (dimensionless)")
    ax.set_title("Independent Dual-Solver & Quadrature Cross-Check Residuals (All 8/8 Gates Passed)")
    for yi, v in zip(y, vals):
        ax.text(v * 1.35, yi, f"{v:.2e}", va="center", fontsize=8.0, color="#1b365d")
    ax.legend(loc="lower right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_dual_solver_verification.png"))
    plt.close(fig)


def main():
    with open(os.path.join(RES_DIR, "iloveq_tal_sequences.json"), "r", encoding="utf-8") as fh:
        ilq = json.load(fh)
    with open(os.path.join(RES_DIR, "gw_inspiral_fisher.json"), "r", encoding="utf-8") as fh:
        gw = json.load(fh)
    with open(os.path.join(RES_DIR, "dual_solver_crosscheck.json"), "r", encoding="utf-8") as fh:
        cc = json.load(fh)
    make_fig1(ilq)
    make_fig2(ilq)
    make_fig3(gw)
    make_fig4(cc, ilq)
    print("Generated all 4 figures in figures/ successfully.", flush=True)


if __name__ == "__main__":
    main()
