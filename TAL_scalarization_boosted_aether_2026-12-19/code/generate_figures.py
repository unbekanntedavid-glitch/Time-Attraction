#!/usr/bin/env python3
"""generate_figures.py — Publication-grade 300-DPI figures for the
TAL nonlinear spontaneous scalarization + exact O(V) boosted-star Einstein-aether study.

Outputs:
  figures/fig1_beta_crit_and_scalarization_eos.png
  figures/fig2_pulsar_scalarization_contours.png
  figures/fig3_boosted_sigmaA_vs_sG_and_wf.png
  figures/fig4_dual_solver_residuals.png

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
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "figure.dpi": 300,
})

EOS_COLORS = {
    "SLy4": "#1f5a99",
    "BSk24": "#d95f02",
    "DD2": "#1b9e77",
    "APR": "#7570b3",
}
EOS_MARKERS = {"SLy4": "o", "BSk24": "s", "DD2": "^", "APR": "D"}

with open(os.path.join(RES_DIR, "scalarization_scan.json"), "r", encoding="utf-8") as fh:
    SC = json.load(fh)
with open(os.path.join(RES_DIR, "boosted_aether_sensitivities.json"), "r", encoding="utf-8") as fh:
    BA = json.load(fh)
with open(os.path.join(RES_DIR, "dual_solver_crosscheck.json"), "r", encoding="utf-8") as fh:
    CC = json.load(fh)

EOS_LIST = SC["meta"]["eos_list"]


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    for eos in EOS_LIST:
        rows = SC["beta_crit_vs_c14"][eos]
        xs = [r["c14"] for r in rows]
        ys = [r["beta_crit"] for r in rows]
        ax1.plot(xs, ys, marker=EOS_MARKERS[eos], color=EOS_COLORS[eos], lw=1.8, ms=5.5, label=eos)
    ax1.axhline(-4.3468, color="0.45", ls=":", lw=1.0, label=r"Pure DEF ($c_{14}=0$)")
    ax1.set_xlabel(r"Einstein-aether coupling $c_{14}$ ($c_{13}=0, \alpha_2=0$)")
    ax1.set_ylabel(r"Critical bifurcation threshold $\beta_{\rm crit}(c_{14})$")
    ax1.set_title(r"(a) Universal aether shift of $\beta_{\rm crit}(c_{14})$ across 4 EOSs")
    ax1.set_xlim(-0.005, 0.106)
    ax1.set_ylim(-4.61, -4.32)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)

    b_styles = [("-4.50", "#1b9e77", r"$\beta_0=-4.5$"), ("-5.00", "#1f5a99", r"$\beta_0=-5.0$"), ("-6.00", "#d95f02", r"$\beta_0=-6.0$")]
    for bkey, col, blab in b_styles:
        r0 = SC["sequences"]["SLy4"]["c14_0"][f"beta_{bkey}"]["alpha0_0"]
        r5 = SC["sequences"]["SLy4"]["c14_0.05"][f"beta_{bkey}"]["alpha0_0"]
        ax2.plot([x["M_Msun"] for x in r0], [abs(x["alpha_A"]) for x in r0], color=col, lw=1.9, label=f"SLy4 {blab} ($c_{{14}}=0$)")
        ax2.plot([x["M_Msun"] for x in r5], [abs(x["alpha_A"]) for x in r5], color=col, lw=1.5, ls="--", label=f"SLy4 {blab} ($c_{{14}}=0.05$)")
    ax2.set_xlabel(r"Gravitational mass $M\ [M_\odot]$")
    ax2.set_ylabel(r"Scalar charge-to-mass ratio $|\alpha_A|$")
    ax2.set_title(r"(b) Spontaneous scalarization branches ($\alpha_0=0$, SLy4)")
    ax2.set_xlim(0.75, 2.15)
    ax2.set_ylim(-0.01, 0.86)
    ax2.legend(loc="upper left", fontsize=7.4, ncol=2, frameon=True, framealpha=0.92)

    fig.tight_layout(pad=1.3)
    out = os.path.join(FIG_DIR, "fig1_beta_crit_and_scalarization_eos.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    bin_styles = {
        "PSR J0737-3039A/B": ("#1f5a99", "o", "-"),
        "PSR J1738+0333": ("#d95f02", "s", "--"),
        "PSR J0348+0432": ("#1b9e77", "^", "-."),
    }
    for bname, (col, mk, ls) in bin_styles.items():
        rows = SC["alpha0_95cl_contours"]["SLy4"][bname]
        xs = [r["beta0"] for r in rows if r["alpha0_95cl"] is not None and r["alpha0_95cl"] > 0]
        ys = [r["alpha0_95cl"] for r in rows if r["alpha0_95cl"] is not None and r["alpha0_95cl"] > 0]
        ax1.semilogy(xs, ys, marker=mk, color=col, ls=ls, lw=1.8, ms=5.0, label=bname)
    ax1.axhline(SC["meta"]["alpha0_TAL"], color="#c51b7d", ls=":", lw=1.6, label=r"TAL benchmark $\alpha_0=\sqrt{x_{\rm TAL}}=1.93\times10^{-3}$")
    ax1.set_xlabel(r"Quadratic coupling $\beta_0$ ($c_{14}=0$)")
    ax1.set_ylabel(r"95% CL upper bound on $|\alpha_0|$")
    ax1.set_title(r"(a) Binary-pulsar 95% CL bounds in $(\beta_0, |\alpha_0|)$ (SLy4)")
    ax1.set_xlim(-4.75, 4.25)
    ax1.set_ylim(5e-6, 4e-2)
    ax1.legend(loc="lower right", fontsize=7.6, frameon=True, framealpha=0.92)

    for eos in EOS_LIST:
        c14_grid = [r["c14"] for r in SC["beta_min_95cl_contours"][eos]["PSR J0737-3039A/B"]]
        best_b = []
        for i in range(len(c14_grid)):
            vals = []
            for bname in bin_styles:
                v = SC["beta_min_95cl_contours"][eos][bname][i]["beta_min_95cl"]
                if v is not None:
                    vals.append(v)
            best_b.append(max(vals))
        ax2.plot(c14_grid, best_b, marker=EOS_MARKERS[eos], color=EOS_COLORS[eos], lw=1.9, ms=5.5, label=f"{eos} (strongest pulsar)")
    ax2.set_xlabel(r"Einstein-aether coupling $c_{14}$")
    ax2.set_ylabel(r"95% CL lower bound $\beta_{\min}(c_{14})$ ($\alpha_0=0$)")
    ax2.set_title(r"(b) Strongest pulsar 95% CL $\beta_0 \geq \beta_{\min}(c_{14})$ across 4 EOSs")
    ax2.set_xlim(-0.005, 0.106)
    ax2.set_ylim(-4.85, -4.30)
    ax2.legend(loc="lower left", fontsize=8.0, frameon=True, framealpha=0.92)

    fig.tight_layout(pad=1.3)
    out = os.path.join(FIG_DIR, "fig2_pulsar_scalarization_contours.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def make_fig3():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))

    for eos in EOS_LIST:
        rows = BA["mass_profile"][eos]
        ms = [r["M_Msun"] for r in rows]
        sh = [r["s_hat_A"] for r in rows]
        sg = [r["s_G_direct"] for r in rows]
        eb = [r["binding_frac"] for r in rows]
        col = EOS_COLORS[eos]
        ax1.plot(ms, sh, color=col, lw=2.0, marker=EOS_MARKERS[eos], ms=4.5, label=f"{eos} exact $\\hat{{s}}_A$")
        ax1.plot(ms, sg, color=col, lw=1.3, ls="--", alpha=0.85)
        ax1.plot(ms, eb, color=col, lw=1.1, ls=":", alpha=0.8)

    ax1.plot([], [], color="0.2", lw=2.0, ls="-", label=r"Solid: exact $O(V)$ $\hat{s}_A$")
    ax1.plot([], [], color="0.2", lw=1.3, ls="--", label=r"Dashed: static $s_A^{(G)}$")
    ax1.plot([], [], color="0.2", lw=1.1, ls=":", label=r"Dotted: weak-field $E_{\rm bind}/M$")
    ax1.set_xlabel(r"Gravitational mass $M\ [M_\odot]$")
    ax1.set_ylabel(r"Normalized sensitivity ($\hat{s}_A,\ s_A^{(G)},\ E_{\rm bind}/M$)")
    ax1.set_title(r"(a) Exact $O(V)$ boosted $\hat{s}_A$ vs $s_A^{(G)}$ and $E_{\rm bind}/M$")
    ax1.set_xlim(0.96, 2.06)
    ax1.set_ylim(0.04, 0.37)
    ax1.legend(loc="upper left", fontsize=7.2, ncol=2, frameon=True, framealpha=0.92)

    x = np.arange(len(EOS_LIST))
    w = 0.25
    b_boost = [BA["pulsar_c14_bounds"][e][0]["c14_95cl_exact_boosted_sigmaA"] for e in EOS_LIST]
    b_wf = [BA["pulsar_c14_bounds"][e][0]["c14_95cl_wf_ebind"] for e in EOS_LIST]
    b_sg = [BA["pulsar_c14_bounds"][e][0]["c14_95cl_thermo_sG"] for e in EOS_LIST]

    ax2.bar(x - w, b_boost, width=w, color="#1f5a99", label=r"Exact $O(V)$ boosted $\sigma_A$")
    ax2.bar(x, b_wf, width=w, color="#d95f02", label=r"Weak-field $E_{\rm bind}/M$")
    ax2.bar(x + w, b_sg, width=w, color="#1b9e77", label=r"Static thermodynamic $s_A^{(G)}$")
    ax2.set_yscale("log")
    ax2.set_xticks(x)
    ax2.set_xticklabels(EOS_LIST)
    ax2.set_ylabel(r"95% CL upper bound on $c_{14}$ (PSR J0737-3039A/B)")
    ax2.set_title(r"(b) Double-pulsar 95% CL $c_{14}$ bounds across 4 EOSs")
    ax2.set_ylim(2e-7, 1.8e-5)
    for i in range(len(EOS_LIST)):
        ax2.text(x[i] - w, b_boost[i] * 1.12, f"{b_boost[i]*1e6:.2f}", ha="center", va="bottom", fontsize=7.2, color="#1f5a99", fontweight="bold")
        ax2.text(x[i] + w, b_sg[i] * 1.12, f"{b_sg[i]*1e6:.2f}", ha="center", va="bottom", fontsize=7.0, color="#1b9e77")
    ax2.text(0.98, 0.96, r"Bar labels in units of $10^{-6}$", transform=ax2.transAxes, ha="right", va="top", fontsize=7.5, color="0.3")
    ax2.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.92)

    fig.tight_layout(pad=1.3)
    out = os.path.join(FIG_DIR, "fig3_boosted_sigmaA_vs_sG_and_wf.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def make_fig4():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    sm = CC["summary_max_rel_diffs"]
    labels = [
        r"$M$ (NL scalar)",
        r"$\beta_{\rm crit}$",
        r"$\alpha_A$ (NL scalar)",
        r"$\sigma_A$ (Radau@220)",
        r"$\hat{s}_A$ ($r_{\rm ext}$ 160/280)",
    ]
    vals = [
        sm["nl_scalar_M_radau220_vs_dop853_160"],
        sm["beta_crit_radau220_vs_dop853_160"],
        sm["nl_scalar_alphaA_radau220_vs_dop853_160"],
        sm["boosted_sigmaA_radau220_vs_dop853_160"],
        sm["rext_160_vs_280_rel"],
    ]
    colors = ["#1b9e77", "#1b9e77", "#1f5a99", "#d95f02", "#7570b3"]
    y_pos = np.arange(len(labels))
    ax1.barh(y_pos, vals, color=colors, height=0.58)
    ax1.set_xscale("log")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels)
    ax1.set_xlim(1e-10, 4e-3)
    ax1.set_xlabel(r"Max relative discrepancy (Radau @ 220 km vs DOP853 @ 160 km)")
    ax1.set_title(r"(a) Independent dual-solver & $r_{\rm ext}$ residuals")
    for i, v in enumerate(vals):
        ax1.text(v * 1.35, y_pos[i], f"{v:.2e}", va="center", ha="left", fontsize=7.8)

    p_cols = {1.0: "#1f5a99", 1.5: "#d95f02"}
    p_mks = {1.0: "o", 1.5: "s"}
    for p in CC["ppn_weak_field_checks"]:
        n = p["polytrope_n"]
        cs = [r["C"] for r in p["rows"]]
        rat = [r["s_hat_over_omega_wf"] for r in p["rows"]]
        ax2.plot(cs, rat, marker=p_mks[n], color=p_cols[n], lw=1.9, ms=5.5, label=f"Polytrope $n={n:.1f}$")
    ax2.axhline(1.0, color="0.3", ls="--", lw=1.2, label=r"Exact Newtonian PPN limit ($\hat{s}_A = |\Omega_{\rm wf}|/M$)")
    ax2.set_xlabel(r"Stellar compactness $C = G M / (R c^2)$")
    ax2.set_ylabel(r"$\hat{s}_A\ /\ (|\Omega_{\rm wf}| / M)$")
    ax2.set_title(r"(b) Weak-field $C \to 0$ PPN limit recovery")
    ax2.set_xlim(0.0, 0.155)
    ax2.set_ylim(0.77, 1.03)
    ax2.legend(loc="lower left", fontsize=8.0, frameon=True, framealpha=0.92)

    fig.tight_layout(pad=1.3)
    out = os.path.join(FIG_DIR, "fig4_dual_solver_residuals.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


if __name__ == "__main__":
    outs = [make_fig1(), make_fig2(), make_fig3(), make_fig4()]
    for o in outs:
        print(f"Generated: {o} ({os.path.getsize(o)} bytes)")
