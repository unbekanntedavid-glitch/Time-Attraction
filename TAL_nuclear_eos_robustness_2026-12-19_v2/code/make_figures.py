#!/usr/bin/env python3
"""make_figures.py (v2) — Generate 4 publication-grade figures (PDF + PNG) from v2 JSON results.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import json
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import eos_nuclear as EN
import validate_eos as VE

C_KM_S = 299792.458

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 180,
})


def make_fig1():
    """Fig 1: M(R) curves and c_s^2(rho) for all 9 smooth nuclear EOSs + SLy_PP / APR4_PP."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
    nuc_9 = ["APR", "SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "DD2"]
    cmap = plt.cm.viridis(np.linspace(0.05, 0.95, len(nuc_9)))

    for col, name in zip(cmap, nuc_9):
        eos = EN.make_nuclear_eos(name)
        # M(R) scan across central enthalpies
        hcs = np.linspace(0.07, min(0.75, eos._H_max * 0.92), 36)
        Rs, Ms = [], []
        for hc in hcs:
            try:
                M, R, _, _ = VE.solve_tov_I(eos, float(hc))
                if 0.6 <= M <= 2.6 and 8.0 <= R <= 16.0:
                    Ms.append(M)
                    Rs.append(R)
            except Exception:
                pass
        if Ms:
            # Trim past M_max
            imax = int(np.argmax(Ms))
            ax1.plot(Rs[:imax + 1], Ms[:imax + 1], lw=1.7, color=col, label=name)

        # c_s^2 vs log10(rho)
        xis = np.linspace(13.8, 15.6, 200)
        cs2s = [eos.state_from_xi(float(x))[5] for x in xis]
        ax2.plot(xis, cs2s, lw=1.6, color=col, label=name)

    # Add SLy_PP dashed reference
    for pp_name, ls in [("SLy_PP", "--"), ("APR4_PP", ":")]:
        eos = EN.make_nuclear_eos(pp_name)
        hcs = np.linspace(0.07, 0.68, 32)
        Rs, Ms = [], []
        for hc in hcs:
            try:
                M, R, _, _ = VE.solve_tov_I(eos, float(hc))
                if 0.6 <= M <= 2.5 and 8.0 <= R <= 16.0:
                    Ms.append(M); Rs.append(R)
            except Exception:
                pass
        if Ms:
            imax = int(np.argmax(Ms))
            ax1.plot(Rs[:imax + 1], Ms[:imax + 1], lw=1.3, ls=ls, color="black", alpha=0.75, label=pp_name)

    ax1.axhline(2.0, color="gray", ls="--", lw=1.0, alpha=0.8)
    ax1.text(9.3, 2.04, r"$2.0\,M_\odot$ pulsar lower bound", fontsize=8, color="dimgray")
    ax1.set_xlim(9.2, 14.5)
    ax1.set_ylim(0.7, 2.55)
    ax1.set_xlabel(r"Radius $R$ [km]")
    ax1.set_ylabel(r"Gravitational mass $M$ [$M_\odot$]")
    ax1.set_title(r"(a) Mass--radius relations ($9$ nuclear EOSs + PP)")
    ax1.legend(ncol=2, loc="lower left", frameon=True)

    ax2.axhline(1.0, color="crimson", ls="--", lw=1.1, label=r"Causality $c_s^2 = 1$")
    ax2.set_xlim(13.8, 15.6)
    ax2.set_ylim(0.0, 1.35)
    ax2.set_xlabel(r"$\log_{10}(\rho\,[\mathrm{g\,cm^{-3}}])$")
    ax2.set_ylabel(r"Squared sound speed $c_s^2 = dP/d\varepsilon$")
    ax2.set_title(r"(b) Sound-speed profiles across nuclear densities")
    ax2.legend(ncol=2, loc="upper left", frameon=True)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, f"fig1_eos_mr_cs2.{ext}"), bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    """Fig 2: Branch B fresh l=1 c2_crit vs R_1.4 + Per-object two-pulsar normalized minimax & non-linearized minimax."""
    l1 = json.load(open(os.path.join(RES, "branch_b_l1_nuclear.json")))
    mm = json.load(open(os.path.join(RES, "branch_b_minimax_nuclear.json")))
    po = json.load(open(os.path.join(RES, "branch_b_per_object_pulsars.json")))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))

    l1_nuc = sorted([r for r in l1 if r["M_msun"] == 1.4 and not r["eos"].endswith("_PP")], key=lambda x: x["R_km"])
    l1_pp = [r for r in l1 if r["M_msun"] == 1.4 and r["eos"].endswith("_PP")]

    Rs = [r["R_km"] for r in l1_nuc]
    c2s = [r["c2_crit"] * 1e7 for r in l1_nuc]
    ax1.plot(Rs, c2s, "-o", color="#1f4e79", lw=1.8, ms=6, label="9 smooth nuclear EOSs")
    for r in l1_nuc:
        dy = 0.14 if r["eos"] not in ("BSk21", "BSk20") else -0.24
        ax1.annotate(r["eos"], (r["R_km"], r["c2_crit"] * 1e7), xytext=(0, 7 if dy > 0 else -12),
                     textcoords="offset points", ha="center", fontsize=7.5)
    for r in l1_pp:
        ax1.scatter([r["R_km"]], [r["c2_crit"] * 1e7], marker="s", s=46, color="crimson", zorder=5,
                    label="Read2009 PP baseline" if r == l1_pp[0] else None)
    ax1.set_xlabel(r"$R_{1.4}$ [km]")
    ax1.set_ylabel(r"$c_{2,\mathrm{crit}}(1.4\,M_\odot)\;[\times 10^{-7}]$")
    ax1.set_title(r"(a) Fresh $\ell=1$ dipole threshold ($c_1=c_{14}=10^{-6}$, $k_T=1$)")
    ax1.legend(loc="upper right", frameon=True)

    # Panel (b): Per-object two-pulsar normalized minimax vs individual pulsar bounds (B1937+21 & J1744-1134)
    pairs = po["pairwise_two_object_minimax"]
    r14_map = {r["eos"]: r["R_km"] for r in l1_nuc}
    pairs_sorted = sorted(pairs, key=lambda p: r14_map[p["eos"]])
    eos_names = [p["eos"] for p in pairs_sorted]
    worst_ratios = [p["worst_pair"]["minimax_norm_ratio"] for p in pairs_sorted]
    p14_20 = [p["pair_1p4_2p0"]["minimax_norm_ratio"] for p in pairs_sorted]

    x = np.arange(len(eos_names))
    w = 0.36
    bars1 = ax2.bar(x - w / 2, worst_ratios, width=w, color="#2b6cb0", label=r"Worst pair in $[1.2, 2.0]\,M_\odot$")
    bars2 = ax2.bar(x + w / 2, p14_20, width=w, color="#63b3ed", label=r"Pair $(M_{\mathrm{B1937}}=1.4, M_{\mathrm{J1744}}=2.0)\,M_\odot$")
    ax2.axhline(1.0, color="crimson", ls="--", lw=1.3, label=r"Individual 95% C.L. limit ($1.0\times$)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(eos_names, rotation=28, ha="right")
    ax2.set_ylabel(r"Normalized two-object minimax $\max(|\hat{\alpha}_2|/b_i)$")
    ax2.set_title(r"(b) Per-object pulsar bounds (B1937+21 & J1744-1134)")
    ax2.set_ylim(0, 3.15)
    ax2.legend(loc="upper right", frameon=True)
    for b in bars1:
        h = b.get_height()
        ax2.text(b.get_x() + b.get_width() / 2, h + 0.05, f"{h:.2f}", ha="center", va="bottom", fontsize=7.0)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, f"fig2_branch_b_l1_route2.{ext}"), bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    """Fig 3: Dimensionless O(Omega^4)/O(Omega^2) frequency scaling rho42(f) & delta42(f) + B4/k4 vs R_1.4."""
    o4 = json.load(open(os.path.join(RES, "branch_a_o4_nuclear.json")))
    core = sorted([r for r in o4 if r["group"] == "core_14"], key=lambda x: x["R"])
    conv8 = [r for r in core if r["b4_converged"]]
    apr = [r for r in core if not r["b4_converged"]][0]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))

    # Panel (a): rho42(f) and delta42(f) vs spin frequency f [Hz]
    freqs = np.linspace(50.0, 1700.0, 400)
    om2 = (2.0 * math.pi * freqs / C_KM_S) ** 2

    sel = [("SLy4", "#1b9e77"), ("BSk25", "#d95f02"), ("BSk24", "#7570b3"), ("DD2", "#e7298a")]
    by_eos = {r["eos"]: r for r in core}
    for name, col in sel:
        r = by_eos[name]
        ax1.plot(freqs, abs(r["k4_B_km2"]) * om2, lw=1.8, color=col, label=f"{name}: $\\rho_{{42}}(f)$")
        ax1.plot(freqs, abs(r["k4_km2"]) * om2, lw=1.2, ls="--", color=col, alpha=0.8)

    # Mark astrophysical pulsar frequencies & Kepler range
    for fv, lbl, col in [(245.43, "J1744\n245 Hz", "dimgray"), (641.93, "B1937\n642 Hz", "#2b6cb0"), (716.36, "J1748\n716 Hz", "navy")]:
        ax1.axvline(fv, color=col, ls=":", lw=1.1, alpha=0.85)
        ax1.text(fv + 14, 1.07, lbl, fontsize=7.2, color=col, va="top")
    ax1.axvspan(843.0, 1010.0, color="gold", alpha=0.18, label=r"Kepler band $f_K$ (843--1010 Hz)")
    ax1.axhline(1.0, color="crimson", ls="-.", lw=1.1, label=r"Perturbative crossover $\rho_{42}=1$")
    ax1.set_xlim(50, 1680)
    ax1.set_ylim(0, 1.20)
    ax1.set_xlabel(r"Spin frequency $f$ [Hz]")
    ax1.set_ylabel(r"Dimensionless ratio $\rho_{42}(f)$ (solid), $\delta_{42}(f)$ (dashed)")
    ax1.set_title(r"(a) Frequency-dependent $O(\Omega^4)/O(\Omega^2)$ ratios ($1.4\,M_\odot$)")
    ax1.legend(loc="upper left", fontsize=7.5, frameon=True)

    # Panel (b): Dimensional k4 [km^2] and dimensionless k4_K vs R_1.4
    Rs8 = [r["R"] for r in conv8]
    k4_8 = [r["k4_km2"] for r in conv8]
    k4K_8 = [r["k4_K"] * 100.0 for r in conv8]  # percent at f_K
    ax2.plot(Rs8, k4_8, "-o", color="#1f4e79", lw=1.8, ms=6, label=r"8 converged nuclear EOSs: $k_4\;[\mathrm{km}^2]$")
    ax2.scatter([apr["R"]], [apr["k4_km2"]], marker="x", s=75, color="crimson", linewidths=2.0,
                label=r"APR (tabulated, unconverged $B_4/k_4$)")
    for r in conv8:
        off = (0, 7) if r["eos"] not in ("BSk24", "BSk20") else (0, -13)
        ax2.annotate(r["eos"], (r["R"], r["k4_km2"]), xytext=off, textcoords="offset points", ha="center", fontsize=7.5)
    ax2.annotate("APR (unconv.)", (apr["R"], apr["k4_km2"]), xytext=(8, 4), textcoords="offset points", fontsize=7.5, color="crimson")
    ax2.axhline(0.0, color="gray", lw=0.9, ls="--")
    ax2.set_xlabel(r"$R_{1.4}$ [km]")
    ax2.set_ylabel(r"Dimensional $k_4 = B_4/B_2 - J_3/I\;[\mathrm{km}^2 = \Omega^{-2}]$")
    ax2.set_title(r"(b) Dimensional $k_4$ vs $R_{1.4}$ (BSk25 resolved at $N_R=3000$)")
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, f"fig3_branch_a_freq_scaling.{ext}"), bbox_inches="tight")
    plt.close(fig)


def make_fig4():
    """Fig 4: Controlled tanh-smoothed PP limit (delta -> 0) + APR & BSk25 convergence."""
    pp = json.load(open(os.path.join(RES, "pp_smoothing_limit.json")))
    conv = json.load(open(os.path.join(RES, "convergence_apr_bsk25.json")))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))

    # Panel (a): B4_smooth(delta) vs delta for SLy_PP and APR4_PP
    for fam, col, mk in [("SLy_PP", "#1f4e79", "o"), ("APR4_PP", "#c0392b", "s")]:
        sm = sorted([r for r in pp if r["eos_family"] == fam and r["delta"] > 0], key=lambda x: x["delta"])
        sh = [r for r in pp if r["eos_family"] == fam and r["delta"] == 0][0]
        ds = [r["delta"] for r in sm]
        b4s = [r["B4"] * 1e2 for r in sm]
        ax1.plot(ds, b4s, f"-{mk}", color=col, lw=1.8, ms=5.5, label=f"{fam} smooth $B_4(\\delta)$")
        ax1.axhline(sh["B4"] * 1e2, color=col, ls="--", lw=1.1, alpha=0.8, label=f"{fam} sharp PP total ({sh['B4']*1e2:+.3f})")

    ax1.axhline(2.146, color="#1b9e77", ls=":", lw=1.4, label=r"Smooth SLy4 ($+2.146\times 10^{-2}$)")
    ax1.set_xscale("log")
    ax1.invert_xaxis()
    ax1.set_xlabel(r"Transition width $\delta = \Delta(\log_{10}\rho)$ (shrinking left $\to$ right)")
    ax1.set_ylabel(r"$B_4\;[\times 10^{-2}\;\mathrm{km}^5]$")
    ax1.set_title(r"(a) Controlled $\tanh$-smoothed PP limit ($\delta \to 0$, $1.4\,M_\odot$)")
    ax1.legend(loc="upper left", fontsize=7.3, frameon=True)

    # Panel (b): APR interpolation-scale sensitivity vs BSk25 mesh/n_grid convergence
    apr_cub = sorted([r for r in conv if r["group"] == "apr_interp" and r["interp_kind"] == "cubic"], key=lambda x: x["dxi_u"], reverse=True)
    dxi_vals = [r["dxi_u"] for r in apr_cub]
    apr_k4 = [r["k4"] for r in apr_cub]

    bsk_ng = [r for r in conv if r["group"] == "bsk25_interp"]
    bsk_mesh = [r for r in conv if r["tag"] in ("BSk25_mesh_NR1000", "BSk25_ng5000_v1", "BSk25_mesh_NR3000")]

    labels = [f"APR\n$\\Delta\\xi={r['dxi_u']}$" for r in apr_cub] + [
        "BSk25\n$N_R=1000$", "BSk25\n$N_R=2000$", "BSk25\n$N_R=3000$"
    ]
    vals = apr_k4 + [r["k4"] for r in bsk_mesh]
    cols = ["#c0392b"] * len(apr_cub) + ["#1f4e79"] * len(bsk_mesh)

    xp = np.arange(len(labels))
    ax2.bar(xp, vals, color=cols, alpha=0.88)
    ax2.axhline(0.0, color="black", lw=0.8)
    ax2.set_yscale("symlog", linthresh=50.0)
    ax2.set_xticks(xp)
    ax2.set_xticklabels(labels, fontsize=7.4)
    ax2.set_ylabel(r"Dimensional $k_4\;[\mathrm{km}^2]$ (symlog scale)")
    ax2.set_title(r"(b) APR interpolation sensitivity vs. BSk25 mesh resolution")
    for xi, v in zip(xp, vals):
        ax2.text(xi, v * (1.15 if v > 0 else 1.25), f"{v:+.0f}", ha="center", va="bottom" if v > 0 else "top", fontsize=7.2)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG, f"fig4_convergence_and_pp_limit.{ext}"), bbox_inches="tight")
    plt.close(fig)


def main():
    os.makedirs(FIG, exist_ok=True)
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated 4 v2 figures (PDF + PNG) in", FIG)


if __name__ == "__main__":
    main()
