#!/usr/bin/env python3
"""make_figures.py — Generate 4 publication-grade figures (300 DPI PNG + vector PDF)
for the TAL Nuclear EOS Robustness Study (2026-12-19).

Uses only relative paths anchored to Path(__file__).resolve().parent.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import eos_nuclear as EN

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 7.8,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
})

NUCLEAR_9 = ["APR", "SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "DD2"]
PP_4 = ["APR4_PP", "SLy_PP", "MPA1_PP", "H4_PP"]

COLORS_NUC = {
    "APR":   "#1b4f72",
    "SLy4":  "#2874a6",
    "BSk20": "#117a65",
    "BSk26": "#1e8449",
    "BSk25": "#b7950b",
    "BSk24": "#d68910",
    "BSk21": "#ca6f1e",
    "BSk22": "#ba4a00",
    "DD2":   "#922b21",
}
COLORS_PP = {
    "APR4_PP": "#5dade2",
    "SLy_PP":  "#85c1e9",
    "MPA1_PP": "#a569bd",
    "H4_PP":   "#7f8c8d",
}


def load_json(name):
    with open(RESULTS_DIR / name) as f:
        return json.load(f)


def solve_tov_curve(eos_obj, n_pts=48):
    """Integrate TOV M(R) curve from low central enthalpy up to M_max."""
    from scipy.integrate import solve_ivp
    MSUN_KM = 1.476625038050125
    Hc_vals = np.geomspace(0.055, 0.72, n_pts)
    R_list, M_list = [], []
    for Hc in Hc_vals:
        e_c, p_c, _ = eos_obj.eval_h(Hc)
        if e_c <= 0 or p_c <= 0:
            continue
        r0 = 1e-4
        m0 = (4.0 * np.pi / 3.0) * e_c * r0**3
        h0 = Hc - (2.0 * np.pi / 3.0) * (e_c + 3.0 * p_c) * r0**2

        def rhs(r, y):
            m, h = y
            if h <= 0.0:
                return [0.0, 0.0]
            e, p, _ = eos_obj.eval_h(h)
            dm = 4.0 * np.pi * r * r * e
            dh = -(m + 4.0 * np.pi * r**3 * p) / (r * (r - 2.0 * m))
            return [dm, dh]

        def surf(r, y):
            return y[1] - 1e-9
        surf.terminal = True
        surf.direction = -1

        sol = solve_ivp(rhs, (r0, 25.0), [m0, h0], events=surf, rtol=1e-7, atol=1e-10, max_step=0.25)
        if len(sol.t_events[0]) > 0:
            Rs = float(sol.t_events[0][0])
            Ms = float(sol.y_events[0][0][0]) / MSUN_KM
            R_list.append(Rs)
            M_list.append(Ms)
            if len(M_list) >= 3 and M_list[-1] < M_list[-2] - 0.005:
                break
    return np.array(R_list), np.array(M_list)


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6))

    # Panel (a): M(R) curves
    ax1.axhspan(2.01, 2.15, color="#d5f5e3", alpha=0.55, label="PSR J0740+6620 (2.08 +/- 0.07 Msun)")
    ax1.axhline(1.4, color="#555555", ls=":", lw=0.9)
    ax1.axhline(2.0, color="#555555", ls=":", lw=0.9)

    for nm in NUCLEAR_9:
        eos = EN.make_nuclear_eos(nm)
        Rs, Ms = solve_tov_curve(eos)
        ax1.plot(Rs, Ms, color=COLORS_NUC[nm], lw=1.75, label=nm)
    for nm in PP_4:
        eos = EN.make_nuclear_eos(nm)
        Rs, Ms = solve_tov_curve(eos)
        ax1.plot(Rs, Ms, color=COLORS_PP[nm], lw=1.25, ls="--", alpha=0.85, label=nm)

    ax1.set_xlim(9.5, 15.0)
    ax1.set_ylim(0.6, 2.55)
    ax1.set_xlabel("Radius R [km]")
    ax1.set_ylabel(r"Gravitational Mass $M$ [$M_\odot$]")
    ax1.set_title("(a) Mass-Radius Curves: 9 Smooth Nuclear EOSs vs 4 PP Baselines")
    ax1.legend(ncol=2, loc="lower left", frameon=True, framealpha=0.9)

    # Panel (b): c_s^2(rho)
    rho_cgs = np.geomspace(1e12, 3e15, 600)
    xi_grid = np.log10(rho_cgs)
    for nm in NUCLEAR_9:
        eos = EN.make_nuclear_eos(nm)
        cs2 = np.array([eos.state_from_xi(float(x))[5] for x in xi_grid])
        ax2.plot(rho_cgs / 2.8e14, cs2, color=COLORS_NUC[nm], lw=1.6, label=nm)
    for nm in ["SLy_PP", "APR4_PP"]:
        eos = EN.make_nuclear_eos(nm)
        H_g = np.geomspace(1e-4, 0.55, 600)
        rho_pp, cs2_pp = [], []
        for h in H_g:
            e, p, dedp = eos.eval_h(float(h))
            if e > 0 and dedp > 0:
                rho_pp.append((e / EN.RHO_TO_KM) / 2.8e14)
                cs2_pp.append(1.0 / dedp)
        ax2.plot(rho_pp, cs2_pp, color=COLORS_PP[nm], lw=1.2, ls="--", alpha=0.85, label=nm)

    ax2.axhline(1.0, color="#c0392b", ls="-.", lw=1.2, label=r"Causality limit $c_s^2 = 1$")
    ax2.set_xscale("log")
    ax2.set_xlim(1e-2, 10.0)
    ax2.set_ylim(0.0, 1.32)
    ax2.set_xlabel(r"Energy density $\rho / \rho_{\mathrm{sat}}$ ($\rho_{\mathrm{sat}} = 2.8 \times 10^{14}\ \mathrm{g\,cm^{-3}}$)")
    ax2.set_ylabel(r"Sound speed squared $c_s^2 = dP/d\varepsilon$")
    ax2.set_title(r"(b) Sound Speed $c_s^2(\rho)$: Smooth Transitions vs PP Kinks")
    ax2.legend(ncol=2, loc="upper left", frameon=True, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_eos_mr_cs2.png")
    fig.savefig(FIG_DIR / "fig1_eos_mr_cs2.pdf")
    plt.close(fig)
    print("[fig1] saved.")


def make_fig2():
    l1 = load_json("branch_b_l1_nuclear.json")
    r2 = load_json("branch_b_route2_nuclear.json")
    mm = load_json("branch_b_minimax_nuclear.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.7))

    # Panel (a): ell=1 c_{2,crit} vs R_1.4
    l1_14 = [r for r in l1 if abs(r["M_msun"] - 1.4) < 1e-3]
    l1_20 = {r["eos"]: r for r in l1 if abs(r["M_msun"] - 2.0) < 1e-3}

    for r in l1_14:
        nm = r["eos"]
        is_pp = nm.endswith("_PP")
        col = COLORS_PP[nm] if is_pp else COLORS_NUC[nm]
        mk = "s" if is_pp else "o"
        ax1.scatter(r["R_km"], r["c2_crit"] * 1e7, color=col, marker=mk, s=60, zorder=4, edgecolor="k", lw=0.6)
        offsets = {
            "APR": (0.04, 0.16),
            "APR4_PP": (-0.02, -0.34),
            "SLy4": (0.04, 0.15),
            "SLy_PP": (-0.32, -0.05),
            "BSk20": (0.07, 0.10),
            "BSk26": (0.07, -0.18),
            "BSk25": (0.04, 0.17),
            "BSk24": (0.05, 0.16),
            "BSk21": (-0.02, -0.32),
            "BSk22": (0.03, 0.16),
            "DD2": (0.04, 0.15),
        }
        dx, dy = offsets.get(nm, (0.04, 0.14))
        ax1.annotate(nm, (r["R_km"] + dx, r["c2_crit"] * 1e7 + dy), fontsize=7.5, color=col, fontweight="bold" if not is_pp else "normal")

    # Trend line for nuclear EOSs
    nuc14 = sorted([r for r in l1_14 if not r["eos"].endswith("_PP")], key=lambda x: x["R_km"])
    ax1.plot([r["R_km"] for r in nuc14], [r["c2_crit"] * 1e7 for r in nuc14], color="#2c3e50", lw=1.0, alpha=0.5, zorder=2)

    ax1.text(
        0.04, 0.07,
        "At M = 2.0 Msun:\n  7/9 nuclear EOSs: c2-independent\n  dipole instability (all except\n  BSk22: 4.39e-5, DD2: 2.76e-6)\nWith k_T = 0: 0 negative modes (all 22 stars)",
        transform=ax1.transAxes, fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fef9e7", edgecolor="#b7950b", alpha=0.92),
    )
    ax1.set_xlabel(r"$R_{1.4}$ [km]")
    ax1.set_ylabel(r"Critical $c_{2,\mathrm{crit}} \times 10^7$ ($\ell = 1$, $M = 1.4\,M_\odot$)")
    ax1.set_title(r"(a) Branch B: $\ell = 1$ Dipole Instability Threshold")
    ax1.set_xlim(11.1, 13.55)
    ax1.set_ylim(2.4, 6.7)
    leg_a = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#2874a6", markeredgecolor="k", markersize=7, label="Smooth nuclear EOS (9)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#85c1e9", markeredgecolor="k", markersize=7, label="Read2009 PP baseline (2)"),
    ]
    ax1.legend(handles=leg_a, loc="upper right", frameon=True)

    # Panel (b): Route 2 |alpha2hat_2| at b1 and minimax vs Shao bound
    SHAO = 1.6e-9
    labels = [
        "All 9 nuclear\n(36 stars)",
        "6 causal\n(24 stars)",
        "6 BSk20-26\n(24 stars)",
        "SLy4\n(1.2-2.0)",
        "APR\n(1.2-2.0)",
        "BSk24\n(1.2-2.0)",
        "DD2\n(1.2-2.0)",
    ]
    keys_match = [
        "All 9 modern nuclear EOSs (1.2-2.0",
        "6 strictly causal-to-Mmax",
        "6 unified Brussels-Montreal",
        "Single-EOS mass spread: SLy4",
        "Single-EOS mass spread: APR",
        "Single-EOS mass spread: BSk24",
        "Single-EOS mass spread: DD2",
    ]
    ratios = []
    for km in keys_match:
        hit = [m for m in mm if m["subset"].startswith(km)][0]
        ratios.append(hit["ratio_to_shao"])

    x = np.arange(len(labels))
    bar_cols = ["#922b21", "#b03a2e", "#cb4335", "#2874a6", "#1b4f72", "#d68910", "#117a65"]
    bars = ax2.bar(x, ratios, color=bar_cols, edgecolor="k", lw=0.6, width=0.62, zorder=3)
    ax2.axhline(1.0, color="#196f3d", ls="-.", lw=1.4, label=r"Shao et al. (2013) 95% CL bound ($|\hat{\alpha}_2^{(2)}| = 1.6\times 10^{-9}$)")
    for b, val in zip(bars, ratios):
        ax2.text(b.get_x() + b.get_width() / 2.0, val * 1.07, f"{val:.1f}x", ha="center", va="bottom", fontsize=7.8, fontweight="bold")

    ax2.set_yscale("log")
    ax2.set_ylim(0.5, 110.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=7.6)
    ax2.set_ylabel(r"Minimax $\min_{c_{14}}\max_{\mathrm{star}} |\hat{\alpha}_2^{(2)}| / (1.6 \times 10^{-9})$")
    ax2.set_title(r"(b) Branch B Route 2: Irreducible Multi-Mass Minimax Exclusion")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_branch_b_l1_route2.png")
    fig.savefig(FIG_DIR / "fig2_branch_b_l1_route2.pdf")
    plt.close(fig)
    print("[fig2] saved.")


def make_fig3():
    o4 = load_json("branch_a_o4_nuclear.json")
    core = sorted([r for r in o4 if r["group"] == "core_14"], key=lambda r: r["R"])
    mass_d = [r for r in o4 if r["group"] == "mass_dep"]
    pps = [r for r in o4 if r["group"] == "pp_baseline"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7))

    # Panel (a): B4 and |k4| vs R_1.4 across all 9 smooth nuclear EOSs + mass dependence
    ax1_r = ax1.twinx()
    Rs = [r["R"] for r in core]
    B4s = [r["B4"] * 1e2 for r in core]
    k4s = [r["k4"] for r in core]

    ax1.plot(Rs, B4s, color="#1f618d", lw=1.8, marker="o", markersize=6.5, label=r"$B_4 \times 10^2$ (smooth, $1.4\,M_\odot$)", zorder=4)
    ax1_r.plot(Rs, k4s, color="#b03a2e", lw=1.6, ls="--", marker="D", markersize=5.8, label=r"$k_4$ (smooth, $1.4\,M_\odot$)", zorder=4)
    ax1_r.axhline(0.0, color="#7f8c8d", ls=":", lw=0.9)

    core_off = {
        "APR": (0.0, 0.16),
        "SLy4": (-0.13, 0.08),
        "BSk20": (0.02, -0.28),
        "BSk26": (0.14, 0.16),
        "BSk25": (-0.06, 0.16),
        "BSk24": (0.02, 0.18),
        "BSk21": (0.02, -0.28),
        "BSk22": (0.06, -0.27),
        "DD2": (0.05, -0.28),
    }
    for r in core:
        dx, dy = core_off.get(r["eos"], (0.0, 0.16))
        ax1.annotate(r["eos"], (r["R"] + dx, r["B4"] * 1e2 + dy), fontsize=7.3, ha="center", color="#1b4f72", fontweight="bold")

    # Mass-dependence points on k4 axis
    mass_off = {
        ("SLy4", 1.27): (0.06, 20),
        ("SLy4", 1.8): (0.0, -32),
        ("BSk24", 2.0): (0.0, -32),
        ("DD2", 2.0): (0.0, -32),
    }
    for r in mass_d:
        ax1_r.scatter(r["R"], r["k4"], color="#e74c3c", marker="^", s=48, edgecolor="k", lw=0.5, zorder=5)
        dx, dy = mass_off.get((r["eos"], r["M"]), (0.0, -28))
        ax1_r.annotate(f"{r['eos']}({r['M']})", (r["R"] + dx, r["k4"] + dy), fontsize=6.9, ha="center", color="#922b21")

    ax1.set_xlabel("Stellar radius R [km]")
    ax1.set_ylabel(r"$B_4 \times 10^2$ (all smooth, $B_{4,\delta} = 0$)", color="#1f618d")
    ax1_r.set_ylabel(r"Coupled $O(\Omega^4)$ ratio $k_4 = k_{4,B} + k_{4,J}$", color="#b03a2e")
    ax1.set_title(r"(a) Branch A: Monotonic $B_4(R)$ and $k_4$ Across 9 Smooth Nuclear EOSs")
    ax1.set_xlim(10.8, 13.55)
    ax1.set_ylim(0.5, 4.6)
    ax1_r.set_ylim(-230, 390)

    h1, l1_ = ax1.get_legend_handles_labels()
    h2, l2_ = ax1_r.get_legend_handles_labels()
    h3 = [Line2D([0], [0], marker="^", color="w", markerfacecolor="#e74c3c", markeredgecolor="k", markersize=6.5, label=r"$k_4$ mass sequence ($1.27$–$2.0\,M_\odot$)")]
    ax1.legend(h1 + h2 + h3, l1_ + l2_ + [h3[0].get_label()], loc="upper left", fontsize=7.4, frameon=True)

    # Panel (b): Direct Smooth-vs-PP B4 decomposition
    by_eos = {r["eos"]: r for r in o4 if r["M"] == 1.4}
    bar_names = ["SLy4", "SLy_PP", "APR", "APR4_PP", "H4_PP", "MPA1_PP"]
    x = np.arange(len(bar_names))
    w = 0.26
    b_sm = [by_eos[n]["B4_smooth"] * 1e2 for n in bar_names]
    b_dl = [by_eos[n]["B4_delta"] * 1e2 for n in bar_names]
    b_tot = [by_eos[n]["B4"] * 1e2 for n in bar_names]

    ax2.bar(x - w, b_sm, width=w, color="#2e86c1", edgecolor="k", lw=0.5, label=r"$B_{4,\mathrm{smooth}}$")
    ax2.bar(x, b_dl, width=w, color="#e67e22", edgecolor="k", lw=0.5, label=r"$B_{4,\delta}$ (PP crust-core jump)")
    ax2.bar(x + w, b_tot, width=w, color="#196f3d", edgecolor="k", lw=0.5, label=r"$B_4 = B_{4,\mathrm{smooth}} + B_{4,\delta}$")
    ax2.axhline(0.0, color="k", lw=0.8)

    for i, n in enumerate(bar_names):
        k4v = by_eos[n]["k4"]
        yv = max(b_sm[i], b_tot[i], 0.0) + 0.12
        ax2.text(i, yv, f"k4={k4v:+.0f}", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#2c3e50")

    ax2.set_xticks(x)
    ax2.set_xticklabels(bar_names, fontsize=8.3)
    ax2.set_ylabel(r"$B_4$ components $\times 10^2$ ($M = 1.4\,M_\odot$, set b1)")
    ax2.set_title(r"(b) Smooth Nuclear EOS vs Read2009 PP: Delta-Shell Cancellation")
    ax2.set_ylim(-2.4, 2.95)
    ax2.legend(loc="lower left", fontsize=7.6, frameon=True)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_branch_a_o4_smooth_vs_pp.png")
    fig.savefig(FIG_DIR / "fig3_branch_a_o4_smooth_vs_pp.pdf")
    plt.close(fig)
    print("[fig3] saved.")


def make_fig4():
    ad = load_json("branch_a_admix_nuclear.json")
    va = load_json("branch_a_validation.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6))

    # Panel (a): Admixture rescue |k4(a/b)|
    styles = {
        "SLy4":   ("#2874a6", "o", "-",  "SLy4 1.4 (smooth)"),
        "DD2":    ("#922b21", "D", "-",  "DD2 1.4 (smooth)"),
        "SLy_PP": ("#7f8c8d", "s", "--", "SLy_PP 1.4 (Read2009 PP)"),
    }
    for nm, (col, mk, ls, lab) in styles.items():
        rows = sorted([r for r in ad if r["eos"] == nm], key=lambda r: r["par"])
        ab = np.array([r["par"] for r in rows])
        k4 = np.array([r["k4"] for r in rows])
        ax1.plot(ab, np.abs(k4), color=col, marker=mk, ls=ls, lw=1.7, markersize=6, label=lab)
        # Mark sign flip
        for xi, yi in zip(ab, k4):
            sgn = "+" if yi > 0 else "-"
            ax1.annotate(sgn, (xi, abs(yi) * 1.13), ha="center", fontsize=7.5, color=col, fontweight="bold")

    ax1.axvline(227.0, color="#196f3d", ls="-.", lw=1.2, label=r"Shao-bound scale $a/b \approx 227$")
    ax1.axhline(1.0, color="#c0392b", ls=":", lw=1.2, label=r"Perturbative threshold $|k_4| = 1$")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(7, 15000)
    ax1.set_ylim(0.6, 4000)
    ax1.set_xlabel(r"Admixture ratio $a/b$")
    ax1.set_ylabel(r"$|k_4(a/b)|$ (signed $+/-$ shown above markers)")
    ax1.set_title(r"(a) Admixture Scan: $|k_4| \gg 1$ Across Smooth & PP EOSs")
    ax1.legend(loc="lower left", fontsize=7.5, frameon=True)

    # Panel (b): Convergence & Null/Aether Suppression on smooth SLy4 1.4
    conv = va["convergence_SLy4_14"]
    null = va["null_c14_zero"]
    ae = va["pure_aether_comparison"]["SLy4_14"]
    ref = conv["NR2000_r200"]

    cats = [
        "b1 TAL\n(NR=2000)",
        "Pure aether\n(x=0, b1)",
        "Null test\n(c14=0)",
        "|dB4|/B4\n(NR 1500)",
        "|dB4|/B4\n(NR 2500)",
        "|dB4|/B4\n(r=280)",
    ]
    vals = [
        abs(ref["B4"]),
        abs(ae["B4"]),
        abs(null["B4"]),
        abs(conv["rel_diff_NR1500_vs_2000_B4_pct"]) / 100.0,
        abs(conv["rel_diff_NR2500_vs_2000_B4_pct"]) / 100.0,
        abs(conv["rel_diff_r280_vs_r200_B4_pct"]) / 100.0,
    ]
    cols = ["#1f618d", "#5499c7", "#196f3d", "#d68910", "#ca6f1e", "#b9770e"]
    x = np.arange(len(cats))
    bars = ax2.bar(x, vals, color=cols, edgecolor="k", lw=0.6, width=0.58, zorder=3)
    for b, v in zip(bars, vals):
        ax2.text(b.get_x() + b.get_width() / 2.0, v * 1.45, f"{v:.1e}", ha="center", va="bottom", fontsize=7.4, fontweight="bold")

    ax2.axvline(2.5, color="#555555", ls="--", lw=1.0)
    ax2.text(1.0, 2.0e-1, "|B4| magnitude", ha="center", fontsize=8.0, color="#1b4f72", fontweight="bold")
    ax2.text(4.0, 2.0e-1, "Relative grid/box shift", ha="center", fontsize=8.0, color="#9a7d0a", fontweight="bold")
    ax2.set_yscale("log")
    ax2.set_ylim(1e-10, 1.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(cats, fontsize=7.6)
    ax2.set_ylabel("Magnitude / Relative Difference (log scale)")
    ax2.set_title(r"(b) Validation on Smooth SLy4 $1.4\,M_\odot$: Suppression & Convergence")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_admix_and_validation.png")
    fig.savefig(FIG_DIR / "fig4_admix_and_validation.pdf")
    plt.close(fig)
    print("[fig4] saved.")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("All 4 publication figures generated in figures/.")
