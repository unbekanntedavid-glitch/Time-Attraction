#!/usr/bin/env python3
"""Generate 4 publication-grade 300-DPI figures for the hardened TAL-EA BH package:
  1. figures/fig1_step2_love_closure.png        — Step 2 multi-N, multi-window, multi-basis Love closure
  2. figures/fig2_step3_qnm_closure.png         — Step 3 separate N vs c_H convergence & eigenfunction/EOM residuals
  3. figures/fig3_step4_horizon_geometry.png    — Step 4 gauge amplitude H0 vs diffeomorphism-invariant horizon shape
  4. figures/fig4_step5_iso_lvk_bounds.png      — Step 5 hardened isospectrality breaking with error bars & LVK bounds

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def fig1_love_closure() -> None:
    d = json.loads((RES / "step2_love_closure_c010.json").read_text(encoding="utf-8"))
    pol = d["polar"]
    ax = d["axial"]

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))

    # Panel A: Polar multi-N convergence
    n_items = sorted(pol["N_sweep"].values(), key=lambda r: int(r["N"]))
    Ns = [int(r["N"]) for r in n_items]
    ks = [float(r["k_2_polar"]) for r in n_items]
    errs = [float(r["err_window"]) for r in n_items]
    k_c = float(pol["k_2"])
    e_tot = float(pol["err_total"])
    axes[0].errorbar(Ns, ks, yerr=errs, fmt="o-", color="#1b4f72", capsize=4, lw=1.6, label=r"$k_2^{\rm polar}(N)$")
    axes[0].axhline(k_c, color="#1b4f72", ls="--", lw=1.0, alpha=0.7)
    axes[0].axhspan(k_c - e_tot, k_c + e_tot, color="#5dade2", alpha=0.22, label=r"Combined $\pm\Delta k_2$")
    axes[0].axhline(0.0, color="k", ls=":", lw=0.9)
    axes[0].set_xlabel(r"Chebyshev resolution $N$")
    axes[0].set_ylabel(r"Polar Love number $k_2^{\rm polar}$")
    axes[0].set_title(r"(a) Polar $N$-convergence ($c_{14}=0.10, s_1^2=1$)")
    axes[0].legend(loc="lower right")

    # Panel B: Multi-window stability at highest N
    best_n = n_items[-1]
    w_dict = best_n["k_by_window"]
    w_labels = list(w_dict.keys())
    w_vals = [float(w_dict[k]) for k in w_labels]
    x_idx = np.arange(len(w_labels))
    axes[1].plot(x_idx, w_vals, "s-", color="#1b4f72", lw=1.6, label=rf"Polar ($N={best_n['N']}$)")
    axes[1].axhspan(k_c - e_tot, k_c + e_tot, color="#5dade2", alpha=0.22)
    axes[1].axhline(0.0, color="k", ls=":", lw=0.9)
    axes[1].set_xticks(x_idx)
    axes[1].set_xticklabels([f"[{w}]" for w in w_labels], rotation=28, ha="right", fontsize=8)
    axes[1].set_xlabel(r"Asymptotic fitting window $[r_{\min}, r_{\max}]$")
    axes[1].set_ylabel(r"Extracted $k_2^{\rm polar}$")
    axes[1].set_title(r"(b) Multi-window Frobenius stability")
    axes[1].legend(loc="lower right")

    # Panel C: Error budget breakdown (Polar vs Axial)
    cats = [r"Polar $k_2$", r"Axial $k_2$"]
    vals = [float(pol["k_2"]), float(ax["k_2"])]
    tots = [float(pol["err_total"]), float(ax["err_total"])]
    colors = ["#1b4f72", "#b03a2e"]
    axes[2].bar([0, 1], vals, yerr=tots, width=0.45, color=colors, alpha=0.85, capsize=6, edgecolor="k")
    axes[2].axhline(0.0, color="k", lw=0.9)
    axes[2].set_xticks([0, 1])
    axes[2].set_xticklabels(cats)
    axes[2].set_ylabel(r"$k_2 \pm \Delta k_2$")
    axes[2].set_title(r"(c) Closed $k_2$ with direct error bar")
    axes[2].text(0, vals[0] - tots[0] - 0.001, f"{vals[0]:+.5f}\n±{tots[0]:.5f} (6.8σ)",
                 ha="center", va="top", fontsize=8.3, color="#1b4f72", fontweight="bold")
    axes[2].text(1, vals[1] + tots[1] + 0.0006, f"{vals[1]:+.5f}\n±{tots[1]:.5f} (<1σ)",
                 ha="center", va="bottom", fontsize=8.3, color="#b03a2e")
    axes[2].set_ylim(-0.021, 0.006)

    fig.tight_layout()
    fig.savefig(FIG / "fig1_step2_love_closure.png", dpi=300)
    plt.close(fig)


def fig2_qnm_closure() -> None:
    d = json.loads((RES / "step3_qnm_closure_c010.json").read_text(encoding="utf-8"))
    ef = np.load(RES / "step3_qnm_eigenfunctions_c010.npz")

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))

    # Panel A: Separate N-variation (c_H = 0)
    ax_n = sorted([(int(k), v) for k, v in d["axial"]["N_sweep"].items()], key=lambda kv: kv[0])
    po_n = sorted([(int(k), v) for k, v in d["polar"]["N_sweep"].items()], key=lambda kv: kv[0])
    axes[0].plot([k for k, _ in ax_n], [v["wR"] for _, v in ax_n], "o-", color="#b03a2e", lw=1.6, label=r"Axial $\mathrm{Re}(M\omega)$")
    axes[0].plot([k for k, _ in po_n], [v["wR"] for _, v in po_n], "s-", color="#1b4f72", lw=1.6, label=r"Polar $\mathrm{Re}(M\omega)$")
    axes[0].axhline(0.37367168, color="k", ls=":", lw=1.0, label=r"GR Schwarzschild")
    axes[0].set_xlabel(r"Chebyshev resolution $N$ ($c_H = 0$)")
    axes[0].set_ylabel(r"$\mathrm{Re}(M\omega)$")
    axes[0].set_title(r"(a) Resolution $N$-sweep ($c_{14}=0.10, s_1^2=1$)")
    axes[0].legend(loc="center right")

    # Panel B: Separate foliation c_H-variation (fixed N)
    ax_ch = sorted([(float(k), v) for k, v in d["axial"]["cH_sweep"].items()], key=lambda kv: kv[0])
    po_ch = sorted([(float(k), v) for k, v in d["polar"]["cH_sweep"].items()], key=lambda kv: kv[0])
    ax_ref = float(ax_ch[0][1]["wR"])
    po_ref = float(po_ch[0][1]["wR"])
    axes[1].plot([k for k, _ in ax_ch], [1e4 * (v["wR"] - ax_ref) for _, v in ax_ch], "o-", color="#b03a2e", lw=1.6, label=r"Axial ($N=68$)")
    axes[1].plot([k for k, _ in po_ch], [1e4 * (v["wR"] - po_ref) for _, v in po_ch], "s-", color="#1b4f72", lw=1.6, label=r"Polar ($N=48$)")
    axes[1].axhline(0.0, color="k", ls=":", lw=0.9)
    axes[1].set_xlabel(r"Hyperboloidal foliation parameter $c_H$")
    axes[1].set_ylabel(r"$10^4 \times [\mathrm{Re}(M\omega)(c_H) - \mathrm{Re}(M\omega)(0)]$")
    axes[1].set_title(r"(b) Foliation $c_H$-invariance at fixed $N$")
    axes[1].legend(loc="best")

    # Panel C: Verified eigenfunction profiles
    s_ax = ef["ax_s"]
    psi_ax_raw = np.abs(ef["ax_psi_real"] + 1j * ef["ax_psi_imag"])
    psi_ax = psi_ax_raw[0] if psi_ax_raw.ndim == 2 else psi_ax_raw
    psi_ax = psi_ax / np.max(psi_ax)
    z_po = ef["pol_z"]
    qt_po_raw = np.abs(ef["pol_qt_real"] + 1j * ef["pol_qt_imag"])
    qt_po = qt_po_raw[0] if qt_po_raw.ndim == 2 else qt_po_raw
    qt_po = qt_po / np.max(qt_po)
    ax_L2 = d["axial"]["eigenfunction_verification"]["midpoint_eom_L2"]
    po_L2 = d["polar"]["eigenfunction_verification"]["midpoint_eom_L2"]
    axes[2].plot(s_ax, psi_ax, "-", color="#b03a2e", lw=1.6, label=rf"Axial $|\psi(s)|$ ($L_2={ax_L2:.1e}$)")
    axes[2].plot(z_po, qt_po, "--", color="#1b4f72", lw=1.6, label=rf"Polar $|q_t(z)|$ ($L_2={po_L2:.1e}$)")
    axes[2].set_xlabel(r"Compactified radial coordinate ($0=\infty,\ 1=r_{\rm MH}$)")
    axes[2].set_ylabel(r"Normalized eigenfunction amplitude")
    axes[2].set_title(r"(c) Smooth eigenfunctions & midpoint EOM $L_2$")
    axes[2].legend(loc="upper left", fontsize=8)

    fig.tight_layout()
    fig.savefig(FIG / "fig2_step3_qnm_closure.png", dpi=300)
    plt.close(fig)


def fig3_horizon_geometry() -> None:
    d5 = json.loads((RES / "step5_hardened_grid_results.json").read_text(encoding="utf-8"))
    rows = d5["love_and_horizon_grid"]

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.2))
    palette = {1.0: "#1b4f72", 1.5: "#117a65", 2.0: "#b9770e", 4.0: "#922b21"}
    markers = {1.0: "o", 1.5: "s", 2.0: "^", 4.0: "D"}

    for s1 in [1.0, 1.5, 2.0, 4.0]:
        sub = [r for r in rows if abs(r["s1_sq"] - s1) < 1e-9]
        c14s = [r["c14"] for r in sub]
        H0s = [r["H0_rMH_gauge"] for r in sub]
        dR2_pct = [r["shift_delta_R2_pct"] for r in sub]
        axes[0].plot(c14s, H0s, marker=markers[s1], color=palette[s1], lw=1.6, label=rf"$s_1^2={s1:.1f}$")
        axes[1].plot(c14s, dR2_pct, marker=markers[s1], color=palette[s1], lw=1.6, label=rf"$s_1^2={s1:.1f}$")

    axes[0].axhline(0.0, color="k", ls=":", lw=0.9)
    axes[0].set_xlabel(r"Aether coupling $c_{14}$")
    axes[0].set_ylabel(r"Gauge amplitude $H_0(r_{\rm MH})$")
    axes[0].set_title(r"(a) Coordinate/gauge field amplitude at $r_{\rm MH}$")
    axes[0].legend(loc="upper left")

    axes[1].axhline(0.0, color="k", ls=":", lw=0.9, label=r"GR Schwarzschild ($\delta\,{}^{(2)}\mathcal{R}/Y_2 = 2$)")
    axes[1].set_xlabel(r"Aether coupling $c_{14}$")
    axes[1].set_ylabel(r"Invariant horizon curvature shift $\Delta(\delta\,{}^{(2)}\mathcal{R})$ [%]")
    axes[1].set_title(r"(b) Diffeomorphism-invariant 2-sphere Ricci response")
    axes[1].legend(loc="lower left")

    fig.tight_layout()
    fig.savefig(FIG / "fig3_step4_horizon_geometry.png", dpi=300)
    plt.close(fig)


def fig4_step5_iso_lvk() -> None:
    d5 = json.loads((RES / "step5_hardened_grid_results.json").read_text(encoding="utf-8"))
    qrows = d5["qnm_and_isospectrality_grid"]

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4))
    palette = {1.0: "#1b4f72", 1.5: "#117a65", 2.0: "#b9770e", 4.0: "#922b21"}
    markers = {1.0: "o", 1.5: "s", 2.0: "^", 4.0: "D"}

    for s1 in [1.0, 1.5, 2.0, 4.0]:
        sub = [r for r in qrows if abs(r["s1_sq"] - s1) < 1e-9]
        c14s = [r["c14"] for r in sub]
        iso = [r["iso_R_pct"] for r in sub]
        err = [r["err_iso_R_pct"] for r in sub]
        axes[0].errorbar(c14s, iso, yerr=err, marker=markers[s1], color=palette[s1],
                         capsize=3.5, lw=1.5, label=rf"$s_1^2={s1:.1f}$")
    axes[0].axhline(0.0, color="k", ls=":", lw=1.0, label="GR isospectrality (0%)")
    axes[0].set_xlabel(r"Aether coupling $c_{14}$")
    axes[0].set_ylabel(r"$\delta\omega_R^{\rm iso} = (\omega_R^{\rm pol} - \omega_R^{\rm ax})/\omega_R^{\rm ax}$ [%]")
    axes[0].set_title(r"(a) Hardened isospectrality breaking ($\ell=2, \chi=0$)")
    axes[0].legend(loc="lower left", fontsize=8)

    for s1 in [1.0, 1.5, 2.0, 4.0]:
        sub = [r for r in qrows if abs(r["s1_sq"] - s1) < 1e-9 and r["c14"] > 0]
        c14s = [r["c14"] for r in sub]
        dfp = [100.0 * abs(r["df_pol"]) for r in sub]
        err = [100.0 * r["err_df_pol"] for r in sub]
        axes[1].errorbar(c14s, dfp, yerr=err, marker=markers[s1], color=palette[s1],
                         capsize=3, lw=1.5, label=rf"Polar $|\delta\hat f_{{220}}|$ ($s_1^2={s1:.1f}$)")

    axes[1].axhline(5.0, color="#7d3c98", ls="--", lw=1.2, label=r"LVK GWTC-3 joint (5%)")
    axes[1].axhline(4.0, color="#c0392b", ls="-.", lw=1.3, label=r"LVK GW250114 (4%)")
    axes[1].axhline(1.0, color="#2e86c1", ls=":", lw=1.3, label=r"O5 / high-SNR (1%)")
    axes[1].axhline(0.1, color="#1e8449", ls=":", lw=1.3, label=r"ET / CE / LISA (0.1%)")
    axes[1].set_yscale("log")
    axes[1].set_ylim(0.05, 30.0)
    axes[1].set_xlabel(r"Aether coupling $c_{14}$")
    axes[1].set_ylabel(r"Polar ringdown shift $|\delta\hat f_{220}|$ [%] ($\chi=0$)")
    axes[1].set_title(r"(b) Observational confrontation ($\chi=0$ indicative)")
    axes[1].legend(loc="lower right", fontsize=7.5, ncol=2)

    fig.tight_layout()
    fig.savefig(FIG / "fig4_step5_iso_lvk_bounds.png", dpi=300)
    plt.close(fig)


def main() -> None:
    fig1_love_closure()
    fig2_qnm_closure()
    fig3_horizon_geometry()
    fig4_step5_iso_lvk()
    print("Generated 4 hardened figures in figures/.")


if __name__ == "__main__":
    main()
