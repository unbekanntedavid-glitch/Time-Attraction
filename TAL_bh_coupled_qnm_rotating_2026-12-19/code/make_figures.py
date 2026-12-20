#!/usr/bin/env python3
"""Generate publication-grade 300 DPI figures for TAL_bh_coupled_qnm_rotating_2026-12-19.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
    "lines.linewidth": 1.8,
})

COLORS_S1 = {1.0: "#1f4e79", 1.5: "#2e8b57", 2.0: "#d95f02", 4.0: "#7570b3"}
LABELS_S1 = {1.0: r"$s_1^2 = 1.0$", 1.5: r"$s_1^2 = 1.5$", 2.0: r"$s_1^2 = 2.0$", 4.0: r"$s_1^2 = 4.0$"}


def load_data():
    with open(os.path.join(RES_DIR, "slow_rotation_bh.json"), encoding="utf-8") as fh:
        slow = json.load(fh)
    with open(os.path.join(RES_DIR, "coupled_axial_qnm.json"), encoding="utf-8") as fh:
        qnm = json.load(fh)
    prof = np.load(os.path.join(RES_DIR, "slow_rotation_profiles.npz"))
    wf = np.load(os.path.join(RES_DIR, "coupled_qnm_waveforms.npz"))
    return slow, qnm, prof, wf


def make_fig1(slow, prof):
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0), dpi=300)
    c14_grid = np.array(slow["c14_grid"])
    s1_grid = slow["s1_sq_grid"]
    sols = slow["solutions"]

    # (a) Radial frame-dragging ratio Om(r)/Om_Kerr(r) at c14 = 0.45
    ax = axes[0, 0]
    for s1sq in s1_grid:
        key = f"c14_0p45_s1sq_{s1sq:.1f}".replace(".", "p")
        r = prof[f"{key}_r"]
        Om = prof[f"{key}_Om"]
        Om_kerr = 2.0 / r**3
        mask = (r >= 2.0) & (r <= 12.0)
        ax.plot(r[mask], Om[mask] / Om_kerr[mask], color=COLORS_S1[s1sq], label=LABELS_S1[s1sq])
    ax.axhline(1.0, color="black", ls=":", lw=1.2, label="Kerr GR")
    ax.set_xlabel(r"Areal radius $r / M$")
    ax.set_ylabel(r"$\Omega(r) / \Omega_{\mathrm{Kerr}}(r)$")
    ax.set_title(r"(a) Frame-dragging profile at $c_{14} = 0.45$")
    ax.legend(loc="lower right", frameon=True)

    # (b) Horizon frame-dragging Om_MH/Kerr and spin-1 horizon r_s1/r_MH vs c14
    ax = axes[0, 1]
    for s1sq in s1_grid:
        rows = [x for x in sols if abs(x["s1_sq"] - s1sq) < 1e-9]
        rows.sort(key=lambda x: x["c14"])
        xs = [x["c14"] for x in rows]
        ys = [100.0 * (x["Om_MH_over_Kerr"] - 1.0) for x in rows]
        ax.plot(xs, ys, marker="o", ms=3.5, color=COLORS_S1[s1sq], label=LABELS_S1[s1sq])
    ax.axhline(0.0, color="black", ls=":", lw=1.1)
    ax.set_xlabel(r"Aether coupling $c_{14}$")
    ax.set_ylabel(r"$\Delta \Omega_{\mathrm{MH}} / \Omega_{\mathrm{Kerr}}$ (%)")
    ax.set_title(r"(b) Metric-horizon frame-dragging shift vs $(c_{14}, s_1^2)$")
    ax.legend(loc="lower left", frameon=True)

    # (c) O(chi) ISCO and Novikov-Thorne radiative efficiency susceptibility shifts
    ax = axes[1, 0]
    for s1sq in s1_grid:
        rows = [x for x in sols if abs(x["s1_sq"] - s1sq) < 1e-9]
        rows.sort(key=lambda x: x["c14"])
        xs = [x["c14"] for x in rows]
        ys_isco = [x["dr_isco_dchi_rel_Kerr_pct"] for x in rows]
        ys_eta = [x["deta_NT_dchi_rel_Kerr_pct"] for x in rows]
        ax.plot(xs, ys_isco, color=COLORS_S1[s1sq], ls="-", label=f"{LABELS_S1[s1sq]} (ISCO)")
        ax.plot(xs, ys_eta, color=COLORS_S1[s1sq], ls="--", alpha=0.75)
    ax.axhline(0.0, color="black", ls=":", lw=1.1)
    ax.set_xlabel(r"Aether coupling $c_{14}$")
    ax.set_ylabel(r"Relative shift vs Kerr GR (%)")
    ax.set_title(r"(c) $O(\chi)$ ISCO (solid) & NT efficiency (dashed) shifts")
    ax.legend(loc="lower left", frameon=True, ncol=2)

    # (d) O(chi) Equatorial EHT shadow centroid shift dD_sh / dchi
    ax = axes[1, 1]
    for s1sq in s1_grid:
        rows = [x for x in sols if abs(x["s1_sq"] - s1sq) < 1e-9]
        rows.sort(key=lambda x: x["c14"])
        xs = [x["c14"] for x in rows]
        ys = [x["dDsh_dchi_rel_Kerr_pct"] for x in rows]
        ax.plot(xs, ys, marker="s", ms=3.5, color=COLORS_S1[s1sq], label=LABELS_S1[s1sq])
    ax.axhline(0.0, color="black", ls=":", lw=1.1)
    ax.set_xlabel(r"Aether coupling $c_{14}$")
    ax.set_ylabel(r"$\Delta (dD_{\mathrm{sh}}/d\chi)$ vs Kerr GR (%)")
    ax.set_title(r"(d) $O(\chi)$ EHT shadow centroid shift vs $(c_{14}, s_1^2)$")
    ax.legend(loc="lower left", frameon=True)

    fig.suptitle(r"Slowly-Rotating $O(\chi)$ TAL–Einstein–Aether Black Hole Observables ($c_{13}=0, \alpha_2=0$)", fontsize=12, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(os.path.join(FIG_DIR, "fig1_slow_rotation_observables.png"), dpi=300)
    plt.close(fig)


def make_fig2(qnm, wf):
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1), dpi=300)

    # (a) 2-channel 1+1D waveform at c14=0.45, s1^2=1.0, ell=2 (grav init)
    ax = axes[0]
    t = wf["ell2_c045_s1_1p0_t"]
    y0 = np.abs(wf["ell2_c045_s1_1p0_y0"])
    y1 = np.abs(wf["ell2_c045_s1_1p0_y1"])
    ax.semilogy(t, np.maximum(y0, 1e-12), color="#1f4e79", label=r"Gravitational $|\Psi_{\mathrm{grav}}|$")
    ax.semilogy(t, np.maximum(y1, 1e-12), color="#d95f02", ls="--", label=r"Induced aether $|\Psi_{\mathrm{aeth}}|$")
    ax.set_xlim(15, 105)
    ax.set_ylim(1e-6, 1.0)
    ax.set_xlabel(r"Time $t / M$")
    ax.set_ylabel(r"Amplitude $|\Psi|$ at $r_* = 20M$")
    ax.set_title(r"(a) Coupled 2-channel ringdown ($c_{14}=0.45, s_1^2=1$)")
    ax.legend(loc="upper right", frameon=True)

    # (b) Gravitational ringdown comparison across s1^2 at c14=0.45 vs GR
    ax = axes[1]
    t0 = wf["ell2_c000_s1_1p0_t"]
    y0_gr = np.abs(wf["ell2_c000_s1_1p0_y0"])
    ax.semilogy(t0, np.maximum(y0_gr, 1e-12), color="black", ls=":", lw=1.6, label=r"Schwarzschild GR ($c_{14}=0$)")
    for s1sq in [1.0, 2.0, 4.0]:
        key = f"ell2_c045_s1_{s1sq:.1f}".replace(".", "p")
        ts = wf[f"{key}_t"]
        ys = np.abs(wf[f"{key}_y0"])
        ax.semilogy(ts, np.maximum(ys, 1e-12), color=COLORS_S1[s1sq], alpha=0.88, label=rf"$c_{{14}}=0.45$, {LABELS_S1[s1sq]}")
    ax.set_xlim(20, 92)
    ax.set_ylim(1e-5, 1.0)
    ax.set_xlabel(r"Time $t / M$ (or aether time $T/M$)")
    ax.set_ylabel(r"$|\Psi_{\mathrm{grav}}|$")
    ax.set_title(r"(b) Ringdown waveforms across $s_1^2$ ($\ell=2$)")
    ax.legend(loc="upper right", frameon=True)

    # (c) Kinetic mixing at photon sphere & aether-led QNM frequency vs c14
    ax = axes[2]
    rows = [r for r in qnm["coupled_spectral"] if r["ell"] == 2]
    for s1sq in [1.0, 1.5, 2.0, 4.0]:
        sub = sorted([r for r in rows if abs(r["s1_sq"] - s1sq) < 1e-9], key=lambda x: x["c14"])
        xs = [r["c14"] for r in sub]
        wa = [r["wR_aeth"] for r in sub]
        ax.plot(xs, wa, marker="o", ms=3.2, color=COLORS_S1[s1sq], label=rf"Aether-led ({LABELS_S1[s1sq]})")
    # Also plot gravitational-led at s1^2=1
    sub1 = sorted([r for r in rows if abs(r["s1_sq"] - 1.0) < 1e-9], key=lambda x: x["c14"])
    ax.plot([r["c14"] for r in sub1], [r["wR_grav"] for r in sub1], color="black", ls="-.", lw=1.8, label=r"Grav-led ($s_1^2=1.0$)")
    ax.set_xlabel(r"Aether coupling $c_{14}$")
    ax.set_ylabel(r"Real QNM frequency $\omega_R M$ ($\ell=2$)")
    ax.set_title(r"(c) Mode detuning & level repulsion ($\ell=2$)")
    ax.legend(loc="center right", frameon=True, fontsize=7.6)

    fig.suptitle(r"Coupled $2\times 2$ Metric–Aether Axial Ringdown Waveforms and Mode Spectrum", fontsize=11.8, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(FIG_DIR, "fig2_coupled_axial_waveforms.png"), dpi=300)
    plt.close(fig)


def make_fig3(qnm):
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.2), dpi=300)
    cpl = qnm["coupled_spectral"]
    dec = qnm["decoupled_benchmarks"]
    td = qnm["td_crosschecks"]

    # (a) ell=2 dwR (%) coupled vs decoupled
    ax = axes[0, 0]
    dec2 = sorted([r for r in dec if r["ell"] == 2], key=lambda x: x["c14"])
    ax.plot([r["c14"] for r in dec2], [r["dwR_geom_RW_pct"] for r in dec2], color="black", ls="--", lw=1.8, label="Decoupled RW (Zenodo 25430898)")
    ax.plot([r["c14"] for r in dec2], [r["dwR_frozen_00_pct"] for r in dec2], color="gray", ls=":", lw=1.7, label="Frozen aether (0,0) block")
    for s1sq in [1.0, 1.5, 2.0, 4.0]:
        sub = sorted([r for r in cpl if r["ell"] == 2 and abs(r["s1_sq"] - s1sq) < 1e-9], key=lambda x: x["c14"])
        ax.plot([r["c14"] for r in sub], [r["dwR_grav_vs_GR_pct"] for r in sub], marker="o", ms=3.3, color=COLORS_S1[s1sq], label=f"Coupled {LABELS_S1[s1sq]}")
    ax.axhline(0.0, color="black", lw=0.8, alpha=0.5)
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"$\Delta \omega_R / \omega_R^{\mathrm{GR}}$ (%)")
    ax.set_title(r"(a) $\ell = 2$ real frequency shift: level repulsion vs $s_1^2$")
    ax.legend(loc="lower left", frameon=True, fontsize=7.6)

    # (b) ell=2 dtau (%) coupled vs decoupled
    ax = axes[0, 1]
    ax.plot([r["c14"] for r in dec2], [r["dtau_geom_RW_pct"] for r in dec2], color="black", ls="--", lw=1.8, label="Decoupled RW (Zenodo 25430898)")
    ax.plot([r["c14"] for r in dec2], [r["dtau_frozen_00_pct"] for r in dec2], color="gray", ls=":", lw=1.7, label="Frozen aether (0,0) block")
    for s1sq in [1.0, 1.5, 2.0, 4.0]:
        sub = sorted([r for r in cpl if r["ell"] == 2 and abs(r["s1_sq"] - s1sq) < 1e-9], key=lambda x: x["c14"])
        ax.plot([r["c14"] for r in sub], [r["dtau_grav_vs_GR_pct"] for r in sub], marker="s", ms=3.3, color=COLORS_S1[s1sq], label=f"Coupled {LABELS_S1[s1sq]}")
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"$\Delta \tau_{220} / \tau_{220}^{\mathrm{GR}}$ (%)")
    ax.set_title(r"(b) $\ell = 2$ damping-time shift: robust $+3.4\%$ to $+4.3\%$ enhancement")
    ax.legend(loc="upper left", frameon=True, fontsize=7.6)

    # (c) ell=3 coupled vs decoupled (dwR and dtau)
    ax = axes[1, 0]
    dec3 = sorted([r for r in dec if r["ell"] == 3], key=lambda x: x["c14"])
    ax.plot([r["c14"] for r in dec3], [r["dwR_geom_RW_pct"] for r in dec3], color="black", ls="--", lw=1.6, label=r"Decoupled RW $\Delta\omega_R$")
    ax.plot([r["c14"] for r in dec3], [r["dtau_geom_RW_pct"] for r in dec3], color="black", ls=":", lw=1.6, label=r"Decoupled RW $\Delta\tau_{330}$")
    for s1sq in [1.0, 2.0, 4.0]:
        sub = sorted([r for r in cpl if r["ell"] == 3 and abs(r["s1_sq"] - s1sq) < 1e-9], key=lambda x: x["c14"])
        ax.plot([r["c14"] for r in sub], [r["dwR_grav_vs_GR_pct"] for r in sub], color=COLORS_S1[s1sq], ls="-", label=rf"Coupled $\Delta\omega_R$ ({LABELS_S1[s1sq]})")
        ax.plot([r["c14"] for r in sub], [r["dtau_grav_vs_GR_pct"] for r in sub], color=COLORS_S1[s1sq], ls="-.", alpha=0.85)
    ax.axhline(0.0, color="black", lw=0.8, alpha=0.5)
    ax.set_xlabel(r"$c_{14}$")
    ax.set_ylabel(r"Relative shift vs GR (%)")
    ax.set_title(r"(c) $\ell = 3$ coupled $\Delta\omega_R$ (solid) & $\Delta\tau_{330}$ (dash-dot)")
    ax.legend(loc="center left", frameon=True, fontsize=7.4)

    # (d) Method 1 (Spectral) vs Method 2 (1+1D TD Matrix-Pencil) cross-check residuals
    ax = axes[1, 1]
    labels = [f"l={r['ell']}\nc={r['c14']:.2f}\ns1²={r['s1_sq']:.1f}" for r in td]
    x_pos = np.arange(len(td))
    wR_pct = [100.0 * r["rel_diff_wR"] for r in td]
    wI_pct = [100.0 * r["rel_diff_wI"] for r in td]
    w = 0.36
    ax.bar(x_pos - w / 2, wR_pct, width=w, color="#1f4e79", label=r"$|\Delta\omega_R|/\omega_R$ (%)")
    ax.bar(x_pos + w / 2, wI_pct, width=w, color="#d95f02", label=r"$|\Delta\omega_I|/|\omega_I|$ (%)")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 15.0)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels, fontsize=7.0)
    ax.set_ylabel("Spectral vs 1+1D TD discrepancy (%)")
    ax.set_title("(d) Independent Method 1 vs Method 2 cross-check")
    ax.legend(loc="upper left", frameon=True)

    fig.suptitle(r"Coupled $2\times 2$ vs Decoupled-Aether Axial QNM Shifts and Dual-Method Verification", fontsize=12, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.955])
    fig.savefig(os.path.join(FIG_DIR, "fig3_coupled_vs_decoupled_qnm.png"), dpi=300)
    plt.close(fig)


def make_fig4(qnm):
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=300)

    # (a) 2D (c14, c1) parameter plane
    ax = axes[0]
    c14_v = np.logspace(-6, np.log10(0.49), 200)
    # Forbidden Cherenkov/ghost region c1 < c14
    ax.fill_between(c14_v, 1e-7, c14_v, color="#cccccc", alpha=0.55, label=r"Forbidden ($s_1^2 = c_1/c_{14} < 1$)")
    for s1sq in [1.0, 1.5, 2.0, 4.0]:
        ax.loglog(c14_v, s1sq * c14_v, color=COLORS_S1[s1sq], ls="-", lw=1.4, label=LABELS_S1[s1sq])

    # Vertical constraint lines on c14
    bounds = [
        (5.14e-6, "#8b0000", "-", r"PSR J0737-3039A/B ($c_{14}<5.1\times 10^{-6}$)"),
        (1.30e-5, "#d95f02", "--", r"ET-D/CE BNS ($c_{14}<1.3\times 10^{-5}$)"),
        (0.011, "#2e8b57", "-.", r"LISA ringdown ($c_{14}\lesssim 0.011$)"),
        (0.034, "#7570b3", ":", r"GW170817 BNS ($c_{14}<0.034$)"),
        (0.11, "#1f4e79", "--", r"ET/CE ringdown ($c_{14}\lesssim 0.11$)"),
    ]
    for xv, col, ls, lbl in bounds:
        ax.axvline(xv, color=col, ls=ls, lw=1.7, label=lbl)

    ax.set_xlim(1e-6, 0.5)
    ax.set_ylim(1e-6, 2.0)
    ax.set_xlabel(r"$c_{14} = c_1 + c_4$")
    ax.set_ylabel(r"$c_1 = s_1^2 c_{14}$")
    ax.set_title(r"(a) Viable $(c_{14}, c_1)$ parameter plane ($c_{13}=0, \alpha_2=0$)")
    ax.legend(loc="lower right", frameon=True, fontsize=6.9, ncol=1)

    # (b) Horizontal bar hierarchy of c14 reach across regimes
    ax = axes[1]
    regimes = [
        "EHT shadow (Sgr A* / M87*)",
        "LVK O4 ringdown",
        "ET/CE ringdown (coupled ωR & τ220)",
        "GW170817 BNS inspiral",
        "LISA SMBH ringdown (coupled ωR & τ220)",
        "ET-D/CE BNS inspiral (1.60+1.20)",
        "Double Pulsar PSR J0737-3039A/B",
    ]
    # Note: at s1^2=1.0, |dwR/dc14| ~ 8.2%/1 = 0.082, |dtau/dc14| ~ 9.6%/1 = 0.096
    # So 1% ET/CE ringdown precision reaches c14 ~ 0.10-0.12 (both wR and tau); 0.1% LISA reaches c14 ~ 0.010-0.012
    vals = [0.50, 0.50, 0.104, 0.0342, 0.0104, 1.30e-5, 5.14e-6]
    cols = ["#888888", "#666666", "#1f4e79", "#7570b3", "#2e8b57", "#d95f02", "#8b0000"]
    y_pos = np.arange(len(regimes))
    ax.barh(y_pos, vals, color=cols, alpha=0.88, height=0.62)
    ax.set_xscale("log")
    ax.set_xlim(1e-6, 1.5)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(regimes, fontsize=8.2)
    ax.invert_yaxis()
    for i, v in enumerate(vals):
        txt = "unconstrained (<0.5)" if v >= 0.49 else f"< {v:.2e}" if v < 1e-2 else f"≲ {v:.3f}"
        ax.text(min(v * 1.15, 0.65), i, txt, va="center", fontsize=7.8, fontweight="bold")
    ax.set_xlabel(r"Upper bound / sensitivity reach on $c_{14}$")
    ax.set_title("(b) Multi-regime constraint & sensitivity hierarchy")

    fig.suptitle(r"Multi-Regime $(c_{14}, c_1)$ Constraints: Ringdown Coupling vs Binary Inspirals & Pulsars", fontsize=11.6, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(os.path.join(FIG_DIR, "fig4_multiregime_c14_c1_hierarchy.png"), dpi=300)
    plt.close(fig)


def main():
    slow, qnm, prof, wf = load_data()
    make_fig1(slow, prof)
    make_fig2(qnm, wf)
    make_fig3(qnm)
    make_fig4(qnm)
    print("Generated all 4 figures in", FIG_DIR)


if __name__ == "__main__":
    main()
