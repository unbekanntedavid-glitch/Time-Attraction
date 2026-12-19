#!/usr/bin/env python3
"""make_figures.py — Generate all 4 publication figures (PDF + PNG, 300 DPI) for the
TAL nonlinear metric backreaction and time-evolution package.

Outputs (relative to package root):
  figures/fig1_backreaction_shifts.{pdf,png}
  figures/fig2_convergence_and_crosscheck.{pdf,png}
  figures/fig3_nonlinear_waveforms.{pdf,png}
  figures/fig4_grid_convergence_3level.{pdf,png}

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

C_KM_MS = 299.792458

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "lines.linewidth": 1.7,
    "figure.dpi": 150,
})

COLORS = {"SLy4": "#1b4f72", "BSk24": "#b03a2e", "DD2": "#1e8449"}
MARKERS = {"SLy4": "o", "BSk24": "s", "DD2": "^"}


def save_fig(fig, name):
    fig.savefig(os.path.join(FIG_DIR, f"{name}.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, f"{name}.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {name}.{{pdf,png}}")


def make_fig1():
    with open(os.path.join(RES_DIR, "static_backreaction_scan.json")) as f:
        data = json.load(f)["rows"]

    fig, axes = plt.subplots(2, 2, figsize=(9.6, 7.2), sharex=True)
    panels = [
        (axes[0, 0], "dM_over_M", r"$|\Delta M / M_{\mathrm{GR}}|$", True),
        (axes[0, 1], "dR_over_R", r"$|\Delta R_J / R_{\mathrm{GR}}|$", True),
        (axes[1, 0], "dI_over_I", r"$|\Delta I / I_{\mathrm{GR}}|$", True),
        (axes[1, 1], "Q_s_km", r"Scalar charge $|Q_s|$ [km]", False),
    ]
    for ax, key, ylabel, is_abs in panels:
        for eos in ["SLy4", "BSk24", "DD2"]:
            for M_tgt, ls, ms in [(1.4, "-", 4.5), (2.0, "--", 3.5)]:
                rows = [r for r in data if r["eos"] == eos and r["M_gr_msun"] == M_tgt and r["regime"] == "coupled_scan"]
                rows.sort(key=lambda x: x["kappa"])
                ks = np.array([r["kappa"] for r in rows])
                ys = np.abs(np.array([r[key] for r in rows]))
                lbl = f"{eos} ({M_tgt:.1f} $M_\\odot$)"
                ax.loglog(ks, ys, linestyle=ls, marker=MARKERS[eos], markersize=ms,
                          color=COLORS[eos], label=lbl)
        ax.set_ylabel(ylabel)
        ax.axvline(3.7396568e-6, color="0.45", ls=":", lw=1.1)

    axes[0, 0].set_title("ADM Mass Backreaction Shift")
    axes[0, 1].set_title("Jordan-Frame Radius Backreaction Shift")
    axes[1, 0].set_title("Moment of Inertia Backreaction Shift")
    axes[1, 1].set_title("Asymptotic Scalar Charge $Q_s$")
    axes[1, 0].set_xlabel(r"Coupling strength $\kappa = c_0 x = c_{14}$")
    axes[1, 1].set_xlabel(r"Coupling strength $\kappa = c_0 x = c_{14}$")
    axes[0, 0].legend(ncol=2, loc="upper left", framealpha=0.92)
    axes[0, 0].text(5.2e-6, 1.5e-7, r"$x_{\mathrm{TAL}}$", fontsize=8, color="0.35")
    fig.suptitle("Self-Consistent Nonlinear Metric Backreaction Shifts Across Nuclear EOSs", y=0.995, fontsize=11.5)
    fig.tight_layout()
    save_fig(fig, "fig1_backreaction_shifts")


def make_fig2():
    with open(os.path.join(RES_DIR, "weak_coupling_convergence.json")) as f:
        wc = json.load(f)["rows"]
    with open(os.path.join(RES_DIR, "solver_crosscheck_m1_m2.json")) as f:
        cc = json.load(f)["rows"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.3))

    # Panel A: Weak-coupling convergence to linear test-field solver
    for eos in ["SLy4", "BSk24", "DD2"]:
        for M_tgt, ls in [(1.4, "-"), (2.0, "--")]:
            rows = [r for r in wc if r["eos"] == eos and r["M_gr_msun"] == M_tgt]
            rows.sort(key=lambda x: x["kappa"])
            ks = np.array([r["kappa"] for r in rows])
            errs = np.array([r["rel_diff_Qs"] for r in rows])
            ax1.loglog(ks, errs, linestyle=ls, marker=MARKERS[eos], markersize=4.2,
                       color=COLORS[eos], label=f"{eos} ({M_tgt:.1f} $M_\\odot$)")
    k_ref = np.array([1e-6, 1e-1])
    ax1.loglog(k_ref, 0.85 * k_ref, "k:", lw=1.2, label=r"$O(\kappa)$ reference")
    ax1.axhline(1e-4, color="#7d3c98", ls="-.", lw=1.1, label=r"$10^{-4}$ threshold")
    ax1.set_xlabel(r"Coupling strength $\kappa$")
    ax1.set_ylabel(r"$|Q_s^{\mathrm{NL}}/\alpha_0 - Q_s^{\mathrm{lin}}| / |Q_s^{\mathrm{lin}}|$")
    ax1.set_title("Weak-Coupling Limit vs Linear Test-Field Solver")
    ax1.legend(loc="lower right", ncol=2, fontsize=7.5)

    # Panel B: Independent Method 1 vs Method 2 cross-check residuals
    short_lbl = lambda s: "scal." if s.startswith("spont") else s.split("_")[0]
    labels = [f"{r['eos']}\n{r['M_gr_msun']:.1f}$M_\\odot$\n({short_lbl(r['label'])})" for r in cc]
    x = np.arange(len(cc))
    w = 0.25
    ax2.bar(x - w, [r["rel_M"] for r in cc], width=w, color="#1b4f72", label=r"$\delta M / M$")
    ax2.bar(x,     [r["rel_R"] for r in cc], width=w, color="#1e8449", label=r"$\delta R_J / R_J$")
    ax2.bar(x + w, [r["rel_Q"] for r in cc], width=w, color="#b03a2e", label=r"$\delta Q_s / Q_s$")
    ax2.set_yscale("log")
    ax2.set_ylim(1e-13, 1e-6)
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=7.2)
    ax2.set_ylabel("Relative discrepancy (Method 1 vs Method 2)")
    ax2.set_title("Shooting (DOP853) vs Global Collocation BVP")
    ax2.legend(loc="upper left", fontsize=8)

    fig.tight_layout()
    save_fig(fig, "fig2_convergence_and_crosscheck")


def make_fig3():
    wf = np.load(os.path.join(RES_DIR, "waveforms_evolution.npz"))
    fig, axes = plt.subplots(2, 2, figsize=(10.0, 6.8))

    # (0,0) ell = 0 stable weak vs strong coupling
    ax = axes[0, 0]
    ax.plot(wf["t_l0_b1"] / C_KM_MS, wf["phi_l0_b1"] * 1e3, color="#1b4f72", label=r"TAL $b_1$ (weak)")
    ax.plot(wf["t_l0_k01"] / C_KM_MS, wf["phi_l0_k01"] * 1e3, color="#b03a2e", ls="--", label=r"Strong ($\kappa=0.1$)")
    ax.set_title(r"Radial ($\ell = 0$) Stable QNM Ringing ($r_{\mathrm{ext}}=25$ km)")
    ax.set_xlabel("Time $t$ [ms]")
    ax.set_ylabel(r"$\delta\phi(t, r_{\mathrm{ext}}) \times 10^3$")
    ax.legend()

    # (0,1) ell = 0 tachyonic instability -> nonlinear saturation
    ax = axes[0, 1]
    ax.plot(wf["t_l0_tach"] / C_KM_MS, np.abs(wf["phi_core_l0_tach"]), color="#8e44ad", label=r"$|\delta\phi(t, 3\,\mathrm{km})|$ ($\beta=-7.5$)")
    ax.set_yscale("log")
    ax.set_title(r"Radial ($\ell = 0$) Tachyonic Growth & Nonlinear Saturation")
    ax.set_xlabel("Time $t$ [ms]")
    ax.set_ylabel(r"$|\delta\phi_{\mathrm{core}}|$")
    ax.legend(loc="lower right")

    # (1,0) ell = 1 stable weak, strong, and centrifugally stabilized beta = -5.5
    ax = axes[1, 0]
    ax.plot(wf["t_l1_b1"] / C_KM_MS, wf["u_l1_b1"] * 1e3, color="#1b4f72", label=r"TAL $b_1$ (weak)")
    ax.plot(wf["t_l1_k01"] / C_KM_MS, wf["u_l1_k01"] * 1e3, color="#b03a2e", ls="--", label=r"Strong ($\kappa=0.1$)")
    ax.plot(wf["t_l1_m55"] / C_KM_MS, wf["u_l1_m55"] * 1e3, color="#1e8449", ls=":", lw=2.0, label=r"$\beta=-5.5$ (stabilized)")
    ax.set_title(r"Dipolar ($\ell = 1$) Stable & Centrifugally Stabilized Modes")
    ax.set_xlabel("Time $t$ [ms]")
    ax.set_ylabel(r"$u_1(t, r_{\mathrm{ext}}) \times 10^3$ [km]")
    ax.legend()

    # (1,1) ell = 1 strong tachyonic instability (beta = -20) -> nonlinear saturation
    ax = axes[1, 1]
    ax.plot(wf["t_l1_m20"] / C_KM_MS, np.abs(wf["u_core_l1_m20"]), color="#d35400", label=r"$|\delta\phi_1(t, 5\,\mathrm{km})|$ ($\beta=-20$)")
    ax.set_yscale("log")
    ax.set_title(r"Dipolar ($\ell = 1$) Instability & Nonlinear Saturation")
    ax.set_xlabel("Time $t$ [ms]")
    ax.set_ylabel(r"$|\delta\phi_{1,\mathrm{core}}|$")
    ax.legend(loc="lower right")

    fig.suptitle(r"Nonlinear Time Evolution on Self-Consistent SLy4 ($1.4\,M_\odot$) Backgrounds", y=0.995, fontsize=11.5)
    fig.tight_layout()
    save_fig(fig, "fig3_nonlinear_waveforms")


def make_fig4():
    wf = np.load(os.path.join(RES_DIR, "waveforms_evolution.npz"))
    with open(os.path.join(RES_DIR, "grid_convergence_3level.json")) as f:
        cv = json.load(f)

    fig, axes = plt.subplots(2, 2, figsize=(10.0, 6.8))
    c_map = {200: "#b03a2e", 400: "#1b4f72", 800: "#1e8449"}

    # (0,0) Hamiltonian constraint vs time
    ax = axes[0, 0]
    for Nv in [200, 400, 800]:
        ax.semilogy(wf[f"t_c{Nv}"] / C_KM_MS, wf[f"H_c{Nv}"] + 1e-16, color=c_map[Nv], label=f"$N={Nv}$ ($\\Delta r={80.0/Nv:.1f}$ km)")
    ax.set_title(r"Hamiltonian Constraint $\|\mathcal{H}\|_{L^2}(t)$")
    ax.set_xlabel("Time $t$ [ms]")
    ax.set_ylabel(r"$\|\mathcal{H}\|_{L^2}$")
    ax.legend()

    # (0,1) Momentum constraint vs time
    ax = axes[0, 1]
    for Nv in [200, 400, 800]:
        t_arr = wf[f"t_c{Nv}"][2:] / C_KM_MS
        m_arr = wf[f"M_c{Nv}"][2:]
        ax.semilogy(t_arr, m_arr + 1e-16, color=c_map[Nv], label=f"$N={Nv}$")
    ax.set_title(r"Momentum Constraint $\|\mathcal{M}_r\|_{L^2}(t)$")
    ax.set_xlabel("Time $t$ [ms]")
    ax.set_ylabel(r"$\|\mathcal{M}_r\|_{L^2}$")
    ax.legend()

    # (1,0) Total energy conservation vs time
    ax = axes[1, 0]
    for Nv in [200, 400, 800]:
        ax.semilogy(wf[f"t_c{Nv}"][1:] / C_KM_MS, wf[f"E_c{Nv}"][1:] + 1e-16, color=c_map[Nv], label=f"$N={Nv}$")
    ax.set_title(r"Total Energy Conservation $|\Delta E(t) / E_0|$")
    ax.set_xlabel("Time $t$ [ms]")
    ax.set_ylabel(r"$|E_{\mathrm{int}}(t) + E_{\mathrm{rad}}(t) - E_0| / E_0$")
    ax.legend()

    # (1,1) Log-log convergence scaling vs dr
    ax = axes[1, 1]
    drs = np.array(cv["dr_km"])
    ax.loglog(drs, cv["H_l2_max"], "o-", color="#1b4f72", label=f"$\\|\\mathcal{{H}}\\|_{{L^2}}$ ($p={cv['order_H'][1]:.2f}$)")
    ax.loglog(drs, cv["M_l2_max"], "s-", color="#b03a2e", label=f"$\\|\\mathcal{{M}}_r\\|_{{L^2}}$ ($p={cv['order_M'][1]:.2f}$)")
    ax.loglog(drs, cv["E_rel_max"], "^-", color="#1e8449", label=f"$|\\Delta E / E_0|$ ($p={cv['order_E'][1]:.2f}$)")
    # O(dr^2) slope reference lines
    ax.loglog(drs, cv["H_l2_max"][0] * (drs / drs[0])**2, "k:", lw=1.1, label=r"$O(\Delta r^2)$ slope")
    ax.set_title("3-Level Spatial Grid Convergence Scaling")
    ax.set_xlabel(r"Grid spacing $\Delta r$ [km]")
    ax.set_ylabel("Max residual over evolution")
    ax.legend(fontsize=8)

    fig.suptitle(r"3-Level Grid Convergence ($N=200, 400, 800$; RK4 + KO4, $\mathrm{CFL}=0.25$)", y=0.995, fontsize=11.5)
    fig.tight_layout()
    save_fig(fig, "fig4_grid_convergence_3level")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("All 4 figures generated successfully.")
