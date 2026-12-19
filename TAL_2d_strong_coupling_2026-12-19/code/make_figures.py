#!/usr/bin/env python3
"""make_figures.py — Publication figures (PDF + 300 DPI PNG) from real results/*.json data.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "lines.linewidth": 1.8,
})

COLORS = {"SLy4": "#1f4e79", "BSk24": "#c0392b", "DD2": "#1e8449"}
MARKERS = {"SLy4": "o", "BSk24": "s", "DD2": "^"}


def save_both(fig, stem):
    fig.savefig(os.path.join(FIG_DIR, f"{stem}.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, f"{stem}.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig1():
    with open(os.path.join(RES_DIR, "strong_coupling_642Hz.json"), encoding="utf-8") as fh:
        rows = json.load(fh)["rows"]

    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.6))
    for eos in ["SLy4", "BSk24", "DD2"]:
        sub = [r for r in rows if r["eos"] == eos]
        xs = np.array([r["x_scale"] for r in sub])
        dM = np.array([abs(r["dM_over_M_fixed_Hc"]) for r in sub])
        dR = np.array([100.0 * r["dR_over_R_fixed_M"] for r in sub])
        dI = np.array([100.0 * r["dI_over_I_fixed_M"] for r in sub])
        g2 = np.array([r["GRV2"] for r in sub])
        g3 = np.array([r["GRV3"] for r in sub])

        axs[0, 0].loglog(xs, dM, marker=MARKERS[eos], color=COLORS[eos], ms=4.5, label=eos)
        axs[0, 1].semilogx(xs, dR, marker=MARKERS[eos], color=COLORS[eos], ms=4.5, label=eos)
        axs[1, 0].semilogx(xs, dI, marker=MARKERS[eos], color=COLORS[eos], ms=4.5, label=eos)
        axs[1, 1].loglog(xs, g2, marker=MARKERS[eos], color=COLORS[eos], ms=4.5, ls="-", label=f"{eos} GRV2")
        axs[1, 1].loglog(xs, g3, marker=MARKERS[eos], color=COLORS[eos], ms=3.5, ls="--", alpha=0.75, label=f"{eos} GRV3")

    axs[0, 0].set_xlabel(r"Coupling multiplier $x_{\mathrm{scale}}$")
    axs[0, 0].set_ylabel(r"$|\Delta M / M|$ (fixed $H_c, r_p/r_e$)")
    axs[0, 0].set_title(r"(a) Gravitational mass backreaction at $642\ \mathrm{Hz}$")
    axs[0, 0].legend(loc="upper left")

    axs[0, 1].set_xlabel(r"Coupling multiplier $x_{\mathrm{scale}}$")
    axs[0, 1].set_ylabel(r"$\Delta R_{\mathrm{eq}} / R_{\mathrm{eq}}\ (\%)$ (fixed $M=1.4\,M_\odot$)")
    axs[0, 1].set_title(r"(b) Equatorial radius contraction at $642\ \mathrm{Hz}$")
    axs[0, 1].axhline(0.0, color="k", lw=0.7, ls=":")
    axs[0, 1].legend(loc="lower left")

    axs[1, 0].set_xlabel(r"Coupling multiplier $x_{\mathrm{scale}}$")
    axs[1, 0].set_ylabel(r"$\Delta I / I\ (\%)$ (fixed $M=1.4\,M_\odot$)")
    axs[1, 0].set_title(r"(c) Moment of inertia shift & sign reversal at $642\ \mathrm{Hz}$")
    axs[1, 0].axhline(0.0, color="k", lw=0.7, ls=":")
    axs[1, 0].legend(loc="upper left")

    axs[1, 1].set_xlabel(r"Coupling multiplier $x_{\mathrm{scale}}$")
    axs[1, 1].set_ylabel(r"2D Virial residuals (GRV2, GRV3)")
    axs[1, 1].set_title(r"(d) Coupled 2D virial identities (incl. $T^{(\phi+\mathrm{ae})}_{\mu\nu}$)")
    axs[1, 1].axhline(1e-4, color="gray", lw=0.9, ls=":")
    axs[1, 1].legend(ncol=2, fontsize=7.5, loc="upper left")

    fig.tight_layout()
    save_both(fig, "fig1_strong_coupling_backreaction")


def make_fig2():
    with open(os.path.join(RES_DIR, "strong_coupling_spin_sequences.json"), encoding="utf-8") as fh:
        spin_rows = json.load(fh)["rows"]
    with open(os.path.join(RES_DIR, "strong_coupling_642Hz.json"), encoding="utf-8") as fh:
        s1_data = json.load(fh)
        s1_rows = s1_data["rows"]

    fig, axs = plt.subplots(1, 2, figsize=(11.0, 4.4))

    # Panel (a): SLy4 & DD2 spin sequences across weak (xs=1) vs strong (xs=1e4, 3e4, 1e5)
    ls_map = {1.0: "-", 1e4: "--", 3e4: "-.", 1e5: ":"}
    lbl_map = {1.0: r"$x_{\mathrm{scale}}=1$ (weak ref)", 1e4: r"$x_{\mathrm{scale}}=10^4$", 3e4: r"$x_{\mathrm{scale}}=3\times 10^4$", 1e5: r"$x_{\mathrm{scale}}=10^5$"}
    for eos in ["SLy4", "BSk24", "DD2"]:
        for xs in [1.0, 3e4, 1e5]:
            sub = [r for r in spin_rows if r["eos"] == eos and abs(r["x_scale"] - xs) < 1e-6 and r["freq_Hz"] > 0]
            f_arr = np.array([r["freq_Hz"] for r in sub])
            a2_norm = np.array([r["alpha2hat_signed"] / r["x_scale"] * 1e6 for r in sub])
            lbl = f"{eos} ({lbl_map[xs]})" if eos == "SLy4" or xs == 1.0 else None
            axs[0].plot(f_arr, a2_norm, color=COLORS[eos], ls=ls_map[xs], marker=MARKERS[eos], ms=4, label=lbl)

    axs[0].axhline(0.0, color="k", lw=0.8, ls=":")
    axs[0].set_xlabel(r"Spin frequency $f\ (\mathrm{Hz})$")
    axs[0].set_ylabel(r"Normalized $\hat{\alpha}_2 / x_{\mathrm{scale}}\ (\times 10^{-6})$")
    axs[0].set_title(r"(a) Weak vs strong-coupling $\hat{\alpha}_2(f)/x_{\mathrm{scale}}$ up to $\sim 0.95\,f_K$")
    axs[0].legend(fontsize=7.8, loc="center left")

    # Panel (b): Signed alpha2hat / x_scale vs x_scale at 642 Hz
    for eos in ["SLy4", "BSk24", "DD2"]:
        sub = [r for r in s1_rows if r["eos"] == eos]
        xs = np.array([r["x_scale"] for r in sub])
        a2n = np.array([r["alpha2hat_signed"] / r["x_scale"] * 1e6 for r in sub])
        axs[1].semilogx(xs, a2n, color=COLORS[eos], marker=MARKERS[eos], ms=4.5, label=eos)

    axs[1].axhline(0.0, color="k", lw=0.8, ls=":")
    axs[1].set_xlabel(r"Coupling multiplier $x_{\mathrm{scale}}$")
    axs[1].set_ylabel(r"Signed $\hat{\alpha}_2 / x_{\mathrm{scale}}\ (\times 10^{-6})$ at $642\ \mathrm{Hz}$")
    axs[1].set_title(r"(b) Nonlinear enhancement & zero-crossing at strong coupling")
    axs[1].legend(loc="lower left")

    fig.tight_layout()
    save_both(fig, "fig2_alpha2hat_strong_spin")


def make_fig3():
    with open(os.path.join(RES_DIR, "stability_2d_rotating.json"), encoding="utf-8") as fh:
        rows = json.load(fh)["rows"]

    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.2))

    # Panel (a): Growth rate Im(omega) [s^-1] vs f for u1 (m=0 odd dashed, m=1 solid) and b1 (0)
    for eos in ["SLy4", "BSk24", "DD2"]:
        sub_u = [r for r in rows if r["scan"] == "spin" and r["eos"] == eos and r["set_label"] == "u1"]
        f_arr = np.array([r["freq_Hz"] for r in sub_u])
        sig_m0 = np.array([r["m0_odd_sigma_s"] * 1e-4 for r in sub_u])
        sig_m1 = np.array([r["m1_im_omega_s"] * 1e-4 for r in sub_u])
        axs[0].plot(f_arr, sig_m0, color=COLORS[eos], ls="--", marker=MARKERS[eos], ms=4, alpha=0.8, label=f"{eos} $m=0$ (u1)")
        axs[0].plot(f_arr, sig_m1, color=COLORS[eos], ls="-", marker=MARKERS[eos], ms=4.5, label=f"{eos} $m=1$ (u1)")
    axs[0].axhline(0.0, color="k", lw=1.2, ls=":", label="b1 (all EOS: stable)")
    axs[0].set_xlabel(r"Spin frequency $f\ (\mathrm{Hz})$")
    axs[0].set_ylabel(r"Growth rate $\mathrm{Im}(\omega)\ (10^4\ \mathrm{s}^{-1})$")
    axs[0].set_title(r"(a) Rotational suppression of $m=0$ & $m=1$ modes")
    axs[0].legend(fontsize=7.3, ncol=2, loc="upper right")

    # Panel (b): |Re(omega)| [10^4 s^-1] for m=1 vs f (gyroscopic splitting)
    for eos in ["SLy4", "BSk24", "DD2"]:
        sub_u = [r for r in rows if r["scan"] == "spin" and r["eos"] == eos and r["set_label"] == "u1"]
        f_arr = np.array([r["freq_Hz"] for r in sub_u])
        re_m1 = np.array([abs(r["m1_re_omega_s"]) * 1e-4 for r in sub_u])
        axs[1].plot(f_arr, re_m1, color=COLORS[eos], marker=MARKERS[eos], ms=4.5, label=f"{eos} $m=1$ (u1)")
    axs[1].set_xlabel(r"Spin frequency $f\ (\mathrm{Hz})$")
    axs[1].set_ylabel(r"Pattern frequency $|\mathrm{Re}(\omega)|\ (10^4\ \mathrm{s}^{-1})$")
    axs[1].set_title(r"(b) Gyroscopic frequency splitting of $m=1$ mode")
    axs[1].legend(loc="upper left")

    # Panel (c): Coupling scan at 642 Hz: u1 m=0 & m=1 growth rates + inset/twin axis for m=0 turning-point margin
    ax2 = axs[2].twinx()
    for eos in ["SLy4", "BSk24", "DD2"]:
        sub_u = [r for r in rows if r["scan"] == "coupling_642Hz" and r["eos"] == eos and r["set_label"] == "u1"]
        xs = np.array([r["x_scale"] for r in sub_u])
        sig_m1 = np.array([r["m1_im_omega_s"] * 1e-4 for r in sub_u])
        axs[2].semilogx(xs, sig_m1, color=COLORS[eos], marker=MARKERS[eos], ms=4.5, ls="-", label=f"{eos} $m=1$ Im($\\omega$)")

        sub_b = [r for r in rows if r["scan"] == "coupling_642Hz" and r["eos"] == eos and r["set_label"] == "b1"]
        xs_b = np.array([r["x_scale"] for r in sub_b])
        tp_b = np.array([r["dlnM_dlnrhoc_J"] for r in sub_b])
        ax2.semilogx(xs_b, tp_b, color=COLORS[eos], ls=":", marker="x", ms=4, alpha=0.8)

    axs[2].set_xlabel(r"Coupling multiplier $x_{\mathrm{scale}}$ ($642\ \mathrm{Hz}$)")
    axs[2].set_ylabel(r"u1 $m=1$ growth rate $(10^4\ \mathrm{s}^{-1})$")
    ax2.set_ylabel(r"b1 turning-point $(\partial\ln M/\partial\ln\rho_c)_J$ (dotted)", color="gray")
    axs[2].set_title(r"(c) Strong-coupling stability & turning-point margin")
    axs[2].legend(loc="upper left", fontsize=7.8)

    fig.tight_layout()
    save_both(fig, "fig3_dynamical_stability_2d")


def make_fig4():
    with open(os.path.join(RES_DIR, "validation_2d_strong.json"), encoding="utf-8") as fh:
        val = json.load(fh)

    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.1))

    # Panel (a): Weak-coupling recovery & Spherical vs LORENE coordinate xcheck
    wc = val["weak_coupling_recovery"]
    cx = val["coordinate_xcheck"]
    labels = [f"{r['eos']}\nweak rec." for r in wc] + [f"Sph/LOR\nxs={int(r['x_scale'])}" for r in cx]
    diffs = [r["rel_diff"] * 100.0 for r in wc] + [r["rel_diff"] * 100.0 for r in cx]
    bar_colors = [COLORS[r["eos"]] for r in wc] + ["#7d3c98", "#af7ac5"]
    x_pos = np.arange(len(labels))
    axs[0].bar(x_pos, diffs, color=bar_colors, alpha=0.85, edgecolor="k", lw=0.6)
    axs[0].axhline(0.1, color="crimson", ls="--", lw=1.0, label="0.1% weak-recovery target")
    axs[0].set_yscale("log")
    axs[0].set_xticks(x_pos)
    axs[0].set_xticklabels(labels, fontsize=8)
    axs[0].set_ylabel(r"Relative difference $(\%)$")
    axs[0].set_title(r"(a) Weak recovery & coordinate cross-check")
    axs[0].legend(fontsize=7.8, loc="upper left")

    # Panel (b): KEH equilibrium grid convergence at SLy4 642 Hz, x_scale = 3e4
    eq = val["equilibrium_grid_convergence"]
    ns = np.array([r["Ns"] for r in eq])
    req_ref = eq[-1]["R_eq_km"]
    i_ref = eq[-1]["I_km3"]
    err_R = np.array([max(abs(r["R_eq_km"] - req_ref) / req_ref, 1e-7) for r in eq[:-1]])
    err_I = np.array([max(abs(r["I_km3"] - i_ref) / i_ref, 1e-7) for r in eq[:-1]])
    g2 = np.array([r["GRV2"] for r in eq])
    g3 = np.array([r["GRV3"] for r in eq])
    axs[1].semilogy(ns[:-1], err_R, "o-", color="#1f4e79", label=r"$|\Delta R_{\mathrm{eq}}/R_{\mathrm{eq}}|$ vs finest")
    axs[1].semilogy(ns[:-1], err_I, "s-", color="#c0392b", label=r"$|\Delta I/I|$ vs finest")
    axs[1].semilogy(ns, g2, "^--", color="#1e8449", label="GRV2")
    axs[1].semilogy(ns, g3, "d:", color="#d35400", label="GRV3")
    axs[1].set_xlabel(r"KEH radial grid size $N_s$")
    axs[1].set_ylabel(r"Relative error / virial residual")
    axs[1].set_title(r"(b) 2D KEH grid convergence ($x_{\mathrm{scale}}=3\times 10^4$)")
    axs[1].legend(fontsize=7.8, loc="lower left")

    # Panel (c): GLL-SEM stability grid convergence at SLy4 642 Hz, u1
    sc = val["stability_grid_convergence"]
    ndof_lbl = [f"({r['n_el_in']},{r['n_el_out']})\np={r['p_r']},N={r['N_th']}" for r in sc[:-1]]
    ref_m0 = sc[-1]["m0_odd_omega2"]
    ref_re = sc[-1]["m1_re_omega_km"]
    ref_im = sc[-1]["m1_im_omega_km"]
    e_m0 = [abs(r["m0_odd_omega2"] - ref_m0) / abs(ref_m0) for r in sc[:-1]]
    e_re = [abs(r["m1_re_omega_km"] - ref_re) / abs(ref_re) for r in sc[:-1]]
    e_im = [abs(r["m1_im_omega_km"] - ref_im) / abs(ref_im) for r in sc[:-1]]
    xp = np.arange(len(ndof_lbl))
    axs[2].semilogy(xp, e_m0, "o-", color="#1f4e79", label=r"$m=0$ odd $\omega^2$")
    axs[2].semilogy(xp, e_re, "s-", color="#c0392b", label=r"$m=1$ $\mathrm{Re}(\omega)$")
    axs[2].semilogy(xp, e_im, "^-", color="#1e8449", label=r"$m=1$ $\mathrm{Im}(\omega)$")
    iso_d = val["f0_isotropy_check"]["rel_diff"]
    axs[2].text(0.05, 0.08, f"$f=0$ isotropy:\nrel. diff = {iso_d:.2e}", transform=axs[2].transAxes,
                fontsize=8.2, bbox=dict(boxstyle="round", facecolor="#f4f6f7", edgecolor="gray"))
    axs[2].set_xticks(xp)
    axs[2].set_xticklabels(ndof_lbl, fontsize=8)
    axs[2].set_ylabel(r"Relative error vs finest GLL-SEM mesh")
    axs[2].set_title(r"(c) 2D GLL-SEM stability convergence ($642\ \mathrm{Hz}$)")
    axs[2].legend(fontsize=7.8, loc="upper right")

    fig.tight_layout()
    save_both(fig, "fig4_validation_convergence")


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated all 4 figures (PDF + PNG) in", FIG_DIR)


if __name__ == "__main__":
    main()
