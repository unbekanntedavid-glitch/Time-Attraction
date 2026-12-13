#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figures for the TAL open-window / MORE protocol package (EN and HU labels). Reads outputs/ only.
Author: David Szabolcsi (ORCID: 0009-0005-6300-074X). Licence: CC BY-NC 4.0 International."""
import sys as _sys
if "--check" in _sys.argv:
    import repro_check
    repro_check.run(__file__, ['figures/fig1_finite_range_factors_EN.png', 'figures/fig1_finite_range_factors_HU.png', 'figures/fig2_open_window_map_EN.png', 'figures/fig2_open_window_map_HU.png', 'figures/fig3_more_decision_EN.png', 'figures/fig3_more_decision_HU.png'])
import csv, json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs"); FIG = os.path.join(HERE, "figures"); os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9.5, "legend.fontsize": 7.6,
                     "svg.hashsalt": "tal", "pdf.fonttype": 42})
N = json.load(open(os.path.join(OUT, "tal_open_window_more_numbers.json")))
rows = list(csv.DictReader(open(os.path.join(OUT, "open_window_grid.csv"))))
fr = list(csv.DictReader(open(os.path.join(OUT, "finite_range_factors.csv"))))
def col(name, src=rows):
    return [float(r[name]) if r[name] != "" else float("nan") for r in src]
L = col("lambda_m")
T = {
 "en": dict(
   f1t="(a) Open TAL H-noV window: ceiling $\\alpha_{Y,\\max}(\\lambda)$ from published bounds",
   f1t2="(b) Long-range zoom: pulsar cutoffs, Cassini and projected BepiColombo MORE",
   xl="Yukawa range $\\lambda$ [m]", yl="$\\alpha_Y$   ($\\alpha_{\\rm Yuk}=\\alpha_Y/4\\pi$)",
   sub="sub-mm torsion balances (AHN 2003 + Lee 2020)", ahn="AHN 2003 Fig. 4 (lab, geophysical, LLR, planetary)",
   cas="Cassini 2003, 1$-\\gamma\\leq$2.5e-5, finite range ($r_{\\rm cal}$=1 AU)",
   pst="6 pulsars, standard 95% (Step A, finite range)", pco="6 pulsars, conservative (Step A, finite range)",
   m1="MORE null, $\\sigma_\\gamma$=1.0e-6 (projected)", m2="MORE null, $\\sigma_\\gamma$=2.0e-6 (projected)",
   ceil="ceiling $\\alpha_{Y,\\max}(\\lambda)$ (present data)", excl="excluded (present data)",
   top="$m_\\phi c^2$ [eV]", cut="dipole cutoff $\\lambda_{\\rm dip}=cP_b/2\\pi$", j0337="J0337 outer $a$",
   f2t="BepiColombo MORE interpretation protocol: cases by measured $1-\\hat\\gamma$",
   f2x="$1-\\hat\\gamma$  [$10^{-6}$]", c1="1: $\\gamma>1$ at $\\geq3\\sigma$ (H-noV falsified)", c2="2: $-3\\sigma<x\\leq-2\\sigma$ indecisive, no claim",
   c3="3: $|x|<2\\sigma$ null result (new bound)", c4="4: $2\\sigma\\leq x<3\\sigma$ indecisive, no claim",
   c5a="5a: $\\geq3\\sigma$, point estimate inside standard ceiling", c5b="5b: $\\geq3\\sigma$, inside conservative ceiling only",
   c5c="5c: point estimate ABOVE conservative ceiling, $<3\\sigma$ compatible", c6="6: $\\geq3\\sigma$ above conservative ceiling",
   capstd="standard 6-pulsar cap 7.479e-6", capcons="conservative cap 1.278e-5", cass="Cassini 2$\\sigma$ edge 2.5e-5",
   f2top="$\\alpha_Y = 4\\pi x/(2-x)$ at $x = 1-\\hat\\gamma$  [$10^{-5}$]",
   f3t="(a) Finite-range factors\n ", f3t2="(b) Light path, $b$ = 1.6 $R_\\odot$:\nscalar pieces cancel",
   e1="PPN calibration $e^{-r_{\\rm cal}/\\lambda}$, $r_{\\rm cal}$ = 1 AU", e0="PPN calibration, $r_{\\rm cal}$ = 0.387 AU",
   fstat="J0337 static $(1+a/\\lambda)e^{-a/\\lambda}$", fy="factor", h00="$h_{00}$ scalar piece $+2K_0(b/\\lambda)$",
   hij="$h_{ij}$ scalar piece $-2K_0(b/\\lambda)$", net="sum entering the delay: 0", yk="per unit $\\alpha_{\\rm Yuk}\\,GM/c^2$"),
 "hu": dict(
   f1t="(a) A TAL H-noV nyitott ablaka: $\\alpha_{Y,\\max}(\\lambda)$ plafon publikált korlátokból",
   f1t2="(b) Nagy hatótáv: pulzár-levágások, Cassini és a tervezett BepiColombo MORE",
   xl="Yukawa-hatótáv $\\lambda$ [m]", yl="$\\alpha_Y$   ($\\alpha_{\\rm Yuk}=\\alpha_Y/4\\pi$)",
   sub="szub-mm torziós ingák (AHN 2003 + Lee 2020)", ahn="AHN 2003, 4. ábra (labor, geofizika, LLR, bolygók)",
   cas="Cassini 2003, 1$-\\gamma\\leq$2,5e-5, véges hatótáv ($r_{\\rm cal}$=1 CsE)",
   pst="6 pulzár, standard 95% (A lépés, véges hatótáv)", pco="6 pulzár, konzervatív (A lépés, véges hatótáv)",
   m1="MORE nullmérés, $\\sigma_\\gamma$=1,0e-6 (tervezett)", m2="MORE nullmérés, $\\sigma_\\gamma$=2,0e-6 (tervezett)",
   ceil="plafon $\\alpha_{Y,\\max}(\\lambda)$ (mai adatok)", excl="kizárt (mai adatok)",
   top="$m_\\phi c^2$ [eV]", cut="dipól-levágás $\\lambda_{\\rm dip}=cP_b/2\\pi$", j0337="J0337 külső $a$",
   f2t="BepiColombo MORE értelmezési protokoll: esetek a mért $1-\\hat\\gamma$ szerint",
   f2x="$1-\\hat\\gamma$  [$10^{-6}$]", c1="1: $\\gamma>1$ legalább $3\\sigma$-val (H-noV cáfolva)", c2="2: $-3\\sigma<x\\leq-2\\sigma$ eldöntetlen, nincs állítás",
   c3="3: $|x|<2\\sigma$ nulleredmény (új korlát)", c4="4: $2\\sigma\\leq x<3\\sigma$ eldöntetlen, nincs állítás",
   c5a="5a: $\\geq3\\sigma$, pontbecslés a standard plafonon belül", c5b="5b: $\\geq3\\sigma$, csak a konzervatív plafonon belül",
   c5c="5c: pontbecslés a konzervatív plafon FELETT, $<3\\sigma$-n belül összeférhető", c6="6: $\\geq3\\sigma$-val a konzervatív plafon felett",
   capstd="standard 6-pulzáros plafon 7,479e-6", capcons="konzervatív plafon 1,278e-5", cass="Cassini 2$\\sigma$ él 2,5e-5",
   f2top="$\\alpha_Y = 4\\pi x/(2-x)$, $x = 1-\\hat\\gamma$  [$10^{-5}$]",
   f3t="(a) Véges hatótávú szorzók\n ", f3t2="(b) Fénypálya, $b$ = 1,6 $R_\\odot$:\na skalár-tagok kiejtik egymást",
   e1="PPN-kalibráció $e^{-r_{\\rm cal}/\\lambda}$, $r_{\\rm cal}$ = 1 CsE", e0="PPN-kalibráció, $r_{\\rm cal}$ = 0,387 CsE",
   fstat="J0337 statikus $(1+a/\\lambda)e^{-a/\\lambda}$", fy="szorzó", h00="$h_{00}$ skalár-tag $+2K_0(b/\\lambda)$",
   hij="$h_{ij}$ skalár-tag $-2K_0(b/\\lambda)$", net="a késleltetésbe jutó összeg: 0", yk="egységnyi $\\alpha_{\\rm Yuk}\\,GM/c^2$-re"),
}
COL = dict(sub="#1b9e77", ahn="#7570b3", cas="#d95f02", pst="#e7298a", pco="#e7298a", m1="#1f78b4", m2="#1f78b4", ceil="black")

def top_axis(ax, lab):
    inv = lambda v: 1.973269804e-7 / np.maximum(np.abs(v), 1e-300)
    sec = ax.secondary_xaxis("top", functions=(inv, inv))
    sec.set_xlabel(lab, fontsize=8)
    sec.tick_params(labelsize=7)

def fig1(lang):
    t = T[lang]
    fig, axs = plt.subplots(2, 1, figsize=(7.4, 10.6), gridspec_kw=dict(height_ratios=[1, 1], hspace=0.62))
    for k, ax in enumerate(axs):
        ax.loglog(L, col("subcm"), color=COL["sub"], lw=1.4, label=t["sub"])
        ax.loglog(L, col("ahn4"), color=COL["ahn"], lw=1.4, label=t["ahn"])
        ax.loglog(L, col("cassini_1AU"), color=COL["cas"], lw=1.4, label=t["cas"])
        ax.loglog(L, col("pulsar_std_all"), color=COL["pst"], lw=1.4, label=t["pst"])
        ax.loglog(L, col("pulsar_cons_all"), color=COL["pco"], lw=1.1, ls="-.", label=t["pco"])
        ax.loglog(L, col("more_null_s1p0"), color=COL["m1"], lw=1.2, ls="--", label=t["m1"])
        ax.loglog(L, col("more_null_s2p0"), color=COL["m2"], lw=1.0, ls=":", label=t["m2"])
        ce = col("ceiling_primary")
        ax.loglog(L, ce, color="black", lw=2.2, label=t["ceil"], zorder=5)
        ymax = 1e8 if k == 0 else 1e-3
        ax.fill_between(L, [c if not math.isnan(c) else ymax for c in ce], ymax, color="0.85", zorder=0, label=t["excl"])
        ax.set_xlabel(t["xl"]); ax.set_ylabel(t["yl"]); ax.grid(True, which="major", alpha=0.3)
        top_axis(ax, t["top"])
    axs[0].set_xlim(1e-6, 1e22); axs[0].set_ylim(1e-10, 1e8)
    axs[0].set_title(t["f1t"], pad=26)
    axs[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, framealpha=0.95, fontsize=6.9)
    ax = axs[1]; ax.set_xlim(1e10, 1e22); ax.set_ylim(1e-8, 1e-3)
    ax.set_title(t["f1t2"], pad=26)
    cuts = sorted(N["pulsar_cutoffs"], key=lambda p: p["lambda_cut_m"])
    tags = []; prev = None
    for p in cuts:
        ls = ":" if "dipole" in p["test"] else "--"
        ax.axvline(p["lambda_cut_m"], color="0.35", lw=0.8, ls=ls, zorder=1)
        name = p["system"].replace("J0737-3039A/B", "J0737-3039") + ("" if "dipole" in p["test"] else " (a)")
        if prev is not None and abs(math.log10(p["lambda_cut_m"] / prev)) < 0.05:
            tags[-1][1].append(name)
        else:
            tags.append([p["lambda_cut_m"], [name]])
        prev = p["lambda_cut_m"]
    hl = []; k = 1
    for x, names in tags:
        lab = ",".join(str(k + i) for i in range(len(names)))
        ax.text(x, 6.5e-4, lab, fontsize=7.2, ha="center", va="center", color="black",
                bbox=dict(boxstyle="circle,pad=0.25" if len(names) == 1 else "round,pad=0.25", fc="white", ec="0.3", lw=0.7), zorder=7)
        for i, nme in enumerate(names):
            hl.append(Line2D([], [], color="none", label="%d  %s" % (k + i, nme)))
        k += len(names)
    hl = [Line2D([], [], color="0.35", ls=":", lw=0.8, label=t["cut"]), Line2D([], [], color="0.35", ls="--", lw=0.8, label=t["j0337"])] + hl
    ax.legend(handles=hl, loc="lower right", framealpha=0.95, fontsize=6.9, handlelength=1.6)
    fig.subplots_adjust(left=0.12, right=0.97, top=0.905, bottom=0.06)
    for ext in ("png",):
        fig.savefig(os.path.join(FIG, "fig2_open_window_map_%s.%s" % (lang.upper(), ext)), dpi=170, metadata={"Software": None})
    plt.close(fig)

dec_rows = list(csv.DictReader(open(os.path.join(OUT, 'more_decision_table.csv'))))

def fig2(lang):
    t = T[lang]
    caps = N["more_caps"]; cs, cc, ca = caps["standard"], caps["conservative"], caps["cassini_2sigma"]
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    sc = [("DMC2020", 1.0e-6), ("IESS2021", 1.2e-6), ("MIL2002", 2.0e-6)]
    colors = {"1": "#b2182b", "2": "#f4cccc", "3": "#4393c3", "4": "#fff2b3", "5a": "#1a9850", "5b": "#a6d96a", "5c": "#fdae61", "6": "#d73027"}
    hatches = {"2": "//", "4": "//", "5c": "\\\\"}
    ids = ("1", "2", "3", "4", "5a", "5b", "5c", "6")
    xmin, xmax = -10e-6, 27e-6
    for i, (sid, s) in enumerate(sc):
        for c, lo, hi in [(r['case'], float(r['one_minus_gamma_from']) if r['one_minus_gamma_from'] != '' else -math.inf, float(r['one_minus_gamma_to']) if r['one_minus_gamma_to'] != '' else math.inf) for r in dec_rows if r['scenario'] == sid]:
            x0 = max(lo, xmin); x1 = min(hi, xmax)
            ax.barh(i, (x1 - x0) * 1e6, left=x0 * 1e6, height=0.66, color=colors[c], edgecolor="black" if c in hatches else "white",
                    lw=0.5 if c in hatches else 0.8, hatch=hatches.get(c), zorder=2)
            ax.text((x0 + x1) / 2 * 1e6, i, c, ha="center", va="center", fontsize=7.2, fontweight="bold", zorder=4,
                    color="black", bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.88))
        ax.text(xmin * 1e6 - 0.4, i, "%s\n$\\sigma_\\gamma$=%s" % (sid, ("%.1e" % s).replace(".", "," if lang == "hu" else ".")), ha="right", va="center", fontsize=7.4)
    for x, lab, ls in ((cs, t["capstd"], "-"), (cc, t["capcons"], "--"), (ca, t["cass"], ":")):
        ax.axvline(x * 1e6, color="black", lw=1.1, ls=ls, zorder=5)
    ax.axvline(0, color="0.3", lw=0.7, zorder=1)
    ax.set_xlim(xmin * 1e6, xmax * 1e6); ax.set_ylim(-0.6, 2.6); ax.set_yticks([])
    ax.set_xlabel(t["f2x"]); ax.set_title(t["f2t"], pad=24)
    sec = ax.secondary_xaxis("top", functions=(lambda x: 4 * math.pi * (x * 1e-6) / (2 - x * 1e-6) * 1e5, lambda a: 2 * a * 1e-5 / (4 * math.pi + a * 1e-5) * 1e6))
    sec.set_xlabel(t["f2top"], fontsize=8); sec.tick_params(labelsize=7); sec.set_xticks([0, 2, 4, 6, 8, 10, 12, 14])
    hd = [Patch(facecolor=colors[k], edgecolor="black" if k in hatches else "white", hatch=hatches.get(k), label=t["c" + k]) for k in ids]
    hd += [Line2D([], [], color="black", lw=1.0, ls="-", label=t["capstd"]), Line2D([], [], color="black", lw=1.0, ls="--", label=t["capcons"]),
           Line2D([], [], color="black", lw=1.0, ls=":", label=t["cass"])]
    ax.legend(handles=hd, loc="upper center", bbox_to_anchor=(0.45, -0.29), ncol=2, fontsize=6.9, framealpha=0.95)
    fig.subplots_adjust(left=0.16, right=0.97, top=0.82, bottom=0.36)
    fig.savefig(os.path.join(FIG, "fig3_more_decision_%s.png" % lang.upper()), dpi=170, metadata={"Software": None})
    plt.close(fig)

def fig3(lang):
    t = T[lang]
    Lf = col("lambda_m", fr)
    fig, axs = plt.subplots(1, 2, figsize=(7.6, 4.4))
    ax = axs[0]
    ax.semilogx(Lf, col("E_cal_1AU", fr), color="#d95f02", lw=1.6, label=t["e1"])
    ax.semilogx(Lf, col("E_cal_Mercury", fr), color="#d95f02", lw=1.2, ls="--", label=t["e0"])
    cmap = {"J1738+0333": "#1b9e77", "J0348+0432": "#7570b3", "J2222-0137": "#e7298a", "J1909-3744": "#66a61e", "J0737-3039A_B": "#a6761d"}
    for k, c in cmap.items():
        ax.semilogx(Lf, col("F_" + k, fr), color=c, lw=1.1, label="%s %s" % (k.replace("_B", "/B").replace("A/B", ""), "dipole" if lang == "en" else "dipól"))
    ax.semilogx(Lf, col("F_J0337+1715", fr), color="black", lw=1.3, ls="-.", label=t["fstat"])
    ax.set_xlim(1e8, 1e16); ax.set_ylim(-0.03, 1.05); ax.set_xlabel(t["xl"]); ax.set_ylabel(t["fy"]); ax.grid(True, alpha=0.3)
    ax.set_title(t["f3t"]); h3, l3 = ax.get_legend_handles_labels()
    ax = axs[1]
    lp = [q for q in N["light_path_K0"] if q["b_Rsun"] == 1.6]
    xs = [q["lambda_m"] for q in lp]; ys = [q["two_K0"] for q in lp]
    ax.semilogx(xs, ys, "o-", color="#1f78b4", label=t["h00"])
    ax.semilogx(xs, [-y for y in ys], "s-", color="#e31a1c", label=t["hij"])
    ax.semilogx(xs, [0 for _ in ys], "k-", lw=2, label=t["net"])
    ax.set_xlabel(t["xl"]); ax.set_ylabel(t["yk"]); ax.grid(True, alpha=0.3); ax.set_title(t["f3t2"])
    ax.legend(fontsize=6.6, loc="lower left", framealpha=0.95)
    fig.legend(h3, l3, loc="lower center", ncol=3, fontsize=6.6, framealpha=0.95)
    fig.subplots_adjust(left=0.08, right=0.98, top=0.88, bottom=0.31, wspace=0.28)
    fig.savefig(os.path.join(FIG, "fig1_finite_range_factors_%s.png" % lang.upper()), dpi=170, metadata={"Software": None})
    plt.close(fig)

for lang in ("en", "hu"):
    fig1(lang); fig2(lang); fig3(lang)
print(sorted(os.listdir(FIG)))
