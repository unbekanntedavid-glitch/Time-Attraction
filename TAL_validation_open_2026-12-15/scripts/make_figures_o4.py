#!/usr/bin/env python3
"""make_figures_o4.py - figures 5-7 of the open-items study (O(Omega^4) part) in English (figures/en) and Hungarian (figures/hu).
Reads results/item1_o4/summary.json and results/item1_o4/moments_<EOS>_<M>.json.
Usage: python3 make_figures_o4.py ; --check : the 6 PNG files exist and are non-empty.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, glob
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results", "item1_o4"); FIG = os.path.join(HERE, "..", "figures")
NAMES = ["fig5_item1_k4.png", "fig6_item1_moments.png", "fig7_item1_aether_o4.png"]
TXT = {"en": dict(f5t="Item 1: relative O(Omega^4) change k4 Omega^2 (fixed central enthalpy)", f5y="k4 Omega^2", f5x="star index (EOS x mass)", f5n="new benchmark", f5o="old benchmark", f5r="|k4 Omega^2| <= 0.3 (expansion taken as reliable)",
                  f6t="GR check: Geroch-Hansen moments vs Yagi et al. 2014 Table I fits", f6a="Mbar4 (this work)", f6b="Mbar4 fit", f6c="Sbar3 (this work)", f6d="Sbar3 fit", f6x="Mbar2 = -M2/(chi^2 M0^3)", f6y="Mbar4, Sbar3",
                  f7t="Absolute O(Omega^4) part of alpha2-hat at PSR J1744-1134", f7y="|4 B4 Omega^2 / I - alpha2-hat_2 J3 Omega^2 / I|", f7a="TAL new benchmark (full)", f7b="pure aether part, same couplings (open item: B4 does not follow c14)", f7c="J1744-1134 limit 1.64e-8", f7d="combined limit 1.6e-9", f7x="star index (EOS x mass)"),
       "hu": dict(f5t="1. tétel: relatív O(Omega^4) változás k4 Omega^2 (rögzített centrális entalpia)", f5y="k4 Omega^2", f5x="csillag sorszáma (EOS x tömeg)", f5n="új benchmark", f5o="régi benchmark", f5r="|k4 Omega^2| <= 0,3 (a sorfejtés megbízhatónak vett tartománya)",
                  f6t="ÁR-ellenőrzés: Geroch-Hansen momentumok és Yagi és mtsai 2014, I. táblázat illesztései", f6a="Mbar4 (ez a munka)", f6b="Mbar4 illesztés", f6c="Sbar3 (ez a munka)", f6d="Sbar3 illesztés", f6x="Mbar2 = -M2/(chi^2 M0^3)", f6y="Mbar4, Sbar3",
                  f7t="Az alpha2-kalap abszolút O(Omega^4) része a PSR J1744-1134-nél", f7y="|4 B4 Omega^2 / I - alpha2-kalap_2 J3 Omega^2 / I|", f7a="TAL új benchmark (a modell minden tagjával)", f7b="tisztán éter rész, azonos csatolások (nyitott pont: B4 nem követi c14-et)", f7c="J1744-1134 korlát 1,64e-8", f7d="kombinált korlát 1,6e-9", f7x="csillag sorszáma (EOS x tömeg)")}
def figs(lang):
    T = TXT[lang]; out = os.path.join(FIG, lang); os.makedirs(out, exist_ok=True)
    S = json.load(open(os.path.join(RES, "summary.json"))); stars = sorted(S["bench"]["new"].keys())
    fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=False)
    for ax, p in zip(axs, ("B1937+21", "J1744-1134")):
        x = np.arange(len(stars))
        ax.plot(x, [S["bench"]["new"][s][p]["k4Om2"] for s in stars], "o", label=T["f5n"])
        xo = [i for i, s in enumerate(stars) if s in S["bench"].get("old", {})]
        if xo: ax.plot(xo, [S["bench"]["old"][stars[i]][p]["k4Om2"] for i in xo], "s", mfc="none", label=T["f5o"])
        ax.axhspan(-0.3, 0.3, color="0.9", label=T["f5r"]); ax.axhline(0, color="k", lw=0.5)
        ax.set_title("PSR " + p, fontsize=10); ax.set_xlabel(T["f5x"]); ax.set_ylabel(T["f5y"]); ax.set_xticks(x); ax.set_xticklabels(stars, rotation=90, fontsize=6)
    axs[0].legend(fontsize=7); fig.suptitle(T["f5t"], fontsize=10); fig.tight_layout(); fig.savefig(os.path.join(out, NAMES[0]), dpi=150); plt.close(fig)
    M = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(RES, "moments_*_?.?.json")))]
    fig, ax = plt.subplots(figsize=(6, 4.2)); m2 = np.array([d["Mbar2"] for d in M]); xx = np.linspace(m2.min() * 0.95, m2.max() * 1.05, 100)
    ax.loglog(m2, [d["Mbar4"] for d in M], "o", label=T["f6a"]); ax.loglog(xx, (-0.413 + 1.50 * xx ** 0.466) ** 4, "-", label=T["f6b"])
    ax.loglog(m2, [d["Sbar3"] for d in M], "s", mfc="none", label=T["f6c"]); ax.loglog(xx, (-0.925 + 1.98 * xx ** 0.273) ** 3, "--", label=T["f6d"])
    ax.set_xlabel(T["f6x"]); ax.set_ylabel(T["f6y"]); ax.set_title(T["f6t"], fontsize=9); ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(out, NAMES[1]), dpi=150); plt.close(fig)
    fig, ax = plt.subplots(figsize=(8, 4)); x = np.arange(len(stars))
    ax.semilogy(x, [abs(S["bench"]["new"][s]["J1744-1134"]["o4_abs"]) for s in stars], "o", label=T["f7a"])
    if "rows_aeonly" in S:
        ax.semilogy([i for i, s in enumerate(stars) if s in S["rows_aeonly"]], [abs(S["rows_aeonly"][s]["J1744-1134"]["o4_abs"]) for s in stars if s in S["rows_aeonly"]], "^", label=T["f7b"])
    ax.axhline(1.64e-8, ls="--", color="r", label=T["f7c"]); ax.axhline(1.6e-9, ls=":", color="r", label=T["f7d"])
    ax.set_xticks(x); ax.set_xticklabels(stars, rotation=90, fontsize=6); ax.set_xlabel(T["f7x"]); ax.set_ylabel(T["f7y"], fontsize=8); ax.set_title(T["f7t"], fontsize=10); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(out, NAMES[2]), dpi=150); plt.close(fig)
if __name__ == "__main__":
    if "--check" in sys.argv:
        ok = all(os.path.getsize(os.path.join(FIG, l, n)) > 1000 for l in ("en", "hu") for n in NAMES if os.path.exists(os.path.join(FIG, l, n))) and all(os.path.exists(os.path.join(FIG, l, n)) for l in ("en", "hu") for n in NAMES)
        print("make_figures_o4 check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    for lang in ("en", "hu"): figs(lang)
    print("figures written")
