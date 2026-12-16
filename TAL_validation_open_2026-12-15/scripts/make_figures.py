#!/usr/bin/env python3
"""make_figures.py - figures of the 2026-12-15 open-items study in English (figures/en) and Hungarian (figures/hu).
Reads only results/*.json. Usage: python3 make_figures.py ; --check : its 8 PNG files (fig1-fig4, en and hu) exist and are non-empty.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, glob
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results"); FIG = os.path.join(HERE, "..", "figures")
TXT = {"en": dict(f1t="Item 3: v3 total relative to the independent code (48 cases)", f1y="(v3 / independent) - 1  [%]", f1a="v3 as published", f1b="v3 with panel edges at EOS boundaries", f1x="case index (EOS, mass, benchmark)",
                  f2t="Item 2: aether-only alpha2-hat, SLy 1.4 Msun", f2x="c14 = c1 + c4", f2y="aether-only alpha2-hat", f2a="independent code", f2b="linear fit", f2c="benchmark c14 = 5e-10",
                  f3t="Item 4: strong-field sensitivity / weak-field formula", f3x="compactness C = M/R", f3y="s / s_wf", f3a="Yagi et al. 2014 Fig. 3 setup (APR4)", f3b="same, SLy", f3c="generic couplings (APR4)", f3d="TAL benchmark aether (APR4)",
                  f4t="Item 1: mass-renormalisation part at O(Omega^4), B1937+21", f4x="mass [Msun]", f4y="Delta_M (relative change of alpha2-hat)", f4n="new benchmark", f4o="old benchmark"),
       "hu": dict(f1t="3. tétel: a v3 összeg a független kódhoz viszonyítva (48 eset)", f1y="(v3 / független) - 1  [%]", f1a="v3 a publikált formában", f1b="v3, panelhatárok az EOS-határokon", f1x="eset sorszáma (EOS, tömeg, benchmark)",
                  f2t="2. tétel: csak-éter alpha2-kalap, SLy 1,4 Msun", f2x="c14 = c1 + c4", f2y="csak-éter alpha2-kalap", f2a="független kód", f2b="lineáris illesztés", f2c="benchmark c14 = 5e-10",
                  f3t="4. tétel: erős-tér érzékenység / gyenge-tér képlet", f3x="kompaktság C = M/R", f3y="s / s_wf", f3a="Yagi és mtsai 2014, 3. ábra beállítás (APR4)", f3b="ugyanez, SLy", f3c="általános csatolások (APR4)", f3d="TAL benchmark éter (APR4)",
                  f4t="1. tétel: tömeg-renormálási rész O(Omega^4)-ben, B1937+21", f4x="tömeg [Msun]", f4y="Delta_M (alpha2-kalap relatív változása)", f4n="új benchmark", f4o="régi benchmark")}
def figs(lang):
    T = TXT[lang]; out = os.path.join(FIG, lang); os.makedirs(out, exist_ok=True)
    d3 = json.load(open(os.path.join(RES, "item3_summary.json")))["cases"]
    fig, ax = plt.subplots(figsize=(8, 4)); x = np.arange(len(d3))
    ax.plot(x, [100 * c["rel_v3_original"] for c in d3], "o", label=T["f1a"]); ax.plot(x, [100 * c["rel_v3_eos_edges"] for c in d3], "s", mfc="none", label=T["f1b"])
    ax.axhline(0, color="k", lw=0.5); ax.set_xlabel(T["f1x"]); ax.set_ylabel(T["f1y"]); ax.set_title(T["f1t"], fontsize=10); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(os.path.join(out, "fig1_item3_residual.png"), dpi=150); plt.close(fig)
    d2 = json.load(open(os.path.join(RES, "item2_summary.json"))); xs = np.array([q["c14"] for q in d2["scan"]]); ys = np.array([q["A_coord"] for q in d2["scan"]])
    fig, ax = plt.subplots(figsize=(6, 4)); ax.plot(xs, ys, "o", label=T["f2a"]); xx = np.linspace(xs.min(), xs.max(), 10); ax.plot(xx, d2["fit"]["a0"] + d2["fit"]["slope"] * xx, "-", label=T["f2b"])
    ax.axvline(5e-10, ls=":", color="gray", label=T["f2c"]); ax.axhline(0, color="k", lw=0.5); ax.set_xlabel(T["f2x"]); ax.set_ylabel(T["f2y"]); ax.set_title(T["f2t"], fontsize=10); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(os.path.join(out, "fig2_item2_aether_only.png"), dpi=150); plt.close(fig)
    fig, ax = plt.subplots(figsize=(6, 4))
    for tags, lab, mk in ((["APR4_yagi_fig3", "APR4_yagi_fig3_low"], T["f3a"], "o"), (["SLy_yagi_fig3"], T["f3b"], "^"), (["APR4_generic", "APR4_generic_low"], T["f3c"], "s"), (["APR4_TALnewbench_aether"], T["f3d"], "d")):
        rows = sum([json.load(open(os.path.join(RES, "item4", t + ".json")))["rows"] for t in tags], []); rows.sort(key=lambda q: q["C"])
        ax.plot([q["C"] for q in rows], [q["ratio"] for q in rows], mk + "-", label=lab, ms=4)
    ax.axhline(1, color="k", lw=0.5); ax.set_xlabel(T["f3x"]); ax.set_ylabel(T["f3y"]); ax.set_title(T["f3t"], fontsize=10); ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(out, "fig3_item4_sensitivity.png"), dpi=150); plt.close(fig)
    d1 = json.load(open(os.path.join(RES, "item1_rotation_order4.json")))["rows"]
    fig, ax = plt.subplots(figsize=(6, 4))
    for eos in sorted(set(q["eos"] for q in d1)):
        rr = [q for q in d1 if q["eos"] == eos]; l, = ax.plot([q["M"] for q in rr], [q["pulsars"]["B1937+21"]["Delta_M_new"] for q in rr], "o-", label=eos + " (" + T["f4n"] + ")")
        ax.plot([q["M"] for q in rr], [q["pulsars"]["B1937+21"]["Delta_M_old"] for q in rr], "x--", color=l.get_color())
    ax.axhline(0, color="k", lw=0.5); ax.set_xlabel(T["f4x"]); ax.set_ylabel(T["f4y"]); ax.set_title(T["f4t"] + "  (--: " + T["f4o"] + ")", fontsize=9); ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(out, "fig4_item1_mass_term.png"), dpi=150); plt.close(fig)
if __name__ == "__main__":
    if "--check" in sys.argv:
        fs = [f for f in glob.glob(os.path.join(FIG, "*", "fig[1-4]_*.png"))]; ok = len(fs) == 8 and all(os.path.getsize(f) > 1000 for f in fs)
        print("make_figures check:", "PASS" if ok else "FAIL", len(fs)); sys.exit(0 if ok else 1)
    for lang in ("en", "hu"): figs(lang)
    print("figures written")
