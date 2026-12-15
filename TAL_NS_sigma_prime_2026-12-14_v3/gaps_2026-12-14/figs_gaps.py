#!/usr/bin/env python3
"""figs_gaps.py - corrected fig6 (speed-excluded points marked, coupled points classified by the Morse index) and two new figures:
fig7 stability (critical c2 at the benchmark x over c1, 5 stars) and fig8 coupled alpha2-hat by the Ritz/FEM scheme down to c14 = 1e-9.
Inputs: ../region_scan.json, stab_results.json, cpl_c2_*.json. EN and HU versions.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import glob, json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
CHECK = "--check" in sys.argv
import tempfile
OUT = tempfile.mkdtemp(prefix="figs_gaps_check_") if CHECK else HERE   # --check draws into a temporary folder and compares bytes
META = {"Author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)", "Copyright": "CC BY-NC 4.0 International"}
BOUND = 1.6e-9; FOUTCH = 0.209
R = json.load(open(os.path.join(TOP, "region_scan.json"))); ST = json.load(open(os.path.join(HERE, "stab_results.json")))
CPL = sorted([json.load(open(f)) for f in glob.glob(os.path.join(HERE, "cpl_c2_*.json"))], key=lambda p: p[0]["c2"] if p else 0)
morse = {(p["c1"], p["c14"], p["y"]): (max(p["morse_cpl"]), max(p["morse_ae"])) for p in ST["old_points"]}
T = {"EN": dict(t6="alpha2-hat (solitary pulsars, bound 1.6e-9) against c14; c13 = 0", x="c14", y6="largest |alpha2-hat| over five stars (C = 0.126-0.278)",
                ae="Route 1, aether only, c1 = 5e-6, c14/c2 = ", c1="Route 1, aether only, c14/c2 = 1, c1 = ", cpl="Route 1, aether + TAL (benchmark x), linearly stable points",
                unst="aether + TAL: negative mode (unstable), no value", exc="excluded: c14 > c1 (spin-1 speed^2 < 1, Cherenkov)", b="bound 1.6e-9",
                r2="Route 2 (Foutch 2026, aether part, line L)", bm="old benchmark c14 = 4e-6", nb="proposed aether benchmark c14 = 5e-10",
                t7="Stability of the dipole aether mode with the TAL coupling (benchmark x)", x7="c1", y7="critical c2 (= c1 + c2 + c3 at c13 = 0)",
                t8="alpha2-hat with the TAL coupling (Ritz/FEM scheme), c1 = 5e-6", y8="largest |alpha2-hat| over five stars", l8a="aether only", l8c="aether + TAL, c2 = ",
                st="stable above the line", fem="Route 1, aether only, Ritz/FEM, c1 = 5e-6, c2 = 4e-6", nbp="proposed aether benchmark: largest of 24 stars (6 EOS x 4 masses)"),
     "HU": dict(t6="alpha2-kalap (magányos pulzárok, korlát 1,6e-9) c14 függvényében; c13 = 0", x="c14", y6="legnagyobb |alpha2-kalap| öt csillagon (C = 0,126-0,278)",
                ae="1. út, csak éter, c1 = 5e-6, c14/c2 = ", c1="1. út, csak éter, c14/c2 = 1, c1 = ", cpl="1. út, éter + TAL (benchmark x), lineárisan stabil pontok",
                unst="éter + TAL: negatív módus (instabil), nincs érték", exc="kizárva: c14 > c1 (spin-1 sebesség^2 < 1, Cserenkov)", b="korlát 1,6e-9",
                r2="2. út (Foutch 2026, éter-rész, L egyenes)", bm="régi benchmark c14 = 4e-6", nb="javasolt éter-benchmark c14 = 5e-10",
                t7="A dipól éter-módus stabilitása TAL-csatolással (benchmark x)", x7="c1", y7="kritikus c2 (= c1 + c2 + c3, c13 = 0 mellett)",
                t8="alpha2-kalap TAL-csatolással (Ritz/VEM módszer), c1 = 5e-6", y8="legnagyobb |alpha2-kalap| öt csillagon", l8a="csak éter", l8c="éter + TAL, c2 = ",
                st="a vonal felett stabil", fem="1. út, csak éter, Ritz/VEM, c1 = 5e-6, c2 = 4e-6", nbp="javasolt éter-benchmark: 24 csillag legnagyobbja (6 EOS x 4 tömeg)")}
def dec(lang, v):
    s = "%g" % v
    return s.replace(".", ",") if lang == "HU" else s
for lang, L in T.items():
    P = R["points"]
    fig, ax = plt.subplots(figsize=(8.4, 5.2))
    ax.axvspan(5e-6, 4e-5, color="0.85", zorder=0, label=L["exc"] + " (c1 = 5e-6)")
    for i, y in enumerate(R["y_grid"]):
        pp = [p for p in P if p["y"] == y and p["c1"] == 5e-6]
        ok = [p for p in pp if p["c14"] <= p["c1"]]; ex = [p for p in pp if p["c14"] > p["c1"]]
        ax.loglog([p["c14"] for p in ok], [p["worst_alpha2hat_ae"] for p in ok], "-o", ms=3, color="C%d" % i, label=L["ae"] + dec(lang, y))
        ax.loglog([p["c14"] for p in ex], [p["worst_alpha2hat_ae"] for p in ex], "x", ms=8, mew=1.5, color="C%d" % i)
        st = [p for p in ok if morse[(p["c1"], p["c14"], p["y"])][0] == 0]
        ax.loglog([p["c14"] for p in st], [p["worst_alpha2hat_cpl"] for p in st], ":", marker="d", ms=3.5, color="C%d" % i, lw=1)
        un = [p for p in ok if morse[(p["c1"], p["c14"], p["y"])][0] > 0]
        ax.plot([p["c14"] for p in un], [3e-10 * (1.25 ** i)] * len(un), "v", color="C%d" % i, ms=6, mfc="none")
    ax.plot([], [], "k:", marker="d", ms=3.5, label=L["cpl"]); ax.plot([], [], "kv", mfc="none", label=L["unst"]); ax.plot([], [], "kx", ms=8, label=L["exc"].split(":")[0] + ": c14 > c1")
    pp = [p for p in P if p["y"] == 1.0 and p["c1"] == 3.6e-6 and p["c14"] <= p["c1"]]
    ax.loglog([p["c14"] for p in pp], [p["worst_alpha2hat_ae"] for p in pp], "-s", ms=2.5, lw=0.8, color="C6", label=L["c1"] + dec(lang, 3.6e-6))
    cc = np.array([1e-10, 4e-5]); ax.loglog(cc, cc * FOUTCH, "k--", lw=1.2, label=L["r2"])
    ax.axhline(BOUND, color="r", lw=1.2, label=L["b"]); ax.axvline(4e-6, color="grey", ls="-.", lw=1, label=L["bm"])
    ax.axvline(5e-10, color="g", ls="-.", lw=1, label=L["nb"])
    q = sorted([p for pts in CPL for p in pts if p["c1"] == 5e-6 and p["c2"] == 4e-6 and p["c14"] <= 1e-6], key=lambda p: p["c14"])
    ax.loglog([p["c14"] for p in q], [p["worst_a2hat_ae"] for p in q], "-", color="0.3", lw=2.2, alpha=0.6, label=L["fem"])
    BB = json.load(open(os.path.join(HERE, "bench_results.json")))
    ax.loglog([BB["bench"]["c14"]], [max(abs(r["a2hat_ae"]) for r in BB["rows"])], "g*", ms=11, label=L["nbp"])
    ax.set_xlim(2e-10, 4e-5); ax.set_ylim(2e-10, 1e3)
    ax.set_xlabel(L["x"]); ax.set_ylabel(L["y6"]); ax.set_title(L["t6"], fontsize=8.5); ax.legend(fontsize=5.8, loc="upper left")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig6_alpha2hat_region_%s.png" % lang), dpi=150, metadata=META); plt.close(fig)
    # fig7
    fig, ax = plt.subplots(figsize=(7, 4.5)); cr = [c for c in ST["crit"] if c["c14"] == 1e-9]
    for j, key in enumerate(sorted({(c["eos"], c["M"]) for c in cr}, key=lambda k: [q["C"] for q in cr if (q["eos"], q["M"]) == k][0])):
        q = sorted([c for c in cr if (c["eos"], c["M"]) == key], key=lambda c: c["c1"])
        ax.loglog([c["c1"] for c in q], [c["c2_crit"] for c in q], "-o", ms=3, label="%s %s (C = %s)" % (key[0], dec(lang, key[1]), dec(lang, round(q[0]["C"], 3))))
    ax.axvline(3.544e-6, color="grey", ls=":", lw=1); ax.set_xlabel(L["x7"]); ax.set_ylabel(L["y7"]); ax.set_title(L["t7"] + "; " + L["st"], fontsize=8.5); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig7_stability_%s.png" % lang), dpi=150, metadata=META); plt.close(fig)
    # fig8
    fig, ax = plt.subplots(figsize=(7.5, 4.8)); first = True
    for j, pts in enumerate(CPL):
        q = sorted([p for p in pts if p["c1"] == 5e-6], key=lambda p: p["c14"])
        if not q:
            continue
        if first:
            ax.loglog([p["c14"] for p in q], [p["worst_a2hat_ae"] for p in q], "k-o", ms=3, label=L["l8a"] + " (c2 = " + dec(lang, q[0]["c2"]) + ")"); first = False
        s = [p for p in q if p["stable_cpl"]]
        ax.loglog([p["c14"] for p in s], [p["worst_a2hat_cpl"] for p in s], "-d", ms=3, color="C%d" % j, label=L["l8c"] + dec(lang, q[0]["c2"]))
    ax.axhline(BOUND, color="r", lw=1.2, label=L["b"]); ax.set_xlabel(L["x"]); ax.set_ylabel(L["y8"]); ax.set_title(L["t8"], fontsize=8.5); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig8_alpha2hat_coupled_%s.png" % lang), dpi=150, metadata=META); plt.close(fig)
R2 = json.load(open(os.path.join(HERE, "route2_tal_results.json")))
T9 = {"EN": dict(t="Route 2 (spin precession): kinematic TAL term of the first-order contribution", x="compactness C", y="alpha2-hat^spin (kinematic TAL term)",
                 old="old benchmark", new="proposed aether benchmark", st="aether at rest w.r.t. static observers", zm="aether at rest w.r.t. ZAMOs",
                 b="bound -1.6e-9", fo="Foutch 2026 aether part, old benchmark (-eta*0.209)"),
      "HU": dict(t="2. út (spinprecesszió): az elsőrendű TAL-járulék kinematikai tagja", x="kompaktság C", y="alpha2-kalap^spin (kinematikai TAL-tag)",
                 old="régi benchmark", new="javasolt éter-benchmark", st="az éter a sztatikus megfigyelőkhöz képest nyugszik", zm="az éter a ZAMO-khoz képest nyugszik",
                 b="korlát -1,6e-9", fo="Foutch 2026 éter-rész, régi benchmark (-eta*0,209)")}
for lang, L in T9.items():
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    for b, col in (("old", "C0"), ("new", "C2")):
        for mode, mk in (("static", "o"), ("zamo", "s")):
            q = sorted([r for r in R2["rows"] if r["bench"] == b and r["mode"] == mode], key=lambda r: r["C"])
            ax.semilogy([r["C"] for r in q], [abs(r["alpha2hat"]) for r in q], mk, ms=4, color=col, mfc=("none" if mode == "zamo" else col),
                        label="%s, %s" % (L[b], L["st"] if mode == "static" else L["zm"]))
    ax.axhline(1.6e-9, color="r", lw=1.2, label=L["b"].replace("-", "|") + "|" if False else L["b"])
    ax.axhline(4e-6 * 0.209, color="k", ls="--", lw=1, label=L["fo"])
    ax.set_xlabel(L["x"]); ax.set_ylabel("|" + L["y"] + "|"); ax.set_title(L["t"], fontsize=8.5); ax.legend(fontsize=6.5)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig9_route2_tal_%s.png" % lang), dpi=150, metadata=META); plt.close(fig)
import shutil
FIGS = ["fig%d_%s_%s.png" % (k, s, lang) for k, s in ((6, "alpha2hat_region"), (7, "stability"), (8, "alpha2hat_coupled"), (9, "route2_tal")) for lang in ("EN", "HU")]
if CHECK:
    diff = [fn for fn in FIGS if open(os.path.join(OUT, fn), "rb").read() != open(os.path.join(HERE, fn), "rb").read()]
    print(("FIGS CHECK FAILED: %s differ" % diff) if diff else "FIGS CHECK PASSED: %d figures byte-identical" % len(FIGS)); sys.exit(1 if diff else 0)
for fn in ["fig%d_%s_%s.png" % (k, s, lang) for k, s in ((6, "alpha2hat_region"), (7, "stability"), (8, "alpha2hat_coupled"), (9, "route2_tal")) for lang in ("EN", "HU")]:
    shutil.copy(os.path.join(HERE, fn), os.path.join(TOP, fn))
print("figures written (fig6-fig9, EN and HU; copied to the package folder)")
