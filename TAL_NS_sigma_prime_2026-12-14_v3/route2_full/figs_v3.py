#!/usr/bin/env python3
"""figs_v3.py - v3 figures (EN and HU), written to the package root:
fig10_route2_terms: Route 2 terms (a), (b), (c) and the total against compactness, both benchmarks, self-consistent aether rotation;
fig11_scalar_boost: scalar boost-response d sigma' and the Route 1 indicator before/after it;
fig12_bench_sigma: proposed-benchmark aether-only sigma: direct FEM (N, r_out) against the c14 -> 0 constrained-flow limit and the
well-conditioned FEM extrapolation in c14/c1.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
plt.rcParams.update({"font.size": 9, "savefig.dpi": 160, "svg.hashsalt": "tal", "path.simplify": False})
T = {"EN": dict(C="compactness C = M/R", a2="alpha2-hat (Route 2)", a="(a) kinematic", b="(b) l = 2 deformation", c="(c) response", tot="total (a)+(b)+(c)",
               bound="bound 1.6e-9", new="proposed benchmark", old="old benchmark", ds="d sigma' (scalar boost response)", r1="Route 1 indicator |alpha2-hat|",
               before="v2 sigma'", after="v3 sigma' (with scalar term)", N="FEM grid N", sig="sigma (aether only, proposed benchmark)", lim="c14 -> 0 constrained-flow limit",
               fem="direct FEM, r_out = ", ext="FEM at c14/c1 = 0.1, 0.03, 0.01, extrapolated", first="total, first order in x", ratio="c14 / c1"),
     "HU": dict(C="kompaktság C = M/R", a2="alfa2-kalap (2. út)", a="(a) kinematikai", b="(b) l = 2 deformáció", c="(c) válasz", tot="összeg (a)+(b)+(c)",
               bound="korlát 1,6e-9", new="javasolt benchmark", old="régi benchmark", ds="d sigma' (skalár boost-válasz)", r1="1. úti jelző |alfa2-kalap|",
               before="v2 sigma'", after="v3 sigma' (skalár taggal)", N="FEM-rács N", sig="sigma (csak éter, javasolt benchmark)", lim="c14 -> 0 kényszerített áramlás határa",
               fem="közvetlen FEM, r_out = ", ext="FEM c14/c1 = 0,1; 0,03; 0,01 mellett, extrapolálva", first="összeg, x-ben elsőrend", ratio="c14 / c1")}
def save(fig, name, lang):
    fig.tight_layout(); fig.savefig(os.path.join(globals()["TOP"], "%s_%s.png" % (name, lang)), metadata={"Software": None}); plt.close(fig)

def main():
    R = json.load(open(os.path.join(HERE, "r2full.json")))["rows"]; F = {(q["eos"], q["M"], q["bench"]): q for q in json.load(open(os.path.join(HERE, "r2first.json")))["rows"]}
    LG = os.path.join(os.path.dirname(HERE), "logs")
    CO = json.load(open(os.path.join(HERE, "corrected.json")))["rows"]; SC = json.load(open(os.path.join(LG, "stab_conv.json")))
    PF = json.load(open(os.path.join(HERE, "bench_pf.json")))["rows"]; PV = json.load(open(os.path.join(LG, "pf_vs_fem.json")))
    for lang, t in T.items():
        fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.7), sharey=True)
        for ax, b in zip(axs, ("new", "old")):
            rr = sorted([q for q in R if q["bench"] == b], key=lambda q: q["C"]); C = [q["C"] for q in rr]
            for k, mk, col in (("a", "o", "C0"), ("b", "s", "C1"), ("c", "^", "C2"), ("total", "D", "k")):
                ax.plot(C, [abs(q["self"][k]) for q in rr], mk, ms=3.5, color=col, label=t[k if k != "total" else "tot"])
            fo = [abs(F[(q["eos"], q["M"], b)]["tal_total"] + q["aether_only_total"]) for q in rr if (q["eos"], q["M"], b) in F]
            ax.plot([q["C"] for q in rr if (q["eos"], q["M"], b) in F], fo, "x", ms=4, color="C3", label=t["first"])
            ax.axhline(1.6e-9, color="r", lw=1, label=t["bound"]); ax.set_yscale("log"); ax.set_xlabel(t["C"]); ax.set_title(t[b]); ax.grid(alpha=0.3)
        axs[0].set_ylabel("|" + t["a2"] + "|"); axs[1].legend(*axs[0].get_legend_handles_labels(), fontsize=7, loc="lower right"); save(fig, "fig10_route2_terms", lang)
        fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.5))
        C = [q["C"] for q in CO]
        axs[0].plot(C, [q["new_dsigma_prime_scalar"] for q in CO], "o", ms=3.5, label=t["new"]); axs[0].plot(C, [q["old_dsigma_prime_scalar"] for q in CO], "s", ms=3.5, label=t["old"])
        axs[0].set_xlabel(t["C"]); axs[0].set_ylabel(t["ds"]); axs[0].legend(fontsize=7); axs[0].grid(alpha=0.3)
        axs[1].plot(C, [abs(q["new_a2hat_cpl_noscalar"]) for q in CO], "o", mfc="none", ms=3.5, label=t["new"] + ", " + t["before"])
        axs[1].plot(C, [abs(q["new_a2hat_cpl"]) for q in CO], "o", ms=3.5, label=t["new"] + ", " + t["after"])
        axs[1].plot(C, [abs(q["old_a2hat_cpl_v2"]) for q in CO], "s", mfc="none", ms=3.5, label=t["old"] + ", " + t["before"])
        axs[1].plot(C, [abs(q["old_a2hat_cpl"]) for q in CO], "s", ms=3.5, label=t["old"] + ", " + t["after"])
        axs[1].axhline(1.6e-9, color="r", lw=1, label=t["bound"]); axs[1].set_yscale("log"); axs[1].set_xlabel(t["C"]); axs[1].set_ylabel(t["r1"]); axs[1].legend(fontsize=6.5); axs[1].grid(alpha=0.3)
        save(fig, "fig11_scalar_boost", lang)
        fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.5))
        lim = [q for q in PF if q["eos"] == "SLy" and q["M"] == 1.4][0]["sigma_pf"]
        rows = [dict(N=int(k.split("_")[0]), rout=float(k.split("_")[1]), sigma=(v["sigma"] if isinstance(v, dict) else v[0])) for k, v in SC.items()]
        for ro in sorted({q["rout"] for q in rows}):
            pts = sorted([q for q in rows if q["rout"] == ro], key=lambda q: q["N"])
            axs[0].plot([q["N"] for q in pts], [q["sigma"] for q in pts], "o-", ms=3, label=t["fem"] + "%g R" % ro)
        axs[0].axhline(lim, color="k", lw=1.2, label=t["lim"]); axs[0].set_xlabel(t["N"]); axs[0].set_ylabel(t["sig"]); axs[0].legend(fontsize=6.5); axs[0].grid(alpha=0.3)
        for N, mk in ((1600, "o"), (3200, "s")):
            pts = sorted([q for q in PV if q["N"] == N], key=lambda q: q["ratio"])
            axs[1].semilogx([q["ratio"] for q in pts], [q["ratio_sigma"] for q in pts], mk + "-", ms=3, label="sigma, N = %d" % N)
            axs[1].semilogx([q["ratio"] for q in pts], [q["ratio_sp"] for q in pts], mk + "--", ms=3, label="sigma', N = %d" % N)
        axs[1].set_xlabel(t["ratio"]); axs[1].set_ylabel("FEM / limit-flow"); axs[1].legend(fontsize=6.5); axs[1].grid(alpha=0.3)
        save(fig, "fig12_bench_sigma", lang)
    print("figures written")

if __name__ == "__main__":
    if "--check" in sys.argv:      # regenerate into a temporary folder and compare the PNG bytes
        import tempfile, hashlib, glob
        real = TOP; TOP = tempfile.mkdtemp(prefix="figs_v3_"); main(); bad = []
        for f in glob.glob(os.path.join(TOP, "*.png")):
            h = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
            if h(f) != h(os.path.join(real, os.path.basename(f))):
                bad.append(os.path.basename(f))
        print("figs_v3 check:", "PASS" if not bad else "FAIL %s" % bad, "(%d files)" % len(glob.glob(os.path.join(TOP, "*.png")))); sys.exit(1 if bad else 0)
    main()
