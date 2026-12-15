#!/usr/bin/env python3
"""figs.py - figures (EN and HU) of the alpha2-hat rescue study from results/*.json.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import rescue_core as RC
OUT = os.path.join(HERE, "results"); FIG = os.path.join(HERE, "figures"); os.makedirs(FIG, exist_ok=True)
J = lambda n: json.load(open(os.path.join(OUT, n + ".json"))); S = J("summary"); B = RC.BOUND
LIC = {"EN": "(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0",
       "HU": "(c) 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0"}
T = {"EN": dict(bound="solitary-pulsar bound 1.6e-9 (Shao et al. 2013)", worst="largest |alpha2-hat| (6 EOS x 4 masses)",
        a="(a) conformal admixture a/b at fixed 1-gamma", g="(b) cubic galileon (Vainshtein), threshold density",
        s="(c) saturated coupling B/2 = s tanh(phi/s)", f="(d) thin-shell model, charge fraction f",
        ax_a="a/b", ax_g="rho_V [g/cm^3]", ax_s="s", ax_f="f", sun="solar-system side excluded (>1 % at the Sun)",
        dip="J1738+0333 dipole excluded", r1="Route 1 (no rescue)",
        t2="Mechanisms at their best allowed setting (Route-1 tension indicator, current sigma')", ylab2="log10(|alpha2-hat| / 1.6e-9)",
        pass_="below bound", fail_="above bound", t3="(a) aether choice scan  (b) aether-scalar coupling c_i(1+b phi)",
        c14="c14", t4="Galileon: interior scalar, SLy 1.4 Msun", r="r / R", phin="phi(r) / phi_linear(R)", lin="linear (TAL)",
        names=["Route 1\n(TAL)", "Yukawa\nrange", "aether\nchoice", "c_i(phi)\ncoupling", "quadratic\nA(phi)", "saturated\ncoupling", "thin\nshell", "conformal\nadmixture", "cubic\ngalileon"]),
     "HU": dict(bound="magányos pulzár korlát 1,6e-9 (Shao és mtsai 2013)", worst="legnagyobb |alfa2-kalap| (6 EOS x 4 tömeg)",
        a="(a) konform hozzákeverés a/b rögzített 1-gamma mellett", g="(b) köbös galileon (Vainshtein), küszöbsűrűség",
        s="(c) telítődő csatolás B/2 = s tanh(phi/s)", f="(d) vékonyhéj-modell, töltéshányad f",
        ax_a="a/b", ax_g="rho_V [g/cm^3]", ax_s="s", ax_f="f", sun="naprendszer oldalon kizárt (>1 % a Napnál)",
        dip="J1738+0333 dipól alapján kizárt", r1="1. út (mentés nélkül)",
        t2="Mechanizmusok a legjobb megengedett beállításon (1. út feszültségjelző, jelenlegi sigma')", ylab2="log10(|alfa2-kalap| / 1,6e-9)",
        pass_="a korlát alatt", fail_="a korlát fölött", t3="(a) éter-választás pásztázás  (b) éter-skalár csatolás c_i(1+b phi)",
        c14="c14", t4="Galileon: belső skalármező, SLy 1,4 Msun", r="r / R", phin="phi(r) / phi_lineáris(R)", lin="lineáris (TAL)",
        names=["1. út\n(TAL)", "Yukawa-\nhatótáv", "éter-\nválasztás", "c_i(phi)\ncsatolás", "négyzetes\nA(phi)", "telítődő\ncsatolás", "vékony-\nhéj", "konform\nhozzákev.", "köbös\ngalileon"])}
def fig1(L):
    t = T[L]; fig, ax = plt.subplots(2, 2, figsize=(11, 8.2))
    for a_, key, xs, ws, ttl, xl in ((ax[0, 0], "admix", S["admix"]["grid"][1:], S["admix"]["worst"][1:], t["a"], t["ax_a"]),
                                     (ax[0, 1], "gal", S["galileon"]["grid"], S["galileon"]["worst"], t["g"], t["ax_g"]),
                                     (ax[1, 0], "sat", S["saturation"]["grid"], S["saturation"]["worst"], t["s"], t["ax_s"]),
                                     (ax[1, 1], "thin", S["thin"]["grid"], S["thin"]["worst"], t["f"], t["ax_f"])):
        a_.loglog(xs, ws, "o-", color="C0", label=t["worst"]); a_.axhline(B, color="k", ls=":", label=t["bound"])
        a_.set_title(ttl, fontsize=10); a_.set_xlabel(xl); a_.grid(alpha=0.3, which="both")
        if key == "gal":
            a_.axvspan(1, S["galileon"]["rhoV_min_1pc_surface"], color="C3", alpha=0.15, label=t["sun"]); a_.set_xlim(10, 2e6)
        if key == "sat":
            a_.axvspan(1e-10, 2e-9, color="C1", alpha=0.15, label=t["dip"])
        if key == "thin":
            a_.axvspan(min(xs) / 2, max(xs) * 2, color="C1", alpha=0.15, label=t["dip"])
        a_.legend(fontsize=7.5)
    fig.text(0.01, 0.005, LIC[L], fontsize=7); fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(os.path.join(FIG, "fig1_mechanism_scans_%s.png" % L), dpi=150); plt.close(fig)
def fig2(L):
    t = T[L]; r1 = S["route1"]["a2_cpl"][1]
    vals = [r1, r1, S["cancel"]["min_worst"] if S["cancel"] else np.nan, S["bcoup"]["worst_at_best_b"] if S["bcoup"] else np.nan,
            S["quad"]["worst_at_phistar_1p4e7"], S["saturation"]["worst"][S["saturation"]["grid"].index(1e-9)],
            S["thin"]["worst"][S["thin"]["grid"].index(1e-3)], S["admix"]["worst"][S["admix"]["grid"].index(1000.0)],
            S["galileon"]["worst"][S["galileon"]["grid"].index(1000.0)]]
    other_fail = [False, False, False, False, True, True, True, False, False]   # excluded by another bound (PPN beta, J1738 dipole)
    fig, ax = plt.subplots(figsize=(11, 4.8)); x = np.arange(len(vals)); y = np.log10(np.array(vals) / B)
    col = ["C3" if (v > 0 or o) else "C2" for v, o in zip(y, other_fail)]
    ax.bar(x, y, color=col); ax.axhline(0, color="k", lw=1)
    for i, o in enumerate(other_fail):
        if o and y[i] < 0:
            ax.text(i, y[i] - 0.25, "*", ha="center", fontsize=14)
    ax.set_xticks(x); ax.set_xticklabels(t["names"], fontsize=8); ax.set_ylabel(t["ylab2"]); ax.set_title(t["t2"], fontsize=10)
    ax.text(0.99, 0.95, "* " + t["dip"], transform=ax.transAxes, ha="right", fontsize=8); ax.grid(axis="y", alpha=0.3)
    fig.text(0.01, 0.005, LIC[L], fontsize=7); fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(FIG, "fig2_verdicts_%s.png" % L), dpi=150); plt.close(fig)
def fig3(L):
    t = T[L]; fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    if S["cancel"]:
        c = J("cancel")["rows"]
        for i, c2 in enumerate(sorted(set(r["c2"] for r in c))):
            c14s = sorted(set(r["c14"] for r in c if r["c2"] == c2))
            w = [max(abs(r["a2_cpl"]) for r in c if r["c2"] == c2 and r["c14"] == k) for k in c14s]
            ax[0].loglog(c14s, w, "o-", label="c2 = %.1e" % c2)
        ax[0].axhline(B, color="k", ls=":", label=t["bound"]); ax[0].set_xlabel(t["c14"]); ax[0].set_ylabel(t["worst"]); ax[0].legend(fontsize=7.5); ax[0].grid(alpha=0.3, which="both")
    if S["bcoup"]:
        bc = J("bcoup")["rows"]; bs = np.linspace(0.8 * S["bcoup"]["b_cancel_range"][0], 1.2 * S["bcoup"]["b_cancel_range"][1], 400)
        for r in bc:
            ax[1].plot(bs, np.abs(r["a2_b0"] + bs * r["da2_db"]), lw=0.7, color="C0", alpha=0.6)
        ax[1].set_yscale("log"); ax[1].axhline(B, color="k", ls=":", label=t["bound"]); ax[1].set_xlabel("b"); ax[1].set_ylabel("|alpha2-hat|"); ax[1].legend(fontsize=7.5); ax[1].grid(alpha=0.3)
    fig.suptitle(t["t3"], fontsize=10); fig.text(0.01, 0.005, LIC[L], fontsize=7); fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(os.path.join(FIG, "fig3_cancellation_%s.png" % L), dpi=150); plt.close(fig)
def fig4(L, prof):
    t = T[L]; fig, ax = plt.subplots(figsize=(7.5, 4.6))
    for lab, (r, ph, R, phR) in prof.items():
        ax.semilogy(r / R, ph / phR, label=lab)
    ax.set_xlabel(t["r"]); ax.set_ylabel(t["phin"]); ax.set_title(t["t4"], fontsize=10); ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")
    fig.text(0.01, 0.005, LIC[L], fontsize=7); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(FIG, "fig4_galileon_profile_%s.png" % L), dpi=150); plt.close(fig)
if __name__ == "__main__":
    import rescue as R
    st = RC.star("SLy", 1.4); I = RC.interior(st); prof = {}
    prof["linear (TAL)"] = (I["r"], I["phi"], st.R, I["phi"][-1])
    for rv in (1e2, 1e3, 1e5):
        r, ph, info = R.profile_galileon(st, rv); prof["rho_V = %.0e g/cm^3" % rv] = (r, ph, st.R, I["phi"][-1])
    for L in ("EN", "HU"):
        fig1(L); fig2(L); fig3(L); fig4(L, prof)
    print("figures written", sorted(os.listdir(FIG)))
