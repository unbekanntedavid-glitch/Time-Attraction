# -*- coding: utf-8 -*-
"""Figures of the TAL off-shell action gate (EN and HU). Called by tal_offshell_action_gate.py; deterministic PNG output.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.ticker import FuncFormatter
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10, "svg.hashsalt": "tal", "path.simplify": False})
META = {"Software": None}

LAB = {
 "EN": dict(tests=["lab WEP\n(MICROSCOPE,\nEot-Wash)", "LLR\n(Nordtvedt)", "Cassini\n1-gamma", "MORE\ndetectable", "6 pulsars\n(SEP+dipole)", "clocks\n(redshift, alpha)", "c_GW = c_EM\n(GW170817)", "local micro-\nscopic origin", "TAL-BD\ndifference"],
            title1="Consistency matrix at the r2 benchmark alpha_Y = %s (one parameter for every test)",
            cell_pass="pass", cell_fail="fail", cell_na="n.a.", noeff="no effect", yes="yes", no="no",
            leg=["passes", "excluded", "not applicable / not tested", "structural property: no"],
            title2="Allowed alpha_Y per action versus the r2 MORE window", xl2="alpha_Y upper bound (95 %-type caps; arrow: lab WEP or other cap far outside)",
            win="r2 MORE window", bench="benchmark", lab_lab="lab WEP", lab_llr="LLR", lab_cas="Cassini", lab_psr="pulsars", lab_clk="clocks", lab_gw="GW170817",
            title3a="Neutron-star charge ratio s/s_BD (SLy, 1.4401 Msun)", title3b="J0337+1715 SEP parameter at the benchmark (range over 6 EOSs)",
            xl3b="Delta predicted", voisin="Voisin et al. 2020 (95 %)", arch="Archibald et al. 2018 (95 %)", s_half="s_TAL = s_BD/2", s_one="BD",
            title4="Per-body charge deviation |K - 1|: fluid / total stress versus conformal versus field level", yl4="|K - 1|",
            g4=["fluid = total stress (F1)", "conformal (BD)", "field level: kinetic nucleon pressure (B')"],
            title5="F6-c: neutron-star charge ratio depends on the free threshold density", xl5="threshold rho_th / rho_sat", yl5="s / s_BD at 1.4401 Msun",
            bodies={"lab_TiAlV": "1 kg TiAlV", "lab_PtRh": "1 kg PtRh", "Earth": "Earth", "Sun": "Sun", "WD_0.41058": "WD 0.41", "WD_1.319": "WD 1.32", "NS_SLy_1.4401": "NS 1.44 (SLy)"}),
 "HU": dict(tests=["labor WEP\n(MICROSCOPE,\nEöt-Wash)", "LLR\n(Nordtvedt)", "Cassini\n1-gamma", "MORE-vel\nkimutatható", "6 pulzár\n(SEP+dipól)", "órák\n(vöröseltolódás, alfa)", "c_GW = c_EM\n(GW170817)", "lokális mikro-\nszkopikus eredet", "TAL-BD\nkülönbség"],
            title1="Konzisztenciamátrix az r2 referenciapontban, alpha_Y = %s (minden teszthez egy paraméter)",
            cell_pass="átmegy", cell_fail="kizárt", cell_na="n. a.", noeff="nincs hatás", yes="igen", no="nem",
            leg=["átmegy", "kizárt", "nem alkalmazható / nem vizsgált", "szerkezeti tulajdonság: nem"],
            title2="Megengedett alpha_Y hatásonként az r2 MORE-ablakhoz képest", xl2="alpha_Y felső korlát (95 %-os típusú korlátok; nyíl: labor-WEP vagy más korlát messze kívül)",
            win="r2 MORE-ablak", bench="referenciapont", lab_lab="labor WEP", lab_llr="LLR", lab_cas="Cassini", lab_psr="pulzárok", lab_clk="órák", lab_gw="GW170817",
            title3a="Neutroncsillag-töltésarány s/s_BD (SLy, 1,4401 Msun)", title3b="J0337+1715 SEP-paraméter a referenciapontban (6 EOS tartománya)",
            xl3b="jósolt Delta", voisin="Voisin és mtsai 2020 (95 %)", arch="Archibald és mtsai 2018 (95 %)", s_half="s_TAL = s_BD/2", s_one="BD",
            title4="Égitestenkénti töltéseltérés |K - 1|: folyadék / összfeszültség, konform és mezőszint", yl4="|K - 1|",
            g4=["folyadék = összfeszültség (F1)", "konform (BD)", "mezőszint: nukleonok kinetikus nyomása (B')"],
            title5="F6-c: a neutroncsillag-töltésarány a szabad küszöbsűrűségtől függ", xl5="küszöb rho_th / rho_sat", yl5="s / s_BD 1,4401 Msun-nál",
            bodies={"lab_TiAlV": "1 kg TiAlV", "lab_PtRh": "1 kg PtRh", "Earth": "Föld", "Sun": "Nap", "WD_0.41058": "FT 0,41", "WD_1.319": "FT 1,32", "NS_SLy_1.4401": "NCS 1,44 (SLy)"}),
}
ALAB = {"EN": {}, "HU": {}}
SHORT = {"GR": "GR (reference)", "C": "C  conformal (BD = II-Conf)", "F1a": "F1-a  Brown fluid, clock C-a", "F1b": "F1-b  Brown fluid, clock C-b (H0)",
         "F2s": "F2-s  Brown eps(n,s)", "F2n": "F2-n  rest-mass coupling", "F2u": "F2-u  internal-energy coupling", "F2p": "F2-p  whole Lagrangian x e^-phi",
         "F3g": "F3-g  F1 + e^-phi F^2", "F6a": "F6-a  vector-disformal (aether)", "F6b": "F6-b  vector-disformal, photons on g",
         "F6c": "F6-c  pressure form factor", "F6d": "F6-d  two conformal scalars", "A": "A  f(phi) L_SM (audit)", "B": "B  f(phi) L_QCD (audit)", "Bp": "B'  3 p_kin phi (audit)"}
SHORT_HU = {"GR": "GR (viszonyítás)", "C": "C  konform (BD = II-Conf)", "F1a": "F1-a  Brown-folyadék, C-a óra", "F1b": "F1-b  Brown-folyadék, C-b óra (H0)",
            "F2s": "F2-s  Brown eps(n,s)", "F2n": "F2-n  nyugalmitömeg-csatolás", "F2u": "F2-u  belsőenergia-csatolás", "F2p": "F2-p  egész Lagrange-fv. x e^-phi",
            "F3g": "F3-g  F1 + e^-phi F^2", "F6a": "F6-a  vektor-diszform (éter)", "F6b": "F6-b  vektor-diszform, fotonok g-n",
            "F6c": "F6-c  nyomásfüggő formafaktor", "F6d": "F6-d  két konform skalár", "A": "A  f(phi) L_SM (audit)", "B": "B  f(phi) L_QCD (audit)", "Bp": "B'  3 p_kin phi (audit)"}

def sci(x, hu=False, nd=2):
    if x is None or x != x: return "-"
    if x == math.inf: return "inf"
    if x == 0: return "0"
    m, e = ("%.*e" % (nd - 1, x)).split("e"); s = "%se%d" % (m, int(e))
    return s.replace(".", ",") if hu else s
def fmt_axis(hu):
    return FuncFormatter(lambda v, p: (("%g" % v).replace(".", ",") if hu else "%g" % v))

def _num(v):
    return float("nan") if v is None else float(v)

def fig_matrix(out, J, lang):
    L = LAB[lang]; hu = lang == "HU"; names = SHORT_HU if hu else SHORT
    rows = [r for r in J["matrix"]]; bench = J["anchors"]["alphaY_bench"]
    keys = ["cap_lab", "cap_llr", "cap_cassini", "more", "cap_pulsar", "cap_clock", "cap_gw", "micro", "keeps"]
    grid = []; text = []
    for r in rows:
        g = []; t = []
        for k in keys:
            if k == "more":
                lo = _num(r.get("more_lo"))
                if r["action"] == "GR": g.append(2); t.append(L["cell_na"])
                elif lo != lo: g.append(2); t.append(L["cell_na"])
                else: g.append(0 if lo <= bench else 1); t.append(">" + sci(lo, hu))
            elif k == "micro":
                ok = str(r.get("micro", "")).startswith("yes"); g.append(0 if ok else 3); t.append(L["yes"] if ok else L["no"])
            elif k == "keeps":
                kp = r.get("keeps_TAL_BD_difference")
                if kp is None: g.append(2); t.append(L["cell_na"])
                else: g.append(0 if kp else 3); t.append(L["yes"] if kp else L["no"])
            else:
                v = _num(r.get(k))
                if v != v and k in ("cap_clock", "cap_gw") and r["action"] not in ("GR", "A", "B", "Bp"):
                    g.append(0); t.append(L["noeff"])
                elif v != v: g.append(2); t.append(L["cell_na"])
                else:
                    g.append(0 if bench <= v else 1); t.append("<" + sci(v, hu) if v < 1e3 else "<" + (">1e3" if not hu else ">1e3"))
        grid.append(g); text.append(t)
    fig, ax = plt.subplots(figsize=(12.6, 7.4))
    cmap = ListedColormap(["#7fc97f", "#f0027f", "#d9d9d9", "#fdc086"])
    ax.imshow(grid, cmap=cmap, vmin=-0.5, vmax=3.5, aspect="auto")
    for i, t in enumerate(text):
        for j, s in enumerate(t):
            s = s.replace("<>1e3", "no cap" if not hu else "nincs korlát")
            ax.text(j, i, s, ha="center", va="center", fontsize=7)
    ax.set_xticks(range(len(keys))); ax.set_xticklabels(L["tests"], fontsize=7.5)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([names[r["action"]] for r in rows], fontsize=8)
    ax.xaxis.tick_top()
    ax.set_title(L["title1"] % sci(bench, hu, 4), fontsize=10, pad=58)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=c, label=l) for c, l in zip(["#7fc97f", "#f0027f", "#d9d9d9", "#fdc086"], L["leg"])], loc="upper center",
              bbox_to_anchor=(0.5, -0.02), ncol=4, fontsize=8, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(out, "fig1_consistency_matrix_%s.png" % lang), dpi=170, metadata=META); plt.close(fig)

def fig_caps(out, J, lang):
    L = LAB[lang]; hu = lang == "HU"; names = SHORT_HU if hu else SHORT
    rows = [r for r in J["matrix"] if r["action"] != "GR"]
    lo, hi = J["anchors"]["window"]; bench = J["anchors"]["alphaY_bench"]
    fig, ax = plt.subplots(figsize=(10.5, 6.6))
    ax.axvspan(lo, hi, color="#cfe8ff", label=L["win"]); ax.axvline(bench, color="k", ls="--", lw=1, label=L["bench"] + " %s" % sci(bench, hu, 3))
    mk = [("cap_lab", "o", L["lab_lab"]), ("cap_llr", "s", L["lab_llr"]), ("cap_cassini", "^", L["lab_cas"]), ("cap_pulsar", "D", L["lab_psr"]),
          ("cap_clock", "v", L["lab_clk"]), ("cap_gw", "P", L["lab_gw"])]
    XMIN, XMAX = 1e-13, 1e-1
    for i, r in enumerate(rows):
        ca = _num(r.get("cap_all"))
        if ca == ca: ax.barh(i, max(min(ca, XMAX), XMIN) - XMIN, left=XMIN, color="#999999", alpha=0.35, height=0.6)
        for k, m, lab in mk:
            v = _num(r.get(k))
            if v != v or v == math.inf: continue
            if v > XMAX: ax.annotate("", xy=(XMAX, i), xytext=(XMAX / 6, i), arrowprops=dict(arrowstyle="->", lw=0.8)); continue
            ax.plot([max(v, XMIN)], [i], m, ms=5, label=lab, color={"o": "C3", "s": "C1", "^": "C0", "D": "C2", "v": "C4", "P": "C5"}[m])
    ax.set_xscale("log"); ax.set_xlim(XMIN, XMAX)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([names[r["action"]] for r in rows], fontsize=8); ax.invert_yaxis()
    ax.set_xlabel(L["xl2"]); ax.set_title(L["title2"])
    h, l = ax.get_legend_handles_labels(); seen = {}
    for hh, ll in zip(h, l): seen.setdefault(ll, hh)
    ax.legend(seen.values(), seen.keys(), fontsize=7.5, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(out, "fig2_alphaY_caps_%s.png" % lang), dpi=170, metadata=META); plt.close(fig)

def fig_pulsar(out, J, lang):
    L = LAB[lang]; hu = lang == "HU"; names = SHORT_HU if hu else SHORT
    rows = [r for r in J["matrix"] if r["action"] not in ("GR", "A", "B", "Bp")]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 5.6))
    sr = [_num(r.get("s_ratio")) for r in rows]
    a1.barh(range(len(rows)), sr, color=["C2" if abs(x - 0.5) < 1e-6 else ("C0" if abs(x - 1) < 1e-6 else "C1") for x in sr])
    a1.axvline(0.5, color="C2", ls=":", lw=1, label=L["s_half"]); a1.axvline(1.0, color="C0", ls=":", lw=1, label=L["s_one"])
    for i, x in enumerate(sr): a1.text(x + 0.03, i, sci(x, hu, 3), va="center", fontsize=7)
    a1.set_yticks(range(len(rows))); a1.set_yticklabels([names[r["action"]] for r in rows], fontsize=8); a1.invert_yaxis()
    a1.set_title(L["title3a"]); a1.legend(fontsize=7.5, loc="lower right"); a1.xaxis.set_major_formatter(fmt_axis(hu)); a1.set_xlim(-0.2, 3.6)
    sep = J["sep_J0337_bench"]; e = J["experiments"]
    a2.axvspan(e["SEP_Voisin95"]["c"] - e["SEP_Voisin95"]["half95"], e["SEP_Voisin95"]["c"] + e["SEP_Voisin95"]["half95"], color="#e5f5e0", label=L["voisin"])
    a2.axvline(-e["SEP_Archibald95"]["lim"], color="C3", ls="--", lw=1, label=L["arch"]); a2.axvline(e["SEP_Archibald95"]["lim"], color="C3", ls="--", lw=1)
    for i, r in enumerate(rows):
        s = sep.get(r["action"])
        if not s: continue
        a2.plot([s["min"], s["max"]], [i, i], "-", color="k", lw=3); a2.plot([s["per_eos"]["SLy"]], [i], "o", color="w", mec="k", ms=4)
    a2.set_yticks(range(len(rows))); a2.set_yticklabels([]); a2.invert_yaxis(); a2.set_title(L["title3b"]); a2.set_xlabel(L["xl3b"])
    a2.xaxis.set_major_formatter(FuncFormatter(lambda v, p: sci(v, hu, 2) if v else "0")); a2.legend(fontsize=7.5, loc="lower left")
    for lab in a2.get_xticklabels(): lab.set_rotation(30)
    fig.tight_layout(); fig.savefig(os.path.join(out, "fig3_pulsar_sep_%s.png" % lang), dpi=170, metadata=META); plt.close(fig)

def fig_bodies(out, J, brows, lang):
    L = LAB[lang]; hu = lang == "HU"
    order = ["lab_TiAlV", "lab_PtRh", "Earth", "Sun", "WD_0.41058", "WD_1.319", "NS_SLy_1.4401"]
    B = {r["body"]: r for r in brows}
    fig, ax = plt.subplots(figsize=(10.5, 5.4)); w = 0.26
    for j, (key, col) in enumerate((("K_fluid_minus1", "C2"), ("K_conf_minus1", "C0"), ("K_fieldlevel_Bprime_minus1", "C3"))):
        xs = []; ys = []
        for i, b in enumerate(order):
            v = abs(_num(B[b].get(key)))
            if v == v and v > 0: xs.append(i + (j - 1) * w); ys.append(v)
        ax.bar(xs, ys, width=w, color=col, label=L["g4"][j])
        for x, y in zip(xs, ys): ax.text(x, y * 1.6, sci(y, hu, 2), ha="center", fontsize=6.5, rotation=90)
    ax.set_yscale("log"); ax.set_ylim(1e-28, 1e4); ax.set_xticks(range(len(order))); ax.set_xticklabels([L["bodies"][b] for b in order])
    ax.set_ylabel(L["yl4"]); ax.set_title(L["title4"]); ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.07), ncol=3, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(out, "fig4_body_charges_%s.png" % lang), dpi=170, metadata=META); plt.close(fig)

def fig_ff(out, J, ffrows, lang):
    L = LAB[lang]; hu = lang == "HU"
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    for k, n in enumerate(["SLy", "APR4", "T1", "T2", "MPA1", "H4"]):
        pts = sorted((r["rho_th_over_rho_sat"], r["s_ratio"]) for r in ffrows if r["eos"] == n and 0 < r["rho_th_over_rho_sat"] < math.inf)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], ["o-", "s--", "^:", "v-", "D--", "P-"][k], ms=4, mfc="none" if k == 2 else None, label=n)
    ax.axhline(0.5, color="k", ls=":", lw=1); ax.axhline(1.0, color="k", ls=":", lw=1)
    ax.set_xscale("log"); ax.set_xlabel(L["xl5"]); ax.set_ylabel(L["yl5"]); ax.set_title(L["title5"], fontsize=9.5)
    ax.set_xticks([0.25, 0.5, 1, 2, 4, 8]); ax.xaxis.set_minor_formatter(FuncFormatter(lambda v, p: ""))
    ax.yaxis.set_major_formatter(fmt_axis(hu)); ax.xaxis.set_major_formatter(fmt_axis(hu)); ax.legend(fontsize=7.5)
    fig.tight_layout(); fig.savefig(os.path.join(out, "fig5_formfactor_%s.png" % lang), dpi=170, metadata=META); plt.close(fig)

def make_all(out, J, nsrows, ffrows, brows):
    for lang in ("EN", "HU"):
        fig_matrix(out, J, lang); fig_caps(out, J, lang); fig_pulsar(out, J, lang); fig_bodies(out, J, brows, lang); fig_ff(out, J, ffrows, lang)
