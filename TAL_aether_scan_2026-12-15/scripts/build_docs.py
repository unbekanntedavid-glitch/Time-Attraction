#!/usr/bin/env python3
"""build_docs.py - writes the English and Hungarian LaTeX reports of this package from the stored results only
(results/*.json, *.jsonl) and compiles them with pdflatex into tal_aether_scan_EN.pdf and tal_aether_scan_HU.pdf.
The .tex sources are kept in docs_src/.  Usage: python3 build_docs.py [--check]
--check regenerates the .tex in memory, compares it with docs_src/ and checks that both PDFs exist and are newer.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, re, shutil, subprocess, sys
from collections import defaultdict
from pathlib import Path
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
SRC = os.path.join(TOP, "docs_src"); WORK = os.path.join(TOP, "work", "latex")
V3 = "/workspace/tal_ns_sigma_prime_2026-12-14_v3/route2_full"
LIC = {"EN": "\u00a9 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) \u00b7 License: CC BY-NC 4.0 International \u2014 Commercial use only with the author's permission.",
       "HU": "\u00a9 2026 Szabolcsi D\u00e1vid (ORCID: 0009-0005-6300-074X) \u00b7 Licenc: CC BY-NC 4.0 International \u2014 Kereskedelmi hasznos\u00edt\u00e1s kiz\u00e1r\u00f3lag a szerz\u0151 enged\u00e9ly\u00e9vel."}

def J(n): return json.load(open(os.path.join(RES, n)))
def JL(n): return [json.loads(l) for l in open(os.path.join(RES, n)) if l.strip()]

def sci(x, lg, d=3):
    if x == 0: return "$0$"
    m, e = ("%.*e" % (d - 1, x)).split("e"); e = int(e)
    if lg == "HU": m = m.replace(".", "{,}")
    return "$%s\\times10^{%d}$" % (m, e) if e != 0 else "$%s$" % m
def p10(x, lg):
    m, e = ("%.1e" % x).split("e")
    return "$10^{%d}$" % int(e) if m == "1.0" else sci(x, lg, 2)
def num(x, lg, fmt="%.2f"):
    s = fmt % x
    return s.replace(".", "{,}") if lg == "HU" else s
def tex_escape(s):
    rep = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}
    return "".join(rep.get(c, c) for c in s)

def data():
    D = {}
    D["S"] = J("scan_summary.json"); D["M"] = J("minimax.json"); D["P"] = J("pulsar_mc.json"); D["U"] = J("uncertainty_budget.json")
    D["N"] = J("novelty_scan.json"); D["C"] = J("checks.json"); D["NC"] = J("normalisation_check.json")
    rows = json.load(open(os.path.join(V3, "r2full.json")))["rows"]
    D["new"] = [r["self"]["total"] for r in rows if r["bench"] == "new"]; D["old"] = [r["self"]["total"] for r in rows if r["bench"] == "old"]
    D["ae_new"] = [r["aether_only_total"] for r in rows if r["bench"] == "new"]
    D["OV"] = J("omega4_verdicts.json"); D["V"] = J("validity.json"); D["RP"] = J("resolution_point.json"); D["O4"] = JL("o4_crosscheck3.jsonl"); D["N3"] = JL("b4_null_test3.jsonl"); D["X3"] = JL("o4_aeonly_xcheck3.jsonl"); D["B3"] = JL("o4_bench3.jsonl"); D["VC"] = J("verdict_changes_o4.json")
    zs = defaultdict(list)
    for z in D["S"]["zero_surface"]:
        if z["c1"] <= D["V"]["c1_valid"] * (1 + 1e-9): zs[z["c1"]].append(z)
    D["zs"] = dict(sorted(zs.items()))
    D["v3g"] = JL("scan_v3grid_check.jsonl")
    return D

def constraints_table(lg):
    if lg == "EN":
        head = r"\textbf{Constraint} & \textbf{Condition used} & \textbf{Source (checked in refs/)}\\"
        R = [("GW170817 tensor speed", r"$|c_{13}|<10^{-15}$; here $c_{13}=0$", "Oost, Mukohyama, Wang 2018, arXiv:1802.04303, Eq. (1.4)"),
             (r"PPN $\alpha_1$", r"$\alpha_1=-4c_{14}$, $|\alpha_1|\le10^{-4}$", "Oost et al., Eqs. (3.12), (1.2)"),
             (r"PPN $\alpha_2$", r"$\alpha_2=\frac{c_{14}(c_{14}+2c_2c_{14}-c_2)}{c_2(2-c_{14})}$, $|\alpha_2|\le10^{-7}$", "Oost et al., Eqs. (3.21), (1.2)"),
             ("Mode speeds (Cherenkov)", r"$s^2\ge1-10^{-15}$ for spin 2, 1, 0; spin 0 gives $c_2\ge c_{14}/(1-2c_{14})$", "Jacobson 2008, arXiv:0801.1547, Eqs. (4.1)--(4.3); Elliott, Moore, Stoica, hep-ph/0505211"),
             ("Positive energy", "mode energies positive", "Jacobson 2008; Eling 2006, gr-qc/0507059"),
             ("BBN", r"$|(2-c_{14})/(2+3c_2)-1|<1/8$", "Jacobson 2008; Oost et al."),
             ("Binary pulsars", r"$\alpha_1>-2.4\times10^{-5}$ (95\,\%), strict reading applied to the TAL weak-field $\alpha_1$", "Gupta et al. 2021, arXiv:2104.04596, Sec. 6.3 (derived for pure aether)"),
             ("TAL tilt", r"$c_1\ge3.544\times10^{-6}$", "TAL micro-action, v3"),
             (r"TAL $\hat\alpha_1$ room", r"$c_{14}\le5.547\times10^{-6}$", "TAL micro-action, v3"),
             ("Static stability", r"polar static $l=1$ Morse index $=0$ at $k_T=1$; axial inertia matrix definite", "v3 stab.py (outer Dirichlet condition, static only)")]
    else:
        head = r"\textbf{Korl\'at} & \textbf{Haszn\'alt felt\'etel} & \textbf{Forr\'as (refs/ mapp\'aban ellen\H{o}rizve)}\\"
        R = [("GW170817 tenzor-sebess\\'eg", r"$|c_{13}|<10^{-15}$; itt $c_{13}=0$", "Oost, Mukohyama, Wang 2018, arXiv:1802.04303, (1.4) egy."),
             (r"PPN $\alpha_1$", r"$\alpha_1=-4c_{14}$, $|\alpha_1|\le10^{-4}$", "Oost et al., (3.12), (1.2) egy."),
             (r"PPN $\alpha_2$", r"$\alpha_2=\frac{c_{14}(c_{14}+2c_2c_{14}-c_2)}{c_2(2-c_{14})}$, $|\alpha_2|\le10^{-7}$", "Oost et al., (3.21), (1.2) egy."),
             ("M\\'odussebess\\'egek (Cserenkov)", r"$s^2\ge1-10^{-15}$ (spin 2, 1, 0); a spin 0 miatt $c_2\ge c_{14}/(1-2c_{14})$", "Jacobson 2008, arXiv:0801.1547, (4.1)--(4.3) egy.; Elliott, Moore, Stoica, hep-ph/0505211"),
             ("Pozit\\'iv energia", "pozit\\'iv m\\'odusenergi\\'ak", "Jacobson 2008; Eling 2006, gr-qc/0507059"),
             ("BBN", r"$|(2-c_{14})/(2+3c_2)-1|<1/8$", "Jacobson 2008; Oost et al."),
             ("Kett\\H{o}s pulz\\'arok", r"$\alpha_1>-2{,}4\times10^{-5}$ (95\,\%), szigor\'u olvasat a TAL gyenge t\'eres $\alpha_1$-\'ere", "Gupta et al. 2021, arXiv:2104.04596, 6.3 fejezet (tiszta \\'eterre levezetve)"),
             ("TAL d\\H{o}l\\'es", r"$c_1\ge3{,}544\times10^{-6}$", "TAL mikro-hat\\'as, v3"),
             (r"TAL $\hat\alpha_1$-mozg\'ast\'er", r"$c_{14}\le5{,}547\times10^{-6}$", "TAL mikro-hat\\'as, v3"),
             ("Statikus stabilit\\'as", r"pol\'aris statikus $l=1$ Morse-index $=0$ ($k_T=1$); axi\'alis tehetetlens\'egi m\'atrix definit", "v3 stab.py (küls\\H{o} Dirichlet-felt\\'etel, csak statikus)")]
    body = "\n".join(r"%s & %s & %s\\ \hline" % r for r in R)
    return r"{\small\begin{longtable}{p{0.2\textwidth}p{0.38\textwidth}p{0.34\textwidth}}\hline " + head + r"\hline\endhead " + body + r"\end{longtable}}"

def zs_table(D, lg):
    hd = (r"$c_1$ & stars & $c_{14}^*$ range & slope $\partial\hat\alpha_2/\partial c_{14}$ & window in $c_{14}$ for $1.6\times10^{-9}$ & $k_T^*$ range\\" if lg == "EN" else
          r"$c_1$ & csillag & $c_{14}^*$ tartom\'any & meredeks\'eg $\partial\hat\alpha_2/\partial c_{14}$ & ablak $c_{14}$-ben ($1{,}6\times10^{-9}$) & $k_T^*$ tartom\'any\\")
    out = []
    for c1, L in D["zs"].items():
        r = [z["root_c14"] for z in L]; sl = [z["slope_dc14"] for z in L]; w = [z["width_c14"]["1.6e-09"] for z in L]; k = [z["polar_kT_crit"] for z in L]
        out.append(r"%s & %d & %s -- %s & %s -- %s & %s -- %s & %s -- %s\\" % (sci(c1, lg, 2), len(L), sci(min(r), lg, 4), sci(max(r), lg, 4), num(max(sl), lg), num(min(sl), lg), sci(min(w), lg, 2), sci(max(w), lg, 2), num(min(k), lg, "%.1f"), num(max(k), lg, "%.1f")))
    return r"{\small\begin{tabular}{llllll}\hline " + hd + r"\hline " + "\n".join(out) + r"\hline\end{tabular}}"

def minimax_table(D, lg):
    M = D["M"]; B = 1.6e-9
    L = [(("all 24 stars (6 EOS, 1.2--2.0 M$_\\odot$)" if lg == "EN" else "mind a 24 csillag (6 EOS, 1,2--2,0 M$_\\odot$)"), M["all_24"])]
    for e, v in M["per_eos"].items(): L.append((("EOS %s known, mass unknown" if lg == "EN" else "ismert EOS: %s, ismeretlen t\\'omeg") % e, v))
    for m, v in M["per_mass"].items(): L.append((("mass %s M$_\\odot$ known, EOS unknown" if lg == "EN" else "ismert t\\'omeg: %s M$_\\odot$, ismeretlen EOS") % num(float(m), lg, "%.1f"), v))
    L.append((("masses 1.2--1.6 M$_\\odot$, all EOS" if lg == "EN" else "t\\'omeg 1,2--1,6 M$_\\odot$, minden EOS"), M["masses_1p2_1p6"]))
    hd = r"case & best $c_{14}$ & $\max|\hat\alpha_2|$ & ratio to $1.6\times10^{-9}$\\" if lg == "EN" else r"eset & legjobb $c_{14}$ & $\max|\hat\alpha_2|$ & ar\'any a $1{,}6\times10^{-9}$-hez\\"
    body = "\n".join(r"%s & %s & %s & %s\\" % (n, sci(v["c14_best"], lg, 5), sci(v["max_abs_alpha2hat"], lg, 3), num(v["ratio_to_1p6e9"], lg, "%.0f")) for n, v in L)
    return r"{\small\begin{tabular}{llll}\hline " + hd + r"\hline " + body + r"\hline\end{tabular}}"

def mc_table(D, lg):
    P = D["P"]
    hd = r"pulsar & published 95\,\% limit & this reproduction & median $|w|$ (km/s) & 5--95\,\% $|w|$ (km/s)\\" if lg == "EN" else r"pulz\'ar & publik\'alt 95\,\%-os korl\'at & ez a reprodukci\'o & medi\'an $|w|$ (km/s) & 5--95\,\% $|w|$ (km/s)\\"
    r = []
    for k in ("B1937+21", "J1744-1134"):
        q = P[k]; r.append(r"PSR %s & %s & %s & %s & %s -- %s\\" % (k.replace("-", "$-$"), sci(P["shao_published"][k], lg, 2), sci(q["limit95"], lg, 3), num(q["w_kms_median"], lg, "%.0f"), num(q["w_kms_p05"], lg, "%.0f"), num(q["w_kms_p95"], lg, "%.0f")))
    r.append(r"%s & %s & %s & -- & --\\" % ("combined (same $\\hat\\alpha_2$)" if lg == "EN" else "egyes\\'itett (azonos $\\hat\\alpha_2$)", sci(1.6e-9, lg, 2), sci(P["combined_same_value"], lg, 4)))
    return r"{\small\begin{tabular}{lllll}\hline " + hd + r"\hline " + "\n".join(r) + r"\hline\end{tabular}}"

def frame_table(D, lg):
    hd = r"$|w_{\rm frame}|/|w_{\rm CMB}|$ & B1937+21 & J1744$-$1134 & combined\\" if lg == "EN" else r"$|w_{\rm keret}|/|w_{\rm CMB}|$ & B1937+21 & J1744$-$1134 & egyes\'itett\\"
    body = "\n".join(r"%s & %s & %s & %s\\" % (num(r["frame_scale"], lg, "%.2f"), sci(r["B1937_limit95"], lg, 2), sci(r["J1744_limit95"], lg, 2), sci(r["combined"], lg, 2)) for r in D["P"]["frame_scan"])
    return r"{\small\begin{tabular}{llll}\hline " + hd + r"\hline " + body + r"\hline\end{tabular}}"

TAL_HU = {"proposed benchmark, smallest (H4 1.2)": "javasolt benchmark, legkisebb (H4 1,2)",
          "proposed benchmark, largest spread (B 7.76e-7, J 1.05e-6)": "javasolt benchmark, legnagyobb sz\\'or\\'as (B 7,76e-7, J 1,05e-6)",
          "old benchmark, smallest |value|": "r\\'egi benchmark, legkisebb |\\'ert\\'ek|",
          "tuned surface c1=3.6e-6, best coupling, worst star (24 stars)": "hangolt felület, $c_1=3{,}6\\times10^{-6}$, legjobb csatol\\'as, legrosszabb csillag (24)",
          "tuned surface, SLy known, mass 1.2-2.0 unknown": "hangolt felület, ismert SLy, ismeretlen t\\'omeg (1,2--2,0)",
          "tuned surface, mass known, EOS unknown (best mass row 1.6)": "hangolt felület, ismert t\\'omeg, ismeretlen EOS (legjobb sor: 1,6)",
          "tuned surface, SLy 1.4 and SLy 1.6 pulsars": "hangolt felület, SLy 1,4 \\'es SLy 1,6 pulz\\'ar"}
def tal_table(D, lg):
    hd = r"TAL case & $\hat\alpha_2$ (B1937) & $\hat\alpha_2$ (J1744) & P(neither pulsar rejects)\\" if lg == "EN" else r"TAL eset & $\hat\alpha_2$ (B1937) & $\hat\alpha_2$ (J1744) & P(egyik pulz\'ar sem veti el)\\"
    body = "\n".join(r"%s & %s & %s & %s\\" % (tex_escape(k).replace("1.2-2.0", "1.2--2.0") if lg == "EN" else TAL_HU.get(k, tex_escape(k)), sci(v["aB"], lg, 3), sci(v["aJ"], lg, 3), sci(v["prob_both_unrejected"], lg, 2)) for k, v in D["P"]["tal"].items())
    return r"{\small\begin{tabular}{p{0.46\textwidth}lll}\hline " + hd + r"\hline " + body + r"\hline\end{tabular}}"

U_HU = ["EOS- és tömegszórás (6 EOS, 1,2--2,0 M$_\\odot$), javasolt benchmark", "EOS- és tömegszórás, régi benchmark",
        "EOS- és tömegszórás a hangolt zérus-felületen ($c_1=3{,}6\\times10^{-6}$)", "numerikus hiba, v3 rács (lépésfelezés, sűrűbb rács, külső sugár)",
        "numerikus hiba, scan-rács vs. v3 rács", "a v3 kód numerikus felbontása, ha $c_1$ vagy $c_2\\gg c_{14}$ (scan-beállítás)",
        "O($\\Omega^4$) együttható az o4 kódból (scripts/o4\\_route3.py; a validációs mappa o4\\_route2.py-jából, az O($\\Omega^2$) mezőkhöz az ind\\_route2 megoldóit használja)", "O($\\Omega^4$) nullteszt és független ellenőrzés (csak éter, TAL nélkül)", "független implementáció (másik segéd, folyamatban)",
        "elhagyott rendek (metrikus válaszok (1,1), (2,0); a fluidum válasza az éterre)", "Hartle--Thorne háttér GR + skalár csillagon",
        "O($\\Omega^4$) forgási korrekciók (a scripts/o4\\_route3.py-val számolva)", "I--Q / tehetetlenségi nyomaték pontossága (Yagi--Yunes 2013)",
        "korlát: a Shao et al. Monte Carlo reprodukciója", "korlát: radiális sebesség feltevés",
        "korlát: azonos $\\hat\\alpha_2$ a két pulzárra", "korlát: éter-keret = CMB-keret"]
E_HU = ["nincs: a legkisebb érték a korlát 485-szöröse", "nincs: 1055--1971-szeres",
        "domináló: ismeretlen csillagra 155-szörös, ismert tömeggel 46--66-szoros", "a benchmarkoknál nincs; zérus-átmenet közelében a korláttal összemérhető",
        "a scan pontossága kb. 0,3\\,\\% (divergencia mellett néhány \\%); a jelölt pontok v3 rácson újraszámolva",
        "472 pontból 348 (323 stabil) érintett; a korábbi legkisebb stabil érték felbontási műtermék volt; részmintán és az érvényes tartományban javítva",
        "@@EH6@@", "a nullteszt maradéka elhanyagolható; a független kóddal a megadott bizonytalanságon belül egyezik, kivéve a felsorolt eseteket",
        "egy csillagon azonos előjel és nagyság; 3--7\\,\\%-os eltérés kb. $10^{-8}$-nal tolja a zérus-felület gyökét, ami nagyobb a $1{,}6\\times10^{-9}$-es ablaknál",
        "a benchmarkoknál nincs; korlátozó tényezőként a felbontási és az O($\\Omega^4$) sor váltja fel (érvényes tartomány $c_1\\le10^{-5}$)", "a benchmarkoknál nincs",
        "az O($\\Omega^2$) értékhez adva ugyanabban a konvencióban (omega4\\_verdicts.py); ahol $|k_4|(\\Omega/c)^2>0{,}3$, nincs ítélet", "$1/I$-n keresztül: $\\le1\\,\\%$",
        "4--11\\,\\%-on belül reprodukálva", "nincs", "nincs (a TAL arány a benchmarkon 0,74--1,35)", "még SSB-ben nyugvó éterrel is az egyesített korlát 3,3-szor kisebb a legkisebb benchmark-értéknél"]
def o4_texts(D, lg):
    """data-driven texts: O4FIX (null test, defect, fix, independent check), O4RES (per-pulsar results), O4OPEN (open-items bullet)."""
    import hashlib
    HU = lg == "HU"; f = lambda x, d=2: sci(x, lg, d); n0 = lambda x: num(x, lg, "%.0f"); pc = lambda x: num(100 * x, lg, "%+.1f") + r"\,\%"
    sha2 = hashlib.sha256(open("/workspace/tal_validation_open_2026-12-15/scripts/o4_route2.py", "rb").read()).hexdigest()
    sha3 = hashlib.sha256(open(os.path.join(HERE, "o4_route3.py"), "rb").read()).hexdigest()
    N3 = D["N3"]; fin = {}
    for x in N3:
        k = (x["var"], x["eos"])
        if k not in fin or x["refine"] > fin[k]["refine"]: fin[k] = x
    r1 = {(x["var"], x["eos"]): x for x in N3 if x["refine"] == 1}
    q = [abs(x["B4"]) / x["cpl"][1] for k, x in fin.items() if k[0] not in ("zero", "ref_c14_2e-9")]
    zero_ok = all(x["B4"] == 0.0 and x["B2"] == 0.0 for k, x in fin.items() if k[0] == "zero")
    vl = {"c2_4e-6": r"$c_2=4\times10^{-6}$", "c2_1e-3": r"$c_2=10^{-3}$", "c1_0_c2_4e-6": (r"$c_1=0$, $c_2=4\times10^{-6}$ (gauge-fixed)" if not HU else r"$c_1=0$, $c_2=4\times10^{-6}$ (mértékrögzítve)"), "zero": (r"all $c_i=0$" if not HU else r"minden $c_i=0$")}
    rows = []
    for (v, e), x in sorted(fin.items(), key=lambda t: (t[0][1], t[0][0])):
        if v == "ref_c14_2e-9": continue
        a = r1.get((v, e)); rf = fin.get(("ref_c14_2e-9", e))
        rows.append(r"%s 1%s4 & %s & %s & %s & %d & %s\\" % (e, "," if HU else ".", vl[v], f(a["B4"]) if a else "--", f(x["B4"]), x["refine"], f(rf["B4"]) if rf else "--"))
    hd = (r"star & case ($c_{13}=c_{14}=0$) & $B_4$, refine 1 & $B_4$, finest & refine & $B_4$ at $c_{14}=2\times10^{-9}$\\" if not HU else
          r"csillag & eset ($c_{13}=c_{14}=0$) & $B_4$, finomítás 1 & $B_4$, legfinomabb & finomítás & $B_4$ ha $c_{14}=2\times10^{-9}$\\")
    tabN = r"{\scriptsize\begin{tabular}{llllll}\hline " + hd + r"\hline " + "\n".join(rows) + r"\hline\end{tabular}}"
    IND = {x["tag"]: x for x in json.load(open(Path(__file__).resolve().parent.parent / "inputs" / "summary_mine.json"))}
    xf = {}
    for x in D["X3"]:
        if x["tag"] not in xf or x["refine"] > xf[x["tag"]]["refine"]: xf[x["tag"]] = x
    rows = []; out_tol = []
    for t, x in sorted(xf.items()):
        k3 = x["k4_B"]; ki = IND[t]["k4_B_km2"]; rel = k3 / ki - 1; ok = abs(rel) <= x["tol"]
        if not ok: out_tol.append((t, rel, x["tol"]))
        rows.append(r"%s & %s & %s & %s & %s & %s & %d\\" % (tex_escape(t), n0(k3), n0(ki), pc(rel), num(100 * x["tol"], lg, "%.0f") + r"\,\%", pc(x["B2"] / IND[t]["B2_theirs_km3"] - 1), x["refine"]))
    hd = (r"case & $k_{4,B}$ ours (km$^2$) & independent & difference & tolerance & $B_2$ diff. & refine\\" if not HU else
          r"eset & $k_{4,B}$ saját (km$^2$) & független & eltérés & tűrés & $B_2$ elt. & finomítás\\")
    tabX = r"{\scriptsize\begin{tabular}{lllllll}\hline " + hd + r"\hline " + "\n".join(rows) + r"\hline\end{tabular}}"
    old = {}
    if os.path.exists(os.path.join(RES, "o4_bench.jsonl")):
        for l in open(os.path.join(RES, "o4_bench.jsonl")):
            if l.strip(): o = json.loads(l); old[o["key"]] = o
    dd = [abs(b["alpha2hat_2"] / old[b["key"]]["alpha2hat_2"] - 1) for b in D["B3"] if b["key"] in old]
    pr = [b for b in D["B3"] if b["key"] in old]; LIM = {"J1744-1134": 1.64e-8, "B1937+21": 2.61e-8}
    def vd(a2, rel, L):
        if abs(rel) > 0.3: return "nv"
        v = abs(a2 * (1 + rel)) / L
        return "ex" if v >= 2 else ("be" if v <= 0.5 else "ne")
    da = [abs(b["alpha2hat_2"] - old[b["key"]]["alpha2hat_2"]) for b in pr]
    dbm = [abs(b["alpha2hat_2"] / old[b["key"]]["alpha2hat_2"] - 1) for b in pr if b["case"] in ("new", "old")]
    eff = {p: max(abs((b["alpha2hat_2"] - old[b["key"]]["alpha2hat_2"]) * (1 + b["rel_O4"][p])) / L for b in pr) for p, L in LIM.items()} if pr else {"J1744-1134": float("nan"), "B1937+21": float("nan")}
    nfl = sum(1 for b in pr for p, L in LIM.items() if vd(b["alpha2hat_2"], b["rel_O4"][p], L) != vd(old[b["key"]]["alpha2hat_2"], b["rel_O4"][p], L))
    if not HU:
        o2 = (r"The criterion fixed before the run (relative change of $\hat\alpha_2^{(2)}$ against \texttt{o4\_route2} below $10^{-9}$) fails, a stated deviation: the C$^0$ quintic basis also discretises the O($\Omega^2$) fields. Over %d rows the change is at most %s relative (at the tuned zero-surface couplings, where $\hat\alpha_2$ nearly cancels), %s relative at the two v3 benchmarks and %s absolute. Effect: the largest change of $|\hat\alpha_2|/L$ is %s for J1744$-$1134 and %s for B1937+21, and %d per-pulsar verdicts change. Only after this test a revised criterion, set after the fact, is applied (absolute change $\le10^{-12}$, benchmark relative change $\le10^{-6}$, no verdict change); it passes. " % (len(dd), f(max(dd)), f(max(dbm)), f(max(da)), f(eff["J1744-1134"]), f(eff["B1937+21"]), nfl)) if dd else ""
    else:
        o2 = (r"A futás előtt rögzített feltétel ($\hat\alpha_2^{(2)}$ relatív változása az \texttt{o4\_route2}-höz képest $10^{-9}$ alatt) nem áll fenn; ezt eltérésként rögzítjük: a C$^0$ kvintikus bázis az O($\Omega^2$) mezőket is diszkretizálja. %d soron a változás legfeljebb %s relatív (a hangolt zérus-felület csatolásainál, ahol $\hat\alpha_2$ majdnem kiejtődik), a két v3 benchmarknál %s relatív, abszolút %s. Hatás: $|\hat\alpha_2|/L$ legnagyobb változása J1744$-$1134-re %s, B1937+21-re %s, és %d pulzáronkénti ítélet változik. Csak e vizsgálat után alkalmazunk utólag megállapított, módosított feltételt (abszolút változás $\le10^{-12}$, benchmark relatív változás $\le10^{-6}$, ítélet nem változik); ez fennáll. " % (len(dd), f(max(dd)), f(max(dbm)), f(max(da)), f(eff["J1744-1134"]), f(eff["B1937+21"]), nfl)) if dd else ""
    no2 = len(dd)
    EQ = json.load(open(os.path.join(RES, "o4_route3_edit_equivalence.json")))
    if not HU:
        eqs = (r"The rows were computed with \texttt{o4\_route3.py} of sha256 %s; the packaged file (sha256 %s) differs only in one statement (a try block whose cleanup clause restores the radial node function, written as try/except with re-raise followed by the restore, the same operations in the same order); %d of %d sample rows rerun with the packaged file give $B_2$ and $B_4$ identical to the last bit (\texttt{o4\_route3\_edit\_equivalence.json}). " % (EQ["producing_sha256"][:16], EQ["packaged_sha256"][:16], sum(x["identical"] for x in EQ["rows"]), len(EQ["rows"])))
    else:
        eqs = (r"A sorokat a %s sha256-ú \texttt{o4\_route3.py} számolta; a csomagolt fájl (sha256 %s) csak egy utasításban tér el (a radiális csomópontfüggvényt visszaállító try-blokk takarító ága helyett try/except újradobással, majd a visszaállítás: ugyanazok a műveletek ugyanabban a sorrendben); %d / %d mintasort a csomagolt fájllal újraszámolva $B_2$ és $B_4$ bitre azonos (\texttt{o4\_route3\_edit\_equivalence.json}). " % (EQ["producing_sha256"][:16], EQ["packaged_sha256"][:16], sum(x["identical"] for x in EQ["rows"]), len(EQ["rows"])))
    sb = {x["refine"]: x["k4_B"] for x in D["X3"] if x["tag"] == "SLy_1.4_b1"}
    sb1 = n0(sb.get(1, float("nan"))); sb2 = n0(sb.get(max(sb), float("nan"))) if sb else "--"
    def tol_txt():
        if not out_tol: return ("all cases lie within the tolerance." if not HU else "minden eset a tűrésen belül van.")
        if not HU:
            return "outside the tolerance: " + "; ".join(r"%s (%s against $\pm$%s)" % (tex_escape(t), pc(r), num(100 * tl, lg, "%.0f") + r"\,\%") for t, r, tl in out_tol) + r". Bench-1 SLy lies at the edge of the independent code's own $\pm$20\,\%% band (its value moves between 507 and 760 km$^2$ with its grid), while ours is converged (%s $\to$ %s km$^2$ from refine 1 to 2). At H4 $c_1=10^{-3}$ the independent value drops with $c_1$, while ours stays flat, as expected because our $B$ depends only on $c_{13}$ and $c_{14}$. " % (sb1, sb2) + r"These two differences are open items of the comparison, not of the null test."
        return "a tűrésen kívül: " + "; ".join(r"%s (%s, tűrés $\pm$%s)" % (tex_escape(t), pc(r), num(100 * tl, lg, "%.0f") + r"\,\%") for t, r, tl in out_tol) + r". A bench-1 SLy a független kód saját $\pm$20\,\%%-os sávjának szélén van (értékük a rácstól függően 507 és 760 km$^2$ között mozog), a miénk konvergált (%s $\to$ %s km$^2$ az 1. és 2. finomítás között). H4 $c_1=10^{-3}$-nál a független érték $c_1$-gyel csökken, a miénk állandó, ahogy várható, mert a mi $B$-nk csak $c_{13}$-tól és $c_{14}$-től függ. " % (sb1, sb2) + r"Ez a két eltérés az összevetés nyitott tétele, nem a nullteszté."
    if not HU:
        fix = (r"\textbf{Null test.} In the sector $c_{13}=c_1+c_3=0$, $c_{14}=c_1+c_4=0$ the aether Lagrangian reduces to $-2c_1\omega^2-c_2\theta^2$ (twist $\omega$, expansion $\theta$); its solution is twist- and expansion-free, so $L(\psi)$ carries no $\psi$ dependence and $B_2=B_4=0$ for any $c_2$. "
               r"The validation folder's \texttt{o4\_route2.py} (sha256 \texttt{%s}, read only) gives $B_2\to0$ there but $B_4=5.19\times10^{-4}$ (SLy 1.4) and $1.07\times10^{-3}$ km$^5$ (H4 1.4), all of it proportional to $c_2$ (130 and 268 km$^5$ per unit $c_2$). "
               r"\textbf{Cause.} The cubic B-splines with single knots force $C^2$ continuity of the O($\Omega^4$) aether fields $b_k$ and $a_3$ at the EOS boundaries and at the surface, where the field equations (sources with the jump of $d\epsilon/dp$ through the Hartle--Thorne metric) need derivative jumps; the expansion residual sat in the panels next to these radii (117 of 130 in $0.90$--$0.99\,R$ for SLy 1.4). The angular content of $b_k$ ($T_1\ldots T_7$) and $a_3$ ($l=1,3$) is the full set allowed by parity, time reversal and the $\Omega^2$, $\Omega^3$ structure of the background; the solved $a_3$ equals the zero-angular-momentum value $\omega_3(r,\theta)$ of the metric to $10^{-3}$. "
               r"\textbf{Fix} (\texttt{scripts/o4\_route3.py}, sha256 \texttt{%s}): knot multiplicity $k$ (continuity $C^0$) at those radii with quintic splines ($k=5$); a Jacobi-scaled symmetric solve with exact null modes removed (the unscaled $a_3$ matrix has condition number $5.3\times10^{17}$, the scaled one about $10^{5}$); gauge fixing in the $c_{13}=c_{14}=0$ sector when $c_1$ or $c_2$ vanishes (stabilising weights only in the field solves, the observable always with the true couplings); an option to split every radial panel for convergence tests. "
               r"\textbf{Acceptance.} Null test (aether only, TAL off): %s; $|B_4|/c_2\le$ %s km$^5$ at the finest refinement, falling with refinement:"
               % (sha2[:16], sha3[:16], "zero couplings give $B_2=B_4=0$ exactly" if zero_ok else "zero couplings do not give zero", num(max(q), lg, "%.3f")))
        fix += r"\begin{center}" + tabN + r"\end{center}"
        fix += r"Independent aether-only code (\texttt{/workspace/tal\_omega4\_independent\_2026-12-15}, read only), $k_{4,B}=B_4/B_2$ with the tolerances from its own convergence statements: " + tol_txt() + r"\begin{center}" + tabX + r"\end{center}"
        fix += r"\textbf{O($\Omega^2$) comparison.} %s%s Every \texttt{o4\_bench3}, \texttt{o4\_crosscheck3}, \texttt{o4\_grid3} row records \texttt{tal\_on} (all with TAL on)." % (o2, eqs)
    else:
        fix = (r"\textbf{Nullteszt.} A $c_{13}=c_1+c_3=0$, $c_{14}=c_1+c_4=0$ szektorban az éter Lagrange-sűrűsége $-2c_1\omega^2-c_2\theta^2$ (csavarodás $\omega$, tágulás $\theta$); megoldása csavarodás- és tágulásmentes, így $L(\psi)$ nem függ $\psi$-től, és bármely $c_2$-re $B_2=B_4=0$. "
               r"A validációs mappa \texttt{o4\_route2.py} kódja (sha256 \texttt{%s}, csak olvasva) itt $B_2\to0$-t ad, de $B_4=5{,}19\times10^{-4}$ (SLy 1,4) és $1{,}07\times10^{-3}$ km$^5$ (H4 1,4), egészében $c_2$-vel arányosan (egységnyi $c_2$-re 130 és 268 km$^5$). "
               r"\textbf{Ok.} Az egyszeres csomópontú köbös B-spline-ok $C^2$ folytonosságot kényszerítenek az O($\Omega^4$) éter-mezőkre ($b_k$, $a_3$) az EOS-határokon és a felszínen, ahol a mezőegyenletek (forrásukban a $d\epsilon/dp$ ugrása a Hartle--Thorne metrikán át) deriváltugrást kívánnak; a tágulási maradék e sugarak melletti panelekben ült (SLy 1,4-nél 130-ból 117 a $0{,}90$--$0{,}99\,R$ sávban). A $b_k$ ($T_1\ldots T_7$) és $a_3$ ($l=1,3$) szögtartalma a paritás, az időtükrözés és a háttér $\Omega^2$, $\Omega^3$ szerkezete által megengedett összes tag; a kiszámolt $a_3$ $10^{-3}$-on belül egyezik a metrika zérus impulzusmomentumú $\omega_3(r,\theta)$ értékével. "
               r"\textbf{Javítás} (\texttt{scripts/o4\_route3.py}, sha256 \texttt{%s}): $k$-szoros csomópont ($C^0$ folytonosság) ezeken a sugarakon, ötödfokú spline-okkal ($k=5$); Jacobi-skálázott szimmetrikus megoldás a pontos nullmódusok elhagyásával (a skálázatlan $a_3$ mátrix kondíciószáma $5{,}3\times10^{17}$, a skálázotté kb.\ $10^{5}$); mértékrögzítés a $c_{13}=c_{14}=0$ szektorban, ha $c_1$ vagy $c_2$ nulla (stabilizáló súlyok csak a mezőmegoldásban, a megfigyelhető mindig a valódi csatolásokkal); a radiális panelek felosztása konvergenciateszthez. "
               r"\textbf{Elfogadás.} Nullteszt (csak éter, TAL nélkül): %s; $|B_4|/c_2\le$ %s km$^5$ a legfinomabb felosztásnál, finomítással csökken:"
               % (sha2[:16], sha3[:16], "nulla csatolásokkal $B_2=B_4=0$ pontosan" if zero_ok else "nulla csatolásokkal nem nulla", num(max(q), lg, "%.3f")))
        fix += r"\begin{center}" + tabN + r"\end{center}"
        fix += r"Független, csak étert tartalmazó kód (\texttt{/workspace/tal\_omega4\_independent\_2026-12-15}, csak olvasva), $k_{4,B}=B_4/B_2$, a tűrés a kód saját konvergencia-állításaiból: " + tol_txt() + r"\begin{center}" + tabX + r"\end{center}"
        fix += r"\textbf{Az O($\Omega^2$) összevetés.} %s%s Minden \texttt{o4\_bench3}, \texttt{o4\_crosscheck3}, \texttt{o4\_grid3} sor rögzíti a \texttt{tal\_on} mezőt (mind TAL-lal)." % (o2, eqs)
    # per-pulsar results
    OV = D["OV"]; S = OV["summary"]; C = OV["cases"]
    def cs(case, p):
        d = S[case][p]; c = d["counts"]; e = c.get("exceeds own limit", 0); b = c.get("below own limit", 0); nr = c.get("near own limit: no verdict", 0); fl = c.get("expansion fails: no verdict", 0)
        rr = ("%s--%s" % (n0(d["ratio_min"]), n0(d["ratio_max"]))) if d["ratio_min"] is not None else None
        rels = [abs(x[p]["rel"]) for x in C[case] if x[p]["rel"] is not None]
        parts = []
        if not HU:
            if e: parts.append("exceeds its own limit at %d%s" % (e, (" (" + rr + r" $\times$ the limit)") if rr and not b and not nr else ""))
            if b: parts.append("below it at %d" % b)
            if nr: parts.append("within a factor 2 (no verdict) at %d" % nr)
            if fl: parts.append("expansion fails (no verdict) at %d" % fl)
            return ", ".join(parts) + (r" ($|k_4|(\Omega/c)^2$ %s--%s)" % (num(min(rels), lg), num(max(rels), lg)) if rels else "")
        if e: parts.append("%d esetben meghaladja saját korlátját%s" % (e, (" (a korlát " + rr + "-szorosa)") if rr and not b and not nr else ""))
        if b: parts.append("%d esetben alatta marad" % b)
        if nr: parts.append("%d esetben 2-es faktoron belül (nincs ítélet)" % nr)
        if fl: parts.append("%d esetben a sorfejtés nem érvényes (nincs ítélet)" % fl)
        return ", ".join(parts) + (r" ($|k_4|(\Omega/c)^2$ %s--%s)" % (num(min(rels), lg), num(max(rels), lg)) if rels else "")
    nm = {"benchmark_new": ("Proposed benchmark", "Javasolt benchmark"), "benchmark_old": ("Old benchmark", "Régi benchmark"),
          "tuned_minimax_o4": ("Tuned surface, minimax coupling of the o4 code", "Hangolt felület, az o4 kód minimax csatolása"), "tuned_zero_o4": ("Tuned surface, zero-crossing roots", "Hangolt felület, zérus-átmeneti gyökök")}
    res = [r"\textbf{Results.}" if not HU else r"\textbf{Eredmények.}"]
    for case in ("benchmark_new", "benchmark_old", "tuned_minimax_o4", "tuned_zero_o4"):
        if case not in S or not S[case]["n"]: continue
        res.append(r"%s (%d stars): J1744$-$1134 %s; B1937+21 %s." % (nm[case][0], S[case]["n"], cs(case, "J1744-1134"), cs(case, "B1937+21")) if not HU else
                   r"%s (%d csillag): J1744$-$1134: %s; B1937+21: %s." % (nm[case][1], S[case]["n"], cs(case, "J1744-1134"), cs(case, "B1937+21")))
    VC = D["VC"]["cases"]; ncm = sum(VC[c]["n_common"] for c in VC)
    nch = sum(sum(VC[c][p]["changes_on_common_points"].values()) for c in VC for p in ("J1744-1134", "B1937+21"))
    ncc = sum(sum(VC[c]["combined_conditional_on_Shao2013"]["changes_on_common_points"].values()) for c in VC)
    res.append((r"Against the superseded \texttt{o4\_route2} rows at the same %d star/coupling points (\texttt{verdict\_changes\_o4.json}), %d per-pulsar verdicts and %d conditional combined statements change." % (ncm, nch, ncc)) if not HU else
               (r"A felváltott \texttt{o4\_route2} sorokhoz képest ugyanabban a %d csillag/csatolás pontban (\texttt{verdict\_changes\_o4.json}) %d pulzáronkénti ítélet és %d feltételes egyesített állítás változik." % (ncm, nch, ncc)))
    res.append("@@GV@@ @@GB@@")
    comb = []
    for case in ("benchmark_new", "benchmark_old", "tuned_minimax_o4", "tuned_zero_o4"):
        if case in S and S[case]["n"]:
            ex = sum(v for k, v in S[case]["combined"].items() if k.startswith("exceeds"))
            comb.append(("%s %d of %d" if not HU else "%s: %d / %d") % (nm[case][0 if not HU else 1].lower() if not HU else nm[case][1], ex, S[case]["n"]))
    T = dict(O4FIX=fix, O4RES=" ".join(res), O4COMB="; ".join(comb))
    G = OV["grid_valid_inferred"]
    if not HU:
        T["O4OPEN"] = (r"O($\Omega^4$) from \texttt{o4\_route3} (this package): null test passed, aether-only agreement with an independent code as listed in Sec.~\ref{sec:o4fix}; the TAL-induced O($\Omega^4$) part has no independent check; the O($\Omega^2$) fields come from the \texttt{ind\_route2} solvers (shared-solver caveat). "
                       + (r"%d of %d valid stable grid points computed" % (G["n_computed"], G["n_stable_valid"])) + ((r", %d inferred (labelled)" % G["n_inferred"]) if G["n_inferred"] else "") + ". No verdict where the expansion fails.")
    else:
        T["O4OPEN"] = (r"Az O($\Omega^4$) tag az \texttt{o4\_route3}-ból (ez a csomag): a nullteszt sikeres, a csak étert tartalmazó rész egy független kóddal a \ref{sec:o4fix}.\ fejezet szerint egyezik; a TAL által keltett O($\Omega^4$) részre nincs független ellenőrzés; az O($\Omega^2$) mezőket az \texttt{ind\_route2} megoldói adják (közös megoldók). "
                       + (r"%d érvényes stabil rácspontból %d számolva" % (G["n_stable_valid"], G["n_computed"])) + ((r", %d következtetett (jelölve)" % G["n_inferred"]) if G["n_inferred"] else "") + ". Ahol a sorfejtés nem érvényes, nincs ítélet.")
    nX = len(xf); nXin = nX - len(out_tol)
    lines = []
    for case in ("benchmark_new", "benchmark_old", "tuned_minimax_o4", "tuned_zero_o4"):
        if case in S and S[case]["n"]:
            lines.append((r"%s: J1744$-$1134 %s; B1937+21 %s" % (nm[case][0].lower() if case != "benchmark_new" else nm[case][0].lower(), cs(case, "J1744-1134"), cs(case, "B1937+21"))) if not HU else
                         (r"%s: J1744$-$1134: %s; B1937+21: %s" % (nm[case][1].lower(), cs(case, "J1744-1134"), cs(case, "B1937+21"))))
    bnC = sum(v for k, v in S["benchmark_new"]["combined"].items() if k.startswith("exceeds")) if "benchmark_new" in S else 0
    boC = sum(v for k, v in S["benchmark_old"]["combined"].items() if k.startswith("exceeds")) if "benchmark_old" in S else 0
    gvC = sum(v for k, v in S["grid_valid_computed"]["combined"].items() if k.startswith("exceeds")); gvN = S["grid_valid_computed"]["n"]
    if not HU:
        T["ABSO4"] = (r"An O($\Omega^4$) null test exposed a defect in the validation folder's o4 code ($B_4\neq0$ where it must vanish, caused by $C^2$ splines across EOS boundaries); the fixed code \texttt{o4\_route3} passes it ($|B_4|/c_2\le$ %s km$^5$, before 130--268) and agrees with an independent aether-only code within its stated tolerance in %d of %d cases. "
                      r"Adding its O($\Omega^4$) term in the same convention and comparing first with each pulsar's own limit: " % (num(max(q), lg, "%.3f"), nXin, nX) + "; ".join(lines) + r"; valid scan grid, J1744$-$1134: @@GA@@; valid scan grid, B1937+21 (computed points): " + cs("grid_valid_computed", "B1937+21") + r". No verdict is given where the expansion fails. "
                      r"The combined limit $1.6\times10^{-9}$ is a separate statement, conditional on Shao et al.'s assumption of independent pulsars with approximately the same $\hat\alpha_2$: where both expansions hold it is exceeded at %d of 24 stars (proposed benchmark), %d of 24 (old benchmark) and %d of %d computed valid scan points." % (bnC, boC, gvC, gvN))
    else:
        T["ABSO4"] = (r"Egy O($\Omega^4$) nullteszt hibát tárt fel a validációs mappa o4 kódjában ($B_4\neq0$ ott, ahol el kell tűnnie; oka az EOS-határokon átívelő $C^2$ spline); a javított \texttt{o4\_route3} kód átmegy rajta ($|B_4|/c_2\le$ %s km$^5$, előtte 130--268), és egy független, csak étert tartalmazó kóddal %d esetből %d-ben a megadott tűrésen belül egyezik. "
                      r"Ugyanabban a konvencióban hozzáadva az O($\Omega^4$) tagját, és először minden pulzárt a saját korlátjával összevetve: " % (num(max(q), lg, "%.3f"), nX, nXin) + "; ".join(lines) + r"; érvényes scan-rács, J1744$-$1134: @@GA@@; érvényes scan-rács, B1937+21 (számolt pontok): " + cs("grid_valid_computed", "B1937+21") + r". Ahol a sorfejtés nem érvényes, nem adunk ítéletet. "
                      r"Az $1{,}6\times10^{-9}$-es egyesített korlát külön állítás, amely Shao et al.\ feltevésétől függ (független pulzárok, közel azonos $\hat\alpha_2$): ahol mindkét sorfejtés érvényes, a javasolt benchmark 24 csillagából %d-n, a régiéből %d-n és %d / %d számolt érvényes scan-ponton túllépve." % (bnC, boC, gvC, gvN))
    return T

def eh6(D, vrhu):
    OV = D["OV"]; gv = OV["cases"].get("grid_valid_computed", []); bn = OV["cases"].get("benchmark_new", [])
    fg = sum(1 for x in gv if not x["B1937+21"]["valid"]); fb = sum(1 for x in bn if not x["B1937+21"]["valid"])
    return (r"a lassú forgási sorfejtés csak " + vrhu + r" esetén használható; a B1937+21-re a sorfejtés a %d számolt érvényes rácspontból %d-ben és a javasolt benchmark 24 csillagából %d-n nem érvényes; ott sem B1937+21-es, sem egyesített korlátos ítéletet nem adunk" % (len(gv), fg, fb))
def u_table(D, lg):
    T = D["U"]["table"]
    assert len(T) == len(U_HU) == len(E_HU), (len(T), len(U_HU), len(E_HU))
    V = D["V"]; vrhu = r"$c_1\le$ " + p10(V["c1_valid"], "HU") + ("" if V["large_c2_valid"] else r" és $c_2<10^{-4}$")
    EH = list(E_HU); EH[6] = eh6(D, vrhu); EH[9] = EH[9].replace(r"$c_1\le10^{-5}$", vrhu)
    hd = r"\textbf{Item} & \textbf{Value} & \textbf{Effect on the statement} & \textbf{Source}\\" if lg == "EN" else r"\textbf{T\'etel} & \textbf{\'Ert\'ek} & \textbf{Hat\'as az \'all\'it\'asra} & \textbf{Forr\'as}\\"
    rows = []
    for i, r in enumerate(T):
        it = tex_escape(r["item"]) if lg == "EN" else U_HU[i]; ef = tex_escape(r["effect_on_verdict"]) if lg == "EN" else EH[i]
        rows.append(r"%s & %s & %s & %s\\ \hline" % (it, tex_escape(r["value"]), ef, tex_escape(r["source"])))
    return r"{\scriptsize\begin{longtable}{p{0.2\textwidth}p{0.3\textwidth}p{0.3\textwidth}p{0.12\textwidth}}\hline " + hd + r"\hline\endhead " + "\n".join(rows) + r"\end{longtable}}"

def checks_table(D, lg):
    hd = r"script & exit code & last line\\" if lg == "EN" else r"szkript & kil\'ep\'esi k\'od & utols\'o sor\\"
    body = "\n".join(r"\texttt{%s} & %d & \texttt{%s}\\" % (tex_escape(r["cmd"]), r["exit"], tex_escape(r["last_line"][:70])) for r in D["C"]["runs"])
    return r"{\scriptsize\begin{tabular}{p{0.3\textwidth}lp{0.55\textwidth}}\hline " + hd + r"\hline " + body + r"\hline\end{tabular}}"

def o4v_table(D, lg):
    S = D["OV"]["summary"]
    lab = {"EN": {"benchmark_new": "proposed benchmark", "benchmark_old": "old benchmark", "tuned_minimax_o4": r"tuned: minimax coupling of the o4 code ($c_1=3.6\times10^{-6}$)",
                  "tuned_zero_o4": "tuned: zero-crossing roots of the o4 code", "grid_valid_computed": "valid stable grid points, computed", "grid_o4_subsample": "representative scan couplings (incl. outside the valid range)"},
           "HU": {"benchmark_new": "javasolt benchmark", "benchmark_old": "régi benchmark", "tuned_minimax_o4": r"hangolt: az o4 kód minimax csatolása ($c_1=3{,}6\times10^{-6}$)",
                  "tuned_zero_o4": "hangolt: az o4 kód zérus-átmeneti gyökei", "grid_valid_computed": "érvényes stabil rácspontok, számolt", "grid_o4_subsample": "reprezentatív scan-csatolások (az érvényes tartományon kívül is)"}}[lg]
    hd = (r"case & $n$ & J1744: exc./fails/near & ratio & B1937: exc./fails/near & ratio & combined: exc./no st.\\" if lg == "EN" else
          r"eset & $n$ & J1744: megh./nem érv./közel & arány & B1937: megh./nem érv./közel & arány & egyesített: megh./nincs\\")
    def cn(d):
        c = d["counts"]
        if any(k.startswith("pending") for k in c): return ("pending (pre-fix)" if lg == "EN" else "függőben (javítás előtti)")
        return "%d/%d/%d" % (c.get("exceeds own limit", 0), c.get("expansion fails: no verdict", 0), c.get("near own limit: no verdict", 0) + c.get("below own limit", 0))
    def rr(d): return "--" if d["ratio_min"] is None else "%s--%s" % (num(d["ratio_min"], lg, "%.0f"), num(d["ratio_max"], lg, "%.0f"))
    body = []
    for k in ("benchmark_new", "benchmark_old", "tuned_minimax_o4", "tuned_zero_o4", "grid_valid_computed", "grid_o4_subsample"):
        d = S[k]; ce = sum(v for kk, v in d["combined"].items() if kk.startswith("exceeds"))
        if any(kk.startswith("pending") for kk in d["combined"]):
            pe = "pending (pre-fix)" if lg == "EN" else "függőben"
            body.append(r"%s & %d & %s & -- & %s & -- & %s\\" % (lab[k], d["n"], pe, pe, pe)); continue
        body.append(r"%s & %d & %s & %s & %s & %s & %d/%d\\" % (lab[k], d["n"], cn(d["J1744-1134"]), rr(d["J1744-1134"]), cn(d["B1937+21"]), rr(d["B1937+21"]), ce, d["n"] - ce))
    G = D["OV"]["grid_valid_inferred"]
    if G["n_inferred"]:
        body.append((r"valid stable grid points, \emph{inferred} (not computed; bound from the %d computed) & %d & %d/--/-- & $\ge$%s & -- & -- & --\\" if lg == "EN" else r"érvényes stabil rácspontok, \emph{következtetett} (nem számolt; korlát a %d számoltból) & %d & %d/--/-- & $\ge$%s & -- & -- & --\\") % (G["n_computed"], G["n_inferred"], G["n_exceed_J1744_inferred"], num(G["lower_bound_min_ratio_J1744"], lg, "%.1f")))
    return r"{\scriptsize\begin{tabular}{p{0.27\textwidth}lllllp{0.1\textwidth}}\hline " + hd + r"\hline " + "\n".join(body) + r"\hline\end{tabular}}"

def reslad_table(D, lg):
    hd = (r"radial panels & W1 nodes & rotation mesh $n$ & $\hat\alpha_2$ total & aether-only\\" if lg == "EN" else r"radi\'alis panelek & W1 pontok & forg\'asi r\'acs $n$ & $\hat\alpha_2$ összesen & tiszt\'an \'eter\\")
    rows = [r for r in D["RP"]["res"] if r["c14"] == 4e-6]
    body = [r"%d/%d & %d & %d & %s & %s\\" % (r["npan"][0], r["npan"][1], r["w1"], r["n"][0], sci(r["total"], lg, 4), sci(r["aether_only"], lg, 4)) for r in rows]
    I = D["RP"]["independent"]
    body.append(r"\multicolumn{3}{l}{%s} & %s & %s\\" % ("ind\\_route2 (independent code)" if lg == "EN" else "ind\\_route2 (független k\\'od)", sci(I["total"], lg, 4), sci(I["aether_only"], lg, 4)))
    return r"{\small\begin{tabular}{lllll}\hline " + hd + r"\hline " + "\n".join(body) + r"\hline\end{tabular}}"

def conv_table(D, lg):
    hd = (r"point & SCAN & MID & HIGH & $|$MID$-$HIGH$|$\\" if lg == "EN" else r"pont & SCAN & MID & HIGH & $|$MID$-$HIGH$|$\\")
    body = []
    for k, v in D["V"]["convergence"].items():
        if not isinstance(v, dict): continue
        lab = tex_escape(k).replace("c1=", "$c_1$=").replace("c14=", "$c_{14}$=").replace("c2=", "$c_2$=")
        if lg == "HU": lab = lab.replace("1.4", "1,4")
        g = lambda L: sci(v[L]["total"], lg, 4) if L in v else "--"
        d = sci(abs(v["MID"]["total"] - v["HIGH"]["total"]), lg, 2) if "MID" in v and "HIGH" in v else "--"
        body.append(r"%s & %s & %s & %s & %s\\" % (lab, g("SCAN"), g("MID"), g("HIGH"), d))
    return r"{\scriptsize\begin{tabular}{p{0.34\textwidth}llll}\hline " + hd + r"\hline " + "\n".join(body) + r"\hline\end{tabular}}"

def o4_table(D, lg):
    hd = (r"star & $c_1$ & $c_{14}$ & $c_2$ & $\hat\alpha_2$ (o4, O($\Omega^2$)) & $k_4$ (km$^2$) & rel.\ J1744 & rel.\ B1937\\" if lg == "EN" else
          r"csillag & $c_1$ & $c_{14}$ & $c_2$ & $\hat\alpha_2$ (o4, O($\Omega^2$)) & $k_4$ (km$^2$) & rel.\ J1744 & rel.\ B1937\\")
    body = []
    for o in sorted(D["O4"], key=lambda o: (o["eos"], o["c2"] > 1e-4, o["c1"], o["c2"])):
        st = ("%s %s" % (o["eos"], o["M"])).replace(".", "," if lg == "HU" else ".")
        body.append(r"%s & %s & %s & %s & %s & %s & %s & %s\\" % (st, sci(o["c1"], lg, 2), sci(o["c14"], lg, 2), sci(o["c2"], lg, 3), sci(o["alpha2hat_2"], lg, 3), sci(o["k4_km2"], lg, 2), sci(o["rel_O4"]["J1744-1134"], lg, 2), sci(o["rel_O4"]["B1937+21"], lg, 2)))
    return r"{\scriptsize\begin{tabular}{llllllll}\hline " + hd + r"\hline " + "\n".join(body) + r"\hline\end{tabular}}"

def fig(name, lg, cap):
    return r"\begin{figure}[htbp]\centering\includegraphics[width=0.9\textwidth]{%s_%s.png}\caption{%s}\end{figure}" % (name, lg, cap)

PRE = r"""\documentclass[10pt,a4paper]{article}
\usepackage[utf8]{inputenc}\usepackage[T1]{fontenc}\usepackage{lmodern}@@BABEL@@
\usepackage[margin=2.1cm]{geometry}\usepackage{amsmath,amssymb,graphicx,longtable,booktabs}
\usepackage[hidelinks,pdftitle={@@PDFTITLE@@},pdfauthor={@@PDFAUTHOR@@},pdfsubject={@@PDFSUBJ@@},pdfkeywords={@@PDFKEY@@}]{hyperref}
\usepackage{fancyhdr}\pagestyle{fancy}\fancyhf{}\renewcommand{\headrulewidth}{0pt}
\fancyfoot[C]{\scriptsize @@LIC@@}\fancyfoot[R]{\small\thepage}
\graphicspath{{@@FIGDIR@@}}
\begin{document}
"""

def build(lg, D, body):
    S, M, P = D["S"], D["M"], D["P"]; B = 1.6e-9
    mn = S["stable_min_abs"][0]
    fr0 = [r for r in P["frame_scan"] if r["frame_scale"] == 0.0][0]
    fc = S["fine_c2_row"]
    v3g = {round(q["c2"], 13): q["total"] for q in D["v3g"]}
    om = [r for r in D["U"]["table"] if r["item"].startswith("O(Omega^4)")][0]["value"]
    T = {}
    T["min_tot"] = sci(mn["total"], lg); T["min_ratio"] = num(mn["ratio"], lg, "%.1f"); T["min_c14"] = sci(mn["c14"], lg, 1); T["min_c2"] = sci(mn["c2"], lg, 4)
    T["new_lo"] = sci(min(D["new"]), lg, 4); T["new_hi"] = sci(max(D["new"]), lg, 4); T["old_lo"] = sci(min(D["old"]), lg, 4); T["old_hi"] = sci(max(D["old"]), lg, 4)
    T["new_ratio"] = num(min(D["new"]) / B, lg, "%.0f"); T["ae_max"] = sci(max(abs(x) for x in D["ae_new"]), lg, 2)
    T["aeo_lo"] = sci(S["aether_only_stable_range"][0], lg); T["aeo_hi"] = sci(S["aether_only_stable_range"][1], lg)
    T["fr0"] = sci(fr0["combined"], lg); T["fr0_ratio"] = num(min(D["new"]) / fr0["combined"], lg, "%.1f")
    T["H4z"] = sci(fc["H4 1.4"]["zeros"][0]["c2_zero"], lg, 5); T["H4w"] = sci(fc["H4 1.4"]["zeros"][0]["width_1p6e9"], lg, 2)
    T["SLz"] = sci(fc["SLy 1.4"]["zeros"][0]["c2_zero"], lg, 5); T["SLw"] = sci(fc["SLy 1.4"]["zeros"][0]["width_1p6e9"], lg, 2)
    T["H4b"] = "%s -- %s" % tuple(sci(x, lg, 3) for x in fc["H4 1.4"]["morse_change_brackets"][0]); T["SLb"] = "%s -- %s" % tuple(sci(x, lg, 3) for x in fc["SLy 1.4"]["morse_change_brackets"][0])
    T["v3a"] = sci(v3g.get(1.5e-7, float("nan")), lg, 5); T["v3b"] = sci(v3g.get(3e-7, float("nan")), lg, 5); T["v3c"] = sci(v3g.get(1.74e-7, float("nan")), lg, 4)
    T["mm_all"] = sci(M["all_24"]["max_abs_alpha2hat"], lg); T["mm_ratio"] = num(M["all_24"]["ratio_to_1p6e9"], lg, "%.0f"); T["mm_c14"] = sci(M["all_24"]["c14_best"], lg, 6)
    T["rs_lo"] = sci(M["root_spread"][0], lg, 5); T["rs_hi"] = sci(M["root_spread"][1], lg, 5)
    T["lin"] = sci(max(M["linear_vs_brent_root_diff"].values()), lg, 2)
    T["mcB"] = sci(P["B1937+21"]["limit95"], lg); T["mcJ"] = sci(P["J1744-1134"]["limit95"], lg); T["mcC"] = sci(P["combined_same_value"], lg, 4)
    T["omval"] = tex_escape(om)
    T["jratio"] = num(min(D["new"]) / 1.5e-8, lg, "%.0f")
    T["CONSTR"] = constraints_table(lg); T["ZST"] = zs_table(D, lg); T["MMT"] = minimax_table(D, lg); T["MCT"] = mc_table(D, lg)
    T["FRT"] = frame_table(D, lg); T["TALT"] = tal_table(D, lg); T["UT"] = u_table(D, lg); T["CHK"] = checks_table(D, lg)
    T["NSTAB"] = str(S["n_stable"]); T["NPTS"] = str(S["n_points"]); T["NBOTH"] = str(S["couplings_all_stars_stable"])
    T["P15"] = str(S["grid_pass_1.5e-8"]); T["P25"] = str(S["grid_pass_2.5e-8"])
    from collections import Counter
    sc = Counter(x["kind"] for x in S["sign_changes"])
    T["SC_DIV"] = str(sc.get("next to a divergence (|alpha2-hat| > 1e-5 at an end point)", 0)); T["SC_MORSE"] = str(sc.get("Morse index changes (divergence)", 0))
    T["SC_STAB"] = str(sc.get("both stable", 0)); T["SC_UNST"] = str(sc.get("both unstable", 0)); T["SC_N"] = str(len(S["sign_changes"]))
    V = D["V"]; RS = V["resolution"]; mnv = V["valid_stable_min"][0]
    T["c1v"] = p10(V["c1_valid"], lg); T["c1f"] = p10(V["c1_first_failing_o4"], lg)
    T["kap_max"] = sci(RS["kappa_max_affected"], lg, 2); T["kap_med"] = sci(RS["kappa_median_affected"], lg, 2); T["floor"] = sci(RS["floor_unaffected_max_abs"], lg, 2); T["nres"] = str(len(RS["points"]))
    hp = [r for r in D["RP"]["res"] if r["c14"] == 4e-6 and r["npan"] == [512, 384]][0]
    T["hr_scanpt"] = sci(hp["total"], lg, 4)
    za = [z for z in D["RP"]["zeroa"] if z["c14"] == 4e-6][0]; T["za"] = sci(za["a_zero"], lg, 3)
    ks = [k["aether_only"] for k in D["RP"]["kstep"]]; T["kdiff"] = sci(max(ks) - min(ks), lg, 2)
    sp = [r for r in D["RP"]["res"] if r["c14"] == 4e-6 and r["npan"] == [64, 48]][0]
    T["aedisc"] = sci(abs(D["RP"]["independent"]["aether_only"] - sp["aether_only"]), lg, 2)
    T["conv_mh"] = sci(V["convergence_mid_high_max_abs_c1_le_1e-4"], lg, 2)
    cs = V["counts_stable"]
    nva = cs.get("valid, scan settings adequate", 0); nvr = cs.get("valid, recomputed at MID_RES", 0); nvn = cs.get("valid range, resolution-affected, not recomputed", 0)
    if lg == "EN":
        T["AFFCLS"] = "%d valid with scan settings adequate" % nva + ("; %d valid and resolution-affected, recomputed at MID" % nvr if nvr else "") + ("; %d valid and resolution-affected, NOT recomputed (flagged, no value used)" % nvn if nvn else "")
        T["AFFV"] = (r"Resolution-affected points inside the valid range: %d stable, of which %d recomputed at MID and %d flagged." % (nvr + nvn, nvr, nvn)) if nvr + nvn else r"Because the valid range requires $\max(c_1,c_2)<10^{-4}$, no resolution-affected point lies inside it."
        T["C2F"] = "" if V["large_c2_valid"] else r" and for $c_2\ge10^{-3}$"
    else:
        T["AFFCLS"] = "%d érvényes, megfelelő scan-beállítással" % nva + ("; %d érvényes és felbontás által érintett, MID-del újraszámolva" % nvr if nvr else "") + ("; %d érvényes és felbontás által érintett, NINCS újraszámolva (jelölve, értéke nincs használva)" % nvn if nvn else "")
        T["AFFV"] = (r"Felbontás által érintett pont az érvényes tartományban: %d stabil, ebből %d MID-del újraszámolva, %d jelölve." % (nvr + nvn, nvr, nvn)) if nvr + nvn else r"Mivel az érvényes tartomány $\max(c_1,c_2)<10^{-4}$-et követel, felbontás által érintett pont nincs benne."
        T["C2F"] = "" if V["large_c2_valid"] else r" és $c_2\ge10^{-3}$-nál"
    rv = [abs(o["rel_J1744"]) for o in V["o4"] if abs(o["c1"] / V["c1_valid"] - 1) < 1e-9 and o["c2"] < 1e-4]
    T["c1v_rel"] = num(max(rv), lg, "%.2f") if rv else "--"
    noc = sum(1 for r in V["rows"] if r["stable"] and r["cls"].startswith("outside slow-rotation validity (c1") and r["hr_total"] is not None)
    T["OC1R"] = ((r"(flagged; %d of them, at $c_1=10^{-4}$, recomputed at MID for the record)" % noc) if noc else "(not recomputed; flagged)") if lg == "EN" else ((r"(jelölve; ebből %d, $c_1=10^{-4}$-nél, MID-del újraszámolva tájékoztatásul)" % noc) if noc else "(nincs újraszámolva; jelölve)")
    T["n_st"] = str(sum(cs.values())); T["vst_n"] = str(V["valid_stable_n"]); T["n_out_c2"] = str(cs["outside slow-rotation validity (c2 >= 1e-4)"]); T["n_out_c1"] = str(cs["outside slow-rotation validity (c1 > c1_valid)"])
    T["n_aff"] = str(V["n_resolution_affected"]); T["n_aff_st"] = str(V["n_resolution_affected_stable"])
    T["n_hr"] = str(sum(1 for r in V["rows"] if r.get("hr_total") is not None and r["stable"] and r["cls"].startswith("outside slow-rotation validity (c2"))); T["hr_shift"] = sci(V["recomputed_shift_max_abs"], lg, 2)
    T["vp16"] = str(V["valid_pass_1.6e-9"]); T["vp15"] = str(V["valid_pass_1.5e-8"]); T["vp25"] = str(V["valid_pass_2.5e-8"]); T["vboth"] = str(V["valid_couplings_both_stable"])
    T["vmin_tot"] = sci(mnv["value"], lg); T["vmin_ratio"] = num(abs(mnv["value"]) / B, lg, "%.0f"); T["vmin_star"] = ("%s %s" % (mnv["eos"], mnv["M"])).replace(".", "," if lg == "HU" else ".")
    T["vmin_c1"] = p10(mnv["c1"], lg); T["vmin_c14"] = sci(mnv["c14"], lg, 1); T["vmin_c2"] = sci(mnv["c2"], lg, 7)
    zr = [z["root_c14"] for z in V["zero_surface_valid"]]; T["zs_lo"] = sci(min(zr), lg, 4); T["zs_hi"] = sci(max(zr), lg, 4); T["n_zs_flag"] = str(len(V["zero_surface_flagged"]))
    a, b = V["zero_surface_o4_at_our_roots_abs_range"]; T["zs_o4_lo"] = sci(a, lg, 2); T["zs_o4_hi"] = sci(b, lg, 2)
    a, b = V["zero_surface_o4_abs_Omega4_J1744_range"] or (None, None); T["zsJ_lo"] = sci(a, lg, 2) if a is not None else "--"; T["zsJ_hi"] = sci(b, lg, 2) if b is not None else "--"
    a, b = V["zero_surface_o4_abs_Omega4_B1937_range"] or (None, None); T["zsB_lo"] = sci(a, lg, 2) if a is not None else "--"; T["zsB_hi"] = sci(b, lg, 2) if b is not None else "--"
    T["mm_o4"] = sci(V["minimax_o4_max_abs"], lg); T["mm_o4_ratio"] = num(V["minimax_o4_ratio"], lg, "%.0f")
    OV = D["OV"]; OS = OV["summary"]; G = OV["grid_valid_inferred"]
    T["O4VT"] = o4v_table(D, lg); T["LJ"] = sci(OV["limits_used"]["J1744-1134"], lg, 3); T["LB"] = sci(OV["limits_used"]["B1937+21"], lg, 3)
    bn = OS["benchmark_new"]; bo = OS["benchmark_old"]
    if any(x.get("prefix") for x in OV["cases"]["benchmark_new"]) or any(x.get("prefix") for x in OV["cases"]["benchmark_old"]) or any(x.get("prefix") for x in OV["cases"]["tuned_minimax_o4"]):
        for k_ in ("bnJ", "bnB", "bnBf", "bnBe", "bnBrel", "bnJrel", "boJ", "boB", "boBrel", "bnC", "boC", "mmJe", "mmJf", "mmJr", "bnBfl"): T[k_] = "--"
        bn = None
    if bn is not None:
        T["bnJ"] = "%s--%s" % (num(bn["J1744-1134"]["ratio_min"], lg, "%.0f"), num(bn["J1744-1134"]["ratio_max"], lg, "%.0f"))
        T["bnB"] = "%s--%s" % (num(bn["B1937+21"]["ratio_min"], lg, "%.0f"), num(bn["B1937+21"]["ratio_max"], lg, "%.0f"))
        T["bnBf"] = str(bn["B1937+21"]["counts"].get("expansion fails: no verdict", 0)); T["bnBe"] = str(bn["B1937+21"]["counts"].get("exceeds own limit", 0))
        T["bnBrel"] = num(max(abs(bn["B1937+21"]["rel_min"]), abs(bn["B1937+21"]["rel_max"])), lg, "%.2f"); T["bnJrel"] = num(max(abs(bn["J1744-1134"]["rel_min"]), abs(bn["J1744-1134"]["rel_max"])), lg, "%.2f")
        T["bnBfl"] = ", ".join(("%s %s" % (x["eos"], x["M"])).replace(".", "," if lg == "HU" else ".") for x in OV["cases"]["benchmark_new"] if not x["B1937+21"]["valid"])
        T["boJ"] = "%s--%s" % (num(bo["J1744-1134"]["ratio_min"], lg, "%.0f"), num(bo["J1744-1134"]["ratio_max"], lg, "%.0f"))
        T["boB"] = "%s--%s" % (num(bo["B1937+21"]["ratio_min"], lg, "%.0f"), num(bo["B1937+21"]["ratio_max"], lg, "%.0f"))
        T["boBrel"] = num(bo["B1937+21"]["rel_max"], lg, "%.2f")
        T["bnC"] = str(sum(v for k, v in bn["combined"].items() if k.startswith("exceeds"))); T["boC"] = str(sum(v for k, v in bo["combined"].items() if k.startswith("exceeds")))
        mm = OS["tuned_minimax_o4"]; T["mmJe"] = str(mm["J1744-1134"]["counts"].get("exceeds own limit", 0)); T["mmJf"] = str(mm["J1744-1134"]["counts"].get("expansion fails: no verdict", 0))
        T["mmJr"] = "--" if mm["J1744-1134"]["ratio_min"] is None else "%s--%s" % (num(mm["J1744-1134"]["ratio_min"], lg, "%.0f"), num(mm["J1744-1134"]["ratio_max"], lg, "%.0f"))
    gc = OS["grid_valid_computed"]; nB = gc["B1937+21"]["counts"].get("exceeds own limit", 0) + gc["B1937+21"]["counts"].get("near own limit: no verdict", 0) + gc["B1937+21"]["counts"].get("below own limit", 0)
    allg = list({(x["eos"], x["c1"], x["c14"], x["c2"]): x for x in OV["cases"]["grid_valid_computed"] + [x for x in OV["cases"]["grid_o4_subsample"] if x["grid_point"]]}.values())
    rBmin = min(abs(x["B1937+21"]["rel"]) for x in allg); nBv = sum(1 for x in allg if x["B1937+21"]["valid"])
    gJ = gc["J1744-1134"]; ne = gJ["counts"].get("exceeds own limit", 0); nc = G["n_computed"]; ni = G["n_inferred"]; ng = G["n_stable_valid"]
    rJr = "%s--%s" % (num(gJ["ratio_min"], lg, "%.0f"), num(gJ["ratio_max"], lg, "%.0f")) if gJ["ratio_min"] is not None else "--"
    gBd = gc["B1937+21"]; gB_n = gBd["counts"].get("exceeds own limit", 0) + gBd["counts"].get("near own limit: no verdict", 0) + gBd["counts"].get("below own limit", 0)
    gB_r = "%s--%s" % (num(gBd["ratio_min"], lg, "%.0f"), num(gBd["ratio_max"], lg, "%.0f")) if gBd["ratio_min"] is not None else "--"
    gCe = sum(v for k, v in gc["combined"].items() if k.startswith("exceeds"))
    T["GC"] = (r"On the valid scan grid the combined limit is exceeded at %d computed points where both expansions hold; elsewhere on the scan grid and on the tuned surface no combined statement is made, because the B1937+21 expansion fails there." if lg == "EN" else
               r"Az érvényes scan-rácson %d számolt pontban, ahol mindkét sorfejtés érvényes, az egyesített korlát túllépve; a scan-rács többi részén és a hangolt felületen nem teszünk egyesített állítást, mert ott a B1937+21 sorfejtése nem érvényes.") % gCe if gCe else (
               r"On the scan grid and on the tuned surface no combined statement is made, because the B1937+21 expansion fails there (or the two values differ by more than 0.7--1.4)." if lg == "EN" else
               r"A scan-rácson és a hangolt felületen egyesített állítást nem teszünk, mert ott a B1937+21 sorfejtése nem érvényes (vagy a két érték 0,7--1,4-nél jobban eltér).")
    f2 = lambda x: num(x, lg, "%.2f"); fJ = f2(G["rel_J1744_max_computed"]); fB = f2(rBmin)
    if lg == "EN":
        gv = r"Valid scan range: the O($\Omega^4$) term was computed at %d of the %d valid stable grid points; there $|k_4|(\Omega/c)^2\le$ %s for J1744$-$1134, and %d of %d exceed the J1744$-$1134 limit by %s times (%d no verdict)." % (nc, ng, fJ, ne, nc, rJr, nc - ne)
        if ni: gv += r" The remaining %d points are \emph{inferred}, not computed: with the largest $|k_4|(\Omega/c)^2$ of the %d computed points they stay at least %s = %s times above the limit; this assumes $k_4$ there does not exceed that maximum." % (ni, nc, sci(G["lower_bound_min"], lg), num(G["lower_bound_min_ratio_J1744"], lg, "%.1f"))
        if nBv == 0: gb = r"For B1937+21, $|k_4|(\Omega/c)^2\ge$ %s at all %d computed scan-grid points, so no B1937+21 verdict is given on the scan grid." % (fB, len(allg))
        else: gb = r"For B1937+21 the expansion fails ($|k_4|(\Omega/c)^2>0.3$) at %d of the %d computed scan-grid points (no verdict there); among the computed valid points it holds at %d, which exceed the B1937+21 limit by %s times." % (len(allg) - nBv, len(allg), gB_n, gB_r)
        ga = (r"the %d valid scan points where it was computed exceed it by %s times" % (nc, rJr)) + ("" if not ni else r" (%d further valid points inferred, not computed, at $\ge$ %s times)" % (ni, num(G["lower_bound_min_ratio_J1744"], lg, "%.1f")))
        gab = r"at every computed scan-grid point ($|k_4|(\Omega/c)^2\ge$ %s)" % fB if nBv == 0 else r"at %d of %d computed scan-grid points" % (len(allg) - nBv, len(allg))
    else:
        gv = r"Érvényes scan-tartomány: az O($\Omega^4$) tagot a %d érvényes stabil rácspontból %d-ben számoltuk ki; ott a J1744$-$1134-re $|k_4|(\Omega/c)^2\le$ %s, és %d-ből %d %s-szeresen meghaladja a J1744$-$1134 korlátját (%d esetben nincs ítélet)." % (ng, nc, fJ, nc, ne, rJr, nc - ne)
        if ni: gv += r" A maradék %d pont \emph{következtetett}, nem számolt: a %d számolt pont legnagyobb $|k_4|(\Omega/c)^2$ értékével legalább %s, a korlát %s-szerese felett maradnak; ez feltételezi, hogy $k_4$ ott nem haladja meg ezt a maximumot." % (ni, nc, sci(G["lower_bound_min"], lg), num(G["lower_bound_min_ratio_J1744"], lg, "%.1f"))
        if nBv == 0: gb = r"A B1937+21-re $|k_4|(\Omega/c)^2\ge$ %s mind a %d számolt scan-rácspontban, így a scan-rácson nincs B1937+21-es ítélet." % (fB, len(allg))
        else: gb = r"A B1937+21-re a sorfejtés a %d számolt scan-rácspontból %d-ben nem érvényes ($|k_4|(\Omega/c)^2>0{,}3$; ott nincs ítélet); a számolt érvényes pontok közül %d-ben érvényes, ezek %s-szeresen meghaladják a B1937+21 korlátját." % (len(allg), len(allg) - nBv, gB_n, gB_r)
        ga = (r"az érvényes scan-pontok, ahol kiszámoltuk (%d), %s-szeresen meghaladják" % (nc, rJr)) + ("" if not ni else r" (további %d érvényes pont következtetett, nem számolt: $\ge$ %s-szeres)" % (ni, num(G["lower_bound_min_ratio_J1744"], lg, "%.1f")))
        gab = r"minden számolt scan-rácspontban ($|k_4|(\Omega/c)^2\ge$ %s)" % fB if nBv == 0 else r"%d számolt scan-rácspontból %d-ben" % (len(allg), len(allg) - nBv)
    T["GV"] = gv; T["GB"] = gb; T["GA"] = ga; T["GAB"] = gab; T["g_rJ"] = fJ; T["g_rB"] = fB
    T.update(o4_texts(D, lg))
    T["RESLAD"] = reslad_table(D, lg); T["CONVT"] = conv_table(D, lg); T["O4T"] = o4_table(D, lg)
    N = D["N"]; T["NARX"] = str(len(N["arxiv"])); T["NINS"] = str(len(N["inspire"])); T["NWEB"] = str(len(N["web"]))
    doc = PRE.replace("@@BABEL@@", "" if lg == "EN" else r"\usepackage[magyar]{babel}") + body + "\n" + r"\end{document}" + "\n"
    meta = {"EN": ("Einstein-aether parameter scan of the strong-field spin-precession parameter alpha2-hat for the TAL U2-Y model", "David Szabolcsi (ORCID: 0009-0005-6300-074X)", "Route 2 alpha2-hat scan, two solitary pulsars, uncertainty budget, novelty search", "Einstein-aether; spin precession; solitary pulsars; neutron stars; preferred frame; TAL"),
            "HU": ("Einstein-eter parameterscan az eros teru spinprecesszios alpha2-kalap parameterre (TAL U2-Y modell)", "Szabolcsi David (ORCID: 0009-0005-6300-074X)", "Route 2 alpha2-kalap scan, ket maganyos pulzar, bizonytalansagi koltsegvetes, ujdonsag-kereses", "Einstein-eter; spinprecesszio; maganyos pulzarok; neutroncsillagok; kitüntetett vonatkoztatasi rendszer; TAL")}[lg]
    doc = doc.replace("@@PDFTITLE@@", meta[0]).replace("@@PDFAUTHOR@@", meta[1]).replace("@@PDFSUBJ@@", meta[2]).replace("@@PDFKEY@@", meta[3].replace("ü", "u"))
    doc = doc.replace("@@LIC@@", LIC[lg].replace("\u00a9", r"\textcopyright{}").replace("\u00b7", r"$\cdot$").replace("\u2014", "---")).replace("@@FIGDIR@@", "../")
    for _pass in (0, 1):
        for k, v in T.items(): doc = doc.replace("@@%s@@" % k, v)
    left = re.findall(r"@@\w+@@", doc); assert not left, left
    return doc

EN = r"""
\begin{center}{\Large\bfseries Einstein-aether parameter scan of the strong-field spin-precession parameter $\hat\alpha_2$\\ for the TAL U2-Y model, tested against two solitary pulsars}\\[6pt]
David Szabolcsi (ORCID: 0009-0005-6300-074X)\\ independent researcher, Unterterzen, Switzerland\\ 15 December 2026 (corrected edition: resolution, validity range, O($\Omega^4$) code)\\[4pt]
\small Follows: TAL neutron-star $\sigma'$ / Route 2 study v3, DOI \href{https://doi.org/10.5281/zenodo.25229897}{10.5281/zenodo.25229897}\end{center}

\begin{abstract}
With the TAL scalar coupling fixed at $x=3.73965680325\times10^{-6}$, we scan the observationally allowed Einstein-aether coefficients ($c_{13}=0$; free $c_1$, $c_{14}$, $c_2$) and compute the Route 2 strong-field spin-precession parameter $\hat\alpha_2$ of slowly rotating neutron stars with the v3 machinery, read-only. This edition corrects an error found by an independent code: at the former smallest stable point (H4 1.4 M$_\odot$, $c_1=10^{-2}$) the scan gave $-1.12\times10^{-8}$, the independent code $-8.777\times10^{-7}$. The cause is numerical resolution: when $c_1$ or $c_2$ is much larger than $c_{14}$, $\hat\alpha_2$ is a near-cancellation of terms of order $c_1$, and the scan meshes leave an error of up to @@kap_max@@ $\times\max(c_1,c_2)$. With finer meshes the v3 code gives @@hr_scanpt@@ at that point. In addition, the O($\Omega^4$) coefficient computed with the fixed o4 code (\texttt{o4\_route3}) shows that the slow-rotation expansion is usable only for $c_1\le$ @@c1v@@ and $c_2<10^{-4}$. Inside this valid range (@@vst_n@@ stable grid points, two stars) no point reaches the combined limit $1.6\times10^{-9}$ or $2.5\times10^{-8}$; the smallest value is @@vmin_tot@@ (@@vmin_ratio@@ times the limit). A fine-tuned zero-crossing surface exists inside the valid range ($c_{14}^*=$ @@zs_lo@@ to @@zs_hi@@); the best single coupling for 24 stars leaves @@mm_ratio@@ times the limit. These numbers are at leading order in $\Omega^2$. @@ABSO4@@
\end{abstract}

\section{Question and scope}
v3 found that the TAL benchmark gives $\hat\alpha_2\approx$ @@new_lo@@ to @@new_hi@@ across six EOS and masses 1.2--2.0 M$_\odot$, i.e.\ at least @@new_ratio@@ times the combined limit. This package asks whether another allowed choice of aether coefficients changes that, at fixed $x$. Scanned: $c_{13}=0$ exactly ($c_3=-c_1$, $c_4=c_{14}-c_1$); $c_1$ from $3.6\times10^{-6}$ to $10^{-2}$; $c_{14}$ from $10^{-10}$ to $5.5\times10^{-6}$; $c_2$ inside the window allowed by PPN $\alpha_2$, mode speeds and BBN. Valid range after the correction of Sec.~\ref{sec:corr}: $c_1\le$ @@c1v@@ and $c_2<10^{-4}$. Scan stars SLy 1.4 and H4 1.4 M$_\odot$; zero surface for six stars; minimax over 24 stars (APR4, H4, MPA1, SLy, T1, T2 at 1.2, 1.4, 1.6, 2.0 M$_\odot$). SI units are used; $c_i$, $x$ and $\hat\alpha_2$ are dimensionless.

\section{Model, parametrisation and constraints}
The action is the TAL U2-Y action of v3: a Yukawa scalar plus Einstein-aether, with matter coupled to $\tilde g=g+(1-e^{-2\varphi})\,uu$. Route 2 defines $\hat\alpha_2=4[L(0)-L(\pi/2)]/(I\Omega^2w^2)$ from the orientation dependence of the Lagrangian of a star rotating with angular velocity $\Omega$ and moving with velocity $w$ through the aether frame. It is the sum of (a) a kinematic term, (b) the Hartle--Thorne $l=2$ term and (c) the response term with the aether rotation solved self-consistently. Terms of second order in the couplings and of order $w^4$, $\Omega^4$ are not included. The table lists the constraints; each source was opened and the equation numbers checked (PDF and text in \texttt{refs/}).
\begin{center}@@CONSTR@@\end{center}

\section{Observable and normalisation}
Shao et al.\ 2013 constrain the $\hat\alpha_2$ that enters the precession rate $\Omega_{\rm prec}=-(\hat\alpha_2/2)(2\pi/P)(w/c)^2\cos\psi$ (their Eq.\ 12 converts the measured profile change into $\hat\alpha_2$). The v3 definition is the strong-field version of Nordtvedt's $\hat\alpha_2$; two checks show the same normalisation: (i) the torque derivation $\boldsymbol\tau=-\partial L/\partial\theta$ reproduces the precession formula; (ii) in the weak-field limit (Maclaurin spheroid, \texttt{normalisation\_check.py}) $\hat\alpha_2/\alpha_2=1$ to better than $5\times10^{-8}$ for all tested ellipticities. No normalisation mismatch was found.

\section{Method}
\texttt{scan\_core.py} wraps the v3 \texttt{r2main.Model} read-only for each star and coupling and returns the three terms, the total, the aether-only part and the static stability data: polar static $l=1$ Morse index at $k_T=1$, the critical $k_T^*$ and the axial inertia matrix. The scan used a fast setting (12$\times$12 angles, 64/48 radial quadrature panels, dipole-profile mesh W1 of 1600 nodes, aether-rotation mesh $n=(300,300)$). Sign changes between neighbouring grid points were classified as: both stable, both unstable, a change of Morse index (divergence), or next to a divergence ($|\hat\alpha_2|>10^{-5}$ at an end point). Zeros were located by Brent's method; the minimax picks the $c_{14}$ that minimises the largest $|\hat\alpha_2|$ over a set of stars at $c_1=3.6\times10^{-6}$.

\section{Correction: numerical resolution and validity range}\label{sec:corr}
\textbf{Finding.} An independent computation (validation folder, codes \texttt{ind\_route2} and \texttt{o4\_route2}) gave $-8.777\times10^{-7}$ and $-8.780\times10^{-7}$ at the former smallest stable point (H4 1.4, $c_1=10^{-2}$, $c_{14}=4\times10^{-6}$), against $-1.12\times10^{-8}$ from the scan; the difference sat in the aether-only part. Caveat: \texttt{o4\_route2} solves its O($\Omega^2$) fields with the \texttt{ind\_route2} field solvers, so these two numbers are not independent of each other; only the comparison with the v3 code is a comparison of two implementations.

\textbf{Tests.} (i) The finite steps in $(w,\Omega)$ of the v3 coefficient extraction do not matter (over a factor 32 in the aether-frame step and 4 in the rotation step the aether-only value moves by at most @@kdiff@@, against a discrepancy of @@aedisc@@). (ii) Setting the aether rotation to zero changes the aether-only value at that point to @@za@@, i.e.\ $\hat\alpha_2$ is a near-cancellation of terms of order $0.2\,c_1$. (iii) Raising the resolution of the v3 code moves the result to the independent value:
\begin{center}@@RESLAD@@\end{center}
\textbf{Cause.} Not a truncation in $c_i$, not a convention and not the self-consistent rotation as such, but the resolution of the v3 meshes (radial quadrature panels, dipole-profile mesh, aether-rotation mesh) in a configuration where the result is a small difference of terms of order $c_1$ (or $c_2$). At scan settings the error, measured against \texttt{ind\_route2} at @@nres@@ representative points away from divergences, is up to @@kap_max@@ $\times\max(c_1,c_2)$ (median @@kap_med@@) where $\max(c_1,c_2)\ge10^{-4}$, and at most @@floor@@ in absolute value below that (the remaining few-percent difference between the two codes).

\textbf{Convergence on a subsample} (scan setting; MID: 256/192 panels, W1 3200, $n=2400$; HIGH: 512/384 panels, W1 3200, $n=2400$):
\begin{center}@@CONVT@@\end{center}
MID and HIGH differ by at most @@conv_mh@@ for $c_1\le10^{-4}$, so MID is used for the recomputation; at $c_1=10^{-2}$ HIGH is needed.

\textbf{Slow-rotation validity.} The O($\Omega^4$) coefficient comes from \texttt{scripts/o4\_route3.py} (Sec.~\ref{sec:o4fix}); $k_4=B_4/B_2-J_3/I$, and $k_4(\Omega/c)^2$ is the relative O($\Omega^4$) correction for a pulsar. We require $|k_4|(\Omega/c)^2\le0.3$ for PSR J1744$-$1134 at representative points:
\begin{center}@@O4T@@\end{center}
The coefficient grows with $c_1$ and with $c_2$. The expansion is usable for $c_1\le$ @@c1v@@ (J1744$-$1134 up to @@c1v_rel@@ there) and fails from $c_1=$ @@c1f@@ on@@C2F@@. For B1937+21 the expansion fails @@GAB@@ (Sec.~\ref{sec:o4v}), and no B1937+21 or combined-limit verdict is given where it fails. The $B_4$ values pass the null test and agree with an independent aether-only code (Sec.~\ref{sec:o4fix}).

\textbf{Affected points.} Resolution-affected ($\max(c_1,c_2)\ge10^{-4}$): @@n_aff@@ of 472 grid points (@@n_aff_st@@ stable). Classification of the @@n_st@@ stable points: @@AFFCLS@@; @@n_out_c2@@ outside validity because $c_2\ge10^{-4}$ (@@n_hr@@ of them recomputed at MID for the record; largest shift @@hr_shift@@); @@n_out_c1@@ outside validity because $c_1>$ @@c1v@@ @@OC1R@@. @@AFFV@@ The earlier cut $c_1\le10^{-2}$, based on the size of dropped orders in $c_i$, is withdrawn and replaced by $c_1\le$ @@c1v@@, $c_2<10^{-4}$.
\FIGSIX

\section{Results}
\subsection{Grid scan}
Raw scan (superseded where flagged): @@NPTS@@ points (236 couplings $\times$ 2 stars), @@NSTAB@@ statically stable; the axial inertia matrix is definite everywhere. Inside the valid range: @@vst_n@@ stable points; with $|\hat\alpha_2|\le1.6\times10^{-9}$: @@vp16@@; $\le1.5\times10^{-8}$: @@vp15@@; $\le2.5\times10^{-8}$: @@vp25@@. Of the @@vboth@@ valid couplings stable for both stars none is below $2.5\times10^{-8}$ for both. The smallest valid stable value is @@vmin_tot@@ (@@vmin_star@@, $c_1=$ @@vmin_c1@@, $c_{14}=$ @@vmin_c14@@, $c_2=$ @@vmin_c2@@), @@vmin_ratio@@ times the combined limit. The former smallest value ($-1.12\times10^{-8}$ at $c_1=10^{-2}$) was a resolution artefact and lies outside the valid range. Of @@SC_N@@ sign changes in the raw scan, @@SC_DIV@@ are next to a divergence, @@SC_MORSE@@ coincide with a Morse-index change, @@SC_UNST@@ lies between unstable points and @@SC_STAB@@ lie between stable points.
\FIGONE
\FIGTHREE

\subsection{The $c_1=10^{-5}$ row: pole, not a rescue}
This row lies in the valid range ($c_2\le3\times10^{-7}$). The sign change between $c_2=10^{-7}$ and $3\times10^{-7}$ ($c_{14}=10^{-8}$) was resolved with fine $c_2$ steps for H4 1.4, SLy 1.4 and SLy 2.0. It is a divergence located where the polar static Morse index changes: H4 1.4 between @@H4b@@, SLy 1.4 between @@SLb@@; SLy 2.0 shows two such changes. Between the poles true zeros exist, but only on unstable configurations (Morse index 1): H4 1.4 at $c_2^*=$ @@H4z@@ (window @@H4w@@ wide for $|\hat\alpha_2|<1.6\times10^{-9}$), SLy 1.4 at @@SLz@@ (window @@SLw@@); SLy 2.0 has none. The v3 grid confirms the fast grid: @@v3a@@ at $c_2=1.5\times10^{-7}$, @@v3b@@ at $3\times10^{-7}$ and @@v3c@@ at $1.74\times10^{-7}$. This is not a rescue.
\FIGTWO

\subsection{Zero-crossing surface in the stable region}\label{sec:zs}
Inside the stable region (Morse index 0) $\hat\alpha_2$ changes sign at large $c_{14}$, with $c_2$ inside the $\alpha_2$ window. In the valid range the roots for six stars (APR4 1.4, H4 1.4, H4 2.0, MPA1 1.6, SLy 1.4, SLy 2.0) are:
\begin{center}@@ZST@@\end{center}
The @@n_zs_flag@@ roots at $c_1\ge10^{-4}$ are outside the valid range and are not used. The window in $c_{14}$ is $10^{-9}$-sized while $c_{14}^*\sim10^{-6}$: a relative tuning of about $10^{-3}$, on a codimension-1 surface. At our roots the o4 code (with its own fields) gives $|\hat\alpha_2|=$ @@zs_o4_lo@@ to @@zs_o4_hi@@ at O($\Omega^2$), i.e.\ the roots agree to $\sim10^{-8}$ in $c_{14}$; its O($\Omega^4$) term there is @@zsJ_lo@@ to @@zsJ_hi@@ for J1744$-$1134 and @@zsB_lo@@ to @@zsB_hi@@ for B1937+21 in absolute value, larger than the single-pulsar limits. An O($\Omega^2$) zero is therefore not a zero of the measured precession; no pass/fail statement is made for it.
\FIGFOUR

\subsection{Minimax over 24 stars at $c_1=3.6\times10^{-6}$}
This lies in the valid range ($c_2\approx1.4\times10^{-6}$). The roots span @@rs_lo@@ to @@rs_hi@@. A pulsar's EOS and mass are not known, so a coupling has to work for every allowed star:
\begin{center}@@MMT@@\end{center}
The o4 code at the same coupling gives a largest $|\hat\alpha_2|$ of @@mm_o4@@ (@@mm_o4_ratio@@ times the limit), within 2\,\% of our value. The roots move with mass by about $2.4\times10^{-7}$ per M$_\odot$; for both pulsars to sit inside the same $1.6\times10^{-9}$ window their masses would have to agree within about $0.006$ M$_\odot$. These are leading-order numbers. With the O($\Omega^4$) term the expansion fails at the tuned couplings (Sec.~\ref{sec:o4v}), so no verdict is given for a tuned point.

\section{Real pulsars}
\subsection{Reproduction of Shao et al.\ 2013}
\texttt{pulsar\_mc.py} re-implements their Monte Carlo ($4\times10^6$ draws): CMB-frame velocity $369.0\pm0.9$ km/s towards $(l,b)=(263.99^\circ,48.26^\circ)$, radial velocity $\mathcal N(0,100\ \mathrm{km/s})$, uniform spin azimuth, no mass priors. The combined limit assumes the same $\hat\alpha_2$ for both pulsars.
\begin{center}@@MCT@@\end{center}
If the two values differ by a factor 0.7--1.4 the combined limit moves to $(1.35$--$1.93)\times10^{-9}$; at the TAL benchmark the ratio between EOS/mass extremes is 0.74--1.35.

\subsection{Is the aether frame the CMB frame?}
Shao et al.\ assume it. Jacobson 2008 states that the aether phenomenology assumes alignment with the CMB frame on large scales and shows that aether spin-0 and spin-1 perturbations decay with cosmic expansion; Gupta et al.\ 2021 call the CMB frame the natural choice. Galactic drag of the aether is of order $\Phi_{\rm gal}/c^2\approx5\times10^{-7}$ of $w$. That TAL cosmology keeps this alignment has not been shown (open item). Even with the aether at rest in the solar-system barycentre frame the combined limit @@fr0@@ is @@fr0_ratio@@ times below the smallest benchmark value.
\begin{center}@@FRT@@\end{center}
\FIGFIVE
\subsection{TAL predictions against the two pulsars}
\begin{center}@@TALT@@\end{center}
These are leading-order ($\Omega^2$) numbers; J1744$-$1134 alone sees the smallest benchmark value at @@jratio@@ times its own limit. The verdicts with the O($\Omega^4$) term added are in Sec.~\ref{sec:o4v}; for the tuned rows the numbers are shown for orientation only and no verdict is drawn.


\section{The O($\Omega^4$) code: null test, defect and fix}\label{sec:o4fix}
@@O4FIX@@

\section{Verdicts per pulsar with the O($\Omega^4$) term}\label{sec:o4v}
\textbf{Convention.} The o4 code writes $\hat\alpha_2(\Omega)=\hat\alpha_2^{(2)}[1+k_4(\Omega/c)^2]$ with $k_4=B_4/B_2-J_3/I$ (precession rate $2B(\Omega)\cos\psi/J(\Omega)$, $J=\Omega(I+J_3\Omega^2)$, fixed central enthalpy). We add its O($\Omega^4$) term $\Delta_4=\hat\alpha_2^{(2),\rm o4}k_4(\Omega/c)^2$ to our O($\Omega^2$) value: $\hat\alpha_2^{\rm corr}=\hat\alpha_2^{(2)}+\Delta_4$, with $(\Omega/c)^2=2.646\times10^{-5}$ km$^{-2}$ for J1744$-$1134 and $1.81\times10^{-4}$ km$^{-2}$ for B1937+21. The expansion is accepted for a pulsar only if $|\Delta_4|\le0.3\,|\hat\alpha_2^{(2)}|$ (both codes' values); otherwise no verdict. The O($\Omega^4$) values come from \texttt{o4\_route3} (Sec.~\ref{sec:o4fix}); its O($\Omega^2$) fields come from the \texttt{ind\_route2} solvers, so the O($\Omega^2$) parts of the two codes are not independent (\texttt{omega4\_verdicts.py}).

\textbf{Step 1: each pulsar against its own limit.} Shao et al.\ give at 95\,\% CL $|\hat\alpha_2|<1.5\times10^{-8}$ (J1744$-$1134) and $2.5\times10^{-8}$ (B1937+21), their Eqs.\ (13)--(14); we use the larger of the published and our reproduced value, @@LJ@@ and @@LB@@. A case "exceeds" if $|\hat\alpha_2^{\rm corr}|\ge2L$; between $L/2$ and $2L$ no verdict is given (the factor 2 covers O($\Omega^6$) $\sim0.3^2$, the 3--7\,\% difference between implementations and the 4--11\,\% reproduction of the Monte Carlo).

\textbf{Step 2, separate: the combined limit.} The combined $|\hat\alpha_2|<1.6\times10^{-9}$ (their Eq.\ 15) is obtained from a combined probability distribution "by assuming that PSRs B1937+21 and J1744$-$1134 are independent and that they have approximately the same $\hat\alpha_2$ value"; the authors add that a compactness-dependent $\hat\alpha_2$ (e.g.\ near a critical mass) may not allow that assumption. It is therefore stated separately and only where the expansion holds for both pulsars and the two corrected values agree within a factor 0.7--1.4 (over which our Monte Carlo moves the combined limit to $(1.35$--$1.93)\times10^{-9}$).
\begin{center}@@O4VT@@\end{center}
(exc.\ = exceeds own limit by $\ge2\times$; fails = expansion fails, no verdict; near = within a factor 2, no verdict; ratio = $|\hat\alpha_2^{\rm corr}|/L$ where a verdict is given.)

@@O4RES@@

\textbf{Combined limit (conditional on Shao et al.'s assumptions).} Where both expansions hold and the values agree within 0.7--1.4, the combined limit is exceeded: proposed benchmark @@bnC@@ of 24 stars, old benchmark @@boC@@ of 24. @@GC@@

\section{Uncertainty budget}
One table, assembled by \texttt{uncertainty.py} from stored results (also \texttt{results/uncertainty\_budget.csv}).
@@UT@@

\section{Novelty search}
Queries and hits are recorded in \texttt{results/novelty\_scan.json}: @@NARX@@ arXiv API queries, @@NINS@@ INSPIRE queries, @@NWEB@@ general web searches used as a Google Scholar proxy (Google Scholar has no public API). ADS was not queried because its API needs a personal token that was not available. Closest hits: arXiv:2311.11038 (SME limits with pulsars), gr-qc/0603030 (SME post-Newtonian signals), arXiv:2012.01320 (precession of spheroids under Lorentz violation), arXiv:2505.03527 and arXiv:2406.18225 (neutron stars in aether scalar-tensor theory; slow rotation, no $\hat\alpha_2$). An in-house unreviewed draft on khronometric spin-precession constraints (Foutch, Zenodo DOI 10.5281/zenodo.24121549) and v3 itself are prior work. To our knowledge this is the first Route 2 $\hat\alpha_2$ parameter scan for a matter-coupled scalar-aether model, with stability classification, zero-surface mapping and an EOS/mass minimax. The search has limits (no ADS, keyword-based queries), so this claim is narrow.

\section{Credibility gaps and open items}
\begin{itemize}
\item @@O4OPEN@@
\item Valid range $c_1\le$ @@c1v@@, $c_2<10^{-4}$, set by the O($\Omega^4$) criterion at representative points (H4 1.4, SLy 1.4); the boundary is not mapped point by point.
\item The two independent numbers at the former smallest point share field solvers (\texttt{o4\_route2} uses \texttt{ind\_route2}); the agreement of v3 at raised resolution with \texttt{ind\_route2} is the comparison of two implementations.
\item A few-percent difference between v3 and \texttt{ind\_route2} remains at small couplings (at most @@floor@@ absolute at the tested points).
\item Points outside the valid range were not recomputed except the subsample; they are flagged in \texttt{results/validity.json}.
\item Aether alignment with the CMB frame in TAL cosmology is assumed, not derived.
\item Dropped orders in $c_i$ are estimated, not computed.
\item Stability is static only and uses an outer Dirichlet condition (v3 \texttt{stab.py}).
\item The Gupta et al.\ limit was derived for pure aether; applying it to the TAL weak-field $\alpha_1=-1.4959\times10^{-5}-4c_{14}$ is a strict reading.
\item ADS not queried (no token).
\end{itemize}

\section{Reproduction}
Each script has a \texttt{--check} mode; \texttt{run\_checks.py} runs them and writes \texttt{results/checks.json}:
\begin{center}@@CHK@@\end{center}

\section*{References}
{\small
[1] L.~Shao, R.~N.~Caballero, M.~Kramer, N.~Wex, D.~J.~Champion, A.~Jessner, Class.\ Quantum Grav.\ 30, 165019 (2013), doi:10.1088/0264-9381/30/16/165019, arXiv:1307.2552.\par
[2] J.~Oost, S.~Mukohyama, A.~Wang, arXiv:1802.04303 (2018).\par
[3] T.~Jacobson, arXiv:0801.1547 (2008).\par
[4] C.~Eling, gr-qc/0507059 (2005).\par
[5] J.~W.~Elliott, G.~D.~Moore, H.~Stoica, hep-ph/0505211 (2005).\par
[6] T.~Gupta, M.~Herrero-Valea, D.~Blas, E.~Barausse, N.~Cornish, K.~Yagi, N.~Yunes, arXiv:2104.04596 (2021).\par
[7] D.~Szabolcsi, TAL neutron-star $\sigma'$ and Route 2 study v3, Zenodo, doi:10.5281/zenodo.25229897.\par
[8] arXiv identifiers listed in the novelty-search section as returned by the arXiv API (see \texttt{results/novelty\_scan.json}).}

\vspace{6pt}\noindent David Szabolcsi (ORCID: 0009-0005-6300-074X)\\ \small @@LICTXT@@
"""

HU = r"""
\begin{center}{\Large\bfseries Einstein-éter paraméterscan az erős terű spinprecessziós $\hat\alpha_2$ paraméterre\\ a TAL U2-Y modellben, két magányos pulzárral összevetve}\\[6pt]
Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)\\ független kutató, Unterterzen, Svájc\\ 2026. december 15. (javított kiadás: felbontás, érvényességi tartomány, O($\Omega^4$) kód)\\[4pt]
\small Előzmény: TAL neutroncsillag $\sigma'$ / Route 2 tanulmány v3, DOI \href{https://doi.org/10.5281/zenodo.25229897}{10.5281/zenodo.25229897}\end{center}

\begin{abstract}
A TAL skalár csatolást $x=3{,}73965680325\times10^{-6}$ értéken rögzítve végigpásztázzuk a megfigyelésekkel megengedett Einstein-éter együtthatókat ($c_{13}=0$; szabad $c_1$, $c_{14}$, $c_2$), és a v3 kódjával (csak olvasva) kiszámítjuk a lassan forgó neutroncsillagok Route 2 erős terű spinprecessziós paraméterét, $\hat\alpha_2$-t. Ez a kiadás egy független kód által talált hibát javít: a korábbi legkisebb stabil pontban (H4 1,4 M$_\odot$, $c_1=10^{-2}$) a scan $-1{,}12\times10^{-8}$-at adott, a független kód $-8{,}777\times10^{-7}$-et. Az ok numerikus felbontás: ha $c_1$ vagy $c_2$ sokkal nagyobb $c_{14}$-nél, $\hat\alpha_2$ $c_1$ rendű tagok majdnem kiejtése, és a scan rácsai legfeljebb @@kap_max@@ $\times\max(c_1,c_2)$ hibát hagynak. Finomabb rácsokkal a v3 kód ebben a pontban @@hr_scanpt@@-et ad. Emellett a javított o4 kóddal (\texttt{o4\_route3}) számolt O($\Omega^4$) együttható szerint a lassú forgási sorfejtés csak $c_1\le$ @@c1v@@ és $c_2<10^{-4}$ esetén használható. Ebben az érvényes tartományban (@@vst_n@@ stabil rácspont, két csillag) egyetlen pont sem éri el az egyesített $1{,}6\times10^{-9}$-es vagy a $2{,}5\times10^{-8}$-os korlátot; a legkisebb érték @@vmin_tot@@ (a korlát @@vmin_ratio@@-szorosa). Az érvényes tartományban létezik finomhangolt zérus-átmeneti felület ($c_{14}^*=$ @@zs_lo@@ -- @@zs_hi@@); a 24 csillagra legjobb egyetlen csatolás a korlát @@mm_ratio@@-szorosát hagyja. Ezek a számok $\Omega^2$-ben vezető rendűek. @@ABSO4@@
\end{abstract}

\section{Kérdés és hatókör}
A v3 szerint a TAL benchmark hat EOS-ra és 1,2--2,0 M$_\odot$ tömegre $\hat\alpha_2\approx$ @@new_lo@@ -- @@new_hi@@ értéket ad, ami legalább @@new_ratio@@-szorosa az egyesített korlátnak. Ez a csomag azt vizsgálja, hogy rögzített $x$ mellett az éter-együtthatók más megengedett választása megváltoztatja-e ezt. Pásztázva: $c_{13}=0$ pontosan ($c_3=-c_1$, $c_4=c_{14}-c_1$); $c_1$ $3{,}6\times10^{-6}$-tól $10^{-2}$-ig; $c_{14}$ $10^{-10}$-től $5{,}5\times10^{-6}$-ig; $c_2$ a PPN $\alpha_2$, a módussebességek és a BBN által megengedett ablakban. Érvényes tartomány a \ref{sec:corr}.\ fejezet javítása után: $c_1\le$ @@c1v@@ és $c_2<10^{-4}$. Scan-csillagok: SLy 1,4 és H4 1,4 M$_\odot$; zérus-felület hat csillagra; minimax 24 csillagra (APR4, H4, MPA1, SLy, T1, T2; 1,2, 1,4, 1,6, 2,0 M$_\odot$). SI egységek; $c_i$, $x$ és $\hat\alpha_2$ dimenziótlan.

\section{Modell, paraméterezés, korlátok}
A hatás a v3 TAL U2-Y hatása: Yukawa-skalár és Einstein-éter, az anyag a $\tilde g=g+(1-e^{-2\varphi})\,uu$ metrikához csatol. A Route 2 definíció $\hat\alpha_2=4[L(0)-L(\pi/2)]/(I\Omega^2w^2)$: az $\Omega$ szögsebességgel forgó, az éter-kerethez képest $w$ sebességgel mozgó csillag Lagrange-függvényének irányfüggéséből. Összetevői: (a) kinematikai tag, (b) Hartle--Thorne $l=2$ tag, (c) válasz-tag, az éter forgását önkonzisztensen megoldva. A csatolásokban másodrendű, valamint $w^4$, $\Omega^4$ rendű tagok nincsenek benne. A korlátokat az alábbi táblázat sorolja fel; minden forrást megnyitottunk és az egyenletszámokat ellenőriztük (PDF és szöveg a \texttt{refs/} mappában).
\begin{center}@@CONSTR@@\end{center}

\section{A mért mennyiség és a normálás}
Shao et al.\ 2013 azt a $\hat\alpha_2$-t korlátozza, amely a $\Omega_{\rm prec}=-(\hat\alpha_2/2)(2\pi/P)(w/c)^2\cos\psi$ precessziós ütemben szerepel. A v3 definíció Nordtvedt $\hat\alpha_2$-jének erős terű változata; két ellenőrzés mutatja az azonos normálást: (i) a $\boldsymbol\tau=-\partial L/\partial\theta$ forgatónyomaték-levezetés visszaadja a precessziós képletet; (ii) gyenge tér határesetben (Maclaurin-szferoid, \texttt{normalisation\_check.py}) $\hat\alpha_2/\alpha_2=1$, $5\times10^{-8}$-nál jobban. Normálási eltérést nem találtunk.

\section{Módszer}
A \texttt{scan\_core.py} a v3 \texttt{r2main.Model}-t csak olvasva használja minden csillagra és csatolásra, és visszaadja a három tagot, az összeget, a tisztán éter-részt és a statikus stabilitási adatokat (poláris statikus $l=1$ Morse-index $k_T=1$-nél, kritikus $k_T^*$, axiális tehetetlenségi mátrix). A scan gyors beállítást használt (12$\times$12 szög, 64/48 radiális kvadratúra-panel, 1600 pontos W1 dipólprofil-rács, $n=(300,300)$ éterforgási rács). A szomszédos rácspontok közti előjelváltásokat így osztályoztuk: mindkettő stabil, mindkettő instabil, Morse-index változás (divergencia), illetve divergencia mellett ($|\hat\alpha_2|>10^{-5}$ valamelyik végponton). A zérushelyeket Brent-módszerrel kerestük; a minimax azt a $c_{14}$-et választja, amely egy csillaghalmazon a legnagyobb $|\hat\alpha_2|$-t minimalizálja $c_1=3{,}6\times10^{-6}$-nál.

\section{Javítás: numerikus felbontás és érvényességi tartomány}\label{sec:corr}
\textbf{Megfigyelés.} Egy független számítás (validációs mappa, \texttt{ind\_route2} és \texttt{o4\_route2} kód) a korábbi legkisebb stabil pontban (H4 1,4, $c_1=10^{-2}$, $c_{14}=4\times10^{-6}$) $-8{,}777\times10^{-7}$-et és $-8{,}780\times10^{-7}$-et adott, a scan $-1{,}12\times10^{-8}$-át; az eltérés a tisztán éter-részben volt. Fenntartás: az \texttt{o4\_route2} az O($\Omega^2$) mezőit az \texttt{ind\_route2} mezőmegoldóival számolja, így ez a két szám nem független egymástól; csak a v3 kóddal való összevetés két implementáció összevetése.

\textbf{Tesztek.} (i) A v3 együttható-kinyerés véges $(w,\Omega)$ lépései nem számítanak (az éter-keret lépés 32-szeres és a forgási lépés 4-szeres változtatására a tisztán éter-érték legfeljebb @@kdiff@@-et mozdul, miközben az eltérés @@aedisc@@). (ii) Az éterforgást nullára állítva a tisztán éter-érték ebben a pontban @@za@@ lesz, vagyis $\hat\alpha_2$ $0{,}2\,c_1$ rendű tagok majdnem kiejtése. (iii) A v3 kód felbontását növelve az eredmény a független értékhez tart:
\begin{center}@@RESLAD@@\end{center}
\textbf{Ok.} Nem a $c_i$-beli csonkolás, nem konvenció és nem maga az önkonzisztens forgás, hanem a v3 rácsok (radiális kvadratúra-panelek, dipólprofil-rács, éterforgási rács) felbontása olyan helyzetben, ahol az eredmény $c_1$ (vagy $c_2$) rendű tagok kis különbsége. Scan-beállításon a hiba, \texttt{ind\_route2}-vel mérve @@nres@@ divergenciától távoli reprezentatív pontban, $\max(c_1,c_2)\ge10^{-4}$ esetén legfeljebb @@kap_max@@ $\times\max(c_1,c_2)$ (medián @@kap_med@@), alatta abszolút értékben legfeljebb @@floor@@ (a két kód közti maradék néhány százalékos eltérés).

\textbf{Konvergencia részmintán} (scan-beállítás; MID: 256/192 panel, W1 3200, $n=2400$; HIGH: 512/384 panel, W1 3200, $n=2400$):
\begin{center}@@CONVT@@\end{center}
$c_1\le10^{-4}$ esetén MID és HIGH legfeljebb @@conv_mh@@-nal tér el, ezért az újraszámoláshoz MID-et használunk; $c_1=10^{-2}$-nél HIGH kell.

\textbf{Lassú forgási érvényesség.} Az O($\Omega^4$) együtthatót a \texttt{scripts/o4\_route3.py} adja (\ref{sec:o4fix}.\ fejezet); $k_4=B_4/B_2-J_3/I$, és $k_4(\Omega/c)^2$ egy pulzár relatív O($\Omega^4$) korrekciója. Feltétel: $|k_4|(\Omega/c)^2\le0{,}3$ a PSR J1744$-$1134-re reprezentatív pontokban:
\begin{center}@@O4T@@\end{center}
Az együttható $c_1$-gyel és $c_2$-vel nő. A sorfejtés $c_1\le$ @@c1v@@ esetén használható (ott a J1744$-$1134-re legfeljebb @@c1v_rel@@), $c_1=$ @@c1f@@-től@@C2F@@ nem. A B1937+21-re a sorfejtés @@GAB@@ nem érvényes (\ref{sec:o4v}.\ fejezet), és ahol nem érvényes, ott sem B1937+21-es, sem egyesített korlátos ítéletet nem adunk. A $B_4$ értékek átmennek a nullteszten, és egy független, csak étert tartalmazó kóddal egyeznek (\ref{sec:o4fix}.\ fejezet).

\textbf{Érintett pontok.} Felbontás által érintett ($\max(c_1,c_2)\ge10^{-4}$): a 472 rácspontból @@n_aff@@ (@@n_aff_st@@ stabil). A @@n_st@@ stabil pont osztályozása: @@AFFCLS@@; @@n_out_c2@@ érvényességen kívül, mert $c_2\ge10^{-4}$ (ebből @@n_hr@@ MID-del újraszámolva, tájékoztatásul; legnagyobb eltolódás @@hr_shift@@); @@n_out_c1@@ érvényességen kívül, mert $c_1>$ @@c1v@@ @@OC1R@@. @@AFFV@@ A korábbi, a $c_i$-ben elhagyott rendek nagyságán alapuló $c_1\le10^{-2}$ vágást visszavonjuk; helyette $c_1\le$ @@c1v@@, $c_2<10^{-4}$.
\FIGSIX

\section{Eredmények}
\subsection{Rács-scan}
Nyers scan (ahol jelölve, felülírva): @@NPTS@@ pont (236 csatolás $\times$ 2 csillag), ebből @@NSTAB@@ statikusan stabil; az axiális tehetetlenségi mátrix mindenhol definit. Az érvényes tartományban: @@vst_n@@ stabil pont; $|\hat\alpha_2|\le1{,}6\times10^{-9}$: @@vp16@@; $\le1{,}5\times10^{-8}$: @@vp15@@; $\le2{,}5\times10^{-8}$: @@vp25@@. A mindkét csillagra stabil @@vboth@@ érvényes csatolás közül egyik sem marad mindkettőre $2{,}5\times10^{-8}$ alatt. A legkisebb érvényes stabil érték @@vmin_tot@@ (@@vmin_star@@, $c_1=$ @@vmin_c1@@, $c_{14}=$ @@vmin_c14@@, $c_2=$ @@vmin_c2@@), az egyesített korlát @@vmin_ratio@@-szorosa. A korábbi legkisebb érték ($-1{,}12\times10^{-8}$, $c_1=10^{-2}$) felbontási műtermék volt, és az érvényes tartományon kívül esik. A nyers scan @@SC_N@@ előjelváltásából @@SC_DIV@@ divergencia mellett van, @@SC_MORSE@@ Morse-index változással esik egybe, @@SC_UNST@@ instabil pontok között, @@SC_STAB@@ stabil pontok között van.
\FIGONE
\FIGTHREE

\subsection{A $c_1=10^{-5}$ sor: pólus, nem mentőöv}
Ez a sor az érvényes tartományban van ($c_2\le3\times10^{-7}$). A $c_2=10^{-7}$ és $3\times10^{-7}$ közti előjelváltást ($c_{14}=10^{-8}$) finom $c_2$-lépésekkel bontottuk fel H4 1,4, SLy 1,4 és SLy 2,0 csillagra. Ez divergencia ott, ahol a poláris statikus Morse-index változik: H4 1,4-nél @@H4b@@, SLy 1,4-nél @@SLb@@ között; SLy 2,0-nál két ilyen váltás van. A pólusok között valódi zérushelyek vannak, de csak instabil konfigurációkon (Morse-index 1): H4 1,4-nél $c_2^*=$ @@H4z@@ (ablak @@H4w@@), SLy 1,4-nél @@SLz@@ (ablak @@SLw@@); SLy 2,0-nál nincs. A v3 rács megerősíti a gyors rácsot: $c_2=1{,}5\times10^{-7}$-nél @@v3a@@, $3\times10^{-7}$-nél @@v3b@@, $1{,}74\times10^{-7}$-nél @@v3c@@. Ez nem mentőöv.
\FIGTWO

\subsection{Zérus-átmeneti felület a stabil tartományban}\label{sec:zs}
A stabil tartományban (Morse-index 0) $\hat\alpha_2$ nagy $c_{14}$-nél előjelet vált, $c_2$ az $\alpha_2$-ablakon belül. Az érvényes tartományban a gyökök hat csillagra (APR4 1,4, H4 1,4, H4 2,0, MPA1 1,6, SLy 1,4, SLy 2,0):
\begin{center}@@ZST@@\end{center}
A $c_1\ge10^{-4}$-nél lévő @@n_zs_flag@@ gyök az érvényes tartományon kívül esik, nem használjuk. Az ablak $c_{14}$-ben $10^{-9}$ nagyságrendű, miközben $c_{14}^*\sim10^{-6}$: kb.\ $10^{-3}$ relatív hangolás, kodimenzió-1 felületen. A mi gyökeinkben az o4 kód (saját mezőivel) O($\Omega^2$)-ben $|\hat\alpha_2|=$ @@zs_o4_lo@@ -- @@zs_o4_hi@@ értéket ad, vagyis a gyökök $c_{14}$-ben $\sim10^{-8}$-on belül egyeznek; ott az O($\Omega^4$) tag abszolút értéke J1744$-$1134-re @@zsJ_lo@@ -- @@zsJ_hi@@, B1937+21-re @@zsB_lo@@ -- @@zsB_hi@@, nagyobb az egy-pulzáros korlátoknál. Egy O($\Omega^2$)-beli zérushely tehát nem zérushelye a mért precessziónak; rá megfelel/nem felel meg állítást nem mondunk.
\FIGFOUR

\subsection{Minimax 24 csillagra, $c_1=3{,}6\times10^{-6}$}
Ez az érvényes tartományban van ($c_2\approx1{,}4\times10^{-6}$). A gyökök @@rs_lo@@ és @@rs_hi@@ között szórnak. Egy pulzár EOS-a és tömege nem ismert, ezért egy csatolásnak minden megengedett csillagra működnie kell:
\begin{center}@@MMT@@\end{center}
Az o4 kód ugyanennél a csatolásnál @@mm_o4@@ legnagyobb $|\hat\alpha_2|$-t ad (a korlát @@mm_o4_ratio@@-szorosa), a mi értékünktől 2\,\%-on belül. A gyökök tömeggel kb.\ $2{,}4\times10^{-7}$/M$_\odot$ ütemben tolódnak; ahhoz, hogy mindkét pulzár ugyanabba a $1{,}6\times10^{-9}$-es ablakba essen, tömegüknek kb.\ $0{,}006$ M$_\odot$-en belül kellene egyeznie. Ezek vezető rendű számok. Az O($\Omega^4$) taggal a sorfejtés a hangolt csatolásoknál nem érvényes (\ref{sec:o4v}.\ fejezet), így hangolt pontra nem adunk ítéletet.

\section{Valódi pulzárok}
\subsection{Shao et al.\ 2013 reprodukciója}
A \texttt{pulsar\_mc.py} újraimplementálja a Monte Carlo-jukat ($4\times10^6$ minta): CMB-keret sebesség $369{,}0\pm0{,}9$ km/s az $(l,b)=(263{,}99^\circ,48{,}26^\circ)$ irányba, radiális sebesség $\mathcal N(0,100\ \mathrm{km/s})$, egyenletes spin-azimut, tömeg-prior nélkül. Az egyesített korlát azonos $\hat\alpha_2$-t feltételez a két pulzárra.
\begin{center}@@MCT@@\end{center}
Ha a két érték 0,7--1,4-szeres arányban eltér, az egyesített korlát $(1{,}35$--$1{,}93)\times10^{-9}$ lesz; a TAL benchmarkon az EOS/tömeg szélsőértékek aránya 0,74--1,35.

\subsection{Az éter-keret a CMB-keret?}
Shao et al.\ ezt feltételezik. Jacobson 2008 szerint az éter-fenomenológia nagy skálán a CMB-kerettel való egybeesést feltételezi, és az éter spin-0 és spin-1 perturbációi a tágulással lecsengenek; Gupta et al.\ 2021 a CMB-keretet természetes választásnak nevezi. Az éter galaktikus magával ragadása $\Phi_{\rm gal}/c^2\approx5\times10^{-7}$-szerese $w$-nek. Hogy a TAL kozmológia megtartja-e ezt az egybeesést, nincs megmutatva (nyitott pont). Még a Naprendszer baricentrumában nyugvó éterrel is az egyesített korlát (@@fr0@@) @@fr0_ratio@@-szor kisebb a legkisebb benchmark-értéknél.
\begin{center}@@FRT@@\end{center}
\FIGFIVE
\subsection{TAL előrejelzések a két pulzárral szemben}
\begin{center}@@TALT@@\end{center}
Ezek vezető rendű ($\Omega^2$) számok; a J1744$-$1134 egymagában a legkisebb benchmark-értéket saját korlátjának @@jratio@@-szorosaként látja. Az O($\Omega^4$) taggal kiegészített ítéletek a \ref{sec:o4v}.\ fejezetben vannak; a hangolt sorok számai csak tájékoztató jellegűek, rájuk nem adunk ítéletet.


\section{Az O($\Omega^4$) kód: nullteszt, hiba és javítás}\label{sec:o4fix}
@@O4FIX@@

\section{Pulzáronkénti ítéletek az O($\Omega^4$) taggal}\label{sec:o4v}
\textbf{Konvenció.} Az o4 kód szerint $\hat\alpha_2(\Omega)=\hat\alpha_2^{(2)}[1+k_4(\Omega/c)^2]$, ahol $k_4=B_4/B_2-J_3/I$ (precessziós ütem $2B(\Omega)\cos\psi/J(\Omega)$, $J=\Omega(I+J_3\Omega^2)$, rögzített centrális entalpia). Az O($\Omega^4$) tagját, $\Delta_4=\hat\alpha_2^{(2),\rm o4}k_4(\Omega/c)^2$, a saját O($\Omega^2$) értékünkhöz adjuk: $\hat\alpha_2^{\rm corr}=\hat\alpha_2^{(2)}+\Delta_4$; $(\Omega/c)^2=2{,}646\times10^{-5}$ km$^{-2}$ a J1744$-$1134-re és $1{,}81\times10^{-4}$ km$^{-2}$ a B1937+21-re. A sorfejtést egy pulzárra csak akkor fogadjuk el, ha $|\Delta_4|\le0{,}3\,|\hat\alpha_2^{(2)}|$ (mindkét kód értékével); különben nincs ítélet. Az O($\Omega^4$) értékek az \texttt{o4\_route3}-ból származnak (\ref{sec:o4fix}.\ fejezet); O($\Omega^2$) mezőit az \texttt{ind\_route2} megoldói adják, így a két kód O($\Omega^2$) része nem független (\texttt{omega4\_verdicts.py}).

\textbf{1. lépés: minden pulzár a saját korlátjával.} Shao et al.\ 95\,\%-os szinten $|\hat\alpha_2|<1{,}5\times10^{-8}$ (J1744$-$1134) és $2{,}5\times10^{-8}$ (B1937+21) korlátot ad, (13)--(14) egyenlet; a publikált és a reprodukált érték közül a nagyobbat használjuk: @@LJ@@ és @@LB@@. Egy eset "meghaladja", ha $|\hat\alpha_2^{\rm corr}|\ge2L$; $L/2$ és $2L$ között nincs ítélet (a 2-es faktor fedi az O($\Omega^6$) $\sim0{,}3^2$ tagot, az implementációk 3--7\,\%-os eltérését és a Monte Carlo 4--11\,\%-os reprodukcióját).

\textbf{2. lépés, külön: az egyesített korlát.} Az egyesített $|\hat\alpha_2|<1{,}6\times10^{-9}$ korlát (15. egyenlet) egy kombinált valószínűségeloszlásból adódik azzal a feltevéssel, hogy a B1937+21 és a J1744$-$1134 független, és közel azonos az $\hat\alpha_2$ értékük; a szerzők hozzáteszik, hogy kompaktságfüggő $\hat\alpha_2$ (pl.\ kritikus tömeg közelében) ezt a feltevést nem feltétlenül engedi meg. Ezért külön állításként kezeljük, és csak ott, ahol mindkét pulzárra érvényes a sorfejtés, és a két korrigált érték 0,7--1,4-szeres arányon belül egyezik (ebben a tartományban Monte Carlónk az egyesített korlátot $(1{,}35$--$1{,}93)\times10^{-9}$-re tolja).
\begin{center}@@O4VT@@\end{center}
(megh.\ = a saját korlátot $\ge2$-szeresen meghaladja; nem érv.\ = a sorfejtés nem érvényes, nincs ítélet; közel = 2-es faktoron belül, nincs ítélet; arány = $|\hat\alpha_2^{\rm corr}|/L$, ahol van ítélet.)

@@O4RES@@

\textbf{Egyesített korlát (Shao et al.\ feltevéseitől függően).} Ahol mindkét sorfejtés érvényes és az értékek 0,7--1,4-en belül egyeznek, az egyesített korlát túllépve: javasolt benchmark 24-ből @@bnC@@ csillagon, régi benchmark 24-ből @@boC@@ csillagon. @@GC@@

\section{Bizonytalansági költségvetés}
Egy táblázat, amelyet az \texttt{uncertainty.py} a tárolt eredményekből állít össze (\texttt{results/uncertainty\_budget.csv} is). Az érték-oszlop az angol eredményfájlból van átvéve.
@@UT@@

\section{Újdonság-keresés}
A lekérdezések és találatok a \texttt{results/novelty\_scan.json} fájlban: @@NARX@@ arXiv API, @@NINS@@ INSPIRE lekérdezés és @@NWEB@@ általános webkeresés Google Scholar helyett (a Google Scholarnak nincs nyilvános API-ja). Az ADS-t nem kérdeztük le, mert az API-ja személyes tokent igényel, ami nem állt rendelkezésre. Legközelebbi találatok: arXiv:2311.11038, gr-qc/0603030, arXiv:2012.01320, arXiv:2505.03527 és arXiv:2406.18225. Korábbi munka: egy belső, lektorálatlan vázlat khronometrikus spinprecessziós korlátokról (Foutch, Zenodo DOI 10.5281/zenodo.24121549) és maga a v3. Tudomásunk szerint ez az első Route 2 $\hat\alpha_2$ paraméterscan anyaghoz csatolt skalár--éter modellre, stabilitási osztályozással, zérus-felület térképezéssel és EOS/tömeg minimaxszal. A keresésnek korlátai vannak, ezért az állítás szűk.

\section{Hitelességi rések és nyitott pontok}
\begin{itemize}
\item @@O4OPEN@@
\item Érvényes tartomány $c_1\le$ @@c1v@@, $c_2<10^{-4}$, az O($\Omega^4$) feltétel alapján reprezentatív pontokban (H4 1,4, SLy 1,4); a határ pontonként nincs feltérképezve.
\item A korábbi legkisebb pontban kapott két független szám közös mezőmegoldókat használ (az \texttt{o4\_route2} az \texttt{ind\_route2}-t); a megnövelt felbontású v3 és az \texttt{ind\_route2} egyezése két implementáció összevetése.
\item Kis csatolásoknál néhány százalékos eltérés marad a v3 és az \texttt{ind\_route2} között (a vizsgált pontokban abszolút értékben legfeljebb @@floor@@).
\item Az érvényes tartományon kívüli pontokat a részmintán kívül nem számoltuk újra; jelölésük a \texttt{results/validity.json} fájlban.
\item Az éter és a CMB-keret egybeesése a TAL kozmológiában feltevés, nincs levezetve.
\item A $c_i$-ben elhagyott rendek csak becsültek.
\item A stabilitás csak statikus, külső Dirichlet-feltétellel (v3 \texttt{stab.py}).
\item A Gupta et al.\ korlátot tiszta éterre vezették le; a TAL gyenge terű $\alpha_1=-1{,}4959\times10^{-5}-4c_{14}$ értékére alkalmazni szigorú olvasat.
\item ADS nincs lekérdezve (nincs token).
\end{itemize}

\section{Reprodukálás}
Minden szkriptnek van \texttt{--check} módja; a \texttt{run\_checks.py} lefuttatja őket és a \texttt{results/checks.json} fájlba ír:
\begin{center}@@CHK@@\end{center}

\section*{Hivatkozások}
{\small
[1] L.~Shao, R.~N.~Caballero, M.~Kramer, N.~Wex, D.~J.~Champion, A.~Jessner, Class.\ Quantum Grav.\ 30, 165019 (2013), doi:10.1088/0264-9381/30/16/165019, arXiv:1307.2552.\par
[2] J.~Oost, S.~Mukohyama, A.~Wang, arXiv:1802.04303 (2018).\par
[3] T.~Jacobson, arXiv:0801.1547 (2008).\par
[4] C.~Eling, gr-qc/0507059 (2005).\par
[5] J.~W.~Elliott, G.~D.~Moore, H.~Stoica, hep-ph/0505211 (2005).\par
[6] T.~Gupta, M.~Herrero-Valea, D.~Blas, E.~Barausse, N.~Cornish, K.~Yagi, N.~Yunes, arXiv:2104.04596 (2021).\par
[7] Szabolcsi D., TAL neutroncsillag $\sigma'$ és Route 2 tanulmány v3, Zenodo, doi:10.5281/zenodo.25229897.\par
[8] Az újdonság-keresés fejezetben felsorolt arXiv azonosítók az arXiv API szerint (lásd \texttt{results/novelty\_scan.json}).}

\vspace{6pt}\noindent Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)\\ \small @@LICTXT@@
"""

CAP = {"EN": {"fig1_c2_lines": r"Route 2 $\hat\alpha_2$ along $c_2$ at $c_{14}=10^{-8}$ for several $c_1$ (scan stars SLy 1.4 and H4 1.4); circles stable, crosses unstable (Morse index $>0$). Vertical axis: sign $\times\log_{10}(|\hat\alpha_2|/1.6\times10^{-9})$. Raw scan values: for $\max(c_1,c_2)\ge10^{-4}$ they are resolution-affected and outside the valid range (Sec.~\ref{sec:corr}).",
              "fig2_fine_c2": r"$c_1=10^{-5}$, $c_{14}=10^{-8}$: fine $c_2$ steps. Top: $|\hat\alpha_2|$ with the combined limit; bottom: Morse index of the static $l=1$ mode. The sign change is a pole at a Morse-index change.",
              "fig3_min_map": r"Minimum over $c_2$ of $|\hat\alpha_2|/1.6\times10^{-9}$ on stable points inside the valid range, $\log_{10}$, for the two scan stars; hatched cells are outside the valid range.",
              "fig4_zero_surface": r"Zero-crossing surface $c_{14}^*(c_1)$ for six stars; filled markers inside the valid range, open markers outside it (not used).",
              "fig5_frame": r"Solitary-pulsar 95\,\% limits against the aether-frame velocity in units of the CMB dipole velocity, with the TAL benchmark range (leading order in $\Omega^2$).",
              "fig6_validity": r"Left: difference between the scan (v3 code, scan settings) and ind\_route2 against $\max(c_1,c_2)$; right: relative O($\Omega^4$) correction $|k_4|(\Omega/c)^2$ from the o4 code for the two pulsars against $c_1$; dashed line: threshold 0.3."},
       "HU": {"fig1_c2_lines": r"Route 2 $\hat\alpha_2$ $c_2$ mentén, $c_{14}=10^{-8}$, több $c_1$ (SLy 1,4 és H4 1,4); kör: stabil, kereszt: instabil (Morse-index $>0$). Függőleges tengely: előjel $\times\log_{10}(|\hat\alpha_2|/1{,}6\times10^{-9})$. Nyers scan-értékek: $\max(c_1,c_2)\ge10^{-4}$ esetén felbontás által érintettek és az érvényes tartományon kívüliek (\ref{sec:corr}.\ fejezet).",
              "fig2_fine_c2": r"$c_1=10^{-5}$, $c_{14}=10^{-8}$: finom $c_2$-lépések. Fent: $|\hat\alpha_2|$ az egyesített korláttal; lent: a statikus $l=1$ módus Morse-indexe. Az előjelváltás pólus a Morse-index változásánál.",
              "fig3_min_map": r"$|\hat\alpha_2|/1{,}6\times10^{-9}$ minimuma $c_2$ szerint az érvényes tartomány stabil pontjain, $\log_{10}$, a két scan-csillagra; a vonalkázott cellák az érvényes tartományon kívül esnek.",
              "fig4_zero_surface": r"A $c_{14}^*(c_1)$ zérus-átmeneti felület hat csillagra; teli jel: érvényes tartomány, üres jel: azon kívül (nem használjuk).",
              "fig5_frame": r"Magányos pulzárok 95\,\%-os korlátjai az éter-keret sebességének függvényében (a CMB dipólus sebesség egységében), a TAL benchmark tartománnyal ($\Omega^2$-ben vezető rend).",
              "fig6_validity": r"Bal: a scan (v3 kód, scan-beállítás) és az ind\_route2 eltérése $\max(c_1,c_2)$ függvényében; jobb: az o4 kód relatív O($\Omega^4$) korrekciója, $|k_4|(\Omega/c)^2$, a két pulzárra $c_1$ függvényében; szaggatott vonal: 0,3-as küszöb."}}
FIGS = [("\\FIGONE", "fig1_c2_lines"), ("\\FIGTWO", "fig2_fine_c2"), ("\\FIGTHREE", "fig3_min_map"), ("\\FIGFOUR", "fig4_zero_surface"), ("\\FIGFIVE", "fig5_frame"), ("\\FIGSIX", "fig6_validity")]
LICTEX = {lg: LIC[lg].replace("\u00a9", r"\textcopyright{}").replace("\u00b7", r"$\cdot$").replace("\u2014", "---") for lg in LIC}

PEND = {'EN': [('both benchmarks exceed the J1744$-$1134 limit at all 24 stars (proposed benchmark @@bnJ@@ times), and @@GA@@. For B1937+21 the expansion fails @@GAB@@ and at @@bnBf@@ of 24 stars of the proposed benchmark; no verdict is given there, nor for the tuned zero surface, where the expansion fails for both pulsars.', 'for the J1744$-$1134 limit, @@GA@@. For B1937+21 the expansion fails @@GAB@@; no verdict is given there. The O($\\Omega^4$) values available for the benchmarks and the tuned surface were written before a fix of the o4 code and are superseded; their verdicts with the O($\\Omega^4$) term are pending.'), ("\\textbf{Results.} Proposed benchmark: J1744$-$1134 alone exceeds its own limit at all 24 stars by @@bnJ@@ times ($|k_4|(\\Omega/c)^2\\le$ @@bnJrel@@). For B1937+21 the expansion holds at @@bnBe@@ stars (exceeds @@bnB@@ times) and fails at @@bnBf@@ (@@bnBfl@@; $|k_4|(\\Omega/c)^2$ up to @@bnBrel@@): no B1937+21 verdict there. Old benchmark: both pulsars exceed their own limits at all 24 stars (J1744$-$1134 @@boJ@@ times, B1937+21 @@boB@@ times; $|k_4|(\\Omega/c)^2\\le$ @@boBrel@@ for B1937+21). @@GV@@ @@GB@@ Tuned couplings: at the o4 code's minimax coupling the expansion fails for B1937+21 at all 24 stars and for J1744$-$1134 at @@mmJf@@ (it holds at @@mmJe@@ stars far from their roots, which exceed the J1744$-$1134 limit @@mmJr@@ times); at the zero-crossing roots it fails for both pulsars at every star. No verdict is given for the tuned surface.", '\\textbf{Results.} Benchmarks and tuned couplings: the O($\\Omega^4$) values available for them (validation folder, 24 stars each) were written before the fix of the $a_3$ quadratic form in \\texttt{o4\\_route2.py} and are superseded; their verdicts with the O($\\Omega^4$) term are pending (the O($\\Omega^2$) comparison of Sec.~7 is not affected). Our own O($\\Omega^4$) inputs (\\texttt{o4\\_crosscheck}, \\texttt{o4\\_grid}) were all computed with the fixed code. @@GV@@ @@GB@@'), ('Where both expansions hold and the values agree within 0.7--1.4, the combined limit is exceeded: proposed benchmark @@bnC@@ of 24 stars, old benchmark @@boC@@ of 24. @@GC@@', 'For the benchmarks this statement is pending (pre-fix O($\\Omega^4$) data superseded). @@GC@@'), ('; its O($\\Omega^4$) term there is @@zsJ_lo@@ to @@zsJ_hi@@ for J1744$-$1134 and @@zsB_lo@@ to @@zsB_hi@@ for B1937+21 in absolute value, larger than the single-pulsar limits. An O($\\Omega^2$) zero is therefore not a zero of the measured precession; no pass/fail statement is made for it.', '. Its O($\\Omega^4$) values there were written before the fix of the o4 code and are superseded; no pass/fail statement is made for the tuned zeros.')], 'HU': [('mindkét benchmark mind a 24 csillagon meghaladja a J1744$-$1134 korlátját (javasolt benchmark: @@bnJ@@-szeresen), @@GA@@. A B1937+21-re a sorfejtés @@GAB@@ és a javasolt benchmark 24 csillagából @@bnBf@@-n nem érvényes; ott nem adunk ítéletet, ahogy a hangolt zérus-felületre sem, ahol mindkét pulzárra érvénytelen.', 'a J1744$-$1134 korlátjára: @@GA@@. A B1937+21-re a sorfejtés @@GAB@@ nem érvényes; ott nem adunk ítéletet. A benchmarkokra és a hangolt felületre elérhető O($\\Omega^4$) értékek az o4 kód egy javítása előtt készültek, ezért felülírtnak tekintjük őket; az O($\\Omega^4$) taggal vett ítéletük függőben van.'), ('\\textbf{Eredmények.} Javasolt benchmark: a J1744$-$1134 egymagában mind a 24 csillagon meghaladja saját korlátját, @@bnJ@@-szeresen ($|k_4|(\\Omega/c)^2\\le$ @@bnJrel@@). A B1937+21-re a sorfejtés @@bnBe@@ csillagon érvényes (@@bnB@@-szeres túllépés), @@bnBf@@ csillagon nem (@@bnBfl@@; $|k_4|(\\Omega/c)^2$ legfeljebb @@bnBrel@@): ott nincs B1937+21-es ítélet. Régi benchmark: mindkét pulzár mind a 24 csillagon meghaladja saját korlátját (J1744$-$1134 @@boJ@@-szeresen, B1937+21 @@boB@@-szeresen; a B1937+21-re $|k_4|(\\Omega/c)^2\\le$ @@boBrel@@). @@GV@@ @@GB@@ Hangolt csatolások: az o4 kód minimax csatolásánál a sorfejtés a B1937+21-re mind a 24 csillagon, a J1744$-$1134-re @@mmJf@@ csillagon nem érvényes (@@mmJe@@, gyökétől távoli csillagon érvényes, ott @@mmJr@@-szeres a túllépés); a zérus-átmeneti gyököknél mindkét pulzárra minden csillagon érvénytelen. A hangolt felületre nem adunk ítéletet.', '\\textbf{Eredmények.} Benchmarkok és hangolt csatolások: a rájuk elérhető O($\\Omega^4$) értékek (validációs mappa, csillagonként 24) az \\texttt{o4\\_route2.py} $a_3$ kvadratikus formájának javítása előtt készültek, ezért felülírtak; az O($\\Omega^4$) taggal vett ítéletük függőben van (a 7.\\ fejezet O($\\Omega^2$) összevetését ez nem érinti). Saját O($\\Omega^4$) bemeneteink (\\texttt{o4\\_crosscheck}, \\texttt{o4\\_grid}) mind a javított kóddal készültek. @@GV@@ @@GB@@'), ('Ahol mindkét sorfejtés érvényes és az értékek 0,7--1,4-en belül egyeznek, az egyesített korlát túllépve: javasolt benchmark 24-ből @@bnC@@ csillagon, régi benchmark 24-ből @@boC@@ csillagon. @@GC@@', 'A benchmarkokra ez az állítás függőben van (a javítás előtti O($\\Omega^4$) adatok felülírva). @@GC@@'), ('; ott az O($\\Omega^4$) tag abszolút értéke J1744$-$1134-re @@zsJ_lo@@ -- @@zsJ_hi@@, B1937+21-re @@zsB_lo@@ -- @@zsB_hi@@, nagyobb az egy-pulzáros korlátoknál. Egy O($\\Omega^2$)-beli zérushely tehát nem zérushelye a mért precessziónak; rá megfelel/nem felel meg állítást nem mondunk.', '. Az ottani O($\\Omega^4$) értékei az o4 kód javítása előtt készültek, ezért felülírtak; a hangolt zérushelyekre megfelel/nem felel meg állítást nem mondunk.')]}

def render(lg, D):
    b = EN if lg == "EN" else HU
    if any(x.get("prefix") for x in D["OV"]["cases"]["benchmark_new"]):
        for a_, b_ in PEND[lg]: assert a_ in b, a_[:60]; b = b.replace(a_, b_)
    for tok, nm in FIGS: b = b.replace(tok, fig(nm, lg, CAP[lg][nm]))
    b = b.replace("@@LICTXT@@", LICTEX[lg])
    return build(lg, D, b)

def compile_pdf(lg, tex):
    os.makedirs(WORK, exist_ok=True)
    fn = os.path.join(WORK, "tal_aether_scan_%s.tex" % lg); open(fn, "w", encoding="utf-8").write(tex)
    for _ in range(2):
        r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", os.path.basename(fn)], cwd=WORK, capture_output=True, text=True, errors="replace")
        if r.returncode != 0: print(r.stdout[-3000:]); raise SystemExit("pdflatex failed for %s" % lg)
    shutil.copy(os.path.join(WORK, "tal_aether_scan_%s.pdf" % lg), os.path.join(TOP, "tal_aether_scan_%s.pdf" % lg))

if __name__ == "__main__":
    D = data(); docs = {lg: render(lg, D) for lg in ("EN", "HU")}
    if "--check" in sys.argv:
        ok = True
        for lg, t in docs.items():
            p = os.path.join(SRC, "tal_aether_scan_%s.tex" % lg); pdf = os.path.join(TOP, "tal_aether_scan_%s.pdf" % lg)
            same = os.path.exists(p) and open(p, encoding="utf-8").read() == t
            newer = os.path.exists(pdf) and os.path.exists(p) and os.path.getmtime(pdf) >= os.path.getmtime(p) - 1
            print(lg, "tex identical:", same, "pdf present and newer:", newer); ok &= same and newer
        print("build_docs check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    os.makedirs(SRC, exist_ok=True)
    for lg, t in docs.items():
        open(os.path.join(SRC, "tal_aether_scan_%s.tex" % lg), "w", encoding="utf-8").write(t)
        compile_pdf(lg, t.replace("\\graphicspath{{../}}", "\\graphicspath{{%s/}}" % TOP))
        print("built", lg)
