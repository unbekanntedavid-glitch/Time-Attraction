#!/usr/bin/env python3
# Builds tal_offshell_action_gate_EN.tex / _HU.tex from offshell_gate_numbers.json (+ CSV) and compiles both PDFs (pdflatex, fixed timestamps).
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
# Every number in the text is read from the files written by tal_offshell_action_gate.py (or from the read-only input copies in inputs/); nothing is typed by hand.
# Usage: python3 build_docs.py            (writes .tex and .pdf)
#        python3 build_docs.py --check    (rebuilds in a temporary folder and compares the .tex and .pdf bytes)
import csv, hashlib, json, math, os, re, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
EPOCH = "1765584000"
OUTS = ["tal_offshell_action_gate_EN.tex", "tal_offshell_action_gate_HU.tex", "tal_offshell_action_gate_EN.pdf", "tal_offshell_action_gate_HU.pdf"]
AUDIT = ("A", "B", "Bp")

def load():
    J = json.load(open(os.path.join(HERE, "offshell_gate_numbers.json"), encoding="utf-8"))
    MA = json.load(open(os.path.join(HERE, "inputs", "matter_audit_r2", "matter_audit_numbers.json"), encoding="utf-8"))
    B = {r["body"]: r for r in csv.DictReader(open(os.path.join(HERE, "body_charges.csv"), encoding="utf-8"))}
    return J, MA, B

def sci(x, nd=2, hu=False):
    if x is None or x == "inf": return r"\ensuremath{\infty}"
    x = float(x)
    if x != x: return "--"
    if x == math.inf: return r"\ensuremath{\infty}"
    if x == 0: return "0"
    mant, ex = ("%.*e" % (nd - 1, x)).split("e")
    if hu: mant = mant.replace(".", "{,}")
    if int(ex) == 0: return r"\ensuremath{%s}" % mant
    return r"\ensuremath{%s\times10^{%d}}" % (mant, int(ex))
def fx(x, nd=3, hu=False):
    s = "%.*f" % (nd, float(x)); return s.replace(".", "{,}") if hu else s

NAME = {"GR": "GR", "C": "C", "F1a": "F1-a", "F1b": "F1-b", "F2s": "F2-s", "F2n": "F2-n", "F2u": "F2-u", "F2p": "F2-p", "F3g": "F3-g",
        "F6a": "F6-a", "F6b": "F6-b", "F6c": "F6-c", "F6d": "F6-d", "A": "A", "B": "B", "Bp": r"B$^\prime$"}

def V(hu, J, MA, B):
    S = lambda x, nd=2: sci(x, nd, hu); P = lambda x, nd=3: fx(x, nd, hu)
    v = {}; A = J["anchors"]; E = J["experiments"]
    lim = lambda e: abs(e["c"]) + 2 * math.hypot(e["stat"], e["syst"])
    v["AYB"] = S(A["alphaY_bench"], 4); v["A0B"] = S(A["alpha0_bench"], 4); v["A0SQ"] = S(A["alpha0_sq_bench"], 4)
    v["CAP6C"] = S(A["cap6_BD"], 4); v["CAP6F"] = S(A["cap6_TAL"], 4)
    v["WINLO"] = S(A["window"][0], 4); v["WINHI"] = S(A["window"][1], 4)
    v["CASCAP"] = S(A["cassini_cap_alphaY"], 3); v["CASOMG"] = S(A["cassini_omg_max"], 2); v["SIGG"] = S(A["sigma_gamma_MORE"], 1)
    v["RHOSAT"] = S(A["rho_sat_cgs"] * 1e3, 4)
    v["TOLRES"] = S(J["ns_tolman_max_abs_resid"], 1); v["NSR2"] = S(J["ns_vs_r2_s_lin_max_rel_diff"], 1)
    cc = J["coupled_check"]; v["RSLY"] = P(cc["SLy"]["ratio_coupled"], 8); v["RH4"] = P(cc["H4"]["ratio_coupled"], 8)
    v["SCSLY"] = P(cc["SLy"]["s_conf_coupled"], 5); v["SFSLY"] = P(cc["SLy"]["s_fluid_coupled"], 5)
    pv = J["pulsar_caps_validation"]; v["PVC"] = S(abs(pv["rel_conf"]), 1); v["PVF"] = S(abs(pv["rel_fluid"]), 1)
    sp = J["sun_polytrope"]; v["XI1"] = P(sp["xi1"], 5); v["USUN"] = S(sp["U_sun"], 4); v["OMSUN"] = P(sp["Omega_R_over_GM2"], 6)
    W = J["white_dwarfs"]
    v["WD1R"] = P(W["WD_0.41058"]["R_km"], 0); v["WD1E"] = S(W["WD_0.41058"]["Omega_over_Mc2"], 3)
    v["WD2R"] = P(W["WD_1.319"]["R_km"], 0); v["WD2E"] = S(W["WD_1.319"]["Omega_over_Mc2"], 3)
    v["WDIE"] = S(W["WD_0.1978"]["Omega_over_Mc2"], 3)
    v["WDVIR"] = S(max(abs(w["virial_resid"]) for w in W.values()), 1)
    d = J["phi_drift"]; v["YTODAY"] = P(d["y_today"], 4); v["PATHAVG"] = S(d["path_avg_cosmic"], 3); v["PHIMW"] = S(d["PhiMW_over_c2_min"], 3)
    v["H0D"] = S(d["H0d_over_c"], 3)
    R = MA["routes"]; v["BPBULK"] = S(R["Bkin_bulk_nucleons"]["aY_best"], 3); v["BPLDA"] = S(R["Bkin_lda_nucleons"]["aY_best"], 3)
    v["AMA"] = S(R["A_1loop@mZ"]["aY_best"], 3); v["BMA"] = S(R["B_1loop@mZ"]["aY_best"], 3)
    for k, nm in (("MICROSCOPE", "MIC"), ("EW_BeTi", "EWBT"), ("EW_BeAl", "EWBA"), ("LLR_W12", "LLR"), ("GALILEO_Delva", "GD"), ("CLOCK_alpha", "CLA")):
        v["L_" + nm] = S(lim(E[k]), 2)
    v["LLRDU"] = S(E["LLR_W12"]["dU"], 3); v["GWLO"] = S(E["GW170817"]["lo"], 1); v["GWHI"] = S(E["GW170817"]["hi"], 1)
    v["GWD"] = P(E["GW170817"]["d_lo_Mpc"], 0); v["ARCH"] = S(E["SEP_Archibald95"]["lim"], 2)
    v["VOISC"] = S(E["SEP_Voisin95"]["c"], 1); v["VOISH"] = S(E["SEP_Voisin95"]["half95"], 2)
    v["H0"] = P(E["PLANCK18"]["H0"], 1); v["OM"] = P(E["PLANCK18"]["Om"], 3); v["VESC"] = P(E["MW_VESC"]["v_lo90"], 0)
    for b, tag in (("lab_TiAlV", "TIV"), ("lab_PtRh", "PTR"), ("lab_Be", "BE"), ("lab_Ti", "TI"), ("lab_Al", "AL"), ("lab_Pt", "PT"), ("Earth", "EAR"),
                   ("Moon", "MOO"), ("Sun", "SUN"), ("WD_0.41058", "WD1"), ("WD_1.319", "WD2"), ("NS_SLy_1.4401", "NSS"), ("NS_H4_1.4401", "NSH")):
        r = B[b]
        for col, nm in (("selfE", "SE"), ("K_fluid_minus1", "KF"), ("K_totalstress_minus1", "KT"), ("K_conf_minus1", "KC"), ("K_fieldlevel_Bprime_minus1", "KB")):
            x = float(r[col]); v["%s_%s" % (nm, tag)] = "--" if x != x else S(x, 3)
    M = {r["action"]: r for r in J["matrix"]}
    fields = ["cap_lab", "eta_bench", "eta_bench_EW_BeTi", "eta_bench_EW_BeAl", "cap_llr", "dLLR_bench", "cap_cassini", "omg_bench", "more_lo",
              "cap_pulsar", "sep_bench", "sep_bench_min", "sep_bench_max", "s_ratio", "cap_clock", "ars_bench", "dalpha_bench", "cap_gw", "dc_bench", "cap_all"]
    for a, r in M.items():
        tag = a.upper()
        for f in fields:
            x = r.get(f); v["%s_%s" % (tag, f.upper())] = sci(x, 3, hu) if x is not None else "--"
        v[tag + "_WFL"] = P(r["window_fraction_lin"], 3); v[tag + "_WFG"] = P(r["window_fraction_log"], 3)
    v["SRF6C"] = P(M["F6c"]["s_ratio"], 3); v["SRF2N"] = P(M["F2n"]["s_ratio"], 3); v["SRF2U"] = P(M["F2u"]["s_ratio"], 3); v["SRF2P"] = P(M["F2p"]["s_ratio"], 3)
    v["MORESIG"] = P(M["F1a"]["omg_bench"] / A["sigma_gamma_MORE"], 1)
    v["GWFAC"] = P(math.log10(A["alphaY_bench"] / M["F6a"]["cap_gw"]), 1)
    v["LABFAC2N"] = P(math.log10(A["window"][0] / M["F2n"]["cap_lab"]), 1); v["LABFAC3G"] = P(math.log10(A["window"][0] / M["F3g"]["cap_lab"]), 1)
    v["LABFAC2U"] = P(math.log10(A["window"][0] / M["F2u"]["cap_lab"]), 1)
    # SEP margin of the conformal benchmark against Voisin
    v["SEPCMIN"] = S(M["C"]["sep_bench_min"], 3)
    v["VER_PASS"] = ", ".join(NAME[k] for k in J["verdict"]["pass_all_keep_difference"])
    v["VER_MICRO"] = (", ".join(NAME[k] for k in J["verdict"]["pass_all_keep_difference_with_microscopic_origin"]) or ("üres" if hu else "empty"))
    sy = [x for x in J["symbolic"].values() if isinstance(x, bool)]
    if not all(sy): raise SystemExit("a symbolic check is false")
    v["NSYM"] = str(len(sy))
    ns = list(csv.DictReader(open(os.path.join(HERE, "ns_charges.csv"), encoding="utf-8"))); v["NNS"] = str(len(ns)); v["NEOS"] = str(len(set(r["eos"] for r in ns)))
    v["TAB_CAPS"] = tab_caps(J, hu); v["TAB_PRED"] = tab_pred(J, hu); v["TAB_BODY"] = tab_body(B, hu)
    return v

def capcell(r, k, hu):
    x = r.get(k)
    if x is None: return ("nem vizsg." if hu else "not eval.") if r["action"] in AUDIT else ("nincs" if hu else "none")
    return sci(x, 2, hu)
def tab_caps(J, hu):
    out = []
    for r in J["matrix"]:
        if r["action"] == "GR": continue
        other = r.get("cap_gw") if r["action"] == "F6a" else r.get("cap_clock")
        oc = sci(other, 2, hu) + (r"\,(GW)" if r["action"] == "F6a" else "") if other is not None else (("nem vizsg." if hu else "not eval.") if r["action"] in AUDIT else ("nincs" if hu else "none"))
        cells = [NAME[r["action"]], capcell(r, "cap_lab", hu), capcell(r, "cap_llr", hu), capcell(r, "cap_cassini", hu), capcell(r, "cap_pulsar", hu), oc,
                 sci(r["cap_all"], 2, hu), fx(r["window_fraction_lin"], 3, hu), fx(r["window_fraction_log"], 3, hu)]
        out.append(" & ".join(cells) + r" \\")
    return "\n".join(out)
def pcell(r, k, hu, nd=2):
    x = r.get(k); return "--" if x is None else sci(x, nd, hu)
def tab_pred(J, hu):
    out = []
    for r in J["matrix"]:
        if r["action"] in ("GR",) + AUDIT: continue
        a = r["action"]
        if a == "F1b": oth = r"$\alpha_{\rm rs}$ " + sci(r["ars_bench"], 3, hu)
        elif a in ("F3g", "F6b"): oth = r"$k_\alpha$ " + sci(r["dalpha_bench"], 3, hu)
        elif a == "F6a": oth = r"$\delta c$ " + sci(r["dc_bench"], 3, hu)
        else: oth = "0"
        sr = "--" if r.get("s_ratio") is None else fx(r["s_ratio"], 3, hu)
        cells = [NAME[a], pcell(r, "eta_bench", hu), pcell(r, "eta_bench_EW_BeTi", hu), pcell(r, "eta_bench_EW_BeAl", hu), pcell(r, "dLLR_bench", hu),
                 pcell(r, "omg_bench", hu, 3), sr, pcell(r, "sep_bench", hu, 3), oth]
        out.append(" & ".join(cells) + r" \\")
    return "\n".join(out)
def tab_body(B, hu):
    lab = {"lab_TiAlV": ("1 kg TiAlV", "1 kg TiAlV"), "lab_PtRh": ("1 kg PtRh", "1 kg PtRh"), "lab_Be": ("1 kg Be", "1 kg Be"), "lab_Ti": ("1 kg Ti", "1 kg Ti"),
           "lab_Al": ("1 kg Al", "1 kg Al"), "lab_Pt": ("1 kg Pt", "1 kg Pt"), "Earth": ("Earth", "Föld"), "Moon": ("Moon", "Hold"), "Sun": ("Sun ($n=3$ polytrope)", "Nap ($n=3$ politróp)"),
           "WD_0.1978": ("He WD 0.1978", "He FT 0{,}1978"), "WD_0.41058": ("He WD 0.41058", "He FT 0{,}41058"), "WD_1.319": ("CO WD 1.319", "CO FT 1{,}319"),
           "NS_SLy_1.4401": ("NS SLy 1.4401", "NCS SLy 1{,}4401"), "NS_H4_1.4401": ("NS H4 1.4401", "NCS H4 1{,}4401")}
    out = []
    for b, (en, hun) in lab.items():
        r = B[b]; f = lambda c: (lambda x: "--" if x != x else sci(x, 3, hu))(float(r[c]))
        out.append(" & ".join([hun if hu else en, f("selfE"), f("K_fluid_minus1"), f("K_totalstress_minus1"), f("K_conf_minus1"), f("K_fieldlevel_Bprime_minus1")]) + r" \\")
    return "\n".join(out)

PRE = r"""\documentclass[10pt,a4paper]{article}
\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}\usepackage{lmodern}
@BABEL@
\usepackage[margin=1.9cm]{geometry}\usepackage{amsmath,amssymb}\usepackage{booktabs}\usepackage{graphicx}\usepackage{array}
\usepackage{microtype}\usepackage[hidelinks]{hyperref}\usepackage{xcolor}
\pdfinfoomitdate=1 \pdftrailerid{} \pdfsuppressptexinfo=-1
\hypersetup{pdfauthor={David Szabolcsi},pdftitle={@PDFTITLE@},pdfcreator={pdfLaTeX},pdfproducer={pdfLaTeX}}
\setlength{\parindent}{0pt}\setlength{\parskip}{4pt}\sloppy
\renewcommand{\arraystretch}{1.12}
\newcolumntype{P}[1]{>{\raggedright\arraybackslash}p{#1}}
\begin{document}
"""

EN = PRE + r"""
{\Large\bfseries A unified off-shell action gate for the TAL II-Fluid branch: one $\alpha_Y$ against laboratory, Solar-System, pulsar and clock tests}\\[3pt]
David Szabolcsi (ORCID: 0009-0005-6300-074X) \hfill 2026-12-13\\[2pt]
{\small Research computation, not peer reviewed. Nothing from this package has been uploaded or published. It builds on the separation package r2 (Zenodo 10.5281/zenodo.25159054) and on the matter-sector audit r2; the preregistered BepiColombo r2 decision rule (Zenodo 10.5281/zenodo.25157418) is not changed. Every TAL parameter is read from the r2 JSON outputs; every experimental number is taken from the published text cited in the references.}

\fbox{\begin{minipage}{0.97\linewidth}\small
\textbf{Question.} The r2 separation result $s_{\rm TAL}=s_{\rm BD}/2$ (branch II-Fluid) used the on-shell rule \textquotedblleft the scalar couples to $\varepsilon$\textquotedblright. Is there one \emph{off-shell} action that produces this source, fixes photons and clocks, and passes every present test with \emph{one} value of $\alpha_Y$ that also lies in the r2 BepiColombo (MORE) window $[@WINLO@;\,@WINHI@]$?

\textbf{Answer in brief.}
(1) The Brown off-shell perfect-fluid action $-\sqrt{-g}\,e^{-\varphi}\varepsilon(n)+J^\mu V_\mu$ (F1) has the on-shell Lagrangian $+e^{-\varphi}p$ but the scalar source $e^{-\varphi}\varepsilon$; it reproduces the r2 source exactly, and the Tolman identity gives $s_{\rm fluid}=s_{\rm BD}/2$ for every equation of state (numerically $@RSLY@$ for SLy with the coupled field equations).
(2) With Maxwell minimally coupled (conformally invariant in four dimensions) and either clock model, F1 passes laboratory WEP, lunar laser ranging, Cassini, the six-pulsar set including J0337+1715 and the clock tests at one $\alpha_Y$, over the whole r2 window (surviving fraction $@F1A_WFL@$; combined cap $\alpha_Y\le@F1A_CAP_ALL@$).
(3) Every tested variant with a \emph{local microscopic} origin fails or collapses to Brans--Dicke: rest-mass, internal-energy and photon couplings fail laboratory WEP by $@LABFAC2U@$--$@LABFAC3G@$ orders of magnitude; the vector-disformal metric (F6-a) realises F1 exactly but makes light slower than gravitational waves and fails GW170817 by $@GWFAC@$ orders of magnitude at the benchmark; two conformal scalars (F6-d) are Brans--Dicke; a pressure form factor (F6-c) passes but is a free fluid-level function.
(4) \textbf{Verdict.} Actions that pass every test class and keep the TAL--BD difference: @VER_PASS@. Of these, with a local microscopic origin: @VER_MICRO@. The II-Fluid separation is therefore an \emph{effective, fluid-level} prediction, conditional on the declared action; it is not excluded, and it is not derived from fields. This is a conditional result for the listed actions, not a general no-go.
\end{minipage}}

\section*{1. Common setup and anchors}
All actions share $S=\int d^4x\sqrt{-g}\,[R/16\pi G-(\partial\varphi)^2/(2\alpha_Y)]+S_m[\varphi,g,\ldots]$, signature $(-,+,+,+)$, $G=c=1$ in the derivations and SI units for all reported quantities. The scalar equation is $\Box\varphi=-\alpha_Y\,\sigma$ with $\sigma\equiv(-g)^{-1/2}\,\partial\mathcal L_m/\partial\varphi$, the derivative taken at fixed independent variables of the matter action. The weak-field charge of a body is $K=Q/M$ with $Q=\int\sigma\sqrt{-g}\,d^3x$ (sign fixed so that dust has $K=1$), the Damour--Esposito-Far\`ese coupling is $\alpha_0^2=\alpha_Y/4\pi$, and the sensitivity is $s=(1-K)/2$.

\begin{center}\small\begin{tabular}{P{0.55\linewidth}P{0.37\linewidth}}\toprule
quantity (source) & value \\\midrule
benchmark (r2, \texttt{meta.alphaY\_bench}) & $\alpha_Y=@AYB@$, $\alpha_0=@A0B@$ \\
6-pulsar cap, conformal = Brans--Dicke (r2) & $\alpha_Y\le@CAP6C@$ \\
6-pulsar cap, II-Fluid (r2) & $\alpha_Y\le@CAP6F@$ \\
MORE window: $3\sigma$ on $1-\gamma$ with $\sigma_\gamma=@SIGG@$ (r2) up to the II-Fluid cap & $[@WINLO@,\ @WINHI@]$ \\
Cassini: $|1-\gamma|\le@CASOMG@$ (Bertotti et al.\ 2003) & $\alpha_Y\le@CASCAP@$ for $K=1$ \\
nuclear saturation density used by F6-c & $\rho_{\rm sat}=@RHOSAT@$\,kg\,m$^{-3}$ \\
\bottomrule\end{tabular}\end{center}

Experimental limits are used as $|c|+2\sigma$ (statistical and systematic errors in quadrature): MICROSCOPE $\eta({\rm Ti,Pt})\le@L_MIC@$, Eöt-Wash $\eta({\rm Be,Ti})\le@L_EWBT@$ and $\eta({\rm Be,Al})\le@L_EWBA@$, lunar laser ranging $|\Delta(m_G/m_I)_{EM}|\le@L_LLR@$, Galileo redshift $|\alpha_{\rm rs}|\le@L_GD@$, clock comparison $|(c^2/\alpha)\,d\alpha/d\Phi|\le@L_CLA@$, GW170817 $@GWLO@\le\delta c\le@GWHI@$, J0337+1715 $|\Delta|\le@ARCH@$ (Archibald et al.\ 2018) and $\Delta=@VOISC@\pm@VOISH@$ (95\,\%, Voisin et al.\ 2020).

\section*{2. F1: Brown off-shell fluid with $e^{-\varphi}\varepsilon(n)$}
\textbf{Action.} With the densitised number current $J^\mu$ as the independent variable,
\[ S_m=\int d^4x\Big[-\sqrt{-g}\,e^{-\varphi}\varepsilon(n)+J^\mu\big(\partial_\mu\theta+\beta_A\partial_\mu\alpha^A\big)\Big],\qquad n=\frac{|J|}{\sqrt{-g}},\quad u^\mu=\frac{J^\mu}{|J|}. \]
Write $V_\mu=\partial_\mu\theta+\beta_A\partial_\mu\alpha^A$ and $\mu=d\varepsilon/dn$, $p=n\mu-\varepsilon$.

\textbf{Field equations.} Varying $\theta$ gives $\partial_\mu J^\mu=0$ (number conservation follows from the action). Varying $J^\mu$, with $\partial n/\partial J^\mu=-u_\mu/\sqrt{-g}$, gives the Clebsch relation $V_\mu=-e^{-\varphi}\mu\,u_\mu$. Varying $g_{\mu\nu}$ at fixed $J^\mu$ gives
\[ T^{\mu\nu}=e^{-\varphi}\big[(\varepsilon+p)u^\mu u^\nu+p\,g^{\mu\nu}\big]. \]
\textbf{On-shell Lagrangian versus source.} On shell $J^\mu V_\mu=\sqrt{-g}\,e^{-\varphi}\mu n$, so $\mathcal L_m/\sqrt{-g}=e^{-\varphi}(n\mu-\varepsilon)=+e^{-\varphi}p$. The scalar source is the derivative at fixed $(J^\mu,V_\mu,g_{\mu\nu})$: $\sigma=+e^{-\varphi}\varepsilon$. The rule \textquotedblleft source $=$ on-shell value of $\mathcal L_m$\textquotedblright{} therefore does not apply to F1: it holds only when the whole matter Lagrangian is multiplied by a function of $\varphi$. Multiplying the whole Brown Lagrangian by $e^{-\varphi}$ (variant F2-p) gives the source $-e^{-\varphi}p$ instead. The Schutz velocity-potential form, obtained by a Legendre transformation, gives the same source $e^{-\varphi}\varepsilon$. All these statements are checked symbolically by the script (SymPy; @NSYM@ checks, all true).

\textbf{Charges and the factor $1/2$.} For a static star the Tolman mass is $M=\int(\varepsilon+3p)\sqrt{-g}\,d^3x$, hence $K_{\rm fluid}=I_\varepsilon/M=1-3I_p/M$, while conformal coupling (source $\varepsilon-3p$) gives $K_{\rm conf}=1-6I_p/M$. With $s=(1-K)/2$ this gives $s_{\rm fluid}=s_{\rm BD}/2$ for \emph{every} equation of state at linear order. Numerically, over @NNS@ neutron-star models (@NEOS@ named EOS) the Tolman residual is at most $@TOLRES@$ and the linear sensitivities agree with r2 to $@NSR2@$; with the coupled field equations the ratio is $@RSLY@$ (SLy) and $@RH4@$ (H4). In the weak field the virial theorem $3\int p\,dV=|\Omega|$ gives $K_{\rm fluid}-1=-|\Omega|/Mc^2$ and $K_{\rm conf}-1=-2|\Omega|/Mc^2$.

\textbf{Photons.} Maxwell theory is conformally invariant in four dimensions, so light propagation on $g$ and on $e^{-2\varphi}g$ is identical, and for a source of charge $K_S$ and test bodies of charge $K_t$
\[ 1-\gamma=\frac{2\alpha_0^2K_SK_t}{1+\alpha_0^2K_SK_t}, \]
which reproduces the r2 relation for $K=1$ (checked symbolically).

\section*{3. F2: variants of the fluid coupling}
\begin{center}\small\begin{tabular}{P{0.12\linewidth}P{0.34\linewidth}P{0.20\linewidth}P{0.20\linewidth}}\toprule
variant & matter term & source $\sigma$ & $s/s_{\rm BD}$ (SLy, 1.4401\,M$_\odot$) \\\midrule
C & $\mathcal L_m[A^2g]$, $A=e^{-\varphi}$ & $e^{-\varphi}(\varepsilon-3p)$ & 1 \\
F1, F2-s & $-e^{-\varphi}\varepsilon(n)$ or $-e^{-\varphi}\varepsilon(n,s)$ & $e^{-\varphi}\varepsilon$ & 0.5 \\
F2-n & $-e^{-\varphi}mn-\varepsilon_{\rm int}$ & $e^{-\varphi}mn$ & @SRF2N@ \\
F2-u & $-mn-e^{-\varphi}\varepsilon_{\rm int}$ & $e^{-\varphi}(\varepsilon-mn)$ & @SRF2U@ \\
F2-p & $e^{-\varphi}\times$ whole Brown Lagrangian & $-e^{-\varphi}p$ & @SRF2P@ \\
\bottomrule\end{tabular}\end{center}
Brown's entropy form $\varepsilon(n,s)$ (F2-s) gives the same source as F1 for every thermodynamic state, so all its predictions coincide with F1. The rest-mass coupling (F2-n, reference mass $m=m_u$) gives charges proportional to $A\,m_u/M_{\rm atom}$, i.e.\ to the nuclear mass defect, which differs between elements at the $10^{-4}$ level (NIST atomic masses); the internal-energy coupling (F2-u) gives charges $(M_{\rm atom}-A\,m_u)/M_{\rm atom}$. Both produce laboratory WEP signals, see Section 8.

\section*{4. F3: photons}
F1 with minimal Maxwell (F1-a/F1-b) leaves light and the fine-structure constant untouched. Adding $e^{-\varphi}F_{\mu\nu}F^{\mu\nu}$ (F3-g) makes $\alpha_{\rm EM}\propto e^{\varphi}$: the electromagnetic part of nuclear binding then carries an extra composition-dependent charge, modelled with the Damour--Donoghue electromagnetic dilaton charge $Q_e$ (as in the matter audit), and atomic clocks see $(c^2/\alpha)d\alpha/d\Phi=-\alpha_0^2K_S$. The laboratory cap is $\alpha_Y\le@F3G_CAP_LAB@$, the clock cap $\alpha_Y\le@F3G_CAP_CLOCK@$; both lie far below the window.

\section*{5. F4: clocks}
The action does not by itself say which metric an atomic clock reads. Two models are evaluated. \textbf{C-a}: the clock is built from the same matter and ticks with $\omega=\omega_0e^{-\varphi}$; clock and test-body metric coincide and $\alpha_{\rm rs}=0$ (checked symbolically). \textbf{C-b} (the r2 boundary H0: couplings of non-fluid matter are not fixed by the action): the clock frequency is fixed in the metric $g$ while the Earth carries the fluid charge, giving $\alpha_{\rm rs}=-x/(1+x)$, $x=\alpha_0^2K_E^2$. At the benchmark C-b predicts $\alpha_{\rm rs}=@F1B_ARS_BENCH@$, below the Galileo limit (cap $\alpha_Y\le@F1B_CAP_CLOCK@$). The two models are thus distinguishable in principle by a redshift test at the $10^{-6}$ level.

\section*{6. F5: coarse-graining and per-body charges}
Three levels are compared: the declared fluid ($\sigma=\varepsilon$), the total stress of all non-gravitational fields ($\sigma=T_{\mu\nu}u^\mu u^\nu$; for a bound static body the virial theorem makes the non-gravitational stress integral equal to $|\Omega|/3$ independently of composition, so this level equals the fluid level), and a field-level reading in which only the kinetic pressure of nucleons is counted (route B$^\prime$ of the matter audit). The Sun is an $n=3$ polytrope ($\xi_1=@XI1@$, $|\Omega|R/GM^2=@OMSUN@$ as analytically expected, $|\Omega|/Mc^2=@USUN@$); white dwarfs are cold Newtonian Chandrasekhar models with $\mu_e=2$ (virial residual $\le@WDVIR@$; $0.41058\,M_\odot$: $R=@WD1R@$\,km, $|\Omega|/Mc^2=@WD1E@$; $1.319\,M_\odot$: $R=@WD2R@$\,km, $@WD2E@$); Earth and Moon are uniform spheres for the self-energy, with the lunar-laser-ranging difference $(U/Mc^2)_E-(U/Mc^2)_M=@LLRDU@$ of Williams et al.\ (2012); laboratory masses are 1\,kg spheres of illustrative density.

\begin{center}\footnotesize\begin{tabular}{P{0.18\linewidth}P{0.11\linewidth}P{0.13\linewidth}P{0.13\linewidth}P{0.13\linewidth}P{0.13\linewidth}}\toprule
body & $|\Omega|/Mc^2$ & $K-1$ fluid (F1) & $K-1$ total stress & $K-1$ conformal & $K-1$ field level (B$^\prime$) \\\midrule
@TAB_BODY@
\bottomrule\end{tabular}\end{center}
At the fluid and total-stress level, laboratory bodies differ only by gravitational self-energy ($\sim10^{-26}$); at the field level the kinetic nucleon pressure gives $K-1\approx@KB_TIV@$ (TiAlV) versus $@KB_PTR@$ (PtRh), which is why B$^\prime$ is excluded (matter audit r2: $\alpha_Y\le@BPBULK@$ bulk Fermi gas, $\le@BPLDA@$ local-density model).

\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{fig4_body_charges_EN.png}
\caption{Per-body charge deviation $|K-1|$ at the three coarse-graining levels.}\end{figure}

\section*{7. F6: structured candidates}
\textbf{F6-a, vector-disformal metric.} Matter couples to $\tilde g_{\mu\nu}=g_{\mu\nu}+(1-e^{-2\varphi})u_\mu u_\nu$. Then $\det\tilde g=e^{-2\varphi}\det g$ and $\tilde n=n$, so $-\sqrt{-\tilde g}\,\varepsilon(\tilde n)=-e^{-\varphi}\sqrt{-g}\,\varepsilon(n)$: exactly the II-Fluid action, with linear coupling $\varphi\,T_{\mu\nu}u^\mu u^\nu$ (checked symbolically). It is a local universal metric, but light on $\tilde g$ moves with $c_{\rm EM}=e^{-\varphi}$ in the $u$ frame, while gravitational waves follow $g$. With the cosmological drift of $\varphi$ (matter-era attractor $d\varphi/d\ln a=\alpha_Y/4\pi$, today $@YTODAY@\,\alpha_Y/4\pi$; Planck 2018 $H_0=@H0@$\,km\,s$^{-1}$\,Mpc$^{-1}$, $\Omega_m=@OM@$) the path average over the GW170817 lower distance $@GWD@$\,Mpc is $@PATHAVG@\,\alpha_Y/4\pi$, giving $\delta c=@F6A_DC_BENCH@$ at the benchmark and the cap $\alpha_Y\le@F6A_CAP_GW@$. This estimate depends on the initial condition of $\varphi$; an extra mechanism that freezes $\varphi$ cosmologically would change it. \textbf{F6-b}: the same metric with photons on $g$ restores $c_{\rm EM}=c$, but then the electromagnetic binding energy is exempt from the coupling, giving the same laboratory charges as F3-g and a varying effective $\alpha$; excluded. \textbf{F6-c, pressure form factor}: source $\varepsilon-3p\,(1-F(n))$ with $F=0$ below and $F=1$ above a threshold $\rho_{\rm th}$; weak-field bodies behave conformally, neutron-star cores like the fluid. For $\rho_{\rm th}=2\rho_{\rm sat}$, $s/s_{\rm BD}=@SRF6C@$ and the pulsar cap is $@F6C_CAP_PULSAR@$; the ratio runs from 0.5 to 1 with the free threshold (Fig.~\ref{fig:ff}), so F6-c has no fixed prediction. \textbf{F6-d, two conformal scalars}: both sources are proportional to the trace, so the result is Brans--Dicke ($s/s_{\rm BD}=1$).

\begin{figure}[htbp]\centering\includegraphics[width=0.78\linewidth]{fig5_formfactor_EN.png}
\caption{\label{fig:ff}F6-c: the neutron-star charge ratio depends on the free threshold density (SLy and T1 nearly coincide).}\end{figure}

\section*{8. Simultaneous predictions with one $\alpha_Y$}
For every action the same charge model feeds every test: laboratory WEP $\eta(A,B)=\alpha_0^2K_E(K_A-K_B)$; LLR $\Delta(m_G/m_I)_{EM}=\alpha_0^2K_S(K_E-K_M)$; Cassini and MORE through $1-\gamma$ above (MORE-detectable if $\alpha_Y\ge@WINLO@/|K_SK_E|$); pulsars with the r2 method (six systems, rule $\Delta\chi^2=2.71$, EOS-robust maximum over SLy, APR4, T1, T2, MPA1, H4), now including white-dwarf self-gravity charges; SEP for J0337+1715 $\Delta=uK_o(K_p-K_i)/(1+uK_oK_i)$, $u=\alpha_Y/4\pi$; clocks as in Section 5. Validation: in r2 mode the script reproduces the r2 caps to $@PVC@$ (conformal) and $@PVF@$ (II-Fluid).

\begin{center}\footnotesize\setlength{\tabcolsep}{3pt}\begin{tabular}{lllllllll}\toprule
action & lab WEP & LLR & Cassini & 6 pulsars & clock / GW & combined & window (lin) & window (log) \\\midrule
@TAB_CAPS@
\bottomrule\end{tabular}\end{center}
{\small Table 1. Upper bounds on $\alpha_Y$ per test (\textquotedblleft none\textquotedblright: the action produces no signal in that test; \textquotedblleft not eval.\textquotedblright: not evaluated in the matter audit). The window columns give the surviving fraction of the r2 MORE window, linear and logarithmic in $\alpha_Y$.}

\begin{center}\footnotesize\setlength{\tabcolsep}{3pt}\begin{tabular}{lllllllll}\toprule
action & $\eta$(Ti,Pt) & $\eta$(Be,Ti) & $\eta$(Be,Al) & $\Delta_{\rm LLR}$ & $1-\gamma$ & $s/s_{\rm BD}$ & $\Delta_{\rm J0337}$ (SLy) & clock / light \\\midrule
@TAB_PRED@
\bottomrule\end{tabular}\end{center}
{\small Table 2. Predictions at the benchmark $\alpha_Y=@AYB@$. $k_\alpha=(c^2/\alpha)d\alpha/d\Phi$, $\delta c=(v_{\rm GW}-v_{\rm EM})/v_{\rm EM}$.}

\textbf{Reading.} At the benchmark F1 predicts $1-\gamma=@F1A_OMG_BENCH@$, i.e.\ $@MORESIG@\,\sigma_\gamma$ for MORE, a J0337 SEP signal $\Delta=@F1A_SEP_BENCH@$ (EOS range $@F1A_SEP_BENCH_MIN@$ to $@F1A_SEP_BENCH_MAX@$), laboratory $\eta\sim10^{-32}$ and $\Delta_{\rm LLR}=@F1A_DLLR_BENCH@$. The conformal model at the same $\alpha_Y$ sits at its own pulsar cap ($\Delta$ down to $@SEPCMIN@$, at the edge of the Voisin interval), which is why only about a third of the window survives for C. F2-p passes every test trivially because weak-field bodies carry almost no charge, but MORE would need $\alpha_Y\ge@F2P_MORE_LO@$, so it cannot carry the r2 window.

\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{fig1_consistency_matrix_EN.png}
\caption{Consistency matrix at the r2 benchmark (one $\alpha_Y$ for every test).}\end{figure}
\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{fig2_alphaY_caps_EN.png}
\caption{Allowed $\alpha_Y$ per action against the r2 MORE window.}\end{figure}
\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{fig3_pulsar_sep_EN.png}
\caption{Left: neutron-star charge ratio. Right: J0337+1715 SEP parameter at the benchmark (bar: range over six EOS; circle: SLy) with the published 95\,\% limits.}\end{figure}

\section*{9. Verdict}
\textbf{Blunt statement.} At the level of a declared off-shell macroscopic action the II-Fluid branch is consistent: F1 (Brown fluid, minimal Maxwell, clock C-a or C-b) passes every present test with one $\alpha_Y$ over the whole r2 window and keeps $s_{\rm TAL}=s_{\rm BD}/2$. No tested action with a local microscopic origin does the same: A, B, B$^\prime$, F2-n, F2-u, F3-g and F6-b fail laboratory WEP; C and F6-d are Brans--Dicke; F6-a reproduces F1 exactly but fails the light-speed test unless the cosmological evolution of $\varphi$ is suppressed; F6-c is a free fluid-level function. The TAL--BD separation is therefore an effective, phenomenological prediction of the declared fluid action, conditional on that action. It is not a consequence of a known field theory, and this note does not exclude other actions outside the tested list.

\section*{10. What would reopen the gate}
\begin{enumerate}\itemsep1pt
\item A microscopic definition of the frame $u^\mu$ for all matter and radiation that keeps $c_{\rm GW}=c_{\rm EM}$ (for F6-a: a mechanism that freezes the cosmological drift of $\varphi$, or a derivation that photons and gravitons share $\tilde g$).
\item A local field action whose scalar source is $T_{\mu\nu}u^\mu u^\nu$ for every field, including electromagnetic binding energy and radiation, without composition-dependent laboratory charges.
\item A derivation of the clock sector (C-a or C-b) from the same action; a redshift test at the $10^{-6}$ level would then discriminate the two.
\item A consistent treatment of radiation and photon gases in the source (thermal and degenerate matter at high temperature).
\item A preferred-frame analysis ($\alpha_1$, $\alpha_2$) for every variant that needs a vector field, against the published PPN limits.
\item A pulsar or Solar-System result that measures $s/s_{\rm BD}\neq1$ directly (for example a MORE detection of $1-\gamma$ together with a J0337 SEP measurement at the predicted ratio).
\end{enumerate}

\section*{11. Limitations}
Laboratory densities are illustrative; Earth and Moon are uniform spheres for the self-energy (the lunar-laser-ranging test uses the published difference); the Sun is an $n=3$ polytrope; white dwarfs are cold Newtonian models; F2-n uses $m=m_u$; the F6-a light-speed bound depends on the initial condition and history of $\varphi$; preferred-frame effects of vector variants are not quantified; the J0337 inputs are the r2 values (Voisin et al.\ 2020; newer 95\,\% limits of Voisin et al.\ 2024 are quoted in r2 and not used here); charges are linear in $\alpha_0$ (coupled check above). The space clock mission ACES is not used because no published result was verified for this note.

\section*{12. Reproducibility}
\texttt{python3 tal\_offshell\_action\_gate.py} writes every number, table and figure; \texttt{-{}-check} recomputes in a temporary folder and compares byte for byte, \texttt{-{}-check-tol} compares numbers with relative tolerance $10^{-9}$ (NaN-safe, unit-tested). \texttt{build\_docs.py} and \texttt{build\_texts.py} rebuild this document and the texts with fixed timestamps (each with \texttt{-{}-check}).

\section*{References}
{\footnotesize
Abbott B.\,P.\ et al.\ 2017, ApJL 848, L13 (arXiv:1710.05834); PRL 119, 161101 (arXiv:1710.05832) \textbullet{}
Archibald A.\,M.\ et al.\ 2018, Nature 559, 73 (arXiv:1807.02059) \textbullet{}
Bekenstein J.\,D.\ 1993, PRD 48, 3641 \textbullet{}
Bertotti B., Iess L., Tortora P.\ 2003, Nature 425, 374 \textbullet{}
Brown J.\,D.\ 1993, CQG 10, 1579 \textbullet{}
Chandrasekhar S.\ 1939, An Introduction to the Study of Stellar Structure (Univ.\ Chicago Press) \textbullet{}
Damour T., Donoghue J.\,F.\ 2010, PRD 82, 084033 \textbullet{}
Damour T., Esposito-Far\`ese G.\ 1992, CQG 9, 2093; 1996, PRD 54, 1474 \textbullet{}
De Marchi F., Cascioli G.\ 2020, CQG 37, 095007 \textbullet{}
Delva P.\ et al.\ 2018, PRL 121, 231101 (arXiv:1812.03711) \textbullet{}
Hebeler K.\ et al.\ 2013, ApJ 773, 11 \textbullet{}
Herrmann S.\ et al.\ 2018, PRL 121, 231102 (arXiv:1812.09161) \textbullet{}
Jacobson T., Mattingly D.\ 2001, PRD 64, 024028 \textbullet{}
Lange R.\ et al.\ 2021, PRL 126, 011102 (arXiv:2010.06620) \textbullet{}
NIST, Atomic Weights and Isotopic Compositions (retrieved 2026-12-13) \textbullet{}
Piffl T.\ et al.\ 2014, A\&A 562, A91 (arXiv:1309.4293) \textbullet{}
Planck Collaboration 2020, A\&A 641, A6 (arXiv:1807.06209) \textbullet{}
Read J.\,S.\ et al.\ 2009, PRD 79, 124032 \textbullet{}
Schlamminger S.\ et al.\ 2008, PRL 100, 041101 (arXiv:0712.0607) \textbullet{}
Schutz B.\,F.\ 1970, PRD 2, 2762 \textbullet{}
Tolman R.\,C.\ 1930, Phys.\ Rev.\ 35, 875 \textbullet{}
Touboul P.\ et al.\ 2022, PRL 129, 121102 (arXiv:2209.15487) \textbullet{}
Voisin G.\ et al.\ 2020, A\&A 638, A24 (arXiv:2005.01388) \textbullet{}
Wagner T.\,A.\ et al.\ 2012, CQG 29, 184002 (arXiv:1207.2442) \textbullet{}
Will C.\,M.\ 2014, Living Rev.\ Relativ.\ 17, 4 \textbullet{}
Williams J.\,G., Turyshev S.\,G., Boggs D.\,H.\ 2012, CQG 29, 184004 (arXiv:1203.2150) \textbullet{}
TAL separation package r2: Zenodo 10.5281/zenodo.25159054; BepiColombo r2 preregistration: Zenodo 10.5281/zenodo.25157418.}

\medskip{\footnotesize Code and data: \texttt{tal\_offshell\_action\_gate.py}, \texttt{gate\_figures.py}, \texttt{build\_docs.py}, \texttt{build\_texts.py}. \copyright{} 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) \textperiodcentered{} License: CC BY-NC 4.0 International --- Commercial use only with the author\textquotesingle{}s permission.}
\end{document}
"""

HU = PRE + r"""
{\Large\bfseries Egységes off-shell hatáskapu a TAL II-Fluid ágához: egyetlen $\alpha_Y$ a laboratóriumi, Naprendszer-, pulzár- és óratesztekkel szemben}\\[3pt]
Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) \hfill 2026-12-13\\[2pt]
{\small Kutatási számítás, nem lektorált. A csomagból semmi nincs feltöltve vagy közzétéve. A szétválasztási csomag r2-re (Zenodo 10.5281/zenodo.25159054) és az anyagszektor-audit r2-re épül; az előzetesen regisztrált BepiColombo r2 döntési szabály (Zenodo 10.5281/zenodo.25157418) nem változik. Minden TAL-paraméter az r2 JSON-kimeneteiből van beolvasva; minden kísérleti szám a hivatkozott publikált szövegből származik.}

\fbox{\begin{minipage}{0.97\linewidth}\small
\textbf{Kérdés.} Az r2 szétválasztási eredmény, $s_{\rm TAL}=s_{\rm BD}/2$ (II-Fluid ág), azt az on-shell szabályt használta, hogy \glqq a skalár $\varepsilon$-hoz csatol\grqq. Létezik-e egyetlen \emph{off-shell} hatás, amely ezt a forrást adja, rögzíti a fotonokat és az órákat, és minden mai teszten \emph{egyetlen} $\alpha_Y$-nal átmegy úgy, hogy ez az érték az r2 BepiColombo (MORE) ablakba is esik: $[@WINLO@;\,@WINHI@]$?

\textbf{Röviden.}
(1) A Brown-féle off-shell tökéletes folyadék hatása, $-\sqrt{-g}\,e^{-\varphi}\varepsilon(n)+J^\mu V_\mu$ (F1), on-shell Lagrange-sűrűsége $+e^{-\varphi}p$, skalárforrása viszont $e^{-\varphi}\varepsilon$; pontosan visszaadja az r2 forrást, és a Tolman-azonosság minden állapotegyenletre $s_{\rm fluid}=s_{\rm BD}/2$-t ad (csatolt téregyenletekkel SLy-ra számszerűen $@RSLY@$).
(2) Minimálisan csatolt Maxwell-térrel (négy dimenzióban konform invariáns) és bármelyik óramodellel F1 egyetlen $\alpha_Y$ mellett átmegy a laboratóriumi WEP-, a holdlézeres, a Cassini-, a hatpulzáros (J0337+1715-tel együtt) és az órateszteken, az r2 ablak egészén (megmaradó hányad $@F1A_WFL@$; együttes korlát $\alpha_Y\le@F1A_CAP_ALL@$).
(3) Minden vizsgált, \emph{lokális mikroszkopikus} eredetű változat elbukik vagy Brans--Dicke-re esik vissza: a nyugalmitömeg-, belsőenergia- és fotoncsatolás $@LABFAC2U@$--$@LABFAC3G@$ nagyságrenddel bukik a laboratóriumi WEP-en; a vektor-diszform metrika (F6-a) pontosan megvalósítja F1-et, de a fényt lassabbá teszi a gravitációs hullámoknál, és a referenciapontban $@GWFAC@$ nagyságrenddel bukik a GW170817-en; két konform skalár (F6-d) Brans--Dicke; egy nyomásfüggő formafaktor (F6-c) átmegy, de szabad, folyadékszintű függvény.
(4) \textbf{Ítélet.} Minden tesztosztályon átmenő és a TAL--BD különbséget megtartó hatások: @VER_PASS@. Ezek közül lokális mikroszkopikus eredetű: @VER_MICRO@. A II-Fluid szétválasztás tehát \emph{effektív, folyadékszintű} jóslat, a deklarált hatástól feltételesen függ; nincs kizárva, de nem mezőkből levezetett. Ez a felsorolt hatásokra vonatkozó feltételes eredmény, nem általános tiltó tétel.
\end{minipage}}

\section*{1. Közös keret és rögzített értékek}
Minden hatás közös része $S=\int d^4x\sqrt{-g}\,[R/16\pi G-(\partial\varphi)^2/(2\alpha_Y)]+S_m[\varphi,g,\ldots]$, szignatúra $(-,+,+,+)$, a levezetésekben $G=c=1$, minden közölt mennyiség SI-egységben. A skalár egyenlete $\Box\varphi=-\alpha_Y\,\sigma$, ahol $\sigma\equiv(-g)^{-1/2}\,\partial\mathcal L_m/\partial\varphi$, a deriválás az anyaghatás független változóinak rögzítése mellett. Egy test gyengetér-töltése $K=Q/M$, $Q=\int\sigma\sqrt{-g}\,d^3x$ (az előjel úgy rögzített, hogy a pornak $K=1$), a Damour--Esposito-Far\`ese-csatolás $\alpha_0^2=\alpha_Y/4\pi$, az érzékenység $s=(1-K)/2$.

\begin{center}\small\begin{tabular}{P{0.55\linewidth}P{0.37\linewidth}}\toprule
mennyiség (forrás) & érték \\\midrule
referenciapont (r2, \texttt{meta.alphaY\_bench}) & $\alpha_Y=@AYB@$, $\alpha_0=@A0B@$ \\
6-pulzáros korlát, konform = Brans--Dicke (r2) & $\alpha_Y\le@CAP6C@$ \\
6-pulzáros korlát, II-Fluid (r2) & $\alpha_Y\le@CAP6F@$ \\
MORE-ablak: $3\sigma$ az $1-\gamma$-ra, $\sigma_\gamma=@SIGG@$ (r2), a II-Fluid korlátig & $[@WINLO@;\ @WINHI@]$ \\
Cassini: $|1-\gamma|\le@CASOMG@$ (Bertotti és mtsai 2003) & $\alpha_Y\le@CASCAP@$, ha $K=1$ \\
az F6-c által használt magtelítési sűrűség & $\rho_{\rm sat}=@RHOSAT@$\,kg\,m$^{-3}$ \\
\bottomrule\end{tabular}\end{center}

A kísérleti korlátok $|c|+2\sigma$ alakban szerepelnek (statisztikus és szisztematikus hiba négyzetesen összegezve): MICROSCOPE $\eta({\rm Ti,Pt})\le@L_MIC@$, Eöt-Wash $\eta({\rm Be,Ti})\le@L_EWBT@$ és $\eta({\rm Be,Al})\le@L_EWBA@$, holdlézeres távmérés $|\Delta(m_G/m_I)_{EM}|\le@L_LLR@$, Galileo-vöröseltolódás $|\alpha_{\rm rs}|\le@L_GD@$, óra-összehasonlítás $|(c^2/\alpha)\,d\alpha/d\Phi|\le@L_CLA@$, GW170817 $@GWLO@\le\delta c\le@GWHI@$, J0337+1715 $|\Delta|\le@ARCH@$ (Archibald és mtsai 2018) és $\Delta=@VOISC@\pm@VOISH@$ (95\,\%, Voisin és mtsai 2020).

\section*{2. F1: Brown-féle off-shell folyadék $e^{-\varphi}\varepsilon(n)$-nel}
\textbf{Hatás.} A sűrűsített részecskeszám-áram, $J^\mu$, a független változó:
\[ S_m=\int d^4x\Big[-\sqrt{-g}\,e^{-\varphi}\varepsilon(n)+J^\mu\big(\partial_\mu\theta+\beta_A\partial_\mu\alpha^A\big)\Big],\qquad n=\frac{|J|}{\sqrt{-g}},\quad u^\mu=\frac{J^\mu}{|J|}. \]
Jelölés: $V_\mu=\partial_\mu\theta+\beta_A\partial_\mu\alpha^A$, $\mu=d\varepsilon/dn$, $p=n\mu-\varepsilon$.

\textbf{Téregyenletek.} A $\theta$ szerinti variáció $\partial_\mu J^\mu=0$-t ad (a részecskeszám megmaradása a hatásból következik). A $J^\mu$ szerinti variáció, $\partial n/\partial J^\mu=-u_\mu/\sqrt{-g}$ mellett, a Clebsch-relációt adja: $V_\mu=-e^{-\varphi}\mu\,u_\mu$. A $g_{\mu\nu}$ szerinti variáció rögzített $J^\mu$ mellett:
\[ T^{\mu\nu}=e^{-\varphi}\big[(\varepsilon+p)u^\mu u^\nu+p\,g^{\mu\nu}\big]. \]
\textbf{On-shell Lagrange-sűrűség kontra forrás.} On-shell $J^\mu V_\mu=\sqrt{-g}\,e^{-\varphi}\mu n$, így $\mathcal L_m/\sqrt{-g}=e^{-\varphi}(n\mu-\varepsilon)=+e^{-\varphi}p$. A skalárforrás a rögzített $(J^\mu,V_\mu,g_{\mu\nu})$ melletti derivált: $\sigma=+e^{-\varphi}\varepsilon$. A \glqq forrás $=$ az $\mathcal L_m$ on-shell értéke\grqq{} szabály tehát F1-re nem érvényes: csak akkor áll, ha az egész anyagi Lagrange-sűrűséget szorozzuk egy $\varphi$-függvénnyel. Ha az egész Brown-Lagrange-sűrűséget szorozzuk $e^{-\varphi}$-vel (F2-p változat), a forrás $-e^{-\varphi}p$. A Legendre-transzformációval kapott Schutz-féle sebességpotenciál-alak ugyanazt az $e^{-\varphi}\varepsilon$ forrást adja. Mindezt a szkript szimbolikusan ellenőrzi (SymPy; @NSYM@ ellenőrzés, mind igaz).

\textbf{Töltések és az $1/2$-es faktor.} Sztatikus csillagra a Tolman-tömeg $M=\int(\varepsilon+3p)\sqrt{-g}\,d^3x$, ezért $K_{\rm fluid}=I_\varepsilon/M=1-3I_p/M$, a konform csatolás (forrás $\varepsilon-3p$) pedig $K_{\rm conf}=1-6I_p/M$-et ad. $s=(1-K)/2$-vel ebből lineáris rendben \emph{minden} állapotegyenletre $s_{\rm fluid}=s_{\rm BD}/2$. Számszerűen @NNS@ neutroncsillag-modellen (@NEOS@ nevesített EOS) a Tolman-maradék legfeljebb $@TOLRES@$, a lineáris érzékenységek $@NSR2@$-on belül egyeznek az r2-vel; csatolt téregyenletekkel az arány $@RSLY@$ (SLy) és $@RH4@$ (H4). Gyenge térben a viriáltétel, $3\int p\,dV=|\Omega|$, adja: $K_{\rm fluid}-1=-|\Omega|/Mc^2$ és $K_{\rm conf}-1=-2|\Omega|/Mc^2$.

\textbf{Fotonok.} A Maxwell-elmélet négy dimenzióban konform invariáns, így a fény terjedése $g$-n és $e^{-2\varphi}g$-n azonos, és $K_S$ töltésű forrás, valamint $K_t$ töltésű próbatestek esetén
\[ 1-\gamma=\frac{2\alpha_0^2K_SK_t}{1+\alpha_0^2K_SK_t}, \]
ami $K=1$-re visszaadja az r2 relációt (szimbolikusan ellenőrizve).

\section*{3. F2: a folyadékcsatolás változatai}
\begin{center}\small\begin{tabular}{P{0.12\linewidth}P{0.34\linewidth}P{0.20\linewidth}P{0.20\linewidth}}\toprule
változat & anyagi tag & forrás $\sigma$ & $s/s_{\rm BD}$ (SLy, 1{,}4401\,M$_\odot$) \\\midrule
C & $\mathcal L_m[A^2g]$, $A=e^{-\varphi}$ & $e^{-\varphi}(\varepsilon-3p)$ & 1 \\
F1, F2-s & $-e^{-\varphi}\varepsilon(n)$ vagy $-e^{-\varphi}\varepsilon(n,s)$ & $e^{-\varphi}\varepsilon$ & 0{,}5 \\
F2-n & $-e^{-\varphi}mn-\varepsilon_{\rm int}$ & $e^{-\varphi}mn$ & @SRF2N@ \\
F2-u & $-mn-e^{-\varphi}\varepsilon_{\rm int}$ & $e^{-\varphi}(\varepsilon-mn)$ & @SRF2U@ \\
F2-p & $e^{-\varphi}\times$ a Brown-Lagrange-sűrűség egésze & $-e^{-\varphi}p$ & @SRF2P@ \\
\bottomrule\end{tabular}\end{center}
Brown entrópiás alakja, $\varepsilon(n,s)$ (F2-s), minden termodinamikai állapotban ugyanazt a forrást adja, mint F1, így minden jóslata egybeesik F1-ével. A nyugalmitömeg-csatolás (F2-n, referenciatömeg $m=m_u$) $A\,m_u/M_{\rm atom}$-mal arányos töltést ad, vagyis a magtömeghiánytól függ, ami elemenként $10^{-4}$ szinten különbözik (NIST atomtömegek); a belsőenergia-csatolás (F2-u) töltése $(M_{\rm atom}-A\,m_u)/M_{\rm atom}$. Mindkettő laboratóriumi WEP-jelet ad, lásd a 8. szakaszt.

\section*{4. F3: fotonok}
A minimális Maxwell-taggal (F1-a/F1-b) a fény és a finomszerkezeti állandó változatlan. Ha $e^{-\varphi}F_{\mu\nu}F^{\mu\nu}$-t adunk hozzá (F3-g), $\alpha_{\rm EM}\propto e^{\varphi}$: ekkor a magkötés elektromágneses része többlet, összetételfüggő töltést hordoz, amit a Damour--Donoghue-féle elektromágneses dilatontöltéssel, $Q_e$-vel modellezünk (mint az anyagszektor-auditban), az atomórák pedig $(c^2/\alpha)d\alpha/d\Phi=-\alpha_0^2K_S$-t látnak. A laboratóriumi korlát $\alpha_Y\le@F3G_CAP_LAB@$, az órakorlát $\alpha_Y\le@F3G_CAP_CLOCK@$; mindkettő messze az ablak alatt van.

\section*{5. F4: órák}
A hatás önmagában nem mondja meg, melyik metrikát olvassa egy atomóra. Két modellt értékelünk. \textbf{C-a}: az óra ugyanabból az anyagból épül, és $\omega=\omega_0e^{-\varphi}$-vel jár; az óra és a próbatest metrikája egybeesik, $\alpha_{\rm rs}=0$ (szimbolikusan ellenőrizve). \textbf{C-b} (az r2 H0 határfeltétele: a nem folyadék anyag csatolását a hatás nem rögzíti): az óra frekvenciája a $g$ metrikában rögzített, a Föld viszont a folyadéktöltést hordozza, így $\alpha_{\rm rs}=-x/(1+x)$, $x=\alpha_0^2K_E^2$. A referenciapontban C-b jóslata $\alpha_{\rm rs}=@F1B_ARS_BENCH@$, a Galileo-korlát alatt (korlát $\alpha_Y\le@F1B_CAP_CLOCK@$). A két modell elvben $10^{-6}$ szintű vöröseltolódás-teszttel megkülönböztethető.

\section*{6. F5: durvaszemcsézés és égitestenkénti töltések}
Három szintet hasonlítunk össze: a deklarált folyadékot ($\sigma=\varepsilon$), az összes nem gravitációs mező összfeszültségét ($\sigma=T_{\mu\nu}u^\mu u^\nu$; kötött, sztatikus testre a viriáltétel miatt a nem gravitációs feszültségintegrál összetételtől függetlenül $|\Omega|/3$, így ez a folyadékszinttel egyezik), valamint egy mezőszintű olvasatot, amelyben csak a nukleonok kinetikus nyomása számít (az anyagszektor-audit B$^\prime$ útja). A Nap $n=3$ politróp ($\xi_1=@XI1@$, $|\Omega|R/GM^2=@OMSUN@$, ahogy analitikusan várható, $|\Omega|/Mc^2=@USUN@$); a fehér törpék (FT) hideg, newtoni Chandrasekhar-modellek $\mu_e=2$-vel (viriálmaradék $\le@WDVIR@$; $0{,}41058\,M_\odot$: $R=@WD1R@$\,km, $|\Omega|/Mc^2=@WD1E@$; $1{,}319\,M_\odot$: $R=@WD2R@$\,km, $@WD2E@$); a Föld és a Hold sajátenergiája homogén gömbként számolva, a holdlézeres teszthez Williams és mtsai (2012) különbségével: $(U/Mc^2)_E-(U/Mc^2)_M=@LLRDU@$; a laboratóriumi tömegek 1\,kg-os, szemléltető sűrűségű gömbök.

\begin{center}\footnotesize\begin{tabular}{P{0.18\linewidth}P{0.11\linewidth}P{0.13\linewidth}P{0.13\linewidth}P{0.13\linewidth}P{0.13\linewidth}}\toprule
test & $|\Omega|/Mc^2$ & $K-1$ folyadék (F1) & $K-1$ összfeszültség & $K-1$ konform & $K-1$ mezőszint (B$^\prime$) \\\midrule
@TAB_BODY@
\bottomrule\end{tabular}\end{center}
Folyadék- és összfeszültség-szinten a laboratóriumi testek csak gravitációs sajátenergiában különböznek ($\sim10^{-26}$); mezőszinten a nukleonok kinetikus nyomása $K-1\approx@KB_TIV@$ (TiAlV) és $@KB_PTR@$ (PtRh) értéket ad, ezért zárja ki a B$^\prime$-t a WEP (anyagszektor-audit r2: $\alpha_Y\le@BPBULK@$ tömbi Fermi-gáz, $\le@BPLDA@$ lokálissűrűség-modell).

\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{fig4_body_charges_HU.png}
\caption{Égitestenkénti töltéseltérés, $|K-1|$, a három durvaszemcsézési szinten.}\end{figure}

\section*{7. F6: strukturált jelöltek}
\textbf{F6-a, vektor-diszform metrika.} Az anyag a $\tilde g_{\mu\nu}=g_{\mu\nu}+(1-e^{-2\varphi})u_\mu u_\nu$ metrikához csatol. Ekkor $\det\tilde g=e^{-2\varphi}\det g$ és $\tilde n=n$, így $-\sqrt{-\tilde g}\,\varepsilon(\tilde n)=-e^{-\varphi}\sqrt{-g}\,\varepsilon(n)$: pontosan a II-Fluid hatás, lineáris csatolása $\varphi\,T_{\mu\nu}u^\mu u^\nu$ (szimbolikusan ellenőrizve). Lokális, univerzális metrika, de a $\tilde g$-n terjedő fény sebessége az $u$ rendszerben $c_{\rm EM}=e^{-\varphi}$, míg a gravitációs hullámok $g$-t követik. A $\varphi$ kozmológiai sodródásával (anyagkorszaki attraktor $d\varphi/d\ln a=\alpha_Y/4\pi$, ma $@YTODAY@\,\alpha_Y/4\pi$; Planck 2018 $H_0=@H0@$\,km\,s$^{-1}$\,Mpc$^{-1}$, $\Omega_m=@OM@$) a GW170817 alsó távolságára ($@GWD@$\,Mpc) vett útátlag $@PATHAVG@\,\alpha_Y/4\pi$, ami a referenciapontban $\delta c=@F6A_DC_BENCH@$ értéket és $\alpha_Y\le@F6A_CAP_GW@$ korlátot ad. A becslés függ $\varphi$ kezdőfeltételétől; egy $\varphi$-t kozmológiailag befagyasztó többletmechanizmus megváltoztatná. \textbf{F6-b}: ugyanez a metrika $g$-n terjedő fotonokkal visszaadja a $c_{\rm EM}=c$-t, de ekkor az elektromágneses kötési energia kimarad a csatolásból, ami az F3-g-vel azonos laboratóriumi töltéseket és változó effektív $\alpha$-t ad; kizárt. \textbf{F6-c, nyomásfüggő formafaktor}: forrás $\varepsilon-3p\,(1-F(n))$, $F=0$ egy $\rho_{\rm th}$ küszöb alatt és $F=1$ fölötte; a gyengetéri testek konform módon viselkednek, a neutroncsillag-magok folyadékként. $\rho_{\rm th}=2\rho_{\rm sat}$-ra $s/s_{\rm BD}=@SRF6C@$, a pulzárkorlát $@F6C_CAP_PULSAR@$; az arány a szabad küszöbbel 0{,}5 és 1 között fut (\ref{fig:ff}.~ábra), így F6-c-nek nincs rögzített jóslata. \textbf{F6-d, két konform skalár}: mindkét forrás a nyommal arányos, így az eredmény Brans--Dicke ($s/s_{\rm BD}=1$).

\begin{figure}[htbp]\centering\includegraphics[width=0.78\linewidth]{fig5_formfactor_HU.png}
\caption{\label{fig:ff}F6-c: a neutroncsillag-töltésarány a szabad küszöbsűrűségtől függ (az SLy és a T1 görbéje szinte egybeesik).}\end{figure}

\section*{8. Egyidejű jóslatok egyetlen $\alpha_Y$-nal}
Minden hatásnál ugyanaz a töltésmodell táplál minden tesztet: laboratóriumi WEP $\eta(A,B)=\alpha_0^2K_E(K_A-K_B)$; holdlézeres távmérés $\Delta(m_G/m_I)_{EM}=\alpha_0^2K_S(K_E-K_M)$; Cassini és MORE a fenti $1-\gamma$-n keresztül (MORE-ral kimutatható, ha $\alpha_Y\ge@WINLO@/|K_SK_E|$); pulzárok az r2 módszerével (hat rendszer, $\Delta\chi^2=2{,}71$ szabály, EOS-robusztus maximum az SLy, APR4, T1, T2, MPA1, H4 felett), most a fehér törpék saját gravitációs töltésével együtt; J0337+1715 SEP $\Delta=uK_o(K_p-K_i)/(1+uK_oK_i)$, $u=\alpha_Y/4\pi$; órák az 5. szakasz szerint. Validálás: r2 módban a szkript az r2 korlátokat $@PVC@$ (konform) és $@PVF@$ (II-Fluid) relatív eltéréssel adja vissza.

\begin{center}\footnotesize\setlength{\tabcolsep}{3pt}\begin{tabular}{lllllllll}\toprule
hatás & labor WEP & LLR & Cassini & 6 pulzár & óra / GW & együttes & ablak (lin) & ablak (log) \\\midrule
@TAB_CAPS@
\bottomrule\end{tabular}\end{center}
{\small 1. táblázat. Felső korlátok $\alpha_Y$-ra tesztenként (\glqq nincs\grqq: a hatás abban a tesztben nem ad jelet; \glqq nem vizsg.\grqq: az anyagszektor-audit nem vizsgálta). Az ablakoszlopok az r2 MORE-ablak megmaradó hányadát adják, $\alpha_Y$-ban lineárisan és logaritmikusan.}

\begin{center}\footnotesize\setlength{\tabcolsep}{3pt}\begin{tabular}{lllllllll}\toprule
hatás & $\eta$(Ti,Pt) & $\eta$(Be,Ti) & $\eta$(Be,Al) & $\Delta_{\rm LLR}$ & $1-\gamma$ & $s/s_{\rm BD}$ & $\Delta_{\rm J0337}$ (SLy) & óra / fény \\\midrule
@TAB_PRED@
\bottomrule\end{tabular}\end{center}
{\small 2. táblázat. Jóslatok a referenciapontban, $\alpha_Y=@AYB@$. $k_\alpha=(c^2/\alpha)d\alpha/d\Phi$, $\delta c=(v_{\rm GW}-v_{\rm EM})/v_{\rm EM}$.}

\textbf{Értelmezés.} A referenciapontban F1 jóslata $1-\gamma=@F1A_OMG_BENCH@$, azaz a MORE számára $@MORESIG@\,\sigma_\gamma$, a J0337 SEP-jel $\Delta=@F1A_SEP_BENCH@$ (EOS-tartomány $@F1A_SEP_BENCH_MIN@$ és $@F1A_SEP_BENCH_MAX@$ között), laboratóriumi $\eta\sim10^{-32}$ és $\Delta_{\rm LLR}=@F1A_DLLR_BENCH@$. A konform modell ugyanezen $\alpha_Y$-nál a saját pulzárkorlátján ül ($\Delta$ egészen $@SEPCMIN@$-ig, a Voisin-intervallum szélén), ezért C-nél az ablaknak csak mintegy harmada marad meg. F2-p minden teszten triviálisan átmegy, mert a gyengetéri testek alig hordoznak töltést, a MORE-hoz viszont $\alpha_Y\ge@F2P_MORE_LO@$ kellene, így nem hordozhatja az r2 ablakot.

\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{fig1_consistency_matrix_HU.png}
\caption{Konzisztenciamátrix az r2 referenciapontban (minden teszthez egyetlen $\alpha_Y$).}\end{figure}
\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{fig2_alphaY_caps_HU.png}
\caption{Megengedett $\alpha_Y$ hatásonként az r2 MORE-ablakhoz képest.}\end{figure}
\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{fig3_pulsar_sep_HU.png}
\caption{Bal: neutroncsillag-töltésarány. Jobb: a J0337+1715 SEP-paramétere a referenciapontban (sáv: hat EOS tartománya; kör: SLy) a publikált 95\,\%-os korlátokkal.}\end{figure}

\section*{9. Ítélet}
\textbf{Kertelés nélkül.} Deklarált, off-shell makroszkopikus hatás szintjén a II-Fluid ág konzisztens: F1 (Brown-folyadék, minimális Maxwell-tag, C-a vagy C-b óra) minden mai teszten átmegy egyetlen $\alpha_Y$-nal az r2 ablak egészén, és megtartja az $s_{\rm TAL}=s_{\rm BD}/2$-t. Egyetlen vizsgált, lokális mikroszkopikus eredetű hatás sem teszi ugyanezt: A, B, B$^\prime$, F2-n, F2-u, F3-g és F6-b elbukik a laboratóriumi WEP-en; C és F6-d Brans--Dicke; F6-a pontosan visszaadja F1-et, de elbukik a fénysebesség-teszten, hacsak $\varphi$ kozmológiai fejlődése nincs elnyomva; F6-c szabad, folyadékszintű függvény. A TAL--BD szétválasztás tehát a deklarált folyadékhatás effektív, fenomenologikus jóslata, ettől a hatástól feltételesen függ. Nem egy ismert térelmélet következménye, és ez a jegyzet nem zár ki a vizsgált listán kívüli hatásokat.

\section*{10. Mi nyitná újra a kaput}
\begin{enumerate}\itemsep1pt
\item Az $u^\mu$ vonatkoztatási rendszer mikroszkopikus definíciója minden anyagra és sugárzásra úgy, hogy $c_{\rm GW}=c_{\rm EM}$ megmaradjon (F6-a-hoz: $\varphi$ kozmológiai sodródását befagyasztó mechanizmus, vagy annak levezetése, hogy a fotonok és a gravitonok ugyanazt a $\tilde g$-t látják).
\item Lokális térhatás, amelynek skalárforrása minden mezőre $T_{\mu\nu}u^\mu u^\nu$, beleértve az elektromágneses kötési energiát és a sugárzást, összetételfüggő laboratóriumi töltések nélkül.
\item Az óraszektor (C-a vagy C-b) levezetése ugyanabból a hatásból; ekkor egy $10^{-6}$ szintű vöröseltolódás-teszt eldöntené a kettő közti kérdést.
\item A sugárzás és a fotongáz következetes kezelése a forrásban (termikus és degenerált anyag magas hőmérsékleten).
\item Preferáltrendszer-elemzés ($\alpha_1$, $\alpha_2$) minden vektormezőt igénylő változatra, a publikált PPN-korlátokkal szemben.
\item Olyan pulzár- vagy Naprendszer-eredmény, amely közvetlenül $s/s_{\rm BD}\neq1$-et mér (például az $1-\gamma$ MORE-kimutatása a jósolt arányú J0337 SEP-méréssel együtt).
\end{enumerate}

\section*{11. Korlátok}
A laboratóriumi sűrűségek szemléltetők; a Föld és a Hold sajátenergiája homogén gömbként számolt (a holdlézeres teszt a publikált különbséget használja); a Nap $n=3$ politróp; a fehér törpék hideg newtoni modellek; F2-n $m=m_u$-t használ; az F6-a fénysebesség-korlátja $\varphi$ kezdőfeltételétől és történetétől függ; a vektorváltozatok preferáltrendszer-hatásai nincsenek számszerűsítve; a J0337 bemenetei az r2 értékei (Voisin és mtsai 2020; Voisin és mtsai 2024 újabb 95\,\%-os korlátait az r2 idézi, itt nem használjuk); a töltések $\alpha_0$-ban lineárisak (a csatolt ellenőrzés fent). Az ACES űróra-küldetés nem szerepel, mert ehhez a jegyzethez nem ellenőriztünk publikált eredményt.

\section*{12. Reprodukálhatóság}
A \texttt{python3 tal\_offshell\_action\_gate.py} minden számot, táblázatot és ábrát kiír; a \texttt{-{}-check} ideiglenes mappában újraszámol és bájtra összevet, a \texttt{-{}-check-tol} $10^{-9}$ relatív toleranciával veti össze a számokat (NaN-biztos, egységtesztelt). A \texttt{build\_docs.py} és a \texttt{build\_texts.py} rögzített időbélyegekkel újraépíti ezt a dokumentumot és a szövegeket (mindkettő \texttt{-{}-check} móddal).

\section*{Hivatkozások}
{\footnotesize
Abbott B.\,P.\ és mtsai 2017, ApJL 848, L13 (arXiv:1710.05834); PRL 119, 161101 (arXiv:1710.05832) \textbullet{}
Archibald A.\,M.\ és mtsai 2018, Nature 559, 73 (arXiv:1807.02059) \textbullet{}
Bekenstein J.\,D.\ 1993, PRD 48, 3641 \textbullet{}
Bertotti B., Iess L., Tortora P.\ 2003, Nature 425, 374 \textbullet{}
Brown J.\,D.\ 1993, CQG 10, 1579 \textbullet{}
Chandrasekhar S.\ 1939, An Introduction to the Study of Stellar Structure (Univ.\ Chicago Press) \textbullet{}
Damour T., Donoghue J.\,F.\ 2010, PRD 82, 084033 \textbullet{}
Damour T., Esposito-Far\`ese G.\ 1992, CQG 9, 2093; 1996, PRD 54, 1474 \textbullet{}
De Marchi F., Cascioli G.\ 2020, CQG 37, 095007 \textbullet{}
Delva P.\ és mtsai 2018, PRL 121, 231101 (arXiv:1812.03711) \textbullet{}
Hebeler K.\ és mtsai 2013, ApJ 773, 11 \textbullet{}
Herrmann S.\ és mtsai 2018, PRL 121, 231102 (arXiv:1812.09161) \textbullet{}
Jacobson T., Mattingly D.\ 2001, PRD 64, 024028 \textbullet{}
Lange R.\ és mtsai 2021, PRL 126, 011102 (arXiv:2010.06620) \textbullet{}
NIST, Atomic Weights and Isotopic Compositions (lekérve 2026-12-13) \textbullet{}
Piffl T.\ és mtsai 2014, A\&A 562, A91 (arXiv:1309.4293) \textbullet{}
Planck Collaboration 2020, A\&A 641, A6 (arXiv:1807.06209) \textbullet{}
Read J.\,S.\ és mtsai 2009, PRD 79, 124032 \textbullet{}
Schlamminger S.\ és mtsai 2008, PRL 100, 041101 (arXiv:0712.0607) \textbullet{}
Schutz B.\,F.\ 1970, PRD 2, 2762 \textbullet{}
Tolman R.\,C.\ 1930, Phys.\ Rev.\ 35, 875 \textbullet{}
Touboul P.\ és mtsai 2022, PRL 129, 121102 (arXiv:2209.15487) \textbullet{}
Voisin G.\ és mtsai 2020, A\&A 638, A24 (arXiv:2005.01388) \textbullet{}
Wagner T.\,A.\ és mtsai 2012, CQG 29, 184002 (arXiv:1207.2442) \textbullet{}
Will C.\,M.\ 2014, Living Rev.\ Relativ.\ 17, 4 \textbullet{}
Williams J.\,G., Turyshev S.\,G., Boggs D.\,H.\ 2012, CQG 29, 184004 (arXiv:1203.2150) \textbullet{}
TAL szétválasztási csomag r2: Zenodo 10.5281/zenodo.25159054; BepiColombo r2 előregisztráció: Zenodo 10.5281/zenodo.25157418.}

\medskip{\footnotesize Kód és adatok: \texttt{tal\_offshell\_action\_gate.py}, \texttt{gate\_figures.py}, \texttt{build\_docs.py}, \texttt{build\_texts.py}. \copyright{} 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) \textperiodcentered{} Licenc: CC BY-NC 4.0 International --- Kereskedelmi hasznosítás kizárólag a szerző engedélyével.}
\end{document}
"""

def fill(tpl, v):
    for k in sorted(v, key=len, reverse=True):
        tpl = tpl.replace("@" + k + "@", v[k])
    left = re.findall(r"@[A-Z0-9_a-z]+@", tpl)
    if left: raise SystemExit("unfilled template keys: %s" % sorted(set(left)))
    return tpl

def build(outdir):
    J, MA, B = load()
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1", TZ="UTC")
    for lang, tpl, hu in (("EN", EN, False), ("HU", HU, True)):
        v = V(hu, J, MA, B)
        v["BABEL"] = r"\usepackage[magyar]{babel}" if hu else r"\usepackage[english]{babel}"
        v["PDFTITLE"] = ("Egységes off-shell hatáskapu a TAL II-Fluid ágához" if hu else "Unified off-shell action gate for the TAL II-Fluid branch")
        tex = fill(tpl, v); fn = "tal_offshell_action_gate_%s" % lang
        open(os.path.join(outdir, fn + ".tex"), "w", encoding="utf-8").write(tex)
        for _ in range(2):
            r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", fn + ".tex"], cwd=outdir, capture_output=True, text=True, env=env)
            if r.returncode: print(r.stdout[-3000:]); sys.exit(1)
        log = open(os.path.join(outdir, fn + ".log"), encoding="latin-1").read()
        bad = [l for l in log.splitlines() if ("Overfull" in l or "Underfull" in l or "Missing character" in l or "Undefined control" in l or "undefined" in l.lower())]
        if bad: print("\n".join(bad[:40])); sys.exit("layout problems in " + fn)
        for ext in (".aux", ".log", ".out"):
            p = os.path.join(outdir, fn + ext)
            if os.path.exists(p): os.remove(p)
        print("built", fn + ".pdf")

def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

if __name__ == "__main__":
    if "--check" in sys.argv:
        tmp = tempfile.mkdtemp(prefix="tal_og_docs_")
        for fn in os.listdir(HERE):
            if fn.endswith((".json", ".csv", ".png")): shutil.copy(os.path.join(HERE, fn), tmp)
        shutil.copytree(os.path.join(HERE, "inputs"), os.path.join(tmp, "inputs"))
        shutil.copy(os.path.abspath(__file__), tmp)
        r = subprocess.run([sys.executable, os.path.join(tmp, "build_docs.py")], cwd=tmp, capture_output=True, text=True)
        if r.returncode: print(r.stdout, r.stderr); sys.exit(1)
        bad = [f for f in OUTS if sha(os.path.join(tmp, f)) != sha(os.path.join(HERE, f))]
        shutil.rmtree(tmp)
        print("docs check: %d/%d files byte-identical" % (len(OUTS) - len(bad), len(OUTS)))
        if bad: print("differing:", bad); sys.exit(1)
    else:
        build(HERE)
