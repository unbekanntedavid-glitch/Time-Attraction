#!/usr/bin/env python3
"""generate_reports_v2.py — Build the bilingual v2 LaTeX reports directly from the saved v2 JSON files,
then (via verify_reports_v2.py) check every generated table cell against those JSON files.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os, json, math

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
REP = os.path.join(ROOT, "reports")

def J(n):
    with open(os.path.join(RES, n)) as f:
        return json.load(f)

LIC_EN = r"\copyright\ 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) $\cdot$ License: CC BY-NC 4.0 International --- Commercial use only with the author's permission."
LIC_HU = r"\copyright\ 2026 Szabolcsi D\'avid (ORCID: 0009-0005-6300-074X) $\cdot$ Licenc: CC BY-NC 4.0 International --- Kereskedelmi hasznos\'it\'as kiz\'ar\'olag a szerz\H{o} enged\'ely\'evel."

NUC = ["APR", "SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "DD2"]


def fmt(x, spec, lang):
    if x is None:
        return "--"
    s = format(x, spec)
    if "e" in spec:
        m, e = s.split("e")
        s = r"%s\times 10^{%d}" % (m, int(e))
        if float(m) == 0.0:
            return "0"
        s = "$" + s + "$"
    if lang == "hu":
        s = s.replace(".", "{,}")
    return s


def tt(s):
    return r"\texttt{" + s.replace("_", r"\_\hspace{0pt}") + "}"


def table(header, rows, colspec, caption, label, small=True):
    out = [r"\begin{table}[H]", r"\centering"]
    if small:
        out.append(r"\small")
    out += [r"\caption{" + caption + "}", r"\label{" + label + "}",
        ]
    if len(colspec) >= 7:
        out.append(r"\resizebox{\textwidth}{!}{%")
    out += [
            r"\begin{tabular}{" + colspec + "}", r"\toprule",
            " & ".join(header) + r" \\", r"\midrule"]
    for r in rows:
        out.append(" & ".join(r) + r" \\")
    out += [r"\bottomrule", r"\end{tabular}"]
    if len(colspec) >= 7:
        out.append("}")
    out += [r"\end{table}"]
    return "\n".join(out)



def wrap_signed(t):
    out = []
    depth = 0
    i = 0
    n = len(t)
    while i < n:
        c = t[i]
        if c == "\\" and i + 1 < n:
            if t[i+1] == "$":
                out.append(t[i:i+2]); i += 2; continue
            out.append(c); i += 1; continue
        if c == "$":
            depth ^= 1
            out.append(c); i += 1; continue
        if depth == 0 and c in "+-" and i + 1 < n and t[i+1].isdigit():
            prev = t[i-1] if i > 0 else " "
            if prev in " \t\n([" or prev == "~":
                j = i + 1
                while j < n and (t[j].isdigit() or t[j] == "." or t[j:j+3] == "{,}" or (t[j] in "eE" and j > i + 1 and t[j-1].isdigit()) or (t[j] in "+-" and t[j-1] in "eE")):
                    if t[j:j+3] == "{,}":
                        j += 3; continue
                    j += 1
                out.append("$" + t[i:j] + "$")
                i = j
                continue
        out.append(c); i += 1
    return "".join(out)

def build(lang):
    L = lang
    f = lambda x, s: fmt(x, s, L)
    eosval = {r["eos"]: r for r in J("eos_validation_table.json")}
    o4 = {r["tag"]: r for r in J("branch_a_o4_nuclear.json")}
    admix = J("branch_a_admix_nuclear.json")
    val = J("branch_a_validation.json")
    l1 = {(r["eos"], r["M_msun"]): r for r in J("branch_b_l1_nuclear.json")}
    r2 = {(r["eos"], r["M_msun"]): r for r in J("branch_b_route2_nuclear.json")}
    mm = J("branch_b_minimax_nuclear.json")
    po = J("branch_b_per_object_pulsars.json")
    conv = {r["tag"]: r for r in J("convergence_apr_bsk25.json")}
    pp = J("pp_smoothing_limit.json")
    mono = J("monotonicity_and_rounding_audit.json")["checks"]
    audit = J("v1_audit_findings.json")

    core = sorted([o4["core_%s_1.4" % e] for e in NUC], key=lambda r: r["R"])
    S = []
    A = S.append

    # ---------------- preamble
    if L == "en":
        A(r"""\documentclass[11pt,a4paper]{article}
\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage[margin=2.0cm]{geometry}
\usepackage{amsmath,amssymb}
\usepackage{booktabs}
\usepackage{graphicx}
\usepackage{xcolor}
\usepackage{hyperref}
\usepackage{caption}
\usepackage{float}
\sloppy
\emergencystretch=3em
\hypersetup{colorlinks=true, linkcolor=blue!60!black, urlcolor=blue!60!black, pdftitle={Nuclear EOS robustness of coupled Einstein-aether and TAL neutron-star observables, revised v2}, pdfauthor={David Szabolcsi}}
\title{\textbf{Nuclear Equation-of-State Robustness of Coupled Einstein--Aether and Time Attraction Law (TAL) Neutron-Star Observables --- Revised Version v2:\\
Dimensional $k_4$, Frequency-Dependent $O(\Omega^4)$ Ratios, Branch~B Module Repair, Non-Linearized Minimax, Per-Object Pulsar Bounds, Convergence and Monotonicity Audit}}
\author{David Szabolcsi\\ \small ORCID: \href{https://orcid.org/0009-0005-6300-074X}{0009-0005-6300-074X}}
\date{December 19, 2026 (revised v2 of \href{https://doi.org/10.5281/zenodo.25411391}{10.5281/zenodo.25411391})}
\begin{document}
\maketitle
""")
    else:
        A(r"""\documentclass[11pt,a4paper]{article}
\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage[magyar]{babel}
\usepackage{lmodern}
\usepackage[margin=2.0cm]{geometry}
\usepackage{amsmath,amssymb}
\usepackage{booktabs}
\usepackage{graphicx}
\usepackage{xcolor}
\usepackage{hyperref}
\usepackage{caption}
\usepackage{float}
\sloppy
\emergencystretch=3em
\hypersetup{colorlinks=true, linkcolor=blue!60!black, urlcolor=blue!60!black, pdftitle={Nukleáris állapotegyenlet-robusztusság, javított v2}, pdfauthor={Szabolcsi David}}
\title{\textbf{Csatolt Einstein--aether \'es Id\H{o}vonz\'as-t\"orv\'eny (TAL) neutroncsillag-megfigyelhet\H{o}k nukle\'aris \'allapotegyenlet-robusztuss\'aga --- jav\'itott v2 v\'altozat:\\
Dimenzi\'os $k_4$, frekvenciaf\"ugg\H{o} $O(\Omega^4)$ ar\'anyok, a B~\'ag modulj\'anak p\'otl\'asa, nem lineariz\'alt minimax, objektumon\-k\'enti pulz\'arkorl\'atok, konvergencia \'es monotonit\'asi audit}}
\author{Szabolcsi D\'avid\\ \small ORCID: \href{https://orcid.org/0009-0005-6300-074X}{0009-0005-6300-074X}}
\date{2026.\ december 19.\ (a \href{https://doi.org/10.5281/zenodo.25411391}{10.5281/zenodo.25411391} jav\'itott v2 v\'altozata)}
\begin{document}
\maketitle
""")

    # ---------------- summary numbers
    sly = o4["core_SLy4_1.4"]
    mm0 = mm[0]
    c8 = [r for r in core if r["b4_converged"]]
    b4min = min(r["B4"] for r in c8); b4max = max(r["B4"] for r in c8)
    k4min = min(r["k4_km2"] for r in c8); k4max = max(r["k4_km2"] for r in c8)
    rho642 = [r["rho42_642Hz"] for r in c8]
    bsk25_2000 = conv["BSk25_ng5000_v1"]; bsk25_3000 = conv["BSk25_mesh_NR3000"]
    apr_k4 = [r["k4"] for r in conv.values() if r["eos_family"] == "APR" and r["group"] == "apr_interp"]

    if L == "en":
        A(r"\begin{abstract}" + "\n")
        A(r"""This revised version (v2) corrects the nuclear-EOS robustness archive v1 (DOI 10.5281/zenodo.25411391) in response to a four-point review.
\textbf{(1)} The coefficient $k_4 = B_4/B_2 - J_3/I$ is dimensional, with units $\mathrm{km}^2 = \Omega^{-2}$ in geometric units ($G=c=1$) and $\mathrm{s}^2$ in SI units; the size of the $O(\Omega^4)$ correction relative to $O(\Omega^2)$ is the dimensionless, frequency-dependent ratio $\rho_{42}(f) = |B_4\Omega^4|/|B_2\Omega^2| = |(B_4/B_2)\Omega^2|$. For the eight $B_4$-converged smooth nuclear EOSs at $1.4\,M_\odot$, $\rho_{42}(642\,\mathrm{Hz})$ lies between %s and %s, and the perturbative crossover $f_{\mathrm{break}}$ lies between %s and %s\,Hz, above the empirical Kepler frequency.
\textbf{(2)} v1 omitted the module \texttt{derive\_independent\_l1\_aether.py}; it is now bundled. Branch~B was re-run from scratch. The exact non-linearized Route~2 minimax over 36 nuclear-EOS models ($1.2$--$2.0\,M_\odot$) is %s (%s times the combined Shao et al.\ (2013) bound $1.6\times10^{-9}$, which assumes a star-independent $\hat\alpha_2$), only %s\%% above the linearized estimate on the same data. A per-object analysis of PSR~B1937+21 ($2.5\times10^{-8}$) and PSR~J1744-1134 ($1.5\times10^{-8}$) is added.
\textbf{(3)} The tabulated APR $B_4$ and $k_4$ are not converged with respect to the interpolation scale ($k_4$ ranges from %s to %s\,$\mathrm{km}^2$); BSk25 changes from $k_4=%s$ to $%s\,\mathrm{km}^2$ when the response mesh is refined from $N_R=2000$ to $3000$. A controlled $\tanh$-smoothed piecewise-polytrope family does \emph{not} approach the sharp PP $B_4$ as the width $\delta\to 0$.
\textbf{(4)} No tested ordering in $R_{1.4}$ is strictly monotonic; all reversals are listed.
\textbf{What stands:} reproducible nuclear-EOS validation and a strong, quantified EOS sensitivity of $B_4$ (and of the smooth-versus-PP transition treatment). \textbf{What does not follow from this package alone:} a general physical TAL exclusion, a frequency-independent $\Omega^4$ breakdown, or closure of the open coupled $\ell=1$ dynamical problem.
""" % (f(min(rho642), ".3f"), f(max(rho642), ".3f"), f(min(r["f_break_B_Hz"] for r in c8), ".0f"), f(max(r["f_break_B_Hz"] for r in c8), ".0f"),
       f(mm0["nonlinear_1d_abs_alpha2"], ".3e"), f(mm0["ratio_to_shao_combined_1p6e9"], ".1f"), f(mm0["nonlinear_vs_linear_rel_diff_pct"], "+.2f"),
       f(min(apr_k4), "+.1f"), f(max(apr_k4), "+.1f"), f(bsk25_2000["k4"], "+.2f"), f(bsk25_3000["k4"], "+.2f")))
        A(r"\end{abstract}" + "\n")
    else:
        A(r"\begin{abstract}" + "\n")
        A(r"""Ez a jav\'itott v2 v\'altozat a n\'egy pontb\'ol \'all\'o b\'ir\'alat alapj\'an helyesb\'iti a nukle\'aris \'allapotegyenlet-robusztuss\'agi arch\'ivum v1 v\'altozat\'at (DOI: 10.5281/zenodo.25411391).
\textbf{(1)} A $k_4 = B_4/B_2 - J_3/I$ egy\"utthat\'o dimenzi\'os: geometriai egys\'egekben ($G=c=1$) $\mathrm{km}^2 = \Omega^{-2}$, SI-egys\'egekben $\mathrm{s}^2$. Az $O(\Omega^4)$ korrekci\'o $O(\Omega^2)$-hez viszony\'itott nagys\'aga a dimenzi\'otlan, frekvenciaf\"ugg\H{o} $\rho_{42}(f) = |B_4\Omega^4|/|B_2\Omega^2| = |(B_4/B_2)\Omega^2|$ ar\'any. A nyolc $B_4$-ben konverg\'alt sima nukle\'aris EOS-re $1{,}4\,M_\odot$-n\'al $\rho_{42}(642\,\mathrm{Hz})$ %s \'es %s k\"oz\"ott van, a perturbat\'iv \'atmeneti frekvencia $f_{\mathrm{break}}$ pedig %s \'es %s\,Hz k\"oz\"ott, az empirikus Kepler-frekvencia f\"ol\"ott.
\textbf{(2)} A v1-b\H{o}l hi\'anyzott a \texttt{derive\_independent\_l1\_aether.py} modul; most benne van a csomagban. A B~\'agat a null\'ar\'ol \'ujrafuttattuk. A 36 nukle\'aris EOS-modellre ($1{,}2$--$2{,}0\,M_\odot$) az egzakt, nem lineariz\'alt 2.~\'utvonalbeli minimax %s (a Shao \'es mtsai.\ (2013) kombin\'alt $1{,}6\times10^{-9}$ korl\'at\'anak %s-szerese; ez a korl\'at csillagt\'ol f\"uggetlen $\hat\alpha_2$-t felt\'etelez), ami csak %s\%%-kal t\'er el az ugyanazon adatokon kapott lineariz\'alt becsl\'est\H{o}l. Hozz\'aadjuk a PSR~B1937+21 ($2{,}5\times10^{-8}$) \'es a PSR~J1744-1134 ($1{,}5\times10^{-8}$) objektumon\-k\'enti elemz\'es\'et.
\textbf{(3)} A t\'abl\'azatos APR $B_4$ \'es $k_4$ \'ert\'eke nem konverg\'al az interpol\'aci\'os sk\'al\'aval ($k_4$ %s \'es %s\,$\mathrm{km}^2$ k\"oz\"ott v\'altozik); a BSk25 $k_4$ \'ert\'eke $%s$-r\H{o}l $%s\,\mathrm{km}^2$-re v\'altozik, ha a v\'alaszr\'acsot $N_R=2000$-r\H{o}l $3000$-re finom\'itjuk. A kontroll\'alt $\tanh$-sim\'it\'as\'u darabos politr\'op csal\'ad $\delta\to 0$ eset\'en \emph{nem} tart az \'eles PP $B_4$ \'ert\'ek\'ehez.
\textbf{(4)} A vizsg\'alt $R_{1.4}$ szerinti rendez\'esek egyike sem szigor\'uan monoton; minden megfordul\'ast felsorolunk.
\textbf{Ami megmarad:} reproduk\'alhat\'o nukle\'aris EOS-valid\'aci\'o \'es a $B_4$ er\H{o}s, sz\'amszer\H{u}s\'itett EOS-\'erz\'ekenys\'ege (valamint a sima \'es PP \'atmenetkezel\'es k\"ul\"onbs\'ege). \textbf{Ami ebb\H{o}l a csomagb\'ol \"onmag\'aban nem k\"ovetkezik:} \'altal\'anos fizikai TAL-kiz\'ar\'as, frekvenciaf\"uggetlen $\Omega^4$-es \"osszeoml\'as, vagy a nyitott csatolt $\ell=1$ dinamikai k\'erd\'es lez\'ar\'asa.
""" % (f(min(rho642), ".3f"), f(max(rho642), ".3f"), f(min(r["f_break_B_Hz"] for r in c8), ".0f"), f(max(r["f_break_B_Hz"] for r in c8), ".0f"),
       f(mm0["nonlinear_1d_abs_alpha2"], ".3e"), f(mm0["ratio_to_shao_combined_1p6e9"], ".1f"), f(mm0["nonlinear_vs_linear_rel_diff_pct"], "+.2f"),
       f(min(apr_k4), "+.1f"), f(max(apr_k4), "+.1f"), f(bsk25_2000["k4"], "+.2f"), f(bsk25_3000["k4"], "+.2f")))
        A(r"\end{abstract}" + "\n")

    # ---------------- changes from v1
    if L == "en":
        A(r"""\section{Changes from v1 (10.5281/zenodo.25411391) to v2}
\begin{enumerate}
\item \textbf{Dimensional $k_4$ and headline claim.} v1 printed $k_4$ without units and read $|k_4|\sim 150$--$320$ as an $O(\Omega^4)$ breakdown. v2 states the units ($[\mathrm{km}^2]=[\Omega^{-2}]$, SI $[\mathrm{s}^2]$) and reports the dimensionless ratios $\rho_{42}(f)=|B_4\Omega^4|/|B_2\Omega^2|$ and $\delta_{42}(f)=|k_4\Omega^2|$ at $100$, $245.43$ (PSR~J1744-1134), $300$, $641.93$ (PSR~B1937+21) and $716.36$\,Hz (PSR~J1748-2446ad) and at the Kepler frequency, the signed Kepler ratio $k_{4,K}=k_4\Omega_K^2$, and the crossover frequencies $f_{\mathrm{break}}$. The interpretation of the combined pulsar bound is narrowed (Section~\ref{sec:pulsar}).
\item \textbf{Branch~B reproducibility and analysis.} Importing \texttt{run\_branch\_b\_nuclear.py}, \texttt{l1\_stability\_independent.py} or \texttt{aether\_scan\_independent.py} from a clean v1 unpack failed with \texttt{ModuleNotFoundError: derive\_independent\_l1\_aether}. The module is now in \texttt{code/}. The $\ell=1$ and Route~2 calculations were re-run from scratch. v1 minimized only a linearized affine model $\hat\alpha_{2,i}(c_{14}) = s_i(c_{14}-c_{14,i}^{*})$ on the fixed slice $(c_1,c_2)=(3.6\times10^{-6},10^{-4})$; v2 adds the exact non-linearized minimax, a $c_1$ scan constrained by $\ell=1$ stability, a $c_2$ sensitivity check, and the per-object pulsar analysis.
\item \textbf{Convergence and PP smoothing.} v1 used the APR table resampled on a uniform $\Delta\xi=0.10$ knot grid without an interpolation-scale test, and quoted BSk25 at $N_R=2000$. v2 adds targeted interpolation and mesh studies for APR and BSk25 and a one-parameter $\tanh$-smoothed PP limit test for SLy\_PP and APR4\_PP.
\item \textbf{Monotonicity and rounding.} v1 described $B_4(R_{1.4})$ and $k_4$ as strictly monotonic. v2 checks every ordering on unrounded values (Spearman $\rho_s$, Kendall $\tau$, adjacent reversals) and generates every table cell directly from the v2 JSON files.
\item \textbf{Standalone execution.} The v2 archive runs from a clean extraction; \texttt{SHA256SUMS.txt} covers every file, and the metadata text file is kept outside the ZIP.
\end{enumerate}
""")
    else:
        A(r"""\section{V\'altoz\'asok a v1 (10.5281/zenodo.25411391) \'es a v2 k\"oz\"ott}
\begin{enumerate}
\item \textbf{Dimenzi\'os $k_4$ \'es a f\H{o}k\"ovetkeztet\'es.} A v1 a $k_4$-et m\'ert\'ekegys\'eg n\'elk\"ul k\"oz\"olte, \'es a $|k_4|\sim 150$--$320$ \'ert\'eket $O(\Omega^4)$-es \"osszeoml\'ask\'ent \'ertelmezte. A v2 megadja a m\'ert\'ekegys\'egeket ($[\mathrm{km}^2]=[\Omega^{-2}]$, SI-ben $[\mathrm{s}^2]$), \'es k\"ozli a dimenzi\'otlan $\rho_{42}(f)=|B_4\Omega^4|/|B_2\Omega^2|$ \'es $\delta_{42}(f)=|k_4\Omega^2|$ ar\'anyokat $100$, $245{,}43$ (PSR~J1744-1134), $300$, $641{,}93$ (PSR~B1937+21) \'es $716{,}36$\,Hz (PSR~J1748-2446ad) frekvenci\'an, valamint a Kepler-frekvenci\'an; tov\'abb\'a az el\H{o}jeles Kepler-ar\'anyt $k_{4,K}=k_4\Omega_K^2$ \'es az $f_{\mathrm{break}}$ \'atmeneti frekvenci\'akat. A kombin\'alt pulz\'arkorl\'at \'ertelmez\'es\'et sz\H{u}k\'itj\"uk (\ref{sec:pulsar}.~szakasz).
\item \textbf{A B~\'ag reproduk\'alhat\'os\'aga \'es elemz\'ese.} A v1 tiszta kicsomagol\'asakor a \texttt{run\_branch\_b\_nuclear.py}, a \texttt{l1\_stability\_independent.py} \'es az \texttt{aether\_scan\_independent.py} importja \texttt{ModuleNotFoundError: derive\_independent\_l1\_aether} hib\'aval le\'allt. A modul most a \texttt{code/} mapp\'aban van. Az $\ell=1$ \'es a 2.~\'utvonalbeli sz\'am\'it\'asokat a null\'ar\'ol \'ujrafuttattuk. A v1 csak egy lineariz\'alt affin modellt, $\hat\alpha_{2,i}(c_{14}) = s_i(c_{14}-c_{14,i}^{*})$, minimaliz\'alt a r\"ogz\'itett $(c_1,c_2)=(3{,}6\times10^{-6},10^{-4})$ szeleten; a v2 hozz\'aadja az egzakt, nem lineariz\'alt minimaxot, az $\ell=1$ stabilit\'assal korl\'atozott $c_1$-vizsg\'alatot, a $c_2$-\'erz\'ekenys\'egi ellen\H{o}rz\'est \'es az objektumon\-k\'enti pulz\'arelemz\'est.
\item \textbf{Konvergencia \'es PP-sim\'it\'as.} A v1 az APR-t\'abl\'at egyenletes $\Delta\xi=0{,}10$ csom\'opont\-r\'acsra mintav\'etelezve haszn\'alta, interpol\'aci\'os sk\'ala vizsg\'alata n\'elk\"ul, \'es a BSk25-öt $N_R=2000$-n\'el k\"oz\"olte. A v2 c\'elzott interpol\'aci\'os \'es r\'acsvizsg\'alatot ad az APR-re \'es a BSk25-re, valamint egyparam\'eteres $\tanh$-sim\'it\'as\'u PP hat\'ar\'ert\'ek-pr\'ob\'at az SLy\_PP-re \'es az APR4\_PP-re.
\item \textbf{Monotonit\'as \'es kerek\'it\'es.} A v1 a $B_4(R_{1.4})$-et \'es a $k_4$-et szigor\'uan monotonnak nevezte. A v2 minden rendez\'est kerek\'itetlen \'ert\'ekeken ellen\H{o}riz (Spearman-f\'ele $\rho_s$, Kendall-f\'ele $\tau$, szomsz\'edos megfordul\'asok), \'es minden t\'abl\'azatcell\'at k\"ozvetlen\"ul a v2 JSON-f\'ajlokb\'ol \'all\'it el\H{o}.
\item \textbf{\'On\'all\'o futtathat\'os\'ag.} A v2 arch\'ivum tiszta kicsomagol\'asb\'ol fut; a \texttt{SHA256SUMS.txt} minden f\'ajlra kiterjed, a metaadat-sz\"ovegf\'ajl pedig a ZIP-en k\'iv\"ul van.
\end{enumerate}
""")

    # ---------------- EOS validation
    rows = []
    for e in NUC + ["SLy_PP", "APR4_PP", "H4_PP", "MPA1_PP"]:
        r = eosval[e]
        caus = ("yes" if r["causal_to_Mmax"] else (r"$>%.2f$" % r["M_causal_limit"])) if L == "en" else ("igen" if r["causal_to_Mmax"] else (r"$>%s$" % f(r["M_causal_limit"], ".2f")))
        if L == "hu":
            caus = caus.replace(".", "{,}") if ">" in caus else caus
        rows.append([tt(e), f(r["M_max"], ".3f"), f(r["ref_Mmax"], ".3f"), f(r["R_14"], ".3f"), f(r["ref_R14"], ".2f"),
                     f(r["I_14_e45"], ".3f"), f(r["cs2_Mmax"], ".3f"), caus])
    if L == "en":
        A(r"\section{Stage 1: Nuclear EOS validation}" + "\n")
        A(table(["EOS", r"$M_{\max}$", "ref.", r"$R_{1.4}$ [km]", "ref.", r"$I_{1.4}$ [$10^{45}$ g\,cm$^2$]", r"$c_s^2(M_{\max})$", r"causal to $M_{\max}$"],
                rows, "lrrrrrrc", r"Fresh v2 validation of the nine smooth nuclear EOSs and four Read2009 PP baselines.", "tab:eos"))
        A(r"""\begin{figure}[H]\centering
\includegraphics[width=\textwidth]{figures/fig1_eos_mr_cs2.pdf}
\caption{EOS validation: (a) mass--radius relations of the nine smooth nuclear EOSs and two PP baselines; (b) squared sound speed $c_s^2$.}
\end{figure}
""")
    else:
        A(r"\section{1.\ szakasz: a nukle\'aris EOS-ek valid\'aci\'oja}" + "\n")
        A(table(["EOS", r"$M_{\max}$", "ref.", r"$R_{1.4}$ [km]", "ref.", r"$I_{1.4}$ [$10^{45}$ g\,cm$^2$]", r"$c_s^2(M_{\max})$", r"kauz\'alis $M_{\max}$-ig"],
                rows, "lrrrrrrc", r"A kilenc sima nukle\'aris EOS \'es n\'egy Read2009 PP referencia friss v2 valid\'aci\'oja.", "tab:eos"))
        A(r"""\begin{figure}[H]\centering
\includegraphics[width=\textwidth]{figures/fig1_eos_mr_cs2.pdf}
\caption{EOS-valid\'aci\'o: (a) a kilenc sima nukle\'aris EOS \'es k\'et PP referencia t\"omeg--sug\'ar g\"orb\'eje; (b) a $c_s^2$ hangsebess\'egn\'egyzet.}
\end{figure}
""")

    # ---------------- item 1
    rows = []
    for r in core:
        flag = "" if r["b4_converged"] else (r"$^{\dagger}$")
        rows.append([tt(r["eos"]) + flag, f(r["R"], ".3f"), f(r["B2"], ".4e"), f(r["B4"], "+.4e"),
                     f(r["k4_B_km2"], "+.2f"), f(r["k4_J_km2"], "+.2f"), f(r["k4_km2"], "+.2f"), f(r["k4_SI_s2"], "+.3e")])
    rows2 = []
    for r in core:
        flag = "" if r["b4_converged"] else (r"$^{\dagger}$")
        rows2.append([tt(r["eos"]) + flag, f(r["rho42_100Hz"], ".4f"), f(r["rho42_245Hz"], ".4f"), f(r["rho42_300Hz"], ".4f"),
                      f(r["rho42_642Hz"], ".4f"), f(r["rho42_716Hz"], ".4f"), f(r["rho42_fK"], ".4f"),
                      f(r["delta42_642Hz"], ".4f"), f(r["k4_K"], "+.4f"), f(r["f_K_Hz"], ".0f"), f(r["f_break_B_Hz"], ".0f"), f(r["f_break_tot_Hz"], ".0f")])
    mass_rows = []
    for t in ["mass_SLy4_1.27", "mass_SLy4_1.8", "mass_BSk24_2.0", "mass_DD2_2.0"]:
        r = o4[t]
        mass_rows.append([tt(r["eos"]), f(r["M"], ".2f"), f(r["R"], ".3f"), f(r["k4_km2"], "+.2f"), f(r["rho42_642Hz"], ".4f"),
                          f(r["delta42_642Hz"], ".4f"), f(r["k4_K"], "+.4f"), f(r["f_break_B_Hz"], ".0f")])
    pp_rows = []
    for t in ["pp_SLy_PP_1.4", "pp_APR4_PP_1.4", "pp_H4_PP_1.4", "pp_MPA1_PP_1.4"]:
        r = o4[t]
        pp_rows.append([tt(r["eos"]), f(r["R"], ".3f"), f(r["B4_smooth"], "+.4e"), f(r["B4_delta"], "+.4e"), f(r["B4"], "+.4e"),
                        f(r["k4_B_km2"], "+.2f"), f(r["k4_km2"], "+.2f"), f(r["rho42_642Hz"], ".4f"), f(r["delta42_642Hz"], ".4f")])
    adm_rows = []
    for r in admix:
        adm_rows.append([tt(r["eos"]), f(r["par"], ".0f"), f(r["B2"], "+.3e"), f(r["B4"], "+.3e"), f(r["k4_B_km2"], "+.2f"),
                         f(r["k4_km2"], "+.2f"), f(r["rho42_642Hz"], ".4f"), f(r["delta42_642Hz"], ".4f"), f(r["f_break_B_Hz"], ".0f")])

    if L == "en":
        A(r"""\section{Review item 1: dimensional $k_4$, frequency-dependent ratios and the narrowed interpretation}
\label{sec:item1}
In geometric units $G=c=1$ all lengths are measured in km and the angular velocity $\Omega$ has units $\mathrm{km}^{-1}$. The Branch~A solver defines $B_2 = L_{22}(0)-L_{22}(90^\circ)$ with $\hat\alpha_2^{(2)} = 4B_2/I$, so $B_2$ has the units of the moment of inertia $I$ ($\mathrm{km}^3$). $B_4$ is the corresponding $O(\Omega^4)$ coefficient, so $B_4/B_2$ has units $\mathrm{km}^2=\Omega^{-2}$, and
\begin{equation}
k_4 = k_{4,B} + k_{4,J}, \qquad k_{4,B}=\frac{B_4}{B_2},\qquad k_{4,J}=-\frac{J_3}{I},
\end{equation}
has units $[\mathrm{km}^2]=[\Omega^{-2}]$ (SI: $k_4[\mathrm{s}^2] = k_4[\mathrm{km}^2]/c^2$, $c=299792.458$\,km\,s$^{-1}$). It is not scaled by $M^2$, $R^2$ or $\Omega_K^2$. The physical, dimensionless size of the fourth-order correction is therefore frequency dependent:
\begin{equation}
\rho_{42}(f) = \frac{|B_4\Omega^4|}{|B_2\Omega^2|} = \left|\frac{B_4}{B_2}\Omega^2\right|, \qquad
\delta_{42}(f) = |k_4\Omega^2|, \qquad \Omega = \frac{2\pi f}{c}.
\end{equation}
$\rho_{42}$ measures the $O(\Omega^4)$ term of the anisotropic response relative to its $O(\Omega^2)$ term; $\delta_{42}$ additionally includes the spin-induced change $k_{4,J}$. The crossover frequencies are defined by $\rho_{42}(f_{\mathrm{break},B})=1$ and $\delta_{42}(f_{\mathrm{break}})=1$. The Kepler frequency is the empirical estimate $f_K = 1080\sqrt{M/M_\odot}\,(R/10\,\mathrm{km})^{-3/2}$\,Hz, and $k_{4,K} = k_4\Omega_K^2$ is the signed dimensionless ratio at $f_K$.
""")
        A(table(["EOS", r"$R$ [km]", r"$B_2$ [km$^3$]", r"$B_4$ [km$^5$]", r"$k_{4,B}$ [km$^2$]", r"$k_{4,J}$ [km$^2$]", r"$k_4$ [km$^2$]", r"$k_4$ [s$^2$]"],
                rows, "lrrrrrrr", r"Branch~A dimensional coefficients at $1.4\,M_\odot$ (set \texttt{b1}). $^{\dagger}$APR: $B_4$ and $k_4$ are not converged with respect to the interpolation scale (Section~\ref{sec:item3}); BSk25 uses $N_R=3000$.", "tab:dim"))
        A(table(["EOS", "100", "245", "300", "642", "716", r"$f_K$", r"$\delta_{42}(642)$", r"$k_{4,K}$", r"$f_K$", r"$f_{\mathrm{br},B}$", r"$f_{\mathrm{br}}$"],
                rows2, "lrrrrrrrrrrr", r"Dimensionless $\rho_{42}(f)$ at the listed spin frequencies [Hz] (245: PSR~J1744-1134, 642: PSR~B1937+21, 716: PSR~J1748-2446ad), $\delta_{42}$ at 642\,Hz, signed Kepler ratio $k_{4,K}$, and crossover frequencies [Hz]. $^{\dagger}$APR not converged.", "tab:freq"))
        A(table(["EOS", r"$M$ [$M_\odot$]", r"$R$ [km]", r"$k_4$ [km$^2$]", r"$\rho_{42}(642)$", r"$\delta_{42}(642)$", r"$k_{4,K}$", r"$f_{\mathrm{br},B}$ [Hz]"],
                mass_rows, "lrrrrrrr", r"Mass dependence of the dimensional and dimensionless Branch~A quantities.", "tab:mass"))
        A(table(["EOS", r"$R$ [km]", r"$B_{4,\mathrm{sm}}$", r"$B_{4,\delta}$", r"$B_4$", r"$k_{4,B}$ [km$^2$]", r"$k_4$ [km$^2$]", r"$\rho_{42}(642)$", r"$\delta_{42}(642)$"],
                pp_rows, "lrrrrrrrr", r"Read2009 PP baselines at $1.4\,M_\odot$: the delta-shell part $B_{4,\delta}$ largely cancels $B_{4,\mathrm{smooth}}$.", "tab:pp"))
        A(table(["EOS", r"$a/b$", r"$B_2$", r"$B_4$", r"$k_{4,B}$ [km$^2$]", r"$k_4$ [km$^2$]", r"$\rho_{42}(642)$", r"$\delta_{42}(642)$", r"$f_{\mathrm{br},B}$ [Hz]"],
                adm_rows, "lrrrrrrrr", r"Admixture scan at $1.4\,M_\odot$. Although $B_2$ and $B_4$ shrink by orders of magnitude with $a/b$, the dimensionless ratio $\rho_{42}(642\,\mathrm{Hz})$ stays between about $0.10$ and $0.41$.", "tab:admix"))
        A(r"""\begin{figure}[H]\centering
\includegraphics[width=\textwidth]{figures/fig3_branch_a_freq_scaling.pdf}
\caption{Branch~A: (a) dimensionless $\rho_{42}(f)$ (solid) and $\delta_{42}(f)$ (dashed) versus spin frequency, with the pulsar frequencies, the Kepler band and the crossover $\rho_{42}=1$; (b) dimensional $k_4$ versus $R_{1.4}$.}
\end{figure}
""")
    else:
        A(r"""\section{1.\ b\'ir\'alati pont: a dimenzi\'os $k_4$, a frekvenciaf\"ugg\H{o} ar\'anyok \'es a sz\H{u}k\'itett \'ertelmez\'es}
\label{sec:item1}
Geometriai egys\'egekben ($G=c=1$) minden hossz\'us\'agot km-ben m\'er\"unk, \'es az $\Omega$ sz\"ogsebess\'eg egys\'ege $\mathrm{km}^{-1}$. Az A~\'ag megold\'oja a $B_2 = L_{22}(0)-L_{22}(90^\circ)$ defin\'ici\'ot haszn\'alja, ahol $\hat\alpha_2^{(2)} = 4B_2/I$, \'igy $B_2$ egys\'ege megegyezik az $I$ tehetetl\-ens\'egi nyomat\'ek\'eval ($\mathrm{km}^3$). A $B_4$ a megfelel\H{o} $O(\Omega^4)$ egy\"utthat\'o, ez\'ert $B_4/B_2$ egys\'ege $\mathrm{km}^2=\Omega^{-2}$, \'es
\begin{equation}
k_4 = k_{4,B} + k_{4,J}, \qquad k_{4,B}=\frac{B_4}{B_2},\qquad k_{4,J}=-\frac{J_3}{I}
\end{equation}
egys\'ege $[\mathrm{km}^2]=[\Omega^{-2}]$ (SI-ben: $k_4[\mathrm{s}^2] = k_4[\mathrm{km}^2]/c^2$, $c=299792{,}458$\,km\,s$^{-1}$). Nincs sk\'al\'azva $M^2$-tel, $R^2$-tel vagy $\Omega_K^2$-tel. A negyedrend\H{u} korrekci\'o fizikai, dimenzi\'otlan nagys\'aga ez\'ert frekvenciaf\"ugg\H{o}:
\begin{equation}
\rho_{42}(f) = \frac{|B_4\Omega^4|}{|B_2\Omega^2|} = \left|\frac{B_4}{B_2}\Omega^2\right|, \qquad
\delta_{42}(f) = |k_4\Omega^2|, \qquad \Omega = \frac{2\pi f}{c}.
\end{equation}
A $\rho_{42}$ az anizotrop v\'alasz $O(\Omega^4)$ tagj\'at m\'eri az $O(\Omega^2)$ taghoz k\'epest; a $\delta_{42}$ a forg\'as okozta $k_{4,J}$ v\'altoz\'ast is tartalmazza. Az \'atmeneti frekvenci\'akat a $\rho_{42}(f_{\mathrm{break},B})=1$ \'es a $\delta_{42}(f_{\mathrm{break}})=1$ felt\'etel defini\'alja. A Kepler-frekvencia az $f_K = 1080\sqrt{M/M_\odot}\,(R/10\,\mathrm{km})^{-3/2}$\,Hz empirikus becsl\'es, a $k_{4,K} = k_4\Omega_K^2$ pedig az el\H{o}jeles dimenzi\'otlan ar\'any $f_K$-n\'al.
""")
        A(table(["EOS", r"$R$ [km]", r"$B_2$ [km$^3$]", r"$B_4$ [km$^5$]", r"$k_{4,B}$ [km$^2$]", r"$k_{4,J}$ [km$^2$]", r"$k_4$ [km$^2$]", r"$k_4$ [s$^2$]"],
                rows, "lrrrrrrr", r"Az A~\'ag dimenzi\'os egy\"utthat\'oi $1{,}4\,M_\odot$-n\'al (\texttt{b1} k\'eszlet). $^{\dagger}$APR: a $B_4$ \'es a $k_4$ nem konverg\'al az interpol\'aci\'os sk\'al\'aval (\ref{sec:item3}.~szakasz); a BSk25 $N_R=3000$-rel sz\'amolt.", "tab:dim"))
        A(table(["EOS", "100", "245", "300", "642", "716", r"$f_K$", r"$\delta_{42}(642)$", r"$k_{4,K}$", r"$f_K$", r"$f_{\mathrm{br},B}$", r"$f_{\mathrm{br}}$"],
                rows2, "lrrrrrrrrrrr", r"Dimenzi\'otlan $\rho_{42}(f)$ a felsorolt forg\'asi frekvenci\'akon [Hz] (245: PSR~J1744-1134, 642: PSR~B1937+21, 716: PSR~J1748-2446ad), $\delta_{42}$ 642\,Hz-n\'el, el\H{o}jeles Kepler-ar\'any $k_{4,K}$, \'es \'atmeneti frekvenci\'ak [Hz]. $^{\dagger}$APR nem konverg\'alt.", "tab:freq"))
        A(table(["EOS", r"$M$ [$M_\odot$]", r"$R$ [km]", r"$k_4$ [km$^2$]", r"$\rho_{42}(642)$", r"$\delta_{42}(642)$", r"$k_{4,K}$", r"$f_{\mathrm{br},B}$ [Hz]"],
                mass_rows, "lrrrrrrr", r"Az A~\'ag dimenzi\'os \'es dimenzi\'otlan mennyis\'egeinek t\"omegf\"ugg\'ese.", "tab:mass"))
        A(table(["EOS", r"$R$ [km]", r"$B_{4,\mathrm{sm}}$", r"$B_{4,\delta}$", r"$B_4$", r"$k_{4,B}$ [km$^2$]", r"$k_4$ [km$^2$]", r"$\rho_{42}(642)$", r"$\delta_{42}(642)$"],
                pp_rows, "lrrrrrrrr", r"Read2009 PP referenci\'ak $1{,}4\,M_\odot$-n\'al: a $B_{4,\delta}$ delta-h\'ej r\'esz nagyr\'eszt kiejti a $B_{4,\mathrm{smooth}}$ r\'eszt.", "tab:pp"))
        A(table(["EOS", r"$a/b$", r"$B_2$", r"$B_4$", r"$k_{4,B}$ [km$^2$]", r"$k_4$ [km$^2$]", r"$\rho_{42}(642)$", r"$\delta_{42}(642)$", r"$f_{\mathrm{br},B}$ [Hz]"],
                adm_rows, "lrrrrrrrr", r"Kever\'esi (admix) vizsg\'alat $1{,}4\,M_\odot$-n\'al. B\'ar $B_2$ \'es $B_4$ nagys\'agrendekkel cs\"okken $a/b$ n\"ovel\'es\'evel, a dimenzi\'otlan $\rho_{42}(642\,\mathrm{Hz})$ ar\'any kb.\ $0{,}10$ \'es $0{,}41$ k\"oz\"ott marad.", "tab:admix"))
        A(r"""\begin{figure}[H]\centering
\includegraphics[width=\textwidth]{figures/fig3_branch_a_freq_scaling.pdf}
\caption{A~\'ag: (a) dimenzi\'otlan $\rho_{42}(f)$ (folytonos) \'es $\delta_{42}(f)$ (szaggatott) a forg\'asi frekvencia f\"uggv\'eny\'eben, a pulz\'arfrekvenci\'akkal, a Kepler-s\'avval \'es a $\rho_{42}=1$ \'atmenettel; (b) dimenzi\'os $k_4$ az $R_{1.4}$ f\"uggv\'eny\'eben.}
\end{figure}
""")

    # ---------------- item 2
    l1rows = []
    for e in NUC + ["SLy_PP", "APR4_PP"]:
        a = l1[(e, 1.4)]; b = l1[(e, 2.0)]
        s20 = f(b["c2_crit"], ".3e") if b["c2_crit"] is not None else ((r"$c_2$-indep.") if L == "en" else (r"$c_2$-f\"uggetlen"))
        c14s = r2[(e, 1.4)]
        l1rows.append([tt(e), f(a["R_km"], ".3f"), f(a["c2_crit"], ".3e"), s20,
                       f(abs(c14s["alpha2_b1"]), ".3e"), f(c14s["c14_star"], ".3e")])
    mmrows = []
    for m in mm:
        lab = m["subset"].replace("_", r"\_").replace("Msun", r"$M_\odot$")
        mmrows.append([lab, str(m["n_stars"]), f(m["linearized_1d_abs_alpha2"], ".3e"), f(m["nonlinear_1d_abs_alpha2"], ".3e"),
                       f(m["nonlinear_vs_linear_rel_diff_pct"], "+.2f"), f(m["nonlinear_1d_c14_minimax"], ".3e"),
                       f(m["ratio_to_shao_combined_1p6e9"], ".1f"), f(m["ratio_to_B1937_2p5e8"], ".2f"), f(m["ratio_to_J1744_1p5e8"], ".2f")])
    v = mm0["direct_exact_gll_verification"]
    porows = []
    for e in NUC:
        rb = [x for x in po["per_object_b1_table"] if x["eos"] == e and x["M_msun"] == 1.4 and x["pulsar"] == "PSR B1937+21"][0]
        rj = [x for x in po["per_object_b1_table"] if x["eos"] == e and x["M_msun"] == 1.4 and x["pulsar"] == "PSR J1744-1134"][0]
        q = [x for x in po["pairwise_two_object_minimax"] if x["eos"] == e][0]
        w = q["worst_pair"]
        porows.append([tt(e), f(rb["abs_alpha2_b1"], ".3e"), f(rb["ratio_b1_to_object_bound"], ".1f"), f(rj["ratio_b1_to_object_bound"], ".1f"),
                       f(rb["c14_star_cancels_object"], ".3e"),
                       r"(%s, %s)" % (f(w["M_B1937"], ".1f"), f(w["M_J1744"], ".1f")), f(w["minimax_norm_ratio"], ".3f"),
                       f(q["pair_1p4_2p0"]["minimax_norm_ratio"], ".3f"), "%d/%d" % (q["n_pairs_exceeding_individual_bounds"], q["n_total_distinct_pairs"])])
    pmc = po["pulsar_mc"]
    objs = po["pulsar_objects"]

    if L == "en":
        A(r"""\section{Review item 2: Branch~B module repair, fresh runs, non-linearized minimax and per-object pulsars}
\label{sec:item2}
The missing module \texttt{derive\_independent\_l1\_aether.py} (4D covariant SymPy operators) is now bundled, and \texttt{derived\_formulas.json} is present. The $\ell=1$ GLL-SEM stability thresholds and the Route~2 scans were recomputed from scratch for the nine nuclear EOSs and the SLy\_PP and APR4\_PP baselines. The fresh PP Route~2 values reproduce v1 exactly; the fresh nuclear-EOS values differ from v1 by up to $7\%$ in $c_{14}^{*}$ (largest for APR at $2.0\,M_\odot$), so the v1 linearized 36-star minimax $6.508\times10^{-8}$ becomes $6.744\times10^{-8}$ on the fresh data.
""")
        A(table(["EOS", r"$R_{1.4}$ [km]", r"$c_{2,\mathrm{crit}}(1.4)$", r"$c_{2,\mathrm{crit}}(2.0)$", r"$|\hat\alpha_2|_{\texttt{b1}}(1.4)$", r"$c_{14}^{*}(1.4)$"],
                l1rows, "lrrrrr", r"Fresh Branch~B: $\ell=1$ threshold $c_{2,\mathrm{crit}}$ ($c_1=c_{14}=10^{-6}$, $k_T=1$), Route~2 $|\hat\alpha_2|$ at benchmark \texttt{b1}, and the cancellation point $c_{14}^{*}$.", "tab:l1"))
        A(table(["Subset", r"$n$", "lin.", "non-lin.", r"diff.\ [\%]", r"$c_{14}^{\mathrm{mm}}$", "/comb.", "/B1937", "/J1744"],
                mmrows, "lr" + "r" * 7, r"Route~2 minimax $\min_{c_{14}}\max_i|\hat\alpha_{2,i}(c_{14})|$ on the slice $(c_1,c_2)=(3.6\times10^{-6},10^{-4})$: linearized affine estimate versus exact non-linearized evaluation, and ratios to the combined ($1.6\times10^{-9}$), B1937+21 ($2.5\times10^{-8}$) and J1744-1134 ($1.5\times10^{-8}$) bounds.", "tab:mm", small=False))
        A(r"""The non-linearized objective is evaluated with the exact Route~2 spectral model, interpolated with cubic splines on $c_{14}\in[0.5,4.5]\times10^{-7}$ and refined by bounded minimization; a direct exact evaluation at the optimum gives %s, identical to the tabulated non-linearized value. Changing $c_2$ moves the result: at the same $(c_1,c_{14})$ the maximum is %s for $c_2=10^{-5}$ and %s for $c_2=10^{-3}$. In the $c_1$ scan constrained by $\ell=1$ stability, the smallest value on the scanned grid $c_1\in\{1.5,2.5,3.6,6,10,20,50,100\}\times10^{-6}$ is found at $c_1=3.6\times10^{-6}$; for $c_1\le 2.5\times10^{-6}$ and $c_1\ge 6\times10^{-6}$ the optimum lies at an edge of the sampled $c_{14}$ interval, so the $c_1$ scan is a grid check, not a proof of a global two-parameter minimum.

\subsection{Per-object observed pulsar analysis}
\label{sec:pulsar}
The published pulsar list used by \texttt{aether\_scan\_independent.py} (Shao et al.\ 2013) contains two solitary millisecond pulsars: %s ($P=%s$\,ms, $f=%s$\,Hz, 95\%% bound $2.5\times10^{-8}$) and %s ($P=%s$\,ms, $f=%s$\,Hz, 95\%% bound $1.5\times10^{-8}$). The independent Monte Carlo reproduces %s, %s and %s for the combined bound. The combined bound $1.6\times10^{-9}$ assumes that $\hat\alpha_2$ is the same for both stars. In the strong-field model $\hat\alpha_2$ depends on mass and EOS, and the masses of both solitary pulsars are unmeasured. A single object with free $c_{14}$ can be cancelled at $c_{14}=c_{14}^{*}(M)$, so a single-object bound does not by itself exclude the model; the relevant per-object test is the two-object normalized minimax $\min_{c_{14}}\max\!\left(|\hat\alpha_2(M_B)|/2.5\times10^{-8},\,|\hat\alpha_2(M_J)|/1.5\times10^{-8}\right)$ over mass pairs.
""" % (f(v["opt_1d"]["exact_max_abs_alpha2"], ".4e"), f(v["opt_1d_c2_1e5"]["exact_max_abs_alpha2"], ".3e"), f(v["opt_1d_c2_1e3"]["exact_max_abs_alpha2"], ".3e"),
       objs[0]["name"], f(objs[0]["period_ms"], ".4f"), f(objs[0]["freq_Hz"], ".2f"), objs[1]["name"], f(objs[1]["period_ms"], ".4f"), f(objs[1]["freq_Hz"], ".2f"),
       f(pmc["B1937_limit95"], ".3e"), f(pmc["J1744_limit95"], ".3e"), f(pmc["combined_limit95"], ".3e")))
        A(table(["EOS", r"$|\hat\alpha_2|_{\texttt{b1}}$", "/B1937", "/J1744", r"$c_{14}^{*}$", r"worst $(M_B,M_J)$", "worst", r"$(1.4,2.0)$", r"$>1$"],
                porows, "lrrrrcrrc", r"Per-object analysis. Columns 2--4: benchmark \texttt{b1} value at $1.4\,M_\odot$ and its ratio to each individual bound. Columns 6--9: two-object normalized minimax over $(M_{\mathrm{B1937}},M_{\mathrm{J1744}})\in\{1.2,1.4,1.8,2.0\}^2\,M_\odot$; last column: number of distinct-mass pairs (of 12) above 1.", "tab:po"))
        A(r"""\begin{figure}[H]\centering
\includegraphics[width=\textwidth]{figures/fig2_branch_b_l1_route2.pdf}
\caption{Fresh Branch~B: (a) $\ell=1$ threshold $c_{2,\mathrm{crit}}$ versus $R_{1.4}$; (b) per-object two-pulsar normalized minimax.}
\end{figure}
""")
    else:
        A(r"""\section{2.\ b\'ir\'alati pont: a B~\'ag modulj\'anak p\'otl\'asa, friss fut\'asok, nem lineariz\'alt minimax \'es objektumon\-k\'enti pulz\'arok}
\label{sec:item2}
A hi\'anyz\'o \texttt{derive\_independent\_l1\_aether.py} modul (4D kovari\'ans SymPy-oper\'atorok) most a csomagban van, a \texttt{derived\_formulas.json} f\'ajllal egy\"utt. Az $\ell=1$ GLL-SEM stabilit\'asi k\"usz\"ob\"oket \'es a 2.~\'utvonalbeli vizsg\'alatokat a null\'ar\'ol \'ujrasz\'amoltuk a kilenc nukle\'aris EOS-re, valamint az SLy\_PP \'es APR4\_PP referenci\'ara. A friss PP 2.~\'utvonalbeli \'ert\'ekek pontosan visszaadj\'ak a v1-et; a friss nukle\'aris EOS-\'ert\'ekek $c_{14}^{*}$-ban legfeljebb $7$\%-kal t\'ernek el a v1-t\H{o}l (legnagyobb elt\'er\'es: APR $2{,}0\,M_\odot$-n\'al), ez\'ert a v1 lineariz\'alt 36 csillagos minimaxa $6{,}508\times10^{-8}$-r\'ol $6{,}744\times10^{-8}$-ra v\'altozik a friss adatokon.
""")
        A(table(["EOS", r"$R_{1.4}$ [km]", r"$c_{2,\mathrm{crit}}(1.4)$", r"$c_{2,\mathrm{crit}}(2.0)$", r"$|\hat\alpha_2|_{\texttt{b1}}(1.4)$", r"$c_{14}^{*}(1.4)$"],
                l1rows, "lrrrrr", r"Friss B~\'ag: $\ell=1$ k\"usz\"ob $c_{2,\mathrm{crit}}$ ($c_1=c_{14}=10^{-6}$, $k_T=1$), 2.~\'utvonalbeli $|\hat\alpha_2|$ a \texttt{b1} pontban, \'es a $c_{14}^{*}$ kiejt\'esi pont.", "tab:l1"))
        A(table(["R\'eszhalmaz", r"$n$", "lin.", "nem lin.", r"elt.\ [\%]", r"$c_{14}^{\mathrm{mm}}$", "/komb.", "/B1937", "/J1744"],
                mmrows, "lr" + "r" * 7, r"2.~\'utvonalbeli minimax $\min_{c_{14}}\max_i|\hat\alpha_{2,i}(c_{14})|$ a $(c_1,c_2)=(3{,}6\times10^{-6},10^{-4})$ szeleten: lineariz\'alt affin becsl\'es \'es egzakt, nem lineariz\'alt ki\'ert\'ekel\'es, valamint ar\'anyok a kombin\'alt ($1{,}6\times10^{-9}$), a B1937+21 ($2{,}5\times10^{-8}$) \'es a J1744-1134 ($1{,}5\times10^{-8}$) korl\'athoz.", "tab:mm", small=False))
        A(r"""A nem lineariz\'alt c\'elf\"uggv\'enyt az egzakt 2.~\'utvonalbeli spektr\'alis modellel \'ert\'ekelj\"uk, $c_{14}\in[0{,}5;4{,}5]\times10^{-7}$ tartom\'anyon k\"ob\"os spline-nal interpol\'alva, korl\'atos minimaliz\'al\'assal finom\'itva; az optimumban v\'egzett k\"ozvetlen egzakt ki\'ert\'ekel\'es %s, ami azonos a t\'abl\'azatbeli nem lineariz\'alt \'ert\'ekkel. A $c_2$ megv\'altoztat\'asa elmozd\'itja az eredm\'enyt: ugyanazon $(c_1,c_{14})$ mellett a maximum %s $c_2=10^{-5}$ eset\'en \'es %s $c_2=10^{-3}$ eset\'en. Az $\ell=1$ stabilit\'assal korl\'atozott $c_1$-vizsg\'alatban a $c_1\in\{1{,}5;2{,}5;3{,}6;6;10;20;50;100\}\times10^{-6}$ r\'acson a legkisebb \'ert\'ek $c_1=3{,}6\times10^{-6}$-n\'al ad\'odik; $c_1\le 2{,}5\times10^{-6}$ \'es $c_1\ge 6\times10^{-6}$ eset\'en az optimum a mintav\'etelezett $c_{14}$-tartom\'any sz\'el\'en van, ez\'ert a $c_1$-vizsg\'alat r\'acsellen\H{o}rz\'es, nem a glob\'alis k\'etparam\'eteres minimum bizony\'it\'eka.

\subsection{Objektumon\-k\'enti megfigyelt pulz\'arelemz\'es}
\label{sec:pulsar}
Az \texttt{aether\_scan\_independent.py} \'altal haszn\'alt publik\'alt pulz\'arlista (Shao \'es mtsai.\ 2013) k\'et mag\'anyos milliszekundumos pulz\'art tartalmaz: %s ($P=%s$\,ms, $f=%s$\,Hz, 95\%%-os korl\'at $2{,}5\times10^{-8}$) \'es %s ($P=%s$\,ms, $f=%s$\,Hz, 95\%%-os korl\'at $1{,}5\times10^{-8}$). A f\"uggetlen Monte Carlo %s, %s \'es a kombin\'alt korl\'atra %s \'ert\'eket ad. A kombin\'alt $1{,}6\times10^{-9}$ korl\'at azt felt\'etelezi, hogy $\hat\alpha_2$ mindk\'et csillagra azonos. Az er\H{o}s ter\H{u} modellben $\hat\alpha_2$ f\"ugg a t\"omegt\H{o}l \'es az EOS-t\H{o}l, \'es a k\'et mag\'anyos pulz\'ar t\"omege nem ismert. Egyetlen objektum eset\'en szabad $c_{14}$-gyel a j\'arul\'ek kiejthet\H{o} a $c_{14}=c_{14}^{*}(M)$ pontban, ez\'ert egyetlen objektum korl\'atja \"onmag\'aban nem z\'arja ki a modellt; a relev\'ans objektumon\-k\'enti pr\'oba a k\'et objektumos norm\'alt minimax, $\min_{c_{14}}\max\!\left(|\hat\alpha_2(M_B)|/2{,}5\times10^{-8},\,|\hat\alpha_2(M_J)|/1{,}5\times10^{-8}\right)$, t\"omegp\'arokon.
""" % (f(v["opt_1d"]["exact_max_abs_alpha2"], ".4e"), f(v["opt_1d_c2_1e5"]["exact_max_abs_alpha2"], ".3e"), f(v["opt_1d_c2_1e3"]["exact_max_abs_alpha2"], ".3e"),
       objs[0]["name"], f(objs[0]["period_ms"], ".4f"), f(objs[0]["freq_Hz"], ".2f"), objs[1]["name"], f(objs[1]["period_ms"], ".4f"), f(objs[1]["freq_Hz"], ".2f"),
       f(pmc["B1937_limit95"], ".3e"), f(pmc["J1744_limit95"], ".3e"), f(pmc["combined_limit95"], ".3e")))
        A(table(["EOS", r"$|\hat\alpha_2|_{\texttt{b1}}$", "/B1937", "/J1744", r"$c_{14}^{*}$", r"legrosszabb $(M_B,M_J)$", "legrossz.", r"$(1.4,2.0)$", r"$>1$"],
                porows, "lrrrrcrrc", r"Objektumon\-k\'enti elemz\'es. 2--4.\ oszlop: \texttt{b1} \'ert\'ek $1{,}4\,M_\odot$-n\'al \'es ar\'anya az egyes egyedi korl\'atokhoz. 6--9.\ oszlop: k\'et objektumos norm\'alt minimax $(M_{\mathrm{B1937}},M_{\mathrm{J1744}})\in\{1{,}2;1{,}4;1{,}8;2{,}0\}^2\,M_\odot$ p\'arokon; utols\'o oszlop: az 1 f\"ol\"otti, k\"ul\"onb\"oz\H{o} t\"omeg\H{u} p\'arok sz\'ama (12-b\H{o}l).", "tab:po"))
        A(r"""\begin{figure}[H]\centering
\includegraphics[width=\textwidth]{figures/fig2_branch_b_l1_route2.pdf}
\caption{Friss B~\'ag: (a) $\ell=1$ k\"usz\"ob $c_{2,\mathrm{crit}}$ az $R_{1.4}$ f\"uggv\'eny\'eben; (b) objektumon\-k\'enti, k\'et pulz\'aros norm\'alt minimax.}
\end{figure}
""")

    # ---------------- item 3
    crows = []
    for t, r in conv.items():
        dxi = "--" if r["dxi_u"] is None else f(r["dxi_u"], ".3f")
        if r["eos_family"] == "APR" and r["dxi_u"] is None:
            dxi = "raw" if L == "en" else "nyers"
        crows.append([tt(t), dxi, (r["interp_kind"] or "--"), ("--" if r["n_grid"] is None else str(r["n_grid"])), str(r["NR_resp"]),
                      f(r["R"], ".4f"), f(r["B2"], ".5e"), f(r["B4"], "+.4e"), f(r["k4"], "+.2f"), f(r["f_break_B_Hz"], ".0f"),
                      f(r["dlam_a3"], "+.1e"), (f(r["c2_crit_1p4"], ".4e") if r["c2_crit_1p4"] else "--")])
    prows = []
    for r in pp:
        prows.append([tt(r["eos_family"]), ("sharp" if r["delta"] == 0 else f(r["delta"], ".3f")) if L == "en" else (r"\'eles" if r["delta"] == 0 else f(r["delta"], ".3f")),
                      str(r["NR_resp"]), f(r["R"], ".4f"), f(r["B4_smooth"], "+.4e"), f(r["B4_delta"], "+.4e"), f(r["B4"], "+.4e"),
                      f(r["B4_sharp_total"], "+.4e"), f(r["k4"], "+.2f"), f(r["dlam_a3"], "+.1e")])
    if L == "en":
        A(r"""\section{Review item 3: APR and BSk25 convergence, and the controlled PP-smoothing limit}
\label{sec:item3}
The APR interpolation scale is varied through the uniform knot spacing $\Delta\xi$ in $\log_{10}\rho$ and through the interpolant ($C^2$ cubic spline, quintic spline, $C^1$ PCHIP, raw knots); the spatial response mesh is varied through $N_R\in\{1000,2000,3000\}$. For BSk25 the EOS-table density $n_{\mathrm{grid}}$ and the mesh are varied. Cubic and quintic APR variants with $\Delta\xi=0.05$ (and cubic on raw knots) were not usable because $H(\xi)$ ceased to be strictly increasing; this is itself a sign of interpolation sensitivity. $R$ and $c_{2,\mathrm{crit}}$ of APR change by less than $0.1\%%$ across variants, but $B_4$ and $k_4$ vary by orders of magnitude and change sign. The APR $B_4$ and $k_4$ are therefore reported as not converged. BSk25 is insensitive to $n_{\mathrm{grid}}$ but not to the mesh: $k_4$ changes by %s\%% from $N_R=2000$ to $3000$, and the stationarity residual $|\Delta\lambda_{a_3}|$ remains at the $10^{-3}$--$10^{-2}$ level.
""" % f(100 * (bsk25_3000["k4"] / bsk25_2000["k4"] - 1), "+.2f"))
        A(table(["case", r"$\Delta\xi$", "interp.", r"$n_{\mathrm{grid}}$", r"$N_R$", r"$R$ [km]", r"$B_2$", r"$B_4$", r"$k_4$ [km$^2$]", r"$f_{\mathrm{br},B}$", r"$\Delta\lambda_{a_3}$", r"$c_{2,\mathrm{crit}}$"],
                crows, "lrlrrrrrrrrr", r"Targeted convergence study of APR and BSk25 at $1.4\,M_\odot$.", "tab:conv"))
        A(r"""For the controlled smoothing limit, each step of $\Gamma = d\ln P/d\ln\rho$ of a Read2009 PP EOS is replaced by a $\tanh$ transition of width $\delta=\Delta\log_{10}\rho$, keeping the asymptotic polytropic segments; the smoothed EOS is $C^\infty$ and has no delta shells, so $B_{4,\delta}=0$ identically. As $\delta\to 0$, the smoothed EOS approaches the sharp PP in $R$ and $B_2$, but $B_{4,\mathrm{smooth}}(\delta)$ grows instead of approaching $B_{4,\mathrm{smooth}}(\mathrm{PP})+B_{4,\delta}(\mathrm{PP})$. At moderate widths $\delta=0.1$--$0.2$ the smoothed SLy\_PP gives $k_4\approx +187\,\mathrm{km}^2$, close to smooth SLy4 ($%s\,\mathrm{km}^2$). The sharp-PP delta-shell cancellation is therefore not recovered as a limit of smoothed EOSs within this solver; the treatment of steep transition layers dominates $B_4$.
""" % f(sly["k4_km2"], "+.2f"))
        A(table(["PP", r"$\delta$", r"$N_R$", r"$R$ [km]", r"$B_{4,\mathrm{smooth}}$", r"$B_{4,\delta}$", r"$B_4(\delta)$", r"$B_{4,\mathrm{total}}(\mathrm{PP})$", r"$k_4$ [km$^2$]", r"$\Delta\lambda_{a_3}$"],
                prows, "llrrrrrrrr", r"Controlled $\tanh$-smoothed PP limit at $1.4\,M_\odot$ (sharp = unsmoothed PP).", "tab:pps"))
        A(r"""\begin{figure}[H]\centering
\includegraphics[width=\textwidth]{figures/fig4_convergence_and_pp_limit.pdf}
\caption{(a) $B_4(\delta)$ of the smoothed SLy\_PP and APR4\_PP families versus transition width; (b) APR interpolation sensitivity and BSk25 mesh dependence of $k_4$.}
\end{figure}
""")
    else:
        A(r"""\section{3.\ b\'ir\'alati pont: az APR \'es a BSk25 konvergenci\'aja, valamint a kontroll\'alt PP-sim\'it\'asi hat\'ar\'ert\'ek}
\label{sec:item3}
Az APR interpol\'aci\'os sk\'al\'aj\'at a $\log_{10}\rho$-beli egyenletes $\Delta\xi$ csom\'opontt\'avols\'aggal \'es az interpol\'anssal ($C^2$ k\"ob\"os spline, \"ot\"odfok\'u spline, $C^1$ PCHIP, nyers csom\'opontok) v\'altoztatjuk; a t\'erbeli v\'alaszr\'acsot $N_R\in\{1000,2000,3000\}$ szerint. A BSk25 eset\'en az EOS-t\'abla $n_{\mathrm{grid}}$ s\H{u}r\H{u}s\'eg\'et \'es a r\'acsot v\'altoztatjuk. A $\Delta\xi=0{,}05$-ös k\"ob\"os \'es \"ot\"odfok\'u APR-v\'altozatok (\'es a nyers csom\'opont\'u k\"ob\"os) nem voltak haszn\'alhat\'ok, mert $H(\xi)$ nem maradt szigor\'uan n\"ovekv\H{o}; ez maga is az interpol\'aci\'os \'erz\'ekenys\'eg jele. Az APR $R$ \'es $c_{2,\mathrm{crit}}$ \'ert\'eke a v\'altozatok k\"oz\"ott $0{,}1$\%%-n\'al kevesebbet v\'altozik, de $B_4$ \'es $k_4$ nagys\'agrendekkel v\'altozik \'es el\H{o}jelet v\'alt. Az APR $B_4$ \'es $k_4$ \'ert\'ek\'et ez\'ert nem konverg\'altk\'ent k\"oz\"olj\"uk. A BSk25 \'erz\'eketlen az $n_{\mathrm{grid}}$-re, de a r\'acsra nem: $k_4$ %s\%%-kal v\'altozik $N_R=2000$-r\H{o}l $3000$-re, \'es a $|\Delta\lambda_{a_3}|$ stacionarit\'asi marad\'ek $10^{-3}$--$10^{-2}$ szinten marad.
""" % f(100 * (bsk25_3000["k4"] / bsk25_2000["k4"] - 1), "+.2f"))
        A(table(["eset", r"$\Delta\xi$", "interp.", r"$n_{\mathrm{grid}}$", r"$N_R$", r"$R$ [km]", r"$B_2$", r"$B_4$", r"$k_4$ [km$^2$]", r"$f_{\mathrm{br},B}$", r"$\Delta\lambda_{a_3}$", r"$c_{2,\mathrm{crit}}$"],
                crows, "lrlrrrrrrrrr", r"Az APR \'es a BSk25 c\'elzott konvergenciavizsg\'alata $1{,}4\,M_\odot$-n\'al.", "tab:conv"))
        A(r"""A kontroll\'alt sim\'it\'asi hat\'ar\'ert\'ekhez egy Read2009 PP EOS $\Gamma = d\ln P/d\ln\rho$ f\"uggv\'eny\'enek minden ugr\'as\'at $\delta=\Delta\log_{10}\rho$ sz\'eless\'eg\H{u} $\tanh$ \'atmenettel helyettes\'itj\"uk, az aszimptotikus politr\'op szakaszokat megtartva; a sim\'itott EOS $C^\infty$, \'es nincsenek delta-h\'ejai, \'igy $B_{4,\delta}=0$ azonosan. $\delta\to 0$ eset\'en a sim\'itott EOS $R$-ben \'es $B_2$-ben k\"ozel\'it az \'eles PP-hez, de $B_{4,\mathrm{smooth}}(\delta)$ n\"ovekszik ahelyett, hogy $B_{4,\mathrm{smooth}}(\mathrm{PP})+B_{4,\delta}(\mathrm{PP})$-hez tartana. M\'ers\'ekelt $\delta=0{,}1$--$0{,}2$ sz\'eless\'egn\'el a sim\'itott SLy\_PP $k_4\approx +187\,\mathrm{km}^2$ \'ert\'eket ad, ami k\"ozel van a sima SLy4-hez ($%s\,\mathrm{km}^2$). Az \'eles PP delta-h\'ejas kiejt\'ese teh\'at ebben a megold\'oban nem \'all el\H{o} sim\'itott EOS-ek hat\'ar\'ert\'ekek\'ent; a meredek \'atmeneti r\'etegek kezel\'ese uralja $B_4$-et.
""" % f(sly["k4_km2"], "+.2f"))
        A(table(["PP", r"$\delta$", r"$N_R$", r"$R$ [km]", r"$B_{4,\mathrm{smooth}}$", r"$B_{4,\delta}$", r"$B_4(\delta)$", r"$B_{4,\mathrm{total}}(\mathrm{PP})$", r"$k_4$ [km$^2$]", r"$\Delta\lambda_{a_3}$"],
                prows, "llrrrrrrrr", r"Kontroll\'alt $\tanh$-sim\'it\'as\'u PP hat\'ar\'ert\'ek $1{,}4\,M_\odot$-n\'al (\'eles = sim\'itatlan PP).", "tab:pps"))
        A(r"""\begin{figure}[H]\centering
\includegraphics[width=\textwidth]{figures/fig4_convergence_and_pp_limit.pdf}
\caption{(a) A sim\'itott SLy\_PP \'es APR4\_PP csal\'ad $B_4(\delta)$ \'ert\'eke az \'atmeneti sz\'eless\'eg f\"uggv\'eny\'eben; (b) az APR interpol\'aci\'os \'erz\'ekenys\'ege \'es a BSk25 r\'acsf\"ugg\'ese $k_4$-ben.}
\end{figure}
""")

    # ---------------- item 4
    mrows = []
    for c in mono:
        rev = "; ".join("%s$\\to$%s" % (tt(x["eos_a"]), tt(x["eos_b"])) for x in c["reversals"]) or "--"
        ser = c["series"]
        for a, b in [("All 9 nuclear EOSs: ", "9 EOS: "), ("8 B4-converged nuclear EOSs (excl. APR): ", "8 EOS (APR n\\'elk\\'ul): " if L == "hu" else "8 EOS (excl. APR): "),
                     ("Single-EOS Route 2 minimax", "egy-EOS 2.~\\'utvonal minimax" if L == "hu" else "single-EOS Route 2 minimax"),
                     ("(dimensionless)", "(dimenzi\\'otlan)" if L == "hu" else "(dimensionless)")]:
            ser = ser.replace(a, b)
        ser = ser.replace("_", r"\_")
        ser = ser.replace("^", '\\textasciicircum{}')
        ser = (ser.replace("B4 vs", "$B_4$ vs").replace("k4 [km\\textasciicircum{}2] vs", "$k_4$ [$\\mathrm{km}^2$] vs")
               .replace("k4\\_K", "$k_{4,K}$").replace("f\\_break\\_B [Hz]", "$f_{\\mathrm{break},B}$ [Hz]")
               .replace("R\\_1.4", "$R_{1.4}$").replace("c2\\_crit(1.4 Msun)", "$c_{2,\\mathrm{crit}}(1.4\\,M_\\odot)$"))
        mrows.append([ser, str(c["n"]), f(c["spearman_rho"], "+.3f"), f(c["kendall_tau"], "+.3f"),
                      ("yes" if c["strictly_monotonic"] else "no") if L == "en" else ("igen" if c["strictly_monotonic"] else "nem"),
                      str(c["n_reversals"]), rev])
    if L == "en":
        A(r"\section{Review item 4: monotonicity and rounding audit}" + "\n")
        A(table(["ordering in $R_{1.4}$", r"$n$", r"$\rho_s$", r"$\tau$", "strict", r"$n_{\mathrm{rev}}$", "reversals"],
                mrows, "lrrrlrl", r"Monotonicity audit on unrounded values. The correlation is strong but no ordering is strictly monotonic.", "tab:mono"))
        A(r"""The v1 reversal of BSk25 above BSk21 and BSk24 in $k_4$ disappears when BSk25 is evaluated at $N_R=3000$ ($k_4=%s\,\mathrm{km}^2$), but the reversal between BSk21 and BSk24 remains for $B_4$, $k_4$, $k_{4,K}$, $f_{\mathrm{break},B}$ and $c_{2,\mathrm{crit}}$; these two EOSs have nearly identical radii. The correlations remain high, so the trend with $R_{1.4}$ is real but not strictly monotonic. Every numeric table cell in this report is generated from the v2 JSON files by \texttt{code/generate\_reports\_v2.py}, and \texttt{code/verify\_reports\_v2.py} checks each generated cell and prose number against those files.
""" % f(bsk25_3000["k4"], "+.2f"))
        A(r"""\paragraph{Rounding.}
Every numeric value in v2 is rounded from the unrounded JSON value with round-half-to-even at the displayed number of digits, consistently across tables and prose. In v1, the $k_4$ column of Table~3 was printed with one decimal in both the EN and HU reports, for example $+264.3$ for BSk25 ($k_4=264.34797\,\mathrm{km}^2$ at $N_R=2000$), $+261.8$ for BSk21 and $+259.6$ for BSk24. This is internally consistent, but one decimal is coarser than the two decimals used elsewhere, and rounding cannot create or remove a reversal: the reversals listed above are found on the unrounded values. v2 prints $k_4$ with two decimals, for example $+264.35$ for the $N_R=2000$ BSk25 value (Table~\ref{tab:conv}), and uses the $N_R=3000$ value $+242.83\,\mathrm{km}^2$ for BSk25 in the Branch~A tables.
""")
    else:
        A(r"\section{4.\ b\'ir\'alati pont: monotonit\'asi \'es kerek\'it\'esi audit}" + "\n")
        A(table([r"rendez\'es $R_{1.4}$ szerint", r"$n$", r"$\rho_s$", r"$\tau$", r"szigor\'u", r"$n_{\mathrm{rev}}$", r"megfordul\'asok"],
                mrows, "lrrrlrl", r"Monotonit\'asi audit kerek\'itetlen \'ert\'ekeken. A korrel\'aci\'o er\H{o}s, de egyik rendez\'es sem szigor\'uan monoton.", "tab:mono"))
        A(r"""A v1-ben a BSk25 $k_4$-ben a BSk21 \'es a BSk24 f\"ol\"ott volt; ez a megfordul\'as elt\H{u}nik, ha a BSk25-öt $N_R=3000$-rel sz\'amoljuk ($k_4=%s\,\mathrm{km}^2$), de a BSk21 \'es a BSk24 k\"oz\"otti megfordul\'as megmarad $B_4$, $k_4$, $k_{4,K}$, $f_{\mathrm{break},B}$ \'es $c_{2,\mathrm{crit}}$ eset\'en; ennek a k\'et EOS-nek majdnem azonos a sugara. A korrel\'aci\'ok tov\'abbra is magasak, teh\'at az $R_{1.4}$ szerinti trend val\'os, de nem szigor\'uan monoton. A jelent\'es minden sz\'amszer\H{u} t\'abl\'azatcell\'aj\'at a \texttt{code/generate\_reports\_v2.py} \'all\'itja el\H{o} a v2 JSON-f\'ajlokb\'ol, \'es a \texttt{code/verify\_reports\_v2.py} minden gener\'alt cell\'at \'es sz\"ovegbeli sz\'amot \'osszevet ezekkel a f\'ajlokkal.
""" % f(bsk25_3000["k4"], "+.2f"))

        A(r"""\paragraph{Kerek\'it\'es.}
A v2-ben minden sz\'am\'ert\'eket a kerek\'itetlen JSON-\'ert\'ekb\H{o}l kerek\'it\"unk, a megjelen\'itett helyi\'ert\'ekek sz\'am\'ara, a felez\H{o}pontokat a p\'aros sz\'amjegy fel\'e kerek\'itve, a t\'abl\'azatokban \'es a sz\"ovegben egys\'egesen. A v1-ben a 3.~t\'abl\'azat $k_4$ oszlopa az EN \'es a HU jelent\'esben is egy tizedesjeggyel szerepelt, p\'eld\'aul $+264{,}3$ a BSk25 eset\'en ($k_4=264{,}34797\,\mathrm{km}^2$, $N_R=2000$-n\'el), $+261{,}8$ a BSk21 \'es $+259{,}6$ a BSk24 eset\'en. Ez bel\"ul k\"ovetkezetes, de egy tizedesjegy durv\'abb, mint a m\'ashol haszn\'alt k\'et tizedesjegy, \'es a kerek\'it\'es nem hozhat l\'etre \'es nem sz\"untethet meg megfordul\'ast: a fent felsorolt megfordul\'asokat a kerek\'itetlen \'ert\'ekeken tal\'altuk. A v2 az $N_R=2000$-es \'ert\'eket $+264{,}35$-k\'ent k\"ozli (\ref{tab:conv}. t\'abl\'azat), \'es az A~\'ag t\'abl\'azataiban a BSk25-h\"oz az $N_R=3000$-es $+242{,}83\,\mathrm{km}^2$ \'ert\'eket haszn\'alja.
""")

    # ---------------- validation + conclusions
    cv = val["convergence_SLy4_14"]; nz = val["null_c14_zero"]; pa = val["pure_aether_comparison"]
    if L == "en":
        A(r"""\paragraph{Provenance of the Branch~A numbers.}
The Branch~A coefficients in Tables~\ref{tab:dim}--\ref{tab:admix} and in the Branch~A numerical checks were not recomputed from scratch in v2. They are the v1 solver outputs of \texttt{coupled\_o4\_solve.py}, to which v2 added the dimensional units and the frequency diagnostics $\rho_{42}(f)$, $\delta_{42}(f)$, $f_K$, $k_{4,K}$ and $f_{\mathrm{break}}$. The single exception is \texttt{core\_BSk25\_1.4}, which was replaced by the v2 response-mesh run at $N_R=3000$ (Section~\ref{sec:item3}); 16 of the 17 core, mass and PP rows and all 21 admixture rows are bit-identical to v1. The Branch~B results, the EOS validation, the convergence and PP-smoothing studies are fresh v2 runs.

\section{Branch~A numerical checks}
On smooth SLy4 at $1.4\,M_\odot$, changing $N_R$ from 2000 to 1500 changes $B_4$ by %s\%% and to 2500 by %s\%%; moving the outer boundary from $200R$ to $280R$ changes $B_4$ by %s\%% and $k_4$ by %s\%%. For smooth EOSs $B_{4,\delta}=0$ identically. In the $c_{14}=0$, $x=0$ null test $B_2=%s$ and $B_4=%s$, small compared with the physical values but not at machine precision. These checks concern the smooth SLy4 case and do not establish convergence for APR or BSk25.
""" % (f(cv["rel_diff_NR1500_vs_2000_B4_pct"], "+.2e"), f(cv["rel_diff_NR2500_vs_2000_B4_pct"], "+.2e"),
       f(cv["rel_diff_r280_vs_r200_B4_pct"], "+.3f"), f(cv["rel_diff_r280_vs_r200_k4_pct"], "+.3f"),
       f(nz["B2"], "+.2e").strip("$"), f(nz["B4"], "+.2e").strip("$")))
        A(r"""\section{What stands and what does not follow}
\textbf{What stands.} (i) The EOS validation: all nine nuclear EOSs reach $M_{\max}\ge %s\,M_\odot$ and reproduce the reference radii. (ii) The $\ell=1$ thresholds at $1.4\,M_\odot$, $c_{2,\mathrm{crit}}$ from %s to %s, reproduced by the fresh run. (iii) A strong, quantified EOS sensitivity of $B_4$ among the converged smooth EOSs, $B_4$ from %s to %s at $1.4\,M_\odot$. (iv) A strong sensitivity to the treatment of crust--core transitions: sharp PP delta shells, moderate smoothing and smooth nuclear fits give very different $B_4$.

\textbf{What does not follow from this package alone.} (i) A general physical exclusion of TAL: the Route~2 minimax is conditional on the fixed $(c_1,c_2)$ slice, on the synthetic mass grid $1.2$--$2.0\,M_\odot$, and, when compared with $1.6\times10^{-9}$, on the assumption of a star-independent $\hat\alpha_2$; per-object bounds are much weaker, and for BSk22 and DD2 no scanned mass pair exceeds the individual bounds. (ii) A frequency-independent $\Omega^4$ breakdown or collapse: $|k_4|\sim 10^2\,\mathrm{km}^2$ is dimensional, and the dimensionless correction is a few percent at $642$\,Hz. (iii) Automatic closure of the open coupled $\ell=1$ dynamical problem. (iv) EOS-independent $B_4$ values for the tabulated APR, and a demonstration that the sharp-PP result is the $\delta\to0$ limit of smoothed PP EOSs.
""" % (f(min(eosval[e]["M_max"] for e in NUC), ".3f"),
       f(min(l1[(e, 1.4)]["c2_crit"] for e in NUC), ".2e"), f(max(l1[(e, 1.4)]["c2_crit"] for e in NUC), ".2e"),
       f(b4min, "+.3e"), f(b4max, "+.3e")))
        A(r"""\section{Reproduction}
From the unpacked archive root: \texttt{sha256sum -c SHA256SUMS.txt}; \texttt{python3 code/validate\_eos.py}; \texttt{python3 code/run\_branch\_b\_nuclear.py}; \texttt{python3 code/run\_branch\_a\_nuclear.py}; \texttt{python3 code/run\_convergence\_and\_pp\_limit.py}; \texttt{python3 code/audit\_monotonicity\_and\_rounding.py}; \texttt{python3 code/make\_figures.py}; \texttt{python3 code/generate\_reports\_v2.py}. All paths are relative to the archive.

\vspace{1em}
\noindent\rule{\textwidth}{0.4pt}\\[0.4em]
\noindent\small """ + LIC_EN + "\n\\end{document}\n")
    else:
        A(r"""\paragraph{Az A~\'ag sz\'amainak eredete.}
Az A~\'ag \ref{tab:dim}--\ref{tab:admix}. t\'abl\'azataiban \'es az A~\'ag sz\'amszer\H{u} ellen\H{o}rz\'eseiben szerepl\H{o} egy\"utthat\'okat a v2-ben nem sz\'amoltuk \'ujra a null\'ar\'ol. Ezek a \texttt{coupled\_o4\_solve.py} v1-beli megold\'oi eredm\'enyei, amelyekhez a v2 hozz\'aadta a m\'ert\'ekegys\'egeket \'es a frekvenciaf\"ugg\H{o} jellemz\H{o}ket: $\rho_{42}(f)$, $\delta_{42}(f)$, $f_K$, $k_{4,K}$ \'es $f_{\mathrm{break}}$. Az egyetlen kiv\'etel a \texttt{core\_BSk25\_1.4}, amelyet a v2 $N_R=3000$-es v\'alaszr\'acs-fut\'asa v\'altott fel (\ref{sec:item3}.~szakasz); a 17 mag-, t\"omeg- \'es PP-sor k\"oz\"ul 16, valamint mind a 21 adal\'ek-sor bitre azonos a v1-gyel. A B~\'ag eredm\'enyei, az EOS-valid\'aci\'o, valamint a konvergencia- \'es PP-sim\'it\'asi vizsg\'alatok friss v2-es fut\'asok.
""")
        A(r"""\section{Az A~\'ag numerikus ellen\H{o}rz\'esei}
Sima SLy4 eset\'en $1{,}4\,M_\odot$-n\'al $N_R$ 2000-r\H{o}l 1500-ra v\'altoztat\'asa $B_4$-et %s\%%-kal, 2500-ra v\'altoztat\'asa %s\%%-kal m\'odos\'itja; a k\"uls\H{o} hat\'ar $200R$-r\H{o}l $280R$-re helyez\'ese $B_4$-et %s\%%-kal, $k_4$-et %s\%%-kal v\'altoztatja. Sima EOS-ekre $B_{4,\delta}=0$ azonosan. A $c_{14}=0$, $x=0$ nulltesztben $B_2=%s$ \'es $B_4=%s$, ami a fizikai \'ert\'ekekhez k\'epest kicsi, de nem g\'epi pontoss\'ag\'u. Ezek az ellen\H{o}rz\'esek a sima SLy4 esetre vonatkoznak, \'es nem igazolj\'ak az APR vagy a BSk25 konvergenci\'aj\'at.
""" % (f(cv["rel_diff_NR1500_vs_2000_B4_pct"], "+.2e"), f(cv["rel_diff_NR2500_vs_2000_B4_pct"], "+.2e"),
       f(cv["rel_diff_r280_vs_r200_B4_pct"], "+.3f"), f(cv["rel_diff_r280_vs_r200_k4_pct"], "+.3f"),
       f(nz["B2"], "+.2e").strip("$"), f(nz["B4"], "+.2e").strip("$")))
        A(r"""\section{Ami megmarad, \'es ami nem k\"ovetkezik}
\textbf{Ami megmarad.} (i) Az EOS-valid\'aci\'o: mind a kilenc nukle\'aris EOS el\'eri az $M_{\max}\ge %s\,M_\odot$ \'ert\'eket, \'es visszaadja a referencia-sugarakat. (ii) Az $\ell=1$ k\"usz\"ob\"ok $1{,}4\,M_\odot$-n\'al, $c_{2,\mathrm{crit}}$ %s \'es %s k\"oz\"ott, amelyeket a friss fut\'as visszaadott. (iii) A $B_4$ er\H{o}s, sz\'amszer\H{u}s\'itett EOS-\'erz\'ekenys\'ege a konverg\'alt sima EOS-ek k\"oz\"ott: $B_4$ %s \'es %s k\"oz\"ott $1{,}4\,M_\odot$-n\'al. (iv) Er\H{o}s \'erz\'ekenys\'eg a k\'ereg--mag \'atmenetek kezel\'es\'ere: az \'eles PP delta-h\'ejak, a m\'ers\'ekelt sim\'it\'as \'es a sima nukle\'aris illeszt\'esek nagyon elt\'er\H{o} $B_4$-et adnak.

\textbf{Ami ebb\H{o}l a csomagb\'ol \"onmag\'aban nem k\"ovetkezik.} (i) A TAL \'altal\'anos fizikai kiz\'ar\'asa: a 2.~\'utvonalbeli minimax f\"ugg a r\"ogz\'itett $(c_1,c_2)$ szelett\H{o}l, az $1{,}2$--$2{,}0\,M_\odot$ szintetikus t\"omegr\'acst\'ol, \'es az $1{,}6\times10^{-9}$-cel val\'o \"osszevet\'eskor a csillagt\'ol f\"uggetlen $\hat\alpha_2$ felt\'etelez\'es\'et\H{o}l; az objektumon\-k\'enti korl\'atok sokkal gyeng\'ebbek, \'es a BSk22 \'es a DD2 eset\'en egyetlen vizsg\'alt t\"omegp\'ar sem l\'epi t\'ul az egyedi korl\'atokat. (ii) Frekvenciaf\"uggetlen $\Omega^4$-es \"osszeoml\'as: a $|k_4|\sim 10^2\,\mathrm{km}^2$ dimenzi\'os, a dimenzi\'otlan korrekci\'o 642\,Hz-n\'el n\'eh\'any sz\'azal\'ek. (iii) A nyitott csatolt $\ell=1$ dinamikai k\'erd\'es automatikus lez\'ar\'asa. (iv) EOS-f\"uggetlen $B_4$ \'ert\'ekek a t\'abl\'azatos APR-re, \'es annak igazol\'asa, hogy az \'eles PP eredm\'eny a sim\'itott PP EOS-ek $\delta\to0$ hat\'ar\'ert\'eke.
""" % (f(min(eosval[e]["M_max"] for e in NUC), ".3f"),
       f(min(l1[(e, 1.4)]["c2_crit"] for e in NUC), ".2e"), f(max(l1[(e, 1.4)]["c2_crit"] for e in NUC), ".2e"),
       f(b4min, "+.3e"), f(b4max, "+.3e")))
        A(r"""\section{Reprodukci\'o}
A kicsomagolt arch\'ivum gy\"oker\'eb\H{o}l: \texttt{sha256sum -c SHA256SUMS.txt}; \texttt{python3 code/validate\_eos.py}; \texttt{python3 code/run\_branch\_b\_nuclear.py}; \texttt{python3 code/run\_branch\_a\_nuclear.py}; \texttt{python3 code/run\_convergence\_and\_pp\_limit.py}; \texttt{python3 code/audit\_monotonicity\_and\_rounding.py}; \texttt{python3 code/make\_figures.py}; \texttt{python3 code/generate\_reports\_v2.py}. Minden el\'er\'esi \'ut az arch\'ivumhoz k\'epest relat\'iv.

\vspace{1em}
\noindent\rule{\textwidth}{0.4pt}\\[0.4em]
\noindent\small """ + LIC_HU + "\n\\end{document}\n")

    t = wrap_signed("\n".join(S))
    import re as _re
    t = _re.sub(r"\\texttt\{([^{}]*)\}", lambda m: "\\texttt{" + m.group(1).replace("\\_", "\\_\\hspace{0pt}").replace(".py", ".\\hspace{0pt}py") + "}", t)
    return t


def main():
    os.makedirs(REP, exist_ok=True)
    for lang, name in [("en", "TAL_nuclear_eos_robustness_2026-12-19_v2_EN.tex"), ("hu", "TAL_nuclear_eos_robustness_2026-12-19_v2_HU.tex")]:
        with open(os.path.join(REP, name), "w", encoding="utf-8") as fh:
            fh.write(build(lang))
        print("wrote", name)


if __name__ == "__main__":
    main()
