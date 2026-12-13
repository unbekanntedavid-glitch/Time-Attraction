#!/usr/bin/env python3
# Builds prereg_BepiColombo_r2_EN.tex / _HU.tex from bepicolombo_prereg_r2_numbers.json and compiles both PDFs with pdflatex.
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
# Every number in the text comes from the JSON written by bepicolombo_prereg_r2.py; nothing is typed by hand.
import json, os, subprocess, sys, re

HERE = os.path.dirname(os.path.abspath(__file__))
N = json.load(open(os.path.join(HERE, "bepicolombo_prereg_r2_numbers.json"), encoding="utf-8"))
CAPS = N["caps_6pulsar"]; CMP = N["comparison"]; SPAN = N["eos_span_std_R271"]
SN = {r["id"]: r for r in N["sigma_scenarios_SN"]}; RNG = {r["id"]: r for r in N["ranges"]}

def sci(x, nd=2, hu=False):
    mant, ex = ("%.*e" % (nd - 1, x)).split("e")
    if hu: mant = mant.replace(".", "{,}")
    return r"%s\times10^{%d}" % (mant, int(ex))
def num(x, nd=2, hu=False):
    s = "%.*f" % (nd, x)
    return s.replace(".", "{,}") if hu else s

def values(hu):
    S = lambda x, nd=2: sci(x, nd, hu)
    P = lambda x, nd=2: num(x, nd, hu)
    v = {"AY_CASS": S(N["cassini"]["alphaY_cap"], 17), "AY_CASS_SHORT": S(N["cassini"]["alphaY_cap"], 4),
         "B_CASS": S(N["cassini"]["b_2sigma"], 2), "CASS_Z": P(N["cassini"]["sigma_units_from_GR"], 2),
         "B_R1": S(N["r1_placeholder"]["one_minus_gamma"], 3), "AU": S(N["constants"]["AU_m"], 4),
         "SWIN_C": S(N["decision_rule"]["outcome1_window_exists_if"]["vs_cassini_cap_sigma_gamma_max"], 3),
         "SWIN_S": S(N["decision_rule"]["outcome1_window_exists_if"]["pulsar_compatible_sigma_gamma_max"], 3),
         "SPAN_LO": S(SPAN["lowest"], 3), "SPAN_HI": S(SPAN["highest"], 3)}
    for k, pre in [("std_R271_all", "STD"), ("std_R271_noH4", "STDNH"), ("std_R384_all", "STD384"), ("std_R384_noH4", "STD384NH"),
                   ("cons_C384_all", "CONS"), ("cons_C384_noH4", "CONSNH")]:
        c = CAPS[k]
        v[pre + "_B"] = S(c["one_minus_gamma"], 3); v[pre + "_AY"] = S(c["alphaY"], 3)
        v[pre + "_W"] = S(c["omegaBD_min"], 4); v[pre + "_R"] = P(CMP[k]["ratio_to_r1_placeholder"], 3)
        v[pre + "_RC"] = P(CMP[k]["ratio_to_cassini"], 3)
    # caps table
    rows = ""
    spec = [("CASS", None), ("R1", None), ("STD", "std_R271_all"), ("STDNH", "std_R271_noH4"), ("STD384", "std_R384_all"),
            ("STD384NH", "std_R384_noH4"), ("CONS", "cons_C384_all"), ("CONSNH", "cons_C384_noH4")]
    names = {"CASS": ("Cassini $2\\sigma$ (unconditional)", "Cassini $2\\sigma$ (feltétel nélkül)"),
             "R1": ("r1 placeholder (conditional Brans--Dicke)", "r1 helyettesítő (feltételes Brans--Dicke)"),
             "STD": ("6-pulsar standard, $\\Delta\\chi^2=2.71$, all 6 EOS", "6 pulzáros standard, $\\Delta\\chi^2=2{,}71$, mind a 6 EOS"),
             "STDNH": ("6-pulsar standard, $\\Delta\\chi^2=2.71$, without H4", "6 pulzáros standard, $\\Delta\\chi^2=2{,}71$, H4 nélkül"),
             "STD384": ("6-pulsar standard, $\\Delta\\chi^2=3.84$, all 6 EOS", "6 pulzáros standard, $\\Delta\\chi^2=3{,}84$, mind a 6 EOS"),
             "STD384NH": ("6-pulsar standard, $\\Delta\\chi^2=3.84$, without H4", "6 pulzáros standard, $\\Delta\\chi^2=3{,}84$, H4 nélkül"),
             "CONS": ("6-pulsar conservative C3.84, all 6 EOS", "6 pulzáros konzervatív C3,84, mind a 6 EOS"),
             "CONSNH": ("6-pulsar conservative C3.84, without H4", "6 pulzáros konzervatív C3,84, H4 nélkül")}
    for key, ck in spec:
        if ck is None:
            if key == "CASS":
                b, aY, eos = N["cassini"]["b_2sigma"], N["cassini"]["alphaY_cap"], "--"
                w = 1 / b - 2; r1 = b / N["r1_placeholder"]["one_minus_gamma"]
            else:
                b = N["r1_placeholder"]["one_minus_gamma"]; aY = 4 * 3.141592653589793 * b / (2 - b); eos = "--"
                w = 1 / b - 2; r1 = 1.0
        else:
            c = CAPS[ck]; b, aY, eos, w = c["one_minus_gamma"], c["alphaY"], c["eos"], c["omegaBD_min"]
            r1 = CMP[ck]["ratio_to_r1_placeholder"]
        rows += r"%s & %s & $%s$ & $%s$ & $%s$ & $%s$\\" % (names[key][1 if hu else 0], eos, S(b, 3), S(aY, 3), S(w, 4), P(r1, 3)) + "\n"
    v["CAP_ROWS"] = rows
    # range table
    rr = ""
    for rid, en, hun in [("earth_mean", "Earth (mean)", "Föld (átlag)"), ("lab_granite", "laboratory granite", "laboratóriumi gránit"),
                         ("sun_mean", "Sun (mean)", "Nap (átlag)"), ("interplanetary_1AU", "interplanetary, 1 AU", "bolygóközi, 1 CsE")]:
        r = RNG[rid]
        rr += r"%s & $%s$ & $%s$ & $%s$ & $%s$\\" % (hun if hu else en, S(r["rho_kg_m3"], 4), S(r["lambda_min_cassini_m"], 3),
                                                  S(r["lambda_min_std_m"], 3), S(r["lambda_min_cons_m"], 3)) + "\n"
    v["RANGE_ROWS"] = rr
    # S/N table
    sr = ""
    for sid, key in [("DMC2020", "DMC20"), ("IESS2021", "I21"), ("MIL2002", "M02"), ("IMP2017_ALL", "I17a"), ("DIS2021_LO", "dS21 lo"),
                     ("IMP2017_ONE", "I17b"), ("DIS2021_HI", "dS21 hi")]:
        r = SN[sid]
        sr += r"%s & $%s$ & $%s$ & %s & %s & %s & %s & %s\\" % (key, S(r["sigma_gamma"], 2), S(r["three_sigma"], 2),
             P(r["SN_cassini"], 2), P(r["SN_cons_C384_all"], 2), P(r["SN_cons_C384_noH4"], 2), P(r["SN_std_R271_all"], 2), P(r["SN_std_R271_noH4"], 2)) + "\n"
    v["SN_ROWS"] = sr
    return v

def CASS_ZETA(b): return b / 2

HEAD = r"""\documentclass[9.5pt,a4paper]{extarticle}
\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}\usepackage{lmodern}
\usepackage[@BABEL@]{babel}
\usepackage[margin=15mm,top=13mm,bottom=16mm]{geometry}
\usepackage{graphicx,booktabs,tabularx,xcolor,amsmath,amssymb,fancyhdr,enumitem,microtype}
\usepackage[hidelinks,pdftitle={@PDFTITLE@},pdfauthor={@PDFAUTHOR@}]{hyperref}
\setlist{itemsep=1pt,topsep=2pt,leftmargin=14pt}
\setlength{\parindent}{0pt}\setlength{\parskip}{2.5pt}
\pagestyle{fancy}\fancyhf{}\renewcommand{\headrulewidth}{0pt}
\fancyfoot[C]{\resizebox{\linewidth}{!}{\fontsize{6.2}{7}\selectfont @FOOT@}}\fancyhead[R]{\scriptsize\thepage}
\newcommand{\gh}{\hat\gamma}
\newcommand{\qo}{\textquotedblleft}\newcommand{\qc}{\textquotedblright{}}
\begin{document}
"""
EN = HEAD.replace("@BABEL@", "english").replace("@PDFTITLE@", "Pre-registered BepiColombo PPN gamma prediction (TAL H-noV), revision r2").replace("@PDFAUTHOR@", "David Szabolcsi") \
  .replace("@FOOT@", r"\copyright{} 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.") + r"""
{\Large\bfseries Pre-registered prediction of the PPN parameter $\gamma$ for BepiColombo MORE: the long-range TAL H-noV branch (revision r2)}\\[2pt]
{\small Pre-registration r2 · 2026-12-13 (UTC) · research computation, not peer reviewed · nothing uploaded at the time of writing}\\
{\small Author: David Szabolcsi (ORCID: 0009-0005-6300-074X)}

\medskip
\noindent\fbox{\parbox{0.975\linewidth}{\small
\textbf{Revision note (r1 $\to$ r2).} r1 used a \emph{conditional} Brans--Dicke placeholder for the strong-field cap: $1-\gamma\le @B_R1@$, taken from PSR J0337+1715 ($\omega_{\rm BD}>140\,000$) under the assumption that TAL neutron stars behave like Brans--Dicke stars. Step A (TAL neutron-star scalar sensitivity and the joint 6-pulsar bound, same date) derived TAL's own neutron-star sensitivities for 6 equations of state and combined 6 published pulsar systems. r2 replaces the placeholder with these derived caps: standard $1-\gamma\le @STD_B@$ (all 6 EOS) and conservative $1-\gamma\le @CONS_B@$. The standard cap is $@STD_R@\times$ the placeholder ($@STDNH_R@\times$ without H4), so the derivation confirms the placeholder in size but rests it on TAL's own strong-field calculation. The sign prediction, the Cassini cap, the 4 outcomes, the citations and the validity limits are unchanged from r1.
\textbf{Prediction (r2):} $\gamma<1$ strictly; $0<1-\gamma\le @B_CASS@$ (unconditional, Cassini); $0<1-\gamma\le @STD_B@$ (TAL 6-pulsar standard) and $\le @CONS_B@$ (TAL 6-pulsar conservative, the robust upper ceiling).
\textbf{Honest status:} r1 was prepared before the author knew any MORE $\gamma$ estimate; Step A, and therefore r2, was computed afterwards on the same day, still before any published MORE $\gamma$ result is known to the author. The date is the preparation date; the binding public timestamp is the deposit date at the repository chosen by the author. Web searches on 2026-12-13 found no published MORE $\gamma$ estimate. Cruise-phase solar-conjunction tracking since 2021 exists in the MORE archive and is not accessible to the author; the orbital science phase starts in April 2027 (ESA).}}

\section*{1. Convention and the exact TAL map}
On the long-range H-noV branch (no bare mass, no $\xi R$ term) the TAL scalar is the Damour--Esposito-F\`arese theory with
\begin{equation}
\alpha_0=-\sqrt{\alpha_Y/4\pi},\qquad \beta_0=0,\qquad \zeta=\frac{\alpha_Y}{4\pi+\alpha_Y},\qquad 1-\gamma=2\zeta=\frac{2\alpha_Y}{\alpha_Y+4\pi},\qquad \lambda=\frac{c}{\sqrt{\alpha_Y\,G\,\rho}},
\end{equation}
equivalently Jordan--Fierz--Brans--Dicke with $\omega_{\rm BD}=1/(2\zeta)-2$; $\alpha=\alpha_Y/4\pi$ in $V=-\frac{Gm_1m_2}{r}(1+\alpha e^{-r/\lambda})$. SI units; $G$, $c$ CODATA 2018. The Cassini one-sided $2\sigma$ reading $b=2\times2.3\times10^{-5}-2.1\times10^{-5}=@B_CASS@$ gives $\alpha_Y^*=@AY_CASS@$ (as in r1).
\begin{center}\small\setlength{\tabcolsep}{5pt}
\begin{tabular}{@{}lrrrr@{}}\toprule
medium & $\rho$ [kg\,m$^{-3}$] & $\lambda_{\min}$ (Cassini) [m] & $\lambda_{\min}$ (6-pulsar std) [m] & $\lambda_{\min}$ (6-pulsar cons.) [m]\\\midrule
@RANGE_ROWS@\bottomrule\end{tabular}\end{center}
{\small Table 1. H-noV range at each cap ($1\,\mathrm{AU}=@AU@$ m). $\lambda\gg1$ AU everywhere, so Solar-System light bending probes the long-range limit, under the r2 operational assumption ($e^{-\phi}\approx1$, homogeneous density), not for a variable-density screened solution.}

\section*{2. Caps on $1-\gamma$ (Step A cross-reference)}
\begin{center}\footnotesize\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}llrrrr@{}}\toprule
cap & EOS & $1-\gamma\le$ & $\alpha_Y\le$ & $\omega_{\rm BD}\ge$ & $\div$ r1 placeholder\\\midrule
@CAP_ROWS@\bottomrule\end{tabular}\end{center}
{\small Table 2. Caps used in r2. The 6-pulsar caps are read from Step A (\texttt{inputs/tal\_pulsar\_numbers.json}, \texttt{joint\_EOS\_robust}) and checked against \texttt{inputs/pulsar\_bounds\_summary.csv}; \qo EOS\qc{} is the weakest equation of state for that cap. Standard = profile likelihood with the physical boundary $\alpha_Y\ge0$; conservative C3.84 = $\max(\hat\zeta,0)+1.96\,\sigma_\zeta$ with masses at $-1\sigma$ and white-dwarf sensitivities at their upper values, i.e.\ no credit for the favourable sign of the J0337+1715 best fit. EOS span of the standard $\Delta\chi^2=2.71$ cap: $@SPAN_LO@$ (APR4) to $@SPAN_HI@$ (H4).}

The standard cap ($@STD_B@$) benefits from the favourable sign of the J0337+1715 measurement, $\Delta=(+0.5\pm1.8)\times10^{-6}$, which lies on the side opposite to a scalar signal. The conservative cap ($@CONS_B@$) removes that credit and is therefore the robust upper ceiling used in the outcome labels below.

\section*{3. Pre-registered prediction (H-noV branch, r2)}
\begin{enumerate}[label=\textbf{P\arabic*.}]
\item \textbf{Sign:} $\gamma<1$ strictly.
\item \textbf{Size, unconditional (Cassini $2\sigma$):} $0<1-\gamma\le @B_CASS@$, i.e.\ $\alpha_Y\le@AY_CASS_SHORT@$.
\item \textbf{Size, TAL 6-pulsar standard ($\Delta\chi^2=2.71$):} $0<1-\gamma\le @STD_B@$ (all 6 EOS; $@STDNH_B@$ without H4).
\item \textbf{Size, TAL 6-pulsar conservative (C3.84), robust ceiling:} $0<1-\gamma\le @CONS_B@$ (all 6 EOS; $@CONSNH_B@$ without H4).
\end{enumerate}

\section*{4. Falsification and decision protocol}
Let $\gh\pm\sigma_\gamma$ be the first $\gamma$ result published by the BepiColombo MORE team ($\sigma_\gamma$ as reported; if only a 95\% half-width is given, $\sigma_\gamma=$ half-width$/1.96$). Put $d=1-\gh$. Boundaries are inclusive; the point estimate is compared; later results are updates and do not reclassify the first one.
\begin{center}\small\renewcommand{\arraystretch}{1.08}
\begin{tabularx}{\linewidth}{@{}c>{\raggedright}p{40mm}X@{}}\toprule
\# & condition & reading\\\midrule
1 & $3\sigma_\gamma\le d\le @B_CASS@$ & Positive support for the TAL H-noV sign and range; only a necessary consistency pass, since $\gamma<1$ is shared with massless Brans--Dicke and other scalar--tensor theories. Label: (a) $d\le @STD_B@$: pulsar-compatible; (b) $@STD_B@<d\le @CONS_B@$: between the standard and conservative 6-pulsar caps; (c) $d>@CONS_B@$: above the conservative 6-pulsar cap, in tension with the Step A bound.\\
2 & $\gh-1\ge3\sigma_\gamma$ & Wrong-sign falsification of the attractive long-range scalar H-noV branch.\\
3 & $|\gh-1|<3\sigma_\gamma$ & Null result: no detection, TAL not falsified. Tighter limit $\alpha_Y\le4\pi b/(2-b)$, $b=(1-\gh)+2\sigma_\gamma$ (r1 Cassini rule).\\
4 & $d\ge3\sigma_\gamma$ and $d>@B_CASS@$ & Right sign but size above the Cassini cap (kept so that the four cases are exhaustive): not producible by the long-range H-noV coupling; no TAL claim.\\\bottomrule
\end{tabularx}\end{center}
{\small Table 3. Pre-registered outcomes, r2. Outcome 1 exists only for $\sigma_\gamma\le@SWIN_C@$; its pulsar-compatible label (a) only for $\sigma_\gamma\le@SWIN_S@$.}

\begin{center}\footnotesize\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}lrrrrrrr@{}}\toprule
key & $\sigma_\gamma$ & $3\sigma_\gamma$ & Cassini cap & cons.\ (all) & cons.\ (no H4) & std (all) & std (no H4)\\\midrule
@SN_ROWS@\bottomrule\end{tabular}\end{center}
{\small Table 4. Projected MORE S/N = cap on $1-\gamma$ divided by $\sigma_\gamma$, for the published simulated $\sigma_\gamma$ (illustration; the protocol uses the reported $\sigma_\gamma$). Keys: DMC20 = De Marchi \& Cascioli 2020 ($1.0\times10^{-6}$); I21 = Iess et al.\ 2021 ($1.2\times10^{-6}$); M02 = Milani et al.\ 2002 ($2.0\times10^{-6}$); I17a/I17b = Imperi \& Iess 2017 ($2.5\times10^{-6}$ / $6.2\times10^{-6}$); dS21 = di Stefano et al.\ 2021 ($6$--$13\times10^{-6}$). At the standard cap, S/N $\ge3$ only for $\sigma_\gamma\lesssim2.5\times10^{-6}$.}

\begin{center}\includegraphics[width=0.97\linewidth]{fig_bepicolombo_prereg_r2.png}\end{center}
{\small \textbf{Fig.\,1.} A: $\gamma-1$ number line with the Cassini cap, the TAL 6-pulsar conservative cap, the standard cap with its EOS band, the r1 placeholder, Cassini 2003 and two MORE projections drawn on GR for scale. B: projected S/N at each cap versus the published MORE $\sigma_\gamma$ projections.}

\section*{5. Validity limits, distinguishability and sources}
\begin{itemize}
\item Conditional on the r2 operational long-range PPN assumption; no present detection is claimed (Cassini is $+@CASS_Z@\sigma$ on the $\gamma>1$ side); TAL is not claimed to be true.
\item The 6-pulsar caps inherit the Step A assumptions: Gaussian independent likelihoods, leading-order dipole formula, published GR-based masses, six EOSs rather than an EOS posterior, H4 kept as the stiff extreme; the bounds hold on the H-noV branch where the scalar is effectively massless for all six systems.
\item $\gamma<1$ cannot separate TAL H-noV from a massless Brans--Dicke scalar with the same $1-\gamma$; the TAL-specific content is the density-set range $\lambda$.
\item The MORE $\sigma_\gamma$ values are published simulations, not measurements.
\item Sources: Bertotti, Iess \& Tortora, Nature \textbf{425}, 374--376 (2003), doi:10.1038/nature01997; Voisin et al., A\&A \textbf{638}, A24 (2020), doi:10.1051/0004-6361/202038104; Milani et al., PRD \textbf{66}, 082001 (2002), doi:10.1103/PhysRevD.66.082001; De Marchi \& Cascioli, CQG \textbf{37}, 095007 (2020), doi:10.1088/1361-6382/ab6ae0; Iess et al., SSR \textbf{217}, 21 (2021), doi:10.1007/s11214-021-00800-3; Imperi \& Iess, CQG \textbf{34}, 075002 (2017), doi:10.1088/1361-6382/aa606d; di Stefano, Cappuccio \& Iess, CQG \textbf{38}, 055002 (2021), doi:10.1088/1361-6382/abd301; Step A pulsar inputs: Freire et al.\ 2012 (MNRAS 423, 3328), Antoniadis et al.\ 2013 (Science 340, 1233232), Guo et al.\ 2021 (A\&A 654, A16), Liu et al.\ 2020 (MNRAS 499, 2276), Kramer et al.\ 2021 (PRX 11, 041050); ESA BepiColombo arrival pages (21 Nov and 10 Dec 2026); r2 exclusion-map package doi:10.5281/zenodo.23964973. Files: \texttt{bepicolombo\_prereg\_r2.py} (\texttt{--check}: byte-by-byte), \texttt{inputs/}, \texttt{build\_docs\_r2.py}, \texttt{SHA256SUMS}.
\end{itemize}
"""
EN += "\n\\end{document}\n"

HU = HEAD.replace("@BABEL@", "magyar").replace("@PDFTITLE@", "Előzetesen regisztrált BepiColombo PPN gamma jóslat (TAL H-noV), r2 változat").replace("@PDFAUTHOR@", "Szabolcsi Dávid") \
  .replace("@FOOT@", r"\copyright{} 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.") + r"""
{\Large\bfseries Előzetesen regisztrált jóslat a $\gamma$ PPN-paraméterre a BepiColombo MORE-hoz: a hosszú hatótávú TAL H-noV ág (r2 változat)}\\[2pt]
{\small Előzetes regisztráció r2 · 2026-12-13 (UTC) · kutatási számítás, nem lektorált · az írás időpontjában semmi nincs feltöltve}\\
{\small Szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)}

\medskip
\noindent\fbox{\parbox{0.975\linewidth}{\small
\textbf{Változtatási megjegyzés (r1 $\to$ r2).} Az r1 az erős terű korláthoz \emph{feltételes} Brans--Dicke helyettesítő értéket használt: $1-\gamma\le @B_R1@$, a PSR J0337+1715 alapján ($\omega_{\rm BD}>140\,000$), azzal a feltevéssel, hogy a TAL neutroncsillagai Brans--Dicke-csillagként viselkednek. Az A lépés (a TAL neutroncsillag skalár-érzékenysége és a közös 6 pulzáros korlát, ugyanaznap) 6 állapotegyenletre levezette a TAL saját neutroncsillag-érzékenységeit, és 6 publikált pulzárrendszert vont össze. Az r2 a helyettesítő értéket ezekkel a levezetett korlátokkal váltja fel: standard $1-\gamma\le @STD_B@$ (mind a 6 EOS) és konzervatív $1-\gamma\le @CONS_B@$. A standard korlát a helyettesítő érték $@STD_R@$-szerese (H4 nélkül $@STDNH_R@$-szerese), így a levezetés nagyságrendben megerősíti a helyettesítő értéket, de már a TAL saját erős terű számítására alapozza. Az előjel-jóslat, a Cassini-korlát, a 4 kimenetel, a hivatkozások és az érvényességi határok az r1-hez képest változatlanok.
\textbf{Jóslat (r2):} szigorúan $\gamma<1$; $0<1-\gamma\le @B_CASS@$ (feltétel nélkül, Cassini); $0<1-\gamma\le @STD_B@$ (TAL 6 pulzáros standard) és $\le @CONS_B@$ (TAL 6 pulzáros konzervatív, a robusztus felső plafon).
\textbf{Őszinte státusz:} az r1 azelőtt készült, hogy a szerző bármilyen MORE-$\gamma$ becslést ismert volna; az A lépés, és így az r2, ugyanazon a napon, később készült, de továbbra is azelőtt, hogy a szerző bármilyen megjelent MORE-$\gamma$ eredményt ismerne. A dátum az előkészítés napja; a kötelező nyilvános időbélyeg a szerző által választott tárolóba történő feltöltés dátuma. 2026-12-13-án webes keresésekkel nem találtunk megjelent MORE-$\gamma$ becslést. A 2021 óta tartó repülés közbeni napkonjunkciós követési adatok a MORE archívumában vannak, a szerző számára nem hozzáférhetők; a keringési tudományos szakasz 2027 áprilisában indul (ESA).}}

\section*{1. Jelölés és a pontos TAL-leképezés}
A hosszú hatótávú H-noV ágon (csupasz tömeg és $\xi R$ tag nélkül) a TAL skalárja a Damour--Esposito-F\`arese elmélet:
\begin{equation}
\alpha_0=-\sqrt{\alpha_Y/4\pi},\qquad \beta_0=0,\qquad \zeta=\frac{\alpha_Y}{4\pi+\alpha_Y},\qquad 1-\gamma=2\zeta=\frac{2\alpha_Y}{\alpha_Y+4\pi},\qquad \lambda=\frac{c}{\sqrt{\alpha_Y\,G\,\rho}},
\end{equation}
ami egyenértékű a Jordan--Fierz--Brans--Dicke elmélettel, $\omega_{\rm BD}=1/(2\zeta)-2$; $\alpha=\alpha_Y/4\pi$ a $V=-\frac{Gm_1m_2}{r}(1+\alpha e^{-r/\lambda})$ képletben. SI-egységek; $G$, $c$ CODATA 2018. A Cassini egyoldali $2\sigma$-s értéke $b=2\times2{,}3\times10^{-5}-2{,}1\times10^{-5}=@B_CASS@$, ebből $\alpha_Y^*=@AY_CASS@$ (mint az r1-ben).
\begin{center}\small\setlength{\tabcolsep}{5pt}
\begin{tabular}{@{}lrrrr@{}}\toprule
közeg & $\rho$ [kg\,m$^{-3}$] & $\lambda_{\min}$ (Cassini) [m] & $\lambda_{\min}$ (6 pulzáros std) [m] & $\lambda_{\min}$ (6 pulzáros konz.) [m]\\\midrule
@RANGE_ROWS@\bottomrule\end{tabular}\end{center}
{\small 1. táblázat. A H-noV hatótáv az egyes korlátoknál ($1\,\mathrm{CsE}=@AU@$ m). $\lambda\gg1$ CsE mindenhol, így a naprendszeri fényelhajlás a hosszú hatótávú határesetet méri, az r2 működési feltevés ($e^{-\phi}\approx1$, homogén sűrűség) mellett, nem változó sűrűségű, árnyékolt megoldásra.}

\section*{2. Az $1-\gamma$ korlátai (az A lépésre hivatkozva)}
\begin{center}\footnotesize\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}llrrrr@{}}\toprule
korlát & EOS & $1-\gamma\le$ & $\alpha_Y\le$ & $\omega_{\rm BD}\ge$ & $\div$ r1 helyettesítő\\\midrule
@CAP_ROWS@\bottomrule\end{tabular}\end{center}
{\small 2. táblázat. Az r2-ben használt korlátok. A 6 pulzáros korlátokat az A lépésből olvassuk (\texttt{inputs/tal\_pulsar\_numbers.json}, \texttt{joint\_EOS\_robust}), és összevetjük az \texttt{inputs/pulsar\_bounds\_summary.csv} fájllal; az \qo EOS\qc{} oszlop az adott korlát leggyengébb állapotegyenlete. Standard = profil-likelihood a fizikai $\alpha_Y\ge0$ határral; konzervatív C3,84 = $\max(\hat\zeta,0)+1{,}96\,\sigma_\zeta$, a tömegek $-1\sigma$-nál és a fehér törpe érzékenységek a felső értékükön, vagyis a J0337+1715 legjobb illesztésének kedvező előjele nélkül. A standard $\Delta\chi^2=2{,}71$ korlát EOS-tartománya: $@SPAN_LO@$ (APR4) – $@SPAN_HI@$ (H4).}

A standard korlát ($@STD_B@$) kihasználja a J0337+1715 mérés, $\Delta=(+0{,}5\pm1{,}8)\times10^{-6}$, kedvező előjelét, amely a skalárjel felőli oldallal ellentétes oldalon van. A konzervatív korlát ($@CONS_B@$) ezt a kedvezményt nem számítja be, ezért ez a robusztus felső plafon, amelyet az alábbi kimeneteli címkék használnak.

\section*{3. Előzetesen regisztrált jóslat (H-noV ág, r2)}
\begin{enumerate}[label=\textbf{P\arabic*.}]
\item \textbf{Előjel:} szigorúan $\gamma<1$.
\item \textbf{Nagyság, feltétel nélkül (Cassini $2\sigma$):} $0<1-\gamma\le @B_CASS@$, azaz $\alpha_Y\le@AY_CASS_SHORT@$.
\item \textbf{Nagyság, TAL 6 pulzáros standard ($\Delta\chi^2=2{,}71$):} $0<1-\gamma\le @STD_B@$ (mind a 6 EOS; H4 nélkül $@STDNH_B@$).
\item \textbf{Nagyság, TAL 6 pulzáros konzervatív (C3,84), robusztus plafon:} $0<1-\gamma\le @CONS_B@$ (mind a 6 EOS; H4 nélkül $@CONSNH_B@$).
\end{enumerate}

\section*{4. Hamisíthatósági és döntési protokoll}
Legyen $\gh\pm\sigma_\gamma$ a BepiColombo MORE csapat által elsőként közölt $\gamma$ eredmény ($\sigma_\gamma$ a közölt érték; ha csak 95\%-os félszélesség adott, $\sigma_\gamma=$ félszélesség$/1{,}96$). Legyen $d=1-\gh$. A határok zártak; a pontbecslést hasonlítjuk; a későbbi eredmények frissítésként szerepelnek, az elsőt nem osztályozzák át.
\begin{center}\small\renewcommand{\arraystretch}{1.08}
\begin{tabularx}{\linewidth}{@{}c>{\raggedright}p{40mm}X@{}}\toprule
\# & feltétel & értelmezés\\\midrule
1 & $3\sigma_\gamma\le d\le @B_CASS@$ & Pozitív támogatás a TAL H-noV előjelének és tartományának; csak szükséges konzisztencia-próba, mert a $\gamma<1$ közös a tömeg nélküli Brans--Dicke és más skalár--tenzor elméletekkel. Címke: (a) $d\le @STD_B@$: a pulzárkorláttal összefér; (b) $@STD_B@<d\le @CONS_B@$: a standard és a konzervatív 6 pulzáros korlát között; (c) $d>@CONS_B@$: a konzervatív 6 pulzáros korlát fölött, feszültségben az A lépés korlátjával.\\
2 & $\gh-1\ge3\sigma_\gamma$ & Rossz előjelű cáfolata a vonzó, hosszú hatótávú skalár H-noV ágnak.\\
3 & $|\gh-1|<3\sigma_\gamma$ & Nulleredmény: nincs kimutatás, a TAL nincs cáfolva. Szigorúbb korlát: $\alpha_Y\le4\pi b/(2-b)$, $b=(1-\gh)+2\sigma_\gamma$ (az r1 Cassini-szabály).\\
4 & $d\ge3\sigma_\gamma$ és $d>@B_CASS@$ & Jó előjel, de a nagyság a Cassini-korlát fölött van (azért maradt bent, hogy a négy eset minden lehetőséget lefedjen): a hosszú hatótávú H-noV csatolás ezt nem tudja előállítani; TAL-állítást nem teszünk.\\\bottomrule
\end{tabularx}\end{center}
{\small 3. táblázat. Előzetesen regisztrált kimenetelek, r2. Az 1. kimenetel csak $\sigma_\gamma\le@SWIN_C@$ esetén létezik; a pulzárkorláttal összeférő (a) címke csak $\sigma_\gamma\le@SWIN_S@$ esetén.}"""
HU += r"""
\begin{center}\footnotesize\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}lrrrrrrr@{}}\toprule
kulcs & $\sigma_\gamma$ & $3\sigma_\gamma$ & Cassini-korlát & konz.\ (mind) & konz.\ (H4 nélkül) & std (mind) & std (H4 nélkül)\\\midrule
@SN_ROWS@\bottomrule\end{tabular}\end{center}
{\small 4. táblázat. Tervezett MORE S/N = az $1-\gamma$ korlátja osztva $\sigma_\gamma$-val, a megjelent szimulált $\sigma_\gamma$ értékekre (szemléltetés; a protokoll a közölt $\sigma_\gamma$-t használja). Kulcsok: DMC20 = De Marchi \& Cascioli 2020 ($1{,}0\times10^{-6}$); I21 = Iess és mások 2021 ($1{,}2\times10^{-6}$); M02 = Milani és mások 2002 ($2{,}0\times10^{-6}$); I17a/I17b = Imperi \& Iess 2017 ($2{,}5\times10^{-6}$ / $6{,}2\times10^{-6}$); dS21 = di Stefano és mások 2021 ($6$--$13\times10^{-6}$). A standard korlátnál S/N $\ge3$ csak $\sigma_\gamma\lesssim2{,}5\times10^{-6}$ esetén.}

\begin{center}\includegraphics[width=0.97\linewidth]{fig_bepicolombo_prereg_r2.png}\end{center}
{\small \textbf{1. ábra} (angol feliratokkal). A: a $\gamma-1$ számegyenes a Cassini-korláttal, a TAL 6 pulzáros konzervatív korláttal, a standard korláttal és EOS-sávjával, az r1 helyettesítő értékkel, a Cassini 2003 eredménnyel és két MORE-tervezéssel, amelyek a méretarány kedvéért a GR köré vannak rajzolva. B: a tervezett S/N az egyes korlátoknál a megjelent MORE $\sigma_\gamma$ tervezések függvényében.}

\section*{5. Érvényességi határok, megkülönböztethetőség és források}
\begin{itemize}
\item Az r2 működési hosszú hatótávú PPN feltevéshez kötött; jelenlegi kimutatást nem állítunk (a Cassini $+@CASS_Z@\sigma$-ra van a $\gamma>1$ oldalon); nem állítjuk, hogy a TAL igaz.
\item A 6 pulzáros korlátok öröklik az A lépés feltevéseit: Gauss-féle független likelihoodok, vezető rendű dipólképlet, publikált GR-alapú tömegek, hat EOS az EOS-poszterior helyett, a H4 mint merev szélső eset megtartva; a korlátok a H-noV ágon érvényesek, ahol a skalár mind a hat rendszerre gyakorlatilag tömeg nélküli.
\item A $\gamma<1$ nem választja szét a TAL H-noV-t egy azonos $1-\gamma$-jú, tömeg nélküli Brans--Dicke skalártól; a TAL-specifikus tartalom a sűrűség által kijelölt $\lambda$ hatótáv.
\item A MORE $\sigma_\gamma$ értékek megjelent szimulációk, nem mérések.
\item Források: Bertotti, Iess \& Tortora, Nature \textbf{425}, 374--376 (2003), doi:10.1038/nature01997; Voisin és mások, A\&A \textbf{638}, A24 (2020), doi:10.1051/0004-6361/202038104; Milani és mások, PRD \textbf{66}, 082001 (2002), doi:10.1103/PhysRevD.66.082001; De Marchi \& Cascioli, CQG \textbf{37}, 095007 (2020), doi:10.1088/1361-6382/ab6ae0; Iess és mások, SSR \textbf{217}, 21 (2021), doi:10.1007/s11214-021-00800-3; Imperi \& Iess, CQG \textbf{34}, 075002 (2017), doi:10.1088/1361-6382/aa606d; di Stefano, Cappuccio \& Iess, CQG \textbf{38}, 055002 (2021), doi:10.1088/1361-6382/abd301; az A lépés pulzárbemenetei: Freire és mások 2012 (MNRAS 423, 3328), Antoniadis és mások 2013 (Science 340, 1233232), Guo és mások 2021 (A\&A 654, A16), Liu és mások 2020 (MNRAS 499, 2276), Kramer és mások 2021 (PRX 11, 041050); ESA BepiColombo érkezési oldalak (2026. nov.\ 21. és dec.\ 10.); r2 kizárási térkép csomag doi:10.5281/zenodo.23964973. Fájlok: \texttt{bepicolombo\_prereg\_r2.py} (\texttt{--check}: bájtonkénti összevetés), \texttt{inputs/}, \texttt{build\_docs\_r2.py}, \texttt{SHA256SUMS}.
\end{itemize}
"""
HU += "\n\\end{document}\n"

# fix the Hungarian table-3 caption that was left as a marker

def render(tpl, hu):
    v = values(hu)
    for k, val in v.items(): tpl = tpl.replace("@%s@" % k, val)
    left = re.findall(r"@[A-Z_0-9?]+@", tpl)
    assert not left, left
    return tpl

for lang, tpl, hu in (("EN", EN, False), ("HU", HU, True)):
    base = "prereg_BepiColombo_r2_%s" % lang
    open(os.path.join(HERE, base + ".tex"), "w", encoding="utf-8", newline="\n").write(render(tpl, hu))
    if "--no-pdf" in sys.argv: continue
    for _ in range(2):
        r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", base + ".tex"], cwd=HERE,
                           capture_output=True, text=True, encoding="utf-8", errors="replace")
        if r.returncode != 0:
            print(r.stdout[-3000:]); sys.exit(1)
    for ext in (".aux", ".log", ".out"):
        p = os.path.join(HERE, base + ext)
        if os.path.exists(p): os.remove(p)
print("built")
