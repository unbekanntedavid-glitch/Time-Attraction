#!/usr/bin/env python3
"""
Build bilingual (EN + HU) XeLaTeX PDFs for the v2 direct-BVP joint disformal TAL +
c_13 = 0 Einstein-aether (c_1, c_14, alpha_Y) parameter-space constraint study
directly from the verified JSON, 9/9 mutation log, and 2-panel PNG figure.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import json
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
DATA = json.loads((HERE / "tal_parameter_bounds_results.json").read_text(encoding="utf-8"))
MUT_LOG = (HERE / "TAL_PARAMETERTER_MUTATION_LOG_2026-12-26.txt").read_text(encoding="utf-8")

PDFS = {
    "EN": "TAL_Parameter_Space_Bounds_2026-12-26_EN.pdf",
    "HU": "TAL_Parameterter_Korlatok_2026-12-26_HU.pdf",
}

LIC = {
    "EN": "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.",
    "HU": "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.",
}


def tex_esc(s: str) -> str:
    return (
        s.replace("\\", r"\textbackslash{}")
        .replace("_", r"\_")
        .replace("%", r"\%")
        .replace("&", r"\&")
        .replace("#", r"\#")
        .replace("^", r"\textasciicircum{}")
        .replace("·", r"$\cdot$")
        .replace("—", "---")
    )


def fe(val: float, digits: int = 2, comma: bool = False) -> str:
    if val == 0.0:
        return "$0$"
    s = f"{val:.{digits}e}"
    mant, exp = s.split("e")
    if comma:
        mant = mant.replace(".", "{,}")
    return "$" + mant + r"\times 10^{" + str(int(exp)) + "}$"


def fnum(val: float, digits: int = 4, comma: bool = False) -> str:
    s = f"{val:.{digits}f}"
    if comma:
        s = s.replace(".", "{,}")
    return "$" + s + "$"


def parse_mutations() -> list[tuple[str, str, str, str]]:
    rows = []
    for line in MUT_LOG.splitlines():
        m = re.match(
            r"(\S+):\s+REJECTED_OK\s+\|\s+rc=(\d+)\s+\|\s+all_passed=(\S+)\s+\|\s+failed_gates=\[([^\]]*)\]\s+\|\s+(.*)",
            line.strip(),
        )
        if m:
            name, rc, ap, fg, desc = m.groups()
            rows.append((name, rc, ap, desc))
    return rows


def build_body(lang: str) -> str:
    eos_order = ["SLy4", "APR4", "MPA1", "H4"]
    comma = (lang == "HU")
    muts = parse_mutations()

    # Table 1: Three B01 direct-BVP controls on PSR J1738+0333
    t1_rows = []
    for eos in eos_order:
        eb = DATA["eos_bounds"][eos]
        c_ref = eb["b01_controls_j1738"]["original_reference_5e-6_4e-6"]
        c_hlv = eb["b01_controls_j1738"]["halved_counterexample_2p5e-6_2e-6"]
        c_srv = eb["b01_controls_j1738"]["new_surviving_benchmark_1e-5_4e-6"]
        db = eb["j1738_direct_bvp_bounds"]
        v_excl = r"\textbf{Excluded}" if lang == "EN" else r"\textbf{Kizárva}"
        v_pass = r"\textbf{Allowed}" if lang == "EN" else r"\textbf{Megengedett}"
        t1_rows.append(
            f"\\texttt{{{tex_esc(eos)}}} & "
            f"{fnum(c_ref['pdot_D_over_pdot_GR'], 4, comma)} ({v_excl}) & "
            f"{fnum(c_hlv['pdot_D_over_pdot_GR'], 4, comma)} ({v_excl}) & "
            f"\\textbf{{{fnum(c_srv['pdot_D_over_pdot_GR'], 4, comma)}}} ({v_pass}) & "
            f"{fe(db['c1_min_2sigma_at_c14_4e-6'], 3, comma)} & "
            f"{fe(db['c1_min_trunc95_at_c14_4e-6'], 3, comma)} \\\\"
        )

    # Table 2: Upstream reference Fisher scaling audit (1.80+1.20 Msun, 40 Mpc)
    t2_rows = []
    for eos in eos_order:
        eb = DATA["eos_bounds"][eos]
        et = eb["gw_fisher_reach_ref_audit"]["High_asym_1.80+1.20"]["detectors"]["ET-D"]
        ce = eb["gw_fisher_reach_ref_audit"]["High_asym_1.80+1.20"]["detectors"]["CE"]
        t2_rows.append(
            f"\\texttt{{{tex_esc(eos)}}} & "
            f"{fnum(et['rho_perp_ref_40Mpc_avg'], 3, comma)} & "
            f"{fnum(et['rho_perp_ref_40Mpc_opt'], 3, comma)} & "
            f"{fe(et['c1_1sigma_avg_40Mpc_ref_scale'], 3, comma)} & "
            f"{fe(et['c1_1sigma_opt_40Mpc_ref_scale'], 3, comma)} & "
            f"{fe(ce['c1_1sigma_avg_40Mpc_ref_scale'], 3, comma)} & "
            f"{fe(ce['c1_1sigma_opt_40Mpc_ref_scale'], 3, comma)} \\\\"
        )

    mut_rows = []
    for name, rc, ap, desc in muts:
        mut_rows.append(
            f"\\texttt{{{tex_esc(name)}}} & {rc} & \\texttt{{{tex_esc(ap)}}} & {tex_esc(desc)} \\\\"
        )

    t1 = "\n".join(t1_rows)
    t2 = "\n".join(t2_rows)
    tm = "\n".join(mut_rows)

    if lang == "EN":
        return (
            r"\section*{1. Direct-BVP Coupling-Dependent Scope, Exact $c_{13}=0$ Identities, and B01/B02 Corrections}" + "\n"
            r"We map the joint $(c_1, c_{14}, \alpha_Y)$ coupling space of the massless disformal Time Attraction Law (TAL) and $c_{13}=0$ Einstein--aether theory across four realistic piecewise-polytropic nuclear equations of state (\texttt{SLy4}, \texttt{APR4}, \texttt{MPA1}, \texttt{H4}) using direct boundary-value-problem (BVP) stellar sensitivities on the smooth coupling domain $c_{14} \ge 2\times 10^{-6}$, $c_1/c_{14}\in[1.02, 8.0]$ (448 boost-grid entries, 16 strictly held-out mid-grid validation stars with smooth-domain relative error $2.91\times 10^{-5}$--$9.86\times 10^{-4}$ for $\sigma_A$ and $5.65\times 10^{-12}$--$4.58\times 10^{-9}$ for $\alpha_A$; 34 non-positive $\sigma_A$ pole entries at $c_{14}\le 10^{-6}$ are excluded from spline extrapolation)." + "\n"
            r"\begin{itemize}\setlength{\itemsep}{1pt}\setlength{\parskip}{0pt}\setlength{\topsep}{1pt}" + "\n"
            r"\item \textbf{Exact $c_{13}=0$ identities and B02 conditional $c_2$ slice:} $c_T^2=1$ (GW170817/GRB 170817A); no-Cherenkov stability requires $c_V^2=c_1/c_{14}\ge 1$ and $c_S^2\ge 1$; PPN $\alpha_1^{\mathrm{ae}}=-4c_{14}$ (LLR $|\alpha_1|<10^{-4}$, Shao \& Wex 2012 $|\alpha_1|<4\times 10^{-5}$). Along the conditional strong-field preferred-frame slice $\hat{\alpha}_2<1.6\times 10^{-9}$ (Shao et al. 2013, CQG 30, 165019, DOI \texttt{10.1088/0264-9381/30/16/165019}, \texttt{arXiv:1307.2552}), $c_2$ is fixed on the $\alpha_2\simeq 0$ slice as a conditional prior, not a weak-field-to-strong-field equivalence claim. BBN requires $|G_{\mathrm{cosmo}}/G_N-1|\le 1/8$ and Cassini restricts $\alpha_Y<1.445\times 10^{-4}$." + "\n"
            r"\item \textbf{B01 direct-BVP pulsar audit (PSR J1738+0333, Freire et al. 2012, MNRAS 423, 3328):} Direct coupling-dependent BVP replaces fixed-sensitivity scaling. Both the original reference $(5.0\times 10^{-6}, 4.0\times 10^{-6})$ ($|\dot{P}_D/\dot{P}_{\mathrm{GR}}|=0.2152$--$0.2682$) and the earlier halved point $(2.5\times 10^{-6}, 2.0\times 10^{-6})$ ($0.2384$--$0.3161$) violate both $2\sigma$ ($0.18773$) and truncated-Gaussian 95\% CL ($0.21170$) across all 4 EOSs. Raising $c_1$ to the surviving benchmark $(1.0\times 10^{-5}, 4.0\times 10^{-6})$ reduces $|\dot{P}_D/\dot{P}_{\mathrm{GR}}|$ to $0.1217$--$0.1460$, passing both bounds across all 4 EOSs." + "\n"
            r"\item \textbf{S02 frozen-response disclosure:} The pure-EA curve ($\alpha_Y=0$) plotted for comparison keeps the $\sigma_A(c_1, c_{14})$ spline computed at fixed nonzero $\alpha_Y=4.70\times 10^{-5}$; it is a frozen-response / weak-coupling approximation, not a standalone pure-EA BVP branch solve." + "\n"
            r"\end{itemize}" + "\n"
            r"\section*{2. Direct-BVP PSR J1738+0333 Controls and Upstream Reference Fisher Scaling Audit}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lccccc}\toprule" + "\n"
            r"EOS & Ref $(5\times 10^{-6}, 4\times 10^{-6})$ & Halved $(2.5\times 10^{-6}, 2\times 10^{-6})$ & Surviving $(10^{-5}, 4\times 10^{-6})$ & $c_{1,\min}^{2\sigma}(c_{14}=4\times 10^{-6})$ & $c_{1,\min}^{\mathrm{tr95}}(c_{14}=4\times 10^{-6})$ \\\midrule" + "\n"
            + t1 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{Table 1: Direct-BVP PSR J1738+0333 $|\dot{P}_D/\dot{P}_{\mathrm{GR}}|$ across all four EOSs at the three B01 control points (thresholds: $0.18773$ at $2\sigma$, $0.21170$ at truncated-Gaussian 95\% CL) and minimum allowed $c_1$ along $c_{14}=4\times 10^{-6}$ on the smooth direct-BVP domain.}}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lcccccc}\toprule" + "\n"
            r"EOS & ET-D $\rho_\perp^{\mathrm{avg}}$ & ET-D $\rho_\perp^{\mathrm{opt}}$ & ET-D $c_1^{1\sigma,\mathrm{avg}}$ & ET-D $c_1^{1\sigma,\mathrm{opt}}$ & CE $c_1^{1\sigma,\mathrm{avg}}$ & CE $c_1^{1\sigma,\mathrm{opt}}$ \\\midrule" + "\n"
            + t2 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{Table 2: Upstream reference Fisher reproduction audit ($1.80+1.20\,M_\odot$, $40\,\mathrm{Mpc}$, module 04 reference scaling; maximum reproduction residual $\le 1.95\times 10^{-16}$). Direct 5-sensitivity BVP Fisher evaluations at the surviving $(1.0\times 10^{-5}, 4.0\times 10^{-6})$ benchmark are computed in module 06.}}" + "\n"
            r"\newpage" + "\n"
            r"\begin{center}\includegraphics[width=0.98\textwidth]{tal_parameter_bounds_contours.png}\end{center}" + "\n"
            r"\vspace{-4pt}{\scriptsize\textit{Figure 1: Direct-BVP $(c_1, c_{14})$ exclusion plane on the smooth domain ($c_{14}\ge 2\times 10^{-6}$, $c_1/c_{14}\in[1.02, 8.0]$): Cherenkov-unstable $c_{14}>c_1$ region, low-$c_{14}$ pole exclusion band, PSR J1738+0333 95\% CL direct-BVP contours (with the pure-EA curve marked as a frozen-response approximation), excluded reference and halved points, and the surviving $(1.0\times 10^{-5}, 4.0\times 10^{-6})$ benchmark.}}" + "\n"
            r"\section*{3. Automated Verification Gates (8/8 Passed) and Isolated Mutation Audit (9/9 Rejected)}" + "\n"
            r"{\scriptsize All 8 gates of \texttt{compute\_tal\_parameter\_bounds.py} pass (\texttt{all\_passed = True}, empty \texttt{stderr}, 0 NaN/Inf): \texttt{G1} exact $c_{13}=0$ PPN/speed identities; \texttt{G2} GR-null ($0.0$) and scalar/aether decoupling; \texttt{G3} quadratic dipole scaling; \texttt{G4} upstream Fisher reproduction ($\le 1.95\times 10^{-16}$); \texttt{G5} smooth-domain clamping ($c_{14}\ge 2\times 10^{-6}$, $c_1/c_{14}\in[1.02,8.0]$); \texttt{G6} Cherenkov/stability rejection; \texttt{G7} upstream diagnostic JSON \texttt{all\_passed} check; \texttt{G8} contour root residuals. All 9 isolated \texttt{/tmp} mutations (including \texttt{M09} production \texttt{RuntimeError} stale-JSON overwrite control) are rejected with non-zero exit and fresh \texttt{all\_passed = False}.}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lccl}\toprule" + "\n"
            r"Mutation & Exit & \texttt{all\_passed} & Injected fault \\\midrule" + "\n"
            + tm + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        )
    else:
        return (
            r"\section*{1. Közvetlen BVP csatolásfüggő hatókör, egzakt $c_{13}=0$ azonosságok és B01/B02 javítások}" + "\n"
            r"A tömegtelen diszformális Idővonzási Törvény (TAL) és a $c_{13}=0$ Einstein--éter elmélet közös $(c_1, c_{14}, \alpha_Y)$ csatolásterét négy realisztikus, szakaszonként politróp nukleáris állapotegyenletre (\texttt{SLy4}, \texttt{APR4}, \texttt{MPA1}, \texttt{H4}) közvetlen peremérték-feladatból (BVP) számolt csillagérzékenységekkel térképezzük fel a sima $c_{14} \ge 2\times 10^{-6}$, $c_1/c_{14}\in[1{,}02, 8{,}0]$ tartományon (448 boost-rácsbejegyzés, 16 szigorúan kizárt köztes validációs csillag $2{,}91\times 10^{-5}$--$9{,}86\times 10^{-4}$ $\sigma_A$ és $5{,}65\times 10^{-12}$--$4{,}58\times 10^{-9}$ $\alpha_A$ relatív hibával; a kis $c_{14}\le 10^{-6}$ tartomány 34 nempozitív $\sigma_A$ póluspontjára nem extrapolálunk)." + "\n"
            r"\begin{itemize}\setlength{\itemsep}{1pt}\setlength{\parskip}{0pt}\setlength{\topsep}{1pt}" + "\n"
            r"\item \textbf{Egzakt $c_{13}=0$ azonosságok és B02 feltételes $c_2$-szelet:} $c_T^2=1$ (GW170817/GRB 170817A); Cherenkov-stabilitás: $c_V^2=c_1/c_{14}\ge 1$, $c_S^2\ge 1$; PPN $\alpha_1^{\mathrm{ae}}=-4c_{14}$ (LLR $|\alpha_1|<10^{-4}$, Shao \& Wex 2012 $|\alpha_1|<4\times 10^{-5}$). Az erőstérbeli $\hat{\alpha}_2<1{,}6\times 10^{-9}$ korlát (Shao et al. 2013, CQG 30, 165019, DOI \texttt{10.1088/0264-9381/30/16/165019}, \texttt{arXiv:1307.2552}) mentén $c_2$ az $\alpha_2\simeq 0$ szeleten feltételes priorként rögzített (nem gyengetér--erőstér ekvivalenciaállítás). BBN: $|G_{\mathrm{cosmo}}/G_N-1|\le 1/8$; Cassini: $\alpha_Y<1{,}445\times 10^{-4}$." + "\n"
            r"\item \textbf{B01 közvetlen BVP pulzáraudit (PSR J1738+0333, Freire et al. 2012, MNRAS 423, 3328):} A közvetlen csatolásfüggő BVP felváltja a rögzített érzékenységű skálázást. Mind az eredeti $(5{,}0\times 10^{-6}, 4{,}0\times 10^{-6})$ referencia ($|\dot{P}_D/\dot{P}_{\mathrm{GR}}|=0{,}2152$--$0{,}2682$), mind a korábbi felezett $(2{,}5\times 10^{-6}, 2{,}0\times 10^{-6})$ pont ($0{,}2384$--$0{,}3161$) sérti a $2\sigma$ ($0{,}18773$) és a csonkolt Gauss 95\% CL ($0{,}21170$) korlátot mind a 4 EOS-en. A túlélő $(1{,}0\times 10^{-5}, 4{,}0\times 10^{-6})$ benchmark ($0{,}1217$--$0{,}1460$) mindkét korláton átmegy mind a 4 EOS-en." + "\n"
            r"\item \textbf{S02 fagyasztott-válaszú közelítés jelölése:} Az összehasonlításra rajzolt tiszta-EA görbe ($\alpha_Y=0$) megtartja a rögzített nemzérus $\alpha_Y=4{,}70\times 10^{-5}$ mellett számolt $\sigma_A$-spline-t; fagyasztott-válaszú/gyengecsatolású közelítés, nem önálló tiszta-EA BVP-ág." + "\n"
            r"\end{itemize}" + "\n"
            r"\section*{2. Közvetlen BVP PSR J1738+0333 kontrollok és referencia Fisher-skálázási audit}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lccccc}\toprule" + "\n"
            r"EOS & Ref $(5\times 10^{-6}, 4\times 10^{-6})$ & Felezett $(2{,}5\times 10^{-6}, 2\times 10^{-6})$ & Túlélő $(10^{-5}, 4\times 10^{-6})$ & $c_{1,\min}^{2\sigma}(c_{14}=4\times 10^{-6})$ & $c_{1,\min}^{\mathrm{tr95}}(c_{14}=4\times 10^{-6})$ \\\midrule" + "\n"
            + t1 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{1. táblázat: Közvetlen BVP PSR J1738+0333 $|\dot{P}_D/\dot{P}_{\mathrm{GR}}|$ értékek a három B01 kontrollponton (küszöbök: $0{,}18773$ $2\sigma$-nál, $0{,}21170$ csonkolt Gauss 95\% CL-nél) és a megengedett $c_1$ alsó határok a $c_{14}=4\times 10^{-6}$ szeleten.}}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lcccccc}\toprule" + "\n"
            r"EOS & ET-D $\rho_\perp^{\mathrm{avg}}$ & ET-D $\rho_\perp^{\mathrm{opt}}$ & ET-D $c_1^{1\sigma,\mathrm{avg}}$ & ET-D $c_1^{1\sigma,\mathrm{opt}}$ & CE $c_1^{1\sigma,\mathrm{avg}}$ & CE $c_1^{1\sigma,\mathrm{opt}}$ \\\midrule" + "\n"
            + t2 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{2. táblázat: A 04-es modul referencia Fisher-skálázásának reprodukciós auditja ($1{,}80+1{,}20\,M_\odot$, $40\,\mathrm{Mpc}$; legnagyobb eltérés $\le 1{,}95\times 10^{-16}$). A túlélő $(1{,}0\times 10^{-5}, 4{,}0\times 10^{-6})$ benchmark közvetlen 5-érzékenységes BVP Fisher-értékei a 06-os modulban szerepelnek.}}" + "\n"
            r"\newpage" + "\n"
            r"\begin{center}\includegraphics[width=0.98\textwidth]{tal_parameter_bounds_contours.png}\end{center}" + "\n"
            r"\vspace{-4pt}{\scriptsize\textit{1. ábra: Közvetlen BVP $(c_1, c_{14})$ kizárási sík a sima tartományon ($c_{14}\ge 2\times 10^{-6}$, $c_1/c_{14}\in[1{,}02, 8{,}0]$): Cherenkov-instabil $c_{14}>c_1$ tartomány, kis-$c_{14}$ póluskizárási sáv, PSR J1738+0333 95\% CL közvetlen BVP görbék (a tiszta-EA görbe fagyasztott-válaszú közelítésként jelölve), kizárt referencia- és felezett pontok, valamint a túlélő $(1{,}0\times 10^{-5}, 4{,}0\times 10^{-6})$ benchmark.}}" + "\n"
            r"\section*{3. Automatizált ellenőrzési kapuk (8/8 átment) és izolált mutációs audit (9/9 elutasítva)}" + "\n"
            r"{\scriptsize A \texttt{compute\_tal\_parameter\_bounds.py} mind a 8 kapuja átment (\texttt{all\_passed = True}, üres \texttt{stderr}, 0 NaN/Inf): \texttt{G1} egzakt $c_{13}=0$ PPN/sebesség azonosságok; \texttt{G2} GR-null ($0{,}0$) és skalár/éter szétcsatolás; \texttt{G3} kvadratikus dipólusskálázás; \texttt{G4} 04-es Fisher-reprodukció ($\le 1{,}95\times 10^{-16}$); \texttt{G5} sima tartomány ($c_{14}\ge 2\times 10^{-6}$, $c_1/c_{14}\in[1{,}02,8{,}0]$) határvédelem; \texttt{G6} Cherenkov/stabilitási elutasítás; \texttt{G7} diagnosztikai bemeneti \texttt{all\_passed} egyezés; \texttt{G8} kontúr-gyökkeresési reziduum. Mind a 9 izolált \texttt{/tmp} mutáció (benne az \texttt{M09} valós produkciós \texttt{RuntimeError} stale-JSON felülírási kontroll) elutasításra került nemzérus kilépéssel és friss \texttt{all\_passed = False} állapottal.}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lccl}\toprule" + "\n"
            r"Mutáció & Kilépés & \texttt{all\_passed} & Injektált hiba \\\midrule" + "\n"
            + tm + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        )


def compile_pdf(lang: str) -> None:
    lic = tex_esc(LIC[lang])
    if lang == "EN":
        title = r"Joint Disformal TAL + $c_{13}=0$ Einstein--Aether $(c_1, c_{14}, \alpha_Y)$ Parameter-Space Constraints (Direct-BVP v2)"
        author = "David Szabolcsi (ORCID: 0009-0005-6300-074X)"
        date = "December 26, 2026"
    else:
        title = r"Közös diszformális TAL + $c_{13}=0$ Einstein--éter $(c_1, c_{14}, \alpha_Y)$ paramétertér-korlátok (közvetlen BVP v2)"
        author = "Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)"
        date = "2026. december 26."

    pre = "\n".join([
        r"\documentclass[8.5pt,a4paper]{article}",
        r"\usepackage[margin=1.1cm,bottom=1.75cm,top=1.1cm,footskip=0.75cm]{geometry}",
        r"\usepackage{fontspec}",
        r"\setmainfont{DejaVu Serif}\setsansfont{DejaVu Sans}\setmonofont{DejaVu Sans Mono}",
        r"\usepackage{amsmath,amssymb,booktabs,array,calc,graphicx,fancyhdr,xcolor,tcolorbox,adjustbox}",
        r"\usepackage{xurl}",
        r"\usepackage[hidelinks]{hyperref}",
        r"\sloppy",
        r"\setlength{\tabcolsep}{2.6pt}",
        r"\setlength{\parskip}{1.6pt}",
        r"\usepackage{titlesec}\titlespacing*{\section}{0pt}{5.5pt}{2pt}",
        r"\setlength{\parindent}{0pt}",
        r"\emergencystretch=2em",
        r"\setcounter{secnumdepth}{0}",
        r"\pagestyle{fancy}\fancyhf{}\renewcommand{\headrulewidth}{0pt}\renewcommand{\footrulewidth}{0.4pt}",
        r"\fancyfoot[L]{{\fontsize{5.6}{6.8}\selectfont\bfseries " + lic + r"}}",
        r"\fancyfoot[R]{{\fontsize{6.8}{7.4}\selectfont \thepage}}",
        r"\fancypagestyle{plain}{\fancyhf{}\renewcommand{\headrulewidth}{0pt}\renewcommand{\footrulewidth}{0.4pt}\fancyfoot[L]{{\fontsize{5.6}{6.8}\selectfont\bfseries " + lic + r"}}\fancyfoot[R]{{\fontsize{6.8}{7.4}\selectfont \thepage}}}",
        r"\begin{document}\thispagestyle{plain}",
        r"\begin{center}{\large\bfseries " + title + r"}\\[3pt]{\small " + author + r" \quad|\quad " + date + r"}\end{center}",
        r"\begin{tcolorbox}[colback=gray!6,colframe=black!85,boxrule=0.85pt,arc=2pt,left=3pt,right=3pt,top=3.5pt,bottom=3.5pt]\centering{\fontsize{5.9}{7.2}\selectfont\bfseries\mbox{" + lic + r"}}\end{tcolorbox}",
    ])
    post = "\n".join([
        r"\vspace{2pt}\begin{tcolorbox}[colback=gray!6,colframe=black!85,boxrule=0.85pt,arc=2pt,left=3pt,right=3pt,top=3.5pt,bottom=3.5pt]\centering{\fontsize{5.9}{7.2}\selectfont\bfseries\mbox{" + lic + r"}}\end{tcolorbox}",
        r"\end{document}",
        "",
    ])
    body = build_body(lang)
    out_stem = PDFS[lang].replace(".pdf", "")
    tex_path = HERE / (out_stem + ".tex")
    tex_path.write_text(pre + "\n" + body + "\n" + post, encoding="utf-8")
    for _ in range(2):
        r = subprocess.run(
            ["xelatex", "-interaction=nonstopmode", "-halt-on-error", tex_path.name],
            cwd=HERE,
            capture_output=True,
            text=True,
        )
        if r.returncode != 0:
            print(r.stdout[-3000:])
            sys.exit(1)
    log = (HERE / (out_stem + ".log")).read_text(errors="replace")
    over = [l for l in log.splitlines() if "Overfull" in l]
    pages = re.findall(r"Output written on .*?\((\d+) pages", log)
    print(lang, "pages:", pages, "overfull:", len(over))
    for l in over[:10]:
        print("  ", l)
    for ext in (".tex", ".aux", ".log", ".out"):
        p = HERE / (out_stem + ext)
        if p.exists():
            p.unlink()


if __name__ == "__main__":
    for lang in ("HU", "EN"):
        compile_pdf(lang)
