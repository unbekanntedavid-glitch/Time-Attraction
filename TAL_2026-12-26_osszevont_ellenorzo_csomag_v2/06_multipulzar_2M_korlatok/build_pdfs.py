#!/usr/bin/env python3
"""
Build bilingual (EN + HU) XeLaTeX PDFs for the v2 direct-BVP high-mass 2.01 M_sun
(PSR J0348+0432) joint multi-pulsar (J1738+0333 + J0348+0432) and 2.01 + 1.20 M_sun
3G GW study directly from the verified JSON, 9/9 mutation log, and 2-panel PNG figure.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import json
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
DATA = json.loads((HERE / "tal_multipulsar_2M_bounds_results.json").read_text(encoding="utf-8"))
MUT_LOG = (HERE / "TAL_MULTIPULZAR_2M_MUTATION_LOG_2026-12-26.txt").read_text(encoding="utf-8")

PDFS = {
    "EN": "TAL_Multipulsar_2M_Bounds_2026-12-26_EN.pdf",
    "HU": "TAL_Multipulzar_2M_Korlatok_2026-12-26_HU.pdf",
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
    lines = MUT_LOG.splitlines()
    for i, line in enumerate(lines):
        m = re.match(
            r"\[REJECTED\]\s+(\S+)\s+\([^)]+\):\s+exit=(\d+)\s+all_passed=(\S+)\s+fresh_json=\S+\s+runtime=(\S+)",
            line.strip(),
        )
        if m:
            name, rc, ap, rt = m.groups()
            desc = lines[i + 1].strip() if i + 1 < len(lines) else ""
            rows.append((name, rc, ap, desc))
    return rows


def get_fisher_entry(eos: str, config: str) -> dict:
    for e in DATA["fisher_3g_binaries"]:
        if e["eos"] == eos and e["config"] == config:
            return e
    raise KeyError((eos, config))


def get_grid_doubling(eos: str) -> dict:
    for e in DATA["grid_doubling_2p01"]:
        if e["eos"] == eos:
            return e
    raise KeyError(eos)


def build_body(lang: str) -> str:
    eos_order = ["SLy4", "APR4", "MPA1", "H4"]
    comma = (lang == "HU")
    muts = parse_mutations()

    # Table 1: Direct 2.01 M_sun BVP, causality, and surviving benchmark controls
    t1_rows = []
    for eos in eos_order:
        mm = DATA["eos_mmax_summary"][eos]
        gd = get_grid_doubling(eos)
        pb = DATA["pulsar_bounds_by_eos"][eos]
        sc = pb["strong_field_charges_direct_bvp_surviving"]
        sv = pb["surviving_benchmark_audit"]
        c_max = ("Yes" if mm["causal_at_M_max"] else "No") if lang == "EN" else ("Igen" if mm["causal_at_M_max"] else "Nem")
        c_201 = ("Yes" if sc["causal_at_2p01"] else "No") if lang == "EN" else ("Igen" if sc["causal_at_2p01"] else "Nem")
        t1_rows.append(
            f"\\texttt{{{tex_esc(eos)}}} & {fnum(mm['gr_tov_M_max_Msun'], 4, comma)} & "
            f"{fnum(mm['gr_tov_cs2_c_M_max'], 3, comma)} ({c_max}) & "
            f"{fnum(sc['cs2_c_at_2p01'], 3, comma)} ({c_201}) & "
            f"{fe(gd['sigma_A_rel_diff'], 2, comma)} & "
            f"{fnum(sv['ratio_1738'], 4, comma)} & "
            f"{fnum(sv['ratio_0348'], 4, comma)} \\\\"
        )

    # Table 2: F02 separated likelihood minima and slice lower bounds (c_14 = 4e-6)
    t2_rows = []
    for eos in eos_order:
        pb = DATA["pulsar_bounds_by_eos"][eos]
        sl = pb["fixed_c14_4e-6_direct_bvp_slice"]
        m2 = pb["smooth_2d_domain_minimum"]
        t2_rows.append(
            f"\\texttt{{{tex_esc(eos)}}} & "
            f"{fnum(sl['chi2_min_slice_4e6'], 4, comma)} & "
            f"{fnum(m2['chi2_min_smooth_2d'], 4, comma)} & "
            f"{fe(sl['c1_min_joint_dchi2_3p84_from_min'], 3, comma)} & "
            f"{fe(sl['c1_min_joint_dchi2_3p84_from_gr'], 3, comma)} & "
            f"{fe(sl['c1_min_j1738_2sigma'], 3, comma)} \\\\"
        )

    # Table 3: Direct 5-sensitivity BVP -> closed SPA 3G GW Fisher at surviving (1e-5, 4e-6) + F03 control deviation
    t3_rows = []
    for eos in eos_order:
        f18 = get_fisher_entry(eos, "1.80+1.20_Msun")["detectors"]["ET-D"]
        f20 = get_fisher_entry(eos, "2.01+1.20_Msun")["detectors"]["ET-D"]
        ctrl = DATA["gw_contour_approximation_control"]["by_eos"][eos]
        hb_pct = f20["open_2pn_rel_halfband"] * 100.0
        dev_pct = ctrl["rel_deviation"] * 100.0
        hb_s = f"{hb_pct:.3f}".replace(".", "{,}") if comma else f"{hb_pct:.3f}"
        dev_s = f"{dev_pct:.2f}".replace(".", "{,}") if comma else f"{dev_pct:.2f}"
        t3_rows.append(
            f"\\texttt{{{tex_esc(eos)}}} & "
            f"{fnum(f18['rho_perp_avg_40Mpc'], 3, comma)} & "
            f"{fnum(f20['rho_perp_avg_40Mpc'], 3, comma)} & "
            f"{fnum(f20['rho_perp_opt_40Mpc'], 3, comma)} & "
            f"{fe(f20['c1_reach_1sigma_opt_40Mpc'], 3, comma)} & "
            + "$" + hb_s + r"\%$" + " & "
            + "$" + dev_s + r"\%$" + " \\\\"
        )

    mut_rows = []
    for name, rc, ap, desc in muts:
        mut_rows.append(
            f"\\texttt{{{tex_esc(name)}}} & {rc} & \\texttt{{{tex_esc(ap)}}} & {tex_esc(desc)} \\\\"
        )

    t1 = "\n".join(t1_rows)
    t2 = "\n".join(t2_rows)
    t3 = "\n".join(t3_rows)
    tm = "\n".join(mut_rows)

    if lang == "EN":
        return (
            r"\section*{1. Direct $2.01\,M_\odot$ Strong-Field BVP, B01 Surviving Benchmark, and Causality Audit}" + "\n"
            r"We extend the joint massless disformal Time Attraction Law (TAL) and $c_{13}=0$ Einstein--aether analysis to the $2.01\,M_\odot$ neutron-star branch (PSR J0348+0432, Antoniadis et al. 2013) across four realistic nuclear EOSs (\texttt{SLy4}, \texttt{APR4}, \texttt{MPA1}, \texttt{H4}) using direct coupling-dependent BVP sensitivities on the smooth domain ($c_{14}\ge 2\times 10^{-6}$, $c_1/c_{14}\in[1.02,8.0]$). All 20 surviving-benchmark stars ($4\,\mathrm{EOS}\times 5$ masses: $1.20, 1.40, 1.46, 1.80, 2.01\,M_\odot$) at $(c_1, c_{14})=(1.0\times 10^{-5}, 4.0\times 10^{-6})$ with $\alpha_Y=4.699391\times 10^{-5}$ are solved directly for all five stellar sensitivities ($\alpha_A, \sigma_A, \sigma_2, \beta_A, \kappa_A$; coupling transfer from $(5\times 10^{-6}, 4\times 10^{-6})$ shifts $\alpha_A$ by $2.77\times 10^{-12}$--$2.71\times 10^{-10}$, $\beta_A$ by $1.27\times 10^{-6}$--$1.35\times 10^{-4}$, $\sigma_A$ by $3.48\%$--$14.21\%$, $\sigma_2$ by $9.28\%$--$28.61\%$, and $\kappa_A$ by $10.20\%$--$47.51\%$). Both $(5.0\times 10^{-6}, 4.0\times 10^{-6})$ and $(2.5\times 10^{-6}, 2.0\times 10^{-6})$ are excluded by PSR J1738+0333 on all 4 EOSs; $(1.0\times 10^{-5}, 4.0\times 10^{-6})$ passes both pulsars on all 4 EOSs. Along the conditional $\hat{\alpha}_2<1.6\times 10^{-9}$ slice (Shao et al. 2013, CQG 30, 165019, DOI \texttt{10.1088/0264-9381/30/16/165019}, \texttt{arXiv:1307.2552}), $c_2$ is fixed as a conditional prior." + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lcccccc}\toprule" + "\n"
            r"EOS & $M_{\max}\,[M_\odot]$ & $c_s^2(M_{\max})$ & $c_s^2(2.01)$ & $N=800\to 1600$ & J1738 $|\dot{P}_D/\dot{P}_{\mathrm{GR}}|$ & J0348 $|\dot{P}_D/\dot{P}_{\mathrm{GR}}|$ \\\midrule" + "\n"
            + t1 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{Table 1: Direct $2.01\,M_\odot$ BVP causality audit, $N=800\to 1600$ $\sigma_A$ convergence ($\le 1.90\times 10^{-9}$), and direct-BVP pulsar dipole ratios at the surviving $(1.0\times 10^{-5}, 4.0\times 10^{-6})$ benchmark (recomputed from raw 20-star BVP arrays in Gate 8).}}" + "\n"
            r"\section*{2. Separated Joint Likelihood Minima (F02) and Direct-BVP 3G GW Fisher Sector (F03, S01--S02)}" + "\n"
            r"The GR reference $\chi^2_{\mathrm{joint,GR}}=0.43704293$ lies outside the fixed-$c_{14}$ and smooth 2D slices and is reported separately, never substituted as a slice minimum. True fixed-$c_{14}=4\times 10^{-6}$ slice minima occur at $c_{1,\mathrm{best}}=3.2\times 10^{-5}$, and true smooth 2D minima are found independently across $(c_{14}\in[2\times 10^{-6},10^{-5}], c_1/c_{14}\in[1.02,8.0])$. Pure-scalar $\alpha_Y$ bounds use a frozen-response / weak-coupling approximation ($\alpha\propto\sqrt{\alpha_Y}$), not a standalone pure-scalar BVP branch." + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lccccc}\toprule" + "\n"
            r"EOS & $\chi^2_{\min,\mathrm{slice}}$ ($c_{14}=4\times 10^{-6}$) & $\chi^2_{\min,\mathrm{2D}}$ & $c_{1,\min}$ ($\Delta\chi^2=3.84$ from min) & $c_{1,\min}$ (vs GR ref) & J1738 $2\sigma$ $c_{1,\min}$ \\\midrule" + "\n"
            + t2 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{Table 2: F02 separated joint likelihood minima ($\chi^2_{\mathrm{GR}}=0.4370$ reported separately) and fixed-$c_{14}=4\times 10^{-6}$ lower bounds on $c_1$.}}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lcccccc}\toprule" + "\n"
            r"EOS & ET-D $\rho_\perp^{\mathrm{avg}}$ ($1.80+1.20$) & ET-D $\rho_\perp^{\mathrm{avg}}$ ($2.01+1.20$) & ET-D $\rho_\perp^{\mathrm{opt}}$ ($2.01+1.20$) & $c_{1,\mathrm{reach}}^{1\sigma,\mathrm{opt}}$ (approx.) & $\Delta_{c2,\mathrm{ae}}$ half-band & F03 ctrl dev. \\\midrule" + "\n"
            + t3 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{Table 3: Direct 5-sensitivity BVP $\to$ closed SPA 3G GW Fisher SNR ($40\,\mathrm{Mpc}$, $T07=0$ open item not validated at new couplings) at $(1.0\times 10^{-5}, 4.0\times 10^{-6})$. The $c_{1,\mathrm{reach}}$ column and $(c_1,c_{14})$ GW contours are benchmark-calibrated leading-dipole / mass-transfer approximations; the last column reports the 4-point control deviation ($5.63\%$--$10.52\%$) against closed 5-sensitivity SPA at the excluded $(5\times 10^{-6},4\times 10^{-6})$ control point (not a global error envelope). The $0.107\%$--$0.294\%$ half-band varies only the single open-2PN parameter $\Delta_{c2,\mathrm{ae,bulk}}$.}}" + "\n"
            r"\newpage" + "\n"
            r"\begin{center}\includegraphics[width=0.98\textwidth]{tal_multipulsar_2M_bounds.png}\end{center}" + "\n"
            r"\vspace{-4pt}{\scriptsize\textit{Figure 1: (Left) Smooth-domain $(c_1, c_{14})$ joint multi-pulsar 95\% CL contours ($c_{14}\ge 2\times 10^{-6}$, true slice/2D minima separated from GR reference), excluded reference/halved points, surviving $(1.0\times 10^{-5}, 4.0\times 10^{-6})$ benchmark, and benchmark-calibrated ET-D 40 Mpc contour approximation. (Right) Direct 5-sensitivity BVP $\to$ closed SPA ($T07=0$) orthogonal 2PN Fisher SNR $\rho_\perp$ at $40\,\mathrm{Mpc}$ for $1.80+1.20$ and $2.01+1.20\,M_\odot$ in ET-D and CE.}}" + "\n"
            r"\section*{3. Verification Gates (10/10), Isolated Mutations (9/9), and F01/V2-C01/V2-C02 Controls}" + "\n"
            r"{\scriptsize All 10 gates of \texttt{compute\_tal\_multipulsar\_2M\_bounds.py} pass (\texttt{all\_passed = True}, 0 NaN/Inf); Gate 8 recomputes the surviving benchmark pulsar ratios directly from the raw 20-star BVP array (a $10\times$ finite corruption of SLy4 $2.01\,M_\odot$ $\sigma_A$ with stored controls untouched is rejected with exit 1, \texttt{gate\_8 = False}, recomputed \texttt{ratio\_0348 = 6.3617}). All 9 isolated \texttt{/tmp} mutations (including \texttt{M09} production \texttt{RuntimeError} stale-JSON control) are rejected. The accompanying B01 diagnostic passes 5/5 gates using a finite purely relative numeric comparator ($\mathrm{rtol}=10^{-12}$, $\mathrm{atol}=0$, 8/8 unit tests, 7/7 data corruptions rejected), and the grid generator postprocessing passes with 0 warnings and strict JSON.}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lccl}\toprule" + "\n"
            r"Mutation & Exit & \texttt{all\_passed} & Injected fault \\\midrule" + "\n"
            + tm + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        )
    else:
        return (
            r"\section*{1. Közvetlen $2{,}01\,M_\odot$ erőstér-BVP, B01 túlélő benchmark és kauzalitási audit}" + "\n"
            r"A tömegtelen diszformális Idővonzási Törvény (TAL) és a $c_{13}=0$ Einstein--éter elmélet csatolásterét kiterjesztjük a $2{,}01\,M_\odot$ neutroncsillag-ágra (PSR J0348+0432, Antoniadis et al. 2013) négy realisztikus nukleáris EOS-en (\texttt{SLy4}, \texttt{APR4}, \texttt{MPA1}, \texttt{H4}), közvetlen csatolásfüggő BVP-érzékenységekkel a sima tartományon ($c_{14}\ge 2\times 10^{-6}$, $c_1/c_{14}\in[1{,}02,8{,}0]$). A túlélő $(1{,}0\times 10^{-5}, 4{,}0\times 10^{-6})$ benchmark mind a 20 csillaga ($4\,\mathrm{EOS}\times 5$ tömeg: $1{,}20; 1{,}40; 1{,}46; 1{,}80; 2{,}01\,M_\odot$, $\alpha_Y=4{,}699391\times 10^{-5}$) közvetlen BVP-vel számolt mind az öt érzékenységre ($\alpha_A, \sigma_A, \sigma_2, \beta_A, \kappa_A$; a $(5\times 10^{-6},4\times 10^{-6})$ referenciáról való csatolás-átvitel eltérése $\alpha_A$-ra $2{,}77\times 10^{-12}$--$2{,}71\times 10^{-10}$, $\beta_A$-ra $1{,}27\times 10^{-6}$--$1{,}35\times 10^{-4}$, $\sigma_A$-ra $3{,}48\%$--$14{,}21\%$, $\sigma_2$-re $9{,}28\%$--$28{,}61\%$, $\kappa_A$-ra $10{,}20\%$--$47{,}51\%$). Mind a $(5{,}0\times 10^{-6},4{,}0\times 10^{-6})$, mind a $(2{,}5\times 10^{-6},2{,}0\times 10^{-6})$ pont kizárt PSR J1738+0333 alapján mind a 4 EOS-en; a $(1{,}0\times 10^{-5},4{,}0\times 10^{-6})$ benchmark mindkét pulzáron átmegy. A feltételes $\hat{\alpha}_2<1{,}6\times 10^{-9}$ szeleten (Shao et al. 2013, CQG 30, 165019, DOI \texttt{10.1088/0264-9381/30/16/165019}, \texttt{arXiv:1307.2552}) $c_2$ feltételes priorként rögzített." + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lcccccc}\toprule" + "\n"
            r"EOS & $M_{\max}\,[M_\odot]$ & $c_s^2(M_{\max})$ & $c_s^2(2{,}01)$ & $N=800\to 1600$ & J1738 $|\dot{P}_D/\dot{P}_{\mathrm{GR}}|$ & J0348 $|\dot{P}_D/\dot{P}_{\mathrm{GR}}|$ \\\midrule" + "\n"
            + t1 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{1. táblázat: Közvetlen $2{,}01\,M_\odot$ BVP kauzalitási audit, $N=800\to 1600$ $\sigma_A$-konvergencia ($\le 1{,}90\times 10^{-9}$) és közvetlen BVP pulzár-dipólusarányok a túlélő $(1{,}0\times 10^{-5}, 4{,}0\times 10^{-6})$ benchmarkon (a 8. kapuban a nyers 20-csillagos BVP-tömbből újraszámolva).}}" + "\n"
            r"\section*{2. Szétválasztott közös likelihood-minimumok (F02) és közvetlen BVP 3G GW Fisher-szektor (F03, S01--S02)}" + "\n"
            r"A GR-referencia ($\chi^2_{\mathrm{joint,GR}}=0{,}43704293$) a rögzített $c_{14}$- és a sima 2D-szeleten kívül esik, ezért külön szerepel és soha nem kerül szeletminimum helyére. A valódi $c_{14}=4\times 10^{-6}$ szeletminimumok $c_{1,\mathrm{best}}=3{,}2\times 10^{-5}$-nél vannak, a sima 2D-minimumok külön kereséssel adódnak. A tiszta skalár $\alpha_Y$-korlátok fagyasztott-válaszú/gyengecsatolású közelítések ($\alpha\propto\sqrt{\alpha_Y}$), nem önálló tiszta skalár BVP-ágak." + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lccccc}\toprule" + "\n"
            r"EOS & $\chi^2_{\min,\mathrm{szelet}}$ ($c_{14}=4\times 10^{-6}$) & $\chi^2_{\min,\mathrm{2D}}$ & $c_{1,\min}$ ($\Delta\chi^2=3{,}84$ min-hez) & $c_{1,\min}$ (GR ref-hez) & J1738 $2\sigma$ $c_{1,\min}$ \\\midrule" + "\n"
            + t2 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{2. táblázat: F02 szétválasztott közös likelihood-minimumok ($\chi^2_{\mathrm{GR}}=0{,}4370$ külön jelölve) és rögzített $c_{14}=4\times 10^{-6}$ $c_1$ alsó határok.}}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lcccccc}\toprule" + "\n"
            r"EOS & ET-D $\rho_\perp^{\mathrm{avg}}$ ($1{,}80+1{,}20$) & ET-D $\rho_\perp^{\mathrm{avg}}$ ($2{,}01+1{,}20$) & ET-D $\rho_\perp^{\mathrm{opt}}$ ($2{,}01+1{,}20$) & $c_{1,\mathrm{reach}}^{1\sigma,\mathrm{opt}}$ (közelítés) & $\Delta_{c2,\mathrm{ae}}$ félsáv & F03 kontroll elt. \\\midrule" + "\n"
            + t3 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{3. táblázat: Közvetlen 5-érzékenységes BVP $\to$ zárt SPA 3G GW Fisher SNR ($40\,\mathrm{Mpc}$, $T07=0$ új csatolásokon nem validált nyitott tétel) a $(1{,}0\times 10^{-5}, 4{,}0\times 10^{-6})$ benchmarkon. A $c_{1,\mathrm{reach}}$ oszlop és a $(c_1,c_{14})$ GW-kontúrok benchmarkkal kalibrált vezető-dipólusos/tömegátviteli közelítések; az utolsó oszlop a kizárt $(5\times 10^{-6},4\times 10^{-6})$ kontrollpont 4-pontos eltérését ($5{,}63\%$--$10{,}52\%$) mutatja a zárt 5-érzékenységes SPA-tól (nem globális hibaburok). A $0{,}107\%$--$0{,}294\%$ félsáv egyetlen nyitott 2PN-paraméter ($\Delta_{c2,\mathrm{ae,bulk}}$) variációja.}}" + "\n"
            r"\newpage" + "\n"
            r"\begin{center}\includegraphics[width=0.98\textwidth]{tal_multipulsar_2M_bounds.png}\end{center}" + "\n"
            r"\vspace{-4pt}{\scriptsize\textit{1. ábra: (Balra) Sima tartományú $(c_1,c_{14})$ közös multipulzár 95\% CL görbék ($c_{14}\ge 2\times 10^{-6}$, a valódi szelet-/2D-minimumok különválasztva a GR-referenciától), kizárt referencia-/felezett pontok, túlélő $(1{,}0\times 10^{-5},4{,}0\times 10^{-6})$ benchmark és benchmarkkal kalibrált ET-D 40 Mpc kontúrközelítés. (Jobbra) Közvetlen 5-érzékenységes BVP $\to$ zárt SPA ($T07=0$) ortogonális 2PN Fisher SNR $\rho_\perp$ 40 Mpc-en ($1{,}80+1{,}20$ és $2{,}01+1{,}20\,M_\odot$, ET-D és CE).}}" + "\n"
            r"\section*{3. Ellenőrzési kapuk (10/10), izolált mutációk (9/9) és F01/V2-C01/V2-C02 kontrollok}" + "\n"
            r"{\scriptsize A \texttt{compute\_tal\_multipulsar\_2M\_bounds.py} mind a 10 kapuja átment (\texttt{all\_passed = True}, 0 NaN/Inf); a 8. kapu a túlélő benchmark pulzárarányait közvetlenül a nyers 20-csillagos BVP-tömbből számolja újra (az SLy4 $2{,}01\,M_\odot$ $\sigma_A$ $10\times$-es véges rontása a mentett kontrollok érintetlenül hagyásával elutasításra kerül: kilépés 1, \texttt{gate\_8 = False}, újraszámolt \texttt{ratio\_0348 = 6{,}3617}). Mind a 9 izolált \texttt{/tmp} mutáció (benne az \texttt{M09} valós produkciós \texttt{RuntimeError} stale-JSON kontroll) elutasításra került. A kísérő B01 diagnosztika 5/5 kapun átmegy véges, tisztán relatív numerikus összehasonlítóval ($\mathrm{rtol}=10^{-12}$, $\mathrm{atol}=0$, 8/8 egységteszt, 7/7 adatrontás elutasítva), a generátor-utófeldolgozás pedig 0 figyelmeztetéssel és szigorú JSON-kiírással fut le.}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lccl}\toprule" + "\n"
            r"Mutáció & Kilépés & \texttt{all\_passed} & Injektált hiba \\\midrule" + "\n"
            + tm + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        )


def compile_pdf(lang: str) -> None:
    lic = tex_esc(LIC[lang])
    if lang == "EN":
        title = r"High-Mass $2.01\,M_\odot$ Multi-Pulsar and $2.01+1.20\,M_\odot$ 3G GW Constraints in Disformal TAL + $c_{13}=0$ Einstein--Aether Gravity (Direct-BVP v2)"
        author = "David Szabolcsi (ORCID: 0009-0005-6300-074X)"
        date = "December 26, 2026"
    else:
        title = r"Nagy tömegű $2{,}01\,M_\odot$ multipulzár- és $2{,}01+1{,}20\,M_\odot$ 3G GW korlátok a diszformális TAL + $c_{13}=0$ Einstein--éter gravitációban (közvetlen BVP v2)"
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
        r"\setlength{\tabcolsep}{2.4pt}",
        r"\setlength{\parskip}{1.4pt}",
        r"\usepackage{titlesec}\titlespacing*{\section}{0pt}{5pt}{1.8pt}",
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
