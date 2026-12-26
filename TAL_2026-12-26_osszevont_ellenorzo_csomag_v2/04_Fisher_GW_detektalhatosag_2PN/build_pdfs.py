#!/usr/bin/env python3
"""
Build bilingual (EN + HU) XeLaTeX PDFs for the TAL 2PN + T07 Matched-Filter
and 4x4 Fisher-Matrix Gravitational-Wave Detectability study directly from
the verified JSON, mutation log, and 2-panel PNG figure.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import json
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
DATA = json.loads((HERE / "tal_fisher_detectability_results.json").read_text(encoding="utf-8"))
MUT_LOG = (HERE / "TAL_FISHER_MUTATION_LOG_2026-12-26.txt").read_text(encoding="utf-8")

PDFS = {
    "EN": "TAL_Fisher_GW_Detectability_2PN_2026-12-26_EN.pdf",
    "HU": "TAL_Fisher_GW_Detektalhatosag_2PN_2026-12-26_HU.pdf",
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


def fe(val: float, digits: int = 2) -> str:
    if val == 0.0:
        return "$0$"
    s = f"{val:.{digits}e}"
    mant, exp = s.split("e")
    return "$" + mant + r"\times 10^{" + str(int(exp)) + "}$"


def fes(val: float, digits: int = 2) -> str:
    if val == 0.0:
        return "$0$"
    s = f"{val:+.{digits}e}"
    mant, exp = s.split("e")
    return "$" + mant + r"\times 10^{" + str(int(exp)) + "}$"


def fpct_signed(val: float, digits: int = 3) -> str:
    return "$" + f"{val * 100.0:+.{digits}f}" + r"\%$"


def fpct(val: float, digits: int = 2) -> str:
    return "$" + f"{val * 100.0:.{digits}f}" + r"\%$"


def parse_mutations() -> list[tuple[str, str, str, str, str]]:
    rows = []
    for line in MUT_LOG.splitlines():
        m = re.match(
            r"\[REJECTED_OK\]\s+(\S+)\s+\(([^)]+)\)\s+--\s+(.*?)\s+\|\|\s+exit=(\d+)\s+\|.*all_passed=(\S+)",
            line.strip(),
        )
        if m:
            name, elapsed, desc, code, ap = m.groups()
            rows.append((name, elapsed, code, ap, desc))
    return rows


def build_body(lang: str) -> str:
    bins = DATA["binaries"]
    muts = parse_mutations()

    # Main 12-row compact detectability table (all 4 EOS x 3 binaries across aLIGO, ET-D, CE)
    main_rows = []
    for b in bins:
        eos = b["eos"]
        cfg = f"{b['m1_Msun']:.2f}+{b['m2_Msun']:.2f}"
        al = b["detectors"]["aLIGO"]
        et = b["detectors"]["ET-D"]
        ce = b["detectors"]["CE"]
        al_rp_opt = fe(al["at_40Mpc_face_on"]["rho_perp"], 2)
        et_rp = f"{fe(et['at_40Mpc_sky_avg']['rho_perp'], 2)} / {fe(et['at_40Mpc_face_on']['rho_perp'], 2)}"
        et_d1 = f"{et['horizons_and_coupling_closed']['D_1sigma_avg_Mpc']:.2f} / {et['horizons_and_coupling_closed']['D_1sigma_opt_Mpc']:.2f}"
        et_d3 = f"{et['horizons_and_coupling_closed']['D_3sigma_opt_Mpc']:.2f}"
        ce_rp = f"{fe(ce['at_40Mpc_sky_avg']['rho_perp'], 2)} / {fe(ce['at_40Mpc_face_on']['rho_perp'], 2)}"
        ce_d1 = f"{ce['horizons_and_coupling_closed']['D_1sigma_avg_Mpc']:.2f} / {ce['horizons_and_coupling_closed']['D_1sigma_opt_Mpc']:.2f}"
        c1_et = fe(et["horizons_and_coupling_closed"]["c1_1sigma_opt_40Mpc"], 2)
        main_rows.append(
            f"\\texttt{{{tex_esc(eos)}}} & {cfg} & {al_rp_opt} & {et_rp} & {et_d1} & {et_d3} & {ce_rp} & {ce_d1} & {c1_et} \\\\"
        )

    # T07 impact table (8 rows: 4 EOS x 2 binaries where t07_available)
    t07_rows = []
    for b in bins:
        al_t = b["detectors"]["aLIGO"]["closed_plus_T07"]
        if not al_t.get("t07_available", False):
            continue
        et_t = b["detectors"]["ET-D"]["closed_plus_T07"]
        ce_t = b["detectors"]["CE"]["closed_plus_T07"]
        cfg = f"{b['m1_Msun']:.2f}+{b['m2_Msun']:.2f}"
        t07_rows.append(
            f"\\texttt{{{tex_esc(b['eos'])}}} & {cfg} & {fes(al_t['Delta_R4_T07_full'], 3)} "
            f"& {fpct_signed(al_t['fractional_shift_on_rho_perp'], 3)} "
            f"& {fpct_signed(et_t['fractional_shift_on_rho_perp'], 3)} "
            f"& {fpct_signed(ce_t['fractional_shift_on_rho_perp'], 3)} "
            f"& {et_t['D_1sigma_opt_Mpc']:.2f} & {ce_t['D_1sigma_opt_Mpc']:.2f} \\\\"
        )

    # Open-block systematic audit table for SLy4 (all 3 configs x 3 detectors = 9 rows)
    open_rows = []
    for b in bins:
        if b["eos"] != "SLy4":
            continue
        cfg = f"{b['m1_Msun']:.2f}+{b['m2_Msun']:.2f}"
        for dname in ("aLIGO", "ET-D", "CE"):
            oa = b["detectors"][dname]["open_block_systematic_audit"]
            open_rows.append(
                f"{cfg} & \\texttt{{{dname}}} & {fe(oa['rho_perp_per_unit_R4_avg_40Mpc'], 2)} "
                f"& {fpct(oa['Delta_c2_ae_bulk_at_5e_6_frac_of_closed'], 2)} "
                f"& {fpct(oa['Delta_f2_T_ae_bulk_at_5e_6_frac_of_closed'], 2)} "
                f"& {fpct(oa['Delta_f4_rad_open_at_5e_6_frac_of_closed'], 2)} "
                f"& {fpct(oa['sigma3_2_at_5e_6_frac_of_closed'], 4)} \\\\"
            )

    mut_rows = []
    for name, elapsed, code, ap, desc in muts:
        mut_rows.append(
            f"\\texttt{{{tex_esc(name)}}} & {tex_esc(elapsed)} & {code} & \\texttt{{{ap}}} & {tex_esc(desc)} \\\\"
        )

    t_main = "\n".join(main_rows)
    t_t07 = "\n".join(t07_rows)
    t_open = "\n".join(open_rows)
    t_muts = "\n".join(mut_rows)

    if lang == "EN":
        return (
            r"\section*{1. Scientific Scope, Analytic Detector PSDs, and 4$\times$4 Fisher Methodology}" + "\n"
            r"This study evaluates the matched-filter and post-degeneracy Fisher-matrix distinguishability of the verified \textbf{TAL 2PN (+ \texttt{T07}) SPA gravitational-wave phase} across four piecewise-polytropic realistic nuclear EOSs (\texttt{SLy4}, \texttt{APR4}, \texttt{MPA1}, \texttt{H4}), three binary neutron star configurations ($1.46+1.27\,M_\odot$ GW170817-like, $1.40+1.40\,M_\odot$ symmetric, $1.80+1.20\,M_\odot$ asymmetric), and three interferometers (\texttt{aLIGO Design} 4 km from $20\,\mathrm{Hz}$, \texttt{ET-D} 10 km $3\times 60^\circ$ triangle from $5\,\mathrm{Hz}$, and \texttt{CE} 40 km from $5\,\mathrm{Hz}$). "
            r"Benchmark couplings: $\alpha_Y = 4.6993913360149166\times 10^{-5}$, $c_1 = 5\times 10^{-6}$, $c_2 = 4.00103200026\times 10^{-6}$, $c_{14} = 4\times 10^{-6}$, $c_{13} = 0$. "
            r"All SNRs, mismatches, and distance horizons are \textbf{strictly conditional on the closed 2PN (+ \texttt{T07}) sector} and the documented analytic detector PSD approximations (Ajith 2011 for aLIGO; Hild et al. 2011 xylophone fit with triangle factor $S_h^{\mathrm{ET-D},3\Delta} = \tfrac{4}{9}S_h^{\mathrm{ET-D},1L}$ for ET-D; Kastha et al. 2018 / Abbott et al. 2017 CE-wb for CE)." + "\n"
            r"\begin{itemize}\setlength{\itemsep}{1pt}\setlength{\parskip}{0pt}" + "\n"
            r"\item \textbf{Amplitude conventions:} Face-on optimal $\mathcal{A}_{\mathrm{opt}} = \sqrt{5/24}\,(c/(\pi^{2/3}D_L))(\mathcal{M}_c T_\odot)^{5/6}$ and sky/orientation-averaged $\mathcal{A}_{\mathrm{avg}} = \tfrac{2}{5}\mathcal{A}_{\mathrm{opt}}$ over $[f_{\min}, f_{\mathrm{ISCO}}]$ with $f_{\mathrm{ISCO}} = (6^{3/2}\pi M T_\odot)^{-1}$." + "\n"
            r"\item \textbf{4$\times$4 Householder QR Fisher projection:} Noise-weighted inner product $(a\mid b) = 4\operatorname{Re}\int_{f_{\min}}^{f_{\mathrm{ISCO}}} a^*(f)b(f)/S_h(f)\,\mathrm{d}f$ evaluated via logarithmic Gauss--Legendre quadrature ($N=2000$ main grid; $N=4000$ grid-doubling check $\le 1.03\times 10^{-12}$). Projecting $\Delta\Psi_{\mathrm{TAL}}(f)$ orthogonally to the 4-parameter 2PN-GR basis $\boldsymbol{\theta} = (t_c, \phi_c, \ln\mathcal{M}_c, \nu)$ yields $\rho_\perp = \|\mathbf{y} - Q(Q^T\mathbf{y})\|_2$, linear vs exact complex-overlap mismatch $1-\mathrm{FF}_{\mathrm{lin}} = \tfrac{1}{2}(\rho_\perp/\rho)^2$ (agreeing within $5.81\times 10^{-4}$), horizons $D_{1\sigma} = 40\,\mathrm{Mpc}\cdot\rho_\perp(40\,\mathrm{Mpc})$, $D_{3\sigma} = D_{1\sigma}/3$, and $c_1^{(1\sigma)} = 5\times 10^{-6}/\rho_\perp(40\,\mathrm{Mpc})$." + "\n"
            r"\end{itemize}" + "\n"
            r"\section*{2. Closed 2PN Detectability at 40 Mpc and \texttt{T07} Third-Order Propagation}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lcccccccc}\toprule" + "\n"
            r"EOS & Pair $[M_\odot]$ & aLIGO $\rho_\perp^{\mathrm{opt}}$ & ET-D $\rho_\perp$ (avg/opt) & ET-D $D_{1\sigma}$ (avg/opt) & ET-D $D_{3\sigma}^{\mathrm{opt}}$ & CE $\rho_\perp$ (avg/opt) & CE $D_{1\sigma}$ (avg/opt) & ET-D $c_1^{(1\sigma,\mathrm{opt})}$ \\\midrule" + "\n"
            + t_main + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{Table 1: Closed 2PN sector at $D_L = 40\,\mathrm{Mpc}$ ($c_1 = 5\times 10^{-6}$). Horizons in Mpc. In aLIGO, every configuration remains below $1\sigma$ ($D_{1\sigma,\mathrm{opt}} \le 0.52\,\mathrm{Mpc}$). In ET-D and CE, asymmetric $1.80+1.20\,M_\odot$ exceeds $1\sigma$ sky-averaged ($D_{1\sigma,\mathrm{avg}} = 64.0$--$91.9\,\mathrm{Mpc}$) and $3\sigma$ face-on ($D_{3\sigma,\mathrm{opt}} = 53.3$--$76.6\,\mathrm{Mpc}$). Although CE achieves higher total SNR ($\rho_{\mathrm{avg}}\approx 1220$--$1296$ vs $921$--$979$), ET-D's $5$--$10\,\mathrm{Hz}$ xylophone sensitivity gives $\sim 3\%$ larger dipole-driven $\rho_\perp$.}}" + "\n"
            r"\vspace{3pt}\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lccccccc}\toprule" + "\n"
            r"EOS & Pair $[M_\odot]$ & $\Delta R_4^{(T07)}$ & $\delta\rho_\perp/\rho_\perp$ (aLIGO) & $\delta\rho_\perp/\rho_\perp$ (ET-D) & $\delta\rho_\perp/\rho_\perp$ (CE) & ET-D $D_{1\sigma}^{\mathrm{opt,T07}}$ [Mpc] & CE $D_{1\sigma}^{\mathrm{opt,T07}}$ [Mpc] \\\midrule" + "\n"
            + t_t07 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{Table 2: Propagation of verified \texttt{T07} third-order stellar sensitivities ($\beta'_A, \kappa_A^{(\phi\phi\gamma)}, \kappa_A^{(\phi\gamma\gamma)}$) onto $\rho_\perp$ and $D_{1\sigma}^{\mathrm{opt}}$ ($1.80+1.20\,M_\odot$ has \texttt{t07\_available = false} in the upstream dataset). The \texttt{T07} shift on 3G horizons is $+0.016\%$--$+0.026\%$ for $1.46+1.27\,M_\odot$ and $+0.50\%$--$+0.64\%$ for $1.40+1.40\,M_\odot$.}}" + "\n"
            r"\newpage" + "\n"
            r"\begin{center}\includegraphics[width=0.98\textwidth]{tal_fisher_detectability_bands.png}\end{center}" + "\n"
            r"\vspace{-4pt}{\scriptsize\textit{Figure 1: Post-degeneracy orthogonal residual SNR $\rho_\perp$ at $40\,\mathrm{Mpc}$ (panel A, with $1\sigma$ and $3\sigma$ thresholds) and $1\sigma$/$3\sigma$ distinguishability distance horizons (panel B, with GW170817 $40\,\mathrm{Mpc}$ reference and \texttt{T07} / open-block summary).}}" + "\n"
            r"\section*{3. Open 2PN Block Systematic Sensitivity Audit (\texttt{SLy4}, $|\Delta\theta_{\mathrm{open}}| = 5\times 10^{-6}$)}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{llccccc}\toprule" + "\n"
            r"Pair $[M_\odot]$ & Detector & $\rho_\perp(\Delta R_4=1)$ (avg, 40 Mpc) & $\Delta_{c2,\mathrm{ae}}$ @ $5\times 10^{-6}$ & $\Delta_{f2,T,\mathrm{ae}}$ @ $5\times 10^{-6}$ & $\Delta_{f4,\mathrm{rad}}$ @ $5\times 10^{-6}$ & $\sigma_{3,2}$ @ $5\times 10^{-6}$ \\\midrule" + "\n"
            + t_open + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{Table 3: Linear 4$\times$4 Fisher propagation of unclosed 2PN sectors (\texttt{T08} aether bulk $\Delta_{c2,\mathrm{ae}}, \Delta_{f2,T,\mathrm{ae}}$; \texttt{R08}--\texttt{R10} wave-zone flux $\Delta_{f4,\mathrm{rad}}$; \texttt{T07} $\mathcal{O}(v^6)$ $\sigma_{3,2}$) at natural $\mathcal{O}(c_i) = 5\times 10^{-6}$ scale (all 4 EOSs behave identically in order of magnitude; full numbers in JSON). For asymmetric binaries in ET-D/CE, dipole dominance keeps $\mathcal{O}(c_i)$ shifts at $0.05\%$--$0.53\%$; for symmetric $1.40+1.40\,M_\odot$, dipole cancellation exposes $13.8\%$--$16.5\%$ (ET-D/CE) and $\sim 104\%$ (aLIGO) sensitivity, keeping symmetric forecasts conditional until \texttt{T08} and \texttt{R08}--\texttt{R10} are closed.}}" + "\n"
            r"\section*{4. Automated Verification Gates (9/9 Passed) and Isolated Mutation Audit (8/8 Rejected)}" + "\n"
            r"{\scriptsize All 9 automated gates in \texttt{compute\_tal\_fisher\_detectability.py} pass (\texttt{all\_passed = True}): PSD positivity/finiteness, GR-null ($\max\rho_\perp = 0$), pure 1PN basis null ($\le 2.21\times 10^{-15}$), pure 2PN-GR basis null ($\le 2.37\times 10^{-15}$), $1/D_L$ and $2.5\times$ orientation scaling ($\le 2.13\times 10^{-14}$), quadrature grid doubling $N=2000$ vs $4000$ ($\le 1.03\times 10^{-12}$), raw vs post-degeneracy consistency ($\le 1.73\times 10^{-6}$), small-phase vs exact complex-overlap mismatch ($\le 5.81\times 10^{-4}$), and \texttt{T07} sign/directional consistency ($\le 9.48\times 10^{-7}$).}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrccl}\toprule" + "\n"
            r"Mutation & Time & Exit & \texttt{all\_passed} & Injected defect \\\midrule" + "\n"
            + t_muts + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        )
    else:
        return (
            r"\section*{1. Tudományos hatókör, analitikus detektor-PSD-k és 4$\times$4 Fisher-módszertan}" + "\n"
            r"Jelen tanulmány a hitelesített \textbf{TAL 2PN (+ \texttt{T07}) SPA gravitációshullám-fázis} illesztett szűrős és degeneráció utáni Fisher-mátrixos megkülönböztethetőségét vizsgálja négy szakaszonként politróp realisztikus nukleáris állapotegyenleten (\texttt{SLy4}, \texttt{APR4}, \texttt{MPA1}, \texttt{H4}), három kettős neutroncsillag-konfiguráción ($1{,}46+1{,}27\,M_\odot$ GW170817-szerű, $1{,}40+1{,}40\,M_\odot$ szimmetrikus, $1{,}80+1{,}20\,M_\odot$ aszimmetrikus) és három interferométeren (\texttt{aLIGO Design} 4 km $20\,\mathrm{Hz}$-től, \texttt{ET-D} 10 km $3\times 60^\circ$-os háromszög $5\,\mathrm{Hz}$-től, \texttt{CE} 40 km $5\,\mathrm{Hz}$-től). "
            r"Referenciakötések: $\alpha_Y = 4{,}6993913360149166\times 10^{-5}$, $c_1 = 5\times 10^{-6}$, $c_2 = 4{,}00103200026\times 10^{-6}$, $c_{14} = 4\times 10^{-6}$, $c_{13} = 0$. "
            r"Minden SNR, illesztési eltérés és távolsági horizont \textbf{szigorúan a zárt 2PN (+ \texttt{T07}) szektorra} és a dokumentált analitikus detektor-PSD közelítésekre feltételes (Ajith 2011 aLIGO; Hild et al. 2011 xilofon-illesztés $S_h^{\mathrm{ET-D},3\Delta} = \tfrac{4}{9}S_h^{\mathrm{ET-D},1L}$ háromszög-szorzóval ET-D-re; Kastha et al. 2018 / Abbott et al. 2017 CE-wb CE-re)." + "\n"
            r"\begin{itemize}\setlength{\itemsep}{1pt}\setlength{\parskip}{0pt}" + "\n"
            r"\item \textbf{Amplitúdó-konvenciók:} Szembenéző optimális $\mathcal{A}_{\mathrm{opt}} = \sqrt{5/24}\,(c/(\pi^{2/3}D_L))(\mathcal{M}_c T_\odot)^{5/6}$ és égbolt-/inklináció-átlagolt $\mathcal{A}_{\mathrm{avg}} = \tfrac{2}{5}\mathcal{A}_{\mathrm{opt}}$ a $[f_{\min}, f_{\mathrm{ISCO}}]$ sávban ($f_{\mathrm{ISCO}} = (6^{3/2}\pi M T_\odot)^{-1}$)." + "\n"
            r"\item \textbf{4$\times$4 Householder-QR Fisher-projekció:} A $(a\mid b) = 4\operatorname{Re}\int_{f_{\min}}^{f_{\mathrm{ISCO}}} a^*(f)b(f)/S_h(f)\,\mathrm{d}f$ zajsúlyozott belső szorzatot logaritmikus Gauss--Legendre kvadratúrával ($N=2000$ alapháló; $N=4000$ rácsduplázási eltérés $\le 1{,}03\times 10^{-12}$) értékeljük ki. A $\Delta\Psi_{\mathrm{TAL}}(f)$ fáziseltérés $\boldsymbol{\theta} = (t_c, \phi_c, \ln\mathcal{M}_c, \nu)$ 2PN-GR bázisra vett ortogonális maradéka adja a $\rho_\perp = \|\mathbf{y} - Q(Q^T\mathbf{y})\|_2$ statisztikát, az $1-\mathrm{FF}_{\mathrm{lin}} = \tfrac{1}{2}(\rho_\perp/\rho)^2$ eltérést (egzakt komplex átfedéssel $5{,}81\times 10^{-4}$-en belül egyezik), a $D_{1\sigma} = 40\,\mathrm{Mpc}\cdot\rho_\perp(40\,\mathrm{Mpc})$, $D_{3\sigma} = D_{1\sigma}/3$ horizontokat és a $c_1^{(1\sigma)} = 5\times 10^{-6}/\rho_\perp(40\,\mathrm{Mpc})$ skálázást." + "\n"
            r"\end{itemize}" + "\n"
            r"\section*{2. Zárt 2PN detektálhatóság 40 Mpc-nél és \texttt{T07} harmadrendű propagálás}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lcccccccc}\toprule" + "\n"
            r"EOS & Pár $[M_\odot]$ & aLIGO $\rho_\perp^{\mathrm{opt}}$ & ET-D $\rho_\perp$ (avg/opt) & ET-D $D_{1\sigma}$ (avg/opt) & ET-D $D_{3\sigma}^{\mathrm{opt}}$ & CE $\rho_\perp$ (avg/opt) & CE $D_{1\sigma}$ (avg/opt) & ET-D $c_1^{(1\sigma,\mathrm{opt})}$ \\\midrule" + "\n"
            + t_main + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{1. táblázat: Zárt 2PN szektor $D_L = 40\,\mathrm{Mpc}$-nél ($c_1 = 5\times 10^{-6}$). Horizontok Mpc-ben. aLIGO-ban minden konfiguráció $1\sigma$ alatt marad ($D_{1\sigma,\mathrm{opt}} \le 0{,}52\,\mathrm{Mpc}$). ET-D-ben és CE-ben az aszimmetrikus $1{,}80+1{,}20\,M_\odot$ pár égbolt-átlagolva meghaladja az $1\sigma$ ($D_{1\sigma,\mathrm{avg}} = 64{,}0$--$91{,}9\,\mathrm{Mpc}$), szembenézően a $3\sigma$ küszöböt ($D_{3\sigma,\mathrm{opt}} = 53{,}3$--$76{,}6\,\mathrm{Mpc}$). Bár CE nagyobb össz-SNR-t ad ($\rho_{\mathrm{avg}}\approx 1220$--$1296$ vs $921$--$979$), ET-D $5$--$10\,\mathrm{Hz}$-es xilofon-előnye $\sim 3\%$-kal nagyobb dipól-vezérelt $\rho_\perp$-t eredményez.}}" + "\n"
            r"\vspace{3pt}\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lccccccc}\toprule" + "\n"
            r"EOS & Pár $[M_\odot]$ & $\Delta R_4^{(T07)}$ & $\delta\rho_\perp/\rho_\perp$ (aLIGO) & $\delta\rho_\perp/\rho_\perp$ (ET-D) & $\delta\rho_\perp/\rho_\perp$ (CE) & ET-D $D_{1\sigma}^{\mathrm{opt,T07}}$ [Mpc] & CE $D_{1\sigma}^{\mathrm{opt,T07}}$ [Mpc] \\\midrule" + "\n"
            + t_t07 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{2. táblázat: A hitelesített \texttt{T07} harmadrendű csillagérzékenységek ($\beta'_A, \kappa_A^{(\phi\phi\gamma)}, \kappa_A^{(\phi\gamma\gamma)}$) propagálása $\rho_\perp$-re és $D_{1\sigma}^{\mathrm{opt}}$-ra ($1{,}80+1{,}20\,M_\odot$ esetén \texttt{t07\_available = false} a bemeneti adathalmazban). A 3G horizontok \texttt{T07} eltolódása $+0{,}016\%$--$+0{,}026\%$ az $1{,}46+1{,}27\,M_\odot$ és $+0{,}50\%$--$+0{,}64\%$ az $1{,}40+1{,}40\,M_\odot$ páron.}}" + "\n"
            r"\newpage" + "\n"
            r"\begin{center}\includegraphics[width=0.98\textwidth]{tal_fisher_detectability_bands.png}\end{center}" + "\n"
            r"\vspace{-4pt}{\scriptsize\textit{1. ábra: Degeneráció utáni ortogonális maradék SNR $\rho_\perp$ $40\,\mathrm{Mpc}$-nél (A panel, $1\sigma$ és $3\sigma$ küszöbökkel) és $1\sigma$/$3\sigma$ megkülönböztethetőségi horizontok (B panel, GW170817 $40\,\mathrm{Mpc}$ referenciával és \texttt{T07} / nyitott-blokk összefoglalóval).}}" + "\n"
            r"\section*{3. Nyitott 2PN blokkok szisztematikus érzékenységi auditja (\texttt{SLy4}, $|\Delta\theta_{\mathrm{open}}| = 5\times 10^{-6}$)}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{llccccc}\toprule" + "\n"
            r"Pár $[M_\odot]$ & Detektor & $\rho_\perp(\Delta R_4=1)$ (avg, 40 Mpc) & $\Delta_{c2,\mathrm{ae}}$ @ $5\times 10^{-6}$ & $\Delta_{f2,T,\mathrm{ae}}$ @ $5\times 10^{-6}$ & $\Delta_{f4,\mathrm{rad}}$ @ $5\times 10^{-6}$ & $\sigma_{3,2}$ @ $5\times 10^{-6}$ \\\midrule" + "\n"
            + t_open + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\vspace{-2pt}{\scriptsize\textit{3. táblázat: A lezáratlan 2PN blokkok (\texttt{T08} éter térfogati $\Delta_{c2,\mathrm{ae}}, \Delta_{f2,T,\mathrm{ae}}$; \texttt{R08}--\texttt{R10} hullámzóna-fluxus $\Delta_{f4,\mathrm{rad}}$; \texttt{T07} $\mathcal{O}(v^6)$ $\sigma_{3,2}$) lineáris 4$\times$4 Fisher-propagálása természetes $\mathcal{O}(c_i) = 5\times 10^{-6}$ skálán (mind a 4 EOS azonos nagyságrendű; az összes adat a JSON-ban). Aszimmetrikus pároknál ET-D/CE-ben a dipól-dominancia $0{,}05\%$--$0{,}53\%$ szinten tartja az $\mathcal{O}(c_i)$ hatást; a szimmetrikus $1{,}40+1{,}40\,M_\odot$ párnál $13{,}8\%$--$16{,}5\%$ (ET-D/CE) illetve $\sim 104\%$ (aLIGO) eltolódás lehetséges, ezért a szimmetrikus előrejelzés \texttt{T08} és \texttt{R08}--\texttt{R10} lezárásáig feltételes.}}" + "\n"
            r"\section*{4. Automatizált ellenőrzési kapuk (9/9 átment) és izolált mutációs audit (8/8 elutasítva)}" + "\n"
            r"{\scriptsize A \texttt{compute\_tal\_fisher\_detectability.py} mind a 9 ellenőrzési kapuja átment (\texttt{all\_passed = True}): PSD pozitivitás/végesség, GR-null ($\max\rho_\perp = 0$), tiszta 1PN bázis-null ($\le 2{,}21\times 10^{-15}$), tiszta 2PN-GR bázis-null ($\le 2{,}37\times 10^{-15}$), $1/D_L$ és $2{,}5\times$ orientációs skálázás ($\le 2{,}13\times 10^{-14}$), $N=2000$ vs $4000$ kvadratúra-rácsduplázás ($\le 1{,}03\times 10^{-12}$), nyers vs degeneráció utáni konzisztencia ($\le 1{,}73\times 10^{-6}$), kis-fázisú vs egzakt komplex-átfedéses eltérés ($\le 5{,}81\times 10^{-4}$), és \texttt{T07} előjel-/iránykonzisztencia ($\le 9{,}48\times 10^{-7}$).}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrccl}\toprule" + "\n"
            r"Mutáció & Futásidő & Kilépés & \texttt{all\_passed} & Injektált hiba \\\midrule" + "\n"
            + t_muts + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        )


def compile_pdf(lang: str) -> None:
    lic = tex_esc(LIC[lang])
    if lang == "EN":
        title = r"Time Attraction Law (TAL) 2PN + \texttt{T07} Gravitational-Wave Detectability (Matched-Filter \& 4$\times$4 Fisher Projection)"
        author = "David Szabolcsi (ORCID: 0009-0005-6300-074X)"
        date = "December 26, 2026"
    else:
        title = r"Idővonzás Törvénye (TAL) 2PN + \texttt{T07} gravitációshullám-detektálhatóság (illesztett szűrő \& 4$\times$4 Fisher-projekció)"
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
