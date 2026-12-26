#!/usr/bin/env python3
"""
Build bilingual (EN + HU) XeLaTeX PDFs for the TAL T07 Third-Order Stellar Sensitivity
and 2PN EIH/SPA Gravitational-Wave Phase Impact study directly from the verified JSON,
mutation log, and 2-panel PNG figure.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import json
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
DATA = json.loads((HERE / "tal_t07_sensitivities_results.json").read_text(encoding="utf-8"))
MUT_LOG = (HERE / "TAL_T07_MUTATION_LOG_2026-12-26.txt").read_text(encoding="utf-8")

PDFS = {
    "EN": "TAL_T07_Third_Order_Sensitivity_2026-12-26_EN.pdf",
    "HU": "TAL_T07_Harmadrendu_Erzekenyseg_2026-12-26_HU.pdf",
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
        .replace("·", r"$\cdot$")
        .replace("—", "---")
    )


def fe(val: float, digits: int = 3) -> str:
    if val == 0.0:
        return "$0$"
    s = f"{val:.{digits}e}"
    mant, exp = s.split("e")
    return "$" + mant + r"\times 10^{" + str(int(exp)) + "}$"


def fes(val: float, digits: int = 3) -> str:
    if val == 0.0:
        return "$0$"
    s = f"{val:+.{digits}e}"
    mant, exp = s.split("e")
    return "$" + mant + r"\times 10^{" + str(int(exp)) + "}$"


def fpct(val: float, digits: int = 3) -> str:
    return "$" + f"{val * 100.0:.{digits}f}" + r"\%$"


def parse_mutations() -> list[tuple[str, str, str, str, str]]:
    rows = []
    lines = MUT_LOG.splitlines()
    i = 0
    while i < len(lines):
        m = re.match(
            r"\[(\S+)\]\s+rejected=(\S+)\s+exit_code=(\d+)\s+json_all_passed=(\S+)\s+elapsed=(\S+)",
            lines[i].strip(),
        )
        if m:
            name, _rej, code, ap, elapsed = m.groups()
            desc = ""
            if i + 1 < len(lines) and lines[i + 1].strip().startswith("desc:"):
                desc = lines[i + 1].strip()[5:].strip()
            rows.append((name, elapsed, code, ap, desc))
            i += 2
            continue
        i += 1
    return rows


def build_body(lang: str) -> str:
    stars = DATA["stars"]
    binaries = DATA["binaries"]
    muts = parse_mutations()

    star_rows = []
    for s in stars:
        t07 = s["t07_fixed_Mb_third_order"]
        md = s["mass_sequence_derivatives_phiinf_0"]
        sh_mark = "Y" if s["step_halving_verified"] else "--"
        star_rows.append(
            f"\\texttt{{{tex_esc(s['label'])}}} & {s['M_Msun']:.4f} & {s['R_km']:.3f} & {s['C']:.4f} & {sh_mark} "
            f"& {fes(t07['betap_A'], 3)} & {t07['kppg_A']:+.4f} "
            f"& {fes(t07['kpgg_A_direct'], 3)} & {fes(t07['kpgg_A_on_shell'], 3)} "
            f"& {fes(md['d_beta_d_lnM']['richardson_5pt'], 3)} & {fes(md['d_kappa_d_lnM']['richardson_5pt'], 3)} \\\\"
        )

    sh_rows = []
    for s in stars:
        if not s["step_halving_verified"]:
            continue
        t07 = s["t07_fixed_Mb_third_order"]
        md = s["mass_sequence_derivatives_phiinf_0"]
        sh_rows.append(
            f"\\texttt{{{tex_esc(s['label'])}}} & {fe(t07['betap_A_step_halving_rel_diff'], 2)} "
            f"& {fe(t07['kppg_A_step_halving_rel_diff'], 2)} "
            f"& {fe(t07['kpgg_A_direct_step_halving_rel_diff'], 2)} "
            f"& {fe(t07['kpgg_A_on_shell_step_halving_rel_diff'], 2)} "
            f"& {fe(md['d_beta_d_lnM']['step_halving_rel_diff'], 2)} "
            f"& {fe(md['d_kappa_d_lnM']['step_halving_rel_diff'], 2)} \\\\"
        )

    bin_rows = []
    for b in binaries:
        eih = b["eih_2pn_t07_impact"]
        spa = b["spa_2pn_t07_impact"]
        lvk = b["band_phase_shifts"]["lvk_20Hz"]
        et = b["band_phase_shifts"]["et_ce_5Hz"]
        bin_rows.append(
            f"\\texttt{{{tex_esc(b['binary'])}}} & {fes(eih['Delta_e4_from_betap'], 2)} "
            f"& {fes(eih['Delta_e4_T07_exact'], 3)} & {fe(eih['Delta_e4_linear_vs_exact_rel_err'], 2)} "
            f"& {fes(spa['R_4_closed'], 3)} & {fes(spa['Delta_R4_T07_full'], 3)} "
            f"& {fpct(spa['abs_Delta_R4_full_over_R4_closed'], 3)} "
            f"& {fes(lvk['Delta_psi_T07_full_rad'], 3)} & {fpct(lvk['abs_Delta_psi_T07_over_closed_no15'], 3)} "
            f"& {fpct(et['abs_Delta_psi_T07_over_closed_no15'], 3)} \\\\"
        )

    mut_rows = []
    for name, elapsed, code, ap, desc in muts:
        mut_rows.append(
            f"\\texttt{{{tex_esc(name)}}} & {tex_esc(elapsed)} & {code} & \\texttt{{{ap}}} & {tex_esc(desc)} \\\\"
        )

    t_stars = "\n".join(star_rows)
    t_sh = "\n".join(sh_rows)
    t_bins = "\n".join(bin_rows)
    t_muts = "\n".join(mut_rows)

    sly_gw = binaries[3]["remaining_open_blocks"]
    s3_1 = fes(sly_gw["sigma3_A_dR4_sensitivities"]["dR4_dsigma3_1"], 3).strip("$")
    s3_2 = fes(sly_gw["sigma3_A_dR4_sensitivities"]["dR4_dsigma3_2"], 3).strip("$")
    s_c2 = f"{sly_gw['open_sensitivities_summary']['Delta_c2_ae_bulk_dR4']:.0f}"
    s_f2 = f"{sly_gw['open_sensitivities_summary']['Delta_f2_T_ae_bulk_dR4']:.3f}"
    s_f4 = f"{sly_gw['open_sensitivities_summary']['Delta_f4_rad_open_dR4']:.0f}"

    if lang == "EN":
        return (
            r"\section*{1. Scientific Scope, Exact Definitions, and Remaining Open Sectors}" + "\n"
            r"This study directly extracts the accessible third-order adiabatic stellar sensitivities of the \textbf{TAL \texttt{T07} block} from the verified SGR v3 v2 boundary-value solver (\texttt{tal\_sgr\_bvp\_core.py}; upstream polytropic benchmark: \url{https://doi.org/10.5281/zenodo.25645001}, Concept DOI \url{https://doi.org/10.5281/zenodo.22983681}) and propagates them through the 2PN Einstein--Infeld--Hoffmann (EIH) conservative energy ($\Delta e_4$), 2PN Keplerian radius ($\Delta\rho_2$), 2PN Stationary-Phase Approximation (SPA) post-degeneracy residual ($\mathcal{R}_4^{(x)}$), and LVK ($20\text{ Hz} \to f_{\mathrm{ISCO}}$) / ET/CE ($5\text{ Hz} \to f_{\mathrm{ISCO}}$) gravitational-wave phase shifts ($\Delta\Psi$)." + "\n"
            r"In the fixed-baryon-mass ($M_b = \mathrm{const.}$) $\mathcal{O}(\varepsilon^6)$ worldline expansion," + "\n"
            r"\begin{align*}\ln m_A(\phi_\infty,\ln\gamma_A) &= \alpha_A \phi + \tfrac{1}{2}\beta_A \phi^2 + \tfrac{1}{6}\beta'_A \phi^3 - \sigma_A \ln\gamma_A + \tfrac{1}{2}\sigma_A^{(2)}(\ln\gamma_A)^2 - \tfrac{1}{6}\sigma_A^{(3)}(\ln\gamma_A)^3 \\ &\quad - \kappa_A \phi\ln\gamma_A - \tfrac{1}{2}\kappa_A^{(\phi\phi\gamma)}\phi^2\ln\gamma_A + \tfrac{1}{2}\kappa_A^{(\phi\gamma\gamma)}\phi(\ln\gamma_A)^2.\end{align*}" + "\n"
            r"\begin{itemize}\setlength{\itemsep}{1.5pt}\setlength{\parskip}{0pt}" + "\n"
            r"\item \textbf{Common coupling benchmark:} $\alpha_Y = 4.6993913360149166 \times 10^{-5}$, $c_1 = 5.0 \times 10^{-6}$, $c_2 = 4.00103200026 \times 10^{-6}$, $c_{14} = 4.0 \times 10^{-6}$, $c_{13} = 0$." + "\n"
            r"\item \textbf{Directly computed fixed-$M_b$ sensitivities:} $\beta'_A = (\partial^2\alpha_A/\partial\phi_\infty^2)|_{M_b}$ (5-point stencil, $h = 0.16$ vs $h/2 = 0.08$, cross-checked via route-2 $\partial^3\ln m_0/\partial\phi_\infty^3$), $\kappa_A^{(\phi\phi\gamma)} = +(\partial^2\sigma_A/\partial\phi_\infty^2)|_{M_b}$, and $\kappa_A^{(\phi\gamma\gamma)} = +(\partial\sigma_A^{(2)}/\partial\phi_\infty)|_{M_b}$ ($h = 2\times 10^{-5}$ vs $h/2 = 10^{-5}$, direct and on-shell $\sigma_2$). Equilibrium mass-sequence derivatives along $\phi_\infty = 0$ ($\mathrm{d}\beta_A/\mathrm{d}\ln M$, $\mathrm{d}\kappa_A/\mathrm{d}\ln M$; $h_M = 0.01$ vs $h_M/2 = 0.005$, 5-point Richardson) are computed separately." + "\n"
            r"\item \textbf{Physical finding:} Pure scalar $\beta'_A \sim 10^{-9}\text{--}10^{-8}$ contributes negligibly ($\Delta e_4^{(\beta')} \sim 2\times 10^{-18}\text{--}1.9\times 10^{-17}$). Mixed disformal--aether sensitivities $\kappa_A^{(\phi\phi\gamma)} \approx +1.12\text{--}+1.36$ ($\sim 78\%$ of $\Delta e_4$) and $\kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)} \approx -2.22\text{--}-2.33\times 10^{-3}$ ($\sim 22\%$) produce a nearly EOS-universal $\sim 1.19\%\text{--}1.25\%$ fractional shift on $\mathcal{R}_4^{(x)}$ ($1.22\%\text{--}1.25\%$ across the four realistic $1.46+1.27\,M_\odot$ binaries), corresponding to $1.19\%\text{--}2.17\%$ in LVK and $0.042\%\text{--}0.055\%$ in ET/CE." + "\n"
            f"\\item \\textbf{{Explicitly still open sectors:}} $\\sigma_A^{{(3)}} = -(\\partial^3\\ln m_A/\\partial(\\ln\\gamma_A)^3)|_{{M_b}}$ (the remaining $\\mathcal{{O}}(v^6)$ 3rd-order boost BVP component of \\texttt{{T07}}; on SLy4 $1.46+1.27\\,M_\\odot$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\sigma_1^{{(3)}} = {s3_1}$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\sigma_2^{{(3)}} = {s3_2}$), \\texttt{{T08}} ($\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta c_2 = {s_c2}$), \\texttt{{R08}}--\\texttt{{R10}} ($\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta f_{{2,T,\\mathrm{{ae}}}} = {s_f2}$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta f_{{4,\\mathrm{{rad}}}} = {s_f4}$), and \\texttt{{D09}}--\\texttt{{D10}}.\n"
            r"\end{itemize}" + "\n"
            r"\section*{2. Third-Order Stellar Sensitivities and Mass-Sequence Derivatives (14 Neutron Stars)}" + "\n"
            r"Fixed-$M_b$ third-order sensitivities ($\beta'_A$, $\kappa_A^{(\phi\phi\gamma)}$, $\kappa_{A,\mathrm{dir}}^{(\phi\gamma\gamma)}$, $\kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)}$) and $\phi_\infty = 0$ mass-sequence derivatives across 2 published polytropes and 4 Read et al. (2009) realistic nuclear EOSs (\textbf{SLy4}, \textbf{APR4}, \textbf{MPA1}, \textbf{H4}). Column \texttt{SH} marks the 6 canonical stars verified under explicit $h \to h/2$ step-halving:" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrrrcrrrrrr}\toprule" + "\n"
            r"Star & $M$ [$M_\odot$] & $R$ [km] & $C$ & SH & $\beta'_A$ & $\kappa_A^{(\phi\phi\gamma)}$ & $\kappa_{A,\mathrm{dir}}^{(\phi\gamma\gamma)}$ & $\kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)}$ & $\mathrm{d}\beta_A/\mathrm{d}\ln M$ & $\mathrm{d}\kappa_A/\mathrm{d}\ln M$ \\\midrule" + "\n"
            + t_stars + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\newpage" + "\n"
            r"\textbf{Step-halving convergence ($h \to h/2$, 6 canonical stars, Gates G2 \& G3):} All 5/5 primary gates pass (\texttt{all\_passed = True}, G1 polytrope regression $< 2.84\times 10^{-8}$, SPA $\mathcal{R}_4^{(x)} < 10^{-9}$, G4 linear vs exact $\Delta e_4$ mismatch $\le 1.28\times 10^{-9}$)." + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrrrrrr}\toprule" + "\n"
            r"Canonical Star & $|\Delta\beta'/\beta'|$ & $|\Delta\kappa^{(\phi\phi\gamma)}/\kappa^{(\phi\phi\gamma)}|$ & $|\Delta\kappa_{\mathrm{dir}}^{(\phi\gamma\gamma)}/\kappa_{\mathrm{dir}}^{(\phi\gamma\gamma)}|$ & $|\Delta\kappa_{\mathrm{on}}^{(\phi\gamma\gamma)}/\kappa_{\mathrm{on}}^{(\phi\gamma\gamma)}|$ & $|\Delta(\mathrm{d}\beta/\mathrm{d}\ln M)|_{\mathrm{rel}}$ & $|\Delta(\mathrm{d}\kappa/\mathrm{d}\ln M)|_{\mathrm{rel}}$ \\\midrule" + "\n"
            + t_sh + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\section*{3. Quantitative Impact of \texttt{T07} on 2PN EIH Energy and 2PN SPA Phase (11 Binaries)}" + "\n"
            r"Exact propagation of $(\beta'_A, \kappa_A^{(\phi\phi\gamma)}, \kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)})$ into $\Delta e_4$, $\Delta\rho_2$, $\mathcal{R}_4^{(x)}$, and post-$(M_c, \nu)$-absorption band phase shifts (without induced 1.5PN; symmetric binaries retain exact zero dipole):" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrrrrrrrrr}\toprule" + "\n"
            r"Binary & $\Delta e_4^{(\beta')}$ & $\Delta e_4^{(\mathrm{T07})}$ & $|\delta e_4|_{\mathrm{lin/ex}}$ & $\mathcal{R}_4^{(\mathrm{cl})}$ & $\Delta\mathcal{R}_4^{(\mathrm{T07})}$ & $|\Delta\mathcal{R}_4/\mathcal{R}_4|$ & $\Delta\Psi_{\mathrm{LVK}}^{(\mathrm{T07})}$ [rad] & LVK rel. & ET/CE rel. \\\midrule" + "\n"
            + t_bins + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\begin{center}\includegraphics[width=0.83\textwidth]{tal_t07_sensitivity_impact.png}\\[2pt]" + "\n"
            r"{\footnotesize\textbf{Figure 1.} (a) Fixed-$M_b$ third-order stellar sensitivities across polytropic and realistic nuclear EOS neutron stars (with step-halving verification markers). (b) Relative \texttt{T07} shift on $\mathcal{R}_4^{(x)}$, LVK ($20\text{ Hz}\to f_{\mathrm{ISCO}}$), and ET/CE ($5\text{ Hz}\to f_{\mathrm{ISCO}}$) phase shifts across all 11 binaries.}\end{center}" + "\n"
            r"\section*{4. Isolated Scratch-Mutation Audit (7/7 Rejected)}" + "\n"
            r"All 7 independent mutations ran in isolated temporary directories without touching working files; 7/7 were rejected with exit code 1 and fresh \texttt{all\_passed = False} JSON output:" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrccl}\toprule" + "\n"
            r"Mutation & Runtime & Exit & \texttt{all\_passed} & Injected Fault \\\midrule" + "\n"
            + t_muts + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        )
    else:
        return (
            r"\section*{1. Tudományos hatókör, egzakt definíciók és nyitott szektorok}" + "\n"
            r"Ez a vizsgálat közvetlenül a hitelesített SGR v3 v2 csillagválasz-peremértékfeladat-megoldóból (\texttt{tal\_sgr\_bvp\_core.py}; kiinduló politróp benchmark: \url{https://doi.org/10.5281/zenodo.25645001}, koncepció DOI: \url{https://doi.org/10.5281/zenodo.22983681}) nyeri ki a \textbf{TAL \texttt{T07} harmadrendű adiabatikus csillagérzékenységi blokk} közvetlenül elérhető komponenseit, és pontosan továbbterjeszti azokat a 2PN Einstein--Infeld--Hoffmann (EIH) konzervatív energiába ($\Delta e_4$), a 2PN Kepler-sugárba ($\Delta\rho_2$), a 2PN Stationary-Phase Approximation (SPA) degeneráció utáni maradékba ($\mathcal{R}_4^{(x)}$), valamint az LVK ($20\text{ Hz} \to f_{\mathrm{ISCO}}$) és ET/CE ($5\text{ Hz} \to f_{\mathrm{ISCO}}$) fáziseltolásokba ($\Delta\Psi$)." + "\n"
            r"A rögzített bariontömeg ($M_b = \mathrm{const.}$) melletti $\mathcal{O}(\varepsilon^6)$ világvonal-sorfejtésben:" + "\n"
            r"\begin{align*}\ln m_A(\phi_\infty,\ln\gamma_A) &= \alpha_A \phi + \tfrac{1}{2}\beta_A \phi^2 + \tfrac{1}{6}\beta'_A \phi^3 - \sigma_A \ln\gamma_A + \tfrac{1}{2}\sigma_A^{(2)}(\ln\gamma_A)^2 - \tfrac{1}{6}\sigma_A^{(3)}(\ln\gamma_A)^3 \\ &\quad - \kappa_A \phi\ln\gamma_A - \tfrac{1}{2}\kappa_A^{(\phi\phi\gamma)}\phi^2\ln\gamma_A + \tfrac{1}{2}\kappa_A^{(\phi\gamma\gamma)}\phi(\ln\gamma_A)^2.\end{align*}" + "\n"
            r"\begin{itemize}\setlength{\itemsep}{1.5pt}\setlength{\parskip}{0pt}" + "\n"
            r"\item \textbf{Közös csatolási benchmark:} $\alpha_Y = 4.6993913360149166 \times 10^{-5}$, $c_1 = 5.0 \times 10^{-6}$, $c_2 = 4.00103200026 \times 10^{-6}$, $c_{14} = 4.0 \times 10^{-6}$, $c_{13} = 0$." + "\n"
            r"\item \textbf{Közvetlenül kiszámított rögzített $M_b$ érzékenységek:} $\beta'_A = (\partial^2\alpha_A/\partial\phi_\infty^2)|_{M_b}$ (5 pontos séma, $h = 0.16$ vs $h/2 = 0.08$, független 2. útvonal $\partial^3\ln m_0/\partial\phi_\infty^3$ ellenőrzéssel), $\kappa_A^{(\phi\phi\gamma)} = +(\partial^2\sigma_A/\partial\phi_\infty^2)|_{M_b}$ és $\kappa_A^{(\phi\gamma\gamma)} = +(\partial\sigma_A^{(2)}/\partial\phi_\infty)|_{M_b}$ ($h = 2\times 10^{-5}$ vs $h/2 = 10^{-5}$, direkt és on-shell $\sigma_2$). Az egyensúlyi tömegsorozati deriváltak $\phi_\infty = 0$ mentén ($\mathrm{d}\beta_A/\mathrm{d}\ln M$, $\mathrm{d}\kappa_A/\mathrm{d}\ln M$; $h_M = 0.01$ vs $h_M/2 = 0.005$, 5 pontos Richardson) elkülönítve szerepelnek." + "\n"
            r"\item \textbf{Fizikai eredmény:} A tiszta skalár $\beta'_A \sim 10^{-9}\text{--}10^{-8}$ járuléka elhanyagolható ($\Delta e_4^{(\beta')} \sim 2\times 10^{-18}\text{--}1.9\times 10^{-17}$). A vegyes diszformális--éter érzékenységek $\kappa_A^{(\phi\phi\gamma)} \approx +1.12\text{--}+1.36$ ($\Delta e_4$ $\sim 78\%$-a) és $\kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)} \approx -2.22\text{--}-2.33\times 10^{-3}$ ($\sim 22\%$) közel EOS-univerzális $\sim 1.19\%\text{--}1.25\%$-os relatív eltolódást okoznak az $\mathcal{R}_4^{(x)}$ maradékon ($1.22\%\text{--}1.25\%$ a négy realisztikus $1.46+1.27\,M_\odot$ páron), ami LVK-ban $1.19\%\text{--}2.17\%$, ET/CE-ben $0.042\%\text{--}0.055\%$ relatív fáziseltolódást ad." + "\n"
            f"\\item \\textbf{{Nyíltan megjelölt, még lezáratlan szektorok:}} $\\sigma_A^{{(3)}} = -(\\partial^3\\ln m_A/\\partial(\\ln\\gamma_A)^3)|_{{M_b}}$ (a \\texttt{{T07}} fennmaradó $\\mathcal{{O}}(v^6)$ harmadrendű boost BVP komponense; SLy4 $1.46+1.27\\,M_\\odot$-on $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\sigma_1^{{(3)}} = {s3_1}$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\sigma_2^{{(3)}} = {s3_2}$), \\texttt{{T08}} ($\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta c_2 = {s_c2}$), \\texttt{{R08}}--\\texttt{{R10}} ($\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta f_{{2,T,\\mathrm{{ae}}}} = {s_f2}$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta f_{{4,\\mathrm{{rad}}}} = {s_f4}$) és \\texttt{{D09}}--\\texttt{{D10}}.\n"
            r"\end{itemize}" + "\n"
            r"\section*{2. Harmadrendű csillagérzékenységek és tömegsorozati deriváltak (14 neutroncsillag)}" + "\n"
            r"Rögzített $M_b$ melletti harmadrendű érzékenységek ($\beta'_A$, $\kappa_A^{(\phi\phi\gamma)}$, $\kappa_{A,\mathrm{dir}}^{(\phi\gamma\gamma)}$, $\kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)}$) és $\phi_\infty = 0$ tömegsorozati deriváltak 2 publikált politrópon és 4 Read et al. (2009) realisztikus nukleáris EOS-on (\textbf{SLy4}, \textbf{APR4}, \textbf{MPA1}, \textbf{H4}). Az \texttt{LF} oszlop jelöli a 6 kanonikus csillagot, amelyen $h \to h/2$ lépésfelezés futott:" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrrrcrrrrrr}\toprule" + "\n"
            r"Csillag & $M$ [$M_\odot$] & $R$ [km] & $C$ & LF & $\beta'_A$ & $\kappa_A^{(\phi\phi\gamma)}$ & $\kappa_{A,\mathrm{dir}}^{(\phi\gamma\gamma)}$ & $\kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)}$ & $\mathrm{d}\beta_A/\mathrm{d}\ln M$ & $\mathrm{d}\kappa_A/\mathrm{d}\ln M$ \\\midrule" + "\n"
            + t_stars + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\newpage" + "\n"
            r"\textbf{Lépésfelezési konvergencia ($h \to h/2$, 6 kanonikus csillag, G2 és G3 kapu):} Mind az 5/5 fő kapu átment (\texttt{all\_passed = True}, G1 politróp regresszió $< 2.84\times 10^{-8}$, SPA $\mathcal{R}_4^{(x)} < 10^{-9}$, G4 lineáris vs egzakt $\Delta e_4$ eltérés $\le 1.28\times 10^{-9}$)." + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrrrrrr}\toprule" + "\n"
            r"Kanonikus csillag & $|\Delta\beta'/\beta'|$ & $|\Delta\kappa^{(\phi\phi\gamma)}/\kappa^{(\phi\phi\gamma)}|$ & $|\Delta\kappa_{\mathrm{dir}}^{(\phi\gamma\gamma)}/\kappa_{\mathrm{dir}}^{(\phi\gamma\gamma)}|$ & $|\Delta\kappa_{\mathrm{on}}^{(\phi\gamma\gamma)}/\kappa_{\mathrm{on}}^{(\phi\gamma\gamma)}|$ & $|\Delta(\mathrm{d}\beta/\mathrm{d}\ln M)|_{\mathrm{rel}}$ & $|\Delta(\mathrm{d}\kappa/\mathrm{d}\ln M)|_{\mathrm{rel}}$ \\\midrule" + "\n"
            + t_sh + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\section*{3. A \texttt{T07} blokk kvantitatív hatása a 2PN EIH energiára és a 2PN SPA fázisra (11 bináris)}" + "\n"
            r"A $(\beta'_A, \kappa_A^{(\phi\phi\gamma)}, \kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)})$ érzékenységek egzakt továbbterjesztése a $\Delta e_4$, $\Delta\rho_2$, $\mathcal{R}_4^{(x)}$ mennyiségekre és a $(M_c, \nu)$-elnyelés utáni fáziseltolásokra (indukált 1.5PN nélkül; szimmetrikus párokon egzakt nulla dipól):" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrrrrrrrrr}\toprule" + "\n"
            r"Bináris & $\Delta e_4^{(\beta')}$ & $\Delta e_4^{(\mathrm{T07})}$ & $|\delta e_4|_{\mathrm{lin/ex}}$ & $\mathcal{R}_4^{(\mathrm{cl})}$ & $\Delta\mathcal{R}_4^{(\mathrm{T07})}$ & $|\Delta\mathcal{R}_4/\mathcal{R}_4|$ & $\Delta\Psi_{\mathrm{LVK}}^{(\mathrm{T07})}$ [rad] & LVK rel. & ET/CE rel. \\\midrule" + "\n"
            + t_bins + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\begin{center}\includegraphics[width=0.83\textwidth]{tal_t07_sensitivity_impact.png}\\[2pt]" + "\n"
            r"{\footnotesize\textbf{1. ábra.} (a) Rögzített $M_b$ harmadrendű csillagérzékenységek politróp és realisztikus nukleáris EOS neutroncsillagokon (lépésfelezési jelölőkkel). (b) A \texttt{T07} blokk relatív eltolása az $\mathcal{R}_4^{(x)}$, LVK ($20\text{ Hz}\to f_{\mathrm{ISCO}}$) és ET/CE ($5\text{ Hz}\to f_{\mathrm{ISCO}}$) fáziseltolásokon mind a 11 binárisra.}\end{center}" + "\n"
            r"\section*{4. Izolált scratch-mutációs audit (7/7 elutasítva)}" + "\n"
            r"Mind a 7 független mutáció izolált ideiglenes könyvtárban futott a munkakönyvtár fájljainak érintése nélkül; 7/7 1-es kilépési kóddal és friss \texttt{all\_passed = False} JSON kimenettel elutasításra került:" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrccl}\toprule" + "\n"
            r"Mutáció & Futásidő & Kilépés & \texttt{all\_passed} & Injektált hiba \\\midrule" + "\n"
            + t_muts + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        )


def compile_pdf(lang: str) -> None:
    lic = tex_esc(LIC[lang])
    if lang == "EN":
        title = r"Third-Order Adiabatic Stellar Sensitivities (TAL \texttt{T07}) and 2PN EIH / SPA Gravitational-Wave Phase Impact"
        author = "David Szabolcsi (ORCID: 0009-0005-6300-074X)"
        date = "December 26, 2026"
    else:
        title = r"Harmadrendű adiabatikus csillagérzékenységek (TAL \texttt{T07}) és 2PN EIH / SPA gravitációshullám-fázis hatásvizsgálat"
        author = "Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)"
        date = "2026. december 26."

    pre = "\n".join([
        r"\documentclass[8.5pt,a4paper]{article}",
        r"\usepackage[margin=1.15cm,bottom=1.75cm,top=1.15cm,footskip=0.75cm]{geometry}",
        r"\usepackage{fontspec}",
        r"\setmainfont{DejaVu Serif}\setsansfont{DejaVu Sans}\setmonofont{DejaVu Sans Mono}",
        r"\usepackage{amsmath,amssymb,booktabs,array,calc,graphicx,fancyhdr,xcolor,tcolorbox,adjustbox}",
        r"\usepackage{xurl}",
        r"\usepackage[hidelinks]{hyperref}",
        r"\sloppy",
        r"\setlength{\tabcolsep}{2.8pt}",
        r"\setlength{\parskip}{1.8pt}",
        r"\usepackage{titlesec}\titlespacing*{\section}{0pt}{6pt}{2.5pt}",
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
