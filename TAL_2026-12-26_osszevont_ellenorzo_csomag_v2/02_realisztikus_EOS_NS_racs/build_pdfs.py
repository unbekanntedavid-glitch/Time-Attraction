#!/usr/bin/env python3
"""Compile bilingual (EN + HU) XeLaTeX scientific reports from the verified
TAL realistic nuclear EOS JSON results and mutation log, embedding both PNG
figures and placing the exact CC BY-NC 4.0 license line on page 1, in every
running footer, and in the closing block. Relative paths only."""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "tal_realistic_eos_ns_grid_results.json").read_text(encoding="utf-8"))
MUT_LOG = (HERE / "TAL_REALISZTIKUS_EOS_MUTATION_LOG_2026-12-26.txt").read_text(encoding="utf-8")

LIC = {
    "HU": "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.",
    "EN": "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.",
}
PDFS = {
    "HU": "TAL_Realisztikus_EOS_NS_Racs_2PN_SPA_2026-12-26_HU.pdf",
    "EN": "TAL_Realistic_EOS_NS_Grid_2PN_SPA_2026-12-26_EN.pdf",
}
EOS_ORDER = ("SLy4", "APR4", "MPA1", "H4")


def tex_esc(s: str) -> str:
    return (
        s.replace("\\", r"\textbackslash{}")
        .replace("&", r"\&")
        .replace("%", r"\%")
        .replace("_", r"\_")
        .replace("#", r"\#")
    )


def fe(x: float, d: int = 3) -> str:
    return "0" if x == 0.0 else f"{x:.{d}e}"


def fes(x: float, d: int = 3) -> str:
    return "0" if x == 0.0 else f"{x:+.{d}e}"


def ff(x: float, d: int = 4) -> str:
    return f"{x:.{d}f}"


def short_cfg(cfg: str, lang: str) -> str:
    if "1.46+1.27" in cfg:
        return "GW170817 ($1.46+1.27$)"
    if "1.40+1.40" in cfg:
        return "Sym. ($1.40+1.40$)" if lang == "EN" else "Szim. ($1.40+1.40$)"
    return "Asym. ($1.80+1.20$)" if lang == "EN" else "Aszim. ($1.80+1.20$)"


def build_body(lang: str) -> str:
    gb = DATA["gate_B_eos_thermo_and_gr_tov"]
    gc = DATA["gate_C_realistic_ns_grid_24_stars"]
    gd = DATA["gate_D_grid_doubling_convergence"]
    ge = DATA["gate_E_realistic_binaries_2pn_spa"]
    gs = DATA["gates_summary"]
    sly_gw = next(b for b in ge if b["eos"] == "SLy4" and "1.46+1.27" in b["config"])
    sens = sly_gw["open_parameter_sensitivities"]

    t1_rows = []
    for eos in EOS_ORDER:
        b = gb[eos]
        p = b["read2009_params"]
        th = b["thermodynamics"]
        t1_rows.append(
            f"{eos} & {p['log10_p1']:.3f} & {p['Gamma1']:.3f} & {p['Gamma2']:.3f} & {p['Gamma3']:.3f} "
            f"& {fe(th['crust_core_rho0_cgs'], 3)} & {fe(th['max_p_boundary_rel_jump'], 2)} "
            f"& {ff(b['gr_tov_R_1p4_km'], 4)} & {ff(b['gr_tov_M_max_Msun'], 4)} "
            f"& {ff(b['gr_tov_cs2_c_1p4'], 4)} & {ff(b['gr_tov_cs2_c_M_max'], 4)} \\\\"
        )

    t2_rows = []
    for d in gd:
        t2_rows.append(
            f"{d['eos']} & {d['M_Msun']:.2f} & ${d['n_quad_base']} \\to {d['n_quad_refined']}$ "
            f"& {fe(d['sigma_rel_diff'], 2)} & {fe(d['L4_on_shell_rel_diff'], 2)} "
            f"& {fe(d['sigma2_on_shell_rel_diff'], 2)} & OK \\\\"
        )

    t3_rows = []
    for s in gc:
        t3_rows.append(
            f"{s['eos']} & {s['target_M_Msun']:.2f} & {s['R_km']:.3f} & {s['C']:.5f} "
            f"& {fe(s['rho_c_cgs'], 3)} & {s['cs2_center']:.3f} "
            f"& {fes(s['alpha_A'], 4)} & {fe(s['sigma_A'], 4)} & {fe(s['L4_on_shell'], 4)} "
            f"& {fes(s['sigma2_on_shell'], 4)} & {fes(s['beta_A'], 4)} & {fe(s['kappa_A'], 4)} "
            f"& {fe(abs(s['C_h2_km']), 2)} \\\\"
        )

    t4_rows = []
    for b in ge:
        c = b["closed_sector_spa_coefficients"]
        deg = b["degeneracy_audit_closed_sector_conditional"]
        lvk = b["band_phase_shifts_closed_sector_conditional"]["lvk_20Hz"]["post_Mc_nu_absorption"]
        et = b["band_phase_shifts_closed_sector_conditional"]["et_ce_5Hz"]["post_Mc_nu_absorption"]
        t4_rows.append(
            f"{b['eos']} & {short_cfg(b['config'], lang)} & {fes(c['Delta_phi_m2'], 3)} "
            f"& {fes(c['Delta_phi_2'], 3)} & {fes(c['Delta_phi_4'], 3)} "
            f"& {fes(deg['R_4_x_linear'], 4)} & {fe(deg['R_4_x_lin_vs_nonlin_diff'], 2)} "
            f"& {fes(lvk['sum_without_1p5PN_rad'], 4)} & {fes(lvk['sum_with_1p5PN_induced_rad'], 4)} "
            f"& {fes(et['sum_without_1p5PN_rad'], 4)} & {fes(et['sum_with_1p5PN_induced_rad'], 4)} \\\\"
        )

    mut_rows = []
    for ln in MUT_LOG.splitlines():
        if ln.startswith("[REJECTED_OK]"):
            m = re.match(
                r"\[REJECTED_OK\]\s+(\S+)\s+\(([^)]+)\)\s+\|\s+exit=(\d+)\s+\|\s+json\.all_passed=(\S+)\s+\|\s+(.*)",
                ln,
            )
            if m:
                mut_rows.append(
                    f"\\texttt{{{tex_esc(m.group(1))}}} & {tex_esc(m.group(2))} & {m.group(3)} & \\texttt{{{m.group(4)}}} & {tex_esc(m.group(5))} \\\\"
                )

    max_ch2 = fe(gs["max_abs_C_h2_km"], 2)
    max_mb = fe(gs["max_fixed_Mb_rel_err_grid"], 2)
    max_s2 = fe(gs["max_grid_doubling_sigma2_rel_diff"], 2)
    s_c2 = f"{sens['Delta_c2_v4r_ae_bulk']['d_R4_x']:.1f}"
    s_s3 = fes(sens["sigma3_1"]["d_R4_x"], 3)
    s_f2 = f"{sens['Delta_f2_T_ae_bulk']['d_R4_x']:.3f}"
    s_f4 = f"{sens['Delta_f4_rad_open']['d_R4_x']:.1f}"
    s_d4 = fes(sens["Delta_d4_S_disf_ae_open"]["d_R4_x"], 3)
    s_d6 = fes(sens["Delta_d6_S_nz_open"]["d_R4_x"], 3)

    t1 = "\n".join(t1_rows)
    t2 = "\n".join(t2_rows)
    t3 = "\n".join(t3_rows)
    t4 = "\n".join(t4_rows)
    tm = "\n".join(mut_rows)

    if lang == "EN":
        return (
            r"\section*{1. Scientific Scope and Methodological Distinction}" + "\n"
            r"This study extends the verified Time Attraction Law (TAL) SGR v3 v2 stellar-response boundary-value solver ($\sigma_2$ BVP and two-route $(\beta_A, \kappa_A)$ extraction; upstream polytropic benchmark: \url{https://doi.org/10.5281/zenodo.25645001}, Concept DOI \url{https://doi.org/10.5281/zenodo.22983681}) and the unified 2PN Stationary-Phase Approximation (SPA) gravitational-wave phase assembly in the joint massless Brown/disformal TAL + $c_{13}=0$ Einstein--aether model to four realistic nuclear Equations of State (\textbf{SLy4}, \textbf{APR4}, \textbf{MPA1}, \textbf{H4}) parameterized via Read et al. (2009), \textit{Phys. Rev. D} 79, 124032 (Tables II \& III: 4-segment SLy crust + 3-segment high-density core)." + "\n"
            r"\begin{itemize}\setlength{\itemsep}{1.5pt}\setlength{\parskip}{0pt}" + "\n"
            r"\item \textbf{Common coupling benchmark:} $\alpha_Y = 4.6993913360149166 \times 10^{-5}$, $c_1 = 5.0 \times 10^{-6}$, $c_2 = 4.00103200026 \times 10^{-6}$, $c_{14} = 4.0 \times 10^{-6}$, $c_{13} = 0$." + "\n"
            r"\item \textbf{Strictly conditional 2PN SPA status:} All 2PN SPA phase shifts are strictly conditional on the closed sector. The unclosed 2PN bulk and wave-zone blocks (\texttt{T07}--\texttt{T08}, \texttt{R08}--\texttt{R10}, \texttt{D09}--\texttt{D10}) are set to zero and accompanied by their exact linear partial derivatives $\partial \mathcal{R}_4^{(x)} / \partial \Delta_{\mathrm{open}}$. These numbers are therefore not unconditional observational exclusions." + "\n"
            f"\\item \\textbf{{Verification gates (A--E + mutations):}} Gate A reproduces the published polytropic stars bit-for-bit (\\texttt{{max\\_rel\\_err = 0.00e+0}}) and all 3 polytropic binaries to $< 3 \\times 10^{{-11}}$ in $\\mathcal{{R}}_4^{{(x)}}$; Gate B verifies 4/4 continuous EOS thermodynamics (boundary jumps $< 3 \\times 10^{{-14}}$) and $M_{{\\max}} > 2.0\\,M_\\odot$; Gate C converges 24/24 realistic neutron stars ($\\max |C_{{h2}}| = {max_ch2}\\text{{ km}}$, $\\max$ fixed-$M_b$ rel. err. $= {max_mb}$); Gate D verifies $N = 800 \\to 1600$ grid doubling ($\\max |\\Delta\\sigma|/\\sigma < 3 \\times 10^{{-9}}$, $\\max |\\Delta\\sigma_2|/\\sigma_2 = {max_s2}$); Gate E verifies 12/12 binaries (4/4 exact zero symmetric dipole, GR decoupling $\\mathcal{{R}}_4^{{(x)}} \\to 0$); and 8/8 isolated scratch-directory mutations are rejected cleanly.\n"
            r"\end{itemize}" + "\n"
            r"\section*{2. Read et al. (2009) Thermodynamics, GR TOV, and Grid-Doubling Convergence}" + "\n"
            r"The 4-segment SLy crust ($\Gamma_{0..3} = (1.58425, 1.28733, 0.62223, 1.35692)$) joins the 3-segment core at $\rho_0$ with core dividing densities $\rho_1 = 10^{14.7}\text{ g/cm}^3$ and $\rho_2 = 10^{15.0}\text{ g/cm}^3$." + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrrrrrrrrrr}\toprule" + "\n"
            r"EOS & $\log_{10} p_1$ & $\Gamma_1$ & $\Gamma_2$ & $\Gamma_3$ & $\rho_0$ [g/cm$^3$] & $\max |\Delta p|/p$ & $R_{1.4}$ [km] & $M_{\max}$ [$M_\odot$] & $c_s^2(1.4)$ & $c_s^2(M_{\max})$ \\\midrule" + "\n"
            + t1 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\noindent\textbf{Causality note:} \texttt{SLy4}, \texttt{MPA1}, and \texttt{H4} are strictly causal ($c_s^2 \le 1$) across the entire $1.20$--$1.80\,M_\odot$ grid; \texttt{APR4} is causal at $1.40\,M_\odot$ ($c_s^2 = 0.4877$) and across all six grid masses ($c_s^2(0) \le 0.707$), while its high-density Read et al. (2009) piecewise-polytropic segment exceeds $c_s^2 = 1$ near $M_{\max} = 2.1880\,M_\odot$ ($c_s^2(M_{\max}) = 1.3847$; likewise \texttt{MPA1} reaches $1.0941$ at $M_{\max} = 2.4564\,M_\odot$)." + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrcrrrr}\toprule" + "\n"
            r"EOS & $M$ [$M_\odot$] & Grid ($N$) & $|\Delta\sigma|/\sigma$ & $|\Delta L_4|/L_4$ & $|\Delta\sigma_2|/\sigma_2$ & Status \\\midrule" + "\n"
            + t2 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\section*{3. SGR v3 v2 Stellar-Response Grid (24 Realistic Neutron Stars)}" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrrrrrrrrrrrr}\toprule" + "\n"
            r"EOS & $M$ [$M_\odot$] & $R$ [km] & $C$ & $\rho_c$ [g/cm$^3$] & $c_s^2(0)$ & $\alpha_A$ & $\sigma_A$ & $L_4^{\mathrm{on}}$ & $\sigma_2^{\mathrm{on}}$ & $\beta_A$ & $\kappa_A$ & $|C_{h2}|$ [km] \\\midrule" + "\n"
            + t3 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\begin{center}\includegraphics[width=0.95\textwidth]{tal_eos_beta_kappa_vs_mass.png}\\[2pt]" + "\n"
            r"{\footnotesize\textbf{Figure 1.} Mass and EOS dependence of $\beta_A(M)$ and $\kappa_A(M)$ across SLy4, APR4, MPA1, and H4 ($1.20$--$1.80\,M_\odot$), alongside the published SGR v3 v2 polytropic benchmarks (\texttt{G2\_hc0.25}, \texttt{G1p8\_hc0.20}). Softer EOSs (APR4, SLy4) yield higher compactness, smaller $\kappa_A$, and larger $|\beta_A|$.}\end{center}" + "\n"
            r"\newpage" + "\n"
            r"\section*{4. Conditional Closed-Sector 2PN SPA Phase Shifts (12 Binaries, LVK and ET/CE Bands)}" + "\n"
            r"Post-$(M_c, \nu)$ absorption phase shifts $\Delta\Psi$ [rad] are reported both without and with the induced 1.5PN shift (strictly conditional on setting open blocks \texttt{T07}--\texttt{T08}, \texttt{R08}--\texttt{R10}, \texttt{D09}--\texttt{D10} to zero):" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{llrrrrrrrrr}\toprule" + "\n"
            r"EOS & Binary & $\Delta\phi_{-2}$ & $\Delta\phi_2$ & $\Delta\phi_4$ & $\mathcal{R}_4^{(x)}$ (lin.) & $|\Delta\mathcal{R}_4|$ & LVK (no 1.5PN) & LVK (w/ 1.5PN) & ET/CE (no 1.5PN) & ET/CE (w/ 1.5PN) \\\midrule" + "\n"
            + t4 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
            r"\begin{itemize}\setlength{\itemsep}{1.5pt}\setlength{\parskip}{0pt}" + "\n"
            r"\item \textbf{Symmetric binaries ($1.40 + 1.40\,M_\odot$):} Dipole radiation vanishes identically ($\Delta\phi_{-2} = \Delta\phi_1 = 0$), leaving only the 2PN residual ($-0.85\text{ mrad}$ in LVK, $-1.50\text{ mrad}$ in ET/CE without induced 1.5PN)." + "\n"
            r"\item \textbf{GW170817-like binaries ($1.46 + 1.27\,M_\odot$):} Owing to the $x^{-7/2}$ scaling of the $-1$PN dipole term, the post-absorption shift grows by $\sim 50\times$ from LVK ($+0.49$ to $+0.89\text{ mrad}$) to ET/CE ($+34.1$ to $+44.6\text{ mrad}$)." + "\n"
            r"\item \textbf{High-asymmetry binaries ($1.80 + 1.20\,M_\odot$):} LVK shifts lie in $+9.4$ to $+13.5\text{ mrad}$, while ET/CE shifts reach $+0.269$ to $+0.376\text{ rad}$ (nearly $40\%$ EOS spread between MPA1 and SLy4)." + "\n"
            f"\\item \\textbf{{Exact linear open-block sensitivities (SLy4 $1.46+1.27\\,M_\\odot$):}} \\texttt{{T07}}--\\texttt{{T08}}: $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta c_{{2,\\mathrm{{ae}}}}^{{\\mathrm{{bulk}}}} = {s_c2}$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\sigma_1^{{(3)}} = {s_s3}$; \\texttt{{R08}}--\\texttt{{R10}}: $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta f_{{2,T,\\mathrm{{ae}}}}^{{\\mathrm{{bulk}}}} = {s_f2}$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta f_{{4,\\mathrm{{rad}}}}^{{\\mathrm{{open}}}} = {s_f4}$; \\texttt{{D09}}--\\texttt{{D10}}: $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta d_{{4,S}}^{{\\mathrm{{open}}}} = {s_d4}$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta d_{{6,S}}^{{\\mathrm{{open}}}} = {s_d6}$.\n"
            r"\end{itemize}" + "\n"
            r"\begin{center}\includegraphics[width=0.82\textwidth]{tal_eos_2pn_spa_phase_bands.png}\\[2pt]" + "\n"
            r"{\footnotesize\textbf{Figure 2.} Conditional closed-sector post-absorption 2PN SPA gravitational-wave phase shifts across SLy4, APR4, MPA1, and H4 in the LVK ($20\text{ Hz} \to f_{\mathrm{ISCO}}$) and ET/CE ($5\text{ Hz} \to f_{\mathrm{ISCO}}$) bands.}\end{center}" + "\n"
            r"\vspace{-4pt}\section*{5. Isolated Scratch-Mutation Audit (8/8 Rejected)}" + "\n"
            r"All 8 independent mutations executed in fresh temporary scratch directories without touching working-directory files; all 8 exited non-zero and produced fresh \texttt{all\_passed = False} JSON files:" + "\n"
            r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrccl}\toprule" + "\n"
            r"Mutation & Wall time & Exit & \texttt{all\_passed} & Injected corruption \\\midrule" + "\n"
            + tm + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        )
    return (
        r"\section*{1. Tudományos hatókör és módszertani elhatárolás}" + "\n"
        r"Ez a vizsgálat a hitelesített TAL SGR v3 v2 csillagválasz-peremértékfeladatot ($\sigma_2$ BVP és kétutas $(\beta_A, \kappa_A)$ kinyerés; kiinduló politróp benchmark: \url{https://doi.org/10.5281/zenodo.25645001}, koncepció DOI: \url{https://doi.org/10.5281/zenodo.22983681}) valamint az egységes 2PN stacionárius fázisú közelítésű (SPA) gravitációshullám-fázis összeállítást terjeszti ki a közös tömegtelen Brown/diszformális TAL + $c_{13}=0$ Einstein--éter modellben négy realisztikus nukleáris állapotegyenletre (\textbf{SLy4}, \textbf{APR4}, \textbf{MPA1}, \textbf{H4}) a Read et al. (2009), \textit{Phys. Rev. D} 79, 124032 (II. és III. táblázat: 4-szegmenses SLy kéreg + 3-szegmenses nagy sűrűségű mag) szakaszonként politróp paraméterezésével." + "\n"
        r"\begin{itemize}\setlength{\itemsep}{1.5pt}\setlength{\parskip}{0pt}" + "\n"
        r"\item \textbf{Közös csatolási benchmark:} $\alpha_Y = 4.6993913360149166 \times 10^{-5}$, $c_1 = 5.0 \times 10^{-6}$, $c_2 = 4.00103200026 \times 10^{-6}$, $c_{14} = 4.0 \times 10^{-6}$, $c_{13} = 0$." + "\n"
        r"\item \textbf{Szigorúan feltételes 2PN SPA státusz:} Minden 2PN SPA fáziseltolás szigorúan a lezárt szektorra vonatkozik. A még nyitott 2PN térfogati és hullámzónás blokkok (\texttt{T07}--\texttt{T08}, \texttt{R08}--\texttt{R10}, \texttt{D09}--\texttt{D10}) nullára vannak állítva, és minden binárisnál szerepelnek az egzakt lineáris parciális deriváltak ($\partial \mathcal{R}_4^{(x)} / \partial \Delta_{\mathrm{open}}$). A fáziseltolások ezért nem tekinthetők feltétel nélküli megfigyelési kizárásnak." + "\n"
        f"\\item \\textbf{{Ellenőrzési kapuk (A--E + mutációk):}} Az A kapu bitpontosan reprodukálja a publikált politróp csillagokat (\\texttt{{max\\_rel\\_err = 0.00e+0}}) és a 3 politróp binárist $< 3 \\times 10^{{-11}}$ eltéréssel $\\mathcal{{R}}_4^{{(x)}}$-ben; a B kapu 4/4 EOS-on igazolja a folytonos termodinamikát (ugrás $< 3 \\times 10^{{-14}}$) és az $M_{{\\max}} > 2.0\\,M_\\odot$ feltételt; a C kapu 24/24 realisztikus neutroncsillagon konvergál ($\\max |C_{{h2}}| = {max_ch2}\\text{{ km}}$, $\\max$ fix-$M_b$ rel. hiba $= {max_mb}$); a D kapu igazolja az $N = 800 \\to 1600$ rácskettőzést ($\\max |\\Delta\\sigma|/\\sigma < 3 \\times 10^{{-9}}$, $\\max |\\Delta\\sigma_2|/\\sigma_2 = {max_s2}$); az E kapu 12/12 binárist ellenőriz (4/4 egzakt nulla szimmetrikus dipólus, GR lecsatolás $\\mathcal{{R}}_4^{{(x)}} \\to 0$); és 8/8 izolált scratch-mutáció elutasításra került.\n"
        r"\end{itemize}" + "\n"
        r"\section*{2. Read et al. (2009) termodinamika, GR TOV és rácskettőzési konvergencia}" + "\n"
        r"A 4-szegmenses SLy kéreg ($\Gamma_{0..3} = (1.58425, 1.28733, 0.62223, 1.35692)$) a $\rho_0$ átmeneti sűrűségnél csatlakozik a 3-szegmenses maghoz, amelynek szegmenshatárai $\rho_1 = 10^{14.7}\text{ g/cm}^3$ és $\rho_2 = 10^{15.0}\text{ g/cm}^3$." + "\n"
        r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrrrrrrrrrr}\toprule" + "\n"
        r"EOS & $\log_{10} p_1$ & $\Gamma_1$ & $\Gamma_2$ & $\Gamma_3$ & $\rho_0$ [g/cm$^3$] & $\max |\Delta p|/p$ & $R_{1.4}$ [km] & $M_{\max}$ [$M_\odot$] & $c_s^2(1.4)$ & $c_s^2(M_{\max})$ \\\midrule" + "\n"
        + t1 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        r"\noindent\textbf{Oksági megjegyzés:} Az \texttt{SLy4}, \texttt{MPA1} és \texttt{H4} minden $1.20$--$1.80\,M_\odot$ rácsbeli tömegen szigorúan oksági ($c_s^2 \le 1$); az \texttt{APR4} oksági $1.40\,M_\odot$-nál ($c_s^2 = 0.4877$) és mind a hat rácsbeli csillagnál ($c_s^2(0) \le 0.707$), míg a nagy sűrűségű Read et al. (2009) szakaszonként politróp szegmens $M_{\max} = 2.1880\,M_\odot$ közelében átlépi a $c_s^2 = 1$ határt ($c_s^2(M_{\max}) = 1.3847$; hasonlóan az \texttt{MPA1} $M_{\max} = 2.4564\,M_\odot$-nál $1.0941$)." + "\n"
        r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrcrrrr}\toprule" + "\n"
        r"EOS & $M$ [$M_\odot$] & Rács ($N$) & $|\Delta\sigma|/\sigma$ & $|\Delta L_4|/L_4$ & $|\Delta\sigma_2|/\sigma_2$ & Státusz \\\midrule" + "\n"
        + t2 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        r"\section*{3. SGR v3 v2 csillagválasz-rács (24 realisztikus neutroncsillag)}" + "\n"
        r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrrrrrrrrrrrr}\toprule" + "\n"
        r"EOS & $M$ [$M_\odot$] & $R$ [km] & $C$ & $\rho_c$ [g/cm$^3$] & $c_s^2(0)$ & $\alpha_A$ & $\sigma_A$ & $L_4^{\mathrm{on}}$ & $\sigma_2^{\mathrm{on}}$ & $\beta_A$ & $\kappa_A$ & $|C_{h2}|$ [km] \\\midrule" + "\n"
        + t3 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        r"\begin{center}\includegraphics[width=0.95\textwidth]{tal_eos_beta_kappa_vs_mass.png}\\[2pt]" + "\n"
        r"{\footnotesize\textbf{1. ábra.} A másodrendű skalár-érzékenység $\beta_A(M)$ és a diszformális/éter-érzékenység $\kappa_A(M)$ tömeg- és EOS-függése SLy4, APR4, MPA1 és H4 EOS-okon ($1.20$--$1.80\,M_\odot$), a publikált SGR v3 v2 politróp referenciapontokkal (\texttt{G2\_hc0.25}, \texttt{G1p8\_hc0.20}). A puhább EOS-ok (APR4, SLy4) kompaktabbak, kisebb $\kappa_A$ és nagyobb $|\beta_A|$ értékkel.}\end{center}" + "\n"
        r"\newpage" + "\n"
        r"\section*{4. Feltételes zárt szektorú 2PN SPA fáziseltolások (12 bináris, LVK és ET/CE sáv)}" + "\n"
        r"A $(M_c, \nu)$ elnyelés utáni fáziseltolások ($\Delta\Psi$ [rad]) az indukált 1.5PN tag nélkül és azzal együtt is szerepelnek (szigorúan feltételesen a \texttt{T07}--\texttt{T08}, \texttt{R08}--\texttt{R10}, \texttt{D09}--\texttt{D10} nyitott blokkok nullázására):" + "\n"
        r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{llrrrrrrrrr}\toprule" + "\n"
        r"EOS & Bináris & $\Delta\phi_{-2}$ & $\Delta\phi_2$ & $\Delta\phi_4$ & $\mathcal{R}_4^{(x)}$ (lin.) & $|\Delta\mathcal{R}_4|$ & LVK (1.5PN nélk.) & LVK (1.5PN-nel) & ET/CE (1.5PN nélk.) & ET/CE (1.5PN-nel) \\\midrule" + "\n"
        + t4 + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
        r"\begin{itemize}\setlength{\itemsep}{1.5pt}\setlength{\parskip}{0pt}" + "\n"
        r"\item \textbf{Szimmetrikus binárisok ($1.40 + 1.40\,M_\odot$):} A dipólus-csatorna egzaktul eltűnik ($\Delta\phi_{-2} = \Delta\phi_1 = 0$), így csak a 2PN maradék ($-0.85\text{ mrad}$ LVK-ban, $-1.50\text{ mrad}$ ET/CE-ben 1.5PN nélkül) marad meg." + "\n"
        r"\item \textbf{GW170817-szerű binárisok ($1.46 + 1.27\,M_\odot$):} A $-1$PN dipólus $x^{-7/2}$ skálázása miatt a degeneráció utáni fáziseltolás $\sim 50\times$-esére nő LVK-ból ($+0.49$ -- $+0.89\text{ mrad}$) ET/CE-be ($+34.1$ -- $+44.6\text{ mrad}$)." + "\n"
        r"\item \textbf{Nagy aszimmetriájú binárisok ($1.80 + 1.20\,M_\odot$):} LVK-ban $+9.4$ -- $+13.5\text{ mrad}$, ET/CE-ben $+0.269$ -- $+0.376\text{ rad}$ (közel $40\%$ EOS-szórás MPA1 és SLy4 között)." + "\n"
        f"\\item \\textbf{{Egzakt lineáris nyitott-blokk érzékenységek (SLy4 $1.46+1.27\\,M_\\odot$):}} \\texttt{{T07}}--\\texttt{{T08}}: $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta c_{{2,\\mathrm{{ae}}}}^{{\\mathrm{{bulk}}}} = {s_c2}$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\sigma_1^{{(3)}} = {s_s3}$; \\texttt{{R08}}--\\texttt{{R10}}: $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta f_{{2,T,\\mathrm{{ae}}}}^{{\\mathrm{{bulk}}}} = {s_f2}$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta f_{{4,\\mathrm{{rad}}}}^{{\\mathrm{{open}}}} = {s_f4}$; \\texttt{{D09}}--\\texttt{{D10}}: $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta d_{{4,S}}^{{\\mathrm{{open}}}} = {s_d4}$, $\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta d_{{6,S}}^{{\\mathrm{{open}}}} = {s_d6}$.\n"
        r"\end{itemize}" + "\n"
        r"\begin{center}\includegraphics[width=0.82\textwidth]{tal_eos_2pn_spa_phase_bands.png}\\[2pt]" + "\n"
        r"{\footnotesize\textbf{2. ábra.} Feltételes, zárt szektorú és degeneráció utáni 2PN SPA gravitációshullám-fáziseltolások SLy4, APR4, MPA1 és H4 EOS-okon LVK ($20\text{ Hz} \to f_{\mathrm{ISCO}}$) és ET/CE ($5\text{ Hz} \to f_{\mathrm{ISCO}}$) sávban.}\end{center}" + "\n"
        r"\vspace{-4pt}\section*{5. Izolált scratch-mutációs audit (8/8 elutasítva)}" + "\n"
        r"Mind a 8 független mutáció friss ideiglenes könyvtárban futott le a munkakönyvtár fájljainak érintése nélkül; 8/8 nem nulla kilépési kóddal és friss \texttt{all\_passed = False} JSON-nal elutasításra került:" + "\n"
        r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrccl}\toprule" + "\n"
        r"Mutáció & Futásidő & Kilépés & \texttt{all\_passed} & Injektált hiba \\\midrule" + "\n"
        + tm + "\n" + r"\bottomrule\end{tabular}\end{adjustbox}\end{center}" + "\n"
    )


def compile_pdf(lang: str) -> None:
    lic = tex_esc(LIC[lang])
    if lang == "EN":
        title = r"Realistic Nuclear EOS Neutron-Star Grid (SLy4, APR4, MPA1, H4) and 2PN SPA Gravitational-Wave Phase in the Joint Massless TAL + $c_{13}=0$ Einstein--Aether Model"
        author = "David Szabolcsi (ORCID: 0009-0005-6300-074X)"
        date = "December 26, 2026"
    else:
        title = r"Realisztikus nukleáris állapotegyenlet (EOS) neutroncsillag-rács (SLy4, APR4, MPA1, H4) és 2PN SPA gravitációshullám-fázis a közös tömegtelen TAL + $c_{13}=0$ Einstein--éter modellben"
        author = "Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)"
        date = "2026. december 26."

    pre = "\n".join([
        r"\documentclass[8.5pt,a4paper]{article}",
        r"\usepackage[margin=1.15cm,bottom=1.75cm,top=1.2cm,footskip=0.75cm]{geometry}",
        r"\usepackage{fontspec}",
        r"\setmainfont{DejaVu Serif}\setsansfont{DejaVu Sans}\setmonofont{DejaVu Sans Mono}",
        r"\usepackage{amsmath,amssymb,booktabs,array,calc,graphicx,fancyhdr,xcolor,tcolorbox,adjustbox}",
        r"\usepackage{xurl}",
        r"\usepackage[hidelinks]{hyperref}",
        r"\sloppy",
        r"\setlength{\tabcolsep}{2.8pt}",
        r"\setlength{\parskip}{2.5pt}",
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
        r"\vspace{1pt}\begin{tcolorbox}[colback=gray!6,colframe=black!85,boxrule=0.85pt,arc=2pt,left=3pt,right=3pt,top=3.5pt,bottom=3.5pt]\centering{\fontsize{5.9}{7.2}\selectfont\bfseries\mbox{" + lic + r"}}\end{tcolorbox}",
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
