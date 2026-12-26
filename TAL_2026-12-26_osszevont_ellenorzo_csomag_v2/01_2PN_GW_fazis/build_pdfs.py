#!/usr/bin/env python3
"""Generate bilingual (EN + HU) scientific Markdown notes from the four verified
2PN TAL JSON result files and compile both PDFs with XeLaTeX (CC BY-NC 4.0 on
page 1, every running footer, and closing block). Relative paths only."""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

EIH = json.loads((HERE / "tal_2pn_eih_results.json").read_text(encoding="utf-8"))
ND = json.loads((HERE / "tal_nondipole_flux_results.json").read_text(encoding="utf-8"))
DIP = json.loads((HERE / "tal_dipole_d4_results.json").read_text(encoding="utf-8"))
SPA = json.loads((HERE / "tal_2pn_spa_phase_results.json").read_text(encoding="utf-8"))

LIC = {
    "HU": "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.",
    "EN": "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.",
}
NOTES = {
    "HU": "TAL_2PN_GW_Fazis_Levezetes_2026-12-26_HU.md",
    "EN": "TAL_2PN_GW_Phase_Derivation_2026-12-26_EN.md",
}
PDFS = {
    "HU": "TAL_2PN_GW_Fazis_Levezetes_2026-12-26_HU.pdf",
    "EN": "TAL_2PN_GW_Phase_Derivation_2026-12-26_EN.pdf",
}
LIST_RE = re.compile(r"^(- |\d+\. )")


def fmt_e(x: float, d: int = 3) -> str:
    if x == 0.0:
        return "0"
    return f"{x:+.{d}e}"


def fmt_f(x: float, d: int = 6) -> str:
    return f"{x:.{d}f}"


def short_bin(name: str) -> str:
    return (
        name.replace("G2_hc0.25", "G2")
        .replace("G1p8_hc0.20", "G1p8")
        .replace(" + ", "+")
    )


def write_markdown_notes() -> None:
    b_eih = EIH["benchmark_numerical_evaluations"]
    b_nd = ND["benchmark_numerical_evaluations"]
    b_dip = DIP["benchmark_numerical_evaluations"]
    b_spa = SPA["benchmark_numerical_evaluations"]
    BT = chr(96)

    en = [
        r"# 2PN Gravitational-Wave Inspiral Phase in the Joint Massless TAL + $c_{13}=0$ Einstein--Aether Model",
        "",
        "**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  ",
        "**Date:** December 26, 2026  ",
        f"**{LIC['EN']}**",
        "",
        "## 1. Scientific Scope and Methodological Distinction",
        "",
        r"This derivation evaluates the circular-orbit two-body inspiral dynamics and Stationary-Phase Approximation (SPA) Fourier gravitational-wave phase $\Psi(f)$ up to 2PN order in the joint massless Brown/disformal Time Attraction Law (TAL) + $c_{13}=0$ Einstein--aether ($m_\phi = 0$, $G_{\rm Cav} = 1$) model. Four exact rational SymPy modules (zero floating-point atoms in all symbolic expressions) establish the conservative binding energy ($e_2^{\rm TAL}$, $e_4^{\rm TAL}$), the 0PN--1PN non-dipole radiative flux ($f_0^{\rm TAL}$, $\hat{f}_2^{\rm TAL}$, $\Delta\hat{f}_{4,\rm orb}^{\rm TAL}$), the 0PN--2PN dipole radiative sector ($d_2^{\rm TAL}$, $d_{4,\rm tot}^{\rm TAL}$, $d_5^{\rm TAL}$, $d_6^{\rm TAL}$), and the unified SPA phase assembly ($\phi_{-2}^{\rm TAL}, \phi_0^{\rm TAL}, \phi_1^{\rm TAL}, \phi_2^{\rm TAL}, \phi_3^{\rm TAL}, \phi_4^{\rm TAL}$) together with its $(M_c, \nu)$ parameter-absorption audit.",
        "",
        r"**Methodological distinction.** Across all four modules, two-route symbolic agreement is verified to exact rational zero: (i) Euler--Lagrange Ostrogradsky reduction versus contact-transformed canonical Hamiltonian plus the First Law of Binary Mechanics ($dE/d\Omega = \Omega\,dJ/d\Omega$) in the 2PN conservative sector; (ii) 3D radiative multipole summation versus explicit circular-orbit Fourier harmonic expansion in both non-dipole and dipole radiation; and (iii) Route A (direct $x$-integration of $dt/dx$, $d\phi/dx$) versus Route B (direct $d^2\Psi/df^2$ integration) in the SPA phase assembly. This two-route agreement is a strong internal dynamical and algebraic consistency check, **not** an independent 4D nonlinear field-elimination proof. Every uncomputed 4D nonlinear aether bulk Fokker integral, third-order stellar sensitivity, and wave-zone disformal/aether multipole block is kept as an explicit symbolic parameter with proven exact partial derivatives.",
        "",
        "## 2. Conservative 2PN Energy, Non-Dipole Flux, and Dipole Radiation (Zero Double Counting)",
        "",
        r"The circular-orbit binding energy $E(x) = -\frac{1}{2}\mu x\,[1 + e_2^{\rm TAL} x + e_4^{\rm TAL} x^2]$ and total radiative flux $F_{\rm tot}(x) = F_{\rm nd}(x) + F_{\rm dip}(x)$ use the exact gauge-invariant frequency variable $x = (G_{\rm eff} M \Omega)^{2/3}$. To guarantee zero double counting between the non-dipole quadrupole channel and the 1PN-relative dipole channel, the 0PN non-dipole normalization $f_0^{\rm TAL}(\bar{q})$ is paired with the quadrupole--dipole bridge",
        "",
        r"$$d_{4,\rm tot}^{\rm TAL} = d_{4,\rm pure}^{\rm TAL} + \Delta d_{4,\rm qd}, \qquad \Delta d_{4,\rm qd} = \frac{1}{6}\frac{G}{G_{\rm eff}}\left(q_+^2 - \bar{q}^2\right),$$",
        "",
        r"while the 2PN-relative dipole coefficient $d_6^{\rm TAL}$ is regularized by subtracting the non-dipole 1PN GR-order piece. All pure-GR ($\alpha_A = \sigma_A = c_i = 0$), pure massless scalar--tensor (Mirshekari--Will 2013, Julié--Deruelle 2017, Sennett--Marsat--Buonanno 2016), pure $c_{13}=0$ Einstein--aether (Yagi--Blas--Barausse--Yunes 2014), test-mass BH--NS, and symmetric-binary ($d_2 = d_4 = d_5 = d_6 = 0$) limits are verified to exact rational zero.",
        "",
        "### Closed-Sector Benchmark Inputs (Upstream SGR v3 v2 Stars)",
        "",
        f"Numerical evaluations use the accepted multi-star SGR v3 v2 polytropic neutron-star solutions ({BT}G2_hc0.25{BT}, $m_0 = 0.981216\\,M_\\odot$, $C = 0.14563$; {BT}G1p8_hc0.20{BT}, $m_0 = 1.021994\\,M_\\odot$, $C = 0.11703$) from the published Zenodo archive (<https://doi.org/10.5281/zenodo.25645001>, Concept DOI <https://doi.org/10.5281/zenodo.22983681>), stored read-only in {BT}inputs/tal_sigma2_bvp_g03_sgr_results.json{BT}. All numerical values below are **strictly conditional on the closed sector** (setting open blocks {BT}T07{BT}--{BT}T08{BT}, {BT}R08{BT}--{BT}R10{BT}, {BT}D09{BT}--{BT}D10{BT} to zero).",
        "",
        r"| Binary | $\nu$ | $\Delta e_2^{\rm TAL}$ | $\Delta e_4^{\rm closed}$ | $\Delta f_0^{\rm TAL}$ | $\Delta\hat{f}_2^{\rm closed}$ | $\Delta\hat{f}_{4,\rm orb}^{\rm closed}$ | $d_2^{\rm TAL}$ | $d_{4,\rm tot}^{\rm closed}$ | $d_5^{\rm closed}$ | $d_6^{\rm closed}$ |",
        r"|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for be, bn, bd in zip(b_eih, b_nd, b_dip):
        en.append(
            f"| {short_bin(be['binary'])} | {fmt_f(be['nu'], 5)} | {fmt_e(be['Delta_e2_TAL'], 3)} | {fmt_e(be['Delta_e4_TAL_closed_sector'], 3)} | {fmt_e(bn['Delta_f0_TAL'], 3)} | {fmt_e(bn['Delta_hat_f2_TAL_closed_sector'], 3)} | {fmt_e(bn['Delta_hat_f4_orb_TAL_closed_sector'], 3)} | {fmt_e(bd['d2_TAL'], 3)} | {fmt_e(bd['d4_TAL_total_closed_sector'], 3)} | {fmt_e(bd['d5_TAL_tail_closed_sector'], 3)} | {fmt_e(bd['d6_TAL_closed_sector_betap_zero'], 3)} |"
        )

    en.extend([
        "",
        r"## 3. Unified 2PN SPA Phase Assembly and $(M_c, \nu)$ Parameter-Absorption Audit",
        "",
        r"In the quadrupole-driven (QD) regime ($B_{\rm eff} = d_2^{\rm TAL}/f_0^{\rm TAL} \ll x$), expanding $\Psi(f) = 2\pi f t_c - \phi_c - \frac{\pi}{4} + \frac{3}{128\nu\gamma_G^{5/3} f_0^{\rm TAL}} x^{-5/2} \sum_k \phi_k^{\rm TAL} x^{k/2}$ (with $\gamma_G = G_{\rm eff}/G$) and absorbing the 0PN and 1PN shifts into an effective chirp mass $M_c^{\rm obs} = \kappa_{M_c} M_c$ and effective symmetric mass ratio $\nu^{\rm obs} = \nu + \delta\nu$ leaves an observable 2PN residual",
        "",
        r"$$\mathcal{R}_4^{(x)} = \Delta\phi_4 - J_{4/2}(\nu)\,\Delta\phi_2, \qquad J_{4/2}(\nu) = \frac{\partial\phi_4^{\rm GR}/\partial\nu}{\partial\phi_2^{\rm GR}/\partial\nu} = \frac{16287 + 25914\,\nu}{1848},$$",
        "",
        r"alongside the induced 1.5PN shift $\mathcal{R}_3^{(x)} = -J_{3/2}(\nu)\,\Delta\phi_2$ and the unabsorbed $-1$PN ($\phi_{-2}^{\rm TAL}$) and $+0.5$PN ($\phi_1^{\rm TAL}$) dipole terms on asymmetric binaries. The exact rational partial derivatives of $\mathcal{R}_4^{(x)}$ with respect to the open blocks are proven symbolically:",
        "",
        f"- Conservative 2PN open aether bulk Fokker terms ({BT}T08{BT}): $\\partial \\mathcal{{R}}_4^{{(x)}} / \\partial \\Delta c_{{2,\\rm ae}}^{{\\rm bulk}} = -60$ (exact rational integer).",
        f"- Non-dipole 2PN open radiative multipoles ({BT}R10{BT}): $\\partial \\mathcal{{R}}_4^{{(x)}} / \\partial \\Delta f_{{4,\\rm rad}}^{{\\rm open}} = -10$ (exact rational integer).",
        f"- Non-dipole 1PN open aether bulk stress-energy ({BT}R08{BT}): $\\partial \\mathcal{{R}}_4^{{(x)}} / \\partial \\Delta f_{{2,T,\\rm ae}}^{{\\rm bulk}} \\approx -34.89$ on the benchmark binaries.",
        f"- Third-order stellar sensitivities ({BT}T07{BT}): $\\partial \\mathcal{{R}}_4^{{(x)}} / \\partial \\sigma_1^{{(3)}} \\approx -0.0432$ on {BT}G1p8+G1p8{BT}.",
        "",
        r"| Binary | $M_{\rm tot}$ [$M_\odot$] | $f_{\rm ISCO}$ [Hz] | $\Delta\phi_{-2}$ | $\Delta\phi_2$ | $\Delta\phi_4$ | $\mathcal{R}_4^{(x),\rm nl}$ | $\Delta\Psi_{\rm raw}$ [rad] | $\Delta\Psi_{2\rm PN,\mathcal{R}_4}$ [rad] | $\Delta\Psi_{\rm post,w/1.5PN}$ [rad] |",
        r"|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for bs in b_spa:
        c = bs["closed_sector_spa_coefficients"]
        deg = bs["degeneracy_audit_closed_sector_conditional"]
        lvk = bs["lvk_band_phase_shift_closed_sector_conditional"]
        en.append(
            f"| {short_bin(bs['binary'])} | {fmt_f(bs['M_tot_Msun'], 4)} | {lvk['f_ISCO_Hz']:.1f} | {fmt_e(c['Delta_phi_m2'], 3)} | {fmt_e(c['Delta_phi_2'], 3)} | {fmt_e(c['Delta_phi_4'], 3)} | {fmt_e(deg['R_4_x_nonlinear'], 4)} | {lvk['raw_fixed_M_nu']['sum_rad']:+.5f} | {lvk['post_Mc_nu_absorption']['2PN_R4_rad']:+.5f} | {lvk['post_Mc_nu_absorption']['sum_with_1p5PN_induced_rad']:+.5f} |"
        )

    en.extend([
        "",
        f"**Honest conditional conclusion.** Because an uncomputed $\\mathcal{{O}}(c_i) \\sim 5\\times 10^{{-6}}$ contribution in {BT}T08{BT} ($\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta c_2 = -60$) or {BT}R08{BT} ($\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta f_2 \\approx -34.9$) induces a shift of $\\sim 2\\text{{--}}3\\times 10^{{-4}}$---roughly $30\\%$ of the closed-sector residual $\\mathcal{{R}}_4^{{(x)}} \\approx 1.1\\times 10^{{-3}}$---a single frequency-independent physical parameter correspondence is **not** determined from the currently derived PN coefficients. All LVK-band ($20\\,\\mathrm{{Hz}} \\to f_{{\\rm ISCO}}$) phase shifts above are strictly conditional on the closed sector until the 4D open blocks ({BT}T07{BT}--{BT}T08{BT}, {BT}R08{BT}--{BT}R10{BT}, {BT}D09{BT}--{BT}D10{BT}) are closed.",
        "",
        f"## 4. Concise Provenance Ledger ({BT}T01{BT}--{BT}T08{BT}, {BT}R01{BT}--{BT}R10{BT}, {BT}D01{BT}--{BT}D10{BT}, {BT}P01{BT}--{BT}P10{BT})",
        "",
        r"| Module | Derived in Script | Matched Published Baseline | Open / Unclosed Symbolic Blocks | Exact Symbolic Gates | Isolated Mutations |",
        r"|---|---|---|---|---:|---:|",
        f"| 2PN EIH Conservative ({BT}T01{BT}--{BT}T08{BT}) | {BT}T01{BT}--{BT}T04{BT}: $L_0+L_1^{{\\rm TAL}}$, $L_{{1\\times 1}}$ + CM shift, $\\mathcal{{O}}(\\epsilon^6)$ worldline $\\Delta L_{{2\\rm PN}}$, Ostrogradsky contact transform | {BT}T05{BT}--{BT}T06{BT}: 2PN GR (DD81/BFP98) & 2PN ST harmonic (MW13/JD17) | {BT}T07{BT}: $\\beta'_A, \\sigma_A^{{(3)}}, \\kappa_A^{{(\\phi\\phi\\gamma)}}, \\kappa_A^{{(\\phi\\gamma\\gamma)}}$; {BT}T08{BT}: $\\Delta c_{{2,\\rm ae}}^{{\\rm bulk}}$ ($\\partial e_4/\\partial \\Delta c_2 = -2$) | 47 / 47 (0 Float) | 8 / 8 |",
        f"| 0PN--1PN Non-Dipole Flux ({BT}R01{BT}--{BT}R10{BT}) | {BT}R02{BT}, {BT}R03{BT}, {BT}R06{BT}, {BT}R07{BT}: $\\bar{{q}}^2/6$, $4\\rho_1^{{\\rm TAL}}$, $\\Delta K_A(\\sigma_A^{{(2)}})$, $\\Delta\\hat{{f}}_{{4,\\rm orb}}^{{\\rm TAL}}$ | {BT}R01{BT}, {BT}R04{BT}, {BT}R05{BT}: EA $c_{{13}}=0$ 0PN quad, 1PN GR $f_2^{{\\rm GR}}$, 1PN ST non-dipole | {BT}R08{BT}: $\\Delta f_{{2,T,\\rm ae}}^{{\\rm bulk}}$; {BT}R09{BT}: $\\Delta f_{{2,S,\\rm disf}}^{{\\rm ae}}$; {BT}R10{BT}: $\\Delta f_{{2,\\rm EA}}^{{S0,S1}}$, $\\Delta f_{{4,\\rm rad}}^{{\\rm open}}$ | 57 / 57 (0 Float) | 10 / 10 |",
        f"| 2PN Dipole Sector ({BT}D01{BT}--{BT}D10{BT}) | {BT}D01{BT}--{BT}D05{BT}: $d_{{2,S}}$, $2\\rho_1$, 1PN $\\beta_A$ source, octupole--dipole $-1/5$ & $\\Delta d_{{4,\\rm qd}}$, $2\\rho_2+\\rho_1^2$ | {BT}D06{BT}--{BT}D08{BT}: EA $d_{{2,\\rm EA}}$, ST $d_4, d_5$ (SMB16/Lang15), regularized $d_{{6,\\rm ST}}$ | {BT}D09{BT}: 1PN disformal/EA dipole sources & tail; {BT}D10{BT}: 2PN near-zone nonlinear dipole & cross terms | 71 / 71 (0 Float) | 9 / 9 |",
        f"| 2PN SPA Phase Assembly ({BT}P01{BT}--{BT}P10{BT}) | {BT}P08{BT}--{BT}P09{BT}: Route A vs Route B SPA (QD & DD), $(M_c,\\nu)$ absorption, $J_{{4/2}}(\\nu)$, open sensitivities | {BT}P01{BT}, {BT}P03{BT}, {BT}P05{BT}, {BT}P07{BT}, {BT}P10{BT}: verified upstream JSONs, GR $\\hat{{f}}_3,\\hat{{f}}_4$, SGR v3 v2 stars | {BT}P02{BT}, {BT}P04{BT}, {BT}P06{BT}: propagated open blocks ({BT}T07{BT}--{BT}T08{BT}, {BT}R08{BT}--{BT}R10{BT}, {BT}D09{BT}--{BT}D10{BT}) with exact derivatives | 43 / 43 (0 Float) | 10 / 10 |",
        r"| **Suite Sum** | **Exact rational SymPy derivations (zero Float atoms)** | **All GR / ST / EA / test-mass / symmetric limits exact** | **All open 4D blocks explicitly parameterized** | **218 / 218** | **37 / 37** |",
        "",
        "## 5. Reproducibility and Clean-Extraction Verification",
        "",
        f"Running {BT}python3 run_all_2pn_verifications.py --with-mutations{BT} from any clean extraction executes all four exact rational symbolic solvers in dependency order ({BT}EIH -> nondipole -> dipole -> SPA{BT}) inside an isolated temporary directory without modifying archive files, confirms {BT}218/218{BT} exact rational gates ({BT}0{BT} Float atoms, {BT}all_passed == True{BT}, exit 0, empty stderr), and runs all four isolated scratch-mutation suites ({BT}37/37{BT} mutations rejected cleanly with exit 1, empty stderr, and fresh {BT}all_passed == False{BT} JSON).",
        "",
        f"**{LIC['EN']}**",
    ])

    hu = [
        r"# 2PN gravitációshullám-inspiral fázis a közös tömegtelen TAL + $c_{13}=0$ Einstein--éter modellben",
        "",
        "**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  ",
        "**Dátum:** 2026. december 26.  ",
        f"**{LIC['HU']}**",
        "",
        "## 1. Tudományos hatókör és módszertani megkülönböztetés",
        "",
        f"Jelen levezetés a körpályás kettős rendszerek 2PN rendű dinamikáját és stacionárius fázis közelítésű (SPA) Fourier gravitációshullám-fázisát ($\\Psi(f)$) adja meg a közös tömegtelen Brown/diszformális Idővonzás Törvénye (TAL) + $c_{{13}}=0$ Einstein--éter ($m_\\phi = 0$, $G_{{\\rm Cav}} = 1$) modellben. Négy egzakt racionális SymPy-modul (nulla lebegőpontos {BT}Float{BT} atom minden szimbolikus kifejezésben) vezeti le a konzervatív kötési energiát ($e_2^{{\\rm TAL}}$, $e_4^{{\\rm TAL}}$), a 0PN--1PN nem-dipólus sugárzási áramot ($f_0^{{\\rm TAL}}$, $\\hat{{f}}_2^{{\\rm TAL}}$, $\\Delta\\hat{{f}}_{{4,\\rm orb}}^{{\\rm TAL}}$), a 0PN--2PN dipólus sugárzási szektort ($d_2^{{\\rm TAL}}$, $d_{{4,\\rm tot}}^{{\\rm TAL}}$, $d_5^{{\\rm TAL}}$, $d_6^{{\\rm TAL}}$), valamint az egységes SPA fázisösszeállítást ($\\phi_{{-2}}^{{\\rm TAL}}, \\phi_0^{{\\rm TAL}}, \\phi_1^{{\\rm TAL}}, \\phi_2^{{\\rm TAL}}, \\phi_3^{{\\rm TAL}}, \\phi_4^{{\\rm TAL}}$) és annak $(M_c, \\nu)$ paraméter-abszorpciós vizsgálatát.",
        "",
        r"**Módszertani megkülönböztetés.** Mind a négy modulban kétfüggetlen-útú szimbolikus egyezés igazolt egzakt racionális nullára: (i) Euler--Lagrange Ostrogradsky-redukció szemben a kontakttranszformált kanonikus Hamilton-függvénnyel és a Kettős Mechanika Első Törvényével ($dE/d\Omega = \Omega\,dJ/d\Omega$) a 2PN konzervatív szektorban; (ii) 3D sugárzási multipólus-összegzés szemben az explicit körpályás Fourier-harmonikus kifejtéssel a nem-dipólus és dipólus sugárzásban; valamint (iii) A-út (közvetlen $x$-integrálás $dt/dx$, $d\phi/dx$-ből) szemben a B-úttal (közvetlen $d^2\Psi/df^2$ integrálás) az SPA fázisösszeállításban. Ez a kétutas egyezés erős belső dinamikai és algebrai konzisztencia-próba, **nem** pedig független 4D nemlineáris téreliminációs bizonyítás. Minden ki nem számított 4D nemlineáris éter-térfogati Fokker-integrál, harmadrendű csillagérzékenység és hullámzónás diszformális/éter multipólus-blokk explicit szimbolikus paraméterként marad bent, igazolt egzakt parciális deriváltakkal.",
        "",
        "## 2. Konzervatív 2PN energia, nem-dipólus áram és dipólus sugárzás (kettős számolás nélkül)",
        "",
        r"A körpályás kötési energia $E(x) = -\frac{1}{2}\mu x\,[1 + e_2^{\rm TAL} x + e_4^{\rm TAL} x^2]$ és az összsugárzási áram $F_{\rm tot}(x) = F_{\rm nd}(x) + F_{\rm dip}(x)$ a mértékinvariáns $x = (G_{\rm eff} M \Omega)^{2/3}$ frekvenciaváltozóban íródik fel. A nem-dipólus kvadrupólus csatorna és az 1PN-relatív dipólus csatorna közötti kettős számolás kizárására a 0PN nem-dipólus $f_0^{\rm TAL}(\bar{q})$ normálás a kvadrupólus--dipólus híddal párosul:",
        "",
        r"$$d_{4,\rm tot}^{\rm TAL} = d_{4,\rm pure}^{\rm TAL} + \Delta d_{4,\rm qd}, \qquad \Delta d_{4,\rm qd} = \frac{1}{6}\frac{G}{G_{\rm eff}}\left(q_+^2 - \bar{q}^2\right),$$",
        "",
        r"míg a 2PN-relatív $d_6^{\rm TAL}$ dipólus együttható a nem-dipólus 1PN GR-rendű rész levonásával regularizált. Minden tiszta GR ($\alpha_A = \sigma_A = c_i = 0$), tiszta tömegtelen skalár--tenzor (Mirshekari--Will 2013, Julié--Deruelle 2017, Sennett--Marsat--Buonanno 2016), tiszta $c_{13}=0$ Einstein--éter (Yagi--Blas--Barausse--Yunes 2014), teszttömeg BH--NS és szimmetrikus kettős ($d_2 = d_4 = d_5 = d_6 = 0$) határeset egzakt racionális nullára igazolt.",
        "",
        "### Zárt szektorbeli benchmark bemenetek (elfogadott SGR v3 v2 csillagok)",
        "",
        f"A numerikus kiértékelések az elfogadott többcsillagos SGR v3 v2 politróp neutroncsillag-megoldásokra ({BT}G2_hc0.25{BT}, $m_0 = 0.981216\\,M_\\odot$, $C = 0.14563$; {BT}G1p8_hc0.20{BT}, $m_0 = 1.021994\\,M_\\odot$, $C = 0.11703$) támaszkodnak a publikált Zenodo-archívumból (<https://doi.org/10.5281/zenodo.25645001>, Concept DOI <https://doi.org/10.5281/zenodo.22983681>), csak olvasható másolatban az {BT}inputs/tal_sigma2_bvp_g03_sgr_results.json{BT} fájlban. Minden alábbi numerikus érték **szigorúan a zárt szektorra feltételes** (a nyitott {BT}T07{BT}--{BT}T08{BT}, {BT}R08{BT}--{BT}R10{BT}, {BT}D09{BT}--{BT}D10{BT} blokkok nullázásával).",
        "",
        r"| Kettős | $\nu$ | $\Delta e_2^{\rm TAL}$ | $\Delta e_4^{\rm z\acute{a}rt}$ | $\Delta f_0^{\rm TAL}$ | $\Delta\hat{f}_2^{\rm z\acute{a}rt}$ | $\Delta\hat{f}_{4,\rm orb}^{\rm z\acute{a}rt}$ | $d_2^{\rm TAL}$ | $d_{4,\rm tot}^{\rm z\acute{a}rt}$ | $d_5^{\rm z\acute{a}rt}$ | $d_6^{\rm z\acute{a}rt}$ |",
        r"|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for be, bn, bd in zip(b_eih, b_nd, b_dip):
        hu.append(
            f"| {short_bin(be['binary'])} | {fmt_f(be['nu'], 5)} | {fmt_e(be['Delta_e2_TAL'], 3)} | {fmt_e(be['Delta_e4_TAL_closed_sector'], 3)} | {fmt_e(bn['Delta_f0_TAL'], 3)} | {fmt_e(bn['Delta_hat_f2_TAL_closed_sector'], 3)} | {fmt_e(bn['Delta_hat_f4_orb_TAL_closed_sector'], 3)} | {fmt_e(bd['d2_TAL'], 3)} | {fmt_e(bd['d4_TAL_total_closed_sector'], 3)} | {fmt_e(bd['d5_TAL_tail_closed_sector'], 3)} | {fmt_e(bd['d6_TAL_closed_sector_betap_zero'], 3)} |"
        )

    hu.extend([
        "",
        r"## 3. Egységes 2PN SPA fázisösszeállítás és $(M_c, \nu)$ paraméter-abszorpciós vizsgálat",
        "",
        r"A kvadrupólus-vezérelt (QD) tartományban ($B_{\rm eff} = d_2^{\rm TAL}/f_0^{\rm TAL} \ll x$) a $\Psi(f) = 2\pi f t_c - \phi_c - \frac{\pi}{4} + \frac{3}{128\nu\gamma_G^{5/3} f_0^{\rm TAL}} x^{-5/2} \sum_k \phi_k^{\rm TAL} x^{k/2}$ ($\gamma_G = G_{\rm eff}/G$) kifejtésből a 0PN és 1PN eltolódásokat egy effektív chirp-tömegbe ($M_c^{\rm obs} = \kappa_{M_c} M_c$) és szimmetrikus tömegarányba ($\nu^{\rm obs} = \nu + \delta\nu$) abszorbeálva megfigyelhető 2PN maradék adódik:",
        "",
        r"$$\mathcal{R}_4^{(x)} = \Delta\phi_4 - J_{4/2}(\nu)\,\Delta\phi_2, \qquad J_{4/2}(\nu) = \frac{\partial\phi_4^{\rm GR}/\partial\nu}{\partial\phi_2^{\rm GR}/\partial\nu} = \frac{16287 + 25914\,\nu}{1848},$$",
        "",
        r"az indukált 1.5PN $\mathcal{R}_3^{(x)} = -J_{3/2}(\nu)\,\Delta\phi_2$ eltolódással, valamint aszimmetrikus kettősökön a nem abszorbeált $-1$PN ($\phi_{-2}^{\rm TAL}$) és $+0.5$PN ($\phi_1^{\rm TAL}$) dipólus tagokkal együtt. A nyitott blokkok szerinti egzakt racionális parciális deriváltak szimbolikusan igazoltak:",
        "",
        f"- Konzervatív 2PN nyitott éter-térfogati Fokker-tagok ({BT}T08{BT}): $\\partial \\mathcal{{R}}_4^{{(x)}} / \\partial \\Delta c_{{2,\\rm ae}}^{{\\rm bulk}} = -60$ (egzakt racionális egész).",
        f"- Nem-dipólus 2PN nyitott sugárzási multipólusok ({BT}R10{BT}): $\\partial \\mathcal{{R}}_4^{{(x)}} / \\partial \\Delta f_{{4,\\rm rad}}^{{\\rm open}} = -10$ (egzakt racionális egész).",
        f"- Nem-dipólus 1PN nyitott éter-térfogati energia-impulzus ({BT}R08{BT}): $\\partial \\mathcal{{R}}_4^{{(x)}} / \\partial \\Delta f_{{2,T,\\rm ae}}^{{\\rm bulk}} \\approx -34.89$ a benchmark kettősökön.",
        f"- Harmadrendű csillagérzékenységek ({BT}T07{BT}): $\\partial \\mathcal{{R}}_4^{{(x)}} / \\partial \\sigma_1^{{(3)}} \\approx -0.0432$ a {BT}G1p8+G1p8{BT} kettősön.",
        "",
        r"| Kettős | $M_{\rm \ddot{o}ssz}$ [$M_\odot$] | $f_{\rm ISCO}$ [Hz] | $\Delta\phi_{-2}$ | $\Delta\phi_2$ | $\Delta\phi_4$ | $\mathcal{R}_4^{(x),\rm nl}$ | $\Delta\Psi_{\rm nyers}$ [rad] | $\Delta\Psi_{2\rm PN,\mathcal{R}_4}$ [rad] | $\Delta\Psi_{\rm absz,+1.5PN}$ [rad] |",
        r"|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for bs in b_spa:
        c = bs["closed_sector_spa_coefficients"]
        deg = bs["degeneracy_audit_closed_sector_conditional"]
        lvk = bs["lvk_band_phase_shift_closed_sector_conditional"]
        hu.append(
            f"| {short_bin(bs['binary'])} | {fmt_f(bs['M_tot_Msun'], 4)} | {lvk['f_ISCO_Hz']:.1f} | {fmt_e(c['Delta_phi_m2'], 3)} | {fmt_e(c['Delta_phi_2'], 3)} | {fmt_e(c['Delta_phi_4'], 3)} | {fmt_e(deg['R_4_x_nonlinear'], 4)} | {lvk['raw_fixed_M_nu']['sum_rad']:+.5f} | {lvk['post_Mc_nu_absorption']['2PN_R4_rad']:+.5f} | {lvk['post_Mc_nu_absorption']['sum_with_1p5PN_induced_rad']:+.5f} |"
        )

    hu.extend([
        "",
        f"**Őszinte feltételes következtetés.** Mivel egy ki nem számított $\\mathcal{{O}}(c_i) \\sim 5\\times 10^{{-6}}$ nagyságú járulék a {BT}T08{BT} ($\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta c_2 = -60$) vagy az {BT}R08{BT} ($\\partial\\mathcal{{R}}_4^{{(x)}}/\\partial\\Delta f_2 \\approx -34.9$) blokkban önmagában $\\sim 2\\text{{--}}3\\times 10^{{-4}}$ eltolódást okoz --- ami a zárt szektorbeli $\\mathcal{{R}}_4^{{(x)}} \\approx 1.1\\times 10^{{-3}}$ maradék közel $30\\%$-a ---, a jelenleg levezetett PN együtthatókból egyetlen, frekvenciától független fizikai paraméter-megfeleltetés **nem** határozható meg. A fenti LVK-sávbeli ($20\\,\\mathrm{{Hz}} \\to f_{{\\rm ISCO}}$) fáziseltolódások kizárólag a zárt szektorra feltételesek mindaddig, amíg a nyitott 4D blokkok ({BT}T07{BT}--{BT}T08{BT}, {BT}R08{BT}--{BT}R10{BT}, {BT}D09{BT}--{BT}D10{BT}) nincsenek lezárva.",
        "",
        f"## 4. Tömör eredetnyilvántartás ({BT}T01{BT}--{BT}T08{BT}, {BT}R01{BT}--{BT}R10{BT}, {BT}D01{BT}--{BT}D10{BT}, {BT}P01{BT}--{BT}P10{BT})",
        "",
        r"| Modul | Szkriptben levezetett | Publikált alaphoz illesztett | Nyitott / lezáratlan szimbolikus blokkok | Szimbolikus kapuk | Izolált mutációk |",
        r"|---|---|---|---|---:|---:|",
        f"| 2PN EIH konzervatív ({BT}T01{BT}--{BT}T08{BT}) | {BT}T01{BT}--{BT}T04{BT}: $L_0+L_1^{{\\rm TAL}}$, $L_{{1\\times 1}}$ + CM-eltolódás, $\\mathcal{{O}}(\\epsilon^6)$ világvonal $\\Delta L_{{2\\rm PN}}$, Ostrogradsky kontakttranszformáció | {BT}T05{BT}--{BT}T06{BT}: 2PN GR (DD81/BFP98) és 2PN ST harmonikus (MW13/JD17) | {BT}T07{BT}: $\\beta'_A, \\sigma_A^{{(3)}}, \\kappa_A^{{(\\phi\\phi\\gamma)}}, \\kappa_A^{{(\\phi\\gamma\\gamma)}}$; {BT}T08{BT}: $\\Delta c_{{2,\\rm ae}}^{{\\rm bulk}}$ ($\\partial e_4/\\partial \\Delta c_2 = -2$) | 47 / 47 (0 Float) | 8 / 8 |",
        f"| 0PN--1PN nem-dipólus áram ({BT}R01{BT}--{BT}R10{BT}) | {BT}R02{BT}, {BT}R03{BT}, {BT}R06{BT}, {BT}R07{BT}: $\\bar{{q}}^2/6$, $4\\rho_1^{{\\rm TAL}}$, $\\Delta K_A(\\sigma_A^{{(2)}})$, $\\Delta\\hat{{f}}_{{4,\\rm orb}}^{{\\rm TAL}}$ | {BT}R01{BT}, {BT}R04{BT}, {BT}R05{BT}: EA $c_{{13}}=0$ 0PN kvad., 1PN GR $f_2^{{\\rm GR}}$, 1PN ST nem-dipólus | {BT}R08{BT}: $\\Delta f_{{2,T,\\rm ae}}^{{\\rm bulk}}$; {BT}R09{BT}: $\\Delta f_{{2,S,\\rm disf}}^{{\\rm ae}}$; {BT}R10{BT}: $\\Delta f_{{2,\\rm EA}}^{{S0,S1}}$, $\\Delta f_{{4,\\rm rad}}^{{\\rm open}}$ | 57 / 57 (0 Float) | 10 / 10 |",
        f"| 2PN dipólus szektor ({BT}D01{BT}--{BT}D10{BT}) | {BT}D01{BT}--{BT}D05{BT}: $d_{{2,S}}$, $2\\rho_1$, 1PN $\\beta_A$-forrás, oktupólus--dipólus $-1/5$ és $\\Delta d_{{4,\\rm qd}}$, $2\\rho_2+\\rho_1^2$ | {BT}D06{BT}--{BT}D08{BT}: EA $d_{{2,\\rm EA}}$, ST $d_4, d_5$ (SMB16/Lang15), regularizált $d_{{6,\\rm ST}}$ | {BT}D09{BT}: 1PN diszformális/EA dipólus-források és farok; {BT}D10{BT}: 2PN közeltéri nemlineáris dipólus és kereszttagok | 71 / 71 (0 Float) | 9 / 9 |",
        f"| 2PN SPA fázisösszeállítás ({BT}P01{BT}--{BT}P10{BT}) | {BT}P08{BT}--{BT}P09{BT}: A-út vs B-út SPA (QD és DD), $(M_c,\\nu)$ abszorpció, $J_{{4/2}}(\\nu)$, nyitott érzékenységek | {BT}P01{BT}, {BT}P03{BT}, {BT}P05{BT}, {BT}P07{BT}, {BT}P10{BT}: ellenőrzött bemeneti JSON-ok, GR $\\hat{{f}}_3,\\hat{{f}}_4$, SGR v3 v2 csillagok | {BT}P02{BT}, {BT}P04{BT}, {BT}P06{BT}: továbbörökített nyitott blokkok ({BT}T07{BT}--{BT}T08{BT}, {BT}R08{BT}--{BT}R10{BT}, {BT}D09{BT}--{BT}D10{BT}) egzakt deriváltakkal | 43 / 43 (0 Float) | 10 / 10 |",
        r"| **Összesen** | **Egzakt racionális SymPy-levezetések (0 Float atom)** | **Minden GR / ST / EA / teszttömeg / szimmetrikus határeset egzakt** | **Minden nyitott 4D blokk explicit paraméterezve** | **218 / 218** | **37 / 37** |",
        "",
        "## 5. Reprodukálhatóság és tiszta kicsomagolásos ellenőrzés",
        "",
        f"A {BT}python3 run_all_2pn_verifications.py --with-mutations{BT} parancs bármely tiszta kicsomagolásból függőségi sorrendben ({BT}EIH -> nondipole -> dipole -> SPA{BT}) lefuttatja mind a négy egzakt racionális szimbolikus megoldót egy izolált ideiglenes könyvtárban a csomagfájlok módosítása nélkül, igazolja a {BT}218/218{BT} egzakt racionális kaput ({BT}0{BT} Float atom, {BT}all_passed == True{BT}, kilépési kód {BT}0{BT}, üres {BT}stderr{BT}), továbbá lefuttatja mind a négy izolált mutációs tesztkészletet ({BT}37/37{BT} mutáció tisztán elutasítva {BT}exit 1{BT}, üres {BT}stderr{BT} és friss {BT}all_passed == False{BT} JSON kimenettel).",
        "",
        f"**{LIC['HU']}**",
    ])

    (HERE / NOTES["EN"]).write_text("\n".join(en) + "\n", encoding="utf-8")
    (HERE / NOTES["HU"]).write_text("\n".join(hu) + "\n", encoding="utf-8")


def esc(s: str) -> str:
    return (
        s.replace("\\", "\\textbackslash{}")
        .replace("&", "\\&")
        .replace("%", "\\%")
        .replace("_", "\\_")
        .replace("#", "\\#")
    )


def compile_pdf(lang: str) -> None:
    lines = (HERE / NOTES[lang]).read_text(encoding="utf-8").splitlines()
    title = lines[0].lstrip("# ").strip()
    rest = []
    skip_meta = True
    for ln in lines[1:]:
        if skip_meta and (
            ln.startswith("**Author:")
            or ln.startswith("**Szerző:")
            or ln.startswith("**Date:")
            or ln.startswith("**Dátum:")
            or ln.startswith("**©")
            or ln.strip() == ""
        ):
            continue
        skip_meta = False
        rest.append(ln)
    while rest and (rest[-1].strip() == "" or rest[-1].startswith("**©")):
        rest.pop()

    fixed = []
    for ln in rest:
        if LIST_RE.match(ln) and fixed and fixed[-1].strip() != "" and not LIST_RE.match(fixed[-1]):
            fixed.append("")
        fixed.append(ln)

    tex = subprocess.run(
        ["pandoc", "-f", "markdown", "-t", "latex", "--wrap=none"],
        input="\n".join(fixed),
        capture_output=True,
        text=True,
        check=True,
    ).stdout

    def _fix_longtable(m: re.Match[str]) -> str:
        body = m.group(0)
        m_hdr = re.search(r"\\toprule([\s\S]*?)\\midrule", body)
        ncols = (m_hdr.group(1).count("&") + 1) if m_hdr else 4
        if ncols == 6:
            spec = "p{2.5cm}p{4.3cm}p{3.8cm}p{4.2cm}rr"
        else:
            spec = "l" + "r" * (ncols - 1)
        body = re.sub(
            r"\\begin\{longtable\}\[\]\{[\s\S]*?@\{\}\}\n",
            lambda _m: r"\begin{center}\scriptsize\begin{adjustbox}{max width=\textwidth}\begin{tabular}{" + spec + "}\n",
            body,
            count=1,
        )
        body = body.replace(r"\end{longtable}", r"\end{tabular}\end{adjustbox}\end{center}")
        body = re.sub(r"\\endhead[\s\S]*?\\endlastfoot\n?", "", body)
        body = re.sub(r"\\endfirsthead[\s\S]*?\\endlastfoot\n?", "", body)
        body = re.sub(r"\\(endhead|endfoot|endlastfoot|endfirsthead)\n?", "", body)
        body = re.sub(r"\\begin\{minipage\}\[b\]\{\\linewidth\}\\ragged(left|right)\s*", "", body)
        body = re.sub(r"\\end\{minipage\}", "", body)
        return body

    tex = re.sub(r"\\begin\{longtable\}[\s\S]*?\\end\{longtable\}", _fix_longtable, tex)

    lic = esc(LIC[lang])
    author = (
        "Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)"
        if lang == "HU"
        else "David Szabolcsi (ORCID: 0009-0005-6300-074X)"
    )
    date = "2026. december 26." if lang == "HU" else "December 26, 2026"
    pre = "\n".join([
        r"\documentclass[9pt,a4paper]{article}",
        r"\usepackage[margin=1.2cm,bottom=1.8cm,top=1.3cm,footskip=0.8cm]{geometry}",
        r"\usepackage{fontspec}",
        r"\setmainfont{DejaVu Serif}\setsansfont{DejaVu Sans}\setmonofont{DejaVu Sans Mono}",
        r"\usepackage{amsmath,amssymb,booktabs,array,longtable,calc,graphicx,fancyhdr,xcolor,tcolorbox,adjustbox}",
        r"\usepackage{xurl}",
        r"\usepackage[hidelinks]{hyperref}",
        r"\sloppy",
        r"\providecommand{\tightlist}{\setlength{\itemsep}{2pt}\setlength{\parskip}{0pt}}",
        r"\setlength{\tabcolsep}{3.0pt}",
        r"\emergencystretch=2em",
        r"\setcounter{secnumdepth}{0}",
        r"\pagestyle{fancy}\fancyhf{}\renewcommand{\headrulewidth}{0pt}\renewcommand{\footrulewidth}{0.4pt}",
        r"\fancyfoot[L]{{\fontsize{5.6}{6.8}\selectfont\bfseries " + lic + r"}}",
        r"\fancyfoot[R]{{\fontsize{6.8}{7.4}\selectfont \thepage}}",
        r"\fancypagestyle{plain}{\fancyhf{}\renewcommand{\headrulewidth}{0pt}\renewcommand{\footrulewidth}{0.4pt}\fancyfoot[L]{{\fontsize{5.6}{6.8}\selectfont\bfseries " + lic + r"}}\fancyfoot[R]{{\fontsize{6.8}{7.4}\selectfont \thepage}}}",
        r"\begin{document}\thispagestyle{plain}",
        r"\begin{center}{\large\bfseries " + title + r"}\\[3pt]{\small " + author + r" \quad|\quad " + date + r"}\end{center}",
        r"\begin{tcolorbox}[colback=gray!6,colframe=black!85,boxrule=0.85pt,arc=2pt,left=3pt,right=3pt,top=4pt,bottom=4pt]\centering{\fontsize{5.9}{7.2}\selectfont\bfseries\mbox{" + lic + r"}}\end{tcolorbox}",
    ])
    post = "\n".join([
        r"\vspace{6pt}\begin{tcolorbox}[colback=gray!6,colframe=black!85,boxrule=0.85pt,arc=2pt,left=3pt,right=3pt,top=4pt,bottom=4pt]\centering{\fontsize{5.9}{7.2}\selectfont\bfseries\mbox{" + lic + r"}}\end{tcolorbox}",
        r"\end{document}",
        "",
    ])
    out_stem = PDFS[lang].replace(".pdf", "")
    tex_path = HERE / (out_stem + ".tex")
    tex_path.write_text(pre + "\n" + tex + "\n" + post, encoding="utf-8")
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
    print(lang, "pages:", re.findall(r"Output written on .*?\((\d+) pages", log), "overfull:", len(over))
    for l in over[:10]:
        print("  ", l)
    for ext in (".tex", ".aux", ".log", ".out"):
        p = HERE / (out_stem + ext)
        if p.exists():
            p.unlink()


if __name__ == "__main__":
    write_markdown_notes()
    for lang in ("HU", "EN"):
        compile_pdf(lang)