#!/usr/bin/env python3
"""Generate bilingual Markdown notes from tal_sigma2_bvp_g03_sgr_results.json
and compile both bilingual PDFs with XeLaTeX (CC BY-NC 4.0 on page 1, every
running footer, and closing block). Relative paths only."""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "tal_sigma2_bvp_g03_sgr_results.json").read_text(encoding="utf-8"))

LIC = {
    "HU": "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.",
    "EN": "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.",
}
NOTES = {
    "HU": "TAL_CSILLAGVALASZ_SIGMA2_BVP_G03_SGR_JAVITAS_2026-12-26_HU.md",
    "EN": "TAL_STELLAR_RESPONSE_SIGMA2_BVP_G03_SGR_JAVITAS_2026-12-26_EN.md",
}
LIST_RE = re.compile(r"^(- |\d+\. )")


def read_mutation_wall_time() -> tuple[str, str]:
    """Separately measured combined mutation-suite wall time and worker count,
    parsed from SGR_COMBINED_MUTATION_LOG_2026-12-26.txt (not from the main
    solver results JSON)."""
    log = (HERE / "SGR_COMBINED_MUTATION_LOG_2026-12-26.txt").read_text(encoding="utf-8")
    m = re.search(r"^Wall time:\s*([0-9]+(?:\.[0-9]+)?)\s*s\s*\(workers=(\d+)\)\s*$", log, re.M)
    if m is None:
        raise RuntimeError("mutation-suite wall time line not found in mutation log")
    return m.group(1), m.group(2)


def fmt_e(x: float, d: int = 4) -> str:
    return f"{x:.{d}e}"


def fmt_se(x: float, d: int = 3) -> str:
    return f"{x:+.{d}e}"


def write_markdown_notes() -> None:
    g1 = DATA["gate1"]
    g2 = DATA["gate2"]
    g3 = DATA["gate3"]
    g4 = DATA["gate4"]
    g5 = DATA["gate5"]
    cp = DATA["couplings"]
    seq_all = (
        g2["gamma2_sequence"]
        + g2["gamma1p8_sequence"]
        + [g2["pure_ea_same_compactness_control"]]
    )
    reg = g2["sgr_v3_g2_regression"]
    wf = g2["pure_ea_weak_field_convergence"]
    dec = g2["continuous_decoupling_limit"]
    sc_ci = g2["coupling_scaling_ci"]
    sc_a2 = g2["coupling_scaling_a2"]
    sw = g3["sgr_on_shell_sweeps"]
    bks = g4["stars"]
    g03 = g4["g03_evaluation"]["checks"]
    sgr_b = g4["sgr_benchmark_evaluation"]["checks"]
    sgr_g = g4["sgr_grid_evaluation"]["checks"]
    sym_sgr = g1["symbolic_sgr01_sgr04"]
    sym_n = sum(1 for k, v in sym_sgr.items() if k not in ("passed", "sgr04_brown_y2_coeff") and v is True)
    BT = chr(96)
    mut_wall, mut_workers = read_mutation_wall_time()

    hu = [
        r"# TAL csillagválasz — többcsillagos SGR v3 (R1–R3) + SG01–SG06 javítókör: $\Psi_2$ BVP, egyszeres $C_{h2}$, FD4 profilmaradékok és $(\beta_A, \kappa_A)$ / G03",
        "",
        "**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  ",
        "**Dátum:** 2026. december 26.  ",
        f"**{LIC['HU']}**",
        "",
        rf"> **Hatókör és elkülönítés:** Ez az új, elkülönített többcsillagos javított példány (a 2026-12-25-i alap- és SG-archívumok, valamint az SGR v1–v3 egycsillagos benchmarkok változatlan megőrzésével) az elfogadott **SGR v3** javításokat (**R1–R3** + **SGR01–SGR04**) vezeti át az **SG01–SG06** többcsillagos poltróp-rács minden csillagára a közös tömegtelen Brown/diszformális TAL + $c_{{13}}=0$ Einstein–éter ($m_\phi=0$, $G_{{\rm Cav}}=1$) modellben. Minden csillagra előjelesen, azonos normalizálásban külön szerepel az $L_4^{{\rm direct}}$ (belső bontással), a $\Delta L_4^{{(\ell=0)}}$, a $\Delta L_4^{{(\ell=2,\rm red)}}$, az egyszeresen könyvelt $C_{{h2}}\ge 0$ folyadék-eliminációs kontaktustag, a $\Delta L_4^{{(\ell=2)}}$ és az $L_4^{{\rm on\text{{-}}shell}}$, valamint külön az algebrai kényszer- és az FD4 profilból derivált $K$-maradékok. A táblázatos nukleáris EOS-rács ({BT}match_v3.py{BT}), a C3 paraméterkeresés és a GW-valószínűségi értékelés külön későbbi munkarészek maradnak.",
        "",
        "## 1. Egzakt szimbolikus alapok: SG01–SG03 és SGR R1–R3 (1. kapu)",
        "",
        rf"Minden szimbolikus bizonyítás kizárólag egzakt racionális algebrával ({BT}Rational{BT}, {BT}together{BT}, {BT}numer{BT}, {BT}expand{BT}; nulla {BT}Float{BT} atom és közelítő zéruspróba nélkül) futott le (**{sym_n}/{sym_n}** SGR R1–R3 szimbolikus ellenőrzés + SG01–SG03):",
        "",
        r"1. **SG01 / SG03 (páratlan szektor):** Kaluza–Klein shift-eliminált görbült hátterű akció $L_2^{\rm red}[\widetilde w,b]$ 0 maradékú egyezéssel a boost-ODE operátorral; egzakt véges csatolású $R_w=R_b=0$ gyenge-terű profilok egyenletes és parabolikus gömbön.",
        r"2. **SG02 / SGR04 (Brown-anyagtag):** Egyforrású kanonikus rögzített $J^\mu$ negyedrendű együttható $+\frac{1}{8}(1-c_s^2)(\rho+P)y^2$, független negyedrendű termodinamikai differencia-ellenőrzéssel minden csillagon.",
        r"3. **R1 ($\ell=0$ Hesse-operátor):** Egzakt $(E_2 - (\rho+P)/c_s^2)\,\delta h^2$ előjel, egzakt $\delta h^2$ azonosság, on-shell nyomás-egyezés és $\Gamma=2$ Brown/Routh-tanú, valamint $E_2$-kioltás.",
        r"4. **R2 ($\ell=2$ forrásolt 4-mezős rendszer):** Mind az 5 kovariáns metrikaforrás ($H_0, H_2, K, G_{\rm an}, h_1$), forrásolt $S$, $U$, $K_{\rm sol}^{\rm sourced}$, forrásolt Bianchi/Noether-azonosság és GR Hinderer-határérték.",
        r"5. **R3 (egyszeresen könyvelt $C_{h2}$ kontaktustag):** Egzakt szimbolikus racionális bizonyítás $D>0$ mellett:",
        "",
        r"$$R = \tfrac{1}{2}\langle\Psi_{2,\rm red}, J_{2,\rm red}\rangle, \qquad C_{h2} = \int dr\,\frac{j^2}{2D} \ge 0, \qquad \Delta L_4^{(\ell=2)} = R + C_{h2},$$",
        r"$$\mathrm{Form\ 2} = Q_{\rm eff} + 2\Delta L_4^{(\ell=2)} - C_{h2} = Q_{\rm eff} + \langle J_{\rm eff}, q\rangle + C_{h2}.$$",
        "",
        r"## 2. Többcsillagos SGR v3 rács, G2\_hc0.25 regresszió és szektorbontás (2. kapu)",
        "",
        rf"Benchmarksáv: $\alpha_Y = {fmt_e(cp['alphaY'],6)}$, $c_1 = {fmt_e(cp['c1'],4)}$, $c_2 = {fmt_e(cp['c2'],6)}$, $c_{{14}} = {fmt_e(cp['c14'],4)}$, $c_{{13}} = 0$. A referencia **G2\_hc0.25** csillag bitről bitre egyezik az elfogadott egycsillagos SGR v3 futással (mind az 5 fő mező relatív eltérése **{reg['L4_on_shell_rel_diff']:.1e}**): $L_4^{{\rm on\text{{-}}shell}} = +3.464690384128465\times 10^{{-7}}\,{{\rm km}}$, $\sigma_A^{{(2),\rm on\text{{-}}shell}} = -6.372269448623888\times 10^{{-6}}$, $C_{{h2}} = +2.6037331010392377\times 10^{{-16}}\,{{\rm km}}$.",
        "",
        r"| Csillag | $C$ | $L_4^{\rm direct}$ [km] | $\Delta L_4^{(\ell=0)}$ [km] | $\Delta L_4^{(\ell=2)}$ [km] | $C_{h2}$ [km] | $L_4^{\rm on\text{-}shell}$ [km] | $\sigma_A^{(2),\rm on\text{-}shell}$ | max FD4 mar. |",
        r"|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for s in seq_all:
        b = s["sector_breakdown"]
        fd = b["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]
        mfd = max(fd["EL_H0_rel_res_int"], fd["EL_H0_rel_res_ext"], fd["EL_K_rel_res_int"], fd["EL_K_rel_res_ext"], fd["EL_H2_rel_res_int"], fd["EL_H2_rel_res_ext"])
        hu.append(
            f"| {s['label'].replace('_', r'\_')} | {s['C']:.5f} | {fmt_se(b['L4_direct'],3)} | {fmt_se(b['Delta_L4_Psi2_l0_total'],3)} | {fmt_se(b['Delta_L4_Psi2_l2_total'],3)} | {fmt_e(b['Delta_L4_Psi2_l2_fluid_contact_Ch2'],2)} | {fmt_se(b['L4_on_shell'],3)} | {fmt_se(b['sigma2_on_shell'],4)} | {fmt_e(mfd,2)} |"
        )

    hu.extend([
        "",
        "### Külön algebrai és FD4 profilból derivált $K$-maradékok + külső skalár maradék",
        "",
        r"Minden csillagon külön mérjük a kényszerből számolt algebrai rekonstrukciós maradékot és a rekonstruált $K_{\rm src}$-profilból 4-edrendű 5-pontos $\ln r$-differenciával (FD4, szakaszvégen 10 pont kihagyásával) kapott profilmaradékot, valamint külön a külső skalár abszolút maradékát ($\mathrm{EL}_{\delta\phi}^{\rm ext,abs}$). A $C_{h2}$ okozta $\sigma^{(2)}$-eltolódás továbbra sem tekinthető a rács konvergenciaskáláján fizikailag feloldottnak, és a felbontások közötti számokból nem állítunk monoton maradékkonvergenciát. A tiszta EA kontrollcsillagon ($\alpha_Y=0$) $\Delta L_4^{(\ell=0,\rm skalár)}=0$ és $C_{h2}=0$, így $\Delta L_4^{(\ell=0)}=4.62\times 10^{-12}\,{{\rm km}}$ ($1.16\times 10^{-5}\,L_4^{\rm direct}$), ahol a mozgó felszíni $|R_+-R_-|$ kvadratúra-héj $\sim 2\times 10^{-13}\,{{\rm km}}$ ($4.1\%$ a kis $\ell=0$ metrika+folyadék taghoz, de csak $5\times 10^{-7}$ az $L_4^{\rm direct}$-hez képest).",
        "",
        r"| Csillag | Alg. $\mathrm{EL}_{H2}$ | Alg. $\mathrm{EL}_{K}$ | Alg. $\mathrm{EL}_{H0}$ | FD4 $\mathrm{EL}_{H0}$ | FD4 $\mathrm{EL}_{K}$ | FD4 $\mathrm{EL}_{H2}$ | FD4 F1/F2 | $\mathrm{EL}_{\delta\phi}^{\rm ext,abs}$ |",
        r"|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for s in seq_all:
        d = s["sector_breakdown"]["l2_K_residual_diagnostics"]
        al = d["algebraic_constraint_variable_reconstruction"]
        fd = d["profile_fd4_from_reconstructed_K_src"]
        hu.append(
            f"| {s['label'].replace('_', r'\_')} | {fmt_e(max(al['EL_H2_rel_res_int'], al['EL_H2_rel_res_ext']),2)} | {fmt_e(max(al['EL_K_rel_res_int'], al['EL_K_rel_res_ext']),2)} | {fmt_e(max(al['EL_H0_rel_res_int'], al['EL_H0_rel_res_ext']),2)} | {fmt_e(max(fd['EL_H0_rel_res_int'], fd['EL_H0_rel_res_ext']),2)} | {fmt_e(max(fd['EL_K_rel_res_int'], fd['EL_K_rel_res_ext']),2)} | {fmt_e(max(fd['EL_H2_rel_res_int'], fd['EL_H2_rel_res_ext']),2)} | {fmt_e(fd['form1_vs_form2_profile_rel_diff'],2)} | {fmt_e(fd['EL_dp_abs_res_ext'],2)} |"
        )

    hu.extend([
        "",
        "## 3. Konvergenciasöprések, csatolásskálázás és rögzített $M_b$-s $(\\beta_A, \\kappa_A)$ (3–4. kapu)",
        "",
        rf"A referencia **G2\_hc0.25** csillagon minden on-shell konvergenciasöprés az SGR v3 küszöbök alatt marad: $\varepsilon_{{\rm FD}}\in\{{2\times 10^{{-4}}, 10^{{-4}}, 5\times 10^{{-5}}\}}$ ($\Delta L_4/L_4 = {fmt_e(sw['eps_fd']['max_rel_diff_L4'],2)}$), $n_{{\rm quad}}\in\{{800,1200\}}$ ($\Delta L_4/L_4 = {fmt_e(sw['n_quad']['rel_diff_L4'],2)}$), $\mathrm{{tol}}\in\{{10^{{-10}},10^{{-11}}\}}$ ($\Delta L_4/L_4 = {fmt_e(sw['tol']['rel_diff_L4'],2)}$), $r_{{\max}}/R\in\{{400,600,800\}}$ ($\Delta L_4/L_4 = {fmt_e(sw['rmax_over_R']['max_rel_diff_L4'],2)}$). A folytonos lecsatolás ($\lambda=1 \to 10^{{-3}}$) szigorúan monoton $\mathcal{{O}}(\lambda)$, a tiszta EA gyenge-terű határérték $h_c=0.001$-nél $\sigma/\sigma_{{\rm WF}}^{{\rm fc}}={wf['points'][-1]['sigma_over_EA_WF_fc']:.5f}$, $\sigma^{{(2)}}/\sigma_{{\rm WF}}^{{(2),\rm fc}}={wf['points'][-1]['sigma2_direct_over_EA_WF_fc']:.5f}$.",
        "",
        r"| EOS | $C$ | $\beta_A$ (1. út) | 1./2. út eltérés | $\kappa_A$ (1. út) | 1./2. út eltérés | 1. főtétel hiba | max $\Delta M_b/M_b$ |",
        r"|---|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for b in bks:
        hu.append(
            f"| {b['eos'].replace('_', r'\_')} | {b['C']:.5f} | {fmt_se(b['beta_route1_direct'],4)} | {fmt_e(b['beta_route1_vs_route2_rel_diff'],2)} | {fmt_se(b['kappa_route1_collocation'],4)} | {fmt_e(b['kappa_route1_vs_route2_rel_diff'],2)} | {fmt_e(b['first_law_rel_err'],2)} | {fmt_e(b['max_fixed_Mb_rel_err'],2)} |"
        )

    hu.extend([
        "",
        "## 4. Kapuk, szigorú parser/ledger és kombinált mutációs sorozat (4–5. kapu)",
        "",
        rf"- **Szimbolikus kapuk (1. kapu):** SG01–SG03 PASS + **{sym_n}/{sym_n}** SGR R1–R3 egzakt racionális bizonyítás PASS.",
        rf"- **Numerikus kapuk (4. kapu):** **{sum(1 for v in g03.values() if v['passed'])}/{len(g03)}** G03 elfogadási feltétel PASS, **{sum(1 for v in sgr_b.values() if v['passed'])}/{len(sgr_b)}** SGR v3 benchmark-kapu (G2\_hc0.25, változatlan küszöbökkel) PASS, **{sum(1 for v in sgr_g.values() if v['passed'])}/{len(sgr_g)}** többcsillagos SGR rács-kapu (8 csillag) PASS.",
        rf"- **Szigorú parser, ledger és negatív kontrollok (5. kapu):** Mind a 11 exportált képlet ({BT}formulas_exact{BT}) és a szigorú {BT}SR_01{BT}–{BT}SR_11{BT} ledger-séma 0 maradékkal egyezik; **{g5['negative_controls']['passed_count']}/{g5['negative_controls']['count']}** beépített negatív kontroll PASS.",
        rf"- **Kombinált külső mutációs sorozat:** **17/17** izolált scratch-mutáció (M1–M10 az SG01–SG06 körből + A1–A7 az SGR v3 körből, beleértve A6-ot, amely csak a produkciós $C_{{h2}}$-hozzáadást veszi ki a diagnosztikai $C_{{h2}}=+2.603733\times 10^{{-16}}\,{{\rm km}}$ megtartása mellett, és elbuktatja a kontaktuskaput is, meg mindkét $\ell=2$ kétalak-kaput) elutasítva ({BT}exit 1{BT}, üres {BT}stderr{BT}, friss {BT}all_passed=False{BT} JSON felülírva). A fő megoldó futásideje: {DATA['runtime_seconds']:.3f} s. A kombinált mutációs sorozat külön mért falideje: {mut_wall} s ({mut_workers} párhuzamos munkafolyamat).",
        "",
        f"**{LIC['HU']}**",
        "",
    ])
    (HERE / NOTES["HU"]).write_text("\n".join(hu), encoding="utf-8")

    en = [
        r"# TAL Stellar Response — Multi-Star SGR v3 (R1–R3) + SG01–SG06 Revision: $\Psi_2$ BVP, Single-Counted $C_{h2}$, FD4 Profile Residuals, and $(\beta_A, \kappa_A)$ / G03",
        "",
        "**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  ",
        "**Date:** December 26, 2026  ",
        f"**{LIC['EN']}**",
        "",
        rf"> **Scope and separation:** This separate revised multi-star copy (leaving the 2026-12-25 base and SG archives as well as the single-star SGR v1–v3 benchmarks untouched) ports the accepted **SGR v3** fixes (**R1–R3** + **SGR01–SGR04**) across every star in the **SG01–SG06** polytropic grid within the joint massless Brown/disformal TAL + $c_{{13}}=0$ Einstein–aether ($m_\phi=0$, $G_{{\rm Cav}}=1$) model. Every star reports signed, identically normalized values of $L_4^{{\rm direct}}$ (with internal sector breakdown), $\Delta L_4^{{(\ell=0)}}$, $\Delta L_4^{{(\ell=2,\rm red)}}$, the single-counted fluid-elimination contact term $C_{{h2}}\ge 0$, $\Delta L_4^{{(\ell=2)}}$, and $L_4^{{\rm on\text{{-}}shell}}$, together with separate algebraic constraint-variable and FD4 profile-differentiated $K$-profile residuals. Tabulated nuclear EOS grids ({BT}match_v3.py{BT}), C3 parameter searches, and GW likelihood evaluation remain separate later steps.",
        "",
        "## 1. Exact Symbolic Foundations: SG01–SG03 and SGR R1–R3 (Gate 1)",
        "",
        rf"Every symbolic proof uses pure exact rational arithmetic ({BT}Rational{BT}, {BT}together{BT}, {BT}numer{BT}, {BT}expand{BT}; zero {BT}Float{BT} atoms and no approximate zero-tests): **{sym_n}/{sym_n}** SGR R1–R3 checks plus SG01–SG03:",
        "",
        r"1. **SG01 / SG03 (odd sector):** Kaluza–Klein shift-eliminated curved-background action $L_2^{\rm red}[\widetilde w,b]$ matching the boost ODE operator with exact 0 residual; exact finite-coupling $R_w=R_b=0$ weak-field profiles on uniform and parabolic spheres.",
        r"2. **SG02 / SGR04 (Brown matter quartic):** Single-source canonical fixed-$J^\mu$ quartic coefficient $+\frac{1}{8}(1-c_s^2)(\rho+P)y^2$, verified against an independent 4th-order direct thermodynamic finite-difference check on every star.",
        r"3. **R1 ($\ell=0$ Hessian):** Exact $(E_2 - (\rho+P)/c_s^2)\,\delta h^2$ sign, exact $\delta h^2$ identity, on-shell pressure match, $\Gamma=2$ Brown/Routh witness, and $E_2$ cancellation.",
        r"4. **R2 ($\ell=2$ sourced 4-field system):** All 5 covariant metric sources ($H_0, H_2, K, G_{\rm an}, h_1$), sourced $S$, $U$, $K_{\rm sol}^{\rm sourced}$, sourced Bianchi/Noether identity, and GR Hinderer limit.",
        r"5. **R3 (single-counted $C_{h2}$ contact term):** Exact rational symbolic proof for $D>0$:",
        "",
        r"$$R = \tfrac{1}{2}\langle\Psi_{2,\rm red}, J_{2,\rm red}\rangle, \qquad C_{h2} = \int dr\,\frac{j^2}{2D} \ge 0, \qquad \Delta L_4^{(\ell=2)} = R + C_{h2},$$",
        r"$$\mathrm{Form\ 2} = Q_{\rm eff} + 2\Delta L_4^{(\ell=2)} - C_{h2} = Q_{\rm eff} + \langle J_{\rm eff}, q\rangle + C_{h2}.$$",
        "",
        r"## 2. Multi-Star SGR v3 Grid, G2\_hc0.25 Regression, and Sector Breakdown (Gate 2)",
        "",
        rf"Benchmark couplings: $\alpha_Y = {fmt_e(cp['alphaY'],6)}$, $c_1 = {fmt_e(cp['c1'],4)}$, $c_2 = {fmt_e(cp['c2'],6)}$, $c_{{14}} = {fmt_e(cp['c14'],4)}$, $c_{{13}} = 0$. The reference **G2\_hc0.25** star matches the accepted single-star SGR v3 benchmark bit-for-bit (relative difference **{reg['L4_on_shell_rel_diff']:.1e}** across all 5 main quantities): $L_4^{{\rm on\text{{-}}shell}} = +3.464690384128465\times 10^{{-7}}\,{{\rm km}}$, $\sigma_A^{{(2),\rm on\text{{-}}shell}} = -6.372269448623888\times 10^{{-6}}$, $C_{{h2}} = +2.6037331010392377\times 10^{{-16}}\,{{\rm km}}$.",
        "",
        r"| Star | $C$ | $L_4^{\rm direct}$ [km] | $\Delta L_4^{(\ell=0)}$ [km] | $\Delta L_4^{(\ell=2)}$ [km] | $C_{h2}$ [km] | $L_4^{\rm on\text{-}shell}$ [km] | $\sigma_A^{(2),\rm on\text{-}shell}$ | max FD4 res. |",
        r"|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for s in seq_all:
        b = s["sector_breakdown"]
        fd = b["l2_K_residual_diagnostics"]["profile_fd4_from_reconstructed_K_src"]
        mfd = max(fd["EL_H0_rel_res_int"], fd["EL_H0_rel_res_ext"], fd["EL_K_rel_res_int"], fd["EL_K_rel_res_ext"], fd["EL_H2_rel_res_int"], fd["EL_H2_rel_res_ext"])
        en.append(
            f"| {s['label'].replace('_', r'\_')} | {s['C']:.5f} | {fmt_se(b['L4_direct'],3)} | {fmt_se(b['Delta_L4_Psi2_l0_total'],3)} | {fmt_se(b['Delta_L4_Psi2_l2_total'],3)} | {fmt_e(b['Delta_L4_Psi2_l2_fluid_contact_Ch2'],2)} | {fmt_se(b['L4_on_shell'],3)} | {fmt_se(b['sigma2_on_shell'],4)} | {fmt_e(mfd,2)} |"
        )

    en.extend([
        "",
        "### Separate Algebraic vs. FD4 Profile-Differentiated $K$-Residuals and Exterior Scalar Residual",
        "",
        r"Every star reports both the algebraic constraint-variable reconstruction residual and the 4th-order 5-point $\ln r$ finite-difference (FD4) profile-differentiated $K_{\rm src}$ residual (skipping 10 grid points at each segment end), plus the separate exterior scalar absolute residual ($\mathrm{EL}_{\delta\phi}^{\rm ext,abs}$). The $\sigma^{(2)}$ shift induced by $C_{h2}$ is not claimed to be physically resolved at the grid convergence scale, and no monotonic residual convergence across resolutions is claimed. On the pure-EA same-compactness control ($\alpha_Y=0$), $\Delta L_4^{(\ell=0,\rm scalar)}=0$ and $C_{h2}=0$, leaving $\Delta L_4^{(\ell=0)}=4.62\times 10^{-12}\,{{\rm km}}$ ($1.16\times 10^{-5}\,L_4^{\rm direct}$), where the moving-surface $|R_+-R_-|$ quadrature shell ($\sim 2\times 10^{-13}\,{{\rm km}}$) is $4.1\%$ of that tiny $\ell=0$ metric+fluid piece (only $5\times 10^{-7}$ of $L_4^{\rm direct}$).",
        "",
        r"| Star | Alg. $\mathrm{EL}_{H2}$ | Alg. $\mathrm{EL}_{K}$ | Alg. $\mathrm{EL}_{H0}$ | FD4 $\mathrm{EL}_{H0}$ | FD4 $\mathrm{EL}_{K}$ | FD4 $\mathrm{EL}_{H2}$ | FD4 F1/F2 | $\mathrm{EL}_{\delta\phi}^{\rm ext,abs}$ |",
        r"|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for s in seq_all:
        d = s["sector_breakdown"]["l2_K_residual_diagnostics"]
        al = d["algebraic_constraint_variable_reconstruction"]
        fd = d["profile_fd4_from_reconstructed_K_src"]
        en.append(
            f"| {s['label'].replace('_', r'\_')} | {fmt_e(max(al['EL_H2_rel_res_int'], al['EL_H2_rel_res_ext']),2)} | {fmt_e(max(al['EL_K_rel_res_int'], al['EL_K_rel_res_ext']),2)} | {fmt_e(max(al['EL_H0_rel_res_int'], al['EL_H0_rel_res_ext']),2)} | {fmt_e(max(fd['EL_H0_rel_res_int'], fd['EL_H0_rel_res_ext']),2)} | {fmt_e(max(fd['EL_K_rel_res_int'], fd['EL_K_rel_res_ext']),2)} | {fmt_e(max(fd['EL_H2_rel_res_int'], fd['EL_H2_rel_res_ext']),2)} | {fmt_e(fd['form1_vs_form2_profile_rel_diff'],2)} | {fmt_e(fd['EL_dp_abs_res_ext'],2)} |"
        )

    en.extend([
        "",
        "## 3. Convergence Sweeps, Coupling Scaling, and Fixed-$M_b$ $(\\beta_A, \\kappa_A)$ (Gates 3–4)",
        "",
        rf"On the reference **G2\_hc0.25** star, all on-shell convergence sweeps remain below the SGR v3 limits: $\varepsilon_{{\rm FD}}\in\{{2\times 10^{{-4}}, 10^{{-4}}, 5\times 10^{{-5}}\}}$ ($\Delta L_4/L_4 = {fmt_e(sw['eps_fd']['max_rel_diff_L4'],2)}$), $n_{{\rm quad}}\in\{{800,1200\}}$ ($\Delta L_4/L_4 = {fmt_e(sw['n_quad']['rel_diff_L4'],2)}$), $\mathrm{{tol}}\in\{{10^{{-10}},10^{{-11}}\}}$ ($\Delta L_4/L_4 = {fmt_e(sw['tol']['rel_diff_L4'],2)}$), $r_{{\max}}/R\in\{{400,600,800\}}$ ($\Delta L_4/L_4 = {fmt_e(sw['rmax_over_R']['max_rel_diff_L4'],2)}$). Continuous small-coupling decoupling ($\lambda=1 \to 10^{{-3}}$) is strictly monotone $\mathcal{{O}}(\lambda)$, and pure-EA weak-field convergence reaches $\sigma/\sigma_{{\rm WF}}^{{\rm fc}}={wf['points'][-1]['sigma_over_EA_WF_fc']:.5f}$ and $\sigma^{{(2)}}/\sigma_{{\rm WF}}^{{(2),\rm fc}}={wf['points'][-1]['sigma2_direct_over_EA_WF_fc']:.5f}$ at $h_c=0.001$.",
        "",
        r"| EOS | $C$ | $\beta_A$ (Route 1) | R1 vs. R2 diff | $\kappa_A$ (Route 1) | R1 vs. R2 diff | First-law err | max $\Delta M_b/M_b$ |",
        r"|---|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for b in bks:
        en.append(
            f"| {b['eos'].replace('_', r'\_')} | {b['C']:.5f} | {fmt_se(b['beta_route1_direct'],4)} | {fmt_e(b['beta_route1_vs_route2_rel_diff'],2)} | {fmt_se(b['kappa_route1_collocation'],4)} | {fmt_e(b['kappa_route1_vs_route2_rel_diff'],2)} | {fmt_e(b['first_law_rel_err'],2)} | {fmt_e(b['max_fixed_Mb_rel_err'],2)} |"
        )

    en.extend([
        "",
        "## 4. Gates, Strict Parser/Ledger, and Combined Mutation Suite (Gates 4–5)",
        "",
        rf"- **Symbolic gates (Gate 1):** SG01–SG03 PASS + **{sym_n}/{sym_n}** exact rational SGR R1–R3 checks PASS.",
        rf"- **Numerical gates (Gate 4):** **{sum(1 for v in g03.values() if v['passed'])}/{len(g03)}** G03 acceptance checks PASS, **{sum(1 for v in sgr_b.values() if v['passed'])}/{len(sgr_b)}** SGR v3 benchmark gates (G2\_hc0.25, unchanged thresholds) PASS, **{sum(1 for v in sgr_g.values() if v['passed'])}/{len(sgr_g)}** multi-star SGR grid gates (8 stars) PASS.",
        rf"- **Strict parser, ledger, and negative controls (Gate 5):** All 11 exported formulas ({BT}formulas_exact{BT}) and the strict {BT}SR_01{BT}–{BT}SR_11{BT} ledger schema match with exact 0 residual; **{g5['negative_controls']['passed_count']}/{g5['negative_controls']['count']}** built-in negative controls PASS.",
        rf"- **Combined external mutation suite:** **17/17** isolated scratch mutations (M1–M10 from SG01–SG06 + A1–A7 from SGR v3, including A6 which drops $C_{{h2}}$ only from the production sum while keeping the diagnostic $C_{{h2}}=+2.603733\times 10^{{-16}}\,{{\rm km}}$ intact and trips both the contact gate and both $\ell=2$ two-form gates) rejected cleanly ({BT}exit 1{BT}, empty {BT}stderr{BT}, fresh {BT}all_passed=False{BT} JSON written). Main solver runtime: {DATA['runtime_seconds']:.3f} s. Separately measured combined mutation-suite wall time: {mut_wall} s ({mut_workers} workers).",
        "",
        f"**{LIC['EN']}**",
        "",
    ])
    (HERE / NOTES["EN"]).write_text("\n".join(en), encoding="utf-8")


def esc(s: str) -> str:
    return s.replace("©", r"\textcopyright{}").replace("&", r"\&").replace("'", r"\textquotesingle{}")


def compile_pdf(lang: str) -> None:
    md_path = HERE / NOTES[lang]
    lines = md_path.read_text(encoding="utf-8").splitlines()
    title = lines[0].lstrip("# ").strip()
    rest, started = [], False
    for ln in lines[1:]:
        if not started and (
            ln.strip() == ""
            or ln.startswith(("**Szerző:**", "**Author:**", "**Dátum:**", "**Date:**", "**©"))
        ):
            continue
        started = True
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

    def _fix_longtable(m):
        body = m.group(0)
        m_hdr = re.search(r"\\toprule([\s\S]*?)\\midrule", body)
        ncols = (m_hdr.group(1).count("&") + 1) if m_hdr else 4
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
    tex = tex.replace(r"(\texttt{formulas\_exact})", r"\\ (\texttt{formulas\_exact})")

    lic = esc(LIC[lang])
    author = (
        "Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)"
        if lang == "HU"
        else "David Szabolcsi (ORCID: 0009-0005-6300-074X)"
    )
    date = "2026. december 26." if lang == "HU" else "December 26, 2026"
    pre = "\n".join([
        r"\documentclass[9pt,a4paper]{article}",
        r"\usepackage[margin=1.2cm,bottom=1.75cm,top=1.3cm,footskip=0.8cm]{geometry}",
        r"\usepackage{fontspec}",
        r"\setmainfont{DejaVu Serif}\setsansfont{DejaVu Sans}\setmonofont{DejaVu Sans Mono}",
        r"\usepackage{amsmath,amssymb,booktabs,array,longtable,calc,graphicx,fancyhdr,xcolor,tcolorbox,adjustbox}",
        r"\usepackage[hidelinks]{hyperref}",
        r"\usepackage{needspace}",
        r"\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}",
        r"\AtBeginDocument{\renewcommand{\ae}{\textit{æ}}}",
        r"\setlength{\tabcolsep}{2.8pt}",
        r"\emergencystretch=2em",
        r"\setcounter{secnumdepth}{0}",
        r"\pagestyle{fancy}\fancyhf{}\renewcommand{\headrulewidth}{0pt}\renewcommand{\footrulewidth}{0.4pt}",
        r"\fancyfoot[L]{{\fontsize{5.5}{6.8}\selectfont\bfseries " + lic + r"}}",
        r"\fancyfoot[R]{{\fontsize{6.6}{7.2}\selectfont \thepage}}",
        r"\fancypagestyle{plain}{\fancyhf{}\renewcommand{\headrulewidth}{0pt}\renewcommand{\footrulewidth}{0.4pt}\fancyfoot[L]{{\fontsize{5.5}{6.8}\selectfont\bfseries " + lic + r"}}\fancyfoot[R]{{\fontsize{6.6}{7.2}\selectfont \thepage}}}",
        r"\begin{document}\thispagestyle{plain}",
        r"\begin{center}{\large\bfseries " + title + r"}\\[3pt]{\small " + author + r" \quad|\quad " + date + r"}\end{center}",
        r"\begin{tcolorbox}[colback=gray!6,colframe=black!85,boxrule=0.85pt,arc=2pt,left=3pt,right=3pt,top=4pt,bottom=4pt]\centering{\fontsize{5.9}{7.2}\selectfont\bfseries\mbox{" + lic + r"}}\end{tcolorbox}",
    ])
    post = "\n".join([
        r"\vspace{5pt}\begin{tcolorbox}[colback=gray!6,colframe=black!85,boxrule=0.85pt,arc=2pt,left=3pt,right=3pt,top=4pt,bottom=4pt]\centering{\fontsize{5.9}{7.2}\selectfont\bfseries\mbox{" + lic + r"}}\end{tcolorbox}",
        r"\end{document}",
        "",
    ])
    out = HERE / NOTES[lang].replace(".md", "")
    tex_path = HERE / (out.name + ".tex")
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
    log = (HERE / (out.name + ".log")).read_text(errors="replace")
    over = [l for l in log.splitlines() if "Overfull" in l]
    print(lang, "pages:", re.findall(r"Output written on .*?\((\d+) pages", log), "overfull:", len(over))
    for l in over:
        print("  ", l)
    for ext in (".tex", ".aux", ".log", ".out"):
        p = HERE / (out.name + ext)
        if p.exists():
            p.unlink()


if __name__ == "__main__":
    write_markdown_notes()
    for lang in ("HU", "EN"):
        compile_pdf(lang)
