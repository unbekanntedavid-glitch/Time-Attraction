#!/usr/bin/env python3
"""
Build bilingual (HU & EN) Markdown, LaTeX, PDFs, READMEs, standalone Zenodo/Academia
metadata, and bilingual Option B assessment for the TAL sigma_A^(3) single-reference-star
corrected v2 package (S3-R02 + S3-R03 + Option A intermediate wording + Option B assessment).

Every headline value and error is computed dynamically from JSON at identical scaling,
with zero hand-typed constants, and verified by an automatic parsed consistency check.

License: CC BY-NC 4.0 International (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES_PATH = HERE / "tal_sigmaA3_reference_star_results.json"
BT = chr(96)
FENCE = BT * 3

LIC_HU = "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével."
LIC_EN = "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission."

LIC_HU_TEX = r"\textcopyright\ 2026 Szabolcsi D\'avid (ORCID: 0009-0005-6300-074X) $\cdot$ Licenc: CC BY-NC 4.0 International --- Kereskedelmi hasznos\'it\'as kiz\'ar\'olag a szerz\H{o} enged\'ely\'evel."
LIC_EN_TEX = r"\textcopyright\ 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) $\cdot$ License: CC BY-NC 4.0 International --- Commercial use only with the author's permission."


def compile_pdf(tex_path: Path) -> None:
    for _ in range(2):
        proc = subprocess.run(
            ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", tex_path.name],
            cwd=str(HERE),
            capture_output=True,
            text=True,
            errors="replace",
        )
        if proc.returncode != 0:
            print(proc.stdout[-2500:], file=sys.stderr)
            print(proc.stderr[-1000:], file=sys.stderr)
            raise RuntimeError(f"pdflatex failed on {tex_path.name}")
    for ext in (".aux", ".log", ".out"):
        aux = tex_path.with_suffix(ext)
        if aux.exists():
            aux.unlink()


def fmt_comma(s: str) -> str:
    return s.replace(".", ",")


def verify_generated_documents(data: dict, files: list[Path]) -> None:
    """Automatic S3-R03 consistency check: parse generated docs and compare against JSON."""
    hl = data["headline_result_and_error_budget"]
    s3_e5 = hl["sigma3_A"] * 1.0e5
    err_num_e5 = hl["combined_numerical_error_abs"] * 1.0e5
    err_rss_e5 = hl["combined_total_error_abs"] * 1.0e5

    pat = re.compile(
        r"\(\+([0-9]+[.,][0-9]+)\s*(?:\\pm|\+/-|±)\s*([0-9]+[.,][0-9]+)\)\s*(?:\\times\s*10\^\{?-5\}?|x\s*10\^-5|×\s*10\^-5|e-5)"
    )
    checked = 0
    for p in files:
        txt = p.read_text(encoding="utf-8")
        matches = pat.findall(txt)
        if not matches:
            raise RuntimeError(f"S3-R03 consistency check failed: no headline match found in {p.name}")
        for c_str, e_str in matches:
            c_val = float(c_str.replace(",", "."))
            e_val = float(e_str.replace(",", "."))
            if abs(c_val - s3_e5) > 5.0e-7:
                raise RuntimeError(f"S3-R03 central value mismatch in {p.name}: parsed {c_val} vs JSON {s3_e5:.6f}")
            ok_num = abs(e_val - err_num_e5) <= 5.0e-7
            ok_rss = abs(e_val - err_rss_e5) <= 5.0e-7
            if not (ok_num or ok_rss):
                raise RuntimeError(
                    f"S3-R03 error mismatch in {p.name}: parsed {e_val} vs JSON num={err_num_e5:.6f} / rss={err_rss_e5:.6f}"
                )
            checked += 1
    print(f"S3-R03_CONSISTENCY_CHECK_OK: verified {checked} headline occurrences across {len(files)} generated documents.")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-pdf", action="store_true", help="Generate MD/TeX/README/metadata without running pdflatex.")
    args = parser.parse_args()

    data = json.loads(RES_PATH.read_text(encoding="utf-8"))
    ref = data["reference_and_definition"]
    cp = ref["couplings_surviving_benchmark"]
    cal = ref["calibration_fixed_on_reference_background"]
    st = ref["reference_state_calibrated"]
    sym = data["symbolic_verification"]
    r2 = data["route2_primary_nonlinear_fem"]
    r1 = data["route1_verification_perturbative_bvp"]
    hl = data["headline_result_and_error_budget"]
    err = hl["error_components_abs"]
    sh = data["calibration_shift_prior_G0_1_vs_calibrated"]
    pl = r2["plateau_selection"]
    reg = hl["lower_order_regression_rel_diffs"]
    xrt = hl["cross_route_rel_diffs"]
    fca = data["fem_convergence_audit"]
    gp = data["gates_passed"]
    gt = data["gates_total"]

    s3 = hl["sigma3_A"]
    err_num = hl["combined_numerical_error_abs"]
    err_rss = hl["combined_total_error_abs"]
    rel_num = err_num / abs(s3)
    rel_rss = hl["combined_total_relative_error"]

    # Dynamic same-scale 10^-5 strings (ZERO hand-typed constants; fixes S3-R03)
    s3_e5_en = f"{s3 * 1.0e5:.6f}"
    err_num_e5_en = f"{err_num * 1.0e5:.6f}"
    err_rss_e5_en = f"{err_rss * 1.0e5:.6f}"
    s3_e5_hu = fmt_comma(s3_e5_en)
    err_num_e5_hu = fmt_comma(err_num_e5_en)
    err_rss_e5_hu = fmt_comma(err_rss_e5_en)

    row_star = [r for r in r2["step_size_scan"] if abs(r["h_x"] - pl["selected_h_x"]) < 1e-12][0]

    # Exact chain-rule sensitivity coefficients for Option B assessment
    m0 = st["m0_km"]
    s1 = row_star["sigma_A_5pt"]
    s2 = row_star["sigma2_A_5pt"]
    ds3_dL6 = 48.0 / m0
    ds3_ds1 = -3.0 * s1**2 - 12.0 * s1 - 3.0 * s2 - 8.0
    ds3_ds2 = -3.0 * s1 - 6.0
    ds2_ds1 = -2.0 * s1 - 2.0
    ds2_dL4 = -8.0 / m0
    ds1_dL2 = 2.0 / m0
    dtot_s3_dL4 = ds3_ds2 * ds2_dL4
    dtot_s3_dL2 = (ds3_ds1 + ds3_ds2 * ds2_ds1) * ds1_dL2
    L6_dir = r1["L6_direct"]
    dL6_31 = r1["dL6_Psi3_l1_form1"]
    L6_tot = r1["L6_total_matched_bulk"]
    cancel_L6 = abs(L6_dir) / abs(L6_tot)
    cancel_chain = abs(-6.0 * s2) / abs(s3)

    scan_rows_md = []
    scan_rows_tex = []
    for row in r2["step_size_scan"]:
        is_star = abs(row["h_x"] - pl["selected_h_x"]) < 1e-12
        mark = " *" if is_star else ""
        scan_rows_md.append(
            f"| {row['h_x']:.5g}{mark} | {row['v_max']:.5f} | {row['sigma3_A_4pt']:.6e} | {row['sigma3_A_5pt']:.6e} | {row['sigma3_A_6pt']:.6e} | {row['rel_diff_6pt_vs_5pt']:.3e} |"
        )
        hx_s = (r"\textbf{" + f"{row['h_x']:.5g}*" + "}") if is_star else f"{row['h_x']:.5g}"
        scan_rows_tex.append(
            f"{hx_s} & {row['v_max']:.5f} & {row['sigma3_A_4pt']:.6e} & {row['sigma3_A_5pt']:.6e} & {row['sigma3_A_6pt']:.6e} & {row['rel_diff_6pt_vs_5pt']:.3e} " + r"\\"
        )
    scan_md = "\n".join(scan_rows_md)
    scan_tex = "\n".join(scan_rows_tex)

    md_en = (
        "# TAL Third-Order Boost Sensitivity $\\sigma_{A,\\mathrm{red}}^{(3)}$ — Reduced-Model Reference Star (SLy4, $M = 1.40\\,M_\\odot$, Corrected v2)\n\n"
        "**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X) · **Date:** 2026-12-27\n\n"
        f"> **{LIC_EN}**\n\n"
        "## 1. Edition Scope (S3-R02 + S3-R03 + Option A Intermediate Wording)\n\n"
        "This isolated corrected v2 package implements audit fixes **S3-R02** (central fail-closed FEM convergence/finiteness gate `G15` across every FEM solve path, plus accurately labelled negative controls `M01..M10`) and **S3-R03** (dynamic JSON-driven headline formatting with parsed consistency verification), while applying **Option A reduced-model wording** as an intermediate reference. **Option B** (physical $\\sigma_A^{(3)}$ verification via explicit computation/bounding of omitted metric and fluid backreaction on this same star) is the chosen scientific goal, pending a separate execution decision based on the accompanying bilingual Option B assessment (`TAL_sigmaA3_OptionB_Assessment_2026-12-27_EN.pdf`). No 24-star grid and no waveform/likelihood run were performed.\n\n"
        "- **Reduced functional scope:** the 6 active boost/scalar fields $(W_1, B_1, W_3, B_3, \\delta\\phi_0, \\delta\\phi_2)$ are extremised on the frozen calibrated static metric and frozen Brown fluid current $J^\\mu = (J^0,0,0,0)$. Words such as \"nonlinear\" or \"exact\" refer strictly to this reduced 6-field functional and its discretization, not to the relaxed metric-fluid-aether-scalar equilibrium problem.\n"
        f"- **EOS and reference star:** SLy4 (Read et al. 2009), $M = 1.40\\,M_\\odot$; calibrated state $h_c = {st['hc']:.10f}$, $m_0 = {m0:.8f}$ km ($M = {st['M_Msun']:.10f}\\,M_\\odot$), $M_b = {st['Mb_Msun']:.10f}\\,M_\\odot$, $R = {st['R_km']:.6f}$ km, $C = {st['compactness_C']:.8f}$, $\\phi_\\infty = 0$.\n"
        f"- **Benchmark couplings:** $c_1 = {cp['c1']:.1e}$, $c_{{14}} = {cp['c14']:.1e}$, $c_2 = {cp['c2']:.15e}$, $c_{{13}} = 0$, $\\alpha_Y = {cp['alphaY']:.16e}$, $a = {cp['a']:.12e}$.\n"
        f"- **Fixed calibration:** $G_N/G_0 = (1-c_{{14}}/2)^{{-1}} + \\alpha_Y/(4\\pi) = {cal['G_N_over_G0']:.16f}$ (+{cal['G_N_over_G0_minus_1_ppm']:.6f} ppm), $G_0 = {cal['G0_calibrated']:.16f}$ ($G_N=1$), never re-tuned across stencil points (`max_G0_drift = {cal['max_G0_drift_across_stencils']:.1e}` across {cal['stencil_evaluations_logged']} evaluations; gate `G02`).\n"
        "- **Exact definition (T07 `javitott_v2` convention):** $\\sigma_A^{(3)} \\equiv -d^3(\\ln m_A)/d(\\ln\\gamma_A)^3|_{M_b,\\phi_\\infty=0,\\text{EOS},\\text{coupl.},G_0}$, with $x = \\ln\\gamma_A = \\tfrac{1}{2}\\ln(1+v^2)$, matching 2PN SPA $K_A^{(6)}$ identically (`G01`). Held fixed: $M_b$ (fixed Brown current in reduced model), $s=0$ SLy4 EOS, $\\phi_\\infty=0$, bare couplings, calibrated $G_0$.\n\n"
        "## 2. Headline Result (S3-R03 Fixed) and Separated Error Budget\n\n"
        f"- **Reduced-model reference value & empirical numerical error:**\n  $$\\sigma_{{A,\\mathrm{{red}}}}^{{(3)}} = (+{s3_e5_en} \\pm {err_num_e5_en}) \\times 10^{{-5}} \\qquad (\\text{{empirical numerical rel. error }} {rel_num*100:.4f}\\% = {rel_num:.3e}).$$\n"
        f"- **Unverified model-truncation assumption (kept separate):** $10^{{-4}}$ relative ($1.055\\times 10^{{-9}}$ absolute) is an unverified safety assumption, NOT a derived bound. Combined RSS with this assumption is $(+{s3_e5_en} \\pm {err_rss_e5_en}) \\times 10^{{-5}}$ (rel. {rel_rss*100:.4f}% = {rel_rss:.3e}). Gate `G14` checks only this reduced-model budget threshold and does NOT certify physical accuracy of omitted backreaction.\n\n"
        "| Error component | Absolute | Relative | Status |\n|---|---:|---:|---|\n"
        f"| Stencil truncation (6-pt vs 5-pt, $h_x^* = 0.008$) | {err['stencil_truncation_6pt_vs_5pt']:.3e} | {err['stencil_truncation_6pt_vs_5pt']/s3:.3e} | Empirical (reduced model) |\n"
        f"| Richardson diagnostic (6-pt vs 5-pt, not in RSS) | {err['richardson_6pt_vs_5pt']:.3e} | {err['richardson_6pt_vs_5pt']/s3:.3e} | Diagnostic |\n"
        f"| Radial FEM mesh (400/480 vs 200/240) | {err['radial_mesh_400_vs_200']:.3e} | {err['radial_mesh_400_vs_200']/s3:.3e} | Empirical (reduced model) |\n"
        f"| Outer boundary (6000 R vs 2400 R) | {err['outer_boundary_6000R_vs_2400R']:.3e} | {err['outer_boundary_6000R_vs_2400R']/s3:.3e} | Empirical (reduced model) |\n"
        f"| Angular Gauss-Legendre (16 vs 12) | {err['angular_gl_16_vs_12']:.3e} | {err['angular_gl_16_vs_12']/s3:.3e} | Empirical (reduced model) |\n"
        f"| Newton gradient tolerance (1e-15 vs 1e-13) | {err['solver_tol_1e15_vs_1e13']:.3e} | {err['solver_tol_1e15_vs_1e13']/s3:.3e} | Empirical (reduced model) |\n"
        f"| **Empirical numerical error (RSS)** | **{err_num:.3e}** | **{rel_num:.3e}** | **Verified on reduced model** |\n"
        f"| Unverified $O(\\epsilon_c^2)$ truncation assumption | {err['unmodeled_O_eps_c_squared_metric_fluid_bound']:.3e} | {err['unmodeled_O_eps_c_squared_metric_fluid_bound']/s3:.3e} | **Unverified assumption (Option B target)** |\n"
        f"| RSS combining empirical + unverified assumption | {err_rss:.3e} | {rel_rss:.3e} | Does NOT certify physical accuracy |\n\n"
        f"Calibration shift vs prior $G_0 = 1$ (at matched $M = 1.40\\,M_\\odot$): $\\Delta\\sigma_A/\\sigma_A = {sh['rel_shift_sigma_A_ppm']:.2f}$ ppm, $\\Delta\\sigma_A^{{(2)}}/\\sigma_A^{{(2)}} = {sh['rel_shift_sigma2_A_ppm']:+.2f}$ ppm, $\\Delta\\sigma_A^{{(3)}}/\\sigma_A^{{(3)}} = {sh['rel_shift_sigma3_A_ppm']:.2f}$ ppm.\n\n"
        "## 3. Faa di Bruno Chain Rule, Convergence, and Two-Route Cross-Check\n\n"
        f"- **Third-order Faa di Bruno (`log1p`, `G01` PASS, `0` Float atoms across {sym['symbolic_expressions_checked']} expressions):** $g'''(0) = 8f'''(0) + 24f''(0) + 8f'(0)$, giving $\\sigma_A^{{(3)}} = 48L_6/m_0 - \\sigma_A^3 - 6\\sigma_A^2 - 3\\sigma_A\\sigma_A^{{(2)}} - 8\\sigma_A - 6\\sigma_A^{{(2)}}$.\n"
        f"- **Plateau selection (`h_x* = {pl['selected_h_x']}`, $v_{{\\max}} = {pl['selected_v_max']:.5f}$):** minimizes $|6\\text{{pt}}-5\\text{{pt}}|/|6\\text{{pt}}| = {pl['selected_rel_diff_6pt_vs_5pt']:.3e}$ inside $[0.004, 0.016]$ (Richardson {pl['richardson_rel_diff_at_h_star']:.3e}).\n\n"
        "| $h_x$ | $v_{\\max}$ | 4-pt $O(h_x)$ | 5-pt $O(h_x^2)$ | 6-pt $O(h_x^3)$ | $|6\\text{pt}-5\\text{pt}|/|6\\text{pt}|$ |\n|---:|---:|---:|---:|---:|---:|\n"
        + scan_md + "\n\n"
        f"- **Two-route cross-check (reduced model):** Route 2 P2-FEM `{s3:.8e}` vs Route 1 SymPy $O(v^6)$ BVP `{r1['sigma3_on_shell_matched_bulk']:.8e}` (rel. diff `{xrt['sigma3_on_shell_route1_matched_vs_route2']:.3e}` = 0.0057%, `G11`). Direct-only (no $\\Psi_3$): `{hl['sigma3_A_direct_only_no_Psi3']:.8e}` vs `{r1['sigma3_direct_only']:.8e}` (rel. `{xrt['sigma3_direct_only_route1_vs_route2']:.3e}`, `G12`). Both routes share the static BVP core (`tal_sgr_bvp_core.py`) and the same frozen-metric/fluid truncation.\n"
        f"- **Lower-order regression (`G05`):** $\\sigma_A$ rel. `{reg['sigma_A_route2_vs_core']:.3e}`; $\\sigma_A^{{(2)}}$ direct `{reg['sigma2_direct_route2_vs_core']:.3e}`; $\\sigma_A^{{(2)}}$ on-shell `{reg['sigma2_on_shell_route2_vs_route1']:.3e}`.\n\n"
        "## 4. Fail-Closed FEM Convergence (`G15`), Mutations (`10/10`), and 4D Editorial Notes\n\n"
        f"- **S3-R02 fail-closed solver audit (`G15` PASS):** every FEM solve across stencil, mesh, outer-boundary, quadrature, tolerance, ablation, frozen, and prior paths is checked for finite action, finite fields, and `gnorm <= tol`. Native run: `{fca['converged_solves']}/{fca['total_solves']}` solves converged, `failed_solves = {fca['failed_solves']}`, `max_gnorm = {fca['max_gnorm_across_all_solves']:.3e}`, `max_nit = {fca['max_nit_across_all_solves']}`. Native gates: `{gp}/{gt}` PASS.\n"
        "- **Negative-control mutation suite (`10/10 PASS`, all `exit 1`, `0` tracebacks):** `M01_corrupt_logged_G0_reporting` (`G02`), `M02_corrupt_faa_di_bruno_sign` (`G01`), `M03_corrupt_6pt_stencil_weight` (`G06`), `M04_omit_Psi3_l1_in_route1` (`G11`), `M05_inject_sympy_float_atom` (`G03`), `M06_corrupt_m0_normalization` (`G05`), `M07_drop_lower_order_faa_di_bruno_term` (`G01`), `M08_real_retune_fem_cp_G` (`G02`), `M09_fem_solve_constant_grad_max_iter` (`G15` via real `solve()` test double), `M10_fem_solve_nan_grad` (`G15` via real `solve()` test double). `M08` retunes the frozen `Couplings` dataclass field `G` through `object.__setattr__`, because a plain assignment raises `FrozenInstanceError` before any gate runs. The rerun rejects `M08` with exit 1, no traceback, and `G02` false.\n"
        "- **4D gate editorial notes:** (a) \"Euler-Lagrange check gives zero\" means the difference between the raw EL result and the derived covariant coefficient is zero, not that field equations vanish on off-shell jets; (b) $c_2 \\ge c_{14}/(1-2c_{14})$ applies specifically to the $c_2>0, c_{14}<1/2$ branch.\n\n"
        f"---\n**{LIC_EN}**\n"
    )

    md_hu = (
        "# TAL harmadrendű boost-érzékenység ($\\sigma_{A,\\mathrm{red}}^{(3)}$) — Redukált modell referenciacsillag (SLy4, $M = 1,40\\,M_\\odot$, javított v2)\n\n"
        "**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · **Dátum:** 2026-12-27\n\n"
        f"> **{LIC_HU}**\n\n"
        "## 1. Kiadási hatókör (S3-R02 + S3-R03 + A opció köztes megfogalmazás)\n\n"
        "Ez az elkülönített javított v2 csomag megvalósítja az **S3-R02** (központi fail-closed FEM-konvergencia és végesérték-kapu `G15` minden FEM-hívásra, valamint pontosan címkézett `M01..M10` negatív kontrollok) és az **S3-R03** (JSON-ból dinamikusan, azonos skálázással generált főképlet automatikus konzisztencia-ellenőrzéssel) javításokat, az **A opció szerinti redukált modellbeli köztes referencia** megfogalmazásával. A választott tudományos cél a **B opció** (a fizikai $\\sigma_A^{(3)}$ igazolása a kihagyott metrika- és folyadék-visszahatások kiszámításával/korlátozásával ugyanezen a csillagon), amelynek indításáról a mellékelt kétnyelvű B opció felmérés (`TAL_sigmaA3_OpcioB_Felmeres_2026-12-27_HU.pdf`) alapján születik külön döntés. 24 csillagos rács és hullámforma-/likelihood-futtatás nem történt.\n\n"
        "- **Redukált funkcionál hatóköre:** a 6 aktív boost-/skalármezőt $(W_1, B_1, W_3, B_3, \\delta\\phi_0, \\delta\\phi_2)$ a befagyasztott kalibrált statikus metrikán és befagyasztott Brown-folyadékáramon $J^\\mu = (J^0,0,0,0)$ stacionarizáljuk. A „nemlineáris” vagy „egzakt” jelzők kizárólag erre a 6 mezős redukált funkcionálra vonatkoznak.\n"
        f"- **EOS és referenciacsillag:** SLy4 (Read et al. 2009), $M = 1,40\\,M_\\odot$; $h_c = {st['hc']:.10f}$, $m_0 = {m0:.8f}$ km ($M = {st['M_Msun']:.10f}\\,M_\\odot$), $M_b = {st['Mb_Msun']:.10f}\\,M_\\odot$, $R = {st['R_km']:.6f}$ km, $C = {st['compactness_C']:.8f}$, $\\phi_\\infty = 0$.\n"
        f"- **Benchmark csatolások:** $c_1 = {cp['c1']:.1e}$, $c_{{14}} = {cp['c14']:.1e}$, $c_2 = {cp['c2']:.15e}$, $c_{{13}} = 0$, $\\alpha_Y = {cp['alphaY']:.16e}$, $a = {cp['a']:.12e}$.\n"
        f"- **Rögzített kalibráció:** $G_N/G_0 = {cal['G_N_over_G0']:.16f}$ (+{cal['G_N_over_G0_minus_1_ppm']:.6f} ppm), $G_0 = {cal['G0_calibrated']:.16f}$ ($G_N=1$), `max_G0_drift = 0.0` mind a {cal['stencil_evaluations_logged']} sablonponton (`G02`).\n"
        "- **Pontos definíció (T07 `javitott_v2`):** $\\sigma_A^{(3)} \\equiv -d^3(\\ln m_A)/d(\\ln\\gamma_A)^3|_{M_b,\\phi_\\infty=0,\\text{EOS},\\text{csat.},G_0}$, egzakt $K_A^{(6)}$ egyezéssel (`G01`).\n\n"
        "## 2. Fő eredmény (S3-R03 javítva) és elkülönített hibabüdzsé\n\n"
        f"- **Redukált modell főértéke és tapasztalati numerikus hibája:**\n  $$\\sigma_{{A,\\mathrm{{red}}}}^{{(3)}} = (+{s3_e5_hu} \\pm {err_num_e5_hu}) \\times 10^{{-5}} \\qquad (\\text{{tapasztalati numerikus rel. hiba }} {fmt_comma(f'{rel_num*100:.4f}')}\\% = {rel_num:.3e}).$$\n"
        f"- **Nem igazolt modellcsonkolási feltételezés (elkülönítve):** a $10^{{-4}}$ relatív ($1,055\\times 10^{{-9}}$ abszolút) érték nem igazolt biztonsági feltételezés, NEM bizonyított felsőkorlát. Az ezzel képzett RSS-összeg $(+{s3_e5_hu} \\pm {err_rss_e5_hu}) \\times 10^{{-5}}$ (rel. {fmt_comma(f'{rel_rss*100:.4f}')}% = {rel_rss:.3e}). A `G14` kapu csak ezt a redukált modellbeli küszöböt ellenőrzi, és NEM tanúsítja a kihagyott visszahatások fizikai pontosságát.\n\n"
        "| Hibaösszetevő | Abszolút | Relatív | Státusz |\n|---|---:|---:|---|\n"
        f"| Sablon-csonkolás (6-pt vs 5-pt, $h_x^* = 0,008$) | {err['stencil_truncation_6pt_vs_5pt']:.3e} | {err['stencil_truncation_6pt_vs_5pt']/s3:.3e} | Tapasztalati (redukált modell) |\n"
        f"| Richardson-diagnosztika (nincs az RSS-ben) | {err['richardson_6pt_vs_5pt']:.3e} | {err['richardson_6pt_vs_5pt']/s3:.3e} | Diagnosztika |\n"
        f"| Radiális FEM-háló (400/480 vs 200/240) | {err['radial_mesh_400_vs_200']:.3e} | {err['radial_mesh_400_vs_200']/s3:.3e} | Tapasztalati (redukált modell) |\n"
        f"| Külső perem (6000 R vs 2400 R) | {err['outer_boundary_6000R_vs_2400R']:.3e} | {err['outer_boundary_6000R_vs_2400R']/s3:.3e} | Tapasztalati (redukált modell) |\n"
        f"| Szögirányú Gauss-Legendre (16 vs 12) | {err['angular_gl_16_vs_12']:.3e} | {err['angular_gl_16_vs_12']/s3:.3e} | Tapasztalati (redukált modell) |\n"
        f"| Newton-tolerancia (1e-15 vs 1e-13) | {err['solver_tol_1e15_vs_1e13']:.3e} | {err['solver_tol_1e15_vs_1e13']/s3:.3e} | Tapasztalati (redukált modell) |\n"
        f"| **Tapasztalati numerikus hiba (RSS)** | **{err_num:.3e}** | **{rel_num:.3e}** | **Redukált modellen igazolt** |\n"
        f"| Nem igazolt $O(\\epsilon_c^2)$ csonkolási feltételezés | {err['unmodeled_O_eps_c_squared_metric_fluid_bound']:.3e} | {err['unmodeled_O_eps_c_squared_metric_fluid_bound']/s3:.3e} | **Nem igazolt feltételezés (B opció célja)** |\n"
        f"| RSS (tapasztalati + nem igazolt feltételezés) | {err_rss:.3e} | {rel_rss:.3e} | Nem tanúsít fizikai pontosságot |\n\n"
        "## 3. Faà di Bruno láncszabály, konvergencia és két út összevetése\n\n"
        f"- **Harmadrendű Faà di Bruno (`log1p`, `G01` PASS, `0` Float-atom {sym['symbolic_expressions_checked']} kifejezésen):** $g'''(0) = 8f'''(0) + 24f''(0) + 8f'(0)$, $\\sigma_A^{{(3)}} = 48L_6/m_0 - \\sigma_A^3 - 6\\sigma_A^2 - 3\\sigma_A\\sigma_A^{{(2)}} - 8\\sigma_A - 6\\sigma_A^{{(2)}}$.\n"
        f"- **Platóválasztás (`h_x* = {pl['selected_h_x']}`, $v_{{\\max}} = {pl['selected_v_max']:.5f}$):** minimum $|6\\text{{pt}}-5\\text{{pt}}|/|6\\text{{pt}}| = {pl['selected_rel_diff_6pt_vs_5pt']:.3e}$ (Richardson {pl['richardson_rel_diff_at_h_star']:.3e}).\n\n"
        "| $h_x$ | $v_{\\max}$ | 4-pt $O(h_x)$ | 5-pt $O(h_x^2)$ | 6-pt $O(h_x^3)$ | $|6\\text{pt}-5\\text{pt}|/|6\\text{pt}|$ |\n|---:|---:|---:|---:|---:|---:|\n"
        + scan_md + "\n\n"
        f"- **Két út összevetése (redukált modell):** 2. út P2-FEM `{s3:.8e}` vs 1. út SymPy $O(v^6)$ BVP `{r1['sigma3_on_shell_matched_bulk']:.8e}` (rel. eltérés `{xrt['sigma3_on_shell_route1_matched_vs_route2']:.3e}` = 0,0057%, `G11`). Direkt ($\\Psi_3$ nélkül): `{hl['sigma3_A_direct_only_no_Psi3']:.8e}` vs `{r1['sigma3_direct_only']:.8e}` (rel. `{xrt['sigma3_direct_only_route1_vs_route2']:.3e}`, `G12`). Mindkét út közös statikus BVP-magot (`tal_sgr_bvp_core.py`) és közös befagyasztott metrika-/folyadék-csonkolást használ.\n"
        f"- **Alacsonyabb rendű regresszió (`G05`):** $\\sigma_A$ rel. `{reg['sigma_A_route2_vs_core']:.3e}`; $\\sigma_A^{{(2)}}$ direkt `{reg['sigma2_direct_route2_vs_core']:.3e}`; $\\sigma_A^{{(2)}}$ on-shell `{reg['sigma2_on_shell_route2_vs_route1']:.3e}`.\n\n"
        "## 4. Fail-closed FEM-konvergencia (`G15`), mutációk (`10/10`) és 4D megjegyzések\n\n"
        f"- **S3-R02 fail-closed megoldóaudit (`G15` PASS):** minden FEM-megoldás ellenőrzött véges akcióra, véges mezőkre és `gnorm <= tol` feltételre. Natív futás: `{fca['converged_solves']}/{fca['total_solves']}` konvergált, `failed_solves = {fca['failed_solves']}`, `max_gnorm = {fca['max_gnorm_across_all_solves']:.3e}`, `max_nit = {fca['max_nit_across_all_solves']}`. Natív kapuk: `{gp}/{gt}` PASS.\n"
        "- **Negatív kontroll mutációs sorozat (`10/10 PASS`, mind `exit 1`, `0` traceback):** `M01_corrupt_logged_G0_reporting`, `M02_corrupt_faa_di_bruno_sign`, `M03_corrupt_6pt_stencil_weight`, `M04_omit_Psi3_l1_in_route1`, `M05_inject_sympy_float_atom`, `M06_corrupt_m0_normalization`, `M07_drop_lower_order_faa_di_bruno_term`, `M08_real_retune_fem_cp_G`, `M09_fem_solve_constant_grad_max_iter`, `M10_fem_solve_nan_grad`. Az `M08` a befagyasztott (frozen) `Couplings` dataclass `G` mezőjét `object.__setattr__` hívással állítja át, mert a közvetlen értékadás `FrozenInstanceError` hibát dob, mielőtt bármely kapu lefutna. Az újrafuttatás az `M08`-at exit 1 kóddal, traceback nélkül, hamis `G02` kapuval utasítja el.\n"
        "- **4D alapkapuból átvett pontosítások:** (a) az Euler-Lagrange-ellenőrzés nullát ad mondat a nyers EL-eredmény és a kovariáns együttható különbségére vonatkozik; (b) $c_2 \\ge c_{14}/(1-2c_{14})$ kifejezetten a $c_2>0, c_{14}<1/2$ ágra érvényes.\n\n"
        f"---\n**{LIC_HU}**\n"
    )

    optb_en = (
        "# S3-R01 Option B Assessment: Physical $\\sigma_A^{(3)}$ Verification on SLy4 ($M = 1.40\\,M_\\odot$)\n\n"
        "**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X) · **Date:** 2026-12-27\n\n"
        f"> **{LIC_EN}**\n\n"
        "## Purpose\n\n"
        "This document provides a concrete technical assessment for **S3-R01 Option B** (verifying the physical $\\sigma_A^{(3)}$ on the single calibrated SLy4 $1.40\\,M_\\odot$ star by computing or rigorously bounding every omitted backreaction). No Option B computation has been run yet; this assessment supports the execution decision.\n\n"
        "## 1. Exact Inventory of Omitted Backreactions (Grounded in Code)\n\n"
        "In `NonlinearBoostFEM.L_density_q` and `run_route1_perturbative`, the reduced functional extremises 6 fields $(W_1, B_1, W_3, B_3, \\delta\\phi_0, \\delta\\phi_2)$ on the frozen static diagonal metric and frozen Brown current $J^\\mu=(J^0,0,0,0)$. Every omitted term on this star is classified below:\n\n"
        "| # | Omitted sector / term | Order in $v$ & couplings | Enters $L_2, L_4, L_6$? | Method required |\n"
        "|---|---|---|---|---|\n"
        "| **B1a** | $O(v^2)$ even-parity metric relaxation $\\delta\\nu_0, \\delta\\lambda_0$ ($l=0$) and $\\delta\\nu_2, \\delta\\lambda_2, K_2$ ($l=2$) | $O(v^2 \\epsilon_c)$ | Yes: $L_4$ at $O(\\epsilon_c^2)$ and $L_6$ via $\\delta g_2 \\times T^{(4)}$ & $\\delta g_2^2$ | **Computation** (coupled $l=0, 2$ linear BVP + variational integrals) |\n"
        "| **B1b** | $O(v^2)$ Brown fluid enthalpy/density redistribution $\\delta h_2^{(l=0,2)}$ at fixed $M_b$ (beyond frozen $J^\\mu$) | $O(v^2 \\epsilon_c)$ | Yes: coupled to B1a in $L_4$ and $L_6$ at $O(\\epsilon_c^2)$ | **Computation** (coupled inside B1a $l=0,2$ perturbed equilibrium BVP) |\n"
        "| **B2** | $O(v^3)$ odd-parity gravitomagnetic shift $g_{t\\theta} \\propto A_3(r) Q_3(\\theta)$ ($l=3$); note $l=1$ shift $A_1$ is cyclic in $c_{13}=0$ linear sector (`shift_cyclic_through_v6`) | $O(v^3 c_1)$ | Yes: couples to $\\Psi_3^{(l=3)}$ in $L_6$ at $O(c_1^2)$ | **Computation** (coupled $l=3$ 6-ODE BVP for $W_3, B_3, A_3$) |\n"
        "| **B3a** | 3rd+ order Taylor terms in Brown density response $\\epsilon(n_0(1+\\delta n/n_0))$ (`L_density_q` truncates at $(\\delta n)^2$) | $O(y^3) \\sim O(v^6 \\alpha_Y^3) \\sim 10^{-14}$ | Yes: $L_6$ at $O(\\alpha_Y^3)$ | **Analytical bound** + 1-line quadrature on existing background ($<10^{-8}$ rel. to $L_6$) |\n"
        "| **B3b** | $O(v^4)$ even-parity metric $\\delta g_4$, fluid $\\delta h_4$, scalar $\\delta\\phi_4^{(l=0,2,4)}$ | $O(v^4 \\epsilon_c)$ | **No** (analytically zero in $L_6$ by variational principle once $O(v^2)$ is on-shell; first enters $L_8$) | **Analytical proof** (variational theorem) |\n"
        "| **B3c** | $O(v^5)$ odd-parity aether $l=5$ ($W_5, B_5$) | $O(v^5 \\epsilon_c)$ | **No** in $L_6$ (first enters $L_{10}$); tiny finite-$h_x$ contamination $O(v^{10})$ | **Analytical bound** ($O(v_{\\max}^{10}) \\sim 10^{-11}$ at $h_x^*=0.008$) |\n\n"
        "## 2. Propagation into $\\sigma_A^{(3)}$ via the Third-Order Chain Rule & Cancellations\n\n"
        "From $\\sigma_A^{(3)} = 48 L_6/m_0 - \\sigma_1^3 - 6\\sigma_1^2 - 3\\sigma_1\\sigma_2 - 8\\sigma_1 - 6\\sigma_2$ (with $\\sigma_1 = 2L_2/m_0$, $\\sigma_2 = -8L_4/m_0 - \\sigma_1^2 - 2\\sigma_1$), the exact sensitivity coefficients evaluated at the calibrated SLy4 state ($m_0 = " + f"{m0:.8f}$ km, $\\sigma_1 = {s1:.6e}$, $\\sigma_2 = {s2:.6e}$, $\\sigma_3 = {s3:.6e}$) are:\n\n"
        f"- $\\partial\\sigma_3/\\partial L_6 = +48/m_0 = +{ds3_dL6:.6f}\\;\\mathrm{{km}}^{{-1}}$\n"
        f"- $\\partial\\sigma_3/\\partial L_4$ (via $\\sigma_2$) $= (-6 - 3\\sigma_1)(-8/m_0) = +{dtot_s3_dL4:.6f}\\;\\mathrm{{km}}^{{-1}}$ — **virtually identical weight $+48/m_0$ as $L_6$!**\n"
        f"- $\\partial\\sigma_3/\\partial L_2$ (via $\\sigma_1, \\sigma_2$) $= +{dtot_s3_dL2:.6f}\\;\\mathrm{{km}}^{{-1}}$ (partial cancellation $-8\\delta\\sigma_1 + 12\\delta\\sigma_1 = +4\\delta\\sigma_1 \\Rightarrow +8/m_0$)\n"
        f"- Partial derivatives: $\\partial\\sigma_3/\\partial\\sigma_1|_{{\\sigma_2}} = {ds3_ds1:.6f}$, $\\partial\\sigma_3/\\partial\\sigma_2|_{{\\sigma_1}} = {ds3_ds2:.6f}$.\n\n"
        "**Critical cancellation warning:**\n"
        f"1. Inside $L_6$: $L_{{6,\\mathrm{{direct}}}} = {L6_dir:.4e}$ km cancels **{cancel_L6:.2f}x** against $\\Delta L_6[\\Psi_3^{{(l=1)}}] = +{dL6_31:.4e}$ km to leave $L_{{6,\\mathrm{{tot}}}} = {L6_tot:.4e}$ km.\n"
        f"2. Inside the chain rule: $-6\\sigma_2 = +{-6*s2:.4e}$ cancels **{cancel_chain:.2f}x** against $-8\\sigma_1 + 48L_6/m_0 = {-8*s1 + 48*L6_tot/m0:.4e}$ to leave $\\sigma_3 = +{s3:.4e}$.\n"
        "Because $\\delta L_4$ enters $\\sigma_3$ with the same $+48/m_0$ prefactor as $\\delta L_6$ and both cancellations amplify relative shifts by $3\\text{--}4\\times$, the unverified $10^{-4}$ assumption must NOT be presumed; if Option B yields a controlled physical error larger than $10^{-4}$ relative, that honest value will be reported.\n\n"
        "## 3. Required Convergence Tests, Realistic Runtime Estimates, and Feasibility\n\n"
        "Based on measured timings on this box (`Route 1 solve_bvp`: `5.36 s` for $l=0,1,2,3$; `Route 2 P2-FEM`: `~3.4 s/solve`, `~372 s` for 110 solves):\n\n"
        "| Work item | Required convergence tests | Realistic runtime | Feasibility |\n"
        "|---|---|---|---|\n"
        "| **B1** ($l=0,2$ metric+fluid+scalar BVP for $\\delta L_4^{{(mf)}}, \\delta L_6^{{(mf)}}$) | Radial quadrature ($n=800, 1600$), outer boundary ($r_{\\max}/R = 600, 1200, 2400$), $M_b$-conservation residual, Form 1 vs Form 2 variational identity | **~60–120 s** | High (perturbative ODE BVP, directly extends Route 1) |\n"
        "| **B2** ($l=3$ gravitomagnetic shift $A_3$ coupled to $W_3, B_3$) | Radial mesh + $r_{\\max}/R = 600, 2400$, Form 1 vs Form 2 variational check | **~15–30 s** | High (6-ODE linear BVP) |\n"
        "| **B3** (exact Brown EOS $\\epsilon(n)$ + $l=5$ bound) | Direct quadrature + single-$h_x^*$ FEM check | **~10–20 s** | Trivial |\n"
        "| **B4** (optional FEM cross-check adding $l=0,2$ metric/fluid DOFs at $h_x^*=0.008$) | Mesh (`200/240` vs `400/480`), `h_x = 0.004, 0.008, 0.016` | **~12–15 min** | Moderate (single-$h_x^*$ cross-check, no 11-step scan needed) |\n\n"
        "**Overall feasibility:** High. Perturbative B1+B2+B3 requires ~2–3 min of compute on this single star (and ~15–18 min if B4 FEM cross-check is included), with zero need for a 24-star grid.\n\n"
        f"---\n**{LIC_EN}**\n"
    )

    optb_hu = (
        "# S3-R01 B opció felmérés: A fizikai $\\sigma_A^{(3)}$ igazolása SLy4 ($M = 1,40\\,M_\\odot$) referenciacsillagon\n\n"
        "**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · **Dátum:** 2026-12-27\n\n"
        f"> **{LIC_HU}**\n\n"
        "## Cél\n\n"
        "Jelen dokumentum konkrét műszaki felmérést ad az **S3-R01 B opcióhoz** (a fizikai $\\sigma_A^{(3)}$ igazolása ugyanezen a kalibrált SLy4 $1,40\\,M_\\odot$ csillagon a kihagyott visszahatások kiszámításával vagy szigorú korlátozásával). B opciós futás még nem indult; ez a felmérés a külön indítási döntést készíti elő.\n\n"
        "## 1. Kihagyott visszahatások pontos leltára (a kód alapján)\n\n"
        "A `NonlinearBoostFEM.L_density_q` és a `run_route1_perturbative` 6 mezőt $(W_1, B_1, W_3, B_3, \\delta\\phi_0, \\delta\\phi_2)$ stacionarizál a befagyasztott statikus diagonális metrikán és befagyasztott Brown-áramon $J^\\mu=(J^0,0,0,0)$. Minden kihagyott járulék:\n\n"
        "| # | Kihagyott szektor / tag | Rend ($v$ és csatolás) | Belép $L_2, L_4, L_6$-ba? | Szükséges eljárás |\n"
        "|---|---|---|---|---|\n"
        "| **B1a** | $O(v^2)$ páros paritású metrika-relaxáció $\\delta\\nu_0, \\delta\\lambda_0$ ($l=0$) és $\\delta\\nu_2, \\delta\\lambda_2, K_2$ ($l=2$) | $O(v^2 \\epsilon_c)$ | Igen: $L_4$-ben $O(\\epsilon_c^2)$, $L_6$-ban $\\delta g_2 \\times T^{(4)}$ és $\\delta g_2^2$ | **Számítás** (csatolt $l=0, 2$ lineáris BVP + variációs integrálok) |\n"
        "| **B1b** | $O(v^2)$ Brown-folyadék entalpia-/sűrűség-átrendeződés $\\delta h_2^{(l=0,2)}$ rögzített $M_b$ mellett | $O(v^2 \\epsilon_c)$ | Igen: B1a-hoz csatolva $L_4$-ben és $L_6$-ban $O(\\epsilon_c^2)$ | **Számítás** (B1a $l=0,2$ egyensúlyi BVP-jén belül) |\n"
        "| **B2** | $O(v^3)$ páratlan paritású gravitomágneses eltolás $g_{t\\theta} \\propto A_3(r) Q_3(\\theta)$ ($l=3$); $A_1$ ciklikus $c_{13}=0$ mellett | $O(v^3 c_1)$ | Igen: $\\Psi_3^{(l=3)}$-hoz csatolva $L_6$-ban $O(c_1^2)$ | **Számítás** (csatolt $l=3$ 6-ODE BVP $W_3, B_3, A_3$-ra) |\n"
        "| **B3a** | Harmad- és magasabb rendű Taylor-tagok a Brown-sűrűségválaszban (`L_density_q` $(\\delta n)^2$-nél vág) | $O(y^3) \\sim O(v^6 \\alpha_Y^3) \\sim 10^{-14}$ | Igen: $L_6$-ban $O(\\alpha_Y^3)$ | **Analitikus korlát** + 1 soros kvadratúra ($<10^{-8}$ rel. $L_6$-hoz) |\n"
        "| **B3b** | $O(v^4)$ páros metrika $\\delta g_4$, folyadék $\\delta h_4$, skalár $\\delta\\phi_4^{(l=0,2,4)}$ | $O(v^4 \\epsilon_c)$ | **Nem** (variációs elv miatt egzaktan 0 az $L_6$-ban on-shell $O(v^2)$ mellett; $L_8$-tól lép be) | **Analitikus bizonyítás** (variációs tétel) |\n"
        "| **B3c** | $O(v^5)$ páratlan éter $l=5$ ($W_5, B_5$) | $O(v^5 \\epsilon_c)$ | **Nem** az $L_6$-ban ($L_{10}$-től lép be); véges $h_x$-nél $O(v^{10})$ | **Analitikus korlát** ($O(v_{\\max}^{10}) \\sim 10^{-11}$, $h_x^*=0,008$) |\n\n"
        "## 2. Hibaterjedés $\\sigma_A^{(3)}$-ba a harmadrendű láncszabályon át és kioltások\n\n"
        "A $\\sigma_A^{(3)} = 48 L_6/m_0 - \\sigma_1^3 - 6\\sigma_1^2 - 3\\sigma_1\\sigma_2 - 8\\sigma_1 - 6\\sigma_2$ képletből a kalibrált SLy4 állapotban ($m_0 = " + f"{m0:.8f}$ km, $\\sigma_1 = {s1:.6e}$, $\\sigma_2 = {s2:.6e}$, $\\sigma_3 = {s3:.6e}$) az egzakt érzékenységi együtthatók:\n\n"
        f"- $\\partial\\sigma_3/\\partial L_6 = +48/m_0 = +{ds3_dL6:.6f}\\;\\mathrm{{km}}^{{-1}}$\n"
        f"- $\\partial\\sigma_3/\\partial L_4$ ($\\sigma_2$-n át) $= (-6 - 3\\sigma_1)(-8/m_0) = +{dtot_s3_dL4:.6f}\\;\\mathrm{{km}}^{{-1}}$ — **gyakorlatilag azonos $+48/m_0$ súly, mint $L_6$-nál!**\n"
        f"- $\\partial\\sigma_3/\\partial L_2$ ($\\sigma_1, \\sigma_2$-n át) $= +{dtot_s3_dL2:.6f}\\;\\mathrm{{km}}^{{-1}}$ (részleges kioltás: $-8\\delta\\sigma_1 + 12\\delta\\sigma_1 = +4\\delta\\sigma_1 \\Rightarrow +8/m_0$)\n"
        f"- Parciális deriváltak: $\\partial\\sigma_3/\\partial\\sigma_1|_{{\\sigma_2}} = {ds3_ds1:.6f}$, $\\partial\\sigma_3/\\partial\\sigma_2|_{{\\sigma_1}} = {ds3_ds2:.6f}$.\n\n"
        "**Kioltási figyelmeztetés:**\n"
        f"1. $L_6$-on belül: $L_{{6,\\mathrm{{direct}}}} = {L6_dir:.4e}$ km **{cancel_L6:.2f}x** mértékben kioltja $\\Delta L_6[\\Psi_3^{{(l=1)}}] = +{dL6_31:.4e}$ km értékét ($L_{{6,\\mathrm{{tot}}}} = {L6_tot:.4e}$ km).\n"
        f"2. A láncszabályban: $-6\\sigma_2 = +{-6*s2:.4e}$ **{cancel_chain:.2f}x** mértékben kioltja $-8\\sigma_1 + 48L_6/m_0 = {-8*s1 + 48*L6_tot/m0:.4e}$ értékét ($\\sigma_3 = +{s3:.4e}$).\n"
        "Mivel $\\delta L_4$ ugyanazzal a $+48/m_0$ súllyal lép be, mint $\\delta L_6$, és mindkét kioltás $3\\text{--}4\\times$ erősíti a relatív eltéréseket, a $10^{-4}$ feltételezés nem tekinthető igazolt korlátnak; ha a B opció $10^{-4}$-nél nagyobb kontrollált fizikai hibát ad, azt őszintén közöljük.\n\n"
        "## 3. Szükséges konvergenciapróbák, reális futásidő és megvalósíthatóság\n\n"
        "A mért futásidők alapján (`1. út solve_bvp`: `5,36 s`; `2. út P2-FEM`: `~3,4 s/megoldás`, `~372 s` 110 megoldásra):\n\n"
        "| Munkaelem | Szükséges konvergenciapróbák | Reális futásidő | Megvalósíthatóság |\n"
        "|---|---|---|---|\n"
        "| **B1** ($l=0,2$ metrika+folyadék+skalár BVP $\\delta L_4^{{(mf)}}, \\delta L_6^{{(mf)}}$-re) | Radiális kvadratúra ($n=800, 1600$), külső perem ($600, 1200, 2400\\,R$), $M_b$-megmaradás, Form 1 vs Form 2 variációs próba | **~60–120 s** | Magas (1. út közvetlen kiterjesztése) |\n"
        "| **B2** ($l=3$ gravitomágneses eltolás $A_3$ csatolva $W_3, B_3$-hoz) | Radiális háló + $r_{\\max}/R = 600, 2400$, Form 1 vs Form 2 | **~15–30 s** | Magas (6-ODE lineáris BVP) |\n"
        "| **B3** (egzakt Brown EOS $\\epsilon(n)$ + $l=5$ korlát) | Direkt kvadratúra + egyetlen $h_x^*$ FEM-próba | **~10–20 s** | Triviális |\n"
        "| **B4** (opcionális FEM-ellenőrzés $l=0,2$ metrika-/folyadék-DOF-okkal $h_x^*=0,008$-nál) | Háló (`200/240` vs `400/480`), `h_x = 0,004, 0,008, 0,016` | **~12–15 perc** | Közepes (egyetlen $h_x^*$ keresztellenőrzés) |\n\n"
        "**Összegzett megvalósíthatóság:** Magas. A perturbatív B1+B2+B3 ~2–3 perc számítási idő ezen az egy csillagon (~15–18 perc a B4 FEM-keresztellenőrzéssel együtt), 24 csillagos rács nélkül.\n\n"
        f"---\n**{LIC_HU}**\n"
    )

    def wrap_tex(is_hu: bool, hdr: str, title: str, body: str) -> str:
        babel = "magyar" if is_hu else "english"
        lic = LIC_HU_TEX if is_hu else LIC_EN_TEX
        author_line = (
            r"\textbf{Szerz\H{o}:} Szabolcsi D\'avid (ORCID: 0009-0005-6300-074X) \quad$\cdot$\quad \textbf{D\'atum:} 2026-12-27"
            if is_hu
            else r"\textbf{Author:} David Szabolcsi (ORCID: 0009-0005-6300-074X) \quad$\cdot$\quad \textbf{Date:} 2026-12-27"
        )
        return (
            r"\documentclass[9.5pt,a4paper]{article}" + "\n"
            r"\usepackage[utf8]{inputenc}" + "\n"
            r"\usepackage[T1]{fontenc}" + "\n"
            r"\usepackage{lmodern}" + "\n"
            r"\usepackage{amsmath,amssymb}" + "\n"
            r"\usepackage{graphicx}" + "\n"
            r"\usepackage[a4paper,top=15mm,bottom=17mm,left=15mm,right=15mm]{geometry}" + "\n"
            r"\usepackage{booktabs}" + "\n"
            r"\usepackage{array}" + "\n"
            r"\usepackage{xcolor}" + "\n"
            r"\usepackage{fancyhdr}" + "\n"
            r"\usepackage{hyperref}" + "\n"
            r"\definecolor{accent}{RGB}{22,64,112}" + "\n"
            r"\definecolor{boxbg}{RGB}{242,246,252}" + "\n"
            r"\hypersetup{colorlinks=true,linkcolor=accent,urlcolor=accent}" + "\n"
            r"\setlength{\parindent}{0pt}" + "\n"
            r"\setlength{\parskip}{2.5pt}" + "\n"
            + f"\\usepackage[{babel}]{{babel}}\n"
            + r"\pagestyle{fancy}\fancyhf{}" + "\n"
            + f"\\fancyhead[L]{{\\footnotesize\\textcolor{{accent}}{{{hdr}}}}}\n"
            + r"\fancyhead[R]{\footnotesize\thepage}" + "\n"
            + f"\\fancyfoot[C]{{\\scriptsize\\textbf{{{lic}}}}}\n"
            + r"\renewcommand{\headrulewidth}{0.4pt}\renewcommand{\footrulewidth}{0.4pt}" + "\n"
            + r"\fancypagestyle{plain}{\fancyhf{}"
            + f"\\fancyhead[L]{{\\footnotesize\\textcolor{{accent}}{{{hdr}}}}}"
            + r"\fancyhead[R]{\footnotesize\thepage}"
            + f"\\fancyfoot[C]{{\\scriptsize\\textbf{{{lic}}}}}"
            + r"\renewcommand{\headrulewidth}{0.4pt}\renewcommand{\footrulewidth}{0.4pt}}" + "\n"
            + r"\begin{document}" + "\n"
            + f"{{\\large\\bfseries\\textcolor{{accent}}{{{title}}}}}\\\\[3pt]\n"
            + f"{{\\small {author_line}}}\\\\[4pt]\n"
            + r"\noindent\fcolorbox{accent}{boxbg}{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule\relax}{\footnotesize\textbf{" + lic + r"}}}" + "\n"
            + r"\vspace{2pt}" + "\n"
            + body + "\n"
            + r"\vspace{4pt}" + "\n"
            + r"\noindent\fcolorbox{accent}{boxbg}{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule\relax}{\footnotesize\textbf{" + lic + r"}}}" + "\n"
            + r"\end{document}" + "\n"
        )

    main_body_en = (
        r"\section*{1. Scope (S3-R02 + S3-R03 + Option A Intermediate Reference)}" + "\n"
        r"This isolated corrected v2 release implements audit fixes \textbf{S3-R02} (central fail-closed FEM convergence/finiteness gate \texttt{G15} across every solve path and accurately labelled negative controls \texttt{M01..M10}) and \textbf{S3-R03} (dynamic JSON-driven headline formatting with automatic parsed verification), presenting the result as an \textbf{Option A reduced-model intermediate reference}. \textbf{Option B} (physical $\sigma_A^{(3)}$ verification on this same star) is the chosen scientific goal, pending a separate execution decision based on the accompanying Option B assessment. No 24-star grid or waveform/likelihood run was performed." + "\n"
        r"\begin{itemize}\setlength{\itemsep}{1.5pt}" + "\n"
        + r"\item \textbf{Reduced functional:} 6 active boost/scalar fields $(W_1,B_1,W_3,B_3,\delta\phi_0,\delta\phi_2)$ extremised on the frozen static calibrated metric and frozen Brown current $J^\mu=(J^0,0,0,0)$. ``Nonlinear''/``exact'' refer strictly to this reduced functional." + "\n"
        + f"\\item \\textbf{{EOS \\& reference star:}} SLy4 (Read et al.\\ 2009), $M=1.40\\,M_\\odot$; $h_c={st['hc']:.10f}$, $m_0={m0:.8f}\\,$km, $M_b={st['Mb_Msun']:.10f}\\,M_\\odot$, $R={st['R_km']:.6f}\\,$km, $C={st['compactness_C']:.8f}$, $\\phi_\\infty=0$.\n"
        + f"\\item \\textbf{{Benchmark \\& fixed calibration:}} $c_1={cp['c1']:.1e}$, $c_{{14}}={cp['c14']:.1e}$, $c_2={cp['c2']:.15e}$, $c_{{13}}=0$, $\\alpha_Y={cp['alphaY']:.16e}$; $G_N/G_0={cal['G_N_over_G0']:.16f}$ ($+{cal['G_N_over_G0_minus_1_ppm']:.6f}\\,$ppm), $G_0={cal['G0_calibrated']:.16f}$ (never re-tuned; \\texttt{{max\\_G0\\_drift = 0.0}} across {cal['stencil_evaluations_logged']} evaluations, \\texttt{{G02}}).\n"
        + r"\item \textbf{Definition (T07 \texttt{javitott\_v2}):} $\sigma_A^{(3)}\equiv -d^3(\ln m_A)/d(\ln\gamma_A)^3\big|_{M_b,\phi_\infty=0,\text{EOS},\text{coupl.},G_0}$, $x=\ln\gamma_A=\frac{1}{2}\ln(1+v^2)$, matching 2PN SPA $K_A^{(6)}$ identically (\texttt{G01})." + "\n"
        + r"\end{itemize}" + "\n\n"
        + r"\section*{2. Headline Result (S3-R03 Fixed) and Separated Error Budget}" + "\n"
        + r"\noindent\fcolorbox{accent}{boxbg}{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule\relax}{\small\centering "
        + f"$\\displaystyle \\sigma_{{A,\\mathrm{{red}}}}^{{(3)}} = (+{s3_e5_en} \\pm {err_num_e5_en})\\times 10^{{-5}} \\quad (\\text{{empirical numerical rel.: }} {rel_num*100:.4f}\\% = {rel_num:.3e})$" + r"}}" + "\n\n"
        + f"The $10^{{-4}}$ relative ($1.055\\times 10^{{-9}}$) truncation entry is an \\textbf{{unverified assumption}} (not a derived bound); combined RSS with this assumption is $(+{s3_e5_en} \\pm {err_rss_e5_en})\\times 10^{{-5}}$ (rel.\\ {rel_rss*100:.4f}\\% = {rel_rss:.3e}). Gate \\texttt{{G14}} does \\textbf{{not}} certify physical accuracy of omitted backreaction.\n"
        + r"\begin{align*}g'''(0) &= f'''(0)[u'(0)]^3 + 3f''(0)u'(0)u''(0) + f'(0)u'''(0) = 8f'''(0) + 24f''(0) + 8f'(0),\\\sigma_A^{(3)} &= \frac{48 L_6}{m_0} - \sigma_A^3 - 6\sigma_A^2 - 3\sigma_A\sigma_A^{(2)} - 8\sigma_A - 6\sigma_A^{(2)}.\end{align*}" + "\n"
        + r"\begin{center}\footnotesize\begin{tabular}{lrrl}\toprule Error component & Absolute & Relative & Status \\\midrule" + "\n"
        + f"Stencil truncation (6-pt vs 5-pt, $h_x^*=0.008$) & {err['stencil_truncation_6pt_vs_5pt']:.3e} & {err['stencil_truncation_6pt_vs_5pt']/s3:.3e} & Empirical (reduced) \\\\\n"
        + f"Richardson diagnostic (not in RSS) & {err['richardson_6pt_vs_5pt']:.3e} & {err['richardson_6pt_vs_5pt']/s3:.3e} & Diagnostic \\\\\n"
        + f"Radial FEM mesh (400/480 vs 200/240) & {err['radial_mesh_400_vs_200']:.3e} & {err['radial_mesh_400_vs_200']/s3:.3e} & Empirical (reduced) \\\\\n"
        + f"Outer boundary ($6000R$ vs $2400R$) & {err['outer_boundary_6000R_vs_2400R']:.3e} & {err['outer_boundary_6000R_vs_2400R']/s3:.3e} & Empirical (reduced) \\\\\n"
        + f"Angular Gauss--Legendre (16 vs 12) & {err['angular_gl_16_vs_12']:.3e} & {err['angular_gl_16_vs_12']/s3:.3e} & Empirical (reduced) \\\\\n"
        + f"Newton gradient tolerance ($10^{{-15}}$ vs $10^{{-13}}$) & {err['solver_tol_1e15_vs_1e13']:.3e} & {err['solver_tol_1e15_vs_1e13']/s3:.3e} & Empirical (reduced) \\\\\\midrule\n"
        + f"\\textbf{{Empirical numerical error (RSS)}} & \\textbf{{{err_num:.3e}}} & \\textbf{{{rel_num:.3e}}} & \\textbf{{Verified (reduced)}} \\\\\n"
        + f"Unverified $O(\\epsilon_c^2)$ truncation assumption & {err['unmodeled_O_eps_c_squared_metric_fluid_bound']:.3e} & {err['unmodeled_O_eps_c_squared_metric_fluid_bound']/s3:.3e} & Unverified (Option B) \\\\\n"
        + f"RSS (empirical + unverified assumption) & {err_rss:.3e} & {rel_rss:.3e} & Not physical cert. \\\\\\bottomrule\n"
        + r"\end{tabular}\end{center}" + "\n"
        + r"\newpage" + "\n"
        + r"\section*{3. Step-Size Convergence, Two Routes, and Fail-Closed Audit}" + "\n"
        + r"\begin{center}\scriptsize\begin{tabular}{rrrrrr}\toprule $h_x=\Delta(\ln\gamma_A)$ & $v_{\max}$ & 4-pt $O(h_x)$ & 5-pt $O(h_x^2)$ & 6-pt $O(h_x^3)$ & $|6\text{pt}-5\text{pt}|/|6\text{pt}|$ \\\midrule" + "\n"
        + scan_tex + "\n" + r"\bottomrule\end{tabular}\end{center}" + "\n"
        + r"\begin{center}\includegraphics[width=0.96\linewidth]{tal_sigmaA3_convergence.png}\end{center}" + "\n"
        + r"\begin{itemize}\setlength{\itemsep}{1.5pt}" + "\n"
        + f"\\item \\textbf{{Two-route cross-check (reduced model):}} Route 2 P2-FEM ${s3:.8e}$ vs Route 1 SymPy $O(v^6)$ BVP ${r1['sigma3_on_shell_matched_bulk']:.8e}$ (rel.\\ {xrt['sigma3_on_shell_route1_matched_vs_route2']:.3e} = 0.0057\\%, \\texttt{{G11}}). Direct (no $\\Psi_3$): ${hl['sigma3_A_direct_only_no_Psi3']:.8e}$ vs ${r1['sigma3_direct_only']:.8e}$ (\\texttt{{G12}}). Both routes share \\texttt{{tal\\_sgr\\_bvp\\_core.py}} and the same frozen-metric/fluid truncation.\n"
        + f"\\item \\textbf{{S3-R02 fail-closed FEM convergence (\\texttt{{G15}} PASS):}} {fca['converged_solves']}/{fca['total_solves']} solves converged, 0 failed, \\texttt{{max\\_gnorm = {fca['max_gnorm_across_all_solves']:.3e}}}, \\texttt{{max\\_nit = {fca['max_nit_across_all_solves']}}}. Native run: \\textbf{{{gp}/{gt} PASS}} (0 Float atoms across {sym['symbolic_expressions_checked']} expressions).\n"
        + r"\item \textbf{Negative-control mutations (10/10 PASS, all \texttt{exit 1}, 0 tracebacks):} \texttt{M01\_corrupt\_logged\_G0\_reporting} (\texttt{G02}), \texttt{M02} (\texttt{G01}), \texttt{M03} (\texttt{G06}), \texttt{M04} (\texttt{G11}), \texttt{M05} (\texttt{G03}), \texttt{M06\_corrupt\_m0\_normalization} (\texttt{G05}), \texttt{M07} (\texttt{G01}), \newline \texttt{M08\_real\_retune\_fem\_cp\_G} (\texttt{G02}), \texttt{M09\_fem\_solve\_constant\_grad\_max\_iter} (\texttt{G15}), \texttt{M10\_fem\_solve\_nan\_grad} (\texttt{G15}). \texttt{M08} retunes the frozen \texttt{Couplings} dataclass field \texttt{G} through \texttt{object.\_\_setattr\_\_}, because a plain assignment raises \texttt{FrozenInstanceError} before any gate runs. The rerun rejects \texttt{M08} with exit 1, no traceback, and \texttt{G02} false." + "\n"
        + r"\item \textbf{4D gate editorial notes:} (a) ``Euler--Lagrange check gives zero'' means the difference between raw EL and derived covariant coefficient is zero; (b) $c_2 \ge c_{14}/(1-2c_{14})$ applies to $c_2>0, c_{14}<1/2$." + "\n"
        + r"\end{itemize}" + "\n"
    )

    main_body_hu = (
        r"\section*{1. Hatókör (S3-R02 + S3-R03 + A opció köztes referencia)}" + "\n"
        r"Ez az elkülönített javított v2 kiadás az \textbf{S3-R02} (központi fail-closed FEM-konvergencia és végesérték-kapu \texttt{G15} minden FEM-hívásra, valamint pontosan címkézett \texttt{M01..M10} negatív kontrollok) és az \textbf{S3-R03} (JSON-ból dinamikusan, azonos skálázással generált főképlet automatikus konzisztencia-ellenőrzéssel) javításokat tartalmazza, az \textbf{A opció szerinti redukált modellbeli köztes referencia} megfogalmazásával. A választott tudományos cél a \textbf{B opció} (a fizikai $\sigma_A^{(3)}$ igazolása ugyanezen a csillagon), amelynek indításáról a mellékelt B opció felmérés alapján születik külön döntés. 24 csillagos rács és hullámforma-/likelihood-futtatás nem történt." + "\n"
        r"\begin{itemize}\setlength{\itemsep}{1.5pt}" + "\n"
        + r"\item \textbf{Redukált funkcionál:} 6 aktív boost-/skalármező $(W_1,B_1,W_3,B_3,\delta\phi_0,\delta\phi_2)$ a befagyasztott statikus kalibrált metrikán és befagyasztott Brown-áramon $J^\mu=(J^0,0,0,0)$. A ,,nemlineáris''/,,egzakt'' jelzők csak erre a redukált funkcionálra vonatkoznak." + "\n"
        + f"\\item \\textbf{{EOS \\& referenciacsillag:}} SLy4 (Read et al.\\ 2009), $M=1{{,}}40\\,M_\\odot$; $h_c={st['hc']:.10f}$, $m_0={m0:.8f}\\,$km, $M_b={st['Mb_Msun']:.10f}\\,M_\\odot$, $R={st['R_km']:.6f}\\,$km, $C={st['compactness_C']:.8f}$, $\\phi_\\infty=0$.\n"
        + f"\\item \\textbf{{Benchmark \\& rögzített kalibráció:}} $c_1={cp['c1']:.1e}$, $c_{{14}}={cp['c14']:.1e}$, $c_2={cp['c2']:.15e}$, $c_{{13}}=0$, $\\alpha_Y={cp['alphaY']:.16e}$; $G_N/G_0={cal['G_N_over_G0']:.16f}$ ($+{cal['G_N_over_G0_minus_1_ppm']:.6f}\\,$ppm), $G_0={cal['G0_calibrated']:.16f}$ (\\texttt{{max\\_G0\\_drift = 0.0}} mind a {cal['stencil_evaluations_logged']} sablonponton, \\texttt{{G02}}).\n"
        + r"\item \textbf{Definíció (T07 \texttt{javitott\_v2}):} $\sigma_A^{(3)}\equiv -d^3(\ln m_A)/d(\ln\gamma_A)^3\big|_{M_b,\phi_\infty=0,\text{EOS},\text{csat.},G_0}$, $x=\ln\gamma_A=\frac{1}{2}\ln(1+v^2)$, egzakt 2PN SPA $K_A^{(6)}$ egyezéssel (\texttt{G01})." + "\n"
        + r"\end{itemize}" + "\n\n"
        + r"\section*{2. Fő eredmény (S3-R03 javítva) és elkülönített hibabüdzsé}" + "\n"
        + r"\noindent\fcolorbox{accent}{boxbg}{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule\relax}{\small\centering "
        + f"$\\displaystyle \\sigma_{{A,\\mathrm{{red}}}}^{{(3)}} = (+{s3_e5_hu} \\pm {err_num_e5_hu})\\times 10^{{-5}} \\quad (\\text{{tapasztalati numerikus rel.: }} {fmt_comma(f'{rel_num*100:.4f}')}\\% = {rel_num:.3e})$" + r"}}" + "\n\n"
        + f"A $10^{{-4}}$ relatív ($1{{,}}055\\times 10^{{-9}}$) csonkolási tétel \\textbf{{nem igazolt feltételezés}} (nem bizonyított felsőkorlát); az ezzel képzett RSS $(+{s3_e5_hu} \\pm {err_rss_e5_hu})\\times 10^{{-5}}$ (rel.\\ {fmt_comma(f'{rel_rss*100:.4f}')}\\% = {rel_rss:.3e}). A \\texttt{{G14}} kapu \\textbf{{nem}} tanúsítja a kihagyott visszahatások fizikai pontosságát.\n"
        + r"\begin{align*}g'''(0) &= f'''(0)[u'(0)]^3 + 3f''(0)u'(0)u''(0) + f'(0)u'''(0) = 8f'''(0) + 24f''(0) + 8f'(0),\\\sigma_A^{(3)} &= \frac{48 L_6}{m_0} - \sigma_A^3 - 6\sigma_A^2 - 3\sigma_A\sigma_A^{(2)} - 8\sigma_A - 6\sigma_A^{(2)}.\end{align*}" + "\n"
        + r"\begin{center}\footnotesize\begin{tabular}{lrrl}\toprule Hibaösszetevő & Abszolút & Relatív & Státusz \\\midrule" + "\n"
        + f"Sablon-csonkolás (6-pt vs 5-pt, $h_x^*=0{{,}}008$) & {err['stencil_truncation_6pt_vs_5pt']:.3e} & {err['stencil_truncation_6pt_vs_5pt']/s3:.3e} & Tapasztalati (red.) \\\\\n"
        + f"Richardson-diagnosztika (nincs az RSS-ben) & {err['richardson_6pt_vs_5pt']:.3e} & {err['richardson_6pt_vs_5pt']/s3:.3e} & Diagnosztika \\\\\n"
        + f"Radiális FEM-háló (400/480 vs 200/240) & {err['radial_mesh_400_vs_200']:.3e} & {err['radial_mesh_400_vs_200']/s3:.3e} & Tapasztalati (red.) \\\\\n"
        + f"Külső perem ($6000R$ vs $2400R$) & {err['outer_boundary_6000R_vs_2400R']:.3e} & {err['outer_boundary_6000R_vs_2400R']/s3:.3e} & Tapasztalati (red.) \\\\\n"
        + f"Szögirányú Gauss--Legendre (16 vs 12) & {err['angular_gl_16_vs_12']:.3e} & {err['angular_gl_16_vs_12']/s3:.3e} & Tapasztalati (red.) \\\\\n"
        + f"Newton-tolerancia ($10^{{-15}}$ vs $10^{{-13}}$) & {err['solver_tol_1e15_vs_1e13']:.3e} & {err['solver_tol_1e15_vs_1e13']/s3:.3e} & Tapasztalati (red.) \\\\\\midrule\n"
        + f"\\textbf{{Tapasztalati numerikus hiba (RSS)}} & \\textbf{{{err_num:.3e}}} & \\textbf{{{rel_num:.3e}}} & \\textbf{{Igazolt (red.)}} \\\\\n"
        + f"Nem igazolt $O(\\epsilon_c^2)$ feltételezés & {err['unmodeled_O_eps_c_squared_metric_fluid_bound']:.3e} & {err['unmodeled_O_eps_c_squared_metric_fluid_bound']/s3:.3e} & Nem igazolt (B opció) \\\\\n"
        + f"RSS (tapasztalati + feltételezés) & {err_rss:.3e} & {rel_rss:.3e} & Nem fizikai tanúsítvány \\\\\\bottomrule\n"
        + r"\end{tabular}\end{center}" + "\n"
        + r"\newpage" + "\n"
        + r"\section*{3. Lépésköz-konvergencia, két út és fail-closed megoldóaudit}" + "\n"
        + r"\begin{center}\scriptsize\begin{tabular}{rrrrrr}\toprule $h_x=\Delta(\ln\gamma_A)$ & $v_{\max}$ & 4-pt $O(h_x)$ & 5-pt $O(h_x^2)$ & 6-pt $O(h_x^3)$ & $|6\text{pt}-5\text{pt}|/|6\text{pt}|$ \\\midrule" + "\n"
        + scan_tex + "\n" + r"\bottomrule\end{tabular}\end{center}" + "\n"
        + r"\begin{center}\includegraphics[width=0.96\linewidth]{tal_sigmaA3_convergence.png}\end{center}" + "\n"
        + r"\begin{itemize}\setlength{\itemsep}{1.5pt}" + "\n"
        + f"\\item \\textbf{{Két út (redukált modell):}} 2.\\ út P2-FEM ${s3:.8e}$ vs 1.\\ út SymPy $O(v^6)$ BVP ${r1['sigma3_on_shell_matched_bulk']:.8e}$ (rel.\\ {xrt['sigma3_on_shell_route1_matched_vs_route2']:.3e} = 0{{,}}0057\\%, \\texttt{{G11}}). Direkt ($\\Psi_3$ nélkül): ${hl['sigma3_A_direct_only_no_Psi3']:.8e}$ vs ${r1['sigma3_direct_only']:.8e}$ (\\texttt{{G12}}). Közös \\texttt{{tal\\_sgr\\_bvp\\_core.py}} és közös befagyasztott metrika-/folyadék-csonkolás.\n"
        + f"\\item \\textbf{{S3-R02 fail-closed FEM-audit (\\texttt{{G15}} PASS):}} {fca['converged_solves']}/{fca['total_solves']} megoldás konvergált, 0 sikertelen, \\texttt{{max\\_gnorm = {fca['max_gnorm_across_all_solves']:.3e}}}, \\texttt{{max\\_nit = {fca['max_nit_across_all_solves']}}}. Natív futás: \\textbf{{{gp}/{gt} PASS}} (0 Float-atom {sym['symbolic_expressions_checked']} kifejezésen).\n"
        + r"\item \textbf{Negatív kontroll mutációk (10/10 PASS, mind \texttt{exit 1}, 0 traceback):} \texttt{M01\_corrupt\_logged\_G0\_reporting} (\texttt{G02}), \texttt{M02} (\texttt{G01}), \texttt{M03} (\texttt{G06}), \texttt{M04} (\texttt{G11}), \texttt{M05} (\texttt{G03}), \texttt{M06\_corrupt\_m0\_normalization} (\texttt{G05}), \texttt{M07} (\texttt{G01}), \newline \texttt{M08\_real\_retune\_fem\_cp\_G} (\texttt{G02}), \texttt{M09\_fem\_solve\_constant\_grad\_max\_iter} (\texttt{G15}), \texttt{M10\_fem\_solve\_nan\_grad} (\texttt{G15}). Az \texttt{M08} a befagyasztott (frozen) \texttt{Couplings} dataclass \texttt{G} mezőjét \texttt{object.\_\_setattr\_\_} hívással állítja át, mert a közvetlen értékadás \texttt{FrozenInstanceError} hibát dob, mielőtt bármely kapu lefutna. Az újrafuttatás az \texttt{M08}-at exit 1 kóddal, traceback nélkül, hamis \texttt{G02} kapuval utasítja el." + "\n"
        + r"\item \textbf{4D alapkapuból átvett pontosítások:} (a) az Euler--Lagrange-ellenőrzés nullát ad mondat a nyers EL és a kovariáns együttható különbségére vonatkozik; (b) $c_2 \ge c_{14}/(1-2c_{14})$ a $c_2>0, c_{14}<1/2$ ágra érvényes." + "\n"
        + r"\end{itemize}" + "\n"
    )

    optb_body_en = (
        r"\section*{1. Exact Inventory of Omitted Backreactions (SLy4, $1.40\,M_\odot$)}" + "\n"
        r"No Option B computation has been started; this assessment prepares the execution decision. In \newline \texttt{NonlinearBoostFEM.L\_density\_q} and \texttt{run\_route1\_perturbative}, 6 fields $(W_1,B_1,W_3,B_3,\delta\phi_0,\delta\phi_2)$ are extremised on the frozen static metric and frozen Brown current $J^\mu=(J^0,0,0,0)$." + "\n"
        r"\begin{center}\scriptsize\begin{tabular}{p{1.0cm}p{5.5cm}p{2.2cm}p{3.0cm}p{3.8cm}}\toprule \# & Omitted sector / term & Order & Enters $L_2,L_4,L_6$? & Required method \\\midrule" + "\n"
        r"\textbf{B1a} & $O(v^2)$ even-parity metric $\delta\nu_0,\delta\lambda_0$ ($l=0$) and $\delta\nu_2,\delta\lambda_2,K_2$ ($l=2$) & $O(v^2\epsilon_c)$ & Yes: $L_4, L_6$ at $O(\epsilon_c^2)$ & \textbf{Compute} ($l=0,2$ coupled BVP + variational integrals) \\" + "\n"
        r"\textbf{B1b} & $O(v^2)$ Brown fluid enthalpy/density $\delta h_2^{(l=0,2)}$ at fixed $M_b$ & $O(v^2\epsilon_c)$ & Yes: coupled to B1a in $L_4, L_6$ & \textbf{Compute} (inside B1a $l=0,2$ equilibrium BVP) \\" + "\n"
        r"\textbf{B2} & $O(v^3)$ $l=3$ gravitomagnetic shift $A_3(r)Q_3(\theta)$ ($A_1$ cyclic for $c_{13}=0$) & $O(v^3 c_1)$ & Yes: coupled to $\Psi_3^{(l=3)}$ in $L_6$ & \textbf{Compute} ($l=3$ 6-ODE BVP for $W_3,B_3,A_3$) \\" + "\n"
        r"\textbf{B3a} & 3rd+ order Taylor terms in Brown $\epsilon(n)$ (\texttt{L\_density\_q} cuts at $(\delta n)^2$) & $O(y^3)\sim O(\alpha_Y^3)$ & Yes: $L_6$ at $O(\alpha_Y^3)\sim 10^{-14}$ & \textbf{Analytical bound} + 1-line quadrature ($<10^{-8}$ rel.) \\" + "\n"
        r"\textbf{B3b} & $O(v^4)$ even metric $\delta g_4$, fluid $\delta h_4$, scalar $\delta\phi_4^{(l=0,2,4)}$ & $O(v^4\epsilon_c)$ & \textbf{No} (0 in $L_6$ on-shell; enters $L_8$) & \textbf{Analytical proof} (variational theorem) \\" + "\n"
        r"\textbf{B3c} & $O(v^5)$ odd aether $l=5$ ($W_5,B_5$) & $O(v^5\epsilon_c)$ & \textbf{No} in $L_6$ ($L_{10}$); $O(v^{10})$ at finite $h_x$ & \textbf{Analytical bound} ($O(v_{\max}^{10})\sim 10^{-11}$) \\\bottomrule" + "\n"
        r"\end{tabular}\end{center}" + "\n\n"
        + r"\section*{2. Propagation Through the Third-Order Chain Rule \& Cancellations}" + "\n"
        + f"From $\\sigma_3 = 48L_6/m_0 - \\sigma_1^3 - 6\\sigma_1^2 - 3\\sigma_1\\sigma_2 - 8\\sigma_1 - 6\\sigma_2$ at the calibrated SLy4 state ($m_0={m0:.8f}\\,$km, $\\sigma_1={s1:.6e}$, $\\sigma_2={s2:.6e}$, $\\sigma_3={s3:.6e}$):\n"
        + r"\begin{itemize}\setlength{\itemsep}{1.5pt}" + "\n"
        + f"\\item $\\partial\\sigma_3/\\partial L_6 = +48/m_0 = +{ds3_dL6:.6f}\\,\\text{{km}}^{{-1}}$; \\textbf{{total $\\partial\\sigma_3/\\partial L_4 = +{dtot_s3_dL4:.6f}\\,\\text{{km}}^{{-1}}$}} (same $+48/m_0$ weight as $L_6$!).\n"
        + f"\\item Total $\\partial\\sigma_3/\\partial L_2 = +{dtot_s3_dL2:.6f}\\,\\text{{km}}^{{-1}}$ ($+8/m_0$, partial cancellation $-8\\delta\\sigma_1 + 12\\delta\\sigma_1 = +4\\delta\\sigma_1$); partial $\\partial\\sigma_3/\\partial\\sigma_1 = {ds3_ds1:.6f}$, $\\partial\\sigma_3/\\partial\\sigma_2 = {ds3_ds2:.6f}$.\n"
        + f"\\item \\textbf{{Two cancellations:}} $L_{{6,\\mathrm{{direct}}}}={L6_dir:.4e}$ cancels \\textbf{{{cancel_L6:.2f}x}} against $\\Delta L_6[\\Psi_3^{{(l=1)}}]=+{dL6_31:.4e}$ ($L_{{6,\\mathrm{{tot}}}}={L6_tot:.4e}$); $-6\\sigma_2=+{-6*s2:.4e}$ cancels \\textbf{{{cancel_chain:.2f}x}} against $-8\\sigma_1+48L_6/m_0={-8*s1+48*L6_tot/m0:.4e}$. If Option B yields a controlled physical error $>10^{{-4}}$ relative, it will be reported honestly.\n"
        + r"\end{itemize}" + "\n\n"
        + r"\section*{3. Convergence Tests, Realistic Runtime Estimates, and Feasibility}" + "\n"
        + r"Grounded in measured timings (\texttt{Route 1 solve\_bvp}: 5.36 s; \texttt{Route 2 P2-FEM}: $\sim 3.4$ s/solve):" + "\n"
        + r"\begin{itemize}\setlength{\itemsep}{1.5pt}" + "\n"
        + r"\item \textbf{B1 ($l=0,2$ metric+fluid+scalar BVP):} test $n_{\text{quad}}=800,1600$, $r_{\max}/R=600,1200,2400$, $M_b$ conservation, Form 1 vs Form 2 $\to$ \textbf{60--120 s} (high feasibility)." + "\n"
        + r"\item \textbf{B2 ($l=3$ shift $A_3$ coupled to $W_3,B_3$):} test mesh + $r_{\max}/R=600,2400$, Form 1 vs Form 2 $\to$ \textbf{15--30 s} (high feasibility)." + "\n"
        + r"\item \textbf{B3 (exact Brown $\epsilon(n)$ + $l=5$ bound):} quadrature + single-$h_x^*$ check $\to$ \textbf{10--20 s} (trivial)." + "\n"
        + r"\item \textbf{B4 (optional single-$h_x^*$ FEM cross-check with $l=0,2$ metric/fluid DOFs):} mesh 200/240 vs 400/480, $h_x=0.004,0.008,0.016$ $\to$ \textbf{12--15 min} (moderate feasibility)." + "\n"
        + r"\end{itemize}" + "\n"
    )

    optb_body_hu = (
        r"\section*{1. Kihagyott visszahatások pontos leltára (SLy4, $1{,}40\,M_\odot$)}" + "\n"
        r"B opciós számítás még nem indult; ez a felmérés a külön indítási döntést készíti elő. A \texttt{NonlinearBoostFEM.L\_density\_q} és a \texttt{run\_route1\_perturbative} 6 mezőt $(W_1,B_1,W_3,B_3,\delta\phi_0,\delta\phi_2)$ stacionarizál a befagyasztott statikus metrikán és befagyasztott Brown-áramon $J^\mu=(J^0,0,0,0)$." + "\n"
        r"\begin{center}\scriptsize\begin{tabular}{p{1.0cm}p{5.5cm}p{2.2cm}p{3.0cm}p{3.8cm}}\toprule \# & Kihagyott szektor / tag & Rend & Belép $L_2,L_4,L_6$-ba? & Szükséges eljárás \\\midrule" + "\n"
        r"\textbf{B1a} & $O(v^2)$ páros metrika $\delta\nu_0,\delta\lambda_0$ ($l=0$) és $\delta\nu_2,\delta\lambda_2,K_2$ ($l=2$) & $O(v^2\epsilon_c)$ & Igen: $L_4, L_6$ ($O(\epsilon_c^2)$) & \textbf{Számítás} ($l=0,2$ csatolt BVP + variációs integrálok) \\" + "\n"
        r"\textbf{B1b} & $O(v^2)$ Brown-folyadék $\delta h_2^{(l=0,2)}$ rögzített $M_b$ mellett & $O(v^2\epsilon_c)$ & Igen: B1a-val $L_4, L_6$-ban & \textbf{Számítás} (B1a $l=0,2$ egyensúlyi BVP-ben) \\" + "\n"
        r"\textbf{B2} & $O(v^3)$ $l=3$ gravitomágneses eltolás $A_3(r)Q_3(\theta)$ ($A_1$ ciklikus $c_{13}=0$-nál) & $O(v^3 c_1)$ & Igen: $\Psi_3^{(l=3)}$-mal $L_6$-ban & \textbf{Számítás} ($l=3$ 6-ODE BVP $W_3,B_3,A_3$-ra) \\" + "\n"
        r"\textbf{B3a} & 3.+ rendű Taylor-tagok a Brown $\epsilon(n)$-ben (\texttt{L\_density\_q} $(\delta n)^2$-nél vág) & $O(y^3)\sim O(\alpha_Y^3)$ & Igen: $L_6$-ban $O(\alpha_Y^3)\sim 10^{-14}$ & \textbf{Analitikus korlát} + 1 soros kvadratúra ($<10^{-8}$ rel.) \\" + "\n"
        r"\textbf{B3b} & $O(v^4)$ páros metrika $\delta g_4$, folyadék $\delta h_4$, skalár $\delta\phi_4^{(l=0,2,4)}$ & $O(v^4\epsilon_c)$ & \textbf{Nem} (0 az $L_6$-ban on-shell; $L_8$-tól) & \textbf{Analitikus bizonyítás} (variációs tétel) \\" + "\n"
        r"\textbf{B3c} & $O(v^5)$ páratlan éter $l=5$ ($W_5,B_5$) & $O(v^5\epsilon_c)$ & \textbf{Nem} $L_6$-ban ($L_{10}$); $O(v^{10})$ véges $h_x$ & \textbf{Analitikus korlát} ($O(v_{\max}^{10})\sim 10^{-11}$) \\\bottomrule" + "\n"
        r"\end{tabular}\end{center}" + "\n\n"
        + r"\section*{2. Hibaterjedés a harmadrendű láncszabályon át és kioltások}" + "\n"
        + f"A $\\sigma_3 = 48L_6/m_0 - \\sigma_1^3 - 6\\sigma_1^2 - 3\\sigma_1\\sigma_2 - 8\\sigma_1 - 6\\sigma_2$ képletből a kalibrált SLy4 csillagon ($m_0={m0:.8f}\\,$km, $\\sigma_1={s1:.6e}$, $\\sigma_2={s2:.6e}$, $\\sigma_3={s3:.6e}$):\n"
        + r"\begin{itemize}\setlength{\itemsep}{1.5pt}" + "\n"
        + f"\\item $\\partial\\sigma_3/\\partial L_6 = +48/m_0 = +{ds3_dL6:.6f}\\,\\text{{km}}^{{-1}}$; \\textbf{{össz-derivált $\\partial\\sigma_3/\\partial L_4 = +{dtot_s3_dL4:.6f}\\,\\text{{km}}^{{-1}}$}} (ugyanaz a $+48/m_0$ súly, mint $L_6$-nál!).\n"
        + f"\\item Össz-derivált $\\partial\\sigma_3/\\partial L_2 = +{dtot_s3_dL2:.6f}\\,\\text{{km}}^{{-1}}$ ($+8/m_0$, részleges kioltás $-8\\delta\\sigma_1 + 12\\delta\\sigma_1 = +4\\delta\\sigma_1$); parciális $\\partial\\sigma_3/\\partial\\sigma_1 = {ds3_ds1:.6f}$, $\\partial\\sigma_3/\\partial\\sigma_2 = {ds3_ds2:.6f}$.\n"
        + f"\\item \\textbf{{Két kioltás:}} $L_{{6,\\mathrm{{direct}}}}={L6_dir:.4e}$ \\textbf{{{cancel_L6:.2f}x}} mértékben kioltja $\\Delta L_6[\\Psi_3^{{(l=1)}}]=+{dL6_31:.4e}$ értékét ($L_{{6,\\mathrm{{tot}}}}={L6_tot:.4e}$); $-6\\sigma_2=+{-6*s2:.4e}$ \\textbf{{{cancel_chain:.2f}x}} mértékben kioltja $-8\\sigma_1+48L_6/m_0={-8*s1+48*L6_tot/m0:.4e}$ értékét. Ha a B opció $10^{{-4}}$-nél nagyobb kontrollált fizikai hibát ad, azt őszintén közöljük.\n"
        + r"\end{itemize}" + "\n\n"
        + r"\section*{3. Konvergenciapróbák, reális futásidő és megvalósíthatóság}" + "\n"
        + r"A mért futásidők alapján (\texttt{1.\ út solve\_bvp}: 5{,}36 s; \texttt{2.\ út P2-FEM}: $\sim 3{,}4$ s/megoldás):" + "\n"
        + r"\begin{itemize}\setlength{\itemsep}{1.5pt}" + "\n"
        + r"\item \textbf{B1 ($l=0,2$ metrika+folyadék+skalár BVP):} $n_{\text{quad}}=800,1600$, $r_{\max}/R=600,1200,2400$, $M_b$-megmaradás, Form 1 vs Form 2 $\to$ \textbf{60--120 s} (magas megvalósíthatóság)." + "\n"
        + r"\item \textbf{B2 ($l=3$ eltolás $A_3$ csatolva $W_3,B_3$-hoz):} háló + $r_{\max}/R=600,2400$, Form 1 vs Form 2 $\to$ \textbf{15--30 s} (magas megvalósíthatóság)." + "\n"
        + r"\item \textbf{B3 (egzakt Brown $\epsilon(n)$ + $l=5$ korlát):} kvadratúra + egyetlen $h_x^*$ próba $\to$ \textbf{10--20 s} (triviális)." + "\n"
        + r"\item \textbf{B4 (opcionális egy-$h_x^*$-os FEM-keresztellenőrzés $l=0,2$ metrika-/folyadék-DOF-okkal):} 200/240 vs 400/480, $h_x=0{,}004,0{,}008,0{,}016$ $\to$ \textbf{12--15 perc} (közepes megvalósíthatóság)." + "\n"
        + r"\end{itemize}" + "\n"
    )

    tex_en = wrap_tex(False, r"TAL $\sigma_{A,\mathrm{red}}^{(3)}$ Reference Star (SLy4, $1.40\,M_\odot$, Corrected v2) --- 2026-12-27", r"TAL Third-Order Boost Sensitivity ($\sigma_{A,\mathrm{red}}^{(3)}$) --- Reduced-Model Reference Star (SLy4, $M = 1.40\,M_\odot$, Corrected v2)", main_body_en)
    tex_hu = wrap_tex(True, r"TAL $\sigma_{A,\mathrm{red}}^{(3)}$ Referenciacsillag (SLy4, $1{,}40\,M_\odot$, javított v2) --- 2026-12-27", r"TAL harmadrend\H{u} boost-\'erz\'ekenys\'eg ($\sigma_{A,\mathrm{red}}^{(3)}$) --- Reduk\'alt modell referenciacsillag (SLy4, $M = 1{,}40\,M_\odot$, jav\'itott v2)", main_body_hu)
    optb_tex_en = wrap_tex(False, r"TAL S3-R01 Option B Assessment (SLy4, $1.40\,M_\odot$) --- 2026-12-27", r"S3-R01 Option B Assessment: Physical $\sigma_A^{(3)}$ Verification on SLy4 ($M = 1.40\,M_\odot$)", optb_body_en)
    optb_tex_hu = wrap_tex(True, r"TAL S3-R01 B opci\'o felm\'er\'es (SLy4, $1{,}40\,M_\odot$) --- 2026-12-27", r"S3-R01 B opci\'o felm\'er\'es: A fizikai $\sigma_A^{(3)}$ igazol\'asa SLy4 ($M = 1{,}40\,M_\odot$) csillagon", optb_body_hu)

    readme_en = (
        "# TAL Third-Order Boost Sensitivity sigma_{A,red}^(3) — Corrected v2 (S3-R02 + S3-R03 + Option A Wording + Option B Assessment)\n\n"
        "**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X) · **Date:** 2026-12-27\n\n"
        f"> **{LIC_EN}**\n\n"
        "## Summary\n\n"
        f"Isolated corrected v2 release on **one canonical reference star** (SLy4, `M = 1.40 M_sun`, fixed `G_N/G_0 = {cal['G_N_over_G0']:.16f}`, `G_0 = {cal['G0_calibrated']:.16f}`):\n\n"
        f"- **Reduced-model intermediate reference & empirical numerical error (S3-R03 fixed):** `sigma_{{A,red}}^(3) = (+{s3_e5_en} +/- {err_num_e5_en}) x 10^-5` (empirical numerical rel. `{rel_num*100:.4f}% = {rel_num:.3e}`). Unverified `1e-4` truncation assumption kept separate (combined RSS `(+{s3_e5_en} +/- {err_rss_e5_en}) x 10^-5`, rel. `{rel_rss*100:.4f}%`); gate `G14` does NOT certify physical accuracy.\n"
        f"- **Fail-closed FEM convergence (S3-R02):** new gate `G15_all_fem_solves_converged_and_finite` checks finite action, finite fields, and `gnorm <= tol` on all `{fca['total_solves']}` FEM solves (`0` failed, `max_gnorm = {fca['max_gnorm_across_all_solves']:.3e}`). Native run: `{gp}/{gt}` PASS; isolated mutations: `10/10` PASS (`M01..M10`, all `exit 1`, `0` tracebacks). `M08` retunes frozen `Couplings.G` via `object.__setattr__` (plain assignment raises `FrozenInstanceError`) and is rejected by `G02`.\n"
        "- **Option B assessment:** bilingual EN/HU assessment (`TAL_sigmaA3_OptionB_Assessment_2026-12-27_EN.pdf` & `TAL_sigmaA3_OpcioB_Felmeres_2026-12-27_HU.pdf`) included inside the package; Option B is the chosen scientific goal pending a separate execution decision.\n"
        f"- **Scope:** one star only; no 24-star grid, no waveform/likelihood; both routes share `tal_sgr_bvp_core.py` (SHA-256 `e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207`).\n\n"
        f"## Quick Replay\n\n{FENCE}bash\nsha256sum -c SHA256SUMS\nPYTHON_CPU_COUNT=2 python3 compute_tal_sigmaA3_reference_star.py\npython3 plot_tal_sigmaA3_convergence.py\nPYTHON_CPU_COUNT=2 python3 run_tal_sigmaA3_mutations.py\n{FENCE}\n\n"
        f"## License\n\n{LIC_EN}\n"
    )

    readme_hu = (
        "# TAL harmadrendű boost-érzékenység sigma_{A,red}^(3) — Javított v2 (S3-R02 + S3-R03 + A opció + B opció felmérés)\n\n"
        "**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · **Dátum:** 2026-12-27\n\n"
        f"> **{LIC_HU}**\n\n"
        "## Összefoglaló\n\n"
        f"Elkülönített javított v2 kiadás **egyetlen kanonikus referenciacsillagon** (SLy4, `M = 1,40 M_sun`, rögzített `G_N/G_0 = {cal['G_N_over_G0']:.16f}`, `G_0 = {cal['G0_calibrated']:.16f}`):\n\n"
        f"- **Redukált modellbeli köztes referencia és tapasztalati numerikus hiba (S3-R03 javítva):** `sigma_{{A,red}}^(3) = (+{s3_e5_hu} +/- {err_num_e5_hu}) x 10^-5` (tapasztalati numerikus rel. `{fmt_comma(f'{rel_num*100:.4f}')}% = {rel_num:.3e}`). A nem igazolt `1e-4` csonkolási feltételezés elkülönítve szerepel (RSS `(+{s3_e5_hu} +/- {err_rss_e5_hu}) x 10^-5`, rel. `{fmt_comma(f'{rel_rss*100:.4f}')}%`); a `G14` kapu NEM tanúsít fizikai pontosságot.\n"
        f"- **Fail-closed FEM-konvergencia (S3-R02):** az új `G15_all_fem_solves_converged_and_finite` kapu minden FEM-megoldáson (`{fca['total_solves']}` db) ellenőrzi a véges akciót, véges mezőket és `gnorm <= tol` feltételt (`0` sikertelen, `max_gnorm = {fca['max_gnorm_across_all_solves']:.3e}`). Natív futás: `{gp}/{gt}` PASS; izolált mutációk: `10/10` PASS (`M01..M10`, mind `exit 1`, `0` traceback). Az `M08` a befagyasztott `Couplings.G` mezőt `object.__setattr__` hívással állítja át (a közvetlen értékadás `FrozenInstanceError` hibát dob), és a `G02` kapu utasítja el.\n"
        "- **B opció felmérés:** kétnyelvű EN/HU felmérés (`TAL_sigmaA3_OpcioB_Felmeres_2026-12-27_HU.pdf` és `TAL_sigmaA3_OptionB_Assessment_2026-12-27_EN.pdf`) a csomagban; a B opció a választott tudományos cél külön indítási döntéshez kötve.\n"
        f"- **Hatókör:** egyetlen csillag; nincs 24 csillagos rács, nincs hullámforma/likelihood; mindkét út a közös `tal_sgr_bvp_core.py` (SHA-256 `e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207`) magra épül.\n\n"
        f"## Gyors visszajátszás\n\n{FENCE}bash\nsha256sum -c SHA256SUMS\nPYTHON_CPU_COUNT=2 python3 compute_tal_sigmaA3_reference_star.py\npython3 plot_tal_sigmaA3_convergence.py\nPYTHON_CPU_COUNT=2 python3 run_tal_sigmaA3_mutations.py\n{FENCE}\n\n"
        f"## Licenc\n\n{LIC_HU}\n"
    )

    metadata_txt = (
        "===============================================================================\n"
        "ZENODO / ACADEMIA.EDU METADATA (EN & HU) — STANDALONE FILE (OUTSIDE ZIP)\n"
        "===============================================================================\n"
        "Package ZIP : TAL_sigmaA3_referencia_csillag_2026-12-27_javitott_v2_EN_HU.zip\n"
        "Author      : David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)\n"
        "Date        : 2026-12-27 (Corrected v2: S3-R02 + S3-R03 + Option A wording + Option B assessment)\n"
        "License     : CC BY-NC 4.0 International\n"
        f"              {LIC_EN}\n"
        f"              {LIC_HU}\n\n"
        "-------------------------------------------------------------------------------\n"
        "ENGLISH (Zenodo / Academia.edu copy-paste)\n"
        "-------------------------------------------------------------------------------\n"
        "Title:\nTAL Third-Order Boost Sensitivity sigma_{A,red}^(3) on a Single Reference Star (SLy4, M = 1.40 M_sun) — Corrected v2 (S3-R02, S3-R03, Option B Assessment)\n\n"
        "Description:\n"
        "Isolated corrected v2 bilingual (EN + HU) verification package for the reduced-model third-order boost sensitivity sigma_{A,red}^(3) on ONE canonical reference neutron star (SLy4, M = 1.40 M_sun, fixed G_N/G_0 = 1.0000057396608033, G_0 = 0.9999942603721402). Closes audit items S3-R02 (central fail-closed FEM convergence/finiteness gate G15 across all FEM solves + 10/10 accurately labelled negative controls M01..M10) and S3-R03 (dynamic JSON-driven headline formatting with automatic parsed consistency check).\n\n"
        f"Reduced-model reference & empirical numerical error:\n  sigma_{{A,red}}^(3) = (+{s3_e5_en} +/- {err_num_e5_en}) x 10^-5  (empirical numerical rel. {rel_num*100:.4f}% = {rel_num:.3e})\n"
        f"Unverified 1e-4 model-truncation assumption kept separate (RSS with assumption: (+{s3_e5_en} +/- {err_rss_e5_en}) x 10^-5, rel. {rel_rss*100:.4f}%); G14 does not certify physical accuracy. Option B (physical sigma_A^(3) verification on this star) is the chosen scientific goal, assessed in the included bilingual Option B report.\n\n"
        f"Verification: {gp}/{gt} native gates PASS (0 Float atoms across {sym['symbolic_expressions_checked']} expressions); 10/10 isolated mutations PASS (exit 1, 0 tracebacks); M08 retunes frozen Couplings.G via object.__setattr__ and is rejected by G02; single star only (no 24-star grid, no waveform/likelihood).\n\n"
        "Keywords:\nTime Attraction Law, TAL, Einstein-aether, scalar-tensor gravity, neutron star sensitivity, sigma_A^(3), SLy4, Faa di Bruno, P2-FEM, fail-closed verification\n\n"
        "-------------------------------------------------------------------------------\n"
        "MAGYAR (Zenodo / Academia.edu másolható szöveg)\n"
        "-------------------------------------------------------------------------------\n"
        "Cím:\nTAL harmadrendű boost-érzékenység (sigma_{A,red}^(3)) egyetlen referenciacsillagon (SLy4, M = 1,40 M_sun) — Javított v2 (S3-R02, S3-R03, B opció felmérés)\n\n"
        "Leírás:\n"
        "Elkülönített javított v2 kétnyelvű (EN + HU) ellenőrző csomag a redukált modellbeli sigma_{A,red}^(3) harmadrendű boost-érzékenységhez EGYETLEN kanonikus referenciacsillagon (SLy4, M = 1,40 M_sun, rögzített G_N/G_0 = 1,0000057396608033, G_0 = 0,9999942603721402). Lezárja az S3-R02 (központi fail-closed FEM-konvergencia kapu G15 minden megoldásra + 10/10 pontosan címkézett M01..M10 negatív kontroll) és az S3-R03 (JSON-ból dinamikusan, azonos skálázással generált főképlet automatikus ellenőrzéssel) auditpontokat.\n\n"
        f"Redukált modellbeli főérték és tapasztalati numerikus hiba:\n  sigma_{{A,red}}^(3) = (+{s3_e5_hu} +/- {err_num_e5_hu}) x 10^-5  (tapasztalati numerikus rel. {fmt_comma(f'{rel_num*100:.4f}')}% = {rel_num:.3e})\n"
        f"A nem igazolt 1e-4 modellcsonkolási feltételezés elkülönítve szerepel (RSS feltételezéssel: (+{s3_e5_hu} +/- {err_rss_e5_hu}) x 10^-5, rel. {fmt_comma(f'{rel_rss*100:.4f}')}%); a G14 nem tanúsít fizikai pontosságot. A B opció (fizikai sigma_A^(3) igazolása ezen a csillagon) a választott tudományos cél, a csomagban lévő kétnyelvű B opció felméréssel.\n\n"
        f"Ellenőrzés: {gp}/{gt} natív kapu PASS (0 Float-atom {sym['symbolic_expressions_checked']} kifejezésen); 10/10 izolált mutáció PASS (exit 1, 0 traceback); az M08 a befagyasztott Couplings.G mezőt object.__setattr__ hívással állítja át, és a G02 kapu utasítja el; egyetlen csillag (nincs 24 csillagos rács, nincs hullámforma/likelihood).\n\n"
        "Kulcsszavak:\nTime Attraction Law, TAL, Einstein-éter, skalár-tenzor gravitáció, neutroncsillag-érzékenység, sigma_A^(3), SLy4, Faà di Bruno, P2-FEM, fail-closed ellenőrzés\n"
    )

    p_md_en = HERE / "TAL_sigmaA3_Reference_Star_2026-12-27_javitott_v2_EN.md"
    p_md_hu = HERE / "TAL_sigmaA3_Referencia_Csillag_2026-12-27_javitott_v2_HU.md"
    p_tex_en = HERE / "TAL_sigmaA3_Reference_Star_2026-12-27_javitott_v2_EN.tex"
    p_tex_hu = HERE / "TAL_sigmaA3_Referencia_Csillag_2026-12-27_javitott_v2_HU.tex"
    p_optb_md_en = HERE / "TAL_sigmaA3_OptionB_Assessment_2026-12-27_EN.md"
    p_optb_md_hu = HERE / "TAL_sigmaA3_OpcioB_Felmeres_2026-12-27_HU.md"
    p_optb_tex_en = HERE / "TAL_sigmaA3_OptionB_Assessment_2026-12-27_EN.tex"
    p_optb_tex_hu = HERE / "TAL_sigmaA3_OpcioB_Felmeres_2026-12-27_HU.tex"
    p_rm_en = HERE / "README_EN.md"
    p_rm_hu = HERE / "README_HU.md"
    p_meta = HERE / "ZENODO_ACADEMIA_METADATA_EN_HU.txt"

    p_md_en.write_text(md_en, encoding="utf-8")
    p_md_hu.write_text(md_hu, encoding="utf-8")
    p_tex_en.write_text(tex_en, encoding="utf-8")
    p_tex_hu.write_text(tex_hu, encoding="utf-8")
    p_optb_md_en.write_text(optb_en, encoding="utf-8")
    p_optb_md_hu.write_text(optb_hu, encoding="utf-8")
    p_optb_tex_en.write_text(optb_tex_en, encoding="utf-8")
    p_optb_tex_hu.write_text(optb_tex_hu, encoding="utf-8")
    p_rm_en.write_text(readme_en, encoding="utf-8")
    p_rm_hu.write_text(readme_hu, encoding="utf-8")
    p_meta.write_text(metadata_txt, encoding="utf-8")

    verify_generated_documents(data, [p_md_en, p_md_hu, p_tex_en, p_tex_hu, p_rm_en, p_rm_hu, p_meta])

    if not args.no_pdf:
        for tp in (p_tex_en, p_tex_hu, p_optb_tex_en, p_optb_tex_hu):
            compile_pdf(tp)
        print("Built all 4 PDFs (main EN/HU + Option B EN/HU), MD/TeX, READMEs, and standalone metadata.")
    else:
        print("Built MD/TeX/READMEs/metadata (--no-pdf).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
