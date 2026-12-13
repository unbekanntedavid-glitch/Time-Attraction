#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Builds the EN and HU PDFs from templates/*.tex.in and outputs/ (numbers injected from
tal_open_window_more_numbers.json; only cited literature values are typed in the templates).
Author: David Szabolcsi (ORCID: 0009-0005-6300-074X). Licence: CC BY-NC 4.0 International."""
import sys as _sys
if "--check" in _sys.argv:
    import repro_check
    repro_check.run(__file__, ['tal_open_window_more_r2_EN.tex', 'tal_open_window_more_r2_EN.pdf', 'tal_open_window_more_r2_HU.tex', 'tal_open_window_more_r2_HU.pdf'])
import json, math, os, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "outputs")
N = json.load(open(os.path.join(OUT, "tal_open_window_more_numbers.json")))
LIC_HU = "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével."
LIC_EN = "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission."
DOI_B = "10.5281/zenodo.25154786"; DOI_C = "10.5281/zenodo.22983681"

def sci(x, n=3, lang="en", math_mode=True):
    if x is None:
        return "--"
    if x == 0:
        return "$0$" if math_mode else "0"
    e = int(math.floor(math.log10(abs(x)))); m = x / 10 ** e
    if round(abs(m), n) >= 10:
        m /= 10; e += 1
    ms = ("%." + str(n) + "f") % m
    if lang == "hu":
        ms = ms.replace(".", "{,}")
    s = ms if e == 0 else "%s\\times10^{%d}" % (ms, e)
    return "$" + s + "$" if math_mode else s

def dec(x, n, lang):
    s = ("%." + str(n) + "f") % x
    return s.replace(".", "{,}") if lang == "hu" else s

S = N["summary"]; caps = N["more_caps"]; V = N["verification"]
seg = S["binding_segments"]; segp = S["binding_segments_projected"]
def seg_of(name, segs):
    return [s for s in segs if s[0] == name]
pc = {p["system"]: p for p in N["pulsar_cutoffs"]}
c3min = {(round(c["one_minus_gamma"], 12), c["r_cal"]): c["min_ratio_required_over_ceiling"][0] for c in N["case6_window"]}
KEY_ROWS = ["2 um", "10 um", "alpha_Yuk = 1 edge", "100 um", "1 mm", "1 cm", "1 m", "1 km", "1000 km", "Earth radius", "Earth-Moon (LLR)",
            "1e10 m", "Mercury orbit 0.387 AU", "1 AU", "J0337 outer a", "dipole cutoff J0348+0432", "1e12 m", "dipole cutoff J1738+0333",
            "dipole cutoff J1909-3744", "1e13 m", "dipole cutoff J2222-0137", "1e14 m", "1e15 m", "1e16 m", "1e22 m"]
LAB_HU = {"2 um": "2 µm", "10 um": "10 µm", "alpha_Yuk = 1 edge": "$\\alpha_{\\rm Yuk}=1$ él", "100 um": "100 µm", "1 mm": "1 mm", "1 cm": "1 cm",
          "1 m": "1 m", "1 km": "1 km", "1000 km": "1000 km", "Earth radius": "Föld-sugár", "Earth-Moon (LLR)": "Föld--Hold (LLR)", "1e10 m": "$10^{10}$ m",
          "Mercury orbit 0.387 AU": "Merkúr-pálya 0,387 CsE", "1 AU": "1 CsE", "J0337 outer a": "J0337 külső $a$",
          "dipole cutoff J0348+0432": "dipól-levágás J0348", "1e12 m": "$10^{12}$ m", "dipole cutoff J1738+0333": "dipól-levágás J1738",
          "dipole cutoff J1909-3744": "dipól-levágás J1909", "1e13 m": "$10^{13}$ m", "dipole cutoff J2222-0137": "dipól-levágás J2222",
          "1e14 m": "$10^{14}$ m", "1e15 m": "$10^{15}$ m", "1e16 m": "$10^{16}$ m", "1e22 m": "$10^{22}$ m"}
LAB_EN = dict(LAB_HU, **{"alpha_Yuk = 1 edge": "$\\alpha_{\\rm Yuk}=1$ edge", "Earth radius": "Earth radius", "Earth-Moon (LLR)": "Earth--Moon (LLR)",
          "Mercury orbit 0.387 AU": "Mercury orbit 0.387 AU", "1 AU": "1 AU", "J0337 outer a": "J0337 outer $a$",
          "dipole cutoff J0348+0432": "dipole cutoff J0348", "dipole cutoff J1738+0333": "dipole cutoff J1738", "dipole cutoff J1909-3744": "dipole cutoff J1909",
          "dipole cutoff J2222-0137": "dipole cutoff J2222"})
BIND = {"en": {"subcm": "sub-mm", "ahn4": "AHN Fig. 4", "cassini": "Cassini", "pulsar": "6 pulsars", "none (no digitized bound)": "none"},
        "hu": {"subcm": "szub-mm", "ahn4": "AHN 4. ábra", "cassini": "Cassini", "pulsar": "6 pulzár", "none (no digitized bound)": "nincs"}}

def key_table(lang):
    rows = {r["scale"]: r for r in N["key_scales"]}
    lab = LAB_EN if lang == "en" else LAB_HU
    out = []
    for k in KEY_ROWS:
        r = rows[k]
        out.append(" & ".join([lab[k], sci(r["lambda_m"], 2, lang), sci(r["mc2_eV"], 2, lang), sci(r["alphaY_max_primary"], 3, lang),
                               sci(r["alphaYuk_max_primary"], 3, lang), BIND[lang][r["binding_primary"]], sci(r["alphaY_max_cons"], 3, lang),
                               sci(r["projected_after_more_null_s1p0"], 3, lang)]) + r" \\")
    return "\n".join(out)

def pulsar_table(lang):
    out = []
    for p in N["pulsar_cutoffs"]:
        if lang == "en":
            test = "dipole" if "dipole" in p["test"] else "static SEP (outer orbit)"
        else:
            test = "dipól" if "dipole" in p["test"] else "statikus SEP (külső pálya)"
        nm = p["system"].replace("-", "$-$")
        out.append(" & ".join([nm, test, dec(p["P_b_days"], 6, lang), sci(p["a_m"], 3, lang), sci(p["lambda_cut_m"], 4, lang),
                               sci(p["mc2_cut_eV"], 3, lang), sci(p["lambda_F50_m"], 3, lang), sci(p["lambda_F90_m"], 3, lang)]) + r" \\")
    return "\n".join(out)

CASE_NAME = {
 "en": {"1": "H-noV falsified", "2": "indecisive negative hint, no claim", "3": "null result, new bound", "4": "indecisive positive hint, no claim",
        "5a": "detection, point estimate inside standard ceiling", "5b": "detection, inside conservative ceiling only",
        "5c": "detection, point estimate ABOVE conservative ceiling, $<3\\sigma$ compatible", "6": "excess $\\geq3\\sigma$ above conservative ceiling"},
 "hu": {"1": "H-noV cáfolva", "2": "eldöntetlen negatív eltérés, nincs állítás", "3": "nulleredmény, új korlát", "4": "eldöntetlen pozitív eltérés, nincs állítás",
        "5a": "kimutatás, pontbecslés a standard plafonon belül", "5b": "kimutatás, csak a konzervatív plafonon belül",
        "5c": "kimutatás, pontbecslés a konzervatív plafon FELETT, $<3\\sigma$-n belül összeférhető", "6": "$\\geq3\\sigma$-val a konzervatív plafon feletti többlet"}}
BAND = {"1": ("$(-\\infty,-3\\sigma]$", "(", "]"), "2": ("$(-3\\sigma,-2\\sigma]$", "(", "]"), "3": ("$(-2\\sigma,2\\sigma)$", "(", ")"),
        "4": ("$[2\\sigma,3\\sigma)$", "[", ")"), "5a": ("$[3\\sigma,x_s]$", "[", "]"), "5b": ("$(x_s,x_c]$", "(", "]"),
        "5c": ("$(x_c,x_c+3\\sigma)$", "(", ")"), "6": ("$[x_c+3\\sigma,+\\infty)$", "[", ")")}
SCEN = (1.0e-6, 1.2e-6, 2.0e-6)

def _rows(case):
    return {r["sigma_gamma"]: r for r in N["more_decision_table"] if r["case"] == case}

def tnum(x, n, lang):
    t = dec(x, n, lang)
    return "$-$" + t[1:] if t.startswith("-") else t

def case_table(lang):
    out = []
    for c in ("1", "2", "3", "4", "5a", "5b", "5c", "6"):
        rr = _rows(c); cells = []
        for sg in SCEN:
            r = rr[sg]; lo, hi = r["one_minus_gamma_from"], r["one_minus_gamma_to"]
            l = "$-\\infty$" if lo is None else tnum(lo * 1e6, 3, lang)
            h = "$+\\infty$" if hi is None else tnum(hi * 1e6, 3, lang)
            cells.append("%s%s; %s%s" % (BAND[c][1], l, h, BAND[c][2]))
        out.append(" & ".join([c, CASE_NAME[lang][c], BAND[c][0]] + cells) + r" \\")
    return "\n".join(out)

def alpha_table(lang):
    out = []
    for c, kind in (("3", "null"), ("5a", "range"), ("5b", "range"), ("5c", "range"), ("6", "from")):
        rr = _rows(c); cells = []
        for sg in SCEN:
            r = rr[sg]
            if kind == "null":
                cells.append("$\\leq$ " + dec(r["alphaY_to"] * 1e5, 4, lang))
            elif kind == "range":
                cells.append("%s -- %s" % (dec(r["alphaY_from"] * 1e5, 3, lang), dec(r["alphaY_to"] * 1e5, 3, lang)))
            else:
                cells.append("$\\geq$ " + dec(r["alphaY_from"] * 1e5, 3, lang))
        out.append(" & ".join([c] + cells) + r" \\")
    return "\n".join(out)

def values(lang):
    d = {}
    d["capstd"] = sci(caps["standard"], 3, lang); d["capcons"] = sci(caps["conservative"], 3, lang); d["cass"] = sci(caps["cassini_2sigma"], 1, lang)
    d["aYstd"] = sci(caps["alphaY_standard"], 4, lang); d["aYcons"] = sci(caps["alphaY_conservative"], 4, lang)
    d["aYnoH4"] = sci(S["long_range_ceiling_noH4"], 4, lang); d["aYcas"] = sci(caps["alphaY_cassini"], 4, lang)
    d["lee"] = dec(S["lee2020_edge_um"], 2, lang)
    d["minc"] = sci(S["min_ceiling"][0], 2, lang); d["minl"] = sci(S["min_ceiling"][1], 2, lang)
    sub = seg_of("subcm", seg)[0]; ah = seg_of("ahn4", seg)[0]; pu = seg_of("pulsar", seg)[0]
    d["sub_from"] = sci(sub[1], 2, lang); d["sub_to"] = sci(sub[2], 2, lang); d["ahn_from"] = sci(ah[1], 2, lang); d["ahn_to"] = sci(ah[2], 2, lang)
    d["pul_from"] = sci(pu[1], 2, lang); d["more_from"] = sci(seg_of("more", segp)[0][1], 2, lang)
    d["dev_puls"] = sci(V["pulsar_joint_reproduces_stepA"]["max_rel_dev"], 1, lang)
    d["dev_rows"] = sci(V["pulsar_joint_rows_csv"]["max_rel_dev"], 1, lang)
    d["n_sub"] = str(V["r2_per_bound_reproduced"]["subcm"]["n"]); d["n_ahn"] = str(V["r2_per_bound_reproduced"]["ahn4"]["n"])
    d["k0dev"] = sci(V["K0_identity_numeric"]["max_rel_dev"], 1, lang)
    d["mapdev"] = sci(N["mapping"]["max_rel_dev_stepA_caps"], 1, lang)
    d["lip"] = sci(S["hnov_lambda_interplanetary_at_std_cap_m"], 2, lang); d["lsun"] = sci(S["hnov_lambda_sun_mean_at_std_cap_m"], 2, lang)
    d["learth"] = sci(S["hnov_lambda_earth_mean_at_std_cap_m"], 2, lang)
    for sg, tag in ((1.0e-6, "a"), (1.2e-6, "b"), (2.0e-6, "c")):
        x = caps["conservative"] + 3 * sg
        d["c3r" + tag] = dec(c3min[(round(x, 12), "1AU")], 2, lang); d["c3x" + tag] = sci(x, 3, lang)
    d["c3rcass"] = dec(c3min[(round(caps["cassini_2sigma"], 12), "1AU")], 2, lang)
    nl = {r["sigma_gamma"]: r for r in N["more_decision_table"] if r["case"] == "3"}
    d["n1"] = sci(nl[1.0e-6]["alphaY_to"], 4, lang); d["n2"] = sci(nl[1.2e-6]["alphaY_to"], 4, lang); d["n3"] = sci(nl[2.0e-6]["alphaY_to"], 4, lang)
    d["gain"] = dec(caps["alphaY_standard"] / nl[1.0e-6]["alphaY_to"], 1, lang)
    ex = N["case5_examples"]
    d["ex1x"] = sci(ex[1]["one_minus_gamma"], 1, lang); d["ex1a"] = sci(ex[1]["alphaY"], 4, lang); d["ex1w"] = sci(ex[1]["omegaBD"], 4, lang)
    d["sig_aY"] = sci(2 * math.pi * 1e-6, 2, lang)
    j = pc["J0337+1715"]
    d["j0337a"] = sci(j["a_m"], 3, lang, False); d["j0337half"] = sci(j["lambda_F50_m"], 3, lang, False)
    sy = {s["system"]: s for s in N["pulsar_systems"]}["J0337+1715"]
    d["j_ain"] = sci(sy["a_inner_m"], 3, lang); d["j_lin"] = sci(sy["lambda_dip_inner_m"], 3, lang); d["j_lout"] = sci(sy["lambda_dip_outer_m"], 3, lang)
    d["llr_aY"] = sci(N["llr_nordtvedt"]["alphaY_from_upper_edge"], 2, lang)
    d["tab_key"] = key_table(lang); d["tab_puls"] = pulsar_table(lang); d["tab_case"] = case_table(lang); d["tab_alpha"] = alpha_table(lang)
    d["LIC"] = LIC_EN if lang == "en" else LIC_HU
    d["DOI_B"] = DOI_B; d["DOI_C"] = DOI_C
    d["aYuk_ratio"] = dec(1 / (4 * math.pi), 10, lang)
    d["aYlin"] = sci(4 * math.pi * 1e-4, 2, lang)
    return d

def fill(tpl, d):
    for k, v in d.items():
        tpl = tpl.replace("<<" + k + ">>", v)
    if "<<" in tpl:
        i = tpl.index("<<"); raise SystemExit("unfilled key near: " + tpl[i:i + 40])
    return tpl

def build_pdf(lang):
    tpl = open(os.path.join(HERE, "templates", "tal_open_window_more_%s.tex.in" % lang.upper()), encoding="utf-8").read()
    tex = fill(tpl, values(lang))
    name = "tal_open_window_more_r2_%s" % lang.upper()
    open(os.path.join(HERE, name + ".tex"), "w", encoding="utf-8").write(tex)
    for _ in range(2):
        r = subprocess.run(["xelatex", "-interaction=nonstopmode", "-halt-on-error", name + ".tex"], cwd=HERE, capture_output=True, text=True,
                           env=dict(os.environ, SOURCE_DATE_EPOCH="1797120000", FORCE_SOURCE_DATE="1"))
        if r.returncode != 0:
            print(r.stdout[-3000:]); raise SystemExit("xelatex failed for " + lang)
    log = open(os.path.join(HERE, name + ".log"), encoding="latin-1").read()
    miss = log.count("Missing character"); over = log.count("Overfull \\hbox")
    for ext in (".aux", ".log", ".out"):
        p = os.path.join(HERE, name + ext)
        if os.path.exists(p):
            os.remove(p)
    return miss, over

if __name__ == "__main__":
    print("EN missing chars / overfull boxes:", build_pdf("en"))
    print("HU missing chars / overfull boxes:", build_pdf("hu"))
