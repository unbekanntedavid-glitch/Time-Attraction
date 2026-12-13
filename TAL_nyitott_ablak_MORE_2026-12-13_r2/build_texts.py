#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Writes README.md, ZENODO_ACADEMIA_METADATA_EN_HU.txt, LICENSE_NOTICE.txt and inputs/INPUT_SOURCES.txt from the numbers JSON.
Author: David Szabolcsi (ORCID: 0009-0005-6300-074X). Licence: CC BY-NC 4.0 International."""
import sys as _sys
if "--check" in _sys.argv:
    import repro_check
    repro_check.run(__file__, ['README.md', 'ZENODO_ACADEMIA_METADATA_EN_HU.txt', 'LICENSE_NOTICE.txt', 'inputs/INPUT_SOURCES.txt'])
import hashlib, json, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
N = json.load(open(os.path.join(HERE, "outputs", "tal_open_window_more_numbers.json")))
LIC_HU = "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével."
LIC_EN = "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission."
ZIPNAME = "TAL_nyitott_ablak_MORE_2026-12-13_r2_EN_HU.zip"
BT = chr(96)

def f(x, n=3, hu=False):
    e = int(math.floor(math.log10(abs(x)))); m = x / 10 ** e
    if round(abs(m), n) >= 10:
        m /= 10; e += 1
    s = ("%." + str(n) + "f") % m
    if hu:
        s = s.replace(".", ",")
    return s if e == 0 else "%s·10^%d" % (s, e)

S = N["summary"]; caps = N["more_caps"]; V = N["verification"]
seg = {s[0]: s for s in S["binding_segments"]}; segp = {s[0]: s for s in S["binding_segments_projected"]}
nl = {r["sigma_gamma"]: r["alphaY_to"] for r in N["more_decision_table"] if r["case"] == "3"}
c3 = sorted(c["min_ratio_required_over_ceiling"][0] for c in N["case6_window"])
pc = N["pulsar_cutoffs"]

def puls_lines(hu):
    out = []
    for p in pc:
        kind = ("dipól" if "dipole" in p["test"] else "statikus SEP, külső a") if hu else ("dipole" if "dipole" in p["test"] else "static SEP, outer a")
        out.append("  - %s (%s): %s m" % (p["system"], kind, f(p["lambda_cut_m"], 4, hu)))
    return "\n".join(out)

def key_lines(hu):
    want = [("10 um", "10 µm"), ("1 mm", "1 mm"), ("1 m", "1 m"), ("1 km", "1 km"), ("Earth-Moon (LLR)", "Föld–Hold (LLR)" if hu else "Earth–Moon (LLR)"),
            ("1 AU", "1 CsE" if hu else "1 AU"), ("dipole cutoff J2222-0137", "J2222 dipól-levágás" if hu else "J2222 dipole cutoff"), ("1e15 m", "10^15 m"), ("1e22 m", "10^22 m")]
    rows = {r["scale"]: r for r in N["key_scales"]}
    names = {"subcm": "szub-mm" if hu else "sub-mm", "ahn4": "AHN 2003 4. ábra" if hu else "AHN 2003 Fig. 4", "pulsar": "6 pulzár" if hu else "6 pulsars"}
    out = []
    for k, lab in want:
        r = rows[k]
        out.append("  - %s (λ = %s m): α_Y,max = %s (%s)" % (lab, f(r["lambda_m"], 2, hu), f(r["alphaY_max_primary"], 3, hu), names[r["binding_primary"]]))
    return "\n".join(out)

def vals(hu):
    return dict(sub_a=f(seg["subcm"][1], 2, hu), sub_b=f(seg["subcm"][2], 2, hu), ahn_a=f(seg["ahn4"][1], 2, hu), ahn_b=f(seg["ahn4"][2], 2, hu),
             minc=f(S["min_ceiling"][0], 2, hu), minl=f(S["min_ceiling"][1], 2, hu), pul_a=f(seg["pulsar"][1], 2, hu),
             aYstd=f(caps["alphaY_standard"], 4, hu), aYcons=f(caps["alphaY_conservative"], 4, hu), aYnoH4=f(S["long_range_ceiling_noH4"], 4, hu),
             lip=f(S["hnov_lambda_interplanetary_at_std_cap_m"], 2, hu), n1=f(nl[1.0e-6], 4, hu), n2=f(nl[1.2e-6], 4, hu), n3=f(nl[2.0e-6], 4, hu),
             more_a=f(segp["more"][1], 2, hu), capcons=f(caps["conservative"], 3, hu), capstd=f(caps["standard"], 3, hu),
             c3min=(("%.2f" % c3[0]).replace(".", ",") if hu else "%.2f" % c3[0]), dev_p=f(V["pulsar_joint_reproduces_stepA"]["max_rel_dev"], 1, hu),
             lee=(("%.2f" % S["lee2020_edge_um"]).replace(".", ",") if hu else "%.2f" % S["lee2020_edge_um"]), k0=f(V["K0_identity_numeric"]["max_rel_dev"], 1, hu))

README = open(os.path.join(HERE, "templates", "README.md.in"), encoding="utf-8").read().replace("@@", BT)
META = open(os.path.join(HERE, "templates", "ZENODO_ACADEMIA_METADATA_EN_HU.txt.in"), encoding="utf-8").read()
d = {"LIC_EN": LIC_EN, "LIC_HU": LIC_HU, "ZIP": ZIPNAME, "keys_en": key_lines(False), "keys_hu": key_lines(True), "puls_en": puls_lines(False), "puls_hu": puls_lines(True)}
d.update(vals(False)); d.update({k + "_hu": v for k, v in vals(True).items()})
open(os.path.join(HERE, "README.md"), "w", encoding="utf-8").write(README.format(**d))
open(os.path.join(HERE, "ZENODO_ACADEMIA_METADATA_EN_HU.txt"), "w", encoding="utf-8").write(META.format(**d))
open(os.path.join(HERE, "LICENSE_NOTICE.txt"), "w", encoding="utf-8").write(LIC_EN + "\n" + LIC_HU + "\nhttps://creativecommons.org/licenses/by-nc/4.0/\n")
SRC = [
 ("stepA_pulsar_bounds_summary.csv", "tal_pulsar_sensitivity_2026-12-13/pulsar_bounds_summary.csv", "copied unchanged; matches the Step A SHA256SUMS"),
 ("stepA_tal_pulsar_numbers.json", "tal_pulsar_sensitivity_2026-12-13/tal_pulsar_numbers.json", "copied unchanged; matches the Step A SHA256SUMS"),
 ("stepB_r2_bepicolombo_prereg_r2_numbers.json", "tal_bepicolombo_prereg_2026-12-13_r2/bepicolombo_prereg_r2_numbers.json", "copied unchanged; matches the Step B r2 SHA256SUMS"),
 ("cassini_gamma_input.json", "h_nov_yukawa_curves_2026-12-12/inputs/r2_package/cassini_gamma_input.json", "copied unchanged; matches the r2 SHA256SUMS"),
 ("r2_map_summary.json", "h_nov_yukawa_curves_2026-12-12/inputs/r2_package/map_r3/map_summary.json", "copied unchanged; matches the r2 SHA256SUMS (reproduction check)"),
 ("AHN2003_fig4__fill_polygons.csv", "tal_branch_clock_accel_test_r4.zip (SHA-256 6ba806210d557189fc77777a29d3e9964b0b75f81fd185230a62eedfc0daa105), member tal_branch_clock_accel_test/inputs/bounds/AHN2003_fig4__fill_polygons.csv", "extracted byte for byte"),
 ("setup_declared.json", "tal_branch_clock_accel_test_r4.zip, member tal_branch_clock_accel_test/inputs/setup_declared.json", "extracted byte for byte"),
 ("subcm_envelopes.npz", "subcm_yukawa_window_zenodo_r4.zip (SHA-256 e3f027587b7462900d607d858315668bc65346eada7489f34f3a06d31096ae46), member subcm_yukawa_window/outputs/envelopes.npz", "extracted byte for byte"),
]
lines = ["Input files (copied 2026-12-13; sources read-only; the r4 zips are in h_nov_yukawa_curves_2026-12-12/inputs/r4_zips/)", ""]
for n, src, note in SRC:
    h = hashlib.sha256(open(os.path.join(HERE, "inputs", n), "rb").read()).hexdigest()
    lines.append("%s  %s\n    <- %s\n    (%s)" % (h, n, src, note))
open(os.path.join(HERE, "inputs", "INPUT_SOURCES.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("README.md, ZENODO_ACADEMIA_METADATA_EN_HU.txt, LICENSE_NOTICE.txt, inputs/INPUT_SOURCES.txt written")
