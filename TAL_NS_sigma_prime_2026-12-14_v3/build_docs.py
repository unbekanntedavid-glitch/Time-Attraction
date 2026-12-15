#!/usr/bin/env python3
# Builds tal_ns_sigma_prime_EN.tex / _HU.tex from sigma_prime_results.json and the CSV tables and compiles both PDFs
# (pdflatex, fixed timestamps). Every number in the text is read from these files.
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
# Usage: python3 build_docs.py            (writes .tex and .pdf)
#        python3 build_docs.py --check    (rebuilds in a temporary folder and compares the .tex and .pdf bytes)
import csv, hashlib, json, math, os, re, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
EPOCH = "1765670400"
OUTS = ["tal_ns_sigma_prime_v3_EN.tex", "tal_ns_sigma_prime_v3_HU.tex", "tal_ns_sigma_prime_v3_EN.pdf", "tal_ns_sigma_prime_v3_HU.pdf"]
import v3_docs as V3
LIC = {"EN": "\u00a9 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) \u00b7 License: CC BY-NC 4.0 International \u2014 Commercial use only with the author's permission.",
       "HU": "\u00a9 2026 Szabolcsi D\u00e1vid (ORCID: 0009-0005-6300-074X) \u00b7 Licenc: CC BY-NC 4.0 International \u2014 Kereskedelmi hasznos\u00edt\u00e1s kiz\u00e1r\u00f3lag a szerz\u0151 enged\u00e9ly\u00e9vel."}
ST = {"EN": dict(passed="pass", fail="fail", parameter="parameter", open="open", indicator="indicator"), "HU": dict(passed="megfelel", fail="bukik", parameter="param\u00e9ter", open="nyitott", indicator="jelz\u0151")}

def load():
    N = json.load(open(os.path.join(HERE, "sigma_prime_results.json"), encoding="utf-8"))
    T = list(csv.DictReader(open(os.path.join(HERE, "test_table_updated.csv"), encoding="utf-8")))
    D3 = V3.data(); T = V3.update_tests(T, D3)      # version 3 statuses (test_table_v3.csv is written by build_texts.py)
    N["_v3"] = D3
    return N, T

def sci(x, nd=3, hu=False):
    x = float(x)
    if x != x:
        return "--"
    if x == 0:
        return "0"
    mant, ex = ("%.*e" % (nd - 1, x)).split("e")
    if hu:
        mant = mant.replace(".", "{,}")
    if int(ex) == 0:
        return r"\ensuremath{%s}" % mant
    return r"\ensuremath{%s\times10^{%d}}" % (mant, int(ex))

def fx(x, nd=3, hu=False):
    s = "%.*f" % (nd, float(x))
    return s.replace(".", "{,}") if hu else s

def esc(t):
    rep = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
           "~": r"\textasciitilde{}", "^": r"\textasciicircum{}", "|": r"\textbar{}", "<": r"\textless{}", ">": r"\textgreater{}"}
    return "".join(rep.get(c, c) for c in t)

def stat(s, lang):
    return ST[lang]["passed" if s == "pass" else s]

def V(N, T, hu):
    S = lambda x, nd=3: sci(x, nd, hu); F = lambda x, nd=3: fx(x, nd, hu)
    lang = "HU" if hu else "EN"; v = {}
    rows = N["rows"]; r14 = [r for r in rows if r["eos"] == "SLy" and r["M_sun"] == 1.4][0]
    v["NASS"] = str(N["n_sympy_assertions"]); v["NCORE"] = str(len(N["symbolic_core"])); v["NWEAK"] = str(len(N["symbolic_weak"]))
    v["R14"] = F(r14["R_km"], 3); v["C14V"] = F(r14["C"], 4)
    v["S14A"] = S(r14["sigma_ae"], 4); v["SP14A"] = S(r14["sigma_prime_ae"], 4); v["S14"] = S(r14["sigma_cpl"], 4); v["SP14"] = S(r14["sigma_prime_cpl"], 4)
    v["SPLO"] = S(min(r["sigma_prime_cpl"] for r in rows)); v["SPHI"] = S(max(r["sigma_prime_cpl"] for r in rows))
    v["SPALO"] = S(min(r["sigma_prime_ae"] for r in rows)); v["SPAHI"] = S(max(r["sigma_prime_ae"] for r in rows))
    v["SLO"] = S(min(r["sigma_cpl"] for r in rows)); v["SHI"] = S(max(r["sigma_cpl"] for r in rows))
    v["CLO"] = F(min(r["C"] for r in rows), 3); v["CHI"] = F(max(r["C"] for r in rows), 3); v["NSTARS"] = str(len(rows))
    v["RICH"] = S(max(r["rich_rel_max"] for r in rows), 2)
    v["SPRATIO"] = F(min(r["sigma_prime_cpl"] / r["sigma_prime_wf"] for r in rows), 2) + "--" + F(max(r["sigma_prime_cpl"] / r["sigma_prime_wf"] for r in rows), 2)
    M = N["methods"]
    v["MDIFF"] = S(max(m["max_rel_diff_sigma_prime"] for m in M), 2)
    v["MDIFFA"] = S(max(m["max_rel_diff_sigma_prime"] for m in M if m["kT"] == 0), 2); v["MDIFFC"] = S(max(m["max_rel_diff_sigma_prime"] for m in M if m["kT"] == 1), 2)
    v["MSIG"] = S(max(max(abs(m["fd_sigma"] / m["shoot_sigma"] - 1), abs(m.get("bvp_sigma", m["shoot_sigma"]) / m["shoot_sigma"] - 1)) for m in M), 2)
    v["CONV"] = S(N["convergence_max_rel_dev_sigma_prime_excl_rout1e4"], 2)
    VA = N["validation"]
    v["APMAX"] = S(max(abs(VA[k]["ap_rel_dev"]) for k in VA), 2); v["AMAX"] = S(max(abs(VA[k]["a_rel_dev"]) for k in VA), 2)
    v["BMAX"] = S(max(abs(VA[k]["b_rel_dev"]) for k in VA), 2); v["BRES"] = S(max(VA[k]["b_residual_max"] for k in VA), 2)
    v["LOGREL"] = S(max(abs(VA[k]["log_fit_coeff"] / VA[k]["b_fit"]) for k in VA), 2)
    v["LOGV1"] = S(VA["V1"]["log_fit_coeff"], 2); v["BV1"] = S(VA["V1"]["b_fit"], 5); v["BG1"] = S(VA["V1"]["b_gupta"], 5)
    v["TALR"] = F(VA["V1"]["tal_ratio_extrapolated_C0"], 4); v["TALQ0"] = F(VA["V1"]["tal_ratio_extrapolated_C0"], 4); v["TALQ"] = F(VA["V1"]["tal_sigma_prime_over_sigma_extrapolated_C0"], 4)
    v["TALDEV"] = S(VA["V1"]["tal_max_rel_dev"], 2)
    tl = VA["V1"]["tal"]; d1 = 1 - tl[0]["dsigma"] / tl[0]["analytic"]; d2 = 1 - tl[1]["dsigma"] / tl[1]["analytic"]
    v["TALD1"] = F(100 * d1, 2); v["TALD2"] = F(100 * d2, 2); v["TALRAT"] = F(d2 / d1, 2)
    v["RLIN"] = F(tl[1]["C"] / tl[0]["C"], 2); v["RLOG"] = F(tl[1]["C"] * math.log(tl[1]["C"]) / (tl[0]["C"] * math.log(tl[0]["C"])), 2)
    cr = {k: VA[k]["c_rel_dev"] for k in VA}
    v["C3BEST"] = ", ".join("%s: %s" % (k, S(cr[k]["a1sq_plus"], 2)) for k in VA)
    A2 = N["alpha2hat"]; TU = N["alpha2hat_tuning"]; SR = N["alpha2hat_spin_route"]
    v["A2SLY"] = S(A2["SLy_1p4"]["alpha2hat"]); v["A2LO"] = S(A2["range"][0]); v["A2HI"] = S(A2["range"][1])
    v["A2MIN"] = S(min(abs(A2["range"][0]), abs(A2["range"][1])), 3)
    v["A2FAC"] = F(A2["min_factor_over_spin_bound"], 0); v["A2ORB"] = S(A2["max_factor_over_orbital_bound"], 2)
    v["A2ALO"] = S(A2["range_ae"][0]); v["A2AHI"] = S(A2["range_ae"][1]); v["SPTOL"] = S(A2["sigma_prime_tolerance"], 3)
    v["EPART"] = S(A2["SLy_1p4"]["E_part"], 2)
    v["C14MAXA"] = S(TU["c14_max_aether_only"], 2); v["KMAXA"] = S(TU["k_max_aether_only"], 2)
    v["XMAXT"] = S(TU["x_max_TAL_increment"], 2); v["AYMAXT"] = S(4 * math.pi * TU["x_max_TAL_increment"], 2)
    v["TINCLO"] = S(TU["TAL_increment_min"], 2); v["TINCHI"] = S(TU["TAL_increment_max"], 2)
    v["KSLO"] = F(TU["k_star_range"][0], 3); v["KSHI"] = F(TU["k_star_range"][1], 3); v["KSPR"] = F(100 * TU["k_star_spread_rel"], 0)
    v["KBEST"] = F(TU["best_k_with_TAL"], 3); v["A2BEST"] = S(TU["best_worst_alpha2hat_with_TAL"], 2); v["A2BESTF"] = F(TU["best_worst_alpha2hat_with_TAL"] / 1.6e-9, 0)
    v["KLO"] = S(TU["k_grid"][0], 1); v["KHI"] = F(TU["k_grid"][1], 0)
    v["SPINLO"] = F(SR["factor_over_bound"][0], 0); v["SPINHI"] = F(SR["factor_over_bound"][1], 0)
    v["SPA2LO"] = S(SR["alpha2hat_spin_range"][0]); v["SPA2HI"] = S(SR["alpha2hat_spin_range"][1])
    v["FLO"] = F(SR["F_range"][0], 3); v["FHI"] = F(SR["F_range"][1], 3); v["ETAMAX"] = S(SR["eta_max_line_L"], 4); v["ETAR"] = F(SR["eta_over_eta_max"], 0)
    v["XBEN"] = F(SR["x"], 5)
    RG = json.load(open(os.path.join(HERE, "region_scan.json")))
    v["RC14"] = S(RG["c14_max_route1_aether_only_linear"], 2); v["RSLO"] = F(RG["alpha2hat_ae_over_c14_range"][0], 2); v["RSHI"] = F(RG["alpha2hat_ae_over_c14_range"][1], 2)
    v["RCPL"] = S(RG["min_worst_alpha2hat_cpl_resolved"], 2); v["RNP"] = str(RG["n_points"]); v["RNS"] = str(RG["n_speed_ok"]); v["RNR"] = str(RG["n_coupled_resolved"])
    v["RETAS"] = S(RG["route2_eta_max_region_S"], 4)
    def _v2():
        GD = os.path.join(HERE, "gaps_2026-12-14")
        gj = lambda f: json.load(open(os.path.join(GD, f), encoding="utf-8"))
        BC = gj("bench_compare.json"); R2 = gj("route2_tal_results.json"); STB = gj("stab_results.json"); C3R = gj("c3_reading_results.json"); BR = gj("bench_results.json")
        CP = []
        for f in sorted(os.listdir(GD)):
            if f.startswith("cpl_c2_") and f.endswith(".json"):
                CP += gj(f)
        stable = [c for c in CP if all(c[k] == 0 for k in c if k.startswith("morse_cpl_"))]
        v["CPLMIN"] = S(min(c["worst_a2hat_cpl"] for c in stable), 3); v["CPLAMP"] = S(max(c["worst_a2hat_cpl"] for c in stable), 2)
        v["NCPL"] = str(len(CP)); v["NCPLST"] = str(len(stable))
        unres = [q for q in STB["old_points"] if q["speed_ok"] and not q["coupled_resolved_old"]]
        v["MORSEMAX"] = str(max(max(q["morse_cpl"]) for q in unres))
        agree = sum(1 for q in STB["old_points"] if q["speed_ok"] and (bool(q["coupled_resolved_old"]) == (max(q["morse_cpl"]) == 0)))
        v["MORSEAGREE"] = "%d/%d" % (agree, sum(1 for q in STB["old_points"] if q["speed_ok"]))
        v["JACOBI"] = ", ".join("%d/%d" % (j["jacobi_cpl"], j["morse_cpl"]) for j in STB["jacobi"])
        cr = [c for c in STB["crit"] if abs(c["c14"] - 1e-9) < 1e-15 and abs(c["c1"] - 5e-6) < 1e-12 and c["c2_crit"] == c["c2_crit"]]
        v["CRITTAB"] = ", ".join("%s %s: %s" % (c["eos"], F(c["M"], 1), S(c["c2_crit"], 3)) for c in cr)
        v["CRITMAX"] = S(max(c["c2_crit"] for c in cr), 3)
        v["KTNEW"] = F(BC["new"]["kTstar_min_5stars"], 2); v["KTOLD"] = F(BC["old"]["kTstar_min_5stars"], 2)
        xb = TU["x_max_TAL_increment"] * TU["TAL_increment_max"] / 1.6e-9
        incn = max(abs(r["a2hat_cpl"] - r["a2hat_ae"]) for r in BR["rows"])
        v["XMAXR1"] = S(xb * 1.6e-9 / incn, 2); v["AYMAXR1"] = S(4 * math.pi * xb * 1.6e-9 / incn, 2)
        r1c = BC["new"]["route1_cpl_range"]; r1a = BC["new"]["route1_ae_range"]
        v["R1NEWLO"] = F(min(abs(r1c[0]), abs(r1c[1])) / 1.6e-9, 0); v["R1NEWHI"] = F(max(abs(r1c[0]), abs(r1c[1])) / 1.6e-9, 0)
        v["R1CNLO"] = S(r1c[0], 3); v["R1CNHI"] = S(r1c[1], 3); v["R1ANLO"] = S(r1a[0], 3); v["R1ANHI"] = S(r1a[1], 3)
        v["R1AMARG"] = F(1.6e-9 / max(abs(r1a[0]), abs(r1a[1])), 2)
        v["R2AENEW"] = S(BC["new"]["route2_aether_alpha2hat_max"], 3); v["R2AENEWF"] = F(BC["new"]["route2_aether_over_bound"], 3)
        v["A2MAXNEW"] = S(BC["new"]["alpha2_max_any_c2"], 3)
        rv = C3R["numerical"]
        v["C3V2"] = F(100 * rv["V2"]["rel_dev"]["4a1^2_plus"], 2) + r"\,\%"; v["C3V1"] = F(100 * rv["V1"]["rel_dev"]["4a1^2_plus"], 1) + r"\,\%"
        v["C3V2S"] = F(100 * rv["V2"]["fit_spread"] / rv["V2"]["fit_median"], 1) + r"\,\%"; v["C3V1S"] = F(100 * rv["V1"]["fit_spread"] / rv["V1"]["fit_median"], 1) + r"\,\%"
        v["C3V4S"] = F(100 * rv["V4"]["fit_spread"] / rv["V4"]["fit_median"], 0) + r"\,\%"
        v["C3VSQ"] = F(100 * rv["V2"]["rel_dev"]["eq80_(4a1)^2_plus"], 0) + r"\,\%"; v["C3VMI"] = "+" + F(100 * rv["V1"]["rel_dev"]["4a1^2_minus"], 0) + r"\,\%"
        sm = R2["summary"]
        v["R2LO"] = F(sm["min_over_bound"], 0); v["R2HI"] = F(sm["max_over_bound"], 0)
        v["R2OLDLO"] = S(sm["range_alpha2hat_kin"]["old"][0], 3); v["R2OLDHI"] = S(sm["range_alpha2hat_kin"]["old"][1], 3)
        v["R2NEWLO"] = S(sm["range_alpha2hat_kin"]["new"][0], 3); v["R2NEWHI"] = S(sm["range_alpha2hat_kin"]["new"][1], 3)
        v["IBR"] = F(100 * sm["max_rel_BR16"], 1) + r"\,\%"; v["ILS"] = F(100 * sm["max_rel_LS05"], 1) + r"\,\%"; v["M12"] = S(sm["max_rel_m1_m2"], 2)
        wf = sorted(R2["weak_field"], key=lambda w: w["C"])
        v["WF1"] = F(wf[0]["ratio"], 4)
        import numpy as _np
        cfit = _np.polyfit([w["C"] for w in wf[:3]], [w["ratio"] for w in wf[:3]], 2)
        v["WF0"] = F(cfit[-1], 4); v["WFTAB"] = ", ".join("%s (%s)" % (F(w["ratio"], 5), F(w["C"], 3)) for w in wf)
        v["NR2"] = str(len(R2["rows"]))
        # Route 2 table
        tr = []
        keyrows = sorted({(r["eos"], r["M"]) for r in R2["rows"]}, key=lambda k: (["SLy", "APR4", "T1", "T2", "MPA1", "H4"].index(k[0]) if k[0] in ["SLy", "APR4", "T1", "T2", "MPA1", "H4"] else 9, k[1]))
        for e, m in keyrows:
            g = {(r["bench"], r["mode"]): r for r in R2["rows"] if r["eos"] == e and r["M"] == m}
            r0 = g[("new", "static")]
            tr.append("%s & %s & %s & %s & %s & %s & %s & %s \\\\" % (e, F(m, 1), F(r0["C"], 4), F(r0["Ibar"], 2),
                      S(g[("old", "static")]["alpha2hat"], 3), S(g[("old", "zamo")]["alpha2hat"], 3), S(g[("new", "static")]["alpha2hat"], 3), S(g[("new", "zamo")]["alpha2hat"], 3)))
        v["TAB_R2"] = "\n".join(tr)
        # benchmark table
        O, Nw, B = BC["old"], BC["new"], BC["bounds"]
        ok = (r"\textbf{megfelel}" if hu else r"\textbf{pass}"); bad = (r"\textbf{bukik}" if hu else r"\textbf{fail}"); par = ("paraméter" if hu else "parameter")
        unb = ("korlátlan" if hu else "unbounded"); na = "--"
        def st(c): return ok if c else bad
        def dc(x): return unb if x == float("inf") else S(x, 4)
        a1r = lambda d, k: "%s..%s" % (S(d[k][0], 3), S(d[k][1], 3))
        rows = [
            ("$c_1$", "$c_1$", S(O["c1"], 4), S(Nw["c1"], 4), par, par),
            ("$c_2$", "$c_2$", S(O["c2"], 7), S(Nw["c2"], 4), par, par),
            ("$c_3$", "$c_3$", S(O["c3"], 11), S(Nw["c3"], 4), par, par),
            ("$c_4$", "$c_4$", S(O["c4"], 4), S(Nw["c4"], 5), par, par),
            ("$c_{14}$", "$c_{14}$", S(O["c14"], 3), S(Nw["c14"], 3), st(O["c14"] <= B["c14_oost"] and O["c14"] <= O["c1"]), st(Nw["c14"] <= B["c14_oost"] and Nw["c14"] <= Nw["c1"])),
            ("$c_{13}$", "$c_{13}$", S(O["c13"], 2), S(Nw["c13"], 2), st(abs(O["c13"]) <= B["c13"]), st(abs(Nw["c13"]) <= B["c13"])),
            ("$c_{123}$", "$c_{123}$", S(O["c123"], 7), S(Nw["c123"], 4), par, par),
            (r"$\alpha_1$ (aether)", r"$\alpha_1$ (éter)", S(O["alpha1"], 4), S(Nw["alpha1"], 4), par, par),
            (r"$\alpha_2$ (aether), $|\alpha_2|<4\times10^{-7}$", r"$\alpha_2$ (éter), $|\alpha_2|<4\times10^{-7}$", S(O["alpha2"], 5), S(Nw["alpha2"], 5), st(abs(O["alpha2"]) < B["alpha2_weak_A_from_micro"]), st(abs(Nw["alpha2"]) < B["alpha2_weak_A_from_micro"])),
            (r"weak-field $\alpha_1$ (TAL + aether), $|\alpha_1|<10^{-4}$", r"gyenge tér $\alpha_1$ (TAL + éter), $|\alpha_1|<10^{-4}$", S(O["alpha1_weak_total"], 5), S(Nw["alpha1_weak_total"], 5), st(abs(O["alpha1_weak_total"]) < 1e-4), st(abs(Nw["alpha1_weak_total"]) < 1e-4)),
            (r"speed$^2$ spin-0", r"sebesség$^2$ spin-0", F(O["speed2_spin0"], 5), F(Nw["speed2_spin0"], 2), st(O["speed2_spin0"] >= 1), st(Nw["speed2_spin0"] >= 1)),
            (r"speed$^2$ spin-1", r"sebesség$^2$ spin-1", F(O["speed2_spin1"], 2), F(Nw["speed2_spin1"], 0), st(O["speed2_spin1"] >= 1), st(Nw["speed2_spin1"] >= 1)),
            (r"speed$^2$ spin-2", r"sebesség$^2$ spin-2", F(O["speed2_spin2"], 0), F(Nw["speed2_spin2"], 0), st(O["speed2_spin2"] >= 1 - 1e-12), st(Nw["speed2_spin2"] >= 1 - 1e-12)),
            ("energy spin-0", "energia spin-0", S(O["energy_spin0"], 3), S(Nw["energy_spin0"], 3), st(O["energy_spin0"] > 0), st(Nw["energy_spin0"] > 0)),
            ("energy spin-1", "energia spin-1", S(O["energy_spin1"], 3), S(Nw["energy_spin1"], 3), st(O["energy_spin1"] > 0), st(Nw["energy_spin1"] > 0)),
            (r"tilt stability $c_1\ge3.544\times10^{-6}$", r"dőlés-stabilitás $c_1\ge3{,}544\times10^{-6}$", S(O["c1"], 3), S(Nw["c1"], 3), st(O["c1"] >= B["c_tilt_min"]), st(Nw["c1"] >= B["c_tilt_min"])),
            (r"$G_N/G$", r"$G_N/G$", F(O["GN_over_G"], 9), F(Nw["GN_over_G"], 11), par, par),
            (r"$G_{\rm c}/G_N-1$ (BBN, $|\cdot|<1/8$)", r"$G_{\rm c}/G_N-1$ (BBN, $|\cdot|<1/8$)", S(O["Gcosmo_over_GN"] - 1, 4), S(Nw["Gcosmo_over_GN"] - 1, 4), st(abs(O["Gcosmo_over_GN"] - 1) < 0.125), st(abs(Nw["Gcosmo_over_GN"] - 1) < 0.125)),
            (r"$\Lambda_{ae}$ [GeV]", r"$\Lambda_{ae}$ [GeV]", S(O["Lambda_ae_GeV"], 3), S(Nw["Lambda_ae_GeV"], 3), par, par),
            (r"$\beta$ (graviton loop)", r"$\beta$ (gravitonhurok)", S(O["beta"], 3), S(Nw["beta"], 3), st(O["beta"] < B["beta_max"]), st(Nw["beta"] < B["beta_max"])),
            (r"$c_2$ for luminal spin-0", r"$c_2$ fénysebességű spin-0-hoz", S(O["c2_spin0_luminal"], 7), S(Nw["c2_spin0_luminal"], 4), par, par),
            (r"$\mathrm{d}c_2$", r"$\mathrm{d}c_2$", S(O["dc2"], 3), S(Nw["dc2"], 5), par, par),
            (r"$\mathrm{d}c_2$ max ($\hat\alpha_2$ / Oost / weak)", r"$\mathrm{d}c_2$ max ($\hat\alpha_2$ / Oost / gyenge)", "%s / %s / %s" % (dc(O["dc2_max_alpha2hat"]), dc(O["dc2_max_alpha2_oost"]), dc(O["dc2_max_alpha2_weak"])), unb, par, par),
            (r"relative $\mathrm{d}c_2$ window", r"relatív $\mathrm{d}c_2$ ablak", S(O["dc2_rel_window_alpha2hat"], 3), unb, par, par),
            (r"$\max|\alpha_2|$ over any $c_2$", r"$\max|\alpha_2|$ bármely $c_2$-re", S(O["alpha2_max_any_c2"], 3), S(Nw["alpha2_max_any_c2"], 3), par, par),
            (r"$k_T^*$ (min, 5 stars), $>1$", r"$k_T^*$ (min, 5 csillag), $>1$", F(O["kTstar_min_5stars"], 3), F(Nw["kTstar_min_5stars"], 3), st(O["kTstar_min_5stars"] > 1), st(Nw["kTstar_min_5stars"] > 1)),
            (r"$c_{123}/c_{123}^*$ (SLy 2.0)", r"$c_{123}/c_{123}^*$ (SLy 2,0)", F(O["c123_over_crit_SLy2"], 2), F(Nw["c123_over_crit_SLy2"], 2), st(O["c123_over_crit_SLy2"] > 1), st(Nw["c123_over_crit_SLy2"] > 1)),
            (r"$\hat\alpha_1$ J1738+0333", r"$\hat\alpha_1$ J1738+0333", a1r(O, "alpha1hat_J1738_range"), a1r(Nw, "alpha1hat_J1738_range"), st(O["alpha1hat_J1738_pass"]), st(Nw["alpha1hat_J1738_pass"])),
            (r"$\hat\alpha_1$ J1909$-$3744", r"$\hat\alpha_1$ J1909$-$3744", a1r(O, "alpha1hat_J1909_range"), a1r(Nw, "alpha1hat_J1909_range"), st(O["alpha1hat_J1909_pass"]), st(Nw["alpha1hat_J1909_pass"])),
            (r"$\hat\alpha_2$ Route 1, aether only", r"$\hat\alpha_2$ 1. út, csak éter", a1r(O, "route1_ae_range"), a1r(Nw, "route1_ae_range"), st(max(map(abs, O["route1_ae_range"])) < 1.6e-9), st(max(map(abs, Nw["route1_ae_range"])) < 1.6e-9)),
            (r"$\hat\alpha_2$ Route 1, with TAL", r"$\hat\alpha_2$ 1. út, TAL-lal", a1r(O, "route1_cpl_range"), a1r(Nw, "route1_cpl_range"), st(max(map(abs, O["route1_cpl_range"])) < 1.6e-9), st(max(map(abs, Nw["route1_cpl_range"])) < 1.6e-9)),
            (r"$\hat\alpha_2^{\rm spin}$ Route 2, aether part (Foutch)", r"$\hat\alpha_2^{\rm spin}$ 2. út, éter-rész (Foutch)", S(O["route2_aether_alpha2hat_max"], 3), S(Nw["route2_aether_alpha2hat_max"], 3), st(O["route2_aether_alpha2hat_max"] < 1.6e-9), st(Nw["route2_aether_alpha2hat_max"] < 1.6e-9)),
            (r"$\hat\alpha_2^{\rm spin}$ Route 2, TAL kinematic term", r"$\hat\alpha_2^{\rm spin}$ 2. út, TAL kinematikai tag", a1r(O, "route2_TAL_kin_range"), a1r(Nw, "route2_TAL_kin_range"), ("nyitott" if hu else "open"), ("nyitott" if hu else "open")),
            (r"orbital $\hat\alpha_2$ / $1.8\times10^{-4}$ (max)", r"pálya $\hat\alpha_2$ / $1{,}8\times10^{-4}$ (max)", F(O["orbital_max_factor"], 4), F(Nw["orbital_max_factor"], 4), st(O["orbital_max_factor"] < 1), st(Nw["orbital_max_factor"] < 1)),
        ]
        v["TAB_BENCH"] = "\n".join("%s & %s & %s & %s & %s \\\\" % ((r[1] if hu else r[0]), r[2], r[3], r[4], r[5]) for r in rows)
    _v2()
    E = N["eft"]
    v["LAE"] = S(E["Lambda_ae"]); v["MAL"] = S(E["M_alpha"]); v["MLA"] = S(E["M_lambda"]); v["LP"] = S(E["Lambda_p"]); v["LW"] = S(E["Lambda_omega"]); v["LV"] = S(E["Lambda_vector"])
    v["BETA"] = S(E["beta_grav_at_Lambda_ae"]); v["BMAXV"] = S(E["beta_bound"], 4); v["MARGIN"] = F(E["margin"], 0); v["LMAX"] = S(E["Lambda_max_GeV"])
    v["C14PASS"] = S(E["c14_max_for_pass"]); v["C14OBS"] = S(E["c14_obs_max"], 2); v["BSCAN"] = S(E["scan_max_beta"]); v["BAE"] = S(E["beta_aether_loops_at_Lambda_ae"], 2)
    v["BPHI"] = S(E["beta_phi_loops_at_MPl"], 2); v["BMPL"] = S(3.166286989e-3, 3); v["MPL"] = S(2.43532e18, 6)
    A1 = N["alpha1hat_rows"]
    for sysn, key in (("J1738+0333", "J1738"), ("J1909-3744", "J1909")):
        rr = [x for x in A1 if x["system"] == sysn]
        vals = [x["total_ae_sigma"] for x in rr] + [x["total_cpl_sigma"] for x in rr]
        v[key + "LO"] = S(min(vals)); v[key + "HI"] = S(max(vals)); v[key + "BLO"] = S(rr[0]["bound_lo"], 2); v[key + "BHI"] = S(rr[0]["bound_hi"], 2)
    cnt = {}
    for r in T:
        cnt[r["status"]] = cnt.get(r["status"], 0) + 1
    v["NT"] = str(len(T)); v["NP"] = str(cnt.get("pass", 0)); v["NF"] = str(cnt.get("fail", 0)); v["NPAR"] = str(cnt.get("parameter", 0)); v["NO"] = str(cnt.get("open", 0))
    v["LIC"] = LIC[lang]
    # ---------------- tables
    nl = r"\\"
    t = []
    for r in rows:
        t.append(" & ".join([r["eos"], F(r["M_sun"], 3 if r["M_sun"] in (1.46, 1.492) else 1), F(r["R_km"], 3), F(r["C"], 4), S(r["sigma_ae"], 4), S(r["sigma_prime_ae"], 4),
                             S(r["sigma_cpl"], 4), S(r["sigma_prime_cpl"], 4), S(r["sigma_prime_wf"], 3)]) + nl)
    v["TAB_NS"] = "\n".join(t)
    t = []
    for m in M:
        lab = ("aether" if not hu else "\u00e9ter") if m["kT"] == 0 else ("aether + TAL" if not hu else "\u00e9ter + TAL")
        t.append(" & ".join([m["eos"], lab, S(m["shoot_sigma_prime"], 6), S(m.get("bvp_sigma_prime", float("nan")), 6), S(m["fd_sigma_prime"], 6), S(m["max_rel_diff_sigma_prime"], 2)]) + nl)
    v["TAB_METH"] = "\n".join(t)
    CT = {"EN": {}, "HU": {"shooting: reference": "l\u00f6v\u00e9s: referencia", "shooting:": "l\u00f6v\u00e9s:", "FD: boosts": "FD: boostok", "cubic in p^2": "p^2-ben harmadfok\u00fa",
                              "angular nodes": "sz\u00f6gcsom\u00f3pont", "elements": "elem", "Radau (implicit) integrator": "Radau (implicit) integr\u00e1tor"}}
    t = []
    for c in N["convergence"]:
        lab = c["case"]
        for a, b in CT[lang].items():
            lab = lab.replace(a, b)
        t.append(" & ".join([esc(lab), S(c["sigma"], 7), S(c["sigma_prime"], 7), S(c["rel_dev_sigma"], 2) if c["rel_dev_sigma"] else "0", S(c["rel_dev_sigma_prime"], 2) if c["rel_dev_sigma_prime"] else "0"]) + nl)
    v["TAB_CONV"] = "\n".join(t)
    t = []
    for k, o in VA.items():
        t.append(" & ".join([k, S(o["alpha1"], 2), S(o["alpha2"], 2) if abs(o["alpha2"]) > 1e-15 else "0", S(o["c_omega"], 2), S(o["a_rel_dev"], 2), S(o["ap_rel_dev"], 2),
                             S(o["b_fit"], 5), S(o["b_gupta"], 5), S(o["b_rel_dev"], 2), S(o["log_fit_coeff"] / o["b_fit"], 2)]) + nl)
    v["TAB_VAL"] = "\n".join(t)
    t = []
    for k, o in VA.items():
        c = o["c_rel_dev"]
        t.append(" & ".join([k, S(o["c_fit"], 4), S(o["c_gupta_eq80"], 4), S(c["eq80"], 2), S(c["eq80_plus"], 2), S(c["a1sq"], 2), S(c["a1sq_plus"], 2)]) + nl)
    v["TAB_C3"] = "\n".join(t)
    t = []
    for r in T:
        val = r["value"]
        try:
            val = S(float(val), 3)
        except ValueError:
            val = esc(val)
        def bnd(b):
            try:
                b = float(b)
            except ValueError:
                return "--"
            return "--" if b != b else S(b, 2)
        t.append(" & ".join([esc(r["key"]).replace(r"\_", r"\_\allowbreak{}"), esc(r["test_hu" if hu else "test_en"]), val, bnd(r["bound_lo"]) + " / " + bnd(r["bound_hi"]),
                             r"\textbf{%s}" % stat(r["status"], lang), esc(r["note_hu" if hu else "note_en"])]) + nl)
    v["TAB_TEST"] = "\n".join(t)
    sk = sorted(N["symbolic_core"].keys(), key=lambda s: (int(re.match(r"S(\d+)", s).group(1)), s)); wk = sorted(N["symbolic_weak"].keys(), key=lambda s: (int(re.match(r"W(\d+)", s).group(1)), s))
    v["TAB_SYM"] = "\n".join(r"\item \texttt{%s}" % esc(k).replace(r"\_", r"\_\allowbreak{}").replace(",", r",\allowbreak{}").replace("=", r"=\allowbreak{}").replace("+", r"+\allowbreak{}").replace("/", r"/\allowbreak{}") for k in sk + wk)
    return v

PRE = r"""\documentclass[10pt,a4paper]{article}
\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}\usepackage{lmodern}
@BABEL@
\usepackage[margin=1.8cm]{geometry}\usepackage{amsmath,amssymb}\usepackage{booktabs}\usepackage{graphicx}\usepackage{array}\usepackage{longtable}\usepackage{multicol}
\usepackage{placeins}\usepackage{microtype}\usepackage[hidelinks]{hyperref}\usepackage{xcolor}
\pdfinfoomitdate=1 \pdftrailerid{} \pdfsuppressptexinfo=-1
\hypersetup{pdfauthor={David Szabolcsi},pdftitle={@PDFTITLE@},pdfcreator={pdfLaTeX},pdfproducer={pdfLaTeX}}
\setlength{\parindent}{0pt}\setlength{\parskip}{4pt}\sloppy
\renewcommand{\arraystretch}{1.12}
\newcolumntype{P}[1]{>{\raggedright\arraybackslash}p{#1}}
\begin{document}
"""


EN = PRE + r"""
\begin{center}
{\Large\bfseries Second-order aether sensitivity $\sigma'$ of neutron stars}\\[4pt]
{\large Einstein-aether theory with the TAL scalar coupling: computation, validation,\\ and the strong-field $\hat\alpha_2$ and graviton-loop $\beta$ rows}\\[6pt]
David Szabolcsi (ORCID: 0009-0005-6300-074X)\quad\textperiodcentered\quad 14 December 2026\\[2pt]
{\small Supplement to the micro-action package (10.5281/zenodo.25198968); continues 10.5281/zenodo.25165325 and 10.5281/zenodo.25159054; TAL concept DOI 10.5281/zenodo.22983681}\\[1mm]{\small Version 2 (2026-12-14): stability of the coupled dipole problem, aether benchmarks side by side, Route 2 extended to TAL. Version 1 of the same date is unchanged.}
\end{center}

\noindent\fbox{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule}{\small
\textbf{Chronology and status.} The priority pre-registration for classifying the real BepiColombo/MORE result is Zenodo 10.5281/zenodo.25154786 (2026-12-13 12:56:24 UTC = 13:56:24 CET); the eight-band pre-registration 10.5281/zenodo.25157418 is secondary. Neither is changed or reinterpreted here. This report closes two rows that the micro-action package left open. There is no positive TAL observation; everything below is a consistency analysis of a hypothesis, and no prediction is drawn from a failed fit.}}

\section*{Abstract}
Foster's second-order sensitivity $\sigma'$, the coefficient of $\tfrac12(1-\gamma)^2$ in the mass function of a body moving through the aether, enters the strong-field preferred-frame parameter $\hat\alpha_2$ of pulsars, but Gupta et al.\ (2021) state that it is currently unknown. We compute $\sigma'$ for neutron stars at linear order in the aether couplings $c_i$ and in the TAL scalar coupling $x$, for six equations of state (SLy, APR4, T1, T2, MPA1, H4) and seven masses from 1.2 to 2.0 solar masses ($C=@CLO@$--$@CHI@$). The energy of a uniformly boosted star is expanded to fourth order in the boost; $\sigma$ and $\sigma'$ follow from the quadratic and quartic coefficients. All @NASS@ derived relations are checked by sympy assertions. Three independent numerical schemes agree to $@MDIFF@$ (relative) in $\sigma'$. In the weak-field limit we derive $\sigma$ and $\sigma'$ in closed form; the numerical leading coefficients reproduce them to $@APMAX@$, and the published first-order sensitivity of Gupta et al.\ (Eq.~80) is reproduced at $O(C^2)$ to $@BMAX@$; there is no $C\ln C$ term. For the TAL benchmark star (SLy, 1.4 solar masses) $\sigma=@S14@$ and $\sigma'=@SP14@$; over all @NSTARS@ stars $\sigma'\in[@SPLO@,\,@SPHI@]$. Inserted into Gupta et al.\ (A.14) for a solitary pulsar, $|\hat\alpha_2|\ge @A2MIN@$, at least @A2FAC@ times the solitary-pulsar bound $1.6\times10^{-9}$: the $\hat\alpha_2$ row \textbf{fails}. A second route, through the spin-precession coefficient published by Foutch (2026, unreviewed), fails by @SPINLO@--@SPINHI@ times for the aether part alone. A scan over $(c_{14},c_{14}/c_2,c_1)$ shows that the aether part passes only for $c_{14}\le@RC14@$, and that with the benchmark TAL coupling no scanned point passes. With the Einstein-aether EFT strong-coupling scale $\Lambda_{ae}=@LAE@$~GeV as graviton-loop cutoff, $\beta=@BETA@$ lies @MARGIN@ times below the MICROSCOPE bound and the radiative row \textbf{passes} for every allowed $c_{14}$, under stated assumptions. Of @NT@ rows of the updated test list, @NP@ pass, @NF@ fail, @NPAR@ are parameters and @NO@ are open. Version 2 adds the following. The unresolved coupled points are a genuine linear instability of the dipole aether mode, controlled by $c_{123}$. The proposed aether benchmark ($c_{14}=5\times10^{-10}$, $c_{123}=4\times10^{-6}$) passes every aether row, including the aether part of both $\hat\alpha_2$ routes; with the TAL coupling at the benchmark $x$ Route 1 still fails. Foutch's decoupling theorem extends to matter coupled to $\tilde g$: at first order the TAL contribution is $S_{\rm TAL}$ evaluated on the $\varphi=0$ solution. Its kinematic term alone is @R2LO@--@R2HI@ times the bound, but the Route 2 TAL row stays open until the deformation and aether-response terms of the same order are computed.

\section{Novelty and literature search}
\label{sec:novelty}
The searches below were run on 14 December 2026 before any claim of priority was written.
\begin{center}\small
\begin{tabular}{P{2.6cm}P{7.2cm}P{5.9cm}}
\toprule
Database & Query / scope & Result \\
\midrule
INSPIRE-HEP & \texttt{refersto:recid:1857836} (all 55 papers citing Gupta et al.\ 2021) & titles and abstracts screened; none computes $\sigma'$ \\
INSPIRE-HEP & \texttt{refersto:recid:1266694} (all 244 papers citing Yagi et al.\ 2014) & none computes $\sigma'$ \\
INSPIRE-HEP & \texttt{refersto:recid:752346} (all 110 papers citing Foster 2007) & none computes $\sigma'$ \\
INSPIRE-HEP full text & {\textquotedblleft}derivatives of the sensitivities'', {\textquotedblleft}second-order sensitivity'', {\textquotedblleft}sensitivity derivative'' & no computation of $\sigma'$ for stars \\
arXiv API & \texttt{abs:sensitivity AND abs:aether AND abs:neutron}; \texttt{all:"Einstein-aether" AND all:sensitivities}; \texttt{all:aether AND all:sensitivities AND all:neutron} & 3, 0 and 0 hits (1802.04303, 0706.0704, 1810.07707); none computes $\sigma'$ \\
Web search engine & seven phrasings (sigma prime and sensitivity derivative; second derivative of the sensitivity and solitary pulsars; second-order velocity expansion; khronometric spin precession; 2025--2026 sensitivities; Gupta follow-ups) & found the prior work listed below \\
INSPIRE-HEP full text & \texttt{fulltext:\"second-order sensitivity\" and fulltext:aether}; \texttt{fulltext:\"sigma prime\" and fulltext:aether and fulltext:sensitivity} & 0 and 0 hits \\
Crossref & four bibliographic queries (second-order sensitivity / sensitivity derivative / neutron-star sensitivities / strong-field $\alpha_2$, each with Einstein-aether) & top 20 per query screened; nothing relevant beyond the works listed below \\
OpenAlex, Semantic Scholar & public APIs & HTTP 429 (rate limit); not queried \\
NASA ADS / SciX (browser) & abstract: {\textquotedblleft}Einstein-aether'' AND {\textquotedblleft}neutron star'' AND sensitivit*; abstract: {\textquotedblleft}Einstein-aether'', {\textquotedblleft}second-order'', sensitivity; full text: {\textquotedblleft}sigma''', {\textquotedblleft}Einstein-aether'', {\textquotedblleft}neutron star'' & 5 hits (Gupta 2021, Oost 2018, Foster 2007, Will 2018, Schumacher 2022), none computes a neutron-star $\sigma'$; 0 hits; top 20 screened, no neutron-star $\sigma'$ (Kidnew 2026 treats black holes) \\
Google Scholar & browser and automated query & HTTP 403; not searched \\
arXiv API (khronometric, second order) & abstract: khronometric, {\textquotedblleft}neutron star'', sensitivit*; khronometric, {\textquotedblleft}neutron star''; {\textquotedblleft}second order'', sensitivity, aether; {\textquotedblleft}second-order sensitivity'', aether & 0, 3, 0, 0 hits; the 3 (I-Love-Q in Ho\v{r}ava gravity, a modified EIH framework, GW projections) do not compute $\sigma'$ \\
INSPIRE-HEP (khronometric, second order) & title and abstract: khronometric, {\textquotedblleft}neutron star'', sensitivit*; abstract: {\textquotedblleft}second order sensitivity'', aether; full text: {\textquotedblleft}second order sensitivity'', {\textquotedblleft}Einstein-aether''; full text: khronometric, {\textquotedblleft}neutron star'', sensitivities & 0, 0, 0, 0, 46 hits; the first 15 of the 46 were screened by title, none has a second-order sensitivity; the 46 texts were not all read \\
\bottomrule
\end{tabular}
\end{center}
Closest prior work: Foster (2007) defines $\sigma'$; Yagi et al.\ (2014) and Gupta et al.\ (2021) give $\hat\alpha_2$ in terms of $A=-\sigma'/(1+\sigma)$ and do not use the solitary-pulsar bound because $\sigma'$ is unknown; Vaglio et al.\ (2026) treat $\sigma'$ through a prior; Barausse (2019) computes first-order sensitivities in Ho\v{r}ava gravity; Kidnew, Kovachik \& Sibiryakov (2026) compute the first-order $\sigma$ of black holes; Foutch (2026, Zenodo, unreviewed) computes a strong-field spin-precession coefficient for khronometric and Einstein-aether gravity and states that this route avoids the sensitivity derivative. \textbf{Verdict:} to our knowledge this is the first computation of $\sigma'$ for neutron stars (Einstein-aether, linear order in $c_i$) and the first with a TAL scalar coupling. The verdict is limited by the databases that could not be queried (ADS, Google Scholar, OpenAlex, Semantic Scholar; a manual browser search of ADS and Google Scholar is still to be done) and by possible unpublished work. The computation has not been peer reviewed; independent reproduction with the enclosed code is invited.

\section{Definitions}
A body moving with four-velocity $v^\mu$ through the aether $u^\mu$ has the point-particle action $S=-\int d\tau\,\mu(\gamma)$, $\gamma=-u_\mu v^\mu$, with (Foster 2007; Gupta et al.\ 2021, Eqs.~15--17)
\begin{equation}
\mu(\gamma)=\tilde m\left[1+\sigma(1-\gamma)+\tfrac12\sigma'(1-\gamma)^2+O\big((1-\gamma)^3\big)\right].
\end{equation}
Let $E(p)=m+Q_2p^2+Q_4p^4+\dots$ be the energy of the star at rest in an aether that streams with $p=\gamma v$ at infinity. Matching the two expansions gives (sympy assertions S8a, S8b)
\begin{equation}
\sigma=-\frac{2Q_2}{M},\qquad \sigma'=-\sigma+\frac{8Q_4}{M}.
\end{equation}
For a solitary pulsar ($m_2\to\infty$) Gupta et al.\ (A.14) give $\hat\alpha_2=\mathcal E-\mathcal G\,\mathcal A^{(1)}$ with $\mathcal A=-\sigma'/(1+\sigma)$ and $\mathcal G=1/(1+\sigma)$; $\mathcal E$ contains $\alpha_2$ and terms in $\sigma$ (for the benchmark $\mathcal E=@EPART@$, negligible). To pass the bound $|\hat\alpha_2|<1.6\times10^{-9}$ (Shao et al.\ 2013) the micro-action package required $|\sigma'|<@SPTOL@$.

\section{Method}
\textbf{Action and order.} Einstein-Hilbert gravity, the aether term $\frac{1}{16\pi G}\int\sqrt{-g}\,K^{\alpha\beta}{}_{\mu\nu}\nabla_\alpha u^\mu\nabla_\beta u^\nu$ with couplings $c_1$--$c_4$ and the unit constraint, the TAL scalar $\varphi$ with $\alpha_Y=4\pi x$, and matter on $\tilde g=g+(1-e^{-2\varphi})\,u\otimes u$. At linear order in $c_i$ and $x$ the metric is the GR (TOV) solution and the aether energy is the aether action evaluated on it.

\textbf{Boosted aether.} In the star frame the aether tilt is $w=p\,(f(r)\cos\theta,\,-g(r)\sin\theta)$ in the orthonormal $(\hat r,\hat\theta)$ frame, with $f,g\to1$ at infinity (uniform stream) and regularity at the centre. The energy $E[w]=\frac{1}{16\pi}\int\sqrt{-g}\,K\nabla u\nabla u+\Delta E_{\rm TAL}$ is expanded in $p$; odd orders vanish pointwise (S1) and the angle integrates out exactly (S1b, S7). The quadratic part is a radial Lagrangian $\ell_2=\tfrac12 y_1^{T}Ay_1+y_1^{T}By_0+\tfrac12y_0^{T}Cy_0$ with $y_0=(f,g)$, $y_1=y_0'$ and diagonal $A$ (S10, S11; S4a--S4c give the gradient coefficients $\tfrac23c_{123}e^{-\lambda}$ and $\tfrac43c_1e^{-\lambda}$). Its Euler-Lagrange equations are integrated as a Hamiltonian system in $(f,g,P_f,P_g)$, and $Q_2=\tfrac12[y_0\cdot P]$ at the boundaries. The quartic coefficient is $Q_4=q_4[W_1]$ evaluated on the first-order solution: the cross term with the $O(p^3)$ field correction vanishes because $W_1$ is stationary for $\ell_2$ with fixed far-field data (2n+1 rule); the finite-boost scheme below checks this independently.

\textbf{TAL term.} Matter on $\tilde g$ in the tilted aether gives exactly at $O(\varphi)$ $\Delta E_{\rm TAL}=-\int(\varepsilon+P)\,\varphi\,|w|^2\,dV$ (S6), with $(r^2e^{(\nu-\lambda)/2}\varphi')'=-\alpha_Y r^2e^{(\nu+\lambda)/2}\varepsilon$ and the exterior solution $Q/r$ (S9, S9b).

\textbf{Three numerical schemes.} (i) Superposition shooting (two interior and three exterior solutions matched at $R$; DOP853, rtol $10^{-11}$); (ii) collocation boundary-value solver (\texttt{solve\_bvp}, aether only); (iii) finite-element minimisation in $\ln r$ of the unexpanded energy functional at finite boosts $p=0.1$--$0.4$, Gauss-Legendre angular quadrature, complex-step gradients and Newton iteration, followed by a polynomial fit of $E(p)$ in $p^2$. Scheme (iii) uses neither the $p$-expansion nor the 2n+1 rule. The outer boundary is placed at $r_{\rm out}=10^5R$ and $10^6R$ and extrapolated (error $\propto R/r_{\rm out}$).

\section{Symbolic verification}
@NCORE@ assertions on the expansion and @NWEAK@ on the weak-field limit, @NASS@ in total, all hold (\texttt{sp\_core.py}, \texttt{sp\_weak.py}; they run in every \texttt{--check} and \texttt{--unit-test}):
{\footnotesize\begin{multicols}{2}\begin{itemize}\setlength\itemsep{0pt}
@TAB_SYM@
\end{itemize}\end{multicols}}

\section{Weak-field limit (analytic, this work)}
Expanding the radial equations to first order in compactness (uniform and Tolman VII profiles, $c_{13}=0$) gives, with $\Omega$ the Newtonian binding energy,
\begin{align}
\sigma_{\rm wf}&=-\frac{c_{14}(c_{14}+11c_2)}{3c_2}\,\frac{\Omega}{M}=\Big(\alpha_1-\frac{2\alpha_2}{3}\Big)\frac{\Omega}{M},\\
\sigma'_{\rm wf}&=\frac{c_{14}\,(227c_2^2+61c_{14}c_2+12c_{14}^2)}{15\,c_2^2}\,\frac{\Omega}{M}\\ &=-\frac{\alpha_1}{60}\,(227+61y+12y^2)\frac{\Omega}{M},\qquad y=\frac{c_{14}}{c_2}.
\end{align}
The first line is Foster's result (W8). Both are profile independent per $\Omega/M$ (W7) and contain no logarithms (W5). Since $12y^2+61y+227$ has negative discriminant ($61^2-4\cdot12\cdot227=-7175$), $\sigma'_{\rm wf}\neq0$ whenever $c_{14}\neq0$: no choice of $c_2$ cancels $\sigma'$ at weak field, unlike $\alpha_2$. The TAL term adds $\sigma_T=-4x\,\Omega/M$ and $\sigma'_T=-\sigma_T$ (W12). For neutron stars the strong-field $\sigma'$ is smaller than this formula by the factor @SPRATIO@ (Table~\ref{tab:ns}).

\section{Validation}
\textbf{Weak field and Gupta et al.\ Eq.~(80).} Tolman VII stars with $C=0.001$--$0.02$ were computed with scheme (iii) for three coupling sets (Table~\ref{tab:val}). Writing $\sigma=aC+bC^2+cC^3+\dots$, the fitted leading coefficients reproduce the analytic $a$ to $@AMAX@$ and $a'$ (for $\sigma'$) to $@APMAX@$. The $C^2$ coefficient $b$ reproduces Gupta et al.\ Eq.~(80) to $@BMAX@$ (V1: $@BV1@$ against $@BG1@$).

\textbf{The $b$ drift and the $C\ln C$ test.} Earlier single-$r_{\rm out}$ estimates of $b$ drifted with decreasing $C$. A relative truncation error $\epsilon$ of $\sigma$ that does not depend on $C$ shifts the estimator $\hat b=(\sigma/C-a)/C$ by $\epsilon a/C$, which grows at small $C$ and imitates a logarithmic term. After extrapolation in $r_{\rm out}$ the drift disappears: the residuals of the fit $b+cC+dC^2$ are at most $@BRES@$, and a fit with an explicit $C\ln C$ term returns a logarithmic coefficient of at most $@LOGREL@$ of $b$ (V1: $@LOGV1@$). There is no $C\ln C$ term, in agreement with assertion W5 and with Eq.~(80).
\begin{table}[h]\centering\footnotesize\setlength{\tabcolsep}{1.5pt}
\caption{Tolman VII validation (scheme iii, $r_{\rm out}$ extrapolated). Relative deviations are numerical/reference $-1$; $\ell$ is the coefficient of $C\ln C$ in a free fit.}\label{tab:val}
\begin{tabular}{lccccccccc}
\toprule
set & $\alpha_1$ & $\alpha_2$ & $c_\omega$ & $a$ dev. & $a'$ dev. & $b$ fit & $b$ (80) & $b$ dev. & $\ell/b$\\
\midrule
@TAB_VAL@
\bottomrule
\end{tabular}
\end{table}

\textbf{The $C^3$ coefficient (decided).} Gupta et al.\ Eq.~(82) is Eq.~(80) rewritten with Eq.~(81): the coefficient of $C^3$ in Eq.~(82) equals $a\,k-\tfrac{343}{125}\,s_3^{(80)}$ with $a=\tfrac5{21}(-3\alpha_1+2\alpha_2)$ and $k=\tfrac{35819}{85800}\alpha_1$ (the denominator of Eq.~82 is $1801079280\times125/343=656370000$). A sympy computation (\texttt{gaps\_2026-12-14/c3\_reading.py}) shows that this identity holds term by term only for the prefactor $4\alpha_1^2$ with a plus sign in front of $16\alpha_1^2\alpha_2(\dots)$; the typeset $(4\alpha_1)^2$ contradicts Eq.~(82). The fits agree (Table~\ref{tab:c3}): set V2 deviates by @C3V2@ (fit spread @C3V2S@), against @C3VSQ@ for $(4\alpha_1)^2$; set V1 by @C3V1@ (spread @C3V1S@), against @C3VMI@ for the minus sign; set V4 (spread @C3V4S@) does not discriminate. The $C^3$ term does not enter $\sigma'$ or any neutron-star number.
\begin{table}[h]\centering\small
\caption{$C^3$ coefficient of $\sigma$: fit against four readings of Gupta et al.\ Eq.~(80) (fit/reading $-1$).}\label{tab:c3}
\begin{tabular}{lcccccc}
\toprule
set & fit & as typeset & $(4\alpha_1)^2$, $-$ & $(4\alpha_1)^2$, $+$ & $4\alpha_1^2$, $-$ & $4\alpha_1^2$, $+$\\
\midrule
@TAB_C3@
\bottomrule
\end{tabular}
\end{table}

\textbf{TAL term and the small-$C$ gap.} For set V1 with the benchmark $x$ the TAL increment of $\sigma$ lies @TALD1@\,\% below the analytic $-4x\Omega/M$ at $C=0.002$ and @TALD2@\,\% below at $C=0.005$. The ratio of the two gaps is @TALRAT@; a gap linear in $C$ gives @RLIN@, a $C\ln C$ gap gives @RLOG@. The gap is therefore the ordinary $O(C)$ relative correction, not a logarithm; extrapolated linearly to $C\to0$ the increment equals the analytic value times $@TALQ0@$, and $\sigma'_T/\sigma_T\to@TALQ@$ (analytic $-1$). \textbf{Definite answer:} neither the earlier 2--3\,\% drift of $b$ (an outer-boundary truncation artefact, removed by the $r_{\rm out}$ extrapolation) nor this gap is a $C\ln C$ term.

\begin{figure}[h]\centering\includegraphics[width=\linewidth]{fig2_validation_EN.png}
\caption{Left: $(\sigma/C-a)/C$ for the three coupling sets with linear fits; stars: Gupta et al.\ Eq.~(80). Right: $\sigma'/C$; stars: analytic weak-field limit.}\end{figure}
\FloatBarrier

\section{Results for neutron stars}
Benchmark couplings of the micro-action package: $c_1=5\times10^{-6}$, $c_2=4.001032\times10^{-6}$, $c_3=-4.9999999995\times10^{-6}$, $c_4=-10^{-6}$ ($c_{14}=4\times10^{-6}$, $c_{13}=5\times10^{-16}$), $x=3.7397\times10^{-6}$. For SLy at 1.4 solar masses ($R=@R14@$~km, $C=@C14V@$): aether only $\sigma=@S14A@$, $\sigma'=@SP14A@$; aether + TAL $\sigma=@S14@$, $\sigma'=@SP14@$. Over all stars, $\sigma'$ (aether + TAL) lies in $[@SPLO@,\,@SPHI@]$ and $\sigma'$ (aether only) in $[@SPALO@,\,@SPAHI@]$; it is negative everywhere and depends weakly on compactness.
{\small\setlength{\tabcolsep}{4pt}
\begin{longtable}{lcccccccc}
\caption{Sensitivities of all @NSTARS@ stars (values extrapolated in $r_{\rm out}$; largest change from the extrapolation $@RICH@$). Last column: weak-field formula with the Newtonian $\Omega/M$ of the same star.}\label{tab:ns}\\
\toprule
EOS & $M/M_\odot$ & $R$ [km] & $C$ & $\sigma$ (aether) & $\sigma'$ (aether) & $\sigma$ (+TAL) & $\sigma'$ (+TAL) & $\sigma'_{\rm wf}$ \\
\midrule\endfirsthead
\toprule
EOS & $M/M_\odot$ & $R$ [km] & $C$ & $\sigma$ (aether) & $\sigma'$ (aether) & $\sigma$ (+TAL) & $\sigma'$ (+TAL) & $\sigma'_{\rm wf}$ \\
\midrule\endhead
@TAB_NS@
\bottomrule
\end{longtable}}
\begin{figure}[h]\centering\includegraphics[width=\linewidth]{fig1_sigma_prime_EN.png}
\caption{Left: $|\sigma'|$ against compactness (solid: aether + TAL; dashed: aether only) and the value needed for $|\hat\alpha_2|<1.6\times10^{-9}$ (dotted). Right: $\sigma$.}\end{figure}
\FloatBarrier

\section{Independent schemes and convergence}
At 1.4 solar masses for every EOS, the three schemes agree in $\sigma'$ to $@MDIFFA@$ (aether) and $@MDIFFC@$ (aether + TAL), and in $\sigma$ to $@MSIG@$ (Table~\ref{tab:meth}). Varying the inner radius, the integrator tolerance, the integrator (explicit DOP853 against implicit Radau), the element number, the boost set and the angular quadrature changes $\sigma'$ by at most $@CONV@$ (Table~\ref{tab:conv}, Fig.~\ref{fig:conv}).
\begin{table}[h]\centering\small
\caption{$\sigma'$ at 1.4 solar masses from the three schemes ($r_{\rm out}=10^5R$).}\label{tab:meth}
\begin{tabular}{llcccc}
\toprule
EOS & variant & shooting & collocation BVP & finite boost (FD) & largest rel.\ difference\\
\midrule
@TAB_METH@
\bottomrule
\end{tabular}
\end{table}
\begin{table}[h]\centering\small
\caption{Convergence, SLy 1.4 solar masses, aether + TAL.}\label{tab:conv}
\begin{tabular}{P{6.0cm}cccc}
\toprule
case & $\sigma$ & $\sigma'$ & rel.\ dev.\ $\sigma$ & rel.\ dev.\ $\sigma'$\\
\midrule
@TAB_CONV@
\bottomrule
\end{tabular}
\end{table}
\begin{figure}[h]\centering\includegraphics[width=0.85\linewidth]{fig3_methods_EN.png}
\caption{Relative deviation of $\sigma'$ from the reference run for every convergence case.}\label{fig:conv}\end{figure}
\FloatBarrier

\section{Error budget and limitations}
\begin{itemize}\setlength\itemsep{1pt}
\item Numerical: scheme spread $\le@MDIFF@$, convergence $\le@CONV@$, outer-boundary extrapolation $\le@RICH@$ (relative). We quote $3\times10^{-4}$ relative as the numerical uncertainty of $\sigma'$.
\item Truncation in the couplings: terms of order $c_i$ and $x$ relative to the computed ones (about $10^{-5}$) are dropped.
\item Equation of state: the spread over six EOS at fixed mass is physical, not an error; it is shown in Table~\ref{tab:ns} (about 15\,\% in $\sigma'$ over all stars).
\item Limitations: non-rotating, cold stars on GR backgrounds; piecewise-polytrope EOS fits; linear order in $c_i$ and $x$; the solitary-pulsar mapping of Section~\ref{sec:a2} is an assumption; the $C^3$ term of Eq.~(80) is not settled.
\end{itemize}
None of these uncertainties is within three orders of magnitude of changing the $\hat\alpha_2$ verdict.

\section{The strong-field $\hat\alpha_2$ row}\label{sec:a2}
\textbf{Route 1, Gupta et al.\ (A.14) with $m_2\to\infty$ (computed).} With the computed $\sigma$ and $\sigma'$, $\hat\alpha_2\in[@A2LO@,\,@A2HI@]$ over all stars (aether + TAL; SLy 1.4: $@A2SLY@$) and $[@A2ALO@,\,@A2AHI@]$ for the aether alone. The smallest ratio to the bound $1.6\times10^{-9}$ is @A2FAC@. \textbf{Status: fail.} Against the orbital bound $1.8\times10^{-4}$ (Shao \& Wex 2012) the largest ratio is $@A2ORB@$: pass.

\textbf{Can the couplings be retuned?} Scaling every aether coupling by $k$ (Fig.~\ref{fig:tune}): without TAL the row passes only for $k\le@KMAXA@$, i.e.\ $c_{14}\le@C14MAXA@$. The TAL part alone contributes $@TINCLO@$--$@TINCHI@$ to $|\hat\alpha_2|$ at the benchmark aether point, which would require $x\le@XMAXT@$ ($\alpha_Y\le@AYMAXT@$). A cancellation between the two parts exists for each star, but at $k$ between @KSLO@ and @KSHI@ (spread @KSPR@\,\%) depending on EOS and mass; the best common value $k=@KBEST@$ leaves $|\hat\alpha_2|=@A2BEST@$, @A2BESTF@ times the bound. No rescaling of the aether couplings in $k\in[@KLO@,@KHI@]$ rescues the benchmark $x$.

\textbf{Route 2, spin precession (external).} The bound of Shao et al.\ (2013) comes from the absence of spin-precession profile changes of two solitary millisecond pulsars, a different observable from the orbital (A.14). Foutch (2026, unreviewed) computes it as $\hat\alpha_2^{\rm spin}=\eta F(x,C)$ with $\eta=c_{14}$; on the line $x\simeq1$ (our benchmark has $x=c_{14}/c_2=@XBEN@$) $F=@FLO@$ to $@FHI@$ for $C=0.1318$--$0.2024$ (n = 1 polytropes). With $\eta=4\times10^{-6}$ this gives $\hat\alpha_2^{\rm spin}=@SPA2LO@$ to $@SPA2HI@$, @SPINLO@--@SPINHI@ times the bound; passing needs $\eta<@ETAMAX@$ (a factor @ETAR@ below the benchmark). At the proposed aether benchmark ($\eta=5\times10^{-10}$, Section~\ref{sec:bench}) the aether part is at most @R2AENEW@, @R2AENEWF@ times the bound. The TAL part is treated in Section~\ref{sec:route2}. \textbf{Status of the aether part:} fail at the old benchmark, pass at the proposed aether benchmark (Foutch's khronometric $F$, see Section~\ref{sec:route2}).

\textbf{Verdict.} At the old benchmark both routes fail. At the proposed aether benchmark (Section~\ref{sec:bench}) the aether part passes both routes (Route 1: @R1ANLO@ to @R1ANHI@, margin @R1AMARG@), while Route 1 with the TAL coupling at the benchmark $x$ gives @R1CNLO@ to @R1CNHI@, @R1NEWLO@--@R1NEWHI@ times the bound: \textbf{fail}. Route 1 maps a spin-precession bound onto the orbital expression (A.14). Route 2 extended to TAL (Section~\ref{sec:route2}) is \textbf{open}: the computed kinematic term alone is @R2LO@--@R2HI@ times the bound, but two terms of the same order are not computed.

\textbf{Passing region (both routes).} Since the old benchmark fails, $\hat\alpha_2$ was scanned over $c_{14}\in\{10^{-8},10^{-7},10^{-6},4\times10^{-6},2.5\times10^{-5}\}$, $y=c_{14}/c_2\in\{0.3,1,3\}$ and $c_1\in\{3.6,5\}\times10^{-6}$ (at or above the tilt-stability minimum $3.544\times10^{-6}$), with $c_{13}=0$, for five stars (H4 1.2; SLy 1.2, 1.4, 1.6, 2.0 solar masses), @RNP@ points (Fig.~\ref{fig:region}, \texttt{region\_scan.py}), and down to $c_{14}=10^{-9}$ with the Ritz finite-element scheme of Section~\ref{sec:stab}. Points with $c_{14}>c_1$ have a subluminal spin-1 mode and are excluded by the no-Cherenkov condition (grey band and crosses); @RNS@ points remain. \emph{Aether part:} $|\hat\alpha_2|/c_{14}$ lies between @RSLO@ and @RSHI@, independent of $c_1$ and nearly independent of $y$, so Route 1 passes for $c_{14}\le@RC14@$ and Route 2 (Foutch 2026) for $c_{14}<@ETAMAX@$ on $x\simeq1$ and $<@RETAS@$ for $x\ll1$. \emph{With the TAL coupling at the benchmark $x$:} the points that the shooting scheme could not resolve are not numerical failures: there the second-order energy of the dipole aether mode has 1 to @MORSEMAX@ negative eigenvalues (Section~\ref{sec:stab}), so the static star is a saddle and $\sigma$ has no physical meaning. On all @NCPLST@ linearly stable points of the finite-element scan the worst-case coupled $|\hat\alpha_2|$ is at least @CPLMIN@ (Fig.~\ref{fig:cpl}). \textbf{Answer:} the aether sector passes for $c_{13}=0$, $c_{14}\le@RC14@$, $c_{14}\le c_1$, $c_1\ge3.544\times10^{-6}$ and $c_{123}$ above its critical value (at most @CRITMAX@ for the five stars); the proposed aether benchmark of Section~\ref{sec:bench} lies inside this region. With the TAL coupling at the benchmark $x$ no stable point passes Route 1; passing would need $x\le@XMAXR1@$ ($\alpha_Y\le@AYMAXR1@$), far below the range in which MORE can test TAL.
\begin{figure}[h]\centering\includegraphics[width=0.8\linewidth]{fig6_alpha2hat_region_EN.png}
\caption{Largest $|\hat\alpha_2|$ over five stars against $c_{14}$. Solid: Route 1, aether only (three values of $c_{14}/c_2$; squares: $c_1=3.6\times10^{-6}$; thick grey: Ritz finite elements down to $10^{-9}$); dotted diamonds: Route 1 with TAL on linearly stable points; triangles: the coupled problem has a negative mode (no value); grey band and crosses: excluded by $c_{14}>c_1$; dashed: Route 2 aether part; star: proposed aether benchmark; red: bound.}\label{fig:region}\end{figure}
\begin{figure}[h]\centering\includegraphics[width=0.8\linewidth]{fig5_alpha2hat_scaling_EN.png}
\caption{Largest $|\hat\alpha_2|$ (Route 1) over all stars when every aether coupling is scaled by $k$; solid: with the benchmark TAL coupling, dashed: aether only.}\label{fig:tune}\end{figure}
\FloatBarrier

\section{Stability of the coupled dipole problem}\label{sec:stab}
The second-order energy $E_2[W]=\int l_2\,dr$ of the dipole ($l=1$) aether mode is a quadratic form; the static solution with $W\to1$ far away is a minimum only if this form is positive definite on perturbations that are regular at the centre and vanish at $r_{\rm out}$. Two independent tests were used (\texttt{gaps\_2026-12-14/stab.py}): the inertia of its Hessian, built with linear Ritz finite elements in $\ln r$ and Gauss quadrature (by Sylvester's law of inertia the number of negative eigenvalues does not depend on the basis), and the number of Jacobi conjugate points of the Euler--Lagrange system (regular solutions from the centre, QR re-orthonormalisation). Jacobi count and Morse index agree at all cross-checked points (@JACOBI@). Since $H=H_{ae}+k_TH_T$ is linear in the TAL strength $k_T=x/x_{\rm bench}$, the critical strength follows from a generalised eigenproblem, $k_T^*=1/\max{\rm eig}(-H_T,H_{ae})$.

Results. (i) Every point that the shooting scheme could not resolve has 1 to @MORSEMAX@ negative modes, and the earlier resolution criterion agrees with the Morse index on @MORSEAGREE@ speed-allowed points. (ii) The control parameter is $c_{123}$ ($=c_2$ at $c_{13}=0$), not $c_{14}$: at the benchmark $x$ and $c_{14}=10^{-9}$, $c_1=5\times10^{-6}$ the critical value is @CRITTAB@ (Fig.~\ref{fig:stab}), nearly independent of $c_1$ and $c_{14}$. (iii) At $c_{123}=4\times10^{-6}$ the smallest $k_T^*$ of the five stars is @KTNEW@ (proposed benchmark) and @KTOLD@ (old benchmark), so both are linearly stable. For $c_{14}>0$ the kinetic energy of the aether is positive, so a negative static mode is a linear instability; its growth rate is not computed. The Ritz scheme also yields $\sigma$ and $\sigma'$; at the old benchmark (SLy 1.4) it agrees with shooting to $1.3\times10^{-4}$ in $\sigma$ and $2\times10^{-5}$ in $\sigma'$. With it the coupled scan was repeated for $c_{14}=10^{-9}$ to $4\times10^{-6}$, $c_2\in\{1,2,4,10,25\}\times10^{-6}$, $c_1\in\{3.6,5\}\times10^{-6}$ (@NCPL@ points, @NCPLST@ linearly stable): the smallest worst-case coupled $|\hat\alpha_2|$ is @CPLMIN@ (Fig.~\ref{fig:cpl}); close to $c_{123}^*$ the coupled value is amplified (up to @CPLAMP@ at $c_2=10^{-6}$).
\begin{figure}[h]\centering\includegraphics[width=0.78\linewidth]{fig7_stability_EN.png}
\caption{Stability of the coupled dipole problem: Morse index and critical $c_{123}$ for five stars (Hessian inertia, Ritz finite elements; confirmed by Jacobi conjugate points).}\label{fig:stab}\end{figure}
\begin{figure}[h]\centering\includegraphics[width=0.78\linewidth]{fig8_alpha2hat_coupled_EN.png}
\caption{Worst-case coupled $|\hat\alpha_2|$ (Route 1, five stars) on linearly stable points of the finite-element scan, against $c_{14}$ for several $c_2$; red: bound $1.6\times10^{-9}$.}\label{fig:cpl}\end{figure}
\FloatBarrier

\section{Aether benchmarks side by side}\label{sec:bench}
The old benchmark of the micro-action package and the proposed aether benchmark $c_1=5\times10^{-6}$, $c_2=4\times10^{-6}$, $c_3=-5\times10^{-6}$, $c_4=-4.9995\times10^{-6}$ ($c_{14}=5\times10^{-10}$, $c_{13}=0$) are shown side by side (Table~\ref{tab:bench}, \texttt{gaps\_2026-12-14/bench\_compare.py}). The TAL scalar sector ($x$, $\alpha_Y$) is unchanged. Weak-field rows use the exact Foster--Jacobson expressions of the micro-action package; the $\mathrm{d}c_2$ rows are recomputed with its relation $c_2=c_{14}/(1-2c_{14})+\mathrm{d}c_2$, and at the old point the recomputation reproduces the stored values. At the new point $|\alpha_2|\le@A2MAXNEW@$ for every $c_2$, far below each $\alpha_2$ bound, so no bound limits $\mathrm{d}c_2$ (window unbounded). The strong-field rows use the same five stars as Section~\ref{sec:stab} ($\hat\alpha_1$: the six-EOS ranges of Section~\ref{sec:a2}).
{\footnotesize\begin{longtable}{p{4.6cm}p{3.7cm}p{3.7cm}p{1.3cm}p{1.3cm}}
\caption{Old benchmark and proposed aether benchmark, row by row.}\label{tab:bench}\\
\toprule Row & old benchmark & proposed benchmark & old & proposed \\ \midrule\endhead
@TAB_BENCH@
\bottomrule\end{longtable}}

\section{Route 2 extended to TAL}\label{sec:route2}
\textbf{Definition.} We use Foutch's normalisation $\hat\alpha_2^{\rm spin}\equiv(2/T_{\rm rot})\,\partial L_{\rm PF}/\partial(\hat s\cdot\mathbf v)^2$ with $T_{\rm rot}=\tfrac12I\Omega^2$, which reproduces Shao et al.\ (2013) eq.~(5) in Will's convention. An orientation energy $L(\psi)=-\mathcal K\,\Omega^2w^2\cos^2\psi$ therefore gives $\hat\alpha_2^{\rm spin}=-4\mathcal K/I$.

\textbf{Theorem (first order in the TAL coupling).} Let matter couple to $\tilde g=g+(1-e^{-2\varphi})\,u\otimes u$, and let $q_0$ be the stationary solution at $\varphi=0$ (rotating, boosted GR star with its aether or khronon configuration). Then
\[\hat\alpha_2^{\rm spin}=\hat\alpha_2^{\rm spin}\big|_{\varphi=0}+\hat\alpha_{2,\rm TAL}^{(1)}+O(\varphi^2),\qquad \hat\alpha_{2,\rm TAL}^{(1)}=\frac2{T_{\rm rot}}\frac{\partial\bar L_{\rm TAL}[q_0]}{\partial(\hat s\cdot\mathbf v)^2},\]
where $\bar L_{\rm TAL}$ is the time average of the Lagrangian of $S_{\rm TAL}=\int\sqrt{-g}\,\varphi\,[(\varepsilon+P)\gamma_{\rm rel}^2-P]\,d^4x$ and $\gamma_{\rm rel}=-u\cdot v$. In the khronometric case $\hat\alpha_2^{\rm spin}|_{\varphi=0}=\eta F(x,C)+O(\eta^2)$ (Foutch's decoupling theorem); the TAL source on the khronon changes the foliation only at $O(\varphi)$ and the energy of the $\lambda$ sector only at $O(\varphi^2/(\lambda-1))$, so the decoupling survives at first order in $\varphi$.

\textbf{Proof steps} (sympy assertions R1--R8 in \texttt{route2\_tal.py}). R1: the first-order expansion of the matter action in $\delta g=(1-e^{-2\varphi})uu$ is $S_{\rm TAL}$. R2: $\gamma_{\rm rel}=\gamma_a\gamma_u(1-\mathbf a\cdot\mathbf u)$ exactly. R3: a comoving aether gives $\gamma_{\rm rel}=1$, hence no orientation dependence. R4: the first-order change of a stationary action is the perturbation evaluated on the unperturbed solution, so the changes of metric, matter, aether and foliation caused by TAL do not enter at $O(\varphi)$. R5: for the linear scalar sector the change of the on-shell value is $\int\varphi_0\,\delta J$, so $\varphi$ is the static field of the star. R6: the TAL force on the aether vanishes when the aether comoves with the matter. R7: the angular averages $\langle(\mathbf w\cdot\mathbf n)^2(1-(\hat s\cdot\mathbf n)^2)\rangle=\tfrac13-\tfrac{1+2\cos^2\psi}{15}$ and $\langle(\mathbf w\cdot(\hat s\times\mathbf n))^2\rangle=\tfrac13\sin^2\psi$. R8: for the dipole profile $\mathbf a=-[g\,\mathbf w+(f-g)(\mathbf w\cdot\mathbf n)\mathbf n]$ and rigid rotation, the orientation-dependent part of $\gamma_{\rm rel}^2$ at $O(w^2\Omega^2)$ is $-\cos^2\psi\,r^2[\tfrac2{15}(f^2-g^2)+\tfrac13g^2]$.

\textbf{What enters.} At $O(\varphi\,w^2\Omega^2)$, $\hat\alpha^{(1)}_{2,\rm TAL}$ is the sum of three terms. (a) The kinematic term, matter rotating through the static aether profile $(f,g)$ of the boosted star:
\[\hat\alpha^{(1)}_{2,\rm kin}=-\frac{4}{I}\int_0^R4\pi\,e^{(\nu+\lambda)/2}r^2\,(\varepsilon+P)\,\varphi\,e^{-\nu}\frac{\tilde\Omega^2}{\Omega^2}\,r^2\Big[\tfrac2{15}(f^2-g^2)+\tfrac13g^2\Big]dr,\]
with $\tilde\Omega=\Omega$ if the aether rests relative to static observers and $\tilde\Omega=\varpi=\Omega-\omega$ if it rests relative to zero-angular-momentum observers; the two choices bracket the rotational response of the aether. (b) The deformation term: the $O(\Omega^2)$ $l=2$ change of $\sqrt{-g}\,\varphi(\varepsilon+P)$ weighted by $(f^2-g^2)$. (c) The aether-response terms: the change of the aether profile at $O(w\Omega)$ and $O(w\Omega^2)$ in the rotating, deformed star. Term (a) is computed here; (b) and (c) are not.

\textbf{Numbers.} Term (a) was evaluated on Hartle--Thorne $O(\Omega)$ stars (frame dragging $\omega$, $I=J/\Omega$) with the $\varphi=0$ aether profiles of both benchmarks, for six EOS at 1.2, 1.4, 1.6 and 2.0 solar masses, @NR2@ cases (Table~\ref{tab:r2}, Fig.~\ref{fig:r2}). Validation: $I$ agrees with the universal fit of Breu \& Rezzolla (2016) within @IBR@ and with Lattimer \& Schutz (2005) within @ILS@; a direct three-dimensional quadrature of the exact $\gamma_{\rm rel}^2$ (method 2) agrees with the radial formula (method 1) to @M12@ and reproduces the pure $\cos^2\psi$ shape; for Tolman VII stars the ratio to the uniform-aether weak-field value $-2\langle\varphi\rangle$ is @WFTAB@ (ratio, $C$) and extrapolates to @WF0@ for $C\to0$; the GR limit $\varphi\to0$ gives zero. Result: $\hat\alpha^{(1)}_{2,\rm kin}$ from @R2OLDLO@ to @R2OLDHI@ (old benchmark) and from @R2NEWLO@ to @R2NEWHI@ (proposed benchmark), i.e.\ @R2LO@--@R2HI@ times the bound $1.6\times10^{-9}$.
{\footnotesize\begin{longtable}{llrrrrrr}
\caption{Kinematic TAL term of Route 2. st: aether at rest relative to static observers; Z: relative to ZAMOs; $\bar I=I/M^3$.}\label{tab:r2}\\
\toprule EOS & $M/M_\odot$ & $C$ & $\bar I$ & old, st & old, Z & proposed, st & proposed, Z \\ \midrule\endhead
@TAB_R2@
\bottomrule\end{longtable}}
\begin{figure}[h]\centering\includegraphics[width=0.78\linewidth]{fig9_route2_tal_EN.png}
\caption{Kinematic TAL term of Route 2 against compactness for both benchmarks (filled: static observers, open: ZAMOs), the bound and the Foutch aether part at the old benchmark.}\label{fig:r2}\end{figure}

\textbf{Comparison with Foutch's $F$.} The first-order TAL term does not contain the aether part $\eta F$, and our aether has $c_1\ge3.544\times10^{-6}$. Foutch's $F$ is khronometric (hypersurface-orthogonal aether, no $c_1$ sector), and the limit $c_1\to0$ is not available here because it violates the tilt row and the spin-1 speed condition. A direct comparison with his $F$ table therefore cannot be made with the quantities computed here; the aether part of Route 2 is taken from his table (Section~\ref{sec:a2}).

\textbf{Verdict for the row \texttt{a2hat\_spin\_route2\_TAL}: open.} Reason: terms (b) and (c) are of the same order as (a) in the weak-field counting (the deformation is of relative size $\Omega^2R^3/M$, and inside the star the aether departs from uniform flow at order one, $f,g\approx0.3$--$0.8$), so a cancellation against (a) cannot be excluded without computing them. Term (b) needs the $l=2$ Hartle--Thorne deformation; term (c) needs the aether profile of a boosted, rotating, deformed star at $O(w\Omega^2)$, the Einstein-aether analogue of Foutch's own computation. Term (b) alone would not decide the row, so the $l=2$ deformation was not built here.

\textbf{Novelty.} To our knowledge no published work treats the strong-field spin-precession $\hat\alpha_2$ with matter coupled to a disformal aether metric; the searches of Section~\ref{sec:novelty} (including the khronometric queries) found none.
\FloatBarrier

\section{The strong-field $\hat\alpha_1$ rows}
With the computed $\sigma$ and $\sigma'$ (and white-dwarf sensitivities from the off-shell gate), $\hat\alpha_1$ for PSR J1738+0333 lies in $[@J1738LO@,\,@J1738HI@]$ (bound $[@J1738BLO@,\,@J1738BHI@]$) and for PSR J1909$-$3744 in $[@J1909LO@,\,@J1909HI@]$ (bound $[@J1909BLO@,\,@J1909BHI@]$) for all six EOS and both variants. \textbf{Status: pass.}

\section{Graviton-loop $\beta$ with the Einstein-aether EFT cutoff}
The micro-action package found $\beta_{\rm grav}=k_{\rm mix}(\Lambda/M_P)^2/(16\pi^2)=@BMPL@$ for a hard cutoff at the reduced Planck mass $M_P=@MPL@$~GeV ($k_{\rm mix}=0.5$), above the MICROSCOPE bound $|\beta|\le@BMAXV@$, and below it for $\Lambda<@LMAX@$~GeV. Einstein-aether theory is an effective theory with a strong-coupling scale far below $M_P$. In the khronometric language (Jacobson 2010: $\alpha=c_{14}/(1-c_{13})$, $\lambda-1=(c_2+c_{13})/(1-c_{13})$), Blas, Pujol\`as \& Sibiryakov (2011) define $M_\alpha^2=\alpha M_P^2$, $M_\lambda^2=(\lambda-1)M_P^2$ (their Eq.~13) and find the cutoffs $\Lambda_p=\min\{M_\alpha^{-1/2}M_\lambda^{3/2},M_\alpha^{3/2}M_\lambda^{-1/2}\}$ and $\Lambda_\omega=\min\{(M_\alpha M_\lambda)^{1/2},M_\alpha^{-3/2}M_\lambda^{5/2}\}$ (Eqs.~71, 72), both about $M_\alpha$ when $M_\alpha\simeq M_\lambda$; for the vector sector Withers (2009) writes $c_i=(v/M)^2\tilde c_i$, giving $\Lambda_v=\sqrt{c_1}M_P$. For the benchmark: $M_\alpha=@MAL@$, $M_\lambda=@MLA@$, $\Lambda_p=@LP@$, $\Lambda_\omega=@LW@$, $\Lambda_v=@LV@$~GeV, so $\Lambda_{ae}=@LAE@$~GeV and
\begin{equation}
\beta_{\rm grav}(\Lambda_{ae})=\frac{k_{\rm mix}\,c_{14}}{16\pi^2}=@BETA@,\qquad \text{margin } @MARGIN@.
\end{equation}
The row passes for $c_{14}<@C14PASS@$, so for the whole observationally allowed range $c_{14}\le@C14OBS@$ (Oost et al.\ 2018); a scan over $c_{14}$ and $c_1/c_{14}=1$, 1.5, 5 gives at most $\beta=@BSCAN@$ (Fig.~\ref{fig:eft}). Aether loops at $\Lambda_{ae}$ give $\beta\approx@BAE@$ and the $\varphi$ loops with $\alpha_Y$ give $@BPHI@$ even at $M_P$. \textbf{Status: pass}, a derived result that rests on assumptions A10--A12 (Section~\ref{sec:ass}); it would be overturned by a UV completion that contributes above $\Lambda_{ae}$ without respecting the matter metric $\tilde g$.
\begin{figure}[h]\centering\includegraphics[width=0.8\linewidth]{fig4_eft_cutoff_EN.png}
\caption{$\beta_{\rm grav}$ with a hard cutoff at $\Lambda_{ae}$ across the allowed $c_{14}$ range.}\label{fig:eft}\end{figure}
\FloatBarrier

\section{Updated test list}
Every row is pass, fail, parameter, or open with a stated reason. Rows of the micro-action package that are not touched here are carried over; its \emph{prediction} row (MORE) is open until the measurement is published, and its \emph{constrained} rows (optional couplings) are parameters with an upper bound.
{\small\setlength{\tabcolsep}{3pt}
\begin{longtable}{P{1.9cm}P{3.4cm}P{1.6cm}P{2.2cm}P{1.6cm}P{5.0cm}}
\toprule
key & test & value & bounds & status & note\\
\midrule\endfirsthead
\toprule
key & test & value & bounds & status & note\\
\midrule\endhead
@TAB_TEST@
\bottomrule
\end{longtable}}

\section{Assumptions}\label{sec:ass}
\begin{enumerate}\setlength\itemsep{1pt}
\item[A1] Linear order in the aether couplings $c_i$ and in the TAL coupling $x$; products are dropped.
\item[A2] Non-rotating, cold neutron stars on GR (TOV) backgrounds; six piecewise-polytrope EOS fits.
\item[A3] Expansion of the boosted-star energy to $O(p^4)$, aether tilt in the $l=1$ sector, $Q_4$ from the 2n+1 rule (checked by the finite-boost scheme).
\item[A4] TAL coupling at $O(\varphi)$: $\Delta E=-\int(\varepsilon+P)\varphi|w|^2$; Yukawa range much larger than the star.
\item[A5] Two aether benchmarks side by side (Section~\ref{sec:bench}): the old benchmark of the micro-action package and the proposed aether benchmark; the TAL scalar sector is that of the micro-action package.
\item[A6] Route 1 maps the solitary-pulsar bound onto Gupta et al.\ (A.14) with $m_2\to\infty$.
\item[A7] The aether part of Route 2 uses the unreviewed $F(x,C)$ of Foutch (2026): khronometric at $O(\eta)$, n = 1 polytropes; the TAL part is treated in Section~\ref{sec:route2}.
\item[A8] $\hat\alpha_1$ rows: white-dwarf sensitivities and the TAL part $-4k/(1+k)$ as in the micro-action package.
\item[A9] Weak-field comparison with Tolman VII; the $C^3$ term of Gupta et al.\ Eq.~(80) is read with prefactor $4\alpha_1^2$ and a plus sign, decided by Eq.~(82) and the fits (Table~\ref{tab:c3}).
\item[A10] The hard cutoff of the graviton loops equals the EFT strong-coupling scale $\Lambda_{ae}=\min(\Lambda_p,\Lambda_\omega,\Lambda_v)$, with $M_*\lesssim M_\alpha$ (Blas, Pujol\`as \& Sibiryakov 2011, Eq.~73).
\item[A11] No larger contribution from above $\Lambda_{ae}$: the UV completion respects the matter metric $\tilde g$ (in dimensional regularisation $\beta=0$).
\item[A12] Mixing coefficient $k_{\rm mix}=0.5$ and the Jacobson (2010) map at $c_{13}\simeq0$.
\item[A13] Numerical uncertainty $3\times10^{-4}$ relative in $\sigma'$ (Section 9).
\item[A14] Region scan: $c_{13}=0$, $c_3=-c_1$, five stars; below $c_{14}=10^{-8}$ the Ritz finite-element scheme is used; the unresolved coupled points have a negative mode (Hessian inertia and Jacobi conjugate points agree); a growth rate is not computed.
\item[A15] Stability is judged by the static second-order energy of the $l=1$ dipole mode with a Dirichlet condition at $r_{\rm out}$; other multipoles and time-dependent modes are not examined.
\item[A16] Route 2 TAL: first order in $\varphi$; matter is a perfect fluid on $\tilde g$; the observable is Foutch's definition of $\hat\alpha_2^{\rm spin}$ (Will's convention), whose relation to Shao et al.\ (2013) eq.~(5) is taken from Foutch (2026).
\item[A17] Kinematic term: rigid rotation at $O(\Omega)$ with Hartle frame dragging, the $\varphi=0$ spherical aether profile of the boosted star, the aether rest frame bracketed between static observers and ZAMOs.
\item[A18] Not computed: the $l=2$ deformation term and the aether-response terms of Route 2 (Section~\ref{sec:route2}).
\end{enumerate}

\section{Summary}
$\sigma'$ is computed for neutron stars, to our knowledge for the first time, with three agreeing schemes, @NASS@ sympy assertions and a weak-field limit derived in closed form. It is of the same size as $\sigma$ and cannot be tuned away at weak field. The strong-field $\hat\alpha_2$ row of the TAL benchmark therefore fails, by about three orders of magnitude on Route 1 and by about 500 on Route 2; the graviton-loop $\beta$ row passes once the cutoff is the aether EFT scale. What would change the $\hat\alpha_2$ verdict is a spin-precession computation that includes the TAL scalar for realistic EOS and shows a cancellation for all pulsar masses; Route 1 shows that such a cancellation does not occur in the orbital expression. \textbf{Version 2.} The unresolved coupled points are a genuine linear instability of the dipole aether mode, controlled by $c_{123}$. The proposed aether benchmark ($c_{14}=5\times10^{-10}$, $c_{123}=4\times10^{-6}$) passes every aether row, including the aether part of both $\hat\alpha_2$ routes; with the TAL coupling at the benchmark $x$ Route 1 still fails. Foutch's decoupling theorem extends to matter coupled to $\tilde g$: at first order the TAL contribution is $S_{\rm TAL}$ evaluated on the $\varphi=0$ solution. Its kinematic term alone is @R2LO@--@R2HI@ times the bound, but the Route 2 TAL row stays open until the deformation and aether-response terms of the same order are computed.

\section*{References}
{\small
Foster B.Z.\ 2007, PRD 76, 084033, arXiv:0706.0704 \textperiodcentered{}
Gupta T.\ et al.\ 2021, CQG 38, 195003, arXiv:2104.04596 \textperiodcentered{}
Yagi K., Blas D., Barausse E., Yunes N.\ 2014, PRD 89, 084067, arXiv:1311.7144 \textperiodcentered{}
Shao L.\ et al.\ 2013, CQG 30, 165019, arXiv:1307.2552 \textperiodcentered{}
Hartle J.\ B.\ 1967, ApJ 150, 1005 \textperiodcentered{}
Hartle J.\ B.\ \& Thorne K.\ S.\ 1968, ApJ 153, 807 \textperiodcentered{}
Breu C.\ \& Rezzolla L.\ 2016, MNRAS 459, 646, arXiv:1601.06083 \textperiodcentered{}
Lattimer J.\ M.\ \& Schutz B.\ F.\ 2005, ApJ 629, 979, arXiv:astro-ph/0411470 \textperiodcentered{}
Shao L., Wex N.\ 2012, CQG 29, 215018, arXiv:1209.4503 \textperiodcentered{}
Foutch M.\ 2026, Zenodo 10.5281/zenodo.24121549 (unreviewed preprint, Draft 6R.20) \textperiodcentered{}
Vaglio M.\ et al.\ 2026, arXiv:2605.01436 \textperiodcentered{}
Barausse E.\ 2019, arXiv:1907.05958 \textperiodcentered{}
Kidnew M., Kovachik A., Sibiryakov S.\ 2026, arXiv:2610.00503 \textperiodcentered{}
Kovachik A., Sibiryakov S.\ 2023, arXiv:2311.12936 \textperiodcentered{}
Will C.M.\ 2018, arXiv:1801.08999 \textperiodcentered{}
Taherasghari F., Will C.M.\ 2023, 2025, arXiv:2308.13243, arXiv:2506.03843 \textperiodcentered{}
Freire P.C.C., Wex N.\ 2024, arXiv:2407.16540 \textperiodcentered{}
Jacobson T.\ 2010, PRD 81, 101502, arXiv:1001.4823 \textperiodcentered{}
Withers T.\ 2009, CQG 26, 225009, arXiv:0905.2446 \textperiodcentered{}
Blas D., Pujol\`as O., Sibiryakov S.\ 2011, JHEP 04, 018, arXiv:1007.3503 \textperiodcentered{}
Oost J., Mukohyama S., Wang A.\ 2018, PRD 97, 124023, arXiv:1802.04303 \textperiodcentered{}
Liu X.J.\ et al.\ 2020, MNRAS 499, 2276, arXiv:2009.12544 \textperiodcentered{}
Touboul P.\ et al.\ 2022, PRL 129, 121102 (MICROSCOPE) \textperiodcentered{}
Read J.S.\ et al.\ 2009, PRD 79, 124032 (piecewise-polytrope EOS fits)
}

\vspace{6pt}
\noindent Signed: David Szabolcsi (ORCID: 0009-0005-6300-074X)\\
\noindent{\small @LIC@}
\end{document}
"""


HU = PRE + r"""
\begin{center}
{\Large\bfseries Neutroncsillagok másodrendű éter-érzékenysége, $\sigma'$}\\[4pt]
{\large Einstein-éter elmélet a TAL skalár csatolásával: számítás, ellenőrzés,\\ valamint az erős téri $\hat\alpha_2$ és a gravitonhurok-$\beta$ sor}\\[6pt]
Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)\quad\textperiodcentered\quad 2026. december 14.\\[2pt]
{\small A mikrohatás-csomag (10.5281/zenodo.25198968) kiegészítése; folytatja: 10.5281/zenodo.25165325 és 10.5281/zenodo.25159054; TAL koncepció-DOI: 10.5281/zenodo.22983681}\\[1mm]{\small 2. változat (2026-12-14): a csatolt dipól-feladat stabilitása, az éter-benchmarkok egymás mellett, a 2. út kiterjesztése a TAL-ra. Az azonos napi 1. változat változatlan.}
\end{center}

\noindent\fbox{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule}{\small
\textbf{Időrend és státusz.} A valódi BepiColombo/MORE-eredmény besorolásának elsőbbségi előregisztrációja a Zenodo 10.5281/zenodo.25154786 (2026-12-13 12:56:24 UTC = 13:56:24 CET); a nyolcsávos előregisztráció (10.5281/zenodo.25157418) másodlagos. Egyiket sem módosítjuk és nem értelmezzük át. Ez a jelentés a mikrohatás-csomag két nyitott sorát zárja le. Pozitív TAL-megfigyelés nincs; minden alábbi egy hipotézis konzisztenciavizsgálata, és bukott illesztésből nem vezetünk le jóslatot.}}

\section*{Kivonat}
Foster másodrendű érzékenysége, $\sigma'$ -- az éterben mozgó test tömegfüggvényében az $\tfrac12(1-\gamma)^2$ együtthatója -- belép a pulzárok erős téri, kitüntetett keretes $\hat\alpha_2$ paraméterébe, de Gupta és mtsai (2021) szerint jelenleg ismeretlen. Kiszámoljuk $\sigma'$-t neutroncsillagokra az éter-csatolásokban ($c_i$) és a TAL skalár csatolásban ($x$) lineáris rendben, hat állapotegyenletre (SLy, APR4, T1, T2, MPA1, H4) és hét tömegre 1,2 és 2,0 naptömeg között ($C=@CLO@$--$@CHI@$). Az egyenletesen boostolt csillag energiáját a boostban negyedrendig fejtjük ki; $\sigma$ és $\sigma'$ a másod- és negyedrendű együtthatóból adódik. Mind a(z) @NASS@ levezetett összefüggést sympy-állítások ellenőrzik. Három független numerikus módszer $\sigma'$-ben $@MDIFF@$ relatív pontossággal egyezik. Gyenge térben $\sigma$-t és $\sigma'$-t zárt alakban vezetjük le; a numerikus vezető együtthatók ezt $@APMAX@$ pontossággal adják vissza, Gupta és mtsai elsőrendű érzékenységét (80. egyenlet) $O(C^2)$-ig $@BMAX@$ pontossággal reprodukáljuk; $C\ln C$ tag nincs. A TAL benchmark csillagra (SLy, 1,4 naptömeg) $\sigma=@S14@$ és $\sigma'=@SP14@$; mind a(z) @NSTARS@ csillagon $\sigma'\in[@SPLO@,\,@SPHI@]$. Gupta és mtsai (A.14) képletébe magányos pulzárra beírva $|\hat\alpha_2|\ge @A2MIN@$, legalább @A2FAC@-szorosa az $1{,}6\times10^{-9}$ magányos pulzár korlátnak: az $\hat\alpha_2$ sor \textbf{bukik}. Egy második út, Foutch (2026, nem lektorált) spinprecessziós együtthatója, már az éter-részre is @SPINLO@--@SPINHI@-szoros túllépést ad. A $(c_{14},c_{14}/c_2,c_1)$ feletti pásztázás szerint az éter-rész csak $c_{14}\le@RC14@$ esetén felel meg, a benchmark TAL-csatolással pedig egyetlen pásztázott pont sem. Ha a gravitonhurkok levágása az Einstein-éter EFT erős csatolási skálája, $\Lambda_{ae}=@LAE@$~GeV, akkor $\beta=@BETA@$, @MARGIN@-szor a MICROSCOPE-korlát alatt: a sugárzási sor minden megengedett $c_{14}$ mellett \textbf{megfelel}, kimondott feltevések mellett. A frissített tesztlista @NT@ sorából @NP@ megfelel, @NF@ bukik, @NPAR@ paraméter és @NO@ nyitott. A 2. változat újdonságai. A fel nem oldott csatolt pontok a dipól éter-módus valódi lineáris instabilitásai, amelyeket $c_{123}$ szabályoz. A javasolt éter-benchmark ($c_{14}=5\times10^{-10}$, $c_{123}=4\times10^{-6}$) minden éter-sornak megfelel, a két $\hat\alpha_2$-út éter-részét is beleértve; a benchmark $x$ TAL-csatolással az 1. út továbbra is bukik. Foutch szétcsatolási tétele kiterjed a $\tilde g$-hez csatolt anyagra: elsőrendben a TAL-járulék a $\varphi=0$ megoldáson kiértékelt $S_{\rm TAL}$. Ennek kinematikai tagja egymagában a korlát @R2LO@--@R2HI@-szerese, de a 2. út TAL-sora nyitott marad, amíg az azonos rendű deformációs és éter-válasz tagok nincsenek kiszámolva.

\section{Újdonság és irodalomkeresés}
\label{sec:novelty}
Az alábbi kereséseket 2026. december 14-én futtattuk, mielőtt bármilyen elsőbbségi állítást leírtunk.
\begin{center}\small
\begin{tabular}{P{2.6cm}P{7.2cm}P{5.9cm}}
\toprule
Adatbázis & Lekérdezés / kör & Eredmény \\
\midrule
INSPIRE-HEP & \texttt{refersto:recid:1857836} (Gupta és mtsai 2021 mind az 55 hivatkozója) & címek és kivonatok átnézve; egyik sem számol $\sigma'$-t \\
INSPIRE-HEP & \texttt{refersto:recid:1266694} (Yagi és mtsai 2014 mind a 244 hivatkozója) & egyik sem számol $\sigma'$-t \\
INSPIRE-HEP & \texttt{refersto:recid:752346} (Foster 2007 mind a 110 hivatkozója) & egyik sem számol $\sigma'$-t \\
INSPIRE-HEP szövegkeresés & {\textquotedblleft}derivatives of the sensitivities'', {\textquotedblleft}second-order sensitivity'', {\textquotedblleft}sensitivity derivative'' & csillagra $\sigma'$-számítás nincs \\
arXiv API & \texttt{abs:sensitivity AND abs:aether AND abs:neutron}; \texttt{all:"Einstein-aether" AND all:sensitivities}; \texttt{all:aether AND all:sensitivities AND all:neutron} & 3, 0 és 0 találat (1802.04303, 0706.0704, 1810.07707); egyik sem számol $\sigma'$-t \\
Webes keresőmotor & hét megfogalmazás (sigma prime és érzékenység-derivált; az érzékenység második deriváltja és magányos pulzárok; másodrendű sebességkifejtés; khronometrikus spinprecesszió; 2025--2026-os érzékenységek; Gupta-folytatások) & megtalálta az alább felsorolt előzményeket \\
INSPIRE-HEP szövegkeresés & \texttt{fulltext:\"second-order sensitivity\" and fulltext:aether}; \texttt{fulltext:\"sigma prime\" and fulltext:aether and fulltext:sensitivity} & 0 és 0 találat \\
Crossref & négy bibliográfiai lekérdezés (másodrendű érzékenység / érzékenység-derivált / neutroncsillag-érzékenységek / erős téri $\alpha_2$, mindegyik Einstein-éterrel) & lekérdezésenként az első 20 átnézve; az alább felsoroltakon túl nincs releváns \\
OpenAlex, Semantic Scholar & nyilvános API & HTTP 429 (kéréskorlát); nem kérdeztük le \\
NASA ADS / SciX (böngésző) & absztrakt: {\textquotedblleft}Einstein-aether'' AND {\textquotedblleft}neutron star'' AND sensitivit*; absztrakt: {\textquotedblleft}Einstein-aether'', {\textquotedblleft}second-order'', sensitivity; szöveg: {\textquotedblleft}sigma''', {\textquotedblleft}Einstein-aether'', {\textquotedblleft}neutron star'' & 5 találat (Gupta 2021, Oost 2018, Foster 2007, Will 2018, Schumacher 2022), egyik sem számol neutroncsillag-$\sigma'$-t; 0 találat; az első 20 átnézve, neutroncsillag-$\sigma'$ nincs (Kidnew 2026 fekete lyukakról szól) \\
Google Scholar & böngésző és automatikus lekérdezés & HTTP 403; nem kerestünk benne \\
arXiv API (khronometrikus, másodrend) & absztrakt: khronometric, {\textquotedblleft}neutron star'', sensitivit*; khronometric, {\textquotedblleft}neutron star''; {\textquotedblleft}second order'', sensitivity, aether; {\textquotedblleft}second-order sensitivity'', aether & 0, 3, 0, 0 találat; a 3 (I-Love-Q Ho\v{r}ava-gravitációban, módosított EIH-keret, GW-előrejelzések) nem számol $\sigma'$-t \\
INSPIRE-HEP (khronometrikus, másodrend) & cím és absztrakt: khronometric, {\textquotedblleft}neutron star'', sensitivit*; absztrakt: {\textquotedblleft}second order sensitivity'', aether; szöveg: {\textquotedblleft}second order sensitivity'', {\textquotedblleft}Einstein-aether''; szöveg: khronometric, {\textquotedblleft}neutron star'', sensitivities & 0, 0, 0, 0, 46 találat; a 46-ból az első 15-öt cím alapján átnéztük, egyikben sincs másodrendű érzékenység; nem olvastuk el mind a 46 szöveget \\
\bottomrule
\end{tabular}
\end{center}
Legközelebbi előzmények: Foster (2007) definiálja $\sigma'$-t; Yagi és mtsai (2014) és Gupta és mtsai (2021) $\hat\alpha_2$-t az $A=-\sigma'/(1+\sigma)$ segítségével adják meg, és a magányos pulzár korlátot nem használják, mert $\sigma'$ ismeretlen; Vaglio és mtsai (2026) $\sigma'$-t priorral kezelik; Barausse (2019) elsőrendű érzékenységeket számol Ho\v{r}ava-gravitációban; Kidnew, Kovachik és Sibiryakov (2026) fekete lyukak elsőrendű $\sigma$-ját számolja; Foutch (2026, Zenodo, nem lektorált) erős téri spinprecessziós együtthatót számol khronometrikus és Einstein-éter gravitációra, és kimondja, hogy ez az út megkerüli az érzékenység-deriváltat. \textbf{Ítélet:} tudomásunk szerint ez $\sigma'$ első kiszámítása neutroncsillagokra (Einstein-éter, $c_i$-ben lineáris rend), és az első TAL skalár csatolással. Az ítéletet korlátozzák a le nem kérdezett adatbázisok (ADS, Google Scholar, OpenAlex, Semantic Scholar; az ADS és a Google Scholar kézi, böngészős átnézése még hátravan) és az esetleges közöletlen munka. A számítás nem esett át szakmai lektoráláson; a mellékelt kóddal végzett független reprodukciót szívesen fogadjuk.

\section{Definíciók}
Egy $v^\mu$ négyessebességgel az $u^\mu$ éteren át mozgó test pontrészecske-hatása $S=-\int d\tau\,\mu(\gamma)$, $\gamma=-u_\mu v^\mu$, ahol (Foster 2007; Gupta és mtsai 2021, 15--17. egyenlet)
\begin{equation}
\mu(\gamma)=\tilde m\left[1+\sigma(1-\gamma)+\tfrac12\sigma'(1-\gamma)^2+O\big((1-\gamma)^3\big)\right].
\end{equation}
Legyen $E(p)=m+Q_2p^2+Q_4p^4+\dots$ a nyugvó csillag energiája olyan éterben, amely a végtelenben $p=\gamma v$-vel áramlik. A két kifejtés összevetése adja (S8a, S8b sympy-állítás):
\begin{equation}
\sigma=-\frac{2Q_2}{M},\qquad \sigma'=-\sigma+\frac{8Q_4}{M}.
\end{equation}
Magányos pulzárra ($m_2\to\infty$) Gupta és mtsai (A.14): $\hat\alpha_2=\mathcal E-\mathcal G\,\mathcal A^{(1)}$, ahol $\mathcal A=-\sigma'/(1+\sigma)$ és $\mathcal G=1/(1+\sigma)$; $\mathcal E$ $\alpha_2$-t és $\sigma$-tagokat tartalmaz (a benchmarkra $\mathcal E=@EPART@$, elhanyagolható). Az $|\hat\alpha_2|<1{,}6\times10^{-9}$ korláthoz (Shao és mtsai 2013) a mikrohatás-csomag $|\sigma'|<@SPTOL@$ értéket kívánt.

\section{Módszer}
\textbf{Hatás és rend.} Einstein--Hilbert gravitáció, a $\frac{1}{16\pi G}\int\sqrt{-g}\,K^{\alpha\beta}{}_{\mu\nu}\nabla_\alpha u^\mu\nabla_\beta u^\nu$ étertag $c_1$--$c_4$ csatolásokkal és egységfeltétellel, a TAL skalár $\varphi$ ($\alpha_Y=4\pi x$), és az anyag a $\tilde g=g+(1-e^{-2\varphi})\,u\otimes u$ metrikán. $c_i$-ben és $x$-ben lineáris rendben a metrika az általános relativitáselmélet TOV-megoldása, az éterenergia pedig az éterhatás ezen kiértékelve.

\textbf{Boostolt éter.} A csillag rendszerében az éter dőlése $w=p\,(f(r)\cos\theta,\,-g(r)\sin\theta)$ az ortonormált $(\hat r,\hat\theta)$ bázisban, $f,g\to1$ a végtelenben (egyenletes áramlás) és regularitás a középpontban. Az $E[w]=\frac{1}{16\pi}\int\sqrt{-g}\,K\nabla u\nabla u+\Delta E_{\rm TAL}$ energiát $p$ szerint fejtjük ki; a páratlan rendek pontonként eltűnnek (S1), a szögfüggés egzaktul kiintegrálódik (S1b, S7). A másodrendű rész radiális Lagrange-függvény: $\ell_2=\tfrac12 y_1^{T}Ay_1+y_1^{T}By_0+\tfrac12y_0^{T}Cy_0$, $y_0=(f,g)$, $y_1=y_0'$, $A$ diagonális (S10, S11; S4a--S4c adja a $\tfrac23c_{123}e^{-\lambda}$ és $\tfrac43c_1e^{-\lambda}$ gradiens-együtthatót). Euler--Lagrange-egyenleteit Hamilton-rendszerként integráljuk $(f,g,P_f,P_g)$-ben, és $Q_2=\tfrac12[y_0\cdot P]$ a határokon. A negyedrendű együttható $Q_4=q_4[W_1]$ az elsőrendű megoldáson: az $O(p^3)$ térkorrekcióval vett kereszttag eltűnik, mert $W_1$ rögzített távoli adatok mellett stacionárius $\ell_2$-re (2n+1 szabály); ezt az alábbi véges boostos módszer függetlenül ellenőrzi.

\textbf{TAL-tag.} A $\tilde g$-n lévő anyag a dőlt éterben $O(\varphi)$-ben egzaktul $\Delta E_{\rm TAL}=-\int(\varepsilon+P)\,\varphi\,|w|^2\,dV$-t ad (S6), ahol $(r^2e^{(\nu-\lambda)/2}\varphi')'=-\alpha_Y r^2e^{(\nu+\lambda)/2}\varepsilon$, a külső megoldás $Q/r$ (S9, S9b).

\textbf{Három numerikus módszer.} (i) Szuperpozíciós lövés (két belső és három külső megoldás illesztése $R$-nél; DOP853, rtol $10^{-11}$); (ii) kollokációs peremérték-megoldó (\texttt{solve\_bvp}, csak éter); (iii) a ki nem fejtett energiafunkcionál végeselemes minimalizálása $\ln r$-ben, véges $p=0{,}1$--$0{,}4$ boostoknál, Gauss--Legendre szögkvadratúrával, komplex lépéses gradienssel és Newton-iterációval, majd $E(p)$ polinomillesztése $p^2$-ben. A (iii) módszer sem a $p$-kifejtést, sem a 2n+1 szabályt nem használja. A külső határ $r_{\rm out}=10^5R$ és $10^6R$, ezekből extrapolálunk (hiba $\propto R/r_{\rm out}$).

\section{Szimbolikus ellenőrzés}
@NCORE@ állítás a kifejtésre és @NWEAK@ a gyenge térre, összesen @NASS@, mind igaz (\texttt{sp\_core.py}, \texttt{sp\_weak.py}; minden \texttt{--check} és \texttt{--unit-test} futtatja őket):
{\footnotesize\begin{multicols}{2}\begin{itemize}\setlength\itemsep{0pt}
@TAB_SYM@
\end{itemize}\end{multicols}}

\section{Gyenge téri határ (analitikus, ez a munka)}
A radiális egyenleteket a kompaktságban első rendig kifejtve (egyenletes és Tolman VII profil, $c_{13}=0$), $\Omega$ newtoni kötési energiával:
\begin{align}
\sigma_{\rm wf}&=-\frac{c_{14}(c_{14}+11c_2)}{3c_2}\,\frac{\Omega}{M}=\Big(\alpha_1-\frac{2\alpha_2}{3}\Big)\frac{\Omega}{M},\\
\sigma'_{\rm wf}&=\frac{c_{14}\,(227c_2^2+61c_{14}c_2+12c_{14}^2)}{15\,c_2^2}\,\frac{\Omega}{M}\\ &=-\frac{\alpha_1}{60}\,(227+61y+12y^2)\frac{\Omega}{M},\qquad y=\frac{c_{14}}{c_2}.
\end{align}
Az első sor Foster eredménye (W8). Mindkettő profilfüggetlen $\Omega/M$-re vetítve (W7), és nincs bennük logaritmus (W5). Mivel $12y^2+61y+227$ diszkriminánsa negatív ($61^2-4\cdot12\cdot227=-7175$), $\sigma'_{\rm wf}\neq0$, ha $c_{14}\neq0$: gyenge térben $c_2$ semmilyen választása nem oltja ki $\sigma'$-t, ellentétben $\alpha_2$-vel. A TAL-tag járuléka $\sigma_T=-4x\,\Omega/M$ és $\sigma'_T=-\sigma_T$ (W12). Neutroncsillagokra az erős téri $\sigma'$ e képletnél kisebb, a szorzó @SPRATIO@ (\ref{tab:ns}.~táblázat).

\section{Ellenőrzés}
\textbf{Gyenge tér és Gupta és mtsai 80. egyenlete.} $C=0{,}001$--$0{,}02$ kompaktságú Tolman VII csillagokat számoltunk a (iii) módszerrel három csatolás-készletre (\ref{tab:val}.~táblázat). $\sigma=aC+bC^2+cC^3+\dots$ alakban az illesztett vezető együtthatók az analitikus $a$-t $@AMAX@$, $\sigma'$ esetén $a'$-t $@APMAX@$ pontossággal adják vissza. A $C^2$-es $b$ együttható Gupta és mtsai 80. egyenletét $@BMAX@$ pontossággal reprodukálja (V1: $@BV1@$, szemben $@BG1@$-gyel).

\textbf{A $b$-sodródás és a $C\ln C$ próba.} Korábbi, egyetlen $r_{\rm out}$-os $b$-becslések csökkenő $C$-vel sodródtak. Ha $\sigma$ relatív levágási hibája, $\epsilon$, nem függ $C$-től, a $\hat b=(\sigma/C-a)/C$ becslő $\epsilon a/C$-vel tolódik el, ami kis $C$-nél nő, és logaritmikus tagot utánoz. Az $r_{\rm out}$-beli extrapoláció után a sodródás eltűnik: a $b+cC+dC^2$ illesztés maradékai legfeljebb $@BRES@$, és egy explicit $C\ln C$ tagos illesztés logaritmikus együtthatója legfeljebb $b$ $@LOGREL@$-szerese (V1: $@LOGV1@$). $C\ln C$ tag nincs, összhangban a W5 állítással és a 80. egyenlettel.
\begin{table}[h]\centering\footnotesize\setlength{\tabcolsep}{1.5pt}
\caption{Tolman VII ellenőrzés ((iii) módszer, $r_{\rm out}$-ban extrapolálva). A relatív eltérés numerikus/referencia $-1$; $\ell$ a $C\ln C$ együtthatója szabad illesztésben.}\label{tab:val}
\begin{tabular}{lccccccccc}
\toprule
készlet & $\alpha_1$ & $\alpha_2$ & $c_\omega$ & $a$ eltér. & $a'$ eltér. & $b$ illesztés & $b$ (80) & $b$ eltér. & $\ell/b$\\
\midrule
@TAB_VAL@
\bottomrule
\end{tabular}
\end{table}

\textbf{A $C^3$-es együttható (eldöntve).} Gupta és mtsai 82. egyenlete a 80. egyenlet a 81. egyenlettel átírva: a 82. egyenlet $C^3$-es együtthatója $a\,k-\tfrac{343}{125}\,s_3^{(80)}$, ahol $a=\tfrac5{21}(-3\alpha_1+2\alpha_2)$ és $k=\tfrac{35819}{85800}\alpha_1$ (a 82. egyenlet nevezője $1801079280\times125/343=656370000$). Egy sympy-számítás (\texttt{gaps\_2026-12-14/c3\_reading.py}) szerint ez az azonosság tagonként csak a $4\alpha_1^2$ előtényezővel és a $16\alpha_1^2\alpha_2(\dots)$ előtti plusz előjellel áll fenn; a szedett $(4\alpha_1)^2$ ellentmond a 82. egyenletnek. Az illesztések ezt megerősítik (\ref{tab:c3}.~táblázat): a V2 készlet eltérése @C3V2@ (illesztési szórás @C3V2S@), szemben a $(4\alpha_1)^2$ @C3VSQ@ értékével; a V1 készleté @C3V1@ (szórás @C3V1S@), szemben a mínusz előjel @C3VMI@ értékével; a V4 készlet (szórás @C3V4S@) nem dönt. A $C^3$-es tag nem lép be $\sigma'$-be és egyetlen neutroncsillag-számba sem.
\begin{table}[h]\centering\small
\caption{$\sigma$ $C^3$-es együtthatója: illesztés Gupta és mtsai 80. egyenletének négy olvasatával szemben (illesztés/olvasat $-1$).}\label{tab:c3}
\begin{tabular}{lcccccc}
\toprule
készlet & illesztés & ahogy szedve & $(4\alpha_1)^2$, $-$ & $(4\alpha_1)^2$, $+$ & $4\alpha_1^2$, $-$ & $4\alpha_1^2$, $+$\\
\midrule
@TAB_C3@
\bottomrule
\end{tabular}
\end{table}

\textbf{TAL-tag és a kis-$C$ eltérés.} A V1 készletre a benchmark $x$-szel $\sigma$ TAL-növekménye $C=0{,}002$-nél @TALD1@\,\%-kal, $C=0{,}005$-nél @TALD2@\,\%-kal marad el az analitikus $-4x\Omega/M$-től. A két eltérés aránya @TALRAT@; $C$-ben lineáris eltérés @RLIN@-et, $C\ln C$ eltérés @RLOG@-et adna. Az eltérés tehát a szokásos $O(C)$ relatív korrekció, nem logaritmus; $C\to0$-ra lineárisan extrapolálva a növekmény az analitikus érték $@TALQ0@$-szorosa, és $\sigma'_T/\sigma_T\to@TALQ@$ (analitikusan $-1$). \textbf{Határozott válasz:} sem a $b$ korábbi 2--3\,\%-os sodródása (külső határ okozta levágási műtermék, amelyet az $r_{\rm out}$-extrapoláció eltüntet), sem ez az eltérés nem $C\ln C$ tag.

\begin{figure}[h]\centering\includegraphics[width=\linewidth]{fig2_validation_HU.png}
\caption{Balra: $(\sigma/C-a)/C$ a három csatolás-készletre, lineáris illesztéssel; csillag: Gupta és mtsai 80. egyenlete. Jobbra: $\sigma'/C$; csillag: analitikus gyenge téri határ.}\end{figure}
\FloatBarrier

\section{Eredmények neutroncsillagokra}
A mikrohatás-csomag benchmark csatolásai: $c_1=5\times10^{-6}$, $c_2=4{,}001032\times10^{-6}$, $c_3=-4{,}9999999995\times10^{-6}$, $c_4=-10^{-6}$ ($c_{14}=4\times10^{-6}$, $c_{13}=5\times10^{-16}$), $x=3{,}7397\times10^{-6}$. SLy, 1,4 naptömeg ($R=@R14@$~km, $C=@C14V@$): csak éter $\sigma=@S14A@$, $\sigma'=@SP14A@$; éter + TAL $\sigma=@S14@$, $\sigma'=@SP14@$. Az összes csillagon $\sigma'$ (éter + TAL) a $[@SPLO@,\,@SPHI@]$, $\sigma'$ (csak éter) a $[@SPALO@,\,@SPAHI@]$ tartományba esik; mindenütt negatív, és gyengén függ a kompaktságtól.
{\small\setlength{\tabcolsep}{4pt}
\begin{longtable}{lcccccccc}
\caption{Mind a(z) @NSTARS@ csillag érzékenységei ($r_{\rm out}$-ban extrapolált értékek; az extrapoláció legnagyobb hatása $@RICH@$). Utolsó oszlop: gyenge téri képlet ugyanannak a csillagnak a newtoni $\Omega/M$ értékével.}\label{tab:ns}\\
\toprule
EOS & $M/M_\odot$ & $R$ [km] & $C$ & $\sigma$ (éter) & $\sigma'$ (éter) & $\sigma$ (+TAL) & $\sigma'$ (+TAL) & $\sigma'_{\rm wf}$ \\
\midrule\endfirsthead
\toprule
EOS & $M/M_\odot$ & $R$ [km] & $C$ & $\sigma$ (éter) & $\sigma'$ (éter) & $\sigma$ (+TAL) & $\sigma'$ (+TAL) & $\sigma'_{\rm wf}$ \\
\midrule\endhead
@TAB_NS@
\bottomrule
\end{longtable}}
\begin{figure}[h]\centering\includegraphics[width=\linewidth]{fig1_sigma_prime_HU.png}
\caption{Balra: $|\sigma'|$ a kompaktság függvényében (folytonos: éter + TAL; szaggatott: csak éter) és az $|\hat\alpha_2|<1{,}6\times10^{-9}$-hez szükséges érték (pontozott). Jobbra: $\sigma$.}\end{figure}
\FloatBarrier

\section{Független módszerek és konvergencia}
1,4 naptömegnél minden EOS-ra a három módszer $\sigma'$-ben $@MDIFFA@$ (éter) és $@MDIFFC@$ (éter + TAL), $\sigma$-ban $@MSIG@$ pontossággal egyezik (\ref{tab:meth}.~táblázat). A belső sugár, az integrátor-tolerancia, az integrátor (explicit DOP853 kontra implicit Radau), az elemszám, a boostkészlet és a szögkvadratúra változtatása $\sigma'$-t legfeljebb $@CONV@$-del mozdítja (\ref{tab:conv}.~táblázat, \ref{fig:conv}.~ábra).
\begin{table}[h]\centering\small
\caption{$\sigma'$ 1,4 naptömegnél a három módszerrel ($r_{\rm out}=10^5R$).}\label{tab:meth}
\begin{tabular}{llcccc}
\toprule
EOS & változat & lövés & kollokációs BVP & véges boost (FD) & legnagyobb rel.\ eltérés\\
\midrule
@TAB_METH@
\bottomrule
\end{tabular}
\end{table}
\begin{table}[h]\centering\small
\caption{Konvergencia, SLy 1,4 naptömeg, éter + TAL.}\label{tab:conv}
\begin{tabular}{P{6.0cm}cccc}
\toprule
eset & $\sigma$ & $\sigma'$ & rel.\ eltér.\ $\sigma$ & rel.\ eltér.\ $\sigma'$\\
\midrule
@TAB_CONV@
\bottomrule
\end{tabular}
\end{table}
\begin{figure}[h]\centering\includegraphics[width=0.85\linewidth]{fig3_methods_HU.png}
\caption{$\sigma'$ relatív eltérése a referenciafutástól minden konvergencia-esetre.}\label{fig:conv}\end{figure}
\FloatBarrier

\section{Hibakeret és korlátok}
\begin{itemize}\setlength\itemsep{1pt}
\item Numerikus: módszerek közti szórás $\le@MDIFF@$, konvergencia $\le@CONV@$, külső határ extrapolációja $\le@RICH@$ (relatív). $\sigma'$ numerikus bizonytalanságaként $3\times10^{-4}$ relatív értéket adunk meg.
\item Csatolásbeli csonkolás: a számolt tagokhoz képest $c_i$ és $x$ rendű (kb. $10^{-5}$) tagokat elhagyunk.
\item Állapotegyenlet: a hat EOS közti szórás rögzített tömegnél fizikai, nem hiba; a \ref{tab:ns}.~táblázat mutatja (az összes csillagon $\sigma'$-ben kb. 15\,\%).
\item Korlátok: nem forgó, hideg csillagok általános relativitáselméleti háttéren; szakaszonként politróp EOS-illesztések; $c_i$-ben és $x$-ben lineáris rend; a \ref{sec:a2}.~szakasz magányos pulzár megfeleltetése feltevés; a 80. egyenlet $C^3$-es tagja nincs eldöntve.
\end{itemize}
E bizonytalanságok egyike sem esik három nagyságrenden belül ahhoz, hogy az $\hat\alpha_2$ ítéletet megváltoztassa.

\section{Az erős téri $\hat\alpha_2$ sor}\label{sec:a2}
\textbf{1. út: Gupta és mtsai (A.14), $m_2\to\infty$ (számolva).} A számolt $\sigma$ és $\sigma'$ értékekkel $\hat\alpha_2\in[@A2LO@,\,@A2HI@]$ az összes csillagon (éter + TAL; SLy 1,4: $@A2SLY@$), csak éterrel $[@A2ALO@,\,@A2AHI@]$. A legkisebb arány az $1{,}6\times10^{-9}$ korláthoz @A2FAC@. \textbf{Státusz: bukik.} Az $1{,}8\times10^{-4}$ pályakorláthoz (Shao és Wex 2012) a legnagyobb arány $@A2ORB@$: megfelel.

\textbf{Áthangolhatók-e a csatolások?} Minden éter-csatolást $k$-val skálázva (\ref{fig:tune}.~ábra): TAL nélkül a sor csak $k\le@KMAXA@$, azaz $c_{14}\le@C14MAXA@$ esetén felel meg. A TAL-rész egymagában $@TINCLO@$--$@TINCHI@$ járulékot ad $|\hat\alpha_2|$-höz a benchmark éterpontban, ami $x\le@XMAXT@$-t ($\alpha_Y\le@AYMAXT@$) kívánna. A két rész kioltása csillagonként létezik, de EOS-tól és tömegtől függően @KSLO@ és @KSHI@ közötti $k$-nál (szórás @KSPR@\,\%); a legjobb közös érték, $k=@KBEST@$, mellett $|\hat\alpha_2|=@A2BEST@$ marad, a korlát @A2BESTF@-szorosa. Az éter-csatolások semmilyen $k\in[@KLO@,@KHI@]$ skálázása nem menti meg a benchmark $x$-et.

\textbf{2. út: spinprecesszió (külső).} Shao és mtsai (2013) korlátja két magányos milliszekundumos pulzár profiljának spinprecessziós változása hiányából származik; ez más megfigyelhető, mint az (A.14) pályamennyiség. Foutch (2026, nem lektorált) ezt $\hat\alpha_2^{\rm spin}=\eta F(x,C)$ alakban számolja, $\eta=c_{14}$; az $x\simeq1$ egyenesen (benchmarkunkban $x=c_{14}/c_2=@XBEN@$) $F=@FLO@$ és $@FHI@$ között van $C=0{,}1318$--$0{,}2024$ esetén (n = 1 politrópok). $\eta=4\times10^{-6}$ mellett ez $\hat\alpha_2^{\rm spin}=@SPA2LO@$ és $@SPA2HI@$ közötti értéket ad, a korlát @SPINLO@--@SPINHI@-szeresét; megfeleléshez $\eta<@ETAMAX@$ kellene (a benchmarknál @ETAR@-szor kisebb). A javasolt éter-benchmarkon ($\eta=5\times10^{-10}$, \ref{sec:bench}.~szakasz) az éter-rész legfeljebb @R2AENEW@, a korlát @R2AENEWF@-szerese. A TAL-részt a \ref{sec:route2}.~szakasz tárgyalja. \textbf{Az éter-rész státusza:} a régi benchmarkon bukik, a javasolt éter-benchmarkon megfelel (Foutch khronometrikus $F$-je, lásd \ref{sec:route2}.~szakasz).

\textbf{Ítélet.} A régi benchmarkon mindkét út bukik. A javasolt éter-benchmarkon (\ref{sec:bench}.~szakasz) az éter-rész mindkét úton megfelel (1. út: @R1ANLO@ és @R1ANHI@ között, tartalék @R1AMARG@), a benchmark $x$ TAL-csatolással viszont az 1. út @R1CNLO@ és @R1CNHI@ közötti értéket ad, a korlát @R1NEWLO@--@R1NEWHI@-szeresét: \textbf{bukik}. Az 1. út egy spinprecessziós korlátot az (A.14) pályakifejezésre képez le. A TAL-ra kiterjesztett 2. út (\ref{sec:route2}.~szakasz) \textbf{nyitott}: a kiszámolt kinematikai tag egymagában a korlát @R2LO@--@R2HI@-szerese, de két azonos rendű tag nincs kiszámolva.

\textbf{Megfelelő tartomány (mindkét út).} Mivel a régi benchmark bukik, $\hat\alpha_2$-t végigpásztáztuk a $c_{14}\in\{10^{-8},10^{-7},10^{-6},4\times10^{-6},2{,}5\times10^{-5}\}$, $y=c_{14}/c_2\in\{0{,}3;1;3\}$ és $c_1\in\{3{,}6;5\}\times10^{-6}$ értékeken (a $3{,}544\times10^{-6}$ dőlés-stabilitási minimumon vagy felette), $c_{13}=0$ mellett, öt csillagra (H4 1,2; SLy 1,2, 1,4, 1,6, 2,0 naptömeg), @RNP@ pontban (\ref{fig:region}.~ábra, \texttt{region\_scan.py}), a \ref{sec:stab}.~szakasz Ritz-féle végeselem-módszerével pedig $c_{14}=10^{-9}$-ig. A $c_{14}>c_1$ pontokban a spin-1 módus fénynél lassabb, ezeket a Cserenkov-feltétel kizárja (szürke sáv és keresztek); @RNS@ pont marad. \emph{Éter-rész:} $|\hat\alpha_2|/c_{14}$ @RSLO@ és @RSHI@ között van, $c_1$-től független és $y$-tól alig függ, így az 1. út $c_{14}\le@RC14@$ esetén, a 2. út (Foutch 2026) $x\simeq1$ mellett $c_{14}<@ETAMAX@$, $x\ll1$ mellett $<@RETAS@$ esetén felel meg. \emph{A benchmark $x$ TAL-csatolással:} azok a pontok, amelyeket a lövéses módszer nem tudott feloldani, nem numerikus hibák: ott a dipól éter-módus másodrendű energiájának 1--@MORSEMAX@ negatív sajátértéke van (\ref{sec:stab}.~szakasz), a sztatikus csillag nyeregpont, és $\sigma$-nak nincs fizikai értelme. A végeselemes pásztázás mind a(z) @NCPLST@ lineárisan stabil pontjában a csatolt $|\hat\alpha_2|$ legrosszabb értéke legalább @CPLMIN@ (\ref{fig:cpl}.~ábra). \textbf{Válasz:} az éter-szektor megfelel, ha $c_{13}=0$, $c_{14}\le@RC14@$, $c_{14}\le c_1$, $c_1\ge3{,}544\times10^{-6}$ és $c_{123}$ a kritikus értéke felett van (az öt csillagra legfeljebb @CRITMAX@); a \ref{sec:bench}.~szakasz javasolt éter-benchmarkja ebben a tartományban van. A benchmark $x$ TAL-csatolással egyetlen stabil pont sem felel meg az 1. úton; ehhez $x\le@XMAXR1@$ ($\alpha_Y\le@AYMAXR1@$) kellene, messze a MORE TAL-tesztelési tartománya alatt.
\begin{figure}[h]\centering\includegraphics[width=0.8\linewidth]{fig6_alpha2hat_region_HU.png}
\caption{A legnagyobb $|\hat\alpha_2|$ öt csillagon $c_{14}$ függvényében. Folytonos: 1. út, csak éter (három $c_{14}/c_2$ érték; négyzetek: $c_1=3{,}6\times10^{-6}$; vastag szürke: Ritz-végeselem $10^{-9}$-ig); pontozott rombuszok: 1. út TAL-lal, lineárisan stabil pontokon; háromszögek: a csatolt feladatnak negatív módusa van (nincs érték); szürke sáv és keresztek: $c_{14}>c_1$ miatt kizárva; szaggatott: 2. út éter-része; csillag: javasolt éter-benchmark; piros: korlát.}\label{fig:region}\end{figure}
\begin{figure}[h]\centering\includegraphics[width=0.8\linewidth]{fig5_alpha2hat_scaling_HU.png}
\caption{A legnagyobb $|\hat\alpha_2|$ (1. út) az összes csillagon, ha minden éter-csatolást $k$-val skálázunk; folytonos: a benchmark TAL-csatolással, szaggatott: csak éter.}\label{fig:tune}\end{figure}
\FloatBarrier

\section{A csatolt dipól-feladat stabilitása}\label{sec:stab}
A dipól ($l=1$) éter-módus $E_2[W]=\int l_2\,dr$ másodrendű energiája kvadratikus forma; a távol $W\to1$ sztatikus megoldás csak akkor minimum, ha ez a forma pozitív definit a középpontban reguláris, $r_{\rm out}$-ban eltűnő perturbációkon. Két független próbát használtunk (\texttt{gaps\_2026-12-14/stab.py}): a Hesse-mátrix tehetetlenségét lineáris Ritz-végeselemekkel $\ln r$-ben és Gauss-kvadratúrával (Sylvester tehetetlenségi tétele szerint a negatív sajátértékek száma nem függ a bázistól), valamint az Euler--Lagrange-rendszer Jacobi-konjugált pontjainak számát (a középpontból induló reguláris megoldások, QR-újraortonormálás). A Jacobi-szám és a Morse-index minden ellenőrzött pontban egyezik (@JACOBI@). Mivel $H=H_{ae}+k_TH_T$ a $k_T=x/x_{\rm bench}$ TAL-erősségben lineáris, a kritikus erősség egy általánosított sajátérték-feladatból adódik: $k_T^*=1/\max{\rm eig}(-H_T,H_{ae})$.

Eredmények. (i) Minden pontnak, amelyet a lövéses módszer nem tudott feloldani, 1--@MORSEMAX@ negatív módusa van, és a korábbi feloldási kritérium @MORSEAGREE@ sebesség szerint megengedett pontban egyezik a Morse-indexszel. (ii) A szabályozó paraméter $c_{123}$ ($c_{13}=0$ mellett $=c_2$), nem $c_{14}$: a benchmark $x$, $c_{14}=10^{-9}$ és $c_1=5\times10^{-6}$ mellett a kritikus érték @CRITTAB@ (\ref{fig:stab}.~ábra), $c_1$-től és $c_{14}$-től alig függ. (iii) $c_{123}=4\times10^{-6}$ mellett az öt csillag legkisebb $k_T^*$ értéke @KTNEW@ (javasolt benchmark) és @KTOLD@ (régi benchmark), tehát mindkettő lineárisan stabil. $c_{14}>0$ esetén az éter kinetikus energiája pozitív, így egy negatív sztatikus módus lineáris instabilitás; a növekedési rátát nem számoltuk ki. A Ritz-módszer $\sigma$-t és $\sigma'$-t is adja; a régi benchmarkon (SLy 1,4) a lövéses módszerrel $\sigma$-ban $1{,}3\times10^{-4}$, $\sigma'$-ben $2\times10^{-5}$ pontossággal egyezik. Ezzel megismételtük a csatolt pásztázást $c_{14}=10^{-9}$ és $4\times10^{-6}$ között, $c_2\in\{1,2,4,10,25\}\times10^{-6}$, $c_1\in\{3{,}6;5\}\times10^{-6}$ mellett (@NCPL@ pont, ebből @NCPLST@ lineárisan stabil): a csatolt $|\hat\alpha_2|$ legrosszabb értékének minimuma @CPLMIN@ (\ref{fig:cpl}.~ábra); $c_{123}^*$ közelében a csatolt érték felerősödik ($c_2=10^{-6}$ mellett legfeljebb @CPLAMP@).
\begin{figure}[h]\centering\includegraphics[width=0.78\linewidth]{fig7_stability_HU.png}
\caption{A csatolt dipól-feladat stabilitása: Morse-index és kritikus $c_{123}$ öt csillagra (Hesse-tehetetlenség, Ritz-végeselem; Jacobi-konjugált pontokkal megerősítve).}\label{fig:stab}\end{figure}
\begin{figure}[h]\centering\includegraphics[width=0.78\linewidth]{fig8_alpha2hat_coupled_HU.png}
\caption{A csatolt $|\hat\alpha_2|$ legrosszabb értéke (1. út, öt csillag) a végeselemes pásztázás lineárisan stabil pontjain, $c_{14}$ függvényében több $c_2$-re; piros: $1{,}6\times10^{-9}$ korlát.}\label{fig:cpl}\end{figure}
\FloatBarrier

\section{Az éter-benchmarkok egymás mellett}\label{sec:bench}
A mikrohatás-csomag régi benchmarkját és a javasolt éter-benchmarkot ($c_1=5\times10^{-6}$, $c_2=4\times10^{-6}$, $c_3=-5\times10^{-6}$, $c_4=-4{,}9995\times10^{-6}$; $c_{14}=5\times10^{-10}$, $c_{13}=0$) egymás mellett mutatjuk (\ref{tab:bench}.~táblázat, \texttt{gaps\_2026-12-14/bench\_compare.py}). A TAL skalár szektor ($x$, $\alpha_Y$) változatlan. A gyenge téri sorok a mikrohatás-csomag egzakt Foster--Jacobson-kifejezéseit használják; a $\mathrm{d}c_2$ sorokat a csomag $c_2=c_{14}/(1-2c_{14})+\mathrm{d}c_2$ relációjával számoltuk újra, és a régi pontban az újraszámolás visszaadja a tárolt értékeket. Az új pontban minden $c_2$-re $|\alpha_2|\le@A2MAXNEW@$, messze minden $\alpha_2$-korlát alatt, így egyik korlát sem szűkíti $\mathrm{d}c_2$-t (az ablak korlátlan). Az erős téri sorok ugyanazt az öt csillagot használják, mint a \ref{sec:stab}.~szakasz ($\hat\alpha_1$: a \ref{sec:a2}.~szakasz hat EOS-os tartományai).
{\footnotesize\begin{longtable}{p{4.6cm}p{3.7cm}p{3.7cm}p{1.3cm}p{1.3cm}}
\caption{A régi benchmark és a javasolt éter-benchmark soronként.}\label{tab:bench}\\
\toprule Sor & régi benchmark & javasolt benchmark & régi & javasolt \\ \midrule\endhead
@TAB_BENCH@
\bottomrule\end{longtable}}

\section{A 2. út kiterjesztése a TAL-ra}\label{sec:route2}
\textbf{Definíció.} Foutch normálását használjuk: $\hat\alpha_2^{\rm spin}\equiv(2/T_{\rm rot})\,\partial L_{\rm PF}/\partial(\hat s\cdot\mathbf v)^2$, $T_{\rm rot}=\tfrac12I\Omega^2$, amely Will konvenciójában visszaadja Shao és mtsai (2013) (5) egyenletét. Egy $L(\psi)=-\mathcal K\,\Omega^2w^2\cos^2\psi$ orientációs energia így $\hat\alpha_2^{\rm spin}=-4\mathcal K/I$ értéket ad.

\textbf{Tétel (a TAL-csatolásban elsőrendben).} Csatolódjon az anyag a $\tilde g=g+(1-e^{-2\varphi})\,u\otimes u$ metrikához, és legyen $q_0$ a $\varphi=0$ melletti stacionárius megoldás (forgó, boostolt ÁR-csillag az éter- vagy khronon-konfigurációjával). Ekkor
\[\hat\alpha_2^{\rm spin}=\hat\alpha_2^{\rm spin}\big|_{\varphi=0}+\hat\alpha_{2,\rm TAL}^{(1)}+O(\varphi^2),\qquad \hat\alpha_{2,\rm TAL}^{(1)}=\frac2{T_{\rm rot}}\frac{\partial\bar L_{\rm TAL}[q_0]}{\partial(\hat s\cdot\mathbf v)^2},\]
ahol $\bar L_{\rm TAL}$ az $S_{\rm TAL}=\int\sqrt{-g}\,\varphi\,[(\varepsilon+P)\gamma_{\rm rel}^2-P]\,d^4x$ hatás Lagrange-függvényének időátlaga és $\gamma_{\rm rel}=-u\cdot v$. Khronometrikus esetben $\hat\alpha_2^{\rm spin}|_{\varphi=0}=\eta F(x,C)+O(\eta^2)$ (Foutch szétcsatolási tétele); a khrononra ható TAL-forrás a foliációt csak $O(\varphi)$-ben, a $\lambda$-szektor energiáját csak $O(\varphi^2/(\lambda-1))$-ben változtatja meg, így a szétcsatolás $\varphi$-ben elsőrendben megmarad.

\textbf{A bizonyítás lépései} (R1--R8 sympy-állítások a \texttt{route2\_tal.py} fájlban). R1: az anyag hatásának elsőrendű kifejtése $\delta g=(1-e^{-2\varphi})uu$-ban $S_{\rm TAL}$. R2: $\gamma_{\rm rel}=\gamma_a\gamma_u(1-\mathbf a\cdot\mathbf u)$ egzaktul. R3: együttmozgó éterre $\gamma_{\rm rel}=1$, tehát nincs orientációfüggés. R4: egy stacionárius hatás elsőrendű változása a perturbáció a perturbálatlan megoldáson kiértékelve, így a TAL okozta metrika-, anyag-, éter- és fóliáció-változás $O(\varphi)$-ben nem lép be. R5: a lineáris skalár szektorban a héjon vett érték változása $\int\varphi_0\,\delta J$, tehát $\varphi$ a csillag sztatikus tere. R6: az éterre ható TAL-erő eltűnik, ha az éter együtt mozog az anyaggal. R7: a szögátlagok $\langle(\mathbf w\cdot\mathbf n)^2(1-(\hat s\cdot\mathbf n)^2)\rangle=\tfrac13-\tfrac{1+2\cos^2\psi}{15}$ és $\langle(\mathbf w\cdot(\hat s\times\mathbf n))^2\rangle=\tfrac13\sin^2\psi$. R8: az $\mathbf a=-[g\,\mathbf w+(f-g)(\mathbf w\cdot\mathbf n)\mathbf n]$ dipólprofilra és merev forgásra $\gamma_{\rm rel}^2$ orientációfüggő része $O(w^2\Omega^2)$-ben $-\cos^2\psi\,r^2[\tfrac2{15}(f^2-g^2)+\tfrac13g^2]$.

\textbf{Mi lép be.} $O(\varphi\,w^2\Omega^2)$-ben $\hat\alpha^{(1)}_{2,\rm TAL}$ három tag összege. (a) A kinematikai tag: az anyag a boostolt csillag sztatikus $(f,g)$ éterprofilján forog át:
\[\hat\alpha^{(1)}_{2,\rm kin}=-\frac{4}{I}\int_0^R4\pi\,e^{(\nu+\lambda)/2}r^2\,(\varepsilon+P)\,\varphi\,e^{-\nu}\frac{\tilde\Omega^2}{\Omega^2}\,r^2\Big[\tfrac2{15}(f^2-g^2)+\tfrac13g^2\Big]dr,\]
ahol $\tilde\Omega=\Omega$, ha az éter a sztatikus megfigyelőkhöz képest nyugszik, és $\tilde\Omega=\varpi=\Omega-\omega$, ha a zérus impulzusmomentumú megfigyelőkhöz (ZAMO) képest; a két választás közrefogja az éter forgási válaszát. (b) A deformációs tag: $\sqrt{-g}\,\varphi(\varepsilon+P)$ $O(\Omega^2)$ rendű $l=2$ változása $(f^2-g^2)$-tel súlyozva. (c) Az éter-válasz tagjai: az éterprofil $O(w\Omega)$ és $O(w\Omega^2)$ rendű változása a forgó, deformált csillagban. Az (a) tagot itt kiszámoltuk, a (b) és (c) tagot nem.

\textbf{Számok.} Az (a) tagot Hartle--Thorne $O(\Omega)$ csillagokon (keretelhúzás $\omega$, $I=J/\Omega$) értékeltük ki mindkét benchmark $\varphi=0$ éterprofiljával, hat EOS-ra 1,2, 1,4, 1,6 és 2,0 naptömegnél, @NR2@ esetben (\ref{tab:r2}.~táblázat, \ref{fig:r2}.~ábra). Ellenőrzés: $I$ Breu \& Rezzolla (2016) univerzális illesztésével @IBR@, Lattimer \& Schutz (2005) relációjával @ILS@ pontossággal egyezik; az egzakt $\gamma_{\rm rel}^2$ közvetlen háromdimenziós kvadratúrája (2. módszer) a radiális képlettel (1. módszer) @M12@ pontossággal egyezik, és a tiszta $\cos^2\psi$ alakot adja; Tolman VII csillagokra az egyenletes éterű gyenge téri $-2\langle\varphi\rangle$ értékhez vett arány @WFTAB@ (arány, $C$), és $C\to0$-ra @WF0@-ra extrapolál; az ÁR-határ ($\varphi\to0$) nullát ad. Eredmény: $\hat\alpha^{(1)}_{2,\rm kin}$ @R2OLDLO@ és @R2OLDHI@ között (régi benchmark), illetve @R2NEWLO@ és @R2NEWHI@ között (javasolt benchmark), azaz a $1{,}6\times10^{-9}$ korlát @R2LO@--@R2HI@-szerese.
{\footnotesize\begin{longtable}{llrrrrrr}
\caption{A 2. út kinematikai TAL-tagja. st: az éter a sztatikus megfigyelőkhöz képest nyugszik; Z: a ZAMO-khoz képest; $\bar I=I/M^3$.}\label{tab:r2}\\
\toprule EOS & $M/M_\odot$ & $C$ & $\bar I$ & régi, st & régi, Z & javasolt, st & javasolt, Z \\ \midrule\endhead
@TAB_R2@
\bottomrule\end{longtable}}
\begin{figure}[h]\centering\includegraphics[width=0.78\linewidth]{fig9_route2_tal_HU.png}
\caption{A 2. út kinematikai TAL-tagja a kompaktság függvényében mindkét benchmarkra (teli: sztatikus megfigyelők, üres: ZAMO-k), a korlát és Foutch éter-része a régi benchmarkon.}\label{fig:r2}\end{figure}

\textbf{Összevetés Foutch $F$-jével.} Az elsőrendű TAL-tag nem tartalmazza az $\eta F$ éter-részt, és éterünkben $c_1\ge3{,}544\times10^{-6}$. Foutch $F$-je khronometrikus (hiperfelületre merőleges éter, nincs $c_1$-szektor), a $c_1\to0$ határ pedig itt nem érhető el, mert sérti a dőlés-sort és a spin-1 sebességfeltételt. Ezért az itt kiszámolt mennyiségekkel az $F$-táblázatával közvetlen összevetés nem végezhető el; a 2. út éter-részét a táblázatából vesszük (\ref{sec:a2}.~szakasz).

\textbf{Ítélet az \texttt{a2hat\_spin\_route2\_TAL} sorra: nyitott.} Ok: a (b) és (c) tag a gyenge téri számolásban az (a)-val azonos rendű (a deformáció relatív nagysága $\Omega^2R^3/M$, a csillag belsejében pedig az éter egyrendű mértékben tér el az egyenletes áramlástól, $f,g\approx0{,}3$--$0{,}8$), így kiszámolásuk nélkül nem zárható ki, hogy kioltják az (a) tagot. A (b) taghoz az $l=2$ Hartle--Thorne-deformáció kell; a (c) taghoz a boostolt, forgó, deformált csillag éterprofilja $O(w\Omega^2)$-ben, Foutch saját számításának Einstein-éter megfelelője. A (b) tag egymagában nem döntené el a sort, ezért az $l=2$ deformációt itt nem építettük meg.

\textbf{Újdonság.} Tudomásunk szerint egyetlen publikált munka sem tárgyalja az erős téri spinprecessziós $\hat\alpha_2$-t diszformális éter-metrikához csatolt anyaggal; a \ref{sec:novelty}.~szakasz keresései (a khronometrikus lekérdezéseket is beleértve) ilyet nem találtak.
\FloatBarrier

\section{Az erős téri $\hat\alpha_1$ sorok}
A számolt $\sigma$ és $\sigma'$ értékekkel (és az off-shell kapu fehértörpe-érzékenységeivel) $\hat\alpha_1$ a PSR J1738+0333-ra $[@J1738LO@,\,@J1738HI@]$ (korlát $[@J1738BLO@,\,@J1738BHI@]$), a PSR J1909$-$3744-re $[@J1909LO@,\,@J1909HI@]$ (korlát $[@J1909BLO@,\,@J1909BHI@]$) mind a hat EOS-ra és mindkét változatra. \textbf{Státusz: megfelel.}

\section{Gravitonhurok-$\beta$ az Einstein-éter EFT levágásával}
A mikrohatás-csomag $\beta_{\rm grav}=k_{\rm mix}(\Lambda/M_P)^2/(16\pi^2)=@BMPL@$-ot kapott éles levágással a redukált Planck-tömegnél, $M_P=@MPL@$~GeV ($k_{\rm mix}=0{,}5$); ez a MICROSCOPE $|\beta|\le@BMAXV@$ korlátja felett van, $\Lambda<@LMAX@$~GeV esetén alatta. Az Einstein-éter elmélet effektív elmélet, erős csatolási skálája jóval $M_P$ alatt van. Khronometrikus nyelven (Jacobson 2010: $\alpha=c_{14}/(1-c_{13})$, $\lambda-1=(c_2+c_{13})/(1-c_{13})$) Blas, Pujol\`as és Sibiryakov (2011) $M_\alpha^2=\alpha M_P^2$, $M_\lambda^2=(\lambda-1)M_P^2$ skálákat definiál (13. egyenlet), és a $\Lambda_p=\min\{M_\alpha^{-1/2}M_\lambda^{3/2},M_\alpha^{3/2}M_\lambda^{-1/2}\}$, $\Lambda_\omega=\min\{(M_\alpha M_\lambda)^{1/2},M_\alpha^{-3/2}M_\lambda^{5/2}\}$ levágásokat kapja (71., 72. egyenlet), mindkettő kb. $M_\alpha$, ha $M_\alpha\simeq M_\lambda$; a vektorszektorra Withers (2009) $c_i=(v/M)^2\tilde c_i$ alakot ír, így $\Lambda_v=\sqrt{c_1}M_P$. A benchmarkra: $M_\alpha=@MAL@$, $M_\lambda=@MLA@$, $\Lambda_p=@LP@$, $\Lambda_\omega=@LW@$, $\Lambda_v=@LV@$~GeV, tehát $\Lambda_{ae}=@LAE@$~GeV és
\begin{equation}
\beta_{\rm grav}(\Lambda_{ae})=\frac{k_{\rm mix}\,c_{14}}{16\pi^2}=@BETA@,\qquad \text{tartalék: } @MARGIN@.
\end{equation}
A sor $c_{14}<@C14PASS@$ esetén felel meg, tehát a megfigyelésekkel megengedett egész $c_{14}\le@C14OBS@$ tartományban (Oost és mtsai 2018); $c_{14}$ és $c_1/c_{14}=1$; 1,5; 5 szerinti pásztázás legfeljebb $\beta=@BSCAN@$-et ad (\ref{fig:eft}.~ábra). Az éterhurkok $\Lambda_{ae}$-nél $\beta\approx@BAE@$-t, a $\varphi$-hurkok $\alpha_Y$-nal még $M_P$-nél is csak $@BPHI@$-t adnak. \textbf{Státusz: megfelel}; levezetett eredmény, amely az A10--A12 feltevéseken nyugszik (\ref{sec:ass}.~szakasz); megdöntené egy olyan UV-kiegészítés, amely $\Lambda_{ae}$ felett a $\tilde g$ anyagmetrikát nem tisztelve ad járulékot.
\begin{figure}[h]\centering\includegraphics[width=0.8\linewidth]{fig4_eft_cutoff_HU.png}
\caption{$\beta_{\rm grav}$ éles $\Lambda_{ae}$ levágással a megengedett $c_{14}$ tartományban.}\label{fig:eft}\end{figure}
\FloatBarrier

\section{Frissített tesztlista}
Minden sor megfelel, bukik, paraméter vagy nyitott, kimondott okkal. A mikrohatás-csomag itt nem érintett sorait átvesszük; a \emph{jóslat} sora (MORE) nyitott, amíg a mérés meg nem jelenik, a \emph{korlátozott} sorai (opcionális csatolások) felső korláttal bíró paraméterek.
{\small\setlength{\tabcolsep}{3pt}
\begin{longtable}{P{1.9cm}P{3.4cm}P{1.6cm}P{2.2cm}P{1.6cm}P{5.0cm}}
\toprule
kulcs & teszt & érték & korlátok & státusz & megjegyzés\\
\midrule\endfirsthead
\toprule
kulcs & teszt & érték & korlátok & státusz & megjegyzés\\
\midrule\endhead
@TAB_TEST@
\bottomrule
\end{longtable}}

\section{Feltevések}\label{sec:ass}
\begin{enumerate}\setlength\itemsep{1pt}
\item[A1] Lineáris rend a $c_i$ éter-csatolásokban és az $x$ TAL-csatolásban; a szorzataikat elhagyjuk.
\item[A2] Nem forgó, hideg neutroncsillagok általános relativitáselméleti (TOV) háttéren; hat szakaszonként politróp EOS-illesztés.
\item[A3] A boostolt csillag energiájának kifejtése $O(p^4)$-ig, éterdőlés az $l=1$ szektorban, $Q_4$ a 2n+1 szabályból (a véges boostos módszer ellenőrzi).
\item[A4] TAL-csatolás $O(\varphi)$-ben: $\Delta E=-\int(\varepsilon+P)\varphi|w|^2$; a Yukawa-hatótáv jóval nagyobb a csillagnál.
\item[A5] Két éter-benchmark egymás mellett (\ref{sec:bench}.~szakasz): a mikrohatás-csomag régi benchmarkja és a javasolt éter-benchmark; a TAL skalár szektor a mikrohatás-csomagé.
\item[A6] Az 1. út a magányos pulzár korlátot Gupta és mtsai (A.14) képletére képezi le $m_2\to\infty$ mellett.
\item[A7] A 2. út éter-része Foutch (2026) nem lektorált $F(x,C)$ táblázatát használja: khronometrikus, $O(\eta)$, n = 1 politrópok; a TAL-részt a \ref{sec:route2}.~szakasz tárgyalja.
\item[A8] $\hat\alpha_1$ sorok: fehértörpe-érzékenységek és a $-4k/(1+k)$ TAL-rész a mikrohatás-csomag szerint.
\item[A9] Gyenge téri összevetés Tolman VII-tel; Gupta és mtsai 80. egyenletének $C^3$-es tagját $4\alpha_1^2$ előtényezővel és plusz előjellel olvassuk, ezt a 82. egyenlet és az illesztések döntik el (\ref{tab:c3}.~táblázat).
\item[A10] A gravitonhurkok éles levágása az EFT erős csatolási skálája, $\Lambda_{ae}=\min(\Lambda_p,\Lambda_\omega,\Lambda_v)$, $M_*\lesssim M_\alpha$ mellett (Blas, Pujol\`as és Sibiryakov 2011, 73. egyenlet).
\item[A11] $\Lambda_{ae}$ felől nincs nagyobb járulék: az UV-kiegészítés tiszteli a $\tilde g$ anyagmetrikát (dimenziós regularizációban $\beta=0$).
\item[A12] $k_{\rm mix}=0{,}5$ keveredési együttható és a Jacobson (2010) leképezés $c_{13}\simeq0$ mellett.
\item[A13] $\sigma'$ numerikus bizonytalansága $3\times10^{-4}$ relatív (9. szakasz).
\item[A14] Tartomány-pásztázás: $c_{13}=0$, $c_3=-c_1$, öt csillag; $c_{14}=10^{-8}$ alatt a Ritz-végeselem-módszert használjuk; a fel nem oldott csatolt pontoknak negatív módusuk van (Hesse-tehetetlenség és Jacobi-konjugált pontok egyeznek); növekedési rátát nem számoltunk.
\item[A15] A stabilitást az $l=1$ dipólmódus sztatikus másodrendű energiája dönti el, $r_{\rm out}$-ban Dirichlet-feltétellel; más multipólusokat és időfüggő módusokat nem vizsgáltunk.
\item[A16] 2. út, TAL: $\varphi$-ben elsőrend; az anyag ideális folyadék $\tilde g$-n; a megfigyelhető Foutch $\hat\alpha_2^{\rm spin}$-definíciója (Will konvenciója), amelynek viszonyát Shao és mtsai (2013) (5) egyenletéhez Foutch (2026) alapján vesszük.
\item[A17] Kinematikai tag: merev forgás $O(\Omega)$-ban Hartle-féle keretelhúzással, a boostolt csillag $\varphi=0$ gömbszimmetrikus éterprofilja, az éter nyugalmi rendszere a sztatikus megfigyelők és a ZAMO-k közé fogva.
\item[A18] Nem számoltuk ki: a 2. út $l=2$ deformációs tagját és éter-válasz tagjait (\ref{sec:route2}.~szakasz).
\end{enumerate}

\section{Összefoglalás}
$\sigma'$-t tudomásunk szerint elsőként számoltuk ki neutroncsillagokra, három egyező módszerrel, @NASS@ sympy-állítással és zárt alakú gyenge téri határral. Nagysága $\sigma$-éval azonos, és gyenge térben nem hangolható ki. A TAL benchmark erős téri $\hat\alpha_2$ sora ezért bukik: az 1. úton kb. három nagyságrenddel, a 2. úton kb. 500-szorosan; a gravitonhurok-$\beta$ sor megfelel, ha a levágás az éter-EFT skálája. Az $\hat\alpha_2$ ítéletet egy olyan spinprecessziós számítás változtathatná meg, amely a TAL skalárt realisztikus EOS-okkal tartalmazza, és minden pulzártömegre kioltást mutat; az 1. út szerint a pályakifejezésben ilyen kioltás nincs. \textbf{2. változat.} A fel nem oldott csatolt pontok a dipól éter-módus valódi lineáris instabilitásai, amelyeket $c_{123}$ szabályoz. A javasolt éter-benchmark ($c_{14}=5\times10^{-10}$, $c_{123}=4\times10^{-6}$) minden éter-sornak megfelel, a két $\hat\alpha_2$-út éter-részét is beleértve; a benchmark $x$ TAL-csatolással az 1. út továbbra is bukik. Foutch szétcsatolási tétele kiterjed a $\tilde g$-hez csatolt anyagra: elsőrendben a TAL-járulék a $\varphi=0$ megoldáson kiértékelt $S_{\rm TAL}$. Ennek kinematikai tagja egymagában a korlát @R2LO@--@R2HI@-szerese, de a 2. út TAL-sora nyitott marad, amíg az azonos rendű deformációs és éter-válasz tagok nincsenek kiszámolva.

\section*{Hivatkozások}
{\small
Foster B.Z.\ 2007, PRD 76, 084033, arXiv:0706.0704 \textperiodcentered{}
Gupta T.\ és mtsai 2021, CQG 38, 195003, arXiv:2104.04596 \textperiodcentered{}
Yagi K., Blas D., Barausse E., Yunes N.\ 2014, PRD 89, 084067, arXiv:1311.7144 \textperiodcentered{}
Shao L.\ és mtsai 2013, CQG 30, 165019, arXiv:1307.2552 \textperiodcentered{}
Hartle J.\ B.\ 1967, ApJ 150, 1005 \textperiodcentered{}
Hartle J.\ B.\ \& Thorne K.\ S.\ 1968, ApJ 153, 807 \textperiodcentered{}
Breu C.\ \& Rezzolla L.\ 2016, MNRAS 459, 646, arXiv:1601.06083 \textperiodcentered{}
Lattimer J.\ M.\ \& Schutz B.\ F.\ 2005, ApJ 629, 979, arXiv:astro-ph/0411470 \textperiodcentered{}
Shao L., Wex N.\ 2012, CQG 29, 215018, arXiv:1209.4503 \textperiodcentered{}
Foutch M.\ 2026, Zenodo 10.5281/zenodo.24121549 (nem lektorált preprint, Draft 6R.20) \textperiodcentered{}
Vaglio M.\ és mtsai 2026, arXiv:2605.01436 \textperiodcentered{}
Barausse E.\ 2019, arXiv:1907.05958 \textperiodcentered{}
Kidnew M., Kovachik A., Sibiryakov S.\ 2026, arXiv:2610.00503 \textperiodcentered{}
Kovachik A., Sibiryakov S.\ 2023, arXiv:2311.12936 \textperiodcentered{}
Will C.M.\ 2018, arXiv:1801.08999 \textperiodcentered{}
Taherasghari F., Will C.M.\ 2023, 2025, arXiv:2308.13243, arXiv:2506.03843 \textperiodcentered{}
Freire P.C.C., Wex N.\ 2024, arXiv:2407.16540 \textperiodcentered{}
Jacobson T.\ 2010, PRD 81, 101502, arXiv:1001.4823 \textperiodcentered{}
Withers T.\ 2009, CQG 26, 225009, arXiv:0905.2446 \textperiodcentered{}
Blas D., Pujol\`as O., Sibiryakov S.\ 2011, JHEP 04, 018, arXiv:1007.3503 \textperiodcentered{}
Oost J., Mukohyama S., Wang A.\ 2018, PRD 97, 124023, arXiv:1802.04303 \textperiodcentered{}
Liu X.J.\ és mtsai 2020, MNRAS 499, 2276, arXiv:2009.12544 \textperiodcentered{}
Touboul P.\ és mtsai 2022, PRL 129, 121102 (MICROSCOPE) \textperiodcentered{}
Read J.S.\ és mtsai 2009, PRD 79, 124032 (szakaszonként politróp EOS-illesztések)
}

\vspace{6pt}
\noindent Aláírás: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)\\
\noindent{\small @LIC@}
\end{document}
"""


def fill(tpl, v):
    for k in sorted(v, key=len, reverse=True):
        tpl = tpl.replace("@" + k + "@", v[k])
    left = re.findall(r"@[A-Z0-9_]+@", tpl)
    if left:
        raise SystemExit("unfilled template keys: %s" % sorted(set(left)))
    return tpl

def build(outdir):
    N, T = load()
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1", TZ="UTC")
    for lang, tpl, hu in (("EN", EN, False), ("HU", HU, True)):
        v = V(N, T, hu)
        v.update(V3.vars3(N["_v3"], lambda x, nd=3: sci(x, nd, hu), lambda x, nd=3: fx(x, nd, hu), hu))
        v["NIND"] = str(sum(1 for r in T if r["status"] == "indicator"))
        tpl = V3.apply(tpl, lang)
        v["BABEL"] = r"\usepackage[magyar]{babel}" if hu else r"\usepackage[english]{babel}"
        v["PDFTITLE"] = ("Neutroncsillagok másodrendű éter-érzékenysége" if hu else "Second-order aether sensitivity of neutron stars")
        tex = fill(tpl, v); fn = "tal_ns_sigma_prime_v3_%s" % lang
        open(os.path.join(outdir, fn + ".tex"), "w", encoding="utf-8").write(tex)
        for _ in range(3):
            r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", fn + ".tex"], cwd=outdir, capture_output=True, text=True, errors="replace", env=env)
            if r.returncode:
                print(r.stdout[-3000:]); sys.exit(1)
        log = open(os.path.join(outdir, fn + ".log"), encoding="latin-1").read()
        bad = [l for l in log.splitlines() if ("Missing character" in l or "Undefined control" in l or "undefined" in l.lower() or "??" in l)]
        over = [l for l in log.splitlines() if l.startswith("Overfull") and float(re.search(r"\(([\d.]+)pt", l).group(1)) > 3.0]
        if bad or over:
            print("\n".join((bad + over)[:40])); sys.exit("layout problems in " + fn)
        for ext in (".aux", ".log", ".out"):
            p = os.path.join(outdir, fn + ext)
            if os.path.exists(p):
                os.remove(p)
        print("built", fn + ".pdf")

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

if __name__ == "__main__":
    if "--check" in sys.argv:
        tmp = tempfile.mkdtemp(prefix="tal_nsp_docs_")
        for fn in os.listdir(HERE):
            if fn.endswith((".json", ".csv", ".png")):
                shutil.copy(os.path.join(HERE, fn), tmp)
        shutil.copy(os.path.abspath(__file__), tmp); shutil.copy(os.path.join(HERE, "v3_docs.py"), tmp)
        for sub, pat in (("route2_full", ".json"), ("logs", "stab_conv.json"), ("rescue_2026-12-14/results", ".json")):
            os.makedirs(os.path.join(tmp, sub), exist_ok=True)
            for fn in os.listdir(os.path.join(HERE, sub)):
                if fn.endswith(pat):
                    shutil.copy(os.path.join(HERE, sub, fn), os.path.join(tmp, sub))
        shutil.copytree(os.path.join(HERE, "gaps_2026-12-14"), os.path.join(tmp, "gaps_2026-12-14"),
                        ignore=shutil.ignore_patterns("logs", "__pycache__", "*.py", "*.md"))
        r = subprocess.run([sys.executable, os.path.join(tmp, "build_docs.py")], cwd=tmp, capture_output=True, text=True)
        if r.returncode:
            print(r.stdout, r.stderr); sys.exit(1)
        bad = [f for f in OUTS if sha(os.path.join(tmp, f)) != sha(os.path.join(HERE, f))]
        shutil.rmtree(tmp)
        print("docs check: %d/%d files byte-identical" % (len(OUTS) - len(bad), len(OUTS)))
        if bad:
            print("differing:", bad); sys.exit(1)
    else:
        build(HERE)
