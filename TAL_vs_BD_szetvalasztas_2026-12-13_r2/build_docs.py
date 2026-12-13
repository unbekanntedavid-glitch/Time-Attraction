#!/usr/bin/env python3
# Builds tal_vs_bd_separation_r2_EN.tex / _HU.tex from tal_vs_bd_numbers.json and the CSV tables, and compiles both PDFs.
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
# Every number in the text is read from the files written by tal_vs_bd_separation.py; nothing is typed by hand.
# Usage: python3 build_docs.py            (writes .tex and .pdf)
#        python3 build_docs.py --check    (rebuilds in a temporary folder and compares the .tex and .pdf bytes)
import csv, hashlib, json, math, os, re, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
EPOCH = "1765584000"    # 2025-12-13 00:00:00 UTC; fixed PDF timestamps (SOURCE_DATE_EPOCH)

def load():
    N = json.load(open(os.path.join(HERE, "tal_vs_bd_numbers.json"), encoding="utf-8"))
    P2 = list(csv.DictReader(open(os.path.join(HERE, "part2_signed_differences.csv"), encoding="utf-8")))
    P3 = list(csv.DictReader(open(os.path.join(HERE, "part3_refit_survival.csv"), encoding="utf-8")))
    PR = list(csv.DictReader(open(os.path.join(HERE, "part2_pulsar_predictions.csv"), encoding="utf-8")))
    return N, P2, P3, PR

NAMED = ["SLy", "APR4", "T1", "T2", "MPA1", "H4"]
def sci(x, nd=3, hu=False):
    if x is None: return "--"
    if x == 0: return "0"
    mant, ex = ("%.*e" % (nd - 1, x)).split("e")
    if hu: mant = mant.replace(".", "{,}")
    if int(ex) == 0: return r"\ensuremath{%s}" % mant
    return r"\ensuremath{%s\times10^{%d}}" % (mant, int(ex))
def fx(x, nd=3, hu=False):
    s = "%.*f" % (nd, x); return s.replace(".", "{,}") if hu else s
def pct(x, hu=False, nd=1):
    s = "%.*f" % (nd, 100 * x); s = s.replace(".", "{,}") if hu else s
    return s + r"\,\%"

def V(hu, N, P2, P3, PR):
    S = lambda x, nd=3: sci(x, nd, hu); P = lambda x, nd=3: fx(x, nd, hu)
    v = {}; m = N["meta"]
    v["AYB"] = S(m["alphaY_bench"], 4); v["A0B"] = S(m["alpha0_bench"], 4); v["U"] = S(m["alpha0_sq_bench"], 4)
    v["OMG"] = S(2 * m["alpha0_sq_bench"] / (1 + m["alpha0_sq_bench"]), 3)
    v["XICRIT"] = S(-4.35 * 4 * math.pi / m["alphaY_bench"], 3)
    p2 = N["part2"]
    v["RATIODEV"] = S(p2["max_abs_ratio_dev"], 2); v["LINDEV"] = S(p2["max_abs_lin_vs_coupled_s"], 2)
    v["CS2MAX"] = P(p2["max_cs2"], 3); v["PHIRES"] = S(p2["max_phi0_resid"], 1)
    v["NPTS"] = str(len(P2))
    rg = p2["ranges"]
    def rng(k, scale=1.0):
        a, b = rg[k]; return r"[%s,\ %s]" % (S(a * scale, 2), S(b * scale, 2))
    v["RG_DM_TG"] = rng("dM_rel_TAL_GR"); v["RG_DM_BG"] = rng("dM_rel_BD_GR"); v["RG_DM_TB"] = rng("dM_rel_TAL_BD")
    v["RG_DR_TG"] = rng("dR_fixM_TAL_GR"); v["RG_DR_BG"] = rng("dR_fixM_BD_GR"); v["RG_DR_TB"] = rng("dR_fixM_TAL_BD")
    v["RG_DZ_TG"] = rng("dz_fixM_TAL_GR"); v["RG_DZ_BG"] = rng("dz_fixM_BD_GR"); v["RG_DZ_TB"] = rng("dz_fixM_TAL_BD")
    # relative Lambda ranges
    rl = {}
    for lab in ("TAL_GR", "BD_GR", "TAL_BD"):
        vals = [float(r["dLam_fixM_" + lab]) / float(r["Lam_GR"]) for r in P2]
        rl[lab] = r"[%s,\ %s]" % (S(min(vals), 2), S(max(vals), 2))
    v["RG_DL_TG"] = rl["TAL_GR"]; v["RG_DL_BG"] = rl["BD_GR"]; v["RG_DL_TB"] = rl["TAL_BD"]
    # table at the J0337 mass
    tab = []
    for n in NAMED:
        r = [x for x in P2 if x["eos"] == n and x["point"] == "J0337+1715:p"][0]
        f = lambda k: float(r[k])
        tab.append(r"%s & %s & %s & %s & %s & %s & %s & %s & %s \\" % (n, P(f("R_GR"), 3), P(f("z_GR"), 4), P(f("Lam_GR"), 1), P(f("s_BD"), 5), P(f("s_TAL"), 5),
                   "$" + S(f("dM_rel_TAL_BD"), 2) + "$", "$" + S(f("dR_fixM_TAL_BD"), 2) + "$", "$" + S(f("dLam_fixM_TAL_BD") / f("Lam_GR"), 2) + "$"))
    v["TAB144"] = "\n".join(tab)
    # pulsar predictions table
    D = {(r["eos"], r["system"], r["model"]): float(r["prediction"]) for r in PR}
    SN = {(r["eos"], r["system"], r["model"]): float(r["SN_now"]) for r in PR}
    tp = []
    for n in NAMED:
        tp.append(r"%s & $%s$ & $%s$ & %s & $%s$ & $%s$ & %s \\" % (n, S(D[(n, "J0337+1715", "BD")], 3), S(D[(n, "J0337+1715", "TAL")], 3), P(SN[(n, "J0337+1715", "TAL-BD")], 2),
                  S(D[(n, "J1738+0333", "BD")], 3), S(D[(n, "J1738+0333", "TAL")], 3), P(SN[(n, "J1738+0333", "TAL-BD")], 3)))
    v["TABPUL"] = "\n".join(tp)
    sig = {p["id"]: (p.get("sD") or p.get("sx")) for p in N["pulsars"]}
    v["SIGD"] = S(sig["J0337+1715"], 2); v["SIG1738"] = S(sig["J1738+0333"], 2)
    b = N["bounds"]
    for k in ("BD_R271", "BD_R384", "BD_C384", "TAL_R271", "TAL_R384", "TAL_C384"):
        v["B_" + k + "_AY"] = S(b[k]["alphaY"], 3); v["B_" + k + "_G"] = S(b[k]["one_minus_gamma"], 3); v["B_" + k + "_E"] = b[k]["eos"]
    v["BCHK"] = S(abs(N["bounds_check_vs_stepA"]["rel_diff"]), 1)
    v["RATIOCAP"] = P(b["TAL_R271"]["alphaY"] / b["BD_R271"]["alphaY"], 3)
    v["CASCAP"] = S(N["benchmark_admissible"]["cassini_cap"], 3)
    L = N["library"]
    v["NLIB"] = str(L["n_members"]); v["NADM"] = str(L["n_admissible"]); v["NREJ"] = str(len(L["rejected"]))
    v["S144LO"] = P(L["s144_range"][0], 4); v["S144HI"] = P(L["s144_range"][1], 4)
    v["S144RAT"] = P(L["s144_range"][0] / L["s144_range"][1], 3)
    v["R134LO"] = P(L["R134_range"][0], 2); v["R134HI"] = P(L["R134_range"][1], 2)
    # part 3 table (EOS-robust over six truth EOSs)
    R3 = N["part3_robust"]
    names = ["gamma", "J0337", "J1738", "dip5", "SEP+dip5", "gamma+SEP", "gamma+dip5", "all+R"]
    lab_en = {"gamma": r"$\gamma$ only", "J0337": "J0337 SEP only", "J1738": "J1738 dipole only", "dip5": "5 dipole systems",
              "SEP+dip5": "SEP + 5 dipoles", "gamma+SEP": r"$\gamma$ + SEP", "gamma+dip5": r"$\gamma$ + 5 dipoles", "all+R": r"$\gamma$ + SEP + 5 dip. + $R$"}
    lab_hu = {"gamma": r"csak $\gamma$", "J0337": "csak J0337 SEP", "J1738": "csak J1738 dipólus", "dip5": "5 dipólusrendszer",
              "SEP+dip5": "SEP + 5 dipólus", "gamma+SEP": r"$\gamma$ + SEP", "gamma+dip5": r"$\gamma$ + 5 dipólus", "all+R": r"$\gamma$ + SEP + 5 dip. + $R$"}
    labs = lab_hu if hu else lab_en
    rows = []
    for nm in names:
        cells = [labs[nm]]
        for scen in ("MORE", "MORE_P10", "MORE_J0337f9"):
            a = R3["%s|TAL|BD|%s" % (scen, nm)]; g = R3["%s|TAL|GR|%s" % (scen, nm)]
            cells += ["$%s$" % S(max(a["pre_min"], 0.0), 2), "$%s$" % S(max(a["post_min"], 0.0), 2), "$%s$" % S(max(g["post_min"], 0.0), 2)]
        a = R3["MORE|TAL|BD|%s" % nm]
        ur = sorted(set(round(x, 3) for x in a["u_ratio"]))
        cells.append(P(min(a["u_ratio"]), 3) + ("--" + P(max(a["u_ratio"]), 3) if max(a["u_ratio"]) - min(a["u_ratio"]) > 5e-4 else ""))
        rows.append(" & ".join(cells) + r" \\")
    v["TAB3"] = "\n".join(rows)
    de = N["deformation"]
    v["DEF_DR"] = S(de["TAL_GR"]["dR_km"], 2); v["DEF_LP"] = S(de["TAL_GR"]["dlogp1_for_R"], 2)
    v["DEF_DL"] = S(de["TAL_GR"]["dLam"], 2); v["DEF_LPL"] = S(de["TAL_GR"]["dlogp1_for_Lam"], 2)
    # part 4 (r2): exact counts, Clopper-Pearson bounds, scan over the allowed BD space, J0337-only scenarios
    def scn(sc):
        if sc.startswith("MORE_J0337f") and sc != "MORE_J0337f1000":
            return r"MORE$+$J0337 $f{=}%s$" % P(N["j0337_factors"][sc], 1)
        if sc == "MORE_J0337f1000": return r"MORE$+$J0337 $f{=}1000$"
        return sc.replace("_", "+")
    v["SCNJ9"] = "MORE+J0337f9"; v["SCNJ1000"] = "MORE+J0337f1000"
    def cpu(k, n):
        from scipy.stats import beta as _b
        return 1.0 if k >= n else float(_b.ppf(0.95, k + 1, n - k))
    rows = []
    for rec in N["part4"]:
        n_ = rec["N"]; tal = rec["truth"] == "TAL"
        c9 = pct(rec["TALclaim_3s"], hu, 2) if tal else r"$\le$" + pct(rec["TALclaim_3s_cp95_upper"], hu, 3)
        c25 = pct(rec["TALclaim_5s"], hu, 2) if tal else r"$\le$" + pct(rec["TALclaim_5s_cp95_upper"], hu, 3)
        rows.append(r"%s & %s & %d/%d & %s & %d/%d & %s & %s & $%s$ \\" % (scn(rec["scenario"]), rec["truth"], rec["TALclaim_3s_k"], n_, c9,
                    rec["TALclaim_5s_k"], n_, c25, pct(rec["TAL_over_GR_3s"], hu, 2), P(rec["dchi2_BD_minus_TAL_p50"], 2)))
    v["TAB4"] = "\n".join(rows)
    v["NMC"] = str(N["part4"][0]["N"])
    G = {(r["scenario"], r["truth"]): r for r in N["part4"]}
    SC4 = [r["scenario"] for r in N["part4"] if r["truth"] == "TAL"]
    v["CP4000"] = pct(cpu(0, 4000), hu, 3)
    v["REC10"] = pct(G[("MORE_P10", "TAL")]["TALclaim_3s"], hu); v["REC100"] = pct(G[("MORE_P100", "TAL")]["TALclaim_3s"], hu)
    v["REC10_5"] = pct(G[("MORE_P10", "TAL")]["TALclaim_5s"], hu); v["REC100_5"] = pct(G[("MORE_P100", "TAL")]["TALclaim_5s"], hu)
    v["RECMORE"] = pct(G[("MORE", "TAL")]["TALclaim_3s"], hu)
    v["RECJ9"] = pct(G[("MORE_J0337f9", "TAL")]["TALclaim_3s"], hu); v["RECJ9_5"] = pct(G[("MORE_J0337f9", "TAL")]["TALclaim_5s"], hu)
    v["RECJL"] = pct(G[("MORE_J0337f1000", "TAL")]["TALclaim_3s"], hu); v["RECJL_5"] = pct(G[("MORE_J0337f1000", "TAL")]["TALclaim_5s"], hu)
    v["KGR"] = "%d" % max(G[(s_, "GR")]["TALclaim_3s_k"] for s_ in SC4)
    v["KBD"] = "%d" % max(G[(s_, "BD")]["TALclaim_3s_k"] for s_ in SC4)
    v["KBD5"] = "%d" % max(G[(s_, "BD")]["TALclaim_5s_k"] for s_ in SC4)
    v["CPKBD"] = pct(max(G[(s_, "BD")]["TALclaim_3s_cp95_upper"] for s_ in SC4), hu, 3)
    v["FPGO"] = pct(max(G[(s_, "GR")]["TAL_over_GR_3s"] for s_ in SC4), hu, 2)
    v["BDREC10"] = pct(G[("MORE_P10", "BD")]["BDclaim_3s"], hu); v["BDREC100"] = pct(G[("MORE_P100", "BD")]["BDclaim_3s"], hu)
    v["BDRECJ9"] = pct(G[("MORE_J0337f9", "BD")]["BDclaim_3s"], hu); v["BDRECJL"] = pct(G[("MORE_J0337f1000", "BD")]["BDclaim_3s"], hu)
    # scan table
    FS = N["fp_scan"]; rows = []
    SCS = [s_ for s_ in SC4 if s_ != "CUR"]
    def mcell(rec):
        m = rec["max_cell"]
        al = ("%s" % S(m["alphaY"], 2)) if m["alphaY"] > 0 else "--"
        return r"%d/%d (%s, %s)" % (m["k3"], m["N"], al.replace("$", ""), m["eos_mode"]) if m["alphaY"] == 0 else r"%d/%d ($\alpha_Y{=}%s$, %s)" % (m["k3"], m["N"], S(m["alphaY"], 2), m["eos_mode"])
    for sc in SCS:
        for lab, tx in (("allowed", r"BD, $\alpha_Y\le$ cap"), ("cassini", r"BD, $\alpha_Y\le$ Cassini"), ("GR", "GR")):
            if hu and lab == "allowed": tx = r"BD, $\alpha_Y\le$ plafon"
            if hu and lab == "cassini": tx = r"BD, $\alpha_Y\le$ Cassini"
            rec = FS[sc + "|" + lab]
            rows.append(r"%s & %s & %d & %d & %s & %s & %d & %s \\" % (scn(sc), tx, rec["N"], rec["k3"], r"$\le$" + pct(rec["cp95_upper3"], hu, 3),
                        mcell(rec), rec["k5"], P(rec["S_q_99p865"], 2)))
    v["TAB6"] = "\n".join(rows)
    pa = FS["MORE_P10|allowed"]; mp = pa["max_cell"]
    v["P10_POOLK"] = str(pa["k3"]); v["P10_POOLN"] = str(pa["N"]); v["P10_POOLR"] = pct(pa["rate3"], hu, 3); v["P10_POOLCP"] = pct(pa["cp95_upper3"], hu, 3)
    v["P10_MAXK"] = str(mp["k3"]); v["P10_MAXN"] = str(mp["N"]); v["P10_MAXR"] = pct(mp["rate3"], hu, 2); v["P10_MAXAY"] = S(mp["alphaY"], 3); v["P10_MAXEOS"] = mp["eos_mode"]
    # overall maximum cell over all scanned scenarios in the allowed space
    best = max(((FS[s_ + "|allowed"]["max_cell"]["rate3"], s_) for s_ in SCS))
    bs = best[1]; bm = FS[bs + "|allowed"]["max_cell"]
    v["ALLMAX_R"] = pct(bm["rate3"], hu, 2); v["ALLMAX_K"] = str(bm["k3"]); v["ALLMAX_N"] = str(bm["N"]); v["ALLMAX_SC"] = scn(bs)
    v["ALLMAX_AY"] = S(bm["alphaY"], 3); v["ALLMAX_EOS"] = bm["eos_mode"]
    tk = sum(FS[s_ + "|allowed"]["k3"] for s_ in SCS); tn = sum(FS[s_ + "|allowed"]["N"] for s_ in SCS)
    v["ALLPOOL_K"] = str(tk); v["ALLPOOL_N"] = str(tn); v["ALLPOOL_R"] = pct(tk / tn, hu, 3); v["ALLPOOL_CP"] = pct(cpu(tk, tn), hu, 3)
    gk = sum(FS[s_ + "|GR"]["k3"] for s_ in SCS); gn = sum(FS[s_ + "|GR"]["N"] for s_ in SCS)
    v["GRPOOL_K"] = str(gk); v["GRPOOL_N"] = str(gn); v["GRPOOL_CP"] = pct(cpu(gk, gn), hu, 3)
    v["QMAX"] = P(max(FS[s_ + "|allowed"]["S_q_99p865"] for s_ in SCS), 2)
    v["SMAX"] = P(max(FS[s_ + "|allowed"]["S_max"] for s_ in SCS), 2)
    pr = N["precision"]; a6 = pr["all6_MORE"]; j6 = pr["j0337_MORE"]
    v["F3"] = P(a6["f_3s"], 2); v["F5"] = P(a6["f_5s"], 0)
    v["SD3"] = S(a6["sigma_Delta_3s"], 2); v["SD5"] = S(a6["sigma_Delta_5s"], 2)
    v["SX3"] = S(a6["sigma_J1738_3s"], 2); v["SX5"] = S(a6["sigma_J1738_5s"], 2)
    v["F3C"] = P(pr["all6_CUR"]["f_3s"], 0); v["F5C"] = P(pr["all6_CUR"]["f_5s"], 0)
    v["F3J"] = P(j6["f_3s"], 1); v["SD3J"] = S(j6["sigma_Delta_3s"], 2)
    v["JMAX"] = P(j6["max_dchi2"], 2); v["JAT_ALL6"] = P(j6["dchi2_at_all6_f3s"], 2); v["JCURMAX"] = P(pr["j0337_CUR"]["max_dchi2"], 3)
    v["J25"] = "reachable" if j6["f_5s"] is not None else "unreachable"
    v["J25HU"] = "elérhető" if j6["f_5s"] is not None else "nem érhető el"
    def rq(rec, key, nd):
        return (P(rec[key], nd) if rec.get(key) is not None else "--")
    v["TAB7"] = "\n".join([
        (r"all six pulsar channels $\div f$ & MORE & %s & %s & %s & %s \\" if not hu else r"mind a hat pulzárcsatorna $\div f$ & MORE & %s & %s & %s & %s \\") % (rq(a6, "f_3s", 1), rq(a6, "f_5s", 0), S(a6["sigma_Delta_3s"], 2), S(a6["sigma_Delta_5s"], 2)),
        (r"all six pulsar channels $\div f$ & Cassini & %s & %s & %s & %s \\" if not hu else r"mind a hat pulzárcsatorna $\div f$ & Cassini & %s & %s & %s & %s \\") % (rq(pr["all6_CUR"], "f_3s", 0), rq(pr["all6_CUR"], "f_5s", 0), S(pr["all6_CUR"]["sigma_Delta_3s"], 2), S(pr["all6_CUR"]["sigma_Delta_5s"], 2)),
        ((r"only J0337 $\sigma_\Delta\div f_{J0337}$ & MORE & %s & %s & %s & %s \\" if not hu else r"csak J0337 $\sigma_\Delta\div f_{J0337}$ & MORE & %s & %s & %s & %s \\") % (rq(j6, "f_3s", 1), (rq(j6, "f_5s", 0) if j6["f_5s"] is not None else (r"unreachable" if not hu else r"nem érhető el")), S(j6["sigma_Delta_3s"], 2), "--")),
        ((r"only J0337 $\sigma_\Delta\div f_{J0337}$ & Cassini & %s & %s & %s & %s \\" if not hu else r"csak J0337 $\sigma_\Delta\div f_{J0337}$ & Cassini & %s & %s & %s & %s \\") % ((r"unreachable" if not hu else r"nem érhető el"), (r"unreachable" if not hu else r"nem érhető el"), "--", "--")),
    ])
    for scen in ("MORE", "MORE_P10", "MORE_P100", "MORE_J0337f9", "MORE_J0337f1000"):
        rr = pr["alphaY_min_" + scen]
        gt = r"$>1{,}5\times10^{-4}$" if hu else r"$>1.5\times10^{-4}$"
        v["AMIN3_" + scen] = S(rr["alphaY_min_3s"], 2) if rr["alphaY_min_3s"] else gt
        v["AMIN5_" + scen] = S(rr["alphaY_min_5s"], 2) if rr["alphaY_min_5s"] else gt
    rd = N["real_data_fit"]
    v["RD_GR"] = P(rd["GR"]["chi2"], 2); v["RD_BD"] = P(rd["BD"]["chi2"], 2); v["RD_TAL"] = P(rd["TAL"]["chi2"], 2)
    v["RD_ND"] = str(rd["GR"]["n_data"]); v["RD_BDAY"] = S(rd["BD"]["alphaY_best"], 2); v["RD_TALAY"] = S(rd["TAL"]["alphaY_best"], 2)
    v["SG"] = S(N["bepi_sigma"]["DMC2020"], 1)
    # s ranges at J0337 and J0348
    a, bb = N["part2"]["s_range"]["J0337+1715:p"]; v["S0337LO"] = P(a, 4); v["S0337HI"] = P(bb, 4)
    return v

PRE = r"""\documentclass[10pt,a4paper]{article}
\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}\usepackage{lmodern}
@BABEL@
\usepackage[margin=1.9cm]{geometry}\usepackage{amsmath,amssymb}\usepackage{booktabs}\usepackage{graphicx}\usepackage{array}
\usepackage{microtype}\usepackage[hidelinks]{hyperref}\usepackage{xcolor}
\pdfinfoomitdate=1 \pdftrailerid{} \pdfsuppressptexinfo=-1
\hypersetup{pdfauthor={David Szabolcsi},pdftitle={@PDFTITLE@},pdfcreator={pdfLaTeX},pdfproducer={pdfLaTeX}}
\setlength{\parindent}{0pt}\setlength{\parskip}{4pt}\sloppy
\renewcommand{\arraystretch}{1.12}\setlength{\tabcolsep}{4pt}
\begin{document}
"""

EN = PRE + r"""
{\Large\bfseries Separating the Time Attraction Law from GR and from the matched Brans--Dicke control: action audit, nuisance refitting and a three-way simulated-data test}\\[3pt]
David Szabolcsi (ORCID: 0009-0005-6300-074X) \hfill 2026-12-13\\[2pt]
{\small Research computation, not peer reviewed. Nothing has been uploaded or published from this package. Revision r2: corrected $\omega(\Phi)$ audit of the $F=e^{2\varphi}$ route, explicit H0 matter-sector boundary, J0337-only precision scenario, exact false-claim counts with Clopper--Pearson bounds.}

\fbox{\begin{minipage}{0.97\linewidth}\small
\textbf{Result in brief.}
(0) \textbf{Matter-sector boundary (H0).} Photons, atomic clocks and non-fluid test bodies are \emph{not} derived from the fluid action $\mathcal L_m=-e^{-\varphi}\varepsilon(n)$. The $\gamma$ calibration (Cassini, MORE) and the $\gamma$ + SEP discriminator are therefore a \textbf{conditional H0-level model test} (assuming that non-fluid clocks and light follow $g_{\mu\nu}$), not a closed multi-sector theory derived from one variational principle.
(1) Of the TAL branches written down in the corpus, the long-range H-noV branch with conformal coupling (II-Conf) is massless Jordan--Fierz--Brans--Dicke, the bare-mass branch is massive Brans--Dicke and the $\xi\varphi^2\mathcal R$ route is the Damour--Esposito-Far\`ese (DEF) class with $\beta_0=\xi\alpha_Y/4\pi$; for these $\Delta\mathcal L=0$ identically. The route $F=e^{2\varphi}$, $F\mathcal R/16\pi-(\partial\varphi)^2/(2\alpha_Y)$, is a Bergmann--Wagoner theory with \emph{non-constant} $\omega(\Phi)=2\pi/(\alpha_Y\Phi)$, $\Phi=F$ (r1 had a spurious extra factor $\Phi$ that made $\omega$ constant); it is constant-$\omega$ Brans--Dicke, $\omega=2\pi/\alpha_Y$, only if the kinetic term is also multiplied by $F$, and a matching gravitational sector does not by itself establish action identity once matter couplings are included.
(2) The only fully defined branch whose action differs from \emph{every} metric scalar--tensor control is \textbf{II-Fluid} (V23 Formulation~II, V26 \textquotedblleft{}Branch II-Fluid\textquotedblright{}), with matter Lagrangian $-e^{-\varphi}\varepsilon(n)$: $\Delta\mathcal L=e^{-4\varphi}\varepsilon(ne^{3\varphi})-e^{-\varphi}\varepsilon(n)=3p\,\varphi+O(\varphi^2)$. It vanishes for dust, so $\gamma$, Cassini and BepiColombo cannot see it.
(3) Exact at linear order in $\alpha_0$ (Tolman identity) and confirmed by the coupled solver to $\le@RATIODEV@$: $s_A^{\rm TAL}=s_A^{\rm BD}/2$ for every star and every EOS.
(4) At $\alpha_Y=@AYB@$ the differences in $M,R,z_s,\Lambda$ are $O(\alpha_0^2)\lesssim10^{-5}$ relative and unobservable; the difference lives only in scalar charges.
(5) Nuisance refitting: dipole radiation alone or SEP alone (any number of pulsars, any masses) is absorbed exactly by refitting $\alpha_0$; $\Delta\chi^2_{\rm post}=0$. The difference survives only when different channels are combined (mainly $\gamma$ + SEP; $\gamma$ + dipole and SEP + dipole only weakly at present dipole precision), because BD would then need an EOS with half the sensitivity; none of @NADM@ admissible EOSs comes close (range of $s_A$ at $1.44\,M_\odot$: @S144LO@--@S144HI@).
(6) Simulated data (EOS refitted, leave-one-out library; $\Delta\chi^2\ge9$ and $\ge25$ are \emph{conventional fixed thresholds}, not exact frequentist $3\sigma$/$5\sigma$ $p$-values): with MORE ($\sigma_\gamma=@SG@$) and today's pulsar errors the TAL-claim rate is @RECMORE@ (0/@NMC@). Noiselessly, $\Delta\chi^2=9$ needs \textbf{all six} pulsar channels improved \emph{together} by $f=@F3@$; improving \textbf{only J0337} needs $f_{J0337}=@F3J@$ ($\sigma_\Delta\approx@SD3J@$) and then saturates at $\Delta\chi^2=@JMAX@$, so $\Delta\chi^2=25$ is not reachable by J0337 alone. False TAL claims at the benchmark: GR truth @KGR@/@NMC@ (one-sided 95\,\% Clopper--Pearson upper bound $<@CP4000@$); BD truth at most @KBD@/@NMC@ over the scenarios (upper bound $\le@CPKBD@$); over the scanned allowed BD $(\alpha_Y,{\rm EOS})$ space the worst cell is @ALLMAX_R@ (@ALLMAX_K@/@ALLMAX_N@) and the pooled rate @ALLPOOL_R@ (upper bound @ALLPOOL_CP@).
(7) Classification: II-Fluid is not a metric theory; it belongs to the known class of non-minimal scalar--fluid couplings $f(\varphi)\mathcal L_m$ with $\mathcal L_m=-\varepsilon$. On II-Fluid the 6-pulsar cap weakens to $\alpha_Y\le@B_TAL_R271_AY@$ ($1-\gamma\le@B_TAL_R271_G@$).
\end{minipage}}

\section*{Part 1 --- action audit}
\textbf{Common notation} ($G=c=1$): the corpus action of the scalar branch is
\[S=\int\! d^4x\sqrt{-g}\Big[\frac{\mathcal R}{16\pi}-\frac{1}{2\alpha_Y}\Big((\partial\varphi)^2+\frac{\varphi^2}{L^2}\Big)-\frac{\xi}{16\pi}\varphi^2\mathcal R\Big]+S_m ,\]
with $f_L=e^{-\varphi}$ (records 10.5281/zenodo.23960821 and 23964973; \texttt{theory\_checks/checks.py} keeps the optional bare mass $1/L^2$ and the $\xi$ term). The canonical DEF field is $\phi=\sqrt{4\pi/\alpha_Y}\,\varphi$, so that the kinetic terms agree exactly (sympy: true) and $A(\phi)=e^{-\varphi}=e^{\alpha_0\phi}$ with $\alpha_0=-\sqrt{\alpha_Y/4\pi}$; then $1-\gamma=2\alpha_Y/(\alpha_Y+4\pi)$.

\begin{center}\footnotesize
\begin{tabular}{>{\raggedright}p{3.0cm}>{\raggedright}p{3.3cm}>{\raggedright}p{4.9cm}>{\raggedright\arraybackslash}p{4.1cm}}
\toprule
branch (corpus source) & definition & Einstein-frame equivalent (sympy) & verdict\\\midrule
H-noV, II-Conf (23960821, 23964973; Step A) & $L\to\infty$, $\xi=0$, $S_m[A^2g]$ & DEF with $\alpha_0=-\sqrt{\alpha_Y/4\pi}$, $\beta_0=0$ (JFBD, $\omega_{\rm BD}=2\pi/\alpha_Y-3/2$) & $\Delta\mathcal L\equiv0$ vs.\ massless BD; not TAL-specific\\
bare mass, II-Conf & $\varphi^2/(2\alpha_YL^2)$ & DEF potential $V=\tfrac12m^2\phi^2$, $m=1/L$; difference $=0$ & $\Delta\mathcal L\equiv0$ vs.\ massive BD; not TAL-specific\\
non-minimal $\xi\varphi^2\mathcal R$ (23964973, Table~1) & $F=1-\xi\varphi^2$ & $A_*=e^{-\varphi}/\sqrt F$; $\alpha_0$ unchanged, $\beta_0=\xi\alpha_Y/4\pi$; $\beta_{\rm PPN}-1=\xi\alpha_Y^2/[2(\alpha_Y+4\pi)^2]$ & DEF class (quadratic coupling); spontaneous scalarization would need $\beta_0\lesssim-4.35$, i.e.\ $\xi\lesssim@XICRIT@$ at the benchmark\\
$F\mathcal R-\frac{1}{2\alpha_Y}(\partial\varphi)^2$, $F=e^{2\varphi}$ (23964973) & Jordan form, $\Phi=F$ & Bergmann--Wagoner with $\omega(\Phi)=2\pi/(\alpha_Y\Phi)$ (sympy; \emph{not} constant) & scalar--tensor, non-constant $\omega$; constant-$\omega$ BD ($2\pi/\alpha_Y$) only if the kinetic term is also multiplied by $F$; action identity not established (matter couplings open)\\
exponential potential (23964973) & $Ae^{p\varphi}+\dots$ & needs a new dimensional constant $A$; no value in the corpus & not fully defined; not usable\\
nonlocal Formulation I, V21 $f_L$ modes (23639084) & kernel action / algebraic closure & corpus: \textquotedblleft{}neither row is an EL solution of action (2)\textquotedblright{} & not an action branch\\
\textbf{II-Fluid} (23639084 Formulation II \texttt{yukawa\_action\_el}; 23727585 \textquotedblleft{}Branch II-Fluid\textquotedblright{}) & $\mathcal L_m=-e^{-\varphi}\varepsilon(n)$ & no metric $A(\phi)$ reproduces it; scalar source $\varepsilon$ instead of $\varepsilon-3p$ & \textbf{differs from massless and massive BD and from DEF}; selected\\
\bottomrule
\end{tabular}\end{center}

\textbf{The differing term.} With the same $\alpha_0$, the same $L$ and $\xi=0$, the matched BD control (II-Conf) has $\mathcal L_m^{\rm BD}=-A^4\varepsilon(n/A^3)$ (fluid minimally coupled to $A^2g$; $n$ is the baryon density measured with $g$), while II-Fluid has $\mathcal L_m^{\rm TAL}=-A\,\varepsilon(n)$, $A=e^{-\varphi}$. The kinetic and mass terms cancel exactly, so
\[\Delta\mathcal L=\mathcal L_{\rm TAL}-\mathcal L_{\rm BD}=\sqrt{-g}\,\big[e^{-4\varphi}\varepsilon(ne^{3\varphi})-e^{-\varphi}\varepsilon(n)\big]=\sqrt{-g}\,\Big[3p\,\varphi+\Big(\tfrac92(\varepsilon+p)c_s^2-\tfrac{15}{2}p\Big)\varphi^2+O(\varphi^3)\Big]\]
(sympy, generic $\varepsilon(n)$, $p=n\varepsilon'-\varepsilon$). In SI units $\Delta\mathcal L_{\rm SI}=3p\,\varphi+\dots$ with $p$ in Pa and $\varphi$ dimensionless. Against GR the difference is the whole scalar sector, $\Delta\mathcal L_{\rm TAL-GR}=-\frac{1}{2\alpha_Y}[(\partial\varphi)^2+\varphi^2/L^2]-e^{-\varphi}\varepsilon(n)+\varepsilon(n)$. For dust ($\varepsilon=m_bn$) $\Delta\mathcal L\equiv0$ exactly; for a radiation-like piece $\varepsilon\propto n^{4/3}$ BD decouples while II-Fluid keeps the factor $e^{-\varphi}$.

\textbf{What it changes.} The scalar equation becomes $\Box\phi=4\pi\alpha_0A\varepsilon$ (BD: $4\pi\alpha_0A^4(\varepsilon-3p)$), while the hydrostatic equation keeps the same form, $p'=-(\varepsilon+p)(\nu'/2+\alpha_0\phi')$ (sympy: true). On a GR background the scalar charge is $\alpha_A/\alpha_0=4\pi\int S\,e^{(\nu+\lambda)/2}r^2dr/M$; with Tolman's identity $M=4\pi\int(\varepsilon+3p)e^{(\nu+\lambda)/2}r^2dr$ and $P\equiv4\pi\int p\,e^{(\nu+\lambda)/2}r^2dr$:
\[\frac{\alpha_A^{\rm BD}}{\alpha_0}=1-\frac{6P}{M},\qquad \frac{\alpha_A^{\rm TAL}}{\alpha_0}=1-\frac{3P}{M}\quad\Longrightarrow\quad s_A^{\rm TAL}=\tfrac12\,s_A^{\rm BD}.\]
So $\Delta\mathcal L$ alters exactly these observables: the strong-field scalar charge $\alpha_A$ (and $s_A$), hence the SEP parameter $\Delta$ of J0337+1715, dipole radiation $\dot P_b^{\rm dip}$ and the Nordtvedt-type part of body couplings (halved); $M$, $R$, $z_s$ and $\Lambda$ only at $O(\alpha_0^2)$. The weak-field $\gamma$ is unchanged.

\textbf{Admissibility.} Kinetic sign $1/(2\alpha_Y)>0$ (no ghost) and $m^2=1/L^2\ge0$ (no tachyon in vacuum); $\varepsilon_{\rm eff}=A\varepsilon>0$; sound speed $dp_{\rm eff}/d\varepsilon_{\rm eff}=dp/d\varepsilon$ is that of the EOS (checked $\le1$, max $c_s^2=@CS2MAX@$ in all stars used); every star lies on the rising branch $dM/dh_c>0$ below $M_{\max}$ (static turning-point criterion, the one used in the corpus V23); $\gamma$ is that of BD, so Cassini and the MORE protocol apply unchanged. \textbf{Open points, stated plainly:} II-Fluid is a non-metric coupling of the fluid energy density. Its relationship to the literature: it is a member of the class of non-minimal scalar--matter couplings $f(\varphi)\mathcal L_m$ in which the on-shell choice $\mathcal L_m=-\varepsilon$ versus $p$ matters (Brown 1993; Bertolami, Lobo \& P\'aramos 2008). It is not a new theory class, but it is not Brans--Dicke and not DEF either.

\fbox{\begin{minipage}{0.97\linewidth}\small
\textbf{Matter-sector boundary (H0).} The action $\mathcal L_m=-e^{-\varphi}\varepsilon(n)$ defines the coupling of a perfect fluid only. \textbf{Photons, atomic clocks and non-fluid test bodies are not derived from it.} Everything below that uses $\gamma$ (Cassini, MORE), clock and orbit calibration, or the $\gamma$ + SEP discriminator assumes hypothesis H0 --- non-fluid clocks and light follow $g_{\mu\nu}$, with the BD value of $\gamma$ --- and is therefore a \textbf{conditional H0-level model test}, not a closed multi-sector theory derived from one variational principle. Fixing baryon-current and off-shell matter variables, and all other matter sectors, from one action is an open task.
\end{minipage}}

\section*{Part 2 --- signed differences at identical parameters}
(All results of this part and Part 4 are conditional on the H0 boundary of Part 1: non-fluid clocks and light follow $g_{\mu\nu}$.) One solver family (\texttt{tvb\_core.py}): GR TOV, the Step A DEF solver for BD (II-Conf), and the same equations with the II-Fluid weights for TAL; identical EOS, identical central enthalpy $h_c$, identical $\alpha_0=@A0B@$ ($\alpha_Y=@AYB@$, the Step A EOS-robust 95\,\% cap, $1-\gamma=@OMG@$), $\phi_0=0$, $G$ calibrated identically. Six EOSs (SLy, APR4, MPA1, H4 of Read et al.\ 2009; T1, T2 of the r3 EFT6 family), @NPTS@ stars. Linear Tolman charges agree with the coupled BD charges to $\le@LINDEV@$; $|\phi_0|$ residual $\le@PHIRES@$.

\begin{center}\footnotesize
\begin{tabular}{lrrrrrrrr}\toprule
EOS & $R_{\rm GR}$ [km] & $z_s$ & $\Lambda_{\rm GR}$ & $s_{\rm BD}$ & $s_{\rm TAL}$ & $\Delta M/M$ (TAL$-$BD) & $\Delta R$ [km] & $\Delta\Lambda/\Lambda$\\\midrule
@TAB144@
\bottomrule\end{tabular}\\[2pt]
Table 2. Stars of $1.4401\,M_\odot$ (J0337+1715). $\Delta R$, $\Delta\Lambda$ at fixed $M$.
\end{center}

Ranges over all @NPTS@ stars (relative mass at fixed $h_c$; $R$ in km, $z_s$ and $\Lambda$ at fixed $M$):
$\Delta M/M$: TAL$-$GR $@RG_DM_TG@$, BD$-$GR $@RG_DM_BG@$, TAL$-$BD $@RG_DM_TB@$;
$\Delta R$: TAL$-$GR $@RG_DR_TG@$, BD$-$GR $@RG_DR_BG@$, TAL$-$BD $@RG_DR_TB@$;
$\Delta z_s$: TAL$-$GR $@RG_DZ_TG@$, BD$-$GR $@RG_DZ_BG@$, TAL$-$BD $@RG_DZ_TB@$;
$\Delta\Lambda/\Lambda$: TAL$-$GR $@RG_DL_TG@$, BD$-$GR $@RG_DL_BG@$, TAL$-$BD $@RG_DL_TB@$.
$\Lambda$ in the scalar models is a background-only estimate (GR tidal equation on the coupled background); the scalar tidal channel (Brown 2023; Creci, Hinderer \& Steinhoff 2023) is also $O(\alpha_0^2)$ and was not computed. These numbers are $10^{3}$--$10^{6}$ times below NICER and GW precision; they cannot separate anything.

\begin{center}\includegraphics[width=0.93\linewidth]{fig1_sensitivity_@LANG@.png}\\
\small Figure 1. $s_A(M)$ for BD and TAL; panel (b) shows $s_{\rm TAL}/s_{\rm BD}-\tfrac12$ from the coupled solver.\end{center}
\begin{center}\includegraphics[width=0.93\linewidth]{fig2_signed_differences_@LANG@.png}\\
\small Figure 2. Signed $O(\alpha_0^2)$ differences in $M$, $R$, $z_s$, $\Lambda$.\end{center}

\textbf{Pulsar observables at the benchmark} (coupled-solver charges; $\Delta=\alpha_0^2(K_p-1)/(1+\alpha_0^2)$, $\dot P_b^{\rm dip}=-\frac{4\pi^2T_\odot\mu f(e)}{P_b}\alpha_0^2(K_p-K_c)^2$, $K=\alpha_A/\alpha_0$; GR: 0):
\begin{center}\footnotesize
\begin{tabular}{lrrrrrr}\toprule
EOS & $\Delta_{\rm BD}$ & $\Delta_{\rm TAL}$ & $|\Delta_{\rm TAL}-\Delta_{\rm BD}|/\sigma_\Delta$ & $\dot P^{\rm dip}_{\rm BD}$ (J1738) & $\dot P^{\rm dip}_{\rm TAL}$ (J1738) & $|{\rm diff}|/\sigma$\\\midrule
@TABPUL@
\bottomrule\end{tabular}\\[2pt]
Table 3. Today's errors: $\sigma_\Delta=@SIGD@$ (Voisin et al.\ 2020), $\sigma(\dot P^{\rm xs}_b)=@SIG1738@$ (Freire et al.\ 2012).
\end{center}

\textbf{Bounds.} With the Step A likelihood (six systems, central masses, white-dwarf $s=0$), the BD cap is reproduced ($\alpha_Y\le@B_BD_R271_AY@$, relative difference to Step A $@BCHK@$). On II-Fluid the same data give $\alpha_Y\le@B_TAL_R271_AY@$ ($1-\gamma\le@B_TAL_R271_G@$; $\Delta\chi^2=3.84$: $@B_TAL_R384_AY@$; C3.84: $@B_TAL_C384_AY@$), a factor @RATIOCAP@ weaker, still below the Cassini cap $@CASCAP@$. The benchmark respects Cassini and both 6-pulsar caps; the caps use the BD value of $\gamma$ and clocks following $g$ (H0, conditional). Consequence for Steps A/B: the 6-pulsar cap and the BepiColombo pre-registered cap $1-\gamma\le7.48\times10^{-6}$ belong to II-Conf; for II-Fluid the corresponding cap is $@B_TAL_R271_G@$. The bare mass enters both models identically and cancels in $\Delta\mathcal L$; all six systems lie in the massless regime (Step A, Sec.~5).

\section*{Part 3 --- does the difference survive nuisance refitting?}
Nuisances in every model: the EOS (library of @NLIB@ members --- the six named EOSs plus 20 EFT6 and 80 EFT10 draws of the r3 package; @NADM@ admissible: causal up to the $2.01\,M_\odot$ star and $M_{\max}\ge2.01\,M_\odot$), $\alpha_0^2\ge0$ (BD and TAL), pulsar masses (propagated from their published errors), and the $GM$ calibration (the factor $1+\alpha_A\alpha_B$ rescales all Keplerian masses equally; it shifts $s_A$ by $O(\alpha_0^2)$ and is absorbed). Channels: $\gamma$, $\Delta$ (J0337+1715), five $\dot P_b^{\rm xs}$, and the NICER radius of J0030 ($12.71\pm1.19$ km at $1.34\,M_\odot$). Truth: TAL at the benchmark for each of the six named EOSs; the table gives the smallest (EOS-robust) value.

\begin{center}\fontsize{6.6}{8}\selectfont\setlength{\tabcolsep}{2pt}
\begin{tabular}{lrrrrrrrrrr}\toprule
& \multicolumn{3}{c}{MORE, today's pulsars} & \multicolumn{3}{c}{MORE, pulsars $\times10$} & \multicolumn{3}{c}{MORE, only J0337 ($f$=@F3J@)} & \\
observable set & BD pre & BD post & GR post & BD pre & BD post & GR post & BD pre & BD post & GR post & $\hat u_{\rm BD}/u_{\rm true}$\\\midrule
@TAB3@
\bottomrule\end{tabular}\\[2pt]
Table 4. $\Delta\chi^2$ of the best BD and GR fit to noiseless TAL data (pre: same EOS and $\alpha_0$; post: EOS and $\alpha_0$ refitted).
\end{center}

\textbf{Single observables are absorbed.} (i) $\gamma$ alone: TAL and BD are identical. (ii) J0337 alone: with the same EOS BD reproduces the data exactly with $\alpha_0^2\to\alpha_0^2/2$; (iii) any set of dipole systems: with the same EOS exactly with $\alpha_0^2\to\alpha_0^2/4$. Post-refit $\Delta\chi^2=0$ (to rounding) because $s^{\rm TAL}/s^{\rm BD}=\tfrac12$ is the same at every mass, so there is no mass-dependent curvature to exploit; other EOSs with other $\alpha_0^2$ fit equally well (last column), the minimum is degenerate. SEP + dipoles without $\gamma$ survives only weakly (post-refit $\Delta\chi^2\approx0.03$ even with P10), because the dipole channels are much less precise than the SEP channel. (iv) $R$ or $\Lambda$ alone: the TAL$-$GR radius shift at $1.4\,M_\odot$ (SLy, $@DEF_DR@$ km) is absorbed by changing $\log_{10}p_1$ of the EOS by $@DEF_LP@$ dex ($\Lambda$: $@DEF_DL@$, i.e.\ $@DEF_LPL@$ dex).
\textbf{Combinations survive.} With $\gamma$ fixing $\alpha_0^2$ (identical in TAL and BD) BD must explain the strong-field data with $s'_A=s_A/2$; the same holds for SEP + dipole. Across the library $s_A(1.4401\,M_\odot)$ spans only @S144LO@--@S144HI@ (ratio @S144RAT@) and $R(1.34\,M_\odot)$ spans @R134LO@--@R134HI@ km, so no EOS halves $s_A$ (Figure 4). The residual is therefore set by measurement noise, not by EOS freedom.

\begin{center}\includegraphics[width=0.93\linewidth]{fig3_refit_survival_@LANG@.png}\\
\small Figure 3. Before vs.\ after refitting (dotted: $\Delta\chi^2=9$, dashed: 25).\end{center}
\begin{center}\includegraphics[width=0.66\linewidth]{fig4_eos_absorption_@LANG@.png}\\
\small Figure 4. Library EOSs (grey), named EOSs (circles) and the halved sensitivity BD would need (crosses).\end{center}

\section*{Part 4 --- measurements and the three-way simulated-data test}
\textbf{Matching.} Surviving channels and published precision: $\gamma$ --- Cassini $\sigma=2.3\times10^{-5}$ (Bertotti et al.\ 2003), BepiColombo MORE $\sigma_\gamma=@SG@$ (De Marchi \& Cascioli 2020; $1.2\times10^{-6}$ Iess et al.\ 2021; $2\times10^{-6}$ Milani et al.\ 2002); SEP $\Delta$ (J0337+1715) --- $\sigma=0.95\times10^{-6}$ (68\,\%, Voisin et al.\ 2020), newer 95\,\% limits $|\Delta|<1.5\times10^{-6}$ or $2.3\times10^{-6}$ depending on the noise model (Voisin et al.\ 2024, arXiv:2411.10066); dipole $\dot P_b^{\rm xs}$ --- the five published values of Table~3 and Step A. For future pulsar precision we use only the published SKA statement that SKA1-MID improves timing precision by about one order of magnitude and SKA2 by up to two (Shao et al.\ 2015, arXiv:1501.00058); scenarios P10 and P100 divide every pulsar error by 10 or 100. This linear scaling is an assumption, not a published projection for these systems. $\Lambda$ (Einstein Telescope, Cosmic Explorer) and NICER radii do not carry a surviving TAL$-$BD signal (Part 2) and enter only as EOS anchors.

\textbf{Test.} For each scenario and truth (TAL at the benchmark, GR, BD at the benchmark) @NMC@ data sets are drawn: the truth EOS is drawn from the admissible library and \emph{removed} from the fit library (out-of-family test), Gaussian noise is added to all @RD_ND@ channels, and GR, BD and TAL are each refitted (EOS, $\alpha_0^2\ge0$). A \textquotedblleft{}TAL claim\textquotedblright{} requires $\chi^2_{\rm GR}-\chi^2_{\rm TAL}\ge9$ (25) \emph{and} $\chi^2_{\rm BD}-\chi^2_{\rm TAL}\ge9$ (25). TAL and BD have the same number of parameters, so $\Delta$BIC equals $\Delta\chi^2$ between them.
\textbf{Thresholds.} $\Delta\chi^2\ge9$ and $\ge25$ are \emph{conventional fixed thresholds} (the one-parameter Gaussian $3\sigma$ and $5\sigma$ values), \emph{not} exact frequentist $3\sigma$/$5\sigma$ $p$-values: GR, BD and TAL are not nested, the EOS is a discrete composite nuisance profiled over a finite library, and $\alpha_0^2\ge0$ sits on a boundary. The false-claim rates are therefore measured, not assumed: Tables 5 and 6 give exact counts $k/N$ and one-sided 95\,\% Clopper--Pearson upper bounds ($0/@NMC@$ gives $<@CP4000@$, never \textquotedblleft{}zero\textquotedblright{}).
\textbf{Scenarios.} CUR: Cassini $\gamma$ and today's pulsar errors; MORE: $\sigma_\gamma=@SG@$; P10, P100: all six pulsar errors divided by 10 or 100; \textbf{MORE+J0337 $f$}: \emph{only} $\sigma_\Delta$ of J0337+1715 is divided by $f$ (here $f=@F3J@$, the noiseless value for $\Delta\chi^2=9$, and $f=1000$, the plateau), while the five dipole pulsars stay at today's errors.

\begin{center}\scriptsize\setlength{\tabcolsep}{2pt}
\begin{tabular}{llrrrrrr}\toprule
scenario & truth & $k/N$ ($\Delta\chi^2\!\ge\!9$) & rate / 95\,\% UB & $k/N$ ($\ge\!25$) & rate / 95\,\% UB & TAL$>$GR alone ($\ge\!9$) & median $\chi^2_{\rm BD}-\chi^2_{\rm TAL}$\\\midrule
@TAB4@
\bottomrule\end{tabular}\\[2pt]
Table 5. TAL claim (beats GR and BD) at the benchmark $\alpha_Y=@AYB@$; for GR and BD truth the entry is the one-sided 95\,\% Clopper--Pearson upper bound (UB) of the false-claim rate.
\end{center}

\textbf{Scan over the allowed BD space.} To avoid reading the false-claim rate off one benchmark point, BD data were simulated at 16 values of $\alpha_Y$ between $3\times10^{-6}$ and the Cassini cap, with the truth EOS drawn from the library (3000 runs) and for each of the six named EOSs (1000 runs each); GR data likewise (4000 + 6$\times$1000). \textquotedblleft{}Allowed\textquotedblright{} means $\alpha_Y\le@B_BD_R271_AY@$ (BD six-pulsar cap). Table 6 lists the pooled counts, the worst single cell and the empirical 99.865\,\% quantile of the claim statistic $\min(\Delta\chi^2_{\rm GR-TAL},\Delta\chi^2_{\rm BD-TAL})$ (one-sided $3\sigma$ tail $1.35\times10^{-3}$; the $5\sigma$ tail $2.9\times10^{-7}$ cannot be resolved with $\sim10^{5}$ runs and is only bounded).

\begin{center}\begin{minipage}{\linewidth}\centering\scriptsize\setlength{\tabcolsep}{2pt}
\begin{tabular}{llrrrlrr}\toprule
scenario & truth / $\alpha_Y$ range & $N$ & $k$ ($\ge\!9$) & rate UB & worst cell $k/N$ ($\alpha_Y$, EOS) & $k$ ($\ge\!25$) & $q_{0.99865}$\\\midrule
@TAB6@
\bottomrule\end{tabular}\\[2pt]
Table 6. False TAL claims over the scanned space. \textquotedblleft{}lib\textquotedblright{}: truth EOS drawn from the library; otherwise the named truth EOS. $q_{0.99865}$ is the empirical claim-statistic quantile (a claim needs $\ge9$).
\end{minipage}\end{center}

\textbf{Reading.} (a) TAL truth, recovery of a TAL claim ($\Delta\chi^2\ge9$): @RECMORE@ with MORE and today's pulsars, @REC10@ with P10, @REC100@ with P100 ($\ge25$: @REC10_5@, @REC100_5@); with only J0337 improved: @RECJ9@ at $f_{J0337}=@F3J@$ ($\ge25$: @RECJ9_5@) and @RECJL@ at $f_{J0337}=1000$ ($\ge25$: @RECJL_5@). (b) GR truth: at most @KGR@ false TAL claims in @NMC@ at the benchmark; pooled over the scan @GRPOOL_K@/@GRPOOL_N@ (upper bound @GRPOOL_CP@). TAL beats GR alone in $\le$ @FPGO@. (c) BD truth: at the benchmark at most @KBD@ ($\ge9$) and @KBD5@ ($\ge25$) false claims in @NMC@; over the allowed scan the worst cell is @ALLMAX_K@/@ALLMAX_N@ = @ALLMAX_R@ (@ALLMAX_SC@, $\alpha_Y=@ALLMAX_AY@$, EOS @ALLMAX_EOS@); for MORE+P10 it is @P10_MAXK@/@P10_MAXN@ = @P10_MAXR@ at $\alpha_Y=@P10_MAXAY@$ (@P10_MAXEOS@). Pooled over the allowed space (the five non-CUR scenarios pooled): @ALLPOOL_K@/@ALLPOOL_N@ = @ALLPOOL_R@, upper bound @ALLPOOL_CP@; the empirical 99.865\,\% quantile of the claim statistic never exceeds @QMAX@ (largest value seen @SMAX@) against the fixed threshold 9. The single-benchmark rate must therefore not be quoted as the false-claim probability. BD itself is recovered in @BDREC10@ (P10), @BDREC100@ (P100), @BDRECJ9@ (J0337 $f=@F3J@$) and @BDRECJL@ (J0337 $f=1000$).

\textbf{Precision requirement: all six channels versus J0337 alone.} Noiseless, EOS-robust (minimum over the six truth EOSs), BD refitted with free EOS and $\alpha_0^2$. \emph{All six pulsar channels} ($\Delta$ of J0337 and the five dipoles) divided by the same $f$: $\Delta\chi^2=9$ at $f=@F3@$, 25 at $f=@F5@$ (MORE). \emph{J0337 alone} ($\sigma_\Delta/f_{J0337}$, dipoles unchanged): $\Delta\chi^2=9$ is reached only at $f_{J0337}=@F3J@$, and the curve then saturates at $\Delta\chi^2=@JMAX@$ (the remaining information sits in $\gamma$ and the unchanged dipoles), so $\Delta\chi^2=25$ is @J25@ for any J0337 precision; with the all-six factor $@F3@$ applied to J0337 only, $\Delta\chi^2=@JAT_ALL6@<9$. With Cassini $\gamma$, J0337 alone never exceeds $@JCURMAX@$. The statement \textquotedblleft{}23.8 times better J0337\textquotedblright{} of r1 is therefore withdrawn: the factor belongs to all six channels together. Minimum $\alpha_Y$ for $\Delta\chi^2=9$ / 25 (noiseless): MORE @AMIN3_MORE@ / @AMIN5_MORE@; P10 @AMIN3_MORE_P10@ / @AMIN5_MORE_P10@; P100 @AMIN3_MORE_P100@ / @AMIN5_MORE_P100@; J0337 only ($f=@F3J@$) @AMIN3_MORE_J0337f9@ / @AMIN5_MORE_J0337f9@; ($f=1000$) @AMIN3_MORE_J0337f1000@ / @AMIN5_MORE_J0337f1000@.

\begin{center}\footnotesize
\begin{tabular}{llrrrr}\toprule
improved channels & $\gamma$ & $f$ for 9 & $f$ for 25 & $\sigma_\Delta$ for 9 & $\sigma_\Delta$ for 25\\\midrule
@TAB7@
\bottomrule\end{tabular}\\[2pt]
Table 7. Noiseless precision requirements at the benchmark $\alpha_Y=@AYB@$ ($\sigma_\Delta$ today $@SIGD@$).
\end{center}

(e) Today's published values (Cassini, J0337, five dipoles, NICER) give $\chi^2_{\rm GR}=@RD_GR@$, $\chi^2_{\rm BD}=@RD_BD@$, $\chi^2_{\rm TAL}=@RD_TAL@$ for @RD_ND@ data: no preference.

\begin{center}\includegraphics[width=0.93\linewidth]{fig5_simulation_@LANG@.png}\\
\small Figure 5. (a), (b) Distributions of $\chi^2_{\rm BD}-\chi^2_{\rm TAL}$ for the three truths (MORE+P10; MORE + J0337 only); (c) TAL-claim rate versus the true $\alpha_Y$ (solid: TAL truth; dotted: BD truth).\end{center}
\begin{center}\includegraphics[width=0.93\linewidth]{fig6_precision_false_positive_@LANG@.png}\\
\small Figure 6. (a) Noiseless $\Delta\chi^2$ against the improvement factor: all six pulsar channels versus J0337 alone; (b) false TAL claims for BD truth with 95\,\% Clopper--Pearson upper bounds (lines) and observed rates (dots).\end{center}

\section*{Conclusions}
\begin{itemize}\setlength{\itemsep}{1pt}
\item \textbf{Boundary.} Photons, atomic clocks and non-fluid test bodies are not derived from $\mathcal L_m=-e^{-\varphi}\varepsilon(n)$; the $\gamma$ calibration and the $\gamma$ + SEP discriminator are a conditional H0-level model test (non-fluid clocks and light follow $g_{\mu\nu}$), not a closed multi-sector theory.
\item On H-noV and the bare-mass branch TAL and Brans--Dicke are the same action; the $\xi\varphi^2\mathcal R$ route is DEF; the $F=e^{2\varphi}$ route is a non-constant-$\omega(\Phi)=2\pi/(\alpha_Y\Phi)$ Bergmann--Wagoner theory (constant-$\omega$ BD only with an additional factor $F$ in the kinetic term).
\item II-Fluid is the one fully defined branch with a genuinely different action. Its strong-field difference is a universal factor $\tfrac12$ in $s_A$; it hides from every single-channel test.
\item It becomes testable only by combining channels with different powers of $s_A$: $\gamma$ (power 0), SEP $\Delta$ (power 1), dipole radiation (power 2). Noiselessly, $\Delta\chi^2=9$ needs all six pulsar channels improved together by $@F3@$; J0337 alone must improve by $@F3J@$ and still saturates at $@JMAX@$; $\Delta\chi^2=25$ is not reachable that way.
\item Simulated-data error rates are measured, not assumed: benchmark 0/@NMC@ false claims means $<@CP4000@$ (95\,\%); the worst scanned allowed BD cell is @ALLMAX_R@; $\Delta\chi^2\ge9$ and $\ge25$ are conventional thresholds.
\item The BepiColombo GR counter-test stays valuable independently; on II-Fluid its pre-registered cap reads $1-\gamma\le@B_TAL_R271_G@$ instead of $7.48\times10^{-6}$.
\end{itemize}

\textbf{Limits.} Linear order in $\alpha_0$ for the library charges (coupled check $\le@RATIODEV@$); white-dwarf sensitivities set to 0; Gaussian independent likelihoods with the larger side of asymmetric errors; leading-order dipole formula; future pulsar precision by linear scaling; the EOS library is a finite set of draws, not a posterior; $\Lambda$ in the scalar models without the scalar tidal channel; no slow cosmological change of $\phi_0$; couplings of non-fluid matter are not defined by the action (H0 boundary); the noiseless requirements ignore propagated pulsar-mass noise, which the Monte Carlo includes. Reproducibility: the scripts reproduce every output byte for byte on the machine that wrote them; on another CPU or BLAS build use \texttt{--check-tol} (subtracted residuals such as $\Delta z$, $\Delta\Lambda$ and $\phi_0$ residuals can differ by $\sim10^{-11}$, physical observables and bounds agree to machine precision).

\section*{References}
{\footnotesize
Antoniadis J.\ et al.\ 2013, Science 340, 1233232 \textbullet{}
Bertolami O., Lobo F.\,S.\,N., P\'aramos J.\ 2008, PRD 78, 064036 \textbullet{}
Bertotti B., Iess L., Tortora P.\ 2003, Nature 425, 374 \textbullet{}
Brown J.\,D.\ 1993, CQG 10, 1579 \textbullet{}
Brown S.\,M.\ 2023, arXiv:2210.14025 \textbullet{}
Creci G., Hinderer T., Steinhoff J.\ 2023, PRD 108, 124073 \textbullet{}
Damour T., Esposito-Far\`ese G.\ 1992, CQG 9, 2093; 1993, PRL 70, 2220; 1996, PRD 54, 1474 \textbullet{}
De Marchi F., Cascioli G.\ 2020, CQG 37, 095007 \textbullet{}
Freire P.\,C.\,C.\ et al.\ 2012, MNRAS 423, 3328 \textbullet{}
Guo Y.\,J.\ et al.\ 2021, A\&A 654, A16 \textbullet{}
Hebeler K.\ et al.\ 2013, ApJ 773, 11 \textbullet{}
Hinderer T.\ 2008, ApJ 677, 1216 \textbullet{}
Kramer M.\ et al.\ 2021, PRX 11, 041050 \textbullet{}
Liu K.\ et al.\ 2020, MNRAS 499, 2276 \textbullet{}
Read J.\,S.\ et al.\ 2009, PRD 79, 124032 \textbullet{}
Riley T.\,E.\ et al.\ 2019, ApJL 887, L21 \textbullet{}
Shao L.\ et al.\ 2015, PoS(AASKA14)042, arXiv:1501.00058 \textbullet{}
Tolman R.\,C.\ 1930, Phys.\ Rev.\ 35, 875 \textbullet{}
Voisin G.\ et al.\ 2020, A\&A 638, A24; Voisin G.\ et al.\ 2024, arXiv:2411.10066 \textbullet{}
BepiColombo $\sigma_\gamma$ scenarios as in the Step B package (De Marchi \& Cascioli 2020; Iess et al.\ 2021; Milani et al.\ 2002) \textbullet{}
TAL corpus: Zenodo 10.5281/zenodo.23639084 (V23), 23727585 (V26), 23960821, 23964973; BepiColombo pre-registration r2: 10.5281/zenodo.25154786.}

\medskip{\footnotesize Code and data: \texttt{tal\_vs\_bd\_separation.py}, \texttt{tvb\_core.py}, \texttt{build\_docs.py} (each with \texttt{--check}; the first also \texttt{--check-tol}). \copyright{} 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) \textperiodcentered{} License: CC BY-NC 4.0 International --- Commercial use only with the author\textquotesingle{}s permission.}
\end{document}
"""

HU = PRE + r"""
{\Large\bfseries Az idővonzás törvényének (TAL) szétválasztása a GR-től és az illesztett Brans--Dicke-kontrolltól: hatásaudit, zavaró paraméterek újraillesztése és háromirányú szimulált adatpróba}\\[3pt]
Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) \hfill 2026.\,12.\,13.\\[2pt]
{\small Kutatási számítás, nem lektorált. Ebből a csomagból semmi nincs feltöltve vagy közzétéve. r2 változat: javított $\omega(\Phi)$-audit az $F=e^{2\varphi}$ útra, kimondott H0 anyagszektor-határ, csak-J0337 pontossági forgatókönyv, pontos téves-állítás számok Clopper--Pearson korlátokkal.}

\fbox{\begin{minipage}{0.97\linewidth}\small
\textbf{Az eredmény röviden.}
(0) \textbf{Anyagszektor-határ (H0).} A fotonok, az atomórák és a nem folyadék jellegű próbatestek \emph{nem} vezethetők le a folyadékhatásból, $\mathcal L_m=-e^{-\varphi}\varepsilon(n)$. A $\gamma$-kalibráció (Cassini, MORE) és a $\gamma$ + SEP diszkriminátor ezért \textbf{feltételes, H0-szintű modellpróba} (feltéve, hogy a nem folyadék jellegű órák és a fény a $g_{\mu\nu}$ metrikát követik), nem egyetlen variációs elvből levezetett, lezárt, többszektoros elmélet.
(1) A korpuszban felírt TAL-ágak közül a konformisan csatolt, hosszú hatótávú H-noV ág (II-Conf) a tömegtelen Jordan--Fierz--Brans--Dicke-elmélet, a csupasz tömeges ág a tömeges Brans--Dicke, a $\xi\varphi^2\mathcal R$ út pedig a Damour--Esposito-Far\`ese- (DEF-) osztály $\beta_0=\xi\alpha_Y/4\pi$ értékkel; ezekre $\Delta\mathcal L=0$ azonosan. Az $F=e^{2\varphi}$ út, $F\mathcal R/16\pi-(\partial\varphi)^2/(2\alpha_Y)$, Bergmann--Wagoner-elmélet \emph{nem állandó} $\omega(\Phi)=2\pi/(\alpha_Y\Phi)$ értékkel, $\Phi=F$ (az r1-ben egy fölösleges $\Phi$ szorzó állandóvá tette $\omega$-t); csak akkor állandó-$\omega$ Brans--Dicke ($\omega=2\pi/\alpha_Y$), ha a kinetikus tagot is megszorozzuk $F$-fel, és a gravitációs szektor egyezése önmagában nem bizonyít hatásazonosságot, ha anyagi csatolások is vannak.
(2) Az egyetlen pontosan definiált ág, amelynek hatása \emph{minden} metrikus skalár--tenzor kontrolltól eltér, a \textbf{II-Fluid} (V23 Formulation~II, V26 \textquotedblleft{}Branch II-Fluid\textquotedblright{}), anyagi Lagrange-sűrűsége $-e^{-\varphi}\varepsilon(n)$: $\Delta\mathcal L=e^{-4\varphi}\varepsilon(ne^{3\varphi})-e^{-\varphi}\varepsilon(n)=3p\,\varphi+O(\varphi^2)$. Porra eltűnik, ezért a $\gamma$, a Cassini és a BepiColombo nem látja.
(3) $\alpha_0$-ban lineáris rendben egzakt (Tolman-azonosság), a csatolt megoldó $\le@RATIODEV@$ pontossággal megerősíti: $s_A^{\rm TAL}=s_A^{\rm BD}/2$ minden csillagra és minden EOS-ra.
(4) $\alpha_Y=@AYB@$ mellett az $M,R,z_s,\Lambda$ eltérései $O(\alpha_0^2)\lesssim10^{-5}$ relatív nagyságúak, nem mérhetők; a különbség csak a skalártöltésekben van.
(5) Újraillesztés: a dipólsugárzás egymagában vagy az SEP egymagában (bármennyi pulzár, bármilyen tömeg) $\alpha_0$ újraillesztésével pontosan elnyelődik, $\Delta\chi^2_{\rm után}=0$. A különbség csak eltérő csatornák együttesében marad meg (főleg $\gamma$ + SEP; $\gamma$ + dipólus és SEP + dipólus a mai dipóluspontosság mellett csak gyengén), mert ekkor a BD-nek fele akkora érzékenységű EOS kellene; a @NADM@ elfogadható EOS egyike sem jár ennek közelében ($s_A$ tartománya $1{,}44\,M_\odot$-nél: @S144LO@--@S144HI@).
(6) Szimulált adatok (EOS újraillesztve, kihagyásos könyvtár; a $\Delta\chi^2\ge9$ és $\ge25$ \emph{hagyományos, rögzített küszöb}, nem pontos gyakorisági $3\sigma$/$5\sigma$ $p$-érték): MORE ($\sigma_\gamma=@SG@$) és a mai pulzárhibák mellett a TAL-állítás aránya @RECMORE@ (0/@NMC@). Zajmentesen a $\Delta\chi^2=9$-hez \textbf{mind a hat} pulzárcsatornát \emph{együtt} $f=@F3@$-szorosan kell javítani; \textbf{csak a J0337} javításához $f_{J0337}=@F3J@$ kell ($\sigma_\Delta\approx@SD3J@$), és utána $\Delta\chi^2=@JMAX@$-nél telítődik, így a $\Delta\chi^2=25$ a J0337 egymagában nem érhető el. Téves TAL-állítás a referenciapontban: igaz GR mellett @KGR@/@NMC@ (egyoldali 95\,\%-os Clopper--Pearson felső korlát $<@CP4000@$); igaz BD mellett legfeljebb @KBD@/@NMC@ a forgatókönyvekben (felső korlát $\le@CPKBD@$); a vizsgált megengedett BD $(\alpha_Y,{\rm EOS})$ térben a legrosszabb cella @ALLMAX_R@ (@ALLMAX_K@/@ALLMAX_N@), az összevont arány @ALLPOOL_R@ (felső korlát @ALLPOOL_CP@).
(7) Besorolás: a II-Fluid nem metrikus elmélet; az ismert $f(\varphi)\mathcal L_m$, $\mathcal L_m=-\varepsilon$ típusú nemminimális skalár--folyadék csatolások osztályába tartozik. II-Fluid ágon a 6-pulzáros plafon $\alpha_Y\le@B_TAL_R271_AY@$-re gyengül ($1-\gamma\le@B_TAL_R271_G@$).
\end{minipage}}

\section*{1. rész --- hatásaudit}
\textbf{Közös jelölés} ($G=c=1$): a skalárág korpuszbeli hatása
\[S=\int\! d^4x\sqrt{-g}\Big[\frac{\mathcal R}{16\pi}-\frac{1}{2\alpha_Y}\Big((\partial\varphi)^2+\frac{\varphi^2}{L^2}\Big)-\frac{\xi}{16\pi}\varphi^2\mathcal R\Big]+S_m ,\]
$f_L=e^{-\varphi}$ mellett (10.5281/zenodo.23960821 és 23964973; a \texttt{theory\_checks/checks.py} megtartja az opcionális $1/L^2$ csupasz tömeget és a $\xi$-tagot). A kanonikus DEF-tér $\phi=\sqrt{4\pi/\alpha_Y}\,\varphi$, így a kinetikus tagok pontosan egyeznek (sympy: igaz), $A(\phi)=e^{-\varphi}=e^{\alpha_0\phi}$, $\alpha_0=-\sqrt{\alpha_Y/4\pi}$; ebből $1-\gamma=2\alpha_Y/(\alpha_Y+4\pi)$.

\begin{center}\footnotesize
\begin{tabular}{>{\raggedright}p{3.0cm}>{\raggedright}p{3.3cm}>{\raggedright}p{4.9cm}>{\raggedright\arraybackslash}p{4.1cm}}
\toprule
ág (korpuszforrás) & definíció & Einstein-keretbeli megfelelő (sympy) & ítélet\\\midrule
H-noV, II-Conf (23960821, 23964973; A lépés) & $L\to\infty$, $\xi=0$, $S_m[A^2g]$ & DEF, $\alpha_0=-\sqrt{\alpha_Y/4\pi}$, $\beta_0=0$ (JFBD, $\omega_{\rm BD}=2\pi/\alpha_Y-3/2$) & $\Delta\mathcal L\equiv0$ a tömegtelen BD-hez képest; nem TAL-specifikus\\
csupasz tömeg, II-Conf & $\varphi^2/(2\alpha_YL^2)$ & DEF-potenciál $V=\tfrac12m^2\phi^2$, $m=1/L$; eltérés $=0$ & $\Delta\mathcal L\equiv0$ a tömeges BD-hez képest; nem TAL-specifikus\\
nemminimális $\xi\varphi^2\mathcal R$ (23964973, 1. táblázat) & $F=1-\xi\varphi^2$ & $A_*=e^{-\varphi}/\sqrt F$; $\alpha_0$ változatlan, $\beta_0=\xi\alpha_Y/4\pi$; $\beta_{\rm PPN}-1=\xi\alpha_Y^2/[2(\alpha_Y+4\pi)^2]$ & DEF-osztály (kvadratikus csatolás); spontán skalarizációhoz $\beta_0\lesssim-4{,}35$, azaz $\xi\lesssim@XICRIT@$ kellene\\
$F\mathcal R-\frac{1}{2\alpha_Y}(\partial\varphi)^2$, $F=e^{2\varphi}$ (23964973) & Jordan-alak, $\Phi=F$ & Bergmann--Wagoner, $\omega(\Phi)=2\pi/(\alpha_Y\Phi)$ (sympy; \emph{nem} állandó) & skalár--tenzor, nem állandó $\omega$; állandó-$\omega$ BD ($2\pi/\alpha_Y$) csak ha a kinetikus tagot is szorozza $F$; hatásazonosság nem bizonyított (az anyagi csatolások nyitottak)\\
exponenciális potenciál (23964973) & $Ae^{p\varphi}+\dots$ & új dimenziós állandó ($A$) kell; a korpuszban nincs értéke & nem pontosan definiált; nem használható\\
nemlokális Formulation I, V21 $f_L$-módok (23639084) & maghatás / algebrai lezárás & korpusz: \textquotedblleft{}egyik sor sem a (2) hatás EL-megoldása\textquotedblright{} & nem hatáságon alapul\\
\textbf{II-Fluid} (23639084 Formulation II \texttt{yukawa\_action\_el}; 23727585 \textquotedblleft{}Branch II-Fluid\textquotedblright{}) & $\mathcal L_m=-e^{-\varphi}\varepsilon(n)$ & egyetlen metrikus $A(\phi)$ sem adja vissza; a skalár forrása $\varepsilon$, nem $\varepsilon-3p$ & \textbf{eltér a tömegtelen és a tömeges BD-től és a DEF-től}; kiválasztva\\
\bottomrule
\end{tabular}\end{center}

\textbf{Az eltérő tag.} Azonos $\alpha_0$, azonos $L$ és $\xi=0$ mellett az illesztett BD-kontroll (II-Conf) $\mathcal L_m^{\rm BD}=-A^4\varepsilon(n/A^3)$ (a folyadék minimálisan csatol az $A^2g$ metrikához; $n$ a $g$-vel mért barionsűrűség), a II-Fluid pedig $\mathcal L_m^{\rm TAL}=-A\,\varepsilon(n)$, $A=e^{-\varphi}$. A kinetikus és a tömegtag pontosan kiesik:
\[\Delta\mathcal L=\mathcal L_{\rm TAL}-\mathcal L_{\rm BD}=\sqrt{-g}\,\big[e^{-4\varphi}\varepsilon(ne^{3\varphi})-e^{-\varphi}\varepsilon(n)\big]=\sqrt{-g}\,\Big[3p\,\varphi+\Big(\tfrac92(\varepsilon+p)c_s^2-\tfrac{15}{2}p\Big)\varphi^2+O(\varphi^3)\Big]\]
(sympy, általános $\varepsilon(n)$, $p=n\varepsilon'-\varepsilon$). SI-ben $\Delta\mathcal L_{\rm SI}=3p\,\varphi+\dots$, $p$ pascalban, $\varphi$ dimenziótlan. A GR-hez képest az eltérés a skalárszektor egésze: $\Delta\mathcal L_{\rm TAL-GR}=-\frac{1}{2\alpha_Y}[(\partial\varphi)^2+\varphi^2/L^2]-e^{-\varphi}\varepsilon(n)+\varepsilon(n)$. Porra ($\varepsilon=m_bn$) $\Delta\mathcal L\equiv0$ pontosan; sugárzásszerű $\varepsilon\propto n^{4/3}$ részre a BD lecsatol, a II-Fluid megtartja az $e^{-\varphi}$ szorzót.

\textbf{Mit változtat meg.} A skaláregyenlet $\Box\phi=4\pi\alpha_0A\varepsilon$ lesz (BD: $4\pi\alpha_0A^4(\varepsilon-3p)$), a hidrosztatikai egyenlet alakja viszont azonos: $p'=-(\varepsilon+p)(\nu'/2+\alpha_0\phi')$ (sympy: igaz). GR-háttéren a skalártöltés $\alpha_A/\alpha_0=4\pi\int S\,e^{(\nu+\lambda)/2}r^2dr/M$; a Tolman-azonossággal ($M=4\pi\int(\varepsilon+3p)e^{(\nu+\lambda)/2}r^2dr$) és $P\equiv4\pi\int p\,e^{(\nu+\lambda)/2}r^2dr$ jelöléssel
\[\frac{\alpha_A^{\rm BD}}{\alpha_0}=1-\frac{6P}{M},\qquad \frac{\alpha_A^{\rm TAL}}{\alpha_0}=1-\frac{3P}{M}\quad\Longrightarrow\quad s_A^{\rm TAL}=\tfrac12\,s_A^{\rm BD}.\]
A $\Delta\mathcal L$ tehát pontosan ezeket változtatja meg: az erős terű $\alpha_A$ skalártöltést (és $s_A$-t), így a J0337+1715 SEP-paraméterét ($\Delta$), a $\dot P_b^{\rm dip}$ dipólsugárzást és a testek csatolásának Nordtvedt-típusú részét (felére); $M$, $R$, $z_s$ és $\Lambda$ csak $O(\alpha_0^2)$ rendben változik. A gyenge terű $\gamma$ változatlan.

\textbf{Fizikai elfogadhatóság.} Kinetikus előjel $1/(2\alpha_Y)>0$ (nincs szellem), $m^2=1/L^2\ge0$ (vákuumban nincs tachion); $\varepsilon_{\rm eff}=A\varepsilon>0$; a hangsebesség $dp_{\rm eff}/d\varepsilon_{\rm eff}=dp/d\varepsilon$, az EOS-é (ellenőrizve $\le1$, legnagyobb $c_s^2=@CS2MAX@$ minden használt csillagban); minden csillag az emelkedő ágon van, $dM/dh_c>0$, $M_{\max}$ alatt (statikus fordulópont-kritérium, ahogy a korpusz V23-ban); a $\gamma$ a BD-é, ezért a Cassini és a MORE-protokoll változatlanul érvényes. \textbf{Nyitott pont, kimondva:} a II-Fluid a folyadék energiasűrűségének nem metrikus csatolása. Viszonya az irodalomhoz: a nemminimális $f(\varphi)\mathcal L_m$ skalár--anyag csatolások osztályába tartozik, ahol számít, hogy a héjon $\mathcal L_m=-\varepsilon$ vagy $p$ (Brown 1993; Bertolami, Lobo \& P\'aramos 2008). Nem új elméletosztály, de nem is Brans--Dicke és nem DEF.

\fbox{\begin{minipage}{0.97\linewidth}\small
\textbf{Anyagszektor-határ (H0).} Az $\mathcal L_m=-e^{-\varphi}\varepsilon(n)$ hatás csak az ideális folyadék csatolását definiálja. \textbf{A fotonok, az atomórák és a nem folyadék jellegű próbatestek nem vezethetők le belőle.} Minden alábbi eredmény, amely a $\gamma$-t (Cassini, MORE), az óra- és pályakalibrációt vagy a $\gamma$ + SEP diszkriminátort használja, a H0 hipotézist feltételezi --- a nem folyadék jellegű órák és a fény a $g_{\mu\nu}$ metrikát követik, a $\gamma$ a BD-é ---, ezért \textbf{feltételes, H0-szintű modellpróba}, nem egyetlen variációs elvből levezetett, lezárt, többszektoros elmélet. A barionáram és az off-shell anyagi változók, valamint az összes többi anyagszektor egyetlen hatásból való rögzítése nyitott feladat.
\end{minipage}}

\section*{2. rész --- előjeles eltérések azonos paramétereknél}
(Ennek a résznek és a 4. résznek minden eredménye az 1. rész H0-határához kötött: a nem folyadék jellegű órák és a fény a $g_{\mu\nu}$ metrikát követik.) Egyetlen megoldócsalád (\texttt{tvb\_core.py}): GR TOV, az A lépés DEF-megoldója a BD-re (II-Conf), és ugyanezek az egyenletek II-Fluid súlyokkal a TAL-ra; azonos EOS, azonos központi entalpia ($h_c$), azonos $\alpha_0=@A0B@$ ($\alpha_Y=@AYB@$, az A lépés EOS-robusztus 95\,\%-os plafonja, $1-\gamma=@OMG@$), $\phi_0=0$, azonos $G$-kalibráció. Hat EOS (SLy, APR4, MPA1, H4: Read és mtsai 2009; T1, T2: az r3 EFT6 családból), @NPTS@ csillag. A lineáris Tolman-töltések a csatolt BD-töltésekkel $\le@LINDEV@$ eltéréssel egyeznek; a $|\phi_0|$ maradék $\le@PHIRES@$.

\begin{center}\footnotesize
\begin{tabular}{lrrrrrrrr}\toprule
EOS & $R_{\rm GR}$ [km] & $z_s$ & $\Lambda_{\rm GR}$ & $s_{\rm BD}$ & $s_{\rm TAL}$ & $\Delta M/M$ (TAL$-$BD) & $\Delta R$ [km] & $\Delta\Lambda/\Lambda$\\\midrule
@TAB144@
\bottomrule\end{tabular}\\[2pt]
2. táblázat. $1{,}4401\,M_\odot$ tömegű csillagok (J0337+1715). $\Delta R$, $\Delta\Lambda$ rögzített $M$-nél.
\end{center}

Tartományok mind a @NPTS@ csillagra (relatív tömeg rögzített $h_c$-nél; $R$ km-ben, $z_s$ és $\Lambda$ rögzített $M$-nél):
$\Delta M/M$: TAL$-$GR $@RG_DM_TG@$, BD$-$GR $@RG_DM_BG@$, TAL$-$BD $@RG_DM_TB@$;
$\Delta R$: TAL$-$GR $@RG_DR_TG@$, BD$-$GR $@RG_DR_BG@$, TAL$-$BD $@RG_DR_TB@$;
$\Delta z_s$: TAL$-$GR $@RG_DZ_TG@$, BD$-$GR $@RG_DZ_BG@$, TAL$-$BD $@RG_DZ_TB@$;
$\Delta\Lambda/\Lambda$: TAL$-$GR $@RG_DL_TG@$, BD$-$GR $@RG_DL_BG@$, TAL$-$BD $@RG_DL_TB@$.
A skalármodellekben $\Lambda$ csak háttérbecslés (GR-árapályegyenlet a csatolt háttéren); a skalár-árapálycsatorna (Brown 2023; Creci, Hinderer \& Steinhoff 2023) szintén $O(\alpha_0^2)$, nem számoltuk. Ezek a számok $10^{3}$--$10^{6}$-szor a NICER- és GW-pontosság alatt vannak; semmit nem választanak szét.

\begin{center}\includegraphics[width=0.93\linewidth]{fig1_sensitivity_@LANG@.png}\\
\small 1. ábra. $s_A(M)$ a BD-re és a TAL-ra; a (b) panel a csatolt megoldó $s_{\rm TAL}/s_{\rm BD}-\tfrac12$ értékét mutatja.\end{center}
\begin{center}\includegraphics[width=0.93\linewidth]{fig2_signed_differences_@LANG@.png}\\
\small 2. ábra. Előjeles $O(\alpha_0^2)$ eltérések $M$-ben, $R$-ben, $z_s$-ben és $\Lambda$-ban.\end{center}

\textbf{Pulzármegfigyelhetők a referenciapontban} (csatolt megoldó töltései; $\Delta=\alpha_0^2(K_p-1)/(1+\alpha_0^2)$, $\dot P_b^{\rm dip}=-\frac{4\pi^2T_\odot\mu f(e)}{P_b}\alpha_0^2(K_p-K_c)^2$, $K=\alpha_A/\alpha_0$; GR: 0):
\begin{center}\footnotesize
\begin{tabular}{lrrrrrr}\toprule
EOS & $\Delta_{\rm BD}$ & $\Delta_{\rm TAL}$ & $|\Delta_{\rm TAL}-\Delta_{\rm BD}|/\sigma_\Delta$ & $\dot P^{\rm dip}_{\rm BD}$ (J1738) & $\dot P^{\rm dip}_{\rm TAL}$ (J1738) & $|{\rm elt.}|/\sigma$\\\midrule
@TABPUL@
\bottomrule\end{tabular}\\[2pt]
3. táblázat. Mai hibák: $\sigma_\Delta=@SIGD@$ (Voisin és mtsai 2020), $\sigma(\dot P^{\rm xs}_b)=@SIG1738@$ (Freire és mtsai 2012).
\end{center}

\textbf{Korlátok.} Az A lépés likelihoodjával (hat rendszer, központi tömegek, fehértörpe $s=0$) a BD-plafon visszajön ($\alpha_Y\le@B_BD_R271_AY@$, relatív eltérés az A lépéstől $@BCHK@$). II-Fluid ágon ugyanezek az adatok $\alpha_Y\le@B_TAL_R271_AY@$ korlátot adnak ($1-\gamma\le@B_TAL_R271_G@$; $\Delta\chi^2=3{,}84$: $@B_TAL_R384_AY@$; C3,84: $@B_TAL_C384_AY@$), ez @RATIOCAP@-szor gyengébb, de még a Cassini-plafon ($@CASCAP@$) alatt van. A referenciapont a Cassini- és mindkét 6-pulzáros plafonnak megfelel; a plafonok a BD-féle $\gamma$-t és a $g$-t követő órákat használják (H0, feltételes). Következmény az A és B lépésre: a 6-pulzáros plafon és a BepiColombo előregisztrált $1-\gamma\le7{,}48\times10^{-6}$ plafonja a II-Conf ághoz tartozik; II-Fluid ágon a megfelelő plafon $@B_TAL_R271_G@$. A csupasz tömeg mindkét modellben azonos módon szerepel, a $\Delta\mathcal L$-ben kiesik; mind a hat rendszer a tömegtelen tartományban van (A lépés, 5. szakasz).

\section*{3. rész --- túléli-e az eltérés a zavaró paraméterek újraillesztését?}
Zavaró paraméterek minden modellben: az EOS (@NLIB@ tagú könyvtár --- a hat nevesített EOS, valamint az r3 csomag 20 EFT6 és 80 EFT10 húzása; @NADM@ elfogadható: oksági a $2{,}01\,M_\odot$-es csillagig, és $M_{\max}\ge2{,}01\,M_\odot$), $\alpha_0^2\ge0$ (BD és TAL), a pulzártömegek (publikált hibáikból továbbvezetve) és a $GM$-kalibráció (az $1+\alpha_A\alpha_B$ szorzó minden Kepler-tömeget egyformán skáláz; $s_A$-t $O(\alpha_0^2)$-tel tolja el, elnyelődik). Csatornák: $\gamma$, $\Delta$ (J0337+1715), öt $\dot P_b^{\rm xs}$, és a J0030 NICER-sugara ($12{,}71\pm1{,}19$ km $1{,}34\,M_\odot$-nél). Igaz modell: TAL a referenciapontban mind a hat nevesített EOS-ra; a táblázat a legkisebb (EOS-robusztus) értéket adja.

\begin{center}\fontsize{6.6}{8}\selectfont\setlength{\tabcolsep}{2pt}
\begin{tabular}{lrrrrrrrrrr}\toprule
& \multicolumn{3}{c}{MORE, mai pulzárok} & \multicolumn{3}{c}{MORE, pulzárok $\times10$} & \multicolumn{3}{c}{MORE, csak J0337 ($f$=@F3J@)} & \\
megfigyelhető-készlet & BD előtte & BD utána & GR utána & BD előtte & BD utána & GR utána & BD előtte & BD utána & GR utána & $\hat u_{\rm BD}/u_{\rm igaz}$\\\midrule
@TAB3@
\bottomrule\end{tabular}\\[2pt]
4. táblázat. A legjobb BD- és GR-illesztés $\Delta\chi^2$-e zajmentes TAL-adatokra (előtte: azonos EOS és $\alpha_0$; utána: EOS és $\alpha_0$ újraillesztve).
\end{center}

\textbf{Az egyedi megfigyelhetők elnyelődnek.} (i) Csak $\gamma$: a TAL és a BD azonos. (ii) Csak J0337: azonos EOS-sal a BD $\alpha_0^2\to\alpha_0^2/2$ értékkel pontosan visszaadja az adatokat; (iii) bármennyi dipólusrendszer: azonos EOS-sal pontosan $\alpha_0^2\to\alpha_0^2/4$ értékkel. Az újraillesztés utáni $\Delta\chi^2=0$ (kerekítésen belül), mert az $s^{\rm TAL}/s^{\rm BD}=\tfrac12$ arány minden tömegen ugyanaz, így nincs kihasználható tömegfüggő görbület; más EOS más $\alpha_0^2$-tel ugyanilyen jól illeszkedik (utolsó oszlop), a minimum elfajult. A $\gamma$ nélküli SEP + dipólus kombináció csak gyengén él túl (újraillesztés után $\Delta\chi^2\approx0{,}03$ még P10 mellett is), mert a dipóluscsatornák jóval pontatlanabbak az SEP-csatornánál. (iv) Csak $R$ vagy $\Lambda$: a TAL$-$GR sugáreltolódást $1{,}4\,M_\odot$-nél (SLy, $@DEF_DR@$ km) az EOS $\log_{10}p_1$ paraméterének $@DEF_LP@$ dex-es változtatása elnyeli ($\Lambda$: $@DEF_DL@$, azaz $@DEF_LPL@$ dex).
\textbf{A kombinációk túlélnek.} Ha a $\gamma$ rögzíti $\alpha_0^2$-et (a TAL-ban és a BD-ben azonos), a BD-nek $s'_A=s_A/2$ érzékenységgel kellene megmagyaráznia az erős terű adatokat; ugyanez igaz SEP + dipólusra. A könyvtárban $s_A(1{,}4401\,M_\odot)$ csak @S144LO@--@S144HI@ között mozog (arány @S144RAT@), $R(1{,}34\,M_\odot)$ pedig @R134LO@--@R134HI@ km között, így egyetlen EOS sem felezi $s_A$-t (4. ábra). A maradékot tehát a mérési zaj szabja meg, nem az EOS szabadsága.

\begin{center}\includegraphics[width=0.93\linewidth]{fig3_refit_survival_@LANG@.png}\\
\small 3. ábra. Újraillesztés előtt és után (pontozott: $\Delta\chi^2=9$, szaggatott: 25).\end{center}
\begin{center}\includegraphics[width=0.66\linewidth]{fig4_eos_absorption_@LANG@.png}\\
\small 4. ábra. Könyvtári EOS-ok (szürke), nevesített EOS-ok (körök) és a BD-nek szükséges felezett érzékenység (keresztek).\end{center}

\section*{4. rész --- mérések és háromirányú szimulált adatpróba}
\textbf{Mérések hozzárendelése.} Túlélő csatornák és publikált pontosságuk: $\gamma$ --- Cassini $\sigma=2{,}3\times10^{-5}$ (Bertotti és mtsai 2003), BepiColombo MORE $\sigma_\gamma=@SG@$ (De Marchi \& Cascioli 2020; $1{,}2\times10^{-6}$ Iess és mtsai 2021; $2\times10^{-6}$ Milani és mtsai 2002); SEP $\Delta$ (J0337+1715) --- $\sigma=0{,}95\times10^{-6}$ (68\,\%, Voisin és mtsai 2020), újabb 95\,\%-os korlátok: $|\Delta|<1{,}5\times10^{-6}$ vagy $2{,}3\times10^{-6}$ a zajmodelltől függően (Voisin és mtsai 2024, arXiv:2411.10066); dipólus $\dot P_b^{\rm xs}$ --- a 3. táblázat és az A lépés öt publikált értéke. A jövőbeli pulzárpontossághoz csak a publikált SKA-állítást használjuk: az SKA1-MID nagyjából egy nagyságrenddel, az SKA2 legfeljebb kettővel javítja az időzítési pontosságot (Shao és mtsai 2015, arXiv:1501.00058); a P10 és P100 forgatókönyv minden pulzárhibát 10-zel, illetve 100-zal oszt. Ez a lineáris skálázás feltevés, nem ezekre a rendszerekre publikált előrejelzés. A $\Lambda$ (Einstein Telescope, Cosmic Explorer) és a NICER-sugarak nem hordoznak túlélő TAL$-$BD jelet (2. rész), csak EOS-horgonyként szerepelnek.

\textbf{A próba.} Minden forgatókönyvre és igaz modellre (TAL a referenciapontban, GR, BD a referenciapontban) @NMC@ adatkészletet húzunk: az igaz EOS-t az elfogadható könyvtárból húzzuk, és \emph{kivesszük} az illesztő könyvtárból (családon kívüli próba), mind a @RD_ND@ csatornához Gauss-zajt adunk, majd a GR-t, a BD-t és a TAL-t egyenként újraillesztjük (EOS, $\alpha_0^2\ge0$). TAL-állításhoz $\chi^2_{\rm GR}-\chi^2_{\rm TAL}\ge9$ (25) \emph{és} $\chi^2_{\rm BD}-\chi^2_{\rm TAL}\ge9$ (25) kell. A TAL-nak és a BD-nek azonos számú paramétere van, így köztük a $\Delta$BIC egyenlő a $\Delta\chi^2$-tel.
\textbf{Küszöbök.} A $\Delta\chi^2\ge9$ és $\ge25$ \emph{hagyományos, rögzített küszöb} (az egyparaméteres Gauss-féle $3\sigma$ és $5\sigma$ értékek), \emph{nem} pontos gyakorisági $3\sigma$/$5\sigma$ $p$-érték: a GR, a BD és a TAL nem egymásba ágyazott, az EOS véges könyvtáron profilozott diszkrét összetett zavaró paraméter, és $\alpha_0^2\ge0$ peremen van. A téves állítások arányát ezért mérjük, nem feltételezzük: az 5. és 6. táblázat pontos $k/N$ számokat és egyoldali 95\,\%-os Clopper--Pearson felső korlátokat ad (a $0/@NMC@$ eredmény $<@CP4000@$, soha nem \textquotedblleft{}nulla\textquotedblright{}).
\textbf{Forgatókönyvek.} CUR: Cassini-$\gamma$ és mai pulzárhibák; MORE: $\sigma_\gamma=@SG@$; P10, P100: mind a hat pulzárhiba 10-zel, illetve 100-zal osztva; \textbf{MORE+J0337 $f$}: \emph{csak} a J0337+1715 $\sigma_\Delta$ értékét osztjuk $f$-fel (itt $f=@F3J@$, a $\Delta\chi^2=9$ zajmentes értéke, és $f=1000$, a telítési szint), az öt dipólpulzár a mai hibán marad.

\begin{center}\scriptsize\setlength{\tabcolsep}{2pt}
\begin{tabular}{llrrrrrr}\toprule
forgatókönyv & igaz & $k/N$ ($\Delta\chi^2\!\ge\!9$) & arány / 95\,\% FK & $k/N$ ($\ge\!25$) & arány / 95\,\% FK & TAL$>$GR ($\ge\!9$) & medián $\chi^2_{\rm BD}-\chi^2_{\rm TAL}$\\\midrule
@TAB4@
\bottomrule\end{tabular}\\[2pt]
5. táblázat. TAL-állítás (a GR-t és a BD-t is veri) a referencia $\alpha_Y=@AYB@$ pontban; igaz GR és BD esetén a téves állítás arányának egyoldali 95\,\%-os Clopper--Pearson felső korlátja (FK) áll.
\end{center}

\textbf{Vizsgálat a megengedett BD-téren.} Hogy a téves állítás arányát ne egyetlen referenciapontból olvassuk le, BD-adatokat szimuláltunk 16 $\alpha_Y$ értéknél $3\times10^{-6}$ és a Cassini-plafon között, az igaz EOS-t a könyvtárból húzva (3000 futás) és mind a hat nevesített EOS-ra (egyenként 1000 futás); a GR-adatok hasonlóan (4000 + 6$\times$1000). \textquotedblleft{}Megengedett\textquotedblright{}: $\alpha_Y\le@B_BD_R271_AY@$ (a BD hat pulzáros plafonja). A 6. táblázat az összevont számokat, a legrosszabb cellát és az $\min(\Delta\chi^2_{\rm GR-TAL},\Delta\chi^2_{\rm BD-TAL})$ állítási statisztika empirikus 99,865\,\%-os kvantilisét adja (egyoldali $3\sigma$ farok $1{,}35\times10^{-3}$; az $5\sigma$ farok, $2{,}9\times10^{-7}$, kb. $10^{5}$ futással nem oldható fel, csak korlátozható).

\begin{center}\begin{minipage}{\linewidth}\centering\scriptsize\setlength{\tabcolsep}{2pt}
\begin{tabular}{llrrrlrr}\toprule
forgatókönyv & igaz / $\alpha_Y$-tartomány & $N$ & $k$ ($\ge\!9$) & arány FK & legrosszabb cella $k/N$ ($\alpha_Y$, EOS) & $k$ ($\ge\!25$) & $q_{0.99865}$\\\midrule
@TAB6@
\bottomrule\end{tabular}\\[2pt]
6. táblázat. Téves TAL-állítások a bejárt téren. \textquotedblleft{}lib\textquotedblright{}: az igaz EOS a könyvtárból húzva; egyébként a megnevezett igaz EOS. $q_{0.99865}$ az állítási statisztika empirikus kvantilise (az állításhoz $\ge9$ kell).
\end{minipage}\end{center}

\textbf{Értelmezés.} (a) Igaz TAL, a TAL-állítás visszanyerése ($\Delta\chi^2\ge9$): MORE és mai pulzárok mellett @RECMORE@, P10-zel @REC10@, P100-zal @REC100@ ($\ge25$: @REC10_5@, @REC100_5@); csak a J0337 javításával: @RECJ9@ $f_{J0337}=@F3J@$ mellett ($\ge25$: @RECJ9_5@) és @RECJL@ $f_{J0337}=1000$ mellett ($\ge25$: @RECJL_5@). (b) Igaz GR: a referenciapontban legfeljebb @KGR@ téves TAL-állítás @NMC@-ból; a bejárt térre összevonva @GRPOOL_K@/@GRPOOL_N@ (felső korlát @GRPOOL_CP@). A TAL egymagában a GR-t $\le$ @FPGO@ arányban veri. (c) Igaz BD: a referenciapontban legfeljebb @KBD@ ($\ge9$) és @KBD5@ ($\ge25$) téves állítás @NMC@-ból; a megengedett téren a legrosszabb cella @ALLMAX_K@/@ALLMAX_N@ = @ALLMAX_R@ (@ALLMAX_SC@, $\alpha_Y=@ALLMAX_AY@$, EOS: @ALLMAX_EOS@); a MORE+P10 esetén @P10_MAXK@/@P10_MAXN@ = @P10_MAXR@ $\alpha_Y=@P10_MAXAY@$ mellett (@P10_MAXEOS@). A megengedett térre összevonva (az öt nem-CUR forgatókönyv együtt): @ALLPOOL_K@/@ALLPOOL_N@ = @ALLPOOL_R@, felső korlát @ALLPOOL_CP@; az állítási statisztika empirikus 99,865\,\%-os kvantilise sehol nem haladja meg a @QMAX@ értéket (a legnagyobb látott érték @SMAX@) a rögzített 9-es küszöbbel szemben. Az egyetlen referenciapont aránya tehát nem idézhető a téves állítás valószínűségeként. Magát a BD-t @BDREC10@ (P10), @BDREC100@ (P100), @BDRECJ9@ (J0337 $f=@F3J@$) és @BDRECJL@ (J0337 $f=1000$) arányban nyerjük vissza.

\textbf{Pontossági követelmény: mind a hat csatorna, illetve csak a J0337.} Zajmentes, EOS-robusztus (a hat igaz EOS minimuma), BD szabad EOS-sal és $\alpha_0^2$-tel újraillesztve. \emph{Mind a hat pulzárcsatorna} (a J0337 $\Delta$-ja és az öt dipólus) ugyanazzal az $f$-fel osztva: $\Delta\chi^2=9$ $f=@F3@$-nál, 25 $f=@F5@$-nél (MORE). \emph{Csak a J0337} ($\sigma_\Delta/f_{J0337}$, a dipólusok változatlanok): $\Delta\chi^2=9$ csak $f_{J0337}=@F3J@$-nél érhető el, utána a görbe $\Delta\chi^2=@JMAX@$-nél telítődik (a maradék információ a $\gamma$-ban és a változatlan dipólusokban van), így a $\Delta\chi^2=25$ bármilyen J0337-pontosságnál @J25HU@; ha a hatcsatornás $@F3@$ tényezőt csak a J0337-re alkalmazzuk, $\Delta\chi^2=@JAT_ALL6@<9$. Cassini-$\gamma$ mellett a J0337 egymagában soha nem haladja meg a $@JCURMAX@$ értéket. Az r1 „23,8-szor pontosabb J0337” állítása ezért visszavonva: a tényező a hat csatornára együtt vonatkozik. A $\Delta\chi^2=9$ / 25 legkisebb $\alpha_Y$ értéke (zajmentes): MORE @AMIN3_MORE@ / @AMIN5_MORE@; P10 @AMIN3_MORE_P10@ / @AMIN5_MORE_P10@; P100 @AMIN3_MORE_P100@ / @AMIN5_MORE_P100@; csak J0337 ($f=@F3J@$) @AMIN3_MORE_J0337f9@ / @AMIN5_MORE_J0337f9@; ($f=1000$) @AMIN3_MORE_J0337f1000@ / @AMIN5_MORE_J0337f1000@.

\begin{center}\footnotesize
\begin{tabular}{llrrrr}\toprule
javított csatornák & $\gamma$ & $f$ 9-hez & $f$ 25-höz & $\sigma_\Delta$ 9-hez & $\sigma_\Delta$ 25-höz\\\midrule
@TAB7@
\bottomrule\end{tabular}\\[2pt]
7. táblázat. Zajmentes pontossági követelmények a referencia $\alpha_Y=@AYB@$ pontban (a mai $\sigma_\Delta=@SIGD@$).
\end{center}

(e) A mai publikált értékek (Cassini, J0337, öt dipólus, NICER) @RD_ND@ adatra $\chi^2_{\rm GR}=@RD_GR@$, $\chi^2_{\rm BD}=@RD_BD@$, $\chi^2_{\rm TAL}=@RD_TAL@$ értéket adnak: nincs preferencia.

\begin{center}\includegraphics[width=0.93\linewidth]{fig5_simulation_@LANG@.png}\\
\small 5. ábra. (a), (b) A $\chi^2_{\rm BD}-\chi^2_{\rm TAL}$ eloszlása a három igaz modellre (MORE+P10; MORE + csak J0337); (c) a TAL-állítás aránya az igaz $\alpha_Y$ függvényében (folytonos: igaz TAL; pontozott: igaz BD).\end{center}
\begin{center}\includegraphics[width=0.93\linewidth]{fig6_precision_false_positive_@LANG@.png}\\
\small 6. ábra. (a) Zajmentes $\Delta\chi^2$ a javulási tényező függvényében: mind a hat pulzárcsatorna, illetve csak a J0337; (b) téves TAL-állítások igaz BD esetén, 95\,\%-os Clopper--Pearson felső korláttal (vonal) és megfigyelt aránnyal (pont).\end{center}

\section*{Következtetések}
\begin{itemize}\setlength{\itemsep}{1pt}
\item \textbf{Határ.} A fotonok, az atomórák és a nem folyadék jellegű próbatestek nem vezethetők le az $\mathcal L_m=-e^{-\varphi}\varepsilon(n)$ hatásból; a $\gamma$-kalibráció és a $\gamma$ + SEP diszkriminátor feltételes, H0-szintű modellpróba (a nem folyadék jellegű órák és a fény a $g_{\mu\nu}$ metrikát követik), nem lezárt, többszektoros elmélet.
\item A H-noV és a csupasz tömeges ágon a TAL és a Brans--Dicke ugyanaz a hatás; a $\xi\varphi^2\mathcal R$ út DEF; az $F=e^{2\varphi}$ út nem állandó $\omega(\Phi)=2\pi/(\alpha_Y\Phi)$ értékű Bergmann--Wagoner-elmélet (állandó-$\omega$ BD csak a kinetikus tag további $F$ szorzójával).
\item A II-Fluid az egyetlen pontosan definiált ág valóban eltérő hatással. Erős terű eltérése egyetlen univerzális $\tfrac12$-es szorzó $s_A$-ban; elbújik minden egycsatornás próba elől.
\item Csak úgy válik tesztelhetővé, ha $s_A$ különböző hatványait mérő csatornákat kombinálunk: $\gamma$ (0. hatvány), SEP $\Delta$ (1.), dipólsugárzás (2.). Zajmentesen a $\Delta\chi^2=9$-hez mind a hat pulzárcsatornát együtt $@F3@$-szorosan kell javítani; a J0337-nek egymagában $@F3J@$-szorosan kell javulnia, és még így is $@JMAX@$-nél telítődik; a $\Delta\chi^2=25$ ezen az úton nem érhető el.
\item A szimulált adatok hibaarányait mérjük, nem feltételezzük: a referenciapont 0/@NMC@ téves állítása $<@CP4000@$ (95\,\%); a bejárt megengedett BD-tér legrosszabb cellája @ALLMAX_R@; a $\Delta\chi^2\ge9$ és $\ge25$ hagyományos küszöb.
\item A BepiColombo GR-ellenpróba ettől függetlenül értékes; II-Fluid ágon az előregisztrált plafon $1-\gamma\le@B_TAL_R271_G@$ lenne $7{,}48\times10^{-6}$ helyett.
\end{itemize}

\textbf{Korlátok.} A könyvtári töltések $\alpha_0$-ban lineáris rendűek (csatolt ellenőrzés $\le@RATIODEV@$); fehértörpe-érzékenység 0; Gauss-féle, független likelihoodok, aszimmetrikus hibák nagyobb oldala; vezető rendű dipólusképlet; a jövőbeli pulzárpontosság lineáris skálázással; az EOS-könyvtár véges számú húzás, nem poszterior; a skalármodellek $\Lambda$-ja skalár-árapálycsatorna nélkül; $\phi_0$ lassú kozmológiai változása nincs modellezve; a nem folyadék jellegű anyag csatolását a hatás nem definiálja (H0-határ); a zajmentes követelmények a pulzártömeg-zajt nem tartalmazzák, a Monte Carlo igen. Reprodukálhatóság: a szkriptek az író gépen minden kimenetet bájtra azonosan reprodukálnak; más CPU- vagy BLAS-építésen a \texttt{--check-tol} használandó (a kivonással képzett maradékok, mint $\Delta z$, $\Delta\Lambda$ és a $\phi_0$-maradék, $\sim10^{-11}$-gyel eltérhetnek, a fizikai megfigyelhetők és a korlátok gépi pontossággal egyeznek).

\section*{Hivatkozások}
{\footnotesize
Antoniadis J.\ és mtsai 2013, Science 340, 1233232 \textbullet{}
Bertolami O., Lobo F.\,S.\,N., P\'aramos J.\ 2008, PRD 78, 064036 \textbullet{}
Bertotti B., Iess L., Tortora P.\ 2003, Nature 425, 374 \textbullet{}
Brown J.\,D.\ 1993, CQG 10, 1579 \textbullet{}
Brown S.\,M.\ 2023, arXiv:2210.14025 \textbullet{}
Creci G., Hinderer T., Steinhoff J.\ 2023, PRD 108, 124073 \textbullet{}
Damour T., Esposito-Far\`ese G.\ 1992, CQG 9, 2093; 1993, PRL 70, 2220; 1996, PRD 54, 1474 \textbullet{}
De Marchi F., Cascioli G.\ 2020, CQG 37, 095007 \textbullet{}
Freire P.\,C.\,C.\ és mtsai 2012, MNRAS 423, 3328 \textbullet{}
Guo Y.\,J.\ és mtsai 2021, A\&A 654, A16 \textbullet{}
Hebeler K.\ és mtsai 2013, ApJ 773, 11 \textbullet{}
Hinderer T.\ 2008, ApJ 677, 1216 \textbullet{}
Kramer M.\ és mtsai 2021, PRX 11, 041050 \textbullet{}
Liu K.\ és mtsai 2020, MNRAS 499, 2276 \textbullet{}
Read J.\,S.\ és mtsai 2009, PRD 79, 124032 \textbullet{}
Riley T.\,E.\ és mtsai 2019, ApJL 887, L21 \textbullet{}
Shao L.\ és mtsai 2015, PoS(AASKA14)042, arXiv:1501.00058 \textbullet{}
Tolman R.\,C.\ 1930, Phys.\ Rev.\ 35, 875 \textbullet{}
Voisin G.\ és mtsai 2020, A\&A 638, A24; Voisin G.\ és mtsai 2024, arXiv:2411.10066 \textbullet{}
BepiColombo $\sigma_\gamma$ forgatókönyvek a B lépés csomagja szerint (De Marchi \& Cascioli 2020; Iess és mtsai 2021; Milani és mtsai 2002) \textbullet{}
TAL-korpusz: Zenodo 10.5281/zenodo.23639084 (V23), 23727585 (V26), 23960821, 23964973; BepiColombo-előregisztráció r2: 10.5281/zenodo.25154786.}

\medskip{\footnotesize Kód és adatok: \texttt{tal\_vs\_bd\_separation.py}, \texttt{tvb\_core.py}, \texttt{build\_docs.py} (mindegyik \texttt{--check} móddal; az első \texttt{--check-tol} móddal is). \copyright{} 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) \textperiodcentered{} Licenc: CC BY-NC 4.0 International --- Kereskedelmi hasznosítás kizárólag a szerző engedélyével.}
\end{document}
"""

def fill(tpl, v):
    for k in sorted(v, key=len, reverse=True):
        tpl = tpl.replace("@" + k + "@", v[k])
    left = re.findall(r"@[A-Z0-9_]+@", tpl)
    if left: raise SystemExit("unfilled placeholders: %s" % sorted(set(left)))
    return tpl

def build(outdir):
    N, P2, P3, PR = load()
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1", TZ="UTC")
    for lang, tpl, hu in (("EN", EN, False), ("HU", HU, True)):
        v = V(hu, N, P2, P3, PR); v["LANG"] = lang
        v["BABEL"] = r"\usepackage[magyar]{babel}" if hu else r"\usepackage[english]{babel}"
        v["PDFTITLE"] = ("TAL szétválasztása a GR-től és a Brans-Dicke-kontrolltól" if hu else "Separating TAL from GR and the matched Brans-Dicke control")
        tex = fill(tpl, v); fn = "tal_vs_bd_separation_r2_%s" % lang
        open(os.path.join(outdir, fn + ".tex"), "w", encoding="utf-8").write(tex)
        for _ in range(2):
            r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", fn + ".tex"], cwd=outdir, capture_output=True, text=True, env=env)
            if r.returncode: print(r.stdout[-3000:]); sys.exit(1)
        log = open(os.path.join(outdir, fn + ".log"), encoding="latin-1").read()
        bad = [l for l in log.splitlines() if ("Overfull" in l or "Missing character" in l or "Undefined control" in l)]
        if bad: print("\n".join(bad[:20])); sys.exit("layout problems in " + fn)
        for ext in (".aux", ".log", ".out"):
            p = os.path.join(outdir, fn + ext)
            if os.path.exists(p): os.remove(p)
        print("built", fn + ".pdf")

def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

if __name__ == "__main__":
    if "--check" in sys.argv:
        tmp = tempfile.mkdtemp(prefix="tvb_docs_")
        for fn in os.listdir(HERE):
            if fn.endswith((".json", ".csv", ".png")): shutil.copy(os.path.join(HERE, fn), tmp)
        shutil.copy(os.path.abspath(__file__), tmp)
        r = subprocess.run([sys.executable, os.path.join(tmp, "build_docs.py")], cwd=tmp, capture_output=True, text=True)
        if r.returncode: print(r.stdout, r.stderr); sys.exit(1)
        outs = ["tal_vs_bd_separation_r2_EN.tex", "tal_vs_bd_separation_r2_HU.tex", "tal_vs_bd_separation_r2_EN.pdf", "tal_vs_bd_separation_r2_HU.pdf"]
        bad = [f for f in outs if sha(os.path.join(tmp, f)) != sha(os.path.join(HERE, f))]
        shutil.rmtree(tmp)
        print("docs check: %d/%d files byte-identical" % (len(outs) - len(bad), len(outs)))
        if bad: print("differing:", bad); sys.exit(1)
    else:
        build(HERE)
