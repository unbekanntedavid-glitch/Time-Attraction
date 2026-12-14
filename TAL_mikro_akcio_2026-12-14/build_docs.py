#!/usr/bin/env python3
# Builds tal_micro_action_EN.tex / _HU.tex from micro_action_numbers.json and the CSV tables, and compiles both PDFs
# (pdflatex, fixed timestamps). Every number in the text is read from these files.
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
# Usage: python3 build_docs.py            (writes .tex and .pdf)
#        python3 build_docs.py --check    (rebuilds in a temporary folder and compares the .tex and .pdf bytes)
import csv, hashlib, json, math, os, re, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
EPOCH = "1765670400"
OUTS = ["tal_micro_action_EN.tex", "tal_micro_action_HU.tex", "tal_micro_action_EN.pdf", "tal_micro_action_HU.pdf"]

def load():
    N = json.load(open(os.path.join(HERE, "micro_action_numbers.json"), encoding="utf-8"))
    BB = list(csv.DictReader(open(os.path.join(HERE, "beta_bounds.csv"), encoding="utf-8")))
    return N, BB

def sci(x, nd=2, hu=False):
    if isinstance(x, str):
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

ST = {"EN": {"pass": "pass", "conditional": "conditional", "prediction": "prediction", "constrained": "constrained", "open": "open"},
      "HU": {"pass": "megfelel", "conditional": "feltételes", "prediction": "jóslat", "constrained": "korlátozott", "open": "nyitott"}}

def tex_label(t):
    t = t.replace("_", r"\_").replace("^", r"\^{}").replace("~", r"$\sim$").replace("|", r"$|$")
    return t

def V(hu, N, BB):
    S = lambda x, nd=3: sci(x, nd, hu); F = lambda x, nd=3: fx(x, nd, hu)
    v = {}; a = N["anchors"]; R = N["U2Y"]; A = N["aether"]; E = N["em"]; bu = N["bounds_used"]
    v["AYB"] = S(a["alphaY_bench"], 4); v["XB"] = S(a["x_bench"], 4); v["WLO"] = S(a["gate_window"][0], 3); v["WHI"] = S(a["gate_window"][1], 3)
    v["YWLO"] = S(R["window"][0]); v["YWHI"] = S(R["window"][1]); v["LMIN"] = S(R["lambda_min"]); v["LVAL"] = S(R["lambda_valid_max"])
    v["MLO"] = S(R["mass_eV_range"][0], 2); v["MHI"] = S(R["mass_eV_range"][1], 2)
    v["OMG"] = S(R["omg_bench"]); v["A1W"] = S(R["alpha1_weak"]); v["A1SLY"] = S(R["alpha1hat_J1738"]["SLy"])
    v["A1MIN"] = S(min(R["alpha1hat_J1738"].values())); v["A1MAX"] = S(max(R["alpha1hat_J1738"].values()))
    v["SEP"] = S(R["sep_J0337_SLy"]); v["SEPLO"] = S(R["sep_J0337_range"][0]); v["SEPHI"] = S(R["sep_J0337_range"][1])
    v["DCE"] = S(R["dc_eff_at_lvalid"]); v["DGE"] = S(R["dgamma_eff_at_lvalid"]); v["CT"] = S(R["c_tilt_min"]); v["C14R"] = S(R["c14_room_alpha1hat"])
    v["ETA"] = S(R["eta_TiPt"]); v["ETB"] = S(R["eta_BeTi"]); v["CMP"] = S(R["compare_u_frame_max_rel_diff"], 2); v["SDEV"] = S(R["s_ratio_rows_max_abs_dev"], 2)
    v["PHILAB"] = S(R["phi_lab"]); v["PHILOC"] = S(R["phi_local_at_lvalid"]); v["PHICOS"] = S(R["phi_cosmic_tracking_at_lvalid"])
    v["NASS"] = str(N["symbolic"]["n_assertions"]); v["MSIG"] = F(R["omg_bench"] / a["sigma_MORE"], 2)
    v["LMICV"] = S(a["lim_MICROSCOPE"]); v["LBETI"] = S(a["lim_EW_BeTi"], 2); v["LBEAL"] = S(a["lim_EW_BeAl"], 2); v["LSEP"] = S(a["lim_SEP_J0337"], 2)
    v["LCLK"] = S(a["lim_clock_alpha"], 2); v["GWLO"] = S(a["gw_speed"][0], 1); v["GWHI"] = S(a["gw_speed"][1], 1); v["CAS"] = S(a["cassini"], 2)
    v["SHLO"] = S(bu["shapiro"]["lo"], 2); v["SHHI"] = S(bu["shapiro"]["hi"], 2); v["A1BLO"] = S(bu["a1hat"]["lo"], 2); v["A1BHI"] = S(bu["a1hat"]["hi"], 2)
    v["A2H"] = S(bu["a2hat"]["b"], 2)
    # aether
    v["C1"] = S(A["c1"], 2); v["C2"] = S(A["c2"], 7); v["C3"] = S(A["c3"], 11); v["C4"] = S(A["c4"], 2); v["C13"] = S(A["c13"], 1); v["C14"] = S(A["c14"], 2)
    v["C2L"] = S(A["c2_spin0_luminal"], 7); v["DC2"] = S(A["dc2"], 1)
    v["SP2"] = S(A["spin2_speed_minus_1"], 1); v["SP1"] = F(A["speed2_spin1"], 3); v["SP0"] = S(A["spin0_speed_minus_1"], 3)
    v["E1"] = S(A["energy_spin1"], 2); v["E0"] = S(A["energy_spin0"], 3); v["GCN"] = S(A["Gcosmo_over_GN"] - 1, 2); v["GN"] = S(A["GN_over_G"] - 1, 2)
    v["AE1"] = S(A["alpha1"], 3); v["AE2"] = S(A["alpha2"], 3); v["A1T"] = S(A["alpha1hat_total"]["SLy"]); v["A1TMIN"] = S(min(A["alpha1hat_total"].values()))
    v["A1TMAX"] = S(max(A["alpha1hat_total"].values())); v["A1WT"] = S(A["alpha1_weak_total"]); v["A2Q"] = S(A["alpha2_TAL_quadratic_scale"], 2)
    v["DC2H"] = S(A["dc2_max_alpha2hat"], 2); v["DC2O"] = S(A["dc2_max_alpha2_oost"], 2); v["DC2W"] = S(A["dc2_max_alpha2_weak"], 2); v["DC2REL"] = S(A["dc2_rel_window_alpha2hat"], 1)
    # EM
    Q = E["Q"]
    for m in Q:
        v["Q" + m.upper()] = S(Q[m], 3)
    b = E["bounds"]
    v["BMIC"] = S(b["MICROSCOPE"]["beta_max"]); v["BEWT"] = S(b["EW_BeTi"]["beta_max"]); v["BEWA"] = S(b["EW_BeAl"]["beta_max"]); v["BCLK"] = S(b["CLOCK_alpha"]["beta_max"])
    v["BMICLO"] = S(b["MICROSCOPE"]["beta_lo_2sigma"]); v["BMICHI"] = S(b["MICROSCOPE"]["beta_hi_2sigma"])
    v["BCLKLO"] = S(b["CLOCK_alpha"]["beta_lo_2sigma"]); v["BCLKHI"] = S(b["CLOCK_alpha"]["beta_hi_2sigma"])
    v["DEMIC"] = S(b["MICROSCOPE"]["d_e_max"]); v["CMIC"] = S(b["MICROSCOPE"]["coefficient"]); v["DQMIC"] = S(b["MICROSCOPE"]["dQ"])
    v["CLKR"] = F(E["clock_over_microscope"], 0); v["DAA"] = S(E["dalpha_over_alpha_annual_at_beta_best"]); v["AYBA"] = S(E["amp_YbE3E2_at_beta_best"])
    v["ATH"] = S(E["amp_Th229_at_beta_best"]); v["AYBR"] = S(E["amp_YbE3E2_over_meas_sigma"], 2); v["ATHR"] = F(E["amp_Th229_over_meas_sigma"], 2)
    v["ADOT"] = S(E["adot_over_alpha_per_yr_at_beta_best"], 2); v["DADEC"] = S(E["dalpha_dec_at_beta_best"], 2); v["PHIDEC"] = S(E["phi_dec_at_lvalid"])
    v["SRCSH"] = S(E["source_shift_xbetaQ_max"], 2); v["YUKF"] = S(1 - E["yukawa_factor_1AU_at_lmin"], 2)
    v["CHICMB"] = F(E["chi_max_cmb_rad"] * 180 / math.pi, 2); v["CHIRG"] = F(E["chi_max_rg_rad"] * 180 / math.pi, 1)
    v["DPHICMB"] = S(E["dphi_cmb_at_lvalid"]); v["DPHICMBMIN"] = S(E["dphi_cmb_at_lmin"], 2); v["DPHIRG"] = S(E["dphi_rg"])
    v["THCMB"] = S(E["theta1_max_cmb_at_lvalid"], 2); v["THCMBMIN"] = S(E["theta1_max_cmb_at_lmin"], 2); v["THRG"] = S(E["theta1_max_rg"], 2)
    v["THCENT"] = S(E["theta1_for_cmb_central_at_lvalid"], 2); v["CHI1"] = S(E["chi_at_theta1_unity_cmb_lvalid_rad"], 2); v["LCROSS"] = S(E["lambda_cross_cmb_rg"], 2)
    ep = E["eta_pairs"]
    v["ETAAP"] = S(ep["Al-Pt"]["eta_per_beta"]); v["ETATP"] = S(ep["Ti-Pt"]["eta_per_beta"])
    sc = N["status_count"]
    for k in ("pass", "conditional", "prediction", "constrained", "open", "parameter"):
        v["N" + k.upper()] = str(sc[k])
    v["NTESTS"] = str(len(N["tests"]))
    # tables
    lang = "HU" if hu else "EN"
    rows = []
    names = {"omg_bench": "$1-\\gamma$", "alpha1_weak": "$\\alpha_1$ (weak field)" if not hu else "$\\alpha_1$ (gyenge tér)",
             "alphaY_window_lo": "$\\alpha_Y$ window, low" if not hu else "$\\alpha_Y$ ablak, alsó", "alphaY_window_hi": "$\\alpha_Y$ window, high" if not hu else "$\\alpha_Y$ ablak, felső",
             "lambda_min": "$\\lambda_{\\min}$ [m]", "lambda_valid_max": "$\\lambda_{\\max}$ [m]", "dc_eff_at_lvalid": "$c_{GW}-c_{EM}$",
             "dgamma_eff_at_lvalid": "$\\gamma_{GW}-\\gamma_{EM}$", "c_tilt_min": "$c_1$ minimum" if not hu else "$c_1$ minimum", "c14_room_alpha1hat": "$c_{14}$ room" if not hu else "$c_{14}$ tartalék",
             "alpha1hat_SLy": "$\\hat\\alpha_1$(J1738), SLy"}
    for k in ["omg_bench", "alpha1_weak", "alpha1hat_SLy", "alphaY_window_lo", "alphaY_window_hi", "lambda_min", "lambda_valid_max", "dc_eff_at_lvalid", "dgamma_eff_at_lvalid", "c_tilt_min", "c14_room_alpha1hat"]:
        c = R["compare_u_frame"][k]
        rows.append("%s & %s & %s & %s \\\\" % (names[k], S(c["action"], 6), S(c["u_frame"], 6), S(c["rel_diff"], 1)))
    v["CROWS"] = "\n".join(rows)
    rows = []
    for k, d in ep.items():
        rows.append("%s & %s & %s & %s \\\\" % (k.replace("-", "--"), S(d["dQ"]), S(d["eta_per_beta"]), S(d["eta_at_beta_best"])))
    v["EROWS"] = "\n".join(rows)
    lab = {"MICROSCOPE": "MICROSCOPE Ti--Pt", "EW_BeTi": "E\\\"ot-Wash Be--Ti", "EW_BeAl": "E\\\"ot-Wash Be--Al", "CLOCK_alpha": ("Yb$^+$ E3/E2 annual" if not hu else "Yb$^+$ E3/E2 éves")}
    rows = []
    for r in BB:
        rows.append("%s & %s & %s & %s & %s & [%s;\\ %s] \\\\" % (lab[r["test"]], S(r["measured"], 2), S(r["limit"], 2), S(r["coefficient"]), S(r["beta_max"]), S(r["beta_lo_2sigma"], 2), S(r["beta_hi_2sigma"], 2)))
    v["BROWS"] = "\n".join(rows)
    rows = []
    for t in N["tests"]:
        val = t["value"]; key = t["key"]
        if key in ("fluid", "lpi", "lli", "micro"):
            vs = "--"
        else:
            vs = S(float(val), 3)
        lo, hi = float(t["bound_lo"]) if not isinstance(t["bound_lo"], str) else float("nan"), float(t["bound_hi"]) if not isinstance(t["bound_hi"], str) else float("nan")
        if lo != lo and hi != hi:
            bs = "--"
        elif hi != hi:
            bs = "$\\ge$ " + S(lo, 3)
        elif lo == hi:
            bs = S(lo, 3)
        else:
            bs = "[%s;\\ %s]" % (S(lo, 2), S(hi, 2))
        if key.startswith("em_"):
            bs = "(korlát)" if hu else "(bound)"
        rows.append("%s & %s & %s & %s \\\\" % (LBL[lang][key], vs, bs, ST[lang][t["status"]]))
    v["TROWS"] = "\n".join(rows)
    return v

LBL = {"EN": dict(fluid=r"fluid limit $=$ II-Fluid source $e^{-\varphi}\varepsilon$", tolman=r"$s/s_{BD}$ (Tolman)", wep_mic=r"MICROSCOPE $\eta$(Ti,Pt)",
                  wep_ew=r"E\"ot-Wash $\eta$(Be,Ti)", cassini=r"Cassini $1-\gamma$", more=r"MORE $(1-\gamma)/\sigma$", sep=r"PSR J0337 $\Delta$ (SLy)",
                  cgw=r"$c_{GW}-c_{EM}$ (path mean, 100 pc)", shapiro=r"$\gamma_{GW}-\gamma_{EM}$ (100 pc)", a1hat=r"$\hat\alpha_1$ J1738, TAL $+$ aether",
                  a2hat=r"$\hat\alpha_2$, aether benchmark", weak=r"weak-field $\alpha_1$, TAL $+$ aether", speeds=r"aether speed$^2-1$ (min)",
                  bbn=r"$G_{\rm cosmo}/G_N-1$", c13=r"$|c_{13}|$", tilt=r"aether stiffness $c_1$", lpi=r"redshift $\alpha_{rs}$, clock ratios",
                  lli=r"matter-sector Lorentz invariance", em_beta=r"extra EM $|\beta|$, MICROSCOPE", em_clock=r"extra EM $|\beta|$, clocks",
                  em_theta=r"parity-odd $|\theta_1|$, radio galaxies", **{"lambda": r"Yukawa range $\lambda$ [m]"}, alphaY=r"$\alpha_Y$ window",
                  micro=r"local action, all SM fields", radiative=r"$\beta=0$ under quantum corrections"),
       "HU": dict(fluid=r"folyadékhatár $=$ II-Fluid forrás $e^{-\varphi}\varepsilon$", tolman=r"$s/s_{BD}$ (Tolman)", wep_mic=r"MICROSCOPE $\eta$(Ti,Pt)",
                  wep_ew=r"E\"ot-Wash $\eta$(Be,Ti)", cassini=r"Cassini $1-\gamma$", more=r"MORE $(1-\gamma)/\sigma$", sep=r"PSR J0337 $\Delta$ (SLy)",
                  cgw=r"$c_{GW}-c_{EM}$ (útátlag, 100 pc)", shapiro=r"$\gamma_{GW}-\gamma_{EM}$ (100 pc)", a1hat=r"$\hat\alpha_1$ J1738, TAL $+$ éter",
                  a2hat=r"$\hat\alpha_2$, éter referenciapont", weak=r"gyenge tér $\alpha_1$, TAL $+$ éter", speeds=r"éter sebesség$^2-1$ (min)",
                  bbn=r"$G_{\rm cosmo}/G_N-1$", c13=r"$|c_{13}|$", tilt=r"éter merevség $c_1$", lpi=r"vöröseltolódás $\alpha_{rs}$, óraarányok",
                  lli=r"anyagszektor Lorentz-invariancia", em_beta=r"extra EM $|\beta|$, MICROSCOPE", em_clock=r"extra EM $|\beta|$, órák",
                  em_theta=r"paritássértő $|\theta_1|$, rádiógalaxisok", **{"lambda": r"Yukawa-hatótáv $\lambda$ [m]"}, alphaY=r"$\alpha_Y$ ablak",
                  micro=r"lokális hatás, minden SM-mező", radiative=r"$\beta=0$ kvantumkorrekciókkal")}

import docs_ext
for _l in ("EN", "HU"):
    LBL[_l].update(docs_ext.LBL_ADD[_l]); ST[_l].update(docs_ext.ST_ADD[_l])

PRE = r"""\documentclass[10pt,a4paper]{article}
\usepackage[T1]{fontenc}\usepackage[utf8]{inputenc}\usepackage{lmodern}
@BABEL@
\usepackage[margin=1.9cm]{geometry}\usepackage{amsmath,amssymb}\usepackage{booktabs}\usepackage{graphicx}\usepackage{array}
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
{\Large\bfseries A microscopic action for the TAL candidate U2-Y}\\[4pt]
{\large Field equations, fluid limit, clocks, and an optional extra electromagnetic coupling}\\[6pt]
David Szabolcsi (ORCID: 0009-0005-6300-074X)\quad\textperiodcentered\quad 14 December 2026\\[2pt]
{\small Companion of the off-shell action gate (10.5281/zenodo.25165325), the separation package r2 (10.5281/zenodo.25159054) and the u-frame search (2026-12-13)}
\end{center}

\noindent\fbox{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule}{\small
\textbf{Chronology and status.} The priority pre-registration for classifying the real BepiColombo/MORE result is Zenodo 10.5281/zenodo.25154786 (2026-12-13 12:56:24 UTC = 13:56:24 CET); the eight-band pre-registration 10.5281/zenodo.25157418 is secondary. Neither is changed or reinterpreted here. The action below is a candidate microscopic completion of the U2-Y frame, written after both pre-registrations; it must not be used to re-sort their bands. There is no positive TAL observation; everything below is a consistency analysis of a hypothesis.}}

\section*{Abstract}
The u-frame search left one candidate, U2-Y, that passes the listed tests conditionally: an Einstein-aether unit vector $u^\mu$, every Standard-Model field on $\tilde g=g+(1-e^{-2\varphi})\,u\otimes u$, and a Yukawa time scalar $\varphi$. Here these ingredients are written as one explicit action $S[g,\varphi,u,\lambda_u,\psi_{SM},A_\mu]$: Einstein--Hilbert gravity, the scalar with a Yukawa mass, the aether with couplings $c_1$--$c_4$ and Lagrange multiplier $\lambda_u$, Dirac fermions through a tetrad of $\tilde g$, gauge fields and the Maxwell term on $\tilde g$. We derive the metric, scalar, aether and Maxwell equations and verify with @NASS@ sympy assertions that the fluid limit reproduces the II-Fluid source $e^{-\varphi}\varepsilon$ of the gate exactly, that $s=s_{BD}/2$, and that the U2-Y numbers follow from the action (largest relative difference to the u-frame package $@CMP@$). All atomic and nuclear clocks tick in $\tilde g$ proper time: the redshift is universal ($\alpha_{rs}=0$) and clock ratios are constant. An aether benchmark point meets every listed aether bound, but $\hat\alpha_2$ requires $c_2$ to equal $c_{14}/(1-2c_{14})$ within $@DC2H@$ (relative $@DC2REL@$); this tuning is stated openly. An optional extra coupling $f(\varphi)F^2$ with $f=e^{\beta\varphi}$ gives $\Delta\alpha_{EM}/\alpha_{EM}=-\beta\,\Delta\varphi$, a composition-dependent force and clock-ratio modulation; MICROSCOPE gives $|\beta|\le @BMIC@$, atomic clocks $|\beta|\le @BCLK@$. A parity-odd term $\theta_1\varphi F\tilde F$ rotates polarisation by $\theta_1\Delta\varphi/2$ with $\Delta\varphi\lesssim10^{-12}$, so it is effectively untested ($|\theta_1|\lesssim @THRG@$). Neither extra term is required by any measurement. Of @NTESTS@ rows of the rerun test list, @NPASS@ pass, @NCONDITIONAL@ are conditional, @NPREDICTION@ is a prediction (MORE), @NCONSTRAINED@ are bounds on the optional terms and @NOPEN@ is open; none fails.

\section{The action}
Signature $(-,+,+,+)$, $x^0=ct$, $\varphi$ and $u^\mu$ dimensionless, $u_\mu=g_{\mu\nu}u^\nu$, $x\equiv\alpha_0^2=\alpha_Y/4\pi=@XB@$ at the benchmark $\alpha_Y=@AYB@$. The action is $S=S_g+S_\varphi+S_{\ae}+S_{SM}[\tilde g,\tilde e;\psi,A]\,(+S_{EM}')$ with
\begin{align}
S_g&=\frac{c^3}{16\pi G}\int d^4x\sqrt{-g}\,R,\qquad
S_\varphi=-\frac{c^3}{2\alpha_Y G}\int d^4x\sqrt{-g}\,\Big[g^{\mu\nu}\partial_\mu\varphi\,\partial_\nu\varphi+\frac{\varphi^2}{\lambda^2}\Big],\\
S_{\ae}&=\frac{c^3}{16\pi G}\int d^4x\sqrt{-g}\,\Big[-K^{\alpha\beta}{}_{\mu\nu}\nabla_\alpha u^\mu\nabla_\beta u^\nu+\lambda_u\,(g_{\mu\nu}u^\mu u^\nu+1)\Big],\\
K^{\alpha\beta}{}_{\mu\nu}&=c_1g^{\alpha\beta}g_{\mu\nu}+c_2\delta^\alpha_\mu\delta^\beta_\nu+c_3\delta^\alpha_\nu\delta^\beta_\mu-c_4u^\alpha u^\beta g_{\mu\nu},\\
\tilde g_{\mu\nu}&=g_{\mu\nu}+\big(1-e^{-2\varphi}\big)u_\mu u_\nu,\qquad \tilde e^{\hat0}=e^{-\varphi}\,(-u_\mu dx^\mu),\quad \tilde e^{\hat\imath}=e^{\hat\imath}\ \ (e^{\hat\imath}\perp u),\\
S_{SM}&=\frac1c\int d^4x\sqrt{-\tilde g}\,\Big[\sum_f\bar\psi_f\big(i\hbar c\,\gamma^a\tilde e_a{}^\mu\tilde D_\mu-m_fc^2\big)\psi_f-\frac{1}{4\mu_0}\tilde g^{\mu\alpha}\tilde g^{\nu\beta}F_{\mu\nu}F_{\alpha\beta}+\mathcal L_{\rm SM}^{\rm rest}[\tilde g,\tilde e]\Big],\\
S_{EM}'&=\frac1c\int d^4x\sqrt{-\tilde g}\,\Big[-\frac{f(\varphi)-1}{4\mu_0}F_{\mu\nu}F^{\mu\nu}-\frac{\theta(\varphi)}{4\mu_0}F_{\mu\nu}\tilde F^{\mu\nu}\Big],\qquad f=e^{\beta\varphi},\ \theta=\theta_1\varphi .
\end{align}
$\tilde D_\mu=\partial_\mu+\tfrac14\tilde\omega_\mu{}^{ab}\gamma_a\gamma_b-i(q/\hbar)A_\mu+\dots$ uses the spin connection of $\tilde e$; $\mathcal L^{\rm rest}_{\rm SM}$ (gluon and electroweak field strengths, Higgs kinetic term and potential, Yukawa terms) contracts every index with $\tilde g$. The $c_i$ are those of Foster \& Jacobson (2006); in this signature only the sign in front of $c_4$ changes relative to the $(+,-,-,-)$ form of Jacobson (2008, Eqs.\ 1--2). Indices in $S_{SM}$ and $S_{EM}'$ are raised with $\tilde g$; $\sqrt{-g}\,F\tilde F$ is metric independent (S18), so the parity-odd term does not depend on the choice of metric. In the static weak field the scalar is $\varphi=x\,GMe^{-r/\lambda}/(rc^2)$ (S10).

\section{Fluid limit and scalar source}
Four exact identities hold for any metric $g$ and unit timelike $u$ (checked on random rational metrics, S1--S2): $\det\tilde g=e^{-2\varphi}\det g$, so $\sqrt{-\tilde g}=e^{-\varphi}\sqrt{-g}$; $\tilde g^{\mu\nu}=g^{\mu\nu}+(1-e^{2\varphi})u^\mu u^\nu$; the number density of a fluid comoving with $u$ is the same on both metrics, $\tilde n=n$; and $\tilde e$ is an orthonormal tetrad of $\tilde g$. The coarse-grained matter action is therefore
\[-\int\!\sqrt{-\tilde g}\,\varepsilon(\tilde n)+\int\!J^\mu V_\mu=-\int\!\sqrt{-g}\,e^{-\varphi}\varepsilon(n)+\int\!J^\mu V_\mu ,\]
which is exactly the Brown II-Fluid action of the gate ($J^\mu V_\mu$ is metric independent). The scalar source $\sigma\equiv(1/\sqrt{-g})\,\partial(\sqrt{-g}\mathcal L_m)/\partial\varphi$ is $\sigma=e^{-3\varphi}\,\tilde T^{\mu\nu}u_\mu u_\nu$, and for a comoving perfect fluid $\sigma=e^{-\varphi}\varepsilon$ (S2c, symbolic in a boosted aether frame). A point particle in the aether frame has $L=-mc^2\sqrt{e^{-2\varphi}-v^2/c^2}$: rest energy $mc^2e^{-\varphi}$, inertial mass $me^{\varphi}$ (S4). The gate's Tolman identity then gives $K=I_\varepsilon/M$, $K_{BD}=(I_\varepsilon-3I_p)/M$ and $s=s_{BD}/2$ (S8); on the gate's neutron-star table the largest deviation of $s/s_{BD}$ from $1/2$ is $@SDEV@$. Matter moving through the aether exerts a transverse force on it, $-(\varepsilon+p)e^{2\varphi}w$ at linear order in the tilt $w$ (S3); this is the coupling behind the stiffness condition $c_1\gtrsim @CT@$ (T3 of the u-frame package).

\section{Field equations}
With $\kappa=8\pi G/c^4$, $B\equiv1-e^{-2\varphi}$, $J^\alpha{}_\mu=K^{\alpha\beta}{}_{\mu\nu}\nabla_\beta u^\nu$, $a^\nu=u^\alpha\nabla_\alpha u^\nu$ and $\tilde T^{\mu\nu}=(2/\sqrt{-\tilde g})\,\delta S_{SM}/\delta\tilde g_{\mu\nu}$:
\begin{align}
&G_{\mu\nu}=T^{\ae}_{\mu\nu}+\kappa\big(T^{\varphi}_{\mu\nu}+T^{(m)}_{\mu\nu}\big),\quad
T^\varphi_{\mu\nu}=\frac{c^4}{\alpha_YG}\Big[\partial_\mu\varphi\partial_\nu\varphi-\tfrac12g_{\mu\nu}\Big((\partial\varphi)^2+\frac{\varphi^2}{\lambda^2}\Big)\Big],\\
&T_{(m)}^{\mu\nu}=e^{-\varphi}\Big[\tilde T^{\mu\nu}+2B\,u^{(\mu}\tilde T^{\nu)\alpha}u_\alpha\Big]\quad(\text{at fixed }u^\mu),\\
&\Big(\Box-\frac{1}{\lambda^2}\Big)\varphi=-\frac{\alpha_YG}{c^4}\,(\sigma+\sigma_{EM}),\qquad \sigma=e^{-3\varphi}\tilde T^{\mu\nu}u_\mu u_\nu,\\
&\nabla_\alpha J^\alpha{}_\mu+c_4\,a_\nu\nabla_\mu u^\nu+\lambda_u u_\mu=-\kappa\,e^{-\varphi}B\,g_{\mu\alpha}\tilde T^{\alpha\nu}u_\nu,\qquad u^\mu u_\mu=-1,\\
&\tilde\nabla_\mu\big(fF^{\mu\nu}\big)+\partial_\mu\theta\,\tilde F^{\mu\nu}=-\mu_0J_q^\nu,\qquad \big(i\hbar c\,\gamma^a\tilde e_a{}^\mu\tilde D_\mu-mc^2\big)\psi=0 .
\end{align}
$T^{\ae}_{\mu\nu}$ is the standard aether stress tensor (Jacobson 2008 and references there); it is not re-derived here. Contracting the aether equation with $u^\mu$ fixes $\lambda_u$. For matter comoving with the aether the right-hand side is parallel to $u_\mu$ ($\tilde T^{\alpha\nu}u_\nu=-\varepsilon e^{2\varphi}u^\alpha$), so it only shifts $\lambda_u$; tilted matter pushes the aether (S3). The optional terms add $\sigma_{EM}=e^{-\varphi}\big[\beta f(\tfrac12\epsilon_0\tilde E^2-\tilde B^2/2\mu_0)+\theta_1\epsilon_0c\,\tilde E\!\cdot\!\tilde B\big]$ to the scalar source (fields measured in the $\tilde g$ aether frame); free radiation has $\tilde E^2=c^2\tilde B^2$ and contributes no $\beta$ source. Photons in vacuum do source $\varphi$ through $\sigma$, with their energy density in the aether frame.

\textbf{Clocks and light.} Every Standard-Model field sees one metric $\tilde g$ with the usual constants, so every atomic and nuclear transition has its usual frequency in $\tilde g$ proper time $d\tilde\tau=\sqrt{-\tilde g_{\mu\nu}dx^\mu dx^\nu}$. A static clock at rest in the aether frame ticks as $d\tilde\tau=[1-(1+x)U]\,dt$ (S5), with $U=GM/rc^2$; test bodies feel the same $(1+x)U$, so the redshift parameter is $\alpha_{rs}=0$ (S5c) and the ratio of any two clocks is constant (no composition dependence at this order). Light follows the $\tilde g$ cone with speed $e^{-\varphi}c$ in units of the $g$ cone of gravitational waves (S7a); $\gamma_{EM}=1/(1+x)$, $1-\gamma=x/(1+x)$, $\gamma_{GW}-\gamma_{EM}=-x/(1+x)$ (S6). For constant $\varphi$ the matter metric is the aether redefinition of Jacobson (2008, Eq.\ 3) with $\zeta=e^{-2\varphi}$: $c'_{13}=1-e^{-2\varphi}(1-c_{13})$, so $c'^2_T=e^{2\varphi}$ for $c_{13}=0$ (S7b), the same light-cone difference. Where $\varphi>0$ the matter cone lies inside the graviton cone, so matter cannot emit gravitational Cherenkov radiation.

\section{U2-Y numbers from the action}
The action's own expressions ($1-\gamma$ from S6, $\alpha_1=-4\kappa$ from S9) evaluated on the u-frame inputs (gate anchors, neutron-star charges, pulsar list, Galactic densities) reproduce the U2-Y numbers; Table~\ref{tab:cmp} lists the comparison (@NCMP@ compared quantities, largest relative difference $@CMP@$). The laboratory, J0337 and $s/s_{BD}$ values follow from the fluid charges of Sec.~2: $\eta(\mathrm{Ti,Pt})=@ETA@$, $\eta(\mathrm{Be,Ti})=@ETB@$, $\Delta_{\rm J0337}=@SEP@$ (EOS range $@SEPLO@$ to $@SEPHI@$), $s/s_{BD}=0.5$.
\begin{table}[h]\centering\footnotesize
\begin{tabular}{lccc}\toprule
quantity & from the action & u-frame package & rel.\ difference\\\midrule
@CROWS@
\bottomrule\end{tabular}
\caption{U2-Y numbers at the benchmark recomputed through the action's expressions (independent code path, same inputs).}\label{tab:cmp}
\end{table}

\section{Aether sector}
Benchmark point (exact rational arithmetic): $c_1=@C1@$, $c_{13}=@C13@$, $c_{14}=@C14@$ (so $c_3=@C3@$, $c_4=@C4@$), $c_2=c_{14}/(1-2c_{14})+\delta c_2$ with $\delta c_2=@DC2@$ ($c_2=@C2@$). With the Foster--Jacobson expressions the squared speeds minus one are $@SP2@$ (spin 2), $@SP1@-1$ (spin 1) and $@SP0@$ (spin 0), so there is no gravitational or aether Cherenkov emission; mode energies are positive ($@E1@$, $@E0@$); $G_{\rm cosmo}/G_N-1=@GCN@$ (nucleosynthesis needs $<1/8$); $G_N/G-1=@GN@$. Aether PPN: $\alpha_1^{\ae}=@AE1@$ $(=-4c_{14})$, $\alpha_2^{\ae}=@AE2@$. Added to the TAL preferred-frame terms (linear superposition, cross terms of order $xc_{14}\sim10^{-11}$ neglected): $\hat\alpha_1(\mathrm{J1738})=@A1T@$ (SLy; six EOS $@A1TMIN@$ to $@A1TMAX@$) inside $(@A1BLO@,\,@A1BHI@)$, weak field $\alpha_1=@A1WT@$, $\alpha_2=@AE2@$ (TAL $\alpha_2=0$ at linear order, $x^2=@A2Q@$ beyond).

\textbf{An exact identity and a tuning.} For $c_{13}=0$ the Foster--Jacobson $\alpha_2$ equals $\alpha_2^{\ae}=-\tfrac12c_{14}\,(1-c_S^{-2})$ (S11b), where $c_S$ is the spin-0 speed; it agrees with Oost et al.\ (2018, Eq.\ 3.21) (S11c). The no-Cherenkov condition $c_S\ge1$ therefore forces $\alpha_2^{\ae}\le0$, and $|\alpha_2|<@A2H@$ (strong field, if the unknown neutron-star aether sensitivities are negligible) needs $0\le\delta c_2\le @DC2H@$, a relative window $@DC2REL@$ in $c_2$. Oost et al.'s weak-field form ($|\alpha_2|\le10^{-7}$) allows $\delta c_2\le @DC2O@$, Will's $4\times10^{-7}$ allows $@DC2W@$. The aether sector is consistent but not generic: $c_1\ge @CT@$ (tilt), $c_{14}\le c_1$ (spin 1), $c_{14}\le @C14R@$ ($\hat\alpha_1$ room) and the $c_2$ tuning (Fig.~\ref{fig:ae}).

\begin{figure}[htbp]\centering\includegraphics[width=0.9\linewidth]{fig5_aether_EN.png}
\caption{Left: allowed $(c_{14},c_1)$ region; star: benchmark. Right: $|\alpha_2^{\ae}|$ against the offset of $c_2$ from the luminal spin-0 value.}\label{fig:ae}\end{figure}

\section{Optional extra electromagnetic coupling}
\subsection{$f(\varphi)F^2$ on $\tilde g$}
With $f=e^{\beta\varphi}$ multiplying $F^2$ the Coulomb energy scales as $1/f$, so $\alpha_{EM}\propto1/f$ and $\Delta\alpha_{EM}/\alpha_{EM}=-\beta\,\Delta\varphi$ (S13). Sign convention: written as $e^{-\beta\varphi}F^2$ the same physics has the opposite sign of $\beta$. The term does not change light propagation: in four dimensions Maxwell's action is conformally invariant and a constant $f$ only rescales the action, so the plane-wave speed stays $e^{-\varphi}c$ (S12); $\gamma$, $c_{GW}-c_{EM}$ and the Shapiro numbers are unchanged.

\textbf{WEP.} A body whose mass has the electromagnetic sensitivity $Q_e=\partial\ln m/\partial\ln\alpha_{EM}$ has $L=-m(\varphi)e^{-\varphi}c^2$ with $\partial\ln m/\partial\varphi=-\beta Q_e$, so its scalar charge is $1+\beta Q_e$ (S14) and, near the Earth, $a=g\,[1+x(1+\beta Q_E)(1+\beta Q)]$. To leading order $\eta_{AB}=x\beta(Q_A-Q_B)/(1+x)$ (S15). We use Damour \& Donoghue (2010) Eq.\ (21), $Q_e=F_A[-1.4+8.2Z/A+7.7Z(Z-1)/A^{4/3}]\times10^{-4}$ (their Eq.\ (25) and Table~I are reproduced within 0.5\,\%): Be $@QBE@$, Al $@QAL@$, Ti $@QTI@$, Pt $@QPT@$, TiAlV $@QTIALV@$, PtRh $@QPTRH@$, Earth $@QEARTH@$. Table~\ref{tab:eta} gives $\eta$ per unit $\beta$ (Al--Pt $@ETAAP@$, Ti--Pt $@ETATP@$) and at the MICROSCOPE bound.
\begin{table}[h]\centering\footnotesize
\begin{tabular}{lccc}\toprule
pair & $\Delta Q_e$ & $\eta/\beta$ & $\eta$ at $|\beta|=@BMIC@$\\\midrule
@EROWS@
\bottomrule\end{tabular}
\caption{Composition dependence from the extra term (Earth as source, $x=@XB@$).}\label{tab:eta}
\end{table}

\textbf{Clocks.} With $\nu_i\propto\alpha_{EM}^{\kappa_i}$ and $\varphi=xU$, $U=-\Phi/c^2$: $(c^2/\alpha)\,d\alpha/d\Phi=\beta x$, and a clock pair is modulated by $(\kappa_1-\kappa_2)\beta x\,\Delta\Phi/c^2$ over the year (S16; the Yukawa factor at 1\,AU differs from 1 by $@YUKF@$ at $\lambda_{\min}$). Lange et al.\ (2021) measured $(c^2/\alpha)\,d\alpha/d\Phi=14(11)\times10^{-9}$ with $\Delta\Phi/c^2=1.65\times10^{-10}$ and the Yb$^+$ E3/E2 ratio ($\kappa_\alpha=-6.95$, amplitude $-16(13)\times10^{-18}$).

\begin{table}[h]\centering\footnotesize
\begin{tabular}{lccccc}\toprule
test & measured & limit & coefficient & $|\beta|_{\max}$ & $2\sigma$ interval of $\beta$\\\midrule
@BROWS@
\bottomrule\end{tabular}
\caption{Bounds on $\beta$. Limit $=|c|+2\sqrt{\sigma_{\rm stat}^2+\sigma_{\rm syst}^2}$ (gate convention). Coefficient: $\eta/\beta$ for WEP rows, $(c^2/\alpha)(d\alpha/d\Phi)/\beta=x$ for the clock row.}\label{tab:beta}
\end{table}
MICROSCOPE (Touboul et al.\ 2022, $\eta(\mathrm{Ti,Pt})=[-1.5\pm2.3\pm1.5]\times10^{-15}$) gives $|\beta|\le @BMIC@$ ($2\sigma$ interval $[@BMICLO@;\ @BMICHI@]$; in Damour--Donoghue normalisation $|d_e|\le @DEMIC@$); the clock bound is $@CLKR@$ times weaker. At the MICROSCOPE bound the annual $\Delta\alpha/\alpha$ is $@DAA@$ and the Yb$^+$ E3/E2 amplitude $@AYBA@$ ($@AYBR@$ of the measured $1\sigma$); a Th-229 nuclear clock ($K=5900(2300)$, Beeks et al.\ 2024) against an optical clock with $|\kappa|\lesssim1$ would show $@ATH@$, i.e.\ $@ATHR@$ of that $1\sigma$, so a nuclear clock at the $10^{-18}$ level would reach the MICROSCOPE sensitivity (Fig.~\ref{fig:clk}). Cosmological drifts are negligible: $\dot\alpha/\alpha\approx @ADOT@$\,yr$^{-1}$ (Lange et al.: $1.0(1.1)\times10^{-18}$\,yr$^{-1}$), $\Delta\alpha/\alpha\approx @DADEC@$ at photon decoupling. The term shifts the scalar source of ordinary matter by at most $x|\beta|Q_e=@SRCSH@$, so the U2-Y numbers of Sec.~4 are unchanged.

\begin{figure}[htbp]\centering\includegraphics[width=0.66\linewidth]{fig2_beta_bounds_EN.png}\\
\includegraphics[width=0.66\linewidth]{fig3_clock_modulation_EN.png}
\caption{Top: bounds on $|\beta|$. Bottom: annual clock-ratio amplitude against $|\beta|$; shaded: excluded by MICROSCOPE.}\label{fig:clk}\end{figure}

\subsection{Parity-odd $\theta(\varphi)F\tilde F$}
For $\mathcal L=\tfrac12(E^2-B^2)+\theta E\!\cdot\!B$ the two helicities obey $\omega^2=k^2\pm\dot\theta k$ and the polarisation plane rotates by $\Delta\chi=\Delta\theta/2$ (S17), as in Diego-Palazuelos et al.\ (2022). With $\theta=\theta_1\varphi$, $\Delta\chi=\theta_1\Delta\varphi/2$. In U2-Y $\varphi$ tracks the local density on scales below $\lambda$: at photon decoupling ($z\approx1090$) $\varphi\approx @PHIDEC@$ for $\lambda=100$\,pc, scaling as $\lambda^2$. For the CMB the rotation is measured relative to Galactic dust, so $\Delta\varphi_{\rm CMB}=@DPHICMB@$ at $\lambda=100$\,pc and $@DPHICMBMIN@$ at $\lambda_{\min}$. Eskilt \& Komatsu (2022) find $0.342^{+0.094}_{-0.091}$\,deg; using $|\Delta\chi|\le @CHICMB@$\,deg gives $|\theta_1|\le @THCMB@$ at 100\,pc and $@THCMBMIN@$ at $\lambda_{\min}$. UV polarisation of radio galaxies at $z>2$ ($-0.8\pm2.2$\,deg, di Serego Alighieri et al.\ 2010) compares with the observer's $\varphi$, dominated by the Sun and the Earth, $\Delta\varphi\approx @DPHIRG@$: $|\theta_1|\le @THRG@$ for every $\lambda$; the CMB bound is stronger above $\lambda\approx @LCROSS@$\,m (Fig.~\ref{fig:th}). Producing the reported CMB angle would need $|\theta_1|\approx @THCENT@$; for $|\theta_1|\sim1$ the rotation is $@CHI1@$\,rad. We therefore do not connect the reported CMB angle to TAL. Because $\varphi$ is sourced by energy it is parity even, so $\theta_1\ne0$ would violate P and CP.

\begin{figure}[htbp]\centering\includegraphics[width=0.7\linewidth]{fig4_theta_lambda_EN.png}
\caption{Bounds on $|\theta_1|$ against the Yukawa range. Dotted: beyond the local tracking estimate.}\label{fig:th}\end{figure}

\subsection{Required, allowed or constrained?}
Neither term is required: U2-Y passes every listed test with $\beta=\theta_1=0$, and no measurement asks for a nonzero value. $f(\varphi)F^2$ is allowed for $|\beta|\le @BMIC@$ and then breaks the universality of U2-Y at that level; it is constrained, not predicted. $\theta_1\varphi F\tilde F$ is constrained only very weakly. No TAL prediction is derived from either bound. Radiative stability: the matter sector depends on $\varphi$ only through $\tilde g$, so matter loops regulated covariantly with respect to $\tilde g$ produce functionals of $\tilde g$ and no separate $\varphi F^2$ term; loops with gravitons, aether or $\varphi$ quanta can generate one with gravitational suppression. This is an argument, not a computation (status \emph{open} in Table~\ref{tab:tests}).

\section{U2-Y test list rerun with the action}
\begin{table}[h]\centering\footnotesize
\begin{tabular}{lccc}\toprule
test & value & bound & status\\\midrule
@TROWS@
\bottomrule\end{tabular}
\caption{Rerun at the benchmark ($\alpha_Y=@AYB@$, $\lambda=100$\,pc where needed, aether benchmark point, $\beta=\theta_1=0$ except in the three \emph{constrained} rows). Bounds: MICROSCOPE $@LMICV@$, E\"ot-Wash $@LBETI@$, Cassini $@CAS@$, MORE $\sigma=10^{-6}$, J0337 $@LSEP@$, GW170817 $[@GWLO@,\,@GWHI@]$, Shapiro $[@SHLO@,\,@SHHI@]$, $\hat\alpha_1$ $(@A1BLO@,\,@A1BHI@)$, $|\hat\alpha_2|<@A2H@$.}\label{tab:tests}
\end{table}
\begin{figure}[htbp]\centering\includegraphics[width=0.95\linewidth]{fig1_tests_EN.png}
\caption{Status per test.}\label{fig:tests}\end{figure}
Conditional rows: $\hat\alpha_1$ (aether neutron-star sensitivities neglected), $\hat\alpha_2$ (needs the $c_2$ tuning), the Yukawa range (an input bounded by data, not derived) and the $\alpha_Y$ window. MORE is a prediction: $1-\gamma=@OMG@$, i.e.\ $@MSIG@\,\sigma$ for $\sigma=10^{-6}$. No row fails.

\FloatBarrier
\section{What is not shown}
Not computed here: the aether stress tensor and the second post-Newtonian order; strong-field aether sensitivities of neutron stars; the Hamiltonian analysis of the coupled system beyond the tilt mode and the linear wave modes; nonlinear stability of the aether; the origin of the Yukawa mass and of $\lambda$; loop corrections beyond the argument above; cosmology with the aether and the massive scalar. The pass entries hold at the benchmark and inside the stated windows.

\section{Conclusion}
The action is consistent with every listed test: it is a candidate microscopic completion of TAL, conditional on the aether couplings ($c_1\ge @CT@$, $c_{14}\le c_1$, $c_{14}\lesssim @C14R@$, $|c_{13}|\le10^{-15}$, $c_2$ tuned to $@DC2H@$), on the Yukawa range $\lambda\in[@LMIN@,\,\ge @LVAL@]$\,m and on $\alpha_Y\in[@YWLO@,\,@YWHI@]$. It reproduces the II-Fluid source and $s=s_{BD}/2$ exactly, makes all clocks universal, and keeps the U2-Y predictions ($1-\gamma=@OMG@$, $\hat\alpha_1\approx @A1T@$ including the aether, $\Delta_{\rm J0337}=@SEP@$, $c_{GW}-c_{EM}\approx @DCE@$). An extra electromagnetic term is not required; $f(\varphi)F^2$ is bounded by MICROSCOPE at $|\beta|\le @BMIC@$, and $\theta_1\varphi F\tilde F$ is effectively untested. The action was written after the pre-registrations; there is no positive TAL observation.

\section*{Reproducibility}
\texttt{python3 micro\_action.py} writes every table and figure; \texttt{-{}-check} rebuilds them in a temporary folder and compares bytes; \texttt{-{}-check-tol} applies \texttt{tolcompare.py} (observables relative $10^{-9}$, residual fields absolute $10^{-9}$ with $|r|\le10^{-8}$, PNG pixels and metadata); \texttt{-{}-unit-test} runs @NUT@ unit tests. \texttt{build\_docs.py} and \texttt{build\_texts.py} rebuild the documents and texts.

\section*{References}
{\footnotesize [v]: abstract or text read for this package on 2026-12-14; [u]: verified in the u-frame package; [g]: verified in the gate package.\par
\begin{itemize}\itemsep0pt
\item[{[v]}] Touboul P. et al.\ 2022, PRL 129, 121102, arXiv:2209.15487 (MICROSCOPE).
\item[{[v]}] Lange R. et al.\ 2021, PRL 126, 011102, arXiv:2010.06620.
\item[{[v]}] Beeks K. et al.\ 2024, arXiv:2407.17300 (Th-229 $\alpha$ sensitivity).
\item[{[v]}] Damour T., Donoghue J.\,F.\ 2010, arXiv:1007.2790 (Eqs.\ 21, 25, Table I).
\item[{[v]}] Eskilt J.\,R., Komatsu E.\ 2022, PRD 106, 063503, arXiv:2205.13962. \quad Minami Y., Komatsu E.\ 2020, PRL 125, 221301, arXiv:2011.11254.
\item[{[v]}] Diego-Palazuelos P. et al.\ 2022, PRL 128, 091302, arXiv:2201.07682.
\item[{[v]}] di Serego Alighieri S., Ni W.-T., Pan W.-P.\ 2010, ApJ 715, 33, arXiv:1003.4823.
\item[{[v]}] Foster B.\,Z., Jacobson T.\ 2006, PRD 73, 064015, arXiv:gr-qc/0509083 (Eqs.\ 3, 10, 11, 14, 15, 17).
\item[{[v]}] Jacobson T.\ 2008, arXiv:0801.1547 (Eqs.\ 1--3). \quad Oost J., Mukohyama S., Wang A.\ 2018, PRD 97, 124023, arXiv:1802.04303.
\item[{[u]}] Abbott B.\,P. et al.\ 2017, ApJL 848, L13. \quad Shao L., Wex N.\ 2012, arXiv:1209.4503. \quad Shao L. et al.\ 2013, arXiv:1307.2552. \quad McKee C.\,F. et al.\ 2015, arXiv:1509.05334.
\item[{[g]}] Schlamminger S. et al.\ 2008; Wagner T.\,A. et al.\ 2012; Voisin G. et al.\ 2020; Brown J.\,D.\ 1993; Planck Collaboration 2020; NIST isotopic compositions; CODATA 2018.
\item[{[v]}] Gupta T. et al.\ 2021, Class.\ Quantum Grav.\ 38, 195003, arXiv:2104.04596 (Eqs.\ 21, 80, 82, A.14). \quad Yagi K., Blas D., Barausse E., Yunes N.\ 2014, PRD 89, 084067, arXiv:1311.7144.
\item[{[v]}] Liu et al.\ 2020, MNRAS 499, 2276, arXiv:2009.12544 (J1909$-$3744). \quad Freire P.\,C.\,C. et al.\ 2012, MNRAS 423, 3328, arXiv:1205.1450. \quad Antoniadis J. et al.\ 2013, Science 340, 1233232, arXiv:1304.6875. \quad Ding et al.\ 2020, ApJ 896, 85, arXiv:2004.14668.
\item[{[v]}] Schettino G. et al.\ 2018, Celest.\ Mech.\ Dyn.\ Astron.\ 130, 72, arXiv:1804.02996. \quad BepiColombo solar conjunction experiments, arXiv:2201.05107. \quad Iess L. et al.\ 2021, Space Sci.\ Rev.\ 217, 21. \quad ESA 2026, BepiColombo arrival updates.
\item[{[v]}] Barausse E., Yunes N., Chamberlain K.\ 2016, PRL 116, 241104, arXiv:1603.04075. \quad Dipole radiation from binary neutron stars (ZAIGA), arXiv:2106.04883.
\item[{[v]}] Wolf P. et al.\ 2019, arXiv:1908.11785. \quad Campbell C.\,J. et al.\ 2012, PRL 108, 120802, arXiv:1110.2490. \quad Joshi et al.\ 2025, arXiv:2512.16152. \quad Venkatraman Krishnan et al.\ 2026, arXiv:2607.02064.
\item[{[v]}] Robinson S.\,P., Wilczek F.\ 2006, PRL 96, 231601, hep-th/0509050. \quad Pietrykowski A.\,R.\ 2007, PRL 98, 061801, hep-th/0606208. \quad Drummond I.\,T., Hathrell S.\,J.\ 1980, PRD 22, 343.
\item Szabolcsi D.\ 2026: Zenodo 10.5281/zenodo.25154786 (priority pre-registration), 10.5281/zenodo.25157418 (eight-band pre-registration), 10.5281/zenodo.25159054 (separation package r2), 10.5281/zenodo.25165325 (off-shell action gate); u-frame search package (2026-12-13).
\end{itemize}}

\medskip{\footnotesize \copyright{} 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) \textperiodcentered{} License: CC BY-NC 4.0 International --- Commercial use only with the author's permission.}
\end{document}
"""

HU = PRE + r"""
\begin{center}
{\Large\bfseries Mikroszkopikus hatás a TAL U2-Y jelöltjéhez}\\[4pt]
{\large Téregyenletek, folyadékhatár, órák és egy opcionális extra elektromágneses csatolás}\\[6pt]
Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)\quad\textperiodcentered\quad 2026. december 14.\\[2pt]
{\small Kísérőcsomag: off-shell hatás-kapu (10.5281/zenodo.25165325), szétválasztási csomag r2 (10.5281/zenodo.25159054), u-keret keresés (2026-12-13)}
\end{center}

\noindent\fbox{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule}{\small
\textbf{Kronológia és státusz.} A valódi BepiColombo/MORE eredmény besorolásának elsőbbségi előregisztrációja a Zenodo 10.5281/zenodo.25154786 (2026-12-13 12:56:24 UTC = 13:56:24 CET); a nyolcsávos előregisztráció (10.5281/zenodo.25157418) másodlagos. Egyiket sem változtatjuk meg és nem értelmezzük át. Az alábbi hatás az U2-Y keret jelölt mikroszkopikus kiegészítése, mindkét előregisztráció után írva; a sávok átsorolására nem használható. Pozitív TAL-megfigyelés nincs; minden alábbi egy hipotézis konzisztenciavizsgálata.}}

\section*{Összefoglaló}
Az u-keret keresés egyetlen jelöltet hagyott, az U2-Y-t, amely a felsorolt teszteken feltételesen átmegy: egy Einstein--éter egységvektor $u^\mu$, minden standard modellbeli mező a $\tilde g=g+(1-e^{-2\varphi})\,u\otimes u$ metrikán, és egy Yukawa-idő skalár $\varphi$. Itt ezeket egyetlen explicit hatásba írjuk: $S[g,\varphi,u,\lambda_u,\psi_{SM},A_\mu]$: Einstein--Hilbert gravitáció, Yukawa-tömegű skalár, $c_1$--$c_4$ csatolású éter $\lambda_u$ Lagrange-multiplikátorral, Dirac-fermionok $\tilde g$ tetrádján át, mértékmezők és a Maxwell-tag $\tilde g$-n. Levezetjük a metrikus, skalár, éter- és Maxwell-egyenleteket, és @NASS@ sympy-állítással ellenőrizzük, hogy a folyadékhatár pontosan visszaadja a kapu II-Fluid forrását ($e^{-\varphi}\varepsilon$), hogy $s=s_{BD}/2$, és hogy az U2-Y számok a hatásból következnek (legnagyobb relatív eltérés az u-keret csomagtól $@CMP@$). Minden atom- és magóra $\tilde g$ sajátidejében jár: a vöröseltolódás univerzális ($\alpha_{rs}=0$), az órák aránya állandó. Egy éter-referenciapont minden felsorolt éterkorlátnak megfelel, de $\hat\alpha_2$ miatt $c_2$-nek $@DC2H@$ pontossággal (relatív $@DC2REL@$) egyeznie kell $c_{14}/(1-2c_{14})$-gyel; ezt a hangolást nyíltan kimondjuk. Egy opcionális $f(\varphi)F^2$ csatolás ($f=e^{\beta\varphi}$) $\Delta\alpha_{EM}/\alpha_{EM}=-\beta\,\Delta\varphi$-t ad, összetételfüggő erőt és óraarány-modulációt; a MICROSCOPE $|\beta|\le @BMIC@$, az atomórák $|\beta|\le @BCLK@$ korlátot adnak. A paritássértő $\theta_1\varphi F\tilde F$ tag $\theta_1\Delta\varphi/2$ szöggel forgatja a polarizációt, ahol $\Delta\varphi\lesssim10^{-12}$, így gyakorlatilag teszteletlen ($|\theta_1|\lesssim @THRG@$). Egyik extra tagot sem követeli meg mérés. Az újrafuttatott tesztlista @NTESTS@ sorából @NPASS@ átmegy, @NCONDITIONAL@ feltételes, @NPREDICTION@ előrejelzés (MORE), @NCONSTRAINED@ az opcionális tagok korlátja, @NOPEN@ nyitott; egyik sem bukik.

\section{A hatás}
Szignatúra $(-,+,+,+)$, $x^0=ct$, $\varphi$ és $u^\mu$ dimenziótlan, $u_\mu=g_{\mu\nu}u^\nu$, $x\equiv\alpha_0^2=\alpha_Y/4\pi=@XB@$ a referencia $\alpha_Y=@AYB@$ értéknél. A hatás $S=S_g+S_\varphi+S_{\ae}+S_{SM}[\tilde g,\tilde e;\psi,A]\,(+S_{EM}')$, ahol
\begin{align}
S_g&=\frac{c^3}{16\pi G}\int d^4x\sqrt{-g}\,R,\qquad
S_\varphi=-\frac{c^3}{2\alpha_Y G}\int d^4x\sqrt{-g}\,\Big[g^{\mu\nu}\partial_\mu\varphi\,\partial_\nu\varphi+\frac{\varphi^2}{\lambda^2}\Big],\\
S_{\ae}&=\frac{c^3}{16\pi G}\int d^4x\sqrt{-g}\,\Big[-K^{\alpha\beta}{}_{\mu\nu}\nabla_\alpha u^\mu\nabla_\beta u^\nu+\lambda_u\,(g_{\mu\nu}u^\mu u^\nu+1)\Big],\\
K^{\alpha\beta}{}_{\mu\nu}&=c_1g^{\alpha\beta}g_{\mu\nu}+c_2\delta^\alpha_\mu\delta^\beta_\nu+c_3\delta^\alpha_\nu\delta^\beta_\mu-c_4u^\alpha u^\beta g_{\mu\nu},\\
\tilde g_{\mu\nu}&=g_{\mu\nu}+\big(1-e^{-2\varphi}\big)u_\mu u_\nu,\qquad \tilde e^{\hat0}=e^{-\varphi}\,(-u_\mu dx^\mu),\quad \tilde e^{\hat\imath}=e^{\hat\imath}\ \ (e^{\hat\imath}\perp u),\\
S_{SM}&=\frac1c\int d^4x\sqrt{-\tilde g}\,\Big[\sum_f\bar\psi_f\big(i\hbar c\,\gamma^a\tilde e_a{}^\mu\tilde D_\mu-m_fc^2\big)\psi_f-\frac{1}{4\mu_0}\tilde g^{\mu\alpha}\tilde g^{\nu\beta}F_{\mu\nu}F_{\alpha\beta}+\mathcal L_{\rm SM}^{\rm többi}[\tilde g,\tilde e]\Big],\\
S_{EM}'&=\frac1c\int d^4x\sqrt{-\tilde g}\,\Big[-\frac{f(\varphi)-1}{4\mu_0}F_{\mu\nu}F^{\mu\nu}-\frac{\theta(\varphi)}{4\mu_0}F_{\mu\nu}\tilde F^{\mu\nu}\Big],\qquad f=e^{\beta\varphi},\ \theta=\theta_1\varphi .
\end{align}
$\tilde D_\mu=\partial_\mu+\tfrac14\tilde\omega_\mu{}^{ab}\gamma_a\gamma_b-i(q/\hbar)A_\mu+\dots$ a $\tilde e$ spinkonnexióját használja; $\mathcal L^{\rm többi}_{\rm SM}$ (gluon- és elektrogyenge térerősségek, Higgs kinetikus tag és potenciál, Yukawa-tagok) minden indexet $\tilde g$-vel kontrahál. A $c_i$ Foster \& Jacobson (2006) csatolásai; ebben a szignatúrában a $(+,-,-,-)$ alakhoz (Jacobson 2008, 1--2. egyenlet) képest csak a $c_4$ előtti előjel változik. $S_{SM}$-ben és $S_{EM}'$-ben az indexeket $\tilde g$ emeli; $\sqrt{-g}\,F\tilde F$ metrikafüggetlen (S18), így a paritássértő tag nem függ a metrika választásától. Sztatikus gyenge térben a skalár $\varphi=x\,GMe^{-r/\lambda}/(rc^2)$ (S10).

\section{Folyadékhatár és skalárforrás}
Négy egzakt azonosság érvényes tetszőleges $g$ metrikára és időszerű egységvektor $u$-ra (véletlen racionális metrikákon ellenőrizve, S1--S2): $\det\tilde g=e^{-2\varphi}\det g$, tehát $\sqrt{-\tilde g}=e^{-\varphi}\sqrt{-g}$; $\tilde g^{\mu\nu}=g^{\mu\nu}+(1-e^{2\varphi})u^\mu u^\nu$; az $u$-val együttmozgó folyadék részecskesűrűsége mindkét metrikán ugyanaz, $\tilde n=n$; és $\tilde e$ a $\tilde g$ ortonormált tetrádja. A durvított anyaghatás ezért
\[-\int\!\sqrt{-\tilde g}\,\varepsilon(\tilde n)+\int\!J^\mu V_\mu=-\int\!\sqrt{-g}\,e^{-\varphi}\varepsilon(n)+\int\!J^\mu V_\mu ,\]
ami pontosan a kapu Brown-féle II-Fluid hatása ($J^\mu V_\mu$ metrikafüggetlen). A skalárforrás definíciója $\sigma\equiv(1/\sqrt{-g})\,\partial(\sqrt{-g}\mathcal L_m)/\partial\varphi$, értéke $\sigma=e^{-3\varphi}\,\tilde T^{\mu\nu}u_\mu u_\nu$; együttmozgó ideális folyadékra $\sigma=e^{-\varphi}\varepsilon$ (S2c, szimbolikusan, boostolt éter-rendszerben). Pontrészecskére az éter-rendszerben $L=-mc^2\sqrt{e^{-2\varphi}-v^2/c^2}$: nyugalmi energia $mc^2e^{-\varphi}$, tehetetlen tömeg $me^{\varphi}$ (S4). A kapu Tolman-azonossága ezután $K=I_\varepsilon/M$, $K_{BD}=(I_\varepsilon-3I_p)/M$ és $s=s_{BD}/2$ (S8); a kapu neutroncsillag-táblázatán $s/s_{BD}$ legnagyobb eltérése $1/2$-től $@SDEV@$. Az éterhez képest mozgó anyag keresztirányú erőt fejt ki rá, a $w$ dőlésben lineáris rendben $-(\varepsilon+p)e^{2\varphi}w$ (S3); ebből ered a $c_1\gtrsim @CT@$ merevségi feltétel (az u-keret csomag T3 tesztje).

\section{Téregyenletek}
$\kappa=8\pi G/c^4$, $B\equiv1-e^{-2\varphi}$, $J^\alpha{}_\mu=K^{\alpha\beta}{}_{\mu\nu}\nabla_\beta u^\nu$, $a^\nu=u^\alpha\nabla_\alpha u^\nu$ és $\tilde T^{\mu\nu}=(2/\sqrt{-\tilde g})\,\delta S_{SM}/\delta\tilde g_{\mu\nu}$ jelöléssel:
\begin{align}
&G_{\mu\nu}=T^{\ae}_{\mu\nu}+\kappa\big(T^{\varphi}_{\mu\nu}+T^{(m)}_{\mu\nu}\big),\quad
T^\varphi_{\mu\nu}=\frac{c^4}{\alpha_YG}\Big[\partial_\mu\varphi\partial_\nu\varphi-\tfrac12g_{\mu\nu}\Big((\partial\varphi)^2+\frac{\varphi^2}{\lambda^2}\Big)\Big],\\
&T_{(m)}^{\mu\nu}=e^{-\varphi}\Big[\tilde T^{\mu\nu}+2B\,u^{(\mu}\tilde T^{\nu)\alpha}u_\alpha\Big]\quad(\text{rögzített }u^\mu\text{ mellett}),\\
&\Big(\Box-\frac{1}{\lambda^2}\Big)\varphi=-\frac{\alpha_YG}{c^4}\,(\sigma+\sigma_{EM}),\qquad \sigma=e^{-3\varphi}\tilde T^{\mu\nu}u_\mu u_\nu,\\
&\nabla_\alpha J^\alpha{}_\mu+c_4\,a_\nu\nabla_\mu u^\nu+\lambda_u u_\mu=-\kappa\,e^{-\varphi}B\,g_{\mu\alpha}\tilde T^{\alpha\nu}u_\nu,\qquad u^\mu u_\mu=-1,\\
&\tilde\nabla_\mu\big(fF^{\mu\nu}\big)+\partial_\mu\theta\,\tilde F^{\mu\nu}=-\mu_0J_q^\nu,\qquad \big(i\hbar c\,\gamma^a\tilde e_a{}^\mu\tilde D_\mu-mc^2\big)\psi=0 .
\end{align}
$T^{\ae}_{\mu\nu}$ a szokásos éter-energiaimpulzus-tenzor (Jacobson 2008 és hivatkozásai); itt nem vezetjük le újra. Az éteregyenletet $u^\mu$-vel kontrahálva $\lambda_u$ meghatározható. Az éterrel együttmozgó anyagra a jobb oldal $u_\mu$-vel párhuzamos ($\tilde T^{\alpha\nu}u_\nu=-\varepsilon e^{2\varphi}u^\alpha$), így csak $\lambda_u$-t tolja el; a megdőlt anyag tolja az étert (S3). Az opcionális tagok a skalárforráshoz $\sigma_{EM}=e^{-\varphi}\big[\beta f(\tfrac12\epsilon_0\tilde E^2-\tilde B^2/2\mu_0)+\theta_1\epsilon_0c\,\tilde E\!\cdot\!\tilde B\big]$-t adnak (a mezőket a $\tilde g$ éter-rendszerében mérve); szabad sugárzásra $\tilde E^2=c^2\tilde B^2$, így nincs $\beta$-forrás. A vákuumbeli fotonok $\sigma$-n keresztül, éter-rendszerbeli energiasűrűségükkel forrásai $\varphi$-nek.

\textbf{Órák és fény.} Minden standard modellbeli mező egyetlen metrikát, $\tilde g$-t lát a szokásos állandókkal, így minden atomi és nukleáris átmenet a szokásos frekvenciáján jár $\tilde g$ sajátidejében, $d\tilde\tau=\sqrt{-\tilde g_{\mu\nu}dx^\mu dx^\nu}$. Az éter-rendszerben nyugvó sztatikus óra üteme $d\tilde\tau=[1-(1+x)U]\,dt$ (S5), $U=GM/rc^2$; a próbatestek ugyanezt a $(1+x)U$-t érzik, így a vöröseltolódási paraméter $\alpha_{rs}=0$ (S5c), és bármely két óra aránya állandó (ebben a rendben nincs összetételfüggés). A fény a $\tilde g$ fénykúpját követi, sebessége $e^{-\varphi}c$ a gravitációs hullámok $g$-kúpjához mérve (S7a); $\gamma_{EM}=1/(1+x)$, $1-\gamma=x/(1+x)$, $\gamma_{GW}-\gamma_{EM}=-x/(1+x)$ (S6). Állandó $\varphi$ esetén az anyagmetrika Jacobson (2008, 3. egyenlet) éter-átdefiniálása $\zeta=e^{-2\varphi}$-vel: $c'_{13}=1-e^{-2\varphi}(1-c_{13})$, így $c_{13}=0$ mellett $c'^2_T=e^{2\varphi}$ (S7b), ugyanaz a fénykúp-különbség. Ahol $\varphi>0$, az anyag kúpja a graviton kúpján belül van, így az anyag nem bocsát ki gravitációs Cserenkov-sugárzást.

\section{U2-Y számok a hatásból}
A hatás saját kifejezései ($1-\gamma$ az S6-ból, $\alpha_1=-4\kappa$ az S9-ből) az u-keret bemenetein (kapu-horgonyok, neutroncsillag-töltések, pulzárlista, galaktikus sűrűségek) kiértékelve visszaadják az U2-Y számokat; a \ref{tab:cmp}.~táblázat az összevetés (@NCMP@ összevetett mennyiség, legnagyobb relatív eltérés $@CMP@$). A laboratóriumi, J0337 és $s/s_{BD}$ értékek a 2.~szakasz folyadéktöltéseiből következnek: $\eta(\mathrm{Ti,Pt})=@ETA@$, $\eta(\mathrm{Be,Ti})=@ETB@$, $\Delta_{\rm J0337}=@SEP@$ (EOS-tartomány $@SEPLO@$ és $@SEPHI@$ között), $s/s_{BD}=0{,}5$.
\begin{table}[h]\centering\footnotesize
\begin{tabular}{lccc}\toprule
mennyiség & a hatásból & u-keret csomag & rel.\ eltérés\\\midrule
@CROWS@
\bottomrule\end{tabular}
\caption{U2-Y számok a referenciapontban, a hatás kifejezéseivel újraszámolva (független kódút, azonos bemenetek).}\label{tab:cmp}
\end{table}

\section{Éterszektor}
Referenciapont (egzakt racionális aritmetika): $c_1=@C1@$, $c_{13}=@C13@$, $c_{14}=@C14@$ (így $c_3=@C3@$, $c_4=@C4@$), $c_2=c_{14}/(1-2c_{14})+\delta c_2$, $\delta c_2=@DC2@$ ($c_2=@C2@$). A Foster--Jacobson-kifejezésekkel a sebességnégyzetek mínusz egy: $@SP2@$ (spin 2), $@SP1@-1$ (spin 1) és $@SP0@$ (spin 0), így nincs gravitációs vagy éter-Cserenkov-emisszió; a módusenergiák pozitívak ($@E1@$, $@E0@$); $G_{\rm kozm}/G_N-1=@GCN@$ (a nukleoszintézishez $<1/8$ kell); $G_N/G-1=@GN@$. Éter PPN: $\alpha_1^{\ae}=@AE1@$ $(=-4c_{14})$, $\alpha_2^{\ae}=@AE2@$. A TAL kitüntetett-rendszer tagjaihoz adva (lineáris szuperpozíció, a $xc_{14}\sim10^{-11}$ rendű kereszttagokat elhanyagolva): $\hat\alpha_1(\mathrm{J1738})=@A1T@$ (SLy; hat EOS: $@A1TMIN@$ és $@A1TMAX@$ között) a $(@A1BLO@,\,@A1BHI@)$ intervallumon belül, gyenge térben $\alpha_1=@A1WT@$, $\alpha_2=@AE2@$ (TAL: lineáris rendben $\alpha_2=0$, azon túl $x^2=@A2Q@$).

\textbf{Egy egzakt azonosság és egy hangolás.} $c_{13}=0$ esetén a Foster--Jacobson-féle $\alpha_2$ egyenlő $\alpha_2^{\ae}=-\tfrac12c_{14}\,(1-c_S^{-2})$-vel (S11b), ahol $c_S$ a spin-0 sebesség; ez egyezik Oost és mtsai (2018, 3.21. egyenlet) eredményével (S11c). A Cserenkov-mentesség ($c_S\ge1$) ezért $\alpha_2^{\ae}\le0$-t kényszerít ki, és $|\alpha_2|<@A2H@$ (erős tér, ha a neutroncsillagok ismeretlen éter-érzékenységei elhanyagolhatók) $0\le\delta c_2\le @DC2H@$-t kíván, ami $c_2$-ben $@DC2REL@$ relatív ablak. Oost és mtsai gyenge téri alakja ($|\alpha_2|\le10^{-7}$) $\delta c_2\le @DC2O@$-t enged, Will $4\times10^{-7}$ korlátja $@DC2W@$-t. Az éterszektor konzisztens, de nem generikus: $c_1\ge @CT@$ (dőlés), $c_{14}\le c_1$ (spin 1), $c_{14}\le @C14R@$ ($\hat\alpha_1$-mozgástér) és a $c_2$-hangolás (\ref{fig:ae}.~ábra).

\begin{figure}[htbp]\centering\includegraphics[width=0.9\linewidth]{fig5_aether_HU.png}
\caption{Bal: a megengedett $(c_{14},c_1)$ tartomány; csillag: referenciapont. Jobb: $|\alpha_2^{\ae}|$ a $c_2$ eltolásának függvényében a fénysebességű spin-0 értéktől.}\label{fig:ae}\end{figure}

\section{Opcionális extra elektromágneses csatolás}
\subsection{$f(\varphi)F^2$ a $\tilde g$ metrikán}
Ha $f=e^{\beta\varphi}$ szorozza $F^2$-et, a Coulomb-energia $1/f$-fel skálázódik, így $\alpha_{EM}\propto1/f$ és $\Delta\alpha_{EM}/\alpha_{EM}=-\beta\,\Delta\varphi$ (S13). Előjel-konvenció: $e^{-\beta\varphi}F^2$ alakban írva ugyanez a fizika ellentétes előjelű $\beta$-val jár. A tag nem változtatja a fényterjedést: négy dimenzióban a Maxwell-hatás konform invariáns, állandó $f$ csak átskálázza a hatást, így a síkhullám sebessége $e^{-\varphi}c$ marad (S12); $\gamma$, $c_{GW}-c_{EM}$ és a Shapiro-számok változatlanok.

\textbf{WEP.} Ha egy test tömegének elektromágneses érzékenysége $Q_e=\partial\ln m/\partial\ln\alpha_{EM}$, akkor $L=-m(\varphi)e^{-\varphi}c^2$, $\partial\ln m/\partial\varphi=-\beta Q_e$, tehát skalártöltése $1+\beta Q_e$ (S14), és a Föld közelében $a=g\,[1+x(1+\beta Q_E)(1+\beta Q)]$. Vezető rendben $\eta_{AB}=x\beta(Q_A-Q_B)/(1+x)$ (S15). Damour \& Donoghue (2010) 21. egyenletét használjuk, $Q_e=F_A[-1{,}4+8{,}2Z/A+7{,}7Z(Z-1)/A^{4/3}]\times10^{-4}$ (25. egyenletük és I.~táblázatuk 0{,}5\,\%-on belül visszajön): Be $@QBE@$, Al $@QAL@$, Ti $@QTI@$, Pt $@QPT@$, TiAlV $@QTIALV@$, PtRh $@QPTRH@$, Föld $@QEARTH@$. A \ref{tab:eta}.~táblázat $\eta$-t adja egységnyi $\beta$-ra (Al--Pt $@ETAAP@$, Ti--Pt $@ETATP@$) és a MICROSCOPE-korlátnál.
\begin{table}[h]\centering\footnotesize
\begin{tabular}{lccc}\toprule
pár & $\Delta Q_e$ & $\eta/\beta$ & $\eta$ $|\beta|=@BMIC@$ mellett\\\midrule
@EROWS@
\bottomrule\end{tabular}
\caption{Az extra tagból eredő összetételfüggés (forrás a Föld, $x=@XB@$).}\label{tab:eta}
\end{table}

\textbf{Órák.} $\nu_i\propto\alpha_{EM}^{\kappa_i}$ és $\varphi=xU$, $U=-\Phi/c^2$ mellett $(c^2/\alpha)\,d\alpha/d\Phi=\beta x$, és egy órapár éves modulációja $(\kappa_1-\kappa_2)\beta x\,\Delta\Phi/c^2$ (S16; a Yukawa-faktor 1\,CSE-nél $\lambda_{\min}$ mellett $@YUKF@$-val tér el 1-től). Lange és mtsai (2021) $(c^2/\alpha)\,d\alpha/d\Phi=14(11)\times10^{-9}$-t mértek, $\Delta\Phi/c^2=1{,}65\times10^{-10}$ mellett, a Yb$^+$ E3/E2 aránnyal ($\kappa_\alpha=-6{,}95$, amplitúdó $-16(13)\times10^{-18}$).

\begin{table}[h]\centering\footnotesize
\begin{tabular}{lccccc}\toprule
teszt & mért & határ & együttható & $|\beta|_{\max}$ & $\beta$ $2\sigma$ intervalluma\\\midrule
@BROWS@
\bottomrule\end{tabular}
\caption{Korlátok $\beta$-ra. Határ $=|c|+2\sqrt{\sigma_{\rm stat}^2+\sigma_{\rm syst}^2}$ (a kapu konvenciója). Együttható: WEP-soroknál $\eta/\beta$, az órasornál $(c^2/\alpha)(d\alpha/d\Phi)/\beta=x$.}\label{tab:beta}
\end{table}
A MICROSCOPE (Touboul és mtsai 2022, $\eta(\mathrm{Ti,Pt})=[-1{,}5\pm2{,}3\pm1{,}5]\times10^{-15}$) $|\beta|\le @BMIC@$-t ad ($2\sigma$ intervallum $[@BMICLO@;\ @BMICHI@]$; Damour--Donoghue-normálásban $|d_e|\le @DEMIC@$); az órakorlát $@CLKR@$-szor gyengébb. A MICROSCOPE-korlátnál az éves $\Delta\alpha/\alpha$ $@DAA@$, a Yb$^+$ E3/E2 amplitúdó $@AYBA@$ (a mért $1\sigma$ $@AYBR@$-szerese); egy Th-229 magóra ($K=5900(2300)$, Beeks és mtsai 2024) egy $|\kappa|\lesssim1$ optikai órához képest $@ATH@$-t mutatna, azaz az említett $1\sigma$ $@ATHR@$-szeresét, így egy $10^{-18}$ szintű magóra elérné a MICROSCOPE érzékenységét (\ref{fig:clk}.~ábra). A kozmológiai sodródások elhanyagolhatók: $\dot\alpha/\alpha\approx @ADOT@$\,év$^{-1}$ (Lange és mtsai: $1{,}0(1{,}1)\times10^{-18}$\,év$^{-1}$), a fotonlecsatolódáskor $\Delta\alpha/\alpha\approx @DADEC@$. A tag a közönséges anyag skalárforrását legfeljebb $x|\beta|Q_e=@SRCSH@$-vel tolja el, így a 4.~szakasz U2-Y számai változatlanok.

\begin{figure}[htbp]\centering\includegraphics[width=0.66\linewidth]{fig2_beta_bounds_HU.png}\\
\includegraphics[width=0.66\linewidth]{fig3_clock_modulation_HU.png}
\caption{Fent: korlátok $|\beta|$-ra. Lent: az éves óraarány-amplitúdó $|\beta|$ függvényében; árnyékolva: a MICROSCOPE által kizárt rész.}\label{fig:clk}\end{figure}

\subsection{Paritássértő $\theta(\varphi)F\tilde F$}
Az $\mathcal L=\tfrac12(E^2-B^2)+\theta E\!\cdot\!B$ esetben a két helicitásra $\omega^2=k^2\pm\dot\theta k$, és a polarizációs sík $\Delta\chi=\Delta\theta/2$ szöggel fordul el (S17), Diego-Palazuelos és mtsai (2022) szerint is. $\theta=\theta_1\varphi$ mellett $\Delta\chi=\theta_1\Delta\varphi/2$. Az U2-Y-ban $\varphi$ $\lambda$-nál kisebb skálákon a helyi sűrűséget követi: a fotonlecsatolódáskor ($z\approx1090$) $\varphi\approx @PHIDEC@$ $\lambda=100$\,pc mellett, $\lambda^2$-tel skálázva. A CMB esetén a forgatást a galaktikus porhoz képest mérik, így $\Delta\varphi_{\rm CMB}=@DPHICMB@$ ($\lambda=100$\,pc) és $@DPHICMBMIN@$ ($\lambda_{\min}$). Eskilt \& Komatsu (2022) $0{,}342^{+0{,}094}_{-0{,}091}$\,fokot talál; $|\Delta\chi|\le @CHICMB@$\,fok alapján $|\theta_1|\le @THCMB@$ (100\,pc) és $@THCMBMIN@$ ($\lambda_{\min}$). A $z>2$ rádiógalaxisok UV-polarizációja ($-0{,}8\pm2{,}2$\,fok, di Serego Alighieri és mtsai 2010) a megfigyelő $\varphi$-jéhez viszonyít, amelyet a Nap és a Föld ural, $\Delta\varphi\approx @DPHIRG@$: $|\theta_1|\le @THRG@$ minden $\lambda$-ra; a CMB-korlát $\lambda\approx @LCROSS@$\,m felett erősebb (\ref{fig:th}.~ábra). A jelentett CMB-szög előállításához $|\theta_1|\approx @THCENT@$ kellene; $|\theta_1|\sim1$ esetén a forgatás $@CHI1@$\,rad. Ezért a jelentett CMB-szöget nem kapcsoljuk a TAL-hoz. Mivel $\varphi$ forrása energia, $\varphi$ paritásra páros, így $\theta_1\ne0$ sértené a P- és CP-szimmetriát.

\begin{figure}[htbp]\centering\includegraphics[width=0.7\linewidth]{fig4_theta_lambda_HU.png}
\caption{Korlátok $|\theta_1|$-re a Yukawa-hatótáv függvényében. Pontozott: a helyi követési becslésen túl.}\label{fig:th}\end{figure}

\subsection{Szükséges, megengedett vagy korlátozott?}
Egyik tag sem szükséges: az U2-Y $\beta=\theta_1=0$ mellett minden felsorolt teszten átmegy, és egyetlen mérés sem kíván nullától eltérő értéket. Az $f(\varphi)F^2$ tag $|\beta|\le @BMIC@$ esetén megengedett, és ekkor ezen a szinten megtöri az U2-Y univerzalitását; korlátozott, nem előre jelzett. A $\theta_1\varphi F\tilde F$ tag csak nagyon gyengén korlátozott. Egyik korlátból sem vezetünk le TAL-előrejelzést. Radiatív stabilitás: az anyagszektor csak $\tilde g$-n keresztül függ $\varphi$-től, így a $\tilde g$-re nézve kovariánsan regularizált anyaghurkok $\tilde g$ funkcionáljait adják, külön $\varphi F^2$ tag nélkül; gravitonokat, étert vagy $\varphi$-kvantumokat tartalmazó hurkok gravitációsan elnyomva kelthetnek ilyet. Ez érv, nem számítás (státusz: \emph{nyitott}, \ref{tab:tests}.~táblázat).

\section{Az U2-Y tesztlista újrafuttatása a hatással}
\begin{table}[h]\centering\footnotesize
\begin{tabular}{lccc}\toprule
teszt & érték & határ & státusz\\\midrule
@TROWS@
\bottomrule\end{tabular}
\caption{Újrafuttatás a referenciapontban ($\alpha_Y=@AYB@$, ahol kell $\lambda=100$\,pc, éter-referenciapont, $\beta=\theta_1=0$, kivéve a három \emph{korlátozott} sort). Határok: MICROSCOPE $@LMICV@$, E\"ot-Wash $@LBETI@$, Cassini $@CAS@$, MORE $\sigma=10^{-6}$, J0337 $@LSEP@$, GW170817 $[@GWLO@,\,@GWHI@]$, Shapiro $[@SHLO@,\,@SHHI@]$, $\hat\alpha_1$ $(@A1BLO@,\,@A1BHI@)$, $|\hat\alpha_2|<@A2H@$.}\label{tab:tests}
\end{table}
\begin{figure}[htbp]\centering\includegraphics[width=0.95\linewidth]{fig1_tests_HU.png}
\caption{Státusz tesztenként.}\label{fig:tests}\end{figure}
Feltételes sorok: $\hat\alpha_1$ (a neutroncsillagok éter-érzékenységei elhanyagolva), $\hat\alpha_2$ (a $c_2$-hangolás kell hozzá), a Yukawa-hatótáv (adatokkal korlátozott bemenet, nem levezetett) és az $\alpha_Y$-ablak. A MORE előrejelzés: $1-\gamma=@OMG@$, azaz $\sigma=10^{-6}$ mellett $@MSIG@\,\sigma$. Egyik sor sem bukik.

\FloatBarrier
\section{Amit nem mutatunk meg}
Itt nem számoltuk: az éter energiaimpulzus-tenzorát és a második poszt-newtoni rendet; a neutroncsillagok erős téri éter-érzékenységeit; a csatolt rendszer Hamilton-analízisét a dőlési módusön és a lineáris hullámmódusokon túl; az éter nemlineáris stabilitását; a Yukawa-tömeg és $\lambda$ eredetét; a fenti érven túli hurokkorrekciókat; a kozmológiát éterrel és masszív skalárral. Az átmenő bejegyzések a referenciapontban és a megadott ablakokon belül érvényesek.

\section{Következtetés}
A hatás minden felsorolt teszttel konzisztens: a TAL jelölt mikroszkopikus kiegészítése, feltételesen az éter-csatolásokra ($c_1\ge @CT@$, $c_{14}\le c_1$, $c_{14}\lesssim @C14R@$, $|c_{13}|\le10^{-15}$, $c_2$ $@DC2H@$-re hangolva), a $\lambda\in[@LMIN@,\,\ge @LVAL@]$\,m Yukawa-hatótávra és az $\alpha_Y\in[@YWLO@,\,@YWHI@]$ ablakra. Pontosan visszaadja a II-Fluid forrást és $s=s_{BD}/2$-t, minden órát univerzálissá tesz, és megtartja az U2-Y előrejelzéseit ($1-\gamma=@OMG@$, éterrel együtt $\hat\alpha_1\approx @A1T@$, $\Delta_{\rm J0337}=@SEP@$, $c_{GW}-c_{EM}\approx @DCE@$). Extra elektromágneses tag nem szükséges; az $f(\varphi)F^2$-t a MICROSCOPE $|\beta|\le @BMIC@$-re korlátozza, a $\theta_1\varphi F\tilde F$ gyakorlatilag teszteletlen. A hatás az előregisztrációk után készült; pozitív TAL-megfigyelés nincs.

\section*{Reprodukálhatóság}
A \texttt{python3 micro\_action.py} minden táblázatot és ábrát megír; a \texttt{-{}-check} ideiglenes mappában újraépíti és bájtra összeveti őket; a \texttt{-{}-check-tol} a \texttt{tolcompare.py}-t alkalmazza (megfigyelhetők relatív $10^{-9}$, reziduumok abszolút $10^{-9}$, $|r|\le10^{-8}$, PNG pixelek és metaadatok); a \texttt{-{}-unit-test} @NUT@ egységtesztet futtat. A \texttt{build\_docs.py} és a \texttt{build\_texts.py} a dokumentumokat és szövegeket építi újra.

\section*{Hivatkozások}
{\footnotesize [v]: ehhez a csomaghoz 2026-12-14-én olvasott kivonat vagy szöveg; [u]: az u-keret csomagban ellenőrizve; [g]: a kapu-csomagban ellenőrizve.\par
\begin{itemize}\itemsep0pt
\item[{[v]}] Touboul P. és mtsai 2022, PRL 129, 121102, arXiv:2209.15487 (MICROSCOPE).
\item[{[v]}] Lange R. és mtsai 2021, PRL 126, 011102, arXiv:2010.06620.
\item[{[v]}] Beeks K. és mtsai 2024, arXiv:2407.17300 (Th-229 $\alpha$-érzékenység).
\item[{[v]}] Damour T., Donoghue J.\,F.\ 2010, arXiv:1007.2790 (21., 25. egyenlet, I.~táblázat).
\item[{[v]}] Eskilt J.\,R., Komatsu E.\ 2022, PRD 106, 063503, arXiv:2205.13962. \quad Minami Y., Komatsu E.\ 2020, PRL 125, 221301, arXiv:2011.11254.
\item[{[v]}] Diego-Palazuelos P. és mtsai 2022, PRL 128, 091302, arXiv:2201.07682.
\item[{[v]}] di Serego Alighieri S., Ni W.-T., Pan W.-P.\ 2010, ApJ 715, 33, arXiv:1003.4823.
\item[{[v]}] Foster B.\,Z., Jacobson T.\ 2006, PRD 73, 064015, arXiv:gr-qc/0509083 (3., 10., 11., 14., 15., 17. egyenlet).
\item[{[v]}] Jacobson T.\ 2008, arXiv:0801.1547 (1--3. egyenlet). \quad Oost J., Mukohyama S., Wang A.\ 2018, PRD 97, 124023, arXiv:1802.04303.
\item[{[u]}] Abbott B.\,P. és mtsai 2017, ApJL 848, L13. \quad Shao L., Wex N.\ 2012, arXiv:1209.4503. \quad Shao L. és mtsai 2013, arXiv:1307.2552. \quad McKee C.\,F. és mtsai 2015, arXiv:1509.05334.
\item[{[g]}] Schlamminger S. és mtsai 2008; Wagner T.\,A. és mtsai 2012; Voisin G. és mtsai 2020; Brown J.\,D.\ 1993; Planck Collaboration 2020; NIST izotóp-összetételek; CODATA 2018.
\item[{[v]}] Gupta T. és mtsai\ 2021, Class.\ Quantum Grav.\ 38, 195003, arXiv:2104.04596 (21., 80., 82., A.14. egyenlet). \quad Yagi K., Blas D., Barausse E., Yunes N.\ 2014, PRD 89, 084067, arXiv:1311.7144.
\item[{[v]}] Liu és mtsai\ 2020, MNRAS 499, 2276, arXiv:2009.12544 (J1909$-$3744). \quad Freire P.\,C.\,C. és mtsai\ 2012, MNRAS 423, 3328, arXiv:1205.1450. \quad Antoniadis J. és mtsai\ 2013, Science 340, 1233232, arXiv:1304.6875. \quad Ding és mtsai\ 2020, ApJ 896, 85, arXiv:2004.14668.
\item[{[v]}] Schettino G. és mtsai\ 2018, Celest.\ Mech.\ Dyn.\ Astron.\ 130, 72, arXiv:1804.02996. \quad BepiColombo napkonjunkciós kísérletek, arXiv:2201.05107. \quad Iess L. és mtsai\ 2021, Space Sci.\ Rev.\ 217, 21. \quad ESA 2026, BepiColombo érkezési hírek.
\item[{[v]}] Barausse E., Yunes N., Chamberlain K.\ 2016, PRL 116, 241104, arXiv:1603.04075. \quad Dipólsugárzás kettős neutroncsillagokból (ZAIGA), arXiv:2106.04883.
\item[{[v]}] Wolf P. és mtsai\ 2019, arXiv:1908.11785. \quad Campbell C.\,J. és mtsai\ 2012, PRL 108, 120802, arXiv:1110.2490. \quad Joshi és mtsai\ 2025, arXiv:2512.16152. \quad Venkatraman Krishnan és mtsai\ 2026, arXiv:2607.02064.
\item[{[v]}] Robinson S.\,P., Wilczek F.\ 2006, PRL 96, 231601, hep-th/0509050. \quad Pietrykowski A.\,R.\ 2007, PRL 98, 061801, hep-th/0606208. \quad Drummond I.\,T., Hathrell S.\,J.\ 1980, PRD 22, 343.
\item Szabolcsi D.\ 2026: Zenodo 10.5281/zenodo.25154786 (elsőbbségi előregisztráció), 10.5281/zenodo.25157418 (nyolcsávos előregisztráció), 10.5281/zenodo.25159054 (szétválasztási csomag r2), 10.5281/zenodo.25165325 (off-shell hatás-kapu); u-keret keresési csomag (2026-12-13).
\end{itemize}}

\medskip{\footnotesize \copyright{} 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) \textperiodcentered{} Licenc: CC BY-NC 4.0 International --- Kereskedelmi hasznosítás kizárólag a szerző engedélyével.}
\end{document}
"""


ADJ = {"EN": [
 (r"An aether benchmark point meets every listed aether bound, but", r"stated openly.",
  r"An aether benchmark point meets every listed aether bound. With the strong-field aether sensitivities of neutron stars (Gupta et al.\ 2021), $\hat\alpha_1$ passes for J1738 and J1909 on six equations of state and caps $\alpha_Y\le @CAP@$; the strong-field $\hat\alpha_2$ stays open because the derivative $\sigma'$ of the sensitivity has not been computed, and the weak-field $\alpha_2$ is a relation for $c_2$, not a consequence of the action."),
 (r"Neither extra term is required by any measurement. Of", r"none fails.",
  r"Neither extra term is required by any measurement. Radiatively, matter loops regulated on $\tilde g$ give $\beta=0$ exactly; a $g$-defined matter cutoff would give $|\beta|=@BCSM@$ and is excluded, and graviton loops with a hard cutoff stay below the MICROSCOPE bound only for $\Lambda<@LMAXG@$\,GeV. $\lambda$ and $\alpha_Y$ are free parameters. Of @NTESTS@ rows of the rerun test list, @NPASS@ pass, @NPREDICTION@ is a prediction (MORE), @NCONSTRAINED@ are bounds on the optional terms, @NPARAMETER@ are free parameters, @NOPEN@ are open and @NCONDITIONAL@ are conditional; none fails. MORE is the decisive channel: at the projected formal sensitivity $1-\gamma$ would be seen at $@SGM@\sigma$, and a null result would exclude $\alpha_Y>@MORENULL@$."),
 (r"Added to the TAL preferred-frame terms (linear", r"superposition", r"Added to the TAL preferred-frame terms without neutron-star sensitivities (linear superposition"),
 (r"$x^2=@A2Q@$ beyond).", r"beyond).", r"$x^2=@A2Q@$ beyond). Section~\ref{sec:sf} adds the sensitivities and gives $\hat\alpha_1(\mathrm{J1738})=@A1TOT@$."),
 (r"(strong field, if the unknown neutron-star aether sensitivities are negligible)", r"negligible)", r"(strong field, if the sensitivity derivative $\sigma'$ were negligible, Sec.~\ref{sec:sf})"),
 (r"Radiative stability: the matter sector", r"Table~\ref{tab:tests}).", r"Radiative stability is computed in Sec.~\ref{sec:rad}: matter loops give $\beta=0$ exactly, graviton loops stay below the bound for $\Lambda<@LMAXG@$\,GeV."),
 (r"$|\hat\alpha_2|<@A2H@$.}\label{tab:tests}", r"tab:tests}", r"$|\hat\alpha_2|<@A2H@$, J1909 $|\hat\alpha_1|<2.1\times10^{-5}$.}\label{tab:tests}"),
 (r"Conditional rows: $\hat\alpha_1$", r"No row fails.", r"No row is conditional. The two \emph{parameter} rows are $\lambda$ and $\alpha_Y$ (Sec.~\ref{sec:par}); the two \emph{open} rows are the strong-field $\hat\alpha_2$ (unknown $\sigma'$) and the graviton-loop $\beta$ with a hard cutoff at $\bar M_{\rm Pl}$ (Sec.~\ref{sec:rad}). MORE is a prediction: $1-\gamma=@OMG@$, i.e.\ $@MSIG@\,\sigma$ for $\sigma=10^{-6}$ and $@SGM@\sigma$ at the projected formal sensitivity (Sec.~\ref{sec:det}). No row fails."),
 (r"Not computed here: the aether stress tensor", r"inside the stated windows.", r"Not computed here: the aether stress tensor and the second post-Newtonian order; the sensitivity derivative $\sigma'$ of neutron stars (needed for $\hat\alpha_2$) and sensitivities beyond the Tolman VII fit; the Hamiltonian analysis of the coupled system beyond the tilt mode and the linear wave modes; nonlinear stability of the aether; a mechanism that fixes $\lambda$ or $\alpha_Y$; gauge-independent power-law gravitational loop terms; cosmology with the aether and the massive scalar; a sourced numeric SKA projection for $\hat\alpha_1$ and numeric projections for J0337 and for NS--BH dipole radiation. The pass entries hold at the benchmark and inside the stated ranges."),
 (r"The action is consistent with every listed test: it is", r"there is no positive TAL observation.", r"The action is consistent with every listed test that could be computed: it is a candidate microscopic completion of TAL. It reproduces the II-Fluid source and $s=s_{BD}/2$ exactly, makes all clocks universal, and keeps the U2-Y predictions ($1-\gamma=@OMG@$, $\hat\alpha_1(\mathrm{J1738})=@A1TOT@$ with aether sensitivities, $\Delta_{\rm J0337}=@SEP@$, $c_{GW}-c_{EM}\approx @DCE@$). The aether couplings are constrained ($c_1\ge @CT@$, $c_{14}\le c_1$, $|c_{13}|\le10^{-15}$, $c_2$ within $@DC2W@$ of $c_{14}/(1-2c_{14})$); $\lambda\in[@LMIN@,\,\ge @LVAL@]$\,m and $0<\alpha_Y\le @CAP@$ are free parameters, not derived. Matter loops keep $\beta=0$ exactly if the matter UV completion respects $\tilde g$; graviton loops need $\Lambda<@LMAXG@$\,GeV or a regulator without power divergences (open). The strong-field $\hat\alpha_2$ stays open until $\sigma'$ is computed. MORE is the decisive test: projected $@SGM@\sigma$, and a null result would exclude $\alpha_Y>@MORENULL@$. An extra electromagnetic term is not required; $f(\varphi)F^2$ is bounded by MICROSCOPE at $|\beta|\le @BMIC@$, and $\theta_1\varphi F\tilde F$ is effectively untested. The action was written after the pre-registrations; there is no positive TAL observation, and no prediction is drawn from a failed fit."),
], "HU": [
 (r"Egy éter-referenciapont minden felsorolt éterkorlátnak megfelel, de", r"nyíltan kimondjuk.",
  r"Egy éter-referenciapont minden felsorolt éterkorlátnak megfelel. A neutroncsillagok erős téri éter-érzékenységeivel (Gupta és mtsai 2021) $\hat\alpha_1$ hat állapotegyenletre megfelel a J1738-ra és a J1909-re, és $\alpha_Y\le @CAP@$ korlátot ad; az erős téri $\hat\alpha_2$ nyitott marad, mert az érzékenység $\sigma'$ deriváltját még nem számolták ki, a gyenge téri $\alpha_2$ pedig $c_2$-re vonatkozó reláció, nem a hatás következménye."),
 (r"Egyik extra tagot sem követeli meg mérés. Az", r"egyik sem bukik.",
  r"Egyik extra tagot sem követeli meg mérés. Sugárzási korrekciókban a $\tilde g$-n regularizált anyaghurkok egzaktul $\beta=0$-t adnak; egy $g$-ben definiált anyagi levágás $|\beta|=@BCSM@$-t adna, ez kizárt, az éles levágású gravitonhurkok pedig csak $\Lambda<@LMAXG@$\,GeV esetén maradnak a MICROSCOPE-korlát alatt. $\lambda$ és $\alpha_Y$ szabad paraméterek. Az újrafuttatott tesztlista @NTESTS@ sorából @NPASS@ megfelel, @NPREDICTION@ jóslat (MORE), @NCONSTRAINED@ az opcionális tagok korlátja, @NPARAMETER@ szabad paraméter, @NOPEN@ nyitott és @NCONDITIONAL@ feltételes; egyik sem bukik. A döntő csatorna a MORE: a tervezett formális érzékenységen $1-\gamma$ $@SGM@\sigma$-val látszana, nulleredmény pedig kizárná az $\alpha_Y>@MORENULL@$ értékeket."),
 (r"A TAL kitüntetett-rendszer tagjaihoz adva (lineáris", r"szuperpozíció", r"A TAL kitüntetett-rendszer tagjaihoz neutroncsillag-érzékenységek nélkül adva (lineáris szuperpozíció"),
 (r"azon túl $x^2=@A2Q@$).", r"@A2Q@$).", r"azon túl $x^2=@A2Q@$). A \ref{sec:sf}.~szakasz hozzáadja az érzékenységeket, és $\hat\alpha_1(\mathrm{J1738})=@A1TOT@$-t ad."),
 (r"(erős tér, ha a neutroncsillagok ismeretlen éter-érzékenységei elhanyagolhatók)", r"elhanyagolhatók)", r"(erős tér, ha az érzékenység $\sigma'$ deriváltja elhanyagolható volna, \ref{sec:sf}.~szakasz)"),
 (r"Radiatív stabilitás: az anyagszektor", r"\ref{tab:tests}.~táblázat).", r"A sugárzási stabilitást a \ref{sec:rad}.~szakasz számolja ki: az anyaghurkok egzaktul $\beta=0$-t adnak, a gravitonhurkok $\Lambda<@LMAXG@$\,GeV esetén a korlát alatt maradnak."),
 (r"$|\hat\alpha_2|<@A2H@$.}\label{tab:tests}", r"tab:tests}", r"$|\hat\alpha_2|<@A2H@$, J1909 $|\hat\alpha_1|<2{,}1\times10^{-5}$.}\label{tab:tests}"),
 (r"Feltételes sorok: $\hat\alpha_1$", r"Egyik sor sem bukik.", r"Feltételes sor nincs. A két \emph{paraméter} sor $\lambda$ és $\alpha_Y$ (\ref{sec:par}.~szakasz); a két \emph{nyitott} sor az erős téri $\hat\alpha_2$ (ismeretlen $\sigma'$) és a gravitonhurok-$\beta$ éles levágással $\bar M_{\rm Pl}$-nél (\ref{sec:rad}.~szakasz). A MORE jóslat: $1-\gamma=@OMG@$, azaz $\sigma=10^{-6}$ mellett $@MSIG@\,\sigma$, a tervezett formális érzékenységen $@SGM@\sigma$ (\ref{sec:det}.~szakasz). Egyik sor sem bukik."),
 (r"Itt nem számoltuk: az éter energiaimpulzus-tenzorát", r"ablakokon belül érvényesek.", r"Itt nem számoltuk: az éter energiaimpulzus-tenzorát és a második poszt-newtoni rendet; a neutroncsillagok érzékenységének $\sigma'$ deriváltját (ez kell $\hat\alpha_2$-höz) és a Tolman VII illesztésen túli érzékenységeket; a csatolt rendszer Hamilton-analízisét a dőlési módusön és a lineáris hullámmódusokon túl; az éter nemlineáris stabilitását; $\lambda$-t vagy $\alpha_Y$-t rögzítő mechanizmust; a mértékfüggetlen hatványszerű gravitációs huroktagokat; a kozmológiát éterrel és masszív skalárral; forrással igazolt numerikus SKA-előrejelzést $\hat\alpha_1$-re, valamint numerikus előrejelzést a J0337-re és az NS--FL dipólsugárzásra. A megfelelő bejegyzések a referenciapontban és a megadott tartományokon belül érvényesek."),
 (r"A hatás minden felsorolt teszttel konzisztens: a TAL", r"pozitív TAL-megfigyelés nincs.", r"A hatás minden kiszámolható felsorolt teszttel konzisztens: a TAL jelölt mikroszkopikus kiegészítése. Pontosan visszaadja a II-Fluid forrást és $s=s_{BD}/2$-t, minden órát univerzálissá tesz, és megtartja az U2-Y előrejelzéseit ($1-\gamma=@OMG@$, éter-érzékenységekkel $\hat\alpha_1(\mathrm{J1738})=@A1TOT@$, $\Delta_{\rm J0337}=@SEP@$, $c_{GW}-c_{EM}\approx @DCE@$). Az éter-csatolások korlátozottak ($c_1\ge @CT@$, $c_{14}\le c_1$, $|c_{13}|\le10^{-15}$, $c_2$ legfeljebb $@DC2W@$-vel tér el $c_{14}/(1-2c_{14})$-től); $\lambda\in[@LMIN@,\,\ge @LVAL@]$\,m és $0<\alpha_Y\le @CAP@$ szabad paraméterek, nem levezetettek. Az anyaghurkok egzaktul megtartják $\beta=0$-t, ha az anyag UV-kiegészítése tiszteletben tartja $\tilde g$-t; a gravitonhurkokhoz $\Lambda<@LMAXG@$\,GeV vagy hatványdivergencia nélküli regularizálás kell (nyitott). Az erős téri $\hat\alpha_2$ addig nyitott, amíg $\sigma'$-t ki nem számolják. A döntő teszt a MORE: tervezetten $@SGM@\sigma$, nulleredmény esetén $\alpha_Y>@MORENULL@$ kizárva. Extra elektromágneses tag nem szükséges; az $f(\varphi)F^2$-t a MICROSCOPE $|\beta|\le @BMIC@$-re korlátozza, a $\theta_1\varphi F\tilde F$ gyakorlatilag teszteletlen. A hatás az előregisztrációk után készült; pozitív TAL-megfigyelés nincs, és bukott illesztésből nem vezetünk le jóslatot."),
]}
INS = {"EN": [(r"\section{U2-Y test list rerun with the action}", docs_ext.SEC_EN + "\n\\FloatBarrier\n")],
       "HU": [(r"\section{Az U2-Y tesztlista újrafuttatása a hatással}", docs_ext.SEC_HU + "\n\\FloatBarrier\n")]}

def extra(v, hu, N):
    import contextlib, io
    sys.path.insert(0, HERE)
    import micro_action
    with contextlib.redirect_stdout(io.StringIO()):
        nut = micro_action.unit_tests()
    v["NUT"] = str(nut)
    v["NCMP"] = str(len(N["U2Y"]["compare_u_frame"]))
    return v

def between(t, a, b, new):
    i = t.index(a); j = t.index(b, i) + len(b)
    assert t.count(a) == 1
    return t[:i] + new + t[j:]

def adjust(t, lang):
    for a, b, new in ADJ[lang]:
        t = between(t, a, b, new)
    for a, new in INS[lang]:
        assert t.count(a) == 1, a
        t = t.replace(a, new + a)
    return t

def fill(tpl, v):
    for k in sorted(v, key=len, reverse=True):
        tpl = tpl.replace("@" + k + "@", v[k])
    left = re.findall(r"@[A-Z0-9_a-z]+@", tpl)
    if left:
        raise SystemExit("unfilled template keys: %s" % sorted(set(left)))
    return tpl

def build(outdir):
    N, BB = load()
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1", TZ="UTC")
    for lang, tpl, hu in (("EN", EN, False), ("HU", HU, True)):
        v = extra(V(hu, N, BB), hu, N)
        v.update(docs_ext.V_ext(hu, N, sci, fx))
        tpl = adjust(tpl, lang)
        v["BABEL"] = r"\usepackage[magyar]{babel}" if hu else r"\usepackage[english]{babel}"
        v["PDFTITLE"] = ("Mikroszkopikus hatás a TAL U2-Y jelöltjéhez" if hu else "A microscopic action for the TAL candidate U2-Y")
        tex = fill(tpl, v); fn = "tal_micro_action_%s" % lang
        open(os.path.join(outdir, fn + ".tex"), "w", encoding="utf-8").write(tex)
        for _ in range(2):
            r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", fn + ".tex"], cwd=outdir, capture_output=True, text=True, errors="replace", env=env)
            if r.returncode:
                print(r.stdout[-3000:]); sys.exit(1)
        log = open(os.path.join(outdir, fn + ".log"), encoding="latin-1").read()
        bad = [l for l in log.splitlines() if ("Overfull" in l or "Underfull" in l or "Missing character" in l or "Undefined control" in l or "undefined" in l.lower() or "??" in l)]
        if bad:
            print("\n".join(bad[:40])); sys.exit("layout problems in " + fn)
        for ext in (".aux", ".log", ".out"):
            p = os.path.join(outdir, fn + ext)
            if os.path.exists(p):
                os.remove(p)
        print("built", fn + ".pdf")

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

if __name__ == "__main__":
    if "--check" in sys.argv:
        tmp = tempfile.mkdtemp(prefix="tal_ma_docs_")
        for fn in os.listdir(HERE):
            if fn.endswith((".json", ".csv", ".png")) or fn in ("micro_action.py", "micro_action_ext.py", "docs_ext.py", "tolcompare.py"):
                shutil.copy(os.path.join(HERE, fn), tmp)
        shutil.copytree(os.path.join(HERE, "inputs"), os.path.join(tmp, "inputs"))
        shutil.copy(os.path.abspath(__file__), tmp)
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
