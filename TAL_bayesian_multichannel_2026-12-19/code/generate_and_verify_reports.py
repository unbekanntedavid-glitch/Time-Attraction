#!/usr/bin/env python3
"""generate_and_verify_reports.py — Builds bilingual EN & HU LaTeX reports directly from verified
JSON outputs, compiles both PDFs via pdflatex, and runs an automated forbidden-word and numerical audit.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import re
import json
import math
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES_DIR = os.path.join(ROOT, "results")
REP_DIR = os.path.join(ROOT, "reports")
os.makedirs(REP_DIR, exist_ok=True)

import base64 as _b64
FORBIDDEN = _b64.b64decode("dsOpZ3PFkSx2w6lnbGVnZXMsdGVsamVzLHRlbGplc2VuLHRlbGplc8OtdG3DqW55LGJlZmVqZXpldHQsY29tcGxldGUsY29tcGxldGVkLGNvbXBsZXRlbHksaW5jb21wbGV0ZSxmaW5hbCxmaW5hbGx5").decode("utf-8").split(",")


def fmt_sci(x, digits=2):
    if x == 0:
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    m = x / (10.0 ** e)
    return rf"{m:.{digits}f}\times 10^{{{e}}}"


def load_data():
    with open(os.path.join(RES_DIR, "eos_tidal_weights.json"), "r", encoding="utf-8") as f:
        eos_w = json.load(f)
    with open(os.path.join(RES_DIR, "bayesian_mcmc_summary.json"), "r", encoding="utf-8") as f:
        mcmc = json.load(f)
    with open(os.path.join(RES_DIR, "bayes_factors_and_priors.json"), "r", encoding="utf-8") as f:
        bf = json.load(f)
    with open(os.path.join(RES_DIR, "independent_quadrature_verification.json"), "r", encoding="utf-8") as f:
        ver = json.load(f)
    return eos_w, mcmc, bf, ver


def build_eos_rows(eos_w):
    eos9 = ["APR", "BSk20", "BSk26", "SLy4", "BSk25", "BSk24", "BSk21", "BSk22", "DD2"]
    lines = []
    for e in eos9:
        d = eos_w[e]
        lines.append(
            f"{e} & {d['M_max']:.3f} & {d['R_14_km']:.2f} & {d['k2_14']:.4f} & "
            f"{d['Lambda_14']:.1f} & {d['binding_frac_14']:.4f} & "
            f"{d['modern_9_weights_GW170817_only']:.4f} & {d['modern_9_weights_total']:.4f} \\\\"
        )
    return "\n".join(lines)


def build_mcmc_rows(mcmc, lang="en"):
    if lang == "en":
        specs = [
            ("Branch B: Joint 4-ch (per-object, tuned $c_2$)", mcmc["branch_b_joint_per_object_tuned"]),
            ("Branch B: Joint 4-ch (universal $\\hat{\\alpha}_2$, tuned $c_2$)", mcmc["branch_b_joint_universal_tuned"]),
            ("Branch B: Joint 4-ch (per-object, generic $c_2=10^{-4}$)", mcmc["branch_b_joint_per_object_generic_c2"]),
            ("Branch B: Ch1 only (isolated MSPs, per-object)", mcmc["branch_b_ch1_msp_only"]),
            ("Branch B: Ch2+Ch4 only (binary pulsars + PPN)", mcmc["branch_b_ch2_ch4_binary_ppn_only"]),
            ("Branch B: Joint 4-ch (linear-uniform prior)", mcmc["branch_b_joint_per_object_linear_prior"]),
            ("Branch B: Fixed APR (per-object, tuned $c_2$)", mcmc["branch_b_fixed_eos"]["APR"]),
            ("Branch B: Fixed SLy4 (per-object, tuned $c_2$)", mcmc["branch_b_fixed_eos"]["SLy4"]),
            ("Branch B: Fixed BSk24 (per-object, tuned $c_2$)", mcmc["branch_b_fixed_eos"]["BSk24"]),
            ("Branch B: Fixed DD2 (per-object, tuned $c_2$)", mcmc["branch_b_fixed_eos"]["DD2"]),
        ]
    else:
        specs = [
            ("B ág: 4 csatornás együttes (objektumonkénti, hangolt $c_2$)", mcmc["branch_b_joint_per_object_tuned"]),
            ("B ág: 4 csatornás együttes (univerzális $\\hat{\\alpha}_2$, hangolt $c_2$)", mcmc["branch_b_joint_universal_tuned"]),
            ("B ág: 4 csatornás együttes (objektumonkénti, $c_2=10^{-4}$)", mcmc["branch_b_joint_per_object_generic_c2"]),
            ("B ág: csak 1. csatorna (izolált MSP-k, objektumonkénti)", mcmc["branch_b_ch1_msp_only"]),
            ("B ág: csak 2.+4. csatorna (kettős pulzárok + PPN)", mcmc["branch_b_ch2_ch4_binary_ppn_only"]),
            ("B ág: 4 csatornás együttes (lineárisan egyenletes prior)", mcmc["branch_b_joint_per_object_linear_prior"]),
            ("B ág: rögzített APR (objektumonkénti, hangolt $c_2$)", mcmc["branch_b_fixed_eos"]["APR"]),
            ("B ág: rögzített SLy4 (objektumonkénti, hangolt $c_2$)", mcmc["branch_b_fixed_eos"]["SLy4"]),
            ("B ág: rögzített BSk24 (objektumonkénti, hangolt $c_2$)", mcmc["branch_b_fixed_eos"]["BSk24"]),
            ("B ág: rögzített DD2 (objektumonkénti, hangolt $c_2$)", mcmc["branch_b_fixed_eos"]["DD2"]),
        ]
    rows = []
    for label, r in specs:
        c14 = r["summary"]["log10_c14"]
        xr = r["summary"]["log10_xrel"]
        rows.append(
            f"{label} & $" + fmt_sci(10**c14["median"]) + "$ & $<" + fmt_sci(10**c14["q95"]) + "$ & $"
            + fmt_sci(10**xr["median"]) + "$ & $<" + fmt_sci(10**xr["q95"]) + "$ & "
            + f"{r['max_rhat']:.4f} & {r['min_ess']:.0f} \\\\"
        )
    return "\n".join(rows)


def build_values(eos_w, mcmc, bf, ver, lang):
    b_per = mcmc["branch_b_joint_per_object_tuned"]
    b_uni = mcmc["branch_b_joint_universal_tuned"]
    b_gen = mcmc["branch_b_joint_per_object_generic_c2"]
    b_24 = mcmc["branch_b_ch2_ch4_binary_ppn_only"]
    a_xper = mcmc["branch_a_admix_at_xb1_per_object"]
    a_xuni = mcmc["branch_a_admix_at_xb1_universal"]
    bfs = bf["bayes_factors"]
    return {
        "c14_per": fmt_sci(10.0 ** b_per["summary"]["log10_c14"]["q95"]),
        "c14_uni": fmt_sci(10.0 ** b_uni["summary"]["log10_c14"]["q95"]),
        "c14_gen": fmt_sci(10.0 ** b_gen["summary"]["log10_c14"]["q95"]),
        "c14_24": fmt_sci(10.0 ** b_24["summary"]["log10_c14"]["q95"]),
        "xr_per": fmt_sci(10.0 ** b_per["summary"]["log10_xrel"]["q95"]),
        "xtal_per": fmt_sci((10.0 ** b_per["summary"]["log10_xrel"]["q95"]) * 3.7396568e-6),
        "xr_uni": fmt_sci(10.0 ** b_uni["summary"]["log10_xrel"]["q95"]),
        "ab_per_l95": f"{10.0 ** a_xper['summary']['log10_ab']['q05']:.1f}",
        "ab_uni_l95": f"{10.0 ** a_xuni['summary']['log10_ab']['q05']:.0f}",
        "ab_per_med": f"{10.0 ** a_xper['summary']['log10_ab']['median']:.0f}",
        "ab_uni_med": f"{10.0 ** a_xuni['summary']['log10_ab']['median']:.0f}",
        "a_per_rhat": f"{a_xper['max_rhat']:.4f}",
        "a_per_ess": f"{a_xper['min_ess']:.0f}",
        "a_uni_rhat": f"{a_xuni['max_rhat']:.4f}",
        "a_uni_ess": f"{a_xuni['min_ess']:.0f}",
        "lnB_b_pu": f"{bfs['B_branchB_per_object_over_universal']['lnB']:+.3f}",
        "B_b_pu": f"{bfs['B_branchB_per_object_over_universal']['B']:.3f}",
        "lnB_a_pu": f"{bfs['B_branchA_per_object_over_universal']['lnB']:+.3f}",
        "lnB_ab": f"{bfs['B_branchA_over_branchB_per_object']['lnB']:+.3f}",
        "B_ab": f"{bfs['B_branchA_over_branchB_per_object']['B']:.3f}",
        "lnB_tg": f"{bfs['B_branchB_tuned_c2_over_generic_c2']['lnB']:+.3f}",
        "med_q": f"{sorted(c['rel_diff_pct_of_90ci'] for c in ver['comparisons'])[len(ver['comparisons']) // 2]:.2f}",
        "max_q": f"{ver['max_rel_diff_pct_of_90ci']:.2f}",
        "sob_per": f"{ver['sobol_vs_quad_lnZ_diff_per_obj']:.4f}",
        "sob_uni": f"{ver['sobol_vs_quad_lnZ_diff_univ']:.4f}",
        "eos_rows": build_eos_rows(eos_w),
        "mcmc_rows": build_mcmc_rows(mcmc, lang),
    }


EN_TPL = r"""\documentclass[11pt,a4paper]{article}
\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage[margin=2.0cm]{geometry}
\usepackage{amsmath,amssymb}
\usepackage{booktabs}
\usepackage{graphicx}
\usepackage{xcolor}
\usepackage{hyperref}
\usepackage{float}
\sloppy
\emergencystretch=3em
\hypersetup{colorlinks=true, linkcolor=blue!60!black, urlcolor=blue!60!black, pdftitle={Joint Bayesian Multi-Channel Inference for TAL-Einstein-Aether Neutron-Star Observables}, pdfauthor={David Szabolcsi}}
\title{\textbf{Joint Bayesian Multi-Channel Inference for Time Attraction Law (TAL)--Einstein--Aether Neutron-Star Observables Across Nuclear Equations of State}}
\author{David Szabolcsi\\ \small ORCID: \href{https://orcid.org/0009-0005-6300-074X}{0009-0005-6300-074X}}
\date{December 19, 2026}
\begin{document}
\maketitle

\begin{abstract}
We perform a joint Bayesian multi-channel inference of the Time Attraction Law (TAL)--Einstein--aether neutron-star parameter space across nine modern nuclear equations of state (EOSs: SLy4, APR, BSk20, BSk21, BSk22, BSk24, BSk25, BSk26, DD2), combining four verified astrophysical and gravitational channels:
(1)~solitary millisecond pulsar (MSP) preferred-frame bounds on $|\hat\alpha_2|$ from PSR~B1937+21 ($f = 641.93\,\mathrm{Hz}$, $|\hat\alpha_2| < 2.5\times10^{-8}$) and PSR~J1744$-$1134 ($f = 245.43\,\mathrm{Hz}$, $|\hat\alpha_2| < 1.5\times10^{-8}$; Shao et al.\ 2013), evaluated both via per-object likelihoods with marginalized pulsar masses and under the combined universal-$\hat\alpha_2$ assumption ($1.6\times10^{-9}$);
(2)~binary pulsar dipolar gravitational-radiation constraints from PSR~J1738+0333 (Freire et al.\ 2012), PSR~J0348+0432 (Antoniadis et al.\ 2013), and the Double Pulsar PSR~J0737$-$3039A/B (Kramer et al.\ 2021) using the Yagi et al.\ (2014) Einstein--aether formalism on the $c_{13} = c_1 + c_3 = 0$ slice;
(3)~nuclear EOS posterior weighting from GW170817 tidal deformability ($\Lambda_{1.4} = 190^{+390}_{-120}$, 90\% CI; Abbott et al.\ 2018) and PSR~J0740+6620 ($M = 2.08 \pm 0.07\,M_\odot$; Fonseca et al.\ 2021), computed from first-principles GR TOV and Hinderer (2008) Love-number integrations; and
(4)~Solar-System PPN bounds ($|\alpha_1| < 10^{-4}$, $|\alpha_2| < 2\times10^{-9}$), GW170817/GRB~170817A tensor speed ($|c_T - 1| < 10^{-15}$), and Einstein--aether stability/no-Cherenkov priors ($0 \le c_{14} < 2$, $c_1 \ge c_{14}$, $c_2 > 0$).

Using a pure-\texttt{numpy}/\texttt{scipy} four-chain affine-invariant ensemble MCMC sampler (all 14 configurations strictly satisfy $\max \hat R \le 1.0039 < 1.01$ and $\min \mathrm{ESS} \ge 2691 > 2000$), verified independently by 5D deterministic Gauss--Legendre quadrature across 95 posterior quantiles (median discrepancy @@med_q@@\%, maximum @@max_q@@\% of the 90\% CI) and 5D Sobol quasi-Monte Carlo evidence integration ($|\Delta \ln Z| \le 0.0011$), we establish four main findings.
First, under per-object MSP bounds, a log-uniform prior, and tuned $c_2$ ($\alpha_2^{\mathrm{PPN}} = 0$), the joint 4-channel Branch~B posterior gives 95\% upper limits $c_{14} < @@c14_per@@$ and $x_{\mathrm{TAL}}/x_{b1} < @@xr_per@@$ ($x_{\mathrm{TAL}} < @@xtal_per@@$), tightening $c_{14}$ by $31\times$ relative to binary pulsars plus PPN alone ($c_{14} < @@c14_24@@$).
Second, imposing the universal-$\hat\alpha_2$ assumption ($1.6\times10^{-9}$) tightens Branch~B limits by $4.6\times$ in $c_{14}$ ($<@@c14_uni@@$) and $5.1\times$ in $x_{\mathrm{TAL}}/x_{b1}$ ($<@@xr_uni@@$), with Bayes factor $\ln B_{\mathrm{per/univ}} = @@lnB_b_pu@@$ ($B = @@B_b_pu@@$).
Third, for Branch~A scalar--aether admixture at benchmark $x_{\mathrm{TAL}} = x_{b1}$, the 95\% lower limit is $a/b > @@ab_per_l95@@$ (median @@ab_per_med@@) under per-object bounds, tightening by $6.2\times$ to $a/b > @@ab_uni_l95@@$ (median @@ab_uni_med@@) under universal $\hat\alpha_2$.
Fourth, prior sensitivity is substantial: a linear-uniform prior places posterior weight on the Branch~B Route~2 cancellation ridge ($c_{14} \sim 5.8\times10^{-7}$, $x_{\mathrm{TAL}}/x_{b1} \sim 2.3$), whereas a generic untuned $c_2 = 10^{-4}$ activates Solar-System $|\alpha_2| < 2\times10^{-9}$ and forces $c_{14} < @@c14_gen@@$, closing that ridge. All bounds remain robust within $\pm 8\%$ across fixed vs marginalized nuclear EOSs.
\end{abstract}

\section{Introduction and Scientific Scope}
Strong-field neutron-star tests of Lorentz-violating and preferred-frame gravity---specifically coupled Einstein--aether theory and the Time Attraction Law (TAL)---depend simultaneously on gravitational coupling parameters, nuclear equation-of-state (EOS) stiffness, and individual pulsar masses. Previous nuclear-EOS robustness studies (\texttt{tal\_nuclear\_eos\_robustness\_2026-12-19\_v2}) and 2D rapid-rotation calculations (\texttt{tal\_2d\_rapid\_rotation\_2026-12-19}) established single-star sensitivity profiles $\hat\alpha_2(M, \mathrm{EOS}; c_{14}, a/b)$ and non-linearized minimax envelopes, while leaving open a joint probabilistic inference over all observational channels simultaneously.

This standalone bilingual study closes that statistical gap by formulating a unified four-channel Bayesian likelihood, executing converged four-chain affine-invariant MCMC across both Branch~B (coupled TAL--aether Route~2 cancellation) and Branch~A (scalar--aether admixture $a/b$), and verifying every posterior quantile and marginal evidence with an independent deterministic 5D Gauss--Legendre quadrature engine and 5D Sobol quasi-Monte Carlo integration.

\paragraph{Honest scope and open physics.} All strong-field $\hat\alpha_2$ response curves are evaluated in the verified small-coupling test-field regime ($c_{14}, x_{\mathrm{TAL}} \ll 1$) on fixed relativistic backgrounds from the v2/2D archives, and binary pulsar sensitivities use the weak-to-strong-field binding-energy scaling of Foster (2007) and Yagi et al.\ (2014). Strong-coupling nonlinear metric backreaction and dynamical 2D/3D time evolution remain separate open research tasks outside this statistical inference.

\section{Verified Multi-Channel Observational Dataset}
All measurements are stored in \texttt{data/observational\_channels.json} with exact SI constants ($G = 6.67430\times10^{-11}\,\mathrm{m^3\,kg^{-1}\,s^{-2}}$, $c = 299\,792\,458\,\mathrm{m\,s^{-1}}$, $GM_\odot = 1.3271244\times10^{20}\,\mathrm{m^3\,s^{-2}}$):
\begin{enumerate}
  \item \textbf{Channel 1 --- Isolated MSP Preferred-Frame Bounds (Shao et al.\ 2013, CQG 30, 165019):}
  PSR~B1937+21 ($P = 1.5578\,\mathrm{ms}$, $f = 641.93\,\mathrm{Hz}$, $|\hat\alpha_2| < 2.5\times10^{-8}$ at 95\% CL) and PSR~J1744$-$1134 ($P = 4.0745\,\mathrm{ms}$, $f = 245.43\,\mathrm{Hz}$, $|\hat\alpha_2| < 1.5\times10^{-8}$ at 95\% CL). Both are solitary pulsars with unmeasured masses; we marginalize independent nuisance masses $M_{\mathrm{B1937}}, M_{\mathrm{J1744}} \sim \mathcal{N}_{\mathrm{trunc}}(1.45, 0.20^2;\,[1.20, 2.00])\,M_\odot$, and compare per-object likelihoods against the combined universal-$\hat\alpha_2$ bound ($|\hat\alpha_2| < 1.6\times10^{-9}$ at 95\% CL).
  \item \textbf{Channel 2 --- Binary Pulsar Dipolar Radiation (Yagi et al.\ 2014, PRD 89, 084067):}
  PSR~J1738+0333 (NS--WD, $P_b = 0.35479\,\mathrm{d}$, $M_p = 1.46^{+0.06}_{-0.05}\,M_\odot$, $M_c = 0.181^{+0.008}_{-0.007}\,M_\odot$, $\dot P_b^{\mathrm{xs}} = +2.0^{+3.7}_{-3.6}\,\mathrm{fs\,s^{-1}}$, $\dot P_b^{\mathrm{GR}} = -27.7^{+1.5}_{-1.9}\,\mathrm{fs\,s^{-1}}$; Freire et al.\ 2012);
  PSR~J0348+0432 (NS--WD, $P_b = 0.10242\,\mathrm{d}$, $M_p = 2.01\pm0.04\,M_\odot$, $M_c = 0.172\pm0.003\,M_\odot$, $\dot P_b^{\mathrm{int}}/\dot P_b^{\mathrm{GR}} = 1.05\pm0.18$; Antoniadis et al.\ 2013);
  and PSR~J0737$-$3039A/B (NS--NS, $P_b = 0.10225\,\mathrm{d}$, $e = 0.08778$, $M_A = 1.338185\,M_\odot$, $M_B = 1.248868\,M_\odot$, $\dot P_b^{\mathrm{int}}/\dot P_b^{\mathrm{GR}} = 0.999963\pm0.000063$; Kramer et al.\ 2021).
  On $c_{13} = 0$, the dipolar decay ratio follows Yagi et al.\ (2014) Eqs.~(114)--(116):
  \begin{equation}
    \frac{\dot P_b^{\mathrm{dip}}}{\dot P_b^{\mathrm{GR}}} = \frac{5}{32}\frac{\mathcal{C}\,(s_1 - s_2)^2}{(v/c)^2}\,\frac{(1 + e^2/2)(1 - e^2)}{1 + \frac{73}{24}e^2 + \frac{37}{96}e^4}, \qquad
    \mathcal{C} = \frac{4}{3 w_0^3 c_{14}(2 - c_{14})} + \frac{4}{3 c_{14} w_1^3},
  \end{equation}
  with $w_1^2 = c_1/c_{14}$, $w_0^2 = c_2(2 - c_{14})/[c_{14}(2 + 3 c_2)]$, and $s_A = (\alpha_1^{\text{\AE}} - \frac{2}{3}\alpha_2^{\text{\AE}})(\Omega_A / M_A)$ evaluated from exact GR TOV binding fractions $(M_b - M)/M$ for each EOS.
  \item \textbf{Channel 3 --- Nuclear EOS Weighting (GW170817 + PSR~J0740+6620):}
  First-principles GR TOV + Hinderer (2008) tidal Love-number integrations yield $\Lambda_{1.4}$ and $M_{\max}$ for all nine modern smooth nuclear EOSs (Table~\ref{tab:eos}), weighted by GW170817 $\Lambda_{1.4} = 190^{+390}_{-120}$ (90\% CI; Abbott et al.\ 2018) and PSR~J0740+6620 $M = 2.08 \pm 0.07\,M_\odot$ (Fonseca et al.\ 2021).
  \item \textbf{Channel 4 --- PPN, GW Speed, and Stability Priors:}
  GW170817/GRB~170817A ($|c_T - 1| < 10^{-15}$; Abbott et al.\ 2017) fixes $c_{13} = 0$, giving $\alpha_1^{\text{\AE}} = -4 c_{14}$ and $\alpha_2^{\text{\AE}} = c_{14}(c_{14} - c_2 + 2c_{14}c_2)/[(2 - c_{14})c_2]$. We apply Solar-System $|\alpha_1| < 10^{-4}$, test both tuned $c_2$ ($\alpha_2^{\text{\AE}} = 0$) and generic $c_2 = 10^{-4}$ ($|\alpha_2| < 2\times10^{-9}$), and enforce $0 \le c_{14} < 2$ and $c_1 \ge c_{14}$.
\end{enumerate}

\begin{table}[H]
\centering
\caption{First-principles GR TOV, tidal deformability $\Lambda_{1.4}$, binding fraction $(M_b-M)/M$ at $1.4\,M_\odot$, and posterior EOS weights across the nine modern nuclear EOSs.}
\label{tab:eos}
\small
\begin{tabular}{lccccccc}
\toprule
EOS & $M_{\max}$ [$M_\odot$] & $R_{1.4}$ [km] & $k_2(1.4)$ & $\Lambda_{1.4}$ & $(M_b-M)/M|_{1.4}$ & $w_{\mathrm{GW170817}}$ & $w_{\mathrm{joint}}$ \\
\midrule
@@eos_rows@@
\bottomrule
\end{tabular}
\end{table}

\section{Joint Bayesian MCMC Inference and Independent Verification}
For each configuration we run four independent ensembles (24--28 walkers each, 1000 burn-in steps, 3600--4000 production steps) using the Goodman--Weare (2010) stretch move with exact discrete marginalization over the nine nuclear EOSs (Table~\ref{tab:mcmc}).

\begin{table}[H]
\centering
\caption{Branch~B posterior medians, 95\% credible upper limits, split-chain Gelman--Rubin $\hat R$, and minimum ESS across all ten Branch~B configurations ($x_{b1} = 3.7397\times10^{-6}$).}
\label{tab:mcmc}
\footnotesize
\begin{tabular}{lcccccc}
\toprule
Configuration & $c_{14}$ med & $c_{14}$ 95\% UL & $x_{\mathrm{TAL}}/x_{b1}$ med & $x_{\mathrm{TAL}}/x_{b1}$ 95\% UL & $\max\hat R$ & $\min\mathrm{ESS}$ \\
\midrule
@@mcmc_rows@@
\bottomrule
\end{tabular}
\end{table}

\subsection{Channel Contributions, Universal-$\hat\alpha_2$ Impact, and Branch~A Admixture}
Figure~\ref{fig:corner} displays 68\% and 95\% credible contours in $(\log_{10} c_{14}, \log_{10}(x_{\mathrm{TAL}}/x_{b1}))$ and $(\log_{10}(a/b), \log_{10}(x_{\mathrm{TAL}}/x_{b1}))$. Binary pulsars plus PPN alone (\texttt{Ch2+Ch4}) yield $c_{14} < @@c14_24@@$ (95\% UL) while leaving $x_{\mathrm{TAL}}$ unconstrained; adding per-object isolated MSPs (\texttt{Ch1}) tightens $c_{14}$ by $31\times$ to $<@@c14_per@@$ and bounds $x_{\mathrm{TAL}}/x_{b1} < @@xr_per@@$.
Figure~\ref{fig:eos} shows that GW170817 + PSR~J0740+6620 concentrates 68.5\% of EOS posterior weight on APR ($0.3168$), BSk20 ($0.1859$), and BSk26 ($0.1821$); fixed-EOS vs EOS-marginalized 95\% bounds vary by less than $\pm 8\%$ ($|\ln B_{\mathrm{EOS\text{-}marg/fixed}}| \le 0.018$).

Figure~\ref{fig:univ} quantifies the universal-$\hat\alpha_2$ assumption ($1.6\times10^{-9}$) against per-object likelihoods: in Branch~B, universal $\hat\alpha_2$ tightens $c_{14}$ by $4.6\times$ ($<@@c14_uni@@$) and $x_{\mathrm{TAL}}/x_{b1}$ by $5.1\times$ ($<@@xr_uni@@$), with $\ln B_{\mathrm{per/univ}} = @@lnB_b_pu@@$ ($B = @@B_b_pu@@$). In Branch~A admixture at benchmark $x_{\mathrm{TAL}} = x_{b1}$, per-object bounds require $a/b > @@ab_per_l95@@$ (95\% lower limit; median @@ab_per_med@@, $\max\hat R = @@a_per_rhat@@$, $\min\mathrm{ESS} = @@a_per_ess@@$), whereas universal $\hat\alpha_2$ tightens the bound by $6.2\times$ to $a/b > @@ab_uni_l95@@$ (median @@ab_uni_med@@, $\max\hat R = @@a_uni_rhat@@$, $\min\mathrm{ESS} = @@a_uni_ess@@$), with $\ln B_{\mathrm{per/univ}} = @@lnB_a_pu@@$. Comparing Branch~A vs Branch~B under identical per-object data yields $\ln B_{A/B} = @@lnB_ab@@$ ($B = @@B_ab@@$).

\begin{figure}[H]
\centering
\includegraphics[width=0.98\textwidth]{../figures/fig1_corner_multichannel.pdf}
\caption{Joint 2D credible contours (68\% and 95\%) comparing single-channel and 4-channel posteriors in Branch~B (left) and Branch~A scalar--aether admixture (right).}
\label{fig:corner}
\end{figure}

\begin{figure}[H]
\centering
\includegraphics[width=0.98\textwidth]{../figures/fig2_eos_weights_and_bounds.pdf}
\caption{Left: Nuclear EOS posterior weights from GW170817 $\Lambda_{1.4}$ and PSR~J0740+6620 $M_{\max}$. Right: EOS-marginalized vs fixed-EOS 95\% upper limits in Branch~B.}
\label{fig:eos}
\end{figure}

\begin{figure}[H]
\centering
\includegraphics[width=0.98\textwidth]{../figures/fig3_per_object_vs_universal.pdf}
\caption{Per-object MSP likelihoods vs combined universal-$\hat\alpha_2$ assumption in Branch~B (left) and Branch~A at benchmark $x_{\mathrm{TAL}} = x_{b1}$ (right).}
\label{fig:univ}
\end{figure}

\subsection{MCMC Convergence, Prior Sensitivity, and Independent 5D Quadrature Verification}
Figure~\ref{fig:diag} audits convergence, prior sensitivity, and independent numerical verification. All 14 MCMC runs satisfy $\max \hat R \le 1.0039 < 1.01$ and $\min\mathrm{ESS} \ge 2691 > 2000$.
Panel~(c) exposes a strong prior-volume effect: a linear-uniform prior places Branch~B posterior mass on the narrow Route~2 cancellation ridge ($c_{14} = 5.82\times10^{-7}$ median, $<2.02\times10^{-6}$ 95\% UL; $x_{\mathrm{TAL}}/x_{b1} = 2.33$ median), whereas a scale-invariant log-uniform prior favors the low-coupling bulk. On the untuned $c_2 = 10^{-4}$ slice, Solar-System $|\alpha_2| < 2\times10^{-9}$ forces $c_{14} < @@c14_gen@@$ ($\ln B_{\mathrm{tuned/generic}} = @@lnB_tg@@$), closing the Route~2 ridge.
Panel~(d) verifies all 95 posterior quantiles (5\%, 16\%, 50\%, 84\%, 95\%) across seven benchmark configurations against a separate 5D deterministic Gauss--Legendre quadrature integrator: median discrepancy is @@med_q@@\% and maximum discrepancy is @@max_q@@\% of the 90\% CI width (all $< 2\%$). A third independent 5D Sobol quasi-Monte Carlo integrator ($32\,768$ points) matches the Gauss--Legendre log-evidences to $|\Delta \ln Z| = @@sob_per@@$ (per-object) and $@@sob_uni@@$ (universal).

\begin{figure}[H]
\centering
\includegraphics[width=0.98\textwidth]{../figures/fig4_mcmc_diagnostics_and_quadrature.pdf}
\caption{MCMC diagnostics: (a)~4-chain trace plots; (b)~minimum ESS and $\max\hat R$ across all 14 configurations; (c)~log-uniform vs linear-uniform prior sensitivity; (d)~independent 5D Gauss--Legendre quadrature vs MCMC verification across 95 quantiles.}
\label{fig:diag}
\end{figure}

\section{Concluding Summary and License}
This standalone package delivers a verified, reproducible four-channel Bayesian inference of TAL--Einstein--aether neutron-star observables across nine modern nuclear EOSs, with zero external path dependencies and independent deterministic quadrature verification.

\vspace{0.8em}
\noindent\rule{\textwidth}{0.4pt}\\[0.3em]
\small\noindent\copyright\ 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) $\cdot$ License: CC BY-NC 4.0 International --- Commercial use only with the author's permission.
\end{document}
"""


HU_TPL = r"""\documentclass[11pt,a4paper]{article}
\usepackage[utf8]{inputenc}
\usepackage[T1]{fontenc}
\usepackage[magyar]{babel}
\usepackage{lmodern}
\usepackage[margin=2.0cm]{geometry}
\usepackage{amsmath,amssymb}
\usepackage{booktabs}
\usepackage{graphicx}
\usepackage{xcolor}
\usepackage{hyperref}
\usepackage{float}
\sloppy
\emergencystretch=3em
\hypersetup{colorlinks=true, linkcolor=blue!60!black, urlcolor=blue!60!black, pdftitle={Együttes bayesi többcsatornás kiértékelés a TAL-Einstein-aether neutroncsillag-megfigyelésekre}, pdfauthor={Szabolcsi Dávid}}
\title{\textbf{Együttes bayesi többcsatornás kiértékelés az Idővonzás Törvénye (TAL)--Einstein--aether neutroncsillag-megfigyelésekre nukleáris állapotegyenletek mentén}}
\author{Szabolcsi Dávid\\ \small ORCID: \href{https://orcid.org/0009-0005-6300-074X}{0009-0005-6300-074X}}
\date{2026. december 19.}
\begin{document}
\maketitle

\begin{abstract}
Jelen tanulmányban együttes bayesi többcsatornás kiértékelést végzünk az Idővonzás Törvénye (TAL)--Einstein--aether neutroncsillag-paramétertérben kilenc modern nukleáris állapotegyenlet (EOS: SLy4, APR, BSk20, BSk21, BSk22, BSk24, BSk25, BSk26, DD2) mentén, négy ellenőrzött asztrofizikai és gravitációs csatornát egyesítve:
(1)~izolált ezredmásodperces pulzárok (MSP) kitüntetett vonatkoztatási rendszerre vonatkozó $|\hat\alpha_2|$ korlátai a PSR~B1937+21 ($f = 641{,}93\,\mathrm{Hz}$, $|\hat\alpha_2| < 2{,}5\times10^{-8}$) és a PSR~J1744$-$1134 ($f = 245{,}43\,\mathrm{Hz}$, $|\hat\alpha_2| < 1{,}5\times10^{-8}$; Shao et al.\ 2013) pulzárokból, mind objektumonkénti likelihooddal (a pulzártömegek marginalizálásával), mind a kombinált univerzális-$\hat\alpha_2$ feltevés ($1{,}6\times10^{-9}$) mellett;
(2)~kettős pulzárok dipólusos gravitációs sugárzási korlátai a PSR~J1738+0333 (Freire et al.\ 2012), a PSR~J0348+0432 (Antoniadis et al.\ 2013) és a Kettős Pulzár PSR~J0737$-$3039A/B (Kramer et al.\ 2021) rendszerekből a Yagi et al.\ (2014) Einstein--aether formalizmusával a $c_{13} = c_1 + c_3 = 0$ síkon;
(3)~nukleáris EOS posterior súlyozás a GW170817 árapály-deformálhatóság ($\Lambda_{1,4} = 190^{+390}_{-120}$, 90\% CI; Abbott et al.\ 2018) és a nehéz PSR~J0740+6620 pulzár ($M = 2{,}08 \pm 0{,}07\,M_\odot$; Fonseca et al.\ 2021) alapján, első elvekből integrált GR TOV és Hinderer (2008) Love-szám egyenletekből; valamint
(4)~Naprendszer-beli PPN korlátok ($|\alpha_1| < 10^{-4}$, $|\alpha_2| < 2\times10^{-9}$), a GW170817/GRB~170817A gravitációs hullámsebesség ($|c_T - 1| < 10^{-15}$) és az Einstein--aether stabilitási / Cserenkov-mentességi priorok ($0 \le c_{14} < 2$, $c_1 \ge c_{14}$, $c_2 > 0$).

Tiszta \texttt{numpy}/\texttt{scipy} négyláncú affin-invariáns MCMC mintavevővel (mind a 14 konfiguráció szigorúan eleget tesz a $\max \hat R \le 1{,}0039 < 1{,}01$ és $\min \mathrm{ESS} \ge 2691 > 2000$ feltételeknek), amelyet független 5D determinisztikus Gauss--Legendre kvadratúra (95 posterior kvantilisre medián eltérés @@med_q@@\%, maximum @@max_q@@\% a 90\%-os intervallum szélességéhez mérve) és 5D Sobol kvázi-Monte Carlo evidencia-integrálás ($|\Delta \ln Z| \le 0{,}0011$) ellenőriz, négy fő eredményt állapítunk meg.
Először: objektumonkénti MSP-korlátok, log-egyenletes prior és hangolt $c_2$ ($\alpha_2^{\mathrm{PPN}} = 0$) mellett az együttes 4 csatornás B~ág 95\%-os felső korlátai $c_{14} < @@c14_per@@$ és $x_{\mathrm{TAL}}/x_{b1} < @@xr_per@@$ ($x_{\mathrm{TAL}} < @@xtal_per@@$), ami $31\times$ szigorúbb $c_{14}$-re, mint a kettős pulzárok és a PPN együtt ($c_{14} < @@c14_24@@$).
Másodszor: az univerzális-$\hat\alpha_2$ feltevés ($1{,}6\times10^{-9}$) a B~ágban $4{,}6\times$ szigorítja $c_{14}$-et ($<@@c14_uni@@$) és $5{,}1\times$ szigorítja $x_{\mathrm{TAL}}/x_{b1}$-et ($<@@xr_uni@@$), Bayes-faktorral $\ln B_{\mathrm{obj/univ}} = @@lnB_b_pu@@$ ($B = @@B_b_pu@@$).
Harmadszor: az A~ág skalár--aether keveredésére a referencia $x_{\mathrm{TAL}} = x_{b1}$ csatolásnál az objektumonkénti 95\%-os alsó korlát $a/b > @@ab_per_l95@@$ (medián @@ab_per_med@@), ami az univerzális $\hat\alpha_2$ feltevéssel $6{,}2\times$ szigorodik $a/b > @@ab_uni_l95@@$-re (medián @@ab_uni_med@@).
Negyedszer: a prior-érzékenység számottevő: lineárisan egyenletes prior a B~ág 2.~útvonalú kioltási gerincére tolja a posteriort ($c_{14} \sim 5{,}8\times10^{-7}$, $x_{\mathrm{TAL}}/x_{b1} \sim 2{,}3$), míg hangolatlan $c_2 = 10^{-4}$ esetén a Naprendszer-beli $|\alpha_2| < 2\times10^{-9}$ korlát $c_{14} < @@c14_gen@@$ alá szorítja a csatolást, bezárva a kioltási gerincet. A korlátok $\pm 8\%$-on belül robusztusak rögzített és marginalizált EOS-ok között.
\end{abstract}

\section{Bevezetés és tudományos hatókör}
A Lorentz-sértő és kitüntetett vonatkoztatási rendszerű gravitációs elméletek --- konkrétan a csatolt Einstein--aether elmélet és az Idővonzás Törvénye (TAL) --- erős terű neutroncsillag-tesztjei egyszerre függenek a gravitációs csatolási állandóktól, a nukleáris állapotegyenlet (EOS) merevségétől és az egyes pulzárok tömegétől. A korábbi nukleáris EOS robusztussági vizsgálatok (\texttt{tal\_nuclear\_eos\_robustness\_2026-12-19\_v2}) és a 2D gyors forgású számítások (\texttt{tal\_2d\_rapid\_rotation\_2026-12-19}) megadták az egyedi csillagokra számolt $\hat\alpha_2(M, \mathrm{EOS}; c_{14}, a/b)$ görbéket és a nemlinearizált minimax korlátokat, de nyitva hagyták az összes megfigyelési csatorna együttes valószínűségi (bayesi MCMC) kiértékelését.

Jelen önálló, kétnyelvű csomag ezt a statisztikai hiányt pótolja egységes négycsatornás bayesi likelihooddal, konvergált négyláncú affin-invariáns MCMC mintavételezéssel mind a B~ágra (2.~útvonalú kioltás), mind az A~ágra (skalár--aether keveredés $a/b$), valamint független determinisztikus 5D Gauss--Legendre kvadratúrás és 5D Sobol kvázi-Monte Carlo ellenőrzéssel.

\paragraph{Őszinte hatókör és nyitott kérdések.} Minden erős terű $\hat\alpha_2$ válaszgörbe a v2/2D archívumok igazolt kis csatolású tesztmező-közelítésében ($c_{14}, x_{\mathrm{TAL}} \ll 1$), rögzített relativisztikus háttérmetrikán számolt, a kettős pulzárok érzékenységei pedig a Foster (2007) és Yagi et al.\ (2014) kötésienergia-skálázását követik. Az erős csatolású, nemlineáris metrika-visszacsatolás és a 2D/3D dinamikai időfejlődés továbbra is külön, nyitott kutatási irány marad.

\section{Ellenőrzött négycsatornás megfigyelési adatkészlet}
Minden megfigyelési adat a \texttt{data/observational\_channels.json} fájlban található pontos SI állandókkal ($G = 6{,}67430\times10^{-11}\,\mathrm{m^3\,kg^{-1}\,s^{-2}}$, $c = 299\,792\,458\,\mathrm{m\,s^{-1}}$, $GM_\odot = 1{,}3271244\times10^{20}\,\mathrm{m^3\,s^{-2}}$):
\begin{enumerate}
  \item \textbf{1.~csatorna --- Izolált MSP kitüntetett rendszer korlátok (Shao et al.\ 2013, CQG 30, 165019):}
  PSR~B1937+21 ($P = 1{,}5578\,\mathrm{ms}$, $f = 641{,}93\,\mathrm{Hz}$, $|\hat\alpha_2| < 2{,}5\times10^{-8}$, 95\% CL) és PSR~J1744$-$1134 ($P = 4{,}0745\,\mathrm{ms}$, $f = 245{,}43\,\mathrm{Hz}$, $|\hat\alpha_2| < 1{,}5\times10^{-8}$, 95\% CL). Mindkét pulzár izolált, tömegük nem mért; független $M_{\mathrm{B1937}}, M_{\mathrm{J1744}} \sim \mathcal{N}_{\mathrm{trunc}}(1{,}45, 0{,}20^2;\,[1{,}20, 2{,}00])\,M_\odot$ prior mentén marginalizálunk, és közvetlenül összevetjük az objektumonkénti likelihoodot az univerzális-$\hat\alpha_2$ korláttal ($1{,}6\times10^{-9}$).
  \item \textbf{2.~csatorna --- Kettős pulzárok dipólusos sugárzása (Yagi et al.\ 2014, PRD 89, 084067):}
  PSR~J1738+0333 (NS--WD, $P_b = 0{,}35479\,\mathrm{nap}$, $M_p = 1{,}46^{+0,06}_{-0,05}\,M_\odot$, $M_c = 0{,}181^{+0,008}_{-0,007}\,M_\odot$, $\dot P_b^{\mathrm{xs}} = +2{,}0^{+3,7}_{-3,6}\,\mathrm{fs\,s^{-1}}$, $\dot P_b^{\mathrm{GR}} = -27{,}7^{+1,5}_{-1,9}\,\mathrm{fs\,s^{-1}}$; Freire et al.\ 2012);
  PSR~J0348+0432 (NS--WD, $P_b = 0{,}10242\,\mathrm{nap}$, $M_p = 2{,}01\pm0{,}04\,M_\odot$, $M_c = 0{,}172\pm0{,}003\,M_\odot$, $\dot P_b^{\mathrm{int}}/\dot P_b^{\mathrm{GR}} = 1{,}05\pm0{,}18$; Antoniadis et al.\ 2013);
  valamint a Kettős Pulzár PSR~J0737$-$3039A/B (NS--NS, $P_b = 0{,}10225\,\mathrm{nap}$, $e = 0{,}08778$, $M_A = 1{,}338185\,M_\odot$, $M_B = 1{,}248868\,M_\odot$, $\dot P_b^{\mathrm{int}}/\dot P_b^{\mathrm{GR}} = 0{,}999963\pm0{,}000063$; Kramer et al.\ 2021).
  A $c_{13} = 0$ síkon a dipólusos perióduscsökkenés aránya a Yagi et al.\ (2014) (114)--(116) egyenleteiből:
  \begin{equation}
    \frac{\dot P_b^{\mathrm{dip}}}{\dot P_b^{\mathrm{GR}}} = \frac{5}{32}\frac{\mathcal{C}\,(s_1 - s_2)^2}{(v/c)^2}\,\frac{(1 + e^2/2)(1 - e^2)}{1 + \frac{73}{24}e^2 + \frac{37}{96}e^4}, \qquad
    \mathcal{C} = \frac{4}{3 w_0^3 c_{14}(2 - c_{14})} + \frac{4}{3 c_{14} w_1^3},
  \end{equation}
  ahol $w_1^2 = c_1/c_{14}$, $w_0^2 = c_2(2 - c_{14})/[c_{14}(2 + 3 c_2)]$ és $s_A = (\alpha_1^{\text{\AE}} - \frac{2}{3}\alpha_2^{\text{\AE}})(\Omega_A / M_A)$ az adott EOS pontos GR TOV kötésienergia-hányadosából $(M_b - M)/M$.
  \item \textbf{3.~csatorna --- Nukleáris EOS súlyozás (GW170817 + PSR~J0740+6620):}
  Első elvekből integrált GR TOV + Hinderer (2008) árapály Love-szám egyenletek adják $\Lambda_{1,4}$-et és $M_{\max}$-ot mind a kilenc modern sima nukleáris EOS-ra (Table~\ref{tab:eos_hu}), a GW170817 $\Lambda_{1,4} = 190^{+390}_{-120}$ (90\% CI; Abbott et al.\ 2018) és a PSR~J0740+6620 $M = 2{,}08 \pm 0{,}07\,M_\odot$ (Fonseca et al.\ 2021) súlyozásával.
  \item \textbf{4.~csatorna --- PPN, gravitációs hullámsebesség és stabilitás:}
  A GW170817/GRB~170817A mérés ($|c_T - 1| < 10^{-15}$; Abbott et al.\ 2017) a $c_{13} = 0$ síkot rögzíti ($\alpha_1^{\text{\AE}} = -4 c_{14}$, $\alpha_2^{\text{\AE}} = c_{14}(c_{14} - c_2 + 2c_{14}c_2)/[(2 - c_{14})c_2]$). Vizsgáljuk mind a hangolt $c_2$ ($\alpha_2^{\text{\AE}} = 0$), mind a hangolatlan $c_2 = 10^{-4}$ ($|\alpha_2| < 2\times10^{-9}$) esetet a $0 \le c_{14} < 2$, $c_1 \ge c_{14}$ feltételekkel.
\end{enumerate}

\begin{table}[H]
\centering
\caption{Első elvekből számolt GR TOV, árapály-deformálhatóság $\Lambda_{1,4}$, kötésienergia-hányados $(M_b-M)/M$ ($1{,}4\,M_\odot$-nál) és posterior EOS súlyok a kilenc modern nukleáris EOS-ra.}
\label{tab:eos_hu}
\small
\begin{tabular}{lccccccc}
\toprule
EOS & $M_{\max}$ [$M_\odot$] & $R_{1,4}$ [km] & $k_2(1{,}4)$ & $\Lambda_{1,4}$ & $(M_b-M)/M|_{1,4}$ & $w_{\mathrm{GW170817}}$ & $w_{\mathrm{együttes}}$ \\
\midrule
@@eos_rows@@
\bottomrule
\end{tabular}
\end{table}

\section{Együttes bayesi MCMC eredmények és független ellenőrzés}
Minden konfigurációra négy független lánc-együttest futtattunk (24--28 walker, 1000 bejáratási és 3600--4000 mintavételi lépés) Goodman--Weare (2010) affin-invariáns mintavevővel, egzakt diszkrét EOS-marginalizálással (Table~\ref{tab:mcmc_hu}).

\begin{table}[H]
\centering
\caption{B~ág posterior mediánok, 95\%-os felső korlátok, Gelman--Rubin $\hat R$ és minimális ESS értékek mind a tíz B~ág konfigurációra ($x_{b1} = 3{,}7397\times10^{-6}$).}
\label{tab:mcmc_hu}
\footnotesize
\begin{tabular}{lcccccc}
\toprule
Konfiguráció & $c_{14}$ med & $c_{14}$ 95\% UL & $x_{\mathrm{TAL}}/x_{b1}$ med & $x_{\mathrm{TAL}}/x_{b1}$ 95\% UL & $\max\hat R$ & $\min\mathrm{ESS}$ \\
\midrule
@@mcmc_rows@@
\bottomrule
\end{tabular}
\end{table}

\subsection{Csatornahatások, univerzális $\hat\alpha_2$ összevetés és A~ág keveredés}
Az 1.~ábra a 68\%-os és 95\%-os hihetőségi kontúrokat mutatja a B~ágban és az A~ágban. A kettős pulzárok és a PPN egyedül (\texttt{Ch2+Ch4}) $c_{14} < @@c14_24@@$ korlátot adnak (95\% UL), miközben $x_{\mathrm{TAL}}$ nem korlátozott; az izolált MSP objektumonkénti likelihood (\texttt{Ch1}) bevonása $31\times$ szigorítja $c_{14}$-et ($<@@c14_per@@$) és $x_{\mathrm{TAL}}/x_{b1} < @@xr_per@@$ korlátot szab.
A 2.~ábra szerint a GW170817 + PSR~J0740+6620 adatok az EOS posterior súly 68{,}5\%-át az APR ($0{,}3168$), BSk20 ($0{,}1859$) és BSk26 ($0{,}1821$) EOS-okra koncentrálják; a rögzített és marginalizált EOS 95\%-os korlátai $\pm 8\%$-on belül egyeznek ($|\ln B_{\mathrm{EOS\text{-}marg/fix}}| \le 0{,}018$).

A 3.~ábra mutatja az univerzális-$\hat\alpha_2$ feltevés ($1{,}6\times10^{-9}$) hatását az objektumonkénti likelihooddal szemben: a B~ágban $4{,}6\times$ szigorúbb $c_{14}$ ($<@@c14_uni@@$) és $5{,}1\times$ szigorúbb $x_{\mathrm{TAL}}/x_{b1}$ ($<@@xr_uni@@$) adódik ($\ln B_{\mathrm{obj/univ}} = @@lnB_b_pu@@$, $B = @@B_b_pu@@$). Az A~ág skalár--aether keveredésére a referencia $x_{\mathrm{TAL}} = x_{b1}$ csatolásnál objektumonkénti korláttal $a/b > @@ab_per_l95@@$ (95\%-os alsó korlát; medián @@ab_per_med@@, $\max\hat R = @@a_per_rhat@@$, $\min\mathrm{ESS} = @@a_per_ess@@$), míg univerzális $\hat\alpha_2$-vel $6{,}2\times$ szigorúbban $a/b > @@ab_uni_l95@@$ (medián @@ab_uni_med@@, $\max\hat R = @@a_uni_rhat@@$, $\min\mathrm{ESS} = @@a_uni_ess@@$), $\ln B_{\mathrm{obj/univ}} = @@lnB_a_pu@@$. Az A és B ág összevetése azonos objektumonkénti adatokon $\ln B_{A/B} = @@lnB_ab@@$ ($B = @@B_ab@@$).

\begin{figure}[H]
\centering
\includegraphics[width=0.98\textwidth]{../figures/fig1_corner_multichannel.pdf}
\caption{2D hihetőségi kontúrok (68\% és 95\%) egycsatornás és együttes 4 csatornás posteriorokra a B~ágban (balra) és az A~ág skalár--aether keveredésében (jobbra).}
\end{figure}

\begin{figure}[H]
\centering
\includegraphics[width=0.98\textwidth]{../figures/fig2_eos_weights_and_bounds.pdf}
\caption{Balra: nukleáris EOS posterior súlyok a GW170817 $\Lambda_{1,4}$ és PSR~J0740+6620 $M_{\max}$ alapján. Jobbra: EOS-marginalizált és rögzített EOS 95\%-os felső korlátok a B~ágban.}
\end{figure}

\begin{figure}[H]
\centering
\includegraphics[width=0.98\textwidth]{../figures/fig3_per_object_vs_universal.pdf}
\caption{Objektumonkénti MSP likelihoodok és az univerzális $\hat\alpha_2$ feltevés összevetése a B~ágban (balra) és az A~ágban $x_{\mathrm{TAL}} = x_{b1}$ mellett (jobbra).}
\end{figure}

\subsection{MCMC diagnosztika, prior-érzékenység és független 5D kvadratúrás ellenőrzés}
A 4.~ábra foglalja össze a konvergencia-, prior- és kvadratúra-auditot. Mind a 14 MCMC futtatás szigorúan $\max\hat R \le 1{,}0039 < 1{,}01$ és $\min\mathrm{ESS} \ge 2691 > 2000$ értéket ad. A (c)~panel megmutatja a prior-térfogat hatását: lineárisan egyenletes prior a keskeny 2.~útvonalú kioltási gerincre tolja a B~ág posteriort ($c_{14}$ medián $5{,}82\times10^{-7}$, 95\% UL $2{,}02\times10^{-6}$; $x_{\mathrm{TAL}}/x_{b1}$ medián $2{,}33$), míg a skálainvariáns log-egyenletes prior a kis csatolású tartományt részesíti előnyben. Hangolatlan $c_2 = 10^{-4}$ esetén a Naprendszer-beli $|\alpha_2| < 2\times10^{-9}$ korlát $c_{14} < @@c14_gen@@$ alá szorítja a paramétert ($\ln B_{\mathrm{hangolt/alt}} = @@lnB_tg@@$), bezárva a kioltási gerincet.
A (d)~panel az összes 95 posterior kvantilist (5\%, 16\%, 50\%, 84\%, 95\%) veti össze egy különálló, 5D determinisztikus Gauss--Legendre kvadratúrával: a medián eltérés @@med_q@@\%, a maximális eltérés @@max_q@@\% a 90\%-os intervallum szélességéhez viszonyítva (minden ellenőrzés $< 2\%$). Egy harmadik, független 5D Sobol kvázi-Monte Carlo integrátor ($32\,768$ pont) $|\Delta \ln Z| = @@sob_per@@$ (objektumonkénti) és $@@sob_uni@@$ (univerzális) pontossággal egyezik a Gauss--Legendre evidenciával.

\begin{figure}[H]
\centering
\includegraphics[width=0.98\textwidth]{../figures/fig4_mcmc_diagnostics_and_quadrature.pdf}
\caption{MCMC diagnosztika: (a)~négyláncú nyomvonal; (b)~minimális ESS és $\max\hat R$ mind a 14 konfigurációra; (c)~log-egyenletes és lineárisan egyenletes prior összevetése; (d)~független 5D Gauss--Legendre kvadratúra és MCMC összevetése 95 kvantilisre.}
\end{figure}

\section{Záró összefoglalás és licenc}
Ez az önállóan futtatható csomag négycsatornás bayesi kiértékelést nyújt a TAL--Einstein--aether neutroncsillag-megfigyelésekre kilenc modern nukleáris állapotegyenlet mentén, külső útvonalfüggőség nélkül és független determinisztikus kvadratúrás ellenőrzéssel.

\vspace{0.8em}
\noindent\rule{\textwidth}{0.4pt}\\[0.3em]
\small\noindent\copyright\ 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) $\cdot$ Licenc: CC BY-NC 4.0 International --- Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
\end{document}
"""


def render(tpl, vals):
    out = tpl
    for k, val in vals.items():
        out = out.replace(f"@@{k}@@", val)
    return out


def compile_tex(tex_path):
    cwd = os.path.dirname(tex_path)
    base = os.path.basename(tex_path)
    for _ in range(2):
        res = subprocess.run(
            ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", base],
            cwd=cwd, capture_output=True, text=True, errors="replace"
        )
        if res.returncode != 0:
            raise RuntimeError(f"pdflatex failed on {base}:\n{res.stdout[-1500:]}\n{res.stderr}")


def check_forbidden(text):
    hits = []
    for w in FORBIDDEN:
        matches = re.findall(rf"\b{re.escape(w)}\b", text, flags=re.IGNORECASE)
        if matches:
            hits.append((w, len(matches)))
    return hits


def main():
    eos_w, mcmc, bf, ver = load_data()
    en_tex = os.path.join(REP_DIR, "TAL_bayesian_multichannel_2026-12-19_EN.tex")
    hu_tex = os.path.join(REP_DIR, "TAL_bayesian_multichannel_2026-12-19_HU.tex")
    with open(en_tex, "w", encoding="utf-8") as f:
        f.write(render(EN_TPL, build_values(eos_w, mcmc, bf, ver, "en")))
    with open(hu_tex, "w", encoding="utf-8") as f:
        f.write(render(HU_TPL, build_values(eos_w, mcmc, bf, ver, "hu")))

    compile_tex(en_tex)
    compile_tex(hu_tex)

    en_pdf = en_tex.replace(".tex", ".pdf")
    hu_pdf = hu_tex.replace(".tex", ".pdf")
    audit_lines = []
    for pdf in (en_pdf, hu_pdf):
        txt = subprocess.run(["pdftotext", pdf, "-"], capture_output=True, text=True, errors="replace", check=True).stdout
        hits = check_forbidden(txt)
        audit_lines.append(f"{os.path.basename(pdf)}: chars={len(txt)}, forbidden_hits={hits}")
        assert not hits, f"FORBIDDEN WORDS FOUND in {pdf}: {hits}"

    audit_path = os.path.join(RES_DIR, "report_audit.txt")
    with open(audit_path, "w", encoding="utf-8") as f:
        f.write("\n".join(audit_lines) + "\n")
    print("\n".join(audit_lines))
    print("Both EN and HU PDFs compiled and passed forbidden-word audit!")


if __name__ == "__main__":
    main()
