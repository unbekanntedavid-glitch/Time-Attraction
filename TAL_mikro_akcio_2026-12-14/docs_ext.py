#!/usr/bin/env python3
# Extension texts for build_docs.py: radiative beta, strong-field preferred-frame parameters with aether sensitivities,
# the free parameters lambda and alpha_Y, and detectability. Every number is read from ext_numbers.json and the CSV files
# written by micro_action_ext.py (called from micro_action.py).
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
import csv, json, os
HERE = os.path.dirname(os.path.abspath(__file__))

LBL_ADD = {
 "EN": {"a1hat": r"$\hat\alpha_1$ J1738, TAL $+$ aether, NS sensitivities", "a1hat_j1909": r"$\hat\alpha_1$ J1909, TAL $+$ aether, NS sensitivities",
        "a2hat": r"$\hat\alpha_2$ strong field (needs $\sigma'$)", "a2weak": r"weak-field $\alpha_2$ (relation for $c_2$)",
        "lambda": r"Yukawa range $\lambda$ [m], free parameter", "alphaY": r"$\alpha_Y$, free parameter (maximum)",
        "radiative_matter": r"$\beta$ from matter loops ($\tilde g$ regulator)", "radiative_mixed": r"$\beta$ from graviton loops, cutoff $\bar M_{\rm Pl}$",
        "theta_gen": r"generated $|\theta_1|$ (upper estimate)"},
 "HU": {"a1hat": r"$\hat\alpha_1$ J1738, TAL $+$ éter, NS-érzékenységek", "a1hat_j1909": r"$\hat\alpha_1$ J1909, TAL $+$ éter, NS-érzékenységek",
        "a2hat": r"$\hat\alpha_2$ erős tér ($\sigma'$ kell hozzá)", "a2weak": r"gyenge tér $\alpha_2$ ($c_2$-reláció)",
        "lambda": r"Yukawa-hatótáv $\lambda$ [m], szabad paraméter", "alphaY": r"$\alpha_Y$, szabad paraméter (maximum)",
        "radiative_matter": r"$\beta$ anyaghurkokból ($\tilde g$-regularizálás)", "radiative_mixed": r"$\beta$ gravitonhurkokból, levágás $\bar M_{\rm Pl}$",
        "theta_gen": r"keltett $|\theta_1|$ (felső becslés)"}}
ST_ADD = {"EN": {"parameter": "parameter"}, "HU": {"parameter": "paraméter"}}

def load():
    X = json.load(open(os.path.join(HERE, "ext_numbers.json"), encoding="utf-8"))
    rad = list(csv.DictReader(open(os.path.join(HERE, "radiative_beta.csv"), encoding="utf-8")))
    a1 = list(csv.DictReader(open(os.path.join(HERE, "alpha1hat_strong.csv"), encoding="utf-8")))
    return X, rad, a1

def V_ext(hu, N, sci, fx):
    S = lambda x, nd=3: sci(x, nd, hu); F = lambda x, nd=2: fx(x, nd, hu)
    X, rad, a1 = load(); v = {}
    R = X["radiative"]; SF = X["strong_field"]; P = X["parameters"]; D = X["detectability"]; DR = {r["key"]: r for r in D["rows"]}
    v["NXASS"] = str(X["symbolic"]["n_assertions"])
    v["KCUT"] = F(R["kappa_cut"]); v["KMIX"] = F(R["kappa_mix"]); v["SNCQ"] = F(R["sum_NcQ2"], 0)
    v["BCSM"] = S(R["beta_cut_SM"]); v["BCF"] = S(R["beta_cut_fermions"]); v["CUTR"] = F(R["cut_over_microscope"], 0)
    v["BGMPL"] = S(R["beta_graviton_MPl"]); v["GMR"] = F(R["graviton_MPl_over_microscope"], 0); v["LMAXG"] = S(R["Lambda_max_graviton_GeV"], 2)
    v["LMAXGP"] = S(R["Lambda_max_graviton_proj_GeV"], 2); v["LMAXPHI"] = S(R["Lambda_max_phi_GeV_bench"], 2); v["BDR"] = S(R["beta_dimreg"], 1)
    v["BCURV"] = S(R["beta_curvature_earth"], 1); v["TUNE"] = S(R["tuning_needed_MPl"], 1); v["TH1CP"] = S(R["theta1_upper_CP"], 2)
    v["MPLR"] = S(R["MPl_reduced_GeV"], 4); v["BPROJ"] = S(R["beta_proj_eta1e-17"], 2)
    gut = [r for r in rad if r["cutoff"] == "GUT" and abs(float(r["alphaY"]) - N["anchors"]["alphaY_bench"]) < 1e-12][0]
    v["BGUT"] = S(float(gut["beta_mixed_total"]), 2)
    cut = {"TeV": "1\\,TeV", "GUT": "$2\\times10^{16}$\\,GeV", "MPl": "$\\bar M_{\\rm Pl}$"}
    v["RADROWS"] = "\n".join("%s & %s & %s & %s & %s & %s \\\\" % (S(float(r["alphaY"]), 4), cut[r["cutoff"]], S(float(r["beta_phi_1loop"]), 2), S(float(r["beta_graviton"]), 2),
                             S(float(r["beta_aether_at_phi_lab"]), 2), S(float(r["over_microscope"]), 2)) for r in rad)
    J = SF["J1738_SLy"]; K = SF["J1909_SLy"]
    v["SIG"] = S(J["sigma_ns"]); v["SIGA"] = S(J["sigma_ns_alt"]); v["SIG14"] = S(SF["sigma_ns_1p4_SLy"])
    v["A1AE"] = S(J["alpha1hat_aether"]); v["A1AEA"] = S(J["alpha1hat_aether_alt"]); v["A1TOT"] = S(J["alpha1hat_total"]); v["A1TAL"] = S(J["alpha1hat_TAL"])
    v["A1RLO"] = S(SF["total_range"]["J1738+0333"][0]); v["A1RHI"] = S(SF["total_range"]["J1738+0333"][1])
    v["A1J19"] = S(K["alpha1hat_total"]); v["A1J19LO"] = S(SF["total_range"]["J1909-3744"][0]); v["A1J19HI"] = S(SF["total_range"]["J1909-3744"][1])
    v["DSP"] = S(J["dalpha1hat_dsigmaprime"], 2); v["SPT"] = S(SF["sigmaprime_tolerance_min"], 2); v["SPR"] = F(SF["sigma_over_sigmaprime_tol"], 0)
    v["A2E"] = S(SF["alpha2hat_E_part"], 2); v["A2SPC"] = F(SF["alpha2hat_sigmaprime_coefficient"], 4); v["A2SPM"] = S(SF["alpha2hat_sigmaprime_max"], 2)
    v["A2SPMR"] = S(SF["alpha2hat_sigmaprime_max_over_sigma"], 2); v["CAP"] = S(SF["alphaY_cap_J1909_with_aether"]); v["CAPT"] = S(SF["alphaY_cap_J1909_TAL_only"])
    v["CAPNS"] = S(SF["alphaY_cap_J1909_nosens"]); v["NOSENS19"] = S(K["alpha1hat_TAL"] + SF["params"]["alpha1"])
    v["WNLO"] = S(SF["window_new"][0]); v["WNHI"] = S(SF["window_new"][1])
    rows = []
    for r in a1:
        ok = ("igen" if hu else "yes") if r["passes"] == "1" else ("nem" if hu else "no")
        rows.append("%s & %s & %s & %s & %s & %s & [%s;\\ %s] & %s & %s \\\\" % (r["system"].replace("-", "--"), r["eos"], S(float(r["sigma_ns"]), 3), S(float(r["sigma_ns_alt"]), 3),
                    S(float(r["alpha1hat_aether"]), 3), S(float(r["alpha1hat_total"]), 3), S(float(r["alpha1hat_total_lo"]), 3), S(float(r["alpha1hat_total_hi"]), 3),
                    S(float(r["sigmaprime_tolerance"]), 2), ok))
    v["A1ROWS"] = "\n".join(rows)
    v["LVAC"] = S(P["lambda_vac_m"], 2); v["LVACR"] = S(P["lambda_vac_over_lvalid"], 1); v["RHOL"] = S(P["rho_Lambda_J_m3"], 3); v["DM2"] = S(P["dm2_over_m2_graviton_MPl"], 2)
    v["AYTHR"] = S(P["alphaY_more_threshold"]); v["YUK"] = S(P["yukawa_1AU_dev_at_lmin"], 2)
    g = DR["more_gamma"]; a = DR["more_alpha1"]
    v["PGLO"] = S(g["pred_lo"]); v["PGHI"] = S(g["pred_hi"]); v["SGM"] = F(g["significance"], 1); v["SGMLO"] = F(g["significance_lo"], 1); v["SGMHI"] = F(g["significance_hi"], 1)
    v["MORENULL"] = S(D["more_null_alphaY"]); v["SA1LO"] = F(a["significance_lo"], 0); v["SA1HI"] = F(a["significance_hi"], 0); v["SA1"] = F(a["significance"], 0)
    v["MA1NULL"] = S(D["more_a1_null_alphaY"]); v["SA1H"] = F(D["a1hat_sig"], 2); v["A1NEED3"] = S(D["a1hat_needed_sigma"] * 2 / 3, 2)
    v["KD"] = S(D["kD_TAL"]); v["KDS"] = F(D["kD_sig"], 3); v["KDI"] = F(D["kD_improve_2sigma"], 0)
    v["PD1"] = S(D["pdot_dip_J1738"], 2); v["PD2"] = S(D["pdot_dip_J0348"], 2); v["PD3"] = S(D["pdot_dip_J1909"], 2)
    v["E1"] = S(D["err_J1738"], 2); v["E2"] = S(D["err_J0348"], 2); v["SG1"] = F(D["sig_J1738"], 3); v["SG2"] = F(D["sig_J0348"], 3)
    v["SB1"] = F(D["sBD_J1738"], 3); v["SB2"] = F(D["sBD_J0348"], 3)
    v["BBNS"] = S(D["B_bns"], 2); v["BNSBH"] = S(D["B_nsbh"], 2); v["RBNS"] = F(D["B_bns"] / 1e-10, 2)
    v["SJ0337"] = F(D["j0337_sig"], 2); v["SEPH"] = S(D["sep_needed_halfwidth"], 2); v["J0337K"] = F(D["J0337_null_alphaY_per_halfwidth"], 1)
    v["BTH"] = S(D["beta_proj_th229"], 2)
    return v

SEC_EN = r"""
\section{Radiative stability of $\beta$ (computed)}\label{sec:rad}
Here we compute whether $\beta=0$ survives quantum corrections. $\beta$ is the coefficient of $\varphi F^2$ in $f=e^{\beta\varphi}$; results are quoted as $|\beta_{\rm eff}|$ and compared with MICROSCOPE ($|\beta|\le @BMIC@$) and atomic clocks ($|\beta|\le @BCLK@$). The script \texttt{micro\_action\_ext.py} checks each step with @NXASS@ sympy assertions (X1--X13); the cutoffs $1$\,TeV, $2\times10^{16}$\,GeV (GUT) and $\bar M_{\rm Pl}=@MPLR@$\,GeV are assumptions, not results.

\textbf{Matter loops with a $\tilde g$-covariant regulator.} The Maxwell density on $\tilde g$ is $\sqrt{-\tilde g}\,\tilde g^{\mu\alpha}\tilde g^{\nu\beta}F_{\mu\nu}F_{\alpha\beta}$ with $\det\tilde g=e^{-2\varphi}\det g$, i.e.\ $\sqrt{-\tilde g}=e^{-\varphi}\sqrt{-g}$ (X1). For constant $\varphi$ the map $\tilde t=e^{-\varphi}t$ takes $\tilde g$ to the Minkowski metric (X2a). The matter action, its fields and any regulator built from $\tilde g$ (Pauli--Villars masses, dimensional regularisation, or a cutoff on $\tilde g^{\mu\nu}k_\mu k_\nu$) become the flat-space ones, so every renormalised coupling, $\alpha_{EM}(\mu)$ included, is the same function of the $\tilde g$ renormalisation scale for every value of $\varphi$ (X2b). QED and QCD vacuum polarisation make $\alpha_{EM}$ run in $\tilde g$ units as usual, and that running carries no $\varphi$ dependence. The trace anomaly ($\propto b\,F^2$) is a functional of $\tilde g$ as well. A slowly varying $\varphi$ adds only operators built from the curvature of $\tilde g$ (Drummond--Hathrell type, $\sim\alpha\lambda_e^2\tilde RF^2$), of size $@BCURV@$ near the Earth. Result: $\beta_{\rm matter}=0$ exactly, and matter loops give no $\varphi F\tilde F$.

\textbf{Matter loops with a $g$-defined cutoff.} If the UV cutoff is imposed with $g$, the region $g^{\mu\nu}k_\mu k_\nu\le\Lambda^2$ is an ellipsoid in $\tilde g$ units. The Euclidean average over the 3-sphere is $\langle n_0^2\rangle=1/4$ (X3), so the logarithm shifts by $\varphi/4$ (X4), $\kappa_{\rm cut}=@KCUT@$, and $\beta_{\rm cut}=\alpha_{EM}\kappa_{\rm cut}b/(2\pi)$ (X5). With $b=\tfrac43\sum N_cQ^2=32/3$ for the charged fermions ($\sum N_cQ^2=@SNCQ@$) and $b=32/3-7=11/3$ with the $W$ loop, $\beta_{\rm cut}=@BCSM@$ ($b=11/3$) or $@BCF@$ (fermions only): $@CUTR@$ times the MICROSCOPE bound. A $g$-defined matter cutoff is therefore excluded. The action requires the UV completion of the matter sector to respect the $\tilde g$ light cone; this is a condition on the completion, stated here, not a fit.

\textbf{Mixed loops ($\varphi$, aether, graviton).} Loops with these quanta see both cones; their mismatch factor is $\kappa_{\rm mix}=@KMIX@$ (X7). With the canonical normalisation $\varphi=\alpha_0\chi/(\sqrt2\bar M_{\rm Pl})$ (X6):
\[\beta_\varphi\simeq\frac12\,\frac{\alpha_0^2}{2}\,\frac{\Lambda^2}{16\pi^2\bar M_{\rm Pl}^2},\qquad
\beta_h\simeq\frac12\,\frac{\Lambda^2}{16\pi^2\bar M_{\rm Pl}^2},\qquad
\beta_{\ae}\simeq\frac{8\,\varphi_{\rm lab}\,\Lambda^2}{16\pi^2c_{14}\bar M_{\rm Pl}^2}.\]
The term linear in the aether fluctuation vanishes; $\beta_{\ae}$ is evaluated at $\varphi_{\rm lab}=@PHILAB@$. These are quadratic divergences, whose coefficients depend on gauge and regulator (Robinson \& Wilczek 2006; Pietrykowski 2007); in dimensional regularisation only logarithms remain, $\beta\sim @BDR@$. Table~\ref{tab:rad} and Fig.~\ref{fig:rad} give the hard-cutoff values. The graviton term dominates: at $\Lambda=\bar M_{\rm Pl}$, $\beta_h=@BGMPL@$, i.e.\ $@GMR@$ times the MICROSCOPE bound. It stays below the bound for $\Lambda<@LMAXG@$\,GeV and below the projected $10^{-17}$-class reach ($|\beta|\le @BPROJ@$) for $\Lambda<@LMAXGP@$\,GeV. The $\varphi$ term alone stays below the bound up to $@LMAXPHI@$\,GeV. A hard cutoff at $\bar M_{\rm Pl}$ would need a cancellation at the level $@TUNE@$.
\begin{table}[h]\centering\footnotesize
\begin{tabular}{cccccc}\toprule
$\alpha_Y$ & $\Lambda$ & $\beta_\varphi$ & $\beta_h$ & $\beta_{\ae}$ & $\beta_{\rm mixed}/\beta_{\rm MICROSCOPE}$\\\midrule
@RADROWS@
\bottomrule\end{tabular}
\caption{Radiatively generated $\beta$ with a hard cutoff at both ends of the gate window and at the benchmark. Matter loops with a $\tilde g$-covariant regulator give exactly zero and are not listed.}\label{tab:rad}
\end{table}
\begin{figure}[htbp]\centering\includegraphics[width=0.9\linewidth]{fig6_radiative_EN.png}
\caption{$|\beta|$ generated by loops against the cutoff, with the MICROSCOPE, clock and projected bounds.}\label{fig:rad}\end{figure}

\textbf{Parity-odd term.} For a twist-free aether $\varphi$ enters the tetrad only through $\tilde e^{\hat0}=e^{-\varphi}(-u)$, and the axial part of the spin connection contains no $\partial\varphi$ (X8a), so the chiral anomaly does not produce $\varphi F\tilde F$. Aether twist $\epsilon^{\mu\nu\rho\sigma}u_\nu\nabla_\rho u_\sigma$ would give a Carroll--Field--Jackiw-type term (X8b), not $\theta(\varphi)$. A generous upper estimate, the CP-odd Jarlskog factor $J=3.08\times10^{-5}$ times the largest $\beta_h$, gives $|\theta_1|\lesssim @TH1CP@$, far below the radio-galaxy bound $@THRG@$.

\textbf{Status.} Matter loops: \emph{pass} ($\beta=0$ exactly for a $\tilde g$-covariant completion). Mixed loops: \emph{open}. They stay below the bound for a cutoff $\Lambda<@LMAXG@$\,GeV or for a regulator without power divergences; with a hard cutoff at $\bar M_{\rm Pl}$ they exceed it by a factor $@GMR@$. The required condition is either that cutoff or that the gravitational UV completion respects the $\tilde g$ cone.

\FloatBarrier
\section{Strong-field preferred-frame parameters with aether sensitivities}\label{sec:sf}
In Einstein-aether theory each body of a binary carries a sensitivity $\sigma_A$, and the strong-field $\hat\alpha_{1,2}$ differ from the weak-field values (Yagi et al.\ 2014; Gupta et al.\ 2021). For neutron stars we use Gupta et al.\ (2021) Eq.~(80), a Tolman VII fit to $O(C^3)$ that is universal within 3\,\%. Its printed $C^3$ coefficient contains $(4\alpha_1)^2$, while their Eq.~(82) implies $4\alpha_1^2$; both versions are computed and the spread is reported. For white dwarfs we use the weak-field limit of the same expansion (X9). $\hat\alpha_1$ follows from their Eq.~(A.14), which reduces to $\alpha_1$ for $\sigma\to0$ (X10). The derivative $\sigma'_A$ of the sensitivity enters through $A_A=-\sigma'_A/(1+\sigma_A)$; Gupta et al.\ state that it is currently unknown, so we quote the tolerance on it.

\textbf{$\hat\alpha_1$.} For J1738 (SLy, $C$ from the gate table), $\sigma_{NS}=@SIG@$ (alternative reading $@SIGA@$; $@SIG14@$ at $1.4\,M_\odot$). The aether contribution changes from $\alpha_1^{\ae}=@AE1@$ without sensitivities to $@A1AE@$ (alternative $@A1AEA@$), and the total is $\hat\alpha_1=@A1TOT@$; over six EOS and both readings it lies in $[@A1RLO@;\ @A1RHI@]$, inside $(@A1BLO@,\,@A1BHI@)$. For J1909$-$3744 (Liu et al.\ 2020, $|\hat\alpha_1|<2.1\times10^{-5}$ at 95\,\%), the total is $@A1J19@$, range $[@A1J19LO@;\ @A1J19HI@]$. Without sensitivities this system would give $@NOSENS19@$ and fail, so the pass depends on the sensitivity computation. The sensitivity derivative changes $\hat\alpha_1$ by $@DSP@\,\sigma'$ (J1738), and every row passes for $|\sigma'|<@SPT@$, about $@SPR@$ times $\sigma$ itself (Table~\ref{tab:a1s}, Fig.~\ref{fig:a1s}). Status: \emph{pass} for both pulsars.

\textbf{$\alpha_Y$ cap.} Requiring the J1909 bound in the least favourable EOS and reading gives $\alpha_Y\le @CAP@$; TAL alone would allow $@CAPT@$, and without aether sensitivities the cap would be $@CAPNS@$, below the benchmark. The upper end of the gate window ($@YWHI@$, from J1738) is therefore lowered to $@CAP@$.

\textbf{$\hat\alpha_2$.} For a solitary pulsar $\sigma'$ enters with coefficient $@A2SPC@$. At $c_{13}=0$ the $Q-R$ term cancels at $O(\sigma)$ (X11), and the part without $\sigma'$ is $@A2E@$, inside $|\hat\alpha_2|<@A2H@$. The bound then needs $|\sigma'|<@A2SPM@$, i.e.\ $@A2SPMR@\,\sigma$. Because $\sigma'$ has not been computed, the strong-field $\hat\alpha_2$ is \emph{open}.

\textbf{Weak-field $\alpha_2$ and $c_2$.} $\alpha_2=-\tfrac12c_{14}(1-c_S^{-2})$ vanishes exactly when $c_S=1$, i.e.\ $c_2=c_{14}/(1-2c_{14})$. The action does not force this: at $c_{13}=0$ the surface $\alpha_1=\alpha_2=0$ is $c_{14}=0$, where the spin-0 and spin-1 speeds diverge. No natural relation fixes $c_2$; $|\alpha_2|\le4\times10^{-7}$ is a statement about the parameter space, $0\le\delta c_2\le @DC2W@$. Status: \emph{pass} as a parameter relation.
\begin{table}[h]\centering\scriptsize
\setlength{\tabcolsep}{3pt}\begin{tabular}{llccccccc}\toprule
system & EOS & $\sigma_{NS}$ & $\sigma_{NS}$ (alt.) & $\hat\alpha_1^{\ae}$ & $\hat\alpha_1$ & range & $|\sigma'|$ tol. & pass\\\midrule
@A1ROWS@
\bottomrule\end{tabular}
\caption{Strong-field $\hat\alpha_1$ with aether sensitivities (Gupta et al.\ 2021, Eqs.~80 and A.14). Range: both readings of Eq.~(80). Bounds: J1738 $(@A1BLO@,\,@A1BHI@)$, J1909 $\pm2.1\times10^{-5}$.}\label{tab:a1s}
\end{table}
\begin{figure}[htbp]\centering\includegraphics[width=0.95\linewidth]{fig7_alpha1hat_strong_EN.png}
\caption{$\hat\alpha_1$ per EOS: TAL, aether without and with sensitivities, total; dashed: 95\,\% bounds.}\label{fig:a1s}\end{figure}

\FloatBarrier
\section{Free parameters: $\lambda$ and $\alpha_Y$}\label{sec:par}
\textbf{$\lambda$.} The action contains $\lambda$ as the scalar mass, $m_\varphi c^2=\hbar c/\lambda$ ($@MLO@$ to $@MHI@$\,eV over the analysed range). Two mechanisms could fix it; neither does. (i) Vacuum energy on $\tilde g$: $-\rho_\Lambda\sqrt{-\tilde g}=-\rho_\Lambda e^{-\varphi}\sqrt{-g}$ gives $\delta(1/\lambda^2)=\alpha_YG\rho_\Lambda/c^4>0$ (X13), a positive mass. With the observed $\rho_\Lambda=@RHOL@$\,J\,m$^{-3}$ the resulting range is $@LVAC@$\,m, $@LVACR@$ times $\lambda_{\max}$, so it does not set $\lambda$; a larger, unsuppressed vacuum energy would shorten the range and is tied to the cosmological-constant problem. (ii) Graviton loops shift the mass by $\delta m^2/m^2\sim\Lambda^2/(16\pi^2\bar M_{\rm Pl}^2)=@DM2@$ at $\bar M_{\rm Pl}$, which is small and does not select a value. $\lambda$ is therefore a free parameter. The analysed range is $\lambda\in[@LMIN@,\,\ge @LVAL@]$\,m (at $\lambda_{\min}$ the Yukawa factor at 1\,AU differs from 1 by $@YUK@$); outside it the model is not evaluated, which is not the same as excluded.

\textbf{$\alpha_Y$.} The allowed range is $0<\alpha_Y\le @CAP@$ (J1909, Sec.~\ref{sec:sf}). The lower end of the former window, $@AYTHR@$, is not a data bound: it is the value at which MORE with $\sigma=10^{-6}$ reaches $3\sigma$. Smaller $\alpha_Y$ is allowed but out of reach of MORE. The falsification channel is MORE (Sec.~\ref{sec:det}): a null result at the projected sensitivity excludes $\alpha_Y>@MORENULL@$, i.e.\ the whole detectable range. Status of both rows: \emph{parameter}.

\FloatBarrier
\section{Detectability}\label{sec:det}
For each channel Table~\ref{tab:det} lists the TAL prediction, the current bound, the sourced projected sensitivity, the expected significance and what a null result would exclude. Only sourced projections are used; where none was found, this is said. Timelines (sources): BepiColombo Mercury orbit insertion 21 Nov 2026, MPO/Mio separation 9--10 Dec 2026, science phase from April 2027 (ESA 2026); SKA AA* likely 2029--2031 (Joshi et al.\ 2025); a MICROSCOPE successor at $\eta\le10^{-17}$ aimed for 2035 or later (Wolf et al.\ 2019); $\dot P_b$ uncertainties of the NS--WD systems negligible in about 10 years (Ding et al.\ 2020).
\begin{table}[h]\centering\scriptsize
\setlength{\tabcolsep}{4pt}\begin{tabular}{P{2.0cm}P{2.3cm}P{2.1cm}P{3.0cm}P{2.3cm}P{2.8cm}}\toprule
channel & TAL prediction & current & projected (source) & expected significance & a null result excludes\\\midrule
MORE $1-\gamma$ & $@OMG@$ (range $@PGLO@$--$@PGHI@$) & Cassini bound $@CAS@$ & $\sigma_\gamma=7.6\times10^{-7}$ formal (Schettino et al.\ 2018); cruise $6$--$13\times10^{-6}$ (arXiv:2201.05107) & $@SGM@\sigma$ ($@SGMLO@$--$@SGMHI@\sigma$) & $\alpha_Y>@MORENULL@$, every $\lambda\ge\lambda_{\min}$\\
MORE $\alpha_1$ & $@A1WT@$ (TAL alone $@A1W@$) & $|\alpha_1|<10^{-4}$ & $\sigma_{\alpha_1}=4.4$--$7.6\times10^{-7}$ (Schettino et al.\ 2018) & $@SA1LO@$--$@SA1HI@\sigma$ & $\alpha_Y>@MA1NULL@$ (aether adds with the same sign)\\
pulsar $\hat\alpha_1$ (J1909) & $@A1J19@$ & $<2.1\times10^{-5}$ (Liu et al.\ 2020) & no sourced numeric SKA projection; SKA AA* 2029--2031 & $@SA1H@\sigma$ now; $3\sigma$ needs $\sigma\le @A1NEED3@$ & now: $\alpha_Y>@CAP@$\\
NS--WD dipole & $\kappa_D=@KD@$; $\dot P_{\rm dip}$ J1738 $@PD1@$, J0348 $@PD2@$ & $\kappa_D=(-1.7\pm1.7)\times10^{-4}$ (Ding et al.\ 2020) & $\dot P_b$ errors negligible in $\sim$10\,yr (Ding et al.) & $@KDS@\sigma$ ($\kappa_D$); J1738 $@SG1@\sigma$, J0348 $@SG2@\sigma$ & nothing in the window\\
GW dipole & BBH $B=0$; BNS $@BBNS@$; NS--BH $@BNSBH@$ & -- & BNS $|B|\lesssim10^{-9}$ (ZAIGA), $10^{-10}$ (Z+) (arXiv:2106.04883); BBH $\lesssim10^{-10}$ (Barausse et al.\ 2016) & BNS: $@RBNS@$ of the Z+ reach; no verified NS--BH projection & nothing in the window\\
J0337 SEP & $\Delta=@SEP@$ & $(0.5\pm1.8)\times10^{-6}$ (95\,\%, Voisin et al.\ 2020) & no sourced numeric projection & $@SJ0337@\sigma$ from the current centre; $\Delta\ne0$ at 95\,\% needs half-width $<@SEPH@$ & $\alpha_Y>@J0337K@\,h$ for a 95\,\% half-width $h$\\
clocks, $\alpha$ ($\beta$) & $\beta=0$ (matter); graviton loops at GUT $@BGUT@$ & MICROSCOPE $@BMIC@$ & $\eta\le10^{-17}$: $|\beta|\le @BPROJ@$ (Wolf et al.\ 2019); Th-229 $10^{-19}$: $@BTH@$ (Campbell et al.\ 2012) & zero for $\tilde g$ matter; GUT-cutoff estimate detectable & hard graviton cutoffs above $@LMAXGP@$\,GeV; nothing in $\alpha_Y$, $\lambda$\\
\bottomrule\end{tabular}
\caption{Detectability per channel at the benchmark ($\alpha_Y=@AYB@$, aether benchmark, SLy). Significances are prediction over $1\sigma$; ranges cover the allowed $\alpha_Y$ range and the six EOS. The $\dot P_{\rm dip}$ use $s_{BD}=@SB1@$ (J1738) and $@SB2@$ (J0348).}\label{tab:det}
\end{table}
\begin{figure}[htbp]\centering\includegraphics[width=0.9\linewidth]{fig8_detectability_EN.png}
\caption{Current and projected sensitivity relative to the TAL prediction; below 1 the channel can detect the prediction.}\label{fig:det}\end{figure}
MORE is the decisive channel: at the projected formal sensitivity $1-\gamma$ would be seen at $@SGM@\sigma$ and $\alpha_1$ at $@SA1LO@$--$@SA1HI@\sigma$ (formal errors; the cruise conjunction analyses reached only $6$--$13\times10^{-6}$ on $\gamma$). A null result in $\gamma$ would exclude $\alpha_Y>@MORENULL@$, the whole detectable range, for every analysed $\lambda$. Dipole radiation is out of reach: TAL has $s=s_{BD}/2$, so its dipole flux is one quarter of a Brans--Dicke model with equal coupling, and $\kappa_D$ would need a $@KDI@$-fold improvement for $2\sigma$. Binary black holes carry no scalar charge, so their dipole is zero. The $\beta$ channels test the radiative question of Sec.~\ref{sec:rad}, not $\alpha_Y$ or $\lambda$.
"""

SEC_HU = r"""
\section{A $\beta$ sugárzási stabilitása (kiszámolva)}\label{sec:rad}
Itt kiszámoljuk, hogy $\beta=0$ megmarad-e kvantumkorrekciók mellett. $\beta$ a $\varphi F^2$ együtthatója az $f=e^{\beta\varphi}$ alakban; az eredményeket $|\beta_{\rm eff}|$-ként adjuk meg, és a MICROSCOPE ($|\beta|\le @BMIC@$), illetve az atomórák ($|\beta|\le @BCLK@$) korlátjával vetjük össze. A \texttt{micro\_action\_ext.py} szkript minden lépést @NXASS@ sympy-állítással ellenőriz (X1--X13); az $1$\,TeV, $2\times10^{16}$\,GeV (GUT) és $\bar M_{\rm Pl}=@MPLR@$\,GeV levágások feltevések, nem eredmények.

\textbf{Anyaghurkok $\tilde g$-kovariáns regularizálással.} A Maxwell-sűrűség $\tilde g$-n $\sqrt{-\tilde g}\,\tilde g^{\mu\alpha}\tilde g^{\nu\beta}F_{\mu\nu}F_{\alpha\beta}$, ahol $\det\tilde g=e^{-2\varphi}\det g$, azaz $\sqrt{-\tilde g}=e^{-\varphi}\sqrt{-g}$ (X1). Állandó $\varphi$ mellett a $\tilde t=e^{-\varphi}t$ leképezés $\tilde g$-t a Minkowski-metrikába viszi (X2a). Az anyaghatás, mezői és bármely $\tilde g$-ből épített regularizálás (Pauli--Villars-tömegek, dimenziós regularizálás vagy levágás $\tilde g^{\mu\nu}k_\mu k_\nu$-n) így a sík téri alakba megy át, ezért minden renormált csatolás, $\alpha_{EM}(\mu)$ is, a $\tilde g$-beli renormálási skála ugyanazon függvénye bármely $\varphi$ mellett (X2b). A QED- és QCD-vákuumpolarizáció $\tilde g$-egységekben a szokásos módon futtatja $\alpha_{EM}$-et, és ez a futás nem függ $\varphi$-től. A nyomanomália ($\propto b\,F^2$) szintén $\tilde g$ funkcionálja. Lassan változó $\varphi$ csak $\tilde g$ görbületéből épített operátorokat ad (Drummond--Hathrell-típus, $\sim\alpha\lambda_e^2\tilde RF^2$), ezek mérete a Föld közelében $@BCURV@$. Eredmény: $\beta_{\rm anyag}=0$ egzaktul, és anyaghurkok $\varphi F\tilde F$-t sem keltenek.

\textbf{Anyaghurkok $g$-ben definiált levágással.} Ha az UV-levágást $g$-vel írjuk elő, a $g^{\mu\nu}k_\mu k_\nu\le\Lambda^2$ tartomány $\tilde g$-egységekben ellipszoid. Az euklideszi 3-gömbön vett átlag $\langle n_0^2\rangle=1/4$ (X3), így a logaritmus $\varphi/4$-gyel tolódik (X4), $\kappa_{\rm cut}=@KCUT@$, és $\beta_{\rm cut}=\alpha_{EM}\kappa_{\rm cut}b/(2\pi)$ (X5). A töltött fermionokra $b=\tfrac43\sum N_cQ^2=32/3$ ($\sum N_cQ^2=@SNCQ@$), a $W$-hurokkal $b=32/3-7=11/3$; így $\beta_{\rm cut}=@BCSM@$ ($b=11/3$) vagy $@BCF@$ (csak fermionok): a MICROSCOPE-korlát $@CUTR@$-szorosa. A $g$-ben definiált anyagi levágás tehát kizárt. A hatás megköveteli, hogy az anyagszektor UV-kiegészítése a $\tilde g$ fénykúpját tartsa tiszteletben; ez a kiegészítésre vonatkozó feltétel, nem illesztés.

\textbf{Vegyes hurkok ($\varphi$, éter, graviton).} Ezek a kvantumok mindkét kúpot látják; eltérési tényezőjük $\kappa_{\rm mix}=@KMIX@$ (X7). Kanonikus normálással $\varphi=\alpha_0\chi/(\sqrt2\bar M_{\rm Pl})$ (X6):
\[\beta_\varphi\simeq\frac12\,\frac{\alpha_0^2}{2}\,\frac{\Lambda^2}{16\pi^2\bar M_{\rm Pl}^2},\qquad
\beta_h\simeq\frac12\,\frac{\Lambda^2}{16\pi^2\bar M_{\rm Pl}^2},\qquad
\beta_{\ae}\simeq\frac{8\,\varphi_{\rm lab}\,\Lambda^2}{16\pi^2c_{14}\bar M_{\rm Pl}^2}.\]
Az éterfluktuációban lineáris tag eltűnik; $\beta_{\ae}$-t $\varphi_{\rm lab}=@PHILAB@$ mellett értékeljük ki. Ezek négyzetes divergenciák, együtthatójuk mérték- és regularizálásfüggő (Robinson \& Wilczek 2006; Pietrykowski 2007); dimenziós regularizálásban csak logaritmusok maradnak, $\beta\sim @BDR@$. Az éles levágású értékeket a \ref{tab:rad}.~táblázat és a \ref{fig:rad}.~ábra adja. A gravitontag dominál: $\Lambda=\bar M_{\rm Pl}$ mellett $\beta_h=@BGMPL@$, a MICROSCOPE-korlát $@GMR@$-szorosa. A korlát alatt marad, ha $\Lambda<@LMAXG@$\,GeV, és a tervezett $10^{-17}$ szintű érzékenység ($|\beta|\le @BPROJ@$) alatt, ha $\Lambda<@LMAXGP@$\,GeV. A $\varphi$-tag önmagában $@LMAXPHI@$\,GeV-ig a korlát alatt marad. Éles levágás $\bar M_{\rm Pl}$-nél $@TUNE@$ szintű kiejtést kívánna.
\begin{table}[h]\centering\footnotesize
\begin{tabular}{cccccc}\toprule
$\alpha_Y$ & $\Lambda$ & $\beta_\varphi$ & $\beta_h$ & $\beta_{\ae}$ & $\beta_{\rm vegyes}/\beta_{\rm MICROSCOPE}$\\\midrule
@RADROWS@
\bottomrule\end{tabular}
\caption{Sugárzási korrekcióval keltett $\beta$ éles levágással, a kapu-ablak két végén és a referenciapontban. A $\tilde g$-kovariáns regularizálású anyaghurkok egzaktul nullát adnak, ezért nem szerepelnek.}\label{tab:rad}
\end{table}
\begin{figure}[htbp]\centering\includegraphics[width=0.9\linewidth]{fig6_radiative_HU.png}
\caption{Hurkokkal keltett $|\beta|$ a levágás függvényében, a MICROSCOPE-, az óra- és a tervezett korláttal.}\label{fig:rad}\end{figure}

\textbf{Paritássértő tag.} Csavarodásmentes éter esetén $\varphi$ csak a $\tilde e^{\hat0}=e^{-\varphi}(-u)$ úton lép be a tetrádba, és a spinkonnexió axiális része nem tartalmaz $\partial\varphi$-t (X8a), így a királis anomália nem kelt $\varphi F\tilde F$-t. Az éter csavarodása ($\epsilon^{\mu\nu\rho\sigma}u_\nu\nabla_\rho u_\sigma$) Carroll--Field--Jackiw-típusú tagot adna (X8b), nem $\theta(\varphi)$-t. Bőkezű felső becslés, a CP-sértő Jarlskog-tényező ($J=3{,}08\times10^{-5}$) szorozva a legnagyobb $\beta_h$-val: $|\theta_1|\lesssim @TH1CP@$, messze a rádiógalaxis-korlát ($@THRG@$) alatt.

\textbf{Státusz.} Anyaghurkok: \emph{megfelel} ($\beta=0$ egzaktul $\tilde g$-kovariáns kiegészítés mellett). Vegyes hurkok: \emph{nyitott}. A korlát alatt maradnak, ha a levágás $\Lambda<@LMAXG@$\,GeV, vagy ha a regularizálásban nincs hatványdivergencia; éles levágással $\bar M_{\rm Pl}$-nél $@GMR@$-szorosan meghaladják. A szükséges feltétel vagy ez a levágás, vagy az, hogy a gravitációs UV-kiegészítés a $\tilde g$ kúpját tartsa tiszteletben.

\FloatBarrier
\section{Erős téri kitüntetett-rendszer paraméterek éter-érzékenységekkel}\label{sec:sf}
Az Einstein--éter elméletben egy kettős rendszer minden tagja $\sigma_A$ érzékenységet hordoz, és az erős téri $\hat\alpha_{1,2}$ eltér a gyenge téri értéktől (Yagi és mtsai 2014; Gupta és mtsai 2021). Neutroncsillagokra Gupta és mtsai (2021) (80).~egyenletét használjuk: Tolman VII illesztés $O(C^3)$-ig, 3\,\%-on belül univerzális. A nyomtatott $C^3$-együttható $(4\alpha_1)^2$-et tartalmaz, a (82).~egyenletük viszont $4\alpha_1^2$-et ad; mindkét változatot kiszámoljuk, és a szórást megadjuk. Fehér törpékre ugyanannak a kifejtésnek a gyenge téri határát használjuk (X9). $\hat\alpha_1$ az (A.14).~egyenletükből adódik, amely $\sigma\to0$ esetén $\alpha_1$-re redukálódik (X10). Az érzékenység $\sigma'_A$ deriváltja az $A_A=-\sigma'_A/(1+\sigma_A)$ tagon át lép be; Gupta és mtsai szerint ez jelenleg ismeretlen, ezért a rá vonatkozó tűrést adjuk meg.

\textbf{$\hat\alpha_1$.} A J1738-ra (SLy, $C$ a kapu táblázatából) $\sigma_{NS}=@SIG@$ (másik olvasat $@SIGA@$; $1{,}4\,M_\odot$-nél $@SIG14@$). Az éter járuléka az érzékenységek nélküli $\alpha_1^{\ae}=@AE1@$-ról $@A1AE@$-re (másik olvasat $@A1AEA@$) változik, az összeg $\hat\alpha_1=@A1TOT@$; hat EOS-ra és mindkét olvasatra $[@A1RLO@;\ @A1RHI@]$, a $(@A1BLO@,\,@A1BHI@)$ intervallumon belül. A J1909$-$3744-re (Liu és mtsai 2020, $|\hat\alpha_1|<2{,}1\times10^{-5}$, 95\,\%) az összeg $@A1J19@$, tartomány $[@A1J19LO@;\ @A1J19HI@]$. Érzékenységek nélkül ez a rendszer $@NOSENS19@$-t adna és megbukna, tehát a megfelelés az érzékenységszámításon múlik. Az érzékenység deriváltja $\hat\alpha_1$-et $@DSP@\,\sigma'$-vel változtatja (J1738), és minden sor megfelel, ha $|\sigma'|<@SPT@$, ami nagyjából $\sigma$ $@SPR@$-szorosa (\ref{tab:a1s}.~táblázat, \ref{fig:a1s}.~ábra). Státusz: mindkét pulzárra \emph{megfelel}.

\textbf{$\alpha_Y$ felső korlát.} Ha a J1909-korlátot a legkedvezőtlenebb EOS-ra és olvasatra is megköveteljük, $\alpha_Y\le @CAP@$; a TAL önmagában $@CAPT@$-ig engedne, érzékenységek nélkül pedig a korlát $@CAPNS@$ lenne, a referenciapont alatt. A kapu-ablak felső vége ($@YWHI@$, a J1738-ból) így $@CAP@$-re csökken.

\textbf{$\hat\alpha_2$.} Magányos pulzárnál $\sigma'$ $@A2SPC@$ együtthatóval lép be. $c_{13}=0$ esetén a $Q-R$ tag $O(\sigma)$-ban kiesik (X11), a $\sigma'$ nélküli rész $@A2E@$, a $|\hat\alpha_2|<@A2H@$ határon belül. A korláthoz ekkor $|\sigma'|<@A2SPM@$ kell, azaz $@A2SPMR@\,\sigma$. Mivel $\sigma'$-t még senki nem számolta ki, az erős téri $\hat\alpha_2$ \emph{nyitott}.

\textbf{Gyenge téri $\alpha_2$ és $c_2$.} $\alpha_2=-\tfrac12c_{14}(1-c_S^{-2})$ pontosan akkor nulla, ha $c_S=1$, azaz $c_2=c_{14}/(1-2c_{14})$. A hatás ezt nem kényszeríti ki: $c_{13}=0$ mellett az $\alpha_1=\alpha_2=0$ felület $c_{14}=0$, ahol a spin-0 és spin-1 sebesség divergál. Természetes reláció nem rögzíti $c_2$-t; $|\alpha_2|\le4\times10^{-7}$ a paramétertérre vonatkozó állítás: $0\le\delta c_2\le @DC2W@$. Státusz: paraméter-relációként \emph{megfelel}.
\begin{table}[h]\centering\scriptsize
\setlength{\tabcolsep}{3pt}\begin{tabular}{llccccccc}\toprule
rendszer & EOS & $\sigma_{NS}$ & $\sigma_{NS}$ (más) & $\hat\alpha_1^{\ae}$ & $\hat\alpha_1$ & tartomány & $|\sigma'|$ tűrés & megfelel\\\midrule
@A1ROWS@
\bottomrule\end{tabular}
\caption{Erős téri $\hat\alpha_1$ éter-érzékenységekkel (Gupta és mtsai 2021, (80) és (A.14)). Tartomány: a (80).~egyenlet két olvasata. Határok: J1738 $(@A1BLO@,\,@A1BHI@)$, J1909 $\pm2{,}1\times10^{-5}$.}\label{tab:a1s}
\end{table}
\begin{figure}[htbp]\centering\includegraphics[width=0.95\linewidth]{fig7_alpha1hat_strong_HU.png}
\caption{$\hat\alpha_1$ EOS-onként: TAL, éter érzékenységek nélkül és velük, összeg; szaggatott: 95\,\%-os korlátok.}\label{fig:a1s}\end{figure}

\FloatBarrier
\section{Szabad paraméterek: $\lambda$ és $\alpha_Y$}\label{sec:par}
\textbf{$\lambda$.} A hatásban $\lambda$ a skalár tömegeként szerepel, $m_\varphi c^2=\hbar c/\lambda$ (a vizsgált tartományon $@MLO@$ és $@MHI@$\,eV között). Két mechanizmus rögzíthetné; egyik sem teszi. (i) Vákuumenergia $\tilde g$-n: $-\rho_\Lambda\sqrt{-\tilde g}=-\rho_\Lambda e^{-\varphi}\sqrt{-g}$ hatására $\delta(1/\lambda^2)=\alpha_YG\rho_\Lambda/c^4>0$ (X13), pozitív tömeg. A megfigyelt $\rho_\Lambda=@RHOL@$\,J\,m$^{-3}$ mellett a hatótáv $@LVAC@$\,m, $\lambda_{\max}$ $@LVACR@$-szorosa, így nem rögzíti $\lambda$-t; egy nagyobb, el nem nyomott vákuumenergia rövidítené a hatótávot, és ez a kozmológiai állandó problémájához kötődik. (ii) A gravitonhurkok $\delta m^2/m^2\sim\Lambda^2/(16\pi^2\bar M_{\rm Pl}^2)=@DM2@$ eltolást adnak $\bar M_{\rm Pl}$-nél, ami kicsi, és nem választ ki értéket. $\lambda$ tehát szabad paraméter. A vizsgált tartomány $\lambda\in[@LMIN@,\,\ge @LVAL@]$\,m ($\lambda_{\min}$-nél a Yukawa-tényező 1\,CSE-nél $@YUK@$-vel tér el 1-től); ezen kívül a modellt nem értékeltük ki, ami nem azonos a kizárással.

\textbf{$\alpha_Y$.} A megengedett tartomány $0<\alpha_Y\le @CAP@$ (J1909, \ref{sec:sf}.~szakasz). A korábbi ablak alsó vége, $@AYTHR@$, nem adatkorlát: ez az az érték, amelynél a MORE $\sigma=10^{-6}$ mellett eléri a $3\sigma$-t. Kisebb $\alpha_Y$ megengedett, de a MORE számára elérhetetlen. A cáfolási csatorna a MORE (\ref{sec:det}.~szakasz): a tervezett érzékenységen kapott nulleredmény kizárja az $\alpha_Y>@MORENULL@$ értékeket, vagyis az egész kimutatható tartományt. Mindkét sor státusza: \emph{paraméter}.

\FloatBarrier
\section{Kimutathatóság}\label{sec:det}
A \ref{tab:det}.~táblázat csatornánként megadja a TAL-jóslatot, a mai korlátot, a forrással igazolt tervezett érzékenységet, a várható szignifikanciát, és azt, hogy egy nulleredmény mit zárna ki. Csak forrással igazolt előrejelzéseket használunk; ahol ilyet nem találtunk, ezt kimondjuk. Ütemezés (források): BepiColombo Merkúr körüli pályára állás 2026.~nov.~21., MPO/Mio szétválás 2026.~dec.~9--10., tudományos fázis 2027 áprilisától (ESA 2026); SKA AA* valószínűleg 2029--2031 (Joshi és mtsai 2025); MICROSCOPE-utód $\eta\le10^{-17}$ céllal 2035-től vagy később (Wolf és mtsai 2019); az NS--FT rendszerek $\dot P_b$-bizonytalansága kb.\ 10 év múlva elhanyagolható (Ding és mtsai 2020).
\begin{table}[h]\centering\scriptsize
\setlength{\tabcolsep}{4pt}\begin{tabular}{P{2.0cm}P{2.3cm}P{2.1cm}P{3.0cm}P{2.3cm}P{2.8cm}}\toprule
csatorna & TAL-jóslat & mai korlát & tervezett (forrás) & várható szignifikancia & nulleredmény kizárja\\\midrule
MORE $1-\gamma$ & $@OMG@$ (tartomány $@PGLO@$--$@PGHI@$) & Cassini-korlát $@CAS@$ & $\sigma_\gamma=7{,}6\times10^{-7}$ formális (Schettino és mtsai 2018); cirkálási fázis $6$--$13\times10^{-6}$ (arXiv:2201.05107) & $@SGM@\sigma$ ($@SGMLO@$--$@SGMHI@\sigma$) & $\alpha_Y>@MORENULL@$, minden $\lambda\ge\lambda_{\min}$\\
MORE $\alpha_1$ & $@A1WT@$ (csak TAL $@A1W@$) & $|\alpha_1|<10^{-4}$ & $\sigma_{\alpha_1}=4{,}4$--$7{,}6\times10^{-7}$ (Schettino és mtsai 2018) & $@SA1LO@$--$@SA1HI@\sigma$ & $\alpha_Y>@MA1NULL@$ (az éter azonos előjellel adódik hozzá)\\
pulzár $\hat\alpha_1$ (J1909) & $@A1J19@$ & $<2{,}1\times10^{-5}$ (Liu és mtsai 2020) & nincs forrással igazolt numerikus SKA-előrejelzés; SKA AA* 2029--2031 & most $@SA1H@\sigma$; $3\sigma$-hoz $\sigma\le @A1NEED3@$ & most: $\alpha_Y>@CAP@$\\
NS--FT dipól & $\kappa_D=@KD@$; $\dot P_{\rm dip}$ J1738 $@PD1@$, J0348 $@PD2@$ & $\kappa_D=(-1{,}7\pm1{,}7)\times10^{-4}$ (Ding és mtsai 2020) & $\dot P_b$-hibák kb.\ 10 év múlva elhanyagolhatók (Ding és mtsai) & $@KDS@\sigma$ ($\kappa_D$); J1738 $@SG1@\sigma$, J0348 $@SG2@\sigma$ & semmit az ablakban\\
GW dipól & BBH $B=0$; BNS $@BBNS@$; NS--FL $@BNSBH@$ & -- & BNS $|B|\lesssim10^{-9}$ (ZAIGA), $10^{-10}$ (Z+) (arXiv:2106.04883); BBH $\lesssim10^{-10}$ (Barausse és mtsai 2016) & BNS: a Z+ érzékenység $@RBNS@$-szerese; NS--FL-re nincs ellenőrzött előrejelzés & semmit az ablakban\\
J0337 SEP & $\Delta=@SEP@$ & $(0{,}5\pm1{,}8)\times10^{-6}$ (95\,\%, Voisin és mtsai 2020) & nincs forrással igazolt numerikus előrejelzés & $@SJ0337@\sigma$ a mai középértéktől; $\Delta\ne0$ 95\,\%-on $<@SEPH@$ fél-szélességet kíván & $\alpha_Y>@J0337K@\,h$ $h$ 95\,\%-os fél-szélességnél\\
órák, $\alpha$ ($\beta$) & $\beta=0$ (anyag); gravitonhurkok GUT-nál $@BGUT@$ & MICROSCOPE $@BMIC@$ & $\eta\le10^{-17}$: $|\beta|\le @BPROJ@$ (Wolf és mtsai 2019); Th-229 $10^{-19}$: $@BTH@$ (Campbell és mtsai 2012) & $\tilde g$-anyagnál nulla; a GUT-levágású becslés kimutatható & $@LMAXGP@$\,GeV feletti éles gravitonlevágás; $\alpha_Y$-ban és $\lambda$-ban semmit\\
\bottomrule\end{tabular}
\caption{Kimutathatóság csatornánként a referenciapontban ($\alpha_Y=@AYB@$, éter-referenciapont, SLy). A szignifikancia a jóslat és az $1\sigma$ hányadosa; a tartományok a megengedett $\alpha_Y$-tartományt és a hat EOS-t fedik. A $\dot P_{\rm dip}$ értékek $s_{BD}=@SB1@$ (J1738) és $@SB2@$ (J0348) mellett.}\label{tab:det}
\end{table}
\begin{figure}[htbp]\centering\includegraphics[width=0.9\linewidth]{fig8_detectability_HU.png}
\caption{A mai és a tervezett érzékenység a TAL-jóslathoz viszonyítva; 1 alatt a csatorna kimutathatja a jóslatot.}\label{fig:det}\end{figure}
A döntő csatorna a MORE: a tervezett formális érzékenységen $1-\gamma$ $@SGM@\sigma$-val, $\alpha_1$ $@SA1LO@$--$@SA1HI@\sigma$-val látszana (formális hibák; a cirkálási konjunkciós elemzések $\gamma$-ra csak $6$--$13\times10^{-6}$-ot értek el). A $\gamma$-ban kapott nulleredmény kizárná az $\alpha_Y>@MORENULL@$ értékeket, az egész kimutatható tartományt, minden vizsgált $\lambda$-ra. A dipólsugárzás elérhetetlen: a TAL-ban $s=s_{BD}/2$, így a dipólfluxus az azonos csatolású Brans--Dicke-modell negyede, és $\kappa_D$-nek $@KDI@$-szoros javulás kellene a $2\sigma$-hoz. A kettős fekete lyukak nem hordoznak skalártöltést, dipóljuk nulla. A $\beta$-csatornák a \ref{sec:rad}.~szakasz sugárzási kérdését tesztelik, nem $\alpha_Y$-t vagy $\lambda$-t.
"""
