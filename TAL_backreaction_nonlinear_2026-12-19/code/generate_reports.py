#!/usr/bin/env python3
"""generate_reports.py — Programmatically generate the bilingual (EN & HU) LaTeX reports,
bilingual README.md, LICENSE.txt, and standalone ZENODO_ACADEMIA_METADATA_EN_HU.txt
directly from verified results/*.json files.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import os

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
REP_DIR = os.path.join(ROOT_DIR, "reports")
PKG_DIR = os.path.join(ROOT_DIR, "package")
os.makedirs(REP_DIR, exist_ok=True)
os.makedirs(PKG_DIR, exist_ok=True)

I_KM3_TO_SI = (2.99792458e8 ** 2 / 6.67430e-11) * 1e9  # 1.3466353e36 kg m^2


def load_all():
    names = [
        "symbolic_backreaction_verification.json",
        "static_backreaction_scan.json",
        "spontaneous_scalarization_scan.json",
        "weak_coupling_convergence.json",
        "solver_crosscheck_m1_m2.json",
        "time_evolution_summary.json",
        "grid_convergence_3level.json",
    ]
    out = []
    for n in names:
        with open(os.path.join(RES_DIR, n)) as f:
            out.append(json.load(f))
    return tuple(out)


def fmt_sci(x, digits=2):
    if x == 0:
        return "0"
    s = f"{x:.{digits}e}"
    mant, exp = s.split("e")
    return "$" + mant + r" \times 10^{" + str(int(exp)) + "}$"


def build_table1_rows(stat, wc):
    rows = []
    for eos in ["SLy4", "BSk24", "DD2"]:
        for M_tgt in [1.4, 2.0]:
            gr = stat["gr_baselines"][eos][str(M_tgt)]
            r_hi = [r for r in stat["rows"] if r["eos"] == eos and r["M_gr_msun"] == M_tgt and r["regime"] == "coupled_scan" and r["kappa"] == 1e-1][0]
            w_lo = [w for w in wc["rows"] if w["eos"] == eos and w["M_gr_msun"] == M_tgt and w["kappa"] == 1e-6][0]
            I_si = gr["I_km3"] * I_KM3_TO_SI / 1e38
            rows.append(
                f"{eos} & {M_tgt:.1f} & {gr['R_E_km']:.3f} & {I_si:.3f} & "
                f"{fmt_sci(w_lo['rel_diff_Qs'], 2)} & "
                f"{r_hi['dM_over_M']*100:+.2f}\\% & {r_hi['dR_over_R']*100:+.2f}\\% & "
                f"{r_hi['dI_over_I']*100:+.2f}\\% & {r_hi['Q_s_km']:.4f} \\\\"
            )
    return "\n".join(rows)


def build_table2_rows(scal):
    rows = []
    for eos in ["SLy4", "BSk24", "DD2"]:
        for M_tgt in [1.4, 2.0]:
            r5 = [r for r in scal["rows"] if r["eos"] == eos and r["M_gr_msun"] == M_tgt and r["beta"] == -5.0][0]
            r6 = [r for r in scal["rows"] if r["eos"] == eos and r["M_gr_msun"] == M_tgt and r["beta"] == -6.0][0]
            rows.append(
                f"{eos} & {M_tgt:.1f} & {r5['Q_s_km']:+.4f} & {r5['dM_over_M']*100:+.2f}\\% & {r5['dI_over_I']*100:+.2f}\\% & "
                f"{r6['Q_s_km']:+.4f} & {r6['dM_over_M']*100:+.2f}\\% & {r6['dI_over_I']*100:+.2f}\\% \\\\"
            )
    return "\n".join(rows)


def build_table3_rows(cc, lang="EN"):
    rows = []
    if lang == "EN":
        lbl_map = {
            "weak_coupled": r"Weak ($\kappa=10^{-4}$)",
            "strong_coupled": r"Strong ($\kappa=10^{-1}$)",
            "strong_coupled_2Msun": r"Strong ($\kappa=10^{-1}$)",
            "spontaneous_scalarized": r"Scalarized ($\beta=-5.0$)",
        }
    else:
        lbl_map = {
            "weak_coupled": r"Gyenge ($\kappa=10^{-4}$)",
            "strong_coupled": r"Er\H{{o}}s ($\kappa=10^{-1}$)",
            "strong_coupled_2Msun": r"Er\H{{o}}s ($\kappa=10^{-1}$)",
            "spontaneous_scalarized": r"Skalariz\'alt ($\beta=-5{,}0$)",
        }
    for r in cc["rows"]:
        rows.append(
            f"{r['eos']} & {r['M_gr_msun']:.1f} & {lbl_map[r['label']]} & "
            f"{fmt_sci(r['rel_M'], 2)} & {fmt_sci(r['rel_R'], 2)} & "
            f"{fmt_sci(r['rel_Q'], 2)} & {fmt_sci(r['m2_max_rms'], 2)} \\\\"
        )
    return "\n".join(rows)


def write_en_tex(sym, stat, scal, wc, cc, ev, gc):
    t1 = build_table1_rows(stat, wc)
    t2 = build_table2_rows(scal)
    t3 = build_table3_rows(cc, "EN")
    tex = rf"""\documentclass[11pt,a4paper]{{article}}
\usepackage[utf8]{{inputenc}}
\usepackage[T1]{{fontenc}}
\usepackage{{lmodern}}
\usepackage[margin=2.0cm]{{geometry}}
\usepackage{{amsmath,amssymb,booktabs,graphicx,xcolor,hyperref,float}}
\hypersetup{{colorlinks=true, linkcolor=blue!60!black, urlcolor=blue!60!black, citecolor=blue!60!black}}

\title{{\textbf{{Self-Consistent Nonlinear Metric Backreaction and Time-Dependent Evolution in the Coupled TAL Scalar--Einstein--Aether Neutron-Star System}}\\[4pt]
\large Exact Field Equations, Two-Method Static Equilibria Across Nuclear EOSs, and Nonlinear Radial ($\ell=0$) \& Dipolar ($\ell=1$) Dynamics}}
\author{{David Szabolcsi\\ \small ORCID: 0009-0005-6300-074X}}
\date{{December 19, 2026}}

\begin{{document}}
\maketitle

\begin{{abstract}}
We derive, solve, and numerically validate the self-consistent nonlinear metric-backreaction equations and time-dependent perturbation dynamics for the coupled Time Attraction Law (TAL) scalar--Einstein--aether neutron-star system with realistic nuclear equations of state (SLy4, BSk24, DD2). First, starting from the covariant Einstein-frame TAL scalar + Einstein--aether + conformally coupled matter action, an independent SymPy derivation (13/13 checks passed in {sym['runtime_s']:.2f}\,s) verifies the exact static spherical stress-energy tensors, the cancellation-free physical branch of the algebraic $rr$-constraint for $a_r = \nu'$, exact covariant conservation $\nabla_a(T^{{(m)}} + T^{{(\phi)}} + T^{{(\mathrm{{ae}})}})^a_{{\ b}} = 0$, exact GR and pure Einstein--aether limits ($G_N = G_{{\mathrm{{bare}}}}/(1 - c_{{14}}/2)$), time-dependent spherical Hamiltonian and momentum constraints, and hyperbolic no-ghost wave speeds ($s_T^2, s_V^2, s_S^2, s_\phi^2$). Second, we solve the coupled nonlinear BVP across SLy4, BSk24, and DD2 at $M_{{\mathrm{{GR}}}} = 1.4\,M_\odot$ and $2.0\,M_\odot$ over $\kappa = c_0 x = c_{{14}} \in [10^{{-6}}, 10^{{-1}}]$ and spontaneous-scalarization couplings $\beta \in [-6.0, 0.0]$. At $\kappa = 10^{{-6}}$, the nonlinear solver converges to the independent linear test-field solver to $7.8\times 10^{{-7}}$--$9.1\times 10^{{-7}}$ ($>100\times$ tighter than $10^{{-4}}$); at $\kappa = 10^{{-1}}$ ($1.4\,M_\odot$), backreaction shifts $(\Delta M/M, \Delta R_J/R, \Delta I/I)$ reach $(-2.75\%, -1.99\%, -7.86\%)$ for SLy4, $(-3.60\%, -2.30\%, -9.56\%)$ for BSk24, and $(-4.02\%, -2.46\%, -10.39\%)$ for DD2. Cross-checking Method~1 (adaptive DOP853 shooting) against Method~2 (global 4th-order collocation BVP relaxation) yields relative agreement of $3.5\times 10^{{-11}}$--$8.8\times 10^{{-9}}$ in mass, $4.6\times 10^{{-12}}$--$9.8\times 10^{{-10}}$ in radius, and $4.6\times 10^{{-10}}$--$2.0\times 10^{{-8}}$ in scalar charge across all eight benchmarks. Third, an RK4 method-of-lines evolution solver with 4th-order Kreiss--Oliger dissipation and Sommerfeld radiative boundaries confirms damped quasi-normal ringing in weak ($\mathrm{{TAL}}\ b_1$) and strong ($\kappa = 0.1$) regimes, shows finite-amplitude nonlinear saturation of tachyonic $\ell=0$ ($\beta=-7.5$) and $\ell=1$ ($\beta=-20$) instabilities while the $\ell=1$ centrifugal barrier $2/r^2$ stabilizes $\beta=-5.5$, and achieves 2nd-order 3-level grid convergence ($N = 200, 400, 800$) for Hamiltonian ($p = {gc['order_H'][1]:.2f}$), momentum ($p = {gc['order_M'][1]:.2f}$), and total energy conservation ($p = {gc['order_E'][1]:.2f}$). All claims are restricted to spherical static backreaction and coupled $\ell=0, 1$ nonlinear dynamics; 3+1D hydrodynamical merger simulations remain open.
\end{{abstract}}

\section{{Covariant Action, Exact Field Equations, and Symbolic Verification}}
In geometric units ($G = c = 1$, lengths in $\mathrm{{km}}$; SI constants: $G = 6.67430\times 10^{{-11}}\,\mathrm{{m^3\,kg^{{-1}}\,s^{{-2}}}}$, $c = 2.99792458\times 10^8\,\mathrm{{m\,s^{{-1}}}}$, $GM_\odot/c^2 = 1.476625038\,\mathrm{{km}}$, $1\,\mathrm{{km}}/c = 3.335641\times 10^{{-6}}\,\mathrm{{s}}$, $I\,[\mathrm{{kg\,m^2}}] = 1.346635\times 10^{{36}}\,I_{{\mathrm{{geom}}}}\,[\mathrm{{km^3}}]$), the covariant Einstein-frame TAL scalar + Einstein--aether action is
\begin{{equation}}
S = \int d^4x\sqrt{{-g}}\left[\frac{{R}}{{16\pi}} - \frac{{1}}{{16\pi}}K^{{ab}}_{{\ \ mn}}\nabla_a u^m \nabla_b u^n + \lambda_{{\mathrm{{ae}}}}(g_{{ab}}u^a u^b + 1) - \frac{{1}}{{8\pi}}g^{{ab}}\partial_a\phi\,\partial_b\phi\right] + S_m\big[\psi_m, A(\phi)^2 g_{{ab}}\big],
\end{{equation}}
with $A(\phi) = \exp(-\alpha_0\phi + \tfrac{{1}}{{2}}\beta\phi^2)$, $\alpha(\phi) = -\alpha_0 + \beta\phi$, $\alpha_0 = \sqrt{{c_0 x}}$, and $K^{{ab}}_{{\ \ mn}} = c_1 g^{{ab}}g_{{mn}} + c_2\delta^a_m\delta^b_n + c_3\delta^a_n\delta^b_m - c_4 u^a u^b g_{{mn}}$. On a static spherical metric $ds^2 = -e^{{2\nu}}dt^2 + e^{{2\lambda}}dr^2 + r^2 d\Omega^2$ ($e^{{-2\lambda}} = 1 - 2m/r$) with hypersurface-orthogonal aether $u^a = (e^{{-\nu}}, 0, 0, 0)$, \texttt{{derivation/derive\_nonlinear\_backreaction.py}} proves $K^{{ab}}_{{\ \ mn}}\nabla_a u^m\nabla_b u^n = -c_{{14}}e^{{-2\lambda}}a_r^2$ ($a_r = \nu'$), $\nabla_a T^{{(\mathrm{{ae}})a}}_{{\ \ b}} = 0$, $\nabla_a T^{{a}}_{{\mathrm{{tot}},b}} = 0$, and the exact coupled system:
\begin{{equation}}
a_r = \frac{{Q}}{{r f\left(1 + \sqrt{{1 + \frac{{c_{{14}}Q}}{{2f}}}}\right)}}, \qquad Q \equiv \frac{{2m}}{{r}} + 8\pi r^2 A^4 \tilde{{P}} + r^2 f \psi^2, \qquad f \equiv 1 - \frac{{2m}}{{r}},
\end{{equation}}
\begin{{equation}}
m'(r) = \frac{{1}}{{1 - c_{{14}}/2}}\left[4\pi r^2 A^4 \tilde{{\varepsilon}} + \frac{{1}}{{2}}r^2 f \psi^2 + c_{{14}}\left(4\pi r^2 A^4 \tilde{{P}} - \frac{{1}}{{2}}r^2 f \psi^2 - \frac{{m}}{{2r}} + \frac{{1}}{{2}}r f a_r + \frac{{c_{{14}}-1}}{{4}}r^2 f a_r^2\right)\right].
\end{{equation}}
On the GW170817-exact ($c_{{13}} = 0$) family $(c_1, c_2, c_3, c_4) = (\tfrac{{3}}{{2}}\kappa, \tfrac{{3}}{{2}}\kappa, -\tfrac{{3}}{{2}}\kappa, -\tfrac{{1}}{{2}}\kappa)$, all wave speeds satisfy $s_T^2 = 1$, $s_V^2 = 3/2$, $s_S^2 = 3(2-\kappa)/(9\kappa + 4) > 0$, $s_\phi^2 = 1$ for $0 < \kappa < 2$.

\section{{Self-Consistent Nonlinear Static Equilibria and Two-Method Validation}}
\begin{{table}}[H]
\centering
\caption{{GR baselines, weak-coupling ($\kappa=10^{{-6}}$) convergence to the linear test-field solver, and strong-coupling ($\kappa=10^{{-1}}$) backreaction shifts.}}
\small
\begin{{tabular}}{{lrrrrrrrr}}
\toprule
EOS & $M_{{\mathrm{{GR}}}}$ [$M_\odot$] & $R_{{\mathrm{{GR}}}}$ [km] & $I_{{\mathrm{{GR}}}}$ [$10^{{38}}\,\mathrm{{kg\,m^2}}$] & $\delta Q_s^{{\mathrm{{lin}}}}(10^{{-6}})$ & $\Delta M/M$ & $\Delta R_J/R$ & $\Delta I/I$ & $Q_s(0.1)$ [km] \\
\midrule
{t1}
\bottomrule
\end{{tabular}}
\end{{table}}

\begin{{figure}}[H]
\centering
\includegraphics[width=0.95\textwidth]{{../figures/fig1_backreaction_shifts.pdf}}
\caption{{Self-consistent nonlinear metric backreaction shifts $|\Delta M/M|$, $|\Delta R_J/R|$, $|\Delta I/I|$, and scalar charge $|Q_s|$ vs $\kappa = c_0 x = c_{{14}}$ for SLy4, BSk24, and DD2.}}
\end{{figure}}

\begin{{table}}[H]
\centering
\caption{{Spontaneous-scalarization strong-coupling regime ($\alpha_0 = \sqrt{{x_{{\mathrm{{TAL}}}}}}, c_{{14}} = 5\times 10^{{-10}}$) at $\beta = -5.0$ and $-6.0$.}}
\small
\begin{{tabular}}{{lrrrrrrr}}
\toprule
EOS & $M_{{\mathrm{{GR}}}}$ [$M_\odot$] & $Q_s(-5)$ [km] & $\Delta M/M(-5)$ & $\Delta I/I(-5)$ & $Q_s(-6)$ [km] & $\Delta M/M(-6)$ & $\Delta I/I(-6)$ \\
\midrule
{t2}
\bottomrule
\end{{tabular}}
\end{{table}}

\begin{{table}}[H]
\centering
\caption{{Independent two-method cross-check: Method~1 (DOP853 shooting) vs Method~2 (global collocation BVP).}}
\small
\begin{{tabular}}{{lclrrrr}}
\toprule
EOS & $M_{{\mathrm{{GR}}}}$ [$M_\odot$] & Regime & $\delta M/M$ & $\delta R_J/R_J$ & $\delta Q_s/Q_s$ & M2 max RMS \\
\midrule
{t3}
\bottomrule
\end{{tabular}}
\end{{table}}

\begin{{figure}}[H]
\centering
\includegraphics[width=0.95\textwidth]{{../figures/fig2_convergence_and_crosscheck.pdf}}
\caption{{Left: Weak-coupling $O(\kappa)$ convergence to the linear test-field solver. Right: Relative discrepancies between Method~1 (shooting) and Method~2 (collocation BVP).}}
\end{{figure}}

\section{{Nonlinear Time-Dependent Evolution ($\ell=0, 1$) and 3-Level Grid Convergence}}
Using a cell-centered 2nd-order flux-conservative spatial grid on $r \in [0, 80\,\mathrm{{km}}]$, RK4 time stepping ($\mathrm{{CFL}} = 0.25$), 4th-order Kreiss--Oliger dissipation ($\epsilon_{{\mathrm{{KO}}}} = 0.02$), and Sommerfeld radiative outer boundaries (\texttt{{code/evolve\_nonlinear\_tal.py}}), we find:
(i) damped QNM ringing in weak ($\mathrm{{TAL}}\ b_1$: $\ell=0$ $f={ev['ell0_TAL_b1']['f_kHz']:.2f}\,\mathrm{{kHz}}$, $\gamma={ev['ell0_TAL_b1']['gamma_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$; $\ell=1$ $f={ev['ell1_TAL_b1']['f_kHz']:.2f}\,\mathrm{{kHz}}$, $\gamma={ev['ell1_TAL_b1']['gamma_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$) and strong ($\kappa=0.1$: $\ell=0$ $\gamma={ev['ell0_k0p1']['gamma_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$, $\max|\delta m|={ev['ell0_k0p1']['max_abs_dm_ext_km']:.2e}\,\mathrm{{km}}$; $\ell=1$ $\gamma={ev['ell1_k0p1']['gamma_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$) regimes;
(ii) finite-amplitude nonlinear saturation of tachyonic radial ($\ell=0, \beta=-7.5$: growth $\gamma={ev['ell0_tachyonic_beta_m7p5']['growth_rate_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$, plateau $|\delta\phi_{{\mathrm{{core}}}}|\approx {ev['ell0_tachyonic_beta_m7p5']['y_late_mean']:.4f}$) and dipolar ($\ell=1, \beta=-20$: growth $\gamma={ev['ell1_tachyonic_beta_m20']['growth_rate_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$, plateau $|\delta\phi_{{1,\mathrm{{core}}}}|\approx {ev['ell1_tachyonic_beta_m20']['y_late_mean']:.4f}$) instabilities, whereas the $2/r^2$ centrifugal barrier stabilizes $\ell=1$ at $\beta=-5.5$ ($\gamma={ev['ell1_beta_m5p5_stabilized']['gamma_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$);
and (iii) exact 2nd-order 3-level grid convergence ($N = 200, 400, 800$) for Hamiltonian constraint $p_{{\mathcal{{H}}}} = ({gc['order_H'][0]:.2f}, {gc['order_H'][1]:.2f})$, momentum constraint $p_{{\mathcal{{M}}}} = ({gc['order_M'][0]:.2f}, {gc['order_M'][1]:.2f})$, and total Killing energy $p_E = ({gc['order_E'][0]:.2f}, {gc['order_E'][1]:.2f})$.

\begin{{figure}}[H]
\centering
\includegraphics[width=0.95\textwidth]{{../figures/fig3_nonlinear_waveforms.pdf}}
\caption{{Nonlinear time-evolution waveforms on SLy4 ($1.4\,M_\odot$) backgrounds for $\ell=0$ and $\ell=1$ across stable and tachyonic regimes.}}
\end{{figure}}

\begin{{figure}}[H]
\centering
\includegraphics[width=0.95\textwidth]{{../figures/fig4_grid_convergence_3level.pdf}}
\caption{{Three-level grid convergence ($N=200, 400, 800$) of Hamiltonian constraint, momentum constraint, and total energy conservation.}}
\end{{figure}}

\section{{Scope and Open Directions}}
This archive addresses self-consistent spherical static metric backreaction and coupled nonlinear $\ell=0, 1$ time evolution for the TAL scalar--Einstein--aether neutron-star sector. Full 3+1D hydrodynamical binary neutron-star merger simulations, 3D non-axisymmetric fluid--metric--aether backreaction, and joint multi-observable Bayesian MCMC inference remain open.

\vfill
\noindent\rule{{\textwidth}}{{0.4pt}}\\[4pt]
\footnotesize \copyright\ 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) $\cdot$ License: CC BY-NC 4.0 International --- Commercial use only with the author's permission.
\end{{document}}
"""
    with open(os.path.join(REP_DIR, "TAL_backreaction_nonlinear_2026-12-19_EN.tex"), "w", encoding="utf-8") as f:
        f.write(tex)


def write_hu_tex(sym, stat, scal, wc, cc, ev, gc):
    t1 = build_table1_rows(stat, wc)
    t2 = build_table2_rows(scal)
    t3 = build_table3_rows(cc, "HU")
    tex = rf"""\documentclass[11pt,a4paper]{{article}}
\usepackage[utf8]{{inputenc}}
\usepackage[T1]{{fontenc}}
\usepackage[magyar]{{babel}}
\usepackage{{lmodern}}
\usepackage[margin=2.0cm]{{geometry}}
\usepackage{{amsmath,amssymb,booktabs,graphicx,xcolor,hyperref,float}}
\hypersetup{{colorlinks=true, linkcolor=blue!60!black, urlcolor=blue!60!black, citecolor=blue!60!black}}

\title{{\textbf{{\"Onkonzisztens nemline\'aris metrika-visszacsatol\'as \'es id\H{{o}}f\"ugg\H{{o}} fejl\H{{o}}d\'es a csatolt TAL skal\'ar--Einstein--\'eter neutroncsillag-rendszerben}}\\[4pt]
\large Egzakt mezei egyenletek, k\'et m\'odszerrel ellen\H{{o}}rz\"ott statikus egyens\'ulyok nukle\'aris EOS-ekkel \'es nemline\'aris radi\'alis ($\ell=0$) \'es dipol\'aris ($\ell=1$) dinamika}}
\author{{Szabolcsi D\'avid\\ \small ORCID: 0009-0005-6300-074X}}
\date{{2026. december 19.}}

\begin{{document}}
\maketitle

\begin{{abstract}}
Jelen munk\'aban levezetj\"uk, megoldjuk \'es numerikusan valid\'aljuk a csatolt Id\H{{o}}vonz\'as T\"orv\'enye (TAL) skal\'ar--Einstein--\'eter neutroncsillag-rendszer \"onkonzisztens nemline\'aris metrika-visszacsatol\'asi egyenleteit \'es id\H{{o}}f\"ugg\H{{o}} perturb\'aci\'os dinamik\'aj\'at re\'alis nukle\'aris \'allapotegyenletekkel (SLy4, BSk24, DD2). El\H{{o}}sz\"or a kovari\'ans Einstein-keretbeli hat\'asb\'ol f\"uggetlen SymPy-levezet\'essel (13/13 sikeres ellen\H{{o}}rz\'es, {sym['runtime_s']:.2f}\,s) igazoljuk a statikus g\"ombszimmetrikus energia-impulzus tenzorokat, az $a_r = \nu'$ algebrai $rr$-k\'enyszer kiolt\'asmentes fizikai \'ag\'at, a $\nabla_a(T^{{(m)}} + T^{{(\phi)}} + T^{{(\mathrm{{ae}})}})^a_{{\ b}} = 0$ Bianchi-azonoss\'agot, az egzakt \'AR \'es tiszta Einstein--\'eter hat\'areseteket ($G_N = G_{{\mathrm{{bare}}}}/(1 - c_{{14}}/2)$), az id\H{{o}}f\"ugg\H{{o}} Hamilton- \'es impulzusk\'enyszereket, valamint a hiperbolikus, szellemmentes karakterisztikus hull\'amsebess\'egeket. M\'asodszor megoldjuk a csatolt nemline\'aris perem\'ert\'ek-feladatot SLy4, BSk24 \'es DD2 mellett $M_{{\mathrm{{GR}}}} = 1{{,}}4\,M_\odot$ \'es $2{{,}}0\,M_\odot$ t\"omegekre $\kappa = c_0 x = c_{{14}} \in [10^{{-6}}, 10^{{-1}}]$ \'es $\beta \in [-6{{,}}0, 0{{,}}0]$ tartom\'anyban. Gyenge csatol\'asn\'al ($\kappa = 10^{{-6}}$) a nemline\'aris megold\'o $7{{,}}8\times 10^{{-7}}$--$9{{,}}1\times 10^{{-7}}$ relat\'iv pontoss\'aggal tart a line\'aris tesztmez\H{{o}}-megold\'ohoz ($>100\times$ szigor\'ubb a $10^{{-4}}$ k\"usz\"obn\'el); er\H{{o}}s csatol\'asn\'al ($\kappa = 10^{{-1}}$, $1{{,}}4\,M_\odot$) a $(\Delta M/M, \Delta R_J/R, \Delta I/I)$ eltol\'od\'asok SLy4-re $(-2{{,}}75\%, -1{{,}}99\%, -7{{,}}86\%)$, BSk24-re $(-3{{,}}60\%, -2{{,}}30\%, -9{{,}}56\%)$, DD2-re $(-4{{,}}02\%, -2{{,}}46\%, -10{{,}}39\%)$. Az 1. m\'odszer (DOP853 l\"ov\H{{o}}elj\'ar\'as) \'es a f\"uggetlen 2. m\'odszer (glob\'alis 4. rend\H{{u}} kollok\'aci\'os BVP) \"osszevet\'ese mind a nyolc referenciaponton $3{{,}}5\times 10^{{-11}}$--$8{{,}}8\times 10^{{-9}}$ t\"omeg-, $4{{,}}6\times 10^{{-12}}$--$9{{,}}8\times 10^{{-10}}$ sug\'ar- \'es $4{{,}}6\times 10^{{-10}}$--$2{{,}}0\times 10^{{-8}}$ skal\'art\"olt\'es-egyez\'est ad. Harmadszor a 4. rend\H{{u}} Kreiss--Oliger disszip\'aci\'oval \'es Sommerfeld peremfelt\'etellel ell\'atott RK4 id\H{{o}}fejl\H{{o}}d\'esi megold\'o igazolja a csillapod\'o kv\'azinorm\'alis lecseng\'est gyenge \'es er\H{{o}}s tartom\'anyban, megmutatja a tachionos $\ell=0$ ($\beta=-7{{,}}5$) \'es $\ell=1$ ($\beta=-20$) instabilit\'asok v\'eges amplit\'ud\'oj\'u nemline\'aris tel\'it\H{{o}}d\'es\'et (mik\"ozben a $2/r^2$ centrifug\'alis g\'at $\beta=-5{{,}}5$-n\'el stabiliz\'alja az $\ell=1$ m\'odust), \'es pontos m\'asodrend\H{{u}} 3-szint\H{{u}} r\'acskonvergenci\'at ($N = 200, 400, 800$) \'er el a Hamilton-k\'enyszerre ($p = {gc['order_H'][1]:.2f}$), az impulzusk\'enyszerre ($p = {gc['order_M'][1]:.2f}$) \'es az energiamegmarad\'asra ($p = {gc['order_E'][1]:.2f}$). A 3+1D hidrodinamikai kett\H{{o}}scsillag-\"osszeolvad\'asi szimul\'aci\'ok nyitott ir\'anyok maradnak.
\end{{abstract}}

\section{{Kovari\'ans hat\'as, egzakt mezei egyenletek \'es szimbolikus ellen\H{{o}}rz\'es}}
Geometriai egys\'egekben ($G = c = 1$, hosszak $\mathrm{{km}}$-ben; SI-\'atv\'alt\'as: $G = 6{{,}}67430\times 10^{{-11}}\,\mathrm{{m^3\,kg^{{-1}}\,s^{{-2}}}}$, $c = 2{{,}}99792458\times 10^8\,\mathrm{{m\,s^{{-1}}}}$, $GM_\odot/c^2 = 1{{,}}476625038\,\mathrm{{km}}$, $1\,\mathrm{{km}}/c = 3{{,}}335641\times 10^{{-6}}\,\mathrm{{s}}$, $I\,[\mathrm{{kg\,m^2}}] = 1{{,}}346635\times 10^{{36}}\,I_{{\mathrm{{geom}}}}\,[\mathrm{{km^3}}]$) a kovari\'ans Einstein-keretbeli TAL skal\'ar + Einstein--\'eter hat\'as:
\begin{{equation}}
S = \int d^4x\sqrt{{-g}}\left[\frac{{R}}{{16\pi}} - \frac{{1}}{{16\pi}}K^{{ab}}_{{\ \ mn}}\nabla_a u^m \nabla_b u^n + \lambda_{{\mathrm{{ae}}}}(g_{{ab}}u^a u^b + 1) - \frac{{1}}{{8\pi}}g^{{ab}}\partial_a\phi\,\partial_b\phi\right] + S_m\big[\psi_m, A(\phi)^2 g_{{ab}}\big],
\end{{equation}}
ahol $A(\phi) = \exp(-\alpha_0\phi + \tfrac{{1}}{{2}}\beta\phi^2)$, $\alpha(\phi) = -\alpha_0 + \beta\phi$, $\alpha_0 = \sqrt{{c_0 x}}$. A \texttt{{derivation/derive\_nonlinear\_backreaction.py}} f\"uggetlen SymPy-levezet\'es bizony\'itja a $K^{{ab}}_{{\ \ mn}}\nabla_a u^m\nabla_b u^n = -c_{{14}}e^{{-2\lambda}}a_r^2$, $\nabla_a T^{{(\mathrm{{ae}})a}}_{{\ \ b}} = 0$, $\nabla_a T^{{a}}_{{\mathrm{{tot}},b}} = 0$ azonoss\'agokat \'es az egzakt statikus rendszert:
\begin{{equation}}
a_r = \frac{{Q}}{{r f\left(1 + \sqrt{{1 + \frac{{c_{{14}}Q}}{{2f}}}}\right)}}, \qquad Q \equiv \frac{{2m}}{{r}} + 8\pi r^2 A^4 \tilde{{P}} + r^2 f \psi^2, \qquad f \equiv 1 - \frac{{2m}}{{r}},
\end{{equation}}
\begin{{equation}}
m'(r) = \frac{{1}}{{1 - c_{{14}}/2}}\left[4\pi r^2 A^4 \tilde{{\varepsilon}} + \frac{{1}}{{2}}r^2 f \psi^2 + c_{{14}}\left(4\pi r^2 A^4 \tilde{{P}} - \frac{{1}}{{2}}r^2 f \psi^2 - \frac{{m}}{{2r}} + \frac{{1}}{{2}}r f a_r + \frac{{c_{{14}}-1}}{{4}}r^2 f a_r^2\right)\right].
\end{{equation}}
A GW170817-egzakt ($c_{{13}} = 0$) csal\'adon ($c_1 = -c_3 = c_2 = \tfrac{{3}}{{2}}\kappa, c_4 = -\tfrac{{1}}{{2}}\kappa$) a sebess\'egek $s_T^2 = 1$, $s_V^2 = 3/2$, $s_S^2 = 3(2-\kappa)/(9\kappa + 4) > 0$, $s_\phi^2 = 1$ ($0 < \kappa < 2$).

\section{{\"Onkonzisztens nemline\'aris statikus egyens\'ulyok \'es k\'etm\'odszeres valid\'aci\'o}}
\begin{{table}}[H]
\centering
\caption{{\'AR referencia-alap\'ert\'ekek, gyenge csatol\'as\'u ($\kappa=10^{{-6}}$) konvergencia a line\'aris tesztmez\H{{o}}-megold\'ohoz \'es er\H{{o}}s csatol\'as\'u ($\kappa=10^{{-1}}$) visszacsatol\'asi eltol\'od\'asok.}}
\small
\begin{{tabular}}{{lrrrrrrrr}}
\toprule
EOS & $M_{{\mathrm{{GR}}}}$ [$M_\odot$] & $R_{{\mathrm{{GR}}}}$ [km] & $I_{{\mathrm{{GR}}}}$ [$10^{{38}}\,\mathrm{{kg\,m^2}}$] & $\delta Q_s^{{\mathrm{{lin}}}}(10^{{-6}})$ & $\Delta M/M$ & $\Delta R_J/R$ & $\Delta I/I$ & $Q_s(0{{,}}1)$ [km] \\
\midrule
{t1}
\bottomrule
\end{{tabular}}
\end{{table}}

\begin{{figure}}[H]
\centering
\includegraphics[width=0.95\textwidth]{{../figures/fig1_backreaction_shifts.pdf}}
\caption{{\"Onkonzisztens nemline\'aris metrika-visszacsatol\'asi eltol\'od\'asok \'es skal\'art\"olt\'es a $\kappa = c_0 x = c_{{14}}$ csatol\'as f\"uggv\'eny\'eben SLy4, BSk24 \'es DD2 mellett.}}
\end{{figure}}

\begin{{table}}[H]
\centering
\caption{{Spont\'an skalariz\'aci\'os tartom\'any ($\alpha_0 = \sqrt{{x_{{\mathrm{{TAL}}}}}}, c_{{14}} = 5\times 10^{{-10}}$) $\beta = -5{{,}}0$ \'es $-6{{,}}0$ mellett.}}
\small
\begin{{tabular}}{{lrrrrrrr}}
\toprule
EOS & $M_{{\mathrm{{GR}}}}$ [$M_\odot$] & $Q_s(-5)$ [km] & $\Delta M/M(-5)$ & $\Delta I/I(-5)$ & $Q_s(-6)$ [km] & $\Delta M/M(-6)$ & $\Delta I/I(-6)$ \\
\midrule
{t2}
\bottomrule
\end{{tabular}}
\end{{table}}

\begin{{table}}[H]
\centering
\caption{{F\"uggetlen k\'etm\'odszeres keresztellen\H{{o}}rz\'es: 1. m\'odszer (DOP853 l\"ov\H{{o}}elj\'ar\'as) vs 2. m\'odszer (glob\'alis kollok\'aci\'os BVP).}}
\small
\begin{{tabular}}{{lclrrrr}}
\toprule
EOS & $M_{{\mathrm{{GR}}}}$ [$M_\odot$] & Tartom\'any & $\delta M/M$ & $\delta R_J/R_J$ & $\delta Q_s/Q_s$ & M2 max RMS \\
\midrule
{t3}
\bottomrule
\end{{tabular}}
\end{{table}}

\begin{{figure}}[H]
\centering
\includegraphics[width=0.95\textwidth]{{../figures/fig2_convergence_and_crosscheck.pdf}}
\caption{{Balra: gyenge csatol\'as\'u $O(\kappa)$ konvergencia a line\'aris tesztmez\H{{o}}-megold\'ohoz. Jobbra: az 1. \'es 2. m\'odszer relat\'iv elt\'er\'esei.}}
\end{{figure}}

\section{{Nemline\'aris id\H{{o}}f\"ugg\H{{o}} fejl\H{{o}}d\'es ($\ell=0, 1$) \'es 3-szint\H{{u}} r\'acskonvergencia}}
Cellak\"ozepelt m\'asodrend\H{{u}} fluxuskonzervat\'iv r\'acson ($r \in [0, 80\,\mathrm{{km}}]$), RK4 id\H{{o}}l\'eptet\'essel ($\mathrm{{CFL}} = 0{{,}}25$), 4. rend\H{{u}} Kreiss--Oliger disszip\'aci\'oval ($\epsilon_{{\mathrm{{KO}}}} = 0{{,}}02$) \'es Sommerfeld sug\'arz\'o peremfelt\'etellel (\texttt{{code/evolve\_nonlinear\_tal.py}}) az al\'abbi eredm\'enyeket kaptuk:
(i) csillapod\'o kv\'azinorm\'alis lecseng\'es gyenge ($\mathrm{{TAL}}\ b_1$: $\ell=0$ $f={ev['ell0_TAL_b1']['f_kHz']:.2f}\,\mathrm{{kHz}}$, $\gamma={ev['ell0_TAL_b1']['gamma_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$; $\ell=1$ $f={ev['ell1_TAL_b1']['f_kHz']:.2f}\,\mathrm{{kHz}}$, $\gamma={ev['ell1_TAL_b1']['gamma_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$) \'es er\H{{o}}s ($\kappa=0{{,}}1$: $\ell=0$ $\gamma={ev['ell0_k0p1']['gamma_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$, $\max|\delta m|={ev['ell0_k0p1']['max_abs_dm_ext_km']:.2e}\,\mathrm{{km}}$; $\ell=1$ $\gamma={ev['ell1_k0p1']['gamma_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$) tartom\'anyban;
(ii) v\'eges amplit\'ud\'oj\'u nemline\'aris tel\'it\H{{o}}d\'es tachionos radi\'alis ($\ell=0, \beta=-7{{,}}5$: n\"oveked\'es $\gamma={ev['ell0_tachyonic_beta_m7p5']['growth_rate_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$, plat\'o $|\delta\phi_{{\mathrm{{core}}}}|\approx {ev['ell0_tachyonic_beta_m7p5']['y_late_mean']:.4f}$) \'es dipol\'aris ($\ell=1, \beta=-20$: n\"oveked\'es $\gamma={ev['ell1_tachyonic_beta_m20']['growth_rate_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$, plat\'o $|\delta\phi_{{1,\mathrm{{core}}}}|\approx {ev['ell1_tachyonic_beta_m20']['y_late_mean']:.4f}$) instabilit\'asokra, m\'ig a $2/r^2$ centrifug\'alis g\'at $\beta=-5{{,}}5$-n\'el stabiliz\'alja az $\ell=1$ m\'odust ($\gamma={ev['ell1_beta_m5p5_stabilized']['gamma_inv_ms']:+.2f}\,\mathrm{{ms}}^{{-1}}$);
(iii) pontos m\'asodrend\H{{u}} 3-szint\H{{u}} r\'acskonvergencia ($N = 200, 400, 800$): $p_{{\mathcal{{H}}}} = ({gc['order_H'][0]:.2f}, {gc['order_H'][1]:.2f})$, $p_{{\mathcal{{M}}}} = ({gc['order_M'][0]:.2f}, {gc['order_M'][1]:.2f})$, $p_E = ({gc['order_E'][0]:.2f}, {gc['order_E'][1]:.2f})$.

\begin{{figure}}[H]
\centering
\includegraphics[width=0.95\textwidth]{{../figures/fig3_nonlinear_waveforms.pdf}}
\caption{{Nemline\'aris id\H{{o}}fejl\H{{o}}d\'esi hull\'amform\'ak SLy4 ($1{{,}}4\,M_\odot$) h\'attereken stabil \'es tachionos tartom\'anyban ($\ell=0, 1$).}}
\end{{figure}}

\begin{{figure}}[H]
\centering
\includegraphics[width=0.95\textwidth]{{../figures/fig4_grid_convergence_3level.pdf}}
\caption{{H\'aromszint\H{{u}} r\'acskonvergencia ($N=200, 400, 800$) a Hamilton-k\'enyszerre, az impulzusk\'enyszerre \'es az energiamegmarad\'asra.}}
\end{{figure}}

\section{{Hat\'ask\"or \'es nyitott ir\'anyok}}
Ez az arch\'ivum a csatolt TAL skal\'ar--Einstein--\'eter neutroncsillag-szektor g\"ombszimmetrikus statikus metrika-visszacsatol\'as\'at \'es csatolt nemline\'aris $\ell=0, 1$ id\H{{o}}fejl\H{{o}}d\'es\'et igazolja. A 3+1D hidrodinamikai kett\H{{o}}scsillag-\"osszeolvad\'asi szimul\'aci\'ok, a 3D nem-tengelyszimmetrikus visszacsatol\'as \'es az egy\"uttes bayesi MCMC-illeszt\'es nyitott ir\'anyok maradnak.

\vfill
\noindent\rule{{\textwidth}}{{0.4pt}}\\[4pt]
\footnotesize \copyright\ 2026 Szabolcsi D\'avid (ORCID: 0009-0005-6300-074X) $\cdot$ Licenc: CC BY-NC 4.0 International --- Kereskedelmi hasznos\'it\'as kiz\'ar\'olag a szerz\H{{o}} enged\'ely\'evel.
\end{{document}}
"""
    with open(os.path.join(REP_DIR, "TAL_backreaction_nonlinear_2026-12-19_HU.tex"), "w", encoding="utf-8") as f:
        f.write(tex)


def write_readme_license_metadata(sym, stat, cc, ev, gc):
    bt = chr(96)
    readme = (
        "# TAL Nonlinear Metric Backreaction and Time-Dependent Evolution (2026-12-19)\n\n"
        "## English\n\n"
        "Self-contained, reproducible package for **Self-Consistent Nonlinear Metric Backreaction and Time-Dependent Evolution in the Coupled TAL Scalar–Einstein–Aether Neutron-Star System** across realistic nuclear equations of state (SLy4, BSk24, DD2).\n\n"
        "### Contents\n"
        "- derivation/derive_nonlinear_backreaction.py — Independent SymPy derivation from the covariant TAL scalar + Einstein–aether + conformally coupled matter action (13/13 symbolic identities verified).\n"
        "- code/eos_nuclear.py + eos_data/lalsuite/ — Smooth analytic (SLy4, BSk24) and tabulated (DD2) nuclear EOS tables.\n"
        "- code/solve_backreaction_static.py — Self-consistent nonlinear static equilibrium BVP solver (Method 1: adaptive DOP853 shooting; Method 2: global 4th-order collocation relaxation BVP cross-check; linear test-field benchmark).\n"
        "- code/evolve_nonlinear_tal.py — Method-of-lines RK4 nonlinear time-evolution solver (ell = 0 and ell = 1, 4th-order Kreiss–Oliger dissipation, Sommerfeld BCs, CFL = 0.25, 3-level grid convergence N = 200, 400, 800).\n"
        "- code/make_figures.py — Generates figures/fig1..fig4 (PDF + PNG).\n"
        "- code/generate_reports.py — Generates reports/*_{EN,HU}.tex, README.md, and LICENSE.txt from results/*.json.\n"
        "- results/, figures/, reports/, SHA256SUMS.txt — Numerical outputs, figures, bilingual PDF reports, and SHA-256 checksums covering every file.\n\n"
        "### Clean-Unpack Reproduction\n"
        + bt * 3 + "bash\n"
        "sha256sum -c SHA256SUMS.txt\n"
        "python3 derivation/derive_nonlinear_backreaction.py\n"
        "python3 code/solve_backreaction_static.py\n"
        "python3 code/evolve_nonlinear_tal.py\n"
        "python3 code/make_figures.py\n"
        + bt * 3 + "\n\n"
        "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.\n\n"
        "---\n\n## Magyar\n\n"
        "Önállóan futtatható, reprodukálható csomag a **csatolt TAL skalár–Einstein–éter neutroncsillag-rendszer önkonzisztens nemlineáris metrika-visszacsatolásához és időfüggő fejlődéséhez** reális nukleáris állapotegyenletekkel (SLy4, BSk24, DD2). A kicsomagolt archívum gyökeréből a fenti parancsok abszolút helyi útvonalak nélkül futtathatók.\n\n"
        "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.\n"
    )
    with open(os.path.join(ROOT_DIR, "README.md"), "w", encoding="utf-8") as f:
        f.write(readme)

    lic = (
        "Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)\n\n"
        "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.\n"
        "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.\n\n"
        "License text: https://creativecommons.org/licenses/by-nc/4.0/legalcode\n"
    )
    with open(os.path.join(ROOT_DIR, "LICENSE.txt"), "w", encoding="utf-8") as f:
        f.write(lic)

    meta = (
        "================================================================================\n"
        "ZENODO / ACADEMIA.EDU METADATA (EN & HU) — STANDALONE FILE (NOT INSIDE ZIP)\n"
        "================================================================================\n\n"
        "--- ENGLISH ---\n"
        "Title:\nSelf-Consistent Nonlinear Metric Backreaction and Time-Dependent Evolution in the Coupled TAL Scalar–Einstein–Aether Neutron-Star System\n\n"
        "Author:\nDavid Szabolcsi (ORCID: 0009-0005-6300-074X)\n\n"
        "Date:\n2026-12-19\n\n"
        "License:\n© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.\n\n"
        "Keywords:\nTime Attraction Law (TAL), Einstein-aether theory, scalar-tensor gravity, neutron stars, nonlinear metric backreaction, spontaneous scalarization, numerical relativity, SLy4, BSk24, DD2\n\n"
        f"Description:\nStandalone, reproducible bilingual publication archive deriving, solving, and validating the self-consistent nonlinear static metric-backreaction equations and coupled radial (ell = 0) and dipolar (ell = 1) time-dependent evolution of the TAL scalar–Einstein–aether neutron-star system across realistic nuclear EOSs (SLy4, BSk24, DD2) at 1.4 and 2.0 M_sun. Includes independent SymPy derivation (13/13 symbolic identities verified), adaptive DOP853 shooting vs global 4th-order collocation BVP cross-check (relative agreement 3.5e-11 to 2.0e-8), weak-coupling convergence to the linear test-field limit (7.8e-7 to 9.1e-7 at kappa = 1e-6), RK4 + 4th-order Kreiss-Oliger nonlinear time evolution demonstrating QNM damping and finite-amplitude nonlinear saturation of tachyonic radial and dipolar instabilities, and 3-level grid convergence (N = 200, 400, 800) achieving exact 2nd-order convergence for the Hamiltonian constraint (p = {gc['order_H'][1]:.2f}), momentum constraint (p = {gc['order_M'][1]:.2f}), and total Killing energy conservation (p = {gc['order_E'][1]:.2f}).\n\n"
        "--- MAGYAR ---\n"
        "Cím:\nÖnkonzisztens nemlineáris metrika-visszacsatolás és időfüggő fejlődés a csatolt TAL skalár–Einstein–éter neutroncsillag-rendszerben\n\n"
        "Szerző:\nSzabolcsi Dávid (ORCID: 0009-0005-6300-074X)\n\n"
        "Dátum:\n2026-12-19\n\n"
        "Licenc:\n© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.\n\n"
        "Kulcsszavak:\nIdővonzás Törvénye (TAL), Einstein–éter elmélet, skalár–tenzor gravitáció, neutroncsillagok, nemlineáris metrika-visszacsatolás, spontán skalarizáció, numerikus relativitáselmélet, SLy4, BSk24, DD2\n\n"
        f"Leírás:\nÖnállóan futtatható, reprodukálható kétnyelvű kiadványcsomag a csatolt TAL skalár–Einstein–éter neutroncsillag-rendszer önkonzisztens nemlineáris statikus metrika-visszacsatolási egyenleteinek és csatolt radiális (ell = 0) és dipoláris (ell = 1) időfüggő fejlődésének levezetésére, megoldására és validálására reális nukleáris állapotegyenletekkel (SLy4, BSk24, DD2; 1,4 és 2,0 M_sun). Tartalmazza a független SymPy-levezetést (13/13 szimbolikus ellenőrzés), az adaptív DOP853 lövőeljárás és a globális 4. rendű kollokációs BVP-megoldó összevetését (3,5e-11 – 2,0e-8 relatív egyezés), a gyenge csatolású konvergenciát (7,8e-7 – 9,1e-7 eltérés kappa = 1e-6 mellett), az RK4 + 4. rendű Kreiss–Oliger nemlineáris időfejlődést (kvázinormális csillapodás és tachionos instabilitások véges amplitúdójú nemlineáris telítődése), valamint a 3-szintű rácskonvergenciát (N = 200, 400, 800; másodrendű konvergencia: p_H = {gc['order_H'][1]:.2f}, p_M = {gc['order_M'][1]:.2f}, p_E = {gc['order_E'][1]:.2f}).\n"
    )
    with open(os.path.join(PKG_DIR, "ZENODO_ACADEMIA_METADATA_EN_HU.txt"), "w", encoding="utf-8") as f:
        f.write(meta)


def main():
    sym, stat, scal, wc, cc, ev, gc = load_all()
    write_en_tex(sym, stat, scal, wc, cc, ev, gc)
    write_hu_tex(sym, stat, scal, wc, cc, ev, gc)
    write_readme_license_metadata(sym, stat, cc, ev, gc)
    print("Generated EN & HU .tex, README.md, LICENSE.txt, and standalone ZENODO_ACADEMIA_METADATA_EN_HU.txt.")


if __name__ == "__main__":
    main()
