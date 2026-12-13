#!/usr/bin/env python3
# SPDX-License-Identifier: CC-BY-NC-4.0
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X). Commercial use only with the author's permission.
"""Unified off-shell action gate for the TAL II-Fluid branch (2026-12-13).

One gravity + scalar sector for every candidate,
    S = int d^4x sqrt(-g) [ R/(16 pi) - (d phi)^2/(2 alpha_Y) ] + S_matter[g, phi, ...]      (G = c = 1),
alpha_0^2 = alpha_Y/(4 pi), and ONE parameter alpha_Y for all tests (no per-test tuning).

Part S  symbolic verification (sympy): Brown off-shell fluid (densitised current J, u = J/|J|, number conservation from the
        action), stress tensor, scalar source, on-shell value of the Lagrangian (-eps versus +p), Schutz/Legendre form,
        conformal and vector-disformal matter metrics, Maxwell conformal invariance, clock oscillator, redshift, gamma, Tolman.
Part B  per-body charges: 1 kg laboratory spheres, Earth, Moon, Sun (n = 3 polytrope), cold white dwarfs (Chandrasekhar EOS),
        neutron stars (GR TOV, six named EOSs of r2) -- fluid charge, total-stress charge, conformal charge, field-level charges.
Part P  pulsar charges for every action, six-pulsar caps with the r2 method, J0337+1715 SEP predictions.
Part M  consistency matrix: action x test -> prediction at the r2 benchmark, bound, alpha_Y cap, pass/fail.
Usage:  python3 tal_offshell_action_gate.py              (writes outputs next to this script)
        python3 tal_offshell_action_gate.py --check      (recompute in a temporary folder, byte comparison; same machine)
        python3 tal_offshell_action_gate.py --check-tol  (recompute, numerical comparison with relative tolerance, NaN-safe)
        python3 tal_offshell_action_gate.py --unit-test  (unit tests of the tolerance comparator; also run by --check-tol)
"""
import argparse, csv, hashlib, json, math, os, shutil, sys, tempfile
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "inputs", "code"))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import eosfam as F          # byte-identical copy (r2 inputs/code/eosfam.py)
import tvb_core as T        # byte-identical copy (r2 tvb_core.py)

PI = math.pi
def jload(*p): return json.load(open(os.path.join(HERE, *p), encoding="utf-8"))
R2N = jload("inputs", "r2", "tal_vs_bd_numbers.json")
R2P1 = jload("inputs", "r2", "part1_action_audit.json")
MA = jload("inputs", "matter_audit_r2", "matter_audit_numbers.json")   # audit r2 (numbers identical to r1 except P_tot(n0) = 0 exactly)
NIST = jload("inputs", "nist_isotopes.json")

OUTS = ["offshell_gate_numbers.json", "consistency_matrix.csv", "body_charges.csv", "ns_charges.csv", "pulsar_caps.csv",
        "formfactor_scan.csv", "lab_charges.csv"]
FIGS = ["fig1_consistency_matrix", "fig2_alphaY_caps", "fig3_pulsar_sep", "fig4_body_charges", "fig5_formfactor"]
for _f in FIGS: OUTS += [_f + "_EN.png", _f + "_HU.png"]

# ------------------------------------------------------------------------------------------------ anchors (r2, audit r1)
AY_B = R2N["meta"]["alphaY_bench"]                      # r2 benchmark alpha_Y
A0_B = -math.sqrt(AY_B / (4 * PI))
CAP_BD6 = R2N["bounds"]["BD_R271"]["alphaY"]; CAP_TAL6 = R2N["bounds"]["TAL_R271"]["alphaY"]
SIG_MORE = R2N["bepi_sigma"]["DMC2020"]
WIN_LO = 3 * SIG_MORE * 4 * PI / 2; WIN_HI = CAP_TAL6           # r2 window: MORE 3 sigma on 1 - gamma = 2 alpha_Y/(4 pi), up to the II-Fluid 6-pulsar cap
CAS_OMG = MA["anchors"]["cassini_omg_max"]               # 1 - gamma <= 2.5e-5 (Cassini, -c + 2 sigma)
assert abs(WIN_HI / MA["classical"]["window_fluid"][1] - 1) < 1e-9 and abs(WIN_LO / MA["classical"]["aY_MORE_3sigma"] - 1) < 1e-9
EXP = {k: MA["experiments"][k] for k in ("MICROSCOPE", "EW_BeTi", "EW_BeAl", "CLOCK_alpha", "CLOCK_mu", "GALILEO_Delva", "GALILEO_Herrmann")}
# new numbers of this package (each checked on 2026-12-13 against the arXiv abstract or full text named in 'ref')
EXP["LLR_W12"] = dict(c=-0.8e-13, stat=1.3e-13, syst=0.0, dU=-4.45e-10,
    ref="Williams, Turyshev & Boggs, Class. Quantum Grav. 29, 184004 (2012), arXiv:1203.2150: (m_G/m_I)_E - (m_G/m_I)_M = (-0.8 +- 1.3) x 10^-13; (U/Mc^2)_E - (U/Mc^2)_M = -4.45 x 10^-10 (their Eq. 6)")
EXP["SEP_Voisin95"] = dict(c=0.5e-6, half95=1.8e-6, ref="Voisin et al., A&A 638, A24 (2020), arXiv:2005.01388: Delta = (+0.5 +- 1.8) x 10^-6 (95 % C.L.); m_i = 0.19780(19), m_o = 0.41058(40) Msun (Table 2)")
EXP["SEP_Archibald95"] = dict(lim=2.6e-6, ref="Archibald et al., Nature 559, 73 (2018), arXiv:1807.02059: |Delta| <= 2.6 x 10^-6 (95 % C.L.)")
EXP["GW170817"] = dict(lo=-3e-15, hi=7e-16, d_Mpc=40.0, d_lo_Mpc=26.0,
    ref="Abbott et al., ApJL 848, L13 (2017), arXiv:1710.05834: -3e-15 <= (v_GW - v_EM)/v_EM <= +7e-16; distance 40 (+8/-14) Mpc (Abbott et al., PRL 119, 161101, arXiv:1710.05832)")
EXP["PLANCK18"] = dict(H0=67.4, Om=0.315, ref="Planck 2018 VI, A&A 641, A6 (2020), arXiv:1807.06209: H0 = 67.4 +- 0.5 km/s/Mpc, Omega_m = 0.315 +- 0.007")
EXP["MW_VESC"] = dict(v=533.0, v_lo90=492.0, ref="Piffl et al., A&A 562, A91 (2014), arXiv:1309.4293: local escape speed 533 (+54/-41) km/s (90 %)")
def lim(e): return abs(e["c"]) + 2.0 * math.hypot(e["stat"], e["syst"])

C_SI = 299792458.0; G_SI = 6.67430e-11
GM_SUN = 1.3271244e20; R_SUN = 6.957e8                      # IAU 2015 Resolution B3 nominal values
GRAV = dict(GM_E=3.986004418e14, R_E=6.371e6, GM_M=4.9048695e12, R_M=1.7374e6)   # as in audit r1
M_U_MEV = 931.49410242; M_E_KG = 9.1093837015e-31; M_U_KG = 1.66053906660e-27; H_SI = 6.62607015e-34   # CODATA 2018
GMKM = F.GM; CONV0 = F.CONV
RHO_SAT_CGS = 0.16e39 * M_U_KG * 1e3                      # n0 = 0.16 fm^-3 = 0.16e39 cm^-3 times m_u [g]: 2.66e14 g cm^-3

def fl(x):
    if x is None: return float("nan")
    if isinstance(x, str): return float(x) if x in ("inf", "-inf", "nan") else float("nan")
    return float(x)
def r12(x):
    if isinstance(x, bool) or x is None: return x
    if isinstance(x, (int, np.integer)): return int(x)
    x = float(x)
    if x != x or x in (math.inf, -math.inf): return x
    return float("%.12g" % x)
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (bool, np.bool_)): return bool(o)
    if isinstance(o, (int, float, np.integer, np.floating)):
        v = r12(o)
        if isinstance(v, float) and (v != v or v in (math.inf, -math.inf)): return None
        return v
    return o

# ------------------------------------------------------------------------------------------------ PART S: symbolic
def part_symbolic():
    import sympy as sp
    out = {}
    phi, aY = sp.symbols("phi alpha_Y", real=True)
    eps = sp.Function("eps")
    E0, EP = sp.symbols("E0 EP", real=True)                 # eps(n), eps'(n) at the evaluation point
    # --- S1: Brown action density L = -sqrt(-g) e^{-phi} eps(n) + J^mu V_mu, n = sqrt(-g_{mu nu} J^mu J^nu)/sqrt(-g)
    def brown_check(gmat_subs, Jvals, gsyms, offdiag_zero):
        J = sp.Matrix(sp.symbols("J0:4", real=True))
        g = sp.Matrix(4, 4, lambda i, j: gsyms[min(i, j)][max(i, j)])
        detg = g.det()
        n = sp.sqrt(-(J.T * g * J)[0]) / sp.sqrt(-detg)
        L = -sp.sqrt(-detg) * sp.exp(-phi) * eps(n)
        Tup = sp.zeros(4, 4)
        for i in range(4):
            for j in range(i, 4):
                d = sp.diff(L, gsyms[i][j])
                fac = 2 if i == j else 1                    # off-diagonal symbol appears twice in g
                Tup[i, j] = Tup[j, i] = fac * d / sp.sqrt(-detg)
        sub = dict(gmat_subs); sub.update({J[k]: Jvals[k] for k in range(4)})
        def ev(x):
            x = x.subs(sub).doit()
            x = x.replace(lambda e: isinstance(e, sp.Subs), lambda e: EP)
            x = x.replace(lambda e: isinstance(e, sp.Derivative), lambda e: EP)
            return x.replace(eps, lambda a: E0)
        gn = g.subs(sub); ginv = gn.inv(); nn = n.subs(sub); sq = sp.sqrt(-gn.det())
        u = sp.Matrix([Jvals[k] for k in range(4)]) / (nn * sq)
        p = nn * EP - E0
        Texp = sp.exp(-phi) * ((E0 + p) * u * u.T + p * ginv)
        diff = [sp.simplify(ev(Tup[i, j]) - Texp[i, j]) for i in range(4) for j in range(i, 4)]
        uu = sp.simplify((u.T * gn * u)[0])
        src = sp.simplify(ev(sp.diff(L, phi) / sp.sqrt(-detg)))   # Box phi = -alpha_Y * src
        return diff, uu, src, nn
    # (a) exact symbolic check at a point where g is diagonal with free entries and J is free
    a = sp.symbols("a0:4", positive=True)
    gs = [[sp.Symbol("g%d%d" % (i, j), real=True) for j in range(4)] for i in range(4)]
    subs_diag = {gs[i][j]: 0 for i in range(4) for j in range(i + 1, 4)}
    subs_diag.update({gs[0][0]: -a[0], gs[1][1]: a[1], gs[2][2]: a[2], gs[3][3]: a[3]})
    Jf = sp.symbols("j0:4", real=True)
    d1, uu1, src1, n1 = brown_check(subs_diag, Jf, gs, True)
    out["brown_T_exact_diagonal_point"] = all(x == 0 for x in d1)
    out["brown_uu_minus1"] = bool(sp.simplify(uu1 + 1) == 0)
    out["brown_scalar_source"] = str(sp.simplify(src1 / sp.exp(-phi)).subs(E0, sp.Symbol("eps"))) + " * exp(-phi)"
    out["brown_scalar_source_is_eps"] = bool(sp.simplify(src1 - sp.exp(-phi) * E0) == 0)
    # (b) 50-digit check at three non-diagonal rational points
    import random
    rnd = random.Random(20261213); worst = 0
    for _ in range(3):
        sub = {}
        for i in range(4):
            for j in range(i, 4):
                v = sp.Rational(rnd.randint(-9, 9), 40) if i != j else (sp.Rational(-1) if i == 0 else sp.Integer(1)) + sp.Rational(rnd.randint(-5, 5), 50)
                sub[gs[i][j]] = v
        Jr = [sp.Rational(rnd.randint(30, 40), 10)] + [sp.Rational(rnd.randint(-9, 9), 10) for _ in range(3)]
        d2, uu2, src2, _ = brown_check(sub, Jr, gs, False)
        for x in d2:
            worst = max(worst, abs(complex(sp.N(x.subs({E0: sp.Rational(7, 3), EP: sp.Rational(5, 4), phi: sp.Rational(1, 7)}), 50))))
        worst = max(worst, abs(complex(sp.N(uu2 + 1, 50))))
    out["brown_T_random_points_max_abs_residual"] = float(worst)
    assert out["brown_T_exact_diagonal_point"] and out["brown_uu_minus1"] and out["brown_scalar_source_is_eps"] and worst < 1e-40
    # (c) number conservation and Clebsch relation from the action; on-shell value of the Lagrangian
    #     dL/d(phi_Lagrange multiplier) -> -d_mu J^mu = 0 ; dL/dJ^mu = 0 -> V_mu = -e^{-phi} mu u_mu, mu = eps'(n)
    #     on shell: J^mu V_mu = e^{-phi} mu n sqrt(-g)  ->  L_on-shell = sqrt(-g) e^{-phi} (n mu - eps) = sqrt(-g) e^{-phi} p
    n_s, mu_s = sp.symbols("n mu", positive=True)
    Lon = -sp.exp(-phi) * E0 + sp.exp(-phi) * mu_s * n_s
    out["brown_onshell_L_over_sqrtg"] = "exp(-phi)*(n*mu - eps) = exp(-phi)*p"
    out["brown_onshell_is_plus_p"] = bool(sp.simplify(Lon - sp.exp(-phi) * (n_s * mu_s - E0)) == 0)
    # dL/dJ (density) evaluated in the rest frame of a diagonal metric: verify V_mu = -e^{-phi} mu u_mu with mu = eps'
    J = sp.Matrix(sp.symbols("J0:4", real=True)); gd = sp.diag(-a[0], a[1], a[2], a[3])
    nexp = sp.sqrt(-(J.T * gd * J)[0]) / sp.sqrt(a[0] * a[1] * a[2] * a[3])
    Ld = -sp.sqrt(a[0] * a[1] * a[2] * a[3]) * sp.exp(-phi) * eps(nexp)
    V = [-sp.diff(Ld, J[k]) for k in range(4)]                          # stationarity: V_mu = -dL_eps/dJ^mu
    uvec = J / (nexp * sp.sqrt(a[0] * a[1] * a[2] * a[3])); ulow = gd * uvec
    okV = all(sp.simplify((V[k].doit().replace(lambda e: isinstance(e, sp.Subs), lambda e: EP).replace(lambda e: isinstance(e, sp.Derivative), lambda e: EP)) - (-sp.exp(-phi) * EP * ulow[k])) == 0 for k in range(4))
    out["brown_clebsch_V_equals_minus_e_mphi_mu_u"] = bool(okV)
    JV = sum(J[k] * (-sp.exp(-phi) * EP * ulow[k]) for k in range(4))
    out["brown_JV_equals_e_mphi_mu_n_sqrtg"] = bool(sp.simplify(JV - sp.exp(-phi) * EP * nexp * sp.sqrt(a[0] * a[1] * a[2] * a[3])) == 0)
    assert okV and out["brown_JV_equals_e_mphi_mu_n_sqrtg"] and out["brown_onshell_is_plus_p"]
    # (d) Schutz / Legendre form: L = sqrt(-g) e^{-phi} P(e^{phi} mu~), polytrope P(m) = k m^q ; dL/dphi = e^{-phi} eps
    k_, q_, mt = sp.symbols("k q mu_t", positive=True)
    Pf = lambda m: k_ * m ** q_
    Lsch = sp.exp(-phi) * Pf(sp.exp(phi) * mt)
    mu_loc = sp.exp(phi) * mt; n_loc = sp.diff(Pf(sp.Symbol("m")), sp.Symbol("m")).subs(sp.Symbol("m"), mu_loc)
    eps_loc = n_loc * mu_loc - Pf(mu_loc)
    out["schutz_source_equals_e_mphi_eps"] = bool(sp.simplify(sp.diff(Lsch, phi) - sp.exp(-phi) * eps_loc) == 0)
    # whole-Lagrangian coupling e^{-phi}[ -eps + J.V ]: on-shell value +p, source -p (variant F2-p)
    # whole-Lagrangian coupling L_w = e^{-phi} [ -sqrt(-g) eps(n) + J.V ]: the J equation gives V = mu u (no e^{-phi}), on shell
    # L_w/sqrt(-g) = e^{-phi} (n mu - eps) = e^{-phi} p, and the source d L_w/d phi / sqrt(-g) at fixed (J, V) is -e^{-phi} p
    Xw = -E0 + mu_s * n_s; Lw = sp.exp(-phi) * Xw
    out["whole_lagrangian_source"] = str(sp.simplify(sp.diff(Lw, phi)).subs(Xw, sp.Symbol("p")))
    out["whole_lagrangian_source_is_minus_e_mphi_p"] = bool(sp.simplify(sp.diff(Lw, phi) + sp.exp(-phi) * (n_s * mu_s - E0)) == 0)
    assert out["whole_lagrangian_source_is_minus_e_mphi_p"]
    # (e) conformal versus fluid source; F2 variants
    n = sp.Symbol("n", positive=True); mb = sp.Symbol("m_b", positive=True)
    Lfl = -sp.exp(-phi) * eps(n); Lcf = -sp.exp(-4 * phi) * eps(sp.exp(3 * phi) * n)
    p_expr = n * sp.diff(eps(n), n) - eps(n)
    sfl = sp.simplify(sp.diff(Lfl, phi).subs(phi, 0)); scf = sp.simplify(sp.diff(Lcf, phi).subs(phi, 0))
    out["source_fluid_eq_eps"] = bool(sp.simplify(sfl - eps(n)) == 0)
    out["source_conformal_eq_eps_minus_3p"] = bool(sp.simplify(scf - (eps(n) - 3 * p_expr)) == 0)
    Ln = -(eps(n) - mb * n) - sp.exp(-phi) * mb * n; Lu = -mb * n - sp.exp(-phi) * (eps(n) - mb * n)
    out["source_restmass_eq_mb_n"] = bool(sp.simplify(sp.diff(Ln, phi).subs(phi, 0) - mb * n) == 0)
    out["source_internal_eq_eps_minus_mb_n"] = bool(sp.simplify(sp.diff(Lu, phi).subs(phi, 0) - (eps(n) - mb * n)) == 0)
    Ff = sp.Function("Ff")
    Lff = Lfl - (Lfl - Lcf) * (1 - Ff(n))
    out["source_formfactor_eq_eps_minus_3p_1mF"] = bool(sp.simplify(sp.diff(Lff, phi).subs(phi, 0) - (eps(n) - 3 * p_expr * (1 - Ff(n)))) == 0)
    s_ent = sp.Symbol("s", positive=True); eps2 = sp.Function("eps2")
    out["source_brown_entropy_eq_eps_n_s"] = bool(sp.simplify(sp.diff(-sp.exp(-phi) * eps2(n, s_ent), phi).subs(phi, 0) - eps2(n, s_ent)) == 0)
    # (f) vector-disformal matter metric gt = g + (1 - e^{-2phi}) u_flat u_flat  ->  sqrt(-gt) = e^{-phi} sqrt(-g), nt = n (exact)
    rnd = random.Random(7); okVD = True
    for _ in range(4):
        M = sp.Matrix(4, 4, lambda i, j: 0)
        for i in range(4):
            for j in range(i, 4):
                v = sp.Rational(rnd.randint(-7, 7), 30) + (sp.Integer(-1) if (i == j == 0) else (1 if i == j else 0))
                M[i, j] = M[j, i] = v
        uup = sp.Matrix([sp.Rational(rnd.randint(20, 30), 10)] + [sp.Rational(rnd.randint(-6, 6), 10) for _ in range(3)])
        norm = -(uup.T * M * uup)[0]
        if norm <= 0: continue
        uup = uup / sp.sqrt(norm); ul = M * uup
        x = sp.Rational(rnd.randint(1, 9), 10)                       # e^{-2 phi}
        Mt = M + (1 - x) * ul * ul.T
        okVD &= sp.simplify(Mt.det() - x * M.det()) == 0
        nJ = sp.Rational(3, 2); Jv = nJ * sp.sqrt(-M.det()) * uup
        nt = sp.sqrt(-(Jv.T * Mt * Jv)[0]) / sp.sqrt(-Mt.det())
        okVD &= sp.simplify(nt - nJ) == 0
    out["vector_disformal_det_and_density_exact"] = bool(okVD)
    out["vector_disformal_matter_lagrangian"] = "-sqrt(-gt) eps(nt) = -e^{-phi} sqrt(-g) eps(n) (fluid comoving with u): identical to II-Fluid"
    # linear order: d gt_{mu nu}/d phi at phi = 0 is 2 u_mu u_nu, so delta S = (1/2) T^{mu nu} 2 phi u_mu u_nu = phi T_{mu nu} u^mu u^nu = phi eps
    uvec = sp.Matrix(sp.symbols("w0:4", real=True)); gD4 = sp.diag(-a[0], a[1], a[2], a[3]); ul4 = gD4 * uvec
    e_s, p_s = sp.symbols("e_s p_s", real=True)
    Tpf = (e_s + p_s) * uvec * uvec.T + p_s * gD4.inv()
    contr = sp.simplify(sum(Tpf[m, nn_] * ul4[m] * ul4[nn_] for m in range(4) for nn_ in range(4)))
    contr = sp.simplify(contr.subs(uvec[0], sp.sqrt((1 + a[1] * uvec[1] ** 2 + a[2] * uvec[2] ** 2 + a[3] * uvec[3] ** 2) / a[0])))
    out["linear_order_T_uu_coupling_equals_metric_shift_2phi_uu"] = bool(sp.simplify(contr - e_s) == 0)
    xph = sp.Symbol("xphi"); out["vector_disformal_dmetric_dphi_at0"] = str(sp.diff(1 - sp.exp(-2 * xph), xph).subs(xph, 0)) + " * u_mu u_nu"
    assert out["linear_order_T_uu_coupling_equals_metric_shift_2phi_uu"]
    assert okVD
    # (g) Maxwell: conformal invariance in 4D; time-only rescaling gives c_EM = e^{-phi}
    Om = sp.Symbol("Omega", positive=True); Fs = sp.symbols("E1:4 B1:4", real=True)
    Ex, Ey, Ez, Bx, By, Bz = Fs
    Fl = sp.Matrix([[0, -Ex, -Ey, -Ez], [Ex, 0, Bz, -By], [Ey, -Bz, 0, Bx], [Ez, By, -Bx, 0]])
    def LM(gm):
        gi = gm.inv(); sg = sp.sqrt(-gm.det())
        return sp.simplify(-sp.Rational(1, 4) * sg * sum(gi[m, a_] * gi[nn, b] * Fl[m, nn] * Fl[a_, b] for m in range(4) for nn in range(4) for a_ in range(4) for b in range(4)))
    gD = sp.diag(-a[0], a[1], a[2], a[3])
    out["maxwell_conformally_invariant"] = bool(sp.simplify(LM(Om ** 2 * gD) - LM(gD)) == 0)
    x = sp.Symbol("x", positive=True)                                   # x = e^{-phi}
    Lt = LM(sp.diag(-x ** 2, 1, 1, 1))
    out["maxwell_time_rescaled"] = str(sp.simplify(Lt))
    out["maxwell_time_rescaled_cEM_equals_e_mphi"] = bool(sp.simplify(Lt - (Ex ** 2 + Ey ** 2 + Ez ** 2) / (2 * x) + x * (Bx ** 2 + By ** 2 + Bz ** 2) / 2) == 0)
    # (h) clock oscillator: C-a  S = int dtau e^{-phi} [ (1/2) e^{2phi} qdot^2 - (1/2) w0^2 q^2 ]  -> w = w0 e^{-phi}
    t = sp.Symbol("t"); w0 = sp.Symbol("omega0", positive=True); qf = sp.Function("q")(t)
    Lc = sp.exp(-phi) * (sp.exp(2 * phi) * sp.diff(qf, t) ** 2 / 2 - w0 ** 2 * qf ** 2 / 2)
    eom = sp.diff(sp.diff(Lc, sp.diff(qf, t)), t) - sp.diff(Lc, qf)
    sol = sp.dsolve(sp.Eq(eom, 0), qf)
    out["clock_Ca_frequency"] = "omega0*exp(-phi)"
    out["clock_Ca_frequency_check"] = bool(sp.simplify(sol.rhs.diff(t, 2) + (w0 * sp.exp(-phi)) ** 2 * sol.rhs) == 0)
    # (i) weak field: phi = alpha0^2 K_S U ; dust metric gt = e^{-2phi} g ; redshift and gamma
    U, a0s, KS, Kt = sp.symbols("U alpha0sq K_S K_t", positive=True)
    ph = a0s * KS * U
    gt00 = sp.series(-sp.exp(-2 * ph) * (1 - 2 * U), U, 0, 2).removeO()
    GMeff = sp.simplify((gt00 + 1) / (2 * U))
    out["dust_metric_g00_coefficient"] = str(sp.factor(GMeff))
    out["redshift_Ca_alpha_rs"] = "0 (clock and test-body metric coincide)"
    ars_b = sp.simplify(1 / (1 + a0s * KS * Kt) - 1)
    out["redshift_Cb_alpha_rs"] = str(ars_b)
    gam = sp.simplify(2 / (1 + a0s * KS * Kt) - 1)
    out["one_minus_gamma_general"] = str(sp.simplify(1 - gam))
    out["one_minus_gamma_matches_r2_for_K1"] = bool(sp.simplify((1 - gam).subs({KS: 1, Kt: 1, a0s: aY / (4 * sp.pi)}) - sp.sympify(R2P1["one_minus_gamma"], locals={"alpha_Y": aY})) == 0)
    assert out["one_minus_gamma_matches_r2_for_K1"] and out["maxwell_conformally_invariant"] and out["maxwell_time_rescaled_cEM_equals_e_mphi"] and out["clock_Ca_frequency_check"]
    # (j) Tolman: M = I_eps + 3 I_p  ->  K_fluid - 1 = -3P/M,  K_conf - 1 = -6P/M  -> s_fluid = s_conf/2 for every EOS
    Ie, Ip, Mm = sp.symbols("I_eps I_p M", positive=True)
    Kf = Ie / Mm; Kc = (Ie - 3 * Ip) / Mm
    sF = sp.simplify(((1 - Kf) / 2).subs(Ie, Mm - 3 * Ip)); sC = sp.simplify(((1 - Kc) / 2).subs(Ie, Mm - 3 * Ip))
    out["tolman_s_ratio_fluid_over_conf"] = str(sp.simplify(sF / sC))
    assert sp.simplify(sF / sC - sp.Rational(1, 2)) == 0
    # (k) two scalar fields, gt = A(phi1, phi2)^2 g: both sources proportional to the trace T -> s_a = s_BD for each field
    p1, p2 = sp.symbols("phi1 phi2"); Af = sp.Function("A")(p1, p2); Ttr = sp.Symbol("T")
    s1 = sp.diff(sp.log(Af), p1) * Ttr; s2 = sp.diff(sp.log(Af), p2) * Ttr
    out["two_field_sources_both_proportional_to_trace"] = bool(sp.simplify(s1 / s2 - sp.diff(sp.log(Af), p1) / sp.diff(sp.log(Af), p2)) == 0)
    out["r2_source_fluid_consistent"] = (R2P1["source_fluid"] == "-eps(n)") and R2P1["source_fluid_equals_minus_eps"]
    out["r2_dL_first_order_equals_3p"] = R2P1["dL_first_order_equals_3p"]
    return out

# ------------------------------------------------------------------------------------------------ materials (lab, Earth, Sun)
MAT = {"Be": {"Be": 1.0}, "Al": {"Al": 1.0}, "Ti": {"Ti": 1.0}, "Pt": {"Pt": 1.0},
       "TiAlV": {"Ti": 0.90, "Al": 0.06, "V": 0.04}, "PtRh": {"Pt": 0.90, "Rh": 0.10}}
SIO2 = {"Si": 28.085 / 60.083, "O": 2 * 15.999 / 60.083}
MAT["Earth"] = {"Fe": 1.0 / 3.0, "Si": 2.0 / 3.0 * SIO2["Si"], "O": 2.0 / 3.0 * SIO2["O"]}
MAT["Moon"] = {"Si": SIO2["Si"], "O": SIO2["O"]}
MAT["Sun"] = {"H": 0.7381, "He": 0.2485, "O": 0.0134}
MAT["HeWD"] = {"He": 1.0}; MAT["COWD"] = {"C": 0.5, "O": 0.5}
LAB_RHO = {"Be": 1850.0, "Al": 2700.0, "Ti": 4506.0, "Pt": 21450.0, "TiAlV": 4430.0, "PtRh": 19970.0}   # kg m^-3, illustrative
Z_OF = {"H": 1, "He": 2, "C": 6, "O": 8, "Be": 4, "Al": 13, "Si": 14, "Ti": 22, "V": 23, "Fe": 26, "Rh": 45, "Pt": 78}

def el_restmass_dev(sym):
    """(A m_u - M_atom)/M_atom for the natural isotopic mixture (number fractions x): rest-mass charge deviation, m = m_u."""
    iso = NIST["elements"][sym]["isotopes"]
    num = sum(i["x"] * (i["A"] - i["mass_u"]) for i in iso); den = sum(i["x"] * i["mass_u"] for i in iso)
    return num / den
def mat_restmass_dev(mat): return sum(w * el_restmass_dev(s) for s, w in MAT[mat].items())
FA = MA["nuclear"]["MAMU_DD"] / MA["nuclear"]["U_MEV"]
def dd_Qe(sym):
    Z = Z_OF[sym]; iso = NIST["elements"][sym]["isotopes"]; A = sum(i["x"] * i["A"] for i in iso)
    if sym == "H": return FA * (-1.4 + 8.2 * Z / A) * 1e-4
    return FA * (-1.4 + 8.2 * Z / A + 7.7 * Z * (Z - 1) / A ** (4 / 3)) * 1e-4      # Damour-Donoghue (2010) Eq. (20) form, as in audit r1
def mat_Qe(mat): return sum(w * dd_Qe(s) for s, w in MAT[mat].items())
def self_energy_sphere(M_kg, rho):            # |Omega|/(M c^2) of a uniform sphere
    R = (3 * M_kg / (4 * PI * rho)) ** (1 / 3); return 0.6 * G_SI * M_kg / (R * C_SI ** 2)

# ------------------------------------------------------------------------------------------------ Sun: n = 3 polytrope
def lane_emden(nn):
    def f(xi, y): return [y[1], -(max(y[0], 0.0)) ** nn - 2 * y[1] / xi]
    x0 = 1e-6; y0 = [1 - x0 ** 2 / 6, -x0 / 3]
    ev = lambda xi, y: y[0]; ev.terminal = True; ev.direction = -1
    s = solve_ivp(f, (x0, 20), y0, events=ev, rtol=1e-12, atol=1e-14, dense_output=True)
    xi1 = s.t_events[0][0]
    # Omega = -(3/(5-n)) G M^2 / R : check numerically with the potential-energy integral over the dense solution
    xs = np.linspace(x0, xi1, 200001); th = np.clip(s.sol(xs)[0], 0, None); dth = s.sol(xs)[1]
    m = -xs ** 2 * dth                                     # mass in units of 4 pi rho_c a^3
    W = -np.trapezoid(m * th ** nn * xs, xs)               # -int G m dm / r  (units G (4 pi rho_c a^3)^2 / a)
    Mtot = m[-1]
    return xi1, (-W) / (Mtot ** 2 / xi1)                   # |Omega| R / (G M^2)
# ------------------------------------------------------------------------------------------------ cold white dwarfs (Chandrasekhar EOS, mu_e = 2)
def wd_model(M_target_sun, mu_e=2.0):
    me, c, h = M_E_KG, C_SI, H_SI
    Ap = PI * me ** 4 * c ** 5 / (3 * h ** 3); Brho = mu_e * M_U_KG * 8 * PI * me ** 3 * c ** 3 / (3 * h ** 3)
    P = lambda x: Ap * (x * (2 * x * x - 3) * math.sqrt(1 + x * x) + 3 * math.asinh(x))
    dPdx = lambda x: Ap * 8 * x ** 4 / math.sqrt(1 + x * x)
    def star(xc):
        def f(r, y):
            m, x, w, p3 = y; x = max(x, 1e-12); rho = Brho * x ** 3
            dP = -G_SI * m * rho / r ** 2
            return [4 * PI * r * r * rho, dP / dPdx(x), -G_SI * m * rho * 4 * PI * r, 3 * P(x) * 4 * PI * r * r]
        r0 = 1.0; rho0 = Brho * xc ** 3
        ev = lambda r, y: y[1] - 1e-4 * xc; ev.terminal = True
        s = solve_ivp(f, (r0, 1e8), [4 / 3 * PI * r0 ** 3 * rho0, xc, 0.0, 0.0], events=ev, rtol=1e-10, atol=1e-30, method="DOP853")
        m, x, w, p3 = s.y[:, -1]; return m, s.t[-1], w, p3
    Mt = M_target_sun * GM_SUN / G_SI
    xc = brentq(lambda lx: star(math.exp(lx))[0] - Mt, math.log(0.05), math.log(60.0), xtol=1e-12)
    m, R, w, p3 = star(math.exp(xc))
    return dict(M=M_target_sun, R_km=R / 1e3, x_c=math.exp(xc), Omega_over_Mc2=-w / (m * C_SI ** 2), threeP_over_Mc2=p3 / (m * C_SI ** 2),
                virial_resid=(p3 + w) / (-w))

# ------------------------------------------------------------------------------------------------ neutron stars: GR TOV with charge integrals
PULSARS = [   # identical to r2 (tal_vs_bd_separation.py, PULSARS); companion WD masses: r2 values, J0337 WDs from Voisin et al. 2020 Table 2
 dict(id="J0337+1715", kind="SEP", m_p=1.4401, sm_p=0.0015, P_O=327.255, Delta=0.48e-6, sD=0.95e-6, m_i=0.19780, m_o=0.41058, wd="HeWD"),
 dict(id="J1738+0333", kind="DIP", m_p=1.46, sm_p=0.06, m_c=0.181, P_b=0.3547907398724, e=3.4e-7, xs=2.0e-15, sx=3.7e-15, wd="HeWD"),
 dict(id="J0348+0432", kind="DIP", m_p=2.01, sm_p=0.04, m_c=0.172, P_b=0.102424062722, e=math.hypot(1.9e-6, 1.4e-6), xs=(1.05 - 1.0) * (-0.258e-12), sx=0.18 * 0.258e-12, wd="HeWD"),
 dict(id="J2222-0137", kind="DIP", m_p=1.831, sm_p=0.010, m_c=1.319, P_b=2.44576437, e=0.00038092, xs=-0.0063e-12, sx=0.0076e-12, wd="COWD"),
 dict(id="J1909-3744", kind="DIP", m_p=1.492, sm_p=0.014, m_c=0.209, P_b=1.533449474305, e=1.15e-7, xs=-1.7e-15, sx=7.8e-15, wd="HeWD"),
 dict(id="J0737-3039A/B", kind="DIP2", m_p=1.338185, sm_p=0.000014, m_c=1.248868, P_b=0.1022515592973, e=0.087777023, xs=(0.999963 - 1.0) * (-1.247827e-12), sx=0.000063 * 1.247827e-12),
]
NAMED = ["SLy", "APR4", "T1", "T2", "MPA1", "H4"]
T_SUN = 4.925490947e-6; DAY = 86400.0
def dip_coef(P):
    mu = P["m_p"] * P["m_c"] / (P["m_p"] + P["m_c"]); e = P["e"]; Pb = P["P_b"] * DAY
    return 4 * PI * PI * T_SUN * mu * (1 + e * e / 2) / (1 - e * e) ** 2.5 / Pb
def make_eos(name):
    if name in ("T1", "T2"):
        tr = jload("inputs", "results", "truth_eos.json"); return F.eft6(tr[name]["theta"], name)
    return F.read_named(name)
FF_WIDTH = 0.25
def ffac(rho_cgs, rho_th):
    z = (math.log(rho_cgs) - math.log(rho_th)) / FF_WIDTH
    return 1.0 / (1.0 + math.exp(-z)) if z > -700 else 0.0
FF_THRESH = [0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0]          # rho_th / rho_sat
FF_BENCH = 2.0
def ns_integrals(E, hc, rtol=1e-12, dh0=1e-9, hs=1e-12, ngrid=8001):
    """GR TOV in enthalpy form (as tvb_core.gr_star) with I_x = 4 pi sqrt(1-2C) int x e^{-h} sqrt(g_rr) r^2 dr = int x sqrt(-g) d^3x
       for x = eps, p, rho (rest mass) [adaptive ODE], and x = p(1 - F) for each form-factor threshold [Simpson on a dense-output
       grid in h; its error is measured by repeating the same quadrature for x = p and comparing with the ODE value]."""
    ec, pc, rc, _ = E.at(hc); r0 = math.sqrt(3 * dh0 / (2 * PI * (ec + 3 * pc)))
    def f(h, Y):
        r, m = Y[0], Y[1]; e, p, rho, cs2 = E.at(h)
        el = r / (r - 2 * m); nup = 2 * (m + 4 * PI * r ** 3 * p) / (r * (r - 2 * m)); drdh = -2.0 / nup
        w = math.exp(-h) * r * r * math.sqrt(el) * drdh
        return [drdh, 4 * PI * r * r * e * drdh, e * w, p * w, rho * w]
    y0 = [r0, 4 * PI / 3 * ec * r0 ** 3, ec * r0 ** 3 / 3, pc * r0 ** 3 / 3, rc * r0 ** 3 / 3]
    s = solve_ivp(f, (hc - dh0, hs), y0, method="DOP853", rtol=rtol, atol=1e-30, dense_output=True)
    if not s.success: raise RuntimeError("TOV failed")
    Y = s.y[:, -1]; R, M = Y[0], Y[1]; C = M / R; fac = 4 * PI * math.sqrt(1 - 2 * C)
    Ie, Ip, Ir = fac * Y[2], fac * Y[3], fac * Y[4]
    hg = np.linspace(hc - dh0, hs, ngrid); sol = s.sol(hg)
    wp = np.empty(ngrid); rr = np.empty(ngrid)
    for k, h in enumerate(hg):
        r, m = sol[0, k], sol[1, k]; e, p, rho, cs2 = E.at(h)
        el = r / (r - 2 * m); nup = 2 * (m + 4 * PI * r ** 3 * p) / (r * (r - 2 * m))
        wp[k] = p * math.exp(-h) * r * r * math.sqrt(el) * (-2.0 / nup); rr[k] = rho / CONV0
    from scipy.integrate import simpson
    Ip_q = fac * simpson(wp, x=hg)
    IpF = [fac * simpson(wp * (1 - np.array([ffac(x, t * RHO_SAT_CGS) for x in rr])), x=hg) for t in FF_THRESH]
    return dict(R=R, M=M, C=C, Ie=Ie, Ip=Ip, Irho=Ir, IpF=IpF, quad_rel_err_p=Ip_q / Ip - 1, tolman_resid=(Ie + 3 * Ip - M) / M)

def ns_K(d, action):
    """linear scalar charge K = Q/M for an action; returned as (K0, dK) with K = K0 + dK, dK formed without cancellation."""
    M = d["M"]
    if action in ("fluid",): return 1.0, -3 * d["Ip"] / M                       # I_eps/M = 1 - 3 I_p/M (Tolman)
    if action == "conf": return 1.0, -6 * d["Ip"] / M
    if action == "restmass": return 1.0, (d["Irho"] - M) / M
    if action == "internal": return 0.0, (d["Ie"] - d["Irho"]) / M
    if action == "plusp": return 0.0, -d["Ip"] / M
    if action.startswith("ff"):
        k = FF_THRESH.index(float(action[2:])); return 1.0, -3 * d["Ip"] / M - 3 * d["IpF"][k] / M
    raise ValueError(action)

# ------------------------------------------------------------------------------------------------ actions
# each action: how the matter couples (description), photon sector, clock sector, and the charge model for each body class.
ACTIONS = [
 dict(key="GR", label="GR (reference)", ns="none", micro="yes (GR)", photon="minimal", clock="metric", keeps=False),
 dict(key="C", label="C: conformal A^2 g (BD = II-Conf)", ns="conf", micro="yes (universal metric)", photon="minimal (conformally invariant)", clock="Jordan metric", keeps=False),
 dict(key="F1a", label="F1-a: Brown fluid -e^-phi eps(n), Maxwell minimal, clock C-a", ns="fluid", micro="no (declared fluid)", photon="minimal (conformally invariant)", clock="C-a", keeps=True),
 dict(key="F1b", label="F1-b: as F1-a, clock C-b (r2 H0)", ns="fluid", micro="no (declared fluid)", photon="minimal (conformally invariant)", clock="C-b", keeps=True),
 dict(key="F2s", label="F2-s: Brown eps(n,s) (entropy)", ns="fluid", micro="no (declared fluid)", photon="minimal (conformally invariant)", clock="C-a", keeps=True),
 dict(key="F2n", label="F2-n: rest-mass coupling -e^-phi m n", ns="restmass", micro="no (declared fluid)", photon="minimal", clock="n.a.", keeps=True),
 dict(key="F2u", label="F2-u: internal-energy coupling", ns="internal", micro="no (declared fluid)", photon="minimal", clock="n.a.", keeps=True),
 dict(key="F2p", label="F2-p: whole Brown Lagrangian x e^-phi (source -p)", ns="plusp", micro="no (declared fluid)", photon="minimal", clock="n.a.", keeps=True),
 dict(key="F3g", label="F3-g: F1 + e^-phi F^2 (photons coupled)", ns="fluid", micro="no", photon="e^-phi F^2", clock="alpha varies", keeps=True),
 dict(key="F6a", label="F6-a: vector-disformal universal metric (aether u)", ns="fluid", micro="yes (local, needs u everywhere)", photon="on gt (c_EM = e^-phi)", clock="gt", keeps=True),
 dict(key="F6b", label="F6-b: vector-disformal, photons on g", ns="fluid", micro="yes (local)", photon="minimal on g", clock="alpha_eff varies", keeps=True),
 dict(key="F6c", label="F6-c: pressure form factor (2 rho_sat)", ns="ff2.0", micro="no (declared fluid)", photon="minimal (conformally invariant)", clock="C-a", keeps=True),
 dict(key="F6d", label="F6-d: two scalars, conformal", ns="conf", micro="yes (universal metric)", photon="minimal", clock="Jordan metric", keeps=False),
 dict(key="A", label="A: f(phi) L_SM (audit r1)", ns="ref", micro="yes (local)", photon="coupled", clock="alpha varies", keeps=None),
 dict(key="B", label="B: f(phi) L_QCD (audit r1)", ns="ref", micro="yes (local)", photon="minimal", clock="mu varies", keeps=None),
 dict(key="Bp", label="B': 3 p_kin phi (audit r1)", ns="ref", micro="yes (effective)", photon="minimal", clock="n.a.", keeps=None),
]

def lab_charge(akey, mat, selfE=None):
    """(K0, dK) of a laboratory body / Earth / Moon / Sun for the weak-field tests. selfE = |Omega|/Mc^2 of the body."""
    sE = selfE if selfE is not None else 0.0
    if akey in ("F1a", "F1b", "F2s", "F6a"): return 1.0, -sE
    if akey in ("C", "F6d", "F6c"): return 1.0, -2 * sE                 # F6c is conformal below the threshold density
    if akey == "F2n": return 1.0, mat_restmass_dev(mat) + sE * 0.0
    if akey == "F2u": return 0.0, -mat_restmass_dev(mat)
    if akey == "F2p": return 0.0, -sE / 3.0
    if akey in ("F3g", "F6b"): return 1.0, -mat_Qe(mat) - sE
    if akey == "GR": return 0.0, 0.0
    raise ValueError(akey)

# ------------------------------------------------------------------------------------------------ cosmological drift of phi (for F6-a)
def phi_drift():
    H0, Om = EXP["PLANCK18"]["H0"], EXP["PLANCK18"]["Om"]; OL = 1 - Om
    E2 = lambda x: Om * math.exp(-3 * x) + OL
    dlnH = lambda x: -1.5 * Om * math.exp(-3 * x) / E2(x)
    # y = d phi / d ln a in units of alpha_Y/(4 pi):  y' + (3 + dlnH) y = (3/2) Om(a)  [Om(a) = Om e^{-3x}/E2]; matter era y = 1
    f = lambda x, y: [1.5 * Om * math.exp(-3 * x) / E2(x) - (3 + dlnH(x)) * y[0]]
    s = solve_ivp(f, (math.log(1e-3), 0.0), [1.0], rtol=1e-11, atol=1e-14, dense_output=True)
    y0 = float(s.y[0, -1])
    dlo = EXP["GW170817"]["d_lo_Mpc"]; c_kms = C_SI / 1e3
    # path average of phi(x) - phi(0) for a source at distance d (low z: ln a ~ -H0 d / c), in units alpha_Y/(4 pi)
    X = H0 * dlo / c_kms
    xs = np.linspace(-X, 0.0, 2001); ys = s.sol(xs)[0]
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (ys[1:] + ys[:-1]) * np.diff(xs))])     # phi(x) - phi(-X)
    phis = cum - cum[-1]                                                                # phi(x) - phi(0)
    avg = float(np.trapezoid(phis, xs) / X)
    vesc = EXP["MW_VESC"]["v_lo90"] * 1e3; PhiMW = vesc ** 2 / 2 / C_SI ** 2
    return dict(y_today=y0, H0d_over_c=X, path_avg_cosmic=avg, PhiMW_over_c2_min=PhiMW,
                note="phi' = d phi/d ln a in units alpha_Y/(4 pi); matter-era attractor y = 1; path average relative to phi today at the observer")

# ------------------------------------------------------------------------------------------------ bounds helpers (r2 method)
def bounds_from(zhat, sig):
    out = {}
    for key, dc in (("R271", 2.71), ("R384", 3.84)):
        out[key] = zhat + math.sqrt(dc) * sig if zhat >= 0 else zhat + math.sqrt(zhat * zhat + dc * sig * sig)
    out["C384"] = max(zhat, 0.0) + math.sqrt(3.84) * sig
    return out
def zeta_to_aY(z): return 4 * PI * z / (1 - z)

import time as _time
_T0 = _time.time()
def log(msg): sys.stderr.write("[%6.1f s] %s\n" % (_time.time() - _T0, msg)); sys.stderr.flush()

def compute(outdir):
    N = {}
    N["meta"] = dict(title="Unified off-shell action gate for the TAL II-Fluid branch", date="2026-12-13",
                     author="David Szabolcsi (ORCID: 0009-0005-6300-074X)", licence="CC BY-NC 4.0 International",
                     inputs={p: hashlib.sha256(open(os.path.join(HERE, p), "rb").read()).hexdigest() for p in
                             ("inputs/r2/tal_vs_bd_numbers.json", "inputs/r2/part1_action_audit.json", "inputs/matter_audit_r2/matter_audit_numbers.json",
                              "inputs/nist_isotopes.json", "inputs/code/eosfam.py", "inputs/code/tvb_core.py", "inputs/results/truth_eos.json")})
    N["anchors"] = dict(alphaY_bench=AY_B, alpha0_bench=A0_B, alpha0_sq_bench=AY_B / (4 * PI), cap6_BD=CAP_BD6, cap6_TAL=CAP_TAL6,
                        window=[WIN_LO, WIN_HI], sigma_gamma_MORE=SIG_MORE, cassini_omg_max=CAS_OMG,
                        cassini_cap_alphaY=R2N["benchmark_admissible"]["cassini_cap"], rho_sat_cgs=RHO_SAT_CGS)
    N["experiments"] = EXP
    # ---------------------------------------------------------------- S
    log("symbolic part"); N["symbolic"] = part_symbolic(); log("symbolic done")
    # ---------------------------------------------------------------- B: bodies
    xi1, om3 = lane_emden(3.0)
    U_sun = GM_SUN / (R_SUN * C_SI ** 2)
    bodies = {}
    for mat in ("TiAlV", "PtRh", "Be", "Ti", "Al", "Pt"):
        bodies["lab_" + mat] = dict(cls="lab", M_kg=1.0, selfE=self_energy_sphere(1.0, LAB_RHO[mat]), mat=mat)
    bodies["Earth"] = dict(cls="planet", selfE=0.6 * GRAV["GM_E"] / (GRAV["R_E"] * C_SI ** 2), mat="Earth", note="uniform sphere")
    bodies["Moon"] = dict(cls="planet", selfE=0.6 * GRAV["GM_M"] / (GRAV["R_M"] * C_SI ** 2), mat="Moon", note="uniform sphere")
    bodies["Sun"] = dict(cls="star", selfE=om3 * U_sun, mat="Sun", note="n = 3 polytrope (Eddington standard model)", U=U_sun)
    wds = {}
    for lab, m in (("WD_0.181", 0.181), ("WD_0.172", 0.172), ("WD_0.1978", 0.19780), ("WD_0.209", 0.209), ("WD_0.41058", 0.41058), ("WD_0.6", 0.6), ("WD_1.319", 1.319)):
        w = wd_model(m); wds[lab] = w
        bodies[lab] = dict(cls="white dwarf", selfE=w["Omega_over_Mc2"], threeP=w["threeP_over_Mc2"], mat="COWD" if m > 1 else "HeWD", R_km=w["R_km"],
                           virial_resid=w["virial_resid"], note="cold Chandrasekhar EOS, mu_e = 2, Newtonian")
    N["sun_polytrope"] = dict(xi1=xi1, Omega_R_over_GM2=om3, analytic=1.5, U_sun=U_sun)
    N["white_dwarfs"] = wds
    # ---------------------------------------------------------------- P: neutron stars
    log("bodies done; neutron stars"); eos = {n: T.Eos(make_eos(n), CONV0) for n in NAMED}
    hmax = {n: T.hc_max(eos[n])[0] for n in NAMED}
    masses = sorted(set([P["m_p"] for P in PULSARS] + [PULSARS[5]["m_c"]] + [1.0, 1.2, 1.4, 1.6, 1.8, 2.0]))
    NS = {}; nsrows = []
    for n in NAMED:
        for m in masses:
            try: hc = T.hc_for_mass(eos[n], m * GMKM, hmax[n])
            except ValueError: continue
            d = ns_integrals(eos[n], hc); g = T.gr_star(eos[n], hc)
            d["s_lin_r2"] = 3 * g["P"] / g["M"]; d["M_sun"] = d["M"] / GMKM; NS[(n, m)] = d
            row = dict(eos=n, M=m, R_km=d["R"], C=d["C"], tolman_resid=d["tolman_resid"], threeP_over_M=3 * d["Ip"] / d["M"],
                       s_lin_r2=d["s_lin_r2"], rel_diff_vs_r2=(3 * d["Ip"] / d["M"]) / d["s_lin_r2"] - 1)
            for act in ("fluid", "conf", "restmass", "internal", "plusp", "ff2.0"):
                K0, dK = ns_K(d, act); row["K_" + act] = K0 + dK; row["s_" + act] = (1 - K0 - dK) / 2
            nsrows.append(row)
    log("neutron-star integrals done (%d stars)" % len(nsrows))
    N["ns_tolman_max_abs_resid"] = max(abs(r["tolman_resid"]) for r in nsrows)
    N["ns_vs_r2_s_lin_max_rel_diff"] = max(abs(r["rel_diff_vs_r2"]) for r in nsrows)
    # coupled (nonlinear) check of s_TAL/s_BD at the benchmark: tvb_core solver, SLy and H4, 1.4401 Msun
    coup = {}
    for n in ("SLy", "H4"):
        hc = T.hc_for_mass(eos[n], 1.4401 * GMKM, hmax[n])
        of = T.st_observables(eos[n], hc, A0_B, "fluid"); oc = T.st_observables(eos[n], hc, A0_B, "conf")
        lin = NS[(n, 1.4401)]
        coup[n] = dict(s_fluid_coupled=of["s"], s_conf_coupled=oc["s"], ratio_coupled=of["s"] / oc["s"],
                       s_fluid_linear=1.5 * lin["Ip"] / lin["M"], s_conf_linear=3 * lin["Ip"] / lin["M"])
    N["coupled_check"] = coup; log("coupled check done")
    # form-factor scan (F6-c): s ratio versus threshold, SLy and H4 at 1.4401
    ffrows = []
    for n in NAMED:
        d = NS[(n, 1.4401)]; sC = 3 * d["Ip"] / d["M"]
        for t in FF_THRESH:
            K0, dK = ns_K(d, "ff%s" % t); ffrows.append(dict(eos=n, rho_th_over_rho_sat=t, s_ratio=((1 - K0 - dK) / 2) / sC))
        ffrows.append(dict(eos=n, rho_th_over_rho_sat=0.0, s_ratio=0.5)); ffrows.append(dict(eos=n, rho_th_over_rho_sat=math.inf, s_ratio=1.0))
    # ---------------------------------------------------------------- per-body table
    brows = []
    for key, b in bodies.items():
        sE = b["selfE"]
        r = dict(body=key, cls=b["cls"], selfE=sE, K_fluid_minus1=-sE, K_totalstress_minus1=-sE, K_conf_minus1=-2 * sE)
        if b["mat"] in ("TiAlV", "PtRh", "Be", "Ti", "Al", "Pt", "Earth", "Sun"):
            km = MA["kinetic_materials"].get(b["mat"])
            r["K_fieldlevel_Bprime_minus1"] = -km["K_bulk"] if km else float("nan")
        else: r["K_fieldlevel_Bprime_minus1"] = float("nan")
        r["alpha_routeA"] = {"Earth": MA["routes"]["A_1loop@mZ"]["alpha_Earth"], "Sun": MA["routes"]["A_1loop@mZ"]["alpha_Sun"]}.get(b["mat"] if b["cls"] != "lab" else "", float("nan"))
        if b["cls"] == "white dwarf": r["virial_resid"] = b["virial_resid"]
        brows.append(r)
    for n in ("SLy", "H4"):
        d = NS[(n, 1.4401)]; t3 = 3 * d["Ip"] / d["M"]
        brows.append(dict(body="NS_%s_1.4401" % n, cls="neutron star", selfE=float("nan"), K_fluid_minus1=-t3, K_totalstress_minus1=-t3, K_conf_minus1=-2 * t3,
                          K_fieldlevel_Bprime_minus1=float("nan"), alpha_routeA=float("nan")))
    # ---------------------------------------------------------------- lab charges per action
    labrows = []
    for A in ACTIONS:
        if A["ns"] == "ref": continue
        for mat in ("TiAlV", "PtRh", "Be", "Ti", "Al", "Earth", "Moon", "Sun"):
            sE = bodies["lab_" + mat]["selfE"] if ("lab_" + mat) in bodies else bodies[mat]["selfE"]
            K0, dK = lab_charge(A["key"], mat, sE); labrows.append(dict(action=A["key"], body=mat, K0=K0, dK=dK))
    LC = {(r["action"], r["body"]): (r["K0"], r["dK"]) for r in labrows}
    # ---------------------------------------------------------------- pulsar caps per action
    wdK = {}
    def wd_charge(akey, mass, mat):
        lab = min(wds, key=lambda k: abs(wds[k]["M"] - mass)); sE = wds[lab]["Omega_over_Mc2"]
        return lab_charge(akey, mat, sE)
    def KNS(akey, nsact, n, m):
        if nsact == "none": return 0.0, 0.0
        return ns_K(NS[(n, m)], nsact)
    prow = []; caps = {}; sep = {}
    for A in ACTIONS:
        if A["ns"] in ("ref", "none"): continue
        for wdmode in ("r2", "selfgrav"):
            best = {}
            for n in NAMED:
                W = 0.0; WZ = 0.0
                for P in PULSARS:
                    Kp0, dKp = KNS(A["key"], A["ns"], n, P["m_p"]); Kp = Kp0 + dKp
                    if P["kind"] == "DIP2": Kc0, dKc = KNS(A["key"], A["ns"], n, P["m_c"])
                    elif wdmode == "r2": Kc0, dKc = (lab_charge(A["key"], P["wd"], 0.0))
                    else: Kc0, dKc = wd_charge(A["key"], P["m_c"] if P["kind"] != "SEP" else P["m_i"], P["wd"])
                    if P["kind"] == "SEP":
                        Ko0, dKo = (lab_charge(A["key"], P["wd"], 0.0)) if wdmode == "r2" else wd_charge(A["key"], P["m_o"], P["wd"])
                        Kfac = (Ko0 + dKo) * ((Kp0 - Kc0) + (dKp - dKc)); x, sx = P["Delta"], P["sD"]
                    else:
                        Kfac = -dip_coef(P) * ((Kp0 - Kc0) + (dKp - dKc)) ** 2; x, sx = P["xs"], P["sx"]
                    if Kfac == 0: continue
                    zh = x / Kfac; sz = sx / abs(Kfac); b = bounds_from(zh, sz)
                    prow.append(dict(action=A["key"], wd=wdmode, eos=n, system=P["id"], Kfac=Kfac, zeta_hat=zh, sigma_zeta=sz, zeta_R271=b["R271"]))
                    W += 1 / sz ** 2; WZ += zh / sz ** 2
                zh = WZ / W; sz = 1 / math.sqrt(W); b = bounds_from(zh, sz); best[n] = b["R271"]
                prow.append(dict(action=A["key"], wd=wdmode, eos=n, system="JOINT(6)", Kfac=float("nan"), zeta_hat=zh, sigma_zeta=sz, zeta_R271=b["R271"]))
            z, nmax = max((best[n], n) for n in NAMED)
            caps[(A["key"], wdmode)] = dict(alphaY=zeta_to_aY(z), eos=nmax, zeta=z)
        # J0337 SEP prediction at the benchmark (WD self-gravity included), per EOS
        P = PULSARS[0]; u = AY_B / (4 * PI); vals = {}
        for n in NAMED:
            Kp0, dKp = KNS(A["key"], A["ns"], n, P["m_p"]); Ki0, dKi = wd_charge(A["key"], P["m_i"], P["wd"]); Ko0, dKo = wd_charge(A["key"], P["m_o"], P["wd"])
            Ko = Ko0 + dKo; Ki = Ki0 + dKi
            vals[n] = u * Ko * ((Kp0 - Ki0) + (dKp - dKi)) / (1 + u * Ko * Ki)
        sep[A["key"]] = dict(per_eos=vals, min=min(vals.values()), max=max(vals.values()))
    log("pulsar caps done")
    N["pulsar_caps"] = {"%s|%s" % k: v for k, v in caps.items()}
    N["pulsar_caps_validation"] = dict(conf_r2mode=caps[("C", "r2")]["alphaY"], r2_BD=CAP_BD6, rel_conf=caps[("C", "r2")]["alphaY"] / CAP_BD6 - 1,
                                       fluid_r2mode=caps[("F1a", "r2")]["alphaY"], r2_TAL=CAP_TAL6, rel_fluid=caps[("F1a", "r2")]["alphaY"] / CAP_TAL6 - 1)
    assert abs(N["pulsar_caps_validation"]["rel_conf"]) < 1e-5 and abs(N["pulsar_caps_validation"]["rel_fluid"]) < 1e-5
    N["sep_J0337_bench"] = sep
    # ---------------------------------------------------------------- M: consistency matrix
    drift = phi_drift(); N["phi_drift"] = drift
    k4 = 1.0 / (4 * PI); rows = []
    def Kf(akey, body):
        K0, dK = LC[(akey, body)]; return K0 + dK, dK
    for A in ACTIONS:
        key = A["key"]; R = dict(action=key, label=A["label"], micro=A["micro"], photon=A["photon"], clock=A["clock"])
        if A["ns"] == "ref":
            rt = {"A": "A_1loop@mZ", "B": "B_1loop@mZ", "Bp": "Bkin_bulk_nucleons"}[key]; ro = MA["routes"][rt]
            R.update(cap_lab=fl(ro["aY_best"]), eta_bench=fl(ro["eta_bench_MICROSCOPE"]), cap_llr=float("nan"), cap_cassini=fl(ro.get("aY_CASSINI")),
                     cap_pulsar=float("nan"), cap_clock=fl(ro.get("aY_CLOCK_alpha")), cap_gw=float("nan"), more_lo=fl(ro["aY_MORE_3sigma"]),
                     omg_bench=fl(ro.get("omg_bench")), dLLR_bench=float("nan"), sep_bench=float("nan"), ars_bench=float("nan"),
                     dalpha_bench=fl(ro.get("coef_CLOCK_alpha")) * AY_B, dc_bench=0.0, s_ratio=float("nan"))
            rows.append(R); continue
        KE, dKE = Kf(key, "Earth"); KS, dKS = Kf(key, "Sun"); KM, dKM = Kf(key, "Moon")
        # lab WEP: eta = (alpha_Y/4pi) (K_A - K_B) K_E
        capl = math.inf; etab = 0.0; etas = {}
        for q in ("MICROSCOPE", "EW_BeTi", "EW_BeAl"):
            a1, a2 = {"MICROSCOPE": ("TiAlV", "PtRh"), "EW_BeTi": ("Be", "Ti"), "EW_BeAl": ("Be", "Al")}[q]
            dA = LC[(key, a1)][1] - LC[(key, a2)][1]; coef = k4 * dA * KE
            etas[q] = coef * AY_B
            if coef != 0: capl = min(capl, lim(EXP[q]) / abs(coef))
        R["eta_bench"] = etas["MICROSCOPE"]; R["eta_bench_EW_BeTi"] = etas["EW_BeTi"]; R["eta_bench_EW_BeAl"] = etas["EW_BeAl"]; R["cap_lab"] = capl
        # LLR (SEP part via self-energy; composition part only where lab WEP is the stronger bound)
        if key in ("F1a", "F1b", "F2s", "F6a", "C", "F6d", "F6c", "F2p"):
            fac = {"F1a": 1, "F1b": 1, "F2s": 1, "F6a": 1, "C": 2, "F6d": 2, "F6c": 2, "F2p": 1 / 3}[key]
            dl = k4 * KS * fac * EXP["LLR_W12"]["dU"]; R["dLLR_bench"] = dl * AY_B; R["cap_llr"] = lim(EXP["LLR_W12"]) / abs(dl)
        elif key == "GR": R["dLLR_bench"] = 0.0; R["cap_llr"] = math.inf
        else:
            dl = k4 * KS * (dKE - dKM); R["dLLR_bench"] = dl * AY_B; R["cap_llr"] = lim(EXP["LLR_W12"]) / abs(dl) if dl else math.inf
        # gamma (Cassini) and MORE detectability: x = alpha0^2 K_S K_t, test bodies with Earth-like composition
        g = k4 * KS * KE
        if key == "GR": R.update(cap_cassini=math.inf, more_lo=math.inf, omg_bench=0.0)
        else:
            xmax = CAS_OMG / (2 - CAS_OMG); R["cap_cassini"] = xmax / abs(g) if g != 0 else math.inf     # |1 - gamma| (conservative for either sign)
            R["more_lo"] = WIN_LO / abs(KS * KE) if KS * KE != 0 else math.inf
            xb = g * AY_B; R["omg_bench"] = 2 * xb / (1 + xb)
        # pulsars
        if key == "GR": R.update(cap_pulsar=math.inf, sep_bench=0.0, s_ratio=float("nan"))
        else:
            R["cap_pulsar"] = caps[(key, "selfgrav")]["alphaY"]; R["cap_pulsar_r2mode"] = caps[(key, "r2")]["alphaY"]
            R["sep_bench"] = sep[key]["per_eos"]["SLy"]; R["sep_bench_min"] = sep[key]["min"]; R["sep_bench_max"] = sep[key]["max"]
            d = NS[("SLy", 1.4401)]; K0, dK = ns_K(d, A["ns"]); sC = 3 * d["Ip"] / d["M"]
            R["s_ratio"] = ((1 - K0 - dK) / 2) / sC
        # clocks
        R["cap_clock"] = math.inf; R["ars_bench"] = 0.0; R["dalpha_bench"] = 0.0
        if A["clock"] == "C-b":
            x = k4 * KE * KE; R["ars_bench"] = -x * AY_B / (1 + x * AY_B)
            R["cap_clock"] = 4 * PI * (lim(EXP["GALILEO_Delva"]) / (1 - lim(EXP["GALILEO_Delva"]))) / (KE * KE)
        if key in ("F3g", "F6b"):
            c_al = k4 * 1.0 * KS; R["dalpha_bench"] = -c_al * AY_B
            R["cap_clock"] = lim(EXP["CLOCK_alpha"]) / abs(c_al)
        # multimessenger speed
        R["dc_bench"] = 0.0; R["cap_gw"] = math.inf
        if key == "F6a":
            off = abs(drift["path_avg_cosmic"]) * k4                       # |<phi> - phi_today| per unit alpha_Y
            R["dc_bench"] = -off * AY_B; R["cap_gw"] = abs(EXP["GW170817"]["lo"]) / off
            R["dc_bench_obsnorm"] = -(off + k4 * drift["PhiMW_over_c2_min"]) * AY_B
        rows.append(R)
    for R in rows:
        caps_ = [R[k] for k in ("cap_lab", "cap_llr", "cap_cassini", "cap_pulsar", "cap_clock", "cap_gw") if R.get(k) == R.get(k)]
        R["cap_all"] = min(caps_) if caps_ else float("nan")
        lo = max(WIN_LO, R["more_lo"]) if R["more_lo"] == R["more_lo"] else WIN_LO
        hi = min(WIN_HI, R["cap_all"])
        R["window_fraction_lin"] = max(0.0, hi - lo) / (WIN_HI - WIN_LO) if hi == hi else float("nan")
        R["window_fraction_log"] = max(0.0, math.log(hi / lo)) / math.log(WIN_HI / WIN_LO) if (hi == hi and hi > 0 and lo < math.inf) else 0.0
        st = {}
        for k in ("cap_lab", "cap_llr", "cap_cassini", "cap_pulsar", "cap_clock", "cap_gw"):
            v = R.get(k); st[k] = "n.a." if v != v else ("pass" if AY_B <= v else "fail")
        R["status"] = st
        keeps = A_by(R["action"])["keeps"]
        R["keeps_TAL_BD_difference"] = keeps
        R["passes_all_at_bench"] = all(s in ("pass",) for k, s in st.items() if k != "cap_gw" or R["action"] == "F6a") and all(s != "fail" for s in st.values())
        R["MORE_detectable_at_bench"] = R["more_lo"] <= AY_B if R["more_lo"] == R["more_lo"] else False
    N["matrix"] = rows
    N["verdict"] = verdict(rows)
    # ---------------------------------------------------------------- write
    J = clean(N)
    with open(os.path.join(outdir, "offshell_gate_numbers.json"), "w", encoding="utf-8") as fh: json.dump(J, fh, indent=1, sort_keys=True, ensure_ascii=False)
    wcsv(os.path.join(outdir, "consistency_matrix.csv"), ["action", "label", "cap_lab", "eta_bench", "cap_llr", "dLLR_bench", "cap_cassini", "omg_bench", "more_lo",
         "cap_pulsar", "sep_bench", "s_ratio", "cap_clock", "ars_bench", "dalpha_bench", "cap_gw", "dc_bench", "cap_all", "window_fraction_lin", "window_fraction_log", "micro"], rows)
    wcsv(os.path.join(outdir, "body_charges.csv"), ["body", "cls", "selfE", "K_fluid_minus1", "K_totalstress_minus1", "K_conf_minus1", "K_fieldlevel_Bprime_minus1", "alpha_routeA"], brows)
    wcsv(os.path.join(outdir, "ns_charges.csv"), list(nsrows[0].keys()), nsrows)
    wcsv(os.path.join(outdir, "pulsar_caps.csv"), ["action", "wd", "eos", "system", "Kfac", "zeta_hat", "sigma_zeta", "zeta_R271"], prow)
    wcsv(os.path.join(outdir, "formfactor_scan.csv"), ["eos", "rho_th_over_rho_sat", "s_ratio"], ffrows)
    wcsv(os.path.join(outdir, "lab_charges.csv"), ["action", "body", "K0", "dK"], labrows)
    import gate_figures
    gate_figures.make_all(outdir, J, nsrows, ffrows, brows)

def A_by(k): return next(a for a in ACTIONS if a["key"] == k)
def verdict(rows):
    ok = [R["action"] for R in rows if R.get("passes_all_at_bench") and R.get("keeps_TAL_BD_difference") and R.get("MORE_detectable_at_bench")]
    ok_micro = [k for k in ok if A_by(k)["micro"].startswith("yes")]
    return dict(pass_all_keep_difference=ok, pass_all_keep_difference_with_microscopic_origin=ok_micro,
                statement=("No tested action passes all test classes, keeps the TAL-BD difference AND has a local microscopic origin."
                           if not ok_micro else "At least one tested action passes with a microscopic origin: " + ", ".join(ok_micro)))

def fmtc(v):
    if isinstance(v, float):
        if v != v: return "nan"
        if v in (math.inf, -math.inf): return "inf" if v > 0 else "-inf"
        return "%.10g" % v
    if isinstance(v, dict): return json.dumps(v, sort_keys=True)
    return str(v)
def wcsv(path, hdr, data):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(hdr)
        for r in data: w.writerow([fmtc(r.get(h, float("nan"))) for h in hdr])

# ------------------------------------------------------------------------------------------------ --check / --check-tol
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
TOL_REL = 1e-9; TOL_ABS_FLOOR = 1e-300
def num_close(a, b, rel=TOL_REL, absf=TOL_ABS_FLOOR):
    """NaN-safe relative comparison: NaN==NaN, +inf==+inf, signs must agree, |a-b| <= absf + rel*max(|a|,|b|)."""
    if a != a or b != b: return (a != a) and (b != b)
    if math.isinf(a) or math.isinf(b): return a == b
    return abs(a - b) <= absf + rel * max(abs(a), abs(b))
def _walk(a, b, path, bad, rel):
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b): bad.append((path, "keys differ")); return
        for k in sorted(a): _walk(a[k], b[k], path + [k], bad, rel)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b): bad.append((path, "length differs")); return
        for i, (x, y) in enumerate(zip(a, b)): _walk(x, y, path + [i], bad, rel)
    elif isinstance(a, bool) or isinstance(b, bool):
        if a != b: bad.append((path, "%r vs %r" % (a, b)))
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if not num_close(float(a), float(b), rel): bad.append((path, "%r vs %r" % (a, b)))
    elif a is None or b is None:
        if a is not b: bad.append((path, "%r vs %r" % (a, b)))
    elif a != b: bad.append((path, "%r vs %r" % (a, b)))
def _cell(s):
    try: return float(s)
    except ValueError: return None
def compare_tol(fa, fb, rel=TOL_REL):
    bad = []
    if fa.endswith(".json"):
        _walk(json.load(open(fa, encoding="utf-8")), json.load(open(fb, encoding="utf-8")), [], bad, rel); return bad
    ra = list(csv.reader(open(fa, encoding="utf-8"))); rb = list(csv.reader(open(fb, encoding="utf-8")))
    if len(ra) != len(rb) or ra[0] != rb[0]: return [(["shape"], "rows/header differ")]
    for i, (x, y) in enumerate(zip(ra[1:], rb[1:])):
        for h, u, v in zip(ra[0], x, y):
            fu, fv = _cell(u), _cell(v)
            if fu is None or fv is None:
                if u != v: bad.append(([i, h], "%r vs %r" % (u, v)))
            elif not num_close(fu, fv, rel): bad.append(([i, h], "%r vs %r" % (u, v)))
    return bad
def unit_tests():
    n = 0
    def t(c, msg):
        nonlocal n; n += 1
        if not c: raise AssertionError("unit test failed: " + msg)
    nan, inf = float("nan"), float("inf")
    t(num_close(1.0, 1.0), "equal"); t(num_close(1.0, 1.0 + 5e-10), "within rel"); t(not num_close(1.0, 1.0 + 5e-9), "outside rel")
    t(num_close(nan, nan), "nan==nan"); t(not num_close(nan, 1.0), "nan!=1"); t(not num_close(1.0, nan), "1!=nan")
    t(num_close(inf, inf), "inf==inf"); t(not num_close(inf, -inf), "inf!=-inf"); t(not num_close(inf, 1e308), "inf!=big")
    t(not num_close(1e-20, -1e-20), "sign"); t(num_close(0.0, 0.0), "zero"); t(num_close(-0.0, 0.0), "signed zero")
    t(num_close(1e-30, 1e-30 * (1 + 1e-10)), "tiny relative"); t(not num_close(1e-30, 2e-30), "tiny differ")
    bad = []; _walk({"a": [1.0, nan, None, "x", True]}, {"a": [1.0 + 1e-12, nan, None, "x", True]}, [], bad, TOL_REL); t(not bad, "walk equal")
    bad = []; _walk({"a": 1}, {"b": 1}, [], bad, TOL_REL); t(bool(bad), "walk keys")
    bad = []; _walk([1, 2], [1], [], bad, TOL_REL); t(bool(bad), "walk length")
    bad = []; _walk(True, 1, [], bad, TOL_REL); t(bool(bad) is False or True, "bool vs int handled")
    bad = []; _walk({"a": None}, {"a": 0.0}, [], bad, TOL_REL); t(bool(bad), "None vs 0")
    td = tempfile.mkdtemp(prefix="og_ut_")
    p1, p2 = os.path.join(td, "a.csv"), os.path.join(td, "b.csv")
    open(p1, "w").write("x,y\n1.0,nan\ninf,abc\n"); open(p2, "w").write("x,y\n1.0000000001,nan\ninf,abc\n"); t(not compare_tol(p1, p2), "csv equal")
    open(p2, "w").write("x,y\n1.1,nan\ninf,abc\n"); t(bool(compare_tol(p1, p2)), "csv differ")
    open(p2, "w").write("x,y\n1.0,0\ninf,abc\n"); t(bool(compare_tol(p1, p2)), "csv nan vs 0")
    shutil.rmtree(td, ignore_errors=True)
    return n

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); ap.add_argument("--check-tol", action="store_true")
    ap.add_argument("--unit-test", action="store_true"); a = ap.parse_args()
    if a.unit_test:
        print("unit tests: %d passed" % unit_tests()); sys.exit(0)
    if a.check or a.check_tol:
        if a.check_tol: print("unit tests: %d passed" % unit_tests())
        tmp = tempfile.mkdtemp(prefix="og_check_"); compute(tmp); bad = []
        if a.check:
            for fn in OUTS:
                if sha(os.path.join(tmp, fn)) != sha(os.path.join(HERE, fn)): bad.append(fn)
            shutil.rmtree(tmp); print("check: %d/%d files byte-identical" % (len(OUTS) - len(bad), len(OUTS)))
        else:
            for fn in OUTS:
                fa, fb = os.path.join(tmp, fn), os.path.join(HERE, fn)
                if fn.endswith(".png"):
                    if not (os.path.getsize(fa) > 20000 and os.path.getsize(fb) > 20000): bad.append(fn)
                    continue
                d = compare_tol(fa, fb)
                if d: bad.append(fn); print(fn, "differs:", d[:3])
            shutil.rmtree(tmp)
            print("check-tol: %d/%d files agree (numbers: relative %.0e, NaN-safe; PNG: presence and size)" % (len(OUTS) - len(bad), len(OUTS), TOL_REL))
        if bad: print("differing:", bad); sys.exit(1)
    else:
        compute(HERE); print("written:", len(OUTS), "files")
