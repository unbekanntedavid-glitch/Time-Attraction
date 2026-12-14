#!/usr/bin/env python3
"""TAL micro action: one explicit microscopic action for the Time Attraction Law (TAL) candidate U2-Y,
S[g, phi, u, lambda_u, psi_SM, A_mu], its field equations, its fluid limit, an optional extra electromagnetic
coupling f(phi) F^2 / theta(phi) F F~, and the U2-Y test list rerun with the action.

Parts
  S  symbolic checks (sympy): matter metric g~ = g + (1 - e^{-2 phi}) u u, tetrad, fluid limit, source, clocks,
     weak field, Tolman, preferred frame, aether PPN identities, Maxwell and the extra EM terms.
  R  U2-Y numbers re-derived from the action (compared with the u-frame package values).
  A  aether benchmark point (exact rational arithmetic): wave speeds, energies, PPN, G ratios.
  E  extra EM coupling: Delta alpha / alpha, WEP eta, atomic / nuclear clock modulation, birefringence; bounds.
  T  pass/fail test table; figures (EN/HU).
Modes:  (none) write outputs   --check  byte identity   --check-tol  field-aware tolerance (tolcompare.py)
        --unit-test
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
"""
import argparse, csv, hashlib, json, math, os, shutil, sys, tempfile, time
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tolcompare as TC

PI = math.pi
def jload(*p):
    return json.load(open(os.path.join(HERE, *p), encoding="utf-8"))
GATE = jload("inputs", "gate", "offshell_gate_numbers.json")
NIST = jload("inputs", "nist_isotopes.json")
UF = jload("inputs", "u_frame", "u_frame_numbers.json")
LOGF = None
def log(msg):
    line = "[%s] %s" % (time.strftime("%H:%M:%S"), msg)
    print(line, flush=True)
    if LOGF:
        with open(LOGF, "a", encoding="utf-8") as fh:
            fh.write(line + "\n")

OUTS = ["micro_action_numbers.json", "test_table.csv", "em_charges.csv", "beta_bounds.csv", "theta_scan.csv", "clock_modulation.csv"]
FIGS = ["fig1_tests", "fig2_beta_bounds", "fig3_clock_modulation", "fig4_theta_lambda", "fig5_aether"]
for _f in FIGS:
    OUTS += [_f + "_EN.png", _f + "_HU.png"]
import micro_action_ext as XT                      # extension: radiative beta, NS sensitivities, parameters, detectability
OUTS += XT.EXT_OUTS

# ------------------------------------------------------------------------------------------------ constants (SI)
C = 299792458.0; G = 6.67430e-11; HBAR = 1.054571817e-34; EV = 1.602176634e-19             # CODATA 2018
GM_SUN = 1.3271244e20; AU = 1.495978707e11; GM_E = 3.986004418e14; R_E = 6.371e6           # IAU 2015 B3, IAU 2012 B2
PC = 3.0856775814913673e16; MPC = 1e6 * PC; DAY = 86400.0; MSUN = GM_SUN / G
DEG = PI / 180.0

A_ = GATE["anchors"]; EXP = GATE["experiments"]
AY_B = A_["alphaY_bench"]; X_B = AY_B / (4 * PI)
WIN = A_["window"]; SIG_MORE = A_["sigma_gamma_MORE"]; CAS = A_["cassini_omg_max"]; CAP6 = A_["cap6_TAL"]
MAT_ROW = {r["action"]: r for r in GATE["matrix"]}
F1 = MAT_ROW["F1a"]; SEP_F1 = GATE["sep_J0337_bench"]["F1a"]
PHI_MW = GATE["phi_drift"]["PhiMW_over_c2_min"]
H0 = EXP["PLANCK18"]["H0"] * 1e3 / MPC; OM = EXP["PLANCK18"]["Om"]
GW_LO, GW_HI = EXP["GW170817"]["lo"], EXP["GW170817"]["hi"]; D_GW = EXP["GW170817"]["d_lo_Mpc"] * MPC
def lim(e):
    return abs(e["c"]) + 2.0 * math.hypot(e["stat"], e.get("syst", 0.0))
UB = UF["bounds_used"]

# bounds used for the first time in this package (text of the cited paper read on 2026-12-14; see README / PDF references)
B = dict(
    microscope=dict(c=-1.5e-15, stat=2.3e-15, syst=1.5e-15, pair=("TiAlV", "PtRh"),
                    ref="Touboul et al. 2022, PRL 129, 121102, arXiv:2209.15487 (abstract): eta(Ti,Pt) = [-1.5 +- 2.3(stat) +- 1.5(syst)] x 10^-15"),
    ew_beti=dict(c=EXP["EW_BeTi"]["c"], stat=EXP["EW_BeTi"]["stat"], syst=0.0, pair=("Be", "Ti"), ref=EXP["EW_BeTi"]["ref"]),
    ew_beal=dict(c=EXP["EW_BeAl"]["c"], stat=EXP["EW_BeAl"]["stat"], syst=0.0, pair=("Be", "Al"), ref=EXP["EW_BeAl"]["ref"]),
    clock_alpha=dict(c=14e-9, stat=11e-9, syst=0.0, dPhi=1.65e-10, kappa_E3E2=-6.95, amp_E3E2=-16e-18, amp_E3E2_err=13e-18,
                     adot=1.0e-18, adot_err=1.1e-18,
                     ref="Lange et al. 2021, PRL 126, 011102, arXiv:2010.06620 (abstract and text): (c^2/alpha) d alpha/d Phi = 14(11) x 10^-9; "
                         "Delta Phi/c^2 = 1.65 x 10^-10; kappa_alpha(E3/E2) = -6.95; A/R = -16(13) x 10^-18; alpha_dot/alpha = 1.0(1.1) x 10^-18 /yr"),
    th229=dict(K=5900.0, K_err=2300.0, ref="Beeks et al. 2024, arXiv:2407.17300 (abstract): K = 5900(2300)"),
    cmb_ek=dict(c=0.342, hi=0.094, lo=0.091, ref="Eskilt & Komatsu 2022, PRD 106, 063503, arXiv:2205.13962 (abstract): beta = 0.342 +0.094/-0.091 deg (68 % C.L.)"),
    cmb_mk=dict(c=0.35, err=0.14, ref="Minami & Komatsu 2020, PRL 125, 221301, arXiv:2011.11254 (abstract): beta = 0.35 +- 0.14 deg (68 % C.L.)"),
    cmb_dp=dict(c=0.30, err=0.11, ref="Diego-Palazuelos et al. 2022, PRL 128, 091302, arXiv:2201.07682 (abstract): beta = 0.30 +- 0.11 deg; rotation beta = -(1/2) g int dt d phi/dt"),
    rg_uv=dict(c=-0.8, err=2.2, ref="di Serego Alighieri, Ni & Pan 2010, ApJ 715, 33, arXiv:1003.4823 (abstract): theta = -0.8 +- 2.2 deg, 8 radio galaxies at z > 2"),
    dd=dict(ref="Damour & Donoghue 2010, arXiv:1007.2790 (PRL 2010), Eq. (21) Q_e = F_A[-1.4 + 8.2 Z/A + 7.7 Z(Z-1)/A^(4/3)] x 10^-4, "
                "Eq. (25) Q'_e = 7.7 x 10^-4 Z(Z-1)/A^(4/3), Table I", table={"Be": 0.494e-3, "Al": 1.48e-3, "Ti": 2.04e-3, "Pt": 4.09e-3}),
    fj=dict(ref="Foster & Jacobson 2006, PRD 73, 064015, arXiv:gr-qc/0509083: Eqs. (3), (10), (11), (14), (15), (17)"),
    oost=dict(c13=1e-15, c14_max=2.5e-5, a2_oost=1e-7, ref="Oost, Mukohyama & Wang 2018, PRD 97, 124023, arXiv:1802.04303: Eqs. (1.4), (3.13), (3.21), (3.23)"),
    weak=dict(a1=1e-4, a2=4e-7, ref="weak-field |alpha_1| < 1e-4, |alpha_2| < 4e-7 as quoted by Foster & Jacobson 2006"),
    a1hat=dict(lo=UF["U2"]["alpha1hat_bound_95"][0], hi=UF["U2"]["alpha1hat_bound_95"][1], ref="Shao & Wex 2012, arXiv:1209.4503, 95 % C.L. (u-frame package)"),
    a2hat=dict(b=UB["a2hat"], ref="Shao et al. 2013, arXiv:1307.2552, 95 % C.L. (u-frame package)"),
    shapiro=dict(lo=UB["shapiro_lo"], hi=UB["shapiro_hi"], ref="Abbott et al. 2017, ApJL 848, L13 (u-frame package)"),
    z_dec=1090.0,                                  # round value of the photon decoupling redshift used only for an order-of-magnitude estimate
)
LIM_MIC = lim(B["microscope"]); LIM_BETI = lim(B["ew_beti"]); LIM_BEAL = lim(B["ew_beal"])
LIM_SEP = EXP["SEP_Voisin95"]["c"] + EXP["SEP_Voisin95"]["half95"]
LIM_CLK = lim(B["clock_alpha"])

# aether benchmark point (exact rationals). Chosen inside every listed bound; c2 is fixed relative to c14 (see text)
AE = dict(c1=Fr(5, 10 ** 6), c13=Fr(5, 10 ** 16), c14=Fr(4, 10 ** 6), dc2=Fr(1, 10 ** 9))

# ------------------------------------------------------------------------------------------------ helpers
EOS = ["SLy", "APR4", "T1", "T2", "MPA1", "H4"]
NSROWS = list(csv.DictReader(open(os.path.join(HERE, "inputs", "gate", "ns_charges.csv"), encoding="utf-8")))
def ns_K(eos, m):
    best = min((r for r in NSROWS if r["eos"] == eos), key=lambda r: abs(float(r["M"]) - m))
    assert abs(float(best["M"]) - m) < 1e-6, (eos, m)
    return float(best["K_fluid"])

M_AMU_DD = 931.0; U_MEV = 931.49410242          # Damour-Donoghue m_amu (931 MeV); CODATA 2018 atomic mass unit in MeV
def elem_Q(sym):
    """Mass-weighted Damour-Donoghue alpha charges of a natural element: Q_e (Eq. 21) and Q'_e (Eq. 25)."""
    e = NIST["elements"][sym]; Z = e["Z"]; num = 0.0; num2 = 0.0; den = 0.0
    for i in e["isotopes"]:
        A = i["A"]; m = i["mass_u"]; FA = A * M_AMU_DD / (m * U_MEV)
        q = FA * (-1.4 + 8.2 * Z / A + (7.7 * Z * (Z - 1) / A ** (4.0 / 3.0) if Z > 1 else 0.0)) * 1e-4
        q2 = 7.7e-4 * Z * (Z - 1) / A ** (4.0 / 3.0)
        num += i["x"] * m * q; num2 += i["x"] * m * q2; den += i["x"] * m
    return num / den, num2 / den
SIO2 = {"Si": 28.085 / 60.083, "O": 2 * 15.999 / 60.083}
MAT = {"Be": {"Be": 1.0}, "Al": {"Al": 1.0}, "Ti": {"Ti": 1.0}, "Pt": {"Pt": 1.0},
       "TiAlV": {"Ti": 0.90, "Al": 0.06, "V": 0.04}, "PtRh": {"Pt": 0.90, "Rh": 0.10},
       "Earth": {"Fe": 1.0 / 3.0, "Si": 2.0 / 3.0 * SIO2["Si"], "O": 2.0 / 3.0 * SIO2["O"]}}
def mat_Q(m):
    tot = sum(MAT[m].values()); q = 0.0; q2 = 0.0
    for s, w in MAT[m].items():
        a, b = elem_Q(s); q += w / tot * a; q2 += w / tot * b
    return q, q2

def eta_em(beta, QA, QB, QE, x=X_B, base=0.0):
    """Eotvos ratio for a_i = g [1 + x (1 + beta Q_E)(1 + beta Q_i)] plus the fluid-charge baseline of U2-Y."""
    k = x * (1 + beta * QE)                     # written without the cancellation 1 + ... - (1 + ...)
    return 2 * k * beta * (QA - QB) / (2 + k * (2 + beta * (QA + QB))) + base

def aether_obs(c1, c13, c14, c2):
    """Foster & Jacobson 2006 expressions, exact in Fraction arithmetic. Returns a dict of Fractions."""
    c3 = c13 - c1; c4 = c14 - c1; c123 = c13 + c2
    den = 2 * c1 - c1 ** 2 + c3 ** 2
    a1 = -8 * (c3 ** 2 + c1 * c4) / den
    a2 = (2 * c13 - c14) ** 2 / (c123 * (2 - c14)) - (12 * c3 * c13 + 2 * c1 * c14 * (1 - 2 * c14) + (c1 ** 2 - c3 ** 2) * (4 - 6 * c13 + 7 * c14)) / ((2 - c14) * den)
    s2 = 1 / (1 - c13); s1 = (c1 - c1 ** 2 / 2 + c3 ** 2 / 2) / (c14 * (1 - c13)); s0 = c123 * (2 - c14) / (c14 * (1 - c13) * (2 + c13 + 3 * c2))
    e1 = den / (1 - c13); e0 = c14 * (2 - c14)
    GN = 1 / (1 - c14 / 2); Gc = 1 / (1 + (c13 + 3 * c2) / 2)
    return dict(c1=c1, c2=c2, c3=c3, c4=c4, c13=c13, c14=c14, c123=c123, alpha1=a1, alpha2=a2, speed2_spin2=s2, speed2_spin1=s1, speed2_spin0=s0,
                energy_spin1=e1, energy_spin0=e0, GN_over_G=GN, Gcosmo_over_G=Gc, Gcosmo_over_GN=Gc / GN)

def c2_for_alpha2(c14, A):
    """c13 = 0: alpha2 = -(c14/(2-c14)) (c2(1-2c14) - c14)/c2; returns c2 with alpha2 = -A (A >= 0)."""
    return c14 / ((1 - 2 * c14) - A * (2 - c14) / c14)

# ================================================================================================ S: symbolic checks
def symbolic():
    import random
    import sympy as sp
    out = {}; cnt = [0]
    def chk(cond, key, val=True):
        if not bool(cond):
            raise AssertionError("symbolic check failed: " + key)
        out[key] = val; cnt[0] += 1
    phi = sp.Symbol("phi", real=True); X = sp.Symbol("X", positive=True)          # X = e^{-2 phi}
    # ---- S1 random exact metrics: det, inverse, density, tetrad of g~ = g + (1 - X) u u
    rnd = random.Random(11); ok_det = ok_inv = ok_n = ok_tet = True; ntr = 0
    while ntr < 3:
        M = sp.zeros(4, 4)
        for i in range(4):
            for j in range(i, 4):
                v = sp.Rational(rnd.randint(-6, 6), 40) + (sp.Integer(-1) if i == j == 0 else (1 if i == j else 0))
                M[i, j] = M[j, i] = v
        uu = sp.Matrix([sp.Rational(rnd.randint(20, 30), 10)] + [sp.Rational(rnd.randint(-5, 5), 10) for _ in range(3)])
        nrm = -(uu.T * M * uu)[0]
        if nrm <= 0:
            continue
        ntr += 1
        uu = uu / sp.sqrt(nrm); ul = M * uu
        Xv = sp.Rational(rnd.randint(2, 9), 10)
        Mt = M + (1 - Xv) * ul * ul.T
        ok_det &= sp.simplify(Mt.det() - Xv * M.det()) == 0
        Minv = M.inv() + (1 - 1 / Xv) * uu * uu.T
        ok_inv &= sp.simplify(Mt * Minv - sp.eye(4)) == sp.zeros(4, 4)
        nJ = sp.Rational(7, 5); Jv = nJ * sp.sqrt(-M.det()) * uu
        ok_n &= sp.simplify(sp.sqrt(-(Jv.T * Mt * Jv)[0]) / sp.sqrt(-Mt.det()) - nJ) == 0
        # tetrad: e~_0 = X^{-1/2} u ; any v with g(u, v) = 0 keeps its g-length
        e0 = uu / sp.sqrt(Xv)
        w1 = sp.Matrix([0, 1, 0, 0]); w2 = sp.Matrix([0, 0, 1, sp.Rational(1, 3)])
        v1 = w1 + (uu.T * M * w1)[0] * uu; v2 = w2 + (uu.T * M * w2)[0] * uu
        ok_tet &= sp.simplify((e0.T * Mt * e0)[0] + 1) == 0
        ok_tet &= sp.simplify((e0.T * Mt * v1)[0]) == 0 and sp.simplify((v1.T * Mt * v2)[0] - (v1.T * M * v2)[0]) == 0
    chk(ok_det, "S1a_det_gtilde_equals_X_det_g")
    chk(ok_inv, "S1b_inverse_gtilde_equals_ginv_plus_(1-1/X)uu")
    chk(ok_n, "S1c_comoving_density_unchanged")
    chk(ok_tet, "S1d_tetrad_e0_X^-1/2_u_spatial_unchanged")
    # ---- S2 boosted aether in flat g: sqrt(-g~), source sigma = e^{-3phi} T~^{mn} u_m u_n = e^{-phi} eps (comoving fluid)
    w = sp.Symbol("w", real=True); gam = 1 / sp.sqrt(1 - w ** 2)
    eta = sp.diag(-1, 1, 1, 1); u_up = sp.Matrix([gam, gam * w, 0, 0]); u_dn = eta * u_up
    E = sp.exp(-2 * phi)
    gt = eta + (1 - E) * u_dn * u_dn.T
    gti = eta.inv() + (1 - 1 / E) * u_up * u_up.T
    chk(sp.simplify(gt * gti - sp.eye(4)) == sp.zeros(4, 4), "S2a_boosted_inverse")
    chk(sp.simplify(sp.sqrt(-gt.det()) - sp.exp(-phi)) == 0, "S2b_sqrt_gtilde_equals_e^-phi")
    eps, p = sp.symbols("epsilon p", positive=True)
    Ut = sp.exp(phi) * u_up
    Tt = (eps + p) * Ut * Ut.T + p * gti
    sig = sp.simplify(sp.exp(-3 * phi) * (u_dn.T * Tt * u_dn)[0])
    chk(sp.simplify(sig - sp.exp(-phi) * eps) == 0, "S2c_source_sigma_equals_e^-phi_eps", str(sig))
    chk(sp.simplify((Ut.T * gt * Ut)[0] + 1) == 0, "S2d_fluid_velocity_unit_on_gtilde")
    # ---- S3 force of matter on the aether: F_m ~ g_{ma} T~^{an} u_n ; transverse part vanishes for comoving matter,
    #      is linear in the tilt w_f for matter moving through the aether (aether at rest, matter with velocity w_f)
    wf = sp.Symbol("w_f", real=True); gf = 1 / sp.sqrt(1 - wf ** 2)
    ua = sp.Matrix([1, 0, 0, 0]); ua_dn = eta * ua
    gt0 = eta + (1 - E) * ua_dn * ua_dn.T; gti0 = eta.inv() + (1 - 1 / E) * ua * ua.T
    Vf = sp.Matrix([gf, gf * wf, 0, 0]); nrmf = sp.sqrt(-(Vf.T * gt0 * Vf)[0]); Uf = Vf / nrmf
    Tf = (eps + p) * Uf * Uf.T + p * gti0
    Fm = eta * Tf * ua_dn
    Fperp = sp.simplify(Fm[1])
    chk(sp.simplify(Fperp.subs(wf, 0)) == 0, "S3a_no_transverse_force_comoving")
    lead = sp.simplify(sp.series(Fperp, wf, 0, 2).removeO().coeff(wf, 1))
    chk(sp.simplify(lead) != 0, "S3b_transverse_force_linear_in_tilt", str(lead))
    # ---- S4 point particle on g~ in the aether frame: L = -m c^2 sqrt(X - v^2/c^2)
    m_, v_, c_ = sp.symbols("m v c", positive=True)
    Lp = -m_ * c_ ** 2 * sp.sqrt(sp.exp(-2 * phi) - v_ ** 2 / c_ ** 2)
    ser = sp.series(Lp, v_, 0, 3).removeO()
    chk(sp.simplify(ser.coeff(v_, 0) + m_ * c_ ** 2 * sp.exp(-phi)) == 0, "S4a_rest_energy_m_c2_e^-phi")
    chk(sp.simplify(ser.coeff(v_, 2) - m_ * sp.exp(phi) / 2) == 0, "S4b_inertial_mass_m_e^phi")
    # ---- S5 weak field: proper time of a static clock on g~, phi = x U: universal (1 + x) U, alpha_rs = 0
    U, x = sp.symbols("U x", positive=True)
    dtau = sp.sqrt(sp.exp(-2 * x * U) * (1 - 2 * U))
    s5 = sp.series(dtau, U, 0, 2).removeO()
    chk(sp.simplify(s5 - (1 - (1 + x) * U)) == 0, "S5a_clock_rate_1_minus_(1+x)U")
    acc = sp.simplify(-sp.diff(sp.series(-m_ * c_ ** 2 * dtau, U, 0, 2).removeO(), U) / (m_ * c_ ** 2))      # force per unit m c^2 dU
    chk(sp.simplify(acc + (1 + x)) == 0, "S5b_test_body_coupling_(1+x)")
    ars = sp.simplify(-s5.coeff(U, 1) / (-acc) - 1)          # clock-rate coefficient over test-body coefficient, minus 1
    chk(ars == 0, "S5c_redshift_alpha_rs_zero")
    # ---- S6 gamma: photons on g~ (T5 of the u-frame package from the action)
    g00 = sp.series(sp.exp(-2 * x * U) * (1 - 2 * U), U, 0, 2).removeO()       # -g~_00 in the aether frame
    UN = sp.simplify((1 - g00) / 2)                                           # Newtonian potential felt by matter
    gam_em = sp.simplify(U / UN)                                              # g~_ij = g_ij = 1 + 2 U = 1 + 2 gamma U_N
    chk(sp.simplify(1 - gam_em - x / (1 + x)) == 0, "S6a_one_minus_gamma_x_over_1_plus_x", str(sp.simplify(1 - gam_em)))
    gam_gw = sp.simplify(2 * U / ((1 + x) * U) - 1)
    chk(sp.simplify(gam_gw - gam_em + x / (1 + x)) == 0, "S6b_gamma_GW_minus_gamma_EM")
    # ---- S7 null cones: g~ in the aether frame has c_EM = e^{-phi} (units of the g cone); Jacobson redefinition
    vv = sp.Symbol("vv", positive=True)
    cone = sp.solve(sp.Eq(-sp.exp(-2 * phi) + vv ** 2, 0), vv)
    chk(any(sp.simplify(s - sp.exp(-phi)) == 0 for s in cone), "S7a_light_cone_speed_e^-phi")
    c13 = sp.Symbol("c13", real=True)
    c13p = 1 + X * (c13 - 1)                            # Jacobson 2008 Eq. (3) with zeta = X
    cT2 = sp.simplify((1 / (1 - c13p)).subs(c13, 0))
    chk(sp.simplify(cT2 - 1 / X) == 0, "S7b_redefined_spin2_speed_e^{2phi}", str(cT2))
    # ---- S8 Tolman: M = I_eps + 3 I_p; K = I_eps / M (micro fluid limit), K_BD = (I_eps - 3 I_p)/M
    Ie, Ip, Mm = sp.symbols("I_eps I_p M", positive=True)
    sF = sp.simplify(((1 - Ie / Mm) / 2).subs(Ie, Mm - 3 * Ip)); sC = sp.simplify(((1 - (Ie - 3 * Ip) / Mm) / 2).subs(Ie, Mm - 3 * Ip))
    chk(sp.simplify(sF / sC - sp.Rational(1, 2)) == 0, "S8_tolman_s_over_sBD_one_half")
    # ---- S9 preferred frame (T4 of the u-frame package, linear order): alpha1 = -4 kappa, alpha2 = 0
    kap, Uu, a1, a2, a3 = sp.symbols("kappa U_p alpha_1 alpha_2 alpha_3", real=True)
    ww = sp.Symbol("ww", positive=True); g2 = 1 / (1 - ww ** 2)
    ph = kap * Uu * g2
    d00 = sp.series(2 * ph * g2, ww, 0, 3).removeO(); d0i = sp.series(2 * ph * g2 * ww, ww, 0, 2).removeO()
    c00 = sp.expand(d00 - 2 * kap * Uu).coeff(ww, 2) / Uu; c0i = sp.expand(d0i).coeff(ww, 1) / Uu
    sol = sp.solve([sp.Eq(-(a1 - a3), c00), sp.Eq(a2, 0), sp.Eq(-a1 / 2, c0i), sp.Eq(a3, 0)], [a1, a2, a3], dict=True)
    chk(len(sol) == 1 and sp.simplify(sol[0][a1] + 4 * kap) == 0 and sol[0][a2] == 0, "S9_alpha1_minus_4kappa_alpha2_zero", [str(sol[0][a1]), str(sol[0][a2])])
    # ---- S10 Yukawa field of a point source solves (nabla^2 - 1/lambda^2) phi = 0 for r > 0
    r, lam, GMc = sp.symbols("r lambda GM_c2", positive=True)
    phy = x * GMc * sp.exp(-r / lam) / r
    lap = sp.diff(r ** 2 * sp.diff(phy, r), r) / r ** 2
    chk(sp.simplify(lap - phy / lam ** 2) == 0, "S10_yukawa_solution")
    # ---- S11 aether PPN (Foster & Jacobson 2006 Eqs. 10, 11, 15) at c13 = 0
    c1, c2, c14 = sp.symbols("c1 c2 c14", positive=True)
    c3 = -c1; c4 = c14 - c1
    den = 2 * c1 - c1 ** 2 + c3 ** 2
    al1 = -8 * (c3 ** 2 + c1 * c4) / den
    al2 = (0 - c14) ** 2 / (c2 * (2 - c14)) - (0 + 2 * c1 * c14 * (1 - 2 * c14) + (c1 ** 2 - c3 ** 2) * (4 + 7 * c14)) / ((2 - c14) * den)
    cs2 = c2 * (2 - c14) / (c14 * (2 + 3 * c2)); cv2 = (c1 - c1 ** 2 / 2 + c3 ** 2 / 2) / c14
    chk(sp.simplify(al1 + 4 * c14) == 0, "S11a_aether_alpha1_minus_4c14")
    chk(sp.simplify(al2 + c14 / 2 * (1 - 1 / cs2)) == 0, "S11b_aether_alpha2_from_spin0_speed")
    chk(sp.simplify(al2 - c14 * (c14 + 2 * c2 * c14 - c2) / (c2 * (2 - c14))) == 0, "S11c_matches_Oost_3.21")
    chk(sp.simplify(cv2 - c1 / c14) == 0, "S11d_spin1_speed_c1_over_c14")
    # ---- S12 Maxwell on g~ (time-rescaled) with f(phi): plane-wave speed e^{-phi}, independent of f
    Ex, Bx, k, om, fv = sp.symbols("E_x B_x k omega f", positive=True)
    Lmw = fv * (Ex ** 2 / (2 * X ** sp.Rational(1, 2)) - X ** sp.Rational(1, 2) * Bx ** 2 / 2)      # sqrt(-g~) L on diag(-X,1,1,1)
    disp = sp.solve(sp.Eq(sp.diff(Lmw, Ex, 2) * om ** 2 + sp.diff(Lmw, Bx, 2) * k ** 2, 0), om)
    chk(any(sp.simplify(s / k - sp.sqrt(X)) == 0 for s in disp), "S12a_EM_speed_sqrtX_independent_of_f")
    # conformal invariance of Maxwell in 4D
    Fs = sp.symbols("e1:4 b1:4", real=True)
    e1, e2, e3, b1, b2, b3 = Fs
    Fl = sp.Matrix([[0, -e1, -e2, -e3], [e1, 0, b3, -b2], [e2, -b3, 0, b1], [e3, b2, -b1, 0]])
    aa = sp.symbols("a0:4", positive=True); Om = sp.Symbol("Omega", positive=True)
    def LM(gm):
        gi = gm.inv(); sg = sp.sqrt(-gm.det())
        return sp.simplify(-sp.Rational(1, 4) * sg * sum(gi[m1, m2] * gi[n1, n2] * Fl[m1, n1] * Fl[m2, n2] for m1 in range(4) for n1 in range(4) for m2 in range(4) for n2 in range(4)))
    gD = sp.diag(-aa[0], aa[1], aa[2], aa[3])
    chk(sp.simplify(LM(Om ** 2 * gD) - LM(gD)) == 0, "S12b_maxwell_conformally_invariant")
    # ---- S13 alpha(phi) for f = e^{beta phi}: Coulomb energy q^2/(4 pi eps0 f r) -> dln alpha/dphi = -beta
    be, q_, e0_, rr = sp.symbols("beta q epsilon_0 r_0", positive=True)
    EC = q_ ** 2 / (4 * sp.pi * e0_ * sp.exp(be * phi) * rr)
    chk(sp.simplify(sp.diff(sp.log(EC), phi) + be) == 0, "S13_dln_alpha_dphi_minus_beta")
    # ---- S14 body coupling with an alpha-dependent mass: L = -m(phi) e^{-phi} c^2, dln m/dphi = -beta Q -> factor (1 + beta Q)
    Q = sp.Symbol("Q", real=True); m0 = sp.Symbol("m0", positive=True)
    mphi = m0 * (1 + Q * (sp.exp(-be * phi) - 1))          # EM part of the mass scales with alpha ~ e^{-beta phi}
    Lb = -mphi * sp.exp(-phi) * c_ ** 2
    fac = sp.simplify((sp.diff(Lb, phi) / (m0 * c_ ** 2)).subs(phi, 0))
    chk(sp.simplify(fac - (1 + be * Q)) == 0, "S14_body_scalar_charge_1_plus_beta_Q")
    # ---- S15 Eotvos ratio, leading order in beta
    QA, QB, QE = sp.symbols("Q_A Q_B Q_E", real=True)
    aA = 1 + x * (1 + be * QE) * (1 + be * QA); aB = 1 + x * (1 + be * QE) * (1 + be * QB)
    et = 2 * (aA - aB) / (aA + aB)
    lead_b = sp.simplify(sp.series(et, be, 0, 2).removeO().coeff(be, 1))
    chk(sp.simplify(lead_b - x * (QA - QB) / (1 + x)) == 0, "S15_eta_leading_x_beta_dQ_over_1_plus_x")
    # ---- S16 clock ratios: nu_i ~ alpha^{kappa_i}; phi = x U, U = -Phi/c^2 -> (c^2/alpha) dalpha/dPhi = beta x
    Phi_, k1, k2 = sp.symbols("Phi kappa_1 kappa_2", real=True)
    al = sp.exp(-be * x * (-Phi_ / c_ ** 2))
    chk(sp.simplify(c_ ** 2 * sp.diff(sp.log(al), Phi_) - be * x) == 0, "S16a_clock_coefficient_beta_x")
    chk(sp.simplify(sp.diff(sp.log(al ** k1 / al ** k2), Phi_) * c_ ** 2 - (k1 - k2) * be * x) == 0, "S16b_ratio_modulation_dkappa_beta_x")
    # ---- S17 parity-odd term L = 1/2(E^2 - B^2) + theta(t) E.B: helicity dispersion and rotation Delta chi = Delta theta / 2
    th = sp.Symbol("thetadot", positive=True)
    Mh = sp.Matrix([[k ** 2 - om ** 2, sp.I * th * k], [-sp.I * th * k, k ** 2 - om ** 2]])
    roots = sp.solve(sp.Eq(Mh.det(), 0), om)
    pos = sorted([s for s in roots if sp.simplify(s.subs({k: 10, th: 1})).is_positive], key=lambda s: float(s.subs({k: 10, th: 1})))
    chk(len(pos) == 2, "S17a_two_helicity_branches")
    half = sp.series((pos[1] - pos[0]) / 2, th, 0, 2).removeO()
    chk(sp.simplify(half - th / 2) == 0, "S17b_rotation_rate_thetadot_over_2")
    # ---- S18 parity-odd density is metric independent: sqrt(-g) F_{mn} F~^{mn} = (1/2) eps^{mnrs} F_{mn} F_{rs}
    from sympy.combinatorics import Permutation
    def FFd(gm):
        sg = sp.sqrt(-gm.det())
        tot = 0
        for (a, b, c, d) in __import__("itertools").permutations(range(4)):
            sgn = Permutation([a, b, c, d]).signature()
            tot += sgn * Fl[a, b] * Fl[c, d]
        return sp.simplify(sg * (tot / (2 * sg)))               # sqrt(-g) * F_{mn} (1/(2 sqrt(-g)) eps^{mnrs} F_{rs})
    chk(sp.simplify(FFd(gD) - FFd(Om ** 2 * gD)) == 0 and sp.simplify(FFd(gD) + 4 * (e1 * b1 + e2 * b2 + e3 * b3)) == 0, "S18_FFdual_metric_independent")
    out["n_assertions"] = cnt[0]
    return out

# ================================================================================================ R: U2-Y numbers from the action
def rederive(S):
    import sympy as sp
    x = X_B; xs, kap = sp.symbols("x kappa")
    omg_expr = sp.sympify(S["S6a_one_minus_gamma_x_over_1_plus_x"]); a1_expr = sp.sympify(S["S9_alpha1_minus_4kappa_alpha2_zero"][0])
    f_omg = lambda xx: float(omg_expr.subs(xs, xx)); f_a1 = lambda kk: float(a1_expr.subs(kap, kk))
    o = dict(x_bench=x, omg_bench=f_omg(x), alpha1_weak=f_a1(x / (1 + x)))
    Kc = 1 - GATE["white_dwarfs"]["WD_0.181"]["threeP_over_Mc2"]
    a1h = {}
    for e in EOS:
        kk = x * ns_K(e, 1.46) * Kc; a1h[e] = f_a1(kk / (1 + kk))
    o["alpha1hat_J1738"] = a1h
    lo95 = B["a1hat"]["lo"]; Kmax = max(ns_K(e, 1.46) for e in EOS) * Kc
    kcap = -lo95 / 4.0; kcap = kcap / (1 - kcap)
    o["alphaY_cap_alpha1hat"] = 4 * PI * kcap / Kmax
    xlo = 3 * SIG_MORE / (1 - 3 * SIG_MORE); o["alphaY_more_lo"] = 4 * PI * xlo
    o["alphaY_cap_cassini"] = 4 * PI * CAS / (1 - CAS)
    hi = min(CAP6, o["alphaY_cap_alpha1hat"], o["alphaY_cap_cassini"]); o["window"] = [o["alphaY_more_lo"], hi]
    pb = {"J1738+0333": 0.3547907398724, "J0348+0432": 0.102424062722, "J2222-0137": 2.44576437,
          "J1909-3744": 1.533449474305, "J0737-3039A/B": 0.1022515592973}
    o["lambda_min"] = 10 * max(C * v * DAY / (2 * PI) for v in pb.values())
    o["lambda_valid_max"] = 100 * PC
    o["mass_eV_range"] = [HBAR * C / o["lambda_valid_max"] / EV, HBAR * C / o["lambda_min"] / EV]
    rho_loc = UB["rho_loc"] * MSUN / PC ** 3; rho_dm = UB["rho_dm"] * MSUN / PC ** 3; rho_m = OM * 3 * H0 ** 2 / (8 * PI * G)
    o["rho_loc_SI"] = rho_loc; o["rho_mean_SI"] = rho_m
    def track(rho, lam_):
        return 4 * PI * x * G * rho * lam_ ** 2 / C ** 2
    lv = o["lambda_valid_max"]
    segs = [(rho_loc, 2e3 * PC), (rho_dm, 3e5 * PC), (rho_loc, 2e3 * PC), (rho_dm, 3e5 * PC), (rho_m, D_GW)]
    o["dc_eff_at_lvalid"] = sum(track(rr, lv) * L for rr, L in segs) / D_GW
    o["dgamma_eff_at_lvalid"] = -x * 4 * PI * G * rho_loc * lv ** 2 / (C ** 2 * PHI_MW)
    o["phi_local_at_lvalid"] = track(rho_loc, lv); o["phi_cosmic_tracking_at_lvalid"] = track(rho_m, lv)
    cmax = max(float(r["C"]) for r in NSROWS if abs(float(r["M"]) - 2.01) < 1e-6)
    o["c_tilt_min"] = 12 * x * cmax ** 2
    o["c14_room_alpha1hat"] = (-lo95 - (-min(a1h.values()))) / 4.0
    o["sep_J0337_SLy"] = SEP_F1["per_eos"]["SLy"]; o["sep_J0337_range"] = [SEP_F1["min"], SEP_F1["max"]]
    o["eta_TiPt"] = F1["eta_bench"]; o["eta_BeTi"] = F1["eta_bench_EW_BeTi"]
    o["s_ratio_rows_max_abs_dev"] = max(abs(float(r["s_fluid"]) / float(r["s_conf"]) - 0.5) for r in NSROWS)
    o["s_ratio"] = 0.5
    o["phi_lab"] = x * (GM_SUN / AU + GM_E / R_E) / C ** 2
    # comparison with the u-frame package (same inputs, independent code path through the action's expressions)
    U2 = UF["U2"]
    pairs = [("omg_bench", o["omg_bench"], U2["omg_bench"]), ("alpha1_weak", o["alpha1_weak"], U2["alpha1_weak"]),
             ("alphaY_window_lo", o["window"][0], U2["window"][0]), ("alphaY_window_hi", o["window"][1], U2["window"][1]),
             ("lambda_min", o["lambda_min"], U2["lambda_min"]), ("lambda_valid_max", o["lambda_valid_max"], U2["lambda_valid_max"]),
             ("dc_eff_at_lvalid", o["dc_eff_at_lvalid"], U2["dc_eff_at_lvalid"]), ("dgamma_eff_at_lvalid", o["dgamma_eff_at_lvalid"], U2["dgamma_eff_at_lvalid"]),
             ("c_tilt_min", o["c_tilt_min"], U2["c_tilt_min"]), ("c14_room_alpha1hat", o["c14_room_alpha1hat"], U2["c14_room_alpha1hat"]),
             ("mass_eV_lo", o["mass_eV_range"][0], U2["mass_eV_range"][0]), ("mass_eV_hi", o["mass_eV_range"][1], U2["mass_eV_range"][1]),
             ("phi_lab", o["phi_lab"], UF["U3c"]["phi_lab"])]
    pairs += [("alpha1hat_" + e, a1h[e], U2["alpha1hat_J1738"][e]) for e in EOS]
    o["compare_u_frame"] = {k: dict(action=a, u_frame=b, rel_diff=abs(a - b) / abs(b)) for k, a, b in pairs}
    o["compare_u_frame_max_rel_diff"] = max(v["rel_diff"] for v in o["compare_u_frame"].values())
    assert o["compare_u_frame_max_rel_diff"] < 1e-9, o["compare_u_frame_max_rel_diff"]
    return o

# ================================================================================================ A: aether benchmark point
def aether(R):
    c14 = AE["c14"]; c2_0 = c14 / (1 - 2 * c14); c2 = c2_0 + AE["dc2"]
    ob = aether_obs(AE["c1"], AE["c13"], c14, c2)
    o = {k: float(v) for k, v in ob.items()}
    o["dc2"] = float(AE["dc2"]); o["c2_spin0_luminal"] = float(c2_0)
    o["dc2_max_alpha2hat"] = float(c2_for_alpha2(c14, Fr(str(B["a2hat"]["b"]))) - c2_0)
    o["dc2_max_alpha2_oost"] = float(c2_for_alpha2(c14, Fr(str(B["oost"]["a2_oost"]))) - c2_0)
    o["dc2_max_alpha2_weak"] = float(c2_for_alpha2(c14, Fr(str(B["weak"]["a2"]))) - c2_0)
    o["dc2_rel_window_alpha2hat"] = o["dc2_max_alpha2hat"] / float(c2_0)
    tal = R["alpha1hat_J1738"]
    o["alpha1hat_total"] = {e: tal[e] + o["alpha1"] for e in EOS}
    o["alpha1_weak_total"] = R["alpha1_weak"] + o["alpha1"]
    o["alpha2_total"] = 0.0 + o["alpha2"]; o["alpha2_TAL_quadratic_scale"] = R["x_bench"] ** 2
    ok = dict(c13=abs(o["c13"]) <= B["oost"]["c13"], c14_le_c1=o["c14"] <= o["c1"], c14_room=o["c14"] <= R["c14_room_alpha1hat"],
              c14_oost=0 < o["c14"] <= B["oost"]["c14_max"], tilt=o["c1"] >= R["c_tilt_min"],
              speeds=min(o["speed2_spin2"], o["speed2_spin1"], o["speed2_spin0"]) >= 1.0,
              energies=o["energy_spin1"] > 0 and o["energy_spin0"] > 0,
              bbn=abs(o["Gcosmo_over_GN"] - 1) < 1.0 / 8.0,
              a1hat=all(B["a1hat"]["lo"] <= v <= B["a1hat"]["hi"] for v in o["alpha1hat_total"].values()),
              a1weak=abs(o["alpha1_weak_total"]) < B["weak"]["a1"], a2weak=abs(o["alpha2_total"]) < B["weak"]["a2"],
              a2hat=abs(o["alpha2_total"]) < B["a2hat"]["b"])
    o["checks"] = ok; o["all_ok"] = all(ok.values())
    o["spin0_speed_minus_1"] = float(ob["speed2_spin0"] - 1)
    o["min_speed2_minus_1"] = float(min(ob["speed2_spin2"], ob["speed2_spin1"], ob["speed2_spin0"]) - 1)
    o["spin2_speed_minus_1"] = float(ob["speed2_spin2"] - 1)
    return o

# ================================================================================================ E: extra EM coupling
def em(R):
    x = X_B
    rows = []; Q = {}
    for m in ("Be", "Al", "Ti", "Pt", "TiAlV", "PtRh", "Earth"):
        q, q2 = mat_Q(m); Q[m] = q
        rows.append(dict(material=m, Q_e_DD21=q, Qprime_e_DD25=q2, DD_table_Qprime=B["dd"]["table"].get(m, float("nan"))))
    QE = Q["Earth"]
    def solve_beta(target, QA, QB):
        b = target * (1 + x) / (x * (QA - QB))
        for _ in range(6):
            f = eta_em(b, QA, QB, QE) - target; h = abs(b) * 1e-6 + 1e-30
            d = (eta_em(b + h, QA, QB, QE) - eta_em(b - h, QA, QB, QE)) / (2 * h); b -= f / d
        return b
    bb = []
    def wep(key, label, e, QA, QB):
        sig = math.hypot(e["stat"], e["syst"]); Lm = lim(e); dQ = QA - QB
        b1 = solve_beta(Lm, QA, QB); b2 = solve_beta(-Lm, QA, QB)
        bmax = min(abs(b1), abs(b2))
        lo, hi = sorted([solve_beta(e["c"] - 2 * sig, QA, QB), solve_beta(e["c"] + 2 * sig, QA, QB)])
        resid = abs(eta_em(b1, QA, QB, QE)) / Lm - 1
        bb.append(dict(test=key, label=label, measured=e["c"], sigma=sig, limit=Lm, coefficient=x * dQ / (1 + x), dQ=dQ,
                       beta_max=bmax, beta_lo_2sigma=lo, beta_hi_2sigma=hi, d_e_max=bmax * math.sqrt(x), solve_resid=resid))
    wep("MICROSCOPE", "MICROSCOPE Ti-Pt (TiAlV/PtRh)", B["microscope"], Q["TiAlV"], Q["PtRh"])
    wep("EW_BeTi", "Eot-Wash Be-Ti", B["ew_beti"], Q["Be"], Q["Ti"])
    wep("EW_BeAl", "Eot-Wash Be-Al", B["ew_beal"], Q["Be"], Q["Al"])
    ck = B["clock_alpha"]; sig = ck["stat"]
    bb.append(dict(test="CLOCK_alpha", label="Yb+ E3/E2 annual (Lange 2021)", measured=ck["c"], sigma=sig, limit=LIM_CLK, coefficient=x, dQ=float("nan"),
                   beta_max=LIM_CLK / x, beta_lo_2sigma=(ck["c"] - 2 * sig) / x, beta_hi_2sigma=(ck["c"] + 2 * sig) / x, d_e_max=LIM_CLK / x * math.sqrt(x), solve_resid=0.0))
    o = dict(Q=Q, bounds={r["test"]: r for r in bb})
    o["beta_best"] = min(r["beta_max"] for r in bb); o["beta_best_test"] = min(bb, key=lambda r: r["beta_max"])["test"]
    o["clock_over_microscope"] = o["bounds"]["CLOCK_alpha"]["beta_max"] / o["bounds"]["MICROSCOPE"]["beta_max"]
    o["eta_TiPt_pure_dQ"] = Q["Ti"] - Q["Pt"]
    o["eta_pairs"] = {}
    for (pa, pb_) in (("Al", "Pt"), ("Ti", "Pt"), ("TiAlV", "PtRh"), ("Be", "Ti"), ("Be", "Al")):
        cpb = x * (Q[pa] - Q[pb_]) / (1 + x)
        o["eta_pairs"][pa + "-" + pb_] = dict(dQ=Q[pa] - Q[pb_], eta_per_beta=cpb, eta_at_beta_best=eta_em(o["beta_best"], Q[pa], Q[pb_], QE))
    # clock modulation over the annual solar distance (amplitude, Lange's Delta Phi / c^2)
    dP = ck["dPhi"]; bmic = o["bounds"]["MICROSCOPE"]["beta_max"]
    o["dalpha_over_alpha_annual_at_beta_best"] = bmic * x * dP
    o["amp_YbE3E2_at_beta_best"] = abs(ck["kappa_E3E2"]) * bmic * x * dP
    o["amp_Th229_at_beta_best"] = B["th229"]["K"] * bmic * x * dP
    o["amp_YbE3E2_over_meas_sigma"] = o["amp_YbE3E2_at_beta_best"] / ck["amp_E3E2_err"]
    o["amp_Th229_over_meas_sigma"] = o["amp_Th229_at_beta_best"] / ck["amp_E3E2_err"]
    o["yukawa_factor_1AU_at_lmin"] = (1 + AU / R["lambda_min"]) * math.exp(-AU / R["lambda_min"])
    cm = []
    b = 1e-9
    while b <= 1.0001e-1:
        cm.append(dict(beta=b, amp_YbE3E2=abs(ck["kappa_E3E2"]) * b * x * dP, amp_Th229=B["th229"]["K"] * b * x * dP,
                       excluded_by_microscope=int(b > bmic), excluded_by_clock=int(b > o["bounds"]["CLOCK_alpha"]["beta_max"])))
        b *= 10 ** 0.125
    # cosmological alpha: tracking phi ~ rho_m lambda^2 -> phi_dot = -3 H0 phi
    yr = 365.25 * DAY
    lv = R["lambda_valid_max"]
    o["adot_over_alpha_per_yr_at_beta_best"] = bmic * 3 * H0 * yr * R["phi_cosmic_tracking_at_lvalid"]
    zf = (1 + B["z_dec"]) ** 3
    o["phi_dec_at_lvalid"] = R["phi_cosmic_tracking_at_lvalid"] * zf
    o["dalpha_dec_at_beta_best"] = bmic * o["phi_dec_at_lvalid"]
    o["source_shift_xbetaQ_max"] = x * bmic * max(Q.values())
    # birefringence: Delta chi = |theta_1| |Delta phi| / 2
    chi_cmb = (B["cmb_ek"]["c"] + 2 * B["cmb_ek"]["hi"]) * DEG; chi_rg = (abs(B["rg_uv"]["c"]) + 2 * B["rg_uv"]["err"]) * DEG
    o["chi_max_cmb_rad"] = chi_cmb; o["chi_max_rg_rad"] = chi_rg
    rho_loc, rho_m = R["rho_loc_SI"], R["rho_mean_SI"]
    def dphi_cmb(lam_):
        return 4 * PI * x * G * lam_ ** 2 / C ** 2 * (rho_m * zf - rho_loc)
    dphi_rg = R["phi_lab"]
    o["dphi_cmb_at_lvalid"] = dphi_cmb(lv); o["dphi_cmb_at_lmin"] = dphi_cmb(R["lambda_min"]); o["dphi_rg"] = dphi_rg
    o["theta1_max_cmb_at_lvalid"] = 2 * chi_cmb / abs(dphi_cmb(lv)); o["theta1_max_cmb_at_lmin"] = 2 * chi_cmb / abs(dphi_cmb(R["lambda_min"]))
    o["theta1_max_rg"] = 2 * chi_rg / dphi_rg
    o["theta1_for_cmb_central_at_lvalid"] = 2 * B["cmb_ek"]["c"] * DEG / abs(dphi_cmb(lv))
    o["chi_at_theta1_unity_cmb_lvalid_rad"] = 0.5 * abs(dphi_cmb(lv))
    o["lambda_cross_cmb_rg"] = math.sqrt(chi_cmb / chi_rg * dphi_rg / abs(dphi_cmb(1.0)))
    ts = []
    lam_ = 1e13
    while lam_ <= 1e20 * 1.0001:
        ts.append(dict(lambda_m=lam_, dphi_cmb=dphi_cmb(lam_), theta1_max_cmb=2 * chi_cmb / abs(dphi_cmb(lam_)), theta1_max_rg=2 * chi_rg / dphi_rg,
                       in_window=int(R["lambda_min"] * 0.9999 <= lam_ <= lv * 1.0001), tracking_valid=int(lam_ <= lv * 1.0001)))
        lam_ *= 10 ** 0.125
    o["beta_sign_note"] = "f(phi) = exp(+beta phi) multiplies F^2, so alpha ~ 1/f and Delta alpha/alpha = -beta Delta phi; with exp(-beta phi) the sign of beta flips"
    return o, rows, bb, cm, ts

# ================================================================================================ T: test table
PA, CO, PR, CN, OP, PM = "pass", "conditional", "prediction", "constrained", "open", "parameter"
def tests(S, R, AEo, E, X):
    x = X_B; nan = float("nan"); T = []
    def row(key, en, hu, val, lo, hi, st, note_en, note_hu):
        T.append(dict(key=key, test_en=en, test_hu=hu, value=val, bound_lo=lo, bound_hi=hi, status=st, note_en=note_en, note_hu=note_hu))
    row("fluid", "fluid limit = II-Fluid source e^-phi eps", "folyadékhatár = II-Fluid forrás e^-phi eps", 0.0, nan, nan, PA, "exact identity (S1, S2)", "egzakt azonosság (S1, S2)")
    row("tolman", "s / s_BD (Tolman)", "s / s_BD (Tolman)", R["s_ratio"], 0.5, 0.5, PA, "TAL-BD difference kept", "a TAL-BD különbség megmarad")
    row("wep_mic", "MICROSCOPE eta(Ti,Pt)", "MICROSCOPE eta(Ti,Pt)", R["eta_TiPt"], -LIM_MIC, LIM_MIC, PA, "beta = 0", "beta = 0")
    row("wep_ew", "Eot-Wash eta(Be,Ti)", "Eöt-Wash eta(Be,Ti)", R["eta_BeTi"], -LIM_BETI, LIM_BETI, PA, "beta = 0", "beta = 0")
    row("cassini", "Cassini 1 - gamma", "Cassini 1 - gamma", R["omg_bench"], 0.0, CAS, PA, "photons on g~", "fotonok g~-n")
    row("more", "MORE 1 - gamma (sigma units)", "MORE 1 - gamma (szigmában)", R["omg_bench"] / SIG_MORE, 3.0, nan, PR, "detectable at 3 sigma", "3 szigmán kimutatható")
    row("sep", "PSR J0337 Delta (SLy)", "PSR J0337 Delta (SLy)", R["sep_J0337_SLy"], -LIM_SEP, LIM_SEP, PA, "F1 charges from the action", "F1 töltések a hatásból")
    row("cgw", "c_GW - c_EM (path mean)", "c_GW - c_EM (útátlag)", R["dc_eff_at_lvalid"], GW_LO, GW_HI, PA, "lambda = 100 pc", "lambda = 100 pc")
    row("shapiro", "gamma_GW - gamma_EM", "gamma_GW - gamma_EM", R["dgamma_eff_at_lvalid"], B["shapiro"]["lo"], B["shapiro"]["hi"], PA, "lambda = 100 pc", "lambda = 100 pc")
    SF = X["strong_field"]; RD = X["radiative"]; PRm = X["parameters"]
    row("a1hat", "alpha1-hat J1738 (TAL + aether with NS sensitivities, SLy)", "alpha1-kalap J1738 (TAL + éter NS-érzékenységgel, SLy)", SF["J1738_SLy"]["alpha1hat_total"],
        B["a1hat"]["lo"], B["a1hat"]["hi"], PA, "Gupta et al. 2021 Eq. (80), (A.14); all six EOS pass", "Gupta és mtsai 2021, (80), (A.14); mind a hat EOS megfelel")
    row("a1hat_j1909", "alpha1-hat J1909 (TAL + aether with NS sensitivities, SLy)", "alpha1-kalap J1909 (TAL + éter NS-érzékenységgel, SLy)", SF["J1909_SLy"]["alpha1hat_total"],
        -XT.S["liu"]["a1"], XT.S["liu"]["a1"], PA, "Liu et al. 2020 bound; all six EOS pass", "Liu és mtsai 2020 korlát; mind a hat EOS megfelel")
    row("a2hat", "alpha2-hat strong field (solitary pulsars)", "alpha2-kalap erős tér (magányos pulzárok)", SF["alpha2hat_E_part"], -B["a2hat"]["b"], B["a2hat"]["b"], OP,
        "needs |sigma'| < %.1e; sigma' not computed in the literature" % SF["alpha2hat_sigmaprime_max"],
        ("|sigma'| < %.1e kell; sigma' az irodalomban nincs kiszámolva" % SF["alpha2hat_sigmaprime_max"]).replace(".", ","))
    row("a2weak", "weak-field alpha2 (aether, c2 relation)", "gyenge tér alpha2 (éter, c2-reláció)", AEo["alpha2_total"], -B["weak"]["a2"], B["weak"]["a2"], PA,
        "parameter relation c2 = c14/(1-2c14) + dc2", "paraméter-reláció c2 = c14/(1-2c14) + dc2")
    row("weak", "weak-field alpha1 (TAL + aether)", "gyenge tér alpha1 (TAL + éter)", AEo["alpha1_weak_total"], -B["weak"]["a1"], B["weak"]["a1"], PA, "alpha2 = %.1e" % AEo["alpha2_total"], ("alpha2 = %.1e" % AEo["alpha2_total"]).replace(".", ","))
    row("speeds", "aether mode speeds^2 - 1 (min)", "éter módusok sebesség^2 - 1 (min)", AEo["min_speed2_minus_1"], 0.0, nan, PA,
        "no Cherenkov, positive energy", "nincs Cserenkov, pozitív energia")
    row("bbn", "G_cosmo / G_N - 1", "G_cosmo / G_N - 1", AEo["Gcosmo_over_GN"] - 1, -0.125, 0.125, PA, "nucleosynthesis", "nukleoszintézis")
    row("c13", "|c13| (GW speed)", "|c13| (GW-sebesség)", AEo["c13"], 0.0, B["oost"]["c13"], PA, "benchmark", "referencia")
    row("tilt", "aether stiffness c1", "éter merevség c1", AEo["c1"], R["c_tilt_min"], nan, PA, "tilt stability (T3)", "billenési stabilitás (T3)")
    row("lpi", "clock redshift alpha_rs; clock ratios", "óra-vöröseltolódás alpha_rs; óraarányok", 0.0, nan, nan, PA, "all clocks on g~ proper time", "minden óra g~ sajátidején")
    row("lli", "matter-sector Lorentz invariance", "anyagszektor Lorentz-invariancia", 0.0, nan, nan, PA, "one metric g~ for all SM fields", "egyetlen g~ minden SM-mezőre")
    row("em_beta", "extra EM |beta| (MICROSCOPE)", "extra EM |beta| (MICROSCOPE)", E["bounds"]["MICROSCOPE"]["beta_max"], 0.0, nan, CN, "not required by any data", "semmilyen adat nem kívánja")
    row("em_clock", "extra EM |beta| (clocks)", "extra EM |beta| (órák)", E["bounds"]["CLOCK_alpha"]["beta_max"], 0.0, nan, CN, "weaker than MICROSCOPE", "gyengébb a MICROSCOPE-nál")
    row("em_theta", "parity-odd |theta_1| (radio galaxies)", "paritássértő |theta_1| (rádiógalaxisok)", E["theta1_max_rg"], 0.0, nan, CN, "effectively untested", "gyakorlatilag nem tesztelt")
    row("lambda", "Yukawa range lambda [m] (free parameter)", "Yukawa-hatótáv lambda [m] (szabad paraméter)", R["lambda_min"], R["lambda_min"], R["lambda_valid_max"], PM,
        "analysed range; not fixed by the action", "vizsgált tartomány; a hatás nem rögzíti")
    row("alphaY", "alpha_Y (free parameter), allowed maximum", "alpha_Y (szabad paraméter), megengedett maximum", PRm["alphaY_allowed"][1], 0.0, PRm["alphaY_allowed"][1], PM,
        "J1909 alpha1-hat cap; MORE is the falsification channel", "J1909 alpha1-kalap korlát; a MORE a cáfolási csatorna")
    row("micro", "local microscopic action, all SM fields", "lokális mikroszkopikus hatás, minden SM-mező", 0.0, nan, nan, PA, "candidate, after the pre-registrations", "jelölt, az előregisztrációk után")
    row("radiative_matter", "beta from matter loops (g~-covariant regulator)", "beta anyaghurkokból (g~-kovariáns regularizálás)", 0.0, nan, nan, PA,
        "exact: constant phi is a coordinate change of g~", "egzakt: állandó phi a g~ koordinátacseréje")
    row("radiative_mixed", "beta from graviton loops, hard cutoff at M_Pl", "beta gravitonhurkokból, éles levágás M_Pl-nél", RD["beta_graviton_MPl"], 0.0, E["bounds"]["MICROSCOPE"]["beta_max"], OP,
        "below the bound for Lambda < %.1e GeV or dim. reg." % RD["Lambda_max_graviton_GeV"], ("a korlát alatt, ha Lambda < %.1e GeV vagy dim. reg." % RD["Lambda_max_graviton_GeV"]).replace(".", ","))
    row("theta_gen", "generated |theta_1| (upper estimate)", "keltett |theta_1| (felső becslés)", RD["theta1_upper_CP"], 0.0, E["theta1_max_rg"], PA,
        "zero for a twist-free aether; CP-odd factor J", "csavarodásmentes éternél nulla; CP-sértő J-faktor")
    return T

# ================================================================================================ figures
def figures(outdir, R, AEo, E, T, bb, cm, ts):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "svg.hashsalt": "tal", "path.simplify": False})
    META = {"Author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)", "Copyright": "CC BY-NC 4.0 International", "Software": "matplotlib"}
    colmap = {PA: "#4caf50", CO: "#ffb300", PR: "#90caf9", CN: "#ce93d8", OP: "#bdbdbd", PM: "#80deea"}
    L = {"EN": dict(st={PA: "pass", CO: "conditional", PR: "prediction", CN: "constrained", OP: "open", PM: "parameter"},
                    t1="U2-Y test list rerun with the microscopic action (benchmark alpha_Y = %.3e)" % AY_B, h1=["test", "value", "status", "note"],
                    t2="Extra coupling f(phi) F^2: bounds on |beta| (Delta alpha/alpha = -beta Delta phi)", x2="upper bound on |beta|",
                    t3="Annual clock-ratio modulation from the extra EM term", x3="|beta|", y3="fractional amplitude",
                    l3=["Yb+ E3/E2 (|Delta kappa| = 6.95)", "Th-229 nuclear (K = 5900)", "Lange 2021: 1 sigma of the E3/E2 amplitude", "excluded by MICROSCOPE"],
                    t4="Parity-odd theta(phi) F F~: bound on |theta_1| vs Yukawa range", x4="Yukawa range lambda [m]", y4="upper bound on |theta_1|",
                    l4=["CMB (Eskilt & Komatsu 2022)", "UV radio galaxies (di Serego Alighieri et al. 2010)", "U2-Y window", "beyond the tracking estimate"],
                    t5a="Aether couplings: allowed (c14, c1)", t5b="alpha2 of the aether vs c2 offset", x5a="c14", y5a="c1", x5b="c2 - c14/(1 - 2 c14)", y5b="|alpha2|",
                    l5=["tilt stability c1 >= %.2e" % R["c_tilt_min"], "spin-1 speed: c14 <= c1", "alpha1-hat room", "benchmark", "alpha2-hat (95 %)", "weak field (Oost 2018)", "weak field (Will)"]),
         "HU": dict(st={PA: "megfelel", CO: "feltételes", PR: "jóslat", CN: "korlátozott", OP: "nyitott", PM: "paraméter"},
                    t1="Az U2-Y tesztlista a mikroszkopikus hatással (referencia alpha_Y = %s)" % ("%.3e" % AY_B).replace(".", ","), h1=["teszt", "érték", "állapot", "megjegyzés"],
                    t2="Extra f(phi) F^2 csatolás: |beta| korlátai (Delta alpha/alpha = -beta Delta phi)", x2="|beta| felső korlátja",
                    t3="Éves óraarány-moduláció az extra EM tagból", x3="|beta|", y3="relatív amplitúdó",
                    l3=["Yb+ E3/E2 (|Delta kappa| = 6,95)", "Th-229 magóra (K = 5900)", "Lange 2021: az E3/E2 amplitúdó 1 szigmája", "a MICROSCOPE kizárja"],
                    t4="Paritássértő theta(phi) F F~: |theta_1| korlátja a Yukawa-hatótáv függvényében", x4="Yukawa-hatótáv lambda [m]", y4="|theta_1| felső korlátja",
                    l4=["CMB (Eskilt és Komatsu 2022)", "UV rádiógalaxisok (di Serego Alighieri és mtsai 2010)", "U2-Y ablak", "a követési becslésen túl"],
                    t5a="Étercsatolások: megengedett (c14, c1)", t5b="Az éter alpha2-je a c2 eltolás függvényében", x5a="c14", y5a="c1", x5b="c2 - c14/(1 - 2 c14)", y5b="|alpha2|",
                    l5=["billenési stabilitás c1 >= %s" % ("%.2e" % R["c_tilt_min"]).replace(".", ","), "spin-1 sebesség: c14 <= c1", "alpha1-kalap tartalék", "referencia", "alpha2-kalap (95 %)", "gyenge tér (Oost 2018)", "gyenge tér (Will)"])}
    for lang, Lg in L.items():
        hu = lang == "HU"
        dec = (lambda t: t.replace(".", ",")) if hu else (lambda t: t)
        def fmt(v):
            if v != v or v == 0.0:
                return "-" if v != v else "0 / exact" if not hu else "0 / egzakt"
            return dec("%.3g" % v)
        # fig1 table
        fig, ax = plt.subplots(figsize=(10.5, 8.6)); ax.axis("off")
        n = len(T); y0 = 0.95; dy = 0.9 / (n + 1)
        xs = [0.0, 0.40, 0.55, 0.69]
        for j, h in enumerate(Lg["h1"]):
            ax.text(xs[j], y0, h, weight="bold", fontsize=8.5, transform=ax.transAxes)
        for i, r in enumerate(T):
            yy = y0 - (i + 1) * dy
            ax.add_patch(plt.Rectangle((xs[2] - 0.005, yy - 0.006), 0.13, dy * 0.85, facecolor=colmap[r["status"]], transform=ax.transAxes, edgecolor="none"))
            ax.text(xs[0], yy, r["test_hu"] if hu else r["test_en"], fontsize=7.6, transform=ax.transAxes)
            v = r["value"] if r["key"] not in ("fluid", "lpi", "lli", "micro", "radiative") else float("nan")
            ax.text(xs[1], yy, fmt(v), fontsize=7.6, transform=ax.transAxes)
            ax.text(xs[2], yy, Lg["st"][r["status"]], fontsize=7.6, transform=ax.transAxes)
            ax.text(xs[3], yy, r["note_hu"] if hu else r["note_en"], fontsize=7.2, transform=ax.transAxes)
        ax.set_title(Lg["t1"], fontsize=10)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig1_tests_%s.png" % lang), dpi=150, metadata=META); plt.close(fig)
        # fig2 beta bounds
        fig, ax = plt.subplots(figsize=(7.6, 3.6))
        labs = {"MICROSCOPE": "MICROSCOPE Ti-Pt", "EW_BeTi": "Eöt-Wash Be-Ti" if hu else "Eot-Wash Be-Ti", "EW_BeAl": "Eöt-Wash Be-Al" if hu else "Eot-Wash Be-Al",
                "CLOCK_alpha": "Yb+ E3/E2 (Lange 2021)"}
        vals = [r["beta_max"] for r in bb]; names = [labs[r["test"]] for r in bb]
        ax.barh(range(len(bb)), vals, color=["#1565c0", "#42a5f5", "#90caf9", "#ef6c00"])
        for i, v in enumerate(vals):
            ax.text(v * 1.15, i, dec("%.2e" % v), va="center", fontsize=8)
        ax.set_yticks(range(len(bb))); ax.set_yticklabels(names); ax.set_xscale("log"); ax.set_xlim(1e-7, 1e0); ax.invert_yaxis()
        ax.set_xlabel(Lg["x2"]); ax.set_title(Lg["t2"], fontsize=9)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig2_beta_bounds_%s.png" % lang), dpi=150, metadata=META); plt.close(fig)
        # fig3 clock modulation
        fig, ax = plt.subplots(figsize=(7.6, 4.4))
        bs = np.array([c["beta"] for c in cm])
        ax.loglog(bs, [c["amp_YbE3E2"] for c in cm], color="#ef6c00", label=Lg["l3"][0])
        ax.loglog(bs, [c["amp_Th229"] for c in cm], color="#6a1b9a", label=Lg["l3"][1])
        ax.axhline(B["clock_alpha"]["amp_E3E2_err"], color="k", ls="--", lw=0.8, label=Lg["l3"][2])
        bm = E["bounds"]["MICROSCOPE"]["beta_max"]
        ax.axvspan(bm, bs[-1], color="#e57373", alpha=0.25, label=Lg["l3"][3])
        ax.set_xlim(bs[0], bs[-1]); ax.set_xlabel(Lg["x3"]); ax.set_ylabel(Lg["y3"]); ax.set_title(Lg["t3"], fontsize=9)
        ax.legend(fontsize=7, loc="upper left"); fig.tight_layout()
        fig.savefig(os.path.join(outdir, "fig3_clock_modulation_%s.png" % lang), dpi=150, metadata=META); plt.close(fig)
        # fig4 theta bound
        fig, ax = plt.subplots(figsize=(7.6, 4.4))
        lam = np.array([t["lambda_m"] for t in ts]); tv = np.array([t["tracking_valid"] for t in ts]) == 1
        tc = np.array([t["theta1_max_cmb"] for t in ts]); tr = np.array([t["theta1_max_rg"] for t in ts])
        ax.loglog(lam[tv], tc[tv], color="#c62828", label=Lg["l4"][0]); il = int(np.where(tv)[0][-1]); ax.loglog(lam[il:], tc[il:], color="#c62828", ls=":")
        ax.loglog(lam, tr, color="#1565c0", label=Lg["l4"][1])
        ax.axvspan(R["lambda_min"], R["lambda_valid_max"], color="#a5d6a7", alpha=0.35, label=Lg["l4"][2])
        ax.axvspan(R["lambda_valid_max"], lam[-1], color="#fff59d", alpha=0.5, label=Lg["l4"][3])
        ax.set_xlim(lam[0], lam[-1]); ax.set_xlabel(Lg["x4"]); ax.set_ylabel(Lg["y4"]); ax.set_title(Lg["t4"], fontsize=9)
        ax.legend(fontsize=7, loc="upper right"); fig.tight_layout()
        fig.savefig(os.path.join(outdir, "fig4_theta_lambda_%s.png" % lang), dpi=150, metadata=META); plt.close(fig)
        # fig5 aether
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 4.0))
        c14g = np.linspace(0, 8e-6, 200)
        a1.fill_between(c14g, np.maximum(c14g, R["c_tilt_min"]), 1e-5, where=c14g <= R["c14_room_alpha1hat"], color="#a5d6a7", alpha=0.6)
        a1.axhline(R["c_tilt_min"], color="#c62828", label=Lg["l5"][0]); a1.plot(c14g, c14g, color="#1565c0", label=Lg["l5"][1])
        a1.axvline(R["c14_room_alpha1hat"], color="#6a1b9a", ls="--", label=Lg["l5"][2])
        a1.plot([AEo["c14"]], [AEo["c1"]], "k*", ms=10, label=Lg["l5"][3])
        a1.set_xlim(0, 8e-6); a1.set_ylim(0, 1e-5); a1.set_xlabel(Lg["x5a"]); a1.set_ylabel(Lg["y5a"]); a1.set_title(Lg["t5a"], fontsize=9); a1.legend(fontsize=6.5, loc="upper left")
        c14f = AE["c14"]; c20 = c14f / (1 - 2 * c14f)
        dg = np.logspace(-12, -5, 200)
        a2v = [abs(float(aether_obs(AE["c1"], Fr(0), c14f, c20 + Fr(float(d)))["alpha2"])) for d in dg]
        a2.loglog(dg, a2v, color="k")
        a2.axhline(B["a2hat"]["b"], color="#c62828", ls="--", label=Lg["l5"][4]); a2.axhline(B["oost"]["a2_oost"], color="#ef6c00", ls=":", label=Lg["l5"][5])
        a2.axhline(B["weak"]["a2"], color="#1565c0", ls="-.", label=Lg["l5"][6])
        a2.plot([AEo["dc2"]], [abs(AEo["alpha2"])], "k*", ms=10, label=Lg["l5"][3])
        a2.set_xlabel(Lg["x5b"]); a2.set_ylabel(Lg["y5b"]); a2.set_title(Lg["t5b"], fontsize=9); a2.legend(fontsize=6.5, loc="upper left")
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig5_aether_%s.png" % lang), dpi=150, metadata=META); plt.close(fig)

# ================================================================================================ compute
def r12(v):
    if isinstance(v, Fr):
        v = float(v)
    if isinstance(v, float):
        if v != v or math.isinf(v):
            return str(v)
        return float("%.12g" % v)
    if isinstance(v, dict):
        return {k: r12(w) for k, w in v.items()}
    if isinstance(v, (list, tuple)):
        return [r12(w) for w in v]
    return v
def wcsv(path, hdr, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(hdr)
        for r in rows:
            w.writerow(["%.10g" % r[h] if isinstance(r[h], float) else r[h] for h in hdr])
def compute(outdir):
    N = {}
    log("symbolic checks"); N["symbolic"] = symbolic()
    log("U2-Y numbers from the action"); N["U2Y"] = R = rederive(N["symbolic"])
    log("aether benchmark"); N["aether"] = AEo = aether(R)
    log("extra EM coupling"); E, qrows, bb, cm, ts = em(R); N["em"] = E
    log("extension: radiative beta, NS sensitivities, parameters, detectability")
    X = XT.compute_ext(outdir, sys.modules[__name__], N["symbolic"], R, AEo, E)
    T = tests(N["symbolic"], R, AEo, E, X); N["tests"] = T
    N["status_count"] = {st: sum(1 for t in T if t["status"] == st) for st in (PA, CO, PR, CN, OP, PM)}
    N["anchors"] = dict(alphaY_bench=AY_B, x_bench=X_B, gate_window=WIN, sigma_MORE=SIG_MORE, cassini=CAS, cap6_TAL=CAP6,
                        lim_MICROSCOPE=LIM_MIC, lim_EW_BeTi=LIM_BETI, lim_EW_BeAl=LIM_BEAL, lim_SEP_J0337=LIM_SEP, lim_clock_alpha=LIM_CLK, gw_speed=[GW_LO, GW_HI])
    N["bounds_used"] = {k: ({kk: (list(vv) if isinstance(vv, tuple) else vv) for kk, vv in v.items()} if isinstance(v, dict) else v) for k, v in B.items()}
    N["aether_benchmark_input"] = {k: str(v) for k, v in AE.items()}
    N["meta"] = dict(author="David Szabolcsi (ORCID: 0009-0005-6300-074X)", date="2026-12-14", licence="CC BY-NC 4.0 International",
                     title="A microscopic action for the TAL candidate U2-Y",
                     inputs={p: hashlib.sha256(open(os.path.join(HERE, p), "rb").read()).hexdigest() for p in
                             ["inputs/gate/offshell_gate_numbers.json", "inputs/gate/ns_charges.csv", "inputs/nist_isotopes.json", "inputs/u_frame/u_frame_numbers.json"]})
    with open(os.path.join(outdir, "micro_action_numbers.json"), "w", encoding="utf-8") as fh:
        json.dump(r12(N), fh, indent=1, sort_keys=True, ensure_ascii=False)
    hdr = ["key", "test_en", "test_hu", "value", "bound_lo", "bound_hi", "status", "note_en", "note_hu"]
    wcsv(os.path.join(outdir, "test_table.csv"), hdr, T)
    wcsv(os.path.join(outdir, "em_charges.csv"), list(qrows[0].keys()), qrows)
    wcsv(os.path.join(outdir, "beta_bounds.csv"), list(bb[0].keys()), bb)
    wcsv(os.path.join(outdir, "theta_scan.csv"), list(ts[0].keys()), ts)
    wcsv(os.path.join(outdir, "clock_modulation.csv"), list(cm[0].keys()), cm)
    log("figures"); figures(outdir, R, AEo, E, T, bb, cm, ts)
    log("done")
    return N

# ================================================================================================ checks
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()
def unit_tests():
    n = 0
    def t(c, msg):
        nonlocal n
        n += 1
        if not c:
            raise AssertionError("unit test failed: " + msg)
    nan, inf = float("nan"), float("inf")
    t(TC.num_close(1.0, 1.0 + 5e-10), "rel inside"); t(not TC.num_close(1.0, 1.0 + 5e-9), "rel outside")
    t(TC.num_close(nan, nan), "nan"); t(not TC.num_close(nan, 0.0), "nan vs 0"); t(TC.num_close(inf, inf), "inf")
    t(not TC.num_close(1e-20, -1e-20), "sign"); t(not TC.num_close(0.0, 1e-300), "zero exact")
    t(TC.res_close(-3.5e-12, -4.8e-12), "residual drift accepted"); t(not TC.res_close(1e-12, 5e-8), "residual out of range")
    t(TC.is_residual(["em", "bounds", "MICROSCOPE", "solve_resid"]) and not TC.is_residual(["em", "beta_best"]), "residual detection")
    t(not TC.compare_obj({"a": {"solve_resid": 1e-13, "x": 2.0}}, {"a": {"solve_resid": 4e-13, "x": 2.0 * (1 + 1e-11)}}), "policy accepts drift")
    t(bool(TC.compare_obj({"x": 2.0}, {"x": 2.0 * (1 + 1e-8)})), "policy rejects change")
    # physics helpers
    for m, ref in B["dd"]["table"].items():
        t(abs(mat_Q(m)[1] / ref - 1) < 0.02, "DD Table I Q'_e for " + m)
    t(abs(mat_Q("Ti")[0] - mat_Q("Ti")[1]) < 5e-4, "Q_e and Q'_e close for Ti")
    t(eta_em(0.0, 1e-3, 4e-3, 1e-3) == 0.0, "eta zero at beta = 0")
    e1 = eta_em(1e-6, 2e-3, 4e-3, 1e-3); t(abs(e1 / (X_B * 1e-6 * (-2e-3) / (1 + X_B)) - 1) < 1e-6, "eta linear in beta")
    o = aether_obs(Fr(5, 10 ** 6), Fr(0), Fr(4, 10 ** 6), Fr(4, 10 ** 6) / (1 - Fr(8, 10 ** 6)))
    t(o["alpha2"] == 0 and o["speed2_spin0"] == 1, "alpha2 = 0 exactly at luminal spin-0 (c13 = 0)")
    t(o["alpha1"] == -4 * Fr(4, 10 ** 6), "alpha1 = -4 c14 at c13 = 0")
    c2a = c2_for_alpha2(Fr(4, 10 ** 6), Fr(1, 10 ** 9))
    t(aether_obs(Fr(5, 10 ** 6), Fr(0), Fr(4, 10 ** 6), c2a)["alpha2"] == -Fr(1, 10 ** 9), "c2_for_alpha2 inverse")
    t(abs(ns_K("SLy", 1.46) - 1) < 0.3, "NS charge sane")
    return n

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); ap.add_argument("--check-tol", action="store_true")
    ap.add_argument("--unit-test", action="store_true"); ap.add_argument("--log", default=None); a = ap.parse_args()
    LOGF = a.log
    if a.unit_test:
        print("unit tests: %d passed" % unit_tests()); sys.exit(0)
    if a.check or a.check_tol:
        if a.check_tol:
            print("unit tests: %d passed" % unit_tests())
        tmp = tempfile.mkdtemp(prefix="ma_check_"); compute(tmp); bad = []
        for fn in OUTS:
            fa, fb = os.path.join(tmp, fn), os.path.join(HERE, fn)
            if a.check:
                if sha(fa) != sha(fb):
                    bad.append(fn)
            else:
                d = TC.compare_file(fb, fa)
                if d:
                    bad.append(fn); print(fn, "differs:", d[:3])
        shutil.rmtree(tmp)
        if a.check:
            print("check: %d/%d files byte-identical" % (len(OUTS) - len(bad), len(OUTS)))
        else:
            print("check-tol: %d/%d files agree (observables relative %.0e; residuals absolute %.0e; PNG pixels and metadata)" % (len(OUTS) - len(bad), len(OUTS), TC.TOL_REL, TC.TOL_RES_ABS))
        if bad:
            print("differing:", bad); sys.exit(1)
    else:
        compute(HERE); print("written:", len(OUTS), "files")
