#!/usr/bin/env python3
# SPDX-License-Identifier: CC-BY-NC-4.0
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X). Commercial use only with the author's permission.
"""Separating TAL from GR and from the matched Brans-Dicke control (2026-12-13).

Part 1  action audit of the TAL branches in the corpus (sympy), selection of branch II-Fluid;
Part 2  signed differences TAL (II-Fluid) - GR - matched BD (II-Conf = JFBD, same alpha_0, same bare mass) at identical
        parameters with one coupled TOV + scalar solver (tvb_core.py), causality and static stability checks,
        6-pulsar bounds for both scalar models;
Part 3  nuisance refitting (EOS library, alpha_0, pulsar masses, GM calibration): pre- vs post-refit Delta chi^2;
Part 4  measurement matching and 3-way simulated-data test (TAL / GR / BD truth, all three models refitted).
Usage:  python3 tal_vs_bd_separation.py           (writes outputs next to this script)
        python3 tal_vs_bd_separation.py --check   (recomputes into a temporary folder and compares bytes; same machine)
        python3 tal_vs_bd_separation.py --check-tol  (same recomputation, compares numbers with tolerances; other CPU / BLAS builds)
r2 changes: corrected omega(Phi) audit of the F = exp(2 phi) route; explicit H0 matter-sector boundary; J0337-only precision
scenario separated from the all-six-channel factor; exact false-positive counts, Clopper-Pearson bounds, scan over the BD
(alpha_Y, EOS) space; --check-tol.
"""
import argparse, csv, hashlib, json, math, os, shutil, sys, tempfile
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "inputs", "code"))
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.stats import beta as _beta
import eosfam as F          # unchanged copy of tal_ns_gr_recovery_2026-12-12_r3/code/eosfam.py
import tvb_core as T

OUTS = ["part1_action_audit.json", "part2_signed_differences.csv", "part2_pulsar_predictions.csv", "part2_bounds.csv",
        "part3_refit_survival.csv", "part4_simulation_summary.csv", "part4_recovery_curves.csv", "part4_false_positive_scan.csv",
        "part4_precision_requirements.csv", "eos_library.csv", "tal_vs_bd_numbers.json"]
FIGS = ["fig1_sensitivity", "fig2_signed_differences", "fig3_refit_survival", "fig4_eos_absorption", "fig5_simulation", "fig6_precision_false_positive"]
for _f in FIGS:
    OUTS += [_f + "_EN.png", _f + "_HU.png"]

GM_KM = F.GM; CONV0 = F.CONV; PI = math.pi; DAY = 86400.0
T_SUN = 4.925490947e-6
STEPA = json.load(open(os.path.join(HERE, "inputs", "stepA_tal_pulsar_numbers.json"), encoding="utf-8"))
BEPI = json.load(open(os.path.join(HERE, "inputs", "bepicolombo_prereg_numbers.json"), encoding="utf-8"))
ALPHA_Y_BENCH = STEPA["joint_EOS_robust"]["std_R271_all"]["alphaY"]      # Step A EOS-robust 95 % cap (H-noV = II-Conf)
A0_BENCH = -math.sqrt(ALPHA_Y_BENCH / (4 * PI))
SEED = 20261213

# --------------------------------------------------------------------------------------------- published pulsar data
# identical to Step A (tal_pulsar_sensitivity.py, PULSARS); every value typed from the cited paper there.
PULSARS = [
 dict(id="J0337+1715", kind="SEP", m_p=1.4401, sm_p=0.0015, P_O=327.255, Delta=0.48e-6, sD=0.95e-6,
      ref="Voisin et al. 2020, A&A 638, A24 (Table 2, 68 %)"),
 dict(id="J1738+0333", kind="DIP", m_p=1.46, sm_p=0.06, m_c=0.181, P_b=0.3547907398724, e=3.4e-7, xs=2.0e-15, sx=3.7e-15,
      ref="Freire et al. 2012, MNRAS 423, 3328 (Table 1, eq. 7)"),
 dict(id="J0348+0432", kind="DIP", m_p=2.01, sm_p=0.04, m_c=0.172, P_b=0.102424062722, e=math.hypot(1.9e-6, 1.4e-6),
      xs=(1.05 - 1.0) * (-0.258e-12), sx=0.18 * 0.258e-12, ref="Antoniadis et al. 2013, Science 340, 1233232 (Table 1)"),
 dict(id="J2222-0137", kind="DIP", m_p=1.831, sm_p=0.010, m_c=1.319, P_b=2.44576437, e=0.00038092, xs=-0.0063e-12, sx=0.0076e-12,
      ref="Guo et al. 2021, A&A 654, A16 (eq. 8)"),
 dict(id="J1909-3744", kind="DIP", m_p=1.492, sm_p=0.014, m_c=0.209, P_b=1.533449474305, e=1.15e-7, xs=-1.7e-15, sx=7.8e-15,
      ref="Liu et al. 2020, MNRAS 499, 2276 (Table 1, Sec. 3.1)"),
 dict(id="J0737-3039A/B", kind="DIP2", m_p=1.338185, sm_p=0.000014, m_c=1.248868, sm_c=0.000013, P_b=0.1022515592973, e=0.087777023,
      xs=(0.999963 - 1.0) * (-1.247827e-12), sx=0.000063 * 1.247827e-12, ref="Kramer et al. 2021, PRX 11, 041050 (Table IV)"),
]
NAMED = ["SLy", "APR4", "T1", "T2", "MPA1", "H4"]
NICER = dict(M=1.34, R=12.71, sR=1.19, ref="Riley et al. 2019, ApJL 887, L21 (arXiv:1912.05702): J0030+0451, M = 1.34, R = 12.71 +1.14/-1.19 km")
CASSINI = dict(sigma=2.3e-5, ref="Bertotti, Iess & Tortora 2003, Nature 425, 374: gamma - 1 = (2.1 +- 2.3) x 10^-5")

def dip_coef(P):
    mu = P["m_p"] * P["m_c"] / (P["m_p"] + P["m_c"]); e = P["e"]; Pb = P["P_b"] * DAY
    return (4 * PI * PI * T_SUN * mu * (1 + e * e / 2) / (1 - e * e) ** 2.5 / Pb)    # Pbdot_dip = -coef * (alpha_p - alpha_c)^2

def make_eos(name):
    if name in ("T1", "T2"):
        tr = json.load(open(os.path.join(HERE, "inputs", "results", "truth_eos.json")))
        return F.eft6(tr[name]["theta"], name)
    return F.read_named(name)

def library_members():
    d = json.load(open(os.path.join(HERE, "inputs", "data", "r3_draws.json")))
    mem = [(n, "named", make_eos(n)) for n in NAMED]
    for i, th in enumerate(d["infamily"]):
        try: mem.append(("EFT6_%02d" % i, "EFT6 draw (r3)", F.eft6(th, "EFT6_%02d" % i)))
        except ValueError: pass
    for lab, th in d["oof"]:
        try: mem.append(("EFT10_" + lab, "EFT10 draw (r3)", F.eft10(th, "EFT10_" + lab)))
        except ValueError: pass
    return mem

# --------------------------------------------------------------------------------------------- Part 1: sympy audit
def part1():
    import sympy as sp
    aY, L, xi, phi, n, m_b, kap = sp.symbols("alpha_Y L xi phi n m_b kappa", positive=True)
    x = sp.symbols("x", real=True)
    out = {}
    # (a) H-noV, II-Conf: kinetic normalisation and DEF functions
    c = sp.sqrt(4 * sp.pi / aY)                       # phi_DEF = c * phi_TAL
    out["kinetic_match"] = bool(sp.simplify(sp.Rational(1, 2) / aY - sp.Rational(1, 8) / sp.pi * c ** 2) == 0)
    a0 = -1 / c
    lnA = a0 * x                                      # ln A(phi_DEF) for A = exp(-phi_TAL)
    out["alpha0"] = str(sp.simplify(sp.diff(lnA, x))); out["beta0_HnoV"] = str(sp.diff(lnA, x, 2))
    out["one_minus_gamma"] = str(sp.simplify(2 * a0 ** 2 / (1 + a0 ** 2)))
    out["one_minus_gamma_check"] = bool(sp.simplify(2 * a0 ** 2 / (1 + a0 ** 2) - 2 * aY / (aY + 4 * sp.pi)) == 0)
    # (b) bare mass: -phi_TAL^2/(2 alpha_Y L^2) versus DEF massive control -(1/16 pi) 4 V, V = m^2 phi_DEF^2 / 2, m = 1/L
    m = 1 / L
    dmass = -(x / c) ** 2 / (2 * aY * L ** 2) - (-(sp.Rational(1, 16) / sp.pi) * 4 * m ** 2 * x ** 2 / 2)
    out["bare_mass_minus_massiveBD"] = str(sp.simplify(dmass))
    # (c) non-minimal xi phi^2 R : Einstein frame, F = 1 - xi phi^2, A_* = exp(-phi)/sqrt(F)
    Fx = 1 - xi * phi ** 2
    h2 = sp.Rational(3, 4) * (sp.diff(Fx, phi) / Fx) ** 2 + 4 * sp.pi / (aY * Fx)          # (d phi_DEF / d phi)^2
    dlnA = sp.diff(-phi - sp.log(Fx) / 2, phi)
    alpha_fn = dlnA / sp.sqrt(h2)
    beta_fn = sp.diff(alpha_fn, phi) / sp.sqrt(h2)
    out["xi_alpha0"] = str(sp.simplify(alpha_fn.subs(phi, 0))); out["xi_beta0"] = str(sp.simplify(beta_fn.subs(phi, 0)))
    out["xi_beta0_check"] = bool(sp.simplify(beta_fn.subs(phi, 0) - xi * aY / (4 * sp.pi)) == 0)
    b0 = xi * aY / (4 * sp.pi); a0s = aY / (4 * sp.pi)
    out["xi_ppn_beta_minus_1"] = str(sp.simplify(b0 * a0s / (2 * (1 + a0s) ** 2)))
    # (d) F(phi) R / (16 pi) - (d phi)^2 / (2 alpha_Y) with F = exp(2 phi), Jordan variable Phi = F.
    #     Bergmann-Wagoner form: F R/(16 pi) - omega(Phi)/(16 pi Phi) (d Phi)^2, with d phi = d Phi / (2 Phi).
    Phi = sp.exp(2 * phi); dPhi_dphi = sp.diff(Phi, phi)
    PhiS, om = sp.symbols("Phi omega_sym", positive=True)
    kin_phi = sp.Rational(1, 2) / aY                                       # coefficient of (d phi)^2
    omega1 = sp.simplify(16 * sp.pi * Phi * kin_phi / dPhi_dphi ** 2)      # no extra factor of Phi
    omega1_Phi = sp.simplify(omega1.subs(phi, sp.log(PhiS) / 2))
    out["F_exp2phi_omega_of_phi"] = str(omega1); out["F_exp2phi_omega_of_Phi"] = str(omega1_Phi)
    out["F_exp2phi_omega_constant"] = bool(sp.simplify(sp.diff(omega1_Phi, PhiS)) == 0)
    # independent check by direct substitution of d phi = d Phi / (2 Phi) (g = (d Phi)^2 is a formal symbol)
    g = sp.symbols("g_dPhi2", positive=True)
    lhs = -(g / (2 * PhiS) ** 2) / (2 * aY)                                # -(d phi)^2 / (2 alpha_Y)
    rhs = -(2 * sp.pi / (aY * PhiS)) / (16 * sp.pi * PhiS) * g             # -omega(Phi) / (16 pi Phi) (d Phi)^2
    out["F_exp2phi_omega_direct_check"] = bool(sp.simplify(lhs - rhs) == 0)
    # variant: kinetic term also multiplied by F, -F (d phi)^2 / (2 alpha_Y)  ->  constant Brans-Dicke omega
    omega2 = sp.simplify((16 * sp.pi * Phi * (Phi * kin_phi) / dPhi_dphi ** 2).subs(phi, sp.log(PhiS) / 2))
    out["F_exp2phi_kinetic_times_F_omega"] = str(omega2)
    out["F_exp2phi_kinetic_times_F_omega_constant"] = bool(sp.simplify(sp.diff(omega2, PhiS)) == 0)
    out["F_exp2phi_class"] = ("Bergmann-Wagoner scalar-tensor, NON-constant omega(Phi) = 2 pi / (alpha_Y Phi); "
                              "constant-omega Brans-Dicke (omega = 2 pi / alpha_Y) only if the kinetic term is additionally multiplied by F")
    out["F_exp2phi_matter_note"] = "equality of the gravitational sector does not fix the matter couplings; action identity is not established"
    assert out["F_exp2phi_omega_constant"] is False and out["F_exp2phi_omega_direct_check"] is True
    assert sp.simplify(omega1_Phi - 2 * sp.pi / (aY * PhiS)) == 0
    assert out["F_exp2phi_kinetic_times_F_omega_constant"] is True and sp.simplify(omega2 - 2 * sp.pi / aY) == 0
    # (e) II-Fluid versus II-Conf matter Lagrangians, generic eps(n)
    eps = sp.Function("eps")
    Lconf = -sp.exp(-4 * phi) * eps(n * sp.exp(3 * phi))
    Lfl = -sp.exp(-phi) * eps(n)
    dL = sp.expand(Lfl - Lconf)
    ser = sp.series(dL, phi, 0, 3).removeO()
    p_expr = n * sp.diff(eps(n), n) - eps(n)
    first = sp.simplify(ser.coeff(phi, 1))
    out["dL_first_order_coeff"] = str(first); out["dL_first_order_equals_3p"] = bool(sp.simplify(first - 3 * p_expr) == 0)
    out["dL_second_order_coeff"] = str(sp.simplify(ser.coeff(phi, 2)))
    src_conf = sp.simplify(-sp.diff(Lconf, phi).subs(phi, 0)); src_fl = sp.simplify(-sp.diff(Lfl, phi).subs(phi, 0))
    out["source_conf"] = str(src_conf); out["source_conf_equals_minus_eps_minus_3p"] = bool(sp.simplify(src_conf + (eps(n) - 3 * p_expr)) == 0)
    out["source_fluid_equals_minus_eps"] = bool(sp.simplify(src_fl + eps(n)) == 0)
    cs = sp.symbols("c_s2")   # n dp/dn = (eps + p) c_s^2 ; n^2 eps'' = n dp/dn
    sec = sp.Rational(9, 2) * (eps(n) + p_expr) * cs - sp.Rational(15, 2) * p_expr
    out["dL_second_order_in_eps_p_cs2"] = "(9/2)(eps + p) c_s^2 - (15/2) p"
    out["dL_second_order_check"] = bool(sp.simplify(ser.coeff(phi, 2) - sec.subs(cs, n * n * sp.diff(eps(n), n, 2) / (eps(n) + p_expr))) == 0)
    out["source_fluid"] = str(src_fl)
    dust = sp.simplify((Lfl - Lconf).subs(eps(n), m_b * n).replace(eps, lambda arg: m_b * arg))
    out["dL_dust"] = str(sp.simplify(dust))
    rad_conf = sp.simplify(Lconf.replace(eps, lambda arg: kap * arg ** sp.Rational(4, 3)))
    out["conf_radiation_like"] = str(rad_conf)
    out["fluid_radiation_like"] = str(sp.simplify(Lfl.replace(eps, lambda arg: kap * arg ** sp.Rational(4, 3))))
    # (f) hydrostatics of II-Fluid: T^mu_r divergence with eps_eff = A eps, p_eff = A p, force = (dL_m/dphi) phi'
    A, Ap, e_, p_, pp_, nup, psi = sp.symbols("A A_p e p pprime nuprime psi")
    a0_ = sp.symbols("a_0")
    eq = sp.Eq(A * pp_ + a0_ * A * psi * p_ + A * (e_ + p_) * nup / 2, -a0_ * A * e_ * psi)
    sol = sp.solve(eq, pp_)[0]
    out["fluid_hydrostatic_pprime"] = str(sp.factor(sol))
    out["fluid_hydrostatic_same_form_as_conf"] = bool(sp.simplify(sol + (e_ + p_) * (nup / 2 + a0_ * psi)) == 0)
    return out

# --------------------------------------------------------------------------------------------- Part 2: signed differences
MASS_GRID = [1.0, 1.2, 1.4, 1.6, 1.8, 2.0]
def pulsar_masses():
    ms = []
    for P in PULSARS:
        ms.append((P["id"] + ":p", P["m_p"]))
        if P["kind"] == "DIP2": ms.append((P["id"] + ":c", P["m_c"]))
    return ms

def part2(eos_pp):
    rows = []; info = {}
    for n in NAMED:
        pp = eos_pp[n]; E = T.Eos(pp, CONV0); hmax, mmax = T.hc_max(E); info[n] = dict(hc_max=hmax, M_max=mmax / GM_KM)
        pts = [("grid", m) for m in MASS_GRID if m < mmax / GM_KM - 0.005] + pulsar_masses()
        for tag, m in pts:
            hc = T.hc_for_mass(E, m * GM_KM, hmax)
            g = T.gr_star(E, hc); gp = T.gr_star(E, hc + 1e-4); gm = T.gr_star(E, hc - 1e-4)
            dM = (gp["M"] - gm["M"]) / 2e-4
            slope = {k: (gp[k] - gm[k]) / (gp["M"] - gm["M"]) * GM_KM for k in ("R", "z", "Lam")}   # dX/dM per Msun
            oc = T.st_observables(E, hc, A0_BENCH, "conf"); of = T.st_observables(E, hc, A0_BENCH, "fluid")
            r = dict(eos=n, point=tag, M_target=m, hc=hc, dMdhc=dM / GM_KM, stable=bool(dM > 0 and hc < hmax),
                     cs2_max=pp.max_cs2_below_h(hc), M_GR=g["M"] / GM_KM, R_GR=g["R"], z_GR=g["z"], Lam_GR=g["Lam"],
                     s_lin_conf=3 * g["P"] / g["M"])
            for lab, o in (("BD", oc), ("TAL", of)):
                r.update({"M_" + lab: o["M"] / GM_KM, "R_" + lab: o["R"], "z_" + lab: o["z"], "Lam_" + lab: o["Lam"],
                          "s_" + lab: o["s"], "K_" + lab: o["K"]})
                dm = o["M"] / GM_KM - r["M_GR"]
                r["dM_rel_%s_GR" % lab] = dm / r["M_GR"]
                for k in ("R", "z", "Lam"):
                    r["d%s_fixM_%s_GR" % (k, lab)] = (r[k + "_" + lab] - r[k + "_GR"]) - slope[k] * dm
            r["dM_rel_TAL_BD"] = (r["M_TAL"] - r["M_BD"]) / r["M_GR"]
            for k in ("R", "z", "Lam"):
                r["d%s_fixM_TAL_BD" % k] = r["d%s_fixM_TAL_GR" % k] - r["d%s_fixM_BD_GR" % k]
            r["ratio_sTAL_sBD"] = r["s_TAL"] / r["s_BD"]
            r["phi0_resid"] = max(abs(oc["phi0_resid"]), abs(of["phi0_resid"]))
            rows.append(r)
    return rows, info

def pulsar_predictions(rows):
    """Delta (J0337) and Pbdot_dip at the benchmark from the coupled-solver charges, per EOS."""
    S = {(r["eos"], r["point"]): r for r in rows}
    u = A0_BENCH ** 2; out = []
    for n in NAMED:
        for P in PULSARS:
            rp = S[(n, P["id"] + ":p")]
            for lab in ("GR", "BD", "TAL"):
                if lab == "GR": Kp, Kc = 1.0, 1.0; uu = 0.0
                else:
                    Kp = rp["K_" + lab]; uu = u
                    Kc = S[(n, P["id"] + ":c")]["K_" + lab] if P["kind"] == "DIP2" else 1.0
                if P["kind"] == "SEP":
                    pred = uu * (Kp - 1.0) / (1 + uu); sig = P["sD"]; meas = P["Delta"]
                else:
                    pred = -dip_coef(P) * uu * (Kp - Kc) ** 2; sig = P["sx"]; meas = P["xs"]
                out.append(dict(eos=n, system=P["id"], model=lab, prediction=pred, sigma_now=sig, measured=meas, SN_now=abs(pred) / sig))
    # TAL - BD differences
    D = {(o["eos"], o["system"], o["model"]): o for o in out}
    for n in NAMED:
        for P in PULSARS:
            t, b = D[(n, P["id"], "TAL")], D[(n, P["id"], "BD")]
            out.append(dict(eos=n, system=P["id"], model="TAL-BD", prediction=t["prediction"] - b["prediction"], sigma_now=t["sigma_now"],
                            measured=float("nan"), SN_now=abs(t["prediction"] - b["prediction"]) / t["sigma_now"]))
    return out

def bounds_from(zhat, sig):
    out = {}
    for key, dc in (("R271", 2.71), ("R384", 3.84)):
        out[key] = zhat + math.sqrt(dc) * sig if zhat >= 0 else zhat + math.sqrt(zhat * zhat + dc * sig * sig)
    out["C384"] = max(zhat, 0.0) + math.sqrt(3.84) * sig
    return out

def six_pulsar_bounds(rows2):
    """joint 6-pulsar bounds on zeta = alpha_0^2/(1+alpha_0^2) for II-Conf (= Step A) and II-Fluid, central masses, s_WD = 0;
       s from the GR Tolman integral at the exact pulsar masses (s_lin_conf of Part 2; II-Fluid: s/2)."""
    rows = []; head = {}
    SL = {(r["eos"], r["point"]): r["s_lin_conf"] for r in rows2}
    for model in ("BD", "TAL"):
        best = {}
        for n in NAMED:
            W = 0.0; WZ = 0.0
            for P in PULSARS:
                sp_ = SL[(n, P["id"] + ":p")]; sc = SL[(n, P["id"] + ":c")] if P["kind"] == "DIP2" else 0.0
                f = 1.0 if model == "BD" else 0.5
                Kp, Kc = 1 - 2 * f * sp_, 1 - 2 * f * sc
                if P["kind"] == "SEP": K = Kp - 1.0; x, sx = P["Delta"], P["sD"]
                else: K = -dip_coef(P) * (Kp - Kc) ** 2; x, sx = P["xs"], P["sx"]
                zh = x / K; sz = sx / abs(K); b = bounds_from(zh, sz)
                rows.append(dict(model=model, eos=n, system=P["id"], K=K, zeta_hat=zh, sigma_zeta=sz, **{"zeta_" + k: v for k, v in b.items()}))
                W += 1 / sz ** 2; WZ += zh / sz ** 2
            zh = WZ / W; sz = 1 / math.sqrt(W); b = bounds_from(zh, sz)
            rows.append(dict(model=model, eos=n, system="JOINT(6)", K=float("nan"), zeta_hat=zh, sigma_zeta=sz, **{"zeta_" + k: v for k, v in b.items()}))
            best[n] = b
        for rule in ("R271", "R384", "C384"):
            z, n = max((best[n][rule], n) for n in NAMED)
            head["%s_%s" % (model, rule)] = dict(eos=n, zeta=z, alphaY=4 * PI * z / (1 - z), one_minus_gamma=2 * z)
    return rows, head

# --------------------------------------------------------------------------------------------- EOS library (GR, linear charges)
def build_library():
    lib = {}; table = []
    for name, fam, pp in library_members():
        E = T.Eos(pp, CONV0)
        hmax, mmax = T.hc_max(E); mmax /= GM_KM
        cs_mx = pp.max_cs2_below_h(hmax)
        cs = pp.max_cs2_below_h(T.hc_for_mass(E, 2.01 * GM_KM, hmax)) if mmax >= 2.01 else float("nan")
        ok = (mmax >= 2.01) and (cs <= 1.0)        # causal in every star up to the heaviest pulsar used (2.01 Msun)
        rec = dict(name=name, family=fam, M_max=mmax, cs2_max_to_2p01=cs, cs2_max_to_Mmax=cs_mx, admissible=bool(ok))
        if ok:
            hlo = T.hc_for_mass(E, 0.9 * GM_KM, hmax)
            hs = np.linspace(hlo, hmax - 0.002 * (hmax - hlo), 40)
            M, R, La, s = [], [], [], []
            for h in hs:
                g = T.gr_star(E, float(h), rtol=1e-10)
                M.append(g["M"] / GM_KM); R.append(g["R"]); La.append(g["Lam"]); s.append(3 * g["P"] / g["M"])
            M = np.array(M); keep = np.r_[True, np.diff(M) > 0]
            M = M[keep]; R = np.array(R)[keep]; La = np.array(La)[keep]; s = np.array(s)[keep]
            lib[name] = dict(M=M, R=PchipInterpolator(M, R), Lam=PchipInterpolator(M, np.log(La)), s=PchipInterpolator(M, s), Mmax=mmax, family=fam)
            rec.update(R134=float(lib[name]["R"](1.34)), R14=float(lib[name]["R"](1.4)), Lam14=float(np.exp(lib[name]["Lam"](1.4))),
                       s_144=float(lib[name]["s"](1.4401)), s_201=float(lib[name]["s"](2.01)))
        table.append(rec)
    return lib, table

# --------------------------------------------------------------------------------------------- fit machinery (Parts 3 and 4)
CHANNELS = ["gamma", "J0337+1715", "J1738+0333", "J0348+0432", "J2222-0137", "J1909-3744", "J0737-3039A/B"]
PUL = {P["id"]: P for P in PULSARS}
def design(L, model, dM=None):
    """u-coefficients a_c (prediction = u a_c) of each channel for one EOS and one model ('GR', 'BD', 'TAL')."""
    if model == "GR": return np.zeros(len(CHANNELS))
    f = 1.0 if model == "BD" else 0.5
    a = []
    for c in CHANNELS:
        if c == "gamma": a.append(2.0); continue
        P = PUL[c]; mp = P["m_p"] + (dM.get(c, 0.0) if dM else 0.0)
        Kp = 1 - 2 * f * float(L["s"](mp))
        if P["kind"] == "SEP": a.append(Kp - 1.0); continue
        Kc = 1 - 2 * f * float(L["s"](P["m_c"])) if P["kind"] == "DIP2" else 1.0
        a.append(-dip_coef(P) * (Kp - Kc) ** 2)
    return np.array(a)

def scenario_sigmas(name):
    """1-sigma noise per channel. CUR: Cassini + published pulsar errors; MORE: sigma_gamma = 1e-6 (De Marchi & Cascioli 2020);
       P10 / P100: every pulsar error divided by 10 / 100 (scaling assumption, see report)."""
    sg = CASSINI["sigma"] if name.startswith("CUR") else BEPI_SIG["DMC2020"]
    fac = 1.0
    if name.endswith("P10"): fac = 10.0
    if name.endswith("P100"): fac = 100.0
    sig = [sg]
    for c in CHANNELS[1:]:
        P = PUL[c]; sig.append((P["sD"] if P["kind"] == "SEP" else P["sx"]) / fac)
    sig = np.array(sig)
    if name in J0337_FACTOR: sig[CHANNELS.index("J0337+1715")] /= J0337_FACTOR[name]   # only the J0337 sigma_Delta improves
    return sig
BEPI_SIG = {s["id"]: s["sigma_gamma"] for s in BEPI["sigma_scenarios"]}
SCEN = ["CUR", "MORE", "MORE_P10", "MORE_P100", "CUR_P10", "CUR_P100"]
J0337_FACTOR = {}      # scenario name -> factor f_J0337 by which ONLY sigma_Delta(J0337) is divided (filled in by register_j0337)
J_SCEN = []            # names of the J0337-only scenarios, e.g. MORE_J0337f9 (noiseless Delta chi^2 = 9) and MORE_J0337f1000 (plateau)
F_J0337_LIMIT = 1000.0   # "J0337 effectively exact": sigma_Delta / 1000 (the noiseless Delta chi^2 has long reached its plateau)
def register_j0337(f9):
    for nm, f in (("MORE_J0337f9", f9), ("MORE_J0337f1000", F_J0337_LIMIT)):
        if f is None: continue
        J0337_FACTOR[nm] = float(f)
        if nm not in J_SCEN: J_SCEN.append(nm)
        if nm not in SCEN: SCEN.append(nm)
    # the plateau scenario is only meaningful if the 3 sigma threshold is reachable at all

def mass_noise(L, model, u, sig):
    """adds in quadrature the pulsar-mass uncertainty propagated through s(M) (truth model, central masses)."""
    out = sig.copy()
    for i, c in enumerate(CHANNELS):
        if c == "gamma": continue
        P = PUL[c]; h = 1e-3
        ap = design(L, model, {c: h})[i]; am = design(L, model, {c: -h})[i]
        out[i] = math.sqrt(sig[i] ** 2 + (u * (ap - am) / (2 * h) * P["sm_p"]) ** 2)
    return out

class Fitter:
    def __init__(s, lib, names, chan_mask, use_R):
        s.names = list(names); s.mask = np.array(chan_mask, bool); s.use_R = use_R
        s.A = {m: np.array([design(lib[n], m)[s.mask] for n in s.names]) for m in ("GR", "BD", "TAL")}
        s.R = np.array([float(lib[n]["R"](NICER["M"])) for n in s.names])
    def chi2min(s, D, dR, sig, model, exclude=None):
        """D: (N, C') data in the selected channels, dR: (N,) radius data. returns chi2 (N,), best EOS index (N,), u (N,)."""
        w = 1.0 / sig[s.mask] ** 2; A = s.A[model]
        base = (D * D * w).sum(1)[:, None]
        if model == "GR":
            chi = np.repeat(base, len(s.names), 1); u = np.zeros_like(chi)
        else:
            num = (D * w) @ A.T; den = (A * A * w).sum(1)
            u = np.where(den > 0, np.maximum(num / np.where(den > 0, den, 1.0), 0.0), 0.0)
            chi = base - 2 * u * num + u * u * den
        if s.use_R: chi = chi + ((dR[:, None] - s.R[None, :]) / NICER["sR"]) ** 2
        if exclude is not None: chi = np.where(exclude, np.inf, chi)
        k = np.argmin(chi, 1); ii = np.arange(len(k))
        return chi[ii, k], k, u[ii, k]

SETS = [("gamma", ["gamma"], False), ("J0337", ["J0337+1715"], False), ("J1738", ["J1738+0333"], False),
        ("dip5", ["J1738+0333", "J0348+0432", "J2222-0137", "J1909-3744", "J0737-3039A/B"], False),
        ("SEP+dip5", ["J0337+1715", "J1738+0333", "J0348+0432", "J2222-0137", "J1909-3744", "J0737-3039A/B"], False),
        ("gamma+SEP", ["gamma", "J0337+1715"], False),
        ("gamma+dip5", ["gamma", "J1738+0333", "J0348+0432", "J2222-0137", "J1909-3744", "J0737-3039A/B"], False),
        ("all+R", CHANNELS, True)]

def sig_eff(lib, model, u, scen):
    """scenario noise plus the propagated pulsar-mass term, taken as the largest value over the six named EOSs."""
    base = scenario_sigmas(scen)
    return np.max(np.array([mass_noise(lib[n], model, u, base) for n in NAMED]), 0)

def part3(lib, adm):
    rows = []
    u_t = A0_BENCH ** 2 / (1 + A0_BENCH ** 2)
    for scen in SCEN:
        for truth, alt_list in (("TAL", ("BD", "GR")), ("BD", ("TAL", "GR"))):
            sig = sig_eff(lib, truth, u_t, scen)
            for sname, chans, useR in SETS:
                mask = [c in chans for c in CHANNELS]
                fit = Fitter(lib, adm, mask, useR)
                for n in NAMED:
                    it = fit.names.index(n)
                    D = (u_t * fit.A[truth][it])[None, :]; dR = np.array([fit.R[it]])
                    for alt in alt_list:
                        w = 1.0 / sig[fit.mask] ** 2
                        upre = 0.0 if alt == "GR" else u_t
                        pre = float((((D[0] - upre * fit.A[alt][it]) ** 2) * w).sum())
                        chi, k, u = fit.chi2min(D, dR, sig, alt)
                        rows.append(dict(scenario=scen, truth=truth, fit_model=alt, obs_set=sname, truth_eos=n, dchi2_pre=pre,
                                         dchi2_post=float(chi[0]), best_eos=fit.names[k[0]], u_best_over_u_true=float(u[0] / u_t),
                                         n_channels=int(sum(mask)) + int(useR)))
    return rows

def deformation_absorption(rows2):
    """single-observable test: EOS shift (READ4 log10 p1 of SLy) that absorbs the TAL-GR radius / Lambda difference at 1.4 Msun."""
    th = list(F.READ_TABLE["SLy"]); out = {}
    def at14(lp):
        pp = F.read4((lp, th[1], th[2], th[3]), "SLy_d"); E = T.Eos(pp, CONV0); hm, _ = T.hc_max(E)
        g = T.gr_star(E, T.hc_for_mass(E, 1.4 * GM_KM, hm)); return g["R"], g["Lam"]
    d = 1e-3; Rp, Lp = at14(th[0] + d); Rm, Lm = at14(th[0] - d)
    dR = (Rp - Rm) / (2 * d); dL = (Lp - Lm) / (2 * d)
    r = [x for x in rows2 if x["eos"] == "SLy" and x["point"] == "grid" and abs(x["M_target"] - 1.4) < 1e-9][0]
    for lab in ("TAL_GR", "TAL_BD"):
        out[lab] = dict(dR_km=r["dR_fixM_" + lab], dlogp1_for_R=r["dR_fixM_" + lab] / dR, dLam=r["dLam_fixM_" + lab],
                        dlogp1_for_Lam=r["dLam_fixM_" + lab] / dL)
    out["dR_dlogp1_km_per_dex"] = dR; out["dLam_dlogp1_per_dex"] = dL
    return out

# --------------------------------------------------------------------------------------------- Part 4: 3-way simulation
def simulate(lib, adm, scen, truth, u_t, N, rng, chans=None, useR=True, truth_eos=None):
    chans = CHANNELS if chans is None else chans
    mask = [c in chans for c in CHANNELS]
    fit = Fitter(lib, adm, mask, useR)
    sig = sig_eff(lib, truth if truth != "GR" else "BD", u_t if truth != "GR" else 0.0, scen)
    ti = rng.integers(0, len(fit.names), N) if truth_eos is None else np.full(N, fit.names.index(truth_eos))   # truth EOS: library draw or one named EOS
    D = u_t * fit.A[truth][ti] + rng.normal(size=(N, int(sum(mask)))) * sig[fit.mask][None, :]
    dR = fit.R[ti] + rng.normal(size=N) * NICER["sR"]
    excl = (np.arange(len(fit.names))[None, :] == ti[:, None])  # leave-one-out: truth EOS is not in the fit library
    c = {m: fit.chi2min(D, dR, sig, m, excl) for m in ("GR", "BD", "TAL")}
    return c, int(sum(mask)) + int(useR)

def real_data_fit(lib, adm):
    """fit of the published values (Cassini gamma, J0337 Delta, five Pbdot_xs, NICER J0030 radius) with GR, BD and TAL."""
    fit = Fitter(lib, adm, [True] * len(CHANNELS), True)
    sig = scenario_sigmas("CUR")
    D = np.array([[-2.1e-5] + [(PUL[c]["Delta"] if PUL[c]["kind"] == "SEP" else PUL[c]["xs"]) for c in CHANNELS[1:]]])
    dR = np.array([NICER["R"]]); out = {}
    for m in ("GR", "BD", "TAL"):
        chi, k, u = fit.chi2min(D, dR, sig, m)
        out[m] = dict(chi2=float(chi[0]), best_eos=fit.names[k[0]], alphaY_best=float(4 * PI * u[0] / (1 - u[0])), n_data=len(CHANNELS) + 1)
    return out

def rate(x):
    p = float(np.mean(x)); n = len(x); return p, math.sqrt(max(p * (1 - p), 1.0 / n) / n)

def cp_upper(k, n, conf=0.95):
    """one-sided Clopper-Pearson upper confidence bound for a binomial rate with k successes in n trials (k = 0: 1 - (1-conf)^(1/n))."""
    return 1.0 if k >= n else float(_beta.ppf(conf, k + 1, n - k))

P4_SCEN_BASE = ["CUR", "MORE", "MORE_P10", "MORE_P100"]
def p4_scen(): return P4_SCEN_BASE + J_SCEN
def claims(c):
    dBT = c["BD"][0] - c["TAL"][0]; dGT = c["GR"][0] - c["TAL"][0]; dGB = c["GR"][0] - c["BD"][0]
    return dBT, dGT, dGB
NMC = 4000

def part4(lib, adm, caps):
    rng = np.random.default_rng(SEED)
    u_b = A0_BENCH ** 2 / (1 + A0_BENCH ** 2)
    summ = []; hist = {}
    for scen in p4_scen():
        for truth in ("TAL", "GR", "BD"):
            ut = 0.0 if truth == "GR" else u_b
            c, nd = simulate(lib, adm, scen, truth, ut, NMC, rng)
            dBT, dGT, dGB = claims(c)
            rec = dict(scenario=scen, truth=truth, N=NMC, n_data=nd, alphaY_true=(ut / (1 - ut)) * 4 * PI)
            for thr, lab in ((9.0, "3s"), (25.0, "5s")):
                cl = (dBT >= thr) & (dGT >= thr); k = int(cl.sum())
                p, e = rate(cl); rec["TALclaim_" + lab] = p; rec["TALclaim_" + lab + "_err"] = e
                rec["TALclaim_" + lab + "_k"] = k; rec["TALclaim_" + lab + "_cp95_upper"] = cp_upper(k, NMC)
                p, e = rate(dBT >= thr); rec["TAL_over_BD_" + lab] = p; rec["TAL_over_BD_" + lab + "_err"] = e
                p, e = rate(dGT >= thr); rec["TAL_over_GR_" + lab] = p; rec["TAL_over_GR_" + lab + "_err"] = e
                kk = int(((-dBT >= thr) & (dGB >= thr)).sum()); rec["BDclaim_" + lab] = kk / NMC; rec["BDclaim_" + lab + "_k"] = kk
            rec["BIC_TAL_over_GR_pref"] = float(np.mean(dGT - math.log(nd) > 0))
            for q in (5, 16, 50, 84, 95):
                rec["dchi2_BD_minus_TAL_p%d" % q] = float(np.percentile(dBT, q))
                rec["dchi2_GR_minus_TAL_p%d" % q] = float(np.percentile(dGT, q))
            rec["median_uTAL_over_utrue"] = float(np.median(c["TAL"][2]) / u_b)
            summ.append(rec)
            if scen in ("MORE_P10", "MORE_J0337f9"): hist[(scen, truth)] = dict(dBT=dBT, dGT=dGT)
    # scan over the allowed BD (alpha_Y, EOS) space and the TAL recovery curves
    aY_grid = np.geomspace(3e-6, caps["CAS"], 16)
    rows = []; pooled = {}
    scan_scen = [s_ for s_ in p4_scen() if s_ != "CUR"]
    for scen in scan_scen:
        for truth in ("TAL", "BD"):
            for aY in aY_grid:
                ut = (aY / (4 * PI)) / (1 + aY / (4 * PI))
                modes = [("lib", None, 2000 if truth == "TAL" else 3000)] + ([(n, n, 1000) for n in NAMED] if truth == "BD" else [])
                for mode, tn, N in modes:
                    c, nd = simulate(lib, adm, scen, truth, ut, N, rng, truth_eos=tn)
                    dBT, dGT, dGB = claims(c); S_ = np.minimum(dBT, dGT)
                    k3 = int((S_ >= 9).sum()); k5 = int((S_ >= 25).sum())
                    rows.append(dict(scenario=scen, truth=truth, eos_mode=mode, alphaY=float(aY), N=N, TALclaim_3s_k=k3, TALclaim_5s_k=k5,
                                     TALclaim_3s=k3 / N, TALclaim_5s=k5 / N, TALclaim_3s_cp95_upper=cp_upper(k3, N), TALclaim_5s_cp95_upper=cp_upper(k5, N),
                                     BDclaim_3s_k=int(((-dBT >= 9) & (dGB >= 9)).sum()), BDclaim_5s_k=int(((-dBT >= 25) & (dGB >= 25)).sum()),
                                     median_dchi2_BD_minus_TAL=float(np.median(dBT))))
                    if truth == "BD":
                        for lab, cap in (("allowed", caps["BD"]), ("cassini", caps["CAS"])):
                            if aY <= cap * (1 + 1e-9): pooled.setdefault((scen, lab), []).append(S_)
        # GR truth (independent of alpha_Y): library draws and each named EOS
        for mode, tn, N in [("lib", None, 4000)] + [(n, n, 1000) for n in NAMED]:
            c, nd = simulate(lib, adm, scen, "GR", 0.0, N, rng, truth_eos=tn)
            dBT, dGT, dGB = claims(c); S_ = np.minimum(dBT, dGT)
            k3 = int((S_ >= 9).sum()); k5 = int((S_ >= 25).sum())
            rows.append(dict(scenario=scen, truth="GR", eos_mode=mode, alphaY=0.0, N=N, TALclaim_3s_k=k3, TALclaim_5s_k=k5, TALclaim_3s=k3 / N, TALclaim_5s=k5 / N,
                             TALclaim_3s_cp95_upper=cp_upper(k3, N), TALclaim_5s_cp95_upper=cp_upper(k5, N), BDclaim_3s_k=0, BDclaim_5s_k=0,
                             median_dchi2_BD_minus_TAL=float(np.median(dBT))))
            pooled.setdefault((scen, "GR"), []).append(S_)
    scan = {}
    for scen in scan_scen:
        for lab in ("allowed", "cassini", "GR"):
            S_ = np.concatenate(pooled[(scen, lab)]); n = len(S_)
            rec = dict(N=int(n), k3=int((S_ >= 9).sum()), k5=int((S_ >= 25).sum()))
            rec["rate3"] = rec["k3"] / n; rec["rate5"] = rec["k5"] / n
            rec["cp95_upper3"] = cp_upper(rec["k3"], n); rec["cp95_upper5"] = cp_upper(rec["k5"], n)
            rec["S_q_99p865"] = float(np.quantile(S_, 1 - 0.00135)); rec["S_max"] = float(S_.max())
            scan[scen + "|" + lab] = rec
        cells = [r for r in rows if r["scenario"] == scen and r["truth"] == "BD" and r["alphaY"] <= caps["BD"] * (1 + 1e-9)]
        cells_c = [r for r in rows if r["scenario"] == scen and r["truth"] == "BD"]
        for lab, cl in (("allowed", cells), ("cassini", cells_c)):
            m = max(cl, key=lambda r: (r["TALclaim_3s_k"] / r["N"], r["N"]))
            scan[scen + "|" + lab].update(max_cell=dict(alphaY=m["alphaY"], eos_mode=m["eos_mode"], k3=m["TALclaim_3s_k"], N=m["N"],
                                                        rate3=m["TALclaim_3s"], cp95_upper3=m["TALclaim_3s_cp95_upper"]), n_cells=len(cl))
        cg = [r for r in rows if r["scenario"] == scen and r["truth"] == "GR"]
        m = max(cg, key=lambda r: (r["TALclaim_3s_k"] / r["N"], r["N"]))
        scan[scen + "|GR"].update(max_cell=dict(alphaY=0.0, eos_mode=m["eos_mode"], k3=m["TALclaim_3s_k"], N=m["N"], rate3=m["TALclaim_3s"],
                                                cp95_upper3=m["TALclaim_3s_cp95_upper"]), n_cells=len(cg))
    return summ, rows, hist, scan

def asimov_dchi2(lib, adm, u_t, scen_sig, chans=CHANNELS, useR=True, truth="TAL", alt="BD"):
    mask = [c in chans for c in CHANNELS]; fit = Fitter(lib, adm, mask, useR); vals = []
    for n in NAMED:
        it = fit.names.index(n); D = (u_t * fit.A[truth][it])[None, :]
        vals.append(float(fit.chi2min(D, np.array([fit.R[it]]), scen_sig, alt)[0][0]))
    return min(vals), vals

def _first_crossing(fs, vals, thr, fun):
    """smallest f with fun(f) >= thr (log-f bracketing + Brent root); None if the grid maximum stays below thr."""
    k = np.flatnonzero(vals >= thr)
    if not k.size: return None
    j = int(k[0])
    if j == 0: return float(fs[0])
    return float(math.exp(brentq(lambda t: fun(math.exp(t)) - thr, math.log(fs[j - 1]), math.log(fs[j]), xtol=1e-12)))

def precision_requirements(lib, adm):
    """Noiseless (Asimov) EOS-robust Delta chi^2 (BD refitted with free EOS and alpha_0 versus TAL truth, minimum over the six truth EOSs).
       (a) all6: the errors of ALL SIX pulsar channels (J0337 Delta and the five dipoles) are divided by f together;
       (b) j0337: ONLY sigma_Delta(J0337) is divided by f_J0337, the five dipole pulsars stay at today's errors."""
    out = {}
    u_b = A0_BENCH ** 2 / (1 + A0_BENCH ** 2); base = scenario_sigmas("CUR")
    iJ = CHANNELS.index("J0337+1715")
    fs = np.geomspace(1.0, 1.0e5, 101)
    rows = []
    for gname, sg in (("MORE", BEPI_SIG["DMC2020"]), ("CUR", CASSINI["sigma"])):
        def sig_all(f): return np.r_[sg, base[1:] / f]
        def sig_j(f):
            s_ = np.r_[sg, base[1:]]; s_[iJ] = base[iJ] / f; return s_
        fa = lambda f: asimov_dchi2(lib, adm, u_b, sig_all(f))[0]
        fj = lambda f: asimov_dchi2(lib, adm, u_b, sig_j(f))[0]
        va = np.array([fa(f) for f in fs]); vj = np.array([fj(f) for f in fs])
        for f, a_, j_ in zip(fs, va, vj): rows.append(dict(gamma=gname, f=float(f), dchi2_all6=float(a_), dchi2_J0337_only=float(j_)))
        ra = dict(f_grid=fs.tolist(), dchi2=va.tolist()); rj = dict(f_grid=fs.tolist(), dchi2=vj.tolist())
        for thr, lab in ((9.0, "3s"), (25.0, "5s")):
            f_a = _first_crossing(fs, va, thr, fa); ra["f_" + lab] = f_a
            if f_a is not None:
                ra["sigma_Delta_" + lab] = PUL["J0337+1715"]["sD"] / f_a; ra["sigma_J1738_" + lab] = PUL["J1738+0333"]["sx"] / f_a
            f_j = _first_crossing(fs, vj, thr, fj); rj["f_" + lab] = f_j
            if f_j is not None: rj["sigma_Delta_" + lab] = PUL["J0337+1715"]["sD"] / f_j
            rj["reachable_" + lab] = f_j is not None
        rj["max_dchi2"] = float(vj.max()); rj["f_at_max"] = float(fs[int(np.argmax(vj))]); rj["dchi2_at_f_inf_1e5"] = float(vj[-1])
        if ra.get("f_3s") is not None:
            rj["dchi2_at_all6_f3s"] = float(fj(ra["f_3s"])); rj["all6_f3s"] = ra["f_3s"]     # J0337-only at the all-six factor
        out["all6_" + gname] = ra; out["j0337_" + gname] = rj
    register_j0337(out["j0337_MORE"]["f_3s"])
    # minimum alpha_Y for the Asimov thresholds
    for scen in ["MORE", "MORE_P10", "MORE_P100"] + J_SCEN:
        aYs = np.geomspace(1e-6, 1.5e-4, 61); vals = []
        sig = sig_eff(lib, "TAL", u_b, scen)
        fun = lambda aY: asimov_dchi2(lib, adm, (aY / (4 * PI)) / (1 + aY / (4 * PI)), sig)[0]
        vals = np.array([fun(a) for a in aYs]); rec = {}
        for thr, lab in ((9.0, "3s"), (25.0, "5s")):
            k = np.flatnonzero(vals >= thr)
            rec["alphaY_min_" + lab] = (float(np.exp(np.interp(math.log(thr), np.log(np.maximum(vals[k[0] - 1:k[0] + 1], 1e-300)), np.log(aYs[k[0] - 1:k[0] + 1]))))
                                        if k.size and k[0] > 0 else (float(aYs[0]) if k.size else None))
        out["alphaY_min_" + scen] = rec
    return out, rows

# --------------------------------------------------------------------------------------------- figures (EN / HU)
LAB = {
 "EN": dict(M="gravitational mass M [M$_\\odot$]", s="sensitivity $s_A$", ratio="$s_{\\rm TAL}/s_{\\rm BD} - 1/2$",
            t1="(a) $s_A(M)$: matched BD (II-Conf, solid) and TAL II-Fluid (dashed)", t1b="(b) ratio check, coupled solver",
            d1="$\\Delta M/M$ at fixed $h_c$ [$10^{-6}$]", d2="$\\Delta R$ at fixed $M$ [$10^{-6}$ km]", d3="$\\Delta z_s$ at fixed $M$ [$10^{-6}$]",
            d4="$\\Delta\\Lambda/\\Lambda$ at fixed $M$ [$10^{-6}$]", tg="TAL$-$GR", bg="BD$-$GR", tb="TAL$-$BD",
            t2="Signed differences at $\\alpha_Y$ = %s (identical parameters, six EOSs)",
            r_y="$\\Delta\\chi^2$ (EOS-robust minimum over 6 truth EOSs)", pre="before refit (same EOS, same $\\alpha_0$)", post="after refit (EOS, $\\alpha_0$ free)",
            t3="TAL truth, BD fitted: scenario %s", gr_post="GR fitted, after refit",
            ab_x="$R(1.34\\,M_\\odot)$ [km]", ab_y="$s_{\\rm BD}(1.4401\\,M_\\odot)$ (J0337+1715 pulsar)", ab_lib="EOS library (admissible)",
            ab_need="what BD would need to mimic TAL: $s_{\\rm TAL}=s_{\\rm BD}/2$", ab_nicer="NICER J0030 (Riley+2019) $\\pm1\\sigma$", ab_named="named EOS",
            t4="EOS absorption test: no admissible EOS halves $s_A$",
            h_x="$\\Delta\\chi^2_{\\rm BD}-\\Delta\\chi^2_{\\rm TAL}$", h_y="realizations", t5a="(a) MORE + 10$\\times$ pulsar precision, $\\alpha_Y$ = %s",
            truthT="truth TAL", truthG="truth GR", truthB="truth BD", c_x="$\\alpha_Y$ (truth)", c_y="TAL-claim rate (beats GR and BD)",
            t5b="(c) TAL claim at $\\Delta\\chi^2\\geq9$ (TAL truth: solid; BD truth: dotted)", capB="BD 6-pulsar cap", capT="TAL 6-pulsar cap", capC="Cassini cap",
            t5a2="(b) MORE + J0337 only ($f_{J0337}$ = %s), $\\alpha_Y$ = %s", f_x="improvement factor $f$ of the pulsar errors", f_y="noiseless $\\Delta\\chi^2$ (BD refitted vs TAL truth)",
            t6a="(a) all six pulsar channels / only J0337 (MORE $\\gamma$)", lab_all="all six channels $\\div f$", lab_j="only J0337 $\\sigma_\\Delta\\div f$",
            t6b="(b) false TAL claims, BD truth ($\\Delta\\chi^2\\geq9$)", fp_y="false-claim rate (95 % Clopper-Pearson upper bound)", fp_pt="observed rate", fp_ub="upper bound",
            thr9="$\\Delta\\chi^2=9$", thr25="$\\Delta\\chi^2=25$", lim="plateau"),
 "HU": dict(M="gravitációs tömeg M [M$_\\odot$]", s="érzékenység $s_A$", ratio="$s_{\\rm TAL}/s_{\\rm BD} - 1/2$",
            t1="(a) $s_A(M)$: illesztett BD (II-Conf, folytonos) és TAL II-Fluid (szaggatott)", t1b="(b) arányellenőrzés, csatolt megoldó",
            d1="$\\Delta M/M$ rögzített $h_c$-nél [$10^{-6}$]", d2="$\\Delta R$ rögzített $M$-nél [$10^{-6}$ km]", d3="$\\Delta z_s$ rögzített $M$-nél [$10^{-6}$]",
            d4="$\\Delta\\Lambda/\\Lambda$ rögzített $M$-nél [$10^{-6}$]", tg="TAL$-$GR", bg="BD$-$GR", tb="TAL$-$BD",
            t2="Előjeles eltérések, $\\alpha_Y$ = %s (azonos paraméterek, hat EOS)",
            r_y="$\\Delta\\chi^2$ (EOS-robusztus minimum 6 valódi EOS-ra)", pre="újraillesztés előtt (azonos EOS és $\\alpha_0$)", post="újraillesztés után (EOS, $\\alpha_0$ szabad)",
            t3="TAL az igaz modell, BD illesztve: %s forgatókönyv", gr_post="GR illesztve, újraillesztés után",
            ab_x="$R(1{,}34\\,M_\\odot)$ [km]", ab_y="$s_{\\rm BD}(1{,}4401\\,M_\\odot)$ (J0337+1715 pulzár)", ab_lib="EOS-könyvtár (elfogadható)",
            ab_need="ami a BD-nek kellene a TAL utánzásához: $s_{\\rm TAL}=s_{\\rm BD}/2$", ab_nicer="NICER J0030 (Riley+2019) $\\pm1\\sigma$", ab_named="nevesített EOS",
            t4="EOS-elnyelési próba: egyetlen elfogadható EOS sem felezi $s_A$-t",
            h_x="$\\Delta\\chi^2_{\\rm BD}-\\Delta\\chi^2_{\\rm TAL}$", h_y="realizációk", t5a="(a) MORE + 10$\\times$ pulzárpontosság, $\\alpha_Y$ = %s",
            truthT="igaz: TAL", truthG="igaz: GR", truthB="igaz: BD", c_x="$\\alpha_Y$ (igaz érték)", c_y="TAL-állítás aránya (GR-t és BD-t is veri)",
            t5b="(c) TAL-állítás $\\Delta\\chi^2\\geq9$ küszöbnél (igaz TAL: folytonos; igaz BD: pontozott)", capB="BD 6-pulzáros plafon", capT="TAL 6-pulzáros plafon", capC="Cassini-plafon",
            t5a2="(b) MORE + csak J0337 ($f_{J0337}$ = %s), $\\alpha_Y$ = %s", f_x="a pulzárhibák javulási tényezője $f$", f_y="zajmentes $\\Delta\\chi^2$ (BD újrailleszt, igaz: TAL)",
            t6a="(a) mind a hat pulzárcsatorna / csak J0337 (MORE $\\gamma$)", lab_all="mind a hat csatorna $\\div f$", lab_j="csak J0337 $\\sigma_\\Delta\\div f$",
            t6b="(b) téves TAL-állítások, igaz BD ($\\Delta\\chi^2\\geq9$)", fp_y="téves állítás aránya (95 %-os Clopper–Pearson felső korlát)", fp_pt="megfigyelt arány", fp_ub="felső korlát",
            thr9="$\\Delta\\chi^2=9$", thr25="$\\Delta\\chi^2=25$", lim="telítés"),
}
def fmt_sci(x, hu=False):
    m, e = ("%.3e" % x).split("e"); m = m.replace(".", "{,}") if hu else m
    return "$%s\\times10^{%d}$" % (m, int(e))

def figures(outdir, rows2, lib, adm, p3, hist, curves, caps, prec, prec_rows, scan):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8.5, "svg.hashsalt": "tal", "axes.formatter.use_mathtext": True})
    cols = dict(SLy="C0", APR4="C1", T1="C2", T2="C3", MPA1="C4", H4="C5")
    meta = {"Software": None}
    for lang in ("EN", "HU"):
        Lb = LAB[lang]; hu = lang == "HU"
        if hu: plt.rcParams["axes.formatter.use_locale"] = False
        # fig1
        fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
        for n in NAMED:
            L = lib[n]; mm = np.linspace(1.0, min(2.05, L["Mmax"] - 0.01), 120)
            ax[0].plot(mm, L["s"](mm), color=cols[n], lw=1.2, label=n)
            ax[0].plot(mm, 0.5 * L["s"](mm), color=cols[n], lw=1.2, ls="--")
            pts = [r for r in rows2 if r["eos"] == n]
            ax[0].plot([r["M_GR"] for r in pts], [r["s_BD"] for r in pts], "o", ms=2.5, color=cols[n])
            ax[0].plot([r["M_GR"] for r in pts], [r["s_TAL"] for r in pts], "s", ms=2.5, mfc="none", color=cols[n])
            ax[1].plot([r["M_GR"] for r in pts], [(r["ratio_sTAL_sBD"] - 0.5) * 1e8 for r in pts], "o", ms=3, color=cols[n], label=n)
        ax[0].set_xlabel(Lb["M"]); ax[0].set_ylabel(Lb["s"]); ax[0].set_title(Lb["t1"], fontsize=7.5); ax[0].legend(fontsize=6.5, ncol=2)
        ax[1].set_xlabel(Lb["M"]); ax[1].set_ylabel(Lb["ratio"] + " [$10^{-8}$]"); ax[1].set_title(Lb["t1b"], fontsize=7.5)
        ax[1].axhline(0, color="k", lw=0.6)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig1_sensitivity_%s.png" % lang), dpi=200, metadata=meta); plt.close(fig)
        # fig2
        fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.0)); ax = ax.ravel()
        keys = [("dM_rel_%s", Lb["d1"]), ("dR_fixM_%s", Lb["d2"]), ("dz_fixM_%s", Lb["d3"]), ("dLam_fixM_%s", Lb["d4"])]
        for j, (kk, yl) in enumerate(keys):
            for n in NAMED:
                pts = sorted([r for r in rows2 if r["eos"] == n], key=lambda r: r["M_GR"])
                x = [r["M_GR"] for r in pts]
                for lab, ls in (("TAL_GR", "-"), ("BD_GR", ":"), ("TAL_BD", "--")):
                    if kk.startswith("dLam"): y = [r[kk % lab] / r["Lam_GR"] * 1e6 for r in pts]
                    else: y = [r[kk % lab] * 1e6 for r in pts]
                    ax[j].plot(x, y, ls=ls, color=cols[n], lw=1.0, label=(n if lab == "TAL_GR" else None))
            ax[j].axhline(0, color="k", lw=0.5); ax[j].set_xlabel(Lb["M"]); ax[j].set_ylabel(yl)
        from matplotlib.lines import Line2D
        hs = [Line2D([0], [0], color="k", ls="-", label=Lb["tg"]), Line2D([0], [0], color="k", ls=":", label=Lb["bg"]),
              Line2D([0], [0], color="k", ls="--", label=Lb["tb"])]
        ax[0].legend(handles=hs, fontsize=6.5, loc="best"); ax[1].legend(fontsize=6, ncol=3)
        fig.suptitle(Lb["t2"] % fmt_sci(ALPHA_Y_BENCH, hu), fontsize=8.5)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig2_signed_differences_%s.png" % lang), dpi=200, metadata=meta); plt.close(fig)
        # fig3
        fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1), sharey=True)
        for j, scen in enumerate(("MORE", "MORE_P10")):
            names = [s[0] for s in SETS]; pre = []; post = []; grp = []
            for sname in names:
                sel = [r for r in p3 if r["scenario"] == scen and r["truth"] == "TAL" and r["obs_set"] == sname]
                pre.append(min(r["dchi2_pre"] for r in sel if r["fit_model"] == "BD"))
                post.append(min(r["dchi2_post"] for r in sel if r["fit_model"] == "BD"))
                grp.append(min(r["dchi2_post"] for r in sel if r["fit_model"] == "GR"))
            xx = np.arange(len(names))
            ax[j].bar(xx - 0.27, np.maximum(pre, 1e-6), 0.27, label=Lb["pre"], color="C0")
            ax[j].bar(xx, np.maximum(post, 1e-6), 0.27, label=Lb["post"], color="C3")
            ax[j].bar(xx + 0.27, np.maximum(grp, 1e-6), 0.27, label=Lb["gr_post"], color="0.6")
            ax[j].set_yscale("log"); ax[j].set_ylim(1e-6, 1e5); ax[j].axhline(9, color="k", ls=":", lw=0.7); ax[j].axhline(25, color="k", ls="--", lw=0.7)
            ax[j].set_xticks(xx); ax[j].set_xticklabels(names, rotation=45, ha="right", fontsize=6.5); ax[j].set_title(Lb["t3"] % scen.replace("_", "+"), fontsize=7.5)
        ax[0].set_ylabel(Lb["r_y"], fontsize=7); ax[0].legend(fontsize=6, loc="upper left")
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig3_refit_survival_%s.png" % lang), dpi=200, metadata=meta); plt.close(fig)
        # fig4
        fig, ax = plt.subplots(figsize=(5.4, 3.6))
        Rs = np.array([float(lib[n]["R"](1.34)) for n in adm]); Ss = np.array([float(lib[n]["s"](1.4401)) for n in adm])
        ax.plot(Rs, Ss, ".", color="0.5", ms=4, label=Lb["ab_lib"])
        for n in NAMED:
            ax.plot(float(lib[n]["R"](1.34)), float(lib[n]["s"](1.4401)), "o", color=cols[n], ms=5)
            ax.plot(float(lib[n]["R"](1.34)), 0.5 * float(lib[n]["s"](1.4401)), "x", color=cols[n], ms=6)
            ax.annotate(n, (float(lib[n]["R"](1.34)), float(lib[n]["s"](1.4401))), fontsize=6, xytext={"SLy": (-17, 3), "T1": (4, 3)}.get(n, (3, 2)), textcoords="offset points")
        ax.plot([], [], "x", color="k", label=Lb["ab_need"])
        ax.axvspan(NICER["R"] - NICER["sR"], NICER["R"] + 1.14, color="C2", alpha=0.12, label=Lb["ab_nicer"])
        ax.set_xlabel(Lb["ab_x"]); ax.set_ylabel(Lb["ab_y"]); ax.set_title(Lb["t4"], fontsize=8); ax.legend(fontsize=6.5, loc="upper right")
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig4_eos_absorption_%s.png" % lang), dpi=200, metadata=meta); plt.close(fig)
        # fig5
        fig = plt.figure(figsize=(7.2, 5.6)); gs = fig.add_gridspec(2, 2)
        bins = np.linspace(-60, 120, 91)
        for jj, scen in enumerate(("MORE_P10", "MORE_J0337f9")):
            ax = fig.add_subplot(gs[0, jj])
            xmax = 30.0
            for tr, col, lb in (("TAL", "C3", Lb["truthT"]), ("GR", "0.4", Lb["truthG"]), ("BD", "C0", Lb["truthB"])):
                h = hist[(scen, tr)]["dBT"]; xmax = max(xmax, float(np.max(h)) + 5.0)
                ax.hist(np.clip(h, -60, 120), bins=bins, histtype="step", color=col, label=lb)
            ax.axvline(9, color="k", ls=":", lw=0.7); ax.axvline(25, color="k", ls="--", lw=0.7); ax.axvline(-9, color="k", ls=":", lw=0.7)
            ax.set_xlim(-62, min(122.0, xmax)); ax.set_xlabel(Lb["h_x"]); ax.set_ylabel(Lb["h_y"]); ax.legend(fontsize=6.5)
            ax.set_title(Lb["t5a"] % fmt_sci(ALPHA_Y_BENCH, hu) if jj == 0 else Lb["t5a2"] % (("%.1f" % J0337_FACTOR[scen]).replace(".", ",") if hu else "%.1f" % J0337_FACTOR[scen], fmt_sci(ALPHA_Y_BENCH, hu)), fontsize=7)
        ax = fig.add_subplot(gs[1, :])
        for scen, col in (("MORE", "C0"), ("MORE_P10", "C1"), ("MORE_P100", "C3"), ("MORE_J0337f9", "C2"), ("MORE_J0337f1000", "C4")):
            a = sorted([c for c in curves if c["scenario"] == scen and c["truth"] == "TAL" and c["eos_mode"] == "lib"], key=lambda c: c["alphaY"])
            b = sorted([c for c in curves if c["scenario"] == scen and c["truth"] == "BD" and c["eos_mode"] == "lib"], key=lambda c: c["alphaY"])
            ax.plot([c["alphaY"] for c in a], [c["TALclaim_3s"] for c in a], "-o", ms=2.5, color=col, label=scen.replace("_", "+").replace("J0337f", "J0337 f="))
            ax.plot([c["alphaY"] for c in b], [c["TALclaim_3s"] for c in b], ":", color=col)
        for v, ls, lb in ((caps["BD"], "--", Lb["capB"]), (caps["TAL"], "-.", Lb["capT"]), (caps["CAS"], ":", Lb["capC"])):
            ax.axvline(v, color="k", ls=ls, lw=0.7, label=lb)
        ax.set_xscale("log"); ax.set_xlabel(Lb["c_x"]); ax.set_ylabel(Lb["c_y"], fontsize=7); ax.set_ylim(-0.02, 1.02)
        ax.legend(fontsize=5.8, loc="upper left", ncol=2); ax.set_title(Lb["t5b"], fontsize=7.5)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig5_simulation_%s.png" % lang), dpi=200, metadata=meta); plt.close(fig)
        # fig6: precision requirement (all six vs J0337 only) and false-claim scan
        fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3))
        pr = [r for r in prec_rows if r["gamma"] == "MORE"]
        ax[0].loglog([r["f"] for r in pr], [max(r["dchi2_all6"], 1e-3) for r in pr], color="C3", label=Lb["lab_all"])
        ax[0].loglog([r["f"] for r in pr], [max(r["dchi2_J0337_only"], 1e-3) for r in pr], color="C2", label=Lb["lab_j"])
        ax[0].axhline(9, color="k", ls=":", lw=0.7, label=Lb["thr9"]); ax[0].axhline(25, color="k", ls="--", lw=0.7, label=Lb["thr25"])
        ax[0].set_xlim(1, 1e4); ax[0].set_ylim(0.05, 1e4); ax[0].set_xlabel(Lb["f_x"], fontsize=7.5); ax[0].set_ylabel(Lb["f_y"], fontsize=7.5)
        ax[0].legend(fontsize=6.5, loc="upper left"); ax[0].set_title(Lb["t6a"], fontsize=7.5)
        for scen, col in (("MORE", "C0"), ("MORE_P10", "C1"), ("MORE_P100", "C3"), ("MORE_J0337f9", "C2"), ("MORE_J0337f1000", "C4")):
            cc = sorted([c for c in curves if c["scenario"] == scen and c["truth"] == "BD" and c["eos_mode"] == "lib"], key=lambda c: c["alphaY"])
            x = np.array([c["alphaY"] for c in cc]); y = np.array([c["TALclaim_3s"] for c in cc]); ub = np.array([c["TALclaim_3s_cp95_upper"] for c in cc])
            ax[1].plot(x, 100 * ub, "-", color=col, lw=0.9, label=scen.replace("_", "+").replace("J0337f", "J0337 f="))
            ax[1].plot(x, 100 * y, "o", ms=2.5, color=col)
        ax[1].axvline(caps["BD"], color="k", ls="--", lw=0.7); ax[1].axhline(0.075, color="0.5", ls=":", lw=0.7)
        ax[1].set_xscale("log"); ax[1].set_xlabel(Lb["c_x"], fontsize=7.5); ax[1].set_ylabel(Lb["fp_y"] + " [%]", fontsize=6.5)
        ax[1].set_title(Lb["t6b"], fontsize=7.5); ax[1].legend(fontsize=5.5, loc="upper left", ncol=2)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig6_precision_false_positive_%s.png" % lang), dpi=200, metadata=meta); plt.close(fig)

# --------------------------------------------------------------------------------------------- driver
def wcsv(path, hdr, data):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(hdr)
        for d in data:
            w.writerow([("%.10g" % d[h]) if isinstance(d.get(h), float) else d.get(h, "") for h in hdr])

def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, np.floating): return float(o)
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)): return None
    return o

def compute(outdir):
    os.makedirs(outdir, exist_ok=True)
    N = dict(meta=dict(title="Separating TAL (branch II-Fluid) from GR and the matched Brans-Dicke control (r2)", date="2026-12-13", revision="r2",
                       author="David Szabolcsi (ORCID: 0009-0005-6300-074X)", licence="CC BY-NC 4.0 International",
                       alphaY_bench=ALPHA_Y_BENCH, alpha0_bench=A0_BENCH, alpha0_sq_bench=A0_BENCH ** 2, seed=SEED))
    p1 = part1(); N["part1"] = p1
    with open(os.path.join(outdir, "part1_action_audit.json"), "w", encoding="utf-8") as f: json.dump(clean(p1), f, indent=1, sort_keys=True)
    eos_pp = {n: make_eos(n) for n in NAMED}
    rows2, info = part2(eos_pp); N["eos_info"] = info
    hdr2 = list(rows2[0].keys())
    wcsv(os.path.join(outdir, "part2_signed_differences.csv"), hdr2, rows2)
    N["part2"] = dict(
        max_abs_ratio_dev=max(abs(r["ratio_sTAL_sBD"] - 0.5) for r in rows2),
        max_abs_lin_vs_coupled_s=max(abs(r["s_lin_conf"] - r["s_BD"]) for r in rows2),
        all_stable=all(r["stable"] for r in rows2), max_cs2=max(r["cs2_max"] for r in rows2),
        max_phi0_resid=max(r["phi0_resid"] for r in rows2),
        ranges={k: [min(r[k] for r in rows2), max(r[k] for r in rows2)] for k in rows2[0] if (k.startswith("d") and k != "dMdhc")},
        at144={n: {k: v for k, v in [r for r in rows2 if r["eos"] == n and r["point"] == "J0337+1715:p"][0].items()} for n in NAMED},
        s_range={m: [min(r["s_BD"] for r in rows2 if r["point"] == m), max(r["s_BD"] for r in rows2 if r["point"] == m)] for m in ("J0337+1715:p", "J0348+0432:p")})
    pred = pulsar_predictions(rows2)
    wcsv(os.path.join(outdir, "part2_pulsar_predictions.csv"), ["eos", "system", "model", "prediction", "sigma_now", "measured", "SN_now"], pred)
    N["pulsar_predictions"] = pred
    lib, table = build_library()
    adm = [t["name"] for t in table if t["admissible"]]
    wcsv(os.path.join(outdir, "eos_library.csv"), ["name", "family", "admissible", "M_max", "cs2_max_to_2p01", "cs2_max_to_Mmax", "R134", "R14", "Lam14", "s_144", "s_201"], table)
    N["library"] = dict(n_members=len(table), n_admissible=len(adm), rejected=[t["name"] for t in table if not t["admissible"]],
                        s144_range=[min(t["s_144"] for t in table if t["admissible"]), max(t["s_144"] for t in table if t["admissible"])],
                        R134_range=[min(t["R134"] for t in table if t["admissible"]), max(t["R134"] for t in table if t["admissible"])])
    brows, bhead = six_pulsar_bounds(rows2)
    wcsv(os.path.join(outdir, "part2_bounds.csv"), ["model", "eos", "system", "K", "zeta_hat", "sigma_zeta", "zeta_R271", "zeta_R384", "zeta_C384"], brows)
    N["bounds"] = bhead
    N["bounds_check_vs_stepA"] = dict(stepA_alphaY=ALPHA_Y_BENCH, here_alphaY=bhead["BD_R271"]["alphaY"], rel_diff=bhead["BD_R271"]["alphaY"] / ALPHA_Y_BENCH - 1)
    cas = BEPI["alphaY_cassini_2sigma"]
    N["benchmark_admissible"] = dict(alphaY=ALPHA_Y_BENCH, cassini_cap=cas, below_cassini=ALPHA_Y_BENCH <= cas,
                                     below_BD_cap=ALPHA_Y_BENCH <= bhead["BD_R271"]["alphaY"] * (1 + 1e-6), below_TAL_cap=ALPHA_Y_BENCH <= bhead["TAL_R271"]["alphaY"])
    N["range_validity_stepA"] = STEPA["range_validity"]["systems"]
    prec, prec_rows = precision_requirements(lib, adm)        # also registers the J0337-only scenarios used below
    N["precision"] = prec
    wcsv(os.path.join(outdir, "part4_precision_requirements.csv"), ["gamma", "f", "dchi2_all6", "dchi2_J0337_only"], prec_rows)
    p3 = part3(lib, adm)
    wcsv(os.path.join(outdir, "part3_refit_survival.csv"), list(p3[0].keys()), p3)
    N["part3_robust"] = {}
    for scen in SCEN:
        for truth in ("TAL", "BD"):
            for sname, _, _ in SETS:
                sel = [r for r in p3 if r["scenario"] == scen and r["truth"] == truth and r["obs_set"] == sname]
                for alt in set(r["fit_model"] for r in sel):
                    ss = [r for r in sel if r["fit_model"] == alt]
                    N["part3_robust"]["%s|%s|%s|%s" % (scen, truth, alt, sname)] = dict(
                        pre_min=min(r["dchi2_pre"] for r in ss), pre_max=max(r["dchi2_pre"] for r in ss),
                        post_min=min(r["dchi2_post"] for r in ss), post_max=max(r["dchi2_post"] for r in ss),
                        u_ratio=[r["u_best_over_u_true"] for r in ss], best_eos=[r["best_eos"] for r in ss])
    N["deformation"] = deformation_absorption(rows2)
    caps = dict(BD=bhead["BD_R271"]["alphaY"], TAL=bhead["TAL_R271"]["alphaY"], CAS=cas)
    summ, curves, hist, scan = part4(lib, adm, caps)
    wcsv(os.path.join(outdir, "part4_simulation_summary.csv"), list(summ[0].keys()), summ)
    wcsv(os.path.join(outdir, "part4_false_positive_scan.csv"), list(curves[0].keys()), curves)
    wcsv(os.path.join(outdir, "part4_recovery_curves.csv"), ["scenario", "truth", "alphaY", "TALclaim_3s", "TALclaim_5s", "TALclaim_3s_cp95_upper", "N"],
         [c for c in curves if c["eos_mode"] == "lib"])
    N["part4"] = summ; N["fp_scan"] = scan; N["j0337_factors"] = dict(J0337_FACTOR)
    N["real_data_fit"] = real_data_fit(lib, adm)
    N["sigmas"] = {s_: scenario_sigmas(s_).tolist() for s_ in SCEN}; N["channels"] = CHANNELS
    N["bepi_sigma"] = BEPI_SIG; N["nicer"] = NICER; N["cassini"] = CASSINI
    N["pulsars"] = PULSARS
    figures(outdir, rows2, lib, adm, p3, hist, [c for c in curves], caps, prec, prec_rows, scan)
    with open(os.path.join(outdir, "tal_vs_bd_numbers.json"), "w", encoding="utf-8") as f: json.dump(clean(N), f, indent=1, sort_keys=True)
    return N

def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

# --------------------------------------------------------------------------------------------- --check-tol
# Tolerances for a recomputation on a different CPU / BLAS build.  Subtracted, near-zero quantities (fixed-mass residuals dz, dLambda,
# dR, dM, phi0_resid, and the min / max of those columns) can differ by ~1e-11 from floating-point cancellation; they are compared with
# an absolute tolerance of 1e-10.  Every other number (M, R, s, bounds, chi^2, claim counts, rates) must agree to a relative 1e-9.
TOL_ABS_RESID = 1e-10; TOL_REL = 1e-9; TOL_ABS_FLOOR = 1e-14
RESID_KEYS = ("dz_", "dLam", "dR_", "dM_", "phi0_resid", "resid", "dlogp1", "dR_km")
def _is_resid(path): return any(k in str(p) for p in path for k in RESID_KEYS)
def _num_ok(a, b, path):
    if a == b: return True
    if a != a and b != b: return True                    # NaN == NaN
    if _is_resid(path): return abs(a - b) <= TOL_ABS_RESID + TOL_REL * abs(a)
    return abs(a - b) <= TOL_ABS_FLOOR + TOL_REL * abs(a)
def _walk(a, b, path, bad):
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b): bad.append((path, "keys differ")); return
        for k in a: _walk(a[k], b[k], path + [k], bad)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b): bad.append((path, "length differs")); return
        for k, (x, y) in enumerate(zip(a, b)): _walk(x, y, path + [k], bad)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        if not _num_ok(float(a), float(b), path): bad.append((path, "%r vs %r" % (a, b)))
    elif a != b: bad.append((path, "%r vs %r" % (a, b)))
def compare_tol(fa, fb):
    bad = []
    if fa.endswith(".json"): _walk(json.load(open(fa, encoding="utf-8")), json.load(open(fb, encoding="utf-8")), [], bad); return bad
    ra = list(csv.reader(open(fa, encoding="utf-8"))); rb = list(csv.reader(open(fb, encoding="utf-8")))
    if len(ra) != len(rb) or ra[0] != rb[0]: return [(["rows/header"], "shape differs")]
    for i_, (x, y) in enumerate(zip(ra[1:], rb[1:])):
        for h, u, v in zip(ra[0], x, y):
            try: uf, vf = float(u), float(v)
            except ValueError:
                if u != v: bad.append(([i_, h], "%r vs %r" % (u, v)))
                continue
            if uf != uf and vf != vf: continue          # both cells are 'nan' (not applicable): equal
            if not _num_ok(uf, vf, [h]): bad.append(([i_, h], "%r vs %r" % (u, v)))
    return bad

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); ap.add_argument("--check-tol", action="store_true"); a = ap.parse_args()
    if a.check or a.check_tol:
        tmp = tempfile.mkdtemp(prefix="tvb_check_")
        compute(tmp); bad = []
        if a.check:
            for fn in OUTS:
                if sha(os.path.join(tmp, fn)) != sha(os.path.join(HERE, fn)): bad.append(fn)
            shutil.rmtree(tmp)
            print("check: %d/%d files byte-identical" % (len(OUTS) - len(bad), len(OUTS)))
            if bad: print("differing:", bad); sys.exit(1)
        else:
            nbad = 0
            for fn in OUTS:
                fa, fb = os.path.join(tmp, fn), os.path.join(HERE, fn)
                if fn.endswith(".png"):       # image bytes depend on the matplotlib / freetype build; only presence and a sane size are required
                    ok = os.path.getsize(fa) > 10000 and os.path.getsize(fb) > 10000
                    if not ok: bad.append(fn)
                    continue
                d = compare_tol(fa, fb)
                if d: bad.append(fn); nbad += len(d); print(fn, "differs:", d[:3])
            shutil.rmtree(tmp)
            print("check-tol: %d/%d files agree within tolerance (residual columns abs 1e-10, all others rel 1e-9; PNG presence only)" % (len(OUTS) - len(bad), len(OUTS)))
            if bad: print("outside tolerance:", bad); sys.exit(1)
    else:
        compute(HERE); print("written:", len(OUTS), "files")
