#!/usr/bin/env python3
"""sigma_prime.py - second-order neutron-star aether sensitivity sigma' for the TAL benchmark (Einstein-aether at linear
order in the couplings, with the TAL scalar coupling of matter to the aether), validation, the alpha2-hat row, the
alpha1-hat rows with computed sensitivities, and the graviton-loop beta row with the Einstein-aether EFT cutoff.

Usage:
  python3 sigma_prime.py                 compute everything (about 10-15 min) and write outputs + figures
  python3 sigma_prime.py --validate SET  long validation runs (SET = V1, V2 or V4; about 15 min each) -> validation_SET.json
  python3 sigma_prime.py --check [--check-tol 1e-6]   recompute and compare with the stored sigma_prime_results.json
  python3 sigma_prime.py --unit-test     fast unit tests (about 2 min)
Units: geometric (G = c = 1) inside the solver, SI for reported dimensional numbers, GeV for EFT scales.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X); CC BY-NC 4.0 International.
"""
import argparse, csv, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sp_core as S
import sp_fd as FDm
import sp_weak as W
import eosfam as F
PI = math.pi
IN = os.path.join(HERE, "inputs", "micro")
MN = json.load(open(os.path.join(IN, "micro_action_numbers.json"), encoding="utf-8"))
EXT = json.load(open(os.path.join(IN, "ext_numbers.json"), encoding="utf-8"))
GATE = json.load(open(os.path.join(IN, "offshell_gate_numbers.json"), encoding="utf-8"))
NSROWS = list(csv.DictReader(open(os.path.join(IN, "ns_charges.csv"), encoding="utf-8")))
AE = MN["aether"]; BENCH = {k: AE[k] for k in ("c1", "c2", "c3", "c4")}; C13 = AE["c13"]
X_B = MN["anchors"]["x_bench"]; ALPHA_Y = 4 * PI * X_B
EOS = ["SLy", "APR4", "T1", "T2", "MPA1", "H4"]
MASSES = [1.2, 1.4, 1.46, 1.492, 1.6, 1.8, 2.0]
VSETS = {"V1": dict(c1=5e-6, c2=2e-6, c3=-5e-6, c4=-1e-6), "V2": dict(c1=2e-6, c2=4e-6, c3=-2e-6, c4=2e-6),
         "V4": dict(c1=10e-6, c2=1e-6, c3=-10e-6, c4=-7e-6)}
VC = [0.001, 0.002, 0.004, 0.007, 0.01, 0.015, 0.02]
A2HAT_SPIN = 1.6e-9          # Shao et al. 2013, CQG 30, 165019, arXiv:1307.2552 (solitary pulsars, spin precession, 95 % C.L.)
A2HAT_ORB = 1.8e-4           # Shao & Wex 2012, CQG 29, 215018, arXiv:1209.4503 (small-eccentricity binaries, orbital, 95 % C.L.)
A1_J1738 = (-3.5e-5, 3.3e-5) # Shao & Wex 2012 (as used in the micro-action package)
A1_J1909 = 2.1e-5            # Liu et al. 2020, MNRAS 499, 2276, arXiv:2009.12544
FOUTCH_F = (-0.209, -0.193)  # Foutch 2026, Zenodo 10.5281/zenodo.24121549 (unreviewed): spin-precession alpha2-hat = eta F(x, C), line L x ~ 1, C = 0.1318-0.2024
FOUTCH_ETA_MAX = 7.684e-9    # same source: eta needed on line L over the compactness scan for the combined Shao et al. 2013 bound
C14_MAX = 2.5e-5             # Oost, Mukohyama & Wang 2018, PRD 97, 124023, arXiv:1802.04303
RAD = EXT["radiative"]; BETA_MAX = 9.668962265e-07; K_MIX = RAD["kappa_mix"]; MPL = RAD["MPl_reduced_GeV"]
OUTS = ["sigma_prime_results.json", "sigma_prime_table.csv", "convergence.csv", "test_table_updated.csv", "eft_cutoff_scan.csv"]
FIGS = ["fig1_sigma_prime", "fig2_validation", "fig3_methods", "fig4_eft_cutoff", "fig5_alpha2hat_scaling"]

def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)

_SYM = {}
def sym():
    if not _SYM:
        ex, sy, ck = S.symbolic()
        _SYM.update(ex=ex, sy=sy, ck=ck, L=S.lambdify_all(ex, sy))
    return _SYM

def make_eos(name):
    if name in ("T1", "T2"):
        tr = json.load(open(os.path.join(HERE, "inputs", "results", "truth_eos.json")))
        return F.eft6(tr[name]["theta"], name)
    return F.read_named(name)

def omega_newton(star):
    """Newtonian self-energy Omega = -int m eps / r dV (geometric units), used only to express weak-field formulas."""
    r = np.linspace(star.r_start, star.R, 40001); st = star.sol.sol(r)
    e = star.E.at(np.maximum(st[1], 1e-14))[0] * (st[1] > 1e-13)
    return -float(np.trapezoid(4 * PI * r * st[0] * e, r))

def sigma_wf(cpl, Om_over_M):
    c14 = cpl["c1"] + cpl["c4"]; c2 = cpl["c1"] + cpl["c2"] + cpl["c3"]
    s = -c14 * (c14 + 11 * c2) / (3 * c2) * Om_over_M
    sp_ = c14 * (227 * c2 ** 2 + 61 * c14 * c2 + 12 * c14 ** 2) / (15 * c2 ** 2) * Om_over_M
    return s, sp_

def shoot_rich(star, cpl, kT, **kw):
    """shooting solution at r_out = 1e5 R and 1e6 R; Richardson in R/r_out (the truncation error is linear in R/r_out)."""
    L = sym()["L"]
    a = S.solve_star_shoot(star, L, cpl, kT, rout_fac=1e5, **kw); b = S.solve_star_shoot(star, L, cpl, kT, rout_fac=1e6, **kw)
    out = {}
    for k in ("sigma", "sigma_prime", "Q2", "Q4"):
        out[k] = b[k] + (b[k] - a[k]) / 9.0; out[k + "_1e5"] = a[k]; out[k + "_1e6"] = b[k]
    out["f0"] = b["f0"]; out["rich_rel_sigma"] = abs(out["sigma"] - a["sigma"]) / abs(out["sigma"])
    out["rich_rel_sigma_prime"] = abs(out["sigma_prime"] - a["sigma_prime"]) / abs(out["sigma_prime"])
    return out

# ------------------------------------------------------------------------------- strong-field PPN objects (Gupta et al. 2021)
def a1hat_strong(s1, s2, m1, m2, a1, a2, ca, cw, cs, ct, sp1=0.0, sp2=0.0):
    """Gupta et al. 2021 Eq. (21) objects and Eq. (A.14); identical to micro_action_ext.a1hat_strong."""
    Gs = 1 / ((1 + s1) * (1 + s2))
    Q = -0.5 * (2 - ca) / (2 * cs - ca) * (a1 - 2 * a2) * (s1 + s2) + 3 * (2 - ca) / (2 * cs + ct) * s1 * s2
    Rr = 0.5 * (8 + a1) / (cw + cs) * (-cw * (s1 + s2) + (1 - cw) * s1 * s2)
    C12 = Gs * (a1 - a2 - 3 * (s1 + s2) - Q - Rr); Ee = Gs * (a2 + Q - Rr); Bm = 0.5 * Gs * (s1 - s2)
    m = m1 + m2; Dl = (m2 - m1) / m
    A1 = -sp1 / (1 + s1); A2 = -sp2 / (1 + s2); A_1 = (m2 / m) * A1 - (-m1 / m) * A2; A_2 = (m2 / m) ** 2 * A1 - (-m1 / m) ** 2 * A2
    a1h = (Dl * (C12 + Ee) - 6 * Bm - 2 * Gs * A_2) / Dl
    a2h = Ee - Gs * A_1
    return a1h, a2h, Ee, Gs

def ns_K(eos, m):
    best = min((r for r in NSROWS if r["eos"] == eos), key=lambda r: abs(float(r["M"]) - m))
    assert abs(float(best["M"]) - m) < 1e-6, (eos, m)
    return float(best["K_fluid"])

def eft_scales(c1, c2, c13, c14):
    """Einstein-aether / khronometric EFT cutoffs [GeV]. Khronon sector (Blas, Pujolas & Sibiryakov 2011, JHEP 04 (2011) 018,
    arXiv:1007.3503, Eqs. (13), (71), (72)) with the map of Jacobson 2010 (PRD 81, 101502, arXiv:1001.4823):
    alpha = c14/(1-c13), lambda - 1 = (c2 + c13)/(1 - c13); vector sector: aether VEV scale v = M sqrt(c_i) (Withers 2009,
    CQG 26, 225009, arXiv:0905.2446, c_i = (v/M)^2 c~_i with c~_i ~ 1), taken with c1."""
    al = c14 / (1 - c13); lm1 = (c2 + c13) / (1 - c13)
    Ma = math.sqrt(al) * MPL; Ml = math.sqrt(lm1) * MPL
    Lp = min(Ma ** -0.5 * Ml ** 1.5, Ma ** 1.5 * Ml ** -0.5); Lw = min(math.sqrt(Ma * Ml), Ma ** -1.5 * Ml ** 2.5)
    Lv = math.sqrt(c1) * MPL
    return dict(M_alpha=Ma, M_lambda=Ml, Lambda_p=Lp, Lambda_omega=Lw, Lambda_vector=Lv, Lambda_ae=min(Lp, Lw, Lv))

def beta_grav(Lam):
    return K_MIX * (Lam / MPL) ** 2 / (16 * PI ** 2)


def spin_route():
    """solitary-pulsar spin-precession alpha2-hat from the external F(x, C) table of Foutch 2026 (aether part only, eta = c14, xi = 1)."""
    eta = AE["c14"] / (1 - AE["c13"]); x = AE["c14"] / AE["c2"]
    v = [eta * f for f in FOUTCH_F]
    return dict(eta=eta, x=x, F_range=list(FOUTCH_F), alpha2hat_spin_range=[min(v), max(v)], factor_over_bound=[abs(max(v)) / A2HAT_SPIN, abs(min(v)) / A2HAT_SPIN],
                eta_max_line_L=FOUTCH_ETA_MAX, eta_over_eta_max=eta / FOUTCH_ETA_MAX, status="fail" if abs(max(v)) > A2HAT_SPIN else "pass")

def a2_tuning(rows):
    """alpha2-hat under a common rescaling k of all aether couplings (c_i -> k c_i, so sigma_ae, sigma'_ae, alpha1, alpha2 scale with k)
    and a rescaling q = x / x_bench of the TAL coupling (sigma_TAL, sigma'_TAL scale with q). Linear order in both couplings."""
    a1, a2 = AE["alpha1"], AE["alpha2"]; cw, ca, cs, ct = AE["c1"] - AE["c3"], AE["c14"], AE["c13"], AE["c13"] + 3 * AE["c2"]
    def f(r, k, q):
        sae, spae = r["sigma_ae"], r["sigma_prime_ae"]; sT, spT = r["sigma_cpl"] - sae, r["sigma_prime_cpl"] - spae
        return a1hat_strong(k * sae + q * sT, 0.0, r["M_sun"], 1e12, k * a1, k * a2, k * ca, k * cw, k * cs, k * ct, sp1=k * spae + q * spT)[1]
    ks = np.geomspace(1e-5, 10.0, 2401); out = dict(k_grid=[float(ks[0]), float(ks[-1]), len(ks)])
    worst1 = np.array([max(abs(f(r, k, 1.0)) for r in rows) for k in ks]); worst0 = np.array([max(abs(f(r, k, 0.0)) for r in rows) for k in ks])
    i1 = int(np.argmin(worst1)); out.update(best_k_with_TAL=float(ks[i1]), best_worst_alpha2hat_with_TAL=float(worst1[i1]),
                                           best_c14_with_TAL=float(ks[i1] * ca))
    ok0 = ks[worst0 < A2HAT_SPIN]
    out["k_max_aether_only"] = float(ok0.max()) if ok0.size else 0.0; out["c14_max_aether_only"] = out["k_max_aether_only"] * ca
    # TAL part alone at the benchmark aether point: q such that the TAL increment stays below the bound for every star
    dT = [abs(f(r, 1.0, 1.0) - f(r, 1.0, 0.0)) for r in rows]; out["TAL_increment_max"] = float(max(dT)); out["TAL_increment_min"] = float(min(dT))
    out["q_max_TAL_increment"] = float(A2HAT_SPIN / max(dT)); out["x_max_TAL_increment"] = out["q_max_TAL_increment"] * X_B
    # cancellation point per star (k* with alpha2-hat = 0 at q = 1), from a sign change on the grid refined by bisection
    kst = []
    for r in rows:
        v = np.array([f(r, k, 1.0) for k in ks]); idx = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
        if idx.size == 0:
            kst.append(dict(eos=r["eos"], M_sun=r["M_sun"], k_star=float("nan"))); continue
        lo, hi = ks[idx[0]], ks[idx[0] + 1]
        for _ in range(80):
            mid = math.sqrt(lo * hi)
            if np.sign(f(r, mid, 1.0)) == np.sign(f(r, lo, 1.0)):
                lo = mid
            else:
                hi = mid
        kst.append(dict(eos=r["eos"], M_sun=r["M_sun"], k_star=float(math.sqrt(lo * hi))))
    good = [x["k_star"] for x in kst if not math.isnan(x["k_star"])]
    out["k_star_rows"] = kst; out["k_star_range"] = [min(good), max(good)] if good else [float("nan")] * 2
    out["k_star_spread_rel"] = (max(good) / min(good) - 1) if good else float("nan")
    out["curve_k"] = ks[::40].tolist(); out["curve_worst_with_TAL"] = worst1[::40].tolist(); out["curve_worst_aether_only"] = worst0[::40].tolist()
    out["status"] = "pass" if out["best_worst_alpha2hat_with_TAL"] < A2HAT_SPIN else "fail"
    return out

# ------------------------------------------------------------------------------------------------ main computation
def compute(fast=False):
    t0 = time.time(); N = {}
    s = sym(); N["symbolic_core"] = {k: (v if isinstance(v, (bool, int, float, str)) else str(v)) for k, v in s["ck"].items()}
    wf, wck = W.weak_field(s["ex"], s["sy"]); N["symbolic_weak"] = {k: True for k in wck}
    N["weak_field_formulas"] = {k: {kk: str(vv) for kk, vv in v.items()} for k, v in wf.items()}
    N["n_sympy_assertions"] = len(s["ck"]) + len(wck)
    log("sympy assertions:", N["n_sympy_assertions"])
    rows = []; stars = {}
    eoss = EOS if not fast else ["SLy"]
    for e in eoss:
        E = make_eos(e)
        for m in (MASSES if not fast else [1.4]):
            try:
                st = S.StarEOS(E, m, ALPHA_Y, name=e)
            except StopIteration:
                log("mass", m, "not reached for", e); continue
            st.E = E; stars[(e, m)] = st
            Om = omega_newton(st)
            ra = shoot_rich(st, BENCH, 0.0); rc = shoot_rich(st, BENCH, 1.0)
            swf, spwf = sigma_wf(BENCH, Om / st.M)
            row = dict(eos=e, M_sun=m, R_km=st.R, C=st.C, Omega_over_M=Om / st.M, phi_c=float(st.fields(np.array([st.r_start]))[6][0]), phi_R=st.phiR,
                       sigma_ae=ra["sigma"], sigma_prime_ae=ra["sigma_prime"], Q4_over_M_ae=ra["Q4"] / st.M, f0_ae=ra["f0"],
                       sigma_cpl=rc["sigma"], sigma_prime_cpl=rc["sigma_prime"], Q4_over_M_cpl=rc["Q4"] / st.M, f0_cpl=rc["f0"],
                       sigma_wf=swf, sigma_prime_wf=spwf, rich_rel_max=max(ra["rich_rel_sigma"], ra["rich_rel_sigma_prime"], rc["rich_rel_sigma"], rc["rich_rel_sigma_prime"]))
            rows.append(row); log(e, m, "C=%.4f sigma_ae=%.5e sigma'_ae=%.5e sigma_cpl=%.5e sigma'_cpl=%.5e" % (st.C, ra["sigma"], ra["sigma_prime"], rc["sigma"], rc["sigma_prime"]))
    N["rows"] = rows
    # ---------------- independent schemes at 1.4 Msun: shooting (DOP853), collocation BVP (aether), finite-difference-in-p (FD)
    Lx = FDm.exact_lagrangian(); methods = []
    for e in eoss:
        st = stars[(e, 1.4)]
        for kT in (0.0, 1.0):
            a = S.solve_star_shoot(st, s["L"], BENCH, kT, rout_fac=1e5)
            fd = FDm.FD(st, Lx, BENCH, kT, N=2000, rout_fac=1e5).fit(ps=(0.1, 0.2, 0.3, 0.4), deg=4)
            mrow = dict(eos=e, kT=kT, shoot_sigma=a["sigma"], shoot_sigma_prime=a["sigma_prime"], fd_sigma=fd["sigma"], fd_sigma_prime=fd["sigma_prime"])
            if kT == 0.0:
                try:
                    b = S.solve_star(st, s["L"], BENCH, kT, rout_fac=1e5)
                    mrow.update(bvp_sigma=b["sigma"], bvp_sigma_prime=b["sigma_prime"])
                except RuntimeError as ex:
                    mrow.update(bvp_sigma=float("nan"), bvp_sigma_prime=float("nan"), bvp_note=str(ex))
            mrow["max_rel_diff_sigma_prime"] = max(abs(mrow[k] / mrow["shoot_sigma_prime"] - 1) for k in mrow if k.endswith("sigma_prime") and not math.isnan(mrow[k]))
            methods.append(mrow); log("methods", e, kT, "max rel diff sigma' %.2e" % mrow["max_rel_diff_sigma_prime"])
    N["methods"] = methods
    # ---------------- convergence (SLy 1.4 Msun, coupled)
    st = stars[("SLy", 1.4)]; conv = []
    def addc(label, o):
        conv.append(dict(case=label, sigma=o["sigma"], sigma_prime=o["sigma_prime"]))
    for kw, lab in ((dict(), "reference r0=1e-3 km, r_out=1e5 R, rtol=1e-11, DOP853"), (dict(rout_fac=1e4), "r_out = 1e4 R"), (dict(rout_fac=1e6), "r_out = 1e6 R"),
                    (dict(r0=1e-2), "r0 = 1e-2 km"), (dict(rtol=1e-9), "rtol = 1e-9"), (dict(rtol=1e-13), "rtol = 1e-13"), (dict(method="Radau"), "Radau (implicit) integrator")):
        addc("shooting: " + lab, S.solve_star_shoot(st, s["L"], BENCH, 1.0, **kw))
    for Ng in (1000, 2000, 4000):
        addc("FD: N = %d elements" % Ng, FDm.FD(st, Lx, BENCH, 1.0, N=Ng, rout_fac=1e5).fit(ps=(0.1, 0.2, 0.3, 0.4), deg=4))
    addc("FD: boosts p = 0.05..0.25, cubic in p^2", FDm.FD(st, Lx, BENCH, 1.0, N=2000, rout_fac=1e5).fit(ps=(0.05, 0.1, 0.15, 0.2, 0.25), deg=3))
    addc("FD: 32 angular nodes", FDm.FD(st, Lx, BENCH, 1.0, N=2000, rout_fac=1e5, nx=32).fit(ps=(0.1, 0.2, 0.3, 0.4), deg=4))
    ref = conv[0]
    for c in conv:
        c["rel_dev_sigma"] = c["sigma"] / ref["sigma"] - 1; c["rel_dev_sigma_prime"] = c["sigma_prime"] / ref["sigma_prime"] - 1
    N["convergence"] = conv
    N["convergence_max_rel_dev_sigma_prime_excl_rout1e4"] = max(abs(c["rel_dev_sigma_prime"]) for c in conv if "1e4" not in c["case"])
    # ---------------- validation summary (from the long runs, if present)
    N["validation"] = validation_summary()
    # ---------------- alpha2-hat row
    a1, a2 = AE["alpha1"], AE["alpha2"]; cw, ca, cs, ct = AE["c1"] - AE["c3"], AE["c14"], AE["c13"], AE["c13"] + 3 * AE["c2"]
    a2rows = []
    for r in rows:
        for var in ("cpl", "ae"):
            sg, spv = r["sigma_" + var], r["sigma_prime_" + var]
            _, a2h, Ee, Gs = a1hat_strong(sg, 0.0, r["M_sun"], 1e12, a1, a2, ca, cw, cs, ct, sp1=spv)
            a2rows.append(dict(eos=r["eos"], M_sun=r["M_sun"], variant=var, sigma=sg, sigma_prime=spv, E_part=Ee, alpha2hat=a2h,
                               over_spin_bound=abs(a2h) / A2HAT_SPIN, over_orbital_bound=abs(a2h) / A2HAT_ORB))
    N["alpha2hat_rows"] = a2rows
    sel = [x for x in a2rows if x["variant"] == "cpl"]
    N["alpha2hat"] = dict(SLy_1p4=[x for x in sel if x["eos"] == "SLy" and x["M_sun"] == 1.4][0],
                          range=[min(x["alpha2hat"] for x in sel), max(x["alpha2hat"] for x in sel)],
                          range_ae=[min(x["alpha2hat"] for x in a2rows if x["variant"] == "ae"), max(x["alpha2hat"] for x in a2rows if x["variant"] == "ae")],
                          sigma_prime_range=[min(x["sigma_prime"] for x in sel), max(x["sigma_prime"] for x in sel)],
                          sigma_prime_tolerance=EXT["strong_field"]["alpha2hat_sigmaprime_max"], spin_bound=A2HAT_SPIN, orbital_bound=A2HAT_ORB,
                          min_factor_over_spin_bound=min(x["over_spin_bound"] for x in a2rows),
                          max_factor_over_orbital_bound=max(x["over_orbital_bound"] for x in a2rows))
    N["alpha2hat"]["status_spin_mapping"] = "fail" if N["alpha2hat"]["min_factor_over_spin_bound"] > 1 else "pass"
    N["alpha2hat"]["status_orbital"] = "pass" if N["alpha2hat"]["max_factor_over_orbital_bound"] < 1 else "fail"
    N["alpha2hat_tuning"] = a2_tuning(rows); N["alpha2hat_spin_route"] = spin_route()
    # ---------------- alpha1-hat rows with computed sigma and sigma' (aether part as in the micro package, TAL part -4k/(1+k))
    WD = GATE["white_dwarfs"]; a1rows = []
    for nm, mp, mc, wdk, lo, hi in (("J1738+0333", 1.46, 0.181, "WD_0.181", A1_J1738[0], A1_J1738[1]), ("J1909-3744", 1.492, 0.209, "WD_0.209", -A1_J1909, A1_J1909)):
        Kc = 1 - WD[wdk]["threeP_over_Mc2"]; Omwd = -WD[wdk]["Omega_over_Mc2"]
        s_wd = (a1 - 2 * a2 / 3) * Omwd; sp_wd = sigma_wf(BENCH, Omwd)[1]
        for r in [x for x in rows if abs(x["M_sun"] - mp) < 1e-9]:
            kk = X_B * ns_K(r["eos"], mp) * Kc; tal = -4 * kk / (1 + kk)
            res = {}
            for var in ("ae", "cpl"):
                a1h = a1hat_strong(r["sigma_" + var], s_wd, mp, mc, a1, a2, ca, cw, cs, ct, sp1=r["sigma_prime_" + var], sp2=sp_wd)[0]
                res[var] = tal + a1h
            a1rows.append(dict(system=nm, eos=r["eos"], alpha1hat_TAL=tal, total_ae_sigma=res["ae"], total_cpl_sigma=res["cpl"], bound_lo=lo, bound_hi=hi,
                               passes=int(all(lo <= v <= hi for v in res.values()))))
    N["alpha1hat_rows"] = a1rows; N["alpha1hat_all_pass"] = all(x["passes"] for x in a1rows)
    # ---------------- EFT cutoff and graviton-loop beta
    sc = eft_scales(AE["c1"], AE["c2"], AE["c13"], AE["c14"])
    sc["beta_grav_at_Lambda_ae"] = beta_grav(sc["Lambda_ae"]); sc["beta_bound"] = BETA_MAX; sc["margin"] = BETA_MAX / sc["beta_grav_at_Lambda_ae"]
    sc["Lambda_max_GeV"] = MPL * math.sqrt(16 * PI ** 2 * BETA_MAX / K_MIX); sc["c14_max_for_pass"] = 16 * PI ** 2 * BETA_MAX / K_MIX
    sc["beta_aether_loops_at_Lambda_ae"] = 8 * MN["U2Y"]["phi_lab"] * (sc["Lambda_ae"] / MPL) ** 2 / (16 * PI ** 2 * AE["c14"])
    sc["beta_phi_loops_at_MPl"] = K_MIX * (X_B / 2) / (16 * PI ** 2); sc["c14_obs_max"] = C14_MAX
    scan = []
    for c14 in np.geomspace(1e-9, C14_MAX, 61):
        for ratio in (1.0, 3.0, 10.0):
            c1 = max(c14, 0.5 * c14 * ratio)
            g = eft_scales(c1, c14 * (1 + 1e-4), 0.0, c14)
            scan.append(dict(c14=c14, c1_over_c14=c1 / c14, Lambda_ae=g["Lambda_ae"], beta=beta_grav(g["Lambda_ae"]), passes=int(beta_grav(g["Lambda_ae"]) < BETA_MAX)))
    sc["scan_all_pass"] = all(x["passes"] for x in scan); sc["scan_max_beta"] = max(x["beta"] for x in scan)
    sc["status"] = "pass" if sc["beta_grav_at_Lambda_ae"] < BETA_MAX and sc["scan_all_pass"] else "fail"
    N["eft"] = sc; N["eft_scan"] = scan
    N["meta"] = dict(runtime_s=round(time.time() - t0, 1), alphaY=ALPHA_Y, x_bench=X_B, bench=BENCH, c13=C13)
    return N

def validation_run(setname):
    """long runs: Tolman VII at small compactness, FD method, r_out = 1e5 R and 1e6 R with Richardson."""
    cv = VSETS[setname]; Lx = FDm.exact_lagrangian(); out = []
    for C in VC:
        st = S.StarTolman(C, 0.0); row = dict(C=C)
        for rf in (1e5, 1e6):
            o = FDm.FD(st, Lx, cv, 0.0, N=2000, rout_fac=rf).fit(ps=(0.1, 0.2, 0.3, 0.4), deg=4)
            row["sig_%g" % rf] = o["sigma"]; row["sigp_%g" % rf] = o["sigma_prime"]
        row["sig"] = row["sig_1e+06"] + (row["sig_1e+06"] - row["sig_100000"]) / 9; row["sigp"] = row["sigp_1e+06"] + (row["sigp_1e+06"] - row["sigp_100000"]) / 9
        out.append(row); log(setname, C, row["sig"], row["sigp"])
    if setname == "V1":     # TAL self-field check at weak field: sigma_cpl - sigma_ae = -4 x Omega/M = (20/7) x C (Tolman VII)
        tal = []
        for C in (0.002, 0.005):
            st = S.StarTolman(C, ALPHA_Y)
            o0 = FDm.FD(st, Lx, cv, 0.0, N=2000, rout_fac=1e5).fit(ps=(0.1, 0.2, 0.3, 0.4), deg=4)
            o1 = FDm.FD(st, Lx, cv, 1.0, N=2000, rout_fac=1e5).fit(ps=(0.1, 0.2, 0.3, 0.4), deg=4)
            tal.append(dict(C=C, dsigma=o1["sigma"] - o0["sigma"], dsigma_prime=o1["sigma_prime"] - o0["sigma_prime"], analytic=20.0 / 7.0 * X_B * C))
        out.append(dict(tal=tal))
    json.dump(out, open(os.path.join(HERE, "validation_%s.json" % setname), "w"), indent=1)

def gupta80(a1, a2, cw, variant, sgn=-1):
    """Gupta et al. 2021 Eq. (80) at linear order. variant 'eq80': prefactor (4 alpha1)^2 as typeset; 'eq82': prefactor 4 alpha1^2.
    sgn: sign in front of the 16 alpha1^2 alpha2 (...) term (the sign is not legible in the text layer; -1 is our reading)."""
    t1 = 5.0 / 21.0 * (-3 * a1 + 2 * a2)
    t2 = 5.0 * (573 * a1 ** 3 + a1 ** 2 * (67669 - 764 * a2) + 96416 * a2 ** 2 + 68 * a1 * a2 * (-2632 + 9 * a2)) / (252252 * a1)
    pre = (4 * a1) ** 2 if variant == "eq80" else 4 * a1 ** 2
    br = (pre * (8 + a1) * (36773030 * a1 ** 2 - 39543679 * a1 * a2 + 11403314 * a2 ** 2)
          + cw * (-1970100 * a1 ** 5 + 13995878400 * a2 ** 3 + 640 * a1 * a2 ** 2 * (-49528371 + 345040 * a2)
                  + 5 * a1 ** 4 * (-19596941 + 788040 * a2) + a1 ** 3 * (-2699192440 + 440184934 * a2 - 5974000 * a2 ** 2)
                  + sgn * 16 * a1 ** 2 * a2 * (1294533212 - 29152855 * a2 + 212350 * a2 ** 2)))
    return t1, t2, br / (1801079280 * cw * a1 ** 2)

def validation_summary():
    out = {}
    for k, cv in VSETS.items():
        p = os.path.join(HERE, "validation_%s.json" % k)
        if not os.path.exists(p):
            out[k] = "missing"; continue
        data = json.load(open(p)); rows = [d for d in data if "C" in d]
        c14 = cv["c1"] + cv["c4"]; c2 = cv["c1"] + cv["c2"] + cv["c3"]; a1 = -4 * c14; a2 = -(c14 / 2) * (1 - c14 / c2); cw = cv["c1"] - cv["c3"]
        a = -(5 / 7) * (a1 - 2 * a2 / 3); ap = sigma_wf(cv, -5 / 7)[1]
        C = np.array([d["C"] for d in rows]); sg = np.array([d["sig"] for d in rows]); spp = np.array([d["sigp"] for d in rows])
        bC = (sg / C - a) / C; bpC = (spp / C - ap) / C
        V = np.vstack([np.ones_like(C), C, C ** 2]).T
        fb = np.linalg.lstsq(V, bC, rcond=None)[0]
        Vl = np.vstack([np.ones_like(C), np.log(C), C]).T
        fl, res_l, _, _ = np.linalg.lstsq(Vl, bC, rcond=None)
        fbp = np.linalg.lstsq(V, bpC, rcond=None)[0]
        # leading coefficients from a free fit (no analytic input)
        V2 = np.vstack([np.ones_like(C), C, C ** 2, C ** 3]).T
        lead = np.linalg.lstsq(V2, sg / C, rcond=None)[0][0]; leadp = np.linalg.lstsq(V2, spp / C, rcond=None)[0][0]
        g80 = gupta80(a1, a2, cw, "eq80"); g82 = gupta80(a1, a2, cw, "eq82"); g82p = gupta80(a1, a2, cw, "eq82", sgn=+1); g80p = gupta80(a1, a2, cw, "eq80", sgn=+1)
        o = dict(alpha1=a1, alpha2=a2, c_omega=cw, a_analytic=a, a_fit=lead, a_rel_dev=lead / a - 1, ap_analytic=ap, ap_fit=leadp, ap_rel_dev=leadp / ap - 1,
                 b_fit=fb[0], b_gupta=g80[1], b_rel_dev=fb[0] / g80[1] - 1, c_fit=fb[1], c_gupta_eq80=g80[2], c_gupta_4a1sq=g82[2], c_gupta_4a1sq_plus=g82p[2], c_gupta_eq80_plus=g80p[2],
                 c_rel_dev=dict(eq80=fb[1] / g80[2] - 1, eq80_plus=fb[1] / g80p[2] - 1, a1sq=fb[1] / g82[2] - 1, a1sq_plus=fb[1] / g82p[2] - 1),
                 log_fit_coeff=fl[1], log_fit_b0=fl[0], b_residual_max=float(np.max(np.abs(V @ fb - bC))), sigma_prime_C2_coeff=fbp[0],
                 Cs=C.tolist(), b_points=bC.tolist())
        tal = [d for d in data if "tal" in d]
        if tal:
            o["tal"] = tal[0]["tal"]; o["tal_max_rel_dev"] = max(abs(t["dsigma"] / t["analytic"] - 1) for t in tal[0]["tal"])
            o["tal_sigma_prime_rel"] = max(abs(t["dsigma_prime"] / t["dsigma"] + 1) for t in tal[0]["tal"])
            t1, t2 = tal[0]["tal"][0], tal[0]["tal"][1]     # linear extrapolation in C to C -> 0
            r1, r2 = t1["dsigma"] / t1["analytic"], t2["dsigma"] / t2["analytic"]
            q1, q2 = t1["dsigma_prime"] / t1["dsigma"], t2["dsigma_prime"] / t2["dsigma"]
            o["tal_ratio_extrapolated_C0"] = r1 - (r2 - r1) / (t2["C"] - t1["C"]) * t1["C"]
            o["tal_sigma_prime_over_sigma_extrapolated_C0"] = q1 - (q2 - q1) / (t2["C"] - t1["C"]) * t1["C"]
        out[k] = o
    return out

# ------------------------------------------------------------------------------------------------ outputs
def updated_tests(N):
    src = list(csv.DictReader(open(os.path.join(IN, "test_table.csv"), encoding="utf-8")))
    out = []
    a2 = N["alpha2hat"]; e = N["eft"]
    for r in src:
        r = dict(r)
        if r["key"] == "a2hat":
            v = a2["SLy_1p4"]["alpha2hat"]
            r.update(value="%.6e" % v, bound_lo=-A2HAT_SPIN, bound_hi=A2HAT_SPIN, status="fail",
                     note_en="sigma' computed (this work): %.2e (SLy 1.4); |alpha2-hat| exceeds 1.6e-9 by %.0fx (all EOS/masses); mapping of the solitary-pulsar spin bound onto Gupta (A.14) assumed" % (a2["SLy_1p4"]["sigma_prime"], a2["min_factor_over_spin_bound"]),
                     note_hu="sigma' kiszámítva (ez a munka): %.2e (SLy 1,4); |alpha2-kalap| %.0f-szorosan meghaladja az 1,6e-9 korlátot (minden EOS/tömeg); a magányos pulzár spinkorlát Gupta (A.14) szerinti megfeleltetése feltevés" % (a2["SLy_1p4"]["sigma_prime"], a2["min_factor_over_spin_bound"]))
        if r["key"] == "radiative_mixed":
            r.update(value="%.6e" % e["beta_grav_at_Lambda_ae"], bound_lo=0, bound_hi=BETA_MAX, status="pass",
                     note_en="cutoff = aether EFT strong-coupling scale %.2e GeV (BPS 2011, Jacobson 2010); margin %.0fx; assumptions A10-A12" % (e["Lambda_ae"], e["margin"]),
                     note_hu="levágás = az éter-EFT erős csatolási skálája, %.2e GeV (BPS 2011, Jacobson 2010); tartalék %.0f-szoros; A10-A12 feltevések" % (e["Lambda_ae"], e["margin"]))
        if r["key"] in ("a1hat", "a1hat_j1909"):
            sysn = "J1738+0333" if r["key"] == "a1hat" else "J1909-3744"
            rr = [x for x in N["alpha1hat_rows"] if x["system"] == sysn and x["eos"] == "SLy"][0]
            r.update(value="%.6e" % rr["total_ae_sigma"], status="pass" if all(x["passes"] for x in N["alpha1hat_rows"] if x["system"] == sysn) else "fail",
                     note_en="recomputed with sigma and sigma' from this work (%d of %d EOS pass)" % (sum(x["passes"] for x in N["alpha1hat_rows"] if x["system"] == sysn), sum(1 for x in N["alpha1hat_rows"] if x["system"] == sysn)),
                     note_hu="újraszámolva az e munkában számolt sigma és sigma' értékekkel (%d EOS-ból %d átmegy)" % (sum(1 for x in N["alpha1hat_rows"] if x["system"] == sysn), sum(x["passes"] for x in N["alpha1hat_rows"] if x["system"] == sysn)))
        if r["status"] == "prediction":
            r.update(status="open", note_en=r["note_en"] + "; open until the BepiColombo/MORE result is published (prediction 3.74 sigma)",
                     note_hu=r["note_hu"] + "; nyitott, amíg a BepiColombo/MORE eredmény meg nem jelenik (jóslat 3,74 szigma)")
        if r["status"] == "constrained":
            r.update(status="parameter", note_en=r["note_en"] + "; optional coupling, bounded from above (value = allowed maximum)",
                     note_hu=r["note_hu"] + "; opcionális csatolás, felülről korlátozva (érték = megengedett maximum)")
        out.append(r)
    sr = N["alpha2hat_spin_route"]
    out.append(dict(key="a2hat_spin", test_en="alpha2-hat solitary pulsars, spin-precession route (aether part, F(x, C) of Foutch 2026)",
                    test_hu="alpha2-kalap magányos pulzárok, spinprecessziós út (éter-rész, Foutch 2026 F(x, C) táblázata)",
                    value="%.6e" % sr["alpha2hat_spin_range"][1], bound_lo=-A2HAT_SPIN, bound_hi=A2HAT_SPIN, status=sr["status"],
                    note_en="eta F with eta = c14 = %.1e, F = %.3f..%.3f; exceeds the bound by %.0f-%.0fx; external unreviewed table, khronometric/n = 1 polytrope, TAL part not included" % (sr["eta"], FOUTCH_F[0], FOUTCH_F[1], sr["factor_over_bound"][0], sr["factor_over_bound"][1]),
                    note_hu="eta F, eta = c14 = %.1e, F = %.3f..%.3f; %.0f-%.0f-szorosan meghaladja a korlátot; külső, nem lektorált táblázat, khronometrikus/n = 1 politróp, a TAL-rész nincs benne" % (sr["eta"], FOUTCH_F[0], FOUTCH_F[1], sr["factor_over_bound"][0], sr["factor_over_bound"][1])))
    rp = os.path.join(HERE, "region_scan.json")
    if os.path.exists(rp):
        RG = json.load(open(rp))
        out.append(dict(key="a2hat_region", test_en="alpha2-hat passing region over (c14, c14/c2, c1), solitary-pulsar bound",
                        test_hu="alpha2-kalap megfelelő tartomány (c14, c14/c2, c1) felett, magányos pulzár korlát",
                        value="%.6e" % RG["c14_max_route1_aether_only_linear"], bound_lo="nan", bound_hi="nan", status="fail",
                        note_en="aether part passes only for c14 <= %.2e (Route 1) or c14 < %.2e (Route 2, line L); with the benchmark x no computed point passes (smallest %.2e) and for c14 <= 1e-7 the coupled problem has no resolved solution; x <= %.1e would be needed" % (RG["c14_max_route1_aether_only_linear"], RG["route2_eta_max_line_L"], RG["min_worst_alpha2hat_cpl_resolved"], N["alpha2hat_tuning"]["x_max_TAL_increment"]),
                        note_hu="az éter-rész csak c14 <= %.2e (1. út) vagy c14 < %.2e (2. út, L egyenes) esetén felel meg; a benchmark x-szel egyetlen számolt pont sem felel meg (legkisebb %.2e), c14 <= 1e-7 esetén a csatolt feladatnak nincs feloldott megoldása; x <= %.1e kellene" % (RG["c14_max_route1_aether_only_linear"], RG["route2_eta_max_line_L"], RG["min_worst_alpha2hat_cpl_resolved"], N["alpha2hat_tuning"]["x_max_TAL_increment"])))
    GD = os.path.join(HERE, "gaps_2026-12-14")
    if os.path.exists(os.path.join(GD, "bench_compare.json")):
        BC = json.load(open(os.path.join(GD, "bench_compare.json"))); R2 = json.load(open(os.path.join(GD, "route2_tal_results.json")))
        CP = []
        for f in sorted(os.listdir(GD)):
            if f.startswith("cpl_c2_") and f.endswith(".json"):
                CP += json.load(open(os.path.join(GD, f)))
        cmin = min(c["worst_a2hat_cpl"] for c in CP if all(c[k] == 0 for k in c if k.startswith("morse_cpl_")))
        Nw = BC["new"]; amax = lambda rg: max(rg, key=abs)
        for r in out:
            if r["key"] == "a2hat_region":
                r.update(note_en="aether part passes for c14 <= %.2e (Route 1) and c14 < %.2e (Route 2, line L); the unresolved coupled points have a negative dipole mode (Hessian inertia and Jacobi agree); with the benchmark x no linearly stable point passes Route 1 (smallest worst case %.2e)" % (RG["c14_max_route1_aether_only_linear"], N["alpha2hat_spin_route"]["eta_max_line_L"], cmin),
                         note_hu="az éter-rész c14 <= %.2e (1. út) és c14 < %.2e (2. út, L egyenes) esetén felel meg; a fel nem oldott csatolt pontoknak negatív dipólmódusa van (Hesse-tehetetlenség és Jacobi egyezik); a benchmark x-szel egyetlen lineárisan stabil pont sem felel meg az 1. úton (legrosszabb eset minimuma %.2e)" % (RG["c14_max_route1_aether_only_linear"], N["alpha2hat_spin_route"]["eta_max_line_L"], cmin))
        out.append(dict(key="dipole_stability", test_en="coupled dipole aether mode, linear stability at c123 = 4e-6 (min k_T* over 5 stars)",
                        test_hu="csatolt dipól éter-módus, lineáris stabilitás c123 = 4e-6 mellett (k_T* minimuma 5 csillagon)",
                        value="%.6e" % Nw["kTstar_min_5stars"], bound_lo=1, bound_hi="nan", status="pass" if Nw["kTstar_min_5stars"] > 1 else "fail",
                        note_en="Hessian inertia (Ritz FEM) and Jacobi conjugate points; critical c123 at most %.2e (SLy 2.0)" % BC["bounds"]["c123_crit_SLy2"],
                        note_hu="Hesse-tehetetlenség (Ritz-FEM) és Jacobi-konjugált pontok; a kritikus c123 legfeljebb %.2e (SLy 2,0)" % BC["bounds"]["c123_crit_SLy2"]))
        out.append(dict(key="a2hat_spin_aether_new", test_en="alpha2-hat Route 1, aether only, proposed aether benchmark (c14 = 5e-10)",
                        test_hu="alpha2-kalap 1. út, csak éter, javasolt éter-benchmark (c14 = 5e-10)",
                        value="%.6e" % amax(Nw["route1_ae_range"]), bound_lo=-A2HAT_SPIN, bound_hi=A2HAT_SPIN, status="pass" if max(map(abs, Nw["route1_ae_range"])) < A2HAT_SPIN else "fail",
                        note_en="five stars; margin %.2f" % (A2HAT_SPIN / max(map(abs, Nw["route1_ae_range"]))), note_hu="öt csillag; tartalék %.2f" % (A2HAT_SPIN / max(map(abs, Nw["route1_ae_range"])))))
        out.append(dict(key="a2hat_route1_cpl_new", test_en="alpha2-hat Route 1 with TAL at benchmark x, proposed aether benchmark",
                        test_hu="alpha2-kalap 1. út TAL-lal (benchmark x), javasolt éter-benchmark",
                        value="%.6e" % amax(Nw["route1_cpl_range"]), bound_lo=-A2HAT_SPIN, bound_hi=A2HAT_SPIN, status="pass" if max(map(abs, Nw["route1_cpl_range"])) < A2HAT_SPIN else "fail",
                        note_en="%.0f-%.0fx the bound; five stars, linearly stable" % (min(map(abs, Nw["route1_cpl_range"])) / A2HAT_SPIN, max(map(abs, Nw["route1_cpl_range"])) / A2HAT_SPIN),
                        note_hu="a korlát %.0f-%.0f-szorosa; öt csillag, lineárisan stabil" % (min(map(abs, Nw["route1_cpl_range"])) / A2HAT_SPIN, max(map(abs, Nw["route1_cpl_range"])) / A2HAT_SPIN)))
        out.append(dict(key="a2hat_spin_route2_aether_new", test_en="alpha2-hat spin precession, Route 2 aether part (Foutch F), proposed aether benchmark",
                        test_hu="alpha2-kalap spinprecesszió, 2. út éter-rész (Foutch F), javasolt éter-benchmark",
                        value="%.6e" % Nw["route2_aether_alpha2hat_max"], bound_lo=-A2HAT_SPIN, bound_hi=A2HAT_SPIN, status="pass" if Nw["route2_aether_alpha2hat_max"] < A2HAT_SPIN else "fail",
                        note_en="eta = 5e-10, %.3fx the bound; external khronometric table (no c1 sector)" % Nw["route2_aether_over_bound"],
                        note_hu="eta = 5e-10, a korlát %.3f-szorosa; külső khronometrikus táblázat (nincs c1-szektor)" % Nw["route2_aether_over_bound"]))
        rk = R2["summary"]["range_alpha2hat_kin"]["new"]
        out.append(dict(key="a2hat_spin_route2_TAL", test_en="alpha2-hat spin precession, Route 2 TAL part (first order in phi)",
                        test_hu="alpha2-kalap spinprecesszió, 2. út TAL-rész (phi-ben elsőrend)",
                        value="%.6e" % amax(rk), bound_lo=-A2HAT_SPIN, bound_hi=A2HAT_SPIN, status="open",
                        note_en="kinematic term %.2e..%.2e (proposed benchmark, 6 EOS x 4 masses); l=2 deformation and aether-response terms of the same order not computed" % (rk[0], rk[1]),
                        note_hu="kinematikai tag %.2e..%.2e (javasolt benchmark, 6 EOS x 4 tömeg); az azonos rendű l=2 deformációs és éter-válasz tagok nincsenek kiszámolva" % (rk[0], rk[1])))
    o = a2["SLy_1p4"]
    out.append(dict(key="a2hat_orbital", test_en="alpha2-hat (orbital, Gupta A.14) vs binary-pulsar bound", test_hu="alpha2-kalap (pálya, Gupta A.14) a kettőspulzár-korláttal",
                    value="%.6e" % o["alpha2hat"], bound_lo=-A2HAT_ORB, bound_hi=A2HAT_ORB, status=a2["status_orbital"],
                    note_en="Shao & Wex 2012: |alpha2-hat| < 1.8e-4 (95 %)", note_hu="Shao & Wex 2012: |alpha2-kalap| < 1,8e-4 (95 %)"))
    out.append(dict(key="sigma_prime_ns", test_en="NS second-order aether sensitivity sigma' (SLy 1.4, coupled)", test_hu="NS másodrendű éter-érzékenység sigma' (SLy 1,4, csatolt)",
                    value="%.6e" % o["sigma_prime"], bound_lo="nan", bound_hi="nan", status="parameter",
                    note_en="derived quantity (this work), three methods agree", note_hu="származtatott mennyiség (ez a munka), három módszer egyezik"))
    return out

def write_outputs(N, outdir=HERE):
    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items()}
        if isinstance(o, list):
            return [clean(v) for v in o]
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        return o
    json.dump(clean(N), open(os.path.join(outdir, "sigma_prime_results.json"), "w", encoding="utf-8"), indent=1, sort_keys=True)
    def wcsv(name, rows):
        with open(os.path.join(outdir, name), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader()
            for r in rows:
                w.writerow({k: (("%.10g" % v) if isinstance(v, float) else v) for k, v in r.items()})
    wcsv("sigma_prime_table.csv", N["rows"]); wcsv("convergence.csv", N["convergence"]); wcsv("eft_cutoff_scan.csv", N["eft_scan"])
    wcsv("test_table_updated.csv", updated_tests(N))

LBL = {"EN": dict(f1t="Second-order aether sensitivity of neutron stars (TAL benchmark)", f1x="compactness C = GM/(Rc^2)", f1y="|sigma'|",
                  f1y2="sigma", coupled="aether + TAL", aeonly="aether only", bound="|sigma'| needed for alpha2-hat < 1.6e-9", wf="weak-field formula (this work)",
                  f2t="Validation: Tolman VII, small compactness (FD method)", f2x="compactness C", f2ya="(sigma/C - a)/C", f2yb="sigma'/C",
                  gupta="Gupta et al. 2021 Eq. (80), C^2 coefficient", fit="fit b + cC + dC^2", anal="analytic weak-field limit (this work)",
                  f3t="Independent methods and convergence (SLy, 1.4 Msun)", f3y="relative deviation of sigma' from the reference", f3x="case",
                  f4t="Graviton-loop beta with the Einstein-aether EFT cutoff", f4x="c14", f4y="beta (hard cutoff at Lambda_ae)", f4b="MICROSCOPE bound on beta",
                  f4m="benchmark c14 = 4e-6", f4o="observational limit c14 < 2.5e-5", f4l="c1/c14 = ",
                  f5t="alpha2-hat (Gupta A.14, m2 -> infinity) with all aether couplings scaled by k", f5x="k (c_i -> k c_i, benchmark k = 1)",
                  f5y="largest |alpha2-hat| over 6 EOS x 7 masses", f5a="aether + TAL (x = benchmark)", f5b="aether only (x = 0)",
                  f5c="solitary-pulsar bound 1.6e-9", f5d="benchmark", f5e="range of the per-star cancellation points"),
       "HU": dict(f1t="Neutroncsillagok másodrendű éter-érzékenysége (TAL benchmark)", f1x="kompaktság C = GM/(Rc^2)", f1y="|sigma'|",
                  f1y2="sigma", coupled="éter + TAL", aeonly="csak éter", bound="alpha2-kalap < 1,6e-9 esetén szükséges |sigma'|", wf="gyenge-tér képlet (ez a munka)",
                  f2t="Ellenőrzés: Tolman VII, kis kompaktság (FD módszer)", f2x="kompaktság C", f2ya="(sigma/C - a)/C", f2yb="sigma'/C",
                  gupta="Gupta és mtsai. 2021, (80) egyenlet, C^2-es együttható", fit="illesztés b + cC + dC^2", anal="analitikus gyenge-tér határ (ez a munka)",
                  f3t="Független módszerek és konvergencia (SLy, 1,4 Napnyi tömeg)", f3y="sigma' relatív eltérése a referenciától", f3x="eset",
                  f4t="Graviton-hurok beta az Einstein-éter EFT levágásával", f4x="c14", f4y="beta (éles levágás Lambda_ae-nél)", f4b="a MICROSCOPE korlát betára",
                  f4m="benchmark c14 = 4e-6", f4o="megfigyelési korlát c14 < 2,5e-5", f4l="c1/c14 = ",
                  f5t="alpha2-kalap (Gupta A.14, m2 -> végtelen), minden éter-csatolás k-szorosra skálázva", f5x="k (c_i -> k c_i, benchmark k = 1)",
                  f5y="legnagyobb |alpha2-kalap| 6 EOS x 7 tömeg felett", f5a="éter + TAL (x = benchmark)", f5b="csak éter (x = 0)",
                  f5c="magányos pulzár korlát 1,6e-9", f5d="benchmark", f5e="a csillagonkénti kioltási pontok tartománya")}

def figures(N, outdir=HERE):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    meta = {"Author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)", "Copyright": "CC BY-NC 4.0 International"}
    cols = dict(SLy="C0", APR4="C1", T1="C2", T2="C3", MPA1="C4", H4="C5")
    for lang, T in LBL.items():
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
        for e in EOS:
            rr = sorted([r for r in N["rows"] if r["eos"] == e], key=lambda r: r["C"])
            if not rr:
                continue
            C = [r["C"] for r in rr]
            ax[0].semilogy(C, [abs(r["sigma_prime_cpl"]) for r in rr], "-o", color=cols[e], ms=3, label=e + " (" + T["coupled"] + ")")
            ax[0].semilogy(C, [abs(r["sigma_prime_ae"]) for r in rr], "--", color=cols[e], lw=1)
            ax[1].plot(C, [r["sigma_cpl"] for r in rr], "-o", color=cols[e], ms=3, label=e)
            ax[1].plot(C, [r["sigma_ae"] for r in rr], "--", color=cols[e], lw=1)
        ax[0].axhline(N["alpha2hat"]["sigma_prime_tolerance"], color="k", ls=":", label=T["bound"])
        ax[0].set_xlabel(T["f1x"]); ax[0].set_ylabel(T["f1y"]); ax[0].legend(fontsize=6.5); ax[0].set_title(T["f1t"], fontsize=9)
        ax[1].set_xlabel(T["f1x"]); ax[1].set_ylabel(T["f1y2"]); ax[1].set_title("- " + T["coupled"] + ",  -- " + T["aeonly"], fontsize=9)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig1_sigma_prime_%s.png" % lang), dpi=150, metadata=meta); plt.close(fig)
        # fig2 validation
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.4)); V = N["validation"]
        for i, (k, o) in enumerate(V.items()):
            if not isinstance(o, dict):
                continue
            C = np.array(o["Cs"]); ax[0].plot(C, o["b_points"], "o", color="C%d" % i, label=k)
            cc = np.linspace(0, C.max(), 50); ax[0].plot(cc, o["b_fit"] + o["c_fit"] * cc, "-", color="C%d" % i, lw=1)
            ax[0].plot([0], [o["b_gupta"]], "*", color="C%d" % i, ms=12)
        ax[0].set_xlabel(T["f2x"]); ax[0].set_ylabel(T["f2ya"]); ax[0].set_title(T["f2t"] + "\n* = " + T["gupta"], fontsize=8.5); ax[0].legend(fontsize=7)
        for i, k in enumerate(VSETS):
            p = os.path.join(HERE, "validation_%s.json" % k)
            if os.path.exists(p):
                rows = [d for d in json.load(open(p)) if "C" in d]
                C = np.array([d["C"] for d in rows]); ax[1].plot(C, [d["sigp"] / d["C"] for d in rows], "o", color="C%d" % i, label=k)
                ax[1].plot([0], [sigma_wf(VSETS[k], -5 / 7)[1]], "*", color="C%d" % i, ms=12)
        ax[1].set_xlabel(T["f2x"]); ax[1].set_ylabel(T["f2yb"]); ax[1].set_title("* = " + T["anal"], fontsize=8.5); ax[1].legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig2_validation_%s.png" % lang), dpi=150, metadata=meta); plt.close(fig)
        # fig3 methods/convergence
        fig, ax = plt.subplots(figsize=(10, 4.6)); cv = N["convergence"]
        y = [max(abs(c["rel_dev_sigma_prime"]), 1e-12) for c in cv]
        ax.barh(range(len(cv)), y, color="C0"); ax.set_yticks(range(len(cv))); ax.set_yticklabels([c["case"] for c in cv], fontsize=7)
        ax.set_xscale("log"); ax.set_xlabel(T["f3y"]); ax.set_title(T["f3t"], fontsize=9)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig3_methods_%s.png" % lang), dpi=150, metadata=meta); plt.close(fig)
        # fig4 eft
        fig, ax = plt.subplots(figsize=(7.5, 4.6)); sc = N["eft_scan"]
        for i, rt in enumerate((1.0, 3.0, 10.0)):
            ss = [x for x in sc if abs(x["c1_over_c14"] - max(1.0, 0.5 * rt)) < 1e-9]
            ax.loglog([x["c14"] for x in ss], [x["beta"] for x in ss], "-", color="C%d" % i, label=T["f4l"] + "%.1f" % max(1.0, 0.5 * rt))
        ax.axhline(BETA_MAX, color="k", ls=":", label=T["f4b"]); ax.axvline(AE["c14"], color="C3", ls="--", label=T["f4m"]); ax.axvline(C14_MAX, color="grey", ls="-.", label=T["f4o"])
        ax.set_xlabel(T["f4x"]); ax.set_ylabel(T["f4y"]); ax.set_title(T["f4t"], fontsize=9); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig4_eft_cutoff_%s.png" % lang), dpi=150, metadata=meta); plt.close(fig)
        # fig5 alpha2-hat under rescaled couplings
        tu = N["alpha2hat_tuning"]; fig, ax = plt.subplots(figsize=(7.5, 4.6))
        ax.loglog(tu["curve_k"], tu["curve_worst_with_TAL"], "-", color="C0", label=T["f5a"])
        ax.loglog(tu["curve_k"], tu["curve_worst_aether_only"], "--", color="C1", label=T["f5b"])
        ax.axhline(A2HAT_SPIN, color="k", ls=":", label=T["f5c"]); ax.axvline(1.0, color="C3", ls="-.", lw=1, label=T["f5d"])
        ax.axvspan(tu["k_star_range"][0], tu["k_star_range"][1], color="grey", alpha=0.25, label=T["f5e"])
        ax.set_xlabel(T["f5x"]); ax.set_ylabel(T["f5y"]); ax.set_title(T["f5t"], fontsize=9); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(outdir, "fig5_alpha2hat_scaling_%s.png" % lang), dpi=150, metadata=meta); plt.close(fig)

# ------------------------------------------------------------------------------------------------ check / unit tests
def compare(a, b, tol, path="", bad=None):
    bad = [] if bad is None else bad
    if isinstance(a, dict):
        for k in a:
            if k in ("meta",):
                continue
            if k not in b:
                bad.append(path + "/" + k + " missing"); continue
            compare(a[k], b[k], tol, path + "/" + k, bad)
    elif isinstance(a, list):
        if len(a) != len(b):
            bad.append(path + " length")
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, tol, path + "[%d]" % i, bad)
    elif isinstance(a, float) and isinstance(b, (float, int)):
        if not (math.isnan(a) and math.isnan(b)) and abs(a - b) > tol * max(abs(a), abs(b), 1e-300):
            bad.append("%s: %r vs %r" % (path, a, b))
    elif a != b and not isinstance(a, float):
        bad.append("%s: %r vs %r" % (path, a, b))
    return bad

def unit_tests():
    n = [0]
    def t(c, msg):
        if not c:
            raise AssertionError("unit test failed: " + msg)
        n[0] += 1; log("ok", msg)
    s = sym(); t(len(s["ck"]) >= 18, "18 core sympy assertions")
    L = s["L"]
    # flat-space limit: a star of tiny compactness has sigma, sigma' -> 0 linearly in C
    st = S.StarTolman(0.01, 0.0); cv = VSETS["V1"]
    o = S.solve_star_shoot(st, L, cv, 0.0)
    a = sigma_wf(cv, -5 / 7 * 0.01)
    t(abs(o["sigma"] / a[0] - 1) < 0.05, "Tolman VII C=0.01: sigma within 5 % of the weak-field formula")
    t(abs(o["sigma_prime"] / a[1] - 1) < 0.10, "Tolman VII C=0.01: sigma' within 10 % of the weak-field formula")
    Lx = FDm.exact_lagrangian(); fd = FDm.FD(st, Lx, cv, 0.0, N=1500, rout_fac=1e5).fit(ps=(0.1, 0.2, 0.3, 0.4))
    t(abs(fd["sigma_prime"] / o["sigma_prime"] - 1) < 1e-4, "FD method agrees with shooting (sigma') to 1e-4")
    t(abs(fd["sigma"] / o["sigma"] - 1) < 1e-4, "FD method agrees with shooting (sigma) to 1e-4")
    # uniform aether in flat space: zero energy at every boost (FD functional)
    E = FDm.FD(st, Lx, dict(c1=0, c2=0, c3=0, c4=0), 0.0, N=200).energy(np.ones(2 * 200), 0.3)
    t(abs(E) < 1e-30, "zero couplings give zero aether energy")
    sc = eft_scales(4e-6, 4e-6, 0.0, 4e-6); t(abs(sc["Lambda_p"] / (2e-3 * MPL) - 1) < 1e-12, "BPS cutoffs reduce to M_alpha when M_alpha = M_lambda")
    t(abs(beta_grav(2e-3 * MPL) - K_MIX * 4e-6 / (16 * PI ** 2)) < 1e-20, "beta(Lambda = sqrt(c14) M_Pl) = k c14 / (16 pi^2)")
    a1h, a2h, Ee, Gs = a1hat_strong(0.0, 0.0, 1.4, 1e12, -1e-5, 2e-7, 1e-6, 1e-5, 0.0, 3e-6)
    t(abs(a2h - 2e-7) < 1e-20 and abs(a1h - (-1e-5)) < 1e-12, "zero sensitivities give alpha-hat = alpha")
    _, a2s, _, _ = a1hat_strong(0.0, 0.0, 1.4, 1e12, 0.0, 0.0, 1e-6, 1e-5, 1e-16, 3e-6, sp1=1e-6)
    t(abs(a2s - 1e-6) < 1e-15, "alpha2-hat = E + G sigma'/(1+sigma) (Gupta A.14 with A = -sigma'/(1+sigma))")
    log("unit tests passed:", n[0])
    return n[0]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true"); ap.add_argument("--check-tol", type=float, default=1e-6)
    ap.add_argument("--unit-test", action="store_true"); ap.add_argument("--validate", default=None)
    ap.add_argument("--figures-only", action="store_true")
    ap.add_argument("--refresh-validation", action="store_true", help="re-read validation_V*.json into the stored results, rewrite tables and figures")
    a = ap.parse_args()
    if a.unit_test:
        unit_tests(); return
    if a.validate:
        validation_run(a.validate); return
    if a.refresh_validation:
        N = json.load(open(os.path.join(HERE, "sigma_prime_results.json"))); N["validation"] = validation_summary(); N["alpha2hat_tuning"] = a2_tuning(N["rows"]); N["alpha2hat_spin_route"] = spin_route(); write_outputs(N); figures(N); log("validation refreshed"); return
    if a.figures_only:
        N = json.load(open(os.path.join(HERE, "sigma_prime_results.json"))); figures(N); return
    if a.check:
        ref = json.load(open(os.path.join(HERE, "sigma_prime_results.json")))
        N = compute(); N = json.loads(json.dumps(N, default=float))
        bad = compare(ref, N, a.check_tol)
        if bad:
            print("CHECK FAILED (%d differences), first: %s" % (len(bad), bad[:5])); sys.exit(1)
        print("CHECK PASSED: all stored numbers reproduced within relative tolerance %g" % a.check_tol); return
    N = compute(); write_outputs(N); figures(N)
    log("done; outputs:", ", ".join(OUTS + [f + "_EN.png" for f in FIGS] + [f + "_HU.png" for f in FIGS]))

if __name__ == "__main__":
    main()
