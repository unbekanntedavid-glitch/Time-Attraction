#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""TAL H-noV open (lambda, alpha_Y) window and BepiColombo MORE interpretation protocol (2026-12-13, revision r2).

Author: David Szabolcsi (ORCID: 0009-0005-6300-074X).  Licence: CC BY-NC 4.0 International.

Model (Step A, unchanged): the TAL H-noV linear branch is the Damour-Esposito-Farese (DEF) scalar-tensor
theory with A(phi) = exp(alpha_0 phi), alpha_0 = -sqrt(alpha_Y/(4 pi)), beta_0 = 0, i.e. Jordan-Fierz-Brans-Dicke
with 2 omega_BD + 3 = 4 pi / alpha_Y.  A scalar of mass m_phi (range lambda = hbar/(m_phi c)) gives, between two
weakly self-gravitating bodies, the Einstein-frame potential
      V(r) = - G* M m / r * (1 + alpha_0^2 exp(-r/lambda)),
so the standard Yukawa strength of the inverse-square-law literature (normalised to G at r >> lambda) is
      alpha_Yuk = alpha_0^2 = alpha_Y / (4 pi)        (NOT alpha_Y/(2 pi); checked below against Step A's gamma).
Usage:   python3 tal_open_window_more.py            # writes outputs/
         python3 tal_open_window_more.py --check    # recomputes into a temporary folder and compares byte by byte
"""
import argparse, csv, filecmp, hashlib, io, json, math, os, shutil, sys, tempfile
import numpy as np
from scipy.special import k0
from scipy.integrate import quad
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "inputs")

# ------------------------------------------------------------------------------------------- 0. input integrity
INPUT_SHA256 = {
    "AHN2003_fig4__fill_polygons.csv": "9aa0c2023920eb60f059b08b17ed38f75ebc0813df145f4cf61e5441fd29fa26",
    "cassini_gamma_input.json": "c2615e6e70306a000c9b04172ea560ab58181967bc0eb985a9d07a9b5e5e664b",
    "r2_map_summary.json": "17498e35ef8759e5a55835c258075de0bba1308a86c49597591b3c3f798a3b32",
    "setup_declared.json": "6bae3790b877816a6176dedef2833ab0fdb2b7a187128188d06a973e9f091967",
    "stepA_pulsar_bounds_summary.csv": "941e5f5a6b91268d001aa14515f2a4f48a4cbb5549b0f40e186c1f8e87a288e3",
    "stepA_tal_pulsar_numbers.json": "d4b51d5df1e7169c69f531cfed5cf4bc9ea0d2aa801c6c2e1ebb651107a110c0",
    "stepB_r2_bepicolombo_prereg_r2_numbers.json": "12d321463fc6929647966ab3bce098aaf6d8095760753a6b5250d431ed890fe2",
    "subcm_envelopes.npz": "54eb95655554be451f05ba56cd2e6dde7f35d20fa2bc6347b43cef7b8f3f7630",
}

class StrictError(Exception):
    pass

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

def need(d, *path):
    for k in path:
        if not isinstance(d, dict) or k not in d:
            raise StrictError("missing key %s" % (path,))
        d = d[k]
    return d

def load_inputs():
    for n, h in INPUT_SHA256.items():
        if sha(os.path.join(INP, n)) != h:
            raise StrictError("input %s: SHA-256 mismatch" % n)
    I = {}
    I["setup"] = json.load(open(os.path.join(INP, "setup_declared.json")))
    I["cass"] = json.load(open(os.path.join(INP, "cassini_gamma_input.json")))
    I["r2map"] = json.load(open(os.path.join(INP, "r2_map_summary.json")))
    I["A"] = json.load(open(os.path.join(INP, "stepA_tal_pulsar_numbers.json")))
    I["B"] = json.load(open(os.path.join(INP, "stepB_r2_bepicolombo_prereg_r2_numbers.json")))
    I["env"] = np.load(os.path.join(INP, "subcm_envelopes.npz"))
    I["ahn"] = list(csv.DictReader(open(os.path.join(INP, "AHN2003_fig4__fill_polygons.csv"))))
    I["Acsv"] = list(csv.DictReader(open(os.path.join(INP, "stepA_pulsar_bounds_summary.csv"))))
    return I

# ------------------------------------------------------------------------------------------- 1. constants (SI)
C = 299792458.0                 # m/s (exact)
G = 6.6743e-11                  # m^3 kg^-1 s^-2 (CODATA 2018; same value as Step A / r2)
HBAR = 1.054571817e-34          # J s (exact)
E_CH = 1.602176634e-19          # C (exact)
AU = 1.495978707e11             # m (IAU 2012, exact)
R_SUN = 6.957e8                 # m (IAU 2015 Resolution B3 nominal solar radius)
DAY = 86400.0                   # s
A_MERCURY_AU = 0.387098         # Mercury mean semi-major axis [AU]
R_EARTH = 6.371e6               # m (mean radius)
D_MOON = 3.844e8                # m (mean Earth-Moon distance)
PI = math.pi

def mc2_eV(lam):
    return HBAR * C / lam / E_CH

# ------------------------------------------------------------------------------------------- 2. exact mapping
def zeta_of_aY(aY):          # zeta = alpha_0^2/(1+alpha_0^2)
    return aY / (4 * PI + aY)

def omg_of_aY(aY):           # 1 - gamma, massless limit
    return 2 * aY / (4 * PI + aY)

def aY_of_omg(x):            # inverse: alpha_Y = 4 pi x / (2 - x) = 2 pi x / (1 - x/2)
    return 4 * PI * x / (2 - x)

def aYuk_of_aY(aY):          # standard Yukawa strength
    return aY / (4 * PI)

def mapping_checks(I):
    aY, x, a0, aYuk = sp.symbols("alpha_Y x alpha_0 alpha_Yuk", positive=True)
    a0_expr = sp.sqrt(aY / (4 * sp.pi))                     # |alpha_0|
    # (i) Yukawa strength between weak bodies: alpha_Yuk = alpha_0^2
    yuk = sp.simplify(a0_expr ** 2)
    # (ii) massless gamma for a Yukawa of strength alpha_Yuk (lambda -> infinity): gamma = (1 - alpha_Yuk)/(1 + alpha_Yuk)
    omg_from_yuk = sp.simplify(1 - (1 - yuk) / (1 + yuk))
    omg_stepA = 2 * aY / (4 * sp.pi + aY)
    ok_ii = sp.simplify(omg_from_yuk - omg_stepA) == 0
    # (iii) the alternative alpha_Yuk = 2 alpha_0^2 = alpha_Y/(2 pi) would give a different gamma
    yuk_alt = 2 * a0_expr ** 2
    omg_alt = sp.simplify(1 - (1 - yuk_alt) / (1 + yuk_alt))
    ok_alt = sp.simplify(omg_alt - omg_stepA) == 0
    # (iv) inverse formula and brief form 2 pi x/(1 - x/2)
    inv = sp.solve(sp.Eq(x, omg_stepA), aY)[0]
    ok_inv = sp.simplify(inv - 4 * sp.pi * x / (2 - x)) == 0 and sp.simplify(inv - 2 * sp.pi * x / (1 - x / 2)) == 0
    # (v) omega_BD: 2 omega + 3 = 4 pi/alpha_Y  <=>  1 - gamma = 1/(omega + 2)
    om = (4 * sp.pi / aY - 3) / 2
    ok_bd = sp.simplify(1 / (om + 2) - omg_stepA) == 0
    # (vi) numeric cross-check with Step A head numbers (Step B r2 copy)
    caps = need(I["B"], "caps_6pulsar")
    dev = 0.0
    for k, v in caps.items():
        dev = max(dev, abs(omg_of_aY(v["alphaY"]) / v["one_minus_gamma"] - 1), abs(aY_of_omg(v["one_minus_gamma"]) / v["alphaY"] - 1),
                  abs(aYuk_of_aY(v["alphaY"]) / v["alpha0_sq"] - 1))
    # Step A source formula strings (docstring of the Step A script, recorded in numbers json mapping of Step B)
    mp = need(I["B"], "mapping")
    ok_strings = (mp["alpha0"] == "-sqrt(alpha_Y/(4 pi))" and mp["beta0"] == 0.0 and mp["alphaY_from_b"] == "4 pi b/(2 - b)")
    res = dict(alpha_Yuk_equals_alpha0_sq=str(yuk), gamma_from_alphaYuk_matches_stepA=bool(ok_ii),
               alternative_alphaYuk_2alpha0sq_matches_stepA=bool(ok_alt), inverse_formula_ok=bool(ok_inv),
               omegaBD_relation_ok=bool(ok_bd), max_rel_dev_stepA_caps=dev, stepB_mapping_strings_ok=bool(ok_strings),
               alpha_Yuk_over_alpha_Y=1 / (4 * PI),
               note=("alpha_Yuk = alpha_0^2 = alpha_Y/(4 pi). For alpha_Yuk = alpha_Y/(2 pi) the massless limit would give "
                     "1-gamma = 2 alpha_Y/(2 pi + alpha_Y), twice the Step A value: rejected."))
    if not (ok_ii and ok_inv and ok_bd and ok_strings and not ok_alt and dev < 1e-9):
        raise StrictError("mapping check failed: %s" % res)
    # the near-1 Cassini convention used by the prior map (r2 / h_nov): alpha_Y = 4 pi alpha_lim -> same factor
    return res

# ------------------------------------------------------------------------------------------- 3. published bounds
def build_bounds(I):
    s = need(I["setup"], "bounds")
    key = need(s, "subcm_envelope_key")
    logL = np.asarray(I["env"]["log10_lambda"], float); a_env = np.asarray(I["env"][key], float)
    ok = np.isfinite(a_env)
    sub_lo = float(10 ** logL[ok][0]); sub_hi = float(min(10 ** logL[ok][-1], need(s, "subcm_range_m")[1]))
    le, la = logL[ok], np.log10(a_env[ok])

    def alim_subcm(lam):
        if not (sub_lo <= lam <= sub_hi):
            return None
        return float(10 ** np.interp(math.log10(lam), le, la))
    polys = {}
    for row in I["ahn"]:
        polys.setdefault(int(row["polygon"]), []).append((int(row["vertex"]), float(row["lambda_m"]), float(row["alpha"])))
    edges = []
    for k in sorted(polys):
        v = sorted(polys[k]); X = np.log10([q[1] for q in v]); Y = np.log10([q[2] for q in v])
        edges.append((X, Y, np.roll(X, -1), np.roll(Y, -1)))
    ahn_min = float(need(s, "ahn_fig4_min_lambda_m")); ahn_max = max(q[1] for v in polys.values() for q in v)

    def alim_ahn4(lam):
        if lam < ahn_min or lam > ahn_max:
            return None
        xx = math.log10(lam); best = math.inf
        for X, Y, X2, Y2 in edges:
            for a, b, c_, d in zip(X, Y, X2, Y2):
                if (a - xx) * (c_ - xx) <= 0 and a != c_:
                    best = min(best, b + (d - b) * (xx - a) / (c_ - a))
        return float(10 ** best) if math.isfinite(best) else None
    cv = float(need(I["cass"], "value")); cs = float(need(I["cass"], "sigma"))
    b2 = abs(cv - 2 * cs)                      # 1-gamma <= 2.5e-5 (2 sigma lower edge of gamma)
    return dict(alim_subcm=alim_subcm, alim_ahn4=alim_ahn4, sub_lo=sub_lo, sub_hi=sub_hi, ahn_min=ahn_min, ahn_max=ahn_max,
                cass_b=b2, cass_value=cv, cass_sigma=cs, subcm_source=need(s, "subcm_source"), ahn_source=need(s, "ahn_fig4_source"))

def E_cal(lam, r_cal):
    return math.exp(-r_cal / lam) if lam > 0 else 0.0

def aY_ppn_bound(b, lam, r_cal):
    """1 - gamma_fit = 2 alpha_Yuk E/(1 + alpha_Yuk E) <= b, E = exp(-r_cal/lambda)  ->  alpha_Y <= 4 pi b/((2-b) E)."""
    e = E_cal(lam, r_cal)
    if e < 1e-300:
        return None
    v = 4 * PI * b / (2 - b) / e
    return v if v <= AY_PPN_MAX else None

# ------------------------------------------------------------------------------------------- 4. pulsars with finite range
def pulsar_setup(I):
    systems = need(I["A"], "range_validity", "systems")
    P = {p["id"]: p for p in need(I["A"], "pulsars")}
    out = []
    for s in systems:
        d = dict(system=s["system"], test=s["test"], P_b_days=s["P_b_days"], a_m=s["a_m"])
        if s["test"].startswith("dipole"):
            d["kind"] = "dipole"; d["lambda_dip_m"] = C * s["P_b_days"] * DAY / (2 * PI)
            if not math.isclose(d["lambda_dip_m"], s["lambda_rad_m"], rel_tol=1e-12):
                raise StrictError("lambda_dip mismatch with Step A for %s" % s["system"])
        else:
            d["kind"] = "static"; d["lambda_dip_m"] = None
            d["lambda_dip_outer_m"] = C * s["P_b_days"] * DAY / (2 * PI)
            pj = P["J0337+1715"]
            Mi = (pj["m_p"] + pj["m_i"]) * 1.98847e30
            Pi = pj["P_I"] * DAY
            d["a_inner_m"] = (G * Mi * Pi ** 2 / (4 * PI * PI)) ** (1 / 3)
            d["P_inner_days"] = pj["P_I"]
            d["lambda_dip_inner_m"] = C * Pi / (2 * PI)
            d["lambda_half_m"] = s["lambda_off_m"]
        out.append(d)
    return out

def F_supp(d, lam):
    if d["kind"] == "dipole":
        r = d["lambda_dip_m"] / lam
        return (1 - r * r) ** 1.5 if r < 1 else 0.0
    q = d["a_m"] / lam
    return (1 + q) * math.exp(-q) if q < 700 else 0.0

def rule_bound(zhat, sig, rule):
    if rule == "R271":
        return zhat + math.sqrt(2.71) * sig if zhat >= 0 else zhat + math.sqrt(zhat * zhat + 2.71 * sig * sig)
    if rule == "C384":
        return max(zhat, 0.0) + math.sqrt(3.84) * sig
    raise StrictError(rule)

AY_LINEAR_MAX = 4 * math.pi * 0.01 ** 2   # Step A linearity check: alpha_0 = 1e-4 .. 1e-2  ->  alpha_Y <= 1.2566e-3
AY_PPN_MAX = 4 * math.pi                  # PPN-type bounds are reported only while they constrain alpha_Yuk <= 1
EOS = ["SLy", "APR4", "T1", "T2", "MPA1", "H4"]
PULSAR_VARIANTS = {"std_all": ("std", "R271", EOS), "cons_all": ("cons", "C384", EOS), "std_noH4": ("std", "R271", EOS[:-1]),
                   "cons_noH4": ("cons", "C384", EOS[:-1])}

def pulsar_tables(I):
    tab = {}
    for r in I["Acsv"]:
        tab[(r["variant"], r["system"], r["eos"])] = (float(r["zeta_hat"]), float(r["sigma_zeta"]))
    return tab

def pulsar_cap(tab, sysl, lam, variant_key):
    variant, rule, eos_list = PULSAR_VARIANTS[variant_key]
    best = None
    for n in eos_list:
        W = 0.0; WZ = 0.0
        for d in sysl:
            f = 1.0 if lam is None else F_supp(d, lam)
            if f <= 0:
                continue
            zh, sz = tab[(variant, d["system"] if d["system"] != "J0737-3039A/B" else "J0737-3039A/B", n)]
            W += f * f / sz ** 2; WZ += zh * f / sz ** 2
        if W == 0:
            return None, None
        zj = WZ / W; sj = 1 / math.sqrt(W)
        z = rule_bound(zj, sj, rule)
        if best is None or z > best[0]:
            best = (z, n)
    z, n = best
    if z >= 1:
        return None, n
    aY = 4 * PI * z / (1 - z)
    if lam is not None and aY > AY_LINEAR_MAX:
        return None, n          # outside the coupling range where Step A verified linearity in alpha_0 (alpha_0 <= 0.01)
    return aY, n

# ------------------------------------------------------------------------------------------- 5. MORE decision protocol
CAP_STD = None; CAP_CONS = None

CASE_IDS = ("1", "2", "3", "4", "5a", "5b", "5c", "6")
CASE_LABELS = {
    "1": "x <= -3 sigma: gamma > 1 at >= 3 sigma, long-range H-noV falsified",
    "2": "-3 sigma < x <= -2 sigma: indecisive negative hint (2-3 sigma), no claim",
    "3": "|x| < 2 sigma: null result, new upper bound on alpha_Y for lambda >> r_cal",
    "4": "2 sigma <= x < 3 sigma: indecisive positive hint (2-3 sigma), no claim",
    "5a": "3 sigma <= x <= x_s: positive detection, point estimate inside the standard 6-pulsar ceiling",
    "5b": "x_s < x <= x_c: positive detection, point estimate above the standard but inside the conservative 6-pulsar ceiling",
    "5c": "x_c < x < x_c + 3 sigma: positive detection, point estimate ABOVE the conservative ceiling, statistically still compatible (< 3 sigma)",
    "6": "x >= x_c + 3 sigma: excess above the conservative ceiling at >= 3 sigma, no linear finite-range window; needs a nonlinear or screened extension",
}

def more_decision(x, sig, cap_std, cap_cons):
    """Exhaustive, mutually exclusive classification of x = 1 - gamma_hat on the whole real line.
    Returns (case id, label).  Boundaries are compared directly (no z = x/sigma) so that the exact boundary
    values k*sigma, x_s, x_c, x_c + 3 sigma fall into the intended band."""
    if x <= -3 * sig:
        cid = "1"
    elif x <= -2 * sig:
        cid = "2"
    elif x < 2 * sig:
        cid = "3"
    elif x < 3 * sig:
        cid = "4"
    elif x <= cap_std:
        cid = "5a"
    elif x <= cap_cons:
        cid = "5b"
    elif x < cap_cons + 3 * sig:
        cid = "5c"
    else:
        cid = "6"
    return cid, CASE_LABELS[cid]

def partition_intervals(sig, cap_std, cap_cons):
    """The 8 bands as (id, lo, hi, lo_closed, hi_closed); lo/hi may be -inf/+inf."""
    inf = float("inf")
    return [("1", -inf, -3 * sig, False, True), ("2", -3 * sig, -2 * sig, False, True), ("3", -2 * sig, 2 * sig, False, False),
            ("4", 2 * sig, 3 * sig, True, False), ("5a", 3 * sig, cap_std, True, True), ("5b", cap_std, cap_cons, False, True),
            ("5c", cap_cons, cap_cons + 3 * sig, False, False), ("6", cap_cons + 3 * sig, inf, True, False)]

def _in(x, iv):
    _, lo, hi, lc, hc = iv
    return (x > lo or (lc and x == lo)) and (x < hi or (hc and x == hi))

def assert_partition(sig, cap_std, cap_cons):
    """Unit assertion: the 8 bands are non-empty, pairwise disjoint and cover (-inf, +inf) without gaps."""
    ivs = partition_intervals(sig, cap_std, cap_cons)
    assert [i[0] for i in ivs] == list(CASE_IDS)
    for iv in ivs:                                    # non-empty (strictly positive length)
        assert iv[1] < iv[2], ("empty band", iv, sig)
    assert ivs[0][1] == float("-inf") and ivs[-1][2] == float("inf")
    for u, v in zip(ivs, ivs[1:]):                    # contiguous, and the shared boundary belongs to exactly one band
        assert u[2] == v[1], ("gap or overlap", u, v)
        assert u[4] != v[3], ("boundary owned by 0 or 2 bands", u, v)
    # numerical cross-check with the decision function: every probe lies in exactly one band, and it is the band returned
    probes = []
    for iv in ivs:
        for t in (iv[1], iv[2]):
            if math.isfinite(t):
                probes += [t, math.nextafter(t, -math.inf), math.nextafter(t, math.inf)]
        lo = iv[1] if math.isfinite(iv[1]) else iv[2] - 10 * sig
        hi = iv[2] if math.isfinite(iv[2]) else iv[1] + 10 * sig
        probes += [lo + f * (hi - lo) for f in (0.1, 0.5, 0.9)]
    for x in probes:
        hit = [iv[0] for iv in ivs if _in(x, iv)]
        assert len(hit) == 1, ("probe not in exactly one band", x, hit, sig)
        assert more_decision(x, sig, cap_std, cap_cons)[0] == hit[0], ("decision/interval mismatch", x, hit, sig)
    return len(probes)

def null_bound(omg_hat, sig):
    u = max(omg_hat, 0.0) + 2 * sig
    return u, aY_of_omg(u)

# ------------------------------------------------------------------------------------------- 6. main computation
def g6(x):
    return "" if x is None else "%.6e" % x

def compute(outdir):
    I = load_inputs()
    os.makedirs(outdir, exist_ok=True)
    N = {"meta": dict(title="TAL H-noV open (lambda, alpha_Y) window and BepiColombo MORE interpretation protocol", date="2026-12-13", version="r2",
                      revision_note="r2 vs r1: MORE classification now an exhaustive, mutually exclusive 8-band partition of x = 1 - gamma_hat (cases 1, 2, 3, 4, 5a, 5b, 5c, 6); 2-3 sigma results are named cases 2 and 4; point estimates above the conservative ceiling are separated (5c) from those inside it (5a, 5b); r1 Case 3 -> r2 Case 6, r1 Case 4 -> r2 Case 3, r1 Case 2a/2b/2c -> r2 Case 5a/5b/5c",
                      author="David Szabolcsi (ORCID: 0009-0005-6300-074X)", licence="CC BY-NC 4.0 International",
                      builds_on=dict(stepA="tal_pulsar_sensitivity_2026-12-13 (6-pulsar sensitivity, joint 95% caps)",
                                     stepB_r2="BepiColombo pre-registration r2, DOI 10.5281/zenodo.25154786 (concept DOI 10.5281/zenodo.22983681)",
                                     prior_map="h_nov_yukawa_curves_2026-12-12 (r2 bound inputs, r4 digitized curves)"))}
    N["inputs_sha256"] = INPUT_SHA256
    N["constants_SI"] = dict(c=C, G=G, hbar=HBAR, e=E_CH, AU=AU, R_sun=R_SUN, a_Mercury_AU=A_MERCURY_AU, R_earth=R_EARTH, d_Moon=D_MOON)
    N["mapping"] = mapping_checks(I)
    BD = build_bounds(I)
    tab = pulsar_tables(I)
    sysl = pulsar_setup(I)
    caps = need(I["B"], "caps_6pulsar")
    cap_std = caps["std_R271_all"]["one_minus_gamma"]; cap_cons = caps["cons_C384_all"]["one_minus_gamma"]

    # --- verification: pulsar joint at lambda -> infinity reproduces Step A
    ver = {}
    dev = 0.0
    for vk, (variant, rule, eos_list) in PULSAR_VARIANTS.items():
        aY, n = pulsar_cap(tab, sysl, None, vk)
        ref = {"std_all": "std_R271_all", "cons_all": "cons_C384_all", "std_noH4": "std_R271_noH4", "cons_noH4": "cons_C384_noH4"}[vk]
        dev = max(dev, abs(aY / caps[ref]["alphaY"] - 1))
        if n != caps[ref]["eos"]:
            raise StrictError("EOS mismatch %s" % vk)
    ver["pulsar_joint_reproduces_stepA"] = dict(max_rel_dev=dev, tolerance=1e-8, ok=dev < 1e-8)
    jrows = [r for r in I["Acsv"] if r["system"] == "JOINT(6)"]
    dj = 0.0
    for r in jrows:
        variant, n = r["variant"], r["eos"]
        W = WZ = 0.0
        for d in sysl:
            zh, sz = tab[(variant, d["system"], n)]
            W += 1 / sz ** 2; WZ += zh / sz ** 2
        dj = max(dj, abs((WZ / W) / float(r["zeta_hat"]) - 1), abs((1 / math.sqrt(W)) / float(r["sigma_zeta"]) - 1))
    ver["pulsar_joint_rows_csv"] = dict(max_rel_dev=dj, tolerance=1e-8, ok=dj < 1e-8)
    # --- verification: subcm and AHN4 reproduce the r2 per-bound values
    dsub = dahn = 0.0; ns = na = 0
    for cv in need(I["r2map"], "alphaY_max_curve"):
        lam = cv["lambda_m"]; pb = cv.get("alphaY_max_per_bound") or {}
        if "subcm" in pb:
            a = BD["alim_subcm"](lam); dsub = max(dsub, abs(4 * PI * a / pb["subcm"] - 1)); ns += 1
        if "ahn4" in pb and lam <= BD["ahn_max"]:
            a = BD["alim_ahn4"](lam); dahn = max(dahn, abs(4 * PI * a / pb["ahn4"] - 1)); na += 1
    ver["r2_per_bound_reproduced"] = dict(subcm=dict(n=ns, max_rel_dev=dsub), ahn4=dict(n=na, max_rel_dev=dahn), tolerance=1e-12,
                                          ok=(dsub < 1e-12 and dahn < 1e-12 and ns > 0 and na > 0))
    # --- verification: alpha_Yuk = 1 crossing vs Lee et al. 2020 (38.6 um quoted)
    lo, hi = math.log10(2e-5), math.log10(1e-4)
    f = lambda u: math.log10(BD["alim_subcm"](10 ** u))
    if f(lo) * f(hi) > 0:
        raise StrictError("no alpha=1 crossing in 20-100 um")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    lam1 = 10 ** (0.5 * (lo + hi))
    ver["alphaYuk_1_crossing_um"] = dict(value_um=lam1 * 1e6, Lee2020_quoted_um=38.6, rel_diff=lam1 * 1e6 / 38.6 - 1,
                                        note="combined envelope (AHN 2003 Fig. 5 + Lee 2020 Fig. 5, vector-digitized); digitization agreement check",
                                        ok=abs(lam1 * 1e6 / 38.6 - 1) < 0.05)
    # --- verification: MORE null numbers equal Step B r2
    dn = 0.0
    for r in need(I["B"], "null_limits"):
        u, a = null_bound(0.0, r["sigma_gamma"])
        dn = max(dn, abs(a / r["null_alphaY_upper_exact"] - 1))
    ver["more_null_reproduces_stepB"] = dict(max_rel_dev=dn, tolerance=1e-12, ok=dn < 1e-12)
    ver["cassini_cap_reproduces_stepB"] = dict(value=aY_ppn_bound(BD["cass_b"], 1e300, AU), stepB=need(I["B"], "cassini", "alphaY_cap"),
                                              ok=math.isclose(aY_ppn_bound(BD["cass_b"], 1e300, AU), need(I["B"], "cassini", "alphaY_cap"), rel_tol=1e-12))

    # --- light-path check: the scalar parts of h00 and h_ij cancel on the ray (conformal invariance of null rays)
    #     integral of exp(-r/lambda)/r along a straight infinite ray = 2 K0(b/lambda)
    lp = []
    for bR in (1.6, 2.0, 10.0):
        for lam in (1e8, 1e9, 1e10, 1e11, 1e12, 1e14):
            b = bR * R_SUN; xb = b / lam
            # numeric integral check of the K0 identity: substitute s = b sinh(t) (r = b cosh t, ds/r = dt)
            #   int_{-inf}^{inf} exp(-r/lambda)/r ds = int_{-inf}^{inf} exp(-(b/lambda) cosh t) dt
            num = 2 * quad(lambda t: math.exp(-xb * math.cosh(t)), 0.0, math.acosh(max(1.0, 745.0 / xb)) if xb < 745 else 1.0,
                           limit=500, epsabs=0.0, epsrel=1e-12)[0]
            piece = 2 * float(k0(xb))
            lp.append(dict(b_Rsun=bR, lambda_m=lam, b_over_lambda=xb, two_K0=piece, numeric=float(num),
                           h00_scalar_piece="+alpha_Yuk*2K0", hij_scalar_piece="-alpha_Yuk*2K0", net=0.0))
    kdev = max(abs(q["numeric"] / q["two_K0"] - 1) for q in lp if q["two_K0"] > 1e-250)
    ver["K0_identity_numeric"] = dict(max_rel_dev=kdev, tolerance=1e-9, ok=kdev < 1e-9)
    N["light_path_K0"] = lp

    # --- lambda grid
    LAM = 10 ** np.linspace(-6, 22, 561)
    rows = []
    for lam in LAM:
        lam = float(lam)
        a_s = BD["alim_subcm"](lam); a_a = BD["alim_ahn4"](lam)
        b_sub = None if a_s is None else 4 * PI * a_s
        b_ahn = None if a_a is None else 4 * PI * a_a
        b_c1 = aY_ppn_bound(BD["cass_b"], lam, AU)
        b_c0 = aY_ppn_bound(BD["cass_b"], lam, A_MERCURY_AU * AU)
        pc = {k: pulsar_cap(tab, sysl, lam, k)[0] for k in PULSAR_VARIANTS}
        def ceil(dct):
            dd = {k: v for k, v in dct.items() if v is not None}
            if not dd:
                return None, "none"
            k = min(dd, key=dd.get)
            return dd[k], k
        base = {"subcm": b_sub, "ahn4": b_ahn}
        prim, bind = ceil(dict(base, cassini=b_c1, pulsar=pc["std_all"]))
        cons, bcons = ceil(dict(base, cassini=b_c1, pulsar=pc["cons_all"]))
        noh4, bnoh4 = ceil(dict(base, cassini=b_c1, pulsar=pc["std_noH4"]))
        r0387, b0387 = ceil(dict(base, cassini=b_c0, pulsar=pc["std_all"]))
        nonppn_cons, bnp = ceil(dict(base, pulsar=pc["cons_all"]))
        mn = {}
        for sg in (1.0e-6, 1.2e-6, 2.0e-6):
            mn[sg] = aY_ppn_bound(2 * sg, lam, AU)
        proj, bproj = ceil(dict(base, cassini=b_c1, pulsar=pc["std_all"], more=mn[1.0e-6]))
        rows.append(dict(lambda_m=lam, mc2_eV=mc2_eV(lam), subcm=b_sub, ahn4=b_ahn, cassini_1AU=b_c1, cassini_rMercury=b_c0,
                         pulsar_std_all=pc["std_all"], pulsar_cons_all=pc["cons_all"], pulsar_std_noH4=pc["std_noH4"],
                         ceiling_primary=prim, binding_primary=bind, alphaYuk_ceiling_primary=None if prim is None else prim / (4 * PI),
                         ceiling_cons=cons, binding_cons=bcons, ceiling_noH4=noh4, ceiling_rcal_Mercury=r0387,
                         ceiling_nonPPN_cons=nonppn_cons, binding_nonPPN_cons=bnp,
                         more_null_s1p0=mn[1.0e-6], more_null_s1p2=mn[1.2e-6], more_null_s2p0=mn[2.0e-6],
                         projected_ceiling_s1p0=proj, binding_projected_s1p0=bproj,
                         coverage="digitized bounds start at %.3e m" % BD["sub_lo"] if lam < BD["sub_lo"] else "covered"))
    cols = list(rows[0].keys())
    with open(os.path.join(outdir, "open_window_grid.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(cols)
        for r in rows:
            w.writerow([g6(r[c]) if isinstance(r[c], float) or r[c] is None else r[c] for c in cols])

    # --- key scales
    named = [(1e-6, "1 um"), (2e-6, "2 um"), (1e-5, "10 um"), (lam1, "alpha_Yuk = 1 edge"), (1e-4, "100 um"), (1e-3, "1 mm"), (1e-2, "1 cm"),
             (1e-1, "10 cm"), (1.0, "1 m"), (1e1, "10 m"), (1e2, "100 m"), (1e3, "1 km"), (1e4, "10 km"), (1e5, "100 km"), (1e6, "1000 km"),
             (R_EARTH, "Earth radius"), (1e7, "1e7 m"), (D_MOON, "Earth-Moon (LLR)"), (1e9, "1e9 m"), (1e10, "1e10 m"),
             (A_MERCURY_AU * AU, "Mercury orbit 0.387 AU"), (1e11, "1e11 m"), (AU, "1 AU"), (1e12, "1e12 m")]
    for d in sysl:
        if d["kind"] == "dipole":
            named.append((d["lambda_dip_m"], "dipole cutoff " + d["system"]))
        else:
            named.append((d["a_m"], "J0337 outer a"))
            named.append((d["lambda_half_m"], "J0337 static factor = 1/2"))
    named += [(1e13, "1e13 m"), (1e14, "1e14 m"), (1e15, "1e15 m"), (1e16, "1e16 m"), (1e18, "1e18 m"), (1e20, "1e20 m"), (1e22, "1e22 m")]
    named.sort(key=lambda t: t[0])
    krows = []
    for lam, lab in named:
        a_s = BD["alim_subcm"](lam); a_a = BD["alim_ahn4"](lam)
        b_sub = None if a_s is None else 4 * PI * a_s
        b_ahn = None if a_a is None else 4 * PI * a_a
        b_c1 = aY_ppn_bound(BD["cass_b"], lam, AU)
        pstd = pulsar_cap(tab, sysl, lam, "std_all")[0]; pcons = pulsar_cap(tab, sysl, lam, "cons_all")[0]
        dd = {k: v for k, v in dict(subcm=b_sub, ahn4=b_ahn, cassini=b_c1, pulsar=pstd).items() if v is not None}
        k = min(dd, key=dd.get) if dd else None
        ddc = {kk: v for kk, v in dict(subcm=b_sub, ahn4=b_ahn, cassini=b_c1, pulsar=pcons).items() if v is not None}
        kc = min(ddc, key=ddc.get) if ddc else None
        mn = aY_ppn_bound(2e-6, lam, AU)
        krows.append(dict(scale=lab, lambda_m=lam, mc2_eV=mc2_eV(lam), subcm=b_sub, ahn4=b_ahn, cassini_1AU=b_c1, pulsar_std_all=pstd,
                          pulsar_cons_all=pcons, alphaY_max_primary=dd[k] if k else None, binding_primary=k or "none (no digitized bound)",
                          alphaYuk_max_primary=(dd[k] / (4 * PI)) if k else None, alphaY_max_cons=ddc[kc] if kc else None,
                          more_null_s1p0=mn, projected_after_more_null_s1p0=(min(dd[k], mn) if (k and mn) else (mn if mn else (dd[k] if k else None)))))
    kc_ = list(krows[0].keys())
    with open(os.path.join(outdir, "open_window_key_scales.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(kc_)
        for r in krows:
            w.writerow([g6(r[c]) if isinstance(r[c], float) or r[c] is None else r[c] for c in kc_])
    N["key_scales"] = krows

    # --- pulsar cutoffs
    prow = []
    for d in sysl:
        if d["kind"] == "dipole":
            l90 = d["lambda_dip_m"] / math.sqrt(1 - 0.9 ** (2 / 3)); l50 = d["lambda_dip_m"] / math.sqrt(1 - 0.5 ** (2 / 3))
            prow.append(dict(system=d["system"], test=d["test"], P_b_days=d["P_b_days"], a_m=d["a_m"], lambda_cut_m=d["lambda_dip_m"],
                             mc2_cut_eV=mc2_eV(d["lambda_dip_m"]), lambda_F50_m=l50, lambda_F90_m=l90,
                             rule="F = (1 - (lambda_dip/lambda)^2)^(3/2) for lambda > lambda_dip = c P_b/(2 pi); F = 0 below"))
        else:
            qf = lambda target: _solve_static(target)
            prow.append(dict(system=d["system"], test=d["test"], P_b_days=d["P_b_days"], a_m=d["a_m"], lambda_cut_m=d["a_m"],
                             mc2_cut_eV=mc2_eV(d["a_m"]), lambda_F50_m=d["a_m"] / qf(0.5), lambda_F90_m=d["a_m"] / qf(0.9),
                             rule=("static SEP test, F = (1 + a/lambda) exp(-a/lambda), a = outer semi-major axis; "
                                   "outer-orbit c P_b/(2 pi) = %.4e m; inner a = %.4e m, inner c P_b/(2 pi) = %.4e m")
                             % (d["lambda_dip_outer_m"], d["a_inner_m"], d["lambda_dip_inner_m"])))
    pc_ = list(prow[0].keys())
    with open(os.path.join(outdir, "pulsar_cutoffs.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(pc_)
        for r in prow:
            w.writerow([g6(r[c]) if isinstance(r[c], float) else r[c] for c in pc_])
    N["pulsar_cutoffs"] = prow
    N["pulsar_systems"] = sysl

    # --- finite-range factor table
    frows = []
    for lam in 10 ** np.linspace(8, 16, 33):
        lam = float(lam)
        r = dict(lambda_m=lam, E_cal_1AU=E_cal(lam, AU), E_cal_Mercury=E_cal(lam, A_MERCURY_AU * AU),
                 twoK0_b1p6Rsun=2 * float(k0(1.6 * R_SUN / lam)), twoK0_b10Rsun=2 * float(k0(10 * R_SUN / lam)),
                 light_path_scalar_net=0.0)
        for d in sysl:
            r["F_" + d["system"].replace("/", "_")] = F_supp(d, lam)
        frows.append(r)
    fc_ = list(frows[0].keys())
    with open(os.path.join(outdir, "finite_range_factors.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(fc_)
        for r in frows:
            w.writerow([g6(r[c]) for c in fc_])

    # --- MORE decision table (per sigma scenario): 8 bands partition the whole real line x = 1 - gamma_hat
    n_probe = 0
    for sid, sg in (("DMC2020", 1.0e-6), ("IESS2021", 1.2e-6), ("MIL2002", 2.0e-6)):
        n_probe += assert_partition(sg, cap_std, cap_cons)
    drows = []
    ivtxt = {"1": "(-inf, -3s]", "2": "(-3s, -2s]", "3": "(-2s, 2s)", "4": "[2s, 3s)", "5a": "[3s, x_s]", "5b": "(x_s, x_c]", "5c": "(x_c, x_c+3s)", "6": "[x_c+3s, +inf)"}
    interp = {
        "1": "long-range H-noV falsified (alpha_Y > 0 forces gamma < 1)",
        "2": "indecisive negative hint (2-3 sigma): no detection, no bound, no claim",
        "3": "null result: 95%% bound alpha_Y <= 4 pi u/(2-u), u = max(1-gamma_hat,0)+2 sigma; at gamma_hat = 1: %.4e (lambda >> 1 AU)",
        "4": "indecisive positive hint (2-3 sigma): no detection, no bound, no claim",
        "5a": "detection, point estimate inside the standard cap; alpha_Y = 4 pi x/(2-x), sigma(alpha_Y) ~ 2 pi sigma_gamma = %.3e",
        "5b": "detection, point estimate above the standard but inside the conservative cap; points to stiffer EOS / larger WD sensitivity",
        "5c": "detection, point estimate ABOVE the conservative cap, still statistically compatible (< 3 sigma); not 'inside the ceiling'",
        "6": "excess >= 3 sigma above the conservative cap: no linear finite-range window (see case6_window); needs nonlinear/screened extension",
    }
    for sid, sg in (("DMC2020", 1.0e-6), ("IESS2021", 1.2e-6), ("MIL2002", 2.0e-6)):
        u0, a0 = null_bound(0.0, sg)
        for iv in partition_intervals(sg, cap_std, cap_cons):
            cid, lo, hi = iv[0], iv[1], iv[2]
            lo_ = lo if math.isfinite(lo) else None; hi_ = hi if math.isfinite(hi) else None
            ay_lo = aY_of_omg(lo_) if (lo_ is not None and lo_ > 0 and cid in ("5a", "5b", "5c", "6")) else None
            ay_hi = aY_of_omg(hi_) if (hi_ is not None and hi_ > 0 and cid in ("5a", "5b", "5c")) else None
            if cid == "3":
                ay_lo, ay_hi, txt = None, a0, interp["3"] % a0
            elif cid == "5a":
                txt = interp["5a"] % (8 * PI * sg / 4)
            else:
                txt = interp[cid]
            drows.append(dict(scenario=sid, sigma_gamma=sg, case=cid, condition=CASE_LABELS[cid], interval_in_x=ivtxt[cid],
                              one_minus_gamma_from=lo_, one_minus_gamma_to=hi_, alphaY_from=ay_lo, alphaY_to=ay_hi, interpretation=txt))
    dc_ = list(drows[0].keys())
    with open(os.path.join(outdir, "more_decision_table.csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(dc_)
        for r in drows:
            w.writerow([g6(r[c]) if isinstance(r[c], float) or r[c] is None else r[c] for c in dc_])
    N["more_decision_table"] = drows
    N["partition_check"] = dict(bands=list(CASE_IDS), sigmas=[1.0e-6, 1.2e-6, 2.0e-6], n_probe_points=n_probe, ok=True,
                                statement="8 bands non-empty, pairwise disjoint, contiguous, covering (-inf, +inf); every boundary owned by exactly one band")
    # self-tests of the decision function
    tests = [((-4e-6, 1e-6), "1"), ((-3e-6, 1e-6), "1"), ((-2.5e-6, 1e-6), "2"), ((-2e-6, 1e-6), "2"), ((-1.9e-6, 1e-6), "3"), ((0.0, 1e-6), "3"),
             ((1.9e-6, 1e-6), "3"), ((2e-6, 1e-6), "4"), ((2.5e-6, 1e-6), "4"), ((3e-6, 1e-6), "5a"), ((5e-6, 1e-6), "5a"), ((cap_std, 1e-6), "5a"),
             ((1.0e-5, 1e-6), "5b"), ((cap_cons, 1e-6), "5b"), ((1.4e-5, 1e-6), "5c"), ((cap_cons + 3e-6, 1e-6), "6"), ((2.0e-5, 1e-6), "6"),
             ((6.5e-6, 2e-6), "5a"), ((5.9e-6, 2e-6), "4"), ((cap_cons + 1e-9, 2e-6), "5c")]
    st = []
    for (x, sg), exp in tests:
        got = more_decision(x, sg, cap_std, cap_cons)[0]
        st.append(dict(one_minus_gamma_hat=x, sigma=sg, expected=exp, got=got, ok=got == exp))
    if not all(t["ok"] for t in st):
        raise StrictError("decision self-test failed %s" % st)
    N["more_decision_selftests"] = st
    N["more_caps"] = dict(standard=cap_std, conservative=cap_cons, cassini_2sigma=BD["cass_b"],
                          alphaY_standard=caps["std_R271_all"]["alphaY"], alphaY_conservative=caps["cons_C384_all"]["alphaY"],
                          alphaY_cassini=aY_ppn_bound(BD["cass_b"], 1e300, AU))
    # BD-equivalent omega for case 5 examples
    N["case5_examples"] = [dict(one_minus_gamma=x, alphaY=aY_of_omg(x), alphaYuk=aY_of_omg(x) / (4 * PI), omegaBD=2 * PI / aY_of_omg(x) - 1.5)
                           for x in (3e-6, 5e-6, cap_std)]

    # --- case-6 window analysis: lambda where the required alpha_Y is allowed by all non-PPN bounds (conservative pulsar cap)
    c3 = []
    for x in (cap_cons + 3 * 1.0e-6, cap_cons + 3 * 1.2e-6, cap_cons + 3 * 2.0e-6, BD["cass_b"]):
        for rname, rc in (("1AU", AU), ("Mercury", A_MERCURY_AU * AU)):
            ok_l = []
            for r in rows:
                lam = r["lambda_m"]; e = E_cal(lam, rc)
                if e < 1e-300:
                    continue
                req = 4 * PI * x / (2 - x) / e
                cap = r["ceiling_nonPPN_cons"]
                if req > AY_PPN_MAX:
                    continue            # MORE would not see a 1-gamma of this size from alpha_Yuk <= 1
                if cap is None or req <= cap:
                    ok_l.append(lam)
            intervals = []
            for lam in ok_l:
                if intervals and math.isclose(math.log10(lam) - math.log10(intervals[-1][1]), 0.05, rel_tol=1e-6):
                    intervals[-1][1] = lam
                else:
                    intervals.append([lam, lam])
            c3.append(dict(one_minus_gamma=x, r_cal=rname, allowed_lambda_intervals_m=intervals,
                           min_ratio_required_over_ceiling=min(((4 * PI * x / (2 - x) / E_cal(r["lambda_m"], rc)) / r["ceiling_nonPPN_cons"], r["lambda_m"])
                                                               for r in rows if r["ceiling_nonPPN_cons"] and E_cal(r["lambda_m"], rc) > 1e-300)))
    N["case6_window"] = c3

    # --- summary numbers for the text
    def at(lam):
        return min(rows, key=lambda r: abs(math.log10(r["lambda_m"]) - math.log10(lam)))
    N["summary"] = dict(
        alphaYuk_over_alphaY="1/(4 pi) = %.10f" % (1 / (4 * PI)),
        lee2020_edge_um=lam1 * 1e6,
        long_range_ceiling_std=caps["std_R271_all"]["alphaY"], long_range_ceiling_cons=caps["cons_C384_all"]["alphaY"],
        long_range_ceiling_noH4=caps["std_R271_noH4"]["alphaY"],
        min_ceiling=min((r["ceiling_primary"], r["lambda_m"], r["binding_primary"]) for r in rows if r["ceiling_primary"]),
        pulsar_dominates_from_m=min(r["lambda_m"] for r in rows if r["binding_primary"] == "pulsar"),
        binding_segments=_segments(rows, "binding_primary"),
        binding_segments_projected=_segments(rows, "binding_projected_s1p0"),
        hnov_lambda_interplanetary_at_std_cap_m=need(I["A"], "range_validity", "lambda_HnoV", "interplanetary_1AU", "at_std"),
        hnov_lambda_sun_mean_at_std_cap_m=need(I["A"], "range_validity", "lambda_HnoV", "sun_mean", "at_std"),
        hnov_lambda_earth_mean_at_std_cap_m=need(I["A"], "range_validity", "lambda_HnoV", "earth_mean", "at_std"),
    )
    # --- honest status summary (ruled out / open / needs an extension)
    S_ = N["summary"]
    c3r = min(c["min_ratio_required_over_ceiling"][0] for c in c3)
    nl1 = [r for r in N["more_decision_table"] if r["case"] == "3" and r["sigma_gamma"] == 1.0e-6][0]["alphaY_to"]
    segp_more = [g for g in S_["binding_segments_projected"] if g[0] == "more"][0]
    seg_none = [g for g in S_["binding_segments"] if g[0] == "none"]
    seg_pul = [g for g in S_["binding_segments"] if g[0] == "pulsar"][0]
    status = [
        dict(status="ruled_out", lambda_region_m="%.3e .. 1e22" % [g for g in S_["binding_segments"] if g[0] == "subcm"][0][1],
             condition="alpha_Y > ceiling_primary(lambda) (column of open_window_grid.csv)",
             value="deepest ceiling %.3e at lambda = %.3e m (%s)" % tuple(S_["min_ceiling"]), basis="sub-mm envelope, AHN 2003 Fig. 4, 6-pulsar caps with finite-range factors (95%)"),
        dict(status="ruled_out", lambda_region_m=">= %.3e (long-range limit)" % seg_pul[1], condition="alpha_Y > long-range cap",
             value="%.4e standard (R271); %.4e conservative (C384); %.4e without H4" % (S_["long_range_ceiling_std"], S_["long_range_ceiling_cons"], S_["long_range_ceiling_noH4"]),
             basis="Step A 6-pulsar caps, EOS-robust"),
        dict(status="ruled_out", lambda_region_m=">= %.4e" % (S_["lee2020_edge_um"] * 1e-6), condition="alpha_Yuk = alpha_Y/(4 pi) >= 1",
             value="edge %.2f um (Lee et al. 2020 quote 38.6 um)" % S_["lee2020_edge_um"], basis="combined sub-mm envelope"),
        dict(status="not_constrained_here", lambda_region_m="1e-6 .. %.3e" % (seg_none[0][2] if seg_none else 1e-6), condition="no digitized bound in this package",
             value="-", basis="Casimir-subtraction data (Chen et al. 2016) not digitized here"),
        dict(status="open", lambda_region_m="each lambda in the grid", condition="0 < alpha_Y <= ceiling_primary(lambda)",
             value="see open_window_grid.csv and open_window_key_scales.csv", basis="fixed-mass (constant lambda) reading"),
        dict(status="open", lambda_region_m="H-noV regime: lambda_rho = %.2e m interplanetary" % S_["hnov_lambda_interplanetary_at_std_cap_m"],
             condition="0 < alpha_Y <= long-range cap", value="%.4e standard; %.4e conservative" % (S_["long_range_ceiling_std"], S_["long_range_ceiling_cons"]),
             basis="lambda_rho = c/sqrt(alpha_Y G rho) puts all Solar-System and pulsar tests in the long-range limit"),
        dict(status="projected", lambda_region_m=">= %.3e" % segp_more[1], condition="MORE null result (Case 3), sigma_gamma = 1.0e-6",
             value="alpha_Y <= %.4e" % nl1, basis="Step B r2 projection; same finite-range factor as Cassini"),
        dict(status="needs_nonlinear_or_screened_extension", lambda_region_m="any", condition="MORE Case 6: 1-gamma_hat >= conservative cap + 3 sigma",
             value="no linear finite-range window; required/ceiling >= %.2f" % c3r, basis="case-3 scan, r_cal = 1 AU and 0.387 AU"),
        dict(status="needs_nonlinear_or_screened_extension", lambda_region_m="any", condition="a coupling above the ceiling at a scale where H-noV predicts a long lambda_rho",
             value="-", basis="not part of linear H-noV; no prediction made here"),
        dict(status="not_a_bound", lambda_region_m="-", condition="MICROSCOPE equivalence-principle test",
             value="Eotvos eta = 0 for a universal coupling", basis="Touboul et al. 2022"),
        dict(status="degeneracy", lambda_region_m="long-range", condition="H-noV vs Brans-Dicke with the same omega",
             value="beta = 1 for both; gamma_fit has no impact-parameter dependence", basis="discriminators: pulsar cross-consistency; no planet-to-planet GM scale dependence in H-noV"),
    ]
    with open(os.path.join(outdir, "status_summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(status[0].keys()), lineterminator="\n"); w.writeheader(); w.writerows(status)
    N["status_summary"] = status
    srcs = [
        dict(bound="subcm", lambda_range_m="%.4e .. %.4e" % (BD["sub_lo"], BD["sub_hi"]), rule="alpha_Y,max = 4 pi |alpha|_lim, combined envelope, log-log interpolation",
             citation=BD["subcm_source"] + "; Kapner et al. 2007 PRL 98, 021101 (|alpha| <= 1 down to 56 um) is inside the Lee 2020 compilation"),
        dict(bound="ahn4", lambda_range_m="%.4e .. %.4e" % (BD["ahn_min"], BD["ahn_max"]), rule="alpha_Y,max = 4 pi * lower edge of the digitized excluded region",
             citation=BD["ahn_source"] + " (laboratory, geophysical, LLR and planetary Yukawa bounds as compiled there)"),
        dict(bound="cassini", lambda_range_m="all (finite-range factor exp(-r_cal/lambda), r_cal = 1 AU; variant 0.387 AU)",
             rule="alpha_Y,max = 4 pi b/((2-b) exp(-r_cal/lambda)), b = |(gamma-1) - 2 sigma| = %.3e" % BD["cass_b"],
             citation="Bertotti, Iess, Tortora 2003, Nature 425, 374, gamma - 1 = (2.1 +/- 2.3)e-5; finite-range reading: Keplerian-mass calibration, Alsing et al. 2012 PRD 85, 064041, eqs. 44-45"),
        dict(bound="pulsar", lambda_range_m="dipole: lambda > c P_b/(2 pi); J0337: (1 + a/lambda) exp(-a/lambda)",
             rule="Step A per-pulsar zeta_hat, sigma rescaled by 1/F(lambda), inverse-variance joint, Step A rules R271 (std) / C384 (cons), EOS-robust maximum",
             citation="Step A package (Voisin+2020, Freire+2012, Antoniadis+2013, Guo+2021, Liu+2020, Kramer+2021); dipole phase-space factor (1 - m^2c^4/(hbar Omega)^2)^(3/2)"),
        dict(bound="MORE projected", lambda_range_m="all (finite-range factor as Cassini)", rule="null: alpha_Y <= 4 pi (2 sigma)/(2 - 2 sigma) / exp(-r_cal/lambda)",
             citation="De Marchi & Cascioli 2020 CQG 37 095007 (1.0e-6); Iess et al. 2021 SSR 217 21 (1.2e-6); Milani et al. 2002 PRD 66 082001 (2.0e-6)"),
        dict(bound="LLR Nordtvedt (comparison only)", lambda_range_m=">> 1 AU", rule="eta = 4 beta - gamma - 3 = 1 - gamma for beta = 1",
             citation="Viswanathan et al. 2018 MNRAS 476, 1877, Table 7 (INPOP17a, green+IR): eta = (3.1 +/- 3.6)e-4; never binding here"),
        dict(bound="MICROSCOPE (not a bound on universal coupling)", lambda_range_m="-", rule="universal metric coupling: Eotvos eta = 0 identically",
             citation="Touboul et al. 2022 PRL 129, 121102: eta(Ti,Pt) = [-1.5 +/- 2.3(stat) +/- 1.5(syst)]e-15; constrains only composition-dependent couplings"),
    ]
    with open(os.path.join(outdir, "bound_sources.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(srcs[0].keys()), lineterminator="\n"); w.writeheader(); w.writerows(srcs)
    N["bound_sources"] = srcs
    N["llr_nordtvedt"] = dict(eta=3.1e-4, err=3.6e-4, upper_edge=6.7e-4, alphaY_from_upper_edge=aY_of_omg(6.7e-4))
    N["verification"] = ver
    if not all(v.get("ok", True) for v in ver.values()):
        raise StrictError("verification failed: %s" % ver)
    with open(os.path.join(outdir, "tal_open_window_more_numbers.json"), "w") as fh:
        json.dump(N, fh, indent=1, sort_keys=True, default=lambda o: float(o))
        fh.write("\n")
    return N

def _solve_static(target):
    lo, hi = 1e-6, 50.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (1 + mid) * math.exp(-mid) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def _segments(rows, key):
    seg = []
    for r in rows:
        if seg and seg[-1][0] == r[key]:
            seg[-1][2] = r["lambda_m"]
        else:
            seg.append([r[key], r["lambda_m"], r["lambda_m"]])
    return seg

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    out = os.path.join(HERE, "outputs")
    if not a.check:
        N = compute(out)
        print("written:", sorted(os.listdir(out)))
        print("verification:", json.dumps({k: v.get("ok") for k, v in N["verification"].items()}))
        return
    with tempfile.TemporaryDirectory(prefix="tal_ow_check_") as tmp:
        compute(tmp)
        names = sorted(os.listdir(tmp)); bad = []
        for n in names:
            if not os.path.exists(os.path.join(out, n)) or not filecmp.cmp(os.path.join(tmp, n), os.path.join(out, n), shallow=False):
                bad.append(n)
        print("--check: %d files regenerated, %d identical, %d differ %s" % (len(names), len(names) - len(bad), len(bad), bad))
    sys.exit(1 if bad else 0)

if __name__ == "__main__":
    main()
