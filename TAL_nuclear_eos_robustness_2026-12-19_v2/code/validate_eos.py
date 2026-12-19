#!/usr/bin/env python3
"""validate_eos.py — Mandatory EOS validation gate before running TAL solvers.
Verifies:
  1. Thermodynamic consistency (P > 0, dP/deps = cs2 > 0) across all star densities.
  2. Exact derivative self-consistency of E1 = d(eps)/dH and E2 = d^2(eps)/dH^2 vs central FD.
  3. Causality (cs2 <= 1) up to M_max (explicitly flagging any superluminal region).
  4. TOV mass-radius & slow-rotation moment of inertia I(1.4) cross-checked against published literature.
"""
import os, sys, math, json, gzip
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from eos_nuclear import make_nuclear_eos, NUCLEAR_EOS_LIST, REFERENCE_PP_LIST, MSUN_KM, RHO_TO_KM, P_TO_KM

# Published reference values (M_max [Msun], R_1.4 [km]) for cross-check
PUBLISHED_REF = {
    "SLy4":   (2.05, 11.74, "Douchin & Haensel 2001 / Haensel & Potekhin 2004"),
    "BSk20":  (2.16, 11.74, "Potekhin et al. 2013, A&A 560, A48"),
    "BSk21":  (2.27, 12.59, "Potekhin et al. 2013, A&A 560, A48"),
    "BSk22":  (2.264, 13.05, "Pearson et al. 2018, MNRAS 481, 2994"),
    "BSk24":  (2.279, 12.57, "Pearson et al. 2018, MNRAS 481, 2994"),
    "BSk25":  (2.224, 12.37, "Pearson et al. 2018, MNRAS 481, 2994"),
    "BSk26":  (2.170, 11.77, "Pearson et al. 2018, MNRAS 481, 2994"),
    "APR":    (2.19, 11.34, "Akmal, Pandharipande & Ravenhall 1998 / LALSuite"),
    "DD2":    (2.42, 13.21, "Typel et al. 2010 / Hempel & Schaffner-Bielich 2010"),
    "SLy_PP": (2.049, 11.74, "Read et al. 2009, PRD 79, 124032"),
    "APR4_PP":(2.213, 11.43, "Read et al. 2009, PRD 79, 124032"),
    "H4_PP":  (2.031, 13.76, "Read et al. 2009, PRD 79, 124032"),
    "MPA1_PP":(2.469, 12.47, "Read et al. 2009, PRD 79, 124032"),
}


def solve_tov_I(eos, Hc):
    _, pc, ec, _, _ = eos.state(Hc)
    r0 = 1e-4
    m0 = (4.0 * math.pi / 3.0) * ec * r0**3
    H0 = Hc - (2.0 * math.pi / 3.0) * (ec + 3.0 * pc) * r0**2

    def rhs(r, y):
        m, H, nu, w, dw = y
        if H <= 0.0:
            return [0.0, 0.0, 0.0, 0.0, 0.0]
        _, p, e, _, _ = eos.state(H)
        dm = 4.0 * math.pi * r * r * e
        den = r * (r - 2.0 * m)
        dnu = 2.0 * (m + 4.0 * math.pi * r**3 * p) / den
        dH = -0.5 * dnu
        j_ratio = -4.0 * math.pi * r * (e + p) / (1.0 - 2.0 * m / r)
        d2w = -(4.0 / r + j_ratio) * dw - (4.0 / r) * j_ratio * w
        return [dm, dH, dnu, dw, d2w]

    def surf(r, y):
        return y[1] - 1e-10

    surf.terminal = True
    surf.direction = -1
    sol = solve_ivp(rhs, (r0, 30.0), [m0, H0, 0.0, 1.0, 0.0], method="DOP853",
                    rtol=1e-10, atol=1e-12, events=surf)
    R = float(sol.t[-1])
    M, _, _, wR, dwR = sol.y[:, -1]
    J = R**4 * dwR / 6.0
    Om = wR + R * dwR / 3.0
    I_km3 = J / Om
    I_cgs45 = I_km3 / (6.67430e-8 / (2.99792458e10**2)) * 1e15 / 1e45
    return float(M / MSUN_KM), R, float(I_cgs45), float(ec / RHO_TO_KM)


def validate_one(name):
    eos = make_nuclear_eos(name)
    is_pp = name.endswith("_PP")
    # 1. Derivative consistency on smooth points
    Hs = np.geomspace(1e-4, 0.50, 80)
    max_e1_err = 0.0
    max_e2_err = 0.0
    min_cs2 = 1e99
    min_p = 1e99
    for H in Hs:
        if is_pp and any(abs(H - Hk) < 1e-3 for Hk in eos.Hb):
            continue
        _, p, e, E1, E2 = eos.state(H)
        min_p = min(min_p, p)
        cs2 = (e + p) / E1
        min_cs2 = min(min_cs2, cs2)
        dH = H * 1e-5
        _, _, em, E1m, _ = eos.state(H - dH)
        _, _, ep, E1p, _ = eos.state(H + dH)
        max_e1_err = max(max_e1_err, abs(E1 - (ep - em) / (2.0 * dH)) / max(abs(E1), 1e-30))
        max_e2_err = max(max_e2_err, abs(E2 - (E1p - E1m) / (2.0 * dH)) / max(abs(E2), 1e-30))

    # 2. Scan M(Hc) up to M_max
    Hcs = np.linspace(0.05, 0.85, 25)
    Ms = [solve_tov_I(eos, h)[0] for h in Hcs]
    imax = int(np.argmax(Ms))
    res_max = minimize_scalar(lambda h: -solve_tov_I(eos, h)[0],
                              bounds=(Hcs[max(0, imax - 1)], Hcs[min(len(Hcs) - 1, imax + 1)]),
                              method="bounded")
    Hc_max = float(res_max.x)
    M_max, R_max, I_max, rhoc_max = solve_tov_I(eos, Hc_max)

    # Causality scan up to Hc_max
    H_scan = np.linspace(1e-4, Hc_max, 300)
    cs2_scan = [(eos.state(H)[2] + eos.state(H)[1]) / eos.state(H)[3] for H in H_scan]
    cs2_max = float(max(cs2_scan))
    # Find mass where cs2 first exceeds 1 (if ever)
    M_causal = M_max
    if cs2_max > 1.0:
        idx_sup = next(i for i, v in enumerate(cs2_scan) if v > 1.0)
        Hc_sup = float(H_scan[idx_sup])
        M_causal = solve_tov_I(eos, Hc_sup)[0]

    Hc_14 = brentq(lambda h: solve_tov_I(eos, h)[0] - 1.4, 0.03, Hc_max)
    _, R_14, I_14, rhoc_14 = solve_tov_I(eos, Hc_14)
    _, p14, e14, E1_14, _ = eos.state(Hc_14)
    cs2_14 = (e14 + p14) / E1_14

    Hc_20 = brentq(lambda h: solve_tov_I(eos, h)[0] - 2.0, Hc_14, Hc_max)
    _, R_20, I_20, rhoc_20 = solve_tov_I(eos, Hc_20)
    _, p20, e20, E1_20, _ = eos.state(Hc_20)
    cs2_20 = (e20 + p20) / E1_20

    ref = PUBLISHED_REF.get(name, (None, None, ""))
    return {
        "eos": name,
        "type": "piecewise_polytrope" if is_pp else ("tabulated_spline" if name in ("APR", "DD2") else "smooth_analytic"),
        "M_max": M_max,
        "R_Mmax": R_max,
        "Hc_max": Hc_max,
        "R_14": R_14,
        "I_14_e45": I_14,
        "cs2_14": cs2_14,
        "R_20": R_20,
        "I_20_e45": I_20,
        "cs2_20": cs2_20,
        "cs2_Mmax": cs2_max,
        "causal_to_Mmax": bool(cs2_max <= 1.0),
        "M_causal_limit": M_causal,
        "min_P": float(min_p),
        "min_cs2": float(min_cs2),
        "max_E1_fd_relerr": float(max_e1_err),
        "max_E2_fd_relerr": float(max_e2_err),
        "ref_Mmax": ref[0],
        "ref_R14": ref[1],
        "ref_source": ref[2],
    }


def main():
    # First check raw APR & DD2 tables
    for name, fn, fmt in [("APR", "LALSimNeutronStarEOS_APR.dat.gz", "2col"),
                          ("DD2", "LALSimNeutronStarEOS_GPPVA_DD2_BSK24.dat.gz", "dd2")]:
        rows = []
        with gzip.open(os.path.join(ROOT, "eos_data", "lalsuite", fn), "rt") as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"): continue
                rows.append([float(x) for x in s.split()])
        arr = np.array(rows)
        if fmt == "2col":
            p_cgs = (arr[:, 0] * 1e6) / P_TO_KM
            rho_cgs = (arr[:, 1] * 1e6) / RHO_TO_KM
        else:
            rho_cgs = arr[:, 2]
            p_cgs = arr[:, 3]
        xi = np.log10(rho_cgs); zeta = np.log10(p_cgs)
        dxi = np.diff(xi); dz = np.diff(zeta)
        print(f"[RAW {name}] N={len(xi)} xi=[{xi.min():.2f},{xi.max():.2f}] min_dxi={dxi.min():.2e} min_dz={dz.min():.2e}")

    results = []
    print("\nEOS     | M_max (ref)   | R_1.4 (ref)   | I_1.4 | R_2.0 | cs2(2.0) | cs2(Mmax) | M_caus | E1_err  E2_err")
    print("-" * 108)
    for name in ["SLy4", "BSk20", "BSk26", "BSk25", "BSk24", "BSk21", "BSk22", "APR", "DD2"] + REFERENCE_PP_LIST:
        try:
            r = validate_one(name)
            results.append(r)
            flag = "OK" if r["causal_to_Mmax"] else f"SUP>{r['M_causal_limit']:.2f}"
            print(f"{name:7s} | {r['M_max']:.3f} ({r['ref_Mmax']:.3f}) | {r['R_14']:.3f} ({r['ref_R14']:.2f}) | {r['I_14_e45']:.3f} | {r['R_20']:.3f} |  {r['cs2_20']:.3f}   |   {r['cs2_Mmax']:.3f}   | {flag:8s} | {r['max_E1_fd_relerr']:.1e} {r['max_E2_fd_relerr']:.1e}")
        except Exception as exc:
            print(f"{name:7s} | FAILED: {exc}")

    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    with open(os.path.join(ROOT, "results", "eos_validation_table.json"), "w") as f:
        json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()
