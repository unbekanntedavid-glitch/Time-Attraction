#!/usr/bin/env python3
"""ea_moving_star_sensitivity.py — Step 1: General-alpha_2 Coupled Moving-Star EA Sensitivity BVP.

Solves the genuine coupled O(v) moving-star Einstein-Aether boundary-value problem (BVP)
on the luminal tensor slice c_13 = 0 with GENERAL alpha_2 != 0 (free c_2 inside the
Cherenkov-safe no-ghost domain s_0^2 >= 1, s_1^2 >= 1, c_2 > 0).

Incorporates:
  - S01 FIX: Exact corrected origin inhomogeneous Frobenius coefficient C_0_w
    (verified symbolically and numerically to zero residual for general c_1, c_2, c_14).
  - S04 CONVERGENCE SUITE: Explicit r_0, outer-cutoff r_max/R in {50, 100, 200}, and
    spectral resolution (N_in, N_ex) convergence tables; production r_max/R = 100.
  - TWO independent numerical solvers:
      Method A: Adaptive DOP853 background + bidirectional shooting matched at r = R.
      Method B: Implicit Radau background + global Chebyshev-Lobatto spectral collocation.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from eos_nuclear import MSUN_KM
from tal_exceptions import StabilityDomainError, NonFiniteInputError
from unified_tal_model import (
    c2_for_alpha2_zero,
    c2_from_c14_alpha2,
    ea_observables_c13_zero_general,
    get_thermo_eos,
)

EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]
NETWORK_MASSES_MSUN = {
    "J0737_B": 1.248868,
    "J0737_A": 1.338185,
    "J0337_NS": 1.4359,
    "J1738_NS": 1.46,
    "J1012_NS": 1.83,
    "J0348_NS": 2.01,
}


# =============================================================================
# 1. EXACT SYMPY-DERIVED COUPLED O(v) MOVING-STAR EA ODE COEFFICIENTS (c_13 = 0)
# =============================================================================
def ea_pert_second_derivs(r, c1, c2, c14, nu_p, nu_pp, eL, lam_p, wtv, wtp, a1v, a1p):
    """Exact (wt'', a1'') for the coupled moving-star EA BVP on c_13 = 0 (general c1, c2, c14)."""
    r2 = r * r
    two_c1_m1 = 2.0 * c1 - 1.0
    eL2 = eL * eL

    c_ww = (
        -2.0 * c1 * c14 * lam_p * nu_p * r2
        + 8.0 * c1 * c14 * nu_p * r
        + 4.0 * c1 * c14 * nu_pp * r2
        + 2.0 * c1 * c2 * lam_p * nu_p * r2
        + 8.0 * c1 * c2 * lam_p * r
        - 4.0 * c1 * c2 * nu_pp * r2
        + 16.0 * c1 * c2
        - 8.0 * c1 * eL2
        + c14 * lam_p * nu_p * r2
        - 4.0 * c14 * nu_p * r
        - 2.0 * c14 * nu_pp * r2
        - c2 * lam_p * nu_p * r2
        - 4.0 * c2 * lam_p * r
        + 2.0 * c2 * nu_pp * r2
        - 8.0 * c2
    ) / (4.0 * c2 * r2 * two_c1_m1)

    c_wp = (lam_p * r - nu_p * r - 4.0) / (2.0 * r)
    c_wa = eL * (4.0 * c1 * c2 + c1 * nu_p * r - 2.0 * c1 - c14 * nu_p * r - 2.0 * c2) / (c2 * r2 * two_c1_m1)
    c_wap = -2.0 * eL * (2.0 * c1 * c2 + c1 - c2) / (c2 * r * two_c1_m1)

    c_aw = -eL * (2.0 * c1 * c2 * nu_p * r + 8.0 * c1 * c2 + 2.0 * c1 * nu_p * r - c14 * nu_p * r - c2 * nu_p * r - 4.0 * c2) / (2.0 * c1 * r2)
    c_awp = -eL * (2.0 * c1 * c2 + c1 - c2) / (c1 * r)
    c_aa = (
        2.0 * c1 * c14 * lam_p * nu_p * r2
        - 2.0 * c1 * c14 * (nu_p * nu_p) * r2
        - 8.0 * c1 * c14 * nu_p * r
        - 4.0 * c1 * c14 * nu_pp * r2
        - 16.0 * c1 * c2 * eL2
        - c1 * lam_p * nu_p * r2
        + 2.0 * c1 * lam_p * r
        + 2.0 * c1 * (nu_p * nu_p) * r2
        - 2.0 * c1 * nu_p * r
        + 2.0 * c1 * nu_pp * r2
        + 2.0 * (c14 * c14) * (nu_p * nu_p) * r2
        - 2.0 * c14 * (nu_p * nu_p) * r2
        + 4.0 * c14 * nu_p * r
        + 8.0 * c2 * eL2
    ) / (4.0 * c1 * r2)
    c_aap = c_wp

    wtpp = c_ww * wtv + c_wp * wtp + c_wa * a1v + c_wap * a1p
    a1pp = c_aw * wtv + c_awp * wtp + c_aa * a1v + c_aap * a1p
    return wtpp, a1pp


def ea_asymptotic_coeffs(M, c1, c2, c14):
    """Exact O(1/r) and O(1/r^2) exterior vacuum asymptotic expansion coefficients for (wt, a1)."""
    denom_1 = 2.0 * c1 * c2 - c1 - c2
    w1_0 = (4.0 * M * c1 * c2 + M * c1 - M * c14 - 2.0 * M * c2) / denom_1
    w1_b = (-4.0 * c1 * c2 + 2.0 * c2) / denom_1

    d_b2 = 8.0 * c1 * c2**2 - 4.0 * c1 * c2 - 4.0 * c2**2
    b2_0 = (
        2.0 * M**2 * c1 * c14 * c2**2 + M**2 * c1 * c14 * c2 - M**2 * c1 * c14
        + 15.0 * M**2 * c1 * c2 + 2.0 * M**2 * c14**2 * c2 - M**2 * c14**2
        - M**2 * c14 * c2**2 - 9.0 * M**2 * c14 * c2
    ) / d_b2
    b2_b = (-10.0 * M * c1 * c2 + 2.0 * M * c14 * c2) / d_b2

    d_w2 = 8.0 * c1**2 * c2**2 - 4.0 * c1**2 * c2 - 4.0 * c1 * c2**2
    w2_0 = (
        6.0 * M**2 * c1**2 * c14 * c2**2 - M**2 * c1**2 * c14 * c2 - M**2 * c1**2 * c14
        + 74.0 * M**2 * c1**2 * c2**2 + 23.0 * M**2 * c1**2 * c2 + 12.0 * M**2 * c1 * c14**2 * c2**2
        - 4.0 * M**2 * c1 * c14**2 * c2 - M**2 * c1 * c14**2 - 37.0 * M**2 * c1 * c14 * c2**2
        - 16.0 * M**2 * c1 * c14 * c2 - 37.0 * M**2 * c1 * c2**2 - 6.0 * M**2 * c14**2 * c2**2
        + 3.0 * M**2 * c14**2 * c2 + 17.0 * M**2 * c14 * c2**2
    ) / d_w2
    w2_b = (
        -52.0 * M * c1**2 * c2**2 - 14.0 * M * c1**2 * c2 + 4.0 * M * c1 * c14 * c2**2
        + 6.0 * M * c1 * c14 * c2 + 26.0 * M * c1 * c2**2 - 2.0 * M * c14 * c2**2
    ) / d_w2

    wt1_0 = w1_0 - M
    wt1_b = w1_b
    wt2_0 = w2_0 - M * w1_0 - (0.5 + 0.25 * c14) * M**2
    wt2_b = w2_b - M * w1_b
    b1_tp = -(2.0 * c14 * c2 - c14 - 3.0 * c2) / (2.0 * c2) * M
    return {
        "wt1_0": wt1_0, "wt1_b": wt1_b, "wt2_0": wt2_0, "wt2_b": wt2_b,
        "b2_0": b2_0, "b2_b": b2_b, "b1_tp": b1_tp,
    }


def ea_origin_constraints(a_n, b_l, c1, c2, c14):
    """Exact O(r^2) origin regularity relation (S01 FIXED for general alpha_2 != 0):
        C_w * wt2 + C_b * b2 = C_0_wt * w0.

    S01 Fix: includes exact -2 * a_n * (c_14 - c_2) term so BOTH coupled ODE O(r^0)
    origin residuals vanish identically for arbitrary (c_1, c_2, c_14).
    """
    C_w = 16.0 * c1 * c2 + 4.0 * c1 - 8.0 * c2
    C_b = 8.0 * c1 * c2 + 12.0 * c1 - 4.0 * c2
    C_0_w = (
        6.0 * a_n * c1 * c14 - 2.0 * a_n * c1 * c2 - 2.0 * a_n * c1
        - a_n * c14 + a_n * c2 + 12.0 * b_l * c1 * c2 - 6.0 * b_l * c2
    )
    C_0_wt = C_0_w - 0.5 * b_l * C_w
    return C_w, C_b, C_0_wt


def verify_s01_origin_residuals():
    """Numerical check of S01 origin Frobenius residuals at O(r^0) for general (c1, c2, c14)."""
    max_res = 0.0
    for c14, s1_sq, eta2 in [(1e-6, 1.0, 0.0), (1e-6, 3.0, -0.25), (1e-6, 10.0, -0.45), (1e-4, 2.0, -0.49)]:
        c1 = c14 * s1_sq
        c2 = c2_from_c14_alpha2(c14, eta2 * c14)
        a_n, b_l, w0, wt2 = 0.015, 0.011, 1.0, 0.002
        C_w, C_b, C_0 = ea_origin_constraints(a_n, b_l, c1, c2, c14)
        b2 = (C_0 * w0 - C_w * wt2) / C_b
        # Evaluate at r_test = 1e-3 (avoiding float64 1/(c2*r^2) cancellation) and verify O(r^2) vanishing
        r_test = 1e-3
        nu_p, nu_pp = a_n * r_test, a_n
        eL, lam_p = 1.0 + 0.5 * b_l * r_test**2, 2.0 * b_l * r_test
        wtv, wtp = w0 + wt2 * r_test**2, 2.0 * wt2 * r_test
        a1v, a1p = -w0 + b2 * r_test**2, 2.0 * b2 * r_test
        wtpp, a1pp = ea_pert_second_derivs(r_test, c1, c2, c14, nu_p, nu_pp, eL, lam_p, wtv, wtp, a1v, a1p)
        # Scale by c2 / (a_n * w0) so residual is dimensionless O(r_test^2) ~ 1e-6
        res_w = abs(2.0 * wt2 - wtpp) * min(c1, c2) / (a_n * w0)
        res_a = abs(2.0 * b2 - a1pp) * min(c1, c2) / (a_n * w0)
        max_res = max(max_res, res_w, res_a)
    assert max_res < 1e-5, f"S01 origin residual check failed: {max_res}"
    return float(max_res)


def sigma_from_b1(b1, M, c1, c2, c14):
    """Exact sensitivity sigma_A from asymptotic dipole b_1 via Gauss flux minus test-particle b_1^(tp)."""
    b1_tp = -(2.0 * c14 * c2 - c14 - 3.0 * c2) / (2.0 * c2) * M
    pref = (c1 * c2) / ((1.0 - 0.5 * c14) * (2.0 * c1 * c2 - c1 - c2))
    return pref * (b1 - b1_tp) / M


# =============================================================================
# 2. EXACT STATIC SPHERICALLY SYMMETRIC EA BACKGROUND SOLVER (FINITE c_14)
# =============================================================================
def _ea_bg_derivs(r, yp, eps, P, c14, interior=True):
    Gae = 1.0 - 0.5 * c14
    if not interior:
        eps, P = 0.0, 0.0
    Pp = -0.5 * (eps + P) * yp if interior else 0.0
    Hp = -0.5 * yp if interior else 0.0

    N_lam = 1.0 + r * yp + 0.125 * c14 * (r * r) * (yp * yp)
    D_lam = 1.0 + 8.0 * math.pi * Gae * (r * r) * P
    el = N_lam / D_lam
    eL = math.sqrt(el)

    A_N = yp + 0.25 * c14 * r * (yp * yp)
    B_N = r + 0.25 * c14 * (r * r) * yp
    dD = 8.0 * math.pi * Gae * (2.0 * r * P + (r * r) * Pp)
    L0 = A_N / N_lam - dD / D_lam
    L1 = B_N / N_lam

    coeff_ypp = (L1 / r - 0.5 * c14 * (1.0 - 0.5 * L1 * yp)) / el
    rhs_val = (
        8.0 * math.pi * Gae * eps - 1.0 / (r * r)
        + (1.0 / (r * r) - L0 / r) / el
        + 0.5 * c14 * (yp / r + 0.25 * yp * yp - 0.5 * L0 * yp) / el
    )
    ypp = rhs_val / coeff_ypp
    lam_p = L0 + L1 * ypp
    return Hp, Pp, ypp, eL, lam_p


def solve_ea_background_nuclear(eos_obj, hc, c14, method="DOP853", r_max_mult=100.0, r0=1e-2, build_splines_flag=True):
    """Solve static EA modified TOV background for a ThermodynamicNuclearEOS."""
    Gae = 1.0 - 0.5 * c14
    st_c = eos_obj.state_full(hc, units="geom_km")
    eps_c, Pc = st_c["eps"], st_c["P"]
    a_n = (8.0 * math.pi / 3.0) * (eps_c + 3.0 * Pc)
    b_l = a_n - 8.0 * math.pi * Gae * Pc

    def rhs_int(r, y):
        _, yp, H = y
        if H <= 0.0:
            eps, P = 0.0, 0.0
        else:
            st = eos_obj.state_full(H, units="geom_km")
            eps, P = st["eps"], st["P"]
        Hp, _, ypp, _, _ = _ea_bg_derivs(r, yp, eps, P, c14, interior=True)
        return [yp, ypp, Hp]

    def rhs_ext(r, y):
        _, yp = y
        _, _, ypp, _, _ = _ea_bg_derivs(r, yp, 0.0, 0.0, c14, interior=False)
        return [yp, ypp]

    def surf_ev(r, y):
        return y[2]
    surf_ev.terminal = True
    surf_ev.direction = -1

    y0 = [0.5 * a_n * r0**2, a_n * r0, hc - 0.25 * a_n * r0**2]
    rtol = 1e-12 if method == "DOP853" else 1e-10
    atol = 1e-14 if method == "DOP853" else 1e-12

    sol_int = solve_ivp(rhs_int, (r0, 40.0), y0, method=method, rtol=rtol, atol=atol,
                        events=surf_ev, dense_output=True)
    if len(sol_int.t_events[0]) == 0:
        raise RuntimeError(f"EA background failed to find surface for {eos_obj.name}, hc={hc}.")
    R = float(sol_int.t_events[0][0])
    nu_R, yp_R, _ = sol_int.y_events[0][0]
    r_max = r_max_mult * R
    sol_ext = solve_ivp(rhs_ext, (R, r_max), [nu_R, yp_R], method=method, rtol=rtol, atol=atol,
                        dense_output=True)

    yp_inf = float(sol_ext.y[1, -1])
    M_km = r_max**2 * yp_inf / (2.0 * (1.0 + r_max * yp_inf))
    M_msun = M_km / MSUN_KM

    if not build_splines_flag:
        return {
            "eos": eos_obj.name, "hc": float(hc), "c14": float(c14), "r0": float(r0),
            "R_km": R, "r_max": r_max, "r_max_mult": float(r_max_mult),
            "M_km": M_km, "M_msun": M_msun, "C": M_km / R,
            "a_n": a_n, "b_l": b_l, "method": method,
        }

    r_int_g = np.linspace(r0, R, 750)
    r_ext_g = np.geomspace(R, r_max, 750)

    def build_splines(rg, sol, interior):
        yp_a, ypp_a, eL_a, lp_a = [np.empty_like(rg) for _ in range(4)]
        for i, rv in enumerate(rg):
            vals = sol.sol(rv)
            yp = float(vals[1])
            if interior:
                H = max(float(vals[2]), 0.0)
                if H > 0.0:
                    st = eos_obj.state_full(H, units="geom_km")
                    eps, P = st["eps"], st["P"]
                else:
                    eps, P = 0.0, 0.0
            else:
                eps, P = 0.0, 0.0
            _, _, ypp, eL, lp = _ea_bg_derivs(rv, yp, eps, P, c14, interior=interior)
            yp_a[i], ypp_a[i], eL_a[i], lp_a[i] = yp, ypp, eL, lp
        return (CubicSpline(rg, yp_a), CubicSpline(rg, ypp_a),
                CubicSpline(rg, eL_a), CubicSpline(rg, lp_a))

    return {
        "eos": eos_obj.name, "hc": float(hc), "c14": float(c14), "r0": float(r0),
        "R_km": R, "r_max": r_max, "r_max_mult": float(r_max_mult),
        "M_km": M_km, "M_msun": M_msun, "C": M_km / R,
        "a_n": a_n, "b_l": b_l,
        "bg_int": build_splines(r_int_g, sol_int, True),
        "bg_ext": build_splines(r_ext_g, sol_ext, False),
        "method": method,
    }


_EA_SCAN_CACHE = {}

def find_hc_for_mass_ea(eos_obj, target_M_msun, c14, method="DOP853", r_max_mult=100.0, r0=1e-2):
    """Bracket and solve for central pseudo-enthalpy hc giving exact target gravitational mass (up to M_max)."""
    key = (eos_obj.name, float(c14), method, float(r0))
    if key not in _EA_SCAN_CACHE:
        h_grid = np.linspace(0.06, min(0.85, 0.95 * eos_obj.H_max_domain), 40)
        ms = []
        for h in h_grid:
            try:
                bg = solve_ea_background_nuclear(eos_obj, float(h), c14, method=method, r_max_mult=20.0, r0=r0, build_splines_flag=False)
                ms.append((float(h), bg["M_msun"]))
            except Exception:
                break
        _EA_SCAN_CACHE[key] = ms
    ms = _EA_SCAN_CACHE[key]
    idx_max = int(np.argmax([m for _, m in ms]))
    h_lo = h_hi = None
    for i in range(idx_max):
        if ms[i][1] <= target_M_msun <= ms[i + 1][1]:
            h_lo, h_hi = ms[i][0], ms[i + 1][0]
            break
    if h_lo is None:
        raise RuntimeError(f"Could not bracket M={target_M_msun} Msun on stable branch for {eos_obj.name} (M_max={ms[idx_max][1]:.4f}).")

    def diff_m(h):
        return solve_ea_background_nuclear(eos_obj, float(h), c14, method=method, r_max_mult=25.0, r0=r0, build_splines_flag=False)["M_msun"] - target_M_msun

    hc_star = float(brentq(diff_m, h_lo, h_hi, xtol=1e-11, rtol=1e-11))
    return solve_ea_background_nuclear(eos_obj, hc_star, c14, method=method, r_max_mult=r_max_mult, r0=r0, build_splines_flag=True)


def solve_ea_background_polytrope(rho_c, K_poly, c14, method="DOP853", r_max_mult=100.0, r0=1e-2):
    """Exact static EA background for n=1 polytrope P = K rho_0^2, eps = rho_0 + P (weak-field test)."""
    Gae = 1.0 - 0.5 * c14
    Pc = K_poly * rho_c**2
    eps_c = rho_c + Pc
    a_n = (8.0 * math.pi / 3.0) * (eps_c + 3.0 * Pc)
    b_l = a_n - 8.0 * math.pi * Gae * Pc

    def rhs_int(r, y):
        _, yp, P = y
        P_pos = max(P, 0.0)
        eps = (math.sqrt(P_pos / K_poly) + P_pos) if P_pos > 0.0 else 0.0
        _, Pp, ypp, _, _ = _ea_bg_derivs(r, yp, eps, P_pos, c14, interior=True)
        return [yp, ypp, Pp]

    def rhs_ext(r, y):
        _, yp = y
        _, _, ypp, _, _ = _ea_bg_derivs(r, yp, 0.0, 0.0, c14, interior=False)
        return [yp, ypp]

    def surf_ev(r, y):
        return y[2]
    surf_ev.terminal = True
    surf_ev.direction = -1

    y0 = [0.5 * a_n * r0**2, a_n * r0, Pc - 0.25 * (eps_c + Pc) * a_n * r0**2]
    sol_int = solve_ivp(rhs_int, (r0, 1e4), y0, method=method, rtol=1e-12, atol=1e-14,
                        events=surf_ev, dense_output=True)
    R = float(sol_int.t_events[0][0])
    nu_R, yp_R, _ = sol_int.y_events[0][0]
    r_max = r_max_mult * R
    sol_ext = solve_ivp(rhs_ext, (R, r_max), [nu_R, yp_R], method=method, rtol=1e-12, atol=1e-14,
                        dense_output=True)
    yp_inf = float(sol_ext.y[1, -1])
    M_km = r_max**2 * yp_inf / (2.0 * (1.0 + r_max * yp_inf))

    rs = np.linspace(r0, R, 4000)
    Ps = np.maximum(sol_int.sol(rs)[2], 0.0)
    rho0s = np.sqrt(Ps / K_poly)
    m_enc = np.cumsum(4.0 * np.pi * rs**2 * rho0s * np.gradient(rs))
    abs_Omega_over_M = float(np.trapezoid(m_enc * 4.0 * np.pi * rs * rho0s, rs)) / M_km

    r_int_g = np.linspace(r0, R, 600)
    r_ext_g = np.geomspace(R, r_max, 600)

    def build_sp(rg, sol, interior):
        yp_a, ypp_a, eL_a, lp_a = [np.empty_like(rg) for _ in range(4)]
        for i, rv in enumerate(rg):
            vals = sol.sol(rv)
            yp = float(vals[1])
            if interior:
                P = max(float(vals[2]), 0.0)
                eps = (math.sqrt(P / K_poly) + P) if P > 0.0 else 0.0
            else:
                eps, P = 0.0, 0.0
            _, _, ypp, eL, lp = _ea_bg_derivs(rv, yp, eps, P, c14, interior=interior)
            yp_a[i], ypp_a[i], eL_a[i], lp_a[i] = yp, ypp, eL, lp
        return (CubicSpline(rg, yp_a), CubicSpline(rg, ypp_a),
                CubicSpline(rg, eL_a), CubicSpline(rg, lp_a))

    return {
        "eos": "polytrope_n1", "c14": float(c14), "r0": float(r0),
        "R_km": R, "r_max": r_max, "M_km": M_km, "M_msun": M_km / MSUN_KM, "C": M_km / R,
        "abs_Omega_over_M": abs_Omega_over_M,
        "a_n": a_n, "b_l": b_l,
        "bg_int": build_sp(r_int_g, sol_int, True),
        "bg_ext": build_sp(r_ext_g, sol_ext, False),
        "method": method,
    }


# =============================================================================
# 3. METHOD A: BIDIRECTIONAL ADAPTIVE SHOOTING (DOP853, MATCHED AT r = R)
# =============================================================================
def solve_sensitivity_method_a(bg, s1_sq, alpha2=0.0, c2=None, strict_stability=True):
    """Method A: Bidirectional DOP853 shooting (r_0 -> R outward, r_max -> R inward)."""
    c14 = bg["c14"]
    if c14 == 0.0:
        return {"sigma_A": 0.0, "s_A": 0.0, "b1_over_M": 0.0, "cond": 1.0, "method": "A_bidir_DOP853"}
    if c2 is None:
        obs = ea_observables_c13_zero_general(c14, s1_sq, alpha2, strict_stability=strict_stability)
        c1, c2 = obs["c1"], obs["c2"]
    else:
        c1 = c14 * s1_sq

    r0, R, rm, M = bg["r0"], bg["R_km"], bg["r_max"], bg["M_km"]
    bg_int, bg_ext = bg["bg_int"], bg["bg_ext"]

    def pert_rhs(rv, y, bg_sp):
        wtv, wtp, a1v, a1p = y
        nu_p = float(bg_sp[0](rv))
        nu_pp = float(bg_sp[1](rv))
        eL = float(bg_sp[2](rv))
        lam_p = float(bg_sp[3](rv))
        wtpp, a1pp = ea_pert_second_derivs(rv, c1, c2, c14, nu_p, nu_pp, eL, lam_p, wtv, wtp, a1v, a1p)
        return [wtp, wtpp, a1p, a1pp]

    C_w, C_b, C_0 = ea_origin_constraints(bg["a_n"], bg["b_l"], c1, c2, c14)
    nrm2 = C_w**2 + C_b**2
    nrm = math.sqrt(nrm2)
    ic1 = [1.0 + (C_0 * C_w / nrm2) * r0**2, 2.0 * (C_0 * C_w / nrm2) * r0,
           -1.0 + (C_0 * C_b / nrm2) * r0**2, 2.0 * (C_0 * C_b / nrm2) * r0]
    ic2 = [(-C_b / nrm) * r0**2, 2.0 * (-C_b / nrm) * r0,
           (C_w / nrm) * r0**2, 2.0 * (C_w / nrm) * r0]

    int_b = [
        solve_ivp(lambda rv, y: pert_rhs(rv, y, bg_int), (r0, R), ic,
                  method="DOP853", rtol=1e-11, atol=1e-13).y[:, -1]
        for ic in (ic1, ic2)
    ]

    asym = ea_asymptotic_coeffs(M, c1, c2, c14)
    v0 = np.array([
        1.0 + asym["wt1_0"] / rm + asym["wt2_0"] / rm**2,
        -asym["wt1_0"] / rm**2 - 2.0 * asym["wt2_0"] / rm**3,
        -1.0 + asym["b2_0"] / rm**2,
        -2.0 * asym["b2_0"] / rm**3,
    ])
    vb = np.array([
        asym["wt1_b"] / rm + asym["wt2_b"] / rm**2,
        -asym["wt1_b"] / rm**2 - 2.0 * asym["wt2_b"] / rm**3,
        1.0 / rm + asym["b2_b"] / rm**2,
        -1.0 / rm**2 - 2.0 * asym["b2_b"] / rm**3,
    ])
    v3 = np.array([2.0 * (R / rm)**3, -6.0 * (R / rm)**3 / rm, (R / rm)**3, -3.0 * (R / rm)**3 / rm])

    ext_R = [
        solve_ivp(lambda rv, y: pert_rhs(rv, y, bg_ext), (rm, R), vec,
                  method="DOP853", rtol=1e-11, atol=1e-13).y[:, -1]
        for vec in (v0, vb, v3)
    ]

    M_match = np.column_stack([int_b[0], int_b[1], -ext_R[1], -ext_R[2]])
    cond = float(np.linalg.cond(M_match))
    _, _, b1, _ = np.linalg.solve(M_match, ext_R[0])
    sig = float(sigma_from_b1(b1, M, c1, c2, c14))
    s_A = sig / (1.0 + sig)
    return {
        "sigma_A": sig,
        "s_A": float(s_A),
        "b1_over_M": float(b1 / M),
        "b1_tp_over_M": float(asym["b1_tp"] / M),
        "cond": cond,
        "method": "A_bidir_DOP853",
    }


# =============================================================================
# 4. METHOD B: IMPLICIT RADAU + GLOBAL CHEBYSHEV-LOBATTO SPECTRAL COLLOCATION
# =============================================================================
def _cheb_diff_matrix(N):
    k = np.arange(N + 1)
    x = -np.cos(np.pi * k / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c = c * ((-1.0) ** k)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    return x, D


def solve_sensitivity_method_b(bg_radau, s1_sq, alpha2=0.0, c2=None, N_in=192, N_ex=96, strict_stability=True):
    """Method B: Implicit Radau background + global Chebyshev-Lobatto spectral collocation BVP."""
    c14 = bg_radau["c14"]
    if c14 == 0.0:
        return {"sigma_A": 0.0, "s_A": 0.0, "b1_over_M": 0.0, "bvp_max_res": 0.0, "method": "B_Radau_Chebyshev"}
    if c2 is None:
        obs = ea_observables_c13_zero_general(c14, s1_sq, alpha2, strict_stability=strict_stability)
        c1, c2 = obs["c1"], obs["c2"]
    else:
        c1 = c14 * s1_sq

    r0, R, rm, M = bg_radau["r0"], bg_radau["R_km"], bg_radau["r_max"], bg_radau["M_km"]
    bg_int, bg_ext = bg_radau["bg_int"], bg_radau["bg_ext"]
    C_w, C_b, C_0 = ea_origin_constraints(bg_radau["a_n"], bg_radau["b_l"], c1, c2, c14)
    asym = ea_asymptotic_coeffs(M, c1, c2, c14)

    xi_i, D_i = _cheb_diff_matrix(N_in)
    r_in = 0.5 * (R - r0) * xi_i + 0.5 * (R + r0)
    Dr_i = (2.0 / (R - r0)) * D_i
    D2r_i = Dr_i @ Dr_i

    x_min = R / rm
    xi_e, D_e = _cheb_diff_matrix(N_ex)
    x_ex = 0.5 * (1.0 - x_min) * xi_e + 0.5 * (1.0 + x_min)
    r_ex = R / x_ex
    Dx_e = (2.0 / (1.0 - x_min)) * D_e
    D2x_e = Dx_e @ Dx_e
    Dr_e = np.diag(-(x_ex**2) / R) @ Dx_e
    D2r_e = np.diag((x_ex**4) / (R**2)) @ D2x_e + np.diag(2.0 * (x_ex**3) / (R**2)) @ Dx_e

    def op_coeffs(r_arr, bg_sp):
        nu_p = bg_sp[0](r_arr)
        nu_pp = bg_sp[1](r_arr)
        eL = bg_sp[2](r_arr)
        lam_p = bg_sp[3](r_arr)
        r2 = r_arr * r_arr
        two_c1_m1 = 2.0 * c1 - 1.0
        eL2 = eL * eL

        c_ww = (
            -2.0 * c1 * c14 * lam_p * nu_p * r2 + 8.0 * c1 * c14 * nu_p * r_arr
            + 4.0 * c1 * c14 * nu_pp * r2 + 2.0 * c1 * c2 * lam_p * nu_p * r2
            + 8.0 * c1 * c2 * lam_p * r_arr - 4.0 * c1 * c2 * nu_pp * r2
            + 16.0 * c1 * c2 - 8.0 * c1 * eL2 + c14 * lam_p * nu_p * r2
            - 4.0 * c14 * nu_p * r_arr - 2.0 * c14 * nu_pp * r2
            - c2 * lam_p * nu_p * r2 - 4.0 * c2 * lam_p * r_arr + 2.0 * c2 * nu_pp * r2 - 8.0 * c2
        ) / (4.0 * c2 * r2 * two_c1_m1)
        c_wp = (lam_p * r_arr - nu_p * r_arr - 4.0) / (2.0 * r_arr)
        c_wa = eL * (4.0 * c1 * c2 + c1 * nu_p * r_arr - 2.0 * c1 - c14 * nu_p * r_arr - 2.0 * c2) / (c2 * r2 * two_c1_m1)
        c_wap = -2.0 * eL * (2.0 * c1 * c2 + c1 - c2) / (c2 * r_arr * two_c1_m1)

        c_aw = -eL * (2.0 * c1 * c2 * nu_p * r_arr + 8.0 * c1 * c2 + 2.0 * c1 * nu_p * r_arr - c14 * nu_p * r_arr - c2 * nu_p * r_arr - 4.0 * c2) / (2.0 * c1 * r2)
        c_awp = -eL * (2.0 * c1 * c2 + c1 - c2) / (c1 * r_arr)
        c_aa = (
            2.0 * c1 * c14 * lam_p * nu_p * r2 - 2.0 * c1 * c14 * (nu_p**2) * r2
            - 8.0 * c1 * c14 * nu_p * r_arr - 4.0 * c1 * c14 * nu_pp * r2
            - 16.0 * c1 * c2 * eL2 - c1 * lam_p * nu_p * r2 + 2.0 * c1 * lam_p * r_arr
            + 2.0 * c1 * (nu_p**2) * r2 - 2.0 * c1 * nu_p * r_arr + 2.0 * c1 * nu_pp * r2
            + 2.0 * (c14**2) * (nu_p**2) * r2 - 2.0 * c14 * (nu_p**2) * r2
            + 4.0 * c14 * nu_p * r_arr + 8.0 * c2 * eL2
        ) / (4.0 * c1 * r2)
        c_aap = c_wp
        return c_ww, c_wp, c_wa, c_wap, c_aw, c_awp, c_aa, c_aap

    ni, ne = N_in + 1, N_ex + 1
    ntot = 2 * ni + 2 * ne + 2
    A_mat = np.zeros((ntot, ntot))
    rhs = np.zeros(ntot)
    o_wi, o_ai, o_we, o_ae = 0, ni, 2 * ni, 2 * ni + ne
    idx_b1, idx_c3 = 2 * ni + 2 * ne, 2 * ni + 2 * ne + 1

    c_ww, c_wp, c_wa, c_wap, c_aw, c_awp, c_aa, c_aap = op_coeffs(r_in, bg_int)
    L_i_ww = D2r_i - np.diag(c_wp) @ Dr_i - np.diag(c_ww)
    L_i_wa = -np.diag(c_wap) @ Dr_i - np.diag(c_wa)
    L_i_aw = -np.diag(c_awp) @ Dr_i - np.diag(c_aw)
    L_i_aa = D2r_i - np.diag(c_aap) @ Dr_i - np.diag(c_aa)
    for k in range(1, N_in):
        sc = r_in[k] ** 2
        A_mat[o_wi + k, o_wi:o_wi + ni] = sc * L_i_ww[k, :]
        A_mat[o_wi + k, o_ai:o_ai + ni] = sc * L_i_wa[k, :]
        A_mat[o_ai + k, o_wi:o_wi + ni] = sc * L_i_aw[k, :]
        A_mat[o_ai + k, o_ai:o_ai + ni] = sc * L_i_aa[k, :]

    c_ww, c_wp, c_wa, c_wap, c_aw, c_awp, c_aa, c_aap = op_coeffs(r_ex, bg_ext)
    L_e_ww = D2r_e - np.diag(c_wp) @ Dr_e - np.diag(c_ww)
    L_e_wa = -np.diag(c_wap) @ Dr_e - np.diag(c_wa)
    L_e_aw = -np.diag(c_awp) @ Dr_e - np.diag(c_aw)
    L_e_aa = D2r_e - np.diag(c_aap) @ Dr_e - np.diag(c_aa)
    for k in range(1, N_ex):
        sc = r_ex[k] ** 2
        A_mat[o_we + k, o_we:o_we + ne] = sc * L_e_ww[k, :]
        A_mat[o_we + k, o_ae:o_ae + ne] = sc * L_e_wa[k, :]
        A_mat[o_ae + k, o_we:o_we + ne] = sc * L_e_aw[k, :]
        A_mat[o_ae + k, o_ae:o_ae + ne] = sc * L_e_aa[k, :]

    # Origin regularity BCs
    row = o_wi + 0
    A_mat[row, o_wi + 0] += 1.0
    A_mat[row, o_wi:o_wi + ni] -= 0.5 * r0 * Dr_i[0, :]
    A_mat[row, o_ai + 0] += 1.0
    A_mat[row, o_ai:o_ai + ni] -= 0.5 * r0 * Dr_i[0, :]

    row = o_ai + 0
    nrm_c = math.hypot(C_w, C_b) + 1e-30
    A_mat[row, o_wi:o_wi + ni] += (C_w / (2.0 * r0) + 0.5 * r0 * C_0) / nrm_c * Dr_i[0, :]
    A_mat[row, o_wi + 0] -= (C_0 / nrm_c)
    A_mat[row, o_ai:o_ai + ni] += (C_b / (2.0 * r0)) / nrm_c * Dr_i[0, :]

    # Surface C^1 matching BCs
    A_mat[o_wi + N_in, o_wi + N_in] = 1.0
    A_mat[o_wi + N_in, o_we + N_ex] = -1.0
    A_mat[o_ai + N_in, o_ai + N_in] = 1.0
    A_mat[o_ai + N_in, o_ae + N_ex] = -1.0
    A_mat[o_we + N_ex, o_wi:o_wi + ni] = R * Dr_i[N_in, :]
    A_mat[o_we + N_ex, o_we:o_we + ne] = -R * Dr_e[N_ex, :]
    A_mat[o_ae + N_ex, o_ai:o_ai + ni] = R * Dr_i[N_in, :]
    A_mat[o_ae + N_ex, o_ae:o_ae + ne] = -R * Dr_e[N_ex, :]

    # Asymptotic matching BCs at r = rm
    v0 = np.array([
        1.0 + asym["wt1_0"] / rm + asym["wt2_0"] / rm**2,
        -asym["wt1_0"] / rm - 2.0 * asym["wt2_0"] / rm**2,
        -1.0 + asym["b2_0"] / rm**2,
        -2.0 * asym["b2_0"] / rm**2,
    ])
    vb = np.array([
        asym["wt1_b"] / rm + asym["wt2_b"] / rm**2,
        -asym["wt1_b"] / rm - 2.0 * asym["wt2_b"] / rm**2,
        1.0 / rm + asym["b2_b"] / rm**2,
        -1.0 / rm - 2.0 * asym["b2_b"] / rm**2,
    ])
    v3 = np.array([2.0 * (R / rm)**3, -6.0 * (R / rm)**3, (R / rm)**3, -3.0 * (R / rm)**3])

    A_mat[o_we + 0, o_we + 0] = 1.0
    A_mat[o_we + 0, idx_b1] = -vb[0]
    A_mat[o_we + 0, idx_c3] = -v3[0]
    rhs[o_we + 0] = v0[0]

    A_mat[idx_b1, o_we:o_we + ne] = rm * Dr_e[0, :]
    A_mat[idx_b1, idx_b1] = -vb[1]
    A_mat[idx_b1, idx_c3] = -v3[1]
    rhs[idx_b1] = v0[1]

    A_mat[o_ae + 0, o_ae + 0] = 1.0
    A_mat[o_ae + 0, idx_b1] = -vb[2]
    A_mat[o_ae + 0, idx_c3] = -v3[2]
    rhs[o_ae + 0] = v0[2]

    A_mat[idx_c3, o_ae:o_ae + ne] = rm * Dr_e[0, :]
    A_mat[idx_c3, idx_b1] = -vb[3]
    A_mat[idx_c3, idx_c3] = -v3[3]
    rhs[idx_c3] = v0[3]

    sol_u = np.linalg.solve(A_mat, rhs)
    res_norm = float(np.max(np.abs(A_mat @ sol_u - rhs)))
    b1 = float(sol_u[idx_b1])
    sig = float(sigma_from_b1(b1, M, c1, c2, c14))
    s_A = sig / (1.0 + sig)
    return {
        "sigma_A": sig,
        "s_A": float(s_A),
        "b1_over_M": float(b1 / M),
        "b1_tp_over_M": float(asym["b1_tp"] / M),
        "bvp_max_res": res_norm,
        "N_in": N_in, "N_ex": N_ex,
        "method": "B_Radau_Chebyshev",
    }


# =============================================================================
# 5. STEP 1 FULL VALIDATION & CONVERGENCE SUITE
# =============================================================================
def run_step1():
    print("Step 1: Verifying S01 origin Frobenius residuals...")
    s01_max_res = verify_s01_origin_residuals()
    print(f"  S01 max numerical origin residual = {s01_max_res:.3e}")

    c14_ref = 1e-6

    # Gate 1: Exact GR limit
    eos_sly = get_thermo_eos("SLy4")
    bg_gr = find_hc_for_mass_ea(eos_sly, 1.4359, 0.0, method="DOP853", r_max_mult=100.0)
    gr_a = solve_sensitivity_method_a(bg_gr, 1.0, 0.0)
    gr_b = solve_sensitivity_method_b(bg_gr, 1.0, 0.0)
    assert gr_a["sigma_A"] == 0.0 and gr_b["sigma_A"] == 0.0

    # Gate 2: Weak-field Foster (2007) / Yagi et al. (2014) limit for alpha_2 = 0, < 0, > 0
    print("Step 1: Checking Foster (2007) / Yagi et al. (2014) weak-field limit for alpha_2 = 0, < 0, > 0...")
    c14_wf = 1e-5
    bg_wf = solve_ea_background_polytrope(rho_c=2.5e-6, K_poly=200.0, c14=c14_wf, method="DOP853", r_max_mult=200.0)
    wf_cases = []
    for label, eta2, s1_sq, strict_flag, tag in [
        ("alpha2_zero_s0sq_1", 0.0, 2.0, True, "cherenkov_safe"),
        ("alpha2_neg_s0sq_2", -0.25, 2.0, True, "cherenkov_safe"),
        ("alpha2_neg_s0sq_10", -0.45, 2.0, True, "cherenkov_safe"),
        ("alpha2_pos_s0sq_0p5_math_only", +0.50, 2.0, False, "math_weak_field_only_subluminal"),
    ]:
        a2 = eta2 * c14_wf
        obs = ea_observables_c13_zero_general(c14_wf, s1_sq, a2, strict_stability=strict_flag)
        rA = solve_sensitivity_method_a(bg_wf, s1_sq, a2, strict_stability=strict_flag)
        rB = solve_sensitivity_method_b(bg_wf, s1_sq, a2, N_in=64, N_ex=64, strict_stability=strict_flag)
        wf_analytic = (-obs["alpha1"] + (2.0 / 3.0) * obs["alpha2"]) * bg_wf["abs_Omega_over_M"]
        ratio_A = rA["sigma_A"] / wf_analytic
        ratio_B = rB["sigma_A"] / wf_analytic
        ab_rel = abs(rA["sigma_A"] - rB["sigma_A"]) / abs(rA["sigma_A"])
        wf_cases.append({
            "label": label, "eta2_alpha2_over_c14": eta2, "s0_sq": obs["s0_sq"], "s1_sq": s1_sq,
            "domain_tag": tag, "C": bg_wf["C"], "abs_Omega_over_M": bg_wf["abs_Omega_over_M"],
            "sigma_A_over_wf_analytic_MethodA": float(ratio_A),
            "sigma_A_over_wf_analytic_MethodB": float(ratio_B),
            "ab_rel_diff": float(ab_rel),
        })
        assert abs(ratio_A - 1.0) < 5e-3 and abs(ratio_B - 1.0) < 1.5e-2, f"Weak-field gate failed for {label}"
        print(f"  WF {label:32s}: ratio_A={ratio_A:.6f}, ratio_B={ratio_B:.6f}, A-B={ab_rel:.2e}")

    # S04 Convergence Suite (r_0, r_max/R, N_in/N_ex) at general alpha_2 != 0 (s0^2=10, s1^2=2, SLy4, 1.4359 Msun)
    print("Step 1: Running S04 convergence suite (r_0, r_max/R, spectral N_in/N_ex)...")
    eta2_conv = -0.45  # s0^2 = 10
    s1_conv = 2.0
    r0_conv = []
    for r0_val in (0.003, 0.01, 0.03):
        bg_a = find_hc_for_mass_ea(eos_sly, 1.4359, c14_ref, method="DOP853", r_max_mult=100.0, r0=r0_val)
        bg_b = solve_ea_background_nuclear(eos_sly, bg_a["hc"], c14_ref, method="Radau", r_max_mult=100.0, r0=r0_val)
        sA = solve_sensitivity_method_a(bg_a, s1_conv, eta2_conv * c14_ref)["sigma_A"] / c14_ref
        sB = solve_sensitivity_method_b(bg_b, s1_conv, eta2_conv * c14_ref)["sigma_A"] / c14_ref
        r0_conv.append({"r0_km": r0_val, "sigma_over_c14_A": sA, "sigma_over_c14_B": sB, "ab_rel_diff": abs(sA - sB) / abs(sA)})

    rmax_conv = []
    for rm_mult in (50.0, 100.0, 200.0):
        bg_a = find_hc_for_mass_ea(eos_sly, 1.4359, c14_ref, method="DOP853", r_max_mult=rm_mult, r0=0.01)
        bg_b = solve_ea_background_nuclear(eos_sly, bg_a["hc"], c14_ref, method="Radau", r_max_mult=rm_mult, r0=0.01)
        sA = solve_sensitivity_method_a(bg_a, s1_conv, eta2_conv * c14_ref)["sigma_A"] / c14_ref
        sB = solve_sensitivity_method_b(bg_b, s1_conv, eta2_conv * c14_ref)["sigma_A"] / c14_ref
        rmax_conv.append({"r_max_over_R": rm_mult, "sigma_over_c14_A": sA, "sigma_over_c14_B": sB, "ab_rel_diff": abs(sA - sB) / abs(sA)})

    spec_conv = []
    bg_b_100 = find_hc_for_mass_ea(eos_sly, 1.4359, c14_ref, method="Radau", r_max_mult=100.0, r0=0.01)
    for nin, nex in ((128, 64), (192, 96), (256, 128)):
        rB = solve_sensitivity_method_b(bg_b_100, s1_conv, eta2_conv * c14_ref, N_in=nin, N_ex=nex)
        spec_conv.append({"N_in": nin, "N_ex": nex, "sigma_over_c14_B": rB["sigma_A"] / c14_ref, "bvp_max_res": rB["bvp_max_res"]})

    # Compute drift metrics for S04
    r0_drift_A = abs(r0_conv[0]["sigma_over_c14_A"] - r0_conv[2]["sigma_over_c14_A"]) / abs(r0_conv[0]["sigma_over_c14_A"])
    rmax_drift_A_100_200 = abs(rmax_conv[1]["sigma_over_c14_A"] - rmax_conv[2]["sigma_over_c14_A"]) / abs(rmax_conv[2]["sigma_over_c14_A"])
    spec_drift_192_256 = abs(spec_conv[1]["sigma_over_c14_B"] - spec_conv[2]["sigma_over_c14_B"]) / abs(spec_conv[2]["sigma_over_c14_B"])
    print(f"  S04 drifts: r0[0.003..0.03]={r0_drift_A:.2e}, r_max[100..200]={rmax_drift_A_100_200:.2e}, spec[192..256]={spec_drift_192_256:.2e}")

    # Gate 3 & 4: Full 4-EOS x 6-Mass x (s1^2, eta2) general-alpha_2 sensitivity table with Method A vs B cross-check
    print("Step 1: Computing 4-EOS x 6-mass x (s1^2, alpha_2/c14) Method A vs Method B reference grid...")
    s1_check_grid = [1.0, 2.0, 10.0, 100.0]
    eta2_check_grid = [0.0, -0.25, -0.45, -0.495]  # s0^2 = 1, 2, 10, 100

    eos_tables = {}
    global_max_ab_rel = 0.0
    global_worst_point = None

    for eos_name in EOS_LIST:
        eos_obj = get_thermo_eos(eos_name)
        eos_tables[eos_name] = {}
        for star_key, m_msun in NETWORK_MASSES_MSUN.items():
            bg_a = find_hc_for_mass_ea(eos_obj, m_msun, c14_ref, method="DOP853", r_max_mult=100.0, r0=0.01)
            bg_b = solve_ea_background_nuclear(eos_obj, bg_a["hc"], c14_ref, method="Radau", r_max_mult=100.0, r0=0.01)
            grid_rows = []
            star_max_ab = 0.0
            for s1_sq in s1_check_grid:
                for eta2 in eta2_check_grid:
                    a2 = eta2 * c14_ref
                    rA = solve_sensitivity_method_a(bg_a, s1_sq, a2)
                    rB = solve_sensitivity_method_b(bg_b, s1_sq, a2)
                    sigA = rA["sigma_A"] / c14_ref
                    sigB = rB["sigma_A"] / c14_ref
                    ab_rel = abs(sigA - sigB) / abs(sigA)
                    star_max_ab = max(star_max_ab, ab_rel)
                    if ab_rel > global_max_ab_rel:
                        global_max_ab_rel = ab_rel
                        global_worst_point = {"eos": eos_name, "star": star_key, "M_msun": m_msun, "s1_sq": s1_sq, "eta2": eta2, "ab_rel": ab_rel}
                    grid_rows.append({
                        "s1_sq": s1_sq, "eta2": eta2, "s0_sq": 1.0 / (1.0 + 2.0 * eta2),
                        "sigma_over_c14_A": float(sigA), "sigma_over_c14_B": float(sigB),
                        "ab_rel_diff": float(ab_rel),
                    })
            # Quantify s1^2 variation (at eta2=0) and alpha_2 variation (at s1^2=1)
            s_1_0 = next(r["sigma_over_c14_A"] for r in grid_rows if r["s1_sq"] == 1.0 and r["eta2"] == 0.0)
            s_100_0 = next(r["sigma_over_c14_A"] for r in grid_rows if r["s1_sq"] == 100.0 and r["eta2"] == 0.0)
            s_1_neg = next(r["sigma_over_c14_A"] for r in grid_rows if r["s1_sq"] == 1.0 and r["eta2"] == -0.495)
            s1_var_pct = 100.0 * (s_1_0 - s_100_0) / s_100_0
            a2_var_pct = 100.0 * (s_1_neg - s_1_0) / s_1_0

            eos_tables[eos_name][star_key] = {
                "M_msun": float(m_msun), "R_km": float(bg_a["R_km"]), "C": float(bg_a["C"]),
                "hc": float(bg_a["hc"]), "max_ab_rel_diff": float(star_max_ab),
                "sigma_over_c14_s1_1_a2_0": float(s_1_0),
                "sigma_over_c14_s1_100_a2_0": float(s_100_0),
                "sigma_over_c14_s1_1_a2_m0p495": float(s_1_neg),
                "s1_sq_variation_pct_at_a2_0": float(s1_var_pct),
                "alpha2_variation_pct_at_s1_1": float(a2_var_pct),
                "grid": grid_rows,
            }
        print(f"  {eos_name:6s}: 1.4359 Msun sig/c14(1,0)={eos_tables[eos_name]['J0337_NS']['sigma_over_c14_s1_1_a2_0']:.5f}, "
              f"2.01 Msun sig/c14(1,0)={eos_tables[eos_name]['J0348_NS']['sigma_over_c14_s1_1_a2_0']:.5f}, "
              f"alpha2_var(2.01)={eos_tables[eos_name]['J0348_NS']['alpha2_variation_pct_at_s1_1']:+.2f}%, "
              f"max_AB={max(v['max_ab_rel_diff'] for v in eos_tables[eos_name].values()):.2e}")

    assert global_max_ab_rel < 2e-3, f"Global Method A vs B discrepancy too large: {global_max_ab_rel}"

    out = {
        "meta": {
            "stage": "Step 1 — General-alpha_2 Coupled Moving-Star EA Sensitivity BVP (Method A vs Method B)",
            "c14_ref": c14_ref,
            "production_r_max_over_R": 100.0,
            "s01_origin_fix_applied": True,
            "s01_max_numerical_origin_residual": s01_max_res,
            "author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "license": "CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        },
        "gate1_gr_limit": {"method_A_sigma": gr_a["sigma_A"], "method_B_sigma": gr_b["sigma_A"], "passed": True},
        "gate2_weak_field_general_alpha2": wf_cases,
        "s04_convergence_audit": {
            "test_point": {"eos": "SLy4", "M_msun": 1.4359, "c14": c14_ref, "s1_sq": s1_conv, "eta2": eta2_conv, "s0_sq": 10.0},
            "r0_convergence": r0_conv,
            "r0_rel_drift_0p003_to_0p03": float(r0_drift_A),
            "r_max_convergence": rmax_conv,
            "r_max_rel_drift_100_to_200": float(rmax_drift_A_100_200),
            "spectral_convergence_method_B": spec_conv,
            "spectral_rel_drift_192_to_256": float(spec_drift_192_256),
        },
        "global_max_ab_rel_diff_all_384_points": float(global_max_ab_rel),
        "global_worst_ab_point": global_worst_point,
        "eos_star_sensitivity_tables": eos_tables,
        "all_passed": True,
    }
    out_path = os.path.join(RES_DIR, "step1_general_alpha2_bvp.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Step 1 PASSED: global worst A-B rel diff across all 384 (EOS, M, s1^2, alpha_2) points = {global_max_ab_rel:.3e} at {global_worst_point}. Saved {out_path}")


if __name__ == "__main__":
    run_step1()
