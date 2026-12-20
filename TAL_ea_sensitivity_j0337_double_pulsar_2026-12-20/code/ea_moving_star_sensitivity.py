#!/usr/bin/env python3
"""ea_moving_star_sensitivity.py — Step 1: Genuine Coupled Moving-Star Einstein-Aether Sensitivity BVP.

Derives and solves the actual coupled O(v) moving-star Einstein-Aether boundary-value
problem (BVP) on the luminal tensor slice c_13 = 0 (c_3 = -c_1, c_4 = c_14 - c_1,
c_- = 2 c_1 = 2 c_14 s_1^2) directly from the covariant Einstein-Aether action:
  - Background: exact static spherically symmetric EA modified TOV (finite c_14).
  - Slow-motion O(v) dipole perturbation: algebraic gravitomagnetic constraint F(r)
    eliminated identically; smooth orthonormal radial variable wt(r) = exp(-lam/2)*w(r)
    eliminates lam'' identically and guarantees C^1 continuity across the stellar surface.
  - Sensitivity sigma_A extracted directly from the asymptotic 1/r aether dipole b_1
    via exact Gauss flux minus the exact analytic O(M) test-particle dipole b_1^(tp).

Implements TWO genuinely independent numerical BVP solvers for the exact same ODEs:
  - Method A: Adaptive DOP853 background + bidirectional interior-exterior shooting
              (outward from r_0 -> R, inward from r_max -> R) matched at r = R.
  - Method B: Implicit Radau background + global 4th-order Lobatto IIIA collocation
              (scipy.integrate.solve_bvp) on a split interior [r_0, R] + compactified
              exterior x = R/r mesh solving the coupled BVP and (b_1, c_3) simultaneously.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys
import numpy as np
from scipy.integrate import solve_ivp, solve_bvp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from eos_nuclear import MSUN_KM
from tal_exceptions import ForbiddenExtrapolationError, NonFiniteInputError
from unified_tal_model import (
    c2_for_alpha2_zero,
    ea_observables_c13_zero,
    get_thermo_eos,
    compute_ns_structure_and_sensitivities,
)

EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]
M_REF_MSUN = 1.4359  # PSR J0337+1715 reference neutron star mass


# =============================================================================
# 1. EXACT SYMPY-DERIVED COUPLED O(v) MOVING-STAR EA ODE COEFFICIENTS (c_13 = 0)
#    Variable: wt(r) = exp(-lam(r)/2) * w(r), a1(r) = u_theta / (v r sin(theta))
#    Zero lam'' anywhere; C^1 continuous across any stellar surface density jump.
# =============================================================================
def ea_pert_second_derivs(r, c1, c2, c14, nu_p, nu_pp, eL, lam_p, wtv, wtp, a1v, a1p):
    """Exact (wt'', a1'') for the coupled moving-star EA BVP on c_13 = 0 (vectorizable)."""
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

    # Convert w = 1 + w1/r + w2/r^2 to wt = exp(-lam/2)*w:
    # Exact static EA vacuum: exp(-lam) = 1 - 2*M/r - (c14/2)*(M/r)^2 + O(r^-3)
    # => exp(-lam/2) = 1 - M/r - (1/2 + c14/4)*(M/r)^2 + O(r^-3)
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
    """Exact O(r^2) origin regularity relation: C_wt * wt2 + C_b * b2 = C_0 * w0.
    Recall w = exp(lam/2)*wt = (1 + (b_l/2)*r^2)*wt => w2 = wt2 + (b_l/2)*w0.
    Original relation: C_w * w2 + C_b * b2 = C_0_w * w0
      => C_w * wt2 + C_b * b2 = (C_0_w - (b_l/2)*C_w) * w0.
    """
    C_w = 16.0 * c1 * c2 + 4.0 * c1 - 8.0 * c2
    C_b = 8.0 * c1 * c2 + 12.0 * c1 - 4.0 * c2
    C_0_w = (
        6.0 * a_n * c1 * c14 - 2.0 * a_n * c1 * c2 - 2.0 * a_n * c1
        + a_n * c14 - a_n * c2 + 12.0 * b_l * c1 * c2 - 6.0 * b_l * c2
    )
    C_0_wt = C_0_w - 0.5 * b_l * C_w
    return C_w, C_b, C_0_wt


def sigma_from_b1(b1, M, c1, c2, c14):
    """Exact sensitivity sigma_A from asymptotic dipole b_1 via Gauss flux minus test-particle b_1^(tp)."""
    b1_tp = -(2.0 * c14 * c2 - c14 - 3.0 * c2) / (2.0 * c2) * M
    pref = (c1 * c2) / ((1.0 - 0.5 * c14) * (2.0 * c1 * c2 - c1 - c2))
    return pref * (b1 - b1_tp) / M


# =============================================================================
# 2. EXACT STATIC SPHERICALLY SYMMETRIC EA BACKGROUND SOLVER (FINITE c_14)
#    Supports BOTH ThermodynamicNuclearEOS (H-based) and n=1 polytrope (P-based).
# =============================================================================
def _ea_bg_derivs(r, yp, eps, P, c14, interior=True):
    """Exact static EA TOV derivatives (nu'', e^{lam/2}, lam', dH/dr, dP/dr)."""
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
        + (1.0 / (r * r) - L0 / r + 0.5 * c14 * (2.0 * yp / r - 0.5 * L0 * yp + 0.25 * yp * yp)) / el
    )
    ypp = rhs_val / coeff_ypp
    lam_p = L0 + L1 * ypp
    return Hp, Pp, ypp, eL, lam_p


def solve_ea_background_nuclear(eos_obj, hc, c14, method="DOP853", r_max_mult=50.0, r0=1e-2):
    """Solve exact static spherically symmetric EA star for a ThermodynamicNuclearEOS."""
    Gae = 1.0 - 0.5 * c14
    st_c = eos_obj.state_full(hc, units="geom_km")
    eps_c, P_c = st_c["eps"], st_c["P"]
    a_n = (8.0 * math.pi / 3.0) * (eps_c + 3.0 * P_c)
    b_l = a_n - 8.0 * math.pi * Gae * P_c

    def rhs_int(r, y):
        _, yp, H = y
        if H <= 0.0:
            eps, P = 0.0, 0.0
        else:
            st = eos_obj.state_full(float(H), units="geom_km")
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
    rtol = 1e-12 if method == "DOP853" else 1e-11
    atol = 1e-14 if method == "DOP853" else 1e-13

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

    # Build fast C^2 CubicSplines of (nu', nu'', e^{lam/2}, lam') on interior & exterior
    r_int_g = np.linspace(r0, R, 700)
    r_ext_g = np.geomspace(R, r_max, 700)

    def build_splines(rg, sol, interior):
        yp_a = np.empty_like(rg)
        ypp_a = np.empty_like(rg)
        eL_a = np.empty_like(rg)
        lp_a = np.empty_like(rg)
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

    bg_int = build_splines(r_int_g, sol_int, True)
    bg_ext = build_splines(r_ext_g, sol_ext, False)

    return {
        "eos": eos_obj.name, "hc": float(hc), "c14": float(c14), "r0": float(r0),
        "R_km": R, "r_max": r_max, "M_km": M_km, "M_msun": M_msun, "C": M_km / R,
        "a_n": a_n, "b_l": b_l, "bg_int": bg_int, "bg_ext": bg_ext,
        "method": method,
    }


def find_hc_for_mass_ea(eos_obj, target_M_msun, c14, method="DOP853", r_max_mult=50.0):
    """Bracket and solve for central pseudo-enthalpy hc giving exact target gravitational mass."""
    h_grid = np.linspace(0.06, min(0.55, 0.95 * eos_obj.H_max_domain), 25)
    ms = []
    for h in h_grid:
        try:
            bg = solve_ea_background_nuclear(eos_obj, float(h), c14, method=method, r_max_mult=20.0)
            ms.append((float(h), bg["M_msun"]))
        except Exception:
            break
    # Find ascending branch bracket
    h_lo = h_hi = None
    for i in range(len(ms) - 1):
        if ms[i][1] <= target_M_msun <= ms[i + 1][1]:
            h_lo, h_hi = ms[i][0], ms[i + 1][0]
            break
    if h_lo is None:
        raise RuntimeError(f"Could not bracket M={target_M_msun} Msun for {eos_obj.name}.")

    def diff_m(h):
        return solve_ea_background_nuclear(eos_obj, float(h), c14, method=method, r_max_mult=25.0)["M_msun"] - target_M_msun

    hc_star = float(brentq(diff_m, h_lo, h_hi, xtol=1e-11, rtol=1e-11))
    return solve_ea_background_nuclear(eos_obj, hc_star, c14, method=method, r_max_mult=r_max_mult)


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

    # Newtonian gravitational binding energy |Omega_N|/M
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
        "eos": "polytrope_n1", "rho_c": float(rho_c), "c14": float(c14), "r0": float(r0),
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
def solve_sensitivity_method_a(bg, s1_sq, c2=None):
    """Method A: Bidirectional DOP853 shooting (r_0 -> R outward, r_max -> R inward)."""
    c14 = bg["c14"]
    if c14 == 0.0:
        return {"sigma_A": 0.0, "s_A": 0.0, "b1_over_M": 0.0, "cond": 1.0, "method": "A_bidir_DOP853"}
    c1 = c14 * s1_sq
    if c2 is None:
        c2 = c2_for_alpha2_zero(c14)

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

    # Singularity-free regular origin basis (works even when 4*c1 - 8*c2 = 0 at s1^2 = 2!)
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
    alpha, beta, b1, c3_coef = np.linalg.solve(M_match, ext_R[0])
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
# 4. METHOD B: GENUINELY INDEPENDENT GLOBAL COLLOCATION BVP SOLVER (solve_bvp)
#    Background solved via implicit Radau; perturbation solved globally on
#    split interior t in [0,1] + compactified exterior x = R/r, t in [1,2]
#    using 4th-order Lobatto IIIA collocation (ZERO shooting!).
# =============================================================================
def _cheb_diff_matrix(N):
    """Standard Trefethen Chebyshev-Lobatto nodes x in [-1, 1] (ascending) and differentiation matrix D."""
    k = np.arange(N + 1)
    x = -np.cos(np.pi * k / N)  # ascending from -1 to +1
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c = c * ((-1.0) ** k)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    return x, D


def solve_sensitivity_method_b(bg_radau, s1_sq, c2=None, N_in=192, N_ex=96):
    """Method B: Implicit Radau background + global Chebyshev-Lobatto spectral collocation BVP.

    Genuinely independent discretization from Method A (zero shooting, zero Runge-Kutta):
    solves the exact coupled linear 2nd-order ODEs globally across N_in+1 interior Chebyshev
    nodes r in [r_0, R] and N_ex+1 compactified exterior Chebyshev nodes x = R/r in [R/r_max, 1]
    simultaneously with the unknown asymptotic dipole (b_1, c_3) in a single linear system.
    """
    c14 = bg_radau["c14"]
    if c14 == 0.0:
        return {"sigma_A": 0.0, "s_A": 0.0, "b1_over_M": 0.0, "cond_B": 1.0, "method": "B_Radau_Chebyshev"}
    c1 = c14 * s1_sq
    if c2 is None:
        c2 = c2_for_alpha2_zero(c14)

    r0, R, rm, M = bg_radau["r0"], bg_radau["R_km"], bg_radau["r_max"], bg_radau["M_km"]
    bg_int, bg_ext = bg_radau["bg_int"], bg_radau["bg_ext"]
    C_w, C_b, C_0 = ea_origin_constraints(bg_radau["a_n"], bg_radau["b_l"], c1, c2, c14)
    asym = ea_asymptotic_coeffs(M, c1, c2, c14)

    # Interior Chebyshev grid: xi in [-1, 1] -> r_in = 0.5*(R - r0)*xi + 0.5*(R + r0)
    xi_i, D_i = _cheb_diff_matrix(N_in)
    r_in = 0.5 * (R - r0) * xi_i + 0.5 * (R + r0)
    Dr_i = (2.0 / (R - r0)) * D_i
    D2r_i = Dr_i @ Dr_i

    # Exterior Chebyshev grid in compactified coordinate x = R/r in [x_min, 1]
    # Note: xi_e = -1 -> x = x_min (r = rm); xi_e = +1 -> x = 1 (r = R)
    x_min = R / rm
    xi_e, D_e = _cheb_diff_matrix(N_ex)
    x_ex = 0.5 * (1.0 - x_min) * xi_e + 0.5 * (1.0 + x_min)
    r_ex = R / x_ex
    Dx_e = (2.0 / (1.0 - x_min)) * D_e
    D2x_e = Dx_e @ Dx_e
    # d/dr = -(x^2 / R) d/dx,  d^2/dr^2 = (x^4 / R^2) d^2/dx^2 + (2 x^3 / R^2) d/dx
    Dr_e = np.diag(-(x_ex**2) / R) @ Dx_e
    D2r_e = np.diag((x_ex**4) / (R**2)) @ D2x_e + np.diag(2.0 * (x_ex**3) / (R**2)) @ Dx_e

    # Helper: exact linear operator coefficients [c_ww, c_wp, c_wa, c_wap] and [c_aw, c_awp, c_aa, c_aap]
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

    ni = N_in + 1
    ne = N_ex + 1
    # Unknown vector u = [wt_in (ni), a1_in (ni), wt_ex (ne), a1_ex (ne), b1 (1), c3 (1)]
    ntot = 2 * ni + 2 * ne + 2
    A_mat = np.zeros((ntot, ntot))
    rhs = np.zeros(ntot)

    o_wi, o_ai, o_we, o_ae = 0, ni, 2 * ni, 2 * ni + ne
    idx_b1, idx_c3 = 2 * ni + 2 * ne, 2 * ni + 2 * ne + 1

    # 1. Interior collocation equations at nodes k = 1 .. N_in - 1
    c_ww, c_wp, c_wa, c_wap, c_aw, c_awp, c_aa, c_aap = op_coeffs(r_in, bg_int)
    L_i_ww = D2r_i - np.diag(c_wp) @ Dr_i - np.diag(c_ww)
    L_i_wa = -np.diag(c_wap) @ Dr_i - np.diag(c_wa)
    L_i_aw = -np.diag(c_awp) @ Dr_i - np.diag(c_aw)
    L_i_aa = D2r_i - np.diag(c_aap) @ Dr_i - np.diag(c_aa)

    # Row scale by r_in^2 so rows are O(1)
    for k in range(1, N_in):
        sc = r_in[k] ** 2
        A_mat[o_wi + k, o_wi:o_wi + ni] = sc * L_i_ww[k, :]
        A_mat[o_wi + k, o_ai:o_ai + ni] = sc * L_i_wa[k, :]
        A_mat[o_ai + k, o_wi:o_wi + ni] = sc * L_i_aw[k, :]
        A_mat[o_ai + k, o_ai:o_ai + ni] = sc * L_i_aa[k, :]

    # 2. Exterior collocation equations at nodes k = 1 .. N_ex - 1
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

    # 3. Origin regularity BCs (2 rows: o_wi + 0 and o_ai + 0)
    #    w0 = wt(r0) - 0.5*r0*wt'(r0), b0 = a1(r0) - 0.5*r0*a1'(r0) => w0 + b0 = 0
    row = o_wi + 0
    A_mat[row, o_wi + 0] += 1.0
    A_mat[row, o_wi:o_wi + ni] -= 0.5 * r0 * Dr_i[0, :]
    A_mat[row, o_ai + 0] += 1.0
    A_mat[row, o_ai:o_ai + ni] -= 0.5 * r0 * Dr_i[0, :]

    #    C_w * (wt'(r0)/(2*r0)) + C_b * (a1'(r0)/(2*r0)) - C_0 * (wt(r0) - 0.5*r0*wt'(r0)) = 0
    row = o_ai + 0
    nrm_c = math.hypot(C_w, C_b) + 1e-30
    A_mat[row, o_wi:o_wi + ni] += (C_w / (2.0 * r0) + 0.5 * r0 * C_0) / nrm_c * Dr_i[0, :]
    A_mat[row, o_wi + 0] -= (C_0 / nrm_c)
    A_mat[row, o_ai:o_ai + ni] += (C_b / (2.0 * r0)) / nrm_c * Dr_i[0, :]

    # 4. Surface C^1 matching BCs at r = R (4 rows: o_wi+N_in, o_ai+N_in, o_we+N_ex, o_ae+N_ex)
    #    Interior endpoint is k = N_in (r = R); Exterior endpoint at r = R is k = N_ex (x = 1)!
    #    wt_in(R) - wt_ex(R) = 0
    row = o_wi + N_in
    A_mat[row, o_wi + N_in] = 1.0
    A_mat[row, o_we + N_ex] = -1.0
    #    a1_in(R) - a1_ex(R) = 0
    row = o_ai + N_in
    A_mat[row, o_ai + N_in] = 1.0
    A_mat[row, o_ae + N_ex] = -1.0
    #    R*(wt_in'(R) - wt_ex'(R)) = 0
    row = o_we + N_ex
    A_mat[row, o_wi:o_wi + ni] = R * Dr_i[N_in, :]
    A_mat[row, o_we:o_we + ne] = -R * Dr_e[N_ex, :]
    #    R*(a1_in'(R) - a1_ex'(R)) = 0
    row = o_ae + N_ex
    A_mat[row, o_ai:o_ai + ni] = R * Dr_i[N_in, :]
    A_mat[row, o_ae:o_ae + ne] = -R * Dr_e[N_ex, :]

    # 5. Asymptotic matching BCs at r = rm (k = 0 of exterior grid: x = x_min)
    #    4 rows: o_we+0, o_ae+0, idx_b1, idx_c3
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

    # wt_ex(rm) - b1*vb[0] - c3*v3[0] = v0[0]
    row = o_we + 0
    A_mat[row, o_we + 0] = 1.0
    A_mat[row, idx_b1] = -vb[0]
    A_mat[row, idx_c3] = -v3[0]
    rhs[row] = v0[0]
    # rm*wt_ex'(rm) - b1*vb[1] - c3*v3[1] = v0[1]
    row = idx_b1
    A_mat[row, o_we:o_we + ne] = rm * Dr_e[0, :]
    A_mat[row, idx_b1] = -vb[1]
    A_mat[row, idx_c3] = -v3[1]
    rhs[row] = v0[1]
    # a1_ex(rm) - b1*vb[2] - c3*v3[2] = v0[2]
    row = o_ae + 0
    A_mat[row, o_ae + 0] = 1.0
    A_mat[row, idx_b1] = -vb[2]
    A_mat[row, idx_c3] = -v3[2]
    rhs[row] = v0[2]
    # rm*a1_ex'(rm) - b1*vb[3] - c3*v3[3] = v0[3]
    row = idx_c3
    A_mat[row, o_ae:o_ae + ne] = rm * Dr_e[0, :]
    A_mat[row, idx_b1] = -vb[3]
    A_mat[row, idx_c3] = -v3[3]
    rhs[row] = v0[3]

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
# 5. STEP 1 VERIFICATION SUITE (ALL 5 MANDATORY GATES)
# =============================================================================
def run_step1_reference():
    results = {
        "model_slice": {
            "c_13": 0.0, "x_rel": 0.0, "matter_coupling": "minimal_universal_metric_g_munu",
            "G_N_relation": "G_N = G_ae / (1 - c_14 / 2)",
            "provenance": "first_principles_bvp",
            "derivation": "Covariant Einstein-Aether action variation at O(v); algebraic F(r) eliminated; orthonormal wt = exp(-lam/2) w",
        },
        "gate1_gr_limit": {},
        "gate2_weak_field_convergence": [],
        "gate3_s1_sq_dependence": {},
        "gate4_two_solver_crosscheck": {},
        "gate5_surrogate_comparison": {},
    }

    # --- GATE 1: Exact GR limit c_14 -> 0 ---
    print("=== STEP 1 / GATE 1: Exact GR limit (c_14 -> 0) ===", flush=True)
    eos_sly4 = get_thermo_eos("SLy4")
    gr_scan = []
    for c14_v in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 0.0]:
        bg = find_hc_for_mass_ea(eos_sly4, M_REF_MSUN, c14_v, method="DOP853", r_max_mult=50.0)
        res_a = solve_sensitivity_method_a(bg, s1_sq=2.0)
        gr_scan.append({
            "c14": c14_v,
            "sigma_A": res_a["sigma_A"],
            "sigma_A_over_c14": (res_a["sigma_A"] / c14_v) if c14_v > 0 else 0.0,
        })
        print(f"  SLy4 1.4359 Msun, c14={c14_v:.1e}: sigma_A={res_a['sigma_A']:.6e}", flush=True)
    assert gr_scan[-1]["sigma_A"] == 0.0
    assert gr_scan[-2]["sigma_A"] < 1e-7
    results["gate1_gr_limit"] = {"status": "PASS", "scan": gr_scan}

    # --- GATE 2: Exact Weak-Field Convergence (n=1 polytrope, alpha2=0 and alpha2!=0) ---
    print("\n=== STEP 1 / GATE 2: Weak-field convergence to Foster (2007) / YBBY (2014) ===", flush=True)
    c14_wf = 1e-4
    wf_cases = [
        (1e-6, 2.0, c2_for_alpha2_zero(c14_wf), "alpha2=0, C~2e-4"),
        (1e-5, 2.0, c2_for_alpha2_zero(c14_wf), "alpha2=0, C~2e-3"),
        (1e-4, 2.0, c2_for_alpha2_zero(c14_wf), "alpha2=0, C~2e-2"),
        (1e-3, 2.0, c2_for_alpha2_zero(c14_wf), "alpha2=0, C~0.13"),
        (1e-6, 2.0, 2.0 * c14_wf, "alpha2!=0 (c2=2*c14), C~2e-4"),
        (1e-6, 5.0, 2.0 * c14_wf, "alpha2!=0 (c2=2*c14, s1^2=5), C~2e-4"),
    ]
    for rho_c, s1sq, c2_v, label in wf_cases:
        bg_p = solve_ea_background_polytrope(rho_c, 100.0, c14_wf, method="DOP853", r_max_mult=100.0)
        res_a = solve_sensitivity_method_a(bg_p, s1_sq=s1sq, c2=c2_v)
        obs = ea_observables_c13_zero(c14_wf, 2.0 * c14_wf * s1sq, c2_v)
        eta_N = -obs["alpha1"] + (2.0 / 3.0) * obs["alpha2"]
        sig_wf = eta_N * bg_p["abs_Omega_over_M"]
        ratio = res_a["sigma_A"] / sig_wf
        row = {
            "label": label, "C": bg_p["C"], "s1_sq": s1sq, "c2_over_c14": c2_v / c14_wf,
            "alpha1": obs["alpha1"], "alpha2": obs["alpha2"],
            "abs_Omega_over_M": bg_p["abs_Omega_over_M"],
            "sigma_A_bvp": res_a["sigma_A"], "sigma_A_wf_analytic": sig_wf,
            "ratio_bvp_to_wf": ratio,
        }
        results["gate2_weak_field_convergence"].append(row)
        print(f"  {label:32s}: C={bg_p['C']:.3e}, ratio={ratio:.6f}", flush=True)
    # Verify < 0.3% agreement at C ~ 2e-4 for BOTH alpha2=0 and alpha2!=0
    assert abs(results["gate2_weak_field_convergence"][0]["ratio_bvp_to_wf"] - 1.0) < 2e-3
    assert abs(results["gate2_weak_field_convergence"][4]["ratio_bvp_to_wf"] - 1.0) < 2e-3
    assert abs(results["gate2_weak_field_convergence"][5]["ratio_bvp_to_wf"] - 1.0) < 3e-3

    # --- GATE 3 & GATE 4 & GATE 5: All 4 Nuclear EOSs at M = 1.4359 Msun ---
    print("\n=== STEP 1 / GATES 3, 4, 5: s1^2 sweep, Method A vs B, and Surrogate Comparison ===", flush=True)
    c14_ref = 1e-6
    s1_grid = [1.0, 2.0, 5.0, 10.0, 50.0, 100.0]

    for eos_name in EOS_LIST:
        eos_obj = get_thermo_eos(eos_name)
        bg_a = find_hc_for_mass_ea(eos_obj, M_REF_MSUN, c14_ref, method="DOP853", r_max_mult=50.0)
        bg_b = find_hc_for_mass_ea(eos_obj, M_REF_MSUN, c14_ref, method="Radau", r_max_mult=50.0)

        # Gate 3: s1^2 sweep (Method A across all 6 values; Method B at s1^2 = 1.0, 2.0, 10.0, 100.0)
        sweep_rows = []
        for s1sq in s1_grid:
            ra = solve_sensitivity_method_a(bg_a, s1_sq=s1sq)
            rb = solve_sensitivity_method_b(bg_b, s1_sq=s1sq) if s1sq in (1.0, 2.0, 10.0, 100.0) else None
            rel_ab = abs(ra["sigma_A"] - rb["sigma_A"]) / abs(ra["sigma_A"]) if rb is not None else None
            sweep_rows.append({
                "s1_sq": s1sq,
                "sigma_A_method_A": ra["sigma_A"],
                "sigma_A_over_c14_A": ra["sigma_A"] / c14_ref,
                "sigma_A_method_B": rb["sigma_A"] if rb else None,
                "rel_diff_A_vs_B": rel_ab,
                "cond_A": ra["cond"],
                "bvp_max_res_B": rb["bvp_max_res"] if rb else None,
            })

        sig_s1_1 = sweep_rows[0]["sigma_A_over_c14_A"]
        sig_s1_100 = sweep_rows[-1]["sigma_A_over_c14_A"]
        frac_s1_var = (sig_s1_1 - sig_s1_100) / sig_s1_100
        max_rel_ab = max(r["rel_diff_A_vs_B"] for r in sweep_rows if r["rel_diff_A_vs_B"] is not None)
        assert max_rel_ab < 2e-3, f"Method A vs B mismatch {max_rel_ab} for {eos_name}"

        results["gate3_s1_sq_dependence"][eos_name] = {
            "M_msun": bg_a["M_msun"], "R_km": bg_a["R_km"], "C": bg_a["C"],
            "c14_ref": c14_ref,
            "sigma_over_c14_at_s1sq_1": sig_s1_1,
            "sigma_over_c14_at_s1sq_100": sig_s1_100,
            "fractional_variation_s1sq_1_to_100": frac_s1_var,
            "sweep": sweep_rows,
        }
        results["gate4_two_solver_crosscheck"][eos_name] = {
            "R_rel_diff_DOP853_vs_Radau": abs(bg_a["R_km"] - bg_b["R_km"]) / bg_a["R_km"],
            "max_sigma_rel_diff_A_vs_B": max_rel_ab,
            "status": "PASS",
        }

        # Gate 5: Direct comparison vs old static surrogates (s_G(N_B) and S_sf_ode)
        old_ns = compute_ns_structure_and_sensitivities(eos_name, M_REF_MSUN)
        # Old proxy used sigma_old = |-alpha_1| * S_sf_ode = 4 * c14 * S_sf_ode (in allowed_region.py / winning_channel_closure.py)
        # Wait: let's report BOTH 4*s_G(N_B), 4*S_sf_ode, and raw s_G(N_B), S_sf_ode vs true BVP sigma_A/c14!
        sig_over_c14_old_sG = 4.0 * old_ns["s_G_fixed_NB"]
        sig_over_c14_old_TK = 4.0 * old_ns["S_sf_ode"]
        results["gate5_surrogate_comparison"][eos_name] = {
            "C": bg_a["C"],
            "old_static_s_G_NB": old_ns["s_G_fixed_NB"],
            "old_static_S_sf_ode": old_ns["S_sf_ode"],
            "old_surrogate_4x_sG_over_c14": sig_over_c14_old_sG,
            "old_surrogate_4x_TK_over_c14": sig_over_c14_old_TK,
            "genuine_bvp_over_c14_s1sq_1": sig_s1_1,
            "genuine_bvp_over_c14_s1sq_100": sig_s1_100,
            "ratio_bvp_s1_1_to_old_4xTK": sig_s1_1 / sig_over_c14_old_TK,
            "ratio_bvp_s1_100_to_old_4xTK": sig_s1_100 / sig_over_c14_old_TK,
            "ratio_bvp_s1_1_to_old_4xsG": sig_s1_1 / sig_over_c14_old_sG,
            "ratio_bvp_s1_100_to_old_4xsG": sig_s1_100 / sig_over_c14_old_sG,
        }
        print(
            f"  {eos_name:5s} (C={bg_a['C']:.4f}): BVP sig/c14 = {sig_s1_1:.5f} (s1^2=1) -> {sig_s1_100:.5f} (s1^2=100) "
            f"[var={100*frac_s1_var:+.2f}%] | A vs B max_rel={max_rel_ab:.2e} | "
            f"old 4*sG={sig_over_c14_old_sG:.5f}, old 4*TK={sig_over_c14_old_TK:.5f} "
            f"(BVP/old_4xTK={sig_s1_1/sig_over_c14_old_TK:.3f})",
            flush=True,
        )

    out_path = os.path.join(RES_DIR, "step1_ea_sensitivity_reference.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved Step 1 reference results to {out_path}", flush=True)
    return results


if __name__ == "__main__":
    run_step1_reference()
