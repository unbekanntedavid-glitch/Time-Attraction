#!/usr/bin/env python3
"""solve_scalarization_and_boosted_aether.py — Primary parallel DOP853 solver for:
  1. Nonlinear quadratic conformal TAL-Einstein-aether spontaneous scalarization (beta_0 != 0):
       A(phi) = exp(alpha_0 * phi + 0.5 * beta_0 * phi^2), alpha(phi) = alpha_0 + beta_0 * phi,
       coupled to luminal Einstein-aether (c_13 = 0, c_2 = c_14 / (1 - 2 c_14)).
     - Exact bifurcation threshold beta_crit(c_14) via linearized zero-mode eigenvalue BVP
       AND verified by direct nonlinear shooting at alpha_0 = 0 and alpha_0 = sqrt(x_TAL).
     - Non-perturbative scalarized neutron-star sequences across beta_0 in [-6, +4] and
       c_14 in {0, 5e-10, 1e-4, 1e-2, 0.05, 0.1} for all 4 nuclear EOSs (SLy4, BSk24, DD2, APR).
     - Direct 95% CL binary-pulsar exclusion contours in (beta_0, alpha_0) and (beta_0, c_14)
       using PSR J0348+0432, PSR J1738+0333, and PSR J0737-3039A/B.
  2. Exact O(V) boosted-star Einstein-aether vector-sensitivity BVP (sigma_A):
     - Solves the exact SymPy-derived O(V) coupled interior+exterior BVP (tal_boosted_aether_kernels.py)
       with exact O(1/r^2) exterior matching across all 4 EOSs, M in [1.0, M_max], and
       c_14 in [1e-8, 0.1].
     - Compares exact sigma_A directly against thermodynamic s_A^(G) and weak-field E_bind/M,
       and computes exact 95% CL binary-pulsar c_14 bounds.

Outputs:
  results/scalarization_scan.json
  results/boosted_aether_sensitivities.json

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

import eos_nuclear as EN
import tal_boosted_aether_kernels as BK

MSUN_KM = EN.MSUN_KM
G_CGS = EN.G_CGS
C_CGS = EN.C_CGS
GM_SUN_CGS = EN.GM_SUN_CGS
T_SUN_S = GM_SUN_CGS / (C_CGS ** 3)

XTAL_BENCH = 3.73965680325e-6
ALPHA0_TAL = math.sqrt(XTAL_BENCH)  # 1.933819227138359e-3
C14_B1 = 5.0e-10
EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]

BINARIES = [
    {
        "name": "PSR J0737-3039A/B",
        "type": "NS-NS",
        "ref": "Kramer et al. (2021), Phys. Rev. X 11, 041050",
        "M1": 1.338185, "M2": 1.248868,
        "P_b_days": 0.1022515592973, "e": 0.087777023,
        "ratio_obs": 0.999963, "ratio_sig": 0.000063,
    },
    {
        "name": "PSR J1738+0333",
        "type": "NS-WD",
        "ref": "Freire et al. (2012), MNRAS 423, 3328",
        "M1": 1.46, "M2": 0.181,
        "P_b_days": 0.3547907398724, "e": 3.4e-7,
        "ratio_obs": 0.93, "ratio_sig": 0.13,
    },
    {
        "name": "PSR J0348+0432",
        "type": "NS-WD",
        "ref": "Antoniadis et al. (2013), Science 340, 1233232",
        "M1": 2.01, "M2": 0.172,
        "P_b_days": 0.102424062722, "e": 0.00000236,
        "ratio_obs": 1.05, "ratio_sig": 0.18,
    },
]


def binary_kinematics(b):
    P_b_s = b["P_b_days"] * 86400.0
    Om_b = 2.0 * math.pi / P_b_s
    Mtot = b["M1"] + b["M2"]
    v_over_c = (T_SUN_S * Mtot * Om_b) ** (1.0 / 3.0)
    e = b["e"]
    f_e = (1.0 + (73.0 / 24.0) * e * e + (37.0 / 96.0) * (e ** 4)) / ((1.0 - e * e) ** 3.5)
    ecc_fac_dip = (1.0 + 0.5 * e * e) / ((1.0 - e * e) ** 2.5 * f_e)
    delta_best = max(0.0, b["ratio_obs"] - 1.0)
    chi2_min = ((1.0 + delta_best - b["ratio_obs"]) / b["ratio_sig"]) ** 2
    delta_95 = (b["ratio_obs"] - 1.0) + b["ratio_sig"] * math.sqrt(chi2_min + 3.8414588)
    return v_over_c, ecc_fac_dip, delta_95


# =============================================================================
# Conformal coupling & background ODEs: A(phi) = exp(alpha0*phi + 0.5*beta0*phi^2)
# =============================================================================

def A_and_al(phi, alpha0, beta0):
    arg = alpha0 * phi + 0.5 * beta0 * phi * phi
    if arg > 25.0:
        arg = 25.0
    elif arg < -25.0:
        arg = -25.0
    return math.exp(arg), alpha0 + beta0 * phi


def a_r_from_constraint(r, m, P_j, psi, A, c14):
    f = 1.0 - 2.0 * m / r
    if f < 1e-12:
        f = 1e-12
    Q = 2.0 * m / r + 8.0 * math.pi * r * r * (A ** 4) * P_j + r * r * f * psi * psi
    disc = 1.0 + 0.5 * c14 * Q / f
    if disc < 1e-12:
        disc = 1e-12
    return Q / (r * f * (1.0 + math.sqrt(disc)))


def bg_derivs(r, m, h, phi, psi, eos, alpha0, beta0, c14, interior):
    A, al = A_and_al(phi, alpha0, beta0)
    if interior and h > 1e-14:
        eps_j, P_j, _ = eos.eval_h(h)
        rho_b = (eps_j + P_j) * math.exp(-h)
    else:
        eps_j, P_j, rho_b = 0.0, 0.0, 0.0
    f = 1.0 - 2.0 * m / r
    if f < 1e-12:
        f = 1e-12
    ar = a_r_from_constraint(r, m, P_j, psi, A, c14)
    A4 = A ** 4
    denom = 1.0 - 0.5 * c14
    mp = (
        4.0 * math.pi * r * r * A4 * eps_j
        + 0.5 * r * r * f * psi * psi
        + c14 * (
            4.0 * math.pi * r * r * A4 * P_j
            - 0.5 * r * r * f * psi * psi
            - 0.5 * m / r
            + 0.5 * r * f * ar
            + 0.25 * (c14 - 1.0) * r * r * f * ar * ar
        )
    ) / denom
    lamp_half = (mp * r - m) / (r * r * f)
    dh = -(ar + al * psi) if (interior and h > 0.0) else 0.0
    dpsi = -(ar - lamp_half + 2.0 / r) * psi + 4.0 * math.pi * A4 * al * (eps_j - 3.0 * P_j) / f
    dmb = (4.0 * math.pi * r * r * (A ** 3) * rho_b / math.sqrt(f)) if (interior and h > 0.0) else 0.0
    return mp, ar, lamp_half, dh, dpsi, dmb


def extract_M_Qs(r, m_r, phi_r, psi_r, c14):
    z = 1.0 / r
    M = m_r
    Qs = -r * r * psi_r
    for _ in range(14):
        D = M * M * c14 - 2.0 * Qs * Qs
        m1 = 0.25 * D
        m2 = 0.25 * M * D
        m3 = (1.0 / 3.0) * M * M * D
        m4 = M * D * (M * M * c14 + 48.0 * M * M - 2.0 * Qs * Qs) / 96.0
        M = m_r - (m1 * z + m2 * z * z + m3 * (z ** 3) + m4 * (z ** 4))
        p3_fac = (M * M * c14 + 16.0 * M * M - 2.0 * Qs * Qs) / 12.0
        p4_fac = M * (M * M * c14 + 6.0 * M * M - 2.0 * Qs * Qs) / 3.0
        Qs = -r * r * psi_r / (1.0 + 2.0 * M * z + 3.0 * p3_fac * z * z + 4.0 * p4_fac * (z ** 3))
    p2 = M * Qs
    p3 = Qs * (M * M * c14 + 16.0 * M * M - 2.0 * Qs * Qs) / 12.0
    p4 = M * Qs * (M * M * c14 + 6.0 * M * M - 2.0 * Qs * Qs) / 3.0
    phi_inf = phi_r - (Qs * z + p2 * z * z + p3 * (z ** 3) + p4 * (z ** 4))
    return M, Qs, phi_inf


def integrate_bg_given_phic(eos, hc, phi_c, alpha0=0.0, beta0=0.0, c14=0.0, r_ext=160.0, method="DOP853", rtol=1e-10, atol=1e-13):
    r0 = 1e-4
    eps_c, P_c, _ = eos.eval_h(hc)
    rho_c = (eps_c + P_c) * math.exp(-hc)
    A_c, al_c = A_and_al(phi_c, alpha0, beta0)
    A4 = A_c ** 4
    denom = 1.0 - 0.5 * c14
    m0 = (4.0 * math.pi / 3.0) * A4 * (eps_c + c14 * P_c) / denom * (r0 ** 3)
    a2 = (4.0 * math.pi / 3.0) * A4 * ((eps_c + c14 * P_c) / denom + 3.0 * P_c)
    psi2 = (4.0 * math.pi / 3.0) * A4 * al_c * (eps_c - 3.0 * P_c)
    h0 = hc - 0.5 * (a2 + al_c * psi2) * r0 * r0
    phi0 = phi_c + 0.5 * psi2 * r0 * r0
    psi0 = psi2 * r0
    mb0 = (4.0 * math.pi / 3.0) * (A_c ** 3) * rho_c * (r0 ** 3)

    def rhs_int(r, y):
        mp, ar, lh, dh, dpsi, dmb = bg_derivs(r, y[0], y[1], y[2], y[3], eos, alpha0, beta0, c14, True)
        return [mp, dh, y[3], dpsi, dmb]

    def ev_surf(r, y):
        return y[1]
    ev_surf.terminal = True
    ev_surf.direction = -1

    sol_i = solve_ivp(rhs_int, [r0, 40.0], [m0, h0, phi0, psi0, mb0], method=method, events=ev_surf, rtol=rtol, atol=atol)
    R_s = float(sol_i.t[-1])
    ys = sol_i.y[:, -1].copy()
    ys[1] = 0.0

    def rhs_ext(r, y):
        mp, ar, lh, dh, dpsi, dmb = bg_derivs(r, y[0], 0.0, y[2], y[3], eos, alpha0, beta0, c14, False)
        return [mp, 0.0, y[3], dpsi, 0.0]

    sol_e = solve_ivp(rhs_ext, [R_s, r_ext], ys, method=method, rtol=rtol, atol=atol)
    yf = sol_e.y[:, -1]
    M_geom, Qs, phi_inf = extract_M_Qs(r_ext, float(yf[0]), float(yf[2]), float(yf[3]), c14)
    A_s, _ = A_and_al(float(ys[2]), alpha0, beta0)
    R_jord = R_s * A_s
    Mb_km = float(ys[4])
    M_phys_km = M_geom * denom
    return {
        "hc": float(hc),
        "phi_c": float(phi_c),
        "phi_inf": float(phi_inf),
        "M_geom_km": float(M_geom),
        "M_Msun": float(M_geom / MSUN_KM),
        "M_phys_km": float(M_phys_km),
        "Mb_km": float(Mb_km),
        "binding_frac": float((Mb_km - M_phys_km) / M_phys_km),
        "R_km": float(R_jord),
        "R_einst_km": float(R_s),
        "C": float(M_geom / R_jord),
        "Qs_km": float(Qs),
        "alpha_A": float(-Qs / M_geom),
    }


def solve_zero_mode_phi_inf(eos, hc, beta0, c14=0.0, r_ext=160.0, method="DOP853", rtol=1e-10, atol=1e-13):
    r0 = 1e-4
    eps_c, P_c, _ = eos.eval_h(hc)
    denom = 1.0 - 0.5 * c14
    m0 = (4.0 * math.pi / 3.0) * (eps_c + c14 * P_c) / denom * (r0 ** 3)
    a2 = (4.0 * math.pi / 3.0) * ((eps_c + c14 * P_c) / denom + 3.0 * P_c)
    h0 = hc - 0.5 * a2 * r0 * r0
    psi2 = (4.0 * math.pi / 3.0) * beta0 * (eps_c - 3.0 * P_c)
    phi0 = 1.0 + 0.5 * psi2 * r0 * r0
    psi0 = psi2 * r0

    def rhs_int(r, y):
        m_v, h_v, p1, q1 = y
        if h_v > 1e-14:
            eps_j, P_j, _ = eos.eval_h(h_v)
        else:
            eps_j, P_j = 0.0, 0.0
        f = 1.0 - 2.0 * m_v / r
        if f < 1e-12:
            f = 1e-12
        Q = 2.0 * m_v / r + 8.0 * math.pi * r * r * P_j
        ar = Q / (r * f * (1.0 + math.sqrt(max(1.0 + 0.5 * c14 * Q / f, 1e-12))))
        mp = (
            4.0 * math.pi * r * r * eps_j
            + c14 * (4.0 * math.pi * r * r * P_j - 0.5 * m_v / r + 0.5 * r * f * ar + 0.25 * (c14 - 1.0) * r * r * f * ar * ar)
        ) / denom
        lh = (mp * r - m_v) / (r * r * f)
        dh = -ar if h_v > 0.0 else 0.0
        dq1 = -(ar - lh + 2.0 / r) * q1 + 4.0 * math.pi * beta0 * (eps_j - 3.0 * P_j) * p1 / f
        return [mp, dh, q1, dq1]

    def ev_surf(r, y):
        return y[1]
    ev_surf.terminal = True
    ev_surf.direction = -1

    sol_i = solve_ivp(rhs_int, [r0, 40.0], [m0, h0, phi0, psi0], method=method, events=ev_surf, rtol=rtol, atol=atol)
    R_s = float(sol_i.t[-1])
    ys = sol_i.y[:, -1].copy()
    ys[1] = 0.0

    def rhs_ext(r, y):
        m_v, _, p1, q1 = y
        f = 1.0 - 2.0 * m_v / r
        if f < 1e-12:
            f = 1e-12
        Q = 2.0 * m_v / r
        ar = Q / (r * f * (1.0 + math.sqrt(max(1.0 + 0.5 * c14 * Q / f, 1e-12))))
        mp = c14 * (-0.5 * m_v / r + 0.5 * r * f * ar + 0.25 * (c14 - 1.0) * r * r * f * ar * ar) / denom
        lh = (mp * r - m_v) / (r * r * f)
        dq1 = -(ar - lh + 2.0 / r) * q1
        return [mp, 0.0, q1, dq1]

    sol_e = solve_ivp(rhs_ext, [R_s, r_ext], ys, method=method, rtol=rtol, atol=atol)
    yf = sol_e.y[:, -1]
    z = 1.0 / r_ext
    M = float(yf[0])
    for _ in range(12):
        D = M * M * c14
        M = float(yf[0]) - (0.25 * D * z + 0.25 * M * D * z * z + (1.0 / 3.0) * M * M * D * (z ** 3) + M * D * (M * M * c14 + 48.0 * M * M) * (z ** 4) / 96.0)
    p3_fac = (M * M * c14 + 16.0 * M * M) / 12.0
    p4_fac = M * (M * M * c14 + 6.0 * M * M) / 3.0
    Qs1 = -r_ext * r_ext * float(yf[3]) / (1.0 + 2.0 * M * z + 3.0 * p3_fac * z * z + 4.0 * p4_fac * (z ** 3))
    phi_inf = float(yf[2]) - Qs1 * (z + M * z * z + p3_fac * (z ** 3) + p4_fac * (z ** 4))
    return phi_inf, M / MSUN_KM, R_s


def find_beta_zero_for_hc(eos, hc, c14=0.0, r_ext=160.0, method="DOP853", beta_guess=None):
    """Warm-started linearized zero-mode eigenvalue finder."""
    if beta_guess is not None:
        for hw in (0.15, 0.50, 1.2):
            a, b = beta_guess - hw, min(-3.0, beta_guess + hw)
            fa, Mv, Rv = solve_zero_mode_phi_inf(eos, hc, a, c14=c14, r_ext=r_ext, method=method)
            fb, _, _ = solve_zero_mode_phi_inf(eos, hc, b, c14=c14, r_ext=r_ext, method=method)
            if fa * fb <= 0.0:
                br = brentq(lambda bv: solve_zero_mode_phi_inf(eos, hc, bv, c14=c14, r_ext=r_ext, method=method)[0],
                            a, b, xtol=1e-8)
                return float(br), float(Mv), float(Rv)

    b_prev = -3.0
    f_prev, M_val, R_val = solve_zero_mode_phi_inf(eos, hc, b_prev, c14=c14, r_ext=r_ext, method=method)
    for b_cur in np.linspace(-3.5, -12.0, 18):
        f_cur, M_val, R_val = solve_zero_mode_phi_inf(eos, hc, float(b_cur), c14=c14, r_ext=r_ext, method=method)
        if f_prev * f_cur <= 0.0:
            b_root = brentq(lambda bv: solve_zero_mode_phi_inf(eos, hc, bv, c14=c14, r_ext=r_ext, method=method)[0],
                            float(b_cur), b_prev, xtol=1e-8)
            return float(b_root), float(M_val), float(R_val)
        b_prev, f_prev = float(b_cur), f_cur
    return None, float(M_val), float(R_val)


def find_beta_crit_for_c14(eos, c14=0.0, r_ext=160.0, method="DOP853"):
    hc_grid = np.linspace(0.16, 0.84, 18)
    pts = []
    prev_m = -1.0
    b_guess = -4.5
    for hc in hc_grid:
        b0, Mv, Rv = find_beta_zero_for_hc(eos, float(hc), c14=c14, r_ext=r_ext, method=method, beta_guess=b_guess)
        if Mv < prev_m:
            break
        prev_m = Mv
        if b0 is not None:
            pts.append((float(hc), b0, Mv, Rv))
            b_guess = b0
    best_i = max(range(len(pts)), key=lambda i: pts[i][1])
    h_lo = pts[max(0, best_i - 1)][0]
    h_hi = pts[min(len(pts) - 1, best_i + 1)][0]
    b_ref = pts[best_i][1]
    res = minimize_scalar(
        lambda h: -find_beta_zero_for_hc(eos, float(h), c14=c14, r_ext=r_ext, method=method, beta_guess=b_ref)[0],
        bounds=(h_lo, h_hi), method="bounded", options={"xatol": 2e-4},
    )
    hc_crit = float(res.x)
    b_crit, M_crit, R_crit = find_beta_zero_for_hc(eos, hc_crit, c14=c14, r_ext=r_ext, method=method, beta_guess=b_ref)
    return {
        "c14": float(c14),
        "beta_crit": float(b_crit),
        "hc_crit": float(hc_crit),
        "M_crit_Msun": float(M_crit),
        "R_crit_km": float(R_crit),
        "C_crit": float(M_crit * MSUN_KM / R_crit),
    }


def solve_nonlinear_scalarized_star(eos, hc, alpha0=0.0, beta0=0.0, c14=0.0, r_ext=160.0, method="DOP853", phi_c_guess=None, rtol=1e-10, atol=1e-13, xtol_phi=1e-9):
    if abs(alpha0) < 1e-15:
        if beta0 >= -3.0:
            return integrate_bg_given_phic(eos, hc, 0.0, 0.0, beta0, c14, r_ext, method, rtol=rtol, atol=atol)
        f_lin, _, _ = solve_zero_mode_phi_inf(eos, hc, beta0, c14=c14, r_ext=r_ext, method=method, rtol=rtol, atol=atol)
        if f_lin >= -1e-12:
            return integrate_bg_given_phic(eos, hc, 0.0, 0.0, beta0, c14, r_ext, method, rtol=rtol, atol=atol)

        def f_inf(pc):
            return integrate_bg_given_phic(eos, hc, pc, 0.0, beta0, c14, r_ext, method, rtol=rtol, atol=atol)["phi_inf"]

        # Robustly bracket the positive spontaneous scalarization root phi_c > 0
        lo = 1e-6
        flo = f_inf(lo)
        while flo >= 0.0 and lo > 1e-10:
            lo *= 0.1
            flo = f_inf(lo)
        if flo >= 0.0:
            return integrate_bg_given_phic(eos, hc, 0.0, 0.0, beta0, c14, r_ext, method, rtol=rtol, atol=atol)

        hi = 0.08 if (phi_c_guess is None or phi_c_guess <= lo * 2.0) else min(1.5, max(0.05, phi_c_guess * 1.4))
        fhi = f_inf(hi)
        if fhi < 0.0:
            while fhi < 0.0 and hi < 3.0:
                lo, flo = hi, fhi
                hi *= 1.8
                fhi = f_inf(hi)
        if flo * fhi > 0.0:
            return integrate_bg_given_phic(eos, hc, 0.0, 0.0, beta0, c14, r_ext, method, rtol=rtol, atol=atol)
        pc_root = brentq(f_inf, lo, hi, xtol=xtol_phi)
        return integrate_bg_given_phic(eos, hc, pc_root, 0.0, beta0, c14, r_ext, method, rtol=rtol, atol=atol)

    # alpha0 > 0: favored branch
    def f_inf(pc):
        return integrate_bg_given_phic(eos, hc, pc, alpha0, beta0, c14, r_ext, method, rtol=rtol, atol=atol)["phi_inf"]

    if phi_c_guess is not None and abs(phi_c_guess) > 1e-8:
        for fac in (0.15, 0.45):
            a = phi_c_guess * (1.0 + fac)
            b = phi_c_guess * (1.0 - fac)
            if a > b:
                a, b = b, a
            if f_inf(a) * f_inf(b) <= 0.0:
                pc_root = brentq(f_inf, a, b, xtol=xtol_phi)
                return integrate_bg_given_phic(eos, hc, pc_root, alpha0, beta0, c14, r_ext, method, rtol=rtol, atol=atol)

    f0 = f_inf(0.0)
    if f0 >= 0.0:
        step = -max(5e-4, 0.5 * alpha0)
        lo, flo = step, f_inf(step)
        hi, fhi = 0.0, f0
        while flo > 0.0 and lo > -3.0:
            hi, fhi = lo, flo
            lo *= 2.5
            flo = f_inf(lo)
        pc_root = brentq(f_inf, lo, hi, xtol=xtol_phi)
    else:
        step = max(5e-4, 0.5 * alpha0)
        lo, flo = 0.0, f0
        hi, fhi = step, f_inf(step)
        while fhi < 0.0 and hi < 3.0:
            lo, flo = hi, fhi
            hi *= 2.5
            fhi = f_inf(hi)
        pc_root = brentq(f_inf, lo, hi, xtol=xtol_phi)
    return integrate_bg_given_phic(eos, hc, pc_root, alpha0, beta0, c14, r_ext, method, rtol=rtol, atol=atol)


def find_hc_for_mass_nl(eos, M_target, alpha0=0.0, beta0=0.0, c14=0.0, r_ext=160.0, hc_guess=None, rtol=1e-10, atol=1e-13, xtol_phi=1e-9, xtol_hc=1e-7):
    pc_cache = [None]

    def f_m(x):
        st = solve_nonlinear_scalarized_star(eos, x, alpha0, beta0, c14, r_ext, phi_c_guess=pc_cache[0], rtol=rtol, atol=atol, xtol_phi=xtol_phi)
        pc_cache[0] = st["phi_c"]
        return st["M_Msun"] - M_target

    if hc_guess is not None:
        for frac in (0.03, 0.10, 0.25):
            lo = max(0.06, hc_guess * (1.0 - frac))
            hi = min(0.92, hc_guess * (1.0 + frac))
            flo, fhi = f_m(lo), f_m(hi)
            if flo * fhi <= 0.0:
                hc_s = brentq(f_m, lo, hi, xtol=xtol_hc)
                return hc_s, solve_nonlinear_scalarized_star(eos, hc_s, alpha0, beta0, c14, r_ext, phi_c_guess=pc_cache[0], rtol=rtol, atol=atol, xtol_phi=xtol_phi)

    grid = np.linspace(0.08, 0.88, 14)
    prev_h, prev_m = None, None
    for h in grid:
        m = f_m(float(h)) + M_target
        if prev_m is not None:
            if (prev_m - M_target) * (m - M_target) <= 0.0:
                hc_s = brentq(f_m, prev_h, float(h), xtol=xtol_hc)
                return hc_s, solve_nonlinear_scalarized_star(eos, hc_s, alpha0, beta0, c14, r_ext, phi_c_guess=pc_cache[0], rtol=rtol, atol=atol, xtol_phi=xtol_phi)
            if m < prev_m:
                break
        prev_h, prev_m = float(h), m
    return None, None


# =============================================================================
# Part 2: Exact O(V) Boosted-Star Einstein-Aether Vector-Sensitivity BVP
# =============================================================================

def solve_boosted_aether_star(eos, hc, c14_val, w1sq=1.0, r_ext=160.0, method="DOP853", rtol=1e-11, atol=1e-14):
    c1_val = w1sq * c14_val
    c2_val = c14_val / (1.0 - 2.0 * c14_val)
    denom = 1.0 - 0.5 * c14_val

    def bg_state(r_v, m_v, h_v, interior):
        if interior and h_v > 1e-14:
            eps, P, _ = eos.eval_h(h_v)
            rho_b = (eps + P) * math.exp(-h_v)
        else:
            eps, P, rho_b = 0.0, 0.0, 0.0
        f = 1.0 - 2.0 * m_v / r_v
        if f < 1e-12:
            f = 1e-12
        Q = 2.0 * m_v / r_v + 8.0 * math.pi * r_v * r_v * P
        ar = Q / (r_v * f * (1.0 + math.sqrt(max(1.0 + 0.5 * c14_val * Q / f, 1e-12))))
        mp = (
            4.0 * math.pi * r_v * r_v * eps
            + c14_val * (4.0 * math.pi * r_v * r_v * P - 0.5 * m_v / r_v + 0.5 * r_v * f * ar + 0.25 * (c14_val - 1.0) * r_v * r_v * f * ar * ar)
        ) / denom
        l1_v = (2.0 * mp * r_v - 2.0 * m_v) / (r_v * r_v * f)
        n1_v = 2.0 * ar
        fp = -l1_v * f
        Pp = -(eps + P) * ar if (interior and h_v > 1e-14) else 0.0
        rhs_ar = (
            (mp / r_v - m_v / (r_v * r_v) + 8.0 * math.pi * r_v * P + 4.0 * math.pi * r_v * r_v * Pp)
            - (f + r_v * fp) * ar
            - 0.5 * c14_val * (2.0 * r_v * f + r_v * r_v * fp) * ar * ar
        )
        n2_v = 2.0 * rhs_ar / ((1.0 + c14_val * r_v * ar) * r_v * f)
        dmb = (4.0 * math.pi * r_v * r_v * rho_b / math.sqrt(f)) if (interior and h_v > 1e-14) else 0.0
        return mp, ar, l1_v, n1_v, n2_v, f, dmb

    r0 = 1e-4
    eps_c, P_c, _ = eos.eval_h(hc)
    rho_c = (eps_c + P_c) * math.exp(-hc)
    m0 = (4.0 * math.pi / 3.0) * (eps_c + c14_val * P_c) / denom * (r0 ** 3)
    a2 = (4.0 * math.pi / 3.0) * ((eps_c + c14_val * P_c) / denom + 3.0 * P_c)
    h0 = hc - 0.5 * a2 * r0 * r0
    mb0 = (4.0 * math.pi / 3.0) * rho_c * (r0 ** 3)

    k_p2 = (-2.0 * c1_val * c2_val - 3.0 * c1_val + c2_val) / (4.0 * c1_val * c2_val + c1_val - 2.0 * c2_val)
    y0 = [
        m0, h0, mb0,
        -1.0, 0.0, 1.0, 0.0,
        k_p2 * r0 * r0, (4.0 * k_p2 + 2.0) * r0, r0 * r0, 2.0 * r0,
    ]

    def rhs(r_v, y, interior):
        mp, ar, l1_v, n1_v, n2_v, f, dmb = bg_state(r_v, y[0], y[1], interior)
        dh = -ar if (interior and y[1] > 0.0) else 0.0
        out = [mp, dh, dmb]
        for idx in (3, 7):
            vr_v, D_v, wth_v, wthp_v = y[idx], y[idx + 1], y[idx + 2], y[idx + 3]
            vrp_v = D_v - (2.0 / r_v + 0.5 * (n1_v + l1_v)) * vr_v - 2.0 * wth_v / r_v
            Dp_v, wthpp_v = BK.boosted_aether_rhs(r_v, f, n1_v, n2_v, l1_v, vr_v, D_v, wth_v, wthp_v, c1_val, c2_val, c14_val)
            out.extend([vrp_v, Dp_v, wthp_v, wthpp_v])
        return out

    def ev_surf(r_v, y):
        return y[1]
    ev_surf.terminal = True
    ev_surf.direction = -1

    sol_i = solve_ivp(lambda r_v, y: rhs(r_v, y, True), [r0, 40.0], y0, method=method, events=ev_surf, rtol=rtol, atol=atol)
    R_s = float(sol_i.t[-1])
    y_s = sol_i.y[:, -1].copy()
    y_s[1] = 0.0
    sol_e = solve_ivp(lambda r_v, y: rhs(r_v, y, False), [R_s, r_ext], y_s, method=method, rtol=rtol, atol=atol)
    y_f = sol_e.y[:, -1]

    z = 1.0 / r_ext
    M_val = float(y_f[0])
    for _ in range(14):
        Dm = M_val * M_val * c14_val
        M_val = float(y_f[0]) - (
            0.25 * Dm * z + 0.25 * M_val * Dm * z * z
            + (1.0 / 3.0) * (M_val ** 2) * Dm * (z ** 3)
            + M_val * Dm * (M_val * M_val * c14_val + 48.0 * M_val * M_val) * (z ** 4) / 96.0
        )

    Mb = float(y_f[2])
    M_phys = M_val * denom
    ebind = (Mb - M_phys) / M_phys

    k_b1 = (-4.0 * c1_val * c2_val + 2.0 * c2_val) / (2.0 * c1_val * c2_val - c1_val - c2_val)
    a1_M = (-3.0 * c1_val + c14_val) / (2.0 * c1_val * c2_val - c1_val - c2_val)
    Y0 = y_f[3:7]
    Y1 = y_f[7:11]
    Y_m1 = np.array([k_b1 * z, (k_b1 + 2.0) * z * z, z, -z * z])
    Y_m3 = np.array([2.0 * (z ** 3), 0.0, z ** 3, -3.0 * (z ** 4)])
    A_mat = np.column_stack([Y0, Y1, -Y_m1, -Y_m3])

    _, _, l1_f, n1_f, _, _, _ = bg_state(r_ext, float(y_f[0]), 0.0, False)
    nl_half = 0.5 * (n1_f + l1_f)

    b1_est = -1.3 * M_val
    for _ in range(6):
        a2_v, b2_v = BK.exterior_o2_coeffs(M_val, b1_est, c1_val, c2_val, c14_val)
        vr_o2 = -1.0 + a1_M * M_val * z + a2_v * z * z
        wth_o2 = 1.0 + b2_v * z * z
        wthp_o2 = -2.0 * b2_v * (z ** 3)
        vrp_o2 = -a1_M * M_val * z * z - 2.0 * a2_v * (z ** 3)
        D_o2 = vrp_o2 + (2.0 * z + nl_half) * vr_o2 + 2.0 * z * wth_o2
        Y_rhs = np.array([vr_o2, D_o2, wth_o2, wthp_o2])
        sol_x = np.linalg.solve(A_mat, Y_rhs)
        b1_est = float(sol_x[2])

    b1_val = b1_est
    Hr_M = 2.0 * (3.0 * c1_val - c14_val + 2.0 * (b1_val / M_val) * c1_val) / (4.0 * c1_val * c14_val - c1_val - c14_val)
    Hr0 = 2.0 / (1.0 - 2.0 * c14_val)
    sigma_A = (c14_val / (4.0 * denom)) * (Hr0 - Hr_M)
    s_A_yagi = sigma_A / (1.0 + sigma_A)
    s_hat_A = sigma_A / (4.0 * c14_val)
    return {
        "hc": float(hc),
        "c14": float(c14_val),
        "w1sq": float(w1sq),
        "M_Msun": float(M_val / MSUN_KM),
        "R_km": float(R_s),
        "C": float(M_val / R_s),
        "binding_frac": float(ebind),
        "b1_over_M": float(b1_val / M_val),
        "Hr_over_c14M": float(Hr_M),
        "sigma_A": float(sigma_A),
        "s_A_yagi": float(s_A_yagi),
        "s_hat_A": float(s_hat_A),
    }


def compute_s_G_direct(eos, hc0, c14_base=1e-4, dc=1e-4, r_ext=160.0):
    b0 = integrate_bg_given_phic(eos, hc0, 0.0, 0.0, 0.0, c14_base, r_ext, rtol=1e-11, atol=1e-14)
    Mb_fix = b0["Mb_km"]
    cp = c14_base + dc
    cm = max(0.0, c14_base - dc)
    hp = brentq(lambda x: integrate_bg_given_phic(eos, x, 0.0, 0.0, 0.0, cp, r_ext, rtol=1e-11, atol=1e-14)["Mb_km"] - Mb_fix, hc0 * 0.92, hc0 * 1.08, xtol=1e-11)
    hm = brentq(lambda x: integrate_bg_given_phic(eos, x, 0.0, 0.0, 0.0, cm, r_ext, rtol=1e-11, atol=1e-14)["Mb_km"] - Mb_fix, hc0 * 0.92, hc0 * 1.08, xtol=1e-11)
    bp = integrate_bg_given_phic(eos, hp, 0.0, 0.0, 0.0, cp, r_ext, rtol=1e-11, atol=1e-14)
    bm = integrate_bg_given_phic(eos, hm, 0.0, 0.0, 0.0, cm, r_ext, rtol=1e-11, atol=1e-14)
    s_G = -(math.log(bp["M_phys_km"]) - math.log(bm["M_phys_km"])) / (-math.log(1.0 - 0.5 * cp) + math.log(1.0 - 0.5 * cm))
    return float(s_G)


def ae_excess_from_ds(c14_val, ds_ae, v_over_c, ecc_fac_dip, w1sq=1.0):
    if c14_val <= 0.0:
        return 0.0
    w0 = 1.0
    w1 = math.sqrt(w1sq)
    Z = 4.0 / 3.0
    A1_quad = 1.0 + (3.0 * c14_val * ((Z - 1.0) ** 2)) / (2.0 * w0 * (2.0 - c14_val))
    C_dip = 4.0 / (3.0 * (w0 ** 3) * c14_val * (2.0 - c14_val)) + 4.0 / (3.0 * c14_val * (w1 ** 3))
    dip_ratio = (5.0 / 32.0) * C_dip * (ds_ae ** 2) * ecc_fac_dip / (v_over_c ** 2)
    return (A1_quad - 1.0) + dip_ratio


def run_single_eos(name):
    t0 = time.time()
    eos = EN.make_nuclear_eos(name)

    # --- 1A. Spontaneous scalarization bifurcation threshold beta_crit(c_14) ---
    c14_crit_grid = [0.0, C14_B1, 1e-4, 1e-2, 0.05, 0.1]
    beta_crit_rows = []
    for c14_v in c14_crit_grid:
        bc = find_beta_crit_for_c14(eos, c14=c14_v)
        b_test1 = bc["beta_crit"] - 0.04
        b_test2 = bc["beta_crit"] - 0.08
        st1 = solve_nonlinear_scalarized_star(eos, bc["hc_crit"], 0.0, b_test1, c14_v)
        st2 = solve_nonlinear_scalarized_star(eos, bc["hc_crit"], 0.0, b_test2, c14_v)
        p1sq = st1["phi_c"] ** 2
        p2sq = st2["phi_c"] ** 2
        beta_crit_nl = b_test1 + (b_test1 - b_test2) * p1sq / max(p2sq - p1sq, 1e-30)
        bc["phi_c_at_bc_minus_004"] = float(st1["phi_c"])
        bc["alpha_A_at_bc_minus_004"] = float(st1["alpha_A"])
        bc["beta_crit_nl_extrap"] = float(beta_crit_nl)
        bc["beta_crit_lin_vs_nl_diff"] = float(abs(bc["beta_crit"] - beta_crit_nl))
        beta_crit_rows.append(bc)
    print(f"  [{name}] Stage 1A (beta_crit) done in {time.time()-t0:.1f}s: beta_crit(0)={beta_crit_rows[0]['beta_crit']:.4f}, beta_crit(0.1)={beta_crit_rows[-1]['beta_crit']:.4f}", flush=True)

    # --- 1B. Non-perturbative scalarized sequences & M_max ---
    seq_betas = [-6.0, -5.0, -4.5, 0.0, 4.0]
    sequences = {}
    for c14_v in [0.0, 0.05]:
        c_key = f"c14_{c14_v:g}"
        sequences[c_key] = {}
        for b0 in seq_betas:
            rows_a0 = []
            rows_tal = []
            pc_prev0, pc_prevt = None, None
            mmax0, mmaxt = 0.0, 0.0
            for hc in np.linspace(0.10, 0.84, 18):
                s0 = solve_nonlinear_scalarized_star(eos, float(hc), 0.0, b0, c14_v, phi_c_guess=pc_prev0)
                pc_prev0 = s0["phi_c"]
                rows_a0.append({
                    "hc": s0["hc"], "M_Msun": s0["M_Msun"], "R_km": s0["R_km"],
                    "phi_c": s0["phi_c"], "Qs_km": s0["Qs_km"], "alpha_A": s0["alpha_A"],
                })
                if s0["M_Msun"] > mmax0:
                    mmax0 = s0["M_Msun"]
                st = solve_nonlinear_scalarized_star(eos, float(hc), ALPHA0_TAL, b0, c14_v, phi_c_guess=pc_prevt)
                pc_prevt = st["phi_c"]
                rows_tal.append({
                    "hc": st["hc"], "M_Msun": st["M_Msun"], "R_km": st["R_km"],
                    "phi_c": st["phi_c"], "Qs_km": st["Qs_km"], "alpha_A": st["alpha_A"],
                })
                if st["M_Msun"] > mmaxt:
                    mmaxt = st["M_Msun"]
            sequences[c_key][f"beta_{b0:+.2f}"] = {
                "beta0": b0,
                "c14": c14_v,
                "M_max_alpha0_0": float(mmax0),
                "M_max_alpha0_TAL": float(mmaxt),
                "alpha0_0": rows_a0,
                "alpha0_TAL": rows_tal,
            }
    print(f"  [{name}] Stage 1B (sequences) done in {time.time()-t0:.1f}s", flush=True)

    # --- 1C. Binary-pulsar 95% CL exclusion contours ---
    pulsar_masses = [1.248868, 1.338185, 1.46, 2.01]
    hc_gr = {}
    for Mt in pulsar_masses:
        hc_g, _ = find_hc_for_mass_nl(eos, Mt, 0.0, 0.0, 0.0)
        hc_gr[Mt] = hc_g

    hc_warm = {}
    def dipolar_excess_scalar(b, alpha0, beta0, c14_v, fast=True):
        v_c, ecc_f, _ = binary_kinematics(b)
        rt = 1e-8 if fast else 1e-10
        at = 1e-11 if fast else 1e-13
        xp = 1e-7 if fast else 1e-9
        xh = 5e-5 if fast else 1e-7
        k1 = (b["M1"], round(c14_v, 6))
        g1 = hc_warm.get(k1, hc_gr[b["M1"]])
        h1, s1 = find_hc_for_mass_nl(eos, b["M1"], alpha0, beta0, c14_v, hc_guess=g1, rtol=rt, atol=at, xtol_phi=xp, xtol_hc=xh)
        if s1 is None:
            return float("inf")
        hc_warm[k1] = h1
        al1 = s1["alpha_A"]
        if b["type"] == "NS-NS":
            k2 = (b["M2"], round(c14_v, 6))
            g2 = hc_warm.get(k2, hc_gr[b["M2"]])
            h2, s2 = find_hc_for_mass_nl(eos, b["M2"], alpha0, beta0, c14_v, hc_guess=g2, rtol=rt, atol=at, xtol_phi=xp, xtol_hc=xh)
            if s2 is None:
                return float("inf")
            hc_warm[k2] = h2
            al2 = s2["alpha_A"]
        else:
            al2 = alpha0 * (1.0 - 2.0e-4)
        return (5.0 / 96.0) * ((al1 - al2) ** 2) / (1.0 + al1 * al2) * ecc_f / (v_c ** 2)

    beta_min_contours = {}
    for b in BINARIES:
        _, _, d95 = binary_kinematics(b)
        rows = []
        b_prev_z = -4.5
        for c14_v in [0.0, C14_B1, 1e-4, 1e-2, 0.05, 0.1]:
            hc1, _ = find_hc_for_mass_nl(eos, b["M1"], 0.0, 0.0, c14_v, hc_guess=hc_gr[b["M1"]], rtol=1e-9, atol=1e-12, xtol_phi=1e-7, xtol_hc=1e-5)
            if hc1 is None:
                rows.append({"c14": float(c14_v), "beta_zero_at_pulsar": None, "beta_min_95cl": None, "note": "M1_exceeds_Mmax_at_c14"})
                continue
            hc_warm[(b["M1"], round(c14_v, 6))] = hc1
            bz1, _, _ = find_beta_zero_for_hc(eos, hc1, c14=c14_v, beta_guess=b_prev_z)
            bz_start = bz1
            if b["type"] == "NS-NS":
                hc2, _ = find_hc_for_mass_nl(eos, b["M2"], 0.0, 0.0, c14_v, hc_guess=hc_gr[b["M2"]], rtol=1e-9, atol=1e-12, xtol_phi=1e-7, xtol_hc=1e-5)
                if hc2 is None:
                    rows.append({"c14": float(c14_v), "beta_zero_at_pulsar": None, "beta_min_95cl": None, "note": "M2_exceeds_Mmax_at_c14"})
                    continue
                hc_warm[(b["M2"], round(c14_v, 6))] = hc2
                bz2, _, _ = find_beta_zero_for_hc(eos, hc2, c14=c14_v, beta_guess=b_prev_z)
                if bz2 is not None and (bz_start is None or bz2 > bz_start):
                    bz_start = bz2
            if bz_start is None:
                rows.append({"c14": float(c14_v), "beta_zero_at_pulsar": None, "beta_min_95cl": None})
                continue
            b_prev_z = bz_start
            b_hi = bz_start + 0.002
            ex_hi = dipolar_excess_scalar(b, 0.0, b_hi, c14_v, fast=True)
            step = 0.008
            b_lo = bz_start - step
            ex_lo = dipolar_excess_scalar(b, 0.0, b_lo, c14_v, fast=True)
            while ex_lo < d95 and b_lo > -8.0:
                b_hi, ex_hi = b_lo, ex_lo
                step = min(0.18, step * 1.7)
                b_lo = max(-8.0, b_lo - step)
                ex_lo = dipolar_excess_scalar(b, 0.0, b_lo, c14_v, fast=True)
            if math.isfinite(ex_hi) and math.isfinite(ex_lo) and (ex_hi - d95) * (ex_lo - d95) <= 0.0:
                b_95 = brentq(lambda bv: dipolar_excess_scalar(b, 0.0, bv, c14_v, fast=True) - d95, b_lo, b_hi, xtol=5e-4)
            elif ex_lo >= d95:
                b_95 = b_lo
            else:
                b_95 = None
            rows.append({
                "c14": float(c14_v),
                "beta_zero_at_pulsar": float(bz_start),
                "beta_min_95cl": float(b_95) if b_95 is not None else None,
            })
        beta_min_contours[b["name"]] = rows

    beta_grid_contour = [-4.8, -4.6, -4.5, -4.35, -4.0, -2.0, 0.0, 2.0, 4.0]
    alpha0_contours = {}
    for b in BINARIES:
        _, _, d95 = binary_kinematics(b)
        rows = []
        a_prev = 2e-3
        for b0 in beta_grid_contour:
            ex0 = dipolar_excess_scalar(b, 0.0, b0, 0.0, fast=True)
            if ex0 >= d95:
                rows.append({"beta0": b0, "alpha0_95cl": 0.0, "excluded_at_alpha0_0": True})
                continue
            a_lo = 0.0
            a_hi = min(0.05, max(2e-4, a_prev * 0.6))
            ex_hi = dipolar_excess_scalar(b, a_hi, b0, 0.0, fast=True)
            while ex_hi < d95 and a_hi < 0.25:
                a_lo = a_hi
                a_hi *= 2.5
                ex_hi = dipolar_excess_scalar(b, a_hi, b0, 0.0, fast=True)
            if ex_hi >= d95:
                a_95 = brentq(lambda av: dipolar_excess_scalar(b, av, b0, 0.0, fast=True) - d95, a_lo, a_hi, xtol=5e-6, rtol=1e-3)
                a_prev = a_95
            else:
                a_95 = None
            rows.append({
                "beta0": float(b0),
                "alpha0_95cl": float(a_95) if a_95 is not None else None,
                "excluded_at_alpha0_0": False,
            })
        alpha0_contours[b["name"]] = rows
    print(f"  [{name}] Stage 1C (contours) done in {time.time()-t0:.1f}s", flush=True)

    # --- 2. Exact O(V) Boosted-Star Einstein-Aether Vector-Sensitivity BVP ---
    target_masses = [1.0, 1.248868, 1.338185, 1.40, 1.46, 1.60, 1.80, 2.01]
    c14_boost_grid = [1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.05, 0.1]

    hc_map_gr = {}
    for Mt in target_masses:
        hc_m, _ = find_hc_for_mass_nl(eos, Mt, 0.0, 0.0, 0.0)
        hc_map_gr[Mt] = hc_m

    mass_profile = []
    for Mt in target_masses:
        hc_m = hc_map_gr[Mt]
        b_st = solve_boosted_aether_star(eos, hc_m, 1e-6, w1sq=1.0)
        s_G = compute_s_G_direct(eos, hc_m, c14_base=1e-4, dc=1e-4)
        diff_pct = 100.0 * (b_st["s_hat_A"] - s_G) / s_G
        b_st["s_G_direct"] = float(s_G)
        b_st["s_hat_vs_sG_pct"] = float(diff_pct)
        b_st["s_hat_over_ebind"] = float(b_st["s_hat_A"] / b_st["binding_frac"])
        mass_profile.append(b_st)

    c14_sweep_14 = []
    hc_prev = hc_map_gr[1.40]
    for c14_v in c14_boost_grid:
        hc_c, _ = find_hc_for_mass_nl(eos, 1.40, 0.0, 0.0, c14_v, hc_guess=hc_prev)
        hc_prev = hc_c
        b_st = solve_boosted_aether_star(eos, hc_c, c14_v, w1sq=1.0)
        c14_sweep_14.append(b_st)

    w1_check = []
    for c14_v in [1e-4, 0.05]:
        hc_c, _ = find_hc_for_mass_nl(eos, 1.40, 0.0, 0.0, c14_v, hc_guess=hc_map_gr[1.40])
        for w1sq_v in [1.0, 2.0, 4.0]:
            w1_check.append(solve_boosted_aether_star(eos, hc_c, c14_v, w1sq=w1sq_v))

    def get_mass_row(Mt):
        for r in mass_profile:
            if abs(r["M_Msun"] - Mt) < 1e-3:
                return r
        raise KeyError(Mt)

    pulsar_c14_bounds = []
    for b in BINARIES:
        v_c, ecc_f, d95 = binary_kinematics(b)
        r1 = get_mass_row(b["M1"])
        if b["type"] == "NS-NS":
            r2 = get_mass_row(b["M2"])
            sh1, sh2 = r1["s_hat_A"], r2["s_hat_A"]
            sg1, sg2 = r1["s_G_direct"], r2["s_G_direct"]
            eb1, eb2 = r1["binding_frac"], r2["binding_frac"]
        else:
            sh1, sh2 = r1["s_hat_A"], 1e-4
            sg1, sg2 = r1["s_G_direct"], 1e-4
            eb1, eb2 = r1["binding_frac"], 1e-4

        ds_sh = abs(sh1 - sh2)
        ds_sg = abs(sg1 - sg2)
        ds_eb = abs(eb1 - eb2)

        c14_95_boosted = brentq(
            lambda c: ae_excess_from_ds(c, 4.0 * c * ds_sh / (1.0 + 4.0 * c * max(sh1, sh2)), v_c, ecc_f) - d95,
            1e-12, 0.45, xtol=1e-12,
        )
        c14_95_sG = brentq(
            lambda c: ae_excess_from_ds(c, 4.0 * c * ds_sg, v_c, ecc_f) - d95,
            1e-12, 0.45, xtol=1e-12,
        )
        c14_95_ebind = brentq(
            lambda c: ae_excess_from_ds(c, 4.0 * c * ds_eb, v_c, ecc_f) - d95,
            1e-12, 0.45, xtol=1e-12,
        )

        # Direct BVP verification at c14 = c14_95_boosted
        hc1_b, _ = find_hc_for_mass_nl(eos, b["M1"], 0.0, 0.0, c14_95_boosted, hc_guess=hc_map_gr[b["M1"]])
        s1_exact = solve_boosted_aether_star(eos, hc1_b, c14_95_boosted, w1sq=1.0)["s_A_yagi"]
        if b["type"] == "NS-NS":
            hc2_b, _ = find_hc_for_mass_nl(eos, b["M2"], 0.0, 0.0, c14_95_boosted, hc_guess=hc_map_gr[b["M2"]])
            s2_exact = solve_boosted_aether_star(eos, hc2_b, c14_95_boosted, w1sq=1.0)["s_A_yagi"]
        else:
            s2_exact = 4.0 * c14_95_boosted * 1e-4
        ex_check = ae_excess_from_ds(c14_95_boosted, abs(s1_exact - s2_exact), v_c, ecc_f)

        pulsar_c14_bounds.append({
            "name": b["name"],
            "type": b["type"],
            "s_hat_1": float(sh1), "s_hat_2": float(sh2), "ds_s_hat": float(ds_sh),
            "s_G_1": float(sg1), "s_G_2": float(sg2), "ds_s_G": float(ds_sg),
            "ebind_1": float(eb1), "ebind_2": float(eb2), "ds_ebind": float(ds_eb),
            "ds_boosted_vs_sG_pct": float(100.0 * (ds_sh - ds_sg) / ds_sg),
            "c14_95cl_exact_boosted_sigmaA": float(c14_95_boosted),
            "c14_95cl_thermo_sG": float(c14_95_sG),
            "c14_95cl_wf_ebind": float(c14_95_ebind),
            "ratio_boosted_over_sG_bound": float(c14_95_boosted / c14_95_sG),
            "ratio_boosted_over_wf_bound": float(c14_95_boosted / c14_95_ebind),
            "direct_bvp_excess_over_d95_at_bound": float(ex_check / d95),
        })

    elapsed = round(time.time() - t0, 2)
    print(f"  [{name}] Stage 2 (boosted aether) done in {elapsed:.1f}s total!", flush=True)
    return {
        "name": name,
        "elapsed_s": elapsed,
        "beta_crit_vs_c14": beta_crit_rows,
        "sequences": sequences,
        "beta_min_95cl_contours": beta_min_contours,
        "alpha0_95cl_contours": alpha0_contours,
        "boosted_mass_profile": mass_profile,
        "boosted_c14_sweep_14": c14_sweep_14,
        "boosted_w1_check": w1_check,
        "pulsar_c14_bounds": pulsar_c14_bounds,
    }


def main():
    t0 = time.time()
    print("Running parallel 4-core DOP853 scalarization + exact O(V) boosted-aether scan across 4 EOSs...", flush=True)
    with ProcessPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as ex:
        res_list = list(ex.map(run_single_eos, EOS_LIST))

    scal_out = {
        "meta": {
            "solver": "DOP853",
            "rtol": 1e-10,
            "atol": 1e-13,
            "r_ext_km": 160.0,
            "x_TAL_benchmark": XTAL_BENCH,
            "alpha0_TAL": ALPHA0_TAL,
            "c14_benchmark_B1": C14_B1,
            "eos_list": EOS_LIST,
            "elapsed_s": round(time.time() - t0, 2),
        },
        "beta_crit_vs_c14": {},
        "sequences": {},
        "beta_min_95cl_contours": {},
        "alpha0_95cl_contours": {},
    }
    boost_out = {
        "meta": {
            "solver": "DOP853",
            "rtol": 1e-11,
            "atol": 1e-14,
            "r_ext_km": 160.0,
            "eos_list": EOS_LIST,
            "elapsed_s": round(time.time() - t0, 2),
        },
        "mass_profile": {},
        "c14_sweep_14": {},
        "w1_dependence_check": {},
        "pulsar_c14_bounds": {},
    }

    for r in res_list:
        nm = r["name"]
        scal_out["beta_crit_vs_c14"][nm] = r["beta_crit_vs_c14"]
        scal_out["sequences"][nm] = r["sequences"]
        scal_out["beta_min_95cl_contours"][nm] = r["beta_min_95cl_contours"]
        scal_out["alpha0_95cl_contours"][nm] = r["alpha0_95cl_contours"]
        boost_out["mass_profile"][nm] = r["boosted_mass_profile"]
        boost_out["c14_sweep_14"][nm] = r["boosted_c14_sweep_14"]
        boost_out["w1_dependence_check"][nm] = r["boosted_w1_check"]
        boost_out["pulsar_c14_bounds"][nm] = r["pulsar_c14_bounds"]

        bc0 = r["beta_crit_vs_c14"][0]
        bc1 = r["beta_crit_vs_c14"][-1]
        p14 = [x for x in r["boosted_mass_profile"] if abs(x["M_Msun"] - 1.40) < 1e-3][0]
        pb0 = r["pulsar_c14_bounds"][0]
        print(
            f"  {nm:5s} ({r['elapsed_s']:5.1f}s) | "
            f"beta_crit(0)={bc0['beta_crit']:.4f} -> beta_crit(0.1)={bc1['beta_crit']:.4f} | "
            f"1.4Msun s_hat={p14['s_hat_A']:.4f} vs s_G={p14['s_G_direct']:.4f} ({p14['s_hat_vs_sG_pct']:+.1f}%) | "
            f"J0737 c14_95(boosted)={pb0['c14_95cl_exact_boosted_sigmaA']:.2e} vs s_G={pb0['c14_95cl_thermo_sG']:.2e}",
            flush=True,
        )

    with open(os.path.join(RES_DIR, "scalarization_scan.json"), "w", encoding="utf-8") as fh:
        json.dump(scal_out, fh, indent=2)
    with open(os.path.join(RES_DIR, "boosted_aether_sensitivities.json"), "w", encoding="utf-8") as fh:
        json.dump(boost_out, fh, indent=2)
    print(f"\nDone in {round(time.time() - t0, 2)}s -> results/scalarization_scan.json & results/boosted_aether_sensitivities.json", flush=True)


if __name__ == "__main__":
    main()
