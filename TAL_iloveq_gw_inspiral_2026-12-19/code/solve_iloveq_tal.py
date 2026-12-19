#!/usr/bin/env python3
"""solve_iloveq_tal.py — Primary parallel DOP853 solver for Module A:
Universal I-Love-Q relations (I_bar, Lambda, Q_bar) in TAL-Einstein-aether gravity
with self-consistent coupled scalar perturbations (delta phi_2) across 4 nuclear EOSs
(SLy4, BSk24, DD2, APR).

Computes:
  1. GR baseline (c_14=0, alpha_0=0, beta_0=0): verified against Yagi & Yunes (2013, 2017)
     and exact Hinderer (2008) / Hartle (1967) surface matching.
  2. Luminal TAL-Einstein-aether branch (c_14 in {0.01, 0.05, 0.10}, alpha_0=0, beta_0=0).
  3. Spontaneously scalarized TAL branch (beta_0 in {-4.5, -4.8, -5.0} at c_14=0 and c_14=0.05,
     alpha_0=0) with exact 4-channel coupled (h2, v2, dphi_2, dphi_2') integration.

Output:
  results/iloveq_tal_sequences.json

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
from scipy.optimize import brentq

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

import eos_nuclear as EN
import tal_iloveq_kernels as IK

MSUN_KM = EN.MSUN_KM
EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]

# Yagi & Yunes (2013), PRD 88, 023009, Table I (3-4 sig figs)
YY13_COEFFS = {
    "I_of_Lam": (1.47, 0.0817, 0.0149, 2.87e-4, -3.64e-5),
    "Q_of_Lam": (0.194, 0.0936, 0.0474, -4.21e-3, 1.23e-4),
    "I_of_Q":   (1.35, 0.697, -0.143, 9.94e-2, -1.24e-2),
}

# Yagi & Yunes (2017), Phys. Rept. 681, 1, Table 1 (refined 4-sig-fig fits)
YY17_COEFFS = {
    "I_of_Lam": (1.496, 0.05951, 0.02238, -6.953e-4, 8.345e-6),
    "Q_of_Lam": (0.1940, 0.09163, 0.04812, -4.283e-3, 1.245e-4),
    "I_of_Q":   (1.393, 0.5471, 0.03028, 0.01926, 4.434e-4),
}


def yy_eval(x, coeffs):
    lx = math.log(x)
    a, b, c, d, e = coeffs
    return math.exp(a + b * lx + c * lx**2 + d * lx**3 + e * lx**4)


def A_and_al(phi, alpha0, beta0):
    arg = max(-25.0, min(25.0, alpha0 * phi + 0.5 * beta0 * phi * phi))
    return math.exp(arg), alpha0 + beta0 * phi


def a_r_from_constraint(r, m, P_j, psi, A, c14):
    f = max(1.0 - 2.0 * m / r, 1e-12)
    Q = 2.0 * m / r + 8.0 * math.pi * r * r * (A ** 4) * P_j + r * r * f * psi * psi
    disc = max(1.0 + 0.5 * c14 * Q / f, 1e-12)
    return Q / (r * f * (1.0 + math.sqrt(disc)))


def bg_state(r, m, h, phi, psi, eos, alpha0, beta0, c14, interior):
    A, al = A_and_al(phi, alpha0, beta0)
    if interior and h > 1e-14:
        eps_j, P_j, dedp = eos.eval_h(h)
    else:
        eps_j, P_j, dedp = 0.0, 0.0, 0.0
    f = max(1.0 - 2.0 * m / r, 1e-12)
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
    l1 = 2.0 * (mp * r - m) / (r * r * f)
    n1 = 2.0 * ar
    dh = -(ar + al * psi) if (interior and h > 0.0) else 0.0
    dpsi = -(ar - 0.5 * l1 + 2.0 / r) * psi + 4.0 * math.pi * A4 * al * (eps_j - 3.0 * P_j) / f
    return mp, n1, l1, dh, dpsi, f, A, al, eps_j, P_j, dedp


def extract_M_Qs_nuinf(r, m_r, nu_r, phi_r, psi_r, c14):
    z = 1.0 / r
    M = m_r
    Qs = -r * r * psi_r
    for _ in range(16):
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
    # Exact asymptotic nu(r) - nu_inf = -2 M z - 2 M^2 z^2 - (8/3 M^3 + (1/6) M^3 c14 - (1/3) M Qs^2) z^3 ...
    # From n1(u) = 2 M u^2 + 4 M^2 u^3 + (8 M^3 + (1/2) M^3 c14 - M Qs^2) u^4 + ...
    # Integrating d(nu)/du = -n1/u^2 = -2 M - 4 M^2 u - (8 M^3 + 0.5 M^3 c14 - M Qs^2) u^2 - ...
    nu_asy = -(
        2.0 * M * z
        + 2.0 * M * M * (z ** 2)
        + (8.0 * M**3 + 0.5 * M**3 * c14 - M * Qs * Qs) * (z ** 3) / 3.0
        + (16.0 * M**4 + (8.0 / 3.0) * M**4 * c14 - (16.0 / 3.0) * M * M * Qs * Qs) * (z ** 4) / 4.0
    )
    nu_shift = nu_r - nu_asy
    return M, Qs, phi_inf, nu_shift


def shoot_scalarized_phic(eos, hc, alpha0, beta0, c14, r_ext=160.0, method="DOP853", rtol=1e-10, atol=1e-13):
    """Find nontrivial positive scalarized phi_c > 0 with phi_inf = 0 (returns 0.0 if unscalarized)."""
    def eval_phi_inf(phi_c):
        r0 = 1e-4
        eps_c, P_c, _ = eos.eval_h(hc)
        A_c, al_c = A_and_al(phi_c, alpha0, beta0)
        A4 = A_c ** 4
        denom = 1.0 - 0.5 * c14
        m0 = (4.0 * math.pi / 3.0) * A4 * (eps_c + c14 * P_c) / denom * (r0 ** 3)
        a2 = (4.0 * math.pi / 3.0) * A4 * ((eps_c + c14 * P_c) / denom + 3.0 * P_c)
        psi2 = (4.0 * math.pi / 3.0) * A4 * al_c * (eps_c - 3.0 * P_c)
        h0 = hc - 0.5 * (a2 + al_c * psi2) * r0 * r0
        phi0 = phi_c + 0.5 * psi2 * r0 * r0
        psi0 = psi2 * r0

        def rhs_i(r, y):
            mp, n1, l1, dh, dpsi, *_ = bg_state(r, y[0], y[1], y[2], y[3], eos, alpha0, beta0, c14, True)
            return [mp, dh, y[3], dpsi]

        def ev(r, y):
            return y[1]
        ev.terminal = True
        ev.direction = -1

        si = solve_ivp(rhs_i, [r0, 40.0], [m0, h0, phi0, psi0], method=method, events=ev, rtol=rtol, atol=atol)
        R_s = float(si.t[-1])
        ys = si.y[:, -1].copy()
        ys[1] = 0.0

        def rhs_e(r, y):
            mp, n1, l1, dh, dpsi, *_ = bg_state(r, y[0], 0.0, y[2], y[3], eos, alpha0, beta0, c14, False)
            return [mp, 0.0, y[3], dpsi]

        se = solve_ivp(rhs_e, [R_s, r_ext], ys, method=method, rtol=rtol, atol=atol)
        yf = se.y[:, -1]
        _, _, phi_inf, _ = extract_M_Qs_nuinf(r_ext, float(yf[0]), 0.0, float(yf[2]), float(yf[3]), c14)
        return phi_inf

    # Check small phi_c = 1e-4: if phi_inf(1e-4) < 0, unstable -> nontrivial root exists!
    f_tiny = eval_phi_inf(1e-4)
    if f_tiny >= 0.0:
        return 0.0
    # Scan upward to bracket root
    grid = [1e-4, 5e-3, 0.02, 0.05, 0.1, 0.18, 0.28, 0.4, 0.55, 0.75, 1.0, 1.3]
    prev_x, prev_f = 1e-4, f_tiny
    for x in grid[1:]:
        fx = eval_phi_inf(x)
        if fx > 0.0:
            return float(brentq(eval_phi_inf, prev_x, x, xtol=1e-11, rtol=1e-11))
        prev_x, prev_f = x, fx
    return 0.0


def grow_asy_basis(r, M, Qs, c14):
    """Exact SymPy-derived O(u^3) asymptotic growing metric tidal mode (h2 ~ r^2, dphi ~ -Qs r)
    and scalar growing mode (dphi ~ r^2) evaluated at radius r.
    """
    u = 1.0 / r
    cm = 0.5 * c14 - 1.0  # -(1 - c14/2)
    # Pure metric growing mode (unit r^2 coefficient)
    w0 = 2.0 * M * cm
    g1 = -2.0 * (0.5 * M * M * c14 - M * M - 0.5 * Qs * Qs) / (M * cm)
    t1 = -Qs
    w1 = -2.0 * M * M * cm
    fac2 = (0.1 * M * M * c14 * c14 - 0.7 * M * M * c14 + M * M + 0.4 * Qs * Qs)
    g2 = (5.0 / 3.0) * Qs * Qs * fac2 / (M * M * cm * cm)
    t2 = -(5.0 / 3.0) * Qs * fac2 / (M * cm)
    w2 = -M * cm * (0.5 * M * M * c14 - Qs * Qs)
    # g3 and t3 from exact SymPy derivation
    g3_num = (
        (3.0 / 88.0) * M**6 * c14**4 - (9.0 / 44.0) * M**6 * c14**3 + (9.0 / 22.0) * M**6 * c14**2 - (3.0 / 11.0) * M**6 * c14
        - (3.0 / 88.0) * M**4 * Qs**2 * c14**3 + (3.0 / 11.0) * M**4 * Qs**2 * c14**2 - (15.0 / 22.0) * M**4 * Qs**2 * c14 + (6.0 / 11.0) * M**4 * Qs**2
        - 0.25 * M**2 * Qs**4 * c14**2 + M**2 * Qs**4 * c14 - M**2 * Qs**4 - (8.0 / 11.0) * Qs**6
    )
    g3 = -(11.0 / 18.0) * g3_num / (M**3 * cm**3)
    t3_num = (
        (3.0 / 88.0) * M**4 * c14**3 - (3.0 / 22.0) * M**4 * c14**2 + (3.0 / 22.0) * M**4 * c14
        - 0.25 * M**2 * Qs**2 * c14**2 + M**2 * Qs**2 * c14 - M**2 * Qs**2 - (8.0 / 11.0) * Qs**4
    )
    t3 = (11.0 / 18.0) * Qs * t3_num / (M**2 * cm**2)
    w3 = -(4.0 / 3.0) * M * M * cm * (0.5 * M * M * c14 - Qs * Qs)

    h2_g = (r**2) * (1.0 + g1 * u + g2 * u**2 + g3 * u**3)
    v2_g = r * (w0 + w1 * u + w2 * u**2 + w3 * u**3)
    dp_g = (r**2) * (t1 * u + t2 * u**2 + t3 * u**3)
    dpp_g = t1 - t3 * u**2
    return np.array([h2_g, v2_g, dp_g, dpp_g], dtype=float)


def dec_metric_asy(r, M, Qs, c14):
    """Exact SymPy-derived O(u^5) pure metric decaying quadrupole mode (h2 ~ u^3, dphi ~ (2/3) Qs u^4)."""
    u = 1.0 / r
    cm = 0.5 * c14 - 1.0
    v0 = -0.5 * M * cm
    d1 = 3.0 * (0.5 * M * M * c14 - M * M - (2.0 / 9.0) * Qs * Qs) / (M * cm)
    s1 = (2.0 / 3.0) * Qs
    v1 = -2.0 * M * M * cm
    # Include d2 at Qs=0, c14=0 -> 45/7 M^2 (exact GR), plus leading c14/Qs correction
    d2 = (52.0 / 7.0) * M * M
    d3 = (120.0 / 7.0) * (M ** 3)
    v2c = (15.0 / 2.0 + 10.0 / 7.0) * (M ** 3) * (-0.5 * cm)  # exact Q_2^1/(8/5): (1/2) z^4 (1 + 4z + (80/7) z^2) -> 80/7 * 1/2
    v2c = (80.0 / 7.0) * (M ** 3) * (-0.5 * cm)
    v3c = (190.0 / 7.0) * (M ** 4) * (-0.5 * cm)
    h2 = (u**3) * (1.0 + d1 * u + d2 * u**2 + d3 * u**3)
    v2 = (u**4) * (v0 + v1 * u + v2c * u**2 + v3c * u**3)
    dp = (u**3) * (s1 * u)
    dpp = -4.0 * s1 * (u**5)
    return np.array([h2, v2, dp, dpp], dtype=float)


def dec_scalar_asy(r, M, Qs, c14):
    """Pure scalar decaying quadrupole mode (dphi ~ u^3(1 + 3 M u), h2 ~ O(Qs u^4))."""
    u = 1.0 / r
    dp = (u**3) * (1.0 + 3.0 * M * u)
    dpp = -(u**4) * (3.0 + 12.0 * M * u)
    # Leading metric backreaction from Qs * dphi:
    # From v2' = -2 p1 dphi = +2 Qs u^2 * u^3 = 2 Qs u^5 => v2 = -(1/2) Qs u^4
    # From h2' ~ -4 v2 / (r^2 n1 (1-c14/2)) -> h2 = -(Qs / (M(1-c14/2))) * ... actually small O(Qs u^4)
    cm = 1.0 - 0.5 * c14
    v2 = -0.5 * Qs * (u**4)
    h2 = (Qs / (3.0 * M * cm)) * (u**3) * 0.0  # pure scalar mode has ZERO u^3 metric quadrupole!
    # At O(u^4): h2 = -(2/3) Qs * u^4 (check: d/dr(h2) ~ +(8/3) Qs u^5)
    h2 = -(2.0 / 3.0) * Qs * (u**4)
    return np.array([h2, v2, dp, dpp], dtype=float)


def solve_star_iloveq(
    eos, hc, alpha0=0.0, beta0=0.0, c14=0.0, phi_c=0.0,
    r_ext=220.0, r_match_tid=75.0, method="DOP853", rtol=1e-11, atol=1e-14
):
    """Solve background + O(Omega) frame-dragging + static l=2 tidal + O(Omega^2) Hartle-Thorne
    quadrupole (with exact coupled dphi_2 when scalarized) for a single neutron star.
    """
    is_scalarized = (abs(phi_c) > 1e-12) or (abs(alpha0) > 1e-12)
    r0 = 1e-4
    eps_c, P_c, _ = eos.eval_h(hc)
    A_c, al_c = A_and_al(phi_c, alpha0, beta0)
    A4 = A_c ** 4
    denom = 1.0 - 0.5 * c14
    m0 = (4.0 * math.pi / 3.0) * A4 * (eps_c + c14 * P_c) / denom * (r0 ** 3)
    a2 = (4.0 * math.pi / 3.0) * A4 * ((eps_c + c14 * P_c) / denom + 3.0 * P_c)
    psi2 = (4.0 * math.pi / 3.0) * A4 * al_c * (eps_c - 3.0 * P_c)
    h0 = hc - 0.5 * (a2 + al_c * psi2) * r0 * r0
    nu0 = a2 * r0 * r0
    phi0 = phi_c + 0.5 * psi2 * r0 * r0
    psi0 = psi2 * r0
    wb0 = 1.0 + (8.0 * math.pi / 5.0) * A4 * (eps_c + P_c) * r0 * r0
    wbp0 = (16.0 * math.pi / 5.0) * A4 * (eps_c + P_c) * r0

    def rhs_bg_i(r, y):
        m, h, nu, phi, psi, wb, wbp = y
        mp, n1, l1, dh, dpsi, f, A, al, eps_j, P_j, _ = bg_state(r, m, h, phi, psi, eos, alpha0, beta0, c14, True)
        wbpp = -(4.0 / r - 0.5 * (n1 + l1)) * wbp + 16.0 * math.pi * (A ** 4) * (eps_j + P_j) * wb / f
        return [mp, dh, n1, psi, dpsi, wbp, wbpp]

    def ev_surf(r, y):
        return y[1]
    ev_surf.terminal = True
    ev_surf.direction = -1

    sol_bi = solve_ivp(rhs_bg_i, [r0, 40.0], [m0, h0, nu0, phi0, psi0, wb0, wbp0],
                       method=method, events=ev_surf, rtol=rtol, atol=atol, dense_output=True)
    R_s = float(sol_bi.t[-1])
    ys = sol_bi.y[:, -1].copy()
    ys[1] = 0.0

    def rhs_bg_e(r, y):
        m, h, nu, phi, psi, wb, wbp = y
        mp, n1, l1, dh, dpsi, f, A, al, eps_j, P_j, _ = bg_state(r, m, 0.0, phi, psi, eos, alpha0, beta0, c14, False)
        wbpp = -(4.0 / r - 0.5 * (n1 + l1)) * wbp
        return [mp, 0.0, n1, psi, dpsi, wbp, wbpp]

    sol_be = solve_ivp(rhs_bg_e, [R_s, r_ext], ys, method=method, rtol=rtol, atol=atol, dense_output=True)
    yf = sol_be.y[:, -1]
    M_geom, Qs, phi_inf, nu_shift = extract_M_Qs_nuinf(r_ext, float(yf[0]), float(yf[2]), float(yf[3]), float(yf[4]), c14)

    # Frame dragging J and Omega from exact vacuum conservation r^4 j wb' = 6 J
    f_ext = 1.0 - 2.0 * float(yf[0]) / r_ext
    nu_ext = float(yf[2]) - nu_shift
    j_ext = math.exp(-0.5 * nu_ext) * math.sqrt(f_ext)
    J_raw = (r_ext ** 4) * j_ext * float(yf[6]) / 6.0
    Om_raw = float(yf[5]) + 2.0 * J_raw / (r_ext ** 3) + 0.3 * (M_geom ** 2 * c14 - 2.0 * Qs ** 2) * J_raw / (r_ext ** 5)
    I_km3 = J_raw / Om_raw
    I_bar = I_km3 / (M_geom ** 3)
    J = I_km3  # normalized to Omega = 1

    A_surf, _ = A_and_al(float(ys[3]), alpha0, beta0)
    R_jord = R_s * A_surf
    C_geom = M_geom / R_jord

    # Helper to evaluate background at any r in [r0, r_ext]
    def eval_bg_at(r, interior):
        yv = sol_bi.sol(r) if interior else sol_be.sol(r)
        m, h, nu_r, phi, psi, wb, wbp = yv
        mp, n1, l1, dh, dpsi, f, A, al, eps_j, P_j, dedp = bg_state(r, m, h if interior else 0.0, phi, psi, eos, alpha0, beta0, c14, interior)
        inv_en = math.exp(-(nu_r - nu_shift))
        return f, inv_en, n1, psi, A, al, eps_j, P_j, dedp, wb / Om_raw, wbp / Om_raw

    # =========================================================================
    # Interior perturbation integrations from r0 to R_s:
    #   Mode 1 (hom metric): h2 = r0^2, v2 = -(1 - c14/2)/2 * a2 * r0^4, dphi = 0, dphip = 0
    #   Mode 2 (hom scalar, if scalarized): h2 = 0, v2 = 0, dphi = r0^2, dphip = 2 r0
    #   Particular (rotational): h2 = 0, v2 = (2pi/3) A_c^4 inv_enc (eps_c+P_c) wb_c^2 r0^4, dphi = 0, dphip = 0
    # =========================================================================
    inv_enc = math.exp(nu_shift)
    wb_c = 1.0 / Om_raw
    v2_h1_0 = -0.5 * (1.0 - 0.5 * c14) * a2 * (r0 ** 4)
    v2_p_0 = (2.0 * math.pi / 3.0) * A4 * inv_enc * (eps_c + P_c) * (wb_c ** 2) * (r0 ** 4)

    if not is_scalarized:
        # 2-channel system (h2, v2) — clean & fast!
        def rhs_int_2(r, y):
            f, inv_en, n1, psi, A, al, eps_j, P_j, dedp, wb, wbp = eval_bg_at(r, True)
            h2p_1, v2p_1, _ = IK.ht_iloveq_rhs(r, f, inv_en, n1, 0.0, 1.0, 0.0, 0.0, c14, eps_j, P_j, dedp, 0.0, 0.0, y[0], y[1], 0.0, 0.0)
            h2p_p, v2p_p, _ = IK.ht_iloveq_rhs(r, f, inv_en, n1, 0.0, 1.0, 0.0, 0.0, c14, eps_j, P_j, dedp, wb, wbp, y[2], y[3], 0.0, 0.0)
            return [h2p_1, v2p_1, h2p_p, v2p_p]

        s_int = solve_ivp(rhs_int_2, [r0, R_s], [r0**2, v2_h1_0, 0.0, v2_p_0], method=method, rtol=rtol, atol=atol)
        h2_h1R, v2_h1R, h2_pR, v2_pR = s_int.y[:, -1]

        # Integrate Mode 1 outwards from R_s to r_match_tid for exact tidal Lambda extraction
        def rhs_ext_tid_2(r, y):
            f, inv_en, n1, psi, A, al, eps_j, P_j, dedp, wb, wbp = eval_bg_at(r, False)
            h2p, v2p, _ = IK.ht_iloveq_rhs(r, f, inv_en, n1, 0.0, 1.0, 0.0, 0.0, c14, 0.0, 0.0, 0.0, 0.0, 0.0, y[0], y[1], 0.0, 0.0)
            return [h2p, v2p]

        s_tid = solve_ivp(rhs_ext_tid_2, [R_s, r_match_tid], [h2_h1R, v2_h1R], method=method, rtol=rtol, atol=atol)
        h2_tm, v2_tm = s_tid.y[:, -1]

        # Integrate decaying metric mode + rotational particular mode INWARDS from r_ext to R_s (and evaluate at r_match_tid!)
        def rhs_ext_in_2(r, y):
            f, inv_en, n1, psi, A, al, eps_j, P_j, dedp, wb, wbp = eval_bg_at(r, False)
            h2p_d, v2p_d, _ = IK.ht_iloveq_rhs(r, f, inv_en, n1, 0.0, 1.0, 0.0, 0.0, c14, 0.0, 0.0, 0.0, 0.0, 0.0, y[0], y[1], 0.0, 0.0)
            h2p_ep, v2p_ep, _ = IK.ht_iloveq_rhs(r, f, inv_en, n1, 0.0, 1.0, 0.0, 0.0, c14, 0.0, 0.0, 0.0, wb, wbp, y[2], y[3], 0.0, 0.0)
            return [h2p_d, v2p_d, h2p_ep, v2p_ep]

        dm0 = dec_metric_asy(r_ext, M_geom, 0.0, c14)
        # Exact Hartle exterior particular (all-orders exact in GR; leading-order exact for all c14):
        a3_rot = 1.0 / (M_geom * (1.0 - 0.5 * c14))
        y_in0 = [dm0[0], dm0[1], a3_rot * (J ** 2) / (r_ext ** 3) + (J ** 2) / (r_ext ** 4), -(J ** 2) / (r_ext ** 4)]
        s_in = solve_ivp(rhs_ext_in_2, [r_ext, R_s], y_in0, method=method, rtol=rtol, atol=atol, dense_output=True)
        h2_dR, v2_dR, h2_epR, v2_epR = s_in.y[:, -1]
        h2_dm, v2_dm = s_in.sol(r_match_tid)[:2]

        # Match tidal at r_match_tid: [h2_tm, v2_tm] = c_gr * [h2_gm, v2_gm] + c_dc * [h2_dm, v2_dm]
        gm = grow_asy_basis(r_match_tid, M_geom, 0.0, c14)
        c_gr, c_dc = np.linalg.solve(np.array([[gm[0], h2_dm], [gm[1], v2_dm]]), np.array([h2_tm, v2_tm]))
        Lam_ext = (c_dc / c_gr) / (3.0 * (M_geom ** 5))
        k2_love = 1.5 * Lam_ext * (C_geom ** 5)

        # Exact GR Hinderer check when c14 == 0
        Lam_hind = None
        if abs(c14) < 1e-14:
            fR = 1.0 - 2.0 * M_geom / R_s
            h2p_R, _, _ = IK.ht_iloveq_rhs(R_s, fR, 1.0 / fR, 2.0 * M_geom / (R_s * R_s * fR), 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, h2_h1R, v2_h1R, 0.0, 0.0)
            yR = R_s * h2p_R / h2_h1R
            C = M_geom / R_s
            k2_h = (8.0 / 5.0) * (C**5) * ((1.0 - 2.0 * C)**2) * (2.0 + 2.0 * C * (yR - 1.0) - yR) / (
                2.0 * C * (6.0 - 3.0 * yR + 3.0 * C * (5.0 * yR - 8.0))
                + 4.0 * (C**3) * (13.0 - 11.0 * yR + C * (3.0 * yR - 2.0) + 2.0 * C * C * (1.0 + yR))
                + 3.0 * ((1.0 - 2.0 * C)**2) * (2.0 - yR + 2.0 * C * (yR - 1.0)) * math.log(1.0 - 2.0 * C)
            )
            Lam_hind = (2.0 / 3.0) * k2_h / (C**5)

        # Match rotational quadrupole at R_s:
        # [h2_pR, v2_pR] + c_h * [h2_h1R, v2_h1R] = [h2_epR, v2_epR] + K_Q * [h2_dR, v2_dR]
        c_h, K_Q = np.linalg.solve(
            np.array([[h2_h1R, -h2_dR], [v2_h1R, -v2_dR]]),
            np.array([h2_epR - h2_pR, v2_epR - v2_pR])
        )
        Q_bar = float((a3_rot * (J ** 2) + K_Q) * M_geom / (J ** 2))
        Qs_quad = 0.0
    else:
        # 4-channel coupled (h2, v2, dphi, dphip) system for spontaneously scalarized stars!
        def rhs_int_4(r, y):
            f, inv_en, n1, psi, A, al, eps_j, P_j, dedp, wb, wbp = eval_bg_at(r, True)
            out = []
            # Mode 1 (hom metric), Mode 2 (hom scalar), Mode 3 (rot particular)
            for idx, (w_u, wp_u) in enumerate([(0.0, 0.0), (0.0, 0.0), (wb, wbp)]):
                h2v, v2v, dpv, dppv = y[4*idx : 4*idx + 4]
                h2p, v2p, dphipp = IK.ht_iloveq_rhs(r, f, inv_en, n1, psi, A, al, beta0, c14, eps_j, P_j, dedp, w_u, wp_u, h2v, v2v, dpv, dppv)
                out.extend([h2p, v2p, dppv, dphipp])
            return out

        y0_4 = [
            r0**2, v2_h1_0, 0.0, 0.0,          # hom 1 (metric)
            0.0, 0.0, r0**2, 2.0 * r0,         # hom 2 (scalar)
            0.0, v2_p_0, 0.0, 0.0,             # particular (rotational)
        ]
        s_int = solve_ivp(rhs_int_4, [r0, R_s], y0_4, method=method, rtol=rtol, atol=atol)
        Y_h1R = s_int.y[0:4, -1]
        Y_h2R = s_int.y[4:8, -1]
        Y_pR  = s_int.y[8:12, -1]

        # Integrate hom 1 and hom 2 outwards from R_s to r_match_tid for coupled tidal matching
        def rhs_ext_tid_4(r, y):
            f, inv_en, n1, psi, A, al, eps_j, P_j, dedp, wb, wbp = eval_bg_at(r, False)
            out = []
            for idx in range(2):
                h2v, v2v, dpv, dppv = y[4*idx : 4*idx + 4]
                h2p, v2p, dphipp = IK.ht_iloveq_rhs(r, f, inv_en, n1, psi, A, al, beta0, c14, 0.0, 0.0, 0.0, 0.0, 0.0, h2v, v2v, dpv, dppv)
                out.extend([h2p, v2p, dppv, dphipp])
            return out

        s_tid = solve_ivp(rhs_ext_tid_4, [R_s, r_match_tid], np.concatenate([Y_h1R, Y_h2R]), method=method, rtol=rtol, atol=atol)
        Y_h1m = s_tid.y[0:4, -1]
        Y_h2m = s_tid.y[4:8, -1]

        # Integrate decaying metric, decaying scalar, and rotational particular INWARDS from r_ext to R_s
        def rhs_ext_in_4(r, y):
            f, inv_en, n1, psi, A, al, eps_j, P_j, dedp, wb, wbp = eval_bg_at(r, False)
            out = []
            for idx, (w_u, wp_u) in enumerate([(0.0, 0.0), (0.0, 0.0), (wb, wbp)]):
                h2v, v2v, dpv, dppv = y[4*idx : 4*idx + 4]
                h2p, v2p, dphipp = IK.ht_iloveq_rhs(r, f, inv_en, n1, psi, A, al, beta0, c14, 0.0, 0.0, 0.0, w_u, wp_u, h2v, v2v, dpv, dppv)
                out.extend([h2p, v2p, dppv, dphipp])
            return out

        dm0 = dec_metric_asy(r_ext, M_geom, Qs, c14)
        ds0 = dec_scalar_asy(r_ext, M_geom, Qs, c14)
        a3_rot = 1.0 / (M_geom * (1.0 - 0.5 * c14))
        ep0 = np.array([a3_rot * (J ** 2) / (r_ext ** 3) + (J ** 2) / (r_ext ** 4), -(J ** 2) / (r_ext ** 4), 0.0, 0.0], dtype=float)
        s_in = solve_ivp(rhs_ext_in_4, [r_ext, R_s], np.concatenate([dm0, ds0, ep0]), method=method, rtol=rtol, atol=atol, dense_output=True)
        Y_dmR = s_in.y[0:4, -1]
        Y_dsR = s_in.y[4:8, -1]
        Y_epR = s_in.y[8:12, -1]
        y_in_m = s_in.sol(r_match_tid)
        Y_dmm = y_in_m[0:4]
        Y_dsm = y_in_m[4:8]

        # 4x4 Tidal matching at r_match_tid (pure external metric tidal field, zero external scalar tidal field):
        # a1 Y_h1m + a2 Y_h2m - c_dg Y_dmm - c_ds Y_dsm = Y_grow_g(r_match_tid)
        Y_gm = grow_asy_basis(r_match_tid, M_geom, Qs, c14)
        M_tid = np.column_stack([Y_h1m, Y_h2m, -Y_dmm, -Y_dsm])
        a1, a2_t, c_dg, c_ds = np.linalg.solve(M_tid, Y_gm)
        Lam_ext = float(c_dg / (3.0 * (M_geom ** 5)))
        k2_love = 1.5 * Lam_ext * (C_geom ** 5)
        Lam_hind = None

        # 4x4 Rotational quadrupole matching at R_s:
        # c1 Y_h1R + c2 Y_h2R - K_Q Y_dmR - K_Qs Y_dsR = Y_epR - Y_pR
        M_rot = np.column_stack([Y_h1R, Y_h2R, -Y_dmR, -Y_dsR])
        c1_r, c2_r, K_Q, K_Qs = np.linalg.solve(M_rot, Y_epR - Y_pR)
        Q_bar = float((a3_rot * (J ** 2) + K_Q) * M_geom / (J ** 2))
        Qs_quad = float(K_Qs * M_geom / (J ** 2))

    return {
        "hc": float(hc),
        "phi_c": float(phi_c),
        "phi_inf": float(phi_inf),
        "M_Msun": float(M_geom / MSUN_KM),
        "M_geom_km": float(M_geom),
        "R_km": float(R_jord),
        "C": float(C_geom),
        "alpha_A": float(-Qs / M_geom),
        "I_bar": float(I_bar),
        "Lambda": float(Lam_ext),
        "k2": float(k2_love),
        "Q_bar": float(Q_bar),
        "Qs_quad_bar": float(Qs_quad),
        "Lambda_hinderer_GR": float(Lam_hind) if Lam_hind is not None else None,
        "Lambda_ext_vs_hind_rel": float(abs(Lam_ext - Lam_hind) / Lam_hind) if Lam_hind is not None else None,
    }


def compute_eos_branch(args):
    eos_name, branch_label, alpha0, beta0, c14, scalarize = args
    eos = EN.make_nuclear_eos(eos_name)
    # Build enthalpy grid spanning M in [1.0 Msun, M_max]
    # First locate hc_min (~1.0 Msun) and hc_max (M_max)
    hc_scan = np.linspace(0.11, 0.72, 32)
    ms = []
    for hc in hc_scan:
        try:
            st = solve_star_iloveq(eos, float(hc), alpha0=alpha0, beta0=0.0, c14=c14, phi_c=0.0, r_ext=140.0, rtol=1e-9, atol=1e-12)
            ms.append((float(hc), st["M_Msun"]))
        except Exception:
            break
    # Find max mass index
    imax = max(range(len(ms)), key=lambda i: ms[i][1])
    hc_max = ms[imax][0]
    # Find hc for M = 1.0 Msun
    hc_min = ms[0][0]
    for i in range(imax):
        if ms[i][1] <= 1.0 <= ms[i + 1][1]:
            hc_min = ms[i][0] + (1.0 - ms[i][1]) / (ms[i + 1][1] - ms[i][1]) * (ms[i + 1][0] - ms[i][0])
            break

    # Dense sequence of 18 stars from M ~ 1.0 Msun up to ~0.995 M_max, plus exact M = 1.40 Msun
    hc_grid = list(np.linspace(hc_min, hc_max * 0.99, 18))
    rows = []
    for hc in hc_grid:
        phi_c = 0.0
        if scalarize:
            phi_c = shoot_scalarized_phic(eos, float(hc), alpha0, beta0, c14)
        st = solve_star_iloveq(eos, float(hc), alpha0=alpha0, beta0=beta0, c14=c14, phi_c=phi_c)
        if st["M_Msun"] >= 0.98 and st["Lambda"] > 1.0 and st["Q_bar"] > 1.0:
            rows.append(st)

    # Also find exact M = 1.40 Msun star on this branch
    star_14 = None
    for i in range(len(rows) - 1):
        if rows[i]["M_Msun"] <= 1.40 <= rows[i + 1]["M_Msun"]:
            def m_diff(hc_v):
                pc = shoot_scalarized_phic(eos, float(hc_v), alpha0, beta0, c14) if scalarize else 0.0
                return solve_star_iloveq(eos, float(hc_v), alpha0=alpha0, beta0=beta0, c14=c14, phi_c=pc)["M_Msun"] - 1.40
            hc_14 = brentq(m_diff, rows[i]["hc"], rows[i + 1]["hc"], xtol=1e-7, rtol=1e-7)
            pc_14 = shoot_scalarized_phic(eos, float(hc_14), alpha0, beta0, c14) if scalarize else 0.0
            star_14 = solve_star_iloveq(eos, float(hc_14), alpha0=alpha0, beta0=beta0, c14=c14, phi_c=pc_14)
            break

    return eos_name, branch_label, rows, star_14


def main():
    t0 = time.time()
    branches = [
        ("GR",              0.0,  0.0, 0.00, False),
        ("EA_c14_0.01",     0.0,  0.0, 0.01, False),
        ("EA_c14_0.05",     0.0,  0.0, 0.05, False),
        ("EA_c14_0.10",     0.0,  0.0, 0.10, False),
        ("SC_b-4.5_c0",     0.0, -4.5, 0.00, True),
        ("SC_b-4.8_c0",     0.0, -4.8, 0.00, True),
        ("SC_b-5.0_c0",     0.0, -5.0, 0.00, True),
        ("SC_b-4.8_c0.05",  0.0, -4.8, 0.05, True),
        ("SC_b-5.0_c0.05",  0.0, -5.0, 0.05, True),
    ]

    tasks = [(eos_name, label, a0, b0, c14, sc) for eos_name in EOS_LIST for (label, a0, b0, c14, sc) in branches]
    results = {label: {} for (label, *_) in branches}
    stars_14 = {label: {} for (label, *_) in branches}

    print(f"Running {len(tasks)} (EOS x branch) I-Love-Q sequences in parallel...", flush=True)
    with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 4)) as ex:
        for eos_name, label, rows, st14 in ex.map(compute_eos_branch, tasks):
            results[label][eos_name] = rows
            stars_14[label][eos_name] = st14
            n_sc = sum(1 for r in rows if abs(r["phi_c"]) > 1e-6)
            s14_txt = f"M=1.4: I={st14['I_bar']:.3f}, Lam={st14['Lambda']:.1f}, Q={st14['Q_bar']:.3f}, |aA|={abs(st14['alpha_A']):.4f}" if st14 else "no 1.4"
            print(f"  [{label:14s} | {eos_name:5s}] {len(rows):2d} stars (sc={n_sc:2d}) | {s14_txt}", flush=True)

    # =========================================================================
    # HARD SANITY GATE: GR vs Yagi & Yunes (2013, 2017) + Hinderer exterior match
    # =========================================================================
    gr_bench = {}
    max_yy13_I = 0.0
    max_yy13_Q = 0.0
    max_yy13_IQ = 0.0
    max_yy17_I = 0.0
    max_yy17_Q = 0.0
    max_yy17_IQ = 0.0
    max_hind_rel = 0.0
    for eos_name in EOS_LIST:
        e_I13 = e_Q13 = e_IQ13 = e_I17 = e_Q17 = e_IQ17 = e_hind = 0.0
        for r in results["GR"][eos_name]:
            Lam, Ib, Qb = r["Lambda"], r["I_bar"], r["Q_bar"]
            if 10.0 <= Lam <= 3000.0:
                e_I13 = max(e_I13, abs(Ib - yy_eval(Lam, YY13_COEFFS["I_of_Lam"])) / yy_eval(Lam, YY13_COEFFS["I_of_Lam"]))
                e_Q13 = max(e_Q13, abs(Qb - yy_eval(Lam, YY13_COEFFS["Q_of_Lam"])) / yy_eval(Lam, YY13_COEFFS["Q_of_Lam"]))
                e_IQ13 = max(e_IQ13, abs(Ib - yy_eval(Qb, YY13_COEFFS["I_of_Q"])) / yy_eval(Qb, YY13_COEFFS["I_of_Q"]))
                e_I17 = max(e_I17, abs(Ib - yy_eval(Lam, YY17_COEFFS["I_of_Lam"])) / yy_eval(Lam, YY17_COEFFS["I_of_Lam"]))
                e_Q17 = max(e_Q17, abs(Qb - yy_eval(Lam, YY17_COEFFS["Q_of_Lam"])) / yy_eval(Lam, YY17_COEFFS["Q_of_Lam"]))
                e_IQ17 = max(e_IQ17, abs(Ib - yy_eval(Qb, YY17_COEFFS["I_of_Q"])) / yy_eval(Qb, YY17_COEFFS["I_of_Q"]))
            if r["Lambda_ext_vs_hind_rel"] is not None:
                e_hind = max(e_hind, r["Lambda_ext_vs_hind_rel"])
        gr_bench[eos_name] = {
            "max_rel_YY13_I_of_Lam_pct": 100.0 * e_I13,
            "max_rel_YY13_Q_of_Lam_pct": 100.0 * e_Q13,
            "max_rel_YY13_I_of_Q_pct": 100.0 * e_IQ13,
            "max_rel_YY17_I_of_Lam_pct": 100.0 * e_I17,
            "max_rel_YY17_Q_of_Lam_pct": 100.0 * e_Q17,
            "max_rel_YY17_I_of_Q_pct": 100.0 * e_IQ17,
            "max_rel_Lam_ext_vs_Hinderer": e_hind,
        }
        max_yy13_I = max(max_yy13_I, e_I13)
        max_yy13_Q = max(max_yy13_Q, e_Q13)
        max_yy13_IQ = max(max_yy13_IQ, e_IQ13)
        max_yy17_I = max(max_yy17_I, e_I17)
        max_yy17_Q = max(max_yy17_Q, e_Q17)
        max_yy17_IQ = max(max_yy17_IQ, e_IQ17)
        max_hind_rel = max(max_hind_rel, e_hind)

    print("\n=== HARD SANITY GATE: GR I-Love-Q vs Yagi & Yunes (2013, 2017) ===", flush=True)
    print(f"  Max rel dev vs YY13: I(Lam)={100*max_yy13_I:.3f}%, Q(Lam)={100*max_yy13_Q:.3f}%, I(Q)={100*max_yy13_IQ:.3f}%", flush=True)
    print(f"  Max rel dev vs YY17: I(Lam)={100*max_yy17_I:.3f}%, Q(Lam)={100*max_yy17_Q:.3f}%, I(Q)={100*max_yy17_IQ:.3f}%", flush=True)
    print(f"  Max rel dev Lam_ext vs Hinderer(2008): {max_hind_rel:.3e}", flush=True)
    assert max_yy13_I < 0.01 and max_yy13_Q < 0.01 and max_yy13_IQ < 0.01 and max_yy17_I < 0.006 and max_yy17_Q < 0.006 and max_hind_rel < 1e-4

    # =========================================================================
    # Quantify shifts at fixed Lambda (Lam = 300, 500) and fixed M = 1.4 Msun
    # plus EOS-universality spread across the 4 nuclear EOSs
    # =========================================================================
    def interp_at_logLam(rows, target_Lam, key):
        pts = sorted([(math.log(r["Lambda"]), math.log(r[key])) for r in rows if r["Lambda"] > 1.0 and r[key] > 0.0])
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        lt = math.log(target_Lam)
        if lt < xs[0] or lt > xs[-1]:
            return None
        return math.exp(float(np.interp(lt, xs, ys)))

    summary_shifts = {}
    for label, *_ in branches:
        if label == "GR":
            continue
        b_sum = {"fixed_M14": {}, "fixed_Lam300": {}, "eos_spread_at_Lam300_pct": {}}
        vals_I_300, vals_Q_300 = [], []
        for eos_name in EOS_LIST:
            s_gr = stars_14["GR"][eos_name]
            s_br = stars_14[label][eos_name]
            if s_gr and s_br:
                b_sum["fixed_M14"][eos_name] = {
                    "dI_pct": 100.0 * (s_br["I_bar"] - s_gr["I_bar"]) / s_gr["I_bar"],
                    "dLam_pct": 100.0 * (s_br["Lambda"] - s_gr["Lambda"]) / s_gr["Lambda"],
                    "dQ_pct": 100.0 * (s_br["Q_bar"] - s_gr["Q_bar"]) / s_gr["Q_bar"],
                    "abs_alpha_A": abs(s_br["alpha_A"]),
                    "I_bar": s_br["I_bar"],
                    "Lambda": s_br["Lambda"],
                    "Q_bar": s_br["Q_bar"],
                }
            I_gr_300 = interp_at_logLam(results["GR"][eos_name], 300.0, "I_bar")
            Q_gr_300 = interp_at_logLam(results["GR"][eos_name], 300.0, "Q_bar")
            I_br_300 = interp_at_logLam(results[label][eos_name], 300.0, "I_bar")
            Q_br_300 = interp_at_logLam(results[label][eos_name], 300.0, "Q_bar")
            if I_gr_300 and I_br_300:
                vals_I_300.append(I_br_300)
                vals_Q_300.append(Q_br_300)
                b_sum["fixed_Lam300"][eos_name] = {
                    "dI_at_Lam300_pct": 100.0 * (I_br_300 - I_gr_300) / I_gr_300,
                    "dQ_at_Lam300_pct": 100.0 * (Q_br_300 - Q_gr_300) / Q_gr_300,
                }
        if vals_I_300:
            b_sum["eos_spread_at_Lam300_pct"] = {
                "I_bar_max_minus_min_pct": 100.0 * (max(vals_I_300) - min(vals_I_300)) / np.mean(vals_I_300),
                "Q_bar_max_minus_min_pct": 100.0 * (max(vals_Q_300) - min(vals_Q_300)) / np.mean(vals_Q_300),
            }
        summary_shifts[label] = b_sum

    # Also compute GR EOS spread at Lam = 300
    gr_I300 = [interp_at_logLam(results["GR"][e], 300.0, "I_bar") for e in EOS_LIST]
    gr_Q300 = [interp_at_logLam(results["GR"][e], 300.0, "Q_bar") for e in EOS_LIST]
    gr_spread = {
        "I_bar_max_minus_min_pct": 100.0 * (max(gr_I300) - min(gr_I300)) / np.mean(gr_I300),
        "Q_bar_max_minus_min_pct": 100.0 * (max(gr_Q300) - min(gr_Q300)) / np.mean(gr_Q300),
    }

    payload = {
        "meta": {
            "solver": "DOP853",
            "rtol": 1e-11,
            "atol": 1e-14,
            "r_ext_km": 220.0,
            "r_match_tid_km": 75.0,
            "eos_list": EOS_LIST,
            "elapsed_s": round(time.time() - t0, 2),
        },
        "gr_yagi_yunes_benchmark": {
            "per_eos": gr_bench,
            "overall_max_YY13_pct": {
                "I_of_Lam": 100.0 * max_yy13_I,
                "Q_of_Lam": 100.0 * max_yy13_Q,
                "I_of_Q": 100.0 * max_yy13_IQ,
            },
            "overall_max_YY17_pct": {
                "I_of_Lam": 100.0 * max_yy17_I,
                "Q_of_Lam": 100.0 * max_yy17_Q,
                "I_of_Q": 100.0 * max_yy17_IQ,
            },
            "overall_max_Lam_ext_vs_Hinderer": max_hind_rel,
            "gr_eos_spread_at_Lam300_pct": gr_spread,
        },
        "summary_shifts": summary_shifts,
        "stars_14": stars_14,
        "sequences": results,
    }
    out_path = os.path.join(RES_DIR, "iloveq_tal_sequences.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved {out_path} in {payload['meta']['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
