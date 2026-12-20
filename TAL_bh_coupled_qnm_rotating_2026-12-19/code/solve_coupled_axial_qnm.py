#!/usr/bin/env python3
"""Coupled 2x2 metric-aether axial (odd-parity) QNM solver for TAL-Einstein-Aether black holes.

Uses TWO independent numerical methods:
  - Method 1 (Frequency Domain):
      (a) Exact compactified hyperboloidal Chebyshev spectral solver on sigma = r_MH/r in [0,1]
          for the luminal spin-1 slice s1^2 = 1.0 (zero PML, exact Scri+/H+ regularity).
      (b) Frequency-domain Perfectly Matched Layer (PML) Chebyshev spectral solver in exact
          horizon-penetrating aether time T on r in [r_s1, R_max] for ALL s1^2 in {1.0, 1.5, 2.0, 4.0},
          handling the two distinct characteristic speeds (s2 = 1 and s1 >= 1) and two distinct
          horizons (r_MH and r_s1 <= r_MH) simultaneously without coordinate singularities.
  - Method 2 (Time Domain):
      1+1D RK4 PDE evolution + Matrix-Pencil ringdown extraction:
      (a) Energy-conserving staggered-flux 2-channel wave solver in tortoise coordinate r_* (s1^2 = 1.0).
      (b) 4th-order finite-difference + 6th-order Kreiss-Oliger Hamiltonian solver in exact
          aether time T on r in [r_s1 - 0.08, r_max] (all s1^2 >= 1.0).

Also computes BOTH the decoupled-aether (0,0)-block benchmark and the geometric Regge-Wheeler
benchmark (matching 10.5281/zenodo.25430898) for direct quantitative comparison.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eig
from scipy.optimize import brentq

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODE_DIR = os.path.join(ROOT, "code")
RES_DIR = os.path.join(ROOT, "results")
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

import solve_slow_rotation_bh as SR
import tal_bh_rot_axial_kernels as RK

PERM = [0, 3, 1, 4, 2, 5]

LEAVER_EXACT = {
    2: 0.3736716844 - 0.0889623157j,
    3: 0.5994432884 - 0.0927030479j,
}


def cheb_diff_ab(N, a, b):
    """Chebyshev-Lobatto nodes on [a, b] and exact differentiation matrix d/dr."""
    k = np.arange(N + 1)
    x = np.cos(math.pi * k / N)
    r = 0.5 * (a + b) - 0.5 * (b - a) * x
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c = c * ((-1.0) ** k)
    X = np.tile(x, (N + 1, 1))
    D_x = np.outer(c, 1.0 / c) / (X.T - X + np.eye(N + 1))
    D_x -= np.diag(np.sum(D_x, axis=1))
    D_r = -(2.0 / (b - a)) * D_x
    return r, D_r


def eval_bg_ext(bg, r):
    """Evaluate background (e, ep, epp, f, fp, fpp, a, ap, app) with asymptotic continuation for r > r_max."""
    if r <= bg["r_max"] * 0.98:
        return [float(v) for v in SR.eval_bg(bg, r)]
    c14 = bg["c14"]
    e = 1.0 - 2.0 / r - (c14 / 6.0) / r**3
    ep = 2.0 / r**2 + (c14 / 2.0) / r**4
    epp = -4.0 / r**3 - (2.0 * c14) / r**5
    f, fp, fpp = 1.0, 0.0, 0.0
    a = 1.0 / math.sqrt(e)
    ap = -0.5 * ep / e**1.5
    app = (-0.5 * epp * e + 0.75 * ep**2) / e**2.5
    return [e, ep, epp, f, fp, fpp, a, ap, app]


def find_r_s1(bg, s1sq):
    """Locate the spin-1 aether horizon r_s1 where e*a^2 = -(s1 - 1)/(s1 + 1)."""
    if abs(s1sq - 1.0) < 1e-12:
        return bg["r_MH"]
    s1 = math.sqrt(s1sq)
    x_s1 = -(s1 - 1.0) / (s1 + 1.0)
    return brentq(
        lambda rv: float(bg["spl_e"](rv) * bg["spl_a"](rv) ** 2 - x_s1),
        bg["r_UH"] + 1e-5,
        bg["r_MH"],
    )


def _aether_time_H_at_r(bg, ell, r, c14_e, c1_e):
    r_MH = bg["r_MH"]
    e, ep, epp, f, fp, fpp, a, ap, app = eval_bg_ext(bg, r)
    H = RK.axial_master_H(ell, r, e, ep, epp, f, fp, fpp, a, ap, app, c14_e, c1_e)[np.ix_(PERM, PERM)]
    ae2 = a * a * e
    hp = (f / e) * (1.0 - ae2) / (1.0 + ae2)
    T1 = np.eye(6)
    T1[4:6, 2:4] = hp * np.eye(2)
    H1 = T1.T @ H @ T1
    S = np.diag([r_MH / r, 1.0 / math.sqrt(c14_e)])
    Sp = np.diag([-r_MH / r**2, 0.0])
    T2 = np.zeros((6, 6))
    T2[0:2, 0:2] = S
    T2[2:4, 2:4] = S
    T2[4:6, 0:2] = Sp
    T2[4:6, 4:6] = S
    return T2.T @ H1 @ T2


def get_aether_time_blocks(bg, ell, r_arr, c14, s1sq):
    """Exact 2x2 Lagrangian blocks in horizon-penetrating aether time T on r >= r_s1 - 0.08."""
    n = len(r_arr)
    r_MH = bg["r_MH"]
    c14_e = c14 if c14 > 0 else 1e-10
    c1_e = c14_e * s1sq
    Ktt = np.zeros((n, 2, 2))
    Ktr = np.zeros((n, 2, 2))
    Krr = np.zeros((n, 2, 2))
    Gt = np.zeros((n, 2, 2))
    Gr = np.zeros((n, 2, 2))
    U = np.zeros((n, 2, 2))
    for i, r in enumerate(r_arr):
        if abs(r - r_MH) < 1.5e-3:
            r1, r2 = r_MH - 1.5e-3, r_MH + 1.5e-3
            w2 = (r - r1) / (r2 - r1)
            Ht = (1.0 - w2) * _aether_time_H_at_r(bg, ell, r1, c14_e, c1_e) + w2 * _aether_time_H_at_r(
                bg, ell, r2, c14_e, c1_e
            )
        else:
            Ht = _aether_time_H_at_r(bg, ell, float(r), c14_e, c1_e)
        Ktt[i] = Ht[2:4, 2:4]
        Ktr[i] = Ht[2:4, 4:6]
        Krr[i] = Ht[4:6, 4:6]
        Gt[i] = Ht[0:2, 2:4]
        Gr[i] = Ht[0:2, 4:6]
        U[i] = Ht[0:2, 0:2]
    return Ktt, Ktr, Krr, Gt, Gr, U


# =============================================================================
# Method 1A: Exact Compactified Hyperboloidal Spectral Solver (s1^2 = 1.0)
# =============================================================================
def solve_hyperboloidal_s1_1(bg, ell, c14, N=48, decoupled=False):
    """Compactified hyperboloidal Chebyshev spectral QNM solver on sigma = r_MH/r in [0, 1]."""
    r_MH = bg["r_MH"]
    c14_e = c14 if c14 > 0 else 1e-10
    c1_e = c14_e
    sigma, D = cheb_diff_ab(N, 0.0, 1.0)
    n = N + 1
    Ktt = np.zeros((n, 2, 2))
    Kts = np.zeros((n, 2, 2))
    Kss = np.zeros((n, 2, 2))
    Gt = np.zeros((n, 2, 2))
    Gs = np.zeros((n, 2, 2))
    U = np.zeros((n, 2, 2))

    for i in range(1, N):
        s = sigma[i]
        r = r_MH / s
        e, ep, epp, f, fp, fpp, a, ap, app = eval_bg_ext(bg, r)
        H = RK.axial_master_H(ell, r, e, ep, epp, f, fp, fpp, a, ap, app, c14_e, c1_e)[np.ix_(PERM, PERM)]
        hp = (f / e) * (2.0 * s**2 - 1.0)
        J = r_MH / (s**2)
        T1 = np.zeros((6, 6))
        T1[0:2, 0:2] = np.eye(2)
        T1[2:4, 2:4] = np.eye(2)
        T1[4:6, 2:4] = hp * np.eye(2)
        T1[4:6, 4:6] = -(s**2 / r_MH) * np.eye(2)
        H1 = J * (T1.T @ H @ T1)
        S = np.diag([s, 1.0])
        Sp = np.diag([1.0, 0.0])
        T2 = np.zeros((6, 6))
        T2[0:2, 0:2] = S
        T2[2:4, 2:4] = S
        T2[4:6, 0:2] = Sp
        T2[4:6, 4:6] = S
        sc = np.diag([1.0, 1.0 / math.sqrt(c14_e)])
        T3 = np.kron(np.eye(3), sc)
        Ht = T3.T @ (T2.T @ H1 @ T2) @ T3
        Ktt[i] = Ht[2:4, 2:4]
        Kts[i] = Ht[2:4, 4:6]
        Kss[i] = Ht[4:6, 4:6]
        Gt[i] = Ht[0:2, 2:4]
        Gs[i] = Ht[0:2, 4:6]
        U[i] = Ht[0:2, 0:2]

    for arr in (Ktt, Kts, Kss, Gt, Gs, U):
        for a in range(2):
            for b in range(2):
                arr[0, a, b] = np.polyval(np.polyfit(sigma[1:5], arr[1:5, a, b], 3), 0.0)
                arr[N, a, b] = np.polyval(np.polyfit(sigma[N - 4 : N], arr[N - 4 : N, a, b], 3), 1.0)

    ch = 1 if decoupled else 2
    if decoupled:
        Ktt, Kts, Kss = Ktt[:, :1, :1], Kts[:, :1, :1], Kss[:, :1, :1]
        Gt, Gs, U = Gt[:, :1, :1], Gs[:, :1, :1], U[:, :1, :1]

    M2 = np.zeros((ch * n, ch * n))
    M1 = np.zeros((ch * n, ch * n))
    M0 = np.zeros((ch * n, ch * n))
    D2 = D @ D
    for a in range(ch):
        for b in range(ch):
            rs = slice(a * n, (a + 1) * n)
            cs = slice(b * n, (b + 1) * n)
            M2[rs, cs] = np.diag(Ktt[:, a, b])
            M1[rs, cs] = np.diag(Kts[:, a, b] + Kts[:, b, a]) @ D + np.diag(
                (D @ Kts[:, b, a]) + Gt[:, b, a] - Gt[:, a, b]
            )
            M0[rs, cs] = (
                np.diag(Kss[:, a, b]) @ D2
                + np.diag((D @ Kss[:, a, b]) + Gs[:, b, a] - Gs[:, a, b]) @ D
                + np.diag((D @ Gs[:, b, a]) - U[:, a, b])
            )

    m = ch * n
    Z = np.zeros((m, m))
    I = np.eye(m)
    vals = eig(np.block([[M0, Z], [Z, I]]), np.block([[-M1, -M2], [I, Z]]), right=False)
    omegas = 1j * vals
    return omegas[np.isfinite(omegas)]


def solve_geometric_rw_hyperboloidal(bg, ell, N=44):
    """Exact decoupled geometric Regge-Wheeler benchmark (matching 10.5281/zenodo.25430898)
    using the hyperboloidal Chebyshev spectral solver on V_RW = e*(ell*(ell+1)/r^2 - 3*e'/r)."""
    r_MH = bg["r_MH"]
    sigma, D = cheb_diff_ab(N, 0.0, 1.0)
    n = N + 1
    e_arr = np.zeros(n)
    f_arr = np.zeros(n)
    V_over_es2 = np.zeros(n)
    for i in range(1, N):
        s = sigma[i]
        r = r_MH / s
        e, ep, _, f, _, _, _, _, _ = eval_bg_ext(bg, r)
        e_arr[i] = e
        f_arr[i] = f
        # V_RW = e * (ell*(ell+1)/r^2 - 3*e'/r) => V_RW / (e * s^2) = (ell*(ell+1) - 3*r*ep) / r_MH^2
        # Wait: exact RW on static metric ds^2 = -e dt^2 + (f^2/e) dr^2 + r^2 dOm^2 is:
        # V_RW = (e/f^2) * [ ell*(ell+1)/r^2 - 3*(e/f^2)'/r ... ] -> for TAL-EA in 25430898:
        # V_2 = e * [ ell*(ell+1)/r^2 + (1-s^2)/r * (e/f^2)' / ... ] = (e/f^2) * (ell*(ell+1)*f^2/r^2 - 3*e'/r + 3*e*f'/(f*r))
        # Using f=1 at large r and exact (e, ep, f, fp):
        _, _, _, _, fp, _, _, _, _ = eval_bg_ext(bg, r)
        V_over_es2[i] = (ell * (ell + 1) - 3.0 * r * (ep / f**2 - 2.0 * e * fp / f**3)) / r_MH**2

    # Extrapolate endpoints
    e_arr[0], f_arr[0], V_over_es2[0] = 1.0, 1.0, ell * (ell + 1) / r_MH**2
    e_arr[N] = 0.0
    f_arr[N] = float(bg["spl_f"](r_MH))
    V_over_es2[N] = np.polyval(np.polyfit(sigma[N - 4 : N], V_over_es2[N - 4 : N], 3), 1.0)

    # e / (1 - sigma) is smooth at sigma=1! Let g(sigma) = e / (1 - sigma)
    g_arr = np.zeros(n)
    g_arr[:-1] = e_arr[:-1] / (1.0 - sigma[:-1])
    g_arr[N] = np.polyval(np.polyfit(sigma[N - 4 : N], g_arr[N - 4 : N], 3), 1.0)

    beta = 2.0 * sigma**2 - 1.0
    # Divide (-lam^2 + (-alpha D + beta lam)^2 - V) by sigma^2 * e:
    # (beta^2 - 1) / (sigma^2 * e) = -4*(1+sigma)/g
    # alpha = (e/f)*(sigma^2/r_MH) => alpha / (sigma^2 * e) = 1 / (f * r_MH)
    # alpha^2 / (sigma^2 * e) = (e / f^2) * sigma^2 / r_MH^2
    alpha = (e_arr / f_arr) * (sigma**2 / r_MH)
    d_alpha = D @ alpha
    inv_fr = 1.0 / (f_arr * r_MH)
    D2 = D @ D

    M2 = np.diag(-4.0 * (1.0 + sigma) / g_arr)
    M1 = np.diag(-2.0 * inv_fr * beta) @ D - np.diag(4.0 * sigma * inv_fr)
    M0 = np.diag((e_arr / f_arr**2) * (sigma**2 / r_MH**2)) @ D2 + np.diag(inv_fr * d_alpha) @ D - np.diag(V_over_es2)

    Z = np.zeros((n, n))
    I = np.eye(n)
    vals = eig(np.block([[M0, Z], [Z, I]]), np.block([[-M1, -M2], [I, Z]]), right=False)
    omegas = 1j * vals
    omegas = omegas[np.isfinite(omegas)]
    target = LEAVER_EXACT[ell]
    return omegas[np.argmin(np.abs(omegas - target))]


# =============================================================================
# Method 1B: Frequency-Domain PML Chebyshev Spectral Solver (ALL s1^2 >= 1.0)
# =============================================================================
def solve_pml_aether_time(bg, ell, c14, s1sq, N=68, R_max=48.0, R_pml=20.0, gamma_pml=2.5, decoupled=False):
    """Frequency-domain PML Chebyshev spectral solver in exact aether time T on [r_s1, R_max]."""
    r_s1 = find_r_s1(bg, s1sq)
    u, D_u = cheb_diff_ab(N, 0.0, 1.0)
    alpha = 2.5
    L = R_max - r_s1
    r_grid = r_s1 + L * (np.exp(alpha * u) - 1.0) / (math.exp(alpha) - 1.0)
    dr_du = L * alpha * np.exp(alpha * u) / (math.exp(alpha) - 1.0)
    D_r_real = np.diag(1.0 / dr_du) @ D_u

    xi = np.maximum(0.0, (r_grid - R_pml) / (R_max - R_pml))
    s_pml = 1.0 / (1.0 + 1j * gamma_pml * xi**2)
    D_c = np.diag(s_pml) @ D_r_real
    D_c2 = D_c @ D_c

    Ktt, Ktr, Krr, Gt, Gr, U = get_aether_time_blocks(bg, ell, r_grid, c14, s1sq)
    ch = 1 if decoupled else 2
    if decoupled:
        Ktt, Ktr, Krr = Ktt[:, :1, :1], Ktr[:, :1, :1], Krr[:, :1, :1]
        Gt, Gr, U = Gt[:, :1, :1], Gr[:, :1, :1], U[:, :1, :1]

    m_in = N  # Dirichlet Psi(R_max) = 0 on last node i = N
    M2 = np.zeros((ch * m_in, ch * m_in), dtype=complex)
    M1 = np.zeros((ch * m_in, ch * m_in), dtype=complex)
    M0 = np.zeros((ch * m_in, ch * m_in), dtype=complex)
    sl = slice(0, m_in)
    for a in range(ch):
        for b in range(ch):
            rs = slice(a * m_in, (a + 1) * m_in)
            cs = slice(b * m_in, (b + 1) * m_in)
            B2 = np.diag(Ktt[:, a, b])
            B1 = np.diag(Ktr[:, a, b] + Ktr[:, b, a]) @ D_c + np.diag(
                (D_c @ Ktr[:, b, a]) + Gt[:, b, a] - Gt[:, a, b]
            )
            B0 = (
                np.diag(Krr[:, a, b]) @ D_c2
                + np.diag((D_c @ Krr[:, a, b]) + Gr[:, b, a] - Gr[:, a, b]) @ D_c
                + np.diag((D_c @ Gr[:, b, a]) - U[:, a, b])
            )
            M2[rs, cs] = B2[sl, sl]
            M1[rs, cs] = B1[sl, sl]
            M0[rs, cs] = B0[sl, sl]

    m = ch * m_in
    Z = np.zeros((m, m), dtype=complex)
    I = np.eye(m, dtype=complex)
    vals = eig(np.block([[M0, Z], [Z, I]]), np.block([[-M1, -M2], [I, Z]]), right=False)
    omegas = 1j * vals
    return omegas[np.isfinite(omegas)]


def pick_mode(omegas, target, radius=0.12):
    """Select the physical QNM closest to target within a given search radius."""
    cands = [w for w in omegas if abs(w - target) < radius and w.imag < -0.01]
    if not cands:
        cands = [w for w in omegas if w.real > 0.15 and -0.35 < w.imag < -0.01]
    return min(cands, key=lambda w: abs(w - target))


# =============================================================================
# Method 2A: Independent 1+1D Staggered-Flux TD Solver in r_* (s1^2 = 1.0)
# =============================================================================
def run_td_tortoise_s1_1(bg, ell, c14, init_ch=0, dx=0.08, T_end=115.0):
    """Energy-conserving staggered-flux 2-channel 1+1D wave evolution in tortoise coordinate r_*."""
    r_MH = bg["r_MH"]
    c14_e = c14 if c14 > 0 else 1e-10

    def rhs_m(rs, y):
        r = r_MH + math.exp(y[0])
        ef = float(bg["spl_e"](r) / bg["spl_f"](r))
        return [ef / math.exp(y[0])]

    sol_p = solve_ivp(
        lambda rs, y: [float(bg["spl_e"](y[0]) / bg["spl_f"](y[0]))]
        if y[0] < bg["r_max"] * 0.98
        else [1.0 - 2.0 / y[0]],
        (0.0, 175.0),
        [3.0],
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
        dense_output=True,
    )
    sol_m = solve_ivp(
        rhs_m,
        (0.0, -60.0),
        [math.log(3.0 - r_MH)],
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
        dense_output=True,
    )

    rs_grid = np.arange(-55.0, 165.0 + 1e-9, dx)
    r_grid = np.where(
        rs_grid >= 0,
        sol_p.sol(np.maximum(rs_grid, 0))[0],
        r_MH + np.exp(sol_m.sol(np.minimum(rs_grid, 0))[0]),
    )
    rs_half = 0.5 * (rs_grid[:-1] + rs_grid[1:])
    r_half = np.where(
        rs_half >= 0,
        sol_p.sol(np.maximum(rs_half, 0))[0],
        r_MH + np.exp(sol_m.sol(np.minimum(rs_half, 0))[0]),
    )

    def get_blocks(r_arr):
        n = len(r_arr)
        Ktt = np.zeros((n, 2, 2))
        Krr = np.zeros((n, 2, 2))
        Gr = np.zeros((n, 2, 2))
        U = np.zeros((n, 2, 2))
        for i, r_raw in enumerate(r_arr):
            clamped = r_raw < r_MH + 1e-4
            r = max(float(r_raw), r_MH + 1e-4)
            e, ep, epp, f, fp, fpp, a, ap, app = eval_bg_ext(bg, r)
            H = RK.axial_master_H(ell, r, e, ep, epp, f, fp, fpp, a, ap, app, c14_e, c14_e)[np.ix_(PERM, PERM)]
            ef = e / f
            T1 = np.zeros((6, 6))
            T1[0:2, 0:2] = np.eye(2)
            T1[2:4, 2:4] = np.eye(2)
            T1[4:6, 4:6] = (1.0 / ef) * np.eye(2)
            H1 = ef * (T1.T @ H @ T1)
            S = np.diag([r_MH / r, 1.0 / math.sqrt(c14_e)])
            Sp = np.diag([-ef * r_MH / r**2, 0.0])
            T2 = np.zeros((6, 6))
            T2[0:2, 0:2] = S
            T2[2:4, 2:4] = S
            T2[4:6, 0:2] = Sp
            T2[4:6, 4:6] = S
            Ht = T2.T @ H1 @ T2
            Ktt[i] = Ht[2:4, 2:4]
            Krr[i] = Ht[4:6, 4:6]
            scale = (r_raw - r_MH) / 1e-4 if clamped else 1.0
            Gr[i] = Ht[0:2, 4:6] * scale
            U[i] = Ht[0:2, 0:2] * scale
        return Ktt, Krr, Gr, U

    Ktt, Krr, Gr, U = get_blocks(r_grid)
    _, Krr_h, Gr_h, _ = get_blocks(r_half)
    Ktt_inv = np.linalg.inv(Ktt)

    def rhs(psi, v):
        dpsi_h = (psi[1:] - psi[:-1]) / dx
        psi_h = 0.5 * (psi[1:] + psi[:-1])
        flux_h = np.einsum("ijk,ik->ij", Krr_h, dpsi_h) + np.einsum("ikj,ik->ij", Gr_h, psi_h)
        div_flux = np.zeros_like(psi)
        div_flux[1:-1] = (flux_h[1:] - flux_h[:-1]) / dx
        psi_x = np.zeros_like(psi)
        psi_x[1:-1] = (psi[2:] - psi[:-2]) / (2.0 * dx)
        pi_t = -div_flux + np.einsum("ijk,ik->ij", Gr, psi_x) + np.einsum("ijk,ik->ij", U, psi)
        a_t = np.einsum("ijk,ik->ij", Ktt_inv, pi_t)
        a_t[0] = 0.0
        a_t[-1] = 0.0
        return v, a_t

    psi = np.zeros((len(rs_grid), 2))
    v = np.zeros((len(rs_grid), 2))
    psi[:, init_ch] = np.exp(-0.5 * ((rs_grid - 10.0) / 2.0) ** 2)
    dt = 0.45 * dx
    n_steps = int(T_end / dt)
    i_obs = np.argmin(np.abs(rs_grid - 20.0))
    stride = max(1, int(0.2 / dt))
    t_rec, y0, y1 = [], [], []
    for step in range(n_steps):
        if step % stride == 0:
            t_rec.append(step * dt)
            y0.append(psi[i_obs, 0])
            y1.append(psi[i_obs, 1])
        k1p, k1v = rhs(psi, v)
        k2p, k2v = rhs(psi + 0.5 * dt * k1p, v + 0.5 * dt * k1v)
        k3p, k3v = rhs(psi + 0.5 * dt * k2p, v + 0.5 * dt * k2v)
        k4p, k4v = rhs(psi + dt * k3p, v + dt * k3v)
        psi += (dt / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
        v += (dt / 6.0) * (k1v + 2 * k2v + 2 * k3v + k4v)
    return np.array(t_rec), np.array(y0), np.array(y1)


# =============================================================================
# Method 2B: Independent 1+1D Aether-Time TD Solver (s1^2 > 1.0)
# =============================================================================
def run_td_aether_time(bg, ell, c14, s1sq, init_ch=0, dr=0.05, T_end=95.0):
    """4th-order FD + 6th-order Kreiss-Oliger 1+1D RK4 evolution in exact aether time T."""
    s1 = math.sqrt(s1sq)
    r_s1 = find_r_s1(bg, s1sq)
    r_min = max(r_s1 - 0.08, bg["r_UH"] + 0.05)
    r_max = 115.0 * max(1.0, 0.55 * s1)
    r_grid = np.arange(r_min, r_max + 1e-9, dr)
    N_x = len(r_grid)
    Ktt, Ktr, Krr, Gt, Gr, U = get_aether_time_blocks(bg, ell, r_grid, c14, s1sq)
    Ktt_inv = np.linalg.inv(Ktt)

    k00, k01, k10, k11 = Ktt_inv[:, 0, 0], Ktt_inv[:, 0, 1], Ktt_inv[:, 1, 0], Ktt_inv[:, 1, 1]
    tr00, tr01, tr10, tr11 = Ktr[:, 0, 0], Ktr[:, 0, 1], Ktr[:, 1, 0], Ktr[:, 1, 1]
    rr00, rr01, rr10, rr11 = Krr[:, 0, 0], Krr[:, 0, 1], Krr[:, 1, 0], Krr[:, 1, 1]
    gt00, gt01, gt10, gt11 = Gt[:, 0, 0], Gt[:, 0, 1], Gt[:, 1, 0], Gt[:, 1, 1]
    gr00, gr01, gr10, gr11 = Gr[:, 0, 0], Gr[:, 0, 1], Gr[:, 1, 0], Gr[:, 1, 1]
    u00, u01, u10, u11 = U[:, 0, 0], U[:, 0, 1], U[:, 1, 0], U[:, 1, 1]

    inv12 = 1.0 / (12.0 * dr)
    inv2 = 1.0 / (2.0 * dr)
    ko_c = +(0.25 / (64.0 * dr))

    def d1(a):
        o = np.empty_like(a)
        o[2:-2] = (-a[4:] + 8 * a[3:-1] - 8 * a[1:-3] + a[:-4]) * inv12
        o[0] = (-3 * a[0] + 4 * a[1] - a[2]) * inv2
        o[1] = (a[2] - a[0]) * inv2
        o[-2] = (a[-1] - a[-3]) * inv2
        o[-1] = (3 * a[-1] - 4 * a[-2] + a[-3]) * inv2
        return o

    def ko(a):
        o = np.zeros_like(a)
        o[3:-3] = (
            a[6:] - 6 * a[5:-1] + 15 * a[4:-2] - 20 * a[3:-3] + 15 * a[2:-4] - 6 * a[1:-5] + a[:-6]
        ) * ko_c
        return o

    def rhs(p0, p1, q0, q1):
        p0r = d1(p0)
        p1r = d1(p1)
        r0 = q0 - (tr00 * p0r + tr01 * p1r) - (gt00 * p0 + gt10 * p1)
        r1 = q1 - (tr10 * p0r + tr11 * p1r) - (gt01 * p0 + gt11 * p1)
        p0T = k00 * r0 + k01 * r1
        p1T = k10 * r0 + k11 * r1
        f0 = (tr00 * p0T + tr10 * p1T) + (rr00 * p0r + rr01 * p1r) + (gr00 * p0 + gr10 * p1)
        f1 = (tr01 * p0T + tr11 * p1T) + (rr10 * p0r + rr11 * p1r) + (gr01 * p0 + gr11 * p1)
        q0T = -d1(f0) + (gt00 * p0T + gt01 * p1T) + (gr00 * p0r + gr01 * p1r) + (u00 * p0 + u01 * p1)
        q1T = -d1(f1) + (gt10 * p0T + gt11 * p1T) + (gr10 * p0r + gr11 * p1r) + (u10 * p0 + u11 * p1)
        p0T += ko(p0)
        p1T += ko(p1)
        q0T += ko(q0)
        q1T += ko(q1)
        p0T[-2:] = 0.0
        p1T[-2:] = 0.0
        q0T[-2:] = 0.0
        q1T[-2:] = 0.0
        return p0T, p1T, q0T, q1T

    p0 = np.zeros(N_x)
    p1 = np.zeros(N_x)
    q0 = np.zeros(N_x)
    q1 = np.zeros(N_x)
    if init_ch == 0:
        p0 = np.exp(-0.5 * ((r_grid - 10.0) / 1.8) ** 2)
    else:
        p1 = np.exp(-0.5 * ((r_grid - 10.0) / 1.8) ** 2)

    dt = 0.25 * dr / s1
    n_steps = int(T_end / dt)
    i_obs = np.argmin(np.abs(r_grid - 18.0))
    stride = max(1, int(0.25 / dt))
    t_rec, y0, y1 = [], [], []
    for step in range(n_steps):
        if step % stride == 0:
            t_rec.append(step * dt)
            y0.append(p0[i_obs])
            y1.append(p1[i_obs])
        a1, b1, c1_, d1_ = rhs(p0, p1, q0, q1)
        a2, b2, c2_, d2_ = rhs(p0 + 0.5 * dt * a1, p1 + 0.5 * dt * b1, q0 + 0.5 * dt * c1_, q1 + 0.5 * dt * d1_)
        a3, b3, c3_, d3_ = rhs(p0 + 0.5 * dt * a2, p1 + 0.5 * dt * b2, q0 + 0.5 * dt * c2_, q1 + 0.5 * dt * d2_)
        a4, b4, c4_, d4_ = rhs(p0 + dt * a3, p1 + dt * b3, q0 + dt * c3_, q1 + dt * d3_)
        dt6 = dt / 6.0
        p0 += dt6 * (a1 + 2 * a2 + 2 * a3 + a4)
        p1 += dt6 * (b1 + 2 * b2 + 2 * b3 + b4)
        q0 += dt6 * (c1_ + 2 * c2_ + 2 * c3_ + c4_)
        q1 += dt6 * (d1_ + 2 * d2_ + 2 * d3_ + d4_)
    return np.array(t_rec), np.array(y0), np.array(y1)


def mp_extract_near(t, y, target, t1=42.0, t2=90.0, M_p=6):
    """Matrix-Pencil extraction of the complex QNM frequency closest to target."""
    mask = (t >= t1) & (t <= t2)
    ts, ys = t[mask], y[mask]
    dt_s = ts[1] - ts[0]
    L = len(ys) // 3
    H_mat = np.array([ys[i : i + L] for i in range(len(ys) - L)])
    U_s, _, _ = np.linalg.svd(H_mat, full_matrices=False)
    z = np.linalg.eigvals(np.linalg.pinv(U_s[:-1, :M_p]) @ U_s[1:, :M_p])
    w = 1j * np.log(z) / dt_s
    w = [x for x in w if np.isfinite(x) and x.real > 0.15 and -0.35 < x.imag < -0.01]
    return min(w, key=lambda x: abs(x - target))


def main():
    t0 = time.time()
    c14_grid = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45]
    s1_sq_grid = [1.0, 1.5, 2.0, 4.0]
    ells = [2, 3]

    backgrounds = {c14: SR.solve_static_background(c14) for c14 in c14_grid}
    print(f"[{time.time()-t0:.1f}s] Solved {len(backgrounds)} static TAL-EA backgrounds.", flush=True)

    # 1. Decoupled benchmarks (both geometric RW matching 25430898 AND (0,0)-block frozen-aether)
    decoupled_rows = []
    for ell in ells:
        w0_leaver = LEAVER_EXACT[ell]
        tau0 = 1.0 / abs(w0_leaver.imag)
        for c14 in c14_grid:
            bg = backgrounds[c14]
            w_rw = solve_geometric_rw_hyperboloidal(bg, ell, N=44)
            oms_00 = solve_hyperboloidal_s1_1(bg, ell, c14, N=48, decoupled=True)
            w_00 = pick_mode(oms_00, w0_leaver, radius=0.10)
            decoupled_rows.append(
                {
                    "ell": ell,
                    "c14": c14,
                    "wR_geom_RW": float(w_rw.real),
                    "wI_geom_RW": float(w_rw.imag),
                    "tau_geom_RW": float(1.0 / abs(w_rw.imag)),
                    "dwR_geom_RW_pct": float(100.0 * (w_rw.real - w0_leaver.real) / w0_leaver.real),
                    "dtau_geom_RW_pct": float(100.0 * (1.0 / abs(w_rw.imag) - tau0) / tau0),
                    "wR_frozen_00": float(w_00.real),
                    "wI_frozen_00": float(w_00.imag),
                    "tau_frozen_00": float(1.0 / abs(w_00.imag)),
                    "dwR_frozen_00_pct": float(100.0 * (w_00.real - w0_leaver.real) / w0_leaver.real),
                    "dtau_frozen_00_pct": float(100.0 * (1.0 / abs(w_00.imag) - tau0) / tau0),
                }
            )
    print(f"[{time.time()-t0:.1f}s] Computed decoupled benchmarks for ell=2,3.", flush=True)

    # 2. Full coupled 2x2 frequency-domain grid across (ell, c14, s1^2)
    coupled_rows = []
    max_hyp_vs_pml_wR = 0.0
    max_hyp_vs_pml_wI = 0.0

    # Reference spin-1 test-aether modes at c14=0, s1^2=1.0
    aeth_seed = {2: 0.4546 - 0.0943j, 3: 0.653 - 0.095j}

    for ell in ells:
        w0_leaver = LEAVER_EXACT[ell]
        tau0 = 1.0 / abs(w0_leaver.imag)
        for s1sq in s1_sq_grid:
            s1 = math.sqrt(s1sq)
            prev_grav = w0_leaver
            prev_aeth = complex(aeth_seed[ell].real * s1, aeth_seed[ell].imag * (0.5 + 0.5 * s1))
            for c14 in c14_grid:
                bg = backgrounds[c14]
                oms_pml = solve_pml_aether_time(bg, ell, c14, s1sq, N=68)
                w_grav_pml = pick_mode(oms_pml, prev_grav, radius=0.08)
                w_aeth_pml = pick_mode(oms_pml, prev_aeth, radius=0.18)

                # For s1^2 = 1.0, ALSO compute exact zero-PML compactified hyperboloidal spectral solution!
                if abs(s1sq - 1.0) < 1e-12:
                    oms_hyp = solve_hyperboloidal_s1_1(bg, ell, c14, N=48, decoupled=False)
                    w_grav = pick_mode(oms_hyp, prev_grav, radius=0.08)
                    w_aeth = pick_mode(oms_hyp, prev_aeth, radius=0.12)
                    diff_R = abs(w_grav.real - w_grav_pml.real) / abs(w_grav.real)
                    diff_I = abs(w_grav.imag - w_grav_pml.imag) / abs(w_grav.imag)
                    max_hyp_vs_pml_wR = max(max_hyp_vs_pml_wR, diff_R)
                    max_hyp_vs_pml_wI = max(max_hyp_vs_pml_wI, diff_I)
                    method_primary = "hyperboloidal_spectral"
                else:
                    w_grav = w_grav_pml
                    w_aeth = w_aeth_pml
                    diff_R = None
                    diff_I = None
                    method_primary = "pml_aether_time_spectral"

                prev_grav = w_grav
                prev_aeth = w_aeth

                # Coupling strength proxy at photon sphere: |Ktt_01| / sqrt(|Ktt_00 * Ktt_11|)
                Ktt_ph, _, _, _, _, _ = get_aether_time_blocks(bg, ell, [bg["r_ph"]], c14, s1sq)
                k_mix = float(
                    abs(Ktt_ph[0, 0, 1]) / math.sqrt(abs(Ktt_ph[0, 0, 0] * Ktt_ph[0, 1, 1]))
                ) if c14 > 0 else 0.0

                tau_g = 1.0 / abs(w_grav.imag)
                row = {
                    "ell": ell,
                    "c14": c14,
                    "s1_sq": s1sq,
                    "c1": round(c14 * s1sq, 6),
                    "method_primary": method_primary,
                    "wR_grav": float(w_grav.real),
                    "wI_grav": float(w_grav.imag),
                    "tau_grav": float(tau_g),
                    "dwR_grav_vs_GR_pct": float(100.0 * (w_grav.real - w0_leaver.real) / w0_leaver.real),
                    "dtau_grav_vs_GR_pct": float(100.0 * (tau_g - tau0) / tau0),
                    "wR_aeth": float(w_aeth.real),
                    "wI_aeth": float(w_aeth.imag),
                    "tau_aeth": float(1.0 / abs(w_aeth.imag)),
                    "wR_grav_pml": float(w_grav_pml.real),
                    "wI_grav_pml": float(w_grav_pml.imag),
                    "hyp_vs_pml_rel_diff_wR": float(diff_R) if diff_R is not None else None,
                    "hyp_vs_pml_rel_diff_wI": float(diff_I) if diff_I is not None else None,
                    "kinetic_mixing_r_ph": k_mix,
                }
                coupled_rows.append(row)
                if c14 in (0.0, 0.15, 0.30, 0.45):
                    print(
                        f"  ell={ell} s1^2={s1sq:3.1f} c14={c14:4.2f}: "
                        f"grav={w_grav.real:.6f}{w_grav.imag:+.6f}i (dwR={row['dwR_grav_vs_GR_pct']:+.3f}%, dtau={row['dtau_grav_vs_GR_pct']:+.3f}%) | "
                        f"aeth={w_aeth.real:.5f}{w_aeth.imag:+.5f}i",
                        flush=True,
                    )

    print(
        f"[{time.time()-t0:.1f}s] Spectral grid done. Max hyp-vs-PML diff (s1^2=1): wR={max_hyp_vs_pml_wR:.2e}, wI={max_hyp_vs_pml_wI:.2e}",
        flush=True,
    )

    # 3. Independent Method 2: 1+1D Time-Domain Evolution + Matrix-Pencil cross-check
    td_checks = []
    waveforms_save = {}
    td_targets = [
        (2, 0.00, 1.0),
        (2, 0.15, 1.0),
        (2, 0.30, 1.0),
        (2, 0.45, 1.0),
        (3, 0.00, 1.0),
        (3, 0.45, 1.0),
        (2, 0.45, 1.5),
        (2, 0.45, 2.0),
        (2, 0.45, 4.0),
    ]
    max_td_diff_wR_s1_1 = 0.0
    max_td_diff_wI_s1_1 = 0.0
    max_td_diff_wR_all = 0.0
    max_td_diff_wI_all = 0.0

    for ell, c14, s1sq in td_targets:
        bg = backgrounds[c14]
        ref = [r for r in coupled_rows if r["ell"] == ell and r["c14"] == c14 and r["s1_sq"] == s1sq][0]
        w_ref = complex(ref["wR_grav"], ref["wI_grav"])
        w_aeth_ref = complex(ref["wR_aeth"], ref["wI_aeth"])

        if abs(s1sq - 1.0) < 1e-12:
            t_arr, y0, y1 = run_td_tortoise_s1_1(bg, ell, c14, init_ch=0, dx=0.075, T_end=115.0)
            w_td = mp_extract_near(t_arr, y0, w_ref, t1=44.0, t2=95.0, M_p=6)
            td_method = "1+1D_tortoise_staggered_RK4"
        else:
            t_arr, y0, y1 = run_td_aether_time(bg, ell, c14, s1sq, init_ch=0, dr=0.05, T_end=95.0)
            w_td = mp_extract_near(t_arr, y0, w_ref, t1=42.0, t2=86.0, M_p=6)
            td_method = "1+1D_aether_time_FD4_KO6_RK4"

        err_R = abs(w_td.real - w_ref.real) / abs(w_ref.real)
        err_I = abs(w_td.imag - w_ref.imag) / abs(w_ref.imag)
        max_td_diff_wR_all = max(max_td_diff_wR_all, err_R)
        max_td_diff_wI_all = max(max_td_diff_wI_all, err_I)
        if abs(s1sq - 1.0) < 1e-12:
            max_td_diff_wR_s1_1 = max(max_td_diff_wR_s1_1, err_R)
            max_td_diff_wI_s1_1 = max(max_td_diff_wI_s1_1, err_I)

        # Also test aether-channel initial data at (ell=2, c14=0.45, s1^2=1.0)
        w_aeth_td = None
        if ell == 2 and c14 == 0.45 and abs(s1sq - 1.0) < 1e-12:
            ta, ya0, ya1 = run_td_tortoise_s1_1(bg, ell, c14, init_ch=1, dx=0.075, T_end=115.0)
            w_aeth_td = mp_extract_near(ta, ya1, w_aeth_ref, t1=42.0, t2=88.0, M_p=6)
            waveforms_save["ell2_c045_s1_1p0_aeth_init_t"] = ta
            waveforms_save["ell2_c045_s1_1p0_aeth_init_y0"] = ya0
            waveforms_save["ell2_c045_s1_1p0_aeth_init_y1"] = ya1

        key = f"ell{ell}_c{int(round(c14*100)):03d}_s1_{s1sq:.1f}".replace(".", "p")
        waveforms_save[f"{key}_t"] = t_arr
        waveforms_save[f"{key}_y0"] = y0
        waveforms_save[f"{key}_y1"] = y1

        td_checks.append(
            {
                "ell": ell,
                "c14": c14,
                "s1_sq": s1sq,
                "td_method": td_method,
                "wR_spectral": float(w_ref.real),
                "wI_spectral": float(w_ref.imag),
                "wR_td_mp": float(w_td.real),
                "wI_td_mp": float(w_td.imag),
                "rel_diff_wR": float(err_R),
                "rel_diff_wI": float(err_I),
                "wR_aeth_td_mp": float(w_aeth_td.real) if w_aeth_td is not None else None,
                "wI_aeth_td_mp": float(w_aeth_td.imag) if w_aeth_td is not None else None,
            }
        )
        print(
            f"  [TD] ell={ell} c14={c14:4.2f} s1^2={s1sq:3.1f}: "
            f"spec={w_ref.real:.6f}{w_ref.imag:+.6f}i vs TD={w_td.real:.6f}{w_td.imag:+.6f}i "
            f"(diff wR={100*err_R:.3f}%, wI={100*err_I:.3f}%)",
            flush=True,
        )

    # 4. Hard GR Leaver Gates (ell = 2, 3)
    gr_gates = {}
    all_gr_ok = True
    for ell in ells:
        lev = LEAVER_EXACT[ell]
        sp_row = [r for r in coupled_rows if r["ell"] == ell and r["c14"] == 0.0 and r["s1_sq"] == 1.0][0]
        td_row = [r for r in td_checks if r["ell"] == ell and r["c14"] == 0.0 and r["s1_sq"] == 1.0][0]
        err_hyp_R = abs(sp_row["wR_grav"] - lev.real) / lev.real
        err_hyp_I = abs(sp_row["wI_grav"] - lev.imag) / abs(lev.imag)
        err_pml_R = abs(sp_row["wR_grav_pml"] - lev.real) / lev.real
        err_pml_I = abs(sp_row["wI_grav_pml"] - lev.imag) / abs(lev.imag)
        err_td_R = abs(td_row["wR_td_mp"] - lev.real) / lev.real
        err_td_I = abs(td_row["wI_td_mp"] - lev.imag) / abs(lev.imag)
        passed = bool(
            err_hyp_R < 1e-4
            and err_hyp_I < 1e-4
            and err_pml_R < 2.5e-3
            and err_pml_I < 2.5e-3
            and err_td_R < 2.5e-3
            and err_td_I < 2.5e-3
        )
        all_gr_ok = all_gr_ok and passed
        gr_gates[f"ell_{ell}"] = {
            "leaver_wR": lev.real,
            "leaver_wI": lev.imag,
            "hyp_rel_err_wR": err_hyp_R,
            "hyp_rel_err_wI": err_hyp_I,
            "pml_rel_err_wR": err_pml_R,
            "pml_rel_err_wI": err_pml_I,
            "td_rel_err_wR": err_td_R,
            "td_rel_err_wI": err_td_I,
            "passed": passed,
        }

    # 5. Summary of coupled vs decoupled at c14 = 0.45, ell = 2
    dec45 = [r for r in decoupled_rows if r["ell"] == 2 and r["c14"] == 0.45][0]
    cpl45 = {
        f"s1sq_{r['s1_sq']:.1f}": {
            "wR_grav": r["wR_grav"],
            "wI_grav": r["wI_grav"],
            "dwR_pct": r["dwR_grav_vs_GR_pct"],
            "dtau_pct": r["dtau_grav_vs_GR_pct"],
            "wR_aeth": r["wR_aeth"],
            "wI_aeth": r["wI_aeth"],
        }
        for r in coupled_rows
        if r["ell"] == 2 and r["c14"] == 0.45
    }

    out = {
        "c14_grid": c14_grid,
        "s1_sq_grid": s1_sq_grid,
        "ells": ells,
        "gr_leaver_gates": gr_gates,
        "all_gr_gates_passed": all_gr_ok,
        "crosscheck_summary": {
            "max_hyp_vs_pml_rel_diff_wR_s1_1": max_hyp_vs_pml_wR,
            "max_hyp_vs_pml_rel_diff_wI_s1_1": max_hyp_vs_pml_wI,
            "max_td_vs_spec_rel_diff_wR_s1_1": max_td_diff_wR_s1_1,
            "max_td_vs_spec_rel_diff_wI_s1_1": max_td_diff_wI_s1_1,
            "max_td_vs_spec_rel_diff_wR_all": max_td_diff_wR_all,
            "max_td_vs_spec_rel_diff_wI_all": max_td_diff_wI_all,
        },
        "benchmark_comparison_c14_0p45_ell2": {
            "decoupled_geom_RW_25430898": {
                "wR": dec45["wR_geom_RW"],
                "wI": dec45["wI_geom_RW"],
                "dwR_pct": dec45["dwR_geom_RW_pct"],
                "dtau_pct": dec45["dtau_geom_RW_pct"],
            },
            "decoupled_frozen_aether_00": {
                "wR": dec45["wR_frozen_00"],
                "wI": dec45["wI_frozen_00"],
                "dwR_pct": dec45["dwR_frozen_00_pct"],
                "dtau_pct": dec45["dtau_frozen_00_pct"],
            },
            "coupled_2x2_by_s1_sq": cpl45,
        },
        "elapsed_sec": round(time.time() - t0, 2),
        "decoupled_benchmarks": decoupled_rows,
        "coupled_spectral": coupled_rows,
        "td_crosschecks": td_checks,
    }

    os.makedirs(RES_DIR, exist_ok=True)
    with open(os.path.join(RES_DIR, "coupled_axial_qnm.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    np.savez_compressed(os.path.join(RES_DIR, "coupled_qnm_waveforms.npz"), **waveforms_save)

    print(
        f"\n[{time.time()-t0:.1f}s] ALL DONE | GR gates passed: {all_gr_ok} | "
        f"s1^2=1 TD-vs-spec max diff: wR={100*max_td_diff_wR_s1_1:.3f}%, wI={100*max_td_diff_wI_s1_1:.3f}% | "
        f"all s1^2 TD-vs-spec max diff: wR={100*max_td_diff_wR_all:.3f}%, wI={100*max_td_diff_wI_all:.3f}%",
        flush=True,
    )
    assert all_gr_ok, f"GR Leaver gate failed: {gr_gates}"


if __name__ == "__main__":
    main()
