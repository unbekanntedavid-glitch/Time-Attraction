#!/usr/bin/env python3
"""Steps 1, 2, and 4 of the hardened TAL-Einstein-Aether black-hole pipeline:
  - Step 1: Mandatory fail-hard GR gates for axial/polar Love numbers (ell=2,3;
            all s1^2 labels) and GR horizon geometry (H0=0 vs Phi_inv=2).
  - Step 2: Full asymptotic Frobenius + multi-N + multi-window + ln(r) closure
            of the moderate-coupling static Love point (c14=0.10, s1^2=1.0, ell=2)
            with direct honest error bars +- Delta k_2.
  - Step 4: Explicit separation of coordinate/gauge field amplitudes (H0, h0, K,
            delta r_H) from diffeomorphism-invariant horizon shape observables
            (Phi_inv, delta 2D Ricci scalar dR2, Gauss curvature dKG, dA_H=0).

Outputs:
  results/step1_gr_love_horizon_gates.json
  results/step2_love_closure_c010.json
  results/step4_horizon_geometry_closure.json

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))

import tal_bh_bg_solver as BGS
import tal_bh_polar_kernels as PK
import tal_bh_rot_axial_kernels as AK
import gr_reference_gates as GRG

RES_DIR = ROOT / "results"


# ======================================================================
# Chebyshev-Lobatto grid & barycentric interpolation
# ======================================================================
def cheb_lobatto_0b(N: int, b: float) -> Tuple[np.ndarray, np.ndarray]:
    k = np.arange(N + 1)
    x = np.cos(math.pi * k / N)
    u = 0.5 * b * (1.0 - x)  # u=0 is r=inf, u=b is r=r_in
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c = c * ((-1.0) ** k)
    X = np.tile(x, (N + 1, 1))
    D_x = np.outer(c, 1.0 / c) / (X.T - X + np.eye(N + 1))
    D_x -= np.diag(np.sum(D_x, axis=1))
    return u, -(2.0 / b) * D_x


def cheb_barycentric_eval(u_nodes: np.ndarray, f_nodes: np.ndarray, u_eval: np.ndarray) -> np.ndarray:
    """Exact barycentric Chebyshev-Lobatto interpolation (zero Runge error)."""
    N = len(u_nodes) - 1
    w = np.ones(N + 1)
    w[0] = 0.5
    w[N] = 0.5
    w = w * ((-1.0) ** np.arange(N + 1))
    u_eval = np.asarray(u_eval, dtype=float)
    out = np.empty_like(u_eval)
    for idx, ue in enumerate(u_eval):
        diff = ue - u_nodes
        hit = np.where(np.abs(diff) < 1e-14)[0]
        if len(hit) > 0:
            out[idx] = f_nodes[hit[0]]
        else:
            t = w / diff
            out[idx] = np.sum(t * f_nodes) / np.sum(t)
    return out


# ======================================================================
# Axial Static Love ODE Solver (High-Precision DOP853 & Radau)
# ======================================================================
def _axial_static_matrices(bg: dict, r: float, ell: int, s1_sq: float):
    c14 = bg["c14"]
    c1 = s1_sq * c14
    eb, epb, eppb, fb, fpb, fppb, ab, apb, appb = [float(v) for v in BGS.eval_bg_ext(bg, r)]
    H = AK.axial_master_H(float(ell), r, eb, epb, eppb, fb, fpb, fppb, ab, apb, appb, c14, c1)
    idx0 = [0, 3]
    idx1 = [2, 5]
    return H[np.ix_(idx1, idx1)], H[np.ix_(idx0, idx1)], H[np.ix_(idx0, idx0)]


def _axial_ode_rhs(r: float, state: np.ndarray, bg: dict, ell: int, s1_sq: float) -> np.ndarray:
    c14 = bg["c14"]
    K11, K01, K00 = _axial_static_matrices(bg, r, ell, s1_sq)
    if c14 == 0.0:
        Q, pQ = state[0], state[1]
        Qr = (pQ - K01[0, 0] * Q) / K11[0, 0]
        pQr = K01[0, 0] * Qr + K00[0, 0] * Q
        return np.array([Qr, pQr])
    y = state[:2]
    p = state[2:]
    yp = np.linalg.solve(K11, p - K01.T @ y)
    pp = K01 @ yp + K00 @ y
    return np.concatenate([yp, pp])


def solve_axial_love_hardened(
    bg: dict,
    ell: int,
    s1_sq: float = 1.0,
    method: str = "DOP853",
    rtol: float = 1e-12,
    atol: float = 1e-14,
    r_windows: List[Tuple[float, float]] | None = None,
    basis_orders: List[int] | None = None,
) -> dict:
    """Hardened static axial Love solver with full asymptotic Frobenius basis,
    multi-window extraction, and explicit ln(u) diagnostic."""
    c14 = bg["c14"]
    r_MH = float(bg["r_MH"])
    r_max = min(float(bg["r_max"]) * 0.92, 160.0)
    if r_windows is None:
        if c14 == 0.0:
            r_windows = [(2.3, 5.2), (2.5, 6.0), (2.8, 7.0), (3.0, 8.0), (3.3, 9.0)]
        else:
            r_windows = [(12.0, 40.0), (15.0, 50.0), (20.0, 65.0), (25.0, 80.0), (30.0, 100.0)]
    if basis_orders is None:
        basis_orders = [2 * ell + 1, 2 * ell + 2, 2 * ell + 3]

    norm_f = 2.0 * (2.0 ** (2 * ell + 1))

    def integrate_from(r0: float, r1: float, y0: np.ndarray):
        return solve_ivp(
            lambda rv, st: _axial_ode_rhs(rv, st, bg, ell, s1_sq),
            (r0, r1),
            y0,
            method=method,
            rtol=rtol,
            atol=atol,
            dense_output=True,
        )

    if c14 == 0.0:
        # Exact Schwarzschild Frobenius regular IC at r_MH + eps:
        # Q(r_MH) = 1, Q'(r_MH) = (K00 - dK01)/dK11; include O(eps) shift in Q(r_MH + eps)
        # 2nd-order Frobenius expansion at r_MH (eliminates O(eps_h) irregular-mode leak)
        eps_h = 1e-7
        r0 = r_MH + eps_h
        h = 1e-5
        K11_h, K01_h, K00_h = _axial_static_matrices(bg, r_MH, ell, s1_sq)
        K11_p, K01_p, K00_p = _axial_static_matrices(bg, r_MH + h, ell, s1_sq)
        K11_m, K01_m, K00_m = _axial_static_matrices(bg, r_MH - h, ell, s1_sq)
        dK11 = (K11_p - K11_m) / (2.0 * h)
        dK01 = (K01_p - K01_m) / (2.0 * h)
        dK00 = (K00_p - K00_m) / (2.0 * h)
        ddK11 = (K11_p - 2.0 * K11_h + K11_m) / (h ** 2)
        ddK01 = (K01_p - 2.0 * K01_h + K01_m) / (h ** 2)
        # Equation: (K11 y')' + (K01' - K00) y = 0  => at r_MH (K11=0):
        #   O(1): dK11 * yp + (dK01 - K00) * y = 0  => yp = (K00 - dK01) / dK11
        #   O(r-r_MH): 2*dK11 * ypp + (ddK11 + dK01 - K00) * yp + (ddK01 - dK00) * y = 0
        yp0 = (K00_h[0, 0] - dK01[0, 0]) / dK11[0, 0]
        ypp0 = -((ddK11[0, 0] + dK01[0, 0] - K00_h[0, 0]) * yp0 + (ddK01[0, 0] - dK00[0, 0])) / (2.0 * dK11[0, 0])
        Q0 = 1.0 + eps_h * yp0 + 0.5 * (eps_h ** 2) * ypp0
        Qp0 = yp0 + eps_h * ypp0
        K11_0, K01_0, _ = _axial_static_matrices(bg, r0, ell, s1_sq)
        pQ0 = K11_0[0, 0] * Qp0 + K01_0[0, 0] * Q0
        sol = integrate_from(r0, 40.0, np.array([Q0, pQ0]))

        win_k = {}
        basis_k = {}
        log_c_list = []
        for deg in basis_orders:
            vals_d = []
            for r_lo, r_hi in r_windows:
                rs = np.linspace(r_lo, r_hi, 200)
                u = 1.0 / rs
                y_norm = sol.sol(rs)[0] / (rs ** ell)
                u_sc = float(u[0])
                xu = u / u_sc
                Pq = np.vstack([xu ** j for j in range(deg + 1)]).T
                cq, *_ = np.linalg.lstsq(Pq, y_norm, rcond=None)
                kv = float(cq[2 * ell + 1] / (cq[0] * (u_sc ** (2 * ell + 1)))) / norm_f
                vals_d.append(kv)
                if deg == basis_orders[0]:
                    win_k[f"{r_lo:.0f}-{r_hi:.0f}"] = kv
                    Pq_log = np.vstack([xu ** j for j in range(deg + 1)] + [(xu ** (2 * ell + 1)) * np.log(u)]).T
                    cql, *_ = np.linalg.lstsq(Pq_log, y_norm, rcond=None)
                    log_c_list.append(float(cql[-1] / (cql[0] * (u_sc ** (2 * ell + 1)))) / norm_f)
            basis_k[str(deg)] = float(np.median(vals_d))

        k_primary = float(np.median(list(win_k.values())))
        win_spread = 0.5 * (max(win_k.values()) - min(win_k.values()))
        basis_spread = 0.5 * (max(basis_k.values()) - min(basis_k.values()))
        return {
            "method": method,
            "rtol": rtol,
            "k_ell": k_primary,
            "k_by_window": win_k,
            "k_by_basis_order": basis_k,
            "k_log_coeff": float(np.median(log_c_list)),
            "err_window": float(win_spread),
            "err_basis": float(basis_spread),
            "alpha_mix": 0.0,
        }

    # Coupled TAL-EA axial (c14 > 0)
    r_s1 = float(BGS.find_r_s1(bg, s1_sq))
    if abs(s1_sq - 1.0) < 1e-12:
        eps_h = 1e-5
        K11, K01, K00 = _axial_static_matrices(bg, r_MH + eps_h, ell, s1_sq)
        # Two regular Frobenius modes at r_MH (where K11 ~ (r - r_MH)):
        # Regularity requires p(r_MH) = K01^T y(r_MH) => y'(r_MH) finite
        y_init1 = np.array([1.0, 0.0])
        y_init2 = np.array([0.0, 1.0])
        # Solve regular slope from (K11' y' + (K01^T - K01) y' - K00 y) = 0 approximately via finite-step K11
        K11_2, K01_2, K00_2 = _axial_static_matrices(bg, r_MH + 2.0 * eps_h, ell, s1_sq)
        dK11 = (K11_2 - K11) / eps_h
        dK01T = (K01_2.T - K01.T) / eps_h
        M_frob = dK11 + (K01.T - K01)
        sols = []
        for y0 in (y_init1, y_init2):
            yp0 = np.linalg.solve(M_frob, K00 @ y0 - dK01T @ y0)
            y_e = y0 + eps_h * yp0
            p_e = K11 @ yp0 + K01.T @ y_e
            sols.append(integrate_from(r_MH + eps_h, r_max, np.concatenate([y_e, p_e])))
        sol1, sol2 = sols[0], sols[1]
    else:
        # Two-segment shooting from r_s1 < r_MH across r_MH to r_max
        eps_s = 1e-5
        K11, K01, K00 = _axial_static_matrices(bg, r_s1 + eps_s, ell, s1_sq)
        # At r_s1, only the aether channel (1,1) degenerates; 3 regular modes propagate to r_MH
        # Basis of 3 regular states at r_s1 + eps_s:
        inner_ics = [
            np.array([1.0, 0.0, K01[0, 0], K01[1, 0]]),
            np.array([0.0, 1.0, K01[0, 1], K01[1, 1]]),
            np.array([0.0, 0.0, 1.0, 0.0]),
        ]
        eps_m = 2e-4
        inner_sols = [integrate_from(r_s1 + eps_s, r_MH - eps_m, ic) for ic in inner_ics]
        # Match regularity at r_MH (1 singular condition in metric channel => 2 regular outer modes)
        K11m, K01m, _ = _axial_static_matrices(bg, r_MH - eps_m, ell, s1_sq)
        sing_vals = np.array([
            (s.sol(r_MH - eps_m)[2] - K01m[0, 0] * s.sol(r_MH - eps_m)[0] - K01m[1, 0] * s.sol(r_MH - eps_m)[1])
            for s in inner_sols
        ])
        # Nullspace of 1x3 row vector sing_vals -> 2 linearly independent combinations
        _, _, Vh = np.linalg.svd(sing_vals.reshape(1, 3))
        combs = [Vh[1], Vh[2]]
        outer_sols = []
        for comb in combs:
            s_m1 = sum(comb[k] * inner_sols[k].sol(r_MH - eps_m) for k in range(3))
            s_m2 = sum(comb[k] * inner_sols[k].sol(r_MH - 2.0 * eps_m) for k in range(3))
            s_p1 = 3.0 * s_m1 - 2.0 * s_m2
            outer_sols.append(integrate_from(r_MH + eps_m, r_max, s_p1))
        sol1, sol2 = outer_sols[0], outer_sols[1]

    # Cancel growing r^{ell+1} aether tidal mode on [90, 150]
    rs_hi = np.linspace(90.0, min(r_max - 2.0, 150.0), 160)
    u_hi = 1.0 / rs_hi
    Pa = np.vstack([u_hi ** j for j in range(6)]).T
    ca1, *_ = np.linalg.lstsq(Pa, sol1.sol(rs_hi)[1] / (rs_hi ** (ell + 1)), rcond=None)
    ca2, *_ = np.linalg.lstsq(Pa, sol2.sol(rs_hi)[1] / (rs_hi ** (ell + 1)), rcond=None)
    alpha_lock = float(-ca1[0] / ca2[0])

    win_k = {}
    basis_k = {}
    log_c_list = []
    for deg in basis_orders:
        vals_d = []
        for r_lo, r_hi in r_windows:
            rs = np.linspace(r_lo, r_hi, 200)
            u = 1.0 / rs
            Q = sol1.sol(rs)[0] + alpha_lock * sol2.sol(rs)[0]
            y_norm = Q / (rs ** ell)
            u_sc = float(u[0])
            xu = u / u_sc
            Pq = np.vstack([xu ** j for j in range(deg + 1)]).T
            cq, *_ = np.linalg.lstsq(Pq, y_norm, rcond=None)
            kv = float(cq[2 * ell + 1] / (cq[0] * (u_sc ** (2 * ell + 1)))) / norm_f
            vals_d.append(kv)
            if deg == basis_orders[0]:
                win_k[f"{r_lo:.0f}-{r_hi:.0f}"] = kv
                Pq_log = np.vstack([xu ** j for j in range(deg + 1)] + [(xu ** (2 * ell + 1)) * np.log(u)]).T
                cql, *_ = np.linalg.lstsq(Pq_log, y_norm, rcond=None)
                log_c_list.append(float(cql[-1] / (cql[0] * (u_sc ** (2 * ell + 1)))) / norm_f)
        basis_k[str(deg)] = float(np.median(vals_d))

    k_primary = float(np.median(list(win_k.values())))
    win_spread = 0.5 * (max(win_k.values()) - min(win_k.values()))
    basis_spread = 0.5 * (max(basis_k.values()) - min(basis_k.values()))
    return {
        "method": method,
        "rtol": rtol,
        "k_ell": k_primary,
        "k_by_window": win_k,
        "k_by_basis_order": basis_k,
        "k_log_coeff": float(np.median(log_c_list)),
        "err_window": float(win_spread),
        "err_basis": float(basis_spread),
        "alpha_mix": alpha_lock,
    }


# ======================================================================
# Polar Static Love + Invariant Horizon Shape Solver (Cheb-Lobatto)
# ======================================================================
def solve_polar_love_hardened(
    bg: dict,
    ell: int,
    s1_sq: float = 1.0,
    N: int = 60,
    r_windows: List[Tuple[float, float]] | None = None,
    basis_orders: List[int] | None = None,
) -> dict:
    """Hardened polar static Love & invariant horizon-geometry solver.

    Computes:
      - Full 5-field (3-field at c14=0) static solution (H0, H1, K, Ar, At)
      - Full asymptotic Frobenius extraction across multiple radial windows & basis orders
      - Explicit u^{2*ell+1} ln(u) logarithmic-term check
      - Step 4 horizon geometry separation:
          * Gauge/coordinate amplitudes: H0(r_MH), h0(r_MH), K(r_MH), delta_rH
          * Diffeomorphism-invariant horizon shape:
              Phi_inv = K(r_MH) + 2 H0(r_MH) / (r_MH * e'(r_MH))
              delta_R2 / Y_ell = (ell-1)(ell+2) / r_MH^2 * Phi_inv
              delta_KG / Y_ell = 0.5 * delta_R2 / Y_ell
              delta_A_H / A_H  = 0 (exact at O(E) for all ell >= 1)
    """
    c14 = float(bg["c14"])
    c1 = s1_sq * c14
    L_val = float(ell * (ell + 1))
    r_MH = float(bg["r_MH"])
    r_in = float(BGS.find_r_s1(bg, s1_sq)) if c14 > 0.0 else r_MH
    u_max = 1.0 / r_in
    u, Du = cheb_lobatto_0b(N, u_max)
    Du2 = Du @ Du
    M = N + 1
    n_f = 3 if c14 == 0.0 else 5
    p_list = [ell, ell, ell, ell, ell + 1][:n_f]

    C2g = np.zeros((M, n_f, n_f))
    C1g = np.zeros((M, n_f, n_f))
    C0g = np.zeros((M, n_f, n_f))
    for i in range(1, M):
        r_i = 1.0 / u[i]
        eb, epb, eppb, fb, fpb, fppb, ab, apb, appb = [float(v) for v in BGS.eval_bg_ext(bg, r_i)]
        C2, C1, C0, _, _, _ = PK.polar_qnm_matrices(r_i, eb, epb, eppb, fb, fpb, fppb, ab, apb, appb, c14, c1, L_val)
        C2g[i] = C2[:n_f, :n_f]
        C1g[i] = C1[:n_f, :n_f]
        C0g[i] = C0[:n_f, :n_f]

    A = np.zeros((n_f * M, n_f * M))
    rhs = np.zeros(n_f * M)
    for b_i in range(n_f):
        p = p_list[b_i]
        dp = p - ell
        u_fac = np.zeros(M)
        u_fac[1:] = u[1:] ** (-dp)
        D0_b = np.diag(u_fac)
        D1_b = np.diag(u_fac * p * u) - np.diag(u_fac * (u ** 2)) @ Du
        D2_b = (
            np.diag(u_fac * (u ** 4)) @ Du2
            + np.diag(u_fac * 2.0 * (1 - p) * (u ** 3)) @ Du
            + np.diag(u_fac * p * (p - 1) * (u ** 2))
        )
        cs = slice(b_i * M, (b_i + 1) * M)
        for a_i in range(n_f):
            rs = slice(a_i * M, (a_i + 1) * M)
            A[rs, cs] = (
                np.diag(C2g[:, a_i, b_i]) @ D2_b
                + np.diag(C1g[:, a_i, b_i]) @ D1_b
                + np.diag(C0g[:, a_i, b_i]) @ D0_b
            )

    for a_i in range(n_f):
        for i in range(1, M):
            row = a_i * M + i
            nrm = np.linalg.norm(A[row])
            if nrm > 0:
                A[row] /= nrm

    # Exact pure-gravitational outer tidal BCs at u = 0 (r -> inf)
    bc_vals = [1.0, 2.0, 1.0, -0.5]
    for a_i in range(min(n_f, 4)):
        row = a_i * M + 0
        A[row, :] = 0.0
        A[row, a_i * M + 0] = 1.0
        rhs[row] = bc_vals[a_i]
    if n_f == 5:
        row = 4 * M + 0
        A[row, :] = 0.0
        A[row, 4 * M : 5 * M] = Du[0, :]
        rhs[row] = 0.0

    sol_vec = np.linalg.solve(A, rhs)
    lin_res = float(np.max(np.abs(A @ sol_vec - rhs)))
    sol = sol_vec.reshape(n_f, M)
    h0 = sol[0]  # H0(r) / r^ell
    k_norm = sol[2]  # K(r) / r^ell

    # Multi-window & multi-basis-order Frobenius extraction via exact barycentric evaluation
    if r_windows is None:
        if c14 == 0.0:
            r_windows = [(2.3, 6.0), (2.6, 7.5), (3.0, 9.0), (3.4, 11.0), (3.8, 13.0), (4.2, 15.0)]
        else:
            r_windows = [(3.2, 11.0), (3.8, 14.0), (4.5, 18.0), (5.5, 23.0), (6.5, 28.0), (8.0, 36.0)]
    if basis_orders is None:
        basis_orders = [2 * ell + 1, 2 * ell + 2, 2 * ell + 3, 2 * ell + 4]

    norm_f = 2.0 * (2.0 ** (2 * ell + 1))
    win_k = {}
    basis_k = {}
    log_c_list = []
    log_res_ratios = []

    for deg in basis_orders:
        vals_d = []
        for r_lo, r_hi in r_windows:
            u_eval = np.linspace(1.0 / r_hi, 1.0 / r_lo, 140)
            h_eval = cheb_barycentric_eval(u, h0, u_eval)
            # Column-scaled Vandermonde in x_u = u / u_scale for optimal float64 conditioning
            u_sc = float(u_eval[-1])
            xu = u_eval / u_sc
            P = np.vstack([xu ** j for j in range(deg + 1)]).T
            coef_x, *_ = np.linalg.lstsq(P, h_eval, rcond=None)
            c_2l1 = float(coef_x[2 * ell + 1] / (coef_x[0] * (u_sc ** (2 * ell + 1))))
            kv = c_2l1 / norm_f
            vals_d.append(kv)
            if deg == basis_orders[1]:  # primary basis order 2*ell + 2 (= 6 for ell=2, 8 for ell=3)
                win_k[f"{r_lo:.1f}-{r_hi:.1f}"] = kv
                res_p = float(np.max(np.abs(P @ coef_x - h_eval)))
                P_log = np.vstack([xu ** j for j in range(deg + 1)] + [(xu ** (2 * ell + 1)) * np.log(u_eval)]).T
                coef_lx, *_ = np.linalg.lstsq(P_log, h_eval, rcond=None)
                res_l = float(np.max(np.abs(P_log @ coef_lx - h_eval)))
                c_log = float(coef_lx[-1] / (coef_lx[0] * (u_sc ** (2 * ell + 1))))
                log_c_list.append(c_log / norm_f)
                log_res_ratios.append(res_l / max(res_p, 1e-16))
        basis_k[str(deg)] = float(np.median(vals_d))

    k_primary = float(np.median(list(win_k.values())))
    win_spread = 0.5 * (max(win_k.values()) - min(win_k.values()))
    basis_spread = 0.5 * (max(basis_k.values()) - min(basis_k.values()))

    # Step 4: Exact Horizon Geometry Separation at r = r_MH
    u_MH = np.array([1.0 / r_MH])
    h0_rMH = float(cheb_barycentric_eval(u, h0, u_MH)[0])
    k_norm_rMH = float(cheb_barycentric_eval(u, k_norm, u_MH)[0])
    H0_rMH = (r_MH ** ell) * h0_rMH
    K_rMH = (r_MH ** ell) * k_norm_rMH

    _, ep_MH, _, _, _, _, _, _, _ = [float(v) for v in BGS.eval_bg_ext(bg, r_MH)]
    delta_rH = H0_rMH / ep_MH
    Phi_inv = K_rMH + 2.0 * delta_rH / r_MH
    delta_R2_over_Y = ((ell - 1.0) * (ell + 2.0) / (r_MH ** 2)) * Phi_inv
    delta_KG_over_Y = 0.5 * delta_R2_over_Y

    return {
        "N": N,
        "lin_res": lin_res,
        "k_ell": k_primary,
        "k_by_window": win_k,
        "k_by_basis_order": basis_k,
        "k_log_coeff": float(np.median(log_c_list)),
        "log_res_ratio": float(np.median(log_res_ratios)),
        "err_window": float(win_spread),
        "err_basis": float(basis_spread),
        "horizon_geometry": {
            "r_MH": r_MH,
            "ep_MH": ep_MH,
            "h0_rMH_gauge": h0_rMH,
            "H0_rMH_gauge": H0_rMH,
            "K_rMH_gauge": K_rMH,
            "delta_rH_gauge": delta_rH,
            "Phi_inv_shape": Phi_inv,
            "delta_R2_over_Y_inv": delta_R2_over_Y,
            "delta_KG_over_Y_inv": delta_KG_over_Y,
            "delta_A_H_over_A_H_inv": 0.0,
        },
        "u": u,
        "h0": h0,
        "k_norm": k_norm,
    }


def main() -> None:
    t0 = time.time()
    print("=== STEP 1: MANDATORY FAIL-HARD GR GATES (LOVE & HORIZON) ===", flush=True)
    bg_gr = BGS.solve_static_background(0.0)
    gr_records = []

    for ell in GRG.CANONICAL_ELLS:
        ax_gr = solve_axial_love_hardened(bg_gr, ell, s1_sq=1.0, method="DOP853", rtol=1e-13, atol=1e-15)
        pol_gr = solve_polar_love_hardened(bg_gr, ell, s1_sq=1.0, N=60)
        for s1_lbl in GRG.CANONICAL_S1_SQ_LABELS:
            gr_records.append(GRG.assert_gr_love_gate("axial", ell, s1_lbl, ax_gr["k_ell"]))
            gr_records.append(GRG.assert_gr_love_gate("polar", ell, s1_lbl, pol_gr["k_ell"]))
        if ell == 2:
            hg = pol_gr["horizon_geometry"]
            gr_records.append(
                GRG.assert_gr_horizon_gate(
                    2, hg["H0_rMH_gauge"], hg["K_rMH_gauge"], hg["Phi_inv_shape"], hg["delta_R2_over_Y_inv"]
                )
            )
            gr_horizon_ref = hg
        print(
            f"  GR ell={ell}: |k_ax|={abs(ax_gr['k_ell']):.2e} (<1e-8 PASS), "
            f"|k_pol|={abs(pol_gr['k_ell']):.2e} (<1e-8 PASS)",
            flush=True,
        )

    gr_report = GRG.save_and_verify_gr_report(RES_DIR / "step1_gr_love_horizon_gates.json", gr_records)
    print(f"  STEP 1 PASSED: {gr_report['n_passed']}/{gr_report['n_gates']} GR Love & Horizon gates PASS.\n", flush=True)

    # ------------------------------------------------------------------
    # STEP 2: Close ONE Moderate-Coupling Static Love Point (c14=0.10, s1^2=1.0, ell=2)
    # ------------------------------------------------------------------
    print("=== STEP 2: CLOSING STATIC LOVE POINT (c14=0.10, s1^2=1.0, ell=2) ===", flush=True)
    bg_010 = BGS.solve_static_background(0.10)

    # Polar multi-N convergence (5 N levels)
    polar_N_list = [36, 48, 60, 72, 84]
    polar_N_sweep = {}
    for Nv in polar_N_list:
        res_p = solve_polar_love_hardened(bg_010, ell=2, s1_sq=1.0, N=Nv)
        polar_N_sweep[str(Nv)] = {
            "N": Nv,
            "k_2_polar": res_p["k_ell"],
            "lin_res": res_p["lin_res"],
            "err_window": res_p["err_window"],
            "err_basis": res_p["err_basis"],
            "k_log_coeff": res_p["k_log_coeff"],
            "log_res_ratio": res_p["log_res_ratio"],
            "k_by_window": res_p["k_by_window"],
            "k_by_basis_order": res_p["k_by_basis_order"],
        }
        if Nv == 84:
            pol_010_best = res_p
        print(
            f"  Polar N={Nv:2d}: k_2={res_p['k_ell']:+.7f}, "
            f"err_win={res_p['err_window']:.2e}, err_basis={res_p['err_basis']:.2e}, "
            f"k_log={res_p['k_log_coeff']:+.2e}, lin_res={res_p['lin_res']:.2e}",
            flush=True,
        )

    k2_pol_val = polar_N_sweep["84"]["k_2_polar"]
    err_pol_N = abs(polar_N_sweep["84"]["k_2_polar"] - polar_N_sweep["72"]["k_2_polar"])
    err_pol_win = polar_N_sweep["84"]["err_window"]
    err_pol_basis = polar_N_sweep["84"]["err_basis"]
    err_pol_tot = math.sqrt(err_pol_N**2 + err_pol_win**2 + err_pol_basis**2)

    # Axial multi-tolerance + dual-solver (DOP853 vs Radau) convergence
    axial_tol_list = [1e-9, 1e-10, 1e-11, 1e-12]
    axial_sweep = {}
    for rt in axial_tol_list:
        res_a = solve_axial_love_hardened(bg_010, ell=2, s1_sq=1.0, method="DOP853", rtol=rt, atol=rt * 1e-2)
        axial_sweep[f"DOP853_{rt:.0e}"] = {
            "method": "DOP853",
            "rtol": rt,
            "k_2_axial": res_a["k_ell"],
            "err_window": res_a["err_window"],
            "err_basis": res_a["err_basis"],
            "k_log_coeff": res_a["k_log_coeff"],
            "k_by_window": res_a["k_by_window"],
            "k_by_basis_order": res_a["k_by_basis_order"],
        }
        print(
            f"  Axial DOP853 rtol={rt:.0e}: k_2={res_a['k_ell']:+.7f}, "
            f"err_win={res_a['err_window']:.2e}, err_basis={res_a['err_basis']:.2e}",
            flush=True,
        )
    res_a_rad = solve_axial_love_hardened(bg_010, ell=2, s1_sq=1.0, method="Radau", rtol=1e-11, atol=1e-13)
    axial_sweep["Radau_1e-11"] = {
        "method": "Radau",
        "rtol": 1e-11,
        "k_2_axial": res_a_rad["k_ell"],
        "err_window": res_a_rad["err_window"],
        "err_basis": res_a_rad["err_basis"],
        "k_log_coeff": res_a_rad["k_log_coeff"],
    }
    k2_ax_val = axial_sweep["DOP853_1e-12"]["k_2_axial"]
    err_ax_N = max(
        abs(axial_sweep["DOP853_1e-12"]["k_2_axial"] - axial_sweep["DOP853_1e-11"]["k_2_axial"]),
        abs(axial_sweep["DOP853_1e-12"]["k_2_axial"] - res_a_rad["k_ell"]),
    )
    err_ax_win = axial_sweep["DOP853_1e-12"]["err_window"]
    err_ax_basis = axial_sweep["DOP853_1e-12"]["err_basis"]
    err_ax_tot = math.sqrt(err_ax_N**2 + err_ax_win**2 + err_ax_basis**2)

    print(
        f"\n  CLOSED POINT (c14=0.10, s1^2=1.0, ell=2):\n"
        f"    k_2^polar = {k2_pol_val:+.6f} +- {err_pol_tot:.6f} "
        f"(N={err_pol_N:.2e}, win={err_pol_win:.2e}, basis={err_pol_basis:.2e})\n"
        f"    k_2^axial = {k2_ax_val:+.6f} +- {err_ax_tot:.6f} "
        f"(solver/tol={err_ax_N:.2e}, win={err_ax_win:.2e}, basis={err_ax_basis:.2e})",
        flush=True,
    )

    # Mandatory closure assertion: polar k_2 must be cleanly resolved (|k_2| > 5 * err_tot)
    if not (abs(k2_pol_val) > 5.0 * err_pol_tot and err_pol_tot < 5e-3):
        raise RuntimeError(f"Step 2 polar Love closure FAILED: k2={k2_pol_val} +- {err_pol_tot}")

    step2_out = {
        "point": {"c14": 0.10, "s1_sq": 1.0, "ell": 2},
        "polar": {
            "k_2": k2_pol_val,
            "err_total": err_pol_tot,
            "err_N": err_pol_N,
            "err_window": err_pol_win,
            "err_basis": err_pol_basis,
            "snr_sigma": abs(k2_pol_val) / max(err_pol_tot, 1e-15),
            "N_sweep": polar_N_sweep,
        },
        "axial": {
            "k_2": k2_ax_val,
            "err_total": err_ax_tot,
            "err_solver_tol": err_ax_N,
            "err_window": err_ax_win,
            "err_basis": err_ax_basis,
            "sweep": axial_sweep,
        },
        "passed": True,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    (RES_DIR / "step2_love_closure_c010.json").write_text(json.dumps(step2_out, indent=2) + "\n", encoding="utf-8")

    # ------------------------------------------------------------------
    # STEP 4: Horizon Geometry Separation (GR vs c14=0.10)
    # ------------------------------------------------------------------
    print("\n=== STEP 4: HORIZON GEOMETRY SEPARATION (GAUGE AMPLITUDE vs INVARIANT SHAPE) ===", flush=True)
    hg_010 = pol_010_best["horizon_geometry"]
    # Also check N=72 vs N=84 convergence on horizon geometry
    hg_010_72 = solve_polar_love_hardened(bg_010, ell=2, s1_sq=1.0, N=72)["horizon_geometry"]
    err_Phi = abs(hg_010["Phi_inv_shape"] - hg_010_72["Phi_inv_shape"])
    err_R2 = abs(hg_010["delta_R2_over_Y_inv"] - hg_010_72["delta_R2_over_Y_inv"])
    shift_Phi_pct = 100.0 * (hg_010["Phi_inv_shape"] - gr_horizon_ref["Phi_inv_shape"]) / gr_horizon_ref["Phi_inv_shape"]
    shift_R2_pct = 100.0 * (hg_010["delta_R2_over_Y_inv"] - gr_horizon_ref["delta_R2_over_Y_inv"]) / gr_horizon_ref["delta_R2_over_Y_inv"]

    print(
        f"  GR (c14=0.00):   H0(r_MH)={gr_horizon_ref['H0_rMH_gauge']:+.3e} (gauge), "
        f"K(r_MH)={gr_horizon_ref['K_rMH_gauge']:+.6f}, "
        f"Phi_inv={gr_horizon_ref['Phi_inv_shape']:+.6f}, "
        f"dR2/Y_2={gr_horizon_ref['delta_R2_over_Y_inv']:+.6f}, dA_H=0",
        flush=True,
    )
    print(
        f"  TAL (c14=0.10):  H0(r_MH)={hg_010['H0_rMH_gauge']:+.6f} (gauge), "
        f"K(r_MH)={hg_010['K_rMH_gauge']:+.6f}, "
        f"Phi_inv={hg_010['Phi_inv_shape']:+.6f} ({shift_Phi_pct:+.3f}% vs GR), "
        f"dR2/Y_2={hg_010['delta_R2_over_Y_inv']:+.6f} ({shift_R2_pct:+.3f}% vs GR, err={err_R2:.2e}), dA_H=0",
        flush=True,
    )

    step4_out = {
        "gr_c14_0": gr_horizon_ref,
        "tal_c14_010_s1_1": hg_010,
        "convergence_N72_vs_N84": {"err_Phi_inv": err_Phi, "err_delta_R2": err_R2},
        "shift_vs_GR_pct": {"Phi_inv_pct": shift_Phi_pct, "delta_R2_pct": shift_R2_pct},
        "physical_interpretation": (
            "In GR Schwarzschild, H0(r_MH)=0 is a gauge/Killing-horizon condition, NOT horizon shape rigidity: "
            "the diffeomorphism-invariant 2-sphere Ricci scalar perturbation dR2/Y_2 = +2.0 (Phi_inv = 2 M^2) is strictly "
            "nonzero in GR even though k_2=0. In TAL-EA at c14=0.10, both the gauge amplitude H0(r_MH) becomes nonzero "
            "and the invariant horizon shape quadrupole Phi_inv / dR2 shifts quantitatively relative to GR, while "
            "linearized horizon area perturbation dA_H = 0 identically for all ell >= 1."
        ),
        "passed": True,
    }
    (RES_DIR / "step4_horizon_geometry_closure.json").write_text(json.dumps(step4_out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSteps 1, 2, 4 ALL PASSED in {round(time.time() - t0, 2)}s.", flush=True)


if __name__ == "__main__":
    main()
