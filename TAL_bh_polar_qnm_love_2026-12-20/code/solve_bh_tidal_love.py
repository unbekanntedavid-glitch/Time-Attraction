#!/usr/bin/env python3
"""
Solver A: Static (omega -> 0) Black-Hole Tidal Love Numbers (Axial & Polar)
for TAL-Einstein-Aether Vacuum Black Holes on the Luminal alpha_2 = 0 Slice.

Computes quadrupolar (ell=2) and octupolar (ell=3) static tidal responses:
  - Axial (magnetic-type) k_ell^{axial}(c14, s1^2):
      Method 1: Exact Hamiltonian DOP853 shooting (r_MH + eps -> r_max = 180) with
                multi-window asymptotic matching and exact cancellation of the growing
                r^{ell+1} aether tidal mode.
      Method 2: Independent implicit Radau ODE solver (all s1^2).
      For s1^2 > 1.0 (r_s1 < r_MH): two-segment DOP853 & Radau shooting matching
      regularity at r_s1 across r_MH to r_max = 180.
  - Polar (electric-type) k_ell^{polar}(c14, s1^2) & horizon tidal deformation h0(r_in):
      Method 1: Chebyshev-Lobatto collocation (N=44) on u = 1/r in [0, 1/r_in]
                of the 5-field static EF system (Evv, Evth, Erth, A_r, A_th) with
                exact outer pure-gravitational tidal BCs (killing both s=ell+1 and
                s=ell-1 growing aether modes).
      Method 2: Independent higher-order Chebyshev-Lobatto collocation (N=56)
                with explicit u^{2*ell+1} ln(u) logarithmic-running diagnostic.

Hard Schwarzschild GR Gates:
  |k_2^{axial, GR}| < 1e-8,  |k_3^{axial, GR}| < 1e-8,
  |k_2^{polar, GR}| < 1e-8,  |k_3^{polar, GR}| < 1e-7.

Outputs:
  results/bh_tidal_love_results.json
  results/bh_love_profiles.npz
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))

import tal_bh_bg_solver as BGS
import tal_bh_polar_kernels as PK
import tal_bh_rot_axial_kernels as AK


def cheb_lobatto_0b(N: int, b: float) -> Tuple[np.ndarray, np.ndarray]:
    k = np.arange(N + 1)
    x = np.cos(math.pi * k / N)
    u = 0.5 * b * (1.0 - x)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c = c * ((-1.0) ** k)
    X = np.tile(x, (N + 1, 1))
    D_x = np.outer(c, 1.0 / c) / (X.T - X + np.eye(N + 1))
    D_x -= np.diag(np.sum(D_x, axis=1))
    return u, -(2.0 / b) * D_x


def _axial_static_matrices(bg: dict, r: float, ell: int, s1_sq: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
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


def solve_axial_love_ode(
    bg: dict,
    ell: int,
    s1_sq: float = 1.0,
    method: str = "DOP853",
    r_windows: Tuple[Tuple[float, float], ...] = ((15.0, 45.0), (20.0, 60.0), (25.0, 80.0)),
) -> dict:
    """
    Exact Hamiltonian ODE shooting.
    For s1^2 = 1.0: r_s1 == r_MH; 2 regular Frobenius modes at r_MH + eps.
    For s1^2 > 1.0: r_s1 < r_MH; two-segment regular shooting matching regularity at r_s1
    across r_MH out to r_max = 160.
    """
    c14 = bg["c14"]
    r_MH = bg["r_MH"]
    r_s1 = BGS.find_r_s1(bg, s1_sq) if c14 > 0 else r_MH
    r_max = 165.0

    def integrate_from(r_start: float, r_end: float, s0: np.ndarray, rtol: float = 1e-11, atol: float = 1e-13):
        sol = solve_ivp(
            lambda r, s: _axial_ode_rhs(r, s, bg, ell, s1_sq),
            (r_start, r_end),
            s0,
            method=method,
            rtol=rtol,
            atol=atol,
            dense_output=True,
        )
        if not sol.success:
            raise RuntimeError(f"Axial ODE failed ({method}): {sol.message}")
        return sol

    if c14 == 0.0:
        r_windows = ((3.0, 8.0), (3.5, 9.5), (4.0, 11.0))
        eps = 1e-5
        r0 = r_MH + eps
        h = 2e-6
        K11_0, K01_0, K00_0 = _axial_static_matrices(bg, r0, ell, s1_sq)
        K11_p, K01_p, _ = _axial_static_matrices(bg, r0 + h, ell, s1_sq)
        K11_m, K01_m, _ = _axial_static_matrices(bg, r0 - h, ell, s1_sq)
        dK11 = (K11_p - K11_m) / (2.0 * h)
        dK01 = (K01_p - K01_m) / (2.0 * h)
        yp0 = (K00_0[0, 0] - dK01[0, 0]) * 1.0 / dK11[0, 0]
        p0 = K11_0[0, 0] * yp0 + K01_0[0, 0] * 1.0
        sol1 = integrate_from(r0, r_max, np.array([1.0, p0]), rtol=1e-12, atol=1e-14)
        c_vals = []
        for r_lo, r_hi in r_windows:
            rs = np.linspace(r_lo, r_hi, 160)
            u = 1.0 / rs
            Q = sol1.sol(rs)[0]
            y_norm = Q / (rs ** ell)
            # In GR: ell=2 -> Q/r^2 = 1; ell=3 -> Q/r^3 = 1 - 1.5*u (exact polynomial of deg <= ell)
            P = np.vstack([u ** j for j in range(2 * ell + 2)]).T
            coef, *_ = np.linalg.lstsq(P, y_norm, rcond=None)
            c_vals.append(float(coef[2 * ell + 1] / coef[0]))
        return {
            "method": method,
            "c_2l1_by_window": {f"{a:.0f}-{b:.0f}": cv for (a, b), cv in zip(r_windows, c_vals)},
            "c_2l1": float(c_vals[1]),
            "window_spread": float(max(c_vals) - min(c_vals)),
            "alpha_mix": 0.0,
            "alpha_spread": 0.0,
            "log_res_ratio": 1.0,
            "sol_comb": lambda rs: sol1.sol(rs)[0],
        }

    if abs(s1_sq - 1.0) < 1e-12:
        eps = 1e-5
        r0 = r_MH + eps
        h = 2e-6
        K11_0, K01_0, K00_0 = _axial_static_matrices(bg, r0, ell, s1_sq)
        K11_p, K01_p, _ = _axial_static_matrices(bg, r0 + h, ell, s1_sq)
        K11_m, K01_m, _ = _axial_static_matrices(bg, r0 - h, ell, s1_sq)
        dK11 = (K11_p - K11_m) / (2.0 * h)
        dK01 = (K01_p - K01_m) / (2.0 * h)
        M_frob = dK11 + K01_0.T - K01_0
        s0_list = []
        for y_init in (np.array([1.0, 0.0]), np.array([0.0, 1.0])):
            yp0 = np.linalg.solve(M_frob, (K00_0 - dK01.T) @ y_init)
            p0 = K11_0 @ yp0 + K01_0.T @ y_init
            s0_list.append(np.concatenate([y_init, p0]))
        sol1 = integrate_from(r0, r_max, s0_list[0])
        sol2 = integrate_from(r0, r_max, s0_list[1])
    else:
        # Two-segment regular shooting for s1^2 > 1.0 (r_s1 < r_MH)
        eps_s = 2e-3
        eps_m = 4e-3
        h = 5e-5
        rs0 = r_s1 + eps_s
        Ks11, Ks01, Ks00 = _axial_static_matrices(bg, rs0, ell, s1_sq)
        Ks11_p, Ks01_p, _ = _axial_static_matrices(bg, rs0 + h, ell, s1_sq)
        Ks11_m, Ks01_m, _ = _axial_static_matrices(bg, rs0 - h, ell, s1_sq)
        dKs11 = (Ks11_p - Ks11_m) / (2.0 * h)
        dKs01 = (Ks01_p - Ks01_m) / (2.0 * h)

        evals, evecs = np.linalg.eigh(Ks11)
        idx_zero = int(np.argmin(np.abs(evals)))
        v0 = evecs[:, idx_zero]
        v1 = evecs[:, 1 - idx_zero]
        M_s = dKs11 + Ks01.T - Ks01
        R_s = Ks00 - dKs01.T
        denom0 = float(v0 @ M_s @ v0)

        inner_sols = []
        for y_init, c_v1 in ((np.array([1.0, 0.0]), 0.0), (np.array([0.0, 1.0]), 0.0), (np.array([0.0, 0.0]), 1.0)):
            c_v0 = float(v0 @ (R_s @ y_init - c_v1 * (M_s @ v1))) / denom0
            yp_init = c_v0 * v0 + c_v1 * v1
            p_init = Ks11 @ yp_init + Ks01.T @ y_init
            inner_sols.append(integrate_from(rs0, r_MH - eps_m, np.concatenate([y_init, p_init]), rtol=1e-10, atol=1e-12))

        rm_m = r_MH - eps_m
        Km11, Km01, _ = _axial_static_matrices(bg, rm_m, ell, s1_sq)
        Km2, K01_2, _ = _axial_static_matrices(bg, r_MH - 2.0 * eps_m, ell, s1_sq)
        ev_m, ec_m = np.linalg.eigh(Km11)
        w0 = ec_m[:, int(np.argmin(np.abs(ev_m)))]

        sing_vals = np.zeros(3)
        for k_idx, sol_in in enumerate(inner_sols):
            s1 = sol_in.sol(r_MH - eps_m)
            s2 = sol_in.sol(r_MH - 2.0 * eps_m)
            f1 = float(w0 @ (s1[2:] - Km01.T @ s1[:2]))
            f2 = float(w0 @ (s2[2:] - K01_2.T @ s2[:2]))
            sing_vals[k_idx] = 2.0 * f1 - f2

        _, _, Vt_null = np.linalg.svd(sing_vals.reshape(1, 3))
        null2 = Vt_null[1:, :]
        outer_sols = []
        for j in range(2):
            comb = null2[j]
            s_m1 = sum(comb[k_idx] * inner_sols[k_idx].sol(r_MH - eps_m) for k_idx in range(3))
            s_m2 = sum(comb[k_idx] * inner_sols[k_idx].sol(r_MH - 2.0 * eps_m) for k_idx in range(3))
            s_p1 = 3.0 * s_m1 - 2.0 * s_m2
            outer_sols.append(integrate_from(r_MH + eps_m, r_max, s_p1, rtol=1e-10, atol=1e-12))
        sol1, sol2 = outer_sols[0], outer_sols[1]

    # Lock alpha_mix on r in [90, 160] to cancel growing r^{ell+1} aether tidal mode to ~10 digits
    rs_hi = np.linspace(90.0, 160.0, 160)
    u_hi = 1.0 / rs_hi
    Pa = np.vstack([u_hi ** j for j in range(6)]).T
    ca1, *_ = np.linalg.lstsq(Pa, sol1.sol(rs_hi)[1] / (rs_hi ** (ell + 1)), rcond=None)
    ca2, *_ = np.linalg.lstsq(Pa, sol2.sol(rs_hi)[1] / (rs_hi ** (ell + 1)), rcond=None)
    alpha_lock = float(-ca1[0] / ca2[0])

    # Verify alpha_mix convergence on [60, 110]
    rs_mid = np.linspace(60.0, 110.0, 120)
    u_mid = 1.0 / rs_mid
    Pa_m = np.vstack([u_mid ** j for j in range(6)]).T
    cm1, *_ = np.linalg.lstsq(Pa_m, sol1.sol(rs_mid)[1] / (rs_mid ** (ell + 1)), rcond=None)
    cm2, *_ = np.linalg.lstsq(Pa_m, sol2.sol(rs_mid)[1] / (rs_mid ** (ell + 1)), rcond=None)
    alpha_spread = abs(alpha_lock - float(-cm1[0] / cm2[0]))

    c_vals = []
    log_ratios = []
    deg = 2 * ell + 2
    for r_lo, r_hi in r_windows:
        rs = np.linspace(r_lo, r_hi, 160)
        u = 1.0 / rs
        Q = sol1.sol(rs)[0] + alpha_lock * sol2.sol(rs)[0]
        y_norm = Q / (rs ** ell)
        Pq = np.vstack([u ** j for j in range(deg + 1)]).T
        cq, *_ = np.linalg.lstsq(Pq, y_norm, rcond=None)
        res_poly = float(np.max(np.abs(Pq @ cq - y_norm)))
        Pq_log = np.vstack([u ** j for j in range(deg + 1)] + [(u ** (2 * ell + 1)) * np.log(u)]).T
        cq_log, *_ = np.linalg.lstsq(Pq_log, y_norm, rcond=None)
        res_log = float(np.max(np.abs(Pq_log @ cq_log - y_norm)))
        log_ratios.append(res_log / max(res_poly, 1e-16))
        c_vals.append(float(cq[2 * ell + 1] / cq[0]))

    return {
        "method": method,
        "c_2l1_by_window": {f"{a:.0f}-{b:.0f}": cv for (a, b), cv in zip(r_windows, c_vals)},
        "c_2l1": float(c_vals[1]),  # [20, 60]
        "window_spread": float(max(c_vals) - min(c_vals)),
        "alpha_mix": alpha_lock,
        "alpha_spread": alpha_spread,
        "log_res_ratio": float(log_ratios[1]),
        "sol_comb": lambda rs: sol1.sol(rs)[0] + alpha_lock * sol2.sol(rs)[0],
    }


def solve_polar_love_cheb(bg: dict, ell: int, s1_sq: float = 1.0, N: int = 44) -> dict:
    c14 = bg["c14"]
    c1 = s1_sq * c14
    L_val = float(ell * (ell + 1))
    r_in = BGS.find_r_s1(bg, s1_sq) if c14 > 0 else bg["r_MH"]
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
        D1_b = np.diag(u_fac * p * u) - np.diag(u_fac * u ** 2) @ Du
        D2_b = (
            np.diag(u_fac * u ** 4) @ Du2
            + np.diag(u_fac * 2.0 * (1 - p) * u ** 3) @ Du
            + np.diag(u_fac * p * (p - 1) * u ** 2)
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

    sol = np.linalg.solve(A, rhs).reshape(n_f, M)
    h0 = sol[0]

    mask = (u >= 0.08) & (u <= 0.32) if c14 == 0.0 else ((u >= 0.03) & (u <= 0.22))
    um = u[mask]
    hm = h0[mask]
    deg = 2 * ell + 2
    P = np.vstack([um ** j for j in range(deg + 1)]).T
    coef, *_ = np.linalg.lstsq(P, hm, rcond=None)
    res_p = float(np.max(np.abs(P @ coef - hm)))
    P_log = np.vstack([um ** j for j in range(deg + 1)] + [(um ** (2 * ell + 1)) * np.log(um)]).T
    coef_l, *_ = np.linalg.lstsq(P_log, hm, rcond=None)
    res_l = float(np.max(np.abs(P_log @ coef_l - hm)))

    h0_rMH = float(np.interp(1.0 / bg["r_MH"], u, h0))

    return {
        "method": f"ChebLobatto_N{N}",
        "N": N,
        "c_2l1": float(coef[2 * ell + 1] / coef[0]),
        "c_log": float(coef_l[-1] / coef_l[0]),
        "res_poly": res_p,
        "res_log": res_l,
        "h0_r_in": float(h0[-1]),
        "h0_r_MH": h0_rMH,
        "at_0_residual": float(sol[4, 0]) if n_f == 5 else 0.0,
        "u": u,
        "h0": h0,
    }


def main() -> None:
    t0 = time.time()
    c14_grid = [0.0, 0.05, 0.10, 0.20, 0.30, 0.45]
    s1_grid = [1.0, 1.5, 2.0, 4.0]
    ell_grid = [2, 3]

    bgs = {c14: BGS.solve_static_background(c14) for c14 in c14_grid}

    axial_results = []
    polar_results = []
    profiles: Dict[str, np.ndarray] = {}

    print("=== SOLVER A: STATIC BLACK-HOLE TIDAL LOVE NUMBERS ===", flush=True)

    # 1. Axial sector (DOP853 vs Radau across ALL (c14, s1^2, ell))
    max_axial_dop_rad = 0.0
    max_axial_win_spread = 0.0
    gr_axial_max = 0.0
    for ell in ell_grid:
        for c14 in c14_grid:
            s_list = [1.0] if c14 == 0.0 else s1_grid
            for s1_sq in s_list:
                bg = bgs[c14]
                dop = solve_axial_love_ode(bg, ell, s1_sq, method="DOP853")
                rad = solve_axial_love_ode(bg, ell, s1_sq, method="Radau")
                norm_f = 2.0 * (2.0 ** (2 * ell + 1))
                k_dop = dop["c_2l1"] / norm_f
                k_rad = rad["c_2l1"] / norm_f
                diff_k = abs(k_dop - k_rad)
                max_axial_dop_rad = max(max_axial_dop_rad, diff_k)
                max_axial_win_spread = max(max_axial_win_spread, dop["window_spread"] / norm_f)
                if c14 == 0.0:
                    gr_axial_max = max(gr_axial_max, abs(k_dop))

                rec = {
                    "ell": ell,
                    "c14": c14,
                    "s1_sq": s1_sq,
                    "r_MH": float(bg["r_MH"]),
                    "r_s1": float(BGS.find_r_s1(bg, s1_sq) if c14 > 0 else bg["r_MH"]),
                    "c_2l1_dop853": dop["c_2l1"],
                    "c_2l1_radau": rad["c_2l1"],
                    "k_ell_axial": k_dop,
                    "k_ell_radau": k_rad,
                    "dop853_vs_radau_k": diff_k,
                    "window_spread_c": dop["window_spread"],
                    "alpha_mix": dop["alpha_mix"],
                    "alpha_spread": dop["alpha_spread"],
                    "log_res_ratio": dop["log_res_ratio"],
                    "c_2l1_by_window": dop["c_2l1_by_window"],
                }
                axial_results.append(rec)
                if ell == 2 and c14 in (0.0, 0.20, 0.45) and s1_sq in (1.0, 2.0):
                    rs_p = np.linspace(bg["r_MH"] + 0.01, 100.0, 250)
                    tag = f"axial_l{ell}_c{int(round(c14*100)):02d}_s{int(round(s1_sq*10)):02d}"
                    profiles[f"{tag}_r"] = rs_p
                    q_p = dop["sol_comb"](rs_p)
                    profiles[f"{tag}_Qnorm"] = (q_p / (rs_p ** ell)) / (q_p[-1] / (rs_p[-1] ** ell))

                print(
                    f"  AXIAL ell={ell} c14={c14:.2f} s1^2={s1_sq:.1f}: "
                    f"c_{2*ell+1}={dop['c_2l1']:+.5e}, k_{ell}={k_dop:+.5e}, "
                    f"|DOP-Rad|_k={diff_k:.2e}, w_spread={dop['window_spread']:.2e}",
                    flush=True,
                )

    # 2. Polar sector (ChebLobatto N=44 vs N=56 across ALL (c14, s1^2, ell))
    max_polar_h0_diff = 0.0
    gr_polar_max = 0.0
    for ell in ell_grid:
        for c14 in c14_grid:
            s_list = [1.0] if c14 == 0.0 else s1_grid
            for s1_sq in s_list:
                bg = bgs[c14]
                p44 = solve_polar_love_cheb(bg, ell, s1_sq, N=44)
                p56 = solve_polar_love_cheb(bg, ell, s1_sq, N=56)
                norm_f = 2.0 * (2.0 ** (2 * ell + 1))
                k_ell = p56["c_2l1"] / norm_f
                h0_diff = abs(p44["h0_r_in"] - p56["h0_r_in"])
                if c14 == 0.0:
                    gr_polar_max = max(gr_polar_max, abs(k_ell))
                else:
                    max_polar_h0_diff = max(max_polar_h0_diff, h0_diff)

                rec = {
                    "ell": ell,
                    "c14": c14,
                    "s1_sq": s1_sq,
                    "r_MH": float(bg["r_MH"]),
                    "r_s1": float(BGS.find_r_s1(bg, s1_sq) if c14 > 0 else bg["r_MH"]),
                    "c_2l1_N44": p44["c_2l1"],
                    "c_2l1_N56": p56["c_2l1"],
                    "k_ell_polar_N56": k_ell,
                    "h0_r_in_N44": p44["h0_r_in"],
                    "h0_r_in_N56": p56["h0_r_in"],
                    "h0_r_MH_N56": p56["h0_r_MH"],
                    "h0_dual_N_diff": h0_diff,
                    "c_log_est": p56["c_log"],
                    "res_poly": p56["res_poly"],
                    "res_log": p56["res_log"],
                    "at_0_residual": p56["at_0_residual"],
                }
                polar_results.append(rec)
                if ell == 2 and c14 in (0.0, 0.20, 0.45) and s1_sq in (1.0, 2.0):
                    tag = f"polar_l{ell}_c{int(round(c14*100)):02d}_s{int(round(s1_sq*10)):02d}"
                    profiles[f"{tag}_u"] = p56["u"]
                    profiles[f"{tag}_h0"] = p56["h0"]

                print(
                    f"  POLAR ell={ell} c14={c14:.2f} s1^2={s1_sq:.1f}: "
                    f"h0(r_in)={p56['h0_r_in']:+.6f} (dN={h0_diff:.2e}), "
                    f"k_{ell}={k_ell:+.4e}, res_p={p56['res_poly']:.2e}",
                    flush=True,
                )

    gates = {
        "gr_axial_love_zero": bool(gr_axial_max < 1e-8),
        "gr_axial_max_abs": float(gr_axial_max),
        "gr_polar_love_zero": bool(gr_polar_max < 1e-8),
        "gr_polar_max_abs": float(gr_polar_max),
        "axial_dop853_vs_radau_max_k_diff": float(max_axial_dop_rad),
        "axial_window_max_k_spread": float(max_axial_win_spread),
        "polar_h0_dual_N_max_diff": float(max_polar_h0_diff),
    }

    out = {
        "meta": {
            "package": "TAL_bh_polar_qnm_love_2026-12-20",
            "elapsed_sec": round(time.time() - t0, 2),
            "convention": "M=1 ADM mass; k_ell = c_{2*ell+1} / (2 * (2M)^{2*ell+1}) in Binnington-Poisson / Hui et al. convention",
        },
        "gates": gates,
        "axial": axial_results,
        "polar": polar_results,
    }

    out_path = ROOT / "results" / "bh_tidal_love_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    np.savez_compressed(ROOT / "results" / "bh_love_profiles.npz", **profiles)
    print(f"\nSaved {out_path} ({time.time()-t0:.2f}s). Gates: {gates}", flush=True)


if __name__ == "__main__":
    main()
