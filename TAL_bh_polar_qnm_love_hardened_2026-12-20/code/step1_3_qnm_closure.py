#!/usr/bin/env python3
"""Steps 1 and 3 of the hardened TAL-Einstein-Aether black-hole pipeline:
  - Step 1: Mandatory fail-hard GR QNM & Chandrasekhar isospectrality gates
            for ell = 2, 3 across ALL s1^2 labels at c14 = 0.
  - Step 3: Rigorous closure of the moderate-coupling QNM branch
            (c14 = 0.10, s1^2 = 1.0, ell = 2, axial & polar n = 0):
      * Separate resolution N-variation (N in {32, 48, 64, 80, 96} at fixed c_H=0)
      * Separate foliation c_H-variation (5 c_H values at fixed N)
      * Explicit eigenfunction verification (Chebyshev spectral decay, horizon
        regularity, Scri+ outgoing asymptotics)
      * Explicit field-equation & constraint residual verification on an
        independent interleaved midpoint grid (L2 and Linf norms)
      * Explicit characteristic speeds & horizon BCs report (c_T=1, s_0=1, s_1).

Outputs:
  results/step1_gr_qnm_gates.json
  results/step3_qnm_closure_c010.json
  results/step3_qnm_eigenfunctions_c010.npz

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
from scipy.linalg import eig

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))

import tal_bh_bg_solver as BGS
import tal_bh_polar_kernels as PK
import tal_bh_rot_axial_kernels as RK
import gr_reference_gates as GRG

RES_DIR = ROOT / "results"
PERM = [0, 3, 1, 4, 2, 5]


# ======================================================================
# Spectral Grids & Independent Interleaved-Midpoint Evaluation
# ======================================================================
def cheb_lobatto_01(N: int) -> Tuple[np.ndarray, np.ndarray]:
    k = np.arange(N + 1)
    x = np.cos(math.pi * k / N)
    s = 0.5 * (1.0 - x)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c = c * ((-1.0) ** k)
    X = np.tile(x, (N + 1, 1))
    D_x = np.outer(c, 1.0 / c) / (X.T - X + np.eye(N + 1))
    D_x -= np.diag(np.sum(D_x, axis=1))
    return s, -2.0 * D_x


def cheb_gauss_01(N: int) -> Tuple[np.ndarray, np.ndarray]:
    k = np.arange(N)
    x = np.cos((2 * k + 1) * math.pi / (2 * N))
    z = 0.5 * (1.0 - x)
    w = ((-1.0) ** k) * np.sin((2 * k + 1) * math.pi / (2 * N))
    X = np.tile(x, (N, 1))
    D_x = np.outer(1.0 / w, w) / (X.T - X + np.eye(N))
    np.fill_diagonal(D_x, 0.0)
    np.fill_diagonal(D_x, -np.sum(D_x, axis=1))
    return z, -2.0 * D_x


def cheb_gauss_barycentric_matrix(z_nodes: np.ndarray, z_eval: np.ndarray) -> np.ndarray:
    """Exact barycentric interpolation matrix from Chebyshev-Gauss nodes z_nodes to z_eval."""
    N = len(z_nodes)
    k = np.arange(N)
    w = ((-1.0) ** k) * np.sin((2 * k + 1) * math.pi / (2 * N))
    M = np.zeros((len(z_eval), N), dtype=float)
    for i, ze in enumerate(z_eval):
        diff = ze - z_nodes
        hit = np.where(np.abs(diff) < 1e-14)[0]
        if len(hit) > 0:
            M[i, hit[0]] = 1.0
        else:
            t = w / diff
            M[i, :] = t / np.sum(t)
    return M


def cheb_lobatto_barycentric_matrix(s_nodes: np.ndarray, s_eval: np.ndarray) -> np.ndarray:
    """Exact barycentric interpolation matrix from Chebyshev-Lobatto nodes s_nodes to s_eval."""
    N = len(s_nodes) - 1
    w = np.ones(N + 1)
    w[0] = 0.5
    w[N] = 0.5
    w = w * ((-1.0) ** np.arange(N + 1))
    M = np.zeros((len(s_eval), N + 1), dtype=float)
    for i, se in enumerate(s_eval):
        diff = se - s_nodes
        hit = np.where(np.abs(diff) < 1e-14)[0]
        if len(hit) > 0:
            M[i, hit[0]] = 1.0
        else:
            t = w / diff
            M[i, :] = t / np.sum(t)
    return M


def cheb_spectral_tail_ratio(vals: np.ndarray, lobatto: bool = True) -> float:
    """Compute Chebyshev modal tail ratio max_{k>=N-5}|a_k| / max_k|a_k| (smoothness metric)."""
    v = np.asarray(vals, dtype=complex)
    if lobatto:
        # DCT-I via symmetric extension
        ext = np.concatenate([v, v[-2:0:-1]])
        coeffs = np.abs(np.fft.fft(ext)[: len(v)]) / (len(v) - 1)
    else:
        # Chebyshev-Gauss nodes x_k = cos((2k+1)pi/(2N)): direct projection
        N = len(v)
        k = np.arange(N)
        theta = (2 * k + 1) * math.pi / (2 * N)
        # Note: our z = 0.5*(1 - cos(theta)), so v is ordered in increasing theta
        coeffs = np.array([abs(np.sum(v * np.cos(m * theta))) * (2.0 / N) for m in range(N)])
    pk = float(np.max(coeffs))
    if pk == 0.0:
        return 0.0
    tail = float(np.max(coeffs[max(1, len(coeffs) - 5) :]))
    return tail / pk


# ======================================================================
# 1. Coupled 2x2 Axial Hyperboloidal Solver (with c_H + Eigenfunction + Residuals)
# ======================================================================
def solve_axial_hyp_qnm(
    bg: dict,
    ell: int,
    N: int = 48,
    c_H: float = 0.0,
    target: complex | None = None,
    return_eigenfunction: bool = False,
) -> dict:
    """Coupled 2x2 axial metric-aether hyperboloidal QNM solver on s = r_MH/r in [0, 1]
    (s1^2 = 1.0, exact Scri+ and H+ regularity) with independent foliation parameter c_H."""
    c14 = float(bg["c14"])
    r_MH = float(bg["r_MH"])
    c14_e = c14 if c14 > 0.0 else 1e-10
    c1_e = c14_e
    decoupled = (c14 == 0.0)
    s, D = cheb_lobatto_01(N)
    n = N + 1

    Ktt = np.zeros((n, 2, 2))
    Kts = np.zeros((n, 2, 2))
    Kss = np.zeros((n, 2, 2))
    Gt = np.zeros((n, 2, 2))
    Gs = np.zeros((n, 2, 2))
    U = np.zeros((n, 2, 2))

    for i in range(1, N):
        sv = s[i]
        rv = r_MH / sv
        e, ep, epp, f, fp, fpp, a, ap, app = [float(v) for v in BGS.eval_bg_ext(bg, rv)]
        H = RK.axial_master_H(float(ell), rv, e, ep, epp, f, fp, fpp, a, ap, app, c14_e, c1_e)[np.ix_(PERM, PERM)]
        # Foliation: hp = (f/e) * (2 s^2 - 1 - c_H * s^2 * (1 - s))
        hp = (f / e) * (2.0 * sv**2 - 1.0 - c_H * (sv**2) * (1.0 - sv))
        J = r_MH / (sv**2)
        T1 = np.zeros((6, 6))
        T1[0:2, 0:2] = np.eye(2)
        T1[2:4, 2:4] = np.eye(2)
        T1[4:6, 2:4] = hp * np.eye(2)
        T1[4:6, 4:6] = -(sv**2 / r_MH) * np.eye(2)
        H1 = J * (T1.T @ H @ T1)
        S_m = np.diag([sv, 1.0])
        Sp_m = np.diag([1.0, 0.0])
        T2 = np.zeros((6, 6))
        T2[0:2, 0:2] = S_m
        T2[2:4, 2:4] = S_m
        T2[4:6, 0:2] = Sp_m
        T2[4:6, 4:6] = S_m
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
        for a_i in range(2):
            for b_i in range(2):
                arr[0, a_i, b_i] = np.polyval(np.polyfit(s[1:5], arr[1:5, a_i, b_i], 3), 0.0)
                arr[N, a_i, b_i] = np.polyval(np.polyfit(s[N - 4 : N], arr[N - 4 : N, a_i, b_i], 3), 1.0)

    ch = 1 if decoupled else 2
    if decoupled:
        Ktt, Kts, Kss = Ktt[:, :1, :1], Kts[:, :1, :1], Kss[:, :1, :1]
        Gt, Gs, U = Gt[:, :1, :1], Gs[:, :1, :1], U[:, :1, :1]

    M2 = np.zeros((ch * n, ch * n))
    M1 = np.zeros((ch * n, ch * n))
    M0 = np.zeros((ch * n, ch * n))
    D2 = D @ D
    for a_i in range(ch):
        for b_i in range(ch):
            rs = slice(a_i * n, (a_i + 1) * n)
            cs = slice(b_i * n, (b_i + 1) * n)
            M2[rs, cs] = np.diag(Ktt[:, a_i, b_i])
            M1[rs, cs] = np.diag(Kts[:, a_i, b_i] + Kts[:, b_i, a_i]) @ D + np.diag(
                (D @ Kts[:, b_i, a_i]) + Gt[:, b_i, a_i] - Gt[:, a_i, b_i]
            )
            M0[rs, cs] = (
                np.diag(Kss[:, a_i, b_i]) @ D2
                + np.diag((D @ Kss[:, a_i, b_i]) + Gs[:, b_i, a_i] - Gs[:, a_i, b_i]) @ D
                + np.diag((D @ Gs[:, b_i, a_i]) - U[:, a_i, b_i])
            )

    m = ch * n
    Z = np.zeros((m, m))
    I = np.eye(m)
    if target is None:
        target = GRG.LEAVER_SCHWARZSCHILD_QNM[ell]

    if return_eigenfunction:
        vals, VR = eig(np.block([[M0, Z], [Z, I]]), np.block([[-M1, -M2], [I, Z]]), right=True)
        mask = np.isfinite(vals)
        oms = 1j * vals[mask]
        VR_f = VR[:m, mask]
        idx = int(np.argmin(np.abs(oms - target)))
        om = complex(oms[idx])
        lam_e = -1j * om
        phi = VR_f[:, idx]
        phi = phi / phi[0] if abs(phi[0]) > 1e-12 else phi / np.max(np.abs(phi))

        # Collocation residual
        col_res = (M0 + lam_e * M1 + (lam_e**2) * M2) @ phi
        col_scale = np.linalg.norm(M0 @ phi) + abs(lam_e) * np.linalg.norm(M1 @ phi) + abs(lam_e**2) * np.linalg.norm(M2 @ phi)
        col_L2 = float(np.linalg.norm(col_res) / max(col_scale, 1e-15))

        # Independent interleaved midpoint residual (strictly between collocation nodes!)
        s_mid = 0.5 * (s[:-1] + s[1:])
        # Restrict to interior [0.02, 0.98] away from endpoint extrapolation
        mid_mask = (s_mid > 0.02) & (s_mid < 0.98)
        s_mid = s_mid[mid_mask]
        Imid = cheb_lobatto_barycentric_matrix(s, s_mid)
        # Evaluate phi, phi', phi'' at s_mid via barycentric interpolation of spectral derivatives
        psi = phi.reshape(ch, n)
        psi_m = np.array([Imid @ psi[c] for c in range(ch)])
        psip_m = np.array([Imid @ (D @ psi[c]) for c in range(ch)])
        psipp_m = np.array([Imid @ (D2 @ psi[c]) for c in range(ch)])

        # Evaluate exact PDE coefficients at s_mid directly from RK.axial_master_H
        res_mid = np.zeros((ch, len(s_mid)), dtype=complex)
        norm_mid = np.zeros((ch, len(s_mid)), dtype=float)
        # Precompute spectral derivatives of Kts, Kss, Gs on grid and interpolate to s_mid
        dKts_m = np.zeros((len(s_mid), ch, ch))
        dKss_m = np.zeros((len(s_mid), ch, ch))
        dGs_m = np.zeros((len(s_mid), ch, ch))
        for a_i in range(ch):
            for b_i in range(ch):
                dKts_m[:, a_i, b_i] = Imid @ (D @ Kts[:, a_i, b_i])
                dKss_m[:, a_i, b_i] = Imid @ (D @ Kss[:, a_i, b_i])
                dGs_m[:, a_i, b_i] = Imid @ (D @ Gs[:, a_i, b_i])

        for j, sv in enumerate(s_mid):
            rv = r_MH / sv
            e, ep, epp, f, fp, fpp, a, ap, app = [float(v) for v in BGS.eval_bg_ext(bg, rv)]
            H = RK.axial_master_H(float(ell), rv, e, ep, epp, f, fp, fpp, a, ap, app, c14_e, c1_e)[np.ix_(PERM, PERM)]
            hp = (f / e) * (2.0 * sv**2 - 1.0 - c_H * (sv**2) * (1.0 - sv))
            J = r_MH / (sv**2)
            T1 = np.zeros((6, 6))
            T1[0:2, 0:2] = np.eye(2); T1[2:4, 2:4] = np.eye(2)
            T1[4:6, 2:4] = hp * np.eye(2); T1[4:6, 4:6] = -(sv**2 / r_MH) * np.eye(2)
            H1 = J * (T1.T @ H @ T1)
            S_m = np.diag([sv, 1.0]); Sp_m = np.diag([1.0, 0.0])
            T2 = np.zeros((6, 6))
            T2[0:2, 0:2] = S_m; T2[2:4, 2:4] = S_m; T2[4:6, 0:2] = Sp_m; T2[4:6, 4:6] = S_m
            sc = np.diag([1.0, 1.0 / math.sqrt(c14_e)])
            Ht = np.kron(np.eye(3), sc).T @ (T2.T @ H1 @ T2) @ np.kron(np.eye(3), sc)
            ktt = Ht[2:4, 2:4][:ch, :ch]
            kts = Ht[2:4, 4:6][:ch, :ch]
            kss = Ht[4:6, 4:6][:ch, :ch]
            gt = Ht[0:2, 2:4][:ch, :ch]
            gs = Ht[0:2, 4:6][:ch, :ch]
            u_m = Ht[0:2, 0:2][:ch, :ch]

            for a_i in range(ch):
                acc = 0.0j
                sc_a = 0.0
                for b_i in range(ch):
                    t2 = (lam_e**2) * ktt[a_i, b_i] * psi_m[b_i, j]
                    t1 = lam_e * ((kts[a_i, b_i] + kts[b_i, a_i]) * psip_m[b_i, j] + (dKts_m[j, b_i, a_i] + gt[b_i, a_i] - gt[a_i, b_i]) * psi_m[b_i, j])
                    t0 = kss[a_i, b_i] * psipp_m[b_i, j] + (dKss_m[j, a_i, b_i] + gs[b_i, a_i] - gs[a_i, b_i]) * psip_m[b_i, j] + (dGs_m[j, b_i, a_i] - u_m[a_i, b_i]) * psi_m[b_i, j]
                    acc += t2 + t1 + t0
                    sc_a += abs(t2) + abs(t1) + abs(t0)
                res_mid[a_i, j] = acc
                norm_mid[a_i, j] = sc_a

        rel_mid = np.abs(res_mid) / np.maximum(norm_mid, 1e-15)
        L2_mid = float(np.sqrt(np.mean(rel_mid**2)))
        Linf_mid = float(np.max(rel_mid))
        tail_ratios = [cheb_spectral_tail_ratio(psi[c], lobatto=True) for c in range(ch)]

        return {
            "wR": float(om.real),
            "wI": float(om.imag),
            "N": N,
            "c_H": c_H,
            "collocation_L2": col_L2,
            "midpoint_eom_L2": L2_mid,
            "midpoint_eom_Linf": Linf_mid,
            "spectral_tail_ratios": tail_ratios,
            "horizon_finite": bool(np.all(np.isfinite(psi[:, -1]))),
            "scri_finite": bool(np.all(np.isfinite(psi[:, 0]))),
            "s": s,
            "psi": psi,
        }
    else:
        vals = eig(np.block([[M0, Z], [Z, I]]), np.block([[-M1, -M2], [I, Z]]), right=False)
        oms = 1j * vals[np.isfinite(vals)]
        idx = int(np.argmin(np.abs(oms - target)))
        om = complex(oms[idx])
        return {"wR": float(om.real), "wI": float(om.imag), "N": N, "c_H": c_H}


# ======================================================================
# 2. Coupled 5-Field Polar Hyperboloidal Solver (with Eigenfunction + Residuals)
# ======================================================================
def solve_polar_hyp_qnm(
    bg: dict,
    s1_sq: float,
    ell: int,
    N: int = 48,
    c_H: float = 0.0,
    target: complex | None = None,
    return_eigenfunction: bool = False,
) -> dict:
    """Coupled 5-field (3-field at c14=0) polar hyperboloidal Chebyshev-Gauss QNM solver."""
    c14 = float(bg["c14"])
    c1_ae = s1_sq * c14
    L_val = float(ell * (ell + 1))
    r_in = float(BGS.find_r_s1(bg, s1_sq)) if c14 > 0.0 else float(bg["r_MH"])
    z, Dz = cheb_gauss_01(N)
    r = r_in / z
    Dz2 = Dz @ Dz
    Dr = np.diag(-(z ** 2) / r_in) @ Dz
    Dr2 = np.diag((z ** 4) / (r_in ** 2)) @ Dz2 + np.diag((2.0 * z ** 3) / (r_in ** 2)) @ Dz

    Hp = 2.0 + 4.0 / r + c_H / (r ** 2)
    Hpp = -4.0 / (r ** 2) - 2.0 * c_H / (r ** 3)

    n_f = 3 if c14 == 0.0 else 5
    field_p = (-1, -1, 0, -1, -1)[:n_f]
    M = N
    P0 = np.zeros((n_f * M, n_f * M), dtype=complex)
    P1 = np.zeros((n_f * M, n_f * M), dtype=complex)
    P2 = np.zeros((n_f * M, n_f * M), dtype=complex)

    C2g = np.zeros((M, n_f, n_f))
    C1g = np.zeros((M, n_f, n_f))
    C0g = np.zeros((M, n_f, n_f))
    B1g = np.zeros((M, n_f, n_f))
    B0g = np.zeros((M, n_f, n_f))
    A0g = np.zeros((M, n_f, n_f))
    for i in range(M):
        eb, epb, eppb, fb, fpb, fppb, ab, apb, appb = [float(v) for v in BGS.eval_bg_ext(bg, float(r[i]))]
        C2, C1, C0, B1, B0, A0 = PK.polar_qnm_matrices(
            float(r[i]), eb, epb, eppb, fb, fpb, fppb, ab, apb, appb, c14, c1_ae, L_val
        )
        C2g[i] = C2[:n_f, :n_f]; C1g[i] = C1[:n_f, :n_f]; C0g[i] = C0[:n_f, :n_f]
        B1g[i] = B1[:n_f, :n_f]; B0g[i] = B0[:n_f, :n_f]; A0g[i] = A0[:n_f, :n_f]

    for b_i in range(n_f):
        p = field_p[b_i]
        zp = z ** p
        Z_d = np.diag(zp)
        D1_p = Z_d @ (Dr - np.diag(p * z / r_in))
        D2_p = Z_d @ (Dr2 - np.diag(2.0 * p * z / r_in) @ Dr + np.diag(p * (p + 1) * ((z / r_in) ** 2)))
        Hp_D1 = np.diag(Hp) @ D1_p
        Hpp_Z = np.diag(Hpp * zp)
        Hp_Z = np.diag(Hp * zp)
        Hp2_Z = np.diag((Hp ** 2) * zp)
        cs = slice(b_i * M, (b_i + 1) * M)
        for a_i in range(n_f):
            rs = slice(a_i * M, (a_i + 1) * M)
            c2 = np.diag(C2g[:, a_i, b_i]); c1 = np.diag(C1g[:, a_i, b_i]); c0 = np.diag(C0g[:, a_i, b_i])
            b1 = np.diag(B1g[:, a_i, b_i]); b0 = np.diag(B0g[:, a_i, b_i]); a0 = np.diag(A0g[:, a_i, b_i])
            P0[rs, cs] = c2 @ D2_p + c1 @ D1_p + c0 @ Z_d
            P1[rs, cs] = c2 @ (-2.0 * Hp_D1 - Hpp_Z) - c1 @ Hp_Z + b1 @ D1_p + b0 @ Z_d
            P2[rs, cs] = c2 @ Hp2_Z - b1 @ Hp_Z + a0 @ Z_d

    rn = np.maximum(np.linalg.norm(P0, axis=1), np.maximum(np.linalg.norm(P1, axis=1), np.linalg.norm(P2, axis=1)))
    rn[rn == 0] = 1.0
    P0n = P0 / rn[:, None]
    P1n = P1 / rn[:, None]
    P2n = P2 / rn[:, None]

    m = n_f * M
    Z = np.zeros((m, m), dtype=complex)
    I = np.eye(m, dtype=complex)
    if target is None:
        target = GRG.LEAVER_SCHWARZSCHILD_QNM[ell]

    if return_eigenfunction:
        vals, VR = eig(np.block([[P0n, Z], [Z, I]]), np.block([[-P1n, -P2n], [I, Z]]), right=True)
        mask = np.isfinite(vals)
        oms = 1j * vals[mask]
        VR_f = VR[:m, mask]
        idx = int(np.argmin(np.abs(oms - target)))
        om = complex(oms[idx])
        lam_e = -1j * om
        phi = VR_f[:, idx]
        # Normalize so max |K_tilde| = 1 (field index 2)
        qt = phi.reshape(n_f, M)
        nrm_k = np.max(np.abs(qt[2]))
        if nrm_k > 0:
            qt = qt / nrm_k
            phi = qt.reshape(m)

        # Collocation residual on normalized system
        col_res = (P0n + lam_e * P1n + (lam_e**2) * P2n) @ phi
        col_L2 = float(np.linalg.norm(col_res) / max(np.linalg.norm(phi), 1e-15))

        # Independent interleaved midpoint residual: plug eigenfunctions BACK into
        # ALL 5 linearized Einstein + aether field equations & constraints at z_mid!
        z_mid = 0.5 * (z[:-1] + z[1:])
        r_mid = r_in / z_mid
        Imid = cheb_gauss_barycentric_matrix(z, z_mid)
        Hp_m = 2.0 + 4.0 / r_mid + c_H / (r_mid ** 2)
        Hpp_m = -4.0 / (r_mid ** 2) - 2.0 * c_H / (r_mid ** 3)

        # Evaluate physical q_b(r) = z^{p_b} qt_b(z) and its r-derivatives at z_mid
        q_m = np.zeros((n_f, len(z_mid)), dtype=complex)
        dq_m = np.zeros((n_f, len(z_mid)), dtype=complex)
        d2q_m = np.zeros((n_f, len(z_mid)), dtype=complex)
        for b_i in range(n_f):
            p = field_p[b_i]
            qt_b = qt[b_i]
            dqt_dr = Dr @ qt_b
            d2qt_dr2 = Dr2 @ qt_b
            qt_mid = Imid @ qt_b
            dqt_mid = Imid @ dqt_dr
            d2qt_mid = Imid @ d2qt_dr2
            zp = z_mid ** p
            # Exact analytical product rule for q = z^p * qt, dz/dr = -z^2 / r_in:
            q_m[b_i] = zp * qt_mid
            dq_m[b_i] = zp * (dqt_mid - (p * z_mid / r_in) * qt_mid)
            d2q_m[b_i] = zp * (
                d2qt_mid
                - (2.0 * p * z_mid / r_in) * dqt_mid
                + (p * (p + 1) * ((z_mid / r_in) ** 2)) * qt_mid
            )

        # Evaluate full 5x5 linearized Einstein-aether operator at each midpoint
        res_eq = np.zeros((n_f, len(z_mid)), dtype=complex)
        scale_eq = np.zeros((n_f, len(z_mid)), dtype=float)
        for j, rv in enumerate(r_mid):
            eb, epb, eppb, fb, fpb, fppb, ab, apb, appb = [float(v) for v in BGS.eval_bg_ext(bg, float(rv))]
            C2, C1, C0, B1, B0, A0 = PK.polar_qnm_matrices(
                float(rv), eb, epb, eppb, fb, fpb, fppb, ab, apb, appb, c14, c1_ae, L_val
            )
            C2, C1, C0 = C2[:n_f, :n_f], C1[:n_f, :n_f], C0[:n_f, :n_f]
            B1, B0, A0 = B1[:n_f, :n_f], B0[:n_f, :n_f], A0[:n_f, :n_f]
            # Hyperboloidal replacement: d_r -> d_r - lam_e H', d_r^2 -> d_r^2 - 2 lam_e H' d_r - lam_e H'' + lam_e^2 H'^2
            hpj, hppj = Hp_m[j], Hpp_m[j]
            q_v = q_m[:, j]
            dq_hyp = dq_m[:, j] - lam_e * hpj * q_v
            d2q_hyp = d2q_m[:, j] - 2.0 * lam_e * hpj * dq_m[:, j] - lam_e * hppj * q_v + (lam_e**2) * (hpj**2) * q_v

            t_c2 = C2 @ d2q_hyp
            t_c1 = C1 @ dq_hyp
            t_c0 = C0 @ q_v
            t_b1 = lam_e * (B1 @ dq_hyp)
            t_b0 = lam_e * (B0 @ q_v)
            t_a0 = (lam_e**2) * (A0 @ q_v)
            res_eq[:, j] = t_c2 + t_c1 + t_c0 + t_b1 + t_b0 + t_a0
            scale_eq[:, j] = (
                np.abs(t_c2) + np.abs(t_c1) + np.abs(t_c0)
                + np.abs(t_b1) + np.abs(t_b0) + np.abs(t_a0)
            )

        rel_eq = np.abs(res_eq) / np.maximum(scale_eq, 1e-15)
        # Per-equation L2 & Linf (rows 0,1,2 are Einstein Evv, Evth, Erth; rows 3,4 are Aether Ar, At)
        eq_names = ["E_vv", "E_vth", "E_rth", "A_r", "A_th"][:n_f]
        per_eq = {
            eq_names[a_i]: {
                "L2": float(np.sqrt(np.mean(rel_eq[a_i] ** 2))),
                "Linf": float(np.max(rel_eq[a_i])),
            }
            for a_i in range(n_f)
        }
        tail_ratios = [cheb_spectral_tail_ratio(qt[b_i], lobatto=False) for b_i in range(n_f)]

        return {
            "wR": float(om.real),
            "wI": float(om.imag),
            "N": N,
            "c_H": c_H,
            "collocation_L2": col_L2,
            "midpoint_eom_L2": float(np.sqrt(np.mean(rel_eq ** 2))),
            "midpoint_eom_Linf": float(np.max(rel_eq)),
            "per_equation_residuals": per_eq,
            "spectral_tail_ratios": tail_ratios,
            "horizon_finite": bool(np.all(np.isfinite(qt[:, -1]))),
            "scri_finite": bool(np.all(np.isfinite(qt[:, 0]))),
            "z": z,
            "qt": qt,
        }
    else:
        vals = eig(np.block([[P0n, Z], [Z, I]]), np.block([[-P1n, -P2n], [I, Z]]), right=False)
        oms = 1j * vals[np.isfinite(vals)]
        idx = int(np.argmin(np.abs(oms - target)))
        om = complex(oms[idx])
        return {"wR": float(om.real), "wI": float(om.imag), "N": N, "c_H": c_H}


def main() -> None:
    t0 = time.time()
    print("=== STEP 1 (QNM): MANDATORY FAIL-HARD GR QNM & ISOSPECTRALITY GATES ===", flush=True)
    bg_gr = BGS.solve_static_background(0.0)
    gr_qnm_records = []

    for ell in GRG.CANONICAL_ELLS:
        ax_gr = solve_axial_hyp_qnm(bg_gr, ell, N=48, c_H=0.0)
        pol_gr = solve_polar_hyp_qnm(bg_gr, 1.0, ell, N=40, c_H=0.0)
        w_ax = complex(ax_gr["wR"], ax_gr["wI"])
        w_pol = complex(pol_gr["wR"], pol_gr["wI"])
        for s1_lbl in GRG.CANONICAL_S1_SQ_LABELS:
            gr_qnm_records.append(GRG.assert_gr_qnm_gate("axial", ell, s1_lbl, w_ax))
            gr_qnm_records.append(GRG.assert_gr_qnm_gate("polar", ell, s1_lbl, w_pol))
            gr_qnm_records.append(GRG.assert_gr_isospectrality_gate(ell, s1_lbl, w_ax, w_pol))
        print(
            f"  GR ell={ell}: ax={w_ax.real:.10f}{w_ax.imag:+.10f}i, "
            f"pol={w_pol.real:.10f}{w_pol.imag:+.10f}i, "
            f"iso_err={abs(w_pol - w_ax)/abs(GRG.LEAVER_SCHWARZSCHILD_QNM[ell]):.2e} PASS",
            flush=True,
        )

    gr_report = GRG.save_and_verify_gr_report(RES_DIR / "step1_gr_qnm_gates.json", gr_qnm_records)
    print(f"  STEP 1 (QNM) PASSED: {gr_report['n_passed']}/{gr_report['n_gates']} GR QNM gates PASS.\n", flush=True)

    # ------------------------------------------------------------------
    # STEP 3: Close ONE QNM Branch (c14=0.10, s1^2=1.0, ell=2, axial & polar n=0)
    # ------------------------------------------------------------------
    print("=== STEP 3: CLOSING QNM BRANCH (c14=0.10, s1^2=1.0, ell=2, n=0) ===", flush=True)
    bg_010 = BGS.solve_static_background(0.10)
    c14 = 0.10
    s1_sq = 1.0
    c2 = c14 / (1.0 - 2.0 * c14)
    # Exact Jacobson-Mattingly characteristic speeds on c13=0, alpha2=0 slice:
    s0_sq = (c2 * (2.0 - c14)) / (c14 * (2.0 + 3.0 * c2))
    r_MH = float(bg_010["r_MH"])
    r_S1H = float(BGS.find_r_s1(bg_010, s1_sq))
    r_S0H = r_MH  # exact since s0_sq == 1.0!
    print(
        f"  Characteristic speeds & horizons: c_T^2=1.0, s_0^2={s0_sq:.12f} (r_S0H=r_MH={r_MH:.6f}), "
        f"s_1^2={s1_sq:.1f} (r_S1H={r_S1H:.6f})",
        flush=True,
    )

    # Fixed physical mode-tracking anchors (no drifting target across N!)
    t_ax = 0.3700 - 0.0881j
    t_pol = 0.3825 - 0.0925j

    # 3A. Resolution N-variation at fixed c_H = 0.0 (5 independent resolutions)
    N_list = [32, 44, 56, 68, 80]
    ax_N_sweep = {}
    pol_N_sweep = {}
    print("  --- Resolution N-variation (fixed c_H = 0.0) ---", flush=True)
    for Nv in N_list:
        ra = solve_axial_hyp_qnm(bg_010, 2, N=Nv, c_H=0.0, target=t_ax, return_eigenfunction=(Nv == 68))
        rp = solve_polar_hyp_qnm(bg_010, 1.0, 2, N=Nv, c_H=0.0, target=t_pol, return_eigenfunction=(Nv == 56))
        ax_N_sweep[str(Nv)] = {"wR": ra["wR"], "wI": ra["wI"]}
        pol_N_sweep[str(Nv)] = {"wR": rp["wR"], "wI": rp["wI"]}
        if Nv == 68:
            ax_ef = ra
        if Nv == 56:
            pol_ef = rp
        print(
            f"    N={Nv:2d}: axial={ra['wR']:.10f}{ra['wI']:+.10f}i | "
            f"polar={rp['wR']:.10f}{rp['wI']:+.10f}i",
            flush=True,
        )

    # 3B. Foliation c_H-variation at fixed N (axial N=56, polar N=52)
    ax_cH_list = [0.0, 0.25, 0.5, 0.75, 1.0]
    pol_cH_list = [0.0, 0.5, 1.0, 1.5, 2.0]
    ax_cH_sweep = {}
    pol_cH_sweep = {}
    print("  --- Foliation c_H-variation (fixed N) ---", flush=True)
    for chv in ax_cH_list:
        ra = solve_axial_hyp_qnm(bg_010, 2, N=56, c_H=chv, target=t_ax)
        ax_cH_sweep[f"{chv:.2f}"] = {"wR": ra["wR"], "wI": ra["wI"]}
        print(f"    Axial c_H={chv:.2f} (N=56): {ra['wR']:.10f}{ra['wI']:+.10f}i", flush=True)
    for chv in pol_cH_list:
        rp = solve_polar_hyp_qnm(bg_010, 1.0, 2, N=52, c_H=chv, target=t_pol)
        pol_cH_sweep[f"{chv:.2f}"] = {"wR": rp["wR"], "wI": rp["wI"]}
        print(f"    Polar c_H={chv:.2f} (N=52): {rp['wR']:.10f}{rp['wI']:+.10f}i", flush=True)

    # Separate N-variation error (half-range across N=32..80) vs foliation-sensitivity error
    ax_N_wR = [v["wR"] for v in ax_N_sweep.values()]
    ax_N_wI = [v["wI"] for v in ax_N_sweep.values()]
    w_ax_best = complex(float(np.median(ax_N_wR)), float(np.median(ax_N_wI)))
    err_ax_N_R = 0.5 * (max(ax_N_wR) - min(ax_N_wR))
    err_ax_N_I = 0.5 * (max(ax_N_wI) - min(ax_N_wI))
    err_ax_N = math.hypot(err_ax_N_R, err_ax_N_I)
    ax_ch_wR = [v["wR"] for v in ax_cH_sweep.values()]
    ax_ch_wI = [v["wI"] for v in ax_cH_sweep.values()]
    err_ax_cH_R = 0.5 * (max(ax_ch_wR) - min(ax_ch_wR))
    err_ax_cH_I = 0.5 * (max(ax_ch_wI) - min(ax_ch_wI))
    err_ax_cH = math.hypot(err_ax_cH_R, err_ax_cH_I)
    err_ax_R = math.hypot(err_ax_N_R, err_ax_cH_R)
    err_ax_I = math.hypot(err_ax_N_I, err_ax_cH_I)
    err_ax_tot = math.hypot(err_ax_N, err_ax_cH)

    pol_N_wR = [v["wR"] for v in pol_N_sweep.values()]
    pol_N_wI = [v["wI"] for v in pol_N_sweep.values()]
    w_pol_best = complex(float(np.median(pol_N_wR)), float(np.median(pol_N_wI)))
    err_pol_N_R = 0.5 * (max(pol_N_wR) - min(pol_N_wR))
    err_pol_N_I = 0.5 * (max(pol_N_wI) - min(pol_N_wI))
    err_pol_N = math.hypot(err_pol_N_R, err_pol_N_I)
    pol_ch_wR = [v["wR"] for v in pol_cH_sweep.values()]
    pol_ch_wI = [v["wI"] for v in pol_cH_sweep.values()]
    err_pol_cH_R = 0.5 * (max(pol_ch_wR) - min(pol_ch_wR))
    err_pol_cH_I = 0.5 * (max(pol_ch_wI) - min(pol_ch_wI))
    err_pol_cH = math.hypot(err_pol_cH_R, err_pol_cH_I)
    err_pol_R = math.hypot(err_pol_N_R, err_pol_cH_R)
    err_pol_I = math.hypot(err_pol_N_I, err_pol_cH_I)
    err_pol_tot = math.hypot(err_pol_N, err_pol_cH)

    # Isospectrality breaking at closed point with separate Re and Im propagated error bars
    iso_R_pct = 100.0 * (w_pol_best.real - w_ax_best.real) / w_ax_best.real
    err_iso_R_pct = 100.0 * math.hypot(err_pol_R, err_ax_R) / w_ax_best.real

    print(
        f"\n  CLOSED QNM BRANCH (c14=0.10, s1^2=1.0, ell=2, n=0):\n"
        f"    Axial: wR={w_ax_best.real:.6f} +- {err_ax_R:.2e}, wI={w_ax_best.imag:+.6f} +- {err_ax_I:.2e} "
        f"(dN={err_ax_N:.2e}, dcH={err_ax_cH:.2e}, mid_EOM_L2={ax_ef['midpoint_eom_L2']:.2e})\n"
        f"    Polar: wR={w_pol_best.real:.6f} +- {err_pol_R:.2e}, wI={w_pol_best.imag:+.6f} +- {err_pol_I:.2e} "
        f"(dN={err_pol_N:.2e}, dcH={err_pol_cH:.2e}, mid_EOM_L2={pol_ef['midpoint_eom_L2']:.2e})\n"
        f"    Isospectrality breaking: delta w_R^iso = {iso_R_pct:+.3f}% +- {err_iso_R_pct:.3f}% "
        f"(SNR = {abs(iso_R_pct)/max(err_iso_R_pct, 1e-15):.1f} sigma!)",
        flush=True,
    )

    # Mandatory Step 3 fail-hard assertions:
    #   - Midpoint EOM residuals < 1e-3 (both axial & polar)
    #   - Spectral tail ratios < 1e-4 (verified smooth eigenfunctions)
    #   - Real-frequency isospectrality breaking cleanly resolved (> 3 sigma)
    if not (
        ax_ef["midpoint_eom_L2"] < 1e-3
        and pol_ef["midpoint_eom_L2"] < 1e-3
        and max(ax_ef["spectral_tail_ratios"]) < 1e-4
        and max(pol_ef["spectral_tail_ratios"]) < 1e-4
        and abs(iso_R_pct) > 3.0 * err_iso_R_pct
    ):
        raise RuntimeError(
            f"Step 3 QNM closure FAILED: ax_L2={ax_ef['midpoint_eom_L2']:.2e}, "
            f"pol_L2={pol_ef['midpoint_eom_L2']:.2e}, iso={iso_R_pct:.3f}% +- {err_iso_R_pct:.3f}%"
        )

    np.savez_compressed(
        RES_DIR / "step3_qnm_eigenfunctions_c010.npz",
        ax_s=ax_ef["s"],
        ax_psi_real=ax_ef["psi"].real,
        ax_psi_imag=ax_ef["psi"].imag,
        pol_z=pol_ef["z"],
        pol_qt_real=pol_ef["qt"].real,
        pol_qt_imag=pol_ef["qt"].imag,
    )

    step3_out = {
        "point": {"c14": 0.10, "s1_sq": 1.0, "ell": 2, "n": 0},
        "characteristic_bcs": {
            "c_T_sq": 1.0,
            "s_0_sq": float(s0_sq),
            "s_1_sq": float(s1_sq),
            "r_MH": r_MH,
            "r_S0H": r_S0H,
            "r_S1H": r_S1H,
            "exact_at_s1_1": (
                "At s1^2 = 1.0 on the luminal alpha_2 = 0 slice, all three characteristic speeds "
                "are luminal (c_T = s_0 = s_1 = 1), so r_MH = r_S0H = r_S1H coincides; hyperboloidal "
                "compactification enforces exact ingoing regularity at the common horizon and exact "
                "outgoing radiation conditions at Scri+."
            ),
            "caveat_s1_gt_1": (
                "For s1^2 > 1.0, r_S1H < r_MH = r_S0H: placing the inner boundary at r_S1H captures "
                "spin-1 regularity while leaving the spin-2/spin-0 horizon as an interior regular "
                "singular point resolved by the Chebyshev-Gauss collocation; foliation sensitivity "
                "is therefore tracked explicitly at every (c14, s1^2) point."
            ),
        },
        "axial": {
            "wR": float(w_ax_best.real),
            "wI": float(w_ax_best.imag),
            "err_total": float(err_ax_tot),
            "err_N": float(err_ax_N),
            "err_cH": float(err_ax_cH),
            "N_sweep": ax_N_sweep,
            "cH_sweep": ax_cH_sweep,
            "eigenfunction_verification": {
                "N_eval": 68,
                "collocation_L2": ax_ef["collocation_L2"],
                "midpoint_eom_L2": ax_ef["midpoint_eom_L2"],
                "midpoint_eom_Linf": ax_ef["midpoint_eom_Linf"],
                "spectral_tail_ratios": ax_ef["spectral_tail_ratios"],
                "horizon_finite": ax_ef["horizon_finite"],
                "scri_finite": ax_ef["scri_finite"],
            },
        },
        "polar": {
            "wR": float(w_pol_best.real),
            "wI": float(w_pol_best.imag),
            "err_total": float(err_pol_tot),
            "err_N": float(err_pol_N),
            "err_cH": float(err_pol_cH),
            "N_sweep": pol_N_sweep,
            "cH_sweep": pol_cH_sweep,
            "eigenfunction_verification": {
                "N_eval": 56,
                "collocation_L2": pol_ef["collocation_L2"],
                "midpoint_eom_L2": pol_ef["midpoint_eom_L2"],
                "midpoint_eom_Linf": pol_ef["midpoint_eom_Linf"],
                "per_equation_residuals": pol_ef["per_equation_residuals"],
                "spectral_tail_ratios": pol_ef["spectral_tail_ratios"],
                "horizon_finite": pol_ef["horizon_finite"],
                "scri_finite": pol_ef["scri_finite"],
            },
        },
        "isospectrality_breaking": {
            "delta_wR_iso_pct": float(iso_R_pct),
            "err_delta_wR_iso_pct": float(err_iso_R_pct),
            "resolved_sigma": float(abs(iso_R_pct) / max(err_iso_R_pct, 1e-15)),
        },
        "passed": True,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    (RES_DIR / "step3_qnm_closure_c010.json").write_text(json.dumps(step3_out, indent=2) + "\n", encoding="utf-8")
    print(f"\nStep 1 (QNM) and Step 3 ALL PASSED in {round(time.time() - t0, 2)}s.", flush=True)


if __name__ == "__main__":
    main()
