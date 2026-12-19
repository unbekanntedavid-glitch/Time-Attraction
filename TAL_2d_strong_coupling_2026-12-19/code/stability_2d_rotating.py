#!/usr/bin/env python3
"""stability_2d_rotating.py — 2D axisymmetric (m = 0) and non-axisymmetric (m = 1 dipolar)
dynamical stability solver on self-consistent 2D rotating TAL-Einstein-aether neutron stars.

Computes:
  1. Axisymmetric m = 0 turning-point stability (dM / drho_c)_J > 0 along constant-J sequences.
  2. Axisymmetric m = 0 even-parity scalar-aether spectrum (omega^2 > 0).
  3. Axisymmetric m = 0 odd-parity (ell = 1, m = 0; psi = 0) coupled scalar-aether spectrum
     with exact l = 1 center-regularity prolongation and M^{-1/2} diagonal preconditioning.
  4. Non-axisymmetric m = 1 dipolar (ell = 1, m = 1; psi = pi/2) rotating quadratic eigenvalue
     problem (K - omega G - omega^2 M) z = 0 using M^{-1/2}-preconditioned Schur-complement
     shift-invert Arnoldi, yielding exact complex eigenfrequencies Re(omega) and Im(omega).

Units: geometric (G = c = 1), lengths/times in km; frequencies/growth rates converted to s^-1
with c = 299792.458 km/s.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import math
import os
import sys
import time
import numpy as np
import scipy.linalg as sla
import scipy.sparse as sps
import scipy.sparse.linalg as spl
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import eos_nuclear as EN
import rotstar_2d as R2D
import rotstar_2d_coupled as RC
import tal_2d_strong_kernels as K
import tal_aether_2d_solve as T2D

C_KM_S = R2D.C_KM_S
XTAL_DEFAULT = T2D.XTAL_DEFAULT
B1_BASE = T2D.SETS["b1"]
# Unstable ell = 1 benchmark set from 1D independent stability audit (c1=1e-5, c14=1e-8, c2=2e-7)
U1_BENCH = (1e-5, 2e-7, -1e-5, -9.99e-6)


def _assemble_mass_diag(n_fields, elems, map_elems, N_th, w_th, eval_mass_elem, n_glob_r):
    """Assemble symmetric pointwise mass matrix M (factor 2.0 for theta in [0, pi] = 2 * [0, pi/2])."""
    n_dof = n_fields * n_glob_r * N_th
    rows, cols, vals = [], [], []
    for e_idx, (idx_r, xe, we, De) in enumerate(elems):
        xi_e = np.exp(xe)
        _, r_xi, _, _, _ = map_elems[e_idx]
        jac = 2.0 * we[:, None] * (xi_e[:, None] * r_xi) * w_th[None, :]
        m_tri = eval_mass_elem(e_idx, xi_e)
        nr = len(idx_r)
        k_idx = 0
        for fi in range(n_fields):
            for fj in range(fi, n_fields):
                m_ij = np.broadcast_to(np.asarray(m_tri[k_idx], dtype=float), (nr, N_th))
                k_idx += 1
                if np.all(m_ij == 0.0):
                    continue
                w_ij = jac * m_ij
                gi = (fi * n_glob_r + idx_r[:, None]) * N_th + np.arange(N_th)[None, :]
                gj = (fj * n_glob_r + idx_r[:, None]) * N_th + np.arange(N_th)[None, :]
                rows.append(gi.ravel())
                cols.append(gj.ravel())
                vals.append(w_ij.ravel())
                if fi != fj:
                    rows.append(gj.ravel())
                    cols.append(gi.ravel())
                    vals.append(w_ij.ravel())
    if not rows:
        return sps.csc_matrix((n_dof, n_dof))
    M = sps.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_dof, n_dof)).tocsc()
    return 0.5 * (M + M.T)


def _build_prolongation_p0(n_r, N_th, th):
    """Exact l = 1 center-regularity prolongation for psi = 0 (V1 = c0 cos th, V2 = -c0 sin th at r = r0)
    and homogeneous Dirichlet BC at r = rmax.
    """
    n0 = 2 * n_r * N_th
    rows, cols, vals = [], [], []
    for j in range(N_th):
        rows.append(j); cols.append(0); vals.append(math.cos(th[j]))
        rows.append(n_r * N_th + j); cols.append(0); vals.append(-math.sin(th[j]))
    cid = 1
    for f in range(2):
        for ir in range(1, n_r - 1):
            for j in range(N_th):
                rows.append((f * n_r + ir) * N_th + j); cols.append(cid); vals.append(1.0)
                cid += 1
    return sps.csc_matrix((vals, (rows, cols)), shape=(n0, cid))


def _build_prolongation_p9(n_r, N_th, th, include_scalar=True):
    """Exact l = 1 center-regularity prolongation for psi = pi/2 (W1 = c0 sin th, W2 = c0 cos th,
    W3 = -c0, P1 = 0 at r = r0) and homogeneous Dirichlet BC at r = rmax.
    """
    n9 = 4 * n_r * N_th
    rows, cols, vals = [], [], []
    for j in range(N_th):
        rows.append(j); cols.append(0); vals.append(math.sin(th[j]))
        rows.append(n_r * N_th + j); cols.append(0); vals.append(math.cos(th[j]))
        rows.append(2 * n_r * N_th + j); cols.append(0); vals.append(-1.0)
    cid = 1
    n_f = 4 if include_scalar else 3
    for f in range(n_f):
        for ir in range(1, n_r - 1):
            for j in range(N_th):
                rows.append((f * n_r + ir) * N_th + j); cols.append(cid); vals.append(1.0)
                cid += 1
    return sps.csc_matrix((vals, (rows, cols)), shape=(n9, cid))


def _solve_qep_schur_precond(Kt, Gt, sigma, k=6):
    """Solve preconditioned QEP (Kt - omega Gt - omega^2 I) y = 0 near complex shift sigma."""
    n = Kt.shape[0]
    I_sp = sps.eye(n, format="csc")
    P_sig = (Kt - sigma * Gt - (sigma ** 2) * I_sp).tocsc()
    lu = spl.splu(P_sig)

    def matvec(vec):
        u = vec[:n]
        v = vec[n:]
        rhs = v + Gt @ u + sigma * u
        x = lu.solve(rhs)
        y = u + sigma * x
        return np.concatenate([x, y])

    dtype = np.complex128 if np.iscomplexobj(sigma) else np.float64
    op = spl.LinearOperator((2 * n, 2 * n), matvec=matvec, dtype=dtype)
    evals_mu, _ = spl.eigs(op, k=k, ncv=max(20, 4*k+5), which="LM", tol=1e-8, maxiter=300)
    return sigma + 1.0 / evals_mu


def compute_turning_point_m0(eos, sol, include_aether_U=True):
    """Compute axisymmetric m = 0 turning-point derivative (dM / drho_c)_J at constant J."""
    grid = sol["grid"]
    Hc0 = float(sol["Hc"])
    rr0 = float(sol["r_ratio"])
    J0 = float(sol["J"])
    xs = float(sol.get("x_scale", 0.0))
    dH = 0.004

    def solve_const_J(Hc_val):
        if J0 < 1e-12:
            if xs > 0.0:
                return RC.solve_rotstar_coupled(eos, Hc_val, r_ratio=1.0, x_scale=xs, grid=grid, tol=1e-9, init=sol, include_aether_U=False)
            return R2D.solve_rotstar(eos, Hc_val, r_ratio=1.0, grid=grid, tol=1e-9, init=sol)
        def fJ(rr):
            if xs > 0.0:
                s_try = RC.solve_rotstar_coupled(eos, Hc_val, r_ratio=rr, x_scale=xs, grid=grid, tol=1e-8, init=sol, include_aether_U=include_aether_U)
            else:
                s_try = R2D.solve_rotstar(eos, Hc_val, r_ratio=rr, grid=grid, tol=1e-8, init=sol)
            return s_try["J"] - J0
        lo = max(0.55, rr0 - 0.03)
        hi = min(0.99999, rr0 + 0.03)
        if fJ(lo) * fJ(hi) > 0:
            lo = max(0.52, rr0 - 0.08)
            hi = min(0.99999, rr0 + 0.08)
        rr_sol = brentq(fJ, lo, hi, xtol=1e-6, rtol=1e-6)
        if xs > 0.0:
            return RC.solve_rotstar_coupled(eos, Hc_val, r_ratio=rr_sol, x_scale=xs, grid=grid, tol=1e-9, init=sol, include_aether_U=include_aether_U)
        return R2D.solve_rotstar(eos, Hc_val, r_ratio=rr_sol, grid=grid, tol=1e-9, init=sol)

    s_minus = solve_const_J(Hc0 - dH)
    s_plus = solve_const_J(Hc0 + dH)
    rho_c0 = float(sol["rho0"][0, 0])
    rho_cm = float(s_minus["rho0"][0, 0])
    rho_cp = float(s_plus["rho0"][0, 0])
    dM_drhoc = (s_plus["M"] - s_minus["M"]) / (rho_cp - rho_cm)
    dimless_margin = (rho_c0 / sol["M"]) * dM_drhoc
    return dict(
        rho_c_km2=rho_c0,
        dM_drhoc_J=float(dM_drhoc),
        dlnM_dlnrhoc_J=float(dimless_margin),
        m0_turning_point_stable=bool(dM_drhoc > 0.0),
    )


def solve_2d_stability_spectrum(
    sol, x_scale=1.0, setn="b1", mode="tal", par=0.0,
    n_el_in=12, n_el_out=8, p_r=5, N_th=6,
    r0_fac=2e-3, rmax_fac=1000.0, surface_fitted=False, verbose=False
):
    """Solve exact 2D m = 0 (even & odd parity) and m = 1 dipolar rotating stability spectra."""
    t0 = time.time()
    cs_base = T2D.SETS[setn] if isinstance(setn, str) else tuple(setn)
    c1, c2, c3, c4 = [float(x_scale) * float(v) for v in cs_base]
    cp = T2D.admix_couplings(mode, par, float(x_scale) * XTAL_DEFAULT)
    xv, c0v, frv, kSv = cp["x"], cp["c0"], cp["fr"], cp["kS"]

    bg = T2D.BgInterpolator2D(sol)
    r_e = bg.r_e
    rmax = rmax_fac * r_e

    n1 = max(3, n_el_in // 4)
    n2 = max(4, n_el_in // 3)
    n3 = max(4, n_el_in - n1 - n2)
    n_bl = max(2, n_el_out // 4)
    n_ex = max(4, n_el_out - n_bl)
    edges = np.concatenate([
        np.linspace(math.log(r0_fac), math.log(0.50), n1, endpoint=False),
        np.linspace(math.log(0.50), math.log(0.85), n2, endpoint=False),
        np.linspace(math.log(0.85), math.log(1.0), n3 + 1),
        np.linspace(math.log(1.0), math.log(2.0), n_bl + 1)[1:],
        np.linspace(math.log(2.0), math.log(rmax_fac), n_ex + 1)[1:],
    ])
    x_glob, elems = T2D.build_sem_radial(edges, p=p_r)
    n_r = len(x_glob)
    th, w_th, D_map = T2D.build_fourier_theta(N_th)

    if surface_fitted:
        Rs = bg.surface_radius(th)
        dRs_dth = D_map["ee"] @ Rs
    else:
        Rs = np.full_like(th, r_e, dtype=float)
        dRs_dth = np.zeros_like(th, dtype=float)

    map_elems, bg_elems = [], []
    for (idx_r, xe, we, De) in elems:
        xi_e = np.exp(xe)
        rr, r_xi, r_th, a_j, b_j = T2D._surface_map(xi_e, r_e, Rs, dRs_dth)
        tt = np.broadcast_to(th[None, :], rr.shape).copy()
        is_vac = bool(xi_e[0] >= 1.0 - 1e-12)
        map_elems.append((rr, r_xi, r_th, a_j, b_j))
        bg_elems.append((rr, tt, bg.eval_at(rr, tt, force_vacuum=is_vac)))

    # Step 1: Sector 0 background (U, chi0)
    D_th_0 = [D_map["oe"], D_map["ee"]]
    n_dof_0 = 2 * n_r * N_th
    q0 = np.zeros(n_dof_0)
    fixed_0 = np.zeros(n_dof_0, dtype=bool)
    for j in range(N_th):
        fixed_0[(0 * n_r + (n_r - 1)) * N_th + j] = True
    if xv == 0.0:
        fixed_0[n_r * N_th:] = True
    free_0 = ~fixed_0

    def unpack(q_vec, n_f, e_idx, idx_r, De, xi_e, D_th_list):
        _, _, _, a_j, b_j = map_elems[e_idx]
        Dxi = De / xi_e[:, None]
        out = []
        for f in range(n_f):
            qf = q_vec[(f * n_r + idx_r[:, None]) * N_th + np.arange(N_th)[None, :]]
            qf_xi = Dxi @ qf
            qf_th_xi = qf @ D_th_list[f].T
            out.extend([qf, a_j * qf_xi, qf_th_xi + b_j * qf_xi])
        return out

    chi_tail_w = -c0v * xv * rmax * w_th * np.sin(th)

    def eval_s0_vg(e_idx, xi_e):
        rr, tt, bg_t = bg_elems[e_idx]
        idx_r, xe, we, De = elems[e_idx]
        z0 = unpack(q0, 2, e_idx, idx_r, De, xi_e, D_th_0)
        args = (rr, tt) + bg_t + (c1, c2, c3, c4, xv, c0v, frv, kSv) + tuple(z0)
        return K.eval_L0(*args), K.eval_grad_L0(*args)

    def eval_s0_h(e_idx, xi_e):
        rr, tt, bg_t = bg_elems[e_idx]
        idx_r, xe, we, De = elems[e_idx]
        z0 = unpack(q0, 2, e_idx, idx_r, De, xi_e, D_th_0)
        args = (rr, tt) + bg_t + (c1, c2, c3, c4, xv, c0v, frv, kSv) + tuple(z0)
        return K.eval_hess_L0(*args)

    for it in range(1, 14):
        _, g0 = T2D._assemble_element_grad_and_val(2, elems, map_elems, N_th, w_th, D_th_0, eval_s0_vg, n_r)
        if xv > 0.0:
            chi_end_idx = (1 * n_r + (n_r - 1)) * N_th + np.arange(N_th)
            g0[chi_end_idx] += chi_tail_w * q0[chi_end_idx]
        if float(np.max(np.abs(g0[free_0]))) < 1e-13 and it > 1:
            break
        H0 = T2D._assemble_element_hessian(2, elems, map_elems, N_th, w_th, D_th_0, eval_s0_h, n_r)
        if xv > 0.0:
            chi_end_idx = (1 * n_r + (n_r - 1)) * N_th + np.arange(N_th)
            diag_add = np.zeros(n_dof_0)
            diag_add[chi_end_idx] = chi_tail_w
            H0 = H0 + sps.diags(diag_add)
        dq = np.zeros(n_dof_0)
        dq[free_0] = spl.spsolve(H0[free_0][:, free_0], -g0[free_0])
        q0 += dq
        if float(np.max(np.abs(dq))) < 1e-11:
            break

    s0_args = []
    for e_idx, (idx_r, xe, we, De) in enumerate(elems):
        xi_e = np.exp(xe)
        rr, tt, bg_t = bg_elems[e_idx]
        z0 = unpack(q0, 2, e_idx, idx_r, De, xi_e, D_th_0)
        s0_args.append((rr, tt) + bg_t + (c1, c2, c3, c4, xv, c0v, frv, kSv) + tuple(z0))

    # =========================================================================
    # A. m = 0 EVEN-PARITY (dU, dchi0)
    # =========================================================================
    K_m0e_full = -T2D._assemble_element_hessian(2, elems, map_elems, N_th, w_th, D_th_0, lambda e, xi: K.eval_hess_L0(*s0_args[e]), n_r)
    if xv > 0.0:
        chi_end_idx = (1 * n_r + (n_r - 1)) * N_th + np.arange(N_th)
        diag_add = np.zeros(n_dof_0)
        diag_add[chi_end_idx] = -chi_tail_w
        K_m0e_full = K_m0e_full + sps.diags(diag_add)
    M_m0e_full = _assemble_mass_diag(2, elems, map_elems, N_th, w_th, lambda e, xi: K.eval_mass_m0_even(*s0_args[e]), n_r)
    Kf_m0e = K_m0e_full[free_0][:, free_0].tocsc()
    Mf_m0e = M_m0e_full[free_0][:, free_0].tocsc()
    D_m0e = sps.diags(1.0 / np.sqrt(Mf_m0e.diagonal()))
    Kt_m0e = (D_m0e @ Kf_m0e @ D_m0e).tocsc()
    ev_m0e, _ = spl.eigsh(Kt_m0e, k=4, sigma=-1e-3, which="LM", maxiter=300)
    om2_m0e_min = float(np.min(np.real(ev_m0e)))

    # =========================================================================
    # B. m = 0 ODD-PARITY (ell = 1, m = 0; psi = 0; V1 [eo], V2 [oe])
    # =========================================================================
    D_th_p0 = [D_map["eo"], D_map["oe"]]
    K_p0_full = -T2D._assemble_element_hessian(2, elems, map_elems, N_th, w_th, D_th_p0, lambda e, xi: K.eval_hess_L2_psi0(*s0_args[e]), n_r)
    M_p0_full = _assemble_mass_diag(2, elems, map_elems, N_th, w_th, lambda e, xi: K.eval_mass_L2_psi0(*s0_args[e]), n_r)
    P0 = _build_prolongation_p0(n_r, N_th, th)
    Kr0 = (P0.T @ K_p0_full @ P0).tocsc()
    Mr0 = (P0.T @ M_p0_full @ P0).tocsc()
    m0_diag = Mr0.diagonal()
    if float(np.min(m0_diag)) <= 0.0:
        return dict(
            eos=sol["eos"], freq_Hz=float(sol["freq_Hz"]), Omega_km=float(sol["Omega"]),
            x_scale=float(x_scale), setn=setn if isinstance(setn, str) else "custom",
            m0_even_omega2_min=om2_m0e_min, m0_even_stable=bool(om2_m0e_min > 0.0),
            m0_odd_n_neg=-1, m0_odd_omega2_min=float("nan"), m0_odd_sigma_km=float("nan"),
            m0_odd_sigma_s=float("nan"), m1_re_omega_km=float("nan"), m1_im_omega_km=float("nan"),
            m1_re_omega_s=float("nan"), m1_im_omega_s=float("nan"), m1_omega2_real=float("nan"),
            kinetic_ghost_boundary=True, elapsed_s=round(time.time() - t0, 3),
        )
    D0 = sps.diags(1.0 / np.sqrt(m0_diag))
    Kt0 = (D0 @ Kr0 @ D0).tocsc()
    # Exact Sylvester inertia count of negative eigenvalues via dense LDL^T if N <= 1600, else multi-shift eigsh
    if Kt0.shape[0] <= 3200:
        ev_all_p0 = sla.eigvalsh(Kt0.toarray())
        n_neg_p0 = int(np.sum(ev_all_p0 < 0.0))
        om2_p0_min = float(ev_all_p0[0])
    else:
        ev_list = []
        for sig_s in [-2.0, -0.3, -0.02, -1e-4]:
            try:
                ev_s, _ = spl.eigsh(Kt0, k=4, sigma=sig_s, which="LM", maxiter=250)
                ev_list.append(np.real(ev_s))
            except Exception:
                pass
        ev_all_p0 = np.sort(np.concatenate(ev_list))
        n_neg_p0 = int(np.sum(ev_all_p0 < -1e-9))
        om2_p0_min = float(ev_all_p0[0])
    sigma_p0_km = math.sqrt(max(0.0, -om2_p0_min))

    # =========================================================================
    # C. m = 1 DIPOLAR (ell = 1, m = 1; psi = pi/2; W1 [oe], W2 [eo], W3 [ee], P1 [oe])
    # =========================================================================
    D_th_p9 = [D_map["oe"], D_map["eo"], D_map["ee"], D_map["oe"]]
    n_dof_p9 = 4 * n_r * N_th
    K_p9_full = -T2D._assemble_element_hessian(4, elems, map_elems, N_th, w_th, D_th_p9, lambda e, xi: K.eval_hess_L2_psi90(*s0_args[e]), n_r)
    G_p9_full = sps.csc_matrix((n_dof_p9, n_dof_p9)) if abs(sol["Omega"]) < 1e-12 else T2D._assemble_element_hessian(4, elems, map_elems, N_th, w_th, D_th_p9, lambda e, xi: K.eval_gyro_L2_psi90(*s0_args[e]), n_r)
    M_p9_full = T2D._assemble_element_hessian(4, elems, map_elems, N_th, w_th, D_th_p9, lambda e, xi: K.eval_mass_L2_psi90(*s0_args[e]), n_r)
    P9 = _build_prolongation_p9(n_r, N_th, th, include_scalar=(xv > 0.0))
    Kr9 = (P9.T @ K_p9_full @ P9).tocsc()
    Gr9 = (P9.T @ G_p9_full @ P9).tocsc()
    Mr9 = (P9.T @ M_p9_full @ P9).tocsc()
    m9_diag = Mr9.diagonal()
    if float(np.min(m9_diag)) <= 0.0:
        return dict(
            eos=sol["eos"], freq_Hz=float(sol["freq_Hz"]), Omega_km=float(sol["Omega"]),
            x_scale=float(x_scale), setn=setn if isinstance(setn, str) else "custom",
            m0_even_omega2_min=om2_m0e_min, m0_even_stable=bool(om2_m0e_min > 0.0),
            m0_odd_n_neg=n_neg_p0, m0_odd_omega2_min=om2_p0_min, m0_odd_sigma_km=sigma_p0_km,
            m0_odd_sigma_s=sigma_p0_km * C_KM_S, m1_re_omega_km=float("nan"), m1_im_omega_km=float("nan"),
            m1_re_omega_s=float("nan"), m1_im_omega_s=float("nan"), m1_omega2_real=float("nan"),
            kinetic_ghost_boundary=True, elapsed_s=round(time.time() - t0, 3),
        )
    D9 = sps.diags(1.0 / np.sqrt(m9_diag))
    Kt9 = (D9 @ Kr9 @ D9).tocsc()
    Gt9 = (D9 @ Gr9 @ D9).tocsc()

    if abs(sol["Omega"]) < 1e-12:
        if n_neg_p0 > 0:
            ev9, _ = spl.eigsh(Kt9, k=1, ncv=20, sigma=om2_p0_min * 1.02, which="LM", maxiter=400)
        else:
            ev9, _ = spl.eigsh(Kt9, k=4, sigma=-1e-4, which="LM", maxiter=300)
        om2_m1_min = float(np.min(np.real(ev9)))
        re_om_m1 = 0.0 if om2_m1_min < 0.0 else math.sqrt(om2_m1_min)
        im_om_m1 = math.sqrt(max(0.0, -om2_m1_min))
    else:
        om_cands = []
        if n_neg_p0 > 0:
            shifts = [complex(0.0, sigma_p0_km * 1.02), complex(-0.2 * sol["Omega"], sigma_p0_km * 0.9), complex(0.0, max(0.05, sigma_p0_km * 0.5))]
            for shift in shifts:
                try:
                    oms = _solve_qep_schur_precond(Kt9, Gt9, sigma=shift, k=1)
                    om_cands.extend(list(oms))
                    if np.max(np.imag(oms)) > 1e-4:
                        break
                except Exception:
                    pass
        else:
            # Stable regime: try primary shift, fallback shifts only if needed
            for shift in [complex(0.0, 0.01), complex(0.0, 0.002), complex(sol["Omega"], 0.005), complex(0.0, 0.05)]:
                try:
                    oms = _solve_qep_schur_precond(Kt9, Gt9, sigma=shift, k=2)
                    om_cands.extend(list(oms))
                    break
                except Exception:
                    pass
        if not om_cands:
            # Fallback to static symmetric bound if QEP shift-invert does not find isolated mode
            ev_fb, _ = spl.eigsh(Kt9, k=2, sigma=-1e-4, which="LM", maxiter=400)
            om2_fb = float(np.min(np.real(ev_fb)))
            om_cands = [complex(math.sqrt(max(0.0, om2_fb)), math.sqrt(max(0.0, -om2_fb)))]
        om_arr = np.asarray(om_cands, dtype=np.complex128)
        if n_neg_p0 > 0 or np.max(np.imag(om_arr)) > 1e-6:
            idx_dom = int(np.argmax(np.imag(om_arr)))
        else:
            # Stable: pick lowest |Re(omega)| positive-frequency mode
            pos_mask = np.real(om_arr) > 0
            sub = om_arr[pos_mask] if np.any(pos_mask) else om_arr
            idx_dom = int(np.argmin(np.abs(sub)))
            om_arr = sub
        dom_om = om_arr[idx_dom]
        re_om_m1 = float(np.real(dom_om))
        im_om_m1 = float(np.imag(dom_om))
        om2_m1_min = float(np.real(dom_om ** 2))

    out = dict(
        eos=sol["eos"],
        freq_Hz=float(sol["freq_Hz"]),
        Omega_km=float(sol["Omega"]),
        x_scale=float(x_scale),
        setn=setn if isinstance(setn, str) else "custom",
        m0_even_omega2_min=om2_m0e_min,
        m0_even_stable=bool(om2_m0e_min > 0.0),
        m0_odd_n_neg=n_neg_p0,
        m0_odd_omega2_min=om2_p0_min,
        m0_odd_sigma_km=sigma_p0_km,
        m0_odd_sigma_s=sigma_p0_km * C_KM_S,
        m1_re_omega_km=re_om_m1,
        m1_im_omega_km=im_om_m1,
        m1_re_omega_s=re_om_m1 * C_KM_S,
        m1_im_omega_s=im_om_m1 * C_KM_S,
        m1_omega2_real=om2_m1_min,
        elapsed_s=round(time.time() - t0, 3),
    )
    if verbose:
        print(
            f"[{sol['eos']} {out['setn']:6s} f={sol['freq_Hz']:6.1f} Hz xs={x_scale:6.2g}] "
            f"m0_even={om2_m0e_min:+.2e} | "
            f"m0_odd(n-={n_neg_p0})={om2_p0_min:+.6f} (sig={sigma_p0_km*C_KM_S:.3e} s^-1) | "
            f"m1: Re={re_om_m1:+.5e}, Im={im_om_m1:+.6f} km^-1 ({im_om_m1*C_KM_S:.3e} s^-1) [{out['elapsed_s']}s]",
            flush=True,
        )
    return out


if __name__ == "__main__":
    eos = EN.make_nuclear_eos("SLy4")
    grid = R2D.KEHGrid(Ns=161, Nmu=25, Nl=14)
    print("=== 2D Dynamical Stability Verification: SLy4 1.4 Msun ===", flush=True)
    for label, cs in [("b1", "b1"), ("u1", U1_BENCH)]:
        print(f"\n--- Coupling set: {label} ---", flush=True)
        for f_hz in [0.0, 190.0, 400.0, 642.0]:
            sol = RC.solve_coupled_M_and_freq(eos, 1.4, f_hz, x_scale=1.0, setn=cs, grid=grid)
            sp_res = solve_2d_stability_spectrum(sol, x_scale=1.0, setn=cs, verbose=True)
