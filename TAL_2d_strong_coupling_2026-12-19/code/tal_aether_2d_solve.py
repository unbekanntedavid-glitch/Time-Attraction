#!/usr/bin/env python3
"""tal_aether_2d_solve.py — Exact 2D non-perturbative coupled TAL scalar-aether BVP solver
on an exact 2D axisymmetric rotating neutron-star background (rotstar_2d.py).

Method:
  - 2D tensor-product Gauss-Lobatto-Legendre (GLL) spectral-element discretization in ln(r)
    x parity-adapted Fourier spectral collocation on Gauss-Legendre nodes in theta in (0, pi/2).
  - Discrete variational assembly directly from the SymPy-derived CSE-optimized Lagrangian
    kernels (tal_2d_kernels.py):
      * Sector 0 (O(w^0), m=0): exact nonlinear Newton-Raphson for (U, chi0) to all orders in Omega.
      * Sector psi=0 (O(w^1), m=0): exact sparse linear variational solve for (V1, V2).
      * Sector psi=pi/2 (O(w^1), m=1): exact sparse linear variational solve for (W1, W2, W3, P1).
  - Exact preferred-frame observable:
      B(Omega) = L^(2)(psi=0; Omega) - L^(2)(psi=pi/2; Omega)
      alpha2hat(Omega) = 4 B(Omega) / (J(Omega) * Omega) = 4 B(Omega) / (I(Omega) * Omega^2).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import math
import time
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl
from scipy.interpolate import RectBivariateSpline

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import tal_2d_strong_kernels as K

XTAL_DEFAULT = 3.73965680325e-6
SETS = {
    'b1': (5e-6, 4e-6, -5e-6, -4.9995e-6),
    'c14_0': (5e-6, 4e-6, -5e-6, -5e-6),
}


def admix_couplings(mode='tal', par=0.0, x=XTAL_DEFAULT):
    if mode == 'aether':
        return dict(x=0.0, c0=1.0, fr=0.0, kT=0.0, kS=0.0)
    if mode == 'tal':
        return dict(x=float(x), c0=1.0, fr=0.0, kT=1.0, kS=1.0)
    if mode == 'admix':
        ab = float(par)
        return dict(
            x=float(x),
            c0=(1.0 + ab) / (1.0 + 2.0 * ab),
            fr=ab / (1.0 + ab),
            kT=1.0 / (1.0 + 2.0 * ab),
            kS=1.0 / (1.0 + ab),
        )
    raise ValueError(f"Unknown mode: {mode}")


def _gll_nodes_weights_diff(p):
    """GLL nodes, weights, and differentiation matrix on [-1, 1] of polynomial order p (p+1 nodes)."""
    n = p + 1
    leg = np.polynomial.legendre.Legendre.basis(p)
    dleg = leg.deriv()
    inner = np.sort(np.real(dleg.roots()))
    x = np.concatenate(([-1.0], inner, [1.0]))
    P = leg(x)
    w = 2.0 / (p * (p + 1) * P**2)
    bw = np.ones(n)
    for j in range(n):
        bw[j] = 1.0 / np.prod(x[j] - np.delete(x, j))
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                D[i, j] = (bw[j] / bw[i]) / (x[i] - x[j])
        D[i, i] = -np.sum(D[i, :])
    return x, w, D


def build_sem_radial(edges, p=5):
    """Build 1D C^0 GLL spectral-element grid on x = ln(r) with element edges."""
    x_ref, w_ref, D_ref = _gll_nodes_weights_diff(p)
    n_el = len(edges) - 1
    n_glob = n_el * p + 1
    x_glob = np.zeros(n_glob)
    elems = []
    for e in range(n_el):
        a, b = edges[e], edges[e + 1]
        jac = 0.5 * (b - a)
        xe = 0.5 * (a + b) + jac * x_ref
        we = jac * w_ref
        De = D_ref / jac
        i0 = e * p
        idx = np.arange(i0, i0 + p + 1)
        x_glob[idx] = xe
        elems.append((idx, xe, we, De))
    return x_glob, elems


def build_fourier_theta(N_th):
    """Gauss-Legendre nodes in mu = cos(theta) in (0, 1) with exact parity-adapted Legendre
    spectral differentiation matrices D_th = -sin(th) d/dmu for the 4 parity types:
      'ee': even in mu, regular at pole       -> P_{2k}(mu)
      'eo': odd in mu,  regular at pole       -> P_{2k+1}(mu)
      'oe': even in mu, O(sin th) at pole     -> sin(th) * P'_{2k+1}(mu)
      'oo': odd in mu,  O(sin th) at pole     -> sin(th) * P'_{2k+2}(mu)
    Quadrature weight w_th = w_mu / sin(th) so sum_j w_th[j] * (sin(th_j) * f(mu_j)) = int_0^1 f(mu) dmu
    is EXACT to machine precision for all polynomials in mu up to degree 2*N_th - 1!
    """
    from scipy.special import eval_legendre
    # Positive half of 2*N_th Gauss-Legendre rule on [-1, 1]: EXACT orthogonality of P_{2k} and P_{2k+1}!
    u_full, w_full = np.polynomial.legendre.leggauss(2 * N_th)
    mu = u_full[N_th:]
    w_mu = w_full[N_th:]
    th = np.arccos(mu)
    s = np.sqrt(1.0 - mu**2)
    w_th = w_mu / s

    def leg_deriv(n, x):
        if n == 0:
            return np.zeros_like(x)
        return n * (x * eval_legendre(n, x) - eval_legendre(n - 1, x)) / (x**2 - 1.0)

    def leg_deriv2(n, x):
        # From Legendre ODE: (1 - x^2) P_n'' = 2 x P_n' - n(n+1) P_n
        return (2.0 * x * leg_deriv(n, x) - n * (n + 1) * eval_legendre(n, x)) / (1.0 - x**2)

    D_map = {}
    # 'ee': phi_k(mu) = P_{2k}(mu), d/dth = -s * P'_{2k}(mu)
    V = np.column_stack([eval_legendre(2 * k, mu) for k in range(N_th)])
    dV = np.column_stack([-s * leg_deriv(2 * k, mu) for k in range(N_th)])
    D_map['ee'] = dV @ np.linalg.inv(V)

    # 'eo': phi_k(mu) = P_{2k+1}(mu), d/dth = -s * P'_{2k+1}(mu)
    V = np.column_stack([eval_legendre(2 * k + 1, mu) for k in range(N_th)])
    dV = np.column_stack([-s * leg_deriv(2 * k + 1, mu) for k in range(N_th)])
    D_map['eo'] = dV @ np.linalg.inv(V)

    # 'oe': phi_k(mu) = s * P'_{2k+1}(mu), d/dth = mu * P'_{2k+1}(mu) - s^2 * P''_{2k+1}(mu)
    V = np.column_stack([s * leg_deriv(2 * k + 1, mu) for k in range(N_th)])
    dV = np.column_stack([mu * leg_deriv(2 * k + 1, mu) - (1.0 - mu**2) * leg_deriv2(2 * k + 1, mu) for k in range(N_th)])
    D_map['oe'] = dV @ np.linalg.inv(V)

    # 'oo': phi_k(mu) = s * P'_{2k+2}(mu)
    V = np.column_stack([s * leg_deriv(2 * k + 2, mu) for k in range(N_th)])
    dV = np.column_stack([mu * leg_deriv(2 * k + 2, mu) - (1.0 - mu**2) * leg_deriv2(2 * k + 2, mu) for k in range(N_th)])
    D_map['oo'] = dV @ np.linalg.inv(V)

    return th, w_th, D_map


class BgInterpolator2D:
    """Smooth 2D interpolator for a rotstar_2d solution onto arbitrary (r, theta) points."""

    def __init__(self, sol):
        self.sol = sol
        g = sol['grid']
        self.r_e = float(sol['r_e'])
        self.s = g.s
        self.mu = g.mu
        self.R_eq = float(sol['R_eq'])
        self.R_p = float(sol['R_p'])
        self.M_km = float(sol['M_km'])
        self.J = float(sol['J'])
        self.I = float(sol['I'])
        self.Omega = float(sol['Omega'])
        self.freq_Hz = float(sol['freq_Hz'])

        self.sp_nu = RectBivariateSpline(self.s, self.mu, sol['nu'], kx=3, ky=3)
        self.sp_al = RectBivariateSpline(self.s, self.mu, sol['alp'], kx=3, ky=3)
        self.sp_be = RectBivariateSpline(self.s, self.mu, sol['bet'], kx=3, ky=3)
        self.sp_om = RectBivariateSpline(self.s, self.mu, sol['om'], kx=3, ky=3)
        self.x_eff = float(sol.get('x_eff', 0.0))
        self.sp_chi0 = RectBivariateSpline(self.s, self.mu, sol['chi0'], kx=3, ky=3) if 'chi0' in sol else None
        import eos_nuclear as EN
        self.eos = EN.make_nuclear_eos(sol['eos'])
        from rotstar_2d import _eos_vec
        self._eos_vec = _eos_vec

    def enthalpy_at(self, r, th):
        s = r / (r + self.r_e)
        mu = np.cos(th)
        sin_th = np.sin(th)
        nu = self.sp_nu.ev(s, mu)
        be = self.sp_be.ev(s, mu)
        om = self.sp_om.ev(s, mu)
        nu_c = float(self.sol['nu'][0, 0])
        Hc = float(self.sol['Hc'])
        chi0_v = self.sp_chi0.ev(s, mu) if (self.sp_chi0 is not None and self.x_eff != 0.0) else 0.0
        v = (self.Omega - om) * r * sin_th * np.exp(be - (nu - self.x_eff * chi0_v))
        v_safe = np.where(np.abs(v) < 0.98, v, 0.0)
        if self.sp_chi0 is not None and self.x_eff != 0.0:
            chi0_v = self.sp_chi0.ev(s, mu)
            nu_eff_c = nu_c - self.x_eff * float(self.sol['chi0'][0, 0])
            return Hc + nu_eff_c - (nu - self.x_eff * chi0_v) - 0.5 * np.log(1.0 - v_safe**2)
        return Hc + nu_c - nu - 0.5 * np.log(1.0 - v_safe**2)

    def surface_radius(self, th_arr):
        """Exact stellar surface radius R_s(theta) where H(R_s, theta) = 0."""
        from scipy.optimize import brentq
        th_arr = np.asarray(th_arr, float)
        if self.Omega < 1e-15:
            return np.full_like(th_arr, self.r_e)
        Rs = np.empty_like(th_arr)
        for j, tj in enumerate(th_arr):
            def f(rv):
                return float(self.enthalpy_at(rv, tj))
            hi = self.r_e * 1.0005
            lo = self.r_e * 0.20
            if f(hi) >= 0.0:
                Rs[j] = self.r_e
            else:
                Rs[j] = brentq(f, lo, hi, xtol=1e-13, rtol=1e-13)
        return Rs

    def eval_at(self, r_arr, th_arr, force_vacuum=False):
        r = np.asarray(r_arr, float)
        th = np.asarray(th_arr, float)
        s = r / (r + self.r_e)
        mu = np.cos(th)
        sin_th = np.sin(th)
        ds_dr = self.r_e / (r + self.r_e)**2
        dmu_dth = -sin_th

        def ev(sp_):
            val = sp_.ev(s, mu)
            val_r = sp_.ev(s, mu, dx=1, dy=0) * ds_dr
            val_th = sp_.ev(s, mu, dx=0, dy=1) * dmu_dth
            return val, val_r, val_th

        nu, nu_r, nu_th = ev(self.sp_nu)
        al, al_r, al_th = ev(self.sp_al)
        be, be_r, be_th = ev(self.sp_be)
        om, om_r, om_th = ev(self.sp_om)

        eps = np.zeros_like(r)
        P = np.zeros_like(r)
        v = np.zeros_like(r)
        if not force_vacuum:
            nu_c = float(self.sol['nu'][0, 0])
            Hc = float(self.sol['Hc'])
            v_raw = (self.Omega - om) * r * sin_th * np.exp(be - nu)
            v_safe = np.where((s <= 0.52) & (np.abs(v_raw) < 0.95), v_raw, 0.0)
            H = Hc + nu_c - nu - 0.5 * np.log(1.0 - v_safe**2)
            inside = (H > 0.0) & (s <= 0.505)
            if np.any(inside):
                _, pv, ev_ = self._eos_vec(self.eos, H[inside])
                P[inside] = pv
                eps[inside] = ev_
                v[inside] = v_safe[inside]

        return (nu, nu_r, nu_th, al, al_r, al_th, be, be_r, be_th, om, om_r, om_th, eps, P, v)


def _surface_map(xi_e, r_e, Rs, dRs_dth):
    """LORENE-style C^2 surface-fitted radial map r(xi, theta):
       xi <= 1:   r = xi * R_s(theta)          (exact stellar surface at xi = 1)
       1 < xi < 2: smooth C^2 Hermite blend to sphere
       xi >= 2:   r = xi * r_e                 (exact sphere in exterior and at r_max)
    """
    xi = xi_e[:, None]
    f = np.zeros_like(xi)
    fp = np.zeros_like(xi)
    m_in = xi <= 1.0 + 1e-13
    m_bl = (xi > 1.0 + 1e-13) & (xi < 2.0 - 1e-13)
    f[m_in] = 1.0
    if np.any(m_bl):
        t = xi[m_bl] - 1.0
        f[m_bl] = 1.0 - 3.0 * t**2 + 2.0 * t**3
        fp[m_bl] = -6.0 * t + 6.0 * t**2
    dR = (Rs - r_e)[None, :]
    rr = xi * (r_e + f * dR)
    r_xi = (r_e + f * dR) + (xi * fp) * dR
    r_th = (xi * f) * dRs_dth[None, :]
    a = 1.0 / r_xi
    b = -r_th / r_xi
    return rr, r_xi, r_th, a, b


def _transform_grad_tri(n_fields, grad_list, a, b):
    """Transform pointwise gradient w.r.t. (q, q_r, q_th) -> (q, q_xi, q_{th|xi})."""
    out = list(grad_list)
    for f in range(n_fields):
        g1 = grad_list[3 * f + 1]
        g2 = grad_list[3 * f + 2]
        out[3 * f + 1] = a * g1 + b * g2
    return out


def _transform_hess_tri(n_fields, H_tri, a, b):
    """Transform symmetric upper-triangle Hessian H_tri under z_r = a z_xi, z_th = z_{th|xi} + b z_xi."""
    n_z = 3 * n_fields
    # Fast path when b == 0 and a is constant across theta (spherical exterior xi >= 2):
    tri_idx = {}
    k = 0
    for i in range(n_z):
        for j in range(i, n_z):
            tri_idx[(i, j)] = k
            k += 1

    # Unpack symmetric matrix entries (scalar 0 or 2D array)
    def get_H(i, j):
        return H_tri[tri_idx[(i, j)]] if i <= j else H_tri[tri_idx[(j, i)]]

    # Build transformed upper triangle:
    # For any field f: column/row 3f+0 unchanged; 3f+1 -> a*(3f+1) + b*(3f+2); 3f+2 unchanged.
    out = [0] * len(H_tri)
    for i in range(n_z):
        ri = i % 3
        for j in range(i, n_z):
            rj = j % 3
            if ri != 1 and rj != 1:
                out[tri_idx[(i, j)]] = get_H(i, j)
            elif ri == 1 and rj != 1:
                h1 = get_H(i, j)
                h2 = get_H(i + 1, j)
                val = 0
                if not (np.isscalar(h1) and h1 == 0):
                    val = val + a * h1
                if not (np.isscalar(h2) and h2 == 0):
                    val = val + b * h2
                out[tri_idx[(i, j)]] = val
            elif ri != 1 and rj == 1:
                h1 = get_H(i, j)
                h2 = get_H(i, j + 1)
                val = 0
                if not (np.isscalar(h1) and h1 == 0):
                    val = val + a * h1
                if not (np.isscalar(h2) and h2 == 0):
                    val = val + b * h2
                out[tri_idx[(i, j)]] = val
            else:
                # Both ri == 1 and rj == 1
                h11 = get_H(i, j)
                h12 = get_H(i, j + 1)
                h21 = get_H(i + 1, j)
                h22 = get_H(i + 1, j + 1)
                val = 0
                if not (np.isscalar(h11) and h11 == 0):
                    val = val + (a * a) * h11
                if not (np.isscalar(h12) and h12 == 0):
                    val = val + (a * b) * h12
                if not (np.isscalar(h21) and h21 == 0):
                    val = val + (b * a) * h21
                if not (np.isscalar(h22) and h22 == 0):
                    val = val + (b * b) * h22
                out[tri_idx[(i, j)]] = val
    return out


def _assemble_element_hessian(n_fields, elems, map_elems, N_th, w_th, D_th_list, eval_hess_elem, n_glob_r):
    """Assemble global symmetric sparse Hessian H in surface-fitted (xi, theta) coordinates."""
    n_dof = n_fields * n_glob_r * N_th
    n_z = 3 * n_fields
    rows_all, cols_all, vals_all = [], [], []

    tri_idx = {}
    k = 0
    for a in range(n_z):
        for b in range(a, n_z):
            tri_idx[(a, b)] = k
            k += 1

    I_th = np.eye(N_th)

    for e_idx, (idx_r, xe, we, De) in enumerate(elems):
        nr = len(idx_r)
        xi_e = np.exp(xe)
        _, r_xi, _, a_j, b_j = map_elems[e_idx]
        W_e = 2.0 * (xi_e * we)[:, None] * w_th[None, :] * r_xi
        Dxi_e = De / xi_e[:, None]
        I_r = np.eye(nr)

        H_tri_raw = eval_hess_elem(e_idx, xi_e)
        H_tri = _transform_hess_tri(n_fields, H_tri_raw, a_j, b_j)

        for fa in range(n_fields):
            Dt_a = D_th_list[fa]
            ops_a = [(I_r, I_th), (Dxi_e, I_th), (I_r, Dt_a)]
            for fb in range(fa, n_fields):
                Dt_b = D_th_list[fb]
                ops_b = [(I_r, I_th), (Dxi_e, I_th), (I_r, Dt_b)]
                block = np.zeros((nr, N_th, nr, N_th))
                for da in range(3):
                    Ar, At = ops_a[da]
                    za = 3 * fa + da
                    for db in range(3):
                        zb = 3 * fb + db
                        hk = H_tri[tri_idx[(za, zb)]] if za <= zb else H_tri[tri_idx[(zb, za)]]
                        if np.isscalar(hk) and hk == 0:
                            continue
                        M = W_e * hk
                        if not np.any(M):
                            continue
                        Br, Bt = ops_b[db]
                        if da == 0 and db == 0:
                            idx_i = np.arange(nr)[:, None]
                            idx_j = np.arange(N_th)[None, :]
                            block[idx_i, idx_j, idx_i, idx_j] += M
                        elif da == 1 and db == 1:
                            tmp = np.einsum('pi,pq,pk->qik', Ar, M, Br)
                            idx_j = np.arange(N_th)
                            block[:, idx_j, :, idx_j] += tmp
                        elif da == 2 and db == 2:
                            tmp = np.einsum('qj,pq,ql->pjl', At, M, Bt)
                            idx_i = np.arange(nr)
                            block[idx_i, :, idx_i, :] += tmp
                        elif da == 0 and db == 1:
                            tmp = np.einsum('iq,ik->qik', M, Br)
                            idx_j = np.arange(N_th)
                            block[:, idx_j, :, idx_j] += tmp
                        elif da == 1 and db == 0:
                            tmp = np.einsum('ki,kq->qik', Ar, M)
                            idx_j = np.arange(N_th)
                            block[:, idx_j, :, idx_j] += tmp
                        elif da == 0 and db == 2:
                            tmp = np.einsum('ij,jl->ijl', M, Bt)
                            idx_i = np.arange(nr)
                            block[idx_i, :, idx_i, :] += tmp
                        elif da == 2 and db == 0:
                            tmp = np.einsum('lj,il->ijl', At, M)
                            idx_i = np.arange(nr)
                            block[idx_i, :, idx_i, :] += tmp
                        elif da == 1 and db == 2:
                            block += np.einsum('ki,kj,jl->ijkl', Ar, M, Bt)
                        else:
                            block += np.einsum('lj,il,ik->ijkl', At, M, Br)

                B2d = block.reshape(nr * N_th, nr * N_th)
                g_a = (fa * n_glob_r + idx_r[:, None]) * N_th + np.arange(N_th)[None, :]
                g_b = (fb * n_glob_r + idx_r[:, None]) * N_th + np.arange(N_th)[None, :]
                rr, cc = np.meshgrid(g_a.ravel(), g_b.ravel(), indexing='ij')
                nz = np.abs(B2d) > 0.0
                if np.any(nz):
                    rows_all.append(rr[nz])
                    cols_all.append(cc[nz])
                    vals_all.append(B2d[nz])
                    if fa != fb:
                        rows_all.append(cc[nz])
                        cols_all.append(rr[nz])
                        vals_all.append(B2d[nz])

    return sps.coo_matrix(
        (np.concatenate(vals_all), (np.concatenate(rows_all), np.concatenate(cols_all))),
        shape=(n_dof, n_dof),
    ).tocsc()


def _assemble_element_grad_and_val(n_fields, elems, map_elems, N_th, w_th, D_th_list, eval_val_grad_elem, n_glob_r):
    """Assemble scalar action value S and global gradient vector g in surface-fitted (xi, theta) coordinates."""
    n_dof = n_fields * n_glob_r * N_th
    g_glob = np.zeros(n_dof)
    S_tot = 0.0

    for e_idx, (idx_r, xe, we, De) in enumerate(elems):
        xi_e = np.exp(xe)
        _, r_xi, _, a_j, b_j = map_elems[e_idx]
        W_e = 2.0 * (xi_e * we)[:, None] * w_th[None, :] * r_xi
        Dxi_e = De / xi_e[:, None]

        val_e, grad_raw = eval_val_grad_elem(e_idx, xi_e)
        grad_list = _transform_grad_tri(n_fields, grad_raw, a_j, b_j)
        S_tot += float(np.sum(W_e * val_e))

        for f in range(n_fields):
            g0 = W_e * grad_list[3 * f + 0]
            g1 = W_e * grad_list[3 * f + 1]
            g2 = W_e * grad_list[3 * f + 2]
            gf = g0 + (Dxi_e.T @ g1) + (g2 @ D_th_list[f])
            g_idx = (f * n_glob_r + idx_r[:, None]) * N_th + np.arange(N_th)[None, :]
            np.add.at(g_glob, g_idx.ravel(), gf.ravel())

    return S_tot, g_glob


def solve_tal_2d(sol, setn='b1', mode='tal', par=0.0, x=XTAL_DEFAULT,
                 n_el_in=18, n_el_out=12, p_r=5, N_th=10,
                 r0_fac=2e-3, rmax_fac=1000.0, surface_fitted=False, verbose=False):
    """Solve the exact 2D non-perturbative coupled TAL scalar-aether system on rotating star sol
    using LORENE-style surface-fitted spectral elements in xi = r / R_s(theta) (blended to sphere for xi >= 2).
    """
    t0 = time.time()
    cs = SETS[setn] if isinstance(setn, str) else tuple(setn)
    c1, c2, c3, c4 = [float(v) for v in cs]
    cp = admix_couplings(mode, par, x)
    xv, c0v, frv, kSv = cp['x'], cp['c0'], cp['fr'], cp['kS']

    bg = BgInterpolator2D(sol)
    r_e = bg.r_e
    rmax = rmax_fac * r_e

    # Interior mesh in xi in [r0_fac, 1.0], blend zone [1.0, 2.0], spherical exterior [2.0, rmax_fac]
    n1 = max(3, n_el_in // 4)
    n2 = max(4, n_el_in // 3)
    n3 = max(4, n_el_in - n1 - n2)
    n_bl = max(2, n_el_out // 4)
    n_ex = max(4, n_el_out - n_bl)
    x_in_1 = np.linspace(math.log(r0_fac), math.log(0.50), n1, endpoint=False)
    x_in_2 = np.linspace(math.log(0.50), math.log(0.85), n2, endpoint=False)
    x_in_3 = np.linspace(math.log(0.85), math.log(1.0), n3 + 1)
    x_bl = np.linspace(math.log(1.0), math.log(2.0), n_bl + 1)[1:]
    x_ex = np.linspace(math.log(2.0), math.log(rmax_fac), n_ex + 1)[1:]
    edges = np.concatenate([x_in_1, x_in_2, x_in_3, x_bl, x_ex])

    x_glob, elems = build_sem_radial(edges, p=p_r)
    n_r = len(x_glob)
    th, w_th, D_map = build_fourier_theta(N_th)

    # Exact stellar surface R_s(theta) if surface_fitted=bool(surface_fitted), else exact spherical r = xi * r_e
    if surface_fitted:
        Rs = bg.surface_radius(th)
        dRs_dth = D_map['ee'] @ Rs
    else:
        Rs = np.full_like(th, r_e, dtype=float)
        dRs_dth = np.zeros_like(th, dtype=float)

    map_elems = []
    bg_elems = []
    for (idx_r, xe, we, De) in elems:
        xi_e = np.exp(xe)
        rr, r_xi, r_th, a_j, b_j = _surface_map(xi_e, r_e, Rs, dRs_dth)
        tt = np.broadcast_to(th[None, :], rr.shape).copy()
        is_vac = bool(xi_e[0] >= 1.0 - 1e-12)
        map_elems.append((rr, r_xi, r_th, a_j, b_j))
        bg_elems.append((rr, tt, bg.eval_at(rr, tt, force_vacuum=is_vac)))

    # 1. SECTOR 0: Nonlinear Newton-Raphson for (U, chi0)
    D_th_0 = [D_map['oe'], D_map['ee']]
    n_dof_0 = 2 * n_r * N_th
    q0 = np.zeros(n_dof_0)

    fixed_0 = np.zeros(n_dof_0, dtype=bool)
    for j in range(N_th):
        fixed_0[(0 * n_r + (n_r - 1)) * N_th + j] = True
    if xv == 0.0:
        fixed_0[n_r * N_th:] = True
    free_0 = ~fixed_0

    def unpack_elem_fields(q_vec, n_f, e_idx, idx_r, De, xi_e, D_th_list):
        _, _, _, a_j, b_j = map_elems[e_idx]
        Dxi = De / xi_e[:, None]
        out = []
        for f in range(n_f):
            qf = q_vec[(f * n_r + idx_r[:, None]) * N_th + np.arange(N_th)[None, :]]
            qf_xi = Dxi @ qf
            qf_th_xi = qf @ D_th_list[f].T
            qfr = a_j * qf_xi
            qft = qf_th_xi + b_j * qf_xi
            out.extend([qf, qfr, qft])
        return out

    chi_tail_w = -c0v * xv * rmax * w_th * np.sin(th)

    def eval_s0_val_grad(e_idx, xi_e):
        rr, tt, bg_t = bg_elems[e_idx]
        idx_r, xe, we, De = elems[e_idx]
        z0 = unpack_elem_fields(q0, 2, e_idx, idx_r, De, xi_e, D_th_0)
        args = (rr, tt) + bg_t + (c1, c2, c3, c4, xv, c0v, frv, kSv) + tuple(z0)
        return K.eval_L0(*args), K.eval_grad_L0(*args)

    def eval_s0_hess(e_idx, xi_e):
        rr, tt, bg_t = bg_elems[e_idx]
        idx_r, xe, we, De = elems[e_idx]
        z0 = unpack_elem_fields(q0, 2, e_idx, idx_r, De, xi_e, D_th_0)
        args = (rr, tt) + bg_t + (c1, c2, c3, c4, xv, c0v, frv, kSv) + tuple(z0)
        return K.eval_hess_L0(*args)

    res0 = 1.0
    for it in range(1, 15):
        S0, g0 = _assemble_element_grad_and_val(2, elems, map_elems, N_th, w_th, D_th_0, eval_s0_val_grad, n_r)
        if xv > 0.0:
            chi_end_idx = (1 * n_r + (n_r - 1)) * N_th + np.arange(N_th)
            chi_end = q0[chi_end_idx]
            S0 += 0.5 * float(np.sum(chi_tail_w * chi_end**2))
            g0[chi_end_idx] += chi_tail_w * chi_end

        res0 = float(np.max(np.abs(g0[free_0])))
        if res0 < 1e-13 and it > 1:
            break
        H0 = _assemble_element_hessian(2, elems, map_elems, N_th, w_th, D_th_0, eval_s0_hess, n_r)
        if xv > 0.0:
            chi_end_idx = (1 * n_r + (n_r - 1)) * N_th + np.arange(N_th)
            H0 = H0 + sps.diags(
                np.bincount(chi_end_idx, weights=chi_tail_w, minlength=n_dof_0), format='csc'
            )
        dq = np.zeros(n_dof_0)
        dq[free_0] = spl.spsolve(H0[free_0][:, free_0], -g0[free_0])
        q0 += dq
        step = float(np.max(np.abs(dq)))
        if verbose:
            print(f"  [Sector 0 it={it}] res={res0:.3e} step={step:.3e} max|U|={np.max(np.abs(q0[:n_r*N_th])):.4e} max|chi0|={np.max(np.abs(q0[n_r*N_th:])):.4e}", flush=True)
        if step < 1e-13:
            break

    s0_elems = []
    for e_idx, (idx_r, xe, we, De) in enumerate(elems):
        xi_e = np.exp(xe)
        s0_elems.append(tuple(unpack_elem_fields(q0, 2, e_idx, idx_r, De, xi_e, D_th_0)))

    # 2. SECTOR psi=0: Linear variational solve for (V1, V2)
    D_th_p0 = [D_map['eo'], D_map['oe']]
    n_dof_p0 = 2 * n_r * N_th

    def eval_p0_hess(e_idx, xi_e):
        rr, tt, bg_t = bg_elems[e_idx]
        args = (rr, tt) + bg_t + (c1, c2, c3, c4, xv, c0v, frv, kSv) + s0_elems[e_idx]
        return K.eval_hess_L2_psi0(*args)

    Hp0 = _assemble_element_hessian(2, elems, map_elems, N_th, w_th, D_th_p0, eval_p0_hess, n_r)
    fixed_p0 = np.zeros(n_dof_p0, dtype=bool)
    qp0 = np.zeros(n_dof_p0)
    for j in range(N_th):
        i1 = (0 * n_r + (n_r - 1)) * N_th + j
        i2 = (1 * n_r + (n_r - 1)) * N_th + j
        fixed_p0[i1] = True; qp0[i1] = math.cos(th[j])
        fixed_p0[i2] = True; qp0[i2] = -math.sin(th[j])
    free_p0 = ~fixed_p0
    rhs_p0 = -(Hp0[free_p0][:, fixed_p0] @ qp0[fixed_p0])
    qp0[free_p0] = spl.spsolve(Hp0[free_p0][:, free_p0], rhs_p0)
    L2_psi0 = 0.5 * float(qp0 @ (Hp0 @ qp0))
    res_p0 = float(np.max(np.abs((Hp0 @ qp0)[free_p0])))

    # 3. SECTOR psi=pi/2: Linear variational solve for (W1, W2, W3, P1)
    D_th_p9 = [D_map['oe'], D_map['eo'], D_map['ee'], D_map['oe']]
    n_dof_p9 = 4 * n_r * N_th

    def eval_p9_hess(e_idx, xi_e):
        rr, tt, bg_t = bg_elems[e_idx]
        args = (rr, tt) + bg_t + (c1, c2, c3, c4, xv, c0v, frv, kSv) + s0_elems[e_idx]
        return K.eval_hess_L2_psi90(*args)

    Hp9 = _assemble_element_hessian(4, elems, map_elems, N_th, w_th, D_th_p9, eval_p9_hess, n_r)
    fixed_p9 = np.zeros(n_dof_p9, dtype=bool)
    qp9 = np.zeros(n_dof_p9)
    for j in range(N_th):
        i1 = (0 * n_r + (n_r - 1)) * N_th + j
        i2 = (1 * n_r + (n_r - 1)) * N_th + j
        i3 = (2 * n_r + (n_r - 1)) * N_th + j
        i4 = (3 * n_r + (n_r - 1)) * N_th + j
        fixed_p9[i1] = True; qp9[i1] = math.sin(th[j])
        fixed_p9[i2] = True; qp9[i2] = math.cos(th[j])
        fixed_p9[i3] = True; qp9[i3] = -1.0
        fixed_p9[i4] = True; qp9[i4] = 0.0
    if xv == 0.0:
        fixed_p9[3 * n_r * N_th:] = True
    free_p9 = ~fixed_p9
    rhs_p9 = -(Hp9[free_p9][:, fixed_p9] @ qp9[fixed_p9])
    qp9[free_p9] = spl.spsolve(Hp9[free_p9][:, free_p9], rhs_p9)
    L2_psi90 = 0.5 * float(qp9 @ (Hp9 @ qp9))
    res_p9 = float(np.max(np.abs((Hp9 @ qp9)[free_p9])))

    B_val = L2_psi0 - L2_psi90
    Om = bg.Omega
    J_val = bg.J
    alpha2hat = (4.0 * B_val / (J_val * Om)) if (Om > 1e-15 and abs(J_val) > 1e-15) else 0.0
    B_over_Om2 = (B_val / (Om**2)) if Om > 1e-15 else 0.0

    return dict(
        eos=sol['eos'], M=float(sol['M']), M0=float(sol['M0']),
        freq_Hz=float(sol['freq_Hz']), Omega=float(Om),
        R_eq=float(sol['R_eq']), R_p_over_R_eq=float(sol['R_p'] / sol['R_eq']),
        I=float(sol['I']), J=float(J_val),
        set=setn if isinstance(setn, str) else list(setn),
        mode=mode, par=float(par), x=xv, couplings=cp,
        L2_psi0=L2_psi0, L2_psi90=L2_psi90, B=B_val,
        B_over_Om2=B_over_Om2, alpha2hat=alpha2hat,
        S0=S0,
        max_U=float(np.max(np.abs(q0[:n_r * N_th]))),
        max_chi0=float(np.max(np.abs(q0[n_r * N_th:]))),
        max_P1=float(np.max(np.abs(qp9[3 * n_r * N_th:]))),
        diag=dict(
            res0=res0, res_p0=res_p0, res_p9=res_p9,
            n_r=n_r, N_th=N_th, n_el_in=n_el_in, n_el_out=n_el_out, p_r=p_r,
            r0_fac=r0_fac, rmax_fac=rmax_fac,
            surface_fitted=bool(surface_fitted),
            elapsed_s=time.time() - t0,
        ),
    )


def solve_sector0_only(sol, cs, xv, c0v=1.0, frv=0.0, kSv=1.0,
                       n_el_in=12, n_el_out=8, p_r=4, N_th=8, r0_fac=2e-3, rmax_fac=400.0):
    """Fast Sector 0 nonlinear Newton-Raphson solve returning (xi_nodes, th, U_grid, chi0_grid)."""
    c1, c2, c3, c4 = [float(v) for v in cs]
    bg = BgInterpolator2D(sol)
    r_e = bg.r_e
    rmax = rmax_fac * r_e
    n1 = max(2, n_el_in // 4)
    n2 = max(3, n_el_in // 3)
    n3 = max(3, n_el_in - n1 - n2)
    n_bl = max(2, n_el_out // 4)
    n_ex = max(3, n_el_out - n_bl)
    edges = np.concatenate([
        np.linspace(math.log(r0_fac), math.log(0.50), n1, endpoint=False),
        np.linspace(math.log(0.50), math.log(0.85), n2, endpoint=False),
        np.linspace(math.log(0.85), math.log(1.0), n3 + 1),
        np.linspace(math.log(1.0), math.log(2.0), n_bl + 1)[1:],
        np.linspace(math.log(2.0), math.log(rmax_fac), n_ex + 1)[1:],
    ])
    x_glob, elems = build_sem_radial(edges, p=p_r)
    n_r = len(x_glob)
    th, w_th, D_map = build_fourier_theta(N_th)
    Rs = np.full_like(th, r_e, dtype=float)
    dRs_dth = np.zeros_like(th, dtype=float)

    map_elems = []
    bg_elems = []
    for (idx_r, xe, we, De) in elems:
        xi_e = np.exp(xe)
        rr, r_xi, r_th, a_j, b_j = _surface_map(xi_e, r_e, Rs, dRs_dth)
        tt = np.broadcast_to(th[None, :], rr.shape).copy()
        is_vac = bool(xi_e[0] >= 1.0 - 1e-12)
        map_elems.append((rr, r_xi, r_th, a_j, b_j))
        bg_elems.append((rr, tt, bg.eval_at(rr, tt, force_vacuum=is_vac)))

    D_th_0 = [D_map['oe'], D_map['ee']]
    n_dof_0 = 2 * n_r * N_th
    q0 = np.zeros(n_dof_0)
    fixed_0 = np.zeros(n_dof_0, dtype=bool)
    for j in range(N_th):
        fixed_0[(0 * n_r + (n_r - 1)) * N_th + j] = True
    if xv == 0.0:
        fixed_0[n_r * N_th:] = True
    free_0 = ~fixed_0

    def unpack_0(q_vec, e_idx, idx_r, De, xi_e):
        _, _, _, a_j, b_j = map_elems[e_idx]
        Dxi = De / xi_e[:, None]
        out = []
        for f in range(2):
            qf = q_vec[(f * n_r + idx_r[:, None]) * N_th + np.arange(N_th)[None, :]]
            qf_xi = Dxi @ qf
            qf_th_xi = qf @ D_th_0[f].T
            out.extend([qf, a_j * qf_xi, qf_th_xi + b_j * qf_xi])
        return out

    chi_tail_w = -c0v * xv * rmax * w_th * np.sin(th)

    def eval_vg(e_idx, xi_e):
        rr, tt, bg_t = bg_elems[e_idx]
        idx_r, xe, we, De = elems[e_idx]
        z0 = unpack_0(q0, e_idx, idx_r, De, xi_e)
        args = (rr, tt) + bg_t + (c1, c2, c3, c4, xv, c0v, frv, kSv) + tuple(z0)
        return K.eval_L0(*args), K.eval_grad_L0(*args)

    def eval_h(e_idx, xi_e):
        rr, tt, bg_t = bg_elems[e_idx]
        idx_r, xe, we, De = elems[e_idx]
        z0 = unpack_0(q0, e_idx, idx_r, De, xi_e)
        args = (rr, tt) + bg_t + (c1, c2, c3, c4, xv, c0v, frv, kSv) + tuple(z0)
        return K.eval_hess_L0(*args)

    for it in range(1, 12):
        _, g0 = _assemble_element_grad_and_val(2, elems, map_elems, N_th, w_th, D_th_0, eval_vg, n_r)
        if xv > 0.0:
            chi_end_idx = (1 * n_r + (n_r - 1)) * N_th + np.arange(N_th)
            g0[chi_end_idx] += chi_tail_w * q0[chi_end_idx]
        if float(np.max(np.abs(g0[free_0]))) < 1e-12 and it > 1:
            break
        H0 = _assemble_element_hessian(2, elems, map_elems, N_th, w_th, D_th_0, eval_h, n_r)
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

    U_grid = q0[:n_r * N_th].reshape(n_r, N_th)
    chi0_grid = q0[n_r * N_th:].reshape(n_r, N_th)
    return np.exp(x_glob), th, U_grid, chi0_grid
