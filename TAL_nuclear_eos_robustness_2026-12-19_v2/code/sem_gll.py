#!/usr/bin/env python3
"""sem_gll.py — High-order Gauss-Lobatto-Legendre Spectral Element Method (GLL-SEM)
for 1D self-adjoint coupled ODE/BVP/eigenvalue/time-domain systems in t = ln(r).

Methodological contrast vs reference v6/v3 (2nd-order P1 linear FEM with 2-point Gauss quadrature):
  - Arbitrary polynomial order p (default p = 8) on each spectral element
  - Exact Gauss-Lobatto-Legendre nodes, quadrature weights, and spectral differentiation matrix D
  - Subdomain interfaces placed explicitly at r = R (stellar surface) so interior and exterior
    remain smooth on every element, yielding rapid high-order convergence.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import math
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
import scipy.linalg as sla


def gll_nodes_weights_diff(p):
    """Return GLL nodes xi in [-1, 1], quadrature weights w, and differentiation matrix D of shape (p+1, p+1)."""
    n = p + 1
    if p == 1:
        xi = np.array([-1.0, 1.0])
        w = np.array([1.0, 1.0])
        D = np.array([[-0.5, 0.5], [-0.5, 0.5]])
        return xi, w, D
    # Interior GLL nodes are roots of P'_p(xi)
    poly_p = np.polynomial.legendre.Legendre.basis(p)
    dpoly_p = poly_p.deriv()
    interior = np.sort(np.real(dpoly_p.roots()))
    xi = np.concatenate(([-1.0], interior, [1.0]))
    P_vals = poly_p(xi)
    w = 2.0 / (p * (p + 1) * P_vals**2)
    # Exact spectral differentiation matrix on GLL nodes
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                D[i, j] = P_vals[i] / (P_vals[j] * (xi[i] - xi[j]))
    D[0, 0] = -p * (p + 1) / 4.0
    D[-1, -1] = p * (p + 1) / 4.0
    return xi, w, D


class SpectralElementMesh:
    """1D multi-domain GLL-SEM mesh in t = ln(r) with explicit interface at t_R = ln(R)."""

    def __init__(self, t_edges, p=8):
        self.t_edges = np.asarray(t_edges, dtype=float)
        self.p = int(p)
        self.Ne = self.t_edges.size - 1
        self.xi, self.w, self.D = gll_nodes_weights_diff(self.p)
        self.n_nodes = self.Ne * self.p + 1
        # Global node coordinates t_nodes and element-to-global connectivity
        self.t_nodes = np.empty(self.n_nodes, dtype=float)
        self.elem_t = np.empty((self.Ne, self.p + 1), dtype=float)
        self.elem_dt = np.diff(self.t_edges)
        for e in range(self.Ne):
            t0, t1 = self.t_edges[e], self.t_edges[e + 1]
            te = 0.5 * (t0 + t1) + 0.5 * (t1 - t0) * self.xi
            self.elem_t[e] = te
            i0 = e * self.p
            self.t_nodes[i0:i0 + self.p + 1] = te
        self.r_nodes = np.exp(self.t_nodes)

    @classmethod
    def star_mesh(cls, r_start, R, rout_fac=1e5, ne_in=24, ne_out=18, p=8):
        """Build a graded multi-domain spectral element mesh with exact interface at r = R."""
        t0 = math.log(r_start)
        tR = math.log(R)
        t1 = math.log(rout_fac * R)
        # Interior: resolve core and crust (denser near R where de/dP peaks)
        t_mid = math.log(0.75 * R)
        n_core = max(4, ne_in // 2)
        n_crust = max(4, ne_in - n_core)
        edges_in = np.concatenate([
            np.linspace(t0, t_mid, n_core, endpoint=False),
            np.linspace(t_mid, tR, n_crust + 1),
        ])
        edges_out = np.linspace(tR, t1, ne_out + 1)[1:]
        t_edges = np.concatenate([edges_in, edges_out])
        return cls(t_edges, p=p)

    def assemble_1comp(self, a_fn, b_fn, c_fn, s0_fn=None, s1_fn=None):
        """Assemble 1-component quadratic functional:
           int [ (1/2) a(r) (y')^2 + b(r) y' y + (1/2) c(r) y^2 + s0(r) y + s1(r) y' ] dr
        Returns sparse symmetric K (n_nodes x n_nodes) and RHS vector rhs (n_nodes,) for K y = -rhs.
        """
        n = self.n_nodes
        p1 = self.p + 1
        D = self.D
        w = self.w
        rows, cols, vals = [], [], []
        rhs = np.zeros(n)

        for e in range(self.Ne):
            te = self.elem_t[e]
            re = np.exp(te)
            dt = self.elem_dt[e]
            jac_r = 0.5 * dt * re         # dr / dxi = (dt/2) * r
            d_dr = (2.0 / (dt * re))[:, None] * D  # (d/dr) matrix on element nodes
            wr = w * jac_r                # quadrature weight for int (...) dr

            a_v = np.broadcast_to(a_fn(re, te), (p1,))
            b_v = np.broadcast_to(b_fn(re, te), (p1,))
            c_v = np.broadcast_to(c_fn(re, te), (p1,))

            # Ke_ij = sum_q wr_q [ a_q d_dr[q,i] d_dr[q,j] + b_q (d_dr[q,i] delta_{qj} + delta_{qi} d_dr[q,j]) + c_q delta_{qi} delta_{qj} ]
            Ke = (d_dr.T * (wr * a_v)) @ d_dr
            Ke += (d_dr.T * (wr * b_v)) + (d_dr.T * (wr * b_v)).T
            Ke += np.diag(wr * c_v)

            i0 = e * self.p
            idx = np.arange(i0, i0 + p1)
            rr, cc = np.meshgrid(idx, idx, indexing="ij")
            rows.append(rr.ravel())
            cols.append(cc.ravel())
            vals.append(Ke.ravel())

            if s0_fn is not None:
                s0_v = np.broadcast_to(s0_fn(re, te), (p1,))
                rhs[idx] += wr * s0_v
            if s1_fn is not None:
                s1_v = np.broadcast_to(s1_fn(re, te), (p1,))
                rhs[idx] += d_dr.T @ (wr * s1_v)

        K = sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
        K = 0.5 * (K + K.T)
        return K, rhs

    def assemble_2comp(self, A_fn, B_fn, C_fn, M_fn=None):
        """Assemble 2-component coupled system (f, g) with DOF ordering [f_0, g_0, f_1, g_1, ...]:
           E2 = (1/2) int [ y'^T A y' + 2 y'^T B y + y^T C y ] dr
           T  = (1/2) int [ ydot^T M ydot ] dr  (if M_fn is provided)
        A_fn(r, t), B_fn(r, t), C_fn(r, t) each return array of shape (2, 2, len(r)).
        M_fn(r, t) returns array of shape (2, len(r)) for diagonal M_loc.
        Returns (H, M) as sparse symmetric CSR matrices of shape (2*n_nodes, 2*n_nodes).
        """
        n = self.n_nodes
        p1 = self.p + 1
        D = self.D
        w = self.w
        h_rows, h_cols, h_vals = [], [], []
        m_diag = np.zeros(2 * n) if M_fn is not None else None

        for e in range(self.Ne):
            te = self.elem_t[e]
            re = np.exp(te)
            dt = self.elem_dt[e]
            jac_r = 0.5 * dt * re
            d_dr = (2.0 / (dt * re))[:, None] * D
            wr = w * jac_r

            A = A_fn(re, te)  # (2, 2, p1)
            B = B_fn(re, te)  # (2, 2, p1)
            C = C_fn(re, te)  # (2, 2, p1)

            i0 = e * self.p
            node_idx = np.arange(i0, i0 + p1)
            # Element matrix of shape (2*p1, 2*p1) with interleaved [f_0, g_0, f_1, g_1, ...]
            He = np.zeros((2 * p1, 2 * p1))
            for a_c in range(2):
                for b_c in range(2):
                    # y'_a A_{ab} y'_b
                    blk = (d_dr.T * (wr * A[a_c, b_c])) @ d_dr
                    # y'_a B_{ab} y_b + y_a B_{ba} y'_b
                    blk += d_dr.T * (wr * B[a_c, b_c])[None, :]
                    blk += (wr * B[b_c, a_c])[:, None] * d_dr
                    # y_a C_{ab} y_b
                    blk[np.arange(p1), np.arange(p1)] += wr * C[a_c, b_c]
                    He[a_c::2, b_c::2] += blk

            dofs = np.empty(2 * p1, dtype=int)
            dofs[0::2] = 2 * node_idx
            dofs[1::2] = 2 * node_idx + 1
            rr, cc = np.meshgrid(dofs, dofs, indexing="ij")
            h_rows.append(rr.ravel())
            h_cols.append(cc.ravel())
            h_vals.append(He.ravel())

            if M_fn is not None:
                Mv = M_fn(re, te)  # (2, p1)
                m_diag[2 * node_idx] += wr * Mv[0]
                m_diag[2 * node_idx + 1] += wr * Mv[1]

        H = sps.csr_matrix((np.concatenate(h_vals), (np.concatenate(h_rows), np.concatenate(h_cols))),
                           shape=(2 * n, 2 * n))
        H = 0.5 * (H + H.T)
        M = sps.diags(m_diag, format="csr") if M_fn is not None else None
        return H, M

    def eval_and_deriv(self, u_nodes):
        """Given nodal values u_nodes (n_nodes,), return (elem_r, elem_t, elem_u, elem_du_dr, elem_wr)
        evaluated at all GLL quadrature nodes of all elements."""
        p1 = self.p + 1
        D = self.D
        w = self.w
        r_all = np.empty((self.Ne, p1))
        t_all = np.empty((self.Ne, p1))
        u_all = np.empty((self.Ne, p1))
        du_all = np.empty((self.Ne, p1))
        wr_all = np.empty((self.Ne, p1))
        for e in range(self.Ne):
            te = self.elem_t[e]
            re = np.exp(te)
            dt = self.elem_dt[e]
            i0 = e * self.p
            ue = u_nodes[i0:i0 + p1]
            r_all[e] = re
            t_all[e] = te
            u_all[e] = ue
            du_all[e] = (2.0 / (dt * re)) * (D @ ue)
            wr_all[e] = w * (0.5 * dt * re)
        return r_all.ravel(), t_all.ravel(), u_all.ravel(), du_all.ravel(), wr_all.ravel()

    def sturm_count(self, H_sub, M_sub, shift=0.0):
        """Exact inertia (number of eigenvalues < shift) of H_sub - shift * M_sub via sparse/banded LDL^T."""
        A = (H_sub - shift * M_sub).toarray() if sps.issparse(H_sub) else (H_sub - shift * M_sub)
        # Diagonal equilibration for numerical conditioning
        d = np.sqrt(np.maximum(np.abs(np.diag(A)), 1e-300))
        As = A / d[:, None] / d[None, :]
        # Exact LDL^T via Bunch-Kaufman (scipy.linalg.ldl) — exact Sylvester inertia!
        lu, D_blk, _ = sla.ldl(As, lower=True, hermitian=True)
        # Count negative eigenvalues of block-diagonal D_blk (1x1 and 2x2 blocks)
        n = D_blk.shape[0]
        nneg = 0
        i = 0
        while i < n:
            if i + 1 < n and abs(D_blk[i + 1, i]) > 0.0:
                # 2x2 symmetric block
                a11, a12, a22 = D_blk[i, i], D_blk[i + 1, i], D_blk[i + 1, i + 1]
                tr = a11 + a22
                det = a11 * a22 - a12 * a12
                if det < 0:
                    nneg += 1
                elif tr < 0:
                    nneg += 2
                i += 2
            else:
                if D_blk[i, i] < 0.0:
                    nneg += 1
                i += 1
        return nneg
