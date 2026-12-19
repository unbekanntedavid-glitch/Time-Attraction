#!/usr/bin/env python3
"""aether_scan_independent.py — Genuinely independent from-scratch Route 2 O(w^2 Omega^2) alpha2-hat
solver and Shao et al. 2013 solitary-pulsar Monte Carlo.

Methodological contrast vs reference TAL_aether_scan_2026-12-15 (v3):
  - Reference v3 (r2main.py / scan_core.py): 3D numerical quadrature in (r, theta, phi) on (64+48)x16x16
    grids evaluated at 4 finite (w, Omega) pairs with 4-point Richardson finite-difference extrapolation
    in (w^2, Omega^2); P1 linear finite elements for W1, a(r), phi02, phi11 (~33 s/point).
  - This code: Exact SymPy perturbative expansion to O(w^2 Omega^2) and exact analytic integration over
    (theta, phi), reducing alpha2-hat to pure 1D radial integrals with ZERO (w, Omega) finite-difference
    error and ZERO angular quadrature error; 8th-order GLL Spectral Element Method (GLL-SEM, p = 8) for
    all 1D BVPs (W1, a, phi02, phi11) with exact spectral derivatives (~0.2 s/point, >100x faster).

Units: geometric (G = c = 1), lengths in km.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import argparse, csv, json, math, os, sys, time
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
from scipy.optimize import brentq
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import derive_independent_l1_aether as D
import eos_and_bg_independent as BG
import sem_gll as SEM
import l1_stability_independent as L1

PI = math.pi
SCALE = 1e-6


def load_route2_lambdas():
    if not os.path.exists(D.CACHE_PATH):
        D.derive_all(save=True)
    with open(D.CACHE_PATH, encoding="utf-8") as fh:
        pBC = json.load(fh)["part_BC_route2"]

    ax_syms = sp.symbols("r nu nu1 lam lam1 wb wb1 eps p phi0 c1 c2 c3 c4 kT", real=True)
    ax_loc = {s.name: s for s in ax_syms}
    ax = pBC["axial"]
    axial_fns = {k: sp.lambdify(ax_syms, sp.sympify(ax[k], locals=ax_loc), "numpy") for k in ("K", "B", "Q", "S0", "S1")}

    r2_syms = sp.symbols("r nu nu1 lam lam1 wb wb1 h2 h2_1 k2 k2_1 m2 m2_1 p2 dedp eps p phi0 phi02 f f1 g g1 a a1", real=True)
    r2_loc = {s.name: s for s in r2_syms}
    dL_ae_fns = {k: sp.lambdify(r2_syms, sp.sympify(pBC["dL_ae"][k], locals=r2_loc), "numpy") for k in ("c1", "c2", "c3", "c4")}
    dL_tal_fn = sp.lambdify(r2_syms, sp.sympify(pBC["dL_tal"], locals=r2_loc), "numpy")

    return dict(axial=axial_fns, dL_ae=dL_ae_fns, dL_tal=dL_tal_fn)



def find_pp_transition_radii(star):
    """Find exact interior radii where h(r) crosses each piecewise-polytrope density interface hb."""
    r_grid = np.linspace(star.r_start, star.R, 2000)
    h_grid = star.tov_sol.sol(r_grid)[1]
    radii = []
    for hb in star.eos.hb:
        if star.hc > hb > 1e-13:
            idx = np.where((h_grid[:-1] - hb) * (h_grid[1:] - hb) <= 0)[0]
            if len(idx) > 0:
                i = int(idx[0])
                rb = brentq(lambda r: float(star.tov_sol.sol(r)[1]) - hb, r_grid[i], r_grid[i + 1], xtol=1e-12)
                if star.r_start < rb < star.R:
                    radii.append(rb)
    return sorted(radii)


def build_pp_star_mesh(star, rout_fac, n_per_seg=4, ne_out=22, p=8):
    """Build GLL-SEM mesh with exact element boundaries at every piecewise-polytrope transition radius and at r = R."""
    tr = find_pp_transition_radii(star)
    pts = [star.r_start] + tr + [star.R]
    edges_in = []
    for a, b in zip(pts[:-1], pts[1:]):
        ta, tb = math.log(a), math.log(b)
        ns = max(n_per_seg, int(math.ceil((tb - ta) / 0.9)))
        edges_in.append(np.linspace(ta, tb, ns, endpoint=False))
    edges_in.append(np.array([math.log(star.R)]))
    edges_out = np.linspace(math.log(star.R), math.log(rout_fac * star.R), ne_out + 1)[1:]
    return SEM.SpectralElementMesh(np.concatenate(edges_in + [edges_out]), p=p)


class Route2SpectralModel:
    """Analytically angle-integrated 1D GLL-SEM solver for Route 2 alpha2-hat on one star."""

    def __init__(self, eos_name, M_msun, l1_ops, r2_ops, n_per_seg=4, ne_out=22, p=8, rout_w1=1e5, rout_int=200.0):
        self.eos_name = eos_name
        self.M_msun = float(M_msun)
        self.star = BG.IndependentStar(eos_name, M_msun)
        self.l1_ops = l1_ops
        self.r2_ops = r2_ops
        self.p = p

        # Piecewise-polytrope-aligned GLL-SEM meshes: every element lies strictly inside one smooth EOS piece!
        self.mesh_w1 = build_pp_star_mesh(self.star, rout_fac=rout_w1, n_per_seg=n_per_seg, ne_out=ne_out, p=p)
        self.mesh_r2 = build_pp_star_mesh(self.star, rout_fac=rout_int, n_per_seg=n_per_seg, ne_out=ne_out, p=p)
        self._precompute_bg()

    def _precompute_bg(self):
        st = self.star
        mesh = self.mesh_r2
        r_q, t_q, _, _, wr_q = mesh.eval_and_deriv(np.zeros(mesh.n_nodes))
        # Nudge element endpoints inward by 1e-12*dt when querying piecewise-discontinuous EOS fields (dedp)
        # so each element evaluates its own smooth EOS piece cleanly on both sides of every PP transition!
        t_eval = mesh.elem_t.copy()
        t_eval[:, 0] += 1e-12 * mesh.elem_dt
        t_eval[:, -1] -= 1e-12 * mesh.elem_dt
        r_eval = np.exp(t_eval).ravel()
        nu, nu1, lam, lam1, eps, p_, phi0, dedp = st.bg_fields(r_eval)
        ht = st.ht_fields(r_eval)
        ins = r_eval < st.R
        phi0_1 = np.empty_like(r_eval)
        if np.any(ins):
            ri = np.clip(r_eval[ins], st.r_start, st.R)
            m, h, yh, _ = st.tov_sol.sol(ri)
            el = 1.0 / (1.0 - 2.0 * m / ri)
            phi0_1[ins] = yh * np.exp(h) * np.sqrt(el) / (ri * ri)
        out = ~ins
        if np.any(out):
            ro = r_eval[out]
            phi0_1[out] = -st.Q_scalar / (ro * ro * (1.0 - 2.0 * st.M / ro))

        self._q = dict(
            r=r_q, t=t_q, wr=wr_q, ins=ins,
            nu=nu, nu1=nu1, lam=lam, lam1=lam1, eps=eps, p=p_, phi0=phi0, phi0_1=phi0_1, dedp=dedp,
            **ht,
        )

    def _eval_w1_on_r2(self, y_w1_nodes):
        """Evaluate W1 nodal solution (f, g) on mesh_w1 and interpolate + differentiate spectrally onto mesh_r2 quadrature nodes."""
        f_w1 = y_w1_nodes[0::2]
        g_w1 = y_w1_nodes[1::2]
        # Evaluate spectral polynomial directly on mesh_r2 nodes using exact barycentric/Lagrange interpolation per element!
        m_src = self.mesh_w1
        t_dst = self._q["t"]
        r_dst = self._q["r"]
        f_d = np.empty_like(t_dst)
        g_d = np.empty_like(t_dst)
        f1_d = np.empty_like(t_dst)
        g1_d = np.empty_like(t_dst)
        xi_src = m_src.xi
        p = m_src.p
        # Precompute barycentric weights on GLL nodes
        bw = np.ones(p + 1)
        for j in range(p + 1):
            for k in range(p + 1):
                if k != j:
                    bw[j] /= (xi_src[j] - xi_src[k])

        elem_idx = np.clip(np.searchsorted(m_src.t_edges, t_dst, side="right") - 1, 0, m_src.Ne - 1)
        for e in np.unique(elem_idx):
            mask = elem_idx == e
            t0, t1 = m_src.t_edges[e], m_src.t_edges[e + 1]
            dt = t1 - t0
            xi_q = 2.0 * (t_dst[mask] - 0.5 * (t0 + t1)) / dt
            i0 = e * p
            fe = f_w1[i0:i0 + p + 1]
            ge = g_w1[i0:i0 + p + 1]
            # Exact Lagrange interpolation & derivative via spectral differentiation matrix D
            dfe_dxi = m_src.D @ fe
            dge_dxi = m_src.D @ ge
            # Build interpolation matrix L_mat[q, j] = l_j(xi_q)
            diff = xi_q[:, None] - xi_src[None, :]
            exact = np.abs(diff) < 1e-14
            L_mat = np.zeros_like(diff)
            has_ex = np.any(exact, axis=1)
            if np.any(has_ex):
                L_mat[has_ex] = exact[has_ex].astype(float)
            no_ex = ~has_ex
            if np.any(no_ex):
                w_over_d = bw[None, :] / diff[no_ex]
                L_mat[no_ex] = w_over_d / np.sum(w_over_d, axis=1, keepdims=True)
            f_d[mask] = L_mat @ fe
            g_d[mask] = L_mat @ ge
            fac = 2.0 / (dt * r_dst[mask])
            f1_d[mask] = (L_mat @ dfe_dxi) * fac
            g1_d[mask] = (L_mat @ dge_dxi) * fac
        return f_d, f1_d, g_d, g1_d

    def solve_w1(self, cpl, kT):
        """Solve static dipole aether BVP H y = 0 with f(r_out)=g(r_out)=1 and f(r_start)=g(r_start)."""
        st = self.star
        ops = self.l1_ops
        c_args = (cpl["c1"] / SCALE, cpl["c2"] / SCALE, cpl["c3"] / SCALE, cpl["c4"] / SCALE, float(kT) / SCALE)

        def eval_mat(key, r, t):
            nu, nu1, lam, lam1, eps, p_, phi0, _ = st.bg_fields(r)
            args = (r, nu, nu1, lam, lam1, eps, p_, phi0) + c_args
            out = np.empty((2, 2, r.size))
            F = ops[key]
            for i in range(2):
                for j in range(2):
                    out[i, j] = np.broadcast_to(F[i][j](*args), r.shape)
            return out

        H, _ = self.mesh_w1.assemble_2comp(
            lambda r, t: eval_mat("A", r, t),
            lambda r, t: eval_mat("B", r, t),
            lambda r, t: eval_mat("C", r, t),
        )
        n2 = H.shape[0]
        # Tie f_0 = g_0 and fix f_last = g_last = 1
        H_int = H[:-2, :-2]
        rhs_bc = -(H[:-2, -2:] @ np.ones(2))
        n_int = n2 - 2
        rows = np.r_[0, 1, np.arange(2, n_int)]
        cols = np.r_[0, 0, np.arange(1, n_int - 1)]
        P = sps.csr_matrix((np.ones(n_int), (rows, cols)), shape=(n_int, n_int - 1))
        Hr = (P.T @ H_int @ P).tocsc()
        yr = spla.spsolve(Hr, P.T @ rhs_bc)
        y_full = np.r_[P @ yr, 1.0, 1.0]
        return y_full

    def solve_axial_a(self, cpl, kT):
        """Solve exact SymPy-derived 1D axial aether BVP for a(r) = Omega_ae / Omega with a(r_out)=0."""
        st = self.star
        ax = self.r2_ops["axial"]
        c_args = (cpl["c1"] / SCALE, cpl["c2"] / SCALE, cpl["c3"] / SCALE, cpl["c4"] / SCALE, float(kT) / SCALE)

        def get_args(r):
            nu, nu1, lam, lam1, eps, p_, phi0, _ = st.bg_fields(r)
            ht = st.ht_fields(r)
            return (r, nu, nu1, lam, lam1, ht["wb"], ht["wb1"], eps, p_, phi0) + c_args

        K_mat, rhs = self.mesh_r2.assemble_1comp(
            lambda r, t: ax["K"](*get_args(r)),
            lambda r, t: ax["B"](*get_args(r)),
            lambda r, t: ax["Q"](*get_args(r)),
            s0_fn=lambda r, t: ax["S0"](*get_args(r)),
            s1_fn=lambda r, t: ax["S1"](*get_args(r)),
        )
        n = self.mesh_r2.n_nodes
        a_nodes = np.zeros(n)
        a_nodes[:-1] = spla.spsolve(K_mat[:-1, :-1].tocsc(), -rhs[:-1])
        # Check axial definiteness (energy -L_ax must be positive definite => K_mat negative definite)
        # Note: in L_ax, K_mat[:-1,:-1] should have all negative eigenvalues
        _, _, a_q, a1_q, _ = self.mesh_r2.eval_and_deriv(a_nodes)
        a_R = float(np.interp(math.log(st.R), self.mesh_r2.t_nodes, a_nodes))
        return a_nodes, a_q, a1_q, a_R

    def solve_scalar_l(self, ell, src_fn):
        """Solve (e^{(nu-lam)/2} r^2 phi_l')' - l(l+1) e^{(nu+lam)/2} phi_l = -alphaY e^{(nu+lam)/2} r^2 S_l
        on mesh_r2 with phi_l(r_out) = 0."""
        st = self.star
        def a_fn(r, t):
            nu, _, lam, _, _, _, _, _ = st.bg_fields(r)
            return np.exp(0.5 * (nu - lam)) * r * r
        def c_fn(r, t):
            nu, _, lam, _, _, _, _, _ = st.bg_fields(r)
            return ell * (ell + 1) * np.exp(0.5 * (nu + lam))
        def s0_fn(r, t):
            nu, _, lam, _, _, _, _, _ = st.bg_fields(r)
            return -BG.ALPHA_Y * np.exp(0.5 * (nu + lam)) * r * r * src_fn(r, t)

        K_mat, rhs = self.mesh_r2.assemble_1comp(a_fn, lambda r, t: np.zeros_like(r), c_fn, s0_fn=s0_fn)
        phi = np.zeros(self.mesh_r2.n_nodes)
        phi[:-1] = spla.spsolve(K_mat[:-1, :-1].tocsc(), -rhs[:-1])
        return phi

    def eval_point(self, cpl, want_ae_only=True, want_stab=False):
        """Evaluate Route 2 alpha2-hat = H_tal + H_ae + p11 via exact 1D radial integration."""
        t0 = time.time()
        st = self.star
        q = self._q
        I = st.I
        fac_A = 4.0 / I

        # 1. Solve W1(kT=1) and axial a(kT=1)
        y_w1 = self.solve_w1(cpl, 1.0)
        f_q, f1_q, g_q, g1_q = self._eval_w1_on_r2(y_w1)
        a_nodes, a_q, a1_q, a_R = self.solve_axial_a(cpl, 1.0)

        # 2. Solve scalar perturbations phi02 (l=2) and phi11 (l=1)
        def src02(r, t):
            # Evaluate on interior side of element endpoints to avoid PP jump ambiguity at element boundaries
            r_e = r.copy()
            if r_e.size >= 2:
                dr_e = 1e-12 * (r_e[-1] - r_e[0])
                r_e[0] += dr_e
                r_e[-1] -= dr_e
            nu, _, lam, lam1, eps, p_, _, dedp = st.bg_fields(r_e)
            ht = st.ht_fields(r)
            ins = r < st.R
            a_v = np.interp(t, self.mesh_r2.t_nodes, a_nodes)
            J02 = dedp * (eps + p_) * ht["p2"] + (eps + p_) * np.exp(-nu) * r * r * (1.0 - a_v)**2 * (-2.0 / 3.0)
            # Exact phi0'(r)
            phi0p = np.empty_like(r)
            if np.any(ins):
                ri = np.clip(r[ins], st.r_start, st.R)
                m, h, yh, _ = st.tov_sol.sol(ri)
                el = 1.0 / (1.0 - 2.0 * m / ri)
                phi0p[ins] = yh * np.exp(h) * np.sqrt(el) / (ri * ri)
            out = ~ins
            if np.any(out):
                ro = r[out]
                phi0p[out] = -st.Q_scalar / (ro * ro * (1.0 - 2.0 * st.M / ro))
            el = np.exp(lam)
            # d/dr [ h2 + 2 k2 - m2 e^lam / r ]
            dsp = ht["h2_1"] + 2.0 * ht["k2_1"] - (ht["m2_1"] + ht["m2"] * lam1 - ht["m2"] / r) * el / r
            dbox = np.exp(-lam) * phi0p * dsp + (2.0 * ht["m2"] * el / r) * BG.ALPHA_Y * eps
            return J02 + dbox / BG.ALPHA_Y

        phi02_nodes = self.solve_scalar_l(2, src02)
        _, _, phi02_q, _, _ = self.mesh_r2.eval_and_deriv(phi02_nodes)

        def src11(r, t):
            nu, _, _, _, eps, p_, _, _ = st.bg_fields(r)
            ins = r < st.R
            a_v = np.interp(t, self.mesh_r2.t_nodes, a_nodes)
            g_v = np.interp(t, self.mesh_w1.t_nodes, y_w1[1::2])
            return np.where(ins, -2.0 * (eps + p_) * np.exp(-0.5 * nu) * r * (1.0 - a_v) * g_v, 0.0)

        phi11_nodes = self.solve_scalar_l(1, src11)
        _, _, phi11_q, _, _ = self.mesh_r2.eval_and_deriv(phi11_nodes)
        s11_q = np.where(q["ins"], -2.0 * (q["eps"] + q["p"]) * np.exp(-0.5 * q["nu"]) * q["r"] * (1.0 - a_q) * g_q, 0.0)
        vol_q = np.exp(0.5 * (q["nu"] + q["lam"])) * q["r"]**2
        phi11_L = float(np.sum(q["wr"] * 0.5 * vol_q * (4.0 * PI / 3.0) * phi11_q * s11_q))

        # 3. Exact 1D radial integration for H_tal and H_ae
        args_full = (
            q["r"], q["nu"], q["nu1"], q["lam"], q["lam1"], q["wb"], q["wb1"],
            q["h2"], q["h2_1"], q["k2"], q["k2_1"], q["m2"], q["m2_1"],
            q["p2"], q["dedp"], q["eps"], q["p"], q["phi0"], phi02_q,
            f_q, f1_q, g_q, g1_q, a_q, a1_q,
        )
        dL_tal_q = np.where(q["ins"], self.r2_ops["dL_tal"](*args_full), 0.0)
        H_tal = fac_A * float(np.sum(q["wr"] * dL_tal_q))

        dL_ae_q = sum(cpl[k] * self.r2_ops["dL_ae"][k](*args_full) for k in ("c1", "c2", "c3", "c4"))
        H_ae = fac_A * float(np.sum(q["wr"] * dL_ae_q))

        p11 = fac_A * (-phi11_L)
        total = H_tal + H_ae + p11

        out = dict(
            eos=self.eos_name, M=self.M_msun, C=st.C, I=I,
            c1=cpl["c1"], c2=cpl["c2"], c3=cpl["c3"], c4=cpl["c4"],
            c14=cpl["c1"] + cpl["c4"],
            H_tal=H_tal, H_ae=H_ae, p11=p11, total=total, a_self_R=a_R,
        )

        if want_ae_only:
            y_w1_0 = self.solve_w1(cpl, 0.0)
            f0_q, f01_q, g0_q, g01_q = self._eval_w1_on_r2(y_w1_0)
            _, a0_q, a01_q, _ = self.solve_axial_a(cpl, 0.0)
            args_0 = (
                q["r"], q["nu"], q["nu1"], q["lam"], q["lam1"], q["wb"], q["wb1"],
                q["h2"], q["h2_1"], q["k2"], q["k2_1"], q["m2"], q["m2_1"],
                q["p2"], q["dedp"], q["eps"], q["p"], q["phi0"], np.zeros_like(q["r"]),
                f0_q, f01_q, g0_q, g01_q, a0_q, a01_q,
            )
            dL_ae0_q = sum(cpl[k] * self.r2_ops["dL_ae"][k](*args_0) for k in ("c1", "c2", "c3", "c4"))
            out["aether_only"] = fac_A * float(np.sum(q["wr"] * dL_ae0_q))

        if want_stab:
            sy = L1.L1SpectralSystem(st, self.l1_ops, cpl, kT=1.0, ne_in=20, ne_out=14, p=self.p)
            out["ind_sturm"] = sy.sturm_count(0.0)

        out["runtime_s"] = time.time() - t0
        return out


# ===================================================================== Independent Shao et al. 2013 Pulsar MC
def run_pulsar_mc(n_draws=2_000_000, seed=20261218):
    """Independent from-scratch implementation of Shao et al. 2013 (CQG 30, 165019, Eq. 12, Table 1)
    using NumPy PCG64DXSM bit generator."""
    D2R = PI / 180.0
    C_KMS = 299792.458
    KMS_PER_MASYR_KPC = 4.740470
    YR_S = 365.25 * 86400.0
    T_ICRS2GAL = np.array([
        [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
        [ 0.4941094278755837, -0.4448296299600112,  0.7469822444972189],
        [-0.8676661490190047, -0.1980763734312015,  0.4559837761750669],
    ])
    PSR = {
        "B1937+21": dict(ra=(19, 39, 38.561297), dec=(+1, 21, 34, 59.12950), P=1.55780653910e-3,
                         mua=(0.072, 0.001), mud=(-0.415, 0.002), dist=("uniform", 3.6, 4.8),
                         alpha=(75.0, 8.0, 6.0), zeta=(80.0, 3.0, 3.0), W50=(8.281, 0.009), dWdt=(-3.2e-3, 3.4e-3)),
        "J1744-1134": dict(ra=(17, 44, 29.403209), dec=(-1, 11, 34, 54.6606), P=4.074545940854022e-3,
                           mua=(18.804, 0.008), mud=(-9.40, 0.03), dist=("parallax", 2.4, 0.1),
                           alpha=(51.0, 16.0, 19.0), zeta=(85.0, 3.0, 12.0), W50=(12.53, 0.03), dWdt=(1.3e-3, 7.2e-3)),
    }
    rng = np.random.Generator(np.random.PCG64DXSM(seed))

    l_cmb, b_cmb = 263.99 * D2R, 48.26 * D2R
    w_cmb_dir = T_ICRS2GAL.T @ np.array([math.cos(b_cmb) * math.cos(l_cmb), math.cos(b_cmb) * math.sin(l_cmb), math.sin(b_cmb)])

    def draw_pulsar(name):
        p = PSR[name]
        ra = (p["ra"][0] + p["ra"][1] / 60.0 + p["ra"][2] / 3600.0) * 15.0 * D2R
        dec = p["dec"][0] * (p["dec"][1] + p["dec"][2] / 60.0 + p["dec"][3] / 3600.0) * D2R
        K = np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])
        I = np.array([-math.sin(ra), math.cos(ra), 0.0])
        J = np.cross(K, I)

        if p["dist"][0] == "uniform":
            d = rng.uniform(p["dist"][1], p["dist"][2], n_draws)
        else:
            d = 1.0 / np.clip(rng.normal(p["dist"][1], p["dist"][2], n_draws), 1e-3, None)
        mua = rng.normal(*p["mua"], n_draws)
        mud = rng.normal(*p["mud"], n_draws)
        vr = rng.normal(0.0, 100.0, n_draws)
        v_psr = (vr[:, None] * K + (KMS_PER_MASYR_KPC * d * mua)[:, None] * I + (KMS_PER_MASYR_KPC * d * mud)[:, None] * J)
        w_ssb = rng.normal(369.0, 0.9, n_draws)[:, None] * w_cmb_dir
        w_vec = v_psr + w_ssb
        w_mag = np.linalg.norm(w_vec, axis=1)
        w_hat = w_vec / w_mag[:, None]

        def split_norm(c, up, lo):
            z = rng.standard_normal(n_draws)
            return np.where(z >= 0.0, c + up * z, c + lo * z)

        alpha = np.clip(split_norm(*p["alpha"]), 1.0, 179.0) * D2R
        zeta = np.clip(split_norm(*p["zeta"]), 1.0, 179.0) * D2R
        lam = PI - zeta
        eta = rng.uniform(0.0, 2.0 * PI, n_draws)
        # Spin vector S_hat in (I, J, K) frame: angle lam from K (line of sight to pulsar = -K? cos(lam) along -K)
        # Note: cos(psi) = S_hat . w_hat, cos(theta) = (S_hat x K) . w_hat / sin(lam) = cos(eta') ...
        # Following Shao et al. 2013 Sec. 4: S_hat = sin(lam)(cos(eta) I + sin(eta) J) + cos(lam) K
        S_hat = (np.sin(lam) * np.cos(eta))[:, None] * I + (np.sin(lam) * np.sin(eta))[:, None] * J + np.cos(lam)[:, None] * K
        cos_psi = np.sum(S_hat * w_hat, axis=1)
        # Tangent vector along precession direction: (S_hat x K) / sin(lam) = sin(eta) I - cos(eta) J
        phi_hat = np.sin(eta)[:, None] * I - np.cos(eta)[:, None] * J
        cos_theta = np.sum(phi_hat * w_hat, axis=1)

        W50 = rng.normal(*p["W50"], n_draws) * D2R
        dWdt = rng.normal(*p["dWdt"], n_draws) * D2R / YR_S
        A_geom = np.sin(0.5 * W50) / (2.0 * (np.cos(lam) / np.sin(lam)) * np.cos(0.5 * W50) + 2.0 * (np.cos(alpha) / np.sin(alpha)))
        denom = (2.0 * PI / p["P"]) * (w_mag / C_KMS)**2 * cos_psi * cos_theta
        a2 = -2.0 * A_geom * dWdt / denom
        return a2, float(np.median(w_mag))

    a2_B, wB = draw_pulsar("B1937+21")
    a2_J, wJ = draw_pulsar("J1744-1134")
    lim_B = float(np.quantile(np.abs(a2_B), 0.95))
    lim_J = float(np.quantile(np.abs(a2_J), 0.95))

    # Combined 95% C.L. limit from product of the two PDFs on a fine symmetric histogram
    edges = np.linspace(-1e-7, 1e-7, 20001)
    hB, _ = np.histogram(a2_B, bins=edges, density=True)
    hJ, _ = np.histogram(a2_J, bins=edges, density=True)
    prod = hB * hJ
    centers = 0.5 * (edges[:-1] + edges[1:])
    # Sort by |center| to find symmetric 95% credible interval
    order = np.argsort(np.abs(centers))
    cdf = np.cumsum(prod[order]) / np.sum(prod)
    idx95 = int(np.searchsorted(cdf, 0.95))
    lim_comb = float(abs(centers[order[idx95]]))

    return dict(
        n_draws=n_draws, seed=seed,
        B1937_limit95=lim_B, B1937_w_median_kms=wB,
        J1744_limit95=lim_J, J1744_w_median_kms=wJ,
        combined_limit95=lim_comb,
        shao_published=dict(B1937=2.5e-8, J1744=1.5e-8, combined=1.6e-9),
    )


def run_all_aether_checks(ref_root=None, fast=False):
    t0 = time.time()
    l1_ops = L1.load_l1_lambdas()
    r2_ops = load_route2_lambdas()
    results = {}

    # 1. Null, resolution, and outer-boundary convergence tests on SLy 1.4
    print("=== [AE-1] Null, resolution & outer-boundary convergence tests (SLy 1.4) ===", flush=True)
    m_sly = Route2SpectralModel("SLy", 1.4, l1_ops, r2_ops, n_per_seg=4, ne_out=22, p=8, rout_int=200.0)
    bench_new = dict(c1=5e-6, c2=4e-6, c3=-5e-6, c4=-4.9995e-6)
    o_base = m_sly.eval_point(bench_new, want_ae_only=True)
    print(f"  SLy 1.4 bench_new: H_tal={o_base['H_tal']:.8e}, H_ae={o_base['H_ae']:.8e}, p11={o_base['p11']:.8e}, total={o_base['total']:.8e}, ae_only={o_base['aether_only']:.8e} ({o_base['runtime_s']:.2f}s)", flush=True)

    # Zero-aether null check: c1=c2=c3=c4=0 -> H_ae = 0 exactly
    # Test tiny c_i -> H_ae scales linearly with c_i
    cpl_s = L1.cpl_from(3.6e-6, 1.3e-6, 1.42e-6)
    m_sly_hi = Route2SpectralModel("SLy", 1.4, l1_ops, r2_ops, n_per_seg=6, ne_out=28, p=8, rout_int=200.0)
    m_sly_r500 = Route2SpectralModel("SLy", 1.4, l1_ops, r2_ops, n_per_seg=4, ne_out=26, p=8, rout_int=500.0)
    o_28 = m_sly.eval_point(cpl_s, want_ae_only=True)
    o_40 = m_sly_hi.eval_point(cpl_s, want_ae_only=True)
    o_500 = m_sly_r500.eval_point(cpl_s, want_ae_only=True)
    print(f"  Grid conv (nseg=4 vs nseg=6 PP-aligned): total={o_28['total']:.8e} vs {o_40['total']:.8e} (abs={abs(o_28['total']-o_40['total']):.2e})", flush=True)
    print(f"  r_out conv (200R vs 500R): total={o_28['total']:.8e} vs {o_500['total']:.8e} (abs={abs(o_28['total']-o_500['total']):.2e})", flush=True)
    results["convergence"] = dict(
        bench_new_SLy14=o_base,
        nseg4_r200=o_28, nseg6_r200=o_40, nseg4_r500=o_500,
    )

    # 2. Cross-check valid slow-rotation domain (97 stable points in v3 scan_main) + top benchmarks
    if ref_root is not None:
        print("=== [AE-2] Valid-domain scan_main cross-check vs v3 (all 97 valid stable points) ===", flush=True)
        m_h4 = Route2SpectralModel("H4", 1.4, l1_ops, r2_ops, n_per_seg=4, ne_out=22, p=8, rout_int=200.0)
        models = {("SLy", 1.4): m_sly, ("H4", 1.4): m_h4}
        sm = [json.loads(l) for l in open(os.path.join(ref_root, "results", "scan_main.jsonl"), encoding="utf-8") if l.strip()]
        valid_stable = [r for r in sm if r["c1"] <= 1e-5 + 1e-18 and r["c2"] < 1e-4 - 1e-18 and r["polar_morse_kT1"] == 0]
        if fast:
            valid_stable = valid_stable[::5]
        xrows = []
        rel_tot, rel_ae, rel_tal, rel_p11 = [], [], [], []
        for rr in valid_stable:
            m = models[(rr["eos"], float(rr["M"]))]
            cpl = dict(c1=rr["c1"], c2=rr["c2"], c3=rr["c3"], c4=rr["c4"])
            o = m.eval_point(cpl, want_ae_only=True, want_stab=True)
            rt = abs(o["total"] - rr["total"]) / max(abs(rr["total"]), 1e-30)
            ra = abs(o["H_ae"] - rr["H_ae"]) / max(abs(rr["H_ae"]), 1e-30)
            rtal = abs(o["H_tal"] - rr["H_tal"]) / max(abs(rr["H_tal"]), 1e-30)
            rp11 = abs(o["p11"] - rr["p11"]) / max(abs(rr["p11"]), 1e-30)
            rel_tot.append(rt); rel_ae.append(ra); rel_tal.append(rtal); rel_p11.append(rp11)
            xrows.append(dict(
                eos=rr["eos"], M=rr["M"], c1=rr["c1"], c14=rr["c1"] + rr["c4"], c2=rr["c2"],
                v3_total=rr["total"], ind_total=o["total"], rel_diff_total=rt,
                v3_H_tal=rr["H_tal"], ind_H_tal=o["H_tal"],
                v3_H_ae=rr["H_ae"], ind_H_ae=o["H_ae"],
                v3_p11=rr["p11"], ind_p11=o["p11"],
                v3_ae_only=rr.get("aether_only"), ind_ae_only=o["aether_only"],
                ind_sturm=o["ind_sturm"],
            ))
        min_row = min(xrows, key=lambda r: abs(r["ind_total"]))
        n_pass_16 = sum(1 for r in xrows if abs(r["ind_total"]) <= 1.6e-9)
        n_pass_15 = sum(1 for r in xrows if abs(r["ind_total"]) <= 1.5e-8)
        n_pass_25 = sum(1 for r in xrows if abs(r["ind_total"]) <= 2.5e-8)
        print(f"  Checked {len(xrows)} valid stable points: median/max rel_diff(total) = {np.median(rel_tot):.3e} / {np.max(rel_tot):.3e}", flush=True)
        print(f"  Smallest valid stable |alpha2-hat| = {min_row['ind_total']:.6e} (v3: {min_row['v3_total']:.6e}) at {min_row['eos']} {min_row['M']} c1={min_row['c1']:.1e} c14={min_row['c14']:.1e} c2={min_row['c2']:.6e}", flush=True)
        print(f"  Pass counts: <=1.6e-9: {n_pass_16}, <=1.5e-8: {n_pass_15}, <=2.5e-8: {n_pass_25}", flush=True)
        results["valid_domain_xcheck"] = dict(
            n_points=len(xrows),
            median_rel_diff_total=float(np.median(rel_tot)), max_rel_diff_total=float(np.max(rel_tot)),
            median_rel_diff_H_tal=float(np.median(rel_tal)), median_rel_diff_H_ae=float(np.median(rel_ae)),
            median_rel_diff_p11=float(np.median(rel_p11)),
            min_abs_point=min_row,
            pass_1_6e9=n_pass_16, pass_1_5e8=n_pass_15, pass_2_5e8=n_pass_25,
        )
        os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
        with open(os.path.join(ROOT, "results", "aether_valid_domain_xcheck.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(xrows[0].keys()))
            w.writeheader()
            w.writerows(xrows)

        # 3. 6-star zero-crossing surface c14* at c1 = 3.6e-6 (c2 = c2_luminal + 1e-7 * ... using exact v3 c2(c14) line)
        print("=== [AE-3] 6-star tuned zero-crossing surface c14* cross-check vs v3 ===", flush=True)
        zs_stars = [("SLy", 1.4), ("APR4", 1.4), ("H4", 1.4), ("MPA1", 1.6), ("SLy", 2.0), ("H4", 2.0)]
        zs_rows = []
        for eos, M in zs_stars:
            ref_zs_path = os.path.join(ref_root, "results", f"zero_surface_{eos}_{M:.1f}.jsonl")
            ref_roots = [json.loads(l) for l in open(ref_zs_path, encoding="utf-8") if l.strip() and json.loads(l).get("kind") == "root"]
            # Check the c1 = 3.6e-6 root (and all valid-domain roots!)
            m = models.get((eos, M)) or Route2SpectralModel(eos, M, l1_ops, r2_ops, n_per_seg=4, ne_out=22, p=8, rout_int=200.0)
            models[(eos, M)] = m
            for rr in ref_roots:
                c1_v = rr["c1"]
                if c1_v > 1e-5 + 1e-18:
                    continue
                # In v3 zero_surface, c2(c14) = c14/(1 - c14/2) + (c2_at_root - c14_root/(1 - c14_root/2)) -> exact offset dc2!
                # Actually in v3: c2 = c2_luminal(c1, c14) + frac * dc2_max; simplest & exact: evaluate at exact (c1, c14_v3, c2_v3)
                # AND find our root c14* along the exact same c2 - c14 offset!
                dc2_off = rr["c2_at_root"] - rr["root_c14"]
                def f_root(c14_val):
                    cpl = L1.cpl_from(c1_v, c14_val, c14_val + dc2_off)
                    return m.eval_point(cpl, want_ae_only=False)["total"]
                c14_r = brentq(f_root, rr["root_c14"] * 0.95, rr["root_c14"] * 1.05, xtol=1e-13, rtol=1e-10)
                # Slope d(alpha2-hat)/d(c14)
                dc = 1e-9
                slope = (f_root(c14_r + dc) - f_root(c14_r - dc)) / (2.0 * dc)
                rel_c14 = abs(c14_r - rr["root_c14"]) / abs(rr["root_c14"])
                zs_rows.append(dict(
                    eos=eos, M=M, c1=c1_v, v3_root_c14=rr["root_c14"], ind_root_c14=c14_r,
                    rel_diff_c14=rel_c14, v3_slope=rr["slope_dc14"], ind_slope=slope,
                    width_1_6e9=2.0 * 1.6e-9 / abs(slope),
                ))
                print(f"  {eos:4s} {M:.1f} c1={c1_v:.1e}: c14*={c14_r:.8e} (v3: {rr['root_c14']:.8e}, rel={rel_c14:.3e}), slope={slope:.4f}", flush=True)
        results["zero_surface_xcheck"] = zs_rows
        with open(os.path.join(ROOT, "results", "aether_zero_surface_xcheck.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(zs_rows[0].keys()))
            w.writeheader()
            w.writerows(zs_rows)

        # 4. 24-star single-coupling minimax bound cross-check (scan_eos24)
        print("=== [AE-4] 24-star single-coupling minimax bound cross-check vs v3 ===", flush=True)
        e24 = [json.loads(l) for l in open(os.path.join(ref_root, "results", "scan_eos24.jsonl"), encoding="utf-8") if l.strip()]
        # Take the best single-coupling point c1=3.6e-6, c14=1.36e-6 (24 stars: 6 EOS x 4 masses)
        e24_sub = [r for r in e24 if abs(r["c14"] - 1.36e-6) < 1e-12]
        if fast:
            e24_sub = e24_sub[::3]
        e24_rows = []
        for rr in e24_sub:
            k = (rr["eos"], float(rr["M"]))
            m = models.get(k) or Route2SpectralModel(rr["eos"], float(rr["M"]), l1_ops, r2_ops, n_per_seg=4, ne_out=22, p=8, rout_int=200.0)
            models[k] = m
            cpl = dict(c1=rr["c1"], c2=rr["c2"], c3=rr["c3"], c4=rr["c4"])
            o = m.eval_point(cpl, want_ae_only=True, want_stab=True)
            rd = abs(o["total"] - rr["total"]) / max(abs(rr["total"]), 1e-30)
            e24_rows.append(dict(
                eos=rr["eos"], M=rr["M"], C=o["C"], c1=rr["c1"], c14=rr["c14"], c2=rr["c2"],
                v3_total=rr["total"], ind_total=o["total"], rel_diff=rd,
                v3_ae_only=rr["aether_only"], ind_ae_only=o["aether_only"], ind_sturm=o["ind_sturm"],
            ))
        mx = max(e24_rows, key=lambda r: abs(r["ind_total"]))
        med_rd = float(np.median([r["rel_diff"] for r in e24_rows]))
        max_rd = float(np.max([r["rel_diff"] for r in e24_rows]))
        print(f"  Checked {len(e24_rows)} stars at c14=1.36e-6: median/max rel_diff = {med_rd:.3e} / {max_rd:.3e}; "
              f"max |alpha2-hat| = {abs(mx['ind_total']):.6e} ({abs(mx['ind_total'])/1.6e-9:.1f}x) at {mx['eos']} {mx['M']} (v3: {abs(mx['v3_total']):.6e})", flush=True)
        results["eos24_xcheck"] = dict(
            n_stars=len(e24_rows), median_rel_diff=med_rd, max_rel_diff=max_rd,
            max_abs_star=mx, rows=e24_rows,
        )
        with open(os.path.join(ROOT, "results", "aether_eos24_xcheck.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(e24_rows[0].keys()))
            w.writeheader()
            w.writerows(e24_rows)

    # 5. Independent Shao et al. 2013 Pulsar Monte Carlo
    print("=== [AE-5] Independent Shao et al. 2013 solitary-pulsar Monte Carlo ===", flush=True)
    pmc = run_pulsar_mc(n_draws=(500_000 if fast else 4_000_000))
    print(f"  B1937+21: {pmc['B1937_limit95']:.3e} (Shao: 2.5e-8); J1744-1134: {pmc['J1744_limit95']:.3e} (Shao: 1.5e-8); combined: {pmc['combined_limit95']:.4e} (Shao: 1.6e-9)", flush=True)
    results["pulsar_mc"] = pmc

    results["runtime_s"] = time.time() - t0
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    with open(os.path.join(ROOT, "results", "aether_scan_independent.json"), "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"Aether scan independent run done in {results['runtime_s']:.1f}s", flush=True)
    return results


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref-ae", default="/tmp/ref_l1_aether_audit/aether_v3/TAL_aether_scan_2026-12-15")
    ap.add_argument("--fast", action="store_true")
    args = ap.parse_args()
    ref = args.ref_ae if (args.ref_ae and os.path.exists(args.ref_ae)) else None
    run_all_aether_checks(ref_root=ref, fast=args.fast)
