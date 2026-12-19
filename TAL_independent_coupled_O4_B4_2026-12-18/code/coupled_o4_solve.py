"""coupled_o4_solve.py
Independent TAL-coupled O(Omega^4) B4 and k4 solver.
Numerical method: fixed-grid, EOS-kink-aligned 4th-order Hermite-Simpson (Lobatto IIIA)
sparse linear BVP solver on segmented log-r intervals, with exact Schwarzschild Q_l
Robin boundary conditions for scalar harmonics and exact polarization of the
SymPy-derived covariant Lagrangian densities (b4v2_*.pkl + sc4_*.pkl).

Completely independent of o4_route3.py (which uses quintic B-spline Galerkin FEM).
"""
import os
os.environ.setdefault('HT4_RSTART', '2e-3')
import sys, pickle, json, time, math
import numpy as np
import sympy as sp
import mpmath as mpm
import scipy.sparse as sps
import scipy.sparse.linalg as spl
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline, PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import ht4_solve as HS
import solve_ae10 as S10
import solve_ae01 as S01
from solve_ae10 import Background
from solve_ae01 import Drag
from b2_common import HT2TabSeg, BGF, LOW
from ht4tab import HT4Tab, NAMES as H4N
from b2v2_solve_sets import SETS
from ht4_cache import get_ht4_background

XTAL_DEFAULT = 3.73965680325e-6
ALLF_AE = BGF + H4N + LOW + ['a31', 'a33']
FLUID_NAMES = ['e0', 'P0', 'E1', 'E2']
ALLF_SC = BGF + H4N + LOW + ['a31', 'a33'] + FLUID_NAMES

def admix_couplings(mode, par=0.0, x=XTAL_DEFAULT):
    if mode == 'aether':
        return dict(x=0.0, c0=1.0, fr=0.0, kT=0.0, kS=0.0)
    if mode == 'tal':
        return dict(x=float(x), c0=1.0, fr=0.0, kT=1.0, kS=1.0)
    if mode == 'admix':
        ab = float(par)
        return dict(x=float(x), c0=(1.0 + ab) / (1.0 + 2.0 * ab), fr=ab / (1.0 + ab),
                    kT=1.0 / (1.0 + 2.0 * ab), kS=1.0 / (1.0 + ab))
    raise ValueError(f"Unknown mode: {mode}")

# ---- Symbolic compilation helpers (cached per session) ----
_SYM_CACHE = {}

def _to_syms(expr, all_names, resp_names):
    r = sp.Symbol('r', positive=True)
    rep = {}
    S = {}
    for nm in all_names + [x for x in resp_names if x not in all_names]:
        f = sp.Function(nm)(r)
        s0, s1, s2 = sp.symbols(f'{nm} {nm}_r {nm}_rr')
        rep[sp.Derivative(f, (r, 2))] = s2
        rep[sp.Derivative(f, r)] = s1
        S[nm] = (s0, s1, s2)
    e = expr.xreplace(rep).xreplace({sp.Function(nm)(r): S[nm][0] for nm in S})
    assert not e.atoms(sp.Derivative), f"Unreplaced derivatives: {e.atoms(sp.Derivative)}"
    sec = [nm for nm in S if S[nm][2] in e.free_symbols]
    assert not sec, f"Second derivatives present: {sec}"
    return e, S

def load_ae_func(pkl_name, key, cs):
    ck = ('ae', pkl_name, key, tuple(cs))
    if ck in _SYM_CACHE:
        return _SYM_CACHE[ck]
    rs, th, ph = sp.Symbol('r', positive=True), sp.Symbol('th', positive=True), sp.Symbol('ph', positive=True)
    c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
    with open(os.path.join(ROOT, 'derivation', pkl_name), 'rb') as fp:
        Dd = pickle.load(fp)
    RF = Dd['RF']
    expr = sp.sympify(Dd['dens'][key]).subs({c1: cs[0], c2: cs[1], c3: cs[2], c4: cs[3]})
    e, S = _to_syms(expr, ALLF_AE, RF)
    ARGS = [rs, th, ph] + [x for nm in ALLF_AE if nm not in RF for x in (S[nm][0], S[nm][1])]
    VARS = [S[nm][1] for nm in RF] + [S[nm][0] for nm in RF]
    extra = [s_ for s_ in e.free_symbols if s_ not in ARGS + VARS]
    assert not extra, f"Extra symbols in {pkl_name}[{key}]: {extra}"
    fn = sp.lambdify(ARGS + VARS, e, 'numpy', cse=True)
    _SYM_CACHE[ck] = (fn, RF)
    return fn, RF

def load_sc_func(pkl_name, section, key, fr_val, C2_val, C4_val, resp_names=()):
    ck = ('sc', pkl_name, section, key, float(fr_val), float(C2_val), float(C4_val), tuple(resp_names))
    if ck in _SYM_CACHE:
        return _SYM_CACHE[ck]
    rs, th, ph = sp.Symbol('r', positive=True), sp.Symbol('th', positive=True), sp.Symbol('ph', positive=True)
    fr_s, C2_s, C4_s = sp.symbols('fr C2 C4')
    with open(os.path.join(ROOT, 'derivation', pkl_name), 'rb') as fp:
        Dd = pickle.load(fp)
    raw = Dd[section][key]
    if raw == 0:
        _SYM_CACHE[ck] = None
        return None
    expr = sp.sympify(raw).subs({fr_s: fr_val, C2_s: C2_val, C4_s: C4_val})
    RF = list(resp_names)
    e, S = _to_syms(expr, ALLF_SC, RF)
    ARGS = [rs, th, ph] + [S[nm][0] for nm in ALLF_SC if nm not in RF]
    # Note: scalar expressions have no radial derivatives of bg or resp fields!
    # Check if any _r symbol appears
    r_syms = [S[nm][1] for nm in ALLF_SC if nm not in RF and S[nm][1] in e.free_symbols]
    assert not r_syms, f"Unexpected radial derivs in scalar {pkl_name} {section}[{key}]: {r_syms}"
    VARS = [S[nm][0] for nm in RF]
    extra = [s_ for s_ in e.free_symbols if s_ not in ARGS + VARS]
    assert not extra, f"Extra symbols in scalar {pkl_name} {section}[{key}]: {extra}"
    fn = sp.lambdify(ARGS + VARS, e, 'numpy', cse=True)
    _SYM_CACHE[ck] = fn
    return fn

# ---- Segmented log-r grid & 4th-order Hermite-Simpson linear sparse BVP solver ----
def make_seg_grid(st, R0, rmax, NR_in, NR_out=0):
    R = st.R
    rk = sorted([st.r_of_H(Hk) for Hk in st.kinks if st.r_of_H(Hk) > R0 and st.r_of_H(Hk) < R])
    edges_in = [R0] + rk + [R]
    parts, segs = [], []
    i0 = 0
    for a_, b_ in zip(edges_in[:-1], edges_in[1:]):
        npt = max(9, int(NR_in * np.log(b_ / a_) / np.log(R / R0)) | 1)
        sa = np.log(a_) + (1e-12 if a_ != R0 else 0.0)
        sb = np.log(b_) - 1e-12
        parts.append(np.linspace(sa, sb, npt))
        segs.append((i0, i0 + npt))
        i0 += npt
    if NR_out > 0 and rmax > R:
        sa = np.log(R) + 1e-12
        sb = np.log(rmax)
        npt = max(21, int(NR_out) | 1)
        parts.append(np.linspace(sa, sb, npt))
        segs.append((i0, i0 + npt))
        i0 += npt
    sg = np.concatenate(parts)
    rg = np.exp(sg)
    smid = np.concatenate([0.5 * (sg[a:b - 1] + sg[a + 1:b]) for a, b in segs])
    rmid = np.exp(smid)
    return sg, rg, smid, rmid, segs

def solve_hs_linear(sg, segs, Mn, cn, Mm, cm, bc_left, bc_right):
    """4th-order Hermite-Simpson sparse linear BVP solver for y'(s) = M(s) y + c(s)."""
    N = sg.size
    d = Mn.shape[1]
    Id = np.eye(d)
    rows, cols, vals = [], [], []
    rhs = np.zeros(d * N)

    def put_block(r0, c0, blk):
        rr, cc = np.indices(blk.shape)
        rows.append((rr + r0).ravel())
        cols.append((cc + c0).ravel())
        vals.append(blk.ravel())

    eq = 0
    q = 0
    for j, (a, b) in enumerate(segs):
        for k in range(a, b - 1):
            h = sg[k + 1] - sg[k]
            Ak, Ak1, Am = Mn[k], Mn[k + 1], Mm[q]
            B0 = -Id - (h / 6.0) * Ak - (4.0 * h / 6.0) * (Am @ (0.5 * Id + (h / 8.0) * Ak))
            B1 = Id - (h / 6.0) * Ak1 - (4.0 * h / 6.0) * (Am @ (0.5 * Id - (h / 8.0) * Ak1))
            put_block(eq, d * k, B0)
            put_block(eq, d * (k + 1), B1)
            rhs[eq:eq + d] = (h / 6.0) * (cn[k] + 4.0 * cm[q] + cn[k + 1]) + (4.0 * h / 6.0) * (Am @ ((h / 8.0) * (cn[k] - cn[k + 1])))
            eq += d
            q += 1
        if j < len(segs) - 1:
            put_block(eq, d * (b - 1), Id)
            put_block(eq, d * b, -Id)
            eq += d
    for row_mat, val in bc_left:
        put_block(eq, 0, row_mat[None, :])
        rhs[eq] = val
        eq += 1
    for row_mat, val in bc_right:
        put_block(eq, d * (N - 1), row_mat[None, :])
        rhs[eq] = val
        eq += 1
    assert eq == d * N, f"eq={eq} != d*N={d*N}"
    A = sps.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(d * N, d * N))
    Y_flat = spl.spsolve(A, rhs)
    res = float(np.max(np.abs(A @ Y_flat - rhs)) / max(1e-300, np.max(np.abs(rhs))))
    return Y_flat.reshape(N, d).T, res

def extract_affine(rhs_fn, sv, d):
    N = sv.size
    c = rhs_fn(sv, np.zeros((d, N))).T
    M_ = np.zeros((N, d, d))
    for j in range(d):
        ej = np.zeros((d, N))
        ej[j] = 1.0
        M_[:, :, j] = rhs_fn(sv, ej).T - c
    return M_, c

class PSpl:
    """Piecewise cubic spline in s = log(r) respecting segment breaks (no spline crosses a kink)."""
    def __init__(self, segs, sg, arr):
        self.b = []
        self.sp = []
        for i0, i1 in segs:
            self.b.append(sg[i0])
            self.sp.append(CubicSpline(sg[i0:i1], arr[..., i0:i1], axis=-1))
        self.b = np.array(self.b)

    def __call__(self, s):
        s_arr = np.atleast_1d(np.asarray(s, float))
        k = np.clip(np.searchsorted(self.b, s_arr, side='right') - 1, 0, len(self.sp) - 1)
        out = None
        for j in np.unique(k):
            v = self.sp[j](s_arr[k == j])
            if out is None:
                out = np.zeros(v.shape[:-1] + (s_arr.size,))
            out[..., k == j] = v
        return out

class SegPchip:
    """Piecewise PCHIP interpolant in s = log(r) respecting segment breaks."""
    def __init__(self, segs, sg, Y):
        self.b = np.array([sg[i0] for i0, _ in segs])
        self.smin = sg[0]; self.smax = sg[-1]
        self.sp = [[PchipInterpolator(sg[i0:i1], Y[c, i0:i1]) for c in range(Y.shape[0])] for i0, i1 in segs]
        self.d = Y.shape[0]

    def __call__(self, s):
        s_arr = np.atleast_1d(np.asarray(s, float))
        s_c = np.clip(s_arr, self.smin, self.smax)
        k = np.clip(np.searchsorted(self.b, s_c, side='right') - 1, 0, len(self.sp) - 1)
        out = np.zeros((self.d, s_arr.size))
        for j in np.unique(k):
            sel = (k == j)
            for c in range(self.d):
                out[c, sel] = self.sp[j][c](s_c[sel])
        return out

# ---- Exact Schwarzschild Q_l(r/M - 1) exterior helper ----
def schw_Q_ratio_and_kappa(l, r_arr, R_match, M):
    """Returns Q_l(r/M-1)/Q_l(R_match/M-1) and d/dr [Q_l(r/M-1)/Q_l(R_match/M-1)] for r >= R_match,
    plus kappa_l = Q_l'(R_match/M-1) / (M Q_l(R_match/M-1))."""
    def Ql_and_dQ(z):
        # Analytical closed forms for l = 0, 1, 2 (fast, vectorizable, exact!)
        # For large z, use asymptotic series to avoid catastrophic cancellation!
        z = np.asarray(z, float)
        Q = np.empty_like(z)
        dQ = np.empty_like(z)
        big = z > 30.0
        sm = ~big
        if np.any(sm):
            zs = z[sm]
            L = 0.5 * np.log((zs + 1.0) / (zs - 1.0))
            dL = -1.0 / (zs * zs - 1.0)
            if l == 0:
                Q[sm] = L; dQ[sm] = dL
            elif l == 1:
                Q[sm] = zs * L - 1.0; dQ[sm] = L + zs * dL
            elif l == 2:
                P2z = 0.5 * (3.0 * zs * zs - 1.0)
                Q[sm] = P2z * L - 1.5 * zs
                dQ[sm] = 3.0 * zs * L + P2z * dL - 1.5
            else:
                raise ValueError(l)
        if np.any(big):
            zb = z[big]
            u = 1.0 / zb
            u2 = u * u
            # Q_l(z) = sum_{k=0}^inf c_k / z^{l+1+2k}
            if l == 0:
                # 1/z + 1/(3 z^3) + 1/(5 z^5) + ...
                s = np.zeros_like(zb); ds = np.zeros_like(zb)
                uk = u.copy()
                for k in range(12):
                    p = 2 * k + 1
                    s += uk / p
                    ds -= uk * u
                    uk *= u2
                Q[big] = s; dQ[big] = ds
            elif l == 1:
                # sum_{k>=0} 1/((2k+1)(2k+3)) ... actually Q_1 = sum_{k>=0} (1/(2k+1) - 1/(2k+3)) / z^{2k+2} * ?
                # Wait: z L - 1 = sum_{k>=1} 1/((2k+1) z^{2k}) = 1/(3 z^2) + 1/(5 z^4) + ...
                s = np.zeros_like(zb); ds = np.zeros_like(zb)
                uk = u2.copy()
                for k in range(1, 13):
                    s += uk / (2 * k + 1)
                    ds -= (2 * k) * uk * u / (2 * k + 1)
                    uk *= u2
                Q[big] = s; dQ[big] = ds
            elif l == 2:
                # P2 L - 3z/2 = (3z^2-1)/2 * sum 1/((2k+1) z^{2k+1}) - 3z/2
                # = sum_{m>=1} [ 3/(2(2m+3)) - 1/(2(2m+1)) ] / z^{2m+1}
                # = sum_{m>=1} 2 / ((2m+1)(2m+3)) / z^{2m+1}  ... check m=1: 3/10 - 1/6 = 4/30 = 2/15. Exact!
                s = np.zeros_like(zb); ds = np.zeros_like(zb)
                uk = u * u2
                for m in range(1, 13):
                    c = (3.0 / (2.0 * (2 * m + 3)) - 1.0 / (2.0 * (2 * m + 1)))
                    p = 2 * m + 1
                    s += c * uk
                    ds -= p * c * uk * u
                    uk *= u2
                Q[big] = s; dQ[big] = ds
        return Q, dQ

    zR = np.array([R_match / M - 1.0])
    QR, dQR = Ql_and_dQ(zR)
    kappa = float(dQR[0] / (M * QR[0]))
    if r_arr is None:
        return kappa
    zr = np.asarray(r_arr, float) / M - 1.0
    Qr, dQr = Ql_and_dQ(zr)
    return Qr / QR[0], dQr / (M * QR[0]), kappa

class ScalarHarmonic:
    """Radial scalar harmonic u(r) on [R0, inf) with exact Q_l exterior for r >= R_match."""
    def __init__(self, l, sg, segs, u_arr, du_dr_arr, R_match, M):
        self.l = l
        self.R_match = R_match
        self.M = M
        self.sp = PSpl(segs, sg, np.vstack([u_arr, du_dr_arr]))
        self.uR = float(u_arr[-1])
        self.smin = sg[0]
        self.smax = sg[-1]

    def at(self, rv):
        rv = np.atleast_1d(np.asarray(rv, float))
        u = np.zeros_like(rv)
        du = np.zeros_like(rv)
        ins = rv <= self.R_match
        if np.any(ins):
            s = np.clip(np.log(rv[ins]), self.smin, self.smax)
            v = self.sp(s)
            u[ins] = v[0]
            du[ins] = v[1]
        out = ~ins
        if np.any(out):
            rat, drat, _ = schw_Q_ratio_and_kappa(self.l, rv[out], self.R_match, self.M)
            u[out] = self.uR * rat
            du[out] = self.uR * drat
        return u, du

def solve_scalar_harmonic(l, st, bg, R0, R_match, NR_in, NR_out, s_fn, kflux_fn=None):
    """Solves d/dr(a u') - l(l+1) b_ang u = -4 pi s_fn(r) (with optional metric flux kflux_fn(r):
    p = a u' + kflux) on [R0, R_match] with exact Q_l Robin BC at R_match."""
    M = st.M
    sg, rg, smid, rmid, segs = make_seg_grid(st, R0, R_match, NR_in, NR_out)
    _, mn, _, nun = bg.at(rg)
    _, mm, _, num = bg.at(rmid)
    fn_ = 1.0 - 2.0 * mn / rg; fm_ = 1.0 - 2.0 * mm / rmid
    an = rg**2 * np.exp(0.5 * nun) * np.sqrt(fn_)
    am = rmid**2 * np.exp(0.5 * num) * np.sqrt(fm_)
    bn = np.exp(0.5 * nun) / np.sqrt(fn_)
    bm = np.exp(0.5 * num) / np.sqrt(fm_)
    sn = s_fn(rg); sm = s_fn(rmid)
    kn = kflux_fn(rg) if kflux_fn is not None else np.zeros_like(rg)
    km = kflux_fn(rmid) if kflux_fn is not None else np.zeros_like(rmid)

    def build_MC(r_, a_, b_, s_, k_):
        M_ = np.zeros((r_.size, 2, 2))
        c = np.zeros((r_.size, 2))
        M_[:, 0, 1] = r_ / a_
        c[:, 0] = -r_ * k_ / a_
        M_[:, 1, 0] = r_ * l * (l + 1) * b_
        c[:, 1] = -4.0 * np.pi * r_ * s_
        return M_, c

    Mn, cn = build_MC(rg, an, bn, sn, kn)
    Mm, cm = build_MC(rmid, am, bm, sm, km)

    # Left BC at r = R0:
    # l == 0: p(R0) = -4*pi/3 * R0 * s(R0)  (smooth regularity; kflux(R0) ~ O(R0^2) -> 0)
    # l >= 1: u'(R0) = (l / R0) u(R0) => p(R0) - k(R0) = (l / R0) a(R0) u(R0)
    if l == 0:
        bc_l = [(np.array([0.0, 1.0]), -4.0 * np.pi * sn[0] * R0 / 3.0)]
    else:
        bc_l = [(np.array([-(l / R0) * an[0], 1.0]), kn[0])]

    # Right BC at r = R_match: p(R_match) - k(R_match) = a(R_match) * kappa_l * u(R_match)
    kap = schw_Q_ratio_and_kappa(l, None, R_match, M)
    bc_r = [(np.array([-an[-1] * kap, 1.0]), kn[-1])]

    Y, res = solve_hs_linear(sg, segs, Mn, cn, Mm, cm, bc_l, bc_r)
    u_arr = Y[0]
    du_dr = (Y[1] - kn) / an
    return ScalarHarmonic(l, sg, segs, u_arr, du_dr, R_match, M), res

# ---- Fixed-grid Hermite-Simpson variational BVP solver for quadratic densities (a3 and b_k) ----
def bvp_hs_variational(sg, segs, gl, H, n, qreg, R0):
    """Solves Euler-Lagrange equations for L = int (f0 + gl.Z + 1/2 Z.H.Z) dr, Z = (y', y),
    with 4th-order Hermite-Simpson on segmented log-r grid (no spline crosses a kink)."""
    d = 2 * n
    N_ = sg.size

    def coef(Hh, g_, s):
        K = Hh[:, :n, :n]; B = Hh[:, :n, n:]; C = Hh[:, n:, n:]
        b = g_[:, :n]; ee = g_[:, n:]
        Ki = np.linalg.inv(K)
        KiB = Ki @ B
        BT = np.transpose(B, (0, 2, 1))
        M = np.zeros((s.size, d, d))
        c = np.zeros((s.size, d))
        M[:, :n, :n] = -KiB
        M[:, :n, n:] = Ki
        M[:, n:, :n] = C - BT @ KiB
        M[:, n:, n:] = BT @ Ki
        Kib = np.einsum('kij,kj->ki', Ki, b)
        c[:, :n] = -Kib
        c[:, n:] = ee - np.einsum('kij,kj->ki', BT, Kib)
        e = np.exp(s)[:, None]
        return M * e[..., None], c * e, Ki, KiB, Kib

    Hn = np.moveaxis(H, -1, 0)
    gn = np.moveaxis(gl, -1, 0)
    Mn, cn, Kin, KiBn, Kibn = coef(Hn, gn, sg)

    # Midpoints using per-segment cubic splines
    Mm_list, cm_list = [], []
    for i0, i1 in segs:
        s_seg = sg[i0:i1]
        sm = 0.5 * (s_seg[:-1] + s_seg[1:])
        Hm = np.moveaxis(CubicSpline(s_seg, H[..., i0:i1], axis=-1)(sm), -1, 0)
        gm = np.moveaxis(CubicSpline(s_seg, gl[..., i0:i1], axis=-1)(sm), -1, 0)
        Mm_j, cm_j, *_ = coef(Hm, gm, sm)
        Mm_list.append(Mm_j)
        cm_list.append(cm_j)
    Mm = np.concatenate(Mm_list, axis=0)
    cm = np.concatenate(cm_list, axis=0)

    # Left BC: regularity y_i ~ r^{q_i} => y'_i(R0) = (q_i / R0) y_i(R0)
    bc_l = []
    Ki0, KiB0, Kib0 = Kin[0], KiBn[0], Kibn[0]
    for i, q in enumerate(qreg):
        row = np.zeros(d)
        if q == 0:
            row[:n] = -KiB0[i]; row[n:] = Ki0[i]; r_ = Kib0[i]
        else:
            row[:n] = -(R0 / q) * (-KiB0[i]); row[i] += 1.0
            row[n:] = -(R0 / q) * Ki0[i]; r_ = -(R0 / q) * Kib0[i]
        bc_l.append((row, r_))

    # Right BC: y(rresp) = 0
    bc_r = []
    for i in range(n):
        row = np.zeros(d); row[i] = 1.0
        bc_r.append((row, 0.0))

    Y, res = solve_hs_linear(sg, segs, Mn, cn, Mm, cm, bc_l, bc_r)
    yr = (np.einsum('kij,kj->ki', Kin, Y[n:].T) - np.einsum('kij,kj->ki', KiBn, Y[:n].T) - Kibn).T
    return Y[:n], yr, res

def qform_exact(lred_fn, rg, nz):
    """Exact polarization of a quadratic-in-Z functional lred_fn(rg, Z) -> f0, gl, H, qerr."""
    N = rg.size
    Z0 = np.zeros((nz, N))
    f0 = lred_fn(rg, Z0)
    fp = np.zeros((nz, N)); fm = np.zeros((nz, N))
    for i in range(nz):
        Z = np.zeros((nz, N)); Z[i] = 1.0; fp[i] = lred_fn(rg, Z)
        Z[i] = -1.0; fm[i] = lred_fn(rg, Z)
    gl = 0.5 * (fp - fm)
    H = np.zeros((nz, nz, N))
    for i in range(nz):
        H[i, i] = fp[i] + fm[i] - 2.0 * f0
    for i in range(nz):
        for j in range(i + 1, nz):
            Z = np.zeros((nz, N)); Z[i] = 1.0; Z[j] = 1.0
            fij = lred_fn(rg, Z)
            H[i, j] = H[j, i] = fij - fp[i] - fp[j] + f0
    # Random polarization check
    rng = np.random.default_rng(42)
    Zr = rng.standard_normal((nz, N))
    fr = lred_fn(rg, Zr)
    fq = f0 + np.einsum('in,in->n', gl, Zr) + 0.5 * np.einsum('in,ijn,jn->n', Zr, H, Zr)
    qerr = float(np.max(np.abs(fr - fq)) / max(1e-300, np.max(np.abs(fr))))
    return f0, gl, H, qerr

# ---- Main solver ----
def solve_case(eos='SLy', M=1.4, setn='b1', mode='tal', par=0.0, x=XTAL_DEFAULT,
               rout10=3200.0, rout01=1000.0, rresp=200.0, r0fac=2e-3,
               NR_in=1500, NR_out=1500, NR_resp=2000, n_th=16, n_ph=8,
               zero_l0=False, verbose=True):
    T0 = time.time()
    cs = SETS[setn] if isinstance(setn, str) else tuple(setn)
    cp = admix_couplings(mode, par, x)
    xv, c0v, frv, kTv, kSv = cp['x'], cp['c0'], cp['fr'], cp['kT'], cp['kS']

    # 1. Background GR Hartle-Thorne to O(Omega^4) (cached on disk per star)
    bg_pack = get_ht4_background(eos, float(M), rmax_fac=300.0, use_cache=True, verbose=verbose)
    st = bg_pack['st']; bg = bg_pack['bg']; dr = bg_pack['dr']
    tab2 = bg_pack['tab2']; tab4 = bg_pack['tab4']
    I_val = bg_pack['I']; J3_val = bg_pack['J3']; C2v = bg_pack['C2']; C4v = bg_pack['C4']
    R = st.R; Mkm = st.M; R0 = r0fac * R; RR = rresp * R
    if verbose:
        print(f"[1] HT4 bg ({eos} {M}) R={R:.6f} M={Mkm:.6f} I={I_val:.6f} J3={J3_val:.4f} ({time.time()-T0:.1f}s)", flush=True)

    # Fast vectorized fluid state on interior
    def fluid_state(rv):
        rv = np.atleast_1d(np.asarray(rv, float))
        e0 = np.zeros_like(rv); P0 = np.zeros_like(rv)
        E1 = np.zeros_like(rv); E2 = np.zeros_like(rv)
        ins = rv < R
        if np.any(ins):
            for idx in np.where(ins)[0]:
                H = st.H_of_r(float(rv[idx]))
                if H > 0.0:
                    _, p_, e_, e1_, e2_ = st.eos.state(H)
                    e0[idx] = e_; P0[idx] = p_; E1[idx] = e1_; E2[idx] = e2_
        return e0, P0, E1, E2

    # 2. Static scalar chi00 (if x > 0)
    if xv > 0.0:
        def s00_fn(rv):
            _, m_, _, nu_ = bg.at(rv)
            e0, P0, _, _ = fluid_state(rv)
            return rv**2 * np.exp(0.5 * nu_) / np.sqrt(1.0 - 2.0 * m_ / rv) * (e0 - 3.0 * frv * P0)
        chi00, res_chi00 = solve_scalar_harmonic(0, st, bg, R0, R, NR_in, 0, s00_fn)
    else:
        chi00 = None; res_chi00 = 0.0

    # 3. Coupled (1,0) F, G and (0,1) A via Hermite-Simpson sparse linear solver
    def solve_10():
        sg, rg, smid, rmid, segs = make_seg_grid(st, R0, rout10 * R, NR_in, max(NR_out, 2000))
        def rhs(s, y):
            rv = np.exp(s); nupv, m_, mpv, nu_ = bg.at(rv)
            A_ = (rv, y[0], y[1], y[2], y[3], nupv, m_, mpv, nu_) + tuple(cs)
            dEF = np.zeros_like(rv); dEG = np.zeros_like(rv)
            if xv * kTv != 0.0:
                e0, P0, _, _ = fluid_state(rv)
                ch, _ = chi00.at(rv)
                f = 1.0 - 2.0 * m_ / rv
                fac = (xv * kTv) * ch * (e0 + P0) * rv**2 * np.exp(0.5 * nu_) / np.sqrt(f)
                dEF = (8.0 * np.pi / 3.0) * fac / f * y[0]
                dEG = (16.0 * np.pi / 3.0) * fac * y[1]
            return rv * np.vstack([S10._fp(*A_), S10._gp(*A_), S10._EF(*A_) + dEF, S10._EG(*A_) + dEG])
        Mn, cn = extract_affine(rhs, sg, 4); Mm, cm = extract_affine(rhs, smid, 4)
        bc_l = [(np.array([1.0, -1.0, 0.0, 0.0]), 0.0), (Mn[0, 0, :], -cn[0, 0])]
        bc_r = [(np.array([1.0, 0.0, 0.0, 0.0]), 1.0), (np.array([0.0, 1.0, 0.0, 0.0]), 1.0)]
        Y, res = solve_hs_linear(sg, segs, Mn, cn, Mm, cm, bc_l, bc_r)
        return SegPchip(segs, sg, Y), res, float(np.log(rout10 * R))

    def solve_01():
        sneg = 0.5 - np.sqrt(0.25 + 3.0 * (cs[0] - cs[2]) / cs[0])
        sg, rg, smid, rmid, segs = make_seg_grid(st, R0, rout01 * R, NR_in, NR_out)
        def rhs(s, y):
            rv = np.exp(s); nupv, m_, mpv, nu_ = bg.at(rv); wv, wpv = dr.at(rv)
            Aa = (rv, y[0], y[1], wv, wpv, nupv, m_, mpv, nu_) + tuple(cs)
            dEdA = np.zeros_like(rv)
            if xv * kTv != 0.0:
                e0, P0, _, _ = fluid_state(rv)
                ch, _ = chi00.at(rv)
                cA2 = (8.0 * np.pi / 3.0) * rv**4 * np.exp(0.5 * nu_) / np.sqrt(1.0 - 2.0 * m_ / rv) * (e0 + P0)
                dEdA = (xv * kTv) * ch * 2.0 * cA2 * (y[0] - np.exp(-0.5 * nu_))
            return rv * np.vstack([S01._ap(*Aa), S01._E(*Aa) + dEdA])
        Mn, cn = extract_affine(rhs, sg, 2); Mm, cm = extract_affine(rhs, smid, 2)
        bc_l = [(Mn[0, 0, :], -cn[0, 0])]
        row_r = Mn[-1, 0, :].copy(); row_r[0] -= sneg
        bc_r = [(row_r, -cn[-1, 0])]
        Y, res = solve_hs_linear(sg, segs, Mn, cn, Mm, cm, bc_l, bc_r)
        return SegPchip(segs, sg, Y), res, float(np.log(rout01 * R))

    sol10, res10, s10max = solve_10()
    sol01, res01, s01max = solve_01()
    if verbose:
        print(f"[2] Coupled (1,0)&(0,1) res10={res10:.1e} res01={res01:.1e} ({time.time()-T0:.1f}s)", flush=True)

    # Background evaluation helper
    A3_holder = {'spl': None, 'smin': None, 'smax': None}

    def eval_bg_ae(rv, with_a3=True, excl=()):
        rv = np.atleast_1d(np.asarray(rv, float))
        nupv, m_, mpv, nu_ = bg.at(rv)
        wv, wpv = dr.at(rv)
        T2 = tab2.at(rv)
        T4 = tab4.at(rv)
        if zero_l0:
            T4[4:10] = 0.0
        sl = np.log(rv)
        # (1,0) F, G, F', G'
        ins10 = sl <= s10max
        Fv = np.ones_like(rv); Gv = np.ones_like(rv); Fp = np.zeros_like(rv); Gp = np.zeros_like(rv)
        if np.any(ins10):
            y10 = sol10(sl[ins10])
            Fv[ins10] = y10[0]; Gv[ins10] = y10[1]
            A10 = (rv[ins10], y10[0], y10[1], y10[2], y10[3], nupv[ins10], m_[ins10], mpv[ins10], nu_[ins10]) + tuple(cs)
            Fp[ins10] = S10._fp(*A10); Gp[ins10] = S10._gp(*A10)
        # (0,1) A, A'
        ins01 = sl <= s01max
        Av = np.zeros_like(rv); Ap = np.zeros_like(rv)
        if np.any(ins01):
            y01 = sol01(sl[ins01])
            Av[ins01] = y01[0]
            A01 = (rv[ins01], y01[0], y01[1], wv[ins01], wpv[ins01], nupv[ins01], m_[ins01], mpv[ins01], nu_[ins01]) + tuple(cs)
            Ap[ins01] = S01._ap(*A01)
        # (0,3) a31, a33
        if with_a3 and A3_holder['spl'] is not None:
            slc = np.clip(sl, A3_holder['smin'], A3_holder['smax'])
            ya3 = np.where(sl <= A3_holder['smax'], A3_holder['spl'](slc), 0.0)
            a31v, a33v, a31p, a33p = ya3[0], ya3[1], ya3[2], ya3[3]
        else:
            z = np.zeros_like(rv)
            a31v = a33v = a31p = a33p = z
        pairs = {
            'nu': (nu_, nupv), 'm': (m_, mpv), 'wb': (wv, wpv),
            'h0': (T2[0], T2[1]), 'm0': (T2[2], T2[3]), 'h2': (T2[4], T2[5]), 'k2': (T2[6], T2[7]), 'm2': (T2[8], T2[9]),
            'F': (Fv, Fp), 'G': (Gv, Gp), 'A': (Av, Ap),
            'a31': (a31v, a31p), 'a33': (a33v, a33p),
        }
        for k_, nm in enumerate(H4N):
            pairs[nm] = (T4[2 * k_], T4[2 * k_ + 1])
        return [x_ for nm in ALLF_AE if nm not in excl for x_ in pairs[nm]], pairs

    def eval_bg_sc(rv, with_a3=True, excl=(), zero_E2=False):
        _, pairs = eval_bg_ae(rv, with_a3=with_a3, excl=())
        e0, P0, E1, E2 = fluid_state(rv)
        if zero_E2:
            E2 = np.zeros_like(E2)
        vals = {nm: pairs[nm][0] for nm in ALLF_AE}
        vals.update({'e0': e0, 'P0': P0, 'E1': E1, 'E2': E2})
        return [vals[nm] for nm in ALLF_SC if nm not in excl]

    # Angular quadrature grids
    xg, wg = np.polynomial.legendre.leggauss(n_th)
    thg = np.arccos(xg)
    phg = np.linspace(0.0, 2.0 * np.pi, n_ph, endpoint=False)
    dph = 2.0 * np.pi / n_ph

    # Helper to integrate f(r, th, ph) over solid angle (f already includes sin(th) via sqrt(-g)!)
    # Wait: int_0^pi dth int_0^{2pi} dph f(r, th, ph) = int_{-1}^1 (d(cos th)/sin th) int_0^{2pi} dph f(r, th, ph)
    def ang_int_fn(fn, rv, bg_list, resp_list=(), use_phi=False, weight_fn=None):
        """Integrates fn(r, th, ph, *bg_list, *resp_list) * weight_fn(th, ph) over dth dph."""
        r_ = rv[None, :]  # (1, N)
        th_ = thg[:, None]  # (nt, 1)
        wth = wg / np.sin(thg)  # since dth = d(cos th) / sin(th)
        out = np.zeros(rv.size)
        if not use_phi:
            bg_b = [a_[None, :] for a_ in bg_list]
            rs_b = [a_[None, :] for a_ in resp_list]
            v = fn(r_, th_, 0.0, *bg_b, *rs_b)
            if weight_fn is not None:
                v = v * weight_fn(th_, 0.0)
            out = 2.0 * np.pi * (wth @ np.broadcast_to(v, (n_th, rv.size)))
        else:
            bg_b = [a_[None, :] for a_ in bg_list]
            rs_b = [a_[None, :] for a_ in resp_list]
            for phv in phg:
                v = fn(r_, th_, phv, *bg_b, *rs_b)
                if weight_fn is not None:
                    v = v * weight_fn(th_, phv)
                out += dph * (wth @ np.broadcast_to(v, (n_th, rv.size)))
        return out

    # 4. Solve higher-order scalar fields chi20 (l=0,2), chi11 (l=1), chi02 (l=0,2)
    P2_th = lambda th_, ph_: 0.5 * (3.0 * np.cos(th_)**2 - 1.0)
    Y11_s = lambda th_, ph_: np.sin(th_) * np.sin(ph_)

    if xv > 0.0:
        # chi20 (use psi=0 frame where w = z, so P2(n.w) = P2(cos th); radial parts are identical for psi=90!)
        f_jkin20 = load_sc_func('sc4_psi0.pkl', 'j_kin', (2, 0), frv, C2v, C4v)
        def s20_l(l):
            wfn = None if l == 0 else P2_th
            norm = 4.0 * np.pi if l == 0 else 4.0 * np.pi / 5.0
            def s_(rv):
                bg_s = eval_bg_sc(rv, with_a3=False)
                return (kSv / norm) * ang_int_fn(f_jkin20, rv, bg_s, use_phi=False, weight_fn=wfn)
            return s_
        chi20_0, res_c20_0 = solve_scalar_harmonic(0, st, bg, R0, R, NR_in, 0, s20_l(0))
        chi20_2, res_c20_2 = solve_scalar_harmonic(2, st, bg, R0, R, NR_in, 0, s20_l(2))

        # chi11 (psi=90 only; Y11_s = sin(th)*sin(ph), int sin(th) dth dph Y11_s^2 = 4*pi/3)
        f_jkin11 = load_sc_func('sc4_psi90.pkl', 'j_kin', (1, 1), frv, C2v, C4v)
        def s11_fn(rv):
            bg_s = eval_bg_sc(rv, with_a3=False)
            return (kSv / (4.0 * np.pi / 3.0)) * ang_int_fn(f_jkin11, rv, bg_s, use_phi=True, weight_fn=Y11_s)
        chi11_1, res_c11_1 = solve_scalar_harmonic(1, st, bg, R0, R, NR_in, 0, s11_fn)

        # chi02 (l=0, 2 on [R0, rresp*R], with metric flux Krr02 * chi00')
        f_jstat02 = load_sc_func('sc4_psi0.pkl', 'j_stat', (0, 2), frv, C2v, C4v)
        f_jkin02 = load_sc_func('sc4_psi0.pkl', 'j_kin', (0, 2), frv, C2v, C4v)
        f_Krr02 = load_sc_func('sc4_psi0.pkl', 'Krr', (0, 2), frv, C2v, C4v)
        def s02_l(l):
            wfn = None if l == 0 else P2_th
            norm = 4.0 * np.pi if l == 0 else 4.0 * np.pi / 5.0
            def s_(rv):
                bg_s = eval_bg_sc(rv, with_a3=False)
                j1 = ang_int_fn(f_jstat02, rv, bg_s, use_phi=False, weight_fn=wfn)
                j2 = ang_int_fn(f_jkin02, rv, bg_s, use_phi=False, weight_fn=wfn)
                return (j1 + kSv * j2) / norm
            return s_
        def kflux02_l(l):
            wfn = None if l == 0 else P2_th
            norm = 4.0 * np.pi if l == 0 else 4.0 * np.pi / 5.0
            def k_(rv):
                bg_s = eval_bg_sc(rv, with_a3=False)
                _, dchi0 = chi00.at(rv)
                K_proj = ang_int_fn(f_Krr02, rv, bg_s, use_phi=False, weight_fn=wfn) / norm
                return K_proj * dchi0
            return k_
        chi02_0, res_c02_0 = solve_scalar_harmonic(0, st, bg, R0, RR, NR_in, NR_out, s02_l(0), kflux02_l(0))
        chi02_2, res_c02_2 = solve_scalar_harmonic(2, st, bg, R0, RR, NR_in, NR_out, s02_l(2), kflux02_l(2))
        if verbose:
            print(f"[3] Scalars chi00/20/11/02 solved (max res={max(res_chi00,res_c20_0,res_c20_2,res_c11_1,res_c02_0,res_c02_2):.1e}, {time.time()-T0:.1f}s)", flush=True)
    else:
        chi20_0 = chi20_2 = chi11_1 = chi02_0 = chi02_2 = None

    # Segmented response grid on [R0, rresp*R]
    sg, rg, _, _, SEGS = make_seg_grid(st, R0, RR, NR_resp // 2, NR_resp // 2)
    N = rg.size
    def integ(f):
        return float(sum(simpson(f[i0:i1], x=sg[i0:i1]) for i0, i1 in SEGS))

    # 5. Coupled O(Omega^2) B2 and alpha2hat_2
    L22_vals = {}
    for psi_s in ('0', '90'):
        use_phi = (psi_s == '90')
        fae22, RF22 = load_ae_func(f'b4v2_psi{psi_s}.pkl', (2, 2), cs)
        bg_ae, _ = eval_bg_ae(rg, with_a3=False, excl=RF22)
        z_resp = [np.zeros(N)] * (2 * len(RF22))
        lae22 = ang_int_fn(fae22, rg, bg_ae, z_resp, use_phi=use_phi)
        L_ae22 = integ(lae22 * rg)
        L_sc22 = 0.0
        if xv > 0.0:
            bg_sc = eval_bg_sc(rg, with_a3=False)
            f_jkin22 = load_sc_func(f'sc4_psi{psi_s}.pkl', 'j_kin', (2, 2), frv, C2v, C4v, resp_names=RF22)
            f_jstat02_p = load_sc_func(f'sc4_psi{psi_s}.pkl', 'j_stat', (0, 2), frv, C2v, C4v)
            f_jkin02_p = load_sc_func(f'sc4_psi{psi_s}.pkl', 'j_kin', (0, 2), frv, C2v, C4v)
            f_Krr02_p = load_sc_func(f'sc4_psi{psi_s}.pkl', 'Krr', (0, 2), frv, C2v, C4v)
            c0_v, dc0_v = chi00.at(rg)
            c20_0v, dc20_0v = chi20_0.at(rg)
            c20_2v, dc20_2v = chi20_2.at(rg)
            # P2(n.w)
            P2w = (lambda th_, ph_: 0.5 * (3.0 * np.cos(th_)**2 - 1.0)) if psi_s == '0' else (
                lambda th_, ph_: 0.5 * (3.0 * (np.sin(th_) * np.cos(ph_))**2 - 1.0))
            # Term 1: chi00 * kS * j_kin22
            bg_sc_22 = eval_bg_sc(rg, with_a3=False, excl=RF22)
            t1 = c0_v * kSv * ang_int_fn(f_jkin22, rg, bg_sc_22, [np.zeros(N)] * len(RF22), use_phi=use_phi)
            # Term 2: chi20 * (j_stat02 + kS * j_kin02)
            t2_0 = c20_0v * (ang_int_fn(f_jstat02_p, rg, bg_sc, use_phi=use_phi) + kSv * ang_int_fn(f_jkin02_p, rg, bg_sc, use_phi=use_phi))
            t2_2 = c20_2v * (ang_int_fn(f_jstat02_p, rg, bg_sc, use_phi=use_phi, weight_fn=P2w) + kSv * ang_int_fn(f_jkin02_p, rg, bg_sc, use_phi=use_phi, weight_fn=P2w))
            # Term 3: -1/(4pi) Krr02 * chi00' * d_r chi20
            t3_0 = -(1.0 / (4.0 * np.pi)) * dc0_v * dc20_0v * ang_int_fn(f_Krr02_p, rg, bg_sc, use_phi=use_phi)
            t3_2 = -(1.0 / (4.0 * np.pi)) * dc0_v * dc20_2v * ang_int_fn(f_Krr02_p, rg, bg_sc, use_phi=use_phi, weight_fn=P2w)
            # Term 4: +1/2 chi11 * kS * j_kin11 (psi=90 only)
            t4 = np.zeros(N)
            if psi_s == '90':
                c11_v, _ = chi11_1.at(rg)
                t4 = 0.5 * c11_v * kSv * ang_int_fn(f_jkin11, rg, bg_sc, use_phi=True, weight_fn=Y11_s)
            L_sc22 = xv * c0v * integ((t1 + t2_0 + t2_2 + t3_0 + t3_2 + t4) * rg)
        L22_vals[psi_s] = L_ae22 + L_sc22
    B2 = L22_vals['0'] - L22_vals['90']
    alpha2hat_2 = 4.0 * B2 / I_val
    if verbose:
        print(f"[4] O(Omega^2): B2={B2:.10e} alpha2hat_2={alpha2hat_2:.10e} ({time.time()-T0:.1f}s)", flush=True)

    # 6. Coupled (0,3) aether field a3 = (a31, a33) from stationarity of S^{(0,6)}
    fa3_ae, RFa = load_ae_func('b4v2_a3.pkl', (0, 6), cs)
    bg_a3_ae, _ = eval_bg_ae(rg, with_a3=False, excl=RFa)
    if xv * kTv != 0.0:
        f_jkin06 = load_sc_func('sc4_a3.pkl', 'j_kin', (0, 6), frv, C2v, C4v, resp_names=RFa)
        f_jkin04_a3 = load_sc_func('sc4_a3.pkl', 'j_kin', (0, 4), frv, C2v, C4v, resp_names=RFa)
        bg_a3_sc = eval_bg_sc(rg, with_a3=False, excl=RFa)
        c0_rg, _ = chi00.at(rg)
        c02_0_rg, _ = chi02_0.at(rg)
        c02_2_rg, _ = chi02_2.at(rg)

    def lred_a3(rv, Z):
        # Z has shape (4, N): [a31', a33', a31, a33]
        out = ang_int_fn(fa3_ae, rv, bg_a3_ae, [Z[i] for i in range(4)], use_phi=False)
        if xv * kTv != 0.0:
            # Scalar terms algebraic in a31=Z[2], a33=Z[3]
            a3_vals = [Z[2], Z[3]]
            t06 = c0_rg * ang_int_fn(f_jkin06, rv, bg_a3_sc, a3_vals, use_phi=False)
            t04_0 = c02_0_rg * ang_int_fn(f_jkin04_a3, rv, bg_a3_sc, a3_vals, use_phi=False)
            t04_2 = c02_2_rg * ang_int_fn(f_jkin04_a3, rv, bg_a3_sc, a3_vals, use_phi=False, weight_fn=P2_th)
            out = out + (xv * kTv) * (t06 + t04_0 + t04_2)
        return out

    f0a, gla, Ha, qerr_a3 = qform_exact(lred_a3, rg, 4)
    ya, yra, res_a3 = bvp_hs_variational(sg, SEGS, gla, Ha, 2, [0, 2], R0)
    # Stationarity check for a3
    def La3_val(fac=1.0):
        Z = fac * np.vstack([yra, ya])
        return integ((f0a + np.einsum('in,in->n', gla, Z) + 0.5 * np.einsum('in,ijn,jn->n', Z, Ha, Z)) * rg)
    dlam_a3 = (La3_val(1.0 + 1e-3) - La3_val(1.0 - 1e-3)) / (2e-3)
    A3_holder['spl'] = PSpl(SEGS, sg, np.vstack([ya, yra]))
    A3_holder['smin'] = float(sg[0]); A3_holder['smax'] = float(sg[-1])
    if verbose:
        print(f"[5] Coupled a3: qerr={qerr_a3:.1e} res={res_a3:.1e} dlam={dlam_a3:.2e} a31(R0)={ya[0,0]:.4e} ({time.time()-T0:.1f}s)", flush=True)

    # 7. Coupled (1,2) aether response b_k and total L24(psi) for psi = 0, 90
    QB = {'b1': 0, 'b2': 2, 'b3': 2, 'b4': 4, 'b6': 2}
    L24_res = {}
    for psi_s in ('0', '90'):
        use_phi = (psi_s == '90')
        f24_ae, RFb = load_ae_func(f'b4v2_psi{psi_s}.pkl', (2, 4), cs)
        nb = len(RFb)
        bg_b_ae, _ = eval_bg_ae(rg, with_a3=True, excl=RFb)
        if xv > 0.0:
            bg_b_sc = eval_bg_sc(rg, with_a3=True, excl=RFb)
            f_jkin24 = load_sc_func(f'sc4_psi{psi_s}.pkl', 'j_kin', (2, 4), frv, C2v, C4v, resp_names=RFb)
            f_jkin22_b = load_sc_func(f'sc4_psi{psi_s}.pkl', 'j_kin', (2, 2), frv, C2v, C4v, resp_names=RFb)
            f_jkin13_b = load_sc_func(f'sc4_psi{psi_s}.pkl', 'j_kin', (1, 3), frv, C2v, C4v, resp_names=RFb)
            c0_rg, dc0_rg = chi00.at(rg)
            c02_0_rg, dc02_0_rg = chi02_0.at(rg)
            c02_2_rg, dc02_2_rg = chi02_2.at(rg)
            c11_rg, dc11_rg = chi11_1.at(rg)

        _sc_zero_cache = [None]
        def lred_b(rv, Z):
            # Z: (2*nb, N) = [b_k', b_k]
            out = ang_int_fn(f24_ae, rv, bg_b_ae, [Z[i] for i in range(2 * nb)], use_phi=use_phi)
            if xv * kTv != 0.0:
                b_vals = [Z[nb + i] for i in range(nb)]
                is_zero = all(not np.any(bv) for bv in b_vals)
                if is_zero and _sc_zero_cache[0] is not None:
                    out = out + _sc_zero_cache[0]
                else:
                    t24 = c0_rg * ang_int_fn(f_jkin24, rv, bg_b_sc, b_vals, use_phi=use_phi)
                    t22_0 = c02_0_rg * ang_int_fn(f_jkin22_b, rv, bg_b_sc, b_vals, use_phi=use_phi)
                    t22_2 = c02_2_rg * ang_int_fn(f_jkin22_b, rv, bg_b_sc, b_vals, use_phi=use_phi, weight_fn=P2_th)
                    t13 = np.zeros(N)
                    if f_jkin13_b is not None:
                        t13 = c11_rg * ang_int_fn(f_jkin13_b, rv, bg_b_sc, b_vals, use_phi=True, weight_fn=Y11_s)
                    sc_tot = (xv * kTv) * (t24 + t22_0 + t22_2 + t13)
                    if is_zero:
                        _sc_zero_cache[0] = sc_tot
                    out = out + sc_tot
            return out

        f0b, glb, Hb, qerr_b = qform_exact(lred_b, rg, 2 * nb)
        yb, yrb, res_b = bvp_hs_variational(sg, SEGS, glb, Hb, nb, [QB[x_] for x_ in RFb], R0)

        def Lb_val(fac=1.0):
            Z = fac * np.vstack([yrb, yb])
            return integ((f0b + np.einsum('in,in->n', glb, Z) + 0.5 * np.einsum('in,ijn,jn->n', Z, Hb, Z)) * rg)
        L_resp = Lb_val(1.0)
        dlam_b = (Lb_val(1.0 + 1e-3) - Lb_val(1.0 - 1e-3)) / (2e-3)

        # Remaining b_k-independent scalar terms in S_phi^{(2,4)}
        L_sc_rem = 0.0
        L_sc_delta = 0.0
        if xv > 0.0:
            f_jstat04 = load_sc_func(f'sc4_psi{psi_s}.pkl', 'j_stat', (0, 4), frv, C2v, C4v)
            f_jkin04 = load_sc_func(f'sc4_psi{psi_s}.pkl', 'j_kin', (0, 4), frv, C2v, C4v)
            f_Krr04 = load_sc_func(f'sc4_psi{psi_s}.pkl', 'Krr', (0, 4), frv, C2v, C4v)
            f_Krr02_p = load_sc_func(f'sc4_psi{psi_s}.pkl', 'Krr', (0, 2), frv, C2v, C4v)
            f_Ktt02_p = load_sc_func(f'sc4_psi{psi_s}.pkl', 'Ktt', (0, 2), frv, C2v, C4v)
            f_Kpp02_p = load_sc_func(f'sc4_psi{psi_s}.pkl', 'Kpp', (0, 2), frv, C2v, C4v)
            bg_sc_full = eval_bg_sc(rg, with_a3=True)

            c20_0v, dc20_0v = chi20_0.at(rg)
            c20_2v, dc20_2v = chi20_2.at(rg)
            P2w = (lambda th_, ph_: 0.5 * (3.0 * np.cos(th_)**2 - 1.0)) if psi_s == '0' else (
                lambda th_, ph_: 0.5 * (3.0 * (np.sin(th_) * np.cos(ph_))**2 - 1.0))
            dP2w_dth = (lambda th_, ph_: -3.0 * np.sin(th_) * np.cos(th_)) if psi_s == '0' else (
                lambda th_, ph_: 3.0 * np.sin(th_) * np.cos(th_) * np.cos(ph_)**2)
            dP2_dth = lambda th_, ph_: -3.0 * np.sin(th_) * np.cos(th_)

            # (a) chi20 * (j_stat04 + kS * j_kin04)
            j04_0 = ang_int_fn(f_jstat04, rg, bg_sc_full, use_phi=use_phi) + kSv * ang_int_fn(f_jkin04, rg, bg_sc_full, use_phi=use_phi)
            j04_2 = ang_int_fn(f_jstat04, rg, bg_sc_full, use_phi=use_phi, weight_fn=P2w) + kSv * ang_int_fn(f_jkin04, rg, bg_sc_full, use_phi=use_phi, weight_fn=P2w)
            rem_a = c20_0v * j04_0 + c20_2v * j04_2

            # (b) -1/(4pi) Krr04 * chi00' * d_r chi20
            rem_b = -(1.0 / (4.0 * np.pi)) * dc0_rg * (
                dc20_0v * ang_int_fn(f_Krr04, rg, bg_sc_full, use_phi=use_phi) +
                dc20_2v * ang_int_fn(f_Krr04, rg, bg_sc_full, use_phi=use_phi, weight_fn=P2w)
            )

            # (c) -1/(4pi) K02^{ab} d_a chi20 d_b chi02
            rem_c_r = -(1.0 / (4.0 * np.pi)) * (
                dc20_0v * dc02_0_rg * ang_int_fn(f_Krr02_p, rg, bg_sc_full, use_phi=use_phi) +
                dc20_0v * dc02_2_rg * ang_int_fn(f_Krr02_p, rg, bg_sc_full, use_phi=use_phi, weight_fn=P2_th) +
                dc20_2v * dc02_0_rg * ang_int_fn(f_Krr02_p, rg, bg_sc_full, use_phi=use_phi, weight_fn=P2w) +
                dc20_2v * dc02_2_rg * ang_int_fn(f_Krr02_p, rg, bg_sc_full, use_phi=use_phi, weight_fn=lambda t, p: P2w(t, p) * P2_th(t, p))
            )
            rem_c_th = -(1.0 / (4.0 * np.pi)) * c20_2v * c02_2_rg * ang_int_fn(
                f_Ktt02_p, rg, bg_sc_full, use_phi=use_phi, weight_fn=lambda t, p: dP2w_dth(t, p) * dP2_dth(t, p)
            )

            # (d) -1/(8pi) K02^{ab} d_a chi11 d_b chi11 (psi=90 only)
            rem_d = np.zeros(N)
            if psi_s == '90':
                rem_d_r = dc11_rg**2 * ang_int_fn(f_Krr02_p, rg, bg_sc_full, use_phi=True, weight_fn=lambda t, p: (np.sin(t) * np.sin(p))**2)
                rem_d_th = c11_rg**2 * ang_int_fn(f_Ktt02_p, rg, bg_sc_full, use_phi=True, weight_fn=lambda t, p: (np.cos(t) * np.sin(p))**2)
                rem_d_ph = c11_rg**2 * ang_int_fn(f_Kpp02_p, rg, bg_sc_full, use_phi=True, weight_fn=lambda t, p: (np.sin(t) * np.cos(p))**2)
                rem_d = -(1.0 / (8.0 * np.pi)) * (rem_d_r + rem_d_th + rem_d_ph)

            L_sc_rem = xv * c0v * integ((rem_a + rem_b + rem_c_r + rem_c_th + rem_d) * rg)

            # (e) Exact EOS kink E2 delta-shell terms
            f_dE2_stat04 = load_sc_func(f'sc4_psi{psi_s}.pkl', 'dE2', 'stat04', frv, C2v, C4v)
            f_dE2_kin24 = load_sc_func(f'sc4_psi{psi_s}.pkl', 'dE2', 'kin24', frv, C2v, C4v, resp_names=RFb)
            yb_spl = PSpl(SEGS, sg, yb)
            for Hk, dE1 in st.eos.E1_jumps():
                if Hk >= st.Hc or abs(dE1) == 0.0:
                    continue
                xk = st.r_of_H(Hk)
                rk_arr = np.array([xk])
                _, mk_, _, _ = bg.at(rk_arr)
                _, Pk_, _, _ = fluid_state(rk_arr)
                abs_dHdr = abs((mk_[0] + 4.0 * np.pi * xk**3 * Pk_[0]) / (xk * (xk - 2.0 * mk_[0])))
                w_kink = dE1 / abs_dHdr
                bg_k = eval_bg_sc(rk_arr, with_a3=True)
                bg_k_b = eval_bg_sc(rk_arr, with_a3=True, excl=RFb)
                bk_val = [np.array([v_]) for v_ in yb_spl(np.log(xk))[:, 0]]
                c0_k = float(chi00.at(rk_arr)[0][0])
                c20_0k = float(chi20_0.at(rk_arr)[0][0])
                c20_2k = float(chi20_2.at(rk_arr)[0][0])
                sh_kin = c0_k * kSv * float(ang_int_fn(f_dE2_kin24, rk_arr, bg_k_b, bk_val, use_phi=use_phi)[0])
                sh_st0 = c20_0k * float(ang_int_fn(f_dE2_stat04, rk_arr, bg_k, use_phi=use_phi)[0])
                sh_st2 = c20_2k * float(ang_int_fn(f_dE2_stat04, rk_arr, bg_k, use_phi=use_phi, weight_fn=P2w)[0])
                L_sc_delta += xv * c0v * w_kink * (sh_kin + sh_st0 + sh_st2)

        # (f) Aether m4l jump delta-shells cancel identically with the [u^r_(1,4)] step jump
        # required by continuity of the orthonormal radial component uhat^r = sqrt(g_rr) u^r
        # (proven to machine precision in verify_coupled_o4_symbolic.py).
        L_ae_delta = 0.0

        L24_res[psi_s] = dict(
            L_resp=L_resp, L_sc_rem=L_sc_rem, L_sc_delta=L_sc_delta, L_ae_delta=L_ae_delta,
            L_smooth=L_resp + L_sc_rem, L_delta=L_sc_delta + L_ae_delta,
            L_tot=L_resp + L_sc_rem + L_sc_delta + L_ae_delta,
            qerr=qerr_b, res=res_b, dlam=dlam_b,
        )
        if verbose:
            r_ = L24_res[psi_s]
            print(f"[6] psi={psi_s}: L_smooth={r_['L_smooth']:.10e} L_sc_delta={r_['L_sc_delta']:.10e} "
                  f"L_ae_delta={r_['L_ae_delta']:.10e} qerr={qerr_b:.1e} res={res_b:.1e} dlam={dlam_b:.2e} ({time.time()-T0:.1f}s)", flush=True)

    B4_smooth = L24_res['0']['L_smooth'] - L24_res['90']['L_smooth']
    B4_delta_sc = L24_res['0']['L_sc_delta'] - L24_res['90']['L_sc_delta']
    B4_delta_ae = L24_res['0']['L_ae_delta'] - L24_res['90']['L_ae_delta']
    B4_delta = B4_delta_sc + B4_delta_ae
    B4 = B4_smooth + B4_delta
    k4_B = B4 / B2 if abs(B2) > 1e-30 else float('nan')
    k4_J = -J3_val / I_val
    k4 = k4_B + k4_J

    out = dict(
        eos=eos, M=float(M), set=setn if isinstance(setn, str) else list(setn),
        mode=mode, par=float(par), x=xv, couplings=cp,
        R=R, Mkm=Mkm, C=Mkm / R, I=I_val, J3=J3_val, C2=C2v, C4=C4v,
        B2=B2, alpha2hat_2=alpha2hat_2,
        B4_smooth=B4_smooth, B4_delta_sc=B4_delta_sc, B4_delta_ae=B4_delta_ae,
        B4_delta=B4_delta, B4=B4,
        k4_B=k4_B, k4_J=k4_J, k4=k4,
        grid=dict(rout10=rout10, rout01=rout01, rresp=rresp, r0fac=r0fac,
                  NR_in=NR_in, NR_out=NR_out, NR_resp=NR_resp, n_th=n_th, n_ph=n_ph, zero_l0=zero_l0),
        diag=dict(res_chi00=res_chi00, res10=res10, res01=res01,
                  qerr_a3=qerr_a3, res_a3=res_a3, dlam_a3=dlam_a3,
                  qerr_b0=L24_res['0']['qerr'], res_b0=L24_res['0']['res'], dlam_b0=L24_res['0']['dlam'],
                  qerr_b90=L24_res['90']['qerr'], res_b90=L24_res['90']['res'], dlam_b90=L24_res['90']['dlam']),
        secs=time.time() - T0,
    )
    if verbose:
        print(f"==> RESULT ({eos} {M} {setn} {mode} {par}): B2={B2:.10e} B4_smooth={B4_smooth:.10e} "
              f"B4_delta={B4_delta:.10e} (sc={B4_delta_sc:.6e}, ae={B4_delta_ae:.6e}) "
              f"B4={B4:.10e} k4={k4:.6f} (k4_B={k4_B:.6f}, k4_J={k4_J:.6f}) [{out['secs']:.1f}s]", flush=True)
    return out

if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--eos', default='SLy')
    ap.add_argument('--M', type=float, default=1.4)
    ap.add_argument('--set', default='b1')
    ap.add_argument('--mode', default='tal')
    ap.add_argument('--par', type=float, default=0.0)
    ap.add_argument('--rresp', type=float, default=200.0)
    ap.add_argument('--NR', type=int, default=2000)
    ap.add_argument('--zero-l0', action='store_true')
    ap.add_argument('--out', default='')
    args = ap.parse_args()
    res = solve_case(eos=args.eos, M=args.M, setn=args.set, mode=args.mode, par=args.par,
                     rresp=args.rresp, NR_resp=args.NR, zero_l0=args.zero_l0)
    if args.out:
        with open(args.out, 'w') as fp:
            json.dump(res, fp, indent=2)
