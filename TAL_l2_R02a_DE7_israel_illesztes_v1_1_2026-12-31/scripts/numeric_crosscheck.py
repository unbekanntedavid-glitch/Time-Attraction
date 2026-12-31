#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Separate numerical arithmetic route (float64 + isolated mpmath working-precision sweep)
using complex-circle FFT/DFT extraction and Newton/Gaussian matrix inversion,
with finiteness enforced before every maximum on every path.
"""
from __future__ import annotations
import cmath
import math
from fractions import Fraction as F
import numpy as np
import mpmath as mp
from surface_fields import profile_spec, COS_TH0, SIN_TH0

# Quantities crosschecked numerically on general_jump (both sides -> jumps):
# K_trace, GHY_jump, Q_trace (Q-type formal diagnostic, IJ-01), J1_norm, J3_tan_t (pulled back to orig surface coords)
QKEYS = ("jump_K_trace", "GHY_jump_density", "Q_trace_formal_diagnostic", "jump_J1_norm", "jump_J3_tan_t")

def _require_finite_np(arr, label):
    a = np.asarray(arr)
    if not np.all(np.isfinite(a.real)) or not np.all(np.isfinite(a.imag)):
        idx = tuple(int(x) for x in np.argwhere(~(np.isfinite(a.real) & np.isfinite(a.imag)))[0])
        raise ValueError(f"non-finite {label} at index {idx}")

def _require_finite_scalar(val, label):
    if isinstance(val, (complex, np.complexfloating)):
        if not (math.isfinite(val.real) and math.isfinite(val.imag)):
            raise ValueError(f"non-finite {label}")
    else:
        if not math.isfinite(float(val)):
            raise ValueError(f"non-finite {label}")

def _eval_side_complex(spec, v, e, s, mode="orig", variation="all", use_mp=False):
    """Evaluate surface geometry on one side at complex (v, e, s) using independent complex-step/first-order
    dual numbers (rho, theta) — strictly separate arithmetic from exact rational JetSpace!
    A 1st-order dual number is a 3-tuple (val, d_rho, d_theta) so d_r and d_theta are exact to working precision
    without finite-difference truncation error!
    """
    if use_mp:
        C = mp.mpc
        Z = mp.mpc(0)
        ONE = mp.mpc(1)
        sq = mp.sqrt
        to_c = lambda fr: mp.mpf(fr.numerator) / mp.mpf(fr.denominator)
    else:
        C = complex
        Z = 0.0j
        ONE = 1.0 + 0.0j
        sq = cmath.sqrt
        to_c = float

    # Dual number (val, d_rho, d_th) arithmetic
    def dconst(x): return (C(x), Z, Z)
    def dadd(a, b): return (a[0] + b[0], a[1] + b[1], a[2] + b[2])
    def dsub(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
    def dneg(a): return (-a[0], -a[1], -a[2])
    def dmul(a, b): return (a[0]*b[0], a[1]*b[0] + a[0]*b[1], a[2]*b[0] + a[0]*b[2])
    def ddiv(a, b):
        inv = ONE / b[0]
        inv2 = inv * inv
        return (a[0]*inv, (a[1]*b[0] - a[0]*b[1])*inv2, (a[2]*b[0] - a[0]*b[2])*inv2)
    def dsqrt(a):
        r = sq(a[0])
        h = ONE / (2 * r)
        return (r, a[1]*h, a[2]*h)
    def dscale(a, k): return (a[0]*k, a[1]*k, a[2]*k)
    def dsum(xs):
        v0, v1, v2 = Z, Z, Z
        for x in xs:
            v0 += x[0]; v1 += x[1]; v2 += x[2]
        return (v0, v1, v2)

    c0 = to_c(COS_TH0)
    s0 = to_c(SIN_TH0)
    ct = (C(c0), Z, C(-s0))
    st = (C(s0), Z, C(c0))
    # P2 = (3 cos^2 - 1)/2, P2' = -3 cos sin
    P2 = dscale(dsub(dscale(dmul(ct, ct), C(3)), dconst(ONE)), C(0.5))
    P2p = dscale(dmul(ct, st), C(-3))
    P3 = dscale(dsub(dscale(dmul(dmul(ct, ct), ct), C(5)), dscale(ct, C(3))), C(0.5))
    Q3 = dscale(dmul(st, dsub(dscale(dmul(ct, ct), C(5)), dconst(ONE))), C(1.5))
    Q1 = st

    xi2 = to_c(spec["xi2"])
    Delta = dscale(P2, e * xi2)
    Delta_th = dscale(P2p, e * xi2)
    dr = dadd((Z, ONE, Z), Delta)
    r = dadd(dconst(to_c(spec["R"])), dr)

    def poly(coeffs):
        c_0, c_1, c_2 = to_c(coeffs[0]), to_c(coeffs[1]), to_c(coeffs[2])
        return dadd(dadd(dconst(c_0), dscale(dr, c_1)), dscale(dmul(dr, dr), c_2 * C(0.5)))

    N = poly(spec["N"]); L = poly(spec["L"])
    H0 = poly(spec["H0"]); H2 = poly(spec["H2"]); KRW = poly(spec["KRW"])
    A1 = poly(spec["A1"]); A3 = poly(spec["A3"])
    ur1 = poly(spec["ur1"]); ur3 = poly(spec["ur3"])
    uth1 = poly(spec["uth1"]); uth3 = poly(spec["uth3"])
    chi = poly(spec["chi"])

    def d_r_val(x): return x[1]
    def d_th_val(x): return x[2] - Delta_th[0] * x[1]

    eP2 = dscale(P2, e)
    g00 = dneg(dmul(dmul(N, N), dadd(dconst(ONE), dmul(eP2, H0))))
    g11 = dmul(dmul(L, L), dadd(dconst(ONE), dmul(eP2, H2)))
    g22 = dmul(dmul(r, r), dadd(dconst(ONE), dmul(eP2, KRW)))
    g33 = dmul(g22, dmul(st, st))
    sh = dadd(dscale(dmul(A1, Q1), v), dscale(dmul(A3, Q3), v**3))

    z = dconst(Z)
    er = ert = dtt = z
    if s != 0 and variation != "none":
        er_f = poly(spec["eps_r"]); ert_f = poly(spec["eps_rt"]); dtt_f = poly(spec["Delta_tt"])
        if variation in ("eps_r", "all", "shift_eps_r"):
            er = dscale(dmul(er_f, P3), v**3)
        if variation in ("eps_rt", "all"):
            ert = dscale(dmul(ert_f, Q3), v**3)
        if variation in ("Delta_tt", "all"):
            dtt = dmul(dtt_f, P2)
        if variation == "shift_eps_r":
            sh = dadd(sh, dscale(dmul(er_f, Q1), v * s))

    g = [[z]*4 for _ in range(4)]
    g[0][0] = g00
    g[0][1] = g[1][0] = dscale(er, s)
    g[0][2] = g[2][0] = sh
    g[1][1] = g11
    g[1][2] = g[2][1] = dscale(ert, s)
    g[2][2] = dadd(g22, dscale(dtt, s))
    g[3][3] = g33

    # Combined aether unit norm
    ur = dadd(dscale(dmul(ur1, ct), v), dscale(dmul(ur3, P3), v**3))
    uth = dadd(dscale(dmul(uth1, Q1), v), dscale(dmul(uth3, Q3), v**3))
    A = dneg(g[0][0])
    lin = dadd(dmul(g[0][1], ur), dmul(g[0][2], uth))
    spatial = dsum([dmul(g[1][1], dmul(ur, ur)), dmul(g[2][2], dmul(uth, uth)), dscale(dmul(g[1][2], dmul(ur, uth)), C(2))])
    ut = ddiv(dadd(lin, dsqrt(dadd(dmul(lin, lin), dmul(A, dadd(spatial, dconst(ONE)))))), A)
    u = [ut, ur, uth, z]

    # Exact dual chi' = d_r(chi) = chi_1 + chi_2*dr
    chip = dadd(dconst(to_c(spec["chi"][1])), dscale(dr, to_c(spec["chi"][2])))
    Cr = dscale(dmul(chip, P3), v**3)
    Cth = dscale(dmul(chi, Q3), v**3)
    C_sigma_th_0 = Cr[0] * Delta_th[0] - Cth[0]

    if mode == "tilde":
        JT = [[dconst(ONE if i == j else Z) for j in range(4)] for i in range(4)]
        JTi = [[dconst(ONE if i == j else Z) for j in range(4)] for i in range(4)]
        JT[0][1] = dneg(Cr); JT[0][2] = Cth
        JTi[0][1] = Cr; JTi[0][2] = dneg(Cth)
        def mm(A_, B_):
            return [[dsum(dmul(A_[i][k], B_[k][j]) for k in range(4)) for j in range(4)] for i in range(4)]
        JTt = [[JT[j][i] for j in range(4)] for i in range(4)]
        g = mm(JTt, mm(g, JT))
        u = [dsum(dmul(JTi[i][k], u[k]) for k in range(4)) for i in range(4)]
    elif mode == "naive":
        g[0][1] = g[1][0] = dsub(g[0][1], dmul(g[0][0], Cr))
        g[0][2] = g[2][0] = dadd(g[0][2], dmul(g[0][0], Cth))
        u = [dsub(dadd(u[0], dmul(Cr, u[1])), dmul(Cth, u[2])), u[1], u[2], u[3]]

    # Invert 4x4 dual matrix g via exact value inverse + dual derivative formula d(g^-1) = -g^-1 (dg) g^-1
    def inv4_val(M):
        if use_mp:
            A_ = mp.matrix([[M[i][j] for j in range(4)] for i in range(4)])
            Ai = A_**(-1)
            return [[Ai[i, j] for j in range(4)] for i in range(4)]
        else:
            A_ = np.array([[M[i][j] for j in range(4)] for i in range(4)], dtype=np.complex128)
            Ai = np.linalg.inv(A_)
            # One Newton refinement step: Ai <- Ai * (2I - A*Ai)
            Ai = Ai @ (2.0 * np.eye(4, dtype=np.complex128) - A_ @ Ai)
            return [[complex(Ai[i, j]) for j in range(4)] for i in range(4)]

    g0 = [[g[i][j][0] for j in range(4)] for i in range(4)]
    gr = [[g[i][j][1] for j in range(4)] for i in range(4)]
    gt = [[g[i][j][2] for j in range(4)] for i in range(4)]
    gi0 = inv4_val(g0)

    # d_r and d_th of g at Sigma:
    g_dr = [[gr[i][j] for j in range(4)] for i in range(4)]
    g_dt = [[gt[i][j] - Delta_th[0] * gr[i][j] for j in range(4)] for i in range(4)]
    # gi dual (needed for d4(n_cov))
    def mm0(A_, B_):
        return [[sum(A_[i][k]*B_[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    gir = [[-x for x in row] for row in mm0(mm0(gi0, gr), gi0)]
    git = [[-x for x in row] for row in mm0(mm0(gi0, gt), gi0)]
    gi = [[(gi0[i][j], gir[i][j], git[i][j]) for j in range(4)] for i in range(4)]

    # Christoffel symbols at Sigma (values only)
    def dg4(i, j, axis):
        if axis == 1: return g_dr[i][j]
        if axis == 2: return g_dt[i][j]
        return Z

    Gam = [[[Z]*4 for _ in range(4)] for _ in range(4)]
    for m in range(4):
        for i in range(4):
            for j in range(i, 4):
                val = Z
                for k in range(4):
                    val += gi0[m][k] * (dg4(k, j, i) + dg4(k, i, j) - dg4(i, j, k)) * C(0.5)
                Gam[m][i][j] = Gam[m][j][i] = val

    # Tangents e_vec (values) and outward normal n_cov (dual, since we need d4(n_cov)!)
    e_vec = [[Z]*4 for _ in range(3)]
    e_vec[0][0] = ONE
    e_vec[1][1] = Delta_th[0]; e_vec[1][2] = ONE
    e_vec[2][3] = ONE

    dPhi = [z, dconst(ONE), dneg(Delta_th), z]
    norm2 = dsum(dmul(gi[i][j], dmul(dPhi[i], dPhi[j])) for i in range(4) for j in range(4))
    inv_norm = ddiv(dconst(ONE), dsqrt(norm2))
    n_cov = [dmul(dPhi[i], inv_norm) for i in range(4)]
    n_con0 = [sum(gi0[i][j]*n_cov[j][0] for j in range(4)) for i in range(4)]

    # Induced 3-metric gamma_ab (values) and 3x3 inverse
    gam = [[sum(g0[m][n]*e_vec[a][m]*e_vec[b][n] for m in range(4) for n in range(4)) for b in range(3)] for a in range(3)]
    if use_mp:
        G3 = mp.matrix([[gam[a][b] for b in range(3)] for a in range(3)])
        G3i = G3**(-1)
        gi3 = [[G3i[a, b] for b in range(3)] for a in range(3)]
        det3 = mp.det(G3)
    else:
        G3 = np.array([[gam[a][b] for b in range(3)] for a in range(3)], dtype=np.complex128)
        G3i = np.linalg.inv(G3)
        gi3 = [[complex(G3i[a, b]) for b in range(3)] for a in range(3)]
        det3 = complex(np.linalg.det(G3))
    sq_gam = sq(-det3)

    # dn_cov[mu][nu] = nabla_mu n_nu (values)
    dn_cov = [[Z]*4 for _ in range(4)]
    for m in range(4):
        for n in range(4):
            val = d_r_val(n_cov[n]) if m == 1 else (d_th_val(n_cov[n]) if m == 2 else Z)
            for l in range(4):
                val -= Gam[l][m][n] * n_cov[l][0]
            dn_cov[m][n] = val

    K_ab = [[sum(e_vec[a][m]*e_vec[b][n]*dn_cov[m][n] for m in range(4) for n in range(4)) for b in range(3)] for a in range(3)]
    K_tr = sum(gi3[a][b]*K_ab[a][b] for a in range(3) for b in range(3))

    # Covariant derivative of u: du[a][m] = nabla_a u^m
    du = [[Z]*4 for _ in range(4)]
    for a in range(4):
        for m in range(4):
            val = d_r_val(u[m]) if a == 1 else (d_th_val(u[m]) if a == 2 else Z)
            for k in range(4):
                val += Gam[m][a][k] * u[k][0]
            du[a][m] = val

    V_low = [[sum(g0[m][c]*du[b][c] for c in range(4)) for m in range(4)] for b in range(4)]
    J1_n = [sum(n_con0[b]*V_low[b][m] for b in range(4)) for m in range(4)]
    J3_n = [sum(n_cov[a][0]*du[m][a] for a in range(4)) for m in range(4)]
    J1_norm = sum(n_con0[m]*J1_n[m] for m in range(4))
    J3_tan_t = sum(e_vec[0][m]*J3_n[m] for m in range(4))  # e_0 = (1,0,0,0), unchanged under pullback P^0_0 = 1!

    return dict(gam=gam, gi3=gi3, sq_gam=sq_gam, K_ab=K_ab, K_tr=K_tr,
                GHY=K_tr*sq_gam, J1_norm=J1_norm, J3_tan_t=J3_tan_t)

def eval_junction_point(config, v, e, s, mode="orig", variation="all", use_mp=False):
    sp_p = profile_spec(config, "plus")
    sp_m = profile_spec(config, "minus")
    gp = _eval_side_complex(sp_p, v, e, s, mode=mode, variation=variation, use_mp=use_mp)
    gm = _eval_side_complex(sp_m, v, e, s, mode=mode, variation=variation, use_mp=use_mp)
    jK = gp["K_tr"] - gm["K_tr"]
    GHY_jump = gm["GHY"] - gp["GHY"]
    # IJ-01: general_jump has [gamma_ab] != 0, so this is the Q-type formal diagnostic
    # Q_ab = -([K_ab] - bar_gam_ab [K]); Q_trace = bar_gi3^{ab} Q_ab with bar_gi3 = average of the
    # two inverse induced metrics (not the inverse of the averaged metric). Not an Israel surface stress.
    bar_gam = [[(gp["gam"][a][b] + gm["gam"][a][b]) * 0.5 for b in range(3)] for a in range(3)]
    bar_gi3 = [[(gp["gi3"][a][b] + gm["gi3"][a][b]) * 0.5 for b in range(3)] for a in range(3)]
    Qd = [[-(gp["K_ab"][a][b] - gm["K_ab"][a][b] - bar_gam[a][b] * jK) for b in range(3)] for a in range(3)]
    Q_tr = sum(bar_gi3[a][b]*Qd[a][b] for a in range(3) for b in range(3))
    return dict(
        jump_K_trace=jK,
        GHY_jump_density=GHY_jump,
        Q_trace_formal_diagnostic=Q_tr,
        jump_J1_norm=gp["J1_norm"] - gm["J1_norm"],
        jump_J3_tan_t=gp["J3_tan_t"] - gm["J3_tan_t"],
    )

def _extract_ref_l1(l1_rec):
    return dict(
        jump_K_trace=l1_rec["jump_K_trace"],
        GHY_jump_density=l1_rec["GHY_jump_density"],
        Q_trace_formal_diagnostic=l1_rec["Q_trace_formal_diagnostic"],
        jump_J1_norm=l1_rec["jump_Jn_norm"]["J1"],
        jump_J3_tan_t=l1_rec["jump_Jn_tan_pb"]["J3"]["t"],
    )

def _extract_ref_l2(l2_rec):
    return dict(
        jump_K_trace=l2_rec["jump_K_trace"],
        GHY_jump_density=l2_rec["GHY_jump_density"],
        Q_trace_formal_diagnostic=l2_rec["Q_trace_formal_diagnostic"],
        jump_J1_norm=l2_rec["jump_Jn_norm"]["J1"],
        jump_J3_tan_t=l2_rec["jump_Jn_tan_pb"]["J3"]["t"],
    )

def run_level1_2d_fft(l1_result, hook=None):
    """2D complex-circle FFT crosscheck for level-1 general_jump (orig, tilde, naive) through O(v^6, eps2^2)."""
    Nv, Ne = 16, 8
    rv, re = 0.22, 0.10
    ref_orig = _extract_ref_l1(l1_result["records"]["general_jump"]["original"])
    out = {}
    overall_abs = 0.0
    overall_scaled = 0.0

    for mode in ("orig", "tilde", "naive"):
        grid = {k: np.zeros((Nv, Ne), dtype=np.complex128) for k in QKEYS}
        for i in range(Nv):
            v = rv * cmath.exp(2j * math.pi * i / Nv)
            for j in range(Ne):
                e = re * cmath.exp(2j * math.pi * j / Ne)
                vals = eval_junction_point("general_jump", v, e, 0.0, mode=mode, variation="none", use_mp=False)
                for k in QKEYS:
                    grid[k][i, j] = vals[k]
        if hook is not None:
            hook("l1_grid", mode, grid)
        max_abs = 0.0
        max_scaled = 0.0
        for k in QKEYS:
            _require_finite_np(grid[k], f"grid in level1_{mode} ({k})")
            Fhat = np.fft.fft2(grid[k]) / (Nv * Ne)
            if hook is not None:
                hook("l1_fourier", mode, k, Fhat)
            _require_finite_np(Fhat, f"Fourier in level1_{mode} ({k})")
            if mode in ("orig", "tilde"):
                ref_map = ref_orig[k]
                for iv in range(7):
                    for ie in range(3):
                        c_num = Fhat[iv, ie] / ((rv ** iv) * (re ** ie))
                        if hook is not None:
                            c_num = hook("l1_scaled", mode, k, iv, ie, c_num)
                        _require_finite_scalar(c_num, f"scaled Fourier in level1_{mode} ({k}, v{iv}_e{ie})")
                        ref_f = float(F(ref_map.get(f"v{iv}_e{ie}", "0")))
                        _require_finite_scalar(ref_f, f"reference in level1_{mode} ({k}, v{iv}_e{ie})")
                        err = abs(c_num - ref_f)
                        if hook is not None:
                            err = hook("l1_err", mode, k, iv, ie, err)
                        _require_finite_scalar(err, f"individual error in level1_{mode} ({k}, v{iv}_e{ie})")
                        sc = err / max(1.0, abs(ref_f))
                        _require_finite_scalar(sc, f"scaled error in level1_{mode} ({k}, v{iv}_e{ie})")
                        if err > max_abs: max_abs = err
                        if sc > max_scaled: max_scaled = sc
            else:
                # For naive, compare against orig + naive_difference
                nd = l1_result["records"]["general_jump"]["naive_difference"]
                if k in ("jump_K_trace", "GHY_jump_density", "Q_trace_formal_diagnostic"):
                    nd_map = nd[k]
                elif k == "jump_J1_norm":
                    nd_map = nd["jump_Jn_norm"]["J1"]
                else:
                    continue
                ref_map = ref_orig[k]
                for iv in range(7):
                    for ie in range(3):
                        c_num = Fhat[iv, ie] / ((rv ** iv) * (re ** ie))
                        _require_finite_scalar(c_num, f"scaled Fourier in level1_naive ({k}, v{iv}_e{ie})")
                        ref_f = float(F(ref_map.get(f"v{iv}_e{ie}", "0")) + F(nd_map.get(f"v{iv}_e{ie}", "0")))
                        err = abs(c_num - ref_f)
                        sc = err / max(1.0, abs(ref_f))
                        _require_finite_scalar(err, f"err level1_naive ({k})")
                        _require_finite_scalar(sc, f"sc level1_naive ({k})")
                        if err > max_abs: max_abs = err
                        if sc > max_scaled: max_scaled = sc

        out[mode] = dict(grid=[Nv, Ne], radii=[rv, re], max_abs_err=float(max_abs), max_scaled_err=float(max_scaled))
        if max_abs > overall_abs: overall_abs = max_abs
        if max_scaled > overall_scaled: overall_scaled = max_scaled
    return dict(modes=out, max_abs_err=float(overall_abs), max_scaled_err=float(overall_scaled))

def run_level2_3d_setting(l2_result, name, Nv, Ne, Ns, rv, re, rs, mp_dps=None, hook=None):
    """Run one 3D complex-circle FFT/DFT setting on general_jump variation='all' through O(v^6, eps2^1, s^2)."""
    ref = _extract_ref_l2(l2_result["records"]["general_jump"]["all"])
    coeffs = {k: {} for k in QKEYS}
    coeffs_hp = {k: {} for k in QKEYS}  # IJ-02: unrounded mpmath coefficients (mpmath settings only)
    max_abs = 0.0
    max_scaled = 0.0

    if mp_dps is None:
        grid = {k: np.zeros((Nv, Ne, Ns), dtype=np.complex128) for k in QKEYS}
        for i in range(Nv):
            v = rv * cmath.exp(2j * math.pi * i / Nv)
            for j in range(Ne):
                e = re * cmath.exp(2j * math.pi * j / Ne)
                for m in range(Ns):
                    s = rs * cmath.exp(2j * math.pi * m / Ns)
                    vals = eval_junction_point("general_jump", v, e, s, mode="orig", variation="all", use_mp=False)
                    for k in QKEYS:
                        grid[k][i, j, m] = vals[k]
        if hook is not None:
            hook("l2_grid", name, grid)
        for k in QKEYS:
            _require_finite_np(grid[k], f"grid in level2_{name} ({k})")
            Fhat = np.fft.fftn(grid[k]) / (Nv * Ne * Ns)
            if hook is not None:
                hook("l2_fourier", name, k, Fhat)
            _require_finite_np(Fhat, f"Fourier in level2_{name} ({k})")
            for iv in range(7):
                for ie in range(2):
                    for is_ in range(3):
                        c_num = Fhat[iv, ie, is_] / ((rv ** iv) * (re ** ie) * (rs ** is_))
                        _require_finite_scalar(c_num, f"scaled Fourier in level2_{name} ({k}, v{iv}_e{ie}_s{is_})")
                        ref_f = float(F(ref[k].get(f"v{iv}_e{ie}_s{is_}", "0")))
                        if hook is not None:
                            ref_f = hook("l2_ref", name, k, iv, ie, is_, ref_f)
                        _require_finite_scalar(ref_f, f"reference in level2_{name} ({k}, v{iv}_e{ie}_s{is_})")
                        err = abs(c_num - ref_f)
                        sc = err / max(1.0, abs(ref_f))
                        _require_finite_scalar(err, f"err in level2_{name}")
                        _require_finite_scalar(sc, f"sc in level2_{name}")
                        coeffs[k][(iv, ie, is_)] = complex(c_num)
                        if err > max_abs: max_abs = err
                        if sc > max_scaled: max_scaled = sc
    else:
        with mp.workdps(mp_dps):
            rv_m, re_m, rs_m = mp.mpf(str(rv)), mp.mpf(str(re)), mp.mpf(str(rs))
            grid = {k: [[[None]*Ns for _ in range(Ne)] for _ in range(Nv)] for k in QKEYS}
            wv = [mp.exp(2j * mp.pi * i / Nv) for i in range(Nv)]
            we = [mp.exp(2j * mp.pi * j / Ne) for j in range(Ne)]
            ws = [mp.exp(2j * mp.pi * m / Ns) for m in range(Ns)]
            for i in range(Nv):
                v = rv_m * wv[i]
                for j in range(Ne):
                    e = re_m * we[j]
                    for m in range(Ns):
                        s = rs_m * ws[m]
                        vals = eval_junction_point("general_jump", v, e, s, mode="orig", variation="all", use_mp=True)
                        for k in QKEYS:
                            val = vals[k]
                            if not (mp.isfinite(val.real) and mp.isfinite(val.imag)):
                                raise ValueError(f"non-finite mpmath grid in level2_{name} ({k}, {i},{j},{m})")
                            grid[k][i][j][m] = val
            invN = mp.mpf(1) / (Nv * Ne * Ns)
            for k in QKEYS:
                for iv in range(7):
                    for ie in range(2):
                        for is_ in range(3):
                            acc = mp.mpc(0)
                            for i in range(Nv):
                                pv = wv[(Nv - (iv * i) % Nv) % Nv]
                                for j in range(Ne):
                                    pe = we[(Ne - (ie * j) % Ne) % Ne]
                                    pve = pv * pe
                                    for m in range(Ns):
                                        ps = ws[(Ns - (is_ * m) % Ns) % Ns]
                                        acc += grid[k][i][j][m] * pve * ps
                            c_num = (acc * invN) / ((rv_m ** iv) * (re_m ** ie) * (rs_m ** is_))
                            if not (mp.isfinite(c_num.real) and mp.isfinite(c_num.imag)):
                                raise ValueError(f"non-finite mpmath coeff in level2_{name} ({k})")
                            rf = F(ref[k].get(f"v{iv}_e{ie}_s{is_}", "0"))
                            ref_m = mp.mpf(rf.numerator) / mp.mpf(rf.denominator)
                            err = float(abs(c_num - ref_m))
                            sc = float(abs(c_num - ref_m) / max(mp.mpf(1), abs(ref_m)))
                            _require_finite_scalar(err, f"mpmath err in level2_{name}")
                            _require_finite_scalar(sc, f"mpmath sc in level2_{name}")
                            coeffs[k][(iv, ie, is_)] = complex(float(c_num.real), float(c_num.imag))
                            coeffs_hp[k][(iv, ie, is_)] = mp.mpc(c_num)  # IJ-02: keep working precision
                            if err > max_abs: max_abs = err
                            if sc > max_scaled: max_scaled = sc

    return dict(
        precision="float64" if mp_dps is None else f"mpmath_wp{mp_dps}",
        grid=[Nv, Ne, Ns],
        radii=[rv, re, rs],
        max_abs_err=max_abs,
        max_scaled_err=max_scaled,
        _coeffs=coeffs,
        _coeffs_hp=coeffs_hp if mp_dps is not None else None,
        _mp_dps=mp_dps,
    )

def _max_diff_between(c1, c2):
    max_abs = 0.0
    max_sc = 0.0
    for k in QKEYS:
        for key, v1 in c1[k].items():
            v2 = c2[k][key]
            d = abs(v1 - v2)
            sc = d / max(1.0, abs(v1), abs(v2))
            _require_finite_scalar(d, f"inter-setting abs diff ({k}, {key})")
            _require_finite_scalar(sc, f"inter-setting scaled diff ({k}, {key})")
            if d > max_abs: max_abs = d
            if sc > max_sc: max_sc = sc
    return dict(max_abs_diff=float(max_abs), max_scaled_diff=float(max_sc))

HP_COMPARE_EXTRA_DPS = 10

def _max_diff_between_hp(s1, s2):
    """IJ-02: inter-precision comparison on the retained high-precision mpmath coefficients.

    The coefficients are compared inside an mpmath context whose working precision is the larger of
    the two settings' working precisions plus HP_COMPARE_EXTRA_DPS guard digits. Only the summary
    maximum differences are converted to binary64 at the end.
    """
    c1, c2 = s1["_coeffs_hp"], s2["_coeffs_hp"]
    if c1 is None or c2 is None:
        raise ValueError("high-precision comparison requires mpmath settings")
    dps = max(s1["_mp_dps"], s2["_mp_dps"]) + HP_COMPARE_EXTRA_DPS
    with mp.workdps(dps):
        max_abs = mp.mpf(0)
        max_sc = mp.mpf(0)
        for k in QKEYS:
            for key, v1 in c1[k].items():
                v2 = c2[k][key]
                for z, lab in ((v1, "first"), (v2, "second")):
                    if not (mp.isfinite(z.real) and mp.isfinite(z.imag)):
                        raise ValueError(f"non-finite high-precision coefficient ({lab}, {k}, {key})")
                d = abs(v1 - v2)
                sc = d / max(mp.mpf(1), abs(v1), abs(v2))
                if not (mp.isfinite(d) and mp.isfinite(sc)):
                    raise ValueError(f"non-finite high-precision inter-setting diff ({k}, {key})")
                if d > max_abs: max_abs = d
                if sc > max_sc: max_sc = sc
        out_abs = float(max_abs)
        out_sc = float(max_sc)
    _require_finite_scalar(out_abs, "high-precision inter-setting abs diff summary")
    _require_finite_scalar(out_sc, "high-precision inter-setting scaled diff summary")
    return dict(
        max_abs_diff=out_abs,
        max_scaled_diff=out_sc,
        comparison_arithmetic="retained mpmath coefficients at their working precision; difference formed in mpmath; only the summary converted to binary64",
        comparison_workdps=dps,
    )

def run(l1_result, l2_result, criteria):
    tol = criteria["numeric_crosscheck_tolerances"]
    l1_num = run_level1_2d_fft(l1_result)

    # Explicitly separated sweeps (audit reading limit #2):
    # 1. Sample-count sweep (float64, fixed radii): A_baseline (14x6x6) vs B_higher_samples (18x8x8)
    # 2. Contour-radius sweep (float64, fixed grid 14x6x6): A_baseline vs C_shifted_radii
    # 3. Isolated working-precision sweep (mpmath, fixed grid 10x4x4 and fixed radii 0.01, 0.0001, 0.001):
    #    D_mp30 (30-digit wp) vs E_mp40 (40-digit wp) vs F_mp60 (60-digit wp)
    sA = run_level2_3d_setting(l2_result, "A_baseline", 14, 6, 6, 0.22, 0.10, 0.12, mp_dps=None)
    sB = run_level2_3d_setting(l2_result, "B_higher_samples", 18, 8, 8, 0.22, 0.10, 0.12, mp_dps=None)
    sC = run_level2_3d_setting(l2_result, "C_shifted_radii", 14, 6, 6, 0.18, 0.08, 0.10, mp_dps=None)
    sD = run_level2_3d_setting(l2_result, "D_mp30", 12, 5, 5, 0.05, 0.005, 0.01, mp_dps=30)
    sE = run_level2_3d_setting(l2_result, "E_mp40", 12, 5, 5, 0.05, 0.005, 0.01, mp_dps=40)
    sF = run_level2_3d_setting(l2_result, "F_mp60", 12, 5, 5, 0.05, 0.005, 0.01, mp_dps=60)

    # A/B/C are float64 settings; their coefficients are binary64 by construction.
    sweep_samples = _max_diff_between(sA["_coeffs"], sB["_coeffs"])
    sweep_radii = _max_diff_between(sA["_coeffs"], sC["_coeffs"])
    # IJ-02: D/E/F are compared on retained high-precision coefficients, not on binary64 exports.
    sweep_prec_30_40 = _max_diff_between_hp(sD, sE)
    sweep_prec_40_60 = _max_diff_between_hp(sE, sF)

    settings = {}
    for name, s in (("A_baseline", sA), ("B_higher_samples", sB), ("C_shifted_radii", sC),
                    ("D_mp30", sD), ("E_mp40", sE), ("F_mp60", sF)):
        settings[name] = {k: v for k, v in s.items() if k not in ("_coeffs", "_coeffs_hp", "_mp_dps")}

    checks = dict(
        num_l1_2d_fft_within_tol=bool(l1_num["max_scaled_err"] <= tol["level1_2d_fft_float64_max_scaled_err"]),
        num_l2_A_baseline_within_tol=bool(sA["max_scaled_err"] <= tol["level2_float64_baseline_max_scaled_err"]),
        num_l2_B_higher_samples_within_tol=bool(sB["max_scaled_err"] <= tol["level2_float64_higher_samples_max_scaled_err"]),
        num_l2_C_shifted_radii_within_tol=bool(sC["max_scaled_err"] <= tol["level2_float64_shifted_radii_max_scaled_err"]),
        num_l2_D_mp30_within_tol=bool(sD["max_scaled_err"] <= tol["level2_mpmath_wp30_max_scaled_err"]),
        num_l2_E_mp40_within_tol=bool(sE["max_scaled_err"] <= tol["level2_mpmath_wp40_max_scaled_err"]),
        num_l2_F_mp60_within_tol=bool(sF["max_scaled_err"] <= tol["level2_mpmath_wp60_max_scaled_err"]),
        num_l2_sample_sweep_stable=bool(sweep_samples["max_scaled_diff"] <= tol["inter_setting_sample_sweep_max_scaled_diff"]),
        num_l2_radius_sweep_stable=bool(sweep_radii["max_scaled_diff"] <= tol["inter_setting_radius_sweep_max_scaled_diff"]),
        num_l2_isolated_prec_30_40_stable=bool(sweep_prec_30_40["max_scaled_diff"] <= tol["inter_setting_isolated_precision_sweep_max_scaled_diff"]),
        num_l2_isolated_prec_40_60_stable=bool(sweep_prec_40_60["max_scaled_diff"] <= tol["inter_setting_isolated_precision_sweep_max_scaled_diff"]),
    )

    return dict(
        note="Separate numerical route (dual-number complex arithmetic + Newton/Gaussian inversion + FFT/DFT) with finiteness enforced before every maximum. Working precision (mpmath 30/40/60 digits) is varied in isolation at fixed grid (12x5x5) and fixed radii (0.05, 0.005, 0.01); working precision is not claimed to equal correct output digits.",
        level1_2d_fft=l1_num,
        level2_combined_3d_fft=dict(
            settings=settings,
            isolated_sweeps=dict(
                sample_count_A_vs_B=sweep_samples,
                contour_radius_A_vs_C=sweep_radii,
                working_precision_D30_vs_E40=sweep_prec_30_40,
                working_precision_E40_vs_F60=sweep_prec_40_60,
            ),
        ),
        checks=checks,
    )
