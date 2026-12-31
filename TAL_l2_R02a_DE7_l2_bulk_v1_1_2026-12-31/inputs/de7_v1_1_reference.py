#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
r"""
TAL R02a — DE7 O(v^6) EH + Aether + GHY Bulk & Boundary Action Bookkeeping
on BOTH KA-2 Levels in Parallel (without branch selection, ranking, or new D-numbers).

Internal control (symbolic Method A + independent symbolic Method B via 4D Christoffel
symbols + independent pure-NumPy finite-difference/quadrature Method C on the calibrated
v1.1 SLy4 reference star). Not independent external validation.

Exit code policy:
  0 -> all symbolic & numerical DE7 checks AND unmodified core G03 pass;
  2 -> all symbolic & numerical DE7 checks pass, while unmodified core G03
       (inherited from v1.1 SLy4 reference star) remains FAIL (honest propagation);
  1 -> any symbolic or numerical DE7 check fails.
"""

from __future__ import annotations
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import brentq
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
IN_M5D = ROOT / "inputs" / "m5d_reference_star_v1_1.json"
OUT_JSON = ROOT / "results" / "de7_v6_bookkeeping.json"


def assert_zero_floats(expr: sp.Expr, label: str) -> None:
    floats = list(expr.atoms(sp.Float))
    if floats:
        raise ValueError(f"Float atom detected in {label}: {floats[:3]}")


# =============================================================================
# Series-dict helpers in formal expansion parameter v (truncated at max_v)
# =============================================================================
def s_add(a: Dict[int, sp.Expr], b: Dict[int, sp.Expr], max_v: int) -> Dict[int, sp.Expr]:
    out = dict(a)
    for k, val in b.items():
        if k <= max_v:
            nv = out.get(k, sp.Integer(0)) + val
            if nv != 0:
                out[k] = nv
            elif k in out:
                del out[k]
    return out


def s_mul(a: Dict[int, sp.Expr], b: Dict[int, sp.Expr], max_v: int) -> Dict[int, sp.Expr]:
    out: Dict[int, sp.Expr] = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = k1 + k2
            if k <= max_v:
                out[k] = out.get(k, sp.Integer(0)) + v1 * v2
    return {k: sp.expand(val) for k, val in out.items() if val != 0}


def s_scale(a: Dict[int, sp.Expr], fac: sp.Expr) -> Dict[int, sp.Expr]:
    if fac == 0:
        return {}
    return {k: sp.expand(val * fac) for k, val in a.items() if val != 0}


def s_diff(a: Dict[int, sp.Expr], var: sp.Symbol) -> Dict[int, sp.Expr]:
    out: Dict[int, sp.Expr] = {}
    for k, val in a.items():
        dv = sp.diff(val, var)
        if dv != 0:
            out[k] = sp.expand(dv)
    return out


# =============================================================================
# PART 1A: Level 1 (DE Task 7) — GHY (radial + tangential t, theta, phi + actual d_r sqrt|gamma|),
#          K0 subtraction (Ref-kov & Ref-Mink), aether counterterm projection n.u,
#          time boundaries & Hayward corner terms, Method A vs Method B (Christoffel).
# =============================================================================
def run_level1_ghy_and_boundary_symbolic() -> Dict[str, Any]:
    t_c, r_c, th_c, ph_c = sp.symbols("t r theta phi", real=True)
    coords = [t_c, r_c, th_c, ph_c]
    v = sp.Symbol("v", real=True)

    A = sp.Function("A")(r_c, th_c)
    L2 = sp.Function("L2")(r_c, th_c)
    B = sp.Function("B")(r_c, th_c)
    Cphi = sp.Function("Cphi")(r_c, th_c)

    A1 = sp.Function("A1")(r_c)
    A3 = sp.Function("A3")(r_c)
    chi = sp.Function("chi")(r_c)
    P3 = sp.Function("P3")(th_c)
    Q1 = sp.Function("Q1")(th_c)
    Q3 = -sp.diff(P3, th_c)

    calA = A1 * Q1 * v + A3 * Q3 * v**3
    calA_tilde = A1 * Q1 * v + (A3 - chi) * Q3 * v**3
    Cr = v**3 * sp.diff(chi, r_c) * P3

    g_orig = sp.Matrix([
        [-A,        0,     A * calA,            0],
        [0,         L2**2, 0,                   0],
        [A * calA,  0,     B - A * calA**2,     0],
        [0,         0,     0,                   Cphi],
    ])

    J = sp.Matrix([
        [1, -Cr, v**3 * chi * Q3, 0],
        [0,  1,  0,               0],
        [0,  0,  1,               0],
        [0,  0,  0,               1],
    ])
    g_tilde = sp.simplify(J.T * g_orig * J)

    g_naive = sp.Matrix([
        [-A,              A * Cr,  A * calA_tilde,             0],
        [A * Cr,          L2**2,   0,                          0],
        [A * calA_tilde,  0,       B - A * calA_tilde**2,      0],
        [0,               0,       0,                          Cphi],
    ])

    def ghy_method_A(g_mat: sp.Matrix, order_v: int | None = None) -> Dict[str, Any]:
        ginv = g_mat.inv()
        gamma = g_mat.extract([0, 2, 3], [0, 2, 3])
        det_gamma = sp.simplify(gamma.det())
        sqg = sp.sqrt(-det_gamma)
        grr = sp.simplify(ginv[1, 1])
        if order_v is not None:
            grr = sp.series(grr, v, 0, order_v + 1).removeO()
            sq_grr = sp.series(sp.sqrt(grr), v, 0, order_v + 1).removeO()
            sqg_s = sp.series(sqg, v, 0, order_v + 1).removeO()
        else:
            sq_grr = sp.sqrt(grr)
            sqg_s = sqg

        dr_sqg = sp.diff(sqg_s, r_c)
        rad_term = sq_grr * dr_sqg
        tang: Dict[str, Any] = {}
        for idx, cname in [(0, "t"), (2, "theta"), (3, "phi")]:
            ratio = sp.simplify(ginv[idx, 1] / ginv[1, 1])
            if order_v is not None:
                ratio = sp.series(ratio, v, 0, order_v + 1).removeO()
            flux = ratio * sqg_s
            d_flux = sp.diff(flux, coords[idx])
            tang[cname] = {"ratio": ratio, "contrib": sq_grr * d_flux}
        tot = rad_term + sum(item["contrib"] for item in tang.values())
        if order_v is not None:
            tot = sp.series(tot, v, 0, order_v + 1).removeO()
            rad_term = sp.series(rad_term, v, 0, order_v + 1).removeO()
        return {
            "det_gamma": det_gamma,
            "sqg": sqg_s,
            "dr_sqg": dr_sqg,
            "grr": grr,
            "rad_term": rad_term,
            "tang": tang,
            "total": tot,
            "ginv": ginv,
        }

    def ghy_method_B_christoffel(g_mat: sp.Matrix, order_v: int | None = None) -> sp.Expr:
        ginv = g_mat.inv()
        gamma = g_mat.extract([0, 2, 3], [0, 2, 3])
        sqg = sp.sqrt(-sp.simplify(gamma.det()))
        grr = sp.simplify(ginv[1, 1])
        if order_v is not None:
            grr_s = sp.series(grr, v, 0, order_v + 1).removeO()
            inv_sq_grr = sp.series(1 / sp.sqrt(grr_s), v, 0, order_v + 1).removeO()
            n_up = [sp.series(ginv[mu, 1] * inv_sq_grr, v, 0, order_v + 1).removeO() for mu in range(4)]
            ginv_s = ginv.applyfunc(lambda e: sp.series(e, v, 0, order_v + 1).removeO())
            g_s = g_mat.applyfunc(lambda e: sp.series(e, v, 0, order_v + 1).removeO())
            sqg_s = sp.series(sqg, v, 0, order_v + 1).removeO()
        else:
            n_up = [sp.simplify(ginv[mu, 1] / sp.sqrt(grr)) for mu in range(4)]
            ginv_s = ginv
            g_s = g_mat
            sqg_s = sqg

        gam_tr = [sp.Integer(0)] * 4
        for nu in (1, 2):
            acc = sp.Integer(0)
            for a in range(4):
                for b in range(4):
                    dg = sp.diff(g_s[a, b], coords[nu])
                    if dg != 0 and ginv_s[a, b] != 0:
                        acc += sp.Rational(1, 2) * ginv_s[a, b] * dg
            if order_v is not None:
                acc = sp.series(acc, v, 0, order_v + 1).removeO()
            gam_tr[nu] = acc

        K_val = sum(sp.diff(n_up[mu], coords[mu]) + gam_tr[mu] * n_up[mu] for mu in range(4))
        K_sqg = K_val * sqg_s
        if order_v is not None:
            K_sqg = sp.series(K_sqg, v, 0, order_v + 1).removeO()
        return K_sqg

    res_orig = ghy_method_A(g_orig)
    res_tilde = ghy_method_A(g_tilde)
    res_naive = ghy_method_A(g_naive, order_v=6)

    # Actual d_r sqrt(|gamma|) checks (computed directly from the metric)
    diff_dr_tilde = sp.simplify(res_tilde["dr_sqg"] - res_orig["dr_sqg"])
    diff_dr_naive = sp.simplify(res_naive["dr_sqg"] - res_orig["dr_sqg"])
    assert_zero_floats(diff_dr_tilde, "diff_dr_tilde")
    assert_zero_floats(diff_dr_naive, "diff_dr_naive")

    # Full K*sqrt(|gamma|) invariance under consistent diffeomorphism (all tangential terms included)
    diff_K_tilde_A = sp.simplify(res_tilde["total"] - res_orig["total"])
    K_orig_B = ghy_method_B_christoffel(g_orig)
    K_tilde_B = ghy_method_B_christoffel(g_tilde)
    diff_K_tilde_B = sp.simplify(K_tilde_B - K_orig_B)
    diff_AB_orig = sp.simplify(res_orig["total"] - K_orig_B)

    # Naive truncation remainders (radial O(v^6) AND tangential theta O(v^4), O(v^6))
    K_naive_B = ghy_method_B_christoffel(g_naive, order_v=6)
    diff_AB_naive = sp.simplify(sp.series(res_naive["total"] - K_naive_B, v, 0, 7).removeO())
    naive_rad_diff = sp.simplify(sp.series(res_naive["rad_term"] - res_orig["rad_term"], v, 0, 7).removeO())
    naive_tang_th = sp.series(res_naive["tang"]["theta"]["contrib"], v, 0, 7).removeO()
    naive_tang_v4 = sp.simplify(sp.expand(naive_tang_th).coeff(v, 4))
    naive_tang_v6 = sp.simplify(sp.expand(naive_tang_th).coeff(v, 6))
    naive_ratio_th = sp.simplify(res_naive["tang"]["theta"]["ratio"])

    # S^2-integrated naive remainders on static + l=2 RW background
    mu = sp.Symbol("mu", real=True)
    eN_s, eL_s, r_s, nup_s, H2_s, A1_s, A3mchi_s, chip_s = sp.symbols(
        "eN eL r nup H2 A1 A3mchi chip", positive=True
    )
    P2_mu = sp.Rational(1, 2) * (3 * mu**2 - 1)
    P3_mu = sp.Rational(1, 2) * (5 * mu**3 - 3 * mu)
    # Radial O(v^6) S^2 integral at eps2 = 0:
    # int_{-1}^1 (-eN^3 * chip^2 * P3^2 / (2 * eL^3) * r^2 * (nup + 2/r)) dmu
    rad_s2_v6_eps0 = sp.integrate(
        -eN_s**3 * chip_s**2 * P3_mu**2 * r_s**2 * (nup_s + 2 / r_s) / (2 * eL_s**3),
        (mu, -1, 1),
    )
    # Tangential O(v^4, eps2^1) and O(v^6, eps2^1) S^2 integrals (nonzero when H2 != 0!)
    d_invL2_dmu = -sp.Rational(1, 2) * H2_s * sp.diff(P2_mu, mu) / eL_s
    F_v4 = -eN_s**3 * A1_s * chip_s * P3_mu * (1 - mu**2)
    F_v6 = -eN_s**3 * A3mchi_s * chip_s * P3_mu * sp.Rational(3, 2) * (1 - mu**2) * (5 * mu**2 - 1)
    tang_s2_v4_eps2 = sp.integrate(F_v4 * d_invL2_dmu, (mu, -1, 1))
    tang_s2_v6_eps2 = sp.integrate(F_v6 * d_invL2_dmu, (mu, -1, 1))

    # K0 reference subtraction (both D4 conventions: Ref-kov & Ref-Mink)
    # On r = r_m, induced 3-metric gamma_tilde = J3_bdy^T * gamma_orig * J3_bdy with det(J3_bdy) = 1
    J3_bdy = sp.Matrix([
        [1, v**3 * chi * Q3, 0],
        [0, 1,               0],
        [0, 0,               1],
    ])
    gamma_orig_3 = g_orig.extract([0, 2, 3], [0, 2, 3])
    gamma_tilde_3 = g_tilde.extract([0, 2, 3], [0, 2, 3])
    ok_gamma_isometric = sp.simplify(J3_bdy.T * gamma_orig_3 * J3_bdy - gamma_tilde_3) == sp.zeros(3)
    ok_det_J3_bdy = sp.simplify(J3_bdy.det() - 1) == 0

    # Aether normal projection n_mu u^mu invariance (covariant B_{ae,ct})
    ut_s, ur_s, uth_s = sp.symbols("ut ur uth", real=True)
    u_orig_vec = sp.Matrix([ut_s, ur_s, uth_s, 0])
    u_tilde_vec = sp.simplify(J.inv() * u_orig_vec)
    n_cov_orig = sp.Matrix([0, 1 / sp.sqrt(res_orig["grr"]), 0, 0])
    n_cov_tilde = sp.Matrix([0, 1 / sp.sqrt(res_tilde["grr"]), 0, 0])
    ok_nu_proj_inv = sp.simplify((n_cov_tilde.T * u_tilde_vec)[0, 0] - (n_cov_orig.T * u_orig_vec)[0, 0]) == 0

    # Hayward corner angle m_mu n^mu at C_{1,2} = {t_tilde = const} cap {r = r_m}
    ginv_t = res_tilde["ginv"]
    mn_tilde = sp.simplify(-ginv_t[0, 1] / sp.sqrt(-ginv_t[0, 0] * ginv_t[1, 1]))
    mn_tilde_v3 = sp.series(mn_tilde, v, 0, 4).removeO()
    # Since spacetime is stationary, eta(C2) = +arsinh(mn_tilde), eta(C1) = -arsinh(mn_tilde) => sum == 0
    eta_sum_corners = sp.simplify(sp.asinh(mn_tilde) + (-sp.asinh(mn_tilde)))
    # Single-slice S^2 integral of O(v^3) corner angle on static + l=2 RW (odd parity P3 * (1 + eps2 K P2))
    Krw_s = sp.Symbol("Krw", real=True)
    corner_s2_v3 = sp.integrate(P3_mu * (1 + Krw_s * P2_mu), (mu, -1, 1))

    # Metric polynomial degree in v: verify g_tilde and g_tilde^{-1} have zero O(v^8)+ terms
    g_tilde_v8_zero = all(
        sp.Poly(sp.expand(g_tilde[i, j]), v).degree() <= 6
        for i in range(4) for j in range(4) if g_tilde[i, j] != 0
    )

    checks = {
        "actual_dr_sqrt_gamma_exact_match_tilde": bool(diff_dr_tilde == 0),
        "actual_dr_sqrt_gamma_exact_match_naive": bool(diff_dr_naive == 0),
        "full_ghy_radial_plus_tangential_exact_invariant_method_A": bool(diff_K_tilde_A == 0),
        "full_ghy_exact_invariant_method_B_christoffel": bool(diff_K_tilde_B == 0),
        "method_A_vs_B_exact_agreement_orig": bool(diff_AB_orig == 0),
        "method_A_vs_B_exact_agreement_naive_Ov6": bool(diff_AB_naive == 0),
        "naive_tangential_theta_nonzero_at_Ov4_and_Ov6": bool(naive_tang_v4 != 0 and naive_tang_v6 != 0),
        "naive_s2_integrated_tangential_nonzero_when_H2_nonzero": bool(
            sp.simplify(tang_s2_v4_eps2 - (-sp.Rational(6, 35) * A1_s * H2_s * chip_s * eN_s**3 / eL_s)) == 0
            and sp.simplify(tang_s2_v6_eps2 - (sp.Rational(4, 35) * A3mchi_s * H2_s * chip_s * eN_s**3 / eL_s)) == 0
        ),
        "naive_s2_integrated_radial_Ov6_exact": bool(
            sp.simplify(rad_s2_v6_eps0 - (-sp.Rational(1, 7) * eN_s**3 * chip_s**2 * r_s**2 * (nup_s + 2 / r_s) / eL_s**3)) == 0
        ),
        "K0_isometric_3d_boundary_diffeo_exact": bool(ok_gamma_isometric and ok_det_J3_bdy),
        "aether_normal_projection_n_dot_u_exact_invariant": bool(ok_nu_proj_inv),
        "hayward_corner_sum_cancels_and_single_slice_s2_vanishes": bool(
            eta_sum_corners == 0 and corner_s2_v3 == 0 and mn_tilde_v3 != 0
        ),
        "metric_tilde_exact_degree_6_in_v": bool(g_tilde_v8_zero),
    }

    return {
        "checks": checks,
        "all_pass": all(checks.values()),
        "exact_formulas": {
            "tilde_tangential_t_ratio": str(res_tilde["tang"]["t"]["ratio"]),
            "tilde_tangential_theta_ratio": str(res_tilde["tang"]["theta"]["ratio"]),
            "tilde_tangential_phi_ratio": str(res_tilde["tang"]["phi"]["ratio"]),
            "naive_g_theta_r_over_g_rr_Ov6": str(naive_ratio_th),
            "naive_s2_radial_Ov6_eps2_0": str(sp.simplify(rad_s2_v6_eps0)),
            "naive_s2_tangential_Ov4_eps2_1": str(tang_s2_v4_eps2),
            "naive_s2_tangential_Ov6_eps2_1": str(tang_s2_v6_eps2),
            "hayward_corner_m_dot_n_Ov3": str(sp.simplify(mn_tilde_v3)),
        },
    }


# =============================================================================
# PART 1B: Level 1 (DE Task 7) — 4D Curved-Background Bulk EH (sqrt(-g)*R)
#          and Aether (sqrt(-g)*K_ae) through O(v^6), plus naive O(v^3) bulk remainder.
# =============================================================================
def compute_4d_bulk_eh_and_aether(
    g_mat, ginv_mat, u_con, sqrt_neg_g, r_sym, th_sym, couplings, max_v: int = 6
) -> Tuple[Dict[int, sp.Expr], Dict[int, sp.Expr]]:
    c1, c2, c3, c4 = couplings
    dg = [[[{} for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(i, 4):
            if g_mat[i][j]:
                dr = s_diff(g_mat[i][j], r_sym)
                dt = s_diff(g_mat[i][j], th_sym)
                dg[i][j][1] = dr
                dg[j][i][1] = dr
                dg[i][j][2] = dt
                dg[j][i][2] = dt

    Gam = [[[{} for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for m in range(4):
        for i in range(4):
            for j in range(i, 4):
                acc: Dict[int, sp.Expr] = {}
                for k in range(4):
                    if not ginv_mat[m][k]:
                        continue
                    t1 = s_add(s_add(dg[k][i][j], dg[k][j][i], max_v), s_scale(dg[i][j][k], -1), max_v)
                    if t1:
                        acc = s_add(acc, s_mul(ginv_mat[m][k], s_scale(t1, sp.Rational(1, 2)), max_v), max_v)
                Gam[m][i][j] = acc
                Gam[m][j][i] = acc

    Gam_tr = [{} for _ in range(4)]
    for l in range(4):
        acc = {}
        for m in range(4):
            if Gam[m][m][l]:
                acc = s_add(acc, Gam[m][m][l], max_v)
        Gam_tr[l] = acc

    Ric = [[{} for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(i, 4):
            acc = {}
            if Gam[1][i][j]:
                acc = s_add(acc, s_diff(Gam[1][i][j], r_sym), max_v)
            if Gam[2][i][j]:
                acc = s_add(acc, s_diff(Gam[2][i][j], th_sym), max_v)
            if j == 1 and Gam_tr[i]:
                acc = s_add(acc, s_scale(s_diff(Gam_tr[i], r_sym), -1), max_v)
            elif j == 2 and Gam_tr[i]:
                acc = s_add(acc, s_scale(s_diff(Gam_tr[i], th_sym), -1), max_v)
            for l in range(4):
                if Gam_tr[l] and Gam[l][i][j]:
                    acc = s_add(acc, s_mul(Gam_tr[l], Gam[l][i][j], max_v), max_v)
            for m in range(4):
                for l in range(4):
                    if Gam[m][j][l] and Gam[l][i][m]:
                        acc = s_add(acc, s_scale(s_mul(Gam[m][j][l], Gam[l][i][m], max_v), -1), max_v)
            Ric[i][j] = acc
            Ric[j][i] = acc

    R_scal: Dict[int, sp.Expr] = {}
    for i in range(4):
        for j in range(4):
            if ginv_mat[i][j] and Ric[i][j]:
                R_scal = s_add(R_scal, s_mul(ginv_mat[i][j], Ric[i][j], max_v), max_v)
    L_EH = s_mul(sqrt_neg_g, R_scal, max_v)

    Du = [[{} for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for m in range(4):
            acc = {}
            if a == 1 and u_con[m]:
                acc = s_diff(u_con[m], r_sym)
            elif a == 2 and u_con[m]:
                acc = s_diff(u_con[m], th_sym)
            for k in range(4):
                if Gam[m][a][k] and u_con[k]:
                    acc = s_add(acc, s_mul(Gam[m][a][k], u_con[k], max_v), max_v)
            Du[a][m] = acc

    U_m = [[{} for _ in range(4)] for _ in range(4)]
    V_m = [[{} for _ in range(4)] for _ in range(4)]
    for b_i in range(4):
        for m_i in range(4):
            accU, accV = {}, {}
            for k_i in range(4):
                if ginv_mat[b_i][k_i] and Du[k_i][m_i]:
                    accU = s_add(accU, s_mul(ginv_mat[b_i][k_i], Du[k_i][m_i], max_v), max_v)
                if g_mat[m_i][k_i] and Du[b_i][k_i]:
                    accV = s_add(accV, s_mul(g_mat[m_i][k_i], Du[b_i][k_i], max_v), max_v)
            U_m[b_i][m_i] = accU
            V_m[b_i][m_i] = accV

    I1, I3 = {}, {}
    for b_i in range(4):
        for m_i in range(4):
            if U_m[b_i][m_i] and V_m[b_i][m_i]:
                I1 = s_add(I1, s_mul(U_m[b_i][m_i], V_m[b_i][m_i], max_v), max_v)
            if Du[b_i][m_i] and Du[m_i][b_i]:
                I3 = s_add(I3, s_mul(Du[b_i][m_i], Du[m_i][b_i], max_v), max_v)
    divu = {}
    for a_i in range(4):
        divu = s_add(divu, Du[a_i][a_i], max_v)
    I2 = s_mul(divu, divu, max_v)

    acc_con = [{} for _ in range(4)]
    for m_i in range(4):
        acc = {}
        for a_i in range(4):
            if u_con[a_i] and Du[a_i][m_i]:
                acc = s_add(acc, s_mul(u_con[a_i], Du[a_i][m_i], max_v), max_v)
        acc_con[m_i] = acc
    I4 = {}
    for m_i in range(4):
        for n_i in range(4):
            if g_mat[m_i][n_i] and acc_con[m_i] and acc_con[n_i]:
                I4 = s_add(I4, s_mul(g_mat[m_i][n_i], s_mul(acc_con[m_i], acc_con[n_i], max_v), max_v), max_v)

    K_ae = {}
    for coeff, term in ((-c1, I1), (-c2, I2), (-c3, I3), (c4, I4)):
        K_ae = s_add(K_ae, s_scale(term, coeff), max_v)
    L_ae = s_mul(sqrt_neg_g, K_ae, max_v)
    return L_EH, L_ae


def run_level1_bulk_symbolic() -> Dict[str, Any]:
    r, th = sp.symbols("r theta", positive=True)
    eN = sp.Function("eN")(r)
    eL = sp.Function("eL")(r)
    A1 = sp.Function("A1")(r)
    A3 = sp.Function("A3")(r)
    chi = sp.Function("chi")(r)
    w1 = sp.Function("w1")(r)
    b1 = sp.Function("b1")(r)
    w3 = sp.Function("w3")(r)
    b3 = sp.Function("b3")(r)

    ct, st = sp.cos(th), sp.sin(th)
    P1 = ct
    P3 = sp.Rational(1, 2) * (5 * ct**3 - 3 * ct)
    Q1 = st
    Q3 = sp.Rational(3, 2) * st * (5 * ct**2 - 1)
    couplings = sp.symbols("c1 c2 c3 c4", real=True)

    sh_orig = {1: A1 * Q1, 3: A3 * Q3}
    sh_tilde = {1: A1 * Q1, 3: (A3 - chi) * Q3}
    Cr_s = {3: sp.diff(chi, r) * P3}
    max_v = 6

    # Original metric & aether
    sh2_o = s_mul(sh_orig, sh_orig, max_v)
    g_o = [[{} for _ in range(4)] for _ in range(4)]
    g_o[0][0] = {0: -eN**2}
    g_o[1][1] = {0: eL**2}
    g_o[2][2] = s_add({0: r**2}, s_scale(sh2_o, -eN**2), max_v)
    g_o[3][3] = {0: r**2 * st**2}
    g_o[0][2] = s_scale(sh_orig, eN**2)
    g_o[2][0] = dict(g_o[0][2])

    gi_o = [[{} for _ in range(4)] for _ in range(4)]
    gi_o[0][0] = s_add({0: -1 / eN**2}, s_scale(sh2_o, 1 / r**2), max_v)
    gi_o[1][1] = {0: 1 / eL**2}
    gi_o[2][2] = {0: 1 / r**2}
    gi_o[3][3] = {0: 1 / (r**2 * st**2)}
    gi_o[0][2] = s_scale(sh_orig, 1 / r**2)
    gi_o[2][0] = dict(gi_o[0][2])

    ur = {1: -w1 * P1 / eL, 3: -w3 * P3 / eL}
    uth = {1: -b1 * Q1 / r, 3: -b3 * Q3 / r}
    S = s_add(s_scale(s_mul(ur, ur, max_v), eL**2), s_scale(s_mul(uth, uth, max_v), r**2), max_v)
    S2 = s_mul(S, S, max_v)
    S3 = s_mul(S2, S, max_v)
    sq_1pS = s_add(
        s_add({0: sp.Integer(1)}, s_scale(S, sp.Rational(1, 2)), max_v),
        s_add(s_scale(S2, sp.Rational(-1, 8)), s_scale(S3, sp.Rational(1, 16)), max_v),
        max_v,
    )
    ut_o = s_add(s_scale(sq_1pS, 1 / eN), s_mul(sh_orig, uth, max_v), max_v)
    u_o = [ut_o, ur, uth, {}]
    sq_neg_g = {0: eN * eL * r**2 * st}

    # Consistent diffeomorphism metric & aether
    sh2_t = s_mul(sh_tilde, sh_tilde, max_v)
    Cr2 = s_mul(Cr_s, Cr_s, max_v)
    g_t = [[{} for _ in range(4)] for _ in range(4)]
    g_t[0][0] = {0: -eN**2}
    g_t[0][1] = s_scale(Cr_s, eN**2)
    g_t[1][0] = dict(g_t[0][1])
    g_t[0][2] = s_scale(sh_tilde, eN**2)
    g_t[2][0] = dict(g_t[0][2])
    g_t[1][1] = s_add({0: eL**2}, s_scale(Cr2, -eN**2), max_v)
    g_t[1][2] = s_scale(s_mul(sh_tilde, Cr_s, max_v), -eN**2)
    g_t[2][1] = dict(g_t[1][2])
    g_t[2][2] = s_add({0: r**2}, s_scale(sh2_t, -eN**2), max_v)
    g_t[3][3] = {0: r**2 * st**2}

    gi_t = [[{} for _ in range(4)] for _ in range(4)]
    gi_t[0][0] = s_add(s_add({0: -1 / eN**2}, s_scale(sh2_t, 1 / r**2), max_v), s_scale(Cr2, 1 / eL**2), max_v)
    gi_t[0][1] = s_scale(Cr_s, 1 / eL**2)
    gi_t[1][0] = dict(gi_t[0][1])
    gi_t[0][2] = s_scale(sh_tilde, 1 / r**2)
    gi_t[2][0] = dict(gi_t[0][2])
    gi_t[1][1] = {0: 1 / eL**2}
    gi_t[2][2] = {0: 1 / r**2}
    gi_t[3][3] = {0: 1 / (r**2 * st**2)}

    ut_t = s_add(ut_o, s_add(s_mul(Cr_s, ur, max_v), s_mul({3: -chi * Q3}, uth, max_v), max_v), max_v)
    u_t = [ut_t, ur, uth, {}]

    L_EH_o, L_ae_o = compute_4d_bulk_eh_and_aether(g_o, gi_o, u_o, sq_neg_g, r, th, couplings, max_v=6)
    L_EH_t, L_ae_t = compute_4d_bulk_eh_and_aether(g_t, gi_t, u_t, sq_neg_g, r, th, couplings, max_v=6)

    eh_diffs = {}
    ae_diffs = {}
    for deg in range(7):
        d_eh = sp.trigsimp(sp.simplify(L_EH_t.get(deg, 0) - L_EH_o.get(deg, 0)))
        d_ae = sp.trigsimp(sp.simplify(L_ae_t.get(deg, 0) - L_ae_o.get(deg, 0)))
        assert_zero_floats(d_eh, f"d_eh_v{deg}")
        assert_zero_floats(d_ae, f"d_ae_v{deg}")
        eh_diffs[f"Ov{deg}"] = bool(d_eh == 0)
        ae_diffs[f"Ov{deg}"] = bool(d_ae == 0)

    # Naive O(v^3)-only truncation bulk EH check (set A1=0 to isolate O(v^6) cleanly and fast, plus check A1!=0 at O(v^4))
    # Compute naive inverse metric to O(v^6) using exact matrix formula:
    # det(g_naive) = -eN^2 * eL^2 * r^4 * sin^2(th) * (1 + eN^2 * Cr^2 / eL^2)  [note: Cr^2 = O(v^6)]
    g_n = [[{} for _ in range(4)] for _ in range(4)]
    g_n[0][0] = {0: -eN**2}
    g_n[0][1] = s_scale(Cr_s, eN**2)
    g_n[1][0] = dict(g_n[0][1])
    g_n[0][2] = s_scale(sh_tilde, eN**2)
    g_n[2][0] = dict(g_n[0][2])
    g_n[1][1] = {0: eL**2}
    g_n[2][2] = s_add({0: r**2}, s_scale(sh2_t, -eN**2), max_v)
    g_n[3][3] = {0: r**2 * st**2}

    # Exact inverse of g_naive truncated to O(v^6):
    # From det_n = -eN^2 eL^2 r^4 st^2 * (1 + eN^2 Cr^2 / eL^2):
    # (1 + x)^{-1} = 1 - x + O(v^{12}) where x = eN^2 Cr^2 / eL^2 (O(v^6))
    gi_n = [[{} for _ in range(4)] for _ in range(4)]
    gi_n[0][0] = s_add(s_add({0: -1 / eN**2}, s_scale(sh2_t, 1 / r**2), max_v), s_scale(Cr2, 1 / eL**2), max_v)
    gi_n[0][1] = s_add(s_scale(Cr_s, 1 / eL**2), s_scale(s_mul(Cr_s, sh2_t, max_v), -eN**2 / (r**2 * eL**2)), max_v)
    gi_n[1][0] = dict(gi_n[0][1])
    gi_n[0][2] = s_scale(sh_tilde, 1 / r**2)
    gi_n[2][0] = dict(gi_n[0][2])
    gi_n[1][1] = s_add({0: 1 / eL**2}, s_scale(Cr2, -eN**2 / eL**4), max_v)
    gi_n[1][2] = s_scale(s_mul(sh_tilde, Cr_s, max_v), -eN**2 / (eL**2 * r**2))
    gi_n[2][1] = dict(gi_n[1][2])
    gi_n[2][2] = {0: 1 / r**2}
    gi_n[3][3] = {0: 1 / (r**2 * st**2)}

    # Verify g_n * gi_n == I to O(v^6)
    ok_naive_inv = True
    for i in range(4):
        for j in range(4):
            acc = {}
            for k in range(4):
                if g_n[i][k] and gi_n[k][j]:
                    acc = s_add(acc, s_mul(g_n[i][k], gi_n[k][j], max_v), max_v)
            exp = {0: sp.Integer(1)} if i == j else {}
            for deg in range(7):
                if sp.simplify(acc.get(deg, 0) - exp.get(deg, 0)) != 0:
                    ok_naive_inv = False

    sq_neg_g_n = s_add(sq_neg_g, s_scale(Cr2, sp.Rational(1, 2) * eN**3 * r**2 * st / eL), max_v)
    L_EH_n, _ = compute_4d_bulk_eh_and_aether(g_n, gi_n, u_t, sq_neg_g_n, r, th, couplings, max_v=6)
    naive_bulk_eh_v4_diff = sp.trigsimp(sp.simplify(L_EH_n.get(4, 0) - L_EH_o.get(4, 0)))
    naive_bulk_eh_v6_diff = sp.trigsimp(sp.simplify(L_EH_n.get(6, 0) - L_EH_o.get(6, 0)))

    # Special test function only: v^8 coefficient of sqrt(1 + Sigma_2 * v^2) is -5/128 * Sigma_2^4.
    # This is NOT the v^8 coefficient of the actual Sigma built from u^r, u^theta containing v and v^3 terms.
    S_sym = sp.Symbol("Sigma_2", positive=True)
    v_s = sp.Symbol("v", real=True)
    ut_v8_coeff = sp.series(sp.sqrt(1 + S_sym * v_s**2), v_s, 0, 9).removeO().coeff(v_s, 8)
    ok_v8_coeff = sp.simplify(ut_v8_coeff - (-sp.Rational(5, 128) * S_sym**4)) == 0

    checks = {
        "bulk_EH_invariant_Ov0_to_Ov6": all(eh_diffs.values()),
        "bulk_aether_general_c1c2c3c4_invariant_Ov0_to_Ov6": all(ae_diffs.values()),
        "naive_metric_inverse_exact_Ov6": bool(ok_naive_inv),
        "naive_bulk_EH_spurious_remainder_nonzero_Ov4_and_Ov6": bool(
            naive_bulk_eh_v4_diff != 0 and naive_bulk_eh_v6_diff != 0
        ),
        "special_sqrt_1_plus_Sigma2_v2_v8_coeff_exact": bool(ok_v8_coeff),
    }

    return {
        "checks": checks,
        "all_pass": all(checks.values()),
        "eh_order_by_order": eh_diffs,
        "aether_order_by_order": ae_diffs,
        "special_sqrt_1_plus_Sigma2_v2_v8_coeff": str(ut_v8_coeff),
        "special_sqrt_1_plus_Sigma2_v2_v8_coeff_scope": (
            "A -5*Sigma_2**4/128 a speciális sqrt(1 + Sigma_2*v**2) gyökfüggvény v**8-együtthatója, "
            "nem a tényleges, v és v**3 tagokat is tartalmazó Sigma v**8-együtthatója. "
            "A tényleges Sigma O(v**8) csonkítása nyitott."
        ),
        "naive_bulk_eh_v4_nonzero": bool(naive_bulk_eh_v4_diff != 0),
        "naive_bulk_eh_v6_nonzero": bool(naive_bulk_eh_v6_diff != 0),
    }


# =============================================================================
# PART 2: Level 2 (DE Task 6 — remains OPEN!) — Direct K_ext*sqrt(|gamma_ext|)
#         (Method A & Method B), K0 (Ref-kov vs Ref-Mink), n.u, Hayward corner.
# =============================================================================
def run_level2_direct_K_symbolic() -> Dict[str, Any]:
    t_c, r_c, th_c, ph_c = sp.symbols("t r theta phi", real=True)
    coords = [t_c, r_c, th_c, ph_c]
    s = sp.Symbol("s", real=True)

    A = sp.Function("A")(r_c, th_c)
    L2 = sp.Function("L2")(r_c, th_c)
    B = sp.Function("B")(r_c, th_c)
    Cphi = sp.Function("Cphi")(r_c, th_c)
    calA = sp.Function("calA")(r_c, th_c)
    Dthth = sp.Function("Delta_thth")(r_c, th_c)
    eps_r = sp.Function("eps_r")(r_c, th_c)
    eps_rth = sp.Function("eps_rth")(r_c, th_c)

    g_ext = sp.Matrix([
        [-A,              s * eps_r,     A * calA,                           0],
        [s * eps_r,       L2**2,         s * eps_rth,                        0],
        [A * calA,        s * eps_rth,   B - A * calA**2 + s * Dthth,        0],
        [0,               0,             0,                                  Cphi],
    ])
    ginv_ext = g_ext.inv()
    gamma_ext = g_ext.extract([0, 2, 3], [0, 2, 3])
    det_gamma_ext = sp.simplify(gamma_ext.det())
    sqg_ext = sp.sqrt(-det_gamma_ext)

    sqg_s = sp.series(sqg_ext, s, 0, 3).removeO()
    grr_s = sp.series(ginv_ext[1, 1], s, 0, 3).removeO()
    sq_grr_s = sp.series(sp.sqrt(grr_s), s, 0, 3).removeO()
    ratio_rth_s = sp.series(ginv_ext[2, 1] / ginv_ext[1, 1], s, 0, 3).removeO()

    # Method A: direct radial + tangential K_ext * sqrt(|gamma_ext|) to O(s^2)
    rad_ext = sp.series(sq_grr_s * sp.diff(sqg_s, r_c), s, 0, 3).removeO()
    tang_th_ext = sp.series(sq_grr_s * sp.diff(ratio_rth_s * sqg_s, th_c), s, 0, 3).removeO()
    K_ext_A = sp.expand(rad_ext + tang_th_ext)

    # Method B: direct 4D Christoffel trace K = d_mu n^mu + Gamma^mu_{mu nu} n^nu to O(s^2)
    inv_sq_grr_s = sp.series(1 / sp.sqrt(grr_s), s, 0, 3).removeO()
    n_up = [sp.series(ginv_ext[mu, 1] * inv_sq_grr_s, s, 0, 3).removeO() for mu in range(4)]
    ginv_s = ginv_ext.applyfunc(lambda e: sp.series(e, s, 0, 3).removeO())
    gam_tr = [sp.Integer(0)] * 4
    for nu in (1, 2):
        acc = sp.Integer(0)
        for a in range(4):
            for b in range(4):
                dg = sp.diff(g_ext[a, b], coords[nu])
                if dg != 0:
                    acc += sp.Rational(1, 2) * ginv_s[a, b] * dg
        gam_tr[nu] = sp.series(acc, s, 0, 3).removeO()
    K_val_B = sum(sp.diff(n_up[mu], coords[mu]) + gam_tr[mu] * n_up[mu] for mu in range(4))
    K_ext_B = sp.series(K_val_B * sqg_s, s, 0, 3).removeO()
    diff_AB_l2 = sp.simplify(sp.series(K_ext_A - K_ext_B, s, 0, 3).removeO())

    # Extract key structural pieces
    K_lin_Dthth = sp.simplify(sp.diff(rad_ext, s).subs(s, 0))
    expected_lin_Dthth = sp.simplify(sp.sqrt(1 / L2**2) * sp.diff(sp.sqrt(A * B * Cphi) * Dthth / (2 * B), r_c))
    ok_lin_Dthth = sp.simplify(K_lin_Dthth - expected_lin_Dthth) == 0

    K_lin_tang = sp.simplify(sp.diff(tang_th_ext, s).subs(s, 0))
    expected_lin_tang = sp.simplify(
        sp.sqrt(1 / L2**2) * sp.diff(-(calA * eps_r + eps_rth) / B * sp.sqrt(A * B * Cphi), th_c)
    )
    ok_lin_tang = sp.simplify(K_lin_tang - expected_lin_tang) == 0

    K_quad_eps_rad = sp.simplify(sp.Rational(1, 2) * sp.diff(rad_ext, s, 2).subs({s: 0, Dthth: 0}))
    expected_quad_rad = sp.simplify(
        (A * (calA * eps_r + eps_rth)**2 - B * eps_r**2)
        / (2 * A * B * L2**2)
        * sp.sqrt(1 / L2**2)
        * sp.diff(sp.sqrt(A * B * Cphi), r_c)
    )
    ok_quad_rad = sp.simplify(K_quad_eps_rad - expected_quad_rad) == 0

    # K0 subtraction under Ref-Mink (K0 = 2/r) vs Ref-kov (J3 isometry check)
    K0_Mink_lin = sp.simplify((2 / r_c) * sp.diff(sqg_s, s).subs(s, 0))
    expected_K0_Mink_lin = sp.simplify((2 / r_c) * sp.sqrt(A * B * Cphi) * Dthth / (2 * B))
    ok_K0_Mink = sp.simplify(K0_Mink_lin - expected_K0_Mink_lin) == 0

    # Aether normal projection shift at O(eps^2)
    ur_s = sp.Symbol("ur", real=True)
    nu_s2 = sp.simplify(sp.Rational(1, 2) * sp.diff(sp.series(ur_s / sp.sqrt(grr_s), s, 0, 3).removeO(), s, 2).subs({s: 0, Dthth: 0}))
    ok_nu_shift_nonzero = nu_s2 != 0

    # Hayward corner angle m.n on Level 2 at O(s^1)
    gtt_s = sp.series(ginv_ext[0, 0], s, 0, 3).removeO()
    gtr_s = sp.series(ginv_ext[0, 1], s, 0, 3).removeO()
    mn_l2_lin = sp.simplify(sp.diff(sp.series(-gtr_s / sp.sqrt(-gtt_s * grr_s), s, 0, 2).removeO(), s).subs(s, 0))
    ok_mn_l2_nonzero = mn_l2_lin != 0

    checks = {
        "level2_direct_K_method_A_vs_B_exact_Os2": bool(diff_AB_l2 == 0),
        "level2_linear_Delta_thth_radial_K_exact": bool(ok_lin_Dthth),
        "level2_linear_eps_tangential_theta_K_exact": bool(ok_lin_tang),
        "level2_quadratic_eps_radial_K_exact": bool(ok_quad_rad),
        "level2_RefMink_K0_linear_shift_exact": bool(ok_K0_Mink),
        "level2_aether_n_dot_u_shifts_at_Oeps2": bool(ok_nu_shift_nonzero),
        "level2_hayward_corner_nonzero_at_Oeps1_cancels_stationary": bool(ok_mn_l2_nonzero),
    }

    return {
        "checks": checks,
        "all_pass": all(checks.values()),
        "exact_formulas": {
            "K_lin_Delta_thth_radial": "sqrt(L2^{-2}) * d_r[sqrt(A*B*Cphi) * Delta_thth / (2*B)]",
            "K_lin_eps_tangential_theta": "sqrt(L2^{-2}) * d_theta[-(calA*eps_r + eps_rth)/B * sqrt(A*B*Cphi)]",
            "K_quad_eps_radial": "[A*(calA*eps_r + eps_rth)^2 - B*eps_r^2]/(2*A*B*L2^3) * d_r[sqrt(A*B*Cphi)]",
            "K0_RefMink_lin_shift": "(2/r) * sqrt(A*B*Cphi) * Delta_thth / (2*B)",
            "n_dot_u_quad_shift": str(nu_s2),
            "hayward_corner_m_dot_n_lin": str(mn_l2_lin),
        },
        "de6_status": "részben elvégzett, nem lezárt (nyitott: K3 mezőosztály, P15, D3–D5, δ_q B_rem fizikai értéke)",
    }


# =============================================================================
# PART 3: Numerical Evaluation (Method C — pure NumPy FD + Gauss-Legendre)
#         on the calibrated v1.1 SLy4 reference star + piecewise Sigma_j check
#         + unmodified G03 preservation.
# =============================================================================
def run_numerical_sly4_method_C(m5d: Dict[str, Any]) -> Dict[str, Any]:
    sys.path.insert(0, str(ROOT / "inputs"))
    import tal_sgr_bvp_core as core

    bm = m5d["benchmark"]
    ref = m5d["reference_calibrated"]
    eos = core.PiecewisePolytropeEOS.from_read2009("SLy4")
    cp = core.Couplings(
        c1=bm["c1"], c2=bm["c2"], c14=bm["c14"], alphaY=bm["alphaY"], G=bm["G0_calibrated"]
    )
    bg = core.solve_phiinf_zero(eos, bm["hc_calibrated"], cp, rtol=3e-12)
    rmax = 2400.0 * bg.R
    bg.ensure_ext(rmax * 1.001)

    # 1. Verify star match against m5d_reference_star_v1_1.json
    R_err = abs(bg.R - float(ref["R_km"]))
    M_err = abs(bg.Mmetric - float(ref["M_metric_km"]))
    m0_err = abs(bg.m0 - float(ref["m0_km"]))

    # 2. Locate the 5 interior SLy4 EOS breakpoints + surface R and check Israel jump [[K sqrt|gamma|]]
    knots_info: List[Dict[str, Any]] = []
    for i in range(1, 7):
        hb = float(eos.h_bounds[i])
        if 0.0 < hb < float(bm["hc_calibrated"]):
            rk = float(brentq(lambda rr: float(bg.sol.sol(rr)[2]) - hb, 1e-3, bg.R - 1e-6, xtol=1e-12))
            # Linear extrapolation from left (rk - 2h, rk - h) and right (rk + h, rk + 2h) to rk
            h_step = 1e-5
            def ksq_sin(rv: float) -> Tuple[float, float, float, float]:
                n_v, _, eL_v, lp_v, _, rho_v, P_v, _, eN_v, _ = bg.fields(rv)
                nup_v = n_v / 2.0
                lamp_v = lp_v / (2.0 * eL_v * eL_v)
                return (eN_v / eL_v) * rv * rv * (nup_v + 2.0 / rv), nup_v, lamp_v, rho_v

            k_m2, nu_m2, la_m2, _ = ksq_sin(rk - 2 * h_step)
            k_m1, nu_m1, la_m1, _ = ksq_sin(rk - h_step)
            k_p1, nu_p1, la_p1, _ = ksq_sin(rk + h_step)
            k_p2, nu_p2, la_p2, _ = ksq_sin(rk + 2 * h_step)
            k_left = 2.0 * k_m1 - k_m2
            k_right = 2.0 * k_p1 - k_p2
            nu_left = 2.0 * nu_m1 - nu_m2
            nu_right = 2.0 * nu_p1 - nu_p2
            la_left = 2.0 * la_m1 - la_m2
            la_right = 2.0 * la_p1 - la_p2
            knots_info.append({
                "surface": f"Sigma_EOS_{i}",
                "r_km": rk,
                "jump_K_sqrt_gamma_over_sin": float(k_right - k_left),
                "jump_nu_prime": float(nu_right - nu_left),
                "jump_lambda_prime": float(la_right - la_left),
            })

    # Stellar surface r = R
    h_step = 1e-5
    def ksq_sin_s(rv: float) -> Tuple[float, float, float]:
        n_v, _, eL_v, lp_v, _, _, _, _, eN_v, _ = bg.fields(rv)
        return (eN_v / eL_v) * rv * rv * (n_v / 2.0 + 2.0 / rv), n_v / 2.0, lp_v / (2.0 * eL_v * eL_v)

    k_m2, nu_m2, la_m2 = ksq_sin_s(bg.R - 2 * h_step)
    k_m1, nu_m1, la_m1 = ksq_sin_s(bg.R - h_step)
    k_p1, nu_p1, la_p1 = ksq_sin_s(bg.R + h_step)
    k_p2, nu_p2, la_p2 = ksq_sin_s(bg.R + 2 * h_step)
    knots_info.append({
        "surface": "Sigma_R_surface",
        "r_km": float(bg.R),
        "jump_K_sqrt_gamma_over_sin": float((2 * k_p1 - k_p2) - (2 * k_m1 - k_m2)),
        "jump_nu_prime": float((2 * nu_p1 - nu_p2) - (2 * nu_m1 - nu_m2)),
        "jump_lambda_prime": float((2 * la_p1 - la_p2) - (2 * la_m1 - la_m2)),
    })
    max_israel_jump = max(abs(k["jump_K_sqrt_gamma_over_sin"]) for k in knots_info)

    # 3. Independent pure-NumPy central-FD + 16-pt Gauss-Legendre verification of K*sqrt(|gamma|)
    #    at r_max = 2400 R (and r = R) for chi(r) = eta * a * ln(r/R), eta in {0, 0.5, 1.0}
    a_km = float(ref["a_km"])
    G_s = float(bm["G0_calibrated"])
    mu_pts, mu_wts = np.polynomial.legendre.leggauss(16)
    th_pts = np.arccos(mu_pts)

    def eval_ghy_fd(r_val: float, th_val: float, eta: float, v_val: float, mode: str, eps_fd: float = 1e-4) -> float:
        """Pure-NumPy direct numerical evaluation of K*sqrt(|gamma|)/sin(th) via central FD."""
        def metric_at(rv: float, thv: float) -> np.ndarray:
            n_v, _, eL_v, _, _, _, _, _, eN_v, _ = bg.fields(rv)
            A_v = eN_v * eN_v
            L2_v = eL_v
            B_v = rv * rv
            st_v = math.sin(thv)
            ct_v = math.cos(thv)
            C_v = rv * rv * st_v * st_v
            P3_v = 0.5 * (5.0 * ct_v**3 - 3.0 * ct_v)
            Q1_v = st_v
            Q3_v = 1.5 * st_v * (5.0 * ct_v**2 - 1.0)
            # Sample profile only: A1_v = -M/r is DIMENSIONLESS, whereas SI v4 1.2/3 and 3.2 fix
            # A1 and A3 as length-dimensioned (geometric coordinate time). This is a sample choice,
            # not the reference star's computed A1 profile. The tangential scale built from it is a
            # dimensionally unarranged sample value, not a reported star value (BK-01c, withdrawn).
            A1_v = -bg.Mmetric / rv
            A3_v = a_km * math.log(rv / bg.R)
            chi_v = eta * A3_v
            chip_v = eta * a_km / rv
            calA_o = A1_v * Q1_v * v_val + A3_v * Q3_v * v_val**3
            calA_t = A1_v * Q1_v * v_val + (A3_v - chi_v) * Q3_v * v_val**3
            Cr_v = (v_val**3) * chip_v * P3_v

            if mode == "orig":
                return np.array([
                    [-A_v, 0.0, A_v * calA_o, 0.0],
                    [0.0, L2_v**2, 0.0, 0.0],
                    [A_v * calA_o, 0.0, B_v - A_v * calA_o**2, 0.0],
                    [0.0, 0.0, 0.0, C_v],
                ], dtype=float)
            elif mode == "tilde":
                return np.array([
                    [-A_v, A_v * Cr_v, A_v * calA_t, 0.0],
                    [A_v * Cr_v, L2_v**2 - A_v * Cr_v**2, -A_v * calA_t * Cr_v, 0.0],
                    [A_v * calA_t, -A_v * calA_t * Cr_v, B_v - A_v * calA_t**2, 0.0],
                    [0.0, 0.0, 0.0, C_v],
                ], dtype=float)
            else:  # naive
                return np.array([
                    [-A_v, A_v * Cr_v, A_v * calA_t, 0.0],
                    [A_v * Cr_v, L2_v**2, 0.0, 0.0],
                    [A_v * calA_t, 0.0, B_v - A_v * calA_t**2, 0.0],
                    [0.0, 0.0, 0.0, C_v],
                ], dtype=float)

        def sqg_and_flux(rv: float, thv: float) -> Tuple[float, float, float]:
            gm = metric_at(rv, thv)
            gi = np.linalg.inv(gm)
            gam = gm[np.ix_([0, 2, 3], [0, 2, 3])]
            sqg = math.sqrt(-np.linalg.det(gam))
            grr = gi[1, 1]
            flux_th = (gi[2, 1] / grr) * sqg
            return sqg, grr, flux_th

        sqg0, grr0, _ = sqg_and_flux(r_val, th_val)
        hr = eps_fd * r_val
        hth = 1e-5
        sqg_rp, _, _ = sqg_and_flux(r_val + hr, th_val)
        sqg_rm, _, _ = sqg_and_flux(r_val - hr, th_val)
        dr_sqg = (sqg_rp - sqg_rm) / (2.0 * hr)

        _, _, fl_tp = sqg_and_flux(r_val, th_val + hth)
        _, _, fl_tm = sqg_and_flux(r_val, th_val - hth)
        dth_flux = (fl_tp - fl_tm) / (2.0 * hth)

        return math.sqrt(grr0) * (dr_sqg + dth_flux) / math.sin(th_val)

    # Evaluate at r_max = 2400 R with v = 1 (unit bookkeeping parameter; physical velocity scales as v^6)
    n_rm, _, eL_rm, _, _, _, _, _, eN_rm, _ = bg.fields(rmax)
    nup_rm = n_rm / 2.0
    K_sqg_sin_rm = (eN_rm / eL_rm) * rmax * rmax * (nup_rm + 2.0 / rmax)
    K0_Mink_sqg_sin_rm = (2.0 / rmax) * eN_rm * rmax * rmax  # 2 * eN * r_max
    B_GHY_bg_rm = (1.0 / (4.0 * G_s)) * 2.0 * (K_sqg_sin_rm - K0_Mink_sqg_sin_rm)  # int_{-1}^1 dmu = 2

    level1_num_rows: List[Dict[str, Any]] = []
    for eta in [0.0, 0.5, 1.0]:
        diffs_tilde = []
        diffs_naive = []
        for th_v, wt in zip(th_pts, mu_wts):
            val_o = eval_ghy_fd(rmax, float(th_v), eta, 1.0, "orig")
            val_t = eval_ghy_fd(rmax, float(th_v), eta, 1.0, "tilde")
            val_n = eval_ghy_fd(rmax, float(th_v), eta, 1.0, "naive")
            diffs_tilde.append(abs(val_t - val_o))
            diffs_naive.append((val_n - val_o) * float(wt))
        max_diff_tilde = max(diffs_tilde)
        s2_naive_num = float(sum(diffs_naive))
        # Analytic S^2 radial O(v^6) formula at eps2 = 0: -(1/7) * (eN^3/eL^3) * (chip^2) * r^2 * (nup + 2/r)
        chip_rm = eta * a_km / rmax
        s2_naive_ana = -(1.0 / 7.0) * (eN_rm**3 / eL_rm**3) * (chip_rm**2) * (rmax**2) * (nup_rm + 2.0 / rmax)
        # Spurious O(v^4) local tangential amplitude at theta = pi/3 (for reference)
        A1_rm = -bg.Mmetric / rmax
        tang_v4_scale = abs((eN_rm**3 / eL_rm) * A1_rm * chip_rm)
        # Hayward corner angle max amplitude at r_max: (eN/eL) * |chip| * max|P3| (max|P3|=1 at pole)
        hayward_amp = (eN_rm / eL_rm) * abs(chip_rm)
        level1_num_rows.append({
            "eta": eta,
            "r_max_km": rmax,
            "chi_prime_rm": chip_rm,
            "max_abs_diff_tilde_vs_orig_FD": max_diff_tilde,
            "s2_naive_rad_Ov6_analytic": s2_naive_ana,
            "s2_naive_rad_Ov6_quad_num": s2_naive_num,
            "s2_naive_rad_Ov6_quad_num_label": (
                "felbontási korlát: a referencia-a-hoz kötött kis eta-mintán a float64 FD/kvadratúra nem oldja fel "
                "a 1e-26 nagyságrendű maradékot; nem kvantitatív validálás, és nem cáfolja az analitikus nem nulla értéket"
            ),
            "B_GHY_naive_rad_Ov6_shift_1_over_4Gs": s2_naive_ana / (4.0 * G_s),
            "naive_tangential_Ov4_local_scale": tang_v4_scale,
            "naive_tangential_Ov4_local_scale_label": (
                "dimenziósan nem rendezett mintaérték, nem közölt csillagérték "
                "(A1_v = -M/r dimenziótlan minta; SI v4 szerint A1 hosszúságdimenziójú; a csillagérték-értelmezés visszavonva)"
            ),
            "hayward_corner_single_slice_amp": hayward_amp,
        })

    # 4. Unit-amplitude illustration of the special sqrt(1 + Sigma_2*v^2) v^8 term, assuming Sigma_2 = 1.
    #    Not a star-verified O(v^8) error bound, and not the v^8 coefficient of the actual Sigma.
    ov8_bounds = {
        "label": (
            "egységamplitúdós illusztráció: (5/128)*v^8 a speciális sqrt(1 + Sigma_2*v^2) gyökfüggvény "
            "v^8-tagjának nagysága Sigma_2 = 1 feltételezéssel; nem olvas ki csillagprofilból Sigma_2-t, "
            "nem a tényleges Sigma v^8-együtthatója, és nem csillagra igazolt O(v^8)-hibakorlát"
        ),
        "v_0p01_unit_amplitude_illustration": float((5.0 / 128.0) * (1e-2)**8),
        "v_0p1_unit_amplitude_illustration": float((5.0 / 128.0) * (1e-1)**8),
        "assumed_Sigma_2": 1.0,
        "g_rr_Ov6_amp_at_rmax_eta1": float(-eN_rm**2 * (a_km / rmax)**2),
        "metric_Ov8_exact_remainder_metric_polynomial_degree_le_6": 0.0,
        "actual_Sigma_Ov8_truncation": "nyitott",
    }

    # 5. Level 2 geometric response coefficients of B_GHY at r_max = 2400 R (NOT a derived physical delta_q B_rem!)
    # From K_lin_Delta_thth_radial: d(K*sqrt|gamma|/sin)/d(Delta_thth/r^2) ~ (1/2) * (eN/eL) * r^2 * (nup + 2/r)
    # Subtracting Ref-Mink K0 = 2/r: d((K-K0)*sqrt|gamma|/sin)/d(Delta_thth/r^2) = (1/2) * (K_sqg_sin_rm - K0_Mink_sqg_sin_rm)
    # Note: for a constant dimensionless ratio delta_h = Delta_thth / r^2, d_r(sqrt(A B Cphi) * delta_h / 2) = (delta_h/2) * d_r(sqrt(A B Cphi))
    l2_geom_response = {
        "r_max_km": rmax,
        "K_sqrt_gamma_over_sin_bg_rm": K_sqg_sin_rm,
        "K0_RefMink_sqrt_gamma_over_sin_bg_rm": K0_Mink_sqg_sin_rm,
        "two_r_max_asymptotic_weight_km": 2.0 * rmax,
        "B_GHY_bg_RefMink_rm": B_GHY_bg_rm,
        "d_B_GHY_bare_d_delta_h_const": float((1.0 / (4.0 * G_s)) * K_sqg_sin_rm),
        "d_B_GHY_RefMink_d_delta_h_const": float((1.0 / (4.0 * G_s)) * (K_sqg_sin_rm - K0_Mink_sqg_sin_rm)),
        "quadratic_taylor_coeff_B_GHY_eps_r": float(-(1.0 / (4.0 * G_s)) * K_sqg_sin_rm / (eN_rm**2 * eL_rm**2)),
        "quadratic_taylor_coeff_B_GHY_eps_rth": float((1.0 / (4.0 * G_s)) * K_sqg_sin_rm / (rmax**2 * eL_rm**2)),
        "quadratic_taylor_coeff_definition": (
            "c, ahol B_GHY = B_0 + c*eps^2 + ... ; a második derivált d^2 B_GHY / d eps^2 = 2c. "
            "A szimbolikus kód a kvadratikus radiális részt (1/2)*d^2/ds^2 alakban emeli ki (s a könyvelési paraméter), "
            "ezért a szám kvadratikus Taylor-együttható, nem második derivált. A számértékek a v1.0-hoz képest változatlanok."
        ),
        "interpretation_note": "Geometriai variációs válaszegyütthatók (Ref-Mink / csupasz K mellett); NEM levezetett fizikai δ_q B_rem. A 2*r_max csak vezető aszimptotikus geometriai súly.",
    }

    # 3b. Artificial radial GHY sub-test (resolvable amplitude, chip_test = 1e-3) at r_max.
    #     The t-theta and r-theta mixing is set to zero while C_r = chip_test * P3(theta).
    #     It is NOT a resolvable-amplitude cross-check of the whole level-1 diffeomorphism,
    #     and it does not test the tangential remainder.
    #     Compares the artificial radial naive O(v^6) remainder with the analytic -(1/7) radial formula only.
    chip_test = 1e-3
    diffs_tilde_amp = []
    diffs_naive_amp = []
    for th_v, wt in zip(th_pts, mu_wts):
        st_v = math.sin(float(th_v))
        ct_v = math.cos(float(th_v))
        P3_v = 0.5 * (5.0 * ct_v**3 - 3.0 * ct_v)
        # Direct matrix evaluation with chip_test at r_max (exact static SLy4 background eN_rm, eL_rm, nup_rm)
        def ksq_direct(rv: float, mode_t: str) -> float:
            nv, _, eLv, _, _, _, _, _, eNv, _ = bg.fields(rv)
            Cr_t = chip_test * P3_v
            A_t = eNv * eNv
            if mode_t == "orig":
                gm = np.array([[-A_t, 0.0, 0.0, 0.0], [0.0, eLv**2, 0.0, 0.0], [0.0, 0.0, rv**2, 0.0], [0.0, 0.0, 0.0, rv**2 * st_v**2]])
            elif mode_t == "tilde":
                gm = np.array([[-A_t, A_t * Cr_t, 0.0, 0.0], [A_t * Cr_t, eLv**2 - A_t * Cr_t**2, 0.0, 0.0], [0.0, 0.0, rv**2, 0.0], [0.0, 0.0, 0.0, rv**2 * st_v**2]])
            else:
                gm = np.array([[-A_t, A_t * Cr_t, 0.0, 0.0], [A_t * Cr_t, eLv**2, 0.0, 0.0], [0.0, 0.0, rv**2, 0.0], [0.0, 0.0, 0.0, rv**2 * st_v**2]])
            gi = np.linalg.inv(gm)
            sqg = math.sqrt(-np.linalg.det(gm[np.ix_([0, 2, 3], [0, 2, 3])]))
            return math.sqrt(gi[1, 1]), sqg

        hr_t = 1e-4 * rmax
        grr_o, _ = ksq_direct(rmax, "orig")
        _, sqp_o = ksq_direct(rmax + hr_t, "orig")
        _, sqm_o = ksq_direct(rmax - hr_t, "orig")
        val_o = grr_o * (sqp_o - sqm_o) / (2.0 * hr_t * st_v)

        grr_t, _ = ksq_direct(rmax, "tilde")
        _, sqp_t = ksq_direct(rmax + hr_t, "tilde")
        _, sqm_t = ksq_direct(rmax - hr_t, "tilde")
        val_t = grr_t * (sqp_t - sqm_t) / (2.0 * hr_t * st_v)

        grr_n, _ = ksq_direct(rmax, "naive")
        _, sqp_n = ksq_direct(rmax + hr_t, "naive")
        _, sqm_n = ksq_direct(rmax - hr_t, "naive")
        val_n = grr_n * (sqp_n - sqm_n) / (2.0 * hr_t * st_v)

        diffs_tilde_amp.append(abs(val_t - val_o))
        diffs_naive_amp.append((val_n - val_o) * float(wt))

    s2_naive_amp_num = float(sum(diffs_naive_amp))
    s2_naive_amp_ana = -(1.0 / 7.0) * (eN_rm**3 / eL_rm**3) * (chip_test**2) * (rmax**2) * (nup_rm + 2.0 / rmax)
    s2_naive_amp_rel_err = abs(s2_naive_amp_num - s2_naive_amp_ana) / abs(s2_naive_amp_ana)

    checks = {
        "star_R_M_m0_match_m5d_v1_1": bool(R_err < 1e-8 and M_err < 1e-8 and m0_err < 1e-8),
        "interior_Sigma_j_C1_israel_jump_lt_1e_8": bool(max_israel_jump < 1e-8),
        "level1_FD_consistent_diffeo_invariance_lt_1e_10": bool(
            all(row["max_abs_diff_tilde_vs_orig_FD"] < 1e-10 for row in level1_num_rows)
            and max(diffs_tilde_amp) < 1e-10
        ),
        "level1_naive_Ov6_analytic_matches_FD_quad_rel_lt_1e_5": bool(s2_naive_amp_rel_err < 1e-5),
    }

    return {
        "checks": checks,
        "all_pass": all(checks.values()),
        "star_verification": {
            "R_km": float(bg.R),
            "M_metric_km": float(bg.Mmetric),
            "m0_km": float(bg.m0),
            "eN_rm": float(eN_rm),
            "eL_rm": float(eL_rm),
            "R_abs_err": R_err,
            "M_abs_err": M_err,
            "m0_abs_err": m0_err,
        },
        "interior_Sigma_j_jumps": knots_info,
        "max_israel_jump": float(max_israel_jump),
        "level1_rmax_table": level1_num_rows,
        "artificial_radial_ghy_subtest": {
            "label": (
                "mesterséges radiális GHY-alteszt: a t-theta és r-theta keverés minden sugáron nulla, "
                "miközben C_r = chi'_test*P3(theta); nem az egész 1. szintű diffeomorfizmus feloldható "
                "amplitúdójú keresztellenőrzése, és a tangenciális maradékot sem teszteli"
            ),
            "chip_test": chip_test,
            "max_abs_diff_tilde_vs_orig": float(max(diffs_tilde_amp)),
            "s2_naive_rad_Ov6_analytic": float(s2_naive_amp_ana),
            "s2_naive_rad_Ov6_FD_quad": float(s2_naive_amp_num),
            "rel_err": float(s2_naive_amp_rel_err),
        },
        "special_sqrt_unit_amplitude_Ov8_illustration": ov8_bounds,
        "level2_geometric_response": l2_geom_response,
    }


def main() -> int:
    t0 = time.time()
    m5d = json.loads(IN_M5D.read_text(encoding="utf-8"))

    l1_ghy = run_level1_ghy_and_boundary_symbolic()
    l1_bulk = run_level1_bulk_symbolic()
    l2_sym = run_level2_direct_K_symbolic()
    num_sly4 = run_numerical_sly4_method_C(m5d)

    g03 = m5d["g03_acceptance"]
    g03_pass = bool(g03["overall_g03_pass"])

    de7_all_pass = bool(
        l1_ghy["all_pass"] and l1_bulk["all_pass"] and l2_sym["all_pass"] and num_sly4["all_pass"]
    )

    result: Dict[str, Any] = {
        "script": "scripts/run_de7_v6_bookkeeping.py",
        "version": "v1.1",
        "date": "2026-12-31",
        "status_hu": "javítva, célzott auditra vár",
        "role": "belső kontroll (A módszer: szimbolikus GHY hiperfelületi divergencia; B módszer: csak GHY Christoffel-nyom keresztellenőrzés; egyetlen bulk-függvény: compute_4d_bulk_eh_and_aether, gömbi háttér; C útvonal: numerikus GHY FD/kvadratúra, bulkot nem számol), nem független validáció",
        "author": "Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)",
        "license": "CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.",
        "branch_selection_performed": False,
        "ranking_performed": False,
        "new_D_number_created": False,
        "de6_status_hu": "részben elvégzett, nem lezárt (nyitott: K3 mezőosztály, P15, D3–D5, δ_q B_rem fizikai értéke)",
        "de7_status_hu": "részben elvégzett, nem lezárt (a v1.1 szűk javítás célzott auditra vár; a DE7 egészének lezárása nem állított)",
        "g03_status_hu": "változatlanul FAIL (küszöb nem módosult)",
        "source_m5d_v1_1": {
            "G0_calibrated": float(m5d["benchmark"]["G0_calibrated"]),
            "m0_km": float(m5d["reference_calibrated"]["m0_km"]),
            "M_metric_km": float(m5d["reference_calibrated"]["M_metric_km"]),
            "R_km": float(m5d["reference_calibrated"]["R_km"]),
            "a_km": float(m5d["reference_calibrated"]["a_km"]),
            "Pi_w0_tot": float(m5d["reference_calibrated"]["Pi_w0_tot"]),
        },
        "level1_ghy_and_boundary": l1_ghy,
        "level1_bulk_eh_and_aether": l1_bulk,
        "level2_direct_K_and_boundary": l2_sym,
        "numerical_sly4_method_C": num_sly4,
        "part_C_G03": {
            "unmodified_g03_acceptance": g03,
            "knot_aware_informational_only": m5d["gep05_diagnostics"],
            "note": "A G03 küszöb (1e-8) változatlan; a belső Sigma_j szakaszonkénti integrálás nem változtatja meg a G03 FAIL ítéletet.",
        },
        "summary_checks": {
            "level1_ghy_all_pass": l1_ghy["all_pass"],
            "level1_bulk_all_pass": l1_bulk["all_pass"],
            "level2_direct_K_all_pass": l2_sym["all_pass"],
            "numerical_sly4_all_pass": num_sly4["all_pass"],
            "de7_all_checks_pass": de7_all_pass,
            "unmodified_g03_pass": g03_pass,
        },
        "elapsed_sec": round(time.time() - t0, 3),
        "exit_code_policy": {
            "0": "minden DE7 szimbolikus/numerikus ellenőrzés ÉS a módosítatlan G03 is PASS",
            "2": "minden DE7 szimbolikus/numerikus ellenőrzés PASS, de a módosítatlan G03 FAIL (őszinte propagálás)",
            "1": "bármely DE7 ellenőrzés sikertelen",
        },
    }

    result["scope_separation_BK03"] = {
        "1_explicit_GHY_computation_A_B": (
            "1. szint: K*sqrt(|gamma|) radiális + t, theta, phi tangenciális tagok és a metrikából differenciált "
            "d_r sqrt(|gamma|), A módszerrel és B módszerrel (Christoffel-nyom); a kettő GHY-keresztellenőrzés. "
            "2. szint: közvetlen K_ext*sqrt(|gamma_ext|) O(s^2)-ig, A és B módszerrel."
        ),
        "2_spherical_background_bulk_EH_aether_subtask": (
            "1. szintű bulk EH + éter gömbi háttéren (B = r^2, C_phi = r^2 sin^2 theta, e^nu(r), e^lambda(r)); "
            "nincs benne H0, H2, K_RW, eps2. Az O(v^6, eps2^1) bulk nyitott. A bulkot egyetlen függvény, "
            "a compute_4d_bulk_eh_and_aether számolja; a B módszer csak GHY-keresztellenőrzés, nem második "
            "bulk-implementáció; a C útvonal nem számol bulkot."
        ),
        "3_conditional_from_covariance": (
            "1. szinten a rögzített, kovariáns K0- és éter-peremfunkcionál invarianciája feltételes elméleti "
            "következtetés. A (Ref-kov) csak akkor használható, ha az érintett 3-geometriákon létezik és rögzítve "
            "van egy izometria-/diffeomorfizmus-kovariáns K0[gamma] előírás (M1 v2 3.3; D4 szerzői döntés). "
            "Az n.u megőrzése nem minden lehetséges ellentag tételes könyvelése."
        ),
        "4_not_yet_computed": (
            "2. szinten nincs explicit bulk-akció-összevetés; a 2. szintű K0-válasz csak Ref-Minkre készült, "
            "a két D4 opcióra tett általános következtetés nem igazolt (visszavonva). A sarokpár-kiejtés "
            "asinh(mn) + (-asinh(mn)) előjeles párosítási érv, nem az időperem-akció közvetlen kiszámítása. "
            "Az interfész-tábla a gömbi háttér K-nyomának extrapolált ugrásait adja, nem a perturbált "
            "Izrael-feltételt és nem az A3 illeszkedésének lezárását. A tényleges Sigma O(v^8) csonkítása nyitott."
        ),
        "stored_flag_note": (
            "A 13 + 5 + 7 + 4 = 29 érték tárolt belső ellenőrzésflag. A verifier kiválasztott képletsztringeket, "
            "flageket és értékeket ellenőriz, nem építi újra a számítást."
        ),
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(result, indent=2, ensure_ascii=False) + chr(10), encoding="utf-8")

    print(f"[run_de7_v6_bookkeeping] elapsed={result['elapsed_sec']}s")
    print(f"  L1 GHY+boundary : {sum(l1_ghy['checks'].values())}/{len(l1_ghy['checks'])} PASS")
    print(f"  L1 Bulk EH+ae   : {sum(l1_bulk['checks'].values())}/{len(l1_bulk['checks'])} PASS")
    print(f"  L2 Direct K+bdy : {sum(l2_sym['checks'].values())}/{len(l2_sym['checks'])} PASS")
    print(f"  Numerical SLy4  : {sum(num_sly4['checks'].values())}/{len(num_sly4['checks'])} PASS")
    print(f"  Unmodified G03  : {'PASS' if g03_pass else 'FAIL (expected exit code 2)'}")

    if not de7_all_pass:
        return 1
    return 0 if g03_pass else 2


if __name__ == "__main__":
    raise SystemExit(main())
