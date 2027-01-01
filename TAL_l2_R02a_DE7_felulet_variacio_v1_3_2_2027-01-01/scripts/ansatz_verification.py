#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""STEP 2B (v1.1): Exact rational 5-jet verification on 14 specific off-shell DE7 metric/aether test profiles
through O(v^6, s^2, eps2^2):
- Method 1 (Covariant formulas from J_ul, J_uu) vs Method 2 (Direct component-level Euler-Lagrange derivative
  d K_ae^{(k)} / d(d_la u^mu) computed straight from the quadratic scalar invariants I1..I4 WITHOUT using J_ul,
  plus Christoffel chain rule for B_ae_eff);
- Exact UNC-AE-GNA identity n_rho B_ae_eff^{n rho sigma} == -(n.u)(P_perp J^n)^sigma and exact leading v-orders
  (B_nn, B_n_theta >= O(v^2); B_n_t >= O(v^3); zero at O(v^1)) on all 14 profiles;
- Read-only cross-check against Israel v1.2 reference values (Level 2 restricted to eps2-degree <= 1 common subset)."""
from __future__ import annotations
from fractions import Fraction as F
from multiprocessing import Pool
import json
from pathlib import Path

from jets5 import J5, JetSpace, total5
from surface_fields import build_side_fields, surface_geometry

R3 = range(3)
R4 = range(4)
COMP3 = ((0, 0, "tt"), (0, 1, "tth"), (1, 1, "thth"), (2, 2, "phph"))
JKEYS = ("J1", "J2", "J3", "J4")
C_SIGN = {"J1": F(1), "J2": F(1), "J3": F(1), "J4": F(-1)}

def _enc_l1(d):
    return {f"v{iv}_e{ie}": str(v) for (iv, ie, is_), v in sorted(d.items()) if v and is_ == 0}

def _enc_l2_e1(d):
    return {f"v{iv}_e{ie}_s{is_}": str(v) for (iv, ie, is_), v in sorted(d.items()) if v and ie <= 1}

def _diff_dict(a, b):
    keys = set(a) | set(b)
    return {k: a.get(k, F(0)) - b.get(k, F(0)) for k in keys if a.get(k, F(0)) - b.get(k, F(0))}

def _min_v_order(d):
    vs = [iv for (iv, ie, is_), val in d.items() if val]
    return min(vs) if vs else None

def _component_el_dK_dD(sp0, g0, gi0, u0, du0, k):
    """FV02-A genuinely distinct Method 2: compute Pi^{(k) la}_mu = d K_ae^{(k)} / d(d_la u^mu)
    directly as the directional derivative of the scalar quadratic invariant K_ae^{(k)}(D)
    at each basis perturbation E_{la, mu} (D -> D + eps * E_{la, mu}), WITHOUT referencing J_ul!
      K_ae^{(J1)} = -I1 = -g^{ab} g_{rs} D_a^r D_b^s
      K_ae^{(J2)} = -I2 = -(D_a^a)^2
      K_ae^{(J3)} = -I3 = -D_a^b D_b^a
      K_ae^{(J4)} = +I4 = +g_{rs} (u^a D_a^r) (u^b D_b^s)
    Returns 4x4 array Pi[la][mu] = d K_ae^{(k)} / d(D_la^mu) (= -2 * sgn * J^{(k) la}_mu)."""
    Pi = [[sp0.zero() for _ in R4] for _ in R4]
    if k == "J1":
        # d(-g^{ab} g_{rs} D_a^r D_b^s) / d(D_la^mu) = -sum_{b, s} (g^{la b} g_{mu s} + g^{b la} g_{s mu}) D_b^s
        for la in R4:
            for mu in R4:
                terms = []
                for b in R4:
                    if not gi0[la][b]:
                        continue
                    for s_i in R4:
                        if g0[mu][s_i] and du0[b][s_i]:
                            terms.append(gi0[la][b] * g0[mu][s_i] * du0[b][s_i] * F(-2))
                Pi[la][mu] = total5(sp0, terms)
    elif k == "J2":
        # d(-(sum_a D_a^a)^2) / d(D_la^mu) = -2 * delta^la_mu * (sum_a D_a^a)
        tr_D = total5(sp0, (du0[a][a] for a in R4))
        neg2_tr = tr_D * F(-2)
        for la in R4:
            Pi[la][la] = neg2_tr
    elif k == "J3":
        # d(-sum_{a,b} D_a^b D_b^a) / d(D_la^mu) = -2 * D_mu^la
        for la in R4:
            for mu in R4:
                Pi[la][mu] = du0[mu][la] * F(-2)
    elif k == "J4":
        # d(+g_{rs} (u^a D_a^r)(u^b D_b^s)) / d(D_la^mu) = +2 * u^la * sum_s g_{mu s} (sum_b u^b D_b^s)
        acc_up = [total5(sp0, (u0[b] * du0[b][s_i] for b in R4 if u0[b] and du0[b][s_i])) for s_i in R4]
        for la in R4:
            if not u0[la]:
                continue
            for mu in R4:
                terms = []
                for s_i in R4:
                    if g0[mu][s_i] and acc_up[s_i]:
                        terms.append(u0[la] * g0[mu][s_i] * acc_up[s_i] * F(2))
                Pi[la][mu] = total5(sp0, terms)
    return Pi

def _compute_covariant_and_direct_aether_boundary(obj, geom):
    """Two-way internal control on a single side (+/-) at the fixed surface jet point:
    Method 1 (Covariant formulas): builds J_ul, J_uu and evaluates P_perp J^n and B_ae_eff^{n rho sigma}.
    Method 2 (Direct component-level EL variation): computes Pi^{(k) la}_mu = d K_ae^{(k)} / d(d_la u^mu)
      directly from the quadratic scalar invariants I1..I4 without J_ul, derives both P_perp J^n and
      B_ae_eff^{n rho sigma} via the Christoffel chain rule and unit-norm variation.
    Also verifies the exact UNC-AE-GNA identity n_rho B_ae_eff^{n rho sigma} == -(n.u)(P_perp J^n)^sigma
    and records exact leading v-orders of B_nn and B_na."""
    sp = obj["sp"]
    g, gi, u = obj["g"], obj["gi"], obj["u"]
    d_r, d_th = obj["d_r"], obj["d_th"]
    Delta_th = obj["Delta_th"]
    e_vec = [[sp.zero() for _ in R4] for _ in R3]
    e_vec[0][0] = sp.const(1)
    e_vec[1][1] = Delta_th
    e_vec[1][2] = sp.const(1)
    e_vec[2][3] = sp.const(1)
    dPhi = [sp.zero(), sp.const(1), -Delta_th, sp.zero()]
    norm2 = total5(sp, (gi[i][j] * dPhi[i] * dPhi[j] for i in R4 for j in R4 if gi[i][j] and dPhi[i] and dPhi[j]))
    inv_norm = sp.const(1) / norm2.sqrt()
    n_cov = [dPhi[i] * inv_norm for i in R4]

    def d4(f, axis):
        if axis == 1:
            return d_r(f)
        if axis == 2:
            return d_th(f)
        return sp.zero()

    low = {}
    for k in R4:
        for i in R4:
            for j in range(i, 4):
                z = (d4(g[k][j], i) + d4(g[k][i], j) - d4(g[i][j], k)) * F(1, 2)
                low[k, i, j] = low[k, j, i] = z
    Gam = [[[None] * 4 for _ in R4] for _ in R4]
    for m in R4:
        for i in R4:
            for j in range(i, 4):
                z = total5(sp, (gi[m][k] * low[k, i, j] for k in R4 if gi[m][k] and low[k, i, j]))
                Gam[m][i][j] = Gam[m][j][i] = z

    du = [[None] * 4 for _ in R4]
    for a in R4:
        for m in R4:
            terms = [d4(u[m], a)]
            for k in R4:
                if Gam[m][a][k] and u[k]:
                    terms.append(Gam[m][a][k] * u[k])
            du[a][m] = total5(sp, terms)

    sp0 = JetSpace(sp.max_v, sp.max_e, sp.max_s, spatial=0)
    def to0(j):
        return J5(sp0, {(iv, ie, is_, 0, 0): val for (iv, ie, is_), val in j.point().items()})

    g0 = [[to0(g[i][j]) for j in R4] for i in R4]
    gi0 = [[to0(gi[i][j]) for j in R4] for i in R4]
    u0 = [to0(u[i]) for i in R4]
    u_low0 = [total5(sp0, (g0[i][k] * u0[k] for k in R4 if g0[i][k] and u0[k])) for i in R4]
    du0 = [[to0(du[a][m]) for m in R4] for a in R4]
    ncov0 = [to0(n_cov[i]) for i in R4]
    e0 = [[to0(e_vec[a][m]) for m in R4] for a in R3]

    # --- METHOD 1: Covariant basis tensors J_ul, J_uu ---
    V_low = [[total5(sp0, (g0[m][c] * du0[b][c] for c in R4 if g0[m][c] and du0[b][c])) for m in R4] for b in R4]
    th_u = total5(sp0, (du0[a][a] for a in R4))
    acc_low = [total5(sp0, (u0[b] * V_low[b][m] for b in R4 if u0[b] and V_low[b][m])) for m in R4]

    J_ul = {k: [[sp0.zero() for _ in R4] for _ in R4] for k in JKEYS}
    for al in R4:
        for mu in R4:
            J_ul["J1"][al][mu] = total5(sp0, (gi0[al][b] * V_low[b][mu] for b in R4 if gi0[al][b] and V_low[b][mu]))
            J_ul["J2"][al][mu] = th_u if al == mu else sp0.zero()
            J_ul["J3"][al][mu] = du0[mu][al]
            J_ul["J4"][al][mu] = u0[al] * acc_low[mu]

    J_uu = {
        k: [[total5(sp0, (gi0[rho][mu] * J_ul[k][al][mu] for mu in R4 if gi0[rho][mu] and J_ul[k][al][mu]))
             for rho in R4] for al in R4]
        for k in JKEYS
    }

    m1_B_eff = {}
    m1_Pperp_Jn = {}
    n_dot_u = total5(sp0, (ncov0[a] * u0[a] for a in R4 if ncov0[a] and u0[a]))
    for k in JKEYS:
        sgn = C_SIGN[k]
        Jn_mu = [total5(sp0, (ncov0[al] * J_ul[k][al][mu] for al in R4 if ncov0[al] and J_ul[k][al][mu])) * sgn for mu in R4]
        Jn_dot_u = total5(sp0, (Jn_mu[mu] * u0[mu] for mu in R4 if Jn_mu[mu] and u0[mu]))
        m1_Pperp_Jn[k] = [Jn_mu[mu] + u_low0[mu] * Jn_dot_u for mu in R4]

        Jn_up = [total5(sp0, (ncov0[al] * J_uu[k][al][rho] for al in R4 if ncov0[al] and J_uu[k][al][rho])) * sgn for rho in R4]
        J_rn = [total5(sp0, (ncov0[al] * J_uu[k][rho][al] for al in R4 if ncov0[al] and J_uu[k][rho][al])) * sgn for rho in R4]
        Bmat = [[sp0.zero() for _ in R4] for _ in R4]
        for r1 in R4:
            for r2 in range(r1, 4):
                t1 = (Jn_up[r1] * u0[r2] + Jn_up[r2] * u0[r1]) * F(1, 2)
                t2 = n_dot_u * ((J_uu[k][r1][r2] + J_uu[k][r2][r1]) * (sgn * F(1, 2)))
                t3 = (J_rn[r1] * u0[r2] + J_rn[r2] * u0[r1]) * F(1, 2)
                t4 = Jn_dot_u * (u0[r1] * u0[r2])
                val = -(t1 + t2 - t3) - t4
                Bmat[r1][r2] = Bmat[r2][r1] = val
        m1_B_eff[k] = Bmat

    # --- METHOD 2 (FV02-A): Genuine component-level EL derivative d K_ae^{(k)} / d(d_la u^mu) ---
    # Does NOT use J_ul or J_uu! Computes Pi[la][mu] = d K_ae^{(k)} / d(D_la^mu) directly from I1..I4.
    # Since Pi^{(k) la}_mu = -2 * sgn * J^{(k) la}_mu, normal aether flux is (-1/2) * n_la * Pi^{(k) la}_mu.
    max_diff_B = 0
    max_diff_J = 0
    for k in JKEYS:
        Pi = _component_el_dK_dD(sp0, g0, gi0, u0, du0, k)
        Pi_n = [total5(sp0, (ncov0[la] * Pi[la][mu] for la in R4 if ncov0[la] and Pi[la][mu])) for mu in R4]
        # Project Pi_n onto u-orthogonal subspace via P_perp^nu_mu = delta^nu_mu + u^nu u_mu and divide by -2:
        u_dot_Pin = total5(sp0, (u0[nu] * Pi_n[nu] for nu in R4 if u0[nu] and Pi_n[nu]))
        m2_Pperp = [(Pi_n[mu] + u_low0[mu] * u_dot_Pin) * F(-1, 2) for mu in R4]
        for mu in R4:
            if (m1_Pperp_Jn[k][mu] - m2_Pperp[mu]).point():
                max_diff_J += 1

        # Christoffel chain rule from Pi[a][m]: W[a][kk] = (1/2) * sum_m Pi[a][m] * gi0[m][kk]
        W = [[total5(sp0, (Pi[a][m] * gi0[m][kk] for m in R4 if Pi[a][m] and gi0[m][kk])) * F(1, 2)
              for kk in R4] for a in R4]
        u_dot_Jn_m2 = u_dot_Pin * F(-1, 2)
        for r1 in R4:
            for r2 in range(r1, 4):
                terms = []
                for (p, q) in ((r1, r2), (r2, r1)):
                    for a in R4:
                        if ncov0[a] and W[a][p] and u0[q]:
                            terms.append(ncov0[a] * W[a][p] * u0[q] * F(1, 2))
                    for s_i in R4:
                        if ncov0[s_i] and W[q][p] and u0[s_i]:
                            terms.append(ncov0[s_i] * W[q][p] * u0[s_i] * F(1, 2))
                    for kk in R4:
                        if ncov0[kk] and W[p][kk] and u0[q]:
                            terms.append(-(ncov0[kk] * W[p][kk] * u0[q] * F(1, 2)))
                terms.append(-(u_dot_Jn_m2 * u0[r1] * u0[r2]))
                val = total5(sp0, terms)
                if (m1_B_eff[k][r1][r2] - val).point():
                    max_diff_B += 1

    # --- FV02-B: Exact UNC-AE-GNA identity & leading perturbative orders ---
    unc_id_diff = 0
    for k in JKEYS:
        Pperp_up = [total5(sp0, (gi0[sig][mu] * m1_Pperp_Jn[k][mu] for mu in R4 if gi0[sig][mu] and m1_Pperp_Jn[k][mu])) for sig in R4]
        for sig in R4:
            lhs = total5(sp0, (ncov0[rho] * m1_B_eff[k][rho][sig] for rho in R4 if ncov0[rho] and m1_B_eff[k][rho][sig]))
            rhs = -(n_dot_u * Pperp_up[sig])
            if (lhs - rhs).point():
                unc_id_diff += 1

    e_cov = [[total5(sp0, (g0[m][n] * e0[a][n] for n in R4 if g0[m][n] and e0[a][n])) for m in R4] for a in R3]
    B_nn = {}
    B_na = {}
    for k in JKEYS:
        B_nn[k] = total5(sp0, (ncov0[r1] * ncov0[r2] * m1_B_eff[k][r1][r2]
                               for r1 in R4 for r2 in R4
                               if ncov0[r1] and ncov0[r2] and m1_B_eff[k][r1][r2])).point()
        B_na[k] = [
            total5(sp0, (ncov0[r1] * e_cov[a][r2] * m1_B_eff[k][r1][r2]
                         for r1 in R4 for r2 in R4
                         if ncov0[r1] and e_cov[a][r2] and m1_B_eff[k][r1][r2])).point()
            for a in R3
        ]

    min_v_nn = [o for o in (_min_v_order(B_nn[k]) for k in JKEYS) if o is not None]
    min_v_nt = [o for o in (_min_v_order(B_na[k][0]) for k in JKEYS) if o is not None]
    min_v_nth = [o for o in (_min_v_order(B_na[k][1]) for k in JKEYS) if o is not None]
    min_v_nph = [o for o in (_min_v_order(B_na[k][2]) for k in JKEYS) if o is not None]

    return {
        "two_way_B_diff_count": max_diff_B,
        "two_way_J_component_EL_diff_count": max_diff_J,
        "unc_ae_gna_identity_diff_count": unc_id_diff,
        "min_v_order_B_nn": min(min_v_nn) if min_v_nn else None,
        "min_v_order_B_nt": min(min_v_nt) if min_v_nt else None,
        "min_v_order_B_nth": min(min_v_nth) if min_v_nth else None,
        "min_v_order_B_nph": min(min_v_nph) if min_v_nph else None,
        "B_nn_and_B_na_vanish_at_v0_and_v1": (
            (not min_v_nn or min(min_v_nn) >= 2)
            and (not min_v_nt or min(min_v_nt) >= 3)
            and (not min_v_nth or min(min_v_nth) >= 2)
            and (not min_v_nph)
        ),
    }

def _worker_task(args):
    tag, config, side, mode, variation, max_v, max_e, max_s, xi2_override = args
    sp = JetSpace(max_v, max_e, max_s, spatial=2)
    obj = build_side_fields(sp, config, side, mode=mode, variation=variation, xi2_override=xi2_override)
    geom = surface_geometry(obj, check_gauss_codazzi=True)
    tw = _compute_covariant_and_direct_aether_boundary(obj, geom)
    return tag, {
        "inv_err": bool(geom["inv_err"]),
        "n_norm_err": bool(geom["n_norm_err"]),
        "n_orth_err": bool(geom["n_orth_err"]),
        "K_sym_err": bool(geom["K_sym_err"]),
        "gauss_codazzi_err": bool(geom["gauss_codazzi_err"]),
        "two_way_B_diff_count": tw["two_way_B_diff_count"],
        "two_way_J_component_EL_diff_count": tw["two_way_J_component_EL_diff_count"],
        "unc_ae_gna_identity_diff_count": tw["unc_ae_gna_identity_diff_count"],
        "min_v_order_B_nn": tw["min_v_order_B_nn"],
        "min_v_order_B_nt": tw["min_v_order_B_nt"],
        "min_v_order_B_nth": tw["min_v_order_B_nth"],
        "min_v_order_B_nph": tw["min_v_order_B_nph"],
        "B_nn_and_B_na_vanish_at_v0_and_v1": tw["B_nn_and_B_na_vanish_at_v0_and_v1"],
        "gam_pb": [[geom["gam_pb"][a][b].point() for b in R3] for a in R3],
        "K_ab_pb": [[geom["K_ab_pb"][a][b].point() for b in R3] for a in R3],
        "K_tr": geom["K_tr"].point(),
        "Jn_tan_pb": {k: [geom["Jn_tan_pb"][k][a].point() for a in R3] for k in JKEYS},
    }

def run(israel_ref: dict):
    # 14 specific off-shell DE7 test profiles at a fixed surface jet point (not full Cartesian product)
    tasks = [
        ("l1_sph_plus", "spherical_shell_exact", "plus", "orig", "none", 6, 2, 0, None),
        ("l1_sph_minus", "spherical_shell_exact", "minus", "orig", "none", 6, 2, 0, None),
        ("l1_mm_xi14_orig_plus", "matched_metric", "plus", "orig", "none", 6, 2, 0, F(1, 4)),
        ("l1_mm_xi14_orig_minus", "matched_metric", "minus", "orig", "none", 6, 2, 0, F(1, 4)),
        ("l1_mm_xi14_tilde_plus", "matched_metric", "plus", "tilde", "none", 6, 2, 0, F(1, 4)),
        ("l1_mm_xi0_orig_plus", "matched_metric", "plus", "orig", "none", 6, 2, 0, F(0)),
        ("l1_mm_xi0_orig_minus", "matched_metric", "minus", "orig", "none", 6, 2, 0, F(0)),
        ("l2_eps_r_xi14_plus", "matched_metric", "plus", "orig", "eps_r", 6, 2, 2, F(1, 4)),
        ("l2_eps_r_xi14_minus", "matched_metric", "minus", "orig", "eps_r", 6, 2, 2, F(1, 4)),
        ("l2_eps_rt_xi14_plus", "matched_metric", "plus", "orig", "eps_rt", 6, 2, 2, F(1, 4)),
        ("l2_Delta_tt_xi14_plus", "matched_metric", "plus", "orig", "Delta_tt", 6, 2, 2, F(1, 4)),
        ("l2_all_xi14_plus", "matched_metric", "plus", "orig", "all", 6, 2, 2, F(1, 4)),
        ("l2_eps_r_xi0_plus", "matched_metric", "plus", "orig", "eps_r", 6, 2, 2, F(0)),
        ("l2_eps_r_xi0_minus", "matched_metric", "minus", "orig", "eps_r", 6, 2, 2, F(0)),
    ]

    with Pool(processes=8) as pool:
        results = dict(pool.map(_worker_task, tasks))

    checks = {}
    summary = {}
    for tag, r in results.items():
        checks[f"{tag}_gauss_codazzi_zero"] = not r["gauss_codazzi_err"]
        checks[f"{tag}_two_way_B_christoffel_exact"] = (r["two_way_B_diff_count"] == 0)
        checks[f"{tag}_two_way_J_component_EL_exact"] = (r["two_way_J_component_EL_diff_count"] == 0)
        checks[f"{tag}_unc_ae_gna_identity_exact"] = (r["unc_ae_gna_identity_diff_count"] == 0)
        checks[f"{tag}_geometry_ok"] = not (r["inv_err"] or r["n_norm_err"] or r["n_orth_err"] or r["K_sym_err"])
        summary[tag] = {
            "gauss_codazzi_zero": not r["gauss_codazzi_err"],
            "two_way_B_diff_count": r["two_way_B_diff_count"],
            "two_way_J_component_EL_diff_count": r["two_way_J_component_EL_diff_count"],
            "unc_ae_gna_identity_diff_count": r["unc_ae_gna_identity_diff_count"],
            "min_v_order_B_nn": r["min_v_order_B_nn"],
            "min_v_order_B_nt": r["min_v_order_B_nt"],
            "min_v_order_B_nth": r["min_v_order_B_nth"],
            "min_v_order_B_nph": r["min_v_order_B_nph"],
            "B_nn_and_B_na_vanish_at_v0_and_v1": r["B_nn_and_B_na_vanish_at_v0_and_v1"],
        }

    # FV02-B exact order check on matched_metric (u^r != 0 at O(v^1)):
    # B_nn and B_n_theta start at O(v^2), B_n_t starts at O(v^3), B_n_phi == 0, ALL vanish at O(v^0) and O(v^1)!
    mm = results["l1_mm_xi14_orig_plus"]
    checks["de7_ansatz_unc_ae_gna_exact_orders_v2_v3_and_zero_at_v1"] = (
        all(r["B_nn_and_B_na_vanish_at_v0_and_v1"] for r in results.values())
        and mm["min_v_order_B_nn"] == 2
        and mm["min_v_order_B_nth"] == 2
        and mm["min_v_order_B_nt"] == 3
        and mm["min_v_order_B_nph"] is None
    )

    # Read-only cross-check against Israel v1.2 reference summary
    # Note (FV02-C): Level-2 comparison is restricted to eps2-degree <= 1 (_enc_l2_e1) common subset!
    def _compare_pair(p_res, m_res, ref_block, is_l2=False):
        enc = _enc_l2_e1 if is_l2 else _enc_l1
        ok_gam = all(
            enc(_diff_dict(p_res["gam_pb"][a][b], m_res["gam_pb"][a][b])) == ref_block["jump_gamma_pb"][lbl]
            for a, b, lbl in COMP3
        )
        ok_K = all(
            enc(_diff_dict(p_res["K_ab_pb"][a][b], m_res["K_ab_pb"][a][b])) == ref_block["jump_K_ab_pb"][lbl]
            for a, b, lbl in COMP3
        )
        ok_Ktr = enc(_diff_dict(p_res["K_tr"], m_res["K_tr"])) == ref_block["jump_K_trace"]
        ok_Jn = all(
            enc(_diff_dict(p_res["Jn_tan_pb"][k][a], m_res["Jn_tan_pb"][k][a])) == ref_block["jump_Jn_tan_pb"][k][lbl]
            for k in JKEYS for a, lbl in ((0, "t"), (1, "th"), (2, "ph"))
        )
        return ok_gam, ok_K, ok_Ktr, ok_Jn

    g1, k1, kt1, j1 = _compare_pair(results["l1_sph_plus"], results["l1_sph_minus"],
                                    israel_ref["level1_spherical_shell_exact"]["original"], is_l2=False)
    checks["israel_v1_2_crosscheck_l1_sph_gamma"] = g1
    checks["israel_v1_2_crosscheck_l1_sph_K"] = k1
    checks["israel_v1_2_crosscheck_l1_sph_Ktr"] = kt1
    checks["israel_v1_2_crosscheck_l1_sph_Jn"] = j1

    g2, k2, kt2, j2 = _compare_pair(results["l1_mm_xi0_orig_plus"], results["l1_mm_xi0_orig_minus"],
                                    israel_ref["level1_matched_metric"]["original"], is_l2=False)
    checks["israel_v1_2_crosscheck_l1_mm_gamma"] = g2
    checks["israel_v1_2_crosscheck_l1_mm_K"] = k2
    checks["israel_v1_2_crosscheck_l1_mm_Ktr"] = kt2
    checks["israel_v1_2_crosscheck_l1_mm_Jn"] = j2

    g3, k3, kt3, j3 = _compare_pair(results["l2_eps_r_xi0_plus"], results["l2_eps_r_xi0_minus"],
                                    israel_ref["level2_matched_metric"]["eps_r"], is_l2=True)
    checks["israel_v1_2_crosscheck_l2_eps_r_e1_subset_gamma"] = g3
    checks["israel_v1_2_crosscheck_l2_eps_r_e1_subset_K"] = k3
    checks["israel_v1_2_crosscheck_l2_eps_r_e1_subset_Ktr"] = kt3
    checks["israel_v1_2_crosscheck_l2_eps_r_e1_subset_Jn"] = j3

    return {
        "role": "same-author two-way internal control (Method 1 covariant vs Method 2 direct component-level EL derivative from I1..I4), NOT external independent validation",
        "checked_class_limits": {
            "profiles": "14 specific prescribed off-shell DE7 test profiles at a fixed surface jet point (not full Cartesian product of profiles/options)",
            "israel_level2_subset": "Level-2 Israel v1.2 cross-check is restricted to eps2-degree <= 1 (_enc_l2_e1 common subset); eps2^2 ansatz control is a separate internal check",
        },
        "configs_tested": list(results.keys()),
        "summary_by_config": summary,
        "israel_v1_2_reference_sha256": israel_ref["source_sha256"],
        "checks": checks,
    }

if __name__ == "__main__":
    ref_p = Path(__file__).resolve().parent.parent / "inputs" / "israel_v1_2_reference_summary.json"
    ref = json.loads(ref_p.read_text(encoding="utf-8"))
    out = run(ref)
    passed = sum(1 for v in out["checks"].values() if v is True)
    print(f"ansatz_verification: {passed}/{len(out['checks'])} PASS")
    failed = [k for k, v in out["checks"].items() if v is not True]
    if failed:
        print("FAILED:", failed)
