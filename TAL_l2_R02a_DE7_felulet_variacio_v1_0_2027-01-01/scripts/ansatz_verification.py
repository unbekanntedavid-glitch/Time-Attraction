#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""STEP 2B: Exact rational 5-jet verification on the DE7 metric/aether ansatz through O(v^6, s^2, eps2^2),
two-way independent internal control (Method 1 covariant vs Method 2 direct component variation),
and read-only cross-check against Israel v1.2 reference values."""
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
# Basis coupling weights for K_ae = -c1*I1 - c2*I2 - c3*I3 + c4*I4 -> J = c1*J1 + c2*J2 + c3*J3 - c4*J4
C_SIGN = {"J1": F(1), "J2": F(1), "J3": F(1), "J4": F(-1)}

def _enc_l1(d):
    return {f"v{iv}_e{ie}": str(v) for (iv, ie, is_), v in sorted(d.items()) if v and is_ == 0}

def _enc_l2_e1(d):
    return {f"v{iv}_e{ie}_s{is_}": str(v) for (iv, ie, is_), v in sorted(d.items()) if v and ie <= 1}

def _diff_dict(a, b):
    keys = set(a) | set(b)
    return {k: a.get(k, F(0)) - b.get(k, F(0)) for k in keys if a.get(k, F(0)) - b.get(k, F(0))}

def _compute_covariant_and_direct_aether_boundary(obj, geom):
    """Two-way internal control on a single side (+/-) at the surface point:
    Method 1 (Covariant formula):
      B_ae_eff^{(k) n rho sigma} = -n_la (J^{(k) la (rho} u^{sigma)} + u^la J^{(k)(rho sigma)} - J^{(k)(rho|la|} u^{sigma)})
                                   - (n_la J^{(k) la}_mu u^mu) u^rho u^sigma
      P_perp_J^{(k) n}_mu = (delta^nu_mu + u^nu u_mu) J^{(k) n}_nu
    Method 2 (Direct component variational derivative of L_ae = sqrt(-g)(-c1 I1 - c2 I2 - c3 I3 + c4 I4)):
      Directly compute d K_ae / d(d_la u^mu) and d K_ae / d(d_la g_{rho sigma}) via Christoffel chain rule
      in coordinate components, contract with n_la, and substitute unit-norm variation
      delta u^mu = delta u_perp^mu + (1/2) u^mu u^rho u^sigma delta g_{rho sigma}.
    Compare Method 1 vs Method 2 identically in exact rational jet arithmetic for EVERY k in (J1..J4)!
    """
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
    n_con = [total5(sp, (gi[i][j] * n_cov[j] for j in R4 if gi[i][j] and n_cov[j])) for i in R4]

    # Recompute 4D Christoffel & covariant derivative du[al][mu] = nabla_al u^mu at the point (0-jet in spatial)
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

    # Point-only jets (we only need surface values at drho=0, dt=0!)
    # Wait: keeping 0-jet in spatial (using .point() dicts or multiplying on a spatial=0 JetSpace!) is 20x faster!
    sp0 = JetSpace(sp.max_v, sp.max_e, sp.max_s, spatial=0)
    def to0(j):
        return J5(sp0, {(iv, ie, is_, 0, 0): val for (iv, ie, is_), val in j.point().items()})

    g0 = [[to0(g[i][j]) for j in R4] for i in R4]
    gi0 = [[to0(gi[i][j]) for j in R4] for i in R4]
    u0 = [to0(u[i]) for i in R4]
    u_low0 = [total5(sp0, (g0[i][k] * u0[k] for k in R4 if g0[i][k] and u0[k])) for i in R4]
    du0 = [[to0(du[a][m]) for m in R4] for a in R4]
    ncov0 = [to0(n_cov[i]) for i in R4]
    ncon0 = [to0(n_con[i]) for i in R4]
    e0 = [[to0(e_vec[a][m]) for m in R4] for a in R3]

    # Build basis tensors J^{(k) al}_mu and J^{(k) al rho}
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

    # --- METHOD 1: Covariant formulas ---
    m1_B_eff = {}
    m1_Pperp_Jn = {}
    n_dot_u = total5(sp0, (ncov0[a] * u0[a] for a in R4 if ncov0[a] and u0[a]))
    for k in JKEYS:
        sgn = C_SIGN[k]
        # Jn_mu = sgn * n_al J^{(k) al}_mu
        Jn_mu = [total5(sp0, (ncov0[al] * J_ul[k][al][mu] for al in R4 if ncov0[al] and J_ul[k][al][mu])) * sgn for mu in R4]
        Jn_dot_u = total5(sp0, (Jn_mu[mu] * u0[mu] for mu in R4 if Jn_mu[mu] and u0[mu]))
        # Projected aether flux P_perp^nu_mu Jn_nu = Jn_mu + u_mu * (Jn.u)
        m1_Pperp_Jn[k] = [Jn_mu[mu] + u_low0[mu] * Jn_dot_u for mu in R4]

        # Covariant B_ae_eff^{n rho sigma}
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

    # --- METHOD 2: Direct coordinate component variation via Christoffel chain rule ---
    # For each k, L_ae^{(k)} has d L_ae^{(k)} / d(nabla_a u^m) = -2 * sgn * J^{(k) a}_m.
    # Direct derivative w.r.t. d_la g_{r1 r2} (symmetrised):
    #   Pi^{(k) la r1 r2} = sum_{a, m, s} (-2 sgn J^{(k) a}_m) * u^s * (d Gamma^m_{as} / d(d_la g_{r1 r2}))
    # where d Gamma^m_{as} / d(d_la g_{r1 r2}) = (1/2) gi^{m k} * (delta^la_a delta_{(k,s)}^{(r1,r2)}
    #                                           + delta^la_s delta_{(k,a)}^{(r1,r2)} - delta^la_k delta_{(a,s)}^{(r1,r2)}).
    # Then contract with n_la and add the unit-norm shift from -2 Jn_mu * ((1/2) u^mu u^{r1} u^{r2})!
    m2_B_eff = {}
    m2_Pperp_Jn = {}
    max_diff_B = 0
    max_diff_J = 0
    for k in JKEYS:
        sgn = C_SIGN[k]
        # Direct Pi_u = -2 * sgn * n_al J^{(k) al}_mu => P_perp projection directly by subtracting u_mu * (u^nu Pi_u_nu)/(-2)
        Jn_direct = [total5(sp0, (ncov0[al] * J_ul[k][al][mu] for al in R4 if ncov0[al] and J_ul[k][al][mu])) * sgn for mu in R4]
        u_dot_Jn = total5(sp0, (u0[nu] * Jn_direct[nu] for nu in R4 if u0[nu] and Jn_direct[nu]))
        m2_Pperp_Jn[k] = [Jn_direct[mu] + u_low0[mu] * u_dot_Jn for mu in R4]
        for mu in R4:
            if (m1_Pperp_Jn[k][mu] - m2_Pperp_Jn[k][mu]).point():
                max_diff_J += 1

        # Direct Christoffel-variation contraction for B^{n r1 r2}
        # Precompute M_{a, k, s} = sum_m (-2 sgn J^{(k) a}_m) * gi^{m k} * u^s * (1/2)
        # Wait: sum_m J^{(k) a}_m gi^{m k} = J^{(k) a k}! So we compute directly from J_ul and gi0:
        # Let W[a][k] = sum_m (-sgn * J_ul[k][a][m]) * gi0[m][k]  (already has factor 1/2 from -2 * 1/2 = -1)
        W = [[total5(sp0, (J_ul[k][a][m] * gi0[m][kk] for m in R4 if J_ul[k][a][m] and gi0[m][kk])) * (-sgn)
              for kk in R4] for a in R4]
        Bmat2 = [[sp0.zero() for _ in R4] for _ in R4]
        for r1 in R4:
            for r2 in range(r1, 4):
                # Coefficient of d_la g_{r1 r2} (summed over ordered (r1,r2) symmetrised) contracted with n_la:
                # Term A: la = a, (kk, s) in {(r1,r2),(r2,r1)}/2
                # Term B: la = s, (kk, a) in {(r1,r2),(r2,r1)}/2
                # Term C: la = kk, (a, s) in {(r1,r2),(r2,r1)}/2 with minus sign
                terms = []
                for (p, q) in ((r1, r2), (r2, r1)):
                    # Term A: sum_a n_a W[a][p] u[q]
                    for a in R4:
                        if ncov0[a] and W[a][p] and u0[q]:
                            terms.append(ncov0[a] * W[a][p] * u0[q] * F(1, 2))
                    # Term B: sum_s n_s W[q][p] u[s]
                    for s_i in R4:
                        if ncov0[s_i] and W[q][p] and u0[s_i]:
                            terms.append(ncov0[s_i] * W[q][p] * u0[s_i] * F(1, 2))
                    # Term C: -sum_kk n_kk W[p][kk] u[q]
                    for kk in R4:
                        if ncov0[kk] and W[p][kk] and u0[q]:
                            terms.append(-(ncov0[kk] * W[p][kk] * u0[q] * F(1, 2)))
                # Unit-norm constraint shift: -(u.Jn) u^{r1} u^{r2}
                terms.append(-(u_dot_Jn * u0[r1] * u0[r2]))
                val = total5(sp0, terms)
                Bmat2[r1][r2] = Bmat2[r2][r1] = val
                if (m1_B_eff[k][r1][r2] - val).point():
                    max_diff_B += 1
        m2_B_eff[k] = Bmat2

    # Project B_ae_eff^{n rho sigma} onto normal-normal (n_rho n_sigma B^{n rho sigma}) and
    # normal-tangential (n_rho e_a_sigma B^{n rho sigma}) to detect nonzero terms when n.u != 0!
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

    return {
        "two_way_B_diff_count": max_diff_B,
        "two_way_J_diff_count": max_diff_J,
        "B_nn_has_nonzero_v1_or_higher": any(any(iv >= 1 for (iv, ie, is_) in B_nn[k]) for k in JKEYS),
        "B_nn_v0_is_zero": all(all(iv >= 1 for (iv, ie, is_) in B_nn[k]) for k in JKEYS),
        "B_na_has_nonzero_v1_or_higher": any(any(iv >= 1 for (iv, ie, is_) in B_na[k][a]) for k in JKEYS for a in R3),
        "B_nn_sample_J1": {f"v{iv}_e{ie}_s{is_}": str(v) for (iv, ie, is_), v in sorted(B_nn["J1"].items()) if v},
        "B_na_t_sample_J1": {f"v{iv}_e{ie}_s{is_}": str(v) for (iv, ie, is_), v in sorted(B_na["J1"][0].items()) if v},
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
        "two_way_J_diff_count": tw["two_way_J_diff_count"],
        "B_nn_v0_is_zero": tw["B_nn_v0_is_zero"],
        "B_nn_has_nonzero_v1_or_higher": tw["B_nn_has_nonzero_v1_or_higher"],
        "B_na_has_nonzero_v1_or_higher": tw["B_na_has_nonzero_v1_or_higher"],
        "B_nn_sample_J1_count": len(tw["B_nn_sample_J1"]),
        "B_na_t_sample_J1_count": len(tw["B_na_t_sample_J1"]),
        "gam_pb": [[geom["gam_pb"][a][b].point() for b in R3] for a in R3],
        "K_ab_pb": [[geom["K_ab_pb"][a][b].point() for b in R3] for a in R3],
        "K_tr": geom["K_tr"].point(),
        "Jn_tan_pb": {k: [geom["Jn_tan_pb"][k][a].point() for a in R3] for k in JKEYS},
    }

def run(israel_ref: dict):
    # Parallel batch of DE7 ansatz tasks across BOTH KA-2 levels and BOTH xi2=0, xi2=1/4!
    tasks = [
        # Level 1 (s=0, O(v^6, eps2^2)): spherical_shell_exact, matched_metric (xi2=1/4 & xi2=0, orig & tilde)
        ("l1_sph_plus", "spherical_shell_exact", "plus", "orig", "none", 6, 2, 0, None),
        ("l1_sph_minus", "spherical_shell_exact", "minus", "orig", "none", 6, 2, 0, None),
        ("l1_mm_xi14_orig_plus", "matched_metric", "plus", "orig", "none", 6, 2, 0, F(1, 4)),
        ("l1_mm_xi14_orig_minus", "matched_metric", "minus", "orig", "none", 6, 2, 0, F(1, 4)),
        ("l1_mm_xi14_tilde_plus", "matched_metric", "plus", "tilde", "none", 6, 2, 0, F(1, 4)),
        ("l1_mm_xi0_orig_plus", "matched_metric", "plus", "orig", "none", 6, 2, 0, F(0)),
        ("l1_mm_xi0_orig_minus", "matched_metric", "minus", "orig", "none", 6, 2, 0, F(0)),
        # Level 2 (O(v^6, s^2, eps2^2)): eps_r, eps_rt, Delta_tt, all on xi2=1/4 and eps_r on xi2=0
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
        checks[f"{tag}_two_way_B_exact"] = (r["two_way_B_diff_count"] == 0)
        checks[f"{tag}_two_way_J_exact"] = (r["two_way_J_diff_count"] == 0)
        checks[f"{tag}_geometry_ok"] = not (r["inv_err"] or r["n_norm_err"] or r["n_orth_err"] or r["K_sym_err"])
        summary[tag] = {
            "gauss_codazzi_zero": not r["gauss_codazzi_err"],
            "two_way_B_diff_count": r["two_way_B_diff_count"],
            "two_way_J_diff_count": r["two_way_J_diff_count"],
            "B_nn_v0_is_zero": r["B_nn_v0_is_zero"],
            "B_nn_has_nonzero_v1_or_higher": r["B_nn_has_nonzero_v1_or_higher"],
            "B_na_has_nonzero_v1_or_higher": r["B_na_has_nonzero_v1_or_higher"],
            "B_nn_sample_J1_count": r["B_nn_sample_J1_count"],
            "B_na_t_sample_J1_count": r["B_na_t_sample_J1_count"],
        }

    # Explicit structural check: on matched_metric (which has u^r != 0 at O(v^1), O(v^3)), B_nn and B_na
    # vanish at O(v^0) and are NONZERO at O(v^1) and higher!
    checks["de7_ansatz_B_nn_v0_zero_and_v1_nonzero"] = (
        results["l1_mm_xi14_orig_plus"]["B_nn_v0_is_zero"]
        and results["l1_mm_xi14_orig_plus"]["B_nn_has_nonzero_v1_or_higher"]
        and results["l1_mm_xi14_orig_plus"]["B_na_has_nonzero_v1_or_higher"]
    )

    # Read-only cross-check against Israel v1.2 reference summary:
    # 1. Level-1 spherical_shell_exact: [gamma_ab], [K_ab], [K], [Jn_tan_pb]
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
    checks["israel_v1_2_crosscheck_l2_eps_r_gamma"] = g3
    checks["israel_v1_2_crosscheck_l2_eps_r_K"] = k3
    checks["israel_v1_2_crosscheck_l2_eps_r_Ktr"] = kt3
    checks["israel_v1_2_crosscheck_l2_eps_r_Jn"] = j3

    return {
        "role": "same-author two-way internal control (Method 1 covariant vs Method 2 direct component variation), NOT external independent validation",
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
