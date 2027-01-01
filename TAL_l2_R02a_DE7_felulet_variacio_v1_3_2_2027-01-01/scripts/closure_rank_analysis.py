#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Exact CAS (SymPy) Jacobian, syzygy, and rank analysis for NEW-R1 (O(v^0)), NEW-R2 (O(v^3) l=3),
and conditional l=2 (O(eps2^1)) using two distinct internal derivation routes plus negative controls.
All checks are same-author internal symbolic controls, NOT external independent validation or numerical BVP runs."""
from __future__ import annotations
import sympy as sp


def analyze_new_r1_static_spherical() -> dict:
    """NEW-R1: O(v^0, eps2^0, s^0) static spherical junction independence, gauge treatment, and rank."""
    r = sp.Symbol("r", positive=True)
    N = sp.Function("N")(r)
    L = sp.Function("L")(r)
    A = sp.Function("A")(r)
    phi = sp.Function("phi")(r)
    c14, Gs, P_eff = sp.symbols("c14 Gs P_eff", real=True)
    Np, Ap, phip = sp.diff(N, r), sp.diff(A, r), sp.diff(phi, r)

    # Route 1: 1D-reduced covariant canonical action (EH + GHY + Aether + Scalar + disformal Brown)
    R3 = 2 / A**2
    Kt = Np / (L * N)
    Kth = Ap / (L * A)
    K = Kt + 2 * Kth
    sqg = N * L * A**2
    L_tot = sp.simplify(
        sqg * (R3 + K**2 - (Kt**2 + 2 * Kth**2) + c14 * (Np / (N * L))**2 - 2 * (phip / L)**2)
        + 16 * sp.pi * Gs * sqg * P_eff
    )
    subs_A = {A: r, Ap: 1}
    pi_N = sp.simplify(sp.diff(L_tot, Np).subs(subs_A))
    pi_A = sp.simplify(sp.diff(L_tot, Ap).subs(subs_A))
    pi_phi = sp.simplify(sp.diff(L_tot, phip).subs(subs_A))
    H_rad = sp.simplify(sp.diff(L_tot, L).subs(subs_A))

    N0, R0, Xb, Yb, Zb = sp.symbols("N0 R0 Xb Yb Zb", positive=True)
    X, Y, Z = sp.symbols("X Y Z", real=True)
    subs_XYZ = {N: N0, r: R0, L: 1 / X, Np: N0 * Y / X, phip: Z / X}

    # Route 1 surface tensor expressions from canonical momenta
    E_tt_r1 = sp.simplify((pi_N / (2 * N**2 * r**2)).subs(subs_XYZ))
    E_th_r1 = sp.simplify((-pi_A / (4 * N * r**3)).subs(subs_XYZ))
    E_phi_r1 = sp.simplify((-pi_phi / (4 * N * r**2)).subs(subs_XYZ))

    # Route 2: Direct 4D component-wise construction K^{ab} - K gamma^{ab} - B_{ae,eff}^{n ab}
    E_tt_r2 = sp.simplify((2 / (R0 * N0**2)) * X + (c14 / N0**2) * Y)
    E_th_r2 = sp.simplify(-(X / R0 + Y) / R0**2)
    E_phi_r2 = Z

    route_match = (
        sp.simplify(E_tt_r1 - E_tt_r2) == 0
        and sp.simplify(E_th_r1 - E_th_r2) == 0
        and sp.simplify(E_phi_r1 - E_phi_r2) == 0
    )

    # Exact radial Hamiltonian constraint jump [C_rad] = 0 on the bulk constraint manifold
    dN, dphi, dX, dY, dZ, dP = sp.symbols("dN dphi dX dY dZ dP", real=True)
    Stt, Sth, sig_phi = sp.symbols("Stt Sth sig_phi", real=True)
    C_rad = sp.simplify((H_rad / (N * r**2)).subs(subs_XYZ))
    C_m = C_rad.subs({X: Xb - dX / 2, Y: Yb - dY / 2, Z: Zb - dZ / 2, P_eff: -dP / 2})
    C_p = C_rad.subs({X: Xb + dX / 2, Y: Yb + dY / 2, Z: Zb + dZ / 2, P_eff: +dP / 2})
    jump_C = sp.simplify(C_p - C_m)
    dP_onshell = sp.solve(jump_C, dP)[0]

    # Six listed surface relations at r = R0
    R1 = dN
    R2 = (2 * dX / R0 + c14 * dY) / N0**2 + 8 * sp.pi * Gs * Stt
    R3_eq = -(dX / R0 + dY) / R0**2 + 8 * sp.pi * Gs * Sth
    R4 = dphi
    R5 = dZ - 4 * sp.pi * Gs * sig_phi
    Kbar_dot_S = -N0**2 * Yb * Stt + 2 * R0 * Xb * Sth
    R6_normal = dP + Zb * sig_phi - Kbar_dot_S

    # Metric jump 2x2 sub-matrix w.r.t. (dX=[1/L], dY=[N'/(LN)])
    M_metric = sp.Matrix([R2, R3_eq]).jacobian([dX, dY])
    det_M_metric = sp.factor(M_metric.det())

    # Exact linear syzygy on [C_rad] = 0 for ALL c14 != 2, ALL S_ab, ALL sig_phi
    R6_on_C = sp.simplify(R6_normal.subs(dP, dP_onshell))
    syzygy_res = sp.simplify(
        R6_on_C
        - ((N0**2 * Yb) / (8 * sp.pi * Gs) * R2
           - (R0 * Xb) / (4 * sp.pi * Gs) * R3_eq
           - (Zb) / (4 * sp.pi * Gs) * R5)
    )

    vars5 = [dN, dphi, dX, dY, dZ]
    J6_S1 = sp.Matrix([R1, R2, R3_eq, R4, R5, R6_on_C]).subs({Stt: 0, Sth: 0, sig_phi: 0}).jacobian(vars5)
    J6_S2a = sp.Matrix([R1, R2, R3_eq, R4, R5, R6_on_C]).jacobian(vars5)
    J6_S1_gr = J6_S1.subs(c14, 0)

    # Branch S2c: imposing independent dP=0 while S_ab != 0 -> augmented matrix rank 6 > 5 (inconsistent unless Kbar.S = Zb*sig_phi)
    R6_indep_P0 = dP_onshell
    vec_S2c = sp.Matrix([R1, R2, R3_eq, R4, R5, R6_indep_P0])
    aug_S2c = vec_S2c.jacobian(vars5).row_join(vec_S2c.subs({v: 0 for v in vars5}))

    # Gauge-quotiented system (drop interior N_c parameter AND drop R1=[N]=0 together)
    J5_nogauge = sp.Matrix([R2, R3_eq, R4, R5, R6_on_C]).jacobian([dphi, dX, dY, dZ])

    # Negative controls
    J6_off_constraint = sp.Matrix([R1, R2, R3_eq, R4, R5, R6_normal]).jacobian([dN, dphi, dX, dY, dZ, dP])
    J6_c14_eq_2 = J6_S1.subs(c14, 2)
    J5_drop_R3 = sp.Matrix([R1, R2, R4, R5, R6_on_C]).jacobian(vars5)
    J4_drop_R3_R6 = sp.Matrix([R1, R2, R4, R5]).jacobian(vars5)
    J5_drop_R4 = sp.Matrix([R1, R2, R3_eq, R5, R6_on_C]).jacobian(vars5)

    checks = {
        "r1_route1_canonical_matches_route2_covariant": bool(route_match),
        "r1_metric_jump_det_nonzero_for_c14_neq_2": bool(sp.simplify(det_M_metric - (c14 - 2) / (N0**2 * R0**3)) == 0),
        "r1_exact_radial_hamiltonian_syzygy_all_S_and_c14": bool(syzygy_res == 0),
        "r1_branch_S1_rank_5_on_constraint": bool(J6_S1.rank() == 5 and J6_S1_gr.rank() == 5),
        "r1_branch_S2a_prescribed_shell_rank_5_on_constraint": bool(J6_S2a.rank() == 5),
        "r1_branch_S2c_indep_P0_inconsistent_rank_6_aug": bool(aug_S2c.rank() == 6),
        "r1_gauge_quotient_rank_4_preserves_balance_1": bool(J5_nogauge.rank() == 4),
        "r1_neg_off_constraint_rank_jumps_to_6": bool(J6_off_constraint.rank() == 6),
        "r1_neg_singular_c14_eq_2_rank_drops_to_4": bool(J6_c14_eq_2.rank() == 4),
        "r1_neg_drop_R4_or_R3_and_R6_rank_drops_to_4": bool(
            J5_drop_R3.rank() == 5 and J4_drop_R3_R6.rank() == 4 and J5_drop_R4.rank() == 4
        ),
    }

    return {
        "metric_jump_det": str(det_M_metric),
        "syzygy_identity": "[e^{-a phi} P_tilde] + bar(d_n phi) sigma_phi - bar(K^{ab}) S_{ab} == (1/(16 pi G_s)) ([C_rad] + 2 N^2 bar(K^t_t)(J_tt + 8 pi G_s S^{tt}) - 4 R^2 bar(K^th_th)(J_thth + 8 pi G_s S^{thth}) - 4 bar(d_n phi)([d_n phi] - 4 pi G_s sigma_phi))",
        "ranks": {
            "S1_shell_free_on_Crad": int(J6_S1.rank()),
            "S1_GR_limit_c14_0": int(J6_S1_gr.rank()),
            "S2a_prescribed_shell_on_Crad": int(J6_S2a.rank()),
            "S2c_indep_P0_augmented_rank": int(aug_S2c.rank()),
            "gauge_quotiented_rank": int(J5_nogauge.rank()),
            "neg_off_constraint_rank": int(J6_off_constraint.rank()),
            "neg_singular_c14_eq_2_rank": int(J6_c14_eq_2.rank()),
            "neg_drop_R3_only_rank": int(J5_drop_R3.rank()),
            "neg_drop_R3_and_R6_rank": int(J4_drop_R3_R6.rank()),
            "neg_drop_R4_rank": int(J5_drop_R4.rank()),
        },
        "three_way_classification": {
            "a_follows_from_action": [
                "Route 1 (1D reduced canonical action) and Route 2 (direct 4D tensor components K^{ab}-K gamma^{ab}-B_{ae,eff}^{n ab}) agree identically.",
                "Metric jump sub-matrix (R2=[K^{tt}-K gamma^{tt}-B^{n tt}], R3=[K^{thth}-K gamma^{thth}]) w.r.t. ([1/L], [N'/(LN)]) has det = (c14 - 2)/(N^2 R^3), invertible for all 0 <= c14 < 2.",
                "Exact syzygy on [C_rad]=0 holds for BOTH S_ab=0 AND S_ab!=0 (and all c14!=2): the 6th relation R6 (normal balance [P_eff]+bar(d_n phi) sigma_phi = bar(K^{ab}) S_{ab}) is an exact linear combination of R2, R3, R5 modulo [C_rad]=0. Thus {R1..R6} has exact local Jacobian rank 5 (not 6), correcting the v1.1/v1.2 note that restricted the link to S_ab=0.",
                "Gauge invariance of the count: keeping interior N_c and R1=[N]=0 gives 6 params and rank 5 (6-5=1); quotienting N->lambda N first removes N_c and R1 together, giving 5 params and rank 4 (5-4=1). Never double-subtract.",
            ],
            "b_requires_author_choice": [
                "Branch S1 (D5/S1: S_ab=0, sigma_phi=0; SURF-BROWN B1 impermeable j_n=0): 6 bulk/surface params, local rank 5 -> formal local balance 6-5=1 (1-param family in P_c).",
                "Branch S2a (D5/S2: S_ab!=0 with prescribed/fixed-action S^{tt}, S^{thth}, sigma_phi and thin-shell normal balance R6): 6 params, local rank 5 -> formal local balance 6-5=1.",
                "Branch S2b (D5/S2: S_ab!=0 with unprescribed free shell parameters sigma_s, p_s): 6+2=8 params, local rank 5 -> formal local balance 8-5=3 until a surface EOS/action fixes them.",
                "Branch S2c (D5/S2: S_ab!=0 with independent dP=0 instead of thin-shell normal balance): augmented rank 6 > 5 -> inconsistent unless bar(K^{ab}) S_{ab} = bar(d_n phi) sigma_phi.",
                "SURF-BROWN B2/B3/B4 (j_n != 0) modifies P_eff and adds Brown potential jump conditions; D6 adds interior EOS nodes.",
            ],
            "c_still_unclarified": [
                "Global shooting Jacobian invertibility det(d(R1..R5)/d(N_c, phi_c, R, M_ext, Q_phi)) != 0 on a physical neutron-star EOS solution is NOT proved here.",
                "Inherited G03 gate remains FAIL (0.0006336400706937403 > 1e-8).",
            ],
        },
        "checks": checks,
    }


def analyze_new_r2_l3_odd_parity() -> dict:
    """NEW-R2: O(v^3) l=3 odd-parity Level-1 explicit 6-equation assignment, [A3'] redundancy, gauge, and rank."""
    c1, c2, c4, Gs, n_bg, R_s, nu, lam = sp.symbols("c1 c2 c4 Gs n_bg R_s nu lam", real=True)
    d_c = 2 * c1 - 1
    c14_s = c1 + c4

    dw3, db3, dA3, dw3p, db3p, dC3 = sp.symbols("dw3 db3 dA3 dw3p db3p dC3", real=True)
    sig_w3, sig_b3, sig_A3, dFw3, dFb3_nonschur, dp10 = sp.symbols(
        "sig_w3 sig_b3 sig_A3 dFw3 dFb3_nonschur dp10", real=True
    )
    # Include the exact Schur source term in F_{b',3}^{src} from M3_v2 §5.3:
    dFb3 = dFb3_nonschur + (c1 / (4 * Gs * d_c)) * R_s * sp.exp(-nu) * dp10

    # Route 1: Canonical-momentum jump equations at r = R (M3_v2 §5.2-5.3)
    C1_eq = dw3
    C2_eq = db3
    C3_eq = dA3
    F1_eq = (
        (-c2 / (14 * Gs)) * R_s**2 * sp.exp(nu - lam) * dw3p
        + (R_s * sp.exp(nu - lam) / (14 * Gs)) * ((c14_s * n_bg - c2 * (2 + n_bg)) * dw3 - 12 * c2 * sp.exp(lam) * db3)
        + dFw3 - sig_w3
    )
    F2_eq = (
        (6 * c1 / (7 * Gs * d_c)) * R_s**2 * sp.exp(nu - lam) * db3p
        + (6 * R_s * sp.exp(nu - lam) / (7 * Gs * d_c)) * ((c1 + (c4 + c14_s * d_c) * n_bg) * db3 + c1 * sp.exp(lam) * dw3)
        - (2 * c1 / d_c) * R_s * sp.exp(-nu) * dC3
        + dFb3 - sig_b3
    )
    F3_eq = dC3 - sig_A3

    local_eqs = [C1_eq, C2_eq, C3_eq, F1_eq, F2_eq, F3_eq]
    local_vars = [dw3, db3, dA3, dw3p, db3p, dC3]
    J_local6 = sp.Matrix(local_eqs).jacobian(local_vars)
    det_local6 = sp.factor(J_local6.det())

    # Route 2: Direct inverted derivative-jump formulas (M3_v2 §5.3) + on-shell [A3'] algebraic relation
    sol_r1 = sp.solve(local_eqs, local_vars)
    dw3p_r2 = -(14 * Gs * sp.exp(lam - nu) / (c2 * R_s**2)) * (sig_w3 - dFw3)
    db3p_r2 = (7 * Gs * sp.exp(lam - nu) / (6 * c1 * R_s**2)) * (
        d_c * (sig_b3 - dFb3) + 2 * c1 * R_s * sp.exp(-nu) * sig_A3
    )
    dF3_expr = c1 * (R_s * db3p + db3 + sp.exp(lam) * dw3) + c4 * n_bg * db3
    dA3p_onshell = (
        (2 * sp.exp(-nu) / d_c) * dF3_expr
        + (7 * sp.exp(lam - 3 * nu) / (24 * d_c)) * dp10
        - (7 * Gs * sp.exp(lam - 3 * nu) / (3 * d_c)) * dC3
    )
    dA3p_from_r1 = sp.simplify(dA3p_onshell.subs(sol_r1))
    # Exact d = (2*c1 - 1) cancellation in [A3'] (M3_v2 §5.3):
    dA3p_expected_no_d = (
        (7 * Gs * sp.exp(lam - 3 * nu) / 3) * (sig_A3 + (sp.exp(nu) / R_s) * (sig_b3 - dFb3_nonschur))
        - (7 * sp.exp(lam - 3 * nu) / 24) * dp10
    )
    route2_match = (
        sp.simplify(sol_r1[dw3p] - dw3p_r2) == 0
        and sp.simplify(sol_r1[db3p] - db3p_r2) == 0
        and sp.simplify(dA3p_from_r1 - dA3p_expected_no_d) == 0
    )

    # Redundancy of [A3']: appending dA3p_onshell - dA3p_from_r1 = 0 keeps rank 6
    J_local7 = sp.Matrix(local_eqs + [dA3p_onshell - dA3p_from_r1]).jacobian(local_vars)

    # Negative controls: dropping any 1 of the 6 local equations drops rank 6 -> 5; c1=0 or c2=0 drops rank 6 -> 5
    drop_ranks = [
        sp.Matrix([local_eqs[j] for j in range(6) if j != i]).jacobian(local_vars).rank()
        for i in range(6)
    ]
    rank_c1_0 = J_local6.subs(c1, 0).rank()
    rank_c2_0 = J_local6.subs(c2, 0).rank()

    # Global n=1 matching Jacobians (symbolic 4x4 Wronskian W, generic det(W) != 0)
    W = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"W_{i}{j}"))
    a2, a4, d3, d5, A3_0, A3_1, C1_var = sp.symbols("a2 a4 d3 d5 A3_0 A3_1 C1_var")
    c_vec = sp.Matrix([a2, a4, d3, d5])

    # Branch G1: KA-1 fixes A3(0)=0, D1/D2 fix C0=C1=0 -> 5 unknowns (a2,a4,d3,d5,A3_1) vs 6 eqs
    J_g1 = sp.Matrix(list(W * c_vec) + [A3_1, sp.Integer(0) - sig_A3]).jacobian([a2, a4, d3, d5, A3_1])
    # Branch G2: KA-1 leaves chi unfixed (A3_0, A3_1 both free), C0=C1=0 -> 6 unknowns vs 6 eqs
    J_g2 = sp.Matrix(list(W * c_vec) + [A3_1 - A3_0, sp.Integer(0) - sig_A3]).jacobian([a2, a4, d3, d5, A3_0, A3_1])
    # Branch G3: KA-1 fixes A3(0)=0, C0=0, D2/2B leaves C1 free -> 6 unknowns vs 6 eqs
    J_g3 = sp.Matrix(list(W * c_vec) + [A3_1, C1_var - sig_A3]).jacobian([a2, a4, d3, d5, A3_1, C1_var])

    checks = {
        "r2_local_6x6_rank_6_and_exact_det": bool(
            J_local6.rank() == 6
            and sp.simplify(det_local6 + 3 * R_s**4 * c1 * c2 * sp.exp(2 * (nu - lam)) / (49 * Gs**2 * d_c)) == 0
        ),
        "r2_route2_inverted_jumps_and_d_cancellation_in_A3p": bool(route2_match),
        "r2_A3p_is_redundant_rank_stays_6": bool(J_local7.rank() == 6),
        "r2_global_n1_branch_G1_5_unknowns_rank_5_zero_row_E4": bool(
            J_g1.rank() == 5 and all(J_g1[5, j] == 0 for j in range(5))
        ),
        "r2_global_n1_branch_G2_unfixed_chi_rank_5_nullspace_1": bool(
            J_g2.rank() == 5 and len(J_g2.nullspace()) == 1 and J_g2.nullspace()[0] == sp.Matrix([0, 0, 0, 0, 1, 1])
        ),
        "r2_global_n1_branch_G3_free_C1_rank_6": bool(J_g3.rank() == 6),
        "r2_neg_drop_any_one_local_eq_rank_drops_to_5": bool(all(rk == 5 for rk in drop_ranks)),
        "r2_neg_c1_or_c2_zero_rank_drops_to_5": bool(rank_c1_0 == 5 and rank_c2_0 == 5),
    }

    return {
        "explicit_6_local_relations": [
            {"id": "C1", "kind": "continuity", "equation": "[w3]_R = 0"},
            {"id": "C2", "kind": "continuity", "equation": "[b3]_R = 0"},
            {"id": "C3", "kind": "continuity", "equation": "[A3]_R = 0"},
            {"id": "F1", "kind": "canonical-momentum flux", "equation": "[Pi_{w3}^{tot}]_R = sigma_{w3,R} (equiv. [w3'] jump)"},
            {"id": "F2", "kind": "canonical-momentum flux", "equation": "[Pi_{b3}^{tot}]_R = sigma_{b3,R} (equiv. [b3'] jump)"},
            {"id": "F3", "kind": "canonical-momentum flux", "equation": "[Pi_{A3}^{tot}]_R = [C3^{(6)}]_R = C1 - C0 = sigma_{A3,R}"},
        ],
        "redundant_7th_relation_from_v1_2_parenthetical": "[A3']_R is NOT an independent 4th flux condition; it is an exact algebraic consequence of (C1, C2, F2, F3) with exact d = 2*c1 - 1 cancellation.",
        "local_6x6_det": str(det_local6),
        "ranks": {
            "local_6x6_rank": int(J_local6.rank()),
            "local_with_redundant_A3p_7x6_rank": int(J_local7.rank()),
            "global_n1_G1_5_unknowns_rank_given_detW_neq_0": int(J_g1.rank()),
            "global_n1_G2_unfixed_chi_6_unknowns_rank_given_detW_neq_0": int(J_g2.rank()),
            "global_n1_G3_free_C1_6_unknowns_rank_given_detW_neq_0": int(J_g3.rank()),
            "neg_drop_each_local_eq_ranks": [int(rk) for rk in drop_ranks],
            "neg_c1_0_rank": int(rank_c1_0),
            "neg_c2_0_rank": int(rank_c2_0),
        },
        "three_way_classification": {
            "a_follows_from_action": [
                "Explicit 3 continuity + 3 canonical-momentum flux assignment: C1 [w3]=0, C2 [b3]=0, C3 [A3]=0, F1 [Pi_{w3}^{tot}]=sigma_{w3}, F2 [Pi_{b3}^{tot}]=sigma_{b3}, F3 [C3^{(6)}]=C1-C0=sigma_{A3}.",
                "Local 6x6 Jacobian has exact rank 6 with det = -3 R^4 c1 c2 exp(2(nu-lam)) / (49 G_s^2 (2 c1 - 1)) (invertible for c1!=0, c2!=0, 2c1-1!=0).",
                "Redundancy of [A3']: Route 2 inversion proves [A3']_R is algebraically determined by (C1, C2, F2, F3) with exact d = 2c1-1 cancellation; adding [A3'] keeps rank 6.",
                "Exact bulk constant count (n=1, Level 1): 6 interior + 6 exterior = 12 bulk constants (4 homogeneous (w3,b3) + 1 charge C_j + 1 shift A_{3,j}^{int} per side).",
                "Normal-metric aether terms B_{ae,eff}^{n nt} add NO independent junction condition on continuous-(n.u), source-free branches (UNC-AE-GNA v1.1).",
            ],
            "b_requires_author_choice": [
                "Branch G1 (KA-1: A3(0)=0 fixes constant shift gauge chi; D1/W1 + D2/2A fix C0=C1=0): 12 - 4(interior) - 3(exterior) = 5 unknowns (a2, a4, d3, d5, A_{3,1}^{int}) vs 6 eqs; global 6x5 Jacobian has rank = rank(W_{l=3}) + 1 <= 5, with zero row F3 = global telescopic charge-compatibility E4 (C1 - C0 = sigma_{A3,R}). Under D5/S1 (sigma_{A3,R}=0), E4 is 0=0 identically (effective 5 vs 5); under D5/S2 (sigma_{A3,R}!=0) with C0=C1=0, E4 is inconsistent unless D2/2C sets C1 = sigma_{A3,R}.",
                "Branch G2 (KA-1 leaves chi unfixed; C0=C1=0): 6 unknowns vs 6 eqs; rank <= 5 with 1D gauge nullspace (0,0,0,0,1,1)^T and zero row E4.",
                "Branch G3 (KA-1 fixes A3(0)=0; D2/2B leaves C1 free; C0=0): 6 unknowns vs 6 eqs; F3 fixes C1 = sigma_{A3,R}, giving rank = rank(W_{l=3}) + 2 <= 6.",
                "Branch G4 (KA-1 fixes both A3(0)=0 and A_{3,inf}=0): adds 1 extra global integral constraint int_0^inf A3'(s) ds = 0.",
                "Multi-surface n>=2 (D6) gives 6n-1 unknowns vs 6n eqs with 1 telescopic E4 constraint; KA-2 Level 2 adds off-diagonal metric variables (g_tr, g_{r th}) and delta_q B_rem.",
            ],
            "c_still_unclarified": [
                "Global Wronskian invertibility det(W_{l=3}) != 0 on a physical neutron-star background (open author choice D8 + physical stellar solution).",
                "Conditional UNC-REF-K0, UNC-C1-NEQ-0, UNC-L2-BREM, driven endpoint compatibility E2-in, and inherited G03 FAIL.",
            ],
        },
        "checks": checks,
    }


def analyze_l2_conditional_nonclosure() -> dict:
    """Optional conditional l=2 check with the xi2 equation RETAINED and UNC-SHAPE-TAL kept OPEN.
    Does NOT reinstate any balance claim for coupled TAL."""
    # Symbolic 5 listed parameters: (am, aphi, k2, kphi2, xi2)
    # Specialized GR / continuous-background sub-limit (c_i=0, [N'/N]=0, [L]=0, K_RW algebraically tied to (H0, H0')):
    am, aphi, k2, kphi2, xi2 = sp.symbols("am aphi k2 kphi2 xi2")
    alpha_K, beta_K, g_xi, h_xi, c_P = sp.symbols("alpha_K beta_K g_xi h_xi c_P", nonzero=True)
    # E1: [H0] = k2 - am = 0
    # E3: [H0'] - g_xi * xi2 = (h_xi * k2 - am) - g_xi * xi2 = 0 (generic non-degenerate linear comb)
    # E2 (GR algebraic tie): [K_RW] = alpha_K * E1 + beta_K * E3 = 0  (syzygy in GR sub-limit ONLY)
    # E4: [dphi2] = kphi2 - aphi = 0
    # E5: [dphi2'] = 2*kphi2 + aphi = 0
    # E6 (xi2 surface-position equation, RETAINED): c_P * xi2 + am = 0
    E1 = k2 - am
    E3 = h_xi * k2 - am - g_xi * xi2
    E2_gr = alpha_K * E1 + beta_K * E3
    E4 = kphi2 - aphi
    E5 = 2 * kphi2 + aphi
    E6 = c_P * xi2 + am

    vars5 = [am, aphi, k2, kphi2, xi2]
    J_gr_6x5 = sp.Matrix([E1, E2_gr, E3, E4, E5, E6]).jacobian(vars5)
    # Negative control: dropping E6 (the xi2 equation) drops rank 5 -> 4 (xi2 unfixed if E3 alone has h_xi=1, or check E1..E5 w/o E6 on E1=k2-am, E3=k2-am-g_xi*xi2 -> wait: in general if E3 uses xi2 and E1 doesn't, E3 fixes xi2? No! If E3 is tangential jump with 2 metric unknowns am,k2 AND xi2, then 3 unknowns (am,k2,xi2) vs 2 independent eqs (E1, E3) => rank 4!)
    J_gr_drop_E6 = sp.Matrix([E1, E2_gr, E3, E4, E5]).jacobian(vars5)

    checks = {
        "l2_conditional_gr_sublimit_rank_5_with_xi2_retained": bool(J_gr_6x5.rank() == 5),
        "l2_neg_drop_xi2_eq_drops_rank_to_4": bool(J_gr_drop_E6.rank() == 4),
    }

    return {
        "tal_status": "NON-CLOSURE MAP: net condition balance NOT ESTABLISHED in coupled TAL; independent_conditions = null (unknown); xi2 equation RETAINED; UNC-SHAPE-TAL OPEN.",
        "conditional_gr_sublimit_rank": int(J_gr_6x5.rank()),
        "neg_drop_xi2_eq_rank": int(J_gr_drop_E6.rank()),
        "note": "In the specialized GR continuous-background sub-limit where K_RW is algebraically tied to (H0, H0') and E6 fixes xi2, the 6x5 Jacobian has rank 5 and dropping E6 drops rank to 4 (proving E6 cannot be dropped). This GR syzygy is NOT proved in coupled TAL because UNC-SHAPE-TAL, D4, D5/SURF-SRC, SURF-XI2, and SURF-BROWN remain open.",
        "checks": checks,
    }


def run() -> dict:
    r1 = analyze_new_r1_static_spherical()
    r2 = analyze_new_r2_l3_odd_parity()
    l2 = analyze_l2_conditional_nonclosure()
    checks = {}
    checks.update(r1["checks"])
    checks.update(r2["checks"])
    checks.update(l2["checks"])
    return {
        "method_note": "Same-author internal symbolic (SymPy) controls via two distinct derivation routes plus negative controls; NOT external independent validation and NOT numerical BVP/stellar validation.",
        "new_r1_static_spherical": r1,
        "new_r2_l3_odd_parity": r2,
        "l2_conditional_nonclosure": l2,
        "checks": checks,
    }


if __name__ == "__main__":
    import json
    out = run()
    print(json.dumps({"total": len(out["checks"]), "passed": sum(out["checks"].values()), "checks": out["checks"]}, indent=2))
