#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""STEP 3: Conditional ODE-constant accounting, exact CAS Jacobian/rank analysis for NEW-R1 (O(v^0)) and NEW-R2 (O(v^3) l=3),
and non-closure map per perturbative order and sector (v1.3).
Identities, dependencies, and counting errors are proved symbolically via two distinct internal routes without choosing
any physical branch. Where a parameter-condition balance depends on author choices (D1-D8, KA-1, KA-2, SURF-SRC,
SURF-BROWN, SURF-XI2, etc.), every branch is stated conditionally with three-way (a)/(b)/(c) classification."""
from __future__ import annotations
import closure_rank_analysis


def run():
    rank_data = closure_rank_analysis.run()
    r1 = rank_data["new_r1_static_spherical"]
    r2 = rank_data["new_r2_l3_odd_parity"]
    l2_cond = rank_data["l2_conditional_nonclosure"]

    sectors_by_order = [
        {
            "order": "O(v^0, eps2^0, s^0) — static spherical background (NEW-R1 clarified in v1.3)",
            "fields_each_side": "Interior: N(r), L(r), phi(r), P(r) [EOS rho(P)]; Exterior: N(r), L(r), phi(r) [vacuum P=0]; u^mu=(1/N,0,0,0) fixed by unit norm & spherical symmetry",
            "ode_accounting": {
                "interior_ode_order": 5,
                "interior_ode_breakdown": "N'(r) [fixed algebraically by radial Hamiltonian constraint C_rad=0], L'(r) [1st], phi''(r) [2nd], P'(r) [1st, TOV/Brown]; total 5 integration constants",
                "interior_regularity_at_r0": 2,
                "interior_regularity_breakdown": "L(0)=1 (local flatness), phi'(0)=0 (scalar regularity); leaves 3 free interior parameters (N_c, phi_c, P_c) + unknown surface radius R (4 total)",
                "exterior_ode_order": 4,
                "exterior_ode_breakdown": "N'(r) [via C_rad=0], L'(r) [1st], phi''(r) [2nd]; total 4 integration constants",
                "exterior_asymptotic_conditions": 2,
                "exterior_asymptotic_breakdown": "N(inf)=1 (time-scale normalisation), phi(inf)=phi_inf (fixed asymptotic scalar); leaves 2 free exterior parameters (M_ext, Q_phi)",
                "gauge_redundancy": 1,
                "gauge_redundancy_treatment": "Interior time rescaling N -> lambda N: keeping N_c (6 params) AND keeping R1=[N]=0 gives local rank 5 (6-5=1); quotienting N->lambda N first removes N_c (5 params) AND drops R1=[N]=0 together, giving local rank 4 (5-4=1). Both give the same gauge-invariant local balance; never double-subtract.",
                "free_parameters_before_matching": 6,
                "free_parameters_list": ["N_c", "phi_c", "P_c (central pressure, 1-parameter family)", "R (surface radius)", "M_ext", "Q_phi"],
                "listed_relations": 6,
                "listed_relations_items": [
                    {"id": "R1", "relation": "[N]=0", "kind": "induced-metric continuity"},
                    {"id": "R2", "relation": "[K^{tt}-K gamma^{tt}-B_{ae,eff}^{n tt}] = -8*pi*G_s*S^{tt}", "kind": "tangential metric+aether jump"},
                    {"id": "R3", "relation": "[K^{th th}-K gamma^{th th}] = -8*pi*G_s*S^{th th}", "kind": "tangential metric jump"},
                    {"id": "R4", "relation": "[phi]=0", "kind": "scalar value"},
                    {"id": "R5", "relation": "[d_n phi] = 4*pi*G_s*sigma_phi", "kind": "scalar flux"},
                    {"id": "R6", "relation": "[P_eff] + bar(d_n phi)*sigma_phi = bar(K^{ab})*S_{ab} (normal balance / surface-position; reduces to [e^{-a phi} P_tilde]=0 when S_ab=0, sigma_phi=0, j_n=0)", "kind": "surface-position/normal balance"},
                ],
                "local_jacobian_rank_on_Crad": 5,
                "local_jacobian_rank_gauge_quotiented": 4,
                "metric_jump_submatrix_det": r1["metric_jump_det"],
                "exact_syzygy_identity": r1["syzygy_identity"],
                "v1_2_correction_note": "Corrects v1.1/v1.2 wording that restricted the [C_rad]=0 link to S_ab=0: exact CAS proves R6 is linearly dependent on (R2, R3, R5) modulo [C_rad]=0 for BOTH S_ab=0 AND S_ab!=0 (for all c14 != 2).",
                "conditional_branches": {
                    "S1_shell_free_impermeable": "D5/S1 (S_ab=0, sigma_phi=0), SURF-BROWN B1 (j_n=0): 6 params, local rank 5 -> formal local balance 6-5=1 (5-4=1 gauge-quotiented).",
                    "S2a_shell_prescribed_sources": "D5/S2 (S_ab!=0 prescribed or fixed by surface action without new free params) + thin-shell normal balance R6: 6 params, local rank 5 -> formal local balance 6-5=1.",
                    "S2b_shell_free_parameters": "D5/S2 (S_ab!=0 with unprescribed free sigma_s, p_s): 6+2=8 params, local rank 5 -> formal local balance 8-5=3 until surface EOS/action fixes them.",
                    "S2c_shell_with_independent_P0": "D5/S2 (S_ab!=0) with independent dP=0 instead of thin-shell normal balance: augmented rank 6 > 5 -> inconsistent unless bar(K^{ab}) S_{ab} = bar(d_n phi) sigma_phi.",
                },
                "three_way_classification": r1["three_way_classification"],
                "global_shooting_jacobian_rank_proved": False,
                "jacobian_rank_proved": False,
            },
            "status_if_sources_and_D5_fixed": "Local Jacobian rank 5 (4 gauge-quotiented) proved symbolically on [C_rad]=0 for c14 != 2 in both S_ab=0 and S_ab!=0 branches; net balance depends conditionally on D5/SURF-SRC and SURF-BROWN. Global shooting Jacobian rank on a physical star is NOT proved, and inherited G03 remains FAIL (0.0006336400706937403 > 1e-8).",
            "missing_items": [
                {"id": "D5 / SURF-SRC", "category": "b_requires_author_choice"},
                {"id": "D6", "category": "b_requires_author_choice"},
                {"id": "SURF-BROWN", "category": "b_requires_author_choice"},
                {"id": "G03", "category": "c_still_unclarified"},
            ],
        },
        {
            "order": "O(v^1, eps2^0, s^0) — l=1 odd-parity aether & shift sector",
            "fields_each_side": "w1(r), b1(r), A1(r) [with C1^{(2)} first integral on each side; note B_{ae,eff}^{n nn}=B_{ae,eff}^{n na}=0 identically at O(v^1) by v1.1 UNC-AE-GNA theorem]",
            "ode_accounting": {
                "ode_order_per_side": 6,
                "ode_breakdown_per_side": "Three coupled 2nd-order ODEs for (w1, b1, A1) -> 6 constants interior + 6 constants exterior = 12 constants (reduced by C1^{(2)} first integral on each side; reduction not quantified here)",
                "interior_regularity_at_r0": 3,
                "exterior_asymptotic_or_rm_conditions": 3,
                "gauge_redundancy": "1 residual shift/time-reparameterisation mode (if g_tr=0); handled by asymptotic frame choice",
                "free_parameters_before_matching": 6,
                "local_junction_conditions": 6,
                "local_junction_breakdown": "3 continuity conditions ([w1], [b1], [A1]) + 3 flux jumps ([P_perp J^n_r], [P_perp J^n_th], [K^{t th}-B_{ae,eff}^{n t th}]); normal-metric terms B_{ae,eff}^{n na}, B_{ae,eff}^{n nn} vanish identically at O(v^1) (UNC-AE-GNA v1.1)",
                "net_balance_if_choices_fixed": "6 - 6 = 0 (conditional formal count once D3, D5, SURF-SRC, SURF-DATA are fixed; first-integral reduction unquantified; rank not proved here)",
                "jacobian_rank_proved": False,
            },
            "status": "NOT CLOSED: conditional formal count (6 vs 6) at O(v^1) after v1.1 UNC-AE-GNA proof (zero at O(v^1)), with unquantified first-integral reduction and residual gauge mode noted; requires D3, D5/SURF-SRC, SURF-DATA, and conditional check of UNC-C1-NEQ-0.",
            "missing_items": [
                {"id": "D3", "category": "b_requires_author_choice"},
                {"id": "D5 / SURF-SRC", "category": "b_requires_author_choice"},
                {"id": "SURF-DATA", "category": "b_requires_author_choice"},
                {"id": "UNC-C1-NEQ-0", "category": "c_still_unclarified"},
            ],
        },
        {
            "order": "O(v^0, eps2^1, s^0) — l=2 even-parity Regge-Wheeler tidal sector",
            "fields_each_side": "H0(r), H2(r), K_RW(r), delta_phi_2(r), surface amplitude xi2 [H2 algebraically tied to H0 via Einstein/aether constraint]",
            "ode_accounting": {
                "ode_order_per_side": 4,
                "ode_breakdown_per_side": "2nd-order metric tidal master ODE (H0, K_RW) + 2nd-order scalar ODE (delta_phi_2) -> 4 constants interior + 4 constants exterior + 1 surface amplitude xi2 = 9 total",
                "interior_regularity_at_r0": 2,
                "exterior_asymptotic_conditions": 2,
                "exterior_asymptotic_breakdown": "Prescribed external tidal field amplitude E_2 (1) + decaying/fixed scalar tidal mode (1) -> leaves 2 free exterior response constants (k_2, k_phi2)",
                "free_parameters_before_matching": 5,
                "free_parameters_list": ["2 interior regular amplitudes", "2 exterior response constants (k_2, k_phi2)", "1 surface amplitude xi2"],
                "free_parameters_note": "5 free parameters listed in the present formal parametrisation",
                "listed_relations": 6,
                "listed_relations_items": [
                    {"relation": "[gamma_{tt}]_e1 = [H0 + 2 xi2 N'/N] = 0", "kind": "induced-metric continuity"},
                    {"relation": "[gamma_{th th}]_e1 = [K_RW + 2 xi2/R] = 0", "kind": "induced-metric continuity"},
                    {"relation": "tangential extrinsic+aether jump at O(eps2^1)", "kind": "tangential extrinsic+aether jump"},
                    {"relation": "[delta_phi_2]=0", "kind": "scalar value"},
                    {"relation": "[d_n delta_phi_2]=4*pi*G_s*sigma_{phi,2}", "kind": "scalar flux"},
                    {"relation": "O(eps2^1) surface-position equation [delta P_2 + xi2 P']=0 (or thin-shell normal balance) for xi2", "kind": "surface-position/pressure"},
                ],
                "independent_conditions": None,
                "independent_conditions_status": "unknown: independence of the equations is not proved in coupled TAL",
                "substitution_status": "any substitution is not proved in coupled TAL",
                "local_junction_breakdown": "[gamma_{tt}]_e1 = [H0 + 2 xi2 N'/N] = 0 (1); [gamma_{th th}]_e1 = [K_RW + 2 xi2/R] = 0 (1); tangential extrinsic+aether jump at O(eps2^1) (1); [delta_phi_2]=0 (1); [d_n delta_phi_2]=4*pi*G_s*sigma_{phi,2} (1); O(eps2^1) surface-position equation [delta P_2 + xi2 P']=0 (or thin-shell normal balance) for xi2 (1); 6 listed relations",
                "net_balance_if_choices_fixed": "NOT ESTABLISHED: the v1.1 l=2 balance claim remains withdrawn (author choice, 2027-01-01 18:58 CET). No redundancy, substitution, or overdetermination is claimed in coupled TAL; xi2 equation is retained and UNC-SHAPE-TAL is NOT assumed closed.",
                "net_balance_status": "not_established",
                "closure_row_role": "non-closure map, not a closure proof",
                "row_statement": "5 free parameters listed in the present formal parametrisation; 6 listed junction/surface-position relations: 2 induced-metric continuity relations, 1 tangential extrinsic+aether jump, 2 scalar value/flux relations, and 1 surface-position/pressure equation for xi2. Neither the independence of the equations, nor any substitution, nor the Jacobian rank is proved in coupled TAL; the number of independent conditions is unknown. Therefore the l=2 net condition balance is not established. This row is a non-closure map, not a closure proof.",
                "conditional_gr_sublimit_note": l2_cond["note"],
                "jacobian_rank_proved": False,
            },
            "status": "NOT CLOSED (non-closure map, not a closure proof; net condition balance not established): requires D4 (K0 reference), D5/SURF-SRC, SURF-XI2, SURF-BROWN, and conditional UNC-REF-K0 (if D4/Ref-kov) & UNC-SHAPE-TAL.",
            "missing_items": [
                {"id": "D4", "category": "b_requires_author_choice"},
                {"id": "D5 / SURF-SRC", "category": "b_requires_author_choice"},
                {"id": "SURF-XI2", "category": "b_requires_author_choice"},
                {"id": "SURF-BROWN", "category": "b_requires_author_choice"},
                {"id": "UNC-REF-K0", "category": "c_still_unclarified"},
                {"id": "UNC-SHAPE-TAL", "category": "c_still_unclarified"},
            ],
        },
        {
            "order": "O(v^3, eps2^0, s^0) — l=3 odd-parity sector (sigma_A^(3) target; NEW-R2 clarified in v1.3)",
            "fields_each_side": "w3(r), b3(r), A3(r) [Level 1: g_tr=0; Level 2 adds g_tr^{(3)} = s*eps_r*P3*v^3, g_{r th}^{(3)} = s*eps_rt*Q3*v^3]",
            "ode_accounting": {
                "level1_ode_order_per_side": 6,
                "level1_breakdown": "Three coupled 2nd-order ODEs for (w3, b3, A3) with cyclic A3 -> 6 interior (4 homogeneous (w3,b3) + 1 charge C0 + 1 shift A_{3,0}^{int}) + 6 exterior (4 homogeneous + 1 charge C1 + 1 shift A_{3,1}^{int}) = 12 bulk constants (n=1 single surface)",
                "interior_endpoint_conditions_branch_G1": "4: exclude singular modes s=-3,-5 (2) + charge regularity C0=0 (1) + 4D smoothness A3(0)=0 fixing constant shift gauge chi (1, governed by KA-1)",
                "exterior_endpoint_conditions_branch_G1": "3: exclude growing modes sigma=-2,-4 (2, D1/W1) + fix exterior charge C1=0 or Q_{3,inf} (1, D2/2A or 2C)",
                "free_parameters_before_matching_by_branch": {
                    "G1_KA1_A3_0_and_C0_C1_fixed": 5,
                    "G2_KA1_chi_unfixed_C0_C1_fixed": 6,
                    "G3_KA1_A3_0_and_C1_free": 6,
                },
                "listed_local_relations_level1": 6,
                "explicit_6_local_relations": r2["explicit_6_local_relations"],
                "redundant_relation_clarification": r2["redundant_7th_relation_from_v1_2_parenthetical"],
                "local_6x6_jacobian_rank": 6,
                "local_6x6_jacobian_det": r2["local_6x6_det"],
                "global_n1_conditional_branches": {
                    "G1a_D5_S1_source_free": "5 unknowns (a2,a4,d3,d5,A_{3,1}^{int}) vs 6 eqs; F3 is zero row E4 (C1-C0=sigma_{A3,R}=0 -> 0=0 identically); effective 5 vs 5; rank = rank(W_{l=3}) + 1 <= 5.",
                    "G1b_D5_S2_nonzero_sigma_A3_with_C0_C1_0": "Inconsistent (E4 requires C1 - C0 = sigma_{A3,R}); requires D2/2C (C1 = sigma_{A3,R}).",
                    "G2_chi_unfixed": "6 unknowns vs 6 eqs; rank = rank(W_{l=3}) + 1 <= 5 with 1D gauge nullspace (0,0,0,0,1,1)^T and zero row E4.",
                    "G3_D2_2B_free_C1": "6 unknowns (a2,a4,d3,d5,A_{3,1}^{int},C1) vs 6 eqs; F3 fixes C1 = sigma_{A3,R}; rank = rank(W_{l=3}) + 2 <= 6.",
                    "G4_both_A3_0_and_A3_inf_fixed": "Adds 1 extra global integral constraint int_0^inf A3'(s) ds = 0.",
                    "multi_surface_n_ge_2_D6": "6(n+1) - 7 = 6n - 1 unknowns vs 6n eqs with 1 telescopic E4 constraint sum_j sigma_{A3,j} = C_n - C_0.",
                },
                "level2_extension": "Additional off-diagonal metric variables (g_tr, g_{r th}) and Level-2 boundary remainder delta_q B_rem (conditional on KA-2 Level 2 & K9)",
                "three_way_classification": r2["three_way_classification"],
                "global_wronskian_rank_proved": False,
                "jacobian_rank_proved": False,
                "determinant_condition": "det(W_{l=3}) != 0 on a physical neutron-star background is open (author choice D8 + physical stellar solution)",
            },
            "status": "NOT CLOSED: local 6x6 junction rank 6, [A3'] redundancy, and conditional global n=1 branch ranks proved symbolically; global det(W_{l=3}) != 0 and author choices D1-D5, D7, D8, KA-1, KA-2, P15, K1-K12, SURF-DATA, SURF-SRC plus conditional UNC-REF-K0, UNC-C1-NEQ-0, UNC-L2-BREM remain OPEN (UNC-M5D-A is an output of M5-d, NOT a pre-stellar prerequisite).",
            "missing_items": [
                {"id": "D1, D2, D3, D4, D5, D7, D8", "category": "b_requires_author_choice"},
                {"id": "KA-1, KA-2, P15, K1-K12", "category": "b_requires_author_choice"},
                {"id": "SURF-DATA, SURF-SRC", "category": "b_requires_author_choice"},
                {"id": "UNC-REF-K0, UNC-C1-NEQ-0, UNC-L2-BREM", "category": "c_still_unclarified"},
            ],
        },
        {
            "order": "O(v^6, s^2, eps2^2) — mixed nonlinear accounting sector",
            "fields_each_side": "Cross-couplings of l=1, l=2, l=3 and Level-2 s-variations on Sigma: r = R + eps2 xi2 P2(theta)",
            "ode_accounting": {
                "local_identities_verified": "Gauss-Codazzi 4D/3D decomposition, two-way aether boundary tensor B_{ae,eff}^{n rho sigma} (covariant vs component EL), and exact UNC-AE-GNA identity n_rho B_{ae,eff}^{n rho sigma} = -(n.u)(P_perp J^n)^sigma verified through O(v^6, s^2, eps2^2) on 14 specific off-shell DE7 profiles.",
                "global_ode_count": "Inherits every lower-order ODE system as inhomogeneous source; no independent global rank count is possible before lower-order author decisions are fixed.",
                "jacobian_rank_proved": False,
            },
            "status": "NOT CLOSED (non-closure map): local variational algebra is verified on the 14 off-shell profiles, but global interior-exterior BVP is open.",
            "missing_items": [
                {"id": "All open items from O(v^0)..O(v^3) + SI-conv + SURF-BROWN", "category": "b_requires_author_choice"},
                {"id": "G03 + conditional UNC-* + UNC-SHAPE-TAL", "category": "c_still_unclarified"},
            ],
        },
    ]

    summary = {
        "artifact_role": "conditional ODE-constant accounting, exact local CAS rank analysis (v1.3 NEW-R1/NEW-R2), and non-closure map (NOT a global physical-star Jacobian-rank proof)",
        "interior_exterior_bvp_closed": False,
        "jacobian_rank_proved_at_any_order": False,
        "reason": (
            "v1.3 clarifies NEW-R1 (O(v^0)) and NEW-R2 (O(v^3) l=3) by exact CAS Jacobian/rank computation via two distinct internal routes: "
            "(1) At O(v^0), {R1..R6} has exact local rank 5 on [C_rad]=0 (4 when gauge-quotiented) for BOTH S_ab=0 and S_ab!=0 (c14 != 2), "
            "with net balance depending conditionally on D5/SURF-SRC and SURF-BROWN; "
            "(2) At O(v^3) l=3 Level 1, the explicit 6 equations (3 continuity C1..C3 + 3 canonical flux F1..F3) have local rank 6, [A3'] is algebraically redundant, "
            "and global n=1 balances depend conditionally on KA-1, D1, D2, D5 (yielding 5 unknowns vs 6 eqs with global charge constraint E4 on Branch G1, or 6 vs 6 on G2/G3) plus open det(W_{l=3})!=0; "
            "(3) At l=2 (O(eps2^1)), the xi2 equation is retained, UNC-SHAPE-TAL remains open, and the row stays a non-closure map with net balance NOT established in coupled TAL. "
            "No physical branch is chosen. Closing the global interior-exterior BVP requires author choices and resolution of G03 FAIL plus conditional UNC-* gates."
        ),
        "work_order_recorded_by_author_2027_01_01": [
            "1. Surface variation, FV01-FV03, FV01-R1, and NEW-R1/NEW-R2 exact local rank clarification (this v1.3 package, no stellar solution)",
            "2. G03 resolved separately in parallel (currently FAIL: 0.0006336400706937403 > 1e-8)",
            "3. Calibrated reference star (yielding UNC-M5D-A) and sigma_A^(3) only after both (1) and (2)",
        ],
    }

    checks = {
        "closure_all_five_orders_covered": len(sectors_by_order) == 5,
        "closure_all_orders_have_ode_accounting": all("ode_accounting" in s for s in sectors_by_order),
        "closure_bvp_honestly_marked_open": summary["interior_exterior_bvp_closed"] is False,
        "closure_jacobian_rank_honestly_unproved": summary["jacobian_rank_proved_at_any_order"] is False,
        "closure_all_missing_items_tagged": all(
            it["category"] in ("a_follows_from_action", "b_requires_author_choice", "c_still_unclarified")
            for sec in sectors_by_order for it in sec["missing_items"]
        ),
    }
    l2 = sectors_by_order[2]["ode_accounting"]
    checks["closure_l2_six_listed_relations_balance_not_established"] = (
        l2["free_parameters_before_matching"] == 5
        and l2["listed_relations"] == len(l2["listed_relations_items"]) == 6
        and l2["listed_relations_items"][-1]["kind"] == "surface-position/pressure"
        and l2["independent_conditions"] is None
        and l2["independent_conditions_status"].startswith("unknown")
        and "local_junction_conditions" not in l2
        and l2["jacobian_rank_proved"] is False
        and l2["net_balance_status"] == "not_established"
        and l2["closure_row_role"] == "non-closure map, not a closure proof"
    )
    checks.update(rank_data["checks"])

    return {
        "sectors_by_order": sectors_by_order,
        "rank_analysis_v1_3": rank_data,
        "summary": summary,
        "checks": checks,
    }


if __name__ == "__main__":
    import json
    print(json.dumps(run()["checks"], indent=2))
