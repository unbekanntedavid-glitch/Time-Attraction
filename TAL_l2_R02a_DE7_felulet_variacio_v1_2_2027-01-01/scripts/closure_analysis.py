#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""STEP 3: Conditional ODE-constant accounting and non-closure map per perturbative order and sector (v1.2).
Counts ODE integration constants, regularity/asymptotic conditions, gauge redundancies, and local junction
equations where derivable from the locked 4D action, while explicitly marking Jacobian rank and global
solvability as OPEN pending author decisions and G03."""
from __future__ import annotations

def run():
    sectors_by_order = [
        {
            "order": "O(v^0, eps2^0, s^0) — static spherical background",
            "fields_each_side": "Interior: N(r), L(r), phi(r), P(r) [EOS rho(P)]; Exterior: N(r), L(r), phi(r) [vacuum P=0]; u^mu=(1/N,0,0,0) fixed by unit norm & spherical symmetry",
            "ode_accounting": {
                "interior_ode_order": 5,
                "interior_ode_breakdown": "N'(r) [1st], L'(r) [1st, via Hamiltonian constraint], phi''(r) [2nd], P'(r) [1st, TOV/Brown]; total 5 integration constants",
                "interior_regularity_at_r0": 2,
                "interior_regularity_breakdown": "L(0)=1 (local flatness), phi'(0)=0 (scalar regularity); leaves 3 free interior parameters (N_c, phi_c, P_c) + unknown surface radius R (4 total)",
                "exterior_ode_order": 4,
                "exterior_ode_breakdown": "N'(r) [1st], L'(r) [1st], phi''(r) [2nd]; total 4 integration constants",
                "exterior_asymptotic_conditions": 2,
                "exterior_asymptotic_breakdown": "N(inf)=1 (time-scale normalisation), phi(inf)=phi_inf (fixed asymptotic scalar); leaves 2 free exterior parameters (M_ext, Q_phi)",
                "gauge_redundancy": 1,
                "gauge_redundancy_breakdown": "Overall interior time rescaling N_c -> lambda N_c absorbed by matching N^-(R)=N^+(R) once N(inf)=1 is fixed (already counted via N_c as 1 constant matched by [N]=0)",
                "free_parameters_before_matching": 6,
                "free_parameters_list": ["N_c", "phi_c", "P_c (central pressure, 1-parameter family)", "R (surface radius)", "M_ext", "Q_phi"],
                "local_junction_and_surface_conditions": 5,
                "local_junction_breakdown": "[N]=0 (1), [L] or [K^{th th}-K gamma^{th th}] (1), [phi]=0 (1), [d_n phi]=4*pi*G_s*sigma_phi (1), surface-position [P]=0 or thin-shell normal balance (1); note [K^{tt}-K gamma^{tt}-B^{n tt}] is linked via bulk Hamiltonian constraint when S_ab=0",
                "net_family_dimension_if_choices_fixed": "6 - 5 = 1 (expected 1-parameter stellar family parameterised by P_c, once D5, D6, SURF-BROWN, SURF-SRC are chosen)",
                "jacobian_rank_proved": False,
            },
            "status_if_sources_and_D5_fixed": "Locally countable (6 free parameters - 5 matching conditions = 1-parameter family in P_c) once D5, D6, SURF-BROWN, SURF-SRC are fixed; globally blocked by G03 FAIL (0.0006336400706937403 > 1e-8) on the reference star.",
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
                "ode_breakdown_per_side": "Three coupled 2nd-order ODEs for (w1, b1, A1) -> 6 constants interior + 6 constants exterior = 12 constants (reduced by C1^{(2)} first integral on each side)",
                "interior_regularity_at_r0": 3,
                "exterior_asymptotic_or_rm_conditions": 3,
                "gauge_redundancy": "1 residual shift/time-reparameterisation mode (if g_tr=0); handled by asymptotic frame choice",
                "free_parameters_before_matching": 6,
                "local_junction_conditions": 6,
                "local_junction_breakdown": "3 continuity conditions ([w1], [b1], [A1]) + 3 flux jumps ([P_perp J^n_r], [P_perp J^n_th], [K^{t th}-B_{ae,eff}^{n t th}]); normal-metric terms B_{ae,eff}^{n na}, B_{ae,eff}^{n nn} vanish identically at O(v^1) (UNC-AE-GNA v1.1)",
                "net_balance_if_choices_fixed": "6 - 6 = 0 (formal count matches once D3, D5, SURF-SRC, SURF-DATA are fixed; rank not proved here)",
                "jacobian_rank_proved": False,
            },
            "status": "NOT CLOSED: formal count balances (6 vs 6) at O(v^1) after v1.1 UNC-AE-GNA proof (zero at O(v^1)), but requires D3, D5/SURF-SRC, SURF-DATA, and conditional check of UNC-C1-NEQ-0.",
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
                "free_parameters_note": '5 free parameters listed in the present formal parametrisation',
                "listed_relations": 6,
                "listed_relations_items": [{'relation': "[gamma_{tt}]_e1 = [H0 + 2 xi2 N'/N] = 0", 'kind': 'induced-metric continuity'}, {'relation': '[gamma_{th th}]_e1 = [K_RW + 2 xi2/R] = 0', 'kind': 'induced-metric continuity'}, {'relation': 'tangential extrinsic+aether jump at O(eps2^1)', 'kind': 'tangential extrinsic+aether jump'}, {'relation': '[delta_phi_2]=0', 'kind': 'scalar value'}, {'relation': '[d_n delta_phi_2]=4*pi*G_s*sigma_{phi,2}', 'kind': 'scalar flux'}, {'relation': "O(eps2^1) surface-position equation [delta P_2 + xi2 P']=0 (or thin-shell normal balance) for xi2", 'kind': 'surface-position/pressure'}],
                "independent_conditions": None,
                "independent_conditions_status": 'unknown: independence of the equations is not proved',
                "substitution_status": 'any substitution is not proved',
                "local_junction_breakdown": "[gamma_{tt}]_e1 = [H0 + 2 xi2 N'/N] = 0 (1); [gamma_{th th}]_e1 = [K_RW + 2 xi2/R] = 0 (1); tangential extrinsic+aether jump at O(eps2^1) (1); [delta_phi_2]=0 (1); [d_n delta_phi_2]=4*pi*G_s*sigma_{phi,2} (1); O(eps2^1) surface-position equation [delta P_2 + xi2 P']=0 (or thin-shell normal balance) for xi2 (1); 6 listed relations",
                "net_balance_if_choices_fixed": 'NOT ESTABLISHED: the v1.1 l=2 balance claim is withdrawn (author choice, 2027-01-01 18:58 CET). No redundancy, substitution, or overdetermination is claimed.',
                "net_balance_status": 'not_established',
                "closure_row_role": 'non-closure map, not a closure proof',
                "row_statement": '5 free parameters listed in the present formal parametrisation; 6 listed junction/surface-position relations: 2 induced-metric continuity relations, 1 tangential extrinsic+aether jump, 2 scalar value/flux relations, and 1 surface-position/pressure equation for xi2. Neither the independence of the equations, nor any substitution, nor the Jacobian rank is proved; the number of independent conditions is unknown. Therefore the l=2 net condition balance is not established. This row is a non-closure map, not a closure proof.',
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
            "order": "O(v^3, eps2^0, s^0) — l=3 odd-parity sector (sigma_A^(3) target)",
            "fields_each_side": "w3(r), b3(r), A3(r) [Level 1: g_tr=0; Level 2 adds g_tr^{(3)} = s*eps_r*P3*v^3, g_{r th}^{(3)} = s*eps_rt*Q3*v^3]",
            "ode_accounting": {
                "level1_ode_order_per_side": 6,
                "level1_breakdown": "Three coupled 2nd-order ODEs for (w3, b3, A3) -> 6 interior + 6 exterior = 12 constants",
                "interior_regularity_at_r0": 3,
                "exterior_rm_conditions": "3 (governed by D1, D2, D7, P15)",
                "gauge_redundancy": "1 constant shift gauge mode chi = const in A3(r) (governed by KA-1 & K6/K7/K8)",
                "local_junction_conditions_level1": "3 continuity + 3 flux jumps at r=R ([C3^{(6)}]=sigma_{A3}, [w3'], [b3'], [A3']); normal-metric terms B_{ae,eff}^{n nt} at O(v^3) satisfy exact identity n_rho B^{n rho t} = -(n.u)(P_perp J^n)^t so add NO independent junction condition on continuous-u, source-free branches (v1.1 UNC-AE-GNA)",
                "level2_extension": "Additional off-diagonal metric variables (g_tr, g_{r th}) and Level-2 boundary remainder delta_q B_rem (conditional on KA-2 Level 2 & K9)",
                "jacobian_rank_proved": False,
                "determinant_condition": "det(W_{l=3}) != 0 proof strategy is open author choice D8",
            },
            "status": "NOT CLOSED: requires D1-D5, D7, D8, KA-1, KA-2, P15, K1-K12, SURF-DATA, SURF-SRC, plus conditional UNC-REF-K0, UNC-C1-NEQ-0, UNC-L2-BREM (note: UNC-M5D-A is an output of M5-d, NOT a pre-stellar prerequisite).",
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
        "artifact_role": "conditional ODE-constant accounting and non-closure map (NOT a global Jacobian-rank proof)",
        "interior_exterior_bvp_closed": False,
        "jacobian_rank_proved_at_any_order": False,
        "reason": "The v1.1 summary statement that these formal counts balance, including at l=2 (O(v^0, eps2^1, s^0)), is revised: at l=2 the present formal parametrisation lists 5 free parameters and 6 junction/surface-position relations, the number of independent conditions is unknown, and the l=2 net condition balance is not established (non-closure map, not a closure proof). The formal counting statements retained for O(v^0), O(v^1), and Level-1 O(v^3) are conditional on author choices; see ERRATUM_v1_2_EN_HU.md for the separate review of those rows. No Jacobian rank is proved at any order. v1.1 derives the conditional UNC-AE-GNA identity, but closing the global interior-exterior BVP requires author choices (D1-D8, KA-1, KA-2, P15, SI-conv, K1-K12, SURF-DATA, SURF-SRC, SURF-XI2, SURF-BROWN) and resolution of G03 FAIL plus conditional UNC-* gates.",
        "work_order_recorded_by_author_2027_01_01": [
            "1. Surface variation, FV01-FV03 targeted derivations, and three-category decision inventory (this package, no stellar solution)",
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

    return {
        "sectors_by_order": sectors_by_order,
        "summary": summary,
        "checks": checks,
    }

if __name__ == "__main__":
    import json
    print(json.dumps(run()["checks"], indent=2))
