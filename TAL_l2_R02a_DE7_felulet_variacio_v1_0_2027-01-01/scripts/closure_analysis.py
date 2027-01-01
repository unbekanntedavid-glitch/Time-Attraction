#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""STEP 3: Closure analysis — counting unknowns vs junction/boundary conditions per perturbative order
and per sector, explicitly listing every missing physical condition, surface source, and author decision."""
from __future__ import annotations

def run():
    sectors_by_order = [
        {
            "order": "O(v^0, eps2^0, s^0) — static spherical background",
            "fields_each_side": "N(r), L(r), phi(r), P(r) [u^mu=(1/N,0,0,0) fixed by unit norm & spherical symmetry]",
            "ode_constants_interior_plus_exterior": {
                "metric_N_L": "2 (N_-, L_- with regularity at r=0) + 2 (M_ext, N_inf exterior) -> 2 matching conditions at r=R (N, L or [K^{tt}-K gamma^{tt}-B^{n tt}], [K^{th th}-K gamma^{th th}])",
                "scalar_phi": "1 interior (phi_c) + 1 exterior (phi_inf, Q_phi) -> 2 conditions at r=R ([phi]=0, [d_n phi]=4 pi G_s sigma_phi)",
                "surface_radius_R": "1 unknown R -> 1 surface-position condition ([P]=0 => P^-(R)=0 or thin-shell K_bar^{ab} S_{ab}=[T_{nn}])",
            },
            "status_if_sources_and_D5_fixed": "Locally countable once D5 (S1 vs S2), SURF-SRC (S_ab, sigma_phi), and EOS (D6) are fixed; globally blocked by G03 FAIL (0.0006336400706937403 > 1e-8) on the reference star.",
            "missing_items": [
                {"id": "D5 / SURF-SRC", "category": "b_requires_author_choice"},
                {"id": "D6", "category": "b_requires_author_choice"},
                {"id": "G03", "category": "c_still_unclarified"},
            ],
        },
        {
            "order": "O(v^1, eps2^0, s^0) — l=1 odd-parity aether & shift sector",
            "fields_each_side": "w1(r), b1(r), A1(r) [with C1^{(2)} first integral on each side]",
            "unknowns_vs_conditions": {
                "local_junction_conditions": "3 continuity conditions ([w1], [b1], [A1]) + 3 flux jumps ([P_perp J^n_r], [P_perp J^n_th], [K^{t th}-B_{ae,eff}^{n t th}]) + 1 normal-metric boundary term B_{ae,eff}^{n na}/B_{ae,eff}^{n nn} (nonzero since u^r != 0)",
                "charge_condition": "[C1^{(2)}] = sigma_{A1}^{(2)} (M3 v2 §5.1); A10 l=3 sources valid ONLY on C1^{(2)} = 0 branch",
            },
            "status": "NOT CLOSED: requires D5/SURF-SRC (j_{perp}^{surf}, S^{t th}), D3 (M1-min vs M1-ct), SURF-DATA (gauge fixing vs free delta g_{na}, delta g_{nn}), and clarification of UNC-AE-GNA and UNC-C1-NEQ-0.",
            "missing_items": [
                {"id": "D3", "category": "b_requires_author_choice"},
                {"id": "D5 / SURF-SRC", "category": "b_requires_author_choice"},
                {"id": "SURF-DATA", "category": "b_requires_author_choice"},
                {"id": "UNC-AE-GNA", "category": "c_still_unclarified"},
                {"id": "UNC-C1-NEQ-0", "category": "c_still_unclarified"},
            ],
        },
        {
            "order": "O(v^0, eps2^1, s^0) — l=2 even-parity Regge-Wheeler tidal sector",
            "fields_each_side": "H0(r), H2(r), K_RW(r), delta phi_2(r), surface amplitude xi2",
            "unknowns_vs_conditions": {
                "induced_metric_continuity": "[gamma_{tt}]_e1 = [H0 + 2 xi2 N'/N] = 0, [gamma_{th th}]_e1 = [K_RW + 2 xi2/R] = 0",
                "extrinsic_plus_aether_jump": "3 tangential metric jumps [K^{ab}-K gamma^{ab}-B_{ae,eff}^{n ab}]_e1 = -8 pi G_s S^{ab}_e1",
                "scalar_jump": "[d_n delta phi_2] = 4 pi G_s sigma_{phi,2}",
                "surface_amplitude_xi2": "1 surface-position equation at O(eps2^1) fixing xi2 (e.g., [delta P_2 + xi2 P'] = 0 for shell-free fluid)",
            },
            "status": "NOT CLOSED: requires D4 (K0 prescription), D5/SURF-SRC (S^{ab}_e1, sigma_{phi,2}), SURF-XI2 (physical surface definition vs prescribed xi2), and D6 (interior EOS interfaces).",
            "missing_items": [
                {"id": "D4", "category": "b_requires_author_choice"},
                {"id": "D5 / SURF-SRC", "category": "b_requires_author_choice"},
                {"id": "SURF-XI2", "category": "b_requires_author_choice"},
                {"id": "UNC-REF-K0", "category": "c_still_unclarified"},
            ],
        },
        {
            "order": "O(v^3, eps2^0, s^0) — l=3 odd-parity sector (sigma_A^(3) target)",
            "fields_each_side": "w3(r), b3(r), A3(r) [Level 1: g_tr=0; Level 2 adds g_tr^{(3)} = s*eps_r*P3*v^3, g_{r th}^{(3)} = s*eps_rt*Q3*v^3]",
            "unknowns_vs_conditions": {
                "Level_1_g_tr_0": "3 continuity + 3 flux jumps at r=R ([C3^{(6)}]=sigma_{A3}, [w3'], [b3'], [A3']) + outer r_m BVP conditions (D1, D2, D7) + residual gauge KA-1 (A3(0)=0 vs A_{3,inf})",
                "Level_2_extended": "Additional off-diagonal metric variations delta g_{tr}, delta g_{r th} enter B_{ae,eff}^{n na} and Level-2 boundary remainder delta_q B_rem",
            },
            "status": "NOT CLOSED: requires D1, D2, D3, D4, D5, D7, D8, KA-1, KA-2, P15, SURF-DATA, SURF-SRC, plus unclarified UNC-REF-K0, UNC-C1-NEQ-0, UNC-AE-GNA, UNC-L2-BREM, UNC-M5D-A.",
            "missing_items": [
                {"id": "D1, D2, D3, D4, D5, D7, D8", "category": "b_requires_author_choice"},
                {"id": "KA-1, KA-2, P15, K1-K12", "category": "b_requires_author_choice"},
                {"id": "SURF-DATA, SURF-SRC", "category": "b_requires_author_choice"},
                {"id": "UNC-REF-K0, UNC-C1-NEQ-0, UNC-AE-GNA, UNC-L2-BREM, UNC-M5D-A", "category": "c_still_unclarified"},
            ],
        },
        {
            "order": "O(v^6, s^2, eps2^2) — mixed nonlinear accounting sector",
            "fields_each_side": "Cross-couplings of l=1, l=2, l=3 and Level-2 s-variations on Sigma: r = R + eps2 xi2 P2(theta)",
            "unknowns_vs_conditions": {
                "local_identities_verified": "Gauss-Codazzi 4D/3D decomposition and two-way aether boundary tensor B_{ae,eff}^{n rho sigma} verified exactly through O(v^6, s^2, eps2^2) on both KA-2 levels and xi2=0, 1/4.",
                "bvp_closure": "Inherits every open decision from lower orders; cannot be solved as a physical stellar BVP until all lower-order author decisions and G03 are resolved.",
            },
            "status": "NOT CLOSED: local variational algebra is verified, but global interior-exterior BVP is open.",
            "missing_items": [
                {"id": "All open items from O(v^0)..O(v^3) + SI-conv", "category": "b_requires_author_choice"},
                {"id": "G03 + UNC-*", "category": "c_still_unclarified"},
            ],
        },
    ]

    summary = {
        "interior_exterior_bvp_closed": False,
        "reason": "The variational surface terms and formal junction conditions are derived from the locked 4D action, but closing the interior-exterior BVP requires author choices (D1-D8, KA-1, KA-2, P15, SI-conv, K1-K12, SURF-DATA, SURF-SRC, SURF-XI2) and resolution of unclarified mathematical/numerical gates (G03 FAIL, UNC-REF-K0, UNC-C1-NEQ-0, UNC-AE-GNA, UNC-L2-BREM, UNC-M5D-A).",
        "work_order_recorded_by_author_2027_01_01": [
            "1. Surface variation and three-category decision inventory (this package, no stellar solution)",
            "2. G03 resolved separately in parallel (currently FAIL: 0.0006336400706937403 > 1e-8)",
            "3. Calibrated reference star and sigma_A^(3) only after both (1) and (2)",
        ],
    }

    checks = {
        "closure_all_five_orders_covered": len(sectors_by_order) == 5,
        "closure_bvp_honestly_marked_open": summary["interior_exterior_bvp_closed"] is False,
        "closure_all_missing_items_tagged": all(
            m["category"] in ("a_follows_from_action", "b_requires_author_choice", "c_still_unclarified")
            for s in sectors_by_order for m in s["missing_items"]
        ),
    }
    return {
        "sectors_by_order": sectors_by_order,
        "summary": summary,
        "checks": checks,
    }

if __name__ == "__main__":
    import json
    r = run()
    print(json.dumps(r["checks"], indent=2))
