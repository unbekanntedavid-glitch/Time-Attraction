#!/usr/bin/env python3
"""channel_ranking.py — Step 3: Pre-Registered Distinguishability Ranking of All 8 Astrophysical Channels.

Loads the pre-registered ranking rule (code/preregistered_ranking_rule.json) BEFORE
evaluating any channel, tags every channel with explicit provenance, and ranks strictly
inside ALLOWED points from Step 2 by:
    D = |Delta O_{TAL - GR}(allowed max)| / sqrt(sigma_meas^2 + sigma_model^2 + sigma_degen^2).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import csv
import json
import math
import os
import sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from allowed_region import binary_orbital_params, yagi2014_pdot_ratio, Z95


def evaluate_channels(c14_allowed, s1_sq, ns_tbl, regime_label):
    eos_names = ["SLy4", "BSk24", "DD2", "APR"]

    # 1. Triple Pulsar SEP — PSR J0337+1715 (Voisin et al. 2020)
    deltas_j0337 = []
    for e in eos_names:
        sig_sG = 4.0 * c14_allowed * ns_tbl[e]["J0337_NS"]["s_G_fixed_NB"]
        sig_ode = 4.0 * c14_allowed * ns_tbl[e]["J0337_NS"]["S_sf_ode"]
        deltas_j0337.extend([sig_sG / (1.0 + sig_sG), sig_ode / (1.0 + sig_ode)])
    dO_1 = 0.5 * (max(deltas_j0337) + min(deltas_j0337))
    sig_meas_1 = 1.8e-6 / Z95
    sig_model_1 = 0.5 * (max(deltas_j0337) - min(deltas_j0337))
    sig_degen_1 = 0.10 * sig_meas_1  # 10% spin red-noise systematic (Voisin et al. 2020); zero Galactic accel/distance degen

    # 2. Asymmetric WD-NS Binary Dipole Decay — PSR J1738+0333 (Freire et al. 2012)
    v_1738, ecc_1738 = binary_orbital_params(1.46, 0.181, 0.3547907398724, 3.4e-7)
    dips_1738 = []
    for e in eos_names:
        r_sG = yagi2014_pdot_ratio(c14_allowed, s1_sq, ns_tbl[e]["J1738_NS"]["s_G_fixed_NB"], 1.5e-4, v_1738, ecc_1738)["ratio_total"] - 1.0
        r_ode = yagi2014_pdot_ratio(c14_allowed, s1_sq, ns_tbl[e]["J1738_NS"]["S_sf_ode"], 1.5e-4, v_1738, ecc_1738)["ratio_total"] - 1.0
        dips_1738.extend([r_sG, r_ode])
    dO_2 = 0.5 * (max(dips_1738) + min(dips_1738))
    sig_meas_2 = 0.13
    sig_model_2 = 0.5 * (max(dips_1738) - min(dips_1738))
    sig_degen_2 = math.hypot(0.09, 0.67 * dO_2 if s1_sq == 1.0 else 0.0)

    # 3. Double Pulsar — PSR J0737-3039A/B (Kramer et al. 2021)
    v_0737, ecc_0737 = binary_orbital_params(1.338185, 1.248868, 0.1022515592973, 0.087777023)
    dips_0737 = [
        yagi2014_pdot_ratio(c14_allowed, s1_sq, ns_tbl[e]["J0737A_NS"]["s_G_fixed_NB"], ns_tbl[e]["J0737B_NS"]["s_G_fixed_NB"], v_0737, ecc_0737)["ratio_total"] - 1.0
        for e in eos_names
    ]
    dO_3 = 0.5 * (max(dips_0737) + min(dips_0737))
    sig_meas_3 = 6.3e-5
    sig_model_3 = 0.5 * (max(dips_0737) - min(dips_0737))
    sig_degen_3 = 4.0e-5

    # 4. Preferred-Frame MSP Orbital Precession (alpha_1_hat, Shao & Wex 2012)
    dO_4 = 4.0 * c14_allowed
    sig_meas_4 = 3.5e-5 / Z95
    sig_model_4 = 0.15 * dO_4
    sig_degen_4 = 0.70e-5

    # 5a. BH Ringdown QNM — LVK GW250114 (adopted slope from 10.5281/zenodo.25454124)
    dO_5a = 0.252 * c14_allowed
    sig_meas_5a = 0.04 / 1.645
    sig_model_5a = 0.25 * dO_5a
    sig_degen_5a = 0.015

    # 5b. BH Ringdown QNM — Next-Gen ET / CE / LISA
    dO_5b = 0.252 * c14_allowed
    sig_meas_5b = 0.001 / 1.645
    sig_model_5b = 0.25 * dO_5b
    sig_degen_5b = 3.0e-4

    # 6. BH Static Tidal Love Number — LISA BBH (adopted slope from 10.5281/zenodo.25454124)
    dO_6 = 0.137 * c14_allowed
    sig_meas_6 = 0.01
    sig_model_6 = 0.15 * dO_6
    sig_degen_6 = 0.01

    # 7. EHT BH Shadow / Photon Ring (adopted slope from tal_bh_shadow_qnm_2026-12-19)
    dO_7 = (0.0169166 / (3.0 * math.sqrt(3.0))) * c14_allowed
    sig_meas_7 = 0.05
    sig_model_7 = 0.10 * dO_7
    sig_degen_7 = 0.08

    # 8. Cosmological G_cosmo / G_N (BBN / CMB) on luminal alpha_2=0 slice
    dO_8 = 2.0 * c14_allowed
    sig_meas_8 = 0.05
    sig_model_8 = 0.02
    sig_degen_8 = 0.06

    raw_rows = [
        ("Triple Pulsar SEP (PSR J0337+1715)", "Delta_SEP", dO_1, sig_meas_1, sig_model_1, sig_degen_1, "first_principles_ode", "Voisin et al. (2020), A&A 638, A24"),
        ("WD-NS Binary Dipole (PSR J1738+0333)", "delta(Pdot_b/Pdot_GR)", dO_2, sig_meas_2, sig_model_2, sig_degen_2, "adopted_external_reference", "Freire et al. (2012) + Yagi et al. (2014)"),
        ("Double Pulsar (PSR J0737-3039A/B)", "delta(Pdot_b/Pdot_GR)", dO_3, sig_meas_3, sig_model_3, sig_degen_3, "adopted_external_reference", "Kramer et al. (2021) + Yagi et al. (2014)"),
        ("MSP Preferred-Frame alpha_1_hat (J1738)", "|alpha_1_hat|", dO_4, sig_meas_4, sig_model_4, sig_degen_4, "analytic_weak_field_ppn", "Shao & Wex (2012), CQG 29, 215018"),
        ("BH Ringdown QNM (LVK GW250114)", "|delta f_220|", dO_5a, sig_meas_5a, sig_model_5a, sig_degen_5a, "adopted_external_reference", "LVK (2025) + Zenodo 25454124"),
        ("BH Ringdown QNM (ET / CE / LISA proj.)", "|delta f_220|", dO_5b, sig_meas_5b, sig_model_5b, sig_degen_5b, "adopted_external_reference", "Bhagwat et al. (2022) + Zenodo 25454124"),
        ("BH Static Tidal Love (LISA BBH proj.)", "|k_2^polar|", dO_6, sig_meas_6, sig_model_6, sig_degen_6, "adopted_external_reference", "Cardoso et al. (2017) + Zenodo 25454124"),
        ("EHT BH Shadow / Photon Ring", "|delta b_crit/b_crit|", dO_7, sig_meas_7, sig_model_7, sig_degen_7, "adopted_external_reference", "EHT Collab. (2022) + BH shadow slope"),
        ("Cosmological G_cosmo/G_N (BBN / CMB)", "|G_cosmo/G_N - 1|", dO_8, sig_meas_8, sig_model_8, sig_degen_8, "analytic_weak_field_ppn", "Oost et al. (2018); Alvey et al. (2020)"),
    ]

    rows = []
    for name, obs_sym, dO, sm, smod, sdeg, prov, cite in raw_rows:
        sig_tot = math.sqrt(sm * sm + smod * smod + sdeg * sdeg)
        D_val = abs(dO) / sig_tot
        rows.append({
            "regime": regime_label,
            "channel": name,
            "observable": obs_sym,
            "provenance": prov,
            "c14_eval": c14_allowed,
            "s1_sq_eval": s1_sq,
            "delta_O_TAL_GR": float(dO),
            "sigma_meas": float(sm),
            "sigma_model": float(smod),
            "sigma_degen": float(sdeg),
            "sigma_total": float(sig_tot),
            "degen_fraction": float(sdeg / sig_tot),
            "D_distinguishability": float(D_val),
            "citation": cite,
        })

    rows.sort(key=lambda r: r["D_distinguishability"], reverse=True)
    for idx, r in enumerate(rows, 1):
        r["rank"] = idx
    return rows


def main():
    prereg_path = os.path.join(CODE_DIR, "preregistered_ranking_rule.json")
    if not os.path.exists(prereg_path):
        raise RuntimeError("Missing code/preregistered_ranking_rule.json!")
    with open(prereg_path, "r", encoding="utf-8") as f:
        prereg = json.load(f)

    with open(os.path.join(RES_DIR, "checkpoint1b_unified_model_gate.json"), "r", encoding="utf-8") as f:
        ns_tbl = json.load(f)["ns_structure_and_sensitivities"]
    with open(os.path.join(RES_DIR, "step2_allowed_region.json"), "r", encoding="utf-8") as f:
        step2 = json.load(f)

    c14_tierAB_s1_1 = step2["surviving_allowed_summary"]["tier_a_plus_b_luminal_s1sq_1_c14_max_conservative"]
    c14_tierAB_s1_hi = step2["surviving_allowed_summary"]["tier_a_plus_b_luminal_s1sq_large_c14_max_conservative"]
    c14_tierA_only = step2["surviving_allowed_summary"]["tier_a_only_luminal_c14_max"]

    rank_tierAB_general = evaluate_channels(c14_tierAB_s1_hi, 100.0, ns_tbl, "Tier_AB_surviving_general_s1")
    rank_tierAB_luminal = evaluate_channels(c14_tierAB_s1_1, 1.0, ns_tbl, "Tier_AB_surviving_luminal_s1_1")
    rank_tierA_only = evaluate_channels(c14_tierA_only, 1.0, ns_tbl, "Tier_A_weak_field_only")

    winner = rank_tierAB_general[0]
    out = {
        "meta": {
            "step": "Step 3 — Pre-Registered Astrophysical Channel Distinguishability Ranking",
            "preregistered_rule_file": "code/preregistered_ranking_rule.json",
            "metric": prereg["distinguishability_metric"]["formula"],
            "author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "license": "CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        },
        "winning_channel": {
            "name": winner["channel"],
            "observable": winner["observable"],
            "provenance": winner["provenance"],
            "D_at_TierAB_general_s1": winner["D_distinguishability"],
            "D_at_TierAB_luminal_s1_1": [r["D_distinguishability"] for r in rank_tierAB_luminal if r["channel"] == winner["channel"]][0],
            "D_at_TierA_only": [r["D_distinguishability"] for r in rank_tierA_only if r["channel"] == winner["channel"]][0],
            "degen_fraction": winner["degen_fraction"],
        },
        "ranking_TierAB_general_s1": rank_tierAB_general,
        "ranking_TierAB_luminal_s1_1": rank_tierAB_luminal,
        "ranking_TierA_only": rank_tierA_only,
    }

    with open(os.path.join(RES_DIR, "step3_channel_ranking.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    csv_path = os.path.join(RES_DIR, "step3_channel_ranking.csv")
    fields = ["rank", "channel", "observable", "provenance", "delta_O_TAL_GR", "sigma_meas", "sigma_model", "sigma_degen", "sigma_total", "D_distinguishability", "citation"]
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rank_tierAB_general:
            w.writerow({k: r[k] for k in fields})

    print(f"=== [Step 3] CHANNEL RANKING INSIDE SURVIVING Tier A+B REGION (general s_1^2, c_14 = {c14_tierAB_s1_hi:.2e}) ===")
    for r in rank_tierAB_general:
        print(f"  #{r['rank']} {r['channel']:40s} [{r['provenance'][:10]:10s}] | dO={r['delta_O_TAL_GR']:.2e} | sig_tot={r['sigma_total']:.2e} | D = {r['D_distinguishability']:.3e}")

    print(f"\n=== [Step 3] AT LUMINAL s_1^2 = 1.0 (c_14 = {c14_tierAB_s1_1:.2e}) ===")
    for r in rank_tierAB_luminal[:4]:
        print(f"  #{r['rank']} {r['channel']:40s} | dO={r['delta_O_TAL_GR']:.2e} | sig_tot={r['sigma_total']:.2e} | D = {r['D_distinguishability']:.3e}")

    print(f"\n>>> #1 WINNING CHANNEL: {winner['channel']} (D = {winner['D_distinguishability']:.3f}, degen_frac = {winner['degen_fraction']:.3f})")


if __name__ == "__main__":
    main()
