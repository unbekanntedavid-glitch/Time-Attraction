#!/usr/bin/env python3
"""crosscheck_dual_solver.py — Independent dual-solver cross-check:
  - Primary: DOP853 (r_ext=220 km, r_match_tid=75 km, rtol=1e-11, atol=1e-14)
  - Independent: Radau implicit Runge-Kutta (r_ext=260 km, r_match_tid=90 km, rtol=1e-10, atol=1e-13)
  - Fisher quadrature: N=4000 vs N=16000 log-spaced grid on ET-D and CE.

Output:
  results/dual_solver_crosscheck.json

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import os
import sys
import time

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

import eos_nuclear as EN
import solve_iloveq_tal as ILQ
import solve_gw_inspiral_fisher as GW


def rel_diff(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-30)


def main():
    t0 = time.time()
    eos = EN.make_nuclear_eos("SLy4")
    with open(os.path.join(RES_DIR, "iloveq_tal_sequences.json"), "r", encoding="utf-8") as fh:
        ilq_data = json.load(fh)
    with open(os.path.join(RES_DIR, "gw_inspiral_fisher.json"), "r", encoding="utf-8") as fh:
        gw_data = json.load(fh)

    cases = [
        ("GR_SLy4_1.4",         "GR",          0.0,  0.0, 0.00),
        ("EA_c0.05_SLy4_1.4",   "EA_c14_0.05", 0.0,  0.0, 0.05),
        ("SC_b-5.0_c0_SLy4_1.4","SC_b-5.0_c0", 0.0, -5.0, 0.00),
    ]

    iloveq_checks = {}
    max_I = max_L = max_Q = max_a = 0.0
    for cid, br, a0, b0, c14 in cases:
        ref = ilq_data["stars_14"][br]["SLy4"]
        hc = ref["hc"]
        pc = ref["phi_c"]
        if abs(pc) > 1e-12:
            pc_rad = ILQ.shoot_scalarized_phic(eos, hc, a0, b0, c14, r_ext=260.0, method="Radau", rtol=1e-10, atol=1e-13)
        else:
            pc_rad = 0.0
        st_rad = ILQ.solve_star_iloveq(
            eos, hc, alpha0=a0, beta0=b0, c14=c14, phi_c=pc_rad,
            r_ext=260.0, r_match_tid=90.0, method="Radau", rtol=1e-10, atol=1e-13,
        )
        dI = rel_diff(ref["I_bar"], st_rad["I_bar"])
        dL = rel_diff(ref["Lambda"], st_rad["Lambda"])
        dQ = rel_diff(ref["Q_bar"], st_rad["Q_bar"])
        da = rel_diff(abs(ref["alpha_A"]), abs(st_rad["alpha_A"])) if abs(ref["alpha_A"]) > 1e-8 else 0.0
        max_I = max(max_I, dI)
        max_L = max(max_L, dL)
        max_Q = max(max_Q, dQ)
        max_a = max(max_a, da)
        iloveq_checks[cid] = {
            "DOP853_220": {"I_bar": ref["I_bar"], "Lambda": ref["Lambda"], "Q_bar": ref["Q_bar"], "alpha_A": abs(ref["alpha_A"])},
            "Radau_260":  {"I_bar": st_rad["I_bar"], "Lambda": st_rad["Lambda"], "Q_bar": st_rad["Q_bar"], "alpha_A": abs(st_rad["alpha_A"])},
            "rel_diff_I_bar": dI,
            "rel_diff_Lambda": dL,
            "rel_diff_Q_bar": dQ,
            "rel_diff_alpha_A": da,
        }
        print(f"  [{cid:21s}] dI={dI:.2e}, dLam={dL:.2e}, dQ={dQ:.2e}, daA={da:.2e}", flush=True)

    # Boosted-star s_hat_A dual-solver check (SLy4, 1.46 Msun)
    s146 = gw_data["eos_star_data"]["SLy4"]["stars"]["1.460000"]
    _, s_hat_rad, _ = GW.solve_boosted_s_hat(eos, s146["hc_GR"], c14_val=1e-6, w1sq=1.0, r_ext=220.0, method="Radau", rtol=1e-10, atol=1e-13)
    d_shat = rel_diff(s146["s_hat_A"], s_hat_rad)
    print(f"  [Boosted s_hat SLy4 1.46] DOP853={s146['s_hat_A']:.8f}, Radau={s_hat_rad:.8f}, rel={d_shat:.2e}", flush=True)

    # Fisher quadrature check (N=4000 vs N=16000 on ET_D and CE_40km)
    L_t_sly = gw_data["forecasts"]["GW170817_like"]["Lambda_tilde_SLy4_GR"]
    fisher_checks = {}
    max_f_B = max_f_L = 0.0
    for det in GW.DETECTORS:
        if det["id"] not in ("ET_D", "CE_40km"):
            continue
        f4 = GW.run_fisher(1.46, 1.27, 40.0, L_t_sly, det, n_pts=4000)
        f16 = GW.run_fisher(1.46, 1.27, 40.0, L_t_sly, det, n_pts=16000)
        dB = rel_diff(f4["B_dip_90CL"], f16["B_dip_90CL"])
        dLt = rel_diff(f4["sigma_Lam_tilde"], f16["sigma_Lam_tilde"])
        max_f_B = max(max_f_B, dB)
        max_f_L = max(max_f_L, dLt)
        fisher_checks[det["id"]] = {
            "B_90_N4000": f4["B_dip_90CL"], "B_90_N16000": f16["B_dip_90CL"], "rel_diff_B_90": dB,
            "sigLam_N4000": f4["sigma_Lam_tilde"], "sigLam_N16000": f16["sigma_Lam_tilde"], "rel_diff_sigLam": dLt,
        }
        print(f"  [Fisher {det['id']:7s} N4k vs 16k] dB90={dB:.2e}, dSigLam={dLt:.2e}", flush=True)

    payload = {
        "meta": {"elapsed_s": round(time.time() - t0, 2)},
        "iloveq_checks": iloveq_checks,
        "boosted_s_hat_check": {
            "DOP853_160": s146["s_hat_A"],
            "Radau_220": s_hat_rad,
            "rel_diff_s_hat": d_shat,
        },
        "fisher_quadrature_checks": fisher_checks,
        "summary_max_rel_diffs": {
            "I_bar_radau260_vs_dop853_220": max_I,
            "Lambda_radau260_vs_dop853_220": max_L,
            "Q_bar_radau260_vs_dop853_220": max_Q,
            "alpha_A_radau260_vs_dop853_220": max_a,
            "boosted_s_hat_radau220_vs_dop853_160": d_shat,
            "fisher_B90_N16k_vs_N4k": max_f_B,
            "fisher_sigLam_N16k_vs_N4k": max_f_L,
        },
    }
    out_path = os.path.join(RES_DIR, "dual_solver_crosscheck.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved {out_path} in {payload['meta']['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
