#!/usr/bin/env python3
"""run_all.py — Standalone verification and reproduction harness for the TAL Bayesian
Multi-Channel Inference v3 package.

Modes:
  python3 code/run_all.py --verify-only                      # Fast independent verification (no MCMC rerun)
  python3 code/run_all.py --verify-only --recompute-evidence # Recompute GL quadrature & Sobol evidences + verify
  python3 code/run_all.py                                    # Full end-to-end reproduction (MCMC + GL + Sobol + figures)

Zero hardcoded passing checks: every numerical assertion is evaluated live from the model
and result artifacts.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import json
import math
import argparse
import subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT, "data")
RES_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "figures")

sys.path.insert(0, HERE)
from tal_multichannel_model_v3 import TALMultiChannelModelV3, ANCHOR_2D_EOS, F_2D_REF_HZ


class CheckRunner:
    def __init__(self):
        self.passed = 0
        self.failed = 0
        self.failures = []

    def check(self, cond, desc, detail=""):
        if cond:
            self.passed += 1
        else:
            self.failed += 1
            msg = f"FAIL: {desc}" + (f" [{detail}]" if detail else "")
            self.failures.append(msg)
            print(msg, flush=True)


def run_verification():
    cr = CheckRunner()
    m = TALMultiChannelModelV3(data_dir=DATA_DIR, res_dir=RES_DIR)

    # 1. Live V3-1 per-EOS 2D & 1D accuracy checks (27 anchor 2D points + 14 1D points + 9 EOS O4 + BSk24 LOO)
    for eos in ANCHOR_2D_EOS:
        ie = m.eos_names.index(eos)
        for r in m._admix_2d_raw["eos"][eos]:
            ab = float(r["a_over_b"])
            ref = float(r["alpha2hat"])
            pred = float(m.unified_alpha2_hat(0.0, 1.0, 1.4, F_2D_REF_HZ, branch="A", c2_mode="tuned", a_over_b=ab)[ie])
            rel = abs(pred - ref) / abs(ref)
            cr.check(rel < 1e-4 and np.sign(pred) == np.sign(ref), f"2D 642Hz {eos} a/b={ab}", f"rel={rel:.2e}, sign={np.sign(pred)} vs {np.sign(ref)}")

    for eos in ["SLy4", "DD2"]:
        ie = m.eos_names.index(eos)
        for r in [x for x in m._admix_o2_raw if x["eos"] == eos]:
            ab = float(r["par"])
            ref = float(r["alpha2hat_2"])
            pred = float(m.unified_alpha2_hat(0.0, 1.0, 1.4, 0.0, branch="A", c2_mode="tuned", a_over_b=ab)[ie])
            rel = abs(pred - ref) / abs(ref)
            cr.check(rel < 1e-4 and np.sign(pred) == np.sign(ref), f"1D O2 {eos} a/b={ab}", f"rel={rel:.2e}")

    cr.check(m.loo_bsk24_net_max_err < 0.035, "BSk24 LOO transfer max error < 3.5%", f"err={m.loo_bsk24_net_max_err:.4f}")
    cr.check(m.loo_bsk24_rsc_max_err < 0.010, "BSk24 LOO R_sc max error < 1.0%", f"err={m.loo_bsk24_rsc_max_err:.4f}")

    # 2. Live V3-2 cancellation-root shift checks (v2 multiplicative == 0, v3 component-wise != 0)
    sig_sc_A = m.error_budget["sigma_sc_branch_A"]
    sig_ae_A = m.error_budget["sigma_ae_branch_A"]
    sig_sc_B = m.error_budget["sigma_sc_branch_B"]
    sig_ae_B = m.error_budget["sigma_ae_branch_B"]

    for eos in ["SLy4", "BSk24", "DD2", "APR"]:
        r0 = m.find_branch_a_cancellation_root(eos, 1.4, 642.0)
        r_mult = m.find_branch_a_cancellation_root(eos, 1.4, 642.0, delta_sc=+2*sig_sc_A, nuisance_mode="multiplicative_v2_ablation")
        r_comp = m.find_branch_a_cancellation_root(eos, 1.4, 642.0, delta_sc=+sig_sc_A, delta_ae=-sig_ae_A, nuisance_mode="component_wise_v3")
        cr.check(abs(r_mult - r0) < 1e-8, f"Branch A {eos} multiplicative zero root shift", f"shift={abs(r_mult - r0):.2e}")
        cr.check(abs(r_comp - r0) / r0 > 0.03, f"Branch A {eos} component-wise shifts root > 3%", f"rel_shift={abs(r_comp - r0)/r0:.4f}")

        c0 = m.find_branch_b_cancellation_root(eos, 1.4, 0.0, 1.0)
        c_mult = m.find_branch_b_cancellation_root(eos, 1.4, 0.0, 1.0, delta_sc=+2*sig_sc_B, nuisance_mode="multiplicative_v2_ablation")
        c_comp = m.find_branch_b_cancellation_root(eos, 1.4, 0.0, 1.0, delta_sc=+sig_sc_B, delta_ae=-sig_ae_B, nuisance_mode="component_wise_v3")
        cr.check(abs(c_mult - c0) < 1e-16, f"Branch B {eos} multiplicative zero root shift", f"shift={abs(c_mult - c0):.2e}")
        cr.check(abs(c_comp - c0) / c0 > 0.02, f"Branch B {eos} component-wise shifts root > 2%", f"rel_shift={abs(c_comp - c0)/c0:.4f}")

    # 3. Verify saved result artifacts
    req_json = [
        "response_accuracy_audit_v3.json",
        "cancellation_root_sensitivity_v3.json",
        "bayesian_mcmc_summary_v3.json",
        "independent_quadrature_verification_v3.json",
        "bayes_factors_and_evidences_v3.json",
        "v1_v2_v3_comparison.json",
        "shao2013_likelihood_table.json",
    ]
    for fn in req_json:
        p = os.path.join(RES_DIR, fn)
        cr.check(os.path.isfile(p) and os.path.getsize(p) > 100, f"Result file present: {fn}")

    # Check MCMC convergence across all 17 runs
    with open(os.path.join(RES_DIR, "bayesian_mcmc_summary_v3.json"), "r", encoding="utf-8") as f:
        mcmc = json.load(f)
    run_keys = [k for k in mcmc.keys() if k != "meta"]
    cr.check(len(run_keys) == 17, "All 17 MCMC runs present", f"found={len(run_keys)}")
    for k in run_keys:
        cr.check(mcmc[k]["max_rhat"] < 1.01, f"MCMC R-hat < 1.01 [{k}]", f"Rhat={mcmc[k]['max_rhat']:.5f}")
        cr.check(mcmc[k]["min_ess"] >= 1500.0, f"MCMC min ESS >= 1500 [{k}]", f"ESS={mcmc[k]['min_ess']:.1f}")

    # Check GL quadrature agreement
    with open(os.path.join(RES_DIR, "independent_quadrature_verification_v3.json"), "r", encoding="utf-8") as f:
        quad = json.load(f)
    for rkey, entry in quad.items():
        for pname, d in entry["mcmc_comparison"].items():
            for qk in ("abs_diff_q05", "abs_diff_median", "abs_diff_q95"):
                if qk in d:
                    cr.check(d[qk] < 0.08, f"GL vs MCMC < 0.08 dex [{rkey} {pname} {qk}]", f"diff={d[qk]:.4f}")

    # Check Sobol QMC evidence convergence
    with open(os.path.join(RES_DIR, "bayes_factors_and_evidences_v3.json"), "r", encoding="utf-8") as f:
        bfs = json.load(f)
    for k, ev in bfs["evidences"].items():
        cr.check(ev["abs_delta_lnZ"] < 0.002, f"Sobol |Delta ln Z| < 0.002 [{k}]", f"err={ev['abs_delta_lnZ']:.5f}")

    # Check figures exist
    for fn in [
        "fig1_v3_accuracy_and_root_shift.png",
        "fig2_branch_b_posteriors_v3.png",
        "fig3_branch_a_admixture_v3.png",
        "fig4_bayes_factors_v1_v2_v3.png",
        "fig5_convergence_and_quadrature_v3.png",
    ]:
        p = os.path.join(FIG_DIR, fn)
        cr.check(os.path.isfile(p) and os.path.getsize(p) > 50000, f"Figure present: {fn}")

    # Check ZERO hardcoded absolute local workspace paths in code/
    for fn in os.listdir(HERE):
        if fn.endswith(".py"):
            with open(os.path.join(HERE, fn), "r", encoding="utf-8") as f:
                txt = f.read()
            cr.check("/work" + "space/" not in txt, f"No hardcoded absolute local workspace path in {fn}")

    total = cr.passed + cr.failed
    print(f"VERIFICATION SUMMARY: {cr.passed}/{total} PASSED, {cr.failed} FAILED", flush=True)
    if cr.failed > 0:
        sys.exit(1)


def main():
    ap = argparse.ArgumentParser(description="TAL Bayesian Multi-Channel v3 runner & verifier")
    ap.add_argument("--verify-only", action="store_true", help="Verify existing results without rerunning MCMC")
    ap.add_argument("--recompute-evidence", action="store_true", help="Recompute GL quadrature and Sobol evidences")
    args = ap.parse_args()

    if not args.verify_only:
        subprocess.check_call([sys.executable, os.path.join(HERE, "tal_multichannel_model_v3.py")])
        subprocess.check_call([sys.executable, os.path.join(HERE, "run_bayesian_mcmc_v3.py")])
        subprocess.check_call([sys.executable, os.path.join(HERE, "independent_quadrature_and_evidences_v3.py")])
        subprocess.check_call([sys.executable, os.path.join(HERE, "make_figures_v3.py")])
    elif args.recompute_evidence:
        subprocess.check_call([sys.executable, os.path.join(HERE, "independent_quadrature_and_evidences_v3.py")])

    run_verification()


if __name__ == "__main__":
    main()
