#!/usr/bin/env python3
"""run_all.py — Verification and reproduction driver for the Bayesian multi-channel TAL v2 package (B01-B04).

Usage (from any clean extraction of the archive):
    python3 code/run_all.py --verify-only     fast verification of inputs, code, results, figures
    python3 code/run_all.py --verify-only --recompute-evidence
                                             additionally re-integrates all 9 Sobol evidences (~12 min)
    python3 code/run_all.py --full           re-runs the Shao likelihood table, the MCMC, the quadrature
                                             and evidence integration and the figures, keeping the
                                             shipped results as backup *.shipped copies, then verifies

All paths are resolved relative to this file; nothing depends on the directory from which it is run.
Every check compares independently recomputed or cross-file quantities against stored values and
reports the measured deviation; no check is hard-coded to pass.

Exit status 0 if every check passes, 1 otherwise.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import json
import math
import time
import shutil
import hashlib
import argparse
import subprocess

sys.dont_write_bytecode = True

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

DATA = os.path.join(ROOT, "data")
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
REP = os.path.join(ROOT, "reports")

RESULTS_FILES = [
    "shao2013_likelihood_table.json",
    "bayesian_mcmc_summary_v2.json",
    "posterior_samples_v2.npz",
    "independent_quadrature_verification_v2.json",
    "bayes_factors_and_evidences_v2.json",
    "v1_to_v2_comparison.json",
]
CODE_FILES = [
    "tal_multichannel_model_v2.py",
    "shao2013_msp_likelihood.py",
    "run_bayesian_mcmc_v2.py",
    "independent_quadrature_and_evidences_v2.py",
    "compute_eos_tidal_and_sensitivities.py",
    "eos_nuclear.py",
    "eos_read2009.py",
    "make_figures_v2.py",
    "run_all.py",
]
DATA_FILES = [
    "observational_channels_v2.json",
    "eos_nuclear_summary.json",
    "branch_b_route2_nuclear.json",
    "branch_a_o4_nuclear.json",
    "branch_a_admix_nuclear.json",
    "tal_2d_admix_642Hz.json",
    os.path.join("lalsuite", "LALSimNeutronStarEOS_APR.dat.gz"),
    os.path.join("lalsuite", "LALSimNeutronStarEOS_GPPVA_DD2_BSK24.dat.gz"),
    os.path.join("lalsuite", "LALSimNeutronStarEOS_SLY4.dat.gz"),
]
FIGURES = [
    "fig1_shao2013_msp_likelihoods",
    "fig2_posteriors_and_v1_vs_v2",
    "fig3_unified_response_and_eos_weights",
    "fig4_bayes_factors_and_quadrature_check",
    "fig5_channel_corner_branch_b_branch_a",
]

NPZ_COLUMNS = {
    "branch_b_joint_per_object_tuned": ["log10_c14", "log10_c1", "log10_xrel", "M1", "M2", "kappa_s", "delta_mod"],
    "branch_b_joint_universal_common_data_tuned": ["log10_c14", "log10_c1", "log10_xrel", "kappa_s", "delta_mod"],
    "branch_b_joint_per_object_generic_c2": ["log10_c14", "log10_c1", "log10_xrel", "M1", "M2", "kappa_s", "delta_mod"],
    "branch_b_audit_B01_v1_double_counted_generic_c2": ["log10_c14", "log10_c1", "log10_xrel", "M1", "M2", "kappa_s", "delta_mod"],
    "branch_b_audit_B02_gaussian_msp_tuned": ["log10_c14", "log10_c1", "log10_xrel", "M1", "M2", "kappa_s", "delta_mod"],
    "branch_b_ch1_msp_only": ["log10_c14", "log10_c1", "log10_xrel", "M1", "M2", "kappa_s", "delta_mod"],
    "branch_b_ch2_ch4_binary_ppn_only": ["log10_c14", "log10_c1", "log10_xrel", "M1", "M2", "kappa_s", "delta_mod"],
    "branch_a_admix_joint_per_object": ["log10_ab", "log10_xrel", "log10_c14", "log10_c1", "M1", "M2", "kappa_s", "delta_mod"],
    "branch_a_admix_joint_universal_common_data": ["log10_ab", "log10_xrel", "log10_c14", "log10_c1", "kappa_s", "delta_mod"],
    "branch_a_admix_at_xb1_per_object": ["log10_ab", "log10_c14", "log10_c1", "M1", "M2", "kappa_s", "delta_mod"],
    "branch_a_admix_at_xb1_universal_common_data": ["log10_ab", "log10_c14", "log10_c1", "kappa_s", "delta_mod"],
}

CHECKS = []


def check(name, ok, detail=""):
    ok = bool(ok)
    CHECKS.append((name, ok, detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""), flush=True)
    return ok


def load_json(path):
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------
def check_files():
    print("\n== 1. Package files ==")
    for f in DATA_FILES:
        p = os.path.join(DATA, f)
        check(f"data present: data/{f}", os.path.isfile(p) and os.path.getsize(p) > 0)
    for f in CODE_FILES:
        p = os.path.join(HERE, f)
        check(f"code present: code/{f}", os.path.isfile(p) and os.path.getsize(p) > 0)
    for f in RESULTS_FILES:
        p = os.path.join(RES, f)
        check(f"results present: results/{f}", os.path.isfile(p) and os.path.getsize(p) > 0)
    for f in FIGURES:
        for ext in ("png", "pdf"):
            p = os.path.join(FIG, f"{f}.{ext}")
            ok = os.path.isfile(p) and os.path.getsize(p) > 5000
            if ok and ext == "png":
                with open(p, "rb") as fh:
                    ok = fh.read(8) == b"\x89PNG\r\n\x1a\n"
            if ok and ext == "pdf":
                with open(p, "rb") as fh:
                    ok = fh.read(4) == b"%PDF"
            check(f"figure present and valid: figures/{f}.{ext}", ok)
    check("LICENSE.txt present", os.path.isfile(os.path.join(ROOT, "LICENSE.txt")))
    check("README.md present", os.path.isfile(os.path.join(ROOT, "README.md")))


def check_manifest():
    print("\n== 2. SHA-256 manifest ==")
    man = os.path.join(ROOT, "SHA256SUMS.txt")
    if not os.path.isfile(man):
        check("SHA256SUMS.txt present", False)
        return
    listed = {}
    with open(man, "r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            h, name = line.split(None, 1)
            listed[name.lstrip("*").strip()] = h
    bad = []
    for name, h in listed.items():
        p = os.path.join(ROOT, name)
        if not os.path.isfile(p) or sha256(p) != h:
            bad.append(name)
    present = set()
    for dp, dn, fn in os.walk(ROOT):
        dn[:] = [d for d in dn if d not in ("__pycache__", "package")]
        for f in fn:
            rel = os.path.relpath(os.path.join(dp, f), ROOT)
            if rel != "SHA256SUMS.txt":
                present.add(rel)
    missing = sorted(present - set(listed))
    check("SHA256SUMS.txt: every listed hash matches", not bad, f"{len(listed)} entries, mismatches: {bad}")
    check("SHA256SUMS.txt: covers every file in the archive", not missing, f"unlisted: {missing}")
    meta = [p for p in present if "ZENODO_ACADEMIA_METADATA" in p]
    check("no ZENODO_ACADEMIA_METADATA file inside the archive", not meta, f"{meta}")


def check_paths_and_syntax():
    print("\n== 3. Code portability ==")
    needles = ["/" + "workspace", "/" + "home/", "/" + "tmp/", "C:" + "\\"]
    for f in CODE_FILES:
        p = os.path.join(HERE, f)
        src = open(p, "r", encoding="utf-8").read()
        hits = [n for n in needles if n in src]
        try:
            compile(src, p, "exec")
            syn = True
        except SyntaxError as e:
            syn = False
            hits.append(f"SyntaxError {e}")
        check(f"code/{f}: compiles and has no absolute local paths", syn and not [n for n in needles if n in src], f"hits={hits}")
    # data / results must not reference local absolute paths either
    bad = []
    for dp, dn, fn in os.walk(ROOT):
        dn[:] = [d for d in dn if d not in ("__pycache__", "package", "figures")]
        for f in fn:
            if f.endswith((".json", ".py", ".md", ".tex", ".txt")):
                txt = open(os.path.join(dp, f), "r", encoding="utf-8", errors="ignore").read()
                if ("/" + "workspace") in txt:
                    bad.append(os.path.relpath(os.path.join(dp, f), ROOT))
    check("no absolute local paths in text files of the archive", not bad, f"{bad}")


def check_inputs():
    print("\n== 4. Observational inputs (B01, B02) ==")
    obs = load_json(os.path.join(DATA, "observational_channels_v2.json"))
    ppn = obs["channel_4_solar_system_ppn_and_gw_speed"]["solar_system_ppn_only"]
    check("B01: Solar-System channel uses |alpha_2| < 2.4e-7 (solar spin axis)",
          abs(ppn["abs_alpha2_solar_spin_95cl"] - 2.4e-7) < 1e-15, f"{ppn['abs_alpha2_solar_spin_95cl']}")
    check("B01: LLR |alpha_1| < 1e-4", abs(ppn["abs_alpha1_llr_95cl"] - 1e-4) < 1e-12)
    check("B01: MSP bound |alpha_2| < 2e-9 kept only as v1 legacy audit value",
          abs(ppn["v1_legacy_double_counted_alpha2_msp_95cl"] - 2e-9) < 1e-18)
    ch1 = obs["channel_1_isolated_msps_shao2013"]
    names = [p["name"] for p in ch1["pulsars"]]
    check("B02: two solitary MSPs in channel 1", names == ["PSR B1937+21", "PSR J1744-1134"], f"{names}")
    b = obs["channel_2_binary_pulsars_dipolar"]["systems"]
    check("three binary pulsar systems in channel 2", len(b) == 3, f"{[s['name'] for s in b]}")


def check_shao_table():
    print("\n== 5. Shao et al. (2013) likelihood table (B02) ==")
    from shao2013_msp_likelihood import Shao2013MSPLikelihood
    t = load_json(os.path.join(RES, "shao2013_likelihood_table.json"))
    v = t["verification_vs_shao2013"]
    for key, pub in (("B1937_mc_inv_95cl", 2.5e-8), ("J1744_mc_inv_95cl", 1.5e-8), ("combined_mc_inv_product_95cl", 1.6e-9)):
        r = v[key] / pub
        check(f"published bound reproduced within 15%: {key}", 0.85 <= r <= 1.15, f"ratio={r:.3f}")
    g = np.array(t["a2_grid"])
    check("likelihood grid symmetric and increasing", np.all(np.diff(g) > 0) and abs(g[0] + g[-1]) < 1e-15, f"{len(g)} nodes")
    like = Shao2013MSPLikelihood(os.path.join(RES, "shao2013_likelihood_table.json"))
    for nm in ("PSR B1937+21", "PSR J1744-1134"):
        d = t["pulsars"][nm]
        lg = np.array(d["logL_grid"])
        # fast evaluator reproduces stored grid nodes (the outer endpoints |a2| = 1e-4 lie on the
        # table boundary, where the evaluator switches to the asymptotic continuation)
        inner = np.abs(g) < like.a2_max * (1.0 - 1e-12)
        dev = float(np.max(np.abs(like.loglike(nm, g[inner]) - lg[inner])))
        check(f"fast evaluator reproduces stored log L on grid nodes: {nm}", dev < 0.02, f"max |dlogL|={dev:.2e}")
        # heavy tails: far slower than the Gaussian decay used in v1; compare log L at 1e-6 with a
        # Gaussian matched to the published 95% CL
        l_1e6 = float(like.loglike(nm, np.array([1.0e-6]))[0]) - float(d["logL_at_0"])
        sg = (2.5e-8 if "B1937" in nm else 1.5e-8) / 1.959963984540054
        l_gauss = -0.5 * (1.0e-6 / sg) ** 2
        check(f"heavy tail vs Gaussian at |alpha2_hat| = 1e-6: {nm}", l_1e6 > l_gauss + 5.0,
              f"ln L/L0 = {l_1e6:.2f} (Shao) vs {l_gauss:.1f} (Gaussian)")
        # outside the grid the evaluator continues with C/|a2|
        far = np.array([2e-4, -3e-4])
        expct = math.log(d["asymptotic_C_tail"]) - np.log(np.abs(far))
        dev2 = float(np.max(np.abs(like.loglike(nm, far) - expct)))
        check(f"tail continuation beyond grid: {nm}", dev2 < 1e-9, f"dev={dev2:.1e}")


def check_model():
    print("\n== 6. Unified response model and error budget (B03) ==")
    from tal_multichannel_model_v2 import TALMultiChannelModelV2
    m = TALMultiChannelModelV2()
    S = load_json(os.path.join(RES, "bayesian_mcmc_summary_v2.json"))
    eb_stored = S["meta"]["error_budget"]
    worst = max(abs(m.error_budget[k] - eb_stored[k]) / max(abs(eb_stored[k]), 1e-30) for k in eb_stored)
    check("error budget recomputed from model matches MCMC metadata", worst < 1e-10, f"max rel dev={worst:.1e}")
    eb = m.error_budget
    tot_b = math.sqrt(eb["max_pchip_vs_akima_branch_B_1p2_1p8"] ** 2 + eb["o4_truncation_and_mass_scale_642Hz"] ** 2
                      + eb["coupling_slice_tolerance_branch_B"] ** 2)
    check("Branch B total sigma_mod equals quadrature sum of its components",
          abs(tot_b - eb["total_fractional_sigma_mod_branch_B"]) < 1e-12, f"{tot_b:.6f}")
    o4 = math.sqrt(eb["max_o4_shift_642Hz"] ** 4 + (0.15 * eb["max_o4_shift_642Hz"]) ** 2)
    check("O(Omega^4) truncation term = sqrt(shift^4 + (0.15 shift)^2)",
          abs(o4 - eb["o4_truncation_and_mass_scale_642Hz"]) < 1e-12, f"{o4:.6f}")
    # Branch A at a/b = 0, c14 ~ 0, x_rel = 1 reproduces tabulated alpha2hat_2 (SLy4, 1.4)
    ie = m.eos_names.index("SLy4")
    a2 = m.unified_alpha2_hat(0.0, 1.0, 1.4, 0.0, "A", "tuned", a_over_b=0.0)[ie]
    ref = m.a2_branchA_14["SLy4"]
    check("Branch A response reproduces tabulated alpha2hat_2 (SLy4, 1.4 Msun)", abs(a2 / ref - 1) < 1e-9, f"{a2:.6e} vs {ref:.6e}")
    # spin term: ratio f=641.93 / f=0 equals 1 + k4 Omega^2
    a2f = m.unified_alpha2_hat(0.0, 1.0, 1.4, 641.93, "A", "tuned", a_over_b=0.0)[ie]
    om = 2 * math.pi * 641.93
    check("O(Omega^4) spin factor applied consistently (SLy4, 641.93 Hz)",
          abs(a2f / a2 - (1 + m.k4_14_si["SLy4"] * om * om)) < 1e-9, f"ratio={a2f / a2:.5f}")
    # tuned c2 gives alpha2_PPN = 0
    _, a2p, c2 = m.ppn_alpha1_alpha2(1e-8, "tuned")
    check("tuned c2 gives alpha2_PPN = 0", abs(a2p) < 1e-18 and abs(c2 - 1e-8 / (1 - 2e-8)) < 1e-20)
    a1, a2g, _ = m.ppn_alpha1_alpha2(1e-8, "generic")
    check("generic c2: alpha1 = -4 c14", abs(a1 + 4e-8) < 1e-20, f"alpha2_PPN={a2g:.3e}")
    # admixture suppression decreases with a/b
    s = [float(m.admix_suppression(x)) for x in (0.0, 10.0, 100.0, 1000.0)]
    check("Branch A admixture suppression decreases with a/b", all(s[i] > s[i + 1] for i in range(3)) and abs(s[0] - 1) < 1e-9,
          f"{[round(x, 5) for x in s]}")
    # EOS weights
    w = m.eos_weights_gw
    ws = S["meta"]["eos_weights_gw170817_j0740"]
    dev = max(abs(w[i] - ws[e]) for i, e in enumerate(m.eos_names))
    check("B04: GW170817+J0740 EOS weights sum to 1 and match stored", abs(w.sum() - 1) < 1e-12 and dev < 1e-12,
          ", ".join(f"{e}={w[i]:.4f}" for i, e in enumerate(m.eos_names)))
    return m


def check_mcmc():
    print("\n== 7. MCMC convergence and posterior samples ==")
    S = load_json(os.path.join(RES, "bayesian_mcmc_summary_v2.json"))
    Z = np.load(os.path.join(RES, "posterior_samples_v2.npz"))
    runs = [k for k in S if k != "meta"]
    check("15 MCMC configurations stored", len(runs) == 15, f"{len(runs)}")
    max_r = max(S[k]["max_rhat"] for k in runs)
    min_e = min(S[k]["min_ess"] for k in runs)
    check("all configurations: max split R-hat < 1.01", max_r < 1.01, f"max R-hat={max_r:.5f}")
    check("all configurations: min ESS > 2000", min_e > 2000, f"min ESS={min_e:.0f}")
    check("stored sample sets match expected labels", sorted(Z.files) == sorted(NPZ_COLUMNS), f"{len(Z.files)} arrays")
    worst = 0.0
    worst_lbl = ""
    for k, cols in NPZ_COLUMNS.items():
        arr = Z[k].astype(float)
        if arr.shape[1] != len(cols) or list(S[k]["summary"].keys()) != cols:
            check(f"npz columns consistent: {k}", False, f"shape={arr.shape}")
            continue
        if not np.all(np.isfinite(arr)):
            check(f"npz finite: {k}", False)
        for i, c in enumerate(cols):
            d = S[k]["summary"][c]
            q = np.quantile(arr[:, i], [0.05, 0.5, 0.95])
            scale = max(d["q95"] - d["q05"], 1e-12)
            for a, b in zip(q, (d["q05"], d["median"], d["q95"])):
                r = abs(a - b) / scale
                if r > worst:
                    worst, worst_lbl = r, f"{k}:{c}"
    check("thinned npz samples reproduce summary quantiles within 3% of the 90% interval", worst < 0.03,
          f"max dev={worst:.4f} at {worst_lbl}")
    # physical support
    ok = True
    for k in Z.files:
        cols = NPZ_COLUMNS[k]
        arr = Z[k].astype(float)
        lc = arr[:, cols.index("log10_c14")]
        l1 = arr[:, cols.index("log10_c1")]
        ok &= bool(np.all(lc >= -11.0) and np.all(lc <= -3.0) and np.all(l1 >= lc - 1e-5) and np.all(l1 <= -1.0))
    check("samples respect prior support and c1 >= c14", ok)


def check_quadrature(m, recompute=True):
    print("\n== 8. Independent Gauss-Legendre quadrature vs MCMC ==")
    import independent_quadrature_and_evidences_v2 as Q
    stored = load_json(os.path.join(RES, "independent_quadrature_verification_v2.json"))
    S = load_json(os.path.join(RES, "bayesian_mcmc_summary_v2.json"))
    jobs = {
        "branch_b_joint_per_object_tuned": ("tuned", "solar_only_v2", "per_object"),
        "branch_b_joint_universal_common_data_tuned": ("tuned", "solar_only_v2", "universal_common_data"),
        "branch_b_joint_per_object_generic_c2": ("generic", "solar_only_v2", "per_object"),
    }
    maxdiff = 0.0
    for label, (c2m, ppnm, mm) in jobs.items():
        st = stored[label]
        if recompute:
            q = Q.deterministic_gl_quadrature_branch_b(m, c2_mode=c2m, ppn_mode=ppnm, model_mode=mm)
            dev = max(abs(q[p][qq] - st["quadrature"][p][qq]) for p in ("log10_c14", "log10_xrel") for qq in ("q16", "q50", "q84", "q95"))
            check(f"quadrature recomputed reproduces stored quantiles: {label}", dev < 1e-9, f"max dev={dev:.1e} dex")
        for p in ("log10_c14", "log10_xrel"):
            mc = S[label]["summary"][p]
            for qn, mk, qk in (("median", "median", "q50"), ("q95", "q95", "q95")):
                d = abs(mc[mk] - st["quadrature"][p][qk])
                rec = st["mcmc_comparison"][p]["abs_diff_" + ("median" if qn == "median" else "q95")]
                check(f"stored MCMC-quadrature difference consistent: {label} {p} {qn}", abs(d - rec) < 1e-9, f"{d:.4f} dex")
                maxdiff = max(maxdiff, d)
    check("MCMC and independent GL quadrature agree within 0.05 dex for all 12 quantiles", maxdiff < 0.05,
          f"max |diff|={maxdiff:.4f} dex")


def check_evidences(m, recompute=False):
    print("\n== 9. Evidences and Bayes factors ==")
    BF = load_json(os.path.join(RES, "bayes_factors_and_evidences_v2.json"))
    ev = BF["evidences"]
    bfs = BF["bayes_factors"]
    ok = all(abs(0.5 * abs(e["lnZ_half1"] - e["lnZ_half2"]) - e["abs_delta_lnZ"]) < 1e-12 for e in ev.values())
    check("stored half-split evidence errors consistent", ok, f"{len(ev)} evidences")
    mx = max(e["abs_delta_lnZ"] for e in ev.values())
    check("all Sobol evidence half-split errors < 0.001", mx < 0.001, f"max |dlnZ|={mx:.2e}")
    pairs = {
        "B_branchB_per_over_universal_common_data": ("B_per_tuned_solar", "B_uni_tuned_solar"),
        "B_branchA_per_over_universal_common_data": ("A_per_tuned_solar", "A_uni_tuned_solar"),
        "B_branchA_xb1_per_over_universal_common_data": ("A_xb1_per_tuned_solar", "A_xb1_uni_tuned_solar"),
        "B_branchB_tuned_over_generic_c2_v2_solar_only": ("B_per_tuned_solar", "B_per_generic_solar"),
        "B_branchB_tuned_over_generic_c2_v1_double_counted_audit": ("B_per_tuned_solar", "B_per_generic_v1_double_counted"),
        "B_branchA_over_branchB_per_object_common_data": ("A_per_tuned_solar", "B_per_tuned_solar"),
        "B_EOS_gw170817_over_uniform_branchB": ("B_per_tuned_solar", "B_per_tuned_uniform_eos"),
    }
    for k, (n, d) in pairs.items():
        lnB = ev[n]["lnZ"] - ev[d]["lnZ"]
        err = math.hypot(ev[n]["abs_delta_lnZ"], ev[d]["abs_delta_lnZ"])
        ok = abs(lnB - bfs[k]["lnB"]) < 1e-12 and abs(math.exp(lnB) - bfs[k]["B"]) < 1e-12 and abs(err - bfs[k]["err_lnB"]) < 1e-12
        check(f"Bayes factor recomputed from evidences: {k}", ok, f"lnB={lnB:+.4f} +/- {err:.4f}, B={math.exp(lnB):.3f}")
    if recompute:
        import independent_quadrature_and_evidences_v2 as Q
        jobs = [
            ("B_per_tuned_solar", "B", "per_object", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, 3001),
            ("B_uni_tuned_solar", "B", "universal_common_data", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, 3002),
            ("B_per_generic_solar", "B", "per_object", "generic", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, 3003),
            ("B_per_generic_v1_double_counted", "B", "per_object", "generic", "v1_legacy_double_counted", "gw170817_j0740", "shao2013_heavy_tail", False, 3004),
            ("B_per_tuned_uniform_eos", "B", "per_object", "tuned", "solar_only_v2", "uniform", "shao2013_heavy_tail", False, 3005),
            ("A_per_tuned_solar", "A", "per_object", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, 3006),
            ("A_uni_tuned_solar", "A", "universal_common_data", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", False, 3007),
            ("A_xb1_per_tuned_solar", "A", "per_object", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", True, 3008),
            ("A_xb1_uni_tuned_solar", "A", "universal_common_data", "tuned", "solar_only_v2", "gw170817_j0740", "shao2013_heavy_tail", True, 3009),
        ]
        for name, br, mm, c2m, ppnm, ew, lk, fx1, sd in jobs:
            r = Q.sobol_evidence(m, br, mm, c2m, ppnm, ew, lk, fx1, n_pow2=17, seed=sd)
            dev = abs(r["lnZ"] - ev[name]["lnZ"])
            check(f"Sobol evidence re-integrated: {name}", dev < 1e-9, f"lnZ={r['lnZ']:.6f}, dev={dev:.1e}")


def check_comparison():
    print("\n== 10. v1 -> v2 comparison ==")
    C = load_json(os.path.join(RES, "v1_to_v2_comparison.json"))
    S = load_json(os.path.join(RES, "bayesian_mcmc_summary_v2.json"))
    BF = load_json(os.path.join(RES, "bayes_factors_and_evidences_v2.json"))["bayes_factors"]
    v2 = C["v2"]
    mapping = {
        "branch_b_per_tuned_log10_c14_q95": S["branch_b_joint_per_object_tuned"]["summary"]["log10_c14"]["q95"],
        "branch_b_per_tuned_log10_xrel_q95": S["branch_b_joint_per_object_tuned"]["summary"]["log10_xrel"]["q95"],
        "branch_b_generic_c2_log10_c14_q95": S["branch_b_joint_per_object_generic_c2"]["summary"]["log10_c14"]["q95"],
        "branch_b_generic_c2_log10_xrel_q95": S["branch_b_joint_per_object_generic_c2"]["summary"]["log10_xrel"]["q95"],
        "branch_a_xb1_per_log10_ab_q05": S["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["q05"],
        "branch_a_xb1_per_log10_ab_med": S["branch_a_admix_at_xb1_per_object"]["summary"]["log10_ab"]["median"],
        "branch_b_lnB_per_over_univ": BF["B_branchB_per_over_universal_common_data"]["lnB"],
        "branch_a_lnB_per_over_univ": BF["B_branchA_per_over_universal_common_data"]["lnB"],
        "branch_b_lnB_tuned_over_generic_c2": BF["B_branchB_tuned_over_generic_c2_v2_solar_only"]["lnB"],
        "branch_a_over_branch_b_lnB": BF["B_branchA_over_branchB_per_object_common_data"]["lnB"],
    }
    for k, val in mapping.items():
        check(f"v2 comparison entry matches source results: {k}", abs(v2[k] - val) < 1e-12, f"{v2[k]:+.4f}")
        v1 = C["v1"][k]
        if "lnB" in k:
            print(f"       {k}: v1 {v1:+.4f} -> v2 {v2[k]:+.4f}")
        else:
            print(f"       {k}: v1 {10**v1:.4g} -> v2 {10**v2[k]:.4g} (x{10**(v2[k]-v1):.3f})")
    check("v1 snapshot present for every v2 entry", set(C["v1"]) == set(v2))


def check_reports():
    print("\n== 11. Reports ==")
    for lang in ("EN", "HU"):
        p = os.path.join(REP, f"TAL_bayesian_multichannel_2026-12-19_v2_{lang}.pdf")
        ok = os.path.isfile(p) and open(p, "rb").read(4) == b"%PDF"
        npages = 0
        if ok and shutil.which("pdfinfo"):
            out = subprocess.run(["pdfinfo", p], capture_output=True, text=True).stdout
            for line in out.splitlines():
                if line.startswith("Pages:"):
                    npages = int(line.split()[1])
            ok = npages >= 4
        check(f"report PDF present: reports/{os.path.basename(p)}", ok, f"pages={npages}" if npages else "")
        t = os.path.join(REP, f"TAL_bayesian_multichannel_2026-12-19_v2_{lang}.tex")
        check(f"report source present: reports/{os.path.basename(t)}", os.path.isfile(t))


def run_script(args):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    r = subprocess.run([sys.executable] + args, cwd=HERE, env=env)
    return r.returncode == 0


def full_rerun():
    print("\n== FULL RERUN (shipped results kept as *.shipped) ==")
    for f in RESULTS_FILES:
        src = os.path.join(RES, f)
        shutil.copy2(src, src + ".shipped")
    from shao2013_msp_likelihood import build_and_save_table
    build_and_save_table(os.path.join(RES, "shao2013_likelihood_table.json"))
    ok = run_script(["run_bayesian_mcmc_v2.py"])
    check("full rerun: MCMC finished", ok)
    ok = run_script(["independent_quadrature_and_evidences_v2.py"])
    check("full rerun: quadrature and evidences finished", ok)
    ok = run_script(["make_figures_v2.py"])
    check("full rerun: figures regenerated", ok)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--verify-only", action="store_true", help="fast verification of the shipped package (default)")
    g.add_argument("--full", action="store_true", help="re-run all computations, then verify")
    ap.add_argument("--recompute-evidence", action="store_true", help="re-integrate all 9 Sobol evidences (slow)")
    ap.add_argument("--skip-manifest", action="store_true", help="skip SHA256SUMS.txt check")
    a = ap.parse_args()
    t0 = time.time()
    print(f"Package root: {ROOT}")
    if a.full:
        full_rerun()
    check_files()
    if not a.skip_manifest and not a.full:
        check_manifest()
    check_paths_and_syntax()
    check_inputs()
    check_shao_table()
    m = check_model()
    check_mcmc()
    check_quadrature(m)
    check_evidences(m, recompute=a.recompute_evidence or a.full)
    check_comparison()
    check_reports()
    n_fail = sum(1 for _, ok, _ in CHECKS if not ok)
    print(f"\n== SUMMARY: {len(CHECKS) - n_fail}/{len(CHECKS)} checks passed, {n_fail} failed, {time.time() - t0:.1f} s ==")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
