#!/usr/bin/env python3
"""corrected.py - v3 corrected sensitivities and Route 1 indicator rows.
new benchmark: aether-only sigma from the c14 -> 0 constrained-flow limit, sigma' from the well-conditioned FEM extrapolation (bench_pf.json);
coupled sigma, sigma' at N = 3200 (bench_pf.json); scalar boost-response d sigma' (scalar_boost.json) added to the coupled sigma'.
old benchmark: v2 coupled values (sigma_prime_results.json, converged; Table 2 of v2) + d sigma'.
Route 1 alpha2-hat (Gupta A.14 orbital form) recomputed with the corrected sigma'; alpha1-hat shift from d sigma' (pulsar-WD systems).
Usage: python3 corrected.py [--check]  -> corrected.json, corrected_table.csv
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import csv, json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, "gaps_2026-12-14")); sys.path.insert(0, HERE)
import sigma_prime as SPm, gaps_scan, scalar_boost as SB, sp_core as S

def build():
    PF = {(q["eos"], q["M"]): q for q in json.load(open(os.path.join(HERE, "bench_pf.json")))["rows"]}
    SBj = {(q["eos"], q["M"], q["bench"]): q for q in json.load(open(os.path.join(HERE, "scalar_boost.json")))["rows"]}
    R = {(q["eos"], q["M_sun"]): q for q in json.load(open(os.path.join(TOP, "sigma_prime_results.json")))["rows"]}
    BN = dict(c1=5e-6, c2=4e-6, c14=5e-10); BO = SPm.BENCH; c14o = BO["c1"] + BO["c4"]
    rows = []
    for e in SPm.EOS:
        for m in (1.2, 1.4, 1.6, 2.0):
            p = PF[(e, m)]; d_new = SBj[(e, m, "new")]["dsigma_prime"]; d_old = SBj[(e, m, "old")]["dsigma_prime"]; o = R[(e, m)]
            r = dict(eos=e, M=m, C=p["C"])
            r["new_sigma_ae"] = p["sigma_ae"]; r["new_sigma_prime_ae"] = p["sigma_prime_ae"]; r["new_v2_sigma_ae"] = p["v2_sigma_ae"]; r["new_v2_sigma_prime_ae"] = p["v2_sigma_prime_ae"]
            r["new_sigma_cpl"] = p["sigma_cpl_N3200"]; r["new_sigma_prime_cpl_v2def"] = p["sigma_prime_cpl_N3200"]; r["new_dsigma_prime_scalar"] = d_new
            r["new_sigma_prime_cpl"] = p["sigma_prime_cpl_N3200"] + d_new
            a2 = lambda s, sp: gaps_scan.a2hat(s, sp, m, BN["c14"], BN["c2"], BN["c1"])
            r["new_a2hat_ae"] = a2(r["new_sigma_ae"], r["new_sigma_prime_ae"]); r["new_a2hat_cpl_noscalar"] = a2(r["new_sigma_cpl"], r["new_sigma_prime_cpl_v2def"])
            r["new_a2hat_cpl"] = a2(r["new_sigma_cpl"], r["new_sigma_prime_cpl"]); r["new_v2_a2hat_ae"] = p["v2_a2hat_ae"]; r["new_v2_a2hat_cpl"] = p["v2_a2hat_cpl"]
            r["old_sigma_cpl"] = o["sigma_cpl"]; r["old_sigma_prime_cpl_v2"] = o["sigma_prime_cpl"]; r["old_dsigma_prime_scalar"] = d_old
            r["old_sigma_prime_cpl"] = o["sigma_prime_cpl"] + d_old
            b2 = lambda s, sp: gaps_scan.a2hat(s, sp, m, c14o, BO["c2"], BO["c1"])
            r["old_a2hat_cpl_v2"] = b2(o["sigma_cpl"], o["sigma_prime_cpl"]); r["old_a2hat_cpl"] = b2(o["sigma_cpl"], r["old_sigma_prime_cpl"])
            r["scalar_ratio_dQ4_over_Q2T_uniformW"] = SBj[(e, m, "new")]["uniform_ratio_dQ4_over_Q2T"]
            rows.append(r)
    # weak-field limit of the scalar response: uniform W, light stars -> dQ4/Q2_T -> 1/2 (sigma'_T = -3 sigma_T)
    L = SPm.sym()["L"]; wf = []
    for m in (0.3, 0.5, 0.8):
        try:
            st = S.StarEOS(SPm.make_eos("SLy"), m, SPm.ALPHA_Y, name="SLy")
            u = SB.dQ4(st, __import__("numpy").array([math.log(st.r_start), math.log(1e7 * st.R)]), __import__("numpy").ones(2), __import__("numpy").ones(2), 1600, 1e5)
            wf.append(dict(M=m, C=st.C, ratio=u["dQ4"] / u["Q2T"]))
        except Exception as ex:
            wf.append(dict(M=m, error=str(ex)))
    # alpha1-hat shift: d a1h = -2 Gs (mc/m)^2 dA1 / Dl, dA1 = -d sigma'/(1 + sigma)  (Gupta A.14 structure, sigma_prime.a1hat_strong)
    a1 = []
    for nm, mp, mc in (("J1738+0333", 1.46, 0.181), ("J1909-3744", 1.492, 0.209)):
        mt = mp + mc; Dl = (mc - mp) / mt
        for e in SPm.EOS:
            st = S.StarEOS(SPm.make_eos(e), mp, SPm.ALPHA_Y, name=e); d = SB.run(st, L, "old")["dsigma_prime"]
            s = R[(e, mp)]["sigma_cpl"]; Gs = 1 / (1 + s); da = -2 * Gs * (mc / mt) ** 2 * (-d / (1 + s)) / Dl
            a1.append(dict(system=nm, eos=e, dsigma_prime=d, d_alpha1hat=da))
    return dict(rows=rows, weak_field_scalar=wf, alpha1hat_shift=a1)

if __name__ == "__main__":
    out = build()
    if "--check" in sys.argv:
        ref = json.load(open(os.path.join(HERE, "corrected.json")))
        ok = all(abs(a["new_a2hat_cpl"] / b["new_a2hat_cpl"] - 1) < 1e-9 for a, b in zip(out["rows"], ref["rows"]))
        print("corrected check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(out, open(os.path.join(HERE, "corrected.json"), "w"), indent=1, default=float)
    keys = list(out["rows"][0].keys())
    with open(os.path.join(HERE, "corrected_table.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); [w.writerow(r) for r in out["rows"]]
    rr = out["rows"]
    f = lambda k: (min(r[k] for r in rr), max(r[k] for r in rr))
    for k in ("new_sigma_ae", "new_sigma_prime_ae", "new_a2hat_ae", "new_dsigma_prime_scalar", "new_a2hat_cpl_noscalar", "new_a2hat_cpl", "old_dsigma_prime_scalar", "old_a2hat_cpl_v2", "old_a2hat_cpl", "scalar_ratio_dQ4_over_Q2T_uniformW"):
        print(k, "%.4e %.4e" % f(k))
    print("rel change sigma_ae vs v2", "%.3f %.3f" % (min(r["new_sigma_ae"] / r["new_v2_sigma_ae"] - 1 for r in rr), max(r["new_sigma_ae"] / r["new_v2_sigma_ae"] - 1 for r in rr)))
    print("rel change sigma'_ae vs v2", "%.3f %.3f" % (min(r["new_sigma_prime_ae"] / r["new_v2_sigma_prime_ae"] - 1 for r in rr), max(r["new_sigma_prime_ae"] / r["new_v2_sigma_prime_ae"] - 1 for r in rr)))
    print("weak", out["weak_field_scalar"]); print("a1 shift max", max(abs(x["d_alpha1hat"]) for x in out["alpha1hat_shift"]))
