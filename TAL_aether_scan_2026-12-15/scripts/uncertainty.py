#!/usr/bin/env python3
"""uncertainty.py - one uncertainty table for the verdict, assembled from stored results only (no new physics):
v3 r2full.json and r2checks.json (DOI 10.5281/zenodo.25229897, read-only), this package's scan, grid comparison, minimax and
pulsar Monte Carlo, and the read-only outputs of the independent validation helper (/workspace/tal_route2_validation_2026-12-15)
when present.  Output results/uncertainty_budget.json and uncertainty_budget.csv.  Usage: python3 uncertainty.py [--check]
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import csv, glob, json, os, sys
from pathlib import Path
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
V3 = "/workspace/tal_ns_sigma_prime_2026-12-14_v3/route2_full"; VAL = "/workspace/tal_route2_validation_2026-12-15/results"
def build():
    rows = json.load(open(os.path.join(V3, "r2full.json")))["rows"]; chk = json.load(open(os.path.join(V3, "r2checks.json")))
    new = [r["self"]["total"] for r in rows if r["bench"] == "new"]; old = [r["self"]["total"] for r in rows if r["bench"] == "old"]
    mean_new = sum(new) / len(new)
    ib = max(abs(r["Ibar_YY13_rel"]) for r in rows)
    G = {(q["eos"], q["M"], round(q["c2"], 13)): q for q in map(json.loads, open(os.path.join(RES, "scan_v3grid_check.jsonl")))}
    F = {(q["eos"], q["M"], round(q["c2"], 13)): q for q in list(map(json.loads, open(os.path.join(RES, "scan_fine_c2.jsonl")))) + list(map(json.loads, open(os.path.join(RES, "scan_zero_refine.jsonl"))))}
    grid = []
    for k, g in G.items():
        f = [v for kk, v in F.items() if kk[0] == k[0] and kk[1] == k[1] and abs(kk[2] - k[2]) / k[2] < 1e-6]
        if f: grid.append(dict(c2=k[2], v3_grid=g["total"], fast_grid=f[0]["total"], rel=abs(f[0]["total"] / g["total"] - 1), abs=abs(f[0]["total"] - g["total"])))
    mm = json.load(open(os.path.join(RES, "minimax.json"))); P = json.load(open(os.path.join(RES, "pulsar_mc.json")))
    val = None
    fn = os.path.join(VAL, "ind_route2_SLy_1.40_new.json")
    src = Path(__file__).resolve().parent.parent / "inputs" / "ind_route2_SLy_1.40_new.json"
    if not src.is_file(): src = fn
    if os.path.exists(src):
        d = json.load(open(src)); ref = [r for r in rows if r["eos"] == "SLy" and r["M"] == 1.4 and r["bench"] == "new"][0]["self"]["total"]
        val = dict(file=fn, independent=d["rows"]["coupled/self"]["total"], v3=ref, rel=d["rows"]["coupled/self"]["total"] / ref - 1, grid=d.get("grid"), status="in progress by another helper; read-only")
    GMs = 1.32712440018e20; cc = 2.99792458e8; om2 = []
    for r in rows:
        Rm = GMs * r["M"] / (r["C"] * cc ** 2); OK = (GMs * r["M"] / Rm ** 3) ** 0.5
        om2.append(tuple((2 * 3.141592653589793 / P / OK) ** 2 for P in (1.5578e-3, 4.0748e-3)))
    omk = (min(o[0] for o in om2), max(o[0] for o in om2), min(o[1] for o in om2), max(o[1] for o in om2))
    V = json.load(open(os.path.join(RES, "validity.json")))
    def rj(c1, c2max=1e-4): return sorted(abs(o["rel_J1744"]) for o in V["o4"] if abs(o["c1"] / c1 - 1) < 1e-9 and o["c2"] < c2max)
    lvl = sorted({o["c1"] for o in V["o4"] if o["c2"] < 1e-4})
    o4txt = "; ".join("c1 = %g: %s" % (c, ("%.2f" % rj(c)[0]) if len(rj(c)) == 1 else "%.2f-%.2f" % (rj(c)[0], rj(c)[-1])) for c in lvl)
    o4txt += "".join("; c2 = %g: %.2f" % (o["c2"], abs(o["rel_J1744"])) for o in sorted(V["o4"], key=lambda o: o["c2"]) if o["c2"] >= 1e-4)
    vr = "c1 <= %g" % V["c1_valid"] + ("" if V["large_c2_valid"] else " and c2 < 1e-4")
    OV = json.load(open(os.path.join(RES, "omega4_verdicts.json")))
    gv = OV["cases"].get("grid_valid_computed", []); bn = OV["cases"].get("benchmark_new", [])
    b_n_grid = len(gv); b_fail_grid = sum(1 for x in gv if not x["B1937+21"]["valid"]); b_fail_bench = sum(1 for x in bn if not x["B1937+21"]["valid"])
    NL = [json.loads(l) for l in open(os.path.join(RES, "b4_null_test3.jsonl"))]; XC = [json.loads(l) for l in open(os.path.join(RES, "o4_aeonly_xcheck3.jsonl"))]
    IND = {x["tag"]: x for x in json.load(open(Path(__file__).resolve().parent.parent / "inputs" / "summary_mine.json"))}
    fin = {}
    for x in NL:
        kk = (x["var"], x["eos"])
        if kk not in fin or x["refine"] > fin[kk]["refine"]: fin[kk] = x
    q = [abs(x["B4"]) / x["cpl"][1] for kk, x in fin.items() if kk[0] not in ("zero", "ref_c14_2e-9")]
    xf = {}
    for x in XC:
        if x["tag"] not in xf or x["refine"] > xf[x["tag"]]["refine"]: xf[x["tag"]] = x
    rel = {t: x["k4_B"] / IND[t]["k4_B_km2"] - 1 for t, x in xf.items()}
    xtxt = ("null test c13 = c14 = 0 (SLy, H4, APR4 1.4): zero couplings give B4 = 0 exactly; |B4|/c2 <= %.3f km^5 (before the fix 130-268); " % max(q)
            + "k4_B = B4/B2 vs independent code: " + "; ".join("%s %+.1f %%" % (t, 100 * v) for t, v in sorted(rel.items())))
    T = [
     dict(item="EOS and mass spread (6 EOS x 1.2-2.0 Msun), proposed benchmark", value="%.3e .. %.3e (+-%.0f %% about the mean)" % (min(new), max(new), 100 * (max(new) - min(new)) / 2 / mean_new), effect_on_verdict="none: smallest value 485 x the bound", source="v3 r2full.json"),
     dict(item="EOS and mass spread, old benchmark", value="%.3e .. %.3e" % (min(old), max(old)), effect_on_verdict="none: 1055-1971 x", source="v3 r2full.json"),
     dict(item="EOS and mass spread on the tuned zero surface (c1 = 3.6e-6)", value="roots c14* = %.4e .. %.4e; best single coupling leaves max |alpha2-hat| = %.2e" % (mm["root_spread"][0], mm["root_spread"][1], mm["all_24"]["max_abs_alpha2hat"]), effect_on_verdict="dominant: 155 x the bound for an unknown star, 46-66 x with the mass known", source="minimax.json"),
     dict(item="numerical error, v3 grid (step halving, finer grids, outer radius)", value="max rel. %.2e (about 2.7e-9 absolute at SLy 1.4)" % chk["V4"]["max_rel_dev"], effect_on_verdict="none at the benchmarks; comparable to the bound itself near a zero crossing", source="v3 r2checks.json V4"),
     dict(item="numerical error, scan grid vs v3 grid", value="; ".join("c2 %.3e: rel %.1e, abs %.1e" % (g["c2"], g["rel"], g["abs"]) for g in grid) + "; benchmark 2.8e-3 rel", effect_on_verdict="scan accuracy about 0.3 % (several percent next to a divergence); candidate points re-evaluated", source="scan_v3grid_check.jsonl"),
     dict(item="numerical resolution of the v3 machinery when c1 or c2 >> c14 (scan settings)", value="|scan - ind_route2| up to %.1e x max(c1, c2) (median %.1e) where max(c1, c2) >= 1e-4; %.1e absolute floor below; scan point H4 1.4, c1 = 1e-2: -1.12e-8 at scan settings, -8.776e-7 at npan 512/384, W1 3200, n 2400 (ind_route2 -8.777e-7)" % (V["resolution"]["kappa_max_affected"], V["resolution"]["kappa_median_affected"], V["resolution"]["floor_unaffected_max_abs"]), effect_on_verdict="%d of 472 points (%d stable) affected; the former smallest stable value was a resolution artefact; corrected on the subsample and in the valid range" % (V["n_resolution_affected"], V["n_resolution_affected_stable"]), source="a_resolution.jsonl, resolution_point.json, convergence_hr.jsonl, validity.json"),
     dict(item="O(Omega^4) coefficient from the o4 code (scripts/o4_route3.py; derived from the validation folder's o4_route2.py, uses the ind_route2 field solvers for the O(Omega^2) fields)", value="|k4|(Omega/c)^2 for J1744-1134 at representative points: " + o4txt, effect_on_verdict="slow-rotation expansion usable only for " + vr + "; B1937+21: expansion fails at %s of %s computed valid grid points and at %s of 24 proposed-benchmark stars; no B1937+21 or combined-limit verdict where it fails (omega4_verdicts.json)" % (b_fail_grid, b_n_grid, b_fail_bench), source="o4_crosscheck3.jsonl, o4_grid3.jsonl, validity.json, omega4_verdicts.json"),
     dict(item="O(Omega^4) null test and independent check (aether only, TAL off)", value=xtxt, effect_on_verdict="null residual negligible; agreement with the independent code within its stated uncertainty except where listed", source="b4_null_test3.jsonl, o4_aeonly_xcheck3.jsonl"),
     dict(item="independent implementation (other helper, unfinished)", value=("SLy 1.4 proposed: %.4e vs v3 %.4e (rel %+.1f %%), grid %s" % (val["independent"], val["v3"], 100 * val["rel"], val["grid"])) if val else "not available", effect_on_verdict="same sign and size at one star; a 3-7 % shift moves a zero-surface root by about 1e-8 in c14, larger than the 1.6e-9 window", source="validation helper results (read-only)"),
     dict(item="dropped orders (metric responses at (1,1), (2,0); fluid response to the aether)", value="relative O(x, c_i): <= 4e-6 at the benchmarks, <= 1e-2 at c1 = 1e-2 (estimate, not computed)", effect_on_verdict="none at the benchmarks; superseded as the limiting factor by the resolution and O(Omega^4) rows (valid range " + vr + ")", source="r2main.py docstring; estimate"),
     dict(item="Hartle-Thorne background on the GR + scalar star instead of a coupled rotating aether star", value="relative O(x, c_i) (estimate, not computed)", effect_on_verdict="none at the benchmarks", source="estimate"),
     dict(item="O(Omega^4) rotational corrections (computed with scripts/o4_route3.py)", value="(Omega/Omega_K)^2 with Omega_K = (GM/R^3)^(1/2) over the 24 v3 stars: B1937+21 (P = 1.5578 ms) %.3f .. %.3f; J1744-1134 (P = 4.0748 ms) %.4f .. %.4f" % omk, effect_on_verdict="added to the O(Omega^2) value in the same convention in omega4_verdicts.py; where |k4|(Omega/c)^2 > 0.3 no verdict", source="v3 r2full.json (M, C); estimate of the size only"),
     dict(item="I-Q / moment of inertia accuracy (I-bar vs Yagi-Yunes 2013 fit)", value="max |rel| = %.2e" % ib, effect_on_verdict="enters alpha2-hat through 1/I: <= 1 %", source="v3 r2full.json"),
     dict(item="bound: reproduction of the Shao et al. Monte Carlo", value="B1937+21 %.2e (pub. 2.5e-8), J1744-1134 %.2e (1.5e-8), combined %.2e (1.6e-9)" % (P["B1937+21"]["limit95"], P["J1744-1134"]["limit95"], P["combined_same_value"]), effect_on_verdict="reproduced within 4-11 %", source="pulsar_mc.json"),
     dict(item="bound: radial velocity assumption", value="<= 15 % (bound pulsars), <= 40 % for |v_r| >= 1000 km/s", effect_on_verdict="none", source="Shao et al. 2013 Sec. 4"),
     dict(item="bound: same alpha2-hat for both pulsars (combination)", value="ratio 0.7-1.4 gives %.2e .. %.2e" % (min(r["limit95_on_J"] for r in P["combined_ratio_scan"]), max(r["limit95_on_J"] for r in P["combined_ratio_scan"])), effect_on_verdict="none (TAL ratio within 0.74-1.35 at the benchmark)", source="pulsar_mc.json"),
     dict(item="bound: aether frame = CMB frame", value="frame velocity x0.5: combined %.1e; x0 (SSB frame): %.1e" % ([r for r in P["frame_scan"] if r["frame_scale"] == 0.5][0]["combined"], [r for r in P["frame_scan"] if r["frame_scale"] == 0.0][0]["combined"]), effect_on_verdict="even with the aether at rest in the SSB frame the combined limit (%.1e) is %.1f x below the smallest benchmark value" % ([r for r in P["frame_scan"] if r["frame_scale"] == 0.0][0]["combined"], min(new) / [r for r in P["frame_scan"] if r["frame_scale"] == 0.0][0]["combined"]), source="pulsar_mc.json frame_scan"),
    ]
    return dict(table=T, grid_compare=grid, validation=val)
if __name__ == "__main__":
    o = build(); fn = os.path.join(RES, "uncertainty_budget.json")
    if "--check" in sys.argv:
        ok = json.dumps(o, sort_keys=True, default=float) == json.dumps(json.load(open(fn)), sort_keys=True, default=float); print("uncertainty check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(o, open(fn, "w"), indent=1, default=float)
    with open(os.path.join(RES, "uncertainty_budget.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["item", "value", "effect_on_verdict", "source"]); w.writeheader(); [w.writerow(r) for r in o["table"]]
    for r in o["table"]: print("-", r["item"], "|", r["value"], "|", r["effect_on_verdict"])
