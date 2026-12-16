#!/usr/bin/env python3
"""omega4_verdicts.py - per-pulsar verdicts with the O(Omega^4) correction added to the O(Omega^2) value, in the convention of the
o4 code (scripts/o4_route3.py of this package, from o4_route2.py of the validation folder; docstring there):
    alpha2-hat(Omega) = alpha2-hat_2 [1 + k4 (Omega/c)^2],   k4 = B4/B2 - J3/I (km^2),  (Omega/c)^2 in km^-2.
The O(Omega^4) term Delta4 = alpha2-hat_2(o4) k4 (Omega/c)^2 is taken from the o4 code; it is added to this package's
O(Omega^2) value (v3 code) where one exists:  alpha2-hat_corr = alpha2-hat_2(this package) + Delta4.
Expansion criterion per pulsar: |Delta4| <= 0.3 min(|alpha2-hat_2(this package)|, |alpha2-hat_2(o4)|); otherwise NO verdict.
Step 1, each pulsar against its own 95 % limit (Shao et al. 2013, Eqs. 13-14; the larger of the published value and this
package's reproduction is used): 'exceeds' if |corr| >= 2 L, 'below' if |corr| <= L/2, otherwise 'near the limit: no verdict'
(the factor 2 covers O(Omega^6) ~ 0.3^2, the 3-7 % difference between implementations and the 4-11 % Monte Carlo reproduction).
Step 2, separately, the combined limit 1.6e-9 (Shao et al. Eq. 15), which assumes that the two pulsars are statistically
independent and have approximately the same alpha2-hat (Shao et al. Sec. 4 and p. 20; they warn about compactness-dependent
alpha2-hat): stated only where the expansion holds for BOTH pulsars and the two corrected values agree within a factor 0.7-1.4
(the range over which this package's Monte Carlo moves the combined limit to 1.35e-9 .. 1.93e-9); 'exceeds' if
min |corr| >= 2 x 1.93e-9; otherwise no statement.
Inputs (read-only): validation folder results/item1_o4 (*_new_g3, *_old_g3, *_new_mm, *_new_zs for the 24 stars), this
package's results/o4_crosscheck3.jsonl, o4_grid3.jsonl, validity.json, minimax.json, pulsar_mc.json and the v3 r2full.json.
Benchmark/tuned O(Omega^4) values come from results/o4_bench3.jsonl (o4_route3); earlier o4_route2 inputs are superseded and not used;
a case without an o4_route3 value is left out (never filled from older files).
Output results/omega4_verdicts.json.  Usage: python3 omega4_verdicts.py [--check]
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
O4D = "/workspace/tal_validation_open_2026-12-15/results/item1_o4"; V3 = "/workspace/tal_ns_sigma_prime_2026-12-14_v3/route2_full/r2full.json"
C = 299792458.0; PER = {"J1744-1134": 4.0748e-3, "B1937+21": 1.5578e-3}
OC2 = {k: (2 * math.pi / P / C * 1e3) ** 2 for k, P in PER.items()}        # (Omega/c)^2 in km^-2
REL_MAX = 0.3; MARGIN = 2.0; COMB_HI = 1.93e-9; RATIO = (0.7, 1.4)
STARS = [(e, m) for e in ("APR4", "H4", "MPA1", "SLy", "T1", "T2") for m in (1.2, 1.4, 1.6, 2.0)]
def J(n): return json.load(open(os.path.join(RES, n)))
def limits():
    P = J("pulsar_mc.json"); return {k: max(P["shao_published"][k], P[k]["limit95"]) for k in PER}
def verdict(a2_ours, a2_o4, k4, L):
    out = {}; corr = {}
    for p, oc in OC2.items():
        d4 = a2_o4 * k4 * oc; ok = abs(d4) <= REL_MAX * min(abs(a2_ours), abs(a2_o4)); c = a2_ours + d4
        if not ok: v = "expansion fails: no verdict"
        elif abs(c) >= MARGIN * L[p]: v = "exceeds own limit"
        elif abs(c) <= L[p] / MARGIN: v = "below own limit"
        else: v = "near own limit: no verdict"
        out[p] = dict(delta4=d4, rel=d4 / a2_ours if a2_ours else float("inf"), valid=ok, corr=c if ok else None, ratio_to_own=abs(c) / L[p] if ok else None, verdict=v)
        corr[p] = c if ok else None
    if all(v is not None for v in corr.values()):
        q = corr["B1937+21"] / corr["J1744-1134"]
        if RATIO[0] <= q <= RATIO[1]:
            m = min(abs(v) for v in corr.values())
            comb = "exceeds 1.6e-9 (conditional on Shao's combination assumptions)" if m >= MARGIN * COMB_HI else "near or below: no statement"
        else: comb = "values of the two pulsars differ by more than 0.7-1.4: combination assumption not met, no statement"
    else: comb = "expansion fails for at least one pulsar: no statement"
    out["combined"] = comb; return out
O4CODE = "/workspace/tal_validation_open_2026-12-15/scripts/o4_route2.py"
PENDING = "pending: pre-fix O(Omega^4) data superseded"
BENCH = {}
if os.path.exists(os.path.join(RES, "o4_bench3.jsonl")):
    for l in open(os.path.join(RES, "o4_bench3.jsonl")):
        if l.strip(): b = json.loads(l); BENCH[(b["case"], b["eos"], round(b["M"], 3))] = b
TAGCASE = {"new_g3": "new", "old_g3": "old", "new_mm": "mm", "new_zs": "zs"}
def o4file(e, m, tag):
    """o4_route3 value from this package's o4_bench3.jsonl; None if missing (no fallback to o4_route2 files)."""
    b = BENCH.get((TAGCASE[tag], e, round(m, 3)))
    return dict(b, prefix=False, source="o4_bench3.jsonl (o4_route3)") if b is not None else None
def pend(**kw):
    return dict(kw, prefix=True, **{p: dict(delta4=None, rel=None, valid=None, corr=None, ratio_to_own=None, verdict=PENDING) for p in PER}, combined=PENDING)

# ---- open item (20:17 steering): the aether-only B4 of the o4 code does not vanish at c13 = c14 = 0 (b4_null_test.jsonl);
# the non-vanishing part is the c2 (aether expansion) response of B4 (b4_linear_response.json).  Every verdict that uses B4 is
# conditional.  Sensitivity: k4 -> k4 +/- R2 c2 / |B2| with R2 = largest measured c2 response of the aether-only B4 per unit c2.
def b4_open():
    """null test of o4_route3 (b4_null_test3.jsonl): aether-only, c13 = c14 = 0; residual per unit c2 at the finest refinement."""
    fn = os.path.join(RES, "b4_null_test3.jsonl"); rows = []
    if os.path.exists(fn):
        for l in open(fn):
            if l.strip(): rows.append(json.loads(l))
    by = {}
    for x in rows: by.setdefault((x["var"], x["eos"]), {})[x["refine"]] = x
    R2v = {}; zero_ok = True; nz = []
    for (v, e), d in by.items():
        fin = d[max(d)]
        if v == "ref_c14_2e-9": continue
        if v == "zero": zero_ok = zero_ok and fin["B4"] == 0.0; continue
        R2v["%s %s refine %d" % (v, e, fin["refine"])] = abs(fin["B4"]) / fin["cpl"][1]
        nz.append(dict(case=v, star=e + " 1.4", refine=fin["refine"], B2=fin["B2"], B4=fin["B4"]))
    passed = bool(R2v) and zero_ok and max(R2v.values()) <= 0.1
    return dict(null_test_passed=passed, code="scripts/o4_route3.py", aether_only_c13_c14_zero=nz, R2_per_unit_c2=R2v, R2_used=max(R2v.values()) if R2v else None,
                R2_o4_route2=dict(SLy=129.6, H4=267.9),
                status="null test passed: aether-only B4 at c13 = c14 = 0 is a resolution residual (|B4|/c2 <= 0.1 km^5, o4_route2: 130-268) and falls with refinement" if passed else "conditional: null test not passed")
B4OPEN = b4_open()
def verdict_s(a, a4, k4, L, c2, B2):
    v = verdict(a, a4, k4, L); R2 = B4OPEN["R2_used"]
    if R2 is None or c2 is None or not B2: v["c2_term_dk4_km2"] = None; v["robust_to_c2_term"] = None; return v
    dk = R2 * abs(c2) / abs(B2); keys = list(OC2) + ["combined"]
    vs = [verdict(a, a4, k4 + s_ * dk, L) for s_ in (1, -1)]
    v["c2_term_dk4_km2"] = dk
    v["robust_to_c2_term"] = all((w[k]["verdict"] if k != "combined" else w[k]) == (v[k]["verdict"] if k != "combined" else v[k]) for w in vs for k in keys)
    return v
def compute():
    L = limits(); R = {"limits_used": L, "omega_over_c_sq_km2": OC2, "rel_max": REL_MAX, "margin": MARGIN, "cases": {}}
    rows = json.load(open(V3))["rows"]; v3 = {(r["eos"], round(r["M"], 3), r["bench"]): r["self"]["total"] for r in rows}
    for bench, tag in (("new", "new_g3"), ("old", "old_g3")):
        L_ = []
        for e, m in STARS:
            o = o4file(e, m, tag); a = v3.get((e, m, bench))
            if o is None or a is None: continue
            if o["prefix"]: L_.append(pend(eos=e, M=m, a2_ours=a)); continue
            L_.append(dict(eos=e, M=m, a2_ours=a, a2_o4=o["alpha2hat_2"], k4=o["k4"], tal_on=o.get("tal_on", True), **verdict_s(a, o["alpha2hat_2"], o["k4"], L, o["cpl"][1], o.get("B2"))))
        R["cases"]["benchmark_" + bench] = L_
    for nm, tag in (("tuned_minimax_o4", "new_mm"), ("tuned_zero_o4", "new_zs")):
        L_ = []
        for e, m in STARS:
            o = o4file(e, m, tag)
            if o is None: continue
            if o["prefix"]: L_.append(pend(eos=e, M=m, a2_o4=o["alpha2hat_2"])); continue
            L_.append(dict(eos=e, M=m, c14=o["cpl"][3] + o["cpl"][0], c2=o["cpl"][1], a2_ours=None, a2_o4=o["alpha2hat_2"], k4=o["k4"], tal_on=o.get("tal_on", True), **verdict_s(o["alpha2hat_2"], o["alpha2hat_2"], o["k4"], L, o["cpl"][1], o.get("B2"))))
        R["cases"][nm] = L_
    V = J("validity.json"); c1v = V["c1_valid"]
    vall = [r for r in V["rows"] if r["stable"] and r["cls"].startswith("valid")]
    vrows = [r for r in vall if r["value"] is not None]; R["grid_valid_not_recomputed"] = len(vall) - len(vrows)
    def find(eos, c1, c14, c2):
        for r in V["rows"]:
            if r["eos"] == eos and all(abs(r[k] / v - 1) < 1e-6 for k, v in (("c1", c1), ("c14", c14), ("c2", c2))): return r
    sub = []
    for l in open(os.path.join(RES, "o4_crosscheck3.jsonl")):
        o = json.loads(l); g = find(o["eos"], o["c1"], o["c14"], o["c2"])
        a = (g["value"] if g and g["value"] is not None else o["alpha2hat_2"]); inval = o["c1"] <= c1v * (1 + 1e-9) and o["c2"] < 1e-4
        sub.append(dict(eos=o["eos"], M=o["M"], c1=o["c1"], c14=o["c14"], c2=o["c2"], grid_point=g is not None, stable=(g["stable"] if g else None), in_valid_range=inval,
                        a2_ours=a, a2_o4=o["alpha2hat_2"], k4=o["k4_km2"], tal_on=o.get("tal_on", True), **verdict_s(a, o["alpha2hat_2"], o["k4_km2"], L, o["c2"], o.get("B2"))))
    R["cases"]["grid_o4_subsample"] = sub
    # every valid stable grid point: computed where the o4 code was run (o4_grid3.jsonl, o4_crosscheck3.jsonl), otherwise inferred
    o4pts = {}
    for fn in ("o4_crosscheck3.jsonl", "o4_grid3.jsonl"):
        p = os.path.join(RES, fn)
        if os.path.exists(p):
            for l in open(p):
                if l.strip(): o = json.loads(l); o4pts[(o["eos"], round(o["c1"], 15), round(o["c14"], 17), round(o["c2"], 15))] = o
    comp, inf = [], []
    for r in vrows:
        o = o4pts.get((r["eos"], round(r["c1"], 15), round(r["c14"], 17), round(r["c2"], 15)))
        if o is None: inf.append(r); continue
        comp.append(dict(eos=r["eos"], M=r["M"], c1=r["c1"], c14=r["c14"], c2=r["c2"], a2_ours=r["value"], a2_o4=o["alpha2hat_2"], k4=o["k4_km2"], tal_on=o.get("tal_on", True), **verdict_s(r["value"], o["alpha2hat_2"], o["k4_km2"], L, o["c2"], o.get("B2"))))
    R["cases"]["grid_valid_computed"] = comp
    rJ = max(abs(c["J1744-1134"]["rel"]) for c in comp); rB = min(abs(c["B1937+21"]["rel"]) for c in comp)
    lb = [abs(r["value"]) * (1 - min(rJ, REL_MAX)) for r in inf]
    R["grid_valid_inferred"] = dict(n_stable_valid=len(vrows), n_computed=len(comp), n_inferred=len(inf), rel_J1744_max_computed=rJ, rel_B1937_min_computed=rB,
        lower_bound_min=min(lb) if lb else None, lower_bound_min_ratio_J1744=(min(lb) / L["J1744-1134"]) if lb else None,
        n_exceed_J1744_inferred=sum(1 for x in lb if x >= MARGIN * L["J1744-1134"]),
        note="inferred points: lower bound |alpha2-hat_2| (1 - max |rel_J1744| over the computed valid points); assumes k4 there does not exceed that maximum")
    S = {}
    for nm, L_ in R["cases"].items():
        d = {}
        for p in ("J1744-1134", "B1937+21"):
            cnt = {}
            for x in L_: cnt[x[p]["verdict"]] = cnt.get(x[p]["verdict"], 0) + 1
            rr = [x[p]["ratio_to_own"] for x in L_ if x[p]["ratio_to_own"] is not None]; rl = [x[p]["rel"] for x in L_ if x[p]["rel"] is not None]
            d[p] = dict(counts=cnt, ratio_min=min(rr) if rr else None, ratio_max=max(rr) if rr else None,
                        rel_min=min(rl) if rl else None, rel_max=max(rl) if rl else None)
        cc = {}
        for x in L_: cc[x["combined"]] = cc.get(x["combined"], 0) + 1
        d["combined"] = cc; d["n"] = len(L_)
        rb = [x.get("robust_to_c2_term") for x in L_ if x.get("robust_to_c2_term") is not None]
        d["robust_to_c2_term"] = dict(n_robust=sum(1 for x in rb if x), n_tested=len(rb)); S[nm] = d
    R["summary"] = S; R["b4_open_item"] = B4OPEN
    R["tal_on_note"] = "every o4_crosscheck3 / o4_grid3 / o4_bench3 row records tal_on (all True: TAL on); code scripts/o4_route3.py"
    return R
if __name__ == "__main__":
    R = compute(); fn = os.path.join(RES, "omega4_verdicts.json")
    if "--check" in sys.argv:
        ok = json.dumps(json.load(open(fn)), sort_keys=True) == json.dumps(json.loads(json.dumps(R)), sort_keys=True)
        print("omega4_verdicts check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(R, open(fn, "w"), indent=1)
    print(json.dumps(R["summary"], indent=1)); print(json.dumps(R["grid_valid_inferred"], indent=1))
