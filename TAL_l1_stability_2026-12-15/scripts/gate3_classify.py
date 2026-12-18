"""Gate 3 classification from the stored results (no hand-set values).

Order fixed by the author: first the no-aether control of the metric + fluid sector (regular-centre metric variables, SBP staggered
fluid; results/noaether_control.json from work/control.py), checking together
  (a) the largest real eigenvalues of the no-aether pencil (centre-localised modes) vanish / converge to 0 with N,
  (b) the constraint violation of the unused Einstein rows (E_H2, E_K, E_h0) in the long runs is small and decreases with N,
  (c) centre regularity: fitted exponents near r0 of H0 ~ r, H1 ~ r^2, W, Vh ~ r^0 and H2 ~ r^3 (l = 1, gauge K = h0 = h1 = 0:
      the forced regular branch of the Frobenius analysis and the H2 of the GR translation; the earlier expectation H2 ~ r^l = r
      holds for Regge-Wheeler-type gauges, not here).  H2 is graded: "irregular branch removed" (fit exponent >= H2_MIN) and
      "regular exponent reached" (Aitken limit of the fit exponents over N within TOL_H2 of 3 and the local slope at r = 1e-2 R within TOL_H2 of 3).
Only if the control passes are the aether-on rates interpreted.  Classes:
  A  control passes, a constraint-preserving converging evolution shows NO growth with the aether on
  B  growth is seen but cannot be separated from the spurious (centre) modes, or the control does not pass: gate 3 open
  C  control passes and the aether-on growth converges to s_coupled: a time-domain instability may be stated
Output: results/gate3_class.json.  --check recomputes and compares with the stored file."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
OUT = os.path.join(RES, "gate3_class.json")
EXPECT = {"H0": 1.0, "H1": 2.0, "H2": 3.0, "W": 0.0, "Vh": 0.0}
# H2: the Frobenius analysis (results/gate3_frobenius.json) gives the irregular homogeneous branch r^-2 and a forced regular branch
# r^q, q = 3 from the source powers (c_W ~ r, W - Vh = O(r^2); c_W1 ~ r^2, W' = O(r)); regular means exponent >= H2_MIN (the r^-2 branch is excluded)
H2_MIN = 0.8; TOL_H2 = 0.3
TOL_EXP = 0.2; CV_MAX = 1e-3; EIG_DROP = 0.25; REL_RATE = 1e-2

def classify():
    C = json.load(open(os.path.join(RES, "noaether_control.json")))
    stars = sorted({k.split("/")[0] for k in C}); per = {}
    for st in stars:
        rows = sorted((v for k, v in C.items() if k.startswith(st + "/")), key=lambda v: v["N"])
        Ns = [v["N"] for v in rows]; eig = [max(z[0] for z in v["top_real_eigs"]) for v in rows]; src = "noaether_control.json top_real_eigs (shift-invert lists, k = 10)"
        tp = os.path.join(RES, "gate3_topeigs.json")
        if os.path.exists(tp):     # reproducible union extraction (fixed ARPACK start vector, k = 12 and 24): largest real part
            T_ = json.load(open(tp)); kk = ["%s/N=%d/attempt6_cm/core=0.001" % (st, N) for N in Ns]
            if all(x in T_ for x in kk):
                eig_stored = eig; eig = [T_[x]["max_real_part"] for x in kk]; src = "gate3_topeigs.json (union of shift-invert searches, fixed start vector, k = 12 and 24)"
        a = len(rows) >= 3 and all(x > y for x, y in zip(eig, eig[1:])) and eig[-1] < EIG_DROP * eig[0]
        cv = {e: [v["runs"][0]["cv_median"][e] for v in rows] for e in rows[0]["runs"][0]["cv_median"]}
        b = all(max(c) < CV_MAX and c[-1] < c[0] for c in cv.values())
        ex = [{f: r["centre_exponents"][f] for f in EXPECT} for v in rows for r in v["runs"]]
        dev = max(abs((e[f] if e[f] is not None else 99) - EXPECT[f]) for e in ex for f in EXPECT if f != "H2")
        h2 = [e["H2"] if e["H2"] is not None else -99 for e in ex]
        removed = min(h2) >= H2_MIN
        h2N = [float(sum(r["centre_exponents"]["H2"] for r in v["runs"]) / len(v["runs"])) for v in rows]
        lim = None
        if len(h2N) >= 3:
            d1, d2 = h2N[-2] - h2N[-3], h2N[-1] - h2N[-2]
            lim = h2N[-1] + d2 * (d2 / d1) / (1 - d2 / d1) if d1 != 0 and 0 < d2 / d1 < 1 else h2N[-1]
        loc = [r["H2_local_slope"]["0.01"] for v in rows for r in v["runs"] if "H2_local_slope" in r]
        reached = lim is not None and abs(lim - 3.0) < TOL_H2 and bool(loc) and all(abs(x - 3.0) < TOL_H2 for x in loc)
        c = dev < TOL_EXP and removed and reached
        c_status = "passed" if c else ("irregular branch removed, regular exponent not yet reached" if dev < TOL_EXP and removed else "not passed")
        rate = [[r["lnF_rate_late_half"] for r in v["runs"]] for v in rows]
        per[st] = dict(N=Ns, top_real_eig=eig, top_real_eig_source=src, a_eigs_to_zero=a, cv_median_dt5=cv, b_constraints=b, centre_exponents=ex,
                       max_exponent_deviation=dev, H2_exponents=h2, H2_fit_exponent_mean_by_N=h2N, H2_fit_exponent_aitken_limit=lim,
                       H2_local_slope_at_r_1e_2R=loc, H2_irregular_branch_removed=removed, H2_regular_exponent_reached=reached, c_regular=c, c_status=c_status, lnF_rate_no_aether=rate, control_pass=a and b and c)
    control = bool(per) and all(p["control_pass"] for p in per.values())
    cm = os.path.join(RES, "coupled_mol.json"); growth_seen = False; conv = None
    if os.path.exists(cm):
        M = json.load(open(cm)); Cc = {k: v for k, v in M.items() if k.startswith("coupled/")}
        growth_seen = any(r_["lnq"]["rate"] > 0 for v in Cc.values() for r_ in v["runs"])
        if control: conv = all(abs(r_["lnq"]["rel_to_s_coupled"]) < REL_RATE and r_["cv_median_last_quarter"] < CV_MAX for v in Cc.values() for r_ in v["runs"])
    if not control: cls = "B"
    elif conv: cls = "C"
    elif not growth_seen: cls = "A"
    else: cls = "B"
    return dict(cls=cls, control_pass=control, per_star=per, aether_on_growth_seen=growth_seen, aether_on_rates_interpreted=bool(control),
                aether_on_converges_to_s_coupled=conv,
                criteria=dict(a="largest real no-aether eigenvalue decreasing in N and at the finest N below %g of the coarsest" % EIG_DROP,
                              b="median constraint violation of E_H2, E_K, E_h0 (dt = 5) below %g at all N and decreasing" % CV_MAX,
                              c="centre exponents within %g of H0:1, H1:2, W:0, Vh:0; H2: fit exponent >= %g (irregular Frobenius branch r^-2 removed) and regular exponent 3 reached (Aitken limit over N and local slope at 1e-2 R within %g)" % (TOL_EXP, H2_MIN, TOL_H2),
                              C="control passes and every aether-on rate within %g of s_coupled with constraint violation below %g" % (REL_RATE, CV_MAX)))

if __name__ == "__main__":
    D = classify()
    if "--check" in sys.argv:
        ok = os.path.exists(OUT) and json.load(open(OUT)) == json.loads(json.dumps(D))
        print("gate3_classify check", "PASS" if ok else "FAIL", "class", D["cls"]); sys.exit(0 if ok else 1)
    json.dump(D, open(OUT, "w"), indent=1); print("gate3 class", D["cls"], "control_pass", D["control_pass"])
