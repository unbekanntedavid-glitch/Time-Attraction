# v3_docs.py - version 3 additions to the report: numbers (read from the route2_full, gaps and rescue result files), the v3 section
# (EN and HU), replacements of superseded v2 statements, and the v3 status of the test-list rows.  Imported by build_docs.py.
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
import json, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
R2 = os.path.join(HERE, "route2_full"); RS = os.path.join(HERE, "rescue_2026-12-14", "results")
BOUND = 1.6e-9; BORB = 1.8e-4
def J(*p):
    return json.load(open(os.path.join(*p), encoding="utf-8"))

def data():
    D = dict(full=J(R2, "r2full.json")["rows"], first=J(R2, "r2first.json")["rows"], chk=J(R2, "r2checks.json"), cor=J(R2, "corrected.json"),
             pf=J(R2, "bench_pf.json"), sb=J(R2, "scalar_boost.json")["rows"], gr=J(R2, "growth.json")["rows"], nov=J(R2, "novelty_route2.json"),
             sc=J(HERE, "logs", "stab_conv.json"), rsum=J(RS, "summary.json"), gal=J(RS, "galileon.json")["rows"], adm=J(RS, "admix.json")["rows"],
             rnov=J(RS, "novelty_search.json"))
    F = {(q["eos"], q["M"], q["bench"]): q for q in D["first"]}
    for q in D["full"]:
        f = F.get((q["eos"], q["M"], q["bench"]))
        q["first_total"] = (f["tal_total"] + q["aether_only_total"]) if f else None
        q["first_tal"] = f
    if os.environ.get("V3_PARTIAL"):                 # development only: build with the cases finished so far
        D["full"] = [q for q in D["full"] if q["first_total"] is not None]
    return D

def rng(v):
    return min(v), max(v)

def crossings(rows, key):
    """zero crossings in mass of a Route 2 sum (linear interpolation between grid masses): list of (eos, bench, M0, half-width of |.| < bound)."""
    out = []
    for e in sorted({q["eos"] for q in rows}):
        for b in ("new", "old"):
            rr = sorted([q for q in rows if q["eos"] == e and q["bench"] == b], key=lambda q: q["M"])
            for p, q in zip(rr[:-1], rr[1:]):
                v0, v1 = key(p), key(q)
                if v0 * v1 < 0:
                    sl = (v1 - v0) / (q["M"] - p["M"]); out.append((e, b, p["M"] - v0 / sl, BOUND / abs(sl)))
    return out

def route2_verdict(D):
    """The coupled (self-consistent) sum decides: x / c_i is of order one at both benchmarks, and the coupled-profile terms exceed
    the first-order sum.  The first-order sum and its zero crossings in mass are reported beside it."""
    rows = D["full"]
    sf = [abs(q["self"]["total"]) / BOUND for q in rows]
    ff = [abs(q["first_total"]) / BOUND for q in rows]
    if (len(rows) != 48 or len(D["first"]) != 48) and not os.environ.get("V3_PARTIAL"):
        raise SystemExit("Route 2 results: cases missing, %d / %d of 48 present" % (len(rows), len(D["first"])))
    for fr in ("self", "static", "zamo"):
        if crossings(rows, lambda q: q[fr]["total"]):
            raise SystemExit("coupled Route 2 sum (%s) changes sign in mass: the verdict text must be revised" % fr)
    return ("fail" if min(sf) > 1 else ("pass" if max(sf) < 1 else "mixed")), sf, ff

def update_tests(T, D):
    """v3 status of the test-list rows (returns a new list; the v2 file is not changed)."""
    C = {q["eos"] + str(q["M"]): q for q in D["cor"]["rows"]}; rows = D["full"]
    verdict, sf, ff = route2_verdict(D)
    new_cpl = [q["new_a2hat_cpl"] for q in D["cor"]["rows"]]; old_cpl = [q["old_a2hat_cpl"] for q in D["cor"]["rows"]]; ae_new = [q["new_a2hat_ae"] for q in D["cor"]["rows"]]
    shift = max(abs(q["d_alpha1hat"]) for q in D["cor"]["alpha1hat_shift"])
    out = []
    g = lambda x: "%.2e" % x
    for r in T:
        r = dict(r); k = r["key"]
        if k == "a2hat":
            r["value"] = "%.6e" % C["SLy1.4"]["old_a2hat_cpl"]; r["status"] = "indicator"
            r["note_en"] = "v3: model-internal tension indicator (A6), not an observational exclusion; with the scalar boost response %s..%s (6 EOS x 4 masses), %.0f-%.0fx the spin bound; the spin test is Route 2" % (g(min(old_cpl)), g(max(old_cpl)), min(abs(x) for x in old_cpl) / BOUND, max(abs(x) for x in old_cpl) / BOUND)
            r["note_hu"] = "v3: modellen belüli feszültségjelző (A6), nem megfigyelési kizárás; a skalár boost-válasszal %s..%s (6 EOS x 4 tömeg), a spinkorlát %.0f-%.0f-szorosa; a spinpróba a 2. út" % (g(min(old_cpl)), g(max(old_cpl)), min(abs(x) for x in old_cpl) / BOUND, max(abs(x) for x in old_cpl) / BOUND)
        elif k == "a2hat_route1_cpl_new":
            r["value"] = "%.6e" % max(new_cpl, key=abs); r["status"] = "indicator"
            r["note_en"] = "v3: with the scalar boost response %s..%s (6 EOS x 4 masses; v2 without it 1.1e-06..1.8e-06); %.0f-%.0fx the bound; indicator only (A6)" % (g(min(new_cpl)), g(max(new_cpl)), min(abs(x) for x in new_cpl) / BOUND, max(abs(x) for x in new_cpl) / BOUND)
            r["note_hu"] = "v3: a skalár boost-válasszal %s..%s (6 EOS x 4 tömeg; v2 nélküle 1.1e-06..1.8e-06); a korlát %.0f-%.0f-szorosa; csak jelző (A6)" % (g(min(new_cpl)), g(max(new_cpl)), min(abs(x) for x in new_cpl) / BOUND, max(abs(x) for x in new_cpl) / BOUND)
        elif k == "a2hat_spin_aether_new":
            r["value"] = "%.6e" % min(ae_new); r["status"] = "indicator"
            r["note_en"] = "v3: sigma, sigma' from the c14 -> 0 constrained-flow limit and the extrapolated FEM (v2 FEM was unconverged); %s..%s, 6 EOS x 4 masses; below the bound (margin %.2f); indicator only (A6)" % (g(min(ae_new)), g(max(ae_new)), BOUND / max(abs(x) for x in ae_new))
            r["note_hu"] = "v3: sigma, sigma' a c14 -> 0 kényszerített áramlás határából és az extrapolált FEM-ből (a v2 FEM nem volt konvergált); %s..%s, 6 EOS x 4 tömeg; a korlát alatt (tartalék %.2f); csak jelző (A6)" % (g(min(ae_new)), g(max(ae_new)), BOUND / max(abs(x) for x in ae_new))
        elif k == "a2hat_orbital":
            allv = old_cpl + new_cpl
            r["value"] = "%.6e" % max(allv, key=abs); r["status"] = "pass"
            r["note_en"] = "Shao & Wex 2012 (arXiv:1209.4503): |alpha2-hat| < 1.8e-4 (95 %%); v3 values with the scalar boost response, both benchmarks, largest ratio %.4f" % (max(abs(x) for x in allv) / BORB)
            r["note_hu"] = "Shao és Wex 2012 (arXiv:1209.4503): |alpha2-kalap| < 1,8e-4 (95 %%); v3 értékek a skalár boost-válasszal, mindkét benchmark, legnagyobb arány %.4f" % (max(abs(x) for x in allv) / BORB)
        elif k == "a2hat_spin_route2_TAL":
            nr = [q for q in rows if q["bench"] == "new"]; v = [q["self"]["total"] for q in nr]; fv = [q["first_total"] for q in nr]
            r["test_en"] = "alpha2-hat spin precession, Route 2 total (a)+(b)+(c), TAL + aether, proposed aether benchmark"
            r["test_hu"] = "alpha2-kalap spinprecesszió, 2. út összeg (a)+(b)+(c), TAL + éter, javasolt éter-benchmark"
            r["value"] = "%.6e" % min(v, key=abs); r["status"] = verdict
            X = crossings(rows, lambda q: q["first_total"]); xw = max([w for _, _, _, w in X] or [0.0])
            r["note_en"] = "v3 computed: self-consistent aether rotation (decisive, x/c_i of order one) %s..%s, %.0f-%.0fx the bound, no sign change in mass; first order in x %s..%s, changes sign between 1.6 and 2.0 Msun for %d EOS (window +-%.3f Msun); 6 EOS x 4 masses" % (g(min(v)), g(max(v)), min(abs(x) for x in v) / BOUND, max(abs(x) for x in v) / BOUND, g(min(fv)), g(max(fv)), len({e for e, _, _, _ in X}), xw)
            r["note_hu"] = "v3 kiszámolva: önkonzisztens éterforgás (döntő, x/c_i egyrendű) %s..%s, a korlát %.0f-%.0f-szorosa, tömegben nem vált előjelet; x-ben elsőrend %s..%s, 1,6 és 2,0 naptömeg között előjelet vált %d EOS-ra (ablak +-%.3f naptömeg); 6 EOS x 4 tömeg" % (g(min(v)), g(max(v)), min(abs(x) for x in v) / BOUND, max(abs(x) for x in v) / BOUND, g(min(fv)), g(max(fv)), len({e for e, _, _, _ in X}), xw)
            out.append(r)
            orr = [q for q in rows if q["bench"] == "old"]; v = [q["self"]["total"] for q in orr]; fv = [q["first_total"] for q in orr]
            r2 = dict(r); r2["key"] = "a2hat_spin_route2_total_old"
            r2["test_en"] = "alpha2-hat spin precession, Route 2 total (a)+(b)+(c), TAL + aether, old benchmark"
            r2["test_hu"] = "alpha2-kalap spinprecesszió, 2. út összeg (a)+(b)+(c), TAL + éter, régi benchmark"
            r2["value"] = "%.6e" % min(v, key=abs)
            r2["note_en"] = "v3 computed: self-consistent %s..%s, %.0f-%.0fx the bound; first order in x %s..%s; 6 EOS x 4 masses" % (g(min(v)), g(max(v)), min(abs(x) for x in v) / BOUND, max(abs(x) for x in v) / BOUND, g(min(fv)), g(max(fv)))
            r2["note_hu"] = "v3 kiszámolva: önkonzisztens %s..%s, a korlát %.0f-%.0f-szorosa; x-ben elsőrend %s..%s; 6 EOS x 4 tömeg" % (g(min(v)), g(max(v)), min(abs(x) for x in v) / BOUND, max(abs(x) for x in v) / BOUND, g(min(fv)), g(max(fv)))
            out.append(r2)
            for b, lab_en, lab_hu in (("new", "proposed aether benchmark", "javasolt éter-benchmark"), ("old", "old benchmark", "régi benchmark")):
                v = [q["aether_only_total"] for q in rows if q["bench"] == b]; st = "pass" if max(abs(x) for x in v) < BOUND else "fail"
                r3 = dict(r); r3["key"] = "a2hat_spin_route2_ae_" + b
                r3["test_en"] = "alpha2-hat spin precession, Route 2 aether only, full Einstein-aether (this work), " + lab_en
                r3["test_hu"] = "alpha2-kalap spinprecesszió, 2. út csak éter, egész Einstein-éter (ez a munka), " + lab_hu
                r3["value"] = "%.6e" % max(v, key=abs); r3["status"] = st
                r3["note_en"] = "%s..%s, 6 EOS x 4 masses, ratio to the bound up to %.3g; c1 sector included (Foutch's F is khronometric)" % (g(min(v)), g(max(v)), max(abs(x) for x in v) / BOUND)
                r3["note_hu"] = "%s..%s, 6 EOS x 4 tömeg, a korláthoz mért arány legfeljebb %.3g; a c1-szektorral (Foutch F-je khronometrikus)" % (g(min(v)), g(max(v)), max(abs(x) for x in v) / BOUND)
                out.append(r3)
            continue
        elif k == "a2hat_region":
            r["note_en"] = r["note_en"].replace("have a negative dipole mode", "have a static l = 1 negative mode with outer Dirichlet condition (conditional)")
            r["note_hu"] = r["note_hu"].replace("negatív dipólmódusuk van", "sztatikus l = 1 negatív módusuk van külső Dirichlet-feltétellel (feltételes)")
            r["note_en"] += "; v3: Route 1 is an indicator only"; r["note_hu"] += "; v3: az 1. út csak jelző"
        elif k == "dipole_stability":
            r["note_en"] = "static l = 1 second-order energy, outer Dirichlet condition (conditional); " + r["note_en"]
            r["note_hu"] = "sztatikus l = 1 másodrendű energia, külső Dirichlet-feltétel (feltételes); " + r["note_hu"]
        elif k == "radiative_mixed":
            r["note_en"] = "under these EFT cutoff and UV assumptions (A10-A12) the estimated contribution is below the MICROSCOPE bound; NDA estimate, not a renormalized loop amplitude; cutoff 4.87e+15 GeV, margin 76x"
            r["note_hu"] = "ezen EFT-levágási és UV-feltevések mellett (A10-A12) a becsült járulék a MICROSCOPE-korlát alatt van; NDA-becslés, nem renormált hurokamplitúdó; levágás 4.87e+15 GeV, tartalék 76-szoros"
        elif k in ("a1hat", "a1hat_j1909"):
            r["note_en"] += "; v3: the scalar boost response shifts alpha1-hat by at most %s" % g(shift)
            r["note_hu"] += "; v3: a skalár boost-válasz alpha1-kalapot legfeljebb %s-mal tolja el" % g(shift)
        elif k == "a2hat_spin":
            r["note_en"] += "; v3: the aether-only Route 2 computed here for full Einstein-aether at this benchmark: see a2hat_spin_route2_ae_old"
            r["note_hu"] += "; v3: az itt egész Einstein-éterre számolt csak-éter 2. út ezen a benchmarkon: lásd a2hat_spin_route2_ae_old"
        out.append(r)
    return out


def vars3(D, S, F, hu):
    v = {}; rows = D["full"]; cor = D["cor"]["rows"]; nl = r"\\"
    verdict, sf, ff = route2_verdict(D)
    pick = lambda e, m, b: [q for q in rows if q["eos"] == e and q["M"] == m and q["bench"] == b][0]
    for b, P in (("new", "N"), ("old", "O")):
        rr = [q for q in rows if q["bench"] == b]
        for fr, L in (("self", "S"), ("static", "T"), ("zamo", "Z")):
            lo, hi = rng([q[fr]["total"] for q in rr]); v["V3%s%sLO" % (P, L)] = S(lo); v["V3%s%sHI" % (P, L)] = S(hi)
            fa = [abs(q[fr]["total"]) / BOUND for q in rr]; v["V3%s%sFLO" % (P, L)] = "%.0f" % min(fa); v["V3%s%sFHI" % (P, L)] = "%.0f" % max(fa)
        for t in ("a", "b", "c", "b_tal", "b_ae", "c_profile", "c_aether", "c_phi11"):
            lo, hi = rng([q["self"][t] for q in rr]); key = t.upper().replace("_", "")
            v["V3%s%sLO" % (P, key)] = S(lo); v["V3%s%sHI" % (P, key)] = S(hi)
        lo, hi = rng([q["first_total"] for q in rr]); v["V3%sFOLO" % P] = S(lo); v["V3%sFOHI" % P] = S(hi)
        fa = [abs(q["first_total"]) / BOUND for q in rr]; v["V3%sFOFLO" % P] = "%.0f" % min(fa); v["V3%sFOFHI" % P] = "%.0f" % max(fa)
        lo, hi = rng([q["aether_only_total"] for q in rr]); v["V3%sAELO" % P] = S(lo); v["V3%sAEHI" % P] = S(hi)
        fae = max(abs(q["aether_only_total"]) for q in rr) / BOUND; v["V3%sAEF" % P] = F(fae, 2) if fae < 10 else "%.0f" % fae
        s = pick("SLy", 1.4, b)
        for t in ("a", "b", "c", "total"):
            v["V3%sSLY%s" % (P, t.upper())] = S(s["self"][t])
        v["V3%sSLYFO" % P] = S(s["first_total"])
    X = crossings(rows, lambda q: q["first_total"])
    if any(b != "new" for _, b, _, _ in X):
        raise SystemExit("first-order Route 2 changes sign at the old benchmark: the verdict text must be revised")
    v["V3XN"] = str(len({e for e, _, _, _ in X})); v["V3XM0LO"], v["V3XM0HI"] = [F(m, 2) for m in rng([m for _, _, m, _ in X])] if X else ("--", "--")
    v["V3XW"] = F(max(w for _, _, _, w in X), 3) if X else "--"
    v["V3CFD"] = S(max(abs(q["self"]["total"] - q["first_total"]) for q in rows), 2)
    v["V3R2FMIN"] = "%.0f" % min(sf); v["V3R2FMAX"] = "%.0f" % max(sf); v["V3FOFMIN"] = "%.0f" % min(ff); v["V3FOFMAX"] = "%.0f" % max(ff)
    v["V3R2VERD"] = {"fail": ("bukik" if hu else "fail"), "pass": ("megfelel" if hu else "pass"), "mixed": ("vegyes" if hu else "mixed")}[verdict]
    nr = [q for q in rows if q["bench"] == "new"]
    v["V3IQMAX"] = S(max(abs(q["Ibar_YY13_rel"]) for q in nr), 2); v["V3KSPR"] = S(max(q["HT_K_spread"] for q in nr), 2)
    v["V3ARLO"], v["V3ARHI"] = [F(x, 3) for x in rng([q["a_self_R"] for q in rows])]
    v["V3ACLO"], v["V3ACHI"] = [F(x, 3) for x in rng([q["a_self_centre"] for q in rows])]
    v["V3WBLO"], v["V3WBHI"] = [F(x, 3) for x in rng([q["wbar_R"] for q in nr])]
    ch = D["chk"]; st = [x for x in ch["V1"] if x["mode"] == "static"]; zm = [x for x in ch["V1"] if x["mode"] == "zamo"]
    v["V3V1S"] = S(max(abs(x["rel"]) for x in st), 2); v["V3V1Z"] = (" and " if not hu else " és ").join(F(100 * x["rel"], 0) for x in zm)
    v["V3V2"] = S(abs(ch["V2"]["rel"]), 2); v["V3V2A"] = S(ch["V2"]["b_tal_3D"], 6); v["V3V2B"] = S(ch["V2"]["b_tal_radial"], 6)
    v["V3V3"] = S(max(abs(x["rel"]) for x in ch["V3"]), 2); v["V3V4"] = S(ch["V4"]["max_rel_dev"], 2); v["V3V4REF"] = S(ch["V4"]["reference"], 5)
    v["V3V5C"] = ", ".join(F(x["C"], 3) for x in ch["V5"]); v["V3V5"] = ", ".join(S(x["total_over_C"], 3) for x in ch["V5"])
    # scalar boost response and corrected sigma'
    for b, P in (("new", "N"), ("old", "O")):
        lo, hi = rng([q["%s_dsigma_prime_scalar" % b] for q in cor]); v["V3DS%sLO" % P] = S(lo); v["V3DS%sHI" % P] = S(hi)
    sb = D["sb"]
    v["V3PHI0"] = S(max(abs(q["phi0_check"]) for q in sb), 2)
    v["V3URLO"], v["V3URHI"] = [F(x, 2) for x in rng([q["uniform_ratio_dQ4_over_Q2T"] for q in sb])]
    v["V3PRLO"], v["V3PRHI"] = [F(x, 2) for x in rng([q["profile_ratio_dQ4_over_Q2T"] for q in sb])]
    v["V3WF"] = "; ".join("%s (C = %s)" % (F(x["ratio"], 4), F(x["C"], 3)) for x in D["cor"]["weak_field_scalar"])
    v["V3SANLO"], v["V3SANHI"] = [S(x) for x in rng([q["new_sigma_ae"] for q in cor])]
    v["V3SPANLO"], v["V3SPANHI"] = [S(x) for x in rng([q["new_sigma_prime_ae"] for q in cor])]
    v["V3SACHLO"], v["V3SACHHI"] = [F(100 * x, 0) for x in rng([q["new_sigma_ae"] / q["new_v2_sigma_ae"] - 1 for q in cor])]
    v["V3SPCHLO"], v["V3SPCHHI"] = [F(100 * x, 0) for x in rng([q["new_sigma_prime_ae"] / q["new_v2_sigma_prime_ae"] - 1 for q in cor])]
    v["V3R1AELO"], v["V3R1AEHI"] = [S(x) for x in rng([q["new_a2hat_ae"] for q in cor])]
    v["V3R1AEM"] = F(BOUND / max(abs(q["new_a2hat_ae"]) for q in cor), 2)
    v["V3R1NNSLO"], v["V3R1NNSHI"] = [S(x) for x in rng([q["new_a2hat_cpl_noscalar"] for q in cor])]
    v["V3R1NLO"], v["V3R1NHI"] = [S(x) for x in rng([q["new_a2hat_cpl"] for q in cor])]
    v["V3R1NFLO"], v["V3R1NFHI"] = ["%.0f" % x for x in rng([abs(q["new_a2hat_cpl"]) / BOUND for q in cor])]
    v["V3R1OV2LO"], v["V3R1OV2HI"] = [S(x) for x in rng([q["old_a2hat_cpl_v2"] for q in cor])]
    v["V3R1OLO"], v["V3R1OHI"] = [S(x) for x in rng([q["old_a2hat_cpl"] for q in cor])]
    v["V3R1OFLO"], v["V3R1OFHI"] = ["%.0f" % x for x in rng([abs(q["old_a2hat_cpl"]) / BOUND for q in cor])]
    v["V3ORB"] = F(max(abs(q[k]) for q in cor for k in ("old_a2hat_cpl", "new_a2hat_cpl")) / BORB, 4)
    v["V3A1SH"] = S(max(abs(q["d_alpha1hat"]) for q in D["cor"]["alpha1hat_shift"]), 2)
    pf = D["pf"]["rows"]
    v["V3PFAB"] = S(max(abs(q["sigma_ae_A_vs_B"]) for q in pf), 2); v["V3PFSP"] = S(max(abs(q["sigma_prime_extrap_spread"]) for q in pf), 2)
    v["V3PFCPL"] = S(max(abs(q["sigma_cpl_N3200"] / q["v2_sigma_cpl"] - 1) for q in pf), 2)
    sc = D["sc"]; lim = [q for q in pf if q["eos"] == "SLy" and q["M"] == 1.4][0]["sigma_pf"]
    sv = [(int(k.split("_")[0]), float(k.split("_")[1]), (x["sigma"] if isinstance(x, dict) else x[0])) for k, x in sc.items()]
    nmin, nmax = min(n for n, _, _ in sv), max(n for n, _, _ in sv)
    v["V3SCNMIN"] = str(nmin); v["V3SCNMAX"] = str(nmax)
    v["V3SCLO"] = F(100 * (min(s for n, _, s in sv if n == nmin) / lim - 1), 0); v["V3SCHI"] = F(100 * (max(s for n, _, s in sv if n == nmax) / lim - 1), 0)
    g = [q for q in D["gr"] if q["kT"] == 1.0]; g0 = [q for q in D["gr"] if q["kT"] == 0.0]
    gN = sorted(g, key=lambda q: q["N"])
    v["V3GRN"] = str(gN[-1]["n_negative"]); v["V3GRW2"] = S(gN[-1]["omega2_min_per_km2"], 3); v["V3GRG"] = S(gN[-1]["growth_rate_per_s"], 3)
    v["V3GRT"] = F(gN[-1]["e_folding_time_ms"] * 1000, 1); v["V3GRREL"] = S(abs(gN[-1]["growth_rate_per_s"] / gN[0]["growth_rate_per_s"] - 1), 1)
    v["V3GRNA"] = str(gN[0]["N"]); v["V3GRNB"] = str(gN[-1]["N"]); v["V3GR0"] = str(g0[0]["n_negative"]) if g0 else "--"
    nov = D["nov"]
    v["V3NOVAX"] = ", ".join(str(x["hits"]) for x in nov["arxiv"]); v["V3NOVIN"] = ", ".join(str(x["hits"]) for x in nov["inspire"])
    # rescue: Route 2 scaling estimates (not recomputed in the rescue models)
    lin = {(q["eos"], q["M"]): q["phi_c"] for q in D["adm"] if q["a_over_b"] == 0.0}
    tal = {(q["eos"], q["M"]): (q["self"]["total"] - q["aether_only_total"], q["aether_only_total"]) for q in nr}
    def est(rr, key):
        out = {}
        for q in rr:
            k = (q["eos"], q["M"])
            if k not in tal or k not in lin:
                continue
            s = q["phi_c"] / lin[k] * (q.get("kT", 1.0))
            out.setdefault(q[key], []).append(abs(tal[k][1] + s * tal[k][0]))
        return {a: max(b) for a, b in out.items()}
    EG = est(D["gal"], "rhoV"); EA = est(D["adm"], "a_over_b")
    v["V3RGAL"] = "; ".join(r"$\rho_V=%s$: %s" % (S(a, 1), S(b, 2)) for a, b in sorted(EG.items()))
    v["V3RADM"] = "; ".join(r"$a/b=%s$: %s" % ("%g" % a, S(b, 2)) for a, b in sorted(EA.items()) if a > 0)
    v["V3RTALMAX"] = S(max(abs(t[0]) for t in tal.values()), 2)
    rn = D["rnov"]["topics"]
    def hits(topic):
        T = rn[topic]; return ", ".join("%d" % x["hits"] for x in T["arxiv"] + T["inspire"])
    v["V3RNT1"] = hits("T1_disformal_aether_matter_coupling_fixed_by_gamma"); v["V3RNT3"] = hits("T3_vainshtein_screening_of_preferred_frame_effects")
    v["V3RNT4"] = hits("T4_saturated_coupling_screening_preferred_frame"); v["V3RNT5"] = hits("T5_chameleon_aether")
    rs = D["rsum"]
    v["V3RM1LO"], v["V3RM1HI"] = [F(x, 3) for x in rs["m1"]["d_a2_over_x"]]
    v["V3RABMIN"] = "%.0f" % rs["admix"]["a_over_b_min"]; v["V3RVMAX"] = S(rs["galileon"]["rhoV_max"], 3); v["V3RVMIN"] = F(rs["galileon"]["rhoV_min_1pc_surface"], 1)
    # tables
    t = []
    for b in ("new", "old"):
        for q in sorted([q for q in rows if q["bench"] == b], key=lambda q: (q["eos"], q["M"])):
            t.append(" & ".join([q["eos"], F(q["M"], 1), F(q["C"], 3), S(q["self"]["a"], 3), S(q["self"]["b"], 3), S(q["self"]["c"], 3), S(q["self"]["total"], 3),
                                 S(q["static"]["total"], 3), S(q["zamo"]["total"], 3), S(q["first_total"], 3), S(q["aether_only_total"], 2)]) + nl)
        if b == "new":
            t.append(r"\midrule")
    v["TAB_V3R2"] = "\n".join(t)
    t = []
    for q in sorted(nr, key=lambda q: (q["eos"], q["M"])):
        o = pick(q["eos"], q["M"], "old")
        t.append(" & ".join([q["eos"], F(q["M"], 1), F(q["C"], 3), F(q["Ibar"], 3), F(q["Qbar"], 3), S(q["Ibar_YY13_rel"], 2), S(q["HT_K_spread"], 1),
                             F(q["wbar_R"], 3), F(q["a_self_R"], 3), F(o["a_self_R"], 3)]) + nl)
    v["TAB_V3HT"] = "\n".join(t)
    t = []
    for q in sorted(cor, key=lambda q: (q["eos"], q["M"])):
        t.append(" & ".join([q["eos"], F(q["M"], 1), S(q["new_sigma_ae"], 4), S(q["new_sigma_prime_ae"], 4), S(q["new_dsigma_prime_scalar"], 3), S(q["new_a2hat_ae"], 3),
                             S(q["new_a2hat_cpl"], 3), S(q["old_dsigma_prime_scalar"], 3), S(q["old_a2hat_cpl"], 3)]) + nl)
    v["TAB_V3COR"] = "\n".join(t)
    return v

def rep(tpl, start, end, new, label):
    i = tpl.find(start)
    if i < 0 or tpl.find(start, i + 1) >= 0:
        raise SystemExit("v3 patch '%s': start marker found %d times" % (label, tpl.count(start)))
    j = tpl.find(end, i)
    if j < 0:
        raise SystemExit("v3 patch '%s': end marker not found" % label)
    return tpl[:i] + new + tpl[j + len(end):]


SEC_EN = r"""
\section{Version 3: response to the external review, the computed Route 2, and the rescue study}\label{sec:v3}
Version 3 answers an external review of version 2, computes the two Route 2 terms that version 2 left out, adds the scalar boost response to $\sigma'$, replaces the unconverged aether-only $\sigma$, $\sigma'$ at the proposed benchmark, and includes the rescue-mechanism study. Versions 1 and 2 of the same date are unchanged. Where this section contradicts an earlier section, this section holds (list in Section~\ref{sec:v3super}).

\subsection{Review points and where they are answered}\label{sec:v3rev}
\begin{description}\setlength\itemsep{2pt}
\item[R1, scalar boost response.] Computed (Section~\ref{sec:v3sc}). The boost changes the TAL source and therefore $\varphi$; this adds $\Delta\sigma'$ from @V3DSNLO@ to @V3DSNHI@ (proposed benchmark) and from @V3DSOLO@ to @V3DSOHI@ (old benchmark). The sign is negative and the size is comparable to the coupled $\sigma'$ itself. The weak-field relation $\sigma'_T=-\sigma_T$ of version 2 becomes $\sigma'_T=-3\sigma_T$ for a uniform aether.
\item[R2, \texttt{stab.py} unit test.] Root cause found (Section~\ref{sec:v3stab}). At $c_{14}/c_1=10^{-4}$ the aether-only energy is a near-cancellation, and the direct FEM converges slowly, so the stored version 2 values were not converged; they are not a conditioning failure. They are replaced by the $c_{14}\to0$ constrained-flow limit and a well-conditioned FEM extrapolation. The test now compares like with like at a tolerance of $10^{-5}$, derived from the scaled condition number, and passes.
\item[R3, Route 1 and A6.] Route 1 is now reported as a model-internal tension indicator, not an observational exclusion (Section~\ref{sec:v3r1}). Against the orbital bound $1.8\times10^{-4}$ (Shao \& Wex 2012, checked in the arXiv:1209.4503 abstract) the largest ratio is @V3ORB@. Only the computed Route 2 sum (a)+(b)+(c) is compared with $1.6\times10^{-9}$ (checked in the arXiv:1307.2552 abstract). The transfer of Foutch's khronometric result to Einstein-aether is answered by computing the aether-only Route 2 directly, with the $c_1$ sector included.
\item[R4, stability wording.] Now reads ``static $\ell=1$ negative mode with outer Dirichlet condition, conditional''. A growth-rate estimate is computed (Section~\ref{sec:v3grow}).
\item[R5, graviton-loop row.] Reworded (Section~\ref{sec:v3beta}).
\item[Row \texttt{a2hat\_spin\_route2\_TAL}.] Computed (Section~\ref{sec:v3r2}). \textbf{Verdict: @V3R2VERD@.}
\end{description}

\subsection{Route 2 computed: terms (a), (b), (c) and their sum}\label{sec:v3r2}
\textbf{Observable.} We use Foutch's definition (Section~\ref{sec:route2}), $\hat\alpha_2^{\rm spin}=4[L(\psi=0)-L(\psi=\pi/2)]/(I\Omega^2w^2)$, where $L$ is the body Lagrangian (TAL action density minus $\ell_{ae}/16\pi$ plus the on-shell scalar part) of a star rotating with angular velocity $\Omega$ and moving with velocity $w$ through the aether; $\psi$ is the angle between spin and velocity.

\textbf{Method} (\texttt{route2\_full/r2main.py}, driver \texttt{r2run.py}). $L$ is evaluated pointwise in three dimensions ($r$: Gauss panels refined towards the crust; $\theta,\phi$: Gauss and uniform nodes) with the exact nonlinear densities (sympy for the aether, explicit $\gamma_{\rm rel}$ for TAL). The $w^2\Omega^2$ coefficient comes from four-point Richardson extrapolation in $w^2$ and $\Omega^2$. By the two-parameter $2n+1$ rule, with time-reversal symmetry (the spatial aether velocity has no even powers of $w\Omega$), this coefficient needs only the fields at orders $(1,0)$, $(0,1)$, $(1,1)$ and $(0,2)$ in $(w,\Omega)$:
\begin{itemize}\setlength\itemsep{0pt}
\item $(1,0)$: the dipole aether profile $f,g$;
\item $(0,1)$: fluid rotation, frame dragging $\omega$, and the aether rotation $a=\Omega_{ae}/\Omega$;
\item $(1,1)$: the $l=1$ scalar $\varphi_{11}$;
\item $(0,2)$: the $l=2$ Hartle--Thorne metric functions $h_2,k_2,m_2$, the fluid perturbation $p_2$, and the scalar $\varphi_{02}$.
\end{itemize}
The $l=0$ parts at order $(0,2)$ are isotropic in $\psi$ and drop out. Metric and fluid responses to the aether and scalar enter at second order in the small couplings and are omitted (A20). The Hartle--Thorne $O(\Omega^2)$ equations were derived from the Einstein tensor with sympy (\texttt{ht\_sym.py}, \texttt{ht.py}).

\textbf{Terms.}
\begin{itemize}\setlength\itemsep{0pt}
\item (a) The kinematic TAL term on the $\varphi=0$ dipole profile, as in version 2, now with frame dragging.
\item (b) The change when the $l=2$ deformation is switched on, in the TAL density and in the aether density.
\item (c) Everything else at the same order: the coupled dipole profile instead of the $\varphi=0$ profile, the aether Lagrangian at $O(w^2\Omega^2)$, and the $\varphi_{11}$ term.
\end{itemize}

\textbf{Aether rotation.} The physical state is \emph{self}: $a(r)$ is solved from the coupled action, so the $2n+1$ rule applies. The variants \emph{static} (aether at rest relative to static observers) and \emph{ZAMO} (aether co-rotating with frame dragging) impose $a$ instead of solving for it. They are not stationary points, so their values depend on the parametrisation. They are reported only to show the spread. The solved rotation is $a\approx@V3ACLO@$--$@V3ACHI@$ at the centre and $@V3ARLO@$--$@V3ARHI@$ at the surface; the frame dragging there is $\bar\omega/\Omega=@V3WBLO@$--$@V3WBHI@$.

\textbf{First order in $x$ versus coupled.} At first order in the TAL coupling (Section~\ref{sec:route2}), the result is the aether-only Route 2 plus the TAL action and on-shell scalar evaluated on the $\varphi=0$ aether solution (\texttt{r2first.py}). Because $x/c_i$ is of order one at the benchmarks, the coupled (non-perturbative in $x/c_i$) sum is also given. Both are compared with the bound.

\textbf{Validation.}
\begin{itemize}\setlength\itemsep{0pt}
\item HT: the exterior constant of Hartle's solution is constant to @V3KSPR@, and $\bar I(\bar Q)$ agrees with the Yagi--Yunes (2013) fit to @V3IQMAX@, within the fit's quoted accuracy of about 1\,\% (Table~\ref{tab:v3ht}).
\item V1: with frame dragging switched off, the 3D code reproduces the version 2 radial static result to @V3V1S@. The ZAMO variant differs by $@V3V1Z@$\,\%, as expected for an imposed, non-stationary $a$.
\item V2: the $l=2$ TAL term agrees between the 3D and radial quadratures: @V3V2A@ against @V3V2B@ (@V3V2@).
\item V3: the $\varphi_{11}$ source agrees between the analytic and numerical forms to @V3V3@.
\item V4: halved Richardson steps, finer grids and a 2.5 times larger outer radius change the SLy 1.4 total ($@V3V4REF@$) by at most @V3V4@.
\item V5: weak-field limit. For SLy stars with $C=@V3V5C@$ the total divided by $C$ is @V3V5@; it tends to a finite limit as $C\to0$, as the $O(C)$ counting requires.
\item GR limit: the TAL terms vanish for $\varphi\to0$ by construction, and the aether-only part is computed separately.
\end{itemize}

\textbf{Results} (Table~\ref{tab:v3r2}, Fig.~\ref{fig:v3r2}). At the proposed aether benchmark, self-consistent aether rotation:
\begin{itemize}\setlength\itemsep{0pt}
\item (a): @V3NALO@ to @V3NAHI@;
\item (b): @V3NBLO@ to @V3NBHI@ (TAL part @V3NBTALLO@ to @V3NBTALHI@, aether part @V3NBAELO@ to @V3NBAEHI@);
\item (c): @V3NCLO@ to @V3NCHI@;
\item total: @V3NSLO@ to @V3NSHI@, which is @V3NSFLO@--@V3NSFHI@ times the bound;
\item first order in $x$: @V3NFOLO@ to @V3NFOHI@ (@V3NFOFLO@--@V3NFOFHI@ times).
\end{itemize}
At the old benchmark:
\begin{itemize}\setlength\itemsep{0pt}
\item total: @V3OSLO@ to @V3OSHI@ (@V3OSFLO@--@V3OSFHI@ times);
\item first order in $x$: @V3OFOLO@ to @V3OFOHI@ (@V3OFOFLO@--@V3OFOFHI@ times).
\end{itemize}
Example, SLy 1.4 at the proposed benchmark: (a) @V3NSLYA@, (b) @V3NSLYB@, (c) @V3NSLYC@, total @V3NSLYTOTAL@, first order @V3NSLYFO@. Terms (b) and (c) do not cancel (a); at the proposed benchmark (b) is the largest term, with the opposite sign to (a). The imposed variants give totals from @V3NTLO@ to @V3NTHI@ (static) and from @V3NZLO@ to @V3NZHI@ (ZAMO) at the proposed benchmark, all far above the bound as well.

\textbf{Aether-only Route 2 in Einstein-aether (transfer of Foutch's result).} With TAL switched off, the same machinery gives the aether-only Route 2 with the $c_1$ sector:
\begin{itemize}\setlength\itemsep{0pt}
\item proposed benchmark: @V3NAELO@ to @V3NAEHI@ (at most @V3NAEF@ times the bound): \textbf{pass};
\item old benchmark: @V3OAELO@ to @V3OAEHI@ (@V3OAEF@ times the bound): \textbf{fail}.
\end{itemize}
At the old benchmark this is of the same sign and order as Foutch's khronometric $\eta F$ ($-8.4\times10^{-7}$ to $-7.7\times10^{-7}$). The khronometric pattern therefore carries over to Einstein-aether at the level relevant for the verdicts; the difference of order tens of per cent is expected from the $c_1$ sector and the EOS.

\textbf{Verdict for \texttt{a2hat\_spin\_route2\_TAL}: @V3R2VERD@.} The coupled computation is the applicable one: $x/c_i$ is of order one at both benchmarks, and the difference between the coupled and the first-order sums (up to @V3CFD@) exceeds the first-order sum itself. In all 48 cases (6 EOS $\times$ 4 masses $\times$ 2 benchmarks) the self-consistent sum (a)+(b)+(c) is @V3R2FMIN@ to @V3R2FMAX@ times the solitary-pulsar bound $1.6\times10^{-9}$, with one sign per benchmark, so there is no mass at which it vanishes; the imposed static and ZAMO variants behave the same way. The strictly first-order sum exceeds the bound at every grid point (@V3FOFMIN@ to @V3FOFMAX@ times). At the proposed benchmark, however, it changes sign between 1.6 and 2.0 solar masses for @V3XN@ of 6 EOS (zero at @V3XM0LO@--@V3XM0HI@ solar masses), and there it would pass within about $\pm@V3XW@$ solar masses of the zero. The masses of the two solitary pulsars behind the bound are not measured. This narrow window belongs to an approximation that does not apply at the benchmark, and it is recorded as such. The pure TAL coupling at the benchmark $x$ is therefore excluded by the spin-precession test, under assumptions A16 and A19--A22 (Section~\ref{sec:ass}). The aether sector alone passes at the proposed benchmark.
{\scriptsize\setlength{\tabcolsep}{2.5pt}\begin{longtable}{llrrrrrrrrr}
\caption{Route 2 terms and sums ($\hat\alpha_2^{\rm spin}$). Upper block: proposed aether benchmark; lower block: old benchmark. (a), (b), (c), total: self-consistent aether rotation; st, Z: imposed static or ZAMO aether rotation (parametrisation-dependent); 1st: first order in $x$; ae: aether only.}\label{tab:v3r2}\\
\toprule EOS & $M$ & $C$ & (a) & (b) & (c) & total & total st & total Z & total 1st & ae only \\ \midrule\endhead
@TAB_V3R2@
\bottomrule\end{longtable}}
{\footnotesize\begin{longtable}{llrrrrrrrr}
\caption{Hartle--Thorne checks and aether rotation: $\bar I=I/M^3$, $\bar Q$, deviation from the Yagi--Yunes (2013) $\bar I$--$\bar Q$ fit, spread of Hartle's exterior constant, frame dragging $\bar\omega/\Omega$ at $R$, and the solved aether rotation $a(R)$ at both benchmarks.}\label{tab:v3ht}\\
\toprule EOS & $M$ & $C$ & $\bar I$ & $\bar Q$ & I--Q dev. & $K$ spread & $\bar\omega/\Omega$ & $a(R)$ new & $a(R)$ old \\ \midrule\endhead
@TAB_V3HT@
\bottomrule\end{longtable}}
\begin{figure}[h]\centering\includegraphics[width=0.95\linewidth]{fig10_route2_terms_EN.png}
\caption{Route 2 against compactness: $|$(a)$|$, $|$(b)$|$, $|$(c)$|$ and $|$total$|$ (self-consistent aether rotation), the first-order total (crosses), and the bound (red). Left: proposed aether benchmark; right: old benchmark.}\label{fig:v3r2}\end{figure}
\FloatBarrier

\subsection{Scalar boost response of $\sigma'$}\label{sec:v3sc}
Versions 1 and 2 evaluated the TAL energy of the boosted star with $\varphi$ fixed to the static field (assumption A4). The source $J=(\varepsilon+P)\gamma^2-P$ changes at $O(w^2)$, so $\varphi$ acquires $\varphi_2=\varphi_{2,0}+\varphi_{2,2}P_2(\cos\theta)$. By the $2n+1$ rule the quartic energy changes by
\[\Delta Q_4=-\tfrac12\int 4\pi\,{\rm vol}\,\big[S_0\,\varphi_{2,0}+\tfrac15S_2\,\varphi_{2,2}\big]\,dr,\qquad S_0=\tfrac13(\varepsilon+P)(f^2+2g^2),\quad S_2=\tfrac23(\varepsilon+P)(f^2-g^2),\]
and $\Delta\sigma'=8\Delta Q_4/M$ (\texttt{route2\_full/scalar\_boost.py}). The static $\varphi_0$ from the same solver agrees with the stored field to @V3PHI0@. Uniform aether ($f=g=1$) gives $\Delta Q_4/Q_{2,T}=1/2$ at weak field; numerically, for Tolman VII, the ratio is @V3WF@, tending to $1/2$. Hence the weak-field TAL relation becomes $\sigma'_T=-3\sigma_T$ instead of $-\sigma_T$; the symbolic relation of version 2 holds for the fixed-$\varphi$ energy only. On the real stars the ratio is @V3URLO@--@V3URHI@ with uniform $W$ and @V3PRLO@--@V3PRHI@ with the dipole profile.

$\Delta\sigma'$ is @V3DSNLO@ to @V3DSNHI@ (proposed benchmark) and @V3DSOLO@ to @V3DSOHI@ (old benchmark). It is negative and comparable in size to the coupled $\sigma'$ (Table~\ref{tab:v3cor}, Fig.~\ref{fig:v3sc}). Consequences:
\begin{itemize}\setlength\itemsep{0pt}
\item Route 1 coupled, proposed benchmark: from @V3R1NNSLO@--@V3R1NNSHI@ to @V3R1NLO@--@V3R1NHI@.
\item Route 1 coupled, old benchmark: from @V3R1OV2LO@--@V3R1OV2HI@ to @V3R1OLO@--@V3R1OHI@.
\item $\hat\alpha_1$ moves by at most @V3A1SH@; every $\hat\alpha_1$ row still passes.
\item Route 2 above is not affected, because there the scalar response is part of the $(1,1)$ and $(0,2)$ fields.
\end{itemize}
The column $\sigma'_{\rm cpl}$ of Table~\ref{tab:ns} is the version 1 definition, without this term.
{\scriptsize\setlength{\tabcolsep}{3pt}\begin{longtable}{llrrrrrrr}
\caption{Version 3 sensitivities and Route 1 indicator. Proposed benchmark: aether-only $\sigma$ and $\sigma'$ (constrained-flow limit and extrapolated FEM), scalar boost term $\Delta\sigma'$, Route 1 aether only and coupled. Old benchmark: $\Delta\sigma'$ and Route 1 coupled.}\label{tab:v3cor}\\
\toprule EOS & $M$ & $\sigma_{ae}$ new & $\sigma'_{ae}$ new & $\Delta\sigma'$ new & $\hat\alpha_2^{R1}$ ae new & $\hat\alpha_2^{R1}$ cpl new & $\Delta\sigma'$ old & $\hat\alpha_2^{R1}$ cpl old \\ \midrule\endhead
@TAB_V3COR@
\bottomrule\end{longtable}}
\begin{figure}[h]\centering\includegraphics[width=0.95\linewidth]{fig11_scalar_boost_EN.png}
\caption{Left: scalar boost-response term $\Delta\sigma'$ against compactness. Right: Route 1 indicator before (open) and after (filled) adding it, both benchmarks; red: $1.6\times10^{-9}$.}\label{fig:v3sc}\end{figure}
\FloatBarrier

\subsection{Proposed benchmark: aether-only $\sigma$, $\sigma'$ and the \texttt{stab.py} unit test}\label{sec:v3stab}
\textbf{Cause.} The review reported that the \texttt{stab.py} unit test failed by 0.346\,\% and 0.150\,\%. At $c_{14}=5\times10^{-10}$, $c_{14}/c_1=10^{-4}$, the $l=1$ energy $q_2=c_1Q_{\rm vort}+c_2Q_{\rm div}+c_{14}Q_{\rm acc}$ is dominated by two large positive terms that the flow nearly zeroes. The minimiser approaches the constrained flow $Q_{\rm vort}=Q_{\rm div}=0$, i.e.
\[r g'=f e^{\lambda/2}+g(r\nu'/2-1),\qquad 2rf'=4g e^{\lambda/2}-f(r\nu'+4),\]
which is regular at the centre with $f,g\to1$. Version 2 obtained $\sigma$ there by a direct FEM. Its square terms converge slowly in $N$ and $r_{\rm out}$: between $N=@V3SCNMIN@$ and $N=@V3SCNMAX@$ the FEM $\sigma$ lies $@V3SCLO@$\,\% to $@V3SCHI@$\,\% from the limit (Fig.~\ref{fig:v3bench}). The stored values, and with them the unit-test reference, were therefore not converged, and different machines' rounding was amplified by $c_1/c_{14}$. The scaled condition number is the same ($6.5\times10^{7}$) at $c_{14}=5\times10^{-8}$ and $5\times10^{-10}$, so conditioning is not the cause.

\textbf{Replacement} (\texttt{route2\_full/bench\_pf.py}).
\begin{itemize}\setlength\itemsep{0pt}
\item $\sigma$: the constrained-flow limit, with relative corrections of $O(c_{14}/c_1)=10^{-4}$. A second method, FEM at $c_{14}/c_1=0.1,0.03,0.01$ ($N=3200$) extrapolated to 0, agrees to @V3PFAB@.
\item $\sigma'$: the extrapolated FEM. The $O(c_{14}/c_1)$ flow correction enters $q_4$ through the $c_1$ quartic terms, so the limit flow alone is not enough; the linear and quadratic fits differ by at most @V3PFSP@.
\item Coupled values (TAL at the benchmark $x$): the version 2 values are confirmed to @V3PFCPL@.
\end{itemize}
New aether-only values: $\sigma_{ae}$ from @V3SANLO@ to @V3SANHI@ ($@V3SACHLO@$\,\% to $@V3SACHHI@$\,\% relative to version 2) and $\sigma'_{ae}$ from @V3SPANLO@ to @V3SPANHI@ ($@V3SPCHLO@$\,\% to $@V3SPCHHI@$\,\%).

\textbf{Unit test.} \texttt{stab.py -{}-unit-test} now asserts:
\begin{enumerate}\setlength\itemsep{0pt}
\item[(i)] the FEM at $c_{14}/c_1=0.01$ against stored values, with relative tolerance $10^{-5}$. This is justified by $6.5\times10^7\times2.2\times10^{-16}\times100\approx1.4\times10^{-6}$, a margin of 7.
\item[(ii)] the constrained-flow $\sigma$ against \texttt{bench\_pf.json} at $10^{-6}$.
\item[(iii)] the direct FEM at $c_{14}=5\times10^{-10}$ within 25\,\% of the limit. This is a documented bound on its known slow convergence, not a precision claim.
\end{enumerate}
All assertions pass.
\begin{figure}[h]\centering\includegraphics[width=0.95\linewidth]{fig12_bench_sigma_EN.png}
\caption{Left: direct FEM $\sigma$ (SLy 1.4, $c_{14}=5\times10^{-10}$) against grid size for several outer radii, and the constrained-flow limit. Right: FEM over limit-flow value against $c_{14}/c_1$ for $\sigma$ and $\sigma'$, the basis of the extrapolation. For $\sigma'$ the ratio tends to about 0.67, not 1, because the $O(c_{14}/c_1)$ flow correction enters $q_4$ through the $c_1$ quartic terms; $\sigma'$ is therefore taken from the extrapolated FEM.}\label{fig:v3bench}\end{figure}
\FloatBarrier

\subsection{Route 1 as an indicator}\label{sec:v3r1}
Route 1 inserts $\sigma,\sigma'$ into the orbital expression (A.14) of Gupta et al.\ with $m_2\to\infty$ and compares the result with the spin-precession bound. The two observables differ: (A.14) is a two-body orbital term, and $\sigma'$ of a non-rotating spherical star has no orientation dependence. Route 1 is therefore reported only as a model-internal tension indicator (A6). In version 3:
\begin{itemize}\setlength\itemsep{0pt}
\item proposed benchmark, coupled: @V3R1NLO@ to @V3R1NHI@ (@V3R1NFLO@--@V3R1NFHI@ times $1.6\times10^{-9}$);
\item old benchmark, coupled: @V3R1OLO@ to @V3R1OHI@ (@V3R1OFLO@--@V3R1OFHI@ times);
\item proposed benchmark, aether only: @V3R1AELO@ to @V3R1AEHI@ (margin @V3R1AEM@).
\end{itemize}
The orbital comparison it does support, with the binary-pulsar bound $|\hat\alpha_2|<1.8\times10^{-4}$ (95\,\%; Shao \& Wex 2012), passes with a largest ratio of @V3ORB@. The observational verdict on the spin-precession bound comes from Route 2 alone (Section~\ref{sec:v3r2}).

\subsection{Stability: wording and growth-rate estimate}\label{sec:v3grow}
The unresolved coupled points of Section~\ref{sec:stab} have a \emph{static $\ell=1$ negative mode with outer Dirichlet condition, conditional} on that boundary condition, on the $l=1$ sector and on linear order. To estimate the time scale, the aether kinetic term $+\frac{c_{14}}{16\pi}\sqrt{-g}\,e^{-\nu}|\dot W|^2$ gives $T=\frac{c_{14}}{12}\int{\rm vol}\,e^{-\nu}(\dot f^2+2\dot g^2)\,dr$, and $\omega^2$ follows from the generalised eigenproblem of the Hessian and this mass matrix (\texttt{route2\_full/growth.py}). For SLy 2.0 at $c_{14}=10^{-7}$, $c_2=c_{14}/3$, $c_1=5\times10^{-6}$ and the benchmark $x$ there are @V3GRN@ negative modes. The most negative has $\omega^2=@V3GRW2@$~km$^{-2}$, i.e.\ growth rate $\Gamma\approx@V3GRG@$~s$^{-1}$ (e-folding time @V3GRT@~$\mu$s), stable to @V3GRREL@ between $N=@V3GRNA@$ and $N=@V3GRNB@$. Without TAL the same point has @V3GR0@ negative modes. This is an estimate: the kinetic normalisation of the $l=1$ sector and the boundary condition at $r_{\rm out}$ are assumptions (A15).

\subsection{Graviton-loop row}\label{sec:v3beta}
Under the EFT cutoff and UV assumptions A10--A12, the estimated graviton-loop contribution is below the MICROSCOPE bound (margin 76). It is an estimate by naive dimensional analysis, not a renormalised loop amplitude. The row status \emph{pass} is meant in this sense only.

\subsection{Rescue mechanisms for $\hat\alpha_2$}\label{sec:v3rescue}
Following the decision to keep the TAL action unchanged until Route 2 is decided, eleven mechanisms were examined (\texttt{rescue\_2026-12-14/}, \texttt{rescue.py -{}-check}). The table lists the verdicts of the study, which were made against the Route 1 indicator with the version 2 $\sigma'$, and their re-evaluation with the version 3 results.
{\footnotesize\begin{longtable}{p{0.5cm}p{4.2cm}p{4.6cm}p{5.6cm}}
\caption{Rescue mechanisms: study verdict and version 3 re-evaluation.}\label{tab:v3rescue}\\
\toprule \# & Mechanism & Study verdict (Route 1 indicator) & Version 3 re-evaluation \\ \midrule\endhead
1a & frame change / field redefinition & fail (no-go identity) & unchanged; independent of $\sigma'$ \\
1b & Route 1 mapping itself (A6) & open & \textbf{changed: decided by Route 2, fail} for pure TAL \\
1c & conformal admixture, $a/b\ge@V3RABMIN@$ & pass of the indicator (conditional, not adopted) & Route 2 scaling estimate, not recomputed: @V3RADM@ \\
2a & Yukawa range & fail (factor $4\times10^{11}$ in $\lambda$) & unchanged \\
2b & thin shell & fail (joint window 2\,\% wide) & unchanged (dipole-limited) \\
2c & cubic galileon (Vainshtein) & pass of the indicator for $@V3RVMIN@\lesssim\rho_V\lesssim@V3RVMAX@$~g\,cm$^{-3}$ (conditional, not adopted) & Route 2 scaling estimate, not recomputed: @V3RGAL@ \\
3a & cancellation by aether choice & fail (factor 445) & unchanged; Route 2 fails at both benchmarks \\
3b & $c_i(1+b\varphi)$ & fail (factor 708) & unchanged \\
4a & quadratic coupling & fail (factor 57) & unchanged \\
4b & saturated coupling & fail (J1738 dipole, factor 14--23) & unchanged (dipole-limited) \\
5 & assumptions of Shao et al.\ 2013 & no rescue & unchanged \\
\bottomrule\end{longtable}}
\textbf{Re-evaluation.} With the scalar term, the worst-case coupled Route 1 value at the proposed benchmark falls from @V3R1NNSHI@ to @V3R1NHI@. A failing verdict would change only if its factor were below about 2; the smallest such factor is 14 (4b, set by the dipole bound and independent of $\sigma'$). The failing verdicts therefore stand. Mechanism 1b changes from open to fail, because Route 2 is now computed. For 1c and 2c the Route 2 values are \emph{scaling estimates}, not recomputations: the TAL-driven part of the Route 2 total (at most @V3RTALMAX@ at the proposed benchmark) is multiplied by the suppression of the central scalar field in each model (for 1c also by the TAL density factor $b/(2a+b)$), and the aether-only part is added. These estimates suggest that both mechanisms could bring Route 2 below the bound. A Route 2 computation inside each model is needed before either could be adopted, and neither is adopted. In 1c the dipole and SEP numbers of the study (J1738+0333 margin 2.0; J0337 $\Delta$ from $-5.3\times10^{-7}$ to $-6.7\times10^{-7}$ against $2.3\times10^{-6}$) were \emph{scaled} from the conformal row of the off-shell gate package by $\alpha_{0,\rm eff}^2/x\approx1/2$, not recomputed.

\textbf{Candidate new results} (worded ``to our knowledge''; queries in \texttt{rescue\_2026-12-14/\allowbreak results/\allowbreak novelty\_search.json}). Version 1 of the study's search script used the INSPIRE code ``a'', which INSPIRE reads as \emph{author}. The INSPIRE queries were rerun with abstract fields; the superseded counts are kept separately and not used.
\begin{enumerate}\setlength\itemsep{1pt}
\item \emph{No-go identity.} For matter on $e^{-2a\varphi}[g+(1-e^{-2b\varphi})u\otimes u]$, the velocity-dependent energy of a body is $\mathrm{d}E_w=-[b/(2a+b)](1-\gamma)\,mUw^2$. A measured $1-\gamma$ therefore fixes the preferred-frame matter coupling; at strong field $\mathrm{d}\hat\alpha_2/x=@V3RM1LO@$--$@V3RM1HI@$ for the 24 stars. Hit counts (arXiv, then INSPIRE): @V3RNT1@. Closest prior art: the preferred-frame parameters of TeVeS, whose matter metric is disformal along a vector (Sagi, MG12 proceedings, INSPIRE 1126405). To our knowledge the identity for this class has not been published.
\item \emph{TAL Vainshtein window.} A cubic galileon term with $@V3RVMIN@\lesssim\rho_V\lesssim@V3RVMAX@$~g\,cm$^{-3}$ suppresses the Route 1 indicator below $1.6\times10^{-9}$ for all 24 stars, while the Sun stays linear to 1\,\% and pulsar charges are unchanged. Hit counts: @V3RNT3@. Precedent for Vainshtein-type screening in TeVeS-type models: Babichev, Deffayet \& Esposito-Far\`ese (2011), arXiv:1106.2538. To our knowledge the window for a disformally coupled aether scalar has not been published. It is conditional and not adopted (Route 2 not recomputed inside the model).
\item \emph{The J1738+0333 dipole bound excludes NS-only screening} (saturated coupling: dipole power 30--48 times that of pure TAL; thin shell: a joint window 2\,\% wide). Hit counts: @V3RNT4@ (preferred-frame screening), @V3RNT5@ (aether chameleon/symmetron). To our knowledge this has not been published.
\end{enumerate}
\begin{figure}[h]\centering\includegraphics[width=0.85\linewidth]{fig13_rescue_verdicts_EN.png}
\caption{Rescue mechanisms at their best allowed setting, Route 1 indicator with the version 2 $\sigma'$ (state of the study; copied from \texttt{rescue\_2026-12-14/figures}). Asterisk: excluded by the J1738+0333 dipole bound.}\label{fig:v3rescue}\end{figure}
\begin{figure}[h]\centering\includegraphics[width=0.85\linewidth]{fig14_rescue_scans_EN.png}
\caption{Parameter scans of four mechanisms (Route 1 indicator, version 2 $\sigma'$): conformal admixture, cubic galileon, saturated coupling, thin shell.}\label{fig:v3rescue2}\end{figure}
\FloatBarrier
\textbf{Not adopted.} The galileon and conformal admixtures are conditional options; following the decision above, the TAL action is not extended.

\subsection{Novelty of the Route 2 extension}\label{sec:v3nov}
Queries run on 14 December 2026 (\texttt{route2\_full/novelty\_route2.py}, \texttt{novelty\_route2.json}).
\begin{itemize}\setlength\itemsep{0pt}
\item arXiv API, abstract fields: hits @V3NOVAX@. The only hit is arXiv:1212.1334 (Ho\v{r}ava black holes).
\item INSPIRE, abstract and full-text fields: hits @V3NOVIN@. Relevant hits are the review ``Precision tests of theories of gravity using pulsars'' and arXiv:2306.11930 (I-Love-Q relations in Einstein-aether theory), which is prior art for slowly rotating Einstein-aether neutron stars but does not treat spin precession or a matter coupling to a disformal aether metric.
\item ADS: HTTP 401 (API token required), not searched.
\end{itemize}
To our knowledge, this is the first computation of the strong-field spin-precession $\hat\alpha_2$ for neutron stars in Einstein-aether theory with the $c_1$ sector and with a disformally coupled scalar. ADS and unpublished work remain unchecked.

\subsection{Statements of earlier versions that are superseded}\label{sec:v3super}
\begin{itemize}\setlength\itemsep{0pt}
\item ``Route 2 TAL row open'': replaced by the computed verdict (Section~\ref{sec:v3r2}).
\item ``Route 1 fails'' as an exclusion: Route 1 is an indicator (Section~\ref{sec:v3r1}).
\item ``genuine linear instability'': replaced by the conditional wording and the growth estimate (Section~\ref{sec:v3grow}).
\item aether-only $\sigma,\sigma'$ at the proposed benchmark in Table~\ref{tab:bench}: replaced by Table~\ref{tab:v3cor}.
\item $\sigma'_{\rm cpl}$ without the scalar boost response, and the weak-field relation $\sigma'_T=-\sigma_T$: corrected in Section~\ref{sec:v3sc}.
\item the plain ``pass'' of the graviton-loop row: qualified (Section~\ref{sec:v3beta}).
\end{itemize}
"""


SEC_HU = r"""
\section{3. változat: válasz a külső bírálatra, a kiszámolt 2. út és a mentési vizsgálat}\label{sec:v3}
A 3. változat válaszol a 2. változat külső bírálatára, kiszámolja a 2. út két tagját, amelyet a 2. változat kihagyott, hozzáadja $\sigma'$-hez a skalár boost-választ, lecseréli a javasolt benchmark nem konvergált csak-éter $\sigma$, $\sigma'$ értékeit, és tartalmazza a mentési mechanizmusok vizsgálatát. Az azonos dátumú 1. és 2. változat változatlan. Ahol ez a szakasz egy korábbinak ellentmond, ez a szakasz érvényes (lista: \ref{sec:v3super}.~alszakasz).

\subsection{A bírálat pontjai és a válaszok helye}\label{sec:v3rev}
\begin{description}\setlength\itemsep{2pt}
\item[R1, skalár boost-válasz.] Kiszámolva (\ref{sec:v3sc}.~alszakasz). A boost megváltoztatja a TAL-forrást és így $\varphi$-t; ez $\Delta\sigma'$-t ad, @V3DSNLO@ és @V3DSNHI@ között (javasolt benchmark), illetve @V3DSOLO@ és @V3DSOHI@ között (régi benchmark). Az előjel negatív, a nagyság a csatolt $\sigma'$-éval összemérhető. A 2. változat $\sigma'_T=-\sigma_T$ gyenge téri összefüggése egyenletes éterre $\sigma'_T=-3\sigma_T$ lesz.
\item[R2, a \texttt{stab.py} egységteszt.] A kiváltó ok megvan (\ref{sec:v3stab}.~alszakasz). $c_{14}/c_1=10^{-4}$ mellett a csak-éter energia majdnem kioltás, és a közvetlen FEM lassan konvergál, ezért a tárolt 2. változatbeli értékek nem voltak konvergáltak; ez nem kondicionálási hiba. Helyettük a $c_{14}\to0$ kényszerített áramlás határát és egy jól kondicionált FEM-extrapolációt használjuk. A teszt most azonos mennyiségeket hasonlít össze, $10^{-5}$ tűréssel, amelyet a skálázott kondíciószám indokol, és átmegy.
\item[R3, az 1. út és A6.] Az 1. utat mostantól modellen belüli feszültségjelzőként közöljük, nem megfigyelési kizárásként (\ref{sec:v3r1}.~alszakasz). Az $1{,}8\times10^{-4}$ pályakorláthoz (Shao és Wex 2012, az arXiv:1209.4503 kivonatában ellenőrizve) a legnagyobb arány @V3ORB@. Az $1{,}6\times10^{-9}$ korláttal (az arXiv:1307.2552 kivonatában ellenőrizve) csak a kiszámolt 2. úti (a)+(b)+(c) összeget vetjük össze. Foutch khronometrikus eredményének átvitelét Einstein-éterre úgy válaszoljuk meg, hogy a csak-éter 2. utat közvetlenül kiszámoljuk, a $c_1$-szektorral együtt.
\item[R4, stabilitás megfogalmazása.] Most így szól: „sztatikus $\ell=1$ negatív módus külső Dirichlet-feltétellel, feltételes”. Növekedési ráta becslése kiszámolva (\ref{sec:v3grow}.~alszakasz).
\item[R5, gravitonhurok-sor.] Átfogalmazva (\ref{sec:v3beta}.~alszakasz).
\item[Az \texttt{a2hat\_spin\_route2\_TAL} sor.] Kiszámolva (\ref{sec:v3r2}.~alszakasz). \textbf{Ítélet: @V3R2VERD@.}
\end{description}

\subsection{A kiszámolt 2. út: az (a), (b), (c) tag és összegük}\label{sec:v3r2}
\textbf{Megfigyelhető.} Foutch definícióját használjuk (\ref{sec:route2}.~szakasz): $\hat\alpha_2^{\rm spin}=4[L(\psi=0)-L(\psi=\pi/2)]/(I\Omega^2w^2)$, ahol $L$ a test Lagrange-függvénye (TAL hatássűrűség mínusz $\ell_{ae}/16\pi$, plusz az on-shell skalár rész) egy $\Omega$ szögsebességgel forgó és $w$ sebességgel az éterben mozgó csillagra; $\psi$ a spin és a sebesség szöge.

\textbf{Módszer} (\texttt{route2\_full/r2main.py}, vezérlő: \texttt{r2run.py}). $L$-et háromdimenzióban, pontonként értékeljük ki ($r$: a kéreg felé sűrített Gauss-panelek; $\theta,\phi$: Gauss- és egyenletes csomópontok), a pontos nemlineáris sűrűségekkel (az éterre sympy, a TAL-ra explicit $\gamma_{\rm rel}$). A $w^2\Omega^2$ együttható négypontos Richardson-extrapolációból jön $w^2$-ben és $\Omega^2$-ben. A kétparaméteres $2n+1$ szabály szerint, időtükrözési szimmetriával (a térszerű étersebességnek nincs $w\Omega$-ban páros rendű része), ehhez csak a $(w,\Omega)$ szerinti $(1,0)$, $(0,1)$, $(1,1)$ és $(0,2)$ rendű mezők kellenek:
\begin{itemize}\setlength\itemsep{0pt}
\item $(1,0)$: az $f,g$ dipól-éterprofil;
\item $(0,1)$: a folyadék forgása, az $\omega$ keretelhúzás és az $a=\Omega_{ae}/\Omega$ éterforgás;
\item $(1,1)$: az $l=1$ skalár, $\varphi_{11}$;
\item $(0,2)$: az $l=2$ Hartle--Thorne-metrikafüggvények ($h_2,k_2,m_2$), a $p_2$ folyadékperturbáció és a $\varphi_{02}$ skalár.
\end{itemize}
A $(0,2)$ rend $l=0$ részei $\psi$-ben izotropok, és kiesnek. A metrika és a folyadék éterre és skalárra adott válasza a kis csatolásokban másodrendben lép be, ezeket elhagyjuk (A20). A Hartle--Thorne $O(\Omega^2)$ egyenleteket az Einstein-tenzorból sympyval vezettük le (\texttt{ht\_sym.py}, \texttt{ht.py}).

\textbf{A tagok.}
\begin{itemize}\setlength\itemsep{0pt}
\item (a) A kinematikai TAL-tag a $\varphi=0$ dipólprofilon, mint a 2. változatban, most keretelhúzással.
\item (b) A változás az $l=2$ deformáció bekapcsolásakor, a TAL- és az étersűrűségben.
\item (c) Minden egyéb azonos rendben: a csatolt dipólprofil a $\varphi=0$ profil helyett, az éter Lagrange-függvénye $O(w^2\Omega^2)$-ben és a $\varphi_{11}$-tag.
\end{itemize}

\textbf{Éterforgás.} A fizikai állapot az \emph{önkonzisztens}: $a(r)$-et a csatolt hatásból oldjuk meg, így érvényes a $2n+1$ szabály. A \emph{sztatikus} (az éter a sztatikus megfigyelőkhöz képest nyugszik) és a \emph{ZAMO} (az éter a keretelhúzással együtt forog) változat $a$-t előírja, nem megoldja. Ezek nem stacionárius pontok, ezért értékük a parametrizálástól függ; csak a szórás bemutatására közöljük őket. A megoldott forgás a középpontban $a\approx@V3ACLO@$--$@V3ACHI@$, a felszínen $@V3ARLO@$--$@V3ARHI@$; a keretelhúzás ott $\bar\omega/\Omega=@V3WBLO@$--$@V3WBHI@$.

\textbf{Elsőrend $x$-ben és csatolt eset.} A TAL-csatolásban elsőrendben (\ref{sec:route2}.~szakasz) az eredmény a csak-éter 2. út, plusz a TAL-hatás és az on-shell skalár a $\varphi=0$ étermegoldáson kiértékelve (\texttt{r2first.py}). Mivel a benchmarkokon $x/c_i$ egyrendű, a csatolt (az $x/c_i$-ben nem perturbatív) összeget is megadjuk. Mindkettőt a korláttal vetjük össze.

\textbf{Ellenőrzés.}
\begin{itemize}\setlength\itemsep{0pt}
\item HT: Hartle külső megoldásának állandója @V3KSPR@ pontossággal állandó, és $\bar I(\bar Q)$ a Yagi--Yunes (2013) illesztéssel @V3IQMAX@ pontossággal egyezik, az illesztés kb. 1\,\%-os közölt pontosságán belül (\ref{tab:v3ht}.~táblázat).
\item V1: kikapcsolt keretelhúzással a 3D-kód a 2. változat radiális sztatikus eredményét @V3V1S@ pontossággal adja vissza. A ZAMO-változat eltérése $@V3V1Z@$\,\%, ahogy egy előírt, nem stacionárius $a$-tól várható.
\item V2: az $l=2$ TAL-tag a 3D és a radiális kvadratúrával egyezik: @V3V2A@, illetve @V3V2B@ (@V3V2@).
\item V3: a $\varphi_{11}$ forrás analitikus és numerikus alakja @V3V3@ pontossággal egyezik.
\item V4: felezett Richardson-lépések, sűrűbb rácsok és 2,5-szer nagyobb külső sugár az SLy 1,4 összeget ($@V3V4REF@$) legfeljebb @V3V4@ mértékben változtatják.
\item V5: gyenge téri határ. $C=@V3V5C@$ kompaktságú SLy csillagokra az összeg osztva $C$-vel @V3V5@; $C\to0$ esetén véges határértékhez tart, ahogy az $O(C)$ számolás megkívánja.
\item ÁR-határ: a TAL-tagok $\varphi\to0$ esetén a konstrukció folytán eltűnnek; a csak-éter részt külön számoljuk.
\end{itemize}

\textbf{Eredmények} (\ref{tab:v3r2}.~táblázat, \ref{fig:v3r2}.~ábra). A javasolt éter-benchmarkon, önkonzisztens éterforgással:
\begin{itemize}\setlength\itemsep{0pt}
\item (a): @V3NALO@ és @V3NAHI@ között;
\item (b): @V3NBLO@ és @V3NBHI@ között (TAL-rész @V3NBTALLO@ és @V3NBTALHI@, éter-rész @V3NBAELO@ és @V3NBAEHI@ között);
\item (c): @V3NCLO@ és @V3NCHI@ között;
\item összeg: @V3NSLO@ és @V3NSHI@ között, a korlát @V3NSFLO@--@V3NSFHI@-szerese;
\item $x$-ben elsőrendben: @V3NFOLO@ és @V3NFOHI@ között (@V3NFOFLO@--@V3NFOFHI@-szoros).
\end{itemize}
A régi benchmarkon:
\begin{itemize}\setlength\itemsep{0pt}
\item összeg: @V3OSLO@ és @V3OSHI@ között (@V3OSFLO@--@V3OSFHI@-szoros);
\item $x$-ben elsőrendben: @V3OFOLO@ és @V3OFOHI@ között (@V3OFOFLO@--@V3OFOFHI@-szoros).
\end{itemize}
Példa, SLy 1,4 a javasolt benchmarkon: (a) @V3NSLYA@, (b) @V3NSLYB@, (c) @V3NSLYC@, összeg @V3NSLYTOTAL@, elsőrendben @V3NSLYFO@. A (b) és (c) tag nem oltja ki az (a)-t; a javasolt benchmarkon (b) a legnagyobb tag, az (a)-val ellentétes előjellel. Az előírt változatok összege a javasolt benchmarkon @V3NTLO@ és @V3NTHI@ (sztatikus), illetve @V3NZLO@ és @V3NZHI@ (ZAMO) között van; ezek is messze a korlát felett vannak.

\textbf{Csak-éter 2. út Einstein-éterben (Foutch eredményének átvitele).} Kikapcsolt TAL-lal ugyanez a módszer a csak-éter 2. utat adja, a $c_1$-szektorral:
\begin{itemize}\setlength\itemsep{0pt}
\item javasolt benchmark: @V3NAELO@ és @V3NAEHI@ között (legfeljebb a korlát @V3NAEF@-szerese): \textbf{megfelel};
\item régi benchmark: @V3OAELO@ és @V3OAEHI@ között (a korlát @V3OAEF@-szerese): \textbf{bukik}.
\end{itemize}
A régi benchmarkon ez előjelben és nagyságrendben egyezik Foutch khronometrikus $\eta F$ értékével ($-8{,}4\times10^{-7}$ és $-7{,}7\times10^{-7}$ között). A khronometrikus kép tehát az ítéletek szempontjából átvihető Einstein-éterre; a néhány tíz százalékos eltérés a $c_1$-szektorból és az EOS-ból várható.

\textbf{Ítélet az \texttt{a2hat\_spin\_route2\_TAL} sorra: @V3R2VERD@.} A csatolt számítás az alkalmazható: mindkét benchmarkon $x/c_i$ egyrendű, és a csatolt és az elsőrendű összeg különbsége (legfeljebb @V3CFD@) nagyobb magánál az elsőrendű összegnél. Mind a 48 esetben (6 EOS $\times$ 4 tömeg $\times$ 2 benchmark) az önkonzisztens (a)+(b)+(c) összeg az $1{,}6\times10^{-9}$ magányos pulzár korlát @V3R2FMIN@--@V3R2FMAX@-szerese, benchmarkonként egyetlen előjellel, tehát nincs olyan tömeg, ahol eltűnne; az előírt sztatikus és ZAMO változat ugyanígy viselkedik. A szigorúan elsőrendű összeg minden rácspontban meghaladja a korlátot (@V3FOFMIN@--@V3FOFMAX@-szeresen). A javasolt benchmarkon viszont 1,6 és 2,0 naptömeg között előjelet vált 6 EOS-ból @V3XN@ esetén (zérushely @V3XM0LO@--@V3XM0HI@ naptömegnél), és ott a zérushely körül kb. $\pm@V3XW@$ naptömegen belül megfelelne. A korlát mögötti két magányos pulzár tömege nem mért. Ez a keskeny ablak egy olyan közelítéshez tartozik, amely a benchmarkon nem alkalmazható, és ekként rögzítjük. A benchmark $x$ melletti tiszta TAL-csatolást tehát a spinprecessziós próba kizárja, az A16 és A19--A22 feltevések mellett (\ref{sec:ass}.~szakasz). A javasolt benchmarkon az éter-szektor egymagában megfelel.
{\scriptsize\setlength{\tabcolsep}{2.5pt}\begin{longtable}{llrrrrrrrrr}
\caption{A 2. út tagjai és összegei ($\hat\alpha_2^{\rm spin}$). Felső blokk: javasolt éter-benchmark; alsó blokk: régi benchmark. (a), (b), (c), összeg: önkonzisztens éterforgás; szt, Z: előírt sztatikus, illetve ZAMO éterforgás (parametrizálásfüggő); 1r: $x$-ben elsőrend; é: csak éter.}\label{tab:v3r2}\\
\toprule EOS & $M$ & $C$ & (a) & (b) & (c) & összeg & össz.\ szt & össz.\ Z & össz.\ 1r & csak é \\ \midrule\endhead
@TAB_V3R2@
\bottomrule\end{longtable}}
{\footnotesize\begin{longtable}{llrrrrrrrr}
\caption{Hartle--Thorne-ellenőrzések és éterforgás: $\bar I=I/M^3$, $\bar Q$, eltérés a Yagi--Yunes (2013) $\bar I$--$\bar Q$ illesztéstől, Hartle külső állandójának szórása, $\bar\omega/\Omega$ keretelhúzás $R$-nél, és a megoldott $a(R)$ éterforgás mindkét benchmarkon.}\label{tab:v3ht}\\
\toprule EOS & $M$ & $C$ & $\bar I$ & $\bar Q$ & I--Q elt. & $K$ szórás & $\bar\omega/\Omega$ & $a(R)$ új & $a(R)$ régi \\ \midrule\endhead
@TAB_V3HT@
\bottomrule\end{longtable}}
\begin{figure}[h]\centering\includegraphics[width=0.95\linewidth]{fig10_route2_terms_HU.png}
\caption{A 2. út a kompaktság függvényében: $|$(a)$|$, $|$(b)$|$, $|$(c)$|$ és $|$összeg$|$ (önkonzisztens éterforgás), az elsőrendű összeg (keresztek) és a korlát (piros). Bal: javasolt éter-benchmark; jobb: régi benchmark.}\label{fig:v3r2}\end{figure}
\FloatBarrier

\subsection{$\sigma'$ skalár boost-válasza}\label{sec:v3sc}
Az 1. és 2. változat a boostolt csillag TAL-energiáját a sztatikus térre rögzített $\varphi$-vel számolta (A4 feltevés). A $J=(\varepsilon+P)\gamma^2-P$ forrás $O(w^2)$-ben változik, így $\varphi$ megkapja a $\varphi_2=\varphi_{2,0}+\varphi_{2,2}P_2(\cos\theta)$ részt. A $2n+1$ szabály szerint a negyedrendű energia változása
\[\Delta Q_4=-\tfrac12\int 4\pi\,{\rm vol}\,\big[S_0\,\varphi_{2,0}+\tfrac15S_2\,\varphi_{2,2}\big]\,dr,\qquad S_0=\tfrac13(\varepsilon+P)(f^2+2g^2),\quad S_2=\tfrac23(\varepsilon+P)(f^2-g^2),\]
és $\Delta\sigma'=8\Delta Q_4/M$ (\texttt{route2\_full/scalar\_boost.py}). Ugyanennek a megoldónak a sztatikus $\varphi_0$-ja a tárolt térrel @V3PHI0@ pontossággal egyezik. Egyenletes éterre ($f=g=1$) gyenge térben $\Delta Q_4/Q_{2,T}=1/2$; numerikusan, Tolman VII csillagokra az arány @V3WF@, és $1/2$-hez tart. A gyenge téri TAL-összefüggés így $\sigma'_T=-3\sigma_T$ lesz $-\sigma_T$ helyett; a 2. változat szimbolikus összefüggése csak a rögzített $\varphi$-s energiára érvényes. A valódi csillagokon az arány egyenletes $W$-vel @V3URLO@--@V3URHI@, a dipólprofillal @V3PRLO@--@V3PRHI@.

$\Delta\sigma'$ értéke @V3DSNLO@ és @V3DSNHI@ között (javasolt benchmark), illetve @V3DSOLO@ és @V3DSOHI@ között van (régi benchmark). Negatív, és nagysága a csatolt $\sigma'$-éval összemérhető (\ref{tab:v3cor}.~táblázat, \ref{fig:v3sc}.~ábra). Következmények:
\begin{itemize}\setlength\itemsep{0pt}
\item 1. út, csatolt, javasolt benchmark: @V3R1NNSLO@--@V3R1NNSHI@ helyett @V3R1NLO@--@V3R1NHI@.
\item 1. út, csatolt, régi benchmark: @V3R1OV2LO@--@V3R1OV2HI@ helyett @V3R1OLO@--@V3R1OHI@.
\item $\hat\alpha_1$ legfeljebb @V3A1SH@ mértékben mozdul; minden $\hat\alpha_1$-sor továbbra is megfelel.
\item A fenti 2. utat ez nem érinti, mert ott a skalárválasz a $(1,1)$ és $(0,2)$ mezők része.
\end{itemize}
A \ref{tab:ns}.~táblázat $\sigma'_{\rm cpl}$ oszlopa az 1. változat definíciója, e tag nélkül.
{\scriptsize\setlength{\tabcolsep}{3pt}\begin{longtable}{llrrrrrrr}
\caption{A 3. változat érzékenységei és az 1. úti jelző. Javasolt benchmark: csak-éter $\sigma$ és $\sigma'$ (kényszerített áramlás határa és extrapolált FEM), $\Delta\sigma'$ skalár boost-tag, 1. út csak éterrel és csatoltan. Régi benchmark: $\Delta\sigma'$ és csatolt 1. út.}\label{tab:v3cor}\\
\toprule EOS & $M$ & $\sigma_{ae}$ új & $\sigma'_{ae}$ új & $\Delta\sigma'$ új & $\hat\alpha_2^{R1}$ é új & $\hat\alpha_2^{R1}$ cs új & $\Delta\sigma'$ régi & $\hat\alpha_2^{R1}$ cs régi \\ \midrule\endhead
@TAB_V3COR@
\bottomrule\end{longtable}}
\begin{figure}[h]\centering\includegraphics[width=0.95\linewidth]{fig11_scalar_boost_HU.png}
\caption{Bal: a $\Delta\sigma'$ skalár boost-válasz tag a kompaktság függvényében. Jobb: az 1. úti jelző a tag nélkül (üres) és vele (teli), mindkét benchmarkon; piros: $1{,}6\times10^{-9}$.}\label{fig:v3sc}\end{figure}
\FloatBarrier

\subsection{Javasolt benchmark: csak-éter $\sigma$, $\sigma'$ és a \texttt{stab.py} egységteszt}\label{sec:v3stab}
\textbf{Ok.} A bírálat szerint a \texttt{stab.py} egységteszt 0,346\,\%-kal és 0,150\,\%-kal bukott. $c_{14}=5\times10^{-10}$, azaz $c_{14}/c_1=10^{-4}$ mellett az $l=1$ energiát, $q_2=c_1Q_{\rm vort}+c_2Q_{\rm div}+c_{14}Q_{\rm acc}$-t, két nagy pozitív tag uralja, amelyet az áramlás majdnem nulláz. A minimalizáló a $Q_{\rm vort}=Q_{\rm div}=0$ kényszerített áramláshoz közelít:
\[r g'=f e^{\lambda/2}+g(r\nu'/2-1),\qquad 2rf'=4g e^{\lambda/2}-f(r\nu'+4),\]
amely a középpontban reguláris, $f,g\to1$. A 2. változat itt közvetlen FEM-mel kapta $\sigma$-t. Ennek négyzetes tagjai $N$-ben és $r_{\rm out}$-ban lassan konvergálnak: $N=@V3SCNMIN@$ és $N=@V3SCNMAX@$ között a FEM-es $\sigma$ a határértéktől $@V3SCLO@$\,\% és $@V3SCHI@$\,\% között tér el (\ref{fig:v3bench}.~ábra). A tárolt értékek, és velük az egységteszt referenciája, tehát nem voltak konvergáltak, és a gépenként eltérő kerekítést $c_1/c_{14}$ felerősítette. A skálázott kondíciószám $c_{14}=5\times10^{-8}$ és $5\times10^{-10}$ mellett azonos ($6{,}5\times10^{7}$), így nem a kondicionálás az ok.

\textbf{Csere} (\texttt{route2\_full/bench\_pf.py}).
\begin{itemize}\setlength\itemsep{0pt}
\item $\sigma$: a kényszerített áramlás határa, $O(c_{14}/c_1)=10^{-4}$ relatív korrekcióval. Egy második módszer, $c_{14}/c_1=0{,}1$; 0,03; 0,01 melletti FEM ($N=3200$) 0-ra extrapolálva, @V3PFAB@ pontossággal egyezik.
\item $\sigma'$: az extrapolált FEM. Az $O(c_{14}/c_1)$ áramláskorrekció a $c_1$-es negyedrendű tagokon át lép be $q_4$-be, ezért a határáramlás egymagában nem elég; a lineáris és a másodfokú illesztés legfeljebb @V3PFSP@ mértékben tér el.
\item Csatolt értékek (TAL a benchmark $x$-szel): a 2. változat értékei @V3PFCPL@ pontossággal megerősítve.
\end{itemize}
Új csak-éter értékek: $\sigma_{ae}$ @V3SANLO@ és @V3SANHI@ között (a 2. változathoz képest $@V3SACHLO@$\,\% és $@V3SACHHI@$\,\% között), $\sigma'_{ae}$ @V3SPANLO@ és @V3SPANHI@ között ($@V3SPCHLO@$\,\% és $@V3SPCHHI@$\,\% között).

\textbf{Egységteszt.} A \texttt{stab.py -{}-unit-test} most ezt állítja:
\begin{enumerate}\setlength\itemsep{0pt}
\item[(i)] a FEM $c_{14}/c_1=0{,}01$ mellett a tárolt értékekkel, $10^{-5}$ relatív tűréssel. Indoklás: $6{,}5\times10^7\times2{,}2\times10^{-16}\times100\approx1{,}4\times10^{-6}$, 7-szeres tartalék.
\item[(ii)] a kényszerített áramlásos $\sigma$ a \texttt{bench\_pf.json}-nal, $10^{-6}$ tűréssel.
\item[(iii)] a közvetlen FEM $c_{14}=5\times10^{-10}$ mellett a határértéktől legfeljebb 25\,\%-ra. Ez az ismert lassú konvergencia dokumentált korlátja, nem pontossági állítás.
\end{enumerate}
Minden állítás igaz.
\begin{figure}[h]\centering\includegraphics[width=0.95\linewidth]{fig12_bench_sigma_HU.png}
\caption{Bal: közvetlen FEM-es $\sigma$ (SLy 1,4, $c_{14}=5\times10^{-10}$) a rácsméret függvényében, több külső sugárra, és a kényszerített áramlás határa. Jobb: FEM és határáramlás aránya $c_{14}/c_1$ függvényében $\sigma$-ra és $\sigma'$-re, az extrapoláció alapja. $\sigma'$-re az arány kb. 0,67-hez tart, nem 1-hez, mert az $O(c_{14}/c_1)$ áramláskorrekció a $c_1$-es negyedrendű tagokon át lép be $q_4$-be; $\sigma'$-t ezért az extrapolált FEM-ből vesszük.}\label{fig:v3bench}\end{figure}
\FloatBarrier

\subsection{Az 1. út mint jelző}\label{sec:v3r1}
Az 1. út $\sigma,\sigma'$-t Gupta és mtsai (A.14) pályakifejezésébe írja $m_2\to\infty$ mellett, és az eredményt a spinprecessziós korláttal veti össze. A két megfigyelhető különbözik: (A.14) kéttest-pályatag, egy nem forgó gömbszimmetrikus csillag $\sigma'$-jének pedig nincs irányfüggése. Az 1. utat ezért csak modellen belüli feszültségjelzőként közöljük (A6). A 3. változatban:
\begin{itemize}\setlength\itemsep{0pt}
\item javasolt benchmark, csatolt: @V3R1NLO@ és @V3R1NHI@ között ($1{,}6\times10^{-9}$ @V3R1NFLO@--@V3R1NFHI@-szerese);
\item régi benchmark, csatolt: @V3R1OLO@ és @V3R1OHI@ között (@V3R1OFLO@--@V3R1OFHI@-szeres);
\item javasolt benchmark, csak éter: @V3R1AELO@ és @V3R1AEHI@ között (tartalék @V3R1AEM@).
\end{itemize}
Az általa valóban támogatott pályaösszevetés, a kettőspulzár-korláttal ($|\hat\alpha_2|<1{,}8\times10^{-4}$, 95\,\%; Shao és Wex 2012), @V3ORB@ legnagyobb aránnyal megfelel. A spinprecessziós korlátra vonatkozó megfigyelési ítélet egyedül a 2. útból jön (\ref{sec:v3r2}.~alszakasz).

\subsection{Stabilitás: megfogalmazás és növekedési ráta becslése}\label{sec:v3grow}
A \ref{sec:stab}.~szakasz fel nem oldott csatolt pontjainak \emph{sztatikus $\ell=1$ negatív módusa van külső Dirichlet-feltétellel, feltételesen}: ettől a peremfeltételtől, az $l=1$ szektortól és a lineáris rendtől függően. Az időskála becsléséhez az éter $+\frac{c_{14}}{16\pi}\sqrt{-g}\,e^{-\nu}|\dot W|^2$ kinetikus tagja $T=\frac{c_{14}}{12}\int{\rm vol}\,e^{-\nu}(\dot f^2+2\dot g^2)\,dr$-t ad, és $\omega^2$ a Hesse-mátrix és e tömegmátrix általánosított sajátérték-feladatából jön (\texttt{route2\_full/growth.py}). SLy 2,0 csillagra, $c_{14}=10^{-7}$, $c_2=c_{14}/3$, $c_1=5\times10^{-6}$ és a benchmark $x$ mellett @V3GRN@ negatív módus van. A legnegatívabbé $\omega^2=@V3GRW2@$~km$^{-2}$, azaz a növekedési ráta $\Gamma\approx@V3GRG@$~s$^{-1}$ (e-szeres idő @V3GRT@~$\mu$s), $N=@V3GRNA@$ és $N=@V3GRNB@$ között @V3GRREL@ pontossággal stabil. TAL nélkül ugyanebben a pontban @V3GR0@ negatív módus van. Ez becslés: az $l=1$ szektor kinetikus normálása és az $r_{\rm out}$-beli peremfeltétel feltevés (A15).

\subsection{Gravitonhurok-sor}\label{sec:v3beta}
Az A10--A12 EFT-levágási és UV-feltevések mellett a gravitonhurkok becsült járuléka a MICROSCOPE-korlát alatt van (76-szoros tartalék). Ez naiv dimenzióanalízisen alapuló becslés, nem renormált hurokamplitúdó. A sor \emph{megfelel} státusza csak ebben az értelemben érvényes.

\subsection{Mentési mechanizmusok $\hat\alpha_2$-re}\label{sec:v3rescue}
Annak a döntésnek megfelelően, hogy a TAL-hatás a 2. út eldőltéig változatlan marad, tizenegy mechanizmust vizsgáltunk (\texttt{rescue\_2026-12-14/}, \texttt{rescue.py -{}-check}). A táblázat a vizsgálat ítéleteit tartalmazza (ezek a 2. változat $\sigma'$-jével számolt 1. úti jelzőhöz készültek), és újraértékelésüket a 3. változat eredményeivel.
{\footnotesize\begin{longtable}{p{0.5cm}p{4.2cm}p{4.6cm}p{5.6cm}}
\caption{Mentési mechanizmusok: a vizsgálat ítélete és a 3. változat újraértékelése.}\label{tab:v3rescue}\\
\toprule \# & Mechanizmus & A vizsgálat ítélete (1. úti jelző) & Újraértékelés a 3. változatban \\ \midrule\endhead
1a & keretcsere / mezőátdefiniálás & bukik (no-go azonosság) & változatlan; $\sigma'$-től független \\
1b & maga az 1. úti megfeleltetés (A6) & nyitott & \textbf{változott: a 2. út dönti el, bukik} tiszta TAL-ra \\
1c & konform keverék, $a/b\ge@V3RABMIN@$ & a jelző megfelel (feltételes, nem elfogadott) & a 2. út skálázási becslése, nem újraszámolva: @V3RADM@ \\
2a & Yukawa-hatótáv & bukik ($\lambda$-ban $4\times10^{11}$-szeres) & változatlan \\
2b & vékony héj & bukik (a közös ablak 2\,\% széles) & változatlan (a dipól korlátozza) \\
2c & köbös galileon (Vainshtein) & a jelző megfelel $@V3RVMIN@\lesssim\rho_V\lesssim@V3RVMAX@$~g\,cm$^{-3}$ mellett (feltételes, nem elfogadott) & a 2. út skálázási becslése, nem újraszámolva: @V3RGAL@ \\
3a & kioltás az éter megválasztásával & bukik (445-szörös) & változatlan; a 2. út mindkét benchmarkon bukik \\
3b & $c_i(1+b\varphi)$ & bukik (708-szoros) & változatlan \\
4a & négyzetes csatolás & bukik (57-szeres) & változatlan \\
4b & telítődő csatolás & bukik (J1738 dipól, 14--23-szoros) & változatlan (a dipól korlátozza) \\
5 & Shao és mtsai 2013 feltevései & nincs mentés & változatlan \\
\bottomrule\end{longtable}}
\textbf{Újraértékelés.} A skalár taggal a csatolt 1. úti legrosszabb érték a javasolt benchmarkon @V3R1NNSHI@-ről @V3R1NHI@-re csökken. Egy bukó ítélet csak akkor változna, ha a szorzója kb. 2 alatt lenne; a legkisebb ilyen szorzó 14 (4b, a dipólkorlát szabja meg, $\sigma'$-től független). A bukó ítéletek tehát megmaradnak. Az 1b mechanizmus nyitottról bukóra változik, mert a 2. út most ki van számolva. Az 1c és 2c esetén a 2. úti értékek \emph{skálázási becslések}, nem újraszámolások: a 2. úti összeg TAL-hajtotta részét (a javasolt benchmarkon legfeljebb @V3RTALMAX@) megszorozzuk a központi skalártér elnyomásával az adott modellben (1c-nél a $b/(2a+b)$ TAL-sűrűségtényezővel is), és hozzáadjuk a csak-éter részt. E becslések szerint mindkét mechanizmus a korlát alá vihetné a 2. utat. Bármelyik elfogadása előtt a 2. utat az adott modellen belül ki kell számolni; egyiket sem fogadjuk el. Az 1c dipól- és SEP-számai (J1738+0333 tartalék 2,0; J0337 $\Delta$ $-5{,}3\times10^{-7}$ és $-6{,}7\times10^{-7}$ között, a $2{,}3\times10^{-6}$ korláthoz) az off-shell kapu csomag konform sorából \emph{skálázottak} $\alpha_{0,\rm eff}^2/x\approx1/2$-del, nem újraszámoltak.

\textbf{Új eredményjelöltek} („tudomásunk szerint” megfogalmazással; a lekérdezések: \texttt{rescue\_2026-12-14/\allowbreak results/\allowbreak novelty\_search.json}). A vizsgálat keresőszkriptjének 1. változata az INSPIRE „a” kódját használta, amelyet az INSPIRE \emph{szerzőként} értelmez. Az INSPIRE-lekérdezéseket kivonatmezőkkel újrafuttattuk; a felülírt számokat külön megőrizzük, de nem használjuk.
\begin{enumerate}\setlength\itemsep{1pt}
\item \emph{No-go azonosság.} Az $e^{-2a\varphi}[g+(1-e^{-2b\varphi})u\otimes u]$ metrikán mozgó anyagra egy test sebességfüggő energiája $\mathrm{d}E_w=-[b/(2a+b)](1-\gamma)\,mUw^2$. Egy mért $1-\gamma$ tehát rögzíti a kitüntetett keretes anyagcsatolást; erős térben $\mathrm{d}\hat\alpha_2/x=@V3RM1LO@$--$@V3RM1HI@$ a 24 csillagra. Találatok (arXiv, majd INSPIRE): @V3RNT1@. Legközelebbi előzmény: a TeVeS kitüntetett keretes paraméterei; ott az anyagmetrika egy vektor mentén diszformális (Sagi, MG12 kiadvány, INSPIRE 1126405). Tudomásunk szerint az azonosság erre az osztályra nem jelent meg.
\item \emph{TAL Vainshtein-ablak.} Egy köbös galileon-tag $@V3RVMIN@\lesssim\rho_V\lesssim@V3RVMAX@$~g\,cm$^{-3}$ mellett mind a 24 csillagra $1{,}6\times10^{-9}$ alá nyomja az 1. úti jelzőt, miközben a Nap 1\,\%-on belül lineáris marad, és a pulzártöltések nem változnak. Találatok: @V3RNT3@. Előzmény Vainshtein-típusú árnyékolásra TeVeS-típusú modellekben: Babichev, Deffayet és Esposito-Far\`ese (2011), arXiv:1106.2538. Tudomásunk szerint diszformálisan csatolt éter-skalárra az ablak nem jelent meg. Feltételes, nem elfogadott (a 2. utat a modellen belül nem számoltuk újra).
\item \emph{A J1738+0333 dipólkorlát kizárja a csak neutroncsillagra ható árnyékolást} (telítődő csatolás: a dipólsugárzás a tiszta TAL-énak 30--48-szorosa; vékony héj: 2\,\% széles közös ablak). Találatok: @V3RNT4@ (kitüntetett keretes árnyékolás), @V3RNT5@ (éter kaméleon/szimmetron). Tudomásunk szerint ez nem jelent meg.
\end{enumerate}
\begin{figure}[h]\centering\includegraphics[width=0.85\linewidth]{fig13_rescue_verdicts_HU.png}
\caption{Mentési mechanizmusok a legjobb megengedett beállításon, 1. úti jelző a 2. változat $\sigma'$-jével (a vizsgálat állapota; másolat a \texttt{rescue\_2026-12-14/figures} mappából). Csillag: a J1738+0333 dipólkorlát kizárja.}\label{fig:v3rescue}\end{figure}
\begin{figure}[h]\centering\includegraphics[width=0.85\linewidth]{fig14_rescue_scans_HU.png}
\caption{Négy mechanizmus paraméterpásztázása (1. úti jelző, 2. változatbeli $\sigma'$): konform keverék, köbös galileon, telítődő csatolás, vékony héj.}\label{fig:v3rescue2}\end{figure}
\FloatBarrier
\textbf{Nem elfogadva.} A galileon és a konform keverék feltételes lehetőség; a fenti döntés szerint a TAL-hatást nem bővítjük.

\subsection{A 2. úti kiterjesztés újdonsága}\label{sec:v3nov}
Lekérdezések 2026. december 14-én (\texttt{route2\_full/novelty\_route2.py}, \texttt{novelty\_route2.json}).
\begin{itemize}\setlength\itemsep{0pt}
\item arXiv API, kivonatmezők: találatok @V3NOVAX@. Az egyetlen találat az arXiv:1212.1334 (Ho\v{r}ava-féle fekete lyukak).
\item INSPIRE, kivonat- és szövegmezők: találatok @V3NOVIN@. Releváns találat a „Precision tests of theories of gravity using pulsars” összefoglaló és az arXiv:2306.11930 (I-Love-Q relációk Einstein-éter elméletben). Ez utóbbi előzmény lassan forgó Einstein-éter neutroncsillagokra, de spinprecessziót és diszformális étermetrikához csatolt anyagot nem tárgyal.
\item ADS: HTTP 401 (API-token kell), nem kerestük.
\end{itemize}
Tudomásunk szerint ez az erős téri spinprecessziós $\hat\alpha_2$ első kiszámítása neutroncsillagokra Einstein-éter elméletben, a $c_1$-szektorral és diszformálisan csatolt skalárral. Az ADS és a közöletlen munka ellenőrizetlen marad.

\subsection{Korábbi változatok felülírt állításai}\label{sec:v3super}
\begin{itemize}\setlength\itemsep{0pt}
\item „A 2. út TAL-sora nyitott”: helyette a kiszámolt ítélet (\ref{sec:v3r2}.~alszakasz).
\item „Az 1. út bukik” mint kizárás: az 1. út jelző (\ref{sec:v3r1}.~alszakasz).
\item „valódi lineáris instabilitás”: helyette a feltételes megfogalmazás és a növekedési becslés (\ref{sec:v3grow}.~alszakasz).
\item a javasolt benchmark csak-éter $\sigma,\sigma'$ értékei a \ref{tab:bench}.~táblázatban: helyettük a \ref{tab:v3cor}.~táblázat.
\item $\sigma'_{\rm cpl}$ a skalár boost-válasz nélkül, és a $\sigma'_T=-\sigma_T$ gyenge téri összefüggés: javítva a \ref{sec:v3sc}.~alszakaszban.
\item a gravitonhurok-sor puszta „megfelel” státusza: pontosítva (\ref{sec:v3beta}.~alszakasz).
\end{itemize}
"""


ABS_EN = r"""Foster's second-order sensitivity $\sigma'$, the coefficient of $\tfrac12(1-\gamma)^2$ in the mass function of a body moving through the aether, enters the strong-field preferred-frame parameter $\hat\alpha_2$ of pulsars, but Gupta et al.\ (2021) state that it is currently unknown. We compute $\sigma'$ for neutron stars at linear order in the aether couplings $c_i$ and in the TAL scalar coupling $x$, for six equations of state (SLy, APR4, T1, T2, MPA1, H4) and seven masses from 1.2 to 2.0 solar masses ($C=@CLO@$--$@CHI@$). Three independent numerical schemes agree to $@MDIFF@$ in $\sigma'$, all @NASS@ derived relations are checked by sympy assertions, and the closed-form weak-field limit and Gupta et al.'s Eq.~(80) are reproduced. For the TAL benchmark star (SLy, 1.4 solar masses) $\sigma=@S14@$ and $\sigma'=@SP14@$ with the scalar field held fixed. Version 3 adds the boost response of the TAL scalar, $\Delta\sigma'=@V3DSOLO@$ to $@V3DSOHI@$ at that benchmark, negative and comparable to $\sigma'$ (weak field: $\sigma'_T=-3\sigma_T$). Inserted into the orbital expression (A.14) of Gupta et al.\ for a solitary pulsar (Route 1), $|\hat\alpha_2|$ is @V3R1OFLO@--@V3R1OFHI@ times the spin-precession bound $1.6\times10^{-9}$; because (A.14) is an orbital term, Route 1 is reported only as a model-internal tension indicator, and against the orbital bound $1.8\times10^{-4}$ it passes. The observational test is Route 2, the spin-precession coefficient in Foutch's definition, which we compute for Einstein-aether with the TAL coupling: the kinematic term, the $l=2$ Hartle--Thorne deformation term and the aether and scalar response terms, combined by a two-parameter $2n+1$ rule and validated by a weak-field limit, a GR limit, convergence tests and an independent radial method. For 6 EOS $\times$ 4 masses $\times$ 2 aether benchmarks the self-consistent sum, which applies because $x/c_i$ is of order one, is @V3R2FMIN@--@V3R2FMAX@ times the bound and does not change sign with mass (the sum at first order in $x$ would pass only in mass windows of about $\pm@V3XW@$ solar masses near a zero crossing): the row \texttt{a2hat\_spin\_route2\_TAL} \textbf{fails}, and the pure TAL coupling at the benchmark $x$ is excluded by the solitary-pulsar spin-precession test under stated assumptions. The aether sector alone passes at the proposed aether benchmark ($c_{14}=5\times10^{-10}$; Route 2 aether part at most @V3NAEF@ times the bound). Of eleven rescue mechanisms nine fail or give no rescue; a cubic galileon term and a conformal admixture pass the Route 1 indicator and, by scaling estimates, possibly Route 2; both are conditional and not adopted. With the Einstein-aether EFT strong-coupling scale as cutoff, the graviton-loop estimate $\beta=@BETA@$ lies @MARGIN@ times below the MICROSCOPE bound under assumptions A10--A12 (an estimate by naive dimensional analysis). Rows of the updated test list (@NT@): pass @NP@, fail @NF@, model-internal indicator @NIND@, parameter @NPAR@, open @NO@. Section~\ref{sec:v3rev} answers an external review of version 2 point by point."""

ABS_HU = r"""Foster másodrendű érzékenysége, $\sigma'$ -- az éterben mozgó test tömegfüggvényében az $\tfrac12(1-\gamma)^2$ együtthatója -- belép a pulzárok erős téri, kitüntetett keretes $\hat\alpha_2$ paraméterébe, de Gupta és mtsai (2021) szerint jelenleg ismeretlen. Kiszámoljuk $\sigma'$-t neutroncsillagokra az éter-csatolásokban ($c_i$) és a TAL skalár csatolásban ($x$) lineáris rendben, hat állapotegyenletre (SLy, APR4, T1, T2, MPA1, H4) és hét tömegre 1,2 és 2,0 naptömeg között ($C=@CLO@$--$@CHI@$). Három független numerikus módszer $\sigma'$-ben $@MDIFF@$ pontossággal egyezik, mind a(z) @NASS@ levezetett összefüggést sympy-állítások ellenőrzik, és a zárt alakú gyenge téri határt, valamint Gupta és mtsai 80. egyenletét visszakapjuk. A TAL benchmark csillagra (SLy, 1,4 naptömeg) rögzített skalártérrel $\sigma=@S14@$ és $\sigma'=@SP14@$. A 3. változat hozzáadja a TAL-skalár boost-válaszát: ezen a benchmarkon $\Delta\sigma'=@V3DSOLO@$ és $@V3DSOHI@$ között, negatív és $\sigma'$-vel összemérhető (gyenge térben $\sigma'_T=-3\sigma_T$). Gupta és mtsai (A.14) pályakifejezésébe magányos pulzárra beírva (1. út) $|\hat\alpha_2|$ az $1{,}6\times10^{-9}$ spinprecessziós korlát @V3R1OFLO@--@V3R1OFHI@-szerese; mivel (A.14) pályatag, az 1. utat csak modellen belüli feszültségjelzőként közöljük, az $1{,}8\times10^{-4}$ pályakorláthoz mérve pedig megfelel. A megfigyelési próba a 2. út, a spinprecessziós együttható Foutch definíciójával, amelyet Einstein-éterre a TAL-csatolással kiszámolunk: a kinematikai tag, az $l=2$ Hartle--Thorne-deformációs tag, valamint az éter- és skalárválasz tagjai, kétparaméteres $2n+1$ szabállyal összegezve, gyenge téri határral, ÁR-határral, konvergenciapróbákkal és független radiális módszerrel ellenőrizve. 6 EOS $\times$ 4 tömeg $\times$ 2 éter-benchmark esetén az önkonzisztens összeg, amely alkalmazható, mert $x/c_i$ egyrendű, a korlát @V3R2FMIN@--@V3R2FMAX@-szerese, és a tömeggel nem vált előjelet (az $x$-ben elsőrendű összeg csak egy zérushely körüli, kb. $\pm@V3XW@$ naptömeges ablakban felelne meg): az \texttt{a2hat\_spin\_route2\_TAL} sor \textbf{bukik}, és a benchmark $x$ melletti tiszta TAL-csatolást a magányos pulzárok spinprecessziós próbája a kimondott feltevések mellett kizárja. A javasolt éter-benchmarkon ($c_{14}=5\times10^{-10}$) az éter-szektor egymagában megfelel (a 2. út éter-része legfeljebb a korlát @V3NAEF@-szerese). Tizenegy mentési mechanizmusból kilenc bukik vagy nem ment; egy köbös galileon-tag és egy konform keverék az 1. úti jelzőnek megfelel, skálázási becslés szerint talán a 2. útnak is; mindkettő feltételes, és nem fogadjuk el. Az Einstein-éter EFT erős csatolási skálájával mint levágással a gravitonhurok-becslés, $\beta=@BETA@$, @MARGIN@-szer a MICROSCOPE-korlát alatt van az A10--A12 feltevések mellett (naiv dimenzióanalízisen alapuló becslés). A frissített tesztlista sorai (@NT@): megfelel @NP@, bukik @NF@, modellen belüli jelző @NIND@, paraméter @NPAR@, nyitott @NO@. A \ref{sec:v3rev}.~alszakasz pontonként válaszol a 2. változat külső bírálatára."""

SUM_EN = r"""$\sigma'$ is computed for neutron stars, to our knowledge for the first time, with three agreeing schemes, @NASS@ sympy assertions and a weak-field limit derived in closed form; version 3 adds the boost response of the TAL scalar, which is negative and of the same size. The decisive observable for solitary pulsars is the spin-precession $\hat\alpha_2$ (Route 2). Computed here for Einstein-aether with the TAL coupling, including the $l=2$ deformation and the aether and scalar response terms, it is @V3R2FMIN@--@V3R2FMAX@ times the bound $1.6\times10^{-9}$ in all 48 cases, with no sign change in mass; the first-order sum, not applicable at $x/c_i$ of order one, has narrow zero-crossing windows of about $\pm@V3XW@$ solar masses. The pure TAL coupling at the benchmark $x$ therefore fails the solitary-pulsar test, under assumptions A16 and A19--A22. The aether sector alone passes at the proposed aether benchmark. Route 1 is a model-internal indicator and passes the orbital bound. The graviton-loop $\beta$ row passes as an estimate under the EFT assumptions A10--A12. A rescue would need a change of the TAL action, such as a cubic galileon term or a conformal admixture, whose Route 2 value has to be computed inside the model; following the decision recorded in Section~\ref{sec:v3rescue}, the action is not extended here."""

SUM_HU = r"""$\sigma'$-t tudomásunk szerint elsőként számoltuk ki neutroncsillagokra, három egyező módszerrel, @NASS@ sympy-állítással és zárt alakú gyenge téri határral; a 3. változat hozzáadja a TAL-skalár boost-válaszát, amely negatív és azonos nagyságú. Magányos pulzárokra a döntő megfigyelhető a spinprecessziós $\hat\alpha_2$ (2. út). Ezt itt Einstein-éterre a TAL-csatolással kiszámoltuk, az $l=2$ deformációval és az éter- és skalárválasz tagjaival együtt: mind a 48 esetben az $1{,}6\times10^{-9}$ korlát @V3R2FMIN@--@V3R2FMAX@-szerese, a tömegben előjelváltás nélkül; az $x/c_i\sim1$ mellett nem alkalmazható elsőrendű összegnek keskeny, kb. $\pm@V3XW@$ naptömeges zérushely-ablakai vannak. A benchmark $x$ melletti tiszta TAL-csatolás ezért a magányos pulzár próbán bukik, az A16 és A19--A22 feltevések mellett. A javasolt éter-benchmarkon az éter-szektor egymagában megfelel. Az 1. út modellen belüli jelző, és a pályakorlátnak megfelel. A gravitonhurok-$\beta$ sor becslésként, az A10--A12 EFT-feltevések mellett megfelel. Mentéshez a TAL-hatás módosítása kellene, például egy köbös galileon-tag vagy konform keverék, amelynek 2. úti értékét a modellen belül ki kell számolni; a \ref{sec:v3rescue}.~alszakaszban rögzített döntés szerint a hatást itt nem bővítjük."""

ASS_EN = {
 "A4": r" Version 3 adds the boost response of $\varphi$ (Section~\ref{sec:v3sc}).",
 "A6": r" Version 3: Route 1 is a model-internal tension indicator only (Section~\ref{sec:v3r1}).",
 "A15": r" The growth estimate of Section~\ref{sec:v3grow} uses the aether kinetic term of the $l=1$ sector with the same boundary condition.",
 "A17": r" (Version 2; version 3 solves the aether rotation, Section~\ref{sec:v3r2}.)"}
ASS_HU = {
 "A4": r" A 3. változat hozzáadja $\varphi$ boost-válaszát (\ref{sec:v3sc}.~alszakasz).",
 "A6": r" 3. változat: az 1. út csak modellen belüli feszültségjelző (\ref{sec:v3r1}.~alszakasz).",
 "A15": r" A \ref{sec:v3grow}.~alszakasz növekedési becslése az $l=1$ szektor éter-kinetikus tagját használja ugyanazzal a peremfeltétellel.",
 "A17": r" (2. változat; a 3. változat megoldja az éterforgást, \ref{sec:v3r2}.~alszakasz.)"}
NEWA_EN = r"""\item[A18] Version 3 computes the $l=2$ deformation and the aether-response terms of Route 2 (Section~\ref{sec:v3r2}).
\item[A19] Route 2 at $O(w^2\Omega^2)$ on the Hartle--Thorne $O(\Omega^2)$ background (uniform rotation); the $l=2$ sector of the deformation, validated by the $\bar I$--$\bar Q$ relation.
\item[A20] Metric and fluid responses to the aether and the scalar at orders $(1,1)$ and $(2,0)$ are omitted; they enter at second order in the small couplings ($x^2$, $xc_i$, $c_i^2$).
\item[A21] The physical aether rotation is the solved one (self); the static and ZAMO variants are imposed, parametrisation-dependent, and shown only for the spread.
\item[A22] Route 2 is evaluated both at first order in $x$ (decoupling theorem) and coupled (non-perturbative in $x/c_i$); the coupled sum decides, because $x/c_i$ is of order one; the zero crossings of the first-order sum are reported.
\item[A23] For the rescue mechanisms 1c and 2c the Route 2 values are scaling estimates, and the admixture dipole and SEP numbers are scaled from the off-shell gate package; none of these is recomputed."""
NEWA_HU = r"""\item[A18] A 3. változat kiszámolja a 2. út $l=2$ deformációs és éter-válasz tagjait (\ref{sec:v3r2}.~alszakasz).
\item[A19] 2. út $O(w^2\Omega^2)$-ben, Hartle--Thorne $O(\Omega^2)$ háttéren (egyenletes forgás); a deformáció $l=2$ szektora, az $\bar I$--$\bar Q$ relációval ellenőrizve.
\item[A20] A metrika és a folyadék éterre és skalárra adott $(1,1)$ és $(2,0)$ rendű válaszát elhagyjuk; ezek a kis csatolásokban másodrendűek ($x^2$, $xc_i$, $c_i^2$).
\item[A21] A fizikai éterforgás a megoldott (önkonzisztens); a sztatikus és ZAMO változat előírt, parametrizálásfüggő, és csak a szórás bemutatására szerepel.
\item[A22] A 2. utat $x$-ben elsőrendben (szétcsatolási tétel) és csatoltan ($x/c_i$-ben nem perturbatívan) is kiértékeljük; a csatolt összeg dönt, mert $x/c_i$ egyrendű; az elsőrendű összeg zérushelyeit közöljük.
\item[A23] Az 1c és 2c mentési mechanizmusnál a 2. úti értékek skálázási becslések, a keverék dipól- és SEP-számai az off-shell kapu csomagból skálázottak; ezek egyikét sem számoltuk újra."""

def apply(tpl, lang):
    en = lang == "EN"
    if en:
        tpl = rep(tpl, r"{\small Version 2 (2026-12-14):", "unchanged.}", r"{\small Version 3 (2026-12-14): answers to an external review, Route 2 computed with the $l=2$ deformation and response terms, scalar boost response of $\sigma'$, rescue-mechanism study. Versions 1 and 2 of the same date are unchanged.}", "version")
        tpl = rep(tpl, "\\section*{Abstract}\n", "\n\n\\section{Novelty", "\\section*{Abstract}\n" + ABS_EN + "\n\n\\section{Novelty", "abstract")
        tpl = rep(tpl, r"\textbf{Status: fail.} Against the orbital bound", "Against the orbital bound", r"\textbf{Status (version 3): model-internal tension indicator} (A6; Section~\ref{sec:v3r1}). Against the orbital bound", "r1 status")
        tpl = rep(tpl, r"\textbf{Verdict.} At the old benchmark both routes fail.", "two terms of the same order are not computed.", r"\textbf{Verdict (version 3).} Route 1 is a model-internal indicator (Section~\ref{sec:v3r1}). The observational verdict comes from Route 2, which is now computed with all terms of its order (Section~\ref{sec:v3r2}): it fails for the TAL coupling at the benchmark $x$ at both benchmarks; the aether part alone passes at the proposed aether benchmark.", "a2 verdict")
        tpl = rep(tpl, r"For $c_{14}>0$ the kinetic energy of the aether is positive", "its growth rate is not computed.", r"For $c_{14}>0$ the kinetic energy of the aether is positive, so such a point has a static $\ell=1$ negative mode with outer Dirichlet condition, conditional on that boundary condition and on the $l=1$ sector; a growth-rate estimate is given in Section~\ref{sec:v3grow}.", "stab")
        tpl = rep(tpl, "Term (a) is computed here; (b) and (c) are not.", "are not.", r"Version 2 computed term (a); version 3 computes (b) and (c) (Section~\ref{sec:v3r2}).", "terms")
        tpl = rep(tpl, r"\textbf{Verdict for the row \texttt{a2hat\_spin\_route2\_TAL}: open.}", "was not built here.", r"\textbf{Verdict for the row \texttt{a2hat\_spin\_route2\_TAL}:} open in version 2; computed in version 3, where terms (b) and (c) are added and the row \textbf{fails} (Section~\ref{sec:v3r2}). The aether-only Route 2 is also computed there for full Einstein-aether, which answers the comparison with Foutch's khronometric $F$.", "r2 verdict")
        tpl = rep(tpl, r"\textbf{Status: pass}, a derived result that rests on assumptions A10--A12", "A10--A12", r"\textbf{Status: pass under these EFT cutoff and UV assumptions (A10--A12)}: the estimated contribution is below the MICROSCOPE bound; it is an estimate by naive dimensional analysis, not a renormalised loop amplitude (Section~\ref{sec:v3beta})", "beta")
        tpl = rep(tpl, "Every row is pass, fail, parameter, or open with a stated reason.", "reason.", r"Every row is pass, fail, indicator, parameter, or open with a stated reason; \emph{indicator} (version 3) marks the Route 1 rows, which are model-internal tension indicators (A6), not observational tests.", "tests intro")
        tpl = rep(tpl, "\\section{Updated test list}", "\\section{Updated test list}", SEC_EN.strip("\n") + "\n\\FloatBarrier\n\n\\section{Updated test list}", "insert")
        tpl = rep(tpl, "\\section{Summary}\n", "\n\n\\section*{References}", "\\section{Summary}\n" + SUM_EN + "\n\n\\section*{References}", "summary")
        A, NA = ASS_EN, NEWA_EN
    else:
        tpl = rep(tpl, r"{\small 2. változat (2026-12-14):", "változatlan.}", r"{\small 3. változat (2026-12-14): válasz egy külső bírálatra, a 2. út kiszámolva az $l=2$ deformációs és válasz tagokkal, $\sigma'$ skalár boost-válasza, a mentési mechanizmusok vizsgálata. Az azonos napi 1. és 2. változat változatlan.}", "version")
        tpl = rep(tpl, "\\section*{Kivonat}\n", "\n\n\\section{Újdonság", "\\section*{Kivonat}\n" + ABS_HU + "\n\n\\section{Újdonság", "abstract")
        tpl = rep(tpl, r"\textbf{Státusz: bukik.} Az $1{,}8\times10^{-4}$ pályakorláthoz", "pályakorláthoz", r"\textbf{Státusz (3. változat): modellen belüli feszültségjelző} (A6; \ref{sec:v3r1}.~alszakasz). Az $1{,}8\times10^{-4}$ pályakorláthoz", "r1 status")
        tpl = rep(tpl, r"\textbf{Ítélet.} A régi benchmarkon mindkét út bukik.", "két azonos rendű tag nincs kiszámolva.", r"\textbf{Ítélet (3. változat).} Az 1. út modellen belüli jelző (\ref{sec:v3r1}.~alszakasz). A megfigyelési ítélet a 2. útból jön, amelyet most a rendjének minden tagjával kiszámoltunk (\ref{sec:v3r2}.~alszakasz): a benchmark $x$ TAL-csatolással mindkét benchmarkon bukik; az éter-rész egymagában a javasolt éter-benchmarkon megfelel.", "a2 verdict")
        tpl = rep(tpl, r"$c_{14}>0$ esetén az éter kinetikus energiája pozitív", "a növekedési rátát nem számoltuk ki.", r"$c_{14}>0$ esetén az éter kinetikus energiája pozitív, így egy ilyen pontnak sztatikus $\ell=1$ negatív módusa van külső Dirichlet-feltétellel, feltételesen (e peremfeltételtől és az $l=1$ szektortól függően); a növekedési ráta becslése a \ref{sec:v3grow}.~alszakaszban.", "stab")
        tpl = rep(tpl, "Az (a) tagot itt kiszámoltuk, a (b) és (c) tagot nem.", "tagot nem.", r"A 2. változat az (a) tagot számolta ki; a 3. változat a (b) és (c) tagot is (\ref{sec:v3r2}.~alszakasz).", "terms")
        tpl = rep(tpl, r"\textbf{Ítélet az \texttt{a2hat\_spin\_route2\_TAL} sorra: nyitott.}", "nem építettük meg.", r"\textbf{Ítélet az \texttt{a2hat\_spin\_route2\_TAL} sorra:} a 2. változatban nyitott; a 3. változatban a (b) és (c) taggal kiszámolva a sor \textbf{bukik} (\ref{sec:v3r2}.~alszakasz). Ott a csak-éter 2. utat is kiszámoltuk egész Einstein-éterre, ami megválaszolja a Foutch khronometrikus $F$-jével való összevetést.", "r2 verdict")
        tpl = rep(tpl, r"\textbf{Státusz: megfelel}; levezetett eredmény, amely az A10--A12 feltevéseken nyugszik", "nyugszik", r"\textbf{Státusz: megfelel ezen EFT-levágási és UV-feltevések mellett (A10--A12)}: a becsült járulék a MICROSCOPE-korlát alatt van; naiv dimenzióanalízisen alapuló becslés, nem renormált hurokamplitúdó (\ref{sec:v3beta}.~alszakasz)", "beta")
        tpl = rep(tpl, "Minden sor megfelel, bukik, paraméter vagy nyitott, kimondott okkal.", "okkal.", r"Minden sor megfelel, bukik, jelző, paraméter vagy nyitott, kimondott okkal; a \emph{jelző} (3. változat) az 1. út sorait jelöli, amelyek modellen belüli feszültségjelzők (A6), nem megfigyelési próbák.", "tests intro")
        tpl = rep(tpl, "\\section{Frissített tesztlista}", "\\section{Frissített tesztlista}", SEC_HU.strip("\n") + "\n\\FloatBarrier\n\n\\section{Frissített tesztlista}", "insert")
        tpl = rep(tpl, "\\section{Összefoglalás}\n", "\n\n\\section*{Hivatkozások}", "\\section{Összefoglalás}\n" + SUM_HU + "\n\n\\section*{Hivatkozások}", "summary")
        A, NA = ASS_HU, NEWA_HU
    for k, add in A.items():
        m = re.search(r"\\item\[%s\][^\n]*" % k, tpl)
        if not m:
            raise SystemExit("v3 patch: assumption %s not found" % k)
        line = m.group(0)
        if k == "A14":
            pass
        tpl = tpl[:m.start()] + line + add + tpl[m.end():]
    m = re.search(r"\\item\[A14\][^\n]*", tpl); line = m.group(0)
    line2 = line.replace("a growth rate is not computed", r"a growth-rate estimate is given in Section~\ref{sec:v3grow}").replace("növekedési rátát nem számoltunk", r"növekedési ráta becslése: \ref{sec:v3grow}.~alszakasz").replace("have a negative mode", r"have a static $\ell=1$ negative mode with outer Dirichlet condition (conditional)").replace("negatív módusuk van", r"sztatikus $\ell=1$ negatív módusuk van külső Dirichlet-feltétellel (feltételes)")
    if line2 == line:
        raise SystemExit("v3 patch: A14 unchanged")
    tpl = tpl[:m.start()] + line2 + tpl[m.end():]
    m = re.search(r"\\item\[A18\][^\n]*", tpl); tpl = tpl[:m.start()] + NA + tpl[m.end():]
    refs = (r"Yagi K.\ \& Yunes N.\ 2013, Science 341, 365, arXiv:1302.4499 \textperiodcentered{}" "\n"
            r"Babichev E., Deffayet C.\ \& Esposito-Far\`ese G.\ 2011, arXiv:1106.2538 \textperiodcentered{}" "\n"
            r"arXiv:2306.11930, I-Love-Q relations in Einstein-aether theory \textperiodcentered{}" "\n"
            r"Sagi E., Preferred frame parameters in the tensor-vector-scalar theory of gravity, MG12 proceedings, INSPIRE 1126405 \textperiodcentered{}" "\n")
    m = re.search(r"Foutch M\.\\ 2026, Zenodo 10\.5281/zenodo\.24121549[^\n]*\n", tpl)
    if not m:
        raise SystemExit("v3 patch: reference anchor not found")
    tpl = tpl[:m.end()] + refs + tpl[m.end():]
    return tpl
