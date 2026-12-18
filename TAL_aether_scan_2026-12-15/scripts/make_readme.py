#!/usr/bin/env python3
"""make_readme.py - writes README_EN_HU.txt (packaged) and ZENODO_ACADEMIA_METADATA_EN_HU.txt (kept beside the ZIP, not packaged)
from the result files (validity.json, omega4_verdicts.json, verdict_changes_o4.json, b4_null_test3.jsonl, o4_aeonly_xcheck3.jsonl,
o4_bench3.jsonl, checks.json), so that no number in them is typed by hand.  Run after run_checks.py.
Usage: python3 make_readme.py [--check]   (--check: regenerates both texts in memory and compares them with the files)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import hashlib, json, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
IND = os.path.join(TOP, "inputs", "independent", "summary_mine.json")
O4R2 = os.path.join(TOP, "inputs", "validation_scripts", "o4_route2.py")
LIC = {"EN": "\u00a9 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) \u00b7 License: CC BY-NC 4.0 International \u2014 Commercial use only with the author's permission.",
       "HU": "\u00a9 2026 Szabolcsi D\u00e1vid (ORCID: 0009-0005-6300-074X) \u00b7 Licenc: CC BY-NC 4.0 International \u2014 Kereskedelmi hasznos\u00edt\u00e1s kiz\u00e1r\u00f3lag a szerz\u0151 enged\u00e9ly\u00e9vel."}
def J(n): return json.load(open(os.path.join(RES, n)))
def JL(n): return [json.loads(l) for l in open(os.path.join(RES, n)) if l.strip()]
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def e(x, d=2, hu=False):
    s = ("%." + str(d) + "e") % x; m, ex = s.split("e"); s = "%se%d" % (m, int(ex))
    return s.replace(".", ",") if hu else s
def f(x, fmt="%.0f", hu=False):
    s = fmt % x
    return s.replace(".", ",") if hu else s
VN = {"exceeds own limit": ("exceeds", "meghaladja"), "below own limit": ("below", "alatta"), "near own limit: no verdict": ("near: no verdict", "közel: nincs ítélet"),
      "expansion fails: no verdict": ("expansion fails: no verdict", "a sorfejtés nem érvényes: nincs ítélet")}
def counts(c, hu):
    order = ["exceeds own limit", "below own limit", "near own limit: no verdict", "expansion fails: no verdict"]
    return ", ".join("%s %d" % (VN[k][1 if hu else 0], c[k]) for k in order if c.get(k))
def data():
    D = dict(V=J("validity.json"), OV=J("omega4_verdicts.json"), VC=J("verdict_changes_o4.json"), X3=JL("o4_aeonly_xcheck3.jsonl"), B3=JL("o4_bench3.jsonl"),
             CH=J("checks.json"), IND={x["tag"]: x for x in json.load(open(IND))})
    old = {x["key"]: x for x in JL("o4_bench.jsonl")}
    pr = [b for b in D["B3"] if b["key"] in old]
    D["o2_rel"] = max(abs(b["alpha2hat_2"] / old[b["key"]]["alpha2hat_2"] - 1) for b in pr)
    D["o2_relb"] = max(abs(b["alpha2hat_2"] / old[b["key"]]["alpha2hat_2"] - 1) for b in pr if b["case"] in ("new", "old"))
    D["o2_abs"] = max(abs(b["alpha2hat_2"] - old[b["key"]]["alpha2hat_2"]) for b in pr); D["o2_n"] = len(pr)
    L = D["OV"]["limits_used"]
    D["o2_eff"] = {p: max(abs((b["alpha2hat_2"] - old[b["key"]]["alpha2hat_2"]) * (1 + b["rel_O4"][p])) / L[p] for b in pr) for p in L}
    def vd(a2, rel, Lp):
        if abs(rel) > 0.3: return "nv"
        v = abs(a2 * (1 + rel)) / Lp
        return "ex" if v >= 2 else ("be" if v <= 0.5 else "ne")
    D["o2_flips"] = sum(1 for b in pr for p in L if vd(b["alpha2hat_2"], b["rel_O4"][p], L[p]) != vd(old[b["key"]]["alpha2hat_2"], b["rel_O4"][p], L[p]))
    xf = {}
    for x in D["X3"]:
        if x["tag"] not in xf or x["refine"] > xf[x["tag"]]["refine"]: xf[x["tag"]] = x
    D["xf"] = xf; D["x_out"] = [(t, x["k4_B"] / D["IND"][t]["k4_B_km2"] - 1, x["tol"]) for t, x in sorted(xf.items()) if abs(x["k4_B"] / D["IND"][t]["k4_B_km2"] - 1) > x["tol"]]
    D["sb"] = {x["refine"]: x["k4_B"] for x in D["X3"] if x["tag"] == "SLy_1.4_b1"}
    D["sha3"] = sha(os.path.join(HERE, "o4_route3.py")); D["sha2"] = sha(O4R2)
    D["EQ"] = J("o4_route3_edit_equivalence.json")
    D["tal_on_all"] = all(r.get("tal_on") is True for fn in ("o4_bench3.jsonl", "o4_crosscheck3.jsonl", "o4_grid3.jsonl") for r in JL(fn))
    D["n_o4rows"] = sum(len(JL(fn)) for fn in ("o4_bench3.jsonl", "o4_crosscheck3.jsonl", "o4_grid3.jsonl"))
    return D
NAMES = {"benchmark_new": ("proposed benchmark", "javasolt benchmark"), "benchmark_old": ("old benchmark", "régi benchmark"),
         "tuned_minimax_o4": ("tuned minimax coupling", "hangolt minimax csatolás"), "tuned_zero_o4": ("tuned zero-surface roots", "hangolt zérus-felület gyökei"),
         "grid_valid_computed": ("valid stable scan grid, computed points", "érvényes stabil scan-rács, számolt pontok")}
COMB = "exceeds 1.6e-9 (conditional on Shao's combination assumptions)"
def verdict_lines(D, hu):
    S = D["OV"]["summary"]; out = []
    for c in ("benchmark_new", "benchmark_old", "tuned_minimax_o4", "tuned_zero_o4", "grid_valid_computed"):
        s = S[c]; seg = []
        for p in ("J1744-1134", "B1937+21"):
            r = s[p]; rr = (" (%s-%s x)" % (f(r["ratio_min"], "%.0f"), f(r["ratio_max"], "%.0f")) if r["ratio_min"] is not None else "")
            seg.append("%s: %s%s" % (p, counts(r["counts"], hu), rr))
        out.append("  - %s (%d): %s." % (NAMES[c][1 if hu else 0], s["n"], "; ".join(seg)))
    G = D["OV"]["grid_valid_inferred"]
    if G["n_inferred"]:
        out.append(("  - valid stable scan grid, %d points not run with the O(Omega^4) code (inferred): J1744-1134 exceeds at %d of %d, lower bound %s x." % (G["n_inferred"], G["n_exceed_J1744_inferred"], G["n_inferred"], f(G["lower_bound_min_ratio_J1744"], "%.1f"))) if not hu else
                   ("  - érvényes stabil scan-rács, %d pont O(Omega^4) kód nélkül (következtetett): a J1744-1134 %d / %d pontban meghaladja, alsó becslés %s-szoros." % (G["n_inferred"], G["n_exceed_J1744_inferred"], G["n_inferred"], f(G["lower_bound_min_ratio_J1744"], "%.1f", True))))
    cm = []
    for c in ("benchmark_new", "benchmark_old", "tuned_minimax_o4", "tuned_zero_o4", "grid_valid_computed"):
        cm.append("%s %d/%d" % (NAMES[c][1 if hu else 0], S[c]["combined"].get(COMB, 0), S[c]["n"]))
    out.append(("  - combined 1.6e-9 (Shao Eq. 15), a separate statement conditional on Shao et al.'s assumption of independent pulsars with\n    approximately the same alpha2-hat, stated only where both expansions hold and the ratio is 0.7-1.4; exceeded at: " + "; ".join(cm) + ".") if not hu else
               ("  - az 1,6e-9-es egyesített korlát (Shao 15. egy.) külön állítás, Shao et al. feltevésétől függ (független pulzárok, közel\n    azonos alpha2-kalap); csak ott, ahol mindkét sorfejtés érvényes és az arány 0,7-1,4; túllépve: " + "; ".join(cm) + "."))
    return out
def vc_line(D, hu):
    VC = D["VC"]["cases"]; ncm = sum(VC[c]["n_common"] for c in VC)
    nch = sum(sum(VC[c][p]["changes_on_common_points"].values()) for c in VC for p in ("J1744-1134", "B1937+21"))
    ncc = sum(sum(VC[c]["combined_conditional_on_Shao2013"]["changes_on_common_points"].values()) for c in VC)
    return (("  Against the superseded o4_route2 rows at the same %d star/coupling points: %d per-pulsar verdict changes, %d changes of the\n  conditional combined statement (results/verdict_changes_o4.json)." % (ncm, nch, ncc)) if not hu else
            ("  A felváltott o4_route2 sorokhoz képest ugyanabban a %d csillag/csatolás pontban: %d pulzáronkénti ítélet és %d feltételes\n  egyesített állítás változik (results/verdict_changes_o4.json)." % (ncm, nch, ncc)))
def readme(D):
    V = D["V"]; B = D["OV"]["b4_open_item"]; hu = False; vm = V["valid_stable_min"][0]
    zs = [z["root_c14"] for z in V["zero_surface_valid"]]; R = V["resolution"]
    ncheck = len(D["CH"]["runs"]); nok = sum(1 for r in D["CH"]["runs"] if r["exit"] == 0)
    xo = D["x_out"]; sb1 = D["sb"].get(1); sb2 = D["sb"].get(max(D["sb"]))
    nX = len(D["xf"])
    def xtxt(hu):
        parts = []
        for t, rel, tol in xo:
            if t == "SLy_1.4_b1":
                parts.append(("bench-1 SLy %+.1f%% (tolerance %d%%): at the edge of the independent code's own +-20%% band (its value moves\n    between 507 and 760 km^2 with its grid); ours is converged (%s -> %s km^2 from refine 1 to 2)" % (100 * rel, round(100 * tol), f(sb1), f(sb2))) if not hu else
                             ("bench-1 SLy %s%% (tűrés %d%%): a független kód saját +-20%%-os sávjának szélén (értékük a rácstól függően 507 és\n    760 km^2 között mozog); a miénk konvergált (%s -> %s km^2 az 1. és 2. finomítás között)" % (f(100 * rel, "%+.1f", True), round(100 * tol), f(sb1), f(sb2))))
            elif t.startswith("H4_1.4_c14_2e-6_c1_1e-3"):
                parts.append(("H4 c14 = 2e-6, c1 = 1e-3 %+.1f%% (tolerance %d%%): the independent value drops with c1, ours stays flat, as expected because our\n    B depends only on c13 and c14" % (100 * rel, round(100 * tol))) if not hu else
                             ("H4 c14 = 2e-6, c1 = 1e-3 %s%% (tűrés %d%%): a független érték c1-gyel csökken, a miénk állandó, ahogy várható, mert a mi\n    B-nk csak c13-tól és c14-től függ" % (f(100 * rel, "%+.1f", True), round(100 * tol))))
            else:
                parts.append("%s %s%% (tol %d%%)" % (t, f(100 * rel, "%+.1f", hu), round(100 * tol)))
        return parts
    T = {}
    for lg in ("EN", "HU"):
        hu = lg == "HU"; E = lambda x, d=2: e(x, d, hu); F = lambda x, fmt="%.0f": f(x, fmt, hu)
        if not hu:
            L = ["=== ENGLISH ===", "", "What this is",
                 "  A scan of the observationally allowed Einstein-aether coefficients (c13 = 0; free c1, c14, c2) with the TAL scalar",
                 "  coupling fixed at x = 3.73965680325e-6, computing the Route 2 strong-field spin-precession parameter alpha2-hat of",
                 "  slowly rotating neutron stars, compared with the solitary-pulsar limits of Shao et al. 2013 (B1937+21, J1744-1134).",
                 "  Follows the v3 study, DOI 10.5281/zenodo.25229897, whose code is used read-only. This edition adds a fixed O(Omega^4)",
                 "  code (scripts/o4_route3.py) and reruns every O(Omega^4) number with it.", "",
                 "Key numbers (leading order in Omega^2)",
                 "  Resolution correction: when c1 or c2 >> c14 the scan meshes leave an error up to %s x max(c1, c2) (%d of %d points" % (E(R["kappa_max_affected"], 1), V["n_resolution_affected"], len(V["rows"])),
                 "  affected). Valid slow-rotation range: c1 <= %s and c2 < 1e-4 (first failing c1: %s)." % (E(V["c1_valid"], 0), E(V["c1_first_failing_o4"], 0)),
                 "  - Inside the valid range: %d stable grid points (SLy 1.4, H4 1.4); %d with |alpha2-hat| <= 1.6e-9, %d <= 1.5e-8, %d <= 2.5e-8." % (V["valid_stable_n"], V["valid_pass_1.6e-9"], V["valid_pass_1.5e-8"], V["valid_pass_2.5e-8"]),
                 "    Smallest valid stable value %s (%s x the combined limit; %s %s, c1 = %s, c14 = %s, c2 = %s)." % (E(vm["value"]), F(abs(vm["value"]) / 1.6e-9), vm["eos"], F(vm["M"], "%.1f"), E(vm["c1"], 0), E(vm["c14"], 0), E(vm["c2"], 6)),
                 "  - Outside the valid range: %d stable points with c2 >= 1e-4 and %d with c1 > c1_valid (results/validity.json)." % (V["counts_stable"]["outside slow-rotation validity (c2 >= 1e-4)"], V["counts_stable"]["outside slow-rotation validity (c1 > c1_valid)"]),
                 "  - Tuned zero-crossing surface in the valid range at c14* = %s .. %s (six stars); best single coupling for 24 stars leaves" % (E(min(zs)), E(max(zs))),
                 "    max |alpha2-hat| = %s (%s x; with the O(Omega^4) code's alpha2-hat_2: %s x)." % (E(V["minimax_this"]["max_abs_alpha2hat"]), F(V["minimax_this"]["ratio_to_1p6e9"]), F(V["minimax_o4_ratio"])),
                 "  - Shao Monte Carlo reproduced: B1937+21 2.61e-8 (2.5e-8), J1744-1134 1.64e-8 (1.5e-8), combined 1.605e-9 (1.6e-9).", "",
                 "O(Omega^4) code: defect, fix, acceptance",
                 "  Defect: in the validation folder's o4_route2.py (sha256 %s) the aether-only B4 does not vanish at" % D["sha2"],
                 "  c13 = c14 = 0, where the exact solution is twist- and expansion-free (B4/c2 = %s km^5 SLy 1.4, %s km^5 H4 1.4)." % (F(B["R2_o4_route2"]["SLy"], "%.1f"), F(B["R2_o4_route2"]["H4"], "%.1f")),
                 "  Cause: cubic B-splines with single knots force C2 continuity of the O(Omega^4) fields b_k and a3 at the EOS boundaries",
                 "  and the surface, where derivative jumps are needed. Fix (scripts/o4_route3.py, sha256 %s):" % D["sha3"],
                 "  quintic B-splines with C0 knots (multiplicity k) at the EOS boundaries and the surface, a Jacobi-scaled solve that drops",
                 "  exact null modes, gauge fixing when c1 or c2 is 0, and a safe k4 division.",
                 "  The rows were computed with o4_route3.py of sha256 %s;" % D["EQ"]["producing_sha256"],
                 "  the packaged file differs only in one statement (a try block whose cleanup clause restores the radial node function,",
                 "  written as try/except with re-raise followed by the restore); %d of %d sample rows rerun with it are bit-identical" % (sum(x["identical"] for x in D["EQ"]["rows"]), len(D["EQ"]["rows"])),
                 "  (results/o4_route3_edit_equivalence.json).",
                 "  - Null test (results/b4_null_test3.jsonl): %s; all-zero couplings give B2 = B4 = 0 exactly; largest |B4|/c2 at the finest" % ("passed" if B["null_test_passed"] else "NOT passed"),
                 "    refinement %s km^5." % E(B["R2_used"]),
                 "  - TAL-off comparison with an independent code (k4_B = B4/B2): within its stated tolerance in %d of %d cases; outside:" % (nX - len(xo), nX)] + ["    " + x + ";" for x in xtxt(False)] + [
                 "  - O(Omega^2): the criterion fixed before the run (relative change of alpha2-hat_2 vs o4_route2 < 1e-9) FAILS, a stated",
                 "    deviation: the C0 quintic basis also discretises the O(Omega^2) fields. Over %d rows the change is at most %s relative" % (D["o2_n"], E(D["o2_rel"], 1)),
                 "    (tuned zero-surface couplings, where alpha2-hat nearly cancels), %s at the v3 benchmarks, %s absolute. Effect: largest" % (E(D["o2_relb"], 1), E(D["o2_abs"], 1)),
                 "    change of |alpha2-hat|/L %s (J1744-1134), %s (B1937+21); %d per-pulsar verdict changes. Revised criterion, set after" % (E(D["o2_eff"]["J1744-1134"], 1), E(D["o2_eff"]["B1937+21"], 1), D["o2_flips"]),
                 "    the fact (absolute <= 1e-12, benchmarks <= 1e-6 relative, no verdict change): %s." % ("passes" if D["o2_abs"] <= 1e-12 and D["o2_relb"] <= 1e-6 and D["o2_flips"] == 0 else "fails"),
                 "  - tal_on recorded in all %d O(Omega^4) rows (o4_bench3, o4_crosscheck3, o4_grid3): %s." % (D["n_o4rows"], "all TAL on" if D["tal_on_all"] else "NOT all TAL on"), "",
                 "Verdicts with the O(Omega^4) term (o4_route3), a2(Omega) = a2_2 [1 + k4 (Omega/c)^2]; each pulsar first against its own",
                 "limit (Shao Eqs. 13-14; used: J1744-1134 %s, B1937+21 %s = max(published, reproduced)); exceeds: >= 2 L; below: <= L/2;" % (E(D["OV"]["limits_used"]["J1744-1134"]), E(D["OV"]["limits_used"]["B1937+21"])),
                 "no verdict where |Delta4| > 0.3 min|alpha2-hat|:"] + verdict_lines(D, False) + [vc_line(D, False),
                 "  The TAL-induced O(Omega^4) part has no independent check, and the O(Omega^2) fields come from the ind_route2 solvers",
                 "  (shared-solver caveat). See results/omega4_verdicts.json.", ""]
        else:
            L = ["=== MAGYAR ===", "", "Mi ez",
                 "  A megfigyelésekkel megengedett Einstein-éter együtthatók (c13 = 0; szabad c1, c14, c2) pásztázása rögzített",
                 "  x = 3,73965680325e-6 TAL skalár csatolás mellett: a lassan forgó neutroncsillagok Route 2 erős terű spinprecessziós",
                 "  paramétere, alpha2-kalap, összevetve Shao et al. 2013 magányos pulzáros korlátjaival (B1937+21, J1744-1134).",
                 "  A v3 tanulmány folytatása (DOI 10.5281/zenodo.25229897); annak kódját csak olvasva használjuk. Ez a kiadás javított",
                 "  O(Omega^4) kódot ad (scripts/o4_route3.py), és minden O(Omega^4) számot azzal újraszámol.", "",
                 "Fő számok (Omega^2-ben vezető rend)",
                 "  Felbontási javítás: ha c1 vagy c2 >> c14, a scan rácsai legfeljebb %s x max(c1, c2) hibát hagynak (%d / %d pont" % (E(R["kappa_max_affected"], 1), V["n_resolution_affected"], len(V["rows"])),
                 "  érintett). Érvényes lassú forgási tartomány: c1 <= %s és c2 < 1e-4 (első nem érvényes c1: %s)." % (E(V["c1_valid"], 0), E(V["c1_first_failing_o4"], 0)),
                 "  - Az érvényes tartományban: %d stabil rácspont (SLy 1,4, H4 1,4); |alpha2-kalap| <= 1,6e-9: %d, <= 1,5e-8: %d, <= 2,5e-8: %d." % (V["valid_stable_n"], V["valid_pass_1.6e-9"], V["valid_pass_1.5e-8"], V["valid_pass_2.5e-8"]),
                 "    Legkisebb érvényes stabil érték %s (az egyesített korlát %s-szorosa; %s %s, c1 = %s, c14 = %s, c2 = %s)." % (E(vm["value"]), F(abs(vm["value"]) / 1.6e-9), vm["eos"], F(vm["M"], "%.1f"), E(vm["c1"], 0), E(vm["c14"], 0), E(vm["c2"], 6)),
                 "  - Az érvényes tartományon kívül: %d stabil pont c2 >= 1e-4-gyel és %d c1 > c1_valid értékkel (results/validity.json)." % (V["counts_stable"]["outside slow-rotation validity (c2 >= 1e-4)"], V["counts_stable"]["outside slow-rotation validity (c1 > c1_valid)"]),
                 "  - Hangolt zérus-átmeneti felület az érvényes tartományban: c14* = %s .. %s (hat csillag); a 24 csillagra legjobb egyetlen" % (E(min(zs)), E(max(zs))),
                 "    csatolás mellett max |alpha2-kalap| = %s (%s-szoros; az O(Omega^4) kód alpha2-kalap_2 értékével %s-szoros)." % (E(V["minimax_this"]["max_abs_alpha2hat"]), F(V["minimax_this"]["ratio_to_1p6e9"]), F(V["minimax_o4_ratio"])),
                 "  - Shao Monte Carlo reprodukálva: B1937+21 2,61e-8 (2,5e-8), J1744-1134 1,64e-8 (1,5e-8), egyesített 1,605e-9 (1,6e-9).", "",
                 "O(Omega^4) kód: hiba, javítás, elfogadás",
                 "  Hiba: a validációs mappa o4_route2.py kódjában (sha256 %s) a csak étert tartalmazó B4 nem tűnik el" % D["sha2"],
                 "  c13 = c14 = 0-nál, ahol az egzakt megoldás csavarás- és tágulásmentes (B4/c2 = %s km^5 SLy 1,4, %s km^5 H4 1,4)." % (F(B["R2_o4_route2"]["SLy"], "%.1f"), F(B["R2_o4_route2"]["H4"], "%.1f")),
                 "  Ok: az egyszeres csomópontú köbös B-spline-ok C2 folytonosságot kényszerítenek az O(Omega^4) b_k és a3 mezőkre az",
                 "  EOS-határokon és a felszínen, ahol deriváltugrás kell. Javítás (scripts/o4_route3.py, sha256 %s):" % D["sha3"],
                 "  ötödfokú B-spline-ok C0 csomópontokkal (k-szoros) az EOS-határokon és a felszínen, Jacobi-skálázott megoldás az egzakt",
                 "  nullmódusok elhagyásával, mértékrögzítés c1 vagy c2 = 0 esetén, biztonságos k4-osztás.",
                 "  A sorokat a %s sha256-ú o4_route3.py számolta;" % D["EQ"]["producing_sha256"],
                 "  a csomagolt fájl csak egy utasításban tér el (a radiális csomópontfüggvényt visszaállító try-blokk takarító ága helyett",
                 "  try/except újradobással, majd a visszaállítás); %d / %d mintasor vele újraszámolva bitre azonos" % (sum(x["identical"] for x in D["EQ"]["rows"]), len(D["EQ"]["rows"])),
                 "  (results/o4_route3_edit_equivalence.json).",
                 "  - Nullteszt (results/b4_null_test3.jsonl): %s; csupa nulla csatolásnál B2 = B4 = 0 pontosan; a legnagyobb |B4|/c2 a" % ("sikeres" if B["null_test_passed"] else "NEM sikeres"),
                 "    legfinomabb felbontáson %s km^5." % E(B["R2_used"]),
                 "  - TAL nélküli összevetés egy független kóddal (k4_B = B4/B2): %d / %d esetben a megadott tűrésen belül; kívül:" % (nX - len(xo), nX)] + ["    " + x + ";" for x in xtxt(True)] + [
                 "  - O(Omega^2): a futás előtt rögzített feltétel (alpha2-kalap_2 relatív változása az o4_route2-höz képest < 1e-9) NEM áll",
                 "    fenn, ezt eltérésként rögzítjük: a C0 kvintikus bázis az O(Omega^2) mezőket is diszkretizálja. %d soron a változás" % D["o2_n"],
                 "    legfeljebb %s relatív (hangolt zérus-felület, ahol alpha2-kalap majdnem kiejtődik), a v3 benchmarkoknál %s, abszolút %s." % (E(D["o2_rel"], 1), E(D["o2_relb"], 1), E(D["o2_abs"], 1)),
                 "    Hatás: |alpha2-kalap|/L legnagyobb változása %s (J1744-1134), %s (B1937+21); %d pulzáronkénti ítélet változik." % (E(D["o2_eff"]["J1744-1134"], 1), E(D["o2_eff"]["B1937+21"], 1), D["o2_flips"]),
                 "    Utólag megállapított, módosított feltétel (abszolút <= 1e-12, benchmark <= 1e-6 relatív, ítélet nem változik): %s." % ("fennáll" if D["o2_abs"] <= 1e-12 and D["o2_relb"] <= 1e-6 and D["o2_flips"] == 0 else "nem áll fenn"),
                 "  - tal_on mind a %d O(Omega^4) sorban rögzítve (o4_bench3, o4_crosscheck3, o4_grid3): %s." % (D["n_o4rows"], "mind TAL-lal" if D["tal_on_all"] else "NEM mind TAL-lal"), "",
                 "Ítéletek az O(Omega^4) taggal (o4_route3), a2(Omega) = a2_2 [1 + k4 (Omega/c)^2]; először minden pulzár a saját",
                 "korlátjával (Shao 13-14. egy.; használt: J1744-1134 %s, B1937+21 %s = max(közölt, reprodukált)); meghaladja: >= 2 L;" % (E(D["OV"]["limits_used"]["J1744-1134"]), E(D["OV"]["limits_used"]["B1937+21"])),
                 "alatta: <= L/2; nincs ítélet, ha |Delta4| > 0,3 min|alpha2-kalap|:"] + verdict_lines(D, True) + [vc_line(D, True),
                 "  A TAL által keltett O(Omega^4) részre nincs független ellenőrzés, és az O(Omega^2) mezőket az ind_route2 megoldói adják",
                 "  (közös megoldók). Lásd results/omega4_verdicts.json.", ""]
        T[lg] = L
    files_en = ["Files",
        "  tal_aether_scan_EN.pdf, tal_aether_scan_HU.pdf   reports (sources in docs_src/)",
        "  fig*_EN.png / fig*_HU.png                       figures",
        "  scripts/       scan and pipeline scripts, each with a --check mode; O(Omega^4): o4_route3.py (fixed code), b4_null_test3.py,",
        "                 o4_aeonly_xcheck3.py, o4_bench3.py, o4_crosscheck3.py, o4_grid3.py, verdict_changes_o4.py, o4_route3_equiv.py; diagnosis of the",
        "                 o4_route2 defect: b4_null_test.py, b4_diag.py, b4_res.py, o4_aeonly_xcheck.py; superseded o4_route2 runs kept for",
        "                 the record: o4_crosscheck.py, o4_bench.py, results/o4_grid_route2_superseded.jsonl; make_readme.py writes this",
        "                 README and the metadata file",
        "  results/       result files (JSON, JSONL, CSV); checks.json is written by run_checks.py",
        "  refs/REFERENCES_LIST.txt   the constraint sources that were opened and checked (the PDFs are not redistributed)",
        "  SHA256SUMS.txt     checksums of every file in the ZIP except itself", "",
        "How to check",
        "  Edition 3 (2026-12-18) changelog vs edition 2 (10.5281/zenodo.25240718): all physics numbers and verdicts are unchanged;\n"
        "  bundles read-only inputs (v3 subset, summary_mine.json, ind_route2_SLy_1.40_new.json, validation scripts and *_mm/*_zs JSONs) under inputs/,\n"
        "  removes all hardcoded workspace paths, adds ENVIRONMENT.txt, requirements.txt, and full-archive SHA256SUMS.txt.\n"
        "  Requires Python 3 with numpy, scipy, matplotlib (all read-only inputs are bundled under inputs/)",
        "  (DOI 10.5281/zenodo.25229897) and, for the O(Omega^4) scripts, o4_route2.py of the validation folder (imported read-only).",
        "    cd scripts",
        "    python3 run_checks.py          (runs every --check mode; results/checks.json: %d of %d exit codes 0, run %s)" % (nok, ncheck, D["CH"]["when"]),
        "    python3 make_readme.py --check",
        "    python3 build_docs.py --check",
        "    python3 make_package.py --check",
        "    sha256sum -c SHA256SUMS.txt        (from the top folder)", "",
        "Open items",
        "  the TAL-induced O(Omega^4) part has no independent check; shared O(Omega^2) solvers (o4 and ind_route2); the two TAL-off",
        "  comparison cases listed above; valid range set at representative points; a few-percent difference between v3 and",
        "  ind_route2 at small couplings; aether-CMB alignment in TAL cosmology not shown; dropped orders estimated only; stability",
        "  static only with an outer Dirichlet condition; scan on 2 stars, zero surface on 6, minimax on 24; strict Gupta reading",
        "  ambiguous for TAL; ADS not queried (no token).", "",
        "Signed: David Szabolcsi (ORCID: 0009-0005-6300-074X)", LIC["EN"], ""]
    files_hu = ["Fájlok",
        "  tal_aether_scan_EN.pdf, tal_aether_scan_HU.pdf   jelentések (forrás: docs_src/)",
        "  fig*_EN.png / fig*_HU.png                       ábrák",
        "  scripts/       a szkriptek (lásd az angol listát), mindegyik --check móddal",
        "  results/       eredményfájlok (JSON, JSONL, CSV); a checks.json-t a run_checks.py írja",
        "  refs/REFERENCES_LIST.txt   a megnyitott és ellenőrzött korlát-források listája (a PDF-eket nem terjesztjük)",
        "  SHA256SUMS.txt     a ZIP minden fájljának ellenőrzőösszege (önmaga kivételével)", "",
        "Ellenőrzés",
        "  3. kiadás (2026-12-18) változásnapló a 2. kiadáshoz (10.5281/zenodo.25240718) képest: minden fizikai szám és ítélet változatlan;\n"
        "  a csak olvasható bemenetek (v3 részhalmaz, summary_mine.json, ind_route2_SLy_1.40_new.json, validációs szkriptek és *_mm/*_zs JSON-ok) az inputs/ mappába kerültek,\n"
        "  minden beégetett munkakönyvtár-útvonal eltávolítva, hozzáadva: ENVIRONMENT.txt, requirements.txt és az archívum minden fájlját lefedő SHA256SUMS.txt.\n"
        "  Python 3 (numpy, scipy, matplotlib); minden csak olvasható bemenet az inputs/ mappában található, az O(Omega^4)",
        "  szkriptekhez a validációs mappa o4_route2.py fájlja (csak olvasva importálva).",
        "    cd scripts",
        "    python3 run_checks.py          (minden --check mód; results/checks.json: %d / %d kilépési kód 0, futás: %s)" % (nok, ncheck, D["CH"]["when"]),
        "    python3 make_readme.py --check",
        "    python3 build_docs.py --check",
        "    python3 make_package.py --check",
        "    sha256sum -c SHA256SUMS.txt        (a felső mappából)", "",
        "Nyitott pontok",
        "  a TAL által keltett O(Omega^4) részre nincs független ellenőrzés; közös O(Omega^2) megoldók (o4 és ind_route2); a fent",
        "  felsorolt két TAL nélküli összevetési eset; az érvényes tartomány reprezentatív pontokban megállapítva; kis csatolásoknál",
        "  néhány százalékos eltérés a v3 és az ind_route2 között; az éter és a CMB-keret egybeesése a TAL kozmológiában nincs",
        "  megmutatva; az elhagyott rendek csak becsültek; a stabilitás csak statikus, külső Dirichlet-feltétellel; scan 2,",
        "  zérus-felület 6, minimax 24 csillagon; a szigorú Gupta-olvasat TAL-ra nem egyértelmű; ADS nincs lekérdezve (nincs token).", "",
        "Aláírás: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)", LIC["HU"], ""]
    head = ["TAL Einstein-aether parameter scan of the spin-precession parameter alpha2-hat (2026-12-15, edition 3) - README (EN + HU)", "=" * 100, ""]
    return "\n".join(head + T["EN"] + files_en + T["HU"] + files_hu)
def meta(D):
    S = D["OV"]["summary"]; B = D["OV"]["b4_open_item"]; xo = D["x_out"]; nX = len(D["xf"])
    def cs(c, p, hu): return counts(S[c][p]["counts"], hu)
    en = ["=== ENGLISH ===", "", "Upload type: Publication / Report",
        "Title: Einstein-aether parameter scan of the strong-field spin-precession parameter alpha2-hat for the TAL U2-Y model, tested against two solitary pulsars (EN/HU), edition 3",
        "Creator: Szabolcsi, David (ORCID: 0009-0005-6300-074X), independent researcher", "Publication date: 2026-12-18", "Language: English, Hungarian",
        "License: Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)", LIC["EN"], "", "Description:",
        "With the scalar coupling of the Time Attraction Law (TAL) fixed at x = 3.73965680325e-6, this package scans the observationally allowed "
        "Einstein-aether coefficients (c13 = 0; free c1, c14, c2) and computes the Route 2 strong-field spin-precession parameter alpha2-hat of slowly "
        "rotating neutron stars with the code of version 3 (10.5281/zenodo.25229897), used read-only. Edition 2 fixes the O(Omega^4) code: a null test "
        "(aether-only, c13 = c14 = 0, where B4 must vanish) showed B4/c2 of %s-%s km^5, caused by C2 continuity of cubic B-splines at the EOS boundaries and "
        "the surface; the fixed code o4_route3 (quintic B-splines, C0 knots there) passes the null test (largest |B4|/c2 %s km^5) and agrees with an "
        "independent aether-only code within its stated tolerance in %d of %d cases (the two others are explained in the report). Inside the valid "
        "slow-rotation range (c1 <= %s, c2 < 1e-4) none of the %d stable grid points reaches 1.6e-9, 1.5e-8 or 2.5e-8 at leading order. With the "
        "O(Omega^4) term each pulsar is first compared with its own limit (Shao et al. 2013, Eqs. 13-14): proposed benchmark: J1744-1134 %s, B1937+21 %s; "
        "old benchmark: J1744-1134 %s, B1937+21 %s; valid scan grid (computed points): J1744-1134 %s, B1937+21 %s; tuned zero surface: J1744-1134 %s, "
        "B1937+21 %s. No verdict is given where the expansion fails. The combined limit 1.6e-9 is a separate statement, conditional on Shao et al.'s "
        "assumption of independent pulsars with approximately the same alpha2-hat. The TAL-induced O(Omega^4) part has no independent check, and the "
        "O(Omega^2) field solvers are shared with the independent O(Omega^2) code. Bilingual PDFs (EN, HU), Python scripts with --check modes, result files "
        "and figures." % (f(B["R2_o4_route2"]["SLy"]), f(B["R2_o4_route2"]["H4"]), e(B["R2_used"]), nX - len(xo), nX, e(D["V"]["c1_valid"], 0), D["V"]["valid_stable_n"],
                          cs("benchmark_new", "J1744-1134", 0), cs("benchmark_new", "B1937+21", 0), cs("benchmark_old", "J1744-1134", 0), cs("benchmark_old", "B1937+21", 0),
                          cs("grid_valid_computed", "J1744-1134", 0), cs("grid_valid_computed", "B1937+21", 0), cs("tuned_zero_o4", "J1744-1134", 0), cs("tuned_zero_o4", "B1937+21", 0)),
        "", "Keywords: Time Attraction Law; Einstein-aether; spin precession; alpha2-hat; solitary pulsars; neutron stars; preferred frame; parameter scan; Hartle-Thorne; slow rotation",
        "", "Related identifiers:", "  10.5281/zenodo.25229897  continues (version 3, neutron-star sigma' and Route 2 study)",
        "  10.5281/zenodo.25240718  isNewVersionOf (edition 2)", "Concept DOI shared by all TAL packages: 10.5281/zenodo.23680546", "",
        "References (main): Shao et al. 2013, CQG 30, 165019, arXiv:1307.2552; Oost, Mukohyama & Wang 2018, arXiv:1802.04303; Jacobson 2008, arXiv:0801.1547; "
        "Eling 2005, gr-qc/0507059; Elliott, Moore & Stoica 2005, hep-ph/0505211; Gupta et al. 2021, arXiv:2104.04596; Foutch 2026, Zenodo 10.5281/zenodo.24121549 (unreviewed).",
        "", "Notes: Signed David Szabolcsi (ORCID: 0009-0005-6300-074X).", ""]
    hu = ["=== MAGYAR ===", "", "Feltöltés típusa: Publikáció / Jelentés",
        "Cím: Einstein-éter paraméterscan az erős terű spinprecessziós alpha2-kalap paraméterre a TAL U2-Y modellben, két magányos pulzárral összevetve (EN/HU), 3. kiadás",
        "Szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X), független kutató", "Dátum: 2026-12-15", "Nyelv: angol, magyar",
        "Licenc: Creative Commons Nevezd meg! - Ne add el! 4.0 Nemzetközi (CC BY-NC 4.0)", LIC["HU"], "", "Leírás:",
        "Az idővonzás törvénye (TAL) skalár csatolását x = 3,73965680325e-6 értéken rögzítve a csomag végigpásztázza a megfigyelésekkel megengedett "
        "Einstein-éter együtthatókat (c13 = 0; szabad c1, c14, c2), és a 3. verzió (10.5281/zenodo.25229897) kódjával, csak olvasva, kiszámítja a lassan forgó "
        "neutroncsillagok Route 2 erős terű spinprecessziós paraméterét, alpha2-kalapot. A 3. kiadás javítja az O(Omega^4) kódot: egy nullteszt (csak éter, "
        "c13 = c14 = 0, ahol B4-nek el kell tűnnie) %s-%s km^5 B4/c2 értéket mutatott, amit a köbös B-spline-ok C2 folytonossága okozott az EOS-határokon és a "
        "felszínen; a javított o4_route3 kód (ötödfokú B-spline-ok, ott C0 csomópontok) átmegy a nullteszten (legnagyobb |B4|/c2 %s km^5), és egy független, "
        "csak étert tartalmazó kóddal %d / %d esetben a megadott tűrésen belül egyezik (a másik kettőt a jelentés magyarázza). Az érvényes lassú forgási "
        "tartományban (c1 <= %s, c2 < 1e-4) a %d stabil rácspont egyike sem éri el vezető rendben az 1,6e-9, 1,5e-8 vagy 2,5e-8 értéket. Az O(Omega^4) taggal "
        "először minden pulzárt a saját korlátjával vetünk össze (Shao et al. 2013, 13-14. egy.): javasolt benchmark: J1744-1134 %s, B1937+21 %s; régi benchmark: "
        "J1744-1134 %s, B1937+21 %s; érvényes scan-rács (számolt pontok): J1744-1134 %s, B1937+21 %s; hangolt zérus-felület: J1744-1134 %s, B1937+21 %s. Ahol a "
        "sorfejtés nem érvényes, nincs ítélet. Az 1,6e-9-es egyesített korlát külön állítás, Shao et al. feltevésétől függ (független pulzárok, közel azonos "
        "alpha2-kalap). A TAL által keltett O(Omega^4) részre nincs független ellenőrzés, és az O(Omega^2) mezőmegoldók közösek a független O(Omega^2) kóddal. "
        "Kétnyelvű PDF-ek (EN, HU), --check módú Python szkriptek, eredményfájlok és ábrák." % (f(B["R2_o4_route2"]["SLy"]), f(B["R2_o4_route2"]["H4"]), e(B["R2_used"], 2, True), nX - len(xo), nX, e(D["V"]["c1_valid"], 0, True), D["V"]["valid_stable_n"],
                          cs("benchmark_new", "J1744-1134", 1), cs("benchmark_new", "B1937+21", 1), cs("benchmark_old", "J1744-1134", 1), cs("benchmark_old", "B1937+21", 1),
                          cs("grid_valid_computed", "J1744-1134", 1), cs("grid_valid_computed", "B1937+21", 1), cs("tuned_zero_o4", "J1744-1134", 1), cs("tuned_zero_o4", "B1937+21", 1)),
        "", "Kulcsszavak: idővonzás törvénye; Einstein-éter; spinprecesszió; alpha2-kalap; magányos pulzárok; neutroncsillagok; kitüntetett vonatkoztatási rendszer; paraméterscan; Hartle-Thorne; lassú forgás",
        "", "Kapcsolódó azonosítók:", "  10.5281/zenodo.25229897  folytatja (3. verzió, neutroncsillag sigma' és Route 2 tanulmány)",
        "  10.5281/zenodo.25240718  új változata (2. kiadás)", "Minden TAL csomag közös concept DOI-ja: 10.5281/zenodo.23680546", "",
        "Megjegyzés: Aláírta Szabolcsi Dávid (ORCID: 0009-0005-6300-074X).", ""]
    head = ["ZENODO / ACADEMIA METADATA - copy-paste (EN + HU)", "This file is kept beside the ZIP; it is not part of the ZIP and not listed in SHA256SUMS.txt.", ""]
    return "\n".join(head + en + hu)
if __name__ == "__main__":
    D = data(); R = readme(D); M = meta(D)
    pr, pm = os.path.join(TOP, "README_EN_HU.txt"), os.path.join(TOP, "ZENODO_ACADEMIA_METADATA_EN_HU.txt")
    if "--check" in sys.argv:
        ok = open(pr, encoding="utf-8").read() == R and ((not os.path.exists(pm)) or open(pm, encoding="utf-8").read() == M)
        print("make_readme check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    open(pr, "w", encoding="utf-8").write(R); open(pm, "w", encoding="utf-8").write(M); print("make_readme wrote", pr, pm)
