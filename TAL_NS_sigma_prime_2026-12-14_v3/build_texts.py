#!/usr/bin/env python3
# Writes README_EN_HU.txt, LICENSE_NOTICE.txt, INPUT_SOURCES.txt, test_table_v3.csv, SHA256SUMS and the ZIP, and - beside the ZIP, not inside it
# and not in SHA256SUMS - ZENODO_ACADEMIA_METADATA_EN_HU.txt. Version 3. All numbers are read from the result files (v3_docs.py collects them).
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
# Usage: python3 build_texts.py            (writes the files and the ZIP)
#        python3 build_texts.py --check    (verifies SHA256SUMS against the files and the ZIP listing against FILES)
import csv, hashlib, json, os, sys, textwrap, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import v3_docs as V3
ZIPNAME = "TAL_NS_sigma_prime_2026-12-14_v3_EN_HU.zip"; META = "ZENODO_ACADEMIA_METADATA_EN_HU.txt"; PREFIX = "TAL_NS_sigma_prime_2026-12-14_v3/"
LIC_EN = "\u00a9 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) \u00b7 License: CC BY-NC 4.0 International \u2014 Commercial use only with the author's permission."
LIC_HU = "\u00a9 2026 Szabolcsi D\u00e1vid (ORCID: 0009-0005-6300-074X) \u00b7 Licenc: CC BY-NC 4.0 International \u2014 Kereskedelmi hasznos\u00edt\u00e1s kiz\u00e1r\u00f3lag a szerz\u0151 enged\u00e9ly\u00e9vel."
FIGS = ["fig1_sigma_prime", "fig2_validation", "fig3_methods", "fig4_eft_cutoff", "fig5_alpha2hat_scaling", "fig6_alpha2hat_region", "fig7_stability",
        "fig8_alpha2hat_coupled", "fig9_route2_tal", "fig10_route2_terms", "fig11_scalar_boost", "fig12_bench_sigma", "fig13_rescue_verdicts", "fig14_rescue_scans"]
FILES = ["tal_ns_sigma_prime_v3_EN.pdf", "tal_ns_sigma_prime_v3_HU.pdf", "tal_ns_sigma_prime_v3_EN.tex", "tal_ns_sigma_prime_v3_HU.tex",
         "README_EN_HU.txt", "LICENSE_NOTICE.txt", "INPUT_SOURCES.txt",
         "sigma_prime.py", "sp_core.py", "sp_fd.py", "sp_weak.py", "region_scan.py", "build_docs.py", "build_texts.py", "v3_docs.py",
         "sigma_prime_results.json", "sigma_prime_table.csv", "convergence.csv", "test_table_updated.csv", "test_table_v3.csv", "eft_cutoff_scan.csv",
         "validation_V1.json", "validation_V2.json", "validation_V4.json", "region_scan.json", "region_scan.csv"] + \
        ["%s_%s.png" % (f, l) for f in FIGS for l in ("EN", "HU")] + \
        ["gaps_2026-12-14/" + f for f in ("stab.py", "gaps_scan.py", "gaps_check.py", "bench_a1hat.py", "bench_compare.py", "c3_reading.py", "route2_tal.py", "figs_gaps.py",
         "stab_results.json", "cpl_c2_1e-06.json", "cpl_c2_2e-06.json", "cpl_c2_4e-06.json", "cpl_c2_1e-05.json", "cpl_c2_2.5e-05.json", "bench_results.json",
         "bench_rows.json", "bench_compare.json", "bench_compare.csv", "c3_reading_results.json", "route2_tal_results.json")] + \
        ["gaps_2026-12-14/%s_%s.png" % (f, l) for f in ("fig6_alpha2hat_region", "fig7_stability", "fig8_alpha2hat_coupled", "fig9_route2_tal") for l in ("EN", "HU")] + \
        ["route2_full/" + f for f in ("r2main.py", "r2run.py", "r2first.py", "r2checks.py", "r2f_sym.py", "r2f_sym_cache.pkl", "ht.py", "ht_sym.py", "ht_sym.pkl",
         "bench_pf.py", "scalar_boost.py", "corrected.py", "growth.py", "novelty_route2.py", "figs_v3.py",
         "r2full.json", "r2first.json", "r2checks.json", "bench_pf.json", "scalar_boost.json", "corrected.json", "corrected_table.csv", "growth.json", "novelty_route2.json")] + \
        ["logs/stab_conv.json", "logs/pf_vs_fem.json"] + \
        ["rescue_2026-12-14/" + f for f in ("RESCUE_RESULTS_EN_HU.md", "rescue.py", "rescue_core.py", "summarize.py", "figs.py", "novelty_search.py")] + \
        ["rescue_2026-12-14/results/%s.json" % f for f in ("admix", "base", "bcoup", "cancel", "galileon", "m1", "novelty_search", "novelty_search_superseded_author_field",
                                                          "quad", "saturation", "summary", "sun", "thin", "yukawa")] + \
        ["rescue_2026-12-14/figures/%s_%s.png" % (f, l) for f in ("fig1_mechanism_scans", "fig2_verdicts", "fig3_cancellation", "fig4_galileon_profile") for l in ("EN", "HU")] + \
        ["inputs/code/eosfam.py", "inputs/data/raw/eft_band_hebeler2013_from_prior_package.json", "inputs/results/truth_eos.json",
         "inputs/micro/ext_numbers.json", "inputs/micro/micro_action_numbers.json", "inputs/micro/ns_charges.csv",
         "inputs/micro/offshell_gate_numbers.json", "inputs/micro/test_table.csv"]
SOURCES = {"inputs/code/eosfam.py": "/workspace/tal_ns_gr_recovery_2026-12-12_r2/code/eosfam.py (EOS fits; identical in the GR recovery package r1 and r2)",
           "inputs/data/raw/eft_band_hebeler2013_from_prior_package.json": "/workspace/tal_ns_gr_recovery_2026-12-12_r2/data/eft_band_hebeler2013_from_prior_package.json",
           "inputs/results/truth_eos.json": "/workspace/tal_ns_gr_recovery_2026-12-12_r2/results/truth_eos.json",
           "inputs/micro/ext_numbers.json": "/workspace/tal_micro_action_2026-12-14/ext_numbers.json (micro-action package, 10.5281/zenodo.25198968)",
           "inputs/micro/micro_action_numbers.json": "/workspace/tal_micro_action_2026-12-14/micro_action_numbers.json (micro-action package, 10.5281/zenodo.25198968)",
           "inputs/micro/ns_charges.csv": "/workspace/tal_offshell_action_gate_2026-12-13/ns_charges.csv (off-shell gate, 10.5281/zenodo.25165325)",
           "inputs/micro/offshell_gate_numbers.json": "/workspace/tal_offshell_action_gate_2026-12-13/offshell_gate_numbers.json (off-shell gate, 10.5281/zenodo.25165325)",
           "inputs/micro/test_table.csv": "/workspace/tal_micro_action_2026-12-14/test_table.csv (micro-action package, 10.5281/zenodo.25198968)",
           "rescue_2026-12-14/": "/workspace/tal_alpha2_rescue_2026-12-14/ (rescue study; copied, path constant adapted, INSPIRE queries rerun with abstract fields)"}

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

def g(x, nd=3, hu=False):
    s = "%.*e" % (nd - 1, x)
    return s.replace(".", ",") if hu else s

def nums():
    N = json.load(open(os.path.join(HERE, "sigma_prime_results.json"), encoding="utf-8"))
    T2 = list(csv.DictReader(open(os.path.join(HERE, "test_table_updated.csv"), encoding="utf-8")))
    D = V3.data(); T = V3.update_tests(T2, D); verdict, sf, ff = V3.route2_verdict(D)
    cnt = {}
    for r in T:
        cnt[r["status"]] = cnt.get(r["status"], 0) + 1
    rows = D["full"]; cor = D["cor"]["rows"]; B = V3.BOUND
    k = dict(N=N, T=T, D=D, cnt=cnt, verdict=verdict, nass=N["n_sympy_assertions"], e=N["eft"])
    for b in ("new", "old"):
        rr = [q for q in rows if q["bench"] == b]
        k[b + "_self"] = (min(q["self"]["total"] for q in rr), max(q["self"]["total"] for q in rr))
        k[b + "_selff"] = (min(abs(q["self"]["total"]) for q in rr) / B, max(abs(q["self"]["total"]) for q in rr) / B)
        k[b + "_first"] = (min(q["first_total"] for q in rr), max(q["first_total"] for q in rr))
        k[b + "_ae"] = (min(q["aether_only_total"] for q in rr), max(q["aether_only_total"] for q in rr))
        for t in ("a", "b", "c"):
            k[b + "_" + t] = (min(q["self"][t] for q in rr), max(q["self"][t] for q in rr))
        k[b + "_ds"] = (min(q[b + "_dsigma_prime_scalar"] for q in cor), max(q[b + "_dsigma_prime_scalar"] for q in cor))
    k["sf"] = (min(sf), max(sf)); X = V3.crossings(rows, lambda q: q["first_total"])
    k["xn"] = len({e for e, _, _, _ in X}); k["xm"] = (min(m for _, _, m, _ in X), max(m for _, _, m, _ in X)) if X else None; k["xw"] = max([w for _, _, _, w in X] or [0])
    k["r1new"] = (min(q["new_a2hat_cpl"] for q in cor), max(q["new_a2hat_cpl"] for q in cor)); k["r1old"] = (min(q["old_a2hat_cpl"] for q in cor), max(q["old_a2hat_cpl"] for q in cor))
    k["r1ae"] = (min(q["new_a2hat_ae"] for q in cor), max(q["new_a2hat_ae"] for q in cor))
    k["orb"] = max(abs(q[x]) for q in cor for x in ("new_a2hat_cpl", "old_a2hat_cpl")) / V3.BORB
    k["sig"] = (min(q["new_sigma_ae"] for q in cor), max(q["new_sigma_ae"] for q in cor)); k["sigp"] = (min(q["new_sigma_prime_ae"] for q in cor), max(q["new_sigma_prime_ae"] for q in cor))
    gr = sorted([q for q in D["gr"] if q["kT"] == 1.0], key=lambda q: q["N"])[-1]; k["gr"] = gr
    k["a1sh"] = max(abs(q["d_alpha1hat"]) for q in D["cor"]["alpha1hat_shift"])
    return k

def counts(k, hu=False):
    c = k["cnt"]
    if hu:
        return "%d sor: megfelel %d, bukik %d, modellen belüli jelző %d, paraméter %d, nyitott %d" % (len(k["T"]), c.get("pass", 0), c.get("fail", 0), c.get("indicator", 0), c.get("parameter", 0), c.get("open", 0))
    return "%d rows: pass %d, fail %d, model-internal indicator %d, parameter %d, open %d" % (len(k["T"]), c.get("pass", 0), c.get("fail", 0), c.get("indicator", 0), c.get("parameter", 0), c.get("open", 0))

def readme(k):
    G = lambda x, nd=3: g(x, nd); H = lambda x, nd=3: g(x, nd, True); gr = k["gr"]; e = k["e"]
    xm = ("%.2f-%.2f" % k["xm"]) if k["xm"] else "--"
    return "\n".join([
"TAL_NS_sigma_prime_2026-12-14_v3 - README (English first, magyarul lent)",
"=" * 74, "",
"Second-order aether sensitivity sigma' of neutron stars (Einstein-aether theory at linear order in the couplings, with the TAL scalar",
"coupling) and the strong-field alpha2-hat of solitary pulsars. Supplement to the micro-action package (10.5281/zenodo.25198968);",
"TAL concept DOI 10.5281/zenodo.22983681.", "",
"Chronology: the priority pre-registration is 10.5281/zenodo.25154786 (2026-12-13 12:56:24 UTC); the eight-band pre-registration",
"(10.5281/zenodo.25157418) is secondary. Neither is changed. There is no positive TAL observation; no prediction is drawn from a failed fit.", "",
"Version 3 (2026-12-14). Versions 1 (TAL_NS_sigma_prime_2026-12-14_EN_HU.zip) and 2 (TAL_NS_sigma_prime_2026-12-14_v2_EN_HU.zip) are unchanged.",
"Version 3 answers an external review of version 2 point by point (Section 16.1 of the PDFs) and adds:",
"  - Route 2 (spin-precession alpha2-hat, Foutch's definition) computed for Einstein-aether with the TAL coupling: kinematic term (a),",
"    l = 2 Hartle-Thorne deformation term (b), aether and scalar response terms (c), summed by a two-parameter 2n+1 rule; validated by",
"    the Hartle-Thorne I-Q relation, a 3D/radial cross-check, convergence tests, the weak-field trend and the GR limit.",
"    Self-consistent sum, 6 EOS x 4 masses: proposed aether benchmark %s ... %s, old benchmark %s ... %s;" % (G(k["new_self"][0]), G(k["new_self"][1]), G(k["old_self"][0]), G(k["old_self"][1])),
"    %.0f-%.0f times the solitary-pulsar bound 1.6e-9, no sign change with mass.  Row a2hat_spin_route2_TAL: %s." % (k["sf"][0], k["sf"][1], k["verdict"].upper()),
"    The first-order-in-x sum (not applicable here, x/c_i is of order one) changes sign between 1.6 and 2.0 solar masses at the",
"    proposed benchmark for %d EOS (zero at %s solar masses) and would pass only within about +-%.3f solar masses of the zero." % (k["xn"], xm, k["xw"]),
"    Aether only (full Einstein-aether, c1 sector included): proposed benchmark %s ... %s (pass), old benchmark %s ... %s (fail)." % (G(k["new_ae"][0]), G(k["new_ae"][1]), G(k["old_ae"][0]), G(k["old_ae"][1])),
"  - scalar boost response of sigma': d sigma' = %s ... %s (proposed) and %s ... %s (old benchmark); negative, comparable" % (G(k["new_ds"][0]), G(k["new_ds"][1]), G(k["old_ds"][0]), G(k["old_ds"][1])),
"    to sigma' itself; weak field: sigma'_T = -3 sigma_T (was -sigma_T with phi held fixed).  alpha1-hat moves by at most %s (still pass)." % G(k["a1sh"], 2),
"  - proposed benchmark, aether only: the direct FEM of version 2 was not converged (near-cancellation at c14/c1 = 1e-4); replaced by the",
"    c14 -> 0 constrained-flow limit and an extrapolated FEM: sigma_ae = %s ... %s, sigma'_ae = %s ... %s.  stab.py --unit-test passes" % (G(k["sig"][0]), G(k["sig"][1]), G(k["sigp"][0]), G(k["sigp"][1])),
"    with a tolerance justified by the scaled condition number (Section 16.4 of the PDFs).",
"  - Route 1 (Gupta et al. A.14) is a model-internal tension indicator: coupled %s ... %s (proposed), %s ... %s (old);" % (G(k["r1new"][0]), G(k["r1new"][1]), G(k["r1old"][0]), G(k["r1old"][1])),
"    aether only %s ... %s.  Against the orbital bound 1.8e-4 (Shao & Wex 2012) the largest ratio is %.4f: pass." % (G(k["r1ae"][0]), G(k["r1ae"][1]), k["orb"]),
"  - stability: static l = 1 negative mode with outer Dirichlet condition, conditional; growth-rate estimate %s 1/s (e-folding %.1f microseconds)" % (G(gr["growth_rate_per_s"]), gr["e_folding_time_ms"] * 1000),
"    for SLy 2.0 at c14 = 1e-7, c2 = c14/3, c1 = 5e-6 and the benchmark x.",
"  - graviton-loop beta: under the EFT cutoff and UV assumptions A10-A12 the estimated contribution (%s) is %.0f x below the MICROSCOPE" % (G(e["beta_grav_at_Lambda_ae"]), e["margin"]),
"    bound; an estimate by naive dimensional analysis, not a renormalised loop amplitude.",
"  - rescue study (11 mechanisms): nine fail or give no rescue; a cubic galileon term and a conformal admixture pass the Route 1 indicator",
"    and, by scaling estimates (not recomputed), possibly Route 2; both are conditional and not adopted (the TAL action is not extended).",
"    The INSPIRE queries of the study used the author field by mistake and were rerun with abstract fields.",
"  - novelty of the Route 2 extension: arXiv and INSPIRE queries listed in route2_full/novelty_route2.json; ADS needs a token (HTTP 401).",
"  - updated test list (test_table_v3.csv): %s." % counts(k), "",
"Files",
"  tal_ns_sigma_prime_v3_EN.pdf / _HU.pdf   report (English / Hungarian), with .tex sources; version 3 additions in Section 16",
"  sigma_prime.py, sp_core.py, sp_fd.py, sp_weak.py, region_scan.py   sigma, sigma' computation (versions 1 and 2)",
"  build_docs.py, v3_docs.py   rebuild both PDFs from the JSON/CSV results; build_texts.py writes the text files, SHA256SUMS and the ZIP",
"  fig1..fig14 *_EN.png / *_HU.png   figures (fig10-fig12 new in version 3; fig13, fig14 copied from the rescue study)",
"  gaps_2026-12-14/    version 2 scripts and results (stability, scans, benchmarks, Route 2 kinematic term)",
"  route2_full/        version 3: r2main.py (3D Route 2 evaluator), r2run.py (terms and sums, r2full.json), r2first.py (first order in x),",
"                      r2checks.py (validation V1-V5), ht.py / ht_sym.py (Hartle-Thorne O(Omega^2)), r2f_sym.py (aether density),",
"                      scalar_boost.py, bench_pf.py, corrected.py, growth.py, novelty_route2.py, figs_v3.py, JSON/CSV results",
"  logs/stab_conv.json, logs/pf_vs_fem.json   convergence data used by fig12",
"  rescue_2026-12-14/  rescue study (scripts, results, figures, RESCUE_RESULTS_EN_HU.md)",
"  inputs/             read-only inputs (sources and SHA-256 in INPUT_SOURCES.txt)", "",
"How to check (Python 3 with numpy, scipy, sympy, matplotlib; pdflatex for the PDFs)",
"  python3 sigma_prime.py --unit-test | --check      sigma, sigma' unit tests | full recomputation (about 10 minutes)",
"  python3 region_scan.py --check                    (c14, c14/c2, c1) scan (about 15 minutes)",
"  python3 build_docs.py --check                     rebuilds the PDFs in a temporary folder and compares bytes",
"  python3 build_texts.py --check                    SHA256SUMS and ZIP listing",
"  cd gaps_2026-12-14; python3 stab.py --unit-test   stability and proposed-benchmark unit tests (10 assertions, about 1 minute)",
"  python3 route2_tal.py --unit-test | --check; python3 bench_compare.py --check; python3 bench_a1hat.py --check; python3 c3_reading.py --check",
"  cd route2_full; python3 r2run.py --check          Route 2 term (a), SLy 1.4 (the full run, python3 r2run.py, takes about 1 hour)",
"  python3 r2first.py --check; python3 r2checks.py --check; python3 ht.py --check; python3 scalar_boost.py --check",
"  python3 bench_pf.py --check; python3 corrected.py --check; python3 growth.py --check; python3 novelty_route2.py --check; python3 figs_v3.py --check",
"  cd rescue_2026-12-14; python3 rescue.py --check; python3 novelty_search.py --check",
"  sha256sum -c SHA256SUMS                           file integrity", "",
"Not inside this ZIP: ZENODO_ACADEMIA_METADATA_EN_HU.txt (copy-paste metadata, kept beside the ZIP).", "",
"Signed: David Szabolcsi (ORCID: 0009-0005-6300-074X)", LIC_EN, "", "",
"MAGYAR", "------",
"Neutroncsillagok másodrendű éter-érzékenysége, sigma' (Einstein-éter elmélet a csatolásokban lineáris rendben, a TAL skalár",
"csatolásával) és a magányos pulzárok erős téri alpha2-kalap paramétere. A mikrohatás-csomag (10.5281/zenodo.25198968) kiegészítése",
"(TAL koncepció-DOI: 10.5281/zenodo.22983681).", "",
"Időrend: az elsőbbségi előregisztráció a 10.5281/zenodo.25154786 (2026-12-13 12:56:24 UTC); a nyolcsávos előregisztráció",
"(10.5281/zenodo.25157418) másodlagos. Egyiket sem módosítjuk. Pozitív TAL-megfigyelés nincs; bukott illesztésből nem vezetünk le jóslatot.", "",
"3. változat (2026-12-14). Az 1. (TAL_NS_sigma_prime_2026-12-14_EN_HU.zip) és a 2. változat (TAL_NS_sigma_prime_2026-12-14_v2_EN_HU.zip) változatlan.",
"A 3. változat pontonként válaszol a 2. változat külső bírálatára (a PDF-ek 16.1 alszakasza), és ezeket adja hozzá:",
"  - a 2. út (spinprecessziós alpha2-kalap, Foutch definíciója) kiszámolva Einstein-éterre a TAL-csatolással: (a) kinematikai tag,",
"    (b) l = 2 Hartle-Thorne-deformációs tag, (c) éter- és skalárválasz tagok, kétparaméteres 2n+1 szabállyal összegezve; ellenőrzés:",
"    Hartle-Thorne I-Q reláció, 3D/radiális keresztellenőrzés, konvergenciapróbák, gyenge téri trend és ÁR-határ.",
"    Önkonzisztens összeg, 6 EOS x 4 tömeg: javasolt éter-benchmark %s ... %s, régi benchmark %s ... %s;" % (H(k["new_self"][0]), H(k["new_self"][1]), H(k["old_self"][0]), H(k["old_self"][1])),
"    a magányos pulzár korlát (1,6e-9) %.0f-%.0f-szorosa, a tömeggel nem vált előjelet.  Az a2hat_spin_route2_TAL sor: %s." % (k["sf"][0], k["sf"][1], {"fail": "BUKIK", "pass": "MEGFELEL", "mixed": "VEGYES"}[k["verdict"]]),
"    Az x-ben elsőrendű összeg (itt nem alkalmazható, x/c_i egyrendű) a javasolt benchmarkon 1,6 és 2,0 naptömeg között előjelet vált",
"    %d EOS-ra (zérushely %s naptömegnél), és csak a zérushely körüli kb. +-%s naptömegen belül felelne meg." % (k["xn"], xm.replace(".", ","), ("%.3f" % k["xw"]).replace(".", ",")),
"    Csak éter (egész Einstein-éter, a c1-szektorral): javasolt benchmark %s ... %s (megfelel), régi benchmark %s ... %s (bukik)." % (H(k["new_ae"][0]), H(k["new_ae"][1]), H(k["old_ae"][0]), H(k["old_ae"][1])),
"  - sigma' skalár boost-válasza: d sigma' = %s ... %s (javasolt) és %s ... %s (régi benchmark); negatív, sigma'-vel összemérhető;" % (H(k["new_ds"][0]), H(k["new_ds"][1]), H(k["old_ds"][0]), H(k["old_ds"][1])),
"    gyenge térben sigma'_T = -3 sigma_T (rögzített phi-vel -sigma_T volt).  alpha1-kalap legfeljebb %s-mal mozdul (továbbra is megfelel)." % H(k["a1sh"], 2),
"  - javasolt benchmark, csak éter: a 2. változat közvetlen FEM-je nem volt konvergált (majdnem kioltás c14/c1 = 1e-4 mellett); helyette a",
"    c14 -> 0 kényszerített áramlás határa és extrapolált FEM: sigma_ae = %s ... %s, sigma'_ae = %s ... %s.  A stab.py --unit-test átmegy," % (H(k["sig"][0]), H(k["sig"][1]), H(k["sigp"][0]), H(k["sigp"][1])),
"    a skálázott kondíciószámmal indokolt tűréssel (a PDF-ek 16.4 alszakasza).",
"  - az 1. út (Gupta és mtsai A.14) modellen belüli feszültségjelző: csatoltan %s ... %s (javasolt), %s ... %s (régi);" % (H(k["r1new"][0]), H(k["r1new"][1]), H(k["r1old"][0]), H(k["r1old"][1])),
"    csak éterrel %s ... %s.  Az 1,8e-4 pályakorláthoz (Shao és Wex 2012) a legnagyobb arány %s: megfelel." % (H(k["r1ae"][0]), H(k["r1ae"][1]), ("%.4f" % k["orb"]).replace(".", ",")),
"  - stabilitás: sztatikus l = 1 negatív módus külső Dirichlet-feltétellel, feltételes; a növekedési ráta becslése %s 1/s (e-szeres idő" % H(gr["growth_rate_per_s"]),
"    %s mikroszekundum) SLy 2,0 csillagra, c14 = 1e-7, c2 = c14/3, c1 = 5e-6 és a benchmark x mellett." % ("%.1f" % (gr["e_folding_time_ms"] * 1000)).replace(".", ","),
"  - gravitonhurok-beta: az A10-A12 EFT-levágási és UV-feltevések mellett a becsült járulék (%s) %.0f-szor a MICROSCOPE-korlát alatt van;" % (H(e["beta_grav_at_Lambda_ae"]), e["margin"]),
"    naiv dimenzióanalízisen alapuló becslés, nem renormált hurokamplitúdó.",
"  - mentési vizsgálat (11 mechanizmus): kilenc bukik vagy nem ment; egy köbös galileon-tag és egy konform keverék az 1. úti jelzőnek",
"    megfelel, skálázási becslés szerint (nem újraszámolva) talán a 2. útnak is; mindkettő feltételes, nem fogadjuk el (a TAL-hatást nem bővítjük).",
"    A vizsgálat INSPIRE-lekérdezései tévesen a szerzőmezőt használták; kivonatmezőkkel újrafuttattuk őket.",
"  - a 2. úti kiterjesztés újdonsága: arXiv- és INSPIRE-lekérdezések a route2_full/novelty_route2.json fájlban; az ADS-hez token kell (HTTP 401).",
"  - frissített tesztlista (test_table_v3.csv): %s." % counts(k, True), "",
"Fájlok: lásd az angol listát fent (a PDF-ek: tal_ns_sigma_prime_v3_EN.pdf / _HU.pdf, a 3. változat újdonságai a 16. szakaszban).",
"Ellenőrzés: lásd az angol parancslistát fent (Python 3, numpy, scipy, sympy, matplotlib; a PDF-ekhez pdflatex).", "",
"Nincs a ZIP-ben: ZENODO_ACADEMIA_METADATA_EN_HU.txt (bemásolható metaadat, a ZIP mellett).", "",
"Aláírás: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)", LIC_HU, ""])

def license_notice():
    return "\n".join(["LICENSE NOTICE / LICENC", "", LIC_EN, LIC_HU, "",
                      "Full licence text / A licenc szövege: https://creativecommons.org/licenses/by-nc/4.0/legalcode", "",
                      "Applies to the text, figures, data and code of this package. / A csomag szövegére, ábráira, adataira és kódjára vonatkozik.",
                      "Third-party works are cited, not redistributed. / Harmadik felek műveit csak idézzük, nem terjesztjük.", ""])

def input_sources():
    L = ["INPUT SOURCES / BEMENETI FORRÁSOK", "", "Read-only copies; SHA-256 of the copy and the original location on the author's machine.",
         "Csak olvasott másolatok; a másolat SHA-256 összege és az eredeti hely a szerző gépén.", ""]
    for f, src in SOURCES.items():
        if f.endswith("/"):
            L.append("(folder)  %s" % f)
        else:
            L.append("%s  %s" % (sha(os.path.join(HERE, f)), f))
        L.append("    from / forrás: " + src)
    L.append("")
    return "\n".join(L)

def metadata(k):
    G = lambda x, nd=3: g(x, nd); H = lambda x, nd=3: g(x, nd, True); e = k["e"]
    W = lambda s: "\n".join(textwrap.wrap(s, 120))
    en = ("Foster's second-order sensitivity sigma' enters the strong-field preferred-frame parameter alpha2-hat of pulsars but was listed as unknown by "
          "Gupta et al. (2021). This package computes sigma' for neutron stars in Einstein-aether theory at linear order in the couplings, with the scalar "
          "coupling of the Time Attraction Law (TAL), for six equations of state and masses 1.2-2.0 solar masses, and decides the solitary-pulsar alpha2-hat "
          "row through the spin-precession route. Version 3: (1) Route 2, the spin-precession alpha2-hat in Foutch's definition, is computed for Einstein-aether "
          "with the TAL coupling, including the kinematic term, the l = 2 Hartle-Thorne deformation term and the aether and scalar response terms, combined by "
          "a two-parameter 2n+1 rule and validated (I-Q relation, 3D/radial cross-check, convergence, weak-field trend, GR limit). For 6 EOS x 4 masses x 2 aether "
          "benchmarks the self-consistent sum is %.0f-%.0f times the bound 1.6e-9 with no sign change in mass: the row fails, and the pure TAL coupling at the "
          "benchmark is excluded by the solitary-pulsar spin-precession test under stated assumptions; the first-order-in-x sum, not applicable at x/c_i of order "
          "one, would pass only in mass windows of about +-%.3f solar masses near a zero crossing. The aether sector alone passes at the proposed aether benchmark "
          "(c14 = 5e-10). (2) The boost response of the TAL scalar adds d sigma' = %s ... %s (negative, comparable to sigma'); weak field sigma'_T = -3 sigma_T. "
          "(3) Unconverged aether-only values at the proposed benchmark are replaced by a constrained-flow limit and an extrapolated FEM; the unit test is "
          "repaired with a justified tolerance. (4) Route 1 (Gupta et al. A.14) is reported as a model-internal tension indicator; it passes the orbital bound "
          "1.8e-4. (5) Stability is worded as a conditional static l = 1 negative mode with a growth-rate estimate. (6) The graviton-loop beta row is an NDA "
          "estimate below the MICROSCOPE bound under EFT assumptions. (7) A rescue study of eleven mechanisms: nine fail or give no rescue; a cubic galileon term "
          "and a conformal admixture are conditional options, not adopted. Novelty searches (arXiv, INSPIRE) are recorded; ADS needs a token. Updated test list: "
          "%s. Chronology: the pre-registrations 10.5281/zenodo.25154786 (priority) and 10.5281/zenodo.25157418 are not changed. There is no positive TAL "
          "observation; no prediction is drawn from a failed fit. Bilingual PDFs (EN, HU), Python code with --check modes and unit tests, data tables and "
          "figures. Versions 1 and 2 of the same date are unchanged.") % (k["sf"][0], k["sf"][1], k["xw"], G(min(k["new_ds"][0], k["old_ds"][0])), G(max(k["new_ds"][1], k["old_ds"][1])), counts(k))
    hu = ("Foster másodrendű érzékenysége, sigma', belép a pulzárok erős téri, kitüntetett keretes alpha2-kalap paraméterébe, de Gupta és mtsai (2021) "
          "szerint ismeretlen. A csomag kiszámolja sigma'-t neutroncsillagokra Einstein-éter elméletben, a csatolásokban lineáris rendben, az Idővonzás-törvény "
          "(TAL) skalár csatolásával, hat állapotegyenletre és 1,2-2,0 naptömegre, és a spinprecessziós úton eldönti a magányos pulzár alpha2-kalap sort. "
          "3. változat: (1) a 2. út, a spinprecessziós alpha2-kalap Foutch definíciójával, kiszámolva Einstein-éterre a TAL-csatolással, a kinematikai taggal, "
          "az l = 2 Hartle-Thorne-deformációs taggal és az éter- és skalárválasz tagokkal, kétparaméteres 2n+1 szabállyal összegezve és ellenőrizve (I-Q reláció, "
          "3D/radiális keresztellenőrzés, konvergencia, gyenge téri trend, ÁR-határ). 6 EOS x 4 tömeg x 2 éter-benchmark esetén az önkonzisztens összeg az "
          "1,6e-9 korlát %.0f-%.0f-szorosa, a tömegben előjelváltás nélkül: a sor bukik, és a benchmark melletti tiszta TAL-csatolást a magányos pulzárok "
          "spinprecessziós próbája a kimondott feltevések mellett kizárja; az x-ben elsőrendű összeg, amely x/c_i egyrendű értékénél nem alkalmazható, csak egy "
          "zérushely körüli, kb. +-%s naptömeges ablakban felelne meg. A javasolt éter-benchmarkon (c14 = 5e-10) az éter-szektor egymagában megfelel. (2) A "
          "TAL-skalár boost-válasza d sigma' = %s ... %s járulékot ad (negatív, sigma'-vel összemérhető); gyenge térben sigma'_T = -3 sigma_T. (3) A javasolt "
          "benchmark nem konvergált csak-éter értékei helyett kényszerített áramlásos határ és extrapolált FEM; az egységteszt indokolt tűréssel javítva. (4) Az "
          "1. utat (Gupta és mtsai A.14) modellen belüli feszültségjelzőként közöljük; az 1,8e-4 pályakorlátnak megfelel. (5) A stabilitás feltételes sztatikus "
          "l = 1 negatív módusként megfogalmazva, növekedési ráta becslésével. (6) A gravitonhurok-beta sor NDA-becslés a MICROSCOPE-korlát alatt, EFT-feltevések "
          "mellett. (7) Mentési vizsgálat tizenegy mechanizmusra: kilenc bukik vagy nem ment; egy köbös galileon-tag és egy konform keverék feltételes lehetőség, "
          "nem fogadjuk el. Az újdonságkeresések (arXiv, INSPIRE) rögzítve; az ADS-hez token kell. Frissített tesztlista: %s. Időrend: a 10.5281/zenodo.25154786 "
          "(elsőbbségi) és a 10.5281/zenodo.25157418 előregisztráció változatlan. Pozitív TAL-megfigyelés nincs; bukott illesztésből nem vezetünk le jóslatot. "
          "Kétnyelvű PDF-ek (EN, HU), Python-kód --check módokkal és egységtesztekkel, adattáblák és ábrák. Az azonos napi 1. és 2. változat változatlan.") % (
          k["sf"][0], k["sf"][1], ("%.3f" % k["xw"]).replace(".", ","), H(min(k["new_ds"][0], k["old_ds"][0])), H(max(k["new_ds"][1], k["old_ds"][1])), counts(k, True))
    refs = ["References (main): Foster 2007, PRD 76, 084033, arXiv:0706.0704; Gupta et al. 2021, CQG 38, 195003, arXiv:2104.04596; Yagi, Blas, Barausse &",
            "Yunes 2014, PRD 89, 084067, arXiv:1311.7144; Shao et al. 2013, CQG 30, 165019, arXiv:1307.2552; Shao & Wex 2012, CQG 29, 215018,",
            "arXiv:1209.4503; Foutch 2026, Zenodo 10.5281/zenodo.24121549 (unreviewed); Hartle 1967, ApJ 150, 1005; Hartle & Thorne 1968, ApJ 153, 807;",
            "Yagi & Yunes 2013, Science 341, 365, arXiv:1302.4499; Babichev, Deffayet & Esposito-Farese 2011, arXiv:1106.2538; arXiv:2306.11930",
            "(I-Love-Q relations in Einstein-aether theory); Jacobson 2010, PRD 81, 101502, arXiv:1001.4823; Blas, Pujolas & Sibiryakov 2011, JHEP 04, 018,",
            "arXiv:1007.3503; Oost, Mukohyama & Wang 2018, PRD 97, 124023, arXiv:1802.04303; Touboul et al. 2022, PRL 129, 121102 (MICROSCOPE)."]
    rel_en = ["Related identifiers:",
              "  10.5281/zenodo.25154786  is supplemented by this upload (priority pre-registration)",
              "  10.5281/zenodo.25157418  is supplemented by this upload (secondary eight-band pre-registration)",
              "  10.5281/zenodo.25159054  continues (separation package r2)",
              "  10.5281/zenodo.25165325  continues (off-shell action gate)",
              "  10.5281/zenodo.25198968  is supplement to (micro-action package, companion of this work)",
              "If version 2 of this package is already on Zenodo, upload this ZIP as a new version of that record (Zenodo assigns the version DOI)."]
    rel_hu = ["Kapcsolódó azonosítók:",
              "  10.5281/zenodo.25154786  kiegészíti ez a feltöltés (elsőbbségi előregisztráció)",
              "  10.5281/zenodo.25157418  kiegészíti ez a feltöltés (másodlagos nyolcsávos előregisztráció)",
              "  10.5281/zenodo.25159054  folytatása (szétválasztási csomag r2)",
              "  10.5281/zenodo.25165325  folytatása (off-shell hatáskapu)",
              "  10.5281/zenodo.25198968  kiegészítése ennek (mikrohatás-csomag, e munka kísérője)",
              "Ha a csomag 2. változata már fent van a Zenodón, ezt a ZIP-et annak a rekordnak új változataként töltsd fel (a változat-DOI-t a Zenodo adja)."]
    return "\n".join([
"ZENODO / ACADEMIA METADATA - copy-paste (EN + HU)",
"This file is kept beside the ZIP; it is not part of the ZIP and not listed in SHA256SUMS.", "",
"=== ENGLISH ===", "",
"Upload type: Publication / Report",
"Title: Second-order aether sensitivity sigma' of neutron stars with the TAL scalar coupling: the spin-precession route computed, scalar boost response, review answers and rescue study (version 3, EN/HU)",
"Creator: Szabolcsi, David (ORCID: 0009-0005-6300-074X), independent researcher",
"Publication date: 2026-12-14", "Version: 3", "Language: English, Hungarian",
"License: Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)", LIC_EN, "",
"Description:", W(en), "",
"Keywords: Time Attraction Law; Einstein-aether; neutron-star sensitivities; second-order sensitivity; preferred-frame PPN; alpha2-hat; spin precession;",
"solitary pulsars; Hartle-Thorne; slowly rotating neutron stars; Vainshtein screening; effective field theory cutoff; scalar-tensor gravity", ""] + rel_en + ["",
"Concept DOI shared by all TAL packages: 10.5281/zenodo.22983681", ""] + refs + ["",
"Notes: Signed David Szabolcsi (ORCID: 0009-0005-6300-074X).", "",
"=== MAGYAR ===", "",
"Feltöltés típusa: Publikáció / Jelentés",
"Cím: Neutroncsillagok másodrendű éter-érzékenysége (sigma') a TAL skalár csatolásával: a spinprecessziós út kiszámolva, skalár boost-válasz, válasz a bírálatra és mentési vizsgálat (3. változat, EN/HU)",
"Szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X), magánkutató",
"Megjelenés dátuma: 2026-12-14", "Verzió: 3", "Nyelv: angol, magyar",
"Licenc: Creative Commons Nevezd meg! – Ne add el! 4.0 Nemzetközi (CC BY-NC 4.0)", LIC_HU, "",
"Leírás:", W(hu), "",
"Kulcsszavak: Idővonzás-törvény; Einstein-éter; neutroncsillag-érzékenységek; másodrendű érzékenység; kitüntetett keretes PPN; alpha2-kalap; spinprecesszió;",
"magányos pulzárok; Hartle-Thorne; lassan forgó neutroncsillagok; Vainshtein-árnyékolás; effektív térelméleti levágás; skalár-tenzor gravitáció", ""] + rel_hu + ["",
"Minden TAL-csomag közös koncepció-DOI-ja: 10.5281/zenodo.22983681", "",
"Hivatkozások (fő): lásd az angol listát fent.", "",
"Megjegyzés: Aláírás: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X).", ""])

def check():
    bad = []
    for line in open(os.path.join(HERE, "SHA256SUMS"), encoding="utf-8"):
        h, f = line.rstrip("\n").split("  ", 1)
        if sha(os.path.join(HERE, f)) != h:
            bad.append(f)
    names = zipfile.ZipFile(os.path.join(HERE, ZIPNAME)).namelist()
    want = [PREFIX + f for f in FILES + ["SHA256SUMS"]]
    if names != want:
        bad.append("ZIP listing differs from FILES")
    if any(META in n for n in names):
        bad.append("metadata file inside the ZIP")
    print("build_texts check:", "PASS" if not bad else "FAIL %s" % bad[:10], "(%d files)" % len(FILES)); sys.exit(1 if bad else 0)

def main():
    k = nums()
    with open(os.path.join(HERE, "test_table_v3.csv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(k["T"][0].keys())); w.writeheader(); w.writerows(k["T"])
    open(os.path.join(HERE, "README_EN_HU.txt"), "w", encoding="utf-8").write(readme(k))
    open(os.path.join(HERE, "LICENSE_NOTICE.txt"), "w", encoding="utf-8").write(license_notice())
    open(os.path.join(HERE, "INPUT_SOURCES.txt"), "w", encoding="utf-8").write(input_sources())
    open(os.path.join(HERE, META), "w", encoding="utf-8").write(metadata(k))
    missing = [f for f in FILES if not os.path.exists(os.path.join(HERE, f))]
    if missing:
        sys.exit("missing files: %s" % missing)
    assert META not in FILES
    with open(os.path.join(HERE, "SHA256SUMS"), "w", encoding="utf-8") as fh:
        for f in FILES:
            fh.write("%s  %s\n" % (sha(os.path.join(HERE, f)), f))
    zp = os.path.join(HERE, ZIPNAME)
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for f in FILES + ["SHA256SUMS"]:
            zi = zipfile.ZipInfo(PREFIX + f, date_time=(2026, 12, 14, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED; zi.external_attr = 0o644 << 16
            z.writestr(zi, open(os.path.join(HERE, f), "rb").read())
    print("wrote", ZIPNAME, os.path.getsize(zp), "bytes, sha256", sha(zp))
    print("metadata beside the ZIP:", META)

if __name__ == "__main__":
    check() if "--check" in sys.argv else main()
