#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Writes README.md (EN + HU), LICENSE_NOTICE.txt, inputs/INPUT_SOURCES.txt and the standalone
ZENODO_ACADEMIA_METADATA_EN_HU.txt from tal_vs_bd_numbers.json and part4_simulation_summary.csv.
Deterministic: no clock, no randomness.  --check rewrites into memory and compares bytes."""
import json, csv, hashlib, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LIC_HU = "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével."
LIC_EN = "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission."
SETS = ["gamma", "J0337", "J1738", "dip5", "SEP+dip5", "gamma+SEP", "gamma+dip5", "all+R"]
SET_EN = {"gamma": "gamma only", "J0337": "J0337 SEP only", "J1738": "J1738 dipole only", "dip5": "5 dipole systems",
          "SEP+dip5": "SEP + 5 dipoles", "gamma+SEP": "gamma + SEP", "gamma+dip5": "gamma + 5 dipoles", "all+R": "gamma + SEP + 5 dip. + R"}
SET_HU = {"gamma": "csak gamma", "J0337": "csak J0337 SEP", "J1738": "csak J1738 dipólus", "dip5": "5 dipólusrendszer",
          "SEP+dip5": "SEP + 5 dipólus", "gamma+SEP": "gamma + SEP", "gamma+dip5": "gamma + 5 dipólus", "all+R": "gamma + SEP + 5 dip. + R"}
INPUTS = [  # (path in package, byte-identical source on the author's machine, role)
    ("inputs/code/eosfam.py", "tal_ns_gr_recovery_2026-12-12_r3/code/eosfam.py", "EOS family (piecewise polytropes, EFT band)"),
    ("inputs/data/raw/eft_band_hebeler2013_from_prior_package.json", "tal_ns_gr_recovery_2026-12-12_r3/data/raw/eft_band_hebeler2013_from_prior_package.json", "Hebeler et al. 2013 EFT band"),
    ("inputs/results/truth_eos.json", "tal_ns_gr_recovery_2026-12-12_r3/results/truth_eos.json", "named EOS parameters (SLy, APR4, T1, T2, MPA1, H4)"),
    ("inputs/data/r3_draws.json", "tal_ns_gr_recovery_2026-12-12_r3/data/r3_draws.json", "r3 EFT6/EFT10 EOS draws"),
    ("inputs/stepA_tal_pulsar_numbers.json", "Step A package (tal_open_window_more_2026-12-13/inputs/stepA_tal_pulsar_numbers.json)", "Step A pulsar numbers and caps"),
    ("inputs/bepicolombo_prereg_numbers.json", "tal_bepicolombo_prereg_2026-12-13/bepicolombo_prereg_numbers.json", "Step B BepiColombo pre-registration numbers"),
]

def sci(x, d=2):
    if x is None: return "n/a"
    if x == 0: return "0"
    s = "%.*e" % (d - 1, x); m, e = s.split("e"); return "%s×10^%d" % (m, int(e))
def pct(x, d=2): return "%.*f %%" % (d, 100 * x)
def hun(s): return s.replace(".", ",")
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f: h.update(f.read())
    return h.hexdigest()

def load():
    with open(os.path.join(HERE, "tal_vs_bd_numbers.json"), encoding="utf-8") as f: J = json.load(f)
    return J

def p3row(J, sc, st):
    a = J["part3_robust"]["%s|TAL|BD|%s" % (sc, st)]; g = J["part3_robust"]["%s|TAL|GR|%s" % (sc, st)]
    return max(a["pre_min"], 0.0), max(a["post_min"], 0.0), max(g["post_min"], 0.0)

def p4(J, sc, tr):
    for r in J["part4"]:
        if r["scenario"] == sc and r["truth"] == tr: return r
    raise KeyError((sc, tr))

def cpu(k, n, conf=0.95):
    from scipy.stats import beta
    return 1.0 if k >= n else float(beta.ppf(conf, k + 1, n - k))

def scn(J, sc):
    if sc == "MORE_J0337f9": return "MORE+J0337 f=%.1f" % J["j0337_factors"][sc]
    if sc == "MORE_J0337f1000": return "MORE+J0337 f=1000"
    return sc.replace("_", "+")

def texts(J):
    b = J["bounds"]; pr = J["precision"]; lib = J["library"]; P2 = J["part2"]; ab = J["meta"]["alphaY_bench"]
    a6 = pr["all6_MORE"]; j6 = pr["j0337_MORE"]; FS = J["fp_scan"]
    SC4 = [r["scenario"] for r in J["part4"] if r["truth"] == "TAL"]; SCS = [s for s in SC4 if s != "CUR"]
    NMC = J["part4"][0]["N"]
    T = {}
    allmax = max(SCS, key=lambda s: FS[s + "|allowed"]["max_cell"]["rate3"]); am = FS[allmax + "|allowed"]["max_cell"]
    tk = sum(FS[s + "|allowed"]["k3"] for s in SCS); tn = sum(FS[s + "|allowed"]["N"] for s in SCS)
    gk = sum(FS[s + "|GR"]["k3"] for s in SCS); gn = sum(FS[s + "|GR"]["N"] for s in SCS)
    p10 = FS["MORE_P10|allowed"]["max_cell"]
    j5 = j6["f_5s"]
    BOUNDARY_EN = ("Photons, atomic clocks and non-fluid test bodies are NOT derived from the fluid action L_m = -e^{-phi} eps(n). The gamma calibration (Cassini, MORE) "
                   "and the gamma + SEP discriminator are therefore a conditional H0-level model test (assuming that non-fluid clocks and light follow g_mu_nu), "
                   "not a closed multi-sector theory derived from one variational principle.")
    BOUNDARY_HU = ("A fotonok, az atomórák és a nem folyadék jellegű próbatestek NEM vezethetők le az L_m = -e^{-phi} eps(n) folyadékhatásból. A gamma-kalibráció (Cassini, MORE) "
                   "és a gamma + SEP diszkriminátor ezért feltételes, H0-szintű modellpróba (feltéve, hogy a nem folyadék jellegű órák és a fény a g_mu_nu metrikát követik), "
                   "nem egyetlen variációs elvből levezetett, lezárt, többszektoros elmélet.")
    K9 = J["j0337_factors"]["MORE_J0337f9"]
    # ------------------------------------------------------------------ README
    L = ["# Separating TAL (branch II-Fluid) from GR and the matched Brans–Dicke control — r2", "",
         "# Az idővonzás törvényének (TAL, II-Fluid ág) szétválasztása a GR-től és az illesztett Brans–Dicke-kontrolltól — r2", "",
         LIC_EN, "", LIC_HU, "", "Date / Dátum: 2026-12-13 · Revision r2 / r2 változat · Research computation, not peer reviewed. / Kutatási számítás, nem lektorált.", "",
         "---", "", "## English", "",
         "### Boundary of the result (H0, matter sector)", "", BOUNDARY_EN, "",
         "### What changed in r2", "",
         "1. **omega(Phi) audit corrected.** For F R/(16 pi) − (∂phi)²/(2 α_Y) with Jordan variable Phi = F = e^{2 phi}, ∂phi = ∂Phi/(2 Phi), hence omega(Phi) = 2 pi/(α_Y Phi), **not constant** (r1 contained a spurious extra factor Phi). The route is a non-constant-omega Bergmann–Wagoner scalar-tensor theory; it reduces to constant-omega Brans–Dicke (omega = 2 pi/α_Y) only if the kinetic term is also multiplied by F. Equality of the gravitational sector does not establish action identity once matter couplings are included. Code assertions in part1(); see part1_action_audit.json (F_exp2phi_*).",
         "2. **H0 / non-fluid matter boundary** stated in the abstract, Part 1, Part 2, conclusions, README and metadata (see above).",
         "3. **J0337 overstatement removed.** r1's \"23.8× better J0337\" was the factor for improving ALL SIX pulsar channels together. r2 separates (a) all six channels ÷ f and (b) a dedicated J0337-only scenario (only sigma_Delta of J0337 ÷ f_J0337, the five dipoles unchanged), noiseless and with noisy Monte Carlo (recovery and false positives).",
         "4. **False-positive statistics.** Exact counts k/N with one-sided 95 %% Clopper–Pearson upper bounds (0/%d gives < %s), benchmark rate AND the maximum over the scanned allowed BD (alpha_Y, EOS) space; Δchi² ≥ 9 and ≥ 25 are conventional fixed thresholds, not exact frequentist 3σ/5σ p-values (non-nested models, discrete EOS composite null, boundary α0² ≥ 0)." % (NMC, pct(cpu(0, NMC), 3)),
         "5. **Cross-CPU check.** --check stays byte-identical on the same machine; new --check-tol compares numbers with tolerances (see Reproducibility).", "",
         "### Key numbers", "",
         "- Benchmark α_Y = %s (Step A 95 %% cap, conformal branch), α0 = %s." % (sci(ab, 4), sci(J["meta"]["alpha0_bench"], 4)),
         "- Six-pulsar caps (R271, EOS-robust): BD α_Y ≤ %s (relative difference to Step A %s); TAL II-Fluid α_Y ≤ %s, 1 − γ ≤ %s. Cassini cap α_Y ≤ %s. (Conditional on H0.)" % (
             sci(b["BD_R271"]["alphaY"], 4), sci(J["bounds_check_vs_stepA"]["rel_diff"]), sci(b["TAL_R271"]["alphaY"], 4), sci(b["TAL_R271"]["one_minus_gamma"], 3), sci(J["benchmark_admissible"]["cassini_cap"], 4)),
         "- Consequence for Steps A/B: the 6-pulsar cap and the BepiColombo pre-registered cap 1 − γ ≤ 7.48×10^−6 belong to II-Conf; for II-Fluid the corresponding cap is %s." % sci(b["TAL_R271"]["one_minus_gamma"], 3),
         "- Part 2 signed differences at the benchmark (6 EOSs, 1.0–2.0 M_sun): |ΔM/M|, |Δz_s| ≲ 10^−5, |ΔR| ≲ 1.6×10^−4 km, |ΔΛ/Λ| ≲ 10^−5: 10^3–10^6 times below NICER and GW precision.",
         "- EOS library: %d of %d EOSs admissible; s(1.4401 M_sun) spans %.4f–%.4f, so no admissible EOS halves s_A." % (lib["n_admissible"], lib["n_members"], lib["s144_range"][0], lib["s144_range"][1]),
         "- Today's real data: chi²_GR = chi²_BD = chi²_TAL = %.3f (8 data points) — no preference." % J["real_data_fit"]["GR"]["chi2"], "",
         "### Precision requirement: all six channels versus J0337 alone (noiseless, EOS-robust, BD refitted)", "",
         "| improved channels | gamma | f for Δchi²=9 | f for Δchi²=25 | sigma_Delta for 9 |", "|---|---|---|---|---|",
         "| all six pulsar channels ÷ f | MORE | %.2f | %.0f | %s |" % (a6["f_3s"], a6["f_5s"], sci(a6["sigma_Delta_3s"], 3)),
         "| all six pulsar channels ÷ f | Cassini | %.0f | %.0f | %s |" % (pr["all6_CUR"]["f_3s"], pr["all6_CUR"]["f_5s"], sci(pr["all6_CUR"]["sigma_Delta_3s"], 3)),
         "| only J0337 sigma_Delta ÷ f_J0337 | MORE | %.2f | %s | %s |" % (j6["f_3s"], ("%.0f" % j5) if j5 else "unreachable", sci(j6["sigma_Delta_3s"], 3)),
         "| only J0337 sigma_Delta ÷ f_J0337 | Cassini | unreachable (max Δchi² = %.3f) | unreachable | – |" % pr["j0337_CUR"]["max_dchi2"], "",
         "J0337-only with MORE saturates at Δchi² = %.3f (plateau); at the all-six factor %.2f applied to J0337 only, Δchi² = %.3f < 9. Δchi² = 25 is %s by J0337 alone." % (
             j6["max_dchi2"], a6["f_3s"], j6["dchi2_at_all6_f3s"], "reachable" if j5 else "not reachable"), "",
         "### Part 3 — nuisance refitting (TAL truth, BD fitted; EOS-robust minimum over six truth EOSs)", "",
         "| observable set | MORE pre | MORE post | GR post | MORE+P10 pre | MORE+P10 post | GR post | MORE+J0337 f=%.1f pre | post | GR post |" % K9, "|---|---|---|---|---|---|---|---|---|---|"]
    for st in SETS:
        cells = [SET_EN[st]]
        for sc in ("MORE", "MORE_P10", "MORE_J0337f9"): cells += [sci(x) for x in p3row(J, sc, st)]
        L.append("| " + " | ".join(cells) + " |")
    L += ["", "Single-channel sets are absorbed exactly (BD refits α0² → α0²/2 for J0337, α0²/4 for dipoles). Only combinations of channels with different s_A powers survive, mainly γ + SEP.", "",
          "### Part 4 — three-way simulated-data test (%d realizations per row; exact counts)" % NMC, "",
          "| scenario | truth | TAL claim Δchi²≥9 k/N | rate or 95 % upper bound | TAL claim ≥25 k/N | rate or 95 % upper bound | median Δchi²(BD − TAL) |", "|---|---|---|---|---|---|---|"]
    for sc in SC4:
        for tr in ("TAL", "GR", "BD"):
            r = p4(J, sc, tr); n = r["N"]
            c9 = pct(r["TALclaim_3s"]) if tr == "TAL" else "≤ " + pct(r["TALclaim_3s_cp95_upper"], 3)
            c25 = pct(r["TALclaim_5s"]) if tr == "TAL" else "≤ " + pct(r["TALclaim_5s_cp95_upper"], 3)
            L.append("| %s | %s | %d/%d | %s | %d/%d | %s | %.2f |" % (scn(J, sc), tr, r["TALclaim_3s_k"], n, c9, r["TALclaim_5s_k"], n, c25, r["dchi2_BD_minus_TAL_p50"]))
    L += ["", "### False TAL claims over the scanned allowed BD space", "",
          "BD data at 16 values of α_Y (3×10^−6 … Cassini cap), truth EOS from the library (3000 runs) and each of the six named EOSs (1000 runs each); GR data 4000 + 6×1000. Allowed = α_Y ≤ BD six-pulsar cap.", "",
          "| scenario | space | N | k (≥9) | 95 % upper bound | worst cell k/N (α_Y, EOS) | k (≥25) | empirical 99.865 % quantile of claim statistic |", "|---|---|---|---|---|---|---|---|"]
    for sc in SCS:
        for lab, tx in (("allowed", "BD, α_Y ≤ BD cap"), ("cassini", "BD, α_Y ≤ Cassini cap"), ("GR", "GR")):
            rec = FS[sc + "|" + lab]; m = rec["max_cell"]
            L.append("| %s | %s | %d | %d | ≤ %s | %d/%d (%s, %s) | %d | %.2f |" % (scn(J, sc), tx, rec["N"], rec["k3"], pct(rec["cp95_upper3"], 3), m["k3"], m["N"], sci(m["alphaY"], 3) if m["alphaY"] > 0 else "–", m["eos_mode"], rec["k5"], rec["S_q_99p865"]))
    L += ["", "Benchmark point: 0/%d gives < %s (95 %% Clopper–Pearson), never \"zero\". Worst scanned allowed BD cell: %d/%d = %s (%s, alpha_Y = %s, EOS %s). Pooled over the allowed BD space: %d/%d = %s (upper bound %s); GR truth pooled %d/%d (upper bound %s). MORE+P10 worst allowed cell: %d/%d = %s at alpha_Y = %s (%s)." % (
              NMC, pct(cpu(0, NMC), 3), am["k3"], am["N"], pct(am["rate3"], 2), scn(J, allmax), sci(am["alphaY"], 3), am["eos_mode"], tk, tn, pct(tk / tn, 3), pct(cpu(tk, tn), 3), gk, gn, pct(cpu(gk, gn), 3),
              p10["k3"], p10["N"], pct(p10["rate3"], 2), sci(p10["alphaY"], 3), p10["eos_mode"]),
          "Δchi² ≥ 9 and ≥ 25 are conventional fixed thresholds (Gaussian one-parameter 3σ / 5σ values), not exact frequentist p-values; the 5σ tail (2.9×10^−7) cannot be resolved with ~10^5 runs and is only bounded.", "",
          "### Reproducibility (--check and --check-tol)", "",
          "- python3 tal_vs_bd_separation.py --check recomputes everything into a temporary folder and requires every output to be **byte-identical**; it is deterministic on the machine that wrote the files (same CPU / BLAS build).",
          "- python3 tal_vs_bd_separation.py --check-tol recomputes and compares numbers with tolerances: subtracted, near-zero residual columns (Δz, ΔΛ, ΔR, ΔM at fixed mass, phi0_resid) with an absolute tolerance of 1e-10; every other number (M, R, s_TAL/s_BD, bounds, Δchi², claim counts and rates) with a relative tolerance of 1e-9; PNG files only by presence and size.",
          "- On a different CPU or BLAS build, tiny ~1e-11 floating-point cancellation differences can occur in subtracted residuals (Δz, ΔΛ, phi0_resid) while the physical observables (M, R, s_TAL/s_BD, bounds, Δchi²) match to machine precision; in that case use --check-tol instead of --check.",
          "- python3 build_docs.py --check rebuilds the PDFs (pdflatex, fixed timestamps) and compares bytes; python3 build_texts.py --check compares README.md, LICENSE_NOTICE.txt and inputs/INPUT_SOURCES.txt.",
          "- Runtime: about 60–90 minutes for the full computation (EOS library about 10 minutes).", "",
          "### Files", "",
          "- tal_vs_bd_separation_r2_EN.pdf, tal_vs_bd_separation_r2_HU.pdf — the papers.",
          "- tal_vs_bd_separation.py, tvb_core.py — all computations; build_docs.py — LaTeX sources and PDFs; build_texts.py — this README, LICENSE_NOTICE.txt, inputs/INPUT_SOURCES.txt.",
          "- part1_action_audit.json, part2_*.csv, part3_refit_survival.csv, part4_*.csv (summary, recovery curves, false_positive_scan, precision_requirements), eos_library.csv, tal_vs_bd_numbers.json, fig1–fig6 (_EN / _HU).",
          "- inputs/ — unchanged copies of earlier inputs with SHA-256 in inputs/INPUT_SOURCES.txt.",
          "- SHA256SUMS — check with sha256sum -c SHA256SUMS after unzipping.",
          "- The copy-paste Zenodo / Academia metadata (ZENODO_ACADEMIA_METADATA_EN_HU.txt) is a separate file beside the ZIP, not inside it.", "",
          "Requirements: Python 3 with numpy, scipy, sympy, matplotlib; pdflatex (TeX Live) for the PDFs.", "",
          "---", "", "## Magyar", "",
          "### Az eredmény határa (H0, anyagszektor)", "", BOUNDARY_HU, "",
          "### Mi változott az r2-ben", "",
          "1. **Az omega(Phi)-audit javítva.** Az F R/(16 pi) − (∂phi)²/(2 α_Y) alakban, Phi = F = e^{2 phi} Jordan-változóval ∂phi = ∂Phi/(2 Phi), így omega(Phi) = 2 pi/(α_Y Phi), **nem állandó** (az r1 egy fölösleges Phi szorzót tartalmazott). Az út nem állandó omega-jú Bergmann–Wagoner skalár–tenzor elmélet; állandó omega-jú Brans–Dicke-ra (omega = 2 pi/α_Y) csak akkor redukálódik, ha a kinetikus tagot is megszorozzuk F-fel. A gravitációs szektor egyezése önmagában nem bizonyít hatásazonosságot, ha anyagi csatolások is vannak. Kódbeli ellenőrzések a part1()-ben; lásd part1_action_audit.json (F_exp2phi_*).",
          "2. **H0 / nem folyadék anyagszektor-határ** kimondva az absztraktban, az 1. és 2. részben, a következtetésekben, a README-ben és a metaadatban (lásd fent).",
          "3. **A J0337-túlzás megszüntetve.** Az r1 „23,8-szor pontosabb J0337” állítása a MIND A HAT pulzárcsatorna együttes javításának tényezője volt. Az r2 szétválasztja: (a) mind a hat csatorna ÷ f; (b) külön csak-J0337 forgatókönyv (csak a J0337 sigma_Delta ÷ f_J0337, az öt dipólus változatlan), zajmentesen és zajos Monte Carlóval (visszanyerés és téves pozitívok).",
          "4. **Téves pozitív statisztika.** Pontos k/N számok egyoldali 95 %%-os Clopper–Pearson felső korláttal (0/%d értékből < %s), a referenciapont aránya ÉS a bejárt megengedett BD (alpha_Y, EOS) tér maximuma; a Δchi² ≥ 9 és ≥ 25 hagyományos rögzített küszöb, nem pontos gyakorisági 3σ/5σ p-érték (nem beágyazott modellek, diszkrét EOS összetett nullhipotézis, α0² ≥ 0 perem)." % (NMC, hun(pct(cpu(0, NMC), 3))),
          "5. **CPU-k közötti ellenőrzés.** A --check ugyanazon a gépen bájtra azonos marad; az új --check-tol számokat hasonlít össze tűréssel (lásd Reprodukálhatóság).", "",
          "### Fő számok", "",
          "- Referencia α_Y = %s (az A lépés 95 %%-os plafonja, konformis ág), α0 = %s." % (hun(sci(ab, 4)), hun(sci(J["meta"]["alpha0_bench"], 4))),
          "- Hat pulzáros plafonok (R271, EOS-robusztus): BD α_Y ≤ %s (relatív eltérés az A lépéstől %s); TAL II-Fluid α_Y ≤ %s, 1 − γ ≤ %s. Cassini-plafon α_Y ≤ %s. (H0-ra feltételesen.)" % (
              hun(sci(b["BD_R271"]["alphaY"], 4)), hun(sci(J["bounds_check_vs_stepA"]["rel_diff"])), hun(sci(b["TAL_R271"]["alphaY"], 4)), hun(sci(b["TAL_R271"]["one_minus_gamma"], 3)), hun(sci(J["benchmark_admissible"]["cassini_cap"], 4))),
          "- Következmény az A és B lépésre: a 6-pulzáros plafon és a BepiColombo előregisztrált 1 − γ ≤ 7,48×10^−6 plafonja a II-Conf ágé; II-Fluid ágon a megfelelő plafon %s." % hun(sci(b["TAL_R271"]["one_minus_gamma"], 3)),
          "- 2. rész, előjeles eltérések a referenciapontban (6 EOS, 1,0–2,0 M_nap): |ΔM/M|, |Δz_s| ≲ 10^−5, |ΔR| ≲ 1,6×10^−4 km, |ΔΛ/Λ| ≲ 10^−5: 10^3–10^6-szor a NICER- és GW-pontosság alatt.",
          "- EOS-könyvtár: %d / %d EOS megengedett; s(1,4401 M_nap) tartománya %s–%s, így egyetlen megengedett EOS sem felezi s_A-t." % (lib["n_admissible"], lib["n_members"], hun("%.4f" % lib["s144_range"][0]), hun("%.4f" % lib["s144_range"][1])),
          "- A mai valós adatok: chi²_GR = chi²_BD = chi²_TAL = %s (8 adatpont) — nincs preferencia." % hun("%.3f" % J["real_data_fit"]["GR"]["chi2"]), "",
          "### Pontossági követelmény: mind a hat csatorna, illetve csak a J0337 (zajmentes, EOS-robusztus, BD újraillesztve)", "",
          "| javított csatornák | gamma | f Δchi²=9-hez | f Δchi²=25-höz | sigma_Delta 9-hez |", "|---|---|---|---|---|",
          "| mind a hat pulzárcsatorna ÷ f | MORE | %s | %s | %s |" % (hun("%.2f" % a6["f_3s"]), hun("%.0f" % a6["f_5s"]), hun(sci(a6["sigma_Delta_3s"], 3))),
          "| mind a hat pulzárcsatorna ÷ f | Cassini | %.0f | %.0f | %s |" % (pr["all6_CUR"]["f_3s"], pr["all6_CUR"]["f_5s"], hun(sci(pr["all6_CUR"]["sigma_Delta_3s"], 3))),
          "| csak a J0337 sigma_Delta ÷ f_J0337 | MORE | %s | %s | %s |" % (hun("%.2f" % j6["f_3s"]), ("%.0f" % j5) if j5 else "nem érhető el", hun(sci(j6["sigma_Delta_3s"], 3))),
          "| csak a J0337 sigma_Delta ÷ f_J0337 | Cassini | nem érhető el (max Δchi² = %s) | nem érhető el | – |" % hun("%.3f" % pr["j0337_CUR"]["max_dchi2"]), "",
          "A csak-J0337 eset MORE mellett Δchi² = %s értéknél telítődik; a hatcsatornás %s tényezőt csak a J0337-re alkalmazva Δchi² = %s < 9. A Δchi² = 25 a J0337 egymagában %s." % (
              hun("%.3f" % j6["max_dchi2"]), hun("%.2f" % a6["f_3s"]), hun("%.3f" % j6["dchi2_at_all6_f3s"]), "elérhető" if j5 else "nem érhető el"), "",
          "### 3. rész — zavaró paraméterek újraillesztése (igaz modell TAL, BD illesztve; EOS-robusztus minimum hat igaz EOS-ra)", "",
          "| megfigyelés-készlet | MORE előtte | MORE utána | GR utána | MORE+P10 előtte | MORE+P10 utána | GR utána | MORE+J0337 f=%s előtte | utána | GR utána |" % hun("%.1f" % K9), "|---|---|---|---|---|---|---|---|---|---|"]
    for st in SETS:
        cells = [SET_HU[st]]
        for sc in ("MORE", "MORE_P10", "MORE_J0337f9"): cells += [hun(sci(x)) for x in p3row(J, sc, st)]
        L.append("| " + " | ".join(cells) + " |")
    L += ["", "Az egycsatornás készleteket a BD pontosan elnyeli (α0² → α0²/2 J0337-re, α0²/4 dipólusokra). Csak az eltérő s_A-hatványú csatornák kombinációja él túl, főleg a γ + SEP.", "",
          "### 4. rész — háromirányú szimulált adatpróba (soronként %d realizáció; pontos számok)" % NMC, "",
          "| forgatókönyv | igaz | TAL-állítás Δchi²≥9 k/N | arány vagy 95 %-os felső korlát | TAL-állítás ≥25 k/N | arány vagy 95 %-os felső korlát | medián Δchi²(BD − TAL) |", "|---|---|---|---|---|---|---|"]
    for sc in SC4:
        for tr in ("TAL", "GR", "BD"):
            r = p4(J, sc, tr); n = r["N"]
            c9 = hun(pct(r["TALclaim_3s"])) if tr == "TAL" else "≤ " + hun(pct(r["TALclaim_3s_cp95_upper"], 3))
            c25 = hun(pct(r["TALclaim_5s"])) if tr == "TAL" else "≤ " + hun(pct(r["TALclaim_5s_cp95_upper"], 3))
            L.append("| %s | %s | %d/%d | %s | %d/%d | %s | %s |" % (scn(J, sc), tr, r["TALclaim_3s_k"], n, c9, r["TALclaim_5s_k"], n, c25, hun("%.2f" % r["dchi2_BD_minus_TAL_p50"])))
    L += ["", "### Téves TAL-állítások a bejárt megengedett BD-téren", "",
          "BD-adatok 16 α_Y értéknél (3×10^−6 … Cassini-plafon), az igaz EOS a könyvtárból (3000 futás) és mind a hat nevesített EOS-ra (egyenként 1000 futás); GR-adatok 4000 + 6×1000. Megengedett = α_Y ≤ a BD hat pulzáros plafonja.", "",
          "| forgatókönyv | tér | N | k (≥9) | 95 %-os felső korlát | legrosszabb cella k/N (α_Y, EOS) | k (≥25) | az állítási statisztika empirikus 99,865 %-os kvantilise |", "|---|---|---|---|---|---|---|---|"]
    for sc in SCS:
        for lab, tx in (("allowed", "BD, α_Y ≤ BD-plafon"), ("cassini", "BD, α_Y ≤ Cassini-plafon"), ("GR", "GR")):
            rec = FS[sc + "|" + lab]; m = rec["max_cell"]
            L.append("| %s | %s | %d | %d | ≤ %s | %d/%d (%s, %s) | %d | %s |" % (scn(J, sc), tx, rec["N"], rec["k3"], hun(pct(rec["cp95_upper3"], 3)), m["k3"], m["N"], hun(sci(m["alphaY"], 3)) if m["alphaY"] > 0 else "–", m["eos_mode"], rec["k5"], hun("%.2f" % rec["S_q_99p865"])))
    L += ["", "Referenciapont: 0/%d értékből < %s (95 %%-os Clopper–Pearson), soha nem „nulla”. A bejárt megengedett BD-tér legrosszabb cellája: %d/%d = %s (%s, alpha_Y = %s, EOS %s). A megengedett BD-térre összevonva: %d/%d = %s (felső korlát %s); igaz GR összevonva %d/%d (felső korlát %s). MORE+P10 legrosszabb megengedett cellája: %d/%d = %s alpha_Y = %s mellett (%s)." % (
              NMC, hun(pct(cpu(0, NMC), 3)), am["k3"], am["N"], hun(pct(am["rate3"], 2)), scn(J, allmax), hun(sci(am["alphaY"], 3)), am["eos_mode"], tk, tn, hun(pct(tk / tn, 3)), hun(pct(cpu(tk, tn), 3)), gk, gn, hun(pct(cpu(gk, gn), 3)),
              p10["k3"], p10["N"], hun(pct(p10["rate3"], 2)), hun(sci(p10["alphaY"], 3)), p10["eos_mode"]),
          "A Δchi² ≥ 9 és ≥ 25 hagyományos rögzített küszöb (az egyparaméteres Gauss-féle 3σ / 5σ értékek), nem pontos gyakorisági p-érték; az 5σ farok (2,9×10^−7) kb. 10^5 futással nem oldható fel, csak korlátozható.", "",
          "### Reprodukálhatóság (--check és --check-tol)", "",
          "- A python3 tal_vs_bd_separation.py --check mindent újraszámol egy ideiglenes mappába, és minden kimenettől **bájtra azonosságot** vár; az író gépen (azonos CPU / BLAS-építés) determinisztikus.",
          "- A python3 tal_vs_bd_separation.py --check-tol újraszámol, és a számokat tűréssel hasonlítja össze: a kivonással képzett, nullához közeli maradékoszlopok (rögzített tömegű Δz, ΔΛ, ΔR, ΔM, phi0_resid) abszolút 1e-10, minden más szám (M, R, s_TAL/s_BD, korlátok, Δchi², állítási darabszámok és arányok) relatív 1e-9 tűréssel; a PNG-ket csak megléttel és mérettel.",
          "- Más CPU- vagy BLAS-építésen a kivonással képzett maradékokban (Δz, ΔΛ, phi0_resid) apró, ~1e-11 nagyságú lebegőpontos kioltási eltérések előfordulhatnak, miközben a fizikai megfigyelhetők (M, R, s_TAL/s_BD, korlátok, Δchi²) gépi pontossággal egyeznek; ilyenkor a --check helyett a --check-tol használandó.",
          "- A python3 build_docs.py --check újraépíti a PDF-eket (pdflatex, rögzített időbélyegek) és bájtra összeveti; a python3 build_texts.py --check a README.md, LICENSE_NOTICE.txt és inputs/INPUT_SOURCES.txt fájlokat veti össze.",
          "- Futásidő: a számítás kb. 60–90 perc (az EOS-könyvtár kb. 10 perc).", "",
          "### Fájlok", "",
          "- tal_vs_bd_separation_r2_EN.pdf, tal_vs_bd_separation_r2_HU.pdf — a tanulmány angolul és magyarul.",
          "- tal_vs_bd_separation.py, tvb_core.py — minden számítás; build_docs.py — LaTeX-források és PDF-ek; build_texts.py — ez a README, a LICENSE_NOTICE.txt és az inputs/INPUT_SOURCES.txt.",
          "- part1_action_audit.json, part2_*.csv, part3_refit_survival.csv, part4_*.csv (összegzés, visszanyerési görbék, false_positive_scan, precision_requirements), eos_library.csv, tal_vs_bd_numbers.json, fig1–fig6 (_EN / _HU).",
          "- inputs/ — korábbi bemenetek változatlan másolatai, SHA-256 az inputs/INPUT_SOURCES.txt fájlban.",
          "- SHA256SUMS — kicsomagolás után: sha256sum -c SHA256SUMS.",
          "- A bemásolható Zenodo / Academia metaadat (ZENODO_ACADEMIA_METADATA_EN_HU.txt) külön fájl a ZIP mellett, nem a ZIP-ben.", "",
          "Szükséges: Python 3 (numpy, scipy, sympy, matplotlib); pdflatex (TeX Live) a PDF-ekhez.", ""]
    T["README.md"] = "\n".join(L)
    T["LICENSE_NOTICE.txt"] = "\n".join([LIC_EN, "", LIC_HU, "", "https://creativecommons.org/licenses/by-nc/4.0/", ""])
    I = ["Input sources / Bemenetek forrása", "These files are unchanged, byte-identical copies. / Ezek változatlan, bájtra azonos másolatok.", ""]
    for p, src, role in INPUTS:
        I += ["%s  %s" % (sha(os.path.join(HERE, p)), p), "    source / forrás: %s" % src, "    role / szerep: %s" % role, ""]
    T["inputs/INPUT_SOURCES.txt"] = "\n".join(I)
    # ------------------------------------------------------------------ metadata (standalone, never inside the ZIP)
    kw_en = "Time Attraction Law; TAL; scalar-tensor gravity; Brans-Dicke; Bergmann-Wagoner; Damour-Esposito-Farese; non-minimal matter coupling; neutron stars; sensitivities; strong equivalence principle; dipole radiation; binary pulsars; PSR J0337+1715; Cassini; BepiColombo; model selection; Clopper-Pearson; simulated data"
    kw_hu = "idővonzás törvénye; TAL; skalár-tenzor gravitáció; Brans-Dicke; Bergmann-Wagoner; Damour-Esposito-Farese; nem minimális anyagcsatolás; neutroncsillagok; érzékenységek; erős ekvivalencia-elv; dipólussugárzás; kettős pulzárok; PSR J0337+1715; Cassini; BepiColombo; modellválasztás; Clopper-Pearson; szimulált adatok"
    rj = lambda sc: p4(J, sc, "TAL")
    M = ["ZENODO / ACADEMIA METADATA — copy-paste (EN + HU)", "This file is kept beside the ZIP; it is not part of the ZIP. / Ez a fájl a ZIP mellett van, nem része a ZIP-nek.", "",
         "Upload file: TAL_vs_BD_szetvalasztas_2026-12-13_r2_EN_HU.zip", "Resource type: Publication / Report", "Version: r2", "Publication date: 2026-12-13",
         "Creator: Szabolcsi, David (ORCID: 0009-0005-6300-074X)", "License: Creative Commons Attribution Non Commercial 4.0 International (CC BY-NC 4.0)", "Language: English, Hungarian", "",
         "Related identifiers (cites / references):", "  10.5281/zenodo.23639084 (V23, Formulation II)", "  10.5281/zenodo.23727585 (V26, branch II-Fluid vs II-Conf)",
         "  10.5281/zenodo.23960821", "  10.5281/zenodo.23964973", "  10.5281/zenodo.25154786 (BepiColombo pre-registration)", "",
         "==================== ENGLISH ====================", "",
         "TITLE:", "Separating the Time Attraction Law from GR and the matched Brans–Dicke control: action audit, nuisance refitting and a three-way simulated-data test (r2)", "",
         "DESCRIPTION:",
         "BOUNDARY: " + BOUNDARY_EN + " "
         "Which branch of the Time Attraction Law (TAL) is actually different from Brans–Dicke, and can the difference be measured? An action-level audit of every "
         "TAL branch shows that the conformal branch (H-noV, II-Conf) is Jordan–Fierz–Brans–Dicke, the bare-mass branch is massive Brans–Dicke and the ξφ²R term maps "
         "to Damour–Esposito-Farèse; the F = e^{2φ} route is a Bergmann–Wagoner theory with non-constant ω(Φ) = 2π/(α_Y Φ), Φ = F (constant-ω Brans–Dicke only if the kinetic term is also multiplied by F; r2 corrects an algebra error of r1). "
         "The only fully defined branch that differs is II-Fluid, L_m = −e^{−φ}ε(n), with ΔL = 3pφ + O(φ²): it vanishes for dust and halves every neutron-star sensitivity exactly (s_TAL = s_BD/2, Tolman identity). II-Fluid is a non-metric member "
         "of the known f(φ)L_m class, not a new theory class. Signed differences in mass, radius, redshift and tidal deformability at identical parameters are "
         "below 10^−5. Six-pulsar caps (conditional on H0): BD α_Y ≤ %s, TAL II-Fluid α_Y ≤ %s (1 − γ ≤ %s). After refitting the EOS (%d admissible EOSs), the "
         "pulsar masses and the GM calibration, every single-channel difference is absorbed by Brans–Dicke; only channel combinations (mainly γ + SEP) survive. "
         "Precision requirements are separated: with MORE, Δχ² = 9 (noiseless) needs ALL SIX pulsar channels improved together by a factor %.1f (25: %.0f), whereas improving only the J0337+1715 SEP error needs a factor %.1f and saturates at Δχ² = %.2f, so Δχ² = 25 is %s by J0337 alone. "
         "In %d-realization three-way simulations (TAL, GR, BD truths) with the conventional thresholds Δχ² ≥ 9 / ≥ 25 (not exact frequentist 3σ/5σ p-values), a TAL claim is reached in 0/%d runs with today's precisions and with BepiColombo, "
         "in %s with BepiColombo plus 10× pulsar precision and in %s with 100×. False TAL claims: 0/%d at the benchmark (95 %% Clopper–Pearson upper bound < %s); the worst cell over the scanned allowed BD (α_Y, EOS) space is %s (%d/%d), pooled %s (upper bound %s). "
         "Today's real data give identical χ² for GR, BD and TAL. Deterministic scripts with --check and --check-tol, SHA256SUMS, English and Hungarian PDFs." % (
             sci(b["BD_R271"]["alphaY"], 3), sci(b["TAL_R271"]["alphaY"], 3), sci(b["TAL_R271"]["one_minus_gamma"], 3), lib["n_admissible"],
             a6["f_3s"], a6["f_5s"], j6["f_3s"], j6["max_dchi2"], "reachable" if j5 else "not reachable",
             NMC, NMC, pct(rj("MORE_P10")["TALclaim_3s"]), pct(rj("MORE_P100")["TALclaim_3s"]), NMC, pct(cpu(0, NMC), 3), pct(am["rate3"], 2), am["k3"], am["N"], pct(tk / tn, 3), pct(cpu(tk, tn), 3)), "",
         "KEYWORDS:", kw_en, "", "LICENSE LINE:", LIC_EN, "",
         "==================== MAGYAR ====================", "",
         "CÍM:", "Az idővonzás törvényének (TAL) szétválasztása a GR-től és az illesztett Brans–Dicke-kontrolltól: hatásaudit, zavaró paraméterek újraillesztése és háromirányú szimulált adatpróba (r2)", "",
         "LEÍRÁS:",
         "HATÁR: " + BOUNDARY_HU + " "
         "Melyik TAL-ág tér el ténylegesen a Brans–Dicke-elmélettől, és mérhető-e a különbség? A TAL összes ágának hatásszintű auditja szerint a konformis ág "
         "(H-noV, II-Conf) Jordan–Fierz–Brans–Dicke, a csupasz tömeges ág tömeges Brans–Dicke, a ξφ²R tag Damour–Esposito-Farèse-re képeződik; az F = e^{2φ} út "
         "Bergmann–Wagoner-elmélet nem állandó ω(Φ) = 2π/(α_Y Φ) értékkel, Φ = F (állandó ω-jú Brans–Dicke csak akkor, ha a kinetikus tagot is szorozza F; az r2 egy r1-beli algebrai hibát javít). "
         "Az egyetlen pontosan definiált, eltérő ág a II-Fluid, L_m = −e^{−φ}ε(n), ΔL = 3pφ + O(φ²): porra eltűnik, és "
         "minden neutroncsillag-érzékenységet pontosan felez (s_TAL = s_BD/2, Tolman-azonosság). A II-Fluid az ismert f(φ)L_m osztály nem metrikus tagja, nem új "
         "elméletosztály. Az azonos paraméterek melletti előjeles eltérések tömegben, sugárban, vöröseltolódásban és árapály-deformálhatóságban 10^−5 alattiak. "
         "Hat pulzáros plafonok (H0-ra feltételesen): BD α_Y ≤ %s, TAL II-Fluid α_Y ≤ %s (1 − γ ≤ %s). Az EOS (%d megengedett EOS), a pulzártömegek és a GM-kalibráció "
         "újraillesztése után minden egycsatornás eltérést elnyel a Brans–Dicke; csak a csatornák kombinációja (főleg γ + SEP) él túl. "
         "A pontossági követelmények szétválasztva: MORE mellett a Δχ² = 9 (zajmentesen) MIND A HAT pulzárcsatorna együttes %s-szoros javítását kívánja (25: %s), a csak a J0337+1715 SEP-hibáját javító forgatókönyv %s-szoros javítást, és Δχ² = %s-nél telítődik, így a Δχ² = 25 a J0337 egymagában %s. "
         "A soronként %d realizációs háromirányú szimulációban (igaz TAL, GR, BD) a hagyományos Δχ² ≥ 9 / ≥ 25 küszöbökkel (nem pontos gyakorisági 3σ/5σ p-értékek) TAL-állítás a mai pontosságokkal és BepiColombóval 0/%d futásban jön létre, "
         "BepiColombo + 10× pulzárpontosság mellett %s, 100× mellett %s arányban. Téves TAL-állítás: 0/%d a referenciapontban (95 %%-os Clopper–Pearson felső korlát < %s); a bejárt megengedett BD (α_Y, EOS) tér legrosszabb cellája %s (%d/%d), összevonva %s (felső korlát %s). "
         "A mai valós adatok a GR-re, BD-re és TAL-ra azonos χ²-et adnak. Determinisztikus szkriptek --check és --check-tol móddal, SHA256SUMS, angol és magyar PDF." % (
             hun(sci(b["BD_R271"]["alphaY"], 3)), hun(sci(b["TAL_R271"]["alphaY"], 3)), hun(sci(b["TAL_R271"]["one_minus_gamma"], 3)), lib["n_admissible"],
             hun("%.1f" % a6["f_3s"]), hun("%.0f" % a6["f_5s"]), hun("%.1f" % j6["f_3s"]), hun("%.2f" % j6["max_dchi2"]), "elérhető" if j5 else "nem érhető el",
             NMC, NMC, hun(pct(rj("MORE_P10")["TALclaim_3s"])), hun(pct(rj("MORE_P100")["TALclaim_3s"])), NMC, hun(pct(cpu(0, NMC), 3)), hun(pct(am["rate3"], 2)), am["k3"], am["N"], hun(pct(tk / tn, 3)), hun(pct(cpu(tk, tn), 3))), "",
         "KULCSSZAVAK:", kw_hu, "", "LICENCSOR:", LIC_HU, ""]
    T["ZENODO_ACADEMIA_METADATA_EN_HU.txt"] = "\n".join(M)
    return T

def main():
    T = texts(load())
    if "--check" in sys.argv:
        META = "ZENODO_ACADEMIA_METADATA_EN_HU.txt"   # kept beside the ZIP, absent after unzipping
        if not os.path.exists(os.path.join(HERE, META)):
            T.pop(META); print("note:", META, "is not in the package (it is kept beside the ZIP)")
        bad = [k for k, v in T.items() if open(os.path.join(HERE, k), "rb").read() != v.encode("utf-8")]
        print("build_texts --check:", "OK (%d files identical)" % len(T) if not bad else "MISMATCH " + ", ".join(bad))
        sys.exit(1 if bad else 0)
    for k, v in T.items():
        with open(os.path.join(HERE, k), "w", encoding="utf-8", newline="\n") as f: f.write(v)
        print("written", k)

if __name__ == "__main__":
    main()
