# Separating TAL (branch II-Fluid) from GR and the matched Brans–Dicke control — r2

# Az idővonzás törvényének (TAL, II-Fluid ág) szétválasztása a GR-től és az illesztett Brans–Dicke-kontrolltól — r2

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

Date / Dátum: 2026-12-13 · Revision r2 / r2 változat · Research computation, not peer reviewed. / Kutatási számítás, nem lektorált.

---

## English

### Boundary of the result (H0, matter sector)

Photons, atomic clocks and non-fluid test bodies are NOT derived from the fluid action L_m = -e^{-phi} eps(n). The gamma calibration (Cassini, MORE) and the gamma + SEP discriminator are therefore a conditional H0-level model test (assuming that non-fluid clocks and light follow g_mu_nu), not a closed multi-sector theory derived from one variational principle.

### What changed in r2

1. **omega(Phi) audit corrected.** For F R/(16 pi) − (∂phi)²/(2 α_Y) with Jordan variable Phi = F = e^{2 phi}, ∂phi = ∂Phi/(2 Phi), hence omega(Phi) = 2 pi/(α_Y Phi), **not constant** (r1 contained a spurious extra factor Phi). The route is a non-constant-omega Bergmann–Wagoner scalar-tensor theory; it reduces to constant-omega Brans–Dicke (omega = 2 pi/α_Y) only if the kinetic term is also multiplied by F. Equality of the gravitational sector does not establish action identity once matter couplings are included. Code assertions in part1(); see part1_action_audit.json (F_exp2phi_*).
2. **H0 / non-fluid matter boundary** stated in the abstract, Part 1, Part 2, conclusions, README and metadata (see above).
3. **J0337 overstatement removed.** r1's "23.8× better J0337" was the factor for improving ALL SIX pulsar channels together. r2 separates (a) all six channels ÷ f and (b) a dedicated J0337-only scenario (only sigma_Delta of J0337 ÷ f_J0337, the five dipoles unchanged), noiseless and with noisy Monte Carlo (recovery and false positives).
4. **False-positive statistics.** Exact counts k/N with one-sided 95 % Clopper–Pearson upper bounds (0/4000 gives < 0.075 %), benchmark rate AND the maximum over the scanned allowed BD (alpha_Y, EOS) space; Δchi² ≥ 9 and ≥ 25 are conventional fixed thresholds, not exact frequentist 3σ/5σ p-values (non-nested models, discrete EOS composite null, boundary α0² ≥ 0).
5. **Cross-CPU check.** --check stays byte-identical on the same machine; new --check-tol compares numbers with tolerances (see Reproducibility).

### Key numbers

- Benchmark α_Y = 4.699×10^-5 (Step A 95 % cap, conformal branch), α0 = -1.934×10^-3.
- Six-pulsar caps (R271, EOS-robust): BD α_Y ≤ 4.699×10^-5 (relative difference to Step A 4.5×10^-8); TAL II-Fluid α_Y ≤ 9.900×10^-5, 1 − γ ≤ 1.58×10^-5. Cassini cap α_Y ≤ 1.571×10^-4. (Conditional on H0.)
- Consequence for Steps A/B: the 6-pulsar cap and the BepiColombo pre-registered cap 1 − γ ≤ 7.48×10^−6 belong to II-Conf; for II-Fluid the corresponding cap is 1.58×10^-5.
- Part 2 signed differences at the benchmark (6 EOSs, 1.0–2.0 M_sun): |ΔM/M|, |Δz_s| ≲ 10^−5, |ΔR| ≲ 1.6×10^−4 km, |ΔΛ/Λ| ≲ 10^−5: 10^3–10^6 times below NICER and GW precision.
- EOS library: 106 of 106 EOSs admissible; s(1.4401 M_sun) spans 0.1341–0.1991, so no admissible EOS halves s_A.
- Today's real data: chi²_GR = chi²_BD = chi²_TAL = 2.538 (8 data points) — no preference.

### Precision requirement: all six channels versus J0337 alone (noiseless, EOS-robust, BD refitted)

| improved channels | gamma | f for Δchi²=9 | f for Δchi²=25 | sigma_Delta for 9 |
|---|---|---|---|---|
| all six pulsar channels ÷ f | MORE | 23.81 | 219 | 3.99×10^-8 |
| all six pulsar channels ÷ f | Cassini | 138 | 261 | 6.90×10^-9 |
| only J0337 sigma_Delta ÷ f_J0337 | MORE | 32.80 | unreachable | 2.90×10^-8 |
| only J0337 sigma_Delta ÷ f_J0337 | Cassini | unreachable (max Δchi² = 0.028) | unreachable | – |

J0337-only with MORE saturates at Δchi² = 9.321 (plateau); at the all-six factor 23.81 applied to J0337 only, Δchi² = 8.734 < 9. Δchi² = 25 is not reachable by J0337 alone.

### Part 3 — nuisance refitting (TAL truth, BD fitted; EOS-robust minimum over six truth EOSs)

| observable set | MORE pre | MORE post | GR post | MORE+P10 pre | MORE+P10 post | GR post | MORE+J0337 f=32.8 pre | post | GR post |
|---|---|---|---|---|---|---|---|---|---|
| gamma only | 0 | 0 | 5.6×10^1 | 0 | 0 | 5.6×10^1 | 0 | 0 | 5.6×10^1 |
| J0337 SEP only | 3.1×10^-1 | 0 | 3.1×10^-1 | 3.1×10^1 | 0 | 3.1×10^1 | 3.3×10^2 | 0 | 3.3×10^2 |
| J1738 dipole only | 4.1×10^-3 | 0 | 4.5×10^-4 | 4.1×10^-1 | 0 | 4.5×10^-2 | 4.1×10^-3 | 0 | 4.5×10^-4 |
| 5 dipole systems | 5.4×10^-2 | 0 | 6.0×10^-3 | 5.4×10^0 | 0 | 6.0×10^-1 | 5.4×10^-2 | 0 | 6.0×10^-3 |
| SEP + 5 dipoles | 3.6×10^-1 | 3.0×10^-4 | 3.1×10^-1 | 3.6×10^1 | 3.0×10^-2 | 3.1×10^1 | 3.3×10^2 | 3.0×10^-4 | 3.3×10^2 |
| gamma + SEP | 3.1×10^-1 | 1.2×10^-1 | 5.6×10^1 | 3.1×10^1 | 4.1×10^0 | 8.7×10^1 | 3.3×10^2 | 5.8×10^0 | 3.9×10^2 |
| gamma + 5 dipoles | 5.4×10^-2 | 5.4×10^-3 | 5.6×10^1 | 5.4×10^0 | 5.0×10^-1 | 5.7×10^1 | 5.4×10^-2 | 5.4×10^-3 | 5.6×10^1 |
| gamma + SEP + 5 dip. + R | 3.6×10^-1 | 2.8×10^-1 | 5.6×10^1 | 3.6×10^1 | 7.0×10^0 | 8.7×10^1 | 3.3×10^2 | 9.0×10^0 | 3.9×10^2 |

Single-channel sets are absorbed exactly (BD refits α0² → α0²/2 for J0337, α0²/4 for dipoles). Only combinations of channels with different s_A powers survive, mainly γ + SEP.

### Part 4 — three-way simulated-data test (4000 realizations per row; exact counts)

| scenario | truth | TAL claim Δchi²≥9 k/N | rate or 95 % upper bound | TAL claim ≥25 k/N | rate or 95 % upper bound | median Δchi²(BD − TAL) |
|---|---|---|---|---|---|---|
| CUR | TAL | 0/4000 | 0.00 % | 0/4000 | 0.00 % | 0.00 |
| CUR | GR | 0/4000 | ≤ 0.075 % | 0/4000 | ≤ 0.075 % | 0.00 |
| CUR | BD | 0/4000 | ≤ 0.075 % | 0/4000 | ≤ 0.075 % | -0.04 |
| MORE | TAL | 0/4000 | 0.00 % | 0/4000 | 0.00 % | 0.39 |
| MORE | GR | 0/4000 | ≤ 0.075 % | 0/4000 | ≤ 0.075 % | 0.00 |
| MORE | BD | 0/4000 | ≤ 0.075 % | 0/4000 | ≤ 0.075 % | -0.47 |
| MORE+P10 | TAL | 1925/4000 | 48.12 % | 23/4000 | 0.57 % | 8.74 |
| MORE+P10 | GR | 0/4000 | ≤ 0.075 % | 0/4000 | ≤ 0.075 % | 0.00 |
| MORE+P10 | BD | 4/4000 | ≤ 0.229 % | 0/4000 | ≤ 0.075 % | -16.22 |
| MORE+P100 | TAL | 3674/4000 | 91.85 % | 1868/4000 | 46.70 % | 24.03 |
| MORE+P100 | GR | 0/4000 | ≤ 0.075 % | 0/4000 | ≤ 0.075 % | 0.00 |
| MORE+P100 | BD | 1/4000 | ≤ 0.119 % | 0/4000 | ≤ 0.075 % | -82.88 |
| MORE+J0337 f=32.8 | TAL | 2575/4000 | 64.38 % | 127/4000 | 3.17 % | 11.37 |
| MORE+J0337 f=32.8 | GR | 0/4000 | ≤ 0.075 % | 0/4000 | ≤ 0.075 % | 0.00 |
| MORE+J0337 f=32.8 | BD | 3/4000 | ≤ 0.194 % | 0/4000 | ≤ 0.075 % | -20.26 |
| MORE+J0337 f=1000 | TAL | 2641/4000 | 66.03 % | 155/4000 | 3.88 % | 11.76 |
| MORE+J0337 f=1000 | GR | 0/4000 | ≤ 0.075 % | 0/4000 | ≤ 0.075 % | 0.00 |
| MORE+J0337 f=1000 | BD | 2/4000 | ≤ 0.157 % | 0/4000 | ≤ 0.075 % | -22.43 |

### False TAL claims over the scanned allowed BD space

BD data at 16 values of α_Y (3×10^−6 … Cassini cap), truth EOS from the library (3000 runs) and each of the six named EOSs (1000 runs each); GR data 4000 + 6×1000. Allowed = α_Y ≤ BD six-pulsar cap.

| scenario | space | N | k (≥9) | 95 % upper bound | worst cell k/N (α_Y, EOS) | k (≥25) | empirical 99.865 % quantile of claim statistic |
|---|---|---|---|---|---|---|---|
| MORE | BD, α_Y ≤ BD cap | 99000 | 0 | ≤ 0.003 % | 0/3000 (3.00×10^-6, lib) | 0 | 2.41 |
| MORE | BD, α_Y ≤ Cassini cap | 144000 | 5 | ≤ 0.007 % | 1/1000 (1.21×10^-4, MPA1) | 0 | 4.88 |
| MORE | GR | 10000 | 0 | ≤ 0.030 % | 0/4000 (–, lib) | 0 | 0.75 |
| MORE+P10 | BD, α_Y ≤ BD cap | 99000 | 24 | ≤ 0.034 % | 2/1000 (2.48×10^-5, MPA1) | 0 | 6.30 |
| MORE+P10 | BD, α_Y ≤ Cassini cap | 144000 | 28 | ≤ 0.027 % | 2/1000 (2.48×10^-5, MPA1) | 0 | 5.85 |
| MORE+P10 | GR | 10000 | 0 | ≤ 0.030 % | 0/4000 (–, lib) | 0 | 2.63 |
| MORE+P100 | BD, α_Y ≤ BD cap | 99000 | 11 | ≤ 0.018 % | 3/3000 (1.46×10^-5, lib) | 0 | 5.32 |
| MORE+P100 | BD, α_Y ≤ Cassini cap | 144000 | 11 | ≤ 0.013 % | 3/3000 (1.46×10^-5, lib) | 0 | 4.81 |
| MORE+P100 | GR | 10000 | 0 | ≤ 0.030 % | 0/4000 (–, lib) | 0 | 1.11 |
| MORE+J0337 f=32.8 | BD, α_Y ≤ BD cap | 99000 | 38 | ≤ 0.050 % | 3/1000 (1.90×10^-5, H4) | 0 | 6.67 |
| MORE+J0337 f=32.8 | BD, α_Y ≤ Cassini cap | 144000 | 38 | ≤ 0.035 % | 3/1000 (1.90×10^-5, H4) | 0 | 6.03 |
| MORE+J0337 f=32.8 | GR | 10000 | 0 | ≤ 0.030 % | 0/4000 (–, lib) | 0 | 1.53 |
| MORE+J0337 f=1000 | BD, α_Y ≤ BD cap | 99000 | 29 | ≤ 0.040 % | 2/1000 (1.90×10^-5, SLy) | 0 | 6.67 |
| MORE+J0337 f=1000 | BD, α_Y ≤ Cassini cap | 144000 | 30 | ≤ 0.028 % | 2/1000 (1.90×10^-5, SLy) | 0 | 6.14 |
| MORE+J0337 f=1000 | GR | 10000 | 0 | ≤ 0.030 % | 0/4000 (–, lib) | 0 | 0.05 |

Benchmark point: 0/4000 gives < 0.075 % (95 % Clopper–Pearson), never "zero". Worst scanned allowed BD cell: 3/1000 = 0.30 % (MORE+J0337 f=32.8, alpha_Y = 1.90×10^-5, EOS H4). Pooled over the allowed BD space: 102/495000 = 0.021 % (upper bound 0.024 %); GR truth pooled 0/50000 (upper bound 0.006 %). MORE+P10 worst allowed cell: 2/1000 = 0.20 % at alpha_Y = 2.48×10^-5 (MPA1).
Δchi² ≥ 9 and ≥ 25 are conventional fixed thresholds (Gaussian one-parameter 3σ / 5σ values), not exact frequentist p-values; the 5σ tail (2.9×10^−7) cannot be resolved with ~10^5 runs and is only bounded.

### Reproducibility (--check and --check-tol)

- python3 tal_vs_bd_separation.py --check recomputes everything into a temporary folder and requires every output to be **byte-identical**; it is deterministic on the machine that wrote the files (same CPU / BLAS build).
- python3 tal_vs_bd_separation.py --check-tol recomputes and compares numbers with tolerances: subtracted, near-zero residual columns (Δz, ΔΛ, ΔR, ΔM at fixed mass, phi0_resid) with an absolute tolerance of 1e-10; every other number (M, R, s_TAL/s_BD, bounds, Δchi², claim counts and rates) with a relative tolerance of 1e-9; PNG files only by presence and size.
- On a different CPU or BLAS build, tiny ~1e-11 floating-point cancellation differences can occur in subtracted residuals (Δz, ΔΛ, phi0_resid) while the physical observables (M, R, s_TAL/s_BD, bounds, Δchi²) match to machine precision; in that case use --check-tol instead of --check.
- python3 build_docs.py --check rebuilds the PDFs (pdflatex, fixed timestamps) and compares bytes; python3 build_texts.py --check compares README.md, LICENSE_NOTICE.txt and inputs/INPUT_SOURCES.txt.
- Runtime: about 60–90 minutes for the full computation (EOS library about 10 minutes).

### Files

- tal_vs_bd_separation_r2_EN.pdf, tal_vs_bd_separation_r2_HU.pdf — the papers.
- tal_vs_bd_separation.py, tvb_core.py — all computations; build_docs.py — LaTeX sources and PDFs; build_texts.py — this README, LICENSE_NOTICE.txt, inputs/INPUT_SOURCES.txt.
- part1_action_audit.json, part2_*.csv, part3_refit_survival.csv, part4_*.csv (summary, recovery curves, false_positive_scan, precision_requirements), eos_library.csv, tal_vs_bd_numbers.json, fig1–fig6 (_EN / _HU).
- inputs/ — unchanged copies of earlier inputs with SHA-256 in inputs/INPUT_SOURCES.txt.
- SHA256SUMS — check with sha256sum -c SHA256SUMS after unzipping.
- The copy-paste Zenodo / Academia metadata (ZENODO_ACADEMIA_METADATA_EN_HU.txt) is a separate file beside the ZIP, not inside it.

Requirements: Python 3 with numpy, scipy, sympy, matplotlib; pdflatex (TeX Live) for the PDFs.

---

## Magyar

### Az eredmény határa (H0, anyagszektor)

A fotonok, az atomórák és a nem folyadék jellegű próbatestek NEM vezethetők le az L_m = -e^{-phi} eps(n) folyadékhatásból. A gamma-kalibráció (Cassini, MORE) és a gamma + SEP diszkriminátor ezért feltételes, H0-szintű modellpróba (feltéve, hogy a nem folyadék jellegű órák és a fény a g_mu_nu metrikát követik), nem egyetlen variációs elvből levezetett, lezárt, többszektoros elmélet.

### Mi változott az r2-ben

1. **Az omega(Phi)-audit javítva.** Az F R/(16 pi) − (∂phi)²/(2 α_Y) alakban, Phi = F = e^{2 phi} Jordan-változóval ∂phi = ∂Phi/(2 Phi), így omega(Phi) = 2 pi/(α_Y Phi), **nem állandó** (az r1 egy fölösleges Phi szorzót tartalmazott). Az út nem állandó omega-jú Bergmann–Wagoner skalár–tenzor elmélet; állandó omega-jú Brans–Dicke-ra (omega = 2 pi/α_Y) csak akkor redukálódik, ha a kinetikus tagot is megszorozzuk F-fel. A gravitációs szektor egyezése önmagában nem bizonyít hatásazonosságot, ha anyagi csatolások is vannak. Kódbeli ellenőrzések a part1()-ben; lásd part1_action_audit.json (F_exp2phi_*).
2. **H0 / nem folyadék anyagszektor-határ** kimondva az absztraktban, az 1. és 2. részben, a következtetésekben, a README-ben és a metaadatban (lásd fent).
3. **A J0337-túlzás megszüntetve.** Az r1 „23,8-szor pontosabb J0337” állítása a MIND A HAT pulzárcsatorna együttes javításának tényezője volt. Az r2 szétválasztja: (a) mind a hat csatorna ÷ f; (b) külön csak-J0337 forgatókönyv (csak a J0337 sigma_Delta ÷ f_J0337, az öt dipólus változatlan), zajmentesen és zajos Monte Carlóval (visszanyerés és téves pozitívok).
4. **Téves pozitív statisztika.** Pontos k/N számok egyoldali 95 %-os Clopper–Pearson felső korláttal (0/4000 értékből < 0,075 %), a referenciapont aránya ÉS a bejárt megengedett BD (alpha_Y, EOS) tér maximuma; a Δchi² ≥ 9 és ≥ 25 hagyományos rögzített küszöb, nem pontos gyakorisági 3σ/5σ p-érték (nem beágyazott modellek, diszkrét EOS összetett nullhipotézis, α0² ≥ 0 perem).
5. **CPU-k közötti ellenőrzés.** A --check ugyanazon a gépen bájtra azonos marad; az új --check-tol számokat hasonlít össze tűréssel (lásd Reprodukálhatóság).

### Fő számok

- Referencia α_Y = 4,699×10^-5 (az A lépés 95 %-os plafonja, konformis ág), α0 = -1,934×10^-3.
- Hat pulzáros plafonok (R271, EOS-robusztus): BD α_Y ≤ 4,699×10^-5 (relatív eltérés az A lépéstől 4,5×10^-8); TAL II-Fluid α_Y ≤ 9,900×10^-5, 1 − γ ≤ 1,58×10^-5. Cassini-plafon α_Y ≤ 1,571×10^-4. (H0-ra feltételesen.)
- Következmény az A és B lépésre: a 6-pulzáros plafon és a BepiColombo előregisztrált 1 − γ ≤ 7,48×10^−6 plafonja a II-Conf ágé; II-Fluid ágon a megfelelő plafon 1,58×10^-5.
- 2. rész, előjeles eltérések a referenciapontban (6 EOS, 1,0–2,0 M_nap): |ΔM/M|, |Δz_s| ≲ 10^−5, |ΔR| ≲ 1,6×10^−4 km, |ΔΛ/Λ| ≲ 10^−5: 10^3–10^6-szor a NICER- és GW-pontosság alatt.
- EOS-könyvtár: 106 / 106 EOS megengedett; s(1,4401 M_nap) tartománya 0,1341–0,1991, így egyetlen megengedett EOS sem felezi s_A-t.
- A mai valós adatok: chi²_GR = chi²_BD = chi²_TAL = 2,538 (8 adatpont) — nincs preferencia.

### Pontossági követelmény: mind a hat csatorna, illetve csak a J0337 (zajmentes, EOS-robusztus, BD újraillesztve)

| javított csatornák | gamma | f Δchi²=9-hez | f Δchi²=25-höz | sigma_Delta 9-hez |
|---|---|---|---|---|
| mind a hat pulzárcsatorna ÷ f | MORE | 23,81 | 219 | 3,99×10^-8 |
| mind a hat pulzárcsatorna ÷ f | Cassini | 138 | 261 | 6,90×10^-9 |
| csak a J0337 sigma_Delta ÷ f_J0337 | MORE | 32,80 | nem érhető el | 2,90×10^-8 |
| csak a J0337 sigma_Delta ÷ f_J0337 | Cassini | nem érhető el (max Δchi² = 0,028) | nem érhető el | – |

A csak-J0337 eset MORE mellett Δchi² = 9,321 értéknél telítődik; a hatcsatornás 23,81 tényezőt csak a J0337-re alkalmazva Δchi² = 8,734 < 9. A Δchi² = 25 a J0337 egymagában nem érhető el.

### 3. rész — zavaró paraméterek újraillesztése (igaz modell TAL, BD illesztve; EOS-robusztus minimum hat igaz EOS-ra)

| megfigyelés-készlet | MORE előtte | MORE utána | GR utána | MORE+P10 előtte | MORE+P10 utána | GR utána | MORE+J0337 f=32,8 előtte | utána | GR utána |
|---|---|---|---|---|---|---|---|---|---|
| csak gamma | 0 | 0 | 5,6×10^1 | 0 | 0 | 5,6×10^1 | 0 | 0 | 5,6×10^1 |
| csak J0337 SEP | 3,1×10^-1 | 0 | 3,1×10^-1 | 3,1×10^1 | 0 | 3,1×10^1 | 3,3×10^2 | 0 | 3,3×10^2 |
| csak J1738 dipólus | 4,1×10^-3 | 0 | 4,5×10^-4 | 4,1×10^-1 | 0 | 4,5×10^-2 | 4,1×10^-3 | 0 | 4,5×10^-4 |
| 5 dipólusrendszer | 5,4×10^-2 | 0 | 6,0×10^-3 | 5,4×10^0 | 0 | 6,0×10^-1 | 5,4×10^-2 | 0 | 6,0×10^-3 |
| SEP + 5 dipólus | 3,6×10^-1 | 3,0×10^-4 | 3,1×10^-1 | 3,6×10^1 | 3,0×10^-2 | 3,1×10^1 | 3,3×10^2 | 3,0×10^-4 | 3,3×10^2 |
| gamma + SEP | 3,1×10^-1 | 1,2×10^-1 | 5,6×10^1 | 3,1×10^1 | 4,1×10^0 | 8,7×10^1 | 3,3×10^2 | 5,8×10^0 | 3,9×10^2 |
| gamma + 5 dipólus | 5,4×10^-2 | 5,4×10^-3 | 5,6×10^1 | 5,4×10^0 | 5,0×10^-1 | 5,7×10^1 | 5,4×10^-2 | 5,4×10^-3 | 5,6×10^1 |
| gamma + SEP + 5 dip. + R | 3,6×10^-1 | 2,8×10^-1 | 5,6×10^1 | 3,6×10^1 | 7,0×10^0 | 8,7×10^1 | 3,3×10^2 | 9,0×10^0 | 3,9×10^2 |

Az egycsatornás készleteket a BD pontosan elnyeli (α0² → α0²/2 J0337-re, α0²/4 dipólusokra). Csak az eltérő s_A-hatványú csatornák kombinációja él túl, főleg a γ + SEP.

### 4. rész — háromirányú szimulált adatpróba (soronként 4000 realizáció; pontos számok)

| forgatókönyv | igaz | TAL-állítás Δchi²≥9 k/N | arány vagy 95 %-os felső korlát | TAL-állítás ≥25 k/N | arány vagy 95 %-os felső korlát | medián Δchi²(BD − TAL) |
|---|---|---|---|---|---|---|
| CUR | TAL | 0/4000 | 0,00 % | 0/4000 | 0,00 % | 0,00 |
| CUR | GR | 0/4000 | ≤ 0,075 % | 0/4000 | ≤ 0,075 % | 0,00 |
| CUR | BD | 0/4000 | ≤ 0,075 % | 0/4000 | ≤ 0,075 % | -0,04 |
| MORE | TAL | 0/4000 | 0,00 % | 0/4000 | 0,00 % | 0,39 |
| MORE | GR | 0/4000 | ≤ 0,075 % | 0/4000 | ≤ 0,075 % | 0,00 |
| MORE | BD | 0/4000 | ≤ 0,075 % | 0/4000 | ≤ 0,075 % | -0,47 |
| MORE+P10 | TAL | 1925/4000 | 48,12 % | 23/4000 | 0,57 % | 8,74 |
| MORE+P10 | GR | 0/4000 | ≤ 0,075 % | 0/4000 | ≤ 0,075 % | 0,00 |
| MORE+P10 | BD | 4/4000 | ≤ 0,229 % | 0/4000 | ≤ 0,075 % | -16,22 |
| MORE+P100 | TAL | 3674/4000 | 91,85 % | 1868/4000 | 46,70 % | 24,03 |
| MORE+P100 | GR | 0/4000 | ≤ 0,075 % | 0/4000 | ≤ 0,075 % | 0,00 |
| MORE+P100 | BD | 1/4000 | ≤ 0,119 % | 0/4000 | ≤ 0,075 % | -82,88 |
| MORE+J0337 f=32.8 | TAL | 2575/4000 | 64,38 % | 127/4000 | 3,17 % | 11,37 |
| MORE+J0337 f=32.8 | GR | 0/4000 | ≤ 0,075 % | 0/4000 | ≤ 0,075 % | 0,00 |
| MORE+J0337 f=32.8 | BD | 3/4000 | ≤ 0,194 % | 0/4000 | ≤ 0,075 % | -20,26 |
| MORE+J0337 f=1000 | TAL | 2641/4000 | 66,03 % | 155/4000 | 3,88 % | 11,76 |
| MORE+J0337 f=1000 | GR | 0/4000 | ≤ 0,075 % | 0/4000 | ≤ 0,075 % | 0,00 |
| MORE+J0337 f=1000 | BD | 2/4000 | ≤ 0,157 % | 0/4000 | ≤ 0,075 % | -22,43 |

### Téves TAL-állítások a bejárt megengedett BD-téren

BD-adatok 16 α_Y értéknél (3×10^−6 … Cassini-plafon), az igaz EOS a könyvtárból (3000 futás) és mind a hat nevesített EOS-ra (egyenként 1000 futás); GR-adatok 4000 + 6×1000. Megengedett = α_Y ≤ a BD hat pulzáros plafonja.

| forgatókönyv | tér | N | k (≥9) | 95 %-os felső korlát | legrosszabb cella k/N (α_Y, EOS) | k (≥25) | az állítási statisztika empirikus 99,865 %-os kvantilise |
|---|---|---|---|---|---|---|---|
| MORE | BD, α_Y ≤ BD-plafon | 99000 | 0 | ≤ 0,003 % | 0/3000 (3,00×10^-6, lib) | 0 | 2,41 |
| MORE | BD, α_Y ≤ Cassini-plafon | 144000 | 5 | ≤ 0,007 % | 1/1000 (1,21×10^-4, MPA1) | 0 | 4,88 |
| MORE | GR | 10000 | 0 | ≤ 0,030 % | 0/4000 (–, lib) | 0 | 0,75 |
| MORE+P10 | BD, α_Y ≤ BD-plafon | 99000 | 24 | ≤ 0,034 % | 2/1000 (2,48×10^-5, MPA1) | 0 | 6,30 |
| MORE+P10 | BD, α_Y ≤ Cassini-plafon | 144000 | 28 | ≤ 0,027 % | 2/1000 (2,48×10^-5, MPA1) | 0 | 5,85 |
| MORE+P10 | GR | 10000 | 0 | ≤ 0,030 % | 0/4000 (–, lib) | 0 | 2,63 |
| MORE+P100 | BD, α_Y ≤ BD-plafon | 99000 | 11 | ≤ 0,018 % | 3/3000 (1,46×10^-5, lib) | 0 | 5,32 |
| MORE+P100 | BD, α_Y ≤ Cassini-plafon | 144000 | 11 | ≤ 0,013 % | 3/3000 (1,46×10^-5, lib) | 0 | 4,81 |
| MORE+P100 | GR | 10000 | 0 | ≤ 0,030 % | 0/4000 (–, lib) | 0 | 1,11 |
| MORE+J0337 f=32.8 | BD, α_Y ≤ BD-plafon | 99000 | 38 | ≤ 0,050 % | 3/1000 (1,90×10^-5, H4) | 0 | 6,67 |
| MORE+J0337 f=32.8 | BD, α_Y ≤ Cassini-plafon | 144000 | 38 | ≤ 0,035 % | 3/1000 (1,90×10^-5, H4) | 0 | 6,03 |
| MORE+J0337 f=32.8 | GR | 10000 | 0 | ≤ 0,030 % | 0/4000 (–, lib) | 0 | 1,53 |
| MORE+J0337 f=1000 | BD, α_Y ≤ BD-plafon | 99000 | 29 | ≤ 0,040 % | 2/1000 (1,90×10^-5, SLy) | 0 | 6,67 |
| MORE+J0337 f=1000 | BD, α_Y ≤ Cassini-plafon | 144000 | 30 | ≤ 0,028 % | 2/1000 (1,90×10^-5, SLy) | 0 | 6,14 |
| MORE+J0337 f=1000 | GR | 10000 | 0 | ≤ 0,030 % | 0/4000 (–, lib) | 0 | 0,05 |

Referenciapont: 0/4000 értékből < 0,075 % (95 %-os Clopper–Pearson), soha nem „nulla”. A bejárt megengedett BD-tér legrosszabb cellája: 3/1000 = 0,30 % (MORE+J0337 f=32.8, alpha_Y = 1,90×10^-5, EOS H4). A megengedett BD-térre összevonva: 102/495000 = 0,021 % (felső korlát 0,024 %); igaz GR összevonva 0/50000 (felső korlát 0,006 %). MORE+P10 legrosszabb megengedett cellája: 2/1000 = 0,20 % alpha_Y = 2,48×10^-5 mellett (MPA1).
A Δchi² ≥ 9 és ≥ 25 hagyományos rögzített küszöb (az egyparaméteres Gauss-féle 3σ / 5σ értékek), nem pontos gyakorisági p-érték; az 5σ farok (2,9×10^−7) kb. 10^5 futással nem oldható fel, csak korlátozható.

### Reprodukálhatóság (--check és --check-tol)

- A python3 tal_vs_bd_separation.py --check mindent újraszámol egy ideiglenes mappába, és minden kimenettől **bájtra azonosságot** vár; az író gépen (azonos CPU / BLAS-építés) determinisztikus.
- A python3 tal_vs_bd_separation.py --check-tol újraszámol, és a számokat tűréssel hasonlítja össze: a kivonással képzett, nullához közeli maradékoszlopok (rögzített tömegű Δz, ΔΛ, ΔR, ΔM, phi0_resid) abszolút 1e-10, minden más szám (M, R, s_TAL/s_BD, korlátok, Δchi², állítási darabszámok és arányok) relatív 1e-9 tűréssel; a PNG-ket csak megléttel és mérettel.
- Más CPU- vagy BLAS-építésen a kivonással képzett maradékokban (Δz, ΔΛ, phi0_resid) apró, ~1e-11 nagyságú lebegőpontos kioltási eltérések előfordulhatnak, miközben a fizikai megfigyelhetők (M, R, s_TAL/s_BD, korlátok, Δchi²) gépi pontossággal egyeznek; ilyenkor a --check helyett a --check-tol használandó.
- A python3 build_docs.py --check újraépíti a PDF-eket (pdflatex, rögzített időbélyegek) és bájtra összeveti; a python3 build_texts.py --check a README.md, LICENSE_NOTICE.txt és inputs/INPUT_SOURCES.txt fájlokat veti össze.
- Futásidő: a számítás kb. 60–90 perc (az EOS-könyvtár kb. 10 perc).

### Fájlok

- tal_vs_bd_separation_r2_EN.pdf, tal_vs_bd_separation_r2_HU.pdf — a tanulmány angolul és magyarul.
- tal_vs_bd_separation.py, tvb_core.py — minden számítás; build_docs.py — LaTeX-források és PDF-ek; build_texts.py — ez a README, a LICENSE_NOTICE.txt és az inputs/INPUT_SOURCES.txt.
- part1_action_audit.json, part2_*.csv, part3_refit_survival.csv, part4_*.csv (összegzés, visszanyerési görbék, false_positive_scan, precision_requirements), eos_library.csv, tal_vs_bd_numbers.json, fig1–fig6 (_EN / _HU).
- inputs/ — korábbi bemenetek változatlan másolatai, SHA-256 az inputs/INPUT_SOURCES.txt fájlban.
- SHA256SUMS — kicsomagolás után: sha256sum -c SHA256SUMS.
- A bemásolható Zenodo / Academia metaadat (ZENODO_ACADEMIA_METADATA_EN_HU.txt) külön fájl a ZIP mellett, nem a ZIP-ben.

Szükséges: Python 3 (numpy, scipy, sympy, matplotlib); pdflatex (TeX Live) a PDF-ekhez.
