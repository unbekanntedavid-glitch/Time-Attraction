# Changelog

## TAL independent coupled O(Ω⁴) B₄ and k₄ cross-check — 2026-12-18

Independent derivation and numerical cross-check of the coupled O(Ω⁴) spin-precession response (B₄ and k₄). Folder: [`TAL_independent_coupled_O4_B4_2026-12-18/`](TAL_independent_coupled_O4_B4_2026-12-18/). Zenodo DOI: [10.5281/zenodo.25399912](https://doi.org/10.5281/zenodo.25399912). Concept DOI: [10.5281/zenodo.23680546](https://doi.org/10.5281/zenodo.23680546). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). Second independent SymPy derivation and 4th-order Hermite–Simpson sparse BVP cross-check against `o4_route3`. Seven benchmark rows: B₂ 0.002–0.040%, B₄,delta 0.023–0.036%, k₄ within 0.087%. Rescue grid a/b = 10..10^4: k₄ +0.08%..+0.56% for a/b <= 1000, −2.17% / −1.23% at 3000 / 10^4. Independent cross-check, not new physics; validation r4 verdicts unchanged. The ZIP inner folder had no copy in `main`, so the tree keeps that name. Deposit archive SHA-256: `bae5798a7ba1d236d970a18bbc4177610d35fef5475dec3aaab0d837ebb198be` (5955306 bytes). Magyar: a 7 benchmarksoron B₂ 0,002–0,040%, B₄,delta 0,023–0,036%, k₄ 0,087%-on belül; a mentőrácson k₄ +0,08%..+0,56% (a/b <= 1000), −2,17% / −1,23% a 3000 / 10^4 pontokon; független keresztellenőrzés, nem új fizika, az r4 ítéletek változatlanok. Research computation, not peer reviewed.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- Added [`TAL_independent_coupled_O4_B4_2026-12-18/`](TAL_independent_coupled_O4_B4_2026-12-18/): unpacked package files (English and Hungarian PDFs), the folder note `README.md`, and the Zenodo deposit archive `zenodo_deposit/TAL_independent_coupled_O4_B4_2026-12-18_EN_HU.zip`. `ZENODO_ACADEMIA_METADATA_EN_HU.txt` is not placed in the repository folder.

## TAL Route 2 validation, computed open items, revision r4 — 2026-12-18

Time Attraction Law, Route 2 spin-precession alpha2-hat: computed open items of the 2026-12-15 independent validation, revision r4 (O(Omega^4) with the twice corrected code o4_route3, rescue grid, per-pulsar verdicts, verdict changes against r2). Folder: [`TAL_validation_open_2026-12-15/`](TAL_validation_open_2026-12-15/). Zenodo DOI: [10.5281/zenodo.25397339](https://doi.org/10.5281/zenodo.25397339). Concept DOI: [10.5281/zenodo.23680546](https://doi.org/10.5281/zenodo.23680546). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). Revision r4 revises r3 ([10.5281/zenodo.25286312](https://doi.org/10.5281/zenodo.25286312)): all physics numbers and verdicts are unchanged; the read-only v3 subset is bundled under `inputs/v3/`, the hardcoded workspace paths are removed, so all 21/21 checks in `run_all.py` run and pass standalone (0 skipped), and `ENVIRONMENT.txt` and `SHA256SUMS.txt` are added. The ZIP inner folder had no copy in `main`, so the tree keeps that name; the deposit file name carries r4. At the new benchmark the single-pulsar limits of Shao et al. 2013 are exceeded; on the rescue grid 13 of 14 points stay below both single-pulsar limits. Deposit archive SHA-256: `fcfcdaa5c2b3410df6d32361bfbf549af52fb2e295f33ed4e2d75c5b435f9a66` (4436354 bytes). Magyar: az r4 változat az r3 újrafuttathatósági javítása; minden fizikai szám és ítélet változatlan, a csak olvasható v3 részhalmaz az `inputs/v3/` mappába került, a beégetett munkakönyvtár-útvonalak kikerültek, így a `run_all.py` mind a 21/21 ellenőrzése önállóan lefut és sikeres; az új benchmarkon az egy-pulzáros korlátok túllépésre kerülnek, a rescue rács 14 pontjából 13 mindkét egy-pulzáros korlát alatt marad. Research computation, not peer reviewed.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- Added [`TAL_validation_open_2026-12-15/`](TAL_validation_open_2026-12-15/): unpacked package files (English and Hungarian PDFs), the folder note `README.md`, and the Zenodo deposit archive `zenodo_deposit/TAL_validation_open_2026-12-15_r4_EN_HU.zip`. `ZENODO_ACADEMIA_METADATA_validation_r4_EN_HU.txt` is not placed in the repository folder.

## TAL l=1 stability, time-domain test, v6 — 2026-12-18

Time-domain test of the static l=1 negative mode in the TAL U2-Y neutron-star aether scan. Folder: [`TAL_l1_stability_2026-12-15/`](TAL_l1_stability_2026-12-15/). Zenodo DOI: [10.5281/zenodo.25397294](https://doi.org/10.5281/zenodo.25397294). Concept DOI: [10.5281/zenodo.23680546](https://doi.org/10.5281/zenodo.23680546). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). Version v6 revises v5 ([10.5281/zenodo.25285887](https://doi.org/10.5281/zenodo.25285887)): all physics numbers and verdicts are unchanged; the read-only v3 modules are bundled under `inputs/v3/` and the aether-scan inputs under `inputs/aether_scan/`, the hardcoded workspace paths are removed, so all 29/29 checks in `scripts/run_checks.py` run and pass standalone, and `ENVIRONMENT.txt` and `SHA256SUMS.txt` are added. The ZIP inner folder had no copy in `main`, so the tree keeps that name; the deposit file name carries v6. On the frozen metric the static l=1 negative mode grows exponentially; 3 of the 420 points the scan called stable are unstable; the scan's conclusion stands at leading order in Omega^2 (smallest |alpha2-hat| on a stable grid point 1.12e-8). For the metric-coupled system the dynamical interpretation of the negative mode is not established, and gate 3 stays open (class B). Deposit archive SHA-256: `96082eeefa9728a10cf569e8dbc6b89a51b5810de157cf2d4f1ff0cc4a8d3adc` (5614921 bytes). Magyar: a v6 a v5 önállóan újrafuttatható javítása; minden fizikai szám és ítélet változatlan, a csak olvasható v3 modulok az `inputs/v3/`, az éter-scan bemenetek az `inputs/aether_scan/` mappába kerültek, a beégetett munkakönyvtár-útvonalak kikerültek, így a `scripts/run_checks.py` mind a 29/29 ellenőrzése önállóan lefut és sikeres; rögzített metrikán a statikus l=1 negatív módus exponenciálisan nő, a scan 420 stabilnak mondott pontjából 3 instabil, a scan következtetése Omega^2 vezető rendben megáll; a csatolt rendszer negatív módusának dinamikai értelmezése nincs megállapítva, a 3. kapu nyitva marad. Research computation, not peer reviewed.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- Added [`TAL_l1_stability_2026-12-15/`](TAL_l1_stability_2026-12-15/): unpacked package files (English and Hungarian PDFs), the folder note `README.md`, and the Zenodo deposit archive `zenodo_deposit/TAL_l1_stability_2026-12-15_v6_EN_HU.zip`. `ZENODO_ACADEMIA_METADATA_l1_stability_v6_EN_HU.txt` is not placed in the repository folder.

## TAL Einstein-aether parameter scan, edition 3 — 2026-12-18

Einstein-aether parameter scan of the strong-field spin-precession parameter alpha2-hat for the TAL U2-Y model, tested against two solitary pulsars (EN/HU), edition 3. Folder: [`TAL_aether_scan_2026-12-15/`](TAL_aether_scan_2026-12-15/). Zenodo DOI: [10.5281/zenodo.25397166](https://doi.org/10.5281/zenodo.25397166). Concept DOI: [10.5281/zenodo.23680546](https://doi.org/10.5281/zenodo.23680546). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). Edition 3 revises edition 2 ([10.5281/zenodo.25240718](https://doi.org/10.5281/zenodo.25240718)): all physics numbers and verdicts are unchanged; the read-only inputs are bundled under `inputs/`, the hardcoded workspace paths are removed, and `ENVIRONMENT.txt`, `requirements.txt` and `SHA256SUMS.txt` are added. The ZIP inner folder had no copy in `main`, so the tree keeps that name; the deposit file name carries v3. TAL scalar coupling fixed at x = 3.73965680325e-6. Inside the valid slow-rotation range, none of the 97 stable grid points reaches 1.6e-9 at leading order. Deposit archive SHA-256: `51c23ba320f204811937cda6dae4b17e0d9d9cb166fed7a4d8fd3024ce7923e4` (3389381 bytes). Magyar: a 3. kiadás a 2. kiadást javítja; minden fizikai szám és ítélet változatlan, a csak olvasható bemenetek az `inputs/` mappába kerültek, a beégetett munkakönyvtár-útvonalak kikerültek; az érvényes tartomány 97 stabil rácspontja vezető rendben nem éri el az 1,6e-9 értéket. Research computation, not peer reviewed.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- Added [`TAL_aether_scan_2026-12-15/`](TAL_aether_scan_2026-12-15/): unpacked package files (English and Hungarian PDFs), the folder note `README.md`, and the Zenodo deposit archive `zenodo_deposit/TAL_aether_scan_2026-12-15_v3_EN_HU.zip`. `ZENODO_ACADEMIA_METADATA_aether_scan_v3_EN_HU.txt` is not placed in the repository folder.

## TAL independent pure-aether O(Ω⁴) and coupled scalar-aether O(Ω²) verification, v2 audit package — 2026-12-18

Independent second-code verification of pure-aether O(Ω⁴) and coupled scalar-aether O(Ω²) neutron-star preferred-frame observables (v2 audit package). Folder: [`TAL_independent_O4_coupled_O2_2026-12-18_v2/`](TAL_independent_O4_coupled_O2_2026-12-18_v2/). Zenodo DOI: [10.5281/zenodo.25393531](https://doi.org/10.5281/zenodo.25393531). Concept DOI: [10.5281/zenodo.23680546](https://doi.org/10.5281/zenodo.23680546). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). Pure-aether O(Ω⁴) coefficients over all 10 scan-v2 benchmark cases: −0.086% to +0.046% from the unrounded o4_route3 targets at r_resp = 200 R, −0.101% to +0.216% at converged r_resp = 800 R. Coupled O(Ω²) α̂₂ on SLy 1.4 b1: 9.53740×10⁻⁷ at (12800 R, 3200 R), +0.024% from the r3 reference. Deposit archive SHA-256: `a44800239172095f2d99131780c85d5978500435018c085fdf01c5773ae1039f` (409117 bytes). Magyar: a tisztán éter O(Ω⁴) együtthatók eltérése −0,086% és +0,046% között (200 R), illetve −0,101% és +0,216% között (800 R); a csatolt O(Ω²) α̂₂ értéke 9,53740×10⁻⁷. Research computation, not peer reviewed.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- Added [`TAL_independent_O4_coupled_O2_2026-12-18_v2/`](TAL_independent_O4_coupled_O2_2026-12-18_v2/): unpacked package files (English and Hungarian PDFs) and the Zenodo deposit archive `zenodo_deposit/TAL_independent_O4_coupled_O2_2026-12-18_v2_EN_HU.zip`. `ZENODO_ACADEMIA_METADATA_EN_HU.txt` is not placed in the repository folder.

## TAL neutron-star σ′ and spin-precession route, v3 — 2026-12-14

Second-order aether sensitivity σ′ of neutron stars with the TAL scalar coupling: the spin-precession route computed, scalar boost response, review answers and rescue study (v3). Folder: [`TAL_NS_sigma_prime_2026-12-14_v3/`](TAL_NS_sigma_prime_2026-12-14_v3/). Zenodo DOI: [10.5281/zenodo.25229897](https://doi.org/10.5281/zenodo.25229897). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). Route 2 spin-precession α̂₂ for Einstein-aether with the TAL coupling: 485–1971 times the bound 1.6×10⁻⁹ over 6 EOS × 4 masses and both aether benchmarks, no sign change in mass, row fails. Scalar boost response: weak-field σ′_T = −3 σ_T. Deposit archive SHA-256: `ad543a1589a9ed34d8e7e17fddc5c0abf3a75a899b1a6cf8db71ef6912af345e` (8059108 bytes). Magyar: a 2. úti spinprecessziós α̂₂ a korlát 485–1971-szerese, előjelváltás nélkül, a sor bukik; a skalár boost-válasszal gyenge térben σ′_T = −3 σ_T. Research computation, not peer reviewed.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- Added [`TAL_NS_sigma_prime_2026-12-14_v3/`](TAL_NS_sigma_prime_2026-12-14_v3/): unpacked package files (English and Hungarian PDFs) and the Zenodo deposit archive `zenodo_deposit/TAL_NS_sigma_prime_2026-12-14_v3_EN_HU.zip`. `ZENODO_ACADEMIA_METADATA_EN_HU.txt` is not placed in the repository folder.

## TAL microscopic action — 2026-12-14

A microscopic action for the TAL candidate U2-Y. Folder: [`TAL_mikro_akcio_2026-12-14/`](TAL_mikro_akcio_2026-12-14/). Zenodo DOI: [10.5281/zenodo.25198968](https://doi.org/10.5281/zenodo.25198968). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). The fluid limit is the II-Fluid source exp(−φ) ε, with s = s_BD/2. Benchmark: 1 − γ = 3.740×10⁻⁶, weak-field α₁ = −1.50×10⁻⁵, J0337 Δ = −6.511×10⁻⁷. Deposit archive SHA-256: `1e6873dcb1105af307d35c0196eba92c89d57444b6ee9bc9c8272dd194091b73` (3617590 bytes). Magyar: a csomag a TAL U2-Y keret jelölt mikroszkopikus hatását rögzíti; a folyadékhatár az II-Fluid forrás, s = s_BD/2. Research computation, not peer reviewed.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- Added [`TAL_mikro_akcio_2026-12-14/`](TAL_mikro_akcio_2026-12-14/): unpacked package files (English and Hungarian PDFs) and the Zenodo deposit archive `zenodo_deposit/TAL_mikro_akcio_2026-12-14_EN_HU.zip`. `ZENODO_ACADEMIA_METADATA_EN_HU.txt` is not placed in the repository folder.

## TAL II-Fluid unified off-shell action gate — 2026-12-13

Unified off-shell action gate for the TAL II-Fluid branch. Folder: [`TAL_offshell_akcio_kapu_2026-12-13/`](TAL_offshell_akcio_kapu_2026-12-13/). Zenodo DOI: [10.5281/zenodo.25165325](https://doi.org/10.5281/zenodo.25165325). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). The Brown off-shell perfect-fluid action with e^(−φ) ε(n) passes laboratory WEP, lunar laser ranging, Cassini, the six-pulsar set including the J0337 SEP, clocks and GW170817 with one α_Y over the whole BepiColombo window (cap 9.901e-5) and keeps s_TAL = s_BD/2. No tested action with a local microscopic origin does the same. The separation is an effective fluid-level prediction conditional on the declared action, not a general no-go. Magyar: a Brown-féle off-shell tökéletesfolyadék-hatás e^(−φ) ε(n) alakkal átmegy a laboratóriumi WEP-en, az LLR-en, a Cassini-teszten, a hatpulzáros készleten (J0337 SEP), az órákon és a GW170817-en egyetlen α_Y-nal a BepiColombo-ablak egészén (korlát 9.901e-5), és megtartja az s_TAL = s_BD/2 összefüggést; lokális mikroszkopikus eredetű vizsgált hatás ugyanezt nem adja; a szétválasztás a deklarált hatástól feltételes, effektív, folyadékszintű jóslat, nem általános tiltó tétel. Research computation, not peer reviewed.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- Added [`TAL_offshell_akcio_kapu_2026-12-13/`](TAL_offshell_akcio_kapu_2026-12-13/): unpacked package files (English and Hungarian PDFs) and the Zenodo deposit archive `zenodo_deposit/TAL_offshell_akcio_kapu_2026-12-13_EN_HU.zip`. `ZENODO_ACADEMIA_METADATA_EN_HU.txt` is not placed in the repository folder.

## TAL vs. GR vs. matched Brans–Dicke separation r2 — 2026-12-13

Separating the Time Attraction Law from GR and the matched Brans–Dicke control: action audit, nuisance refitting and a three-way simulated-data test (revision r2). Folder: [`TAL_vs_BD_szetvalasztas_2026-12-13_r2/`](TAL_vs_BD_szetvalasztas_2026-12-13_r2/). Zenodo DOI: [10.5281/zenodo.25159054](https://doi.org/10.5281/zenodo.25159054). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). Action-level audit of every TAL branch: only II-Fluid differs from Brans–Dicke; after nuisance refitting only channel combinations (mainly γ + SEP) survive; three-way simulated-data test with 4000 realizations per truth. Boundary (H0): the γ calibration and the γ + SEP discriminator are a conditional H0-level model test. Magyar: az r2 hatásszinten veti össze a TAL ágait a Brans–Dicke-elmélettel; csak az II-Fluid ág tér el, és a zavaró paraméterek újraillesztése után csak a csatorna-kombinációk maradnak meg. Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- Added [`TAL_vs_BD_szetvalasztas_2026-12-13_r2/`](TAL_vs_BD_szetvalasztas_2026-12-13_r2/): unpacked package files (English and Hungarian PDFs) and the Zenodo deposit archive `zenodo_deposit/TAL_vs_BD_szetvalasztas_2026-12-13_r2_EN_HU.zip`. `ZENODO_ACADEMIA_METADATA_EN_HU.txt` is not placed in the repository folder.

## TAL H-noV: open (λ, α_Y) window & MORE interpretation protocol r2 — 2026-12-13

TAL H-noV open (λ, α_Y) window and BepiColombo MORE interpretation protocol (revision r2). Folder: [`TAL_nyitott_ablak_MORE_2026-12-13_r2/`](TAL_nyitott_ablak_MORE_2026-12-13_r2/). Zenodo DOI: [10.5281/zenodo.25157418](https://doi.org/10.5281/zenodo.25157418). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). The MORE classification is an exhaustive, mutually exclusive 8-band partition of x = 1 − γ̂ on the whole real line: bands 1, 2, 3, 4, 5a, 5b, 5c and 6, with no gaps and no overlaps. Magyar: a MORE-osztályozás az x = 1 − γ̂ számegyenes hézag és átfedés nélküli, kimerítő, egymást kizáró 8 sávos felosztása (1, 2, 3, 4, 5a, 5b, 5c, 6). Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- Added [`TAL_nyitott_ablak_MORE_2026-12-13_r2/`](TAL_nyitott_ablak_MORE_2026-12-13_r2/): unpacked protocol files and the Zenodo deposit archive `zenodo_deposit/TAL_nyitott_ablak_MORE_2026-12-13_r2_EN_HU.zip`. The verified archive keeps deposit metadata as `templates/ZENODO_ACADEMIA_METADATA_EN_HU.txt.in` and does not place `ZENODO_ACADEMIA_METADATA_EN_HU.txt` at the folder root.

## BepiColombo MORE PPN gamma pre-registration r2 — 2026-12-13

Pre-registered prediction of the PPN parameter gamma for BepiColombo MORE on the long-range TAL H-noV branch (revision r2). Folder: [`BepiColombo_prereg_2026-12-13_r2/`](BepiColombo_prereg_2026-12-13_r2/). Zenodo DOI: [10.5281/zenodo.25154786](https://doi.org/10.5281/zenodo.25154786). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). Step A joint bounds from 6 published pulsar systems and 6 equations of state: standard 1 - γ <= 7.48e-06 (6.88e-06 without H4), conservative 1 - γ <= 1.28e-05; Cassini cap 1 - γ <= 2.5e-05. No present detection is claimed. Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review. License: CC BY-NC 4.0.

- Added [`BepiColombo_prereg_2026-12-13_r2/`](BepiColombo_prereg_2026-12-13_r2/): unpacked pre-registration files, the Zenodo deposit archive `zenodo_deposit/TAL_BepiColombo_prereg_2026-12-13_r2_EN_HU.zip`, the restored `ZENODO_ACADEMIA_METADATA_EN_HU.txt`, and `README.md`.

## YBE-2026-11-08-b — Equilibrium binding energy, revised contribution statement and literature context — 2026-11-08

Equilibrium binding energy at fixed baryon and ADM mass in a local massive-scalar neutron-star model — revised contribution statement and literature context (revision b). Folder: [`YukawaBindingEnergy_2026-11-08_b/`](YukawaBindingEnergy_2026-11-08_b/). Zenodo DOI: [10.5281/zenodo.24054760](https://doi.org/10.5281/zenodo.24054760). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). Zenodo version index 37. Author: Szabolcsi Dávid (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). DOI [10.5281/zenodo.24053942](https://doi.org/10.5281/zenodo.24053942) remains revision a, GitHub tag V37, Zenodo version index 36, folder [`YukawaBindingEnergy_2026-11-08/`](YukawaBindingEnergy_2026-11-08/). Annotated tag V38 is commit `92caae4a761d9afa821c2452bd5dbe7fba820944`: `V38 = Zenodo version index 37, DOI 10.5281/zenodo.24054760, YBE-2026-11-08-b (YukawaBindingEnergy_2026-11-08_b/)`. The contribution is the reproducible equilibrium dataset and documented comparison protocol for this specified model, not a new general coupling, binding-energy method, validation, priority, stability, or observability result. SLy, APR4 and H4, α_Y = 1, L = 1 km and 10 km. Fixed-baryon energetics and fixed-ADM baryon capacity remain distinct. The 16 required scientific inputs match revision a. The literature comparison is a separate supplement. Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review. License: CC BY-NC 4.0.

- Added [`YukawaBindingEnergy_2026-11-08_b/`](YukawaBindingEnergy_2026-11-08_b/): deposited files `YBE-2026-11-08-b_EN.pdf`, `YBE-2026-11-08-b_HU.pdf`, `YBE-2026-11-08-b_data_code.zip`, `YBE-2026-11-08-b_editable_sources.zip`, `YBE_literature_comparison_20261108_r1.zip`, `DELIVERY_MANIFEST.json`, `DELIVERY_SHA256.txt`, and `distribution_validation.json`, plus the combined archive `YBE-2026-11-08-b_publication_set.zip` whose fingerprint is in the deposited checksum list and which is not itself a Zenodo file key, together with `LICENSE.txt`, `SHA256SUMS`, and `README.md`.

## YBE-2026-11-08-a — Equilibrium binding energy at fixed baryon and ADM mass — 2026-11-08

Equilibrium binding energy at fixed baryon and ADM mass in a local massive-scalar neutron-star model. Folder: [`YukawaBindingEnergy_2026-11-08/`](YukawaBindingEnergy_2026-11-08/). Zenodo DOI: [10.5281/zenodo.24053942](https://doi.org/10.5281/zenodo.24053942). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). Zenodo version index 36. Author: Szabolcsi Dávid (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). Distinct from [10.5281/zenodo.24022021](https://doi.org/10.5281/zenodo.24022021) (GitHub tag V36, Zenodo version index 35). Annotated tag V37 is commit `6686902e6796489844341962b0addab7c14c67c6`: `V37 = Zenodo version index 36, DOI 10.5281/zenodo.24053942, YBE-2026-11-08-a (YukawaBindingEnergy_2026-11-08/)`. SLy, APR4 and H4, α_Y = 1, L = 1 km and 10 km. Fixed-baryon energetics and fixed-ADM baryon capacity are distinct views of one equilibrium-energy result, on causal first-rising selections. Model-dependent equilibrium diagnostic, not a stability proof, an observation, or emitted conversion energy. The published ADM bibliographic page range is unchanged. Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review. License: CC BY-NC 4.0.

- Added [`YukawaBindingEnergy_2026-11-08/`](YukawaBindingEnergy_2026-11-08/): published files `binding_energy_EN.pdf`, `binding_energy_HU.pdf`, `YBE-2026-11-08-a_publication_set.zip`, `YBE-2026-11-08-a_data_code.zip`, `YBE-2026-11-08-a_editable_sources.zip`, together with `LICENSE.txt`, `SHA256SUMS` and `README.md`.

## Static tidal pilot r4 — 2026-11-08

Static tensor tidal response in a local massive-scalar neutron-star model: a fixed-laboratory-G SLy/APR4 pilot (revision r4). Folder: [`YukawaTidalPilot_2026-11-08_r4/`](YukawaTidalPilot_2026-11-08_r4/). Zenodo DOI: [10.5281/zenodo.24057132](https://doi.org/10.5281/zenodo.24057132). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). Zenodo version index 38. Author: Szabolcsi Dávid (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). This is not the binding-energy study. DOI [10.5281/zenodo.24053942](https://doi.org/10.5281/zenodo.24053942) remains YBE-2026-11-08-a, GitHub tag V37, index 36. DOI [10.5281/zenodo.24054760](https://doi.org/10.5281/zenodo.24054760) remains binding-energy revision b, index 37, GitHub tag V38. Annotated tag V39 is commit `96601e03d1add49c21c191d4d4fa430cc858e8e8`: `V39 = Zenodo version index 38, DOI 10.5281/zenodo.24057132, tidal pilot r4 (YukawaTidalPilot_2026-11-08_r4/)`. Action-derived static quadrupole, exponential bare-energy coupling, tensor-only applied tide. SLy/APR4 at fixed Kepler mass 1.4 solar masses. Λ_metric is not automatically a GR wave-inference Λ. No observation, stability, priority, or model-validation claim. Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review. License: CC BY-NC 4.0.

- Added [`YukawaTidalPilot_2026-11-08_r4/`](YukawaTidalPilot_2026-11-08_r4/): deposited `Yukawa_tidal_pilot_20261108_r4.zip` and `handoff.json`, plus `LICENSE.txt`, `SHA256SUMS`, and `README.md`.

## V36 — TAL time-field mass and (λ, α_Y) exclusion: published Eöt-Wash bounds and the combined window — 2026-11-06

TAL time-field mass and (λ, α_Y) exclusion: published Eöt-Wash bounds and the combined window, version r3. Folder: [`TimeFieldMass_2026-11-06/`](TimeFieldMass_2026-11-06/). This record applies published Eöt-Wash Yukawa limits as an external constraint, without a source-model fit of our own. The reduced source model did not pass genuine validation; no TAL prediction is derived from that fit. R is a conditional bound ratio, never a sigma. "Not excluded" is not confirmation. Distinct from V35 / r2 ([`TimeFieldMass_2026-11-04/`](TimeFieldMass_2026-11-04/), DOI [10.5281/zenodo.23964973](https://doi.org/10.5281/zenodo.23964973)). Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review. License: CC BY-NC 4.0. Zenodo DOI: [10.5281/zenodo.24022021](https://doi.org/10.5281/zenodo.24022021). GitHub tag V36 corresponds to Zenodo version v36. From V34 on, GitHub version tags follow the Zenodo version number of the record; tags V24–V29 follow the version in the record title.

## Weak-field external screen, phase 1 r2 — 2026-11-08

Weak-field forces and external constraints in a local massive-scalar model: finite-source geometry and laboratory-G calibration (phase 1, revision r2). Folder: [`YukawaExternalScreen_2026-11-08_phase1_r2/`](YukawaExternalScreen_2026-11-08_phase1_r2/). Zenodo DOI: [10.5281/zenodo.24060636](https://doi.org/10.5281/zenodo.24060636). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). Zenodo version index 39. Author: Szabolcsi Dávid (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)). DOI [10.5281/zenodo.24053942](https://doi.org/10.5281/zenodo.24053942) remains YBE-2026-11-08-a, tag V37, index 36. Index 37 is [10.5281/zenodo.24054760](https://doi.org/10.5281/zenodo.24054760), tag V38. Index 38 is [10.5281/zenodo.24057132](https://doi.org/10.5281/zenodo.24057132), tag V39. Annotated tag V40 is commit `00b3088d11993784bf5170cb35397e4af093bc3f`: `V40 = Zenodo version index 39, DOI 10.5281/zenodo.24060636, external screen phase1 r2 (YukawaExternalScreen_2026-11-08_phase1_r2/)`. ε-source unscreened dust branch, q = a/(4π), λ = L, geometry-dependent G_*/G_fit. The a = 1, L = 1 km comparison with the Cruz (1991) abstract bound is not a sigma or a confidence-level exclusion. L = 10 km stays unresolved and is not classified as allowed. No detection, GR–EOS mimic, or radial-stability calculation. H1 clock branch is separate. Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review. License: CC BY-NC 4.0.

- Added [`YukawaExternalScreen_2026-11-08_phase1_r2/`](YukawaExternalScreen_2026-11-08_phase1_r2/): deposited `Yukawa_external_screen_20261108_phase1_r2.zip` and `handoff.json`, plus `LICENSE.txt`, `SHA256SUMS`, and `README.md`.

## GitHub tags V34 and V35 — 2026-11-04

From V34 on, GitHub version tags follow the Zenodo version number of the record; tags V24–V29 follow the version in the record title.

## V35 — Mass of the TAL time scalar field: (λ, α_Y) exclusion map and the micron window — 2026-11-04

Mass of the TAL time scalar field: (λ, α_Y) exclusion map and the micron window, version r2. Folder: [`TimeFieldMass_2026-11-04/`](TimeFieldMass_2026-11-04/). The inputs are the r4 modules of [10.5281/zenodo.23960821](https://doi.org/10.5281/zenodo.23960821) ([`Clock_Yukawa_2026-11-04/`](Clock_Yukawa_2026-11-04/)). Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review. License: CC BY-NC 4.0. Zenodo DOI: [10.5281/zenodo.23964973](https://doi.org/10.5281/zenodo.23964973).

## V34 — Clock and acceleration predictions of a fixed scalar–tensor branch: calibration and Yukawa constraints — 2026-11-04

Clock and acceleration predictions of a fixed scalar–tensor branch: calibration and Yukawa constraints. Folder: [`Clock_Yukawa_2026-11-04/`](Clock_Yukawa_2026-11-04/). Set SHA-256: `a6032a3b3dbc579a49b51598afe953a855ebafa7906c3b343c72cbdfb3f32674`. Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review. License: CC BY-NC 4.0. Zenodo DOI: [10.5281/zenodo.23960821](https://doi.org/10.5281/zenodo.23960821).

## TAL book (2026-11-04), English and Hungarian — Book/

TAL book (2026-11-04), English and Hungarian — [`Book/`](Book/). © 2026 Szabolcsi Dávid (ORCID 0009-0005-6300-074X) · CC BY-NC 4.0 International · https://creativecommons.org/licenses/by-nc/4.0/ · commercial use only with the author's written permission

## V29 — Time Attraction Law (TAL): Derivation Chain Audit and Step 29 Corrections S1–S3 — 2026-11-02

Audit of the derivation chain v1–v7 to V28, corrections S1–S3, verification material; files in [`V29/`](V29/).

- Added [`V29/`](V29/): `academy_review_package.zip`, `TAL_audit_and_corrections_EN.pdf`, `TAL_audit_es_javitasok_HU.pdf`, and `README.md`.

## Time Attraction Law — Scalar-Tensor Yukawa Fit, V28 — 2026-10-30

DOI: [10.5281/zenodo.23814053](https://doi.org/10.5281/zenodo.23814053)

| Version | DOI |
|---|---|
| V28 | [10.5281/zenodo.23814053](https://doi.org/10.5281/zenodo.23814053) |
| V27 | [10.5281/zenodo.23761574](https://doi.org/10.5281/zenodo.23761574) |
| V26 | [10.5281/zenodo.23727585](https://doi.org/10.5281/zenodo.23727585) |

Zenodo V28: [10.5281/zenodo.23814053](https://doi.org/10.5281/zenodo.23814053). Concept DOI: [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681). New version of V27: [10.5281/zenodo.23761574](https://doi.org/10.5281/zenodo.23761574). Earlier V26 reference: [10.5281/zenodo.23727585](https://doi.org/10.5281/zenodo.23727585) *(refers strictly to V26, `step1`–`step25`)*.

Preliminary research package. Step 26 DESI DR1 BAO audit: rigid $\chi^2_{\text{BAO}} = 194.342$, profiled $12.7405$, required $r_d = 140.02 \pm 1.74$ Mpc. Interactive simulator: 117 JS-vs-JSON checks, 113 within $10^{-6}$, 4 slightly above, maximum $8\times 10^{-5}$; the Sun, Earth and neutron-star views are point-source weak-field illustrations. Step 27 tests the fixed, unscreened local Yukawa branch at $\alpha = q = 1/(4\pi) \approx 0.0796$ and $\lambda = 10$ km. In idealized layer and half-space models, under an assumed Gaussian $1\sigma$ error reading, the ratio to bound $R$ spans $10.5$–$160$; ocean $\alpha_{\text{lim}} \sim 0.00226$, $R \sim 35$. $R$ is a ratio to bound, not $\sigma$. The range collects scenarios, not a confidence interval. Verdict: our own re-derivation shows strong tension with the fixed, unscreened local Yukawa branch; confirming an exclusion requires checking the measurement response and the uncertainty treatment. The scope is only this branch, not all TAL variants. Third-party data terms are in [`V28/DATA_LICENSES.md`](V28/DATA_LICENSES.md). Third-party papers are referenced by DOI and link, and are not redistributed. License: CC BY-NC 4.0.

- Added [`V28/`](V28/): `step26_cosmology_desi_bao/`, `simulator/` (`index.html`, `verify_node.js`), `step27_local_yukawa_branch/`, `DATA_LICENSES.md`, `README_V28_en.md`, `README_V28_hu.md`, and `SHA256SUMS.txt` (97 verified entries).

## Oscilloquartz datasheet removed — 2026-10-30

The Oscilloquartz OCXO 8662/8663 product description (Oscilloquartz S.A., Neuchâtel, ed. 03, 2003) was removed from `V18/` and `V20/`, including the copies inside the report ZIPs. Redistribution rights were not verified. `refs/REFERENCES.md` records the citation and where to obtain the datasheet. SHA-256 lists that named the datasheet or the rebuilt ZIPs were updated. Other entries in those ZIPs stay byte-identical.

## Time Attraction Law — Scalar-Tensor Yukawa Fit, V27 — 2026-10-29

DOI: [10.5281/zenodo.23761574](https://doi.org/10.5281/zenodo.23761574)

| Version | DOI |
|---|---|
| V27 | [10.5281/zenodo.23761574](https://doi.org/10.5281/zenodo.23761574) |
| V26 | [10.5281/zenodo.23727585](https://doi.org/10.5281/zenodo.23727585) |
| V25 | [10.5281/zenodo.23699685](https://doi.org/10.5281/zenodo.23699685) |
| V24 | [10.5281/zenodo.23680715](https://doi.org/10.5281/zenodo.23680715) |

Zenodo V27: [10.5281/zenodo.23761574](https://doi.org/10.5281/zenodo.23761574). Earlier V26 reference: [10.5281/zenodo.23727585](https://doi.org/10.5281/zenodo.23727585) *(refers strictly to V26, `step1`–`step25`)*. Earlier V25 reference: [10.5281/zenodo.23699685](https://doi.org/10.5281/zenodo.23699685) *(refers strictly to V25)*. Earlier V24 reference: [10.5281/zenodo.23680715](https://doi.org/10.5281/zenodo.23680715) *(refers strictly to V24)*.

`step26` cosmology audit: Hubble tension vs. DESI DR1 BAO for the TAL scalar-tensor Yukawa model ($L = 10\;\text{km}$, $\alpha_Y = 1$). It uses the 12×12 DESI covariance with profiled $(\Omega_m, P)$ controls, model-specific re-integrated $r_s$/$r_d$, an illustrative Planck 3D prior, a synthetic SNe shape control, variational RSD, an algebraic BBN proxy, local Yukawa benchmarks, and no-go routes for a $\beta$ multiplier ($H_0$ 67.4 → 72.8). With $H_0 = 72.8$ held rigid, $\chi^2_{\text{BAO}} = 194.342$; the profiled fit gives $12.7405$. The required $r_d$ at $H_0 = 72.8$ is $140.02 \pm 1.74$ Mpc, and the joint $\chi^2$ is $15.6743 + 0.0623 + 3.9766 = 19.7133$. License: CC BY-NC 4.0.

Review fixes (four Academia Co-scientist rounds):
- **R1–R6:**
  - V26 normalization cross-check ($K_{V26}/K_{\text{new}} = 1$);
  - true piecewise late transition ($100\theta_*$ = 1.075660, 1.097867, 1.117963, 1.124630 for $z_t$ = 2.5, 10, 100, 1000);
  - $\chi^2$ split (R4);
  - symmetric SNe zero-point (M4 $\chi^2 = 0.9166$);
  - Fermi–Dirac neutrino check;
  - strict JSON with no NaN;
  - a self-contained `run_all.py`.
- **F01–F12:**
  - Jordan-frame coupling $G_T = G_* A^2$;
  - $G$ dictionary $G_{\text{lab}} \approx G_*(1+q)$, ratio 0.9262883;
  - M3 uses its own horizons ($r_s = 144.36622618$, $r_d = 147.01159289$ Mpc, $\chi^2_{\text{BAO}} = 2201.29927$);
  - 72.8±1.0 relabelled as an assumed local $H_0$ benchmark prior;
  - V21 profile values checked;
  - both $\theta_*$ variants reported (1.04248582, 1.04250287);
  - `--pdf` exits with code 2 when pdflatex is missing;
  - label, figure and export fixes.
- **N01:** the boundary cell is n.a. (JSON/CSV `null`) for the homogeneous FLRW, void and Milky Way disk rows, with a new `boundary_status` field.
- **N02:** the $\Omega_\phi \sim 10^{-47}$ background energy is separated from the direct RSD Yukawa term $\delta f\sigma_8 \approx 1.67\times10^{-40}$.
- **T01:** HU/EN text regression test `test_step26_text_regression.py` (77/77 checks, mutation-tested).

- Added [`V27/`](V27/): HU/EN `step26` Markdown chapters and PDFs (13 pages each), Python sources (`tal_cosmology_common.py`, `run_all.py`, `run_step1_*.py`, `run_step2_nogo_and_report.py`, `run_step26_revision_controls.py`), DESI DR1 inputs, CSV/PNG/JSON outputs, `academia_review/` (round-4 report and verification log, verbatim), and `SHA256SUMS.txt` (46 verified entries).

## Time Attraction Law — Scalar-Tensor Yukawa Fit, V26 — 2026-10-28

DOI: [10.5281/zenodo.23727585](https://doi.org/10.5281/zenodo.23727585)

| Version | DOI |
|---|---|
| V26 | [10.5281/zenodo.23727585](https://doi.org/10.5281/zenodo.23727585) |
| V25 | [10.5281/zenodo.23699685](https://doi.org/10.5281/zenodo.23699685) |
| V24 | [10.5281/zenodo.23680715](https://doi.org/10.5281/zenodo.23680715) |

Zenodo V26: [10.5281/zenodo.23727585](https://doi.org/10.5281/zenodo.23727585). Earlier V25 reference: [10.5281/zenodo.23699685](https://doi.org/10.5281/zenodo.23699685) *(refers strictly to V25)*. Earlier V24 reference: [10.5281/zenodo.23680715](https://doi.org/10.5281/zenodo.23680715) *(refers strictly to V24)*.

Extends the scalar-tensor, conformal/disformal, and Helmholtz–Yukawa analysis (`step1`–`step22`) with three bilingual HU/EN chapters (`step23`–`step25`), standalone Python solvers (`gw170817_and_lensing_audit.py`, `bullet_cluster_lensing_audit.py`, `cmb_and_cosmology_audit.py`), 9 CSV/JSON output tables, and 27-page HU/EN module PDFs (`step23_25_gw170817_lensing_bullet_cmb_hu.pdf`, `step23_25_gw170817_lensing_bullet_cmb_en.pdf`):
- **`step23` (GW170817 & Gravitational Lensing):** Horndeski tensor speed $G_4 = M_{\text{Pl}}^2/2 = \text{const.},\; G_5 = 0 \implies c_T = 1$ exactly ($m_g = 0$), scalar mode Compton wavelength $L = 10\;\text{km}$ ($m_\phi c^2 = 1.973\times 10^{-11}\;\text{eV}$), conformal photon null geodesics ($\gamma_{\text{PPN}} = 1$, $\Phi_{\text{lens}} = \Phi_N$) vs. disformal H1 clock coupling ($\tilde{g}_{\mu\nu}^{\text{clock}} = g_{\mu\nu} + c^{-2}(1 - e^{-2\phi_L})u_\mu u_\nu$), and 4-component exterior Yukawa BVP comparison between `Branch II-Fluid` ($\mathcal{L}_m = -e^{-\phi_L}\varepsilon(n)$, source $-(\alpha_Y G/c^2)e^{-\phi_L}\varepsilon$, $M_{\text{ADM}} = 1.509998\,M_\odot$) and covariant trace-sourced `Branch II-Conf` ($S_m[e^{-2\alpha_Y\phi_L}g_{\mu\nu},\Psi_m]$, trace source $-(\alpha_Y^2 G/c^2)e^{-4\alpha_Y\phi_L}(\tilde{\varepsilon} - 3\tilde{P})$, $M_{\text{ADM}} = 1.562035\,M_\odot$) on the $L = 10\;\text{km}$, $\alpha_Y = 1$, SLy $\log_{10}\rho_{0c} = 15.0$ reference star (`DOP853` `max_step = 0.02 km`, `tol_iter = 1e-10` mesh refinement $N = 601 \to 2000 \to 4000$: enforced Robin derivative agreement $\lvert\phi'_{L,\text{int,Robin}}(R_*) - \phi'_{L,\text{ext,curved}}(R_*)\rvert = 3.937\times 10^{-15}\;\text{km}^{-1}$, independent one-sided FD2 derivative difference $\lvert\phi'_{L,\text{int,FD2}}(R_*) - \phi'_{L,\text{ext,curved}}(R_*)\rvert = 4.7228\times 10^{-10}\;\text{km}^{-1}$ at $N = 4000$ converging as $\mathcal{O}(h^2)$ with empirical ratio $4.0332$).
- **`step24` (Bullet Cluster 1E 0657-558):** 1D convergence ($\kappa$) and peak-offset analysis across Model A ($L = 10\;\text{km}$, gas + stars: $\Delta x_{\text{peak}} = 0.00\;\text{kpc}$), Model B ($L = 62\;\text{kpc}$, unscreened galactic Yukawa kernel on gas + stars: $\Delta x_{\text{peak}} = 0.00\;\text{kpc}$, peak stays on X-ray gas at $+150\;\text{kpc}$), and Model C ($L = 10\;\text{km}$ + collisionless component: $\Delta x_{\text{peak}} = 169.39\;\text{kpc}$ vs. observed $170\;\text{kpc}$).
- **`step25` (FLRW Background & CMB Acoustic Scales):** Scale-dependent effective gravitational coupling $\Delta G_{\text{eff}}(k, z_*)/G_N = 2.55\times 10^{-36}$ at $\ell_1 = 220$ and $4.65\times 10^{-34}$ at $\ell = 3000$ ($z_* = 1089.80$, $L = 10\;\text{km}$, $\Omega_{\phi,\text{can}}(z_*) = 7.45\times 10^{-42}$), and sound-horizon shift $\lvert\Delta r_s/r_s\rvert < 10^{-15}$ without a collisionless cold component vs. $+31.94\%$ in a baryon-only cosmology. License: CC BY-NC 4.0.

- Added [`V26/`](V26/): bilingual HU/EN chapters `step1`–`step25`, `README.md`, `README_en.md`, `MANIFEST.txt`, `MANIFEST_en.txt`, `step23_25_gw170817_lensing_bullet_cmb_hu.pdf` (27 pages), `step23_25_gw170817_lensing_bullet_cmb_en.pdf` (27 pages), `V26_english_audit_package.pdf` / `V25_english_audit_package.pdf` (167 pages), `V26_english_translations.zip` / `V25_english_translations.zip` (27 files), `scalar-tensor-yukawa-fit_audit_package.zip` (393 files), `v26_hianypotlas_szamitas.md`, `v26_hianypotlas_ellenorzese_2026-10-28.md`, `SHA256SUMS_step23_25.txt` (20 verified entries), and `SHA256SUMS.txt` (392 verified entries).

## Time Attraction Law — Scalar-Tensor Yukawa Fit, V25 — 2026-10-27

DOI: [10.5281/zenodo.23699685](https://doi.org/10.5281/zenodo.23699685)

| Version | DOI |
|---|---|
| V25 | [10.5281/zenodo.23699685](https://doi.org/10.5281/zenodo.23699685) |
| V24 | [10.5281/zenodo.23680715](https://doi.org/10.5281/zenodo.23680715) |

Earlier V24 base reference: [10.5281/zenodo.23680715](https://doi.org/10.5281/zenodo.23680715) *(refers strictly to V24; DOI [10.5281/zenodo.23699685](https://doi.org/10.5281/zenodo.23699685) refers to V25. The V25 sign fixes, diagnostics, and conditional stability closure belong to V25)*.

Scalar-tensor, conformal/disformal, and Helmholtz–Yukawa (`yukawa_action_el`, Branch II-Fluid) analysis across galactic (175 SPARC galaxies, NGC 3198 control), laboratory (8558 kg granite chamber, 8-coil solenoid), white-dwarf (Sirius B conditional H0/H1), and relativistic neutron-star regimes (`step1`–`step22` in Hungarian and English). V25 incorporates the 4-component curved exterior Einstein–scalar vacuum BVP ($y=[\phi_L,\phi_L',m,\nu]$, $\nu_R(15.0)=-0.2463066872$), the exterior metric-coupling sign fix (`a_m = (2*psi0/r^2 + 2*dpsi0/r)/B0`) and the exact left-hand side sign `scalar_m_sign = -1.0` in the coupled GL2 radial pulsation operator ($L_u u = R_h\,\delta h$), multi-EOS central finite-difference Jacobian verification (`full_jacobian_multi_eos_and_points`), $s=r^2$ PCHIP + adaptive Gauss–Kronrod quadrature baryonic rest mass ($M_{B,\max}^{\text{quad}} = 2.42339\,M_\odot$ for SLy $L=10\;\text{km}$, $\alpha_Y=1$) vs. trapezoidal and single-pass ODE baryonic mass turning-point diagnostics (`baryonic_mass_and_first_law_audit`), and eigenfunction vs. static-tangent comparisons (`eigenmode_xi_nodes_and_static_tangent_audit`: dynamical $\omega_0^2=0$ root at $15.316410$ vs. ADM peak $15.316404$, $+5.80\times 10^{-6}\;\text{dex}$; interior relative $L^2$ differences $\delta h=5.04\times 10^{-4}$, $\delta m=1.77\times 10^{-4}$, $\delta\phi_L=2.27\times 10^{-4}$, $\delta\phi_L'=3.09\times 10^{-4}$ and $3.54\%$ free-surface displacement difference, with the stability closing statement formulated conditionally pending independent verification of the coupled variational derivation and boundary-condition matching). License: CC BY-NC 4.0.

- Added [`V25/`](V25/): bilingual HU/EN chapters `step1`–`step22`, `README.md`, `README_en.md`, `MANIFEST.txt`, `MANIFEST_en.txt`, `V25_english_audit_package.pdf` (109 pages), `V25_english_translations.zip`, `scalar-tensor-yukawa-fit_audit_package.zip` (341 files), `SHA256SUMS.txt` (341 verified entries), Python solvers, and CSV/JSON outputs.


## Time Attraction Law — Scalar-Tensor Yukawa Fit, V24 — 2026-10-27

Zenodo V24: [10.5281/zenodo.23680715](https://doi.org/10.5281/zenodo.23680715)

This is the V24 version of the Time Attraction Law (TAL) research, an independent theoretical physics program developing a scalar-tensor/dilaton framework for gravity. It documents derivation steps 1–22: dilaton definitions from V19–V23, Einstein↔Jordan/Clock conformal and disformal transformations, the Helmholtz–Yukawa action and the massive dilaton Klein–Gordon equation, covariant conservation and modified hydrostatic equilibrium, the TAL↔scalar-tensor/Brans–Dicke coupling dictionary with PPN parameters, and SPARC galactic consistency analysis (175 galaxies: 0 negative-density points with the 3D top-hat/Yukawa approach vs 239/303 with the derivative formula; NGC 3198 control: V_obs=146 km/s, V_bar=88.53 km/s, C_req=2.720). All Python programs, input and output data files, CSV/JSON tables, and SHA-256 checksums are included for full reproducibility. License: CC BY-NC 4.0.

- Added [`V24/`](V24/): Markdown chapters `step1`–`step22`, Python programs, input and output data files, CSV/JSON tables, `README.md`, `MANIFEST.txt`, `SHA256SUMS.txt` (313 verified entries), and `scalar-tensor-yukawa-fit_audit_package.zip`.
- English translation files: `step1_*_en.md`–`step22_*_en.md`, `README_en.md`, `MANIFEST_en.txt`.

## V23 (Zenodo V23) — 2026-10-25

Zenodo V23: [10.5281/zenodo.23639084](https://doi.org/10.5281/zenodo.23639084)

- Added [`V23/`](V23/): Task `50aa2db0` bilingual (EN/HU) 4-page technical reports (`tal_covariant_closure_50aa2db0_EN_2026-10-24.pdf`, `tal_covariant_closure_50aa2db0_HU_2026-10-24.pdf` and `.tex` sources), standalone archive (`tal_covariant_closure_50aa2db0_2026-10-24.zip`, SHA-256 `807082095cffb35433fbd720f5e04c0e4770723c4111fc3f3ce9289c1f7f4508`), Python solvers (`covariant_closure_50aa2db0.py` and bundled V21 modules), 4 CSV/JSON data tables, 3 figures, and `SHA256SUMS.txt` (17 verified entries).
- Updated `README.md`, `CITATION.cff`, and `CHANGELOG.md` with DOI `10.5281/zenodo.23639084`.

## V18 (GitHub) — 2026-10-21

GitHub V18 = Zenodo V20 (10.5281/zenodo.23540741)

Előző verzió: V19 – 7th model (10.5281/zenodo.23497128).
A Zenodo V20 rekord négy fájlja változatlanul a `V18/zenodo_v20/` mappában van. A `V18/final/` a V20 jelentés-PDF-hez
képest a revision3 review két szövegjavítását (és a review szerinti két pontosítást) tartalmazza; a kód és a CSV/JSON fájlok
bájtra azonosak a V20 csomagéval.

### Változások a V19 óta (a Zenodo V20 jelentésben és a `V18/final`-ban egyaránt)
- **Integrálfolytonosság:** L ≥ 2.6 m-re közvetlen külső különbségi integrál r = L/t helyettesítéssel (32 pontos
  Gauss–Legendre), levágás és radiális interpoláció nélkül; a korábbi 0.01268 J/A²-es mesterséges eltolás megszűnt.
  Folytonossági teszt L = 2.99 / 3.00 / 3.01 m-nél: relatív eltérés 0 / −7.4·10⁻¹⁶ / −1.5·10⁻¹⁵; a 2.6–2.9 m-es
  átfedésben ≤ 2.9·10⁻¹⁵ (`csv/continuity_test.csv`).
- **Háttértér-kereszttag lehatárolása:** a §4 polaritásmondata kiegészítve a 2B_bg·B_coil kereszttaggal; a közölt
  −1.20×10⁻⁴⁸ érték az izolált páros tagra vonatkozik, nem minden lehetséges egyszerű ON/OFF mérés teljes előrejelzése.
- **Biztonsági mondat cseréje:** az Onderdonk-becslés csak idealizált adiabatikus olvadási idő; ebből biztonságos
  impulzushossz nem állapítható meg, a számított nagyáramú esetek nem üzemeltetési javaslatok.
- **291.7 mm mért menetátmérő, mérési jegyzőkönyvvel (1.2 pont):** 2025-11-13, tolómérő (0.02 mm felbontás), mérte
  Szabolcsi Dávid, 5 egymást követő leolvasás, mind 291.7 mm (átlag 291.7 mm, mintaszórás 0); a 300 mm a tekercstest
  pereme (külső méret). A térmodell a mért 291.7 mm-rel számol (B a fő órán 11.63 µT).
- **Konvergencia-közlés:** a szórás definíciója (a 4 futás mintaszórása, n − 1 nevezővel), teljes tartomány és
  mintaszórás táblázatban; a négy MC relatív hiba külön: 2.17 % / 0.99 % / 1.14 % / 4.04 % (L = 0.316 / 0.631 / 1.0 / 2.0 m).
- **„Főóra-egyenérték” megnevezés** a táblázatban (2.20·10⁻⁶ /T; 0.189 /T²).

### A revision3 review pontjai, a `V18/final`-ban alkalmazva (a Zenodo V20 PDF-ben még nem)
- **Távoli „0 szórás” megjegyzés** (konvergenciatáblázat, L = 2.6–100 m): „A négy futás ebben a tartományban azonos nlo
  és nt beállítást használ. A nulla mintaszórás ezért nem távoli hibabecslés; a távoli konvergenciát nlo és nt külön
  változtatásával kell vizsgálni.”
- **Hőkontroll átfogalmazása** (§4, 5. pont): a „Így a be/ki különbség nem tartalmaz hőmérsékleti lépést.” mondat helyett:
  „Az azonos összteljesítményű, kis maradékterű kontroll célja a kapcsolással korrelált termikus változás csökkentése.
  A be- és kikapcsolt állapotok hőmérsékleti azonosságát és a kontroll maradékterét méréssel ellenőrizni kell; a maradék
  eltérést a frekvenciabecslés bizonytalanságába kell foglalni.”
- **L = 0.95 m illesztési hiba elismerése:** a V20 PDF már közölte a teljes energiák 1.4·10⁻³ J/A²-es (0.06 %) eltérését
  és az ebből adódó ugrást; a `V18/final` a pontos értékeket is megadja: belső forma 2.17738947, külső forma
  2.17597607 J/A², illesztési hiba 0.00141340 J/A² (a belső érték 0.0649 %-a).
- **§5 első pontja:** a −1.202·10⁻⁴⁸ az „izolált, polaritásra páros tekercs-B² tag” számított differenciális TAL-jele.

### V20 kézirat (angol, Foundations of Physics)

- Hozzáadva: `V18/manuscript/tal_v20_fop.pdf` és `V18/manuscript/tal_v20_fop_manuscript.zip` (LaTeX-forrás, ábrák, szkript).
- A kézirat tartalmazza a revision3 review két szövegcseréjét (a távoli nulla mintaszórásról szóló megjegyzést és a hőkontroll-mondatot), és hivatkozik a `revision3_checks.json`-ra.
- A Zenodo-feltöltést a szerző maga végzi; ez a commit a Zenodóhoz nem nyúl.

### Ellenőrzések
- `V18/revision3_checks.json`: a szerző pipeline-ja generálta 2026-10-21-én (`V18/make_revision3_checks.py`), nem a bíráló
  eredeti fájlja (a bíráló `check_revision3.py` szkriptje nem áll rendelkezésre). Tartalma: 18/18 SHA-256 egyezés a
  `V18/final/SHA256SUMS.txt` alapján; B a fő és a referenciaórán független köráram-összeggel (8 × 2000 menet) vs. a csomag
  térfüggvénye (relatív eltérés −4.3·10⁻⁸, ill. −7.6·10⁻⁹; 11.6329 µT, ill. 0.43054 µT); célzott főcsúcs-újrafuttatás
  L = 0.630957 m-nél (−1.2017·10⁻⁴⁸, egyezik a JSON-nal); külső integrálok L = 2.6 / 3.0 / 10 / 100 m-nél, nlo és nt
  együttes finomításával (6000 → 12000, 32 → 64; relatív változás −9.1·10⁻⁷ … −3.0·10⁻⁴); az L = 0.95 m-es maradék
  számtana (0.00141340 J/A², 0.0649 %, egyezik a teljes energiák különbségével).

### Repó-szintű változások
- `LICENSE`: a Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0) hivatalos jogi szövege.
- `CITATION.cff`: érvényes CFF formátum, licenc `CC-BY-NC-4.0`, DOI 10.5281/zenodo.23540741 (Zenodo V20 / GitHub V18),
  javított GitHub URL (`unbekanntedavid-glitch`).
- Nem része a csomagnak: NIST SP 1065 PDF.
