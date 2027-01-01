# CHANGELOG — TAL R02a G03-SC Candidate Computation (v1.0 → v1.0.1 → v1.1 → v1.1.1)

**Author / Szerző:** David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
**License / Licenc:** CC BY-NC 4.0 International — Commercial use only with the author's permission.

## v1.1.1 (2027-01-01)
- **EN:**
  - Documentation-only correction of v1.1. SC11-C01: 1(c) changed from MET to `OBSERVED_REFINEMENT_RANGE_BELOW_THRESHOLD_TOTAL_UNCERTAINTY_NOT_ESTABLISHED`; causal wording narrowed. SC11-C02: corrected the sec1/sec2 mass range (2.728e-12 → 2.724e-12), the R and b1 margin ratios, the common fine-level state-difference bound (8.884e-12 → 8.894e-12), and the Hungarian terminology. See `ERRATUM_v1_1_1_EN.md` for all old → new values.
  - Added `results/closure_proposal_evaluation_v1_1_1.json`; retained the original evaluation and v1.1 documentation as labelled historical records.
  - Preserved original run JSONs, sources, runners, logs, frozen specifications and freeze records byte-identically (`preserved_v1_1_files.json`). No new computation.
- **HU:**
  - A v1.1 kizárólag dokumentációs javítása. SC11-C01: az 1(c) státusza MET helyett `OBSERVED_REFINEMENT_RANGE_BELOW_THRESHOLD_TOTAL_UNCERTAINTY_NOT_ESTABLISHED`; az oksági megfogalmazás szűkítve. SC11-C02: javítva a sec1/sec2 tömegeltérésének terjedelme (2,728e-12 → 2,724e-12), az R és b1 tartalékarányai, a finom szintek állapoteltérésének közös felső korlátja (8,884e-12 → 8,894e-12), valamint a magyar megnevezés. A régi → új értékek: `ERRATUM_v1_1_1_HU.md`.
  - Hozzáadva: `results/closure_proposal_evaluation_v1_1_1.json`; az eredeti értékelés és a v1.1 dokumentáció címkézett történeti dokumentumként megmaradt.
  - Az eredeti futási JSON-ok, források, futtatók, naplók, befagyasztott specifikációk és befagyasztási rekordok bájtról bájtra változatlanok (`preserved_v1_1_files.json`). Új számítás nem történt.

### Scope clarifications (EN) — v1.1.1

1. The v1.0 → v1.1 change was not solely one internal rtol. The external background integration rule also tightened: `ext_rtol=min(3e-13, self.rtol)`, `ext_atol=min(1e-15, self.rtol*1e-3)`, so the base external atol is 3e-16 instead of 1e-15. The P03/P05 workflows also received the new background tolerance. The result is therefore not provably attributable to one isolated numerical parameter.
2. The recorded freeze times precede the run starts. This is internal chronological consistency, not an independently certified timestamped pre-registration.
3. The unsplit reference numbers differ slightly per environment and must not be treated as one fixed primary set. Each environment is compared with its own unsplit reference. primary_py3135: R = 11.706074277470979 km, M = 2.0672673224134996 km, b1 = 2.554943475110334; sec1_py31216_np1264 and sec2_py3123_np1264: R = 11.706074277334789 km, M = 2.0672673224161944 km, b1 = 2.554943475077998.
4. The fine-level mass differences (piecewise minus unsplit) are all negative in sign. The small range does not exclude a common reference/method error.
5. Only summary maxima of the state differences are stored, not the raw state grids. The state differences themselves therefore cannot be reconstructed from raw grids in this package.
6. P08: three of the four controls (P08-a, P08-b, P08-c) are structural/applicability controls and one (P08-d) is a numerical residual-threshold control. They are not four independent numerical-failure proofs.
7. `verify-stored` checks only 8 targeted groups, and the cross-environment comparator compares 9 numbers and 8 gate flags. These do not re-verify the whole stored result or the raw states.

**P06 resolved; closure of the whole G03 is not yet established.** The original G03 FAIL (0.0006336400706937403 > 1e-8) remains a historical result. The reference-star and σ_A^(3) computations remain blocked. This check and documentation correction do not reopen DE7 v1.3.2.

### Hatóköri pontosítások (HU) — v1.1.1

1. A v1.0 → v1.1 változás nem kizárólag egyetlen belső rtol módosítása volt. A háttér külső integrálásának szabálya is szigorodott: `ext_rtol=min(3e-13, self.rtol)`, `ext_atol=min(1e-15, self.rtol*1e-3)`, így az alapfutás külső atol értéke 1e-15 helyett 3e-16. A P03/P05 munkafolyamatok is megkapták az új háttértoleranciát. Az eredmény ezért nem tulajdonítható bizonyítottan egyetlen izolált numerikus paraméternek.
2. A rögzített befagyasztási idők megelőzik a futások kezdetét. Ez belső időrendi konzisztencia, nem függetlenül hitelesített időbélyeges előzetes regisztráció.
3. A bontatlan referencia számai környezetenként kis mértékben eltérnek; nem kezelhetők az elsődleges környezet egyetlen rögzített számsoraként. Minden környezet a saját bontatlan referenciájával van összevetve. primary_py3135: R = 11.706074277470979 km, M = 2.0672673224134996 km, b1 = 2.554943475110334; sec1_py31216_np1264 és sec2_py3123_np1264: R = 11.706074277334789 km, M = 2.0672673224161944 km, b1 = 2.554943475077998.
4. A finom szinteken a tömegkülönbségek (szakaszokra bontott mínusz bontatlan) előjele mindenütt negatív. A kis terjedelem nem zárja ki a közös referencia- vagy módszerhibát.
5. Az állapotkülönbségeknek csak összegző maximumai vannak tárolva, a nyers állapotrácsok nem. Maguk az állapotkülönbségek ezért ebben a csomagban nyers rácsokból nem állíthatók vissza.
6. P08: a négy kontrollból három (P08-a, P08-b, P08-c) szerkezeti/alkalmazhatósági kontroll, egy (P08-d) pedig numerikus reziduumküszöb-kontroll. Nem négy független bizonyíték numerikus hibára.
7. A `verify-stored` csak 8 célzott ellenőrzési csoportot vizsgál, a környezetközi összehasonlító pedig 9 számot és 8 kapuzászlót hasonlít össze. Ezek nem ellenőrzik újra az egész tárolt eredményt vagy a nyers állapotokat.

**P06 rendezve; az egész G03 lezárása még nem igazolt.** Az eredeti G03 FAIL (0.0006336400706937403 > 1e-8) történeti eredmény marad. A referenciacsillag- és a σ_A^(3)-számítás továbbra is zárolt. Ez az ellenőrzés és dokumentációs javítás nem nyitja újra a DE7 v1.3.2-t.

## v1.1 (2027-01-01)
- **EN:**
  - Pre-registered `spec/g03_sc_spec_and_criteria_v1_2.json` (21:56:52 CET) and frozen `scripts/run_g03_sc_candidate_v1_1.py` + `results/runner_freeze_record_v1_1.json` (22:00:02 CET) prior to any v1.1 run; preserved v1.0 runner (`scripts/run_g03_sc_candidate.py`) and v1.0.1 delivery unchanged.
  - Tightened `base_bg_rtol` from `3e-12` to `3e-13` while keeping all spec v1.1 thresholds, comparison tolerances, and gate definitions P01–P08 unchanged.
  - Added unified diff `scripts/run_g03_sc_candidate_v1_0_to_v1_1.diff` and updated manifest check to `SHA256SUMS_G03_SC_jeloltszamitas_v1_1`.
  - Added pre-registered 8-level diagnostic convergence ladder (`3e-10` to `1e-14`), checking SciPy's `100*eps` floor clamping, successive common-grid 6-component state vector differences, and full-precision piecewise/unsplit/signed/abs/rel comparisons for `R`, `M`, and `b1` at every level and environment.
  - Executed in 3 environments (`primary_py3135`, `sec1_py31216_np1264`, `sec2_py3123_np1264`): all 3 exited `0`, P01–P08 PASS (`P06 dM_rel = 5.260e-11` primary, `5.391e-11` sec1/sec2; P08 evaluated and 4/4 negative controls rejected).
  - Added separate post-freeze evaluation `results/closure_proposal_evaluation_v1_1.json` against the author's 21:57 CET closure proposal: Part 1(e) and Part 2(i)–(ii) are not met -> "P06 resolved; closure of the whole G03 is not yet established."
- **HU:**
  - Előre rögzített `spec/g03_sc_spec_and_criteria_v1_2.json` (21:56:52 CET) és befagyasztott `scripts/run_g03_sc_candidate_v1_1.py` + `results/runner_freeze_record_v1_1.json` (22:00:02 CET) minden v1.1 futás előtt; az eredeti v1.0 futtató és a v1.0.1 csomag változatlanul megőrizve.
  - A `base_bg_rtol` értéke `3e-12`-ről `3e-13`-ra szigorítva, a v1.1 specifikáció minden küszöbének, összehasonlítási toleranciájának és P01–P08 kapudefiníciójának változatlansága mellett.
  - Hozzáadva a `scripts/run_g03_sc_candidate_v1_0_to_v1_1.diff` egységes diff, és a manifeszt-ellenőrzés `SHA256SUMS_G03_SC_jeloltszamitas_v1_1` névre frissítve.
  - Beépítve a 8 szintű diagnosztikai konvergencialétra (`3e-10`–`1e-14`), a SciPy `100*eps` korlátozásának rögzítésével, egymást követő közös rácsú 6 komponensű állapotvektor-eltérésekkel és pontos `R, M, b1` (szegmentált, bontatlan, előjeles, abszolút, relatív) összehasonlításokkal.
  - Mindhárom környezetben (`primary_py3135`, `sec1_py31216_np1264`, `sec2_py3123_np1264`) `0` kilépési kód, P01–P08 PASS (`P06 dM_rel = 5,260e-11` elsődleges, `5,391e-11` sec1/sec2; P08 értékelve, 4/4 negatív kontroll elutasított).
  - Hozzáadva a külön, befagyasztás utáni `results/closure_proposal_evaluation_v1_1.json` értékelés a szerző 21:57 CET-es lezárási javaslatához: az 1(e) és a 2(i)–(ii) feltétel nem áll fenn -> „P06 rendezve; az egész G03 lezárása még nem igazolt.”

## v1.0.1 (2027-01-01)
- Documentation erratum copy of v1.0 (Zenodo 25875487); frozen v1.0 runner and results JSONs unchanged; P06 FAIL (`5.731e-10` primary, `5.746e-10` sec1/sec2), P08 NOT_EVALUABLE, exit code 3.

## v1.0 (2027-01-01)
- Initial G03-SC candidate computation at `base_bg_rtol = 3e-12`; FAIL (exit code 3).
