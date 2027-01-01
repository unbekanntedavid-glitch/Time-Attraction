# CHANGELOG — TAL R02a G03-SC Candidate Computation (v1.0 → v1.0.1 → v1.1)

**Author / Szerző:** David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
**License / Licenc:** CC BY-NC 4.0 International — Commercial use only with the author's permission.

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
