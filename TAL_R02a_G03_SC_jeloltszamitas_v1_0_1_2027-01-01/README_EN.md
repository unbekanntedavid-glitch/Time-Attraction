# TAL R02a — G03-SC Candidate Computation (v1.0.1)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

- **Document type:** Report / Technical note (not peer-reviewed)
- **Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **AI contribution statement:** The v1.0 candidate runner, its multi-environment execution, and the bilingual documentation of v1.0 and v1.0.1 were prepared with AI assistance under authorial direction. All physical, methodological and gate-adoption decisions remain solely with the author.
- **Version / Date:** v1.0.1 — 2027-01-01
- **Based on:** v1.0 (ZIP SHA-256 `3c0a1b8db19316da941acef3c002df10293ebdc4529ffd9405aa0e48b9e92672`), corrected after finding SC-C01 of the author's targeted audit of v1.0.
- **Specification implemented by the unchanged runner:** G03-SC Specification v1.1.
- **Benchmark:** Existing M5-d reference star (SLy4, 1.4 Msun, G0_calibrated). No new reference star and no sigma_A^(3) computation.

## Nature of v1.0.1

v1.0.1 is a narrow correction of claim strength and documentation only. **No new computation was performed**: no solver, runner, verifier or comparator was run for v1.0.1. **v1.0.1 was not re-executed.** Its computational content is byte-identical to v1.0, as shown by the hashes listed below. The detailed clarification is in `ERRATUM_v1_0_1_EN.md` (and `ERRATUM_v1_0_1_HU.md`).

## Status and Outcome (unchanged from v1.0)

- **Candidate run outcome (all 3 tested environments of v1.0):** **FAIL** (exit code `3`).
- **P06: FAIL.** `|dM|/M = 5.7310067422e-10` (5.7310e-10) in the primary environment and `5.7456509835e-10` (5.7457e-10) in both secondary environments, above `1e-10`.
- **P08: not evaluable** (`NOT_EVALUABLE_BASE_P02_P06_FAILED`).
- **Original G03: FAIL** (`0.0006336400706937403 > 1e-8`), preserved untouched.
- **G03-SC candidate gate: not accepted.**
- The background-refinement M difference of about `5.2e-10` is a **diagnostic clue only**, not a proven cause of the P06 failure, and justifies no threshold change.
- The FAIL is **not a physical exclusion of TAL**.
- No threshold relaxation, no point dropping and no method change were applied.

## P07 (SC-C01)

- **P07 is a finite heuristic sensitivity diagnostic.** Fulfilment of the global error-estimation requirement is **NOT ESTABLISHED**.
- Audit reasons: (1) the external basis maximum is logged but is not part of the K formula; (2) no link is derived between K and the estimated norm of the solution operator of the interior–exterior BVP; (3) the four background tolerances form a refinement table, not a Richardson estimate, and the mass differences relative to the finest row are non-monotone (about 3.28e-11, 3.07e-11, then 5.205e-10); (4) the `p05_res` argument is unused and `p07_boost_tols` controls nothing; (5) the P07 `pass` condition checks only finiteness.
- Stored numbers, unchanged: K = 308073.72, ê_Y = 2.988e-5, κ₂ = 5.663, κ∞ = 12.53 (primary). They are **not a proven error, not an error bound, and not a TAL signal**.
- **Separation of the historical flag:** the frozen runner v1.0 stored `P07.pass = true` and printed `P07 (PASS)`. This literal flag means only that the listed diagnostic scalars are finite. It is kept unchanged in the stored JSONs and logs, and it is **not** a passed P07 criterion. The audit classification is the one stated above.

## Unchanged computational files (byte-identical to v1.0)

| File | SHA-256 |
|---|---|
| `scripts/run_g03_sc_candidate.py` | `2e8f7e9e789dbb39f4ee6acfa66e72dc6a348a63d3dadc1b2ab44c8ea2f32674` |
| `results/runner_freeze_record_v1_0.json` | `345f009cb2bf01e6e25e79c0ed9ff27b3c4150ef31595c0e793d1375c6968e07` |
| `results/g03_sc_results_primary_py3135.json` | `4838604e088703d0169f2aaff45e9b11209460737f7a9f442ddad2ef7c8be9d6` |
| `results/g03_sc_results_sec1_py31216_np1264.json` | `e3418f1d4d09449b22f9f9ef88d945412cf94fba5fcd62ee35834de60df3b7b6` |
| `results/g03_sc_results_sec2_py3123_np1264.json` | `86733e3a5296729b22848fc8c9ffc694e9e9d34e5c44bcea5a22d784f0694afc` |
| `inputs/tal_sgr_bvp_core.py` | `e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207` |
| `inputs/m5d_reference_star_v1_1.json` | `25cfb5c25ebe4cfe190ae0d5ac984d7aa5501bf70dc40e30f175ca22fa170240` |
| `inputs/g03_diagnozis_results.json` | `bc092e8d575f9a3cea3e5f0bf4efce9e70656c289c218343c025bc7d2f882630` |
| `inputs/acceptance_criteria_g03_diagnozis_v1_0.json` | `c713bc9655399c7c291c3296b85fd1e02a0b31d80bd4515e4ef5a392e7de0f86` |
| `spec/g03_sc_spec_and_criteria_v1_0.json` | `7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488` |
| `spec/g03_sc_spec_and_criteria_v1_1.json` | `2031fbf52f866273619e5ec418eed7bbd4acaf8e4cd09c0fb93d43458f2b77e9` |

The runner configuration is part of the unchanged runner source and is recorded in the unchanged freeze record.

## Credibility and Independence Caveat

This is a **same-author internal numerical check**, not an independent validation. The equation core, background ODE, EOS table and boundary construction are shared. The author's audit of v1.0 checked package integrity, the source statically, and the arithmetic consistency of the stored data; it was not a separate numerical replay.

## Earlier logs

The earlier clean-extraction raw logs of v1.0 are kept unchanged in `historical_v1_0_logs/`. They are bound to the original v1.0 ZIP SHA-256 `3c0a1b8db19316da941acef3c002df10293ebdc4529ffd9405aa0e48b9e92672`, are evidence for v1.0 only, and are **not** evidence that v1.0.1 was run. See `historical_v1_0_logs/LABEL_historical_v1_0_logs_EN_HU.md`.

## Integrity check of v1.0.1

```bash
sha256sum -c SHA256SUMS_G03_SC_jeloltszamitas_v1_0_1
```

The manifest lists every file of the package directory except the manifest itself. Note on the frozen runner: its built-in manifest check reads `SHA256SUMS_G03_SC_jeloltszamitas_v1_0` and requires the v1.0 file set, so in this v1.0.1 directory it is expected to report a manifest set mismatch (static reading; not tested by running). See `ERRATUM_v1_0_1_EN.md`, E6. The commands documented in the historical v1.0 README refer to the v1.0 package.

## Change list: v1.0 → v1.0.1

1. New erratum files `ERRATUM_v1_0_1_EN.md` and `ERRATUM_v1_0_1_HU.md`: P07 is described as a finite heuristic sensitivity diagnostic; fulfilment of the global error-estimation requirement is NOT ESTABLISHED; the audit reasons SC-C01 are stated; the historical runner flag `P07=true` is separated from the audit classification.
2. New v1.0.1 report PDFs (EN/HU) and new READMEs (EN/HU) with the same narrowed P07 statement. The P07 row of the results table is labelled as a finite heuristic sensitivity diagnostic, not as a passed criterion.
3. New bilingual changelog `CHANGELOG_EN_HU.md` with this change list; the v1.0 changelog is kept unchanged in `historical_v1_0_report/`.
4. The earlier v1.0 raw logs are included unchanged in `historical_v1_0_logs/`, with a bilingual label binding them to the original v1.0 ZIP hash `3c0a1b8d…` and stating that they are not evidence that v1.0.1 was run.
5. The v1.0 report PDFs, READMEs and changelog are kept unchanged in `historical_v1_0_report/`, with a bilingual label.
6. The historical v1.0 manifest `SHA256SUMS_G03_SC_jeloltszamitas_v1_0` is kept unchanged; a fresh manifest `SHA256SUMS_G03_SC_jeloltszamitas_v1_0_1` covers the v1.0.1 files.
7. Unchanged: the frozen runner, its configuration, the freeze record, the three results JSONs, the frozen inputs, the specifications, `requirements.txt` and the license file. No number, threshold or status of P06, P08 or the original G03 changed. No new computation was performed.

## Package File List

Files inside the ZIP:

- `TAL_R02a_G03_SC_jeloltszamitas_v1_0_1_EN.pdf`
- `TAL_R02a_G03_SC_jeloltszamitas_v1_0_1_HU.pdf`
- `ERRATUM_v1_0_1_EN.md`
- `ERRATUM_v1_0_1_HU.md`
- `README_EN.md`
- `README_HU.md`
- `CHANGELOG_EN_HU.md`
- `LICENSE_CC_BY_NC_4_0.txt`
- `requirements.txt`
- `SHA256SUMS_G03_SC_jeloltszamitas_v1_0_1`
- `SHA256SUMS_G03_SC_jeloltszamitas_v1_0 (historical v1.0 manifest, unchanged)`
- `scripts/run_g03_sc_candidate.py (frozen runner, unchanged)`
- `results/runner_freeze_record_v1_0.json (unchanged)`
- `results/g03_sc_results_primary_py3135.json (unchanged)`
- `results/g03_sc_results_sec1_py31216_np1264.json (unchanged)`
- `results/g03_sc_results_sec2_py3123_np1264.json (unchanged)`
- `spec/g03_sc_spec_and_criteria_v1_0.json (unchanged)`
- `spec/g03_sc_spec_and_criteria_v1_1.json (unchanged)`
- `inputs/tal_sgr_bvp_core.py (unchanged)`
- `inputs/m5d_reference_star_v1_1.json (unchanged)`
- `inputs/g03_diagnozis_results.json (unchanged)`
- `inputs/acceptance_criteria_g03_diagnozis_v1_0.json (unchanged)`
- `historical_v1_0_logs/RAW_LOGS_clean_extraction_delivered_ZIP_v1_0.txt (unchanged v1.0 log)`
- `historical_v1_0_logs/RAW_LOGS_clean_extraction_delivered_ZIP_v1_0.zip (unchanged v1.0 log archive)`
- `historical_v1_0_logs/LABEL_historical_v1_0_logs_EN_HU.md`
- `historical_v1_0_report/TAL_R02a_G03_SC_jeloltszamitas_v1_0_EN.pdf (unchanged v1.0 report)`
- `historical_v1_0_report/TAL_R02a_G03_SC_jeloltszamitas_v1_0_HU.pdf (unchanged v1.0 report)`
- `historical_v1_0_report/README_EN.md, README_HU.md, CHANGELOG_EN_HU.md (unchanged v1.0 documents)`
- `historical_v1_0_report/LABEL_historical_v1_0_report_EN_HU.md`

The metadata TXT `ZENODO_ACADEMIA_METADATA_R02a_G03_SC_jeloltszamitas_v1_0_1_EN_HU.txt` is delivered beside the ZIP, outside it. The CC BY-NC 4.0 license itself is inside the ZIP, in the PDFs, the READMEs and `LICENSE_CC_BY_NC_4_0.txt`.
