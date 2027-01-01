# ERRATUM — TAL R02a G03-SC v1.1.1

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X) · **Version:** v1.1.1 (2027-01-01)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

Documentation-only correction of the G03-SC v1.1 package (ZIP SHA-256 `594fb7e13cad9e655d404a6f3953742fc9521e569d48b780d61953b846707839`), which remains unchanged. Corrections apply to both READMEs, both PDFs, the metadata and the separate corrected evaluation `results/closure_proposal_evaluation_v1_1_1.json`.

## SC11-C01 — Observed refinement range and causal wording

- **Old:** 1(c): MET. "Uncertainty does not straddle any threshold."

  **New:** 1(c): `OBSERVED_REFINEMENT_RANGE_BELOW_THRESHOLD_TOTAL_UNCERTAINTY_NOT_ESTABLISHED`. "The observed range of the examined fine levels is substantially smaller than the margin to the threshold, and all examined fine levels pass. This is refinement-stability evidence; the position of the overall error uncertainty relative to the threshold is not established."

- **Old:** Non-monotonicity attributed to floating-point/brentq floor effects near 1e-13..1e-14.

  **New:** The rtol floor itself is established in the configuration and the stored tolerance mapping. The fluctuation is consistent with floating-point/brentq floor effects, but this cause is not separately established; the ladder does not identify the cause of the fluctuation.

## SC11-C02 — Numerical and textual corrections

- **Old:** sec1/sec2 last-4 dM_rel range: 2.728e-12.

  **New:** 2.724340146167431e-12 (≈ 2.724e-12). The original machine-readable numerical table already contained the correct value.

- **Old:** R and b1 margins exceed their ranges by >2000×.

  **New:** For R, the margin/range ratio is 39814.19× in primary and 37349.48× in sec1/sec2; for b1 it is 2056.66× in primary and 869.44× in sec1/sec2.

- **Old:** 1(b): successive max_abs_state_diff <= 8.884e-12, worded as if valid for all environments.

  **New:** Primary 8.884004643050503e-12; sec1/sec2 8.893330516457354e-12; common rounded bound <= 8.894e-12. The separate value 8.884e-12 remains correct where it describes only primary data.

- **Old:** Hungarian terminology: „szórás”.

  **New:** Hungarian terminology: „terjedelem (max–min)”, the difference between maximum and minimum, not a statistical standard deviation. JSON field names containing spread are retained for traceability; the corrected JSON defines their meaning.

The corrected ratios were recomputed for every environment as (threshold − maximum of the last four values) / (maximum − minimum of the last four values), using only stored results. See `preserved_v1_1_files.json`.

## Scope clarifications

1. The v1.0 → v1.1 change was not solely one internal rtol. The external background integration rule also tightened: `ext_rtol=min(3e-13, self.rtol)`, `ext_atol=min(1e-15, self.rtol*1e-3)`, so the base external atol is 3e-16 instead of 1e-15. The P03/P05 workflows also received the new background tolerance. The result is therefore not provably attributable to one isolated numerical parameter.
2. The recorded freeze times precede the run starts. This is internal chronological consistency, not an independently certified timestamped pre-registration.
3. The unsplit reference numbers differ slightly per environment and must not be treated as one fixed primary set. Each environment is compared with its own unsplit reference. primary_py3135: R = 11.706074277470979 km, M = 2.0672673224134996 km, b1 = 2.554943475110334; sec1_py31216_np1264 and sec2_py3123_np1264: R = 11.706074277334789 km, M = 2.0672673224161944 km, b1 = 2.554943475077998.
4. The fine-level mass differences (piecewise minus unsplit) are all negative in sign. The small range does not exclude a common reference/method error.
5. Only summary maxima of the state differences are stored, not the raw state grids. The state differences themselves therefore cannot be reconstructed from raw grids in this package.
6. P08: three of the four controls (P08-a, P08-b, P08-c) are structural/applicability controls and one (P08-d) is a numerical residual-threshold control. They are not four independent numerical-failure proofs.
7. `verify-stored` checks only 8 targeted groups, and the cross-environment comparator compares 9 numbers and 8 gate flags. These do not re-verify the whole stored result or the raw states.

## Manifest check of the frozen runner (following v1.0.1 E6)

As in erratum E6 of v1.0.1, the historical manifest `SHA256SUMS_G03_SC_jeloltszamitas_v1_1` is retained byte-identically. The frozen v1.1 runner reads that historical manifest and requires the directory to match the v1.1 file set. In this v1.1.1 directory, its default manifest check therefore reports a manifest set mismatch and exits with code 1. Check this copy with `sha256sum -c SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1`. Then run `verify-stored --skip-manifest`, chained to the manifest check with && so that the stored-data check does not run if the v1.1.1 manifest check fails. In this procedure, `--skip-manifest` follows a successful v1.1.1 integrity check. The preserved original v1.0 runner reads `SHA256SUMS_G03_SC_jeloltszamitas_v1_0` and is not used to check this copy.

```bash
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_primary_py3135.json
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_sec1_py31216_np1264.json
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_sec2_py3123_np1264.json
```

## Unchanged computational content

No new solver, BVP or multi-environment computation was performed. The earlier v1.1 READMEs, changelog and PDFs are retained in `historical_v1_1_report/`; the original evaluation remains at `results/closure_proposal_evaluation_v1_1.json`. These historical documents contain the superseded statements.

| File / Fájl | SHA-256 |
|---|---|
| `LICENSE_CC_BY_NC_4_0.txt` | `8d7a9957fffa1145740288bb2c6492a08c050bb42517edf2bb42d27adf724283` |
| `SHA256SUMS_G03_SC_jeloltszamitas_v1_1` | `978ecbbba284a712ac40ab16eb96b22854c464ba1d7c4661c8b93f986cb9a000` |
| `inputs/acceptance_criteria_g03_diagnozis_v1_0.json` | `c713bc9655399c7c291c3296b85fd1e02a0b31d80bd4515e4ef5a392e7de0f86` |
| `inputs/g03_diagnozis_results.json` | `bc092e8d575f9a3cea3e5f0bf4efce9e70656c289c218343c025bc7d2f882630` |
| `inputs/m5d_reference_star_v1_1.json` | `25cfb5c25ebe4cfe190ae0d5ac984d7aa5501bf70dc40e30f175ca22fa170240` |
| `inputs/tal_sgr_bvp_core.py` | `e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207` |
| `logs/run_primary_py3135.log` | `48d42094924a2f64ca24b88fe697354e5efe79786a166f48c9183ae4cc322620` |
| `logs/run_sec1_py31216_np1264.log` | `5b4c52aaa348cafe61deb6d674c58ddeb3003492fb0183a10eb6830db7b6a956` |
| `logs/run_sec2_py3123_np1264.log` | `532445488efc0104dd7b06921b7c8250a930fbb28460299b3a38a83407fa4f4a` |
| `requirements.txt` | `dea3561fc2c65309369646673ef4ac7d04dbd23238b5fbea6fcb30ba37a039a7` |
| `results/closure_proposal_evaluation_v1_1.json` | `03a5c19214e599729d2d6f3a3c0ff24e8a9d54c7eb0eb2e68f36f2b59896911a` |
| `results/g03_sc_v1_1_results_primary_py3135.json` | `dae3da243ccb39b9d4edb52572d42d386d74ae49a4a24d5411499bce29b89987` |
| `results/g03_sc_v1_1_results_sec1_py31216_np1264.json` | `cd99c0fc55edad7e7615dca95d0ea72cf3457309dd861d5c27aec3a576d697a1` |
| `results/g03_sc_v1_1_results_sec2_py3123_np1264.json` | `0e4a6647347545cd4178c899c634ddbde8d16469634b07aadf6bc91221ac7e2e` |
| `results/runner_freeze_record_v1_0.json` | `345f009cb2bf01e6e25e79c0ed9ff27b3c4150ef31595c0e793d1375c6968e07` |
| `results/runner_freeze_record_v1_1.json` | `fda85eaec80af47c6569ca061822fbf3d2db8ba7be7934586be658d4829e8536` |
| `scripts/run_g03_sc_candidate.py` | `2e8f7e9e789dbb39f4ee6acfa66e72dc6a348a63d3dadc1b2ab44c8ea2f32674` |
| `scripts/run_g03_sc_candidate_v1_0_to_v1_1.diff` | `3d3b616ae91eb1edfd584bc8c8ab19a132619f78f8e150e21c580ce99b032848` |
| `scripts/run_g03_sc_candidate_v1_1.py` | `8c6b61ad9ca9a7665a043cc6fb3456edcee6ea48246c90d78f18da7c3ae4e055` |
| `spec/g03_sc_spec_and_criteria_v1_0.json` | `7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488` |
| `spec/g03_sc_spec_and_criteria_v1_1.json` | `2031fbf52f866273619e5ec418eed7bbd4acaf8e4cd09c0fb93d43458f2b77e9` |
| `spec/g03_sc_spec_and_criteria_v1_2.json` | `7cb6f0b0f754a64286c8cd67a2ea99b29a432f2d1eaa01656c5221b29e556bc7` |

**P06 resolved; closure of the whole G03 is not yet established.** The original G03 FAIL (0.0006336400706937403 > 1e-8) remains a historical result. The reference-star and σ_A^(3) computations remain blocked. This check and documentation correction do not reopen DE7 v1.3.2.
