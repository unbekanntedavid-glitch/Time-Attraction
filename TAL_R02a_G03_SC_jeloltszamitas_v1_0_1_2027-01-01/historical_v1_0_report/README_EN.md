# TAL R02a — G03-SC Candidate Computation (v1.0)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

- **Document type:** Technical Report / Candidate Computation Package (not peer-reviewed)
- **Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **Version / Date:** v1.0 — 2027-01-01
- **Specification implemented:** G03-SC Specification v1.1 (preserved P01–P09 JSON SHA-256 `7cdc45484005342b...` + v1.1 JSON SHA-256 `2031fbf52f866273...` with operative supplement `18:58 CET = 17:58 UTC`)
- **Benchmark:** Existing M5-d reference star (SLy4, 1.4 Msun, G0_calibrated). No new reference star and no sigma_A^(3) computation.

## Status and Outcome

- **Original G03:** **FAIL** (`0.0006336400706937403 > 1e-8`), preserved untouched and never relabelled as a pass.
- **G03-SC gate status:** Proposed replacement gate, **not accepted**.
- **Candidate run outcome (all 3 tested environments):** **FAIL** (exit code `3`).
  - **Passed criteria:** P01 (side-by-side original FAIL), P02 (local dense-interpolant defect on 5994 interior + 10 one-sided knot limits + 993 exterior points), P03 (separate DOP853 native endpoint-integration FD4 at `h_t = 1e-5`, 0 points dropped, pointwise agreement `<= 5e-10`), P04 (knot state continuity `0.0 <= 1e-14`, surface matching `<= 1e-11`), P05 (tolerance sweep monotonic and `550.8x >= 100x`, step sweep `<= 1e-9`).
  - **P07:** runner estimate flag true (ESTIMATE_WITH_STABILITY_ARGUMENT_NOT_EXACT_PROOF); not validation and not an exact bound; to be judged from the source and raw data.
  - **Failed criterion:** **P06** — `|dM|/M = 5.731e-10 > 1e-10` in the primary environment (`5.746e-10 > 1e-10` in both secondary environments), while `|dR|/R = 3.190e-11 <= 1e-9`, `|db1|/|b1| = 2.759e-10 <= 1e-8`, and the `±1e-12` knot sensitivity probe (`KNOT_SENSITIVITY_PROBE_PM_1E-12`) passed (`shift <= 6.21e-14 <= 1e-9`).
  - **Not evaluable criterion:** **P08** — because P06 failed, the P02–P06 aggregate is FAIL, so P08 targeted negative controls are reported as `NOT_EVALUABLE_BASE_P02_P06_FAILED` per specification rule.
  - **No threshold relaxation, no point dropping, and no method change were applied.**

## Credibility and Independence Caveat

This is a **same-author internal numerical check**, not an independent validation. The equation core (`inputs/tal_sgr_bvp_core.py`), background ODE, EOS table, and boundary construction are shared. The runner was frozen before the first base run (`results/runner_freeze_record_v1_0.json`, SHA-256 `345f009cb2bf01e6e25e79c0ed9ff27b3c4150ef31595c0e793d1375c6968e07`, `2027-01-01 19:49:31 CET (UTC+1) = 18:49:31 UTC`); freezing does not make the criteria or runner independent of previously known results (diagnosis v1.0.1, crust-width finding, aborted trial, and preserved unapproved scratch archive).

## Per-Environment Results (P09)

| Environment | Role | P02 int / knots / ext | P03 FD4 / agree | P05 mono / 100x / step | P06 dM/M (limit 1e-10) | P08 | Outcome / Exit |
|---|---|---|---|---|---|---|---|
| Primary: Python 3.13.5 / NumPy 2.5.4 / SciPy 1.18.1 | Recompute | 9.70e-11 / 1.44e-15 / 7.77e-14 | 1.04e-10 / 1.04e-10 | True / 550.8x / 1.28e-10 | **5.731e-10 (FAIL)** | Not evaluable | **FAIL / 3** |
| Secondary 1: Python 3.12.16 / NumPy 1.26.4 / SciPy 1.17.1 | Verify-stored & Recompute | 9.69e-11 / 1.42e-15 / 7.38e-14 | 1.13e-10 / 1.13e-10 | True / 550.8x / 1.28e-10 | **5.746e-10 (FAIL)** | Not evaluable | **FAIL / 3** (cmp PASS) |
| Secondary 2: Python 3.12.3 / NumPy 1.26.4 / SciPy 1.17.1 | Verify-stored & Recompute | 9.69e-11 / 1.42e-15 / 7.38e-14 | 1.13e-10 / 1.13e-10 | True / 550.8x / 1.28e-10 | **5.746e-10 (FAIL)** | Not evaluable | **FAIL / 3** (cmp PASS) |

## Reproducing from a Clean Extraction

```bash
# Stored-data + manifest verification (fast):
python3 -B scripts/run_g03_sc_candidate.py --mode verify-stored --stored-results results/g03_sc_results_primary_py3135.json

# Primary recomputation with manifest verification:
python3 -B scripts/run_g03_sc_candidate.py --mode recompute --env-label primary_repro --reference-results results/g03_sc_results_primary_py3135.json --workers 8
```

Exit codes: `0` = PASS, `1` = runtime/IO/manifest error, `2` = comparison mismatch, `3` = gate/control FAIL.

## P06 Failure Note and P07 Estimate Specification

- **Aggregate FAIL:** P02–P05 and the runner's P07 PASS do **not** override the P06 FAIL (`|dM|/M = 5.731e-10 > 1e-10` primary; `5.746e-10` secondary). P08 is **not evaluable**, not PASS.
- **P06 diagnostic clue only:** The background-refinement M difference (~5.205e-10 between `bg_rtol = 3e-12` and `3e-13` in `results/g03_sc_results_primary_py3135.json`) is a **diagnostic clue only**. It does **not** prove the origin of the P06 failure and justifies no threshold change.
- **P07 estimate (not validation):** Implemented in `scripts/run_g03_sc_candidate.py`, function `run_p07_global_error_estimate`. The runner's `P07: true` flag checks only finiteness of the reported estimate quantities; it is **not** a validation or an exact proof.
  - **Norms:** `L_inf` (elementwise max absolute norm) for `D_overall`, `surface_match_res`, and `max_basis_norm_int`; matrix `inf`-norm for `condinf_MM_normalized` and `inv_MM_normalized_inf_norm`; spectral 2-norm for `cond2_MM_normalized`, `cond2_MM_unnormalized`, and column norms `norms`.
  - **Definition:** `K_stab_estimate = domain_t_span * condinf_MM_normalized * max(1.0, max_basis_norm_int / min(norms))` (~3.081e5, with `domain_t_span = ln(2400*R) - ln(r0) = 17.151`, `condinf_MM_normalized = 12.530`, `max_basis_norm_int = 401.84`, `min(norms) = 0.2803`). From this: `estimated_global_state_error_from_defect = K_stab_estimate * D_overall` (~2.988e-5), and `estimated_b1_error_from_surface_matching = inv_MM_normalized_inf_norm * surface_match_res / norms[2]` (~8.865e-16).
  - **Stability reasoning:** Heuristic linear-BVP amplification estimate combining log-radius span, normalized surface-matching matrix conditioning, and interior fundamental-basis growth, accompanied by the 4-level background refinement table (`bg_rtol = 3e-10, 3e-11, 3e-12, 3e-13`) in the raw JSON.
