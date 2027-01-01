# TAL R02a — G03-SC Candidate Computation (v1.1.1)

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
**Document Type:** Report / Technical note (not peer-reviewed)
**Version:** v1.1.1 (2027-01-01; documentation-only correction)
**License:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
**Related Version:** New version of the G03-SC v1.1 package (preserved unchanged; ZIP SHA-256 `594fb7e13cad9e655d404a6f3953742fc9521e569d48b780d61953b846707839`; its Zenodo DOI is not yet known). Earlier version: G03-SC v1.0.1 (Zenodo 25875487, DOI `10.5281/zenodo.25875487`).
**AI Contribution Statement:** Runner v1.1 implementation, multi-environment execution, diagnostic convergence ladder analysis, packaging, and bilingual drafting were assisted by Grok Bot under the author's explicit scope approval; sole authorship, physical choices, residual definition, and G03 closure decisions remain exclusively with David Szabolcsi.

---

v1.1.1 corrects documentation and the closure-proposal evaluation only (SC11-C01, SC11-C02; see `ERRATUM_v1_1_1_EN.md`). No new solver, BVP or multi-environment computation was performed. All numerical results are those of the v1.1 runs.

## 1. Scope and Pre-Registered Hypothesis Statement

> "The following test evaluates the background-inaccuracy hypothesis with unchanged acceptance thresholds. Depending on the outcome, we draw separate conclusions regarding the error source and the closability of G03. Neither a single PASS nor another FAIL decides the cause on its own. The next reference-star / σ_A^(3) computation starts only after verified satisfaction of the required G03 conditions."

- **Pre-registration freeze:** `spec/g03_sc_spec_and_criteria_v1_2.json` frozen at `2027-01-01T21:56:52+01:00` (Europe/Zurich, UTC+1); `scripts/run_g03_sc_candidate_v1_1.py` and `results/runner_freeze_record_v1_1.json` frozen at `2027-01-01T22:00:02+01:00` (Europe/Zurich, UTC+1), before any v1.1 run.
- **Primary decision parameter change:** `base_bg_rtol = 3e-13` (tightened from `3e-12` in v1.0/v1.0.1). All acceptance thresholds, comparison tolerances, and gate definitions P01–P08 are **unchanged** from spec v1.1 (including P06 `dM_rel <= 1e-10`, `dR_rel <= 1e-9`, `db1_rel <= 1e-8`). This was not an isolated change; see section 8.
- **Prior-knowledge disclosure:** Planned after inspecting the stored v1.0/v1.0.1 FAIL (`P06 dM_rel = 5.731e-10` primary, `5.746e-10` sec1/sec2) and the 21:47 CET P07 background-refinement observation (`5.205e-10` at `3e-12`, non-monotonic series).
- **Separation of claims:** Original G03 (`shooting_pointwise_ode_defect = 0.0006336400706937403 > 1e-8`, peaking 2.74 m from SLy4 EOS knot 2) remains **FAIL** and is never relabelled. A P06 pass or G03-SC candidate pass does **NOT** close original G03; closure and residual definition remain David Szabolcsi's authorial decisions.
- **Summary verdict:** **P06 resolved; closure of the whole G03 is not yet established.** The original G03 FAIL (0.0006336400706937403 > 1e-8) remains a historical result. The reference-star and σ_A^(3) computations remain blocked. This check and documentation correction do not reopen DE7 v1.3.2.

---

## 2. Per-Gate Outcomes Across Three Environments (base_bg_rtol = 3e-13)

| Gate | primary (`Python 3.13.5 / NumPy 2.5.4 / SciPy 1.18.1`) | sec1 (`Python 3.12.16 / NumPy 1.26.4 / SciPy 1.17.1`) | sec2 (`Python 3.12.3 / NumPy 1.26.4 / SciPy 1.17.1`) | Threshold / Rule |
|---|---|---|---|---|
| **P01** | PASS (orig G03 FAIL `6.3364007e-4` reproduced, diff `0.0`) | PASS (orig G03 FAIL repro `6.3363999e-4`) | PASS (orig G03 FAIL repro `6.3363999e-4`) | Original G03 remains FAIL (`> 1e-8`) |
| **P02** | PASS (`int=3.154e-11`, `knots=1.193e-15`, `ext=5.954e-14`) | PASS (`int=3.153e-11`, `knots=1.582e-15`, `ext=6.861e-14`) | PASS (`int=3.153e-11`, `knots=1.582e-15`, `ext=6.861e-14`) | `<= 1e-8` |
| **P03** | PASS (`fd4=2.073e-10`, `agree=2.073e-10`, `dropped=0`) | PASS (`fd4=1.555e-10`, `agree=1.555e-10`, `dropped=0`) | PASS (`fd4=1.555e-10`, `agree=1.555e-10`, `dropped=0`) | `fd4 <= 1e-8`, `agree <= 5e-10` |
| **P04** | PASS (`knot_cont=0.0`, `surf=1.110e-16`) | PASS (`knot_cont=0.0`, `surf=1.665e-16`) | PASS (`knot_cont=0.0`, `surf=1.665e-16`) | `<= 1e-14`, `<= 1e-11` |
| **P05** | PASS (`mono=True`, `100x=True`, `step_diff=2.995e-11`) | PASS (`mono=True`, `100x=True`, `step_diff=2.995e-11`) | PASS (`mono=True`, `100x=True`, `step_diff=2.995e-11`) | Monotonic, `>=100x`, `<=1e-9` |
| **P06** | **PASS** (`dR=9.166e-12`, `dM=5.260e-11`, `db1=4.715e-12`) | **PASS** (`dR=2.468e-12`, `dM=5.391e-11`, `db1=5.529e-12`) | **PASS** (`dR=2.468e-12`, `dM=5.391e-11`, `db1=5.529e-12`) | `dR<=1e-9`, `dM<=1e-10`, `db1<=1e-8` |
| **P07** | PASS* (`cond2=5.663`, `est_err=9.715e-6`; **heuristic only**) | PASS* (`cond2=5.663`, `est_err=9.713e-6`; **heuristic only**) | PASS* (`cond2=5.663`, `est_err=9.713e-6`; **heuristic only**) | Finiteness only; **NOT a proven bound** |
| **P08** | **PASS** (evaluated; 4/4 controls rejected expected guards) | **PASS** (evaluated; 4/4 controls rejected expected guards) | **PASS** (evaluated; 4/4 controls rejected expected guards) | Evaluable iff P02–P06 pass; 4/4 reject |
| **Exit** | **0** | **0** (comparison vs primary: PASS) | **0** (comparison vs primary: PASS) | `0`=candidate pass, `3`=gate fail |

---

## 3. Reference-Star Shifts and Full-Precision P06 Comparison (base_bg_rtol = 3e-13)

The M5-d unsplit reference as computed in primary (`R = 11.706074277470979 km`, `M = 2.0672673224134996 km`, `b1 = 2.554943475110334`) is **not** silently replaced.

- **primary_py3135:**
  - `R_km`: piecewise `11.706074277363676` vs unsplit `11.706074277470979`, signed `-1.0730261124081153e-10 km`, rel `9.16640444075446e-12`
  - `M_metric_km`: piecewise `2.067267322304756` vs unsplit `2.0672673224134996`, signed `-1.0874368072677498e-10 km`, rel `5.260262160958389e-11`
  - `b1`: piecewise `2.5549434750982867` vs unsplit `2.554943475110334`, signed `-1.2047252084812499e-11`, rel `4.715271473586023e-12`
- **sec1_py31216_np1264 & sec2_py3123_np1264:**
  - `R_km`: piecewise `11.706074277363683` vs unsplit `11.706074277334789`, signed `+2.8894220349684474e-11 km`, rel `2.4683100128306243e-12`
  - `M_metric_km`: piecewise `2.067267322304744` vs unsplit `2.0672673224161944`, signed `-1.1145040446081111e-10 km`, rel `5.391194610020216e-11`
  - `b1`: piecewise `2.5549434750921236` vs unsplit `2.554943475077998`, signed `+1.4125589586910792e-11`, rel `5.5287288054306416e-12`

---

## 4. Diagnostic Convergence Ladder (Primary; Library Floor 100·eps = 2.220446e-14)

| req `bg_rtol` | applied `rtol` | clamped | `P06 dR_rel` | `P06 dM_rel` | `P06 dM_signed` (km) | `P06 db1_rel` | P06 obs OK |
|---:|---:|:---:|---:|---:|---:|---:|:---:|
| `3.0e-10` | `3.000e-10` | No | `2.172e-11` | `8.545e-11` | `-1.766e-10` | `1.241e-11` | Yes |
| `3.0e-11` | `3.000e-11` | No | `8.854e-12` | `8.326e-11` | `-1.721e-10` | `1.070e-11` | Yes |
| `3.0e-12` | `3.000e-12` | No | `3.190e-11` | `5.731e-10` | `-1.185e-09` | `2.759e-10` | **No** |
| `1.0e-12` | `1.000e-12` | No | `9.052e-12` | `5.347e-11` | `-1.105e-10` | `1.066e-12` | Yes |
| `3.0e-13` | `3.000e-13` | No | `9.166e-12` | `5.260e-11` | `-1.087e-10` | `4.715e-12` | Yes |
| `1.0e-13` | `1.000e-13` | No | `9.166e-12` | `5.533e-11` | `-1.144e-10` | `5.924e-12` | Yes |
| `3.0e-14` | `3.000e-14` | No | `9.142e-12` | `5.513e-11` | `-1.140e-10` | `1.065e-12` | Yes |
| `1.0e-14` | `2.220e-14` | **Yes** | `9.161e-12` | `5.475e-11` | `-1.132e-10` | `4.085e-12` | Yes |

A smaller solver tolerance alone does not guarantee a smaller global error. Successive common-grid state differences (500 interior points, 6 state components) are non-monotonic across the 8-level sequence. In primary, the mass difference is larger at 3e-12, and the fine-level successive state differences range from 1.289e-12 to 8.884e-12. Across all three environments the fine-level maximum is <= 8.894e-12. The rtol floor itself is established in the configuration and the stored tolerance mapping. The fluctuation is consistent with floating-point/brentq floor effects, but this cause is not separately established; the ladder does not identify the cause of the fluctuation. All levels <= 1e-12 meet the P06 observable thresholds.

---

## 5. Evaluation Against the Author's Closure Proposal (received 2027-01-01 21:57 CET, after plan freeze; proposal, not a frozen criterion)

Corrected machine-readable record: `results/closure_proposal_evaluation_v1_1_1.json`. The original `results/closure_proposal_evaluation_v1_1.json` is retained byte-identically as a historical record; see `results/LABEL_historical_closure_proposal_evaluation_v1_1_EN_HU.md`. This evaluation remains based on a proposal received after the plan freeze, not a frozen criterion, and does not declare closure.

- **Part 1 — G03-SC candidate acceptance (all conditions required together: NOT ALL MET):**
  - **(a) Mandatory criteria with unchanged thresholds:** **MET** (all gates P01–P08 pass at `3e-13` in all 3 environments).
  - **(b) Stable under refinement:** **MET WITH CAVEAT**. All fine levels from 1e-12 down to 1e-14 (clamped at 2.220446049250313e-14) meet the P06 observable thresholds, with consistent state vectors and consistent R, M, b1. The maximum successive max_abs_state_diff between these fine levels is 8.884004643050503e-12 in primary and 8.893330516457354e-12 in sec1/sec2, hence <= 8.894e-12 in all three environments. The 8-level sequence is non-monotonic: the mass difference is larger at 3e-12, and the later levels fluctuate. The rtol floor itself is established in the configuration and the stored tolerance mapping. The fluctuation is consistent with floating-point/brentq floor effects, but this cause is not separately established; the ladder does not identify the cause of the fluctuation.
  - **(c) Refinement uncertainty relative to the threshold:** `OBSERVED_REFINEMENT_RANGE_BELOW_THRESHOLD_TOTAL_UNCERTAINTY_NOT_ESTABLISHED`. Across the last 4 ladder levels (3e-13, 1e-13, 3e-14, 1e-14[clamped]), the dM_rel range (max−min) is 2.729e-12 versus a margin of 4.467e-11 to 1e-10 (16.37×) in primary, and 2.724e-12 versus a margin of 4.336e-11 (15.92×) in sec1/sec2. For R, the margin/range ratio is 39814.19× in primary and 37349.48× in sec1/sec2; for b1 it is 2056.66× in primary and 869.44× in sec1/sec2. The observed range of the examined fine levels is substantially smaller than the margin to the threshold, and all examined fine levels pass. This is refinement-stability evidence; the position of the overall error uncertainty relative to the threshold is not established.
  - **(d) P08 evaluable and negative controls reject broken cases:** **MET** (all 4 controls `P08-a..d` executed and triggered exact expected `GuardRejection` in all 3 environments). Three controls are structural/applicability controls and one is a numerical residual-threshold control; these are not four independent numerical-failure proofs.
  - **(e) Global-error-estimate substantively supported:** **NOT MET** (P07 finiteness flag is heuristic only and NOT a proven global error bound; therefore at most "P06 resolved" can be accepted, NOT the whole candidate gate).
  - **(f) Reproducible from logs, configs, sources, results:** **MET WITH SHARED-CODE CAVEAT** (reproducible in 3 environments; shared code = same-author internal checking, NOT independent methodological validation).
- **Part 2 — Original G03 closure (historical FAIL `0.0006336400706937403 > 1e-8`):**
  - **(i) Original valid residual meets `1e-8`:** **NOT MET** (unchanged `6.3364e-4 > 1e-8`; historical FAIL never rewritten).
  - **(ii) Separate versioned spec derived from equations showing original diagnostic invalid:** **NOT EVALUATED / NOT PART OF THIS RUN**.
- **Summary:** **P06 resolved; closure of the whole G03 is not yet established.** Not permission to proceed to `sigma_A^(3)`.

---

## 6. Credibility Disclosures

1. **Same-author internal checking, NOT independent validation.**
2. **Shared code across environments:** all 3 environments run the identical `scripts/run_g03_sc_candidate_v1_1.py` sharing `tal_sgr_bvp_core.py`, background ODE, EOS, and boundary construction.
3. **P07 heuristic:** `pass=true` checks finiteness only; no proven global error bound exists.
4. **Prior knowledge:** v1.1 was planned with knowledge of the v1.0 FAIL and the 21:47 CET P07 non-monotonic background refinement observation.

---

## 7. Clean-Extraction Verification Commands

As in erratum E6 of v1.0.1, the historical manifest `SHA256SUMS_G03_SC_jeloltszamitas_v1_1` is retained byte-identically. The frozen v1.1 runner reads that historical manifest and requires the directory to match the v1.1 file set. In this v1.1.1 directory, its default manifest check therefore reports a manifest set mismatch and exits with code 1. Check this copy with `sha256sum -c SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1`. Then run `verify-stored --skip-manifest`, chained to the manifest check with && so that the stored-data check does not run if the v1.1.1 manifest check fails. In this procedure, `--skip-manifest` follows a successful v1.1.1 integrity check. The preserved original v1.0 runner reads `SHA256SUMS_G03_SC_jeloltszamitas_v1_0` and is not used to check this copy.

```bash
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_primary_py3135.json
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_sec1_py31216_np1264.json
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_sec2_py3123_np1264.json
```

---

## 8. Scope Clarifications (v1.1.1)

1. The v1.0 → v1.1 change was not solely one internal rtol. The external background integration rule also tightened: `ext_rtol=min(3e-13, self.rtol)`, `ext_atol=min(1e-15, self.rtol*1e-3)`, so the base external atol is 3e-16 instead of 1e-15. The P03/P05 workflows also received the new background tolerance. The result is therefore not provably attributable to one isolated numerical parameter.
2. The recorded freeze times precede the run starts. This is internal chronological consistency, not an independently certified timestamped pre-registration.
3. The unsplit reference numbers differ slightly per environment and must not be treated as one fixed primary set. Each environment is compared with its own unsplit reference. primary_py3135: R = 11.706074277470979 km, M = 2.0672673224134996 km, b1 = 2.554943475110334; sec1_py31216_np1264 and sec2_py3123_np1264: R = 11.706074277334789 km, M = 2.0672673224161944 km, b1 = 2.554943475077998.
4. The fine-level mass differences (piecewise minus unsplit) are all negative in sign. The small range does not exclude a common reference/method error.
5. Only summary maxima of the state differences are stored, not the raw state grids. The state differences themselves therefore cannot be reconstructed from raw grids in this package.
6. P08: three of the four controls (P08-a, P08-b, P08-c) are structural/applicability controls and one (P08-d) is a numerical residual-threshold control. They are not four independent numerical-failure proofs.
7. `verify-stored` checks only 8 targeted groups, and the cross-environment comparator compares 9 numbers and 8 gate flags. These do not re-verify the whole stored result or the raw states.

**P06 resolved; closure of the whole G03 is not yet established.** The original G03 FAIL (0.0006336400706937403 > 1e-8) remains a historical result. The reference-star and σ_A^(3) computations remain blocked. This check and documentation correction do not reopen DE7 v1.3.2.

The CC BY-NC 4.0 license is included inside this ZIP archive (in `LICENSE_CC_BY_NC_4_0.txt`, the READMEs, and every page of both PDFs). Only the copy-paste Zenodo/Academia metadata text file is kept outside the ZIP.
