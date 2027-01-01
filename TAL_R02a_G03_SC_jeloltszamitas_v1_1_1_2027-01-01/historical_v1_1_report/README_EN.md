# TAL R02a — G03-SC Candidate Computation (v1.1)

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
**Document Type:** Report / Technical note (not peer-reviewed)
**Version:** v1.1 (2027-01-01)
**License:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
**Related Version:** New version of G03-SC v1.0.1 (Zenodo 25875487, DOI: `10.5281/zenodo.25875487`, preserved unchanged; ZIP SHA-256 `bc1a6ba37cae164dc6f71edcd07d673d9576d392ab4339b6889f47e73a4e7bd7`).
**AI Contribution Statement:** Runner v1.1 implementation, multi-environment execution, diagnostic convergence ladder analysis, packaging, and bilingual drafting were assisted by Grok Bot under the author's explicit scope approval; sole authorship, physical choices, residual definition, and G03 closure decisions remain exclusively with David Szabolcsi.

---

## 1. Scope and Pre-Registered Hypothesis Statement

> "The following test evaluates the background-inaccuracy hypothesis with unchanged acceptance thresholds. Depending on the outcome, we draw separate conclusions regarding the error source and the closability of G03. Neither a single PASS nor another FAIL decides the cause on its own. The next reference-star / σ_A^(3) computation starts only after verified satisfaction of the required G03 conditions."

- **Pre-registration freeze:** `spec/g03_sc_spec_and_criteria_v1_2.json` frozen at `2027-01-01T21:56:52+01:00` (Europe/Zurich, UTC+1); `scripts/run_g03_sc_candidate_v1_1.py` and `results/runner_freeze_record_v1_1.json` frozen at `2027-01-01T22:00:02+01:00` (Europe/Zurich, UTC+1), before any v1.1 run.
- **Primary decision parameter change:** `base_bg_rtol = 3e-13` (tightened from `3e-12` in v1.0/v1.0.1). All acceptance thresholds, comparison tolerances, and gate definitions P01–P08 are **unchanged** from spec v1.1 (including P06 `dM_rel <= 1e-10`, `dR_rel <= 1e-9`, `db1_rel <= 1e-8`).
- **Prior-knowledge disclosure:** Planned after inspecting the stored v1.0/v1.0.1 FAIL (`P06 dM_rel = 5.731e-10` primary, `5.746e-10` sec1/sec2) and the 21:47 CET P07 background-refinement observation (`5.205e-10` at `3e-12`, non-monotonic series).
- **Separation of claims:** Original G03 (`shooting_pointwise_ode_defect = 0.0006336400706937403 > 1e-8`, peaking 2.74 m from SLy4 EOS knot 2) remains **FAIL** and is never relabelled. A P06 pass or G03-SC candidate pass does **NOT** close original G03; closure and residual definition remain David Szabolcsi's authorial decisions.
- **Summary verdict:** **P06 resolved; closure of the whole G03 is not yet established.** This is **NOT** permission to proceed to reference-star / `sigma_A^(3)` computation.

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

The M5-d unsplit reference (`R = 11.706074277470979 km`, `M = 2.0672673224134996 km`, `b1 = 2.554943475110334`) is **not** silently replaced.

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

A smaller solver tolerance alone does not guarantee a smaller global error. Successive common-grid state differences (500 interior points, 6 state components) are non-monotonic across the full 8-level sequence due to the `3e-12` outlier (`1.920e-9`) and floating-point/brentq floor near `1e-13..1e-14` (`1.289e-12` to `8.884e-12`), while all levels `<= 1e-12` stabilize tightly below the `1e-10` P06 mass threshold.

---

## 5. Evaluation Against the Author's Closure Proposal (received 2027-01-01 21:57 CET, after plan freeze; proposal, not a frozen criterion)

Full machine-readable record: `results/closure_proposal_evaluation_v1_1.json`. This evaluation is **not** a retroactive plan change and does **not** declare closure.

- **Part 1 — G03-SC candidate acceptance (all conditions required together: NOT ALL MET):**
  - **(a) Mandatory criteria with unchanged thresholds:** **MET** (all gates P01–P08 pass at `3e-13` in all 3 environments).
  - **(b) Stable under refinement:** **MET WITH CAVEAT** (levels `1e-12..1e-14` are consistent; full 8-level sequence is non-monotonic due to `3e-12` spike and floor near `1e-13..1e-14`).
  - **(c) Refinement uncertainty does not straddle threshold:** **MET** (last 4 levels `dM_rel` spread `2.729e-12` vs `4.467e-11` margin to `1e-10` in primary [16.4x], and `2.728e-12` vs `4.336e-11` in sec1/sec2 [15.9x]; `dR_rel` and `db1_rel` margins exceed spreads by >2000x).
  - **(d) P08 evaluable and negative controls reject broken cases:** **MET** (all 4 controls `P08-a..d` executed and triggered exact expected `GuardRejection` in all 3 environments).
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

## 7. Clean-Extraction Reproduction Commands

```bash
sha256sum -c SHA256SUMS_G03_SC_jeloltszamitas_v1_1
python3 scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --stored-results results/g03_sc_v1_1_results_primary_py3135.json
python3 scripts/run_g03_sc_candidate_v1_1.py --mode recompute --env-label replay --workers 8 --output /tmp/g03_sc_v1_1_replay.json
```

The CC BY-NC 4.0 license is included inside this ZIP archive (in `LICENSE_CC_BY_NC_4_0.txt`, the READMEs, and every page of both PDFs). Only the copy-paste Zenodo/Academia metadata text file is kept outside the ZIP.
