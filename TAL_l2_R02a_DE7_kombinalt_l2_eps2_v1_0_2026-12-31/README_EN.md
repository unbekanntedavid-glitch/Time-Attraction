# TAL R02a DE7: Combined KA-2 Level-2 x eps2 Bulk and GHY Bookkeeping and Level-1 O(v^6, eps2^2) Extension (v1.0)

- Sole author: David Szabolcsi (ORCID: 0009-0005-6300-074X)
- Version / date: v1.0 / 2026-12-31
- Type: Report / Technical note (not peer-reviewed)
- Status: awaiting the author's audit
- License (inside the ZIP, in the PDFs, READMEs and LICENSE file): © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
- AI contribution: code, checks and documentation were prepared with AI assistance (Grok Bot). The AI is neither an author nor a reviewer.

## Content

This separate package extends TAL R02a DE7 linear ell=2 bulk v1.1 (10.5281/zenodo.25841114) in two parallel directions without selecting or ranking any physical branch:
1. KA-2 level-2 bulk (EH + four aether invariants) and GHY responses on an eps2 != 0 (ell=2, H0, H2, K_RW) background through O(v^6, s^2, eps2^1).
2. KA-2 level-1 bulk and GHY bookkeeping through second order in eps2, O(v^6, eps2^2), for both the consistent coordinate transformation and the naive O(v^3) truncation.

Every retained v^n eps2^m and v^n eps2^m s^k coefficient is individually stored in exact rational arithmetic. Quadratic entries (s^2, eps2^2) are Taylor coefficients c (second partial derivative = 2c). Aether unit normalization is solved directly on the combined metric including all mixed terms. Two mandatory reductions hold identically (s=0 reproduces v1.1 level-1; eps2=0 reproduces v1.1 spherical level-2) and are noted as necessary boundary checks that do not by themselves verify mixed terms. Original vs consistently transformed descriptions of the same combined (s, eps2) field configuration agree identically; a nonzero level-2 response relative to the background is not a covariance violation.

Both D4 conventions are reported separately without selection: bare GHY is D4-independent; under Ref-kov an illustrative 3D-covariant diagnostic K0_diag = sqrt(2*R3[gamma]) is computed (canonical Ref-K0 remains open); under Ref-Mink the spherical K0=2/r holds at eps2=0, s=0 while at eps2!=0 the nonzero Gauss obstruction tensor is recorded and no Minkowski-subtracted value is fabricated.

Acceptance thresholds were fixed in advance in `inputs/acceptance_criteria_v1_0.json` (2026-12-31T18:30:00+01:00). Four separate numerical extraction settings (float64 baseline A, higher sample count B, shifted radii C, and 40-digit mpmath DFT D) report absolute and scaled deviations with finiteness enforced before every maximum. All 526/526 subtask checks pass; 20/20 negative controls (10 stored-data + 10 running numerical NaN/Inf/overflow) are detected.

The profiles are prescribed off-shell test fields, not solutions of stellar field equations. These are internal controls, not external independent validation. DE6 and DE7 remain partially carried out and not closed; sigma_A^(3) remains open; inherited G03 remains FAIL. No branch is selected or ranked; there is no new D-number. Previously delivered v1.0 and v1.1 packages are unchanged.

## Files

- `TAL_R02a_DE7_Kombinalt_l2_eps2_v1_0_EN.pdf` and `TAL_R02a_DE7_Kombinalt_l2_eps2_v1_0_HU.pdf`: corresponding English and Hungarian technical notes.
- `README_EN.md`, `README_HU.md`, `LICENSE_CC_BY_NC_4_0.txt`, `requirements.txt`.
- `inputs/acceptance_criteria_v1_0.json`: pre-fixed acceptance thresholds and settings.
- `inputs/m5d_reference_star_v1_1.json`: inherited G03 reference data (unchanged).
- `inputs/de7_l2_bulk_v1_1_reference.json`: unchanged copy of v1.1 stored results for reduction checks.
- `scripts/run_all.py`: runs the verifier and all 20 negative controls.
- `scripts/compute.py`: regenerates `results/de7_kombinalt_l2_eps2.json`.
- `scripts/jets5.py`, `scripts/fields.py`, `scripts/symbolic_eps2.py`, `scripts/level1_eps2.py`, `scripts/level2_combined.py`, `scripts/numeric_crosscheck.py`, `scripts/numeric_negative.py`, `scripts/verify_results.py`.
- `results/de7_kombinalt_l2_eps2.json`: exact and numerical results.
- `SHA256SUMS_DE7_kombinalt_v1_0`: SHA-256 of every other file in this archive.

The CC BY-NC 4.0 license is inside the ZIP (in the PDFs, READMEs and LICENSE file). Only the separate Zenodo/Academia metadata text file is outside the ZIP.

## Reproduction

Tested with Python 3.13. Open a terminal in the extracted folder and run:

```bash
python3 -m pip install -r requirements.txt
python3 scripts/run_all.py
```

The verifier recomputes everything in a temporary directory and runs 20 negative controls without modifying the package. Runtime is approximately two to three minutes.

Exit codes:
- `0`: all subtask checks passed and inherited G03 passed.
- `2`: all subtask checks passed, while inherited G03 remains FAIL (expected).
- `1`: an error or a failed subtask check.

Inherited G03 remains FAIL: shooting pointwise ODE defect 6.336401e-4 > 1e-8, five SLy4 equation-of-state breakpoints. SHA-256 proves file identity, not scientific correctness.
