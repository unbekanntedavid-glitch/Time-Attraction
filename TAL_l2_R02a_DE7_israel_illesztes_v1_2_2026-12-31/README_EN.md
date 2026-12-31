# TAL R02a, DE7: Perturbed Israel and Einstein-Aether Junction Bookkeeping (v1.2, 2026-12-31)

- **Sole author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **Document type:** Report / Technical note (not peer-reviewed)
- **License:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
- **AI contribution statement:** Prepared with AI assistance (Grok Bot). The AI is neither an author nor a reviewer. Status: awaiting the author's audit.

## Scope and Explicit Assumptions
- Computes perturbed Israel junction quantities ([gamma_ab], [K_ab], [K], implied 8*pi*S_ab = -([K_ab] - bar_gamma_ab*[K]) for continuous induced metric, GHY jump density) and canonical Einstein-aether normal-flux jumps ([u^mu], [J^{(1..4)}_{n,mu}] with generic c1..c4 kept symbolic) on the prescribed surface r_Sigma(theta) = R_ref + eps2*xi2*P2(cos(theta)) (prescribed, not derived) in parallel for KA-2 level-1 (O(v^6, eps2^2)) and combined KA-2 level-2 x eps2 (O(v^6, s^2, eps2^1)).
- Geometric jumps on prescribed off-shell test profiles are strictly separate from solved stellar matching (no stellar BVP is solved here). GR shell-free Israel conditions do not automatically replace full Einstein-aether junction conditions, which depend on the fixed action and surface stress / surface aether-source assumptions.
- Gauss compatibility and inherited G03 are mathematical/numerical questions, not free convention choices. No branch selection, ranking, or new D-number is made; DE6/DE7 remain partially carried out and not closed; sigma_A^(3) remains open; inherited G03 remains FAIL.

## Running From a Clean Extraction
- Run from any clean extraction directory:
    sha256sum -c SHA256SUMS_DE7_israel_v1_2
    python3 -B scripts/run_all.py
- scripts/run_all.py prints the Python, NumPy, SymPy and mpmath versions, then runs scripts/verify_results.py. It does not rewrite results/de7_israel_illesztes.json: the verifier checks the manifest of the stored package and recomputes the results in a temporary copy. (In v1.1, run_all.py first ran compute.py in the package directory, which rewrote the stored results file before verification.)
- Expected exit code on successful reproduction: 2 (700/700 subtask checks passed, 20/20 inherited negative controls detected, 9/9 v1.2 comparison negative controls detected, 1/1 v1.2 positive control accepted, inherited G03: FAIL).

## Version 1.2: portable comparison of floating-point results
- v1.2 is a separate corrected copy of v1.1 (published as Zenodo 25844705, ZIP SHA-256 873bce02...). v1.0 and v1.1 and their audits are unchanged historical copies.
- Problem in v1.1: the verifier required the recomputed results JSON to equal the stored JSON exactly. The float64 FFT error summaries depend on the NumPy version at the level of rounding, so under NumPy 1.26.4 the 700 checks passed but the verifier exited 1 ("Recomputed JSON differs from stored results"). The geometric and rational results were not affected.
- v1.2 change: only the comparison of floating-point numeric results is tolerance-based. Tolerance-compared leaves: float values under numeric_crosscheck/ whose key is max_abs_err, max_scaled_err, max_abs_diff or max_scaled_diff (28 leaves). Rule: abs(fresh - stored) <= 1e-9 + 1e-6 * abs(stored), and both values must be finite (NaN, +Inf, -Inf are rejected on either side). Everything else is compared exactly, with type checks: exact rational strings, labels, keys, booleans, integers, float settings such as contour radii, and the gate / inherited G03 values. Manifest hashes are checked exactly.
- Criteria fixed in advance: inputs/acceptance_criteria_v1_2_verifier.json (SHA-256 37ac9ef1571547f8c65dc33161ddf7601f2e3e589ab4f6e2a5c90022ae4a90cb). It was written and logged in inputs/acceptance_criteria_v1_2_verifier_prefix_log.txt before the verifier comparison was changed (first entry 2026-12-31T20:54:41+01:00, scope revision 2026-12-31T20:54:56+01:00); the verifier checks this hash on every run. The v1.0 acceptance criteria inputs/acceptance_criteria_v1_0.json (SHA-256 15283194...) and its log are unchanged.
- Justification: between the stored reference (NumPy 2.5.4) and the NumPy 1.26.4 recomputation, 18 float leaves differ, all float64 FFT error summaries, with maximum absolute deviation 5.119e-10 (contour_radius_A_vs_C). abs_tol = 1e-9 is about 1.95 times this maximum and 10 times smaller than the tightest float64 physics tolerance of the v1.0 criteria (1e-8). rel_tol = 1e-6 is for values above 1e-3; all compared summaries here are below 1e-7, so the absolute term dominates. The relative deviations printed per group can be large because the compared values themselves are near 1e-10 to 1e-8; the acceptance rule uses the combined tolerance.

## Tested environments
The same stored reference (results/de7_israel_illesztes.json) was reproduced from a clean extraction in these environments:

| Python | NumPy | SymPy | mpmath | run_all exit code | max abs deviation from stored |
|---|---|---|---|---|---|
| 3.13.5 | 2.5.4 | 1.14.0 | 1.3.0 | 2 | 0 |
| 3.12.16 | 2.5.4 | 1.14.0 | 1.3.0 | 2 | 0 |
| 3.12.16 | 1.26.4 | 1.14.0 | 1.3.0 | 2 | 5.119e-10 |

No compatibility statement is made for other versions. With Python 3.12.16 and NumPy 2.5.4 the deviations are zero, so the observed difference follows the NumPy version, not the Python version.

Maximum absolute deviation from the stored reference under Python 3.12.16, NumPy 1.26.4 (each group has a max_abs and a max_scaled value):

| Group | n | max abs deviation |
|---|---|---|
| level1_2d_fft/modes/orig | 2 | 9.696e-11 |
| level1_2d_fft/modes/tilde | 2 | 6.638e-11 |
| level1_2d_fft/modes/naive | 2 | 1.187e-10 |
| level1_2d_fft (overall) | 2 | 1.187e-10 |
| settings/A_baseline | 2 | 2.233e-10 |
| settings/B_higher_samples | 2 | 5.954e-11 |
| settings/C_shifted_radii | 2 | 2.886e-10 |
| settings/D_mp30, E_mp40, F_mp60 | 6 | 0 |
| isolated_sweeps/sample_count_A_vs_B | 2 | 4.653e-10 |
| isolated_sweeps/contour_radius_A_vs_C | 2 | 5.119e-10 |
| isolated_sweeps/working_precision_D30_vs_E40, E40_vs_F60 | 4 | 0 |

## Exit codes
| Code | Meaning |
|---|---|
| 0 | reproduction successful and inherited G03 PASS (not expected) |
| 1 | execution, structural, manifest, criteria-hash or negative-control failure |
| 2 | reproduction successful (exact and tolerance-based comparisons agree) and inherited G03 FAIL |
| 3 | result comparison failure: exact mismatch outside the floating-point numeric results, floating-point deviation beyond tolerance, or non-finite floating-point value |

The comparison runs before the negative controls and before the G03 decision, so a comparison failure exits 3 and is not replaced by the G03 code 2; a successful comparison with inherited G03 FAIL exits 2.

## Controls
- Inherited: 20 negative controls (10 stored-data mutations + 10 running numeric injections), unchanged in content. In v1.2 a stored-data mutation counts as detected if it changes the stored reference itself or fails validation; this keeps the control independent of cross-environment rounding.
- Added in v1.2, counted separately: 9 comparison negative controls (fresh or stored float result perturbed by twice the tolerance; fresh float result perturbed by 1e-6; NaN, +Inf, -Inf injected into fresh or stored float results; float result replaced by a string) and 1 positive control (perturbation of 0.1 times the tolerance is accepted).
- Scientific results, numeric values and the list of 700 subtask checks are unchanged from v1.1. In results/de7_israel_illesztes.json only the package and version strings changed (v1.1 to v1.2).

## Earlier versions
- v1.1 corrections IJ-01 to IJ-03 are kept unchanged; see CHANGELOG_VALTOZASLISTA_DE7_israel_v1_0_to_v1_1_EN_HU.md. The mapping from v1.1 to v1.2 is in CHANGELOG_VALTOZASLISTA_DE7_israel_v1_1_to_v1_2_EN_HU.md.
- Pre-fixing of the v1.0 criteria: the prefix log timestamp 2026-12-31T19:23:19+01:00 is 101 s earlier than the criteria fixed_at 2026-12-31T19:25:00+01:00; this metadata discrepancy is unexplained. Temporal pre-registration is an author statement.

## File list
- README_EN.md, README_HU.md: this description in English and Hungarian
- CHANGELOG_VALTOZASLISTA_DE7_israel_v1_0_to_v1_1_EN_HU.md: changes from v1.0 to v1.1 (unchanged)
- CHANGELOG_VALTOZASLISTA_DE7_israel_v1_1_to_v1_2_EN_HU.md: changes from v1.1 to v1.2
- SHA256SUMS_DE7_israel_v1_2: SHA-256 of every other file in this package
- TAL_R02a_DE7_Israel_Illesztes_v1_2_EN.pdf, TAL_R02a_DE7_Israel_Illesztes_v1_2_HU.pdf: technical note
- inputs/acceptance_criteria_v1_0.json: acceptance criteria (unchanged from v1.0)
- inputs/acceptance_criteria_prefix_log.txt: SHA-256 log of the v1.0 criteria file (unchanged)
- inputs/acceptance_criteria_v1_2_verifier.json: v1.2 comparison tolerances, scope and exit codes
- inputs/acceptance_criteria_v1_2_verifier_prefix_log.txt: SHA-256 log of the v1.2 comparison criteria
- inputs/m5d_reference_star_v1_1.json: reference star input (inherited G03)
- results/de7_israel_illesztes.json: computed results (stored reference)
- scripts/compute.py, scripts/verify_results.py, scripts/run_all.py: computation, verifier, end-to-end runner
- scripts/result_compare.py: v1.2 exact and tolerance-based comparison
- scripts/env_versions.py: prints Python, NumPy, SymPy and mpmath versions
- scripts/israel_level1.py, scripts/israel_level2.py, scripts/surface_fields.py, scripts/jets5.py, scripts/symbolic_israel.py: exact rational and symbolic computation
- scripts/numeric_crosscheck.py, scripts/numeric_negative.py: separate numerical route and running numeric negative controls
