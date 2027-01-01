# TAL R02a, DE7: O(v^6, s^2, eps2^2) Mixed-Term Bookkeeping (v1.0.1)

- **Sole author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **Date / Version:** 2027-01-01 · v1.0.1 (corrected copy of v1.0 of 2026-12-31; see `CHANGELOG_EN_HU.md`)
- **Document type:** Report / Technical note (not peer-reviewed)
- **License:** CC BY-NC 4.0 International — Commercial use only with the author's permission. (`LICENSE_CC_BY_NC_4_0.txt`, also printed on page 1 and in every footer of the EN and HU PDFs.)
- **AI contribution statement:** Prepared with AI assistance (Grok Bot). The AI is neither an author nor a reviewer. Role: same-author internal technical control, not external independent validation.

## Scope — What Was Done and What Was Not Done

**Done:**
- Exact rational multivariate jet bookkeeping through $O(v^6, s^2, \varepsilon_2^2)$ for Einstein--Hilbert (`EH`), all four Einstein--aether invariants (`I1`--`I4`), bare Gibbons--Hawking--York (`GHY`) boundary density $K\sqrt{|\gamma|}$, and intrinsic 3D boundary diagnostics (`K0_ref_kov_diag`, `GHY_ref_kov_diag`, `gauss_tf`, `R3_gamma`, `sqrt_gamma`).
- Bulk and boundary tracked in separate sub-dictionaries (separate bulk/boundary bookkeeping); GHY trace/divergence and density consistency: the GHY density identity $K\sqrt{|\gamma|} = \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$ verified algebraically to zero on the prescribed test surfaces $\xi_2=0$ and $\xi_2=1/4$. The full Gauss--Codazzi/EH decomposition and the claim that the full action has no double counting are NOT verified (erratum S22-01, `ERRATUM_S22-01_EN_HU.md`).
- Both KA-2 levels (level 1 at $s=0$ through $O(v^6, \varepsilon_2^2)$ and level 2 through $O(v^6, s^2, \varepsilon_2^2)$) and both prescribed surface options ($r_\Sigma(\theta)=r_0+\varepsilon_2\xi_2 P_2(\cos\theta)$ with $\xi_2=0$ and $\xi_2=1/4$) computed in parallel without choosing or ranking.
- Acceptance criteria fixed in `inputs/acceptance_criteria_v1_0.json` before the first computation, logged in `inputs/acceptance_criteria_prefix_log.txt`.
- Every $v^n\varepsilon_2^j s^i$ coefficient stored separately (`vN_eM_sK`). Quadratic $s^2$ and $\varepsilon_2^2$ entries are Taylor coefficients $c$ (second partial derivative $2c$; mixed $s^2\varepsilon_2^2$ fourth partial derivative $4c$).
- Exact $s=0$, $\varepsilon_2=0$, and $\varepsilon_2\le 1$ reductions verified (necessary boundary checks only; they do not verify $O(s^i\varepsilon_2^2)$ mixed terms).
- Separate float64 (NumPy) and high-precision `mpmath` (`wp=30, 40, 60`) complex-circle Fourier crosschecks with sample-count, contour-radius, and isolated precision sweeps, raw deviations preserved, finiteness enforced before every maximum, and 26/26 negative controls (10 stored-data mutations + 10 running numeric injections + 6 exit-code controls).

**Not done:**
- Does not solve stellar perturbation equations or perform real stellar matching (all profiles and surfaces are prescribed off-shell test fields).
- Does not choose any physical branch or authorial convention (D1--D8, KA-1/KA-2, D4 Ref-Mink vs Ref-kov, $\xi_2$).
- DE6 and DE7 remain partially carried out and not closed; $\sigma_A^{(3)}$ remains open; canonical Ref-$K_0$ remains open; inherited G03 remains FAIL (`6.336401e-04 > 1e-8`).
- SHA-256 proves file identity, not scientific correctness.

## Reproducing From a Clean Extraction

```bash
pip install -r requirements.txt
python3 scripts/run_all.py
```

Expected result: `1002/1002` original internal checks PASS, `20286/20286` added per-monomial mixed-term gates PASS, `26/26` negative controls detected, manifest verified, and **exit code 2** because inherited G03 remains FAIL (`shooting_pointwise_ode_defect = 6.336401e-04 > 1e-8`).

## File List
- `TAL_R02a_DE7_s2e22_v1_0_1_EN.pdf`, `TAL_R02a_DE7_s2e22_v1_0_1_HU.pdf`
- `CHANGELOG_EN_HU.md`, `ERRATUM_S22-01_EN_HU.md`
- `README_EN.md`, `README_HU.md`, `LICENSE_CC_BY_NC_4_0.txt`, `requirements.txt`, `SHA256SUMS_DE7_s2e22_v1_0_1`
- `inputs/acceptance_criteria_v1_0.json`, `inputs/acceptance_criteria_prefix_log.txt`, `inputs/m5d_reference_star_v1_1.json`, `inputs/de7_l2_bulk_v1_1_reference.json`, `inputs/de7_kombinalt_l2_eps2_v1_0_reference.json`
- `scripts/jets5.py`, `scripts/fields.py`, `scripts/level1_s0_e2.py`, `scripts/level2_s2e22.py`, `scripts/numeric_crosscheck.py`, `scripts/numeric_negative.py`, `scripts/mixed_coverage.py`, `scripts/compute.py`, `scripts/verify_results.py`, `scripts/run_all.py`, `scripts/check_ghy_density_identity.py`
- `results/de7_s2e22.json`
- `inputs/verifier_float_tolerances.json`
- `inputs/verifier_float_tolerances_log.txt`
- `env_runs/` (bilingual `README_env_runs.md`, and one subdirectory per tested environment: `run_all.log`, `recomputed_de7_s2e22.json`, `env.json`, `deviations_by_group.json`)

<!-- preregistration-note -->
The acceptance criteria file is the content-hash anchor: its SHA-256 identifies its content. Temporal pre-registration is an author statement, verifiable only via file mtimes; the log is not independent authentication of that chronology. The hash does not prove scientific correctness.

<!-- hardening-sections -->

## Local anchors, exact grid and wired checks

**Local anchors and radii.** Case 0: $r_0=3$, $\sin\theta_0=4/5$, $\cos\theta_0=3/5$, i.e. $\theta_0=\arccos(3/5)\approx 0.927295\,\mathrm{rad}$ ($53.1301^\circ$). Case 1: $r_0=4$, $\sin\theta_0=5/13$, $\cos\theta_0=-12/13$, i.e. $\theta_0=\arccos(-12/13)\approx 2.746802\,\mathrm{rad}$ ($157.3801^\circ$). Both are evaluated at $\rho=r_0$, where $\rho=r-\varepsilon_2\xi_2P_2(\cos\theta)$, hence at $r=r_0+\varepsilon_2\xi_2P_2(\cos\theta_0)$. The fields are stationary and axisymmetric. Exact and numerical evaluations use the same two angles; the coefficients are local jets, not functions verified for general $\theta$. $r_0=3$ is a prescribed test value, not the M5-d star radius $R=11.706$ km; $r_0=4$ is also a prescribed test value. The M5-d input supplies only the inherited G03 record. The separate flat-space and Schwarzschild controls use $r_0=3$ and the case-0 angle.

**Level-1 grid (10 configurations, 30 evaluations).** At $s=0$, $v\le6$, $\varepsilon_2\le2$: cases $\{0,1\}$ $\times$ $\xi_2=0$ $\times$ sectors $\{\mathrm{all},H_0,H_2,K_{RW}\}$ (8), plus cases $\{0,1\}$ $\times$ $\xi_2=1/4$ $\times$ sector all (2). Each is evaluated in the original, consistently transformed, and naive transformed descriptions. Level 1 has no individual-sector run at $\xi_2=1/4$.

**Level-2 grid (26 evaluations).** Orders $v\le6$, $s\le2$, $\varepsilon_2\le2$: cases $\{0,1\}$ $\times$ $\xi_2\in\{0,1/4\}$ $\times$ sector all $\times$ variations $\{\Delta_{\theta\theta},\varepsilon_r,\varepsilon_{r\theta},\mathrm{all}\}$ in the original description (16); consistently transformed description only for variation all and sector all, cases $\{0,1\}$ $\times$ $\xi_2\in\{0,1/4\}$ (4); original description, variation all, cases $\{0,1\}$ $\times$ $\xi_2=0$ $\times$ sectors $\{H_0,H_2,K_{RW}\}$ (6).

**Quantities.** $\mathcal{Q}$ denotes the 11 stored quantities: bulk `EH`, `I1`, `I2`, `I3`, `I4`; boundary `GHY`, `GHY_ref_kov_diag`, `K0_ref_kov_diag`, `gauss_tf`, `R3_gamma`, `sqrt_gamma`. Only nonzero rational coefficients are stored; omitted coefficients are zero.

**Wired exact checks.** Seven geometric checks (metric inverse, combined aether norm, surface-normal norm, normal-tangent orthogonality, symmetry of $K_{ab}$, equality of its trace with $\nabla_\mu n^\mu$, and $K\sqrt{|\gamma|}=\|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$, the multiplicative form; see erratum S22-01) run for all 20 level-1 original/transformed evaluations and all 26 level-2 evaluations. Level-1 naive evaluations have only the metric-inverse check. Original-transformed equality is checked for every member of $\mathcal{Q}$ in all 10 level-1 configurations and the 4 level-2 transformed configurations. The level-1 naive difference must be nonzero for at least one bulk quantity at $v^6\varepsilon_2^0$ and at $v^6\varepsilon_2^2$, only in the 4 sector-all configurations. All 11 quantities have the $s=0$ reduction check and the linear $s^1$ superposition check at $\varepsilon_2^{0,1,2}$, in the 4 level-2 case-surface combinations of sector all (the reduction uses variation all). The nonzero $s^2$ cross-coupling check considers the bulk quantities and `GHY` together.

**Wired comparisons with earlier packages.** Only at $\xi_2=0$: level-1 original results, both cases and all four sector choices, are compared with combined v1.0 for `EH`, `I1`--`I4`, `GHY`, `GHY_ref_kov_diag` (56 checks); level-2 original variation all, sector all, is compared with bulk v1.1 at $\varepsilon_2=0$ for `EH`, `I1`--`I4`, `GHY` (12 checks), and with combined v1.0 for $\varepsilon_2\le1$ for those quantities plus `GHY_ref_kov_diag` (14 checks). These reductions do not verify the new mixed terms. Flat space and Schwarzschild add 12 limiting checks each; their coefficients are not stored as separate records.

**Wired numerical checks.** Only `EH`, `I1`, `I2`, `I3`, `I4`, `GHY` and `GHY_ref_kov_diag` are numerically crosschecked. Level 1: both cases, both $\xi_2$, sector all, original/transformed/naive (84 checks). Level 2, variation all, sector all: A, B and C use both cases and both $\xi_2$ in the original description; A also uses the transformed description for case 0 and both $\xi_2$. D (30, 40, 60 digits): case 0 only, both $\xi_2$, original description. This gives 140 level-2 numerical checks. Stability: A-B and A-C for both cases and both $\xi_2$; A-40 digits, 30-40 digits and 40-60 digits for case 0 and both $\xi_2$ (98 checks).

**Stored without a dedicated gate.** `K0_ref_kov_diag`, `gauss_tf`, `R3_gamma` and `sqrt_gamma` have no numerical crosscheck and no comparison with earlier packages; the exact original-transformed, $s=0$ and $s^1$ superposition checks listed above do apply to them. No original-transformed check is wired for individual level-2 variations or for the six level-2 individual-sector records; those six records have only the seven geometric checks. Level-1 coefficients at $\xi_2=1/4$ and individual level-2 variations have no earlier-package comparison. The per-coefficient raw deviations (setting A, $\varepsilon_2^2$, $s\ge1$) have no dedicated flag among the 1002 checks. The verifier nevertheless recomputes and compares every stored field, including these, and checks numerical summaries and raw deviations against acceptance limits. The combination $K_{ae}=-c_1I_1-c_2I_2-c_3I_3+c_4I_4$ and Minkowski-subtracted values for deformed surfaces are neither computed nor stored.

**Count.** 1002 checks = 324 level 1 + 332 level 2 + 24 limiting + 224 numerical + 98 stability. The inherited G03 record is separate and remains FAIL.

**Surface stress.** This package computes and stores no surface stress tensor $8\pi S_{ab}$ and no two-sided jump. Its boundary quantities are one-sided local densities and diagnostics on a single prescribed surface, so no quantity required renaming.

## Verified software versions and reproducibility

**Tested environments.** Python 3.13.5 with NumPy 2.5.4; Python 3.12.16 with NumPy 1.26.4; Python 3.12.3 with NumPy 1.26.4; each with SymPy 1.14.0 and mpmath 1.3.0. The directly captured exit codes, check counts and maximum deviations of each environment are recorded in `env_runs/`. Only these three named environments are claimed. `scripts/run_all.py` prints the versions at start. Exact rational jets use the Python standard library; numerical crosschecks use NumPy and mpmath. These scripts do not import SymPy or SciPy. Python 3.12 was used for the second test because NumPy 1.26.4 has no prebuilt wheels for Python 3.13.

**Stored-result comparison.** Rational coefficients (strings), symbolic data, booleans, integers and other discrete data are compared exactly, including JSON types. One exception is the location of a numerical maximum, `mixed_term_coverage/summary/blocks/<block>/<gate>/max_scaled_at`. Rounding can move this location between environments. The verifier therefore reconstructs every mixed-term summary exactly from the per-monomial rows of both the stored and the recomputed result, and rejects either result if its summary, including the maximum location, differs from its own rows. Only after this check may the locations recorded by the two results differ; every row value and every summary count and pass/fail value is still compared. Float-valued results are compared with $|a-b|\le\max(\mathrm{abs\_tol},\mathrm{rel\_tol}\max(|a|,|b|))$, rejecting non-finite values, according to `inputs/verifier_float_tolerances.json`. This tolerance file was added after the original acceptance criteria as portability hardening; the original acceptance criteria remain unchanged. After measuring the deviations of full recomputations under both NumPy versions against the stored reference, the tolerances were fixed and logged at 2026-12-31T21:40:36+01:00 (Europe/Zurich), before the subsequent verifier run, in `inputs/verifier_float_tolerances_log.txt`. SHA-256 of the tolerance file: `4c9c6893791128a7c14c9b37c53ce136241032467fecf1f409a6a62e7c4090c4`. As with the acceptance criteria, this hash is a content anchor and the temporal order is verifiable only via file mtimes. Stored and recomputed numerical summaries must also satisfy the original acceptance limits. The inherited G03 record must additionally match its input record exactly.

**Cross-precision differences and restoration guard.** The 30-, 40- and 60-digit coefficients remain mpmath complex values until their differences are formed at 70 decimal digits; only the resulting maximum absolute and scaled summaries are converted to binary64. The difference is divided by the unrounded mpmath scale. After restoration, the negative-control routine checks both absolute and scaled bulk and boundary deviations against the level-1 and level-2 tolerances, and tests that this guard rejects finite excess values of either kind.
## Cross-environment deviations and verifier tolerances

**Measured deviations.** Both calibration recomputations were compared with the stored reference. The NumPy 1.26.4 environment differs from the reference in 1182 of the 1680 stored floats; the NumPy 2.5.4 recomputation reproduces all 1680 exactly. These calibration counts refer to the stored result before the per-monomial coverage table was added; the current stored result contains more floats, and every verifier run prints the current per-group counts and deviations. N is the number of floats in the group. Absolute deviation is $|a-b|$; relative deviation is $|a-b|/\max(|a|,|b|)$, or zero if both values are zero. The absolute and relative maxima are taken separately within each group. Values below are rounded to three decimals in scientific notation; unrounded values and the locations of the maxima are in `inputs/verifier_float_tolerances.json`. Every verifier run prints the same measurements.

| Group | N | 1.26.4 abs. | 1.26.4 rel. | 2.5.4 abs. | 2.5.4 rel. |
|---|---|---|---|---|---|
| `level1_float64` | 168 | 1.585e-12 | 4.692e-01 | 0 | 0 |
| `level2_A` | 84 | 4.276e-11 | 4.958e-01 | 0 | 0 |
| `level2_B` | 56 | 2.300e-11 | 6.218e-01 | 0 | 0 |
| `level2_C_EH` | 8 | 1.954e-10 | 3.447e-01 | 0 | 0 |
| `level2_C_aether` | 32 | 1.713e-11 | 4.125e-01 | 0 | 0 |
| `level2_C_boundary` | 16 | 1.027e-09 | 4.926e-01 | 0 | 0 |
| `level2_float64_raw` | 784 | 4.276e-11 | 9.666e-01 | 0 | 0 |
| `stability_A_B` | 56 | 3.728e-11 | 5.801e-01 | 0 | 0 |
| `stability_A_C_EH` | 8 | 1.776e-10 | 4.107e-01 | 0 | 0 |
| `stability_A_C_aether` | 32 | 1.640e-11 | 2.986e-01 | 0 | 0 |
| `stability_A_C_boundary` | 16 | 1.051e-09 | 4.481e-01 | 0 | 0 |
| `stability_A_mpmath40` | 28 | 4.276e-11 | 2.137e-01 | 0 | 0 |
| `mpmath_deviations` | 84 | 0 | 0 | 0 | 0 |
| `precision_wp30_wp40` | 28 | 0 | 0 | 0 | 0 |
| `precision_wp40_wp60` | 28 | 0 | 0 | 0 | 0 |
| `scales` | 224 | 0 | 0 | 0 | 0 |
| `settings` | 20 | 0 | 0 | 0 | 0 |
| `inherited_g03` | 8 | 0 | 0 | 0 | 0 |

**Groups.** The residual groups contain absolute and scaled numerical residuals; `level2_float64_raw` contains the individual raw residuals of setting A. `scales` contains normalization scales, `settings` the prescribed numerical settings, and `inherited_g03` the copied G03 input. Settings A, B and C are baseline, more samples and shifted radii.

| Group | Factor | Abs. tolerance | Rel. tolerance | Acceptance limit | Limit / tolerance |
|---|---|---|---|---|---|
| `level1_float64` | 100 | 1.585e-10 | 0 | 1.000e-07 | 630.84 |
| `level2_A` | 100 | 4.276e-09 | 0 | 1.000e-07 | 23.39 |
| `level2_B` | 100 | 2.300e-09 | 0 | 1.000e-08 | 4.35 |
| `level2_C_EH` | 100 | 1.954e-08 | 0 | 1.000e-07 | 5.12 |
| `level2_C_aether` | 100 | 1.713e-09 | 0 | 1.000e-07 | 58.38 |
| `level2_C_boundary` | 10 | 1.027e-08 | 0 | 1.000e-07 | 9.74 |
| `level2_float64_raw` | 100 | 4.276e-09 | 0 | 1.000e-07 | 23.39 |
| `stability_A_B` | 100 | 3.728e-09 | 0 | 1.000e-07 | 26.82 |
| `stability_A_C_EH` | 100 | 1.776e-08 | 0 | 1.000e-07 | 5.63 |
| `stability_A_C_aether` | 100 | 1.640e-09 | 0 | 1.000e-07 | 60.98 |
| `stability_A_C_boundary` | 10 | 1.051e-08 | 0 | 1.000e-07 | 9.51 |
| `stability_A_mpmath40` | 100 | 4.276e-09 | 0 | 1.000e-07 | 23.39 |
| `mpmath_deviations` | exact | 0 | 0 | 1.000e-13 | — |
| `precision_wp30_wp40` | exact | 0 | 0 | 1.000e-15 | — |
| `precision_wp40_wp60` | exact | 0 | 0 | 1.000e-20 | — |
| `scales` | exact | 0 | 0 | — | — |
| `settings` | exact | 0 | 0 | — | — |
| `inherited_g03` | exact | 0 | 0 | — | — |

**Justification.** For each group, the absolute tolerance is the chosen safety factor times the larger of the two measured maximum absolute deviations. The factor is 1000 if this keeps the tolerance at or below 1/100 of the group's strictest original acceptance limit; otherwise it is 100 if the result remains below that acceptance limit. A factor of 100 allows additional rounding on other platforms while remaining stricter than the acceptance criterion. No group allowed factor 1000 under this rule. Level 1 is the closest: its tolerance with factor 100 is $1.585\times10^{-10}$, and factor 1000 would give slightly more than $10^{-9}$.

**Exceptions and margins.** For the boundary quantities of setting C and of the A-C stability sweep, the smaller shifted radii amplify float64 rounding. There, 100 times the measured deviation ($1.027\times10^{-7}$ and $1.051\times10^{-7}$) would exceed the acceptance limit $10^{-7}$. These two groups therefore use factor 10, giving tolerances about 9.7 and 9.5 times below that limit. With factor 100, the tolerances for `level2_B`, `level2_C_EH` and `stability_A_C_EH` are 4.35, 5.12 and 5.63 times below their acceptance limits; all other nonexact tolerances are at least 23 times below. Thus not every group is an order of magnitude below its acceptance limit. All original acceptance limits remain independently enforced and are not relaxed.

**Relative tolerance and exact groups.** Every relative tolerance is zero. The varying float64 values are near-zero residuals, whose relative differences between environments reach 0.967 although their absolute differences are small; a relative tolerance derived from those values would be too loose. The six groups that reproduced exactly (mpmath, both isolated precision differences, scales, settings and inherited G03) require exact equality. The calibration covers only the two tested environments and is not independent validation. In the stored reference, only the recorded input hashes were updated after fixing this file.

## Per-monomial coverage of the mixed $s\varepsilon_2^2$ and $s^2\varepsilon_2^2$ terms

The original 1002 checks are unchanged. After them, `scripts/mixed_coverage.py` adds 20286 separate per-monomial gates, stored in `results/de7_s2e22.json` under `mixed_term_coverage` (`rows`: one row per record, quantity and monomial; `checks`: the added gates; `summary`: maxima per block and gate). Each monomial $v^n\varepsilon_2^2 s^1$ and $v^n\varepsilon_2^2 s^2$ with $n=0,\ldots,6$, including omitted exact zeros, is gated separately for each of the seven numerically crosschecked quantities (`EH`, `I1`--`I4`, `GHY`, `GHY_ref_kov_diag`). The exact $s=0$ and $\varepsilon_2=0$ reductions are necessary boundary checks and do not verify these mixed terms.

**Gates per level-2 row.** Exact equality of the original and consistently transformed descriptions (`exact_orig_eq_tilde`); float64 settings A, B and C against the exact rational coefficient; stability A vs B and A vs C. For case 0 also mpmath at 30, 40 and 60 digits against the exact coefficient, A vs mpmath 40 digits, and the isolated precision differences 30 vs 40 and 40 vs 60 digits. The mpmath and precision sweeps exist only for case 0, as in the original numerical design. Individual variations and individual sectors use separately extracted float64 and mpmath coefficients of the same settings. Level 1 is evaluated at $s=0$ and has no $s^1$ or $s^2$ monomial; its $\varepsilon_2^2$ coefficients are covered separately by `exact_orig_eq_tilde` and, for sector all, by float64 original and transformed extraction against the exact coefficient.

**Counts.** Level 2, $s\varepsilon_2^2$: 1078 rows, 9702 gates. Level 2, $s^2\varepsilon_2^2$: 1078 rows, 9702 gates. Level 1, $\varepsilon_2^2$ at $s=0$: 490 rows, 882 gates. Added gates: 20286/20286 passed. Original checks: 1002/1002 passed. Negative controls: 26/26 detected (10 stored-data mutations + 10 running numeric injections + 6 exit-code controls). The three counts are separate.

Maximum scaled per-monomial errors (passed/count and maximum scaled error per block):

| Gate | $s\varepsilon_2^2$ comp./sector | max scaled | $s\varepsilon_2^2$ combined | max scaled | $s^2\varepsilon_2^2$ comp./sector | max scaled | $s^2\varepsilon_2^2$ combined | max scaled | Limit |
|---|---|---|---|---|---|---|---|---|---|
| `exact_orig_eq_tilde` | 882/882 | 0 | 196/196 | 0 | 882/882 | 0 | 196/196 | 0 | exact |
| `float64_A` | 882/882 | 3.732e-11 | 196/196 | 5.974e-11 | 882/882 | 4.279e-10 | 196/196 | 3.526e-10 | 1.000e-7 |
| `float64_B` | 882/882 | 2.964e-11 | 196/196 | 2.683e-11 | 882/882 | 2.852e-10 | 196/196 | 1.660e-10 | 1.000e-8 |
| `float64_C` | 882/882 | 4.070e-10 | 196/196 | 3.559e-10 | 882/882 | 3.454e-9 | 196/196 | 2.184e-9 | 1.000e-7 |
| `stability_A_vs_B` | 882/882 | 5.489e-11 | 196/196 | 6.057e-11 | 882/882 | 4.687e-10 | 196/196 | 2.766e-10 | 1.000e-7 |
| `stability_A_vs_C` | 882/882 | 4.355e-10 | 196/196 | 3.368e-10 | 882/882 | 3.560e-9 | 196/196 | 2.534e-9 | 1.000e-7 |
| `mpmath_wp30` | 441/441 | 1.896e-18 | 98/98 | 1.994e-18 | 441/441 | 2.234e-16 | 98/98 | 9.958e-17 | 1.000e-12 |
| `mpmath_wp40` | 441/441 | 1.414e-19 | 98/98 | 1.414e-19 | 441/441 | 5.726e-20 | 98/98 | 5.726e-20 | 1.000e-13 |
| `mpmath_wp60` | 441/441 | 1.414e-19 | 98/98 | 1.414e-19 | 441/441 | 5.726e-20 | 98/98 | 5.726e-20 | 1.000e-13 |
| `stability_A_vs_mpmath40` | 441/441 | 3.732e-11 | 98/98 | 5.974e-11 | 441/441 | 4.279e-10 | 98/98 | 3.526e-10 | 1.000e-7 |
| `precision_wp30_vs_wp40` | 441/441 | 1.896e-18 | 98/98 | 1.994e-18 | 441/441 | 2.234e-16 | 98/98 | 9.958e-17 | 1.000e-15 |
| `precision_wp40_vs_wp60` | 441/441 | 6.042e-28 | 98/98 | 3.533e-28 | 441/441 | 1.861e-26 | 98/98 | 2.161e-26 | 1.000e-20 |

Scaled errors use the same quantity scale as the corresponding aggregate check, and only the pre-fixed acceptance limits are used. The largest scaled per-monomial error is 3.560e-9 (`stability_A_vs_C`, $s^2\varepsilon_2^2$, component/sector block), below its limit $10^{-7}$. The verifier compares the stored per-monomial floats with the recomputed ones using the existing group tolerances of `inputs/verifier_float_tolerances.json`; those tolerances were not changed. These gates are same-author internal controls, not external independent validation.

## Environment records in `env_runs/`

`env_runs/` contains, for each tested environment, the run log of `scripts/run_all.py` with the directly captured exit code, the recomputed result JSON written by the verifier through the optional environment variable `DE7_S2E22_RECOMPUTED_JSON` (which does not change the verification), and `env.json` with the Python, NumPy, SymPy and mpmath versions and the platform. These records were produced from a clean extraction of this package without `env_runs/`; `env_runs/` was added afterwards, and the manifest was regenerated to cover every file, including `env_runs/`. Absolute temporary paths in the logs, if any, are replaced by relative paths; this is stated in `env_runs/README_env_runs.md`.

In both NumPy 1.26.4 runs, three mixed-summary maximum locations (max_scaled_at) differ from the stored reference: level2_eps2^2_s^1_combined / stability_A_vs_C, level2_eps2^2_s^1_component_or_sector / stability_A_vs_B, and level2_eps2^2_s^2_component_or_sector / stability_A_vs_C. Each recorded location is the exact maximum location within its own result. An earlier set of environment runs stopped with exit code 1 in both NumPy 1.26.4 environments because the verifier required these location strings to be identical. The verifier was then changed to validate each location against its own rows, without changing any tolerance or computed result, and all three environments were run again.

## Corrections in v1.0.1 (audit findings S22-01 and S22-02)

**S22-01, form of the surface identity.** The pre-fixed criteria file `inputs/acceptance_criteria_v1_0.json`, entry `gauss_codazzi_bulk_boundary_no_double_counting`, writes the identity as $K\sqrt{|\gamma|} = \partial_\mu(\sqrt{-g}\,n^\mu)/\|\nabla F\|$ (divided form). The implementation (`scripts/fields.py`: `GHY_div_jet = div_flux * norm_F`) and the v1.0 documentation use $K\sqrt{|\gamma|} = \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$ (multiplicative form). The criteria text therefore has a form mismatch. The criteria file is the pre-fixed anchor and is not changed; the discrepancy is recorded in `ERRATUM_S22-01_EN_HU.md`. The multiplicative form is the implemented one and the correct one for the normalisations used here ($n^\mu = \nabla^\mu F/\|\nabla F\|$, $F = r - r_0 - \Delta(\theta)$): $\sqrt{|\gamma|} = \|\nabla F\|\,\sqrt{-g}$, and $\|\nabla F\| \ne 1$ on the test surfaces (constant term $3/4$ in case 0 and $4/5$ in case 1). `scripts/check_ghy_density_identity.py`, run by `scripts/run_all.py` after the verifier, checks this with an independent SymPy derivation for a generic metric (7/7) and with 74 exact jet evaluations (74/74); if it fails, `run_all.py` returns exit code 1.

**Scope.** The stored check `gauss_codazzi_defect` $= 0$ establishes this one identity on the prescribed test surfaces $\xi_2=0$ and $\xi_2=1/4$, through the stored orders. The verified claim is narrowed to: GHY trace/divergence and density consistency; separate bulk/boundary bookkeeping. The full Gauss--Codazzi/EH decomposition and the claim that the full action has no double counting are NOT verified. The convention text written by `scripts/compute.py` line 73 and the key `gauss_codazzi_defect` are over-broad historical names that mean only this GHY density identity. It does not check the divided form written in the criteria text. No new 4D computation was done for v1.0.1. The stored `results/de7_s2e22.json` is unchanged from v1.0, including its v1.0 convention text "zero double counting", which is to be read with this narrowed scope.

**S22-02, missing manifest.** In v1.0 the verifier ran the manifest check only if `SHA256SUMS_...` existed, so a missing manifest was skipped silently. Now a missing manifest is a structural error with exit code 1, which takes precedence over the inherited G03 exit code 2. The option `--build-without-manifest` is only for building the package before the manifest has been written; it skips the check only while the manifest is absent, and `scripts/run_all.py` does not use it. The new exit-code negative control `missing_manifest` renames the manifest out of a temporary copy and requires exit code 1.

**Environment rerun results.** Each value below was obtained by comparing the recomputed JSON with the stored `results/de7_s2e22.json`. Exit code 2 is the expected result: reproduction passed and the inherited G03 gate remains FAIL.

| Python / NumPy | Exit | Original | Per-monomial | Controls | Changed floats | Max abs. |
|---|---|---|---|---|---|---|
| 3.13.5 / 2.5.4 | 2 | 1002/1002 | 20286/20286 | 26/26 | 0/72344 | 0 |
| 3.12.16 / 1.26.4 | 2 | 1002/1002 | 20286/20286 | 26/26 | 25607/72344 | 1.051e-09 |
| 3.12.3 / 1.26.4 | 2 | 1002/1002 | 20286/20286 | 26/26 | 25607/72344 | 1.051e-09 |

Platform: Linux-6.12.115+-x86_64-with-glibc2.41. All three environments used SymPy 1.14.0 and mpmath 1.3.0. The runs are stored under `env_runs/py3135_np254/`, `env_runs/py31216_np1264/` and `env_runs/py3123_np1264/`.

Maximum absolute deviation per float group, recomputed versus stored. Relative maxima and the locations of the maxima are in each environment's `deviations_by_group.json`. A zero means that every value in that group is identical. Column labels give Python / NumPy versions.

| Group | N | 3.13.5 / 2.5.4 | 3.12.16 / 1.26.4 | 3.12.3 / 1.26.4 | Abs. tolerance |
|---|---|---|---|---|---|
| `level1_float64` | 956 | 0 | 1.585e-12 | 1.585e-12 | 1.585e-10 |
| `level2_A` | 4404 | 0 | 8.003e-11 | 8.003e-11 | 4.276e-09 |
| `level2_B` | 4376 | 0 | 3.923e-11 | 3.923e-11 | 2.300e-09 |
| `level2_C_EH` | 632 | 0 | 6.441e-10 | 6.441e-10 | 1.954e-08 |
| `level2_C_aether` | 2496 | 0 | 1.713e-11 | 1.713e-11 | 1.713e-09 |
| `level2_C_boundary` | 1248 | 0 | 1.027e-09 | 1.027e-09 | 1.027e-08 |
| `level2_float64_raw` | 784 | 0 | 4.276e-11 | 4.276e-11 | 4.276e-09 |
| `stability_A_B` | 4376 | 0 | 7.894e-11 | 7.894e-11 | 3.728e-09 |
| `stability_A_C_EH` | 632 | 0 | 6.871e-10 | 6.871e-10 | 1.776e-08 |
| `stability_A_C_aether` | 2496 | 0 | 1.640e-11 | 1.640e-11 | 1.640e-09 |
| `stability_A_C_boundary` | 1248 | 0 | 1.051e-09 | 1.051e-09 | 1.051e-08 |
| `stability_A_mpmath40` | 2192 | 0 | 8.003e-11 | 8.003e-11 | 4.276e-09 |
| `mpmath_deviations` | 6576 | 0 | 0 | 0 | 0 |
| `precision_wp30_wp40` | 2192 | 0 | 0 | 0 | 0 |
| `precision_wp40_wp60` | 2192 | 0 | 0 | 0 | 0 |
| `scales` | 17864 | 0 | 0 | 0 | 0 |
| `settings` | 17672 | 0 | 0 | 0 | 0 |
| `inherited_g03` | 8 | 0 | 0 | 0 | 0 |

Largest fraction of the permitted comparison tolerance used by any float: 3.13.5 / 2.5.4: 0.0000; 3.12.16 / 1.26.4: 0.1000; 3.12.3 / 1.26.4: 0.1000. The tolerances were not changed after these runs.

**Relation between the environment runs and this archive.** The records in `env_runs/` were produced from clean extractions of this package without `env_runs/`, before the documentation was filled with the environment results. Afterwards, `env_runs/` was added and these pre-existing files changed: `README_EN.md`, `README_HU.md`, `TAL_R02a_DE7_s2e22_v1_0_1_EN.pdf`, `TAL_R02a_DE7_s2e22_v1_0_1_HU.pdf`, plus the manifest `SHA256SUMS_DE7_s2e22_v1_0_1`. Only documentation and the manifest differ among the pre-existing files. Every file in `scripts/`, `inputs/` and `results/`, as well as `requirements.txt` and `LICENSE_CC_BY_NC_4_0.txt`, has the same SHA-256 as in the archive used for the environment runs. Absolute paths in the included run logs, where present, were replaced by relative paths; see `env_runs/README_env_runs.md`.

## Exit codes and warning handling

| Code | Meaning |
|---|---|
| 0 | Reproduction OK and G03 pass (not reached by this package). |
| 1 | Execution, structural, manifest, criteria-hash or tolerance-log, or negative-control failure, compute failure, or unexpected verifier error. |
| 2 | Reproduction OK, but inherited G03 FAIL. |
| 3 | Result comparison failure: a stored and a recomputed value differ beyond the comparison tolerance, a non-finite float, or a type, key or value mismatch. |

**Priority.** `scripts/run_all.py` and `scripts/verify_results.py` use these codes. Structural failures take precedence over comparison failures, and both take precedence over the G03 status. A comparison failure therefore returns 3 and a structural failure 1, and neither can be masked by exit code 2. A non-finite stored or recomputed float is a comparison failure (exit code 3). The exit code of `scripts/compute.py` must also agree with the recomputed G03 status; otherwise the verifier returns 1.

**Exit-code negative controls.** Six exit-code controls run the actual verifier command in temporary copies, reusing the recomputed result as the computation output and regenerating the temporary manifest, so that the test isolates the intended failure. The unmodified temporary copy must return 2. A stored float perturbed by three times its comparison tolerance, while remaining within the original acceptance limits, must return 3. Stored NaN, $+\infty$ and $-\infty$ must each return 3. A simulated compute failure with exit code 1 must also return 1. The `missing_manifest` control renames the manifest out of an otherwise unmodified temporary copy; the copy with its manifest must return 2, and the copy without the manifest must return 1 and report the missing manifest. Additional probes check every float group and both hypothetical G03 states. Together with the original 10 stored-data mutations and 10 running numeric injections, this gives 26 negative controls.

**Runtime warnings.** In the earlier run, the warnings at division, subtraction and Fourier normalization occurred only during the intentional overflow and infinity injections. These warnings are now recorded within each injection context, using `np.errstate`, and reported as attributed notes naming the injection. The normal computation records all warnings in its main process and returns 1 if any occur; the restored numerical paths are likewise required to run without warnings.

