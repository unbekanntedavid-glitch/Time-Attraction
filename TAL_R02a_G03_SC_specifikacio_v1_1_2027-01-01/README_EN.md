# TAL R02a — G03 Decision Protocol and G03-SC Specification (v1.1)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

- **Version / Date:** v1.1 — 2027-01-01
- **Operative supplement timestamp:** 18:58 CET = 17:58 UTC
- **Scope:** Specification-only. No ODE, BVP, shooting, reference-star, EOS-grid or sigma_A^(3) computation is executed.

## v1.1 status

Original G03 remains **FAIL** (0.0006336400706937403 > 1e-8). G03-SC is a proposed, not accepted, replacement gate. No candidate computation is started. M1–M6 and the future runner are not run, needs separate author approval.

The fresh read-only verifier logs are **NOT** a G03-SC numerical validation.

This is a new, separate copy. The v1.0 package is preserved unchanged. The v1.0 JSON, including P01–P09, is copied unchanged (SHA-256 7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488). The new methodological decisions of 18:58 CET = 17:58 UTC are not presented as already fixed in v1.0, and this package does not claim that the conditions will be met.

## What v1.1 changes

- **SC-R1:** nu' = n and n' = npp. The name npp denotes n', not n''. Guaranteed: n is in C¹ and nu is in C²; extra smoothness is not excluded. For other components, a nonzero jump requires an actually nonzero component of [M']Y(t_k), and a nonzero O(h) leading coefficient of a straddling stencil is tied to that jump and to the stencil position. The verifier checks EOS identities, table continuity, the sound-speed jump and widths. It does not prove the background → M → jump chain, and section 3.2 as a whole is not described as symbolically verified.
- **SC-M1:** long filenames in the PDF file lists are wrapped, one breakable filename per line.
- **SC-R2, operative supplement, 18:58 CET = 17:58 UTC:** new candidate point set 6×999 = 5994 interior points, 993 exterior points, and 10 one-sided knot limits; FD4 at h_t = 1e-5 with central, then forward, then backward 5-point stencils, otherwise a named coverage rejection; FD4 Y-values from separate endpoint-integration sampling by DOP853, not from the boost interpolant under test; P05 tolerance and step sweeps with raw endpoints; P08 controls mapped to named guards and future runner error categories.

Details: spec/G03_SC_decision_protocol_and_spec_v1_1_EN.md and spec/g03_sc_spec_and_criteria_v1_1.json.

## Verification

From the package root:

    python3 scripts/verify_spec_package.py

The verifier is read-only. Its logs are not a G03-SC numerical validation. Original G03 remains FAIL. No candidate computation is started.

---

## Preserved v1.0 README text

# TAL R02a — G03 Decision Protocol and G03-SC Specification (v1.0)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

- **Document type:** Technical Specification / Decision Protocol (not peer-reviewed)
- **Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **AI contribution statement:** Analytic transcription, symbolic regularity verification script, and bilingual formatting prepared with AI assistance under authorial direction. All physical, methodological, and gate-adoption decisions remain solely with the author.
- **Version / Date:** v1.0 — 2027-01-01
- **Scope:** **Specification-only.** No ODE, BVP, shooting, or stellar solver is executed in this package. Any G03-SC candidate computation requires separate explicit author approval.

## Original G03 Status and Known Results at Freeze Time

- **Original `G03`:** `shooting_pointwise_ode_defect = 0.0006336400706937403 > 1e-8` (**FAIL**), preserved unchanged.
- **Results already known when these criteria were frozen:**
  1. Accepted G03 diagnosis v1.0.1 (`inputs/g03_diagnozis_results.json`, SHA-256 `bc092e8d...`): knot-split exact-dense defect `3.11e-11` (`3.105776746892275e-11`), one-sided FD4 at `h_t = 1e-5` `2.77e-11` (`2.7695179483089305e-11`), smooth-region FD4 truncation at `h_t = 1e-3` `1.678e-8` (`1.6776598152357103e-8`), `|dR| = 1.23e-10 km`, `|dM| = 4.72e-13 km`, and the `0 / 3 / 3` three-environment result (primary Python 3.13.5 / NumPy 2.5.4 / SciPy 1.18.1 exit 0; two secondary NumPy 1.26.4 / SciPy 1.17.1 environments exit 3 on recomputation and exit 0 on stored-data verification).
  2. Pre-scope-change aborted trial (2027-01-01, 18:00–18:06 CET): 6 failed/aborted invocations of a draft script before the 18:05 CET scope-change instruction; zero candidate results JSON files were written, and all scratch artifacts are preserved unchanged outside this package with their own SHA-256 list and timestamps.
- **Epistemological caveat:** Hashing the acceptance criteria fixes their text and provides tamper-evidence from the freeze timestamp onward, but **does NOT make criteria formed with prior knowledge of these results independent of them after the fact.**

**Known result from the aborted trial: outermost crust width.** A further result known before the 18:11:29 CET freeze came from the aborted trial: at 18:05 CET the trial stopped with ValueError (segment width 0.0013969106504787554 < 4*ht = 0.004). The outermost SLy4 crust segment, of width 0.001397 in t, cannot hold the 5-point one-sided FD4 stencil at h_t = 1e-3. This finding informed the specification: the regularity statement records this width constraint, P03 requires the h_t = 1e-5 cross-check to fit inside all 6 segments (width >= 4*h_t = 4e-5), and the specification forbids undocumented dropping of points or narrow segments. A 5-point one-sided FD4 check at h_t = 1e-3 covering all six segments proved impossible.

## Superseded earlier freeze (2027-01-01, 18:00:11 CET)

An earlier set of criteria and specifications was frozen on 2027-01-01 at 18:00:11 CET (UTC+1), i.e. 17:00:11 UTC, before the unapproved trial runs. It was superseded by the freeze at 18:11:29 CET (17:11:29 UTC) on 2027-01-01, after the author's scope change to a specification-only package. The earlier files are superseded and are preserved unchanged in a separate archive outside this package, with their own SHA-256 list and timestamps. This earlier freeze was omitted from the disclosure of the 18:11:29 records and is added before delivery. The 18:00:11 freeze already knew the accepted G03 diagnosis v1.0.1 results; the crash finding on the outermost crust segment became known after 18:00:11 and before 18:11:29.

- `inputs/acceptance_criteria_g03_szegmens_jelolt_v1_0.json`: SHA-256 `3692c1e2df3a5c15f3f6d3d66fdb5061d3c6f3d63da9e453995addc71fb7cc6e`
- `spec/G03_SC_specification_EN.md`: SHA-256 `e870a428317c60c64b440c3315f3bc81b61944a89c7f95758d10a38c990e1804`
- `spec/G03_SC_specifikacio_HU.md`: SHA-256 `3b839a8de97971ca4b6f09e9543e35f0bf554a1f8abb53c7d1ba23da988b29fd`

**Substantive differences between the superseded SC01–SC14 and the current P01–P09:**

- **Scope:** SC01–SC14 assumed that the candidate would be computed in the same package. The current P01–P09 belong to a specification-only package; every candidate computation requires separate author approval. The three objects, the regularity statement and the settlement criteria were added.
- **Original G03 reproduction:** Both keep original G03 = FAIL at 1e-8. SC01 required the unsplit reproduction to match the original within an absolute difference of 1e-9, relaxing the diagnostic 1e-15 limit for cross-environment reproduction. P01 requires only side-by-side reporting of original G03 as FAIL and sets no numerical reproduction limit; the diagnostic 0/3/3 result remains unchanged.
- **Defect, knots and matching:** The 1e-8 defect threshold is unchanged. SC02 combined the interior grid, knot limits and exterior into one overall maximum. P02 reports the smooth segments, the 10 two-sided knot limits and the exterior separately. P04 adds separate matching criteria absent from the earlier set: knot state continuity <= 1e-14 and surface matching residual <= 1e-11, plus separate origin and asymptotic boundary reporting.
- **Evaluation grid:** The earlier specification defined a candidate grid of n_quad = 1000 points (992 interior and 992 exterior points) plus 10 knot limits. The current document freezes the original core grid as n_quad + 1 = 1001 points (993 interior and 993 exterior points) and states that any change of the point set needs author approval; it does not fix a separate numerical candidate grid.
- **FD4 cross-check and negative controls:** SC03 and P03 use the same h_t = 1e-5 segment-internal FD4, with defect <= 1e-8 and agreement within 5e-10. SC03 explicitly required pointwise and overall agreement; P03 omits that distinction and adds the requirement that all 6 segments fit the stencil and no point is dropped. SC09–SC12 listed exact negative-control conditions: 6 segments and knot mismatch <= 1e-10 (SC09); FD4 at h_t = 1e-3 failing in all three modes, including one-sided FD4 within segments (SC10); knot 2 shifted by +1e-3 (SC11); residual corruption of 5e-8 (SC12). P08 keeps the four control types but not every detailed subcondition. Following the crust-width finding, a one-sided h_t = 1e-3 FD4 control cannot cover all six segments. New in P08: negative controls count as discrimination evidence only after the positive base run passes P02–P06.
- **Refinement and stability:** SC04–SC05 and P05 use the same tolerances [1e-8, 1e-9, 1e-10, 1e-11, 1e-12], the same 100x reduction from 1e-8 to 1e-11, and the same max_step values with a 1e-9 limit. SC04 additionally required G03-SC <= 1e-8 for every tol <= 1e-9 and uniqueness of the five values; P05 does not repeat these explicitly. SC06–SC07 and P06 keep the same R, M, b1 and knot-perturbation limits.
- **Global error:** SC08 prescribed background tolerances [3e-9, 3e-10, 3e-11, 3e-12, 3e-13] and estimated relative errors < 1e-9 for R and M. P07 instead requires a stability or error-propagation argument (Richardson-type refinement plus linear BVP conditioning) and carries over neither that background-tolerance list nor those numerical estimate limits.
- **Environments and verification:** The earlier set defined cross-environment comparison tolerances (defect relative 0.25 and absolute 1e-10; observable relative 1e-9 and absolute 1e-12; original reproduction absolute 1e-9) and directed recomputation in all environments. The current P09 separates primary recomputation from secondary stored-data verification and sets no numerical cross-environment comparison tolerances. SC13 (at least 16 in-memory verifier controls) and SC14 (manifest integrity as a candidate criterion) are not restated among P01–P09; the read-only specification verifier still checks the manifest. Exit code 2 remains reserved for comparison mismatch.

Disclosure revision before delivery (2027-01-01T18:20:37+01:00): this disclosure and the explicit crust-width entry were added to the JSON frozen at 18:11:29 CET. The P01–P09 acceptance criteria themselves were not changed.

- JSON at 18:11:29 CET, before this disclosure revision: SHA-256 `058c4187a76f0ad786be226f7ca829b1912a28c3dd641eeeb95f87808f528bde`
- Revised JSON (`spec/g03_sc_spec_and_criteria_v1_0.json`): SHA-256 `7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488`

## Quick Verification (Read-Only, Zero ODE/BVP Solves)

```bash
python3 scripts/verify_spec_package.py
```

Checks reference input SHA-256 hashes, JSON consistency, symbolic and algebraic EOS regularity derivation (via `sympy` and `PiecewisePolytropeEOS`, zero solver runs), and the package SHA-256 manifest (`18/18` checks).

## Package Contents

- `TAL_R02a_G03_SC_specifikacio_v1_0_EN.pdf` / `_HU.pdf` — Bilingual decision protocol and specification reports (CC BY-NC 4.0 license on page 1 and every page footer).
- `spec/g03_sc_spec_and_criteria_v1_0.json` — Machine-readable specification and pre-registered acceptance criteria (`SHA-256: 7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488`).
- `spec/G03_SC_decision_protocol_and_spec_EN.md` / `spec/G03_SC_dontesi_jegyzokonyv_es_specifikacio_HU.md` — Bilingual Markdown specifications.
- `scripts/verify_spec_package.py` — Read-only hash, consistency, symbolic/algebraic regularity, and manifest verifier (no ODE/BVP solve).
- `inputs/tal_sgr_bvp_core.py`, `inputs/m5d_reference_star_v1_1.json`, `inputs/acceptance_criteria_g03_diagnozis_v1_0.json`, `inputs/g03_diagnozis_results.json` — Unmodified frozen reference inputs.
- `README_EN.md`, `README_HU.md`, `CHANGELOG_EN_HU.md`, `LICENSE_CC_BY_NC_4_0.txt`, `requirements.txt`, `SHA256SUMS_G03_SC_specifikacio_v1_0`.

*(Note: the CC BY-NC 4.0 license is inside the ZIP in `LICENSE_CC_BY_NC_4_0.txt`, the PDFs, and the READMEs; only the copy-paste Zenodo/Academia metadata text file sits outside the ZIP.)*
