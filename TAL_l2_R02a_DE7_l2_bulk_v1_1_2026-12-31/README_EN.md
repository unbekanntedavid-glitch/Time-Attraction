# TAL R02a DE7: Linear ell=2 Bulk Terms, Aether Normalization and Boundary Tests at Both KA-2 Levels (v1.1)

- Sole author: David Szabolcsi (ORCID: 0009-0005-6300-074X)
- Version / date: v1.1 / 2026-12-31
- Type: Report / Technical note (not peer-reviewed)
- Status: awaiting the author's audit
- License (inside the ZIP, in the PDFs and READMEs): © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
- AI contribution: code, checks and documentation were prepared with AI assistance (Grok Bot). The AI is neither an author nor a reviewer.

## Content

This technical note extends the DE7 v1.1 bookkeeping to the linear ell=2 metric perturbations in the bulk through O(v^6, eps2^1). For a generic stationary metric, the Einstein-Hilbert density separates into a spatial curvature term, a divergence and a shift-dependent term. The linear ell=2 coefficient of the shift-dependent term depends on 3*H0-H2; K_RW remains present in the shift-independent density. Its integrated v^6 eps2 contribution is 6*N^3*(3*H0-H2)*(A3')^2/(35*L).

The consistent KA-2 level-1 time transformation preserves the Einstein-Hilbert density, four aether invariants and the Gibbons-Hawking-York density at the tested points. The naive metric, which omits quadratic transformation terms, leaves nonzero remainders. In parallel, KA-2 level-2 independent test variations are evaluated through second order in the variation parameter, and a separate numerical calculation reproduces those coefficients.

The eighth-order coefficient of the aether normalization is derived for the actual radial and angular components, with a bound on the normalization remainder. A 60-digit boundary test retains every angular component and uses profiles with length dimension. All 236 internal checks passed.

Version 1.1 is a separate corrected copy of v1.0 (10.5281/zenodo.25699893), following sections 4.1 and 4.2 of the author's targeted audit of 2026-12-31. The level-2 numerical crosscheck now rejects non-finite grid, Fourier and individual-error values before taking maxima, with nine additional negative controls that inject values into the running numerical path. Section 3 now states the preservation of the entire r–θ two-form component. The numerical results are unchanged. σ_A^(3) remains open.

The profiles are prescribed test fields, not solutions of stellar field equations. This is an internal control, not external independent validation. DE6 and DE7 remain partially carried out and not closed. G03 remains FAIL. No branch is selected or ranked.

This is a separate package. The previously delivered DE7 v1.1 package is unchanged. Authorial decisions D1-D8, KA-1 and KA-2 remain with the author; there is no new D-number.

## Files

- `TAL_R02a_DE7_l2_Bulk_v1_1_EN.pdf` and `TAL_R02a_DE7_l2_Bulk_v1_1_HU.pdf`: corresponding English and Hungarian notes.
- `CHANGELOG_VALTOZASLISTA_DE7_l2_bulk_v1_0_to_v1_1_EN_HU.md`: changes from v1.0 to v1.1, in English and Hungarian.
- `README_EN.md`, `README_HU.md`, `LICENSE_CC_BY_NC_4_0.txt`, `requirements.txt`.
- `scripts/run_all.py`: runs the verification below.
- `scripts/compute.py`: regenerates `results/de7_l2_bulk.json`.
- `scripts/level2_numeric_negative.py`: nine negative controls injecting non-finite or overflowing values into the running level-2 numerical crosscheck.
- Other `scripts/*.py`: symbolic, exact-jet and numerical calculations and the verifier.
- `inputs/m5d_reference_star_v1_1.json`: stored reference mass, radius and inherited G03 values.
- `inputs/de7_v1_1_reference.py`: unchanged copy of the previous DE7 code, used for spherical regression.
- `inputs/tal_sgr_bvp_core.py`: solver imported by optional functions of that previous code; the present calculation does not run the stellar solver.
- `results/de7_l2_bulk.json`: exact and numerical results.
- `SHA256SUMS_DE7_l2_bulk_v1_1`: SHA-256 of every other file in this archive.

The CC BY-NC 4.0 license is inside the ZIP. The separate Zenodo/Academia metadata text file is supplied outside the ZIP.

## Reproduction

Tested with Python 3.13. Open a terminal in the extracted folder and run:

```bash
python3 -m pip install -r requirements.txt
python3 scripts/run_all.py
```

The verifier recomputes everything in a temporary directory and runs nine negative controls on stored data and nine negative controls on the running numerical crosscheck. It does not modify the package. Runtime is approximately one to two minutes and uses up to six worker processes.

Exit codes:
- `0`: all checks passed and G03 passed.
- `2`: all new checks passed, while the inherited G03 remains FAIL (expected).
- `1`: an error or a failed new check.

To regenerate the stored result after inspecting the package, run `python3 scripts/compute.py`; this overwrites `results/de7_l2_bulk.json`. If the result changes, the manifest must be regenerated.

G03 remains FAIL: inherited defect 6.336401e-4 > 1e-8, five SLy4 equation-of-state breakpoints. SHA-256 proves file identity, not scientific correctness.
