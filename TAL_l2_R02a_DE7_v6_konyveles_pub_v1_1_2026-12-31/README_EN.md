# TAL R02a — DE7 $O(v^6)$ EH + Aether + GHY Bulk and Boundary Bookkeeping (v1.1, bilingual publication package)

- **Sole author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **Type:** Report / Technical note (not peer-reviewed; internal control, not independent external validation)
- **Version / Date:** v1.1 / 2026-12-31
- **Status:** corrected, awaiting targeted audit (Hungarian: javítva, célzott auditra vár)
- **DE7:** partially carried out, not closed
- **DE6:** partially carried out, not closed
- **G03:** remains FAIL
- **License (inside the ZIP, in the PDFs, READMEs and LICENSE file):** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
- **AI contribution statement:** The code, checks and documentation were prepared with AI assistance (Grok Bot) under the sole author's supervision and verification. The AI is neither a human author nor an independent peer reviewer.

## Goal and scope
Narrow v1.1 correction after the targeted audit of v1.0. The main statement is not a closure of DE7 as a whole. No branch selection, ranking, or new D-number.

| Group | Content | Scope |
|---|---|---|
| (1) Explicit GHY computation (A/B) | Radial and tangential GHY | A GHY result; B is only a GHY cross-check |
| (2) Spherical-background bulk EH + aether | Level-1 bulk on a spherical background | No $H_0$, $H_2$, $K_{\mathrm{RW}}$, $\epsilon_2$; one function: `compute_4d_bulk_eh_and_aether`; route C computes no bulk |
| (3) Conditional claims from covariance | Level-1 covariant $K_0$ and aether boundary | `(Ref-kov)` conditions follow accepted `M1 v2` §3.3; preservation of $n\cdot u$ is not bookkeeping of every counterterm |
| (4) Not yet computed | Level-2 bulk comparison; $K_0$ only for Ref-Mink; time boundary; perturbed Israel condition; $A_3$ matching | The general conclusion about both D4 options is withdrawn |

- **Artificial radial GHY sub-test:** not a resolvable-amplitude cross-check of the whole level-1 diffeomorphism, and it does not test the tangential remainder.
- The numerical zero of the small $\eta$ samples is a resolution limit.
- The tangential scale is a dimensionally unarranged sample value, not a reported star value.
- $-5\Sigma_2^4/128$ is the coefficient of the special root $\sqrt{1+\Sigma_2 v^2}$; the illustration is unit-amplitude, not an $O(v^8)$ error bound verified on the star.
- The quadratic numbers are Taylor coefficients ($c$; the second derivative is $2c$).
- The 29 values are stored internal check flags. The verifier does not rebuild the computation.

## Files
- `TAL_R02a_DE7_v6_Bookkeeping_v1_1_EN.pdf`
- `TAL_R02a_DE7_v6_Konyveles_v1_1_HU.pdf`
- `README_EN.md`, `README_HU.md`, `LICENSE_CC_BY_NC_4_0.txt`
- `scripts/run_all.py`, `scripts/run_de7_v6_bookkeeping.py`, `scripts/verify_results.py`
- `results/de7_v6_bookkeeping.json`
- `inputs/m5d_reference_star_v1_1.json`, `inputs/tal_sgr_bvp_core.py`
- `SHA256SUMS_DE7_v6_pub_v1_1`
- `VALTOZASLISTA_DE7_v1_0_to_v1_1_EN_HU.md`

The Zenodo/Academia metadata text is not inside the ZIP; it is a separate file beside the ZIP. The CC BY-NC 4.0 license is inside the ZIP.

## Reproduction
```bash
python3 scripts/run_all.py
# Expected exit code: 2 (unmodified G03 FAIL)
python3 scripts/verify_results.py --self-test-negative
# Expected exit code: 0; the previous 6 negative cases and the BK-04 cases all run
```

There is no separate $\eta$-table corruption control. The publication package has no `LEVEZETES_*.md`, so the note wording and license check does not run here. The negative self-test still executes every case.
