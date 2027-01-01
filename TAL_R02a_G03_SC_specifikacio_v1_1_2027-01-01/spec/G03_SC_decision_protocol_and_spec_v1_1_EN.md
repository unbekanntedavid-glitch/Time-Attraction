# TAL R02a — G03 Decision Protocol and G03-SC Specification (v1.1)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

- **Document type:** Technical Specification / Decision Protocol (not peer-reviewed)
- **Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **AI contribution statement:** The v1.1 corrections, the dated operative supplement, the read-only verifier adjustments and the bilingual formatting were prepared with AI assistance under authorial direction. All physical, methodological and gate-adoption decisions remain solely with the author.
- **Version / Date:** v1.1 — 2027-01-01
- **Scope:** Specification-only. No ODE, BVP, shooting, reference-star, EOS-grid or sigma_A^(3) computation is executed. This document is not an execution permission.

## Status

Original G03 remains **FAIL**: shooting_pointwise_ode_defect = 0.0006336400706937403 > 1e-8. G03-SC is a proposed, not accepted, replacement gate. No candidate computation is started. M1–M6 and the future runner are **not run, needs separate author approval**.

The fresh read-only verifier logs are **NOT** a G03-SC numerical validation.

## Relation to v1.0

This is a new, separate v1.1 copy. The v1.0 package is preserved unchanged. The v1.0 JSON, including the P01–P09 text, is copied unchanged as spec/g03_sc_spec_and_criteria_v1_0.json, SHA-256 7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488. The earlier 18:11:29 CET JSON hash 058c4187a76f0ad786be226f7ca829b1912a28c3dd641eeeb95f87808f528bde remains the historical freeze record. The P01–P09 text is not rewritten here. The methodological decisions below are new, announced at **18:58 CET = 17:58 UTC** on 2027-01-01. They are not presented as already fixed in v1.0, and this package does not claim that the conditions will be met.

## SC-R1 — Direct fixes

In inputs/tal_sgr_bvp_core.py the background state is [nu, n, h, phi, psi, ...]. The right-hand side returns [n, npp, ...], so **nu' = n and n' = npp**. The name npp denotes n', not n''.

Guaranteed statement: **n is in C¹ and nu is in C²**. Extra smoothness is not excluded.

The v1.0 wording that placed n'' among quantities in C⁰ \ C¹, and the v1.0 JSON classes nu ∈ C³\C⁴ and n ∈ C²\C³, identified npp as n''. That identification is shifted by one derivative order.

For the other components, guaranteed regularity is separated from sharpness. Because M and Y are continuous,

[Y'']_{t_k} = [M']_{t_k} Y(t_k).

A nonzero jump in a given component requires the corresponding component of [M']Y(t_k) to be actually nonzero. This is not inferred automatically from the EOS kink. A nonzero O(h) leading coefficient of a knot-straddling stencil is tied to that nonzero component jump and to the stencil position relative to the knot. The statement that the smooth O(h⁴) formula is not generally applicable across a knot remains.

The read-only verifier checks the EOS thermodynamic identities, SLy4 table continuity of p and eps, the sound-speed jump, and stored segment widths, together with hashes, JSON consistency and the manifest. It does not prove the background → M → component-jump chain, the nu/n class statement, or an FD4 remainder theorem. Section 3.2 as a whole is not described as symbolically verified.

## SC-M1 — File-list wrapping

On page 5 of both v1.0 PDFs, long filenames in the file list ran off the right edge. In the v1.1 PDFs the file lists are set as one breakable filename per line.

## Operative supplement — 18:58 CET = 17:58 UTC

These are new methodological decisions of 2027-01-01, **18:58 CET = 17:58 UTC**. They do not change the preserved P01–P09 text. They specify operative rules for a later, separately approved candidate computation. They are not a claim that the conditions will be met.

### 3.1 Point set

On each segment I_s = (a_s, b_s):

t_{s,j} = a_s + (j/1000) (b_s − a_s), j = 1, …, 999.

This gives **6 × 999 = 5994** interior points, covering all six segments. The points with j = 1 and j = 999 lie strictly inside the open segment.

Exterior: the existing 1001-point exterior grid, slice [4:-4], **993 points**.

The 10 one-sided limits at the 5 interior EOS knots are listed separately. They are not replaced by arbitrary t_k ± δ samples. Readout: for interior knot t_k, the left limit uses the dense interpolant and EOS branch of the segment ending at t_k, evaluated at t_k; the right limit uses the dense interpolant and EOS branch of the segment starting at t_k, evaluated at t_k.

Origin, surface and asymptotic boundary data stay in a separate channel.

This is a **new candidate evaluation grid**. The original G03 993+993 points and its FAIL are untouched. Dropping points afterwards is forbidden.

### 3.2 FD4

h_t = 1e-5. At each open-segment point choose, in order:

1. the central 5-point stencil if every node lies strictly in the segment;
2. otherwise the 5-point forward stencil if it fits;
3. otherwise the 5-point backward stencil if it fits;
4. otherwise a named stencil-coverage rejection, never a silent skip.

Standard fourth-order 5-point coefficients, with h = h_t:

- Central: (−Y(t+2h) + 8 Y(t+h) − 8 Y(t−h) + Y(t−2h)) / (12 h)
- Forward: (−25 Y(t) + 48 Y(t+h) − 36 Y(t+2h) + 16 Y(t+3h) − 3 Y(t+4h)) / (12 h)
- Backward: (25 Y(t) − 48 Y(t−h) + 36 Y(t−2h) − 16 Y(t−3h) + 3 Y(t−4h)) / (12 h)

The same rule applies to the exterior.

The 10 knot limits of the P02 data do not become segment FD4 points. P03 coverage is reported without mixing the two sets.

Agreement is measured pointwise on the same points:

max_{t,j} |R_FD4,j(t) − R_dense,j(t)| ≤ 5e-10.

Each defect separately keeps its ≤ 1e-8 bound. No relative normalisation, and no other component or unit.

### 3.3 FD4 Y-values

They come from separate endpoint-integration sampling, **not** from the boost interpolant under test. The ordered union of stencil nodes is known in advance; the states at the actual integration endpoints of a separate boost integration provide the samples. The dense boost solution under test may not be called for these samples. Initial data come from the fixed boundary and normalisation construction.

dense_output=False or t_eval alone does not prove that the samples are not interpolated. The later implementation must really integrate to each endpoint and read the native endpoint value.

This is sampling independent of the tested interpolant, **not** a fully independent physical/BVP validation: the equation core, background, EOS and boundary construction can be shared.

Separate path: DOP853 with the core mapping rtol = 0.02·tol and atol = 1e-5·tol at tol = 1e-12. Requested rtol = 2e-14, requested atol = 1e-17. SciPy validate_tol raises rtol below 100·eps. For float64, 100·eps = 2.220446049250313e-14. Because 2e-14 < 2.220446049250313e-14, the applied rtol is 2.220446049250313e-14 if that floor applies; atol stays 1e-17. This floor was read from the SciPy 1.18.1 and SciPy 1.17.1 source. No integration was run. The later implementation must log the rtol and atol actually applied.

### 3.4 P05

Background and EOS knots are shared and fixed during the sweeps. The background error is handled separately by P07.

D(τ, s) is the four-component absolute residual maximum over all P02 locations (smooth interior points, the 10 one-sided knot values, exterior points), with τ the core tol and s = max_step.

Tolerance sweep: s = 0.005 fixed; τ = 1e-8, 1e-9, 1e-10, 1e-11, 1e-12. D must be non-increasing and D(1e-11, 0.005) ≤ D(1e-8, 0.005)/100. Both endpoints and any zeros are reported raw. A 0/0 ratio is no evidence of a 100× reduction.

Step sweep: τ = 1e-12 fixed; s = 0.08, 0.04, 0.02, 0.01, 0.005, with s = 0.005 as reference. The largest absolute component of the pointwise difference of residual vectors must be ≤ 1e-9 at every sweep value.

Both sweeps use the same pre-fixed point set, and the actual rtol/atol values are logged.

This is not a promise that the conditions will be met. If they fail, P05 fails, with no relaxation afterwards.

### 3.5 P08

| Control | Expected guard | Future runner error category | What it can show |
|---|---|---|---|
| (a) EOS-knot integration partition omitted | PARTITION_STRUCTURE_GUARD | STRUCTURAL_PARTITION_REJECTION | absence of the prescribed procedure; not a guaranteed 1e-8 numerical failure |
| (b) FD4 step h_t = 1e-3 | STENCIL_COVERAGE_GUARD | STENCIL_COVERAGE_REJECTION | rejection of a stencil unsuitable for the narrow segment |
| (c) second interior knot shifted by +1e-3 in t | PARTITION_TRUE_KNOT_GUARD | PARTITION_KNOT_MISMATCH | recognition of the wrong knot, not a promised residual size |
| (d) +5e-8 added to the raw residual of the q_t equation at the first evaluation point of the first interior segment | P02_RESIDUAL_THRESHOLD_GUARD | P02_THRESHOLD_REJECTION | genuine numerical threshold rejection |

Control (c) compares the partition against the true knot from canonical EOS knot generation. The permitted ±1e-12 sensitivity probe is a separate named case, KNOT_SENSITIVITY_PROBE_PM_1E-12, not a general exception.

An arbitrary exception or ValueError is not a control success. These controls count as discrimination evidence only after a positive base run that meets P02–P06. The three structural/suitability controls plus one numerical control are not four independent numerical failure proofs.

## Known results at decision time

The decisions of **18:58 CET = 17:58 UTC** were formed with knowledge of:

- accepted G03 diagnosis v1.0.1: original G03 FAIL 0.0006336400706937403; smooth-region FD4 truncation at h_t = 1e-3 1.6776598152357103e-8; knot-split exact-dense defect 3.105776746892275e-11; one-sided FD4 at h_t = 1e-5 2.7695179483089305e-11; |dR| = 1.226183599101205e-10 km; |dM| = 4.720668300706166e-13 km; three-environment result 0 / 3 / 3;
- the aborted trial of 18:00–18:06 CET, which wrote no candidate results JSON;
- the crust-width finding: the outermost crust segment, width 0.001397 in t, cannot hold the 5-point one-sided FD4 stencil at h_t = 1e-3;
- the v1.0 audit items SC-R1, SC-R2 and SC-M1.

Recording these results does not make the decisions independent of them.

## Preserved historical documents

- spec/g03_sc_spec_and_criteria_v1_0.json — unchanged v1.0 criteria JSON, SHA-256 7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488
- spec/G03_SC_decision_protocol_and_spec_EN.md and spec/G03_SC_dontesi_jegyzokonyv_es_specifikacio_HU.md — unchanged v1.0 Markdown specifications
