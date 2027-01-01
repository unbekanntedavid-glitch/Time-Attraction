# TAL R02a — Diagnostic Note on the Original G03 Defect (v1.0)

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

- **Document type:** Report / Technical note (not peer-reviewed)
- **Version / date:** v1.0 · 2027-01-01
- **Scope:** Read-only, decision-free diagnostic note on the original G03 defect.
- **AI contribution:** Grok Bot assisted with source inspection, stored-data arithmetic, packaging and bilingual drafting. Sole authorship, residual definition, thresholds and G03 closure remain exclusively with David Szabolcsi.

**Historical status, unchanged:** original G03 remains **FAIL**, `shooting_pointwise_ode_defect = 0.0006336400706937403 > 1e-8`. This note does not close G03, does not adopt G03-SC, and does not start the reference-star or σ_A^(3) computation.

## Known results at writing time

- The M5-d reference record stores the original FAIL above (`inputs/m5d_reference_star_v1_1.json`, `reference_calibrated.shooting_pointwise_ode_defect`).
- The earlier diagnosis package stores a reproduction with absolute difference 0.0 in the primary environment, and the interior profile `profile_n1000`.
- G03-SC v1.0 primary: candidate outcome FAIL because P06 failed (`dM_rel = 5.731006742200448e-10 > 1e-10`), while P02 and P03 already passed. Original G03 remained FAIL.
- G03-SC v1.1 / v1.1.1: candidate outcome PASS in three environments. Original G03 remained FAIL. The recorded conclusion is: P06 resolved; closure of the whole G03 is not yet established.
- The v1.1.1 documentation audit accepted the documentation corrections only. It did not close G03.
- This note uses stored files only. No solver, ODE, BVP or CAS run was performed.

## 1. Definition of the original residual

Source: `inputs/tal_sgr_bvp_core.py`.

- Threshold: line 62, `G03_THRESHOLDS["shooting_pointwise_ode_defect"] = 1.0e-8`.
- Computation: lines 1882–1900, inside `solve_boost_and_sigma2` for `method="shooting"`.
- Equation: the four-component first-order boost system in `t = ln(r)`, `Y = (w, p_t, b, q_t)`, with
  - `w' = p_t`
  - `p_t' = A (w+b) + D b + (1+B) p_t + C q_t + p_w w`
  - `b' = q_t`
  - `q_t' = E (w+b) + H w + J p_t + (1+K) q_t + p_b b`
  implemented by `fun` at lines 1791–1795. The primes are derivatives with respect to `t`.
- Derivative operator: fourth-order central finite difference on the DOP853 dense output, fixed step `ht_i = 1e-3`:
  `D_4[Y](t) = (-Y(t+2h) + 8 Y(t+h) - 8 Y(t-h) + Y(t-2h)) / (12 h)`, `h = 1e-3`.
- This is dense-output sampling, not a derivative taken only at native integrator steps.
- Norm: unnormalised absolute maximum over the four components and over the interior and exterior sample sets. It is absolute, not relative.
- Domain and samples: `ti = linspace(ln(r0), ln(R), n_quad+1)`, `te = linspace(ln(R), ln(rm), n_quad+1)`, evaluated on `ti[4:-4]` and `te[4:-4]`. For the stored M5-d shooting record, `n_quad = 1000`, `r0 = 0.001 km`, `rmax_over_R = 2400`, `tol = 1e-11`. Each trimmed set has 993 points.
- The recorded value is `max(def_i, def_e)`. Stored split: interior maximum `0.0006336400706937403`, exterior maximum `3.7135072794569624e-11`.

Dávid's statement that the original G03 uses central FD4 on the dense output, with step `h_t = 1e-3` in `t = ln r`, is confirmed by lines 1882–1900.

## 2. Smoothness and junction conditions

The EOS class `PiecewisePolytropeEOS` (from line 2853) constructs continuous `p` and `eps` at the density boundaries. The stored knot table shows a jump of `Gamma`, hence of `cs2 = Gamma p / (eps+p)`, at each of the five interior knots.

Background state variables are `(nu, n, h, phi, psi, mb)`. The background RHS (lines 1585–1590) uses `eos.values(h)` and `static_coeff`. `static_coeff` (lines 1536–1558) uses `rho`, `P`, `n`, `phi` and `psi`, and does not take `cs2` as an input. If `eps` and `p` are continuous and the state is continuous, the background RHS is continuous, so the first derivatives of the background state are continuous.

The boost coefficients in `stable_log_coeffs` (line 219) use background `n`, `npp`, `lp` and `eL-1`, together with `rho+P`. If those background quantities are continuous, the boost RHS is continuous, so `Y'` is continuous and `Y` is `C^1` across a knot.

Junction conditions that follow from this continuity: the background state and the boost state are continuous across each EOS knot. No separate jump source is written in `fun`. One-sided derivatives exist on each side. Continuity of the state is not continuity of every higher derivative.

The stored specification `spec/g03_sc_spec_and_criteria_v1_0.json`, `section3_2_regularity_statement`, records that `p_t` and `q_t` are `C^1` but not `C^2`, and that `Y''` jumps at the knots. This note did not repeat that derivation with a CAS. The standard fourth-order central remainder `-(h^4/30) Y^(5)` applies only when the whole stencil `[t-2h, t+2h]` lies in one open smooth segment. It does not apply to a stencil that crosses a knot at which `Y''` jumps.

At the surface, `h = 0` and the exterior is vacuum. Surface matching is a boundary condition, separate from an interior EOS knot.

## 3. Location and profile of the maximum

Stored identification, `inputs/g03_diagnozis_results.json`, `step1_identification`:

- peak index in `ti_mid`: 987
- `t = 2.3757971077010076`
- `r = 10.75958631788137 km`
- component: `q_t' - RHS_q`
- nearest knot index: 2
- knot-2 radius: `10.756843663351901 km`
- distance: `2.7426545294684246 m`

Dávid's statement that the previously identified maximum lies about 2.74 m from the second EOS knot is confirmed. The peak lies on the larger-radius side of knot 2, in interior segment 3.

The stored profile contains absolute values only. The signed residual is **not stored**. Recovering the sign, or the state values at the stencil points, would require evaluating the dense interpolant. The interpolant itself is not stored, so that evaluation would require a new solve. It was not done.

### Stencil at the maximum

The five stencil coordinates follow from the stored peak `t` and `h = 1e-3`, without evaluating the solution.

| Stencil point | t = ln(r) | r (km) | Side of knot 2 | Distance to knot 2 |
|---|---:|---:|---|---:|
| t − 2h | 2.373797107701008 | 10.7380886500793 | smaller radius | −18.755013273 m |
| t − h | 2.374797107701008 | 10.74883210956383 | smaller radius | −8.011553788 m |
| t | 2.375797107701008 | 10.75958631788137 | larger radius | +2.742654529 m |
| t + h | 2.376797107701007 | 10.77035128578612 | larger radius | +13.507622434 m |
| t + 2h | 2.377797107701007 | 10.78112702404306 | larger radius | +24.283360691 m |

Knot 2 is at `t = 2.3755421718639087`. The stencil crosses knot 2: two stencil points lie on the smaller-radius side, and the evaluation point and the two larger offsets lie on the larger-radius side.

At the same index, the stored dense-interpolant derivative defect is `8.659739592076221e-14`. That number is the defect of the numerical interpolant's own derivative, not an error bound for the unknown exact solution.

### Regional breakdown of the stored interior profile

The profile has 993 interior absolute values. It is concentrated, not spread evenly:

- median absolute value: `7.09480292739064e-14`
- 3 points exceed `1e-8`: index 986 (`1.6776598152357103e-08`), index 987 (`0.0006336400706937403`), index 992 (`1.7630270763291378e-06`)
- the peak is `0.9971429825003286` of the sum of the 993 profile values
- exactly one original sample has a closed stencil `[t-2e-3, t+2e-3]` containing an EOS knot: index 987
- the other 992 samples have a maximum `1.7630270763291378e-06`

| Region | Stored original-grid samples | Maximum stored absolute FD4 |
|---|---:|---:|
| Segment 1, origin to knot 1 | 962 | 1.9558854535972614e-11 |
| Segment 2, knot 1 to knot 2 | 25 | 1.6776598152357103e-08 |
| Segment 3, knot 2 to knot 3 | 5 | 0.0006336400706937403 |
| Segment 4, knot 3 to knot 4 | 1 | 1.7630270763291378e-06 |
| Segment 5, knot 4 to knot 5 | 0 | not sampled |
| Segment 6, knot 5 to surface | 0 | not sampled |

Knot sides on the original grid are sparse. Within `2e-3` of a knot, the only stored sample is index 987, on the larger-radius side of knot 2. Nearest stored samples:

| Knot | Smaller-radius neighbour | Larger-radius neighbour |
|---|---|---|
| 1 | idx 961, dt −5.370093e-3, FD4 1.955885e-11 | idx 962, dt +3.997770e-3, FD4 2.170758e-11 |
| 2 | idx 986, dt −9.112927e-3, FD4 1.677660e-08 | idx 987, dt +2.549358e-4, FD4 6.336401e-04 |
| 3 | idx 991, dt −5.350216e-3, FD4 2.424243e-09 | idx 992, dt +4.017647e-3, FD4 1.763027e-06 |
| 4 | idx 992, dt −2.558282e-3, FD4 1.763027e-06 | no later interior profile sample |
| 5 | no profile sample within the stored interior profile | no profile sample |

Surface: the surface node `ti[1000]` is not an original defect sample. The last stored interior profile point is index 992, `r = 11.275547280220238 km`, `430.52699725074103 m` inside the surface, with absolute FD4 `1.7630270763291378e-06`. The excluded nodes nearest the surface are `ti[997]`, `ti[998]` and `ti[999]`, all in segment 5. Segment 6 has width `0.0013969106495137495` in `t`, smaller than the grid spacing `0.009367863155078855`.

Exterior: only maxima are stored. Original FD4 exterior maximum `3.7135072794569624e-11`; dense-derivative exterior maximum `3.612171672884301e-11`. No exterior profile is stored.

The elevation at index 992 is stored, and its central stencil does not contain knot 3 or knot 4: the distances in `t` are `0.0040176466663970345` and `0.002558281571255261`, both larger than `0.002`. Its cause is still unclear.

## 4. Relation to G03-SC

G03-SC P02 uses the analytic derivative of the segment dense interpolant, separately on smooth interior segments, at 10 one-sided knot limits, and on the exterior. Primary v1.1 values: interior smooth `3.1535163369511565e-11`, knot limits `1.1934897514720433e-15`, exterior `5.953570969552402e-14`.

P03 uses segment-internal FD4 with `h_t = 1e-5`, sampled by separate native endpoint integration. Primary v1.1 maximum `2.0733864625199772e-10`.

P06 compares piecewise and unsplit `R`, `M` and `b1`. It is not the original pointwise ODE defect. Primary v1.1: `dR_rel = 9.16640444075446e-12`, `dM_rel = 5.260262160958389e-11`, `db1_rel = 4.715271473586023e-12`.

P01 in the same files reproduces the original value `0.0006336400706937403` and keeps the status FAIL.

### Hypotheses

1. **The peak is a stencil effect of central FD4 crossing knot 2.** Status: strong lead, supported by stored data, not a proven cause. Supporting stored facts: the stencil crosses knot 2; only that sample has a stencil containing a knot; the dense-derivative defect at the same index is `8.659739592076221e-14`; the stored kink prediction at the peak is `0.0006574823704120487`, relative difference `0.03762751255962183`; piecewise splitting leaves the straddling FD4 at `0.0006336403903524739`. These facts do not prove the cause.
2. **Smooth-region FD4 truncation at `h_t = 1e-3` already exceeds `1e-8`.** Status: supported by stored data. The stored smooth-only maximum at `h_t = 1e-3` is `1.6776598152357103e-08`, and the neighbouring smooth orders are about 4.
3. **G03-SC can pass while original G03 fails because the residual operator, stencil step and knot treatment differ.** Status: supported by stored data as a description of the definitions. It is not a decision that either definition is the required one.
4. **Piecewise integration alone removes the original defect.** Status: contradicted. Stored straddling FD4 after piecewise shooting remains `0.0006336402423361039`, and after piecewise background and shooting `0.0006336403903524739`.
5. **Changing the integrator tolerance or maximum step removes the original defect.** Status: contradicted by the stored sweeps. From `tol = 1e-8` to `1e-12`, the original FD4 stays between `0.0006336341512957373` and `0.0006336560690217707`. From `max_step = 0.08` to `0.005`, it stays near `0.000633640`.
6. **The background-tolerance change from G03-SC v1.0 to v1.1 explains the original FAIL.** Status: contradicted as an explanation of the original value. P01 remains the same FAIL in both versions. The background change is relevant to the stored P06 comparison, not to a change of the original metric.
7. **The index-992 value `1.7630270763291378e-06` is caused by a stencil crossing knot 3 or knot 4.** Status: contradicted for the closed central stencil of half-width `0.002`. The cause remains unclear.

## 5. Closure routes, not chosen

**(i) The original residual, same definition and domain, meets `1e-8`.** Under the stored definition, `h_t = 1e-3`, the original grid and the absolute norm are part of the recorded diagnostic. The stored tolerance and maximum-step sweeps do not bring that value down to `1e-8`. A stored change of the diagnostic step does change the number: at `h_t = 1.25e-4`, the stored `n_quad = 1000` value is `4.154316890492282e-10`. Whether a change of `h_t`, of the stencil, or of the sample set is still the same definition is an authorial question. On the stored evidence, reaching `1e-8` by tightening the stored integration settings, while keeping the original diagnostic fixed, is not supported.

**(ii) Show that the original diagnostic does not properly measure the required equation error.** This would need an equation-based regularity argument for the knot-crossing stencil, a separate versioned specification, and validation that includes junction checks and negative controls. A new name, or a looser threshold, would not be that demonstration.

Other possibilities suggested by the evidence, unranked: an in-segment one-sided or segment-wise residual together with a separate junction check; a dense-interpolant derivative used only as a comparison; a study of the unexplained index-992 elevation. None of these is selected here.

## 6. Pre-registrable plan for the next step

This plan is not executed in this note. It is for David Szabolcsi to approve or not.

a. First vary only the diagnostic on the same fixed numerical solution: the derivative step `h`, the sampling points, and justified in-segment one-sided stencils. Only afterwards change the background or the integration, so that the causes are not mixed.

b. The knot neighbourhood must not simply be excluded. If the straddling stencil is unsuitable, that must be justified from the equations, and the neighbourhood must then be covered by a one-sided or segment-wise residual plus a separate check of the junction conditions.

c. The improved diagnostic must detect deliberately broken solutions and a wrong junction. These are negative controls. Differentiating the dense interpolant is a comparison, not independent validation.

d. The decision rule is frozen in advance, with two open outcomes: (1) a genuine solution error, which gets fixed; (2) an equation-based demonstration that the original diagnostic did not properly measure the required error. Outcome (2) needs a separate versioned specification, not a new name or a looser threshold. This note does not choose between the outcomes.

e. The historical G03 FAIL stays. A new study gives a separate result.

f. P07 can afterwards be linked to the clarified residual, the junctions, and the error of the relevant observables. P07 remains a heuristic diagnostic, not a proven global error bound.

The next study should also store signed component residuals and stencil coordinates, and should report segments 5 and 6, both sides of each knot, the surface and the exterior separately. The signed residual at the present maximum remains not evaluated here.

## 7. Classification

| Item | Classification |
|---|---|
| Original metric, FD4 formula, `h_t = 1e-3`, absolute maximum, sample trim | follows from the recorded source definition |
| Continuity of `p` and `eps`, and the jump of `cs2` where `Gamma` jumps | follows from the EOS construction and stored knot data |
| Continuity of the background and boost states across knots | follows from the equations, for a continuous RHS |
| Non-applicability of the smooth fourth-order remainder on a knot-crossing stencil | follows from the stored regularity statement; not re-derived here by CAS |
| Peak 2.7426545294684246 m from knot 2, stencil crossing knot 2 | follows from stored coordinates and arithmetic |
| Signed residual and stencil state values at the maximum | still unclear / not evaluated |
| Cause of the index-992 elevation | still unclear |
| Whether knot proximity is the cause of the peak | still unclear; strong lead only |
| Residual definition, G03 criterion, thresholds, and which closure outcome applies | requires an author choice |
| Whether G03-SC replaces the original G03 diagnostic | requires an author choice |

## 8. Credibility limits

This is same-author internal analysis of stored files, not independent validation. No re-run was performed. The dense interpolant was not evaluated. The earlier diagnosis recomputation matched the original value in the primary environment and differed by `5.542600059471603e-11` in the two secondary environments. That difference is recorded, not re-investigated here.

The original FAIL remains historical: `0.0006336400706937403 > 1e-8`.
