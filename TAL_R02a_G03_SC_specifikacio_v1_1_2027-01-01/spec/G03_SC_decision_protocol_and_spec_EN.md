# TAL R02a — G03 Decision Protocol and G03-SC Specification (v1.0)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

- **Document type:** Technical Specification / Decision Protocol (not peer-reviewed)
- **Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **AI contribution note:** Analytic transcription, symbolic regularity verification script, and bilingual formatting prepared with AI assistance under authorial direction; all physical, methodological, and gate-adoption decisions remain solely with the author.
- **Date:** 2027-01-01
- **Execution scope:** **Specification-only.** No ODE, BVP, shooting, or stellar solver is executed in this package. Any G03-SC candidate computation requires separate explicit author approval.

## 1. Status and Known Results at Freeze Time

Original `G03` (`shooting_pointwise_ode_defect = 0.0006336400706937403 > 1e-8`) remains **FAIL** and unsettled.

### Explicit Disclosure of Results Already Known When These Criteria Were Frozen
1. **Accepted G03 diagnosis v1.0.1 (`inputs/g03_diagnozis_results.json`, SHA-256 `bc092e8d...`):**
   - Original G03 FAIL: `0.0006336400706937403 > 1e-8`
   - Smooth-region FD4 truncation at `h_t = 1e-3`: `1.6776598152357103e-8` (`~1.678e-8 > 1e-8`)
   - Knot-split exact-dense interpolant defect: `3.105776746892275e-11` (`~3.11e-11`)
   - Knot-split one-sided FD4 at `h_t = 1e-5` (interior): `2.7695179483089305e-11` (`~2.77e-11`)
   - Background differences vs. unsplit: `|dR| = 1.226183599101205e-10 km` (`~1.23e-10 km`), `|dM| = 4.720668300706166e-13 km` (`~4.72e-13 km`)
   - Three-environment result: `0 / 3 / 3` (primary Python 3.13.5 / NumPy 2.5.4 / SciPy 1.18.1 exit 0; two secondary NumPy 1.26.4 / SciPy 1.17.1 environments exit 3 on recomputation with `5.54e-11` reproduction difference and `2.57e-3` straddling difference, exit 0 on stored-data verification).
2. **Pre-scope-change aborted trial (2027-01-01, 18:00–18:06 CET):**
   - Prior to the 18:05 CET scope-change instruction, a draft candidate compute script was invoked 6 times: 4 immediate syntax/API errors, 1 run exiting after 64 s with `ValueError` because the outermost SLy4 crust segment width (`0.001397`) is smaller than `4 * 1e-3 = 0.004` for a 5-point one-sided FD4 stencil at `h_t = 1e-3`, and 1 run aborted upon the scope change. **No candidate results JSON was written.** All scratch files are preserved unchanged outside this package with their own SHA-256 list and timestamps.

**Known result from the aborted trial: outermost crust width.** A further result known before the 18:11:29 CET freeze came from the aborted trial: at 18:05 CET the trial stopped with ValueError (segment width 0.0013969106504787554 < 4*ht = 0.004). The outermost SLy4 crust segment, of width 0.001397 in t, cannot hold the 5-point one-sided FD4 stencil at h_t = 1e-3. This finding informed the specification: the regularity statement records this width constraint, P03 requires the h_t = 1e-5 cross-check to fit inside all 6 segments (width >= 4*h_t = 4e-5), and the specification forbids undocumented dropping of points or narrow segments. A 5-point one-sided FD4 check at h_t = 1e-3 covering all six segments proved impossible.

### Superseded earlier freeze (2027-01-01, 18:00:11 CET)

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

> **Epistemological caveat:** Hashing this specification and its acceptance criteria fixes their text and provides tamper-evidence from the freeze timestamp onward, but **does NOT make criteria formulated with prior knowledge of these results independent of them after the fact.** They are frozen prior to any newly approved G03-SC computation, not blind or data-independent pre-registration.

## 2. Three-Object Separation (Plan §2)

| Object | What it measures | What it does NOT establish |
|---|---|---|
| **1. Original G03** | Difference between fixed FD4 (`h_t = 1e-3`) and the ODE RHS on the original point set | Not a pure integrator-error measure when straddling an EOS knot; also includes `1.678e-8` smooth truncation |
| **2. Interpolant-/segment-defect** | Difference between the exact derivative of the numerical segment interpolant and the ODE RHS, with explicit one-sided limits | Does NOT by itself prove a global exact-solution error bound `||Y - Y_exact||` |
| **3. Physical BVP evidence** | ODE residual, origin/boundary/surface matching, knot continuity, normalisation, and global stability/sensitivity together | Cannot be replaced by a single small local residual number |

## 3. Decision Protocol Elements (Plan §3.1–§3.4)

### 3.1 Freeze of the Original G03 Gate
- **Reference SHA-256 hashes:**
  - `inputs/tal_sgr_bvp_core.py`: `e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207`
  - `inputs/m5d_reference_star_v1_1.json`: `25cfb5c25ebe4cfe190ae0d5ac984d7aa5501bf70dc40e30f175ca22fa170240`
  - `inputs/acceptance_criteria_g03_diagnozis_v1_0.json`: `c713bc9655399c7c291c3296b85fd1e02a0b31d80bd4515e4ef5a392e7de0f86`
  - `inputs/g03_diagnozis_results.json`: `bc092e8d575f9a3cea3e5f0bf4efce9e70656c289c218343c025bc7d2f882630`
  - Owner investigation plan (`TAL_R02a_G03_kovetkezo_vizsgalati_terv_HU.md`): `6be5d732bf29ed78285f08cb0b5c153b6e47c5e210f825eb2a73b68d876aaf4e`
- **Four state components:** `Y = [w_t, p_t, b, q_t]^T` with `p_t = r w_t'`, `q_t = r b'`.
- **Differentiation variable and units:** `t = ln(r / km)`; geometric units `G = c = 1` (length in km); `Y`, `dY/dt`, and residual `R(t)` are dimensionless.
- **Point set:** `ti = np.linspace(ln r0, ln R, 1001)` evaluated on `ti[4:-4]` (993 interior points) and `te = np.linspace(ln R, ln(2400 R), 1001)` evaluated on `te[4:-4]` (993 exterior points).
- **FD4 operator:** `(-Y(t+2h) + 8Y(t+h) - 8Y(t-h) + Y(t-2h)) / (12 h)`, weights `[-1/12, 8/12, 0, -8/12, 1/12]`, `h_t = 1e-3`.
- **Norm:** unnormalised absolute maximum (`L_inf`) across all 4 components and all interior+exterior points.
- **Preserved status:** `0.0006336400706937403 > 1e-8` (**FAIL**), kept permanently separate.

### 3.2 Regularity Statement (Analytic Derivation from Core EOS Formulas)
Derived directly from `PiecewisePolytropeEOS`, `static_coeff`, `stable_log_coeffs`, and `fun(t, Y)` in `inputs/tal_sgr_bvp_core.py` (verified symbolically in `scripts/verify_spec_package.py`, zero solver runs):
- **Inside each open SLy4 segment** `I_s = (t_{s-1}, t_s)` (`s = 1..6`) and the vacuum exterior: the EOS, background, boost coefficient matrix `M(t)`, and exact solution `Y(t)` are **`C^inf` (real-analytic)**. The standard 4th-order central error formula `D_FD4[Y](t; h_t) - Y'(t) = -(h_t^4 / 30) Y^(5)(xi)` holds **ONLY** when the entire 5-point stencil `[t - 2h_t, t + 2h_t]` lies strictly inside a single open segment `I_s`.
- **At each of the 5 interior SLy4 knots** `t_k` (where `h(r_k) = h_{b,i}` and `Gamma` jumps):
  - `dp/dh = eps + p` is continuous, so **`p(h) in C^1 \ C^2`** (`p''(h) = (eps+p)(1 + 1/c_s^2)` jumps because `c_s^2 = Gamma*p/(eps+p)` jumps).
  - `d(eps)/dh = (eps + p)/c_s^2` jumps, so **`eps(h) in C^0 \ C^1`**.
  - Propagating through `static_coeff`: `rho, n'', lambda', psi' in C^0 \ C^1`, while `P in C^1 \ C^2`.
  - Propagating into `fun(t, Y) = M(t) Y`: `M(t) in C^0 \ C^1`, hence **`p_t, q_t in C^1 \ C^2`** (finite jump in `p_t'', q_t''`) and **`w_t, b in C^2 \ C^3`** (finite jump in `w_t''', b'''`).
  - **One-sided derivatives of all orders** `Y^(m)(t_k^-)` and `Y^(m)(t_k^+)` exist and are finite at every knot.
- **Consequence for knot-straddling stencils:** The `O(h_t^4)` central error formula **DOES NOT APPLY** when `t_k in (t - 2h_t, t + 2h_t)`. Instead, the jump `[q_t'']_{t_k}` produces a leading **`O(h_t)`** stencil error. Smooth-segment 4th-order convergence MUST NOT be extended to knot-straddling stencils.
- **Crust-segment width constraint:** From diagnosis v1.0.1 knot radii, segment 6 width is `ln(R/r_5) = 0.001397 < 4 * 1e-3 = 0.004`, so a 5-point one-sided FD4 stencil at `h_t = 1e-3` cannot fit inside segment 6, whereas `h_t = 1e-5` (`4 h_t = 4e-5`) fits inside all 6 segments. This constraint became known from the ValueError of the aborted trial before the 18:11:29 CET freeze and informed P03.

### 3.3 Limits of Diagnostic Evidence (v1.0.1)
- **Stencil-effect evidence:** `6.34e-4` peak at knot 2 vs. `1.678e-8` smooth-only at `h_t = 1e-3`; ~4th-order scaling on smooth-only points (`h_t = 2e-3 -> 1e-3 -> 5e-4`).
- **Interpolant-defect evidence:** `3.11e-11` piecewise exact dense defect and `1.85e-11 / 3.61e-11` unsplit exact dense defect on `n_quad = 1000` (rising to `2.02e-9` at `n_quad = 16000`).
- **Claims NOT supported by diagnosis v1.0.1:**
  - The two nearby FD4 maxima are **NOT** an additive or percentage error decomposition.
  - There is **NO** global exact-solution error bound `||Y - Y_exact||`.
  - There is **NO** BVP stability/error-propagation proof yet.
  - The `0/3/3` secondary-environment discrepancy (`5.54e-11` reproduction diff, `2.57e-3` straddling diff in NumPy 1.26.4 / SciPy 1.17.1) is **NOT** yet isolated to a specific library.

### 3.4 Separate Specification Consequence
Original `G03` and any segment-consistent certification (`G03-SC`) are **distinct specifications**. Any change to the residual operator or point set requires explicit author approval and cannot erase or retroactively rewrite original `G03 = FAIL`.

## 4. Candidate `G03-SC` Specification and Pre-Registered Criteria (Plan §4)

All criteria (`P01`–`P09`) are frozen in `spec/g03_sc_spec_and_criteria_v1_0.json`:
- **P01:** Side-by-side reporting in the same `t = ln r` variable, 4 components, dimensionless `L_inf` norm, with original `G03 = FAIL` preserved. No silent change of norm or units.
- **P02:** Local interpolant defect `<= 1e-8` reported separately for smooth interior segments, explicit two-sided knot limits (`t_k^-, t_k^+`, 10 points), and exterior grid.
- **P03:** Independent segment-internal 5-point FD4 cross-check at `h_t = 1e-5` (`<= 1e-8`, agreement within `5e-10`), verifying zero undocumented point dropping (all 6 segments satisfy width `>= 4 h_t`).
- **P04:** Actual matching conditions reported separately: knot state continuity `<= 1e-14`, surface matching residual `<= 1e-11`, origin and asymptotic BCs.
- **P05:** Integration resolution and tolerance effect measured separately (`tol in [1e-8..1e-12]` with `>= 100x` reduction from `1e-8` to `1e-11`; `max_step in [0.08..0.005]` staying `<= 1e-9`).
- **P06:** Observable stability (`|dR|/R <= 1e-9`, `|dM|/M <= 1e-10`, `|db1|/|b1| <= 1e-8`) and knot perturbation insensitivity (`+/-1e-12` in `t`, shift `<= 1e-9`).
- **P07:** Any global-error claim requires an explicit stability / error-propagation argument (Richardson-type refinement + linear BVP conditioning), labelled as an estimate, not a proof.
- **P08:** Positive base run MUST genuinely pass `P02`–`P06` before targeted negative controls (no knot split, FD4 `h_t = 1e-3`, mislocated knot `+1e-3`, corrupted residual `+5e-8`) count as discrimination evidence.
- **P09:** Primary environment (Python 3.13.5 / NumPy 2.5.4 / SciPy 1.18.1) recomputation and secondary environments (NumPy 1.26.4 / SciPy 1.17.1) stored-data verification roles kept strictly separate.

## 5. Settlement Criteria (Plan §5) and Planned Minimal Computations

G03 can be called settled ONLY when: (1) the certified object is unambiguous, (2) regularity conditions and knot handling are explicit with no undocumented point dropping, (3) approved positive evidence and valid negative controls support the rule, and (4) every definition change is author-approved and traceable while preserving original `G03 = FAIL`.

### Planned Minimal Computation List — **NOT RUN (Requires Separate Author Approval)**
Scope: **EXISTING M5-d SLy4 `1.40 M_sun` benchmark ONLY** (no new calibrated reference star):
- **M1 [NOT RUN]:** Side-by-side original G03 and G03-SC on existing M5-d benchmark, separating smooth segments, 10 two-sided knot limits, exterior, knot continuity, and surface matching.
- **M2 [NOT RUN]:** Independent segment-internal 5-point FD4 cross-check at `h_t = 1e-5` across all 6 segments (zero points dropped).
- **M3 [NOT RUN]:** Separate `tol` (`1e-8..1e-12`), `max_step` (`0.08..0.005`), and knot-perturbation (`+/-1e-12`) sweeps.
- **M4 [NOT RUN]:** Global-error estimate with BVP conditioning/stability propagation argument (labelled as estimate, not proof).
- **M5 [NOT RUN]:** Targeted negative controls evaluated as discrimination evidence ONLY after M1–M3 positive base passes.
- **M6 [NOT RUN]:** Multi-environment run separating primary recomputation and secondary stored-data verification roles.
