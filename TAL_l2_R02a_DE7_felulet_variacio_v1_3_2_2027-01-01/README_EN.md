© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

# TAL R02a — DE7 Surface Variation and Junction Conditions to $O(v^6, s^2, \varepsilon_2^2)$ (v1.3.2)

- **Sole author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **Date:** 2027-01-01
- **Version:** v1.3.2 (new separate documentation-only corrected copy of v1.3.1; v1.3.1 stays unchanged, Zenodo `10.5281/zenodo.25875846` (Zenodo version v62), ZIP SHA-256 `5078a47e57417caa8dfb21a834886a0a045fa407c6db9dbd0b0877fad62daad7`; v1.3.1 is a separate corrected copy of v1.3 with narrow claim-strength and documentation corrections for the owner's v1.3 audit findings DE7-C01, DE7-C02 and DE7-C03; no new computation; v1.3 stays unchanged, ZIP SHA-256 `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8`; v1.2 stays unchanged, Zenodo `10.5281/zenodo.25874320`, ZIP SHA-256 `66b570cf16b26c383135b576f59da012e971353de17877b6b686287d3a15c132`; v1.1 stays unchanged, ZIP SHA-256 `2f27d55f5668ec61823442bf6622e1b55d18f3253f83dcb153aa52c0fceefa0e`; v1.0 stays unchanged, Zenodo `10.5281/zenodo.25871771`, ZIP SHA-256 `478f26db776c82a8c7eabe03018c7744bb1b83e1c227fe45acfb0c19f965bd71`)
- **Type:** Report / Technical note (not peer-reviewed)
- **License:** CC BY-NC 4.0 International (included inside this archive in `LICENSE_CC_BY_NC_4_0.txt`, on page 1 and every page footer of both PDFs, and at the top of both READMEs; only the standalone copy-paste metadata text file stays outside the ZIP)
- **AI-contribution statement:** David Szabolcsi is the sole author of the Time Attraction Law (TAL) framework, all physical branch decisions, and all authorial specifications. An AI assistant (Grok Bot) assisted with symbolic algebra verification scripts (SymPy and exact rational 5-jet arithmetic), LaTeX typesetting, and package integrity checks under the author's direction and strict no-branch-selection rules.

## Scope & Credibility Statement

- Analytical and symbolic (SymPy + exact rational 5-jet) derivation of the 4D surface variation and junction conditions for the locked TAL action (Einstein–Hilbert + GHY + Einstein–aether + scalar + algebraic disformal Brown fluid) across $\Sigma: r = R + \varepsilon_2 \xi_2 P_2(\cos\theta)$ through $O(v^6, s^2, \varepsilon_2^2)$.
- **No** stellar computation, EOS grid, GW fit, physical branch selection, ranking, recommendation, or invented $D$-number is introduced.
- **Credibility gap (explicitly flagged):** All 160/160 internal checks (8 decision-inventory, 35 covariant/boundary, 83 ansatz, 26 closure-accounting & CAS rank, 8 mathematical/structural negative controls) plus 5/5 CLI negative controls are **same-author internal controls**, not external independent validation.
- **Inherited `G03` gate:** Remains **FAIL** (`0.0006336400706937403 > 1e-8`, untouched; tracked in a separate parallel numerical effort). Consequently, in the historical original v1.3 package only, `scripts/run_all.py` exits with code **2** when all checks, tolerance-aware JSON comparison, manifest, prefix-criteria hash, and negative controls pass.

## v1.3.2 documentation correction — run command and exit codes scoped to the original v1.3 package

v1.3.2 is a new, separate documentation-only corrected copy of v1.3.1 (published on Zenodo as `10.5281/zenodo.25875846`, Zenodo version v62). The owner accepted DE7-C01, DE7-C02 and DE7-C03 for v1.3.1; those corrections are retained here. Only the run documentation is corrected: `scripts/verify_results.py` line 23 retains `MANIFEST_NAME = "SHA256SUMS_DE7_felulet_variacio_v1_3"`, a historical manifest that is not in this archive. No code change, no copying back of the old manifest, no bypass and no re-run. All scientific scripts, inputs and stored results are byte-identical to v1.3 and v1.3.1 by SHA-256. Details: `ERRATUM_v1_3_2_EN_HU.md`.

## v1.3.1 claim-strength and documentation correction (DE7-C01, DE7-C02, DE7-C03)

v1.3.1 is a new, separate corrected copy of v1.3, prepared on the owner's instruction of 2027-01-01 as a **narrow claim-strength and documentation correction only**. **No new computation** was run: no CAS, solver, ODE/BVP or derivation, and `scripts/run_all.py` was not re-run for v1.3.1. All scientific scripts, inputs and stored results are byte-identical to v1.3 by SHA-256. Version strings inside the unchanged code (for example `"version": "1.3"`) were deliberately left as in v1.3. Details: `ERRATUM_v1_3_1_EN_HU.md`; statements also in `results/claim_scope_v1_3_1.json` (statements only, no computed result).

- **DE7-C01 — $l=2$.** The new v1.3 $l=2$ rank part (`l2_conditional_nonclosure`, `scripts/closure_rank_analysis.py`, lines 315–350) is relabelled as a **generic linear illustrative model**. It is not a physically derived GR sub-limit or GR limiting case, and the v1.3 wording that a physical GR sub-limit has rank 5 is withdrawn. The system $E_1..E_6$ in $(a_m, a_\phi, k_2, k_{\phi 2}, \xi_2)$ is defined by hand; the dependence of $E_2 = \alpha_K E_1 + \beta_K E_3$ holds by definition, and there is no derivation from the GR field equations. Even within this model, the generic rank 5 additionally requires $c_P(h_\xi - 1) + g_\xi \neq 0$. The owner's audit gives an algebraic example on the formal matrix: with $\alpha_K=\beta_K=c_P=1$, $h_\xi=2$, $g_\xi=-1$, the rank is 4 even with $E_6$, because $E_6 = E_3 - 2E_1$. This is not a physical GR or TAL counterexample. The two $l=2$ `true` flags are only an internal generic rank check of that defined system. The coupled TAL $l=2$ row stays a non-closure map; the FV01-R1 withdrawal is preserved (5 listed parameters, 6 listed relations, `independent_conditions = null`, net balance not established, not $5-6=-1$); the $\xi_2$ equation is retained; `UNC-SHAPE-TAL` is open.
- **DE7-C02 — G2.** On G2 there is **at least one gauge null direction** $(0,0,0,0,1,1)^T$; the null space is **exactly one-dimensional only if $\det W \neq 0$** ($\operatorname{rank} W = 4$), and $\dim\ker J_{G2} = 5 - \operatorname{rank} W$. The exact G1/G2/G3 ranks 5/5/6 are generic, valid under $\det W \neq 0$. The physical $W$ is not computed.
- **DE7-C03 — local versus global rank.** The v1.3 PDF page-5 sentence "No Jacobian rank is proved at any order" is replaced by "On a physical star, the global shooting/Wronskian Jacobian rank is not proved." The stored flag `summary.jacobian_rank_proved_at_any_order = false` stays unchanged and refers to the global shooting/Wronskian rank only; it does not contradict the proved local ranks (NEW-R1 local 5/4, NEW-R2 local 6). The $l=3$ table's left ODE cell now follows the conditional G1/G2/G3 breakdown: 12 bulk constants; G1 has 4 interior + 3 exterior endpoint conditions, hence $12-4-3=5$ unknowns, with the $\chi$ shift gauge fixed once by $A_3(0)=0$ inside the 4 interior conditions and not subtracted a second time; G2 and G3 have 6 unknowns each. The historical sentence "those rows are unchanged" is restricted to the historical v1.2.
- **Preserved.** NEW-R1 local syzygy and local rank 5/4 on the stated jump variables (not a global shooting rank); NEW-R2 six local relations, local rank 6 and $[A_3']$ redundancy within the background/source/nondegeneracy scope; earlier acceptances Israel v1.2, S22-01/02, G03-D01/02, FV02/FV03/`6. DE6/DE7 remain partial; $\sigma_A^{(3)}$ is open. All checks are same-author internal checking, not independent validation.

### v1.3.1 table reading of the v1.3 table below

| Order / sector | v1.3.1 reading |
|---|---|
| $O(v^3)$, $l=3$ Level 1 (**NEW-R2**) | G2 ($\chi$ unfixed): 6 vs 6, rank $\le 5$; at least one gauge null direction $(0,0,0,0,1,1)^T$; null space exactly one-dimensional only if $\det W \neq 0$ ($\operatorname{rank} W = 4$); $\dim\ker J_{G2} = 5 - \operatorname{rank} W$. Exact G1/G2/G3 ranks 5/5/6 are generic under $\det W \neq 0$; physical $W$ not computed. |
| $O(\varepsilon_2^1)$, $l=2$ tidal | Generic linear illustrative model defined by hand; generic rank 5 only if $c_P(h_\xi-1)+g_\xi \neq 0$ (and the declared coefficients nonzero). Not a physically derived GR sub-limit. Coupled TAL: non-closure map, `independent_conditions = null`, net balance not established. |

## v1.3 clarification — NEW-R1 ($O(v^0)$), NEW-R2 ($O(v^3)$, $l=3$), and conditional $l=2$

Identities, algebraic dependencies, and counting errors are proved symbolically in `scripts/closure_rank_analysis.py` via two distinct internal derivation routes plus negative controls (same-author internal symbolic controls, not numerical or external validation). Where a single net balance depends on open author choices (`D1`–`D8`, `KA-1`, `KA-2`, `D5/SURF-SRC`, `SURF-BROWN`, `SURF-XI2`, `D6`), every branch is stated conditionally with explicit three-way `(a)/(b)/(c)` classification; no physical branch is chosen.

| Order / sector | Exact local CAS rank & key identity | Conditional net balance / status |
|---|---|---|
| $O(v^0)$ static sph. (**NEW-R1**) | 6 listed relations $\{R_1..R_6\}$; exact linear syzygy on $[C_{\text{rad}}]=0$ for **both** $S_{ab}=0$ and $S_{ab}\neq 0$ ($c_{14}\neq 2$) $\Rightarrow$ **local rank 5** (4 gauge-quotiented; $6-5=5-4=1$). | S1 ($S_{ab}=0$): $6-5=1$; S2a (prescribed shell): $6-5=1$; S2b (free $\sigma_s,p_s$): $8-5=3$; S2c (indep. $dP=0$): aug. rank 6 (inconsistent unless $\overline{K^{ab}}S_{ab}=\overline{d_n\phi}\sigma_\phi$). Global shooting rank & `G03 FAIL` open. |
| $O(v^3)$, $l=3$ Level 1 (**NEW-R2**) | Explicit 6 local eqs: $C_1..C_3$ ($[w_3],[b_3],[A_3]=0$) + $F_1..F_3$ ($[\Pi_{w_3}],[\Pi_{b_3}],[C_3^{(6)}]$), **local rank 6**. $[A_3']$ is algebraically redundant (exact $d$-cancellation). 12 bulk constants ($n=1$). | G1 ($A_3(0)=0, C_0=C_1=0$): 5 unknowns vs 6 eqs, rank $\le 5$, zero row `E4` ($0=0$ on S1; inconsistent on S2 without D2/2C); G2 ($\chi$ unfixed): 6 vs 6, rank $\le 5$, at least one gauge null direction (exactly one-dimensional null space only if $\det W \neq 0$; see v1.3.1 above); G3 ($C_1$ free): 6 vs 6, rank $\le 6$. $\det\mathcal{W}_{l=3}\neq 0$ open (`D8`). |
| $O(\varepsilon_2^1)$, $l=2$ tidal | 5 listed free params; 6 listed relations ($\xi_2$ eq retained; `UNC-SHAPE-TAL` open). Generic linear illustrative model (defined by hand, not a physically derived GR sub-limit): generic rank 5 only if $c_P(h_\xi-1)+g_\xi \neq 0$; dropping the $\xi_2$ equation drops the generic rank to 4 (see v1.3.1 above). | **NON-CLOSURE MAP** in coupled TAL: `independent_conditions = null`, net balance **not established**. |

Full `(a)/(b)/(c)` lists and negative controls are in `ERRATUM_v1_3_EN_HU.md`.

## Historical v1.2 correction — FV01-R1: l=2 row

The v1.1 l=2 balance claim is withdrawn, following the author's choice of route 2.

| Order / sector | Listed accounting | Status |
|---|---|---|
| $O(v^0, \varepsilon_2^1, s^0)$, $l=2$ | 5 free parameters listed in the present formal parametrisation; 6 listed junction/surface-position relations: 2 induced-metric continuity relations, 1 tangential extrinsic+aether jump, 2 scalar value/flux relations, and 1 surface-position/pressure equation for xi2. Neither the independence of the equations, nor any substitution, nor the Jacobian rank is proved; the number of independent conditions is unknown. Therefore the l=2 net condition balance is not established. This row is a non-closure map, not a closure proof. | `listed_relations` = 6; `independent_conditions` = null (unknown); net balance not established |

FV02, FV03 and the §6 corrections remain closed as accepted in the v1.1 audit. The other order rows were reviewed. Separate new findings for $O(v^0)$ (NEW-R1) and $O(v^3)$ (NEW-R2) are recorded in `ERRATUM_v1_2_EN_HU.md`; those rows are unchanged — this statement refers only to the historical v1.2 state, not to the v1.3 NEW-R1/NEW-R2 clarification or to v1.3.1.

## Historical summary of v1.1 Changes (FV01–FV03 and §6)

1. **FV01 (Brown / moving-boundary sector, GR normal equation, closure accounting):**
   - Derived and symbolically verified the Brown potential IBP divergence $\partial_\mu\{J^\mu(\delta\varphi_B + s\,\delta\theta_B + \beta_A\,\delta\alpha^A)\}$, the two-sided boundary term $-\int_\Sigma \sqrt{|\gamma|}\,[j_n(\delta\varphi_B + s\,\delta\theta_B + \beta_A\,\delta\alpha^A)]$, $\det\tilde{g}/\det g = e^{-2a\phi}$, and on-shell $\mathcal{L}_{\text{Brown}} = \sqrt{-\tilde{g}}\,\tilde{P}$ (explicitly marking use of the bulk $J^\mu$-EOM).
   - Derived the moving-boundary shape variation $\delta\ell = n_\mu\delta x^\mu$ via $\Delta\psi = \delta\psi + \delta\ell\,n^\nu\partial_\nu\psi$: in GR this yields $-[T_{nn}^{\text{fluid}}]$ and, using the bulk Hamiltonian constraint $G_{nn} = 8\pi G_s T_{nn}$ with $[\gamma_{ab}]=0$ ($[R^{(3)}]=0$), yields $\bar{K}^{ab} S_{ab} = [T_{nn}]$ and shell-free impermeable $[P]=0$; in disformal TAL the Brown term is $-[e^{-a\phi}(\tilde{P} + (\tilde{\rho}+\tilde{P})(n_\mu\tilde{U}^\mu)(n^\nu\tilde{U}_\nu))]$, reducing to $-[e^{-a\phi}\tilde{P}]$ when $j_n=0$. The coupled nonlinear TAL shape-variation equation stays tagged `c_still_unclarified` (`UNC-SHAPE-TAL`).
   - Catalogued four admissible Brown variational classes (B1 impermeable $j_n^\pm=0$, B2 fixed potentials, B3 continuous potentials / flux continuity, B4 Brown surface action) under unnumbered `SURF-BROWN` (`b_requires_author_choice`), with no selection or ranking.
   - Renamed the two existing geometric checks by their actual content (`gr_israel_algebraic_identity_jump_Lgrav_eq_Kbar_dot_S`, `gr_continuous_K_implies_jump_Lgrav_zero`) and added `gr_hamiltonian_constraint_links_jump_Lgrav_to_jump_Tnn`.
   - Upgraded `closure_analysis.py` to explicit conditional ODE-constant / regularity / asymptotic / gauge / junction accounting per order, honestly labeled as a non-closure map (Jacobian rank unproved pending author choices).
2. **FV02 (Claim strength, `UNC-AE-GNA`, and honest class limits):**
   - **FV02-A:** Replaced the tautological `two_way_J_exact` in `ansatz_verification.py` with a genuinely distinct Method 2 (`two_way_J_component_EL_exact`) computing $\Pi^{(k)\lambda}{}_\mu = \partial K_{\text{ae}}^{(k)}/\partial(\partial_\lambda u^\mu)$ directly from the quadratic scalar invariants $I_1..I_4$ without referencing `J_ul`.
   - **FV02-B (`UNC-AE-GNA`):** Proved the exact 4D non-perturbative identity $n_\rho B_{\text{ae,eff}}^{n\rho\sigma} = -(n\cdot u)(P_\perp J^n)^\sigma$ (verified symbolically for arbitrary 16-component $J^{\alpha\beta}$, $u^\alpha$, $n_\alpha$ and on all 14 DE7 ansatz profiles). Exact leading orders around the static spherical background: $B_{\text{ae,eff}}^{n\,nn}$ and $B_{\text{ae,eff}}^{n\,n\theta}$ start at $O(v^2)$, $B_{\text{ae,eff}}^{n\,nt}$ starts at $O(v^3)$, $B_{\text{ae,eff}}^{n\,n\phi} = 0$, and **all vanish identically at $O(v^1)$** (correcting the v1.0 "already $O(v^1)$" statement). When $n\cdot u$ is continuous and $[(P_\perp J^n)_\mu] = 0$, both $[B_{\text{ae,eff}}^{n\,nn}]$ and $[B_{\text{ae,eff}}^{n\,na}]$ vanish identically at all orders — **no independent junction condition arises**. Reclassified `UNC-AE-GNA` from `c_still_unclarified` to `a_follows_from_action` (remaining source/counterterm/gauge choices stay in `D3`, `D5`, `SURF-SRC`, `SURF-DATA`).
   - **FV02-C:** Narrowed all class-limit descriptions in code, JSON, READMEs, and PDFs: fixed-base two-coordinate $(r,\theta)$ block radial-ADM metric with two shift components; fixed non-diagonal rational $(g,u)$ sample with symbolic derivatives and symbolic $c_1..c_4$; 14 specific off-shell DE7 test profiles at a fixed surface jet point; Level-2 Israel v1.2 cross-check restricted to $\varepsilon_2$-degree $\le 1$ (`_enc_l2_e1`); static-spherical $B_{\text{eff}}^{tt}$ coefficient renamed `static_sph_B_eff_tt_c14_coeff_consistency`.
   - Sharpened conditional dependencies for `UNC-REF-K0` (D4), `UNC-C1-NEQ-0` (D5 / $l=1$ matching), `UNC-L2-BREM` (KA-2 Level 2 / K9), and explicitly noted `UNC-M5D-A` is **not** a pre-stellar prerequisite.
3. **FV03 (Criteria-hash control, narrowed `--build-skip-manifest`, and raw run logs):**
   - Control `neg_12_corrupted_criteria_hash_hits_prefix_branch_exits_1` updates the temporary manifest line for the mutated criteria file so the manifest guard passes validly, then asserts exit 1 specifically with `"manifest OK"` and `"criteria hash mismatch"`.
   - `--build-skip-manifest` now skips manifest verification **only** when passed **and** the manifest file does not yet exist; an existing manifest is always enforced (verified by `neg_11_build_skip_manifest_enforced_when_manifest_exists`). `run_all.py` never passes the switch.
   - Added `env_runs/` containing raw run logs and environment exports from all three tested Python environments.
4. **§6 (Minor documentation fixes):**
   - Replaced the uncited reference in the static-spherical check with neutral wording about consistency with the fixed base-gate $c_{14}=c_1+c_4$ normalisation.
   - Fixed the `UNC-M5D-A` PDF source cell to "M5-d open / not started" matching its OPEN status.

## Run logs

Historical v1.1 and v1.2 logs are preserved unchanged in `env_runs/historical_v1_1/` and `env_runs/historical_v1_2/`. The v1.3 raw run logs were produced from a clean extraction of the **delivered v1.3 ZIP itself** and delivered in the companion archive `TAL_l2_R02a_DE7_felulet_variacio_v1_3_delivered_env_runs_2027-01-01.zip` (SHA-256 `cdc8456f06b199d4e1d6238cb39b897c8df0e91af4bb7d84710742d2cf451ae1`), which names the original delivered main v1.3 ZIP SHA-256 `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8`. These logs are bound to that original v1.3 ZIP hash and are **evidence for v1.3 only**; they are **not** evidence that v1.3.1 was run, and they were not regenerated. **v1.3.1 was not re-executed**; its code, inputs and stored results are byte-identical to v1.3 by SHA-256. The logs record symbolic/exact checks and negative controls only; they are not any numerical validation. For the historical original v1.3 package only, exit code 2 means that all checks pass and inherited `G03` is FAIL. **v1.3.2 was not re-executed**; the earlier logs are not evidence that v1.3.2 was run.

## Running from a Clean Extraction

The code is the unchanged v1.3 code. The run command below applies **only to the historical original v1.3 package**, run from a clean extraction of that package:

```bash
python3 scripts/run_all.py
```

Exit codes for the historical original v1.3 package only:
- `0`: all checks pass, tolerance-aware JSON comparison matches, negative controls caught, inherited G03 PASS (not expected)
- `1`: structural, runtime, manifest, criteria-hash, or negative-control error
- `2`: all checks pass, tolerance-aware JSON comparison matches, negative controls caught, inherited G03 FAIL (**expected**)
- `3`: recomputed result disagrees with stored `results/de7_felulet_variacio.json` (checked before G03)

The frozen runner retains the v1.3 manifest filename. The v1.3.x documentation-only copies (v1.3.1, v1.3.2) do not contain that historical manifest, so the unchanged runner is not directly replayable here; if its imports succeed, its manifest check would return exit code 1 before recomputation. The v1.3 run command and expected exit code 2 refer to the original v1.3 package. Check the integrity of this corrected copy with `sha256sum -c SHA256SUMS_DE7_felulet_variacio_v1_3_2`.

## Archive File List

- `CHANGELOG_EN_HU.md`
- `ERRATUM_v1_2_EN_HU.md`
- `ERRATUM_v1_3_EN_HU.md`
- `ERRATUM_v1_3_1_EN_HU.md`
- `ERRATUM_v1_3_2_EN_HU.md`
- `LICENSE_CC_BY_NC_4_0.txt`
- `README_EN.md`
- `README_HU.md`
- `SHA256SUMS_DE7_felulet_variacio_v1_3_2`
- `TAL_R02a_DE7_Felulet_Variacio_v1_3_2_EN.pdf`
- `TAL_R02a_DE7_Felulet_Variacio_v1_3_2_HU.pdf`
- `env_runs/README_EN_HU.md`
- `env_runs/historical_v1_1/env_py31216_np1264.json`
- `env_runs/historical_v1_1/env_py3123_np1264.json`
- `env_runs/historical_v1_1/env_py313_np254.json`
- `env_runs/historical_v1_1/env_runs_summary.json`
- `env_runs/historical_v1_1/run_py31216_np1264.log`
- `env_runs/historical_v1_1/run_py3123_np1264.log`
- `env_runs/historical_v1_1/run_py313_np254.log`
- `env_runs/historical_v1_2/env_runs_summary_v1_2.json`
- `env_runs/historical_v1_2/env_v1_2_py31216_np1264.json`
- `env_runs/historical_v1_2/env_v1_2_py3123_np1264.json`
- `env_runs/historical_v1_2/env_v1_2_py313_np254.json`
- `env_runs/historical_v1_2/run_v1_2_py31216_np1264.log`
- `env_runs/historical_v1_2/run_v1_2_py3123_np1264.log`
- `env_runs/historical_v1_2/run_v1_2_py313_np254.log`
- `inputs/acceptance_criteria_prefix_log.txt`
- `inputs/acceptance_criteria_prefix_log_historical_v1_1.txt`
- `inputs/acceptance_criteria_prefix_log_historical_v1_2.txt`
- `inputs/acceptance_criteria_v1_1.json`
- `inputs/acceptance_criteria_v1_2.json`
- `inputs/acceptance_criteria_v1_3.json`
- `inputs/israel_v1_2_reference_summary.json`
- `inputs/m5d_reference_star_v1_1.json`
- `requirements.txt`
- `results/claim_scope_v1_3_1.json`
- `results/de7_felulet_variacio.json`
- `scripts/ansatz_verification.py`
- `scripts/closure_analysis.py`
- `scripts/closure_rank_analysis.py`
- `scripts/compute.py`
- `scripts/covariant_variation.py`
- `scripts/decision_inventory.py`
- `scripts/jets5.py`
- `scripts/negative_controls.py`
- `scripts/run_all.py`
- `scripts/surface_fields.py`
- `scripts/verify_results.py`
