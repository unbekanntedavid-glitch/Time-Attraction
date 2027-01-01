© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

# TAL R02a — DE7 Surface Variation and Junction Conditions to $O(v^6, s^2, \varepsilon_2^2)$ (v1.2)

- **Sole author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **Date:** 2027-01-01
- **Version:** v1.2 (new separate corrected copy for FV01-R1; v1.1 stays unchanged, ZIP SHA-256 `2f27d55f5668ec61823442bf6622e1b55d18f3253f83dcb153aa52c0fceefa0e`; v1.0 stays unchanged, Zenodo `10.5281/zenodo.25871771`, ZIP SHA-256 `478f26db776c82a8c7eabe03018c7744bb1b83e1c227fe45acfb0c19f965bd71`)
- **Type:** Report / Technical note (not peer-reviewed)
- **License:** CC BY-NC 4.0 International (included inside this archive in `LICENSE_CC_BY_NC_4_0.txt`, on page 1 and every page footer of both PDFs, and at the top of both READMEs; only the standalone copy-paste metadata text file stays outside the ZIP)
- **AI-contribution statement:** David Szabolcsi is the sole author of the Time Attraction Law (TAL) framework, all physical branch decisions, and all authorial specifications. An AI assistant (Grok Bot) assisted with symbolic algebra verification scripts (SymPy and exact rational 5-jet arithmetic), LaTeX typesetting, and package integrity checks under the author's direction and strict no-branch-selection rules.

## Scope & Credibility Statement

- Analytical and symbolic (SymPy + exact rational 5-jet) derivation of the 4D surface variation and junction conditions for the locked TAL action (Einstein–Hilbert + GHY + Einstein–aether + scalar + algebraic disformal Brown fluid) across $\Sigma: r = R + \varepsilon_2 \xi_2 P_2(\cos\theta)$ through $O(v^6, s^2, \varepsilon_2^2)$.
- **No** stellar computation, EOS grid, GW fit, physical branch selection, ranking, recommendation, or invented $D$-number is introduced.
- **Credibility gap (explicitly flagged):** All 140/140 internal checks (8 decision-inventory, 35 covariant/boundary, 83 ansatz, 6 closure-accounting, 8 mathematical/structural negative controls) plus 5/5 CLI negative controls are **same-author internal controls**, not external independent validation.
- **Inherited `G03` gate:** Remains **FAIL** (`0.0006336400706937403 > 1e-8`, untouched; tracked in a separate parallel numerical effort). Consequently `scripts/run_all.py` exits with code **2** when all checks, tolerance-aware JSON comparison, manifest, prefix-criteria hash, and negative controls pass.

## v1.2 correction — FV01-R1: l=2 row

The v1.1 l=2 balance claim is withdrawn, following the author's choice of route 2.

| Order / sector | Listed accounting | Status |
|---|---|---|
| $O(v^0, \varepsilon_2^1, s^0)$, $l=2$ | 5 free parameters listed in the present formal parametrisation; 6 listed junction/surface-position relations: 2 induced-metric continuity relations, 1 tangential extrinsic+aether jump, 2 scalar value/flux relations, and 1 surface-position/pressure equation for xi2. Neither the independence of the equations, nor any substitution, nor the Jacobian rank is proved; the number of independent conditions is unknown. Therefore the l=2 net condition balance is not established. This row is a non-closure map, not a closure proof. | `listed_relations` = 6; `independent_conditions` = null (unknown); net balance not established |

FV02, FV03 and the §6 corrections remain closed as accepted in the v1.1 audit. The other order rows were reviewed. Separate new findings for $O(v^0)$ (NEW-R1) and $O(v^3)$ (NEW-R2) are recorded in `ERRATUM_v1_2_EN_HU.md`; those rows are unchanged.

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

The fresh v1.2 logs in env_runs/v1_2/ record only the package's existing symbolic and exact-arithmetic checks and negative controls; they are not any numerical validation. The files in env_runs/historical_v1_1/ are historical v1.1 logs, preserved with unchanged content, and are not v1.2 runs. The v1.2 logs included here were recorded from a clean extraction of the intermediate v1.2 ZIP before those logs were added. The delivered ZIP was run again from a clean extraction in all three environments. Expected exit code 2 means that the checks pass and the inherited G03 is FAIL.

## Running from a Clean Extraction

```bash
python3 scripts/run_all.py
```

Expected exit codes:
- `0`: all checks pass, tolerance-aware JSON comparison matches, negative controls caught, inherited G03 PASS (not expected)
- `1`: structural, runtime, manifest, criteria-hash, or negative-control error
- `2`: all checks pass, tolerance-aware JSON comparison matches, negative controls caught, inherited G03 FAIL (**expected**)
- `3`: recomputed result disagrees with stored `results/de7_felulet_variacio.json` (checked before G03)

## Archive File List

- `CHANGELOG_EN_HU.md`
- `ERRATUM_v1_2_EN_HU.md`
- `LICENSE_CC_BY_NC_4_0.txt`
- `README_EN.md`
- `README_HU.md`
- `SHA256SUMS_DE7_felulet_variacio_v1_2`
- `TAL_R02a_DE7_Felulet_Variacio_v1_2_EN.pdf`
- `TAL_R02a_DE7_Felulet_Variacio_v1_2_HU.pdf`
- `env_runs/README_EN_HU.md`
- `env_runs/historical_v1_1/env_py31216_np1264.json`
- `env_runs/historical_v1_1/env_py3123_np1264.json`
- `env_runs/historical_v1_1/env_py313_np254.json`
- `env_runs/historical_v1_1/env_runs_summary.json`
- `env_runs/historical_v1_1/run_py31216_np1264.log`
- `env_runs/historical_v1_1/run_py3123_np1264.log`
- `env_runs/historical_v1_1/run_py313_np254.log`
- `env_runs/v1_2/env_runs_summary_v1_2.json`
- `env_runs/v1_2/env_v1_2_py31216_np1264.json`
- `env_runs/v1_2/env_v1_2_py3123_np1264.json`
- `env_runs/v1_2/env_v1_2_py313_np254.json`
- `env_runs/v1_2/run_v1_2_py31216_np1264.log`
- `env_runs/v1_2/run_v1_2_py3123_np1264.log`
- `env_runs/v1_2/run_v1_2_py313_np254.log`
- `inputs/acceptance_criteria_prefix_log.txt`
- `inputs/acceptance_criteria_prefix_log_historical_v1_1.txt`
- `inputs/acceptance_criteria_v1_1.json`
- `inputs/acceptance_criteria_v1_2.json`
- `inputs/israel_v1_2_reference_summary.json`
- `inputs/m5d_reference_star_v1_1.json`
- `requirements.txt`
- `results/de7_felulet_variacio.json`
- `scripts/ansatz_verification.py`
- `scripts/closure_analysis.py`
- `scripts/compute.py`
- `scripts/covariant_variation.py`
- `scripts/decision_inventory.py`
- `scripts/jets5.py`
- `scripts/negative_controls.py`
- `scripts/run_all.py`
- `scripts/surface_fields.py`
- `scripts/verify_results.py`
