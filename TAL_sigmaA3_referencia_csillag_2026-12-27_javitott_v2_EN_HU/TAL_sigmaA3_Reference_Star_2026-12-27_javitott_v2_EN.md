# TAL Third-Order Boost Sensitivity $\sigma_{A,\mathrm{red}}^{(3)}$ — Reduced-Model Reference Star (SLy4, $M = 1.40\,M_\odot$, Corrected v2)

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X) · **Date:** 2026-12-27

> **© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**

## 1. Edition Scope (S3-R02 + S3-R03 + Option A Intermediate Wording)

This isolated corrected v2 package implements audit fixes **S3-R02** (central fail-closed FEM convergence/finiteness gate `G15` across every FEM solve path, plus accurately labelled negative controls `M01..M10`) and **S3-R03** (dynamic JSON-driven headline formatting with parsed consistency verification), while applying **Option A reduced-model wording** as an intermediate reference. **Option B** (physical $\sigma_A^{(3)}$ verification via explicit computation/bounding of omitted metric and fluid backreaction on this same star) is the chosen scientific goal, pending a separate execution decision based on the accompanying bilingual Option B assessment (`TAL_sigmaA3_OptionB_Assessment_2026-12-27_EN.pdf`). No 24-star grid and no waveform/likelihood run were performed.

- **Reduced functional scope:** the 6 active boost/scalar fields $(W_1, B_1, W_3, B_3, \delta\phi_0, \delta\phi_2)$ are extremised on the frozen calibrated static metric and frozen Brown fluid current $J^\mu = (J^0,0,0,0)$. Words such as "nonlinear" or "exact" refer strictly to this reduced 6-field functional and its discretization, not to the relaxed metric-fluid-aether-scalar equilibrium problem.
- **EOS and reference star:** SLy4 (Read et al. 2009), $M = 1.40\,M_\odot$; calibrated state $h_c = 0.2416620366$, $m_0 = 2.06727505$ km ($M = 1.4000000000\,M_\odot$), $M_b = 1.5462367087\,M_\odot$, $R = 11.706074$ km, $C = 0.17659783$, $\phi_\infty = 0$.
- **Benchmark couplings:** $c_1 = 1.0e-05$, $c_{14} = 4.0e-06$, $c_2 = 4.001032000256002e-06$, $c_{13} = 0$, $\alpha_Y = 4.6993913360149166e-05$, $a = 1.933819227138e-03$.
- **Fixed calibration:** $G_N/G_0 = (1-c_{14}/2)^{-1} + \alpha_Y/(4\pi) = 1.0000057396608033$ (+5.739661 ppm), $G_0 = 0.9999942603721402$ ($G_N=1$), never re-tuned across stencil points (`max_G0_drift = 0.0e+00` across 110 evaluations; gate `G02`).
- **Exact definition (T07 `javitott_v2` convention):** $\sigma_A^{(3)} \equiv -d^3(\ln m_A)/d(\ln\gamma_A)^3|_{M_b,\phi_\infty=0,\text{EOS},\text{coupl.},G_0}$, with $x = \ln\gamma_A = \tfrac{1}{2}\ln(1+v^2)$, matching 2PN SPA $K_A^{(6)}$ identically (`G01`). Held fixed: $M_b$ (fixed Brown current in reduced model), $s=0$ SLy4 EOS, $\phi_\infty=0$, bare couplings, calibrated $G_0$.

## 2. Headline Result (S3-R03 Fixed) and Separated Error Budget

- **Reduced-model reference value & empirical numerical error:**
  $$\sigma_{A,\mathrm{red}}^{(3)} = (+1.054854 \pm 0.000529) \times 10^{-5} \qquad (\text{empirical numerical rel. error } 0.0501\% = 5.014e-04).$$
- **Unverified model-truncation assumption (kept separate):** $10^{-4}$ relative ($1.055\times 10^{-9}$ absolute) is an unverified safety assumption, NOT a derived bound. Combined RSS with this assumption is $(+1.054854 \pm 0.000539) \times 10^{-5}$ (rel. 0.0511% = 5.113e-04). Gate `G14` checks only this reduced-model budget threshold and does NOT certify physical accuracy of omitted backreaction.

| Error component | Absolute | Relative | Status |
|---|---:|---:|---|
| Stencil truncation (6-pt vs 5-pt, $h_x^* = 0.008$) | 5.227e-09 | 4.955e-04 | Empirical (reduced model) |
| Richardson diagnostic (6-pt vs 5-pt, not in RSS) | 3.109e-10 | 2.947e-05 | Diagnostic |
| Radial FEM mesh (400/480 vs 200/240) | 2.946e-10 | 2.793e-05 | Empirical (reduced model) |
| Outer boundary (6000 R vs 2400 R) | 6.728e-10 | 6.378e-05 | Empirical (reduced model) |
| Angular Gauss-Legendre (16 vs 12) | 3.364e-10 | 3.189e-05 | Empirical (reduced model) |
| Newton gradient tolerance (1e-15 vs 1e-13) | 5.566e-12 | 5.276e-07 | Empirical (reduced model) |
| **Empirical numerical error (RSS)** | **5.289e-09** | **5.014e-04** | **Verified on reduced model** |
| Unverified $O(\epsilon_c^2)$ truncation assumption | 1.055e-09 | 1.000e-04 | **Unverified assumption (Option B target)** |
| RSS combining empirical + unverified assumption | 5.393e-09 | 5.113e-04 | Does NOT certify physical accuracy |

Calibration shift vs prior $G_0 = 1$ (at matched $M = 1.40\,M_\odot$): $\Delta\sigma_A/\sigma_A = -3.85$ ppm, $\Delta\sigma_A^{(2)}/\sigma_A^{(2)} = +0.60$ ppm, $\Delta\sigma_A^{(3)}/\sigma_A^{(3)} = -31.65$ ppm.

## 3. Faa di Bruno Chain Rule, Convergence, and Two-Route Cross-Check

- **Third-order Faa di Bruno (`log1p`, `G01` PASS, `0` Float atoms across 43 expressions):** $g'''(0) = 8f'''(0) + 24f''(0) + 8f'(0)$, giving $\sigma_A^{(3)} = 48L_6/m_0 - \sigma_A^3 - 6\sigma_A^2 - 3\sigma_A\sigma_A^{(2)} - 8\sigma_A - 6\sigma_A^{(2)}$.
- **Plateau selection (`h_x* = 0.008`, $v_{\max} = 0.28859$):** minimizes $|6\text{pt}-5\text{pt}|/|6\text{pt}| = 4.955e-04$ inside $[0.004, 0.016]$ (Richardson 2.947e-05).

| $h_x$ | $v_{\max}$ | 4-pt $O(h_x)$ | 5-pt $O(h_x^2)$ | 6-pt $O(h_x^3)$ | $|6\text{pt}-5\text{pt}|/|6\text{pt}|$ |
|---:|---:|---:|---:|---:|---:|
| 2e-05 | 0.01414 | 2.474944e-03 | 4.412484e-03 | 2.680919e-03 | 6.459e-01 |
| 5e-05 | 0.02236 | 3.638168e-04 | 1.069101e-03 | 2.226576e-03 | 5.198e-01 |
| 0.0001 | 0.03163 | 3.912801e-05 | 9.726248e-05 | 1.955643e-04 | 5.027e-01 |
| 0.0002 | 0.04474 | 1.285238e-05 | 1.225933e-05 | 1.261158e-06 | 8.721e+00 |
| 0.0005 | 0.07080 | 1.089547e-05 | 1.150383e-05 | 1.249341e-05 | 7.921e-02 |
| 0.001 | 0.10025 | 1.061116e-05 | 1.065784e-05 | 1.079173e-05 | 1.241e-02 |
| 0.002 | 0.14213 | 1.060556e-05 | 1.055847e-05 | 1.056637e-05 | 7.472e-04 |
| 0.004 | 0.20202 | 1.065603e-05 | 1.054952e-05 | 1.055538e-05 | 5.550e-04 |
| 0.008 * | 0.28859 | 1.076440e-05 | 1.054331e-05 | 1.054854e-05 | 4.955e-04 |
| 0.016 | 0.41655 | 1.098768e-05 | 1.052854e-05 | 1.054849e-05 | 1.891e-03 |
| 0.032 | 0.61411 | 1.145544e-05 | 1.046611e-05 | 1.055632e-05 | 8.546e-03 |

- **Two-route cross-check (reduced model):** Route 2 P2-FEM `1.05485364e-05` vs Route 1 SymPy $O(v^6)$ BVP `1.05491394e-05` (rel. diff `5.717e-05` = 0.0057%, `G11`). Direct-only (no $\Psi_3$): `-9.83077909e-06` vs `-9.82961814e-06` (rel. `1.181e-04`, `G12`). Both routes share the static BVP core (`tal_sgr_bvp_core.py`) and the same frozen-metric/fluid truncation.
- **Lower-order regression (`G05`):** $\sigma_A$ rel. `7.951e-05`; $\sigma_A^{(2)}$ direct `1.230e-04`; $\sigma_A^{(2)}$ on-shell `9.917e-05`.

## 4. Fail-Closed FEM Convergence (`G15`), Mutations (`10/10`), and 4D Editorial Notes

- **S3-R02 fail-closed solver audit (`G15` PASS):** every FEM solve across stencil, mesh, outer-boundary, quadrature, tolerance, ablation, frozen, and prior paths is checked for finite action, finite fields, and `gnorm <= tol`. Native run: `102/102` solves converged, `failed_solves = 0`, `max_gnorm = 3.775e-12`, `max_nit = 5`. Native gates: `15/15` PASS.
- **Negative-control mutation suite (`10/10 PASS`, all `exit 1`, `0` tracebacks):** `M01_corrupt_logged_G0_reporting` (`G02`), `M02_corrupt_faa_di_bruno_sign` (`G01`), `M03_corrupt_6pt_stencil_weight` (`G06`), `M04_omit_Psi3_l1_in_route1` (`G11`), `M05_inject_sympy_float_atom` (`G03`), `M06_corrupt_m0_normalization` (`G05`), `M07_drop_lower_order_faa_di_bruno_term` (`G01`), `M08_real_retune_fem_cp_G` (`G02`), `M09_fem_solve_constant_grad_max_iter` (`G15` via real `solve()` test double), `M10_fem_solve_nan_grad` (`G15` via real `solve()` test double). `M08` retunes the frozen `Couplings` dataclass field `G` through `object.__setattr__`, because a plain assignment raises `FrozenInstanceError` before any gate runs. The rerun rejects `M08` with exit 1, no traceback, and `G02` false.
- **4D gate editorial notes:** (a) "Euler-Lagrange check gives zero" means the difference between the raw EL result and the derived covariant coefficient is zero, not that field equations vanish on off-shell jets; (b) $c_2 \ge c_{14}/(1-2c_{14})$ applies specifically to the $c_2>0, c_{14}<1/2$ branch.

---
**© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**
