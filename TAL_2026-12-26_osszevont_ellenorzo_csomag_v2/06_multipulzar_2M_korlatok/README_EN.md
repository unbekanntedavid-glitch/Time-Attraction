# High-Mass 2.01 M_sun Multi-Pulsar and 2.01 + 1.20 M_sun 3G GW Constraints in Disformal TAL + c_13 = 0 Einstein–Aether Gravity (Direct-BVP v2)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

## Scientific Overview

Direct coupling-dependent BVP, joint multi-pulsar (`PSR J1738+0333 + PSR J0348+0432`), and 3G GW Fisher analysis of the massless disformal Time Attraction Law (TAL) with `c_13 = 0` Einstein–aether gravity across four realistic piecewise-polytropic nuclear EOSs (`SLy4`, `APR4`, `MPA1`, `H4`) on the smooth domain `c_14 >= 2.0e-6`, `c_1/c_14 in [1.02, 8.0]`.

### Key Quantitative Findings

- **Direct `2.01 M_sun` BVP and surviving benchmark (B01):** All 20 surviving-benchmark stars (`4 EOS x 5 masses: 1.20, 1.40, 1.46, 1.80, 2.01 M_sun`) at `(c_1, c_14) = (1.0e-5, 4.0e-6)`, `alpha_Y = 4.699391e-5` are solved directly for all five stellar sensitivities (`alpha_A, sigma_A, sigma2_on_shell, beta_A, kappa_A`). Both `(5.0e-6, 4.0e-6)` and `(2.5e-6, 2.0e-6)` are excluded by PSR J1738+0333 on all 4 EOSs, whereas `(1.0e-5, 4.0e-6)` passes both PSR J1738+0333 (`0.1217–0.1460`) and PSR J0348+0432 (`0.0620–0.0690`) on all 4 EOSs. Gate 8 recomputes these ratios directly from the raw 20-star BVP array.
- **Conditional `c_2` slice (B02):** `c_2` is fixed on the `alpha_2 ~ 0` slice as a conditional prior referencing Shao et al. (2013), CQG 30, 165019, DOI `10.1088/0264-9381/30/16/165019`, `arXiv:1307.2552`.
- **Separated joint likelihood minima (F02):** `chi2_joint_gr = 0.43704293` lies outside the studied slices and is reported separately. True fixed-`c_14 = 4.0e-6` slice minima (`c1_best = 3.2e-5`) are `1.6900 / 1.7272 / 1.5754 / 1.4455`, and true smooth 2D minima are `1.5129 / 1.5365 / 1.4337 / 1.3383` (SLy4 / APR4 / MPA1 / H4). Fixed-`c_14 = 4.0e-6` `Delta chi^2 = 3.8415` lower bounds from the true slice minimum are `5.600 / 5.695 / 5.203 / 4.863 x 10^-6` (separate GR-referenced thresholds: `6.626 / 6.785 / 6.048 / 5.524 x 10^-6`).
- **3G GW Fisher sector and scope disclosures (F03, S01, S02):**
  - At the surviving benchmark `(1.0e-5, 4.0e-6)`, direct 5-sensitivity BVP -> closed SPA (`T07 = 0`, open item not validated at new couplings) gives `ET-D` 40 Mpc sky-averaged `rho_perp = 0.658–0.939` (`1.80+1.20 M_sun`) and `0.979–1.877` (`2.01+1.20 M_sun`, face-on `2.446–4.691`).
  - The `(c_1, c_14)` GW contours and `c1_reach_*` scalars are benchmark-calibrated leading-dipole / mass-transfer approximations; their 4-point control deviations against closed 5-sensitivity SPA at the excluded `(5.0e-6, 4.0e-6)` control point are `9.07% / 10.52% / 8.93% / 5.63%` (reported explicitly in JSON, not a global error bound).
  - The `0.107%–0.294%` half-band varies only the single open-2PN parameter `Delta_c2_v4r_ae_bulk`. Pure-scalar `alpha_Y` bounds are a frozen-response / weak-coupling approximation (`alpha ~ sqrt(alpha_Y)`), not a standalone pure-scalar BVP branch.
- **Verification and mutation audit:** `10/10` gates pass (`all_passed = True`); `9/9` isolated `/tmp` mutations rejected (including `M09` production `RuntimeError` stale-JSON control).

## Clean-Extraction Reproduction

```bash
sha256sum -c SHA256SUMS
python3 compute_tal_multipulsar_2M_bounds.py --use-bvp-from tal_multipulsar_2M_bounds_results.json
python3 plot_tal_multipulsar_2M.py
python3 run_multipulsar_mutations.py
```
