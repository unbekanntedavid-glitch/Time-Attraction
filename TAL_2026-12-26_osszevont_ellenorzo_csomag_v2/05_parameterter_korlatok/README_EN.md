# Joint Disformal TAL + c_13 = 0 Einstein–Aether (c_1, c_14, alpha_Y) Parameter-Space Constraints (Direct-BVP v2)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

## Scientific Overview

Direct boundary-value-problem (BVP) parameter-space analysis of the massless disformal Time Attraction Law (TAL) and `c_13 = 0` Einstein–aether coupling space `(c_1, c_14, alpha_Y)` across four realistic piecewise-polytropic nuclear equations of state (`SLy4`, `APR4`, `MPA1`, `H4`) on the verified smooth domain `c_14 >= 2.0e-6`, `c_1/c_14 in [1.02, 8.0]` (448 boost-grid entries, 16 strictly held-out mid-grid validation stars with smooth-domain relative error `2.91e-5–9.86e-4` for `sigma_A` and `5.65e-12–4.58e-9` for `alpha_A`; 34 non-positive `sigma_A` pole entries at `c_14 <= 1.0e-6` are excluded from spline extrapolation).

### Key Quantitative Findings

- **Exact `c_13 = 0` identities and conditional `c_2` slice (B02):** `c_T^2 = 1` (GW170817/GRB 170817A); no-Cherenkov stability `c_V^2 = c_1/c_14 >= 1`, `c_S^2 >= 1`; PPN `alpha_1 = -4 c_14`; conditional strong-field preferred-frame slice `alpha_hat_2 < 1.6e-9` (Shao et al. 2013, CQG 30, 165019, DOI `10.1088/0264-9381/30/16/165019`, `arXiv:1307.2552`, with `c_2` fixed on the `alpha_2 ~ 0` slice as a conditional prior); BBN `|G_cosmo/G_N - 1| <= 1/8`; Cassini `alpha_Y < 1.445e-4`.
- **Direct-BVP PSR J1738+0333 controls (B01; Freire et al. 2012, MNRAS 423, 3328):**
  - Original reference `(5.0e-6, 4.0e-6)`: `|Pdot_D/Pdot_GR| = 0.2152–0.2682` (excluded at both `2-sigma` `0.18773` and truncated-Gaussian 95% CL `0.21170` on all 4 EOSs).
  - Earlier halved point `(2.5e-6, 2.0e-6)`: `|Pdot_D/Pdot_GR| = 0.2384–0.3161` (strictly worse and excluded on all 4 EOSs).
  - Surviving benchmark `(1.0e-5, 4.0e-6)`: `|Pdot_D/Pdot_GR| = 0.1217–0.1460` (allowed on all 4 EOSs).
  - Smooth-domain fixed-`c_14 = 4.0e-6` lower bounds on `c_1`: `5.712e-6–7.114e-6` (`2-sigma`), `5.077e-6–6.240e-6` (truncated-Gaussian 95% CL).
- **Frozen-response disclosure (S02):** The pure-EA curve (`alpha_Y = 0`) keeps the `sigma_A(c_1, c_14)` spline computed at fixed nonzero `alpha_Y = 4.699391e-5` (frozen-response / weak-coupling approximation, not a standalone pure-EA BVP branch).
- **Verification and mutation audit:** `8/8` automated gates pass (`all_passed = True`); `9/9` isolated `/tmp` mutations rejected (including `M09` production `RuntimeError` stale-JSON overwrite control).

## Clean-Extraction Reproduction

```bash
sha256sum -c SHA256SUMS
python3 compute_tal_parameter_bounds.py
python3 plot_tal_parameter_bounds.py
python3 run_parameter_bounds_mutations.py
```
