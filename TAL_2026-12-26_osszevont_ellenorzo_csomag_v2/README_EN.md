# TAL Review Bundle v2 of 2026-12-26: Six Modules + Direct-BVP Diagnostics in One Archive (EN)

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Date:** December 26, 2026

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

## Overview

This revised v2 review bundle combines all six TAL + `c_13 = 0` Einstein–aether research modules (`01`–`06`), the standalone `diagnostics/` direct-BVP verification suite, and the top-level `verify_all_6.py` auditor into a single self-contained archive. The earlier v1 archive remains untouched in its separate folder.

### Key v2 Updates (B01–B04, F01–F03, S01–S03, V2-C01–V2-C02)

- **B01 Direct-BVP coupling dependence:** `diagnostics/` provides the 448-entry direct-BVP boost grid, 16 strictly held-out mid-grid validation stars, 20 surviving-benchmark stars with all five sensitivities (`alpha_A, sigma_A, sigma2_on_shell, beta_A, kappa_A`), and 16 excluded control stars. Both `(5.0e-6, 4.0e-6)` (`0.2152–0.2682`) and `(2.5e-6, 2.0e-6)` (`0.2384–0.3161`) are excluded by PSR J1738+0333 on all 4 EOSs; `(1.0e-5, 4.0e-6)` passes both PSR J1738+0333 (`0.1217–0.1460`) and PSR J0348+0432 (`0.0620–0.0690`) on all 4 EOSs.
- **B02 Citation & conditional `c_2` slice:** Shao et al. (2013), CQG 30, 165019, DOI `10.1088/0264-9381/30/16/165019`, `arXiv:1307.2552`; `c_2` on the `alpha_2 ~ 0` slice is marked as a conditional prior.
- **B03 / B04 / V2-C01 / V2-C02:** Production `RuntimeError` stale-JSON fail-closed controls (`M09`) on modules `05` and `06`; finite purely relative numeric comparator (`rtol = 1e-12`, `atol = 0`, exact zero, strict bool/int) in both `verify_all_6.py` and `diagnostics/tal_b01_direct_bvp_diagnostic.py` (8/8 unit tests, 5/5 intact B01, 7/7 diagnostic corruptions + 1/1 finite `06` `sigma_A` corruption rejected); sign-safe generator postprocessing in `diagnostics/generate_b01_direct_bvp_grid.py` (0 warnings, strict JSON `allow_nan=False`).
- **F02 / F03 / S01 / S02:** Separated GR reference (`chi2_joint_gr = 0.43704293`) from true slice and smooth 2D minima in module `06`; benchmark uses direct 5-sensitivity BVP -> closed SPA (`T07 = 0` open item), while GW-plane contours and `c1_reach_*` are marked as benchmark-calibrated approximations with 4-point control deviations (`5.63%–10.52%`); pure-EA (`05`) and pure-scalar (`06`) curves are marked as frozen-response / weak-coupling approximations; `0.107%–0.294%` half-band is single-parameter (`Delta_c2_v4r_ae_bulk`).

## Module Index

| Folder | Content |
|---|---|
| `01_2PN_GW_fazis/` | Exact rational 2PN derivation: EIH, non-dipole flux, 2PN dipole, unified SPA (`218/218` exact rational gates, `37/37` mutations) |
| `02_realisztikus_EOS_NS_racs/` | Realistic nuclear EOS NS grid (SLy4, APR4, MPA1, H4; `24/24` stars, `8/8` mutations) |
| `03_T07_harmadrendu_erzekenyseg/` | Third-order adiabatic `T07` sensitivities (`5/5` gates, `7/7` mutations) |
| `04_Fisher_GW_detektalhatosag_2PN/` | 4x4 Fisher-matrix detectability for aLIGO, ET-D, CE (`9/9` gates, `9/9` mutations) |
| `05_parameterter_korlatok/` | Direct-BVP `(c_1, c_14, alpha_Y)` parameter-space bounds (`8/8` gates, `9/9` mutations) |
| `06_multipulzar_2M_korlatok/` | Direct-BVP `2.01 M_sun` multi-pulsar & `2.01+1.20 M_sun` 3G GW constraints (`10/10` gates, `9/9` mutations) |
| `diagnostics/` | B01 direct-BVP diagnostic (`5/5`), generator (`V2-C02`), and `8+7+1` F01/V2-C01 control suite |

## Clean-Extraction Verification

```bash
sha256sum -c SHA256SUMS
python3 verify_all_6.py
python3 diagnostics/tal_b01_direct_bvp_diagnostic.py --verify-json
python3 diagnostics/run_tal_f01_negative_controls.py
python3 -W error::RuntimeWarning diagnostics/generate_b01_direct_bvp_grid.py --verify-postproc-from diagnostics/tal_b01_direct_bvp_diagnostic_results.json
```
