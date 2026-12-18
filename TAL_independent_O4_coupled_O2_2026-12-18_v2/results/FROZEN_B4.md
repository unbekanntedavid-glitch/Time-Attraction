# Frozen Pure-Aether O(Omega^4) & Coupled O(Omega^2) Results — v2 Audit Freeze (2026-12-18)

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
**License:** CC BY-NC 4.0 International — Commercial use only with the author's permission.

## 1. 10-Case Pure-Aether O(Omega^4) Comparison (`B4_GRID=seg`, `B4_BVP=fd`, fixed `Hc`)
All 10 `scan v2` pure-aether cases (APR4, H4, SLy at `1.4 M_sun`) were solved at both `r_resp = 200 R` (`rout10 = 3200 R, NR = 3000`) and converged `r_resp = 800 R` (`rout10 = 12800 R, NR = 3000`), and compared against the unrounded `o4_route3` targets extracted from `TAL_aether_scan_2026-12-15/results/o4_aeonly_xcheck3.jsonl` (using `refine=2` where present, `refine=1` otherwise):

| Case | `k4B` (200R, km^2) | `k4B` (800R, km^2) | `k4` (800R, km^2) | `o4_route3` unrounded (km^2, ref) | Diff 200R vs r3 | Diff 800R vs r3 | Shift 200R->800R |
|---|---:|---:|---:|---:|---:|---:|---:|
| `APR4_1.4_b1` | 734.618 | 735.840 | 101.670 | 735.218 (ref1) | -0.082% | +0.085% | +0.166% |
| `APR4_1.4_b2` | 1017.744 | 1017.368 | 383.198 | 1018.061 (ref1) | -0.031% | -0.068% | -0.037% |
| `H4_1.4_b1` | 1423.138 | 1425.555 | 193.673 | 1422.483 (ref2) | +0.046% | +0.216% | +0.170% |
| `H4_1.4_b2` | 1951.037 | 1950.383 | 718.500 | 1951.423 (ref1) | -0.020% | -0.053% | -0.034% |
| `H4_1.4_c14_2e-6_c1_1e-3` | 1870.394 | 1870.102 | 638.219 | 1870.796 (ref2) | -0.021% | -0.037% | -0.016% |
| `H4_1.4_c14_2e-6_c1_1e-4` | 1872.320 | 1871.929 | 640.046 | 1872.708 (ref2) | -0.021% | -0.042% | -0.021% |
| `H4_1.4_c14_2e-6_c1_1e-5` | 1890.665 | 1890.152 | 658.270 | 1891.054 (ref1) | -0.021% | -0.048% | -0.027% |
| `SLy_1.4_b1` | 819.210 | 820.529 | 123.941 | 819.299 (ref2) | -0.011% | +0.150% | +0.161% |
| `SLy_1.4_b2` | 1139.823 | 1139.419 | 442.832 | 1140.143 (ref2) | -0.028% | -0.064% | -0.035% |
| `SLy_1.4_c14_2e-9` | 820.781 | 820.654 | 124.066 | 821.483 (ref1) | -0.086% | -0.101% | -0.015% |

- **Spread at `r_resp = 200 R`:** `-0.086%` to `+0.046%` vs unrounded `o4_route3`.
- **Spread at converged `r_resp = 800 R`:** `-0.101%` to `+0.216%` vs unrounded `o4_route3`.
- **Physics of the `200 R -> 800 R` shift:** On the three `b1` benchmarks (`c14 = 5e-10`, `c14/c1 = 1e-4`), pushing `r_resp` from `200 R` to `800 R` shifts `k4B` upward by `+0.161%` to `+0.170%`, exposing the finite-`r_resp` truncation present at `200 R` (and partially shared with `o4_route3`). On the seven larger-`c14` cases, the `200 R -> 800 R` shift is `-0.015%` to `-0.037%`. On `SLy_1.4_b1`, `400 R -> 800 R` shifts `k4B` by only `-0.00067%` (`820.534 -> 820.529 km^2`).
- **Null test (`SLy_1.4_c14_0`):** `B2 = -1.402e-13 km^3`, `B4 = +9.603e-9 km^5` (7 orders of magnitude cancellation).
- **Fixed-mass (`M`) convention check:** `SLy b2` mass curve (`1.386, 1.400, 1.414 M_sun`) rules out a fixed-`M` vs fixed-`Hc` mismatch as the cause of the earlier `678 km^2` discrepancy on `SLy_1.4_b1`. For `SLy 1.4 b1`, fixed-`M` shifts are `dHc = -92.39`, `dB4 = +1.032e-6 km^5`, `dJ3 = -3.33e4 km^5`.

## 2. Coupled Scalar-Aether O(Omega^2) Sector (`SLy 1.4 b1`, `x = 3.73965680325e-6`)
- Solved via `code/coupled_o2_verify.py` (fixed-grid kink-aligned 4th-order Hermite-Simpson sparse linear solver; results in `results/coupled_o2_verify.json`):
  - `(rout10 = 3200 R, rout01 = 1000 R, NR = 1500)`: `B2_sc = -7.94225e-8 km^3`, `B2_ae = +2.42317e-5 km^3`, `B2_tot = +2.41522e-5 km^3`, `alpha2hat = 9.53857e-7` (`+0.036%` vs `r3` `9.5351e-7`).
  - `(rout10 = 12800 R, rout01 = 3200 R, NR = 1500)`: `alpha2hat = 9.53740e-7` (`+0.024%` vs `r3`; `1/rout10` Richardson `9.5370e-7`, `+0.020%`).
  - Grid refinement (`NR = 1500 -> 3000`): relative shift `-1.3e-6`.
  - Second `2n+1` variational form (`chi02`): agrees to `-1.09e-6` on `S22(0)`, `-1.08e-6` on `S22(90)`, and `-2.8e-7` on `alpha2hat`.
  - Live SymPy symbolic `(1,1)` response check (`code/check_response_11_symbolic.py`): linear derivatives with respect to `D` (`psi=0`) and `Pp, Qq, Kk` (`psi=90`) integrate identically to `0` in both `derivation/b2v2_psi{0,90}.pkl` and scalar `j = sqrt(-g)((eps+P)gamma^2 - P)`.
  - Yukawa screening (`lambda = 1.01e14 m = 1.01e11 km`): relative shift `-2.76e-11` in `alpha2hat`.

## 3. Circularity (`w = 0`, Meridional Aether)
- Symbolic linear meridional source vanishes identically at both `(0,2)` and `(0,4)` (`code/check_circ.py derivation/circ.pkl`, `logs/circ.log`).
- Finite-element quadratic spectrum at `O(Omega^2)` (`code/circ_solve.py`, `code/circ_fe.py`, `logs/circ_fe.log`) is strictly positive definite on `SLy 1.4 b1` and `yagi3`, establishing `p0 = p2 = q2 = 0` uniquely (`B2` shift = 0). Other EOS/stars, radial-gauge changes, and the `O(Omega^4)` quadratic spectrum remain open.

## 4. Open Gap
- Coupled (TAL-on, non-perturbative in `x/c_i`) `O(Omega^4)` `B4 / k4` is not yet implemented in this independent code.
