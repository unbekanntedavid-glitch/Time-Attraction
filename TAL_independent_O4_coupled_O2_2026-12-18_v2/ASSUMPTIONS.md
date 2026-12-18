# Assumptions register — independent coupled O(Omega^4) code (aether + scalar)
Started 2026-12-16 (session 6). Each row: assumption | why | how tested | result / status.
Sources are package TEXTS only (texts/): micro-action EN tex, validation r3 EN tex, aether scan v2 EN tex. No old code read.

## A. Model
| # | Assumption | Justification | Test | Status |
|---|---|---|---|---|
| A1 | Action = micro-action U2-Y: S_g + S_phi (Yukawa) + S_ae (c1..c4, lambda_u) + matter on g~ = g + (1-e^{-2phi}) uu | micro-action tex Eq. for S | text comparison | adopted |
| A2 | r3 'Setting' action (R+L_ae)/16pi - (dphi)^2/(8 pi x) + phi J is the linear-in-phi, lambda->infinity limit of A1 | expand g~ = g + 2 phi uu + O(phi^2); delta S_m = (1/2) T^{mn} delta g~_mn = phi T^{mn} u_m u_n = phi[(eps+P) gamma^2 - P] = phi J; kinetic: c^3/(2 alpha_Y G) -> 1/(2 alpha_Y) = 1/(8 pi x) with alpha_Y = 4 pi x (micro-action: x = alpha_Y/4pi) | algebra (by hand, this session); sympy check pending | consistent to first order in the couplings; nonlinear e^{-2phi}, e^{-3phi} terms are O(x) relative -> second order, dropped |
| A3 | Aether term signs: -K^{ab}_{mn} D_a u^m D_b u^n with K = c1 g g + c2 dd + c3 dd - c4 uu g gives -[c1 Du.Du + c2 (div u)^2 + c3 D_a u^b D_b u^a - c4 a^2] = r3 L_ae | expansion of K (micro-action tex) | by hand; implemented literally in code/derive_ae10.py | consistent |
| A4 | Yukawa mass term phi^2/lambda^2 neglected in the observable | micro-action: lambda >= 1.01e14 m = 1.01e11 km; R ~ 12 km. Kernel e^{-r/lambda}/r = 1/r - 1/lambda + O(r/lambda^2): the psi-dependent part of the on-shell scalar energy changes by a relative O(R/lambda) ~ 1e-10 | analytic estimate; numerical test with the scalar solver (both kernels) PENDING | estimate: relative <= ~1e-10 -> negligible; both variants to be implemented (switch) |
| A5 | First order in all couplings (c_i, x): metric = GR Hartle-Thorne background; aether and scalar responses solved on it; L(psi) = linear on-shell field action | r3 'Observable': first order in couplings; scan v2 Sec. Model | scaling test with a common factor (pending for B2/B4) | adopted; cross terms x*c_i are second order -> aether-only and scalar parts ADD (to be checked against the r3 decomposition) |
| A6 | At first order in couplings the GR part of L is psi-independent, so B comes from the field actions only | GR star Lagrangian depends on |w| only (rotational invariance in the asymptotic rest frame) | — | adopted (argument) |

## B. Observable and normalisation
| # | Assumption | Justification | Test | Status |
|---|---|---|---|---|
| B1 | alpha2hat = 4[L(0)-L(pi/2)]/(I Omega^2 w^2), L(psi) = L0 + B(Omega) cos^2 psi, B = B2 Omega^2 + B4 Omega^4, k4 = B4/B2 - J3/I at fixed central enthalpy | r3 Sec. 'What enters' | — | adopted as the definition to be reproduced |
| B2 | Sensitivity normalisation sigma = 2 L_w2 / M (body Lagrangian -m~(gamma), gamma = 1 + w^2/2) | r3 Item 4 Method; point-particle action | weak-field limit vs Foster 2007 eq. (70) s_wf = (alpha1 - 2 alpha2/3) Omega_N/M as C -> 0, PPN alpha1/alpha2 general-c13 formulas (checked against r3 Item-4 yagi3 numbers) | PASS: POLY2 intercepts 0.99996 (yagi3), 0.99999 (gen13, c13=0) after rout->inf; results/ae10_summary.txt |
| B3 | Comparison case b2 = old benchmark couplings | r3 lists only two benchmarks; b1 identification is text-supported (STATUS) | — | INFERENCE, not confirmed |

## C. Numerics (aether (1,0) sector so far)
| # | Assumption | Test | Status |
|---|---|---|---|
| C1 | Centre regularity F(r0)=G(r0), F'(r0)=0 imposed at r0 = 1e-3..2e-3 R | r0 series | PASS: r0 1e-3 vs 3e-3 R identical to 7 digits (POLY2 gen13); SLy b1 1e-3 vs 2e-3 identical (rout 800R) |
| C2 | Far boundary F=G=1 at r_out; tail error ~ 1/r_out, removed by Richardson | r_out series 200..51200 R | PASS for the 1/rout law (step ratios 4.005, 4.002, 4.000 for SLy b1); CRITICAL: at b1 (c14 << c1) the finite-rout error is huge (rout 200R gives sigma -4.56e-9 vs extrapolated +1.7785e-10); extrapolated value stable to 3.5e-5 between Richardson pairs. Policy: quote rout->inf Richardson values from >= 3 radii |
| C3 | Collocation (scipy solve_bvp, 4th-order Lobatto) in log r, canonical variables (F,G,P_F,P_G) | quadrature of l2 vs boundary identity 1/2[F P_F + G P_G] (Euler theorem for a homogeneous quadratic) | SLy 1.4 b1: -4.712368331440e-9 vs -4.712368331488e-9 (1e-11) PASS |
| C4 | theta integration exact (sympy); eps^1 part integrates to zero | derive_ae10.py | PASS (eps^1 -> 0; l2 homogeneous quadratic) |
| C5 | Flat-space limit: uniform aether F=G=1 gives zero Euler-Lagrange residual | by inspection of dl2/df, dl2/dg at m=0, nu'=0 | PASS |
| C6 | Linearity in a common coupling factor | factor 10 | PASS: sigma x10 to 7 digits (POLY2 gen13) |

## D. Results so far (aether (1,0), sensitivity, not yet B2/B4)
- SLy 1.4: sigma_inf(b1) = 1.7785e-10 (s/s_wf 0.766), sigma(yagi3) = -1.48286e-5 (s/s_wf 1.1742; r3 Item 4 quotes 1.128..1.204 for SLy over 0.13<=C<=0.29 - consistent in range, no per-star number printed there), b2 (rout 3200R only) 1.529e-6.

## E. Session 7 additions
| # | Assumption | Justification | Test | Status |
|---|---|---|---|---|
| E1 | (0,1) outer boundary: decaying flat power law r^s-, s- = 1/2 - sqrt(1/4 + 3(c1-c3)/c1), imposed at r_far >= 1e3 R by inward integration | flat-space indicial equation of the A equation (code/asym_ae01.py: c1 r^2 A'' = 3(c1-c3)A) | r_far 1e3/1e4/1e5 R | PASS: yagi3 4e-11, b2 1e-9, b1 L_A ~1.5e-14 (~0) stable to 7e-4 |
| E2 | (0,1) centre: A'(r0) = 0 | regular solution A = a0 + O(r^2) | r0 2e-3 vs 4e-3 R | 1.3e-7 rel (O(r0^2)); quote r0-Richardson |
| E3 | w=0 aether on the rotating star has u^r = u^th = 0 to O(Omega^2) (circularity) | stationary axisymmetric circular configuration; no source for meridional components | SUPERSEDED by F6/F6': symbolic linear source = 0 at (0,2) and (0,4) (`logs/circ.log`, `code/check_circ.py`); FE quadratic spectrum positive definite on SLy 1.4 `b1` and `yagi3` (`code/circ_solve.py`, `code/circ_fe.py`, `logs/circ_fe.log`) | TESTED at O(Omega^2) on SLy 1.4 `b1`/`yagi3` (unique zero solution, B2 shift = 0); remains untested for other EOS/stars, radial-gauge changes, and O(Omega^4) quadratic non-degeneracy |
| E4a | O(w Omega) response field vanishes | time reversal (w,Omega,D)->(-w,-Omega,-D) leaves the action invariant -> no linear term at w^2 Omega^2 | numerical: linear source = 0, response solution 0 for both orientations (SLy, POLY2; quadraticity 2e-16) | PASS (exact) |
| E4 | O(w Omega) response: psi=0 only axial l=2 (D cos th in u^ph); psi=pi/2 polar l=1 along y (Pp,Qq) + axial from Y = sin th cos th cos ph (Kk) | parity under reflections (z for psi=0, y for psi=pi/2; Omega axial, w polar); omega(r) is l=1, so l<=2 | stationarity of the reduced density in each field; a run with the excluded harmonics added is NOT done | parity argument only |
| E5 | HT O(Omega^2) metric in the step-1 convention, monopole h0, m0 at fixed central enthalpy | same convention as the verified step-1 code | monopole terms must cancel in B (isotropic) -> check | pending |
| E6 | alpha2hat^(2) = 4 B2 / I with B2 = L22(psi=0) - L22(psi=90) (aether-only, first order in couplings, GR part psi-independent) | r3 definition | weak-field limit -> PPN alpha2 (Foster/Yagi general formula) | PASS: gen13 ratio 1.0083 at C=0.002; yagi3 two-point intercept 1.0008 |
| E7 | Monopole metric terms (h0, m0) cancel in B2 | rotational invariance of the angular integrals with identical F, G | exact by construction (same F, G in both orientations) | holds by construction |
| E8 | Gauss quadrature 24 (cos th) x 16 (ph) exact for the angular integrals | trigonometric polynomials of bounded degree | (2,0) coefficient vs symbolic ae10 to 1e-15 | PASS |

## F. Session 8
| # | Item | Test | Result / status |
|---|---|---|---|
| F1 | B2 numerical choices (r0, radial grid NR, outer radius) | SLy 1.4 b1: r0 1e-3/2e-3/4e-3 R, NR 3000/6000, rout10 800..12800R | spread <= 3e-4 rel; B2 = -4.902e-9. These choices do NOT explain the 0.86% difference to r3 (-4.86e-9). Not a statement that the old code is wrong: a grid-independent systematic error in the new code or a different B2 definition/convention remain possible. |
| F2 | Comparison definition | r3 'What enters' (k4 = B4/B2 - J3/I); scan v2 o4fix (outlier table uses k_{4,B} = B4/B2) | both reported |
| F3 | c2 of the H4_c14_2e-6_c1_* cases = c14/(1-2c14); SLy_c14_2e-9 = b1 with c4 = -c1+2e-9 | not printed in the texts | INFERENCE; claim "B depends only on c13, c14" tested with own sets |
| F4 | O(w Omega^2) field basis (7 Cartesian structures; 4 independent for psi=0, 5 for psi=pi/2) | P and T parity enumeration (matches the r3 count 'seven-function field') | basis argument; stationarity to be checked |
| F5 | The (1,2) field enters the (2,2) density linearly through the (1,0) field; this integrates to a boundary term on shell | numerical: (2,2) integral with b solved vs b = 0 | pending |
| F6 | Circularity: no meridional aether at O(Omega^2) | linear coefficient in (p0,p2,q2) of the (0,2) and (0,4) density | identically 0 (logs/circ.log); non-degeneracy of the quadratic part not tested |
| F7 | B2 is independent of the l=0 O(Omega^2) normalisation (fixed Hc vs fixed M), since h0, m0 are isotropic; B4 is NOT (h0, m0 multiply anisotropic (2,2) parts) | argument | the convention of the old code for B4 is not printed in the texts besides "fixed observed mass" for the rotation correction (r3) -> must be matched before comparing B4 |
| F8 | h40, k40, m40 (and the m40 delta shells) cancel in B4 | run with zero_l0 = 1 | pending |
| F9 | Aether as a test field on the GR HT background (no back-reaction) | back-reaction is O(c^2) for c ~ 1e-6; the GR background is stationary at fixed Omega | argument |
| F6' | Circularity (update, replaces F6 status) | meridional p0, p2, q2 solved from the action (circ_solve.py): source exactly 0 on all grids/outer radii; FE spectrum definite (no zero mode), b1 has two soft c14-controlled modes, still positive | numerically TESTED for SLy 1.4 b1 and yagi3: fields = 0, unique, B2 change = 0. Not tested: other stars/EOS, B2 under a change of radial gauge. Remains an assumption for B4 (O(Omega^4) meridional fields not tested) |
| F1' | B2 gap to r3 (update after freeze) | old program's own result files (refine 1/2/3), no source read | the printed -4.86e-9 is the old refine-1 value; old refine 2 is 0.18% from new; after removing the old c14-independent grid offset a 0.15% residual (b1, c14 2e-9) and 0.30% (b2) remain, unexplained; background mass predicts only 1e-6 rel |

## G. Session 9-10 (B4 numerics; rows added 2026-12-16 ~22:20 CET)
| # | Item | Test | Status |
|---|---|---|---|
| F8' | l=0 HT4 functions cancel in B4 (update of F8) | zero_l0=1 run (uniform grid): B4 change 4e-8 rel | PASS (shells cancel in every run, ~1e-11) |
| G1 | Radial grid with nodes at EOS kinks and R, splines per segment (B2_TAB/B2_GRID=seg, B4_GRID=seg) | B2 seg NR3000/6000 1.8e-6 rel; B4 no-resp/no-a3 part seg 1500..12000 converged to 1e-8; uniform grids ring at the crust-core kink (6e-6..1e-2 rel) | adopted, POST HOC (introduced after seeing the gaps) |
| G2 | Kink-aware linear solve of the a3 and b fields (B4_BVP=fd: Hermite-Simpson on the fixed seg grid, continuity at joins) | toy test (tests/test_bvp_fd.py); SLy b1 L24(0) NR3000 vs 6000 8e-9 rel; global solve_bvp hits the node cap at coefficient jumps | adopted, POST HOC |
| G3 | B4 comparison | SLy 1.4 b1 seg/fd: B4 -4.0114e-6 (200R), k4B 819.21 (200R) / 820.529 (800R) vs unrounded o4_route3 819.299 (refine 2) | see Section H for all 10 scan-v2 cases at both r_resp = 200 R and converged 800 R |


## H. 2026-12-18 v2 Audit Freeze: Converged 800 R Pure-Aether O(Omega^4), Live SymPy (1,1) Proof, and Coupled O(Omega^2)

| # | Item / Assumption | Justification / Scope | Verification & Result | Status |
|---|---|---|---|---|
| H1 | Post-hoc numerical choices (`B4_GRID=seg`, `B2_GRID=seg`, `B4_BVP=fd`) | Kink-aligned segmented grid + fixed-grid 4th-order Hermite-Simpson linear sparse solver adopted after diagnosing spline ringing at EOS kinks and `solve_bvp` mesh runaway | Agreement between two independent numerical implementations is cross-verification, not mathematical proof | DOCUMENTED (post-hoc) |
| H2 | Pure-aether O(Omega^4) `B4 / k_{4,B} / k_4` across all 10 `scan v2` cases (`r_resp = 200 R` and converged `800 R`) | Independent SymPy action derivation (`code/derive_b4_v2.py`) + `seg/fd` solver (`code/b4_solve.py`) at fixed central enthalpy `Hc` | Compared against **unrounded** `o4_route3` targets (`o4_aeonly_xcheck3.jsonl`, highest `refine` available): at `r_resp = 200 R, rout10 = 3200 R`, relative differences span `-0.086%` to `+0.046%`; at converged `r_resp = 800 R, rout10 = 12800 R, NR = 3000`, relative differences span `-0.101%` to `+0.216%` (`b1` cases shift `+0.161%..+0.170%` from `200 R` to `800 R`, reflecting finite-`r_resp` truncation at `200 R`; larger-`c14` cases shift `-0.015%..-0.037%`). On SLy 1.4 `b1`, `400 R -> 800 R` shifts `k_{4,B}` by `-0.00067%` (`820.534 -> 820.529 km^2`). `c14 = 0` null test cancels 7 decades | PASS (both 200 R and converged 800 R reported transparently in `tables/o4_scan_v2_comparison.csv`) |
| H3 | Fixed central enthalpy `Hc` vs fixed gravitational mass `M`, and `678` diagnosis | All `k_4 = B_4/B_2 - J_3/I` values use fixed `Hc`, matching `o4_route3` and `scan v2` | `SLy b2` mass curve (`1.386 / 1.400 / 1.414 M_sun`, `dB2/dM = -2.296e-5 km^2`) rules out fixed-`M` mismatch for `k_{4,B} = 678` on `SLy_1.4_b1`; fixed-`M` shifts (`dHc = -92.39`, `dB4 = +1.032e-6 km^5`, `dJ3 = -3.33e4 km^5`) are recorded separately | PASS (documented) |
| H4 | Circularity at `w = 0, O(Omega^2)` and `O(Omega^4)` (consistent with E3, F6, F6') | Meridional aether components `(p0, p2, q2)` from `code/derive_circ.py`, `code/check_circ.py`, `code/circ_solve.py`, `code/circ_fe.py` | Linear meridional source is identically `0.000e+00` at both `(0,2)` and `(0,4)` (`logs/circ.log`); FE quadratic spectrum at `(0,2)` is strictly positive definite on SLy 1.4 `b1` and `yagi3` (`logs/circ_fe.log`), proving `p0 = p2 = q2 = 0` uniquely with zero `B2` shift. Untested: other EOS/stars, radial-gauge changes, and `(0,4)` FE quadratic spectrum | PASS at O(Omega^2) on SLy 1.4 `b1`/`yagi3`; OPEN for other EOS & O(Omega^4) quadratic spectrum |
| H5 | Coupled `(1,1)` aether response fields (`D`; `Pp, Qq, Kk`) vanish at `O(w^2 Omega^2)` | Live SymPy symbolic differentiation and angular integration of `derivation/b2v2_psi{0,90}.pkl` and scalar `j = sqrt(-g)((eps+P)gamma^2 - P)` | Executed live with real `assert`s in `code/check_response_11_symbolic.py` (invoked by `code/coupled_o2_verify.py` and `code/verify_package.py`): all linear derivatives integrate identically to `0` | PASS (exact live SymPy proof) |
| H6 | Coupled `O(Omega^2)` non-perturbative in `x/c_i` (SLy 1.4 `b1`, `x = 3.73965680325e-6`) | `x/c_1 ~ O(1)`, so first-order-in-`x` uncoupled expansion is inapplicable | Fixed-grid kink-aligned Hermite-Simpson solver (`code/coupled_o2_verify.py`): `alpha2hat = 9.53857e-7` at `(3200 R, 1000 R)` and `9.53740e-7` at `(12800 R, 3200 R)` (`+0.024%` vs `r3` `9.5351e-7`; `1/rout10` Richardson `9.5370e-7`, `+0.020%`). Second `2n+1` form (`chi02`) agrees to `1.1e-6` on `S22` and `2.8e-7` on `alpha2hat`. `NR = 1500 -> 3000` shifts `alpha2hat` by `-1.3e-6` | PASS |
| H7 | Yukawa screening (`lambda = 1.01e14 m = 1.01e11 km`, updates A4) | Micro-action lower bound `lambda >= 1.01e14 m` | Live numerical check in `code/coupled_o2_verify.py` (`lam_yuk = 1.01e11 km` vs `inf`): relative shift `-2.76e-11` in `alpha2hat` | PASS |
| H8 | Coupled (TAL-on, non-perturbative in `x/c_i`) `O(Omega^4)` `B4 / k4` | Not yet implemented in this independent second code | — | OPEN GAP (pure-aether `O(Omega^4)` + coupled `O(Omega^2)` verified; coupled `O(Omega^4)` remains open) |
| H9 | Code independence | `o4_route3` source code was never read or executed during derivation or solver implementation | Only published `scan v2` result JSONL files (`o4_aeonly_xcheck3.jsonl`) were read for target comparison | PRESERVED |
