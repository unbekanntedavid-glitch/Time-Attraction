# TAL H-noV: pre-registered BepiColombo MORE PPN gamma prediction, revision r2 (2026-12-13, UTC)

Author: David Szabolcsi (ORCID: 0009-0005-6300-074X)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

Status: research computation, not peer reviewed. Nothing has been uploaded or published. This folder is prepared for the author's review. Hungarian version: README_HU.md.

## What changed from r1 to r2
r1 used a conditional Brans-Dicke placeholder for the strong-field cap, 1 - gamma <= 7.14e-06 (PSR J0337+1715, omega_BD > 140000, assuming Brans-Dicke-like neutron-star sensitivity). Step A (TAL neutron-star scalar sensitivity and joint 6-pulsar bound, same date) derived TAL's own neutron-star sensitivities for 6 equations of state (SLy, APR4, T1, T2, MPA1, H4) and combined 6 published systems (PSR J0337+1715, J0737-3039A/B, J1738+0333, J0348+0432, J2222-0137, J1909-3744). r2 replaces the placeholder with these derived caps. The sign prediction, the Cassini cap, the 4 outcomes, the citations and the validity limits are unchanged from r1; Outcome 1 now carries labels that refer to the 6-pulsar caps.

Honest status: r1 was prepared before the author knew any MORE gamma estimate; Step A and r2 were computed later on the same day, still before any published MORE gamma result is known to the author. The date is the preparation date; the binding public timestamp is the deposit date at the repository chosen by the author. Web searches on 2026-12-13 found no published MORE gamma estimate. Cruise-phase solar-conjunction tracking since 2021 exists in the MORE archive and is not accessible to the author; science operations start in April 2027 (ESA).

## Pre-registered prediction (r2)
- Sign: gamma < 1 strictly.
- Size, unconditional (Cassini 2 sigma): 0 < 1 - gamma <= 2.5e-05 (alpha_Y <= 1.5708159619944213e-04).
- Size, TAL 6-pulsar standard (Delta chi^2 = 2.71): 0 < 1 - gamma <= 7.48e-06 (all 6 EOS, weakest H4); 6.88e-06 without H4. EOS span 5.62e-06 (APR4) to 7.48e-06 (H4).
- Size, TAL 6-pulsar conservative (C3.84, robust upper ceiling): 0 < 1 - gamma <= 1.28e-05; 1.18e-05 without H4.
- Exact map: alpha_0 = -sqrt(alpha_Y/(4 pi)), beta_0 = 0, zeta = alpha_Y/(4 pi + alpha_Y), 1 - gamma = 2 zeta, lambda = c/sqrt(alpha_Y G rho).

| cap | EOS | 1 - gamma <= | alpha_Y <= | omega_BD >= | ratio to r1 placeholder |
|---|---|---|---|---|---|
| Cassini 2 sigma (unconditional) | -- | 2.500e-05 | 1.571e-04 | 4.000e+04 | 3.500 |
| r1 placeholder (conditional Brans-Dicke) | -- | 7.143e-06 | 4.488e-05 | 1.400e+05 | 1.000 |
| 6-pulsar standard, dchi2=2.71, all 6 EOS | H4 | 7.479e-06 | 4.699e-05 | 1.337e+05 | 1.047 |
| 6-pulsar standard, dchi2=2.71, without H4 | T2 | 6.877e-06 | 4.321e-05 | 1.454e+05 | 0.963 |
| 6-pulsar standard, dchi2=3.84, all 6 EOS | H4 | 9.410e-06 | 5.912e-05 | 1.063e+05 | 1.317 |
| 6-pulsar standard, dchi2=3.84, without H4 | T2 | 8.661e-06 | 5.442e-05 | 1.155e+05 | 1.213 |
| 6-pulsar conservative C3.84, all 6 EOS | H4 | 1.278e-05 | 8.028e-05 | 7.827e+04 | 1.789 |
| 6-pulsar conservative C3.84, without H4 | T2 | 1.181e-05 | 7.421e-05 | 8.466e+04 | 1.654 |

The standard cap is 1.047 times the r1 placeholder (0.963 without H4): the derivation confirms the placeholder in size and replaces it with TAL's own strong-field calculation. The standard cap benefits from the favourable sign of the J0337+1715 measurement; the conservative cap (1.28e-05, 1.789 times the placeholder) gives no credit for it and is the robust upper ceiling.

## Decision protocol (d = 1 - gamma-hat; inclusive boundaries; first published MORE result governs)
1. 3 sigma_gamma <= d <= 2.5e-5: positive support for the H-noV sign and range; a necessary consistency pass only, because gamma < 1 is shared with massless Brans-Dicke theories. Labels: (a) d <= 7.48e-06: pulsar-compatible; (b) between the standard and the conservative cap 1.28e-05; (c) above the conservative cap: in tension with the Step A bound.
2. gamma-hat - 1 >= 3 sigma_gamma: wrong-sign falsification of the attractive long-range scalar H-noV branch.
3. |gamma-hat - 1| < 3 sigma_gamma: null result; limit alpha_Y <= 4 pi b/(2 - b), b = (1 - gamma-hat) + 2 sigma_gamma.
4. d >= 3 sigma_gamma and d > 2.5e-5: right sign but above the Cassini cap; no TAL claim.

| key | sigma_gamma | S/N Cassini | S/N cons (all) | S/N cons (no H4) | S/N std (all) | S/N std (no H4) |
|---|---|---|---|---|---|---|
| DMC20 | 1.0e-06 | 25.00 | 12.78 | 11.81 | 7.48 | 6.88 |
| I21 | 1.2e-06 | 20.83 | 10.65 | 9.84 | 6.23 | 5.73 |
| M02 | 2.0e-06 | 12.50 | 6.39 | 5.91 | 3.74 | 3.44 |
| I17a | 2.5e-06 | 10.00 | 5.11 | 4.72 | 2.99 | 2.75 |
| dS21 lo | 6.0e-06 | 4.17 | 2.13 | 1.97 | 1.25 | 1.15 |
| I17b | 6.2e-06 | 4.03 | 2.06 | 1.91 | 1.21 | 1.11 |
| dS21 hi | 1.3e-05 | 1.92 | 0.98 | 0.91 | 0.58 | 0.53 |

S/N = cap on 1 - gamma divided by sigma_gamma, for the published simulated MORE sigma_gamma values (DMC20 De Marchi & Cascioli 2020; I21 Iess et al. 2021; M02 Milani et al. 2002; I17a/I17b Imperi & Iess 2017; dS21 di Stefano et al. 2021).

| medium | rho [kg/m^3] | lambda_min Cassini [m] | lambda_min 6-pulsar std [m] | lambda_min 6-pulsar cons [m] |
|---|---|---|---|---|
| earth_mean | 5.513e+03 | 3.94e+13 | 7.21e+13 | 5.52e+13 |
| lab_granite | 2.700e+03 | 5.63e+13 | 1.03e+14 | 7.88e+13 |
| sun_mean | 1.410e+03 | 7.80e+13 | 1.43e+14 | 1.09e+14 |
| interplanetary_1AU | 8.363e-21 | 3.20e+25 | 5.85e+25 | 4.48e+25 |

## Files
- prereg_BepiColombo_r2_EN.pdf, prereg_BepiColombo_r2_HU.pdf (3 pages each) and their .tex sources
- bepicolombo_prereg_r2.py: deterministic computation, reads inputs/, writes the JSON and the figure; --check compares byte by byte
- bepicolombo_prereg_r2_numbers.json, fig_bepicolombo_prereg_r2.png
- build_docs_r2.py: writes the .tex files from the JSON and compiles the PDFs (pdflatex)
- build_texts_r2.py: writes this README, the Hungarian README, the metadata and the licence notice
- inputs/: unchanged Step A files tal_pulsar_numbers.json and pulsar_bounds_summary.csv, plus INPUT_SOURCES.txt (source paths, SHA-256, Step A ZIP SHA-256)
- LICENSE_NOTICE.txt, ZENODO_ACADEMIA_METADATA_EN_HU.txt, SHA256SUMS

## Verify
    sha256sum -c SHA256SUMS
    python3 bepicolombo_prereg_r2.py --check
    python3 build_docs_r2.py --no-pdf     # optional: regenerate the .tex sources
Needs python3 and matplotlib.

## Limits
- Conditional on the r2 operational long-range PPN assumption (exp(-phi) ~ 1, homogeneous density estimate). No present detection is claimed (Cassini is +0.91 sigma on the gamma > 1 side). TAL is not claimed to be true.
- The 6-pulsar caps inherit the Step A assumptions (Gaussian independent likelihoods, leading-order dipole formula, published GR-based masses, six EOSs, H4 kept as stiff extreme).
- gamma < 1 cannot separate TAL H-noV from a massless Brans-Dicke scalar with the same 1 - gamma.
- The MORE sigma_gamma values are published simulations, not measurements.
