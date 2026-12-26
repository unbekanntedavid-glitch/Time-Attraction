# Third-Order Adiabatic Stellar Sensitivities (TAL T07) and 2PN EIH / SPA Gravitational-Wave Phase Impact

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Date:** December 26, 2026  
**License:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

## Scientific Overview

This standalone reproducible study directly extracts the accessible third-order adiabatic stellar sensitivities of the **TAL `T07` block** from the verified SGR v3 v2 stellar-response boundary-value solver (`tal_sgr_bvp_core.py`; upstream polytropic benchmark at <https://doi.org/10.5281/zenodo.25645001>, Concept DOI <https://doi.org/10.5281/zenodo.22983681>) and propagates them through the 2PN Einstein–Infeld–Hoffmann (EIH) conservative energy ($\Delta e_4$), 2PN Keplerian radius ($\Delta\rho_2$), 2PN Stationary-Phase Approximation (SPA) post-degeneracy residual ($\mathcal{R}_4^{(x)}$), and band-integrated phase shifts ($\Delta\Psi$) in LVK ($20\text{ Hz} \to f_{\rm ISCO}$) and ET/CE ($5\text{ Hz} \to f_{\rm ISCO}$).

- **Common coupling benchmark:** $\alpha_Y = 4.6993913360149166 \times 10^{-5}$, $c_1 = 5.0 \times 10^{-6}$, $c_2 = 4.00103200026 \times 10^{-6}$, $c_{14} = 4.0 \times 10^{-6}$, $c_{13} = 0$.
- **Fixed-baryon-mass ($M_b = \mathrm{const.}$) third-order sensitivities:**
  - Pure scalar third-order sensitivity $\beta'_A = (\partial^3 \ln m_A / \partial \phi_\infty^3)|_{M_b} = (\partial^2 \alpha_A / \partial \phi_\infty^2)|_{M_b}$ (5-point stencil, $h = 0.16$ vs $h/2 = 0.08$, plus independent route-2 check via $\partial^3 \ln m_0 / \partial \phi_\infty^3$).
  - Mixed scalar–aether sensitivities $\kappa_A^{(\phi\phi\gamma)} = +(\partial^2 \sigma_A / \partial \phi_\infty^2)|_{M_b}$ and $\kappa_A^{(\phi\gamma\gamma)} = +(\partial \sigma_A^{(2)} / \partial \phi_\infty)|_{M_b}$ ($h = 2\times 10^{-5}$ vs $h/2 = 10^{-5}$, direct and on-shell $\sigma_2$).
  - Equilibrium mass-sequence derivatives along $\phi_\infty = 0$ ($\mathrm{d}\beta_A/\mathrm{d}\ln M$, $\mathrm{d}\kappa_A/\mathrm{d}\ln M$, $\mathrm{d}\alpha_A/\mathrm{d}\ln M$, $\mathrm{d}s_A/\mathrm{d}\ln M$; $h_M = 0.01$ vs $h_M/2 = 0.005$ with 5-point Richardson extrapolation), kept strictly separate from fixed-$M_b$ $\phi_\infty$-derivatives.
- **Physical finding:** Across 14 neutron stars (2 published polytropes + 4 realistic Read et al. 2009 nuclear EOSs: **SLy4**, **APR4**, **MPA1**, **H4**) and 11 binaries, pure scalar $\beta'_A \sim 10^{-9}\text{--}10^{-8}$ contributes negligibly ($\Delta e_4^{(\beta')} \sim 2\times 10^{-18}\text{--}1.9\times 10^{-17}$). The mixed disformal–aether sensitivities $\kappa_A^{(\phi\phi\gamma)} \approx +1.12\text{--}+1.36$ (~78% of $\Delta e_4$) and $\kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)} \approx -2.22\text{--}-2.33\times 10^{-3}$ (~22% of $\Delta e_4$) produce a nearly EOS-universal **$\sim 1.19\%\text{--}1.25\%$** fractional shift on $\mathcal{R}_4^{(x)}$ ($1.22\%\text{--}1.25\%$ across the four realistic $1.46+1.27\,M_\odot$ binaries), translating to **$1.19\%\text{--}2.17\%$** in LVK and **$0.042\%\text{--}0.055\%$** in ET/CE for GW170817-like pairs.
- **Explicitly still open sectors:** $\sigma_A^{(3)} = -(\partial^3 \ln m_A / \partial (\ln\gamma_A)^3)|_{M_b}$ (the remaining $\mathcal{O}(v^6)$ 3rd-order boost BVP component of `T07`, exact linear sensitivity $\partial\mathcal{R}_4^{(x)}/\partial\sigma_A^{(3)} = -\tfrac{5}{4} X_B^5/(1+\sigma_A)$ tabulated in the JSON), `T08` ($\mathcal{O}(c_i)$ 2PN nonlinear Einstein–aether 4D bulk Fokker integrals, $\partial\mathcal{R}_4^{(x)}/\partial\Delta c_2 = -60$), `R08`–`R10` ($\partial\mathcal{R}_4^{(x)}/\partial\Delta f_{4,\mathrm{rad}} = -10$), and `D09`–`D10`.

## Verification Gates Summary

| Gate | Scope | Verified Result |
|---|---|---|
| **G1** | Polytropic SGR v3 v2 & 2PN SPA regression (`G2_hc0.25`, `G1p8_hc0.20`, 3 binaries) | PASS: star sensitivities `max rel err < 2.84e-8`; SPA $\mathcal{R}_4^{(x)}$ `< 1e-9` |
| **G2** | Fixed-$M_b$ `T07` step-halving (6 canonical + 14 stars) | PASS: $\max|\Delta\beta'/\beta'| = 4.86\times 10^{-3}$, $\max|\Delta\kappa^{(\phi\phi\gamma)}/\kappa^{(\phi\phi\gamma)}| = 2.12\times 10^{-5}$, $\max|\Delta\kappa^{(\phi\gamma\gamma)}_{\mathrm{on}}/\kappa^{(\phi\gamma\gamma)}_{\mathrm{on}}| = 3.28\times 10^{-4}$ |
| **G3** | Equilibrium mass-sequence step-halving ($\phi_\infty=0$, 6 canonical + 14 stars) | PASS: $\max|\Delta(\mathrm{d}\beta/\mathrm{d}\ln M)| = 3.07\times 10^{-3}$, $\max|\Delta(\mathrm{d}\kappa/\mathrm{d}\ln M)| = 3.48\times 10^{-4}$ |
| **G4** | Exact `T07` EIH + SPA propagation (11 binaries, linear vs exact $\Delta e_4$, symmetric zero dipole) | PASS: $\max|\Delta e_4^{\mathrm{lin}} - \Delta e_4^{\mathrm{ex}}|/|\Delta e_4^{\mathrm{ex}}| = 1.28\times 10^{-9}$ |
| **G5** | All stars (14/14) and binaries (11/11) finite and passed | PASS: 14/14 stars, 11/11 binaries |
| **Mutations** | Isolated scratch-directory audit (`M01`–`M07`) | 7/7 rejected with non-zero exit code and fresh `all_passed = False` JSON |

## Contents

- `tal_sgr_bvp_core.py` — Core SGR v3 v2 TOV, $\sigma_2$ BVP, and two-route $(\beta_A, \kappa_A)$ sensitivity solver.
- `tal_2pn_spa_core.py` — Closed-sector 2PN SPA phase assembly, $(M_c, \nu)$ degeneracy audit, and open-block sensitivities.
- `compute_tal_t07_sensitivities.py` — Main `T07` third-order sensitivity solver, step-halving verifier, and 2PN EIH/SPA propagator.
- `tal_t07_sensitivities_results.json` — Full machine-readable verification results for all 14 stars, 11 binaries, and open-block sensitivities.
- `plot_t07_figure.py` — Script regenerating the 2-panel summary figure `tal_t07_sensitivity_impact.png` from the JSON results.
- `tal_t07_sensitivity_impact.png` — 2-panel figure showing fixed-$M_b$ third-order sensitivities and relative `T07` impact across $\mathcal{R}_4^{(x)}$, LVK, and ET/CE.
- `run_t07_mutations.py` — Isolated scratch-directory mutation harness (`M01`–`M07`).
- `TAL_T07_MUTATION_LOG_2026-12-26.txt` — Verified output log of the 7/7 mutation audit.
- `TAL_T07_HARMADRENDU_ERZEKENYSEG_JEGYZET_2026-12-26_HU.md` — Detailed Hungarian technical derivation and verification note.
- `build_pdfs.py` — Reproducible XeLaTeX builder for the bilingual EN and HU PDFs.
- `TAL_T07_Third_Order_Sensitivity_2026-12-26_EN.pdf` — English publication PDF (with embedded figure and CC BY-NC 4.0 license).
- `TAL_T07_Harmadrendu_Erzekenyseg_2026-12-26_HU.pdf` — Hungarian publication PDF (with embedded figure and CC BY-NC 4.0 license).
- `README_EN.md`, `README_HU.md` — Bilingual overview and reproduction instructions.
- `SHA256SUMS` — SHA-256 manifest covering every file in this archive.

## Clean-Extraction Reproduction

Requires Python 3.10+ with `numpy`, `scipy`, and `matplotlib` (plus `xelatex` to rebuild the PDFs).

```bash
sha256sum -c SHA256SUMS
python3 plot_t07_figure.py
python3 run_t07_mutations.py
# Full 14-star + 11-binary recomputation (~10 min on 8 cores):
python3 compute_tal_t07_sensitivities.py
```
