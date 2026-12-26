# Realistic Nuclear EOS Neutron-Star Grid (SLy4, APR4, MPA1, H4) and 2PN SPA Gravitational-Wave Phase in the Joint Massless TAL + $c_{13}=0$ Einstein–Aether Model

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Date:** December 26, 2026  
**License:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

## Scientific Overview

This standalone reproducible study extends the verified Time Attraction Law (TAL) SGR v3 v2 stellar-response boundary-value solver ($\sigma_2$ BVP and two-route $(\beta_A, \kappa_A)$ sensitivity extraction; upstream polytropic benchmark at <https://doi.org/10.5281/zenodo.25645001>, Concept DOI <https://doi.org/10.5281/zenodo.22983681>) and the unified 2PN Stationary-Phase Approximation (SPA) gravitational-wave phase assembly to four realistic nuclear Equations of State (**SLy4**, **APR4**, **MPA1**, **H4**) using the 7-segment (4-segment SLy crust + 3-segment high-density core) piecewise-polytropic parameterization of Read et al. (2009), *Phys. Rev. D* 79, 124032 (Tables II & III).

- **Common coupling benchmark:** $\alpha_Y = 4.6993913360149166 \times 10^{-5}$, $c_1 = 5.0 \times 10^{-6}$, $c_2 = 4.00103200026 \times 10^{-6}$, $c_{14} = 4.0 \times 10^{-6}$, $c_{13} = 0$.
- **Grid scope:** 24 realistic neutron stars across $M \in \{1.20, 1.27, 1.40, 1.46, 1.60, 1.80\}\,M_\odot$ (6 masses $\times$ 4 EOSs) and 12 binary configurations (3 per EOS: GW170817-like $1.46 + 1.27\,M_\odot$, symmetric $1.40 + 1.40\,M_\odot$, and high-asymmetry $1.80 + 1.20\,M_\odot$) evaluated in both LVK ($20\text{ Hz} \to f_{\rm ISCO}$) and ET/CE ($5\text{ Hz} \to f_{\rm ISCO}$) bands.
- **Strictly conditional 2PN SPA status:** Every 2PN SPA phase shift is strictly conditional on the closed sector. The unclosed 2PN bulk and wave-zone blocks (`T07`–`T08`, `R08`–`R10`, `D09`–`D10`) are set to zero and accompanied by their exact linear partial derivatives $\partial \mathcal{R}_4^{(x)} / \partial \Delta_{\rm open}$ for every binary. Accordingly, these phase shifts are not unconditional observational exclusions.
- **Causality note:** `SLy4`, `MPA1`, and `H4` remain strictly causal ($c_s^2 \le 1$) across the entire $1.20$–$1.80\,M_\odot$ grid; `APR4` is causal at $1.40\,M_\odot$ ($c_s^2 = 0.4877$) and across all 6 grid stars ($c_s^2(0) \le 0.707$), while its high-density Read et al. (2009) piecewise-polytropic segment exceeds $c_s^2 = 1$ near $M_{\max} = 2.1880\,M_\odot$ ($c_s^2(M_{\max}) = 1.3847$).

## Verification Gates Summary

| Gate | Scope | Verified Result |
|---|---|---|
| **Gate A** | Polytropic regression (`G2_hc0.25`, `G1p8_hc0.20`, 3 binaries) | Bit-exact star match (`max_rel_err = 0.00e+0 < 1e-10`); 2PN SPA match `< 3e-11` in $\mathcal{R}_4^{(x)}$ |
| **Gate B** | Read et al. (2009) thermodynamics & GR TOV (4 EOSs) | 4/4 continuous $p(\rho), \varepsilon(\rho), h(\rho)$ (jump `< 3e-14`), $c_s^2 > 0$, $M_{\max} > 2.0\,M_\odot$ |
| **Gate C** | 24 realistic neutron stars SGR v3 v2 BVP | 24/24 converged (`max |C_h2| = 2.59e-15 km`, `max fixed-M_b rel err = 1.41e-10`) |
| **Gate D** | Grid-doubling convergence ($N = 800 \to 1600$, $1.40\,M_\odot$) | 4/4 EOSs: `max |Delta sigma|/sigma < 3e-9`, `max |Delta sigma_2|/sigma_2 = 8.78e-5` |
| **Gate E** | 12 realistic binaries 2PN SPA (LVK & ET/CE) | 4/4 symmetric binaries exact zero dipole; GR decoupling limit $\mathcal{R}_4^{(x)} \to 0$ |
| **Mutations** | Isolated scratch-directory audit (`M01`–`M08`) | 8/8 rejected with non-zero exit code and fresh `all_passed = False` JSON |

## Contents

- `tal_sgr_bvp_core.py` — Core SGR v3 v2 TOV, $\sigma_2$ BVP, and two-route $(\beta_A, \kappa_A)$ sensitivity solver.
- `tal_2pn_spa_core.py` — Closed-sector 2PN SPA phase assembly, $(M_c, \nu)$ degeneracy audit, and open-block sensitivities.
- `solve_tal_realistic_eos_grid.py` — Main runner executing Gates A–E and writing `tal_realistic_eos_ns_grid_results.json`.
- `plot_realistic_eos_figures.py` — Generates `tal_eos_beta_kappa_vs_mass.png` and `tal_eos_2pn_spa_phase_bands.png`.
- `run_realistic_eos_mutations.py` — Isolated scratch-directory mutation suite (`M01`–`M08`) writing `TAL_REALISZTIKUS_EOS_MUTATION_LOG_2026-12-26.txt`.
- `build_pdfs.py` — Rebuilds both bilingual XeLaTeX PDFs from the verified JSON and mutation log.
- `tal_realistic_eos_ns_grid_results.json` — Full machine-readable verification output (Gates A–E, 24 stars, 12 binaries).
- `TAL_REALISZTIKUS_EOS_MUTATION_LOG_2026-12-26.txt` — Recorded 8/8 mutation rejection log.
- `tal_eos_beta_kappa_vs_mass.png` — $(\beta_A, \kappa_A)$ vs. neutron-star mass across SLy4, APR4, MPA1, H4 and polytropic benchmarks.
- `tal_eos_2pn_spa_phase_bands.png` — Conditional post-absorption 2PN SPA phase shifts in LVK and ET/CE bands.
- `TAL_Realistic_EOS_NS_Grid_2PN_SPA_2026-12-26_EN.pdf` — English scientific report (with embedded figures and CC BY-NC 4.0 license).
- `TAL_Realisztikus_EOS_NS_Racs_2PN_SPA_2026-12-26_HU.pdf` — Hungarian scientific report (with embedded figures and CC BY-NC 4.0 license).
- `TAL_REALISZTIKUS_EOS_NS_RACS_JEGYZET_2026-12-26_HU.md` — Hungarian Markdown scientific note.
- `README_EN.md`, `README_HU.md`, `SHA256SUMS` — Bilingual documentation and SHA-256 manifest.

## Reproducibility from a Clean Extraction

Requirements: Python 3.10+, `numpy`, `scipy`, `matplotlib` (and `xelatex` to rebuild PDFs).

```bash
sha256sum -c SHA256SUMS
python3 solve_tal_realistic_eos_grid.py
python3 plot_realistic_eos_figures.py
python3 run_realistic_eos_mutations.py
python3 build_pdfs.py
```
