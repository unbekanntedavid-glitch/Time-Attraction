# Time Attraction Law (TAL) 2PN + T07 Gravitational-Wave Detectability Study (Matched-Filter & 4x4 Fisher-Matrix Projection)

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**License:** CC BY-NC 4.0 International — © 2026 David Szabolcsi (Commercial use only with the author's permission)  
**Date:** 2026-12-26

## Scientific Scope and Conditional Validity

This standalone numerical study evaluates the gravitational-wave distinguishability of the verified **TAL 2PN (+ `T07`) Stationary-Phase Approximation (SPA) phase** across four realistic piecewise-polytropic nuclear equations of state (`SLy4`, `APR4`, `MPA1`, `H4`), three binary neutron star configurations (`1.46 + 1.27 M_sun` GW170817-like, `1.40 + 1.40 M_sun` symmetric, `1.80 + 1.20 M_sun` asymmetric), and three interferometric detectors (`aLIGO Design` 4 km L-interferometer from 20 Hz, `Einstein Telescope ET-D` 10 km 3x60 deg triangle from 5 Hz, and `Cosmic Explorer CE` 40 km L-interferometer from 5 Hz).

- **Benchmark couplings:** $\alpha_Y = 4.6993913360149166 \times 10^{-5}$, $c_1 = 5.0 \times 10^{-6}$, $c_2 = 4.00103200026 \times 10^{-6}$, $c_{14} = 4.0 \times 10^{-6}$, $c_{13} = 0$.
- **Strict conditional scope:** Every signal-to-noise ratio ($\rho$), post-degeneracy orthogonal residual SNR ($\rho_\perp$) after Householder QR projection onto the 4x4 2PN-GR Fisher basis $(t_c, \phi_c, \ln\mathcal{M}_c, \nu)$, fitting-factor mismatch ($1 - \mathrm{FF}$), and $1\sigma$/$3\sigma$ distance horizon ($D_{1\sigma}, D_{3\sigma}$) is strictly conditional on the closed 2PN (+ `T07`) sector and the documented analytic detector noise spectral density (PSD) approximations.
- **Explicitly flagged open 2PN blocks:** Linear sensitivities of the unclosed 2PN sectors — `T07` $\mathcal{O}(v^6)$ $\sigma_A^{(3)}$, `T08` 4D Einstein–aether bulk Fokker integrals ($\Delta_{c2,\mathrm{ae}}$, $\Delta_{f2,T,\mathrm{ae}}$), `R08`–`R10` wave-zone radiation flux ($\Delta_{f4,\mathrm{rad}}$), and `D09`–`D10` dipole tail / near-zone terms — are propagated through the same 4x4 Fisher projection.

## Key Quantitative Findings (Closed 2PN + T07 Sector at 40 Mpc, $c_1 = 5 \times 10^{-6}$)

- **aLIGO Design (20 Hz–$f_{\mathrm{ISCO}}$):** Below the $1\sigma$ distinguishability threshold for all 12 EOS × binary cases ($\rho_\perp \le 1.29 \times 10^{-2}$ face-on, $D_{1\sigma,\mathrm{opt}} \le 0.52\,\mathrm{Mpc}$).
- **ET-D and CE on GW170817-like `1.46 + 1.27 M_sun`:** $\rho_\perp \approx 0.208$–$0.273$ sky-averaged ($D_{1\sigma,\mathrm{avg}} \approx 8.3$–$10.9\,\mathrm{Mpc}$) and $\rho_\perp \approx 0.520$–$0.683$ face-on ($D_{1\sigma,\mathrm{opt}} \approx 20.8$–$27.3\,\mathrm{Mpc}$).
- **ET-D and CE on asymmetric `1.80 + 1.20 M_sun`:** Exceeds $1\sigma$ sky-averaged ($\rho_\perp \approx 1.60$–$2.30$, $D_{1\sigma,\mathrm{avg}} \approx 64.0$–$91.9\,\mathrm{Mpc}$) and exceeds $3\sigma$ face-on ($\rho_\perp \approx 4.00$–$5.74$, $D_{1\sigma,\mathrm{opt}} \approx 160$–$230\,\mathrm{Mpc}$, $D_{3\sigma,\mathrm{opt}} \approx 53.3$–$76.6\,\mathrm{Mpc}$).
- **Symmetric `1.40 + 1.40 M_sun`:** Exact dipole cancellation yields $\rho_\perp \approx 8.4$–$9.1 \times 10^{-3}$ sky-averaged ($2.1$–$2.3 \times 10^{-2}$ face-on) in ET-D/CE ($D_{1\sigma,\mathrm{opt}} \approx 0.84$–$0.91\,\mathrm{Mpc}$).
- **Impact of `T07` third-order sensitivities:** Relative shift on $\rho_\perp$ is $+0.016\%$ to $+0.026\%$ in ET-D/CE and $+0.17\%$ to $+0.22\%$ in aLIGO for `1.46 + 1.27 M_sun`; $+0.50\%$ to $+0.64\%$ in ET-D/CE and $-1.62\%$ to $-2.07\%$ in aLIGO for `1.40 + 1.40 M_sun`.
- **Open-block systematic audit at $|\Delta\theta_{\mathrm{open}}| = 5 \times 10^{-6}$:** For asymmetric binaries in ET-D/CE, dipole dominance keeps $\mathcal{O}(c_i)$ open 2PN shifts at $0.05\%$–$0.53\%$; for symmetric `1.40 + 1.40 M_sun`, open 2PN terms shift $\rho_\perp$ by $13.8\%$–$16.5\%$ in ET-D/CE (and $\sim 104\%$ in aLIGO), keeping symmetric-binary forecasts conditional until `T08` and `R08`–`R10` are closed.
- **Verification:** `9/9` internal verification gates pass (`all_passed = True`, quadrature grid doubling $N=2000$ vs $N=4000$ agrees to $\le 1.03 \times 10^{-12}$); `8/8` isolated scratch-directory mutations (`M01`–`M08`) are rejected with exit code `1` and fresh `all_passed = False` JSON output.

## Files

- `compute_tal_fisher_detectability.py` — Main matched-filter and 4x4 QR-projected Fisher-matrix solver with 9 verification gates.
- `tal_fisher_detectability_results.json` — Machine-readable results across all 12 EOS × binary configurations, 3 detectors, `T07` propagation, and open-block sensitivities.
- `plot_fisher_detectability.py` — Reproducible script generating the 2-panel summary figure from JSON.
- `tal_fisher_detectability_bands.png` — 2-panel figure showing $\rho_\perp$ at 40 Mpc and $1\sigma$/$3\sigma$ distance horizons.
- `run_fisher_mutations.py` — Isolated scratch-directory mutation harness (`M01`–`M08`).
- `TAL_FISHER_MUTATION_LOG_2026-12-26.txt` — Verified log of the 8/8 mutation rejections.
- `TAL_FISHER_DETEKTALHATOSAG_2PN_JEGYZET_2026-12-26_HU.md` — Detailed Hungarian derivation and verification note.
- `inputs/tal_realistic_eos_ns_grid_results.json` — Read-only upstream realistic-EOS 2PN SPA dataset.
- `inputs/tal_t07_sensitivities_results.json` — Read-only upstream `T07` third-order sensitivity dataset.
- `build_pdfs.py` — Reproducible XeLaTeX PDF generator (EN + HU).
- `TAL_Fisher_GW_Detectability_2PN_2026-12-26_EN.pdf` — English research report PDF with embedded figure and CC BY-NC 4.0 license.
- `TAL_Fisher_GW_Detektalhatosag_2PN_2026-12-26_HU.pdf` — Hungarian research report PDF with embedded figure and CC BY-NC 4.0 license.
- `README_EN.md`, `README_HU.md` — Bilingual overview and reproduction instructions.
- `SHA256SUMS` — SHA-256 checksum manifest covering every file in the archive except itself.

## Clean-Extraction Reproduction

Required environment: Python 3.10+ (`numpy`, `scipy`, `matplotlib`, plus `xelatex` if recompiling the PDFs).

```bash
sha256sum -c SHA256SUMS
python3 compute_tal_fisher_detectability.py
python3 plot_fisher_detectability.py
python3 run_fisher_mutations.py
```
