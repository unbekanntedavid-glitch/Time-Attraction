# 2PN Gravitational-Wave Inspiral Phase Derivation in the Joint Massless TAL + c_13 = 0 Einstein–Aether Model

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Date:** December 26, 2026  
**License:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

## Scientific Summary

Exact rational SymPy derivation (zero `Float` atoms across all symbolic expressions) of the circular-orbit two-body inspiral dynamics and Stationary-Phase Approximation (SPA) Fourier gravitational-wave phase up to 2PN order in the joint massless Brown/disformal Time Attraction Law (TAL) + `c_13 = 0` Einstein–aether (`m_phi = 0`, `G_Cav = 1`) model:

1. **Conservative 2PN Energy (`derive_and_verify_tal_2pn_eih.py`):** 47/47 exact rational symbolic gates, 8/8 isolated mutations (`T01`–`T08`). Verifies Euler–Lagrange Ostrogradsky reduction vs. contact-transformed canonical Hamiltonian + First Law of Binary Mechanics, all GR / ST / pure-EA / 1PN limits, and exact partial derivatives with respect to unclosed 3rd-order stellar sensitivities (`T07`) and nonlinear 2PN aether bulk Fokker integrals (`T08`).
2. **0PN–1PN Non-Dipole Radiative Flux (`derive_and_verify_tal_nondipole_flux.py`):** 57/57 exact rational symbolic gates, 10/10 isolated mutations (`R01`–`R10`). Verifies 3D multipole summation vs. Fourier harmonic expansion, `f_0^TAL`, `hat_f_2^TAL`, and 2PN orbital reduction `Delta_hat_f_4_orb^TAL`, keeping unclosed 1PN/2PN wave-zone blocks (`R08`–`R10`) explicit.
3. **2PN Dipole Radiation Sector (`derive_and_verify_tal_dipole_d4.py`):** 71/71 exact rational symbolic gates, 9/9 isolated mutations (`D01`–`D10`). Derives `d_2^TAL`, `d_{4,tot}^TAL = d_{4,pure}^TAL + Delta_d4_qd` (zero double counting with `f_0^TAL(q_bar)`), 1.5PN tail `d_5^TAL`, and regularized 2PN dipole `d_6^TAL`, with unclosed 1PN/2PN EA and disformal dipole blocks (`D09`–`D10`) parameterized explicitly.
4. **Unified 2PN SPA Phase Assembly (`derive_and_verify_tal_2pn_spa_phase.py`):** 43/43 exact rational symbolic gates, 10/10 isolated mutations (`P01`–`P10`). Verifies Route A vs. Route B SPA integration in QD and DD regimes, `(M_c, nu)` parameter absorption, exact rational Jacobian ratio `J_{4/2}(nu) = (16287 + 25914*nu)/1848`, open-parameter sensitivities, and conditional closed-sector LVK-band (`20 Hz -> f_ISCO`) phase shifts on the accepted SGR v3 v2 benchmark stars (`https://doi.org/10.5281/zenodo.25645001`, Concept DOI `https://doi.org/10.5281/zenodo.22983681`).

**Methodological note:** Two-route symbolic agreement across all four modules is a strong internal dynamical and algebraic consistency check, not an independent 4D nonlinear field-elimination proof. Because unclosed `O(c_i)` blocks (`T08`, `R08`, `R10`) carry large exact derivatives (`-60`, `~ -34.9`, `-10`), a single frequency-independent physical parameter correspondence is not determined from the currently derived PN coefficients.

## Reproduction from Clean Extraction

Requirements: Python 3.10+ with `sympy` installed.

```bash
# 1. Verify file integrity
sha256sum -c SHA256SUMS

# 2. Run all 4 exact rational solvers in dependency order (218/218 gates, 0 Float atoms)
python3 run_all_2pn_verifications.py

# 3. Also run all 4 isolated scratch-mutation suites (37/37 mutations rejected, package files untouched)
python3 run_all_2pn_verifications.py --with-mutations
```

## Contents

- `TAL_2PN_GW_Phase_Derivation_2026-12-26_EN.pdf` / `_EN.md` — English scientific derivation and provenance ledger
- `TAL_2PN_GW_Fazis_Levezetes_2026-12-26_HU.pdf` / `_HU.md` — Hungarian scientific derivation and provenance ledger
- `run_all_2pn_verifications.py` — Unified standalone verification runner (supports `--with-mutations`)
- `derive_and_verify_tal_*.py` (4 files) & `run_*_mutations.py` (4 files) — Exact rational SymPy solvers and isolated mutation suites
- `inputs/tal_sigma2_bvp_g03_sgr_results.json` — Read-only upstream SGR v3 v2 stellar-response input (`10.5281/zenodo.25645001`)
- `tal_*_results.json` (4 files) & `TAL_*_MUTATION_LOG_2026-12-26.txt` (4 files) — Verified outputs and mutation logs
- `build_pdfs.py` — Reproducible XeLaTeX PDF generator
- `SHA256SUMS` — SHA-256 manifest covering every file in the archive
