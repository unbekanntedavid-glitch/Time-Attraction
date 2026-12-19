# Non-Perturbative 2D Rapidly Rotating Neutron Stars in Time Attraction Law (TAL)

**Author / Szerző:** Dávid Szabolcsi  
**Date / Dátum:** 2026-12-19  
**License / Licenc:** Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)

---

## English Overview

This standalone reproducibility archive provides the exact two-dimensional (2D), axisymmetric, non-perturbative-in-spin solver for the coupled scalar--Einstein-aether preferred-frame sector of Time Attraction Law (TAL) on relativistic rotating neutron-star backgrounds (SLy4, BSk24, DD2).

### Contents
- `code/eos_nuclear.py`, `code/eos_read2009.py`, `eos_data/`: Nuclear EOS models (SLy4, BSk24 piecewise polytropes; DD2 tabulated spline).
- `code/rotstar_2d.py`, `code/validate_rotstar_2d.py`: Exact 2D KEH/CST relativistic rotating neutron-star solver with 2D Poisson Green's function for zeta = alpha + nu and GRV2/GRV3 virial checks.
- `code/derive_2d_tal_aether.py`, `code/tal_2d_kernels.py`: SymPy ZAMO-tetrad derivation and CSE-optimized NumPy kernels for Sector 0 (U, chi0), Sector psi = 0 (V1, V2), and Sector psi = pi/2 (W1, W2, W3, P1) to all orders in Omega.
- `code/tal_aether_2d_solve.py`: 2D tensor-product GLL spectral-element solver supporting both spherical and LORENE-style C^2 surface-fitted coordinates.
- `code/run_2d_rapid_rotation.py`: Stage 2 production driver (1D--2D benchmark, constant-M and constant-M0 spin curves up to ~0.95 f_K, 642 Hz admix scan, null & convergence tests).
- `code/make_figures.py`: Generates all 4 figures (PNG + PDF) directly from `results/*.json`.
- `results/`: All Stage 1 and Stage 2 JSON and CSV datasets.
- `figures/`: Publication-grade figures (300 DPI PNG + vector PDF).
- `reports/`: Bilingual English and Hungarian LaTeX sources and compiled PDF reports.
- `SHA256SUMS.txt`: SHA-256 manifest covering every file in the archive.

### Standalone Reproduction
```bash
sha256sum -c SHA256SUMS.txt
python3 code/run_2d_rapid_rotation.py
python3 code/make_figures.py
```

---

## Magyar összefoglaló

Ez az önálló reprodukálhatósági csomag tartalmazza az Idővonzás Törvénye (TAL) csatolt skalár--Einstein-éter preferált-vonatkoztatási-rendszer szektorának egzakt 2D, tengelyszimmetrikus, forgásban nem-perturbatív megoldóját relativisztikus forgó neutroncsillag-háttereken (SLy4, BSk24, DD2).

### Önálló futtatás
```bash
sha256sum -c SHA256SUMS.txt
python3 code/run_2d_rapid_rotation.py
python3 code/make_figures.py
```

Minden megállapítás szigorúan a statikus orientációjú, kis csatolású (c_i, x << 1) tesztmező-szektorra feltételes; nem jelent általános fizikai TAL-kizárást, nem állít frekvenciafüggetlen Omega^4-es összeomlást, és nem zárja le a különálló, nyitott l = 1 csatolt dinamikai kérdést.
