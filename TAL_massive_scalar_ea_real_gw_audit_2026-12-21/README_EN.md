# TAL Massive-Scalar + $c_{13}=0$ Einstein–Aether Real-LVK/GWOSC Audit (`TAL_massive_scalar_ea_real_gw_audit_2026-12-21`)

**Author:** David Szabolcsi (ORCID: `0009-0005-6300-074X`)
**Date:** 2026-12-21
**License:** Creative Commons Attribution-NonCommercial 4.0 International (`CC BY-NC 4.0`)
© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

---

## Overview

Standalone, clean-room verified nonlinear theoretical and real-detector gravitational-wave audit of two massive-scalar extensions coupled to the $c_{13}=0$ Einstein–Aether (EA) sector of the Time Attraction Law (TAL):

- **Candidate `F2A`:** Massive quadratic Damour–Esposito-Farèse (DEF) spontaneous scalarization + $c_{13}=0$ EA ($lambda_phi = 5000,mathrm{km}$, $f_c = 19.09,mathrm{Hz}$, Detweiler BH superradiance-free window $max e	ext{-folds} = 4.90 < 180$).
- **Candidate `F1`:** Massive linear Brans–Dicke (BD) + $c_{13}=0$ EA ($lambda_phi = 5000,mathrm{km}$ ground-based and $lambda_phi = 5	imes 10^6,mathrm{km}$ LISA window).

### Key Empirical Findings (Real Public LVK/GWOSC Data)
- **Per-event real-strain profile likelihoods** on 4096 Hz GWOSC strains (`GW170817` H1+L1 SNR 32.32, `GW190425` L1 SNR 12.61, `GW230529_181500` L1 SNR 11.52) yield zero massive-scalar excess ($maxDeltalnmathcal{L}=0.000$) and tight 90% CL dipole bounds at $f_c = 19.09,mathrm{Hz}$: $|Deltaalpha|_{90%} = 0.0084$ (`GW170817`), $0.0151$ (`GW190425`), and $0.0208$ (`GW230529`).
- **Sharp empirical filtering of `F2A`:** Under the low-spin (LS) prior, **all 4/4 nuclear EOSs (`SLy4`, `BSk24`, `DD2`, `APR`) exclude $eta_0 = -4.55$** ($ln B_{m joint} in [-4.24, -2.41]$, uniform-EOS $ln B_u = -3.052 < -2.303$). Two clean real-data-cleared windows survive all 4 gates:
  - **`F2A` $eta_0 in [-4.45, -4.40]$:** 4/4 EOS pass LS & HS at $eta_0 = -4.40$ ($ln B_u = -0.910$ LS / $-0.882$ HS), 3/4 LS & 4/4 HS at $eta_0 = -4.45$ ($ln B_u = -1.506$ LS / $-1.336$ HS). Gate-3 profiled distinguishability SNR for a $6.0+2.0,M_odot$ BH-NS at 300 Mpc reaches **33.07–99.39 (ET-D)** and **73.73–221.62 (CE2 40 km)**.
  - **`F1` $alpha_0^2 le 10^{-3}$:** Passes all 3 LVK events ($ln B_{m joint}^{m LS} = -0.516$ at $5	imes 10^{-4}$, $-1.451$ at $10^{-3}$; $alpha_0^2 ge 2	imes 10^{-3}$ excluded at $-4.129$), Cassini, all 7 pulsars, and BH superradiance. Gate-3 SNR reaches **15.10–30.21 (ET-D)**, **31.64–63.28 (CE2 40 km)**, and **16,815–33,629 (LISA IMBH-NS)**.
- **Real-noise negative controls & injection recovery:** Off-source O3a L1 ($ln B = -0.725$) and O4a L1 ($ln B = +0.754$) show no false detection; software injection into real O3a L1 noise ($|Deltaalpha|=0.150, f_c=19.09,mathrm{Hz}$, optimal SNR 20.0) is recovered exactly ($0.150 / 19.09,mathrm{Hz}$, $Deltalnmathcal{L}=+165.32, ln B=+158.14$).

---

## Package Structure

- `code/` — All standalone Python modules (strictly relative paths, no local machine paths):
  - `eos_nuclear.py`, `common_physics.py`, `nonlinear_massive_tov.py`, `real_gw_massive_likelihood.py`, `fetch_real_gwdata.py`, `run_massive_gwdata.py`, `make_figures.py`, `verify_package.py`
- `data/` — Bundled official LALSuite nuclear EOS tables (`data/lalsuite/`), official detector ASD tables (`data/asd/`), EA BVP grid (`step1_general_alpha2_bvp.json`), and SHA-256 manifest of all 10 public LVK/GWOSC files (`data_manifest.json`).
- `results/` — Exact verified `results_summary.json`, `cache_tov_curves.json`, and `cache_strain_scans.json`.
- `figures/` — 300 DPI PNG and vector PDF publication figures (`fig1_*`, `fig2_*`).
- `docs/` — Bilingual English & Hungarian LaTeX sources and compiled PDF reports.
- `SHA256SUMS.txt` — Cryptographic SHA-256 manifest covering every file in the package.

## Clean-Room Verification (Offline)

```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
```

To optionally re-download and SHA-256-verify all 10 public LVK/GWOSC HDF5/posterior files (~1.4 GB) and re-run raw-strain profiling from scratch:

```bash
python3 code/fetch_real_gwdata.py
python3 code/run_massive_gwdata.py
```
