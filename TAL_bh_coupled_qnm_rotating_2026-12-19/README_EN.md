# TAL–Einstein–Aether Slowly-Rotating Black Holes & Coupled 2×2 Axial QNMs

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

## Overview

This standalone reproducible package extends the vacuum TAL–Einstein–Aether black-hole study (DOI: 10.5281/zenodo.25430898, Concept DOI: 10.5281/zenodo.23680546) on the luminal alpha_2 = 0 slice (c_13 = 0, c_2 = c_14/(1 - 2*c_14), s_0^2 = c_T^2 = 1, s_1^2 = c_1/c_14 >= 1) in two essential directions:

1. **Slowly-rotating O(chi) black holes** (c_14 in [0, 0.45], s_1^2 in {1.0, 1.5, 2.0, 4.0}): exact frame-dragging Omega(r), aether twist Lambda(r), spin-1 horizon r_s1, prograde/retrograde O(chi) ISCO susceptibility dr_ISCO/dchi, Novikov–Thorne radiative efficiency susceptibility d(eta_NT)/dchi, and equatorial EHT shadow centroid shift dD_sh/dchi, verified with two independent BVP solvers (DOP853 superposition vs Lobatto IIIA collocation, max discrepancy < 6.7e-8; Kerr GR gate < 6.0e-10).
2. **Exact coupled 2×2 metric–aether axial (odd-parity) QNMs** (ell = 2, 3): derived directly from the quadratic 4D action via Cunningham–Price–Moncrief (CPM) elimination of (H_0, H_1) (12/12 SymPy checks) and solved with two independent numerical methods:
   - **Method 1 (Frequency Domain):** Exact compactified hyperboloidal Chebyshev spectral solver for s_1^2 = 1.0 (Leaver GR error < 5e-10) and frequency-domain PML Chebyshev spectral solver in horizon-penetrating aether time T for all s_1^2 in {1.0, 1.5, 2.0, 4.0}.
   - **Method 2 (Time Domain):** 1+1D RK4 PDE evolution + Matrix-Pencil ringdown extraction (energy-conserving staggered-flux tortoise solver at s_1^2 = 1.0; 4th-order FD + 6th-order Kreiss–Oliger Hamiltonian solver in aether time T for s_1^2 > 1.0).

## Key Physical Finding

At c_14 = 0.45, ell = 2:
- In the **decoupled-aether approximation** (10.5281/zenodo.25430898), delta(omega_R)/omega_R ~ +0.15% while delta(tau_220)/tau_220 ~ +4.00%.
- With **exact 2×2 metric–aether coupling**, strong kinetic mixing (~18% at the photon sphere) drives **mode level repulsion** between the gravitational-led and spin-1 aether-led modes:
  - s_1^2 = 1.0: delta(omega_R) = -3.686%, delta(tau_220) = +4.337% (aether-led mode pushed up to omega*M = 0.4778 - 0.0925i).
  - s_1^2 = 1.5: delta(omega_R) = -1.585%, delta(tau_220) = +3.417%.
  - s_1^2 = 2.0: delta(omega_R) = -0.953%, delta(tau_220) = +3.479%.
  - s_1^2 = 4.0: delta(omega_R) = -0.288%, delta(tau_220) = +3.671%.
- Thus, the +3.4% to +4.3% damping-time enhancement is robust across s_1^2, while delta(omega_R) acts as a direct ringdown discriminant of s_1^2 = c_1/c_14.

## Reproducibility & Clean-Unpack Verification

From any clean extraction of the archive:
```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
```
To recompute all results from scratch:
```bash
python3 code/derive_bh_rotating_coupled_axial.py
python3 code/solve_slow_rotation_bh.py
python3 code/solve_coupled_axial_qnm.py
python3 code/make_figures.py
```
