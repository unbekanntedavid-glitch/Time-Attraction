# TAL Nuclear Equation-of-State Robustness Study (2026-12-19)

**Bilingual Reproducible Research Archive (English & Hungarian)**  
**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Date:** December 19, 2026  

---

## English Overview

This standalone archive extends both independent strong-field neutron-star verification branches of the Time Attraction Law (TAL) coupled to Einstein-aether gravity from Read et al. (2009) piecewise-polytrope (PP) equations of state to **nine smooth modern nuclear equations of state (EOSs)** spanning R_1.4 = 11.345-13.198 km and M_max = 2.048-2.419 M_sun:

- **7 unified analytical crust-core fits:** SLy4 (Haensel & Potekhin 2004), BSk20, BSk21 (Potekhin et al. 2013), BSk22, BSk24, BSk25, BSk26 (Pearson et al. 2018).
- **2 C^2-smooth tabulated models:** APR (LALSuite) and DD2 (CompOSE/LALSuite), interpolated with C^2-continuous cubic splines on a uniform dxi = 0.10 grid to ensure exact thermodynamic consistency of E2(H) = d^2 eps / dH^2.
- **4 Read2009 PP baselines:** SLy_PP, APR4_PP, H4_PP, MPA1_PP.

### Key Findings

1. **Stage 1 (EOS Validation):** All 9 modern nuclear EOSs satisfy M_max >= 2.048 M_sun and pass thermodynamic derivative checks (E1, E2 relative error 2.5e-8 to 3.6e-5). Six of nine are strictly causal (c_s^2 < 1) all the way to M_max.
2. **Stage 2 (Branch B — l=1 Stability & Route 2 Preferred-Frame Minimax):**
   - At 1.4 M_sun, l=1 dipole instability occurs at c2_crit = (3.15-6.11)e-7 across all 9 smooth nuclear EOSs (matching PP pairs to < 0.4%). At 2.0 M_sun, 7 of 9 EOSs exhibit a c2-independent instability. Setting k_T = 0 restores strict stability (0 negative modes on all 22 stars).
   - Route 2 multi-EOS minimax over 36 nuclear-EOS stars (1.2-2.0 M_sun) yields min_{c14} max |alpha2hat_2| = 6.51e-8 (**40.7x above** the Shao et al. 2013 95% CL bound 1.6e-9; identical 40.7x on the 6 strictly causal EOSs; **11.3x-33.9x** even on any single nuclear EOS).
3. **Stage 3 (Branch A — Coupled O(Omega^4) B2, B4, k4 & Smooth-vs-PP Discovery):**
   - All 9 smooth nuclear EOSs satisfy B4_delta = 0 identically and produce a strictly monotonic B4(R_1.4) = +1.145e-2 (APR) to +3.962e-2 (DD2) with |k4| in [149, 316] >> 1 (|k4| >= 100 across 1.27-2.0 M_sun).
   - Direct smooth-vs-PP comparison (SLy4 vs SLy_PP, APR vs APR4_PP) shows that Read2009 PP crust-core delta-shells artificially cancel B4_smooth by ~95%; smooth nuclear EOSs lift this cancellation and yield 12x-56x larger |B4|.
   - Admixture scans (a/b = 10-10^4) on smooth SLy4 and DD2 leave |k4| = 60-157 at a/b = 227 and |k4| >= 20 up to a/b = 10^4.

### Standalone Reproduction

All paths inside code/ are relative to the script directory. From an unpacked archive root:

    sha256sum -c SHA256SUMS.txt
    python3 code/validate_eos.py
    python3 code/make_figures.py
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 code/run_branch_b_nuclear.py
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 code/run_branch_a_nuclear.py

### Related Zenodo Records
- 10.5281/zenodo.25399912
- 10.5281/zenodo.25397166
- 10.5281/zenodo.25397294
- 10.5281/zenodo.23680546

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

---

## Magyar összefoglaló

Ez az önállóan futtatható archívum az Idővonzás-törvény (TAL) és az Einstein-aether gravitáció mindkét független erős terű neutroncsillag-ellenőrző ágát (B ág: l=1 stabilitás és 2. útvonalbeli alpha2hat_2 minimax; A ág: csatolt O(Omega^4) B2, B4, k4) kiterjeszti a Read és mtsai. (2009) darabos politrópokról **kilenc sima modern nukleáris állapotegyenletre** (SLy4, BSk20, BSk21, BSk22, BSk24, BSk25, BSk26, APR, DD2), négy Read2009 PP referencia ellenében.

Minden korábbi kizárás fennáll mind a kilenc sima nukleáris EOS-en:
- **B ág:** c2_crit = (3,15-6,11)e-7 (1,4 M_sun), 2,0 M_sun-nél 9-ből 7 EOS-en c2-független dipólinstabilitás; 2. útvonalbeli minimax 40,7x a Shao-korlát felett (egyetlen EOS-en belül is 11,3x-33,9x).
- **A ág:** B4_delta = 0 azonosan, szigorúan monoton B4(R_1.4) = +1,145e-2..+3,962e-2, |k4| = 149..316 >> 1; a Read2009 PP mesterséges kéreg-mag delta-héj kiejtődése sima EOS-eken megszűnik, így |B4| 12x-56x nagyobb; az admix keverési rácson is |k4| >= 20.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
