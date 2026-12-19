# Joint Bayesian Multi-Channel Inference for TAL–Einstein–Aether Neutron-Star Observables Across Nuclear Equations of State
# Együttes bayesi többcsatornás kiértékelés a TAL–Einstein–aether neutroncsillag-megfigyelésekre nukleáris állapotegyenletek mentén

**Author / Szerző:** David Szabolcsi (Szabolcsi Dávid) — ORCID: [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)  
**Date / Dátum:** 2026-12-19  

---

## English Overview

This standalone bilingual archive provides a reproducible four-channel Bayesian inference of the coupled Time Attraction Law (TAL)–Einstein–aether neutron-star parameter space across nine modern smooth nuclear equations of state (`SLy4`, `APR`, `BSk20`, `BSk21`, `BSk22`, `BSk24`, `BSk25`, `BSk26`, `DD2`), plus Read et al. (2009) piecewise-polytrope baselines (`APR4_PP`, `MPA1_PP`):

1. **Channel 1 (Isolated MSPs):** Shao et al. (2013) `PSR B1937+21` ($641.93\,\mathrm{Hz}$, $|\hat{\alpha}_2| < 2.5\times 10^{-8}$) and `PSR J1744-1134` ($245.43\,\mathrm{Hz}$, $|\hat{\alpha}_2| < 1.5\times 10^{-8}$), evaluated both via per-object likelihoods with marginalized pulsar masses and under the combined universal-$\hat{\alpha}_2$ assumption ($1.6\times 10^{-9}$).
2. **Channel 2 (Binary Pulsar Dipolar Radiation):** `PSR J1738+0333` (Freire et al. 2012), `PSR J0348+0432` (Antoniadis et al. 2013), and the Double Pulsar `PSR J0737-3039A/B` (Kramer et al. 2021) using Yagi et al. (2014) Eqs. (114)–(116) on the $c_{13} = 0$ slice.
3. **Channel 3 (Nuclear EOS Weights):** First-principles GR TOV + Hinderer (2008) tidal deformability $\Lambda_{1.4}$ weighted by GW170817 ($\Lambda_{1.4} = 190^{+390}_{-120}$, 90% CI; Abbott et al. 2018) and `PSR J0740+6620` ($M = 2.08 \pm 0.07\,M_\odot$; Fonseca et al. 2021).
4. **Channel 4 (PPN, GW Speed & Stability):** GW170817/GRB 170817A ($|c_T - 1| < 10^{-15} \Rightarrow c_{13} = 0$), Solar-System $|\alpha_1| < 10^{-4}$, $|\alpha_2| < 2\times 10^{-9}$, and Einstein–aether no-ghost / no-Cherenkov priors ($0 \le c_{14} < 2$, $c_1 \ge c_{14}$, $c_2 > 0$).

### Reproduction (from a clean extraction, pure `numpy`/`scipy`/`matplotlib`)
```bash
sha256sum -c SHA256SUMS.txt
python3 code/compute_eos_tidal_and_sensitivities.py
python3 code/run_bayesian_mcmc.py
python3 code/independent_grid_quadrature.py
python3 code/make_figures.py
python3 code/generate_and_verify_reports.py
```

---

## Magyar összefoglaló

Ez az önálló, kétnyelvű archívum reprodukálható négycsatornás bayesi kiértékelést ad a csatolt Idővonzás Törvénye (TAL)–Einstein–aether neutroncsillag-paramétertérre kilenc modern sima nukleáris állapotegyenlet (`SLy4`, `APR`, `BSk20`, `BSk21`, `BSk22`, `BSk24`, `BSk25`, `BSk26`, `DD2`) mentén:
- 4 független láncos affin-invariáns MCMC mintavevő (mind a 14 konfiguráció $\max\hat{R} \le 1.0039 < 1.01$, $\min\mathrm{ESS} \ge 2691 > 2000$),
- független 5D determinisztikus Gauss–Legendre kvadratúra (mind a 95 kvantilis $< 2\%$-on belül egyezik, medián eltérés $0.29\%$) és 5D Sobol kvázi-Monte Carlo evidencia-ellenőrzés ($|\Delta\ln Z| \le 0.0011$).

---

## License / Licenc
© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.  
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
