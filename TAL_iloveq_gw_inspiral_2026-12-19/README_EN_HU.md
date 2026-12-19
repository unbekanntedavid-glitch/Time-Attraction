# Universal I–Love–Q Relations and Binary Neutron-Star Gravitational-Wave Inspiral Forecasts in the Time Attraction Law (TAL)

**Author / Szerző:** David Szabolcsi / Szabolcsi Dávid (ORCID: `0009-0005-6300-074X`)  
**Date / Dátum:** 2026-12-19  
**License / Licenc:**  
- © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.  
- © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

---

## English Overview

This self-contained, bilingual reproducible research package computes and independently verifies two first-principles strong-field gravitational-wave modules in the Time Attraction Law (TAL)–Einstein–aether neutron-star sector across four cold nuclear equations of state (`SLy4`, `BSk24`, `DD2`, `APR`):

1. **Module A — Universal I–Love–Q Relations ($\bar{I}$–$\Lambda$–$\bar{Q}$):**
   - Exact SymPy derivation (`code/derive_iloveq_and_gw.py`, 18/18 checks) of $O(\Omega)$ frame-dragging, static $\ell=2$ tidal, and $O(\Omega^2)$ Hartle–Thorne rotational quadrupole equations coupled self-consistently to luminal Einstein–aether ($c_{13}=0$, $\alpha_2=0$) and quadratic conformal scalar perturbations $\delta\phi_2$.
   - GR baseline matches Yagi & Yunes (2013) within `0.834%` ($\bar{I}(\Lambda)$), `0.579%` ($\bar{Q}(\Lambda)$), `0.485%` ($\bar{I}(\bar{Q})$), and Yagi & Yunes (2017) within `0.281%`/`0.441%`/`0.545%`.
   - Luminal aether ($c_{14}=0.10$) shifts $\bar{I}$ by `-3.62%` and $\bar{Q}$ by `+8.98%` at $\Lambda=300$ while preserving EOS universality (`<0.20%` scatter); spontaneous scalarization ($\beta_0=-5.0$, peak $|\alpha_A|\approx 0.408$) shifts in the opposite direction (`+1.70%..+1.87%` in $\bar{I}$, `-4.39%..-4.71%` in $\bar{Q}$).
2. **Module B — BNS GW Inspiral Phase ($\Delta\Psi(f)$) & 6-Parameter Fisher Forecasts:**
   - Live $O(V)$ boosted-star vector sensitivities $\hat{s}_A(M;\text{EOS})$ reproduce PSR J0737-3039A/B 95% CL bounds $c_{14} < 3.59\text{--}5.14\times 10^{-6}$.
   - Published GW170817 ($B \le 1.2\times 10^{-5}$, 90% CL, Abbott et al. 2019) yields $c_{14} < 2.31\text{--}3.42\times 10^{-2}$ and $|\Delta\alpha| < 0.0152$.
   - Single asymmetric 3G BNS ($1.60+1.20\,M_\odot$ at $100\text{ Mpc}$) reaches $c_{14} < 9.02\times 10^{-6}$ (ET-D) and $8.58\times 10^{-6}$ (CE).

### Quick Start (Standalone Reproduction & Verification)

```bash
sha256sum -c SHA256SUMS.txt
python3 verify_package.py
python3 run_all.py   # optional: re-runs all derivations, solvers, cross-checks, and figures
```

---

## Magyar összefoglaló

Ez az önállóan futtatható, kétnyelvű kutatási csomag első elvekből vezeti le, számolja ki és ellenőrzi független kettős megoldóval az Idővonzás Törvénye (TAL)--Einstein--Éter neutroncsillag-szektor két erőstérbeli gravitációshullám-modulját négy magfizikai állapotegyenleten (`SLy4`, `BSk24`, `DD2`, `APR`):

1. **A modul — Univerzális I--Love--Q relációk ($\bar{I}$--$\Lambda$--$\bar{Q}$):** 18/18 SymPy ellenőrzés; az ÁR kontrollteszt `<0,84%`-on belül egyezik Yagi & Yunes (2013) illesztéseivel; a fénysebességű éter ($c_{14}=0{,}10$) `-3,62%`-kal csökkenti $\bar{I}$-t és `+8,98%`-kal növeli $\bar{Q}$-t az EOS-univerzalitás megőrzésével (`<0,20%`); a spontán skalárizáció ($\beta_0=-5{,}0$, pontos csatolt $\delta\phi_2$) ellentétes irányba tolja el a görbéket (`+1,70%..+1,87%` $\bar{I}$-ben, `-4,39%..-4,71%` $\bar{Q}$-ban).
2. **B modul — BNS GW-inspirál fázis ($\Delta\Psi(f)$) és 6-paraméteres Fisher-előrejelzések:** A GW170817 korlát $c_{14} < 2{,}31\text{--}3{,}42\times 10^{-2}$ és $|\Delta\alpha| < 0{,}0152$ értéket ad; az ET-D és CE detektorok egyetlen $1{,}60+1{,}20\,M_\odot$ ($100\text{ Mpc}$) kettősből elérik a $c_{14} < 9{,}02\times 10^{-6}$ (ET-D) és $8{,}58\times 10^{-6}$ (CE) korlátot, a PSR J0737-3039A/B kettős pulzár (`3,59..5,14e-6`) $2{,}4$-szeresén belül.
