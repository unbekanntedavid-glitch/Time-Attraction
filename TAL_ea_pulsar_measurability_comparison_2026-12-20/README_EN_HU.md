# TAL_ea_pulsar_measurability_comparison_2026-12-20

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.  
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

---

## English Overview

Standalone, clean-room reproducible bilingual package for the **targeted pulsar measurability comparison and pre-registered held-out TAL identification** on the jointly allowed luminal-tensor Einstein–Aether sector ($c_{13}=0$). Reuses the verified coupled moving-star strong-field sensitivity BVP tables and 180-point 3D classification grid from Zenodo `10.5281/zenodo.25460122` (Concept DOI: `10.5281/zenodo.23680546`).

### Key Honest Scientific Verdict
- Across the entire jointly `ALLOWED` 5-pulsar + weak-field Solar System PPN 95% CL region, **no single pulsar channel reaches $3sigma$ separation from GR at current combined precision** (max single-channel SNR: J0337 = 1.32, J1738 = 0.51, J1012 = 0.25, J0348 Ant13 = 0.25, J0348 fresh CHIME + non-GR optical mass prior = 1.09).
- Evaluating all channels at the **exact same optimal jointly allowed point** ($c_{14}=1.824	imes 10^{-6}$, $s_1^2=1$, $alpha_2=0$, SLy4, $Deltachi^2=3.841$) gives max joint SNR = **1.45** (requiring $ge 2.07	imes$ total-error reduction for $3sigma$ and $ge 3.45	imes$ for $5sigma$ at the 95% CL edge). Because $c_{14}	o 0$ continuously recovers GR, **no guaranteed positive signal exists**.
- Saffer et al. (2025, *ApJL*, DOI `10.3847/2041-8213/adc25e`, `arXiv:2412.02850`) tighten J0348+0432 timing by $6.4	imes$ ($sigma_{m obs}=7.0,mathrm{fs,s^{-1}}$), but its GR-derived $1.806,M_odot$ mass is strictly excluded as an independent prior (fail-hard guard NC-5). Both J1012 ($sigma_{m astro}=6.07,mathrm{fs,s^{-1}}$) and fresh J0348 ($sigma_{m astro}=7.82,mathrm{fs,s^{-1}}$) are already systematics-limited.
- Pre-registered zero-leakage held-out protocols (P1 primary, P2 reverse, guarded by NC-6) specify exact quantitative out-of-sample predictions that distinguish TAL from generic Einstein–Aether.

### Quick Reproduction (Clean-Room)
```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
# Or re-run analysis + figures + verification:
python3 code/run_all.py
```

---

## Magyar összefoglaló

Önálló, tiszta kicsomagolásból futtatható kétnyelvű csomag a luminális tenzor Einstein–Aether / TAL-szektor ($c_{13}=0$) **célzott pulzár-mérhetőségi összevetéséhez és előre rögzített, mintán kívüli (held-out) TAL-azonosításához**, a `10.5281/zenodo.25460122` hitelesített BVP-érzékenységi tábláira és 180 pontos 3D rácsára építve (Koncepció DOI: `10.5281/zenodo.23680546`).

- A közösen `ALLOWED` 95% CL tartományon **egyetlen csatorna sem ér el ma $3sigma$-t** (max egyedi SNR: J0337 = 1,32; J1738 = 0,51; J1012 = 0,25; J0348 friss CHIME + nem-GR optikai prior = 1,09).
- Pontosan azonos optimális közös paraméterponton a maximális közös SNR = **1,45** (legalább $2{,}07	imes$ összhiba-csökkentés kell $3sigma$-hoz és $3{,}45	imes$ az $5sigma$-hoz a 95% CL határon; a $c_{14}	o 0$ GR-határ miatt garantált pozitív jel nem ígérhető).
- A J0348+0432 GR-ből származtatott $1{,}806,M_odot$ tömege szigorúan kizárva (NC-5 anti-cirkularitási őr); a J1012 és a friss J0348 asztrofizikai szisztematika-korlátos.
- Előre rögzített, szivárgásmentes held-out protokollok (P1, P2; NC-6 őr) adják meg a TAL-specifikus megkülönböztető előrejelzéseket.
