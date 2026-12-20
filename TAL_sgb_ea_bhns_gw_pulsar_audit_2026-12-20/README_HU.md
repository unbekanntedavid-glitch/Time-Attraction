# TAL Erős Terű BH–NS Gravitációs Hullámos és BH–Pulzár Audit — (a4) Jelölt: Eltolás-Szimmetrikus Lineáris sGB + c_13 = 0 EA

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
**Dátum:** 2026-12-20
**Licenc:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## Tartalom és módszertani sorrend
Ez az önállóan futtatható kétnyelvű kiadási csomag az **(a4) jelöltet** — az eltolás-szimmetrikus lineáris skalár–Gauss–Bonnet (sGB) gravitáció és a $c_{13}=0$ Einstein–éter (EA) elmélet kombinációját — vizsgálja szigorú sorrendben:

1. **0. szakasz — Tiszta-sGB ($c_i=0$) kontrollkapu:** Öt irodalmi hatás-konvenció (S_a4, S_LYG, S_Sanger, S_Kanti, S_dim) SymPy-összevetése, egzakt Schwarzschild skalárhaj-ODE ellenőrzés, egzakt Kerr-spin faktor $s_{\rm BH}(\chi)$, Yagi+2016 NS hajmentességi tétel ($d_{\rm NS}=0$), valamint a publikált Bayes-i 90% CL korlátok (GW200105, GW200115: Lyu+2022 PRD 105, 064001; O1–O3 kombinált: Perkins+2021 PRD 104, 024060 és Lyu+2022; GW230529_181500: Abac+2024, Sanger+2024 arXiv:2406.03568, Gao+2024 PRD 110, 044022).
2. **1. szakasz — Explicit 2D szelet, perturbatív Kerr-tartomány, közös log-likelihood és Első Döntési Kapu:** Valódi közös $\chi^2_{\rm joint}(\sqrt{\alpha_{\rm GB}}, c_{14}; s_1^2, \alpha_2, \mathrm{EOS})$ értékelés 4 nukleáris állapotegyenleten (SLy4, BSk24, DD2, APR), a szigorúan szétválasztott J0348 ágakon (L-Ant13, L-Fresh-Obs) és a data/step1_general_alpha2_bvp.json 16 pontos BVP-rácsán. A közösen túlélő $P_{\rm bench} = (\sqrt{\alpha_{\rm GB}} = 0{,}15\,\mathrm{km}, c_{14} = 2{,}0\times 10^{-7})$ pont ellenőrzése a $(c_{13}=0, s_1^2=1, \alpha_2=0)$ szeleten (Első Döntési Kapu: **IGEN**).
3. **2. szakasz — Megfigyelés-specifikus előrejelzések (szigorúan elkülönítve a Bayes-i poszterioroktól):**
   - Lokális Gauss-féle 7-paraméteres TaylorF2 Fisher-mátrix szigorúan a lineárisan belépő $\delta\hat{\varphi}_{-2}$ változóban (elkerülve a $\sqrt{\alpha_{\rm GB}}=0$ szinguláris Jacobi-mátrixot) aLIGO O5 (A+), ET-D és CE2-40km detektorokra ($d_L = 200$ és $500\,\mathrm{Mpc}$).
   - Hipotetikus SKA BH–pulzár időmérési előrejelzés ($5, 10\,\mathrm{év}$, $1\text{--}10\,\mu\mathrm{s}$ TOA, Shklovskii + galaktikus gyorsulás asztrofizikai zajküszöbbel).
4. **3. szakasz — 10 fail-hard negatív kontroll:** Automatikus ellenőrzés a code/sgb_ea_audit.py és code/verify_package.py szkriptekben.

## Tiszta környezetben való reprodukálás
~~~bash
sha256sum -c SHA256SUMS.txt
python3 code/sgb_ea_audit.py
python3 code/verify_package.py
~~~
