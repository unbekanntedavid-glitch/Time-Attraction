# TAL T07 Harmadrendű Csillagérzékenységek és 2PN EIH / SPA Gravitációshullám-Fázis Hatásvizsgálat

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  
**Dátum:** 2026-12-26  
**Licenc:** CC BY-NC 4.0 International — © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)

---

## 1. Célkitűzés és egzakt definíciók

Ez az önálló modul közvetlenül a hitelesített SGR v3 v2 csillagválasz-BVP megoldóból (`tal_sgr_bvp_core.py`) számszerűsíti a korábban nyitott **TAL `T07` harmadrendű adiabatikus csillagérzékenységi blokk** közvetlenül elérhető komponenseit, és pontosan továbbterjeszti azokat a 2PN EIH konzervatív energiába ($\Delta e_4$), a 2PN Kepler-sugárba ($\Delta\rho_2$), a 2PN SPA degeneráció utáni maradékba ($R_4^{(x)}$), valamint az LVK ($20\text{ Hz} \to f_{\mathrm{ISCO}}$) és ET/CE ($5\text{ Hz} \to f_{\mathrm{ISCO}}$) sávintegrált fáziseltolódásokba ($\Delta\psi$).

A rögzített bariontömeg ($M_b = \mathrm{const.}$) melletti $\mathcal{O}(\varepsilon^6)$ világvonal-sorfejtésben (`tal_2pn_spa_core.py`, `build_worldline_2pn_expansion`):
$$\ln m_A(\phi_\infty, \ln\gamma_A) = \alpha_A \phi + \tfrac{1}{2}\beta_A \phi^2 + \tfrac{1}{6}\beta'_A \phi^3 - \sigma_A \ln\gamma_A + \tfrac{1}{2}\sigma_A^{(2)} (\ln\gamma_A)^2 - \tfrac{1}{6}\sigma_A^{(3)} (\ln\gamma_A)^3 - \kappa_A \phi\ln\gamma_A - \tfrac{1}{2}\kappa_A^{(\phi\phi\gamma)} \phi^2 \ln\gamma_A + \tfrac{1}{2}\kappa_A^{(\phi\gamma\gamma)} \phi (\ln\gamma_A)^2.$$

Ebből az egzakt, rögzített $M_b$ melletti harmadrendű érzékenységek:
1. **Tiszta skalár harmadrendű érzékenység:** $\beta'_A = \left.\frac{\partial^3 \ln m_A}{\partial \phi_\infty^3}\right|_{M_b} = \left.\frac{\partial^2 \alpha_A}{\partial \phi_\infty^2}\right|_{M_b}$ (5 pontos séma $h = 0{,}16$ és $h/2 = 0{,}08$ lépésfelezéssel, valamint független 2. útvonalként $\partial^3 \ln m_0 / \partial \phi_\infty^3$ ellenőrzéssel).
2. **Vegyes skalár–éter harmadrendű érzékenység ($\phi^2\ln\gamma$):** $\kappa_A^{(\phi\phi\gamma)} = -\left.\frac{\partial^3 \ln m_A}{\partial \phi_\infty^2 \partial \ln\gamma_A}\right|_{M_b} = +\left.\frac{\partial^2 \sigma_A}{\partial \phi_\infty^2}\right|_{M_b}$ ($h = 2\times 10^{-5}$ és $h/2 = 10^{-5}$, 5 pontos séma).
3. **Vegyes skalár–éter harmadrendű érzékenység ($\phi(\ln\gamma)^2$):** $\kappa_A^{(\phi\gamma\gamma)} = +\left.\frac{\partial^3 \ln m_A}{\partial \phi_\infty \partial (\ln\gamma_A)^2}\right|_{M_b} = +\left.\frac{\partial \sigma_A^{(2)}}{\partial \phi_\infty}\right|_{M_b}$ (mind a direkt $\sigma_{2,\mathrm{direct}}$, mind az on-shell $\sigma_{2,\mathrm{on\text{-}shell}}$ mennyiségre, $h = 2\times 10^{-5}$ vs $h/2 = 10^{-5}$ lépésfelezéssel és Richardson-extrapolációval).
4. **Egyensúlyi tömegsorozati deriváltak ($\phi_\infty = 0$ mentén, elkülönítve a rögzített $M_b$ deriváltaktól):** $\mathrm{d}\beta_A / \mathrm{d}\ln M$, $\mathrm{d}\kappa_A / \mathrm{d}\ln M$, $\mathrm{d}\alpha_A / \mathrm{d}\ln M$, $\mathrm{d}s_A / \mathrm{d}\ln M$ ($h_M = 0{,}01$ vs $h_M/2 = 0{,}005$, Richardson 5 pontos értékkel). Ezek az EOS menti tömegfüggést írják le, és nem azonosak a rögzített $M_b$ melletti $\phi_\infty$-deriváltakkal.

**Nyíltan megjelölt, még lezáratlan szektorok:**
- $\sigma_A^{(3)} = -\left.\frac{\partial^3 \ln m_A}{\partial (\ln\gamma_A)^3}\right|_{M_b}$ (a `T07` blokk egyetlen fennmaradó komponense, amely $\mathcal{O}(v^6)$ harmadrendű boost BVP megoldást igényel; egzakt lineáris érzékenysége $\partial R_4^{(x)} / \partial \sigma_A^{(3)} = -\frac{5}{4} X_B^5 / (1 + \sigma_A)$ megőrizve a JSON-ban).
- `T08` ($\mathcal{O}(c_i)$ 2PN nemlineáris Einstein–éter 4D térfogati Fokker-integrálok, $\partial R_4^{(x)}/\partial \Delta c_2 = -60$).
- `R08`–`R10` (1PN/2PN nem-dipól EA és diszformális hullámzóna-sugárzás, $\partial R_4^{(x)}/\partial \Delta f_{4,\mathrm{rad}} = -10$).
- `D09`–`D10` (1PN/2PN dipól EA és diszformális hullámzóna-sugárzás).

---

## 2. Ellenőrzési kapuk és lépésfelezési konvergencia

A fő futtatás (`compute_tal_t07_sensitivities.py`, `620,79 s`, üres `stderr`) mind az **5/5** kapun átment (`all_passed = True`):

| Kapu | Státusz | Fő metrika |
| --- | --- | --- |
| `G1`: Politróp SGR v3 v2 és 2PN SPA regresszió (`G2_hc0.25`, `G1p8_hc0.20`, 3 kettős) | **PASS** | `max rel err < 2,84e-8` (`alpha, sigma, sigma2, beta, kappa`) és `SPA R4 < 1e-8` |
| `G2`: Rögzített $M_b$ `T07` lépésfelezés (6 kanonikus + 14 összes csillag) | **PASS** | $\max |\Delta\beta'/\beta'| = 4{,}86\times 10^{-3}$, $\max |\Delta\kappa^{(\phi\phi\gamma)}/\kappa^{(\phi\phi\gamma)}| = 2{,}12\times 10^{-5}$, $\max |\Delta\kappa^{(\phi\gamma\gamma)}_{\mathrm{on}}/\kappa^{(\phi\gamma\gamma)}_{\mathrm{on}}| = 3{,}28\times 10^{-4}$ |
| `G3`: Egyensúlyi tömegsorozati lépésfelezés ($\phi_\infty = 0$, 6 kanonikus + 14 összes csillag) | **PASS** | $\max |\Delta(\mathrm{d}\beta/\mathrm{d}\ln M)| = 3{,}07\times 10^{-3}$, $\max |\Delta(\mathrm{d}\kappa/\mathrm{d}\ln M)| = 3{,}48\times 10^{-4}$ |
| `G4`: Egzakt `T07` EIH + SPA továbbterjesztés (11 kettős, lineáris vs egzakt $\Delta e_4$, szimmetrikus zérus dipól) | **PASS** | $\max |\Delta e_4^{\mathrm{lin}} - \Delta e_4^{\mathrm{ex}}| / |\Delta e_4^{\mathrm{ex}}| = 1{,}28\times 10^{-9}$ (`float64` kivonási határ) |
| `G5`: Minden csillag (`14/14`) és kettős (`11/11`) véges és átment | **PASS** | `14/14` csillag, `11/11` kettős |

---

## 3. Harmadrendű csillagérzékenységek és tömegderiváltak (6 kanonikus csillag, $h$ vs $h/2$ ellenőrizve)

Benchmark csatolások: $c_1 = 5\times 10^{-6}$, $c_2 = 4{,}00103200026\times 10^{-6}$, $c_{14} = 4\times 10^{-6}$, $c_{13} = 0$, $\alpha_Y = 4{,}699391336\times 10^{-5}$.

| Csillag | $M$ [$M_\odot$] | $R$ [km] | $\beta'_A$ (rögz. $M_b$) | $\kappa_A^{(\phi\phi\gamma)}$ (rögz. $M_b$) | $\kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)}$ (rögz. $M_b$) | $\mathrm{d}\beta_A / \mathrm{d}\ln M$ | $\mathrm{d}\kappa_A / \mathrm{d}\ln M$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `G2_hc0.25` | `0,9812` | `9,379` | `+2,4550e-8` | `+1,2576` | `-2,2538e-3` | `-9,4284e-6` | `-1,5621e-3` |
| `G1p8_hc0.20` | `1,0220` | `12,864` | `+2,2986e-8` | `+1,1247` | `-2,3275e-3` | `-8,6010e-6` | `-1,8999e-3` |
| `SLy4_M1.40` | `1,4000` | `11,706` | `+5,6979e-9` | `+1,3094` | `-2,2394e-3` | `-2,2134e-6` | `-8,6168e-4` |
| `APR4_M1.40` | `1,4000` | `11,320` | `+4,9212e-9` | `+1,3289` | `-2,2469e-3` | `-1,9171e-6` | `-7,9832e-4` |
| `MPA1_M1.40` | `1,4000` | `12,434` | `+3,4864e-9` | `+1,2562` | `-2,2192e-3` | `-1,3459e-6` | `-7,9088e-4` |
| `H4_M1.40` | `1,4000` | `13,952` | `+5,0192e-9` | `+1,1982` | `-2,2378e-3` | `-1,9020e-6` | `-9,0800e-4` |

*(A `1,27` és `1,46 M_☉` csillagok értékei mind a 4 realisztikus EOS-ra megtalálhatók a `tal_t07_sensitivities_results.json` fájlban.)*

---

## 4. A `T07` blokk kvantitatív hatása a 2PN EIH energiára és a 2PN SPA fázisra

A fizikai eredmény egyértelmű és meglepően EOS-univerzális:
- A tiszta skalár $\beta'_A \sim 10^{-9}\text{--}10^{-8}$ járuléka elhanyagolható ($\Delta e_4^{(\beta')} \sim +2\times 10^{-18}\text{--}+1{,}9\times 10^{-17}$).
- A domináns `T07` járulékot a diszformális–éter vegyes érzékenységek adják: $\kappa_A^{(\phi\phi\gamma)} \approx +1{,}12\text{--}+1{,}36$ ($\Delta e_4^{(\phi\phi\gamma)} \approx -4{,}1\text{--}-4{,}25\times 10^{-7}$, a $\Delta e_4$ eltolódás `~78%`-a) és $\kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)} \approx -2{,}22\text{--}-2{,}33\times 10^{-3}$ ($\Delta e_4^{(\phi\gamma\gamma)} \approx -1{,}12\text{--}-1{,}24\times 10^{-7}$, `~22%`).
- A konzervatív `30 * Delta e_4` (`~ -1,61e-5`) és a 2PN Kepler-sugár eltolódásból származó `-40 * Delta rho_2` (`~ +2,3e-6`) együttesen **`~1,19%–1,25%`-os relatív eltolódást** okoz a zárt szektorú $R_4^{(x)}$ maradékon. Ez tehát nem $\mathcal{O}(1)$ átrendeződés, hanem egy jól kontrollált, **százalékos (~1,2%-os) korrekció**, míg a `T08`, `R08`–`R10` és `D09`–`D10` 4D blokkok továbbra is nyitottak.

| Kettős rendszer | $\Delta e_4^{(\mathrm{T07})}$ | $R_4^{(\mathrm{closed})}$ | $\Delta R_4^{(\mathrm{T07,össz})}$ | $|\Delta R_4 / R_4^{(\mathrm{cl})}|$ | LVK $|\Delta\psi^{(\mathrm{T07})} / \Delta\psi^{(\mathrm{cl})}|$ | ET/CE $|\Delta\psi^{(\mathrm{T07})} / \Delta\psi^{(\mathrm{cl})}|$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `G2 + G2` | `-5,3639e-7` | `+1,1310e-3` | `-1,3786e-5` | `1,2190%` | `1,2190%` | `1,2190%` |
| `G2 + G1p8` | `-5,3989e-7` | `+1,1073e-3` | `-1,3798e-5` | `1,2461%` | `0,1742%` | `0,0103%` |
| `G1p8 + G1p8` | `-5,3307e-7` | `+1,1376e-3` | `-1,3511e-5` | `1,1877%` | `1,1877%` | `1,1877%` |
| `SLy4 1.46+1.27` | `-5,3973e-7` | `+1,1123e-3` | `-1,3873e-5` | `1,2472%` | `1,1905%` | `0,0420%` |
| `APR4 1.46+1.27` | `-5,3992e-7` | `+1,1112e-3` | `-1,3892e-5` | `1,2501%` | `1,5052%` | `0,0473%` |
| `MPA1 1.46+1.27` | `-5,4030e-7` | `+1,1218e-3` | `-1,3856e-5` | `1,2352%` | `2,1717%` | `0,0549%` |
| `H4 1.46+1.27` | `-5,3944e-7` | `+1,1234e-3` | `-1,3753e-5` | `1,2242%` | `1,4595%` | `0,0461%` |
| `SLy4 1.40+1.40` | `-5,3671e-7` | `+1,1265e-3` | `-1,3849e-5` | `1,2293%` | `1,2293%` | `1,2293%` |
| `APR4 1.40+1.40` | `-5,3684e-7` | `+1,1238e-3` | `-1,3860e-5` | `1,2333%` | `1,2333%` | `1,2333%` |
| `MPA1 1.40+1.40` | `-5,3611e-7` | `+1,1339e-3` | `-1,3808e-5` | `1,2178%` | `1,2178%` | `1,2178%` |
| `H4 1.40+1.40` | `-5,3514e-7` | `+1,1381e-3` | `-1,3717e-5` | `1,2053%` | `1,2053%` | `1,2053%` |

---

## 5. Izolált scratch-mutációs audit (`7/7` elutasítva)

A `run_t07_mutations.py` (`150,25 s`, napló: `TAL_T07_MUTATION_LOG_2026-12-26.txt`) mind a **7/7** független mutációt izolált `/tmp` könyvtárakban, nem nulla kilépési kóddal és friss `all_passed = False` JSON kimenettel elutasította:
- `M01_stencil_order_corrupt`: 5 pontos második derivált középsúly (`-30 -> -28`) → elutasítva (`bp_rel = 0,750`).
- `M02_betap_sign_flip`: $\beta'_A$ előjelváltás → elutasítva (`bp_rel = 2,000`).
- `M03_polytrope_regression_corrupt`: politróp $K$ (`100 -> 105`) → elutasítva (`G1` bukás).
- `M04_t07_kppg_spa_sign_flip`: $\kappa_A^{(\phi\phi\gamma)}$ előjelváltás az EIH/SPA propagálásban → elutasítva (`e4_rel = 1,601`).
- `M05_step_halving_gate_corrupt`: `+5%` torzítás a finom $\kappa_A^{(\phi\phi\gamma)}$ lépésen → elutasítva (`t07_ok = False`).
- `M06_mass_deriv_step_halving_corrupt`: finom tömeglépés nevezőjének torzítása (`2,0 -> 1,9`) → elutasítva (`mass_ok = False`).
- `M07_stale_passing_json_overwrite`: előre elhelyezett elavult `all_passed = True` JSON felülírása friss `all_passed = False` (`stale_marker = False`) kimenettel → elutasítva.

---

**Ábra:** `tal_t07_sensitivity_impact.png` (2 paneles áttekintés: (a) rögzített $M_b$ harmadrendű érzékenységek lépésfelezési jelölőkkel, (b) egzakt `T07` relatív eltolódás az $R_4^{(x)}$, LVK és ET/CE sávokban).  
**Licenc:** CC BY-NC 4.0 International — © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X).
