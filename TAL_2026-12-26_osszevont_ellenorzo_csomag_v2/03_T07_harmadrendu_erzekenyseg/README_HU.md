# Harmadrendű adiabatikus csillagérzékenységek (TAL T07) és 2PN EIH / SPA gravitációshullám-fázis hatásvizsgálat

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  
**Dátum:** 2026. december 26.  
**Licenc:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## Tudományos áttekintés

Ez az önálló, tiszta kicsomagolásból reprodukálható vizsgálat közvetlenül a hitelesített SGR v3 v2 csillagválasz-peremértékfeladat-megoldóból (`tal_sgr_bvp_core.py`; kiinduló politróp benchmark: <https://doi.org/10.5281/zenodo.25645001>, koncepció DOI: <https://doi.org/10.5281/zenodo.22983681>) nyeri ki a **TAL `T07` harmadrendű adiabatikus csillagérzékenységi blokk** közvetlenül elérhető komponenseit, és pontosan továbbterjeszti azokat a 2PN Einstein–Infeld–Hoffmann (EIH) konzervatív energiába ($\Delta e_4$), a 2PN Kepler-sugárba ($\Delta\rho_2$), a 2PN Stationary-Phase Approximation (SPA) degeneráció utáni maradékba ($\mathcal{R}_4^{(x)}$), valamint az LVK ($20\text{ Hz} \to f_{\rm ISCO}$) és ET/CE ($5\text{ Hz} \to f_{\rm ISCO}$) sávintegrált fáziseltolásokba ($\Delta\Psi$).

- **Közös csatolási benchmark:** $\alpha_Y = 4{,}6993913360149166 \times 10^{-5}$, $c_1 = 5{,}0 \times 10^{-6}$, $c_2 = 4{,}00103200026 \times 10^{-6}$, $c_{14} = 4{,}0 \times 10^{-6}$, $c_{13} = 0$.
- **Rögzített bariontömeg ($M_b = \mathrm{const.}$) melletti harmadrendű érzékenységek:**
  - Tiszta skalár harmadrendű érzékenység: $\beta'_A = (\partial^3 \ln m_A / \partial \phi_\infty^3)|_{M_b} = (\partial^2 \alpha_A / \partial \phi_\infty^2)|_{M_b}$ (5 pontos séma, $h = 0{,}16$ vs $h/2 = 0{,}08$, független 2. útvonalként $\partial^3 \ln m_0 / \partial \phi_\infty^3$ ellenőrzéssel).
  - Vegyes skalár–éter érzékenységek: $\kappa_A^{(\phi\phi\gamma)} = +(\partial^2 \sigma_A / \partial \phi_\infty^2)|_{M_b}$ és $\kappa_A^{(\phi\gamma\gamma)} = +(\partial \sigma_A^{(2)} / \partial \phi_\infty)|_{M_b}$ ($h = 2\times 10^{-5}$ vs $h/2 = 10^{-5}$, direkt és on-shell $\sigma_2$ változatokra).
  - Egyensúlyi tömegsorozati deriváltak $\phi_\infty = 0$ mentén ($\mathrm{d}\beta_A/\mathrm{d}\ln M$, $\mathrm{d}\kappa_A/\mathrm{d}\ln M$, $\mathrm{d}\alpha_A/\mathrm{d}\ln M$, $\mathrm{d}s_A/\mathrm{d}\ln M$; $h_M = 0{,}01$ vs $h_M/2 = 0{,}005$, 5 pontos Richardson-extrapolációval), szigorúan elkülönítve a rögzített $M_b$ melletti $\phi_\infty$-deriváltaktól.
- **Fizikai eredmény:** A 14 neutroncsillagon (2 publikált politróp + 4 realisztikus Read et al. 2009 nukleáris EOS: **SLy4**, **APR4**, **MPA1**, **H4**) és 11 kettős rendszeren a tiszta skalár $\beta'_A \sim 10^{-9}\text{--}10^{-8}$ járuléka elhanyagolható ($\Delta e_4^{(\beta')} \sim 2\times 10^{-18}\text{--}1{,}9\times 10^{-17}$). A vegyes diszformális–éter érzékenységek $\kappa_A^{(\phi\phi\gamma)} \approx +1{,}12\text{--}+1{,}36$ (a $\Delta e_4$ eltolódás ~78%-a) és $\kappa_{A,\mathrm{on}}^{(\phi\gamma\gamma)} \approx -2{,}22\text{--}-2{,}33\times 10^{-3}$ (~22%) meglepően EOS-univerzális **$\sim 1{,}19\%\text{--}1{,}25\%$**-os relatív eltolódást okoznak az $\mathcal{R}_4^{(x)}$ maradékon ($1{,}22\%\text{--}1{,}25\%$ a négy realisztikus $1{,}46+1{,}27\,M_\odot$ páron), ami GW170817-szerű párokon LVK sávban **$1{,}19\%\text{--}2{,}17\%$**, ET/CE sávban **$0{,}042\%\text{--}0{,}055\%$** relatív fáziseltolódást jelent.
- **Nyíltan megjelölt, még lezáratlan szektorok:** $\sigma_A^{(3)} = -(\partial^3 \ln m_A / \partial (\ln\gamma_A)^3)|_{M_b}$ (a `T07` blokk fennmaradó $\mathcal{O}(v^6)$ harmadrendű boost BVP komponense; egzakt lineáris érzékenysége $\partial\mathcal{R}_4^{(x)}/\partial\sigma_A^{(3)} = -\tfrac{5}{4} X_B^5/(1+\sigma_A)$ a JSON-ban rögzítve), `T08` ($\mathcal{O}(c_i)$ 2PN nemlineáris Einstein–éter 4D térfogati Fokker-integrálok, $\partial\mathcal{R}_4^{(x)}/\partial\Delta c_2 = -60$), `R08`–`R10` ($\partial\mathcal{R}_4^{(x)}/\partial\Delta f_{4,\mathrm{rad}} = -10$) és `D09`–`D10`.

## Ellenőrzési kapuk összefoglalása

| Kapu | Hatály | Igazolt eredmény |
|---|---|---|
| **G1** | Politróp SGR v3 v2 és 2PN SPA regresszió (`G2_hc0.25`, `G1p8_hc0.20`, 3 bináris) | PASS: csillagérzékenységek `max rel err < 2,84e-8`; SPA $\mathcal{R}_4^{(x)}$ `< 1e-9` |
| **G2** | Rögzített $M_b$ `T07` lépésfelezés (6 kanonikus + 14 csillag) | PASS: $\max|\Delta\beta'/\beta'| = 4{,}86\times 10^{-3}$, $\max|\Delta\kappa^{(\phi\phi\gamma)}/\kappa^{(\phi\phi\gamma)}| = 2{,}12\times 10^{-5}$, $\max|\Delta\kappa^{(\phi\gamma\gamma)}_{\mathrm{on}}/\kappa^{(\phi\gamma\gamma)}_{\mathrm{on}}| = 3{,}28\times 10^{-4}$ |
| **G3** | Egyensúlyi tömegsorozati lépésfelezés ($\phi_\infty=0$, 6 kanonikus + 14 csillag) | PASS: $\max|\Delta(\mathrm{d}\beta/\mathrm{d}\ln M)| = 3{,}07\times 10^{-3}$, $\max|\Delta(\mathrm{d}\kappa/\mathrm{d}\ln M)| = 3{,}48\times 10^{-4}$ |
| **G4** | Egzakt `T07` EIH + SPA továbbterjesztés (11 bináris, lineáris vs egzakt $\Delta e_4$, szimmetrikus zérus dipól) | PASS: $\max|\Delta e_4^{\mathrm{lin}} - \Delta e_4^{\mathrm{ex}}|/|\Delta e_4^{\mathrm{ex}}| = 1{,}28\times 10^{-9}$ |
| **G5** | Minden csillag (14/14) és bináris (11/11) véges és átment | PASS: 14/14 csillag, 11/11 bináris |
| **Mutációk** | Izolált scratch-könyvtáras audit (`M01`–`M07`) | 7/7 elutasítva nem nulla kilépési kóddal és friss `all_passed = False` JSON-nal |

## Tartalomjegyzék

- `tal_sgr_bvp_core.py` — SGR v3 v2 TOV, $\sigma_2$ BVP és kétutas $(\beta_A, \kappa_A)$ csillagérzékenység-megoldó.
- `tal_2pn_spa_core.py` — Zárt szektorú 2PN SPA fázis-összeállítás, $(M_c, \nu)$ degeneráció-audit és nyitott-blokk érzékenységek.
- `compute_tal_t07_sensitivities.py` — Fő `T07` harmadrendű érzékenység-megoldó, lépésfelezési ellenőrzés és 2PN EIH/SPA propagálás.
- `tal_t07_sensitivities_results.json` — Géppel olvasható eredményfájl mind a 14 csillagra, 11 binárisra és a nyitott-blokk érzékenységekre.
- `plot_t07_figure.py` — A 2 paneles `tal_t07_sensitivity_impact.png` ábra újrageneráló szkriptje a JSON alapján.
- `tal_t07_sensitivity_impact.png` — 2 paneles összefoglaló ábra a rögzített $M_b$ harmadrendű érzékenységekről és a relatív `T07` hatásról ($\mathcal{R}_4^{(x)}$, LVK, ET/CE).
- `run_t07_mutations.py` — Izolált scratch-könyvtáras mutációs tesztkeret (`M01`–`M07`).
- `TAL_T07_MUTATION_LOG_2026-12-26.txt` — A 7/7 mutációs audit igazolt naplója.
- `TAL_T07_HARMADRENDU_ERZEKENYSEG_JEGYZET_2026-12-26_HU.md` — Részletes magyar nyelvű levezetési és ellenőrzési jegyzet.
- `build_pdfs.py` — Reprodukálható XeLaTeX PDF-generáló szkript (EN + HU).
- `TAL_T07_Third_Order_Sensitivity_2026-12-26_EN.pdf` — Angol publikációs PDF (beágyazott ábrával és CC BY-NC 4.0 licenccel).
- `TAL_T07_Harmadrendu_Erzekenyseg_2026-12-26_HU.pdf` — Magyar publikációs PDF (beágyazott ábrával és CC BY-NC 4.0 licenccel).
- `README_EN.md`, `README_HU.md` — Kétnyelvű áttekintés és futtatási útmutató.
- `SHA256SUMS` — SHA-256 ellenőrzőösszeg-jegyzék az archívum minden fájljáról.

## Tiszta kicsomagolásos reprodukálás

Szükséges környezet: Python 3.10+ (`numpy`, `scipy`, `matplotlib`, valamint `xelatex` a PDF-ek újrafordításához).

```bash
sha256sum -c SHA256SUMS
python3 plot_t07_figure.py
python3 run_t07_mutations.py
# Mind a 14 csillag és 11 bináris újraszámítása (~10 perc 8 magon):
python3 compute_tal_t07_sensitivities.py
```
