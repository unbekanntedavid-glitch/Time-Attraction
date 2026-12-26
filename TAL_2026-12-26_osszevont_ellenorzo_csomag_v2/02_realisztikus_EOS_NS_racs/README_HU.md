# Realisztikus nukleáris állapotegyenlet (EOS) neutroncsillag-rács (SLy4, APR4, MPA1, H4) és 2PN SPA gravitációshullám-fázis a közös tömegtelen TAL + $c_{13}=0$ Einstein–éter modellben

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  
**Dátum:** 2026. december 26.  
**Licenc:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## Tudományos áttekintés

Ez az önálló, reprodukálható vizsgálat a hitelesített TAL SGR v3 v2 csillagválasz-peremértékfeladatot ($\sigma_2$ BVP és kétutas $(\beta_A, \kappa_A)$ érzékenység-kinyerés; kiinduló politróp benchmark: <https://doi.org/10.5281/zenodo.25645001>, koncepció DOI: <https://doi.org/10.5281/zenodo.22983681>) valamint az egységes 2PN stacionárius fázisú közelítésű (SPA) gravitációshullám-fázis összeállítást terjeszti ki négy realisztikus nukleáris állapotegyenletre (**SLy4**, **APR4**, **MPA1**, **H4**) a Read et al. (2009), *Phys. Rev. D* 79, 124032 (II. és III. táblázat) 7-szegmenses (4-szegmenses SLy kéreg + 3-szegmenses nagy sűrűségű mag) szakaszonként politróp paraméterezésével.

- **Közös csatolási benchmark:** $\alpha_Y = 4{,}6993913360149166 \times 10^{-5}$, $c_1 = 5{,}0 \times 10^{-6}$, $c_2 = 4{,}00103200026 \times 10^{-6}$, $c_{14} = 4{,}0 \times 10^{-6}$, $c_{13} = 0$.
- **Rács kiterjedése:** 24 realisztikus neutroncsillag az $M \in \{1{,}20;\, 1{,}27;\, 1{,}40;\, 1{,}46;\, 1{,}60;\, 1{,}80\}\,M_\odot$ tömegrácson (6 tömeg $\times$ 4 EOS) és 12 bináris konfiguráció (EOS-onként 3: GW170817-szerű $1{,}46 + 1{,}27\,M_\odot$, szimmetrikus $1{,}40 + 1{,}40\,M_\odot$ és nagy aszimmetriájú $1{,}80 + 1{,}20\,M_\odot$) LVK ($20\text{ Hz} \to f_{\rm ISCO}$) és ET/CE ($5\text{ Hz} \to f_{\rm ISCO}$) sávban.
- **Szigorúan feltételes 2PN SPA státusz:** minden 2PN SPA fáziseltolás szigorúan a lezárt szektorra feltételes. A még nyitott 2PN térfogati és hullámzónás blokkok (`T07`–`T08`, `R08`–`R10`, `D09`–`D10`) nullára vannak állítva, és minden binárisnál szerepelnek az egzakt lineáris parciális deriváltak ($\partial \mathcal{R}_4^{(x)} / \partial \Delta_{\rm open}$). A fáziseltolások ezért nem tekinthetők feltétel nélküli megfigyelési kizárásnak.
- **Oksági megjegyzés:** az `SLy4`, `MPA1` és `H4` minden $1{,}20$–$1{,}80\,M_\odot$ rácsbeli tömegen szigorúan oksági ($c_s^2 \le 1$); az `APR4` oksági $1{,}40\,M_\odot$-nál ($c_s^2 = 0{,}4877$) és mind a 6 rácsbeli csillagnál ($c_s^2(0) \le 0{,}707$), míg a nagy sűrűségű Read et al. (2009) szakaszonként politróp szegmens $M_{\max} = 2{,}1880\,M_\odot$ közelében átlépi a $c_s^2 = 1$ határt ($c_s^2(M_{\max}) = 1{,}3847$).

## Ellenőrzési kapuk összegzése

| Kapu | Hatókör | Igazolt eredmény |
|---|---|---|
| **A kapu** | Politróp regresszió (`G2_hc0.25`, `G1p8_hc0.20`, 3 bináris) | Bitpontos csillag-egyezés (`max_rel_err = 0.00e+0 < 1e-10`); 2PN SPA egyezés `< 3e-11` $\mathcal{R}_4^{(x)}$-ben |
| **B kapu** | Read et al. (2009) termodinamika és GR TOV (4 EOS) | 4/4 folytonos $p(\rho), \varepsilon(\rho), h(\rho)$ (ugrás `< 3e-14`), $c_s^2 > 0$, $M_{\max} > 2{,}0\,M_\odot$ |
| **C kapu** | 24 realisztikus neutroncsillag SGR v3 v2 BVP | 24/24 konvergált (`max |C_h2| = 2.59e-15 km`, `max fix-M_b rel. hiba = 1.41e-10`) |
| **D kapu** | Rácskettőzés ($N = 800 \to 1600$, $1{,}40\,M_\odot$) | 4/4 EOS: `max |Delta sigma|/sigma < 3e-9`, `max |Delta sigma_2|/sigma_2 = 8.78e-5` |
| **E kapu** | 12 realisztikus bináris 2PN SPA (LVK és ET/CE) | 4/4 szimmetrikus binárison egzakt nulla dipólus; GR lecsatolás $\mathcal{R}_4^{(x)} \to 0$ |
| **Mutációk** | Izolált ideiglenes könyvtáras audit (`M01`–`M08`) | 8/8 elutasítva nem nulla kilépési kóddal és friss `all_passed = False` JSON-nal |

## Tartalomjegyzék

- `tal_sgr_bvp_core.py` — SGR v3 v2 TOV, $\sigma_2$ BVP és kétutas $(\beta_A, \kappa_A)$ érzékenység-megoldó.
- `tal_2pn_spa_core.py` — Zárt szektorú 2PN SPA fázis-összeállítás, $(M_c, \nu)$ degeneráció-audit és nyitott-blokk érzékenységek.
- `solve_tal_realistic_eos_grid.py` — Fő futtatószkript (A–E kapuk), amely előállítja a `tal_realistic_eos_ns_grid_results.json` fájlt.
- `plot_realistic_eos_figures.py` — Elkészíti a `tal_eos_beta_kappa_vs_mass.png` és `tal_eos_2pn_spa_phase_bands.png` ábrákat.
- `run_realistic_eos_mutations.py` — Izolált scratch-mutációs tesztkészlet (`M01`–`M08`), kimenet: `TAL_REALISZTIKUS_EOS_MUTATION_LOG_2026-12-26.txt`.
- `build_pdfs.py` — Újrafordítja a kétnyelvű XeLaTeX PDF-eket az ellenőrzött JSON-ból és mutációs naplóból.
- `tal_realistic_eos_ns_grid_results.json` — Géppel olvasható ellenőrzési kimenet (A–E kapuk, 24 csillag, 12 bináris).
- `TAL_REALISZTIKUS_EOS_MUTATION_LOG_2026-12-26.txt` — Rögzített 8/8 mutáció-elutasítási napló.
- `tal_eos_beta_kappa_vs_mass.png` — $(\beta_A, \kappa_A)$ tömegfüggése SLy4, APR4, MPA1, H4 EOS-okon és politróp referenciapontokon.
- `tal_eos_2pn_spa_phase_bands.png` — Feltételes, degeneráció utáni 2PN SPA fáziseltolások LVK és ET/CE sávban.
- `TAL_Realistic_EOS_NS_Grid_2PN_SPA_2026-12-26_EN.pdf` — Angol nyelvű tudományos jelentés (beágyazott ábrákkal és CC BY-NC 4.0 licenccel).
- `TAL_Realisztikus_EOS_NS_Racs_2PN_SPA_2026-12-26_HU.pdf` — Magyar nyelvű tudományos jelentés (beágyazott ábrákkal és CC BY-NC 4.0 licenccel).
- `TAL_REALISZTIKUS_EOS_NS_RACS_JEGYZET_2026-12-26_HU.md` — Magyar nyelvű Markdown tudományos jegyzet.
- `README_EN.md`, `README_HU.md`, `SHA256SUMS` — Kétnyelvű dokumentáció és SHA-256 jegyzék.

## Újrafuttatás tiszta kicsomagolásból

Követelmények: Python 3.10+, `numpy`, `scipy`, `matplotlib` (PDF újrafordításhoz `xelatex`).

```bash
sha256sum -c SHA256SUMS
python3 solve_tal_realistic_eos_grid.py
python3 plot_realistic_eos_figures.py
python3 run_realistic_eos_mutations.py
python3 build_pdfs.py
```
