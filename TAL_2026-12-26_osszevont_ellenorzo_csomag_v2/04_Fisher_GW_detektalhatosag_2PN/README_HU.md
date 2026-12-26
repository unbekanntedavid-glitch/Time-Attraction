# Idővonzás Törvénye (TAL) 2PN + T07 gravitációshullám-detektálhatósági tanulmány (illesztett szűrő és 4×4 Fisher-mátrix projekció)

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  
**Licenc:** CC BY-NC 4.0 International — © 2026 Szabolcsi Dávid (Kereskedelmi hasznosítás kizárólag a szerző engedélyével)  
**Dátum:** 2026-12-26

## Tudományos hatókör és feltételes érvényesség

Jelen önálló numerikus tanulmány a hitelesített **TAL 2PN (+ `T07`) SPA gravitációshullám-fázis** megkülönböztethetőségét vizsgálja négy realisztikus, szakaszonként politróp nukleáris állapotegyenleten (`SLy4`, `APR4`, `MPA1`, `H4`), három kettős neutroncsillag-konfiguráción (`1,46 + 1,27 M_☉` GW170817-szerű, `1,40 + 1,40 M_☉` szimmetrikus, `1,80 + 1,20 M_☉` aszimmetrikus) és három interferométeres detektoron (`aLIGO Design` 4 km-es L-interferométer 20 Hz-től, `Einstein Telescope ET-D` 10 km-es 3×60°-os háromszög 5 Hz-től, `Cosmic Explorer CE` 40 km-es L-interferométer 5 Hz-től).

- **Referenciakötések:** $\alpha_Y = 4{,}6993913360149166 \times 10^{-5}$, $c_1 = 5{,}0 \times 10^{-6}$, $c_2 = 4{,}00103200026 \times 10^{-6}$, $c_{14} = 4{,}0 \times 10^{-6}$, $c_{13} = 0$.
- **Szigorú feltételes hatókör:** Minden jel–zaj viszony ($\rho$), a 4×4-es 2PN-GR Fisher-bázisra $(t_c, \phi_c, \ln\mathcal{M}_c, \nu)$ végzett Householder-QR projekció utáni ortogonális maradék SNR ($\rho_\perp$), illesztési eltérés ($1 - \mathrm{FF}$) és $1\sigma$/$3\sigma$ távolsági horizont ($D_{1\sigma}, D_{3\sigma}$) szigorúan a zárt 2PN (+ `T07`) szektorra és a dokumentált analitikus detektor-zajsűrűség (PSD) közelítésekre vonatkozik.
- **Kifejezetten megjelölt nyitott 2PN blokkok:** A még lezáratlan 2PN szektorok — `T07` $\mathcal{O}(v^6)$ $\sigma_A^{(3)}$, `T08` 4D Einstein–éter térfogati Fokker-integrálok ($\Delta_{c2,\mathrm{ae}}$, $\Delta_{f2,T,\mathrm{ae}}$), `R08`–`R10` hullámzóna-fluxus ($\Delta_{f4,\mathrm{rad}}$), valamint `D09`–`D10` dipól-farok/közeltéri tagok — pontos lineáris érzékenységei ugyanezen a 4×4 Fisher-projekción futnak át.

## Fő kvantitatív eredmények (zárt 2PN + T07 szektor, 40 Mpc, $c_1 = 5 \times 10^{-6}$)

- **aLIGO Design (20 Hz–$f_{\mathrm{ISCO}}$):** Mind a 12 EOS × bináris konfiguráció mélyen az $1\sigma$ küszöb alatt marad ($\rho_\perp \le 1{,}29 \times 10^{-2}$ szembenézően, $D_{1\sigma,\mathrm{opt}} \le 0{,}52\,\mathrm{Mpc}$).
- **ET-D és CE a GW170817-szerű `1,46 + 1,27 M_☉` páron:** $\rho_\perp \approx 0{,}208$–$0{,}273$ égbolt-átlagolva ($D_{1\sigma,\mathrm{avg}} \approx 8{,}3$–$10{,}9\,\mathrm{Mpc}$) és $\rho_\perp \approx 0{,}520$–$0{,}683$ szembenézően ($D_{1\sigma,\mathrm{opt}} \approx 20{,}8$–$27{,}3\,\mathrm{Mpc}$).
- **ET-D és CE az aszimmetrikus `1,80 + 1,20 M_☉` páron:** Égbolt-átlagolva meghaladja az $1\sigma$ küszöböt ($\rho_\perp \approx 1{,}60$–$2{,}30$, $D_{1\sigma,\mathrm{avg}} \approx 64{,}0$–$91{,}9\,\mathrm{Mpc}$), szembenézően pedig meghaladja a $3\sigma$ küszöböt ($\rho_\perp \approx 4{,}00$–$5{,}74$, $D_{1\sigma,\mathrm{opt}} \approx 160$–$230\,\mathrm{Mpc}$, $D_{3\sigma,\mathrm{opt}} \approx 53{,}3$–$76{,}6\,\mathrm{Mpc}$).
- **Szimmetrikus `1,40 + 1,40 M_☉` pár:** Az egzakt dipól-kioltódás miatt ET-D/CE-ben $\rho_\perp \approx 8{,}4$–$9{,}1 \times 10^{-3}$ (égbolt-átlagolva) / $2{,}1$–$2{,}3 \times 10^{-2}$ (szembenézően), $D_{1\sigma,\mathrm{opt}} \approx 0{,}84$–$0{,}91\,\mathrm{Mpc}$.
- **A `T07` harmadrendű érzékenységek hatása:** A $\rho_\perp$ relatív eltolódása $+0{,}016\%$–$+0{,}026\%$ ET-D/CE-ben és $+0{,}17\%$–$+0{,}22\%$ aLIGO-ban az `1,46 + 1,27 M_☉` párra; $+0{,}50\%$–$+0{,}64\%$ ET-D/CE-ben és $-1{,}62\%$–$-2{,}07\%$ aLIGO-ban az `1,40 + 1,40 M_☉` párra.
- **Nyitott blokkok szisztematikus auditja $|\Delta\theta_{\mathrm{open}}| = 5 \times 10^{-6}$ mellett:** Aszimmetrikus pároknál ET-D/CE sávban a dipól-dominancia $0{,}05\%$–$0{,}53\%$ szinten tartja az $\mathcal{O}(c_i)$ nyitott 2PN hatást; a szimmetrikus `1,40 + 1,40 M_☉` párnál viszont $13{,}8\%$–$16{,}5\%$ (ET-D/CE) illetve $\sim 104\%$ (aLIGO) eltolódás léphet fel, így a szimmetrikus előrejelzés a `T08` és `R08`–`R10` blokkok lezárásáig feltételes marad.
- **Ellenőrzés:** `9/9` belső ellenőrzési kapu átment (`all_passed = True`, a kvadratúra $N=2000$ vs $N=4000$ rácsduplázási eltérése $\le 1{,}03 \times 10^{-12}$); `8/8` izolált scratch-mutáció (`M01`–`M08`) `1`-es kilépési kóddal és friss `all_passed = False` JSON-kimenettel elutasítva.

## Fájlok

- `compute_tal_fisher_detectability.py` — Fő illesztett szűrős és 4×4 QR-projektált Fisher-mátrix megoldó 9 ellenőrzési kapuval.
- `tal_fisher_detectability_results.json` — Géppel olvasható eredményfájl mind a 12 EOS × bináris rendszerre, 3 detektorra, `T07` propagálásra és nyitott-blokk érzékenységekre.
- `plot_fisher_detectability.py` — A 2 paneles összefoglaló ábra reprodukálható generáló szkriptje a JSON alapján.
- `tal_fisher_detectability_bands.png` — 2 paneles ábra a 40 Mpc-es $\rho_\perp$ értékekről és az $1\sigma$/$3\sigma$ távolsági horizontokról.
- `run_fisher_mutations.py` — Izolált scratch-könyvtáras mutációs tesztkeret (`M01`–`M08`).
- `TAL_FISHER_MUTATION_LOG_2026-12-26.txt` — A 8/8 mutációs elutasítás igazolt naplója.
- `TAL_FISHER_DETEKTALHATOSAG_2PN_JEGYZET_2026-12-26_HU.md` — Részletes magyar nyelvű módszertani és ellenőrzési jegyzet.
- `inputs/tal_realistic_eos_ns_grid_results.json` — Módosítás nélkül átmásolt bemeneti realisztikus EOS 2PN SPA adathalmaz.
- `inputs/tal_t07_sensitivities_results.json` — Módosítás nélkül átmásolt bemeneti `T07` harmadrendű érzékenységi adathalmaz.
- `build_pdfs.py` — Reprodukálható XeLaTeX PDF-generáló szkript (EN + HU).
- `TAL_Fisher_GW_Detectability_2PN_2026-12-26_EN.pdf` — Angol publikációs PDF (beágyazott ábrával és CC BY-NC 4.0 licenccel).
- `TAL_Fisher_GW_Detektalhatosag_2PN_2026-12-26_HU.pdf` — Magyar publikációs PDF (beágyazott ábrával és CC BY-NC 4.0 licenccel).
- `README_EN.md`, `README_HU.md` — Kétnyelvű áttekintés és reprodukálási útmutató.
- `SHA256SUMS` — SHA-256 ellenőrzőösszeg-jegyzék az archívum minden fájljáról saját magát kivéve.

## Tiszta kicsomagolásos reprodukálás

Szükséges környezet: Python 3.10+ (`numpy`, `scipy`, `matplotlib`, valamint `xelatex` a PDF-ek újrafordításához).

```bash
sha256sum -c SHA256SUMS
python3 compute_tal_fisher_detectability.py
python3 plot_fisher_detectability.py
python3 run_fisher_mutations.py
```
