# TAL Masszív skalár + $c_{13}=0$ Einstein–éter valós LVK/GWOSC audit (`TAL_massive_scalar_ea_real_gw_audit_2026-12-21`)

**Szerző:** Szabolcsi Dávid (ORCID: `0009-0005-6300-074X`)
**Dátum:** 2026-12-21
**Licenc:** Creative Commons Nevezd meg! – Ne add el! 4.0 Nemzetközi (`CC BY-NC 4.0`)
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

---

## Áttekintés

Önállóan futtatható, tiszta környezetben ellenőrzött nemlineáris elméleti és valós gravitációshullám-detektoradatos audit az Idővonzás Törvénye (TAL) $c_{13}=0$ Einstein–éter (EA) szektorához csatolt két masszív skalár jelöltről:

- **`F2A` jelölt:** Masszív kvadratikus Damour–Esposito-Farèse (DEF) spontán skalarizáció + $c_{13}=0$ EA ($lambda_phi = 5000,mathrm{km}$, $f_c = 19{,}09,mathrm{Hz}$, Detweiler BH-szuperradiancia-mentes ablak: $max e	ext{-folds} = 4{,}90 < 180$).
- **`F1` jelölt:** Masszív lineáris Brans–Dicke (BD) + $c_{13}=0$ EA ($lambda_phi = 5000,mathrm{km}$ földi és $lambda_phi = 5	imes 10^6,mathrm{km}$ LISA-ablak).

### Fő empirikus eredmények (valós nyilvános LVK/GWOSC adatok)
- **Eseményenkénti valós-strain profil-likelihood** 4096 Hz GWOSC straineken (`GW170817` H1+L1 SNR 32,32; `GW190425` L1 SNR 12,61; `GW230529_181500` L1 SNR 11,52): nincs masszív skalár eltérés ($maxDeltalnmathcal{L}=0{,}000$), éles 90% CL korlátok $f_c = 19{,}09,mathrm{Hz}$-nél: $|Deltaalpha|_{90%} = 0{,}0084$ (`GW170817`), $0{,}0151$ (`GW190425`), $0{,}0208$ (`GW230529`).
- **Az `F2A` éles empirikus szűrése:** alacsony spinű (LS) prior mellett **mind a 4/4 nukleáris EOS (`SLy4`, `BSk24`, `DD2`, `APR`) kizárja a $eta_0 = -4{,}55$ pontot** ($ln B_{m joint} in [-4{,}24,,-2{,}41]$, egyenletes EOS $ln B_u = -3{,}052 < -2{,}303$). Két tiszta, valós LIGO-adaton átment ablak marad nyitva:
  - **`F2A` $eta_0 in [-4{,}45,,-4{,}40]$:** $eta_0 = -4{,}40$-nél 4/4 EOS LS & HS ($ln B_u = -0{,}910$ / $-0{,}882$), $-4{,}45$-nél 3/4 LS & 4/4 HS ($ln B_u = -1{,}506$ / $-1{,}336$). 3. kapus profilozott SNR ($6{,}0+2{,}0,M_odot$ BH-NS, 300 Mpc): **33,07–99,39 (ET-D)** és **73,73–221,62 (CE2 40 km)**.
  - **`F1` $alpha_0^2 le 10^{-3}$:** mind a 3 LVK eseményen átmegy ($ln B_{m joint}^{m LS} = -0{,}516$ $5	imes 10^{-4}$-nél, $-1{,}451$ $10^{-3}$-nél; $alpha_0^2 ge 2	imes 10^{-3}$ kizárva $-4{,}129$-cel), Cassini, mind a 7 pulzár és szuperradiancia is tiszta. 3. kapus SNR: **15,10–30,21 (ET-D)**, **31,64–63,28 (CE2 40 km)** és **16 815–33 629 (LISA IMBH-NS)**.
- **Valós-zaj kontrollok és injekció-visszanyerés:** Off-source O3a L1 ($ln B = -0{,}725$) és O4a L1 ($ln B = +0{,}754$) hamis jel nélkül; valós O3a L1 zajba injektált jel ($|Deltaalpha|=0{,}150, f_c=19{,}09,mathrm{Hz}$, optimális SNR 20,0) egzaktul visszanyerve ($0{,}150 / 19{,}09,mathrm{Hz}$, $Deltalnmathcal{L}=+165{,}32, ln B=+158{,}14$).

---

## Csomagszerkezet

- `code/` — Önálló Python modulok (szigorúan relatív útvonalakkal): `eos_nuclear.py`, `common_physics.py`, `nonlinear_massive_tov.py`, `real_gw_massive_likelihood.py`, `fetch_real_gwdata.py`, `run_massive_gwdata.py`, `make_figures.py`, `verify_package.py`.
- `data/` — Hivatalos LALSuite EOS táblák (`data/lalsuite/`), detektor ASD táblák (`data/asd/`), EA BVP rács (`step1_general_alpha2_bvp.json`) és mind a 10 nyilvános LVK/GWOSC fájl SHA-256 jegyzéke (`data_manifest.json`).
- `results/` — Ellenőrzött `results_summary.json`, `cache_tov_curves.json`, `cache_strain_scans.json`.
- `figures/` — 300 DPI PNG és vektoros PDF ábrák (`fig1_*`, `fig2_*`).
- `docs/` — Kétnyelvű (EN + HU) LaTeX források és lefordított PDF jelentések.
- `SHA256SUMS.txt` — A csomag minden fájlját lefedő kriptográfiai SHA-256 jegyzék.

## Tiszta környezetes offline ellenőrzés

```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
```

Opcionális nyers LVK/GWOSC adat-újraletöltés (~1,4 GB, SHA-256 ellenőrzéssel) és minden részletre kiterjedő nyers-strain újrafuttatás:

```bash
python3 code/fetch_real_gwdata.py
python3 code/run_massive_gwdata.py
```
