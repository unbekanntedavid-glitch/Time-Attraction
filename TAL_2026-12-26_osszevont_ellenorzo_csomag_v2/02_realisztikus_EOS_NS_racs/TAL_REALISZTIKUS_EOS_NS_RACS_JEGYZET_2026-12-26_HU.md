# TAL Realisztikus Nukleáris Állapotegyenlet (EOS) Neutroncsillag-Rács és Egységes 2PN SPA Fázis-Előrejelzések

**Licenc:** CC BY-NC 4.0 International — © 2026 Dávid Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Dátum:** 2026-12-26  
**Hivatkozási alap:** TAL SGR v3 v2 csillagválasz BVP (`10.5281/zenodo.25645001`) + TAL egységes 2PN SPA fázis-összeállítás (`c_13 = 0` közös tömegtelen Brown/diszformális TAL + Einstein-éter modell)

---

## 1. Összefoglaló és módszertani elhatárolás

Jelen önálló modul a hitelesített TAL SGR v3 v2 csillagválasz (`sigma_2` BVP + `(beta_A, kappa_A)` kinyerés) és a zárt szektorú 2PN SPA gravitációshullám-fázis összeállítását terjeszti ki négy realisztikus nukleáris állapotegyenletre (**SLy4**, **APR4**, **MPA1**, **H4**) a **Read et al. (2009), Phys. Rev. D 79, 124032** (II. és III. táblázat) 7-szegmenses (4-szegmenses SLy kéreg + 3-szegmenses nagy sűrűségű mag) szakaszonként politróp paraméterezésével.

- **Közös csatolási benchmark:** `alpha_Y = 4.6993913360149166e-5`, `c_1 = 5.0e-6`, `c_2 = 4.00103200026e-6`, `c_14 = 4.0e-6`, `c_13 = 0`.
- **Szigorúan feltételes 2PN SPA státusz:** minden 2PN SPA fázis-előrejelzés kizárólag a lezárt szektorra vonatkozik. A még nyitott 2PN térfogati és hullámzónás blokkok (`T07`–`T08`, `R08`–`R10`, `D09`–`D10`) továbbra is nullára állított nyitott paraméterekként jelennek meg, egzakt lineáris érzékenységekkel együtt. Ennek következtében a fáziseltolások nem kezelhetők feltétel nélküli megfigyelési kizárásként.
- **Kapuk összegzése:**
  - **A kapu (politróp regresszió):** `Poly_Gamma2_K100` (`G2_hc0.25`) és `Poly_Gamma1p8_K30` (`G1p8_hc0.20`) bitpontos reprodukálása (`max_rel_err = 0.00e+0` < `1e-10`), valamint a 3 publikált politróp bináris 2PN SPA egyezése (`< 3e-11` relatív eltérés `R_4^{(x)}`-ben).
  - **B kapu (termodinamika és GR TOV):** 4/4 EOS folytonos `p(rho)`, `e(rho)`, `h(rho)` (ugrás `< 2e-14`), `c_s^2 > 0`, `M_max >= 2.0 M_sun`, és tankönyvi `R_{1.4}` értékek.
  - **C kapu (24 realisztikus csillag BVP):** `24/24` csillag konvergált (`max |C_h2| = 2.59e-15 km`, `max_fixed_Mb_rel_err = 1.41e-10`).
  - **D kapu (rácskettőzés `N=800 -> 1600`):** 4/4 EOS `1.40 M_sun` csillagán `max |Delta sigma|/sigma < 3e-9`, `max |Delta sigma_2|/sigma_2 = 8.78e-5`.
  - **E kapu (12 realisztikus bináris 2PN SPA):** 4/4 szimmetrikus (`1.40 + 1.40 M_sun`) binárison egzakt nulla dipólus (`Delta phi_{-2} = Delta phi_1 = 0`), GR lecsatolási határesetben `R_4^{(x)} -> 0`.
  - **Mutációs audit:** `8/8` izolált `/tmp` mutáció elutasítva (`TAL_REALISZTIKUS_EOS_MUTATION_LOG_2026-12-26.txt`).

---

## 2. Read et al. (2009) állapotegyenlet-paraméterezés, termodinamika és GR TOV ellenőrzés

A 4-szegmenses SLy kéreg (Read et al. 2009, II. táblázat) adiabatikus kitevői `Gamma_0..3 = (1.58425, 1.28733, 0.62223, 1.35692)`, politróp állandói `K_0..3 = (6.80110e-9, 1.06186e-6, 5.32697e1, 3.99874e-8)` (`c = 1` CGS egységekben), amelyet a mag első szegmenséhez a `rho_0` átmeneti sűrűségnél illesztünk, a mag elválasztó sűrűségei pedig `rho_1 = 10^{14.7} g/cm^3` és `rho_2 = 10^{15.0} g/cm^3`.

| EOS | `log10 p_1` | `Gamma_1` | `Gamma_2` | `Gamma_3` | `rho_0` [g/cm³] | max `|Delta p|/p` | `R_{1.4}` [km] | `M_max` [`M_sun`] | `c_s^2(1.4)` | `c_s^2(M_max)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SLy4 | 34.384 | 3.005 | 2.988 | 2.851 | 1.462e+14 | 1.50e-15 | 11.7061 | 2.0484 | 0.3988 | 0.9996 |
| APR4 | 34.269 | 2.83 | 3.445 | 3.348 | 1.512e+14 | 2.05e-15 | 11.3197 | 2.1880 | 0.4877 | 1.3847 |
| MPA1 | 34.495 | 3.446 | 3.572 | 2.887 | 1.678e+14 | 1.05e-14 | 12.4343 | 2.4564 | 0.4398 | 1.0941 |
| H4 | 34.669 | 2.909 | 2.246 | 2.144 | 8.878e+13 | 7.83e-16 | 13.9521 | 2.0139 | 0.2314 | 0.5156 |

**Oksági (`c_s^2 <= 1`) megjegyzés:** a vizsgált `1.20–1.80 M_sun` rácson mind a négy EOS (`SLy4`, `APR4`, `MPA1`, `H4`) minden csillaga szigorúan oksági (`c_s^2 <= 1`, az `APR4` EOS esetében `M = 1.80 M_sun` tömegnél `c_s^2 ≈ 0.707`). A Read et al. (2009) szakaszonként politróp paraméterezés ismert tulajdonsága, hogy szuperluminális hangsebesség (`c_s^2 > 1`) csak a legnagyobb tömegű `M_max` közeli magtartományban (`APR4`: `M_max = 2.188 M_sun`, `MPA1`: `M_max = 2.456 M_sun`) jelenik meg; ezt a JSON és az alábbi táblázat minden csillagnál nyíltan rögzíti.

---

## 3. Rácskettőzési konvergencia (`N = 800` vs. `2N = 1600`, `M = 1.40 M_sun`)

| EOS | `M` [`M_sun`] | Rács | `|Delta sigma|/sigma` | `|Delta L_4|/L_4` | `|Delta sigma_2|/sigma_2` | Státusz |
|---|---:|---|---:|---:|---:|---|
| SLy4 | 1.40 | 800 -> 1600 | 2.41e-9 | 6.20e-5 | 1.76e-5 | OK |
| APR4 | 1.40 | 800 -> 1600 | 2.33e-9 | 3.16e-4 | 8.78e-5 | OK |
| MPA1 | 1.40 | 800 -> 1600 | 2.64e-9 | 6.28e-5 | 1.90e-5 | OK |
| H4 | 1.40 | 800 -> 1600 | 2.96e-9 | 7.42e-6 | 2.40e-6 | OK |

A `sigma` együttható minden EOS-on `~2.5e-9` pontossággal stabil. A `L_4` és `sigma_2` rácskettőzési eltérése az `APR4` EOS-on azért `3.16e-4` / `8.78e-5` (szemben a `H4` `7.4e-6` / `2.4e-6` értékével), mert az `APR4` magjában a `rho_1 = 10^{14.7} g/cm^3` szegmenshatárnál jelentős `Gamma_1 = 2.830 -> Gamma_2 = 3.445` ugrás található, így a `c_s^2` lépcsője feletti egyenletes `ln r` Simpson-integrálás `O(1/N)` maradékot hagy (`< 0.01%` a `sigma_2` érzékenységre).

---

## 4. A 24 realisztikus neutroncsillag SGR v3 v2 csillagválasz-táblázata

| EOS | `M` [`M_sun`] | `R` [km] | `C` | `rho_c` [g/cm³] | `c_s^2(0)` | `alpha_A` | `sigma_A` | `L_4^{\mathrm{on-shell}}` | `sigma_2^{\mathrm{on-shell}}` | `beta_A` | `kappa_A` | `C_{h2}` [km] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SLy4 | 1.20 | 11.804 | 0.15012 | 7.855e+14 | 0.323 | -1.6668e-3 | 2.1288e-6 | 4.4432e-7 | -6.2636e-6 | -8.4291e-7 | 1.9537e-3 | 2.20e-16 |
| SLy4 | 1.27 | 11.775 | 0.15926 | 8.218e+14 | 0.348 | -1.6477e-3 | 2.2000e-6 | 4.5786e-7 | -6.3531e-6 | -9.2737e-7 | 1.9048e-3 | 2.85e-16 |
| SLy4 | 1.40 | 11.706 | 0.17660 | 8.944e+14 | 0.399 | -1.6097e-3 | 2.3269e-6 | 4.7706e-7 | -6.5000e-6 | -1.1112e-6 | 1.8208e-3 | 5.21e-16 |
| SLy4 | 1.46 | 11.666 | 0.18480 | 9.307e+14 | 0.425 | -1.5907e-3 | 2.3837e-6 | 4.8307e-7 | -6.5599e-6 | -1.2116e-6 | 1.7847e-3 | 6.22e-16 |
| SLy4 | 1.60 | 11.546 | 0.20462 | 1.027e+15 | 0.469 | -1.5420e-3 | 2.5127e-6 | 4.8965e-7 | -6.6834e-6 | -1.5049e-6 | 1.7059e-3 | 1.13e-15 |
| SLy4 | 1.80 | 11.267 | 0.23590 | 1.216e+15 | 0.587 | -1.4549e-3 | 2.6957e-6 | 4.7904e-7 | -6.8332e-6 | -2.2560e-6 | 1.6035e-3 | 2.59e-15 |
| APR4 | 1.20 | 11.342 | 0.15623 | 8.294e+14 | 0.398 | -1.6553e-3 | 2.1735e-6 | 4.3750e-7 | -6.3222e-6 | -8.4029e-7 | 1.9225e-3 | 2.39e-16 |
| APR4 | 1.27 | 11.337 | 0.16541 | 8.594e+14 | 0.428 | -1.6362e-3 | 2.2414e-6 | 4.5065e-7 | -6.4052e-6 | -9.1674e-7 | 1.8766e-3 | 3.39e-16 |
| APR4 | 1.40 | 11.320 | 0.18263 | 9.178e+14 | 0.488 | -1.5987e-3 | 2.3614e-6 | 4.6942e-7 | -6.5395e-6 | -1.0789e-6 | 1.7982e-3 | 5.43e-16 |
| APR4 | 1.46 | 11.306 | 0.19068 | 9.463e+14 | 0.518 | -1.5803e-3 | 2.4145e-6 | 4.7532e-7 | -6.5928e-6 | -1.1647e-6 | 1.7649e-3 | 7.06e-16 |
| APR4 | 1.60 | 11.259 | 0.20985 | 1.019e+15 | 0.577 | -1.5340e-3 | 2.5337e-6 | 4.8340e-7 | -6.7042e-6 | -1.4034e-6 | 1.6929e-3 | 1.24e-15 |
| APR4 | 1.80 | 11.130 | 0.23881 | 1.147e+15 | 0.707 | -1.4560e-3 | 2.6963e-6 | 4.7947e-7 | -6.8357e-6 | -1.9137e-6 | 1.6022e-3 | 2.59e-15 |
| MPA1 | 1.20 | 12.372 | 0.14322 | 6.233e+14 | 0.365 | -1.6863e-3 | 2.0518e-6 | 4.5592e-7 | -6.1620e-6 | -7.0608e-7 | 2.0074e-3 | 1.52e-16 |
| MPA1 | 1.27 | 12.397 | 0.15128 | 6.425e+14 | 0.390 | -1.6706e-3 | 2.1158e-6 | 4.7293e-7 | -6.2490e-6 | -7.6348e-7 | 1.9622e-3 | 2.18e-16 |
| MPA1 | 1.40 | 12.434 | 0.16626 | 6.790e+14 | 0.440 | -1.6401e-3 | 2.2287e-6 | 4.9974e-7 | -6.3913e-6 | -8.8059e-7 | 1.8849e-3 | 3.54e-16 |
| MPA1 | 1.46 | 12.448 | 0.17320 | 6.964e+14 | 0.464 | -1.6254e-3 | 2.2785e-6 | 5.0983e-7 | -6.4488e-6 | -9.4014e-7 | 1.8517e-3 | 4.31e-16 |
| MPA1 | 1.60 | 12.466 | 0.18952 | 7.386e+14 | 0.524 | -1.5893e-3 | 2.3898e-6 | 5.2852e-7 | -6.5691e-6 | -1.0962e-6 | 1.7801e-3 | 6.85e-16 |
| MPA1 | 1.80 | 12.458 | 0.21336 | 8.050e+14 | 0.623 | -1.5321e-3 | 2.5388e-6 | 5.4212e-7 | -6.7093e-6 | -1.3770e-6 | 1.6897e-3 | 1.43e-15 |
| H4 | 1.20 | 14.045 | 0.12616 | 4.968e+14 | 0.253 | -1.7149e-3 | 1.9228e-6 | 4.7001e-7 | -5.9677e-6 | -6.5935e-7 | 2.1017e-3 | 1.01e-16 |
| H4 | 1.27 | 14.021 | 0.13375 | 5.234e+14 | 0.207 | -1.7003e-3 | 1.9898e-6 | 4.8979e-7 | -6.0691e-6 | -7.2191e-7 | 2.0525e-3 | 1.38e-16 |
| H4 | 1.40 | 13.952 | 0.14817 | 5.825e+14 | 0.231 | -1.6711e-3 | 2.1115e-6 | 5.2105e-7 | -6.2395e-6 | -8.7406e-7 | 1.9659e-3 | 2.33e-16 |
| H4 | 1.46 | 13.905 | 0.15504 | 6.138e+14 | 0.244 | -1.6565e-3 | 2.1673e-6 | 5.3266e-7 | -6.3111e-6 | -9.6196e-7 | 1.9273e-3 | 2.94e-16 |
| H4 | 1.60 | 13.744 | 0.17190 | 7.004e+14 | 0.278 | -1.6183e-3 | 2.2982e-6 | 5.5215e-7 | -6.4661e-6 | -1.2320e-6 | 1.8400e-3 | 5.06e-16 |
| H4 | 1.80 | 13.326 | 0.19946 | 8.811e+14 | 0.344 | -1.5474e-3 | 2.4961e-6 | 5.5563e-7 | -6.6646e-6 | -1.9572e-6 | 1.7170e-3 | 1.27e-15 |

A `beta_A(M)` és `kappa_A(M)` tömeg- és EOS-függését a két publikált SGR v3 v2 politróp referenciaponttal együtt a `tal_eos_beta_kappa_vs_mass.png` ábra mutatja be. Látható, hogy a puhább EOS-ok (`APR4`, `SLy4`) kompaktabbak, így kisebb `kappa_A` és nagyobb abszolút értékű `|beta_A|` érzékenységet adnak, mint a merevebb `MPA1` és `H4` EOS-ok.

---

## 5. Egységes 2PN SPA fázis-előrejelzések 12 realisztikus binárison (LVK és ET/CE sáv, zárt szektorra feltételesen)

A degeneráció-audit (`kappa_{M_c}` és `nu_{\mathrm{obs}}` elnyelés) után fennmaradó zárt szektorú fáziseltolások (`Delta psi` radiánban, indukált 1.5PN nélkül: `-1PN + 0.5PN + 2PN R_4`, illetve indukált 1.5PN-nel együtt):

| EOS | Konfiguráció | `Delta phi_{-2}` | `Delta phi_2` | `Delta phi_4` | `R_4^{(x)}` (lin.) | `|R_4^{\mathrm{lin}} - R_4^{\mathrm{nl}}|` | LVK `Delta psi` (1.5PN nélkül) | LVK `Delta psi` (1.5PN-nel) | ET/CE `Delta psi` (1.5PN nélkül) | ET/CE `Delta psi` (1.5PN-nel) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SLy4 | GW170817_like_1.46+1.27 | -1.318e-9 | 8.816e-6 | 1.259e-3 | 1.1123e-3 | 7.48e-10 | 8.9233e-4 | -1.3182e-3 | 4.4614e-2 | 3.8854e-2 |
| SLy4 | Canonical_sym_1.40+1.40 | 0.000e+0 | 9.095e-6 | 1.277e-3 | 1.1265e-3 | 8.63e-10 | -8.4908e-4 | -3.0176e-3 | -1.4998e-3 | -7.1542e-3 |
| SLy4 | High_asym_1.80+1.20 | -1.296e-8 | 7.946e-6 | 1.085e-3 | 9.5161e-4 | 9.86e-10 | 1.3474e-2 | 1.1530e-2 | 3.7558e-1 | 3.7050e-1 |
| APR4 | GW170817_like_1.46+1.27 | -1.177e-9 | 8.959e-6 | 1.260e-3 | 1.1112e-3 | 8.56e-10 | 7.0673e-4 | -1.4908e-3 | 3.9685e-2 | 3.3958e-2 |
| APR4 | Canonical_sym_1.40+1.40 | 0.000e+0 | 9.216e-6 | 1.276e-3 | 1.1238e-3 | 9.68e-10 | -8.4703e-4 | -3.0015e-3 | -1.4962e-3 | -7.1139e-3 |
| APR4 | High_asym_1.80+1.20 | -1.107e-8 | 8.221e-6 | 1.106e-3 | 9.6994e-4 | 1.06e-9 | 1.1386e-2 | 9.4394e-3 | 3.2051e-1 | 3.1542e-1 |
| MPA1 | GW170817_like_1.46+1.27 | -1.018e-9 | 8.509e-6 | 1.266e-3 | 1.1218e-3 | 4.68e-10 | 4.8859e-4 | -1.7582e-3 | 3.4124e-2 | 2.8269e-2 |
| MPA1 | Canonical_sym_1.40+1.40 | 0.000e+0 | 8.747e-6 | 1.281e-3 | 1.1339e-3 | 5.66e-10 | -8.5461e-4 | -3.0606e-3 | -1.5096e-3 | -7.2618e-3 |
| MPA1 | High_asym_1.80+1.20 | -9.286e-9 | 7.883e-6 | 1.139e-3 | 1.0058e-3 | 6.97e-10 | 9.4022e-3 | 7.3945e-3 | 2.6862e-1 | 2.6338e-1 |
| H4 | GW170817_like_1.46+1.27 | -1.196e-9 | 8.063e-6 | 1.263e-3 | 1.1234e-3 | 1.27e-10 | 7.2160e-4 | -1.5589e-3 | 4.0322e-2 | 3.4379e-2 |
| H4 | Canonical_sym_1.40+1.40 | 0.000e+0 | 8.328e-6 | 1.281e-3 | 1.1381e-3 | 2.23e-10 | -8.5778e-4 | -3.1003e-3 | -1.5152e-3 | -7.3627e-3 |
| H4 | High_asym_1.80+1.20 | -1.272e-8 | 7.209e-6 | 1.100e-3 | 9.7457e-4 | 4.55e-10 | 1.3185e-2 | 1.1172e-2 | 3.6851e-1 | 3.6325e-1 |

**Fő fizikai megfigyelések (zárt szektorra feltételesen):**
1. **Szimmetrikus bináris (`1.40 + 1.40 M_sun`):** a dipólus-csatorna egzaktul eltűnik (`Delta phi_{-2} = Delta phi_1 = 0`), így csak a `2PN R_4^{(x)}` maradék (`-0.85 mrad` LVK-ban, `-1.50 mrad` ET/CE-ben 1.5PN nélkül) marad meg.
2. **GW170817-szerű aszimmetrikus bináris (`1.46 + 1.27 M_sun`):** a `-1PN` dipólus `x^{-7/2}` skálázása miatt az ET/CE sávban (`5 Hz -> f_{ISCO}`) a degeneráció utáni fáziseltolás **~50-szeresére nő** az LVK sávhoz képest: `+0.49 .. +0.89 mrad` (LVK) helyett **`+34.1 .. +44.6 mrad`** (ET/CE).
3. **Nagy aszimmetriájú bináris (`1.80 + 1.20 M_sun`):** LVK-ban `+9.4 .. +13.5 mrad`, míg ET/CE-ben **`+0.269 .. +0.376 rad`** adódik, ahol az EOS-függés (`MPA1` `0.269 rad` vs. `SLy4` `0.376 rad`) közel 40%-os különbséget mutat.

**Nyitott 2PN blokkok lineáris érzékenységei (példa: `SLy4 1.46 + 1.27 M_sun`):**
- `T07`–`T08`: `d R_4^{(x)} / d Delta_c2_ae_bulk = -60.000`, `d R_4^{(x)} / d sigma3_1 = -2.723e-2`
- `R08`–`R10`: `d R_4^{(x)} / d Delta_f2_T_ae_bulk = -34.887`, `d R_4^{(x)} / d Delta_f4_rad_open = -10.000`
- `D09`–`D10`: `d R_4^{(x)} / d Delta_d4_S_disf_ae_open = -2.517e-8`, `d R_4^{(x)} / d Delta_d6_S_nz_open = -5.915e-9`

A két sáv összehasonlítását a `tal_eos_2pn_spa_phase_bands.png` ábra szemlélteti.

---

## 6. Izolált mutációs audit (`run_realistic_eos_mutations.py`)

Mind a 8 független mutáció izolált ideiglenes (`/tmp`) könyvtárban futott le a munkakönyvtár fájljainak érintése nélkül, és 8/8 esetben nem nulla kilépési kóddal és friss `all_passed=False` JSON-nal elutasításra került:

```text
TAL Realistic Nuclear EOS NS Grid -- Isolated Scratch-Mutation Audit Log
License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
Summary: 8/8 mutations rejected cleanly (total wall time: 138.84 s)
========================================================================================
[REJECTED_OK] M01_polytrope_regression_K_corrupt (111.0s) | exit=1 | json.all_passed=False | Corrupt polytropic regression benchmark K=100.0 -> 105.0
    stdout: M_POLY passed=False max_rel_error=2.470e-02
[REJECTED_OK] M02_eos_p1_corrupt (69.26s) | exit=1 | json.all_passed=False | Corrupt SLy4 Read et al. (2009) log10_p1 from 34.384 to 34.884
    stdout: M_TOV passed=False SLy4_R_1p4=15.6273
[REJECTED_OK] M03_crust_core_continuity_break (0.86s) | exit=1 | json.all_passed=False | Inject +0.01 energy-density discontinuity at crust-core boundary a_consts[4]
    stdout: M_THERMO passed=False max_eps_jump=9.800e-03
[REJECTED_OK] M04_sigma2_bvp_sign_corrupt (110.6s) | exit=1 | json.all_passed=False | Flip sign of Delta_L4_Psi2 in on-shell L4_on_shell reconstruction
    stdout: M_POLY passed=False max_rel_error=1.092e+00
[REJECTED_OK] M05_beta_kappa_sign_flip (111.1s) | exit=1 | json.all_passed=False | Flip sign of beta_route1_direct in extract_beta_kappa_two_routes
    stdout: M_POLY passed=False max_rel_error=2.000e+00
[REJECTED_OK] M06_2pn_spa_R4_degeneracy_corrupt (34.73s) | exit=1 | json.all_passed=False | Corrupt 2PN SPA degeneracy Jacobian J_42(nu) by +5
    stdout: M_SPA passed=False R4_rel_err=3.201e-02
[REJECTED_OK] M07_symmetric_binary_nonzero_dipole (34.84s) | exit=1 | json.all_passed=False | Inject artificial scalar charge mismatch q2 = q1 + 1e-4 on symmetric binary
    stdout: M_SYM passed=False Delta_phi_m2=-2.976e-10
[REJECTED_OK] M08_stale_json_overwrite_failsafe (0.76s) | exit=1 | json.all_passed=False | Pre-populate stale all_passed=True JSON and trigger runtime failure
    stdout: M_STALE rc=1 all_passed=False stale_marker=None
```
