# Nagy tömegű, 2,01 M_☉ neutroncsillag-ág és közös többpulzáros (PSR J1738+0333 + PSR J0348+0432) TAL-korlátok, valamint 3G GW elérési tartomány

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

---

## 1. Cél és rétegzett hatókör

Jelen jegyzet a közös tömegtelen diszformális Time Attraction Law (TAL) és a c_13 = 0 Einstein–éter modell erős terű ágát terjeszti ki a 2,01 M_☉ tömegű neutroncsillagra, amely a PSR J0348+0432 pulzár tömege (Antoniadis et al. 2013, Science 340, 448). A vizsgálatot négy realisztikus nukleáris állapotegyenleten (SLy4, APR4, MPA1, H4; Read et al. 2009, Phys. Rev. D 79, 124032 szerinti szakaszos politróp paraméterezés) végezzük, és három, egymástól elkülönített rétegben értékeljük:

1. **Erős terű csillagszerkezet:** a GR TOV maximális tömeg (M_max) és a 2,01 M_☉ csillagok SGR-BVP érzékenységei (sigma_A, beta_A, kappa_A), a kauzalitás (c_s^2 <= 1) őszinte jelzésével.
2. **Vezető -1PN dipólusos kettőspulzár-korlátok:** külön-külön a PSR J1738+0333 (Freire et al. 2012, MNRAS 423, 3328; M_NS = 1,46 M_☉, M_WD = 0,181 M_☉) és a PSR J0348+0432 (Antoniadis et al. 2013, Science 340, 448; M_NS = 2,01 M_☉, M_WD = 0,172 M_☉) rendszerből, valamint a kettő közös likelihoodjából. Ezek a -1PN rendű dipólus-együtthatón alapulnak, ezért **nem függenek a nyitott 2PN blokkoktól** (T08, R08–R10, D09–D10).
3. **Harmadik generációs GW-detektorok (ET-D, CE) 4×4 Fisher-mátrixos elérési tartománya** egy pulzár-megengedett benchmark ponton, az 1,80+1,20 M_☉ és a 2,01+1,20 M_☉ kettősökre. Ezek az előrejelzések **feltételesek a lezárt 2PN szektorra**.

---

## 2. Megfigyelési inputok

- **PSR J1738+0333 (Freire et al. 2012, MNRAS 423, 3328):** P_b = 0,3547907398724 d; a GR-többlet Pdot_b^xs = (+2,0 -3,6/+3,7) fs/s. A dipólusos sugárzás csak gyorsíthatja a pálya zsugorodását, ezért a konzervatív 2-szigma (95% CL) korlát |Pdot_b^dip| < 5,20 fs/s, azaz |Pdot_b^dip / Pdot_b^GR| < 0,18773 (Pdot_b^GR,publ = -27,7 fs/s).
- **PSR J0348+0432 (Antoniadis et al. 2013, Science 340, 448):** P_b = 0,102424062722 d; Pdot_b^obs = (-2,73 +/- 0,45) × 10^-13 s/s; kinematikai korrekció Delta_Pdot_kin = (0,016 +/- 0,003) × 10^-13 s/s; Pdot_b^int = -2,746 × 10^-13 s/s; Pdot_b^GR,publ = -2,58 × 10^-13 s/s (-0,11/+0,07 × 10^-13). A számított GR érték -2,5909 × 10^-13 s/s, eltérés 0,42%. A többlet Pdot_b^xs = -1,66 × 10^-14 s/s, konzervatív szigma 4,633 × 10^-14 s/s. A 2-szigma korlát |Pdot_b^dip| < 1,0925 × 10^-13 s/s, arányban 0,42346. Mivel a J0348 többlete negatív (a GR-nél gyorsabb zsugorodás felé mutat, de jóval 1-szigmán belül), és relatív hibája nagyobb, ez a rendszer önmagában **gyengébb** dipóluskorlátot ad, mint a J1738.
- **PPN és egyéb korlátok:** |alpha_1| < 4,0 × 10^-5 (Shao & Wex 2012, CQG 29, 215018) => c_14 < 1,0 × 10^-5; az erőstérbeli `|hat alpha_2| < 1,6 × 10^-9` (Shao et al. 2013, Classical and Quantum Gravity 30, 165019, DOI 10.1088/0264-9381/30/16/165019, arXiv:1307.2552); a `c_2 = c_14/(1 - 2 c_14) + O(10^-9)` szelet feltételes prior / vizsgált szelet, nem közvetlen gyengetérbeli mérés; Cassini |gamma - 1| < 2,3 × 10^-5 (Bertotti, Iess & Tortora 2003, Nature 425, 374) => alpha_Y < 1,445 × 10^-4.

---

## 3. M_max és a 2,01 M_☉ erős terű ág

### 3.1. GR TOV maximális tömeg és kauzalitás

| EOS | M_max [M_☉] | R(M_max) [km] | C(M_max) | c_s^2(középpont, M_max) | Kauzális M_max-nál? | 2,01 M_☉ támogatott? |
|---|---:|---:|---:|---:|:---:|:---:|
| SLy4 | 2,04841 | 9,975 | 0,30322 | 0,99977 | igen | igen (tartalék 0,0384 M_☉) |
| APR4 | 2,18800 | 9,900 | 0,32636 | **1,38427** | **nem (c_s^2 > 1)** | igen (tartalék 0,1780 M_☉) |
| MPA1 | 2,45640 | 11,287 | 0,32136 | **1,09465** | **nem (c_s^2 > 1)** | igen (tartalék 0,4464 M_☉) |
| H4   | 2,01385 | 11,699 | 0,25418 | 0,51584 | igen | igen, de csak 0,00385 M_☉ tartalékkal |

**Kauzalitási jelzés:** az APR4 (és a MPA1) maximális tömegű konfigurációjának középpontjában c_s^2 > 1, tehát ezek a maximális tömegű modellek szupraluminálisak. A 2,01 M_☉ csillagok középpontjában viszont mind a négy EOS kauzális (lásd 3.2), így a 2,01 M_☉ ág eredményei a vizsgált tömegnél nem sértenek kauzalitást; az APR4 és MPA1 M_max értéke azonban csak a kauzalitást sértő nagy sűrűségű tartomány bevonásával értelmezhető. A H4 M_max csak 0,19%-kal haladja meg a 2,01 M_☉ értéket, ezért a H4 2,01 M_☉ csillag a maximális tömeg közvetlen közelében van.

### 3.2. A 2,01 M_☉ csillagok érzékenységei (N = 800 BVP, referencia-csatolások c_1 = 5,0e-6, c_14 = 4,0e-6)

| EOS | C | sigma_A | beta_A | kappa_A | c_s^2 (középpont) | Kauzális? |
|---|---:|---:|---:|---:|---:|:---:|
| SLy4 | 0,28103 | 2,9220e-6 | -6,2205e-6 | 1,4950e-3 | 0,8253 | igen |
| APR4 | 0,27362 | 2,8674e-6 | -3,0705e-6 | 1,5175e-3 | 0,9044 | igen |
| MPA1 | 0,23960 | 2,6862e-6 | -1,8000e-6 | 1,6072e-3 | 0,7493 | igen |
| H4   | 0,24817 | 2,8049e-6 | -1,6539e-5 | 1,5524e-3 | 0,4878 | igen |

Összevetésül az 1,46 M_☉ csillagok: C = 0,18480 / 0,19068 / 0,17320 / 0,15504, sigma_A = 2,3837e-6 / 2,4145e-6 / 2,2785e-6 / 2,1673e-6, beta_A = -1,2116e-6 / -1,1647e-6 / -9,4014e-7 / -9,6196e-7, kappa_A = 1,7847e-3 / 1,7649e-3 / 1,8517e-3 / 1,9273e-3 (SLy4 / APR4 / MPA1 / H4). A normalizált s_hat = sigma_A / (c_14 (1 + sigma_A)) aránya 2,01 és 1,46 M_☉ között 1,226 (SLy4), 1,188 (APR4), 1,179 (MPA1), 1,294 (H4). A H4 |beta_A| értéke 2,01 M_☉-nál kb. 17-szerese az 1,46 M_☉ értéknek; ez összhangban van azzal, hogy a H4 csillag a maximális tömeg közvetlen közelében van, de ezt a jegyzet nem tekinti önálló fizikai kizárásnak.

**Rács-duplázás (N = 800 -> 1600) 2,01 M_☉-nál:** a sigma_A relatív eltérése legfeljebb 1,90e-9, a sigma2_on_shell eltérése legfeljebb 1,25e-4, C, beta_A és kappa_A eltérése 0.

---

## 4. Egyedi és közös pulzárkorlátok

### 4.1. A c_14 / c_1 = 0,8 sugár mentén, felső korlát c_1-re

| EOS | J1738 2σ | J1738 Δχ²=3,84 | J0348 2σ | J0348 Δχ²=3,84 | Közös Δχ²=3,84 (minimumtól) | Közös Δχ²=3,84 (GR-től) |
|---|---:|---:|---:|---:|---:|---:|
| SLy4 | 3,569e-6 | 3,663e-6 | 1,499e-5 | 1,473e-5 | 3,715e-6 | 3,705e-6 |
| APR4 | 3,473e-6 | 3,565e-6 | 1,559e-5 | 1,533e-5 | 3,629e-6 | 3,616e-6 |
| MPA1 | 3,924e-6 | 4,027e-6 | 1,784e-5 | 1,753e-5 | 4,101e-6 | 4,088e-6 |
| H4   | 4,353e-6 | 4,467e-6 | 1,632e-5 | 1,604e-5 | 4,498e-6 | 4,492e-6 |

### 4.2. Spin-0 padló (c_1 >> c_14), felső korlát c_14-re

| EOS | J1738 2σ | J0348 2σ | Közös Δχ²=3,84 |
|---|---:|---:|---:|
| SLy4 | 6,941e-6 | 2,915e-5 | 7,225e-6 |
| APR4 | 6,755e-6 | 3,032e-5 | 7,058e-6 |
| MPA1 | 7,631e-6 | 3,469e-5 | 7,974e-6 |
| H4   | 8,465e-6 | 3,173e-5 | 8,748e-6 |

### 4.3. Tiszta skalár eset (c_1 = c_14 = 0), felső korlát alpha_Y-ra

| EOS | J1738 2σ | J0348 2σ | Közös Δχ²=3,84 | Cassini |
|---|---:|---:|---:|---:|
| SLy4 | 2,014e-3 | 3,634e-3 | 1,857e-3 | 1,445e-4 |
| APR4 | 1,898e-3 | 4,271e-3 | 1,846e-3 | 1,445e-4 |
| MPA1 | 2,493e-3 | 6,650e-3 | 2,494e-3 | 1,445e-4 |
| H4   | 3,085e-3 | 4,854e-3 | 2,722e-3 | 1,445e-4 |

**Őszinte értékelés a közös korlátról:** a 2,01 M_☉ PSR J0348+0432 érzékenysége erős térben nagyobb (a normalizált s_hat 18–29%-kal nő 1,46-ról 2,01 M_☉-ra), de a rendszer megfigyelési bizonytalansága sokkal nagyobb, ezért a J0348 egyedi korlátja kb. 3,7–4,5-szer gyengébb a J1738 korlátjánál. A közös Δχ² = 3,84 felső korlát a c_1 és c_14 mennyiségekre **nem szigorúbb**, mint a J1738 egyedi 2σ korlátja (a közös korlát 3,3–4,5%-kal nagyobb a J1738 2σ értéknél, és 0,7–1,8%-kal nagyobb az azonos Δχ² = 3,84 konvenciójú J1738 korlátnál). A tiszta skalár alpha_Y esetben a közös korlát SLy4, APR4 és H4 mellett szigorúbb a J1738 2σ korlátnál, MPA1 mellett gyakorlatilag azonos; mindhárom esetben azonban a Cassini-korlát (1,445e-4) marad a szigorúbb. A nulla várható értékű Fisher-információ szerint a közös adatsor 6,6–9,8%-kal javítja a c_1-re vonatkozó pontosságot; ez pontossági, nem kizárási nyereség. A 7. ellenőrzési kapu a likelihood additivitását (chi2_közös = chi2_J1738 + chi2_J0348, hiba < 1e-13) és azt ellenőrzi, hogy a közös korlát szigorúbb a J0348 egyedi korlátjánál; a J1738-hoz viszonyított szigorodást nem állítja.

### 4.4. Benchmark pontok auditja

- **Korábbi benchmark (c_1 = 5,0e-6, c_14 = 4,0e-6):** a J1738 2σ korlát mind a 4 EOS mellett kizárja (Pdot_dip/Pdot_GR = 0,2152–0,2682 > 0,18773); a J0348 önmagában nem zárja ki (0,1208–0,1449 < 0,42346); a közös 95% CL mind a 4 EOS mellett kizárja (Δχ² a minimumtól 4,59–6,57).
- **Közvetlen BVP pulzár-megengedett benchmark (c_1 = 1,0e-5, c_14 = 4,0e-6, c_2 = 4,001032e-6, alpha_Y = 4,6994e-5; a korábbi 2,5e-6 / 2,0e-6 pont közvetlen BVP alatt kizárt):** c_T^2 = 1, c_V^2 = 1,25, c_S^2 = 1,00050, alpha_1 = -8,0e-6, alpha_2 = -5,0e-10, stabil. J1738 arány 0,1090–0,1364 (< 0,18773), J0348 arány 0,0619–0,0752, közös Δχ² a minimumtól 1,50–2,12 (< 3,84): **mind a 4 EOS mellett megengedett 95% CL-en**.

---

## 5. A pulzár-megengedett benchmark 3G GW detektálhatósága (40 Mpc)

rho_perp a (t_c, phi_c, ln M_c, nu) paraméterekre ortogonális maradék jel-zaj viszony. „átl.” = égbolt-átlagolt, „opt.” = szemből optimális orientáció.

| EOS | Kettős | Detektor | rho_perp átl. | rho_perp opt. | D_1σ átl. [Mpc] | D_1σ opt. [Mpc] | D_3σ átl. [Mpc] | D_3σ opt. [Mpc] | Nyitott 2PN félsáv |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| SLy4 | 1,80+1,20 | ET-D | 1,269 | 3,171 | 50,74 | 126,86 | 16,91 | 42,29 | 0,038% |
| SLy4 | 1,80+1,20 | CE | 1,231 | 3,078 | 49,24 | 123,11 | 16,41 | 41,04 | 0,050% |
| SLy4 | 2,01+1,20 | ET-D | 2,498 | 6,245 | 99,92 | 249,80 | 33,31 | 83,27 | 0,020% |
| SLy4 | 2,01+1,20 | CE | 2,421 | 6,051 | 96,82 | 242,05 | 32,27 | 80,68 | 0,026% |
| APR4 | 1,80+1,20 | ET-D | 1,088 | 2,719 | 43,51 | 108,77 | 14,50 | 36,26 | 0,045% |
| APR4 | 1,80+1,20 | CE | 1,056 | 2,639 | 42,23 | 105,56 | 14,08 | 35,19 | 0,058% |
| APR4 | 2,01+1,20 | ET-D | 1,869 | 4,673 | 74,76 | 186,91 | 24,92 | 62,30 | 0,027% |
| APR4 | 2,01+1,20 | CE | 1,811 | 4,528 | 72,44 | 181,11 | 24,15 | 60,37 | 0,035% |
| MPA1 | 1,80+1,20 | ET-D | 0,889 | 2,222 | 35,55 | 88,88 | 11,85 | 29,63 | 0,054% |
| MPA1 | 1,80+1,20 | CE | 0,863 | 2,157 | 34,51 | 86,27 | 11,50 | 28,76 | 0,071% |
| MPA1 | 2,01+1,20 | ET-D | 1,420 | 3,549 | 56,78 | 141,95 | 18,93 | 47,32 | 0,035% |
| MPA1 | 2,01+1,20 | CE | 1,376 | 3,439 | 55,03 | 137,56 | 18,34 | 45,85 | 0,046% |
| H4 | 1,80+1,20 | ET-D | 1,203 | 3,008 | 48,13 | 120,33 | 16,04 | 40,11 | 0,040% |
| H4 | 1,80+1,20 | CE | 1,168 | 2,920 | 46,71 | 116,78 | 15,57 | 38,93 | 0,053% |
| H4 | 2,01+1,20 | ET-D | 2,804 | 7,010 | 112,15 | 280,39 | 37,38 | 93,46 | 0,018% |
| H4 | 2,01+1,20 | CE | 2,717 | 6,792 | 108,67 | 271,68 | 36,22 | 90,56 | 0,023% |

**Értelmezés (feltételes, közvetlen BVP):** a közvetlen BVP-vel igazolt pulzár-megengedett benchmark ponton (`c_1 = 1,0e-5`, `c_14 = 4,0e-6`, `c_2 = 4,001032e-6`, `alpha_Y = 4,6994e-5`) a 2,01+1,20 M_☉ kettős 40 Mpc-en égbolt-átlagolva ET-D-ben `rho_perp = 0,979–1,877` (SLy4 `1,493`, APR4 `1,131`, MPA1 `0,979`, H4 `1,877`), CE-ben `0,949–1,819`; szemből optimális orientációban `2,446–4,691` (ET-D) és `2,372–4,547` (CE). Az 1,80+1,20 M_☉ kettős égbolt-átlagolva 40 Mpc-en mind a 4 EOS mellett 1σ alatt marad (`0,658–0,939` ET-D; `0,639–0,912` CE), szemből viszont `1,646–2,348` (ET-D). A korábbi lineáris skálázással javasolt felezett pont (`c_1 = 2,5e-6`, `c_14 = 2,0e-6`) közvetlen BVP alatt mind a 4 EOS-on kizárt (`|Pdot_D/Pdot_GR| = 0,238–0,316`). A sima log-spline tartomány `c_14 >= 2,0e-6`; a `c_14 < 2,0e-6` pólus-/előjelváltási sáv nem extrapolált. A nyitott 2PN blokkok szisztematikus félsávja `0,107–0,294%`.

---

## 6. Feltételes korlátok és hitelességi megjegyzések

- A pulzárkorlátok -1PN dipólusosak, így függetlenek a nyitott 2PN blokkoktól; a 3G GW Fisher-előrejelzések viszont a lezárt 2PN szektorra feltételesek.
- A Fisher-mátrix 4×4, a (t_c, phi_c, ln M_c, nu) paraméterekre marginalizál; égbolt-helyzet, polarizáció és inklináció az átlagolt/optimális antennafaktorban szerepel, spin nincs figyelembe véve. A rho_perp = 1 és 3 küszöb konvenció, nem detektálási valószínűség.
- A fehér törpe kísérőket gyenge terű határesetben kezeljük.
- Az APR4 és MPA1 M_max konfigurációja c_s^2 > 1; a 2,01 M_☉ csillagok mind kauzálisak.
- A közös pulzárkorlát nem szigorúbb a J1738 egyedi korlátjánál a c_1 és c_14 mennyiségekre; ezt a 4.3 utáni értékelés részletezi.
- A benchmark pontok egy-egy kiválasztott pontot jelentenek, nem a paramétertér egészét.

---

## 7. Ellenőrzési kapuk és mutációs audit

- compute_tal_multipulsar_2M_bounds.py: 10/10 kapu átment (all_passed = True, kilépési kód 0, üres stderr), futásidő kb. 750 s.
  - G1: GR TOV M_max és 2,01 M_☉ létezés mind a 4 EOS-on.
  - G2: 1,90 és 2,01 M_☉ BVP konvergencia (8/8 csillag).
  - G3: rács-duplázás N = 800 -> 1600 a 2,01 M_☉ csillagokon.
  - G4: 1,46 és 1,20 M_☉ regresszió a bemeneti rács pontos h_c értékeivel, bitre azonos (maximális relatív eltérés 0,0).
  - G5: GR-null és szétcsatolás, stabilitás, c_T = 1.
  - G6: pulzár GR Pdot_b reprodukció (J1738 0,86%, J0348 0,42%).
  - G7: közös likelihood additivitása és a J0348-hoz viszonyított szigorodás.
  - G8: a pulzár-megengedett benchmark 95% CL auditja.
  - G9: Fisher bázis-null (1,97e-15), 1/D_L skálázás (0,0), kvadratúra-konvergencia (5,00e-13).
  - G10: a korábbi Fisher benchmark reprodukciója (7,39e-8).
- Izolált /tmp mutációs audit: run_multipulsar_mutations.py, napló: TAL_MULTIPULZAR_2M_MUTATION_LOG_2026-12-26.txt. Eredmény: 8/8 mutáció elutasítva (nem nulla kilépési kód és friss all_passed = False JSON), legfeljebb 2 párhuzamos izolált futással, egyszálú BLAS mellett.
  - M01 (gyorsítótár nélküli TOV): a 2,01 M_☉ létezési feltétel M_max >= 2,25 M_☉-ra torzítva; kilépési kód 1, hiba: Gate 1 uncached TOV M_max check failed (283,42 s).
  - M02: N = 1600 rács sigma_A +1%; gate_3_grid_doubling_2p01 bukott (136,30 s).
  - M03: 1,46/1,20 M_☉ regressziós sigma_A +1e-5; gate_4_regression_1p46_1p20 bukott (135,73 s).
  - M04: 1e-12 padló a skalár dipólus d2_S tagban; gate_5_gr_null_and_decoupling bukott (135,67 s).
  - M05: PSR J0348+0432 keringési periódus +5%; gate_6_pulsar_gr_pdot_reproduction bukott (136,08 s).
  - M06: a PSR J0348+0432 tag kihagyva a chi2_joint összegből; gate_7_joint_likelihood_tighter bukott (136,63 s).
  - M07: a kizárt (5,0e-6, 4,0e-6) pont behelyettesítve megengedett benchmarkként; gate_8_surviving_benchmark_allowed bukott (137,30 s).
  - M08: a dpsi_dlnMc 1PN tag előjelének megfordítása; gate_10_fisher_old_benchmark_repro bukott (138,28 s).
- Ábra: tal_multipulsar_2M_bounds.png.

---

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## 8. A v2 1. szakasz auditjának javításai: alapadat-kötés, likelihood-referenciák és hatókör

- **F01:** a G8 kapu és a B01 kontrollok a nyers `surviving_benchmark_20_stars_direct_bvp` (és a kizárt kontrollokhoz a nyers `excluded_control_16_stars_direct_bvp`) csillagok `alpha_A`, `sigma_A` és csatolásértékeiből számolják újra a J1738 és J0348 arányokat; ugyanez a nyers 20 csillagos tömb megy az SPA/Fisher benchmark-számításba. A nyers és a diagnosztikában mentett arányok egzakt egyezése is feltétel. A véges produkciós próba (SLy4 `2,01 M_sun` túlélő benchmarkcsillag `sigma_A` értékének tízszerezése, a mentett kontrollok változatlanul hagyásával) kilépési kód 1 és friss `all_passed = False` eredményt ad; az újraszámolt J0348 arány `6,36171722`.
- **F02:** `chi2_joint_gr`, `chi2_min_slice_4e6` és `chi2_min_smooth_2d` külön mezők. A GR-pont nem kerül be a szelet- vagy a 2D-minimumba. Szeletminimum (`c_1 = 3,2e-5`): SLy4 `1,69004847`, APR4 `1,72724625`, MPA1 `1,57536456`, H4 `1,44552605`. Sima 2D minimum: SLy4 `1,51285701`, APR4 `1,53651925`, MPA1 `1,43374275`, H4 `1,33833224`. A `from_min` alsó korlát a valódi szeletminimumhoz viszonyítva: SLy4 `5,600241e-6`, APR4 `5,694944e-6`, MPA1 `5,202894e-6`, H4 `4,863062e-6`. A GR-referenciás küszöb külön mező: `c1_min_vs_gr_ref_dchi2_384`.
- **F03:** a benchmarkpontok közvetlen 5 érzékenységes BVP -> zárt SPA eredmények. A GW-kontúrok és a `c1_reach_*` értékek benchmarkhoz kalibrált vezető dipólusú és tömegátviteli közelítések. Az `(5,0e-6, 4,0e-6)` kontrollpont eltérése a zárt szektortól: SLy4 `9,07%`, APR4 `10,52%`, MPA1 `8,93%`, H4 `5,63%`; ez 4 pontos kontrolldiagnosztika, nem globális hibaburok. A `0,107%–0,294%` félsáv egyetlen nyitott 2PN paraméter (`Delta_c2_v4r_ae_bulk`) változtatása.
- **S01:** a 3G GW Fisher a zárt 5 érzékenységes alapszektort használja, T07 = 0; a T07 az új csatolásoknál nem validált, nyitott tétel.
- **S02:** a tiszta skalár `alpha_Y` ág `alpha ~ sqrt(alpha_Y)` skálázású, fagyasztott válaszú / gyenge csatolású közelítés, nem önálló BVP-ágmegoldás.
- A benchmark sugara `c_14/c_1 = 0,4`.
