# Közös diszformális TAL + c_13 = 0 Einstein–éter paramétertér-korlátok (4 realisztikus nukleáris EOS)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

---

## 1. Cél és rétegzett hatókör

Jelen jegyzet a közös tömegtelen diszformális Time Attraction Law (TAL) és `c_13 = 0` Einstein–éter modell `(c_1, c_14, alpha_Y)` csatolási paraméterterét veti össze négy realisztikus nukleáris állapotegyenleten (`SLy4`, `APR4`, `MPA1`, `H4`) az alábbi három, egymástól élesen elkülönített fizikai rétegben:

1. **Egzakt `c_13 = 0` stabilitási, Cherenkov-, BBN- és PPN-azonosságok** (semmilyen nyitott 2PN blokktól nem függenek).
2. **Vezető `-1PN` dipólusos kettőspulzár-korlát a PSR J1738+0333 rendszerből** (Freire et al. 2012, MNRAS 423, 3328), amely a `-1PN` rendű `d_2^TAL` dipólus-együtthatón alapul, így **nem függ a nyitott 2PN blokkoktól** (`T08`, `R08`–`R10`, `D09`–`D10`); a fehér törpe kísérőt (`C_WD ~ 10^{-4}`) gyenge terű határesetben kezeli (`q_WD = -a`, `s_WD = 0`).
3. **Harmadik generációs gravitációshullám-detektorok (`ET-D`, `CE`) Fisher-mátrixos elérési kontúrjai** az `1,80 + 1,20 M_☉` és `1,46 + 1,27 M_☉` rendszerekre, a lezárt 2PN szektor + `T07` harmadrendű érzékenység adatbázisából. Ezen kontúrok feltételesek a lezárt 2PN szektorra; az aszimmetrikus 3G kettősökön a nyitott 2PN blokk (`Delta_c2_ae_bulk = 5e-6`) szisztematikus hatása mindössze `0,05%–0,54%`, a `T07` eltolás pedig `0,016%–0,020%`.

---

## 2. Egzakt `c_13 = 0` összefüggések és megfigyelési inputok

A `c_13 = 0` szektorban a tenzor-, vektor- és skalármódusok terjedési sebességei, a PPN preferált-vonatkoztatási-rendszer paraméterek és a kozmológiai/BBN arány:

- `c_T^2 = 1` — a GW170817 + GRB 170817A korlát (`-3e-15 < c_T - 1 < 7e-16`, Abbott et al. 2017, ApJL 848, L13; Oost, Mukohyama & Wang 2018, PRD 97, 124023) **azonosan fennáll**.
- `c_V^2 = c_1 / c_14 >= 1` (nincs spin-1 gravitációs Cherenkov-sugárzás) `<=> 0 < c_14 <= c_1`, `2 c_1 - c_14 > 0`.
- `c_S^2 = (2 - c_14) c_2 / [(2 + 3 c_2) c_14] >= 1` `<=> c_2 >= c_14 / (1 - 2 c_14)` (a `0 < c_14 < 1/2` tartományban).
- `alpha_1^ae = -4 c_14`:
  - Hold-lézer távolságmérés (LLR, Müller et al. 2008; Will 2014, Living Rev. Relativ. 17, 4): `|alpha_1| < 1,0e-4` `=> c_14 < 2,50e-5` (fix `c_14/c_1 = 0,8` mellett `c_1 < 3,125e-5`).
  - PSR J1738+0333 preferált-rendszer korlát (Shao & Wex 2012, CQG 29, 215018, 95% CL: `alpha_1 = -0,4^{+3,7}_{-3,1} x 10^{-5}`): konzervatív `|alpha_1| < 4,0e-5` `=> c_14 < 1,00e-5` (`c_1 < 1,25e-5`), a negatív oldali 95% CL él (`-3,5e-5`) szerint `c_14 < 8,75e-6` (`c_1 < 1,094e-5`).
- `alpha_2^ae = alpha_1^ae / 2 + c_14 (3 c_2 + c_14) / [c_2 (2 - c_14)] = c_14 (c_14 + 2 c_2 c_14 - c_2) / [c_2 (2 - c_14)]`:
  - Magányos milliszekundumos pulzárok (Shao et al. 2013, Classical and Quantum Gravity 30, 165019, DOI 10.1088/0264-9381/30/16/165019, arXiv:1307.2552, 95% CL): a közölt `|hat alpha_2| < 1,6e-9` az erőstérbeli általánosításra vonatkozik, nem automatikusan a csupasz gyengetérbeli `alpha_2`-re. A `c_2 = c_2*(c_14) + delta_c2`, `c_2*(c_14) = c_14 / (1 - 2 c_14)`, `delta_c2 ~ 10^{-9}` választás ezért **feltételes prior / vizsgált szelet**, nem az MSP erőstérbeli `hat alpha_2` korlátjából közvetlenül mért gyengetérbeli tartomány.
- BBN (Carroll & Lim 2004; Oost et al. 2018): `|G_cosmo / G_N - 1| = |(c_14 + 3 c_2) / (2 + 3 c_2)| <= 1/8`; a vizsgált tartományban `~ 8e-6`, négy nagyságrenddel a korlát alatt.
- Cassini PPN `gamma` (Bertotti, Iess & Tortora 2003, Nature 425, 374): `|gamma_PPN - 1| < 2,3e-5`; tömegtelen skalár szektorban (`gamma - 1 = -2 a^2 / (1 + a^2) ~ -alpha_Y / (2 pi)`) ez `alpha_Y < 1,445e-4` korlátot ad.
- **PSR J1738+0333 kettőspulzár (Freire et al. 2012, MNRAS 423, 3328, 1. táblázat):**
  - `M_NS = 1,46^{+0,06}_{-0,05} M_☉`, `M_WD = 0,181^{+0,008}_{-0,007} M_☉`, `P_b = 0,3547907398724 d`, `x_orb = 1,400129e-6`.
  - `Pdot_b^Int = (-25,9 +/- 3,2) fs/s`, `Pdot_b^GR = (-27,7^{+1,5}_{-1,9}) fs/s` (számított GR érték: `-27,461 fs/s`, eltérés `0,86%`), Monte Carlo többlet: `Pdot_b^xs = (+2,0^{+3,7}_{-3,6}) fs/s` (1-szigma).
  - Mivel a dipólusos sugárzás gyorsítja a pálya zsugorodását (`Pdot_b^dip <= 0`), az elsődleges konzervatív `2-szigma` (95% CL) korlát: `|Pdot_b^dip| < 5,20 fs/s` (`|Pdot_b^dip / Pdot_b^GR| < 0,18773`). Referenciaként a `1,96-szigma` (`5,056 fs/s`, arány `0,18251`) és a fizikai `Pdot_b^dip <= 0` csonkolt-Gauss 95% CL (`5,864 fs/s`, arány `0,21170`) értékeket is közöljük.

A vezető `-1PN` dipólusos pályazsugorodási arány:

```
Pdot_b^dip / Pdot_b^GR = d_2^TAL / x_orb,    d_2^TAL = d_2,S + d_2,EA,
d_2,S  = (5/96) * (G / G_eff) * (Delta_q)^2,       Delta_q = q_NS - q_WD = q_NS + a,
d_2,EA = (5/24) * (G / G_eff) * (Delta_s)^2 * [1 / (c_14 c_V^3) + 1 / (c_14 (2 - c_14) c_S^3)].
```

---

## 3. Fő kvantitatív eredmények (4 realisztikus EOS)

### 3.1. A közös benchmark pont (`c_1 = 5,0e-6`, `c_14 = 4,0e-6`, `alpha_Y = 4,70e-5`, `c_14/c_1 = 0,8`) auditja

| EOS | `C (1,46 M_☉)` | `Pdot_dip,S / Pdot_GR` | `Pdot_dip,EA / Pdot_GR` | `Pdot_dip,tot / Pdot_GR` | `Pdot_dip,tot` (fs/s) | PSR J1738 95% CL (`2σ` / csonkolt) | Min. `c_1` a `c_14 = 4e-6` megtartásához |
|---|---:|---:|---:|---:|---:|:---:|---:|
| **SLy4** | 0,18480 | 0,00438 | 0,25688 | **0,26126** | -7,24 | **Kizárva / Kizárva** | `7,794e-6` |
| **APR4** | 0,19068 | 0,00465 | 0,26357 | **0,26821** | -7,43 | **Kizárva / Kizárva** | `8,141e-6` |
| **MPA1** | 0,17320 | 0,00354 | 0,23470 | **0,23824** | -6,60 | **Kizárva / Kizárva** | `6,772e-6` |
| **H4**   | 0,15504 | 0,00286 | 0,21235 | **0,21521** | -5,96 | **Kizárva / Kizárva** | `5,900e-6` |

**Kulcsfontosságú tudományos megállapítás:** a korábbi numerikus benchmark (`c_1 = 5,0e-6`, `c_14 = 4,0e-6`) minden PPN-, BBN-, GW170817- és stabilitási feltételen átmegy (`|alpha_1| = 1,6e-5`, `|alpha_2| = 5,0e-10`, `c_V^2 = 1,25`, `c_S^2 = 1,00025`), azonban a **PSR J1738+0333 kettőspulzár `-1PN` dipólusos korlátja 95% CL-en mind a 4 realisztikus EOS mellett kizárja** (mindhárom statisztikai konvencióban: `2σ`, `1,96σ` és fizikai csonkolt-Gauss 95% CL). A dipólusos emisszió >98%-a az Einstein–éter szektorból származik; a skalár `alpha_Y = 4,70e-5` hozzájárulása mindössze `0,29%–0,47%`. Ugyanakkor rögzített `c_14 = 4,0e-6` mellett `c_1 >= 5,90e-6` (`H4`) – `8,14e-6` (`APR4`) fölé emelve a spin-1 vektormódus `(c_14/c_1)^{3/2}` elnyomása visszaviszi a pontot a megengedett tartományba.

### 3.2. Felső korlátok összehasonlítása: PPN vs PSR J1738+0333 vs 3G GW (`ET-D`, `CE`)

Fix `c_14 / c_1 = 0,8` arány mentén (PPN LLR: `c_1 < 3,125e-5`; PPN Shao & Wex 2012: `c_1 < 1,250e-5`, negatív oldal `1,094e-5`):

| EOS | PSR J1738 `2σ` (`c_1`) | PSR J1738 `2σ` (`c_14`) | `c_14,max` (`c_1 >> c_14`, tiszta EA) | `ET-D` `1,80+1,20` 40 Mpc `3σ` opt (`c_1`) | `ET-D` `1,80+1,20` 40 Mpc `1σ` átl. / 100 Mpc opt (`c_1`) | `ET-D` `1,80+1,20` 40 Mpc `1σ` opt (`c_1`) | `CE` `1,80+1,20` 40 Mpc `1σ` átl. (`c_1`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **SLy4** | `3,593e-6` | `2,874e-6` | `7,107e-6` | `2,612e-6` | `2,177e-6` | `8,708e-7` | `2,243e-6` |
| **APR4** | `3,500e-6` | `2,800e-6` | `6,926e-6` | `3,057e-6` | `2,548e-6` | `1,019e-6` | `2,625e-6` |
| **MPA1** | `3,940e-6` | `3,152e-6` | `7,778e-6` | `3,640e-6` | `3,034e-6` | `1,213e-6` | `3,126e-6` |
| **H4**   | `4,362e-6` | `3,489e-6` | `8,596e-6` | `2,661e-6` | `2,218e-6` | `8,870e-7` | `2,285e-6` |

Tiszta skalár (`c_1 = c_14 = 0`) `alpha_Y` korlátok (Cassini: `alpha_Y < 1,445e-4`):
- **PSR J1738+0333 (`2σ`):** `alpha_Y < 1,898e-3` (`APR4`), `2,015e-3` (`SLy4`), `2,493e-3` (`MPA1`), `3,085e-3` (`H4`) — gyengébb a Cassininél a mérsékelt (`0,14–0,18`) NS–WD kötésienergia-különbség miatt.
- **`ET-D` `1,80+1,20 M_☉`, 40 Mpc:** égbolt-átlagolt `1σ` `1,983e-4` (`SLy4`) – `3,743e-4` (`MPA1`), szemből optimális `1σ` `7,933e-5` (`SLy4`) – `1,497e-4` (`MPA1`), amely `SLy4`, `APR4` és `H4` esetén már a Cassini-korlát alá is behatol.

**Fő következtetés a 3G GW detektálhatóságról:** a PSR J1738+0333 még a `c_1 >> c_14` (spin-0 padló) határesetben is szigorúbb (`c_14 < 6,93e-6..8,60e-6`), mint a LLR és a Shao–Wex 2012 PPN `alpha_1` korlátok. Mindazonáltal egy 40 Mpc-es aszimmetrikus (`1,80 + 1,20 M_☉`) kettős neutroncsillag-összeolvadás az **`ET-D` és `CE` detektorokban mind a 4 EOS mellett a PSR J1738+0333 95% CL kizárási határa alatti, még megengedett paramétertartományt teszteli** — nemcsak `1σ` (égbolt-átlagolt 40 Mpc / szemből 100 Mpc: `2,18e-6..3,13e-6`), hanem szemből optimális `3σ` szinten is (`2,61e-6..3,75e-6`)! A szemből optimális `1σ` elérés 40 Mpc-en (`8,71e-7..1,21e-6`) `3,3×–4,9×` mélyebb a PSR J1738+0333 korlátnál.

---

## 4. Ellenőrzési kapuk és izolált mutációs audit

- **Automatizált ellenőrzés (`compute_tal_parameter_bounds.py`):** `8/8` kapu átment (`all_passed = True`, kilépési kód `0`, üres `stderr`):
  - `G1`: `c_13 = 0` PPN és módussebesség-azonosságok (`max_alpha2_identity_err = 6,39e-21`, `max_cs2_zero_alpha2_err = 2,22e-16`).
  - `G2`: GR-null (`0,0`) és skalár/éter szétcsatolás.
  - `G3`: PSR J1738+0333 GR `Pdot_b` egyezés (`0,86%`) és kvadratikus `Delta_q^2`, `Delta_s^2` skálázás (`1,78e-15`).
  - `G4`: Fisher benchmark reprodukció (`max_rel_err = 5,92e-15`).
  - `G5`: Lineáris csatolási és `1/D_L` távolságskálázás (`7,81e-6`).
  - `G6`: Stabilitási / Cherenkov-elutasítások és `c_14,max(c_1)` monotonitás.
  - `G7`: Bemeneti JSON-ok (`all_passed = True`) és csatolások egyezése.
  - `G8`: Kontúr-gyökkeresési maradékhiba (`max_rel_root_residual = 2,69e-13`).
- **Izolált `/tmp` mutációs audit (`run_parameter_bounds_mutations.py`):** `8/8` mutáció (`M01`–`M08`) tisztán elbukott (`rc = 1`, frissen írt `all_passed = False` JSON, célzott kapuhibákkal); napló: `TAL_PARAMETERTER_MUTATION_LOG_2026-12-26.txt`.
- **Ábra:** `tal_parameter_bounds_contours.png` (kétpaneles `(c_1, c_14)` kizárási/elérési sík + EOS-onkénti `c_1` korlát-összehasonlítás, vizuálisan ellenőrizve).

---

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## 5. Hatókör-megjegyzés (S02)

A tiszta EA görbe (`alpha_Y = 0`, a rögzített nem nulla `alpha_Y` mellett számított `sigma_A` spline-nal) fagyasztott válaszú / gyenge csatolású közelítés, nem önálló tiszta EA BVP-ágmegoldás. A rögzített vegyes modell benchmark-eredményeit ez a megjegyzés nem érinti.
