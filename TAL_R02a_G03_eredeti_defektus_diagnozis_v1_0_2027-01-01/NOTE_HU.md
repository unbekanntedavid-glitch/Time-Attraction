# TAL R02a — Diagnosztikai jegyzet az eredeti G03-defektusról (v1.0)

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- **Dokumentumtípus:** Report / Technical note (nem lektorált)
- **Verzió / dátum:** v1.0 · 2027-01-01
- **Hatókör:** Csak olvasásra épülő, döntésmentes diagnosztikai jegyzet az eredeti G03-defektusról.
- **AI-közreműködés:** A Grok Bot segített a forrás átnézésében, a tárolt adatok aritmetikájában, a csomagolásban és a kétnyelvű szövegezésben. A kizárólagos szerzőség, a reziduumdefiníció, a küszöbök és a G03 lezárása kizárólag Szabolcsi Dávidéi.

**Történeti státusz, változatlan:** az eredeti G03 továbbra is **FAIL**, `shooting_pointwise_ode_defect = 0.0006336400706937403 > 1e-8`. Ez a jegyzet nem zárja le a G03-at, nem fogadja el a G03-SC-t, és nem indítja el a referenciacsillag- vagy a σ_A^(3)-számítást.

## Az íráskor ismert eredmények

- Az M5-d referenciarekord a fenti eredeti FAIL értéket tárolja (`inputs/m5d_reference_star_v1_1.json`, `reference_calibrated.shooting_pointwise_ode_defect`).
- A korábbi diagnóziscsomag az elsődleges környezetben 0.0 abszolút eltérésű reprodukciót és a `profile_n1000` belső profilt tárolja.
- G03-SC v1.0, elsődleges környezet: a jelölt eredmény FAIL, mert a P06 nem felelt meg (`dM_rel = 5.731006742200448e-10 > 1e-10`), miközben a P02 és a P03 már megfelelt. Az eredeti G03 FAIL maradt.
- G03-SC v1.1 / v1.1.1: a jelölt eredmény három környezetben PASS. Az eredeti G03 FAIL maradt. A rögzített összegzés: P06 rendezve; az egész G03 lezárása még nem igazolt.
- A v1.1.1 dokumentációs ellenőrzése csak a dokumentációs javításokat fogadta el. A G03-at nem zárta le.
- Ez a jegyzet csak tárolt fájlokat használ. Nem történt megoldó-, ODE-, BVP- vagy CAS-futtatás.

## 1. Az eredeti reziduum definíciója

Forrás: `inputs/tal_sgr_bvp_core.py`.

- Küszöb: 62. sor, `G03_THRESHOLDS["shooting_pointwise_ode_defect"] = 1.0e-8`.
- Számítás: 1882–1900. sor, a `solve_boost_and_sigma2` függvényben, `method="shooting"` esetén.
- Egyenlet: a négykomponensű, elsőrendű boost-rendszer a `t = ln(r)` változóban, `Y = (w, p_t, b, q_t)`:
  - `w' = p_t`
  - `p_t' = A (w+b) + D b + (1+B) p_t + C q_t + p_w w`
  - `b' = q_t`
  - `q_t' = E (w+b) + H w + J p_t + (1+K) q_t + p_b b`
  A `fun` függvény az 1791–1795. sorban van. A vessző a `t` szerinti deriváltat jelöli.
- Deriváló operátor: negyedrendű centrális véges differencia a DOP853 sűrű kimenetén, rögzített `ht_i = 1e-3` lépéssel:
  `D_4[Y](t) = (-Y(t+2h) + 8 Y(t+h) - 8 Y(t-h) + Y(t-2h)) / (12 h)`, `h = 1e-3`.
- Ez a sűrű kimenet mintavétele, nem csak a natív integrátorlépések deriváltja.
- Norma: nem normált abszolút maximum a négy komponensen, valamint a belső és a külső mintapontokon. Abszolút, nem relatív.
- Tartomány és minták: `ti = linspace(ln(r0), ln(R), n_quad+1)`, `te = linspace(ln(R), ln(rm), n_quad+1)`, kiértékelve a `ti[4:-4]` és `te[4:-4]` pontokon. A tárolt M5-d shooting rekordban `n_quad = 1000`, `r0 = 0.001 km`, `rmax_over_R = 2400`, `tol = 1e-11`. Mindkét levágott halmaz 993 pont.
- A rögzített érték `max(def_i, def_e)`. Tárolt bontás: belső maximum `0.0006336400706937403`, külső maximum `3.7135072794569624e-11`.

Dávid azon állítása, hogy az eredeti G03 centrális FD4 deriválást használ a sűrű kimeneten, `h_t = 1e-3` lépéssel, ahol `t = ln r`, a 1882–1900. sor alapján megerősített.

## 2. Simaság és illesztési feltételek

A `PiecewisePolytropeEOS` osztály (2853. sortól) a sűrűséghatárokon folytonos `p` és `eps` értékeket épít. A tárolt csomóponttábla minden belső csomóponton `Gamma`-ugrást, ezért `cs2 = Gamma p / (eps+p)` ugrást mutat.

A háttér állapotváltozói: `(nu, n, h, phi, psi, mb)`. A háttér jobb oldala (1585–1590. sor) az `eos.values(h)` és a `static_coeff` függvényt használja. A `static_coeff` (1536–1558. sor) a `rho`, `P`, `n`, `phi` és `psi` mennyiségeket használja, a `cs2` nem bemenete. Ha `eps` és `p` folytonos, és az állapot folytonos, akkor a háttér jobb oldala folytonos, így a háttérállapot első deriváltjai folytonosak.

A `stable_log_coeffs` boost-együtthatói (219. sor) a háttér `n`, `npp`, `lp` és `eL-1` mennyiségeit, valamint a `rho+P` összeget használják. Ha ezek folytonosak, a boost jobb oldala folytonos, így `Y'` folytonos, és `Y` a csomóponton `C^1`.

Az ebből következő illesztési feltétel: a háttérállapot és a boost-állapot minden EOS-csomóponton folytonos. A `fun` nem tartalmaz külön ugrási forrást. Az egyoldali deriváltak mindkét oldalon léteznek. Az állapot folytonossága nem jelenti minden magasabb derivált folytonosságát.

A tárolt `spec/g03_sc_spec_and_criteria_v1_0.json` specifikáció `section3_2_regularity_statement` része rögzíti, hogy `p_t` és `q_t` `C^1`, de nem `C^2`, és hogy `Y''` a csomópontokon ugrik. Ez a jegyzet ezt a levezetést CAS-szal nem ismételte meg. A szokásos negyedrendű centrális maradék, `-(h^4/30) Y^(5)`, csak akkor alkalmazható, ha a `[t-2h, t+2h]` sablon egyetlen nyílt sima szegmensben van. Nem alkalmazható olyan sablonra, amely átlépi azt a csomópontot, ahol `Y''` ugrik.

A felszínen `h = 0`, a külső tartomány vákuum. A felszíni illesztés peremfeltétel, és külön kezelendő a belső EOS-csomóponttól.

## 3. A maximum helye és profilja

Tárolt azonosítás, `inputs/g03_diagnozis_results.json`, `step1_identification`:

- csúcsindex a `ti_mid` tömbben: 987
- `t = 2.3757971077010076`
- `r = 10.75958631788137 km`
- komponens: `q_t' - RHS_q`
- legközelebbi csomópont indexe: 2
- a 2. csomópont sugara: `10.756843663351901 km`
- távolság: `2.7426545294684246 m`

Dávid azon állítása, hogy a korábban azonosított maximum mintegy 2,74 m-re van a második EOS-csomóponttól, megerősített. A csúcs a 2. csomópont nagyobb sugarú oldalán, a 3. belső szegmensben van.

A tárolt profil csak abszolút értékeket tartalmaz. Az előjeles reziduum **nincs tárolva**. Az előjel vagy a sablonpontok állapotértékeinek visszanyeréséhez a sűrű interpolánst kellene kiértékelni. Maga az interpoláns nincs tárolva, ezért ez új megoldást igényelne. Ez nem történt meg.

### A maximum sablonja

Az öt sablonkoordináta a tárolt csúcs `t` értékéből és a `h = 1e-3` lépésből következik, a megoldás kiértékelése nélkül.

| Sablonpont | t = ln(r) | r (km) | A 2. csomóponthoz képest | Távolság a 2. csomóponttól |
|---|---:|---:|---|---:|
| t − 2h | 2.373797107701008 | 10.7380886500793 | kisebb sugár | −18.755013273 m |
| t − h | 2.374797107701008 | 10.74883210956383 | kisebb sugár | −8.011553788 m |
| t | 2.375797107701008 | 10.75958631788137 | nagyobb sugár | +2.742654529 m |
| t + h | 2.376797107701007 | 10.77035128578612 | nagyobb sugár | +13.507622434 m |
| t + 2h | 2.377797107701007 | 10.78112702404306 | nagyobb sugár | +24.283360691 m |

A 2. csomópont helye `t = 2.3755421718639087`. A sablon átlépi a 2. csomópontot: két sablonpont a kisebb sugarú oldalon van, a kiértékelési pont és a két nagyobb eltolás a nagyobb sugarú oldalon van.

Ugyanazon az indexen a tárolt sűrűinterpoláns-derivált defektusa `8.659739592076221e-14`. Ez a numerikus interpoláns saját deriváltjának defektusa, nem az ismeretlen egzakt megoldás hibakorlátja.

### A tárolt belső profil tartományonkénti bontása

A profil 993 belső abszolút értéket tartalmaz. Nem egyenletesen oszlik el:

- az abszolút értékek mediánja: `7.09480292739064e-14`
- 3 pont lépi túl az `1e-8` értéket: 986. index (`1.6776598152357103e-08`), 987. index (`0.0006336400706937403`), 992. index (`1.7630270763291378e-06`)
- a csúcs a 993 profilérték összegének `0.9971429825003286` része
- pontosan egy eredeti mintapont zárt `[t-2e-3, t+2e-3]` sablonja tartalmaz EOS-csomópontot: a 987. index
- a többi 992 minta maximuma `1.7630270763291378e-06`

| Tartomány | Tárolt eredeti rácsminták | A tárolt abszolút FD4 maximuma |
|---|---:|---:|
| 1. szegmens, origótól az 1. csomópontig | 962 | 1.9558854535972614e-11 |
| 2. szegmens, 1. csomóponttól a 2. csomópontig | 25 | 1.6776598152357103e-08 |
| 3. szegmens, 2. csomóponttól a 3. csomópontig | 5 | 0.0006336400706937403 |
| 4. szegmens, 3. csomóponttól a 4. csomópontig | 1 | 1.7630270763291378e-06 |
| 5. szegmens, 4. csomóponttól az 5. csomópontig | 0 | nincs mintavétel |
| 6. szegmens, 5. csomóponttól a felszínig | 0 | nincs mintavétel |

Az eredeti rácson a csomópontok oldalai ritkán mintavételezettek. Egy csomópont `2e-3` környezetében az egyetlen tárolt minta a 987. index, a 2. csomópont nagyobb sugarú oldalán. Legközelebbi tárolt minták:

| Csomópont | Kisebb sugarú szomszéd | Nagyobb sugarú szomszéd |
|---|---|---|
| 1 | 961. index, dt −5.370093e-3, FD4 1.955885e-11 | 962. index, dt +3.997770e-3, FD4 2.170758e-11 |
| 2 | 986. index, dt −9.112927e-3, FD4 1.677660e-08 | 987. index, dt +2.549358e-4, FD4 6.336401e-04 |
| 3 | 991. index, dt −5.350216e-3, FD4 2.424243e-09 | 992. index, dt +4.017647e-3, FD4 1.763027e-06 |
| 4 | 992. index, dt −2.558282e-3, FD4 1.763027e-06 | nincs későbbi belső profilminta |
| 5 | nincs profilminta | nincs profilminta |

Felszín: a `ti[1000]` felszíni csomópont nem mintája az eredeti defektusnak. Az utolsó tárolt belső profilpont a 992. index, `r = 11.275547280220238 km`, `430.52699725074103 m`-rel a felszínen belül, abszolút FD4 értéke `1.7630270763291378e-06`. A felszínhez közeli kihagyott csomópontok a `ti[997]`, `ti[998]` és `ti[999]`, mind az 5. szegmensben. A 6. szegmens szélessége `t`-ben `0.0013969106495137495`, kisebb a `0.009367863155078855` rácslépésnél.

Külső tartomány: csak maximumok vannak tárolva. Az eredeti FD4 külső maximuma `3.7135072794569624e-11`; a sűrű derivált külső maximuma `3.612171672884301e-11`. Külső profil nincs tárolva.

A 992. index `1.7630270763291378e-06` értéke tárolt. Centrális sablonja nem tartalmazza a 3. vagy a 4. csomópontot: a `t`-beli távolságok `0.0040176466663970345` és `0.002558281571255261`, mindkettő nagyobb `0.002`-nél. Az ok még tisztázatlan.

## 4. Kapcsolat a G03-SC mennyiségeivel

A G03-SC P02 a szegmens sűrű interpolánsának analitikus deriváltját használja, külön a sima belső szegmenseken, 10 egyoldali csomóponti határértéken és a külső tartományon. Elsődleges v1.1 értékek: belső sima `3.1535163369511565e-11`, csomóponti határértékek `1.1934897514720433e-15`, külső `5.953570969552402e-14`.

A P03 szegmensen belüli FD4-et használ `h_t = 1e-5` lépéssel, külön natív végponti integrálással mintavételezve. Elsődleges v1.1 maximum: `2.0733864625199772e-10`.

A P06 a szakaszokra bontott és a bontatlan `R`, `M` és `b1` értékeket hasonlítja össze. Ez nem az eredeti pontonkénti ODE-defektus. Elsődleges v1.1: `dR_rel = 9.16640444075446e-12`, `dM_rel = 5.260262160958389e-11`, `db1_rel = 4.715271473586023e-12`.

A P01 ugyanazokban a fájlokban az eredeti `0.0006336400706937403` értéket reprodukálja, és a FAIL státuszt megtartja.

### Hipotézisek

1. **A csúcs a 2. csomópontot átlépő centrális FD4 sablonhatása.** Státusz: erős nyom, tárolt adatokkal alátámasztva, de nem bizonyított ok. Tárolt tények: a sablon átlépi a 2. csomópontot; csak ennek a mintának a sablonja tartalmaz csomópontot; ugyanazon az indexen a sűrű derivált defektusa `8.659739592076221e-14`; a tárolt törésjóslat a csúcsnál `0.0006574823704120487`, relatív eltérése `0.03762751255962183`; a szakaszokra bontás után az átnyúló FD4 `0.0006336403903524739` marad. Ezek a tények nem bizonyítják az okot.
2. **A sima tartomány `h_t = 1e-3` FD4-csonkítása már meghaladja az `1e-8` értéket.** Státusz: tárolt adatokkal alátámasztva. A tárolt, csak sima pontokra vett maximum `h_t = 1e-3` mellett `1.6776598152357103e-08`, és a szomszédos sima rendek körülbelül 4-esek.
3. **A G03-SC azért felelhet meg, miközben az eredeti G03 nem, mert a reziduumoperátor, a sablonlépés és a csomópontkezelés eltér.** Státusz: a definíciók leírásaként tárolt adatokkal alátámasztva. Ez nem döntés arról, hogy melyik definíció a megkövetelt.
4. **A szakaszokra bontott integrálás önmagában megszünteti az eredeti defektust.** Státusz: cáfolt. A tárolt átnyúló FD4 a szakaszokra bontott shooting után `0.0006336402423361039`, a szakaszokra bontott háttér és shooting után `0.0006336403903524739`.
5. **Az integrátor toleranciájának vagy maximális lépésének változtatása megszünteti az eredeti defektust.** Státusz: a tárolt söprések cáfolják. `tol = 1e-8` és `1e-12` között az eredeti FD4 `0.0006336341512957373` és `0.0006336560690217707` között marad. `max_step = 0.08` és `0.005` között `0.000633640` közelében marad.
6. **A G03-SC v1.0 és v1.1 közötti háttértolerancia-változás magyarázza az eredeti FAIL-t.** Státusz: az eredeti érték magyarázataként cáfolt. A P01 mindkét változatban ugyanaz a FAIL. A háttérváltozás a tárolt P06-összehasonlításhoz kapcsolódik, nem az eredeti metrika megváltozásához.
7. **A 992. index `1.7630270763291378e-06` értékét a 3. vagy a 4. csomópontot átlépő sablon okozza.** Státusz: a `0.002` fél-szélességű zárt centrális sablonra cáfolt. Az ok továbbra is tisztázatlan.

## 5. Lezárási utak, választás nélkül

**(i) Az eredeti reziduum, ugyanazzal a definícióval és tartománnyal, eléri az `1e-8` értéket.** A tárolt definícióban a `h_t = 1e-3`, az eredeti rács és az abszolút norma a rögzített diagnosztika része. A tárolt tolerancia- és maximálislépés-söprések ezt az értéket nem viszik `1e-8` alá. A diagnosztikai lépés tárolt változtatása megváltoztatja a számot: `h_t = 1.25e-4` mellett a tárolt `n_quad = 1000` érték `4.154316890492282e-10`. Hogy a `h_t`, a sablon vagy a ponthalmaz változtatása még ugyanaz a definíció-e, szerzői kérdés. A tárolt evidencia alapján az nem alátámasztott, hogy a tárolt integrálási beállítások szigorítása, az eredeti diagnosztika rögzítése mellett, elérné az `1e-8` értéket.

**(ii) Annak megmutatása, hogy az eredeti diagnosztika nem megfelelően méri a megkövetelt egyenlethibát.** Ehhez a csomópontot átlépő sablon egyenleteken alapuló regularitási érvelése, külön verziózott specifikáció, valamint illesztési ellenőrzéseket és negatív kontrollokat tartalmazó validáció kell. Új név vagy lazább küszöb nem ilyen igazolás.

Az evidencia által felvetett további lehetőségek, rangsor nélkül: szegmensen belüli egyoldali vagy szegmensenkénti reziduum, külön illesztési ellenőrzéssel; a sűrű interpoláns deriváltja csak összehasonlításként; a 992. index megmagyarázatlan emelkedésének vizsgálata. Ezek közül itt egyik sincs kiválasztva.

## 6. Előre rögzíthető terv a következő lépésre

Ez a terv ebben a jegyzetben nincs végrehajtva. Szabolcsi Dávid jóváhagyására vár.

a. Először csak a diagnosztikát kell változtatni ugyanazon a rögzített numerikus megoldáson: a deriválási `h` lépést, a mintapontokat és az indokolt, szegmensen belüli egyoldali sablonokat. A hátteret vagy az integrálást csak ezután szabad változtatni, hogy az okok ne keveredjenek.

b. A csomópont környezetét nem szabad egyszerűen kihagyni. Ha az átnyúló sablon nem alkalmas, ezt az egyenletekből kell megindokolni, és a környezetet ezután egyoldali vagy szegmensenkénti reziduummal, valamint az illesztési feltételek külön ellenőrzésével kell lefedni.

c. A javított diagnosztikának észlelnie kell a szándékosan elrontott megoldásokat és a hibás illesztést. Ezek negatív kontrollok. A sűrű interpoláns deriválása összehasonlítás, nem független validáció.

d. A döntési szabály előre rögzített, két nyitott kimenettel: (1) valódi megoldáshiba, amelyet javítani kell; (2) egyenleteken alapuló igazolás arról, hogy az eredeti diagnosztika nem megfelelően mérte a megkövetelt hibát. A (2) kimenethez külön verziózott specifikáció kell, nem új név vagy lazább küszöb. Ez a jegyzet nem választ a kimenetek között.

e. A történeti G03 FAIL megmarad. Az új vizsgálat külön eredményt ad.

f. A P07 később összekapcsolható a tisztázott reziduummal, az illesztésekkel és a releváns megfigyelhető mennyiségek hibájával. A P07 továbbra is heurisztikus diagnosztika, nem bizonyított globális hibakorlát.

A következő vizsgálatnak tárolnia kell az előjeles komponensreziduumokat és a sablonkoordinátákat is, és külön kell közölnie az 5. és 6. szegmenst, minden csomópont mindkét oldalát, a felszínt és a külső tartományt. A jelenlegi maximum előjeles reziduuma itt nincs kiértékelve.

## 7. Osztályozás

| Tétel | Osztályozás |
|---|---|
| Eredeti metrika, FD4-képlet, `h_t = 1e-3`, abszolút maximum, mintalevágás | hatásból következik, a rögzített forrásdefiníció alapján |
| `p` és `eps` folytonossága, valamint `cs2` ugrása, ahol `Gamma` ugrik | hatásból következik, az EOS-konstrukció és a tárolt csomópontadatok alapján |
| A háttér- és a boost-állapot folytonossága a csomópontokon | hatásból következik, folytonos jobb oldal esetén |
| A sima negyedrendű maradék nem alkalmazható csomópontot átlépő sablonra | hatásból következik a tárolt regularitási állítás alapján; itt CAS-szal nincs újra levezetve |
| A csúcs 2.7426545294684246 m-re van a 2. csomóponttól, a sablon átlépi a 2. csomópontot | hatásból következik, tárolt koordinátákból és aritmetikából |
| Előjeles reziduum és a sablon állapotértékei a maximumnál | még tisztázatlan / nincs kiértékelve |
| A 992. index emelkedésének oka | még tisztázatlan |
| A csomópont közelsége okozza-e a csúcsot | még tisztázatlan; csak erős nyom |
| Reziduumdefiníció, G03-kritérium, küszöbök, és hogy melyik lezárási kimenet érvényes | szerzői választást igényel |
| A G03-SC helyettesíti-e az eredeti G03-diagnosztikát | szerzői választást igényel |

## 8. Hitelességi korlátok

Ez azonos szerzőjű belső elemzés tárolt fájlokon, nem független validáció. Újrafuttatás nem történt. A sűrű interpoláns nem lett kiértékelve. A korábbi diagnózis újraszámolása az elsődleges környezetben egyezett az eredeti értékkel, a két másodlagos környezetben `5.542600059471603e-11` eltérést adott. Ez az eltérés rögzítve van, itt nincs újravizsgálva.

Az eredeti FAIL történeti marad: `0.0006336400706937403 > 1e-8`.
