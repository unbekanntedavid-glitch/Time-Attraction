# TAL R02a — G03-döntési jegyzőkönyv és G03-SC specifikáció (v1.0)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- **Dokumentumtípus:** Műszaki specifikáció / döntési jegyzőkönyv (nem lektorált)
- **Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **AI-közreműködési nyilatkozat:** Az analitikus leírás, a szimbolikus regularitás-ellenőrző szkript és a kétnyelvű formázás AI-támogatással, szerzői irányítás alatt készült; minden fizikai, módszertani és kapuelfogadási döntés kizárólag a szerzőé.
- **Dátum:** 2027-01-01
- **Hatókör:** **Csak specifikáció.** E csomagban semmilyen ODE-, BVP-, lövőmódszeres vagy csillag-solver futtatás nem történik. Bármely G03-SC jelöltszámítás külön, kifejezett szerzői jóváhagyást igényel.

## 1. Státusz és a befagyasztáskor már ismert eredmények

Az eredeti `G03` (`shooting_pointwise_ode_defect = 0.0006336400706937403 > 1e-8`) továbbra is **FAIL** és lezáratlan.

### A kritériumok befagyasztásakor már ismert eredmények kifejezett felsorolása
1. **Az elfogadott G03-diagnózis v1.0.1 (`inputs/g03_diagnozis_results.json`, SHA-256 `bc092e8d...`):**
   - Eredeti G03 FAIL: `0.0006336400706937403 > 1e-8`
   - Sima tartományú FD4 csonkítási hiba `h_t = 1e-3` mellett: `1.6776598152357103e-8` (`~1,678e-8 > 1e-8`)
   - Töréspont-bontott egzakt sűrű interpoláns-defektus: `3.105776746892275e-11` (`~3,11e-11`)
   - Töréspont-bontott egyoldali FD4 `h_t = 1e-5` mellett (belső): `2.7695179483089305e-11` (`~2,77e-11`)
   - Háttér-eltérések a bontatlanhoz képest: `|dR| = 1.226183599101205e-10 km` (`~1,23e-10 km`), `|dM| = 4.720668300706166e-13 km` (`~4,72e-13 km`)
   - Háromkörnyezetes eredmény: `0 / 3 / 3` (elsődleges Python 3.13.5 / NumPy 2.5.4 / SciPy 1.18.1 kilépés 0; két másodlagos NumPy 1.26.4 / SciPy 1.17.1 környezet újraszámolása kilépés 3 `5,54e-11` reprodukciós és `2,57e-3` átnyúlási eltéréssel, tároltadat-ellenőrzés kilépés 0).
2. **A 18:05-ös hatókör-módosítás előtti megszakított próba (2027-01-01, 18:00–18:06 CET):**
   - A 18:05-ös hatókör-módosítás előtt egy vázlatos jelöltszámító szkript 6 alkalommal elindult: 4 azonnali szintaktikai/API-hiba, 1 futás 64 mp után `ValueError` hibával leállt (mivel a legkülső SLy4 kéregszegmens szélessége `0,001397 < 4 * 1e-3 = 0,004`, így a `h_t = 1e-3` 5 pontos egyoldali FD4 nem fér bele), 1 futás pedig a hatókör-módosításkor megszakadt. **Egyetlen jelölt-eredmény JSON sem íródott ki.** Minden vázlatfájl változatlanul, külön SHA-256 listával és időbélyegekkel megőrzésre került e csomagon kívül.

**A megszakadt próbából ismert eredmény: a legkülső kéregszegmens szélessége.** A 18:11:29 CET befagyasztás előtt a megszakadt próbafuttatásból egy további eredmény is ismertté vált: 18:05 CET-kor a próba ValueError hibával leállt (szegmensszélesség 0.0013969106504787554 < 4*ht = 0.004). A legkülső, t-ben 0,001397 széles SLy4 kéregszegmensbe nem fér bele a h_t = 1e-3 lépésközű, 5 pontos egyoldali FD4 sablon. Ez a felismerés befolyásolta a specifikációt: a regularitási állítás rögzíti ezt a szélességi korlátot, a P03 megköveteli, hogy a h_t = 1e-5 keresztellenőrzés mind a 6 szegmensbe beleférjen (szélesség >= 4*h_t = 4e-5), és a specifikáció tiltja a pontok vagy keskeny szegmensek dokumentálatlan elhagyását. Kiderült, hogy a h_t = 1e-3 lépésközű, 5 pontos egyoldali FD4 ellenőrzés nem végezhető el mind a hat szegmensen.

### Felváltott korábbi befagyasztás (2027-01-01, 18:00:11 CET)

Egy korábbi feltételrendszer és specifikáció 2027-01-01-jén 18:00:11 CET (UTC+1), azaz 17:00:11 UTC időpontban lett befagyasztva, a nem jóváhagyott próbafuttatások előtt. Ezt a szerző hatókör-módosítása (csak specifikációs csomag) után a 2027-01-01 18:11:29 CET (17:11:29 UTC) időpontú befagyasztás váltotta fel. A korábbi fájlok már nem alkalmazandók; változatlanul megmaradtak a csomagon kívüli, külön archívumban, saját SHA-256 listával és időbélyegekkel. Ez a korábbi befagyasztás hiányzott a 18:11:29-es dokumentumok ismertetéséből, ezért az átadás előtt pótolva lett. A 18:00:11-es befagyasztáskor az elfogadott G03-diagnózis v1.0.1 eredményei már ismertek voltak; a legkülső kéregszegmensre vonatkozó, hibából adódó felismerés 18:00:11 után és 18:11:29 előtt vált ismertté.

- `inputs/acceptance_criteria_g03_szegmens_jelolt_v1_0.json`: SHA-256 `3692c1e2df3a5c15f3f6d3d66fdb5061d3c6f3d63da9e453995addc71fb7cc6e`
- `spec/G03_SC_specification_EN.md`: SHA-256 `e870a428317c60c64b440c3315f3bc81b61944a89c7f95758d10a38c990e1804`
- `spec/G03_SC_specifikacio_HU.md`: SHA-256 `3b839a8de97971ca4b6f09e9543e35f0bf554a1f8abb53c7d1ba23da988b29fd`

**Lényegi különbségek a felváltott SC01–SC14 és a mostani P01–P09 között:**

- **Hatókör:** Az SC01–SC14 feltételezte, hogy a jelölt számítása ugyanebben a csomagban megtörténik. A mostani P01–P09 csak specifikációs csomaghoz tartozik; minden jelöltszámítás külön szerzői jóváhagyást igényel. Hozzáadva: a három objektum szétválasztása, a regularitási állítás és a rendezhetőségi feltételek.
- **Az eredeti G03 reprodukciója:** Mindkettő megtartja az eredeti G03 = FAIL eredményt 1e-8 mellett. Az SC01 a bontatlan reprodukciótól legfeljebb 1e-9 abszolút eltérést követelt, ami a környezetek közötti reprodukcióra lazította a diagnózis 1e-15 határát. A P01 csak az eredeti G03 FAIL állapotú, egymás melletti közlését írja elő, számszerű reprodukciós határt nem; a diagnózis 0/3/3 eredménye változatlan.
- **Defektus, csomópontok és illesztés:** Az 1e-8 defektusküszöb változatlan. Az SC02 a belső rácsot, a csomóponti határértékeket és a külső tartományt egyetlen összesített maximumba vonta össze. A P02 külön közli a sima szegmenseket, a 10 kétoldali csomóponti határértéket és a külső tartományt. A P04 a korábbi készletben nem szereplő, külön illesztési feltételeket ad hozzá: csomóponti állapotfolytonosság <= 1e-14 és felszíni illesztési residual <= 1e-11, valamint az origó- és aszimptotikus peremhibák külön közlése.
- **Kiértékelési rács:** A korábbi specifikáció a jelölt rácsát n_quad = 1000 pontra írta elő (992 belső és 992 külső pont), további 10 csomóponti határértékkel. A mostani dokumentum az eredeti mag rácsát n_quad + 1 = 1001 pontként rögzíti (993 belső és 993 külső pont), és kimondja, hogy a pontkészlet bármely változtatása szerzői jóváhagyást igényel; külön számszerű jelöltrácsot nem rögzít.
- **FD4 keresztellenőrzés és negatív kontrollok:** Az SC03 és a P03 ugyanazt a h_t = 1e-5 szegmensen belüli FD4-et használja, <= 1e-8 defektussal és 5e-10 egyezéssel. Az SC03 kifejezetten pontonkénti és összesített egyezést követelt; a P03 ezt a megkülönböztetést elhagyja, és hozzáadja, hogy a sablon mind a 6 szegmensbe férjen bele, és egyetlen pont se maradjon el. Az SC09–SC12 pontos negatívkontroll-feltételeket adott: 6 szegmens és <= 1e-10 csomópont-eltérés (SC09); a h_t = 1e-3 FD4 mindhárom módban bukik, a szegmensen belüli egyoldali FD4-et is beleértve (SC10); a 2. csomópont +1e-3 eltolása (SC11); 5e-8 residual-sérülés (SC12). A P08 megtartja a négy kontrolltípust, de nem minden részletes részfeltételt. A kéregszélességi felismerés alapján az egyoldali h_t = 1e-3 FD4 kontroll nem fedheti le mind a hat szegmenst. Új a P08-ban: a negatív kontrollok csak akkor számítanak diszkriminációs evidenciának, ha a pozitív alapfutás előbb megfelel a P02–P06 feltételeknek.
- **Finomítás és stabilitás:** Az SC04–SC05 és a P05 ugyanazokat a toleranciákat [1e-8, 1e-9, 1e-10, 1e-11, 1e-12], ugyanazt a 100-szoros csökkenést 1e-8 és 1e-11 között, és ugyanazokat a max_step értékeket használja 1e-9 határral. Az SC04 ezen felül G03-SC <= 1e-8 értéket követelt minden tol <= 1e-9 esetén, és az öt érték egyediségét; a P05 ezeket kifejezetten nem ismétli meg. Az SC06–SC07 és a P06 megtartja ugyanazokat az R-, M-, b1- és csomópont-perturbációs határokat.
- **Globális hiba:** Az SC08 előírta a [3e-9, 3e-10, 3e-11, 3e-12, 3e-13] háttértoleranciákat és az R-re, M-re vonatkozó < 1e-9 becsült relatív hibát. A P07 ehelyett stabilitási vagy hibaterjedési indoklást követel (Richardson-típusú finomítás és lineáris BVP-kondicionáltság), és sem ezt a háttértolerancia-listát, sem ezeket a számszerű becslési határokat nem veszi át.
- **Környezetek és ellenőrzés:** A korábbi készlet környezetek közötti összevetési toleranciákat adott meg (defektus: relatív 0,25, abszolút 1e-10; megfigyelhetők: relatív 1e-9, abszolút 1e-12; eredeti reprodukció: abszolút 1e-9), és minden környezetben újraszámolást irányzott elő. A mostani P09 szétválasztja az elsődleges újraszámolást és a másodlagos tároltadat-ellenőrzést, és nem ad meg számszerű környezetek közötti összevetési toleranciát. Az SC13 (legalább 16 memóriabeli ellenőrző kontroll) és az SC14 (manifest-sértetlenség mint jelöltfeltétel) nem szerepel újra a P01–P09 között; a csak olvasó specifikációellenőrző továbbra is ellenőrzi a manifestet. A 2-es kilépési kód továbbra is összevetési eltérésre van fenntartva.

Ismertetési kiegészítés az átadás előtt (2027-01-01T18:20:37+01:00): ez az ismertetés és a kéregszélességre vonatkozó kifejezett bejegyzés bekerült a 18:11:29 CET-kor befagyasztott JSON-ba. Maguk a P01–P09 elfogadási feltételek nem változtak.

- JSON 18:11:29 CET-kor, az ismertetési kiegészítés előtt: SHA-256 `058c4187a76f0ad786be226f7ca829b1912a28c3dd641eeeb95f87808f528bde`
- Kiegészített JSON (`spec/g03_sc_spec_and_criteria_v1_0.json`): SHA-256 `7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488`

> **Ismeretelméleti figyelmeztetés:** A specifikáció és az elfogadási feltételek SHA-256 hashelése rögzíti a szöveget és módosítás-kimutatást ad a befagyasztás időpontjától kezdve, de **utólag NEM teszi a fenti eredmények ismeretében megfogalmazott kritériumokat ezektől függetlenné.** Ezek új, jóváhagyott G03-SC számítás előtt rögzített, nem pedig „vak” vagy adatfüggetlen előregisztrált feltételek.

## 2. Három objektum szétválasztása (Terv §2)

| Objektum | Mit mér? | Mire nem elég? |
|---|---|---|
| **1. Eredeti G03** | A rögzített FD4 (`h_t = 1e-3`) és az ODE jobb oldalának eltérése az eredeti pontkészleten | EOS-törésen átnyúlva nem tiszta integrátorhibamérő; sima tartományban is `1,678e-8` csonkítás |
| **2. Interpoláns-/szegmensdefektus** | A numerikus szegmens-interpoláns egzakt deriváltjának és az ODE jobb oldalának eltérése, megadott egyoldali határértékekkel | Önmagában NEM bizonyít globális egzaktmegoldás-hibakorlátot (`||Y - Y_exact||`) |
| **3. Fizikai BVP-bizonyíték** | ODE-residual, origó/perem/felszíni illesztés, csomóponti folytonosság, normalizálás és globális stabilitás/érzékenység együtt | Nem helyettesíthető egyetlen kis lokális residualszámmal |

## 3. A döntési jegyzőkönyv elemei (Terv §3.1–§3.4)

### 3.1 Az eredeti G03 kapu befagyasztása
- **Referencia SHA-256 hash-ek:**
  - `inputs/tal_sgr_bvp_core.py`: `e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207`
  - `inputs/m5d_reference_star_v1_1.json`: `25cfb5c25ebe4cfe190ae0d5ac984d7aa5501bf70dc40e30f175ca22fa170240`
  - `inputs/acceptance_criteria_g03_diagnozis_v1_0.json`: `c713bc9655399c7c291c3296b85fd1e02a0b31d80bd4515e4ef5a392e7de0f86`
  - `inputs/g03_diagnozis_results.json`: `bc092e8d575f9a3cea3e5f0bf4efce9e70656c289c218343c025bc7d2f882630`
  - Szerzői vizsgálati terv (`TAL_R02a_G03_kovetkezo_vizsgalati_terv_HU.md`): `6be5d732bf29ed78285f08cb0b5c153b6e47c5e210f825eb2a73b68d876aaf4e`
- **Négy állapotkomponens:** `Y = [w_t, p_t, b, q_t]^T`, ahol `p_t = r w_t'`, `q_t = r b'`.
- **Deriválási változó és egységek:** `t = ln(r / km)`; geometrikus egységek `G = c = 1` (hossz km-ben); `Y`, `dY/dt` és a residual `R(t)` dimenziótlan.
- **Pontkészlet:** `ti = np.linspace(ln r0, ln R, 1001)` a `ti[4:-4]` 993 belső ponton, és `te = np.linspace(ln R, ln(2400 R), 1001)` a `te[4:-4]` 993 külső ponton.
- **FD4 operátor:** `(-Y(t+2h) + 8Y(t+h) - 8Y(t-h) + Y(t-2h)) / (12 h)`, súlyok `[-1/12, 8/12, 0, -8/12, 1/12]`, lépésköz `h_t = 1e-3`.
- **Norma:** normálatlan abszolút maximum (`L_inf`) mind a 4 komponensre és minden belső+külső pontra.
- **Megőrzött státusz:** `0.0006336400706937403 > 1e-8` (**FAIL**), tartósan elkülönítve.

### 3.2 Regularitási állítás (analitikus levezetés a mag EOS-képleteiből)
Közvetlenül a `PiecewisePolytropeEOS`, `static_coeff`, `stable_log_coeffs` és `fun(t, Y)` képletekből (`inputs/tal_sgr_bvp_core.py`; szimbolikusan ellenőrizve a `scripts/verify_spec_package.py` szkriptben, solverfuttatás nélkül):
- **Minden nyílt SLy4 szegmens belsejében** `I_s = (t_{s-1}, t_s)` (`s = 1..6`) és a vákuum külső tartományban: az EOS, a háttér, az `M(t)` boost-együtthatómátrix és az egzakt `Y(t)` megoldás **`C^inf` (valós analitikus)**. A szokásos negyedrendű centrális hibaképlet `D_FD4[Y](t; h_t) - Y'(t) = -(h_t^4 / 30) Y^(5)(xi)` **KIZÁRÓLAG** akkor érvényes, ha az egész 5 pontos sablon `[t - 2h_t, t + 2h_t]` szigorúan egyetlen nyílt `I_s` szegmensen belül marad.
- **Mind az 5 belső SLy4 csomóponton** `t_k` (ahol `h(r_k) = h_{b,i}` és `Gamma` ugrik):
  - `dp/dh = eps + p` folytonos, tehát **`p(h) in C^1 \ C^2`** (`p''(h) = (eps+p)(1 + 1/c_s^2)` ugrik, mert `c_s^2 = Gamma*p/(eps+p)` ugrik).
  - `d(eps)/dh = (eps + p)/c_s^2` ugrik, tehát **`eps(h) in C^0 \ C^1`**.
  - A `static_coeff` képleteken át: `rho, n'', lambda', psi' in C^0 \ C^1`, míg `P in C^1 \ C^2`.
  - A `fun(t, Y) = M(t) Y` rendszerben: `M(t) in C^0 \ C^1`, ezért **`p_t, q_t in C^1 \ C^2`** (véges ugrás `p_t'', q_t''`-ben) és **`w_t, b in C^2 \ C^3`** (véges ugrás `w_t''', b'''`-ben).
  - **Minden rendű egyoldali derivált** (`Y^(m)(t_k^-)` és `Y^(m)(t_k^+)`) létezik és véges minden csomóponton.
- **Következmény törésponton átnyúló sablonokra:** A szokásos `O(h_t^4)` centrális hibaképlet **NEM ALKALMAZHATÓ**, ha `t_k in (t - 2h_t, t + 2h_t)`. A `[q_t'']_{t_k}` ugrás vezető **`O(h_t)`** sablonhibát okoz. A sima szegmensre mért negyedrendet tilos a törést átlépő sablonra kiterjeszteni.
- **Kéregszegmens-szélesség korlát:** A v1.0.1 diagnózis csomópont-sugarai alapján a 6. szegmens szélessége `ln(R/r_5) = 0,001397 < 4 * 1e-3 = 0,004`, ezért a `h_t = 1e-3` 5 pontos egyoldali FD4 sablon bele sem fér a 6. szegmensbe, míg a `h_t = 1e-5` (`4 h_t = 4e-5`) mind a 6 szegmensbe belefér. Ez a korlát a megszakadt próba ValueError hibájából vált ismertté a 18:11:29 CET befagyasztás előtt, és befolyásolta a P03 feltételt.

### 3.3 A diagnosztikai bizonyíték határa (v1.0.1)
- **Sablonhatásra vonatkozó számok:** `6,34e-4` csúcs a 2. csomópontnál kontra `1,678e-8` sima tartományban `h_t = 1e-3` mellett; ~4. rendű skálázódás sima pontokon (`h_t = 2e-3 -> 1e-3 -> 5e-4`).
- **Interpoláns-defektusra vonatkozó számok:** `3,11e-11` töréspont-bontott egzakt sűrű defektus és `1,85e-11 / 3,61e-11` bontatlan egzakt sűrű defektus `n_quad = 1000` mellett (`n_quad = 16000` mellett `2,02e-9`-re nőve).
- **Állítások, amelyekhez még NINCS evidencia:**
  - A két közeli FD4-maximum **NEM** additív vagy százalékos hibafelbontás.
  - **NINCS** globális egzaktmegoldás-hibakorlát (`||Y - Y_exact||`).
  - **NINCS** BVP stabilitási / hibaterjedési igazolás.
  - A `0/3/3` másodlagos környezeti eltérés oka (`5,54e-11` reprodukciós és `2,57e-3` átnyúlási eltérés NumPy 1.26.4 / SciPy 1.17.1 alatt) **NINCS** egyetlen könyvtárra elkülönítve.

### 3.4 A külön specifikáció következménye
Az eredeti `G03` és bármely szegmenskonzisztens tanúsítás (`G03-SC`) **külön specifikáció**. A residualoperátor vagy a pontkészlet bármely módosítása külön, szerző által jóváhagyott változás, és soha nem törölheti vagy írhatja át az eredeti `G03 = FAIL` eredményt.

## 4. A `G03-SC` jelölt specifikációja és rögzített feltételei (Terv §4)

Mind a 9 feltétel (`P01`–`P09`) rögzítve a `spec/g03_sc_spec_and_criteria_v1_0.json` fájlban:
- **P01:** Egymás melletti közlés ugyanabban a `t = ln r` változóban, 4 komponensre, dimenziótlan `L_inf` normával, az eredeti `G03 = FAIL` megőrzésével. Nincs csendes norma- vagy egységváltás.
- **P02:** Lokális interpoláns-defektus `<= 1e-8` külön közölve a sima belső szegmensekre, a 10 kifejezett kétoldali csomóponti határértékre (`t_k^-, t_k^+`) és a külső rácsra.
- **P03:** Független szegmensen belüli 5 pontos FD4 keresztellenőrzés `h_t = 1e-5` mellett (`<= 1e-8`, `<= 5e-10` egyezés), dokumentálatlan pontkihagyás nélkül (mind a 6 szegmens szélessége `>= 4 h_t`).
- **P04:** A tényleges illesztési feltételek külön mérése: csomóponti állapotfolytonosság `<= 1e-14`, felszíni illesztési residual `<= 1e-11`, origó- és aszimptotikus peremhibák.
- **P05:** Integrálási felbontás és tolerancia hatásának külön mérése (`tol in [1e-8..1e-12]` legalább `100x` csökkenéssel `1e-8` és `1e-11` között; `max_step in [0.08..0.005]` `<= 1e-9` mellett).
- **P06:** Megfigyelhetők stabilitása (`|dR|/R <= 1e-9`, `|dM|/M <= 1e-10`, `|db1|/|b1| <= 1e-8`) és csomópont-perturbációs érzéketlenség (`+/-1e-12` `t`-ben, eltolódás `<= 1e-9`).
- **P07:** Bármely globális hibára vonatkozó állításhoz kifejezett stabilitási / hibaterjedési indoklás szükséges (Richardson-típusú finomítás + lineáris BVP kondicionáltság), becslésként és nem bizonyításként feltüntetve.
- **P08:** A pozitív alapfutásnak valóban meg kell felelnie a `P02`–`P06` kapuknak, mielőtt a célzott negatív kontrollok (szegmentálás elhagyása, FD4 `h_t = 1e-3`, eltolt csomópont `+1e-3`, sérült residual `+5e-8`) diszkriminációs evidenciának számítanak.
- **P09:** Az elsődleges környezet (Python 3.13.5 / NumPy 2.5.4 / SciPy 1.18.1) újraszámolási és a másodlagos környezetek (NumPy 1.26.4 / SciPy 1.17.1) tároltadat-ellenőrzési szerepe szigorúan külön marad.

## 5. Rendezhetőségi feltételek (Terv §5) és tervezett minimális számítási lista

A G03 csak akkor tekinthető rendezettnek, ha: (1) egyértelmű a tanúsított objektum, (2) rögzítettek a regularitási feltételek és a csomópont-kezelés szabályai dokumentálatlan pontkihagyás nélkül, (3) jóváhagyott pozitív és érvényes célzott negatív evidencia támasztja alá, és (4) minden definícióváltozás szerzőileg jóváhagyott és visszakövethető, az eredeti `G03 = FAIL` megőrzésével.

### Tervezett minimális számítási lista — **NEM FUTTATVA (külön szerzői jóváhagyást igényel)**
Hatókör: **KIZÁRÓLAG a meglévő M5-d SLy4 `1,40 M_sun` benchmark** (új kalibrált referencia-csillag nem indul):
- **M1 [NEM FUTTATVA]:** Egymás melletti eredeti G03 és G03-SC a meglévő M5-d benchmarkon, elkülönítve a sima szegmenseket, a 10 kétoldali csomóponti határértéket, a külső tartományt, a csomóponti folytonosságot és a felszíni illesztést.
- **M2 [NEM FUTTATVA]:** Független szegmensen belüli 5 pontos FD4 keresztellenőrzés `h_t = 1e-5` mellett mind a 6 szegmensen (0 elhagyott pont).
- **M3 [NEM FUTTATVA]:** Külön `tol` (`1e-8..1e-12`), `max_step` (`0.08..0.005`) és csomópont-perturbációs (`+/-1e-12`) futások.
- **M4 [NEM FUTTATVA]:** Globális hibabecslés BVP kondicionáltsági/stabilitási indoklással (becslésként, nem bizonyításként).
- **M5 [NEM FUTTATVA]:** Célzott negatív kontrollok, diszkriminációs evidenciaként kizárólag az M1–M3 pozitív alapfutás sikere után értékelve.
- **M6 [NEM FUTTATVA]:** Többkörnyezetes futtatás az elsődleges újraszámolási és a másodlagos tároltadat-ellenőrzési szerepek szétválasztásával.
