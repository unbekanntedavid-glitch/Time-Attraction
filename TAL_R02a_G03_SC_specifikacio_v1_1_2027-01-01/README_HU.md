# TAL R02a — G03-döntési jegyzőkönyv és G03-SC specifikáció (v1.1)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- **Verzió / Dátum:** v1.1 — 2027-01-01
- **Az operatív kiegészítés időbélyege:** 18:58 CET = 17:58 UTC
- **Hatókör:** Csak specifikáció. ODE-, BVP-, lövőmódszeres, referencia-csillag-, EOS-rács- vagy sigma_A^(3)-számítás nem fut.

## v1.1 státusz

Az eredeti G03 továbbra is **FAIL** (0.0006336400706937403 > 1e-8). A G03-SC javasolt, nem elfogadott helyettesítő kapu. Jelöltszámítás nem indul. Az M1–M6 és a jövőbeli futtató nem futott, külön szerzői jóváhagyást igényel.

A friss, csak olvasó ellenőrző naplói **NEM** a G03-SC numerikus validációja.

Ez új, külön példány. A v1.0 csomag változatlanul megmarad. A v1.0 JSON, benne a P01–P09 szöveggel, változatlan másolat (SHA-256 7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488). A 18:58 CET = 17:58 UTC időpont új módszertani döntéseit nem állítjuk a v1.0-ban már rögzítettnek, és nem állítjuk, hogy a feltételek fennállnak majd.

## Mit változtat a v1.1

- **SC-R1:** nu' = n és n' = npp. Az npp név az n' mennyiséget jelöli, nem az n'' mennyiséget. Garantált: n eleme C¹-nek és nu eleme C²-nek; a többletsimaság nincs kizárva. A többi komponensnél a nemzérus ugráshoz a [M']Y(t_k) megfelelő komponensének ténylegesen nemzérusnak kell lennie, és a törést átlépő sablon nemzérus O(h) vezető együtthatója ehhez az ugráshoz és a sablon helyzetéhez kötött. Az ellenőrző az EOS-azonosságokat, a tábla folytonosságát, a hangsebességugrást és a szélességeket ellenőrzi. Nem bizonyítja a háttér → M → ugrás láncot, és a 3.2 szakasz egészét nem nevezzük szimbolikusan ellenőrzöttnek.
- **SC-M1:** a PDF-ek fájllistáinak hosszú fájlnevei tördelve vannak, soronként egy tördelhető fájlnév.
- **SC-R2, operatív kiegészítés, 18:58 CET = 17:58 UTC:** új jelölt-pontkészlet, 6×999 = 5994 belső pont, 993 külső pont és 10 egyoldali csomóponti határérték; FD4 h_t = 1e-5 mellett, centrális, majd előre, majd hátra 5 pontos sablonnal, különben név szerinti lefedési elutasítással; az FD4 Y-értékei külön végponti integrálásból, DOP853-mal, nem a vizsgált boost-interpolánsból; P05 tolerancia- és lépésközsöprés nyers végpontokkal; P08 kontrollok név szerinti őrökhöz és a jövőbeli futtató hibakategóriáihoz rendelve.

Részletek: spec/G03_SC_dontesi_jegyzokonyv_es_specifikacio_v1_1_HU.md és spec/g03_sc_spec_and_criteria_v1_1.json.

## Ellenőrzés

A csomag gyökeréből:

    python3 scripts/verify_spec_package.py

Az ellenőrző csak olvasó. A naplói nem a G03-SC numerikus validációja. Az eredeti G03 továbbra is FAIL. Jelöltszámítás nem indul.

---

## Megőrzött v1.0 README szöveg

# TAL R02a — G03-döntési jegyzőkönyv és G03-SC specifikáció (v1.0)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- **Dokumentumtípus:** Műszaki specifikáció / döntési jegyzőkönyv (nem lektorált)
- **Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **AI-közreműködési nyilatkozat:** Az analitikus leírás, a szimbolikus regularitás-ellenőrző szkript és a kétnyelvű formázás AI-támogatással, szerzői irányítás alatt készült. Minden fizikai, módszertani és kapuelfogadási döntés kizárólag a szerzőé.
- **Verzió / Dátum:** v1.0 — 2027-01-01
- **Hatókör:** **Csak specifikáció.** E csomagban semmilyen ODE-, BVP-, lövőmódszeres vagy csillag-solver futtatás nem történik. Bármely G03-SC jelöltszámítás külön, kifejezett szerzői jóváhagyást igényel.

## Az eredeti G03 státusza és a befagyasztáskor már ismert eredmények

- **Eredeti `G03`:** `shooting_pointwise_ode_defect = 0.0006336400706937403 > 1e-8` (**FAIL**), változatlanul megőrizve.
- **A kritériumok befagyasztásakor már ismert eredmények:**
  1. Az elfogadott G03-diagnózis v1.0.1 (`inputs/g03_diagnozis_results.json`, SHA-256 `bc092e8d...`): töréspont-bontott egzakt sűrű defektus `3,11e-11` (`3.105776746892275e-11`), egyoldali FD4 `h_t = 1e-5` mellett `2,77e-11` (`2.7695179483089305e-11`), sima tartományú FD4 csonkítás `h_t = 1e-3` mellett `1,678e-8` (`1.6776598152357103e-8`), `|dR| = 1,23e-10 km`, `|dM| = 4,72e-13 km`, valamint a `0 / 3 / 3` háromkörnyezetes eredmény (elsődleges Python 3.13.5 / NumPy 2.5.4 / SciPy 1.18.1 kilépés 0; két másodlagos NumPy 1.26.4 / SciPy 1.17.1 környezet újraszámolása kilépés 3, tároltadat-ellenőrzése kilépés 0).
  2. A 18:05-ös hatókör-módosítás előtti megszakított próba (2027-01-01, 18:00–18:06 CET): egy vázlatos szkript 6 hibás/megszakított indítása; egyetlen jelölt-eredmény JSON sem íródott ki, minden vázlatfájl változatlanul, külön SHA-256 listával és időbélyegekkel megőrzésre került e csomagon kívül.
- **Ismeretelméleti figyelmeztetés:** Az elfogadási feltételek SHA-256 hashelése rögzíti a szöveget és módosítás-kimutatást ad a befagyasztás időpontjától, de **utólag NEM teszi a fenti eredmények ismeretében megfogalmazott kritériumokat ezektől függetlenné.**

**A megszakadt próbából ismert eredmény: a legkülső kéregszegmens szélessége.** A 18:11:29 CET befagyasztás előtt a megszakadt próbafuttatásból egy további eredmény is ismertté vált: 18:05 CET-kor a próba ValueError hibával leállt (szegmensszélesség 0.0013969106504787554 < 4*ht = 0.004). A legkülső, t-ben 0,001397 széles SLy4 kéregszegmensbe nem fér bele a h_t = 1e-3 lépésközű, 5 pontos egyoldali FD4 sablon. Ez a felismerés befolyásolta a specifikációt: a regularitási állítás rögzíti ezt a szélességi korlátot, a P03 megköveteli, hogy a h_t = 1e-5 keresztellenőrzés mind a 6 szegmensbe beleférjen (szélesség >= 4*h_t = 4e-5), és a specifikáció tiltja a pontok vagy keskeny szegmensek dokumentálatlan elhagyását. Kiderült, hogy a h_t = 1e-3 lépésközű, 5 pontos egyoldali FD4 ellenőrzés nem végezhető el mind a hat szegmensen.

## Felváltott korábbi befagyasztás (2027-01-01, 18:00:11 CET)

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

## Gyors ellenőrzés (csak olvasás, 0 ODE/BVP solver)

```bash
python3 scripts/verify_spec_package.py
```

Ellenőrzi a referencia-bemenetek SHA-256 hash-eit, a JSON belső konzisztenciáját, a szimbolikus és algebrai EOS-regularitási levezetést (`sympy` és `PiecewisePolytropeEOS`, solverfuttatás nélkül), valamint a csomag SHA-256 manifestjét (`18/18` ellenőrzés).

## A csomag tartalma

- `TAL_R02a_G03_SC_specifikacio_v1_0_HU.pdf` / `_EN.pdf` — Kétnyelvű döntési jegyzőkönyv és specifikáció (CC BY-NC 4.0 licenc az 1. oldalon és minden oldal láblécében).
- `spec/g03_sc_spec_and_criteria_v1_0.json` — Géppel olvasható specifikáció és rögzített elfogadási feltételek (`SHA-256: 7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488`).
- `spec/G03_SC_dontesi_jegyzokonyv_es_specifikacio_HU.md` / `spec/G03_SC_decision_protocol_and_spec_EN.md` — Kétnyelvű Markdown specifikációk.
- `scripts/verify_spec_package.py` — Csak olvasó hash-, konzisztencia-, szimbolikus/algebrai regularitás- és manifest-ellenőrző (ODE/BVP megoldás nélkül).
- `inputs/tal_sgr_bvp_core.py`, `inputs/m5d_reference_star_v1_1.json`, `inputs/acceptance_criteria_g03_diagnozis_v1_0.json`, `inputs/g03_diagnozis_results.json` — Változatlan, befagyasztott referencia-bemenetek.
- `README_HU.md`, `README_EN.md`, `CHANGELOG_EN_HU.md`, `LICENSE_CC_BY_NC_4_0.txt`, `requirements.txt`, `SHA256SUMS_G03_SC_specifikacio_v1_0`.

*(Megjegyzés: maga a CC BY-NC 4.0 licenc benne van a ZIP-ben a `LICENSE_CC_BY_NC_4_0.txt` fájlban, a PDF-ekben és a README-kben; kizárólag a kimásolható Zenodo/Academia metaadat-szövegfájl marad a ZIP-en kívül.)*
