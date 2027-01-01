# TAL R02a — G03-döntési jegyzőkönyv és G03-SC specifikáció (v1.1)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- **Dokumentumtípus:** Műszaki specifikáció / döntési jegyzőkönyv (nem lektorált)
- **Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **AI-közreműködési nyilatkozat:** A v1.1 javításai, a dátumozott operatív kiegészítés, a csak olvasó ellenőrző módosításai és a kétnyelvű formázás AI-támogatással, szerzői irányítás alatt készültek. Minden fizikai, módszertani és kapuelfogadási döntés kizárólag a szerzőé.
- **Verzió / Dátum:** v1.1 — 2027-01-01
- **Hatókör:** Csak specifikáció. ODE-, BVP-, lövőmódszeres, referencia-csillag-, EOS-rács- vagy sigma_A^(3)-számítás nem fut. Ez a dokumentum nem végrehajtási engedély.

## Státusz

Az eredeti G03 továbbra is **FAIL**: shooting_pointwise_ode_defect = 0.0006336400706937403 > 1e-8. A G03-SC javasolt, nem elfogadott helyettesítő kapu. Jelöltszámítás nem indul. Az M1–M6 és a jövőbeli futtató **nem futott, külön szerzői jóváhagyást igényel**.

A friss, csak olvasó ellenőrző naplói **NEM** a G03-SC numerikus validációja.

## Viszony a v1.0-hoz

Ez új, külön v1.1 példány. A v1.0 csomag változatlanul megmarad. A v1.0 JSON, benne a P01–P09 szöveggel, változatlan másolatként szerepel: spec/g03_sc_spec_and_criteria_v1_0.json, SHA-256 7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488. A korábbi, 18:11:29 CET időpontú JSON hash-e 058c4187a76f0ad786be226f7ca829b1912a28c3dd641eeeb95f87808f528bde történeti rögzítés marad. A P01–P09 szöveget itt nem írjuk át. Az alábbi módszertani döntések újak, 2027-01-01-jén **18:58 CET = 17:58 UTC** időpontban lettek közölve. Nem állítjuk, hogy a v1.0-ban már rögzítve voltak, és nem állítjuk, hogy a feltételek fennállnak majd.

## SC-R1 — Közvetlen javítások

Az inputs/tal_sgr_bvp_core.py háttérállapota [nu, n, h, phi, psi, ...]. A jobb oldal [n, npp, ...] értéket ad vissza, tehát **nu' = n és n' = npp**. Az npp név az n' mennyiséget jelöli, nem az n'' mennyiséget.

Garantált állítás: **n eleme C¹-nek és nu eleme C²-nek**. A többletsimaság nincs kizárva.

A v1.0 megfogalmazás, amely az n'' mennyiséget a C⁰ \ C¹ mennyiségek közé sorolta, valamint a v1.0 JSON nu ∈ C³\C⁴ és n ∈ C²\C³ osztályai az npp nevet n''-ként azonosították. Ez az azonosítás egy deriválási renddel el van tolva.

A többi komponensnél a garantált regularitás és az élesség különválik. Mivel M és Y folytonos,

[Y'']_{t_k} = [M']_{t_k} Y(t_k).

Egy adott komponens nemzérus ugrásához az szükséges, hogy a [M']Y(t_k) megfelelő komponense ténylegesen nemzérus legyen. Ezt nem következtetjük automatikusan az EOS-törésből. A törést átlépő sablon nemzérus O(h) vezető együtthatója ehhez a nemzérus komponensugráshoz és a sablonnak a csomóponthoz viszonyított helyzetéhez kötött. Az az állítás megmarad, hogy a sima O(h⁴) képlet törésen átlépve nem általánosan alkalmazható.

A csak olvasó ellenőrző az EOS termodinamikai azonosságait, az SLy4 tábla p és eps folytonosságát, a hangsebességugrást és a tárolt szegmensszélességeket ellenőrzi, a hash-ekkel, a JSON-konzisztenciával és a manifesttel együtt. Nem bizonyítja a háttér → M → komponensenkénti ugrás láncot, a nu/n osztályállítást vagy az FD4 maradéktételt. A 3.2 szakasz egészét nem nevezzük szimbolikusan ellenőrzöttnek.

## SC-M1 — A fájllista tördelése

A két v1.0 PDF 5. oldalán a fájllista hosszú fájlnevei kifutottak a jobb oldali lapélre. A v1.1 PDF-ekben a fájllista soronként egy tördelhető fájlnév.

## Operatív kiegészítés — 18:58 CET = 17:58 UTC

Ezek 2027-01-01 **18:58 CET = 17:58 UTC** időpontjának új módszertani döntései. A megőrzött P01–P09 szöveget nem változtatják meg. Egy későbbi, külön jóváhagyott jelöltszámítás operatív szabályait rögzítik. Nem állítják, hogy a feltételek fennállnak majd.

### 3.1 Pontkészlet

Minden I_s = (a_s, b_s) szegmensen:

t_{s,j} = a_s + (j/1000) (b_s − a_s), j = 1, …, 999.

Ez **6 × 999 = 5994** belső pont, mind a hat szegmens lefedésével. A j = 1 és j = 999 pontok szigorúan a nyílt szegmens belsejében vannak.

Külső tartomány: a meglévő 1001 pontos külső rács [4:-4] része, **993 pont**.

Az 5 belső EOS-törés 10 egyoldali határértéke külön szerepel. Nem helyettesítjük őket önkényes t_k ± δ mintákkal. Kiolvasás: a t_k belső törésnél a bal oldali határérték a t_k-nál végződő szegmens sűrű interpolánsát és EOS-ágát használja, t_k-ban kiértékelve; a jobb oldali határérték a t_k-nál kezdődő szegmens sűrű interpolánsát és EOS-ágát használja, t_k-ban kiértékelve.

Az origó-, felszíni és aszimptotikus peremadatok külön csatornában maradnak.

Ez **új jelölt-kiértékelési rács**. Az eredeti G03 993+993 pontja és FAIL eredménye érintetlen. Pontot utólag elhagyni tilos.

### 3.2 FD4

h_t = 1e-5. Minden nyílt szegmensbeli ponton a választási sorrend:

1. centrális 5 pontos sablon, ha minden csomópontja szigorúan a szegmensben van;
2. különben 5 pontos előre-sablon, ha belefér;
3. különben 5 pontos hátra-sablon, ha belefér;
4. különben név szerint azonosított sablon-lefedési elutasítás, soha nem néma kihagyás.

A standard negyedrendű 5 pontos együtthatók, h = h_t mellett:

- Centrális: (−Y(t+2h) + 8 Y(t+h) − 8 Y(t−h) + Y(t−2h)) / (12 h)
- Előre: (−25 Y(t) + 48 Y(t+h) − 36 Y(t+2h) + 16 Y(t+3h) − 3 Y(t+4h)) / (12 h)
- Hátra: (25 Y(t) − 48 Y(t−h) + 36 Y(t−2h) − 16 Y(t−3h) + 3 Y(t−4h)) / (12 h)

Ugyanez a szabály vonatkozik a külső tartományra.

A P02-adatok 10 csomóponti határértéke nem válik szegmensbeli FD4-ponttá. A P03 lefedettségét e két ponthalmaz összemosása nélkül kell közölni.

Az egyezés azonos pontokon, pontonként mérendő:

max_{t,j} |R_FD4,j(t) − R_dense,j(t)| ≤ 5e-10.

Mindkét defektus saját maximumára külön megmarad a ≤ 1e-8 határ. Nincs relatív normalizálás, és nincs más komponens vagy egység.

### 3.3 Az FD4 Y-értékei

Külön végponti integrálási mintavételből származnak, **nem** a vizsgált boost-interpolánsból. A stencilcsomópontok rendezett uniója előre ismert; a külön boost-integrálás tényleges integrációs végpontjaihoz tartozó állapotok szolgáltatják a mintákat. A vizsgált sűrű boost-megoldás ezekhez a mintákhoz nem hívható meg. Az induló adatok a rögzített perem- és normalizálási konstrukcióból származnak.

A dense_output=False vagy a t_eval önmagában nem bizonyítja, hogy a minták nem interpolációból származnak. A későbbi implementációnak ténylegesen a végpontig kell integrálnia, és a natív végponti értéket kell kiolvasnia.

Ez a vizsgált interpolánstól független mintavétel, **nem** minden szempontból független fizikai/BVP-validáció: az egyenletmag, a háttér, az EOS és a peremkonstrukció közös lehet.

Külön út: DOP853, a mag rtol = 0.02·tol és atol = 1e-5·tol leképezésével, tol = 1e-12 mellett. Kért rtol = 2e-14, kért atol = 1e-17. A SciPy validate_tol a 100·eps alatti rtol értéket megemeli. Float64 esetén 100·eps = 2.220446049250313e-14. Mivel 2e-14 < 2.220446049250313e-14, az alkalmazott rtol 2.220446049250313e-14, ha ez az alsó korlát érvényes; az atol 1e-17 marad. Ezt az alsó korlátot a SciPy 1.18.1 és a SciPy 1.17.1 forrásából olvastuk. Integrálás nem futott. A későbbi implementációnak naplóznia kell a ténylegesen alkalmazott rtol és atol értékeket.

### 3.4 P05

A söprések alatt a háttér és az EOS-töréspontok közösek és rögzítettek. A háttérhibát a P07 külön kezeli.

D(τ, s) a P02 összes jelentett helyén — sima belső pontok, a 10 egyoldali csomóponti érték, külső pontok — vett négykomponensű abszolút residualmaximum, ahol τ a mag tol paramétere, s = max_step.

Toleranciasöprés: s = 0.005 rögzített; τ = 1e-8, 1e-9, 1e-10, 1e-11, 1e-12. A D sorozat legyen nemnövekvő, és D(1e-11, 0.005) ≤ D(1e-8, 0.005)/100. A két végpont és az esetleges zérusértékek nyersen is közlendők. A 0/0 arány nem 100× csökkenési evidencia.

Lépésközsöprés: τ = 1e-12 rögzített; s = 0.08, 0.04, 0.02, 0.01, 0.005, referencia s = 0.005. A residualvektorok pontonkénti különbségének legnagyobb abszolút komponense legyen ≤ 1e-9 minden söprési értéknél.

Mindkét söprés ugyanazt az előre rögzített pontkészletet használja, és a tényleges rtol/atol értékeket naplózni kell.

Ez nem ígéret arra, hogy a feltételek fennállnak majd. Ha nem állnak fenn, a P05 sikertelen, utólagos lazítás nélkül.

### 3.5 P08

| Kontroll | Elvárt őr | A jövőbeli futtató hibakategóriája | Mit igazolhat? |
|---|---|---|---|
| (a) Az EOS-törések szerinti integrációs bontás elhagyása | PARTITION_STRUCTURE_GUARD | STRUCTURAL_PARTITION_REJECTION | az előírt eljárás hiányát; nem garantált 1e-8 numerikus bukást |
| (b) FD4 lépés h_t = 1e-3 | STENCIL_COVERAGE_GUARD | STENCIL_COVERAGE_REJECTION | a keskeny szegmenshez alkalmatlan sablon elutasítását |
| (c) A második belső töréshely +1e-3 eltolása t-ben | PARTITION_TRUE_KNOT_GUARD | PARTITION_KNOT_MISMATCH | a hibás töréshely felismerését, nem előre megígért residualnagyságot |
| (d) +5e-8 hozzáadása az első belső szegmens első kiértékelési pontjának q_t-egyenletéhez tartozó nyers residualhoz | P02_RESIDUAL_THRESHOLD_GUARD | P02_THRESHOLD_REJECTION | tényleges numerikus küszöb-elutasítást |

A (c) kontroll a bontást a kanonikus EOS-töréshely-generálás valódi töréshelyéhez hasonlítja. Az engedélyezett ±1e-12 érzékenységi próba külön, név szerint jelölt eset, KNOT_SENSITIVITY_PROBE_PM_1E-12, nem általános kivétel.

Tetszőleges kivétel vagy ValueError nem kontrollsiker. Ezek a kontrollok csak a P02–P06 feltételeket kielégítő pozitív alapfutás után értékelhetők diszkriminációs evidenciaként. A három strukturális/alkalmassági és az egy numerikus kontroll nem négy független numerikus hibabizonyíték.

## A döntés időpontjában már ismert eredmények

A **18:58 CET = 17:58 UTC** döntések az alábbi eredmények ismeretében születtek:

- elfogadott G03-diagnózis v1.0.1: eredeti G03 FAIL 0.0006336400706937403; sima tartományú FD4-csonkítás h_t = 1e-3 mellett 1.6776598152357103e-8; töréspont-bontott egzakt sűrű defektus 3.105776746892275e-11; egyoldali FD4 h_t = 1e-5 mellett 2.7695179483089305e-11; |dR| = 1.226183599101205e-10 km; |dM| = 4.720668300706166e-13 km; háromkörnyezetes eredmény 0 / 3 / 3;
- a 18:00–18:06 CET megszakadt próba, amely nem írt ki jelölt-eredmény JSON-t;
- a kéregszélességi felismerés: a legkülső, t-ben 0.001397 széles kéregszegmensbe nem fér bele a h_t = 1e-3 lépésközű, 5 pontos egyoldali FD4 sablon;
- a v1.0 audit SC-R1, SC-R2 és SC-M1 tételei.

Ezek rögzítése nem teszi a döntéseket ezektől az eredményektől függetlenné.

## Megőrzött történeti dokumentumok

- spec/g03_sc_spec_and_criteria_v1_0.json — változatlan v1.0 kritérium-JSON, SHA-256 7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488
- spec/G03_SC_decision_protocol_and_spec_EN.md és spec/G03_SC_dontesi_jegyzokonyv_es_specifikacio_HU.md — változatlan v1.0 Markdown specifikációk
