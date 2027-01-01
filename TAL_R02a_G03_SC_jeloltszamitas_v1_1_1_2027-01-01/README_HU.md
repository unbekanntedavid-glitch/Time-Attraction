# TAL R02a — G03-SC jelöltszámítás (v1.1.1)

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
**Dokumentumtípus:** Jelentés / Műszaki feljegyzés (nem lektorált)
**Verzió:** v1.1.1 (2027-01-01; kizárólag dokumentációs javítás)
**Licenc:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
**Kapcsolódó verzió:** A G03-SC v1.1 csomag új verziója (a v1.1 változatlanul megőrizve; ZIP SHA-256 `594fb7e13cad9e655d404a6f3953742fc9521e569d48b780d61953b846707839`; Zenodo DOI-ja még nem ismert). Korábbi verzió: G03-SC v1.0.1 (Zenodo 25875487, DOI `10.5281/zenodo.25875487`).
**AI-közreműködési nyilatkozat:** A v1.1 futtató megvalósításában, a többkörnyezetű futtatásban, a diagnosztikai konvergencialétra elemzésében, a csomagolásban és a kétnyelvű szövegezésben a Grok Bot segített a szerző kifejezett jóváhagyásával; a kizárólagos szerzőség, a fizikai választások, a reziduumdefiníció és a G03 lezárási döntései kizárólag Szabolcsi Dávidéi.

---

A v1.1.1 kizárólag a dokumentációt és a lezárási javaslat értékelését javítja (SC11-C01, SC11-C02; lásd `ERRATUM_v1_1_1_HU.md`). Nem történt új megoldó-, BVP- vagy többkörnyezetű számítás. Minden numerikus eredmény a v1.1 futásaiból származik.

## 1. Hatókör és előre rögzített hipotézis-nyilatkozat

> „A következő vizsgálat a háttérpontatlanság hipotézisét teszteli, változatlan elfogadási küszöbökkel. Az eredménytől függően a hibaforrásra és a G03 lezárhatóságára külön következtetünk. Sem egyetlen PASS, sem egy újabb FAIL nem dönti el önmagában az okot. A következő referenciacsillag-/σ_A^(3)-számítás csak a szükséges G03-feltételek igazolt kielégítése után indul.”

- **Előre rögzítés befagyasztása:** A `spec/g03_sc_spec_and_criteria_v1_2.json` fájl `2027-01-01T21:56:52+01:00` (Europe/Zurich, UTC+1) időpontban, a `scripts/run_g03_sc_candidate_v1_1.py` és a `results/runner_freeze_record_v1_1.json` fájlok `2027-01-01T22:00:02+01:00` (Europe/Zurich, UTC+1) időpontban, minden v1.1 futás előtt befagyasztásra kerültek.
- **Elsődleges döntési paraméterváltozás:** `base_bg_rtol = 3e-13` (a v1.0/v1.0.1-beli `3e-12` szigorítása). Az összes elfogadási küszöb, összehasonlítási tolerancia és P01–P08 kapudefiníció **változatlan** a v1.1 specifikációhoz képest (köztük P06 `dM_rel <= 1e-10`, `dR_rel <= 1e-9`, `db1_rel <= 1e-8`). Ez nem izolált változtatás volt; lásd a 8. szakaszt.
- **Előzetes ismeret közzététele:** A v1.1 terv a tárolt v1.0/v1.0.1 FAIL (`P06 dM_rel = 5,731e-10` elsődleges, `5,746e-10` sec1/sec2) és a 21:47 CET-es P07 háttérfinomítási megfigyelés (`5,205e-10` a `3e-12` szinten, nem monoton sor) ismeretében készült.
- **Állítások elkülönítése:** Az eredeti G03 (`shooting_pointwise_ode_defect = 0,0006336400706937403 > 1e-8`, csúcsa 2,74 m-re a 2. SLy4 EOS csomóponttól) továbbra is **FAIL**, soha nem minősül át. Egy P06 PASS vagy G03-SC jelöltkapu PASS önmagában **NEM** zárja le az eredeti G03-at; a lezárás és a reziduumdefiníció Szabolcsi Dávid szerzői döntése marad.
- **Összefoglaló megállapítás:** **P06 rendezve; az egész G03 lezárása még nem igazolt.** Az eredeti G03 FAIL (0.0006336400706937403 > 1e-8) történeti eredmény marad. A referenciacsillag- és a σ_A^(3)-számítás továbbra is zárolt. Ez az ellenőrzés és dokumentációs javítás nem nyitja újra a DE7 v1.3.2-t.

---

## 2. Kapunkénti eredmények három környezetben (base_bg_rtol = 3e-13)

| Kapu | elsődleges (`Python 3.13.5 / NumPy 2.5.4 / SciPy 1.18.1`) | sec1 (`Python 3.12.16 / NumPy 1.26.4 / SciPy 1.17.1`) | sec2 (`Python 3.12.3 / NumPy 1.26.4 / SciPy 1.17.1`) | Küszöb / Szabály |
|---|---|---|---|---|
| **P01** | PASS (eredeti G03 FAIL `6,3364007e-4` reprodukálva, eltérés `0,0`) | PASS (eredeti G03 FAIL repro `6,3363999e-4`) | PASS (eredeti G03 FAIL repro `6,3363999e-4`) | Eredeti G03 FAIL marad (`> 1e-8`) |
| **P02** | PASS (`int=3,154e-11`, `csomópont=1,193e-15`, `külső=5,954e-14`) | PASS (`int=3,153e-11`, `csomópont=1,582e-15`, `külső=6,861e-14`) | PASS (`int=3,153e-11`, `csomópont=1,582e-15`, `külső=6,861e-14`) | `<= 1e-8` |
| **P03** | PASS (`fd4=2,073e-10`, `egyezés=2,073e-10`, `eldobott=0`) | PASS (`fd4=1,555e-10`, `egyezés=1,555e-10`, `eldobott=0`) | PASS (`fd4=1,555e-10`, `egyezés=1,555e-10`, `eldobott=0`) | `fd4 <= 1e-8`, `egyezés <= 5e-10` |
| **P04** | PASS (`csomópont_folyt=0,0`, `felszín=1,110e-16`) | PASS (`csomópont_folyt=0,0`, `felszín=1,665e-16`) | PASS (`csomópont_folyt=0,0`, `felszín=1,665e-16`) | `<= 1e-14`, `<= 1e-11` |
| **P05** | PASS (`mono=True`, `100x=True`, `lépés_diff=2,995e-11`) | PASS (`mono=True`, `100x=True`, `lépés_diff=2,995e-11`) | PASS (`mono=True`, `100x=True`, `lépés_diff=2,995e-11`) | Monoton, `>=100x`, `<=1e-9` |
| **P06** | **PASS** (`dR=9,166e-12`, `dM=5,260e-11`, `db1=4,715e-12`) | **PASS** (`dR=2,468e-12`, `dM=5,391e-11`, `db1=5,529e-12`) | **PASS** (`dR=2,468e-12`, `dM=5,391e-11`, `db1=5,529e-12`) | `dR<=1e-9`, `dM<=1e-10`, `db1<=1e-8` |
| **P07** | PASS* (`cond2=5,663`, `becs_hiba=9,715e-6`; **csak heurisztika**) | PASS* (`cond2=5,663`, `becs_hiba=9,713e-6`; **csak heurisztika**) | PASS* (`cond2=5,663`, `becs_hiba=9,713e-6`; **csak heurisztika**) | Csak végesség; **NEM igazolt korlát** |
| **P08** | **PASS** (értékelve; 4/4 kontroll elutasította a várt hibát) | **PASS** (értékelve; 4/4 kontroll elutasította a várt hibát) | **PASS** (értékelve; 4/4 kontroll elutasította a várt hibát) | Értékelhető ha P02–P06 PASS; 4/4 |
| **Kód** | **0** | **0** (összehasonlítás elsődlegessel: PASS) | **0** (összehasonlítás elsődlegessel: PASS) | `0`=jelölt PASS, `3`=kapubukás |

---

## 3. Referenciacsillag-eltolódások és pontos P06-összehasonlítás (base_bg_rtol = 3e-13)

Az elsődleges környezetben számított M5-d bontás nélküli referencia (`R = 11,706074277470979 km`, `M = 2,0672673224134996 km`, `b1 = 2,554943475110334`) **nem** kerül észrevétlenül lecserélésre.

- **primary_py3135:**
  - `R_km`: szegmentált `11.706074277363676` vs bontatlan `11.706074277470979`, előjeles `-1.0730261124081153e-10 km`, rel `9.16640444075446e-12`
  - `M_metric_km`: szegmentált `2.067267322304756` vs bontatlan `2.0672673224134996`, előjeles `-1.0874368072677498e-10 km`, rel `5.260262160958389e-11`
  - `b1`: szegmentált `2.5549434750982867` vs bontatlan `2.554943475110334`, előjeles `-1.2047252084812499e-11`, rel `4.715271473586023e-12`
- **sec1_py31216_np1264 és sec2_py3123_np1264:**
  - `R_km`: szegmentált `11.706074277363683` vs bontatlan `11.706074277334789`, előjeles `+2.8894220349684474e-11 km`, rel `2.4683100128306243e-12`
  - `M_metric_km`: szegmentált `2.067267322304744` vs bontatlan `2.0672673224161944`, előjeles `-1.1145040446081111e-10 km`, rel `5.391194610020216e-11`
  - `b1`: szegmentált `2.5549434750921236` vs bontatlan `2.554943475077998`, előjeles `+1.4125589586910792e-11`, rel `5.5287288054306416e-12`

---

## 4. Diagnosztikai konvergencialétra (elsődleges; könyvtári padló 100·eps = 2,220446e-14)

| kért `bg_rtol` | alkalmazott `rtol` | korlátozott | `P06 dR_rel` | `P06 dM_rel` | `P06 dM_előjeles` (km) | `P06 db1_rel` | P06 obs OK |
|---:|---:|:---:|---:|---:|---:|---:|:---:|
| `3.0e-10` | `3.000e-10` | Nem | `2.172e-11` | `8.545e-11` | `-1.766e-10` | `1.241e-11` | Igen |
| `3.0e-11` | `3.000e-11` | Nem | `8.854e-12` | `8.326e-11` | `-1.721e-10` | `1.070e-11` | Igen |
| `3.0e-12` | `3.000e-12` | Nem | `3.190e-11` | `5.731e-10` | `-1.185e-09` | `2.759e-10` | **Nem** |
| `1.0e-12` | `1.000e-12` | Nem | `9.052e-12` | `5.347e-11` | `-1.105e-10` | `1.066e-12` | Igen |
| `3.0e-13` | `3.000e-13` | Nem | `9.166e-12` | `5.260e-11` | `-1.087e-10` | `4.715e-12` | Igen |
| `1.0e-13` | `1.000e-13` | Nem | `9.166e-12` | `5.533e-11` | `-1.144e-10` | `5.924e-12` | Igen |
| `3.0e-14` | `3.000e-14` | Nem | `9.142e-12` | `5.513e-11` | `-1.140e-10` | `1.065e-12` | Igen |
| `1.0e-14` | `2.220e-14` | **Igen** | `9.161e-12` | `5.475e-11` | `-1.132e-10` | `4.085e-12` | Igen |

A kisebb numerikus tolerancia önmagában nem garantál kisebb globális hibát. Az egymást követő közös rácsú állapoteltérések (500 belső pont, 6 állapotkomponens) a 8 szint egészén nem monotonok. Az elsődleges környezetben a tömegeltérés a 3e-12 szinten nagyobb, a finom szintek egymást követő állapoteltérései pedig 1,289e-12 és 8,884e-12 közé esnek. Mindhárom környezetben a finom szintek maximuma <= 8,894e-12. Maga az rtol-alsókorlát a konfigurációban és a tárolt toleranciaadatokban igazolt. Az ingadozás összeegyeztethető a lebegőpontos/brentq alsókorlát hatásaival, de ez az ok külön nem igazolt; a létra nem azonosítja az ingadozás okát. Minden <= 1e-12 szint megfelel a P06 megfigyelhető mennyiségekre vonatkozó küszöbeinek.

---

## 5. Értékelés a szerző lezárási javaslatához viszonyítva (beérkezett: 2027-01-01 21:57 CET, a terv befagyasztása után; javaslat, nem befagyasztott kritérium)

Javított, gépileg olvasható értékelés: `results/closure_proposal_evaluation_v1_1_1.json`. Az eredeti `results/closure_proposal_evaluation_v1_1.json` történeti dokumentumként, bájtról bájtra változatlanul megmaradt; lásd `results/LABEL_historical_closure_proposal_evaluation_v1_1_EN_HU.md`. Ez az értékelés továbbra is a terv befagyasztása után érkezett javaslaton alapul, nem befagyasztott kritériumon, és nem mond ki lezárást.

- **1. rész — G03-SC jelöltkapu elfogadása (minden feltétel együttes fennállása szükséges: NEM MINDEN FELTÉTEL ÁLL FENN):**
  - **(a) Kötelező kritériumok változatlan küszöbökkel:** **FENNÁLL** (P01–P08 minden kapuja megfelel `3e-13` mellett mindhárom környezetben).
  - **(b) Finomítás alatt stabil elfogadás:** **FENNTARTÁSSAL FENNÁLL**. Az 1e-12 és 1e-14 közötti finom szintek (1e-14-nél 2.220446049250313e-14-re korlátozva) mind megfelelnek a P06 megfigyelhető mennyiségekre vonatkozó küszöbeinek, összhangban álló állapotvektorokkal és R, M, b1 értékekkel. A finom szintek közötti legnagyobb egymást követő max_abs_state_diff értéke 8.884004643050503e-12 az elsődleges és 8.893330516457354e-12 a sec1/sec2 környezetekben, így mindhárom környezetben <= 8.894e-12. A 8 szintű sor nem monoton: a 3e-12 szinten nagyobb a tömegeltérés, a későbbi szinteken pedig ingadozás látható. Maga az rtol-alsókorlát a konfigurációban és a tárolt toleranciaadatokban igazolt. Az ingadozás összeegyeztethető a lebegőpontos/brentq alsókorlát hatásaival, de ez az ok külön nem igazolt; a létra nem azonosítja az ingadozás okát.
  - **(c) A finomításból látszó bizonytalanság és a küszöb viszonya:** `OBSERVED_REFINEMENT_RANGE_BELOW_THRESHOLD_TOTAL_UNCERTAINTY_NOT_ESTABLISHED`. Az utolsó 4 létraszinten (3e-13, 1e-13, 3e-14, 1e-14[korlátozott]) a dM_rel terjedelme (max–min) 2,729e-12, az 1e-10-es küszöbig maradó tartalék 4,467e-11 (16,37×) az elsődleges környezetben; sec1/sec2-ben a terjedelem (max–min) 2,724e-12, a tartalék 4,336e-11 (15,92×). R esetén a tartalék és a terjedelem (max–min) aránya 39814,19× az elsődleges és 37349,48× a sec1/sec2 környezetekben; b1 esetén 2056,66× az elsődleges és 869,44× a sec1/sec2 környezetekben. A vizsgált finom szintek megfigyelt terjedelme lényegesen kisebb a küszöbig maradó tartaléknál, és valamennyi vizsgált finom szint megfelel. Ez finomítási stabilitási evidencia; az összesített hibabizonytalanság küszöbhöz viszonyított elhelyezkedése nem igazolt.
  - **(d) P08 értékelhető és a negatív kontrollok elutasítják a rontott eseteket:** **FENNÁLL** (mind a 4 kontroll `P08-a..d` ténylegesen lefutott és kiváltotta a várt `GuardRejection` hibát mindhárom környezetben). Három kontroll szerkezeti/alkalmazhatósági, egy pedig numerikus reziduumküszöb-kontroll; nem négy független bizonyíték numerikus hibára.
  - **(e) Globális hibabecslés érdemben alátámasztott:** **NEM ÁLL FENN** (a P07 végességi jelzője csak heurisztika, NEM igazolt globális hibakorlát; ezért legfeljebb a „P06 rendezve” fogadható el, az egész jelöltkapu nem).
  - **(f) Naplókból, konfigurációkból, forrásokból reprodukálható:** **KÖZÖS KÓD FENNTARTÁSSAL FENNÁLL** (3 környezetben reprodukálható; közös kód = azonos szerzőjű belső ellenőrzés, NEM független módszertani validáció).
- **2. rész — Az eredeti G03 lezárása (történeti FAIL `0,0006336400706937403 > 1e-8`):**
  - **(i) Az eredeti érvényes reziduum megfelel az `1e-8` határnak:** **NEM ÁLL FENN** (változatlanul `6,3364e-4 > 1e-8`; a történeti FAIL nem íródik át).
  - **(ii) Külön verziózott, egyenletekből levezetett specifikáció az eredeti diagnosztika alkalmatlanságáról:** **NEM ÉRTÉKELT / NEM RÉSZE ENNEK A FUTÁSNAK**.
- **Összefoglalás:** **P06 rendezve; az egész G03 lezárása még nem igazolt.** Ez nem jelent engedélyt a `sigma_A^(3)` számításra.

---

## 6. Hitelességi megjegyzések

1. **Azonos szerzőjű belső numerikus ellenőrzés, NEM független validáció.**
2. **Közös kód a 3 környezetben:** mindhárom környezet ugyanazt a `scripts/run_g03_sc_candidate_v1_1.py` szkriptet futtatja közös `tal_sgr_bvp_core.py`, háttér-ODE, EOS és peremkonstrukció mellett.
3. **P07 heurisztika:** a `pass=true` csak végességet ellenőriz; igazolt globális hibakorlát nincs.
4. **Előzetes eredmények ismerete:** a v1.1 futás a v1.0 FAIL és a 21:47 CET-es nem monoton P07-megfigyelés ismeretében került megtervezésre.

---

## 7. Ellenőrzési parancsok tiszta kicsomagolásból

A v1.0.1 E6 hibajegyzékéhez hasonlóan a történeti `SHA256SUMS_G03_SC_jeloltszamitas_v1_1` manifeszt bájtról bájtra változatlanul megmaradt. A befagyasztott v1.1 futtató ezt a történeti manifesztet olvassa, és megköveteli, hogy a könyvtár a v1.1 fájlkészletének feleljen meg. Ebben a v1.1.1 könyvtárban ezért az alapértelmezett manifeszt-ellenőrzése fájlkészlet-eltérést jelez, és 1-es kóddal lép ki. Ezt a példányt a `sha256sum -c SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1` parancs ellenőrzi. Ezután a `verify-stored --skip-manifest` futtatandó, && kapcsolattal a manifeszt-ellenőrzéshez kötve, így sikertelen v1.1.1 manifeszt-ellenőrzés esetén a tárolt adatok ellenőrzése nem indul el. Ebben az eljárásban a `--skip-manifest` a sikeres v1.1.1 integritás-ellenőrzést követi. A megőrzött eredeti v1.0 futtató a `SHA256SUMS_G03_SC_jeloltszamitas_v1_0` fájlt olvassa, és ennek a példánynak az ellenőrzésére nem szolgál.

```bash
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_primary_py3135.json
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_sec1_py31216_np1264.json
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_sec2_py3123_np1264.json
```

---

## 8. Hatóköri pontosítások (v1.1.1)

1. A v1.0 → v1.1 változás nem kizárólag egyetlen belső rtol módosítása volt. A háttér külső integrálásának szabálya is szigorodott: `ext_rtol=min(3e-13, self.rtol)`, `ext_atol=min(1e-15, self.rtol*1e-3)`, így az alapfutás külső atol értéke 1e-15 helyett 3e-16. A P03/P05 munkafolyamatok is megkapták az új háttértoleranciát. Az eredmény ezért nem tulajdonítható bizonyítottan egyetlen izolált numerikus paraméternek.
2. A rögzített befagyasztási idők megelőzik a futások kezdetét. Ez belső időrendi konzisztencia, nem függetlenül hitelesített időbélyeges előzetes regisztráció.
3. A bontatlan referencia számai környezetenként kis mértékben eltérnek; nem kezelhetők az elsődleges környezet egyetlen rögzített számsoraként. Minden környezet a saját bontatlan referenciájával van összevetve. primary_py3135: R = 11.706074277470979 km, M = 2.0672673224134996 km, b1 = 2.554943475110334; sec1_py31216_np1264 és sec2_py3123_np1264: R = 11.706074277334789 km, M = 2.0672673224161944 km, b1 = 2.554943475077998.
4. A finom szinteken a tömegkülönbségek (szakaszokra bontott mínusz bontatlan) előjele mindenütt negatív. A kis terjedelem nem zárja ki a közös referencia- vagy módszerhibát.
5. Az állapotkülönbségeknek csak összegző maximumai vannak tárolva, a nyers állapotrácsok nem. Maguk az állapotkülönbségek ezért ebben a csomagban nyers rácsokból nem állíthatók vissza.
6. P08: a négy kontrollból három (P08-a, P08-b, P08-c) szerkezeti/alkalmazhatósági kontroll, egy (P08-d) pedig numerikus reziduumküszöb-kontroll. Nem négy független bizonyíték numerikus hibára.
7. A `verify-stored` csak 8 célzott ellenőrzési csoportot vizsgál, a környezetközi összehasonlító pedig 9 számot és 8 kapuzászlót hasonlít össze. Ezek nem ellenőrzik újra az egész tárolt eredményt vagy a nyers állapotokat.

**P06 rendezve; az egész G03 lezárása még nem igazolt.** Az eredeti G03 FAIL (0.0006336400706937403 > 1e-8) történeti eredmény marad. A referenciacsillag- és a σ_A^(3)-számítás továbbra is zárolt. Ez az ellenőrzés és dokumentációs javítás nem nyitja újra a DE7 v1.3.2-t.

A CC BY-NC 4.0 licenc benne van ebben a ZIP-archívumban (a `LICENSE_CC_BY_NC_4_0.txt` fájlban, a README-kben és mindkét PDF minden oldalán). Kizárólag a kimásolható Zenodo/Academia metaadat-szövegfájl maradt a ZIP-en kívül.
