# HIBAJEGYZÉK — TAL R02a G03-SC v1.1.1

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · **Verzió:** v1.1.1 (2027-01-01)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

A G03-SC v1.1 csomag (ZIP SHA-256 `594fb7e13cad9e655d404a6f3953742fc9521e569d48b780d61953b846707839`) kizárólag dokumentációs javítása; a v1.1 csomag változatlan marad. A javítások mindkét README-re, mindkét PDF-re, a metaadatokra és a külön javított `results/closure_proposal_evaluation_v1_1_1.json` értékelésre vonatkoznak.

## SC11-C01 — Megfigyelt finomítási terjedelem és oksági megfogalmazás

- **Régi:** 1(c): MET / FENNÁLL. „A bizonytalanság nem metszi a küszöböt.”

  **Új:** 1(c): `OBSERVED_REFINEMENT_RANGE_BELOW_THRESHOLD_TOTAL_UNCERTAINTY_NOT_ESTABLISHED`. „A vizsgált finom szintek megfigyelt terjedelme lényegesen kisebb a küszöbig maradó tartaléknál, és valamennyi vizsgált finom szint megfelel. Ez finomítási stabilitási evidencia; az összesített hibabizonytalanság küszöbhöz viszonyított elhelyezkedése nem igazolt.”

- **Régi:** A nem monoton viselkedés az 1e-13..1e-14 körüli lebegőpontos/brentq alsókorlát hatásának tulajdonítva.

  **Új:** Maga az rtol-alsókorlát a konfigurációban és a tárolt toleranciaadatokban igazolt. Az ingadozás összeegyeztethető a lebegőpontos/brentq alsókorlát hatásaival, de ez az ok külön nem igazolt; a létra nem azonosítja az ingadozás okát.

## SC11-C02 — Számszerű és szöveges javítások

- **Régi:** sec1/sec2, az utolsó 4 dM_rel érték: 2,728e-12 (a szövegben „szórás”).

  **Új:** 2.724340146167431e-12 (≈ 2,724e-12). Az eredeti gépileg olvasható számtábla már a helyes értéket tartalmazta.

- **Régi:** Az R és a b1 tartalékára együttesen megadott arány: a terjedelem >2000×-ese.

  **Új:** R esetén a tartalék és a terjedelem (max–min) aránya 39814,19× az elsődleges és 37349,48× a sec1/sec2 környezetekben; b1 esetén 2056,66× az elsődleges és 869,44× a sec1/sec2 környezetekben.

- **Régi:** 1(b): egymást követő max_abs_state_diff <= 8.884e-12, minden környezetre érvényesnek tűnő megfogalmazással.

  **Új:** Elsődleges: 8.884004643050503e-12; sec1/sec2: 8.893330516457354e-12; közös kerekített felső korlát <= 8.894e-12. A külön szereplő 8.884e-12 érték továbbra is helyes ott, ahol kizárólag az elsődleges adatokat írja le.

- **Régi:** Magyar megnevezés: „szórás”.

  **Új:** Magyar megnevezés: „terjedelem (max–min)”, a maximum és a minimum különbsége, nem statisztikai szórás. A JSON spread kifejezést tartalmazó mezőnevei a nyomon követhetőség érdekében megmaradtak; a javított JSON meghatározza a jelentésüket.

A javított arányok minden környezetre a (küszöb − az utolsó négy érték maximuma) / (az utolsó négy érték maximuma − minimuma) képlettel, kizárólag a tárolt eredményekből lettek kiszámítva. Lásd `preserved_v1_1_files.json`.

## Hatóköri pontosítások

1. A v1.0 → v1.1 változás nem kizárólag egyetlen belső rtol módosítása volt. A háttér külső integrálásának szabálya is szigorodott: `ext_rtol=min(3e-13, self.rtol)`, `ext_atol=min(1e-15, self.rtol*1e-3)`, így az alapfutás külső atol értéke 1e-15 helyett 3e-16. A P03/P05 munkafolyamatok is megkapták az új háttértoleranciát. Az eredmény ezért nem tulajdonítható bizonyítottan egyetlen izolált numerikus paraméternek.
2. A rögzített befagyasztási idők megelőzik a futások kezdetét. Ez belső időrendi konzisztencia, nem függetlenül hitelesített időbélyeges előzetes regisztráció.
3. A bontatlan referencia számai környezetenként kis mértékben eltérnek; nem kezelhetők az elsődleges környezet egyetlen rögzített számsoraként. Minden környezet a saját bontatlan referenciájával van összevetve. primary_py3135: R = 11.706074277470979 km, M = 2.0672673224134996 km, b1 = 2.554943475110334; sec1_py31216_np1264 és sec2_py3123_np1264: R = 11.706074277334789 km, M = 2.0672673224161944 km, b1 = 2.554943475077998.
4. A finom szinteken a tömegkülönbségek (szakaszokra bontott mínusz bontatlan) előjele mindenütt negatív. A kis terjedelem nem zárja ki a közös referencia- vagy módszerhibát.
5. Az állapotkülönbségeknek csak összegző maximumai vannak tárolva, a nyers állapotrácsok nem. Maguk az állapotkülönbségek ezért ebben a csomagban nyers rácsokból nem állíthatók vissza.
6. P08: a négy kontrollból három (P08-a, P08-b, P08-c) szerkezeti/alkalmazhatósági kontroll, egy (P08-d) pedig numerikus reziduumküszöb-kontroll. Nem négy független bizonyíték numerikus hibára.
7. A `verify-stored` csak 8 célzott ellenőrzési csoportot vizsgál, a környezetközi összehasonlító pedig 9 számot és 8 kapuzászlót hasonlít össze. Ezek nem ellenőrzik újra az egész tárolt eredményt vagy a nyers állapotokat.

## A befagyasztott futtató manifeszt-ellenőrzése (a v1.0.1 E6 pontja szerint)

A v1.0.1 E6 hibajegyzékéhez hasonlóan a történeti `SHA256SUMS_G03_SC_jeloltszamitas_v1_1` manifeszt bájtról bájtra változatlanul megmaradt. A befagyasztott v1.1 futtató ezt a történeti manifesztet olvassa, és megköveteli, hogy a könyvtár a v1.1 fájlkészletének feleljen meg. Ebben a v1.1.1 könyvtárban ezért az alapértelmezett manifeszt-ellenőrzése fájlkészlet-eltérést jelez, és 1-es kóddal lép ki. Ezt a példányt a `sha256sum -c SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1` parancs ellenőrzi. Ezután a `verify-stored --skip-manifest` futtatandó, && kapcsolattal a manifeszt-ellenőrzéshez kötve, így sikertelen v1.1.1 manifeszt-ellenőrzés esetén a tárolt adatok ellenőrzése nem indul el. Ebben az eljárásban a `--skip-manifest` a sikeres v1.1.1 integritás-ellenőrzést követi. A megőrzött eredeti v1.0 futtató a `SHA256SUMS_G03_SC_jeloltszamitas_v1_0` fájlt olvassa, és ennek a példánynak az ellenőrzésére nem szolgál.

```bash
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_primary_py3135.json
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_sec1_py31216_np1264.json
sha256sum -c --quiet SHA256SUMS_G03_SC_jeloltszamitas_v1_1_1 && python3 -B scripts/run_g03_sc_candidate_v1_1.py --mode verify-stored --skip-manifest --stored-results results/g03_sc_v1_1_results_sec2_py3123_np1264.json
```

## Változatlan számítási tartalom

Nem történt új megoldó-, BVP- vagy többkörnyezetű számítás. A korábbi v1.1 README-k, változásjegyzék és PDF-ek a `historical_v1_1_report/` könyvtárban, az eredeti értékelés a `results/closure_proposal_evaluation_v1_1.json` helyen maradtak meg. Ezek a történeti dokumentumok a korábbi, már javított állításokat tartalmazzák.

| File / Fájl | SHA-256 |
|---|---|
| `LICENSE_CC_BY_NC_4_0.txt` | `8d7a9957fffa1145740288bb2c6492a08c050bb42517edf2bb42d27adf724283` |
| `SHA256SUMS_G03_SC_jeloltszamitas_v1_1` | `978ecbbba284a712ac40ab16eb96b22854c464ba1d7c4661c8b93f986cb9a000` |
| `inputs/acceptance_criteria_g03_diagnozis_v1_0.json` | `c713bc9655399c7c291c3296b85fd1e02a0b31d80bd4515e4ef5a392e7de0f86` |
| `inputs/g03_diagnozis_results.json` | `bc092e8d575f9a3cea3e5f0bf4efce9e70656c289c218343c025bc7d2f882630` |
| `inputs/m5d_reference_star_v1_1.json` | `25cfb5c25ebe4cfe190ae0d5ac984d7aa5501bf70dc40e30f175ca22fa170240` |
| `inputs/tal_sgr_bvp_core.py` | `e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207` |
| `logs/run_primary_py3135.log` | `48d42094924a2f64ca24b88fe697354e5efe79786a166f48c9183ae4cc322620` |
| `logs/run_sec1_py31216_np1264.log` | `5b4c52aaa348cafe61deb6d674c58ddeb3003492fb0183a10eb6830db7b6a956` |
| `logs/run_sec2_py3123_np1264.log` | `532445488efc0104dd7b06921b7c8250a930fbb28460299b3a38a83407fa4f4a` |
| `requirements.txt` | `dea3561fc2c65309369646673ef4ac7d04dbd23238b5fbea6fcb30ba37a039a7` |
| `results/closure_proposal_evaluation_v1_1.json` | `03a5c19214e599729d2d6f3a3c0ff24e8a9d54c7eb0eb2e68f36f2b59896911a` |
| `results/g03_sc_v1_1_results_primary_py3135.json` | `dae3da243ccb39b9d4edb52572d42d386d74ae49a4a24d5411499bce29b89987` |
| `results/g03_sc_v1_1_results_sec1_py31216_np1264.json` | `cd99c0fc55edad7e7615dca95d0ea72cf3457309dd861d5c27aec3a576d697a1` |
| `results/g03_sc_v1_1_results_sec2_py3123_np1264.json` | `0e4a6647347545cd4178c899c634ddbde8d16469634b07aadf6bc91221ac7e2e` |
| `results/runner_freeze_record_v1_0.json` | `345f009cb2bf01e6e25e79c0ed9ff27b3c4150ef31595c0e793d1375c6968e07` |
| `results/runner_freeze_record_v1_1.json` | `fda85eaec80af47c6569ca061822fbf3d2db8ba7be7934586be658d4829e8536` |
| `scripts/run_g03_sc_candidate.py` | `2e8f7e9e789dbb39f4ee6acfa66e72dc6a348a63d3dadc1b2ab44c8ea2f32674` |
| `scripts/run_g03_sc_candidate_v1_0_to_v1_1.diff` | `3d3b616ae91eb1edfd584bc8c8ab19a132619f78f8e150e21c580ce99b032848` |
| `scripts/run_g03_sc_candidate_v1_1.py` | `8c6b61ad9ca9a7665a043cc6fb3456edcee6ea48246c90d78f18da7c3ae4e055` |
| `spec/g03_sc_spec_and_criteria_v1_0.json` | `7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488` |
| `spec/g03_sc_spec_and_criteria_v1_1.json` | `2031fbf52f866273619e5ec418eed7bbd4acaf8e4cd09c0fb93d43458f2b77e9` |
| `spec/g03_sc_spec_and_criteria_v1_2.json` | `7cb6f0b0f754a64286c8cd67a2ea99b29a432f2d1eaa01656c5221b29e556bc7` |

**P06 rendezve; az egész G03 lezárása még nem igazolt.** Az eredeti G03 FAIL (0.0006336400706937403 > 1e-8) történeti eredmény marad. A referenciacsillag- és a σ_A^(3)-számítás továbbra is zárolt. Ez az ellenőrzés és dokumentációs javítás nem nyitja újra a DE7 v1.3.2-t.
