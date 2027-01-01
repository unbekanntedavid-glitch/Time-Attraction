# TAL R02a — G03-SC jelöltszámítás (v1.0.1)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- **Dokumentumtípus:** Jelentés / műszaki közlemény (nem lektorált)
- **Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **MI-közreműködési nyilatkozat:** A v1.0 jelöltfuttató, annak többkörnyezetes futtatása, valamint a v1.0 és a v1.0.1 kétnyelvű dokumentációja MI-segítséggel, szerzői irányítás mellett készült. Minden fizikai, módszertani és kapuelfogadási döntés kizárólag a szerzőé.
- **Verzió / Dátum:** v1.0.1 — 2027-01-01
- **Alapja:** a v1.0 (ZIP SHA-256 `3c0a1b8db19316da941acef3c002df10293ebdc4529ffd9405aa0e48b9e92672`), a szerző v1.0-ról készült célzott auditjának SC-C01 megállapítása nyomán javítva.
- **A változatlan futtató által megvalósított specifikáció:** G03-SC specifikáció v1.1.
- **Benchmark:** A meglévő M5-d referencia-csillag (SLy4, 1.4 Msun, G0_calibrated). Nincs új referencia-csillag és nincs sigma_A^(3)-számítás.

## A v1.0.1 jellege

A v1.0.1 kizárólag szűk állításerősségi és dokumentációs javítás. **Nem készült új számítás**: a v1.0.1-hez nem futott solver, futtató, verifier vagy komparátor. **A v1.0.1 nem lett újrafuttatva.** Számítási tartalma bájtról bájtra azonos a v1.0-éval, ahogy az alábbi hash-ek mutatják. A részletes pontosítás az `ERRATUM_v1_0_1_HU.md` (és az `ERRATUM_v1_0_1_EN.md`) fájlban van.

## Státusz és eredmény (a v1.0-hoz képest változatlan)

- **Jelöltfutás kimenetele (a v1.0 mindhárom tesztelt környezetében):** **FAIL** (kilépési kód `3`).
- **P06: FAIL.** `|dM|/M = 5.7310067422e-10` (5.7310e-10) az elsődleges környezetben és `5.7456509835e-10` (5.7457e-10) mindkét másodlagos környezetben, az `1e-10` korlát fölött.
- **P08: nem értékelhető** (`NOT_EVALUABLE_BASE_P02_P06_FAILED`).
- **Eredeti G03: FAIL** (`0.0006336400706937403 > 1e-8`), változatlanul megőrizve.
- **A G03-SC jelölt kapu: nem elfogadott.**
- A kb. `5.2e-10` háttérfinomítási M-eltérés **kizárólag diagnosztikai nyom**, nem a P06 bukásának bizonyított oka, és nem indokol küszöbváltoztatást.
- A FAIL **nem a TAL fizikai kizárása**.
- Nem történt küszöblazítás, pontelhagyás vagy módszerváltás.

## P07 (SC-C01)

- **A P07 véges heurisztikus érzékenységi diagnosztika.** A globális hibabecslési követelmény kielégítése **nem igazolt**.
- Az audit indokai: (1) a külső bázismaximum naplózva van, de nem része a K képletnek; (2) nincs levezetett kapcsolat K és a belső–külső BVP megoldásoperátorának becsült normája között; (3) a négy háttértolerancia finomítási táblázat, nem Richardson-becslés, és a legfinomabb sorhoz viszonyított tömegeltérések nem monotonok (kb. 3.28e-11, 3.07e-11, majd 5.205e-10); (4) a `p05_res` argumentum használaton kívül van, és a `p07_boost_tols` semmit nem vezérel; (5) a P07 `pass` feltétele csak a végességet ellenőrzi.
- Tárolt számok, változatlanul: K = 308073.72, ê_Y = 2.988e-5, κ₂ = 5.663, κ∞ = 12.53 (elsődleges). Ezek **nem bizonyított hiba, nem hibafelső korlát és nem TAL-jel**.
- **A történeti jelző elkülönítése:** a befagyasztott v1.0 futtató `P07.pass = true` értéket tárolt, és `P07 (PASS)` sort írt ki. Ez a szó szerinti jelző csak azt jelenti, hogy a felsorolt diagnosztikai skalárok végesek. A tárolt JSON-okban és naplókban változatlanul megmarad, és **nem** kielégített P07 kritérium. Az audit minősítése a fent megadott.

## Változatlan számítási fájlok (bájtról bájtra azonosak a v1.0-beliekkel)

| Fájl | SHA-256 |
|---|---|
| `scripts/run_g03_sc_candidate.py` | `2e8f7e9e789dbb39f4ee6acfa66e72dc6a348a63d3dadc1b2ab44c8ea2f32674` |
| `results/runner_freeze_record_v1_0.json` | `345f009cb2bf01e6e25e79c0ed9ff27b3c4150ef31595c0e793d1375c6968e07` |
| `results/g03_sc_results_primary_py3135.json` | `4838604e088703d0169f2aaff45e9b11209460737f7a9f442ddad2ef7c8be9d6` |
| `results/g03_sc_results_sec1_py31216_np1264.json` | `e3418f1d4d09449b22f9f9ef88d945412cf94fba5fcd62ee35834de60df3b7b6` |
| `results/g03_sc_results_sec2_py3123_np1264.json` | `86733e3a5296729b22848fc8c9ffc694e9e9d34e5c44bcea5a22d784f0694afc` |
| `inputs/tal_sgr_bvp_core.py` | `e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207` |
| `inputs/m5d_reference_star_v1_1.json` | `25cfb5c25ebe4cfe190ae0d5ac984d7aa5501bf70dc40e30f175ca22fa170240` |
| `inputs/g03_diagnozis_results.json` | `bc092e8d575f9a3cea3e5f0bf4efce9e70656c289c218343c025bc7d2f882630` |
| `inputs/acceptance_criteria_g03_diagnozis_v1_0.json` | `c713bc9655399c7c291c3296b85fd1e02a0b31d80bd4515e4ef5a392e7de0f86` |
| `spec/g03_sc_spec_and_criteria_v1_0.json` | `7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488` |
| `spec/g03_sc_spec_and_criteria_v1_1.json` | `2031fbf52f866273619e5ec418eed7bbd4acaf8e4cd09c0fb93d43458f2b77e9` |

A futtató konfigurációja a változatlan futtató forrásának része, és a változatlan freeze-rekord rögzíti.

## Hitelességi és függetlenségi figyelmeztetés

Ez **azonos szerzőjű belső numerikus ellenőrzés**, nem független validáció. Az egyenletmag, a háttér-ODE, az EOS-tábla és a peremkonstrukció közös. A szerző v1.0-auditja a csomagintegritást, a forrást statikusan és a tárolt adatok számtani konzisztenciáját ellenőrizte; nem volt külön numerikus újrafuttatás.

## Korábbi naplók

A v1.0 korábbi, tiszta kicsomagolásból készült nyers naplói változatlanul a `historical_v1_0_logs/` mappában vannak. Az eredeti v1.0 ZIP `3c0a1b8db19316da941acef3c002df10293ebdc4529ffd9405aa0e48b9e92672` SHA-256 értékéhez kötődnek, kizárólag a v1.0 bizonyítékai, és **nem** annak bizonyítékai, hogy a v1.0.1 lefutott. Lásd `historical_v1_0_logs/LABEL_historical_v1_0_logs_EN_HU.md`.

## A v1.0.1 integritás-ellenőrzése

```bash
sha256sum -c SHA256SUMS_G03_SC_jeloltszamitas_v1_0_1
```

A manifest a csomagkönyvtár minden fájlját felsorolja, kivéve magát a manifestet. Megjegyzés a befagyasztott futtatóról: beépített manifest-ellenőrzése a `SHA256SUMS_G03_SC_jeloltszamitas_v1_0` fájlt olvassa, és a v1.0 fájlkészletét követeli meg, ezért ebben a v1.0.1 könyvtárban várhatóan manifest-készleteltérést jelez (statikus olvasás; futtatással nem kipróbálva). Lásd `ERRATUM_v1_0_1_HU.md`, E6. A történeti v1.0 README-ben dokumentált parancsok a v1.0 csomagra vonatkoznak.

## Változáslista: v1.0 → v1.0.1

1. Új erratumfájlok: `ERRATUM_v1_0_1_EN.md` és `ERRATUM_v1_0_1_HU.md`: a P07 véges heurisztikus érzékenységi diagnosztikaként szerepel; a globális hibabecslési követelmény kielégítése nem igazolt; az SC-C01 auditindokok tényszerűen szerepelnek; a történeti futtató `P07=true` jelzője elkülönül az audit minősítésétől.
2. Új v1.0.1 jelentés-PDF-ek (EN/HU) és új README-k (EN/HU) ugyanezzel a szűkített P07-megfogalmazással. Az eredménytáblázat P07 sora véges heurisztikus érzékenységi diagnosztikaként van megjelölve, nem kielégített kritériumként.
3. Új kétnyelvű változásnapló `CHANGELOG_EN_HU.md` ezzel a változáslistával; a v1.0 változásnaplója változatlanul a `historical_v1_0_report/` mappában van.
4. A korábbi v1.0 nyers naplók változatlanul a `historical_v1_0_logs/` mappában vannak, kétnyelvű címkével, amely az eredeti v1.0 ZIP `3c0a1b8d…` hash-éhez köti őket, és kimondja, hogy nem annak bizonyítékai, hogy a v1.0.1 lefutott.
5. A v1.0 jelentés-PDF-ek, README-k és változásnapló változatlanul a `historical_v1_0_report/` mappában vannak, kétnyelvű címkével.
6. A történeti v1.0 manifest `SHA256SUMS_G03_SC_jeloltszamitas_v1_0` változatlanul megmarad; a friss `SHA256SUMS_G03_SC_jeloltszamitas_v1_0_1` manifest a v1.0.1 fájljait fedi le.
7. Változatlan: a befagyasztott futtató, annak konfigurációja, a freeze-rekord, a három eredmény-JSON, a befagyasztott inputok, a specifikációk, a `requirements.txt` és a licencfájl. A P06, a P08 és az eredeti G03 egyetlen száma, küszöbe vagy státusza sem változott. Új számítás nem készült.

## Fájllista

A ZIP-ben lévő fájlok:

- `TAL_R02a_G03_SC_jeloltszamitas_v1_0_1_EN.pdf`
- `TAL_R02a_G03_SC_jeloltszamitas_v1_0_1_HU.pdf`
- `ERRATUM_v1_0_1_EN.md`
- `ERRATUM_v1_0_1_HU.md`
- `README_EN.md`
- `README_HU.md`
- `CHANGELOG_EN_HU.md`
- `LICENSE_CC_BY_NC_4_0.txt`
- `requirements.txt`
- `SHA256SUMS_G03_SC_jeloltszamitas_v1_0_1`
- `SHA256SUMS_G03_SC_jeloltszamitas_v1_0 (historical v1.0 manifest, unchanged)`
- `scripts/run_g03_sc_candidate.py (frozen runner, unchanged)`
- `results/runner_freeze_record_v1_0.json (unchanged)`
- `results/g03_sc_results_primary_py3135.json (unchanged)`
- `results/g03_sc_results_sec1_py31216_np1264.json (unchanged)`
- `results/g03_sc_results_sec2_py3123_np1264.json (unchanged)`
- `spec/g03_sc_spec_and_criteria_v1_0.json (unchanged)`
- `spec/g03_sc_spec_and_criteria_v1_1.json (unchanged)`
- `inputs/tal_sgr_bvp_core.py (unchanged)`
- `inputs/m5d_reference_star_v1_1.json (unchanged)`
- `inputs/g03_diagnozis_results.json (unchanged)`
- `inputs/acceptance_criteria_g03_diagnozis_v1_0.json (unchanged)`
- `historical_v1_0_logs/RAW_LOGS_clean_extraction_delivered_ZIP_v1_0.txt (unchanged v1.0 log)`
- `historical_v1_0_logs/RAW_LOGS_clean_extraction_delivered_ZIP_v1_0.zip (unchanged v1.0 log archive)`
- `historical_v1_0_logs/LABEL_historical_v1_0_logs_EN_HU.md`
- `historical_v1_0_report/TAL_R02a_G03_SC_jeloltszamitas_v1_0_EN.pdf (unchanged v1.0 report)`
- `historical_v1_0_report/TAL_R02a_G03_SC_jeloltszamitas_v1_0_HU.pdf (unchanged v1.0 report)`
- `historical_v1_0_report/README_EN.md, README_HU.md, CHANGELOG_EN_HU.md (unchanged v1.0 documents)`
- `historical_v1_0_report/LABEL_historical_v1_0_report_EN_HU.md`

A `ZENODO_ACADEMIA_METADATA_R02a_G03_SC_jeloltszamitas_v1_0_1_EN_HU.txt` metaadat TXT a ZIP mellett, azon kívül kerül átadásra. Maga a CC BY-NC 4.0 licenc a ZIP-ben van, a PDF-ekben, a README fájlokban és a `LICENSE_CC_BY_NC_4_0.txt` fájlban.
