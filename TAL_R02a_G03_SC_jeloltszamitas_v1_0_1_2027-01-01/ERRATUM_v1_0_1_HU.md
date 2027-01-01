# ERRATUM v1.0.1 (HU) — TAL R02a G03-SC jelöltszámítás

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- **Dokumentumtípus:** Jelentés / műszaki közlemény (nem lektorált)
- **Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **Verzió / Dátum:** v1.0.1 — 2027-01-01
- **Javítja:** a v1.0 dokumentációját (ZIP `TAL_R02a_G03_SC_jeloltszamitas_v1_0_2027-01-01.zip`, SHA-256 `3c0a1b8db19316da941acef3c002df10293ebdc4529ffd9405aa0e48b9e92672`), a szerző v1.0-ról készült célzott auditjának (2027-01-01) **SC-C01** megállapítása (§4) nyomán.
- **E változat jellege:** kizárólag szűk állításerősségi és dokumentációs javítás. **A v1.0.1-hez nem készült új számítás**: nem futott solver, futtató, verifier vagy komparátor.

## E1. P07: véges heurisztikus érzékenységi diagnosztika

A P07 **véges heurisztikus érzékenységi diagnosztika**. A globális hibabecslési követelmény kielégítése továbbra is **nem igazolt**.

Az audit (SC-C01) által rögzített okok, tényszerűen:

1. A külső bázismaximum (`max_basis_norm_ext` = 1.4078767035e11, elsődleges) szerepel az eredményekben, de nem része a megvalósított K képletnek, amely csak a belső bázismaximumot, a `max_basis_norm_int` értéket használja.
2. A forrás nem vezet le kapcsolatot a K heurisztikus tényező és a belső–külső BVP megoldásoperátorának az egész tartományra becsült normája között; az egész tartományra vonatkozó hibaterjedési és normálási kapcsolat nincs levezetve.
3. A négy háttértolerancia (`bg_rtol` = 3e-10, 3e-11, 3e-12, 3e-13) eredménye finomítási táblázat, nem Richardson-hibabecslés. A legfinomabb sorhoz viszonyított tömegeltérések nem monotonok: kb. 3.28e-11 (3e-10), 3.07e-11 (3e-11), majd 5.205e-10 (3e-12). Ezekből nem olvasható ki igazolt konvergenciarend vagy megbízható extrapolált hiba.
4. A `run_p07_global_error_estimate` függvény `p05_res` argumentumát a függvény törzse nem használja, és a konfiguráció `p07_boost_tols` listája semmit nem vezérel (a futtató sehol nem olvassa). A P05 residualcsökkenése nem azonos az állapotmegoldások Richardson-típusú különbségével.
5. A P07 `pass` feltétele csak azt ellenőrzi, hogy a felsorolt diagnosztikai skalárok végesek-e. A hibabecslés megbízhatóságát vagy konvergenciáját nem vizsgálja.

A tárolt számok a tárolt formában maradnak (elsődleges környezet): K = 308073.7191826453 (≈ 308073.72), becsült állapotmennyiség ê_Y = 2.9877128365e-5 (≈ 2.988e-5), κ₂(M_norm) = 5.6630775379 (≈ 5.663), κ∞(M_norm) = 12.5301764910 (≈ 12.53). Ezek az értékek **nem bizonyított hiba, nem hibafelső korlát és nem TAL-jel**.

## E2. A történeti futtató jelzője és az audit minősítése

| Tétel | Jelentés |
|---|---|
| Történeti, befagyasztott v1.0 futtató: `P07.pass = true` (naplósor: `P07 (PASS)`) | A befagyasztott futtató szó szerinti kimenete. Csak azt jelenti, hogy a felsorolt diagnosztikai skalárok végesek. A tárolt eredmény-JSON-okban és naplókban változatlanul megmarad. |
| Az audit módszertani minősítése (SC-C01) | A P07 véges heurisztikus érzékenységi diagnosztika. A globális hibabecslési követelmény kielégítése nem igazolt. |

A történeti `P07=true` jelző itt **nem** szerepel kielégített P07 kritériumként, és nem igazolja a globális hibabecslési követelményt.

## E3. Változatlan státuszok

- **P06: FAIL.** |ΔM|/M = 5.7310067422e-10 (5.7310e-10) az elsődleges környezetben és 5.7456509835e-10 (5.7457e-10) mindkét másodlagos környezetben, az 1e-10 korlát fölött.
- **P08: nem értékelhető** (`NOT_EVALUABLE_BASE_P02_P06_FAILED`).
- **Eredeti G03: FAIL**, 0.0006336400706937403 > 1e-8.
- **A G03-SC jelölt kapu nem elfogadott.**
- A kb. 5.2e-10 háttérfinomítási M-eltérés **kizárólag diagnosztikai nyom**, nem a P06 bukásának bizonyított oka.
- A jelöltfutás FAIL eredménye **nem a TAL fizikai kizárása**.
- A jelöltfutás kimenetele mindhárom környezetben továbbra is FAIL (kilépési kód 3).

## E4. Változatlan számítási tartalom

A befagyasztott futtató `scripts/run_g03_sc_candidate.py` (SHA-256 `2e8f7e9e789dbb39f4ee6acfa66e72dc6a348a63d3dadc1b2ab44c8ea2f32674`), annak konfigurációja, a freeze-rekord `results/runner_freeze_record_v1_0.json` (SHA-256 `345f009cb2bf01e6e25e79c0ed9ff27b3c4150ef31595c0e793d1375c6968e07`), a három eredmény-JSON (`4838604e088703d0169f2aaff45e9b11209460737f7a9f442ddad2ef7c8be9d6`, `e3418f1d4d09449b22f9f9ef88d945412cf94fba5fcd62ee35834de60df3b7b6`, `86733e3a5296729b22848fc8c9ffc694e9e9d34e5c44bcea5a22d784f0694afc`), a befagyasztott inputok és a specifikációk bájtról bájtra azonosak a v1.0-beliekkel. Utólag nem módosultak. A pontosítás csak ebben az erratumban, valamint az új v1.0.1 jelentésben és README-kben szerepel.

**A v1.0.1 nem lett újrafuttatva.** Számítási tartalma bájtról bájtra azonos a v1.0-éval, ahogy a fenti hash-ek mutatják.

## E5. Korábbi naplók

A korábbi, tiszta kicsomagolásból készült nyers naplók változatlanul a `historical_v1_0_logs/` mappában vannak. Az **eredeti v1.0 ZIP-hez** tartoznak, és annak hash-ét nevezik meg (SHA-256 `3c0a1b8db19316da941acef3c002df10293ebdc4529ffd9405aa0e48b9e92672`). Kizárólag a v1.0 bizonyítékai, **nem** annak bizonyítékai, hogy a v1.0.1 lefutott. Nem lettek újragenerálva. A történeti `P07 (PASS)` naplósorok a befagyasztott futtató szó szerinti kimenetei, az E2 pont szerint.

## E6. Megjegyzés a befagyasztott futtató saját manifest-ellenőrzéséről

A befagyasztott futtató a `SHA256SUMS_G03_SC_jeloltszamitas_v1_0` nevű manifestet olvassa, és megköveteli, hogy a csomagkönyvtár fájlkészlete egyezzen az ott felsorolt készlettel. A v1.0.1-ben ez a történeti manifest bájtról bájtra azonos marad, de a dokumentációs fájlok eltérnek a v1.0-beliektől, és új fájlok is vannak. Ezért a befagyasztott futtató beépített manifest-ellenőrzése a v1.0.1 könyvtárban várhatóan manifest-készleteltérést jelez. Ez a futtató statikus olvasásából következik; futtatással nem lett kipróbálva. A v1.0.1 integritása a `sha256sum -c SHA256SUMS_G03_SC_jeloltszamitas_v1_0_1` paranccsal ellenőrizhető.
