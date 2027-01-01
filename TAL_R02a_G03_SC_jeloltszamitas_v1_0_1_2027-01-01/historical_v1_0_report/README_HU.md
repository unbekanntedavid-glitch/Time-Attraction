# TAL R02a — G03-SC jelöltszámítás (v1.0)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

- **Dokumentumtípus:** Műszaki jelentés / jelöltszámítási csomag (nem lektorált)
- **Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **Verzió / Dátum:** v1.0 — 2027-01-01
- **Megvalósított specifikáció:** G03-SC specifikáció v1.1 (megőrzött P01–P09 JSON SHA-256 `7cdc45484005342b...` + v1.1 JSON SHA-256 `2031fbf52f866273...` az `18:58 CET = 17:58 UTC` operatív kiegészítéssel)
- **Benchmark:** A meglévő M5-d referencia-csillag (SLy4, 1.4 Msun, G0_calibrated). Nincs új referencia-csillag és nincs sigma_A^(3)-számítás.

## Státusz és eredmény

- **Eredeti G03:** **FAIL** (`0.0006336400706937403 > 1e-8`), változatlanul megőrizve, soha nem átcímkézve sikeresnek.
- **G03-SC kapu státusza:** Javasolt helyettesítő kapu, **nem elfogadott**.
- **Jelöltfutás kimenetele (mind a 3 tesztelt környezetben):** **FAIL** (kilépési kód `3`).
  - **Kielégített kritériumok:** P01 (egymás melletti eredeti FAIL), P02 (helyi sűrű interpoláns-defektus 5994 belső + 10 egyoldali csomóponti határérték + 993 külső ponton), P03 (külön DOP853 natív végponti integrálású FD4 `h_t = 1e-5` mellett, 0 elhagyott pont, pontonkénti egyezés `<= 5e-10`), P04 (csomóponti állapotfolytonosság `0.0 <= 1e-14`, felszíni illesztés `<= 1e-11`), P05 (toleranciasöprés monoton és `550.8x >= 100x`, lépésközsöprés `<= 1e-9`).
  - **P07:** a futtató becslési jelzése igaz (ESTIMATE_WITH_STABILITY_ARGUMENT_NOT_EXACT_PROOF); nem validáció és nem egzakt korlát; a forrás és a nyers adatok alapján ítélendő meg.
  - **Sikertelen kritérium:** **P06** — `|dM|/M = 5.731e-10 > 1e-10` az elsődleges környezetben (`5.746e-10 > 1e-10` mindkét másodlagos környezetben), míg `|dR|/R = 3.190e-11 <= 1e-9`, `|db1|/|b1| = 2.759e-10 <= 1e-8`, és a `±1e-12` csomópont-érzékenységi próba (`KNOT_SENSITIVITY_PROBE_PM_1E-12`) megfelelt (`eltolódás <= 6.21e-14 <= 1e-9`).
  - **Nem értékelhető kritérium:** **P08** — mivel a P06 sikertelen, a P02–P06 együttes eredménye FAIL, így a P08 célzott negatív kontrollok a specifikáció szerint `NOT_EVALUABLE_BASE_P02_P06_FAILED` státuszúak.
  - **Nem történt küszöblazítás, pontelhagyás vagy módszerváltás.**

## Hitelességi és függetlenségi figyelmeztetés

Ez **azonos szerzőjű belső numerikus ellenőrzés**, nem független validáció. Az egyenletmag (`inputs/tal_sgr_bvp_core.py`), a háttér-ODE, az EOS-tábla és a peremkonstrukció közös. A futtatót az első alapfutás előtt befagyasztottuk (`results/runner_freeze_record_v1_0.json`, SHA-256 `345f009cb2bf01e6e25e79c0ed9ff27b3c4150ef31595c0e793d1375c6968e07`, `2027-01-01 19:49:31 CET (UTC+1) = 18:49:31 UTC`); a befagyasztás nem teszi a kritériumokat vagy a futtatót függetlenné a korábban már ismert eredményektől (v1.0.1 diagnózis, kéregszélességi felismerés, megszakadt próba, megőrzött jóváhagyatlan piszkozat-archívum).

## Környezetenkénti eredmények (P09)

| Környezet | Szerep | P02 belső / csomópont / külső | P03 FD4 / egyezés | P05 mono / 100x / lépés | P06 dM/M (korlát 1e-10) | P08 | Kimenetel / Kilépés |
|---|---|---|---|---|---|---|---|
| Elsődleges: Python 3.13.5 / NumPy 2.5.4 / SciPy 1.18.1 | Újraszámolás | 9.70e-11 / 1.44e-15 / 7.77e-14 | 1.04e-10 / 1.04e-10 | True / 550.8x / 1.28e-10 | **5.731e-10 (FAIL)** | Nem értékelhető | **FAIL / 3** |
| Másodlagos 1: Python 3.12.16 / NumPy 1.26.4 / SciPy 1.17.1 | Tárolt ellenőrzés és újraszámolás | 9.69e-11 / 1.42e-15 / 7.38e-14 | 1.13e-10 / 1.13e-10 | True / 550.8x / 1.28e-10 | **5.746e-10 (FAIL)** | Nem értékelhető | **FAIL / 3** (összevetés PASS) |
| Másodlagos 2: Python 3.12.3 / NumPy 1.26.4 / SciPy 1.17.1 | Tárolt ellenőrzés és újraszámolás | 9.69e-11 / 1.42e-15 / 7.38e-14 | 1.13e-10 / 1.13e-10 | True / 550.8x / 1.28e-10 | **5.746e-10 (FAIL)** | Nem értékelhető | **FAIL / 3** (összevetés PASS) |

## Reprodukció tiszta kicsomagolásból

```bash
# Tárolt adat + manifest ellenőrzése (gyors):
python3 -B scripts/run_g03_sc_candidate.py --mode verify-stored --stored-results results/g03_sc_results_primary_py3135.json

# Elsődleges újraszámolás manifest-ellenőrzéssel:
python3 -B scripts/run_g03_sc_candidate.py --mode recompute --env-label primary_repro --reference-results results/g03_sc_results_primary_py3135.json --workers 8
```

Kilépési kódok: `0` = PASS, `1` = futási/I/O/manifest hiba, `2` = összevetési eltérés, `3` = kapu-/kontrollhiba.

## P06 bukási megjegyzés és a P07 becslés meghatározása

- **Összesített FAIL:** A P02–P05 és a futtató P07 PASS jelzése **nem** írja felül a P06 FAIL eredményt (`|dM|/M = 5.731e-10 > 1e-10` elsődleges; `5.746e-10` másodlagos). A P08 **nem értékelhető**, nem PASS.
- **P06 diagnosztikai nyom:** A háttérfinomítási M-eltérés (~5.205e-10 a `bg_rtol = 3e-12` és `3e-13` között a `results/g03_sc_results_primary_py3135.json` fájlban) **kizárólag diagnosztikai nyom**. **Nem** bizonyítja a P06 bukásának eredetét, és nem indokol küszöbváltoztatást.
- **P07 becslés (nem validáció):** Forrás: `scripts/run_g03_sc_candidate.py`, `run_p07_global_error_estimate` függvény. A futtató `P07: true` jelzése csak a közölt becslési mennyiségek végességét ellenőrzi; **nem** validáció és nem egzakt bizonyítás.
  - **Normák:** `L_inf` (elemenkénti maximális abszolút norma) a `D_overall`, `surface_match_res` és `max_basis_norm_int` mennyiségekre; mátrix `inf`-norma a `condinf_MM_normalized` és `inv_MM_normalized_inf_norm` értékekre; spektrális 2-norma a `cond2_MM_normalized`, `cond2_MM_unnormalized` és az oszlopnormák (`norms`) számára.
  - **Definíció:** `K_stab_estimate = domain_t_span * condinf_MM_normalized * max(1.0, max_basis_norm_int / min(norms))` (~3.081e5, ahol `domain_t_span = ln(2400*R) - ln(r0) = 17.151`, `condinf_MM_normalized = 12.530`, `max_basis_norm_int = 401.84`, `min(norms) = 0.2803`). Ebből: `estimated_global_state_error_from_defect = K_stab_estimate * D_overall` (~2.988e-5), valamint `estimated_b1_error_from_surface_matching = inv_MM_normalized_inf_norm * surface_match_res / norms[2]` (~8.865e-16).
  - **Stabilitási érvelés:** Heurisztikus lineáris-BVP erősítési becslés, amely a log-sugár tartományhosszt, a normalizált felszíni illesztési mátrix kondíciószámát és a belső alapmegoldás-növekedést ötvözi, a nyers JSON-ban közölt 4-szintű háttérfinomítási táblával (`bg_rtol = 3e-10, 3e-11, 3e-12, 3e-13`) együtt.
