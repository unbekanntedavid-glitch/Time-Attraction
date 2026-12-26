# TAL ellenőrző csomag v2 (2026-12-26): hat modul + közvetlen BVP diagnosztika egy archívumban (HU)

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  
**Dátum:** 2026. december 26.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## Áttekintés

Ez a javított v2 ellenőrző csomag egyetlen önálló archívumban egyesíti a hat TAL + `c_13 = 0` Einstein–éter kutatási modult (`01`–`06`), az önálló `diagnostics/` közvetlen BVP ellenőrző készletet és a gyökérszintű `verify_all_6.py` auditort. A korábbi v1 archívum külön könyvtárban változatlanul megőrzésre került.

### Főbb v2 javítások (B01–B04, F01–F03, S01–S03, V2-C01–V2-C02)

- **B01 közvetlen BVP csatolásfüggés:** A `diagnostics/` mappa tartalmazza a 448 bejegyzéses közvetlen BVP boost-rácsot, a 16 szigorúan kizárt köztes validációs csillagot, a 20 túlélő benchmarkcsillagot mind az öt érzékenységgel (`alpha_A, sigma_A, sigma2_on_shell, beta_A, kappa_A`) és a 16 kizárt kontrollcsillagot. Mind a `(5.0e-6, 4.0e-6)` (`0.2152–0.2682`), mind a `(2.5e-6, 2.0e-6)` (`0.2384–0.3161`) pont kizárt PSR J1738+0333 alapján mind a 4 EOS-en; a `(1.0e-5, 4.0e-6)` benchmark mindkét pulzáron átmegy (J1738 `0.1217–0.1460`, J0348 `0.0620–0.0690`).
- **B02 hivatkozás és feltételes `c_2`-szelet:** Shao et al. (2013), CQG 30, 165019, DOI `10.1088/0264-9381/30/16/165019`, `arXiv:1307.2552`; `c_2` az `alpha_2 ~ 0` szeleten feltételes priorként jelölve.
- **B03 / B04 / V2-C01 / V2-C02:** Produkciós `RuntimeError` stale-JSON felülírási kontroll (`M09`) a `05` és `06` modulon; véges, tisztán relatív numerikus összehasonlító (`rtol = 1e-12`, `atol = 0`, egzakt nulla, szigorú bool/int) a `verify_all_6.py` és `diagnostics/tal_b01_direct_bvp_diagnostic.py` fájlokban (8/8 egységteszt, 5/5 sértetlen B01, 7/7 diagnosztikai adatrontás + 1/1 véges `06` `sigma_A`-rontás elutasítva); előjelbiztos utófeldolgozás a `diagnostics/generate_b01_direct_bvp_grid.py` szkriptben (0 figyelmeztetés, szigorú JSON `allow_nan=False`).
- **F02 / F03 / S01 / S02:** A `chi2_joint_gr = 0.43704293` GR-referencia szétválasztva a valódi szelet- és sima 2D-minimumoktól a `06` modulban; a benchmark közvetlen 5-érzékenységes BVP -> zárt SPA (`T07 = 0` nyitott tétel), míg a GW-kontúrok és `c1_reach_*` skalárok benchmarkkal kalibrált közelítések 4-pontos kontroll-eltéréssel (`5.63%–10.52%`); a tiszta-EA (`05`) és tiszta skalár (`06`) görbék fagyasztott-válaszú/gyengecsatolású közelítések; a `0.107%–0.294%` félsáv egyetlen paraméter (`Delta_c2_v4r_ae_bulk`) variációja.

## Moduljegyzék

| Mappa | Tartalom |
|---|---|
| `01_2PN_GW_fazis/` | Egzakt racionális 2PN levezetés: EIH, nem-dipólus fluxus, 2PN dipólus, SPA (`218/218` egzakt racionális kapu, `37/37` mutáció) |
| `02_realisztikus_EOS_NS_racs/` | Realisztikus nukleáris EOS NS-rács (SLy4, APR4, MPA1, H4; `24/24` csillag, `8/8` mutáció) |
| `03_T07_harmadrendu_erzekenyseg/` | Harmadrendű adiabatikus `T07` érzékenységek (`5/5` kapu, `7/7` mutáció) |
| `04_Fisher_GW_detektalhatosag_2PN/` | 4x4 Fisher-mátrix detektálhatóság aLIGO, ET-D, CE esetén (`9/9` kapu, `9/9` mutáció) |
| `05_parameterter_korlatok/` | Közvetlen BVP `(c_1, c_14, alpha_Y)` paramétertér-korlátok (`8/8` kapu, `9/9` mutáció) |
| `06_multipulzar_2M_korlatok/` | Közvetlen BVP `2,01 M_sun` multipulzár- és `2,01+1,20 M_sun` 3G GW korlátok (`10/10` kapu, `9/9` mutáció) |
| `diagnostics/` | B01 közvetlen BVP diagnosztika (`5/5`), generátor (`V2-C02`) és `8+7+1` F01/V2-C01 kontrollkészlet |

## Ellenőrzés tiszta kibontásból

```bash
sha256sum -c SHA256SUMS
python3 verify_all_6.py
python3 diagnostics/tal_b01_direct_bvp_diagnostic.py --verify-json
python3 diagnostics/run_tal_f01_negative_controls.py
python3 -W error::RuntimeWarning diagnostics/generate_b01_direct_bvp_grid.py --verify-postproc-from diagnostics/tal_b01_direct_bvp_diagnostic_results.json
```
