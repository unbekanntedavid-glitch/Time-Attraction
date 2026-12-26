# Nagy tömegű 2,01 M_sun multipulzár- és 2,01 + 1,20 M_sun 3G GW korlátok a diszformális TAL + c_13 = 0 Einstein–éter gravitációban (közvetlen BVP v2)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## Tudományos összefoglaló

Közvetlen csatolásfüggő BVP, közös multipulzár (`PSR J1738+0333 + PSR J0348+0432`) és 3G GW Fisher-elemzés a tömegtelen diszformális Idővonzási Törvény (TAL) és a `c_13 = 0` Einstein–éter gravitáció négy realisztikus nukleáris állapotegyenletére (`SLy4`, `APR4`, `MPA1`, `H4`) a sima `c_14 >= 2.0e-6`, `c_1/c_14 in [1.02, 8.0]` tartományon.

### Főbb számszerű eredmények

- **Közvetlen `2,01 M_sun` BVP és túlélő benchmark (B01):** A túlélő `(1.0e-5, 4.0e-6)` benchmark mind a 20 csillaga (`4 EOS x 5 tömeg: 1.20, 1.40, 1.46, 1.80, 2.01 M_sun`, `alpha_Y = 4.699391e-5`) közvetlen BVP-vel számolt mind az öt érzékenységre (`alpha_A, sigma_A, sigma2_on_shell, beta_A, kappa_A`). Mind a `(5.0e-6, 4.0e-6)`, mind a `(2.5e-6, 2.0e-6)` pont kizárt PSR J1738+0333 alapján mind a 4 EOS-en, míg a `(1.0e-5, 4.0e-6)` benchmark mindkét pulzáron átmegy (J1738 `0.1217–0.1460`, J0348 `0.0620–0.0690`). A 8. kapu ezeket az arányokat közvetlenül a nyers 20-csillagos BVP-tömbből számolja újra.
- **Feltételes `c_2`-szelet (B02):** `c_2` az `alpha_2 ~ 0` szeleten feltételes priorként rögzített (Shao et al. 2013, CQG 30, 165019, DOI `10.1088/0264-9381/30/16/165019`, `arXiv:1307.2552`).
- **Szétválasztott közös likelihood-minimumok (F02):** A `chi2_joint_gr = 0.43704293` GR-referencia a vizsgált szeleteken kívül esik, és külön szerepel. A valódi `c_14 = 4.0e-6` szeletminimumok (`c1_best = 3.2e-5`) `1.6900 / 1.7272 / 1.5754 / 1.4455`, a sima 2D-minimumok `1.5129 / 1.5365 / 1.4337 / 1.3383` (SLy4 / APR4 / MPA1 / H4). A valódi szeletminimumhoz viszonyított `Delta chi^2 = 3.8415` `c_1` alsó határok `5.600 / 5.695 / 5.203 / 4.863 x 10^-6` (külön jelölt GR-referenciás küszöbök: `6.626 / 6.785 / 6.048 / 5.524 x 10^-6`).
- **3G GW Fisher-szektor és hatókör-jelölések (F03, S01, S02):**
  - A túlélő `(1.0e-5, 4.0e-6)` benchmarkon a közvetlen 5-érzékenységes BVP -> zárt SPA (`T07 = 0`, új csatolásokon nem validált nyitott tétel) ET-D 40 Mpc égbolt-átlagolt `rho_perp = 0.658–0.939` (`1.80+1.20 M_sun`) és `0.979–1.877` (`2.01+1.20 M_sun`, szemből `2.446–4.691`).
  - A `(c_1, c_14)` GW-kontúrok és `c1_reach_*` skalárok benchmarkkal kalibrált vezető-dipólusos/tömegátviteli közelítések; a kizárt `(5.0e-6, 4.0e-6)` kontrollponton mért 4-pontos eltérés a zárt 5-érzékenységes SPA-tól `9.07% / 10.52% / 8.93% / 5.63%` (nem globális hibaburok).
  - A `0.107%–0.294%` félsáv egyetlen nyitott 2PN-paraméter (`Delta_c2_v4r_ae_bulk`) variációja. A tiszta skalár `alpha_Y` korlátok fagyasztott-válaszú/gyengecsatolású közelítések (`alpha ~ sqrt(alpha_Y)`), nem önálló tiszta skalár BVP-ágak.
- **Ellenőrzés és mutációs audit:** `10/10` kapu átment (`all_passed = True`); `9/9` izolált `/tmp` mutáció elutasítva (benne `M09` valós produkciós `RuntimeError` stale-JSON kontroll).

## Reprodukció tiszta kibontásból

```bash
sha256sum -c SHA256SUMS
python3 compute_tal_multipulsar_2M_bounds.py --use-bvp-from tal_multipulsar_2M_bounds_results.json
python3 plot_tal_multipulsar_2M.py
python3 run_multipulsar_mutations.py
```
