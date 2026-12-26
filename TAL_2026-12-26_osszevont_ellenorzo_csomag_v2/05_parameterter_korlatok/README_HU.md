# Közös diszformális TAL + c_13 = 0 Einstein–éter (c_1, c_14, alpha_Y) paramétertér-korlátok (közvetlen BVP v2)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## Tudományos összefoglaló

A tömegtelen diszformális Idővonzási Törvény (TAL) és a `c_13 = 0` Einstein–éter csatolástér `(c_1, c_14, alpha_Y)` közvetlen peremérték-feladatból (BVP) számolt vizsgálata négy realisztikus, szakaszonként politróp nukleáris állapotegyenletre (`SLy4`, `APR4`, `MPA1`, `H4`) a sima `c_14 >= 2.0e-6`, `c_1/c_14 in [1.02, 8.0]` tartományon (448 boost-rácsbejegyzés, 16 szigorúan kizárt köztes validációs csillag `2.91e-5–9.86e-4` `sigma_A` és `5.65e-12–4.58e-9` `alpha_A` relatív hibával; a kis `c_14 <= 1.0e-6` tartomány 34 nempozitív `sigma_A` póluspontjára nincs spline-extrapoláció).

### Főbb számszerű eredmények

- **Egzakt `c_13 = 0` azonosságok és feltételes `c_2`-szelet (B02):** `c_T^2 = 1` (GW170817/GRB 170817A); Cherenkov-stabilitás `c_V^2 = c_1/c_14 >= 1`, `c_S^2 >= 1`; PPN `alpha_1 = -4 c_14`; feltételes erőstérbeli `alpha_hat_2 < 1.6e-9` szelet (Shao et al. 2013, CQG 30, 165019, DOI `10.1088/0264-9381/30/16/165019`, `arXiv:1307.2552`, `c_2` feltételes priorként rögzítve); BBN `|G_cosmo/G_N - 1| <= 1/8`; Cassini `alpha_Y < 1.445e-4`.
- **Közvetlen BVP PSR J1738+0333 kontrollok (B01; Freire et al. 2012, MNRAS 423, 3328):**
  - Eredeti referencia `(5.0e-6, 4.0e-6)`: `|Pdot_D/Pdot_GR| = 0.2152–0.2682` (kizárt mind `2-sigma` `0.18773`, mind csonkolt Gauss 95% CL `0.21170` mellett mind a 4 EOS-en).
  - Korábbi felezett pont `(2.5e-6, 2.0e-6)`: `|Pdot_D/Pdot_GR| = 0.2384–0.3161` (szigorúan rosszabb és kizárt mind a 4 EOS-en).
  - Túlélő benchmark `(1.0e-5, 4.0e-6)`: `|Pdot_D/Pdot_GR| = 0.1217–0.1460` (megengedett mind a 4 EOS-en).
  - Sima tartományú `c_14 = 4.0e-6` alsó határok `c_1`-re: `5.712e-6–7.114e-6` (`2-sigma`), `5.077e-6–6.240e-6` (csonkolt Gauss 95% CL).
- **Fagyasztott-válaszú közelítés jelölése (S02):** A tiszta-EA görbe (`alpha_Y = 0`) megtartja a rögzített nemzérus `alpha_Y = 4.699391e-5` mellett számolt `sigma_A`-spline-t; fagyasztott-válaszú/gyengecsatolású közelítés, nem önálló tiszta-EA BVP-ág.
- **Ellenőrzés és mutációs audit:** `8/8` kapu átment (`all_passed = True`); `9/9` izolált `/tmp` mutáció elutasítva (benne `M09` valós produkciós `RuntimeError` stale-JSON felülírási kontroll).

## Reprodukció tiszta kibontásból

```bash
sha256sum -c SHA256SUMS
python3 compute_tal_parameter_bounds.py
python3 plot_tal_parameter_bounds.py
python3 run_parameter_bounds_mutations.py
```
