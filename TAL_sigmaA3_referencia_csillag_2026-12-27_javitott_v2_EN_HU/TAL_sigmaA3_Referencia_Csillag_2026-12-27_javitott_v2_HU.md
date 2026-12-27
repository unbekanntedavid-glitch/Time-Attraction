# TAL harmadrendű boost-érzékenység ($\sigma_{A,\mathrm{red}}^{(3)}$) — Redukált modell referenciacsillag (SLy4, $M = 1,40\,M_\odot$, javított v2)

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · **Dátum:** 2026-12-27

> **© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**

## 1. Kiadási hatókör (S3-R02 + S3-R03 + A opció köztes megfogalmazás)

Ez az elkülönített javított v2 csomag megvalósítja az **S3-R02** (központi fail-closed FEM-konvergencia és végesérték-kapu `G15` minden FEM-hívásra, valamint pontosan címkézett `M01..M10` negatív kontrollok) és az **S3-R03** (JSON-ból dinamikusan, azonos skálázással generált főképlet automatikus konzisztencia-ellenőrzéssel) javításokat, az **A opció szerinti redukált modellbeli köztes referencia** megfogalmazásával. A választott tudományos cél a **B opció** (a fizikai $\sigma_A^{(3)}$ igazolása a kihagyott metrika- és folyadék-visszahatások kiszámításával/korlátozásával ugyanezen a csillagon), amelynek indításáról a mellékelt kétnyelvű B opció felmérés (`TAL_sigmaA3_OpcioB_Felmeres_2026-12-27_HU.pdf`) alapján születik külön döntés. 24 csillagos rács és hullámforma-/likelihood-futtatás nem történt.

- **Redukált funkcionál hatóköre:** a 6 aktív boost-/skalármezőt $(W_1, B_1, W_3, B_3, \delta\phi_0, \delta\phi_2)$ a befagyasztott kalibrált statikus metrikán és befagyasztott Brown-folyadékáramon $J^\mu = (J^0,0,0,0)$ stacionarizáljuk. A „nemlineáris” vagy „egzakt” jelzők kizárólag erre a 6 mezős redukált funkcionálra vonatkoznak.
- **EOS és referenciacsillag:** SLy4 (Read et al. 2009), $M = 1,40\,M_\odot$; $h_c = 0.2416620366$, $m_0 = 2.06727505$ km ($M = 1.4000000000\,M_\odot$), $M_b = 1.5462367087\,M_\odot$, $R = 11.706074$ km, $C = 0.17659783$, $\phi_\infty = 0$.
- **Benchmark csatolások:** $c_1 = 1.0e-05$, $c_{14} = 4.0e-06$, $c_2 = 4.001032000256002e-06$, $c_{13} = 0$, $\alpha_Y = 4.6993913360149166e-05$, $a = 1.933819227138e-03$.
- **Rögzített kalibráció:** $G_N/G_0 = 1.0000057396608033$ (+5.739661 ppm), $G_0 = 0.9999942603721402$ ($G_N=1$), `max_G0_drift = 0.0` mind a 110 sablonponton (`G02`).
- **Pontos definíció (T07 `javitott_v2`):** $\sigma_A^{(3)} \equiv -d^3(\ln m_A)/d(\ln\gamma_A)^3|_{M_b,\phi_\infty=0,\text{EOS},\text{csat.},G_0}$, egzakt $K_A^{(6)}$ egyezéssel (`G01`).

## 2. Fő eredmény (S3-R03 javítva) és elkülönített hibabüdzsé

- **Redukált modell főértéke és tapasztalati numerikus hibája:**
  $$\sigma_{A,\mathrm{red}}^{(3)} = (+1,054854 \pm 0,000529) \times 10^{-5} \qquad (\text{tapasztalati numerikus rel. hiba } 0,0501\% = 5.014e-04).$$
- **Nem igazolt modellcsonkolási feltételezés (elkülönítve):** a $10^{-4}$ relatív ($1,055\times 10^{-9}$ abszolút) érték nem igazolt biztonsági feltételezés, NEM bizonyított felsőkorlát. Az ezzel képzett RSS-összeg $(+1,054854 \pm 0,000539) \times 10^{-5}$ (rel. 0,0511% = 5.113e-04). A `G14` kapu csak ezt a redukált modellbeli küszöböt ellenőrzi, és NEM tanúsítja a kihagyott visszahatások fizikai pontosságát.

| Hibaösszetevő | Abszolút | Relatív | Státusz |
|---|---:|---:|---|
| Sablon-csonkolás (6-pt vs 5-pt, $h_x^* = 0,008$) | 5.227e-09 | 4.955e-04 | Tapasztalati (redukált modell) |
| Richardson-diagnosztika (nincs az RSS-ben) | 3.109e-10 | 2.947e-05 | Diagnosztika |
| Radiális FEM-háló (400/480 vs 200/240) | 2.946e-10 | 2.793e-05 | Tapasztalati (redukált modell) |
| Külső perem (6000 R vs 2400 R) | 6.728e-10 | 6.378e-05 | Tapasztalati (redukált modell) |
| Szögirányú Gauss-Legendre (16 vs 12) | 3.364e-10 | 3.189e-05 | Tapasztalati (redukált modell) |
| Newton-tolerancia (1e-15 vs 1e-13) | 5.566e-12 | 5.276e-07 | Tapasztalati (redukált modell) |
| **Tapasztalati numerikus hiba (RSS)** | **5.289e-09** | **5.014e-04** | **Redukált modellen igazolt** |
| Nem igazolt $O(\epsilon_c^2)$ csonkolási feltételezés | 1.055e-09 | 1.000e-04 | **Nem igazolt feltételezés (B opció célja)** |
| RSS (tapasztalati + nem igazolt feltételezés) | 5.393e-09 | 5.113e-04 | Nem tanúsít fizikai pontosságot |

## 3. Faà di Bruno láncszabály, konvergencia és két út összevetése

- **Harmadrendű Faà di Bruno (`log1p`, `G01` PASS, `0` Float-atom 43 kifejezésen):** $g'''(0) = 8f'''(0) + 24f''(0) + 8f'(0)$, $\sigma_A^{(3)} = 48L_6/m_0 - \sigma_A^3 - 6\sigma_A^2 - 3\sigma_A\sigma_A^{(2)} - 8\sigma_A - 6\sigma_A^{(2)}$.
- **Platóválasztás (`h_x* = 0.008`, $v_{\max} = 0.28859$):** minimum $|6\text{pt}-5\text{pt}|/|6\text{pt}| = 4.955e-04$ (Richardson 2.947e-05).

| $h_x$ | $v_{\max}$ | 4-pt $O(h_x)$ | 5-pt $O(h_x^2)$ | 6-pt $O(h_x^3)$ | $|6\text{pt}-5\text{pt}|/|6\text{pt}|$ |
|---:|---:|---:|---:|---:|---:|
| 2e-05 | 0.01414 | 2.474944e-03 | 4.412484e-03 | 2.680919e-03 | 6.459e-01 |
| 5e-05 | 0.02236 | 3.638168e-04 | 1.069101e-03 | 2.226576e-03 | 5.198e-01 |
| 0.0001 | 0.03163 | 3.912801e-05 | 9.726248e-05 | 1.955643e-04 | 5.027e-01 |
| 0.0002 | 0.04474 | 1.285238e-05 | 1.225933e-05 | 1.261158e-06 | 8.721e+00 |
| 0.0005 | 0.07080 | 1.089547e-05 | 1.150383e-05 | 1.249341e-05 | 7.921e-02 |
| 0.001 | 0.10025 | 1.061116e-05 | 1.065784e-05 | 1.079173e-05 | 1.241e-02 |
| 0.002 | 0.14213 | 1.060556e-05 | 1.055847e-05 | 1.056637e-05 | 7.472e-04 |
| 0.004 | 0.20202 | 1.065603e-05 | 1.054952e-05 | 1.055538e-05 | 5.550e-04 |
| 0.008 * | 0.28859 | 1.076440e-05 | 1.054331e-05 | 1.054854e-05 | 4.955e-04 |
| 0.016 | 0.41655 | 1.098768e-05 | 1.052854e-05 | 1.054849e-05 | 1.891e-03 |
| 0.032 | 0.61411 | 1.145544e-05 | 1.046611e-05 | 1.055632e-05 | 8.546e-03 |

- **Két út összevetése (redukált modell):** 2. út P2-FEM `1.05485364e-05` vs 1. út SymPy $O(v^6)$ BVP `1.05491394e-05` (rel. eltérés `5.717e-05` = 0,0057%, `G11`). Direkt ($\Psi_3$ nélkül): `-9.83077909e-06` vs `-9.82961814e-06` (rel. `1.181e-04`, `G12`). Mindkét út közös statikus BVP-magot (`tal_sgr_bvp_core.py`) és közös befagyasztott metrika-/folyadék-csonkolást használ.
- **Alacsonyabb rendű regresszió (`G05`):** $\sigma_A$ rel. `7.951e-05`; $\sigma_A^{(2)}$ direkt `1.230e-04`; $\sigma_A^{(2)}$ on-shell `9.917e-05`.

## 4. Fail-closed FEM-konvergencia (`G15`), mutációk (`10/10`) és 4D megjegyzések

- **S3-R02 fail-closed megoldóaudit (`G15` PASS):** minden FEM-megoldás ellenőrzött véges akcióra, véges mezőkre és `gnorm <= tol` feltételre. Natív futás: `102/102` konvergált, `failed_solves = 0`, `max_gnorm = 3.775e-12`, `max_nit = 5`. Natív kapuk: `15/15` PASS.
- **Negatív kontroll mutációs sorozat (`10/10 PASS`, mind `exit 1`, `0` traceback):** `M01_corrupt_logged_G0_reporting`, `M02_corrupt_faa_di_bruno_sign`, `M03_corrupt_6pt_stencil_weight`, `M04_omit_Psi3_l1_in_route1`, `M05_inject_sympy_float_atom`, `M06_corrupt_m0_normalization`, `M07_drop_lower_order_faa_di_bruno_term`, `M08_real_retune_fem_cp_G`, `M09_fem_solve_constant_grad_max_iter`, `M10_fem_solve_nan_grad`. Az `M08` a befagyasztott (frozen) `Couplings` dataclass `G` mezőjét `object.__setattr__` hívással állítja át, mert a közvetlen értékadás `FrozenInstanceError` hibát dob, mielőtt bármely kapu lefutna. Az újrafuttatás az `M08`-at exit 1 kóddal, traceback nélkül, hamis `G02` kapuval utasítja el.
- **4D alapkapuból átvett pontosítások:** (a) az Euler-Lagrange-ellenőrzés nullát ad mondat a nyers EL-eredmény és a kovariáns együttható különbségére vonatkozik; (b) $c_2 \ge c_{14}/(1-2c_{14})$ kifejezetten a $c_2>0, c_{14}<1/2$ ágra érvényes.

---
**© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**
