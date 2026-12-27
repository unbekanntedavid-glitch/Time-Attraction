# TAL harmadrendű boost-érzékenység sigma_{A,red}^(3) — Javított v2 (S3-R02 + S3-R03 + A opció + B opció felmérés)

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · **Dátum:** 2026-12-27

> **© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**

## Összefoglaló

Elkülönített javított v2 kiadás **egyetlen kanonikus referenciacsillagon** (SLy4, `M = 1,40 M_sun`, rögzített `G_N/G_0 = 1.0000057396608033`, `G_0 = 0.9999942603721402`):

- **Redukált modellbeli köztes referencia és tapasztalati numerikus hiba (S3-R03 javítva):** `sigma_{A,red}^(3) = (+1,054854 +/- 0,000529) x 10^-5` (tapasztalati numerikus rel. `0,0501% = 5.014e-04`). A nem igazolt `1e-4` csonkolási feltételezés elkülönítve szerepel (RSS `(+1,054854 +/- 0,000539) x 10^-5`, rel. `0,0511%`); a `G14` kapu NEM tanúsít fizikai pontosságot.
- **Fail-closed FEM-konvergencia (S3-R02):** az új `G15_all_fem_solves_converged_and_finite` kapu minden FEM-megoldáson (`102` db) ellenőrzi a véges akciót, véges mezőket és `gnorm <= tol` feltételt (`0` sikertelen, `max_gnorm = 3.775e-12`). Natív futás: `15/15` PASS; izolált mutációk: `10/10` PASS (`M01..M10`, mind `exit 1`, `0` traceback). Az `M08` a befagyasztott `Couplings.G` mezőt `object.__setattr__` hívással állítja át (a közvetlen értékadás `FrozenInstanceError` hibát dob), és a `G02` kapu utasítja el.
- **B opció felmérés:** kétnyelvű EN/HU felmérés (`TAL_sigmaA3_OpcioB_Felmeres_2026-12-27_HU.pdf` és `TAL_sigmaA3_OptionB_Assessment_2026-12-27_EN.pdf`) a csomagban; a B opció a választott tudományos cél külön indítási döntéshez kötve.
- **Hatókör:** egyetlen csillag; nincs 24 csillagos rács, nincs hullámforma/likelihood; mindkét út a közös `tal_sgr_bvp_core.py` (SHA-256 `e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207`) magra épül.

## Gyors visszajátszás

```bash
sha256sum -c SHA256SUMS
PYTHON_CPU_COUNT=2 python3 compute_tal_sigmaA3_reference_star.py
python3 plot_tal_sigmaA3_convergence.py
PYTHON_CPU_COUNT=2 python3 run_tal_sigmaA3_mutations.py
```

## Licenc

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
