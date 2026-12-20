# TAL_ea_reachable_window_roadmap_2026-12-20

**English:** Next-Generation Reachability Forecast and Out-of-Sample EA Consistency Test in the Fixed TAL Realization ($c_{13}=0$) on the Physically Reachable Window $c_{14} \in [10^{-7}, 3.03\times 10^{-6}]$.

**Magyar:** Következő generációs elérhetőségi előrejelzés és illesztésből kihagyott EA-konzisztenciateszt a rögzített TAL-megvalósításban ($c_{13}=0$) a fizikailag elérhető $c_{14} \in [10^{-7}, 3{,}03\times 10^{-6}]$ ablakon.

- **Author / Szerző:** David Szabolcsi / Szabolcsi Dávid (ORCID: `0009-0005-6300-074X`)
- **Date / Dátum:** 2026-12-20
- **License / Licenc:** CC BY-NC 4.0 International — Commercial use only with the author's permission / Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
- **Concept DOI:** `10.5281/zenodo.23680546`
- **Prior DOIs:** `10.5281/zenodo.25460122` (3D moving-star BVP & pulsar network), `10.5281/zenodo.25461744` (current-epoch measurability comparison)

---

## Erratum & Methodological Corrections vs. `10.5281/zenodo.25461744`

1. **FIX 1 (PSR J1012+5307 error decomposition, Ding et al. 2020, *ApJ* 896, 85):** Corrected from `sigma_obs=0.6 fs/s, sigma_astro=6.070 fs/s` to exact `sigma_obs = 4.0 fs/s`, `sigma_astro = sqrt(6.1^2 - 4.0^2) = 4.6054 fs/s`, `sigma_tot = 6.100 fs/s`; timing-only curve and 2D $(F_{\rm obs}, F_{\rm astro})$ contours recomputed from scratch.
2. **FIX 2 (Strict Likelihood / SNR Self-Consistency for J0348+0432, `NC-9`):** Separated into three self-consistent branches (`L_ANT13`, `L_FRESH_OBS`, `L_FRESH_ZERO_OFFSET`) using the exact same J0348 dataset and $\sigma$ in both the allowed-region likelihood and SNR evaluation. Under real observed `L_FRESH_OBS` ($+42.3 \pm 10.49\,\mathrm{fs\,s^{-1}}$ opposite-sign offset), the 95% CL ceiling tightens $3.0\times$ to $c_{14} \le 5.559\times 10^{-7}$ (SLy4, $s_1^2=1$).
3. **FIX 3 (Leak-Proof Calibration-Only Likelihood, `NC-6b`):** Dedicated `compute_calibration_only_likelihood` evaluates $\chi^2_{\rm cal}$ strictly from raw observables of calibration channels only; verified to exact `max_abs_diff == 0.0` under $1000\times$ perturbations of every held-out channel.
4. **FIX 4 (Honest Scientific Scoping — Zone III):** Renamed to **Out-of-Sample EA Consistency Test in the Fixed TAL Realization** ($c_{13}=0$). Violating a cross-system ratio band can refute **that specific fixed realization** under its parameter, EOS, and mass assumptions (and on the $\alpha_2=0$ slice), **NOT the entire TAL framework**; conversely, satisfying it does **NOT** distinguish TAL from generic $c_{13}=0$ Einstein--Aether models yielding identical predictions.

---

## Standalone Reproduction / Önálló futtatás

```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
python3 code/run_all.py
```
