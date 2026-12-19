# Joint Bayesian Multi-Channel Inference for TAL–Einstein–Aether Neutron-Star Observables (v3) / Együttes többcsatornás Bayes-féle elemzés TAL–Einstein–éter neutroncsillag-megfigyelésekhez (v3)

**Author / Szerző:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Date / Dátum:** 2026-12-19  
**License / Licenc:** CC BY-NC 4.0 International — Commercial use only with the author's permission. / Kereskedelmi hasznosítás kizárólag a szerző engedélyével.  
**Superseded records / Felülírt verziók:** v2 (`10.5281/zenodo.25419554`), v1 (`10.5281/zenodo.25416921`) · **Concept DOI:** `10.5281/zenodo.23680546`

---

## English Overview

Version 3 resolves two structural peer-review defects identified in v2 (`10.5281/zenodo.25419554`) while preserving all four v2 corrections (`B01`–`B04`):

1. **V3-1 (Per-EOS signed 2D admixture response):** Replaces v2's SLy4-only unsigned `|alpha2hat|` curve with an EOS-specific, signed two-component decomposition `R_{A,sc} + R_{A,ae0}` calibrated directly from `data/tal_2d_admix_642Hz.json` (SLy4, BSk24, DD2 at 642 Hz), `data/branch_a_admix_nuclear.json` (SLy4, DD2 at 0 Hz), and `data/branch_a_o4_nuclear.json` (all 9 smooth nuclear EOSs), with compactness-based transfer across the remaining 6 EOSs (`APR`, `BSk20`–`BSk26`). The DD2 (`a/b = 1000`) discrepancy drops from `8.93%` to `1.32e-6` (`0.00013%`), all 27 anchor 2D points match to `<= 1.35e-6` with `27/27` signs restored, and BSk24 leave-one-out transfer stays within `0.62%` (`R_sc`), `1.38%` (`C_inf`), and `2.79%` max net error.
2. **V3-2 (Component-level nuisance propagation):** Replaces v2's net multiplicative factor `(1 + delta_mod)` — which could not shift cancellation roots (`0 * (1 + delta_mod) == 0`) — with independent component-level fractional nuisances `(delta_sc, delta_ae)` applied before summing. Both the Branch A root `(a/b)*` (`+/-3.24%` 1σ) and the Branch B generic-`c2` root `c14*` (`+/-4.28%` 1σ) shift smoothly under marginalization.

### Standalone Reproduction
```bash
sha256sum -c SHA256SUMS.txt
python3 code/run_all.py --verify-only
python3 code/run_all.py --verify-only --recompute-evidence
python3 code/run_all.py
```

### Limits of Interpretation
All posterior bounds are conditional on the bundled weak-coupling stellar response tables, the Yagi et al. (2014) binding-energy sensitivity approximation, the `c_13 = 0` slice, and the stated priors. Nothing in this package constitutes a detection of TAL, and this analysis does not decide `l = 1` dynamical stability (studied separately in `10.5281/zenodo.25418033`).

---

## Magyar összefoglaló

A 3. verzió a v2 (`10.5281/zenodo.25419554`) két szerkezeti hibáját zárja le, megőrizve a v2 mind négy javítását (`B01`–`B04`):

1. **V3-1 (EOS-specifikus előjeles 2D keveredési válasz):** A v2 kizárólag az SLy4 előjel nélküli `|alpha2hat|` görbéjét használta, ami DD2-n `a/b = 1000`-nél `8,93%`-os eltérést okozott. A v3 közvetlen EOS-specifikus, előjeles kétkomponensű felbontást (`R_{A,sc} + R_{A,ae0}`) épít (`DD2`, `BSk24`, `SLy4` pontosan `<= 1,35e-6`, `27/27` helyes előjel; a többi 6 EOS kompaktság-átvitellel, BSk24 LOO max hiba `2,79%`).
2. **V3-2 (Komponensszintű zavaróparaméterek):** A v2-es `(1 + delta_mod)` szorzó helyett független `(delta_sc, delta_ae)` paraméterek hatnak az összeadás előtt a külön fizikai járulékokra, így mind az A-ági `(a/b)*` (`+/-3,24%` 1σ), mind a B-ági `c14*` (`+/-4,28%` 1σ) kioltási gyök eltolódik.

### Önálló futtatás és ellenőrzés
```bash
sha256sum -c SHA256SUMS.txt
python3 code/run_all.py --verify-only
python3 code/run_all.py --verify-only --recompute-evidence
python3 code/run_all.py
```
