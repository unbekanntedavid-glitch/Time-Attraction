# Joint Bayesian Multi-Channel Inference for TAL–Einstein–Aether Neutron-Star Observables — Version 2 (peer-review corrections B01–B04)
# Együttes bayesi többcsatornás kiértékelés a TAL–Einstein–aether neutroncsillag-megfigyelésekre — 2. változat (B01–B04 bírálati javítások)

**Author / Szerző:** David Szabolcsi (Szabolcsi Dávid) — ORCID: [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)  
**Date / Dátum:** 2026-12-19  
**Supersedes / Felváltja:** version 1, DOI [10.5281/zenodo.25416921](https://doi.org/10.5281/zenodo.25416921)  
**Concept DOI / Koncepció-DOI:** [10.5281/zenodo.23680546](https://doi.org/10.5281/zenodo.23680546)

---

## English

This standalone bilingual archive revises the version 1 Bayesian multi-channel inference of the coupled Time Attraction Law (TAL)–Einstein–aether neutron-star parameter space across nine modern nuclear equations of state (`SLy4`, `APR`, `BSk20`, `BSk21`, `BSk22`, `BSk24`, `BSk25`, `BSk26`, `DD2`). It addresses four peer-review items:

- **B01 — Solar-System vs. MSP separation.** The bound `|α₂| < 2×10⁻⁹` in Will (2014, Table 4) comes from millisecond pulsars. The Solar-System channel now uses only LLR `|α₁| < 10⁻⁴` and the solar spin-axis bound `|α₂| < 2.4×10⁻⁷` (conservative `4×10⁻⁷`). The MSP value is kept only as a v1-style audit run.
- **B02 — Shao et al. (2013) likelihoods and common-data Bayes factors.** Per-object heavy-tailed MSP likelihoods are built from Shao et al. (2013), Section 4, Eqs. (5)–(15) and Table 1. The universal-`α̂₂` model is evaluated on exactly the same two pulsar measurements. On common data `ln B_per/univ = −0.023 ± 0.0002` (Branch B) and `−0.012 ± 0.0001` (Branch A); v1 reported `+0.619` and `+0.223` with a universal model based on the combined bound `1.6×10⁻⁹`.
- **B03 — Unified response model.** One response `α̂₂(c₁₄, c₂, a/b, M, EOS, f)` covers both coupling branches, masses, EOSs and spin frequencies, with an explicit fractional error budget (`σ_mod = 4.40%` Branch B, `3.48%` Branch A) propagated through the nuisance parameter `δ_mod`.
- **B04 — Binary pulsars and EOS weights.** The binary-pulsar channel uses Yagi et al. (2014), Eqs. (107), (110), (114), (116) and (184), with `κ_s = 1.00 ± 0.20`. GW170817 + PSR J0740+6620 EOS weights are compared with uniform `1/9` weights (`ln B = −0.0091 ± 0.0002`). These channels are **not** a TAL detection and do **not** decide the dynamical stability of the `ℓ = 1` sector.

Headline v2 results (Branch B, per-object, tuned `c₂`, log-uniform prior): `c₁₄ < 1.89×10⁻⁸`, `x_TAL/x_b1 < 1.57×10⁻²` (95% upper limits); Branch A at `x_TAL = x_b1`: `a/b > 141` (95% lower limit). All 15 four-chain MCMC configurations satisfy `max R̂ ≤ 1.0039` and `min ESS ≥ 2349`. Independent Gauss–Legendre quadrature agrees with the MCMC within `0.044 dex` over 12 quantiles; Sobol evidence half-split errors are `|Δ ln Z| ≤ 1.6×10⁻⁴`.

### Contents
| Path | Description |
|---|---|
| `code/tal_multichannel_model_v2.py` | unified response model and multi-channel likelihoods (B01–B04) |
| `code/shao2013_msp_likelihood.py` | Shao et al. (2013) heavy-tailed MSP likelihood table and evaluator (B02) |
| `code/run_bayesian_mcmc_v2.py` | four-chain affine-invariant ensemble MCMC, 15 configurations |
| `code/independent_quadrature_and_evidences_v2.py` | Gauss–Legendre quadrature check, Sobol evidences, Bayes factors, v1→v2 table |
| `code/make_figures_v2.py` | generates `figures/` |
| `code/run_all.py` | verification (`--verify-only`) and full rerun (`--full`) driver |
| `code/eos_nuclear.py`, `code/eos_read2009.py`, `code/compute_eos_tidal_and_sensitivities.py` | EOS / TOV / tidal utilities used to prepare the EOS inputs |
| `data/` | observational channels, EOS summaries, Branch A/B response tables, LALSuite EOS tables |
| `results/` | likelihood table, MCMC summary, posterior samples, quadrature check, evidences, v1→v2 comparison |
| `figures/` | five publication figures (PNG 300 dpi and PDF) |
| `reports/` | English and Hungarian reports (PDF and LaTeX source) |
| `SHA256SUMS.txt` | SHA-256 checksums of every file in this archive except itself |

### Reproduction (from a clean extraction; Python 3 with `numpy`, `scipy`, `matplotlib`)
~~~bash
sha256sum -c SHA256SUMS.txt
python3 code/run_all.py --verify-only                          # fast verification, about 10 s
python3 code/run_all.py --verify-only --recompute-evidence      # also re-integrates the 9 Sobol evidences
python3 code/make_figures_v2.py                                # regenerate figures
python3 code/run_all.py --full                                 # rerun Shao table, MCMC, quadrature, evidences, figures
~~~
All paths are resolved relative to the scripts, so the archive runs from any directory.

---

## Magyar

Ez az önálló, kétnyelvű archívum a csatolt Idővonzás Törvénye (TAL)–Einstein–aether neutroncsillag-paramétertér 1. változatú bayesi többcsatornás kiértékelését vizsgálja felül kilenc modern nukleáris állapotegyenlet mentén, és négy bírálati pontra válaszol:

- **B01 — Naprendszer és MSP szétválasztása.** A Will (2014, 4. táblázat) `|α₂| < 2×10⁻⁹` korlátja ezredmásodperces pulzárokból származik. A Naprendszer-csatorna csak az LLR `|α₁| < 10⁻⁴` és a Nap forgástengelyéből kapott `|α₂| < 2.4×10⁻⁷` (konzervatív: `4×10⁻⁷`) korlátot használja; az MSP-érték csak v1-szerű audit-futásban szerepel.
- **B02 — Shao et al. (2013) likelihoodok és közös adatú Bayes-faktorok.** Az objektumonkénti, nehéz farkú MSP-likelihoodok Shao et al. (2013) 4. szakaszából, (5)–(15) egyenleteiből és 1. táblázatából készülnek. Az univerzális `α̂₂` modellt pontosan ugyanazon a két pulzármérésen értékeljük ki. Közös adatokon `ln B_per/univ = −0.023 ± 0.0002` (B ág) és `−0.012 ± 0.0001` (A ág); a v1 `+0.619` és `+0.223` értéket közölt az `1.6×10⁻⁹` kombinált korlátra épülő univerzális modellel.
- **B03 — Egységes válaszmodell.** Egyetlen `α̂₂(c₁₄, c₂, a/b, M, EOS, f)` válasz fedi le mindkét csatolási ágat, a tömegeket, az állapotegyenleteket és a forgási frekvenciákat, kifejezett relatív hibakerettel (`σ_mod = 4.40%` B ág, `3.48%` A ág), amelyet a `δ_mod` zavaró paraméter propagál.
- **B04 — Kettős pulzárok és állapotegyenlet-súlyok.** A kettőspulzár-csatorna Yagi et al. (2014) (107), (110), (114), (116) és (184) egyenleteit használja, `κ_s = 1.00 ± 0.20` mellett. A GW170817 + PSR J0740+6620 állapotegyenlet-súlyokat összevetjük az egyenletes `1/9` súlyokkal (`ln B = −0.0091 ± 0.0002`). Ezek a csatornák **nem** jelentik a TAL kimutatását, és **nem** döntik el az `ℓ = 1` szektor dinamikai stabilitását.

A v2 fő eredményei (B ág, objektumonkénti, hangolt `c₂`, log-egyenletes prior): `c₁₄ < 1.89×10⁻⁸`, `x_TAL/x_b1 < 1.57×10⁻²` (95%-os felső korlát); A ág `x_TAL = x_b1` mellett: `a/b > 141` (95%-os alsó korlát). Mind a 15 négyláncú MCMC-konfiguráció kielégíti a `max R̂ ≤ 1.0039` és `min ESS ≥ 2349` feltételt. A független Gauss–Legendre kvadratúra 12 kvantilisre `0.044 dex`-en belül egyezik az MCMC-vel; a Sobol-evidenciák félmintás hibája `|Δ ln Z| ≤ 1.6×10⁻⁴`.

### Futtatás (tiszta kicsomagolás után)
~~~bash
sha256sum -c SHA256SUMS.txt
python3 code/run_all.py --verify-only
python3 code/make_figures_v2.py
~~~

---

## License / Licenc
© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.  
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
