# Empirical Detectability and Winning Astrophysical Channel in the Unified Time Attraction Law (Einstein–Aether Sector)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.  
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

**Concept DOI:** `10.5281/zenodo.23680546`

---

## English Overview

This standalone, reproducible bilingual research package executes a strict **4-step empirical detectability and winning-channel study** for the pure, minimally coupled luminal-tensor Einstein–Aether sector of the Time Attraction Law (TAL–EA, $c_{13} = 0$, $x_{\rm rel} = 0$). Its goal is to establish honestly whether a reliably measurable TAL signal survives inside the observationally allowed parameter region, and to close ONLY the single winning astrophysical channel with two genuinely independent numerical and statistical methods plus a pre-registered data test.

### Checkpoint 1: Fail-Hard Unified-Model & EOS Gate (`code/verify_eos_gate.py`, `code/verify_unified_model_gate.py`)
Executed BEFORE any allowed-region or channel-ranking calculation. Passing these positive and negative controls establishes a verified foundation so all downstream bounds apply to the exact same physical model — it is not by itself a physical confirmation of TAL.
- **EOS Gate (`verify_eos_gate.py`):** Verifies CGS / SI / geometric ($G=c=1$, $\mathrm{km}^{-2}$) unit conversions across 4 modern nuclear EOSs (`SLy4`, `BSk24`, `DD2`, `APR`), explicitly separates mass-energy density $\varepsilon$ from rest-mass density $\rho_0 = m_B n_B = (\varepsilon + P)e^{-H}$ ($m_B = m_u = 1.66053906660\times 10^{-24}\,\mathrm{g}$), verifies the thermodynamic first law $d\varepsilon/dn_B = (\varepsilon+P)/n_B$ to $2.1\times 10^{-9}\text{--}2.9\times 10^{-8}$, verifies monotonicity, causality ($0 < c_s^2 \le 1$), LALSuite CubicSpline vs PCHIP residuals, and fixed-baryon-number ($N_B$) conservation ($|\Delta N_B/N_B| < 10^{-10}$, contrasting $s_G(N_B) = 0.142\text{--}0.173$ against the erroneous fixed-$h_c$ derivative $1.500$).
- **Unified-Model Cross-Branch Gate (`verify_unified_model_gate.py`):** Passes 55/55 algebraic and cross-branch identity checks proving Solar System, Strong-Field Pulsar, and Black Hole branches share the exact same $(c_1, c_2, c_3, c_4)$, $G_N = G_{\rm ae}/(1-c_{14}/2)$, $G_{\rm cosmo}/G_N$, minimal universal metric coupling, and exact GR limit ($c_i \to 0$). Demonstrates genuine strong-field vs weak-field separation for PSR J0337+1715 ($1.4359\,M_\odot$): $s_G(N_B)$ and $S_{\rm sf,ode}$ exceed the weak-field binding limit $S_{\rm wf} = (M_b-M)/M$ by $1.51\times\text{--}1.71\times$, with Komar mass agreement $7.4\times 10^{-13}\text{--}3.8\times 10^{-9}$.
- **11/11 Strict Fail-Hard Negative Controls (`NC-01` .. `NC-07`):** Deliberately inject wrong units (`EOSUnitError` / `E_UNIT_MISMATCH`), missing baryon density (`MissingBaryonDensityError` / `E_MISSING_NB`), `NaN`/`+Inf` (`NonFiniteInputError` / `E_NONFINITE_DATA`), forbidden extrapolation (`ForbiddenExtrapolationError` / `E_FORBIDDEN_EXTRAPOLATION`), and cross-branch mismatches (`CrossBranchMismatchError` / `E_CROSS_BRANCH_MISMATCH`), asserting exact exception subclass, `error_code`, and reason.

### Step 2: Allowed Parameter Region (`code/allowed_region.py`)
- **Tier A (Solar System + GW170817 + BBN, NO pulsars):** $c_{13}=0$; Solar System LLR $|\alpha_1| \le 10^{-4} \implies c_{14} \le 2.50\times 10^{-5}$ on the $\alpha_2=0$ ($c_2 = c_{14}/(1-2c_{14})$) slice; generic untuned $c_2 \le 0.0741$ (BBN) gives $c_{14} \le 8.00\times 10^{-7}$ (solar-spin $|\alpha_2| \le 4\times 10^{-7}$).
- **Tier B (Strong-Field Pulsars, conservative DD2 EOS, 95% CL):**
  - PSR J0337+1715 SEP (Voisin et al. 2020): $c_{14} \le 3.95\times 10^{-6}$ (all $s_1^2 \ge 1$).
  - PSR J1738+0333 dipole (Freire et al. 2012): $c_{14} \le 2.35\times 10^{-6}$ ($s_1^2=1$) to $7.05\times 10^{-6}$ ($s_1^2 \gg 1$).
  - Double Pulsar PSR J0737-3039A/B (Kramer et al. 2021): $c_{14} \le 8.12\times 10^{-7}$ ($s_1^2=1$) to $2.43\times 10^{-6}$ ($s_1^2 \gg 1$).
  - Isolated MSPs (Shao et al. 2013) on untuned $c_2$: $c_{14} \le 3.20\times 10^{-9}$.
- **BH Numerical Test Point $c_{14} = 0.10$:** Explicitly `EXCLUDED` ($4{,}000\times$ above Tier A LLR, $2.0\times$ above BBN, $23{,}929\times$ above J0337 SEP, $38{,}512\times$ above J1738 dipole).
- **Three-State Classification (`ALLOWED`, `EXCLUDED`, `UNEVALUATED`) & Cancellation Guard:** Explicitly tags subluminal ($s_1^2 < 1$) and singular/out-of-domain points `UNEVALUATED` (never coerced to `EXCLUDED`), and reports cancellation factors $K = 2001$ ($\alpha_2=0$ locus), $K = 25.2$ (Double Pulsar $s_A - s_B$), and $K = 1.002$ (PSR J0337+1715 $s_{\rm NS} - s_{\rm WD}$).

### Step 3: Pre-Registered Channel Ranking (`code/channel_ranking.py`, `code/preregistered_ranking_rule.json`)
Inside the surviving Tier A+B allowed region ($c_{14} = 2.43\times 10^{-6}$), ranking by $\mathcal{D} = |\Delta\mathcal{O}_{\rm TAL-GR}|/\sqrt{\sigma_{\rm meas}^2 + \sigma_{\rm model}^2 + \sigma_{\rm degen}^2}$:
1. **#1 Winner — Triple Pulsar SEP (PSR J0337+1715):** $\mathcal{D} = 1.724$ (degeneracy fraction $9.7\%$, $K = 1.002$, independent of $s_1^2$).
2. **#2 Double Pulsar (PSR J0737-3039A/B):** $\mathcal{D} = 1.472$ (strong cancellation $K=25.2$, Galactic-potential degeneracy).
3. **#3 WD–NS Binary Dipole (PSR J1738+0333):** $\mathcal{D} = 0.547$.
4. **#4 MSP Preferred-Frame $\hat{\alpha}_1$ (J1738):** $\mathcal{D} = 0.505$.
5. **#5–#9 All Black-Hole & BBN Channels:** $\mathcal{D} \in [8.4\times 10^{-8},\, 9.0\times 10^{-4}]$ (even ET/CE/LISA QNM reaches only $\mathcal{D} = 9.0\times 10^{-4}$ inside the allowed region).

### Step 4: Two-Method Independent Closure & Pre-Registered Data Test (`code/winning_channel_closure.py`)
Closes ONLY PSR J0337+1715 with two genuinely different solvers:
- **Method A:** $r$-coordinate explicit `DOP853` shooting + fixed-$N_B$ $s_A^{(G)}$ + Bayesian marginalized evidence ($\ln B_{10}$).
- **Method B:** Lindblom log-enthalpy $h$-coordinate implicit `Radau` (exact fixed surface $h=0$) + relativistic slow-motion ODE $S_{\rm sf,ode}$ + frequentist profile-likelihood $\Delta\chi^2$.
- **Solver cross-check:** $\Delta R/R = 1.1\text{--}2.1\times 10^{-11}$, $\Delta M_b/M_b = 4.1\times 10^{-12}\text{--}2.0\times 10^{-10}$, $\Delta S_{\rm ode}/S_{\rm ode} = 7.6\times 10^{-10}\text{--}5.2\times 10^{-9}$.
- **Pre-registered outcome on Voisin et al. (2020):** Consistent with GR ($\Delta\chi^2 = -0.293$, $\ln B_{10} = -0.172$ log-uniform / $-2.164$ linear-uniform), marginalized 95% CL upper bound $c_{14} \le 3.36\times 10^{-6}$ (Method A) / $3.79\times 10^{-6}$ (Method B), current non-detectability ($\mathcal{D} \le 1.72 < 3$), and exact future-instrument thresholds for decisive $\mathcal{D} \ge 3$: $1.8\times$ timing improvement (**FAST/MeerKAT + Nançay**) for $c_{14}=2.43\times 10^{-6}$, $5.5\times$ (**SKA1-Mid/ngVLA**) for $c_{14}=8.12\times 10^{-7}$, and $44.6\times$ (**SKA2**) for $c_{14}=10^{-7}$.

---

## Magyar összefoglaló

Ez az önálló, reprodukálható, kétnyelvű kutatási csomag az Idővonzás Törvénye (TAL) tiszta, minimálisan csatolt luminális Einstein–Aether ágára ($c_{13} = 0$, $x_{\rm rel} = 0$) hajt végre szigorú **4 lépéses empirikus mérhetőségi és nyertes-csatorna vizsgálatot**. Célja annak őszinte eldöntése, hogy a megfigyelésileg megengedett paramétertartományban marad-e megbízhatóan mérhető TAL-jel, majd kizárólag a #1 nyertes asztrofizikai csatorna lezárása két valóban független numerikus és statisztikai módszerrel, előre rögzített adatpróbával.

- **1. ellenőrzőpont (Egységesített modell- és EOS-kapu):** 4/4 nukleáris EOS (SLy4, BSk24, DD2, APR) termodinamikai ($d\varepsilon/dn_B = (\varepsilon+P)/n_B$, $2{,}1\times 10^{-9}\text{--}2{,}9\times 10^{-8}$), kauzalitási, egységkonverziós és rögzített barionszámú ($N_B$) ellenőrzése; 55/55 algebrai és kereszt-ágú azonosság (Naprendszer / pulzár / feketelyuk); 11/11 szigorú negatív kontroll pontos kivétel-osztállyal és hibakóddal (`EOSUnitError`, `MissingBaryonDensityError`, `NonFiniteInputError`, `ForbiddenExtrapolationError`, `CrossBranchMismatchError`). E kapuk zöld jelzése megbízható alapot teremt az egységes modellhez — önmagában nem fizikai bizonyítéka a TAL-nak.
- **2. lépés (Megengedett tartomány, 95% CL):** Tier A (Naprendszer LLR + GW170817 + BBN): $c_{14} \le 2{,}50\times 10^{-5}$. Tier B (erőstérbeli pulzárok, DD2): PSR J0337+1715 SEP $c_{14} \le 3{,}95\times 10^{-6}$ (minden $s_1^2 \ge 1$); Kettős Pulzár J0737-3039A/B $c_{14} \le 8{,}12\times 10^{-7}$ ($s_1^2=1$) ill. $2{,}43\times 10^{-6}$ ($s_1^2 \gg 1$). A feketelyuk-tesztpont ($c_{14}=0{,}10$) $4000\times$-esen kizárt (`EXCLUDED`). Háromállapotú besorolás (`ALLOWED`, `EXCLUDED`, `UNEVALUATED`) és kioltásvédelmi audit ($K=2001$ az $\alpha_2=0$ helyen, $K=25{,}2$ a Kettős Pulzárban, $K=1{,}002$ a PSR J0337+1715-ben).
- **3. lépés (Előre rögzített csatorna-rangsor):** #1 nyertes: **Hármas pulzár SEP (PSR J0337+1715)** ($\mathcal{D} = 1{,}724$, degenerációs hányad $9{,}7\%$). Minden feketelyuk-csatorna $\mathcal{D} \le 9{,}0\times 10^{-4}$ a megengedett tartományban.
- **4. lépés (Két független módszer + adatpróba a PSR J0337+1715-re):** $r$-koordinátás `DOP853` vs. Lindblom $h$-koordinátás implicit `Radau` ($10^{-11}\text{--}10^{-9}$ egyezés). A Voisin et al. (2020) adatok GR-konzisztensek ($\Delta\chi^2 = -0{,}293$, $\ln B_{10} = -0{,}172$), marginalizált 95% CL felső korlát $c_{14} \le 3{,}36\times 10^{-6}$ (A módszer) / $3{,}79\times 10^{-6}$ (B módszer). A döntő $\mathcal{D} \ge 3$ eléréséhez $1{,}8\times$ (FAST/MeerKAT + Nançay) ill. $5{,}5\times$ (SKA1-Mid/ngVLA) időzítési pontosság-javulás szükséges.

---

## Reproducibility / Reprodukálhatóság

```bash
sha256sum -c SHA256SUMS.txt
python3 code/run_all.py
python3 code/verify_package.py
```
