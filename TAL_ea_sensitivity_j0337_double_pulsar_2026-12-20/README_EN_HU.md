# TAL–Einstein–Aether Coupled Moving-Star Sensitivity & Shared-EOS Joint Pulsar Likelihood (PSR J0337+1715 + PSR J0737-3039A/B)

**Author / Szerző:** David Szabolcsi / Szabolcsi Dávid (ORCID: `0009-0005-6300-074X`)
**Date / Dátum:** 2026-12-20
**License / Licenc:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

---

## English Overview

This standalone bilingual research package executes a three-stage strong-field empirical program on the unified luminal-tensor TAL–Einstein–Aether slice (c_13 = 0, alpha_2 = 0, x_rel = 0, minimal universal matter coupling, G_N = G_ae / (1 - c_14 / 2)), replacing earlier static sensitivity surrogates (`s_G(N_B)` / Tolman–Komar) with the **genuine coupled moving-star Einstein–Aether boundary-value problem (BVP)** and enforcing a **shared nuclear equation of state (EOS)** across all stars simultaneously.

### Key Results
1. **Step 0 (Fail-Hard EOS & Negative-Control Gate):** 4/4 modern nuclear EOSs (`SLy4`, `BSk24`, `DD2`, `APR`) pass thermodynamic first-law, causality, and baryon-density gates; 5/5 dedicated typed-exception negative controls (`EOSUnitError`, `MissingBaryonDensityError`, `NonFiniteInputError`, `ForbiddenExtrapolationError`, `CrossBranchMismatchError`) pass with exact error-code checks.
2. **Step 1 (Genuine Coupled Moving-Star EA Sensitivity Reference Point):**
   - Exact GR limit (c_14 -> 0 => sigma_A = 0) and weak-field convergence to Foster (2007) / Yagi et al. (2014) (ratio 0.9989 at C = 2e-4 for both alpha_2 = 0 and alpha_2 != 0).
   - Two genuinely independent numerical BVP solvers (Method A: adaptive `DOP853` bidirectional shooting; Method B: implicit `Radau` + Chebyshev–Lobatto spectral collocation) agree to 8.35e-6 (`SLy4`), 6.34e-4 (`BSk24`), 1.60e-4 (`DD2`), and 9.39e-5 (`APR`) at M = 1.4359 Msun.
   - Genuine s_1^2 dependence confirmed: sigma_A/c_14 varies by +4.48% (`DD2`) to +6.19% (`APR`) across s_1^2 in [1, 100].
   - Strong-field relativistic suppression vs. prior static Tolman–Komar surrogate: genuine BVP sigma_A/c_14 = 0.340–0.402, i.e. 0.524x–0.578x of the prior static surrogate (0.614–0.767).
3. **Step 2 (PSR J0337+1715 & Double Pulsar PSR J0737-3039A/B + Degeneracy Audit):**
   - All 12 neutron-star models (3 stars x 4 EOSs) validated with both Method A and Method B; white-dwarf sensitivities explicitly computed (sigma_WD1/c_14 = 5.735e-5).
   - Genuine cancellation factors: J0337 K = 1.00014–1.00016; J0737 K = 19.51–21.18 (s_1^2 = 1) to 22.05–23.51 (s_1^2 = 100), monotonic sigma_A > sigma_B across all 4 EOSs.
   - (c_14, s_1^2) Fisher audit: non-degenerate for s_1^2 ~ 1–5 (cond(F) = 5.9 at s_1^2 = 1), but asymptotically degenerate for s_1^2 >= 10 (cond(F) = 1.2e3 at s_1^2 = 10, 7.9e4 at s_1^2 = 50).
4. **Step 3 (Shared-EOS Joint Likelihood):**
   - Consistent with GR (chi^2_joint(0) = 0.6384, Delta chi^2_min = 0, ln B_10 = -0.469 log-uniform / -2.557 linear prior).
   - 1D 95% CL upper bounds (uniform shared EOS): J0337 alone 3.636e-6 (s_1^2 = 1) to 3.830e-6 (s_1^2 = 100); J0737 alone 4.525e-6 to 2.161e-5; **Joint** 2.526e-6 (s_1^2 = 1) to 3.604e-6 (s_1^2 = 100); profiled over s_1^2 >= 1: c_14 <= 3.604e-6.
   - Three-state grid (88 points): `30 ALLOWED`, `36 EXCLUDED`, `22 UNEVALUATED` (subluminal s_1^2 < 1 explicitly tagged `UNEVALUATED`).
   - Future instrument-specific detectability promises are explicitly left **OPEN** pending dedicated telescope noise and timing-baseline modeling.

### Quick Standalone Verification
```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
python3 code/run_all.py
```

---

## Magyar összefoglaló

Ez az önállóan futtatható, kétnyelvű kutatási csomag az egységes luminális-tenzor TAL–Einstein–Aether szeleten (c_13 = 0, alpha_2 = 0, x_rel = 0, minimális univerzális anyagcsatolás, G_N = G_ae / (1 - c_14 / 2)) hajtja végre a háromlépcsős erőstérbeli programot: a korábbi statikus érzékenységi helyettesítő (`s_G(N_B)` / Tolman–Komar) helyett a **valódi, csatolt mozgócsillag Einstein–Aether peremérték-feladatot (BVP)** oldja meg két független numerikus módszerrel, és **közös nukleáris állapotegyenletet (EOS)** kényszerít ki egyidejűleg mindhárom neutroncsillagra.

### Fő eredmények
1. **0. lépés (fail-hard EOS- és negatívkontroll-kapu):** 4/4 modern nukleáris EOS (`SLy4`, `BSk24`, `DD2`, `APR`) és 5/5 dedikált kivételosztályos negatív kontroll pontos hibakóddal zöld.
2. **1. lépés (valódi csatolt mozgócsillag-EA érzékenységi referenciapont):** pontos GR-határ, gyengetérbeli konvergencia (0,9989 arány C = 2e-4-nél), két független BVP-megoldó (A: DOP853; B: Radau + Csebisev) egyezése 8,35e-6–6,34e-4, igazolt +4,48%–+6,19%-os s_1^2-függés, és 0,524x–0,578x-os erőstérbeli elnyomás a korábbi statikus helyettesítőhöz képest.
3. **2. lépés (PSR J0337+1715 és Kettős Pulzár PSR J0737-3039A/B + degeneráció-vizsgálat):** valódi kioltási tényezők (J0337 K = 1,00014–1,00016; J0737 K = 19,51–23,51, monoton sigma_A > sigma_B), valamint Fisher-mátrix audit (kis s_1^2 ~ 1–5 tartományban nem degenerált, s_1^2 >= 10-től aszimptotikusan degenerált).
4. **3. lépés (közös EOS-es együttes likelihood):** GR-rel összhangban (chi^2_joint(0) = 0,6384, ln B_10 = -0,469 log-egyenletes / -2,557 lineáris priorral); együttes 1D 95% CL felső korlát c_14 <= 2,526e-6 (s_1^2 = 1) .. 3,604e-6 (s_1^2 = 100); 88 pontos diagnosztikai rácson `30 ALLOWED`, `36 EXCLUDED`, `22 UNEVALUATED`. A jövőbeli műszerspecifikus mérhetőségi ígéretek kifejezetten **NYITVA** maradnak.
