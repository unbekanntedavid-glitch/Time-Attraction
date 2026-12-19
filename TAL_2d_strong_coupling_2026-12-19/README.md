# Self-Consistent 2D Strong-Coupling Rotating TAL–Einstein–Aether Neutron Stars and Dynamical Stability Analysis

**Author / Szerző:** David Szabolcsi / Szabolcsi Dávid (ORCID: `0009-0005-6300-074X`)  
**Date / Dátum:** 2026-12-19  
**Predecessor (weak-coupling 2D test-field benchmark):** DOI `10.5281/zenodo.25415027`  

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.  
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

---

## English Overview

This standalone bilingual research archive extends the weak-coupling 2D axisymmetric test-field benchmark (`10.5281/zenodo.25415027`) to **self-consistent 2D strong-coupling rotating neutron star equilibria** and **2D rotating dynamical stability spectra** in the Time Attraction Law (TAL) coupled Einstein–aether framework across three realistic nuclear equations of state (`SLy4`, `BSk24`, `DD2`) from static ($f = 0$) up to near-Keplerian rapid rotation ($f approx 0.95,f_K$).

### Key Scientific Results
1. **Symbolic First-Principles Derivation (`results/symbolic_strong_checks.json`):** All 8 SymPy verification checks pass from the covariant action, including exact weak-coupling reduction, exact Hilbert metric variation of $T^{(\phi+\mathrm{ae})}_{\mu\nu}$ with on-shell unit-timelike Lagrange multiplier projection, nonlinear TAL exponential lapse coupling $e^{-x c_0 \chi_0}$, diagonal $m=0$ kinetic mass matrices, exact vanishing of the gyroscopic operator at $\Omega = 0$, and exact $\Omega = 0$ kinetic isotropy.
2. **Exact Weak-Coupling Recovery:** At $x_{\mathrm{scale}} = 10^{-3}$ and $f = 642\,\mathrm{Hz}$ ($M = 1.4\,M_\odot$), the self-consistent solver reproduces `10.5281/zenodo.25415027` to **$0.0298\%$ (`SLy4`)**, **$0.0743\%$ (`BSk24`)**, and **$0.0093\%$ (`DD2`)** (all $< 0.1\%$).
3. **2D Strong-Coupling Backreaction ($642\,\mathrm{Hz}$, $M = 1.4\,M_\odot$):**
   - Coupled 2D virial identities (`GRV2`, `GRV3`, including scalar and aether stress-energy) remain $< 5 \times 10^{-5}$ up to $x_{\mathrm{scale}} = 10^4$ ($x_{\mathrm{eff}} = 0.0374$, $\sim 1\%$ radius contraction, $-2.4\%$ to $-2.8\%$ fixed-$H_c$ mass shift) and reach $\sim 1$–$3 \times 10^{-3}$ at extreme $\mathcal{O}(1)$ coupling $x_{\mathrm{scale}} = 2 \times 10^5$ ($x_{\mathrm{eff}} = 0.748$, $-10.7\%$ to $-11.4\%$ radius contraction, $-35.0\%$ to $-38.5\%$ fixed-$H_c$ mass shift, and $+6.35\%$ to $+6.55\%$ fixed-$M$ moment-of-inertia shift after a non-monotonic sign reversal).
   - **Nonlinear $\hat{\alpha}_2$ Enhancement & Zero-Crossing:** Normalized $\hat{\alpha}_2 / x_{\mathrm{scale}}$ rises nonlinearly by $+16.5\%$ (`SLy4`: $9.647 \times 10^{-7} \to 1.124 \times 10^{-6}$ at $x_{\mathrm{scale}} = 3 \times 10^4$), then crosses zero and reverses sign between $x_{\mathrm{scale}} = 5 \times 10^4$ and $10^5$ across all three EOS.
4. **2D Rotating Dynamical Stability ($m = 0$ Turning-Point + Even/Odd Spectra & $m = 1$ Rotating QEP):**
   - All $1.4\,M_\odot$ rotating equilibria satisfy axisymmetric turning-point stability $(\partial \ln M / \partial \ln \rho_c)_J > 0$ and $m = 0$ even-parity stability $\omega^2 > 0$.
   - The physically viable parameter set `b1` remains **strictly dynamically stable** ($\mathrm{Im}(\omega) = 0$) from $f = 0$ up to $\sim 0.95\,f_K$ and up to $x_{\mathrm{scale}} = 3 \times 10^4$ (with `SLy4 b1` reaching the exact Einstein–aether kinetic ghost boundary $c_1 + c_4(1+U^2) = 0$ at $x_{\mathrm{scale}} = 5 \times 10^4$).
   - For the unstable $\ell = 1$ benchmark `u1`, exact $f = 0$ isotropy between $m = 0$ odd and $m = 1$ holds to **$1.13 \times 10^{-11}$**. Rapid rotation gyroscopically splits the $m = 1$ mode into a propagating overstable mode ($\mathrm{Re}(\omega) < 0$) and **suppresses its growth rate $\mathrm{Im}(\omega)$ by $78.3\%$ (`SLy4` at $950\,\mathrm{Hz}$), $78.4\%$ (`BSk24` at $840\,\mathrm{Hz}$), and $86.1\%$ (`DD2` at $810\,\mathrm{Hz}$)** (compared with $-23\%$ to $-26\%$ for $m = 0$ odd).
5. **Independent Cross-Checks & Grid Convergence:** Spherical vs LORENE surface-fitted coordinate cross-check agrees to $0.165\%$ at $x_{\mathrm{scale}} = 1$ and $2.60\%$ at $x_{\mathrm{scale}} = 3 \times 10^4$; KEH grid refinement $(121,19) \to (241,33)$ converges $R_{\mathrm{eq}}$ to $5.4 \times 10^{-6}$ and $I$ to $3.7 \times 10^{-5}$; GLL-SEM stability refinement converges to $< 0.05\%$.

### Directory Structure & Standalone Reproduction
- `code/`: All 10 self-contained Python modules (zero absolute paths, zero external network dependencies):
  - `derive_2d_strong_coupling.py` — SymPy covariant action derivation & kernel generator
  - `tal_2d_strong_kernels.py` — Generated numerical kernels
  - `eos_nuclear.py`, `eos_read2009.py` — Tabulated nuclear EOS interpolators (`eos_data/lalsuite/`)
  - `rotstar_2d.py`, `tal_aether_2d_solve.py` — 2D KEH/CST & GLL-SEM base solvers
  - `rotstar_2d_coupled.py` — Self-consistent 2D strong-coupling coupled solver
  - `stability_2d_rotating.py` — 2D turning-point, $m=0$ even/odd, and $m=1$ rotating QEP solver
  - `run_2d_strong_coupling.py` — Full 3-EOS production runner
  - `make_figures.py` — Publication figure generator from `results/*.json`
- `eos_data/lalsuite/`: Nuclear EOS tables (`SLy4`, `BSk24`, `DD2`)
- `results/`: Structured JSON & CSV outputs for all computed tables and validation checks
- `figures/`: 4 publication-grade figures (PDF + 300 DPI PNG)
- `reports/`: Bilingual scientific reports (`TAL_2d_strong_coupling_2026-12-19_EN.{tex,pdf}` and `_HU.{tex,pdf}`)
- `SHA256SUMS.txt`: Cryptographic SHA-256 manifest covering every file in this archive

```bash
# Verify archive integrity
sha256sum -c SHA256SUMS.txt

# Re-run symbolic verification & figure generation (fast)
python3 code/derive_2d_strong_coupling.py
python3 code/make_figures.py

# Re-run full 3-EOS strong-coupling & 2D stability production suite (~6 min on 4 cores)
python3 code/run_2d_strong_coupling.py
```

---

## Magyar összefoglaló

Ez az önálló, kétnyelvű kutatási csomag a gyenge csatolású 2D tengelyszimmetrikus tesztmezős alapesetet (`10.5281/zenodo.25415027`) terjeszti ki **önkonzisztens 2D erős csatolású forgó neutroncsillag-egyensúlyokra** és **2D forgó dinamikai stabilitási spektrumokra** az Idővonzás Törvénye (TAL) csatolt Einstein–éter keretrendszerében három realisztikus nukleáris állapotegyenletre (`SLy4`, `BSk24`, `DD2`), statikus esettől ($f = 0$) egészen a Kepler-határ közeli gyors forgásig ($f \approx 0{,}95\,f_K$).

### Főbb tudományos eredmények
1. **Szimbolikus első elvű levezetés (`results/symbolic_strong_checks.json`):** Mind a 8 SymPy-ellenőrzés pontosan teljesült a kovariáns hatásból: egzakt gyenge csatolású redukció, a $T^{(\phi+\mathrm{ae})}_{\mu\nu}$ Hilbert-féle metrikus variációja az egység-időszerű Lagrange-multiplikátor projekcióval, nemlineáris TAL exponenciális lapse-csatolás ($e^{-x c_0 \chi_0}$), diagonális $m=0$ kinetikus tömegmátrixok, a giroszkopikus operátor egzakt eltűnése $\Omega = 0$ esetén, valamint egzakt $\Omega = 0$ kinetikus izotrópia.
2. **Gyenge csatolású referencia visszaadása:** $x_{\mathrm{scale}} = 10^{-3}$ és $f = 642\,\mathrm{Hz}$ ($M = 1{,}4\,M_\odot$) mellett az önkonzisztens megoldó **$0{,}0298\%$ (`SLy4`)**, **$0{,}0743\%$ (`BSk24`)** és **$0{,}0093\%$ (`DD2`)** relatív eltéréssel adja vissza a `10.5281/zenodo.25415027` eredményeit (mind $< 0{,}1\%$).
3. **2D erős csatolású visszacsatolás ($642\,\mathrm{Hz}$, $M = 1{,}4\,M_\odot$):**
   - A skalár- és éter-energiaimpulzus-tenzort is tartalmazó 2D viriál-azonosságok (`GRV2`, `GRV3`) $x_{\mathrm{scale}} = 10^4$-ig $< 5 \times 10^{-5}$ szinten maradnak ($x_{\mathrm{eff}} = 0{,}0374$, $\sim 1\%$ sugárkontrakció, $-2{,}4\%$ – $-2{,}8\%$ rögzített $H_c$ melletti tömegeltolódás), és extrém $\mathcal{O}(1)$ csatolásnál ($x_{\mathrm{scale}} = 2 \times 10^5$, $x_{\mathrm{eff}} = 0{,}748$) is $\sim 1$–$3 \times 10^{-3}$ maradnak ($-10{,}7\%$ – $-11{,}4\%$ sugárkontrakció, $-35{,}0\%$ – $-38{,}5\%$ tömegeltolódás, valamint nem-monoton előjelváltás után $+6{,}35\%$ – $+6{,}55\%$ tehetetlenségi nyomaték növekedés rögzített $M = 1{,}4\,M_\odot$ mellett).
   - **Nemlineáris $\hat{\alpha}_2$ erősödés és előjelváltás:** A normált $\hat{\alpha}_2 / x_{\mathrm{scale}}$ érték $x_{\mathrm{scale}} = 3 \times 10^4$-ig nemlineárisan növekszik (`SLy4`: $+16{,}5\%$), majd $x_{\mathrm{scale}} = 5 \times 10^4$ és $10^5$ között mindhárom állapotegyenletnél zérushelyen halad át és előjelet vált.
4. **2D forgó dinamikai stabilitás ($m = 0$ fordulóponti + páros/páratlan spektrum és $m = 1$ forgó QEP):**
   - Minden $1{,}4\,M_\odot$ forgó egyensúly stabil a tengelyszimmetrikus fordulóponti feltétel ($(\partial \ln M / \partial \ln \rho_c)_J > 0$) és az $m = 0$ páros paritású módusok ($\omega^2 > 0$) szerint.
   - A fizikailag életképes `b1` paraméterkészlet **szigorúan dinamikailag stabil** ($\mathrm{Im}(\omega) = 0$) $f = 0$-tól $\sim 0{,}95\,f_K$-ig és $x_{\mathrm{scale}} = 3 \times 10^4$-ig (`SLy4 b1` $x_{\mathrm{scale}} = 5 \times 10^4$-nél eléri az egzakt Einstein–éter kinetikus szellemhatárt: $c_1 + c_4(1+U^2) = 0$).
   - Az instabil $\ell = 1$ `u1` tesztkészletnél az $f = 0$ izotrópia $m = 0$ páratlan és $m = 1$ között **$1{,}13 \times 10^{-11}$** pontossággal fennáll. A gyors forgás giroszkopikusan felhasítja az $m = 1$ módust ($\mathrm{Re}(\omega) < 0$), és **erősen csillapítja a növekedési rátáját ($\mathrm{Im}(\omega)$): $-78{,}3\%$ (`SLy4`, $950\,\mathrm{Hz}$), $-78{,}4\%$ (`BSk24`, $840\,\mathrm{Hz}$) és $-86{,}1\%$ (`DD2`, $810\,\mathrm{Hz}$)** (szemben az $m = 0$ páratlan módus $-23\%$ – $-26\%$ csökkenésével).
5. **Független keresztellenőrzések és rácskonvergencia:** A gömbi és LORENE felszínhez illesztett koordinátarendszerek közötti eltérés $0{,}165\%$ ($x_{\mathrm{scale}} = 1$) és $2{,}60\%$ ($x_{\mathrm{scale}} = 3 \times 10^4$); a KEH rácsfinomítás $(121,19) \to (241,33)$ $5{,}4 \times 10^{-6}$-ra konvergálja $R_{\mathrm{eq}}$-t és $3{,}7 \times 10^{-5}$-re $I$-t; a GLL-SEM stabilitási rácsfinomítás $< 0{,}05\%$-ra konvergál.
