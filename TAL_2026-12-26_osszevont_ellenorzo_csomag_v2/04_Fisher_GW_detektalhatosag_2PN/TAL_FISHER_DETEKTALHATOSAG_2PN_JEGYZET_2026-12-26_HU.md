# TAL 2PN + T07 gravitációshullám-fázis: illesztett szűrős (matched-filter) és 4×4 Fisher-mátrixos detektálhatósági tanulmány

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  
**Licenc:** CC BY-NC 4.0 International — © 2026 Szabolcsi Dávid  
**Dátum:** 2026-12-26  
**Bemeneti adatok (relatív útvonalon, módosítás nélkül átmásolva):** `inputs/tal_realistic_eos_ns_grid_results.json`, `inputs/tal_t07_sensitivities_results.json`

---

## 1. Módszertani elhatárolás és őszinte feltételes státusz

Jelen önálló tanulmány a hitelesített **TAL 2PN (+ `T07`) SPA gravitációshullám-fázis** megkülönböztethetőségét vizsgálja négy realisztikus nukleáris állapotegyenleten (`SLy4`, `APR4`, `MPA1`, `H4`), három kettős neutroncsillag-konfiguráción (`1,46 + 1,27 M_☉` GW170817-szerű, `1,40 + 1,40 M_☉` szimmetrikus, `1,80 + 1,20 M_☉` aszimmetrikus) és három interferométeres detektoron (`aLIGO Design`, `ET-D` 10 km-es háromszög, `Cosmic Explorer` 40 km).

- **Feltételes érvényesség:** Minden jel–zaj viszony ((\rho)), ortogonális maradék jel–zaj viszony ((\rho_perp)), illesztési eltérés ((1 - mathrm{FF})) és megkülönböztethetőségi horizont ((D_{1sigma}, D_{3sigma})) **szigorúan a zárt 2PN (+ `T07`) szektorra** és a dokumentált analitikus detektor-zajközelítésekre vonatkozik a referenciakötéseknél ((c_1 = 5\times 10^{-6}), (c_2 = 4{,}00103200026\times 10^{-6}), (c_{14} = 4\times 10^{-6}), (c_{13} = 0)).
- **Nyitott 2PN blokkok:** A még le nem zárt 4D ömlesztett és hullámzóna-tagok (`T07` (O(v^6)) (sigma_A^{(3)}), `T08` éter-tértagok, `R08`–`R10` sugárzási fluxus, `D09`–`D10` dipól-farok/közeltéri tagok) pontos lineáris érzékenységeit ugyanezen a `4×4` Fisher-projekción vezetjük át (5. szakasz).

---

## 2. Analitikus detektor-zajsűrűségek (PSD) és amplitúdó-konvenciók

### 2.1. SPA amplitúdó-konvenciók (különválasztva)
Az SPA hullámalak (\tilde{h}(f) = mathcal{A} f^{-7/6} e^{ipsi(f)}) a ([f_{min}, f_{mathrm{ISCO}}]) sávban, ahol (f_{mathrm{ISCO}} = (6^{3/2}pi M T_odot)^{-1}) és (T_odot = 4{,}9254909476412675\times 10^{-6},mathrm{s}):

- **Optimális, szembenéző (face-on, zenit feletti) amplitúdó** ((90^circ)-os L-interferométer):
  [mathcal{A}_{mathrm{opt}} = sqrt{\frac{5}{24}},\frac{c}{pi^{2/3} D_L},(mathcal{M}_c T_odot)^{5/6}.]
- **Égbolt-, polarizáció- és inklináció-átlagolt RMS amplitúdó:**
  [mathcal{A}_{mathrm{avg}} = \frac{2}{5},mathcal{A}_{mathrm{opt}} = \frac{1}{sqrt{30},pi^{2/3}},\frac{c}{D_L},(mathcal{M}_c T_odot)^{5/6}.]

### 2.2. Egyoldalú zaj-PSD közelítések ((S_h(f)) [(mathrm{Hz}^{-1})])
1. **aLIGO Design (Ajith 2011, *Phys. Rev. D* 84, 084037, (4.7) egyenlet):** egyetlen (90^circ)-os 4 km-es L-interferométer, (f_{min} = 20,mathrm{Hz}):
   [S_h^{mathrm{aLIGO}}(f) = 10^{-48}left(0{,}0152,x^{-4} + 0{,}2935,x^{9/4} + 2{,}7951,x^{3/2} - 6{,}5080,x^{3/4} + 17{,}7622\right),quad x = \frac{f}{245{,}4,mathrm{Hz}}.]
2. **Einstein Telescope ET-D (analitikus xilofon-illesztés: Hild et al. 2011, *Class. Quantum Grav.* 28, 094013):** egyetlen (90^circ)-ekvivalens 10 km-es interferométerre ((x = f/100,mathrm{Hz}), (f_{min} = 5,mathrm{Hz})):
   [S_h^{mathrm{ET-D,1L}}(f) = 10^{-50}left(1{,}70\times 10^{-6},x^{-8} + 0{,}85,x^{-2} + 7{,}80,x^{-0{,}25} + 0{,}65,x^{1{,}90}\right).]
   **Háromszög-geometria szorzó (kifejezetten rögzítve):** három egymásba ágyazott (60^circ)-os interferométer kar-szög szorzója (sin(60^circ) = sqrt{3}/2), kvadratúrában összegzett hálózati SNR-szorzója (sqrt{3}cdot(sqrt{3}/2) = 3/2), azaz (S_h^{mathrm{ET-D,3Delta}}(f) = \frac{4}{9},S_h^{mathrm{ET-D,1L}}(f)).
3. **Cosmic Explorer CE 40 km (Kastha et al. 2018, *Phys. Rev. D* 98, 124033, (3.7) egyenlet; Abbott et al. 2017 CE-wb illesztés):** egyetlen (90^circ)-os 40 km-es L-interferométer, (f_{min} = 5,mathrm{Hz}):
   [S_h^{mathrm{CE}}(f) = 5{,}62\times 10^{-51} + 6{,}69\times 10^{-50},f^{-0{,}125} + 7{,}80\times 10^{-31},f^{-20} + 4{,}35\times 10^{-43},f^{-6} + 1{,}63\times 10^{-53},f + 2{,}44\times 10^{-56},f^2 + 5{,}45\times 10^{-66},f^5.]

---

## 3. Illesztett szűrős és QR-stabilizált 4×4 Fisher-projekció

A zajsúlyozott belső szorzat ((a mid b) = 4operatorname{Re}int_{f_{min}}^{f_{mathrm{ISCO}}} \frac{a^*(f)b(f)}{S_h(f)},mathrm{d}f), amelyet logaritmikus Gauss–Legendre kvadratúrával ((u = ln f), (N = 2000) alapháló, (N = 4000) rácsduplázási kontroll) értékelünk ki. A 2PN GR fázis (\boldsymbol{\theta} = (t_c, phi_c, lnmathcal{M}_c, 
u)) szerinti deriváltjai alkotják a `4×4` Fisher-alapot, és Householder-féle QR-felbontással ((B = QR) a súlyozott, oszlop-skálázott bázismátrixra) számítjuk az ortogonális maradékot:

- **Ortogonális maradék SNR (megkülönböztethetőségi statisztika (sqrt{Deltachi^2})):** (\rho_perp = |mathbf{y} - Q(Q^Tmathbf{y})|_2).
- **Lineáris és egzakt komplex átfedési illesztési eltérés:** (1 - mathrm{FF}_{mathrm{lin}} = \frac{1}{2}(\rho_perp / \rho)^2), összevetve a (1 - mathrm{FF}_{mathrm{egzakt}} = 1 - \rho^{-2}left|int w(f) e^{iDeltapsi_perp(f)},mathrm{d}f\right|) értékkel.
- **Horizontok és lineáris csatolás-skálázás:** (D_{1sigma} = 40,mathrm{Mpc}cdot\rho_perp(40,mathrm{Mpc})), (D_{3sigma} = D_{1sigma}/3), valamint (c_1^{(1sigma)}(40,mathrm{Mpc}) = 5\times 10^{-6} / \rho_perp(40,mathrm{Mpc})) (rögzített (c_2/c_1, c_{14}/c_1) arányú gyenge-csatolási skálázás).

### Automatizált ellenőrzési kapuk (9/9 átment, `all_passed = True`)
| Kapu | Eredmény | Tűrés | Státusz |
| --- | --- | --- | --- |
| `gate_0_psd_positivity_and_finiteness` | minden PSD szigorúan pozitív és véges | — | ÁTMENT |
| `gate_1_gr_null` ((Deltapsi = 0)) | (max\rho_perp = 0{,}0), (max(1-mathrm{FF}) = 2.22e-16) | (le 10^{-15}) | ÁTMENT |
| `gate_2_pure_1pn_basis_null` (({1,f,f^{-5/3},f^{-1}})) | (max \rho_perp/\rho_{mathrm{raw}} = 2.21e-15) | (< 10^{-12}) | ÁTMENT |
| `gate_3_pure_2pn_gr_basis_null` ((partial_\thetapsi_{mathrm{GR}}^{(2mathrm{PN})})) | (max \rho_perp/\rho_{mathrm{raw}} = 2.37e-15) | (< 10^{-12}) | ÁTMENT |
| `gate_4_distance_and_orientation_scaling` ((1/D_L), (2{,}5\times)) | (max \text{rel. hiba} = 2.13e-14) | (< 10^{-13}) | ÁTMENT |
| `gate_5_quadrature_grid_doubling_N2000_vs_N4000` | (\rho): `9.90e-14`, (\rho_perp): `1.03e-12` | (< 10^{-8}) | ÁTMENT |
| `gate_6_raw_vs_post_degeneracy_consistency` | (max \text{rel. eltérés} = 1.73e-6) | (< 10^{-5}) | ÁTMENT |
| `gate_7_mismatch_small_phase_vs_exact_complex_overlap` | (max \text{rel. eltérés} = 5.81e-4) | (< 2\times 10^{-2}) | ÁTMENT |
| `gate_8_t07_sign_and_directional_consistency` | előjel egyezik, (max \text{rel. hiba} = 9.48e-7) | (< 10^{-4}) | ÁTMENT |

---

## 4. Eredmények: 4 realisztikus EOS × 3 kettős rendszer × 3 detektor (40 Mpc)

### 4.1. Zárt 2PN szektor (égbolt-átlagolt / szembenéző)
| EOS | Pár [(M_odot)] | Detektor | (\rho) (avg / opt) | (\rho_perp) (avg / opt) | (1-mathrm{FF}_{mathrm{lin}}) | (D_{1sigma}) [Mpc] (avg / opt) | (D_{3sigma}) opt [Mpc] | (c_1^{(1sigma)}) opt (40 Mpc) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| SLy4 | 1,46+1,27 | aLIGO | 34.1 / 85.2 | 6.030e-4 / 1.508e-3 | 1.56e-10 | 0.02 / 0.06 | 0.02 | 3.32e-3 |
| SLy4 | 1,46+1,27 | ET-D | 921.2 / 2303.0 | 2.732e-1 / 6.829e-1 | 4.40e-8 | 10.93 / 27.32 | 9.11 | 7.32e-6 |
| SLy4 | 1,46+1,27 | CE | 1219.8 / 3049.5 | 2.660e-1 / 6.649e-1 | 2.38e-8 | 10.64 / 26.60 | 8.87 | 7.52e-6 |
| SLy4 | 1,40+1,40 | aLIGO | 34.9 / 87.3 | 2.400e-5 / 6.000e-5 | 2.36e-13 | 0.00 / 0.00 | 0.00 | 8.33e-2 |
| SLy4 | 1,40+1,40 | ET-D | 943.1 / 2357.8 | 8.518e-3 / 2.129e-2 | 4.08e-11 | 0.34 / 0.85 | 0.28 | 2.35e-4 |
| SLy4 | 1,40+1,40 | CE | 1248.8 / 3122.1 | 8.741e-3 / 2.185e-2 | 2.45e-11 | 0.35 / 0.87 | 0.29 | 2.29e-4 |
| SLy4 | 1,80+1,20 | aLIGO | 36.2 / 90.6 | 5.152e-3 / 1.288e-2 | 1.01e-8 | 0.21 / 0.52 | 0.17 | 3.88e-4 |
| SLy4 | 1,80+1,20 | ET-D | 978.7 / 2446.8 | 2.297e+0 / 5.742e+0 | 2.75e-6 | 91.87 / 229.68 | 76.56 | 8.71e-7 |
| SLy4 | 1,80+1,20 | CE | 1296.0 / 3239.9 | 2.229e+0 / 5.572e+0 | 1.48e-6 | 89.15 / 222.89 | 74.30 | 8.97e-7 |
| APR4 | 1,46+1,27 | aLIGO | 34.1 / 85.2 | 5.385e-4 / 1.346e-3 | 1.25e-10 | 0.02 / 0.05 | 0.02 | 3.71e-3 |
| APR4 | 1,46+1,27 | ET-D | 921.2 / 2303.0 | 2.448e-1 / 6.120e-1 | 3.53e-8 | 9.79 / 24.48 | 8.16 | 8.17e-6 |
| APR4 | 1,46+1,27 | CE | 1219.8 / 3049.5 | 2.384e-1 / 5.960e-1 | 1.91e-8 | 9.54 / 23.84 | 7.95 | 8.39e-6 |
| APR4 | 1,40+1,40 | aLIGO | 34.9 / 87.3 | 2.402e-5 / 6.004e-5 | 2.37e-13 | 0.00 / 0.00 | 0.00 | 8.33e-2 |
| APR4 | 1,40+1,40 | ET-D | 943.1 / 2357.8 | 8.448e-3 / 2.112e-2 | 4.01e-11 | 0.34 / 0.84 | 0.28 | 2.37e-4 |
| APR4 | 1,40+1,40 | CE | 1248.8 / 3122.1 | 8.666e-3 / 2.166e-2 | 2.41e-11 | 0.35 / 0.87 | 0.29 | 2.31e-4 |
| APR4 | 1,80+1,20 | aLIGO | 36.2 / 90.6 | 4.399e-3 / 1.100e-2 | 7.37e-9 | 0.18 / 0.44 | 0.15 | 4.55e-4 |
| APR4 | 1,80+1,20 | ET-D | 978.7 / 2446.8 | 1.962e+0 / 4.906e+0 | 2.01e-6 | 78.50 / 196.24 | 65.41 | 1.02e-6 |
| APR4 | 1,80+1,20 | CE | 1296.0 / 3239.9 | 1.904e+0 / 4.761e+0 | 1.08e-6 | 76.18 / 190.45 | 63.48 | 1.05e-6 |
| MPA1 | 1,46+1,27 | aLIGO | 34.1 / 85.2 | 4.677e-4 / 1.169e-3 | 9.41e-11 | 0.02 / 0.05 | 0.02 | 4.28e-3 |
| MPA1 | 1,46+1,27 | ET-D | 921.2 / 2303.0 | 2.133e-1 / 5.332e-1 | 2.68e-8 | 8.53 / 21.33 | 7.11 | 9.38e-6 |
| MPA1 | 1,46+1,27 | CE | 1219.8 / 3049.5 | 2.078e-1 / 5.195e-1 | 1.45e-8 | 8.31 / 20.78 | 6.93 | 9.62e-6 |
| MPA1 | 1,40+1,40 | aLIGO | 34.9 / 87.3 | 2.399e-5 / 5.998e-5 | 2.36e-13 | 0.00 / 0.00 | 0.00 | 8.34e-2 |
| MPA1 | 1,40+1,40 | ET-D | 943.1 / 2357.8 | 8.704e-3 / 2.176e-2 | 4.26e-11 | 0.35 / 0.87 | 0.29 | 2.30e-4 |
| MPA1 | 1,40+1,40 | CE | 1248.8 / 3122.1 | 8.940e-3 / 2.235e-2 | 2.56e-11 | 0.36 / 0.89 | 0.30 | 2.24e-4 |
| MPA1 | 1,80+1,20 | aLIGO | 36.2 / 90.6 | 3.692e-3 / 9.229e-3 | 5.19e-9 | 0.15 / 0.37 | 0.12 | 5.42e-4 |
| MPA1 | 1,80+1,20 | ET-D | 978.7 / 2446.8 | 1.648e+0 / 4.120e+0 | 1.42e-6 | 65.93 / 164.82 | 54.94 | 1.21e-6 |
| MPA1 | 1,80+1,20 | CE | 1296.0 / 3239.9 | 1.600e+0 / 3.999e+0 | 7.62e-7 | 63.98 / 159.96 | 53.32 | 1.25e-6 |
| H4 | 1,46+1,27 | aLIGO | 34.1 / 85.2 | 5.495e-4 / 1.374e-3 | 1.30e-10 | 0.02 / 0.05 | 0.02 | 3.64e-3 |
| H4 | 1,46+1,27 | ET-D | 921.2 / 2303.0 | 2.490e-1 / 6.226e-1 | 3.65e-8 | 9.96 / 24.90 | 8.30 | 8.03e-6 |
| H4 | 1,46+1,27 | CE | 1219.8 / 3049.5 | 2.425e-1 / 6.064e-1 | 1.98e-8 | 9.70 / 24.25 | 8.08 | 8.25e-6 |
| H4 | 1,40+1,40 | aLIGO | 34.9 / 87.3 | 2.392e-5 / 5.981e-5 | 2.35e-13 | 0.00 / 0.00 | 0.00 | 8.36e-2 |
| H4 | 1,40+1,40 | ET-D | 943.1 / 2357.8 | 8.895e-3 / 2.224e-2 | 4.45e-11 | 0.36 / 0.89 | 0.30 | 2.25e-4 |
| H4 | 1,40+1,40 | CE | 1248.8 / 3122.1 | 9.147e-3 / 2.287e-2 | 2.68e-11 | 0.37 / 0.91 | 0.30 | 2.19e-4 |
| H4 | 1,80+1,20 | aLIGO | 36.2 / 90.6 | 5.058e-3 / 1.265e-2 | 9.75e-9 | 0.20 / 0.51 | 0.17 | 3.95e-4 |
| H4 | 1,80+1,20 | ET-D | 978.7 / 2446.8 | 2.255e+0 / 5.637e+0 | 2.65e-6 | 90.19 / 225.48 | 75.16 | 8.87e-7 |
| H4 | 1,80+1,20 | CE | 1296.0 / 3239.9 | 2.188e+0 / 5.470e+0 | 1.43e-6 | 87.53 / 218.82 | 72.94 | 9.14e-7 |

**Fő fizikai következtetések (zárt szektor, (c_1 = 5\times 10^{-6})):**
- **aLIGO Design:** a vizsgált gyenge csatolásnál minden konfiguráció mélyen a (1sigma) küszöb alatt marad ((\rho_perp le 1{,}29\times 10^{-2}) szembenézően is; (D_{1sigma,mathrm{opt}} le 0{,}52,mathrm{Mpc})).
- **ET-D és CE a GW170817-szerű páron (`1,46 + 1,27 M_☉`, 40 Mpc):** égbolt-átlagolva (\rho_perp approx 0{,}208\text{–}0{,}273) ((D_{1sigma,mathrm{avg}} approx 8{,}3\text{–}10{,}9,mathrm{Mpc})), szembenézően (\rho_perp approx 0{,}520\text{–}0{,}683) ((D_{1sigma,mathrm{opt}} approx 20{,}8\text{–}27{,}3,mathrm{Mpc})).
- **ET-D és CE az aszimmetrikus páron (`1,80 + 1,20 M_☉`, 40 Mpc):** égbolt-átlagolva is **meghaladja a (1sigma) küszöböt** ((\rho_perp approx 1{,}60\text{–}2{,}30), (D_{1sigma,mathrm{avg}} approx 64{,}0\text{–}91{,}9,mathrm{Mpc})), szembenézően pedig **meghaladja a (3sigma) küszöböt** ((\rho_perp approx 4{,}00\text{–}5{,}74), (D_{1sigma,mathrm{opt}} approx 160\text{–}230,mathrm{Mpc}), (D_{3sigma,mathrm{opt}} approx 53{,}3\text{–}76{,}6,mathrm{Mpc})).
- **ET-D vs CE alacsony frekvencián:** bár a CE nagyobb össz-SNR-t ad ((\rho_{mathrm{avg}} approx 1220\text{–}1296) vs (921\text{–}979)), az ET-D xilofon (5\text{–}10,mathrm{Hz})-es előnye miatt a `-1PN` dipól-vezérelt (\rho_perp)-ben az ET-D kb. `3%`-kal meghaladja a CE-t.
- **Szimmetrikus pár (`1,40 + 1,40 M_☉`):** egzaktul nulla a dipól ((Delta q = Delta s = 0)), ezért (\rho_perp sim 8{,}4\text{–}9{,}1\times 10^{-3}) (avg) / (2{,}1\text{–}2{,}3\times 10^{-2}) (opt) 3G detektorokban ((D_{1sigma,mathrm{opt}} approx 0{,}84\text{–}0{,}91,mathrm{Mpc})).

### 4.2. Zárt szektor vs Zárt szektor + `T07` (ahol a `T07` BVP-számítás rendelkezésre áll)
| EOS | Pár [(M_odot)] | Detektor | (Delta R_4^{(T07)}) | (\rho_perp^{mathrm{zárt}}) (avg) | (\rho_perp^{mathrm{zárt+T07}}) (avg) | Relatív eltolás (\rho_perp)-en | (D_{1sigma}^{mathrm{zárt+T07}}) opt [Mpc] |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SLy4 | 1,46+1,27 | aLIGO | -1.3873e-5 | 6.0302e-4 | 6.0404e-4 | +0.170% | 0.06 |
| SLy4 | 1,46+1,27 | ET-D | -1.3873e-5 | 2.7316e-1 | 2.7320e-1 | +0.016% | 27.32 |
| SLy4 | 1,46+1,27 | CE | -1.3873e-5 | 2.6595e-1 | 2.6601e-1 | +0.020% | 26.60 |
| SLy4 | 1,40+1,40 | aLIGO | -1.3849e-5 | 2.4002e-5 | 2.3519e-5 | -2.010% | 0.00 |
| SLy4 | 1,40+1,40 | ET-D | -1.3849e-5 | 8.5175e-3 | 8.5622e-3 | +0.525% | 0.86 |
| SLy4 | 1,40+1,40 | CE | -1.3849e-5 | 8.7406e-3 | 8.7959e-3 | +0.633% | 0.88 |
| APR4 | 1,46+1,27 | aLIGO | -1.3892e-5 | 5.3851e-4 | 5.3954e-4 | +0.190% | 0.05 |
| APR4 | 1,46+1,27 | ET-D | -1.3892e-5 | 2.4482e-1 | 2.4486e-1 | +0.017% | 24.49 |
| APR4 | 1,46+1,27 | CE | -1.3892e-5 | 2.3841e-1 | 2.3847e-1 | +0.023% | 23.85 |
| APR4 | 1,40+1,40 | aLIGO | -1.3860e-5 | 2.4016e-5 | 2.3518e-5 | -2.073% | 0.00 |
| APR4 | 1,40+1,40 | ET-D | -1.3860e-5 | 8.4476e-3 | 8.4923e-3 | +0.529% | 0.85 |
| APR4 | 1,40+1,40 | CE | -1.3860e-5 | 8.6658e-3 | 8.7211e-3 | +0.638% | 0.87 |
| MPA1 | 1,46+1,27 | aLIGO | -1.3856e-5 | 4.6769e-4 | 4.6870e-4 | +0.217% | 0.05 |
| MPA1 | 1,46+1,27 | ET-D | -1.3856e-5 | 2.1329e-1 | 2.1333e-1 | +0.020% | 21.33 |
| MPA1 | 1,46+1,27 | CE | -1.3856e-5 | 2.0780e-1 | 2.0786e-1 | +0.026% | 20.79 |
| MPA1 | 1,40+1,40 | aLIGO | -1.3808e-5 | 2.3991e-5 | 2.3550e-5 | -1.837% | 0.00 |
| MPA1 | 1,40+1,40 | ET-D | -1.3808e-5 | 8.7040e-3 | 8.7487e-3 | +0.513% | 0.87 |
| MPA1 | 1,40+1,40 | CE | -1.3808e-5 | 8.9404e-3 | 8.9956e-3 | +0.618% | 0.90 |
| H4 | 1,46+1,27 | aLIGO | -1.3753e-5 | 5.4945e-4 | 5.5046e-4 | +0.184% | 0.06 |
| H4 | 1,46+1,27 | ET-D | -1.3753e-5 | 2.4903e-1 | 2.4907e-1 | +0.017% | 24.91 |
| H4 | 1,46+1,27 | CE | -1.3753e-5 | 2.4255e-1 | 2.4260e-1 | +0.022% | 24.26 |
| H4 | 1,40+1,40 | aLIGO | -1.3717e-5 | 2.3924e-5 | 2.3536e-5 | -1.622% | 0.00 |
| H4 | 1,40+1,40 | ET-D | -1.3717e-5 | 8.8954e-3 | 8.9398e-3 | +0.500% | 0.89 |
| H4 | 1,40+1,40 | CE | -1.3717e-5 | 9.1468e-3 | 9.2019e-3 | +0.602% | 0.92 |

*(Az `1,80 + 1,20 M_☉` párra a bemeneti `T07` adathalmaz nem tartalmazott harmadrendű BVP-számítást, ezért a kódban és a JSON-ban `t07_available = false` megjelöléssel szerepel.)*

---

## 5. Nyitott 2PN blokkok szisztematikus érzékenységi auditja

Az alábbi táblázat az `SLy4` EOS példáján (a másik három EOS ugyanezen nagyságrendben mozog; az összes paraméter a JSON-ban szerepel) mutatja a nyitott 2PN együtthatók `4×4` Fisher-projekción átvezetett hatását (|Delta\theta_{mathrm{open}}| = c_1 = 5\times 10^{-6}) (természetes (O(c_i)) skála) mellett:

| EOS | Pár [(M_odot)] | Detektor | (\rho_perp(Delta R_4=1)) (avg, 40 Mpc) | (Delta_{c2,mathrm{ae}}) @ (5\times 10^{-6}) | (Delta_{f2,T,mathrm{ae}}) @ (5\times 10^{-6}) | (Delta_{f4,mathrm{rad}}) @ (5\times 10^{-6}) | (sigma_{3,2}) @ (5\times 10^{-6}) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SLy4 | 1,46+1,27 | aLIGO | 8.256e-2 | 4.11% | 2.39% | 0.68% | 0.0037% |
| SLy4 | 1,46+1,27 | ET-D | 3.814e+0 | 0.42% | 0.24% | 0.07% | 0.0004% |
| SLy4 | 1,46+1,27 | CE | 4.715e+0 | 0.53% | 0.31% | 0.09% | 0.0005% |
| SLy4 | 1,40+1,40 | aLIGO | 8.329e-2 | 104.10% | 60.53% | 17.35% | 0.0678% |
| SLy4 | 1,40+1,40 | ET-D | 3.909e+0 | 13.77% | 8.00% | 2.29% | 0.0090% |
| SLy4 | 1,40+1,40 | CE | 4.819e+0 | 16.54% | 9.62% | 2.76% | 0.0108% |
| SLy4 | 1,80+1,20 | aLIGO | 8.509e-2 | 0.50% | 0.29% | 0.08% | 0.0008% |
| SLy4 | 1,80+1,20 | ET-D | 4.007e+0 | 0.05% | 0.03% | 0.01% | 0.0001% |
| SLy4 | 1,80+1,20 | CE | 4.933e+0 | 0.07% | 0.04% | 0.01% | 0.0001% |

- **Aszimmetrikus párok 3G sávban (`1,80+1,20` és `1,46+1,27`):** mivel (\rho_perp)-t a `-1PN` dipólsugárzás uralja, egy (O(c_i) = 5\times 10^{-6}) nagyságú nyitott 2PN tag csak `0,1%–0,7%`-kal mozdítja el (\rho_perp)-t — tehát a 3G aszimmetrikus detektálhatósági horizont robusztus az (O(c_i)) 2PN nyitott tagokkal szemben (de (O(1)) nyitott együtthatók vagy nagy `D09`–`D10` dipól-korrekciók esetén elmozdulhat).
- **Szimmetrikus pár (`1,40+1,40`):** a dipól hiányában egy (O(c_i)) nyitott 2PN tag `13%–17%`-os (ET-D/CE) illetve `~104%`-os (aLIGO) eltolást okozhat; a szimmetrikus 2PN fázis-előrejelzés tehát továbbra is erősen feltételes a `T08` és `R08`–`R10` blokkok lezárásáig.

---

## 6. Izolált mutációs ellenőrzés (`run_fisher_mutations.py`)

A `8/8` izolált `/tmp` mutáció (`M01`–`M08`) mindegyike hiba-kilépéssel ((\text{exit} = 1)) és frissen kiírt `all_passed = False` JSON-jelentéssel elbukott (`TAL_FISHER_MUTATION_LOG_2026-12-26.txt`):
- `M01`: GR-null fázis-korrupció (`gate_1_gr_null`),
- `M02`: tiszta `{1, f, f^{-5/3}, f^{-1}}` bázis-szivárgás (`gate_2_pure_1pn_basis_null`),
- `M03`: tiszta 2PN GR ((t_c,phi_c,lnmathcal{M}_c,
u)) szivárgás (`gate_3_pure_2pn_gr_basis_null`),
- `M04`: negatív zaj-PSD korrupció (`gate_0_psd_positivity_and_finiteness`),
- `M05`: (1/D_L) távolság-skálázás elrontása (`gate_4_distance_and_orientation_scaling`),
- `M06`: `T07` előjel-megfordítás (`gate_8_t07_sign_and_directional_consistency`),
- `M07`: kvadratúra-háló lerontása (N=2000 \to 12) (`gate_5_quadrature_grid_doubling_N2000_vs_N4000`),
- `M08`: régi `all_passed=True` JSON felülírásának ellenőrzése (`stale_gone=True`).

---

## 7. Ábra és fájlok

- `tal_fisher_detectability_bands.png`: kétpaneles, vizuálisan ellenőrzött ábra (A panel: (\rho_perp) 40 Mpc-nél (1sigma) és (3sigma) küszöbökkel; B panel: (D_{1sigma}) és (D_{3sigma}) horizontok, valamint `Closed` vs `Closed+T07` és nyitott-blokk összefoglaló).
- `SHA256SUMS`: minden fájl (beleértve `inputs/*.json`) kriptográfiai ellenőrző összege.
