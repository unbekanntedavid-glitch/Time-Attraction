# TAL–Einstein–éter lassan forgó fekete lyukak és csatolt 2×2 metrika–éter axiális QNM-ek

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## Áttekintés

Ez az önállóan futtatható, reprodukálható csomag a vákuum TAL–Einstein–éter fekete-lyuk tanulmány (DOI: 10.5281/zenodo.25430898, Concept DOI: 10.5281/zenodo.23680546) eredményeit terjeszti ki a luminális alpha_2 = 0 szeleten (c_13 = 0, c_2 = c_14/(1 - 2*c_14), s_0^2 = c_T^2 = 1, s_1^2 = c_1/c_14 >= 1) két kulcsfontosságú irányban:

1. **Lassan forgó O(chi) fekete lyukak** (c_14 in [0, 0,45], s_1^2 in {1,0; 1,5; 2,0; 4,0}): egzakt frame-dragging Omega(r), éter-csavarodás Lambda(r), spin-1 horizont r_s1, prograd/retrograd O(chi) ISCO-érzékenység dr_ISCO/dchi, Novikov–Thorne sugárzási hatásfok-érzékenység d(eta_NT)/dchi és egyenlítői EHT árnyék-eltolódás dD_sh/dchi, két független peremérték-megoldóval ellenőrizve (DOP853 szuperpozíció vs Lobatto IIIA kollokáció, max. eltérés < 6,7e-8; Kerr GR-kapu < 6,0e-10).
2. **Egzakt csatolt 2×2 metrika–éter axiális (páratlan paritású) QNM-ek** (ell = 2, 3): közvetlenül a kvadratikus 4D hatásból levezetve a (H_0, H_1) nem-dinamikus metrikakomponensek Cunningham–Price–Moncrief (CPM) kiküszöbölésével (12/12 SymPy kapu), és két független numerikus módszerrel megoldva:
   - **1. módszer (frekvenciatartomány):** egzakt kompaktifikált hiperboloidális Chebyshev-spektrális megoldó s_1^2 = 1,0-nél (Leaver GR-hiba < 5e-10), valamint frekvenciatartományi PML Chebyshev-spektrális megoldó horizont-áthaladó éter-időben (T) minden s_1^2 in {1,0; 1,5; 2,0; 4,0} esetén.
   - **2. módszer (időtartomány):** 1+1D RK4 PDE-időfejlődés + Matrix-Pencil ringdown-kiolvasás (energiamegmaradó, eltolt fluxusú teknős-koordinátás megoldó s_1^2 = 1,0-nél; 4.-rendű FD + 6.-rendű Kreiss–Oliger Hamilton-megoldó éter-időben s_1^2 > 1,0 esetén).

## Fő fizikai eredmény

c_14 = 0,45, ell = 2 esetén:
- A **lecsatolt éter közelítésben** (10.5281/zenodo.25430898) delta(omega_R)/omega_R ~ +0,15%, míg delta(tau_220)/tau_220 ~ +4,00%.
- Az **egzakt 2×2 metrika–éter csatolással** az erős kinetikus keveredés (~18% a fotonszféránál) **módus-szinttaszítást** (level repulsion) okoz a gravitációs és a spin-1 éter-vezérelt módus között:
  - s_1^2 = 1,0: delta(omega_R) = -3,686%, delta(tau_220) = +4,337% (az éter-vezérelt módus omega*M = 0,4778 - 0,0925i-re tolódik felfelé).
  - s_1^2 = 1,5: delta(omega_R) = -1,585%, delta(tau_220) = +3,417%.
  - s_1^2 = 2,0: delta(omega_R) = -0,953%, delta(tau_220) = +3,479%.
  - s_1^2 = 4,0: delta(omega_R) = -0,288%, delta(tau_220) = +3,671%.
- Így a +3,4%–+4,3%-os csillapodási idő növekedés robusztus marad s_1^2-től függetlenül, míg delta(omega_R) közvetlen ringdown-mérőeszköze az s_1^2 = c_1/c_14 paraméternek.

## Reprodukálhatóság és tiszta kicsomagolásból való ellenőrzés

Bármely tiszta kicsomagolási könyvtárból:
```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
```
Az összes lépés újbóli lefuttatásához:
```bash
python3 code/derive_bh_rotating_coupled_axial.py
python3 code/solve_slow_rotation_bh.py
python3 code/solve_coupled_axial_qnm.py
python3 code/make_figures.py
```
