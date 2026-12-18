# Independent Verification of Pure-Aether O(Omega^4) and Coupled Scalar-Aether O(Omega^2) Neutron-Star Observables — v2 Audit Package (2026-12-18)

**Author / Szerző:** David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
**Date / Dátum:** 2026-12-18 (v2 audit revision)

---

## English Summary

This archive (`v2`) provides an independent second-code derivation and numerical verification of two neutron-star preferred-frame observables derived from the Einstein-aether + Time Attraction Law (TAL) micro-action, incorporating all audit fixes from `v1`:

1. **Pure-aether $O(\Omega^4)$ spin-orientation coefficients ($B_4$, $k_{4,B} = B_4/B_2$, $k_4 = k_{4,B} - J_3/I$):**
   - Independently derived from the action in SymPy (`code/derive_b4_v2.py`) on an independently solved 4th-order Hartle–Thorne GR background (`code/ht4_solve.py`, verified by the $O(\Omega^3)$ first law to $9 \times 10^{-8}$ on POLY2) using a kink-aligned segmented radial grid (`B4_GRID=seg`) and a fixed-grid 4th-order Hermite–Simpson sparse linear solver (`B4_BVP=fd`) at fixed central enthalpy $H_c$.
   - **All 10 `scan v2` benchmark cases at BOTH $r_{\text{resp}} = 200\,R$ and converged $r_{\text{resp}} = 800\,R$** (`tables/o4_scan_v2_comparison.csv`, raw logs in `logs/r800/`), compared against the **unrounded** `o4_route3` targets (`o4_aeonly_xcheck3.jsonl`, highest `refine` available):
     - At $r_{\text{resp}} = 200\,R$ ($r_{\text{out},10} = 3200\,R$): relative differences span **$-0.086\%$ to $+0.046\%$**.
     - At converged $r_{\text{resp}} = 800\,R$ ($r_{\text{out},10} = 12\,800\,R$, $N_R = 3000$): relative differences span **$-0.101\%$ to $+0.216\%$**. On the three small-$c_{14}$ `b1` cases (`APR4_1.4_b1`, `H4_1.4_b1`, `SLy_1.4_b1`), increasing $r_{\text{resp}}$ from $200\,R$ to $800\,R$ shifts $k_{4,B}$ upward by $+0.161\%$ to $+0.170\%$, exposing the finite-$r_{\text{resp}}$ truncation present at $200\,R$; on the seven larger-$c_{14}$ cases, the shift is $-0.015\%$ to $-0.037\%$.
   - **Outer-boundary convergence** on SLy $1.4\,M_\odot$ `b1` ($R = 11\,706.1\,\text{m}$, $r_{\text{out},10} = 12\,800\,R$, $N_R = 3000$): $r_{\text{resp}}$ shifts are $+1.62\%$ ($100 R \to 200 R$), $+0.162\%$ ($200 R \to 400 R$), and $-0.00067\%$ ($400 R \to 800 R$, $k_{4,B} = 820.534 \to 820.529\,\text{km}^2 = 8.20529 \times 10^8\,\text{m}^2$, $k_4 = 123.947 \to 123.941\,\text{km}^2 = 1.23941 \times 10^8\,\text{m}^2$).
   - **Null test** (`SLy_1.4_c14_0`, $c_{14} = 0$): $B_2 = -1.402 \times 10^{-13}\,\text{km}^3$, $B_4 = +9.603 \times 10^{-9}\,\text{km}^5$ (7 orders of magnitude cancellation).
   - **Fixed-mass convention check:** the `SLy b2` mass curve ($M = 1.386, 1.400, 1.414\,M_\odot$) rules out a fixed-$M$ vs fixed-$H_c$ convention mismatch for the earlier $k_{4,B} = 678\,\text{km}^2$ discrepancy on `SLy_1.4_b1`.

2. **Coupled (aether + TAL scalar, non-perturbative in $x/c_i$) $O(\Omega^2)$ observable ($\hat{\alpha}_2$) on SLy $1.4\,M_\odot$ `b1` ($x = 3.73965680325 \times 10^{-6}$):**
   - Solved via a fixed-grid kink-aligned 4th-order Hermite–Simpson linear sparse solver (`code/coupled_o2_verify.py`).
   - At $r_{\text{out},10} = 3200\,R$, $r_{\text{out},01} = 1000\,R$, $N_R = 1500$: $B_{2,\text{sc}} = -7.94225 \times 10^{-8}\,\text{km}^3$, $B_{2,\text{ae}} = +2.42317 \times 10^{-5}\,\text{km}^3$, $\hat{\alpha}_2 = 9.53857 \times 10^{-7}$ ($+0.036\%$ vs `r3` $9.5351 \times 10^{-7}$).
   - At $r_{\text{out},10} = 12\,800\,R$, $r_{\text{out},01} = 3200\,R$: $\hat{\alpha}_2 = 9.53740 \times 10^{-7}$ ($+0.024\%$ vs `r3`; $1/r_{\text{out},10}$ Richardson extrapolation $9.5370 \times 10^{-7}$, $+0.020\%$). Grid refinement $N_R = 1500 \to 3000$ shifts $\hat{\alpha}_2$ by $-1.3 \times 10^{-6}$ relative.
   - **Second $2n+1$ form ($\chi_{02}$) cross-check:** agrees with the $\chi_{20}$ form to $-1.09 \times 10^{-6}$ on $S_{22}(0)$, $-1.08 \times 10^{-6}$ on $S_{22}(90^\circ)$, and $-2.8 \times 10^{-7}$ on $\hat{\alpha}_2$.
   - **Live SymPy symbolic $(1,1)$ response check (`code/check_response_11_symbolic.py`):** invoked live with real `assert`s inside `code/coupled_o2_verify.py` and `code/verify_package.py` (zero hardcoded booleans). Linear derivatives with respect to $(1,1)$ aether response fields ($D$ for $\psi = 0$; $P_p, Q_q, K_k$ for $\psi = 90^\circ$) integrate identically to $0$ in both `derivation/b2v2_psi{0,90}.pkl` and scalar $j = \sqrt{-g}[(\varepsilon+P)\gamma^2 - P]$.
   - **Yukawa screening check ($\lambda = 1.01 \times 10^{14}\,\text{m}$):** relative shift in $\hat{\alpha}_2$ is $-2.76 \times 10^{-11}$.

### Scope, Units, Circularity, and Open Limitations (EN)
- **Units:** Code runs internally in geometric units $G = c = 1$ with lengths in $\text{km}$; exact SI conversions ($1\,\text{km} = 10^3\,\text{m}$, $1\,\text{km}^2 = 10^6\,\text{m}^2$, $1\,\text{km}^3 = 10^9\,\text{m}^3$) are provided in the reports and CSV tables.
- **Circularity ($w = 0$ meridional aether, assumptions E3 / F6 / F6'):** Symbolic differentiation (`code/check_circ.py derivation/circ.pkl`, `logs/circ.log`) verifies that the linear meridional source vanishes identically at both $(0,2)$ and $(0,4)$. At $O(\Omega^2)$, finite-element spectral checks (`code/circ_solve.py`, `code/circ_fe.py`, `logs/circ_fe.log`) show a strictly positive-definite quadratic operator on SLy $1.4\,M_\odot$ `b1` and `yagi3`, establishing $p_0 = p_2 = q_2 = 0$ uniquely ($B_2$ shift $= 0$). Other EOS/stars, radial-gauge changes, and the $(0,4)$ quadratic spectrum remain untested.
- **Open limitations (explicitly stated):**
  1. Coupled (TAL-on, non-perturbative in $x/c_i$) $O(\Omega^4)$ coefficients ($B_4$, $k_4$) are **not** yet implemented in this independent code; $O(\Omega^4)$ verification here covers the pure-aether sector only.
  2. Circularity FE non-degeneracy is tested on SLy $1.4\,M_\odot$ `b1` and `yagi3` at $O(\Omega^2)$; other EOS/stars and $O(\Omega^4)$ quadratic non-degeneracy remain open.
  3. All $k_4$ values are evaluated at fixed central enthalpy $H_c$ (matching `o4_route3` and `scan v2`); fixed-mass $M$ shifts are reported separately.
  4. The `seg` kink-aligned grid and `fd` Hermite–Simpson solver were adopted post hoc after diagnosing spline ringing at piecewise-polytropic EOS kinks and adaptive-mesh runaway in `solve_bvp`.

### Reproduction & Archive Verification
All local Python modules (`code/`, including `series.py`, `shoot_ae01.py`, `circ_solve.py`, `check_circ.py`, `check_response_11_symbolic.py`, `verify_package.py`) and equation pickles (`derivation/`) are self-contained inside this archive. Dependencies are listed in `requirements.txt` and `ENVIRONMENT.txt`.

```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
python3 code/check_response_11_symbolic.py
python3 code/check_circ.py derivation/circ.pkl
python3 code/first_law.py POLY2 1.4
python3 code/coupled_o2_verify.py
B4_GRID=seg B4_BVP=fd python3 code/b4_solve.py SLy 1.4 b1 0 12800 800 2e-3 3000
```

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

---

## Magyar összefoglaló

Ez a `v2` audit-javított archívum két, az Einstein–éter + Idővonzás Törvénye (TAL) mikro-hatáselvből származó neutroncsillag-megfigyelhető független, második kóddal elvégzett levezetését és numerikus ellenőrzését tartalmazza:

1. **Tisztán éter $O(\Omega^4)$ spin-irányfüggési együtthatók ($B_4$, $k_{4,B} = B_4/B_2$, $k_4 = k_{4,B} - J_3/I$):**
   - SymPy-ban függetlenül levezetve (`code/derive_b4_v2.py`), független negyedrendű Hartle–Thorne GR-háttéren (`code/ht4_solve.py`, POLY2-n az $O(\Omega^3)$ első főtétel $9 \times 10^{-8}$-ra ellenőrizve), töréspont-illesztett szegmentált radiális rácson (`B4_GRID=seg`) és fix rácsú negyedrendű Hermite–Simpson ritkamátrixos lineáris megoldóval (`B4_BVP=fd`), rögzített központi entalpia ($H_c$) mellett.
   - **Mind a 10 `scan v2` csomageset $r_{\text{resp}} = 200\,R$ ÉS konvergált $r_{\text{resp}} = 800\,R$ mellett** (`tables/o4_scan_v2_comparison.csv`, nyers naplók: `logs/r800/`), a **kerekítetlen** `o4_route3` célértékekkel összevetve (`o4_aeonly_xcheck3.jsonl`, a legmagasabb elérhető `refine` szinten):
     - $r_{\text{resp}} = 200\,R$ ($r_{\text{out},10} = 3200\,R$): a relatív eltérések **$-0{,}086\%$ és $+0{,}046\%$** közé esnek.
     - Konvergált $r_{\text{resp}} = 800\,R$ ($r_{\text{out},10} = 12\,800\,R$, $N_R = 3000$): a relatív eltérések **$-0{,}101\%$ és $+0{,}216\%$** közé esnek. A három kis $c_{14}$-es `b1` eseten (`APR4_1.4_b1`, `H4_1.4_b1`, `SLy_1.4_b1`) az $r_{\text{resp}} = 200\,R \to 800\,R$ növelés $+0{,}161\% \dots +0{,}170\%$-kal emeli $k_{4,B}$-t, feltárva a $200\,R$-es véges határfelületi csonkolást; a hét nagyobb $c_{14}$-es eseten az eltolódás $-0{,}015\% \dots -0{,}037\%$.
   - **Külső határfelületi konvergencia** SLy $1{,}4\,M_\odot$ `b1` eseten ($R = 11\,706{,}1\,\text{m}$, $r_{\text{out},10} = 12\,800\,R$, $N_R = 3000$): $r_{\text{resp}}$ eltolódás $+1{,}62\%$ ($100 R \to 200 R$), $+0{,}162\%$ ($200 R \to 400 R$) és $-0{,}00067\%$ ($400 R \to 800 R$, $k_{4,B} = 820{,}534 \to 820{,}529\,\text{km}^2 = 8{,}20529 \times 10^8\,\text{m}^2$, $k_4 = 123{,}947 \to 123{,}941\,\text{km}^2 = 1{,}23941 \times 10^8\,\text{m}^2$).
   - **Nullpróba** (`SLy_1.4_c14_0`, $c_{14} = 0$): $B_2 = -1{,}402 \times 10^{-13}\,\text{km}^3$, $B_4 = +9{,}603 \times 10^{-9}\,\text{km}^5$, 7 nagyságrendnyi kioltódással.
   - **Rögzített tömegű konvenció ellenőrzése:** az `SLy b2` tömeggörbe ($M = 1{,}386; 1{,}400; 1{,}414\,M_\odot$) kizárja, hogy a korábbi `SLy_1.4_b1` $k_{4,B} = 678\,\text{km}^2$ eltérés rögzített $M$ vs rögzített $H_c$ konvenciókülönbségből eredt volna.

2. **Csatolt (éter + TAL skalár, $x/c_i$-ben nem-perturbatív) $O(\Omega^2)$ megfigyelhető ($\hat{\alpha}_2$) SLy $1{,}4\,M_\odot$ `b1` eseten ($x = 3{,}73965680325 \times 10^{-6}$):**
   - Fix rácsú, töréspont-illesztett negyedrendű Hermite–Simpson lineáris megoldóval (`code/coupled_o2_verify.py`).
   - $r_{\text{out},10} = 3200\,R$, $r_{\text{out},01} = 1000\,R$, $N_R = 1500$: $\hat{\alpha}_2 = 9{,}53857 \times 10^{-7}$ ($+0{,}036\%$ vs `r3` $9{,}5351 \times 10^{-7}$).
   - $r_{\text{out},10} = 12\,800\,R$, $r_{\text{out},01} = 3200\,R$: $\hat{\alpha}_2 = 9{,}53740 \times 10^{-7}$ ($+0{,}024\%$ vs `r3`; $1/r_{\text{out},10}$ Richardson-extrapoláció $9{,}5370 \times 10^{-7}$, $+0{,}020\%$). A rácsfinomítás ($N_R = 1500 \to 3000$) eltolódása $-1{,}3 \times 10^{-6}$.
   - **Második $2n+1$ alak ($\chi_{02}$) keresztellenőrzés:** $S_{22}(0)$-n $-1{,}09 \times 10^{-6}$, $S_{22}(90^\circ)$-on $-1{,}08 \times 10^{-6}$, $\hat{\alpha}_2$-n $-2{,}8 \times 10^{-7}$ relatív eltérés.
   - **Élő SymPy szimbolikus $(1,1)$ válaszmező-ellenőrzés (`code/check_response_11_symbolic.py`):** a `code/coupled_o2_verify.py` és a `code/verify_package.py` valódi `assert` állításokkal, élőben futtatja (nincs bedrótozott logikai érték). A $D$ ($\psi = 0$) és $P_p, Q_q, K_k$ ($\psi = 90^\circ$) mezők szerinti lineáris deriváltak integrálja azonosan $0$ mind `derivation/b2v2_psi{0,90}.pkl`-ben, mind a skalár $j = \sqrt{-g}[(\varepsilon+P)\gamma^2 - P]$ tagban.
   - **Yukawa-árnyékolás ($\lambda = 1{,}01 \times 10^{14}\,\text{m}$):** $\hat{\alpha}_2$ relatív eltolódása $-2{,}76 \times 10^{-11}$.

### Hatály, mértékegységek, körkörösség és nyitott korlátok (HU)
- **Mértékegységek:** a kód belsőleg $G = c = 1$ geometriai egységekben (km) fut; a jelentésekben és CSV táblázatokban a pontos SI-átváltás ($1\,\text{km} = 10^3\,\text{m}$, $1\,\text{km}^2 = 10^6\,\text{m}^2$) minden fizikai mennyiségnél szerepel.
- **Körkörösség ($w = 0$ meridionális éter, E3 / F6 / F6'):** szimbolikus differenciálás (`code/check_circ.py derivation/circ.pkl`, `logs/circ.log`) igazolja, hogy a lineáris meridionális forrás mind $(0,2)$, mind $(0,4)$ rendben azonosan nulla. $O(\Omega^2)$ rendben végeselemes spektrum-ellenőrzés (`code/circ_solve.py`, `code/circ_fe.py`, `logs/circ_fe.log`) szigorúan pozitív definit kvadratikus operátort mutat SLy $1{,}4\,M_\odot$ `b1` és `yagi3` eseteken, ami egyértelműen $p_0 = p_2 = q_2 = 0$ megoldást ad ($B_2$ eltolódás $= 0$). Más EOS/csillagok, radiális mértékváltás és a $(0,4)$ kvadratikus spektrum nem tesztelt.
- **Nyitott pontok (kifejezetten rögzítve):**
  1. A csatolt (bekapcsolt TAL skalár, $x/c_i$-ben nem-perturbatív) $O(\Omega^4)$ ($B_4$, $k_4$) számítás még nincs implementálva ebben a független kódban; az $O(\Omega^4)$ ellenőrzés itt a tisztán éter szektorra vonatkozik.
  2. A körkörösség végeselemes nem-degeneráltsága $O(\Omega^2)$-ben SLy $1{,}4\,M_\odot$ `b1` és `yagi3` eseteken tesztelt; más EOS/csillagok és az $O(\Omega^4)$ kvadratikus nem-degeneráltság nyitott.
  3. Minden $k_4$ érték rögzített központi entalpia ($H_c$) mellett értendő (az `o4_route3` és `scan v2` konvenciójával összhangban); a rögzített tömegű ($M$) eltolódás külön szerepel.
  4. A `seg` töréspont-illesztett rács és az `fd` Hermite–Simpson megoldó post hoc került bevezetésre az EOS-töréspontoknál fellépő spline-oszcilláció és a `solve_bvp` háló-szétfutás feltárása után.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
