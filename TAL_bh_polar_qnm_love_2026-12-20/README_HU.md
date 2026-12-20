# TAL-Einstein-éter fekete lyukak poláris QNM-jei, izospektralitás-sértése és statikus árapály Love-számai

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
**Dátum:** 2026-12-20
**Licenc:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
**Concept DOI:** 10.5281/zenodo.23680546
**Kapcsolódó korábbi kiadások:** 10.5281/zenodo.25430898 (statikus TAL-EA BH árnyék és lecsatolt QNM), 10.5281/zenodo.25443307 (lassan forgó O(chi) TAL-EA BH-k és csatolt 2x2 axiális QNM).

## Fő eredmények összefoglalása

1. **Szimbolikus első-elvekből való levezetés (code/derive_bh_polar_love.py, 12/12 SymPy kapu):**
   - Egzakt, horizonton átmenő Eddington-Finkelstein páros paritású (poláris) metrika-éter perturbációs rendszer a luminális alpha_2 = 0 szeleten (c13 = 0, c2 = c14/(1-2*c14), s0^2 = cT^2 = 1, s1^2 = c1/c14 >= 1).
   - A c13 = 0 szeleten fennálló egzakt szög-kényszer (H1 = -(e/(2f)) H2) 1/e szingularitás nélkül eliminálja H1-et.
   - Az eikonális főszimbólum (s_t^2 - 1)^2 (s_t^2 - s1^2) alakra bomlik: mindhárom terjedő poláris módus (s2 = 1 spin-2 GW, s0 = 1 spin-0 éter, és s1 = sqrt(c1/c14) poláris spin-1 éter a delta u_theta komponensen keresztül) jelen van, parazita módus nélkül.
   - Egzakt GR Zerilli mesteregyenlet, Chandrasekhar szuperpotenciál-azonosság és zérus GR statikus Love-számok (k2^{GR} = k3^{GR} = 0) szimbolikusan igazolva.

2. **Statikus (omega -> 0) fekete-lyuk árapály Love-számok (code/solve_bh_tidal_love.py):**
   - Szigorú GR kapuk zöldek: |k2^{axial, GR}| = 9,82e-10, |k2^{polar, GR}| = 1,19e-10 (h0(r_MH) = 1,09e-28), |k3^{polar, GR}| = 7,68e-9.
   - Nem-zérus TAL-EA poláris árapály-deformálhatóság: k2^{polar}(c14, s1^2) ~ -0,135 c14 (s1^2 = 1,0-nál: -0,0270 c14 = 0,20-nál, -0,0496 c14 = 0,45-nél; s1^2 = 4,0-nál akár -0,234), amelyet nem-zérus horizont-deformáció (h0(r_in) > 0) kísér.
   - Axiális árapály-válasz: |k2^{axial}| ~ 1e-4 - 3,5e-3 (~100x kisebb, mint |k2^{polar}|), DOP853 vs Radau kettős megoldóval igazolva.

3. **Csatolt poláris QNM-ek és izospektralitás-sértés (code/solve_bh_polar_qnm.py):**
   - Szigorú GR Leaver- és Chandrasekhar-izospektralitási kapuk zöldek: |w_polar^{GR} - w_Leaver| = 2,90e-11 (ell=2) és 3,20e-11 (ell=3); |w_polar^{GR} - w_axial^{GR}| / |w^{GR}| < 7,9e-11.
   - Erős izospektralitás-sértés: s1^2 = 1,0-nál (ell=2) a poláris wR felfelé tolódik (+1,38% .. +6,57% c14 = 0,05..0,30-ra), míg az axiális lefelé, így delta_wR^{iso} = +1,87% .. +9,18% (és +7,39% c14 = 0,45, ell=3-nál). s1^2 >= 1,5-nél a poláris eltolódás előjelet vált (delta_wR^{iso} = -0,33% .. -3,08% ell=2-nél; -0,43% .. -6,54% ell=3-nál).
   - Őszinte hatókör-megjegyzés: erős csatolásnál (c14 = 0,45, s1^2 = 1,0, ell=2) a poláris módus erős keveredése a spin-0/spin-1 éter-kontinuummal ~3,6%-os foliációs érzékenységet mutat az 1. és 2. módszer között; c14 <= 0,30-ra és s1^2 = 2,0-ra az egyezés 0,08% .. 1,9%.

## Reprodukálás

    sha256sum -c SHA256SUMS.txt
    python3 code/run_all.py          # Ábrák újragenerálása + összes ellenőrző kapu futtatása
    python3 code/run_all.py --full   # SymPy levezetés + A és B megoldók + ábrák + ellenőrzés újrafuttatása
