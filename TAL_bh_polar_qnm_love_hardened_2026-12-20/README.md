# Hardened Polar Black-Hole QNMs, Static Tidal Love Numbers, Horizon Geometry, and LVK Ringdown Bounds in the Time Attraction Law (Einstein–Aether Sector)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.  
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

**Concept DOI:** `10.5281/zenodo.23680546`  
**Related DOIs:** `10.5281/zenodo.25430898`, `10.5281/zenodo.25443307`, `10.5281/zenodo.25451258`

---

## English Overview

This standalone, reproducible bilingual research package executes a strict **5-step numerical hardening and recomputation pipeline** for static polar/axial tidal Love numbers, polar/axial quasinormal modes (QNMs), horizon-geometry observables, isospectrality breaking, and gravitational-wave detector bounds in the Einstein–Aether sector of the Time Attraction Law (TAL–EA, $c_{13} = 0$, $c_2 = c_{14}/(1 - c_{14})$, $s_0^2 = 1$).

1. **Step 1 — Unified Fail-Hard GR Gates (`code/gr_reference_gates.py`):** 41 mandatory Schwarzschild ($c_{14}=0$) reference checks across $\ell \in \{2,3\}$, axial & polar sectors, Love numbers, horizon geometry, QNMs, and Chandrasekhar isospectrality across every $s_1^2 \in \{1.0, 1.5, 2.0, 4.0\}$ label. Any failed gate raises an exception and aborts downstream computation.
2. **Step 2 — Moderate-Coupling Static Love Closure (`code/step1_2_4_love_horizon_closure.py`):** Closes $(c_{14}=0.10, s_1^2=1.0, \ell=2)$ using the full column-scaled asymptotic Frobenius basis, 5 Chebyshev resolutions ($N \in \{36, 48, 60, 72, 84\}$), 6 asymptotic radial windows, 4 basis orders, and an explicit $u^{2\ell+1}\ln u$ diagnostic: $k_2^{\rm polar} = -0.01366 \pm 0.00201$ ($6.8\sigma$ resolved), $k_2^{\rm axial} = +0.00104 \pm 0.00123$ ($<1\sigma$).
3. **Step 3 — Moderate-Coupling QNM Closure (`code/step1_3_qnm_closure.py`):** Closes $(c_{14}=0.10, s_1^2=1.0, \ell=2, n=0)$ with separate $N$-variation, separate hyperboloidal foliation $c_H$-variation, smooth eigenfunction verification, independent interleaved midpoint EOM residuals ($L_2 = 2.66\times 10^{-5}$ axial, $3.18\times 10^{-5}$ polar), and explicit characteristic horizon speeds ($c_T^2 = s_0^2 = s_1^2 = 1$).
4. **Step 4 — Horizon-Geometry Separation (`code/step1_2_4_love_horizon_closure.py`):** Explicitly separates coordinate/gauge-dependent field amplitudes ($H_0(r_{\rm MH})$: $0 \to +0.012062$) from diffeomorphism-invariant 2-sphere horizon shape observables ($\Phi_{\rm inv}: +2.000000 \to +1.933088$, $-3.346\%$; $\delta\,{}^{(2)}\mathcal{R}/Y_2: +2.000000 \to +1.939814$, $-3.009\%$; $\delta A_H = 0$).
5. **Step 5 — Hardened Coupling Grid, Isospectrality Table & LVK Confrontation (`code/step5_hardened_grid_and_lvk.py`):** Recomputes all 24 $(c_{14}, s_1^2)$ points with direct error bars and midpoint EOM residuals, distinguishes resolved ($>3\sigma$) from unresolved isospectrality breaking, and confronts the static ($\chi = 0$) predictions with published LVK GWTC-3 (`arXiv:2112.06861v3`), GW250114 (`arXiv:2509.08099v1`), O5, ET/CE/LISA, and BBH tidal bounds.

### Quick Start
```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
python3 code/run_all.py
```

---

## Magyar összefoglaló

Ez az önálló, reprodukálható kétnyelvű kutatási csomag egy szigorú, **5 lépéses numerikus megerősítési és újraszámítási láncot** hajt végre az Idővonzás-törvény Einstein–éter szektorának (TAL–EA, $c_{13} = 0$, $c_2 = c_{14}/(1-c_{14})$, $s_0^2 = 1$) statikus poláris/axiális árapály-Love-számaira, poláris/axiális kvázinormális módusaira (QNM), horizontgeometriai megfigyelhetőire, izospektralitás-sértésére és gravitációshullám-detektoros korlátaira.

1. **1. lépés — Egységes, hiba esetén kötelezően leálló GR-kapuk (`code/gr_reference_gates.py`):** 41 kötelező Schwarzschild-referenciaellenőrzés ($c_{14}=0$) minden $\ell \in \{2,3\}$ és $s_1^2 \in \{1.0, 1.5, 2.0, 4.0\}$ címkére.
2. **2. lépés — Mérsékelt csatolású Love-pont lezárása:** $(c_{14}=0.10, s_1^2=1.0, \ell=2)$ oszlopskálázott aszimptotikus Frobenius-bázissal, több $N$-nel, több sugárablakkal és logaritmikus diagnosztikával: $k_2^{\rm polar} = -0.01366 \pm 0.00201$ ($6.8\sigma$), $k_2^{\rm axial} = +0.00104 \pm 0.00123$ ($<1\sigma$).
3. **3. lépés — Mérsékelt csatolású QNM-ág lezárása:** Külön $N$- és $c_H$-foliációs szórás, sima sajátfüggvény- és független középponti mozgásegyenlet-reziduum-ellenőrzés ($L_2 \approx 3\times 10^{-5}$), valamint karakterisztikus horizontfeltételek.
4. **4. lépés — Horizontgeometriai szétválasztás:** A koordináta-/mértékfüggő $H_0(r_{\rm MH})$ mezőamplitúdó és a diffeomorfizmus-invariáns 2-gömb görbületi alakválasz ($\Phi_{\rm inv}$, $\delta\,{}^{(2)}\mathcal{R}/Y_2$, $\delta A_H = 0$) pontos különválasztása.
5. **5. lépés — Megerősített csatolásrács, izospektralitási táblázat és LVK-összevetés:** Mind a 24 $(c_{14}, s_1^2)$ pont közvetlen hibakerettel és EOM-reziduummal, összevetve a publikált LVK GWTC-3, GW250114, O5, ET/CE/LISA és BBH árapály-korlátokkal (a $\chi = 0$ nem-forgó közelítés kifejezett jelzésével).
