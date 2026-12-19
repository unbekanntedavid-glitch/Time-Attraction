# TAL Strong-Field Spontaneous Scalarization & Exact O(V) Boosted-Star Einstein-Aether Vector Sensitivities (EN / HU)

**Author / Szerző:** David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
**Date / Dátum:** 2026-12-19
**License / Licenc:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission. / © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

---

## English Overview

This standalone reproducible archive evaluates two strong-field neutron-star sectors of the Time Attraction Law (TAL) coupled to luminal Einstein-aether gravity ($c_{13}=0$, $c_T=1$, $\alpha_2=0$, $c_2 = c_{14}/(1-2c_{14})$) across four cold nuclear equations of state (**SLy4, BSk24, DD2, APR**):

1. **Non-perturbative spontaneous scalarization ($\beta_0 \neq 0$)** under $A(\phi) = \exp(\alpha_0\phi + \tfrac{1}{2}\beta_0\phi^2)$:
   - Universal downward shift of the bifurcation threshold $\beta_{\rm crit}(c_{14})$ from $-4.3464\dots-4.3471$ ($c_{14}=0$) to $-4.5812\dots-4.5818$ ($c_{14}=0.10$).
   - Binary-pulsar $95\%$ CL exclusion contours (PSR J0737-3039A/B, PSR J1738+0333, PSR J0348+0432): $\beta_0 \ge -4.566$ (SLy4), $-4.521$ (APR), $-4.390$ (BSk24), $-4.347$ (DD2) at $\alpha_0=0, c_{14}=0$.
2. **Exact $O(V)$ boosted-star Einstein-aether vector sensitivity ($\sigma_A$, $\hat{s}_A = \sigma_A / (4 c_{14})$)**:
   - Symbolically derived from the curved-spacetime action and verified by the contracted Bianchi identity ($17/17$ SymPy checks).
   - Exact $\hat{s}_A$ is $39\%\text{--}61\%$ smaller than the static thermodynamic proxy $s_A^{(G)}$ across $1.0\text{--}2.01\,M_\odot$, while monotonically recovering the exact Newtonian PPN virial limit $\hat{s}_A \to |\Omega_{\rm wf}|/M$ as $C \to 0$ on $n=1.0$ and $n=1.5$ polytropes.
   - Exact double-pulsar (PSR J0737-3039A/B) $95\%$ CL bounds: $c_{14} < 3.59\times 10^{-6}$ (SLy4), $3.82\times 10^{-6}$ (APR), $4.62\times 10^{-6}$ (BSk24), and $5.14\times 10^{-6}$ (DD2).
3. **Independent dual-solver cross-check**:
   - Primary `DOP853` ($r_{\rm ext}=160\text{ km}$) vs independent implicit `Radau` ($r_{\rm ext}=220\text{ km}$): max relative discrepancy $5.58\times 10^{-8}$ ($\beta_{\rm crit}$), $8.38\times 10^{-9}$ ($M$), $1.65\times 10^{-6}$ ($\alpha_A$), and $3.23\times 10^{-4}$ ($\sigma_A$).

### Quick Verification & Reproducibility
```bash
sha256sum -c SHA256SUMS.txt
python3 verify_package.py
python3 run_all.py
```

---

## Magyar összefoglaló

Ez az önállóan futtatható, reprodukálható archívum az Idővonzás Törvénye (TAL) és a fénysebességű tenzorhullámú Einstein–Éter gravitáció ($c_{13}=0$, $c_T=1$, $\alpha_2=0$) két erőstérbeli neutroncsillag-szektorát vizsgálja négy hideg magfizikai állapotegyenleten (**SLy4, BSk24, DD2, APR**):

1. **Nemlineáris spontán skalárizáció ($\beta_0 \neq 0$)** az $A(\phi)=\exp(\alpha_0\phi+\tfrac{1}{2}\beta_0\phi^2)$ csatolással: a $\beta_{\rm crit}(c_{14})$ küszöb univerzálisan $-4{,}3464\text{--}-4{,}3471$-ről ($c_{14}=0$) $-4{,}5812\text{--}-4{,}5818$-ra ($c_{14}=0{,}10$) tolódik el; a kettős pulzárok $95\%$ CL-en kizárják a $\beta_0 < -4{,}347\text{--}-4{,}566$ tartományt.
2. **Pontos $O(V)$ mozgó csillagos Einstein–Éter vektor-érzékenység ($\sigma_A$, $\hat{s}_A$)**: szimbolikusan levezetve és $17/17$ SymPy ellenőrzéssel igazolva. A pontos $\hat{s}_A$ $39\%\text{--}61\%$-kal kisebb a statikus $s_A^{(G)}$ közelítésnél, miközben $C\to 0$-nál visszaállítja a pontos newtoni PPN viriális határértéket; a PSR J0737-3039A/B pontos $95\%$ CL korlátai $c_{14} < 3{,}59\times 10^{-6}$ (SLy4), $3{,}82\times 10^{-6}$ (APR), $4{,}62\times 10^{-6}$ (BSk24) és $5{,}14\times 10^{-6}$ (DD2).
3. **Kettős megoldós ellenőrzés**: `DOP853` ($160\text{ km}$) vs független `Radau` ($220\text{ km}$), minden ellenőrzés zöld.
