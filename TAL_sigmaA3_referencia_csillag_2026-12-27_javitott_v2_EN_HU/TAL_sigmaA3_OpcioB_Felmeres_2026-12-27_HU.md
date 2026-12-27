# S3-R01 B opció felmérés: A fizikai $\sigma_A^{(3)}$ igazolása SLy4 ($M = 1,40\,M_\odot$) referenciacsillagon

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · **Dátum:** 2026-12-27

> **© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**

## Cél

Jelen dokumentum konkrét műszaki felmérést ad az **S3-R01 B opcióhoz** (a fizikai $\sigma_A^{(3)}$ igazolása ugyanezen a kalibrált SLy4 $1,40\,M_\odot$ csillagon a kihagyott visszahatások kiszámításával vagy szigorú korlátozásával). B opciós futás még nem indult; ez a felmérés a külön indítási döntést készíti elő.

## 1. Kihagyott visszahatások pontos leltára (a kód alapján)

A `NonlinearBoostFEM.L_density_q` és a `run_route1_perturbative` 6 mezőt $(W_1, B_1, W_3, B_3, \delta\phi_0, \delta\phi_2)$ stacionarizál a befagyasztott statikus diagonális metrikán és befagyasztott Brown-áramon $J^\mu=(J^0,0,0,0)$. Minden kihagyott járulék:

| # | Kihagyott szektor / tag | Rend ($v$ és csatolás) | Belép $L_2, L_4, L_6$-ba? | Szükséges eljárás |
|---|---|---|---|---|
| **B1a** | $O(v^2)$ páros paritású metrika-relaxáció $\delta\nu_0, \delta\lambda_0$ ($l=0$) és $\delta\nu_2, \delta\lambda_2, K_2$ ($l=2$) | $O(v^2 \epsilon_c)$ | Igen: $L_4$-ben $O(\epsilon_c^2)$, $L_6$-ban $\delta g_2 \times T^{(4)}$ és $\delta g_2^2$ | **Számítás** (csatolt $l=0, 2$ lineáris BVP + variációs integrálok) |
| **B1b** | $O(v^2)$ Brown-folyadék entalpia-/sűrűség-átrendeződés $\delta h_2^{(l=0,2)}$ rögzített $M_b$ mellett | $O(v^2 \epsilon_c)$ | Igen: B1a-hoz csatolva $L_4$-ben és $L_6$-ban $O(\epsilon_c^2)$ | **Számítás** (B1a $l=0,2$ egyensúlyi BVP-jén belül) |
| **B2** | $O(v^3)$ páratlan paritású gravitomágneses eltolás $g_{t\theta} \propto A_3(r) Q_3(\theta)$ ($l=3$); $A_1$ ciklikus $c_{13}=0$ mellett | $O(v^3 c_1)$ | Igen: $\Psi_3^{(l=3)}$-hoz csatolva $L_6$-ban $O(c_1^2)$ | **Számítás** (csatolt $l=3$ 6-ODE BVP $W_3, B_3, A_3$-ra) |
| **B3a** | Harmad- és magasabb rendű Taylor-tagok a Brown-sűrűségválaszban (`L_density_q` $(\delta n)^2$-nél vág) | $O(y^3) \sim O(v^6 \alpha_Y^3) \sim 10^{-14}$ | Igen: $L_6$-ban $O(\alpha_Y^3)$ | **Analitikus korlát** + 1 soros kvadratúra ($<10^{-8}$ rel. $L_6$-hoz) |
| **B3b** | $O(v^4)$ páros metrika $\delta g_4$, folyadék $\delta h_4$, skalár $\delta\phi_4^{(l=0,2,4)}$ | $O(v^4 \epsilon_c)$ | **Nem** (variációs elv miatt egzaktan 0 az $L_6$-ban on-shell $O(v^2)$ mellett; $L_8$-tól lép be) | **Analitikus bizonyítás** (variációs tétel) |
| **B3c** | $O(v^5)$ páratlan éter $l=5$ ($W_5, B_5$) | $O(v^5 \epsilon_c)$ | **Nem** az $L_6$-ban ($L_{10}$-től lép be); véges $h_x$-nél $O(v^{10})$ | **Analitikus korlát** ($O(v_{\max}^{10}) \sim 10^{-11}$, $h_x^*=0,008$) |

## 2. Hibaterjedés $\sigma_A^{(3)}$-ba a harmadrendű láncszabályon át és kioltások

A $\sigma_A^{(3)} = 48 L_6/m_0 - \sigma_1^3 - 6\sigma_1^2 - 3\sigma_1\sigma_2 - 8\sigma_1 - 6\sigma_2$ képletből a kalibrált SLy4 állapotban ($m_0 = 2.06727505$ km, $\sigma_1 = 2.182997e-06$, $\sigma_2 = -5.513045e-06$, $\sigma_3 = 1.054854e-05$) az egzakt érzékenységi együtthatók:

- $\partial\sigma_3/\partial L_6 = +48/m_0 = +23.218971\;\mathrm{km}^{-1}$
- $\partial\sigma_3/\partial L_4$ ($\sigma_2$-n át) $= (-6 - 3\sigma_1)(-8/m_0) = +23.218997\;\mathrm{km}^{-1}$ — **gyakorlatilag azonos $+48/m_0$ súly, mint $L_6$-nál!**
- $\partial\sigma_3/\partial L_2$ ($\sigma_1, \sigma_2$-n át) $= +3.869857\;\mathrm{km}^{-1}$ (részleges kioltás: $-8\delta\sigma_1 + 12\delta\sigma_1 = +4\delta\sigma_1 \Rightarrow +8/m_0$)
- Parciális deriváltak: $\partial\sigma_3/\partial\sigma_1|_{\sigma_2} = -8.000010$, $\partial\sigma_3/\partial\sigma_2|_{\sigma_1} = -6.000007$.

**Kioltási figyelmeztetés:**
1. $L_6$-on belül: $L_{6,\mathrm{direct}} = -9.1522e-07$ km **4.19x** mértékben kioltja $\Delta L_6[\Psi_3^{(l=1)}] = +6.8993e-07$ km értékét ($L_{6,\mathrm{tot}} = -2.1823e-07$ km).
2. A láncszabályban: $-6\sigma_2 = +3.3078e-05$ **3.14x** mértékben kioltja $-8\sigma_1 + 48L_6/m_0 = -2.2531e-05$ értékét ($\sigma_3 = +1.0549e-05$).
Mivel $\delta L_4$ ugyanazzal a $+48/m_0$ súllyal lép be, mint $\delta L_6$, és mindkét kioltás $3\text{--}4\times$ erősíti a relatív eltéréseket, a $10^{-4}$ feltételezés nem tekinthető igazolt korlátnak; ha a B opció $10^{-4}$-nél nagyobb kontrollált fizikai hibát ad, azt őszintén közöljük.

## 3. Szükséges konvergenciapróbák, reális futásidő és megvalósíthatóság

A mért futásidők alapján (`1. út solve_bvp`: `5,36 s`; `2. út P2-FEM`: `~3,4 s/megoldás`, `~372 s` 110 megoldásra):

| Munkaelem | Szükséges konvergenciapróbák | Reális futásidő | Megvalósíthatóság |
|---|---|---|---|
| **B1** ($l=0,2$ metrika+folyadék+skalár BVP $\delta L_4^{{(mf)}}, \delta L_6^{{(mf)}}$-re) | Radiális kvadratúra ($n=800, 1600$), külső perem ($600, 1200, 2400\,R$), $M_b$-megmaradás, Form 1 vs Form 2 variációs próba | **~60–120 s** | Magas (1. út közvetlen kiterjesztése) |
| **B2** ($l=3$ gravitomágneses eltolás $A_3$ csatolva $W_3, B_3$-hoz) | Radiális háló + $r_{\max}/R = 600, 2400$, Form 1 vs Form 2 | **~15–30 s** | Magas (6-ODE lineáris BVP) |
| **B3** (egzakt Brown EOS $\epsilon(n)$ + $l=5$ korlát) | Direkt kvadratúra + egyetlen $h_x^*$ FEM-próba | **~10–20 s** | Triviális |
| **B4** (opcionális FEM-ellenőrzés $l=0,2$ metrika-/folyadék-DOF-okkal $h_x^*=0,008$-nál) | Háló (`200/240` vs `400/480`), `h_x = 0,004, 0,008, 0,016` | **~12–15 perc** | Közepes (egyetlen $h_x^*$ keresztellenőrzés) |

**Összegzett megvalósíthatóság:** Magas. A perturbatív B1+B2+B3 ~2–3 perc számítási idő ezen az egy csillagon (~15–18 perc a B4 FEM-keresztellenőrzéssel együtt), 24 csillagos rács nélkül.

---
**© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**
