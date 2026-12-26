# TAL csillagválasz — többcsillagos SGR v3 (R1–R3) + SG01–SG06 javítókör: $\Psi_2$ BVP, egyszeres $C_{h2}$, FD4 profilmaradékok és $(\beta_A, \kappa_A)$ / G03

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  
**Dátum:** 2026. december 26.  
**© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**

> **Hatókör és elkülönítés:** Ez az új, elkülönített többcsillagos javított példány (a 2026-12-25-i alap- és SG-archívumok, valamint az SGR v1–v3 egycsillagos benchmarkok változatlan megőrzésével) az elfogadott **SGR v3** javításokat (**R1–R3** + **SGR01–SGR04**) vezeti át az **SG01–SG06** többcsillagos poltróp-rács minden csillagára a közös tömegtelen Brown/diszformális TAL + $c_{13}=0$ Einstein–éter ($m_\phi=0$, $G_{\rm Cav}=1$) modellben. Minden csillagra előjelesen, azonos normalizálásban külön szerepel az $L_4^{\rm direct}$ (belső bontással), a $\Delta L_4^{(\ell=0)}$, a $\Delta L_4^{(\ell=2,\rm red)}$, az egyszeresen könyvelt $C_{h2}\ge 0$ folyadék-eliminációs kontaktustag, a $\Delta L_4^{(\ell=2)}$ és az $L_4^{\rm on\text{-}shell}$, valamint külön az algebrai kényszer- és az FD4 profilból derivált $K$-maradékok. A táblázatos nukleáris EOS-rács (`match_v3.py`), a C3 paraméterkeresés és a GW-valószínűségi értékelés külön későbbi munkarészek maradnak.

## 1. Egzakt szimbolikus alapok: SG01–SG03 és SGR R1–R3 (1. kapu)

Minden szimbolikus bizonyítás kizárólag egzakt racionális algebrával (`Rational`, `together`, `numer`, `expand`; nulla `Float` atom és közelítő zéruspróba nélkül) futott le (**13/13** SGR R1–R3 szimbolikus ellenőrzés + SG01–SG03):

1. **SG01 / SG03 (páratlan szektor):** Kaluza–Klein shift-eliminált görbült hátterű akció $L_2^{\rm red}[\widetilde w,b]$ 0 maradékú egyezéssel a boost-ODE operátorral; egzakt véges csatolású $R_w=R_b=0$ gyenge-terű profilok egyenletes és parabolikus gömbön.
2. **SG02 / SGR04 (Brown-anyagtag):** Egyforrású kanonikus rögzített $J^\mu$ negyedrendű együttható $+\frac{1}{8}(1-c_s^2)(\rho+P)y^2$, független negyedrendű termodinamikai differencia-ellenőrzéssel minden csillagon.
3. **R1 ($\ell=0$ Hesse-operátor):** Egzakt $(E_2 - (\rho+P)/c_s^2)\,\delta h^2$ előjel, egzakt $\delta h^2$ azonosság, on-shell nyomás-egyezés és $\Gamma=2$ Brown/Routh-tanú, valamint $E_2$-kioltás.
4. **R2 ($\ell=2$ forrásolt 4-mezős rendszer):** Mind az 5 kovariáns metrikaforrás ($H_0, H_2, K, G_{\rm an}, h_1$), forrásolt $S$, $U$, $K_{\rm sol}^{\rm sourced}$, forrásolt Bianchi/Noether-azonosság és GR Hinderer-határérték.
5. **R3 (egyszeresen könyvelt $C_{h2}$ kontaktustag):** Egzakt szimbolikus racionális bizonyítás $D>0$ mellett:

$$R = \tfrac{1}{2}\langle\Psi_{2,\rm red}, J_{2,\rm red}\rangle, \qquad C_{h2} = \int dr\,\frac{j^2}{2D} \ge 0, \qquad \Delta L_4^{(\ell=2)} = R + C_{h2},$$
$$\mathrm{Form\ 2} = Q_{\rm eff} + 2\Delta L_4^{(\ell=2)} - C_{h2} = Q_{\rm eff} + \langle J_{\rm eff}, q\rangle + C_{h2}.$$

## 2. Többcsillagos SGR v3 rács, G2\_hc0.25 regresszió és szektorbontás (2. kapu)

Benchmarksáv: $\alpha_Y = 4.699391e-05$, $c_1 = 5.0000e-06$, $c_2 = 4.001032e-06$, $c_{14} = 4.0000e-06$, $c_{13} = 0$. A referencia **G2\_hc0.25** csillag bitről bitre egyezik az elfogadott egycsillagos SGR v3 futással (mind az 5 fő mező relatív eltérése **0.0e+00**): $L_4^{\rm on\text{-}shell} = +3.464690384128465\times 10^{-7}\,{\rm km}$, $\sigma_A^{(2),\rm on\text{-}shell} = -6.372269448623888\times 10^{-6}$, $C_{h2} = +2.6037331010392377\times 10^{-16}\,{\rm km}$.

| Csillag | $C$ | $L_4^{\rm direct}$ [km] | $\Delta L_4^{(\ell=0)}$ [km] | $\Delta L_4^{(\ell=2)}$ [km] | $C_{h2}$ [km] | $L_4^{\rm on\text{-}shell}$ [km] | $\sigma_A^{(2),\rm on\text{-}shell}$ | max FD4 mar. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| G2\_hc0.05 | 0.04476 | +7.708e-08 | +4.109e-08 | +1.223e-14 | 2.64e-19 | +1.182e-07 | -3.5701e-06 | 4.89e-05 |
| G2\_hc0.15 | 0.11020 | +1.753e-07 | +1.340e-07 | +2.511e-13 | 3.99e-17 | +3.092e-07 | -5.7275e-06 | 5.18e-05 |
| G2\_hc0.25 | 0.15448 | +1.573e-07 | +1.891e-07 | +1.773e-12 | 2.60e-16 | +3.465e-07 | -6.3723e-06 | 3.11e-04 |
| G2\_hc0.35 | 0.18534 | +1.068e-07 | +2.240e-07 | +5.592e-12 | 7.42e-16 | +3.308e-07 | -6.6429e-06 | 1.63e-04 |
| G2\_hc0.45 | 0.20719 | +5.500e-08 | +2.478e-07 | +1.211e-11 | 1.46e-15 | +3.028e-07 | -6.7834e-06 | 2.38e-04 |
| G1p8\_hc0.20 | 0.11731 | +2.093e-07 | +1.838e-07 | +6.451e-13 | 1.03e-16 | +3.931e-07 | -5.9951e-06 | 5.25e-04 |
| G1p8\_hc0.35 | 0.16208 | +1.354e-07 | +2.332e-07 | +4.397e-12 | 6.14e-16 | +3.686e-07 | -6.5569e-06 | 8.70e-04 |
| PureEA\_same\_C\_control | 0.15448 | +3.989e-07 | +4.621e-12 | +4.639e-14 | 0.00e+00 | +3.989e-07 | -5.1003e-06 | 2.87e-05 |

### Külön algebrai és FD4 profilból derivált $K$-maradékok + külső skalár maradék

Minden csillagon külön mérjük a kényszerből számolt algebrai rekonstrukciós maradékot és a rekonstruált $K_{\rm src}$-profilból 4-edrendű 5-pontos $\ln r$-differenciával (FD4, szakaszvégen 10 pont kihagyásával) kapott profilmaradékot, valamint külön a külső skalár abszolút maradékát ($\mathrm{EL}_{\delta\phi}^{\rm ext,abs}$). A $C_{h2}$ okozta $\sigma^{(2)}$-eltolódás továbbra sem tekinthető a rács konvergenciaskáláján fizikailag feloldottnak, és a felbontások közötti számokból nem állítunk monoton maradékkonvergenciát. A tiszta EA kontrollcsillagon ($\alpha_Y=0$) $\Delta L_4^{(\ell=0,\rm skalár)}=0$ és $C_{h2}=0$, így $\Delta L_4^{(\ell=0)}=4.62\times 10^{-12}\,{{\rm km}}$ ($1.16\times 10^{-5}\,L_4^{\rm direct}$), ahol a mozgó felszíni $|R_+-R_-|$ kvadratúra-héj $\sim 2\times 10^{-13}\,{{\rm km}}$ ($4.1\%$ a kis $\ell=0$ metrika+folyadék taghoz, de csak $5\times 10^{-7}$ az $L_4^{\rm direct}$-hez képest).

| Csillag | Alg. $\mathrm{EL}_{H2}$ | Alg. $\mathrm{EL}_{K}$ | Alg. $\mathrm{EL}_{H0}$ | FD4 $\mathrm{EL}_{H0}$ | FD4 $\mathrm{EL}_{K}$ | FD4 $\mathrm{EL}_{H2}$ | FD4 F1/F2 | $\mathrm{EL}_{\delta\phi}^{\rm ext,abs}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| G2\_hc0.05 | 1.37e-15 | 4.01e-07 | 3.09e-06 | 4.89e-05 | 3.80e-05 | 1.51e-06 | 1.73e-04 | 1.25e-16 |
| G2\_hc0.15 | 1.24e-15 | 5.60e-07 | 4.12e-06 | 5.10e-05 | 5.18e-05 | 2.61e-06 | 1.24e-06 | 2.74e-15 |
| G2\_hc0.25 | 1.77e-15 | 1.71e-06 | 1.31e-05 | 1.00e-04 | 3.11e-04 | 7.09e-06 | 4.62e-07 | 1.11e-14 |
| G2\_hc0.35 | 1.32e-15 | 6.99e-07 | 8.38e-06 | 1.63e-04 | 9.47e-05 | 2.03e-06 | 7.94e-07 | 2.67e-14 |
| G2\_hc0.45 | 1.33e-15 | 3.55e-07 | 7.16e-06 | 2.38e-04 | 7.85e-05 | 1.39e-06 | 7.41e-07 | 4.89e-14 |
| G1p8\_hc0.20 | 1.33e-15 | 3.86e-06 | 2.47e-05 | 4.35e-04 | 5.25e-04 | 2.37e-05 | 1.61e-05 | 3.54e-15 |
| G1p8\_hc0.35 | 1.55e-15 | 6.18e-06 | 6.36e-05 | 8.70e-04 | 6.88e-04 | 1.39e-05 | 1.39e-06 | 1.40e-14 |
| PureEA\_same\_C\_control | 1.34e-15 | 1.40e-07 | 9.50e-07 | 2.87e-05 | 2.62e-05 | 6.38e-07 | 3.31e-05 | 0.00e+00 |

## 3. Konvergenciasöprések, csatolásskálázás és rögzített $M_b$-s $(\beta_A, \kappa_A)$ (3–4. kapu)

A referencia **G2\_hc0.25** csillagon minden on-shell konvergenciasöprés az SGR v3 küszöbök alatt marad: $\varepsilon_{\rm FD}\in\{2\times 10^{-4}, 10^{-4}, 5\times 10^{-5}\}$ ($\Delta L_4/L_4 = 1.28e-07$), $n_{\rm quad}\in\{800,1200\}$ ($\Delta L_4/L_4 = 2.51e-08$), $\mathrm{tol}\in\{10^{-10},10^{-11}\}$ ($\Delta L_4/L_4 = 1.67e-08$), $r_{\max}/R\in\{400,600,800\}$ ($\Delta L_4/L_4 = 2.86e-07$). A folytonos lecsatolás ($\lambda=1 \to 10^{-3}$) szigorúan monoton $\mathcal{O}(\lambda)$, a tiszta EA gyenge-terű határérték $h_c=0.001$-nél $\sigma/\sigma_{\rm WF}^{\rm fc}=0.99801$, $\sigma^{(2)}/\sigma_{\rm WF}^{(2),\rm fc}=0.99375$.

| EOS | $C$ | $\beta_A$ (1. út) | 1./2. út eltérés | $\kappa_A$ (1. út) | 1./2. út eltérés | 1. főtétel hiba | max $\Delta M_b/M_b$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Poly\_Gamma2\_K100 | 0.15448 | -1.7987e-06 | 1.90e-07 | +1.8882e-03 | 6.21e-10 | 6.08e-08 | 6.02e-13 |
| Poly\_Gamma1p8\_K30 | 0.11731 | -1.5504e-06 | 2.89e-07 | +2.0811e-03 | 3.42e-10 | 2.34e-08 | 4.19e-13 |

## 4. Kapuk, szigorú parser/ledger és kombinált mutációs sorozat (4–5. kapu)

- **Szimbolikus kapuk (1. kapu):** SG01–SG03 PASS + **13/13** SGR R1–R3 egzakt racionális bizonyítás PASS.
- **Numerikus kapuk (4. kapu):** **24/24** G03 elfogadási feltétel PASS, **34/34** SGR v3 benchmark-kapu (G2\_hc0.25, változatlan küszöbökkel) PASS, **32/32** többcsillagos SGR rács-kapu (8 csillag) PASS.
- **Szigorú parser, ledger és negatív kontrollok (5. kapu):** Mind a 11 exportált képlet (`formulas_exact`) és a szigorú `SR_01`–`SR_11` ledger-séma 0 maradékkal egyezik; **23/23** beépített negatív kontroll PASS.
- **Kombinált külső mutációs sorozat:** **17/17** izolált scratch-mutáció (M1–M10 az SG01–SG06 körből + A1–A7 az SGR v3 körből, beleértve A6-ot, amely csak a produkciós $C_{h2}$-hozzáadást veszi ki a diagnosztikai $C_{h2}=+2.603733\times 10^{-16}\,{\rm km}$ megtartása mellett, és elbuktatja a kontaktuskaput is, meg mindkét $\ell=2$ kétalak-kaput) elutasítva (`exit 1`, üres `stderr`, friss `all_passed=False` JSON felülírva). A fő megoldó futásideje: 222.623 s. A kombinált mutációs sorozat külön mért falideje: 514.19 s (8 párhuzamos munkafolyamat).

**© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**
