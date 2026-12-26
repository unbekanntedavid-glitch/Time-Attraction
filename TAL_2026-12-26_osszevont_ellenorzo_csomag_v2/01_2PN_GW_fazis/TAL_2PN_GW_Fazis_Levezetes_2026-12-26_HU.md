# 2PN gravitációshullám-inspiral fázis a közös tömegtelen TAL + $c_{13}=0$ Einstein--éter modellben

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  
**Dátum:** 2026. december 26.  
**© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**

## 1. Tudományos hatókör és módszertani megkülönböztetés

Jelen levezetés a körpályás kettős rendszerek 2PN rendű dinamikáját és stacionárius fázis közelítésű (SPA) Fourier gravitációshullám-fázisát ($\Psi(f)$) adja meg a közös tömegtelen Brown/diszformális Idővonzás Törvénye (TAL) + $c_{13}=0$ Einstein--éter ($m_\phi = 0$, $G_{\rm Cav} = 1$) modellben. Négy egzakt racionális SymPy-modul (nulla lebegőpontos `Float` atom minden szimbolikus kifejezésben) vezeti le a konzervatív kötési energiát ($e_2^{\rm TAL}$, $e_4^{\rm TAL}$), a 0PN--1PN nem-dipólus sugárzási áramot ($f_0^{\rm TAL}$, $\hat{f}_2^{\rm TAL}$, $\Delta\hat{f}_{4,\rm orb}^{\rm TAL}$), a 0PN--2PN dipólus sugárzási szektort ($d_2^{\rm TAL}$, $d_{4,\rm tot}^{\rm TAL}$, $d_5^{\rm TAL}$, $d_6^{\rm TAL}$), valamint az egységes SPA fázisösszeállítást ($\phi_{-2}^{\rm TAL}, \phi_0^{\rm TAL}, \phi_1^{\rm TAL}, \phi_2^{\rm TAL}, \phi_3^{\rm TAL}, \phi_4^{\rm TAL}$) és annak $(M_c, \nu)$ paraméter-abszorpciós vizsgálatát.

**Módszertani megkülönböztetés.** Mind a négy modulban kétfüggetlen-útú szimbolikus egyezés igazolt egzakt racionális nullára: (i) Euler--Lagrange Ostrogradsky-redukció szemben a kontakttranszformált kanonikus Hamilton-függvénnyel és a Kettős Mechanika Első Törvényével ($dE/d\Omega = \Omega\,dJ/d\Omega$) a 2PN konzervatív szektorban; (ii) 3D sugárzási multipólus-összegzés szemben az explicit körpályás Fourier-harmonikus kifejtéssel a nem-dipólus és dipólus sugárzásban; valamint (iii) A-út (közvetlen $x$-integrálás $dt/dx$, $d\phi/dx$-ből) szemben a B-úttal (közvetlen $d^2\Psi/df^2$ integrálás) az SPA fázisösszeállításban. Ez a kétutas egyezés erős belső dinamikai és algebrai konzisztencia-próba, **nem** pedig független 4D nemlineáris téreliminációs bizonyítás. Minden ki nem számított 4D nemlineáris éter-térfogati Fokker-integrál, harmadrendű csillagérzékenység és hullámzónás diszformális/éter multipólus-blokk explicit szimbolikus paraméterként marad bent, igazolt egzakt parciális deriváltakkal.

## 2. Konzervatív 2PN energia, nem-dipólus áram és dipólus sugárzás (kettős számolás nélkül)

A körpályás kötési energia $E(x) = -\frac{1}{2}\mu x\,[1 + e_2^{\rm TAL} x + e_4^{\rm TAL} x^2]$ és az összsugárzási áram $F_{\rm tot}(x) = F_{\rm nd}(x) + F_{\rm dip}(x)$ a mértékinvariáns $x = (G_{\rm eff} M \Omega)^{2/3}$ frekvenciaváltozóban íródik fel. A nem-dipólus kvadrupólus csatorna és az 1PN-relatív dipólus csatorna közötti kettős számolás kizárására a 0PN nem-dipólus $f_0^{\rm TAL}(\bar{q})$ normálás a kvadrupólus--dipólus híddal párosul:

$$d_{4,\rm tot}^{\rm TAL} = d_{4,\rm pure}^{\rm TAL} + \Delta d_{4,\rm qd}, \qquad \Delta d_{4,\rm qd} = \frac{1}{6}\frac{G}{G_{\rm eff}}\left(q_+^2 - \bar{q}^2\right),$$

míg a 2PN-relatív $d_6^{\rm TAL}$ dipólus együttható a nem-dipólus 1PN GR-rendű rész levonásával regularizált. Minden tiszta GR ($\alpha_A = \sigma_A = c_i = 0$), tiszta tömegtelen skalár--tenzor (Mirshekari--Will 2013, Julié--Deruelle 2017, Sennett--Marsat--Buonanno 2016), tiszta $c_{13}=0$ Einstein--éter (Yagi--Blas--Barausse--Yunes 2014), teszttömeg BH--NS és szimmetrikus kettős ($d_2 = d_4 = d_5 = d_6 = 0$) határeset egzakt racionális nullára igazolt.

### Zárt szektorbeli benchmark bemenetek (elfogadott SGR v3 v2 csillagok)

A numerikus kiértékelések az elfogadott többcsillagos SGR v3 v2 politróp neutroncsillag-megoldásokra (`G2_hc0.25`, $m_0 = 0.981216\,M_\odot$, $C = 0.15448$; `G1p8_hc0.20`, $m_0 = 1.021994\,M_\odot$, $C = 0.11731$) támaszkodnak a publikált Zenodo-archívumból (<https://doi.org/10.5281/zenodo.25645001>, Concept DOI <https://doi.org/10.5281/zenodo.22983681>), csak olvasható másolatban az `inputs/tal_sigma2_bvp_g03_sgr_results.json` fájlban. Minden alábbi numerikus érték **szigorúan a zárt szektorra feltételes** (a nyitott `T07`--`T08`, `R08`--`R10`, `D09`--`D10` blokkok nullázásával).

| Kettős | $\nu$ | $\Delta e_2^{\rm TAL}$ | $\Delta e_4^{\rm z\acute{a}rt}$ | $\Delta f_0^{\rm TAL}$ | $\Delta\hat{f}_2^{\rm z\acute{a}rt}$ | $\Delta\hat{f}_{4,\rm orb}^{\rm z\acute{a}rt}$ | $d_2^{\rm TAL}$ | $d_{4,\rm tot}^{\rm z\acute{a}rt}$ | $d_5^{\rm z\acute{a}rt}$ | $d_6^{\rm z\acute{a}rt}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| G2+G2 | 0.25000 | +1.332e-06 | +3.058e-05 | +5.870e-07 | -1.275e-06 | -1.488e-05 | 0 | 0 | 0 | 0 |
| G2+G1p8 | 0.24990 | +1.605e-06 | +3.069e-05 | +1.737e-07 | -5.137e-07 | -1.751e-05 | +4.996e-09 | -9.092e-09 | +1.556e-09 | +1.502e-08 |
| G1p8+G1p8 | 0.25000 | +1.890e-06 | +3.081e-05 | -2.391e-07 | +2.851e-07 | -2.027e-05 | 0 | 0 | 0 | 0 |

## 3. Egységes 2PN SPA fázisösszeállítás és $(M_c, \nu)$ paraméter-abszorpciós vizsgálat

A kvadrupólus-vezérelt (QD) tartományban ($B_{\rm eff} = d_2^{\rm TAL}/f_0^{\rm TAL} \ll x$) a $\Psi(f) = 2\pi f t_c - \phi_c - \frac{\pi}{4} + \frac{3}{128\nu\gamma_G^{5/3} f_0^{\rm TAL}} x^{-5/2} \sum_k \phi_k^{\rm TAL} x^{k/2}$ ($\gamma_G = G_{\rm eff}/G$) kifejtésből a 0PN és 1PN eltolódásokat egy effektív chirp-tömegbe ($M_c^{\rm obs} = \kappa_{M_c} M_c$) és szimmetrikus tömegarányba ($\nu^{\rm obs} = \nu + \delta\nu$) abszorbeálva megfigyelhető 2PN maradék adódik:

$$\mathcal{R}_4^{(x)} = \Delta\phi_4 - J_{4/2}(\nu)\,\Delta\phi_2, \qquad J_{4/2}(\nu) = \frac{\partial\phi_4^{\rm GR}/\partial\nu}{\partial\phi_2^{\rm GR}/\partial\nu} = \frac{16287 + 25914\,\nu}{1848},$$

az indukált 1.5PN $\mathcal{R}_3^{(x)} = -J_{3/2}(\nu)\,\Delta\phi_2$ eltolódással, valamint aszimmetrikus kettősökön a nem abszorbeált $-1$PN ($\phi_{-2}^{\rm TAL}$) és $+0.5$PN ($\phi_1^{\rm TAL}$) dipólus tagokkal együtt. A nyitott blokkok szerinti egzakt racionális parciális deriváltak szimbolikusan igazoltak:

- Konzervatív 2PN nyitott éter-térfogati Fokker-tagok (`T08`): $\partial \mathcal{R}_4^{(x)} / \partial \Delta c_{2,\rm ae}^{\rm bulk} = -60$ (egzakt racionális egész).
- Nem-dipólus 2PN nyitott sugárzási multipólusok (`R10`): $\partial \mathcal{R}_4^{(x)} / \partial \Delta f_{4,\rm rad}^{\rm open} = -10$ (egzakt racionális egész).
- Nem-dipólus 1PN nyitott éter-térfogati energia-impulzus (`R08`): $\partial \mathcal{R}_4^{(x)} / \partial \Delta f_{2,T,\rm ae}^{\rm bulk} \approx -34.89$ a benchmark kettősökön.
- Harmadrendű csillagérzékenységek (`T07`): $\partial \mathcal{R}_4^{(x)} / \partial \sigma_1^{(3)} \approx -0.0432$ a `G1p8+G1p8` kettősön.

| Kettős | $M_{\rm \ddot{o}ssz}$ [$M_\odot$] | $f_{\rm ISCO}$ [Hz] | $\Delta\phi_{-2}$ | $\Delta\phi_2$ | $\Delta\phi_4$ | $\mathcal{R}_4^{(x),\rm nl}$ | $\Delta\Psi_{\rm nyers}$ [rad] | $\Delta\Psi_{2\rm PN,\mathcal{R}_4}$ [rad] | $\Delta\Psi_{\rm absz,+1.5PN}$ [rad] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| G2+G2 | 1.9624 | 2240.7 | 0 | +8.754e-06 | +1.278e-03 | +1.1310e-03 | +0.01804 | -0.00099 | -0.00382 |
| G2+G1p8 | 2.0032 | 2195.1 | -2.855e-09 | +7.974e-06 | +1.246e-03 | +1.1073e-03 | +0.03078 | -0.00096 | +0.00407 |
| G1p8+G1p8 | 2.0440 | 2151.3 | 0 | +7.766e-06 | +1.274e-03 | +1.1376e-03 | +0.02639 | -0.00098 | -0.00382 |

**Őszinte feltételes következtetés.** Mivel egy ki nem számított $\mathcal{O}(c_i) \sim 5\times 10^{-6}$ nagyságú járulék a `T08` ($\partial\mathcal{R}_4^{(x)}/\partial\Delta c_2 = -60$) vagy az `R08` ($\partial\mathcal{R}_4^{(x)}/\partial\Delta f_2 \approx -34.9$) blokkban önmagában $\sim 2\text{--}3\times 10^{-4}$ eltolódást okoz --- ami a zárt szektorbeli $\mathcal{R}_4^{(x)} \approx 1.1\times 10^{-3}$ maradék közel $30\%$-a ---, a jelenleg levezetett PN együtthatókból egyetlen, frekvenciától független fizikai paraméter-megfeleltetés **nem** határozható meg. A fenti LVK-sávbeli ($20\,\mathrm{Hz} \to f_{\rm ISCO}$) fáziseltolódások kizárólag a zárt szektorra feltételesek mindaddig, amíg a nyitott 4D blokkok (`T07`--`T08`, `R08`--`R10`, `D09`--`D10`) nincsenek lezárva.

## 4. Tömör eredetnyilvántartás (`T01`--`T08`, `R01`--`R10`, `D01`--`D10`, `P01`--`P10`)

| Modul | Szkriptben levezetett | Publikált alaphoz illesztett | Nyitott / lezáratlan szimbolikus blokkok | Szimbolikus kapuk | Izolált mutációk |
|---|---|---|---|---:|---:|
| 2PN EIH konzervatív (`T01`--`T08`) | `T01`--`T04`: $L_0+L_1^{\rm TAL}$, $L_{1\times 1}$ + CM-eltolódás, $\mathcal{O}(\epsilon^6)$ világvonal $\Delta L_{2\rm PN}$, Ostrogradsky kontakttranszformáció | `T05`--`T06`: 2PN GR (DD81/BFP98) és 2PN ST harmonikus (MW13/JD17) | `T07`: $\beta'_A, \sigma_A^{(3)}, \kappa_A^{(\phi\phi\gamma)}, \kappa_A^{(\phi\gamma\gamma)}$; `T08`: $\Delta c_{2,\rm ae}^{\rm bulk}$ ($\partial e_4/\partial \Delta c_2 = -2$) | 47 / 47 (0 Float) | 8 / 8 |
| 0PN--1PN nem-dipólus áram (`R01`--`R10`) | `R02`, `R03`, `R06`, `R07`: $\bar{q}^2/6$, $4\rho_1^{\rm TAL}$, $\Delta K_A(\sigma_A^{(2)})$, $\Delta\hat{f}_{4,\rm orb}^{\rm TAL}$ | `R01`, `R04`, `R05`: EA $c_{13}=0$ 0PN kvad., 1PN GR $f_2^{\rm GR}$, 1PN ST nem-dipólus | `R08`: $\Delta f_{2,T,\rm ae}^{\rm bulk}$; `R09`: $\Delta f_{2,S,\rm disf}^{\rm ae}$; `R10`: $\Delta f_{2,\rm EA}^{S0,S1}$, $\Delta f_{4,\rm rad}^{\rm open}$ | 57 / 57 (0 Float) | 10 / 10 |
| 2PN dipólus szektor (`D01`--`D10`) | `D01`--`D05`: $d_{2,S}$, $2\rho_1$, 1PN $\beta_A$-forrás, oktupólus--dipólus $-1/5$ és $\Delta d_{4,\rm qd}$, $2\rho_2+\rho_1^2$ | `D06`--`D08`: EA $d_{2,\rm EA}$, ST $d_4, d_5$ (SMB16/Lang15), regularizált $d_{6,\rm ST}$ | `D09`: 1PN diszformális/EA dipólus-források és farok; `D10`: 2PN közeltéri nemlineáris dipólus és kereszttagok | 71 / 71 (0 Float) | 9 / 9 |
| 2PN SPA fázisösszeállítás (`P01`--`P10`) | `P08`--`P09`: A-út vs B-út SPA (QD és DD), $(M_c,\nu)$ abszorpció, $J_{4/2}(\nu)$, nyitott érzékenységek | `P01`, `P03`, `P05`, `P07`, `P10`: ellenőrzött bemeneti JSON-ok, GR $\hat{f}_3,\hat{f}_4$, SGR v3 v2 csillagok | `P02`, `P04`, `P06`: továbbörökített nyitott blokkok (`T07`--`T08`, `R08`--`R10`, `D09`--`D10`) egzakt deriváltakkal | 43 / 43 (0 Float) | 10 / 10 |
| **Összesen** | **Egzakt racionális SymPy-levezetések (0 Float atom)** | **Minden GR / ST / EA / teszttömeg / szimmetrikus határeset egzakt** | **Minden nyitott 4D blokk explicit paraméterezve** | **218 / 218** | **37 / 37** |

## 5. Reprodukálhatóság és tiszta kicsomagolásos ellenőrzés

A `python3 run_all_2pn_verifications.py --with-mutations` parancs bármely tiszta kicsomagolásból függőségi sorrendben (`EIH -> nondipole -> dipole -> SPA`) lefuttatja mind a négy egzakt racionális szimbolikus megoldót egy izolált ideiglenes könyvtárban a csomagfájlok módosítása nélkül, igazolja a `218/218` egzakt racionális kaput (`0` Float atom, `all_passed == True`, kilépési kód `0`, üres `stderr`), továbbá lefuttatja mind a négy izolált mutációs tesztkészletet (`37/37` mutáció tisztán elutasítva `exit 1`, üres `stderr` és friss `all_passed == False` JSON kimenettel).

**© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**
