# TAL R02a, DE7: O(v^6, s^2, eps2^2) vegyes tagok könyvelése (v1.0.1)

- **Egyedüli szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **Dátum / Verzió:** 2027-01-01 · v1.0.1 (a 2026-12-31-i v1.0 javított példánya; lásd `CHANGELOG_EN_HU.md`)
- **Dokumentumtípus:** Jelentés / Technikai jegyzet (nem lektorált)
- **Licenc:** CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével. (`LICENSE_CC_BY_NC_4_0.txt`, valamint az EN és HU PDF-ek 1. oldalán és minden oldal láblécében.)
- **AI-közreműködési nyilatkozat:** AI-közreműködéssel (Grok Bot) készült; az AI nem szerző és nem bíráló. Szerep: azonos szerzőjű belső technikai kontroll, nem külső független validáció.

## Hatókör — Mi készült el és mi nem készült el

**Elkészült:**
- Pontos racionális többváltozós jet-könyvelés $O(v^6, s^2, \varepsilon_2^2)$-ig az Einstein--Hilbert (`EH`), mind a négy Einstein--éter invariáns (`I1`--`I4`), a csupasz Gibbons--Hawking--York (`GHY`) peremsűrűség $K\sqrt{|\gamma|}$ és az intrinzik 3D peremdiagnosztikák (`K0_ref_kov_diag`, `GHY_ref_kov_diag`, `gauss_tf`, `R3_gamma`, `sqrt_gamma`) esetében.
- Térfogati és peremtagok külön alszótárakban tárolva (külön térfogati/perem-könyvelés); GHY nyom/divergencia és sűrűségkonzisztencia: a $K\sqrt{|\gamma|} = \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$ GHY-sűrűségazonosság algebrailag pontosan zérus az előírt $\xi_2=0$ és $\xi_2=1/4$ tesztfelszíneken. Az egész Gauss--Codazzi/EH-felbontás és az az állítás, hogy az egész hatásban nincs dupla számolás, NINCS igazolva (S22-01 hibajegyzék, `ERRATUM_S22-01_EN_HU.md`).
- Mindkét KA-2 szint (1. szint $s=0$-nál $O(v^6, \varepsilon_2^2)$-ig és 2. szint $O(v^6, s^2, \varepsilon_2^2)$-ig) és mindkét előírt felszínopció ($r_\Sigma(\theta)=r_0+\varepsilon_2\xi_2 P_2(\cos\theta)$, $\xi_2=0$ és $\xi_2=1/4$) párhuzamosan, választás és rangsorolás nélkül.
- Az elfogadási kritériumok az első számítás előtt rögzítésre kerültek az `inputs/acceptance_criteria_v1_0.json` fájlban, naplózva az `inputs/acceptance_criteria_prefix_log.txt` fájlban.
- Minden $v^n\varepsilon_2^j s^i$ együttható külön tárolt (`vN_eM_sK`). A kvadratikus $s^2$ és $\varepsilon_2^2$ tételek Taylor-együtthatók ($c$; a második parciális derivált $2c$, a vegyes $s^2\varepsilon_2^2$ negyedik parciális derivált $4c$).
- Pontos $s=0$, $\varepsilon_2=0$ és $\varepsilon_2\le 1$ redukciók ellenőrizve (csak szükséges peremellenőrzések, az $O(s^i\varepsilon_2^2)$ vegyes tagokat nem ellenőrzik).
- Külön float64 (NumPy) és nagypontosságú `mpmath` (`wp=30, 40, 60`) komplex körmenti Fourier-keresztellenőrzések mintaszám-, kontúrsugár- és izolált pontossági vizsgálattal, nyers eltérések megőrzésével, minden maximum előtt kötelező végesség-ellenőrzéssel és 26/26 negatív kontrollal (10 tárolt adatmutáció + 10 futó numerikus befecskendezés + 6 kilépésikód-kontroll).

**Nem készült el:**
- Nem old meg csillagperturbációs egyenletet és nem végez valódi csillagillesztést (minden profil és felszín előírt off-shell tesztprofil).
- Nem választ fizikai ágat vagy szerzői konvenciót (D1--D8, KA-1/KA-2, D4 Ref-Mink vs Ref-kov, $\xi_2$).
- A DE6 és a DE7 részben elvégzett és nem zárt; a $\sigma_A^{(3)}$ nyitott; a kanonikus Ref-$K_0$ nyitott; az örökölt G03 továbbra is FAIL (`6.336401e-04 > 1e-8`).
- Az SHA-256 fájlazonosságot igazol, nem tudományos helyességet.

## Újrafuttatás tiszta kicsomagolásból

```bash
pip install -r requirements.txt
python3 scripts/run_all.py
```

Elvárt eredmény: `1002/1002` eredeti belső ellenőrzés PASS, `20286/20286` hozzáadott monomonkénti vegyes tag kapu PASS, `26/26` negatív kontroll észlelve, manifest rendben, és **kilépési kód 2**, mert az örökölt G03 továbbra is FAIL (`shooting_pointwise_ode_defect = 6.336401e-04 > 1e-8`).

## Fájllista
- `TAL_R02a_DE7_s2e22_v1_0_1_EN.pdf`, `TAL_R02a_DE7_s2e22_v1_0_1_HU.pdf`
- `CHANGELOG_EN_HU.md`, `ERRATUM_S22-01_EN_HU.md`
- `README_EN.md`, `README_HU.md`, `LICENSE_CC_BY_NC_4_0.txt`, `requirements.txt`, `SHA256SUMS_DE7_s2e22_v1_0_1`
- `inputs/acceptance_criteria_v1_0.json`, `inputs/acceptance_criteria_prefix_log.txt`, `inputs/m5d_reference_star_v1_1.json`, `inputs/de7_l2_bulk_v1_1_reference.json`, `inputs/de7_kombinalt_l2_eps2_v1_0_reference.json`
- `scripts/jets5.py`, `scripts/fields.py`, `scripts/level1_s0_e2.py`, `scripts/level2_s2e22.py`, `scripts/numeric_crosscheck.py`, `scripts/numeric_negative.py`, `scripts/mixed_coverage.py`, `scripts/compute.py`, `scripts/verify_results.py`, `scripts/run_all.py`, `scripts/check_ghy_density_identity.py`
- `results/de7_s2e22.json`
- `inputs/verifier_float_tolerances.json`
- `inputs/verifier_float_tolerances_log.txt`
- `env_runs/` (kétnyelvű `README_env_runs.md`, és minden tesztelt környezethez egy alkönyvtár: `run_all.log`, `recomputed_de7_s2e22.json`, `env.json`, `deviations_by_group.json`)

<!-- preregistration-note -->
Az elfogadási kritériumfájl a tartalmi hash horgonya: az SHA-256 azonosítja a tartalmát. Az időbeli előrögzítés szerzői nyilatkozat, amely kizárólag a fájlok módosítási idejével (mtime) ellenőrizhető; a napló nem független hitelesítése ennek az időrendnek. A hash nem igazol tudományos helyességet.

<!-- hardening-sections -->

## Lokális horgonypontok, pontos rács és bekötött ellenőrzések

**Lokális horgonypontok és sugarak.** 0. eset: $r_0=3$, $\sin\theta_0=4/5$, $\cos\theta_0=3/5$, azaz $\theta_0=\arccos(3/5)\approx 0.927295\,\mathrm{rad}$ ($53.1301^\circ$). 1. eset: $r_0=4$, $\sin\theta_0=5/13$, $\cos\theta_0=-12/13$, azaz $\theta_0=\arccos(-12/13)\approx 2.746802\,\mathrm{rad}$ ($157.3801^\circ$). A kiértékelés mindkettőben $\rho=r_0$ helyen történik, ahol $\rho=r-\varepsilon_2\xi_2P_2(\cos\theta)$, tehát $r=r_0+\varepsilon_2\xi_2P_2(\cos\theta_0)$. A mezők stacionáriusak és tengelyszimmetrikusak. A pontos és a numerikus kiértékelés ugyanazt a két szöget használja; az együtthatók lokális jetek, nem általános $\theta$-ra ellenőrzött függvények. Az $r_0=3$ előírt tesztérték, nem az M5-d csillag $R=11.706$ km sugara; az $r_0=4$ szintén előírt tesztérték. Az M5-d bemenet csak az örökölt G03 rekordot adja. A külön sík téridő és Schwarzschild kontroll $r_0=3$-at és a 0. eset szögét használja.

**Az 1. szint rácsa (10 konfiguráció, 30 kiértékelés).** $s=0$, $v\le6$, $\varepsilon_2\le2$: $\{0,1\}$ esetek $\times$ $\xi_2=0$ $\times$ $\{\mathrm{all},H_0,H_2,K_{RW}\}$ szektorok (8), valamint $\{0,1\}$ esetek $\times$ $\xi_2=1/4$ $\times$ all szektor (2). Mindegyik eredeti, konzisztensen transzformált és naivan transzformált leírásban kiértékelődik. Az 1. szinten $\xi_2=1/4$ mellett nincs külön szektoronkénti futtatás.

**A 2. szint rácsa (26 kiértékelés).** $v\le6$, $s\le2$, $\varepsilon_2\le2$: $\{0,1\}$ esetek $\times$ $\xi_2\in\{0,1/4\}$ $\times$ all szektor $\times$ $\{\Delta_{\theta\theta},\varepsilon_r,\varepsilon_{r\theta},\mathrm{all}\}$ variációk az eredeti leírásban (16); konzisztensen transzformált leírás csak az all variációra és az all szektorra, $\{0,1\}$ esetek $\times$ $\xi_2\in\{0,1/4\}$ (4); eredeti leírás, all variáció, $\{0,1\}$ esetek $\times$ $\xi_2=0$ $\times$ $\{H_0,H_2,K_{RW}\}$ szektorok (6).

**Mennyiségek.** $\mathcal{Q}$ jelöli a 11 tárolt mennyiséget: térfogati `EH`, `I1`, `I2`, `I3`, `I4`; perem `GHY`, `GHY_ref_kov_diag`, `K0_ref_kov_diag`, `gauss_tf`, `R3_gamma`, `sqrt_gamma`. Csak a nem nulla racionális együtthatók tároltak; a hiányzó együtthatók nullák.

**Bekötött pontos ellenőrzések.** Hét geometriai ellenőrzés (metrikainverz, kombinált éternorma, felszíni normális hossza, normális és érintő ortogonalitása, $K_{ab}$ szimmetriája, nyomának egyenlősége $\nabla_\mu n^\mu$-vel, valamint $K\sqrt{|\gamma|}=\|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$, a szorzásos alak; lásd az S22-01 hibajegyzéket) fut mind a 20 első szintű eredeti/transzformált és mind a 26 második szintű kiértékelésre. Az első szintű naiv kiértékeléseknél csak a metrikainverz ellenőrzött. Az eredeti és a transzformált leírás egyenlősége $\mathcal{Q}$ minden elemére ellenőrzött mind a 10 első szintű konfigurációban és a 4 második szintű transzformált konfigurációban. Az első szintű naiv eltérésnek legalább egy térfogati mennyiségre nem nullának kell lennie $v^6\varepsilon_2^0$ és $v^6\varepsilon_2^2$ rendben, csak a 4 all szektorú konfigurációban. Mind a 11 mennyiségre fut az $s=0$ redukció és a lineáris $s^1$ szuperpozíció ellenőrzése $\varepsilon_2^{0,1,2}$ rendben, a második szint 4 all szektorú eset-felszín kombinációjában (a redukció az all variációt használja). A nem nulla $s^2$ keresztcsatolás vizsgálata a térfogati mennyiségeket és a `GHY` mennyiséget együtt tekinti.

**Bekötött összevetés korábbi csomagokkal.** Kizárólag $\xi_2=0$ mellett: az első szintű eredeti eredmények, mindkét esetben és mind a négy szektorválasztásnál, a kombinált v1.0 csomaggal vannak összevetve az `EH`, `I1`--`I4`, `GHY`, `GHY_ref_kov_diag` mennyiségekre (56 ellenőrzés); a második szintű eredeti all variáció, all szektor $\varepsilon_2=0$-nál a bulk v1.1 csomaggal az `EH`, `I1`--`I4`, `GHY` mennyiségekre (12 ellenőrzés), $\varepsilon_2\le1$ mellett pedig a kombinált v1.0 csomaggal ugyanezekre és a `GHY_ref_kov_diag` mennyiségre (14 ellenőrzés). Ezek a redukciók nem ellenőrzik az új vegyes tagokat. A sík téridő és a Schwarzschild-eset 12-12 határeseti ellenőrzést ad; együtthatóik nem kerülnek külön rekordként tárolásra.

**Bekötött numerikus ellenőrzések.** Numerikus keresztellenőrzése csak az `EH`, `I1`, `I2`, `I3`, `I4`, `GHY` és `GHY_ref_kov_diag` mennyiségeknek van. 1. szint: mindkét eset, mindkét $\xi_2$, all szektor, eredeti/transzformált/naiv (84 ellenőrzés). 2. szint, all variáció, all szektor: az A, B és C beállítás mindkét esetet és mindkét $\xi_2$-t használja az eredeti leírásban; az A ezenkívül a 0. esetben mindkét $\xi_2$-re a transzformált leírást is. D (30, 40, 60 jegy): csak 0. eset, mindkét $\xi_2$, eredeti leírás. Ez 140 második szintű numerikus ellenőrzés. Stabilitás: A-B és A-C mindkét esetre és mindkét $\xi_2$-re; A-40 jegy, 30-40 jegy és 40-60 jegy a 0. esetre és mindkét $\xi_2$-re (98 ellenőrzés).

**Külön kapu nélkül tárolt adatok.** A `K0_ref_kov_diag`, `gauss_tf`, `R3_gamma` és `sqrt_gamma` mennyiségeknek nincs numerikus keresztellenőrzése és korábbi csomaggal való összevetése; a fenti pontos eredeti-transzformált, $s=0$ és $s^1$ szuperpozíciós ellenőrzések rájuk is vonatkoznak. Az egyes második szintű variációkra és a hat második szintű külön szektorrekordra nincs bekötött eredeti-transzformált ellenőrzés; ez utóbbi hat rekordnak csak a hét geometriai ellenőrzése van. Az első szint $\xi_2=1/4$ együtthatóinak és a második szint egyedi variációinak nincs korábbi csomaggal való összevetése. Az együtthatónkénti nyers eltéréseknek (A beállítás, $\varepsilon_2^2$, $s\ge1$) nincs saját jelzőjük az 1002 ellenőrzés között. A verifikátor ennek ellenére minden tárolt mezőt, ezeket is, újraszámol és összevet, továbbá a numerikus összegzéseket és a nyers eltéréseket az elfogadási korlátokhoz méri. A $K_{ae}=-c_1I_1-c_2I_2-c_3I_3+c_4I_4$ kombináció és a deformált felszínek Minkowski-értékkel csökkentett értékei nincsenek kiszámítva és tárolva.

**Darabszám.** 1002 ellenőrzés = 324 első szintű + 332 második szintű + 24 határeseti + 224 numerikus + 98 stabilitási ellenőrzés. Az örökölt G03 rekord külön áll, és továbbra is FAIL.

**Felületi feszültség.** Ez a csomag nem számít és nem tárol $8\pi S_{ab}$ felületi feszültségtenzort és kétoldali ugrást. Peremmennyiségei egyetlen előírt felszín egyoldali lokális sűrűségei és diagnosztikái, ezért egyik mennyiséget sem kellett átnevezni.

## Tesztelt szoftververziók és reprodukálhatóság

**Tesztelt környezetek.** Python 3.13.5 NumPy 2.5.4-gyel; Python 3.12.16 NumPy 1.26.4-gyel; Python 3.12.3 NumPy 1.26.4-gyel; mindegyik SymPy 1.14.0 és mpmath 1.3.0 mellett. Az egyes környezetek közvetlenül rögzített kilépési kódját, ellenőrzési darabszámait és maximális eltéréseit az `env_runs/` tartalmazza. Csak erre a három megnevezett környezetre vonatkozik az állítás. A `scripts/run_all.py` induláskor kiírja a verziókat. A pontos racionális jetek a Python szabványos könyvtárát használják; a numerikus keresztellenőrzések a NumPy-t és az mpmath-ot. Ezek a szkriptek nem importálják a SymPy-t és a SciPy-t. A második teszthez Python 3.12 futott, mert a NumPy 1.26.4 csomaghoz nincs Python 3.13-as előre fordított csomag.

**Tárolt eredmények összevetése.** A racionális együtthatók (sztringek), a szimbolikus adatok, a logikai értékek, az egészek és az egyéb diszkrét adatok összevetése pontos, a JSON-típusukkal együtt. Az egyetlen kivétel egy numerikus maximum helye: `mixed_term_coverage/summary/blocks/<block>/<gate>/max_scaled_at`. A kerekítés miatt ez a hely környezetenként más lehet. Az ellenőrző ezért mind a tárolt, mind az újraszámolt eredmény minden vegyes-tag összefoglalóját pontosan újra előállítja az adott eredmény monomonkénti soraiból, és elutasítja az eredményt, ha az összefoglalója, a maximum helyét is beleértve, eltér a saját soraitól. A két eredményben rögzített helyek csak ezen ellenőrzés után térhetnek el; az ellenőrző továbbra is összeveti a sorok minden értékét, valamint az összefoglalók minden darabszámát és sikerességi értékét. A lebegőpontos eredmények összevetése $|a-b|\le\max(\mathrm{abs\_tol},\mathrm{rel\_tol}\max(|a|,|b|))$ szerint történik, a nem véges értékek elutasításával, az `inputs/verifier_float_tolerances.json` alapján. Ez a toleranciafájl az eredeti elfogadási kritériumok után, hordozhatósági megerősítésként került a csomagba; az eredeti elfogadási kritériumok változatlanok. Miután megmértük a két NumPy-verzióval végzett újraszámítás eltéréseit a tárolt referenciától, a toleranciákat a következő ellenőrző futás előtt, 2026-12-31T21:40:36+01:00 időpontban (Europe/Zurich) rögzítettük és naplóztuk az `inputs/verifier_float_tolerances_log.txt` fájlban. A toleranciafájl SHA-256 értéke: `4c9c6893791128a7c14c9b37c53ce136241032467fecf1f409a6a62e7c4090c4`. Az elfogadási kritériumokhoz hasonlóan ez a hash tartalmi horgony, az időrend pedig csak a fájlok módosítási idejével ellenőrizhető. A tárolt és az újraszámolt numerikus összegzéseknek az eredeti elfogadási korlátoknak is meg kell felelniük. Az örökölt G03 rekordnak ezenfelül pontosan egyeznie kell a bemeneti rekordjával.

**Pontosságok közötti különbségek és helyreállítás utáni ellenőrzés.** A 30, 40 és 60 jegyű együtthatók mpmath komplex értékek maradnak, amíg a különbségük 70 tizedes jegyen ki nem számolódik; csak az ebből kapott maximális abszolút és skálázott összegzés konvertálódik binary64-re. A különbséget a kerekítés nélküli mpmath skála osztja. A helyreállítás után a negatívkontroll-rutin a térfogati és a peremmennyiségek abszolút és skálázott eltérését is összeveti az első és második szint toleranciáival, és megvizsgálja, hogy ez az ellenőrzés mindkét fajta eltérés véges túllépését elutasítja-e.
## Környezetek közötti eltérések és az ellenőrző toleranciái

**Mért eltérések.** Mindkét kalibrációs újraszámítást összevetettük a tárolt referenciával. A NumPy 1.26.4 környezet az 1680 tárolt lebegőpontos értékből 1182-ben eltér a referenciától; a NumPy 2.5.4 újraszámítás mind az 1680-at pontosan reprodukálja. Ezek a kalibrációs darabszámok a monomonkénti lefedési tábla hozzáadása előtti tárolt eredményre vonatkoznak; a jelenlegi tárolt eredmény több lebegőpontos értéket tartalmaz, és minden ellenőrző futás kiírja a jelenlegi csoportonkénti darabszámokat és eltéréseket. N a csoporthoz tartozó lebegőpontos értékek száma. Az abszolút eltérés $|a-b|$; a relatív eltérés $|a-b|/\max(|a|,|b|)$, illetve nulla, ha mindkét érték nulla. Az abszolút és a relatív maximumot csoportonként külön képezzük. Az alábbi táblázatok kerekített értékeket mutatnak; a kerekítetlen értékek és a maximumok helyei az `inputs/verifier_float_tolerances.json` fájlban találhatók. Minden ellenőrző futás kiírja ugyanezeket a méréseket.

| Csoport | N | 1.26.4 absz. | 1.26.4 rel. | 2.5.4 absz. | 2.5.4 rel. |
|---|---|---|---|---|---|
| `level1_float64` | 168 | 1.585e-12 | 4.692e-01 | 0 | 0 |
| `level2_A` | 84 | 4.276e-11 | 4.958e-01 | 0 | 0 |
| `level2_B` | 56 | 2.300e-11 | 6.218e-01 | 0 | 0 |
| `level2_C_EH` | 8 | 1.954e-10 | 3.447e-01 | 0 | 0 |
| `level2_C_aether` | 32 | 1.713e-11 | 4.125e-01 | 0 | 0 |
| `level2_C_boundary` | 16 | 1.027e-09 | 4.926e-01 | 0 | 0 |
| `level2_float64_raw` | 784 | 4.276e-11 | 9.666e-01 | 0 | 0 |
| `stability_A_B` | 56 | 3.728e-11 | 5.801e-01 | 0 | 0 |
| `stability_A_C_EH` | 8 | 1.776e-10 | 4.107e-01 | 0 | 0 |
| `stability_A_C_aether` | 32 | 1.640e-11 | 2.986e-01 | 0 | 0 |
| `stability_A_C_boundary` | 16 | 1.051e-09 | 4.481e-01 | 0 | 0 |
| `stability_A_mpmath40` | 28 | 4.276e-11 | 2.137e-01 | 0 | 0 |
| `mpmath_deviations` | 84 | 0 | 0 | 0 | 0 |
| `precision_wp30_wp40` | 28 | 0 | 0 | 0 | 0 |
| `precision_wp40_wp60` | 28 | 0 | 0 | 0 | 0 |
| `scales` | 224 | 0 | 0 | 0 | 0 |
| `settings` | 20 | 0 | 0 | 0 | 0 |
| `inherited_g03` | 8 | 0 | 0 | 0 | 0 |

**Csoportok.** A maradékcsoportok abszolút és skálázott numerikus maradékokat tartalmaznak; a `level2_float64_raw` az A beállítás egyedi nyers maradékait. A `scales` a normálási skálákat, a `settings` az előírt numerikus beállításokat, az `inherited_g03` a másolt G03 bemenetet tartalmazza. Az A, B és C beállítás rendre az alapbeállítás, a több mintapont és az eltolt sugarak.

| Csoport | Szorzó | Absz. tolerancia | Rel. tolerancia | Elfogadási korlát | Korlát / tolerancia |
|---|---|---|---|---|---|
| `level1_float64` | 100 | 1.585e-10 | 0 | 1.000e-07 | 630.84 |
| `level2_A` | 100 | 4.276e-09 | 0 | 1.000e-07 | 23.39 |
| `level2_B` | 100 | 2.300e-09 | 0 | 1.000e-08 | 4.35 |
| `level2_C_EH` | 100 | 1.954e-08 | 0 | 1.000e-07 | 5.12 |
| `level2_C_aether` | 100 | 1.713e-09 | 0 | 1.000e-07 | 58.38 |
| `level2_C_boundary` | 10 | 1.027e-08 | 0 | 1.000e-07 | 9.74 |
| `level2_float64_raw` | 100 | 4.276e-09 | 0 | 1.000e-07 | 23.39 |
| `stability_A_B` | 100 | 3.728e-09 | 0 | 1.000e-07 | 26.82 |
| `stability_A_C_EH` | 100 | 1.776e-08 | 0 | 1.000e-07 | 5.63 |
| `stability_A_C_aether` | 100 | 1.640e-09 | 0 | 1.000e-07 | 60.98 |
| `stability_A_C_boundary` | 10 | 1.051e-08 | 0 | 1.000e-07 | 9.51 |
| `stability_A_mpmath40` | 100 | 4.276e-09 | 0 | 1.000e-07 | 23.39 |
| `mpmath_deviations` | pontos | 0 | 0 | 1.000e-13 | — |
| `precision_wp30_wp40` | pontos | 0 | 0 | 1.000e-15 | — |
| `precision_wp40_wp60` | pontos | 0 | 0 | 1.000e-20 | — |
| `scales` | pontos | 0 | 0 | — | — |
| `settings` | pontos | 0 | 0 | — | — |
| `inherited_g03` | pontos | 0 | 0 | — | — |

**Indoklás.** Minden csoportban az abszolút tolerancia a választott biztonsági szorzó és a két környezetben mért legnagyobb abszolút eltérés szorzata. A szorzó 1000, ha így a tolerancia legfeljebb a csoport legszigorúbb eredeti elfogadási korlátjának 1/100 része; egyébként 100, ha az eredmény az elfogadási korlát alatt marad. A 100-as szorzó további kerekítési eltérést enged más platformokon, miközben szigorúbb marad az elfogadási kritériumnál. E szabály szerint egyik csoport sem tett lehetővé 1000-es szorzót. Az 1. szint áll ehhez a legközelebb: toleranciája 100-as szorzóval $1.585\times10^{-10}$, 1000-es szorzóval pedig valamivel $10^{-9}$ fölött lenne.

**Kivételek és tartalékok.** A C beállítás, valamint az A-C stabilitási vizsgálat peremmennyiségeinél a kisebb, eltolt sugarak felerősítik a float64 kerekítést. Itt a mért eltérés százszorosa ($1.027\times10^{-7}$ és $1.051\times10^{-7}$) meghaladná a $10^{-7}$ elfogadási korlátot. Ezért ez a két csoport 10-es szorzót használ, és a toleranciája körülbelül 9,7-szer, illetve 9,5-szer kisebb ennél a korlátnál. A 100-as szorzóval a `level2_B`, `level2_C_EH` és `stability_A_C_EH` toleranciája 4,35-szer, 5,12-szer és 5,63-szor kisebb az elfogadási korlátjánál; minden más nem egzakt tolerancia legalább 23-szor kisebb. Így nem minden csoport van egy nagyságrenddel az elfogadási korlátja alatt. Minden eredeti elfogadási korlát továbbra is önállóan érvényes, és egyik sem enyhült.

**Relatív tolerancia és egzakt csoportok.** Minden relatív tolerancia nulla. A változó float64 értékek nullához közeli maradékok, amelyek környezetek közötti relatív eltérése eléri a 0,967-et, miközben abszolút eltérésük kicsi; az ezekből származtatott relatív tolerancia túl megengedő lenne. A hat pontosan reprodukált csoport (mpmath, a két izolált pontossági különbség, skálák, beállítások és örökölt G03) pontos egyezést követel meg. A kalibráció csak a két tesztelt környezetre terjed ki, és nem független validáció. A tárolt referenciában a fájl rögzítése után csak a bemeneti fájlok rögzített hash-eit frissítettük.

## Az $s\varepsilon_2^2$ és $s^2\varepsilon_2^2$ vegyes tagok monomonkénti lefedése

Az eredeti 1002 ellenőrzés változatlan. Ezek után a `scripts/mixed_coverage.py` 20286 külön monomonkénti kaput ad hozzá, amelyek a `results/de7_s2e22.json` fájlban a `mixed_term_coverage` alatt tároltak (`rows`: rekordonként, mennyiségenként és monomonként egy sor; `checks`: a hozzáadott kapuk; `summary`: blokkonkénti és kapunkénti maximumok). Minden $v^n\varepsilon_2^2 s^1$ és $v^n\varepsilon_2^2 s^2$ monom $n=0,\ldots,6$ mellett, a kihagyott pontos nullákat is beleértve, külön kaput kap a hét numerikusan keresztellenőrzött mennyiség (`EH`, `I1`--`I4`, `GHY`, `GHY_ref_kov_diag`) mindegyikére. A pontos $s=0$ és $\varepsilon_2=0$ redukció szükséges peremellenőrzés, és nem igazolja ezeket a vegyes tagokat.

**Kapuk 2. szintű soronként.** Az eredeti és a konzisztensen transzformált leírás pontos egyenlősége (`exact_orig_eq_tilde`); az A, B és C float64 beállítás a pontos racionális együtthatóhoz képest; stabilitás A–B és A–C között. A 0. esetben ezen felül mpmath 30, 40 és 60 jeggyel a pontos együtthatóhoz képest, A és a 40 jegyű mpmath összevetése, valamint a 30–40 és 40–60 jegy közötti izolált pontossági eltérés. Az mpmath- és pontossági vizsgálatok csak a 0. esetre készültek, az eredeti numerikus terv szerint. Az egyes variációk és az egyes szektorok ugyanazon beállítások külön kinyert float64 és mpmath együtthatóit használják. Az 1. szint $s=0$ mellett számolódik, és nincs $s^1$ vagy $s^2$ monomja; $\varepsilon_2^2$ együtthatóit külön fedi az `exact_orig_eq_tilde`, all szektor esetén pedig a float64 eredeti és transzformált kinyerés a pontos együtthatóhoz képest.

**Darabszámok.** 2. szint, $s\varepsilon_2^2$: 1078 sor, 9702 kapu. 2. szint, $s^2\varepsilon_2^2$: 1078 sor, 9702 kapu. 1. szint, $\varepsilon_2^2$ $s=0$ mellett: 490 sor, 882 kapu. Hozzáadott kapuk: 20286/20286 sikeres. Eredeti ellenőrzések: 1002/1002 sikeres. Negatív kontrollok: 26/26 észlelve (10 tároltadat-mutáció + 10 futó numerikus befecskendezés + 6 kilépésikód-kontroll). A három darabszám külön értendő.

A monomonkénti maximális skálázott hibák (sikeres/darab és maximális skálázott hiba blokkonként):

| Kapu | $s\varepsilon_2^2$ komp./szektor | max scaled | $s\varepsilon_2^2$ kombinált | max scaled | $s^2\varepsilon_2^2$ komp./szektor | max scaled | $s^2\varepsilon_2^2$ kombinált | max scaled | Korlát |
|---|---|---|---|---|---|---|---|---|---|
| `exact_orig_eq_tilde` | 882/882 | 0 | 196/196 | 0 | 882/882 | 0 | 196/196 | 0 | exact |
| `float64_A` | 882/882 | 3.732e-11 | 196/196 | 5.974e-11 | 882/882 | 4.279e-10 | 196/196 | 3.526e-10 | 1.000e-7 |
| `float64_B` | 882/882 | 2.964e-11 | 196/196 | 2.683e-11 | 882/882 | 2.852e-10 | 196/196 | 1.660e-10 | 1.000e-8 |
| `float64_C` | 882/882 | 4.070e-10 | 196/196 | 3.559e-10 | 882/882 | 3.454e-9 | 196/196 | 2.184e-9 | 1.000e-7 |
| `stability_A_vs_B` | 882/882 | 5.489e-11 | 196/196 | 6.057e-11 | 882/882 | 4.687e-10 | 196/196 | 2.766e-10 | 1.000e-7 |
| `stability_A_vs_C` | 882/882 | 4.355e-10 | 196/196 | 3.368e-10 | 882/882 | 3.560e-9 | 196/196 | 2.534e-9 | 1.000e-7 |
| `mpmath_wp30` | 441/441 | 1.896e-18 | 98/98 | 1.994e-18 | 441/441 | 2.234e-16 | 98/98 | 9.958e-17 | 1.000e-12 |
| `mpmath_wp40` | 441/441 | 1.414e-19 | 98/98 | 1.414e-19 | 441/441 | 5.726e-20 | 98/98 | 5.726e-20 | 1.000e-13 |
| `mpmath_wp60` | 441/441 | 1.414e-19 | 98/98 | 1.414e-19 | 441/441 | 5.726e-20 | 98/98 | 5.726e-20 | 1.000e-13 |
| `stability_A_vs_mpmath40` | 441/441 | 3.732e-11 | 98/98 | 5.974e-11 | 441/441 | 4.279e-10 | 98/98 | 3.526e-10 | 1.000e-7 |
| `precision_wp30_vs_wp40` | 441/441 | 1.896e-18 | 98/98 | 1.994e-18 | 441/441 | 2.234e-16 | 98/98 | 9.958e-17 | 1.000e-15 |
| `precision_wp40_vs_wp60` | 441/441 | 6.042e-28 | 98/98 | 3.533e-28 | 441/441 | 1.861e-26 | 98/98 | 2.161e-26 | 1.000e-20 |

A skálázott hibák ugyanazt a mennyiségenkénti skálát használják, mint a megfelelő összesített ellenőrzés, és csak az előre rögzített elfogadási korlátok érvényesek. A legnagyobb monomonkénti skálázott hiba 3.560e-9 (`stability_A_vs_C`, $s^2\varepsilon_2^2$, komp./szektor blokk), a $10^{-7}$ korlát alatt. Az ellenőrző a tárolt monomonkénti lebegőpontos értékeket az újraszámoltakkal az `inputs/verifier_float_tolerances.json` meglévő csoporttoleranciáival veti össze; ezek a toleranciák nem változtak. Ezek a kapuk azonos szerzőjű belső kontrollok, nem külső független validáció.

## Környezeti futásrekordok az `env_runs/` könyvtárban

Az `env_runs/` minden tesztelt környezethez tartalmazza a `scripts/run_all.py` futásnaplóját a közvetlenül rögzített kilépési kóddal, az ellenőrző által a `DE7_S2E22_RECOMPUTED_JSON` opcionális környezeti változón keresztül kiírt újraszámolt eredmény-JSON-t (ez nem változtatja meg az ellenőrzést), valamint az `env.json` fájlt a Python, NumPy, SymPy és mpmath verziójával és a platformmal. Ezek a rekordok a csomag `env_runs/` nélküli tiszta kicsomagolásából készültek; az `env_runs/` ezután került a csomagba, és a `SHA256SUMS_DE7_s2e22_v1_0` manifest újragenerálva minden fájlt lefed, az `env_runs/` fájljait is. A naplókban esetleg szereplő abszolút ideiglenes útvonalak relatív útvonalra vannak cserélve; ezt az `env_runs/README_env_runs.md` rögzíti.

Mindkét NumPy 1.26.4-es futásban három vegyes-tag összefoglaló maximumhelye (max_scaled_at) eltér a tárolt referenciától: level2_eps2^2_s^1_combined / stability_A_vs_C, level2_eps2^2_s^1_component_or_sector / stability_A_vs_B és level2_eps2^2_s^2_component_or_sector / stability_A_vs_C. Minden rögzített hely a saját eredményén belüli pontos maximumhely. A környezeti futások egy korábbi sorozata mindkét NumPy 1.26.4-es környezetben 1-es kilépési kóddal állt le, mert az ellenőrző megkövetelte, hogy ezek a helymegjelölő sztringek azonosak legyenek. Ezután az ellenőrző úgy módosult, hogy minden helyet a saját soraival ellenőrizzen; a toleranciák és a számított eredmények nem változtak, és mindhárom környezeti futást megismételtük.

## Javítások a v1.0.1-ben (az audit S22-01 és S22-02 megállapítása)

**S22-01, a felszíni azonosság alakja.** Az előre rögzített `inputs/acceptance_criteria_v1_0.json` kritériumfájl `gauss_codazzi_bulk_boundary_no_double_counting` bejegyzése az azonosságot $K\sqrt{|\gamma|} = \partial_\mu(\sqrt{-g}\,n^\mu)/\|\nabla F\|$ alakban írja (osztásos alak). A megvalósítás (`scripts/fields.py`: `GHY_div_jet = div_flux * norm_F`) és a v1.0 dokumentációja a $K\sqrt{|\gamma|} = \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$ alakot használja (szorzásos alak). A kritérium szövegében tehát alakeltérés van. A kritériumfájl az előre rögzített horgony, ezért nem változik; az eltérést az `ERRATUM_S22-01_EN_HU.md` rögzíti. A szorzásos alak a megvalósított, és az itt használt normálások mellett ($n^\mu = \nabla^\mu F/\|\nabla F\|$, $F = r - r_0 - \Delta(\theta)$) a helyes alak: $\sqrt{|\gamma|} = \|\nabla F\|\,\sqrt{-g}$, és a tesztfelszíneken $\|\nabla F\| \ne 1$ (konstans tagja a 0. esetben $3/4$, az 1. esetben $4/5$). A `scripts/check_ghy_density_identity.py`, amelyet a `scripts/run_all.py` az ellenőrző után futtat, ezt általános metrikára vonatkozó független SymPy-levezetéssel (7/7) és 74 pontos jet-kiértékeléssel (74/74) ellenőrzi; ha nem sikerül, a `run_all.py` 1-es kilépési kóddal tér vissza.

**Hatókör.** A tárolt `gauss_codazzi_defect` $= 0$ ellenőrzés ezt az egy azonosságot igazolja az előírt $\xi_2=0$ és $\xi_2=1/4$ tesztfelszíneken, a tárolt rendekig. Az igazolt állítás szűkített hatóköre: GHY nyom/divergencia és sűrűségkonzisztencia; külön térfogati/perem-könyvelés. Az egész Gauss--Codazzi/EH-felbontás és az az állítás, hogy az egész hatásban nincs dupla számolás, NINCS igazolva. A `scripts/compute.py` 73. sora által írt konvenciószöveg és a `gauss_codazzi_defect` kulcs túl tág történeti név, amely csak ezt a GHY-sűrűségazonosságot jelenti. Az ellenőrzés nem ellenőrzi a kritérium szövegében szereplő osztásos alakot. A v1.0.1-hez nem készült új 4D-számítás. A tárolt `results/de7_s2e22.json` a v1.0-hoz képest változatlan, beleértve a v1.0 „zero double counting” konvenciószövegét, amelyet ezzel a szűkített hatókörrel kell olvasni.

**S22-02, hiányzó manifest.** A v1.0-ban az ellenőrző csak akkor futtatta a manifest-ellenőrzést, ha a `SHA256SUMS_...` létezett, így a hiányzó manifestet csendben kihagyta. Most a hiányzó manifest szerkezeti hiba, 1-es kilépési kóddal, amely megelőzi az örökölt G03 2-es kilépési kódját. A `--build-without-manifest` kapcsoló csak a csomag összeállításakor használható, mielőtt a manifest elkészül; csak addig hagyja ki az ellenőrzést, amíg a manifest hiányzik, és a `scripts/run_all.py` nem használja. Az új `missing_manifest` kilépésikód-negatívkontroll átnevezi a manifestet egy ideiglenes másolatban, és 1-es kilépési kódot követel meg.

**A környezeti újrafuttatások eredményei.** Az alábbi értékek az újraszámolt JSON és a tárolt `results/de7_s2e22.json` összevetéséből származnak. A 2-es kilépési kód a várt eredmény: az újraszámítás ellenőrzése sikeres, és az örökölt G03 kapu továbbra is FAIL.

| Python / NumPy | Kilépés | Eredeti | Monomonként | Kontroll | Eltérő értékek | Max. absz. |
|---|---|---|---|---|---|---|
| 3.13.5 / 2.5.4 | 2 | 1002/1002 | 20286/20286 | 26/26 | 0/72344 | 0 |
| 3.12.16 / 1.26.4 | 2 | 1002/1002 | 20286/20286 | 26/26 | 25607/72344 | 1.051e-09 |
| 3.12.3 / 1.26.4 | 2 | 1002/1002 | 20286/20286 | 26/26 | 25607/72344 | 1.051e-09 |

Platform: Linux-6.12.115+-x86_64-with-glibc2.41. Mindhárom környezet a SymPy 1.14.0 és az mpmath 1.3.0 verziót használta. A futások az `env_runs/py3135_np254/`, az `env_runs/py31216_np1264/` és az `env_runs/py3123_np1264/` könyvtárban találhatók.

Maximális abszolút eltérés lebegőpontos csoportonként, az újraszámolt és a tárolt értékek között. A relatív maximumok és a maximumok helyei az egyes környezetek `deviations_by_group.json` fájljában találhatók. A nulla azt jelenti, hogy az adott csoport minden értéke azonos. Az oszlopfejek a Python / NumPy verziókat jelölik.

| Csoport | N | 3.13.5 / 2.5.4 | 3.12.16 / 1.26.4 | 3.12.3 / 1.26.4 | Absz. tolerancia |
|---|---|---|---|---|---|
| `level1_float64` | 956 | 0 | 1.585e-12 | 1.585e-12 | 1.585e-10 |
| `level2_A` | 4404 | 0 | 8.003e-11 | 8.003e-11 | 4.276e-09 |
| `level2_B` | 4376 | 0 | 3.923e-11 | 3.923e-11 | 2.300e-09 |
| `level2_C_EH` | 632 | 0 | 6.441e-10 | 6.441e-10 | 1.954e-08 |
| `level2_C_aether` | 2496 | 0 | 1.713e-11 | 1.713e-11 | 1.713e-09 |
| `level2_C_boundary` | 1248 | 0 | 1.027e-09 | 1.027e-09 | 1.027e-08 |
| `level2_float64_raw` | 784 | 0 | 4.276e-11 | 4.276e-11 | 4.276e-09 |
| `stability_A_B` | 4376 | 0 | 7.894e-11 | 7.894e-11 | 3.728e-09 |
| `stability_A_C_EH` | 632 | 0 | 6.871e-10 | 6.871e-10 | 1.776e-08 |
| `stability_A_C_aether` | 2496 | 0 | 1.640e-11 | 1.640e-11 | 1.640e-09 |
| `stability_A_C_boundary` | 1248 | 0 | 1.051e-09 | 1.051e-09 | 1.051e-08 |
| `stability_A_mpmath40` | 2192 | 0 | 8.003e-11 | 8.003e-11 | 4.276e-09 |
| `mpmath_deviations` | 6576 | 0 | 0 | 0 | 0 |
| `precision_wp30_wp40` | 2192 | 0 | 0 | 0 | 0 |
| `precision_wp40_wp60` | 2192 | 0 | 0 | 0 | 0 |
| `scales` | 17864 | 0 | 0 | 0 | 0 |
| `settings` | 17672 | 0 | 0 | 0 | 0 |
| `inherited_g03` | 8 | 0 | 0 | 0 | 0 |

A megengedett összevetési tolerancia legnagyobb kihasználtsága bármely lebegőpontos értéknél: 3.13.5 / 2.5.4: 0.0000; 3.12.16 / 1.26.4: 0.1000; 3.12.3 / 1.26.4: 0.1000. A toleranciák ezek után a futások után nem változtak.

**A környezeti futások és ennek az archívumnak a kapcsolata.** Az `env_runs/` rekordjai ennek a csomagnak az `env_runs/` nélküli tiszta kicsomagolásaiból készültek, még azelőtt, hogy a dokumentációba bekerültek volna a környezeti eredmények. Ezt követően hozzáadtuk az `env_runs/` könyvtárat, és a következő korábban is meglévő fájlok változtak: `README_EN.md`, `README_HU.md`, `TAL_R02a_DE7_s2e22_v1_0_1_EN.pdf`, `TAL_R02a_DE7_s2e22_v1_0_1_HU.pdf`, valamint a `SHA256SUMS_DE7_s2e22_v1_0_1` manifest. A korábban is meglévő fájlok közül csak a dokumentáció és a manifest tér el. A `scripts/`, az `inputs/` és a `results/` minden fájljának, valamint a `requirements.txt` és a `LICENSE_CC_BY_NC_4_0.txt` fájlnak ugyanaz az SHA-256 értéke, mint a környezeti futásokhoz használt archívumban. A mellékelt futásnaplókban az abszolút útvonalakat, ahol előfordultak, relatív útvonalakra cseréltük; lásd `env_runs/README_env_runs.md`.

## Kilépési kódok és a figyelmeztetések kezelése

| Kód | Jelentés |
|---|---|
| 0 | A reprodukció rendben, és a G03 PASS (ez a csomag nem éri el). |
| 1 | Futási, szerkezeti, manifest-, kritérium-hash- vagy tolerancianapló-hiba, sikertelen negatív kontroll, számítási hiba vagy az ellenőrző váratlan hibája. |
| 2 | A reprodukció rendben, de az örökölt G03 FAIL. |
| 3 | Eredmény-összevetési hiba: egy tárolt és egy újraszámolt érték az összevetési tolerancián túl eltér, nem véges lebegőpontos érték, vagy típus-, kulcs- vagy értékeltérés. |

**Elsőbbség.** A `scripts/run_all.py` és a `scripts/verify_results.py` ezeket a kódokat használja. A szerkezeti hiba elsőbbséget élvez az összevetési hibával szemben, és mindkettő elsőbbséget élvez a G03 állapottal szemben. Az összevetési hiba ezért 3-as, a szerkezeti hiba 1-es kódot ad, és egyiket sem takarhatja el a 2-es kilépési kód. A nem véges tárolt vagy újraszámolt lebegőpontos érték összevetési hiba (3-as kilépési kód). A `scripts/compute.py` kilépési kódjának egyeznie kell az újraszámolt G03 állapottal; ellenkező esetben az ellenőrző 1-gyel tér vissza.

**Kilépésikód-negatívkontrollok.** Hat kilépésikód-kontroll ideiglenes másolatokban futtatja a tényleges ellenőrző parancsot, az újraszámolt eredményt használva a számítás kimeneteként, és újragenerálja az ideiglenes manifestet, hogy csak a szándékos hibát vizsgálja. A módosítatlan ideiglenes másolatnak 2-vel kell kilépnie. Az összevetési tolerancia háromszorosával módosított, de az eredeti elfogadási korlátokon belül maradó tárolt lebegőpontos értéknek 3-as kódot kell eredményeznie. A tárolt NaN, $+\infty$ és $-\infty$ értékek mindegyikének 3-as kódot kell adnia. Az 1-es kóddal szimulált számítási hibának is 1-et kell eredményeznie. A `missing_manifest` kontroll átnevezi a manifestet egy egyébként módosítatlan ideiglenes másolatban; a manifesttel rendelkező másolatnak 2-vel, a manifest nélküli másolatnak 1-gyel kell kilépnie, és jeleznie kell a hiányzó manifestet. További próbák minden lebegőpontos csoportot és mindkét feltételezett G03 állapotot vizsgálnak. Az eredeti 10 tároltadat-mutációval és 10 futó numerikus befecskendezéssel együtt ez 26 negatív kontroll.

**Futásidejű figyelmeztetések.** A korábbi futásban az osztásnál, a kivonásnál és a Fourier-normálásnál jelentkező figyelmeztetések kizárólag a szándékos túlcsordulási és végtelenérték-befecskendezések során jelentek meg. Ezeket a figyelmeztetéseket most minden befecskendezés saját környezetében, `np.errstate` használatával rögzítjük, és a befecskendezést megnevező megjegyzésként jelentjük. A normál számítás a főfolyamatában minden figyelmeztetést rögzít, és 1-gyel tér vissza, ha bármelyik előfordul; a helyreállított numerikus ágaknak szintén figyelmeztetés nélkül kell futniuk.

