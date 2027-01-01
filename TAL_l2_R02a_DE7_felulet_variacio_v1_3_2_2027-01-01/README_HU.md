© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

# TAL R02a — DE7 felületi variáció és illesztési feltételek $O(v^6, s^2, \varepsilon_2^2)$ rendig (v1.3.2)

- **Egyedüli szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **Dátum:** 2027-01-01
- **Verzió:** v1.3.2 (a v1.3.1 új, elkülönített, kizárólag dokumentációs javított példánya; a v1.3.1 változatlan marad, Zenodo `10.5281/zenodo.25875846` (Zenodo-verzió: v62), ZIP SHA-256 `5078a47e57417caa8dfb21a834886a0a045fa407c6db9dbd0b0877fad62daad7`; a v1.3.1 a v1.3 külön javított példánya, szűk állításerősségi és dokumentációs javításokkal a szerző v1.3 auditjának DE7-C01, DE7-C02 és DE7-C03 megállapításaihoz; új számítás nélkül; a v1.3 változatlan marad, ZIP SHA-256 `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8`; a v1.2 változatlan marad, Zenodo `10.5281/zenodo.25874320`, ZIP SHA-256 `66b570cf16b26c383135b576f59da012e971353de17877b6b686287d3a15c132`; a v1.1 változatlan marad, ZIP SHA-256 `2f27d55f5668ec61823442bf6622e1b55d18f3253f83dcb153aa52c0fceefa0e`; a v1.0 változatlan marad, Zenodo `10.5281/zenodo.25871771`, ZIP SHA-256 `478f26db776c82a8c7eabe03018c7744bb1b83e1c227fe45acfb0c19f965bd71`)
- **Típus:** Report / Technical note (nem lektorált)
- **Licenc:** CC BY-NC 4.0 International (maga a licenc a ZIP-archívumon belül van: a `LICENSE_CC_BY_NC_4_0.txt` fájlban, mindkét PDF 1. oldalán és minden oldal láblécében, valamint mindkét README tetején; kizárólag a másolható metaadat-szövegfájl marad a ZIP-en kívül)
- **MI-közreműködési nyilatkozat:** A Time Attraction Law (TAL) keretrendszer, minden fizikai ágválasztás és szerzői előírás egyedüli szerzője Szabolcsi Dávid. Egy MI-asszisztens (Grok Bot) a szimbolikus algebrai ellenőrző szkriptek (SymPy és egzakt racionális 5-jet aritmetika), a LaTeX-szedés és a csomagintegritás-ellenőrzés terén működött közre, szigorú ágválasztás-tilalom mellett.

## Hatókör és hitelességi jelzés

- Kizárólag analitikus és szimbolikus (SymPy + egzakt racionális 5-jet) levezetés a rögzített TAL-akcióra (Einstein–Hilbert + GHY + Einstein–éter + skalár + algebrai diszformális Brown-folyadék) a $\Sigma: r = R + \varepsilon_2 \xi_2 P_2(\cos\theta)$ felületen $O(v^6, s^2, \varepsilon_2^2)$ rendig.
- **Nem** történik csillagszámítás, EOS-rács, GW-illesztés, fizikai ágválasztás, rangsorolás, ajánlás vagy új $D$-szám bevezetése.
- **Hitelességi korlát:** A 160/160 belső ellenőrzés (8 döntési leltár, 35 kovariáns/perem, 83 ansatz, 26 zártsági számbavétel és CAS-rang, 8 matematikai/szerkezeti negatív kontroll) és az 5/5 CLI negatív kontroll **azonos szerzői belső kontroll**, nem külső független validáció.
- **Örökölt `G03` kapu:** Továbbra is **FAIL** (`0.0006336400706937403 > 1e-8`, érintetlen; külön párhuzamos numerikus szálon kezelve). Ezért kizárólag a történeti, eredeti v1.3 csomagban a `scripts/run_all.py` a hibátlan lefutáskor **2**-es kilépési kóddal zár.

## v1.3.2 dokumentációs javítás — a futtatási parancs és a kilépési kódok az eredeti v1.3 csomagra szűkítve

A v1.3.2 a v1.3.1 (Zenodo: `10.5281/zenodo.25875846`, Zenodo-verzió: v62) új, elkülönített, kizárólag dokumentációs javított példánya. A szerző a v1.3.1-ben a DE7-C01, DE7-C02 és DE7-C03 javításokat elfogadta; ezek itt megmaradnak. Csak a futtatási dokumentáció javult: a `scripts/verify_results.py` 23. sora megtartja a `MANIFEST_NAME = "SHA256SUMS_DE7_felulet_variacio_v1_3"` értéket; ez a történeti manifest nincs ebben az archívumban. Nincs kódmódosítás, a régi manifest nem került vissza, nincs megkerülés és nincs újrafuttatás. Minden tudományos szkript, input és tárolt eredmény SHA-256 szerint bájtra azonos a v1.3-mal és a v1.3.1-gyel. Részletek: `ERRATUM_v1_3_2_EN_HU.md`.

## v1.3.1 állításerősségi és dokumentációs javítás (DE7-C01, DE7-C02, DE7-C03)

A v1.3.1 a v1.3 új, elkülönített javított példánya, amely a szerző 2027-01-01-i utasítására **kizárólag szűk állításerősségi és dokumentációs javításként** készült. **Új számítás nem** futott: nem futott CAS, solver, ODE/BVP vagy levezetés, és a `scripts/run_all.py` sem futott újra a v1.3.1-hez. Minden tudományos szkript, input és tárolt eredmény SHA-256 szerint bájtra azonos a v1.3-mal. A változatlan kódon belüli verziószövegek (például `"version": "1.3"`) szándékosan a v1.3 szerintiek maradtak. Részletek: `ERRATUM_v1_3_1_EN_HU.md`; az állítások a `results/claim_scope_v1_3_1.json` fájlban is szerepelnek (csak állítások, számított eredmény nélkül).

- **DE7-C01 — $l=2$.** A v1.3 új $l=2$ rangrésze (`l2_conditional_nonclosure`, `scripts/closure_rank_analysis.py`, 315–350. sor) **generikus lineáris szemléltető modell** címkét kap. Nem fizikailag levezetett GR-részhatáreset vagy GR-határeset, és a v1.3 azon megfogalmazása, hogy egy fizikai GR-részhatáreset rangja 5, visszavonva. Az $E_1..E_6$ rendszer az $(a_m, a_\phi, k_2, k_{\phi 2}, \xi_2)$ változókon kézzel definiált; az $E_2 = \alpha_K E_1 + \beta_K E_3$ függés definíció szerint áll fenn, és nincs GR-mezőegyenletekből származó levezetés. Ezen a modellen belül is a generikus 5-ös ranghoz szükséges a $c_P(h_\xi - 1) + g_\xi \neq 0$ feltétel. A szerző auditja algebrai példát ad a formális mátrixon: $\alpha_K=\beta_K=c_P=1$, $h_\xi=2$, $g_\xi=-1$ mellett a rang 4, az $E_6$ megtartásával is, mert $E_6 = E_3 - 2E_1$. Ez nem fizikai GR- vagy TAL-ellenpélda. A két $l=2$ `true` jelző csak a definiált rendszer belső generikus rangellenőrzése. A csatolt TAL $l=2$ sora záratlansági térkép marad; az FV01-R1 visszavonás megmarad (5 felsorolt paraméter, 6 felsorolt reláció, `independent_conditions = null`, a nettó mérleg nem megállapított, nem $5-6=-1$); a $\xi_2$ egyenlet megmarad; az `UNC-SHAPE-TAL` nyitott.
- **DE7-C02 — G2.** A G2-n **legalább egy gauge-nullirány** van, $(0,0,0,0,1,1)^T$; a nulltér **pontosan egydimenziós csak akkor, ha $\det W \neq 0$** ($\operatorname{rank} W = 4$), és $\dim\ker J_{G2} = 5 - \operatorname{rank} W$. A G1/G2/G3 pontos 5/5/6 rangjai generikusak, $\det W \neq 0$ mellett érvényesek. A fizikai $W$ nincs kiszámítva.
- **DE7-C03 — helyi és globális rang.** A v1.3 PDF 5. oldalának „Egyetlen rendben sem bizonyított a Jacobi-rang” mondata helyére ez kerül: „Fizikai csillagon a globális belövési/Wronski-Jacobi rang nincs bizonyítva.” A tárolt `summary.jacobian_rank_proved_at_any_order = false` jelző változatlan marad, és kizárólag a globális belövési/Wronski-rangra vonatkozik; nem mond ellent a bizonyított helyi rangoknak (NEW-R1 helyi 5/4, NEW-R2 helyi 6). Az $l=3$ táblázat bal oldali ODE-cellája most a feltételes G1/G2/G3 bontást követi: 12 bulk állandó; a G1-en 4 belső + 3 külső végpontfeltétel, így $12-4-3=5$ ismeretlen, ahol a $\chi$ shift-gauge-ot az $A_3(0)=0$ egyszer rögzíti a 4 belső feltételen belül, és nem kerül másodszor levonásra; a G2-n és a G3-on egyenként 6 ismeretlen. Az „ezek a sorok változatlanok” történeti mondat a történeti v1.2-re korlátozódik.
- **Megőrizve.** NEW-R1 helyi szizígia és helyi 5/4 rang a megadott ugrásváltozókon (nem globális belövési rang); NEW-R2 hat helyi reláció, helyi rang 6 és $[A_3']$ redundanciája a háttér/forrás/nemdegeneráltság hatókörén belül; korábbi elfogadások: Israel v1.2, S22-01/02, G03-D01/02, FV02/FV03/`6. A DE6/DE7 részleges marad; a $\sigma_A^{(3)}$ nyitott. Minden ellenőrzés azonos szerzői belső ellenőrzés, nem független validáció.

### Az alábbi v1.3 táblázat v1.3.1 szerinti olvasata

| Rend / szektor | v1.3.1 olvasat |
|---|---|
| $O(v^3)$, $l=3$ 1. szint (**NEW-R2**) | G2 (szabad $\chi$): 6 vs 6, rang $\le 5$; legalább egy gauge-nullirány $(0,0,0,0,1,1)^T$; a nulltér pontosan egydimenziós csak $\det W \neq 0$ esetén ($\operatorname{rank} W = 4$); $\dim\ker J_{G2} = 5 - \operatorname{rank} W$. A G1/G2/G3 pontos 5/5/6 rangjai generikusak $\det W \neq 0$ mellett; a fizikai $W$ nincs kiszámítva. |
| $O(\varepsilon_2^1)$, $l=2$ árapály | Kézzel definiált generikus lineáris szemléltető modell; generikus rang 5 csak akkor, ha $c_P(h_\xi-1)+g_\xi \neq 0$ (és a deklarált együtthatók nemzérusak). Nem fizikailag levezetett GR-részhatáreset. Csatolt TAL: záratlansági térkép, `independent_conditions = null`, a nettó mérleg nem megállapított. |

## v1.3 tisztázás — NEW-R1 ($O(v^0)$), NEW-R2 ($O(v^3)$, $l=3$) és feltételes $l=2$

Az azonosságok, algebrai függőségek és számlálási hibák szimbolikusan bizonyítottak a `scripts/closure_rank_analysis.py` fájlban két eltérő belső levezetési úton és negatív kontrollokkal (azonos szerzői belső szimbolikus kontrollok, nem numerikus vagy külső validáció). Ahol a nettó mérleg nyitott szerzői döntésektől (`D1`–`D8`, `KA-1`, `KA-2`, `D5/SURF-SRC`, `SURF-BROWN`, `SURF-XI2`, `D6`) függ, minden ág feltételesen, explicit háromkategóriás `(a)/(b)/(c)` besorolással szerepel; fizikai ágválasztás nincs.

| Rend / szektor | Egzakt helyi CAS-rang és fő azonosság | Feltételes nettó mérleg / státusz |
|---|---|---|
| $O(v^0)$ stat. gömbsz. (**NEW-R1**) | 6 felsorolt reláció $\{R_1..R_6\}$; egzakt lineáris szizígia $[C_{\text{rad}}]=0$-n **mind** $S_{ab}=0$, **mind** $S_{ab}\neq 0$ esetén ($c_{14}\neq 2$) $\Rightarrow$ **helyi rang 5** (gauge-hányadosítva 4; $6-5=5-4=1$). | S1 ($S_{ab}=0$): $6-5=1$; S2a (előírt héj): $6-5=1$; S2b (szabad $\sigma_s,p_s$): $8-5=3$; S2c (független $dP=0$): bővített rang 6 (inkonzisztens, ha $\overline{K^{ab}}S_{ab}\neq\overline{d_n\phi}\sigma_\phi$). Globális belövési rang és `G03 FAIL` nyitott. |
| $O(v^3)$, $l=3$ 1. szint (**NEW-R2**) | Explicit 6 helyi egyenlet: $C_1..C_3$ ($[w_3],[b_3],[A_3]=0$) + $F_1..F_3$ ($[\Pi_{w_3}],[\Pi_{b_3}],[C_3^{(6)}]$), **helyi rang 6**. $[A_3']$ algebrailag redundáns (egzakt $d$-kiesés). 12 bulk állandó ($n=1$). | G1 ($A_3(0)=0, C_0=C_1=0$): 5 ismeretlen vs 6 egyenlet, rang $\le 5$, zérus `E4` sor (S1-en $0=0$; S2-n inkonzisztens D2/2C nélkül); G2 (szabad $\chi$): 6 vs 6, rang $\le 5$, legalább egy gauge-nullirány (a nulltér pontosan egydimenziós csak $\det W \neq 0$ esetén; lásd fent a v1.3.1 szakaszt); G3 (szabad $C_1$): 6 vs 6, rang $\le 6$. $\det\mathcal{W}_{l=3}\neq 0$ nyitott (`D8`). |
| $O(\varepsilon_2^1)$, $l=2$ árapály | 5 felsorolt szabad paraméter; 6 felsorolt reláció ($\xi_2$ egyenlet megtartva; `UNC-SHAPE-TAL` nyitott). Kézzel definiált generikus lineáris szemléltető modell (nem fizikailag levezetett GR-részhatáreset): generikus rangja 5 csak akkor, ha $c_P(h_\xi-1)+g_\xi \neq 0$; a $\xi_2$ egyenlet elhagyása a generikus rangot 4-re csökkenti (lásd fent a v1.3.1 szakaszt). | **ZÁRATLANSÁGI TÉRKÉP** csatolt TAL-ban: `independent_conditions = null`, nettó mérleg **nem megállapított**. |

A `(a)/(b)/(c)` listák és negatív kontrollok részletei az `ERRATUM_v1_3_EN_HU.md` fájlban találhatók.

## Történeti v1.2 javítás — FV01-R1: az l=2 sor

A v1.1 l=2 egyensúlyállítása a szerző 2. útválasztása szerint visszavonva.

| Rend / szektor | Felsorolt számbavétel | Státusz |
|---|---|---|
| $O(v^0, \varepsilon_2^1, s^0)$, $l=2$ | A jelen formális paraméterezésben 5 felsorolt szabad paraméter és 6 felsorolt illesztési/felülethelyzet-reláció szerepel: 2 indukáltmetrika-folytonossági reláció, 1 tangenciális külsőgörbület–éter ugrás, 2 skalárérték-/skalárfluxus-reláció és 1 felülethelyzet-/nyomásegyenlet a xi2-re. Az egyenletek függetlensége, az esetleges helyettesítés és a Jacobi-rang nem bizonyított; a független feltételek száma ismeretlen. Ezért az l=2 nettó feltételmérleg nem megállapított. Ez a sor záratlansági térkép, nem lezárási bizonyítás. | `listed_relations` = 6; `independent_conditions` = null (ismeretlen); a nettó mérleg nem megállapított |

Az FV02, az FV03 és a §6 javításai a v1.1 auditban elfogadott módon lezárva maradnak. A többi rend sorait áttekintettük. Az $O(v^0)$ (NEW-R1) és az $O(v^3)$ (NEW-R2) külön új megállapításait az `ERRATUM_v1_2_EN_HU.md` tartalmazza; ezek a sorok változatlanok — ez a megállapítás kizárólag a történeti v1.2 állapotra vonatkozik, nem a v1.3 NEW-R1/NEW-R2 tisztázására és nem a v1.3.1-re.

## A v1.1 javításainak történeti összefoglalása (FV01–FV03 és §6)

1. **FV01 (Brown-/mozgóperem-szektor, GR-normálegyenlet, zártsági számbavétel):**
   - Levezetve és szimbolikusan ellenőrizve a Brown-potenciálok IBP-divergenciája $\partial_\mu\{J^\mu(\delta\varphi_B + s\,\delta\theta_B + \beta_A\,\delta\alpha^A)\}$, a kétoldali peremtag $-\int_\Sigma \sqrt{|\gamma|}\,[j_n(\delta\varphi_B + s\,\delta\theta_B + \beta_A\,\delta\alpha^A)]$, a $\det\tilde{g}/\det g = e^{-2a\phi}$ determinánsarány, valamint az on-shell $\mathcal{L}_{\text{Brown}} = \sqrt{-\tilde{g}}\,\tilde{P}$ (a bulk $J^\mu$-EOM használatának jelölésével).
   - Levezetve a mozgóperem-alakvariáció $\delta\ell = n_\mu\delta x^\mu$ a $\Delta\psi = \delta\psi + \delta\ell\,n^\nu\partial_\nu\psi$ összefüggéssel: GR-ben $-[T_{nn}^{\text{fluid}}]$ adódik, és a bulk Hamilton-kényszerrel ($G_{nn} = 8\pi G_s T_{nn}$, $[\gamma_{ab}]=0 \Rightarrow [R^{(3)}]=0$) kiadódik a $\bar{K}^{ab}S_{ab}=[T_{nn}]$ és héjmentes át nem eresztő esetben a $[P]=0$ feltétel; diszformális TAL-ban a Brown-tag $-[e^{-a\phi}(\tilde{P}+(\tilde{\rho}+\tilde{P})(n_\mu\tilde{U}^\mu)(n^\nu\tilde{U}_\nu))]$, amely $j_n=0$ esetén $-[e^{-a\phi}\tilde{P}]$-re egyszerűsödik. A csatolt nemlineáris TAL alakváltozási egyenlet `c_still_unclarified` (`UNC-SHAPE-TAL`) marad.
   - Négy megengedhető Brown variációs osztály (B1 át nem eresztő $j_n^\pm=0$, B2 rögzített potenciálok, B3 folytonos potenciálok / fluxusfolytonosság, B4 Brown felületi akció) rögzítve a sorszámozatlan `SURF-BROWN` (`b_requires_author_choice`) tétel alatt, választás és rangsorolás nélkül.
   - A két korábbi geometriai próba a tényleges tartalma szerint átnevezve (`gr_israel_algebraic_identity_jump_Lgrav_eq_Kbar_dot_S`, `gr_continuous_K_implies_jump_Lgrav_zero`), és bővítve a `gr_hamiltonian_constraint_links_jump_Lgrav_to_jump_Tnn` ellenőrzéssel.
   - A `closure_analysis.py` rendenkénti feltételes ODE-állandó-, regularitás-, aszimptotika-, gauge- és illesztési számbavétellel bővítve, becsületesen záratlansági térképként megjelölve (a Jacobi-rang a szerzői döntések előtt nincs bizonyítva).
2. **FV02 (Állításerősség, `UNC-AE-GNA` és őszinte osztálykorlátok):**
   - **FV02-A:** A tautologikus `two_way_J_exact` helyére valóban eltérő 2. módszer (`two_way_J_component_EL_exact`) került, amely a $\Pi^{(k)\lambda}{}_\mu = \partial K_{\text{ae}}^{(k)}/\partial(\partial_\lambda u^\mu)$ komponensszintű Euler–Lagrange-deriváltat közvetlenül az $I_1..I_4$ kvadratikus skalárinvariánsokból számítja a `J_ul` használata nélkül.
   - **FV02-B (`UNC-AE-GNA`):** Bizonyítva az egzakt, nemperturbatív 4D azonosság: $n_\rho B_{\text{ae,eff}}^{n\rho\sigma} = -(n\cdot u)(P_\perp J^n)^\sigma$ (szimbolikusan tetszőleges 16-komponensű $J^{\alpha\beta}, u^\alpha, n_\alpha$-ra és mind a 14 DE7-ansatz profilon ellenőrizve). A statikus gömbszimmetrikus háttér körüli egzakt vezető rendek: $B_{\text{ae,eff}}^{n\,nn}$ és $B_{\text{ae,eff}}^{n\,n\theta}$ legkorábban $O(v^2)$, $B_{\text{ae,eff}}^{n\,nt}$ legkorábban $O(v^3)$, $B_{\text{ae,eff}}^{n\,n\phi}=0$, és **$O(v^1)$ rendben mindegyik azonosan zérus** (a v1.0 „már $O(v^1)$” állítása javítva). Folytonos $n\cdot u$ és forrásmentes éterfluxus ($[(P_\perp J^n)_\mu]=0$) mellett mindkét ugrás minden rendben azonosan zérus — **nem keletkezik új független illesztési feltétel**. Az `UNC-AE-GNA` átminősítve `c_still_unclarified` $\to$ `a_follows_from_action` kategóriába (a forrás-/ellenterm-/gauge-választások a `D3`, `D5`, `SURF-SRC`, `SURF-DATA` tételekben maradnak).
   - **FV02-C:** Az osztálykorlátok minden kódban, JSON-ban, README-ben és PDF-ben pontosítva: rögzített bázisú kétkoordinátás $(r,\theta)$ blokk-ADM metrika két shiftkomponenssel; rögzített nemdiagonális racionális $(g,u)$ minta szimbolikus deriváltakkal és szimbolikus $c_1..c_4$-gyel; 14 konkrét off-shell DE7 tesztprofil rögzített felületi jet-pontban; 2. szintű Israel v1.2 összevetés $\varepsilon_2$-fok $\le 1$ (`_enc_l2_e1`) közös részre szűkítve; statikus gömbszimmetrikus $B_{\text{eff}}^{tt}$ együttható átnevezve `static_sph_B_eff_tt_c14_coeff_consistency` névre.
   - A fennmaradó `UNC-*` függőségek pontosítva (`UNC-REF-K0` $\leftarrow$ D4; `UNC-C1-NEQ-0` $\leftarrow$ D5 / $l=1$; `UNC-L2-BREM` $\leftarrow$ KA-2 2. szint / K9; `UNC-M5D-A` **nem** csillagszámítás előtti előfeltétel).
3. **FV03 (Kritériumkontroll, szűkített `--build-skip-manifest` és nyers futásnaplók):**
   - A `neg_12_corrupted_criteria_hash_hits_prefix_branch_exits_1` kontroll a saját ideiglenes példányában frissíti a manifest-sort, így a manifest-őr érvényesen átmegy, és konkrétan a `"manifest OK"` + `"criteria hash mismatch"` hibaágat ellenőrzi.
   - A `--build-skip-manifest` csak akkor hagyja ki a manifest-ellenőrzést, ha a kapcsoló meg van adva **és** a manifest fájl még nem létezik; létező manifestet mindig ellenőriz (ezt a `neg_11_build_skip_manifest_enforced_when_manifest_exists` kontroll igazolja). A `run_all.py` soha nem adja át a kapcsolót.
   - Hozzáadva az `env_runs/` könyvtár a három Python-környezet nyers futásnaplóival és környezeti exportjaival.
4. **§6 (Kisebb dokumentációs javítások):**
   - A statikus gömbszimmetrikus normalizálási megjegyzés semlegesen átfogalmazva a rögzített alapkapu $c_{14}=c_1+c_4$ normalizálásával való összhangra, külső hivatkozás nélkül.
   - Az `UNC-M5D-A` PDF-forráscella „M5-d nyitott / nem indult” szövegre javítva.

## Futásnaplók

A történeti v1.1 és v1.2 naplók változatlanul az `env_runs/historical_v1_1/` és az `env_runs/historical_v1_2/` mappákban találhatók. A v1.3 nyers futásnaplók az **átadott v1.3 ZIP tiszta kibontásából** készültek, és a `TAL_l2_R02a_DE7_felulet_variacio_v1_3_delivered_env_runs_2027-01-01.zip` kísérő archívumban kerültek átadásra (SHA-256 `cdc8456f06b199d4e1d6238cb39b897c8df0e91af4bb7d84710742d2cf451ae1`), amely az eredeti átadott fő v1.3 ZIP SHA-256 értékét, a `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8` értéket nevezi meg. Ezek a naplók ehhez az eredeti v1.3 ZIP-hash-hez kötöttek, és **kizárólag a v1.3 bizonyítékai**; **nem** bizonyítják, hogy a v1.3.1 lefutott, és nem készültek újra. **A v1.3.1 nem futott újra**; kódja, inputjai és tárolt eredményei SHA-256 szerint bájtra azonosak a v1.3-mal. A naplók kizárólag szimbolikus/egzakt ellenőrzéseket és negatív kontrollokat rögzítenek; nem jelentenek semmilyen numerikus validációt. Kizárólag a történeti, eredeti v1.3 csomagban a 2-es kilépési kód azt jelenti, hogy minden ellenőrzés sikeres, és az örökölt `G03` FAIL. **A v1.3.2 nem futott újra**; a korábbi naplók nem bizonyítják, hogy a v1.3.2 lefutott.

## Futtatás tiszta kibontásból

A kód a változatlan v1.3 kód. Az alábbi futtatási parancs **kizárólag a történeti, eredeti v1.3 csomagra** vonatkozik, annak tiszta kibontásából futtatva:

```bash
python3 scripts/run_all.py
```

Kilépési kódok kizárólag a történeti, eredeti v1.3 csomaghoz: `0` (minden rendben és G03 PASS — nem várt), `1` (szerkezeti/futási/manifest/kritérium/kontroll-hiba), `2` (minden rendben és örökölt G03 FAIL — **várt**), `3` (újraszámolt eredmény eltér a tárolt JSON-tól, G03 előtt ellenőrizve).

A befagyasztott futtató a v1.3 manifestnevét tartja meg. A kizárólag dokumentációs v1.3.x példányok (v1.3.1, v1.3.2) nem tartalmazzák ezt a történeti manifestet, ezért a változatlan futtató itt nem futtatható közvetlenül újra; sikeres importok esetén a manifestellenőrzés az újraszámítás előtt 1-es kilépési kóddal állna meg. A v1.3 futtatási parancsa és várt 2-es kilépési kódja az eredeti v1.3 csomagra vonatkozik. E javított példány integritása a `sha256sum -c SHA256SUMS_DE7_felulet_variacio_v1_3_2` paranccsal ellenőrizhető.

## Az archívum fájllistája

- `CHANGELOG_EN_HU.md`
- `ERRATUM_v1_2_EN_HU.md`
- `ERRATUM_v1_3_EN_HU.md`
- `ERRATUM_v1_3_1_EN_HU.md`
- `ERRATUM_v1_3_2_EN_HU.md`
- `LICENSE_CC_BY_NC_4_0.txt`
- `README_EN.md`
- `README_HU.md`
- `SHA256SUMS_DE7_felulet_variacio_v1_3_2`
- `TAL_R02a_DE7_Felulet_Variacio_v1_3_2_EN.pdf`
- `TAL_R02a_DE7_Felulet_Variacio_v1_3_2_HU.pdf`
- `env_runs/README_EN_HU.md`
- `env_runs/historical_v1_1/env_py31216_np1264.json`
- `env_runs/historical_v1_1/env_py3123_np1264.json`
- `env_runs/historical_v1_1/env_py313_np254.json`
- `env_runs/historical_v1_1/env_runs_summary.json`
- `env_runs/historical_v1_1/run_py31216_np1264.log`
- `env_runs/historical_v1_1/run_py3123_np1264.log`
- `env_runs/historical_v1_1/run_py313_np254.log`
- `env_runs/historical_v1_2/env_runs_summary_v1_2.json`
- `env_runs/historical_v1_2/env_v1_2_py31216_np1264.json`
- `env_runs/historical_v1_2/env_v1_2_py3123_np1264.json`
- `env_runs/historical_v1_2/env_v1_2_py313_np254.json`
- `env_runs/historical_v1_2/run_v1_2_py31216_np1264.log`
- `env_runs/historical_v1_2/run_v1_2_py3123_np1264.log`
- `env_runs/historical_v1_2/run_v1_2_py313_np254.log`
- `inputs/acceptance_criteria_prefix_log.txt`
- `inputs/acceptance_criteria_prefix_log_historical_v1_1.txt`
- `inputs/acceptance_criteria_prefix_log_historical_v1_2.txt`
- `inputs/acceptance_criteria_v1_1.json`
- `inputs/acceptance_criteria_v1_2.json`
- `inputs/acceptance_criteria_v1_3.json`
- `inputs/israel_v1_2_reference_summary.json`
- `inputs/m5d_reference_star_v1_1.json`
- `requirements.txt`
- `results/claim_scope_v1_3_1.json`
- `results/de7_felulet_variacio.json`
- `scripts/ansatz_verification.py`
- `scripts/closure_analysis.py`
- `scripts/closure_rank_analysis.py`
- `scripts/compute.py`
- `scripts/covariant_variation.py`
- `scripts/decision_inventory.py`
- `scripts/jets5.py`
- `scripts/negative_controls.py`
- `scripts/run_all.py`
- `scripts/surface_fields.py`
- `scripts/verify_results.py`
