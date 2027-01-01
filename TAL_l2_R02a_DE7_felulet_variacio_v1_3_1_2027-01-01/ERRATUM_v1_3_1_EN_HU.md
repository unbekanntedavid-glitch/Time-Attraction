© 2026 David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · License / Licenc: CC BY-NC 4.0 International — Commercial use only with the author's permission / Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

# ERRATUM v1.3.1 — TAL R02a DE7 surface variation / felületi variáció

## English

v1.3.1 (2027-01-01) is a new, separate corrected copy of v1.3. The delivered v1.3 archive stays unchanged (main ZIP `TAL_l2_R02a_DE7_felulet_variacio_v1_3_2027-01-01.zip`, SHA-256 `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8`), as do v1.2 (Zenodo `10.5281/zenodo.25874320`), v1.1 and v1.0 (Zenodo `10.5281/zenodo.25871771`).

**Basis:** the owner's targeted audit of v1.3 (`TAL_R02a_DE7_felulet_variacio_v1_3_celzott_audit_HU.md`, SHA-256 `f14c412005fff5c37ac116a1f92b198080c5ba7f464c624056bd250fdcfeec8c`; joint JSON `TAL_R02a_G03_SC_jelolt_v1_0_DE7_v1_3_audit.json`, SHA-256 `741783a0ca2834170daaaafe46c8e04b2d35d6a6d9f68b461f02fd54885b5ea0`), findings **DE7-C01** (§5), **DE7-C02** (§4) and **DE7-C03** (§6). The owner instructed on 2027-01-01 to prepare this copy as a narrow claim-strength and documentation correction only, without new computation.

**Scope of this copy:** no new computation. No CAS, solver, ODE/BVP or derivation was run, and `scripts/run_all.py` was not re-run for v1.3.1. All scientific scripts, inputs and stored results are byte-identical to v1.3 (SHA-256 comparison listed in §6). The corrections are statements in this erratum, in the new EN/HU PDFs, in both READMEs, in `CHANGELOG_EN_HU.md` and in `results/claim_scope_v1_3_1.json`. The claim-scope JSON records the relabelling and the conditions as statements; it contains no computed result. No physical branch is chosen, ranked or recommended.

### 1. DE7-C01 — the v1.3 $l=2$ rank part is a generic linear illustrative model

- **Relabelling.** The new v1.3 $l=2$ rank part (`l2_conditional_nonclosure`, `scripts/closure_rank_analysis.py`, lines 315–350) is relabelled everywhere in the v1.3.1 documentation as a **generic linear illustrative model**. It is no longer described as a physically derived GR sub-limit or GR limiting case. The v1.3 wording that a physical GR continuous-background sub-limit has rank 5 is **withdrawn**.
- **Hand-defined system.** The system is defined by hand on the five parameters $(a_m, a_\phi, k_2, k_{\phi 2}, \xi_2)$:
  $E_1 = k_2 - a_m$; $E_3 = h_\xi k_2 - a_m - g_\xi \xi_2$; $E_2 = \alpha_K E_1 + \beta_K E_3$; $E_4 = k_{\phi 2} - a_\phi$; $E_5 = 2k_{\phi 2} + a_\phi$; $E_6 = c_P \xi_2 + a_m$.
  The dependence of $E_2$ on $E_1$ and $E_3$ holds **by definition**. There is **no derivation from the GR field equations** showing that the regular interior and exterior solutions and the surface fields of an actual GR background give exactly this map. The "GR" labels in the unchanged v1.3 code and stored results are historical identifiers, not a physical derivation.
- **Missing nondegeneracy condition.** Even inside this illustrative model, the generic rank 5 requires, in addition to the declared nonzero coefficients $\alpha_K, \beta_K, g_\xi, h_\xi, c_P \neq 0$, the condition
  $$c_P(h_\xi - 1) + g_\xi \neq 0.$$
- **Audit example.** The owner's audit gives an algebraic example on the formal matrix: with $\alpha_K = \beta_K = c_P = 1$, $h_\xi = 2$, $g_\xi = -1$, every declared symbol is nonzero, yet the rank is **4 even with $E_6$ retained**, because $E_6 = E_3 - 2E_1$ and the vector $(1, 0, 1, 0, -1)$ lies in the null space. This is an algebraic example on the formal matrix, attributed to the owner's audit; it is **not** a physical GR or TAL counterexample and not a new test. (For comparison, the audit's case $g_\xi = 1$ with the same other values has rank 5, and rank 4 without $E_6$.)
- **The two $l=2$ `true` flags.** `l2_conditional_gr_sublimit_rank_5_with_xi2_retained` and `l2_neg_drop_xi2_eq_drops_rank_to_4` are to be understood only as an **internal generic rank check of that hand-defined system**, under the nondegeneracy condition above. They are not a physical GR confirmation.
- **Unchanged statements.** The coupled TAL $l=2$ row stays a **non-closure map**. The FV01-R1 withdrawal is preserved: 5 listed parameters, 6 listed relations, `independent_conditions = null`, net balance **not established**, and **not** $5-6=-1$. The $\xi_2$ equation is retained. `UNC-SHAPE-TAL` remains open.

### 2. DE7-C02 — G2 null space

- The v1.3 wording "rank $\le 5$, 1D gauge null space" for branch G2 ($\chi$ unfixed, $C_0 = C_1 = 0$) is replaced by: on G2 there is **at least one gauge null direction**, the vector $(0,0,0,0,1,1)^T$; the null space is **exactly one-dimensional only if $\det W \neq 0$**, i.e. only if $\operatorname{rank} W = 4$.
- Dimension formula: $\dim\ker J_{G2} = 6 - (\operatorname{rank} W + 1) = 5 - \operatorname{rank} W$.
- The exact G1/G2/G3 ranks 5/5/6 are **generic**, valid under $\det W \neq 0$. The physical $W$ is not computed. This is a scope statement, not a new Wronskian computation.

### 3. DE7-C03 — local versus global rank, $l=3$ table cell, historical README sentence

- **Summary sentence (v1.3 PDFs, page 5).** "No Jacobian rank is proved at any order" is replaced by: **"On a physical star, the global shooting/Wronskian Jacobian rank is not proved."**
- **Stored flag.** `summary.jacobian_rank_proved_at_any_order = false` in `results/de7_felulet_variacio.json` stays unchanged, because stored results are not edited. It refers to the **global shooting/Wronskian Jacobian rank only**. It does not contradict the proved **local** ranks: NEW-R1 local rank 5 (4 gauge-quotiented) on the stated jump variables, and NEW-R2 local rank 6. The check name `closure_jacobian_rank_honestly_unproved`, which tests this flag, is read with the same restriction.
- **$l=3$ table, left ODE cell.** The old abbreviation "L1: 6 int + 6 ext (3 reg + 3 $r_m$); 1 $\chi$ gauge (KA-1)" is replaced by the conditional G1/G2/G3 breakdown taken from the unchanged v1.3 accounting (`closure_analysis.py`, `interior_endpoint_conditions_branch_G1` and `exterior_endpoint_conditions_branch_G1`): 12 bulk constants (6 interior + 6 exterior). G1: 4 interior endpoint conditions (2 singular modes excluded, $C_0 = 0$, and $A_3(0) = 0$, which fixes the $\chi$ shift gauge once) + 3 exterior endpoint conditions (2 growing modes excluded, $C_1 = 0$), hence $12 - 4 - 3 = 5$ unknowns. G2 ($\chi$ unfixed) and G3 ($C_1$ free): 6 unknowns each. The $\chi$ gauge is counted once, inside the 4 interior conditions of G1, and is not subtracted a second time. Level 2 adds $g_{tr}, g_{r\theta}$.
- **Historical README sentence.** The sentence "those rows are unchanged" in the historical v1.2 section of the READMEs (and the corresponding PDF sentence "left unchanged") is restricted explicitly to the **historical v1.2** state. It does not describe the v1.3 NEW-R1/NEW-R2 clarification or this v1.3.1 copy.

### 4. Preserved accepted results

- **NEW-R1:** local syzygy and local rank 5/4 on the stated jump variables; this is **not** a global shooting rank.
- **NEW-R2:** six local relations, local rank 6, $[A_3']$ redundancy, within the scope of continuous background, nonsingular coefficients and source data belonging to the chosen lower-order branch.
- Earlier acceptances stay: Israel v1.2; S22-01/02; G03-D01/02; FV02/FV03/§6.
- DE6/DE7 remain partial. $\sigma_A^{(3)}$ is open. `UNC-SHAPE-TAL` is open. The inherited `G03` gate remains FAIL ($0.0006336400706937403 > 10^{-8}$).
- All checks are **same-author internal checking**, not independent validation.

### 5. Code and stored results: unchanged v1.3 code

The code in this archive is the v1.3 code, unchanged. Version strings inside the code and stored results (for example `"version": "1.3"` in `scripts/compute.py` and `results/de7_felulet_variacio.json`) were deliberately not changed, so that code and results stay byte-identical to v1.3. Historical labels inside the unchanged code and results, such as `conditional_gr_sublimit_rank`, `l2_conditional_gr_sublimit_rank_5_with_xi2_retained`, `conditional_gr_sublimit_note`, the "1D gauge nullspace" strings and `jacobian_rank_proved_at_any_order`, are read only with the restrictions in §1–§3 of this erratum. The historical files `ERRATUM_v1_3_EN_HU.md` and `CHANGELOG_EN_HU.md` keep their v1.3 wording as a historical record; where that wording conflicts with this erratum, this erratum governs.

### 6. Run logs

- The earlier v1.3 run logs are in the companion archive `TAL_l2_R02a_DE7_felulet_variacio_v1_3_delivered_env_runs_2027-01-01.zip` (SHA-256 `cdc8456f06b199d4e1d6238cb39b897c8df0e91af4bb7d84710742d2cf451ae1`), which names the original v1.3 main ZIP SHA-256 `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8`.
- These logs are **evidence for v1.3 only**. They are **not** evidence that v1.3.1 was run. They were not regenerated.
- **v1.3.1 was not re-executed.** Its code, inputs and stored results are byte-identical to v1.3 by SHA-256 (see the manifest and the comparison below). The historical v1.1 and v1.2 logs in `env_runs/` are preserved unchanged.

### 7. Change list v1.3 → v1.3.1

1. $l=2$ v1.3 rank part relabelled as a generic linear illustrative model; GR sub-limit wording withdrawn; hand definition, missing condition $c_P(h_\xi-1)+g_\xi \neq 0$ and the audit's algebraic example added; the two $l=2$ flags restricted to an internal generic rank check (DE7-C01).
2. G2: "1D gauge null space" replaced by "at least one gauge null direction; exactly one-dimensional only if $\det W \neq 0$"; $\dim\ker J_{G2} = 5 - \operatorname{rank} W$ added; G1/G2/G3 ranks 5/5/6 marked generic under $\det W \neq 0$; physical $W$ not computed (DE7-C02).
3. Page-5 summary sentence replaced by the global shooting/Wronskian statement; meaning of `summary.jacobian_rank_proved_at_any_order = false` documented (DE7-C03).
4. $l=3$ table left ODE cell aligned with the conditional G1/G2/G3 breakdown, without subtracting the gauge twice (DE7-C03).
5. Historical README/PDF sentence about unchanged rows restricted to historical v1.2 (DE7-C03).
6. Added this erratum, `results/claim_scope_v1_3_1.json`, a v1.3.1 CHANGELOG section, and a log-provenance statement binding the earlier logs to the v1.3 ZIP hash.
7. New EN/HU PDFs, READMEs and manifest with version 1.3.1. Scientific scripts, inputs, stored results, historical errata and historical logs unchanged.

---

## Magyar

A v1.3.1 (2027-01-01) a v1.3 új, elkülönített javított példánya. Az átadott v1.3 archívum változatlan marad (fő ZIP `TAL_l2_R02a_DE7_felulet_variacio_v1_3_2027-01-01.zip`, SHA-256 `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8`), ahogy a v1.2 (Zenodo `10.5281/zenodo.25874320`), a v1.1 és a v1.0 (Zenodo `10.5281/zenodo.25871771`) is.

**Alap:** a szerző v1.3-ra vonatkozó célzott auditja (`TAL_R02a_DE7_felulet_variacio_v1_3_celzott_audit_HU.md`, SHA-256 `f14c412005fff5c37ac116a1f92b198080c5ba7f464c624056bd250fdcfeec8c`; közös JSON `TAL_R02a_G03_SC_jelolt_v1_0_DE7_v1_3_audit.json`, SHA-256 `741783a0ca2834170daaaafe46c8e04b2d35d6a6d9f68b461f02fd54885b5ea0`), a **DE7-C01** (§5), **DE7-C02** (§4) és **DE7-C03** (§6) megállapítások. A szerző 2027-01-01-jén azt kérte, hogy ez a példány kizárólag szűk állításerősségi és dokumentációs javításként készüljön, új számítás nélkül.

**A példány hatóköre:** nincs új számítás. Nem futott CAS, solver, ODE/BVP vagy levezetés, és a `scripts/run_all.py` sem futott újra a v1.3.1-hez. Minden tudományos szkript, input és tárolt eredmény a v1.3-mal bájtra azonos (SHA-256 összevetés a 6. pontban). A javítások állítások ebben az erratumban, az új EN/HU PDF-ekben, mindkét README-ben, a `CHANGELOG_EN_HU.md` fájlban és a `results/claim_scope_v1_3_1.json` fájlban. Az állításhatókör-JSON az átcímkézést és a feltételeket állításként rögzíti; nem tartalmaz számított eredményt. Fizikai ág választása, rangsorolása vagy ajánlása nem történik.

### 1. DE7-C01 — a v1.3 $l=2$ rangrésze generikus lineáris szemléltető modell

- **Átcímkézés.** A v1.3 új $l=2$ rangrésze (`l2_conditional_nonclosure`, `scripts/closure_rank_analysis.py`, 315–350. sor) a v1.3.1 dokumentációjában mindenütt **generikus lineáris szemléltető modell** címkét kap. Többé nem szerepel fizikailag levezetett GR-részhatáresetként vagy GR-határesetként. A v1.3 azon megfogalmazása, hogy egy fizikai GR folytonos hátterű részhatáreset rangja 5, **visszavonva**.
- **Kézzel definiált rendszer.** A rendszer kézzel definiált az $(a_m, a_\phi, k_2, k_{\phi 2}, \xi_2)$ öt paraméteren:
  $E_1 = k_2 - a_m$; $E_3 = h_\xi k_2 - a_m - g_\xi \xi_2$; $E_2 = \alpha_K E_1 + \beta_K E_3$; $E_4 = k_{\phi 2} - a_\phi$; $E_5 = 2k_{\phi 2} + a_\phi$; $E_6 = c_P \xi_2 + a_m$.
  Az $E_2$ függése $E_1$-től és $E_3$-tól **definíció szerint** áll fenn. **Nincs GR-mezőegyenletekből származó levezetés** arra, hogy egy tényleges GR-háttér reguláris belső és külső megoldásai és felületi mezői pontosan ezt a leképezést adják. A változatlan v1.3 kódban és tárolt eredményekben szereplő „GR” címkék történeti azonosítók, nem fizikai levezetés.
- **Hiányzó nemdegeneráltsági feltétel.** Ezen a szemléltető modellen belül is a generikus 5-ös ranghoz a deklarált nemzérus $\alpha_K, \beta_K, g_\xi, h_\xi, c_P \neq 0$ együtthatókon felül szükséges a
  $$c_P(h_\xi - 1) + g_\xi \neq 0$$
  feltétel.
- **Az audit példája.** A szerző auditja algebrai példát ad a formális mátrixon: $\alpha_K = \beta_K = c_P = 1$, $h_\xi = 2$, $g_\xi = -1$ mellett minden deklarált szimbólum nemzérus, a rang mégis **4, az $E_6$ megtartásával is**, mert $E_6 = E_3 - 2E_1$, és az $(1, 0, 1, 0, -1)$ vektor a nulltérben van. Ez a szerző auditjának tulajdonított algebrai példa a formális mátrixon; **nem** fizikai GR- vagy TAL-ellenpélda, és nem új teszt. (Összevetésül: az audit $g_\xi = 1$ esete ugyanazon többi értékkel 5 rangú, $E_6$ nélkül 4 rangú.)
- **A két $l=2$ `true` jelző.** Az `l2_conditional_gr_sublimit_rank_5_with_xi2_retained` és az `l2_neg_drop_xi2_eq_drops_rank_to_4` csak a kézzel definiált rendszer **belső generikus rangellenőrzéseként** értendő, a fenti nemdegeneráltsági feltétel mellett. Nem fizikai GR-igazolás.
- **Változatlan állítások.** A csatolt TAL $l=2$ sora **záratlansági térkép** marad. Az FV01-R1 visszavonás megmarad: 5 felsorolt paraméter, 6 felsorolt reláció, `independent_conditions = null`, a nettó mérleg **nem megállapított**, és **nem** $5-6=-1$. A $\xi_2$ egyenlet megmarad. Az `UNC-SHAPE-TAL` nyitott marad.

### 2. DE7-C02 — a G2 nulltere

- A G2 ág ($\chi$ nincs rögzítve, $C_0 = C_1 = 0$) v1.3-beli „rang $\le 5$, 1D gauge-nulltér” megfogalmazása helyére ez kerül: a G2-n **legalább egy gauge-nullirány** van, a $(0,0,0,0,1,1)^T$ vektor; a nulltér **pontosan egydimenziós csak akkor, ha $\det W \neq 0$**, azaz csak ha $\operatorname{rank} W = 4$.
- Dimenzióképlet: $\dim\ker J_{G2} = 6 - (\operatorname{rank} W + 1) = 5 - \operatorname{rank} W$.
- A G1/G2/G3 pontos 5/5/6 rangjai **generikusak**, $\det W \neq 0$ mellett érvényesek. A fizikai $W$ nincs kiszámítva. Ez hatóköri állítás, nem új Wronski-számítás.

### 3. DE7-C03 — helyi és globális rang, az $l=3$ táblázat cellája, történeti README-mondat

- **Összefoglaló mondat (a v1.3 PDF-ek 5. oldala).** Az „Egyetlen rendben sem bizonyított a Jacobi-rang” mondat helyére ez kerül: **„Fizikai csillagon a globális belövési/Wronski-Jacobi rang nincs bizonyítva.”**
- **Tárolt jelző.** A `results/de7_felulet_variacio.json` fájl `summary.jacobian_rank_proved_at_any_order = false` jelzője változatlan marad, mert a tárolt eredmények nem módosulnak. Jelentése: kizárólag a **globális belövési/Wronski-Jacobi rangra** vonatkozik. Nem mond ellent a bizonyított **helyi** rangoknak: a NEW-R1 helyi 5-ös (gauge-hányadosítva 4-es) rangjának a megadott ugrásváltozókon, és a NEW-R2 helyi 6-os rangjának. A `closure_jacobian_rank_honestly_unproved` ellenőrzés neve, amely ezt a jelzőt vizsgálja, ugyanígy szűkítve olvasandó.
- **$l=3$ táblázat, bal oldali ODE-cella.** A régi „L1: 6 belső + 6 külső (3 reg + 3 $r_m$); 1 $\chi$ gauge (KA-1)” rövidítés helyére a változatlan v1.3 számbavételből vett feltételes G1/G2/G3 bontás kerül (`closure_analysis.py`, `interior_endpoint_conditions_branch_G1` és `exterior_endpoint_conditions_branch_G1`): 12 bulk állandó (6 belső + 6 külső). G1: 4 belső végpontfeltétel (2 szinguláris módus kizárva, $C_0 = 0$, és $A_3(0) = 0$, amely a $\chi$ shift-gauge-ot egyszer rögzíti) + 3 külső végpontfeltétel (2 növekvő módus kizárva, $C_1 = 0$), így $12 - 4 - 3 = 5$ ismeretlen. G2 ($\chi$ nincs rögzítve) és G3 ($C_1$ szabad): egyenként 6 ismeretlen. A $\chi$ gauge egyszer szerepel, a G1 4 belső feltételén belül, és nem kerül másodszor levonásra. A 2. szint hozzáadja a $g_{tr}, g_{r\theta}$ változókat.
- **Történeti README-mondat.** A README-k történeti v1.2 szakaszának „ezek a sorok változatlanok” mondata (és a PDF megfelelő „változatlanul hagytuk” mondata) kifejezetten a **történeti v1.2** állapotra korlátozódik. Nem vonatkozik a v1.3 NEW-R1/NEW-R2 tisztázására és erre a v1.3.1 példányra.

### 4. Megőrzött, elfogadott eredmények

- **NEW-R1:** helyi szizígia és helyi 5/4 rang a megadott ugrásváltozókon; ez **nem** globális belövési rang.
- **NEW-R2:** hat helyi reláció, helyi rang 6, $[A_3']$ redundanciája, a folytonos háttér, a nemszinguláris együtthatók és a választott alsórendű ághoz tartozó forrásadatok hatókörén belül.
- A korábbi elfogadások megmaradnak: Israel v1.2; S22-01/02; G03-D01/02; FV02/FV03/§6.
- A DE6/DE7 részleges marad. A $\sigma_A^{(3)}$ nyitott. Az `UNC-SHAPE-TAL` nyitott. Az örökölt `G03` kapu továbbra is FAIL ($0.0006336400706937403 > 10^{-8}$).
- Minden ellenőrzés **azonos szerzői belső ellenőrzés**, nem független validáció.

### 5. Kód és tárolt eredmények: a változatlan v1.3 kód

Az archívumban lévő kód a változatlan v1.3 kód. A kódon és a tárolt eredményeken belüli verziószövegek (például a `"version": "1.3"` a `scripts/compute.py` és a `results/de7_felulet_variacio.json` fájlban) szándékosan nem változtak, hogy a kód és az eredmények a v1.3-mal bájtra azonosak maradjanak. A változatlan kód és eredmények történeti címkéi, például `conditional_gr_sublimit_rank`, `l2_conditional_gr_sublimit_rank_5_with_xi2_retained`, `conditional_gr_sublimit_note`, az „1D gauge nullspace” szövegek és a `jacobian_rank_proved_at_any_order`, csak ezen erratum 1–3. pontjának szűkítéseivel olvasandók. Az `ERRATUM_v1_3_EN_HU.md` és a `CHANGELOG_EN_HU.md` történeti fájlok történeti feljegyzésként megőrzik v1.3-beli szövegüket; ahol ez a szöveg ellentmond ennek az erratumnak, ez az erratum az irányadó.

### 6. Futásnaplók

- A korábbi v1.3 futásnaplók a `TAL_l2_R02a_DE7_felulet_variacio_v1_3_delivered_env_runs_2027-01-01.zip` kísérő archívumban vannak (SHA-256 `cdc8456f06b199d4e1d6238cb39b897c8df0e91af4bb7d84710742d2cf451ae1`), amely az eredeti v1.3 fő ZIP SHA-256 értékét, a `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8` értéket nevezi meg.
- Ezek a naplók **kizárólag a v1.3 bizonyítékai**. **Nem** bizonyítják, hogy a v1.3.1 lefutott. Nem készültek újra.
- **A v1.3.1 nem futott újra.** Kódja, inputjai és tárolt eredményei SHA-256 szerint bájtra azonosak a v1.3-mal (lásd a manifestet). Az `env_runs/` történeti v1.1 és v1.2 naplói változatlanul megőrzöttek.

### 7. Változáslista v1.3 → v1.3.1

1. A v1.3 $l=2$ rangrésze generikus lineáris szemléltető modellként átcímkézve; a GR-részhatáreset megfogalmazás visszavonva; a kézi definíció, a hiányzó $c_P(h_\xi-1)+g_\xi \neq 0$ feltétel és az audit algebrai példája hozzáadva; a két $l=2$ jelző belső generikus rangellenőrzésre szűkítve (DE7-C01).
2. G2: az „1D gauge-nulltér” helyett „legalább egy gauge-nullirány; pontosan egydimenziós csak $\det W \neq 0$ esetén”; hozzáadva $\dim\ker J_{G2} = 5 - \operatorname{rank} W$; a G1/G2/G3 5/5/6 rangok $\det W \neq 0$ melletti generikus rangként jelölve; a fizikai $W$ nincs kiszámítva (DE7-C02).
3. Az 5. oldali összefoglaló mondat a globális belövési/Wronski-rangra vonatkozó állításra cserélve; a `summary.jacobian_rank_proved_at_any_order = false` jelentése dokumentálva (DE7-C03).
4. Az $l=3$ táblázat bal oldali ODE-cellája a feltételes G1/G2/G3 bontáshoz igazítva, a gauge kétszeri levonása nélkül (DE7-C03).
5. A változatlan sorokról szóló történeti README-/PDF-mondat a történeti v1.2-re korlátozva (DE7-C03).
6. Hozzáadva ez az erratum, a `results/claim_scope_v1_3_1.json`, egy v1.3.1 CHANGELOG-szakasz és a korábbi naplókat a v1.3 ZIP-hash-hez kötő proveniencianyilatkozat.
7. Új EN/HU PDF, README és manifest 1.3.1 verzióval. A tudományos szkriptek, inputok, tárolt eredmények, történeti erratumok és történeti naplók változatlanok.
