© 2026 David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · License / Licenc: CC BY-NC 4.0 International — Commercial use only with the author's permission / Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

# CHANGELOG & ERRATA (EN / HU)

## v1.3.2 (2027-01-01) — documentation-only correction of run scope / a futtatás hatókörének kizárólag dokumentációs javítása
*Separate corrected copy of v1.3.1. Delivered v1.3.1 (Zenodo `10.5281/zenodo.25875846`, Zenodo version v62) stays unchanged. / A v1.3.1 külön javított példánya; az átadott v1.3.1 változatlan marad. Details / Részletek: `ERRATUM_v1_3_2_EN_HU.md`.*

### English
- The run command and exit-code expectations are scoped to the historical original v1.3 package only, in both READMEs, the env_runs README, both PDFs and the standalone metadata. Added the owner's statement that the frozen runner retains the v1.3 manifest filename and is not directly replayable in the v1.3.x documentation-only copies.
- The owner's text was adapted only for the version and the manifest name: it now refers to the v1.3.x documentation-only copies (v1.3.1, v1.3.2), with the necessary plural agreement, and the integrity command names `SHA256SUMS_DE7_felulet_variacio_v1_3_2`.
- Added `ERRATUM_v1_3_2_EN_HU.md` and this CHANGELOG section. New EN/HU PDFs and manifest `SHA256SUMS_DE7_felulet_variacio_v1_3_2` replace those of v1.3.1. The v1.3.1 erratum and `results/claim_scope_v1_3_1.json` are unchanged.
- No code change, no copying back of the old manifest, no bypass and no re-run. Scripts, inputs and stored results are byte-identical to v1.3 and v1.3.1 by SHA-256.

### Magyar
- A futtatási parancs és a kilépésikód-elvárások kizárólag a történeti, eredeti v1.3 csomagra vonatkoznak mindkét README-ben, az env_runs README-ben, mindkét PDF-ben és a különálló metaadatokban. Beillesztve a szerző megállapítása, amely szerint a befagyasztott futtató megtartja a v1.3 manifestnevét, és a kizárólag dokumentációs v1.3.x példányokban nem futtatható közvetlenül újra.
- A szerző szövege kizárólag a verzió és a manifestnév tekintetében módosult: most a kizárólag dokumentációs v1.3.x példányokra (v1.3.1, v1.3.2) hivatkozik, a szükséges többes számú egyeztetéssel, és az integritásellenőrző parancs a `SHA256SUMS_DE7_felulet_variacio_v1_3_2` manifestet nevezi meg.
- Új az `ERRATUM_v1_3_2_EN_HU.md` és ez a CHANGELOG-szakasz. Az új EN/HU PDF-ek és a `SHA256SUMS_DE7_felulet_variacio_v1_3_2` manifest a v1.3.1 megfelelő fájljainak helyére kerülnek. A v1.3.1 erratum és a `results/claim_scope_v1_3_1.json` változatlan.
- Nincs kódmódosítás, a régi manifest nem került vissza, nincs megkerülés és nincs újrafuttatás. A szkriptek, inputok és tárolt eredmények SHA-256 szerint bájtra azonosak a v1.3-mal és a v1.3.1-gyel.

## v1.3.1 (2027-01-01) — narrow claim-strength and documentation correction / szűk állításerősségi és dokumentációs javítás
*Separate corrected copy of v1.3. Delivered v1.3 (ZIP SHA-256 `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8`) stays unchanged. No new computation. / A v1.3 külön javított példánya; az átadott v1.3 változatlan marad. Új számítás nélkül. Details / Részletek: `ERRATUM_v1_3_1_EN_HU.md`.*

### English
- **DE7-C01:** The v1.3 $l=2$ rank part is relabelled as a **generic linear illustrative model**, defined by hand ($E_2 = \alpha_K E_1 + \beta_K E_3$ by definition; no derivation from the GR field equations). The wording that a physical GR sub-limit has rank 5 is withdrawn. Added the condition $c_P(h_\xi-1)+g_\xi \neq 0$ and the owner's audit example ($\alpha_K=\beta_K=c_P=1$, $h_\xi=2$, $g_\xi=-1$: rank 4 even with $E_6$, since $E_6 = E_3 - 2E_1$; algebraic example on the formal matrix, not a physical GR or TAL counterexample). The two $l=2$ `true` flags are only an internal generic rank check of that system. Coupled TAL $l=2$ stays a non-closure map; FV01-R1 withdrawal preserved; $\xi_2$ equation retained; `UNC-SHAPE-TAL` open.
- **DE7-C02:** G2 has at least one gauge null direction; the null space is exactly one-dimensional only if $\det W \neq 0$ ($\operatorname{rank} W = 4$); $\dim\ker J_{G2} = 5 - \operatorname{rank} W$. Exact G1/G2/G3 ranks 5/5/6 are generic under $\det W \neq 0$; physical $W$ not computed.
- **DE7-C03:** Page-5 summary sentence replaced by "On a physical star, the global shooting/Wronskian Jacobian rank is not proved." `summary.jacobian_rank_proved_at_any_order = false` stays unchanged and refers to the global shooting/Wronskian rank only. The $l=3$ table left ODE cell follows the conditional G1/G2/G3 breakdown (G1: 4 interior + 3 exterior conditions, 5 unknowns; $\chi$ gauge not subtracted twice). The historical "those rows are unchanged" sentence is restricted to historical v1.2.
- Scientific scripts, inputs, stored results, historical errata and historical logs are unchanged. The earlier v1.3 run-log archive (SHA-256 `cdc8456f06b199d4e1d6238cb39b897c8df0e91af4bb7d84710742d2cf451ae1`) stays bound to the original v1.3 ZIP hash and is evidence for v1.3 only, not for a v1.3.1 run. v1.3.1 was not re-executed.

### Magyar
- **DE7-C01:** A v1.3 $l=2$ rangrésze **generikus lineáris szemléltető modell** címkét kap; kézzel definiált ($E_2 = \alpha_K E_1 + \beta_K E_3$ definíció szerint; nincs GR-mezőegyenletekből származó levezetés). Az a megfogalmazás, hogy egy fizikai GR-részhatáreset rangja 5, visszavonva. Hozzáadva a $c_P(h_\xi-1)+g_\xi \neq 0$ feltétel és a szerző auditjának példája ($\alpha_K=\beta_K=c_P=1$, $h_\xi=2$, $g_\xi=-1$: a rang 4 az $E_6$ megtartásával is, mert $E_6 = E_3 - 2E_1$; algebrai példa a formális mátrixon, nem fizikai GR- vagy TAL-ellenpélda). A két $l=2$ `true` jelző csak ennek a rendszernek a belső generikus rangellenőrzése. A csatolt TAL $l=2$ sora záratlansági térkép marad; az FV01-R1 visszavonás megmarad; a $\xi_2$ egyenlet megmarad; az `UNC-SHAPE-TAL` nyitott.
- **DE7-C02:** A G2-n legalább egy gauge-nullirány van; a nulltér pontosan egydimenziós csak $\det W \neq 0$ esetén ($\operatorname{rank} W = 4$); $\dim\ker J_{G2} = 5 - \operatorname{rank} W$. A G1/G2/G3 pontos 5/5/6 rangjai generikusak $\det W \neq 0$ mellett; a fizikai $W$ nincs kiszámítva.
- **DE7-C03:** Az 5. oldali összefoglaló mondat helyére ez kerül: „Fizikai csillagon a globális belövési/Wronski-Jacobi rang nincs bizonyítva.” A `summary.jacobian_rank_proved_at_any_order = false` változatlan marad, és csak a globális belövési/Wronski-rangra vonatkozik. Az $l=3$ táblázat bal oldali ODE-cellája a feltételes G1/G2/G3 bontást követi (G1: 4 belső + 3 külső feltétel, 5 ismeretlen; a $\chi$ gauge nem kerül kétszer levonásra). Az „ezek a sorok változatlanok” történeti mondat a történeti v1.2-re korlátozódik.
- A tudományos szkriptek, inputok, tárolt eredmények, történeti erratumok és történeti naplók változatlanok. A korábbi v1.3 futásnapló-archívum (SHA-256 `cdc8456f06b199d4e1d6238cb39b897c8df0e91af4bb7d84710742d2cf451ae1`) az eredeti v1.3 ZIP-hash-hez kötött marad, és kizárólag a v1.3 bizonyítéka, nem a v1.3.1 futásáé. A v1.3.1 nem futott újra.

## v1.3 (2027-01-01) — NEW-R1 (O(v^0)) and NEW-R2 (O(v^3) l=3) exact CAS rank clarification / egzakt CAS rangtisztázás
*Separate corrected copy. Delivered v1.2 (Zenodo `10.5281/zenodo.25874320`, ZIP SHA-256 `66b570cf16b26c383135b576f59da012e971353de17877b6b686287d3a15c132`), v1.1 (ZIP SHA-256 `2f27d55f5668ec61823442bf6622e1b55d18f3253f83dcb153aa52c0fceefa0e`), and v1.0 (ZIP SHA-256 `478f26db776c82a8c7eabe03018c7744bb1b83e1c227fe45acfb0c19f965bd71`) stay unchanged. Details / Részletek: `ERRATUM_v1_3_EN_HU.md`.*

### English
- Added `scripts/closure_rank_analysis.py` (20 exact SymPy CAS checks via two distinct internal derivation routes plus negative controls; total internal checks: 160/160 + 5/5 CLI negative controls; same-author internal symbolic controls, not numerical or external validation).
- **NEW-R1 ($O(v^0)$):** Proved exact radial Hamiltonian syzygy on $[C_{\text{rad}}]=0$ for BOTH $S_{ab}=0$ and $S_{ab}\neq 0$ ($c_{14}\neq 2$), yielding local Jacobian rank 5 (4 gauge-quotiented; $6-5=5-4=1$). Presented conditional branches S1, S2a, S2b, S2c and three-way `(a)/(b)/(c)` lists without choosing any branch.
- **NEW-R2 ($O(v^3)$ $l=3$):** Assigned all 6 local junction equations ($C_1..C_3$ continuity + $F_1..F_3$ canonical flux, exact local rank 6), proved $[A_3']$ is algebraically redundant (resolving the v1.1/v1.2 parenthetical error), and presented explicit 12-constant bulk counting, gauge subtraction, and conditional global $n=1$ branches G1–G4 with three-way `(a)/(b)/(c)` lists.
- **Conditional $l=2$:** Retained $\xi_2$ equation, kept `UNC-SHAPE-TAL` open, and kept $l=2$ as a non-closure map (`independent_conditions = null`, net balance not established in coupled TAL); verified GR sub-limit rank 5 and negative control dropping $\xi_2$ ($5\to 4$).
- **Delivered-ZIP logs:** Moved v1.2 logs to `env_runs/historical_v1_2/`; fresh v1.3 raw logs are run from a clean extraction of the delivered v1.3 ZIP itself and delivered in the companion log archive beside the main ZIP, naming the exact delivered v1.3 ZIP SHA-256.

### Magyar
- Hozzáadva a `scripts/closure_rank_analysis.py` (20 egzakt SymPy CAS-ellenőrzés két eltérő belső levezetési úton és negatív kontrollokkal; összesen 160/160 belső ellenőrzés + 5/5 CLI negatív kontroll; azonos szerzői belső szimbolikus kontrollok, nem numerikus vagy külső validáció).
- **NEW-R1 ($O(v^0)$):** Bizonyítva az egzakt radiális Hamilton-szizígia $[C_{\text{rad}}]=0$-n $S_{ab}=0$ és $S_{ab}\neq 0$ esetén is ($c_{14}\neq 2$), helyi Jacobi-rang 5 (gauge-hányadosítva 4; $6-5=5-4=1$). Az S1, S2a, S2b, S2c feltételes ágak és a háromkategóriás `(a)/(b)/(c)` listák ágválasztás nélkül rögzítve.
- **NEW-R2 ($O(v^3)$ $l=3$):** Mind a 6 helyi illesztési egyenlet ($C_1..C_3$ folytonosság + $F_1..F_3$ kanonikus fluxus, egzakt helyi rang 6) expliciten megadva, $[A_3']$ algebrai redundanciája bizonyítva (a v1.1/v1.2 zárójeles hiba rendezése), továbbá a 12 bulk állandó, a gauge-kezelés és a G1–G4 feltételes globális ágak háromkategóriás `(a)/(b)/(c)` listával megadva.
- **Feltételes $l=2$:** A $\xi_2$ egyenlet megtartva, `UNC-SHAPE-TAL` nyitott, az $l=2$ sor záratlansági térkép marad (`independent_conditions = null`, csatolt TAL-ban a nettó mérleg nem megállapított); a GR részhatáreset rangja 5, a $\xi_2$-t elhagyó negatív kontroll rangja 4.
- **Átadott ZIP naplói:** A v1.2 naplók az `env_runs/historical_v1_2/` mappába kerültek; az új v1.3 nyers naplók az átadott v1.3 ZIP tiszta kibontásából készülnek, és a fő ZIP melletti kísérő naplóarchívumban szerepelnek, az átadott fő ZIP pontos SHA-256 értékével.

## v1.2 (2027-01-01) — FV01-R1: withdrawal of the l=2 balance claim / az l=2 egyensúlyállítás visszavonása
*Separate corrected copy. Delivered v1.1 (ZIP SHA-256 2f27d55f5668ec61823442bf6622e1b55d18f3253f83dcb153aa52c0fceefa0e) stays unchanged. / Külön javított példány; az átadott v1.1 változatlan marad. Details / Részletek: ERRATUM_v1_2_EN_HU.md.*

### English
- FV01-R1: 5 free parameters listed in the present formal parametrisation; 6 listed junction/surface-position relations: 2 induced-metric continuity relations, 1 tangential extrinsic+aether jump, 2 scalar value/flux relations, and 1 surface-position/pressure equation for xi2. Neither the independence of the equations, nor any substitution, nor the Jacobian rank is proved; the number of independent conditions is unknown. Therefore the l=2 net condition balance is not established. This row is a non-closure map, not a closure proof.
- Updated scripts/closure_analysis.py, results/de7_felulet_variacio.json (including the summary sentence), both PDFs, and both READMEs. Added one structural check (140 checks) and pre-fixed inputs/acceptance_criteria_v1_2.json.
- Separate new findings from reviewing the other rows: NEW-R1 (O(v^0)) and NEW-R2 (O(v^3)), recorded in the erratum. Other order rows are unchanged.
- FV02, FV03 and §6 remain closed as accepted in the v1.1 audit.
- The fresh v1.2 logs in env_runs/v1_2/ record only the package's existing symbolic and exact-arithmetic checks and negative controls; they are not any numerical validation. The files in env_runs/historical_v1_1/ are historical v1.1 logs, preserved with unchanged content, and are not v1.2 runs.

### Magyar
- FV01-R1: A jelen formális paraméterezésben 5 felsorolt szabad paraméter és 6 felsorolt illesztési/felülethelyzet-reláció szerepel: 2 indukáltmetrika-folytonossági reláció, 1 tangenciális külsőgörbület–éter ugrás, 2 skalárérték-/skalárfluxus-reláció és 1 felülethelyzet-/nyomásegyenlet a xi2-re. Az egyenletek függetlensége, az esetleges helyettesítés és a Jacobi-rang nem bizonyított; a független feltételek száma ismeretlen. Ezért az l=2 nettó feltételmérleg nem megállapított. Ez a sor záratlansági térkép, nem lezárási bizonyítás.
- Frissítve: scripts/closure_analysis.py, results/de7_felulet_variacio.json (az összefoglaló mondattal együtt), mindkét PDF és mindkét README. Új: egy szerkezeti ellenőrzés (140 ellenőrzés) és az előre rögzített inputs/acceptance_criteria_v1_2.json.
- A többi sor áttekintésének külön új megállapításai: NEW-R1 (O(v^0)) és NEW-R2 (O(v^3)), az erratumban rögzítve. A többi rend sorai változatlanok.
- Az FV02, az FV03 és a §6 a v1.1 auditban elfogadott módon lezárt marad.
- Az env_runs/v1_2/ mappa új v1.2 naplói kizárólag a csomag meglévő szimbolikus és egzakt aritmetikai ellenőrzéseit és negatív kontrolljait rögzítik; nem jelentenek semmilyen numerikus validációt. Az env_runs/historical_v1_1/ mappa fájljai változatlan tartalommal megőrzött történeti v1.1 naplók, nem v1.2 futások.

## v1.1 (2027-01-01) — Targeted revision addressing v1.0 audit items FV01–FV03 and §6
*Separate corrected copy. Delivered v1.0 (Zenodo `10.5281/zenodo.25871771`, ZIP SHA-256 `478f26db776c82a8c7eabe03018c7744bb1b83e1c227fe45acfb0c19f965bd71`) stays unchanged.*

### English
- **FV01 (Brown / moving-boundary sector, GR normal equation, closure list):**
  - Added traceable symbolic derivation of Brown potential boundary divergence $\partial_\mu\{J^\mu(\delta\varphi_B + s\,\delta\theta_B + \beta_A\,\delta\alpha^A)\}$, disformal determinant ratio $\det\tilde{g}/\det g = e^{-2a\phi}$, on-shell $\mathcal{L}_{\text{Brown}} = \sqrt{-\tilde{g}}\,\tilde{P}$, and moving-boundary shape variation in GR ($-[T_{nn}^{\text{fluid}}]$, $\bar{K}^{ab}S_{ab}=[T_{nn}]$, shell-free impermeable $[P]=0$) and disformal TAL, with explicit bulk-EOM and Hamiltonian-constraint markers.
  - Added four tagged Brown variational classes (B1–B4) under unnumbered `SURF-BROWN` (`b_requires_author_choice`), added `ACT-07` (`a_follows_from_action`), and explicitly kept the coupled nonlinear TAL shape equation open under `UNC-SHAPE-TAL` (`c_still_unclarified`).
  - Renamed `surface_pos_gr_thin_shell_Kbar_S_eq_jump_Tnn` $\to$ `gr_israel_algebraic_identity_jump_Lgrav_eq_Kbar_dot_S` and `surface_pos_gr_shell_free_jump_Lgrav_zero` $\to$ `gr_continuous_K_implies_jump_Lgrav_zero`, plus added `gr_hamiltonian_constraint_links_jump_Lgrav_to_jump_Tnn`.
  - Upgraded `closure_analysis.py` to conditional ODE-constant / regularity / asymptotic / gauge / junction accounting per order, honestly labeled as a non-closure map (Jacobian rank unproved).
- **FV02 (Claim strength, `UNC-AE-GNA`, honest class limits):**
  - **FV02-A:** Replaced AST-identical `two_way_J_exact` with genuinely distinct component-level Euler–Lagrange derivative `two_way_J_component_EL_exact` computed straight from $I_1..I_4$ without `J_ul`.
  - **FV02-B (`UNC-AE-GNA`):** Proved exact non-perturbative 4D identity $n_\rho B_{\text{ae,eff}}^{n\rho\sigma} = -(n\cdot u)(P_\perp J^n)^\sigma$ and exact leading orders ($B_{nn}, B_{n\theta} = O(v^2)$, $B_{nt} = O(v^3)$, $B_{n\phi}=0$, zero at $O(v^1)$), proving no independent junction condition arises on continuous-$u$, source-free branches. Reclassified `UNC-AE-GNA` from `c_still_unclarified` to `a_follows_from_action`.
  - **FV02-C:** Narrowed all class-limit labels (fixed-base 2-coord block ADM metric, fixed rational $(g,u)$ sample, 14 specific off-shell profiles, Level-2 Israel cross-check $\varepsilon_2 \le 1$ subset, `static_sph_B_eff_tt_c14_coeff_consistency`).
  - Sharpened conditional dependencies on `UNC-REF-K0`, `UNC-C1-NEQ-0`, `UNC-L2-BREM`, and marked `UNC-M5D-A` as not a pre-stellar prerequisite.
- **FV03 (Criteria control, narrowed `--build-skip-manifest`, raw logs):**
  - Criteria-hash negative control now updates the temporary manifest so the manifest guard passes validly, then asserts the specific `criteria hash mismatch` error branch.
  - Narrowed `--build-skip-manifest` to skip only when the switch is given AND the manifest is missing; added negative control `neg_11_build_skip_manifest_enforced_when_manifest_exists`.
  - Switched verifier JSON comparison to tolerance-based float comparison (`FLOAT_TOL = 1e-12`).
  - Added `env_runs/` with raw run logs and environment exports for all three Python environments.
- **§6 (Minor items):** Neutral rephrasing of static-spherical $c_{14}$ normalisation consistency (no external citation); fixed `UNC-M5D-A` PDF cell to "M5-d open / not started".

### Magyar
- **FV01 (Brown-/mozgóperem-szektor, GR-normálegyenlet, zártsági lista):**
  - Hozzáadva a Brown-potenciálok IBP-divergenciájának ($\partial_\mu\{J^\mu(\delta\varphi_B + s\,\delta\theta_B + \beta_A\,\delta\alpha^A)\}$), a $\det\tilde{g}/\det g = e^{-2a\phi}$ determinánsaránynak, az on-shell $\mathcal{L}_{\text{Brown}} = \sqrt{-\tilde{g}}\,\tilde{P}$-nek és a GR/diszformális mozgóperem-variációnak a követhető szimbolikus levezetése, a bulk EOM és Hamilton-kényszer használatának megjelölésével.
  - Rögzítve a négy megengedhető Brown variációs osztály (B1–B4, `SURF-BROWN`, `b_requires_author_choice`), az `ACT-07` (`a_follows_from_action`), valamint a nyitott csatolt TAL alakváltozási egyenlet (`UNC-SHAPE-TAL`, `c_still_unclarified`).
  - Átnevezve a két geometriai próba (`gr_israel_algebraic_identity_jump_Lgrav_eq_Kbar_dot_S`, `gr_continuous_K_implies_jump_Lgrav_zero`), és bővítve a Hamilton-kényszer kapcsolatával.
  - A `closure_analysis.py` feltételes ODE-állandó-számbavétellel és őszinte záratlansági térkép megjelöléssel frissítve.
- **FV02 (Állításerősség, `UNC-AE-GNA`, őszinte osztálykorlátok):**
  - **FV02-A:** A tautologikus `two_way_J_exact` lecserélve a `J_ul`-tól független, közvetlenül az $I_1..I_4$ invariánsokból számított komponensszintű EL-deriváltra (`two_way_J_component_EL_exact`).
  - **FV02-B (`UNC-AE-GNA`):** Bizonyítva az egzakt 4D $n_\rho B_{\text{ae,eff}}^{n\rho\sigma} = -(n\cdot u)(P_\perp J^n)^\sigma$ azonosság, a pontos vezető rendek ($O(v^2)$ és $O(v^3)$, $O(v^1)$-ben zérus), valamint a független feltétel hiánya folytonos $u$ és forrásmentes ágon. `UNC-AE-GNA` átminősítve `a_follows_from_action` kategóriába.
  - **FV02-C:** Minden osztálykorlát pontosítva (rögzített bázisú kétkoordinátás blokk-ADM, rögzített racionális $(g,u)$ minta, 14 konkrét off-shell profil, 2. szintű Israel $\varepsilon_2 \le 1$ részhalmaz, `static_sph_B_eff_tt_c14_coeff_consistency`).
- **FV03 (Kritériumkontroll, szűkített `--build-skip-manifest`, nyers naplók):**
  - A kritériumkontroll a saját ideiglenes példányában frissíti a manifest-sort és konkrétan a `criteria hash mismatch` ágat ellenőrzi; a `--build-skip-manifest` létező manifest mellett mindig ellenőriz; toleranciaalapú lebegőpontos összevetés; `env_runs/` nyers naplók és környezeti exportok hozzáadva.
- **§6 (Kisebb tételek):** Semleges normalizálási megfogalmazás külső hivatkozás nélkül; `UNC-M5D-A` PDF-cella „M5-d nyitott / nem indult” értékre javítva.

## v1.0 (2027-01-01)
- Initial release (Zenodo `10.5281/zenodo.25871771`, GitHub PR #53, ZIP SHA-256 `478f26db776c82a8c7eabe03018c7744bb1b83e1c227fe45acfb0c19f965bd71`; preserved unchanged).
