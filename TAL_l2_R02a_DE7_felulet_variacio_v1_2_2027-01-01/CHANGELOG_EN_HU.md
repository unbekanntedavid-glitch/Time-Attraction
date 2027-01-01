© 2026 David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · License / Licenc: CC BY-NC 4.0 International — Commercial use only with the author's permission / Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

# CHANGELOG & ERRATA (EN / HU)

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
