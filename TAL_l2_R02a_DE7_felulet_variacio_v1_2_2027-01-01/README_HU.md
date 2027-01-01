© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

# TAL R02a — DE7 felületi variáció és illesztési feltételek $O(v^6, s^2, \varepsilon_2^2)$ rendig (v1.2)

- **Egyedüli szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **Dátum:** 2027-01-01
- **Verzió:** v1.2 (új, elkülönített javított példány az FV01-R1 tételhez; a v1.1 változatlan marad, ZIP SHA-256 `2f27d55f5668ec61823442bf6622e1b55d18f3253f83dcb153aa52c0fceefa0e`; a v1.0 változatlan marad, Zenodo `10.5281/zenodo.25871771`, ZIP SHA-256 `478f26db776c82a8c7eabe03018c7744bb1b83e1c227fe45acfb0c19f965bd71`)
- **Típus:** Report / Technical note (nem lektorált)
- **Licenc:** CC BY-NC 4.0 International (maga a licenc a ZIP-archívumon belül van: a `LICENSE_CC_BY_NC_4_0.txt` fájlban, mindkét PDF 1. oldalán és minden oldal láblécében, valamint mindkét README tetején; kizárólag a másolható metaadat-szövegfájl marad a ZIP-en kívül)
- **MI-közreműködési nyilatkozat:** A Time Attraction Law (TAL) keretrendszer, minden fizikai ágválasztás és szerzői előírás egyedüli szerzője Szabolcsi Dávid. Egy MI-asszisztens (Grok Bot) a szimbolikus algebrai ellenőrző szkriptek (SymPy és egzakt racionális 5-jet aritmetika), a LaTeX-szedés és a csomagintegritás-ellenőrzés terén működött közre, szigorú ágválasztás-tilalom mellett.

## Hatókör és hitelességi jelzés

- Kizárólag analitikus és szimbolikus (SymPy + egzakt racionális 5-jet) levezetés a rögzített TAL-akcióra (Einstein–Hilbert + GHY + Einstein–éter + skalár + algebrai diszformális Brown-folyadék) a $\Sigma: r = R + \varepsilon_2 \xi_2 P_2(\cos\theta)$ felületen $O(v^6, s^2, \varepsilon_2^2)$ rendig.
- **Nem** történik csillagszámítás, EOS-rács, GW-illesztés, fizikai ágválasztás, rangsorolás, ajánlás vagy új $D$-szám bevezetése.
- **Hitelességi korlát:** A 140/140 belső ellenőrzés (8 döntési leltár, 35 kovariáns/perem, 83 ansatz, 6 zártsági számbavétel, 8 matematikai/szerkezeti negatív kontroll) és az 5/5 CLI negatív kontroll **azonos szerzői belső kontroll**, nem külső független validáció.
- **Örökölt `G03` kapu:** Továbbra is **FAIL** (`0.0006336400706937403 > 1e-8`, érintetlen; külön párhuzamos numerikus szálon kezelve). Ezért a `scripts/run_all.py` a hibátlan lefutáskor **2**-es kilépési kóddal zár.

## v1.2 javítás — FV01-R1: az l=2 sor

A v1.1 l=2 egyensúlyállítása a szerző 2. útválasztása szerint visszavonva.

| Rend / szektor | Felsorolt számbavétel | Státusz |
|---|---|---|
| $O(v^0, \varepsilon_2^1, s^0)$, $l=2$ | A jelen formális paraméterezésben 5 felsorolt szabad paraméter és 6 felsorolt illesztési/felülethelyzet-reláció szerepel: 2 indukáltmetrika-folytonossági reláció, 1 tangenciális külsőgörbület–éter ugrás, 2 skalárérték-/skalárfluxus-reláció és 1 felülethelyzet-/nyomásegyenlet a xi2-re. Az egyenletek függetlensége, az esetleges helyettesítés és a Jacobi-rang nem bizonyított; a független feltételek száma ismeretlen. Ezért az l=2 nettó feltételmérleg nem megállapított. Ez a sor záratlansági térkép, nem lezárási bizonyítás. | `listed_relations` = 6; `independent_conditions` = null (ismeretlen); a nettó mérleg nem megállapított |

Az FV02, az FV03 és a §6 javításai a v1.1 auditban elfogadott módon lezárva maradnak. A többi rend sorait áttekintettük. Az $O(v^0)$ (NEW-R1) és az $O(v^3)$ (NEW-R2) külön új megállapításait az `ERRATUM_v1_2_EN_HU.md` tartalmazza; ezek a sorok változatlanok.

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

Az env_runs/v1_2/ mappa új v1.2 naplói kizárólag a csomag meglévő szimbolikus és egzakt aritmetikai ellenőrzéseit és negatív kontrolljait rögzítik; nem jelentenek semmilyen numerikus validációt. Az env_runs/historical_v1_1/ mappa fájljai változatlan tartalommal megőrzött történeti v1.1 naplók, nem v1.2 futások. Az itt mellékelt v1.2 naplók a köztes v1.2 ZIP tiszta kibontásából készültek, e naplók hozzáadása előtt. Az átadott ZIP mindhárom környezetben ismét lefutott tiszta kibontásból. A várt 2-es kilépési kód azt jelenti, hogy az ellenőrzések sikeresek, és az örökölt G03 FAIL.

## Futtatás tiszta kibontásból

```bash
python3 scripts/run_all.py
```

Kilépési kódok: `0` (minden rendben és G03 PASS — nem várt), `1` (szerkezeti/futási/manifest/kritérium/kontroll-hiba), `2` (minden rendben és örökölt G03 FAIL — **várt**), `3` (újraszámolt eredmény eltér a tárolt JSON-tól, G03 előtt ellenőrizve).

## Az archívum fájllistája

- `CHANGELOG_EN_HU.md`
- `ERRATUM_v1_2_EN_HU.md`
- `LICENSE_CC_BY_NC_4_0.txt`
- `README_EN.md`
- `README_HU.md`
- `SHA256SUMS_DE7_felulet_variacio_v1_2`
- `TAL_R02a_DE7_Felulet_Variacio_v1_2_EN.pdf`
- `TAL_R02a_DE7_Felulet_Variacio_v1_2_HU.pdf`
- `env_runs/README_EN_HU.md`
- `env_runs/historical_v1_1/env_py31216_np1264.json`
- `env_runs/historical_v1_1/env_py3123_np1264.json`
- `env_runs/historical_v1_1/env_py313_np254.json`
- `env_runs/historical_v1_1/env_runs_summary.json`
- `env_runs/historical_v1_1/run_py31216_np1264.log`
- `env_runs/historical_v1_1/run_py3123_np1264.log`
- `env_runs/historical_v1_1/run_py313_np254.log`
- `env_runs/v1_2/env_runs_summary_v1_2.json`
- `env_runs/v1_2/env_v1_2_py31216_np1264.json`
- `env_runs/v1_2/env_v1_2_py3123_np1264.json`
- `env_runs/v1_2/env_v1_2_py313_np254.json`
- `env_runs/v1_2/run_v1_2_py31216_np1264.log`
- `env_runs/v1_2/run_v1_2_py3123_np1264.log`
- `env_runs/v1_2/run_v1_2_py313_np254.log`
- `inputs/acceptance_criteria_prefix_log.txt`
- `inputs/acceptance_criteria_prefix_log_historical_v1_1.txt`
- `inputs/acceptance_criteria_v1_1.json`
- `inputs/acceptance_criteria_v1_2.json`
- `inputs/israel_v1_2_reference_summary.json`
- `inputs/m5d_reference_star_v1_1.json`
- `requirements.txt`
- `results/de7_felulet_variacio.json`
- `scripts/ansatz_verification.py`
- `scripts/closure_analysis.py`
- `scripts/compute.py`
- `scripts/covariant_variation.py`
- `scripts/decision_inventory.py`
- `scripts/jets5.py`
- `scripts/negative_controls.py`
- `scripts/run_all.py`
- `scripts/surface_fields.py`
- `scripts/verify_results.py`
