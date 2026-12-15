# TAL alpha2-hat rescue study (2026-12-14) / TAL alfa2-kalap mentési vizsgálat

> **Note added in the v3 package (2026-12-14) / Megjegyzés a v3 csomagban.** The verdicts below were made against the Route 1 indicator with the
> version 2 sigma'. Their re-evaluation with the version 3 results (scalar boost response, computed Route 2) is in Section 16.8 of
> tal_ns_sigma_prime_v3_EN.pdf / _HU.pdf: mechanism 1b is now decided by Route 2 (fail for pure TAL); the other verdicts stand; 1c and 2c have
> Route 2 scaling estimates only. The INSPIRE queries quoted in Section 3 used the code "a", which INSPIRE reads as author; they were rerun with
> abstract fields (results/novelty_search.json; the superseded counts are in results/novelty_search_superseded_author_field.json).
> Az alábbi ítéletek a 2. változat sigma'-jével számolt 1. úti jelzőhöz készültek; újraértékelésük a 3. változat eredményeivel a v3 PDF-ek 16.8
> alszakaszában van: az 1b mechanizmust most a 2. út dönti el (tiszta TAL-ra bukik), a többi ítélet megmarad, az 1c és 2c esetén a 2. útra csak
> skálázási becslés van. A 3. szakaszban idézett INSPIRE-lekérdezések az "a" kódot használták, amelyet az INSPIRE szerzőként értelmez; kivonatmezőkkel
> újrafuttattuk őket.


Folder / Mappa: /workspace/tal_alpha2_rescue_2026-12-14/
© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## 0. Scope and two caveats that frame every verdict

* **Route 1 is a model-internal tension indicator, not an observational exclusion.** It inserts Gupta et al. (2021, arXiv:2104.04596, Eq. A.14) - an *orbital* two-body alpha2-hat - into the *spin-precession* bound of solitary pulsars (Shao et al. 2013, arXiv:1307.2552, |alpha2-hat| < 1.6e-9). This identification (assumption A6) is not derived. Shao et al. state themselves that their result is phenomenological and that a comparison with a theory "has to account for possible strong-field dependencies ... beyond the scope of this paper" (1307.2552, Sec. 5). Against the orbital bound (Shao & Wex 2012, arXiv:1209.4503, 1.8e-4) the TAL coupled value 1.78e-6 passes (ratio 0.0099). The physically correct spin test is Route 2 (Foutch-type spin precession), handled by another worker.
* **All numbers are relative to the current sigma' of the sigma' package.** A same-order scalar boost-response term (about -(x/2)<J2, A^-1 J2> p^4) may be missing there; the other worker is computing it. Every verdict below could shift when sigma' changes. The mechanisms act on the scalar profile phi inside the star; a missing term proportional to the same phi would be suppressed by the same factors, but this has not been computed.

Setup: benchmark x = 3.73966e-6 (1 - gamma = x), aether c1 = 5e-6, c2 = 4e-6, c3 = -5e-6, c4 = -4.9995e-6. 6 EOS (SLy, APR4, T1, T2, MPA1, H4) x 1.2/1.4/1.6/2.0 Msun = 24 stars. Validated Ritz/FEM solver of the sigma' package (stab.fem_rich, r_out Richardson); Route-1 baseline reproduced: aether only -4.47e-10 ... -4.11e-10, coupled 1.105e-6 ... 1.776e-6 (690-1110 x the 1.6e-9 indicator).

## 1. Verdict table (Route-1 indicator, current sigma')

| # | Mechanism | Computation | Worst |alpha2-hat| (24 stars) | Other bounds | Verdict |
|---|---|---|---|---|---|---|
| 1a | Frame change / field redefinition (pure TAL coupling) | sympy, weak field, matter metric e^{-2a phi}[g + (1-e^{-2b phi}) u u] | unchanged | - | **FAIL (no-go)**: dE_w = -[b/(2a+b)](1-gamma) m U w^2; for a = 0 the preferred-frame energy equals -(1-gamma) m U w^2 exactly; no redefinition removes it. Strong field: d(alpha2-hat)/x = 0.295-0.475 (all 24 stars). |
| 1b | Route-1 mapping itself (A6) | literature + structure of A.14 (A_(1) = -sigma'/(1+sigma) is a two-body orbital term; sigma' of a non-rotating spherical star has no orientation dependence, so it cannot produce a spin torque) | orbital alpha2-hat 1.78e-6 | orbital bound 1.8e-4: pass (x 0.0099) | **OPEN**: the 690-1110 x is not an observational exclusion; the spin test needs Route 2. |
| 1c | Conformal admixture a/b at fixed 1-gamma = x | admix: phi sourced by eps - 3p a/(a+b), TAL density x b/(2a+b); FEM, 24 stars | a/b = 300: 1.16e-9; 1000: 1.85e-10; 3000: 3.36e-10; threshold a/b >= 227 | J1738+0333 dipole: alpha0^2_eff = 1.87e-6 vs conformal cap 3.74e-6 (margin 2.0); J0337 SEP Delta = -5.3e-7 ... -6.7e-7 vs 2.3e-6; Cassini/MORE: 1-gamma = x by construction | **PASS of the Route-1 indicator (conditional)**: dipole and SEP rows scaled from the computed conformal row C of the off-shell gate package (factor alpha0^2_eff/x = 0.50), not recomputed. Cost: TAL becomes mostly a Brans-Dicke-type (conformal) coupling; the TAL-BD difference shrinks by b/(2a+b) <= 1/455. |
| 2a | Yukawa range itself | flat screened Poisson on the NS density | needs lambda <= 164-252 m | TAL window lambda >= 1.008e14 m | **FAIL** by 4.0e11 in lambda; at lambda_min the change is (R/lambda)^2 <= 1.9e-20. |
| 2b | Thin shell (chameleon / symmetron type) | shell-source model, FEM | passes for charge fraction f <= 2.34e-3, i.e. threshold potential Phi_th <= 2.96e-4 | Sun unscreened needs Phi_th >= 2.12e-6; J1738 dipole (NS screened, WD with U = 1.04e-5) needs Phi_th <= 2.16e-6 | **FAIL**: the joint window 2.12e-6 ... 2.16e-6 is 2 % wide, below the accuracy of the thin-shell model; no explicit potential solved. |
| 2c | Cubic galileon (Vainshtein), L = sqrt(-g)[X + k X box phi] | covariant flux derived with sympy (no phi''), test field on the GR star, healthy branch; FEM, 24 stars | rho_V = 1e2: 3.07e-10; 1e3: 1.87e-10; 1e4: 5.03e-10; 1e5: 1.59e-9; 3e5: 2.48e-9; threshold rho_V <= 1.02e5 g/cm^3 | Sun: change of grad phi at the surface 0.35 % (rho_V = 100), 0.035 % (1e3); 1 % needs rho_V >= 35 g/cm^3. J1738 dipole: far-field charges equal the linear ones (conserved flux), so unchanged from pure TAL (cap alphaY 9.90e-5 vs 4.70e-5, margin 2.11) | **PASS of the Route-1 indicator (conditional)** for 35 <~ rho_V <~ 1.0e5 g/cm^3 (Vainshtein radius of a NS 1.8e4 - 2.1e5 km). Strong-coupling scale Lambda = 0.86 meV (rho_V = 100) to 8.6 meV (1e5), i.e. 1/Lambda = 0.23 - 0.023 mm. |
| 3a | Cancellation by aether choice | FEM over c14 in [1e-9, 5.5e-6], c2 in {4e-6, 2.5e-5, 1e-4}, 6 stars | smallest worst 7.12e-7 (c14 = 1e-6, c2 = 1e-4) | all points linearly stable | **FAIL** (x 445). |
| 3b | Aether-scalar coupling c_i -> c_i (1 + b phi) | FEM with position-dependent c_i | cancelling b = 1.6e6 ... 4.1e7 (spread x 25); best common b: 1.13e-6 | - | **FAIL** (x 708); b ~ 1e7 is also unnatural. |
| 4a | Quadratic coupling B/2 = phi - phi^2/(2 phi*) | nonlinear scalar, FEM | phi* = 1.4e-7: 9.20e-8 | PPN beta: |beta - 1| ~ x^2/(2 phi*) <= 5e-5 needs phi* >= 1.4e-7 | **FAIL** (x 57). |
| 4b | Saturated coupling B/2 = s tanh(phi/s) (no phi^2 term, PPN beta unchanged) | nonlinear scalar (shooting), FEM | passes for s <= 1.54e-9 | Sun charge loss 0.06 % (s = 1e-9); **J1738 dipole**: NS charge drops to 0.13-0.43 % of linear, WD stays linear, dipole power x 30-48 vs pure TAL (margin 2.11) | **FAIL** (dipole x 14-23 over the cap). |
| 5 | Assumptions of Shao 2013 | text of 1307.2552 | - | CMB frame assumed; aether frame coincides with the cosmic frame in TAL, so this assumption holds | **no rescue**; the open point is the identification A6 (see 1b). |

Note on non-monotonic curves (fig1): the aether-only part is negative (-4.4e-10) and the suppressed TAL increment positive, so they partly cancel near the minimum.

## 2. Most promising path

1. **Route 2 decides the spin test** (other worker). Route 1 is only an indicator (1b).
2. If a rescue is needed: **cubic galileon (2c)** keeps the weak-field TAL coupling (Sun linear, 1-gamma = x unchanged within 0.035-0.35 %), leaves the pulsar scalar charges unchanged, and suppresses the NS interior phi by 2000-4000 x for rho_V ~ 1e3 g/cm^3. It adds one parameter (rho_V, equivalently Lambda ~ 2 meV) and the known galileon caveats: positivity/UV-completion obstruction (Adams et al. 2006, hep-th/0602178), superluminal perturbations inside the Vainshtein region, strong coupling below ~0.1 mm. Precedent for Vainshtein-type suppression of preferred-frame effects in another theory: Babichev, Deffayet & Esposito-Farèse 2011 (arXiv:1106.2538, PRD 84, 061502).
3. **Conformal admixture (1c)** passes but turns TAL into mostly Brans-Dicke; this removes the TAL-specific preferred-frame signature that distinguishes TAL from BD. That is a decision about the identity of the model.

## 3. Candidate first results (novelty checks: results/novelty_search.json; queries 2026-12-14)

Ranked by strength of evidence x novelty. "To our knowledge" means: no hit in the listed queries; Google Scholar and ADS were not searched by this run (ADS needs an API token; the earlier ADS browser search by the parent covered sigma' only).

| Rank | Result | Evidence | Prior-art search (hits) | Ready to package? |
|---|---|---|---|---|
| 1 | **No-go identity**: for matter on e^{-2a phi}[g + (1 - e^{-2b phi}) u u], the velocity-dependent energy of a body is dE_w = -[b/(2a+b)](1-gamma) m U w^2 (pure TAL: ratio -1). A measured 1-gamma fixes the preferred-frame matter coupling; with d(alpha2-hat)/x = 0.295-0.475 for 24 NS models. | exact sympy identity with assertions; strong-field ratio from the validated FEM | arXiv abs:aether AND abs:disformal 3 (none on this coupling); abs:aether AND abs:"scalar field" AND abs:"matter coupling" 0; INSPIRE a aether and a disformal and a matter 0; a aether and a scalar and a "preferred frame" and a "PPN" 0 | yes, independent of the sigma' caveat for the weak-field part; the strong-field ratio carries the sigma' caveat |
| 2 | **Vainshtein window for TAL**: 35 <~ rho_V <~ 1.0e5 g/cm^3 suppresses the Route-1 indicator below 1.6e-9 for all 24 stars while the Sun stays linear and pulsar charges are unchanged. | covariant flux (sympy) + FEM, 24 stars, --check | arXiv abs:aether AND abs:Vainshtein 1 (1107.1892, cosmology); abs:"Lorentz violation" AND abs:Vainshtein AND abs:pulsar 0; INSPIRE a aether and a Vainshtein and a pulsar 0. Idea-level precedent: 1106.2538 (TeVeS-type model). | after Route 2 and the sigma' correction, and after David decides on adding a galileon term |
| 3 | **Screening by NS-only suppression is excluded by the J1738+0333 dipole bound** (saturated coupling: dipole x 30-48; thin shell: window 2 %). | nonlinear scalar + gate-package charges | arXiv abs:"strong-field" AND abs:"preferred-frame" AND abs:screening 0; abs:aether AND abs:chameleon 0; INSPIRE a "preferred frame" and a screening and a pulsar 0 | yes as a negative result, same sigma' caveat for the alpha2-hat side; the dipole side does not depend on sigma' |
| 4 | Aether-choice and c_i(phi) cancellations fail (x 445, x 708); Yukawa range would need lambda <= 252 m. | FEM scans | arXiv abs:"second-order sensitivity" AND abs:aether 0; INSPIRE a "Einstein-aether" and a scalar and a "neutron star" and a sensitivit* 0 | as a section of a larger package |
| 5 | Documentation that Route 1 (A.14 orbital) is not the spin-precession alpha2-hat. | Shao 2013 text; structure of A.14 | arXiv abs:"spin precession" AND abs:"preferred frame" AND abs:"strong field" 0; INSPIRE fulltext "solitary pulsar" and aether and "spin precession" and "second-order sensitivity" 0 | yes as a remark; it is an argument, not a computation |

Crossref queries (relevance-ranked fuzzy matching, counts not topical) returned no paper on these topics in the top 5.

## 4. Decisions for David

* D1: Accept Route 1 as an indicator only (as the external review says) and wait for Route 2 before any rescue claim? (recommended)
* D2: If a rescue is needed, which model extension is acceptable: a cubic galileon term (one new scale, keeps TAL's weak-field identity) or a conformal admixture (no new scale, but TAL becomes mostly BD)?
* D3: Package now only the no-go identity (rank 1) and the negative screening results (rank 3), or wait for the corrected sigma' and package everything together?

No publication ZIP was built: the passing mechanisms pass an indicator whose observational mapping is not derived, relative to a sigma' that may change; by the brief, a package needs a genuine, verified PASS, and David asked for consultation before packaging.

---

# Magyar összefoglaló

**Két fenntartás minden ítélet előtt.** (1) Az 1. út csak modellen belüli feszültségjelző: Gupta és mtsai pálya-alfa2-kalapját (A.14) a magányos pulzárok spin-precessziós korlátjával veti össze; ez a megfeleltetés (A6) nincs levezetve, Shao és mtsai maguk is fenomenologikusnak nevezik. A pályakorláttal (1,8e-4) a TAL csatolt értéke (1,78e-6) megfelel. A valódi spin-teszt a 2. út (másik munkatárs). (2) Minden szám a jelenlegi sigma'-hoz képest érvényes; ha a hiányzó skalár boost-válasz tag bekerül, az ítéletek eltolódhatnak.

**Eredmények (24 csillag, 6 EOS x 4 tömeg):**
* Mezőátdefiniálás: nem segít (pontos no-go): dE_w = -[b/(2a+b)](1-gamma) m U w^2; tiszta TAL-nál a preferált-rendszer energia pontosan -(1-gamma) m U w^2.
* Yukawa-hatótáv: 252 m alatt kellene, a TAL-ablak 1,0e14 m felett van: BUKIK.
* Vékonyhéj (kaméleon): a J1738 dipólkorlát és a Nap együtt 2 %-os ablakot hagy, ez a modell pontossága alatt van: BUKIK.
* Köbös galileon (Vainshtein): 35 és 1,0e5 g/cm^3 közötti küszöbsűrűségnél mind a 24 csillag a 1,6e-9 alatt van, a Nap lineáris marad (0,035-0,35 %), a pulzártöltések változatlanok (dipól: 2,11-szeres tartalék): az 1. úti jelzőn ÁTMEGY (feltételesen). Új paraméter: rho_V (Lambda kb. 0,6-8,6 meV).
* Konform hozzákeverés (a/b >= 227): ÁTMEGY (feltételesen), J1738 tartalék 2,0, J0337 SEP rendben, de a TAL nagyrészt Brans-Dicke-szerűvé válik.
* Éter-választás: legjobb 7,1e-7 (445-szörös): BUKIK. c_i(1 + b phi): 708-szoros: BUKIK. Négyzetes csatolás: PPN-béta miatt 57-szeres: BUKIK. Telítődő csatolás: a 1,6e-9 alá menne, de a J1738 dipól 30-48-szorosára nő: BUKIK.

**Legígéretesebb út:** előbb a 2. út döntsön; ha mentés kell, a köbös galileon tartja meg legjobban a TAL gyenge-téri arcát.

**Elsőségi jelöltek** (keresések: results/novelty_search.json): 1) a no-go azonosság (1-gamma rögzíti a preferált-rendszer csatolást) - csomagolható; 2) a TAL Vainshtein-ablaka - a 2. út és a sigma'-javítás után; 3) a csak neutroncsillagot árnyékoló mechanizmusokat a J1738 dipól kizárja - csomagolható negatív eredményként. Ötlet szintű előzmény a 2.-hoz: 1106.2538 (TeVeS-típusú modell).

**Döntések Dávidnak:** D1 az 1. út csak jelző, várjunk a 2. útra? D2 ha kell mentés: galileon vagy konform hozzákeverés? D3 most csomagoljuk az 1. és 3. jelöltet, vagy a javított sigma' után mindent egyben?
