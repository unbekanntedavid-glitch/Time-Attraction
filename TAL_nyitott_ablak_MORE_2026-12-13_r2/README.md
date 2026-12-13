# TAL H-noV: open (λ, α_Y) window and BepiColombo MORE interpretation protocol (r2) / nyitott (λ, α_Y) ablak és BepiColombo MORE értelmezési protokoll (r2)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

Author / Szerző: David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · 2026-12-13

**Version r2 / r2 változat.**

EN: r2 revises r1 (r1 folder and zip are unchanged). (i) The MORE classification is now an exhaustive, mutually exclusive 8-band partition of x = 1−γ̂ on (−∞, +∞) with no gaps and no overlaps, asserted in code for σ = 1.0, 1.2, 2.0·10^-6. (ii) Results between 2σ and 3σ are named cases (2 negative, 4 positive; indecisive, no claim) instead of an unnamed "Case 0". (iii) Point estimates above the conservative 6-pulsar ceiling, x_c < x < x_c+3σ, are Case 5c and are no longer lumped with point estimates inside the ceiling (5a standard, 5b conservative). Renumbering: r1 Case 4 → r2 Case 3; r1 2a/2b/2c → 5a/5b/5c; r1 Case 3 → Case 6. All bounds, ceilings and figures 1–2 are numerically identical to r1; Figure 3, Table 3 (new Table 3b), more_decision_table.csv, the JSON keys (case5_examples, case6_window, partition_check) and both PDFs changed.

HU: az r2 az r1 javítása (az r1 mappa és zip érintetlen). (i) A MORE-osztályozás az x = 1−γ̂ számegyenes (−∞, +∞) hézag és átfedés nélküli, kimerítő felosztása 8 sávra; ezt a kód a σ = 1,0; 1,2; 2,0·10^-6 értékekre ellenőrzi. (ii) A 2σ és 3σ közötti eredmények névvel ellátott esetek (2. negatív, 4. pozitív; eldöntetlen, nincs állítás) a megnevezetlen „0. eset” helyett. (iii) A konzervatív 6 pulzáros plafon feletti pontbecslések, x_c < x < x_c+3σ, külön 5c esetet alkotnak, és már nincsenek egy kalap alatt a plafonon belüli pontbecslésekkel (5a standard, 5b konzervatív). Átszámozás: r1 4. eset → r2 3. eset; r1 2a/2b/2c → 5a/5b/5c; r1 3. eset → 6. eset. A korlátok, plafonok és az 1–2. ábra számszerűen azonosak az r1-ével; a 3. ábra, a 3. táblázat (új 3b), a more_decision_table.csv, a JSON-kulcsok (case5_examples, case6_window, partition_check) és mindkét PDF megváltozott.

---

## English

**What this package does.** It maps the part of the (λ, α_Y) plane that published data still allow for the linear TAL H-noV scalar-tensor branch (DEF/JFBD form, α_0 = −sqrt(α_Y/4π), β_0 = 0) for λ from 1e-6 m to 1e22 m, and fixes a four-case protocol for reading the future BepiColombo MORE γ measurement (Mercury orbit insertion 21 Nov 2026, module separation 9 Dec 2026, science operations from April 2027). It builds on Step A (6-pulsar caps) and Step B r2 (pre-registration, DOI 10.5281/zenodo.25154786, concept DOI 10.5281/zenodo.22983681); both were used read-only.

**Key results (all numbers from outputs/tal_open_window_more_numbers.json):**
- Exact normalisation: α_Yuk = α_0² = α_Y/(4π) = 0.0795774715·α_Y. The alternative α_Y/(2π) would double 1−γ relative to Step A and is rejected (sympy check).
- Shapiro delay: the Yukawa pieces of h_00 and h_ij (each ∝ 2K_0(b/λ)) cancel on the light path; finite range enters only via the Keplerian GM calibration: 1−γ_fit = 2α_Yuk·e^(−r_cal/λ)/(1+α_Yuk·e^(−r_cal/λ)). No impact-parameter dependence.
- Binding bounds: none digitized at 1–2 µm; sub-mm 2.24·10^-6–2.82·10^-3 m; AHN 2003 compilation 3.16·10^-3–1.00·10^13 m (deepest α_Y,max = 7.53·10^-10 at λ = 2.51·10^8 m); 6 pulsars from 1.12·10^13 m upward.
- Long-range open window for linear H-noV: 0 < α_Y ≤ 4.6994·10^-5 (standard), 8.0276·10^-5 (conservative), 4.3211·10^-5 (without H4). In H-noV the range in interplanetary space is λ_ρ = 5.85·10^25 m at that cap, so all Solar-System and pulsar tests are in this long-range limit.
- Ceiling at key scales:
  - 10 µm (λ = 1.00·10^-5 m): α_Y,max = 3.882·10^4 (sub-mm)
  - 1 mm (λ = 1.00·10^-3 m): α_Y,max = 1.731·10^-2 (sub-mm)
  - 1 m (λ = 1.00 m): α_Y,max = 3.239·10^-2 (AHN 2003 Fig. 4)
  - 1 km (λ = 1.00·10^3 m): α_Y,max = 7.465·10^-3 (AHN 2003 Fig. 4)
  - Earth–Moon (LLR) (λ = 3.84·10^8 m): α_Y,max = 8.768·10^-10 (AHN 2003 Fig. 4)
  - 1 AU (λ = 1.50·10^11 m): α_Y,max = 3.819·10^-8 (AHN 2003 Fig. 4)
  - J2222 dipole cutoff (λ = 1.01·10^13 m): α_Y,max = 4.010·10^-5 (AHN 2003 Fig. 4)
  - 10^15 m (λ = 1.00·10^15 m): α_Y,max = 4.699·10^-5 (6 pulsars)
  - 10^22 m (λ = 1.00·10^22 m): α_Y,max = 4.699·10^-5 (6 pulsars)
- Pulsar cutoff scales λ_cut:
  - J0337+1715 (static SEP, outer a): 1.7653·10^11 m
  - J1738+0333 (dipole): 1.4626·10^12 m
  - J0348+0432 (dipole): 4.2224·10^11 m
  - J2222-0137 (dipole): 1.0083·10^13 m
  - J1909-3744 (dipole): 6.3216·10^12 m
  - J0737-3039A/B (dipole): 4.2153·10^11 m
- MORE null result (95%, γ̂ = 1, λ ≫ 1 AU): α_Y ≤ 1.2566·10^-5 / 1.5080·10^-5 / 2.5133·10^-5 for σ_γ = 1.0 / 1.2 / 2.0·10^-6; with σ_γ = 1.0·10^-6 MORE would bind from 6.31·10^12 m upward.
- MORE cases (x = 1−γ̂; an exhaustive, mutually exclusive partition of the whole real line, 8 bands): (1) x ≤ −3σ: long-range H-noV falsified; (2) −3σ < x ≤ −2σ: indecisive negative hint, no claim; (3) |x| < 2σ: null result, new bound; (4) 2σ ≤ x < 3σ: indecisive positive hint, no claim; (5a) 3σ ≤ x ≤ x_s = 7.479·10^-6: detection, point estimate inside the standard 6-pulsar ceiling; (5b) x_s < x ≤ x_c = 1.278·10^-5: detection, inside the conservative ceiling only; (5c) x_c < x < x_c+3σ: detection whose point estimate lies ABOVE the conservative ceiling and is only statistically still compatible (< 3σ); (6) x ≥ x_c+3σ: at least 3σ above the conservative ceiling, no linear finite-range window (required/ceiling ≥ 1.23), needs a nonlinear or screened extension. In 5a–5c: α_Y = 4πx/(2−x).
- MICROSCOPE does not constrain the universal TAL coupling (η = 0). LLR Nordtvedt (η = 1−γ) is weaker than Cassini. β = 1 as in Brans–Dicke, so β cannot separate the two. No detection is claimed.

**Verification:** pulsar joint reproduces Step A (max. rel. dev. 2.3·10^-10); r2 sub-mm/AHN values reproduced exactly; α_Yuk = 1 edge 38.57 µm vs 38.6 µm quoted by Lee et al. 2020; K_0 identity 1.8·10^-15; `--check` of all four scripts byte-identical (outputs, figures, .tex and PDF, README/metadata); `sha256sum -c SHA256SUMS` passes.

**Files:** `tal_open_window_more_r2_EN.pdf`, `tal_open_window_more_r2_HU.pdf` (and their .tex sources); `figures/` (EN and HU versions); `outputs/` (CSV/JSON); `tal_open_window_more.py` (with `--check`), `make_figures.py`, `build_docs.py`, `build_texts.py`, `repro_check.py`, `templates/`; `inputs/` (SHA-256-pinned copies, see `inputs/INPUT_SOURCES.txt`); `ZENODO_ACADEMIA_METADATA_EN_HU.txt`; `LICENSE_NOTICE.txt`; `SHA256SUMS`.

**Reproduce:** `python3 tal_open_window_more.py && python3 tal_open_window_more.py --check && python3 make_figures.py && python3 build_docs.py && python3 build_texts.py` (Python 3 with numpy, scipy, sympy, matplotlib; XeLaTeX with DejaVu fonts).

---

## Magyar

**Mit tartalmaz a csomag?** Feltérképezi, hogy a publikált adatok a (λ, α_Y) sík mely részét engedik még meg a lineáris TAL H-noV skalár-tenzor ág számára (DEF/JFBD alak, α_0 = −sqrt(α_Y/4π), β_0 = 0) λ = 1e-6 m és 1e22 m között, és négyesetes protokollt rögzít a BepiColombo MORE jövőbeli γ-mérésének olvasására (Merkúr körüli pályára állás 2026. nov. 21., modulszétválás 2026. dec. 9., tudományos mérések 2027 áprilisától). Az A lépésre (6 pulzáros plafonok) és a B lépés r2-re (előregisztráció, DOI 10.5281/zenodo.25154786, gyűjtő-DOI 10.5281/zenodo.22983681) épül; mindkettőt csak olvasva használtuk.

**Fő eredmények (minden szám az outputs/tal_open_window_more_numbers.json fájlból):**
- Pontos normálás: α_Yuk = α_0² = α_Y/(4π) = 0,0795774715·α_Y. Az α_Y/(2π) változat az A lépéshez képest megkétszerezné az 1−γ-t, ezért elvetjük (sympy-ellenőrzés).
- Shapiro-késleltetés: a h_00 és h_ij Yukawa-darabjai (mindkettő ∝ 2K_0(b/λ)) a fénypályán kiejtik egymást; a véges hatótáv csak a Kepler-féle GM-kalibráción át lép be: 1−γ_fit = 2α_Yuk·e^(−r_cal/λ)/(1+α_Yuk·e^(−r_cal/λ)). Nincs ütközésiparaméter-függés.
- Kötő korlátok: 1–2 µm között nincs digitalizált korlát; szub-mm 2,24·10^-6–2,82·10^-3 m; AHN 2003 összeállítás 3,16·10^-3–1,00·10^13 m (legmélyebb α_Y,max = 7,53·10^-10, λ = 2,51·10^8 m); 6 pulzár 1,12·10^13 m felett.
- Nagy hatótávú nyitott ablak a lineáris H-noV-ra: 0 < α_Y ≤ 4,6994·10^-5 (standard), 8,0276·10^-5 (konzervatív), 4,3211·10^-5 (H4 nélkül). A H-noV-ban a hatótáv a bolygóközi térben ennél a plafonnál λ_ρ = 5,85·10^25 m, így minden naprendszerbeli és pulzáros teszt ebben a határesetben van.
- Plafon kulcsskálákon:
  - 10 µm (λ = 1,00·10^-5 m): α_Y,max = 3,882·10^4 (szub-mm)
  - 1 mm (λ = 1,00·10^-3 m): α_Y,max = 1,731·10^-2 (szub-mm)
  - 1 m (λ = 1,00 m): α_Y,max = 3,239·10^-2 (AHN 2003 4. ábra)
  - 1 km (λ = 1,00·10^3 m): α_Y,max = 7,465·10^-3 (AHN 2003 4. ábra)
  - Föld–Hold (LLR) (λ = 3,84·10^8 m): α_Y,max = 8,768·10^-10 (AHN 2003 4. ábra)
  - 1 CsE (λ = 1,50·10^11 m): α_Y,max = 3,819·10^-8 (AHN 2003 4. ábra)
  - J2222 dipól-levágás (λ = 1,01·10^13 m): α_Y,max = 4,010·10^-5 (AHN 2003 4. ábra)
  - 10^15 m (λ = 1,00·10^15 m): α_Y,max = 4,699·10^-5 (6 pulzár)
  - 10^22 m (λ = 1,00·10^22 m): α_Y,max = 4,699·10^-5 (6 pulzár)
- Pulzár-levágási skálák λ_cut:
  - J0337+1715 (statikus SEP, külső a): 1,7653·10^11 m
  - J1738+0333 (dipól): 1,4626·10^12 m
  - J0348+0432 (dipól): 4,2224·10^11 m
  - J2222-0137 (dipól): 1,0083·10^13 m
  - J1909-3744 (dipól): 6,3216·10^12 m
  - J0737-3039A/B (dipól): 4,2153·10^11 m
- MORE-nullmérés (95%, γ̂ = 1, λ ≫ 1 CsE): α_Y ≤ 1,2566·10^-5 / 1,5080·10^-5 / 2,5133·10^-5, ha σ_γ = 1,0 / 1,2 / 2,0·10^-6; σ_γ = 1,0·10^-6 mellett a MORE 6,31·10^12 m felett lenne a kötő korlát.
- MORE-esetek (x = 1−γ̂; az egész számegyenes hézag és átfedés nélküli felosztása, 8 sáv): (1) x ≤ −3σ: a nagy hatótávú H-noV cáfolva; (2) −3σ < x ≤ −2σ: eldöntetlen negatív eltérés, nincs állítás; (3) |x| < 2σ: nulleredmény, új korlát; (4) 2σ ≤ x < 3σ: eldöntetlen pozitív eltérés, nincs állítás; (5a) 3σ ≤ x ≤ x_s = 7,479·10^-6: kimutatás, a pontbecslés a standard 6 pulzáros plafonon belül; (5b) x_s < x ≤ x_c = 1,278·10^-5: kimutatás, csak a konzervatív plafonon belül; (5c) x_c < x < x_c+3σ: kimutatás, amelynek pontbecslése a konzervatív plafon FELETT van, és csak statisztikailag összeférhető (< 3σ); (6) x ≥ x_c+3σ: legalább 3σ-val a konzervatív plafon felett, lineáris véges hatótávú ablak nincs (szükséges/plafon ≥ 1,23), nemlineáris vagy árnyékolt kiterjesztés kellene. Az 5a–5c esetben α_Y = 4πx/(2−x).
- A MICROSCOPE nem korlátozza az univerzális TAL-csatolást (η = 0). Az LLR Nordtvedt-teszt (η = 1−γ) gyengébb a Cassininál. β = 1, mint a Brans–Dicke-elméletben, így β nem választja szét a kettőt. Jelkimutatást nem állítunk.

**Ellenőrzés:** a pulzáros közös becslés visszaadja az A lépést (max. rel. eltérés 2,3·10^-10); az r2 szub-mm/AHN értékei pontosan visszajönnek; az α_Yuk = 1 él 38,57 µm, szemben a Lee et al. 2020 által közölt 38,6 µm-rel; K_0-azonosság 1,8·10^-15; mind a négy szkript `--check` módja bájtra azonos eredményt ad (kimenetek, ábrák, .tex és PDF, README/metaadat); a `sha256sum -c SHA256SUMS` hibátlan.

**Fájlok:** `tal_open_window_more_r2_EN.pdf`, `tal_open_window_more_r2_HU.pdf` (és .tex forrásaik); `figures/` (EN és HU változat); `outputs/` (CSV/JSON); `tal_open_window_more.py` (`--check` móddal), `make_figures.py`, `build_docs.py`, `build_texts.py`, `repro_check.py`, `templates/`; `inputs/` (SHA-256-tal rögzített másolatok, lásd `inputs/INPUT_SOURCES.txt`); `ZENODO_ACADEMIA_METADATA_EN_HU.txt`; `LICENSE_NOTICE.txt`; `SHA256SUMS`.

**Újrafuttatás:** `python3 tal_open_window_more.py && python3 tal_open_window_more.py --check && python3 make_figures.py && python3 build_docs.py && python3 build_texts.py`.
