# Unified off-shell action gate for the TAL II-Fluid branch (2026-12-13)

**EN** — Research computation, not peer reviewed. Nothing from this package has been uploaded or published.

## Question
The r2 separation package (Zenodo 10.5281/zenodo.25159054) found s_TAL = s_BD/2 for the II-Fluid branch, using the on-shell rule "the scalar couples to ε". This package asks whether one off-shell action produces that source, fixes photons and clocks, and passes every present test with one α_Y that also lies in the r2 BepiColombo (MORE) window [1.885e-5, 9.900e-5].

## Result
- F1, the Brown off-shell fluid −√−g e^(−φ) ε(n) + J^μ V_μ, has on-shell Lagrangian +e^(−φ) p but scalar source e^(−φ) ε. The Tolman identity gives s_fluid = s_BD/2 for every equation of state (coupled field equations, SLy: 0.49999997).
- With minimal Maxwell and either clock model, F1 passes laboratory WEP (η(Ti,Pt) = 2.9e-32 at the benchmark α_Y = 4.699e-5), lunar laser ranging, Cassini, the six-pulsar set including J0337+1715, and the clock tests; combined cap α_Y ≤ 9.901e-5; surviving fraction of the MORE window 1.000. Benchmark predictions: 1 − γ = 7.48e-6, J0337 Δ = -6.51e-7 (conformal model: -1.30e-6); clock model C-b adds α_rs = -3.74e-6.
- Variants with a local microscopic origin fail or become Brans–Dicke: rest-mass coupling (lab cap 1.10e-10), internal-energy coupling (1.46e-7), photon coupling e^(−φ)F² (4.55e-11), vector-disformal metric F6-a (exact II-Fluid matter coupling, but GW170817 cap 2.86e-11), two conformal scalars (Brans–Dicke). F6-c (pressure form factor) passes with window fraction 0.526 but is a free fluid-level function (s/s_BD = 0.664 at threshold 2 ρ_sat). F2-p carries no MORE signal (needs α_Y ≥ 1.28e11).
- Verdict: actions that pass every test class and keep the TAL–BD difference: F1-a, F1-b, F2-s, F6-c. With a local microscopic origin: none. The II-Fluid separation is an effective, fluid-level prediction conditional on the declared action. This is a conditional result for the listed actions, not a general no-go. The BepiColombo r2 decision rule (Zenodo 10.5281/zenodo.25157418) is unchanged.

## Consistency matrix (one α_Y for all tests; details in the PDF, Tables 1–2)
| action | combined α_Y cap | window (lin) | s/s_BD | J0337 Δ (SLy) | local microscopic origin |
|---|---|---|---|---|---|
| C | 4.70e-5 | 0.351 | 1.000 | -1.30e-6 | yes |
| F1-a | 9.90e-5 | 1.000 | 0.500 | -6.51e-7 | no |
| F1-b | 9.90e-5 | 1.000 | 0.500 | -6.51e-7 | no |
| F2-s | 9.90e-5 | 1.000 | 0.500 | -6.51e-7 | no |
| F2-n | 1.10e-10 | 0.000 | 0.624 | -8.10e-7 | no |
| F2-u | 1.46e-7 | 0.000 | 2.747 | 1.04e-10 | no |
| F2-p | 6.95e-3 | 0.000 | 3.038 | 3.56e-12 | no |
| F3-g | 4.55e-11 | 0.000 | 0.500 | -6.49e-7 | no |
| F6-a | 2.86e-11 | 0.000 | 0.500 | -6.51e-7 | yes |
| F6-b | 4.55e-11 | 0.000 | 0.500 | -6.49e-7 | yes |
| F6-c | 6.10e-5 | 0.526 | 0.664 | -8.65e-7 | no |
| F6-d | 4.70e-5 | 0.351 | 1.000 | -1.30e-6 | yes |
| A | 1.01e-12 | 0.000 | -- | -- | yes |
| B | 9.09e-13 | 0.000 | -- | -- | yes |
| B' | 1.35e-10 | 0.000 | -- | -- | yes |

## Reproduce
    python3 tal_offshell_action_gate.py              # writes the JSON, CSV and PNG outputs (about 65 s)
    python3 tal_offshell_action_gate.py --check      # recompute in a temporary folder, byte comparison
    python3 tal_offshell_action_gate.py --check-tol  # unit tests + relative tolerance 1e-9, NaN-safe
    python3 build_docs.py [--check]                  # LaTeX -> PDF (EN, HU), fixed timestamps
    python3 build_texts.py [--check | --package]     # texts; --package writes SHA256SUMS and the ZIP
Requirements: Python 3 with numpy, scipy, sympy, matplotlib; pdflatex (TeX Live) with babel-magyar and lmodern.
On the machine that wrote them the checks printed: "check: 17/17 files byte-identical", "unit tests: 22 passed", "check-tol: 17/17 files agree", "docs check: 4/4 files byte-identical". On another CPU or library build use --check-tol.

## Limitations
Illustrative laboratory densities; uniform-sphere Earth and Moon self-energies (LLR uses the published difference); n = 3 polytrope Sun; cold Newtonian white dwarfs; F2-n uses m = m_u; the F6-a light-speed bound depends on the cosmological history of φ; preferred-frame effects of vector variants not quantified; charges linear in α0.

## Files
- README.md
- LICENSE_NOTICE.txt
- tal_offshell_action_gate.py
- gate_figures.py
- build_docs.py
- build_texts.py
- offshell_gate_numbers.json
- consistency_matrix.csv
- body_charges.csv
- ns_charges.csv
- pulsar_caps.csv
- formfactor_scan.csv
- lab_charges.csv
- fig1_consistency_matrix_EN.png
- fig1_consistency_matrix_HU.png
- fig2_alphaY_caps_EN.png
- fig2_alphaY_caps_HU.png
- fig3_pulsar_sep_EN.png
- fig3_pulsar_sep_HU.png
- fig4_body_charges_EN.png
- fig4_body_charges_HU.png
- fig5_formfactor_EN.png
- fig5_formfactor_HU.png
- tal_offshell_action_gate_EN.tex
- tal_offshell_action_gate_HU.tex
- tal_offshell_action_gate_EN.pdf
- tal_offshell_action_gate_HU.pdf
- inputs/INPUT_SOURCES.txt
- inputs/r2/tal_vs_bd_numbers.json
- inputs/r2/part1_action_audit.json
- inputs/code/eosfam.py
- inputs/code/tvb_core.py
- inputs/results/truth_eos.json
- inputs/data/raw/eft_band_hebeler2013_from_prior_package.json
- inputs/matter_audit_r2/matter_audit_numbers.json
- inputs/nist_isotopes.json

The Zenodo/Academia metadata file ZENODO_ACADEMIA_METADATA_EN_HU.txt is kept beside the ZIP and is not part of it.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

---

# Egységes off-shell hatáskapu a TAL II-Fluid ágához (2026-12-13)

**HU** — Kutatási számítás, nem lektorált. A csomagból semmi nincs feltöltve vagy közzétéve.

## Kérdés
Az r2 szétválasztási csomag (Zenodo 10.5281/zenodo.25159054) a II-Fluid ágra s_TAL = s_BD/2-t talált, azzal az on-shell szabállyal, hogy „a skalár ε-hoz csatol”. Ez a csomag azt vizsgálja, hogy létezik-e egyetlen off-shell hatás, amely ezt a forrást adja, rögzíti a fotonokat és az órákat, és minden mai teszten átmegy egyetlen α_Y-nal, amely az r2 BepiColombo (MORE) ablakba is esik: [1,885e-5; 9,900e-5].

## Eredmény
- F1, a Brown-féle off-shell folyadék, −√−g e^(−φ) ε(n) + J^μ V_μ, on-shell Lagrange-sűrűsége +e^(−φ) p, skalárforrása viszont e^(−φ) ε. A Tolman-azonosság minden állapotegyenletre s_fluid = s_BD/2-t ad (csatolt téregyenletek, SLy: 0,49999997).
- Minimális Maxwell-taggal és bármelyik óramodellel F1 átmegy a laboratóriumi WEP-en (η(Ti,Pt) = 2,9e-32 az α_Y = 4,699e-5 referenciapontban), a holdlézeres távmérésen, a Cassini-teszten, a hatpulzáros készleten (J0337+1715-tel) és az órateszteken; együttes korlát α_Y ≤ 9,901e-5; a MORE-ablak megmaradó hányada 1,000. Jóslatok a referenciapontban: 1 − γ = 7,48e-6, J0337 Δ = -6,51e-7 (konform modell: -1,30e-6); a C-b óramodell ehhez α_rs = -3,74e-6-t ad.
- A lokális mikroszkopikus eredetű változatok elbuknak vagy Brans–Dicke-re esnek vissza: nyugalmitömeg-csatolás (laborkorlát 1,10e-10), belsőenergia-csatolás (1,46e-7), e^(−φ)F² fotoncsatolás (4,55e-11), F6-a vektor-diszform metrika (pontos II-Fluid anyagcsatolás, de GW170817-korlát 2,86e-11), két konform skalár (Brans–Dicke). F6-c (nyomásfüggő formafaktor) 0,526 ablakhányaddal átmegy, de szabad, folyadékszintű függvény (s/s_BD = 0,664 a 2 ρ_sat küszöbnél). F2-p nem ad MORE-jelet (ehhez α_Y ≥ 1,28e11 kellene).
- Ítélet: minden tesztosztályon átmenő és a TAL–BD különbséget megtartó hatások: F1-a, F1-b, F2-s, F6-c. Lokális mikroszkopikus eredetű ezek közül: egy sem. A II-Fluid szétválasztás a deklarált hatástól feltételesen függő, effektív, folyadékszintű jóslat. Ez a felsorolt hatásokra vonatkozó feltételes eredmény, nem általános tiltó tétel. A BepiColombo r2 döntési szabály (Zenodo 10.5281/zenodo.25157418) változatlan.

## Konzisztenciamátrix (minden teszthez egyetlen α_Y; részletek a PDF 1–2. táblázatában)
| hatás | együttes α_Y-korlát | ablak (lin) | s/s_BD | J0337 Δ (SLy) | lokális mikroszkopikus eredet |
|---|---|---|---|---|---|
| C | 4,70e-5 | 0,351 | 1,000 | -1,30e-6 | igen |
| F1-a | 9,90e-5 | 1,000 | 0,500 | -6,51e-7 | nem |
| F1-b | 9,90e-5 | 1,000 | 0,500 | -6,51e-7 | nem |
| F2-s | 9,90e-5 | 1,000 | 0,500 | -6,51e-7 | nem |
| F2-n | 1,10e-10 | 0,000 | 0,624 | -8,10e-7 | nem |
| F2-u | 1,46e-7 | 0,000 | 2,747 | 1,04e-10 | nem |
| F2-p | 6,95e-3 | 0,000 | 3,038 | 3,56e-12 | nem |
| F3-g | 4,55e-11 | 0,000 | 0,500 | -6,49e-7 | nem |
| F6-a | 2,86e-11 | 0,000 | 0,500 | -6,51e-7 | igen |
| F6-b | 4,55e-11 | 0,000 | 0,500 | -6,49e-7 | igen |
| F6-c | 6,10e-5 | 0,526 | 0,664 | -8,65e-7 | nem |
| F6-d | 4,70e-5 | 0,351 | 1,000 | -1,30e-6 | igen |
| A | 1,01e-12 | 0,000 | -- | -- | igen |
| B | 9,09e-13 | 0,000 | -- | -- | igen |
| B' | 1,35e-10 | 0,000 | -- | -- | igen |

## Reprodukálás
    python3 tal_offshell_action_gate.py              # JSON-, CSV- és PNG-kimenetek (kb. 65 s)
    python3 tal_offshell_action_gate.py --check      # újraszámolás ideiglenes mappában, bájtos összevetés
    python3 tal_offshell_action_gate.py --check-tol  # egységtesztek + 1e-9 relatív tolerancia, NaN-biztos
    python3 build_docs.py [--check]                  # LaTeX -> PDF (EN, HU), rögzített időbélyegek
    python3 build_texts.py [--check | --package]     # szövegek; a --package írja a SHA256SUMS-t és a ZIP-et
Követelmények: Python 3 (numpy, scipy, sympy, matplotlib); pdflatex (TeX Live) babel-magyar és lmodern csomaggal.
Az író gépen az ellenőrzések kimenete: „check: 17/17 files byte-identical”, „unit tests: 22 passed”, „check-tol: 17/17 files agree”, „docs check: 4/4 files byte-identical”. Más CPU-n vagy könyvtárverzióval a --check-tol használandó.

## Korlátok
Szemléltető laboratóriumi sűrűségek; a Föld és a Hold sajátenergiája homogén gömbként (az LLR a publikált különbséget használja); a Nap n = 3 politróp; hideg newtoni fehér törpék; F2-n m = m_u-val; az F6-a fénysebesség-korlátja φ kozmológiai történetétől függ; a vektorváltozatok preferáltrendszer-hatásai nincsenek számszerűsítve; a töltések α0-ban lineárisak.

## Fájlok
A fájllista az angol részben található; a(z) ZENODO_ACADEMIA_METADATA_EN_HU.txt Zenodo/Academia-metaadatfájl a ZIP mellett van, nem része annak.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
