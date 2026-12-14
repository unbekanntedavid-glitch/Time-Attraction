TAL mikroszkopikus hatás / TAL microscopic action — 2026-12-14
==============================================================

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

Author / Szerző: David Szabolcsi (Szabolcsi Dávid), ORCID: 0009-0005-6300-074X

-------------------------------------------------------------------------------
ENGLISH
-------------------------------------------------------------------------------

Chronology (stated first). The priority pre-registration for classifying the real
BepiColombo/MORE result is Zenodo 10.5281/zenodo.25154786 (2026-12-13 12:56:24 UTC = 13:56:24 CET);
the eight-band pre-registration 10.5281/zenodo.25157418 is secondary. Neither is changed or
reinterpreted here. The action below is a candidate microscopic completion of the
U2-Y frame, written after both pre-registrations; it must not be used to re-sort
their bands. There is no positive TAL observation, and no prediction is drawn from a
failed fit.

The action (signature -+++, x0 = ct, x = alpha_Y/4pi = 3.740e-6 at alpha_Y = 4.699e-5):
  S = S_g + S_phi + S_ae + S_SM[g~, e~; psi, A] (+ S_EM')
  S_g   = c^3/(16 pi G) Int sqrt(-g) R
  S_phi = -c^3/(2 alpha_Y G) Int sqrt(-g) [ (d phi)^2 + phi^2/lambda^2 ]
  S_ae  = c^3/(16 pi G) Int sqrt(-g) [ -K^{ab}_{mn} D_a u^m D_b u^n + lambda_u (u.u + 1) ],
          K = c1 g g + c2 dd + c3 dd - c4 u u g
  g~    = g + (1 - exp(-2 phi)) u (x) u,  e~^0 = exp(-phi) (-u),  sqrt(-g~) = exp(-phi) sqrt(-g)
  S_SM  = all Standard-Model fields (Dirac fermions through the tetrad e~, gauge fields,
          Higgs, Yukawa terms) with every index contracted with g~
  S_EM' = optional: -(f(phi) - 1)/(4 mu0) F^2 - theta(phi)/(4 mu0) F F~,
          f = exp(beta phi), theta = theta_1 phi; Delta alpha/alpha = -beta Delta phi

Results.
  * Fluid limit: exactly the II-Fluid source exp(-phi) eps of the gate; s = s_BD/2
    (36 sympy assertions in micro_action.py). All clocks tick in g~ proper time.
  * U2-Y numbers from the action: 1 - gamma = 3.740e-6, weak-field alpha_1 = -1.50e-5,
    J0337 Delta = -6.511e-7, c_GW - c_EM = 7.08e-18, eta(Ti,Pt) = 2.88e-32.
  * Extra EM coupling: MICROSCOPE |beta| <= 9.67e-7, atomic clocks |beta| <= 9.63e-3;
    parity-odd |theta_1| <~ 4.59e12 (effectively untested). Neither term is required.
  * Radiative beta (computed, 16 sympy assertions in micro_action_ext.py):
    matter loops with a g~-covariant regulator give beta = 0 exactly (constant phi is a
    coordinate change of g~). A g-defined matter cutoff gives beta = 1.06e-3
    (fermions only 3.10e-3), 1101 times the MICROSCOPE bound: excluded. Graviton
    loops with a hard cutoff give beta = 3.17e-3 at the reduced Planck mass (3275 times
    the bound); they stay below the bound for Lambda < 4.26e16 GeV, and in dimensional
    regularisation beta ~ 1.2e-33. Generated |theta_1| <~ 9.75e-8.
  * Strong field with aether neutron-star sensitivities (Gupta et al. 2021, Eq. 80, A.14):
    sigma_NS(J1738, SLy) = 1.95e-6 (alternative reading 1.64e-6); alpha_1-hat
    J1738 = -1.103e-5 (range -1.64e-5 to -1.03e-5), J1909 = -1.018e-5 (range
    -1.59e-5 to -9.41e-6; without sensitivities -2.82e-5 would fail): pass,
    robust for |sigma'| < 1.29e-4. alpha_2-hat stays open: it needs |sigma'| < 1.56e-9,
    and sigma' has not been computed. alpha_Y <= 6.596e-5 (J1909).
  * Free parameters: lambda (range 1.008e14 m to at least 3.086e18 m; vacuum energy
    on g~ gives 7.0e28 m, so nothing in the action fixes it) and alpha_Y in (0, 6.596e-5].
    3.770e-5 is the MORE 3-sigma threshold, not a data bound.
  * Detectability: MORE 1 - gamma at 4.9 sigma (range 3.9 to 6.9) with the
    projected formal sigma_gamma = 7.6e-7 (Schettino et al. 2018); a null result excludes
    alpha_Y > 1.91e-5. MORE alpha_1: 20 to 70 sigma. Pulsar alpha_1-hat now
    0.97 sigma. NS-WD dipole kappa_D = 3.74e-6: 0.022 sigma. GW dipole: BBH 0,
    BNS B = 3.35e-11, NS-BH 1.35e-7. J0337: 1.28 sigma from the current centre.
    beta: eta <= 1e-17 reaches |beta| = 2.77e-9, a Th-229 clock 5.49e-8.
  * Test list: 29 rows; 21 pass, 1 prediction, 3 constrained,
    2 parameter, 2 open, 0 conditional; none fails.

Files.
  tal_micro_action_EN.pdf / _HU.pdf  report (13 / 13 pages) and LaTeX sources
  micro_action.py       action, U2-Y numbers, aether, EM terms, test list, figures 1-5;
                        calls micro_action_ext.py; --check, --check-tol, --unit-test
  micro_action_ext.py   radiative beta, NS sensitivities, parameters, detectability,
                        figures 6-8; --check, --check-tol, --unit-test
  tolcompare.py         comparison policy: observables relative 1e-9; residual fields
                        absolute 1e-9; PNG pixels and metadata
  build_docs.py, docs_ext.py   rebuild the PDFs (--check); build_texts.py rebuilds texts
  micro_action_numbers.json, ext_numbers.json, test_table.csv, beta_bounds.csv,
  em_charges.csv, theta_scan.csv, clock_modulation.csv, radiative_beta.csv,
  alpha1hat_strong.csv, detectability.csv, fig1..fig8 (EN and HU PNG)
  detectability.csv columns: for dipole_nswd, pred_lo/pred_hi are Pdot_dip of J1738/J0348
  and significance_lo/hi their significances; for beta_clocks, alt_projected_lo is the
  Th-229 projection.
  inputs/               read-only copies of the gate and u-frame inputs (inputs/INPUT_SOURCES.txt)
  SHA256SUMS            checksums of every file in the ZIP

How to run (Python 3 with numpy, scipy, sympy, matplotlib; pdflatex for the PDFs):
  1. Open a terminal in this folder.
  2. python3 micro_action.py --check          (expected: 26/26 files byte-identical)
  3. python3 micro_action.py --check-tol      (expected: 26/26 files agree)
  4. python3 micro_action.py --unit-test      (expected: 23 passed)
  5. python3 micro_action_ext.py --check      (expected: 10/10 files byte-identical)
  6. python3 micro_action_ext.py --check-tol  (expected: 10/10 files agree)
  7. python3 micro_action_ext.py --unit-test  (expected: 10 passed)
  8. python3 build_docs.py --check            (expected: 4/4 files byte-identical)
  9. sha256sum -c SHA256SUMS                  (expected: every line OK)
Byte identity depends on library versions; --check-tol is the portable check.

Related records: 10.5281/zenodo.25154786 (priority pre-registration), 10.5281/zenodo.25157418 (secondary eight-band
pre-registration), 10.5281/zenodo.25159054 (separation package r2), 10.5281/zenodo.25165325 (off-shell action gate).

-------------------------------------------------------------------------------
MAGYAR
-------------------------------------------------------------------------------

Időrend (elsőként). A valódi BepiColombo/MORE-eredmény besorolásának elsőbbségi
előregisztrációja a Zenodo 10.5281/zenodo.25154786 (2026-12-13 12:56:24 UTC = 13:56:24 CET); a
nyolcsávos előregisztráció (10.5281/zenodo.25157418) másodlagos. Egyiket sem módosítjuk és nem
értelmezzük át. Az alábbi hatás az U2-Y keret jelölt mikroszkopikus kiegészítése, mindkét
előregisztráció után írva; a sávok utólagos átrendezésére nem használható. Pozitív
TAL-megfigyelés nincs, és bukott illesztésből nem vezetünk le jóslatot.

A hatás: lásd az angol részt (a képletek azonosak). Röviden: Einstein–Hilbert gravitáció,
Yukawa-tömegű phi skalár, c1–c4 csatolású éter lambda_u multiplikátorral, és minden
Standard Modell-mező a g~ = g + (1 - exp(-2 phi)) u (x) u metrikán; opcionálisan
f(phi) F^2 (f = exp(beta phi)) és theta_1 phi F F~.

Eredmények.
  * Folyadékhatár: pontosan a kapu II-Fluid forrása, exp(-phi) eps; s = s_BD/2
    (36 sympy-állítás). Minden óra g~ sajátidejében jár.
  * U2-Y számok: 1 - gamma = 3,740e-6, gyenge téri alpha_1 = -1,50e-5, J0337 Delta = -6,511e-7,
    c_GW - c_EM = 7,08e-18, eta(Ti,Pt) = 2,88e-32.
  * Extra EM-csatolás: MICROSCOPE |beta| <= 9,67e-7, atomórák |beta| <= 9,63e-3;
    paritássértő |theta_1| <~ 4,59e12 (gyakorlatilag teszteletlen). Egyik sem szükséges.
  * Sugárzási beta (kiszámolva, 16 sympy-állítás): g~-kovariáns regularizálású
    anyaghurkok egzaktul beta = 0-t adnak. g-ben definiált anyagi levágás beta = 1,06e-3
    (csak fermionok 3,10e-3), a MICROSCOPE-korlát 1101-szorosa: kizárt. Éles levágású
    gravitonhurkok a redukált Planck-tömegnél beta = 3,17e-3 (3275-szoros); a korlát alatt
    maradnak, ha Lambda < 4,26e16 GeV; dimenziós regularizálásban beta ~ 1,2e-33.
    Keltett |theta_1| <~ 9,75e-8.
  * Erős tér éter-érzékenységekkel (Gupta és mtsai 2021): sigma_NS(J1738, SLy) = 1,95e-6
    (másik olvasat 1,64e-6); alpha_1-kalap J1738 = -1,103e-5 (-1,64e-5 és -1,03e-5 között),
    J1909 = -1,018e-5 (-1,59e-5 és -9,41e-6 között; érzékenységek nélkül -2,82e-5,
    ami megbukna): megfelel, |sigma'| < 1,29e-4 mellett. Az alpha_2-kalap nyitott:
    |sigma'| < 1,56e-9 kellene, sigma'-t még nem számolták ki. alpha_Y <= 6,596e-5 (J1909).
  * Szabad paraméterek: lambda (1,008e14 m-től legalább 3,086e18 m-ig; a hatás nem rögzíti)
    és alpha_Y a (0; 6,596e-5] tartományban. 3,770e-5 a MORE 3 szigmás küszöbe, nem adatkorlát.
  * Kimutathatóság: MORE 1 - gamma 4,9 szigma (3,9–6,9) a tervezett formális
    sigma_gamma = 7,6e-7 mellett (Schettino és mtsai 2018); nulleredmény kizárja az
    alpha_Y > 1,91e-5 értékeket. MORE alpha_1: 20–70 szigma. Pulzár
    alpha_1-kalap most 0,97 szigma. NS–FT dipól kappa_D = 3,74e-6: 0,022 szigma.
    GW dipól: BBH 0, BNS B = 3,35e-11, NS–FL 1,35e-7. J0337: 1,28 szigma a mai
    középértéktől. beta: eta <= 1e-17 esetén |beta| = 2,77e-9, Th-229 órával 5,49e-8.
  * Tesztlista: 29 sor; 21 megfelel, 1 jóslat, 3 korlátozott,
    2 paraméter, 2 nyitott, 0 feltételes; egyik sem bukik.

Fájlok: lásd az angol listát fent; a PDF-ek: tal_micro_action_EN.pdf (13 oldal) és
tal_micro_action_HU.pdf (13 oldal).

Futtatás (Python 3 numpy, scipy, sympy, matplotlib csomagokkal; a PDF-ekhez pdflatex):
  1. Nyiss terminált ebben a mappában.
  2. python3 micro_action.py --check          (várt: 26/26 fájl bájtazonos)
  3. python3 micro_action.py --check-tol      (várt: 26/26 fájl egyezik)
  4. python3 micro_action.py --unit-test      (várt: 23 teszt sikeres)
  5. python3 micro_action_ext.py --check      (várt: 10/10 fájl bájtazonos)
  6. python3 micro_action_ext.py --check-tol  (várt: 10/10 fájl egyezik)
  7. python3 micro_action_ext.py --unit-test  (várt: 10 teszt sikeres)
  8. python3 build_docs.py --check            (várt: 4/4 fájl bájtazonos)
  9. sha256sum -c SHA256SUMS                  (várt: minden sor OK)
A bájtazonosság a könyvtárverzióktól függ; a hordozható ellenőrzés a --check-tol.

Kapcsolódó rekordok: 10.5281/zenodo.25154786 (elsőbbségi előregisztráció), 10.5281/zenodo.25157418 (másodlagos
nyolcsávos előregisztráció), 10.5281/zenodo.25159054 (szétválasztási csomag r2), 10.5281/zenodo.25165325 (off-shell
hatáskapu).
