TAL_NS_sigma_prime_2026-12-14_v3 - README (English first, magyarul lent)
==========================================================================

Second-order aether sensitivity sigma' of neutron stars (Einstein-aether theory at linear order in the couplings, with the TAL scalar
coupling) and the strong-field alpha2-hat of solitary pulsars. Supplement to the micro-action package (10.5281/zenodo.25198968);
TAL concept DOI 10.5281/zenodo.22983681.

Chronology: the priority pre-registration is 10.5281/zenodo.25154786 (2026-12-13 12:56:24 UTC); the eight-band pre-registration
(10.5281/zenodo.25157418) is secondary. Neither is changed. There is no positive TAL observation; no prediction is drawn from a failed fit.

Version 3 (2026-12-14). Versions 1 (TAL_NS_sigma_prime_2026-12-14_EN_HU.zip) and 2 (TAL_NS_sigma_prime_2026-12-14_v2_EN_HU.zip) are unchanged.
Version 3 answers an external review of version 2 point by point (Section 16.1 of the PDFs) and adds:
  - Route 2 (spin-precession alpha2-hat, Foutch's definition) computed for Einstein-aether with the TAL coupling: kinematic term (a),
    l = 2 Hartle-Thorne deformation term (b), aether and scalar response terms (c), summed by a two-parameter 2n+1 rule; validated by
    the Hartle-Thorne I-Q relation, a 3D/radial cross-check, convergence tests, the weak-field trend and the GR limit.
    Self-consistent sum, 6 EOS x 4 masses: proposed aether benchmark 7.76e-07 ... 1.05e-06, old benchmark -3.15e-06 ... -1.69e-06;
    485-1971 times the solitary-pulsar bound 1.6e-9, no sign change with mass.  Row a2hat_spin_route2_TAL: FAIL.
    The first-order-in-x sum (not applicable here, x/c_i is of order one) changes sign between 1.6 and 2.0 solar masses at the
    proposed benchmark for 4 EOS (zero at 1.80-1.99 solar masses) and would pass only within about +-0.007 solar masses of the zero.
    Aether only (full Einstein-aether, c1 sector included): proposed benchmark 1.36e-11 ... 5.79e-10 (pass), old benchmark -1.31e-06 ... -9.02e-07 (fail).
  - scalar boost response of sigma': d sigma' = -1.02e-06 ... -6.23e-07 (proposed) and -1.43e-06 ... -9.70e-07 (old benchmark); negative, comparable
    to sigma' itself; weak field: sigma'_T = -3 sigma_T (was -sigma_T with phi held fixed).  alpha1-hat moves by at most 4.4e-08 (still pass).
  - proposed benchmark, aether only: the direct FEM of version 2 was not converged (near-cancellation at c14/c1 = 1e-4); replaced by the
    c14 -> 0 constrained-flow limit and an extrapolated FEM: sigma_ae = 1.41e-10 ... 2.34e-10, sigma'_ae = -3.67e-10 ... -3.33e-10.  stab.py --unit-test passes
    with a tolerance justified by the scaled condition number (Section 16.4 of the PDFs).
  - Route 1 (Gupta et al. A.14) is a model-internal tension indicator: coupled 9.36e-08 ... 1.02e-06 (proposed), -4.18e-06 ... -4.04e-06 (old);
    aether only -4.59e-10 ... -3.49e-10.  Against the orbital bound 1.8e-4 (Shao & Wex 2012) the largest ratio is 0.0232: pass.
  - stability: static l = 1 negative mode with outer Dirichlet condition, conditional; growth-rate estimate 1.53e+05 1/s (e-folding 6.5 microseconds)
    for SLy 2.0 at c14 = 1e-7, c2 = c14/3, c1 = 5e-6 and the benchmark x.
  - graviton-loop beta: under the EFT cutoff and UV assumptions A10-A12 the estimated contribution (1.27e-08) is 76 x below the MICROSCOPE
    bound; an estimate by naive dimensional analysis, not a renormalised loop amplitude.
  - rescue study (11 mechanisms): nine fail or give no rescue; a cubic galileon term and a conformal admixture pass the Route 1 indicator
    and, by scaling estimates (not recomputed), possibly Route 2; both are conditional and not adopted (the TAL action is not extended).
    The INSPIRE queries of the study used the author field by mistake and were rerun with abstract fields.
  - novelty of the Route 2 extension: arXiv and INSPIRE queries listed in route2_full/novelty_route2.json; ADS needs a token (HTTP 401).
  - updated test list (test_table_v3.csv): 41 rows: pass 26, fail 5, model-internal indicator 3, parameter 6, open 1.

Files
  tal_ns_sigma_prime_v3_EN.pdf / _HU.pdf   report (English / Hungarian), with .tex sources; version 3 additions in Section 16
  sigma_prime.py, sp_core.py, sp_fd.py, sp_weak.py, region_scan.py   sigma, sigma' computation (versions 1 and 2)
  build_docs.py, v3_docs.py   rebuild both PDFs from the JSON/CSV results; build_texts.py writes the text files, SHA256SUMS and the ZIP
  fig1..fig14 *_EN.png / *_HU.png   figures (fig10-fig12 new in version 3; fig13, fig14 copied from the rescue study)
  gaps_2026-12-14/    version 2 scripts and results (stability, scans, benchmarks, Route 2 kinematic term)
  route2_full/        version 3: r2main.py (3D Route 2 evaluator), r2run.py (terms and sums, r2full.json), r2first.py (first order in x),
                      r2checks.py (validation V1-V5), ht.py / ht_sym.py (Hartle-Thorne O(Omega^2)), r2f_sym.py (aether density),
                      scalar_boost.py, bench_pf.py, corrected.py, growth.py, novelty_route2.py, figs_v3.py, JSON/CSV results
  logs/stab_conv.json, logs/pf_vs_fem.json   convergence data used by fig12
  rescue_2026-12-14/  rescue study (scripts, results, figures, RESCUE_RESULTS_EN_HU.md)
  inputs/             read-only inputs (sources and SHA-256 in INPUT_SOURCES.txt)

How to check (Python 3 with numpy, scipy, sympy, matplotlib; pdflatex for the PDFs)
  python3 sigma_prime.py --unit-test | --check      sigma, sigma' unit tests | full recomputation (about 10 minutes)
  python3 region_scan.py --check                    (c14, c14/c2, c1) scan (about 15 minutes)
  python3 build_docs.py --check                     rebuilds the PDFs in a temporary folder and compares bytes
  python3 build_texts.py --check                    SHA256SUMS and ZIP listing
  cd gaps_2026-12-14; python3 stab.py --unit-test   stability and proposed-benchmark unit tests (10 assertions, about 1 minute)
  python3 route2_tal.py --unit-test | --check; python3 bench_compare.py --check; python3 bench_a1hat.py --check; python3 c3_reading.py --check
  cd route2_full; python3 r2run.py --check          Route 2 term (a), SLy 1.4 (the full run, python3 r2run.py, takes about 1 hour)
  python3 r2first.py --check; python3 r2checks.py --check; python3 ht.py --check; python3 scalar_boost.py --check
  python3 bench_pf.py --check; python3 corrected.py --check; python3 growth.py --check; python3 novelty_route2.py --check; python3 figs_v3.py --check
  cd rescue_2026-12-14; python3 rescue.py --check; python3 novelty_search.py --check
  sha256sum -c SHA256SUMS                           file integrity

Not inside this ZIP: ZENODO_ACADEMIA_METADATA_EN_HU.txt (copy-paste metadata, kept beside the ZIP).

Signed: David Szabolcsi (ORCID: 0009-0005-6300-074X)
© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.


MAGYAR
------
Neutroncsillagok másodrendű éter-érzékenysége, sigma' (Einstein-éter elmélet a csatolásokban lineáris rendben, a TAL skalár
csatolásával) és a magányos pulzárok erős téri alpha2-kalap paramétere. A mikrohatás-csomag (10.5281/zenodo.25198968) kiegészítése
(TAL koncepció-DOI: 10.5281/zenodo.22983681).

Időrend: az elsőbbségi előregisztráció a 10.5281/zenodo.25154786 (2026-12-13 12:56:24 UTC); a nyolcsávos előregisztráció
(10.5281/zenodo.25157418) másodlagos. Egyiket sem módosítjuk. Pozitív TAL-megfigyelés nincs; bukott illesztésből nem vezetünk le jóslatot.

3. változat (2026-12-14). Az 1. (TAL_NS_sigma_prime_2026-12-14_EN_HU.zip) és a 2. változat (TAL_NS_sigma_prime_2026-12-14_v2_EN_HU.zip) változatlan.
A 3. változat pontonként válaszol a 2. változat külső bírálatára (a PDF-ek 16.1 alszakasza), és ezeket adja hozzá:
  - a 2. út (spinprecessziós alpha2-kalap, Foutch definíciója) kiszámolva Einstein-éterre a TAL-csatolással: (a) kinematikai tag,
    (b) l = 2 Hartle-Thorne-deformációs tag, (c) éter- és skalárválasz tagok, kétparaméteres 2n+1 szabállyal összegezve; ellenőrzés:
    Hartle-Thorne I-Q reláció, 3D/radiális keresztellenőrzés, konvergenciapróbák, gyenge téri trend és ÁR-határ.
    Önkonzisztens összeg, 6 EOS x 4 tömeg: javasolt éter-benchmark 7,76e-07 ... 1,05e-06, régi benchmark -3,15e-06 ... -1,69e-06;
    a magányos pulzár korlát (1,6e-9) 485-1971-szorosa, a tömeggel nem vált előjelet.  Az a2hat_spin_route2_TAL sor: BUKIK.
    Az x-ben elsőrendű összeg (itt nem alkalmazható, x/c_i egyrendű) a javasolt benchmarkon 1,6 és 2,0 naptömeg között előjelet vált
    4 EOS-ra (zérushely 1,80-1,99 naptömegnél), és csak a zérushely körüli kb. +-0,007 naptömegen belül felelne meg.
    Csak éter (egész Einstein-éter, a c1-szektorral): javasolt benchmark 1,36e-11 ... 5,79e-10 (megfelel), régi benchmark -1,31e-06 ... -9,02e-07 (bukik).
  - sigma' skalár boost-válasza: d sigma' = -1,02e-06 ... -6,23e-07 (javasolt) és -1,43e-06 ... -9,70e-07 (régi benchmark); negatív, sigma'-vel összemérhető;
    gyenge térben sigma'_T = -3 sigma_T (rögzített phi-vel -sigma_T volt).  alpha1-kalap legfeljebb 4,4e-08-mal mozdul (továbbra is megfelel).
  - javasolt benchmark, csak éter: a 2. változat közvetlen FEM-je nem volt konvergált (majdnem kioltás c14/c1 = 1e-4 mellett); helyette a
    c14 -> 0 kényszerített áramlás határa és extrapolált FEM: sigma_ae = 1,41e-10 ... 2,34e-10, sigma'_ae = -3,67e-10 ... -3,33e-10.  A stab.py --unit-test átmegy,
    a skálázott kondíciószámmal indokolt tűréssel (a PDF-ek 16.4 alszakasza).
  - az 1. út (Gupta és mtsai A.14) modellen belüli feszültségjelző: csatoltan 9,36e-08 ... 1,02e-06 (javasolt), -4,18e-06 ... -4,04e-06 (régi);
    csak éterrel -4,59e-10 ... -3,49e-10.  Az 1,8e-4 pályakorláthoz (Shao és Wex 2012) a legnagyobb arány 0,0232: megfelel.
  - stabilitás: sztatikus l = 1 negatív módus külső Dirichlet-feltétellel, feltételes; a növekedési ráta becslése 1,53e+05 1/s (e-szeres idő
    6,5 mikroszekundum) SLy 2,0 csillagra, c14 = 1e-7, c2 = c14/3, c1 = 5e-6 és a benchmark x mellett.
  - gravitonhurok-beta: az A10-A12 EFT-levágási és UV-feltevések mellett a becsült járulék (1,27e-08) 76-szor a MICROSCOPE-korlát alatt van;
    naiv dimenzióanalízisen alapuló becslés, nem renormált hurokamplitúdó.
  - mentési vizsgálat (11 mechanizmus): kilenc bukik vagy nem ment; egy köbös galileon-tag és egy konform keverék az 1. úti jelzőnek
    megfelel, skálázási becslés szerint (nem újraszámolva) talán a 2. útnak is; mindkettő feltételes, nem fogadjuk el (a TAL-hatást nem bővítjük).
    A vizsgálat INSPIRE-lekérdezései tévesen a szerzőmezőt használták; kivonatmezőkkel újrafuttattuk őket.
  - a 2. úti kiterjesztés újdonsága: arXiv- és INSPIRE-lekérdezések a route2_full/novelty_route2.json fájlban; az ADS-hez token kell (HTTP 401).
  - frissített tesztlista (test_table_v3.csv): 41 sor: megfelel 26, bukik 5, modellen belüli jelző 3, paraméter 6, nyitott 1.

Fájlok: lásd az angol listát fent (a PDF-ek: tal_ns_sigma_prime_v3_EN.pdf / _HU.pdf, a 3. változat újdonságai a 16. szakaszban).
Ellenőrzés: lásd az angol parancslistát fent (Python 3, numpy, scipy, sympy, matplotlib; a PDF-ekhez pdflatex).

Nincs a ZIP-ben: ZENODO_ACADEMIA_METADATA_EN_HU.txt (bemásolható metaadat, a ZIP mellett).

Aláírás: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
