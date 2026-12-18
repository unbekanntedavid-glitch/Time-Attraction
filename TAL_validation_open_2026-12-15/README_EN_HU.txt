TAL Route 2 validation - computed open items (2026-12-15), revision r4
TAL Route 2 validálás - a nyitott tételek számítása (2026-12-15), r4 változat
David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)

=== ENGLISH ===
Follow-up to the independent Route 2 validation of the v3 package (DOI 10.5281/zenodo.25229897).
Revised version r4 (18 December 2026). Reproducibility update to r3 (DOI 10.5281/zenodo.25286312); all physics numbers and verdicts are unchanged.
Changelog r3 -> r4 (fixes vs 10.5281/zenodo.25286312):
  - Removed hardcoded /workspace default for TAL_V3_DIR in run_all.py and scripts/item3_v3_panels.py (defaults to bundled inputs/v3).
  - Bundled the read-only v3 code subset under inputs/v3/ so item3_v3_panels.py runs standalone (21/21 PASS, 0 skipped).
  - Removed all /workspace path strings from scripts/rescue_cpl.py and INPUT_SOURCES.txt.
  - Added ENVIRONMENT.txt and full-archive SHA256SUMS.txt.
Prior r3 summary (16 December 2026): Supersedes the O(Omega^4) numbers of the r2 package (TAL_validation_open_2026-12-15_r2_EN_HU.zip)
and of the first package (TAL_validation_open_2026-12-15_EN_HU.zip); both are kept unchanged as a record.
 1. O(Omega^4): fourth-order Hartle-Thorne background (EOS jump conditions), Omega^3 change of J, l = 4 sector, aether and scalar
    response (ht4_core.py, ht4_solve.py, ind_jets4.py; O(Omega^4) solver o4_route3.py). alpha2-hat(Omega) = alpha2-hat_2 (1 + k4 Omega^2).
    First fix (r2): even-part quadratic form of the a3 field. Second fix (r3): o4_route3.py, written in the separate aether-scan study and
    used here verbatim (sha256 prefix e0b4f8c1c455536b): quintic B-splines, C0 at the EOS boundaries and the surface. Null test passes
    (|B4|/c2 <= 8.2e-3 km^5 at c14 = 0, before 130 and 268). The aether-only B4 changes sign and drops about 100 times:
    -9.71e-6 ... -1.65e-6 km^5 (r2: 5.97e-5 ... 1.85e-3). O(Omega^2) unchanged (at most 2.3e-7 relative).
    New benchmark: k4 = -1149 ... -259 km^2 (24 stars).
    Single-pulsar limits (95 %, Monte Carlo reimplementation of Shao et al. 2013, 4e6 draws): J1744-1134 1.64e-8, B1937+21 2.61e-8
    (published: 1.5e-8, 2.5e-8). Each pulsar first:
      new benchmark: J1744 alone 47-64 x at O(Omega^2), 45-63 x with the rotation correction; B1937 alone 30-40 x and
      22-36 x; excluded already at O(Omega^2).
      rescue grid (14 points, 36 stars, coarse grid checked against g3 to 3.1e-4 relative): 13 of 14 points stay below both
      single-pulsar limits (worst 0.23 x J1744, 0.14 x B1937); admixture a/b = 10 fails both already at O(Omega^2).
    Combined limit 1.6e-9, a separate statement conditional on the Shao et al. 2013 assumptions (independent pulsars, spin azimuth
    uniform, radial velocity Gaussian with 100 km/s spread, CMB frame; equal alpha2-hat replaced by the predicted ratio of the same star):
      new benchmark 402-606 x; rescue grid: pass at 11 points, undecided at 1 (admixture a/b=227), fail at 2 (admixture a/b=10, admixture a/b=100).
    Verdict changes against r2: 12, all in the combined test. The r2 combined fails at 12 points were artefacts of the old
    aether-only term (r2's own column without it already gave the r3 statuses).
    Run in r3 (skipped in r2): zero surface (24 stars): expansion fails on all stars at both pulsars, the O(Omega^4) term alone
    reaches 2.94 x the J1744 limit, no verdict. Minimax point (24 stars): no verdict at B1937 (expansion fails on 24 stars);
    J1744 alone fails on all 17 stars where the expansion holds (3.79-17.92 x the limit). a3 spectrum on 22 sequence stars incl. T1, smallest |lambda| 2.59e-6 ... 2.31e-5; H4 1.27 on grid g4,
    k4 = -1146.15 km^2 (dipole BVP tolerance 1e-8).
    Credibility gaps: TAL-off cross-check with the independent code 8/10 within tolerance (outliers SLy 1.4 benchmark +20.9 %,
    H4 c1 = 1e-3 +4.4 %); the TAL-coupled B4 has no second code; H4 1.27 has a near-soft a3 mode (smallest |lambda| 5.01e-7); combined verdicts depend on the Shao assumptions.
 2. aether-only sign at the new benchmark (O(Omega^2)): negative, proportional to c14 (slope -0.38666).
 3. v3 residual: misaligned radial panels (0.388 % -> 0.196 %); the <= 0.2 % remainder equals v3's own TOV start-radius sensitivity.
 4. Foster 2007 / Yagi et al. 2014: the weak-field offset is not a convention difference (expansion parameter = binding energy;
    polytrope intercept = finite outer radius: 0.99786 at 200R, 1.00096 at 800R).
 5. What could not be computed (with reasons) and credibility: in the PDFs.
Contents: docs/ (EN and HU PDF + LaTeX source, r4), scripts/ (all code, each with --check), results/ (JSON; r2 summaries in
results/r2_reference/), figures/en, figures/hu, inputs/ (read-only copies), logs/, refs/REFERENCES.txt, run_all.py, requirements.txt,
LICENSE_NOTICE.txt, INPUT_SOURCES.txt, SHA256SUMS.txt, ENVIRONMENT.txt.
Reproduce: python3 run_all.py (all --check modes; exit 0 = all pass; this build: 21/21 PASS, see logs/run_all_check.log).
python3 run_all.py --full re-runs the production calculations listed there (many hours).
item3_v3_panels.py uses the bundled inputs/v3 subset by default (override with TAL_V3_DIR); all 21/21 checks run standalone.
Verify checksums: sha256sum -c SHA256SUMS.txt
Units: SI; G = c = 1 with lengths in km inside the code.

=== MAGYAR ===
A v3 csomag (DOI 10.5281/zenodo.25229897) független Route 2 validálásának folytatása.
Javított változat, r4 (2026. december 18.). Újrafuttathatósági javítás az r3-hoz képest (DOI 10.5281/zenodo.25286312); minden fizikai szám és ítélet változatlan.
Változásnapló r3 -> r4 (javítások a 10.5281/zenodo.25286312 kiadáshoz képest):
  - A run_all.py és a scripts/item3_v3_panels.py kódból eltávolítva a beégetett /workspace alapértelmezés (alapértelmezett: inputs/v3).
  - A csak olvasható v3 kódrészlet bemásolva az inputs/v3/ mappába, így az item3_v3_panels.py önállóan lefut (21/21 PASS, 0 kihagyva).
  - A /workspace elérési utak eltávolítva a scripts/rescue_cpl.py és az INPUT_SOURCES.txt fájlból.
  - Hozzáadva: ENVIRONMENT.txt és az archívum minden fájlját lefedő SHA256SUMS.txt.
Korábbi r3 összefoglaló (2026. december 16.): Felülírja az r2 csomag (TAL_validation_open_2026-12-15_r2_EN_HU.zip) és az első
csomag (TAL_validation_open_2026-12-15_EN_HU.zip) O(Omega^4) számait; mindkettő változatlanul megmarad nyilvántartásként.
 1. O(Omega^4): negyedrendű Hartle-Thorne háttér (EOS-ugrási feltételek), J Omega^3-os változása, l = 4 szektor, éter- és
    skalárválasz (ht4_core.py, ht4_solve.py, ind_jets4.py; O(Omega^4) megoldó: o4_route3.py). alpha2-kalap(Omega) = alpha2-kalap_2 (1 + k4 Omega^2).
    Első javítás (r2): az a3 mező kvadratikus alakja a páros részből. Második javítás (r3): o4_route3.py, a külön éterscan-vizsgálatban
    készült, itt változatlanul használjuk (sha256-előtag e0b4f8c1c455536b): ötödfokú B-spline-ok, C0 az EOS-határokon és a felszínen.
    A nullpróba megáll (c14 = 0-nál |B4|/c2 <= 8,2e-3 km^5, korábban 130 és 268). A tisztán éter B4 előjelet vált és kb. százszor
    kisebb: -9,71e-6 ... -1,65e-6 km^5 (r2: 5,97e-5 ... 1,85e-3). Az O(Omega^2) rész nem változik (legfeljebb 2,3e-7 relatív).
    Új benchmark: k4 = -1149 ... -259 km^2 (24 csillag).
    Egy-pulzáros korlátok (95 %, Shao és mtsai 2013 Monte Carlo-jának újraimplementálása, 4e6 minta): J1744-1134 1,64e-8,
    B1937+21 2,61e-8 (közölt: 1,5e-8, 2,5e-8). Először minden pulzár külön:
      új benchmark: csak J1744 O(Omega^2)-ben 47-64 x, a forgási korrekcióval 45-63 x; csak B1937 30-40 x és
      22-36 x; már O(Omega^2)-ben kizárt.
      rescue rács (14 pont, 36 csillag, a durva rács a g3-hoz képest 3,1e-4 relatív pontosságú): a 14 pontból 13 mindkét
      egy-pulzáros korlát alatt marad (legrosszabb: J1744 0,23 x, B1937 0,14 x); az admixtúra a/b = 10 már O(Omega^2)-ben mindkettőn bukik.
    Kombinált korlát, 1,6e-9: külön állítás, a Shao és mtsai 2013 feltevéseitől függően (független pulzárok, egyenletes spin-azimut,
    Gauss-eloszlású radiális sebesség 100 km/s szórással, CMB-rendszer; az azonos alpha2-kalap helyett ugyanazon csillag jósolt aránya):
      új benchmark 402-606 x; rescue rács: 11 ponton átmegy, 1 ponton eldöntetlen (admixtúra a/b=227), 2 ponton bukik (admixtúra a/b=10, admixtúra a/b=100).
    Ítéletváltozások az r2-höz képest: 12, mind a kombinált tesztben. Az r2 kombinált bukásai 12 ponton a régi tisztán
    éter tag műtermékei voltak (az r2 e tag nélküli oszlopa már az r3 státuszait adta).
    Az r3-ban lefuttatva (az r2-ben kimaradt): zérusfelület (24 csillag): a sorfejtés minden csillagon érvénytelen mindkét pulzárnál,
    az O(Omega^4) tag egymagában a J1744-korlát 2,94-szerese, ítélet nincs. Minimax pont (24 csillag): B1937-nél nincs ítélet
    (24 csillagon érvénytelen a sorfejtés); J1744-nél mind a 17 érvényes csillagon bukik (a korlát 3,79-17,92-szerese). a3-spektrum 22 sorozatcsillagon T1-gyel együtt, legkisebb
    |lambda| 2,59e-6 ... 2,31e-5; H4 1,27 a g4 rácson, k4 = -1146.15 km^2 (dipólus-BVP tolerancia 1e-8).
    Hitelességi hézagok: kikapcsolt TAL melletti keresztellenőrzés a független kóddal 10-ből 8 a tűrésen belül (kilógók: SLy 1,4
    benchmark +20,9 %, H4 c1 = 1e-3 +4,4 %); a TAL-csatolt B4-nek nincs második kódja; a H4 1,27 csillagon majdnem lágy a3-módus van (legkisebb |lambda| 5,01e-7); a kombinált ítéletek a Shao-feltevésektől függenek.
 2. a csak-éter előjel az új benchmarkon (O(Omega^2)): negatív, c14-gyel arányos (meredekség -0,38666).
 3. v3-maradék: elcsúszott radiális panelek (0,388 % -> 0,196 %); a <= 0,2 %-os maradék a v3 saját TOV-kezdősugár-érzékenysége.
 4. Foster 2007 / Yagi és mtsai 2014: a gyenge-tér eltérés nem konvenciókülönbség (sorfejtési paraméter = kötési energia;
    politróp-tengelymetszet = véges külső sugár: 0,99786 200R-nél, 1,00096 800R-nél).
 5. Amit nem lehetett kiszámítani (okokkal) és a hitelesség: a PDF-ekben.
Tartalom: docs/ (EN és HU PDF + LaTeX-forrás, r4), scripts/ (minden kód, mindegyik --check móddal), results/ (JSON; az r2 összesítők a
results/r2_reference/ mappában), figures/en, figures/hu, inputs/ (csak olvasható másolatok), logs/, refs/REFERENCES.txt, run_all.py,
requirements.txt, LICENSE_NOTICE.txt, INPUT_SOURCES.txt, SHA256SUMS.txt, ENVIRONMENT.txt.
Futtatás: python3 run_all.py (minden --check; exit 0 = mind sikeres; ebben a buildben: 21/21 PASS).
python3 run_all.py --full: a termelési számítások újrafuttatása (sok óra).
Az item3_v3_panels.py alapértelmezésben a mellékelt inputs/v3 részhalmazt használja (TAL_V3_DIR-rel felülírható); mind a 21/21 ellenőrzés önállóan fut.
Ellenőrző összegek: sha256sum -c SHA256SUMS.txt
Mértékegységek: SI; a kódban G = c = 1, a hosszak km-ben.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
