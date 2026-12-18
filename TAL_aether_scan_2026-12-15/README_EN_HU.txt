TAL Einstein-aether parameter scan of the spin-precession parameter alpha2-hat (2026-12-15, edition 3) - README (EN + HU)
====================================================================================================

=== ENGLISH ===

What this is
  A scan of the observationally allowed Einstein-aether coefficients (c13 = 0; free c1, c14, c2) with the TAL scalar
  coupling fixed at x = 3.73965680325e-6, computing the Route 2 strong-field spin-precession parameter alpha2-hat of
  slowly rotating neutron stars, compared with the solitary-pulsar limits of Shao et al. 2013 (B1937+21, J1744-1134).
  Follows the v3 study, DOI 10.5281/zenodo.25229897, whose code is used read-only. This edition adds a fixed O(Omega^4)
  code (scripts/o4_route3.py) and reruns every O(Omega^4) number with it.

Key numbers (leading order in Omega^2)
  Resolution correction: when c1 or c2 >> c14 the scan meshes leave an error up to 1.1e-4 x max(c1, c2) (348 of 472 points
  affected). Valid slow-rotation range: c1 <= 1e-5 and c2 < 1e-4 (first failing c1: 1e-4).
  - Inside the valid range: 97 stable grid points (SLy 1.4, H4 1.4); 0 with |alpha2-hat| <= 1.6e-9, 0 <= 1.5e-8, 0 <= 2.5e-8.
    Smallest valid stable value -2.19e-7 (137 x the combined limit; SLy 1.4, c1 = 1e-5, c14 = 2e-6, c2 = 2.000008e-6).
  - Outside the valid range: 64 stable points with c2 >= 1e-4 and 259 with c1 > c1_valid (results/validity.json).
  - Tuned zero-crossing surface in the valid range at c14* = 1.21e-6 .. 1.90e-6 (six stars); best single coupling for 24 stars leaves
    max |alpha2-hat| = 2.49e-7 (155 x; with the O(Omega^4) code's alpha2-hat_2: 158 x).
  - Shao Monte Carlo reproduced: B1937+21 2.61e-8 (2.5e-8), J1744-1134 1.64e-8 (1.5e-8), combined 1.605e-9 (1.6e-9).

O(Omega^4) code: defect, fix, acceptance
  Defect: in the validation folder's o4_route2.py (sha256 c7ff8b6b71c13554ae46b0da2777cf99cd5533b305e9a474e17438ff8f39f27d) the aether-only B4 does not vanish at
  c13 = c14 = 0, where the exact solution is twist- and expansion-free (B4/c2 = 129.6 km^5 SLy 1.4, 267.9 km^5 H4 1.4).
  Cause: cubic B-splines with single knots force C2 continuity of the O(Omega^4) fields b_k and a3 at the EOS boundaries
  and the surface, where derivative jumps are needed. Fix (scripts/o4_route3.py, sha256 e0b4f8c1c455536b65e14db61cae9207d631c9ab051b5f91261c391aa49b8707):
  quintic B-splines with C0 knots (multiplicity k) at the EOS boundaries and the surface, a Jacobi-scaled solve that drops
  exact null modes, gauge fixing when c1 or c2 is 0, and a safe k4 division.
  The rows were computed with o4_route3.py of sha256 d369a639fb1ad524eea7e6cd029b0e8ba649be5f43c85d72c297e57394fc0543;
  the packaged file differs only in one statement (a try block whose cleanup clause restores the radial node function,
  written as try/except with re-raise followed by the restore); 3 of 3 sample rows rerun with it are bit-identical
  (results/o4_route3_edit_equivalence.json).
  - Null test (results/b4_null_test3.jsonl): passed; all-zero couplings give B2 = B4 = 0 exactly; largest |B4|/c2 at the finest
    refinement 8.19e-3 km^5.
  - TAL-off comparison with an independent code (k4_B = B4/B2): within its stated tolerance in 8 of 10 cases; outside:
    H4 c14 = 2e-6, c1 = 1e-3 +4.4% (tolerance 1%): the independent value drops with c1, ours stays flat, as expected because our
    B depends only on c13 and c14;
    bench-1 SLy +20.9% (tolerance 20%): at the edge of the independent code's own +-20% band (its value moves
    between 507 and 760 km^2 with its grid); ours is converged (821 -> 819 km^2 from refine 1 to 2);
  - O(Omega^2): the criterion fixed before the run (relative change of alpha2-hat_2 vs o4_route2 < 1e-9) FAILS, a stated
    deviation: the C0 quintic basis also discretises the O(Omega^2) fields. Over 86 rows the change is at most 3.3e-5 relative
    (tuned zero-surface couplings, where alpha2-hat nearly cancels), 2.3e-7 at the v3 benchmarks, 2.9e-13 absolute. Effect: largest
    change of |alpha2-hat|/L 1.0e-4 (J1744-1134), 3.9e-4 (B1937+21); 0 per-pulsar verdict changes. Revised criterion, set after
    the fact (absolute <= 1e-12, benchmarks <= 1e-6 relative, no verdict change): passes.
  - tal_on recorded in all 206 O(Omega^4) rows (o4_bench3, o4_crosscheck3, o4_grid3): all TAL on.

Verdicts with the O(Omega^4) term (o4_route3), a2(Omega) = a2_2 [1 + k4 (Omega/c)^2]; each pulsar first against its own
limit (Shao Eqs. 13-14; used: J1744-1134 1.64e-8, B1937+21 2.61e-8 = max(published, reproduced)); exceeds: >= 2 L; below: <= L/2;
no verdict where |Delta4| > 0.3 min|alpha2-hat|:
  - proposed benchmark (24): J1744-1134: exceeds 24 (46-63 x); B1937+21: exceeds 24 (24-36 x).
  - old benchmark (24): J1744-1134: exceeds 24 (106-194 x); B1937+21: exceeds 24 (80-131 x).
  - tuned minimax coupling (24): J1744-1134: exceeds 17, expansion fails: no verdict 7 (4-17 x); B1937+21: expansion fails: no verdict 24.
  - tuned zero-surface roots (24): J1744-1134: expansion fails: no verdict 24; B1937+21: expansion fails: no verdict 24.
  - valid stable scan grid, computed points (97): J1744-1134: exceeds 96, expansion fails: no verdict 1 (13-7941 x); B1937+21: exceeds 69, expansion fails: no verdict 28 (16-627 x).
  - combined 1.6e-9 (Shao Eq. 15), a separate statement conditional on Shao et al.'s assumption of independent pulsars with
    approximately the same alpha2-hat, stated only where both expansions hold and the ratio is 0.7-1.4; exceeded at: proposed benchmark 24/24; old benchmark 24/24; tuned minimax coupling 0/24; tuned zero-surface roots 0/24; valid stable scan grid, computed points 69/97.
  Against the superseded o4_route2 rows at the same 176 star/coupling points: 0 per-pulsar verdict changes, 0 changes of the
  conditional combined statement (results/verdict_changes_o4.json).
  The TAL-induced O(Omega^4) part has no independent check, and the O(Omega^2) fields come from the ind_route2 solvers
  (shared-solver caveat). See results/omega4_verdicts.json.

Files
  tal_aether_scan_EN.pdf, tal_aether_scan_HU.pdf   reports (sources in docs_src/)
  fig*_EN.png / fig*_HU.png                       figures
  scripts/       scan and pipeline scripts, each with a --check mode; O(Omega^4): o4_route3.py (fixed code), b4_null_test3.py,
                 o4_aeonly_xcheck3.py, o4_bench3.py, o4_crosscheck3.py, o4_grid3.py, verdict_changes_o4.py, o4_route3_equiv.py; diagnosis of the
                 o4_route2 defect: b4_null_test.py, b4_diag.py, b4_res.py, o4_aeonly_xcheck.py; superseded o4_route2 runs kept for
                 the record: o4_crosscheck.py, o4_bench.py, results/o4_grid_route2_superseded.jsonl; make_readme.py writes this
                 README and the metadata file
  results/       result files (JSON, JSONL, CSV); checks.json is written by run_checks.py
  refs/REFERENCES_LIST.txt   the constraint sources that were opened and checked (the PDFs are not redistributed)
  SHA256SUMS.txt     checksums of every file in the ZIP except itself

How to check
  Edition 3 (2026-12-18) changelog vs edition 2 (10.5281/zenodo.25240718): all physics numbers and verdicts are unchanged;
  bundles read-only inputs (v3 subset, summary_mine.json, ind_route2_SLy_1.40_new.json, validation scripts and *_mm/*_zs JSONs) under inputs/,
  removes all hardcoded workspace paths, adds ENVIRONMENT.txt, requirements.txt, and full-archive SHA256SUMS.txt.
  Requires Python 3 with numpy, scipy, matplotlib (all read-only inputs are bundled under inputs/)
  (DOI 10.5281/zenodo.25229897) and, for the O(Omega^4) scripts, o4_route2.py of the validation folder (imported read-only).
    cd scripts
    python3 run_checks.py          (runs every --check mode; results/checks.json: 30 of 30 exit codes 0, run 2026-12-18 19:24:08 CET)
    python3 make_readme.py --check
    python3 build_docs.py --check
    python3 make_package.py --check
    sha256sum -c SHA256SUMS.txt        (from the top folder)

Open items
  the TAL-induced O(Omega^4) part has no independent check; shared O(Omega^2) solvers (o4 and ind_route2); the two TAL-off
  comparison cases listed above; valid range set at representative points; a few-percent difference between v3 and
  ind_route2 at small couplings; aether-CMB alignment in TAL cosmology not shown; dropped orders estimated only; stability
  static only with an outer Dirichlet condition; scan on 2 stars, zero surface on 6, minimax on 24; strict Gupta reading
  ambiguous for TAL; ADS not queried (no token).

Signed: David Szabolcsi (ORCID: 0009-0005-6300-074X)
© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

=== MAGYAR ===

Mi ez
  A megfigyelésekkel megengedett Einstein-éter együtthatók (c13 = 0; szabad c1, c14, c2) pásztázása rögzített
  x = 3,73965680325e-6 TAL skalár csatolás mellett: a lassan forgó neutroncsillagok Route 2 erős terű spinprecessziós
  paramétere, alpha2-kalap, összevetve Shao et al. 2013 magányos pulzáros korlátjaival (B1937+21, J1744-1134).
  A v3 tanulmány folytatása (DOI 10.5281/zenodo.25229897); annak kódját csak olvasva használjuk. Ez a kiadás javított
  O(Omega^4) kódot ad (scripts/o4_route3.py), és minden O(Omega^4) számot azzal újraszámol.

Fő számok (Omega^2-ben vezető rend)
  Felbontási javítás: ha c1 vagy c2 >> c14, a scan rácsai legfeljebb 1,1e-4 x max(c1, c2) hibát hagynak (348 / 472 pont
  érintett). Érvényes lassú forgási tartomány: c1 <= 1e-5 és c2 < 1e-4 (első nem érvényes c1: 1e-4).
  - Az érvényes tartományban: 97 stabil rácspont (SLy 1,4, H4 1,4); |alpha2-kalap| <= 1,6e-9: 0, <= 1,5e-8: 0, <= 2,5e-8: 0.
    Legkisebb érvényes stabil érték -2,19e-7 (az egyesített korlát 137-szorosa; SLy 1,4, c1 = 1e-5, c14 = 2e-6, c2 = 2,000008e-6).
  - Az érvényes tartományon kívül: 64 stabil pont c2 >= 1e-4-gyel és 259 c1 > c1_valid értékkel (results/validity.json).
  - Hangolt zérus-átmeneti felület az érvényes tartományban: c14* = 1,21e-6 .. 1,90e-6 (hat csillag); a 24 csillagra legjobb egyetlen
    csatolás mellett max |alpha2-kalap| = 2,49e-7 (155-szoros; az O(Omega^4) kód alpha2-kalap_2 értékével 158-szoros).
  - Shao Monte Carlo reprodukálva: B1937+21 2,61e-8 (2,5e-8), J1744-1134 1,64e-8 (1,5e-8), egyesített 1,605e-9 (1,6e-9).

O(Omega^4) kód: hiba, javítás, elfogadás
  Hiba: a validációs mappa o4_route2.py kódjában (sha256 c7ff8b6b71c13554ae46b0da2777cf99cd5533b305e9a474e17438ff8f39f27d) a csak étert tartalmazó B4 nem tűnik el
  c13 = c14 = 0-nál, ahol az egzakt megoldás csavarás- és tágulásmentes (B4/c2 = 129,6 km^5 SLy 1,4, 267,9 km^5 H4 1,4).
  Ok: az egyszeres csomópontú köbös B-spline-ok C2 folytonosságot kényszerítenek az O(Omega^4) b_k és a3 mezőkre az
  EOS-határokon és a felszínen, ahol deriváltugrás kell. Javítás (scripts/o4_route3.py, sha256 e0b4f8c1c455536b65e14db61cae9207d631c9ab051b5f91261c391aa49b8707):
  ötödfokú B-spline-ok C0 csomópontokkal (k-szoros) az EOS-határokon és a felszínen, Jacobi-skálázott megoldás az egzakt
  nullmódusok elhagyásával, mértékrögzítés c1 vagy c2 = 0 esetén, biztonságos k4-osztás.
  A sorokat a d369a639fb1ad524eea7e6cd029b0e8ba649be5f43c85d72c297e57394fc0543 sha256-ú o4_route3.py számolta;
  a csomagolt fájl csak egy utasításban tér el (a radiális csomópontfüggvényt visszaállító try-blokk takarító ága helyett
  try/except újradobással, majd a visszaállítás); 3 / 3 mintasor vele újraszámolva bitre azonos
  (results/o4_route3_edit_equivalence.json).
  - Nullteszt (results/b4_null_test3.jsonl): sikeres; csupa nulla csatolásnál B2 = B4 = 0 pontosan; a legnagyobb |B4|/c2 a
    legfinomabb felbontáson 8,19e-3 km^5.
  - TAL nélküli összevetés egy független kóddal (k4_B = B4/B2): 8 / 10 esetben a megadott tűrésen belül; kívül:
    H4 c14 = 2e-6, c1 = 1e-3 +4,4% (tűrés 1%): a független érték c1-gyel csökken, a miénk állandó, ahogy várható, mert a mi
    B-nk csak c13-tól és c14-től függ;
    bench-1 SLy +20,9% (tűrés 20%): a független kód saját +-20%-os sávjának szélén (értékük a rácstól függően 507 és
    760 km^2 között mozog); a miénk konvergált (821 -> 819 km^2 az 1. és 2. finomítás között);
  - O(Omega^2): a futás előtt rögzített feltétel (alpha2-kalap_2 relatív változása az o4_route2-höz képest < 1e-9) NEM áll
    fenn, ezt eltérésként rögzítjük: a C0 kvintikus bázis az O(Omega^2) mezőket is diszkretizálja. 86 soron a változás
    legfeljebb 3,3e-5 relatív (hangolt zérus-felület, ahol alpha2-kalap majdnem kiejtődik), a v3 benchmarkoknál 2,3e-7, abszolút 2,9e-13.
    Hatás: |alpha2-kalap|/L legnagyobb változása 1,0e-4 (J1744-1134), 3,9e-4 (B1937+21); 0 pulzáronkénti ítélet változik.
    Utólag megállapított, módosított feltétel (abszolút <= 1e-12, benchmark <= 1e-6 relatív, ítélet nem változik): fennáll.
  - tal_on mind a 206 O(Omega^4) sorban rögzítve (o4_bench3, o4_crosscheck3, o4_grid3): mind TAL-lal.

Ítéletek az O(Omega^4) taggal (o4_route3), a2(Omega) = a2_2 [1 + k4 (Omega/c)^2]; először minden pulzár a saját
korlátjával (Shao 13-14. egy.; használt: J1744-1134 1,64e-8, B1937+21 2,61e-8 = max(közölt, reprodukált)); meghaladja: >= 2 L;
alatta: <= L/2; nincs ítélet, ha |Delta4| > 0,3 min|alpha2-kalap|:
  - javasolt benchmark (24): J1744-1134: meghaladja 24 (46-63 x); B1937+21: meghaladja 24 (24-36 x).
  - régi benchmark (24): J1744-1134: meghaladja 24 (106-194 x); B1937+21: meghaladja 24 (80-131 x).
  - hangolt minimax csatolás (24): J1744-1134: meghaladja 17, a sorfejtés nem érvényes: nincs ítélet 7 (4-17 x); B1937+21: a sorfejtés nem érvényes: nincs ítélet 24.
  - hangolt zérus-felület gyökei (24): J1744-1134: a sorfejtés nem érvényes: nincs ítélet 24; B1937+21: a sorfejtés nem érvényes: nincs ítélet 24.
  - érvényes stabil scan-rács, számolt pontok (97): J1744-1134: meghaladja 96, a sorfejtés nem érvényes: nincs ítélet 1 (13-7941 x); B1937+21: meghaladja 69, a sorfejtés nem érvényes: nincs ítélet 28 (16-627 x).
  - az 1,6e-9-es egyesített korlát (Shao 15. egy.) külön állítás, Shao et al. feltevésétől függ (független pulzárok, közel
    azonos alpha2-kalap); csak ott, ahol mindkét sorfejtés érvényes és az arány 0,7-1,4; túllépve: javasolt benchmark 24/24; régi benchmark 24/24; hangolt minimax csatolás 0/24; hangolt zérus-felület gyökei 0/24; érvényes stabil scan-rács, számolt pontok 69/97.
  A felváltott o4_route2 sorokhoz képest ugyanabban a 176 csillag/csatolás pontban: 0 pulzáronkénti ítélet és 0 feltételes
  egyesített állítás változik (results/verdict_changes_o4.json).
  A TAL által keltett O(Omega^4) részre nincs független ellenőrzés, és az O(Omega^2) mezőket az ind_route2 megoldói adják
  (közös megoldók). Lásd results/omega4_verdicts.json.

Fájlok
  tal_aether_scan_EN.pdf, tal_aether_scan_HU.pdf   jelentések (forrás: docs_src/)
  fig*_EN.png / fig*_HU.png                       ábrák
  scripts/       a szkriptek (lásd az angol listát), mindegyik --check móddal
  results/       eredményfájlok (JSON, JSONL, CSV); a checks.json-t a run_checks.py írja
  refs/REFERENCES_LIST.txt   a megnyitott és ellenőrzött korlát-források listája (a PDF-eket nem terjesztjük)
  SHA256SUMS.txt     a ZIP minden fájljának ellenőrzőösszege (önmaga kivételével)

Ellenőrzés
  3. kiadás (2026-12-18) változásnapló a 2. kiadáshoz (10.5281/zenodo.25240718) képest: minden fizikai szám és ítélet változatlan;
  a csak olvasható bemenetek (v3 részhalmaz, summary_mine.json, ind_route2_SLy_1.40_new.json, validációs szkriptek és *_mm/*_zs JSON-ok) az inputs/ mappába kerültek,
  minden beégetett munkakönyvtár-útvonal eltávolítva, hozzáadva: ENVIRONMENT.txt, requirements.txt és az archívum minden fájlját lefedő SHA256SUMS.txt.
  Python 3 (numpy, scipy, matplotlib); minden csak olvasható bemenet az inputs/ mappában található, az O(Omega^4)
  szkriptekhez a validációs mappa o4_route2.py fájlja (csak olvasva importálva).
    cd scripts
    python3 run_checks.py          (minden --check mód; results/checks.json: 30 / 30 kilépési kód 0, futás: 2026-12-18 19:24:08 CET)
    python3 make_readme.py --check
    python3 build_docs.py --check
    python3 make_package.py --check
    sha256sum -c SHA256SUMS.txt        (a felső mappából)

Nyitott pontok
  a TAL által keltett O(Omega^4) részre nincs független ellenőrzés; közös O(Omega^2) megoldók (o4 és ind_route2); a fent
  felsorolt két TAL nélküli összevetési eset; az érvényes tartomány reprezentatív pontokban megállapítva; kis csatolásoknál
  néhány százalékos eltérés a v3 és az ind_route2 között; az éter és a CMB-keret egybeesése a TAL kozmológiában nincs
  megmutatva; az elhagyott rendek csak becsültek; a stabilitás csak statikus, külső Dirichlet-feltétellel; scan 2,
  zérus-felület 6, minimax 24 csillagon; a szigorú Gupta-olvasat TAL-ra nem egyértelmű; ADS nincs lekérdezve (nincs token).

Aláírás: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
