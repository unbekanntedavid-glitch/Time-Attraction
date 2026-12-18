================================================================================
Time Attraction Law (TAL): Independent TAL-Coupled O(Omega^4) B4 & k4 Code
Idővonzási Törvény (TAL): Független TAL-csatolt O(Omega^4) B4 és k4 kód
================================================================================
Author / Szerző: David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
Date / Dátum:    2026-12-18

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

--------------------------------------------------------------------------------
ENGLISH OVERVIEW
--------------------------------------------------------------------------------
This standalone archive provides a second, genuinely independent symbolic
derivation and numerical implementation of the TAL-coupled and admixture-coupled
O(Omega^4) neutron-star spin-precession response (B4 and k4), closing the open
credibility gap flagged in validation r4 (DOI 10.5281/zenodo.25397339) and
O(Omega^4)/O(Omega^2) v2 (DOI 10.5281/zenodo.25393531).

Method (distinct from o4_route3.py):
- Symbolic derivation from the covariant Einstein-aether + scalar TAL/admixture
  action in SymPy (code/derive_coupled_o4.py, code/verify_coupled_o4_symbolic.py).
- Fixed-grid, EOS-kink-aligned 4th-order Hermite-Simpson (Lobatto IIIA) sparse
  linear BVP solver on segmented log-r intervals (code/coupled_o4_solve.py),
  with exact Schwarzschild Q_l Robin exterior BCs for scalar harmonics.
- No solver code from o4_route3.py is imported, wrapped, or reused.

Key verified results (24 cases across 6 stars):
- Null tests: pure-aether c14=0 gives |B4|/c2 = 2.43e-3 km^5 (3.4x tighter than
  o4_route3's 8.2e-3); TAL-off pure-aether SLy 1.4 b1 matches v2 to -0.005% at
  200 R and +0.061% at 800 R; isotropic l=0 cancellation |dB4| < 1e-15;
  orthonormal uhat^r = sqrt(g_rr) u^r cancellation of m4l' delta shells proven
  symbolically to < 1e-15.
- Benchmark stars + H4 1.27 (SLy 1.4, APR4 1.4, H4 1.4, MPA1 1.4, H4 2.0,
  H4 1.27, SLy 1.4 old): k4 agrees with o4_route3 to +0.019% .. +0.087% (<0.1%).
  No anomaly near the H4 1.27 near-soft a3 mode (k4: +0.087%, qerr_a3 < 1e-15).
- Rescue-grid admixture sequence (SLy 1.4, a/b = 10 .. 10^4): k4 agrees to
  +0.08% .. +0.56% for a/b <= 1000, and -2.17% / -1.23% across the B2 zero
  crossing (a/b = 3000, 10^4). All physics verdicts remain unchanged.

Quick reproduction (after unpacking anywhere):
  sha256sum -c SHA256SUMS.txt
  python3 run_all.py --check

--------------------------------------------------------------------------------
MAGYAR ÁTTEKINTÉS
--------------------------------------------------------------------------------
Ez az önálló archívum egy második, valóban független szimbolikus levezetést és
numerikus megoldót ad a TAL-csatolt és keverési (admixture) csatolt O(Omega^4)
neutroncsillag spin-precessziós válaszhoz (B4 és k4), lezárva a validation r4
(DOI 10.5281/zenodo.25397339) és az O(Omega^4)/O(Omega^2) v2
(DOI 10.5281/zenodo.25393531) csomagokban jelzett nyitott hitelességi rést.

Módszer (az o4_route3.py B-spline kódjától függetlenül):
- Szimbolikus levezetés a kovariáns Einstein-éter + skalár TAL/keverési hatásból
  SymPy-ban (code/derive_coupled_o4.py, code/verify_coupled_o4_symbolic.py).
- Rögzített rácsú, EOS-töréspontokra illesztett 4. rendű Hermite-Simpson
  ritkamátrixos lineáris BVP-megoldó szegmentált ln(r) intervallumokon
  (code/coupled_o4_solve.py), egzakt Schwarzschild Q_l Robin külső feltételekkel.

Fő ellenőrzött eredmények (24 eset, 6 csillag):
- Nulltesztek: tiszta éter c14=0 |B4|/c2 = 2,43e-3 km^5; TAL-mentes tiszta éter
  SLy 1,4 b1 -0,005% (200 R) és +0,061% (800 R); izotrop l=0 kioltás < 1e-15;
  ortonormált uhat^r folytonossági kioltás m4l'-re szimbolikusan < 1e-15.
- Benchmark csillagok és H4 1,27: k4 egyezés az o4_route3-mal +0,019% .. +0,087%.
- Mentőrács keverési sor (SLy 1,4, a/b = 10 .. 10^4): k4 egyezés +0,08% .. +0,56%
  (a/b <= 1000), -2,17% / -1,23% a B2 zérusátmenetnél (a/b = 3000, 10^4).
  Egyetlen fizikai ítélet sem változik.

Gyors reprodukálás (tetszőleges mappába kicsomagolva):
  sha256sum -c SHA256SUMS.txt
  python3 run_all.py --check
