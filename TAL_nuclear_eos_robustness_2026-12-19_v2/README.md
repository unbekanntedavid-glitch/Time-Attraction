# TAL Nuclear Equation-of-State Robustness Study — revised version v2 (2026-12-19)

**Bilingual reproducible research archive (English & Hungarian)**  
**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Date:** December 19, 2026  
**Earlier version:** v1, DOI 10.5281/zenodo.25411391 (this archive is its revised version v2)

---

## English overview

This archive is the revised version v2 of the nuclear equation-of-state (EOS) robustness study of the Time Attraction Law (TAL) coupled to Einstein-aether gravity. It answers a four-point review of v1. The reports document every change from v1 to v2 and state what stands and what does not follow from this archive alone.

### Changes from v1 to v2

1. **Dimensional k4 and the headline claim.** k4 = B4/B2 - J3/I has geometric units km^2 = Omega^-2 (SI: s^2). v2 reports the dimensionless, frequency-dependent ratios rho42(f) = |B4 Omega^4|/|B2 Omega^2| and delta42(f) = |k4 Omega^2| at 100, 245.43, 300, 641.93 and 716.36 Hz and at the empirical Kepler frequency, the signed Kepler ratio k4,K, and the crossover frequencies. For SLy4 at 1.4 Msun, k4 = +189.34 km^2 = +2.107e-9 s^2, but rho42(642 Hz) = 0.1607 and delta42(642 Hz) = 0.0343. The v1 reading of |k4| ~ 150-320 as an O(Omega^4) breakdown is withdrawn.
2. **Branch B.** The module derive_independent_l1_aether.py, missing from v1, is bundled in code/. The l=1 and Route 2 calculations were re-run from scratch. v2 adds the exact non-linearized Route 2 minimax, a c1 scan constrained by l=1 stability, a c2 sensitivity check, and a per-object analysis of PSR B1937+21 (2.5e-8) and PSR J1744-1134 (1.5e-8). The fresh non-linearized 36-star minimax is 6.773e-8 (42.3 times the combined Shao et al. 2013 bound 1.6e-9, which assumes a star-independent alpha2hat), +0.44% above the linearized estimate on the same data.
3. **Convergence and PP smoothing.** Targeted interpolation and mesh studies show that the tabulated APR B4 and k4 are not converged (k4 from -295.2 to +7117.2 km^2 over interpolation variants), and BSk25 k4 changes by -8.14% from NR=2000 to NR=3000 (+264.35 to +242.83 km^2). A controlled tanh-smoothed PP family does not approach the sharp PP B4 as the smoothing width delta -> 0.
4. **Monotonicity and rounding.** No tested ordering in R_1.4 is strictly monotonic; all adjacent reversals are listed (mainly BSk21 -> BSk24). Every table cell is generated from the v2 JSON files, and code/verify_reports_v2.py checks the printed numbers against those files.

**What stands:** reproducible nuclear-EOS validation, the fresh l=1 thresholds at 1.4 Msun (c2,crit from 3.15e-7 to 6.11e-7), a strong quantified EOS sensitivity of B4 among the converged smooth EOSs, and a strong sensitivity to the treatment of crust-core transitions.

**What does not follow from this archive alone:** a general physical exclusion of TAL, a frequency-independent O(Omega^4) breakdown, closure of the open coupled l=1 dynamical problem, EOS-independent B4 values for the tabulated APR, or the sharp-PP result as the delta -> 0 limit of smoothed PP EOSs.

**Provenance note:** the Branch A coefficients were not recomputed from scratch in v2; they are the v1 solver outputs of coupled_o4_solve.py, enriched with units and frequency diagnostics, except core_BSk25_1.4, which was replaced by the v2 NR=3000 run.

### Contents

- code/ — solvers, drivers, report generator and report verifier (all paths relative)
- derivation/ — symbolic derivation files (pickle)
- eos_data/lalsuite/ — tabulated APR, DD2 and SLy4 EOS tables
- results/ — v2 JSON/CSV results, the v1 audit findings and the report-number verification output
- figures/ — fig1–fig4 (PDF + PNG)
- reports/ — bilingual reports (PDF + LaTeX source)
- LICENSE.txt, SHA256SUMS.txt

### Reproduction from a clean extraction

Run from the unpacked archive root (Python 3 with numpy, scipy, sympy, matplotlib; pdflatex for the reports):

    sha256sum -c SHA256SUMS.txt
    python3 code/validate_eos.py
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 code/run_branch_b_nuclear.py
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 code/run_branch_a_nuclear.py
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 code/run_convergence_and_pp_limit.py
    python3 code/audit_monotonicity_and_rounding.py
    python3 code/make_figures.py
    python3 code/generate_reports_v2.py
    python3 code/verify_reports_v2.py
    pdflatex -output-directory=reports reports/TAL_nuclear_eos_robustness_2026-12-19_v2_EN.tex   (twice; likewise for HU)

Background caches (results/bg_cache*, results/branch_a_checkpoints) are regenerated automatically and are not needed in the archive.

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

---

## Magyar összefoglaló

Ez az archívum az Idővonzás-törvény (TAL) és az Einstein-aether gravitáció nukleáris állapotegyenlet- (EOS-) robusztussági vizsgálatának javított v2 változata, amely a v1 (DOI: 10.5281/zenodo.25411391) négy pontból álló bírálatára válaszol. A jelentések minden v1 → v2 változást dokumentálnak, és rögzítik, mi marad meg, és mi nem következik önmagában ebből az archívumból.

### Változások a v1 és a v2 között

1. **Dimenziós k4 és a főkövetkeztetés.** A k4 = B4/B2 - J3/I mértékegysége geometriai egységekben km^2 = Omega^-2 (SI-ben s^2). A v2 közli a dimenziótlan, frekvenciafüggő rho42(f) és delta42(f) arányokat a 100, 245,43, 300, 641,93 és 716,36 Hz frekvencián és a Kepler-frekvencián, a k4,K arányt és az átváltási frekvenciákat. SLy4 esetén 1,4 Msun-nál k4 = +189,34 km^2 = +2,107e-9 s^2, de rho42(642 Hz) = 0,1607 és delta42(642 Hz) = 0,0343. A v1 azon értelmezését, hogy |k4| ~ 150–320 O(Omega^4)-es összeomlás, visszavonjuk.
2. **B ág.** A v1-ből hiányzó derive_independent_l1_aether.py modul a code/ mappában van. Az l=1 és a 2. útvonalbeli számításokat a nulláról újrafuttattuk. A v2 hozzáadja az egzakt, nem linearizált minimaxot, az l=1 stabilitással korlátozott c1-vizsgálatot, a c2-érzékenységi ellenőrzést és a PSR B1937+21 (2,5e-8), valamint a PSR J1744-1134 (1,5e-8) objektumonkénti elemzését. A friss, nem linearizált 36 csillagos minimax 6,773e-8 (a kombinált 1,6e-9 korlát 42,3-szerese; ez a korlát csillagtól független alpha2hat-ot feltételez), +0,44%-kal a linearizált becslés fölött.
3. **Konvergencia és PP-simítás.** A táblázatos APR B4 és k4 értéke nem konvergál az interpolációs skálával (k4 -295,2 és +7117,2 km^2 között); a BSk25 k4 értéke NR=2000-ről NR=3000-re -8,14%-kal változik (+264,35-ről +242,83 km^2-re). A tanh-simított PP-család B4 értéke delta -> 0 esetén nem tart az éles PP B4 értékéhez.
4. **Monotonitás és kerekítés.** A vizsgált R_1.4 szerinti rendezések egyike sem szigorúan monoton; minden megfordulást felsorolunk (főként BSk21 -> BSk24). Minden táblázatcella a v2 JSON-fájlokból készül, és a code/verify_reports_v2.py összeveti a közölt számokat ezekkel a fájlokkal.

**Ami megmarad:** a reprodukálható nukleáris EOS-validáció, a friss l=1 küszöbök 1,4 Msun-nál (c2,crit 3,15e-7 és 6,11e-7 között), a B4 erős, számszerűsített EOS-érzékenysége a konvergált sima EOS-ek között, valamint a kéreg-mag átmenetek kezelésének erős hatása.

**Ami ebből az archívumból önmagában nem következik:** általános fizikai TAL-kizárás, frekvenciafüggetlen O(Omega^4)-es összeomlás, a nyitott csatolt l=1 dinamikai probléma lezárása, EOS-független B4 a táblázatos APR esetén, illetve az, hogy az éles PP eredmény a simított PP EOS-ek delta -> 0 határesete lenne.

**Az adatok eredete:** az A ág együtthatóit a v2-ben nem számoltuk újra a nulláról; ezek a coupled_o4_solve.py v1-beli eredményei, kiegészítve a mértékegységekkel és a frekvenciafüggő jellemzőkkel, kivéve a core_BSk25_1.4 sort, amelyet a v2 NR=3000-es futása váltott fel.

### Reprodukció tiszta kicsomagolásból

A kicsomagolt archívum gyökeréből a fenti (angol részben felsorolt) parancsok futtathatók. A háttér-gyorsítótárakat a kód automatikusan újragenerálja.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
