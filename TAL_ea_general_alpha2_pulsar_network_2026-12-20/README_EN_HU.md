# TAL-Einstein-Aether General-alpha_2 Coupled Moving-Star Sensitivity & 6-System Pulsar Network (2026-12-20)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

---

## English Overview

This standalone reproducible research package extends the unified luminal-tensor Time Attraction Law (TAL)-Einstein-Aether strong-field empirical program (c_13 = 0, x_rel = 0, minimal universal matter coupling, G_N = G_ae / (1 - c_14/2)) by:

1. **Releasing alpha_2 = 0 to general alpha_2 != 0 (free c_2):** Exact closed-form mapping c_2(c_14, alpha_2) = c_14^2 / [(2 - c_14)*alpha_2 + c_14*(1 - 2*c_14)] and s_0^2(c_14, alpha_2) = c_14 / (c_14 + 2*alpha_2), confining Cherenkov-safe (s_0^2 >= 1) no-ghost (c_2 > 0) models to -(c_14*(1 - 2*c_14))/(2 - c_14) < alpha_2 <= 0.
2. **Incorporating five audit fixes (S01-S05):**
   - **S01:** Corrected origin inhomogeneous Frobenius coefficient C_{0,w} for general c_2 (zero symbolic residual; numerical check 3.44e-11).
   - **S02:** Exact Yagi et al. (2014, arXiv:1311.7144v4) Eqs. (110)-(116) including vector+scalar A_3, eccentric orbit-averaged monopole terms B_{1,2,3}, exact dipole C, and explicit upper bounds on preferred-frame V_CM terms.
   - **S03:** Format-aware tabulated spline validation (2-column APR, 9-column DD2) with fail-hard pre-filter NaN/Inf rejection and wrapper-state finiteness guards.
   - **S04:** Explicit r_0, r_max/R in {50, 100, 200}, and spectral (N_in, N_ex) convergence tables (r_max = 100 R production); true worst-case post-cancellation Method A-B discrepancy reported across all 64 (EOS, s_1^2, s_0^2) points.
   - **S05:** Strict domain guards, exact Voisin et al. (2020) red-noise-inclusive sigma_Delta, nominal Delta chi^2 threshold labeling (noting c_14 = 0 boundary unidentifiability), uniform EOS weights primary, and auto-generated verdicts.
3. **Expanding to 6 empirical channels:** PSR J0337+1715, Double Pulsar PSR J0737-3039A/B, PSR J1738+0333, PSR J1012+5307, massive 2.01 M_sun PSR J0348+0432 (all 4 EOSs verified causal and stable at 2.01 M_sun), and weak-field Solar System PPN (alpha_1, alpha_2), strictly keeping isolated MSP strong-field rotational alpha_2_hat separate.

### Key Numerical Findings (Uniform Shared-EOS Primary, Nominal Delta chi^2 = 3.841)
- **Two-solver BVP agreement (384 strong-field points, M = 1.25-2.01 M_sun):** Method A (DOP853 shooting) vs. Method B (Radau + Chebyshev-Lobatto collocation) max relative discrepancy <= 1.415e-3.
- **Impact of asymmetric NS-WD binaries (alpha_2 = 0, 1 <= s_1^2 <= 100):** Tightens nominal 1D 95% CL c_14 bound from 2.512e-6 to 1.813e-6 at s_1^2 = 1 (-27.8%) and from 3.580e-6 to 3.169e-6 profiled over 1 <= s_1^2 <= 100 (-11.5%).
- **General alpha_2 corridor & Solar System PPN:** Releasing alpha_2 (1 <= s_0^2 <= 100) relaxes the 5-pulsar profiled bound from 3.169e-6 to 3.959e-6 (+24.9%). Within the tested domain (1 <= s_0^2, s_1^2 <= 100), weak-field Solar System PPN essentially removes the profile-bound relaxation caused by releasing alpha_2 (3.959e-6 -> 3.198e-6; ln B_10 = -1.544 log-uniform / -4.267 linear). Profile-bound tightening alone does not by itself prove that every allowed cancellation region has vanished, and derives strictly from weak-field Solar System PPN (alpha_1, alpha_2), not from identifying isolated MSP strong-field alpha_2_hat with weak-field alpha_2.
- **Fisher conditioning:** Structural Fisher rank increase (2 -> 3 in scaled (c_14/10^-6, log10(s_1^2), alpha_2/10^-6) coordinates) is not parameter measurement (s_1^2 remains weakly constrained alongside the improved upper bound).
- **Open scope:** Future instrument-specific detectability promises (FAST/MeerKAT/SKA) and strong-field O(v^2) rotational isolated MSP alpha_2_hat calculations remain explicitly open.

### Verification Commands (Clean Extraction)
    sha256sum -c SHA256SUMS.txt
    python3 code/verify_package.py
    python3 code/run_all.py

---

## Magyar összefoglaló

Ez az önálló, tiszta környezetben is futtatható kutatási csomag az egységes fényszerű tenzormódú TAL-Einstein-Éter erős-terű empirikus programot (c_13 = 0, x_rel = 0) bővíti általános alpha_2 != 0 (szabad c_2) esetre és 6 empirikus csatornára (PSR J0337+1715, PSR J0737-3039A/B, PSR J1738+0333, PSR J1012+5307, a 2,01 M_sun tömegű PSR J0348+0432, valamint a gyengetérbeli Naprendszer-PPN (alpha_1, alpha_2)), szigorúan elkülönítve az izolált MSP erős-terű rotációs alpha_2_hat paraméterétől.

- **S01-S05 audit-javítások:** eredet-Frobenius javítás (0 szimbolikus maradék), pontos Yagi et al. (2014) 110-116. egyenletek (vektor+skalár A_3, excentrikus monopólus, V_CM korlát), formátum-helyes DD2/APR tábla-audit + szűrés előtti NaN-visszautasítás (10/10 negatív kontroll), r_0/r_max/spektrális konvergencia-táblák, és mind a 4 EOS (SLy4, BSk24, DD2, APR) igazolt kauzalitása és stabilitása M = 2,01 M_sun tömegnél.
- **Két független BVP-megoldó (384 pont):** A és B módszer globális legnagyobb eltérése <= 1,415e-3.
- **Aszimmetrikus NS-WD hatás (alpha_2 = 0):** c_14 nominális 1D 95% CL korlát 2,512e-6 -> 1,813e-6 (s_1^2 = 1, -27,8%) és 3,580e-6 -> 3,169e-6 (1 <= s_1^2 <= 100-ra profilozva, -11,5%).
- **Általános alpha_2 folyosó:** A vizsgált tartományban (1 <= s_0^2, s_1^2 <= 100) a gyengetérbeli Naprendszer-PPN lényegében megszünteti az alpha_2 feloldásából eredő profilhatár-lazulást (3,959 -> 3,198 x 10^-6; ln B_10 = -1,544 log-egyenletes / -4,267 lineáris), szigorúan a gyengetérbeli Naprendszer-PPN (alpha_1, alpha_2) alapján (nem az izolált MSP erős-terű alpha_2_hat azonosításával). A strukturális Fisher-rang növekedése (2 -> 3) nem paramétermérés (s_1^2 gyengén korlátozott marad).
- **Nyitott kör:** A jövőbeli teleszkópos detektálhatósági ígéretek (FAST/MeerKAT/SKA) és az izolált MSP alpha_2_hat erős-terű O(v^2) rotációs modellje nyitva maradtak.
