TAL_l1_stability_2026-12-15 v6 - README (EN / HU)
© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

=== EN ===
What this is
Time-domain test of the static l=1 negative mode found in the TAL U2-Y neutron-star aether scan (2026-12-15).
Question: is the static Morse-index instability a real dynamical instability, is the growth rate robust against the outer
boundary condition and the discretisation, and does the stability classification or the scan's |alpha2-hat| conclusion change?
v6 (this version, 18 December 2026) is a standalone reproducibility update to v5 (DOI 10.5281/zenodo.25285887); all physics numbers and verdicts are unchanged.
Changelog v5 -> v6 (fixes vs 10.5281/zenodo.25285887):
  - Bundled read-only v3 modules under inputs/v3/ and aether-scan inputs under inputs/aether_scan/.
  - Removed hardcoded /workspace paths from scripts/l1core.py, derive_l1_dynamics.py, stability_all.py, threshold.py, build_docs.py, requirements.txt, and README.
  - All 29/29 checks in scripts/run_checks.py now run and pass standalone without external directories.
  - Added ENVIRONMENT.txt and full-archive SHA256SUMS.txt.
Prior v5 additions (v4 was not released): adds for gate 3: a constrained coupled time evolution (scripts/coupled_mol.py, results/coupled_mol.json), an SBP
staggered fluid and regular-centre metric variables with a no-aether control (results/gate3_attempts.json, noaether_control.json)
a local Frobenius analysis of H2 at the centre with the l=1 fluid regularity Vh = W in r < 1e-3 R (attempt 5, scripts/gate3_frobenius.py)
and its TAL_CORE sensitivity check (scripts/gate3_core_sensitivity.py), the l=1 translation zero mode and the centre-of-mass condition
(attempt 6, scripts/gate3_cm.py, results/gate3_cm.json), the expected H2 centre exponent 3 (the earlier +1 is withdrawn),
and the data-based gate-3 class (scripts/gate3_classify.py, results/gate3_class.json: class B, gate 3 open),
the Euler-shift note for the two smallest shifts, and a fresh check run. v3 added: the cause and convergence of the shooting-sourced constraint violation (gate 2), the fluid Euler equations
(derived, conservative form) and the shift with explicit fluid inertia, the record of the coupled metric-matter time-evolution
attempts (gate 3), Fig. 8, and a fresh run of the check suite (results/checks.json written by scripts/run_checks.py).
Short answer (details and all numbers in docs/*.pdf, every number read from results/*.json):
- Yes, on the frozen metric: exponential growth appears exactly where the Sturm count of H - s M is positive, with
  sigma = sqrt(-omega^2_min), and nowhere else; independent of the outer condition (Dirichlet, Neumann, Robin, Sommerfeld,
  absorbing layer) except for a Neumann-only box mode that vanishes as r_out^(-3/2).
- 3 of the 420 points the scan called stable are unstable (hidden by the scan's -1e-9 threshold); none moves the other way.
- On the c1 = 1e-5 row alpha2-hat also vanishes on stable stars right next to its divergence, in windows ~1e-10 wide where the
  O(w^2) expansion is stretched; conditional, not a rescue.
- The scan's conclusion stands at leading order in Omega^2: no stable grid point with |alpha2-hat| <= 1.6e-9 (smallest 1.12e-8).
- Metric-coupled l=1 computation (linearised Einstein equations with the fluid, gauge K=h0=h1=0, Hamiltonian and momentum
  constraints kept; residual -> 0 with N): no classification changes. Wording: the coupled static/eigenvalue problem has a negative mode, but its dynamical interpretation is not established; stability does not follow from this either. SLy 1.4 c1=1e-2 shooting (balanced Magnus, r_out=1e4 R): omega^2 = -7.873147e-03 km^-2.
Gates for that wording (what passed, what is open):
  (1) Shift error budget - passed as a bound only. SLy 1.4 c1=1e-2: relative shift (-2.5 +- 2.7)e-4, consistent with zero, so no
      detectable, well-determined shift follows; it is an upper bound |delta omega^2 / omega^2| <= 5.2e-4, not a measured shift.
      With the fluid Euler equations added to the response: -2.0e-4 (Einstein equations only -2.5e-4) at N=38400, inside the error bar.
  (2) Same mode by two methods - passed. Shooting (r_out=1e3/1e4 R) vs sparse finite elements, common Dirichlet condition: eigenvalue,
      profile (max diff 3.4e-3), nodes, centre regularity, outer boundary agree. The earlier large shooting-sourced constraint
      violation (3.5e-2, 4.8e-2, 1.3e-2 at N = 9600, 19200, 38400; observed orders p = log2(r_N/r_2N) = -0.45, 1.83, non-monotone)
      came from evaluating the 20000-step shooting profile at the 80000-step root (matching residual 4.5e-8 instead of 4e-12, flux
      mismatch at r = R): a fixed defect, not a discretisation error. With the root of the same shooter and a cubic-spline source:
      5.1e-4, 7.0e-5, 9.3e-6, p = 2.86, 2.91 (finite-difference operator of order 2), below the finite-element-sourced violation at
      every N (1.4e-2, 1.2e-3, 9.6e-5, p = 3.59, 3.61). With the shooting ODE's own derivatives: 4.8e-6, 7.7e-7, 3.4e-7 (floor set by
      the least-squares regularisation). Linear interpolation does not converge (0.26, 0.20, 0.24). Table and Fig. 8 in the PDFs.
  (3) Physical growth - passed on the frozen metric only (energy-norm rate = sqrt(-omega^2), kinetic matrix positive definite).
      OPEN for the coupled system: a coupled metric-matter time evolution (SLy c1=1e-2, H4 c1=1e-3) was attempted
      (scripts/coupled_td.py, results/coupled_td.json) but no stable scheme was reached. Tried: BDF2 on all operators with the six
      Einstein equations by least squares; the same plus the fluid Euler equations; square systems (fluid Euler + three Einstein
      equations, outer H2=H0=0, centre regularity). Without the aether source, where nothing may grow, the metric + fluid sector
      still grows: least squares H4 0.057/0.078/0.093 km^-1 at N=1200/2400/4800 (decays with the fluid frozen); square schemes
      H4 (N=4800) 3.8e-3 to 3.0e-2 km^-1 vs sigma 1.2e-2, SLy (N=4800) 4.6e-2 to 8.6e-2 km^-1 vs sigma 8.9e-2. With the aether on
      (H4, N=2400) the fitted rates differ from the Laplace-domain s_coupled = 9.42e-3 km^-1 (discrete value at N=2400; grid-converged 1.2049e-2) by up to 195 %. The spurious rates
      depend on N and dt and are as large as the physical rate, so no gauge-invariant growth rate is attributed to the instability;
      a well-posed (hyperbolic, constraint-damped) l=1 Einstein-fluid-aether formulation is needed (v3 status).
      v4, constrained formulation (scripts/coupled_mol.py): fluid Euler + E_H0, E_H1, E_h1 (no radiative metric dof at l=1),
      constraint ODEs integrated one-sidedly (from the centre / from r_out), centre W'=Vh'=0, BDF2; E_H2, E_K, E_h0 monitored.
      Causes of the earlier spurious growth found: the centre condition Vh(r0)=W(r0) (one real spurious eigenvalue, H4 2.4e-2 km^-1
      at N=200) and the odd-even null space of centred first derivatives in the constraint ODEs (exterior checkerboard in H0,H1,H2
      and the aether; with the aether on it gave 12 x s_coupled). Results of attempt 2 (recorded only, not interpreted: the no-aether control below does not pass): where stable, the rate of q equals s_coupled to
      -1.3e-6 (H4 N=2400), -2.6e-5 (H4 N=4800), +5.2e-4 (SLy N=4800), the same at dt = 0.05/s and 0.025/s; the eigenvalue of the
      discrete coupled system next to s_coupled agrees with the Laplace value at every N (to 5.2e-4). Without the aether the
      constraint violation converges (H4 2.5e-5, 5.1e-6, 1.8e-6, 2.5e-7 at N=1200..9600; SLy 3.1e-5, 7.0e-6, 1.8e-6, 3.9e-7).
      NOT PASSED: at N=9600 a grid-scale exterior mode of the aether-metric loop (finite-element aether, finite-difference metric,
      discrete coupling not adjoint) grows faster (q rate 3.6-7.5 x s_coupled for H4, 3.4-7.1 x for SLy); at N=4800 with
      dt=0.025/s it contaminates the aether norm and H0(R) (constraint violation 0.17, 0.16); without the aether real eigenvalues
      up to 2.9e-3 (H4) and 1.0e-3 km^-1 (SLy) remain (late fluid-norm rates from a smooth seed <= 8.4e-4 km^-1). The coupled
      rate is measured in the time domain only for N <= 4800, where the frozen sigma itself is not converged. Gate 3 open.
      v5, attempt 3: the fluid on a staggered grid built as a summation-by-parts pair (W on cell faces, Vh and h = dp/(eps+p) at
      the nodes, divergence form, free-surface ghost value; scripts/coupled_mol.py staggerize). In the energy weights the fluid
      block has asymmetry 4.4e-12 (colocated scheme: 1.8e-1) and a semi-definite symmetric part (eigenvalues -2.6e-18 ...
      1.3e-1): the odd-even null space is gone by construction (results/gate3_attempts.json). Attempt 4: regular-centre metric
      variables H0 = r H0^, H1 = r^2 H1^, H2 = r H2^ (product rule in every Einstein row), H2^'(r0) = 0, first-node background
      derivatives corrected. Order (set by the author): the no-aether control first (eigen series N = 1200/2400/4800 and long
      runs, results/noaether_control.json); aether-on rates are interpreted only if it passes. With attempt 4 alone the control
      did not pass (largest real eigenvalue H4 1.1e-2/7.1e-3/5.5e-3, SLy 3.3e-3/2.1e-3/9.1e-3 km^-1; median H2 centre exponent
      -1.97, irregular branch). Attempt 5: a local Frobenius analysis of E_H0 (alpha r H2' + c0 H2 = S) gives the indicial
      exponent -2.00 of the homogeneous branch (r^-2); the fluid enters as c_W (W - Vh), so single-node violations of the l=1
      regularity W - Vh = O(r^2) drove the r^-2 tail. Remedy: for r < 1e-3 R the angular Euler row is replaced by Vh = W
      (results/gate3_frobenius.json, results/noaether_control_attempt4.json). Control: H4 c1=1e-3: largest real eigenvalue
      6.9e-4/6.0e-4/1.2e-3 km^-1 (N=1200/2400/4800), (a) not passed; constraint violation E_H2 1.3e-4/4.4e-5/2.4e-5, E_K
      2.0e-5/4.7e-6/9.0e-7, E_h0 2.4e-4/1.7e-4/1.3e-4, (b) passed; largest deviation of the H0/H1/W/Vh centre exponents 2.4e-3,
      (c) not passed; SLy c1=1e-2: largest real eigenvalue 5.8e-4/1.4e-3/1.1e-3 km^-1 (N=1200/2400/4800), (a) not passed;
      constraint violation E_H2 4.1e-5/6.4e-6/3.1e-6, E_K 1.2e-5/3.4e-6/6.9e-7, E_h0 8.2e-6/7.7e-6/4.8e-6, (b) passed; largest
      deviation of the H0/H1/W/Vh centre exponents 5.0e-3, (c) not passed. Expected centre exponent of H2 in this gauge (K = h0
      = h1 = 0) is 3 (H2^ ~ r^2): the forced regular Frobenius branch and the exact GR translation (H2 = lam' R + 2 R', the O(r)
      parts cancel) agree; the +1 stated earlier is the r^l rule of Regge-Wheeler-type gauges, not valid here, and is withdrawn.
      Measured fit exponents (N = 1200/2400/4800, innermost nodes next to the fixed r0): H4 1.65/1.87/2.02 (Aitken 2.26); local
      slope at r = 1e-2 R -5.57e-1..2.56; SLy 1.66/1.88/2.03 (Aitken 2.27); local slope at r = 1e-2 R -4.10e1..1.32. The
      extrapolated limit stays below 3 and the local slope of the late-time H2 at r = 1e-2 R scatters; next to the fixed r0 the
      slope is ~1 (inner boundary row H2^'(r0) = 0): (c) = irregular branch removed, regular exponent not yet reached. Attempt
      6: the rigid translation (with its gauge metric) is an exact s = 0 solution of the continuum; the discretisation splits it
      into s ~ +-sqrt(residual). scripts/gate3_cm.py (results/gate3_cm.json): residual of the discrete s = 0 operator on the
      translation, largest real no-aether eigenvalue (top, km^-1) and the mass-weighted overlap of its eigenvector with the
      translation, and the largest eigenvalue with the centre-of-mass (CM) condition: H4 N=1200: residual 2.1e-3, top 1.1e-2,
      overlap 1.00, with CM 6.9e-4; H4 N=2400: residual 2.8e-4, top 1.3e-3, overlap 3.85e-3, with CM 6.0e-4; H4 N=4800: residual
      1.6e-4, top 5.1e-3, overlap 1.00, with CM 1.2e-3; SLy N=1200: residual 9.0e-4, top 5.0e-4, overlap 5.39e-1, with CM
      5.8e-4; SLy N=2400: residual 4.4e-4, top 2.1e-4, overlap 5.82e-5, with CM 1.4e-3; SLy N=4800: residual 7.7e-5, top 1.2e-3,
      overlap 1.87e-4, with CM 1.0e-3. The CM condition (mass-weighted dipole = 0 by a Lagrange multiplier; a consequence of
      momentum conservation, exact with the aether off) removes only the translation direction; the aether-on pencil eigenvalue
      next to s_coupled changes by at most 7.7e-5 at N >= 2400. Laplace-domain s_coupled of each configuration (km^-1): H4
      N=1200: 1.7784e-3; H4 N=2400: 9.4176e-3; H4 N=4800: 1.1386e-2; SLy N=2400: 4.1936e-2; SLy N=4800: 7.7994e-2. The control
      was rerun with it (results/noaether_control.json; attempt 5: results/noaether_control_attempt5.json). Control overall: not
      passed. Credibility check (scripts/gate3_topeigs.py, results/gate3_topeigs.json; reproducible extraction with a fixed
      ARPACK start vector), TAL_CORE = 0/5e-4/1e-3/2e-3, largest real part of the no-aether eigenvalues km^-1: H4 N=2400:
      5.8e-3/2.7e-3/1.3e-3/4.6e-4 (core nodes 293/398/502); H4 N=4800: 5.4e-3/5.1e-3/5.1e-3/5.1e-3 (core nodes 587/796/1005);
      SLy N=2400: 1.6e-3/6.1e-4/4.4e-4/9.5e-4 (core nodes 272/378/485); SLy N=4800: 7.1e-3/2.0e-3/1.2e-3/1.4e-3 (core nodes
      544/757/970). (1) Depends strongly on TAL_CORE (spread factor up to 5.84; H4 N=2400: 5.8e-3/2.7e-3/1.3e-3/4.6e-4): a
      larger core suppresses the spurious modes, so the core treatment acts as a tuning knob on them. The value 1e-3 is kept; no
      core size is chosen because it looks best, and the reduction is not used as evidence; the control is not passed. (2)
      Frozen-metric sigma and the aether-on pencil eigenvalue next to s_coupled change by at most 8.8e-5 (relative) against the
      pre-remedy value (tolerance 1e-4: met). (3) The grid is uniform in ln r; the core holds a node count proportional to N, at
      least 272 nodes in every case; the condition can be stated per node count. Relative difference between the pencil
      eigenvalue and the Laplace-domain s_coupled: H4 N=2400 (s_coupled 9.4176e-3): -1.4e-5/-1.8e-5/-1.8e-5/-1.8e-5; H4 N=4800
      (s_coupled 1.1386e-2): -2.5e-5/-1.5e-5/-1.5e-5/-1.5e-5; SLy N=2400 (s_coupled 4.1936e-2): 2.2e-2/2.2e-2/2.2e-2/2.2e-2; SLy
      N=4800 (s_coupled 7.7994e-2): 6.1e-4/5.2e-4/5.2e-4/5.2e-4. It does not depend on the core size; for SLy c1=1e-2 it is +2.2
      % at N=2400 and +5.2e-4 at N=4800 (a discretisation difference converging with N, recorded as a gap at SLy N=2400), and at
      the 1e-5 level for H4. Configurations: H4 s_coupled = 9.418e-3 km^-1 belongs to N=2400, 1.1386e-2 km^-1 to N=4800,
      1.778e-3 km^-1 to N=1200 (discrete values). Grid convergence (scripts/scoupled_convergence.py,
      results/scoupled_convergence.json): N is the number of aether finite elements in every script; TAL_CORE and the CM
      condition do not enter s_coupled. H4 c1=1e-3, N=1200/2400/4800/9600/19200: s_coupled =
      1.7784e-3/9.4176e-3/1.1386e-2/1.1882e-2/1.2006e-2 km^-1; observed order of omega^2 1.08/1.82/1.95; Richardson: s_coupled =
      1.2049e-2 +- 4e-5 km^-1; independent ODE shooting: 1.2048e-2 km^-1; SLy c1=1e-2, N=2400/4800/9600/19200/38400: s_coupled =
      4.1936e-2/7.7994e-2/8.6383e-2/8.8201e-2/8.8608e-2 km^-1; observed order of omega^2 1.59/1.87/1.97; Richardson: s_coupled =
      8.8726e-2 +- 1e-4 km^-1; independent ODE shooting: 8.8731e-2 km^-1. The negative mode and s_coupled are grid-converged;
      the values at N<=4800 are under-resolved (H4: 85 %/22 %/6 % below the extrapolated value at N=1200/2400/4800) because the
      mode lies close to its threshold. The gate-3 rate comparisons are made at equal N (consistency of the discrete system, not
      the continuum rate). Earlier versions: v3 and v4 quote s_coupled = 9.42e-3 km^-1 (H4, N=2400) without that label; it is
      the N=2400 discrete value, 22 % below the converged rate. The gate-1/2 statements of v1-v4 are unaffected. Classification
      (results/gate3_class.json): class B: growth is seen with the aether on but cannot be separated from the spurious modes of
      the no-aether control; its rates are not interpreted, no time-domain instability of the coupled system is claimed; gate 3
      stays an open numerical gate. Claim: the coupled static/eigenvalue problem has a negative mode, but its dynamical
      interpretation is not established; stability does not follow from this either. This affects the stability argument only:
      the separately computed spin-precession tension is not removed by it; its model and observational conditions are treated
      separately and stay as stated.
  Window stability of the stored traces (0.6% over 54 traces) does not replace the profile comparison or the physical-mode check.
  Plain shooting at r_out=1e5 R overflows.
- O(Omega^4) is not computed; near-bound verdicts stay conditional.

Contents
docs/        TAL_l1_stability_2026-12-15_EN.pdf, _HU.pdf (the report)
docs_src/    LaTeX sources (generated by scripts/build_docs.py)
figures/     fig1-fig8, EN and HU versions
scripts/     l1core.py (finite elements, Sturm count, Newmark), derive_l1_dynamics.py (sympy), stability_all.py, time_domain.py,
             threshold.py, shooting.py (Magnus shooting), convergence.py, rout_study.py, mode_profiles.py, coupled_matter.py,
             derive_l1_metric.py + l1metric.py (metric-coupled l=1 system), l1sparse.py (sparse finite elements),
             shooting_scaled.py (balanced Magnus shooting), extra_checks.py (memory, two-method profiles, r_out/N, time domain, surface,
             shift error budget), gate2_residual.py (constraint-violation convergence), derive_fluid_euler.py (fluid Euler, sympy),
             euler_shift.py (shift with fluid inertia), coupled_td.py (coupled time-evolution attempts), coupled_mol.py
             (constrained coupled time evolution, SBP staggered fluid, regular-centre metric), gate3_attempts.py, gate3_frobenius.py,
             gate3_core_sensitivity.py, gate3_cm.py, gate3_topeigs.py, scoupled_convergence.py (grid convergence of s_coupled), gate3_classify.py,
             docs_metric.py,
             make_figures.py, build_docs.py, run_checks.py, make_package.py
results/     JSON / JSONL results, time_traces/*.npz, checks.json (written by run_checks.py)
refs/        REFERENCES_LIST.txt
SHA256SUMS.txt   checksums of every packaged file
ENVIRONMENT.txt  tested Python/package/LaTeX versions
inputs/          bundled read-only v3 and aether-scan subsets

Reproduce
Python 3 with numpy, scipy, sympy, matplotlib (requirements.txt); pdflatex for the PDFs.
All required read-only subsets of v3 (DOI 10.5281/zenodo.25229897) and the aether scan are bundled under inputs/ (override with TAL_V3_DIR / TAL_SCAN_RESULTS / TAL_SCAN_SCRIPTS if desired).
  cd scripts; python3 run_checks.py        (re-computes stored numbers, writes results/checks.json)
  sha256sum -c SHA256SUMS.txt

=== HU ===
Mi ez
A TAL U2-Y neutroncsillag éter-scanben (2026-12-15) talált statikus l=1 negatív módus időtartománybeli ellenőrzése.
Kérdés: valódi dinamikus instabilitás-e a statikus Morse-index szerinti instabilitás, robusztus-e a növekedési ráta a külső
peremfeltételre és a diszkretizációra, és változik-e a stabilitási besorolás vagy a scan |alpha2-kalap| következtetése?
A v6 (ez a változat, 2026. december 18.) a v5 (DOI 10.5281/zenodo.25285887) önállóan újrafuttatható javítása; minden fizikai szám és ítélet változatlan.
Változásnapló v5 -> v6 (javítások a 10.5281/zenodo.25285887 kiadáshoz képest):
  - A csak olvasható v3 modulok az inputs/v3/, az éter-scan bemenetek az inputs/aether_scan/ mappába kerültek.
  - Minden beégetett /workspace elérési út eltávolítva (scripts/l1core.py, derive_l1_dynamics.py, stability_all.py, threshold.py, build_docs.py, requirements.txt, README).
  - A scripts/run_checks.py mind a 29/29 ellenőrzése külső könyvtár nélkül önállóan lefut és sikeres.
  - Hozzáadva: ENVIRONMENT.txt és az archívum minden fájlját lefedő SHA256SUMS.txt.
Korábbi v5 bővítések (a v4 nem jelent meg): a 3. kapuhoz hozzáadja: kényszeres csatolt időfejlesztés (scripts/coupled_mol.py, results/coupled_mol.json), SBP
eltolt rácsú folyadék és reguláris centrumú metrikus változók éter nélküli kontrollal (results/gate3_attempts.json,
noaether_control.json), a H2 centrumbeli Frobenius-analízisét az l=1 folyadékregularitással (Vh = W, r < 1e-3 R; 5. kísérlet,
scripts/gate3_frobenius.py) és annak TAL_CORE-érzékenységi ellenőrzését (scripts/gate3_core_sensitivity.py), az l=1 eltolási nullmódust és
a tömegközépponti feltételt (6. kísérlet, scripts/gate3_cm.py, results/gate3_cm.json), H2 várt 3-as centrumkitevőjét (a korábbi +1-et
visszavonjuk), és a 3. kapu adatokból képzett osztálya (scripts/gate3_classify.py, results/gate3_class.json: B osztály,
a 3. kapu nyitott);
a két legkisebb eltolásra vonatkozó Euler-megjegyzést és az ellenőrzések friss futását. A v3 hozzáadta: a lövéses forrású kényszersértés okát és konvergenciáját (2. kapu), a folyadék Euler-egyenleteit
(levezetve, konzervatív alakban) és az eltolást explicit folyadéktehetetlenséggel, a csatolt metrika-anyag időfejlesztési kísérletek
leírását (3. kapu), a 8. ábrát, és az ellenőrző csomag friss futását (a results/checks.json-t a scripts/run_checks.py írja).
Röviden (részletek és minden szám a docs/*.pdf fájlokban, minden szám a results/*.json fájlokból):
- Igen, rögzített metrikán: exponenciális növekedés pontosan ott van, ahol a H - s M Sturm-száma pozitív, sigma = sqrt(-omega^2_min)
  rátával, máshol nincs; a külső feltételtől (Dirichlet, Neumann, Robin, Sommerfeld, elnyelő réteg) független, kivéve egy csak
  Neumann-feltétellel létező dobozmódust, amely r_out^(-3/2) szerint eltűnik.
- A scan által stabilnak nevezett 420 pontból 3 instabil (a scan -1e-9-es küszöbe elrejtette őket); fordítva egy pont sem mozdul.
- A c1 = 1e-5 soron alpha2-kalap stabil csillagon is nullára megy a divergenciája mellett, ~1e-10 széles ablakokban, ahol az
  O(w^2) sorfejtés túlfeszített; feltételes, nem mentőöv.
- A scan következtetése Omega^2-ben vezető rendben áll: nincs stabil rácspont |alpha2-kalap| <= 1,6e-9 értékkel (legkisebb 1,12e-8).
- Metrikával csatolt l=1 számítás (linearizált Einstein-egyenletek a folyadékkal, K=h0=h1=0 mérték, a Hamilton- és impulzuskényszerek
  megtartva; a maradék N-nel nullához tart): besorolás nem változik. Megfogalmazás: a csatolt statikus/sajátérték-feladatban negatív módus van, de dinamikai értelmezése nem igazolt; ebből a stabilitás sem következik. SLy 1,4 c1=1e-2 lövés (kiegyensúlyozott Magnus, r_out=1e4 R): omega^2 = -7,873147e-03 km^-2.
A megfogalmazás kapui (mi van rendben, mi nyitott):
  (1) Az eltolás hibakerete - csak korlátként rendben. SLy 1,4 c1=1e-2: relatív eltolás (-2,5 +- 2,7)e-4, nullával
      összeegyeztethető, így kimutatható, jól meghatározott eltolás nem következik belőle; ez felső korlát,
      |delta omega^2 / omega^2| <= 5,2e-4, nem mért eltolás. A folyadék Euler-egyenleteivel a válaszban: -2,0e-4 (csak
      Einstein-egyenletekkel -2,5e-4) N=38400-nál, a hibakorláton belül.
  (2) Ugyanaz a módus két módszerrel - rendben. Lövés (r_out=1e3/1e4 R) és ritka végeselem, közös Dirichlet-feltétel: sajátérték,
      profil (max. eltérés 3,4e-3), csomók, centrumbeli regularitás, külső perem egyezik. A korábbi nagy lövéses forrású
      kényszersértés (3,5e-2, 4,8e-2, 1,3e-2 N = 9600, 19200, 38400-nál; megfigyelt rendek p = log2(r_N/r_2N) = -0,45, 1,83, nem
      monoton) abból adódott, hogy a 20000 lépéses lövési profilt a 80000 lépéses gyöknél értékeltük ki (illesztési maradék 4,5e-8
      a 4e-12 helyett, fluxuseltérés r = R-nél): rögzített hiba, nem diszkretizációs hiba. Ugyanazon lövő gyökével és köbös spline
      forrással: 5,1e-4, 7,0e-5, 9,3e-6, p = 2,86, 2,91 (a véges differenciás operátor rendje 2), minden N-nél a végeselemes forrású
      kényszersértés alatt (1,4e-2, 1,2e-3, 9,6e-5, p = 3,59, 3,61). A lövési ODE saját deriváltjaival: 4,8e-6, 7,7e-7, 3,4e-7 (a
      legkisebb négyzetes regularizáció szabta alsó szint). Lineáris interpolációval nem konvergál (0,26, 0,20, 0,24). Táblázat és
      8. ábra a PDF-ekben.
  (3) Fizikai növekedés - csak rögzített metrikán rendben (energianorma-ráta = sqrt(-omega^2), pozitív definit kinetikus mátrix).
      NYITOTT a csatolt rendszerre: csatolt metrika-anyag időfejlesztést (SLy c1=1e-2, H4 c1=1e-3) megkíséreltünk
      (scripts/coupled_td.py, results/coupled_td.json), de stabil sémát nem értünk el. Kipróbálva: BDF2 minden operátoron a hat
      Einstein-egyenlet legkisebb négyzetes megoldásával; ugyanez a folyadék Euler-egyenleteivel; négyzetes rendszerek (folyadék-Euler
      + három Einstein-egyenlet, külső H2=H0=0, centrumbeli regularitás). Éterforrás nélkül, ahol semmi sem nőhet, a metrika +
      folyadék szektor mégis nő: legkisebb négyzetes séma H4 0,057/0,078/0,093 km^-1 N=1200/2400/4800-nál (rögzített folyadékkal
      lecseng); négyzetes sémák H4 (N=4800) 3,8e-3-tól 3,0e-2 km^-1-ig a sigma 1,2e-2 mellett, SLy (N=4800) 4,6e-2-tól 8,6e-2 km^-1-ig
      a sigma 8,9e-2 mellett. Csatolt éterrel (H4, N=2400) az illesztett ráták a Laplace-tartománybeli s_coupled = 9,42e-3 km^-1 (N=2400-as diszkrét érték; rácskonvergens 1,2049e-2)
      értéktől annak legfeljebb 195 %-ával térnek el. A hamis ráták N-től és dt-től függnek, és a fizikai rátával azonos nagyságúak,
      így mértékinvariáns növekedési ráta nem tulajdonítható az instabilitásnak; ehhez az l=1 Einstein-folyadék-éter rendszer jól
      felállított (hiperbolikus, kényszercsillapított) alakja kell (v3 állapot).
      v4, kényszeres felírás (scripts/coupled_mol.py): folyadék-Euler + E_H0, E_H1, E_h1 (l=1-nél nincs sugárzó metrikus
      szabadsági fok), a kényszer-ODE-k egyoldalú integrálása (a centrumtól / r_out-tól), centrumban W'=Vh'=0, BDF2; E_H2, E_K, E_h0
      monitorozva. A korábbi hamis növekedés okai: a Vh(r0)=W(r0) centrumfeltétel (egy valós hamis sajátérték, H4 2,4e-2 km^-1
      N=200-nál) és a kényszer-ODE-k centrált első deriváltjainak páros-páratlan nulltere (külső sakktábla H0,H1,H2-ben és az
      éterben; csatolt éterrel 12 x s_coupled). A 2. kísérlet eredménye (csak rögzítve, nem értelmezve: a lenti éter nélküli kontroll nincs rendben): ahol stabil, q rátája s_coupled-dal -1,3e-6 (H4 N=2400), -2,6e-5 (H4
      N=4800), +5,2e-4 (SLy N=4800) relatív eltéréssel egyezik, dt = 0,05/s és 0,025/s mellett egyformán; a diszkrét csatolt rendszer
      s_coupled melletti sajátértéke minden N-nél egyezik a Laplace-értékkel (5,2e-4-ig). Éter nélkül a kényszersértés konvergál
      (H4 2,5e-5, 5,1e-6, 1,8e-6, 2,5e-7 N=1200..9600-nál; SLy 3,1e-5, 7,0e-6, 1,8e-6, 3,9e-7).
      NINCS RENDBEN: N=9600-nál az éter-metrika hurok rácsléptékű külső módusa (végeselemes éter, véges differenciás metrika, nem
      adjungált diszkrét csatolás) gyorsabban nő (q rátája s_coupled 3,6-7,5-szerese H4-nél, 3,4-7,1-szerese SLy-nál); N=4800-nál
      dt=0,025/s mellett szennyezi az éternormát és H0(R)-t (kényszersértés 0,17, 0,16); éter nélkül legfeljebb 2,9e-3 (H4) és
      1,0e-3 km^-1 (SLy) valós sajátértékek maradnak (sima kezdőfeltételből a folyadéknorma késői rátája <= 8,4e-4 km^-1). A csatolt
      ráta időtartományban csak N <= 4800-ra mért, ahol maga a rögzített sigma nem konvergált. A 3. kapu nyitott.
      v5, 3. kísérlet: a folyadék SBP-párként felépített eltolt rácson (W a cellahatárokon, Vh és h = dp/(eps+p) a
      csomópontokban, divergenciaalak, szabad felszíni szellemérték; scripts/coupled_mol.py staggerize). Az energiasúlyokban a
      folyadékblokk aszimmetriája 4,4e-12 (kollokált séma: 1,8e-1), a szimmetrikus rész szemidefinit (sajátértékek -2,6e-18 ...
      1,3e-1): a páros-páratlan nulltér szerkezetéből adódóan eltűnt (results/gate3_attempts.json). 4. kísérlet: reguláris
      centrumú metrikus változók H0 = r H0^, H1 = r^2 H1^, H2 = r H2^ (szorzatszabály minden Einstein-sorban), H2^'(r0) = 0, az
      első csomópont háttérderiváltjai javítva. Sorrend (a szerző rögzítette): először az éter nélküli kontroll (sajátérték-
      sorozat N = 1200/2400/4800 és hosszú futások, results/noaether_control.json); éterrel számolt rátákat csak akkor
      értelmezünk, ha ez rendben van. Csak a 4. kísérlettel a kontroll nem volt rendben (legnagyobb valós sajátérték H4
      1,1e-2/7,1e-3/5,5e-3, SLy 3,3e-3/2,1e-3/9,1e-3 km^-1; H2 centrumkitevőjének mediánja -1,97, irreguláris ág). 5. kísérlet:
      az E_H0 helyi Frobenius-analízise (alpha r H2' + c0 H2 = S) a homogén ág indexkitevőjére -2,00 értéket ad (r^-2); a
      folyadék c_W (W - Vh) alakban lép be, így az l=1 regularitás (W - Vh = O(r^2)) egyes csomópontokbeli sérülése hajtotta az
      r^-2 farkat. Javítás: r < 1e-3 R-re a szögirányú Euler-sor helyett Vh = W (results/gate3_frobenius.json,
      results/noaether_control_attempt4.json). Kontroll: H4 c1=1e-3: legnagyobb valós sajátérték 6,9e-4/6,0e-4/1,2e-3 km^-1
      (N=1200/2400/4800), (a) nincs rendben; kényszersértés E_H2 1,3e-4/4,4e-5/2,4e-5, E_K 2,0e-5/4,7e-6/9,0e-7, E_h0
      2,4e-4/1,7e-4/1,3e-4, (b) rendben; H0/H1/W/Vh centrumkitevőinek legnagyobb eltérése 2,4e-3, (c) nincs rendben; SLy
      c1=1e-2: legnagyobb valós sajátérték 5,8e-4/1,4e-3/1,1e-3 km^-1 (N=1200/2400/4800), (a) nincs rendben; kényszersértés E_H2
      4,1e-5/6,4e-6/3,1e-6, E_K 1,2e-5/3,4e-6/6,9e-7, E_h0 8,2e-6/7,7e-6/4,8e-6, (b) rendben; H0/H1/W/Vh centrumkitevőinek
      legnagyobb eltérése 5,0e-3, (c) nincs rendben. H2 várt centrumkitevője ebben a mértékben (K = h0 = h1 = 0) 3 (H2^ ~ r^2):
      a Frobenius-féle kényszerített reguláris ág és az egzakt GR-eltolás (H2 = lam' R + 2 R', az O(r) tagok kiesnek) egyezően
      ezt adja; a korábbi +1 a Regge-Wheeler-típusú mértékek r^l szabálya, itt nem érvényes, visszavonjuk. Mért illesztett
      kitevők (N = 1200/2400/4800, a rögzített r0 melletti legbelső csomópontokon): H4 1,65/1,87/2,02 (Aitken 2,26); helyi
      meredekség r = 1e-2 R-nél -5,57e-1..2,56; SLy 1,66/1,88/2,03 (Aitken 2,27); helyi meredekség r = 1e-2 R-nél -4,10e1..1,32.
      Az extrapolált határérték 3 alatt marad, és a késői H2 helyi meredeksége r = 1e-2 R-nél szór; a rögzített r0 mellett a
      meredekség ~1 (H2^'(r0) = 0 belső peremsor): (c) = az irreguláris ág eltávolítva, a reguláris kitevő még nincs elérve. 6.
      kísérlet: a merev eltolás (mértékmetrikával) a kontinuumban egzakt s = 0 megoldás; a diszkretizáció s ~ +-sqrt(maradék)
      párrá hasítja. scripts/gate3_cm.py (results/gate3_cm.json): a diszkrét s = 0 operátor maradéka az eltoláson, a legnagyobb
      valós éter nélküli sajátérték (lmvs, km^-1) sajátvektorának tömeggel súlyozott átfedése az eltolással, és a legnagyobb
      sajátérték tömegközépponti (TKP) feltétellel: H4 N=1200: maradék 2,1e-3, lmvs 1,1e-2, átfedés 1,00, TKP-vel 6,9e-4; H4
      N=2400: maradék 2,8e-4, lmvs 1,3e-3, átfedés 3,85e-3, TKP-vel 6,0e-4; H4 N=4800: maradék 1,6e-4, lmvs 5,1e-3, átfedés
      1,00, TKP-vel 1,2e-3; SLy N=1200: maradék 9,0e-4, lmvs 5,0e-4, átfedés 5,39e-1, TKP-vel 5,8e-4; SLy N=2400: maradék
      4,4e-4, lmvs 2,1e-4, átfedés 5,82e-5, TKP-vel 1,4e-3; SLy N=4800: maradék 7,7e-5, lmvs 1,2e-3, átfedés 1,87e-4, TKP-vel
      1,0e-3. A TKP-feltétel (tömeggel súlyozott dipólus = 0, Lagrange-multiplikátor; az impulzusmegmaradás következménye, éter
      nélkül egzakt) csak az eltolás irányát veszi ki; az éterrel számolt pencil s_coupled melletti sajátértéke N >= 2400-nál
      legfeljebb 7,7e-5 relatív mértékben változik. Az egyes konfigurációk Laplace-tartománybeli s_coupled értéke (km^-1): H4
      N=1200: 1,7784e-3; H4 N=2400: 9,4176e-3; H4 N=4800: 1,1386e-2; SLy N=2400: 4,1936e-2; SLy N=4800: 7,7994e-2. A kontrollt
      ezzel futtattuk újra (results/noaether_control.json; 5. kísérlet: results/noaether_control_attempt5.json). Kontroll
      összesen: nincs rendben. Hitelességi ellenőrzés (scripts/gate3_topeigs.py, results/gate3_topeigs.json; reprodukálható
      kinyerés rögzített ARPACK-kezdővektorral), TAL_CORE = 0/5e-4/1e-3/2e-3, az éter nélküli sajátértékek legnagyobb valós
      része km^-1: H4 N=2400: 5,8e-3/2,7e-3/1,3e-3/4,6e-4 (magcsomópont 293/398/502); H4 N=4800: 5,4e-3/5,1e-3/5,1e-3/5,1e-3
      (magcsomópont 587/796/1005); SLy N=2400: 1,6e-3/6,1e-4/4,4e-4/9,5e-4 (magcsomópont 272/378/485); SLy N=4800:
      7,1e-3/2,0e-3/1,2e-3/1,4e-3 (magcsomópont 544/757/970). (1) Erősen függ a TAL_CORE értékétől (szórási tényező legfeljebb
      5,84; H4 N=2400: 5,8e-3/2,7e-3/1,3e-3/4,6e-4): a nagyobb mag elnyomja a hamis módusokat, tehát a magkezelés
      hangológombként hat rájuk. A 1e-3 érték marad; nem választunk magméretet azért, mert az tűnik a legjobbnak, és a
      csökkenést nem tekintjük bizonyítéknak; a kontroll nincs rendben. (2) A befagyasztott metrikájú sigma és az éterrel
      számolt pencil s_coupled melletti sajátértéke a javítás előtti értékhez képest legfeljebb 8,8e-5 relatív mértékben
      változik (tolerancia 1e-4: rendben). (3) A rács ln r-ben egyenletes, a mag N-nel arányos számú, minden esetben legalább
      272 csomópontot tartalmaz; a feltétel csomópontszámra is megfogalmazható. A pencil sajátértékének relatív eltérése a
      Laplace-féle s_coupled-tól: H4 N=2400 (s_coupled 9,4176e-3): -1,4e-5/-1,8e-5/-1,8e-5/-1,8e-5; H4 N=4800 (s_coupled
      1,1386e-2): -2,5e-5/-1,5e-5/-1,5e-5/-1,5e-5; SLy N=2400 (s_coupled 4,1936e-2): 2,2e-2/2,2e-2/2,2e-2/2,2e-2; SLy N=4800
      (s_coupled 7,7994e-2): 6,1e-4/5,2e-4/5,2e-4/5,2e-4. Nem függ a mag méretétől; SLy c1=1e-2, N=2400-nál +2,2 %, N=4800-nál
      +5,2e-4 (N-nel konvergáló diszkretizációs eltérés, SLy N=2400-nál hiányosságként rögzítve), H4-nél 1e-5 nagyságrendű.
      Konfigurációk: H4 s_coupled = 9,418e-3 km^-1 az N=2400-hoz, 1,1386e-2 km^-1 az N=4800-hoz, 1,778e-3 km^-1 az N=1200-hoz
      tartozik (diszkrét értékek). Rácskonvergencia (scripts/scoupled_convergence.py, results/scoupled_convergence.json): N
      minden szkriptben az éter végeselemeinek száma; s_coupled-ba a TAL_CORE és a TKP-feltétel nem lép be. H4 c1=1e-3,
      N=1200/2400/4800/9600/19200: s_coupled = 1,7784e-3/9,4176e-3/1,1386e-2/1,1882e-2/1,2006e-2 km^-1; omega^2 megfigyelt
      rendje 1,08/1,82/1,95; Richardson: s_coupled = 1,2049e-2 +- 4e-5 km^-1; független ODE-lövés: 1,2048e-2 km^-1; SLy c1=1e-2,
      N=2400/4800/9600/19200/38400: s_coupled = 4,1936e-2/7,7994e-2/8,6383e-2/8,8201e-2/8,8608e-2 km^-1; omega^2 megfigyelt
      rendje 1,59/1,87/1,97; Richardson: s_coupled = 8,8726e-2 +- 1e-4 km^-1; független ODE-lövés: 8,8731e-2 km^-1. A negatív
      módus és s_coupled rácskonvergens; az N<=4800-as értékek alulfelbontottak (H4: N=1200/2400/4800-nál 85 %/22 %/6 %-kal az
      extrapolált alatt), mert a módus közel van a küszöbhöz. A 3. kapu rátaösszevetései azonos N-nél készültek (a diszkrét
      rendszer konzisztenciája, nem a kontinuumráta). Korábbi verziók: v3 és v4 az s_coupled = 9,42e-3 km^-1 (H4, N=2400)
      értéket jelölés nélkül adja meg; ez az N=2400-as diszkrét érték, 22 %-kal a konvergens alatt. A v1-v4 1. és 2. kapura
      vonatkozó állításai nem érintettek. Besorolás (results/gate3_class.json): B osztály: éterrel látszik növekedés, de nem
      választható el az éter nélküli kontroll hamis módusaitól; rátáit nem értelmezzük, a csatolt rendszer időtartománybeli
      instabilitását nem állítjuk; a 3. kapu nyitott numerikus kapu marad. Állítás: a csatolt statikus/sajátérték-feladatban
      negatív módus van, de dinamikai értelmezése nem igazolt; ebből a stabilitás sem következik. Ez csak a stabilitási érvelést
      érinti: a külön számolt spinprecessziós feszültséget nem szünteti meg; annak modell- és megfigyelési feltételeit külön
      tárgyaljuk, és azok változatlanok.
  A tárolt futások ablakstabilitása (0,6%, 54 futás) nem helyettesíti a profil-összevetést és a fizikai módus ellenőrzését.
  Az egyszerű lövés r_out=1e5 R-nél túlcsordul.
- Az O(Omega^4) tag nincs kiszámítva; a korlát közeli ítéletek feltételesek maradnak.

Tartalom: lásd az EN részt (docs, docs_src, figures fig1-fig8, scripts, results, refs, SHA256SUMS).
Reprodukálás: Python 3 (numpy, scipy, sympy, matplotlib), pdflatex; a v3 neutroncsillag-csomag és az éter-scan csak olvasva a fenti
helyeken; cd scripts; python3 run_checks.py (újraszámolja a tárolt számokat, írja a results/checks.json-t); sha256sum -c SHA256SUMS.txt
