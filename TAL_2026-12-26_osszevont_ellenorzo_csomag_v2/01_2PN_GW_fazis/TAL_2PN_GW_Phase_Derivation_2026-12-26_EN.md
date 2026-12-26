# 2PN Gravitational-Wave Inspiral Phase in the Joint Massless TAL + $c_{13}=0$ Einstein--Aether Model

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Date:** December 26, 2026  
**© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**

## 1. Scientific Scope and Methodological Distinction

This derivation evaluates the circular-orbit two-body inspiral dynamics and Stationary-Phase Approximation (SPA) Fourier gravitational-wave phase $\Psi(f)$ up to 2PN order in the joint massless Brown/disformal Time Attraction Law (TAL) + $c_{13}=0$ Einstein--aether ($m_\phi = 0$, $G_{\rm Cav} = 1$) model. Four exact rational SymPy modules (zero floating-point atoms in all symbolic expressions) establish the conservative binding energy ($e_2^{\rm TAL}$, $e_4^{\rm TAL}$), the 0PN--1PN non-dipole radiative flux ($f_0^{\rm TAL}$, $\hat{f}_2^{\rm TAL}$, $\Delta\hat{f}_{4,\rm orb}^{\rm TAL}$), the 0PN--2PN dipole radiative sector ($d_2^{\rm TAL}$, $d_{4,\rm tot}^{\rm TAL}$, $d_5^{\rm TAL}$, $d_6^{\rm TAL}$), and the unified SPA phase assembly ($\phi_{-2}^{\rm TAL}, \phi_0^{\rm TAL}, \phi_1^{\rm TAL}, \phi_2^{\rm TAL}, \phi_3^{\rm TAL}, \phi_4^{\rm TAL}$) together with its $(M_c, \nu)$ parameter-absorption audit.

**Methodological distinction.** Across all four modules, two-route symbolic agreement is verified to exact rational zero: (i) Euler--Lagrange Ostrogradsky reduction versus contact-transformed canonical Hamiltonian plus the First Law of Binary Mechanics ($dE/d\Omega = \Omega\,dJ/d\Omega$) in the 2PN conservative sector; (ii) 3D radiative multipole summation versus explicit circular-orbit Fourier harmonic expansion in both non-dipole and dipole radiation; and (iii) Route A (direct $x$-integration of $dt/dx$, $d\phi/dx$) versus Route B (direct $d^2\Psi/df^2$ integration) in the SPA phase assembly. This two-route agreement is a strong internal dynamical and algebraic consistency check, **not** an independent 4D nonlinear field-elimination proof. Every uncomputed 4D nonlinear aether bulk Fokker integral, third-order stellar sensitivity, and wave-zone disformal/aether multipole block is kept as an explicit symbolic parameter with proven exact partial derivatives.

## 2. Conservative 2PN Energy, Non-Dipole Flux, and Dipole Radiation (Zero Double Counting)

The circular-orbit binding energy $E(x) = -\frac{1}{2}\mu x\,[1 + e_2^{\rm TAL} x + e_4^{\rm TAL} x^2]$ and total radiative flux $F_{\rm tot}(x) = F_{\rm nd}(x) + F_{\rm dip}(x)$ use the exact gauge-invariant frequency variable $x = (G_{\rm eff} M \Omega)^{2/3}$. To guarantee zero double counting between the non-dipole quadrupole channel and the 1PN-relative dipole channel, the 0PN non-dipole normalization $f_0^{\rm TAL}(\bar{q})$ is paired with the quadrupole--dipole bridge

$$d_{4,\rm tot}^{\rm TAL} = d_{4,\rm pure}^{\rm TAL} + \Delta d_{4,\rm qd}, \qquad \Delta d_{4,\rm qd} = \frac{1}{6}\frac{G}{G_{\rm eff}}\left(q_+^2 - \bar{q}^2\right),$$

while the 2PN-relative dipole coefficient $d_6^{\rm TAL}$ is regularized by subtracting the non-dipole 1PN GR-order piece. All pure-GR ($\alpha_A = \sigma_A = c_i = 0$), pure massless scalar--tensor (Mirshekari--Will 2013, Julié--Deruelle 2017, Sennett--Marsat--Buonanno 2016), pure $c_{13}=0$ Einstein--aether (Yagi--Blas--Barausse--Yunes 2014), test-mass BH--NS, and symmetric-binary ($d_2 = d_4 = d_5 = d_6 = 0$) limits are verified to exact rational zero.

### Closed-Sector Benchmark Inputs (Upstream SGR v3 v2 Stars)

Numerical evaluations use the accepted multi-star SGR v3 v2 polytropic neutron-star solutions (`G2_hc0.25`, $m_0 = 0.981216\,M_\odot$, $C = 0.15448$; `G1p8_hc0.20`, $m_0 = 1.021994\,M_\odot$, $C = 0.11731$) from the published Zenodo archive (<https://doi.org/10.5281/zenodo.25645001>, Concept DOI <https://doi.org/10.5281/zenodo.22983681>), stored read-only in `inputs/tal_sigma2_bvp_g03_sgr_results.json`. All numerical values below are **strictly conditional on the closed sector** (setting open blocks `T07`--`T08`, `R08`--`R10`, `D09`--`D10` to zero).

| Binary | $\nu$ | $\Delta e_2^{\rm TAL}$ | $\Delta e_4^{\rm closed}$ | $\Delta f_0^{\rm TAL}$ | $\Delta\hat{f}_2^{\rm closed}$ | $\Delta\hat{f}_{4,\rm orb}^{\rm closed}$ | $d_2^{\rm TAL}$ | $d_{4,\rm tot}^{\rm closed}$ | $d_5^{\rm closed}$ | $d_6^{\rm closed}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| G2+G2 | 0.25000 | +1.332e-06 | +3.058e-05 | +5.870e-07 | -1.275e-06 | -1.488e-05 | 0 | 0 | 0 | 0 |
| G2+G1p8 | 0.24990 | +1.605e-06 | +3.069e-05 | +1.737e-07 | -5.137e-07 | -1.751e-05 | +4.996e-09 | -9.092e-09 | +1.556e-09 | +1.502e-08 |
| G1p8+G1p8 | 0.25000 | +1.890e-06 | +3.081e-05 | -2.391e-07 | +2.851e-07 | -2.027e-05 | 0 | 0 | 0 | 0 |

## 3. Unified 2PN SPA Phase Assembly and $(M_c, \nu)$ Parameter-Absorption Audit

In the quadrupole-driven (QD) regime ($B_{\rm eff} = d_2^{\rm TAL}/f_0^{\rm TAL} \ll x$), expanding $\Psi(f) = 2\pi f t_c - \phi_c - \frac{\pi}{4} + \frac{3}{128\nu\gamma_G^{5/3} f_0^{\rm TAL}} x^{-5/2} \sum_k \phi_k^{\rm TAL} x^{k/2}$ (with $\gamma_G = G_{\rm eff}/G$) and absorbing the 0PN and 1PN shifts into an effective chirp mass $M_c^{\rm obs} = \kappa_{M_c} M_c$ and effective symmetric mass ratio $\nu^{\rm obs} = \nu + \delta\nu$ leaves an observable 2PN residual

$$\mathcal{R}_4^{(x)} = \Delta\phi_4 - J_{4/2}(\nu)\,\Delta\phi_2, \qquad J_{4/2}(\nu) = \frac{\partial\phi_4^{\rm GR}/\partial\nu}{\partial\phi_2^{\rm GR}/\partial\nu} = \frac{16287 + 25914\,\nu}{1848},$$

alongside the induced 1.5PN shift $\mathcal{R}_3^{(x)} = -J_{3/2}(\nu)\,\Delta\phi_2$ and the unabsorbed $-1$PN ($\phi_{-2}^{\rm TAL}$) and $+0.5$PN ($\phi_1^{\rm TAL}$) dipole terms on asymmetric binaries. The exact rational partial derivatives of $\mathcal{R}_4^{(x)}$ with respect to the open blocks are proven symbolically:

- Conservative 2PN open aether bulk Fokker terms (`T08`): $\partial \mathcal{R}_4^{(x)} / \partial \Delta c_{2,\rm ae}^{\rm bulk} = -60$ (exact rational integer).
- Non-dipole 2PN open radiative multipoles (`R10`): $\partial \mathcal{R}_4^{(x)} / \partial \Delta f_{4,\rm rad}^{\rm open} = -10$ (exact rational integer).
- Non-dipole 1PN open aether bulk stress-energy (`R08`): $\partial \mathcal{R}_4^{(x)} / \partial \Delta f_{2,T,\rm ae}^{\rm bulk} \approx -34.89$ on the benchmark binaries.
- Third-order stellar sensitivities (`T07`): $\partial \mathcal{R}_4^{(x)} / \partial \sigma_1^{(3)} \approx -0.0432$ on `G1p8+G1p8`.

| Binary | $M_{\rm tot}$ [$M_\odot$] | $f_{\rm ISCO}$ [Hz] | $\Delta\phi_{-2}$ | $\Delta\phi_2$ | $\Delta\phi_4$ | $\mathcal{R}_4^{(x),\rm nl}$ | $\Delta\Psi_{\rm raw}$ [rad] | $\Delta\Psi_{2\rm PN,\mathcal{R}_4}$ [rad] | $\Delta\Psi_{\rm post,w/1.5PN}$ [rad] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| G2+G2 | 1.9624 | 2240.7 | 0 | +8.754e-06 | +1.278e-03 | +1.1310e-03 | +0.01804 | -0.00099 | -0.00382 |
| G2+G1p8 | 2.0032 | 2195.1 | -2.855e-09 | +7.974e-06 | +1.246e-03 | +1.1073e-03 | +0.03078 | -0.00096 | +0.00407 |
| G1p8+G1p8 | 2.0440 | 2151.3 | 0 | +7.766e-06 | +1.274e-03 | +1.1376e-03 | +0.02639 | -0.00098 | -0.00382 |

**Honest conditional conclusion.** Because an uncomputed $\mathcal{O}(c_i) \sim 5\times 10^{-6}$ contribution in `T08` ($\partial\mathcal{R}_4^{(x)}/\partial\Delta c_2 = -60$) or `R08` ($\partial\mathcal{R}_4^{(x)}/\partial\Delta f_2 \approx -34.9$) induces a shift of $\sim 2\text{--}3\times 10^{-4}$---roughly $30\%$ of the closed-sector residual $\mathcal{R}_4^{(x)} \approx 1.1\times 10^{-3}$---a single frequency-independent physical parameter correspondence is **not** determined from the currently derived PN coefficients. All LVK-band ($20\,\mathrm{Hz} \to f_{\rm ISCO}$) phase shifts above are strictly conditional on the closed sector until the 4D open blocks (`T07`--`T08`, `R08`--`R10`, `D09`--`D10`) are closed.

## 4. Concise Provenance Ledger (`T01`--`T08`, `R01`--`R10`, `D01`--`D10`, `P01`--`P10`)

| Module | Derived in Script | Matched Published Baseline | Open / Unclosed Symbolic Blocks | Exact Symbolic Gates | Isolated Mutations |
|---|---|---|---|---:|---:|
| 2PN EIH Conservative (`T01`--`T08`) | `T01`--`T04`: $L_0+L_1^{\rm TAL}$, $L_{1\times 1}$ + CM shift, $\mathcal{O}(\epsilon^6)$ worldline $\Delta L_{2\rm PN}$, Ostrogradsky contact transform | `T05`--`T06`: 2PN GR (DD81/BFP98) & 2PN ST harmonic (MW13/JD17) | `T07`: $\beta'_A, \sigma_A^{(3)}, \kappa_A^{(\phi\phi\gamma)}, \kappa_A^{(\phi\gamma\gamma)}$; `T08`: $\Delta c_{2,\rm ae}^{\rm bulk}$ ($\partial e_4/\partial \Delta c_2 = -2$) | 47 / 47 (0 Float) | 8 / 8 |
| 0PN--1PN Non-Dipole Flux (`R01`--`R10`) | `R02`, `R03`, `R06`, `R07`: $\bar{q}^2/6$, $4\rho_1^{\rm TAL}$, $\Delta K_A(\sigma_A^{(2)})$, $\Delta\hat{f}_{4,\rm orb}^{\rm TAL}$ | `R01`, `R04`, `R05`: EA $c_{13}=0$ 0PN quad, 1PN GR $f_2^{\rm GR}$, 1PN ST non-dipole | `R08`: $\Delta f_{2,T,\rm ae}^{\rm bulk}$; `R09`: $\Delta f_{2,S,\rm disf}^{\rm ae}$; `R10`: $\Delta f_{2,\rm EA}^{S0,S1}$, $\Delta f_{4,\rm rad}^{\rm open}$ | 57 / 57 (0 Float) | 10 / 10 |
| 2PN Dipole Sector (`D01`--`D10`) | `D01`--`D05`: $d_{2,S}$, $2\rho_1$, 1PN $\beta_A$ source, octupole--dipole $-1/5$ & $\Delta d_{4,\rm qd}$, $2\rho_2+\rho_1^2$ | `D06`--`D08`: EA $d_{2,\rm EA}$, ST $d_4, d_5$ (SMB16/Lang15), regularized $d_{6,\rm ST}$ | `D09`: 1PN disformal/EA dipole sources & tail; `D10`: 2PN near-zone nonlinear dipole & cross terms | 71 / 71 (0 Float) | 9 / 9 |
| 2PN SPA Phase Assembly (`P01`--`P10`) | `P08`--`P09`: Route A vs Route B SPA (QD & DD), $(M_c,\nu)$ absorption, $J_{4/2}(\nu)$, open sensitivities | `P01`, `P03`, `P05`, `P07`, `P10`: verified upstream JSONs, GR $\hat{f}_3,\hat{f}_4$, SGR v3 v2 stars | `P02`, `P04`, `P06`: propagated open blocks (`T07`--`T08`, `R08`--`R10`, `D09`--`D10`) with exact derivatives | 43 / 43 (0 Float) | 10 / 10 |
| **Suite Sum** | **Exact rational SymPy derivations (zero Float atoms)** | **All GR / ST / EA / test-mass / symmetric limits exact** | **All open 4D blocks explicitly parameterized** | **218 / 218** | **37 / 37** |

## 5. Reproducibility and Clean-Extraction Verification

Running `python3 run_all_2pn_verifications.py --with-mutations` from any clean extraction executes all four exact rational symbolic solvers in dependency order (`EIH -> nondipole -> dipole -> SPA`) inside an isolated temporary directory without modifying archive files, confirms `218/218` exact rational gates (`0` Float atoms, `all_passed == True`, exit 0, empty stderr), and runs all four isolated scratch-mutation suites (`37/37` mutations rejected cleanly with exit 1, empty stderr, and fresh `all_passed == False` JSON).

**© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**
