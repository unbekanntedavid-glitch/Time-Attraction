# TAL Covariant Action 4-Gate Audit (2026-12-20)

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**License:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

## Scope

This standalone package audits 13 concrete covariant microscopic Time Attraction Law (TAL) action candidates across two structural families — **Family (a)** (non-EA coupling channels) and **Family (b)** (single-origin algebraic relations among $(c_{14}, c_1, c_2)$ on the luminal-tensor slice $c_{13} = 0$) — using a strict sequential **4-gate filter**:

1. **Gate 1 — Consistent dynamics:** physical propagating degrees of freedom, primary/secondary constraints, positive eigenvalues of the kinetic matrix (a single kinetic term sign alone is not sufficient for ghost-freedom), and squared sound speeds $> 0$.
2. **Gate 2 — Observational (matter-coupled Jordan metric $\tilde{g}_{\mu\nu}$) tensor-to-photon speed ratio $c_T / c_\gamma$:** evaluated against GW170817 ($|c_T/c_\gamma - 1| \lesssim 10^{-15}$; exact $c_T/c_\gamma = 1$ is a model choice consistent with that bound, not forced to vanish identically by GW170817 alone).
3. **Gate 3 — Genuine distinguishability from generic $c_{13} = 0$ Einstein-aether (EA) BEFORE heavy numerics:** algebraic parameter restrictions on $(c_{14}, c_1, c_2)$ are subsets of generic $c_{13} = 0$ EA (narrower falsifiability only, zero positive distinguishability) and stop cleanly at Gate 3.
4. **Gate 4 — Joint bounds and measurability at ONE concrete parameter point:** evaluated directly for each surviving candidate's own prediction (never carrying over prior pure-EA pulsar bounds when a new field/coupling is present), with corrected Ding et al. (2020) PSR J1012+5307 error decomposition ($\sigma_{\rm obs} = 4.0\,\mathrm{fs\,s^{-1}}$, $\sigma_{\rm astro} = 4.6054\,\mathrm{fs\,s^{-1}}$) and anti-circularity separated PSR J0348+0432 branches (`L-Ant13` and `L-Fresh-Obs`), explicitly separating **gate survival** from **measurability / SNR**.

## Key Outcome

- **11/11 SymPy symbolic proofs** and **8/8 fail-hard negative controls** PASS.
- **3 candidates pass Gates 1–4** (all require a new covariant coupling/field beyond old `S_micro` / `S_TAL-EA`):
  - **(a1) Conformal Linear Scalar-Tensor (Brans–Dicke) + $c_{13} = 0$ EA:** concrete joint point $\alpha_0^2 = 1.5\times 10^{-6}$ ($\omega_{\rm BD} = 333\,331.8$), $c_{14} = 0$ survives both `L-Ant13` ($\Delta\chi^2 = 1.58$) and `L-Fresh-Obs` ($\Delta\chi^2 = 3.32$), yielding $1 - \gamma_{\rm PPN} = 3.00\times 10^{-6}$ (3.95 sigma BepiColombo/MORE formal, 1.50 sigma conservative).
  - **(a4) Shift-Symmetric Linear Scalar-Gauss-Bonnet (sGB) + $c_{13} = 0$ EA:** concrete joint point $\sqrt{\alpha_{\rm GB}} = 1.0\,\mathrm{km}$, $c_{14} = 0$ gives exact GR in Solar System and NS-pulsar channels ($d_{\rm NS} = 0$), survives LVK O3 ($< 1.18\,\mathrm{km}$), and produces $d_{\rm BH}(5\,M_\odot) = 0.0367$ (0.85 sigma current LVK O3; ~3250 sigma ET/CE BH–NS; 38.9x GR dipole in a 1-day BH–pulsar binary).
  - **(a2-massive) Conformal Quadratic Massive DEF ($m_\varphi \neq 0, \alpha_0 = 0$) + $c_{13} = 0$ EA:** conditional pass at $\beta_0 = -6.0, m_\varphi = 10^{-13}\,\mathrm{eV}$ ($\lambda_\varphi = 1973\,\mathrm{km}$, binary pulsar Yukawa suppression $e^{-r_{\rm orb}/\lambda_\varphi} < 10^{-180}$, GW activation $f_{\rm act} = 48.4\,\mathrm{Hz}$); exact tidal/GW170817 SNR requires a dedicated nonlinear massive-DEF BVP.
- **All Family (b) candidates** drop at Gate 1 (b1, b4-Bumblebee) or Gate 3 (b2, b3, b4-GP, b5).

## Reproducibility (Clean-Room Run)

```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
```
