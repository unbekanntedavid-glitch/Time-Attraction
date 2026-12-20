# Candidate (a1): Conformal Linear Brans–Dicke + $c_{13}=0$ Einstein–Aether Audit

**Author:** David Szabolcsi (ORCID: `0009-0005-6300-074X`)  
**Date:** 2026-12-20  
**License:** CC BY-NC 4.0 International — Commercial use only with the author's permission.

## Scope & 4-Stage Proof Order

This standalone package audits **Candidate (a1)** — conformal linear Brans–Dicke (BD) gravity coupled to the $c_{13}=0$ Einstein–Aether (EA) sector — following a strict four-stage discipline:

1. **Stage 0 — Pure-BD ($c_i=0$) Control Gate:** SymPy Einstein $\leftrightarrow$ Jordan frame reconciliation (both DEF dimensionless $\varphi_{\rm DEF}$ and canonical-kinetic $\varphi_{\rm can} = \varphi_{\rm DEF}/\sqrt{4\pi G_*}$), exact PPN parameters, conformal null-cone tensor speed $c_T = 1$, quadratic kinetic positivity (6 healthy DOFs), exact Jacobson–Mattingly / Foster speed-to-coupling round-trip verification ($< 1.1\times 10^{-14}$ across all 16 Cherenkov-safe BVP grid points), real 4-EOS nuclear TOV BD sensitivities $s_{\rm NS}^{\rm BD}(M)$ (`SLy4`, `BSk24`, `DD2`, `APR`) cross-checked by two independent methods ($< 5.4\times 10^{-5}$), and Damour–Taylor timing dimensional & scaling unit tests.
2. **Stage 1 — Explicit 2D Slice $(\alpha_0^2, c_{14})$, Genuine Joint Likelihood, & First Decision Gate:** Joint likelihood combining Cassini, Solar System $\alpha_1$, Shao+2013 isolated MSPs, PSR J0337+1715 (Voisin+2020), and 4 binary pulsars (Ding+2020 J1012 fix, strictly separated `L-Fresh-Obs` vs `L-Ant13` J0348 branches) with exact 1D profile-likelihood & Bayesian posteriors on $\alpha_0^2 \ge 0$ (comparing flat-in-$\alpha_0^2$ and flat-in-$\alpha_0$ priors) and true 2D iso-$\Delta\chi^2_{\rm joint}$ contours. Benchmark point $P_{\rm bench}^{\rm a1}$ ($\alpha_0^2 = 1.20\times 10^{-6}$, $\omega_{\rm BD} = 416{,}665$, $1-\gamma_{\rm PPN} = 2.40\times 10^{-6}$, $c_{14} = 1.50\times 10^{-7}$) passes 90% CL across all 4 nuclear EOSs on both `L-Fresh-Obs` ($\Delta\chi^2_{\rm joint} = 3.783$ for SLy4) and `L-Ant13` ($1.558$).
3. **Stage 2 — Observation-Specific Forecasts & Orthogonal Discriminator:** Strictly separated from published bounds. At $P_{\rm bench}^{\rm a1}$, BepiColombo MORE reaches **$3.16\sigma$** formal ($\sigma_\gamma = 7.6\times 10^{-7}$) and **$1.20\sigma$** conservative ($2.0\times 10^{-6}$); SKA J0337+1715 reaches $1.90\sigma$ realistic / $4.75\sigma$ optimistic; SKA J1738+0333 is limited to $0.13\sigma$ by timing plus Shklovskii, Galactic, and WD optical mass floors. Candidate (a1) ($\alpha_{\rm BH}=0, \alpha_{\rm NS}\neq 0$) and Candidate (a4) sGB+EA ($d_{\rm BH}\neq 0, d_{\rm NS}=0$) form an orthogonal smoking-gun discriminator.
4. **Stage 3 — 12 Fail-Hard Negative Controls:** Including rejected-benchmark decision-gate counter-test and corrupted speed-to-coupling round-trip test.

## Reproducing from a Clean Extraction

```bash
sha256sum -c SHA256SUMS.txt
python3 code/bd_ea_audit.py
python3 code/make_figures.py
python3 code/verify_package.py
```
