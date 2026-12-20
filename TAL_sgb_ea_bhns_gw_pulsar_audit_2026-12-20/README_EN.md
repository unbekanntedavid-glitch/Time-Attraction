# TAL Strong-Field BH-NS GW and BH-Pulsar Audit — Candidate (a4): Shift-Symmetric Linear sGB + c_13 = 0 EA

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
**Date:** 2026-12-20
**License:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

## Scope & Methodological Order
This standalone bilingual release audits Candidate **(a4)** — Shift-Symmetric Linear Scalar-Gauss-Bonnet (sGB) gravity combined with luminal-tensor ($c_{13}=0$) Einstein-Aether (EA) gravity — in strict methodological order:

1. **Stage 0 — Pure-sGB ($c_i=0$) Control Gate:** SymPy reconciliation of five literature action normalizations (S_a4, S_LYG, S_Sanger, S_Kanti, S_dim), exact Schwarzschild scalar-hair ODE verification, exact Kerr spin factor $s_{\rm BH}(\chi)$, Yagi+2016 NS no-hair ($d_{\rm NS}=0$), and exact published Bayesian 90% CL posterior bounds from GW200105, GW200115 (Lyu, Jiang & Yagi 2022, PRD 105, 064001), O1–O3 combined (Perkins et al. 2021, PRD 104, 024060; Lyu+2022), and GW230529_181500 (Abac et al. 2024; Sanger et al. 2024, arXiv:2406.03568; Gao et al. 2024, PRD 110, 044022).
2. **Stage 1 — Explicit 2D Slice, Perturbative Kerr Regime, Genuine Joint Likelihood, and First Decision Gate:** Evaluates the genuine joint log-likelihood $\chi^2_{\rm joint}(\sqrt{\alpha_{\rm GB}}, c_{14}; s_1^2, \alpha_2, \mathrm{EOS})$ across 4 nuclear EOSs (SLy4, BSk24, DD2, APR), both strictly separated J0348 branches (L-Ant13, L-Fresh-Obs), and the 16-point Cherenkov-safe BVP grid from data/step1_general_alpha2_bvp.json. Verifies the concrete jointly surviving benchmark point $P_{\rm bench} = (\sqrt{\alpha_{\rm GB}} = 0.15\,\mathrm{km}, c_{14} = 2.0\times 10^{-7})$ on the slice $(c_{13}=0, s_1^2=1, \alpha_2=0)$ (First Decision Gate: **YES**).
3. **Stage 2 — Observation-Specific Forecasts (Strictly Separated from Bayesian Posteriors):**
   - Local Gaussian 7-parameter TaylorF2 Fisher matrix parameterized strictly in linearly entering $\delta\hat{\varphi}_{-2}$ (avoiding the singular Jacobian at $\sqrt{\alpha_{\rm GB}}=0$) for aLIGO O5 (A+), ET-D, and CE2-40km at $d_L = 200$ and $500\,\mathrm{Mpc}$.
   - Hypothetical SKA BH-pulsar timing forecast including explicit observing baselines ($5, 10\,\mathrm{yr}$), TOA precision ($1\text{--}10\,\mu\mathrm{s}$), and realistic Shklovskii + Galactic acceleration astrophysical error floors.
4. **Stage 3 — 10 Fail-Hard Negative Controls:** Automated verification in code/sgb_ea_audit.py and code/verify_package.py.

## Clean-Room Reproduction
~~~bash
sha256sum -c SHA256SUMS.txt
python3 code/sgb_ea_audit.py
python3 code/verify_package.py
~~~
