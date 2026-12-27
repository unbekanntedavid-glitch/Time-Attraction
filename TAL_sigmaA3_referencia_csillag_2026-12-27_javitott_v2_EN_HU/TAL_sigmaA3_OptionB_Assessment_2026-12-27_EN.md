# S3-R01 Option B Assessment: Physical $\sigma_A^{(3)}$ Verification on SLy4 ($M = 1.40\,M_\odot$)

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X) · **Date:** 2026-12-27

> **© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**

## Purpose

This document provides a concrete technical assessment for **S3-R01 Option B** (verifying the physical $\sigma_A^{(3)}$ on the single calibrated SLy4 $1.40\,M_\odot$ star by computing or rigorously bounding every omitted backreaction). No Option B computation has been run yet; this assessment supports the execution decision.

## 1. Exact Inventory of Omitted Backreactions (Grounded in Code)

In `NonlinearBoostFEM.L_density_q` and `run_route1_perturbative`, the reduced functional extremises 6 fields $(W_1, B_1, W_3, B_3, \delta\phi_0, \delta\phi_2)$ on the frozen static diagonal metric and frozen Brown current $J^\mu=(J^0,0,0,0)$. Every omitted term on this star is classified below:

| # | Omitted sector / term | Order in $v$ & couplings | Enters $L_2, L_4, L_6$? | Method required |
|---|---|---|---|---|
| **B1a** | $O(v^2)$ even-parity metric relaxation $\delta\nu_0, \delta\lambda_0$ ($l=0$) and $\delta\nu_2, \delta\lambda_2, K_2$ ($l=2$) | $O(v^2 \epsilon_c)$ | Yes: $L_4$ at $O(\epsilon_c^2)$ and $L_6$ via $\delta g_2 \times T^{(4)}$ & $\delta g_2^2$ | **Computation** (coupled $l=0, 2$ linear BVP + variational integrals) |
| **B1b** | $O(v^2)$ Brown fluid enthalpy/density redistribution $\delta h_2^{(l=0,2)}$ at fixed $M_b$ (beyond frozen $J^\mu$) | $O(v^2 \epsilon_c)$ | Yes: coupled to B1a in $L_4$ and $L_6$ at $O(\epsilon_c^2)$ | **Computation** (coupled inside B1a $l=0,2$ perturbed equilibrium BVP) |
| **B2** | $O(v^3)$ odd-parity gravitomagnetic shift $g_{t\theta} \propto A_3(r) Q_3(\theta)$ ($l=3$); note $l=1$ shift $A_1$ is cyclic in $c_{13}=0$ linear sector (`shift_cyclic_through_v6`) | $O(v^3 c_1)$ | Yes: couples to $\Psi_3^{(l=3)}$ in $L_6$ at $O(c_1^2)$ | **Computation** (coupled $l=3$ 6-ODE BVP for $W_3, B_3, A_3$) |
| **B3a** | 3rd+ order Taylor terms in Brown density response $\epsilon(n_0(1+\delta n/n_0))$ (`L_density_q` truncates at $(\delta n)^2$) | $O(y^3) \sim O(v^6 \alpha_Y^3) \sim 10^{-14}$ | Yes: $L_6$ at $O(\alpha_Y^3)$ | **Analytical bound** + 1-line quadrature on existing background ($<10^{-8}$ rel. to $L_6$) |
| **B3b** | $O(v^4)$ even-parity metric $\delta g_4$, fluid $\delta h_4$, scalar $\delta\phi_4^{(l=0,2,4)}$ | $O(v^4 \epsilon_c)$ | **No** (analytically zero in $L_6$ by variational principle once $O(v^2)$ is on-shell; first enters $L_8$) | **Analytical proof** (variational theorem) |
| **B3c** | $O(v^5)$ odd-parity aether $l=5$ ($W_5, B_5$) | $O(v^5 \epsilon_c)$ | **No** in $L_6$ (first enters $L_{10}$); tiny finite-$h_x$ contamination $O(v^{10})$ | **Analytical bound** ($O(v_{\max}^{10}) \sim 10^{-11}$ at $h_x^*=0.008$) |

## 2. Propagation into $\sigma_A^{(3)}$ via the Third-Order Chain Rule & Cancellations

From $\sigma_A^{(3)} = 48 L_6/m_0 - \sigma_1^3 - 6\sigma_1^2 - 3\sigma_1\sigma_2 - 8\sigma_1 - 6\sigma_2$ (with $\sigma_1 = 2L_2/m_0$, $\sigma_2 = -8L_4/m_0 - \sigma_1^2 - 2\sigma_1$), the exact sensitivity coefficients evaluated at the calibrated SLy4 state ($m_0 = 2.06727505$ km, $\sigma_1 = 2.182997e-06$, $\sigma_2 = -5.513045e-06$, $\sigma_3 = 1.054854e-05$) are:

- $\partial\sigma_3/\partial L_6 = +48/m_0 = +23.218971\;\mathrm{km}^{-1}$
- $\partial\sigma_3/\partial L_4$ (via $\sigma_2$) $= (-6 - 3\sigma_1)(-8/m_0) = +23.218997\;\mathrm{km}^{-1}$ — **virtually identical weight $+48/m_0$ as $L_6$!**
- $\partial\sigma_3/\partial L_2$ (via $\sigma_1, \sigma_2$) $= +3.869857\;\mathrm{km}^{-1}$ (partial cancellation $-8\delta\sigma_1 + 12\delta\sigma_1 = +4\delta\sigma_1 \Rightarrow +8/m_0$)
- Partial derivatives: $\partial\sigma_3/\partial\sigma_1|_{\sigma_2} = -8.000010$, $\partial\sigma_3/\partial\sigma_2|_{\sigma_1} = -6.000007$.

**Critical cancellation warning:**
1. Inside $L_6$: $L_{6,\mathrm{direct}} = -9.1522e-07$ km cancels **4.19x** against $\Delta L_6[\Psi_3^{(l=1)}] = +6.8993e-07$ km to leave $L_{6,\mathrm{tot}} = -2.1823e-07$ km.
2. Inside the chain rule: $-6\sigma_2 = +3.3078e-05$ cancels **3.14x** against $-8\sigma_1 + 48L_6/m_0 = -2.2531e-05$ to leave $\sigma_3 = +1.0549e-05$.
Because $\delta L_4$ enters $\sigma_3$ with the same $+48/m_0$ prefactor as $\delta L_6$ and both cancellations amplify relative shifts by $3\text{--}4\times$, the unverified $10^{-4}$ assumption must NOT be presumed; if Option B yields a controlled physical error larger than $10^{-4}$ relative, that honest value will be reported.

## 3. Required Convergence Tests, Realistic Runtime Estimates, and Feasibility

Based on measured timings on this box (`Route 1 solve_bvp`: `5.36 s` for $l=0,1,2,3$; `Route 2 P2-FEM`: `~3.4 s/solve`, `~372 s` for 110 solves):

| Work item | Required convergence tests | Realistic runtime | Feasibility |
|---|---|---|---|
| **B1** ($l=0,2$ metric+fluid+scalar BVP for $\delta L_4^{{(mf)}}, \delta L_6^{{(mf)}}$) | Radial quadrature ($n=800, 1600$), outer boundary ($r_{\max}/R = 600, 1200, 2400$), $M_b$-conservation residual, Form 1 vs Form 2 variational identity | **~60–120 s** | High (perturbative ODE BVP, directly extends Route 1) |
| **B2** ($l=3$ gravitomagnetic shift $A_3$ coupled to $W_3, B_3$) | Radial mesh + $r_{\max}/R = 600, 2400$, Form 1 vs Form 2 variational check | **~15–30 s** | High (6-ODE linear BVP) |
| **B3** (exact Brown EOS $\epsilon(n)$ + $l=5$ bound) | Direct quadrature + single-$h_x^*$ FEM check | **~10–20 s** | Trivial |
| **B4** (optional FEM cross-check adding $l=0,2$ metric/fluid DOFs at $h_x^*=0.008$) | Mesh (`200/240` vs `400/480`), `h_x = 0.004, 0.008, 0.016` | **~12–15 min** | Moderate (single-$h_x^*$ cross-check, no 11-step scan needed) |

**Overall feasibility:** High. Perturbative B1+B2+B3 requires ~2–3 min of compute on this single star (and ~15–18 min if B4 FEM cross-check is included), with zero need for a 24-star grid.

---
**© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**
