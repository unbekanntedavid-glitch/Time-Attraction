# TAL Stellar Response — Multi-Star SGR v3 (R1–R3) + SG01–SG06 Revision: $\Psi_2$ BVP, Single-Counted $C_{h2}$, FD4 Profile Residuals, and $(\beta_A, \kappa_A)$ / G03

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Date:** December 26, 2026  
**© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**

> **Scope and separation:** This separate revised multi-star copy (leaving the 2026-12-25 base and SG archives as well as the single-star SGR v1–v3 benchmarks untouched) ports the accepted **SGR v3** fixes (**R1–R3** + **SGR01–SGR04**) across every star in the **SG01–SG06** polytropic grid within the joint massless Brown/disformal TAL + $c_{13}=0$ Einstein–aether ($m_\phi=0$, $G_{\rm Cav}=1$) model. Every star reports signed, identically normalized values of $L_4^{\rm direct}$ (with internal sector breakdown), $\Delta L_4^{(\ell=0)}$, $\Delta L_4^{(\ell=2,\rm red)}$, the single-counted fluid-elimination contact term $C_{h2}\ge 0$, $\Delta L_4^{(\ell=2)}$, and $L_4^{\rm on\text{-}shell}$, together with separate algebraic constraint-variable and FD4 profile-differentiated $K$-profile residuals. Tabulated nuclear EOS grids (`match_v3.py`), C3 parameter searches, and GW likelihood evaluation remain separate later steps.

## 1. Exact Symbolic Foundations: SG01–SG03 and SGR R1–R3 (Gate 1)

Every symbolic proof uses pure exact rational arithmetic (`Rational`, `together`, `numer`, `expand`; zero `Float` atoms and no approximate zero-tests): **13/13** SGR R1–R3 checks plus SG01–SG03:

1. **SG01 / SG03 (odd sector):** Kaluza–Klein shift-eliminated curved-background action $L_2^{\rm red}[\widetilde w,b]$ matching the boost ODE operator with exact 0 residual; exact finite-coupling $R_w=R_b=0$ weak-field profiles on uniform and parabolic spheres.
2. **SG02 / SGR04 (Brown matter quartic):** Single-source canonical fixed-$J^\mu$ quartic coefficient $+\frac{1}{8}(1-c_s^2)(\rho+P)y^2$, verified against an independent 4th-order direct thermodynamic finite-difference check on every star.
3. **R1 ($\ell=0$ Hessian):** Exact $(E_2 - (\rho+P)/c_s^2)\,\delta h^2$ sign, exact $\delta h^2$ identity, on-shell pressure match, $\Gamma=2$ Brown/Routh witness, and $E_2$ cancellation.
4. **R2 ($\ell=2$ sourced 4-field system):** All 5 covariant metric sources ($H_0, H_2, K, G_{\rm an}, h_1$), sourced $S$, $U$, $K_{\rm sol}^{\rm sourced}$, sourced Bianchi/Noether identity, and GR Hinderer limit.
5. **R3 (single-counted $C_{h2}$ contact term):** Exact rational symbolic proof for $D>0$:

$$R = \tfrac{1}{2}\langle\Psi_{2,\rm red}, J_{2,\rm red}\rangle, \qquad C_{h2} = \int dr\,\frac{j^2}{2D} \ge 0, \qquad \Delta L_4^{(\ell=2)} = R + C_{h2},$$
$$\mathrm{Form\ 2} = Q_{\rm eff} + 2\Delta L_4^{(\ell=2)} - C_{h2} = Q_{\rm eff} + \langle J_{\rm eff}, q\rangle + C_{h2}.$$

## 2. Multi-Star SGR v3 Grid, G2\_hc0.25 Regression, and Sector Breakdown (Gate 2)

Benchmark couplings: $\alpha_Y = 4.699391e-05$, $c_1 = 5.0000e-06$, $c_2 = 4.001032e-06$, $c_{14} = 4.0000e-06$, $c_{13} = 0$. The reference **G2\_hc0.25** star matches the accepted single-star SGR v3 benchmark bit-for-bit (relative difference **0.0e+00** across all 5 main quantities): $L_4^{\rm on\text{-}shell} = +3.464690384128465\times 10^{-7}\,{\rm km}$, $\sigma_A^{(2),\rm on\text{-}shell} = -6.372269448623888\times 10^{-6}$, $C_{h2} = +2.6037331010392377\times 10^{-16}\,{\rm km}$.

| Star | $C$ | $L_4^{\rm direct}$ [km] | $\Delta L_4^{(\ell=0)}$ [km] | $\Delta L_4^{(\ell=2)}$ [km] | $C_{h2}$ [km] | $L_4^{\rm on\text{-}shell}$ [km] | $\sigma_A^{(2),\rm on\text{-}shell}$ | max FD4 res. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| G2\_hc0.05 | 0.04476 | +7.708e-08 | +4.109e-08 | +1.223e-14 | 2.64e-19 | +1.182e-07 | -3.5701e-06 | 4.89e-05 |
| G2\_hc0.15 | 0.11020 | +1.753e-07 | +1.340e-07 | +2.511e-13 | 3.99e-17 | +3.092e-07 | -5.7275e-06 | 5.18e-05 |
| G2\_hc0.25 | 0.15448 | +1.573e-07 | +1.891e-07 | +1.773e-12 | 2.60e-16 | +3.465e-07 | -6.3723e-06 | 3.11e-04 |
| G2\_hc0.35 | 0.18534 | +1.068e-07 | +2.240e-07 | +5.592e-12 | 7.42e-16 | +3.308e-07 | -6.6429e-06 | 1.63e-04 |
| G2\_hc0.45 | 0.20719 | +5.500e-08 | +2.478e-07 | +1.211e-11 | 1.46e-15 | +3.028e-07 | -6.7834e-06 | 2.38e-04 |
| G1p8\_hc0.20 | 0.11731 | +2.093e-07 | +1.838e-07 | +6.451e-13 | 1.03e-16 | +3.931e-07 | -5.9951e-06 | 5.25e-04 |
| G1p8\_hc0.35 | 0.16208 | +1.354e-07 | +2.332e-07 | +4.397e-12 | 6.14e-16 | +3.686e-07 | -6.5569e-06 | 8.70e-04 |
| PureEA\_same\_C\_control | 0.15448 | +3.989e-07 | +4.621e-12 | +4.639e-14 | 0.00e+00 | +3.989e-07 | -5.1003e-06 | 2.87e-05 |

### Separate Algebraic vs. FD4 Profile-Differentiated $K$-Residuals and Exterior Scalar Residual

Every star reports both the algebraic constraint-variable reconstruction residual and the 4th-order 5-point $\ln r$ finite-difference (FD4) profile-differentiated $K_{\rm src}$ residual (skipping 10 grid points at each segment end), plus the separate exterior scalar absolute residual ($\mathrm{EL}_{\delta\phi}^{\rm ext,abs}$). The $\sigma^{(2)}$ shift induced by $C_{h2}$ is not claimed to be physically resolved at the grid convergence scale, and no monotonic residual convergence across resolutions is claimed. On the pure-EA same-compactness control ($\alpha_Y=0$), $\Delta L_4^{(\ell=0,\rm scalar)}=0$ and $C_{h2}=0$, leaving $\Delta L_4^{(\ell=0)}=4.62\times 10^{-12}\,{{\rm km}}$ ($1.16\times 10^{-5}\,L_4^{\rm direct}$), where the moving-surface $|R_+-R_-|$ quadrature shell ($\sim 2\times 10^{-13}\,{{\rm km}}$) is $4.1\%$ of that tiny $\ell=0$ metric+fluid piece (only $5\times 10^{-7}$ of $L_4^{\rm direct}$).

| Star | Alg. $\mathrm{EL}_{H2}$ | Alg. $\mathrm{EL}_{K}$ | Alg. $\mathrm{EL}_{H0}$ | FD4 $\mathrm{EL}_{H0}$ | FD4 $\mathrm{EL}_{K}$ | FD4 $\mathrm{EL}_{H2}$ | FD4 F1/F2 | $\mathrm{EL}_{\delta\phi}^{\rm ext,abs}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| G2\_hc0.05 | 1.37e-15 | 4.01e-07 | 3.09e-06 | 4.89e-05 | 3.80e-05 | 1.51e-06 | 1.73e-04 | 1.25e-16 |
| G2\_hc0.15 | 1.24e-15 | 5.60e-07 | 4.12e-06 | 5.10e-05 | 5.18e-05 | 2.61e-06 | 1.24e-06 | 2.74e-15 |
| G2\_hc0.25 | 1.77e-15 | 1.71e-06 | 1.31e-05 | 1.00e-04 | 3.11e-04 | 7.09e-06 | 4.62e-07 | 1.11e-14 |
| G2\_hc0.35 | 1.32e-15 | 6.99e-07 | 8.38e-06 | 1.63e-04 | 9.47e-05 | 2.03e-06 | 7.94e-07 | 2.67e-14 |
| G2\_hc0.45 | 1.33e-15 | 3.55e-07 | 7.16e-06 | 2.38e-04 | 7.85e-05 | 1.39e-06 | 7.41e-07 | 4.89e-14 |
| G1p8\_hc0.20 | 1.33e-15 | 3.86e-06 | 2.47e-05 | 4.35e-04 | 5.25e-04 | 2.37e-05 | 1.61e-05 | 3.54e-15 |
| G1p8\_hc0.35 | 1.55e-15 | 6.18e-06 | 6.36e-05 | 8.70e-04 | 6.88e-04 | 1.39e-05 | 1.39e-06 | 1.40e-14 |
| PureEA\_same\_C\_control | 1.34e-15 | 1.40e-07 | 9.50e-07 | 2.87e-05 | 2.62e-05 | 6.38e-07 | 3.31e-05 | 0.00e+00 |

## 3. Convergence Sweeps, Coupling Scaling, and Fixed-$M_b$ $(\beta_A, \kappa_A)$ (Gates 3–4)

On the reference **G2\_hc0.25** star, all on-shell convergence sweeps remain below the SGR v3 limits: $\varepsilon_{\rm FD}\in\{2\times 10^{-4}, 10^{-4}, 5\times 10^{-5}\}$ ($\Delta L_4/L_4 = 1.28e-07$), $n_{\rm quad}\in\{800,1200\}$ ($\Delta L_4/L_4 = 2.51e-08$), $\mathrm{tol}\in\{10^{-10},10^{-11}\}$ ($\Delta L_4/L_4 = 1.67e-08$), $r_{\max}/R\in\{400,600,800\}$ ($\Delta L_4/L_4 = 2.86e-07$). Continuous small-coupling decoupling ($\lambda=1 \to 10^{-3}$) is strictly monotone $\mathcal{O}(\lambda)$, and pure-EA weak-field convergence reaches $\sigma/\sigma_{\rm WF}^{\rm fc}=0.99801$ and $\sigma^{(2)}/\sigma_{\rm WF}^{(2),\rm fc}=0.99375$ at $h_c=0.001$.

| EOS | $C$ | $\beta_A$ (Route 1) | R1 vs. R2 diff | $\kappa_A$ (Route 1) | R1 vs. R2 diff | First-law err | max $\Delta M_b/M_b$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Poly\_Gamma2\_K100 | 0.15448 | -1.7987e-06 | 1.90e-07 | +1.8882e-03 | 6.21e-10 | 6.08e-08 | 6.02e-13 |
| Poly\_Gamma1p8\_K30 | 0.11731 | -1.5504e-06 | 2.89e-07 | +2.0811e-03 | 3.42e-10 | 2.34e-08 | 4.19e-13 |

## 4. Gates, Strict Parser/Ledger, and Combined Mutation Suite (Gates 4–5)

- **Symbolic gates (Gate 1):** SG01–SG03 PASS + **13/13** exact rational SGR R1–R3 checks PASS.
- **Numerical gates (Gate 4):** **24/24** G03 acceptance checks PASS, **34/34** SGR v3 benchmark gates (G2\_hc0.25, unchanged thresholds) PASS, **32/32** multi-star SGR grid gates (8 stars) PASS.
- **Strict parser, ledger, and negative controls (Gate 5):** All 11 exported formulas (`formulas_exact`) and the strict `SR_01`–`SR_11` ledger schema match with exact 0 residual; **23/23** built-in negative controls PASS.
- **Combined external mutation suite:** **17/17** isolated scratch mutations (M1–M10 from SG01–SG06 + A1–A7 from SGR v3, including A6 which drops $C_{h2}$ only from the production sum while keeping the diagnostic $C_{h2}=+2.603733\times 10^{-16}\,{\rm km}$ intact and trips both the contact gate and both $\ell=2$ two-form gates) rejected cleanly (`exit 1`, empty `stderr`, fresh `all_passed=False` JSON written). Main solver runtime: 222.623 s. Separately measured combined mutation-suite wall time: 514.19 s (8 workers).

**© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**
