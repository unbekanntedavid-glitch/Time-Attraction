> **© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**

# TAL R02a, DE7: Surface Variation and Junction Conditions to the Retained Order $O(v^6, s^2, \varepsilon_2^2)$ (v1.0, 2027-01-01)

- **Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
- **License:** CC BY-NC 4.0 International (contained inside the ZIP in LICENSE_CC_BY_NC_4_0.txt, both PDFs, and both READMEs; only the standalone Zenodo/Academia metadata text file stays outside the ZIP)
- **Scope:** Analytical and symbolic CAS derivation only (through $O(v^6, s^2, \varepsilon_2^2)$). **No** stellar computation, no EOS grid, no GW fit, and no physical branch selection.
- **Author work order (recorded 2027-01-01 15:45 CET):** (1) surface variation and three-category decision inventory (this package, no stellar solution); (2) G03 resolved separately in parallel (currently FAIL); (3) calibrated reference star and $\sigma_A^{(3)}$ only after both.
- **Untouched fixed references:** Israel v1.2 (95348ac9…) and DE7 s²ε₂² v1.0.1 (bae144a6…) remain unmodified.

---

## 1. Decision Inventory — Mandatory Three-Way Classification

Every item is placed in exactly one category: **(a) follows from the action**, **(b) requires an author choice** (using existing IDs without inventing any D-number), **(c) still unclarified**.

| ID | Question / Item | Status | (a) Follows from the action | (b) Requires an author choice | (c) Still unclarified | Source (SHA-256) |
|---|---|---|---|---|---|---|
| ACT-01 | 4D/3D Gauss–Codazzi decomposition and GHY normal-derivative cancellation | FIXED | **Yes** (M1 v2 §3.1; covariant_variation.py) | — | — | M1_v2 (798d9a8c…) |
| ACT-02 | Einstein–aether normal flux $J^n_\mu$ and Christoffel-variation metric boundary tensor $\mathcal{B}_{\mathrm{ae}}^{n\,\rho\sigma}$ | FIXED | **Yes** (4D_FG_v2 §1.1; covariant_variation.py) | — | — | 4D_FG_v2 (d4c1fad6…) |
| ACT-03 | Unit-norm constraint projection ($P_\perp^\nu{}_\mu J^n_\nu$, $\mathcal{B}_{\mathrm{ae,eff}}^{n\,\rho\sigma}$) | FIXED | **Yes** (4D_FG_v2 §1.1; covariant_variation.py) | — | — | 4D_FG_v2 (d4c1fad6…) |
| ACT-04 | Scalar boundary flux ($\frac{1}{4\pi G_s}[\partial_n\phi]$) and zero IBP term from algebraic disformal Brown fluid | FIXED | **Yes** (4D_FG_v2 §1.1; M3 v2 §3.2) | — | — | 4D_FG_v2 (d4c1fad6…) |
| ACT-05 | Bare GHY density identities ($\frac{1}{L}\partial_r\sqrt{|\gamma|}$ and $\|\nabla F\|\partial_\mu(\sqrt{-g}n^\mu)$) | FIXED | **Yes** (M3 v2 R02a-M3-01; ERRATUM_S22-01) | — | — | ERRATUM_S22-01 (edad0978…) |
| ACT-06 | TAL $c_3 = -c_1$ vorticity slice ($d = 2c_1-1\neq 0$) | FIXED | **Yes** (locked 4D TAL action) | — | — | M3_v2 (57fd9fb8…) |
| D1 | Exterior $(w_3, b_3)$ variational class (W1 vs W2) | OPEN | — | **Yes** (D1) | — | DE_v2_1 (b0407004…) |
| D2 | Exterior $A_3$ variational class (2A/2B/2C; M4 audit: minimal boundary choice for 2A is sufficient, not proven necessary) | OPEN | — | **Yes** (D2) | — | DE_v2_1 (b0407004…), M4_v2 (68b748c1…) |
| D3 | Minimal vs non-minimal 4D aether boundary functional (M1-min vs M1-ct) | OPEN | — | **Yes** (D3) | — | DE_v2_1 (b0407004…) |
| D4 | $K_0$ reference prescription (Ref-kov vs Ref-Mink) | OPEN | — | **Yes** (D4) | — | DE_v2_1 (b0407004…) |
| D5 | Physical thin-shell / surface action on interior interfaces (S1 shell-free vs S2 thin shell) | OPEN | — | **Yes** (D5) | — | DE_v2_1 (b0407004…) |
| D6 | EOS class and interior interface/node treatment (E-I vs E-II) | OPEN | — | **Yes** (D6) | — | DE_v2_1 (b0407004…) |
| D7 | Finite outer radius $r_m$ $l=3$ BVP boundary condition (7A/7B/7C) | OPEN | — | **Yes** (D7) | — | DE_v2_1 (b0407004…) |
| D8 | Curved reference-star $\det\mathcal{W}_{l=3}\neq 0$ proof strategy (8A/8B/8C) | OPEN | — | **Yes** (D8) | — | DE_v2_1 (b0407004…) |
| KA-1 | $A_3(0)=0$ vs $A_{3,\infty}$ calibration and status (unnumbered, no D9) | OPEN | — | **Yes** (KA-1) | — | KA_v2 (1eebf06b…) |
| KA-2 | Retaining $g_{tr}=0$ ansatz (Level 1) vs extending (Level 2) | PARTIAL (parallel work permitted; branch choice OPEN) | — | **Yes** (KA-2) | — | KA_v2 (1eebf06b…), 2026-12-31 |
| P15 | Admissibility of exterior $g_{t\theta}^{(3)} = O(1)$ or $O(\log r)$ | OPEN | — | **Yes** (P15) | — | KA_v2 (1eebf06b…) |
| SI-conv | SI time normalisation (Convention I vs II) and $x^0$ vs $t_{\mathrm{SI}}$ shift coordinate | OPEN | — | **Yes** (unnumbered SI choice) | — | SI_v4 (3d6e5174…) |
| K1–K12 | 12 open author discussion questions on KA-2 | OPEN | — | **Yes** (K1–K12) | — | KA2_megb (88e1f341…) |
| SURF-DATA | Fixed vs freely varied surface data on $\Sigma$ ($\delta\gamma_{ab}, \delta g_{na}, \delta g_{nn}, \delta u_\perp^\mu, \delta\phi, \delta\ell$) | OPEN | — | **Yes** (unnumbered, no new D-number) | — | 2027-01-01 15:44 |
| SURF-SRC | Surface stress $S_{ab}$, aether surface source $j_{\perp\mu}^{\mathrm{surf}}$, scalar surface charge $\sigma_\phi$ | OPEN | — | **Yes** (coupled to D5, unnumbered) | — | Israel_v1_2 (95348ac9…) |
| SURF-XI2 | Surface deformation $\xi_2$ in $\Sigma: r = R + \varepsilon_2\xi_2 P_2(\cos\theta)$ (carried in parallel for $0$ and $1/4$) | OPEN | — | **Yes** (unnumbered) | — | DE7_s2e22_v1_0_1 (bae144a6…) |
| G03 | Reference-star shooting ODE pointwise defect (0.0006336400706937403 > 1e-8) | OPEN / FAIL | — | — | **Yes** (separate parallel numerical gate) | M5d_ref (25cfb5c2…) |
| UNC-REF-K0 | Concrete covariant $K_0[\gamma]$ construction if D4/Ref-kov is chosen | OPEN | — | — | **Yes** (theoretical construction missing) | M4_v2 (68b748c1…) |
| UNC-C1-NEQ-0 | General $C_1^{(2)}\neq 0$ ($l=1$ charged) source branch (A10 valid only on $C_1^{(2)}=0$) | OPEN | — | — | **Yes** (M3 v2 R02a-M3-02) | M3_v2 (57fd9fb8…) |
| UNC-AE-GNA | Nonzero $\mathcal{B}_{\mathrm{ae,eff}}^{n\,na}, \mathcal{B}_{\mathrm{ae,eff}}^{n\,nn}$ when $n\cdot u\neq 0$ ($O(v^1), O(v^3)$) | OPEN | — | — | **Yes** (identified by this derivation) | covariant_variation.py |
| UNC-L2-BREM | Level-2 boundary remainder $\delta_q B_{\mathrm{rem}}$ outside $g_{tr}=0$ | OPEN | — | — | **Yes** (M4 v2 §5) | M4_v2 (68b748c1…) |
| UNC-M5D-A | Stellar $a$-parameter (exterior logarithmic branch) | OPEN | — | — | **Yes** (M5-d not started) | KA2_megb (88e1f341…) |

---

## 2. Derived Surface Terms and Junction Conditions (Three-Way Tagged per Ingredient)

From the locked 4D TAL common action (4D_FG_v2 §1.1, M1 v2 §3.1):
- **Gauss–Codazzi & GHY:** $R^{(4)} = R^{(3)} + K^2 - K_{ab}K^{ab} - 2\nabla_\mu(n^\mu K - a_n^\mu)$; all $\partial_r(\delta\gamma_{ab}), \partial_r(\delta N_r), \partial_r(\delta\beta^a)$ cancel identically, leaving $+\frac{1}{16\pi G_s}\int_\Sigma \sqrt{|\gamma|}[K^{ab} - K\gamma^{ab}]\delta\gamma_{ab}\,d^3y$ and zero $\delta g_{na}, \delta g_{nn}$ EH+GHY contribution.
- **Einstein–aether:** $J^n_\mu = n_\alpha(c_1\nabla^\alpha u_\mu + c_2\delta^\alpha_\mu\nabla_\lambda u^\lambda + c_3\nabla_\mu u^\alpha - c_4 u^\alpha a_\mu)$, projected onto $P_\perp^\nu{}_\mu = \delta^\nu_\mu + u^\nu u_\mu$, plus effective Christoffel + unit-norm metric boundary tensor $\mathcal{B}_{\mathrm{ae,eff}}^{n\,\rho\sigma} = -(J^{n(\rho}u^{\sigma)} + (n\cdot u)J^{(\rho\sigma)} - J^{(\rho|n|}u^{\sigma)}) - (J^n_\mu u^\mu)u^\rho u^\sigma$.
- **Scalar & disformal Brown fluid:** $\frac{1}{4\pi G_s}[\partial_n\phi] = \sigma_\phi$; algebraic disformal map $\tilde{g}_{\alpha\beta} = g_{\alpha\beta} + (1 - e^{-2a\phi})u_\alpha u_\beta$ yields zero bulk-to-boundary IBP term for $\delta g, \delta u, \delta\phi$.
- **Cross-checks:** exact GR Israel limit ($c_i=0, \phi=\mathrm{const}$); static spherical $\mathcal{B}_{\mathrm{ae,eff}}^{n\,tt} = -(c_1+c_4)N'/(LN^3)$ reproducing $G_{\mathrm{ae}} = G_s/(1 - c_{14}/2)$; two-way same-author internal control (covariant vs direct component variation) exact zero difference through $O(v^6, s^2, \varepsilon_2^2)$ on both KA-2 levels and $\xi_2 \in \{0, 1/4\}$; read-only Israel v1.2 exact rational match.

| Sector / Variation | Junction Equation (all options in parallel) | Ingredient | (a) Action | (b) Author choice | (c) Unclarified |
|---|---|---|---|---|---|
| Tangential metric ($\delta\gamma_{ab}$) | $[K^{ab} - K\gamma^{ab} - \mathcal{B}_{\mathrm{ae,eff}}^{n\,ab}] + \delta B_{K_0,\mathrm{ct}}^{ab} = -8\pi G_s S^{ab}$ | $[K^{ab}-K\gamma^{ab}], [-\mathcal{B}_{\mathrm{ae,eff}}^{n\,ab}]$ | **Yes** (ACT-01..03) | — | — |
| | | $S^{ab}, \delta B_{\mathrm{ae,ct}}^{ab}, \delta B_{K_0}^{ab}$, $\delta\gamma_{ab}$ class | — | **Yes** (D5, D3, D4, SURF-DATA, KA-2) | — |
| | | Concrete covariant (Ref-K0) | — | — | **Yes** (UNC-REF-K0) |
| Normal metric ($\delta g_{na}, \delta g_{nn}$) | $[-\mathcal{B}_{\mathrm{ae,eff}}^{n\,na}] + \delta B_{\mathrm{ct}}^{na} = -8\pi G_s S^{na}$ (and $nn$) | Zero EH+GHY; nonzero $\mathcal{B}_{\mathrm{ae,eff}}^{n\,na}, \mathcal{B}_{\mathrm{ae,eff}}^{n\,nn}$ when $n\cdot u\neq 0$ | **Yes** (ACT-01..03) | — | — |
| | | Gauge fixing vs free variation | — | **Yes** (SURF-DATA, KA-2) | — |
| | | $O(v^1), O(v^3)$ resolution (gauge vs D3/M1-ct) | — | — | **Yes** (UNC-AE-GNA) |
| Aether ($\delta u_\perp^\mu$) | $[P_\perp^\nu{}_\mu J^n_\nu] + \delta B_{\mathrm{ae,ct},\mu} = 8\pi G_s j_{\perp\mu}^{\mathrm{surf}}$ | $[P_\perp^\nu{}_\mu J^n_\nu]$ and $c_3=-c_1$ | **Yes** (ACT-02, ACT-03, ACT-06) | — | — |
| | | $j_{\perp\mu}^{\mathrm{surf}}, \delta B_{\mathrm{ae,ct},\mu}$, $\delta u_\perp^\mu$ class | — | **Yes** (D5, D3, SURF-SRC, SURF-DATA) | — |
| Scalar ($\delta\phi$) | $\frac{1}{4\pi G_s}[\partial_n\phi] = \sigma_\phi$ | $\frac{1}{4\pi G_s}[\partial_n\phi]$ and zero Brown IBP | **Yes** (ACT-04) | — | — |
| | | $\sigma_\phi$, $\delta\phi$ class | — | **Yes** (D5, SURF-SRC, SURF-DATA) | — |
| Surface position ($\delta\ell$) | $-[\mathcal{L}_{\mathrm{eff}}] + \mathcal{F}_{\mathrm{surf}} = 0$ (GR: $\bar{K}^{ab}S_{ab} = [T_{nn}]$, shell-free: $[P]=0$) | Moving-boundary jump $-[\mathcal{L}_{\mathrm{eff}}]$ | **Yes** (ACT-01..04) | — | — |
| | | $\mathcal{F}_{\mathrm{surf}}, \xi_2$ definition, interior $r_k$ interfaces | — | **Yes** (D5, SURF-SRC, SURF-XI2, D6) | — |

---

## 3. Closure List and Credibility Limits

The interior–exterior BVP is **not yet closed**: while the surface variation and formal junction conditions follow from the locked 4D action, closing the BVP requires the listed open author decisions (D1–D8, KA-1, KA-2, P15, SI-conv, K1–K12, SURF-DATA, SURF-SRC, SURF-XI2) and resolution of the unclarified items (G03 FAIL, UNC-REF-K0, UNC-C1-NEQ-0, UNC-AE-GNA, UNC-L2-BREM, UNC-M5D-A).

**Credibility limits:** no stellar solution, EOS grid, or GW fit is performed; writing junction conditions is not a solved stellar matching; inherited G03 remains **FAIL** (0.0006336400706937403 > 1e-8); two-way derivation is a same-author internal control, not external independent validation.

---

## 4. Running from a Clean Extraction and Exit Codes

    sha256sum -c SHA256SUMS_DE7_felulet_variacio_v1_0
    python3 scripts/run_all.py

| Exit code | Meaning |
|---|---|
| 0 | All checks PASS, stored JSON matches, negative controls caught, inherited G03 PASS (not expected) |
| 1 | Runtime, structural, manifest, criteria-hash, or negative-control error |
| 2 | All checks PASS (111/111), stored JSON matches, 4/4 CLI negative controls caught, inherited G03 FAIL (**expected**) |
| 3 | Comparison mismatch with stored results/de7_felulet_variacio.json (checked before G03 so G03 never masks it) |

**Tested environments:** Python 3.13.5 + NumPy 2.5.4 + SymPy 1.14.0; Python 3.12.16 + NumPy 1.26.4 (/tmp/s2e22_np126); Python 3.12.3 + NumPy 1.26.4 (/tmp/s2e22_py3123).
