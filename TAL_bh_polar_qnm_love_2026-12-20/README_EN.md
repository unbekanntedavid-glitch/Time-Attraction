# TAL-Einstein-Aether Black-Hole Polar QNMs, Isospectrality Breaking, and Static Tidal Love Numbers

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X)
**Date:** 2026-12-20
**License:** © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
**Concept DOI:** 10.5281/zenodo.23680546
**Prior Linked Releases:** 10.5281/zenodo.25430898 (static TAL-EA BH shadow & decoupled QNMs), 10.5281/zenodo.25443307 (slowly rotating O(chi) TAL-EA BHs & coupled axial 2x2 QNMs).

## Summary of Main Findings

1. **Symbolic First-Principles Derivation (code/derive_bh_polar_love.py, 12/12 SymPy gates):**
   - Exact horizon-penetrating Eddington-Finkelstein even-parity (polar) metric + aether perturbation system on the luminal alpha_2 = 0 slice (c13 = 0, c2 = c14/(1-2*c14), s0^2 = cT^2 = 1, s1^2 = c1/c14 >= 1).
   - Exact tracefree angular constraint H1 = -(e/(2f)) H2 on c13 = 0 eliminates H1 with zero 1/e horizon singularities.
   - Eikonal principal symbol factorizes into (s_t^2 - 1)^2 (s_t^2 - s1^2): all three propagating polar modes (s2 = 1 spin-2 GW, s0 = 1 spin-0 aether, and s1 = sqrt(c1/c14) polar spin-1 aether via delta u_theta) are retained with zero spurious modes.
   - Exact GR Zerilli master equation, Chandrasekhar superpotential identity, and vanishing static GR Love numbers (k2^{GR} = k3^{GR} = 0) verified symbolically.

2. **Static (omega -> 0) Black-Hole Tidal Love Numbers (code/solve_bh_tidal_love.py):**
   - Hard GR gates passed: |k2^{axial, GR}| = 9.82e-10, |k2^{polar, GR}| = 1.19e-10 (h0(r_MH) = 1.09e-28), |k3^{polar, GR}| = 7.68e-9.
   - Non-zero TAL-EA polar tidal deformability: k2^{polar}(c14, s1^2) ~ -0.135 c14 at s1^2 = 1.0 (-0.0270 at c14 = 0.20, -0.0496 at c14 = 0.45; up to -0.234 at s1^2 = 4.0), accompanied by a non-zero horizon tidal deformation h0(r_in) > 0.
   - Axial tidal response: |k2^{axial}| ~ 1e-4 to 3.5e-3 (~100x smaller than |k2^{polar}|), verified with DOP853 vs Radau.

3. **Coupled Polar QNMs & Isospectrality Breaking (code/solve_bh_polar_qnm.py):**
   - Hard GR Leaver & Chandrasekhar isospectrality gates passed: |w_polar^{GR} - w_Leaver| = 2.90e-11 (ell=2) and 3.20e-11 (ell=3); |w_polar^{GR} - w_axial^{GR}| / |w^{GR}| < 7.9e-11.
   - Strong isospectrality breaking: At s1^2 = 1.0 (ell=2), polar wR shifts upward (+1.38% to +6.57% for c14 = 0.05..0.30) while axial shifts downward, giving delta_wR^{iso} = +1.87% to +9.18% (and +7.39% at c14 = 0.45, ell=3). For s1^2 >= 1.5, polar shifts flip negative (delta_wR^{iso} = -0.33% to -3.08% for ell=2; -0.43% to -6.54% for ell=3).
   - Honest scope caveats: At large coupling (c14 = 0.45, s1^2 = 1.0, ell=2), strong polar mode mixing with the spin-0/spin-1 aether continuum produces ~3.6% foliation sensitivity between Method 1 (c_H = 0) and Method 2 (c_H = 1.5); for c14 <= 0.30 and s1^2 = 2.0, Method 1 vs Method 2 frequency agreement is 0.08% to 1.9%.

## Reproduction

    sha256sum -c SHA256SUMS.txt
    python3 code/run_all.py          # Regenerates figures + runs all verification gates
    python3 code/run_all.py --full   # Re-runs SymPy derivation + Solver A + Solver B + figures + verification
