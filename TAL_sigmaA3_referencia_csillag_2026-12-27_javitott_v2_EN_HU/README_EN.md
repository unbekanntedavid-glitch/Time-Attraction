# TAL Third-Order Boost Sensitivity sigma_{A,red}^(3) — Corrected v2 (S3-R02 + S3-R03 + Option A Wording + Option B Assessment)

**Author:** David Szabolcsi (ORCID: 0009-0005-6300-074X) · **Date:** 2026-12-27

> **© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**

## Summary

Isolated corrected v2 release on **one canonical reference star** (SLy4, `M = 1.40 M_sun`, fixed `G_N/G_0 = 1.0000057396608033`, `G_0 = 0.9999942603721402`):

- **Reduced-model intermediate reference & empirical numerical error (S3-R03 fixed):** `sigma_{A,red}^(3) = (+1.054854 +/- 0.000529) x 10^-5` (empirical numerical rel. `0.0501% = 5.014e-04`). Unverified `1e-4` truncation assumption kept separate (combined RSS `(+1.054854 +/- 0.000539) x 10^-5`, rel. `0.0511%`); gate `G14` does NOT certify physical accuracy.
- **Fail-closed FEM convergence (S3-R02):** new gate `G15_all_fem_solves_converged_and_finite` checks finite action, finite fields, and `gnorm <= tol` on all `102` FEM solves (`0` failed, `max_gnorm = 3.775e-12`). Native run: `15/15` PASS; isolated mutations: `10/10` PASS (`M01..M10`, all `exit 1`, `0` tracebacks). `M08` retunes frozen `Couplings.G` via `object.__setattr__` (plain assignment raises `FrozenInstanceError`) and is rejected by `G02`.
- **Option B assessment:** bilingual EN/HU assessment (`TAL_sigmaA3_OptionB_Assessment_2026-12-27_EN.pdf` & `TAL_sigmaA3_OpcioB_Felmeres_2026-12-27_HU.pdf`) included inside the package; Option B is the chosen scientific goal pending a separate execution decision.
- **Scope:** one star only; no 24-star grid, no waveform/likelihood; both routes share `tal_sgr_bvp_core.py` (SHA-256 `e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207`).

## Quick Replay

```bash
sha256sum -c SHA256SUMS
PYTHON_CPU_COUNT=2 python3 compute_tal_sigmaA3_reference_star.py
python3 plot_tal_sigmaA3_convergence.py
PYTHON_CPU_COUNT=2 python3 run_tal_sigmaA3_mutations.py
```

## License

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
