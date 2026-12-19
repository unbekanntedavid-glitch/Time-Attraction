# TAL Nonlinear Metric Backreaction and Time-Dependent Evolution (2026-12-19)

## English

Self-contained, reproducible package for **Self-Consistent Nonlinear Metric Backreaction and Time-Dependent Evolution in the Coupled TAL Scalar–Einstein–Aether Neutron-Star System** across realistic nuclear equations of state (SLy4, BSk24, DD2).

### Contents
- derivation/derive_nonlinear_backreaction.py — Independent SymPy derivation from the covariant TAL scalar + Einstein–aether + conformally coupled matter action (13/13 symbolic identities verified).
- code/eos_nuclear.py + eos_data/lalsuite/ — Smooth analytic (SLy4, BSk24) and tabulated (DD2) nuclear EOS tables.
- code/solve_backreaction_static.py — Self-consistent nonlinear static equilibrium BVP solver (Method 1: adaptive DOP853 shooting; Method 2: global 4th-order collocation relaxation BVP cross-check; linear test-field benchmark).
- code/evolve_nonlinear_tal.py — Method-of-lines RK4 nonlinear time-evolution solver (ell = 0 and ell = 1, 4th-order Kreiss–Oliger dissipation, Sommerfeld BCs, CFL = 0.25, 3-level grid convergence N = 200, 400, 800).
- code/make_figures.py — Generates figures/fig1..fig4 (PDF + PNG).
- code/generate_reports.py — Generates reports/*_{EN,HU}.tex, README.md, and LICENSE.txt from results/*.json.
- results/, figures/, reports/, SHA256SUMS.txt — Numerical outputs, figures, bilingual PDF reports, and SHA-256 checksums covering every file.

### Clean-Unpack Reproduction
```bash
sha256sum -c SHA256SUMS.txt
python3 derivation/derive_nonlinear_backreaction.py
python3 code/solve_backreaction_static.py
python3 code/evolve_nonlinear_tal.py
python3 code/make_figures.py
```

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

---

## Magyar

Önállóan futtatható, reprodukálható csomag a **csatolt TAL skalár–Einstein–éter neutroncsillag-rendszer önkonzisztens nemlineáris metrika-visszacsatolásához és időfüggő fejlődéséhez** reális nukleáris állapotegyenletekkel (SLy4, BSk24, DD2). A kicsomagolt archívum gyökeréből a fenti parancsok abszolút helyi útvonalak nélkül futtathatók.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
