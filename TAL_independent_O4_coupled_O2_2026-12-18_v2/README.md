# Independent second-code verification of pure-aether O(Ω⁴) and coupled scalar-aether O(Ω²) neutron-star observables, v2 audit package — 2026-12-18 / A tisztán éter O(Ω⁴) és a csatolt skalár-éter O(Ω²) neutroncsillag-megfigyelhetők független, második kóddal végzett ellenőrzése, v2 auditcsomag

Published on Zenodo / Közzétéve a Zenodón: [10.5281/zenodo.25393531](https://doi.org/10.5281/zenodo.25393531) · TAL concept DOI / TAL koncepció-DOI: [10.5281/zenodo.23680546](https://doi.org/10.5281/zenodo.23680546)

This folder holds the published Zenodo archive unpacked, with the unchanged archive kept under [zenodo_deposit/](zenodo_deposit/TAL_independent_O4_coupled_O2_2026-12-18_v2_EN_HU.zip) (409117 bytes, SHA-256 `a44800239172095f2d99131780c85d5978500435018c085fdf01c5773ae1039f`, MD5 `c988a3df786fd80cc6322fdf6e510abf`). The package description is in [README_EN_HU.md](README_EN_HU.md); the reports are [TAL_independent_O4_coupled_O2_2026-12-18_v2_EN.pdf](TAL_independent_O4_coupled_O2_2026-12-18_v2_EN.pdf) and [TAL_independent_O4_coupled_O2_2026-12-18_v2_HU.pdf](TAL_independent_O4_coupled_O2_2026-12-18_v2_HU.pdf). `ZENODO_ACADEMIA_METADATA_EN_HU.txt` is kept beside the ZIP by the author and is not placed in this folder or in the archive.

The ZIP stores its 90 files at the archive root, without an inner folder. No folder named `TAL_independent_O4_coupled_O2_2026-12-18_v2` was already in the repository, so this tree uses that name. The 90 unpacked files are byte-identical to the archive entries.

**English.** Audit-revised (v2) independent second-code derivation (SymPy from the micro-action) and numerical verification of two neutron-star preferred-frame observables. (1) Pure-aether O(Ω⁴) spin-orientation coefficients (B₄, k₄,B = B₄/B₂, k₄ = k₄,B − J₃/I) at fixed central enthalpy H_c on an independently solved 4th-order Hartle–Thorne GR background. Across all 10 scan-v2 benchmark cases, the relative differences to the unrounded o4_route3 targets span −0.086% to +0.046% at r_resp = 200 R and −0.101% to +0.216% at converged r_resp = 800 R. (2) Coupled (aether + TAL scalar) O(Ω²) observable α̂₂ on SLy 1.4 b1: 9.53740×10⁻⁷ at (12800 R, 3200 R), +0.024% from the r3 reference 9.5351×10⁻⁷. Open limitation: the coupled (TAL-on) O(Ω⁴) B₄/k₄ is not yet implemented in this independent code, so the O(Ω⁴) results cover the pure-aether sector only.

**Magyar.** Audit-javított (v2) független, második kóddal végzett levezetés (SymPy a mikro-hatáselvből) és numerikus ellenőrzés két neutroncsillag-megfigyelhetőre. (1) Tisztán éter O(Ω⁴) spin-irányfüggési együtthatók (B₄, k₄,B = B₄/B₂, k₄ = k₄,B − J₃/I) rögzített központi entalpia (H_c) mellett, független negyedrendű Hartle–Thorne GR-háttéren. Mind a 10 scan-v2 csomageseten a kerekítetlen o4_route3 célértékektől való relatív eltérés −0,086% és +0,046% között van r_resp = 200 R mellett, és −0,101% és +0,216% között a konvergált r_resp = 800 R mellett. (2) Csatolt (éter + TAL skalár) O(Ω²) megfigyelhető, α̂₂, SLy 1,4 b1 eseten: 9,53740×10⁻⁷ a (12800 R, 3200 R) határoknál, +0,024% az r3 referencia 9,5351×10⁻⁷ értékéhez képest. Nyitott korlát: a csatolt (bekapcsolt TAL) O(Ω⁴) B₄/k₄ számítás még nincs implementálva ebben a független kódban, így az O(Ω⁴) eredmények csak a tisztán éter szektorra vonatkoznak.

Verification / Ellenőrzés: `sha256sum -c SHA256SUMS.txt` (89 entries) and `python3 code/verify_package.py`.

Author / Szerző: David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
