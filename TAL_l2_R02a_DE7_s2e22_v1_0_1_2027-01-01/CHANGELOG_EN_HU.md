# Changelog / Változásnapló — TAL R02a DE7 O(v^6, s^2, eps2^2)

License / Licenc: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)

## English

### v1.0.1 — 2027-01-01

Corrected copy of v1.0 (2026-12-31), addressing two findings of the author's audit. The v1.0 package is unchanged.

- **S22-01.** The pre-fixed criteria file `inputs/acceptance_criteria_v1_0.json` writes the surface identity as $K\sqrt{|\gamma|} = \partial_\mu(\sqrt{-g}\,n^\mu)/\|\nabla F\|$, while the implementation, the READMEs and the PDFs use $K\sqrt{|\gamma|} = \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$. The criteria file is unchanged. The new `ERRATUM_S22-01_EN_HU.md` records the discrepancy, and the new `scripts/check_ghy_density_identity.py` (run by `scripts/run_all.py`) shows by a SymPy derivation and by 74 exact jet evaluations that the multiplicative form is the implemented and correct one. The script checks only the GHY density identity and its multiplicative normalisation; it is not a Gauss--Codazzi proof. The verified claim is narrowed to: GHY trace/divergence and density consistency; separate bulk/boundary bookkeeping, on the prescribed test surfaces $\xi_2=0$ and $\xi_2=1/4$. The full Gauss--Codazzi/EH decomposition and the claim that the full action has no double counting are NOT verified. The convention text of `scripts/compute.py` line 73 and the key `gauss_codazzi_defect` keep their over-broad historical names and mean only this GHY density identity; `compute.py` and the stored results are unchanged. No new 4D computation was done.
- **S22-02.** In v1.0, `scripts/verify_results.py` ran the manifest check only if the manifest existed, so a missing manifest was skipped silently. A missing manifest is now a structural error with exit code 1. The explicit build-only option `--build-without-manifest` skips this check only while the manifest is absent; `scripts/run_all.py` does not use it. A new exit-code negative control, `missing_manifest`, removes the manifest from a temporary copy and requires exit code 1. The number of negative controls is therefore 26 (10 stored-data mutations + 10 running numeric injections + 6 exit-code controls).
- The manifest is now named `SHA256SUMS_DE7_s2e22_v1_0_1`; the PDFs are `TAL_R02a_DE7_s2e22_v1_0_1_EN.pdf` and `TAL_R02a_DE7_s2e22_v1_0_1_HU.pdf`.
- `results/de7_s2e22.json`, all files in `inputs/`, and the computation scripts are unchanged from v1.0. The scientific results are unchanged.

### v1.0 — 2026-12-31

First version of this mixed-term bookkeeping package.

## Magyar

### v1.0.1 — 2027-01-01

A v1.0 (2026-12-31) javított példánya, amely a szerző auditjának két megállapítását kezeli. A v1.0 csomag változatlan.

- **S22-01.** Az előre rögzített `inputs/acceptance_criteria_v1_0.json` kritériumfájl a felszíni azonosságot $K\sqrt{|\gamma|} = \partial_\mu(\sqrt{-g}\,n^\mu)/\|\nabla F\|$ alakban írja, míg a megvalósítás, a README-k és a PDF-ek a $K\sqrt{|\gamma|} = \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$ alakot használják. A kritériumfájl változatlan. Az új `ERRATUM_S22-01_EN_HU.md` rögzíti az eltérést, az új `scripts/check_ghy_density_identity.py` (amelyet a `scripts/run_all.py` futtat) pedig SymPy-levezetéssel és 74 pontos jet-kiértékeléssel megmutatja, hogy a szorzásos alak a megvalósított és helyes alak. A szkript csak a GHY-sűrűségazonosságot és annak szorzásos normálását ellenőrzi; nem Gauss--Codazzi-bizonyítás. Az igazolt állítás szűkített hatóköre: GHY nyom/divergencia és sűrűségkonzisztencia; külön térfogati/perem-könyvelés, az előírt $\xi_2=0$ és $\xi_2=1/4$ tesztfelszíneken. Az egész Gauss--Codazzi/EH-felbontás és az az állítás, hogy az egész hatásban nincs dupla számolás, NINCS igazolva. A `scripts/compute.py` 73. sorának konvenciószövege és a `gauss_codazzi_defect` kulcs megtartja túl tág történeti nevét, és csak ezt a GHY-sűrűségazonosságot jelenti; a `compute.py` és a tárolt eredmények változatlanok. Új 4D-számítás nem készült.
- **S22-02.** A v1.0-ban a `scripts/verify_results.py` csak akkor futtatta a manifest-ellenőrzést, ha a manifest létezett, így a hiányzó manifestet csendben kihagyta. A hiányzó manifest most szerkezeti hiba, 1-es kilépési kóddal. A kifejezett, csak fordításkor használandó `--build-without-manifest` kapcsoló csak addig hagyja ki ezt az ellenőrzést, amíg a manifest hiányzik; a `scripts/run_all.py` nem használja. Az új `missing_manifest` kilépésikód-negatívkontroll eltávolítja a manifestet egy ideiglenes másolatból, és 1-es kilépési kódot követel meg. A negatív kontrollok száma ezért 26 (10 tároltadat-mutáció + 10 futó numerikus befecskendezés + 6 kilépésikód-kontroll).
- A manifest új neve `SHA256SUMS_DE7_s2e22_v1_0_1`; a PDF-ek neve `TAL_R02a_DE7_s2e22_v1_0_1_EN.pdf` és `TAL_R02a_DE7_s2e22_v1_0_1_HU.pdf`.
- A `results/de7_s2e22.json`, az `inputs/` minden fájlja és a számítási szkriptek a v1.0-hoz képest változatlanok. A tudományos eredmények változatlanok.

### v1.0 — 2026-12-31

Ennek a vegyes tagokat könyvelő csomagnak az első változata.
