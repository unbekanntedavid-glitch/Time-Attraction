# Change list / Változáslista: DE7 Israel junction v1.1 → v1.2 (2026-12-31)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## English

Scope: narrow reproducibility correction approved by the author. v1.2 is a new, separate copy. v1.1 (published as Zenodo 25844705, ZIP SHA-256 873bce02c2ef13f1c4d41bb1bb5756d3671c95e1a11acda30ec9207f9eb3e680) and v1.0, with their audits, stay unchanged as historical copies. The earlier static acceptance of IJ-01 to IJ-03 stands; this change concerns only the portability of the verifier.

Finding: in an independent clean rerun of the published v1.1, under NumPy 1.26.4 all 700 checks passed, but the verifier exited 1 because the recomputed float64 FFT error summaries differed from the stored ones in the last digits. Reproduced here read-only from temporary extractions: v1.1 verify_results.py under Python 3.12.16, NumPy 1.26.4, SymPy 1.14.0, mpmath 1.3.0 exits 1 with "Recomputed JSON differs from stored results"; under Python 3.13.5, NumPy 2.5.4 it exits 2.

v1.0: checked here read-only from a temporary extraction, so it is verified rather than assumed. v1.0 verify_results.py under Python 3.12.16, NumPy 1.26.4 exits 1 with the same message; under Python 3.13.5, NumPy 2.5.4 it exits 2. The differing leaves are the same 18 float64 FFT summaries with the same magnitudes as in v1.1. The stored v1.0 results file was unchanged after these runs.

| Item | v1.1 | v1.2 |
|---|---|---|
| Comparison of recomputed and stored results | exact equality of the whole JSON | exact for rational data, labels, keys, booleans, integers, float settings (contour radii), gate / inherited G03 values and manifest hashes; tolerance-based only for the 28 float results under numeric_crosscheck/ with keys max_abs_err, max_scaled_err, max_abs_diff, max_scaled_diff |
| Tolerance | none | abs(fresh - stored) <= 1e-9 + 1e-6 * abs(stored); both values must be finite |
| Criteria file | inputs/acceptance_criteria_v1_0.json (15283194...) | unchanged, plus new inputs/acceptance_criteria_v1_2_verifier.json (37ac9ef1...) with log inputs/acceptance_criteria_v1_2_verifier_prefix_log.txt, written before the verifier comparison was changed |
| run_all.py | ran compute.py in the package directory (rewrote the stored results), then the verifier | prints Python, NumPy, SymPy and mpmath versions and runs the verifier, which checks the stored manifest and recomputes in a temporary copy; the stored reference is not rewritten |
| Exit codes | 1 on any exception, including comparison difference; 2 on reproduction with inherited G03 FAIL | 0 reproduction ok and G03 PASS; 1 execution, structural, manifest, criteria-hash or negative-control failure; 2 reproduction ok and inherited G03 FAIL; 3 comparison failure |
| Negative controls | 20 (10 stored-data + 10 running numeric) | the same 20, plus 9 v1.2 comparison negative controls and 1 positive control, counted separately |
| Stored-data negative controls | mutation detected if validation fails or mutated data differ from the fresh recomputation | mutation detected if validation fails or mutated data differ from the stored reference itself (independent of cross-environment rounding) |
| results/de7_israel_illesztes.json | SHA-256 b1e5791a... | SHA-256 c3311e4e...; only the package and version strings changed (v1.1 → v1.2); scientific values and the 700 checks unchanged |
| compute.py | package/version v1.1 | package/version v1.2 only |

Justification of the tolerances: between the stored reference (NumPy 2.5.4) and the NumPy 1.26.4 recomputation, 18 float leaves differ, maximum absolute deviation 5.119e-10 (contour_radius_A_vs_C). abs_tol = 1e-9 is about 1.95 times this maximum and 10 times smaller than the tightest float64 physics tolerance (1e-8). rel_tol = 1e-6 matters only above 1e-3; the compared summaries are below 1e-7.

Tested environments (clean extraction, same stored reference): Python 3.13.5 / NumPy 2.5.4 / SymPy 1.14.0 / mpmath 1.3.0, exit 2, maximum deviation 0; Python 3.12.16 / NumPy 2.5.4 / SymPy 1.14.0 / mpmath 1.3.0, exit 2, maximum deviation 0; Python 3.12.16 / NumPy 1.26.4 / SymPy 1.14.0 / mpmath 1.3.0, exit 2, maximum absolute deviation 5.119e-10. No statement is made about other versions.

Not changed: scientific results, numeric values, the 700 subtask checks, the IJ-01 to IJ-03 corrections, physics tolerances, inherited G03 FAIL (0.0006336400706937403 > 1e-8). No branch selection, ranking or new D-number.

## Magyar

Hatókör: a szerző által jóváhagyott szűk reprodukálhatósági javítás. A v1.2 új, külön példány. A v1.1 (közzétéve: Zenodo 25844705, ZIP SHA-256 873bce02c2ef13f1c4d41bb1bb5756d3671c95e1a11acda30ec9207f9eb3e680) és a v1.0, valamint auditjaik változatlan történeti példányok. Az IJ-01–IJ-03 korábbi statikus elfogadása megmarad; ez a változás csak az ellenőrző hordozhatóságát érinti.

Hibajelzés: a közzétett v1.1 független, tiszta újrafuttatásakor NumPy 1.26.4 alatt mind a 700 ellenőrzés sikeres volt, de az ellenőrző 1-es kóddal lépett ki, mert az újraszámított float64 FFT hibaösszegzések az utolsó jegyekben eltértek a tároltaktól. Itt ideiglenes kibontásokból, csak olvasva reprodukálva: a v1.1 verify_results.py Python 3.12.16, NumPy 1.26.4, SymPy 1.14.0, mpmath 1.3.0 alatt 1-es kóddal lép ki („Recomputed JSON differs from stored results”); Python 3.13.5, NumPy 2.5.4 alatt 2-es kóddal.

v1.0: itt ideiglenes kibontásból, csak olvasva ellenőrizve, tehát nem feltételezés, hanem ellenőrzött tény. A v1.0 verify_results.py Python 3.12.16, NumPy 1.26.4 alatt 1-es kóddal lép ki ugyanazzal az üzenettel; Python 3.13.5, NumPy 2.5.4 alatt 2-es kóddal. Az eltérő levelek ugyanaz a 18 float64 FFT összegzés, ugyanakkora eltérésekkel, mint a v1.1-ben. A tárolt v1.0 eredményfájl e futások után változatlan maradt.

| Tétel | v1.1 | v1.2 |
|---|---|---|
| Az újraszámított és a tárolt eredmények összevetése | a JSON egzakt egyezése | egzakt a racionális adatokra, címkékre, kulcsokra, logikai értékekre, egészekre, float beállításokra (kontúrsugarak), a kapu / örökölt G03 értékeire és a manifest-hash-ekre; toleranciás csak a numeric_crosscheck/ alatti 28 float eredményre, amelyek kulcsa max_abs_err, max_scaled_err, max_abs_diff, max_scaled_diff |
| Tűrés | nincs | abs(fresh - stored) <= 1e-9 + 1e-6 * abs(stored); mindkét értéknek végesnek kell lennie |
| Kritériumfájl | inputs/acceptance_criteria_v1_0.json (15283194...) | változatlan, továbbá új inputs/acceptance_criteria_v1_2_verifier.json (37ac9ef1...) és naplója, inputs/acceptance_criteria_v1_2_verifier_prefix_log.txt, az ellenőrző összevetésének módosítása előtt megírva |
| run_all.py | a csomag könyvtárában futtatta a compute.py-t (felülírta a tárolt eredményeket), majd az ellenőrzőt | kiírja a Python, NumPy, SymPy és mpmath verzióját, és az ellenőrzőt futtatja, amely a tárolt manifestet ellenőrzi és ideiglenes másolatban számít újra; a tárolt referenciát nem írja felül |
| Kilépési kódok | 1 bármely kivételnél, az összevetési eltérésnél is; 2 reprodukció és örökölt G03 FAIL esetén | 0 sikeres reprodukció és G03 PASS; 1 futási, szerkezeti, manifest-, kritérium-hash- vagy negatívkontroll-hiba; 2 sikeres reprodukció és örökölt G03 FAIL; 3 összevetési hiba |
| Negatív kontrollok | 20 (10 tároltadat + 10 futó numerikus) | ugyanaz a 20, továbbá 9 v1.2 összevetési negatív kontroll és 1 pozitív kontroll, külön számolva |
| Tároltadat negatív kontrollok | a mutáció kimutatott, ha a validálás megbukik, vagy a módosított adat eltér a friss újraszámítástól | a mutáció kimutatott, ha a validálás megbukik, vagy a módosított adat magától a tárolt referenciától tér el (független a környezetek közötti kerekítéstől) |
| results/de7_israel_illesztes.json | SHA-256 b1e5791a... | SHA-256 c3311e4e...; csak a package és a version karakterlánc változott (v1.1 → v1.2); a tudományos értékek és a 700 ellenőrzés változatlan |
| compute.py | package/version v1.1 | csak package/version v1.2 |

A tűrések indoklása: a tárolt referencia (NumPy 2.5.4) és a NumPy 1.26.4 alatti újraszámítás között 18 float levél tér el, a legnagyobb abszolút eltérés 5.119e-10 (contour_radius_A_vs_C). Az abs_tol = 1e-9 ennek kb. 1,95-szöröse, és 10-szer kisebb a legszigorúbb float64 fizikai tűrésnél (1e-8). A rel_tol = 1e-6 csak 1e-3 fölött számít; az összevetett összegzések 1e-7 alatt vannak.

Tesztelt környezetek (tiszta kibontás, ugyanaz a tárolt referencia): Python 3.13.5 / NumPy 2.5.4 / SymPy 1.14.0 / mpmath 1.3.0, kilépési kód 2, legnagyobb eltérés 0; Python 3.12.16 / NumPy 2.5.4 / SymPy 1.14.0 / mpmath 1.3.0, kilépési kód 2, legnagyobb eltérés 0; Python 3.12.16 / NumPy 1.26.4 / SymPy 1.14.0 / mpmath 1.3.0, kilépési kód 2, legnagyobb abszolút eltérés 5.119e-10. Más verziókra állítás nem vonatkozik.

Nem változott: a tudományos eredmények, a számértékek, a 700 részfeladat-ellenőrzés, az IJ-01–IJ-03 javítások, a fizikai tűrések, az örökölt G03 FAIL (0.0006336400706937403 > 1e-8). Nincs ágválasztás, rangsorolás vagy új D-szám.
