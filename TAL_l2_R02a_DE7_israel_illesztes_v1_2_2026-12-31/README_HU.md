# TAL R02a, DE7: Perturbált Israel- és Einstein–éter-illesztési könyvelés (v1.2, 2026-12-31)

- **Egyedüli szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **Dokumentumtípus:** Jelentés / Technikai jegyzet (nem lektorált)
- **Licenc:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
- **MI-közreműködési nyilatkozat:** Mesterséges intelligencia (Grok Bot) közreműködésével készült. Az MI nem szerző és nem lektor. Állapot: a szerző auditjára vár.

## Hatókör és explicit feltevések
- Perturbált Israel-illesztési mennyiségeket ([gamma_ab], [K_ab], [K], feltételes 8*pi*S_ab = -([K_ab] - bar_gamma_ab*[K]) folytonos indukált metrika esetén, GHY ugrássűrűség) és kanonikus Einstein–éter normálfluxus-ugrásokat ([u^mu], [J^{(1..4)}_{n,mu}], szimbolikus c1..c4) számít az előírt r_Sigma(theta) = R_ref + eps2*xi2*P2(cos(theta)) felületen (előírt, nem levezetett), párhuzamosan a KA-2 1. szinten (O(v^6, eps2^2)) és a kombinált KA-2 2. szint × eps2 útvonalon (O(v^6, s^2, eps2^1)).
- Az előírt off-shell tesztprofilokon számított geometriai ugrások szigorúan elválnak a megoldott csillagillesztéstől (csillag BVP itt nincs megoldva). A GR héjmentes Israel-feltételek nem lépnek automatikusan az Einstein–éter-illesztési feltételek helyébe, amelyek a rögzített akciótól és a felületi feszültség / felületi éterforrás feltevéseitől függenek.
- A Gauss-kompatibilitás és az örökölt G03 matematikai/numerikus kérdések, nem szabad konvencióválasztások. Nincs ágválasztás, rangsorolás vagy új D-szám; a DE6/DE7 részben elvégzett, nem lezárt; sigma_A^(3) nyitott; az örökölt G03 változatlanul FAIL.

## Futtatás tiszta kibontásból
- Futtatás bármely tiszta kibontási könyvtárból:
    sha256sum -c SHA256SUMS_DE7_israel_v1_2
    python3 -B scripts/run_all.py
- A scripts/run_all.py kiírja a Python, NumPy, SymPy és mpmath verzióját, majd futtatja a scripts/verify_results.py ellenőrzőt. A results/de7_israel_illesztes.json fájlt nem írja felül: az ellenőrző a tárolt csomag manifestjét ellenőrzi, és az eredményeket ideiglenes másolatban számítja újra. (A v1.1-ben a run_all.py először a csomag könyvtárában futtatta a compute.py-t, amely az ellenőrzés előtt felülírta a tárolt eredményfájlt.)
- Várt kilépési kód sikeres reprodukció esetén: 2 (700/700 részfeladat-ellenőrzés sikeres, 20/20 örökölt negatív kontroll kimutatva, 9/9 v1.2 összevetési negatív kontroll kimutatva, 1/1 v1.2 pozitív kontroll elfogadva, örökölt G03: FAIL).

## v1.2: a lebegőpontos eredmények hordozható összevetése
- A v1.2 a v1.1 (közzétéve: Zenodo 25844705, ZIP SHA-256 873bce02...) új, külön javított példánya. A v1.0 és a v1.1, valamint auditjaik változatlan történeti példányok.
- A v1.1 hibája: az ellenőrző megkövetelte, hogy az újraszámított eredmény-JSON pontosan egyezzen a tárolttal. A float64 FFT hibaösszegzések kerekítési szinten függenek a NumPy verziójától, ezért NumPy 1.26.4 alatt a 700 ellenőrzés sikeres volt, de az ellenőrző 1-es kóddal lépett ki („Recomputed JSON differs from stored results”). A geometriai és racionális eredményeket ez nem érintette.
- A v1.2 változása: csak a lebegőpontos numerikus eredmények összevetése lett toleranciás. Toleranciával összevetett levelek: a numeric_crosscheck/ alatti float értékek, amelyek kulcsa max_abs_err, max_scaled_err, max_abs_diff vagy max_scaled_diff (28 levél). Szabály: abs(fresh - stored) <= 1e-9 + 1e-6 * abs(stored), és mindkét értéknek végesnek kell lennie (a NaN, +Inf, -Inf bármelyik oldalon elutasított). Minden más egzaktan, típusellenőrzéssel vetődik össze: pontos racionális karakterláncok, címkék, kulcsok, logikai értékek, egészek, float beállítások (például kontúrsugarak), valamint a kapu / örökölt G03 értékei. A manifest-hash-ek ellenőrzése egzakt.
- Előre rögzített kritériumok: inputs/acceptance_criteria_v1_2_verifier.json (SHA-256 37ac9ef1571547f8c65dc33161ddf7601f2e3e589ab4f6e2a5c90022ae4a90cb). A fájl az ellenőrző összevetésének módosítása előtt készült, és az inputs/acceptance_criteria_v1_2_verifier_prefix_log.txt naplózza (első bejegyzés 2026-12-31T20:54:41+01:00, hatókör-pontosítás 2026-12-31T20:54:56+01:00); az ellenőrző ezt a hash-t minden futáskor ellenőrzi. A v1.0 elfogadási kritériumai, az inputs/acceptance_criteria_v1_0.json (SHA-256 15283194...) és naplója változatlanok.
- Indoklás: a tárolt referencia (NumPy 2.5.4) és a NumPy 1.26.4 alatti újraszámítás között 18 float levél tér el, mind float64 FFT hibaösszegzés; a legnagyobb abszolút eltérés 5.119e-10 (contour_radius_A_vs_C). Az abs_tol = 1e-9 ennek a maximumnak kb. 1,95-szöröse, és 10-szer kisebb a v1.0 kritériumok legszigorúbb float64 fizikai tűrésénél (1e-8). A rel_tol = 1e-6 az 1e-3 fölötti értékekre vonatkozik; az itt összevetett összegzések mind 1e-7 alatt vannak, így náluk az abszolút tag dominál. A csoportonként kiírt relatív eltérések nagyok lehetnek, mert maguk az összevetett értékek 1e-10 és 1e-8 körüliek; az elfogadási szabály az egyesített tűrést használja.

## Tesztelt környezetek
Ugyanaz a tárolt referencia (results/de7_israel_illesztes.json) tiszta kibontásból az alábbi környezetekben reprodukálódott:

| Python | NumPy | SymPy | mpmath | run_all kilépési kód | legnagyobb absz. eltérés a tárolttól |
|---|---|---|---|---|---|
| 3.13.5 | 2.5.4 | 1.14.0 | 1.3.0 | 2 | 0 |
| 3.12.16 | 2.5.4 | 1.14.0 | 1.3.0 | 2 | 0 |
| 3.12.16 | 1.26.4 | 1.14.0 | 1.3.0 | 2 | 5.119e-10 |

Más verziókra kompatibilitási állítás nem vonatkozik. Python 3.12.16 és NumPy 2.5.4 mellett az eltérések nullák, tehát a megfigyelt különbség a NumPy verzióját követi, nem a Pythonét.

Legnagyobb abszolút eltérés a tárolt referenciától Python 3.12.16, NumPy 1.26.4 alatt (minden csoportban egy max_abs és egy max_scaled érték):

| Csoport | n | legnagyobb absz. eltérés |
|---|---|---|
| level1_2d_fft/modes/orig | 2 | 9.696e-11 |
| level1_2d_fft/modes/tilde | 2 | 6.638e-11 |
| level1_2d_fft/modes/naive | 2 | 1.187e-10 |
| level1_2d_fft (összesített) | 2 | 1.187e-10 |
| settings/A_baseline | 2 | 2.233e-10 |
| settings/B_higher_samples | 2 | 5.954e-11 |
| settings/C_shifted_radii | 2 | 2.886e-10 |
| settings/D_mp30, E_mp40, F_mp60 | 6 | 0 |
| isolated_sweeps/sample_count_A_vs_B | 2 | 4.653e-10 |
| isolated_sweeps/contour_radius_A_vs_C | 2 | 5.119e-10 |
| isolated_sweeps/working_precision_D30_vs_E40, E40_vs_F60 | 4 | 0 |

## Kilépési kódok
| Kód | Jelentés |
|---|---|
| 0 | sikeres reprodukció és örökölt G03 PASS (nem várt) |
| 1 | futási, szerkezeti, manifest-, kritérium-hash- vagy negatívkontroll-hiba |
| 2 | sikeres reprodukció (az egzakt és a toleranciás összevetés egyezik) és örökölt G03 FAIL |
| 3 | eredmény-összevetési hiba: egzakt eltérés a lebegőpontos numerikus eredményeken kívül, tűrésen túli lebegőpontos eltérés vagy nem véges lebegőpontos érték |

Az összevetés a negatív kontrollok és a G03-döntés előtt fut, így az összevetési hiba 3-as kóddal lép ki, és nem lép a helyébe a G03 2-es kódja; sikeres összevetés és örökölt G03 FAIL esetén a kilépési kód 2.

## Kontrollok
- Örökölt: 20 negatív kontroll (10 tároltadat-mutáció + 10 futó numerikus injekció), tartalmilag változatlan. A v1.2-ben egy tároltadat-mutáció akkor számít kimutatottnak, ha magát a tárolt referenciát megváltoztatja, vagy a validáláson megbukik; ez a kontrollt függetleníti a környezetek közötti kerekítéstől.
- A v1.2-ben hozzáadva, külön számolva: 9 összevetési negatív kontroll (a friss vagy a tárolt float eredmény elrontása a tűrés kétszeresével; a friss float eredmény elrontása 1e-6-tal; NaN, +Inf, -Inf beírása friss vagy tárolt float eredménybe; float eredmény cseréje karakterláncra) és 1 pozitív kontroll (a tűrés 0,1-szeresével való eltérítés elfogadott).
- A tudományos eredmények, a számértékek és a 700 részfeladat-ellenőrzés listája a v1.1-hez képest változatlan. A results/de7_israel_illesztes.json fájlban csak a package és a version karakterlánc változott (v1.1-ről v1.2-re).

## Korábbi verziók
- A v1.1 IJ-01–IJ-03 javításai változatlanul megmaradnak; lásd CHANGELOG_VALTOZASLISTA_DE7_israel_v1_0_to_v1_1_EN_HU.md. A v1.1 → v1.2 megfeleltetést a CHANGELOG_VALTOZASLISTA_DE7_israel_v1_1_to_v1_2_EN_HU.md tartalmazza.
- A v1.0 kritériumainak előrögzítése: az előrögzítési napló időbélyege 2026-12-31T19:23:19+01:00, 101 másodperccel korábbi, mint a kritériumfájl fixed_at mezője, 2026-12-31T19:25:00+01:00; ez a metaadat-eltérés magyarázat nélküli. Az időbeli előrögzítés szerzői nyilatkozat.

## Fájllista
- README_EN.md, README_HU.md: ez a leírás angolul és magyarul
- CHANGELOG_VALTOZASLISTA_DE7_israel_v1_0_to_v1_1_EN_HU.md: a v1.0 → v1.1 változások (változatlan)
- CHANGELOG_VALTOZASLISTA_DE7_israel_v1_1_to_v1_2_EN_HU.md: a v1.1 → v1.2 változások
- SHA256SUMS_DE7_israel_v1_2: a csomag minden más fájljának SHA-256 kivonata
- TAL_R02a_DE7_Israel_Illesztes_v1_2_EN.pdf, TAL_R02a_DE7_Israel_Illesztes_v1_2_HU.pdf: technikai jegyzet
- inputs/acceptance_criteria_v1_0.json: elfogadási kritériumok (a v1.0-hoz képest változatlan)
- inputs/acceptance_criteria_prefix_log.txt: a v1.0 kritériumfájl SHA-256 naplója (változatlan)
- inputs/acceptance_criteria_v1_2_verifier.json: a v1.2 összevetési tűrései, hatóköre és kilépési kódjai
- inputs/acceptance_criteria_v1_2_verifier_prefix_log.txt: a v1.2 összevetési kritériumok SHA-256 naplója
- inputs/m5d_reference_star_v1_1.json: referenciacsillag-bemenet (örökölt G03)
- results/de7_israel_illesztes.json: számított eredmények (tárolt referencia)
- scripts/compute.py, scripts/verify_results.py, scripts/run_all.py: számítás, ellenőrző, végponttól végpontig futtató
- scripts/result_compare.py: a v1.2 egzakt és toleranciás összevetése
- scripts/env_versions.py: kiírja a Python, NumPy, SymPy és mpmath verzióját
- scripts/israel_level1.py, scripts/israel_level2.py, scripts/surface_fields.py, scripts/jets5.py, scripts/symbolic_israel.py: pontos racionális és szimbolikus számítás
- scripts/numeric_crosscheck.py, scripts/numeric_negative.py: külön numerikus útvonal és futó numerikus negatív kontrollok
