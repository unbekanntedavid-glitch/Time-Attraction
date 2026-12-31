# TAL R02a DE7: kombinált KA-2 2. szint x eps2 térfogati és GHY-könyvelés, valamint 1. szintű O(v^6, eps2^2) kiterjesztés (v1.0)

- Egyedüli szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- Verzió / dátum: v1.0 / 2026-12-31
- Típus: Jelentés / Technikai jegyzet (nem lektorált)
- Állapot: a szerző auditjára vár
- Licenc (a ZIP-en belül, a PDF-ekben, a README-kben és a LICENSE fájlban): © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
- MI-közreműködés: a kód, az ellenőrzések és a dokumentáció mesterséges intelligencia (Grok Bot) segítségével készült. Az MI nem szerző és nem lektor.

## Tartalom

Ez a különálló csomag a TAL R02a DE7 lineáris ell=2 térfogati v1.1 csomagot (10.5281/zenodo.25841114) két párhuzamos irányban terjeszti ki, fizikai ágválasztás vagy rangsorolás nélkül:
1. KA-2 2. szintű térfogati (EH + négy éterinvariáns) és GHY-válaszok eps2 != 0 (ell=2, H0, H2, K_RW) háttéren, O(v^6, s^2, eps2^1)-ig.
2. KA-2 1. szintű térfogati és GHY-könyvelés eps2-ben másodrendig, O(v^6, eps2^2)-ig, mind a konzisztens koordináta-transzformációra, mind a naiv O(v^3) csonkításra.

Minden megtartott v^n eps2^m és v^n eps2^m s^k együttható külön, pontos racionális aritmetikával tárolt. A kvadratikus együtthatók (s^2, eps2^2) Taylor-együtthatók c (második parciális derivált = 2c). Az éter egységnormáját közvetlenül a kombinált metrikán, minden kereszttaggal együtt oldjuk meg. A két kötelező redukció pontosan fennáll (s=0 visszaadja a v1.1 1. szintjét; eps2=0 visszaadja a v1.1 gömbi 2. szintjét), és megjegyezzük, hogy ezek szükséges határérték-ellenőrzések, önmagukban nem igazolják a vegyes tagokat. Ugyanazon kombinált (s, eps2) mezőkonfiguráció eredeti és konzisztensen transzformált leírása pontosan egyezik; a háttérhez mért nem nulla 2. szintű válasz nem kovarianciasértés.

Mindkét D4-konvenció külön, választás nélkül szerepel: a csupasz GHY D4-független; Ref-kov alatt szemléltető 3D-kovariáns diagnosztikaként K0_diag = sqrt(2*R3[gamma]) szerepel (a kanonikus Ref-K0 nyitott); Ref-Mink alatt a gömbi K0=2/r eps2=0, s=0 mellett érvényes, míg eps2!=0 esetén a nem nulla Gauss-akadály tenzorkomponensét közöljük, és nem gyártunk ott Minkowski-kivont értéket.

Az elfogadási feltételek előre rögzítettek az `inputs/acceptance_criteria_v1_0.json` fájlban (2026-12-31T18:30:00+01:00). Négy külön numerikus kinyerési beállítás (float64 A alap, B nagyobb mintaszám, C eltolt kontúrsugarak, D 40 jegyes mpmath DFT) közli az abszolút és skálázott eltéréseket, minden maximumképzés előtti végességi ellenőrzéssel. A részfeladat mind a 526/526 ellenőrzése sikeres; mind a 20/20 negatív kontroll (10 tároltadat + 10 futó numerikus NaN/Inf/túlcsordulás) kimutatva.

A profilok előírt off-shell tesztmezők, nem a csillag téregyenleteinek megoldásai. Ezek belső kontrollok, nem külső független validációk. A DE6 és a DE7 részben elvégzett és nem lezárt; a sigma_A^(3) nyitott marad; az örökölt G03 változatlanul FAIL. Nincs ágválasztás, rangsorolás vagy új D-szám. A korábbi v1.0 és v1.1 csomagok változatlanok.

## Fájlok

- `TAL_R02a_DE7_Kombinalt_l2_eps2_v1_0_EN.pdf` és `TAL_R02a_DE7_Kombinalt_l2_eps2_v1_0_HU.pdf`: egymásnak megfelelő angol és magyar technikai jegyzet.
- `README_EN.md`, `README_HU.md`, `LICENSE_CC_BY_NC_4_0.txt`, `requirements.txt`.
- `inputs/acceptance_criteria_v1_0.json`: előre rögzített elfogadási határértékek és beállítások.
- `inputs/m5d_reference_star_v1_1.json`: örökölt G03 referenciaadatok (változatlan).
- `inputs/de7_l2_bulk_v1_1_reference.json`: a v1.1 tárolt eredményének változatlan másolata a redukciós ellenőrzésekhez.
- `scripts/run_all.py`: futtatja az ellenőrzőt és mind a 20 negatív kontrollt.
- `scripts/compute.py`: újraszámítja a `results/de7_kombinalt_l2_eps2.json` fájlt.
- `scripts/jets5.py`, `scripts/fields.py`, `scripts/symbolic_eps2.py`, `scripts/level1_eps2.py`, `scripts/level2_combined.py`, `scripts/numeric_crosscheck.py`, `scripts/numeric_negative.py`, `scripts/verify_results.py`.
- `results/de7_kombinalt_l2_eps2.json`: pontos és numerikus eredmények.
- `SHA256SUMS_DE7_kombinalt_v1_0`: az archívum minden más fájljának SHA-256 értéke.

A CC BY-NC 4.0 licenc a ZIP-en belül van (a PDF-ekben, a README-kben és a LICENSE fájlban). Kizárólag a külön Zenodo/Academia metaadatfájl található a ZIP-en kívül.

## Újrafuttatás

Python 3.13 alatt tesztelve. Nyiss meg egy terminált a kicsomagolt mappában, és futtasd:

```bash
python3 -m pip install -r requirements.txt
python3 scripts/run_all.py
```

Az ellenőrző ideiglenes könyvtárban mindent újraszámít, és 20 negatív kontrollt futtat a csomag módosítása nélkül. A futás körülbelül két-három perc.

Kilépési kódok:
- `0`: a részfeladat minden ellenőrzése és az örökölt G03 is sikeres.
- `2`: a részfeladat minden ellenőrzése sikeres, az örökölt G03 változatlanul FAIL (ez a várt eredmény).
- `1`: hiba vagy sikertelen ellenőrzés.

Az örökölt G03 változatlanul FAIL: céllövési ODE-defektus 6.336401e-4 > 1e-8, öt SLy4 állapotegyenleti töréspont. A SHA-256 a fájlok azonosságát igazolja, nem a tudományos helyességet.
