# TAL R02a DE7: lineáris ell=2 térfogati tagok, éternormálás és peremtesztek a KA-2 mindkét szintjén (v1.1)

- Egyedüli szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- Verzió / dátum: v1.1 / 2026-12-31
- Típus: Jelentés / Technikai jegyzet (nem lektorált)
- Állapot: a szerző auditjára vár
- Licenc (a ZIP-en belül, a PDF-ekben és a README-kben): © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
- MI-közreműködés: a kód, az ellenőrzések és a dokumentáció mesterséges intelligencia (Grok Bot) segítségével készült. Az MI nem szerző és nem lektor.

## Tartalom

Ez a technikai jegyzet a DE7 v1.1 könyvelését kiterjeszti a lineáris ell=2 metrikus perturbációkra a térfogati tagokban, O(v^6, eps2^1) rendig. Általános stacionárius metrikára az Einstein-Hilbert-sűrűség egy térbeli görbületi tagra, egy divergenciára és egy eltolástól függő tagra bomlik. Az eltolástól függő tag lineáris ell=2 együtthatója 3*H0-H2 értékétől függ; K_RW megmarad az eltolástól független sűrűségben. Az integrált v^6 eps2 hozzájárulás 6*N^3*(3*H0-H2)*(A3')^2/(35*L).

A konzisztens KA-2 1. szintű időtranszformáció a vizsgált pontokban megőrzi az Einstein-Hilbert-sűrűséget, a négy éterinvariánst és a Gibbons-Hawking-York-sűrűséget. A transzformáció négyzetes tagjait elhagyó naiv metrika nem nulla maradékokat eredményez. Ezzel párhuzamosan a KA-2 2. szint független tesztvariációit a variációs paraméter második rendjéig számítjuk ki; egy külön numerikus számítás visszaadja ezeket az együtthatókat.

Levezetjük az éternormálás nyolcadik rendű együtthatóját a tényleges radiális és szögkomponensekre, a normálási maradék korlátjával együtt. A 60 számjegyű peremteszt minden szögkomponenst megtart, és hosszúság dimenziójú profilokat használ. Mind a 236 belső ellenőrzés sikeres.

Az 1.1 verzió a v1.0 (10.5281/zenodo.25699893) különálló javított példánya, a szerző 2026-12-31-i célzott auditjának 4.1 és 4.2 szakasza alapján. A 2. szint numerikus keresztellenőrzése most a maximumképzés előtt elutasítja a nem véges rács-, Fourier- és egyedi hibaértékeket; ehhez kilenc további negatív kontroll visz be értékeket a futó numerikus útvonalba. A 3. szakasz most az egész r–θ kétforma-komponens megőrzését mondja ki. A numerikus eredmények változatlanok. A σ_A^(3) nyitott marad.

A profilok előírt tesztmezők, nem a csillag téregyenleteinek megoldásai. Ez belső kontroll, nem külső független validáció. A DE6 és a DE7 részben elvégzett és nem lezárt. A G03 változatlanul FAIL. Nincs ágválasztás vagy rangsorolás.

Ez külön csomag. A korábban átadott DE7 v1.1 csomag változatlan. A D1-D8, KA-1 és KA-2 szerzői döntések a szerzőnél maradnak; nincs új D-szám.

## Fájlok

- `TAL_R02a_DE7_l2_Bulk_v1_1_EN.pdf` és `TAL_R02a_DE7_l2_Bulk_v1_1_HU.pdf`: egymásnak megfelelő angol és magyar jegyzet.
- `CHANGELOG_VALTOZASLISTA_DE7_l2_bulk_v1_0_to_v1_1_EN_HU.md`: a v1.0 és a v1.1 közötti változások angolul és magyarul.
- `README_EN.md`, `README_HU.md`, `LICENSE_CC_BY_NC_4_0.txt`, `requirements.txt`.
- `scripts/run_all.py`: elindítja az alábbi ellenőrzést.
- `scripts/compute.py`: újraszámítja a `results/de7_l2_bulk.json` fájlt.
- `scripts/level2_numeric_negative.py`: kilenc negatív kontroll, amely nem véges vagy túlcsorduló értékeket visz be a 2. szint futó numerikus keresztellenőrzésébe.
- További `scripts/*.py`: szimbolikus, pontos sorfejtéses és numerikus számítások, valamint az ellenőrző.
- `inputs/m5d_reference_star_v1_1.json`: tárolt referenciatömeg, sugár és örökölt G03-értékek.
- `inputs/de7_v1_1_reference.py`: a korábbi DE7-kód változatlan másolata, a gömbi regresszióhoz.
- `inputs/tal_sgr_bvp_core.py`: a korábbi kód opcionális függvényei által importált megoldó; a jelenlegi számítás nem futtatja a csillagmegoldót.
- `results/de7_l2_bulk.json`: pontos és numerikus eredmények.
- `SHA256SUMS_DE7_l2_bulk_v1_1`: az archívum minden más fájljának SHA-256 értéke.

A CC BY-NC 4.0 licenc a ZIP-en belül van. A külön Zenodo/Academia metaadatfájl a ZIP-en kívül található.

## Újrafuttatás

Python 3.13 alatt tesztelve. Nyiss meg egy terminált a kicsomagolt mappában, és futtasd:

```bash
python3 -m pip install -r requirements.txt
python3 scripts/run_all.py
```

Az ellenőrző ideiglenes könyvtárban mindent újraszámít, és kilenc negatív kontrollt futtat a tárolt adatokon, továbbá kilenc negatív kontrollt a futó numerikus keresztellenőrzésen. A csomagot nem módosítja. A futás körülbelül egy-két perc, és legfeljebb hat munkafolyamatot használ.

Kilépési kódok:
- `0`: minden ellenőrzés sikeres, és a G03 is sikeres.
- `2`: minden új ellenőrzés sikeres, az örökölt G03 változatlanul FAIL (ez a várt eredmény).
- `1`: hiba vagy sikertelen új ellenőrzés.

A tárolt eredmény újragenerálásához futtasd: `python3 scripts/compute.py`. Ez felülírja a `results/de7_l2_bulk.json` fájlt. Ha az eredmény megváltozik, a manifesztet is újra kell készíteni.

A G03 változatlanul FAIL: az örökölt defektus 6.336401e-4 > 1e-8, öt SLy4 állapotegyenleti töréspont. A SHA-256 a fájlok azonosságát igazolja, nem a tudományos helyességet.
