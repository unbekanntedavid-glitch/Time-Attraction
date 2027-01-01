© 2026 David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · License / Licenc: CC BY-NC 4.0 International — Commercial use only with the author's permission / Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

# ERRATUM v1.3.2 — Run documentation / Futtatási dokumentáció (EN / HU)

David Szabolcsi (ORCID: 0009-0005-6300-074X) · 2027-01-01

## English

v1.3.2 is a new, separate documentation-only corrected copy of v1.3.1. The delivered v1.3.1, published on Zenodo as `10.5281/zenodo.25875846` (Zenodo version v62; ZIP SHA-256 `5078a47e57417caa8dfb21a834886a0a045fa407c6db9dbd0b0877fad62daad7`), stays unchanged. The owner accepted DE7-C01, DE7-C02 and DE7-C03 in v1.3.1; `ERRATUM_v1_3_1_EN_HU.md` and `results/claim_scope_v1_3_1.json` are retained unchanged.

**Issue.** The frozen `scripts/verify_results.py`, line 23, contains `MANIFEST_NAME = "SHA256SUMS_DE7_felulet_variacio_v1_3"`. That file is absent from the v1.3.1 ZIP. The v1.3.1 README sections "Running from a Clean Extraction" and „Futtatás tiszta kibontásból” therefore wrongly implied that the v1.3 run and exit code 2 apply to the corrected copy. From a static reading of the code, if the imports succeed, the runner would return 1 on the missing-manifest branch (lines 63–66 and 117–120), and `scripts/run_all.py` would forward that code. This was not tested by running the code.

**Correction.** The frozen runner retains the v1.3 manifest filename. The v1.3.x documentation-only copies (v1.3.1, v1.3.2) do not contain that historical manifest, so the unchanged runner is not directly replayable here; if its imports succeed, its manifest check would return exit code 1 before recomputation. The v1.3 run command and expected exit code 2 refer to the original v1.3 package. Check the integrity of this corrected copy with `sha256sum -c SHA256SUMS_DE7_felulet_variacio_v1_3_2`.

The owner's text was adapted only for the version and the manifest name: it now refers to the v1.3.x documentation-only copies (v1.3.1, v1.3.2), with the necessary plural agreement, and the integrity command names `SHA256SUMS_DE7_felulet_variacio_v1_3_2`.

**Changes v1.3.1 → v1.3.2.** The run command and exit-code expectations in `README_EN.md` and `README_HU.md` are scoped to the historical original v1.3 package only, including the corresponding statements in their inherited-G03 and run-log paragraphs. The same scope is added to `env_runs/README_EN_HU.md`, both PDFs and the standalone metadata. The retained v1.3.1 erratum states only that v1.3.1 was not re-executed; where any retained earlier text describes running the code, this v1.3.2 erratum governs. Added this erratum and a v1.3.2 CHANGELOG section. The v1.3.1 PDFs and manifest are replaced by the v1.3.2 PDFs and the v1.3.2 manifest.

No code change, no copying back of the old manifest, no bypass and no re-run. Scripts, inputs and stored results are byte-identical to v1.3 and v1.3.1 by SHA-256. The earlier run logs remain bound to the original v1.3 ZIP SHA-256 `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8` and are evidence for v1.3 only. No scientific statement or physical branch decision changes.

## Magyar

A v1.3.2 a v1.3.1 új, elkülönített, kizárólag dokumentációs javított példánya. Az átadott v1.3.1, amely a Zenodón `10.5281/zenodo.25875846` azonosítóval jelent meg (Zenodo-verzió: v62; ZIP SHA-256 `5078a47e57417caa8dfb21a834886a0a045fa407c6db9dbd0b0877fad62daad7`), változatlan marad. A szerző a v1.3.1-ben elfogadta a DE7-C01, DE7-C02 és DE7-C03 javításokat; az `ERRATUM_v1_3_1_EN_HU.md` és a `results/claim_scope_v1_3_1.json` változatlanul megmarad.

**A hiba.** A befagyasztott `scripts/verify_results.py` 23. sora a `MANIFEST_NAME = "SHA256SUMS_DE7_felulet_variacio_v1_3"` értéket tartalmazza. Ez a fájl nincs meg a v1.3.1 ZIP-ben. A v1.3.1 README-k "Running from a Clean Extraction" és „Futtatás tiszta kibontásból” szakaszai ezért tévesen azt sugallták, hogy a v1.3 futtatása és a 2-es kilépési kód a javított példányra is érvényes. A kód statikus olvasata szerint sikeres importok esetén a futtató a hiányzó manifest ágán (63–66. és 117–120. sor) 1-es kóddal térne vissza, és a `scripts/run_all.py` ezt a kódot adná tovább. Ezt a kód futtatásával nem teszteltük.

**Javítás.** A befagyasztott futtató a v1.3 manifestnevét tartja meg. A kizárólag dokumentációs v1.3.x példányok (v1.3.1, v1.3.2) nem tartalmazzák ezt a történeti manifestet, ezért a változatlan futtató itt nem futtatható közvetlenül újra; sikeres importok esetén a manifestellenőrzés az újraszámítás előtt 1-es kilépési kóddal állna meg. A v1.3 futtatási parancsa és várt 2-es kilépési kódja az eredeti v1.3 csomagra vonatkozik. E javított példány integritása a `sha256sum -c SHA256SUMS_DE7_felulet_variacio_v1_3_2` paranccsal ellenőrizhető.

A szerző szövege kizárólag a verzió és a manifestnév tekintetében módosult: most a kizárólag dokumentációs v1.3.x példányokra (v1.3.1, v1.3.2) hivatkozik, a szükséges többes számú egyeztetéssel, és az integritásellenőrző parancs a `SHA256SUMS_DE7_felulet_variacio_v1_3_2` manifestet nevezi meg.

**Változások v1.3.1 → v1.3.2.** A `README_EN.md` és a `README_HU.md` futtatási parancsa és kilépésikód-elvárásai kizárólag a történeti, eredeti v1.3 csomagra vonatkoznak, beleértve az örökölt G03-ról és a futásnaplókról szóló bekezdések megfelelő állításait is. Ugyanez a hatókör bekerült az `env_runs/README_EN_HU.md` fájlba, mindkét PDF-be és a különálló metaadatokba. A megtartott v1.3.1 erratum csak azt állítja, hogy a v1.3.1 nem futott újra; ahol egy megtartott korábbi szöveg a kód futtatását írja le, ez a v1.3.2 erratum az irányadó. Új ez az erratum és egy v1.3.2 CHANGELOG-szakasz. A v1.3.1 PDF-ek és manifest helyére a v1.3.2 PDF-ek és a v1.3.2 manifest kerültek.

Nincs kódmódosítás, a régi manifest nem került vissza, nincs megkerülés és nincs újrafuttatás. A szkriptek, inputok és tárolt eredmények SHA-256 szerint bájtra azonosak a v1.3-mal és a v1.3.1-gyel. A korábbi futásnaplók az eredeti v1.3 ZIP SHA-256 értékéhez (`bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8`) kötöttek maradnak, és kizárólag a v1.3 bizonyítékai. Egyetlen tudományos állítás és fizikai ágválasztás sem változik.
