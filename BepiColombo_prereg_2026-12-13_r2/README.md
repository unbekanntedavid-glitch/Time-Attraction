# Pre-registered prediction of the PPN parameter gamma for BepiColombo MORE: the long-range TAL H-noV branch (revision r2)

Author: David Szabolcsi (ORCID [0009-0005-6300-074X](https://orcid.org/0009-0005-6300-074X)) · License: CC BY-NC 4.0 · Publication date: 2026-12-13.

Zenodo DOI: [10.5281/zenodo.25153737](https://doi.org/10.5281/zenodo.25153737)  
Concept DOI of this Zenodo record: [10.5281/zenodo.25153736](https://doi.org/10.5281/zenodo.25153736). This is not the series concept DOI [10.5281/zenodo.22983681](https://doi.org/10.5281/zenodo.22983681) used by the earlier folders.

Numerical cross-checks with Academia Co-scientist (AI-assisted); not peer review.

## English

Revision r2 of the pre-registration of the PPN parameter gamma predicted by the long-range H-noV branch of the Time Attraction Law for the BepiColombo Mercury Orbiter Radio-science Experiment (MORE). r2 replaces the conditional Brans-Dicke placeholder of r1 (1 - gamma <= 7.14e-06, from PSR J0337+1715) with joint bounds from 6 published pulsar systems and 6 equations of state (Step A, same date): standard 1 - gamma <= 7.48e-06 (6.88e-06 without H4) and conservative 1 - gamma <= 1.28e-05. The unconditional Cassini cap is 1 - gamma <= 2.5e-05. No present detection is claimed; the MORE sigma_gamma values are published simulations.

Step A cross-reference: the six-pulsar bound table and the numbers read by r2 are in `inputs/` (`pulsar_bounds_summary.csv`, `tal_pulsar_numbers.json`, `INPUT_SOURCES.txt`). The Step A package itself is not part of this folder.

Files:

| file | role |
|---|---|
| `prereg_BepiColombo_r2_EN.pdf`, `prereg_BepiColombo_r2_HU.pdf` | English and Hungarian pre-registration (3 pages each), with `.tex` sources |
| `bepicolombo_prereg_r2.py`, `bepicolombo_prereg_r2_numbers.json` | computation and its numbers |
| `build_texts_r2.py`, `build_docs_r2.py` | text and document builders |
| `fig_bepicolombo_prereg_r2.png` | summary figure |
| `inputs/` | Step A inputs |
| `README_EN.md`, `README_HU.md`, `ZENODO_ACADEMIA_METADATA_EN_HU.txt`, `LICENSE_NOTICE.txt` | package documentation, deposit metadata text, license |
| `zenodo_deposit/TAL_BepiColombo_prereg_2026-12-13_r2_EN_HU.zip` | the archive exactly as deposited on Zenodo (1391983 bytes, MD5 `0da992a4ef1cfdc8873437dbc2935c62`, SHA-256 `1d0568efd60f8026953be45db611307f307ef1b4985dfc092469eaaa2a6db06d`) |
| `SHA256SUMS` | checksums of the unpacked files |

Note on the archive: the deposited zip holds the same files as the unpacked folder, byte-identical, except that it does not contain `ZENODO_ACADEMIA_METADATA_EN_HU.txt`. The unpacked folder keeps that file, so `SHA256SUMS` lists it. The inner `README_EN.md` and `README_HU.md` still say that nothing has been uploaded; they are kept unchanged because their hashes are in `SHA256SUMS`. This README records the deposit.

Verification: `cd BepiColombo_prereg_2026-12-13_r2 && sha256sum -c SHA256SUMS` and `python3 bepicolombo_prereg_r2.py --check`.

## Magyar

A BepiColombo MORE (Mercury Orbiter Radio-science Experiment) PPN gamma-paraméterére vonatkozó előregisztráció r2 változata az Idővonzás törvény hosszú hatótávú H-noV ágán. Az r2 az r1 feltételes Brans–Dicke helyettesítő értékét (1 − gamma ≤ 7,14e-06, PSR J0337+1715) 6 publikált pulzárrendszerből és 6 állapotegyenletből levezetett közös korlátokra cseréli (A lépés, azonos dátum): standard 1 − gamma ≤ 7,48e-06 (H4 nélkül 6,88e-06), konzervatív 1 − gamma ≤ 1,28e-05. A feltétel nélküli Cassini-korlát 1 − gamma ≤ 2,5e-05. Jelenlegi észlelést nem állítunk; a MORE sigma_gamma értékei publikált szimulációk.

Az A lépésre való hivatkozás: a hatpulzáros korlát-táblázat és az r2 által beolvasott számok az `inputs/` mappában vannak. Maga az A lépés csomagja nem része ennek a mappának.

A Zenodóra feltöltött zip bájtra azonos a kicsomagolt mappa fájljaival, kivéve, hogy a `ZENODO_ACADEMIA_METADATA_EN_HU.txt` nincs benne. A belső `README_EN.md` és `README_HU.md` még azt írja, hogy semmi nem lett feltöltve; ezek változatlanok maradnak, mert hash-ük szerepel a `SHA256SUMS` fájlban. Ez a README rögzíti a feltöltést.

Ellenőrzés: `cd BepiColombo_prereg_2026-12-13_r2 && sha256sum -c SHA256SUMS`.
