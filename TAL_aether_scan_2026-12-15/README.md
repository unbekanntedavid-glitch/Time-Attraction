# Einstein-aether parameter scan of alpha2-hat, edition 2 — 2026-12-15 / Az alpha2-kalap Einstein-éter paraméterscanje, 2. kiadás

Published on Zenodo / Közzétéve a Zenodón: [10.5281/zenodo.25240718](https://doi.org/10.5281/zenodo.25240718) · TAL concept DOI / TAL koncepció-DOI: [10.5281/zenodo.23680546](https://doi.org/10.5281/zenodo.23680546)

This folder holds the published Zenodo archive unpacked, with the unchanged archive kept under [zenodo_deposit/](zenodo_deposit/TAL_aether_scan_2026-12-15_v2_EN_HU.zip) (3133733 bytes, SHA-256 `ba32658bede7fcb9232fe9ad512a19fda35b3b3ff84b06e64ce959de61a838d1`). The package description is in [README_EN_HU.txt](README_EN_HU.txt); the reports are [tal_aether_scan_EN.pdf](tal_aether_scan_EN.pdf) and [tal_aether_scan_HU.pdf](tal_aether_scan_HU.pdf). `ZENODO_ACADEMIA_METADATA_EN_HU.txt` is kept beside the ZIP by the author and is not placed in this folder.

The ZIP inner folder is `TAL_aether_scan_2026-12-15`. No folder of that name was already in the repository, so this tree keeps that name. The deposit file name carries edition 2 (`v2`).

**English.** Scan of the observationally allowed Einstein-aether coefficients (c13 = 0; free c1, c14, c2) with the TAL scalar coupling fixed at x = 3.73965680325e-6. It computes the Route 2 strong-field spin-precession parameter alpha2-hat of slowly rotating neutron stars and sets it against the solitary-pulsar limits of Shao et al. 2013 (B1937+21, J1744-1134). Edition 2 adds the fixed O(Omega^4) code `scripts/o4_route3.py` and reruns the O(Omega^4) numbers with it. The v3 code (DOI [10.5281/zenodo.25229897](https://doi.org/10.5281/zenodo.25229897)) is used read-only.

**Magyar.** A megfigyelésekkel megengedett Einstein-éter együtthatók pásztázása (c13 = 0; szabad c1, c14, c2), rögzített TAL skalárcsatolással, x = 3,73965680325e-6. A lassan forgó neutroncsillagok Route 2 erős terű spinprecessziós paraméterét, alpha2-kalapot számolja, és a Shao et al. 2013 magányos pulzáros korlátokkal veti össze (B1937+21, J1744-1134). A 2. kiadás a javított O(Omega^4) kódot (`scripts/o4_route3.py`) adja hozzá, és az O(Omega^4) számokat ezzel futtatja újra. A v3 kódot (DOI [10.5281/zenodo.25229897](https://doi.org/10.5281/zenodo.25229897)) csak olvassa.

**Repository note.** This commit adds [`inputs/summary_mine.json`](inputs/summary_mine.json) and points `uncertainty.py`, `o4_aeonly_xcheck3.py`, `make_readme.py`, and `build_docs.py` at that file with a path relative to each script. The published Zenodo v2 archive lacked this input, and those scripts used an absolute path. The deposit ZIP is unchanged. `SHA256SUMS` lists the new file and the updated hashes of those four scripts. A corrected scan v3 will follow. This commit also adds [`inputs/ind_route2_SLy_1.40_new.json`](inputs/ind_route2_SLy_1.40_new.json), and `uncertainty.py` reads it through a path relative to the script. The published archive lacked that input too. The deposit ZIP is unchanged.

**Tárolói jegyzet.** Ez a commit az [`inputs/summary_mine.json`](inputs/summary_mine.json) bemenetet adja hozzá, és az `uncertainty.py`, `o4_aeonly_xcheck3.py`, `make_readme.py` és `build_docs.py` szkripteket ehhez a fájlhoz köti, a szkripthez képest relatív úttal. A közzétett Zenodo v2 archívumból ez a bemenet hiányzott, és a szkriptek abszolút utat használtak. A letéti ZIP változatlan. A `SHA256SUMS` felsorolja az új fájlt és a négy szkript frissített kivonatát. Javított scan v3 követi. Ez a commit az [`inputs/ind_route2_SLy_1.40_new.json`](inputs/ind_route2_SLy_1.40_new.json) bemenetet is hozzáadja, és az `uncertainty.py` a szkripthez képest relatív úton olvassa. A közzétett archívumból ez a bemenet is hiányzott. A letéti ZIP változatlan.

Verification / Ellenőrzés: `sha256sum -c SHA256SUMS`.

Author / Szerző: David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
