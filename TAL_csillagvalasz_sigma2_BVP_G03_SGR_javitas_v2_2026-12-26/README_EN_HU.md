# TAL Csillagválasz — Többcsillagos SGR v3 (R1–R3) + SG01–SG06 Javítókör / TAL Stellar Response — Multi-Star SGR v3 (R1–R3) + SG01–SG06 Revision

**Szerző / Author:** Szabolcsi Dávid / David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Dátum / Date:** 2026-12-26  
**Licenc / License:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével / Commercial use only with the author's permission.

> **Elkülönített javított példány / Separate revised copy:** Ez az archívum az összes korábbi átadott csomag (2026-12-25 alap- és SG-archívum, SGR v1–v3 egycsillagos benchmarkok) változatlan megőrzése mellett készült új, elkülönített többcsillagos csomag. Az elfogadott SGR v3 javításokat (R1–R3 + SGR01–SGR04) vezeti át a többcsillagos SG01–SG06 rács minden csillagára, a szigorú parser/ledger-védelmek és a G03 kapuk megőrzésével. / This archive is a separate multi-star revised copy prepared while leaving all previously delivered packages untouched, porting the accepted SGR v3 fixes (R1–R3 + SGR01–SGR04) across every star in the SG01–SG06 grid while preserving the strict parser/ledger checks and G03 gates.

---

## Fájlok az archívumban / Files Inside This ZIP
- `derive_and_verify_sigma2_bvp_g03.py` — Önálló szimbolikus + numerikus többcsillagos megoldó és ellenőrző szkript (SG01–SG06 + SGR v3 R1–R3, 13/13 egzakt racionális SGR szimbolikus ellenőrzés, 8 fő csillag, 24/24 G03, 34/34 SGR v3 benchmark, 32/32 többcsillagos SGR rács, 23/23 beépített negatív kontroll). / Standalone symbolic + numerical multi-star solver & verification script.
- `run_combined_mutations.py` — 17 izolált scratch-mutációt (M1–M10 az SG01–SG06 körből + A1–A7 az SGR v3 körből) előre elhelyezett sikeres JSON mellett futtató ellenőrző szkript. / Combined 17-case isolated scratch-mutation runner (M1–M10 + A1–A7).
- `tal_sigma2_bvp_g03_sgr_results.json` — Gépi eredményfájl (`all_passed: true`, 5/5 kapu, 24/24 G03, 34/34 SGR benchmark, 32/32 SGR rács, 23/23 negatív kontroll, csillagonkénti előjeles szektorbontás és algebrai + FD4 $K$-maradékok). / Machine-readable results JSON.
- `SGR_COMBINED_MUTATION_LOG_2026-12-26.txt` — A 17/17 kombinált mutációs futtatás naplója (beleértve az A6 produkciós $C_{h2}$-adatfolyam ellenőrzését). / Log of the 17/17 combined mutation run.
- `build_pdfs.py` — Kétnyelvű Markdown + XeLaTeX PDF-generáló szkript (relatív útvonalakkal). / Bilingual Markdown + XeLaTeX PDF builder (relative paths only).
- `TAL_CSILLAGVALASZ_SIGMA2_BVP_G03_SGR_JAVITAS_2026-12-26_HU.md` & `.pdf` — Magyar nyelvű leírás és PDF (CC BY-NC 4.0 az 1. oldalon, minden láblécben és a záródobozban).
- `TAL_STELLAR_RESPONSE_SIGMA2_BVP_G03_SGR_JAVITAS_2026-12-26_EN.md` & `.pdf` — English technical note and PDF (CC BY-NC 4.0 on page 1, every running footer, and closing box).
- `SGR_JAVITAS_VALTOZASJEGYZEK_2026-12-26_HU_EN.md` — Tételes kétnyelvű változásjegyzék (SG → SGR v3 többcsillagos átvezetés). / Itemized bilingual revision summary.
- `SHA256SUMS` — SHA-256 ellenőrző összegek az archívum minden fájljára. / SHA-256 checksums for every file in the archive.

---

## Reprodukálási parancsok / Reproduction Commands
```bash
sha256sum -c SHA256SUMS
python3 derive_and_verify_sigma2_bvp_g03.py
python3 run_combined_mutations.py
python3 build_pdfs.py
```

**Követelmények / Requirements:** Python 3.11+, `numpy`, `scipy`, `sympy` (a PDF-újrafordításhoz `pandoc` és `xelatex`).
