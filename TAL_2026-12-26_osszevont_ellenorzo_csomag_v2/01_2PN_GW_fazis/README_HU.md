# 2PN gravitációshullám-inspiral fázis levezetése a közös tömegtelen TAL + c_13 = 0 Einstein–éter modellben

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  
**Dátum:** 2026. december 26.  
**Licenc:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## Tudományos összefoglaló

Egzakt racionális SymPy-levezetés (nulla `Float` atom minden szimbolikus kifejezésben) a körpályás kettős rendszerek 2PN rendű dinamikájára és stacionárius fázis közelítésű (SPA) Fourier gravitációshullám-fázisára a közös tömegtelen Brown/diszformális Idővonzás Törvénye (TAL) + `c_13 = 0` Einstein–éter (`m_phi = 0`, `G_Cav = 1`) modellben:

1. **Konzervatív 2PN energia (`derive_and_verify_tal_2pn_eih.py`):** 47/47 egzakt racionális szimbolikus kapu, 8/8 izolált mutáció (`T01`–`T08`). Igazolja az Euler–Lagrange Ostrogradsky-redukció és a kontakttranszformált kanonikus Hamilton-függvény + Kettős Mechanika Első Törvénye közötti egyezést, a GR / ST / tiszta EA / 1PN határeseteket, valamint a harmadrendű csillagérzékenységek (`T07`) és a nemlineáris 2PN éter-térfogati Fokker-integrálok (`T08`) szerinti egzakt parciális deriváltakat.
2. **0PN–1PN nem-dipólus sugárzási áram (`derive_and_verify_tal_nondipole_flux.py`):** 57/57 egzakt racionális szimbolikus kapu, 10/10 izolált mutáció (`R01`–`R10`). Igazolja a 3D multipólus-összegzés és a Fourier-harmonikus kifejtés egyezését, az `f_0^TAL`, `hat_f_2^TAL` és a 2PN pályaredukciós `Delta_hat_f_4_orb^TAL` együtthatókat, a lezáratlan 1PN/2PN hullámzónás blokkok (`R08`–`R10`) explicit paraméterezésével.
3. **2PN dipólus sugárzási szektor (`derive_and_verify_tal_dipole_d4.py`):** 71/71 egzakt racionális szimbolikus kapu, 9/9 izolált mutáció (`D01`–`D10`). Levezeti a `d_2^TAL`, `d_{4,tot}^TAL = d_{4,pure}^TAL + Delta_d4_qd` (kettős számolás nélkül az `f_0^TAL(q_bar)` taggal), az 1.5PN `d_5^TAL` faroktag és a regularizált 2PN `d_6^TAL` dipólus együtthatót, a nyitott 1PN/2PN EA és diszformális dipólus-blokkok (`D09`–`D10`) explicit kezelésével.
4. **Egységes 2PN SPA fázisösszeállítás (`derive_and_verify_tal_2pn_spa_phase.py`):** 43/43 egzakt racionális szimbolikus kapu, 10/10 izolált mutáció (`P01`–`P10`). Igazolja az A-út és B-út SPA-integrálás egyezését QD és DD tartományban, az `(M_c, nu)` paraméter-abszorpciót, az egzakt racionális `J_{4/2}(nu) = (16287 + 25914*nu)/1848` Jacobi-arányt, a nyitott paraméter-érzékenységeket és a zárt szektorra feltételes LVK-sávbeli (`20 Hz -> f_ISCO`) fáziseltolódásokat az elfogadott SGR v3 v2 benchmark csillagokon (`https://doi.org/10.5281/zenodo.25645001`, Concept DOI `https://doi.org/10.5281/zenodo.22983681`).

**Módszertani megjegyzés:** A kétutas szimbolikus egyezés mind a négy modulban erős belső dinamikai és algebrai konzisztencia-próba, nem független 4D nemlineáris téreliminációs bizonyítás. Mivel a nyitott `O(c_i)` blokkok (`T08`, `R08`, `R10`) nagy egzakt deriváltakkal (`-60`, `~ -34.9`, `-10`) lépnek be, a jelenleg levezetett PN együtthatókból egyetlen, frekvenciától független fizikai paraméter-megfeleltetés nem határozható meg.

## Reprodukálás tiszta kicsomagolásból

Követelmény: Python 3.10+ telepített `sympy` csomaggal.

```bash
# 1. Fájl-integritás ellenőrzése
sha256sum -c SHA256SUMS

# 2. Mind a 4 egzakt racionális megoldó futtatása függőségi sorrendben (218/218 kapu, 0 Float atom)
python3 run_all_2pn_verifications.py

# 3. Mind a 4 izolált mutációs tesztkészlet futtatása is (37/37 mutáció elutasítva, csomagfájlok érintetlenek)
python3 run_all_2pn_verifications.py --with-mutations
```

## Tartalom

- `TAL_2PN_GW_Fazis_Levezetes_2026-12-26_HU.pdf` / `_HU.md` — Magyar tudományos levezetés és eredetnyilvántartás
- `TAL_2PN_GW_Phase_Derivation_2026-12-26_EN.pdf` / `_EN.md` — Angol tudományos levezetés és eredetnyilvántartás
- `run_all_2pn_verifications.py` — Egységes önálló ellenőrző futtató (`--with-mutations` támogatással)
- `derive_and_verify_tal_*.py` (4 fájl) és `run_*_mutations.py` (4 fájl) — Egzakt racionális SymPy-megoldók és izolált mutációs készletek
- `inputs/tal_sigma2_bvp_g03_sgr_results.json` — Csak olvasható SGR v3 v2 csillagválasz-bemenet (`10.5281/zenodo.25645001`)
- `tal_*_results.json` (4 fájl) és `TAL_*_MUTATION_LOG_2026-12-26.txt` (4 fájl) — Ellenőrzött kimenetek és mutációs naplók
- `build_pdfs.py` — Reprodukálható XeLaTeX PDF-fordító
- `SHA256SUMS` — SHA-256 lenyomatlista az archívum minden fájljáról
