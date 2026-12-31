# TAL R02a — DE7 $O(v^6)$ EH + éter + GHY bulk/perem könyvelés (v1.1, kétnyelvű publikációs csomag)

- **Egyedüli szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **Típus:** Report / Technical note (nem lektorált; belső kontroll, nem független validáció)
- **Verzió / Dátum:** v1.1 / 2026-12-31
- **Státusz:** javítva, célzott auditra vár
- **DE7:** részben elvégzett, nem lezárt
- **DE6:** részben elvégzett, nem lezárt
- **G03:** változatlanul FAIL
- **Licenc (a ZIP-en belül a PDF-ekben, README-kben és a LICENSE fájlban):** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
- **AI-közreműködési nyilatkozat:** A kód, a szimbolikus/numerikus ellenőrzések és a dokumentáció mesterséges intelligencia (Grok Bot) közreműködésével készült, a szerző irányítása és ellenőrzése mellett. Az AI nem humán szerző és nem független lektor.

## Cél és hatókör
Szűk v1.1 javítás a v1.0 célzott auditja után. A főállítás nem a DE7 egészének lezárása. Nincs ágválasztás, rangsor és új D-szám.

| Csoport | Tartalom | Hatókör |
|---|---|---|
| (1) Explicit GHY-számítás (A/B) | Radiális és tangenciális GHY | GHY-eredmény; B csak GHY-keresztellenőrzés |
| (2) Gömbi háttérű bulk EH + éter | 1. szintű bulk gömbi háttéren | Nincs $H_0$, $H_2$, $K_{\mathrm{RW}}$, $\epsilon_2$; egy függvény: `compute_4d_bulk_eh_and_aether`; C nem számol bulkot |
| (3) Kovarianciából feltételes állítások | 1. szintű kovariáns $K_0$ és éter-perem | `(Ref-kov)` feltételei: `M1 v2` §3.3; $n\cdot u$ nem minden ellentag könyvelése |
| (4) Még nem számolt | 2. szintű bulk; $K_0$ csak Ref-Mink; időperem; perturbált Izrael; $A_3$ | A két D4 opció általános következtetése visszavonva |

- **Mesterséges radiális GHY-alteszt:** nem az egész 1. szintű diffeomorfizmus feloldható amplitúdójú keresztellenőrzése, és a tangenciális maradékot sem teszteli.
- A kis $\eta$-minták numerikus nullája felbontási korlát.
- A tangenciális skála dimenziósan nem rendezett mintaérték, nem közölt csillagérték.
- A $-5\Sigma_2^4/128$ a speciális $\sqrt{1+\Sigma_2 v^2}$ együtthatója; az illusztráció egységamplitúdós, nem csillagra igazolt $O(v^8)$-hibakorlát.
- A kvadratikus számok Taylor-együtthatók ($c$; a második derivált $2c$).
- A 29 érték tárolt belső ellenőrzésflag. A verifier nem építi újra a számítást.

## Fájlok
- `TAL_R02a_DE7_v6_Konyveles_v1_1_HU.pdf`
- `TAL_R02a_DE7_v6_Bookkeeping_v1_1_EN.pdf`
- `README_HU.md`, `README_EN.md`, `LICENSE_CC_BY_NC_4_0.txt`
- `scripts/run_all.py`, `scripts/run_de7_v6_bookkeeping.py`, `scripts/verify_results.py`
- `results/de7_v6_bookkeeping.json`
- `inputs/m5d_reference_star_v1_1.json`, `inputs/tal_sgr_bvp_core.py`
- `SHA256SUMS_DE7_v6_pub_v1_1`
- `VALTOZASLISTA_DE7_v1_0_to_v1_1_EN_HU.md`

A Zenodo/Academia metaadat-szöveg nincs a ZIP-ben; külön fájl a ZIP mellett. A CC BY-NC 4.0 licenc a ZIP-en belül van.

## Futtatás
```bash
python3 scripts/run_all.py
# Várt kilépési kód: 2 (módosítatlan G03 FAIL)
python3 scripts/verify_results.py --self-test-negative
# Várt kilépési kód: 0; a korábbi 6 negatív eset és a BK-04 esetek is futnak
```

Külön $\eta$-tábla-rontó kontroll nincs. A publikációs csomagban nincs `LEVEZETES_*.md`, ezért a jegyzet tiltottszó- és licencellenőrzése itt nem fut. A negatív önteszt ettől függetlenül minden esetet végrehajt.
