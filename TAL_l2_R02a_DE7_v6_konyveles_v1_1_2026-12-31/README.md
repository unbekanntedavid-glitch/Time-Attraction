# TAL R02a — DE7 $O(v^6)$ EH + éter + GHY bulk/perem könyvelés (v1.1, szűk javított munkapéldány)

- **Szerző (egyedüli):** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **Típus:** Report / Technical note (nem lektorált; belső kontroll, nem független validáció)
- **Verzió / Dátum:** v1.1 / 2026-12-31
- **Státusz:** javítva, célzott auditra vár
- **DE7:** részben elvégzett, nem lezárt
- **DE6:** részben elvégzett, nem lezárt
- **G03:** változatlanul FAIL
- **Licenc:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
- **AI-közreműködési nyilatkozat:** A kód és a dokumentáció mesterséges intelligencia (Grok Bot) közreműködésével készült, a szerző irányítása és ellenőrzése mellett. Az AI nem szerző és nem lektor.

## Cél
A v1.0 célzott, csak olvasó auditjának (2026-12-31 04:39) BK-01–BK-04 pontjai és egy jelölési pontosítás szűk rendezése, külön példányban. Nincs új csillagszámítás, nincs új fizikai levezetés, nincs ágválasztás, nincs új D-szám. A főállítás nem a DE7 egészének lezárása.

## Hatókör szétválasztása (BK-03)

| Csoport | Tartalom | Hatókör |
|---|---|---|
| (1) Explicit GHY-számítás (A/B) | Radiális és $t,\theta,\varphi$ tangenciális GHY, metrikából differenciált $\partial_r\sqrt{|\gamma|}$; 2. szinten közvetlen $K_{\mathrm{ext}}\sqrt{|\gamma_{\mathrm{ext}}|}$ | GHY-eredmény. A B módszer GHY-keresztellenőrzés. |
| (2) Gömbi háttérű bulk EH + éter részfeladat | 1. szintű bulk, $B=r^2$, $C_\varphi=r^2\sin^2\theta$ | Nincs $H_0$, $H_2$, $K_{\mathrm{RW}}$, $\epsilon_2$. Az $O(v^6,\epsilon_2^1)$ bulk nyitott. Egyetlen függvény számolja: `compute_4d_bulk_eh_and_aether`. A B módszer nem második bulk-implementáció. A C útvonal nem számol bulkot. |
| (3) Kovarianciából feltételesen következő állítások | 1. szintű rögzített, kovariáns $K_0$- és éter-peremfunkcionál | A `(Ref-kov)` létezési/rögzítési feltételei az elfogadott `M1 v2` §3.3 szerint megmaradnak. Az $n\cdot u$ megőrzése nem minden ellentag tételes könyvelése. |
| (4) Még nem számolt részek | 2. szintű bulk-összevetés; 2. szintű $K_0$ csak Ref-Mink; időperem-akció; perturbált Izrael-feltétel; $A_3$ illeszkedése; tényleges $\Sigma$ $O(v^8)$ | A két D4 opcióra tett általános következtetés nem igazolt, visszavonva. A sarokpár-kiejtés előjeles párosítási érv. Az interfész-tábla a gömbi háttér extrapolált ugrásait adja. |

## Címkék
- A korábbi feloldható amplitúdójú kontroll neve: **mesterséges radiális GHY-alteszt**. Nem az egész 1. szintű diffeomorfizmus feloldható amplitúdójú keresztellenőrzése, és a tangenciális maradékot sem teszteli.
- A kis $\eta$-minták numerikus `0.0` értéke felbontási korlát, nem kvantitatív validálás, és nem cáfolja az analitikus nem nulla értéket.
- A tangenciális skála **dimenziósan nem rendezett mintaérték, nem közölt csillagérték**.
- A $-5\Sigma_2^4/128$ a speciális $\sqrt{1+\Sigma_2 v^2}$ gyökfüggvény $v^8$-együtthatója. A numerikus számok egységamplitúdós illusztrációk, nem csillagra igazolt $O(v^8)$-hibakorlátok.
- A 2. szintű kvadratikus számok kvadratikus Taylor-együtthatók: $c$, ahol $B_{\mathrm{GHY}}=B_0+c\,\epsilon^2+\ldots$; a második derivált $2c$.

## Tárolt flagek
A $13+5+7+4=29$ érték tárolt belső ellenőrzésflag. A verifier kiválasztott képletsztringeket, flageket és értékeket ellenőriz, nem építi újra a számítást.

## Fájlok
- `LEVEZETES_R02a_DE7_v6_konyveles_v1_1_HU.md` — magyar jegyzet
- `scripts/run_all.py` — fő futtató (kilépési kód `2` a módosítatlan G03 FAIL miatt; `1` hiba esetén)
- `scripts/run_de7_v6_bookkeeping.py`
- `scripts/verify_results.py` — `--self-test-negative`
- `results/de7_v6_bookkeeping.json`
- `inputs/m5d_reference_star_v1_1.json`, `inputs/tal_sgr_bvp_core.py`
- `SHA256SUMS_DE7_v6_v1_1` — fájlazonossági manifeszt (a SHA-256 fájlazonosságot igazol, nem tudományos helyességet)
- `VALTOZASLISTA_DE7_v1_0_to_v1_1_EN_HU.md` — kétnyelvű változáslista

## Futtatás (tiszta kicsomagolásból)
```bash
python3 scripts/run_all.py
# Várt kilépési kód: 2 (a tárolt DE7 flagek és a verifier kapui rendben; módosítatlan G03 FAIL)
python3 scripts/verify_results.py
# Várt kilépési kód: 0
python3 scripts/verify_results.py --self-test-negative
# Várt kilépési kód: 0
```

Külön $\eta$-tábla-rontó kontroll nincs. A jegyzet tiltottszó- és licencellenőrzése csak a `LEVEZETES_*.md` jelenlétében fut.
