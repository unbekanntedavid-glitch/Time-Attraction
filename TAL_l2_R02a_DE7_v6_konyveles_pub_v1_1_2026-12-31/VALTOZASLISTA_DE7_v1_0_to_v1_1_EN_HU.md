# Változáslista / Change list — TAL R02a DE7 v1.0 → v1.1

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

Státusz / Status: javítva, célzott auditra vár / corrected, awaiting targeted audit.
DE7: részben elvégzett, nem lezárt / partially carried out, not closed.
DE6: részben elvégzett, nem lezárt / partially carried out, not closed.
G03: változatlanul FAIL / remains FAIL.

A v1.0 fájljai változatlanok. A v1.1 külön mappákban készült. Nincs új csillagszámítás, nincs új fizikai levezetés, nincs ágválasztás, nincs új D-szám.
The v1.0 files are unchanged. v1.1 was prepared in separate folders. No new star computation, no new physical derivation, no branch selection, no new D-number.

## Magyar

### BK-01
- (a) A feloldható amplitúdójú `ksq_direct` kontroll új neve mindenhol **mesterséges radiális GHY-alteszt**. A szöveg kimondja, hogy nem az egész 1. szintű diffeomorfizmus feloldható amplitúdójú keresztellenőrzése, és a tangenciális maradékot sem teszteli. Helyek: `scripts/run_de7_v6_bookkeeping.py` (a 3b blokk megjegyzése és a JSON `artificial_radial_ghy_subtest`); `results/de7_v6_bookkeeping.json`; jegyzet §4.1; mindkét PDF 2. oldala; README-k; metaadat.
- (b) A kis, referencia-a-hoz kötött η-minták `s2_naive_rad_Ov6_quad_num = 0.0` értéke felbontási korlátként van megjelölve: nem kvantitatív validálás, és nem cáfolja az analitikus nem nulla értéket. Helyek: JSON `level1_rmax_table[*].s2_naive_rad_Ov6_quad_num_label`; jegyzet §4.1; PDF-ek 2. oldala.
- (c) A v1.0 837. sorában (v1.1: 845. sor) `A1_v = -bg.Mmetric/rv` dimenziótlan minta, nem a referenciacsillag számított A₁-profilja. Az egységrendezés nem volt egyértelmű új definíció nélkül, ezért a csillagérték-értelmezés vissza van vonva. A szám címkéje: **dimenziósan nem rendezett mintaérték, nem közölt csillagérték**. A számérték nem változott. Helyek: szkript megjegyzése és `naive_tangential_Ov4_local_scale_label`; jegyzet §4.1; PDF-ek 2. oldala.

### BK-02
- A −5Σ₂⁴/128 a speciális sqrt(1+Σ₂v²) gyökfüggvény v⁸-együtthatója, nem a tényleges Σ v⁸-együtthatója. JSON: a korábbi `aether_ut_Ov8_coeff` helyett `special_sqrt_1_plus_Sigma2_v2_v8_coeff`, és a flag neve `special_sqrt_1_plus_Sigma2_v2_v8_coeff_exact`.
- A korábbi `ov8_truncation_bounds` új neve `special_sqrt_unit_amplitude_Ov8_illustration`. Ez Σ₂≈1 feltételezésű egységamplitúdós illusztráció, nem csillagra igazolt O(v⁸)-hibakorlát. A tényleges Σ O(v⁸) csonkítása a nyitott tételek között szerepel. Helyek: `run_level1_bulk_symbolic` és a numerikus blokk; jegyzet §2.2 és §5; PDF-ek; README-k; metaadat.

### BK-03
- Tételes táblázat választja szét: (1) explicit GHY-számítás (A/B); (2) gömbi háttérű bulk EH+éter részfeladat; (3) kovarianciából feltételesen következő állítások; (4) még nem számolt részek. Helyek: jegyzet §5; mindkét PDF 5. szakasza; README-k; JSON `scope_separation_BK03`; metaadat.
- A főállítás nem a DE7 egészének lezárása. DE7 és DE6: részben elvégzett, nem lezárt. G03: FAIL.
- A korábbi „29/29 PASS” helyett: 13+5+7+4 = 29 tárolt belső ellenőrzésflag; a verifier kiválasztott képletsztringeket, flageket és értékeket ellenőriz, nem építi újra a számítást.

### BK-04
- `scripts/verify_results.py`: a `max_israel_jump` és a mesterséges radiális alteszt `rel_err` kapuja numerikus típust kér (bool kizárva), `math.isfinite`-t és ≥ 0 tartományt, majd a küszöböt. NaN, inf, negatív, string, hiányzó érték elutasítva.
- A korábbi 6 negatív eset megmaradt. Új esetek mindkét mezőre: NaN, +inf, negatív, string, hiányzó; továbbá `max_israel_jump` bool. Összesen 17 negatív eset. A publikációs ZIP-ben is mind fut.
- Külön η-tábla-rontó kontroll a DE7 verifierben nincs. A jegyzet jelenléte csak a tiltottszó- és licencellenőrzést kapcsolja be; a publikációs csomagban nincs `LEVEZETES_*.md`, ezért az ott nem fut. Ez dokumentálva van.

### Jelölés
- A kód (1/2)∂²/∂s² értéket emel ki, és a gömbi háttéren a tárolt szám a B_GHY kvadratikus Taylor-együtthatója. Ellenőrizve: ε_r²-re a sűrűség aránya −1/(2 e_N² e_L²), ε_rθ²-re +1/(2 r² e_L²); az S²-integrál és az 1/(8π G_s) után a tárolt képlet adódik.
- JSON: `d2_B_GHY_d_eps_r_sq_coeff` → `quadratic_taylor_coeff_B_GHY_eps_r`; `d2_B_GHY_d_eps_rth_sq_coeff` → `quadratic_taylor_coeff_B_GHY_eps_rth`. Leírás: c, ahol B = B₀ + c ε² + …; a második derivált 2c. A számértékek változatlanok. Jegyzet §4.3; PDF-ek 2. oldala.

### Tördelés
- A HU PDF mesterséges radiális bekezdésében a negatív számok `\mbox{$-\ldots$}` védelemmel egyben maradnak, a mínuszjel nem kerül sorvégre.

## English

### BK-01
- (a) The resolvable-amplitude `ksq_direct` control is renamed everywhere to **artificial radial GHY sub-test** (Hungarian: mesterséges radiális GHY-alteszt). The text states that it is not a resolvable-amplitude cross-check of the whole level-1 diffeomorphism and does not test the tangential remainder. Locations: `scripts/run_de7_v6_bookkeeping.py` (comment of block 3b and JSON `artificial_radial_ghy_subtest`); `results/de7_v6_bookkeeping.json`; note §4.1; page 2 of both PDFs; READMEs; metadata.
- (b) The numerical `s2_naive_rad_Ov6_quad_num = 0.0` of the small η samples tied to the reference a is labelled a resolution limit: not quantitative validation, and it does not refute the nonzero analytic value. Locations: JSON `level1_rmax_table[*].s2_naive_rad_Ov6_quad_num_label`; note §4.1; PDF page 2.
- (c) In v1.0 line 837 (v1.1 line 845), `A1_v = -bg.Mmetric/rv` is a dimensionless sample, not the reference star's computed A₁ profile. A unit rearrangement was not unambiguous without a new definition, so the star-value interpretation is withdrawn. Label: **dimensionally unarranged sample value, not a reported star value**. The number itself is unchanged.

### BK-02
- −5Σ₂⁴/128 is the v⁸ coefficient of the special root function sqrt(1+Σ₂v²), not of the actual Σ. JSON field `special_sqrt_1_plus_Sigma2_v2_v8_coeff`; flag `special_sqrt_1_plus_Sigma2_v2_v8_coeff_exact`.
- Former `ov8_truncation_bounds` is now `special_sqrt_unit_amplitude_Ov8_illustration`: a unit-amplitude illustration assuming Σ₂≈1, not an O(v⁸) error bound verified on the star. The O(v⁸) truncation of the actual Σ is listed as open.

### BK-03
- An itemized table separates (1) explicit GHY computation (A/B); (2) spherical-background bulk EH+aether subtask; (3) claims that follow conditionally from covariance; (4) parts not yet computed. Locations: note §5; section 5 of both PDFs; READMEs; JSON `scope_separation_BK03`; metadata.
- The main statement is not a closure of DE7 as a whole. DE7 and DE6: partially carried out, not closed. G03: FAIL.
- The former “29/29 PASS” wording is replaced by: 13+5+7+4 = 29 stored internal check flags; the verifier checks selected formula strings, flags and values and does not rebuild the computation.

### BK-04
- `scripts/verify_results.py`: gates on `max_israel_jump` and on `rel_err` of the artificial radial sub-test require a numeric type (bool excluded), `math.isfinite`, and range ≥ 0, then the threshold. NaN, inf, negative, string and missing values are rejected.
- The previous 6 negative cases remain. Added for both fields: NaN, +inf, negative, string, missing; plus a bool case for `max_israel_jump`. 17 negative cases in all. All of them also run in the publication ZIP.
- There is no separate η-table corruption control in the DE7 verifier. Presence of the note only enables the forbidden-word and license check; the publication package has no `LEVEZETES_*.md`, so that check does not run there. This is documented.

### Notation
- The code extracts (1/2)∂²/∂s², and on the spherical background the stored number is the quadratic Taylor coefficient of B_GHY. Checked: for ε_r² the density ratio is −1/(2 e_N² e_L²), for ε_rθ² it is +1/(2 r² e_L²); after the S² integral and 1/(8π G_s), the stored formula follows.
- JSON: `d2_B_GHY_d_eps_r_sq_coeff` → `quadratic_taylor_coeff_B_GHY_eps_r`; `d2_B_GHY_d_eps_rth_sq_coeff` → `quadratic_taylor_coeff_B_GHY_eps_rth`. Description: c, where B = B₀ + c ε² + …; the second derivative is 2c. Values unchanged. Note §4.3; PDF page 2.

### Typesetting
- In the Hungarian PDF paragraph on the artificial radial sub-test, negative numbers are kept together with `\mbox{$-\ldots$}`, so the minus sign does not fall at the end of a line.
