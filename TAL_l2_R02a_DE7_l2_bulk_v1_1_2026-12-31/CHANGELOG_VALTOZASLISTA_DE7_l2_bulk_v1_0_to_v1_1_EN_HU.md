# CHANGELOG / VÁLTOZÁSLISTA — TAL R02a DE7 linear ell=2 bulk, v1.0 → v1.1

- Sole author / Egyedüli szerző: David Szabolcsi (Szabolcsi Dávid) (ORCID: 0009-0005-6300-074X)
- Version / Verzió: v1.1 / 2026-12-31
- Type / Típus: Report / Technical note (not peer-reviewed) — Jelentés / Technikai jegyzet (nem lektorált)
- License / Licenc: © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
- Licenc: © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
- AI contribution / MI-közreműködés: Prepared with AI assistance (Grok Bot). The AI is neither an author nor a reviewer. / Mesterséges intelligencia (Grok Bot) közreműködésével készült. Az MI nem szerző és nem lektor.

## Audit source / Az audit forrása

The author's targeted audit of 2026-12-31, sections 4.1 and 4.2. The audit files are not included; they are identified by filename and SHA-256:

- `TAL_R02a_DE7_l2_bulk_v1_celzott_audit_HU.md`: `7852f73e0adf47cfb01fb1eada22880b72d03f286b16feb9ca3347794c14e8a9`
- `TAL_R02a_DE7_l2_bulk_v1_celzott_audit.json`: `47f2f0f3a3a1f0b5891e6ef6dfe0b6552bc974cc2229ba3ab505d1db28866c2e`

Previous package / Előző csomag: v1.0, DOI 10.5281/zenodo.25699893; ZIP SHA-256 `d955c7bd429adb4ed66ec6d214b1675e79003acf6942fcbb7d6709ff9dd6748f`. The published v1.0 remains unchanged. / A publikált v1.0 változatlan marad.

## English

1. **Numerical finiteness (audit 4.1).** In `scripts/level2_crosscheck.py`, every grid sample, every Fourier value, every scaled Fourier coefficient, every reference coefficient and every individual error must be finite before the error enters `max`. Any non-finite value raises `NonFiniteCrosscheckError` and stops the calculation. The existing post-aggregation checks and tolerances are retained.
2. **New numerical negative controls.** `scripts/level2_numeric_negative.py` adds nine controls: grid NaN, +Inf, −Inf and imaginary NaN; Fourier NaN and +Inf; overflow of a scaled Fourier coefficient; overflow of a reference coefficient; and overflow of an individual difference between two finite values. Each must stop the actual crosscheck at the corresponding stage. The original functions are restored afterwards, and an unmodified run must reproduce the stored numerical result. `scripts/verify_results.py`, called by `scripts/run_all.py`, runs these controls alongside the unchanged nine stored-data negative controls. For efficiency, these controls reuse the grid values actually evaluated during that control run; injections are applied to copies before the values enter the crosscheck.
3. **Two-form wording (audit 4.2).** Section 3 of both PDFs now states that the consistent transformation preserves the entire r–θ two-form component, −∂r Ã + ∂θ c = −∂r A, rather than suggesting that the radial derivative of the transformed angular shift alone is unchanged. `scripts/symbolic_eh.py` and the other physical calculation code are unchanged.
4. **Version and packaging.** v1.1 is delivered as a new separate copy. Version labels and PDF filenames are updated to v1.1; the date remains 2026-12-31. The result JSON changes only in its version field. Both READMEs, the verification section of both PDFs and the separate metadata describe these changes; the metadata identifies v1.1 as a new version of 10.5281/zenodo.25699893. This bilingual changelog is added. The internal manifest is renamed from `SHA256SUMS` to `SHA256SUMS_DE7_l2_bulk_v1_1`, and the verifier reads the new name.

No new physics, stellar or BVP run, or new 4D derivation is included. No branch is selected or ranked, and there is no new D-number; authorial decisions remain with the author. The profiles are prescribed test fields. These are internal controls, not external independent validation. DE6 and DE7 are not closed, and σ_A^(3) remains open. The inherited G03 remains FAIL and is unchanged.

## Magyar

1. **Numerikus végesség (audit 4.1).** A `scripts/level2_crosscheck.py` fájlban minden rácsmintának, minden Fourier-értéknek, minden skálázott Fourier-együtthatónak, minden referencia-együtthatónak és minden egyedi hibának végesnek kell lennie, mielőtt a hiba a `max` függvénybe kerül. Bármely nem véges érték `NonFiniteCrosscheckError` hibát vált ki, és leállítja a számítást. A meglévő, összesítés utáni ellenőrzések és tűréshatárok megmaradnak.
2. **Új numerikus negatív kontrollok.** A `scripts/level2_numeric_negative.py` kilenc kontrollt ad hozzá: rács NaN, +Inf, −Inf és képzetes NaN; Fourier NaN és +Inf; skálázott Fourier-együttható túlcsordulása; referencia-együttható túlcsordulása; valamint két véges érték egyedi különbségének túlcsordulása. Mindegyiknek a megfelelő szakaszban kell leállítania a tényleges keresztellenőrzést. Utána az eredeti függvények visszaállnak, és egy módosítatlan futásnak vissza kell adnia a tárolt numerikus eredményt. A `scripts/run_all.py` által hívott `scripts/verify_results.py` ezeket a kontrollokat a változatlanul meghagyott kilenc, tárolt adatokat módosító negatív kontroll mellett futtatja. A hatékonyság érdekében ezek a kontrollok újra felhasználják az adott kontrollfutás során ténylegesen kiszámított rácsértékeket; a befecskendezés másolatokba történik, mielőtt az értékek a keresztellenőrzésbe kerülnek.
3. **A kétforma szövegezése (audit 4.2).** Mindkét PDF 3. szakasza most azt mondja ki, hogy a konzisztens transzformáció megőrzi az egész r–θ kétforma-komponenst: −∂r Ã + ∂θ c = −∂r A. A szöveg többé nem sugallja, hogy önmagában a transzformált szögeltolás radiális deriváltja változatlan. A `scripts/symbolic_eh.py` és a többi fizikai számító kód változatlan.
4. **Verzió és csomagolás.** A v1.1 új, különálló példány. A verziójelölések és a PDF-fájlnevek v1.1-re frissültek; a dátum 2026-12-31 marad. Az eredmény-JSON csak a verziómezőjében változik. Mindkét README, mindkét PDF ellenőrzési szakasza és a külön metaadat leírja ezeket a változásokat; a metaadat a v1.1-et a 10.5281/zenodo.25699893 új verziójaként jelöli. Ez a kétnyelvű változáslista új fájl. A belső manifeszt neve `SHA256SUMS` helyett `SHA256SUMS_DE7_l2_bulk_v1_1`, és az ellenőrző az új nevet olvassa.

A csomag nem tartalmaz új fizikát, csillag- vagy BVP-futást, illetve új 4D levezetést. Nincs ágválasztás vagy rangsorolás, és nincs új D-szám; a szerzői döntések a szerzőnél maradnak. A profilok előírt tesztmezők. Ezek belső kontrollok, nem külső független validációk. A DE6 és a DE7 nem lezárt, a σ_A^(3) nyitott marad. Az örökölt G03 változatlanul FAIL.
