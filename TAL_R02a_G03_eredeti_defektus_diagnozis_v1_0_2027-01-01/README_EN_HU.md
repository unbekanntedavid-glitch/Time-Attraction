# README — original G03 defect diagnostic note v1.0

© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

EN: The scientific note is `NOTE_EN.md` and `TAL_R02a_G03_eredeti_defektus_diagnozis_v1_0_EN.pdf`. The read-only analysis is `scripts/analyze_original_g03_defect.py`. From the extracted package root:

```bash
sha256sum -c SHA256SUMS_G03_eredeti_defektus_diagnozis_v1_0
python3 -B scripts/analyze_original_g03_defect.py --check-stored
```

The script reads only packaged stored inputs and recomputes the stored-data arithmetic. It does not import the solver core and does not solve an ODE or BVP. Exit code 0 means the stored output matches that arithmetic. The original G03 remains FAIL.

HU: A tudományos jegyzet a `NOTE_HU.md` és a `TAL_R02a_G03_eredeti_defektus_diagnozis_v1_0_HU.pdf`. A csak olvasó elemzés a `scripts/analyze_original_g03_defect.py`. A fenti parancsok a kicsomagolt csomag gyökeréből futtathatók. A szkript csak a csomagolt tárolt bemeneteket olvassa. Az eredeti G03 FAIL marad.

The CC BY-NC 4.0 license is inside the ZIP. Only the metadata TXT is outside the ZIP.
