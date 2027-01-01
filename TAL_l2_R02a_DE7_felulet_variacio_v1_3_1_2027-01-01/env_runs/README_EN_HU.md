© 2026 David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · License / Licenc: CC BY-NC 4.0 International — Commercial use only with the author's permission / Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

# Run logs / Futásnaplók

## English

- `env_runs/historical_v1_1/` and `env_runs/historical_v1_2/` preserve the historical v1.1 and v1.2 run logs unchanged. They are **not** v1.3 runs.
- Because a ZIP archive cannot contain its own SHA-256 self-referentially, the **fresh v1.3 raw run logs** are produced by running `python3 scripts/run_all.py` from a clean extraction of the **delivered v1.3 ZIP itself** in all three Python environments (box Python 3.13.5 / NumPy 2.5.4; Python 3.12.16 / NumPy 1.26.4; Python 3.12.3 / NumPy 1.26.4; SymPy 1.14.0) and delivered in the companion archive `TAL_l2_R02a_DE7_felulet_variacio_v1_3_delivered_env_runs_2027-01-01.zip` beside the main ZIP. Every fresh v1.3 log names the exact SHA-256 of the delivered main v1.3 ZIP.
- These fresh v1.3 logs record symbolic/exact checks and negative controls only; they are **not** any numerical validation.

- **v1.3.1 note:** v1.3.1 is a documentation-only corrected copy and was not re-executed. The v1.3 raw run logs in the companion archive `TAL_l2_R02a_DE7_felulet_variacio_v1_3_delivered_env_runs_2027-01-01.zip` (SHA-256 `cdc8456f06b199d4e1d6238cb39b897c8df0e91af4bb7d84710742d2cf451ae1`) stay bound to the original v1.3 main ZIP SHA-256 `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8`. They are evidence for v1.3 only, not evidence that v1.3.1 was run, and were not regenerated. The v1.3.1 code, inputs and stored results are byte-identical to v1.3 by SHA-256.

## Magyar

- Az `env_runs/historical_v1_1/` és az `env_runs/historical_v1_2/` mappák a történeti v1.1 és v1.2 futásnaplókat őrzik meg változatlanul; ezek **nem** v1.3 futások.
- Mivel egy ZIP-archívum nem tartalmazhatja önmagára hivatkozva a saját SHA-256 hash-ét, az **új v1.3 nyers futásnaplók** közvetlenül az **átadott v1.3 ZIP tiszta kibontásából** készülnek a `python3 scripts/run_all.py` futtatásával mindhárom Python-környezetben (Python 3.13.5 / NumPy 2.5.4; Python 3.12.16 / NumPy 1.26.4; Python 3.12.3 / NumPy 1.26.4; SymPy 1.14.0), és a fő ZIP melletti `TAL_l2_R02a_DE7_felulet_variacio_v1_3_delivered_env_runs_2027-01-01.zip` kísérő archívumban kerülnek átadásra. Minden új v1.3 napló az átadott fő v1.3 ZIP pontos SHA-256 értékét rögzíti.
- Ezek az új v1.3 naplók kizárólag szimbolikus/egzakt ellenőrzéseket és negatív kontrollokat rögzítenek; **nem** jelentenek semmilyen numerikus validációt.

- **v1.3.1 megjegyzés:** a v1.3.1 kizárólag dokumentációs javított példány, és nem futott újra. A `TAL_l2_R02a_DE7_felulet_variacio_v1_3_delivered_env_runs_2027-01-01.zip` kísérő archívum (SHA-256 `cdc8456f06b199d4e1d6238cb39b897c8df0e91af4bb7d84710742d2cf451ae1`) v1.3 nyers futásnaplói az eredeti v1.3 fő ZIP SHA-256 értékéhez, a `bd4d7aad2e44c0f62016ea62f4025d2735e79f02b5f7e817e16f27ba104af8b8` értékhez kötöttek maradnak. Kizárólag a v1.3 bizonyítékai, nem bizonyítják, hogy a v1.3.1 lefutott, és nem készültek újra. A v1.3.1 kódja, inputjai és tárolt eredményei SHA-256 szerint bájtra azonosak a v1.3-mal.
