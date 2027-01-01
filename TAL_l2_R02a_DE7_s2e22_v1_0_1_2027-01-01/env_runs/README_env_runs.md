# Environment run records / Környezeti futásrekordok

License / Licenc: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)

## English

Each environment subdirectory contains the log of `python3 scripts/run_all.py`, the recomputed result JSON, the software environment (`env.json`), and `deviations_by_group.json`. The last file records another comparison of the recomputed JSON with the stored reference for each float group; its counts and maximum deviations agree with the values printed in the run log.

The exit code of `python3 scripts/run_all.py` was captured directly from that process and appended as `DIRECT_EXIT_CODE`. No exit code was taken from a pipeline.

Absolute paths, where present, were replaced by relative paths: the extracted package directory by the package root, and temporary computation directories by `temporary_copy/`. Everything else in the captured logs is unchanged. The recomputed JSON files are unchanged copies of the exported results.

Number of replaced paths: py3135_np254: 0, py31216_np1264: 0, py3123_np1264: 0.

All three runs started from clean extractions of the same archive without `env_runs/` (SHA-256 `5474d5f13c1d792b9812f93d3c2a6dc63adcbb8bbff7e89acdfa8c31ce050758`), before the documentation was filled with the environment results. Each run checked its manifest before starting. Times are Europe/Zurich.

- `py3135_np254`: Python 3.13.5, NumPy 2.5.4, SymPy 1.14.0, mpmath 1.3.0; 2027-01-01T03:23:59+01:00 to 2027-01-01T04:00:43+01:00; exit code 2.
- `py31216_np1264`: Python 3.12.16, NumPy 1.26.4, SymPy 1.14.0, mpmath 1.3.0; 2027-01-01T03:23:59+01:00 to 2027-01-01T04:01:20+01:00; exit code 2.
- `py3123_np1264`: Python 3.12.3, NumPy 1.26.4, SymPy 1.14.0, mpmath 1.3.0; 2027-01-01T03:23:59+01:00 to 2027-01-01T04:03:43+01:00; exit code 2.

## Magyar

Minden környezeti alkönyvtár tartalmazza a `python3 scripts/run_all.py` futásnaplóját, az újraszámolt eredmény-JSON-t, a szoftverkörnyezetet (`env.json`) és a `deviations_by_group.json` fájlt. Az utóbbi az újraszámolt JSON és a tárolt referencia további összevetését rögzíti minden lebegőpontos csoportra; darabszámai és maximális eltérései egyeznek a futásnaplóban kiírt értékekkel.

A `python3 scripts/run_all.py` kilépési kódját közvetlenül ebből a folyamatból rögzítettük, és `DIRECT_EXIT_CODE` néven illesztettük a napló végére. A kilépési kód nem csővezetékből származik.

Az abszolút útvonalakat, ahol előfordultak, relatív útvonalakra cseréltük: a kicsomagolt csomag könyvtárát a csomag gyökerére, az ideiglenes számítási könyvtárakat a `temporary_copy/` útvonalra. A rögzített naplók minden más része változatlan. Az újraszámolt JSON fájlok az exportált eredmények változatlan másolatai. A lecserélt útvonalak száma a fenti angol szövegben szerepel.

Mindhárom futás ugyanannak az `env_runs/` nélküli archívumnak (SHA-256 a fenti angol szövegben) tiszta kicsomagolásából indult, még azelőtt, hogy a dokumentációba bekerültek volna a környezeti eredmények. Minden futás az indítás előtt ellenőrizte a manifestet. Az időpontok Europe/Zurich időzóna szerintiek.
