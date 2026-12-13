# TAL H-noV: előzetesen regisztrált BepiColombo MORE PPN gamma jóslat, r2 változat (2026-12-13, UTC)

Szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

Státusz: kutatási számítás, nem lektorált. Semmi nincs feltöltve vagy közzétéve. A mappa a szerző átnézésére készült. Angol változat: README_EN.md.

## Mi változott az r1-hez képest az r2-ben
Az r1 az erős terű korláthoz feltételes Brans-Dicke helyettesítő értéket használt, 1 - gamma <= 7,14e-06 (PSR J0337+1715, omega_BD > 140000, Brans-Dicke-szerű neutroncsillag-érzékenységet feltételezve). Az A lépés (a TAL neutroncsillag skalár-érzékenysége és a közös 6 pulzáros korlát, ugyanaznap) 6 állapotegyenletre (SLy, APR4, T1, T2, MPA1, H4) levezette a TAL saját neutroncsillag-érzékenységeit, és 6 publikált rendszert vont össze (PSR J0337+1715, J0737-3039A/B, J1738+0333, J0348+0432, J2222-0137, J1909-3744). Az r2 a helyettesítő értéket ezekkel a levezetett korlátokkal váltja fel. Az előjel-jóslat, a Cassini-korlát, a 4 kimenetel, a hivatkozások és az érvényességi határok változatlanok; az 1. kimenetel most a 6 pulzáros korlátokra utaló címkéket kap.

Őszinte státusz: az r1 azelőtt készült, hogy a szerző bármilyen MORE-gamma becslést ismert volna; az A lépés és az r2 ugyanazon a napon, később készült, de továbbra is azelőtt, hogy a szerző bármilyen megjelent MORE-gamma eredményt ismerne. A dátum az előkészítés napja; a kötelező nyilvános időbélyeg a szerző által választott tárolóba történő feltöltés dátuma. 2026-12-13-án webes keresésekkel nem találtunk megjelent MORE-gamma becslést. A 2021 óta tartó repülés közbeni napkonjunkciós követési adatok a MORE archívumában vannak, a szerző számára nem hozzáférhetők; a tudományos műveletek 2027 áprilisában indulnak (ESA).

## Előzetesen regisztrált jóslat (r2)
- Előjel: szigorúan gamma < 1.
- Nagyság, feltétel nélkül (Cassini 2 sigma): 0 < 1 - gamma <= 2,5e-05 (alpha_Y <= 1,5708159619944213e-04).
- Nagyság, TAL 6 pulzáros standard (Delta chi^2 = 2,71): 0 < 1 - gamma <= 7,48e-06 (mind a 6 EOS, leggyengébb a H4); H4 nélkül 6,88e-06. EOS-tartomány: 5,62e-06 (APR4) – 7,48e-06 (H4).
- Nagyság, TAL 6 pulzáros konzervatív (C3,84, robusztus felső plafon): 0 < 1 - gamma <= 1,28e-05; H4 nélkül 1,18e-05.
- Pontos leképezés: alpha_0 = -sqrt(alpha_Y/(4 pi)), beta_0 = 0, zeta = alpha_Y/(4 pi + alpha_Y), 1 - gamma = 2 zeta, lambda = c/sqrt(alpha_Y G rho).

| korlát | EOS | 1 - gamma <= | alpha_Y <= | omega_BD >= | arány az r1 helyettesítőhöz |
|---|---|---|---|---|---|
| Cassini 2 sigma (feltétel nélkül) | -- | 2,500e-05 | 1,571e-04 | 4,000e+04 | 3,500 |
| r1 helyettesítő (feltételes Brans-Dicke) | -- | 7,143e-06 | 4,488e-05 | 1,400e+05 | 1,000 |
| 6 pulzáros standard, dchi2=2,71, mind a 6 EOS | H4 | 7,479e-06 | 4,699e-05 | 1,337e+05 | 1,047 |
| 6 pulzáros standard, dchi2=2,71, H4 nélkül | T2 | 6,877e-06 | 4,321e-05 | 1,454e+05 | 0,963 |
| 6 pulzáros standard, dchi2=3,84, mind a 6 EOS | H4 | 9,410e-06 | 5,912e-05 | 1,063e+05 | 1,317 |
| 6 pulzáros standard, dchi2=3,84, H4 nélkül | T2 | 8,661e-06 | 5,442e-05 | 1,155e+05 | 1,213 |
| 6 pulzáros konzervatív C3,84, mind a 6 EOS | H4 | 1,278e-05 | 8,028e-05 | 7,827e+04 | 1,789 |
| 6 pulzáros konzervatív C3,84, H4 nélkül | T2 | 1,181e-05 | 7,421e-05 | 8,466e+04 | 1,654 |

A standard korlát az r1 helyettesítő érték 1,047-szerese (H4 nélkül 0,963-szerese): a levezetés nagyságban megerősíti a helyettesítő értéket, és a TAL saját erős terű számításával váltja fel. A standard korlát kihasználja a J0337+1715 mérés kedvező előjelét; a konzervatív korlát (1,28e-05, a helyettesítő 1,789-szerese) ezt nem számítja be, ezért ez a robusztus felső plafon.

## Döntési protokoll (d = 1 - gamma-kalap; zárt határok; az első közölt MORE-eredmény számít)
1. 3 sigma_gamma <= d <= 2,5e-5: pozitív támogatás a H-noV előjelének és tartományának; csak szükséges konzisztencia-próba, mert a gamma < 1 közös a tömeg nélküli Brans-Dicke elméletekkel. Címkék: (a) d <= 7,48e-06: a pulzárkorláttal összefér; (b) a standard és a konzervatív korlát (1,28e-05) között; (c) a konzervatív korlát fölött: feszültség az A lépés korlátjával.
2. gamma-kalap - 1 >= 3 sigma_gamma: rossz előjelű cáfolata a vonzó, hosszú hatótávú skalár H-noV ágnak.
3. |gamma-kalap - 1| < 3 sigma_gamma: nulleredmény; korlát: alpha_Y <= 4 pi b/(2 - b), b = (1 - gamma-kalap) + 2 sigma_gamma.
4. d >= 3 sigma_gamma és d > 2,5e-5: jó előjel, de a Cassini-korlát fölött; TAL-állítást nem teszünk.

| kulcs | sigma_gamma | S/N Cassini | S/N konz. (mind) | S/N konz. (H4 nélkül) | S/N std (mind) | S/N std (H4 nélkül) |
|---|---|---|---|---|---|---|
| DMC20 | 1,0e-06 | 25,00 | 12,78 | 11,81 | 7,48 | 6,88 |
| I21 | 1,2e-06 | 20,83 | 10,65 | 9,84 | 6,23 | 5,73 |
| M02 | 2,0e-06 | 12,50 | 6,39 | 5,91 | 3,74 | 3,44 |
| I17a | 2,5e-06 | 10,00 | 5,11 | 4,72 | 2,99 | 2,75 |
| dS21 lo | 6,0e-06 | 4,17 | 2,13 | 1,97 | 1,25 | 1,15 |
| I17b | 6,2e-06 | 4,03 | 2,06 | 1,91 | 1,21 | 1,11 |
| dS21 hi | 1,3e-05 | 1,92 | 0,98 | 0,91 | 0,58 | 0,53 |

S/N = az 1 - gamma korlátja osztva sigma_gamma-val, a megjelent szimulált MORE sigma_gamma értékekre (DMC20 De Marchi & Cascioli 2020; I21 Iess és mások 2021; M02 Milani és mások 2002; I17a/I17b Imperi & Iess 2017; dS21 di Stefano és mások 2021).

| közeg | rho [kg/m^3] | lambda_min Cassini [m] | lambda_min 6 pulzáros std [m] | lambda_min 6 pulzáros konz. [m] |
|---|---|---|---|---|
| earth_mean | 5,513e+03 | 3,94e+13 | 7,21e+13 | 5,52e+13 |
| lab_granite | 2,700e+03 | 5,63e+13 | 1,03e+14 | 7,88e+13 |
| sun_mean | 1,410e+03 | 7,80e+13 | 1,43e+14 | 1,09e+14 |
| interplanetary_1AU | 8,363e-21 | 3,20e+25 | 5,85e+25 | 4,48e+25 |

## Fájlok
- prereg_BepiColombo_r2_EN.pdf, prereg_BepiColombo_r2_HU.pdf (egyenként 3 oldal) és a .tex forrásaik
- bepicolombo_prereg_r2.py: determinisztikus számítás, az inputs/ mappából olvas, a JSON-t és az ábrát írja; a --check bájtra összevet
- bepicolombo_prereg_r2_numbers.json, fig_bepicolombo_prereg_r2.png
- build_docs_r2.py: a JSON-ból megírja a .tex fájlokat és lefordítja a PDF-eket (pdflatex)
- build_texts_r2.py: megírja ezt a README-t, az angol README-t, a metaadatokat és a licencértesítőt
- inputs/: az A lépés változatlan fájljai (tal_pulsar_numbers.json, pulsar_bounds_summary.csv) és az INPUT_SOURCES.txt (forrásútvonalak, SHA-256, az A lépés ZIP SHA-256 értéke)
- LICENSE_NOTICE.txt, ZENODO_ACADEMIA_METADATA_EN_HU.txt, SHA256SUMS

## Ellenőrzés
    sha256sum -c SHA256SUMS
    python3 bepicolombo_prereg_r2.py --check
    python3 build_docs_r2.py --no-pdf     # opcionális: a .tex források újragenerálása
Kell hozzá: python3 és matplotlib.

## Határok
- Az r2 működési hosszú hatótávú PPN feltevéshez kötött (exp(-phi) ~ 1, homogén sűrűségbecslés). Jelenlegi kimutatást nem állítunk (a Cassini +0,91 sigma-ra van a gamma > 1 oldalon). Nem állítjuk, hogy a TAL igaz.
- A 6 pulzáros korlátok öröklik az A lépés feltevéseit (Gauss-féle független likelihoodok, vezető rendű dipólképlet, publikált GR-alapú tömegek, hat EOS, a H4 mint merev szélső eset).
- A gamma < 1 nem választja szét a TAL H-noV-t egy azonos 1 - gamma-jú, tömeg nélküli Brans-Dicke skalártól.
- A MORE sigma_gamma értékek megjelent szimulációk, nem mérések.
