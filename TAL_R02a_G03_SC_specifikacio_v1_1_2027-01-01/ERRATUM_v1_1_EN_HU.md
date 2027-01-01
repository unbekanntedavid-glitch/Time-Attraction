# Erratum / Hibajegyzék — G03-SC specification v1.1

## EN
This erratum belongs to the separate v1.1 copy. It does not modify the delivered v1.0 package.

1. SC-R1. The v1.0 text identified npp as n''. In inputs/tal_sgr_bvp_core.py, nu' = n and n' = npp. The name npp denotes n', not n''. Guaranteed: n is in C¹ and nu is in C². Extra smoothness is not excluded.
2. SC-R1. For the other components, guaranteed regularity is separated from sharpness. A nonzero jump requires an actually nonzero component of [M']Y(t_k). A nonzero O(h) leading coefficient of a straddling stencil is tied to that jump and to the stencil position.
3. SC-R1. The read-only verifier checks EOS identities, table continuity, the sound-speed jump and widths. It does not prove the background → M → component-jump chain. Section 3.2 as a whole is not described as symbolically verified.
4. SC-M1. Long filenames in the v1.0 PDF file lists ran off the page. The v1.1 lists use one breakable filename per line.
5. SC-R2. The operative supplement dated 18:58 CET = 17:58 UTC records new methodological decisions for the candidate point set, FD4, FD4 Y-values, P05 and P08. These decisions are not presented as already fixed in v1.0.

The fresh read-only verifier logs are NOT a G03-SC numerical validation. Original G03 remains FAIL. No candidate computation is started.

## HU
Ez a hibajegyzék a külön v1.1 példányhoz tartozik. Az átadott v1.0 csomagot nem módosítja.

1. SC-R1. A v1.0 szöveg az npp nevet n''-ként azonosította. Az inputs/tal_sgr_bvp_core.py szerint nu' = n és n' = npp. Az npp az n' mennyiséget jelöli, nem az n'' mennyiséget. Garantált: n eleme C¹-nek és nu eleme C²-nek. A többletsimaság nincs kizárva.
2. SC-R1. A többi komponensnél a garantált regularitás és az élesség különválik. A nemzérus ugráshoz a [M']Y(t_k) megfelelő komponensének ténylegesen nemzérusnak kell lennie. A törést átlépő sablon nemzérus O(h) vezető együtthatója ehhez az ugráshoz és a sablon helyzetéhez kötött.
3. SC-R1. A csak olvasó ellenőrző az EOS-azonosságokat, a tábla folytonosságát, a hangsebességugrást és a szélességeket ellenőrzi. Nem bizonyítja a háttér → M → komponensenkénti ugrás láncot. A 3.2 szakasz egészét nem nevezzük szimbolikusan ellenőrzöttnek.
4. SC-M1. A v1.0 PDF-ek fájllistáinak hosszú fájlnevei kifutottak a lapról. A v1.1 listák soronként egy tördelhető fájlnevet használnak.
5. SC-R2. A 18:58 CET = 17:58 UTC időbélyegű operatív kiegészítés új módszertani döntéseket rögzít a jelölt-pontkészletről, az FD4-ről, az FD4 Y-értékeiről, a P05-ről és a P08-ról. Ezeket a döntéseket nem állítjuk a v1.0-ban már rögzítettnek.

A friss, csak olvasó ellenőrző naplói NEM a G03-SC numerikus validációja. Az eredeti G03 továbbra is FAIL. Jelöltszámítás nem indul.
