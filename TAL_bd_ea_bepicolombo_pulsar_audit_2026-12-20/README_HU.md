# (a1) jelölt: Konform lineáris Brans–Dicke + $c_{13}=0$ Einstein–éter audit

**Szerző:** Szabolcsi Dávid (ORCID: `0009-0005-6300-074X`)  
**Dátum:** 2026-12-20  
**Licenc:** CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## Tartalom és 4-szakaszos bizonyítási sorrend

Ez az önálló csomag az **(a1) jelöltet** — a $c_{13}=0$ Einstein–éter (EA) szektorhoz csatolt konform lineáris Brans–Dicke (BD) gravitációt — vizsgálja szigorú négyszakaszos rendben:

1. **0. szakasz — Tiszta BD ($c_i=0$) kontrollkapu:** Egzakt SymPy Einstein $\leftrightarrow$ Jordan transzformáció (mind a dimenziótlan DEF $\varphi_{\rm DEF}$, mind a kanonikus kinetikus $\varphi_{\rm can} = \varphi_{\rm DEF}/\sqrt{4\pi G_*}$ alakban), PPN paraméterek, konform fénykúp-invarianciából $c_T = 1$, kvadratikus kinetikus pozitivitás (6 egészséges szabadsági fok), egzakt Jacobson–Mattingly / Foster sebesség–csatolás oda-vissza ellenőrzés ($< 1{,}1\times 10^{-14}$ mind a 16 Cserenkov-biztos BVP rácsponton), valós 4-EOS nukleáris TOV BD-érzékenységek $s_{\rm NS}^{\rm BD}(M)$ (`SLy4`, `BSk24`, `DD2`, `APR`) két független módszerrel ellenőrizve ($< 5{,}4\times 10^{-5}$), valamint Damour–Taylor időzítési dimenzió- és skálázási egységtesztek.
2. **1. szakasz — Explicit 2D metszet $(\alpha_0^2, c_{14})$, valódi közös likelihood és Első Döntési Kapu:** Cassini + Naprendszer $\alpha_1$ + Shao+2013 izolált MSP-k + PSR J0337+1715 (Voisin+2020) + 4 kettős pulzár (Ding+2020 J1012-javítással és szigorúan szétválasztott `L-Fresh-Obs` / `L-Ant13` J0348 ágakkal), valódi 2D izo-$\Delta\chi^2_{\rm joint}$ kontúrokkal és $\alpha_0^2 \ge 0$ egyoldali profil- valamint Bayesi posteriorokkal ($\alpha_0^2$-ben és $\alpha_0$-ban lapos priorral egyaránt). A $P_{\rm bench}^{\rm a1}$ referenciapont ($\alpha_0^2 = 1{,}20\times 10^{-6}$, $\omega_{\rm BD} = 416\,665$, $1-\gamma_{\rm PPN} = 2{,}40\times 10^{-6}$, $c_{14} = 1{,}50\times 10^{-7}$) mind a 4 EOS-on és mindkét J0348 ágon 90% CL-en belül van (`L-Fresh-Obs`: $\Delta\chi^2_{\rm joint} = 3{,}783$, `L-Ant13`: $1{,}558$ SLy4-en).
3. **2. szakasz — Megfigyelés-specifikus előrejelzések és ortogonális megkülönböztetés:** Élesen elválasztva a publikált korlátoktól. $P_{\rm bench}^{\rm a1}$-en a BepiColombo MORE **$3{,}16\sigma$** formális ($\sigma_\gamma = 7{,}6\times 10^{-7}$) és **$1{,}20\sigma$** konzervatív ($2{,}0\times 10^{-6}$) jelet lát; az SKA J0337+1715 $1{,}90\sigma$ (realisztikus) / $4{,}75\sigma$ (optimista); az SKA J1738+0333 az asztrofizikai és optikai WD-tömeg hibapadló miatt $0{,}13\sigma$-ra korlátozódik. Az (a1) ($\alpha_{\rm BH}=0, \alpha_{\rm NS}\neq 0$) és az (a4) sGB+EA ($d_{\rm BH}\neq 0, d_{\rm NS}=0$) egymást kizáró, ortogonális kísérleti ujjlenyomatot ad.
4. **3. szakasz — 12 fail-hard negatív kontroll:** Ideértve az elutasított referenciapont döntési-kapu regressziós tesztjét és a sérült sebesség–csatolás oda-vissza tesztet.

## Futtatás tiszta kicsomagolásból

```bash
sha256sum -c SHA256SUMS.txt
python3 code/bd_ea_audit.py
python3 code/make_figures.py
python3 code/verify_package.py
```
