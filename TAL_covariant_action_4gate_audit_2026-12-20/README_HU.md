# TAL kovariáns hatások 4 kapus auditja (2026-12-20)

**Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)  
**Licenc:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

## Tartalom és módszertan

Ez az önállóan futtatható csomag 13 konkrét kovariáns mikroszkopikus Idővonzási Törvény (TAL) hatásjelöltet vizsgál két szerkezeti családban — **(a) család** (nem-EA csatolási csatornák) és **(b) család** (közös eredetű algebrai relációk $(c_{14}, c_1, c_2)$ között a $c_{13} = 0$ szeleten) — szigorú soros **4 kapus szűrővel**:

1. **1. kapu — Konzisztens dinamika:** fizikai terjedő szabadsági fokok, elsődleges/másodlagos kényszerek, a kinetikus mátrix pozitív sajátértékei (egyetlen kinetikus tag előjele önmagában nem elégséges szellemmentességi bizonyítás), valamint pozitív négyzetes hangsebességek ($c_s^2, c_v^2 > 0$).
2. **2. kapu — Megfigyelési (anyaghoz csatolt Jordan-metrika $\tilde{g}_{\mu\nu}$) $c_T / c_\gamma$ arány:** GW170817 ($|c_T/c_\gamma - 1| \lesssim 10^{-15}$); a pontos $c_T/c_\gamma = 1$ egy e korláttal összhangban álló modellválasztás, nem kényszeríti ki önmagában a GW170817.
3. **3. kapu — Valódi megkülönböztethetőség az általános $c_{13} = 0$ Einstein–éter (EA) elmélettől nehéz numerika ELŐTT:** a $(c_{14}, c_1, c_2)$ paramétertér szűkítései az általános $c_{13} = 0$ EA részhalmazai (szűkebb falszifikálhatóság, de pozitív megkülönböztetésre alkalmatlanok), ezért a 3. kapun tisztán kiesnek.
4. **4. kapu — Együttes korlátok és mérhetőség EGYETLEN konkrét paraméterpontban:** közvetlenül az adott jelölt saját előrejelzésére számítva (soha nem átvéve automatikusan a tiszta EA pulzárkorlátokat új mező/csatolás mellett), a javított Ding+2020 PSR J1012+5307 hibabontással ($\sigma_{\rm obs} = 4{,}0\,\mathrm{fs\,s^{-1}}$, $\sigma_{\rm astro} = 4{,}6054\,\mathrm{fs\,s^{-1}}$) és szétválasztott PSR J0348+0432 ágakkal (`L-Ant13`, `L-Fresh-Obs`), élesen elválasztva a **kapukon való átjutást** a **mérhetőségtől / SNR-től**.

## Fő eredmények

- **11/11 SymPy szimbolikus bizonyítás** és **8/8 fail-hard negatív kontroll** PASS.
- **3 jelölt jut át az 1–4. kapun** (mindegyik új kovariáns mezőt vagy csatolást igényel a régi `S_micro` / `S_TAL-EA` hatásokhoz képest):
  - **(a1) Konform lineáris skalár–tenzor (Brans–Dicke) + $c_{13} = 0$ EA:** az $\alpha_0^2 = 1{,}5\times 10^{-6}$ ($\omega_{\rm BD} = 333\,331{,}8$), $c_{14} = 0$ pont túléli mind az `L-Ant13` ($\Delta\chi^2 = 1{,}58$), mind az `L-Fresh-Obs` ($\Delta\chi^2 = 3{,}32$) ágat, és $1 - \gamma_{\rm PPN} = 3{,}00\times 10^{-6}$ jelet ad (3,95 sigma BepiColombo/MORE formális, 1,50 sigma konzervatív).
  - **(a4) Eltolás-szimmetrikus lineáris skalár–Gauss–Bonnet (sGB) + $c_{13} = 0$ EA:** a $\sqrt{\alpha_{\rm GB}} = 1{,}0\,\mathrm{km}$, $c_{14} = 0$ pont pontosan GR-t ad a Naprendszerben és az NS-pulzárokban ($d_{\rm NS} = 0$), túléli az LVK O3 korlátot ($< 1{,}18\,\mathrm{km}$), és $d_{\rm BH}(5\,M_\odot) = 0{,}0367$ fekete-lyuk skalártöltést ad (0,85 sigma LVK O3; ~3250 sigma ET/CE BH–NS; 38,9x GR dipólus 1 napos BH–pulzár rendszerben).
  - **(a2-masszív) Konform kvadratikus masszív DEF ($m_\varphi \neq 0, \alpha_0 = 0$) + $c_{13} = 0$ EA:** feltételes átjutás $\beta_0 = -6{,}0, m_\varphi = 10^{-13}\,\mathrm{eV}$ ponton ($\lambda_\varphi = 1973\,\mathrm{km}$, bináris pulzár Yukawa-elnyomás $< 10^{-180}$, GW aktiválás $f_{\rm act} = 48{,}4\,\mathrm{Hz}$); pontos árapály/GW170817 SNR külön nemlineáris masszív-DEF BVP-t igényel.
- **A (b) család minden jelöltje** kiesik az 1. (b1, b4-Bumblebee) vagy a 3. kapun (b2, b3, b4-GP, b5).

## Reprodukálhatóság (tiszta környezetben)

```bash
sha256sum -c SHA256SUMS.txt
python3 code/verify_package.py
```
