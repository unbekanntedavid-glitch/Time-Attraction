# Változásjegyzék — Többcsillagos SGR v3 (R1–R3) + SG01–SG06 Javítókör (2026-12-26) / Revision Summary — Multi-Star SGR v3 (R1–R3) + SG01–SG06 Revision

**Szerző / Author:** Szabolcsi Dávid / David Szabolcsi (ORCID: 0009-0005-6300-074X)  
**Licenc / License:** © 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével / Commercial use only with the author's permission.

## Fő integrációs elemek / Key Integration Items
1. **R1–R3 + SGR01–SGR04 szimbolikus egyesítés (13/13 egzakt racionális ellenőrzés):**
   - Megőrzött SG01/SG03 shift-eliminált páratlan akció ($L_2^{\rm red}[\widetilde w, b]$, gyenge-terű $R_w=R_b=0$ egyenletes és parabolikus gömb) és SG02/SGR04 egyforrású Brown negyedrendű együttható.
   - R1: $\ell=0$ Hesse-operátor egzakt $(E_2 - (\rho+P)/c_s^2)\,\delta h^2$ előjellel, $\delta h^2$ azonossággal, on-shell nyomás-egyezéssel és $\Gamma=2$ Brown/Routh-tanúval.
   - R2: Mind az 5 kovariáns $\ell=2$ metrikaforrás, forrásolt $S, U, K_{\rm sol}^{\rm sourced}$, forrásolt Bianchi/Noether-azonosság és GR Hinderer-határérték.
   - R3: Egzakt racionális szimbolikus bizonyítás (nulla `Float` atom) az egyszeresen könyvelt $C_{h2} = \int dr\,j^2/(2D) \ge 0$ kontaktustagra.
2. **Többcsillagos rács (8 fő csillag) és bitről bitre `G2_hc0.25` regresszió:**
   - Mind a 7 TAL+EA csillag (`G2_hc0.05..0.45`, `G1p8_hc0.20..0.35`) és az azonos kompaktságú tiszta EA kontrollcsillag (`PureEA_same_C_control`) a 6-állapotú SGR v3 háttérmegoldóval (külön utólagos diagnosztikai integrállal) és az SGR v3 `solve_psi2_sgr` + független termodinamikai Brown-ellenőrzéssel fut.
   - A `G2_hc0.25` csillag mind az 5 fő mezőben `0.0` relatív eltéréssel reprodukálja az elfogadott SGR v3 referenciát.
3. **Külön algebrai vs. FD4 profilból derivált $K$-maradékok + őszinte hatókör-közlés:**
   - Minden csillagon külön megjelenik az algebrai kényszer-rekonstrukció és a 4-edrendű 5-pontos $\ln r$-differenciával (FD4) számolt profilmaradék, valamint a külső skalár abszolút maradék.
   - Külön 34/34 SGR v3 benchmark-kapu (`G2_hc0.25`, változatlan küszöbökkel), 32/32 többcsillagos SGR rács-kapu és 24/24 G03 kapu.
   - A tiszta EA kontrollcsillagon ($\alpha_Y=0$, $C_{h2}=0$, $\Delta L_4^{(\ell=0)}=4.62\times 10^{-12}\,{\rm km}$) nyíltan rögzített a mozgó felszíni $|R_+-R_-|$ kvadratúra-héj ($\sim 2\times 10^{-13}\,{\rm km}$) hatóköre.
4. **Szigorú parser, `SR_01`–`SR_11` ledger és 17/17 kombinált külső mutációs sorozat:**
   - Megőrzött SG04 egyforrású `sigma2_from_L4_tot` kiértékelő, szigorú parser (`parse_exact_math_expr`), szigorú `SR_01`–`SR_11` ledger, 23/23 beépített negatív kontroll és SG06 hibabiztos JSON-felülírás.
   - 17/17 külső scratch-mutáció (M1–M10 + A1–A7), beleértve A6-ot a produkciós $C_{h2}$-adatfolyam védelmére.

## v2 dokumentációs pontosítás (P01–P02) / v2 documentation clarification (P01–P02)
- Ez a v2 példány a 2026-12-26-i többcsillagos SGR javítási csomag külön, elkülönített dokumentációs revíziója; a korábbi (v1) csomag változatlanul megmarad. A tudományos megoldó, a mutációs futtató, az eredmény-JSON és a mutációs napló bájtra azonos a v1 példánnyal, ezért a többcsillagos rács és a 17-es mutációs sorozat nem futott újra. / This v2 copy is a separate documentation revision of the 2026-12-26 multi-star SGR revision package; the earlier (v1) package remains unchanged. The scientific solver, the mutation runner, the results JSON and the mutation log are byte-identical to the v1 copy, so the multi-star grid and the 17-case mutation suite were not rerun.
- **P01:** A magyar bevezető hatókörbekezdésben az egyszeresen könyvelt kontaktustag jelölése $C_{h2}>0$ helyett $C_{h2}\ge 0$, mert a $j=0$ tiszta EA kontrollcsillagon a kontaktus nulla. / In the Hungarian introductory scope paragraph, the single-counted contact term is now written $C_{h2}\ge 0$ instead of $C_{h2}>0$, because the contact vanishes on the $j=0$ pure-EA control star.
- **P02:** A 4. szakasz kombinált mutációs pontjának végén a két futásidő külön, egyértelmű címkével szerepel: a fő megoldó futásideje az eredmény-JSON `runtime_seconds` mezőjéből (222.623 s), a kombinált mutációs sorozat külön mért falideje és a munkafolyamatok száma pedig a mutációs naplóból (514.19 s, 8 párhuzamos munkafolyamat). / At the end of the combined-mutation item in Section 4, the two runtimes are now labelled separately: the main solver runtime from the `runtime_seconds` field of the results JSON (222.623 s), and the separately measured combined mutation-suite wall time and worker count parsed from the mutation log (514.19 s, 8 workers).
