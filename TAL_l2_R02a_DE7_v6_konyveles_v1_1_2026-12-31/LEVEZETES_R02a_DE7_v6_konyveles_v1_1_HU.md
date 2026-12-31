> **© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**

# TAL R02a — DE7 $O(v^6)$ EH + éter + GHY bulk/perem akciókönyvelés mindkét KA-2 szintre párhuzamosan

**Verzió:** v1.1 (szűk javított munkapéldány) | **Dátum:** 2026-12-31 | **Státusz:** javítva, célzott auditra vár
**Besorolás:** Report / Technical note, nem lektorált (belső kontroll, nem független validáció)
**Egyedüli szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
**AI-közreműködési nyilatkozat:** A szimbolikus (SymPy) és numerikus (NumPy/SciPy) kód, valamint a dokumentáció szövegezése mesterséges intelligencia (Grok Bot) közreműködésével készült, a szerző irányítása és ellenőrzése mellett. Az AI nem humán szerző és nem független lektor.
**Elhatárolás:** A dokumentum a `KA-2` 1. és 2. szintjét párhuzamosan vizsgálja ágválasztás, rangsorolás és új `D`-szám (`D9`) bevezetése nélkül. A fizikai szerzői döntések (`D1`–`D8`, `KA-1/KA-2`, `P15`, I./II. SI-konvenció, `G03`-kritérium, `K3` mezőosztály) a szerzőé maradnak. A `DE7` **részben elvégzett, nem lezárt**; a `DE6` továbbra is **részben elvégzett, nem lezárt**; a `G03` változatlanul **FAIL**. A v1.1 a 2026-12-31 04:39-es célzott, csak olvasó audit BK-01–BK-04 pontjait és egy jelölési pontosítást rendezi; nem új csillagszámítás, nem új fizikai levezetés, és nem a DE7 egészének lezárása.

---

## 1. Kiinduló bázis, cél és módszertan (háromszoros belső kontroll)

- **Források (kizárólag a szerző saját anyagai):** `KA-2 szintek v1.1` (célzott audit által elfogadva 2026-12-31), `KA v2`, `DE v2.1`, `M1 v2`, `M3 v2`, `M4 v2`, `A12 perem v2`, `M5-d v1.1` (`inputs/m5d_reference_star_v1_1.json`), `inputs/tal_sgr_bvp_core.py`.
- **Kanonikus `v1.1` SLy4 referencia-csillag:** $G_0 = 0.9999942603721402$, $m_0 = 2.0672750533\;\mathrm{km}$ ($1{,}40\,M_\odot$), $M_{\mathrm{metric}} = 2.0672673224\;\mathrm{km}$, $R = 11.7060742775\;\mathrm{km}$, $a = -7.571084e-11\;\mathrm{km}$, $\Pi_{w,0}^{\mathrm{tot}} = 2.321136e-07$.
- **4D kovariáns TAL-akció (`M1 v2` §3.1):**
  $$S_{4\mathrm{D}} = \frac{1}{16\pi G_s}\int_{\mathcal{M}}\Bigl(R[g] + K_{\mathrm{ae}} + \lambda_{\mathrm{ae}}(g_{\mu\nu}u^\mu u^\nu + 1)\Bigr)\sqrt{-g}\,d^4x + S_\phi + S_{\mathrm{mat}} + B_{\mathrm{GHY}} + B_{\mathrm{ae,ct}},$$
  ahol $K_{\mathrm{ae}} = -c_1 I_1 - c_2 I_2 - c_3 I_3 + c_4 I_4$ és $B_{\mathrm{GHY}}(\Sigma_{r_m}) = \frac{1}{8\pi G_s}\int_{\Sigma_{r_m}}(K - K_0)\sqrt{|\gamma|}\,d^3x$.
- **Három belső kontroll-útvonal (egyik sem külső, független validáció):**
  1. **A módszer (SymPy, egzakt racionális aritmetika, 0 Float atom):** a hiperfelületi divergencia-azonosság $K\sqrt{|\gamma|} = \sqrt{g^{rr}}\,\partial_r\sqrt{|\gamma|} + \sqrt{g^{rr}}\sum_{a\in\{t,\theta,\varphi\}} \partial_a\!\left[(g^{ar}/g^{rr})\sqrt{|\gamma|}\right]$. A bulk EH + éter sűrűséget egyetlen függvény, a `compute_4d_bulk_eh_and_aether` állítja elő.
  2. **B módszer (külön SymPy GHY-útvonal, 0 Float atom):** közvetlen 4D Christoffel-szimbólumokból számított $K = \nabla_\mu n^\mu = \partial_\mu n^\mu + \Gamma^\mu_{\mu\nu} n^\nu$. Az A és B módszer a **GHY** tagban minden vizsgált metrikán **algebrailag azonos** ($0$ maradék). A B módszer GHY-keresztellenőrzés, **nem** második bulk-implementáció.
  3. **C útvonal (tiszta NumPy/SciPy numerikus GHY-ellenőrzés):** centrális véges differenciák és 16 pontos Gauss–Legendre szögi kvadratúra a kalibrált `v1.1` SLy4 csillagon ($r_{\max} = 2400 R$). A C útvonal **nem számol bulkot**.

---

## 2. 1. szint (KA-2 1. szint / DE 7. feladat): $\tilde{t} = t + v^3\chi(r)P_3(\theta)$

### 2.1 GHY-peremtag (radiális + $t,\theta,\varphi$ tangenciális + tényleges $\partial_r\sqrt{|\gamma|}$) — `13/13` tárolt belső ellenőrzésflag
Az `M1 v2` §3.2 általános $(r,\theta)$-függő $A(r,\theta), L_2(r,\theta), B(r,\theta), C_\varphi(r,\theta)$ metrikán (amely magában foglalja az $l=2$ Regge–Wheeler $H_0, H_2, K_{\mathrm{RW}}$ perturbációkat is):

1. **Konzisztens 4D kovariáns átírás ($\tilde{g} = J^T g J$, megtartva $\tilde{g}_{\tilde{t}r}^{(3)}, \tilde{g}_{r\theta}^{(4,6)}, \tilde{g}_{rr}^{(6)}$ és $\tilde{u}^{\tilde{t}}$):**
   - **Tényleges metrika-derivált:** $\det\tilde{\gamma}(r,\theta) \equiv -A(r,\theta)B(r,\theta)C_\varphi(r,\theta) \equiv \det\gamma(r,\theta)$, így $\partial_r\sqrt{|\tilde{\gamma}|} - \partial_r\sqrt{|\gamma|} \equiv 0$ (közvetlenül a metrikából differenciálva).
   - **Tangenciális tagok ($t, \theta, \varphi$):**
     - $t$-irány: $\tilde{g}^{\tilde{t}r}/\tilde{g}^{rr} = v^3 \chi'(r) P_3(\theta) \neq 0$, de stacionaritás ($\partial_{\tilde{t}} = 0$) miatt $\partial_{\tilde{t}}\!\left[(\tilde{g}^{\tilde{t}r}/\tilde{g}^{rr})\sqrt{|\tilde{\gamma}|}\right] \equiv 0$.
     - $\theta$-irány: $\tilde{g}^{\theta r} \equiv 0 \Rightarrow$ tangenciális $\theta$-tag $\equiv 0$.
     - $\varphi$-irány: $\tilde{g}^{\varphi r} \equiv 0$ (és $\partial_\varphi = 0$) $\Rightarrow$ tangenciális $\varphi$-tag $\equiv 0$.
   - **Összesített GHY-eredmény (A és B módszer egyezően):** $\tilde{K}\sqrt{|\tilde{\gamma}|} - K\sqrt{|\gamma|} \equiv 0$ **egzaktul minden $v$-rendben**.
   - **$O(v^6)$ feletti rendek metrika-kontrollja:** $\tilde{g}_{\mu\nu}$ és $\tilde{g}^{\mu\nu}$ egzakt legfeljebb 6. fokú polinom $v$-ben, tehát $O(v^8)+$ metrika-csonkítási hiba **nem lép fel** ($0$).

2. **Naiv $O(v^3)$-csonkítás ($g_{\mathrm{naiv}}$: csak $\tilde{g}_{\tilde{t}r}^{(3)}$ megtartva, $\tilde{g}_{r\theta}^{(4,6)}$ és $\tilde{g}_{rr}^{(6)}$ elhagyva):**
   - **Tényleges $\partial_r\sqrt{|\gamma|}$:** $\det\gamma_{\mathrm{naiv}} = -ABC_\varphi$, így $\partial_r\sqrt{|\gamma_{\mathrm{naiv}}|} - \partial_r\sqrt{|\gamma|} \equiv 0$.
   - **ÚJ eredmény — hamis $O(v^4)$ és $O(v^6)$ tangenciális $\theta$-maradék:** mivel $g_{\mathrm{naiv}}^{\theta r} \neq 0$,
     $$\frac{g_{\mathrm{naiv}}^{\theta r}}{g_{\mathrm{naiv}}^{rr}} = -\frac{A\,\tilde{\mathcal{A}}\,v^3\chi' P_3}{B} = -\frac{A\chi' P_3 A_1 Q_1}{B}\,v^4 - \frac{A\chi' P_3 (A_3 - \chi) Q_3}{B}\,v^6.$$
     Ezért már **$O(v^4)$-ben** megjelenik egy lokálisan nem nulla tangenciális GHY-maradék (és $O(v^6)$-ban egy további is). Az $S^2$-integrálok:
     - $\epsilon_2 = 0$ gömbszimmetrikus $L_2(r)$ mellett a tangenciális rész $S^2$-integrálja $0$, míg a radiális $O(v^6)$ maradék $S^2$-integrálja **nem nulla**:
       $$\int_{-1}^{1} \Delta_{\mathrm{naiv,rad}}^{(6)}\,d\mu = -\frac{e^{3\nu}(\chi')^2 r(r\nu' + 2)}{7 e^{3\lambda}}\,v^6.$$
     - $\epsilon_2 H_2 \neq 0$ ($l=2$ Regge–Wheeler $L_2(r,\theta)$) mellett parciális integrálással **még az $S^2$-re integrált tangenciális GHY-maradék is NEM NULLA**:
       $$\int_{-1}^{1} \Delta_{\mathrm{naiv,tang}}^{(4,\epsilon_2)}\,d\mu = -\frac{6}{35}\,\frac{A_1 H_2 \chi' e^{3\nu}}{e^\lambda}\,v^4\epsilon_2, \qquad \int_{-1}^{1} \Delta_{\mathrm{naiv,tang}}^{(6,\epsilon_2)}\,d\mu = +\frac{4}{35}\,\frac{(A_3 - \chi) H_2 \chi' e^{3\nu}}{e^\lambda}\,v^6\epsilon_2.$$

### 2.2 Gömbi háttérű bulk EH ($R\sqrt{-g}$) és éter ($K_{\mathrm{ae}}\sqrt{-g}$) $O(v^6)$ részfeladat — `5/5` tárolt belső ellenőrzésflag
Gömbi, sztatikus háttéren ($B = r^2$, $C_\varphi = r^2\sin^2\theta$, $e^{\nu(r)}, e^{\lambda(r)}$) általános $(c_1, c_2, c_3, c_4)$ csatolásokkal. Ebben a bulk-metrikában **nincs** $H_0$, $H_2$, $K_{\mathrm{RW}}$ vagy $\epsilon_2$; az $O(v^6,\epsilon_2^1)$ bulk **nyitott**. A bulkot egyetlen függvény, a `compute_4d_bulk_eh_and_aether` számolja:
- **Konzisztens 4D átírás:** minden egyes rendben ($O(v^0)$–$O(v^6)$) egzaktul:
  $$\left[\sqrt{-\tilde{g}}\,R[\tilde{g}] - \sqrt{-g}\,R[g]\right]_{O(v^k)} \equiv 0, \qquad \left[\sqrt{-\tilde{g}}\,K_{\mathrm{ae}}[\tilde{g},\tilde{u}] - \sqrt{-g}\,K_{\mathrm{ae}}[g,u]\right]_{O(v^k)} \equiv 0 \quad (k=0,\dots,6).$$
- **Naiv $O(v^3)$-csonkítás:** mind $O(v^4)$-ben, mind $O(v^6)$-ban **nem nulla hamis bulk EH-maradékot** termel ($g_{\mathrm{naiv}}\cdot g_{\mathrm{naiv}}^{-1} = I + O(v^7)$ ellenőrizve).
- **Speciális gyökfüggvény $v^8$-együtthatója (BK-02):** a $-\frac{5}{128}\Sigma_2^4$ a **speciális** $\sqrt{1 + \Sigma_2 v^2}$ gyökfüggvény $v^8$-együtthatója, **nem** a tényleges, $v$ és $v^3$ tagokat is tartalmazó $\Sigma$ $v^8$-együtthatója. A tényleges $\Sigma$ magasabb rendű részeinek keresztszorzatai ebbe a kontrollba nem kerülnek bele. A numerikus `special_sqrt_unit_amplitude_Ov8_illustration` $\Sigma_2 \approx 1$ feltételezésű **egységamplitúdós illusztráció** ($v = 10^{-2}$-nél $3.906e-18$, $v = 10^{-1}$-nél $3.906e-10$): nem olvas ki csillagprofilból $\Sigma_2$-t, és **nem** csillagra igazolt $O(v^8)$-hibakorlát. A tényleges $\Sigma$ $O(v^8)$ csonkítása nyitott.

### 2.3 $K_0$-kivonás, éter-ellentagok, belső $\Sigma_j$ felületek, időbeli peremek és Hayward-saroktagok
- **$K_0$-kivonás, feltételesen a kovarianciából:** `(Ref-Mink)` alatt $K_0 = 2/r_m$ és $\sqrt{|\tilde{\gamma}|} \equiv \sqrt{|\gamma|}$. `(Ref-kov)` alatt az indukált 3-metrikák izometriája ($\det J_{3,\mathrm{bdy}} = 1$) önmagában nem rögzíti $K_0[\gamma]$-t: az elfogadott `M1 v2` §3.3 szerint a következtetés csak akkor áll, **ha** az érintett 3-geometriákon létezik és rögzítve van egy izometria-/diffeomorfizmus-kovariáns $K_0[\gamma]$ előírás. Ez a `D4` szerzői döntéshez kötött feltétel, amelyet ez a jegyzet nem választ el.
- **Éter-peremfunkcionál, feltételesen a kovarianciából:** $\tilde{n}_\mu = n_\mu$ és $\tilde{n}_\mu \tilde{u}^\mu \equiv n_\mu u^\mu = L_2 u^r$. A rögzített, kovariáns éter-peremfunkcionál 1. szintű invarianciája feltételes elméleti következtetés. Az $n\cdot u$ megőrzését ellenőrző flag **nem** minden lehetséges ellentag tételes könyvelése.
- **Időbeli peremek ($\Sigma_{t_1}, \Sigma_{t_2}$) és Hayward-saroktagok ($\mathcal{C}_{1,2}$):**
  $$m_\mu n^\mu = -\frac{\tilde{g}^{\tilde{t}r}}{\sqrt{-\tilde{g}^{\tilde{t}\tilde{t}}\,\tilde{g}^{rr}}} = -\frac{\sqrt{A}}{L_2}\,\chi'(r_m) P_3(\theta)\,v^3 + O(v^5).$$
  Egyetlen időmetszeten a lokális saroktag $O(v^3)$-ban nem nulla ($S^2$-integrálja $0$). A kódbeli sarokpár $\operatorname{asinh}(m\cdot n) + (-\operatorname{asinh}(m\cdot n))$ **előjeles párosítási érv** stacionárius, megfelelően párosított felső/alsó metszetekre; **nem** az időperem-akció közvetlen kiszámítása, és önmagában nem rögzíti a két összehasonlított tartomány időmetszeteinek, orientációinak és sarokmértékeinek könyvelését.
- **Belső $\Sigma_j$ határfelületek (5 SLy4 EOS-töréspont + $r=R$ felszín):** szakaszonkénti integrálással mindegyik sima tartományon fennáll az 1. szintű bulk+GHY invariancia a vizsgált gömbi háttéren. Az interfész-tábla a **gömbi háttér** $K$-nyomának és háttérderiváltjainak extrapolált ugrásait adja: $\max_j |[\![ K\sqrt{|\gamma|}/\sin\theta]\!]_{\Sigma_j}| = 3.397e-11 < 10^{-8}$. Ez **nem** a perturbált Izrael-feltétel, és **nem** az $A_3$ illeszkedésének lezárása; $A_3(r)$ simasága a $\Sigma_j$-ken továbbra is EOS-függő (nyitott).

---

## 3. 2. szint (KA-2 2. szint / DE 6. feladat — NYITVA MARAD): közvetlen $K_{\mathrm{ext}}\sqrt{|\gamma_{\mathrm{ext}}|}$ — `7/7` tárolt belső ellenőrzésflag

A kibővített metrikaosztályon ($g_{\theta\theta} = B - A\mathcal{A}^2 + \Delta_{\theta\theta}$, $g_{tr} = \epsilon_r$, $g_{r\theta} = \epsilon_{r\theta}$) a közvetlen $K_{\mathrm{ext}}\sqrt{|\gamma_{\mathrm{ext}}|}$ kiszámítása (A és B módszer $O(s^2)$-ig **algebrailag azonos**, $0$ maradék):
1. **Lineáris $\Delta_{\theta\theta}$ radiális GHY-eltolódás:** $\Delta_{\mathrm{rad},\Delta_{\theta\theta}}(K\sqrt{|\gamma|}) = \frac{1}{L_2}\,\partial_r\!\left(\frac{\sqrt{ABC_\varphi}}{2B}\,\Delta_{\theta\theta}\right)$.
2. **Lineáris $(\epsilon_r, \epsilon_{r\theta})$ tangenciális $\theta$-eltolódás:** $\Delta_{\mathrm{tang},\epsilon}(K\sqrt{|\gamma|}) = \frac{1}{L_2}\,\partial_\theta\!\left(-\frac{\mathcal{A}\epsilon_r + \epsilon_{r\theta}}{B}\,\sqrt{ABC_\varphi}\right)$ ($\epsilon_2 H_2 \neq 0$-nál $S^2$-integrálja is nem nulla).
3. **Kvadratikus $(\epsilon_r, \epsilon_{r\theta})^2$ radiális GHY-eltolódás:** $\Delta_{\mathrm{rad},\epsilon^2}(K\sqrt{|\gamma|}) = \frac{A(\mathcal{A}\epsilon_r + \epsilon_{r\theta})^2 - B\epsilon_r^2}{2 A B L_2^3}\,\partial_r\sqrt{ABC_\varphi}$.
4. **$K_0$-kivonás:** a gépi $K_0$-válasz itt **csak Ref-Minkre** készült: $\Delta(K_0\sqrt{|\gamma|}) = \frac{2}{r}\frac{\sqrt{ABC_\varphi}}{2B}\Delta_{\theta\theta}$. A v1.0-ban a két D4 opcióra tett általános következtetést **visszavonjuk, mert nem igazolt**: az adott $J_3$-leképezés eltéréséből önmagában nem következik egy meg nem adott $K_0[\gamma_{\mathrm{ext}}]$ nem nulla változása. A 2. szinten **nincs explicit bulk-akció-összevetés**.
5. **Éter-normálvetület és saroktag:** $n_\mu u^\mu$ eltolódik $O(\epsilon^2)$-ben; a Hayward-sarok $m\cdot n$ eltolódik $O(\epsilon_r)$-ben. A sarokpár összege itt is előjeles párosítási érv, nem az időperem-akció közvetlen kiszámítása.
6. **Hatókör a 2. szintre:** a közvetlen $K_{\mathrm{ext}}\sqrt{|\gamma_{\mathrm{ext}}|}$ lokális geometriai peremválasza önmagában nem számítja ki az összes bulk/perem tag eredőjét. A 2. szintű állítások csak az adott $J_3$-leképezésre és sor rendre érvényesek. A **DE 6. feladat továbbra is részben elvégzett, nem lezárt**, mert `K3`, `P15`, `D3`–`D5` és a $\delta_q B_{\mathrm{rem}}$ tényleges fizikai értéke a szerző döntése.

---

## 4. Numerikus eredmények a `v1.1` SLy4 referencia-csillagon (C útvonal) — `4/4` tárolt belső ellenőrzésflag

### 4.1 1. szintű külső minta ($r_{\max} = 2400 R = 28094.58\;\mathrm{km}$)
| $\eta$ | $\chi'(r_{\max})$ | $\max|\tilde{K}\sqrt{|\tilde{\gamma}|}-K\sqrt{|\gamma|}|$ (FD) | $\int_{S^2}\Delta_{\mathrm{naiv,rad}}^{(6)}$ (analit.) | $\Delta B_{\mathrm{GHY,naiv}}^{(6)}$ | $\Delta_{\mathrm{naiv,tang}}^{(4)}$ skála | Hayward $|m\cdot n|$ (1 metszet) |
|---:|---:|---:|---:|---:|---:|---:|
| `0.0` | `-0.000000e+00` | `0.000e+00` | `-0.000000e+00` | `-0.000000e+00` | `0.000000e+00` | `0.000000e+00` |
| `0.5` | `-1.347428e-15` | `0.000e+00` | `-1.456766e-26` | `-3.641936e-27` | `9.911785e-20` | `1.347230e-15` |
| `1.0` | `-2.694856e-15` | `0.000e+00` | `-5.827065e-26` | `-1.456774e-26` | `1.982357e-19` | `2.694459e-15` |

- **Mesterséges radiális GHY-alteszt** ($\chi'_{\mathrm{test}} = 1.0e-03$, FD + 16 pontos Gauss–Legendre, az SLy4 csillag $r_{\max} = 2400 R$ geometriáján). A `ksq_direct` a $t$–$\theta$ és $r$–$\theta$ keverést minden sugáron nullázza, miközben $C_r = \chi'_{\mathrm{test}} P_3(\theta)$. Ez **nem** az egész 1. szintű diffeomorfizmus feloldható amplitúdójú keresztellenőrzése, és a tangenciális maradékot sem teszteli.
  - a mesterséges radiális alteszt „tilde” és „orig” ágának maximális eltérése: `0.000e+00`,
  - a mesterséges radiális naiv $O(v^6)$ $S^2$-maradék analitikus vs. FD+kvadratúra: $-0.008023774233$ vs. $-0.008023772207$ (relatív eltérés: **`2.525e-07`**).
- **Kis $\eta$-minták felbontási korlátja (BK-01b):** a referencia-$a$-hoz kötött $\eta = 0.5$ és $\eta = 1.0$ sorban az analitikus naiv radiális maradék nem nulla ($-1.456766e-26$, illetve $-5.827065e-26$), a numerikus `s2_naive_rad_Ov6_quad_num` viszont `0.0`. Ez **felbontási korlát**, nem kvantitatív validálás, és **nem cáfolja** az analitikus nem nulla értéket.
- **Tangenciális számskála (BK-01c):** a v1.0 837. sorában (a v1.1-ben a 845. sor) `A1_v = -bg.Mmetric/rv` dimenziótlan, miközben az SI v4 §1.2/3 és §3.2 szerint $A_1$ és $A_3$ hosszúságdimenziójú (geometriai koordinátaidő). Ez minta, nem a referenciacsillag számított $A_1$-profilja. Az egységek rendezése nem egyértelmű új definíció nélkül, ezért a csillagérték-értelmezést **visszavonjuk**: a táblázat $\Delta_{\mathrm{naiv,tang}}^{(4)}$ skála oszlopa **dimenziósan nem rendezett mintaérték, nem közölt csillagérték**.

### 4.2 Belső $\Sigma_j$ SLy4 EOS-töréspontok és csillagfelszín (gömbi háttér extrapolált ugrásai)
| Felület | $r_j$ [km] | $[\![ K\sqrt{|\gamma|}/\sin\theta ]\!]$ | $[\![ \nu' ]\!]$ | $[\![ \lambda' ]\!]$ |
|---|---:|---:|---:|---:|
| `Sigma_EOS_1` | `11.689733` | `+3.553e-15` | `-3.469e-18` | `+1.932e-15` |
| `Sigma_EOS_2` | `11.304430` | `+1.990e-13` | `-4.857e-17` | `+1.653e-12` |
| `Sigma_EOS_3` | `11.230337` | `-5.077e-12` | `+6.480e-14` | `-5.255e-11` |
| `Sigma_EOS_4` | `10.756844` | `-3.397e-11` | `+5.072e-13` | `-2.897e-11` |
| `Sigma_EOS_5` | `8.479087` | `+1.066e-14` | `-1.735e-17` | `+1.249e-16` |
| `Sigma_R_surface` | `11.706074` | `-1.066e-14` | `+2.776e-17` | `+1.071e-14` |

### 4.3 2. szintű geometriai GHY válaszegyütthatók ($r_{\max} = 2400 R$)
*Figyelmeztetés: ezek geometriai variációs válaszegyütthatók, **nem** levezetett fizikai $\delta_q B_{\mathrm{rem}}$. A $2 r_{\max} = 56189.16\;\mathrm{km}$ csak vezető aszimptotikus geometriai súly.*
- Háttér $K\sqrt{|\gamma|}/\sin\theta = 56182.954730$, $K_0^{\mathrm{Ref-Mink}}\sqrt{|\gamma|}/\sin\theta = 56185.021845$, $B_{\mathrm{GHY,bg}}^{\mathrm{Ref-Mink}} = -1.033564$.
- $\partial B_{\mathrm{GHY,csupasz}}/\partial(\Delta_{\theta\theta}/r^2) = 14045.819300$, $\partial B_{\mathrm{GHY,Ref-Mink}}/\partial(\Delta_{\theta\theta}/r^2) = -0.516782$.
- Kvadratikus Taylor-együttható $c_r = -14045.819300$ és $c_{r\theta} = 1.779255e-05$, ahol $B_{\mathrm{GHY}} = B_0 + c\,\epsilon^2 + \ldots$; a második derivált $2c$. A szimbolikus kód a kvadratikus radiális részt $\tfrac12\partial^2/\partial s^2$ alakban emeli ki ($s$ a könyvelési paraméter, a metrikában $s\,\epsilon_r$ és $s\,\epsilon_{r\theta}$ szerepel). A gömbi háttéren a kód képlete szerint a $K\sqrt{|\gamma|}/\sin\theta$ kvadratikus együtthatója $\epsilon_r^2$-re $-1/(2 e_N^2 e_L^2)$, $\epsilon_{r\theta}^2$-re $+1/(2 r^2 e_L^2)$ szorosa a háttérnek; az $S^2$-integrál és az $1/(8\pi G_s)$ szorzó után a tárolt $c_r = -(1/(4G_s))\,[K\sqrt{|\gamma|}/\sin\theta]/(e_N^2 e_L^2)$ és $c_{r\theta} = +(1/(4G_s))\,[K\sqrt{|\gamma|}/\sin\theta]/(r^2 e_L^2)$. A szám tehát kvadratikus Taylor-együttható, nem második derivált. A számértékek a v1.0-hoz képest változatlanok. JSON: `quadratic_taylor_coeff_B_GHY_eps_r`, `quadratic_taylor_coeff_B_GHY_eps_rth`.

---

## 5. Hatókör szétválasztása (BK-03), státusz és hitelességi rések

A főállítás nem a DE7 egészének lezárása. A DE7 **részben elvégzett, nem lezárt**. A csomag státusza: **javítva, célzott auditra vár**.

| Csoport | Mi tartozik ide | Hatókör |
|---|---|---|
| (1) Explicit GHY-számítás (A/B) | 1. szint: $K\sqrt{|\gamma|}$ radiális és $t,\theta,\varphi$ tangenciális tagjai, metrikából differenciált $\partial_r\sqrt{|\gamma|}$; 2. szint: közvetlen $K_{\mathrm{ext}}\sqrt{|\gamma_{\mathrm{ext}}|}$ $O(s^2)$-ig | A és B a GHY-ban algebrailag azonos. Ez GHY-eredmény, nem bulk-eredmény. |
| (2) Gömbi háttérű bulk EH + éter részfeladat | 1. szintű bulk, $B=r^2$, $C_\varphi=r^2\sin^2\theta$, $e^{\nu(r)}$, $e^{\lambda(r)}$, általános $c_1,c_2,c_3,c_4$ | Nincs benne $H_0$, $H_2$, $K_{\mathrm{RW}}$, $\epsilon_2$. Az $O(v^6,\epsilon_2^1)$ bulk nyitott. Egyetlen függvény számolja: `compute_4d_bulk_eh_and_aether`. A B módszer csak GHY-keresztellenőrzés. A C útvonal nem számol bulkot. |
| (3) Kovarianciából feltételesen következő állítások | 1. szinten a rögzített, kovariáns $K_0$- és éter-peremfunkcionál invarianciája | A `(Ref-kov)` létezési/rögzítési feltételei az elfogadott `M1 v2` §3.3 szerint megmaradnak. Az $n\cdot u$ megőrzése nem minden ellentag tételes könyvelése. |
| (4) Még nem számolt részek | 2. szintű explicit bulk-akció-összevetés; 2. szintű $K_0$ nem Ref-Mink előírásra; időperem-akció közvetlen kiszámítása; perturbált Izrael-feltétel; $A_3$ illeszkedése; tényleges $\Sigma$ $O(v^8)$ csonkítása; $O(v^6,\epsilon_2^1)$ bulk | A 2. szintű $K_0$-válasz csak Ref-Minkre készült. A két D4 opcióra tett általános következtetés nem igazolt, visszavonva. A sarokpár-kiejtés előjeles párosítási érv. Az interfész-tábla a gömbi háttér extrapolált ugrásait adja. |

- **Módosítatlan `G03`:** változatlanul **FAIL** (`shooting_pointwise_ode_defect` $= 6.336401e-04 > 10^{-8}$, 5 SLy4 EOS-töréspont, kilépési kód: `2`). A kritérium nem módosult.
- **Tárolt belső ellenőrzésflagek:** $13 + 5 + 7 + 4 = 29$ igaz flag van az eredmény-JSON-ban. Ezek tárolt belső ellenőrzésflagek. A verifier kiválasztott képletsztringeket, flageket és értékeket ellenőriz, **nem építi újra a számítást**. A v1.1-ben a `max_israel_jump` és a mesterséges radiális GHY-alteszt `rel_err` kapuja szigorú: numerikus típus (a `bool` kizárva), véges érték, nemnegatív tartomány, majd a küszöb. A negatív önteszt a korábbi 6 eset mellett NaN, $+\infty$, negatív érték és string esetet futtat mindkét mezőre, továbbá hiányzó és `bool` esetet. Külön $\eta$-tábla-rontó kontroll a DE7 verifierben nincs; a jegyzet jelenléte csak a tiltottszó- és licencellenőrzést kapcsolja be, és ez a publikációs csomagban, ahol nincs `LEVEZETES_*.md`, nem fut.
- **Nyitott:** DE6 (`K3`, `P15`, `D3`–`D5`, fizikai $\delta_q B_{\mathrm{rem}}$); DE7 $O(v^6,\epsilon_2^1)$ bulk; a tényleges $\Sigma$ $O(v^8)$ csonkítása; az egész 1. szintű diffeomorfizmus feloldható amplitúdójú numerikus próbája; a tangenciális minta egységeinek rendezése; 1. szintű $A_3(r)$ profil véges része, középponti simasága és EOS-törésponti folytonossága; minden szerzői döntés (`D1`–`D8`, `KA-1/KA-2`, `P15`, SI I./II., `G03`, $\sigma_A^{(3)}$).
- **Hitelességi rések:** az A és B GHY-útvonal, az egyetlen bulk-függvény és a C GHY-útvonal ugyanabban a csomagban készült belső kontroll, **nem** külső, független validáció. A SHA-256 manifeszt kizárólag fájlazonosságot igazol, nem tudományos helyességet.

---

© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
