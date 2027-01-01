© 2026 David Szabolcsi / Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · License / Licenc: CC BY-NC 4.0 International — Commercial use only with the author's permission / Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

# ERRATUM v1.3 — TAL R02a DE7 surface variation / felületi variáció

## English

v1.3 (2027-01-01) is a new, separate corrected copy of v1.2 (Zenodo `10.5281/zenodo.25874320`, ZIP SHA-256 `66b570cf16b26c383135b576f59da012e971353de17877b6b686287d3a15c132`). All earlier versions (v1.0, v1.1, v1.2) stay unchanged. Target: §5 of the v1.2 audit (SHA-256 `cae37a0eac24f09d3424ad9f16015b446df8502920065617efee682df23c788d`), approved by the owner at 2027-01-01 19:40 CET with refinement at 19:43 CET: clarifying the counting, independence, gauge treatment, and local Jacobian rank of **NEW-R1** ($O(v^0)$) and **NEW-R2** ($O(v^3)$, $l=3$), plus an optional conditional examination of $l=2$ ($O(\varepsilon_2^1)$) with the $\xi_2$ equation retained.

**Framing and no-branch-selection rule:** Identities, algebraic dependencies, and counting errors are established symbolically from the locked 4D TAL action without making any physical choice. However, a single parameter–condition balance can depend on shell/source conditions (`D5/SURF-SRC`), surface actions, Brown variational classes (`SURF-BROWN`), gauge choices (`KA-1`), and other open decisions (`D1`–`D8`, `KA-2`, `D6`). None of these is fixed implicitly. Every item is classified three ways: **(a) follows from the action**, **(b) requires an author choice**, **(c) still unclarified**. All 20 new CAS rank checks in `scripts/closure_rank_analysis.py` use two distinct internal derivation routes plus negative controls and are **same-author internal symbolic controls**, not external independent validation and not numerical BVP/stellar validation.

### 1. NEW-R1 — $O(v^0, \varepsilon_2^0, s^0)$ static spherical background

- **(a) General identities (follows from the action):**
  - Route 1 (1D-reduced covariant canonical action variation) and Route 2 (direct 4D tensor components $K^{ab} - K\gamma^{ab} - B_{\text{ae,eff}}^{n\,ab}$) match identically.
  - Six surface relations at $r=R$: $R_1: [N]=0$; $R_2: [K^{tt}-K\gamma^{tt}-B_{\text{ae,eff}}^{n\,tt}] = -8\pi G_s S^{tt}$; $R_3: [K^{\theta\theta}-K\gamma^{\theta\theta}] = -8\pi G_s S^{\theta\theta}$; $R_4: [\phi]=0$; $R_5: [d_n\phi] = 4\pi G_s \sigma_\phi$; $R_6$: normal balance / surface-position equation $[P_{\text{eff}}] + \overline{d_n\phi}\,\sigma_\phi = \overline{K^{ab}} S_{ab}$ (where $P_{\text{eff}} = e^{-a\phi}\tilde{P}$ for impermeable $j_n=0$).
  - Metric jump sub-matrix $(R_2, R_3)$ w.r.t. $([1/L], [N'/(LN)])$ has $\det = (c_{14}-2)/(N^2 R^3)$, invertible for all $0 \le c_{14} < 2$ (including GR $c_{14}=0$) and singular at $c_{14}=2$.
  - **Correction to v1.1/v1.2:** On the bulk radial Hamiltonian constraint manifold $C_{\text{rad}}^\pm = 0$, the exact jump $[C_{\text{rad}}]=0$ yields an exact linear syzygy expressing $R_6$ as a linear combination of $(R_2, R_3, R_5)$ for **both** $S_{ab}=0$ **and** $S_{ab}\neq 0$ (all $c_{14}\neq 2$). Thus $\{R_1..R_6\}$ has **exact local Jacobian rank 5** (not 6).
  - **Gauge treatment ($N_c$ / $[N]=0$):** Keeping $N_c$ (6 parameters) and $R_1=[N]=0$ gives rank 5 ($6-5=1$). Quotienting $N \to \lambda N$ first removes $N_c$ (5 parameters) and drops $R_1$ together, giving rank 4 ($5-4=1$). Both give the same gauge-invariant local balance; double-subtracting would be an error.
  - **Negative controls (exact CAS):** Dropping $[C_{\text{rad}}]=0$ raises rank $5 \to 6$; setting $c_{14}=2$ drops rank $5 \to 4$; dropping $R_4$ or dropping both $R_3$ and $R_6$ drops rank $5 \to 4$ (dropping only $R_3$ keeps rank 5 because $R_6$ algebraically replaces $R_3$).
- **(b) Conditional branches (requires author choice — none chosen):**
  - **S1** (`D5/S1`, $S_{ab}=0, \sigma_\phi=0$, `SURF-BROWN` B1 $j_n=0$): 6 params, local rank 5 $\Rightarrow$ formal local balance $6-5=1$ (1-param family in $P_c$).
  - **S2a** (`D5/S2`, prescribed/fixed-action $S^{tt}, S^{\theta\theta}, \sigma_\phi$ + thin-shell normal balance $R_6$): 6 params, local rank 5 $\Rightarrow$ formal local balance $6-5=1$.
  - **S2b** (`D5/S2`, unprescribed free shell params $\sigma_s, p_s$): $6+2=8$ params, local rank 5 $\Rightarrow$ formal local balance $8-5=3$ until a surface EOS/action fixes them.
  - **S2c** (`D5/S2` with independent $dP=0$ instead of thin-shell normal balance): augmented rank $6 > 5$, inconsistent unless $\overline{K^{ab}}S_{ab} = \overline{d_n\phi}\,\sigma_\phi$.
  - `SURF-BROWN` B2/B3/B4 ($j_n\neq 0$) modifies $P_{\text{eff}}$ and adds Brown potential jumps; `D6` adds interior EOS nodes.
- **(c) Still unclarified:** Global shooting Jacobian invertibility on a physical neutron-star EOS solution is not proved here; inherited `G03` remains **FAIL** (`0.0006336400706937403 > 1e-8`).

### 2. NEW-R2 — $O(v^3, \varepsilon_2^0, s^0)$, $l=3$ odd-parity sector (Level 1, $n=1$)

- **(a) General identities (follows from the action):**
  - Explicit assignment of all **6** local junction equations ("3 continuity + 3 canonical-momentum flux"): $C_1: [w_3]=0$, $C_2: [b_3]=0$, $C_3: [A_3]=0$, $F_1: [\Pi_{w_3}^{\text{tot}}]=\sigma_{w_3,R}$ (equiv. $[w_3']$ jump), $F_2: [\Pi_{b_3}^{\text{tot}}]=\sigma_{b_3,R}$ (equiv. $[b_3']$ jump), $F_3: [\Pi_{A_3}^{\text{tot}}]=[C_3^{(6)}]=C_1-C_0=\sigma_{A_3,R}$.
  - Local $6\times 6$ Jacobian has **exact rank 6** with $\det = -3 R^4 c_1 c_2 e^{2(\nu-\lambda)} / (49 G_s^2 (2 c_1 - 1))$ (invertible for $c_1\neq 0, c_2\neq 0, 2c_1-1\neq 0$).
  - **Redundancy of $[A_3']$ (resolving the v1.1/v1.2 parenthetical error):** Route 2 direct inversion proves $[A_3']_R$ is not a 4th independent flux condition; it is an exact algebraic consequence of $(C_1, C_2, F_2, F_3)$ with exact $d = 2c_1 - 1$ cancellation. Appending $[A_3']_R$ as a 7th equation keeps exact rank 6.
  - Bulk integration constants ($n=1$): $6$ interior $+ 6$ exterior $= 12$ constants. Normal-metric terms $B_{\text{ae,eff}}^{n\,nt}$ add no independent condition on continuous-$(n\cdot u)$, source-free branches (`UNC-AE-GNA` v1.1).
  - **Negative controls (exact CAS):** Dropping any one of $\{C_1..F_3\}$ drops local rank $6 \to 5$; setting $c_1=0$ or $c_2=0$ drops local rank $6 \to 5$.
- **(b) Conditional global branches (requires author choice — none chosen):**
  - **G1** (`KA-1`: $A_3(0)=0$ fixes shift gauge $\chi$; `D1/W1` + `D2/2A`: $C_0=C_1=0$): $12 - 4 - 3 = 5$ unknowns $(a_2, a_4, d_3, d_5, A_{3,1}^{\text{int}})$ vs 6 eqs. Global $6\times 5$ Jacobian has zero row for $F_3$ and rank $= \operatorname{rank}(\mathcal{W}_{l=3}) + 1 \le 5$; $F_3$ becomes the 1 global telescopic charge-compatibility constraint `E4` ($C_1 - C_0 = \sigma_{A_3,R}$). Under `D5/S1` ($\sigma_{A_3,R}=0$), `E4` is $0=0$ identically (effective 5 vs 5). Under `D5/S2` ($\sigma_{A_3,R}\neq 0$) with $C_0=C_1=0$, `E4` is inconsistent and requires `D2/2C` ($C_1 = \sigma_{A_3,R}$).
  - **G2** (`KA-1` leaves $\chi$ unfixed; $C_0=C_1=0$): 6 unknowns vs 6 eqs; rank $\le 5$ with 1D gauge nullspace $(0,0,0,0,1,1)^T$ and zero row `E4`.
  - **G3** (`KA-1`: $A_3(0)=0$; `D2/2B` leaves $C_1$ free; $C_0=0$): 6 unknowns vs 6 eqs; $F_3$ fixes $C_1 = \sigma_{A_3,R}$, giving rank $= \operatorname{rank}(\mathcal{W}_{l=3}) + 2 \le 6$.
  - **G4** (`KA-1` fixes both $A_3(0)=0$ and $A_{3,\infty}=0$): adds 1 extra global integral constraint $\int_0^\infty A_3'(s)\,ds = 0$.
  - Multi-surface $n\ge 2$ (`D6`): $6n-1$ unknowns vs $6n$ eqs with 1 telescopic `E4` constraint; `KA-2` Level 2 adds $(g_{tr}, g_{r\theta})$ and $\delta_q B_{\text{rem}}$.
- **(c) Still unclarified:** $\det\mathcal{W}_{l=3}\neq 0$ on a physical neutron-star background (`D8` + physical stellar solution), conditional `UNC-REF-K0`, `UNC-C1-NEQ-0`, `UNC-L2-BREM`, `E2-in`, and inherited `G03 FAIL`.

### 3. Conditional $l=2$ ($O(v^0, \varepsilon_2^1, s^0)$) check — non-closure map preserved

The $\xi_2$ surface-position equation is **retained**, and `UNC-SHAPE-TAL` is **not** assumed closed. In the specialized GR continuous-background sub-limit (where $K_{\text{RW}}$ is algebraically tied to $(H_0, H_0')$ and $E_6$ fixes $\xi_2$), the $6\times 5$ Jacobian has rank 5 and dropping $E_6$ drops the rank to 4 (proving $E_6$ cannot be dropped). Because this GR syzygy is **not** proved in coupled TAL with `UNC-SHAPE-TAL`, `D4`, `D5/SURF-SRC`, `SURF-XI2`, and `SURF-BROWN` open, the $l=2$ row **stays a non-closure map** with `listed_relations = 6`, `independent_conditions = null`, and net balance **not established**.

### 4. Historical preservation and delivered-ZIP raw logs

Historical v1.2 findings (`ERRATUM_v1_2_EN_HU.md`) and historical v1.1/v1.2 run logs (`env_runs/historical_v1_1/`, `env_runs/historical_v1_2/`) are preserved unchanged. To eliminate the v1.2 intermediate-ZIP provenance limit, the fresh v1.3 raw run logs are generated from a clean extraction of the **delivered v1.3 ZIP itself** in all three Python environments and placed in the companion log archive `TAL_l2_R02a_DE7_felulet_variacio_v1_3_delivered_env_runs_2027-01-01.zip` beside the main ZIP, recording the exact SHA-256 of the delivered main v1.3 ZIP. Fresh v1.3 logs record symbolic/exact checks and negative controls only; they are not any numerical validation.

---

## Magyar

A v1.3 (2027-01-01) a v1.2 (Zenodo `10.5281/zenodo.25874320`, ZIP SHA-256 `66b570cf16b26c383135b576f59da012e971353de17877b6b686287d3a15c132`) új, elkülönített javított példánya. Minden korábbi verzió (v1.0, v1.1, v1.2) változatlan marad. Tárgy: a v1.2 audit §5 pontja (SHA-256 `cae37a0eac24f09d3424ad9f16015b446df8502920065617efee682df23c788d`), a szerző 2027-01-01 19:40 CET jóváhagyása és 19:43 CET pontosítása alapján: a **NEW-R1** ($O(v^0)$) és a **NEW-R2** ($O(v^3)$, $l=3$) számbavételének, függetlenségének, gauge-kezelésének és helyi Jacobi-rangjának tisztázása, továbbá az $l=2$ ($O(\varepsilon_2^1)$) szektor feltételes vizsgálata a $\xi_2$ egyenlet megtartásával.

**Keretezés és ágválasztás-tilalom:** Az azonosságok, algebrai függőségek és számlálási hibák fizikai választás nélkül feltárhatók a rögzített 4D TAL akcióból, azonban az egyetlen nettó paraméter–feltétel mérleg a héj-/forrásfeltételektől (`D5/SURF-SRC`), felületi akciótól, Brown variációs osztálytól (`SURF-BROWN`), gauge-kezeléstől (`KA-1`) és egyéb nyitott döntésektől (`D1`–`D8`, `KA-2`, `D6`) függhet. Ezek közül egyik sem rögzített implicit módon. Minden tétel három kategóriába sorolt: **(a) a hatásból következik**, **(b) szerzői választást igényel**, **(c) még tisztázatlan**. A `scripts/closure_rank_analysis.py` 20 új CAS-ellenőrzése két eltérő belső levezetési úton és negatív kontrollokkal készül, és **azonos szerzői belső szimbolikus kontroll**, nem külső független validáció és nem numerikus BVP-/csillagvalidáció.

### 1. NEW-R1 — $O(v^0, \varepsilon_2^0, s^0)$ statikus gömbszimmetrikus háttér

- **(a) Általános azonosságok (a hatásból következik):**
  - Az 1. út (1D-redukált kovariáns kanonikus akcióvariáció) és a 2. út (közvetlen 4D tenzorkomponensek $K^{ab} - K\gamma^{ab} - B_{\text{ae,eff}}^{n\,ab}$) azonosan egyezik.
  - Hat felületi reláció $r=R$-nél: $R_1: [N]=0$; $R_2: [K^{tt}-K\gamma^{tt}-B_{\text{ae,eff}}^{n\,tt}] = -8\pi G_s S^{tt}$; $R_3: [K^{\theta\theta}-K\gamma^{\theta\theta}] = -8\pi G_s S^{\theta\theta}$; $R_4: [\phi]=0$; $R_5: [d_n\phi] = 4\pi G_s \sigma_\phi$; $R_6$: normálegyensúly / felülethelyzet-egyenlet $[P_{\text{eff}}] + \overline{d_n\phi}\,\sigma_\phi = \overline{K^{ab}} S_{ab}$ (át nem eresztő $j_n=0$ esetén $P_{\text{eff}} = e^{-a\phi}\tilde{P}$).
  - Az $(R_2, R_3)$ metrikaugrás-almátrix determinánsa $([1/L], [N'/(LN)])$-re $(c_{14}-2)/(N^2 R^3)$, invertálható minden $0 \le c_{14} < 2$ esetén (GR $c_{14}=0$ is), szinguláris $c_{14}=2$-nél.
  - **v1.1/v1.2 pontosítása:** A bulk radiális Hamilton-kényszersokaságon ($C_{\text{rad}}^\pm = 0$) az egzakt $[C_{\text{rad}}]=0$ ugrás pontos lineáris szizígiát ad, amely $R_6$-ot $(R_2, R_3, R_5)$ lineáris kombinációjaként fejezi ki **mind** $S_{ab}=0$, **mind** $S_{ab}\neq 0$ esetén ($c_{14}\neq 2$). Így $\{R_1..R_6\}$ **egzakt helyi Jacobi-rangja 5** (nem 6).
  - **Gauge-kezelés ($N_c$ / $[N]=0$):** $N_c$ (6 paraméter) és $R_1=[N]=0$ megtartásával a rang 5 ($6-5=1$). Az $N\to\lambda N$ hányadosképzés $N_c$-t (5 paraméter) és $R_1$-et együtt távolítja el, rang 4 ($5-4=1$). Mindkettő azonos gauge-invariáns mérleget ad; a kettős levonás hiba lenne.
  - **Negatív kontrollok (egzakt CAS):** $[C_{\text{rad}}]=0$ elhagyása a rangot $5 \to 6$-ra emeli; $c_{14}=2$ esetén a rang $5 \to 4$-re esik; $R_4$ elhagyása vagy $R_3$ és $R_6$ együttes elhagyása $5 \to 4$-re csökkenti a rangot (csak $R_3$ elhagyása 5-ön tartja, mert $R_6$ algebrailag helyettesíti $R_3$-at).
- **(b) Feltételes ágak (szerzői választást igényel — egyik sincs választva):**
  - **S1** (`D5/S1`, $S_{ab}=0, \sigma_\phi=0$, `SURF-BROWN` B1 $j_n=0$): 6 paraméter, helyi rang 5 $\Rightarrow$ formális helyi mérleg $6-5=1$ (1-paraméteres család $P_c$-ben).
  - **S2a** (`D5/S2`, előírt/rögzített felületi akciójú $S^{tt}, S^{\theta\theta}, \sigma_\phi$ + vékonyhéjas normálegyensúly $R_6$): 6 paraméter, helyi rang 5 $\Rightarrow$ $6-5=1$.
  - **S2b** (`D5/S2`, szabad $\sigma_s, p_s$ héjparaméterek): $6+2=8$ paraméter, helyi rang 5 $\Rightarrow$ $8-5=3$ a felületi EOS/akció rögzítéséig.
  - **S2c** (`D5/S2` független $dP=0$ feltétellel a normálegyensúly helyett): bővített rang $6 > 5$, inkonzisztens, ha $\overline{K^{ab}}S_{ab} \neq \overline{d_n\phi}\,\sigma_\phi$.
  - `SURF-BROWN` B2/B3/B4 ($j_n\neq 0$) módosítja $P_{\text{eff}}$-et és Brown-potenciálugrásokat ad; `D6` belső EOS-csomópontokat hoz be.
- **(c) Még tisztázatlan:** A fizikai neutroncsillag-EOS megoldáson vett globális belövési Jacobi-invertálhatóság itt nincs bizonyítva; az örökölt `G03` továbbra is **FAIL** (`0.0006336400706937403 > 1e-8`).

### 2. NEW-R2 — $O(v^3, \varepsilon_2^0, s^0)$, $l=3$ páratlan szektor (1. szint, $n=1$)

- **(a) Általános azonosságok (a hatásból következik):**
  - Mind a **6** helyi illesztési egyenlet („3 folytonosság + 3 kanonikus fluxus”) explicit hozzárendelése: $C_1: [w_3]=0$, $C_2: [b_3]=0$, $C_3: [A_3]=0$, $F_1: [\Pi_{w_3}^{\text{tot}}]=\sigma_{w_3,R}$ (ekv. $[w_3']$ ugrás), $F_2: [\Pi_{b_3}^{\text{tot}}]=\sigma_{b_3,R}$ (ekv. $[b_3']$ ugrás), $F_3: [\Pi_{A_3}^{\text{tot}}]=[C_3^{(6)}]=C_1-C_0=\sigma_{A_3,R}$.
  - A helyi $6\times 6$ Jacobi-mátrix **egzakt rangja 6**, determinánsa $-3 R^4 c_1 c_2 e^{2(\nu-\lambda)} / (49 G_s^2 (2 c_1 - 1))$ ($c_1\neq 0, c_2\neq 0, 2c_1-1\neq 0$ mellett invertálható).
  - **Az $[A_3']$ redundanciája (a v1.1/v1.2 zárójeles hiba rendezése):** A 2. úton végzett közvetlen inverzió bizonyítja, hogy $[A_3']_R$ nem 4. független fluxusfeltétel, hanem $(C_1, C_2, F_2, F_3)$ egzakt algebrai következménye (egzakt $d = 2c_1-1$ kieséssel). 7. egyenletként hozzávéve a rang 6 marad.
  - Bulk állandók ($n=1$): $6$ belső $+ 6$ külső $= 12$ állandó. A normális metrikai étertagok ($B_{\text{ae,eff}}^{n\,nt}$) folytonos $(n\cdot u)$, forrásmentes ágon nem adnak új független feltételt (`UNC-AE-GNA` v1.1).
  - **Negatív kontrollok (egzakt CAS):** Bármelyik 1 helyi egyenlet elhagyása $6 \to 5$-re csökkenti a rangot; $c_1=0$ vagy $c_2=0$ esetén a rang $6 \to 5$-re esik.
- **(b) Feltételes globális ágak (szerzői választást igényel — egyik sincs választva):**
  - **G1** (`KA-1`: $A_3(0)=0$ rögzíti a $\chi$ eltolási gauge-ot; `D1/W1` + `D2/2A`: $C_0=C_1=0$): $12 - 4 - 3 = 5$ ismeretlen $(a_2, a_4, d_3, d_5, A_{3,1}^{\text{int}})$ vs 6 egyenlet. A globális $6\times 5$ Jacobi-mátrixban $F_3$ zérus sor, rang $= \operatorname{rank}(\mathcal{W}_{l=3}) + 1 \le 5$; $F_3$ az 1 globális teleszkopikus töltéskompatibilitási kényszer (`E4`: $C_1 - C_0 = \sigma_{A_3,R}$). `D5/S1` ($\sigma_{A_3,R}=0$) esetén `E4` azonosan $0=0$ (effektív 5 vs 5). `D5/S2` ($\sigma_{A_3,R}\neq 0$) mellett $C_0=C_1=0$-val `E4` inkonzisztens, és `D2/2C` ($C_1=\sigma_{A_3,R}$) szükséges.
  - **G2** (`KA-1` szabadon hagyja $\chi$-t; $C_0=C_1=0$): 6 ismeretlen vs 6 egyenlet; rang $\le 5$, 1D gauge-nulltér $(0,0,0,0,1,1)^T$ és zérus `E4` sor.
  - **G3** (`KA-1`: $A_3(0)=0$; `D2/2B` szabadon hagyja $C_1$-et; $C_0=0$): 6 ismeretlen vs 6 egyenlet; $F_3$ rögzíti $C_1=\sigma_{A_3,R}$, rang $= \operatorname{rank}(\mathcal{W}_{l=3}) + 2 \le 6$.
  - **G4** (`KA-1` $A_3(0)=0$-t és $A_{3,\infty}=0$-t is rögzíti): 1 további globális integrálkényszer $\int_0^\infty A_3'(s)\,ds = 0$.
  - Többfelületes $n\ge 2$ (`D6`): $6n-1$ ismeretlen vs $6n$ egyenlet, 1 teleszkopikus `E4` kényszer; `KA-2` 2. szint bevonja $(g_{tr}, g_{r\theta})$-t és $\delta_q B_{\text{rem}}$-et.
- **(c) Még tisztázatlan:** $\det\mathcal{W}_{l=3}\neq 0$ fizikai neutroncsillag-háttéren (`D8` + fizikai csillagmegoldás), feltételes `UNC-REF-K0`, `UNC-C1-NEQ-0`, `UNC-L2-BREM`, `E2-in` és az örökölt `G03 FAIL`.

### 3. Feltételes $l=2$ ($O(v^0, \varepsilon_2^1, s^0)$) vizsgálat — záratlansági térkép megőrizve

A $\xi_2$ felülethelyzet-egyenlet **megmarad**, és az `UNC-SHAPE-TAL` lezárása **nincs** feltételezve. A speciális GR folytonos hátterű részhatáresetben (ahol $K_{\text{RW}}$ algebrailag kötött $(H_0, H_0')$-höz és $E_6$ rögzíti $\xi_2$-t) a $6\times 5$ Jacobi-rang 5, és $E_6$ elhagyása 4-re csökkenti a rangot (igazolva, hogy $E_6$ nem hagyható el). Mivel ez a GR-szizígia csatolt TAL-ban nyitott `UNC-SHAPE-TAL`, `D4`, `D5/SURF-SRC`, `SURF-XI2` és `SURF-BROWN` mellett **nincs** bizonyítva, az $l=2$ sor **záratlansági térkép marad** (`listed_relations = 6`, `independent_conditions = null`, nettó mérleg **nem megállapított**).

### 4. Történeti megőrzés és az átadott ZIP nyers naplói

A v1.2 történeti megállapításai (`ERRATUM_v1_2_EN_HU.md`) és a történeti v1.1/v1.2 futásnaplók (`env_runs/historical_v1_1/`, `env_runs/historical_v1_2/`) változatlanul megőrzöttek. A v1.2 köztes-ZIP provenienciakorlátjának megszüntetésére az új v1.3 nyers naplók közvetlenül az **átadott v1.3 ZIP tiszta kibontásából** készülnek mindhárom Python-környezetben, és a fő ZIP melletti külön `TAL_l2_R02a_DE7_felulet_variacio_v1_3_delivered_env_runs_2027-01-01.zip` kísérő naplóarchívumba kerülnek, rögzítve az átadott fő v1.3 ZIP pontos SHA-256 értékét. Az új v1.3 naplók kizárólag szimbolikus/egzakt ellenőrzéseket és negatív kontrollokat rögzítenek; nem jelentenek semmilyen numerikus validációt.
