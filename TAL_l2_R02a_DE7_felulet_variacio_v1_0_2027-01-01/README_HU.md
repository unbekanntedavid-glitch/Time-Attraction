> **© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**

# TAL R02a, DE7: Felületi variáció és illesztési feltételek a megtartott $O(v^6, s^2, \varepsilon_2^2)$ rendig (v1.0, 2027-01-01)

- **Szerző:** Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
- **Licenc:** CC BY-NC 4.0 International (a licencfájl, a PDF-ek és a README-k a ZIP-en belül tartalmazzák; kizárólag a különálló Zenodo/Academia metaadat-szövegfájl marad a ZIP-en kívül)
- **Hatókör:** Kizárólag analitikus és gépi szimbolikus levezetés ($O(v^6, s^2, \varepsilon_2^2)$ rendig). **Nem** történik csillagszámítás, EOS-rács, GW-illesztés vagy fizikai ágválasztás.
- **Rögzített munkasorrend (szerzői előírás, 2027-01-01 15:45 CET):** (1) felületi variáció és háromkategóriás döntési lista (jelen csomag, csillagmegoldás nélkül); (2) a G03 kapu elkülönített, párhuzamos rendezése (jelenleg FAIL); (3) kalibrált referenciacsillag és $\sigma_A^{(3)}$ kizárólag mindkettő után.
- **Érintetlen referenciák:** Israel v1.2 (95348ac9…) és DE7 s²ε₂² v1.0.1 (bae144a6…) változatlanok.

---

## 1. Döntési leltár — kötelező háromkategóriás besorolással

Minden tétel pontosan egy kategóriába sorolt: **(a) a hatásból következik**, **(b) szerzői választást igényel** (meglévő azonosítóval vagy új D-szám alkotása nélkül), **(c) még tisztázatlan**.

| Azonosító | Kérdés / Tétel | Státusz | (a) A hatásból következik | (b) Szerzői választást igényel | (c) Még tisztázatlan | Forrás (SHA-256) |
|---|---|---|---|---|---|---|
| ACT-01 | 4D/3D Gauss–Codazzi-felbontás és GHY normálderivált-kiejtés | RÖGZÍTETT | **Igen** (M1 v2 §3.1; covariant_variation.py) | — | — | M1_v2 (798d9a8c…) |
| ACT-02 | Einstein–éter $J^n_\mu$ fluxus és $\mathcal{B}_{\mathrm{ae}}^{n\,\rho\sigma}$ Christoffel-peremtenzor | RÖGZÍTETT | **Igen** (4D_FG_v2 §1.1; covariant_variation.py) | — | — | 4D_FG_v2 (d4c1fad6…) |
| ACT-03 | Egységnorma-kényszer vetítése ($P_\perp^\nu{}_\mu J^n_\nu$, $\mathcal{B}_{\mathrm{ae,eff}}^{n\,\rho\sigma}$) | RÖGZÍTETT | **Igen** (4D_FG_v2 §1.1; covariant_variation.py) | — | — | 4D_FG_v2 (d4c1fad6…) |
| ACT-04 | Skalár peremfluxus ($\frac{1}{4\pi G_s}[\partial_n\phi]$) és algebrai diszformális Brown-folyadék nulla IBP-tagja | RÖGZÍTETT | **Igen** (4D_FG_v2 §1.1; M3 v2 §3.2) | — | — | 4D_FG_v2 (d4c1fad6…) |
| ACT-05 | Csupasz GHY sűrűségazonosságok ($\frac{1}{L}\partial_r\sqrt{|\gamma|}$ és $\|\nabla F\|\partial_\mu(\sqrt{-g}n^\mu)$) | RÖGZÍTETT | **Igen** (M3 v2 R02a-M3-01; ERRATUM_S22-01) | — | — | ERRATUM_S22-01 (edad0978…) |
| ACT-06 | TAL $c_3 = -c_1$ vorticitás-szelet ($d = 2c_1-1\neq 0$) | RÖGZÍTETT | **Igen** (rögzített 4D TAL akció) | — | — | M3_v2 (57fd9fb8…) |
| D1 | Külső $(w_3, b_3)$ variációs osztály (W1 vs. W2) | NYITOTT | — | **Igen** (D1) | — | DE_v2_1 (b0407004…) |
| D2 | Külső $A_3$ variációs osztály (2A/2B/2C; M4 audit: 2A minimális perem elégséges, nem bizonyítottan szükséges) | NYITOTT | — | **Igen** (D2) | — | DE_v2_1 (b0407004…), M4_v2 (68b748c1…) |
| D3 | Minimális vs. nem-minimális 4D éter-peremfunkcionál (M1-min vs. M1-ct) | NYITOTT | — | **Igen** (D3) | — | DE_v2_1 (b0407004…) |
| D4 | $K_0$-referencia-előírás (Ref-kov vs. Ref-Mink) | NYITOTT | — | **Igen** (D4) | — | DE_v2_1 (b0407004…) |
| D5 | Belső határfelületi fizikai felületi akció (S1: héjmentes vs. S2: vékonyhéj) | NYITOTT | — | **Igen** (D5) | — | DE_v2_1 (b0407004…) |
| D6 | EOS-osztály és belső csomópontok (E-I vs. E-II) | NYITOTT | — | **Igen** (D6) | — | DE_v2_1 (b0407004…) |
| D7 | Véges külső $r_m$ BVP-peremfeltétel (7A/7B/7C) | NYITOTT | — | **Igen** (D7) | — | DE_v2_1 (b0407004…) |
| D8 | Görbült csillagbeli $\det\mathcal{W}_{l=3}\neq 0$ igazolási stratégia (8A/8B/8C) | NYITOTT | — | **Igen** (D8) | — | DE_v2_1 (b0407004…) |
| KA-1 | $A_3(0)=0$ vs. $A_{3,\infty}$ kalibráció és státusz (sorszámozatlan, nincs D9) | NYITOTT | — | **Igen** (KA-1) | — | KA_v2 (1eebf06b…) |
| KA-2 | $g_{tr}=0$ ansatz megtartása (1. szint) vs. kiterjesztés (2. szint) | RÉSZLEGES (párhuzamos munka engedélyezve; ágválasztás NYITOTT) | — | **Igen** (KA-2) | — | KA_v2 (1eebf06b…), 2026-12-31 |
| P15 | Külső $g_{t\theta}^{(3)} = O(1)$ vagy $O(\log r)$ megengedettsége | NYITOTT | — | **Igen** (P15) | — | KA_v2 (1eebf06b…) |
| SI-conv | SI időnormalizálás (I. vs. II.) és $x^0$ vs. $t_{\mathrm{SI}}$ shift-koordináta | NYITOTT | — | **Igen** (sorszámozatlan SI-döntés) | — | SI_v4 (3d6e5174…) |
| K1–K12 | A KA-2 megbeszélés 12 nyitott szerzői kérdése | NYITOTT | — | **Igen** (K1–K12) | — | KA2_megb (88e1f341…) |
| SURF-DATA | Rögzített vs. szabadon variált felületi adatok $\Sigma$-n ($\delta\gamma_{ab}, \delta g_{na}, \delta g_{nn}, \delta u_\perp^\mu, \delta\phi, \delta\ell$) | NYITOTT | — | **Igen** (sorszámozatlan, nincs új D-szám) | — | 2027-01-01 15:44 |
| SURF-SRC | Felületi feszültségtenzor $S_{ab}$, éter-felületi forrás $j_{\perp\mu}^{\mathrm{surf}}$, skalár felületi töltés $\sigma_\phi$ | NYITOTT | — | **Igen** (D5-höz kötve, sorszámozatlan) | — | Israel_v1_2 (95348ac9…) |
| SURF-XI2 | $\Sigma: r = R + \varepsilon_2\xi_2 P_2(\cos\theta)$ felületi amplitúdó $\xi_2$ (párhuzamosan $\xi_2 = 0$ és $1/4$) | NYITOTT | — | **Igen** (sorszámozatlan) | — | DE7_s2e22_v1_0_1 (bae144a6…) |
| G03 | Referenciacsillag lövési ODE pontonkénti hiba (0.0006336400706937403 > 1e-8) | NYITOTT / FAIL | — | — | **Igen** (külön párhuzamos numerikus kapu) | M5d_ref (25cfb5c2…) |
| UNC-REF-K0 | Konkrét kovariáns $K_0[\gamma]$ konstrukció D4/Ref-kov esetén | NYITOTT | — | — | **Igen** (elméleti konstrukció hiányzik) | M4_v2 (68b748c1…) |
| UNC-C1-NEQ-0 | Általános $C_1^{(2)}\neq 0$ ($l=1$ töltéses) forráság (az A10 források csak $C_1^{(2)}=0$-n érvényesek) | NYITOTT | — | — | **Igen** (M3 v2 R02a-M3-02) | M3_v2 (57fd9fb8…) |
| UNC-AE-GNA | Nem nulla $\mathcal{B}_{\mathrm{ae,eff}}^{n\,na}, \mathcal{B}_{\mathrm{ae,eff}}^{n\,nn}$ tagok $n\cdot u\neq 0$ esetén ($O(v^1), O(v^3)$) | NYITOTT | — | — | **Igen** (jelen levezetésben kimutatva) | covariant_variation.py |
| UNC-L2-BREM | 2. szintű $\delta_q B_{\mathrm{rem}}$ maradékfunkcionál $g_{tr}\neq 0$ mellett | NYITOTT | — | — | **Igen** (M4 v2 §5) | M4_v2 (68b748c1…) |
| UNC-M5D-A | Csillagbeli $a$-paraméter (külső logaritmikus ág) | NYITOTT | — | — | **Igen** (M5-d nem indult) | KA2_megb (88e1f341…) |

---

## 2. Levezetett felületi tagok és illesztési feltételek (minden összetevő háromkategóriás jelöléssel)

A rögzített 4D TAL közös akció (4D_FG_v2 §1.1, M1 v2 §3.1):
$$S_{4\mathrm{D}} = \frac{1}{16\pi G_s}\int_{\mathcal{M}} \sqrt{-g}\Bigl[R[g] - 2 g^{\alpha\beta}\partial_\alpha\phi\partial_\beta\phi - K^{\alpha\beta}{}_{\mu\nu}(\nabla_\alpha u^\mu)(\nabla_\beta u^\nu) + \lambda_{\mathrm{ae}}(g_{\alpha\beta}u^\alpha u^\beta + 1)\Bigr]d^4x + S_{\mathrm{Brown}}[\tilde{g},\Psi_{\mathrm{Brown}}] + B_{4\mathrm{D}}$$
ahol $K_{\mathrm{ae}} = -c_1 I_1 - c_2 I_2 - c_3 I_3 + c_4 I_4$ és $\tilde{g}_{\alpha\beta} = g_{\alpha\beta} + (1 - e^{-2a\phi})u_\alpha u_\beta$.

### 2.1 Gauss–Codazzi és GHY könyvelés
Az egzakt 4D/3D Gauss–Codazzi-azonosság $\Sigma$ időszerű hiperfelületen ($n_\mu n^\mu = +1$):
$$R^{(4)} = R^{(3)} + K^2 - K_{ab}K^{ab} - 2\nabla_\mu(n^\mu K - a_n^\mu), \qquad a_n^\mu = n^\alpha\nabla_\alpha n^\mu.$$
A kétoldali GHY-peremtaggal összeadva minden $\partial_r(\delta\gamma_{ab})$, $\partial_r(\delta N_r)$ és $\partial_r(\delta\beta^a)$ normálderivált pontosan kiesik, és a kétoldali peremvariáció:
$$\delta(S_{\mathrm{EH}} + B_{\mathrm{GHY}})\Big|_{\Sigma} = +\frac{1}{16\pi G_s}\int_\Sigma \sqrt{|\gamma|}\,[K^{ab} - K\gamma^{ab}]\,\delta\gamma_{ab}\,d^3y$$
(nulla $\delta g_{na}$ és nulla $\delta g_{nn}$ járulékkal).

### 2.2 Illesztési feltételek összetevőnkénti háromkategóriás bontásban

| Szektor / Variáció | Illesztési feltétel (minden opció párhuzamosan) | Összetevő | (a) Hatásból következik | (b) Szerzői választás | (c) Még tisztázatlan |
|---|---|---|---|---|---|
| Tangenciális metrika ($\delta\gamma_{ab}$) | $[K^{ab} - K\gamma^{ab} - \mathcal{B}_{\mathrm{ae,eff}}^{n\,ab}] + \delta B_{K_0,\mathrm{ct}}^{ab} = -8\pi G_s S^{ab}$ | $[K^{ab}-K\gamma^{ab}]$ és $[-\mathcal{B}_{\mathrm{ae,eff}}^{n\,ab}]$ | **Igen** (ACT-01..03) | — | — |
| | | $S^{ab}$, $\delta B_{\mathrm{ae,ct}}^{ab}$, $\delta B_{K_0}^{ab}$, $\delta\gamma_{ab}$ osztály | — | **Igen** (D5, D3, D4, SURF-DATA, KA-2) | — |
| | | Konkrét kovariáns (Ref-K0) | — | — | **Igen** (UNC-REF-K0) |
| Normál metrika ($\delta g_{na}, \delta g_{nn}$) | $[-\mathcal{B}_{\mathrm{ae,eff}}^{n\,na}] + \delta B_{\mathrm{ct}}^{na} = -8\pi G_s S^{na}$ (és $nn$) | Nulla EH+GHY; nem nulla $\mathcal{B}_{\mathrm{ae,eff}}^{n\,na}, \mathcal{B}_{\mathrm{ae,eff}}^{n\,nn}$ ha $n\cdot u\neq 0$ | **Igen** (ACT-01..03) | — | — |
| | | Gauge-rögzítés vs. szabad variáció | — | **Igen** (SURF-DATA, KA-2) | — |
| | | $O(v^1), O(v^3)$ feloldása (gauge vs. D3/M1-ct) | — | — | **Igen** (UNC-AE-GNA) |
| Éter ($\delta u_\perp^\mu$, $u_\mu\delta u_\perp^\mu=0$) | $[P_\perp^\nu{}_\mu J^n_\nu] + \delta B_{\mathrm{ae,ct},\mu} = 8\pi G_s j_{\perp\mu}^{\mathrm{surf}}$ | $[P_\perp^\nu{}_\mu J^n_\nu]$ és $c_3=-c_1$ | **Igen** (ACT-02, ACT-03, ACT-06) | — | — |
| | | $j_{\perp\mu}^{\mathrm{surf}}$, $\delta B_{\mathrm{ae,ct},\mu}$, $\delta u_\perp^\mu$ osztály | — | **Igen** (D5, D3, SURF-SRC, SURF-DATA) | — |
| Skalár ($\delta\phi$) | $\frac{1}{4\pi G_s}[\partial_n\phi] = \sigma_\phi$ | $\frac{1}{4\pi G_s}[\partial_n\phi]$ és nulla Brown IBP | **Igen** (ACT-04) | — | — |
| | | $\sigma_\phi$, $\delta\phi$ osztály | — | **Igen** (D5, SURF-SRC, SURF-DATA) | — |
| Felületi pozíció ($\delta\ell$) | $-[\mathcal{L}_{\mathrm{eff}}] + \mathcal{F}_{\mathrm{surf}} = 0$ (GR: $\bar{K}^{ab}S_{ab} = [T_{nn}]$, héjmentes: $[P]=0$) | Mozgó perem ugrás $-[\mathcal{L}_{\mathrm{eff}}]$ | **Igen** (ACT-01..04) | — | — |
| | | $\mathcal{F}_{\mathrm{surf}}$, $\xi_2$ definíció, belső $r_k$ határok | — | **Igen** (D5, SURF-SRC, SURF-XI2, D6) | — |

### 2.3 Keresztellenőrzések és kétirányú belső kontroll
- **GR határeset ($c_i=0$, $\phi=\mathrm{const}$):** pontos redukció az Israel-egyenletekre $[K_{ab}-K\gamma_{ab}]=-8\pi G_s S_{ab}$ és $\bar{K}^{ab}S_{ab}=[T_{nn}]$ (héjmentesen $[P]=0$).
- **Statikus gömbszimmetrikus határeset:** $\mathcal{B}_{\mathrm{ae,eff}}^{n\,tt} = -(c_1+c_4)N'/(LN^3)$, amely gyenge térben pontosan visszaadja a $G_{\mathrm{ae}} = G_s/(1 - c_{14}/2)$ Newton-állandó eltolódást ($c_3$ pontosan kiesik).
- **Kétirányú azonos szerzőjű belső kontroll (nem független külső validáció):** a kovariáns képlet (1. módszer) és a közvetlen komponensszintű variációs derivált (2. módszer) egzakt racionális eltérése **0** minden megtartott monomra $O(v^6, s^2, \varepsilon_2^2)$-ig mindkét KA-2 szinten és $\xi_2 \in \{0, 1/4\}$-en.
- **Csak olvasható Israel v1.2 keresztellenőrzés:** egzakt racionális egyezés [gamma_ab], [K_ab], [K] és [J^{(1..4)}_{n,a}] ugrásokra.

---

## 3. Zártsági lista és hitelességi korlátok

A belső–külső peremérték-feladat **még nem zárt**: a lokális variációs peremtagok és illesztési feltételek levezetése megtörtént, de a zárt BVP-hez hiányoznak a felsorolt nyitott szerzői döntések (D1–D8, KA-1, KA-2, P15, SI-conv, K1–K12, SURF-DATA, SURF-SRC, SURF-XI2) és a még tisztázatlan tételek (G03 FAIL, UNC-REF-K0, UNC-C1-NEQ-0, UNC-AE-GNA, UNC-L2-BREM, UNC-M5D-A).

**Hitelességi korlátok:**
- Nincs csillagmegoldás, nincs EOS-rács, nincs GW-illesztés, és a feltételek felírása nem megoldott csillagillesztés.
- Az örökölt G03 kapu továbbra is **FAIL** (0.0006336400706937403 > 1e-8); jelen levezetés nem zárja le.
- A kétirányú levezetés azonos szerzőjű belső kontroll, nem független külső validáció.

---

## 4. Futtatás tiszta kibontásból és kilépési kódok

    sha256sum -c SHA256SUMS_DE7_felulet_variacio_v1_0
    python3 scripts/run_all.py

| Kód | Jelentés |
|---|---|
| 0 | Minden ellenőrzés PASS, tárolt JSON egyezik, negatív kontrollok kimutatva, örökölt G03 PASS (nem várt) |
| 1 | Futási, szerkezeti, manifest-, kritérium-hash- vagy negatívkontroll-hiba |
| 2 | Minden ellenőrzés PASS (111/111), tárolt JSON egyezik, 4/4 CLI negatív kontroll kimutatva, örökölt G03 FAIL (**várt**) |
| 3 | Összevetési hiba a tárolt results/de7_felulet_variacio.json fájllal (a G03 előtt fut, így G03 nem fedi el) |

**Tesztelt környezetek:** Python 3.13.5 + NumPy 2.5.4 + SymPy 1.14.0; Python 3.12.16 + NumPy 1.26.4 (/tmp/s2e22_np126); Python 3.12.3 + NumPy 1.26.4 (/tmp/s2e22_py3123).
