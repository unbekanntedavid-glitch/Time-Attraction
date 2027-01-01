> **© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.**
> **© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.**

# CHANGELOG / VÁLTOZÁSNAPLÓ — DE7 Felületi variáció és illesztési feltételek (v1.0)

## v1.0 (2027-01-01)

### Magyar (HU)
- **Új kutatási szakasz megnyitása (2027-01-01 15:44 CET):** *DE7: felületi variáció és illesztési feltételek a megtartott rendig* ($O(v^6, s^2, \varepsilon_2^2)$), kizárólag levezetés és CAS-ellenőrzés (csillagszámítás, EOS-rács és GW-illesztés nélkül).
- **1. lépés (Döntési leltár):** 39 tétel rendszerezése forrás-SHA-256 hivatkozásokkal és kötelező háromkategóriás besorolással: (a) a hatásból következik (6 tétel), (b) szerzői választást igényel (27 tétel), (c) még tisztázatlan (6 tétel). Nincs ágválasztás, rangsorolás vagy új D-szám.
- **2. lépés (Kovariáns levezetés és kétirányú belső kontroll):**
  - Egzakt 4D/3D Gauss–Codazzi-felbontás és GHY normálderivált-kiejtés igazolása általános nem-diagonális radiális ADM metrikán (SymPy).
  - Einstein–éter $J^n_\mu$ normálfluxus és Christoffel-variációból származó $\mathcal{B}_{\mathrm{ae,eff}}^{n\,\rho\sigma}$ metrikai peremtenzor levezetése szimbolikus $(c_1,c_2,c_3,c_4)$-re; statikus gömbszimmetrikus $G_{\mathrm{ae}} = G_s/(1 - c_{14}/2)$ eltolódás és $n\cdot u\neq 0$ esetén nem nulla $\mathcal{B}_{\mathrm{ae,eff}}^{n\,na}, \mathcal{B}_{\mathrm{ae,eff}}^{n\,nn}$ tagok kimutatása.
  - Skalár-peremtag ($\frac{1}{4\pi G_s}[\partial_n\phi]$), algebrai diszformális Brown-folyadék nulla parciális integrálási peremtagja és felületi pozícióvariáció ($\delta\ell$) igazolása.
  - Kétirányú azonos szerzőjű belső kontroll (1. módszer: kovariáns képlet vs. 2. módszer: közvetlen komponensszintű variációs derivált) a DE7 metrika/éter ansatzon $O(v^6, s^2, \varepsilon_2^2)$-ig mindkét KA-2 szinten és $\xi_2 \in \{0, 1/4\}$-en, plusz csak olvasható Israel v1.2 keresztellenőrzés (111/111 ellenőrzés PASS, 4 CLI negatív kontroll kimutatva).
- **3. lépés (Zártsági lista):** Ismeretlenek és feltételek rendenkénti és szektoronkénti számbavétele; a belső–külső peremérték-feladat még nem zárt a felsorolt nyitott szerzői döntések és tisztázatlan tételek nélkül.
- **Örökölt G03 kapu:** továbbra is FAIL (`0.0006336400706937403 > 1e-8`), párhuzamos, elkülönített szálon kezelve; a futtató 2-es kilépési kóddal jelzi.
- **Érintetlen referenciák:** Israel v1.2 (95348ac9…) és DE7 s²ε₂² v1.0.1 (bae144a6…) módosítatlanok maradtak.

### English (EN)
- **New research phase opened (2027-01-01 15:44 CET):** *DE7: surface variation and junction conditions to the retained order* ($O(v^6, s^2, \varepsilon_2^2)$), derivation and CAS verification only (no stellar computation, no EOS grid, no GW fit).
- **Step 1 (Decision inventory):** 39 items classified with source SHA-256 hashes into the mandatory three-way taxonomy: (a) follows from the action (6 items), (b) requires an author choice (27 items), (c) still unclarified (6 items). No branch selection, ranking, or invented D-number.
- **Step 2 (Covariant derivation and two-way internal control):**
  - Exact 4D/3D Gauss–Codazzi decomposition and GHY normal-derivative cancellation verified on a generic non-diagonal radial ADM metric (SymPy).
  - Einstein–aether normal flux $J^n_\mu$ and Christoffel-variation metric boundary tensor $\mathcal{B}_{\mathrm{ae,eff}}^{n\,\rho\sigma}$ derived for symbolic $(c_1,c_2,c_3,c_4)$; static spherical $G_{\mathrm{ae}} = G_s/(1 - c_{14}/2)$ coupling shift and nonzero $\mathcal{B}_{\mathrm{ae,eff}}^{n\,na}, \mathcal{B}_{\mathrm{ae,eff}}^{n\,nn}$ terms for $n\cdot u\neq 0$ verified.
  - Scalar boundary term ($\frac{1}{4\pi G_s}[\partial_n\phi]$), zero bulk-to-boundary IBP term from algebraic disformal Brown fluid, and surface-position variation ($\delta\ell$) verified.
  - Two-way same-author internal control (Method 1 covariant formula vs Method 2 direct component variational derivative) on the DE7 ansatz through $O(v^6, s^2, \varepsilon_2^2)$ on both KA-2 levels and $\xi_2 \in \{0, 1/4\}$, plus read-only Israel v1.2 cross-check (111/111 checks PASS, 4 CLI negative controls detected).
- **Step 3 (Closure list):** Unknowns vs conditions counted by perturbative order and sector; the interior–exterior BVP is not yet closed without the listed open author decisions and unclarified items.
- **Inherited G03 gate:** remains FAIL (0.0006336400706937403 > 1e-8), tracked separately in parallel; runner exits with code 2.
- **Untouched references:** Israel v1.2 (95348ac9…) and DE7 s²ε₂² v1.0.1 (bae144a6…) remain unmodified.
