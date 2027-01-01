# Erratum S22-01 / Hibajegyzék S22-01 — TAL R02a DE7 O(v^6, s^2, eps2^2), v1.0.1 (2027-01-01)

License / Licenc: CC BY-NC 4.0 International — Commercial use only with the author's permission.
© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)

## English

S22-01 has two parts: (A) the criterion formula has the wrong normalisation factor, and (B) the computed residual is named more broadly than what it checks.

### A. The discrepancy in the formula

The pre-fixed acceptance criteria file `inputs/acceptance_criteria_v1_0.json`, entry `exact_algebraic_criteria.gauss_codazzi_bulk_boundary_no_double_counting`, reads:

> 0 (exact, bare GHY K\*sqrt(|gamma|) == d_mu(sqrt(-g) n^mu)/||nabla F|| on both xi2=0 and xi2=1/4; bulk and boundary stored separately)

That is the **divided** form $K\sqrt{|\gamma|} = \partial_\mu(\sqrt{-g}\,n^\mu)/\|\nabla F\|$.

The implementation (`scripts/fields.py`, `curvature_4d`) computes
`GHY_bare_jet = K_extr * b3["sq"]` and `GHY_div_jet = div_flux * norm_F`, where `div_flux` $= \partial_\mu(\sqrt{-g}\,n^\mu)$ and `norm_F` $= \|\nabla F\|$, and stores their difference as `gauss_codazzi_defect`. The numerical crosschecks (`scripts/numeric_crosscheck.py`) likewise evaluate the bare GHY density as `div_flux * norm_F`. The READMEs and PDFs of v1.0 state the **multiplicative** form $K\sqrt{|\gamma|} = \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$.

So the criteria text and the implementation/documentation disagree by the placement of $\|\nabla F\|$. In general the two right-hand sides, $\partial_\mu(\sqrt{-g}\,n^\mu)/\|\nabla F\|$ and $\|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$, differ by a factor $\|\nabla F\|^2$. The criterion entry is therefore not correct as written; this erratum does not treat it as correct. The criteria file is the pre-fixed anchor (SHA-256 `ea00ba87e559e1be2370f0768af9669799b3b35c3a4f64d0c031714fe849324f`, logged in `inputs/acceptance_criteria_prefix_log.txt`) and is **not changed** in v1.0.1. This erratum records the discrepancy instead.

### Which form is implemented, and which is correct

The implemented and documented form is the multiplicative one:
$$K\sqrt{|\gamma|} = \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu), \qquad n^\mu = \nabla^\mu F/\|\nabla F\|.$$

Reason. With the surface $F = r - r_0 - \Delta(\theta) = 0$ and the surface-adapted coordinate $\rho = r - \Delta(\theta)$, the change of coordinates $(t,\rho,\theta,\phi)\to(t,r,\theta,\phi)$ has Jacobian determinant 1. In the adapted coordinates $g^{\rho\rho} = \|\nabla F\|^2$, and the cofactor identity gives $\det(g)\,g^{\rho\rho} = \det(\gamma)$, hence
$$\sqrt{|\gamma|} = \|\nabla F\|\,\sqrt{-g}.$$
Since $K = \nabla_\mu n^\mu = \frac{1}{\sqrt{-g}}\,\partial_\mu(\sqrt{-g}\,n^\mu)$, multiplication by $\sqrt{|\gamma|}$ gives the multiplicative form. The divided form would require $\sqrt{|\gamma|} = \sqrt{-g}/\|\nabla F\|$, which holds only if $\|\nabla F\| = 1$.

On the test surfaces of this package $\|\nabla F\| \ne 1$: its constant term is $3/4$ for case 0 and $4/5$ for case 1. The two forms are therefore distinguishable here, and the divided form does not hold.

### Evidence for part A: `scripts/check_ghy_density_identity.py`

`scripts/run_all.py` runs this script after `scripts/verify_results.py`. It writes no file and reads no stored result. It checks only the GHY density identity and its multiplicative normalisation; it is not a Gauss--Codazzi proof and not a check of an EH--Gauss--Codazzi decomposition.

- Part A, independent SymPy derivation with a generic symmetric $4\times4$ metric: Jacobian determinant $=1$; adapted $g^{\rho\rho} = \|\nabla F\|^2$; $\det(g)\,\|\nabla F\|^2 = \det(\gamma)$; on an exact rational Lorentzian sample $\sqrt{|\gamma|} = \|\nabla F\|\sqrt{-g}$ and $\sqrt{|\gamma|} \ne \sqrt{-g}/\|\nabla F\|$. Result: 7/7.
- Part B, exact rational jets with the routines of `scripts/fields.py`: 74 evaluations (level 1: cases 0 and 1, $\xi_2=0$ and $\xi_2=1/4$, modes orig/tilde/naive, sectors all/H0/H2/KRW; level 2: cases 0 and 1, both $\xi_2$, orig/tilde with sector all, orig with the three components, and orig at $\xi_2=0$ with sectors H0/H2/KRW). In every evaluation $K\sqrt{|\gamma|}$ equals $\|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$ exactly, differs from $\partial_\mu(\sqrt{-g}\,n^\mu)/\|\nabla F\|$, $\sqrt{|\gamma|} = \|\nabla F\|\sqrt{-g}$ holds, and $\|\nabla F\| \ne 1$. Result: 74/74. If any of these checks fails, `run_all.py` returns exit code 1.

### B. The computed residual is not a full EH--Gauss--Codazzi decomposition residual

`scripts/fields.py`, lines 345--359, checks the equality of the trace $K = \gamma^{ab}K_{ab}$ with $\nabla_\mu n^\mu$ (key `K_vs_div_defect`) and the GHY density identity built from it, $K\sqrt{|\gamma|} - \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$ (stored under the key `gauss_codazzi_defect`). No decomposition of the Einstein--Hilbert term into $R^{(4)}$, $R^{(3)}$, the quadratic extrinsic-curvature terms and the required divergence term is computed. The separate storage of bulk and boundary densities and the vanishing of this density identity are therefore not, by themselves, a proof that the full action has no double counting.

The over-broad naming appears in the v1.0 README EN/HU line 13, in section 2 of the v1.0 PDFs, in the convention text written by `scripts/compute.py` line 73 ("Gauss-Codazzi identity ... verified algebraically to zero; zero double counting.") and in the key name `gauss_codazzi_defect`. `scripts/compute.py` and `results/de7_s2e22.json` are unchanged in v1.0.1, so that the stored numbers and hashes stay identical to v1.0. The convention text at `compute.py` line 73 and the key `gauss_codazzi_defect` are therefore retained as over-broad historical names; both mean only the GHY density identity described above.

### Scope of the claim

The verified claim is narrowed to: **GHY trace/divergence and density consistency; separate bulk/boundary bookkeeping.**
The stored check `gauss_codazzi_defect` $= 0$ establishes exactly one identity, $K\sqrt{|\gamma|} - \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu) = 0$, on the prescribed test surfaces $\xi_2=0$ and $\xi_2=1/4$, through the stored orders, for the evaluations listed in the README. Together with the separate storage of bulk and boundary densities, this shows that the bare GHY density used here is the surface divergence of $\sqrt{-g}\,n^\mu$ with the correct volume factor. The full Gauss--Codazzi/EH decomposition and the claim that the full action has no double counting are **NOT verified**. The check does not check the criteria text in its divided form, and it is not a statement about matched stellar surfaces. No new 4D computation was done for v1.0.1. The v1.0 wording "zero double counting" is narrowed accordingly in the README and the PDFs of v1.0.1. The stored result `results/de7_s2e22.json` is unchanged from v1.0; its convention text `bulk_boundary_separation` still contains the v1.0 phrase "zero double counting" and is to be read with this narrowed scope.

This is a same-author internal control on prescribed off-shell test profiles, not stellar matching and not independent validation. The inherited G03 gate remains FAIL.

## Magyar

Az S22-01 két részből áll: (A) a kritérium képletében hibás a normálási tényező, és (B) a kiszámított residual neve tágabb annál, amit ellenőriz.

### A. Az eltérés a képletben

Az előre rögzített elfogadási kritériumfájl, az `inputs/acceptance_criteria_v1_0.json`, `exact_algebraic_criteria.gauss_codazzi_bulk_boundary_no_double_counting` bejegyzése így szól:

> 0 (exact, bare GHY K\*sqrt(|gamma|) == d_mu(sqrt(-g) n^mu)/||nabla F|| on both xi2=0 and xi2=1/4; bulk and boundary stored separately)

Ez az **osztásos** alak: $K\sqrt{|\gamma|} = \partial_\mu(\sqrt{-g}\,n^\mu)/\|\nabla F\|$.

A megvalósítás (`scripts/fields.py`, `curvature_4d`) a `GHY_bare_jet = K_extr * b3["sq"]` és a `GHY_div_jet = div_flux * norm_F` értékeket számítja, ahol `div_flux` $= \partial_\mu(\sqrt{-g}\,n^\mu)$ és `norm_F` $= \|\nabla F\|$, és a különbségüket `gauss_codazzi_defect` néven tárolja. A numerikus keresztellenőrzések (`scripts/numeric_crosscheck.py`) szintén `div_flux * norm_F` alakban értékelik ki a csupasz GHY sűrűséget. A v1.0 README-i és PDF-jei a **szorzásos** alakot írják: $K\sqrt{|\gamma|} = \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$.

A kritérium szövege és a megvalósítás/dokumentáció tehát a $\|\nabla F\|$ elhelyezésében tér el. A két jobb oldal, $\partial_\mu(\sqrt{-g}\,n^\mu)/\|\nabla F\|$ és $\|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$, általában $\|\nabla F\|^2$ tényezőben különbözik. A kritérium bejegyzése tehát a leírt alakjában nem helyes; ez a hibajegyzék nem kezeli helyesként. A kritériumfájl az előre rögzített horgony (SHA-256 `ea00ba87e559e1be2370f0768af9669799b3b35c3a4f64d0c031714fe849324f`, naplózva az `inputs/acceptance_criteria_prefix_log.txt` fájlban), és a v1.0.1-ben **nem változik**. Az eltérést ez a hibajegyzék rögzíti.

### Melyik alak van megvalósítva, és melyik a helyes

A megvalósított és dokumentált alak a szorzásos:
$$K\sqrt{|\gamma|} = \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu), \qquad n^\mu = \nabla^\mu F/\|\nabla F\|.$$

Indoklás. Az $F = r - r_0 - \Delta(\theta) = 0$ felszín és a $\rho = r - \Delta(\theta)$ felszínhez igazított koordináta mellett a $(t,\rho,\theta,\phi)\to(t,r,\theta,\phi)$ koordinátacsere Jacobi-determinánsa 1. Az igazított koordinátákban $g^{\rho\rho} = \|\nabla F\|^2$, és az előjeles aldetermináns azonossága szerint $\det(g)\,g^{\rho\rho} = \det(\gamma)$, ezért
$$\sqrt{|\gamma|} = \|\nabla F\|\,\sqrt{-g}.$$
Mivel $K = \nabla_\mu n^\mu = \frac{1}{\sqrt{-g}}\,\partial_\mu(\sqrt{-g}\,n^\mu)$, $\sqrt{|\gamma|}$-val szorozva a szorzásos alak adódik. Az osztásos alakhoz $\sqrt{|\gamma|} = \sqrt{-g}/\|\nabla F\|$ kellene, ami csak $\|\nabla F\| = 1$ esetén áll fenn.

A csomag tesztfelszínein $\|\nabla F\| \ne 1$: konstans tagja a 0. esetben $3/4$, az 1. esetben $4/5$. A két alak itt tehát megkülönböztethető, és az osztásos alak nem áll fenn.

### Bizonyíték az A. részhez: `scripts/check_ghy_density_identity.py`

A `scripts/run_all.py` ezt a szkriptet a `scripts/verify_results.py` után futtatja. Nem ír fájlt, és nem olvas tárolt eredményt. Ez a szkript csak a GHY-sűrűségazonosságot és annak szorzásos normálását ellenőrzi; nem Gauss--Codazzi-bizonyítás és nem az EH--Gauss--Codazzi-felbontás ellenőrzése.

- A rész, független SymPy-levezetés általános szimmetrikus $4\times4$-es metrikával: a Jacobi-determináns $=1$; az igazított $g^{\rho\rho} = \|\nabla F\|^2$; $\det(g)\,\|\nabla F\|^2 = \det(\gamma)$; egy pontos racionális, Lorentz-szignatúrájú mintán $\sqrt{|\gamma|} = \|\nabla F\|\sqrt{-g}$ és $\sqrt{|\gamma|} \ne \sqrt{-g}/\|\nabla F\|$. Eredmény: 7/7.
- B rész, pontos racionális jetek a `scripts/fields.py` rutinjaival: 74 kiértékelés (1. szint: 0. és 1. eset, $\xi_2=0$ és $\xi_2=1/4$, orig/tilde/naive mód, all/H0/H2/KRW szektor; 2. szint: 0. és 1. eset, mindkét $\xi_2$, orig/tilde all szektorral, orig a három komponenssel, és orig $\xi_2=0$ mellett H0/H2/KRW szektorral). Minden kiértékelésben $K\sqrt{|\gamma|}$ pontosan egyenlő $\|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$-vel, különbözik $\partial_\mu(\sqrt{-g}\,n^\mu)/\|\nabla F\|$-től, fennáll $\sqrt{|\gamma|} = \|\nabla F\|\sqrt{-g}$, és $\|\nabla F\| \ne 1$. Eredmény: 74/74. Ha ezek közül bármelyik ellenőrzés nem elégül ki, a `run_all.py` 1-es kilépési kóddal tér vissza.

### B. A kiszámított residual nem egy egész EH--Gauss--Codazzi-felbontás residualja

A `scripts/fields.py` 345--359. sora a $K = \gamma^{ab}K_{ab}$ nyom és a $\nabla_\mu n^\mu$ egyezését (kulcs: `K_vs_div_defect`), valamint az ebből felépített GHY-sűrűségazonosságot, $K\sqrt{|\gamma|} - \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu)$-t ellenőrzi (tárolt kulcs: `gauss_codazzi_defect`). Az Einstein--Hilbert-tag $R^{(4)}$-re, $R^{(3)}$-ra, a külső görbület kvadratikus tagjaira és a szükséges divergenciatagra való felbontása nem kerül kiszámításra. A térfogati és peremsűrűségek elkülönített tárolása és ennek a sűrűségazonosságnak a zérusa ezért önmagában nem bizonyítja, hogy a egész hatásban nincs dupla számolás.

A túl tág megnevezés megjelenik a v1.0 EN/HU README 13. sorában, a v1.0 PDF-ek 2. szakaszában, a `scripts/compute.py` 73. sora által írt konvenciószövegben („Gauss-Codazzi identity ... verified algebraically to zero; zero double counting.”) és a `gauss_codazzi_defect` kulcsnévben. A `scripts/compute.py` és a `results/de7_s2e22.json` a v1.0.1-ben változatlan, hogy a tárolt számok és hash-ek azonosak maradjanak a v1.0-val. A `compute.py` 73. sorának konvenciószövege és a `gauss_codazzi_defect` kulcs ezért túl tág történeti névként marad meg; mindkettő csak a fent leírt GHY-sűrűségazonosságot jelenti.

### Az állítás hatóköre

Az igazolt állítás szűkített hatóköre: **GHY nyom/divergencia és sűrűségkonzisztencia; külön térfogati/perem-könyvelés.**
A tárolt `gauss_codazzi_defect` $= 0$ ellenőrzés pontosan egy azonosságot igazol, a $K\sqrt{|\gamma|} - \|\nabla F\|\,\partial_\mu(\sqrt{-g}\,n^\mu) = 0$ azonosságot, az előírt $\xi_2=0$ és $\xi_2=1/4$ tesztfelszíneken, a tárolt rendekig, a README-ben felsorolt kiértékelésekre. A térfogati és peremsűrűségek elkülönített tárolásával együtt ez azt mutatja, hogy az itt használt csupasz GHY sűrűség a $\sqrt{-g}\,n^\mu$ felületi divergenciája a helyes térfogati tényezővel. A egész Gauss--Codazzi/EH-felbontás és az az állítás, hogy a egész hatásban nincs dupla számolás, **NINCS igazolva**. Az ellenőrzés nem ellenőrzi a kritérium szövegét az osztásos alakjában, és nem állítás illesztett csillagfelszínekről. A v1.0.1-hez nem készült új 4D-számítás. A v1.0 „dupla számolás kizárása” megfogalmazását a v1.0.1 README-i és PDF-jei ennek megfelelően szűkítik. A tárolt `results/de7_s2e22.json` eredmény a v1.0-hoz képest változatlan; a `bulk_boundary_separation` konvenciószövege továbbra is tartalmazza a v1.0 „zero double counting” kifejezését, amelyet ezzel a szűkített hatókörrel kell olvasni.

Ez azonos szerzőjű belső kontroll előírt off-shell tesztprofilokon, nem csillagillesztés és nem független validáció. Az örökölt G03 kapu továbbra is FAIL.
