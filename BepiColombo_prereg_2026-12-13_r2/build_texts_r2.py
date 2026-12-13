#!/usr/bin/env python3
# Writes README_EN.md, README_HU.md, ZENODO_ACADEMIA_METADATA_EN_HU.txt and LICENSE_NOTICE.txt for the r2 package
# from bepicolombo_prereg_r2_numbers.json. (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
N = json.load(open(os.path.join(HERE, "bepicolombo_prereg_r2_numbers.json"), encoding="utf-8"))
C = N["caps_6pulsar"]; M = N["comparison"]; SN = {r["id"]: r for r in N["sigma_scenarios_SN"]}; RG = {r["id"]: r for r in N["ranges"]}
LIC_EN = "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission."
LIC_HU = "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével."

def e(x, nd=3): return "%.*e" % (nd - 1, x)
def h(s): return s.replace(".", ",")
def f(x, nd=3, hu=False):
    s = e(x, nd); return h(s) if hu else s
def d(x, nd=3, hu=False):
    s = "%.*f" % (nd, x); return h(s) if hu else s

def cap_table(hu):
    rows = [("Cassini 2 sigma (unconditional)" if not hu else "Cassini 2 sigma (feltétel nélkül)", "--", N["cassini"]["b_2sigma"], N["cassini"]["alphaY_cap"], None, N["cassini"]["b_2sigma"] / N["r1_placeholder"]["one_minus_gamma"]),
            ("r1 placeholder (conditional Brans-Dicke)" if not hu else "r1 helyettesítő (feltételes Brans-Dicke)", "--", N["r1_placeholder"]["one_minus_gamma"], None, None, 1.0)]
    names = {"std_R271_all": ("6-pulsar standard, dchi2=2.71, all 6 EOS", "6 pulzáros standard, dchi2=2,71, mind a 6 EOS"),
             "std_R271_noH4": ("6-pulsar standard, dchi2=2.71, without H4", "6 pulzáros standard, dchi2=2,71, H4 nélkül"),
             "std_R384_all": ("6-pulsar standard, dchi2=3.84, all 6 EOS", "6 pulzáros standard, dchi2=3,84, mind a 6 EOS"),
             "std_R384_noH4": ("6-pulsar standard, dchi2=3.84, without H4", "6 pulzáros standard, dchi2=3,84, H4 nélkül"),
             "cons_C384_all": ("6-pulsar conservative C3.84, all 6 EOS", "6 pulzáros konzervatív C3,84, mind a 6 EOS"),
             "cons_C384_noH4": ("6-pulsar conservative C3.84, without H4", "6 pulzáros konzervatív C3,84, H4 nélkül")}
    for k in names:
        c = C[k]; rows.append((names[k][1 if hu else 0], c["eos"], c["one_minus_gamma"], c["alphaY"], c["omegaBD_min"], M[k]["ratio_to_r1_placeholder"]))
    out = []
    for nm, eos, b, aY, w, r in rows:
        if aY is None:
            import math; aY = 4 * math.pi * b / (2 - b)
        if w is None: w = 1 / b - 2   # omega_BD = 1/(1 - gamma) - 2
        out.append("| %s | %s | %s | %s | %s | %s |" % (nm, eos, f(b, 4, hu), f(aY, 4, hu), f(w, 4, hu), d(r, 3, hu)))
    return "\n".join(out)

def sn_table(hu):
    keys = [("DMC2020", "DMC20"), ("IESS2021", "I21"), ("MIL2002", "M02"), ("IMP2017_ALL", "I17a"), ("DIS2021_LO", "dS21 lo"), ("IMP2017_ONE", "I17b"), ("DIS2021_HI", "dS21 hi")]
    out = []
    for sid, k in keys:
        r = SN[sid]
        out.append("| %s | %s | %s | %s | %s | %s | %s |" % (k, f(r["sigma_gamma"], 2, hu), d(r["SN_cassini"], 2, hu), d(r["SN_cons_C384_all"], 2, hu),
                                                         d(r["SN_cons_C384_noH4"], 2, hu), d(r["SN_std_R271_all"], 2, hu), d(r["SN_std_R271_noH4"], 2, hu)))
    return "\n".join(out)

def range_table(hu):
    out = []
    for rid in ("earth_mean", "lab_granite", "sun_mean", "interplanetary_1AU"):
        r = RG[rid]
        out.append("| %s | %s | %s | %s | %s |" % (rid, f(r["rho_kg_m3"], 4, hu), f(r["lambda_min_cassini_m"], 3, hu), f(r["lambda_min_std_m"], 3, hu), f(r["lambda_min_cons_m"], 3, hu)))
    return "\n".join(out)

SP = N["eos_span_std_R271"]
B1 = N["r1_placeholder"]["one_minus_gamma"]

EN = f"""# TAL H-noV: pre-registered BepiColombo MORE PPN gamma prediction, revision r2 (2026-12-13, UTC)

Author: David Szabolcsi (ORCID: 0009-0005-6300-074X)

{LIC_EN}

Status: research computation, not peer reviewed. Nothing has been uploaded or published. This folder is prepared for the author's review. Hungarian version: README_HU.md.

## What changed from r1 to r2
r1 used a conditional Brans-Dicke placeholder for the strong-field cap, 1 - gamma <= {e(B1)} (PSR J0337+1715, omega_BD > 140000, assuming Brans-Dicke-like neutron-star sensitivity). Step A (TAL neutron-star scalar sensitivity and joint 6-pulsar bound, same date) derived TAL's own neutron-star sensitivities for 6 equations of state (SLy, APR4, T1, T2, MPA1, H4) and combined 6 published systems (PSR J0337+1715, J0737-3039A/B, J1738+0333, J0348+0432, J2222-0137, J1909-3744). r2 replaces the placeholder with these derived caps. The sign prediction, the Cassini cap, the 4 outcomes, the citations and the validity limits are unchanged from r1; Outcome 1 now carries labels that refer to the 6-pulsar caps.

Honest status: r1 was prepared before the author knew any MORE gamma estimate; Step A and r2 were computed later on the same day, still before any published MORE gamma result is known to the author. The date is the preparation date; the binding public timestamp is the deposit date at the repository chosen by the author. Web searches on 2026-12-13 found no published MORE gamma estimate. Cruise-phase solar-conjunction tracking since 2021 exists in the MORE archive and is not accessible to the author; science operations start in April 2027 (ESA).

## Pre-registered prediction (r2)
- Sign: gamma < 1 strictly.
- Size, unconditional (Cassini 2 sigma): 0 < 1 - gamma <= {e(N['cassini']['b_2sigma'], 2)} (alpha_Y <= {N['cassini']['alphaY_cap']:.16e}).
- Size, TAL 6-pulsar standard (Delta chi^2 = 2.71): 0 < 1 - gamma <= {e(C['std_R271_all']['one_minus_gamma'])} (all 6 EOS, weakest H4); {e(C['std_R271_noH4']['one_minus_gamma'])} without H4. EOS span {e(SP['lowest'])} ({SP['lowest_eos']}) to {e(SP['highest'])} ({SP['highest_eos']}).
- Size, TAL 6-pulsar conservative (C3.84, robust upper ceiling): 0 < 1 - gamma <= {e(C['cons_C384_all']['one_minus_gamma'])}; {e(C['cons_C384_noH4']['one_minus_gamma'])} without H4.
- Exact map: alpha_0 = -sqrt(alpha_Y/(4 pi)), beta_0 = 0, zeta = alpha_Y/(4 pi + alpha_Y), 1 - gamma = 2 zeta, lambda = c/sqrt(alpha_Y G rho).

| cap | EOS | 1 - gamma <= | alpha_Y <= | omega_BD >= | ratio to r1 placeholder |
|---|---|---|---|---|---|
{cap_table(False)}

The standard cap is {d(M['std_R271_all']['ratio_to_r1_placeholder'])} times the r1 placeholder ({d(M['std_R271_noH4']['ratio_to_r1_placeholder'])} without H4): the derivation confirms the placeholder in size and replaces it with TAL's own strong-field calculation. The standard cap benefits from the favourable sign of the J0337+1715 measurement; the conservative cap ({e(C['cons_C384_all']['one_minus_gamma'])}, {d(M['cons_C384_all']['ratio_to_r1_placeholder'])} times the placeholder) gives no credit for it and is the robust upper ceiling.

## Decision protocol (d = 1 - gamma-hat; inclusive boundaries; first published MORE result governs)
1. 3 sigma_gamma <= d <= 2.5e-5: positive support for the H-noV sign and range; a necessary consistency pass only, because gamma < 1 is shared with massless Brans-Dicke theories. Labels: (a) d <= {e(C['std_R271_all']['one_minus_gamma'])}: pulsar-compatible; (b) between the standard and the conservative cap {e(C['cons_C384_all']['one_minus_gamma'])}; (c) above the conservative cap: in tension with the Step A bound.
2. gamma-hat - 1 >= 3 sigma_gamma: wrong-sign falsification of the attractive long-range scalar H-noV branch.
3. |gamma-hat - 1| < 3 sigma_gamma: null result; limit alpha_Y <= 4 pi b/(2 - b), b = (1 - gamma-hat) + 2 sigma_gamma.
4. d >= 3 sigma_gamma and d > 2.5e-5: right sign but above the Cassini cap; no TAL claim.

| key | sigma_gamma | S/N Cassini | S/N cons (all) | S/N cons (no H4) | S/N std (all) | S/N std (no H4) |
|---|---|---|---|---|---|---|
{sn_table(False)}

S/N = cap on 1 - gamma divided by sigma_gamma, for the published simulated MORE sigma_gamma values (DMC20 De Marchi & Cascioli 2020; I21 Iess et al. 2021; M02 Milani et al. 2002; I17a/I17b Imperi & Iess 2017; dS21 di Stefano et al. 2021).

| medium | rho [kg/m^3] | lambda_min Cassini [m] | lambda_min 6-pulsar std [m] | lambda_min 6-pulsar cons [m] |
|---|---|---|---|---|
{range_table(False)}

## Files
- prereg_BepiColombo_r2_EN.pdf, prereg_BepiColombo_r2_HU.pdf (3 pages each) and their .tex sources
- bepicolombo_prereg_r2.py: deterministic computation, reads inputs/, writes the JSON and the figure; --check compares byte by byte
- bepicolombo_prereg_r2_numbers.json, fig_bepicolombo_prereg_r2.png
- build_docs_r2.py: writes the .tex files from the JSON and compiles the PDFs (pdflatex)
- build_texts_r2.py: writes this README, the Hungarian README, the metadata and the licence notice
- inputs/: unchanged Step A files tal_pulsar_numbers.json and pulsar_bounds_summary.csv, plus INPUT_SOURCES.txt (source paths, SHA-256, Step A ZIP SHA-256)
- LICENSE_NOTICE.txt, ZENODO_ACADEMIA_METADATA_EN_HU.txt, SHA256SUMS

## Verify
    sha256sum -c SHA256SUMS
    python3 bepicolombo_prereg_r2.py --check
    python3 build_docs_r2.py --no-pdf     # optional: regenerate the .tex sources
Needs python3 and matplotlib.

## Limits
- Conditional on the r2 operational long-range PPN assumption (exp(-phi) ~ 1, homogeneous density estimate). No present detection is claimed (Cassini is +0.91 sigma on the gamma > 1 side). TAL is not claimed to be true.
- The 6-pulsar caps inherit the Step A assumptions (Gaussian independent likelihoods, leading-order dipole formula, published GR-based masses, six EOSs, H4 kept as stiff extreme).
- gamma < 1 cannot separate TAL H-noV from a massless Brans-Dicke scalar with the same 1 - gamma.
- The MORE sigma_gamma values are published simulations, not measurements.
"""

HU = f"""# TAL H-noV: előzetesen regisztrált BepiColombo MORE PPN gamma jóslat, r2 változat (2026-12-13, UTC)

Szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)

{LIC_HU}

Státusz: kutatási számítás, nem lektorált. Semmi nincs feltöltve vagy közzétéve. A mappa a szerző átnézésére készült. Angol változat: README_EN.md.

## Mi változott az r1-hez képest az r2-ben
Az r1 az erős terű korláthoz feltételes Brans-Dicke helyettesítő értéket használt, 1 - gamma <= {h(e(B1))} (PSR J0337+1715, omega_BD > 140000, Brans-Dicke-szerű neutroncsillag-érzékenységet feltételezve). Az A lépés (a TAL neutroncsillag skalár-érzékenysége és a közös 6 pulzáros korlát, ugyanaznap) 6 állapotegyenletre (SLy, APR4, T1, T2, MPA1, H4) levezette a TAL saját neutroncsillag-érzékenységeit, és 6 publikált rendszert vont össze (PSR J0337+1715, J0737-3039A/B, J1738+0333, J0348+0432, J2222-0137, J1909-3744). Az r2 a helyettesítő értéket ezekkel a levezetett korlátokkal váltja fel. Az előjel-jóslat, a Cassini-korlát, a 4 kimenetel, a hivatkozások és az érvényességi határok változatlanok; az 1. kimenetel most a 6 pulzáros korlátokra utaló címkéket kap.

Őszinte státusz: az r1 azelőtt készült, hogy a szerző bármilyen MORE-gamma becslést ismert volna; az A lépés és az r2 ugyanazon a napon, később készült, de továbbra is azelőtt, hogy a szerző bármilyen megjelent MORE-gamma eredményt ismerne. A dátum az előkészítés napja; a kötelező nyilvános időbélyeg a szerző által választott tárolóba történő feltöltés dátuma. 2026-12-13-án webes keresésekkel nem találtunk megjelent MORE-gamma becslést. A 2021 óta tartó repülés közbeni napkonjunkciós követési adatok a MORE archívumában vannak, a szerző számára nem hozzáférhetők; a tudományos műveletek 2027 áprilisában indulnak (ESA).

## Előzetesen regisztrált jóslat (r2)
- Előjel: szigorúan gamma < 1.
- Nagyság, feltétel nélkül (Cassini 2 sigma): 0 < 1 - gamma <= {h(e(N['cassini']['b_2sigma'], 2))} (alpha_Y <= {h(N['cassini']['alphaY_cap'].__format__('.16e'))}).
- Nagyság, TAL 6 pulzáros standard (Delta chi^2 = 2,71): 0 < 1 - gamma <= {f(C['std_R271_all']['one_minus_gamma'], 3, True)} (mind a 6 EOS, leggyengébb a H4); H4 nélkül {f(C['std_R271_noH4']['one_minus_gamma'], 3, True)}. EOS-tartomány: {f(SP['lowest'], 3, True)} ({SP['lowest_eos']}) – {f(SP['highest'], 3, True)} ({SP['highest_eos']}).
- Nagyság, TAL 6 pulzáros konzervatív (C3,84, robusztus felső plafon): 0 < 1 - gamma <= {f(C['cons_C384_all']['one_minus_gamma'], 3, True)}; H4 nélkül {f(C['cons_C384_noH4']['one_minus_gamma'], 3, True)}.
- Pontos leképezés: alpha_0 = -sqrt(alpha_Y/(4 pi)), beta_0 = 0, zeta = alpha_Y/(4 pi + alpha_Y), 1 - gamma = 2 zeta, lambda = c/sqrt(alpha_Y G rho).

| korlát | EOS | 1 - gamma <= | alpha_Y <= | omega_BD >= | arány az r1 helyettesítőhöz |
|---|---|---|---|---|---|
{cap_table(True)}

A standard korlát az r1 helyettesítő érték {d(M['std_R271_all']['ratio_to_r1_placeholder'], 3, True)}-szerese (H4 nélkül {d(M['std_R271_noH4']['ratio_to_r1_placeholder'], 3, True)}-szerese): a levezetés nagyságban megerősíti a helyettesítő értéket, és a TAL saját erős terű számításával váltja fel. A standard korlát kihasználja a J0337+1715 mérés kedvező előjelét; a konzervatív korlát ({f(C['cons_C384_all']['one_minus_gamma'], 3, True)}, a helyettesítő {d(M['cons_C384_all']['ratio_to_r1_placeholder'], 3, True)}-szerese) ezt nem számítja be, ezért ez a robusztus felső plafon.

## Döntési protokoll (d = 1 - gamma-kalap; zárt határok; az első közölt MORE-eredmény számít)
1. 3 sigma_gamma <= d <= 2,5e-5: pozitív támogatás a H-noV előjelének és tartományának; csak szükséges konzisztencia-próba, mert a gamma < 1 közös a tömeg nélküli Brans-Dicke elméletekkel. Címkék: (a) d <= {f(C['std_R271_all']['one_minus_gamma'], 3, True)}: a pulzárkorláttal összefér; (b) a standard és a konzervatív korlát ({f(C['cons_C384_all']['one_minus_gamma'], 3, True)}) között; (c) a konzervatív korlát fölött: feszültség az A lépés korlátjával.
2. gamma-kalap - 1 >= 3 sigma_gamma: rossz előjelű cáfolata a vonzó, hosszú hatótávú skalár H-noV ágnak.
3. |gamma-kalap - 1| < 3 sigma_gamma: nulleredmény; korlát: alpha_Y <= 4 pi b/(2 - b), b = (1 - gamma-kalap) + 2 sigma_gamma.
4. d >= 3 sigma_gamma és d > 2,5e-5: jó előjel, de a Cassini-korlát fölött; TAL-állítást nem teszünk.

| kulcs | sigma_gamma | S/N Cassini | S/N konz. (mind) | S/N konz. (H4 nélkül) | S/N std (mind) | S/N std (H4 nélkül) |
|---|---|---|---|---|---|---|
{sn_table(True)}

S/N = az 1 - gamma korlátja osztva sigma_gamma-val, a megjelent szimulált MORE sigma_gamma értékekre (DMC20 De Marchi & Cascioli 2020; I21 Iess és mások 2021; M02 Milani és mások 2002; I17a/I17b Imperi & Iess 2017; dS21 di Stefano és mások 2021).

| közeg | rho [kg/m^3] | lambda_min Cassini [m] | lambda_min 6 pulzáros std [m] | lambda_min 6 pulzáros konz. [m] |
|---|---|---|---|---|
{range_table(True)}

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
"""

META = f"""ZENODO / ACADEMIA METADATA (EN + HU), copy-paste ready - revision r2
Prepared 2026-12-13 (UTC). NOTHING HAS BEEN UPLOADED. Review first; the deposit date at the repository is the binding timestamp.
Author: David Szabolcsi (ORCID: 0009-0005-6300-074X)
{LIC_EN}
Szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
{LIC_HU}

=====================================================================
A. ZENODO, ENGLISH
=====================================================================
Resource type: Publication / Other (pre-registered prediction)    [alternative: Publication / Preprint]
Title: Pre-registered prediction of the PPN parameter gamma for BepiColombo MORE: the long-range TAL H-noV branch (revision r2)
Version: r2 (2026-12-13)
Language: eng
Authors: Szabolcsi, David (ORCID: 0009-0005-6300-074X); affiliation: independent researcher
License: Creative Commons Attribution Non Commercial 4.0 International (cc-by-nc-4.0). Commercial use only with the author's permission.
Keywords: Time Attraction Law; TAL; H-noV; PPN gamma; BepiColombo; MORE; Mercury Orbiter Radio-science Experiment; pre-registration; falsifiability; scalar-tensor gravity; pulsar timing; neutron-star sensitivity; Cassini
Description:
Revision r2 of the pre-registration of the PPN parameter gamma predicted by the long-range H-noV branch of the Time Attraction Law (TAL) for the BepiColombo Mercury Orbiter Radio-science Experiment (MORE). r2 replaces the conditional Brans-Dicke placeholder of r1 (1 - gamma <= {e(B1)}, from PSR J0337+1715) with the TAL-derived joint bounds from 6 published pulsar systems and 6 equations of state (Step A): standard 1 - gamma <= {e(C['std_R271_all']['one_minus_gamma'])} (all 6 EOS; {e(C['std_R271_noH4']['one_minus_gamma'])} without H4) and conservative 1 - gamma <= {e(C['cons_C384_all']['one_minus_gamma'])} (robust upper ceiling). The standard cap is {d(M['std_R271_all']['ratio_to_r1_placeholder'])} times the placeholder.
Prediction: gamma < 1 strictly; 0 < 1 - gamma <= 2.5e-5 unconditionally (Cassini 2 sigma).
Outcomes for the first published MORE result gamma-hat +- sigma_gamma, d = 1 - gamma-hat: (1) 3 sigma_gamma <= d <= 2.5e-5: positive support, a necessary consistency pass only, labelled by its position relative to the standard and conservative 6-pulsar caps; (2) gamma-hat - 1 >= 3 sigma_gamma: wrong-sign falsification of the attractive long-range scalar H-noV branch; (3) |gamma-hat - 1| < 3 sigma_gamma: null result with a tighter alpha_Y limit; (4) right sign above the Cassini cap: no TAL claim.
Limits: conditional on the r2 operational long-range PPN assumption; no present detection is claimed; the MORE sigma_gamma values are published simulations. Not peer reviewed.
Related identifiers: references 10.1038/nature01997; 10.1051/0004-6361/202038104; 10.1103/PhysRevD.66.082001; 10.1088/1361-6382/ab6ae0; 10.1007/s11214-021-00800-3; 10.1088/1361-6382/aa606d; 10.1088/1361-6382/abd301; 10.5281/zenodo.23964973. Is new version of: the r1 pre-registration (same title without "revision r2"), if r1 is deposited.
Files: prereg_BepiColombo_r2_EN.pdf, prereg_BepiColombo_r2_HU.pdf, bepicolombo_prereg_r2.py, bepicolombo_prereg_r2_numbers.json, fig_bepicolombo_prereg_r2.png, inputs/, README_EN.md, README_HU.md, SHA256SUMS (or the ZIP).

=====================================================================
B. ZENODO, MAGYAR
=====================================================================
Erőforrás típusa: Publikáció / Egyéb (előzetesen regisztrált jóslat)    [alternatíva: Publikáció / Preprint]
Cím: Előzetesen regisztrált jóslat a gamma PPN-paraméterre a BepiColombo MORE-hoz: a hosszú hatótávú TAL H-noV ág (r2 változat)
Verzió: r2 (2026-12-13)
Nyelv: hun
Szerzők: Szabolcsi, Dávid (ORCID: 0009-0005-6300-074X); intézmény: független kutató
Licenc: Creative Commons Nevezd meg! - Ne add el! 4.0 Nemzetközi (cc-by-nc-4.0). Kereskedelmi hasznosítás kizárólag a szerző engedélyével.
Kulcsszavak: Idővonzás Törvény; TAL; H-noV; PPN gamma; BepiColombo; MORE; előzetes regisztráció; hamisíthatóság; skalár-tenzor gravitáció; pulzáridőzítés; neutroncsillag-érzékenység; Cassini
Leírás:
Az Idővonzás Törvény (TAL) hosszú hatótávú H-noV ága által jósolt gamma PPN-paraméter előzetes regisztrációjának r2 változata a BepiColombo Mercury Orbiter Radio-science Experiment (MORE) számára. Az r2 az r1 feltételes Brans-Dicke helyettesítő értékét (1 - gamma <= {h(e(B1))}, a PSR J0337+1715 alapján) a TAL-ból levezetett közös korlátokkal váltja fel, amelyek 6 publikált pulzárrendszerből és 6 állapotegyenletből származnak (A lépés): standard 1 - gamma <= {f(C['std_R271_all']['one_minus_gamma'], 3, True)} (mind a 6 EOS; H4 nélkül {f(C['std_R271_noH4']['one_minus_gamma'], 3, True)}) és konzervatív 1 - gamma <= {f(C['cons_C384_all']['one_minus_gamma'], 3, True)} (robusztus felső plafon). A standard korlát a helyettesítő érték {d(M['std_R271_all']['ratio_to_r1_placeholder'], 3, True)}-szerese.
Jóslat: szigorúan gamma < 1; feltétel nélkül 0 < 1 - gamma <= 2,5e-5 (Cassini 2 sigma).
Kimenetelek az első közölt MORE-eredményre (gamma-kalap +- sigma_gamma, d = 1 - gamma-kalap): (1) 3 sigma_gamma <= d <= 2,5e-5: pozitív támogatás, csak szükséges konzisztencia-próba, a standard és a konzervatív 6 pulzáros korláthoz viszonyított címkével; (2) gamma-kalap - 1 >= 3 sigma_gamma: rossz előjelű cáfolata a vonzó, hosszú hatótávú skalár H-noV ágnak; (3) |gamma-kalap - 1| < 3 sigma_gamma: nulleredmény szigorúbb alpha_Y korláttal; (4) jó előjel a Cassini-korlát fölött: TAL-állítást nem teszünk.
Határok: az r2 működési hosszú hatótávú PPN feltevéshez kötött; jelenlegi kimutatást nem állítunk; a MORE sigma_gamma értékek megjelent szimulációk. Nem lektorált.
Kapcsolódó azonosítók: mint az angol részben.
Csatolandó fájlok: mint az angol részben.

=====================================================================
C. ACADEMIA.EDU, ENGLISH
=====================================================================
Title: Pre-registered prediction of the PPN parameter gamma for BepiColombo MORE: the long-range TAL H-noV branch (revision r2)
Paper type: Working paper / pre-registration
Abstract: Revision r2 fixes the sign and size of gamma - 1 predicted by the long-range H-noV branch of the Time Attraction Law for BepiColombo MORE: gamma < 1, 0 < 1 - gamma <= 2.5e-5 (Cassini), and TAL-derived 6-pulsar caps 1 - gamma <= {e(C['std_R271_all']['one_minus_gamma'])} (standard) and <= {e(C['cons_C384_all']['one_minus_gamma'])} (conservative), replacing the r1 conditional Brans-Dicke placeholder {e(B1)}. It defines four exhaustive outcomes for a published MORE result. No present detection is claimed.
Tags: Time Attraction Law; PPN parameter gamma; BepiColombo; MORE; pulsar timing; Cassini; scalar-tensor gravity; pre-registration
Licence note: {LIC_EN}

=====================================================================
D. ACADEMIA.EDU, MAGYAR
=====================================================================
Cím: Előzetesen regisztrált jóslat a gamma PPN-paraméterre a BepiColombo MORE-hoz: a hosszú hatótávú TAL H-noV ág (r2 változat)
Típus: Munkaanyag / előzetes regisztráció
Kivonat: Az r2 változat rögzíti az Idővonzás Törvény hosszú hatótávú H-noV ága által a BepiColombo MORE számára jósolt gamma - 1 előjelét és nagyságát: gamma < 1, 0 < 1 - gamma <= 2,5e-5 (Cassini), valamint a TAL-ból levezetett 6 pulzáros korlátokat, 1 - gamma <= {f(C['std_R271_all']['one_minus_gamma'], 3, True)} (standard) és <= {f(C['cons_C384_all']['one_minus_gamma'], 3, True)} (konzervatív), amelyek az r1 feltételes Brans-Dicke helyettesítő értékét ({h(e(B1))}) váltják fel. Négy, minden lehetőséget lefedő kimenetelt határoz meg a közölt MORE-eredményre. Jelenlegi kimutatást nem állítunk.
Címkék: Idővonzás Törvény; PPN gamma; BepiColombo; MORE; pulzáridőzítés; Cassini; skalár-tenzor gravitáció; előzetes regisztráció
Licencsor: {LIC_HU}

=====================================================================
E. BEFORE YOU DEPOSIT / DEPOZITÁLÁS ELŐTT
=====================================================================
EN: Read both PDFs. Decide whether r1 is deposited first or only r2. Upload the files individually and optionally the ZIP. Later changes must be a new version.
HU: Olvasd át mindkét PDF-et. Döntsd el, hogy előbb az r1 kerül-e feltöltésre, vagy csak az r2. A fájlokat külön-külön töltsd fel, a ZIP opcionális. Minden további változtatás új verzió legyen.
"""

LIC = f"""Author: David Szabolcsi (ORCID: 0009-0005-6300-074X)
{LIC_EN}

Szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
{LIC_HU}

Licence text: https://creativecommons.org/licenses/by-nc/4.0/ (CC BY-NC 4.0 International).
A licenc szövege: https://creativecommons.org/licenses/by-nc/4.0/deed.hu
"""
for name, txt in (("README_EN.md", EN), ("README_HU.md", HU), ("ZENODO_ACADEMIA_METADATA_EN_HU.txt", META), ("LICENSE_NOTICE.txt", LIC)):
    open(os.path.join(HERE, name), "w", encoding="utf-8", newline="\n").write(txt)
print("texts written")
