#!/usr/bin/env python3
# build_texts.py - README, licence notice, input sources, Zenodo/Academia metadata, SHA256SUMS and ZIP
# David Szabolcsi (ORCID: 0009-0005-6300-074X), 2026-12-14. CC BY-NC 4.0 International.
# Modes: (none) write texts; --package write texts + SHA256SUMS + ZIP; --check rebuild texts in a temp folder and compare bytes.
import csv, hashlib, json, os, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = "TAL_mikro_akcio_2026-12-14"
ZIPNAME = PKG + "_EN_HU.zip"
META = "ZENODO_ACADEMIA_METADATA_EN_HU.txt"
LIC_HU = "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével."
LIC_EN = "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission."
DOI_PRIO = "10.5281/zenodo.25154786"
DOI_8B = "10.5281/zenodo.25157418"
DOI_R2 = "10.5281/zenodo.25159054"
DOI_GATE = "10.5281/zenodo.25165325"
ZIP_EXCLUDE_DIRS = {"logs", "__pycache__", "_refs"}
ZIP_EXCLUDE_FILES = {ZIPNAME, META, "SHA256SUMS"}
INPUT_ORIGINS = {
    "inputs/gate/offshell_gate_numbers.json": "/workspace/tal_offshell_action_gate_2026-12-13/offshell_gate_numbers.json (off-shell action gate, " + DOI_GATE + ")",
    "inputs/gate/ns_charges.csv": "/workspace/tal_offshell_action_gate_2026-12-13/ns_charges.csv (off-shell action gate, " + DOI_GATE + ")",
    "inputs/nist_isotopes.json": "/workspace/tal_offshell_action_gate_2026-12-13/inputs/nist_isotopes.json (NIST isotopic compositions, copied by the gate)",
    "inputs/u_frame/u_frame_numbers.json": "/workspace/tal_u_frame_search_2026-12-13/u_frame_numbers.json (u-frame search package, 2026-12-13)",
}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def s(x, nd=2, hu=False):
    m, e = ("%.*e" % (nd, x)).split("e")
    t = "%se%d" % (m, int(e))
    return t.replace(".", ",") if hu else t


def f(x, nd=1, hu=False):
    t = "%.*f" % (nd, x)
    return t.replace(".", ",") if hu else t


def load():
    N = json.load(open(os.path.join(HERE, "micro_action_numbers.json"), encoding="utf-8"))
    X = json.load(open(os.path.join(HERE, "ext_numbers.json"), encoding="utf-8"))
    return N, X


def pdf_pages(fn):
    try:
        out = subprocess.run(["pdfinfo", os.path.join(HERE, fn)], capture_output=True, text=True).stdout
        return int([l for l in out.splitlines() if l.startswith("Pages:")][0].split()[1])
    except Exception:
        return 0


def numbers(N, X, hu):
    a = N["anchors"]; R = N["U2Y"]; E = N["em"]; sc = N["status_count"]
    RD = X["radiative"]; SF = X["strong_field"]; P = X["parameters"]; D = X["detectability"]; DR = {r["key"]: r for r in D["rows"]}
    return dict(
        ab=s(a["alphaY_bench"], 3, hu), x=s(a["x_bench"], 3, hu), omg=s(R["omg_bench"], 3, hu), a1w=s(R["alpha1_weak"], 2, hu),
        sep=s(R["sep_J0337_SLy"], 3, hu), dce=s(R["dc_eff_at_lvalid"], 2, hu), eta=s(R["eta_TiPt"], 2, hu),
        lmin=s(R["lambda_min"], 3, hu), lval=s(R["lambda_valid_max"], 3, hu), m0=s(R["mass_eV_range"][0], 2, hu), m1=s(R["mass_eV_range"][1], 2, hu),
        bmic=s(E["bounds"]["MICROSCOPE"]["beta_max"], 2, hu), bclk=s(E["bounds"]["CLOCK_alpha"]["beta_max"], 2, hu), thrg=s(E["theta1_max_rg"], 2, hu),
        nass=str(N["symbolic"]["n_assertions"]), nxass=str(X["symbolic"]["n_assertions"]),
        ntests=str(len(N["tests"])), npass=str(sc["pass"]), npred=str(sc["prediction"]), ncon=str(sc["constrained"]),
        npar=str(sc["parameter"]), nopen=str(sc["open"]), ncond=str(sc["conditional"]),
        bcsm=s(RD["beta_cut_SM"], 2, hu), bcf=s(RD["beta_cut_fermions"], 2, hu), cutr=f(RD["cut_over_microscope"], 0, hu),
        bg=s(RD["beta_graviton_MPl"], 2, hu), gmr=f(RD["graviton_MPl_over_microscope"], 0, hu), lmaxg=s(RD["Lambda_max_graviton_GeV"], 2, hu),
        lmaxgp=s(RD["Lambda_max_graviton_proj_GeV"], 2, hu), bdr=s(RD["beta_dimreg"], 1, hu), th1=s(RD["theta1_upper_CP"], 2, hu), tune=s(RD["tuning_needed_MPl"], 1, hu),
        sig=s(SF["J1738_SLy"]["sigma_ns"], 2, hu), siga=s(SF["J1738_SLy"]["sigma_ns_alt"], 2, hu), a1t=s(SF["J1738_SLy"]["alpha1hat_total"], 3, hu),
        a1lo=s(SF["total_range"]["J1738+0333"][0], 2, hu), a1hi=s(SF["total_range"]["J1738+0333"][1], 2, hu),
        a19=s(SF["J1909_SLy"]["alpha1hat_total"], 3, hu), a19lo=s(SF["total_range"]["J1909-3744"][0], 2, hu), a19hi=s(SF["total_range"]["J1909-3744"][1], 2, hu),
        nos19=s(SF["J1909_SLy"]["alpha1hat_TAL"] + SF["params"]["alpha1"], 2, hu), spt=s(SF["sigmaprime_tolerance_min"], 2, hu),
        a2e=s(SF["alpha2hat_E_part"], 2, hu), a2sp=s(SF["alpha2hat_sigmaprime_max"], 2, hu), cap=s(SF["alphaY_cap_J1909_with_aether"], 3, hu),
        capns=s(SF["alphaY_cap_J1909_nosens"], 2, hu), thr=s(P["alphaY_more_threshold"], 3, hu), lvac=s(P["lambda_vac_m"], 1, hu),
        sgm=f(DR["more_gamma"]["significance"], 1, hu), sgmlo=f(DR["more_gamma"]["significance_lo"], 1, hu), sgmhi=f(DR["more_gamma"]["significance_hi"], 1, hu),
        mnull=s(D["more_null_alphaY"], 2, hu), a1null=s(D["more_a1_null_alphaY"], 2, hu), sa1lo=f(DR["more_alpha1"]["significance_lo"], 0, hu), sa1hi=f(DR["more_alpha1"]["significance_hi"], 0, hu),
        kd=s(D["kD_TAL"], 2, hu), kds=f(D["kD_sig"], 3, hu), sj=f(D["j0337_sig"], 2, hu), bbns=s(D["B_bns"], 2, hu), bnsbh=s(D["B_nsbh"], 2, hu),
        bproj=s(RD["beta_proj_eta1e-17"], 2, hu), bth=s(D["beta_proj_th229"], 2, hu), sa1h=f(D["a1hat_sig"], 2, hu),
        pen=str(pdf_pages("tal_micro_action_EN.pdf")), phu=str(pdf_pages("tal_micro_action_HU.pdf")),
    )


def readme(N, X):
    e, h = numbers(N, X, False), numbers(N, X, True)
    return f"""TAL mikroszkopikus hatás / TAL microscopic action — 2026-12-14
==============================================================

{LIC_EN}
{LIC_HU}

Author / Szerző: David Szabolcsi (Szabolcsi Dávid), ORCID: 0009-0005-6300-074X

-------------------------------------------------------------------------------
ENGLISH
-------------------------------------------------------------------------------

Chronology (stated first). The priority pre-registration for classifying the real
BepiColombo/MORE result is Zenodo {DOI_PRIO} (2026-12-13 12:56:24 UTC = 13:56:24 CET);
the eight-band pre-registration {DOI_8B} is secondary. Neither is changed or
reinterpreted here. The action below is a candidate microscopic completion of the
U2-Y frame, written after both pre-registrations; it must not be used to re-sort
their bands. There is no positive TAL observation, and no prediction is drawn from a
failed fit.

The action (signature -+++, x0 = ct, x = alpha_Y/4pi = {e['x']} at alpha_Y = {e['ab']}):
  S = S_g + S_phi + S_ae + S_SM[g~, e~; psi, A] (+ S_EM')
  S_g   = c^3/(16 pi G) Int sqrt(-g) R
  S_phi = -c^3/(2 alpha_Y G) Int sqrt(-g) [ (d phi)^2 + phi^2/lambda^2 ]
  S_ae  = c^3/(16 pi G) Int sqrt(-g) [ -K^{{ab}}_{{mn}} D_a u^m D_b u^n + lambda_u (u.u + 1) ],
          K = c1 g g + c2 dd + c3 dd - c4 u u g
  g~    = g + (1 - exp(-2 phi)) u (x) u,  e~^0 = exp(-phi) (-u),  sqrt(-g~) = exp(-phi) sqrt(-g)
  S_SM  = all Standard-Model fields (Dirac fermions through the tetrad e~, gauge fields,
          Higgs, Yukawa terms) with every index contracted with g~
  S_EM' = optional: -(f(phi) - 1)/(4 mu0) F^2 - theta(phi)/(4 mu0) F F~,
          f = exp(beta phi), theta = theta_1 phi; Delta alpha/alpha = -beta Delta phi

Results.
  * Fluid limit: exactly the II-Fluid source exp(-phi) eps of the gate; s = s_BD/2
    ({e['nass']} sympy assertions in micro_action.py). All clocks tick in g~ proper time.
  * U2-Y numbers from the action: 1 - gamma = {e['omg']}, weak-field alpha_1 = {e['a1w']},
    J0337 Delta = {e['sep']}, c_GW - c_EM = {e['dce']}, eta(Ti,Pt) = {e['eta']}.
  * Extra EM coupling: MICROSCOPE |beta| <= {e['bmic']}, atomic clocks |beta| <= {e['bclk']};
    parity-odd |theta_1| <~ {e['thrg']} (effectively untested). Neither term is required.
  * Radiative beta (computed, {e['nxass']} sympy assertions in micro_action_ext.py):
    matter loops with a g~-covariant regulator give beta = 0 exactly (constant phi is a
    coordinate change of g~). A g-defined matter cutoff gives beta = {e['bcsm']}
    (fermions only {e['bcf']}), {e['cutr']} times the MICROSCOPE bound: excluded. Graviton
    loops with a hard cutoff give beta = {e['bg']} at the reduced Planck mass ({e['gmr']} times
    the bound); they stay below the bound for Lambda < {e['lmaxg']} GeV, and in dimensional
    regularisation beta ~ {e['bdr']}. Generated |theta_1| <~ {e['th1']}.
  * Strong field with aether neutron-star sensitivities (Gupta et al. 2021, Eq. 80, A.14):
    sigma_NS(J1738, SLy) = {e['sig']} (alternative reading {e['siga']}); alpha_1-hat
    J1738 = {e['a1t']} (range {e['a1lo']} to {e['a1hi']}), J1909 = {e['a19']} (range
    {e['a19lo']} to {e['a19hi']}; without sensitivities {e['nos19']} would fail): pass,
    robust for |sigma'| < {e['spt']}. alpha_2-hat stays open: it needs |sigma'| < {e['a2sp']},
    and sigma' has not been computed. alpha_Y <= {e['cap']} (J1909).
  * Free parameters: lambda (range {e['lmin']} m to at least {e['lval']} m; vacuum energy
    on g~ gives {e['lvac']} m, so nothing in the action fixes it) and alpha_Y in (0, {e['cap']}].
    {e['thr']} is the MORE 3-sigma threshold, not a data bound.
  * Detectability: MORE 1 - gamma at {e['sgm']} sigma (range {e['sgmlo']} to {e['sgmhi']}) with the
    projected formal sigma_gamma = 7.6e-7 (Schettino et al. 2018); a null result excludes
    alpha_Y > {e['mnull']}. MORE alpha_1: {e['sa1lo']} to {e['sa1hi']} sigma. Pulsar alpha_1-hat now
    {e['sa1h']} sigma. NS-WD dipole kappa_D = {e['kd']}: {e['kds']} sigma. GW dipole: BBH 0,
    BNS B = {e['bbns']}, NS-BH {e['bnsbh']}. J0337: {e['sj']} sigma from the current centre.
    beta: eta <= 1e-17 reaches |beta| = {e['bproj']}, a Th-229 clock {e['bth']}.
  * Test list: {e['ntests']} rows; {e['npass']} pass, {e['npred']} prediction, {e['ncon']} constrained,
    {e['npar']} parameter, {e['nopen']} open, {e['ncond']} conditional; none fails.

Files.
  tal_micro_action_EN.pdf / _HU.pdf  report ({e['pen']} / {e['phu']} pages) and LaTeX sources
  micro_action.py       action, U2-Y numbers, aether, EM terms, test list, figures 1-5;
                        calls micro_action_ext.py; --check, --check-tol, --unit-test
  micro_action_ext.py   radiative beta, NS sensitivities, parameters, detectability,
                        figures 6-8; --check, --check-tol, --unit-test
  tolcompare.py         comparison policy: observables relative 1e-9; residual fields
                        absolute 1e-9; PNG pixels and metadata
  build_docs.py, docs_ext.py   rebuild the PDFs (--check); build_texts.py rebuilds texts
  micro_action_numbers.json, ext_numbers.json, test_table.csv, beta_bounds.csv,
  em_charges.csv, theta_scan.csv, clock_modulation.csv, radiative_beta.csv,
  alpha1hat_strong.csv, detectability.csv, fig1..fig8 (EN and HU PNG)
  detectability.csv columns: for dipole_nswd, pred_lo/pred_hi are Pdot_dip of J1738/J0348
  and significance_lo/hi their significances; for beta_clocks, alt_projected_lo is the
  Th-229 projection.
  inputs/               read-only copies of the gate and u-frame inputs (inputs/INPUT_SOURCES.txt)
  SHA256SUMS            checksums of every file in the ZIP

How to run (Python 3 with numpy, scipy, sympy, matplotlib; pdflatex for the PDFs):
  1. Open a terminal in this folder.
  2. python3 micro_action.py --check          (expected: 26/26 files byte-identical)
  3. python3 micro_action.py --check-tol      (expected: 26/26 files agree)
  4. python3 micro_action.py --unit-test      (expected: 23 passed)
  5. python3 micro_action_ext.py --check      (expected: 10/10 files byte-identical)
  6. python3 micro_action_ext.py --check-tol  (expected: 10/10 files agree)
  7. python3 micro_action_ext.py --unit-test  (expected: 10 passed)
  8. python3 build_docs.py --check            (expected: 4/4 files byte-identical)
  9. sha256sum -c SHA256SUMS                  (expected: every line OK)
Byte identity depends on library versions; --check-tol is the portable check.

Related records: {DOI_PRIO} (priority pre-registration), {DOI_8B} (secondary eight-band
pre-registration), {DOI_R2} (separation package r2), {DOI_GATE} (off-shell action gate).

-------------------------------------------------------------------------------
MAGYAR
-------------------------------------------------------------------------------

Időrend (elsőként). A valódi BepiColombo/MORE-eredmény besorolásának elsőbbségi
előregisztrációja a Zenodo {DOI_PRIO} (2026-12-13 12:56:24 UTC = 13:56:24 CET); a
nyolcsávos előregisztráció ({DOI_8B}) másodlagos. Egyiket sem módosítjuk és nem
értelmezzük át. Az alábbi hatás az U2-Y keret jelölt mikroszkopikus kiegészítése, mindkét
előregisztráció után írva; a sávok utólagos átrendezésére nem használható. Pozitív
TAL-megfigyelés nincs, és bukott illesztésből nem vezetünk le jóslatot.

A hatás: lásd az angol részt (a képletek azonosak). Röviden: Einstein–Hilbert gravitáció,
Yukawa-tömegű phi skalár, c1–c4 csatolású éter lambda_u multiplikátorral, és minden
Standard Modell-mező a g~ = g + (1 - exp(-2 phi)) u (x) u metrikán; opcionálisan
f(phi) F^2 (f = exp(beta phi)) és theta_1 phi F F~.

Eredmények.
  * Folyadékhatár: pontosan a kapu II-Fluid forrása, exp(-phi) eps; s = s_BD/2
    ({h['nass']} sympy-állítás). Minden óra g~ sajátidejében jár.
  * U2-Y számok: 1 - gamma = {h['omg']}, gyenge téri alpha_1 = {h['a1w']}, J0337 Delta = {h['sep']},
    c_GW - c_EM = {h['dce']}, eta(Ti,Pt) = {h['eta']}.
  * Extra EM-csatolás: MICROSCOPE |beta| <= {h['bmic']}, atomórák |beta| <= {h['bclk']};
    paritássértő |theta_1| <~ {h['thrg']} (gyakorlatilag teszteletlen). Egyik sem szükséges.
  * Sugárzási beta (kiszámolva, {h['nxass']} sympy-állítás): g~-kovariáns regularizálású
    anyaghurkok egzaktul beta = 0-t adnak. g-ben definiált anyagi levágás beta = {h['bcsm']}
    (csak fermionok {h['bcf']}), a MICROSCOPE-korlát {h['cutr']}-szorosa: kizárt. Éles levágású
    gravitonhurkok a redukált Planck-tömegnél beta = {h['bg']} ({h['gmr']}-szoros); a korlát alatt
    maradnak, ha Lambda < {h['lmaxg']} GeV; dimenziós regularizálásban beta ~ {h['bdr']}.
    Keltett |theta_1| <~ {h['th1']}.
  * Erős tér éter-érzékenységekkel (Gupta és mtsai 2021): sigma_NS(J1738, SLy) = {h['sig']}
    (másik olvasat {h['siga']}); alpha_1-kalap J1738 = {h['a1t']} ({h['a1lo']} és {h['a1hi']} között),
    J1909 = {h['a19']} ({h['a19lo']} és {h['a19hi']} között; érzékenységek nélkül {h['nos19']},
    ami megbukna): megfelel, |sigma'| < {h['spt']} mellett. Az alpha_2-kalap nyitott:
    |sigma'| < {h['a2sp']} kellene, sigma'-t még nem számolták ki. alpha_Y <= {h['cap']} (J1909).
  * Szabad paraméterek: lambda ({h['lmin']} m-től legalább {h['lval']} m-ig; a hatás nem rögzíti)
    és alpha_Y a (0; {h['cap']}] tartományban. {h['thr']} a MORE 3 szigmás küszöbe, nem adatkorlát.
  * Kimutathatóság: MORE 1 - gamma {h['sgm']} szigma ({h['sgmlo']}–{h['sgmhi']}) a tervezett formális
    sigma_gamma = 7,6e-7 mellett (Schettino és mtsai 2018); nulleredmény kizárja az
    alpha_Y > {h['mnull']} értékeket. MORE alpha_1: {h['sa1lo']}–{h['sa1hi']} szigma. Pulzár
    alpha_1-kalap most {h['sa1h']} szigma. NS–FT dipól kappa_D = {h['kd']}: {h['kds']} szigma.
    GW dipól: BBH 0, BNS B = {h['bbns']}, NS–FL {h['bnsbh']}. J0337: {h['sj']} szigma a mai
    középértéktől. beta: eta <= 1e-17 esetén |beta| = {h['bproj']}, Th-229 órával {h['bth']}.
  * Tesztlista: {h['ntests']} sor; {h['npass']} megfelel, {h['npred']} jóslat, {h['ncon']} korlátozott,
    {h['npar']} paraméter, {h['nopen']} nyitott, {h['ncond']} feltételes; egyik sem bukik.

Fájlok: lásd az angol listát fent; a PDF-ek: tal_micro_action_EN.pdf ({h['pen']} oldal) és
tal_micro_action_HU.pdf ({h['phu']} oldal).

Futtatás (Python 3 numpy, scipy, sympy, matplotlib csomagokkal; a PDF-ekhez pdflatex):
  1. Nyiss terminált ebben a mappában.
  2. python3 micro_action.py --check          (várt: 26/26 fájl bájtazonos)
  3. python3 micro_action.py --check-tol      (várt: 26/26 fájl egyezik)
  4. python3 micro_action.py --unit-test      (várt: 23 teszt sikeres)
  5. python3 micro_action_ext.py --check      (várt: 10/10 fájl bájtazonos)
  6. python3 micro_action_ext.py --check-tol  (várt: 10/10 fájl egyezik)
  7. python3 micro_action_ext.py --unit-test  (várt: 10 teszt sikeres)
  8. python3 build_docs.py --check            (várt: 4/4 fájl bájtazonos)
  9. sha256sum -c SHA256SUMS                  (várt: minden sor OK)
A bájtazonosság a könyvtárverzióktól függ; a hordozható ellenőrzés a --check-tol.

Kapcsolódó rekordok: {DOI_PRIO} (elsőbbségi előregisztráció), {DOI_8B} (másodlagos
nyolcsávos előregisztráció), {DOI_R2} (szétválasztási csomag r2), {DOI_GATE} (off-shell
hatáskapu).
"""


def licence():
    return f"""{LIC_EN}
{LIC_HU}

This package (text, figures, code, data) is licensed under Creative Commons
Attribution-NonCommercial 4.0 International (https://creativecommons.org/licenses/by-nc/4.0/).
Commercial use only with the author's permission.

A csomag (szöveg, ábrák, kód, adatok) a Creative Commons Nevezd meg! – Ne add el! 4.0
Nemzetközi licenc alatt áll (https://creativecommons.org/licenses/by-nc/4.0/).
Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

Author / Szerző: David Szabolcsi (Szabolcsi Dávid), ORCID: 0009-0005-6300-074X
"""


def input_sources():
    lines = ["Input sources / Bemeneti források (SHA-256 of the read-only copies)", ""]
    for rel in sorted(INPUT_ORIGINS):
        lines.append(sha(os.path.join(HERE, rel)) + "  " + rel)
        lines.append("    from / forrás: " + INPUT_ORIGINS[rel])
    lines += ["", "No third-party PDF is bundled. / Harmadik féltől származó PDF nincs a csomagban.", ""]
    return "\n".join(lines)


def metadata(N, X):
    e, h = numbers(N, X, False), numbers(N, X, True)
    return f"""ZENODO / ACADEMIA METADATA — copy-paste (EN + HU)
This file is kept beside the ZIP; it is not part of the ZIP and not listed in SHA256SUMS.

=== ENGLISH ===

Upload type: Publication / Report
Title: A microscopic action for the TAL candidate U2-Y: field equations, radiative stability, strong-field tests and detectability (EN/HU)
Creator: Szabolcsi, David (ORCID: 0009-0005-6300-074X), independent researcher
Publication date: 2026-12-14
Version: 1
Language: English, Hungarian
License: Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)
{LIC_EN}

Description:
Chronology: the priority pre-registration for classifying the real BepiColombo/MORE result
is {DOI_PRIO} (2026-12-13 12:56:24 UTC); the eight-band pre-registration {DOI_8B} is
secondary. Neither is changed or reinterpreted here. The action is a candidate microscopic
completion of the Time Attraction Law (TAL) frame U2-Y, written after both pre-registrations.
There is no positive TAL observation, and no prediction is drawn from a failed fit.

The package writes U2-Y as one explicit action: Einstein-Hilbert gravity, a Yukawa time
scalar phi, an Einstein-aether vector u with couplings c1-c4, and every Standard-Model field
on the matter metric g~ = g + (1 - exp(-2 phi)) u (x) u, with optional f(phi) F^2 and
theta(phi) F F~ terms. sympy assertions show that the fluid limit is the II-Fluid source
exp(-phi) eps of the off-shell gate and that s = s_BD/2; all clocks tick in g~ proper time.
Predictions at alpha_Y = {e['ab']}: 1 - gamma = {e['omg']}, J0337 Delta = {e['sep']},
alpha_1-hat(J1738) = {e['a1t']} with aether neutron-star sensitivities (Gupta et al. 2021),
J1909 {e['a19']}. Radiative stability is computed: matter loops with a g~-covariant regulator
give beta = 0 exactly; a g-defined matter cutoff (beta = {e['bcsm']}) is excluded by
MICROSCOPE (|beta| <= {e['bmic']}); graviton loops stay below the bound for a cutoff below
{e['lmaxg']} GeV and exceed it by {e['gmr']} for a hard Planck cutoff (open). The strong-field
alpha_2-hat is open (the sensitivity derivative sigma' is not computed). lambda and alpha_Y
are free parameters (alpha_Y <= {e['cap']} from J1909). Detectability: MORE would see
1 - gamma at {e['sgm']} sigma with the projected formal sensitivity; a null result excludes
alpha_Y > {e['mnull']}. Dipole radiation, J0337 and clock channels are evaluated with sourced
sensitivities. Test list: {e['ntests']} rows, {e['npass']} pass, {e['npred']} prediction,
{e['ncon']} constrained, {e['npar']} parameter, {e['nopen']} open, none fails. Bilingual PDFs
(EN, HU), Python code with --check, --check-tol and unit tests, data tables and figures.

Keywords: Time Attraction Law; scalar-tensor gravity; Yukawa; Einstein-aether; disformal
coupling; radiative stability; fine-structure constant; neutron-star sensitivities;
preferred-frame PPN; BepiColombo MORE; detectability

Related identifiers:
  {DOI_PRIO}  is supplemented by this upload (priority pre-registration)
  {DOI_8B}  is supplemented by this upload (secondary eight-band pre-registration)
  {DOI_R2}  continues (separation package r2)
  {DOI_GATE}  continues (off-shell action gate)

References (main): Gupta et al. 2021, CQG 38, 195003, arXiv:2104.04596; Yagi, Blas,
Barausse & Yunes 2014, PRD 89, 084067, arXiv:1311.7144; Foster & Jacobson 2006, PRD 73,
064015; Touboul et al. 2022, PRL 129, 121102 (MICROSCOPE); Lange et al. 2021, PRL 126,
011102; Damour & Donoghue 2010, arXiv:1007.2790; Liu et al. 2020, MNRAS 499, 2276,
arXiv:2009.12544; Shao & Wex 2012, arXiv:1209.4503; Schettino et al. 2018, CMDA 130, 72,
arXiv:1804.02996; Iess et al. 2021, SSR 217, 21; Freire et al. 2012, MNRAS 423, 3328;
Antoniadis et al. 2013, Science 340, 1233232; Ding et al. 2020, ApJ 896, 85; Barausse,
Yunes & Chamberlain 2016, PRL 116, 241104; Voisin et al. 2020, A&A 638, A24; Wolf et al.
2019, arXiv:1908.11785; Campbell et al. 2012, PRL 108, 120802; Robinson & Wilczek 2006,
PRL 96, 231601; Pietrykowski 2007, PRL 98, 061801; Drummond & Hathrell 1980, PRD 22, 343.

Notes: Signed David Szabolcsi (ORCID: 0009-0005-6300-074X).

=== MAGYAR ===

Feltöltés típusa: Publikáció / Jelentés
Cím: Mikroszkopikus hatás a TAL U2-Y jelöltjéhez: téregyenletek, sugárzási stabilitás, erős téri tesztek és kimutathatóság (EN/HU)
Szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X), magánkutató
Megjelenés dátuma: 2026-12-14
Verzió: 1
Nyelv: angol, magyar
Licenc: Creative Commons Nevezd meg! – Ne add el! 4.0 Nemzetközi (CC BY-NC 4.0)
{LIC_HU}

Leírás:
Időrend: a valódi BepiColombo/MORE-eredmény besorolásának elsőbbségi előregisztrációja a
{DOI_PRIO} (2026-12-13 12:56:24 UTC); a nyolcsávos előregisztráció ({DOI_8B}) másodlagos.
Egyiket sem módosítjuk és nem értelmezzük át. A hatás az Idővonzás-törvény (TAL) U2-Y
keretének jelölt mikroszkopikus kiegészítése, mindkét előregisztráció után írva. Pozitív
TAL-megfigyelés nincs, és bukott illesztésből nem vezetünk le jóslatot.

A csomag az U2-Y-t egyetlen explicit hatásként írja fel: Einstein–Hilbert gravitáció,
Yukawa-idő skalár phi, c1–c4 csatolású Einstein-éter vektor u, és minden Standard
Modell-mező a g~ = g + (1 - exp(-2 phi)) u (x) u anyagmetrikán, opcionális f(phi) F^2 és
theta(phi) F F~ tagokkal. sympy-állítások mutatják, hogy a folyadékhatár az off-shell kapu
II-Fluid forrása (exp(-phi) eps), és hogy s = s_BD/2; minden óra g~ sajátidejében jár.
Jóslatok alpha_Y = {h['ab']} mellett: 1 - gamma = {h['omg']}, J0337 Delta = {h['sep']},
alpha_1-kalap(J1738) = {h['a1t']} éter neutroncsillag-érzékenységekkel (Gupta és mtsai 2021),
J1909: {h['a19']}. A sugárzási stabilitás kiszámolva: g~-kovariáns regularizálású anyaghurkok
egzaktul beta = 0-t adnak; g-ben definiált anyagi levágást (beta = {h['bcsm']}) a MICROSCOPE
kizár (|beta| <= {h['bmic']}); a gravitonhurkok {h['lmaxg']} GeV alatti levágásnál a korlát alatt
maradnak, éles Planck-levágásnál {h['gmr']}-szorosan meghaladják (nyitott). Az erős téri
alpha_2-kalap nyitott (a sigma' érzékenység-derivált nincs kiszámolva). lambda és alpha_Y
szabad paraméterek (J1909-ből alpha_Y <= {h['cap']}). Kimutathatóság: a MORE a tervezett formális
érzékenységen {h['sgm']} szigmával látná 1 - gamma-t; nulleredmény kizárja az
alpha_Y > {h['mnull']} értékeket. A dipólsugárzást, a J0337-et és az órákat forrással igazolt
érzékenységekkel értékeljük. Tesztlista: {h['ntests']} sor, {h['npass']} megfelel, {h['npred']} jóslat,
{h['ncon']} korlátozott, {h['npar']} paraméter, {h['nopen']} nyitott, egyik sem bukik. Kétnyelvű PDF-ek
(EN, HU), Python-kód --check, --check-tol módokkal és egységtesztekkel, adattáblák és ábrák.

Kulcsszavak: Idővonzás-törvény; skalár-tenzor gravitáció; Yukawa; Einstein-éter;
diszformális csatolás; sugárzási stabilitás; finomszerkezeti állandó;
neutroncsillag-érzékenységek; kitüntetett keretes PPN; BepiColombo MORE; kimutathatóság

Kapcsolódó azonosítók:
  {DOI_PRIO}  kiegészíti ez a feltöltés (elsőbbségi előregisztráció)
  {DOI_8B}  kiegészíti ez a feltöltés (másodlagos nyolcsávos előregisztráció)
  {DOI_R2}  folytatása (szétválasztási csomag r2)
  {DOI_GATE}  folytatása (off-shell hatáskapu)

Hivatkozások (fő): lásd az angol listát fent.

Megjegyzés: Aláírás: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X).
"""


def write_texts(outdir):
    N, X = load()
    out = {
        "README_EN_HU.txt": readme(N, X),
        "LICENSE_NOTICE.txt": licence(),
        os.path.join("inputs", "INPUT_SOURCES.txt"): input_sources(),
        META: metadata(N, X),
    }
    for rel, txt in out.items():
        p = os.path.join(outdir, rel)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(txt)
    return sorted(out)


def zip_members():
    names = []
    for root, dirs, files in os.walk(HERE):
        dirs[:] = sorted(d for d in dirs if d not in ZIP_EXCLUDE_DIRS)
        for fn in sorted(files):
            rel = os.path.relpath(os.path.join(root, fn), HERE)
            if rel in ZIP_EXCLUDE_FILES or fn.endswith((".aux", ".log", ".out", ".pyc")):
                continue
            names.append(rel.replace(os.sep, "/"))
    return sorted(names)


def package():
    write_texts(HERE)
    names = zip_members()
    with open(os.path.join(HERE, "SHA256SUMS"), "w", newline="\n") as fh:
        for n in names:
            fh.write(sha(os.path.join(HERE, n)) + "  " + n + "\n")
    names = sorted(names + ["SHA256SUMS"])
    zp = os.path.join(HERE, ZIPNAME)
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for n in names:
            zi = zipfile.ZipInfo(PKG + "/" + n, date_time=(2026, 12, 14, 12, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = (0o644 << 16)
            with open(os.path.join(HERE, n), "rb") as fh:
                z.writestr(zi, fh.read())
    print("zip:", ZIPNAME, os.path.getsize(zp), "bytes,", len(names), "members, sha256", sha(zp))
    mp = os.path.join(HERE, META)
    print("metadata:", META, os.path.getsize(mp), "bytes, sha256", sha(mp))


def check():
    with tempfile.TemporaryDirectory() as td:
        rels = write_texts(td)
        if not os.path.exists(os.path.join(HERE, META)):
            rels = [r for r in rels if r != META]
            print("note: %s is kept beside the ZIP, not inside it; skipped in an unpacked copy" % META)
        bad = [r for r in rels if not os.path.exists(os.path.join(HERE, r)) or sha(os.path.join(td, r)) != sha(os.path.join(HERE, r))]
    print("texts check: %d/%d files byte-identical" % (len(rels) - len(bad), len(rels)) + ("" if not bad else " differing: " + ", ".join(bad)))
    return 0 if not bad else 1


if __name__ == "__main__":
    if "--check" in sys.argv:
        sys.exit(check())
    elif "--package" in sys.argv:
        package()
    else:
        for r in write_texts(HERE):
            print("written", r)
