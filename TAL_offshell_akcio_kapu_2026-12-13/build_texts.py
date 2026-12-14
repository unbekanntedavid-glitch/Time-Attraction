#!/usr/bin/env python3
# Writes README.md, LICENSE_NOTICE.txt, inputs/INPUT_SOURCES.txt and ZENODO_ACADEMIA_METADATA_EN_HU.txt from offshell_gate_numbers.json,
# and (with --package) the ZIP with SHA256SUMS. The metadata file is written beside the ZIP and is never packed into it.
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
# Usage: python3 build_texts.py [--check | --package]
import hashlib, json, math, os, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__))
ZIPNAME = "TAL_offshell_akcio_kapu_2026-12-13_EN_HU.zip"
TOP = "TAL_offshell_akcio_kapu_2026-12-13_EN_HU"
META = "ZENODO_ACADEMIA_METADATA_EN_HU.txt"
LIC_EN = "© 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission."
LIC_HU = "© 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) · Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével."
OUT_NUM = ["offshell_gate_numbers.json", "consistency_matrix.csv", "body_charges.csv", "ns_charges.csv", "pulsar_caps.csv", "formfactor_scan.csv", "lab_charges.csv"]
FIGS = ["fig%d_%s_%s.png" % (i, n, l) for i, n in ((1, "consistency_matrix"), (2, "alphaY_caps"), (3, "pulsar_sep"), (4, "body_charges"), (5, "formfactor")) for l in ("EN", "HU")]
INPUTS = [("inputs/r2/tal_vs_bd_numbers.json", "tal_vs_bd_separation_2026-12-13_r2/tal_vs_bd_numbers.json", "r2 numbers: alpha_Y benchmark, 6-pulsar caps, MORE sigma_gamma"),
          ("inputs/r2/part1_action_audit.json", "tal_vs_bd_separation_2026-12-13_r2/part1_action_audit.json", "r2 action audit (alpha0(alpha_Y), 1-gamma)"),
          ("inputs/code/eosfam.py", "tal_vs_bd_separation_2026-12-13_r2/inputs/code/eosfam.py", "named piecewise-polytrope EOS family used by r2"),
          ("inputs/code/tvb_core.py", "tal_vs_bd_separation_2026-12-13_r2/tvb_core.py", "r2 neutron-star integrator and sensitivities"),
          ("inputs/results/truth_eos.json", "tal_vs_bd_separation_2026-12-13_r2/inputs/results/truth_eos.json", "r2 EOS parameters"),
          ("inputs/data/raw/eft_band_hebeler2013_from_prior_package.json", "tal_vs_bd_separation_2026-12-13_r2/inputs/data/raw/eft_band_hebeler2013_from_prior_package.json", "Hebeler et al. 2013 EFT band, needed by eosfam.py"),
          ("inputs/matter_audit_r2/matter_audit_numbers.json", "tal_matter_sector_audit_2026-12-13_r2/matter_audit_numbers.json", "matter-sector audit r2: routes A, B, B' (bulk and local-density), nuclear constants, experimental limits"),
          ("inputs/nist_isotopes.json", "NIST Atomic Weights and Isotopic Compositions, retrieved 2026-12-13 (parsed)", "isotope masses and abundances for the rest-mass charges")]
PACKAGE = ["README.md", "LICENSE_NOTICE.txt", "tal_offshell_action_gate.py", "gate_figures.py", "build_docs.py", "build_texts.py"] + OUT_NUM + FIGS + \
          ["tal_offshell_action_gate_EN.tex", "tal_offshell_action_gate_HU.tex", "tal_offshell_action_gate_EN.pdf", "tal_offshell_action_gate_HU.pdf",
           "inputs/INPUT_SOURCES.txt"] + [i[0] for i in INPUTS]

def sha(p):
    with open(p, "rb") as f: return hashlib.sha256(f.read()).hexdigest()
def sci(x, d=2):
    if x is None: return "none"
    x = float(x)
    if x == 0: return "0"
    m, e = ("%.*e" % (d - 1, x)).split("e"); return "%se%d" % (m, int(e))
def hun(s): return s.replace(".", ",")
def load(): return json.load(open(os.path.join(HERE, "offshell_gate_numbers.json"), encoding="utf-8"))

NAME = {"GR": "GR", "C": "C", "F1a": "F1-a", "F1b": "F1-b", "F2s": "F2-s", "F2n": "F2-n", "F2u": "F2-u", "F2p": "F2-p", "F3g": "F3-g",
        "F6a": "F6-a", "F6b": "F6-b", "F6c": "F6-c", "F6d": "F6-d", "A": "A", "B": "B", "Bp": "B'"}

def numbers(J):
    A = J["anchors"]; M = {r["action"]: r for r in J["matrix"]}
    n = dict(AYB=sci(A["alphaY_bench"], 4), WLO=sci(A["window"][0], 4), WHI=sci(A["window"][1], 4), CAP6C=sci(A["cap6_BD"], 4), CAP6F=sci(A["cap6_TAL"], 4),
             RSLY="%.8f" % J["coupled_check"]["SLy"]["ratio_coupled"], F1CAP=sci(M["F1a"]["cap_all"], 4), F1WF="%.3f" % M["F1a"]["window_fraction_lin"],
             CWF="%.3f" % M["C"]["window_fraction_lin"], F6CWF="%.3f" % M["F6c"]["window_fraction_lin"], F6CSR="%.3f" % M["F6c"]["s_ratio"],
             F1OMG=sci(M["F1a"]["omg_bench"], 3), F1SEP=sci(M["F1a"]["sep_bench"], 3), CSEP=sci(M["C"]["sep_bench"], 3), F1ETA=sci(M["F1a"]["eta_bench"], 2),
             F1BARS=sci(M["F1b"]["ars_bench"], 3), F6AGW=sci(M["F6a"]["cap_gw"], 3), F2NLAB=sci(M["F2n"]["cap_lab"], 3), F2ULAB=sci(M["F2u"]["cap_lab"], 3),
             F3GLAB=sci(M["F3g"]["cap_lab"], 3), F2PMORE=sci(M["F2p"]["more_lo"], 3),
             PASS=", ".join(NAME[k] for k in J["verdict"]["pass_all_keep_difference"]),
             MICRO=", ".join(NAME[k] for k in J["verdict"]["pass_all_keep_difference_with_microscopic_origin"]))
    return n

def matrix_md(J, hu):
    h = ("| hatás | együttes α_Y-korlát | ablak (lin) | s/s_BD | J0337 Δ (SLy) | lokális mikroszkopikus eredet |" if hu else
         "| action | combined α_Y cap | window (lin) | s/s_BD | J0337 Δ (SLy) | local microscopic origin |")
    rows = [h, "|---|---|---|---|---|---|"]
    for r in J["matrix"]:
        if r["action"] == "GR": continue
        cap = sci(r.get("cap_all"), 3); wf = "%.3f" % r["window_fraction_lin"]
        sr = "--" if r.get("s_ratio") is None else "%.3f" % r["s_ratio"]; sp = "--" if r.get("sep_bench") is None else sci(r["sep_bench"], 3)
        mic = str(r.get("micro", "")); yes = mic.startswith("yes")
        mc = ("igen" if yes else "nem") if hu else ("yes" if yes else "no")
        cells = [NAME[r["action"]], cap, wf, sr, sp, mc]
        if hu: cells = [hun(c) if i in (1, 2, 3, 4) else c for i, c in enumerate(cells)]
        rows.append("| " + " | ".join(cells) + " |")
    return "\n".join(rows)

def texts(J):
    n = numbers(J); T = {}
    files_list = "\n".join("- " + f for f in PACKAGE)
    T["README.md"] = """# Unified off-shell action gate for the TAL II-Fluid branch (2026-12-13)

**EN** — Research computation, not peer reviewed. Nothing from this package has been uploaded or published.

## Question
The r2 separation package (Zenodo 10.5281/zenodo.25159054) found s_TAL = s_BD/2 for the II-Fluid branch, using the on-shell rule "the scalar couples to ε". This package asks whether one off-shell action produces that source, fixes photons and clocks, and passes every present test with one α_Y that also lies in the r2 BepiColombo (MORE) window [{WLO}, {WHI}].

## Result
- F1, the Brown off-shell fluid −√−g e^(−φ) ε(n) + J^μ V_μ, has on-shell Lagrangian +e^(−φ) p but scalar source e^(−φ) ε. The Tolman identity gives s_fluid = s_BD/2 for every equation of state (coupled field equations, SLy: {RSLY}).
- With minimal Maxwell and either clock model, F1 passes laboratory WEP (η(Ti,Pt) = {F1ETA} at the benchmark α_Y = {AYB}), lunar laser ranging, Cassini, the six-pulsar set including J0337+1715, and the clock tests; combined cap α_Y ≤ {F1CAP}; surviving fraction of the MORE window {F1WF}. Benchmark predictions: 1 − γ = {F1OMG}, J0337 Δ = {F1SEP} (conformal model: {CSEP}); clock model C-b adds α_rs = {F1BARS}.
- Variants with a local microscopic origin fail or become Brans–Dicke: rest-mass coupling (lab cap {F2NLAB}), internal-energy coupling ({F2ULAB}), photon coupling e^(−φ)F² ({F3GLAB}), vector-disformal metric F6-a (exact II-Fluid matter coupling, but GW170817 cap {F6AGW}), two conformal scalars (Brans–Dicke). F6-c (pressure form factor) passes with window fraction {F6CWF} but is a free fluid-level function (s/s_BD = {F6CSR} at threshold 2 ρ_sat). F2-p carries no MORE signal (needs α_Y ≥ {F2PMORE}).
- Verdict: actions that pass every test class and keep the TAL–BD difference: {PASS}. With a local microscopic origin: none. The II-Fluid separation is an effective, fluid-level prediction conditional on the declared action. This is a conditional result for the listed actions, not a general no-go. The BepiColombo r2 decision rule (Zenodo 10.5281/zenodo.25157418) is unchanged.

## Consistency matrix (one α_Y for all tests; details in the PDF, Tables 1–2)
{MAT_EN}

## Reproduce
    python3 tal_offshell_action_gate.py              # writes the JSON, CSV and PNG outputs (about 65 s)
    python3 tal_offshell_action_gate.py --check      # recompute in a temporary folder, byte comparison
    python3 tal_offshell_action_gate.py --check-tol  # unit tests + relative tolerance 1e-9, NaN-safe
    python3 build_docs.py [--check]                  # LaTeX -> PDF (EN, HU), fixed timestamps
    python3 build_texts.py [--check | --package]     # texts; --package writes SHA256SUMS and the ZIP
Requirements: Python 3 with numpy, scipy, sympy, matplotlib; pdflatex (TeX Live) with babel-magyar and lmodern.
On the machine that wrote them the checks printed: "check: 17/17 files byte-identical", "unit tests: 22 passed", "check-tol: 17/17 files agree", "docs check: 4/4 files byte-identical". On another CPU or library build use --check-tol.

## Limitations
Illustrative laboratory densities; uniform-sphere Earth and Moon self-energies (LLR uses the published difference); n = 3 polytrope Sun; cold Newtonian white dwarfs; F2-n uses m = m_u; the F6-a light-speed bound depends on the cosmological history of φ; preferred-frame effects of vector variants not quantified; charges linear in α0.

## Files
{FILES}

The Zenodo/Academia metadata file {META} is kept beside the ZIP and is not part of it.

{LIC_EN}

---

# Egységes off-shell hatáskapu a TAL II-Fluid ágához (2026-12-13)

**HU** — Kutatási számítás, nem lektorált. A csomagból semmi nincs feltöltve vagy közzétéve.

## Kérdés
Az r2 szétválasztási csomag (Zenodo 10.5281/zenodo.25159054) a II-Fluid ágra s_TAL = s_BD/2-t talált, azzal az on-shell szabállyal, hogy „a skalár ε-hoz csatol”. Ez a csomag azt vizsgálja, hogy létezik-e egyetlen off-shell hatás, amely ezt a forrást adja, rögzíti a fotonokat és az órákat, és minden mai teszten átmegy egyetlen α_Y-nal, amely az r2 BepiColombo (MORE) ablakba is esik: [{WLO_HU}; {WHI_HU}].

## Eredmény
- F1, a Brown-féle off-shell folyadék, −√−g e^(−φ) ε(n) + J^μ V_μ, on-shell Lagrange-sűrűsége +e^(−φ) p, skalárforrása viszont e^(−φ) ε. A Tolman-azonosság minden állapotegyenletre s_fluid = s_BD/2-t ad (csatolt téregyenletek, SLy: {RSLY_HU}).
- Minimális Maxwell-taggal és bármelyik óramodellel F1 átmegy a laboratóriumi WEP-en (η(Ti,Pt) = {F1ETA_HU} az α_Y = {AYB_HU} referenciapontban), a holdlézeres távmérésen, a Cassini-teszten, a hatpulzáros készleten (J0337+1715-tel) és az óratesztekeN; együttes korlát α_Y ≤ {F1CAP_HU}; a MORE-ablak megmaradó hányada {F1WF_HU}. Jóslatok a referenciapontban: 1 − γ = {F1OMG_HU}, J0337 Δ = {F1SEP_HU} (konform modell: {CSEP_HU}); a C-b óramodell ehhez α_rs = {F1BARS_HU}-t ad.
- A lokális mikroszkopikus eredetű változatok elbuknak vagy Brans–Dicke-re esnek vissza: nyugalmitömeg-csatolás (laborkorlát {F2NLAB_HU}), belsőenergia-csatolás ({F2ULAB_HU}), e^(−φ)F² fotoncsatolás ({F3GLAB_HU}), F6-a vektor-diszform metrika (pontos II-Fluid anyagcsatolás, de GW170817-korlát {F6AGW_HU}), két konform skalár (Brans–Dicke). F6-c (nyomásfüggő formafaktor) {F6CWF_HU} ablakhányaddal átmegy, de szabad, folyadékszintű függvény (s/s_BD = {F6CSR_HU} a 2 ρ_sat küszöbnél). F2-p nem ad MORE-jelet (ehhez α_Y ≥ {F2PMORE_HU} kellene).
- Ítélet: minden tesztosztályon átmenő és a TAL–BD különbséget megtartó hatások: {PASS}. Lokális mikroszkopikus eredetű ezek közül: egy sem. A II-Fluid szétválasztás a deklarált hatástól feltételesen függő, effektív, folyadékszintű jóslat. Ez a felsorolt hatásokra vonatkozó feltételes eredmény, nem általános tiltó tétel. A BepiColombo r2 döntési szabály (Zenodo 10.5281/zenodo.25157418) változatlan.

## Konzisztenciamátrix (minden teszthez egyetlen α_Y; részletek a PDF 1–2. táblázatában)
{MAT_HU}

## Reprodukálás
    python3 tal_offshell_action_gate.py              # JSON-, CSV- és PNG-kimenetek (kb. 65 s)
    python3 tal_offshell_action_gate.py --check      # újraszámolás ideiglenes mappában, bájtos összevetés
    python3 tal_offshell_action_gate.py --check-tol  # egységtesztek + 1e-9 relatív tolerancia, NaN-biztos
    python3 build_docs.py [--check]                  # LaTeX -> PDF (EN, HU), rögzített időbélyegek
    python3 build_texts.py [--check | --package]     # szövegek; a --package írja a SHA256SUMS-t és a ZIP-et
Követelmények: Python 3 (numpy, scipy, sympy, matplotlib); pdflatex (TeX Live) babel-magyar és lmodern csomaggal.
Az író gépen az ellenőrzések kimenete: „check: 17/17 files byte-identical”, „unit tests: 22 passed”, „check-tol: 17/17 files agree”, „docs check: 4/4 files byte-identical”. Más CPU-n vagy könyvtárverzióval a --check-tol használandó.

## Korlátok
Szemléltető laboratóriumi sűrűségek; a Föld és a Hold sajátenergiája homogén gömbként (az LLR a publikált különbséget használja); a Nap n = 3 politróp; hideg newtoni fehér törpék; F2-n m = m_u-val; az F6-a fénysebesség-korlátja φ kozmológiai történetétől függ; a vektorváltozatok preferáltrendszer-hatásai nincsenek számszerűsítve; a töltések α0-ban lineárisak.

## Fájlok
A fájllista az angol részben található; a(z) {META} Zenodo/Academia-metaadatfájl a ZIP mellett van, nem része annak.

{LIC_HU}
"""
    T["README.md"] = T["README.md"].replace("óratesztekeN", "óratesztek" + "en")
    rep = dict(n); rep.update({k + "_HU": hun(v) for k, v in n.items()})
    rep.update(MAT_EN=matrix_md(J, False), MAT_HU=matrix_md(J, True), FILES=files_list, META=META, LIC_EN=LIC_EN, LIC_HU=LIC_HU)
    for k in sorted(rep, key=len, reverse=True): T["README.md"] = T["README.md"].replace("{" + k + "}", rep[k])
    T["LICENSE_NOTICE.txt"] = LIC_EN + "\n" + LIC_HU + "\nhttps://creativecommons.org/licenses/by-nc/4.0/\n"
    src = ["Input files (byte-identical copies, read-only sources; SHA-256 below):", ""]
    for p, origin, what in INPUTS:
        src.append("%s\n  sha256 %s\n  from: %s\n  used for: %s" % (p, sha(os.path.join(HERE, p)), origin, what))
    src += ["", "Bemeneti fájlok: bájtra azonos másolatok a fenti forrásokból; a forrásmappákat ez a csomag nem módosította.", ""]
    T["inputs/INPUT_SOURCES.txt"] = "\n".join(src)
    T[META] = """=== ENGLISH ===
Title: Unified off-shell action gate for the TAL II-Fluid branch: one alpha_Y against laboratory, Solar-System, pulsar and clock tests

Description:
Research computation (not peer reviewed). The r2 separation result s_TAL = s_BD/2 of the TAL II-Fluid branch rests on a scalar source equal to the energy density. This package tests whether one off-shell action produces that source and passes laboratory WEP (MICROSCOPE, Eot-Wash), lunar laser ranging, Cassini, the six-pulsar set including the J0337+1715 strong-equivalence-principle test, clock tests and GW170817 with a single alpha_Y inside the r2 BepiColombo window [{WLO}, {WHI}]. The Brown off-shell perfect-fluid action with e^(-phi) eps(n) (on-shell Lagrangian +e^(-phi) p, source e^(-phi) eps) passes all of them over the whole window (combined cap alpha_Y <= {F1CAP}) and keeps s_TAL = s_BD/2 for every equation of state. No tested action with a local microscopic origin does the same: rest-mass, internal-energy and photon couplings fail laboratory WEP, two conformal scalars are Brans-Dicke, and the vector-disformal metric that realises the fluid coupling exactly fails GW170817 (cap {F6AGW}). The separation is therefore an effective, fluid-level prediction conditional on the declared action; this is not a general no-go. Includes Python code with byte-level and tolerance checks, CSV/JSON outputs, figures, and bilingual (EN/HU) PDFs.

Keywords: scalar-tensor gravity; Yukawa gravity; Time Attraction Law; Brans-Dicke; perfect-fluid action; Brown action; weak equivalence principle; MICROSCOPE; lunar laser ranging; Cassini; BepiColombo; pulsar timing; PSR J0337+1715; strong equivalence principle; atomic clocks; GW170817; disformal coupling

Related identifiers:
- IsSupplementTo: 10.5281/zenodo.25159054 (TAL vs Brans-Dicke separation package r2)
- References: 10.5281/zenodo.25157418 (BepiColombo r2 preregistration and decision rule)

Creator: Szabolcsi, David (ORCID: 0009-0005-6300-074X)
Publication date: 2026-12-13
Resource type: Dataset / Software
Language: English, Hungarian
License: CC BY-NC 4.0 International — Commercial use only with the author's permission.

=== MAGYAR ===
Cím: Egységes off-shell hatáskapu a TAL II-Fluid ágához: egyetlen alpha_Y a laboratóriumi, Naprendszer-, pulzár- és óratesztekkel szemben

Leírás:
Kutatási számítás (nem lektorált). A TAL II-Fluid ág r2 szétválasztási eredménye, s_TAL = s_BD/2, az energiasűrűséggel egyenlő skalárforráson alapul. A csomag azt vizsgálja, hogy egyetlen off-shell hatás adhatja-e ezt a forrást úgy, hogy egyetlen, az r2 BepiColombo-ablakba eső alpha_Y-nal ([{WLO_HU}; {WHI_HU}]) átmegy a laboratóriumi WEP-teszteken (MICROSCOPE, Eöt-Wash), a holdlézeres távmérésen, a Cassini-teszten, a hatpulzáros készleten (a J0337+1715 erős ekvivalenciaelv-tesztjével), az óratesztekeN és a GW170817-en. A Brown-féle off-shell tökéletesfolyadék-hatás e^(-phi) eps(n)-nel (on-shell Lagrange-sűrűség +e^(-phi) p, forrás e^(-phi) eps) az ablak egészén mindegyiken átmegy (együttes korlát alpha_Y <= {F1CAP_HU}), és minden állapotegyenletre megtartja az s_TAL = s_BD/2-t. Egyetlen vizsgált, lokális mikroszkopikus eredetű hatás sem teszi ugyanezt: a nyugalmitömeg-, belsőenergia- és fotoncsatolás elbukik a laboratóriumi WEP-en, két konform skalár Brans-Dicke, a folyadékcsatolást pontosan megvalósító vektor-diszform metrika pedig elbukik a GW170817-en (korlát {F6AGW_HU}). A szétválasztás tehát a deklarált hatástól feltételesen függő, effektív, folyadékszintű jóslat; ez nem általános tiltó tétel. Tartalmaz Python-kódot bájtos és toleranciás ellenőrzéssel, CSV/JSON-kimeneteket, ábrákat és kétnyelvű (EN/HU) PDF-eket.

Kulcsszavak: skalár-tenzor gravitáció; Yukawa-gravitáció; idővonzás törvénye (TAL); Brans-Dicke; tökéletesfolyadék-hatás; Brown-hatás; gyenge ekvivalenciaelv; MICROSCOPE; holdlézeres távmérés; Cassini; BepiColombo; pulzáridőzítés; PSR J0337+1715; erős ekvivalenciaelv; atomórák; GW170817; diszform csatolás

Kapcsolódó azonosítók:
- IsSupplementTo: 10.5281/zenodo.25159054 (TAL kontra Brans-Dicke szétválasztási csomag r2)
- References: 10.5281/zenodo.25157418 (BepiColombo r2 előregisztráció és döntési szabály)

Szerző: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)
Megjelenés dátuma: 2026-12-13
Típus: Adatkészlet / Szoftver
Nyelv: angol, magyar
Licenc: CC BY-NC 4.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével.

{LIC_EN}
{LIC_HU}
"""
    T[META] = T[META].replace("óratesztekeN", "óratesztek" + "en")
    for k in sorted(rep, key=len, reverse=True): T[META] = T[META].replace("{" + k + "}", rep[k])
    for k, v in T.items():
        if "{" in v and any(("{" + x + "}") in v for x in list(rep) + ["MAT_EN"]): raise SystemExit("unfilled key in " + k)
    return T

def package():
    sums = []
    for f in PACKAGE:
        if f == META: raise SystemExit("metadata must stay outside the ZIP")
        sums.append("%s  %s" % (sha(os.path.join(HERE, f)), f))
    with open(os.path.join(HERE, "SHA256SUMS"), "w", encoding="utf-8") as fh: fh.write("\n".join(sums) + "\n")
    zp = os.path.join(HERE, ZIPNAME)
    with zipfile.ZipFile(zp, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for f in PACKAGE + ["SHA256SUMS"]:
            if f == META: raise SystemExit("metadata must stay outside the ZIP")
            zi = zipfile.ZipInfo(TOP + "/" + f, date_time=(2026, 12, 13, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
            zi.external_attr = (0o644 << 16)
            with open(os.path.join(HERE, f), "rb") as fh: z.writestr(zi, fh.read())
    print("package: %d files + SHA256SUMS in %s (%d bytes); %s kept outside" % (len(PACKAGE), ZIPNAME, os.path.getsize(zp), META))

def main():
    J = load(); T = texts(J)
    if "--check" in sys.argv:
        bad = []
        for k, v in T.items():
            p = os.path.join(HERE, k)
            if k == META and not os.path.exists(p): print("note: %s is not present here (it is kept beside the ZIP, never inside it); skipped" % META); continue
            if not os.path.exists(p) or open(p, "rb").read() != v.encode("utf-8"): bad.append(k)
        print("build_texts --check:", "OK (%d files identical)" % len(T) if not bad else "MISMATCH " + ", ".join(bad))
        if bad: sys.exit(1)
        return
    for k, v in T.items():
        with open(os.path.join(HERE, k), "w", encoding="utf-8") as fh: fh.write(v)
    print("wrote", ", ".join(sorted(T)))
    if "--package" in sys.argv: package()

if __name__ == "__main__":
    main()
