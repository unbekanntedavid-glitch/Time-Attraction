#!/usr/bin/env python3
"""verify_package.py — Standalone clean-unpack verification suite.
Checks:
  1. SHA-256 manifest integrity (all files in SHA256SUMS.txt)
  2. Zero hardcoded local paths across all text files
  3. Zero forbidden words across all text files and PDF text
  4. CC BY-NC 4.0 license presence on every page (and Page 1 + last page) of EN & HU PDFs
  5. Live execution of SymPy symbolic checks (18/18)
  6. Live numerical spot-checks (SLy4 GR 1.4 Msun I-Love-Q, EA c14=0.05, scalarized beta0=-5.0,
     boosted s_hat_A, and ET-D Fisher bound) vs saved JSONs
  7. Dual-solver cross-check residual thresholds

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import hashlib
import json
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
CODE_DIR = os.path.join(ROOT, "code")
RES_DIR = os.path.join(ROOT, "results")
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

LOCAL_PREFIX = "/" + "workspace/"
FORBIDDEN_RE = re.compile(
    r"(végső|végleges|teljes(?:en|ítmény)?|befejezett|comp" + r"lete(?:d|ly)?|incomp" + r"lete|fin" + r"al(?:ly)?)",
    re.IGNORECASE,
)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_manifest():
    manifest = os.path.join(ROOT, "SHA256SUMS.txt")
    assert os.path.exists(manifest), "Missing SHA256SUMS.txt"
    checked = 0
    with open(manifest, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            expected, relpath = line.split("  ", 1)
            full = os.path.join(ROOT, relpath)
            assert os.path.exists(full), f"Missing file in manifest: {relpath}"
            actual = sha256_file(full)
            assert actual == expected, f"SHA-256 mismatch for {relpath}"
            checked += 1
    return checked


def check_hygiene():
    text_exts = {".py", ".json", ".md", ".tex", ".txt"}
    ws_hits = []
    forb_hits = []
    for dirpath, _, filenames in os.walk(ROOT):
        if "__pycache__" in dirpath:
            continue
        for fn in filenames:
            ext = os.path.splitext(fn)[1].lower()
            if ext not in text_exts:
                continue
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, ROOT)
            with open(full, "r", encoding="utf-8", errors="ignore") as fh:
                txt = fh.read()
            if LOCAL_PREFIX in txt:
                ws_hits.append(rel)
            if fn != "verify_package.py":
                m = FORBIDDEN_RE.findall(txt)
                if m:
                    forb_hits.append((rel, m[:3]))
    assert not ws_hits, f"Local paths found in: {ws_hits}"
    assert not forb_hits, f"Forbidden words found in: {forb_hits}"
    return True


def check_pdfs():
    pdfs = [
        ("EN", os.path.join(ROOT, "TAL_iloveq_gw_inspiral_2026-12-19_EN.pdf")),
        ("HU", os.path.join(ROOT, "TAL_iloveq_gw_inspiral_2026-12-19_HU.pdf")),
    ]
    summary = {}
    for lang, path in pdfs:
        assert os.path.exists(path), f"Missing PDF: {path}"
        txt = subprocess.check_output(["pdftotext", path, "-"]).decode("utf-8")
        pages = [p for p in txt.split("\x0c") if p.strip()]
        lic_pages = sum(1 for p in pages if "CC BY-NC 4.0 International" in p)
        assert lic_pages == len(pages) and len(pages) >= 1, f"{lang} PDF license missing ({lic_pages}/{len(pages)})"
        assert pages[0].count("CC BY-NC 4.0 International") >= 2, f"{lang} Page 1 missing top license box"
        assert pages[-1].count("CC BY-NC 4.0 International") >= 2, f"{lang} last page missing closing license box"
        hits = FORBIDDEN_RE.findall(txt)
        assert not hits, f"Forbidden words in {lang} PDF: {hits[:5]}"
        summary[lang] = f"{lic_pages}/{len(pages)}"
    return summary


def check_live_physics():
    subprocess.run(
        [sys.executable, os.path.join(CODE_DIR, "derive_iloveq_and_gw.py")],
        cwd=ROOT, check=True, stdout=subprocess.DEVNULL,
    )
    with open(os.path.join(RES_DIR, "symbolic_checks.json"), "r", encoding="utf-8") as fh:
        sym = json.load(fh)
    assert sym["passed_checks"] == sym["total_checks"] == 18, f"SymPy checks failed: {sym}"

    import eos_nuclear as EN
    import solve_iloveq_tal as ILQ
    import solve_gw_inspiral_fisher as GW

    with open(os.path.join(RES_DIR, "iloveq_tal_sequences.json"), "r", encoding="utf-8") as fh:
        ilq = json.load(fh)
    with open(os.path.join(RES_DIR, "gw_inspiral_fisher.json"), "r", encoding="utf-8") as fh:
        gw = json.load(fh)
    with open(os.path.join(RES_DIR, "dual_solver_crosscheck.json"), "r", encoding="utf-8") as fh:
        cc = json.load(fh)

    yy13 = ilq["gr_yagi_yunes_benchmark"]["overall_max_YY13_pct"]
    assert yy13["I_of_Lam"] < 1.0 and yy13["Q_of_Lam"] < 1.0 and yy13["I_of_Q"] < 1.0

    eos = EN.make_nuclear_eos("SLy4")
    for br, b0, c14 in [("GR", 0.0, 0.0), ("EA_c14_0.05", 0.0, 0.05), ("SC_b-5.0_c0", -5.0, 0.0)]:
        ref = ilq["stars_14"][br]["SLy4"]
        st = ILQ.solve_star_iloveq(eos, ref["hc"], alpha0=0.0, beta0=b0, c14=c14, phi_c=ref["phi_c"])
        assert abs(st["I_bar"] - ref["I_bar"]) / ref["I_bar"] < 1e-9
        assert abs(st["Lambda"] - ref["Lambda"]) / ref["Lambda"] < 1e-9
        assert abs(st["Q_bar"] - ref["Q_bar"]) / ref["Q_bar"] < 1e-9

    s146 = gw["eos_star_data"]["SLy4"]["stars"]["1.460000"]
    _, sh_live, _ = GW.solve_boosted_s_hat(eos, s146["hc_GR"], c14_val=1e-6, w1sq=1.0)
    assert abs(sh_live - s146["s_hat_A"]) / s146["s_hat_A"] < 1e-9

    et_det = [d for d in GW.DETECTORS if d["id"] == "ET_D"][0]
    et_ref = [d for d in gw["forecasts"]["GW170817_like"]["detectors"] if d["detector"] == "ET_D"][0]
    et_live = GW.run_fisher(1.46, 1.27, 40.0, gw["forecasts"]["GW170817_like"]["Lambda_tilde_SLy4_GR"], et_det)
    assert abs(et_live["B_dip_90CL"] - et_ref["B_dip_90CL"]) / et_ref["B_dip_90CL"] < 1e-9

    sm = cc["summary_max_rel_diffs"]
    assert sm["I_bar_radau260_vs_dop853_220"] < 1e-6
    assert sm["Q_bar_radau260_vs_dop853_220"] < 5e-4
    assert sm["Lambda_radau260_vs_dop853_220"] < 5e-4
    assert sm["alpha_A_radau260_vs_dop853_220"] < 1e-5
    assert sm["boosted_s_hat_radau220_vs_dop853_160"] < 5e-4
    assert sm["fisher_B90_N16k_vs_N4k"] < 1e-5
    assert sm["fisher_sigLam_N16k_vs_N4k"] < 1e-5
    return sym["passed_checks"], sym["total_checks"]


def main():
    n_sha = check_manifest()
    print(f"[PASS] SHA-256 manifest: {n_sha}/{n_sha} files matched")
    check_hygiene()
    print("[PASS] Hygiene: 0 local paths, 0 forbidden words")
    pdf_info = check_pdfs()
    print(f"[PASS] Bilingual PDFs CC BY-NC 4.0 pages: EN={pdf_info['EN']}, HU={pdf_info['HU']}, 0 forbidden words")
    p_sym, t_sym = check_live_physics()
    print(f"[PASS] Live SymPy ({p_sym}/{t_sym}) + live SLy4 I-Love-Q/s_hat/Fisher spot-checks + dual-solver gates")
    print("ALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
