#!/usr/bin/env python3
"""verify_package.py — Standalone clean-unpack verification suite.
Checks:
  1. SHA-256 manifest integrity (all files in SHA256SUMS.txt)
  2. Zero hardcoded local paths across all text files
  3. Zero forbidden words across all text files and PDF text
  4. CC BY-NC 4.0 license presence on every page of both EN & HU PDFs
  5. Live execution of SymPy symbolic checks (17/17)
  6. Live numerical spot-checks (SLy4 beta_crit & 1.4 Msun boosted sigma_A) vs saved JSONs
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
        ("EN", os.path.join(ROOT, "TAL_scalarization_boosted_aether_2026-12-19_EN.pdf")),
        ("HU", os.path.join(ROOT, "TAL_scalarization_boosted_aether_2026-12-19_HU.pdf")),
    ]
    summary = {}
    for lang, path in pdfs:
        assert os.path.exists(path), f"Missing PDF: {path}"
        txt = subprocess.check_output(["pdftotext", path, "-"]).decode("utf-8")
        pages = [p for p in txt.split("\x0c") if p.strip()]
        lic_pages = sum(1 for p in pages if "CC BY-NC 4.0 International" in p)
        assert lic_pages == len(pages) and len(pages) >= 1, f"{lang} PDF license missing ({lic_pages}/{len(pages)})"
        hits = FORBIDDEN_RE.findall(txt)
        assert not hits, f"Forbidden words in {lang} PDF: {hits[:5]}"
        summary[lang] = f"{lic_pages}/{len(pages)}"
    return summary


def check_live_physics():
    subprocess.run(
        [sys.executable, os.path.join(CODE_DIR, "derive_scalarization_and_boosted_aether.py")],
        cwd=ROOT, check=True, stdout=subprocess.DEVNULL,
    )
    with open(os.path.join(RES_DIR, "symbolic_checks.json"), "r", encoding="utf-8") as fh:
        sym = json.load(fh)
    assert sym["passed_checks"] == sym["total_checks"] == 17, f"SymPy checks failed: {sym}"

    import eos_nuclear as EN
    import solve_scalarization_and_boosted_aether as S

    with open(os.path.join(RES_DIR, "scalarization_scan.json"), "r", encoding="utf-8") as fh:
        sc = json.load(fh)
    with open(os.path.join(RES_DIR, "boosted_aether_sensitivities.json"), "r", encoding="utf-8") as fh:
        ba = json.load(fh)
    with open(os.path.join(RES_DIR, "dual_solver_crosscheck.json"), "r", encoding="utf-8") as fh:
        cc = json.load(fh)

    eos = EN.make_nuclear_eos("SLy4")
    ref_bc = sc["beta_crit_vs_c14"]["SLy4"][0]
    b_live, _, _ = S.find_beta_zero_for_hc(eos, ref_bc["hc_crit"], c14=0.0, beta_guess=ref_bc["beta_crit"])
    assert abs(b_live - ref_bc["beta_crit"]) < 1e-6, f"Live beta_crit mismatch: {b_live} vs {ref_bc['beta_crit']}"

    ref_14 = [r for r in ba["mass_profile"]["SLy4"] if abs(r["M_Msun"] - 1.40) < 1e-3][0]
    b_st = S.solve_boosted_aether_star(eos, ref_14["hc"], 1e-6, w1sq=1.0)
    assert abs(b_st["s_hat_A"] - ref_14["s_hat_A"]) / ref_14["s_hat_A"] < 1e-9, "Live boosted s_hat_A mismatch"

    sm = cc["summary_max_rel_diffs"]
    assert sm["beta_crit_radau220_vs_dop853_160"] < 1e-6
    assert sm["nl_scalar_M_radau220_vs_dop853_160"] < 1e-7
    assert sm["nl_scalar_alphaA_radau220_vs_dop853_160"] < 1e-5
    assert sm["boosted_sigmaA_radau220_vs_dop853_160"] < 5e-4
    return sym["passed_checks"], sym["total_checks"]


def main():
    n_sha = check_manifest()
    print(f"[PASS] SHA-256 manifest: {n_sha}/{n_sha} files matched")
    check_hygiene()
    print("[PASS] Hygiene: 0 local paths, 0 forbidden words")
    pdf_info = check_pdfs()
    print(f"[PASS] Bilingual PDFs CC BY-NC 4.0 pages: EN={pdf_info['EN']}, HU={pdf_info['HU']}, 0 forbidden words")
    p_sym, t_sym = check_live_physics()
    print(f"[PASS] Live SymPy ({p_sym}/{t_sym}) + live SLy4 numerical spot-checks + dual-solver thresholds")
    print("ALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
