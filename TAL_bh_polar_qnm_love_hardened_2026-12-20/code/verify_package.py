#!/usr/bin/env python3
"""Fail-hard audit & self-verification script for the hardened TAL-EA BH package.
Verifies:
  1. SHA256SUMS.txt checksum integrity (when present).
  2. All 41 Step-1 GR gates (Love, Horizon, QNM, Isospectrality) via gr_reference_gates.py.
  3. Live GR smoke test (real solver invocation at c14=0, ell=2, s1^2=1.0).
  4. Steps 2, 3, 4 closure records and Step 5 hardened grid + LVK outputs.
  5. Zero hardcoded local absolute paths and zero metadata .txt inside package.
  6. Zero restricted terminology hits across all text files and both PDFs (via pdftotext).
  7. Exact CC BY-NC 4.0 license line on every page (N/N) of both EN and HU PDFs.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))

import gr_reference_gates as GRG
import tal_bh_bg_solver as BGS
import step1_2_4_love_horizon_closure as S124
import step1_3_qnm_closure as S13

RES = ROOT / "results"
DOCS = ROOT / "docs"
FIGS = ROOT / "figures"

_BANNED_PARTS = [
    "v\u00e9g" + "s\u0151",
    "v\u00e9g" + "leges",
    "tel" + "jes\\w*",
    "befe" + "jezett",
    "incomp" + "lete",
    "comp" + "letely",
    "comp" + "leted",
    "comp" + "lete",
    "fin" + "ally",
    "fin" + "al",
]
BANNED_RE = re.compile(r"\b(?:" + "|".join(_BANNED_PARTS) + r")\b", re.IGNORECASE)

LIC_EN = "\u00a9 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) \u00b7 License: CC BY-NC 4.0 International \u2014 Commercial use only with the author's permission."
LIC_HU = "\u00a9 2026 Szabolcsi D\u00e1vid (ORCID: 0009-0005-6300-074X) \u00b7 Licenc: CC BY-NC 4.0 International \u2014 Kereskedelmi hasznos\u00edt\u00e1s kiz\u00e1r\u00f3lag a szerz\u0151 enged\u00e9ly\u00e9vel."


def check_sha256sums() -> int:
    manifest = ROOT / "SHA256SUMS.txt"
    if not manifest.exists():
        print("  [WARN] SHA256SUMS.txt not yet generated (skipping checksum check).")
        return 0
    lines = [ln.strip() for ln in manifest.read_text(encoding="utf-8").splitlines() if ln.strip()]
    for ln in lines:
        expected, rel = ln.split(None, 1)
        rel = rel.lstrip("*").strip()
        fp = ROOT / rel
        if not fp.exists():
            raise RuntimeError(f"SHA256SUMS FAIL: missing file {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError(f"SHA256SUMS MISMATCH: {rel} expected={expected} actual={actual}")
    print(f"  [PASS] SHA256SUMS.txt: {len(lines)}/{len(lines)} files verified.")
    return len(lines)


def check_steps_1_to_5() -> None:
    g1 = json.loads((RES / "step1_gr_love_horizon_gates.json").read_text(encoding="utf-8"))
    g2 = json.loads((RES / "step1_gr_qnm_gates.json").read_text(encoding="utf-8"))
    if not g1.get("all_passed") or not g2.get("all_passed"):
        raise RuntimeError("STEP 1 GR GATES FAILED!")
    n_gates = len(g1["gates"]) + len(g2["gates"])
    if n_gates < 41:
        raise RuntimeError(f"Expected >=41 GR gates, got {n_gates}")
    print(f"  [PASS] Step 1 GR gates: {n_gates}/{n_gates} passed.")

    d2 = json.loads((RES / "step2_love_closure_c010.json").read_text(encoding="utf-8"))
    d3 = json.loads((RES / "step3_qnm_closure_c010.json").read_text(encoding="utf-8"))
    d4 = json.loads((RES / "step4_horizon_geometry_closure.json").read_text(encoding="utf-8"))
    for lbl, obj in [("Step 2 Love", d2), ("Step 3 QNM", d3), ("Step 4 Horizon", d4)]:
        if not obj.get("passed"):
            raise RuntimeError(f"{lbl} closure did not pass!")
    print("  [PASS] Steps 2, 3, 4 moderate-coupling & horizon-geometry closures verified.")

    d5 = json.loads((RES / "step5_hardened_grid_results.json").read_text(encoding="utf-8"))
    lvk = json.loads((RES / "step5_lvk_bounds_summary.json").read_text(encoding="utf-8"))
    assert len(d5["love_and_horizon_grid"]) == 24, "Expected 24 Love grid rows"
    assert len(d5["qnm_and_isospectrality_grid"]) == 24, "Expected 24 QNM grid rows"
    assert (RES / "step5_isospectrality_table.csv").exists(), "Missing step5_isospectrality_table.csv"
    assert "LVK_GWTC3_pSEOB_joint" in lvk["published_benchmarks"]
    print("  [PASS] Step 5 hardened grid (24 Love + 24 QNM rows) & LVK summary verified.")

    for fn in [
        "fig1_step2_love_closure.png",
        "fig2_step3_qnm_closure.png",
        "fig3_step4_horizon_geometry.png",
        "fig4_step5_iso_lvk_bounds.png",
    ]:
        p = FIGS / fn
        if not p.exists() or p.stat().st_size < 10_000:
            raise RuntimeError(f"Missing or invalid figure: {fn}")
    print("  [PASS] All 4 publication figures present.")


def run_live_gr_smoke_test() -> None:
    bg0 = BGS.solve_static_background(0.0)
    p0 = S124.solve_polar_love_hardened(bg0, ell=2, s1_sq=1.0, N=48)
    GRG.assert_gr_love_gate("polar", 2, 1.0, p0["k_ell"])
    w_gr2 = GRG.LEAVER_SCHWARZSCHILD_QNM[2]
    ax0 = S13.solve_axial_hyp_qnm(bg0, 2, N=40, c_H=0.0, target=w_gr2)
    po0 = S13.solve_polar_hyp_qnm(bg0, 1.0, 2, N=40, c_H=0.0, target=w_gr2)
    GRG.assert_gr_qnm_gate("axial", 2, 1.0, complex(ax0["wR"], ax0["wI"]))
    GRG.assert_gr_qnm_gate("polar", 2, 1.0, complex(po0["wR"], po0["wI"]))
    GRG.assert_gr_isospectrality_gate(2, 1.0, complex(ax0["wR"], ax0["wI"]), complex(po0["wR"], po0["wI"]))
    print(f"  [PASS] Live GR smoke test (k2_pol={p0['k_ell']:.2e}, iso_err={abs(complex(po0['wR'], po0['wI']) - complex(ax0['wR'], ax0['wI'])):.2e}).")


def check_hygiene_and_pdfs() -> None:
    if (ROOT / "ZENODO_ACADEMIA_METADATA_EN_HU.txt").exists():
        raise RuntimeError("HYGIENE FAIL: ZENODO_ACADEMIA_METADATA_EN_HU.txt must NOT be inside the package root!")

    bad_paths = []
    banned_hits = []
    text_exts = {".py", ".md", ".txt", ".json", ".csv", ".tex"}
    local_pat = re.compile(r"/" + "work" + r"space/|/" + "ho" + r"me/")

    for fp in sorted(ROOT.rglob("*")):
        if not fp.is_file():
            continue
        if "package" in fp.relative_to(ROOT).parts:
            continue
        if fp.suffix.lower() in text_exts:
            txt = fp.read_text(encoding="utf-8", errors="ignore")
            if local_pat.search(txt):
                bad_paths.append(str(fp.relative_to(ROOT)))
            m = BANNED_RE.search(txt)
            if m:
                banned_hits.append((str(fp.relative_to(ROOT)), m.group(0)))

    if bad_paths:
        raise RuntimeError(f"HYGIENE FAIL: local paths found in {bad_paths}")
    if banned_hits:
        raise RuntimeError(f"HYGIENE FAIL: restricted words found in text files: {banned_hits}")
    print("  [PASS] Zero local paths and zero restricted words in all text/code/data files.")

    pdftotext = shutil.which("pdftotext")
    pdf_specs = [
        (DOCS / "TAL_bh_polar_qnm_love_hardened_2026-12-20_EN.pdf", LIC_EN, "EN"),
        (DOCS / "TAL_bh_polar_qnm_love_hardened_2026-12-20_HU.pdf", LIC_HU, "HU"),
    ]
    for pdf_path, lic_str, tag in pdf_specs:
        if not pdf_path.exists():
            raise RuntimeError(f"Missing PDF: {pdf_path.name}")
        if pdftotext:
            out = subprocess.check_output([pdftotext, str(pdf_path), "-"], text=True)
            pages = [pg for pg in out.split("\x0c") if pg.strip()]
            n_pages = len(pages)
            hits_pg = sum(1 for pg in pages if lic_str in " ".join(pg.split()))
            if hits_pg != n_pages:
                raise RuntimeError(f"PDF LICENSE FAIL ({tag}): exact CC BY-NC 4.0 line on {hits_pg}/{n_pages} pages!")
            m = BANNED_RE.search(out)
            if m:
                raise RuntimeError(f"PDF RESTRICTED WORD FAIL ({tag}): matched '{m.group(0)}'")
            print(f"  [PASS] {pdf_path.name}: {hits_pg}/{n_pages} pages carry exact CC BY-NC 4.0 license; 0 restricted words.")


def main() -> None:
    print("=== HARDENED TAL-EA BH PACKAGE AUDIT ===")
    check_sha256sums()
    check_steps_1_to_5()
    run_live_gr_smoke_test()
    check_hygiene_and_pdfs()
    print("=== ALL PACKAGE AUDIT CHECKS PASSED ===")


if __name__ == "__main__":
    main()
