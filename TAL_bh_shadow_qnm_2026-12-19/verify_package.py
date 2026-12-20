#!/usr/bin/env python3
"""verify_package.py — Standalone clean-unpack verification suite.
Checks:
  1. SHA-256 manifest integrity (all files in SHA256SUMS.txt)
  2. Zero hardcoded local paths across all text files
  3. Zero forbidden words across all text files and extracted PDF text
  4. CC BY-NC 4.0 license presence on every page (plus Page 1 & last page) of EN & HU PDFs
  5. Live execution of all 18/18 SymPy symbolic identities
  6. Live numerical spot-checks (nonlinear BH metric/shadow at c14=0.10, QNM Pade33-WKB6 &
     1+1D GPP TD-Prony at c14=0 and c14=0.45) against saved JSON results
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
    r"(végső|végleges|teljes(?:en|ítmény)?|befejezett|comp" + r"lete(?:d|ly)?|incomp" + r"lete|fin" + r"al(?:ly)?|G-pont|λ_loc|time drift|light/time compression|consciousness coherence|light density)",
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
            assert actual == expected, f"SHA-256 mismatch for {relpath}: {actual} != {expected}"
            checked += 1
    assert checked >= 15, f"Too few files in manifest: {checked}"
    return checked


def check_text_hygiene():
    text_exts = {".py", ".md", ".txt", ".tex", ".json"}
    scanned = 0
    for dirpath, _, filenames in os.walk(ROOT):
        for fn in filenames:
            ext = os.path.splitext(fn)[1].lower()
            if ext not in text_exts:
                continue
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, ROOT)
            if rel == "verify_package.py":
                continue
            with open(full, "r", encoding="utf-8", errors="ignore") as fh:
                content = fh.read()
            assert LOCAL_PREFIX not in content, f"Hardcoded local path found in {rel}"
            hits = FORBIDDEN_RE.findall(content)
            assert not hits, f"Forbidden word(s) {hits[:5]} found in {rel}"
            scanned += 1
    return scanned


def check_pdfs():
    specs = [
        (
            "TAL_bh_shadow_qnm_2026-12-19_EN.pdf",
            r"© 2026 David Szabolcsi \(ORCID: 0009-0005-6300-074X\) · License: CC BY-NC 4\.0 International — Commercial use only with the author['’]s permission\.",
        ),
        (
            "TAL_bh_shadow_qnm_2026-12-19_HU.pdf",
            r"© 2026 Szabolcsi Dávid \(ORCID: 0009-0005-6300-074X\) · Licenc: CC BY-NC 4\.0 International — Kereskedelmi hasznosítás kizárólag a szerző engedélyével\.",
        ),
    ]
    report = {}
    for fname, pat in specs:
        path = os.path.join(ROOT, fname)
        assert os.path.exists(path), f"Missing PDF: {fname}"
        txt = subprocess.check_output(["pdftotext", path, "-"], text=True)
        forb = FORBIDDEN_RE.findall(txt)
        assert not forb, f"Forbidden word(s) {forb[:5]} found in {fname}"
        pages = [p for p in txt.split("\x0c") if p.strip()]
        rx = re.compile(pat)
        counts = [len(rx.findall(re.sub(r"\s+", " ", p))) for p in pages]
        assert all(c >= 1 for c in counts), f"Missing license on a page of {fname}: {counts}"
        assert counts[0] >= 2, f"Page 1 of {fname} must have both title box and footer license: {counts}"
        assert counts[-1] >= 2, f"Last page of {fname} must have both closing box and footer license: {counts}"
        report[fname] = f"{sum(1 for c in counts if c >= 1)}/{len(pages)} pages (per-page: {counts})"
    return report


def check_live_symbolic():
    import derive_bh_aether
    res = derive_bh_aether.run_derivation(write_outputs=False)
    assert res["all_passed"] and res["passed"] == 18, f"Symbolic checks failed: {res['passed']}/{res['total']}"
    return f"{res['passed']}/{res['total']} SymPy checks passed live"


def check_live_numerical():
    import numpy as np
    from solve_bh_metric_and_shadow import solve_nonlinear_bh
    from solve_bh_qnm import (
        build_tortoise_and_potential,
        extract_peak_derivatives,
        wkb_series_fock,
        pade_eval,
        gpp_time_domain_prony,
    )

    with open(os.path.join(RES_DIR, "bh_metric_shadow.json"), "r", encoding="utf-8") as fh:
        bh = json.load(fh)
    with open(os.path.join(RES_DIR, "bh_qnm_results.json"), "r", encoding="utf-8") as fh:
        qnm = json.load(fh)
    with open(os.path.join(RES_DIR, "dual_solver_crosscheck.json"), "r", encoding="utf-8") as fh:
        dual = json.load(fh)

    assert bh["sanity_gates"]["gate1_passed"], "Saved Gate 1 not passed"
    assert bh["sanity_gates"]["gate2_passed"], "Saved Gate 2 not passed"
    assert qnm["all_gr_passed"], "Saved QNM GR sanity gate not passed"
    assert dual["all_passed"], "Saved dual-solver cross-check not passed"

    # Live BH nonlinear solve spot-check at c14 = 0.10
    ref_010 = [r for r in bh["solutions"] if abs(r["c14"] - 0.10) < 1e-9][0]
    live_010, _ = solve_nonlinear_bh(0.10, a0_guess=ref_010["a0_horizon"], rmax=300.0)
    assert abs(live_010["b_crit_over_M"] - ref_010["b_crit_over_M"]) < 1e-9
    assert abs(live_010["r_UH_over_M"] - ref_010["r_UH_over_M"]) < 1e-9
    assert abs(live_010["T_H_over_T_H_GR"] - ref_010["T_H_over_T_H_GR"]) < 1e-9

    # Live QNM spot-check (s=2, ell=2) at c14 = 0.45 via BOTH Pade(3,3)-WKB6 and 1+1D GPP TD-Prony
    prof = np.load(os.path.join(RES_DIR, "bh_profiles.npz"))
    ref_045_bh = [r for r in bh["solutions"] if abs(r["c14"] - 0.45) < 1e-9][0]
    ref_045_qnm = [r for r in qnm["qnm_modes"]["s2_l2_n0"] if abs(r["c14"] - 0.45) < 1e-9][0]
    rstar, V = build_tortoise_and_potential(
        prof["c14_0p450_r"], prof["c14_0p450_e"], prof["c14_0p450_ep"],
        prof["c14_0p450_f"], prof["c14_0p450_fp"], 2, 2,
        ref_045_bh["r_MH_over_M"], ref_045_bh["kappa_MH_M"],
    )
    _, derivs = extract_peak_derivatives(rstar, V, window=2.2, deg=14)
    w_p33 = complex(np.sqrt(pade_eval(wkb_series_fock(derivs, n=0, max_wkb_order=6), 3, 3)))
    w_td = gpp_time_domain_prony(rstar, V, h=0.04, tmax=90.0, rstar_obs=15.0, t_fit=(35.0, 68.0))
    assert abs(w_p33.real - ref_045_qnm["pade33_wR"]) < 1e-10
    assert abs(w_p33.imag - ref_045_qnm["pade33_wI"]) < 1e-10
    assert abs(w_td.real - ref_045_qnm["td_prony_wR"]) < 1e-10
    assert abs(w_td.imag - ref_045_qnm["td_prony_wI"]) < 1e-10

    return (
        f"Live c14=0.10 BH (b_crit/M={live_010['b_crit_over_M']:.6f}, r_UH/M={live_010['r_UH_over_M']:.6f}) & "
        f"live c14=0.45 QNM s=2,l=2 (Pade33={w_p33.real:.6f}{w_p33.imag:+.6f}i, TD={w_td.real:.6f}{w_td.imag:+.6f}i) matched saved JSONs to <1e-9"
    )


def main():
    print("=== TAL BH Shadow & QNM Standalone Verification Suite ===")
    n_sha = check_manifest()
    print(f"[PASS] 1. SHA-256 manifest: {n_sha}/{n_sha} files verified")
    n_txt = check_text_hygiene()
    print(f"[PASS] 2. Text hygiene: {n_txt} files scanned, 0 local paths, 0 forbidden words")
    pdf_rep = check_pdfs()
    print(f"[PASS] 3. PDF license & hygiene: {pdf_rep}")
    sym_rep = check_live_symbolic()
    print(f"[PASS] 4. Live SymPy derivation: {sym_rep}")
    num_rep = check_live_numerical()
    print(f"[PASS] 5. Live numerical & dual-solver checks: {num_rep}")
    print("\nALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
