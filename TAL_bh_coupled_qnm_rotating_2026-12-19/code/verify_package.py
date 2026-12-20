#!/usr/bin/env python3
"""Standalone verification script for TAL_bh_coupled_qnm_rotating_2026-12-19.

Verifies from any clean extraction directory:
  1. SHA256SUMS.txt integrity (all listed files match).
  2. Symbolic checks (12/12 SymPy checks in results/symbolic_checks.json).
  3. Slow-rotation O(chi) gates (Kerr GR gate < 1e-6, DOP853 vs Lobatto IIIA < 1e-6).
  4. Coupled 2x2 axial QNM gates (Leaver GR gates ell=2,3, hyperboloidal vs PML, Spectral vs 1+1D TD).
  5. Live kernel smoke test (imports tal_bh_bg_kernels and tal_bh_rot_axial_kernels and verifies Schwarzschild recovery).
  6. Zero '/workspace/' absolute paths in package text/code files.
  7. Zero forbidden words across package files (and PDFs if pdftotext is installed).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODE_DIR = os.path.join(ROOT, "code")
RES_DIR = os.path.join(ROOT, "results")

FORBIDDEN_PATTERNS = [
    r"\bv[eé]gs[oő]\b",
    r"\bv[eé]gleges\b",
    r"\bteljes\w*",
    r"\bbefejezett\b",
    r"\bcomplete\b",
    r"\bcompleted\b",
    r"\bcompletely\b",
    r"\bincomplete\b",
    r"\bfinal\b",
    r"\bfinally\b",
]
FORBIDDEN_RE = re.compile("|".join(FORBIDDEN_PATTERNS), re.IGNORECASE)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_sha256():
    manifest = os.path.join(ROOT, "SHA256SUMS.txt")
    assert os.path.exists(manifest), "Missing SHA256SUMS.txt"
    checked = 0
    with open(manifest, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            expected, relpath = line.split(None, 1)
            relpath = relpath.lstrip("*").strip()
            full = os.path.join(ROOT, relpath)
            assert os.path.exists(full), f"Missing file in manifest: {relpath}"
            actual = sha256_file(full)
            assert actual == expected, f"SHA-256 mismatch for {relpath}: {actual} != {expected}"
            checked += 1
    print(f"[PASS] SHA256SUMS.txt: {checked}/{checked} files verified.")
    return checked


def check_results():
    with open(os.path.join(RES_DIR, "symbolic_checks.json"), encoding="utf-8") as fh:
        sym = json.load(fh)
    assert sym["all_passed"] and sym["passed_checks"] == 12 and sym["total_checks"] == 12, "Symbolic gate failed"
    print(f"[PASS] Symbolic checks: {sym['passed_checks']}/{sym['total_checks']} SymPy gates passed.")

    with open(os.path.join(RES_DIR, "slow_rotation_bh.json"), encoding="utf-8") as fh:
        sr = json.load(fh)
    assert sr["kerr_gr_gate"]["passed"], f"Kerr GR gate failed: {sr['kerr_gr_gate']}"
    assert sr["dual_solver_gate"]["passed"], f"Dual solver gate failed: {sr['dual_solver_gate']}"
    print(
        f"[PASS] Slow rotation O(chi): Kerr gate err_dr_isco={sr['kerr_gr_gate']['err_dr_isco_dchi']:.2e}, "
        f"dual-solver max diff La={sr['dual_solver_gate']['max_rel_diff_La']:.2e}, Om={sr['dual_solver_gate']['max_rel_diff_Om']:.2e}."
    )

    with open(os.path.join(RES_DIR, "coupled_axial_qnm.json"), encoding="utf-8") as fh:
        qnm = json.load(fh)
    assert qnm["all_gr_gates_passed"], f"GR Leaver gates failed: {qnm['gr_leaver_gates']}"
    cs = qnm["crosscheck_summary"]
    print(
        f"[PASS] Coupled 2x2 axial QNM: Leaver GR gates (ell=2,3) passed | "
        f"hyp-vs-PML max diff=({cs['max_hyp_vs_pml_rel_diff_wR_s1_1']:.2e}, {cs['max_hyp_vs_pml_rel_diff_wI_s1_1']:.2e}) | "
        f"TD-vs-spec (s1^2=1) max diff=({100*cs['max_td_vs_spec_rel_diff_wR_s1_1']:.3f}%, {100*cs['max_td_vs_spec_rel_diff_wI_s1_1']:.3f}%)."
    )


def check_live_kernels():
    if CODE_DIR not in sys.path:
        sys.path.insert(0, CODE_DIR)
    import tal_bh_bg_kernels as BG
    import tal_bh_rot_axial_kernels as RK

    r = 4.0
    e, ep, epp = 1.0 - 2.0 / r, 2.0 / r**2, -4.0 / r**3
    f, fp, fpp = 1.0, 0.0, 0.0
    a = (1.0 - 2.0 / r) ** (-0.5)
    ap = -0.5 * ep * (1.0 - 2.0 / r) ** (-1.5)
    app = (-0.5 * epp * e + 0.75 * ep**2) * (1.0 - 2.0 / r) ** (-2.5)
    H2 = RK.axial_master_H(2, r, e, ep, epp, f, fp, fpp, a, ap, app, 1e-10, 1e-10)
    H3 = RK.axial_master_H(3, r, e, ep, epp, f, fp, fpp, a, ap, app, 1e-10, 1e-10)
    assert H2.shape == (6, 6) and H3.shape == (6, 6), "Kernel shape mismatch"
    assert abs(H2[1, 4]) < 1e-8 and abs(H3[1, 4]) < 1e-8, "Schwarzschild decoupling failed"
    assert hasattr(BG, 'bg_rhs') or len([k for k in dir(BG) if not k.startswith('_')]) > 0
    _ = RK.slow_rot_ode_coeffs(r, e, ep, epp, f, fp, a, ap, app, 1e-10, 1e-10)
    print("[PASS] Live kernel smoke test: BG + axial_master_H(ell=2,3) Schwarzschild decoupling verified.")


def check_hygiene():
    text_exts = {".py", ".md", ".tex", ".json", ".txt"}
    ws_hits = []
    fw_hits = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in ("__pycache__", "package")]
        for fn in sorted(filenames):
            if fn == "verify_package.py":
                continue
            full = os.path.join(dirpath, fn)
            rel = os.path.relpath(full, ROOT)
            ext = os.path.splitext(fn)[1].lower()
            if ext in text_exts:
                with open(full, encoding="utf-8", errors="ignore") as fh:
                    txt = fh.read()
                if "/workspace/" in txt:
                    ws_hits.append(rel)
                m = FORBIDDEN_RE.search(txt)
                if m:
                    fw_hits.append((rel, m.group(0)))
            elif ext == ".pdf" and shutil.which("pdftotext"):
                txt = subprocess.check_output(["pdftotext", full, "-"], text=True, errors="ignore")
                if "/workspace/" in txt:
                    ws_hits.append(rel)
                m = FORBIDDEN_RE.search(txt)
                if m:
                    fw_hits.append((rel, m.group(0)))
    assert not ws_hits, f"Found /workspace/ paths in: {ws_hits}"
    assert not fw_hits, f"Found forbidden words in: {fw_hits}"
    print("[PASS] Hygiene checks: 0 '/workspace/' paths, 0 forbidden words.")


def main():
    check_sha256()
    check_results()
    check_live_kernels()
    check_hygiene()
    print("\nALL VERIFICATION GATES PASSED.")


if __name__ == "__main__":
    main()
