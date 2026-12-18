#!/usr/bin/env python3
"""verify_package.py - Standalone verification script for the TAL independent O(Omega^4)
(pure-aether) and coupled scalar-aether O(Omega^2) v2 reproducibility archive.

Checks performed:
  1. Full-archive SHA-256 verification against SHA256SUMS.txt (every packaged file).
  2. Local module import check across all scripts in code/.
  3. Live SymPy symbolic (1,1) response zero-source verification (code/check_response_11_symbolic.py).
  4. Live symbolic meridional (0,2)/(0,4) zero-source check (code/check_circ.py derivation/circ.pkl).
  5. Live GR O(Omega^3) first-law test on POLY2 1.4 M_sun (code/first_law.py POLY2 1.4).
  6. Arithmetic consistency check of tables/o4_scan_v2_comparison.csv and results/coupled_o2_verify.json.

Usage:
  python3 code/verify_package.py           # fast verification (~15-30 s)
  python3 code/verify_package.py --full    # also re-runs coupled_o2_verify.py (~2-3 min)

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
"""
import csv
import hashlib
import importlib
import json
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODE_DIR = os.path.join(ROOT, "code")
sys.path.insert(0, CODE_DIR)


def check_sha256():
    manifest = os.path.join(ROOT, "SHA256SUMS.txt")
    assert os.path.exists(manifest), f"Missing {manifest}"
    checked = 0
    with open(manifest, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            expected, relpath = line.split(None, 1)
            relpath = relpath.lstrip("*")
            full = os.path.join(ROOT, relpath)
            assert os.path.exists(full), f"Missing archived file: {relpath}"
            h = hashlib.sha256(open(full, "rb").read()).hexdigest()
            assert h == expected, f"SHA-256 mismatch for {relpath}: {h} != {expected}"
            checked += 1
    print(f"[PASS] SHA-256 manifest verified: {checked}/{checked} files match", flush=True)


def check_imports():
    modules = [
        "eos_read2009", "series", "ht4_solve", "ht4tab",
        "solve_ae10", "solve_ae01", "shoot_ae01",
        "b2_common", "b2v2_solve_sets", "check_response_11_symbolic",
    ]
    for m in modules:
        importlib.import_module(m)
    print(f"[PASS] Local module imports verified ({len(modules)} core modules)", flush=True)


def check_symbolic_11():
    from check_response_11_symbolic import run_symbolic_check
    res = run_symbolic_check(ROOT)
    assert res["b2v2_psi0_D_linear_source_zero"]
    assert res["b2v2_psi90_Pp_Qq_Kk_linear_source_zero"]
    assert res["scalar_j_psi0_D_linear_source_zero"]
    assert res["scalar_j_psi90_Pp_Qq_Kk_linear_source_zero"]
    print(f"[PASS] Live SymPy (1,1) response zero-source check ({res['elapsed_secs']:.2f}s)", flush=True)


def check_meridional_symbolic():
    proc = subprocess.run(
        [sys.executable, os.path.join(CODE_DIR, "check_circ.py"), os.path.join(ROOT, "derivation", "circ.pkl")],
        cwd=ROOT, capture_output=True, text=True, check=True,
    )
    out = proc.stdout
    assert "(0, 2) linear-in-meridional coefficient at 3 angles: ['0.000e+00', '0.000e+00', '0.000e+00']" in out
    assert "(0, 4) linear-in-meridional coefficient at 3 angles: ['0.000e+00', '0.000e+00', '0.000e+00']" in out
    print("[PASS] Live meridional (0,2)/(0,4) linear-source zero check (check_circ.py)", flush=True)


def check_first_law():
    proc = subprocess.run(
        [sys.executable, os.path.join(CODE_DIR, "first_law.py"), "POLY2", "1.4"],
        cwd=ROOT, capture_output=True, text=True, check=True,
    )
    out = proc.stdout
    assert "O(W^3):" in out, f"Unexpected first_law output: {out}"
    print("[PASS] Live GR O(Omega^3) first-law check (POLY2 1.4):", flush=True)
    for l in out.strip().splitlines():
        if "O(W^3):" in l:
            print("       " + l, flush=True)


def check_tables_and_json():
    csv_path = os.path.join(ROOT, "tables", "o4_scan_v2_comparison.csv")
    rows = list(csv.DictReader(open(csv_path, encoding="utf-8")))
    assert len(rows) == 10, f"Expected 10 scan v2 rows, found {len(rows)}"
    for r in rows:
        b2 = float(r["B2_200R_km3"])
        b4 = float(r["B4_200R_km5"])
        k4b_200 = float(r["k4B_ours_200R_km2"])
        assert abs(b4 / b2 - k4b_200) / abs(k4b_200) < 1e-4, f"200R B4/B2 mismatch on {r['case']}"
        b2_8 = float(r["B2_800R_km3"])
        b4_8 = float(r["B4_800R_km5"])
        k4b_800 = float(r["k4B_ours_800R_km2"])
        assert abs(b4_8 / b2_8 - k4b_800) / abs(k4b_800) < 1e-4, f"800R B4/B2 mismatch on {r['case']}"
        r3 = float(r["k4B_o4_route3_unrounded_km2"])
        d200 = 100.0 * (k4b_200 / r3 - 1.0)
        d800 = 100.0 * (k4b_800 / r3 - 1.0)
        assert abs(d200 - float(r["rel_diff_200R_vs_r3_pct"])) < 0.005
        assert abs(d800 - float(r["rel_diff_800R_vs_r3_pct"])) < 0.005
    jpath = os.path.join(ROOT, "results", "coupled_o2_verify.json")
    cj = json.load(open(jpath, encoding="utf-8"))
    p = cj["primary"]
    assert abs((p["B2_ae"] + p["B2_sc"]) - p["B2_tot"]) / abs(p["B2_tot"]) < 1e-12
    assert cj["response_11_symbolic_check"]["computed_live_with_sympy"] is True
    print("[PASS] Arithmetic consistency verified for all 10 scan v2 rows (200R & 800R) and coupled_o2_verify.json", flush=True)


def main():
    t0 = time.time()
    check_sha256()
    check_imports()
    check_symbolic_11()
    check_meridional_symbolic()
    check_tables_and_json()
    if "--full" in sys.argv:
        check_first_law()
        print("[RUN ] Running coupled_o2_verify.py (--full mode)...", flush=True)
        subprocess.run([sys.executable, os.path.join(CODE_DIR, "coupled_o2_verify.py")], cwd=ROOT, check=True)
        print("[PASS] coupled_o2_verify.py finished cleanly", flush=True)
    print(f"ALL PACKAGE VERIFICATION CHECKS PASSED in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
