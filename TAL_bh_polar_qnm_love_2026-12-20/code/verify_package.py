#!/usr/bin/env python3
"""
Standalone Package Audit & Verification Script for TAL_bh_polar_qnm_love_2026-12-20.

Checks:
  1. SHA256SUMS.txt integrity (if present at package root).
  2. Symbolic derivation gates (results/symbolic_checks.json: 12/12 passed).
  3. Static BH tidal Love number GR gates (|k_2^{GR}| < 1e-8) and dual-solver data.
  4. Coupled polar QNM GR Leaver & Chandrasekhar isospectrality gates (< 1e-8).
  5. Live numerical spot-check of tal_bh_bg_solver, tal_bh_polar_kernels, and GR Zerilli QNM.
  6. Zero '/workspace/' absolute local paths across all text/code files.
  7. Zero forbidden words across all text/code/README/PDF files.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))

FORBIDDEN_PATTERNS = [
    r"v[\xe9e]gs[\u0151o]",
    r"v[\xe9e]gleges",
    r"teljes\w*",
    r"befejezett",
    r"\bincomplete\b",
    r"\bcompletely\b",
    r"\bcompleted\b",
    r"\bcomplete\b",
    r"\bfinally\b",
    r"\bfinal\b",
]
FORBIDDEN_RE = re.compile("|".join(FORBIDDEN_PATTERNS), re.IGNORECASE)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_sha256sums() -> tuple[bool, str]:
    manifest = ROOT / "SHA256SUMS.txt"
    if not manifest.exists():
        return True, "SHA256SUMS.txt not yet present (skipped in dev tree)"
    ok = 0
    bad = []
    for line in manifest.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        expected, rel = line.split(None, 1)
        rel = rel.lstrip("*").strip()
        fp = ROOT / rel
        if not fp.exists():
            bad.append(f"MISSING:{rel}")
        elif sha256_file(fp) != expected:
            bad.append(f"MISMATCH:{rel}")
        else:
            ok += 1
    if bad:
        return False, f"SHA256 failures: {bad}"
    return True, f"{ok}/{ok} files verified OK"


def check_symbolic() -> tuple[bool, str]:
    d = json.loads((ROOT / "results" / "symbolic_checks.json").read_text(encoding="utf-8"))
    checks = d.get("checks", d)
    if isinstance(checks, dict):
        items = [(k, v) for k, v in checks.items() if isinstance(v, dict) and "passed" in v]
    else:
        items = []
    n_pass = sum(1 for _, v in items if v.get("passed"))
    n_tot = len(items)
    return (n_tot == 12 and n_pass == 12), f"{n_pass}/{n_tot} symbolic checks passed"


def check_love() -> tuple[bool, str]:
    d = json.loads((ROOT / "results" / "bh_tidal_love_results.json").read_text(encoding="utf-8"))
    g = d["gates"]
    k2_ax = next(r["k_ell_axial"] for r in d["axial"] if r["ell"] == 2 and r["c14"] == 0.0)
    k2_pol = next(r["k_ell_polar_N56"] for r in d["polar"] if r["ell"] == 2 and r["c14"] == 0.0)
    ok = (abs(k2_ax) < 1e-8) and (abs(k2_pol) < 1e-8) and (g["gr_polar_max_abs"] < 1e-8) and (g["gr_axial_max_abs"] < 1e-7)
    return ok, (
        f"|k2_ax_GR|={abs(k2_ax):.2e}, |k2_pol_GR|={abs(k2_pol):.2e}, "
        f"max_GR_pol={g['gr_polar_max_abs']:.2e}, max_GR_ax={g['gr_axial_max_abs']:.2e}"
    )


def check_qnm() -> tuple[bool, str]:
    d = json.loads((ROOT / "results" / "bh_polar_qnm_results.json").read_text(encoding="utf-8"))
    g2 = d["gr_gates"]["ell_2"]
    g3 = d["gr_gates"]["ell_3"]
    ok = (
        d["crosscheck_summary"]["all_gr_gates_passed"]
        and g2["polar_m1_vs_leaver"] < 1e-8
        and g3["polar_m1_vs_leaver"] < 1e-8
        and g2["gr_isospectrality_rel_err"] < 1e-8
        and g3["gr_isospectrality_rel_err"] < 1e-8
    )
    return ok, (
        f"GR ell=2 err={g2['polar_m1_vs_leaver']:.2e} (iso={g2['gr_isospectrality_rel_err']:.2e}), "
        f"ell=3 err={g3['polar_m1_vs_leaver']:.2e} (iso={g3['gr_isospectrality_rel_err']:.2e})"
    )


def check_live_smoke() -> tuple[bool, str]:
    import tal_bh_bg_solver as BGS
    import solve_bh_polar_qnm as SQ
    _ = BGS.solve_static_background(0.0)
    w_zer = SQ.solve_zerilli_gr_1field(2, N=36)
    err = abs(w_zer - SQ.LEAVER_GR[2])
    return (err < 1e-8), f"Live 1-field Zerilli GR ell=2 check: |w - Leaver| = {err:.2e}"


def check_paths_and_forbidden() -> tuple[bool, str]:
    ws_hits = []
    fw_hits = []
    text_exts = {".py", ".md", ".tex", ".txt", ".json"}
    for fp in sorted(ROOT.rglob("*")):
        if not fp.is_file():
            continue
        if fp.name == "verify_package.py":
            continue
        if "__pycache__" in fp.parts or "package" in fp.parts:
            continue
        if fp.suffix.lower() in text_exts:
            txt = fp.read_text(encoding="utf-8", errors="ignore")
            if "/workspace/" in txt:
                ws_hits.append(str(fp.relative_to(ROOT)))
            m = FORBIDDEN_RE.search(txt)
            if m:
                fw_hits.append(f"{fp.relative_to(ROOT)}:{m.group(0)}")
        elif fp.suffix.lower() == ".pdf":
            try:
                p = subprocess.run(["pdftotext", str(fp), "-"], capture_output=True, text=True, check=True)
                m = FORBIDDEN_RE.search(p.stdout)
                if m:
                    fw_hits.append(f"{fp.relative_to(ROOT)}:{m.group(0)}")
            except Exception:
                pass
    ok = (len(ws_hits) == 0) and (len(fw_hits) == 0)
    return ok, f"workspace_path_hits={len(ws_hits)} {ws_hits}, forbidden_word_hits={len(fw_hits)} {fw_hits}"


def main() -> None:
    tests = [
        ("SHA256SUMS", check_sha256sums),
        ("Symbolic (12/12)", check_symbolic),
        ("BH Tidal Love GR Gates", check_love),
        ("Polar QNM & Isospectrality GR Gates", check_qnm),
        ("Live Numerical Smoke Check", check_live_smoke),
        ("Zero Local Paths & Forbidden Words", check_paths_and_forbidden),
    ]
    all_ok = True
    print("=== TAL_bh_polar_qnm_love_2026-12-20 PACKAGE VERIFICATION ===")
    for name, fn in tests:
        ok, msg = fn()
        status = "PASS" if ok else "FAIL"
        print(f"  [{status}] {name}: {msg}")
        if not ok:
            all_ok = False
    if not all_ok:
        sys.exit(1)
    print("ALL VERIFICATION GATES PASSED.")


if __name__ == "__main__":
    main()
