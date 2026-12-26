#!/usr/bin/env python3
"""
Unified reviewer verification for the six TAL modules of 2026-12-26.

Default (quick) mode, typically about 2-3 minutes on a multi-core machine:
  1. SHA-256 check of the root manifest and of every module manifest (01-06),
     including detection of missing, extra or unlisted files.
  2. Gate audit of every module result JSON, read from the real JSON schema of
     each module (all_passed flags, gate booleans, gate counts).
  3. Cross-module provenance: byte-identical upstream input copies and the
     input hashes recorded by the 2PN SPA assembly.
  4. Real recomputation in isolated temporary copies (bundle files untouched):
       01  exact rational SymPy re-derivation of all 4 solvers (218 gates)
       02  regeneration of both figures from the stored JSON
       03  regeneration of the figure from the stored JSON
       04  full matched-filter / 4x4 Fisher recomputation + figure
       05  full parameter-space bounds recomputation + figure
       06  post-BVP replay (pulsar likelihood, joint likelihood, 3G Fisher)
           from the stored verified BVP results + figure
     Fresh JSON outputs are compared with the stored JSON (timing fields
     excluded); fresh figures are compared pixel by pixel.

--with-mutations (alias --full-mutations): additionally reruns every isolated
  mutation suite of all six modules in temporary copies (79 mutations: 37 + 8 + 7 + 9 + 9 + 9).

--full-recompute: additionally reruns the long stellar solvers from scratch in
  temporary copies: 02 realistic-EOS grid, 03 T07 sensitivities, and 06 with
  uncached TOV/BVP (tens of minutes).

Exit code 0 only if every check passes. Standard library only for the driver;
the module scripts need numpy, scipy, sympy and matplotlib.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

ROOT = Path(__file__).resolve().parent

MODULES: List[Tuple[str, str]] = [
    ("01", "01_2PN_GW_fazis"),
    ("02", "02_realisztikus_EOS_NS_racs"),
    ("03", "03_T07_harmadrendu_erzekenyseg"),
    ("04", "04_Fisher_GW_detektalhatosag_2PN"),
    ("05", "05_parameterter_korlatok"),
    ("06", "06_multipulzar_2M_korlatok"),
]

TIMING_KEYS = {"runtime_seconds", "elapsed_sec", "elapsed_seconds", "wall_seconds"}

RESULTS: List[Tuple[str, bool, str]] = []


def record(name: str, ok: bool, detail: str = "") -> bool:
    RESULTS.append((name, ok, detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" | {detail}" if detail else ""), flush=True)
    return ok


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# 1. Manifests
# ---------------------------------------------------------------------------
MANIFEST_LINE = re.compile(r"^([0-9a-fA-F]{64}) [ *](.+)$")


def verify_manifest(base: Path, label: str) -> Tuple[bool, int]:
    manifest = base / "SHA256SUMS"
    if not manifest.is_file():
        record(f"{label} SHA256SUMS present", False, "missing")
        return False, 0
    listed: Dict[str, str] = {}
    bad_lines = 0
    for line in manifest.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        m = MANIFEST_LINE.match(line)
        if not m:
            bad_lines += 1
            continue
        rel = m.group(2).strip()
        if rel.startswith("./"):
            rel = rel[2:]
        listed[rel] = m.group(1).lower()
    mismatched: List[str] = []
    missing: List[str] = []
    for rel, digest in sorted(listed.items()):
        p = base / rel
        if not p.is_file():
            missing.append(rel)
        elif sha256_file(p) != digest:
            mismatched.append(rel)
    on_disk = set()
    for p in base.rglob("*"):
        if p.is_file():
            rel = p.relative_to(base).as_posix()
            if rel == "SHA256SUMS":
                continue
            on_disk.add(rel)
    unlisted = sorted(on_disk - set(listed))
    ok = not (bad_lines or mismatched or missing or unlisted) and len(listed) > 0
    detail = (
        f"{len(listed) - len(mismatched) - len(missing)}/{len(listed)} hashes match"
        f", missing={len(missing)}, mismatched={len(mismatched)}, unlisted={len(unlisted)}, bad_lines={bad_lines}"
    )
    if mismatched or missing or unlisted:
        detail += f" | {sorted(set(mismatched + missing + unlisted))[:6]}"
    record(f"{label} SHA256SUMS", ok, detail)
    return ok, len(listed)


def verify_all_manifests() -> bool:
    ok_root, n_root = verify_manifest(ROOT, "root")
    total = n_root
    all_ok = ok_root
    for tag, name in MODULES:
        ok, n = verify_manifest(ROOT / name, f"{tag} {name}")
        all_ok = all_ok and ok
    # Root manifest must also list every module file.
    return all_ok


# ---------------------------------------------------------------------------
# 2. JSON gate audit
# ---------------------------------------------------------------------------
def load_json(rel: str) -> Any:
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def bool_leaves(obj: Any) -> List[bool]:
    out: List[bool] = []
    if isinstance(obj, dict):
        for v in obj.values():
            out.extend(bool_leaves(v))
    elif isinstance(obj, list):
        for v in obj:
            out.extend(bool_leaves(v))
    elif isinstance(obj, bool):
        out.append(obj)
    return out


def audit_01() -> bool:
    d = ROOT / "01_2PN_GW_fazis"
    ok = True
    notes = []
    total = 0
    # EIH: 47 boolean gate leaves
    eih = json.loads((d / "tal_2pn_eih_results.json").read_text(encoding="utf-8"))
    leaves = bool_leaves(eih["symbolic_gates"])
    s = eih["symbolic_gates_summary"]
    e_ok = (
        eih["all_passed"] is True
        and s["all_symbolic_passed"] is True
        and s["passed_checks"] == 47
        and s["total_checks"] == 47
        and len(leaves) == 47
        and all(leaves)
    )
    ok &= e_ok
    total += sum(leaves)
    notes.append(f"EIH {sum(leaves)}/{len(leaves)}")
    # Non-dipole flux: 57 boolean gate leaves
    nd = json.loads((d / "tal_nondipole_flux_results.json").read_text(encoding="utf-8"))
    leaves = bool_leaves(nd["symbolic_gates"])
    s = nd["symbolic_gates_summary"]
    n_ok = (
        nd["all_passed"] is True
        and s["all_gates_passed"] is True
        and s["passed_checks"] == 57
        and s["total_checks"] == 57
        and len(leaves) == 57
        and all(leaves)
    )
    ok &= n_ok
    total += sum(leaves)
    notes.append(f"nondipole {sum(leaves)}/{len(leaves)}")
    # Dipole d4: 71 boolean gate leaves
    dp = json.loads((d / "tal_dipole_d4_results.json").read_text(encoding="utf-8"))
    leaves = bool_leaves(dp["gates"])
    d_ok = (
        dp["all_passed"] is True
        and dp["passed_gates_count"] == 71
        and dp["total_gates_count"] == 71
        and len(leaves) == 71
        and all(leaves)
    )
    ok &= d_ok
    total += sum(leaves)
    notes.append(f"dipole {sum(leaves)}/{len(leaves)}")
    # SPA: list of 43 gate records with 'passed'
    spa = json.loads((d / "tal_2pn_spa_phase_results.json").read_text(encoding="utf-8"))
    gates = spa["symbolic_gates"]
    passed = sum(1 for g in gates if g["passed"] is True)
    s_ok = (
        spa["all_passed"] is True
        and spa["passed_gates_count"] == 43
        and spa["total_gates_count"] == 43
        and len(gates) == 43
        and passed == 43
        and spa["float_atoms_in_symbolic_expressions"] == 0
    )
    ok &= s_ok
    total += passed
    notes.append(f"SPA {passed}/{len(gates)}")
    notes.append(f"sum={total}/218")
    ok &= total == 218
    return record("01 JSON gates (4 result files)", ok, ", ".join(notes))


def audit_02() -> bool:
    j = load_json("02_realisztikus_EOS_NS_racs/tal_realistic_eos_ns_grid_results.json")
    g = j["gates_summary"]
    keys = [
        "gate_A_polytropic_regression",
        "gate_B_eos_thermo_and_gr_tov",
        "gate_C_24_realistic_stars_bvp",
        "gate_D_grid_doubling_convergence",
        "gate_E_12_binaries_2pn_spa",
        "symmetric_binary_zero_dipole",
        "gr_decoupling_R4_null",
    ]
    n_pass = sum(1 for k in keys if g[k] is True)
    ok = j["all_passed"] is True and n_pass == len(keys) and g["stars_converged_count"] == g["stars_total_count"] == 24
    return record("02 JSON gates", ok, f"all_passed={j['all_passed']}, flags {n_pass}/{len(keys)}, stars {g['stars_converged_count']}/{g['stars_total_count']}")


def audit_03() -> bool:
    j = load_json("03_T07_harmadrendu_erzekenyseg/tal_t07_sensitivities_results.json")
    g = j["gates"]
    n_pass = sum(1 for v in g.values() if v is True)
    ok = j["all_passed"] is True and len(g) == 5 and n_pass == 5
    return record("03 JSON gates", ok, f"all_passed={j['all_passed']}, gates {n_pass}/{len(g)}")


def audit_gates_dict(j: Dict[str, Any], expected: int) -> Tuple[bool, int, int]:
    g = j["gates"]
    n_pass = sum(1 for v in g.values() if isinstance(v, dict) and v.get("passed") is True)
    return (j["all_passed"] is True and len(g) == expected and n_pass == expected), n_pass, len(g)


def audit_04() -> bool:
    j = load_json("04_Fisher_GW_detektalhatosag_2PN/tal_fisher_detectability_results.json")
    ok, n_pass, n = audit_gates_dict(j, 9)
    return record("04 JSON gates", ok, f"all_passed={j['all_passed']}, gates {n_pass}/{n}")


def audit_05() -> bool:
    j = load_json("05_parameterter_korlatok/tal_parameter_bounds_results.json")
    ok, n_pass, n = audit_gates_dict(j, 8)
    return record("05 JSON gates", ok, f"all_passed={j['all_passed']}, gates {n_pass}/{n}")


def audit_06() -> bool:
    j = load_json("06_multipulzar_2M_korlatok/tal_multipulsar_2M_bounds_results.json")
    g = j["gates_summary"]
    gate_keys = [k for k in g if re.match(r"^gate_\d+_", k)]
    n_pass = sum(1 for k in gate_keys if g[k] is True)
    ok = (
        j["all_passed"] is True
        and len(gate_keys) == 10
        and n_pass == 10
        and g["gates_passed_count"] == 10
        and g["gates_total_count"] == 10
    )
    return record("06 JSON gates", ok, f"all_passed={j['all_passed']}, gates {n_pass}/{len(gate_keys)}")


def audit_provenance() -> bool:
    ok = True
    notes = []
    groups = {
        "EOS grid JSON": [
            "02_realisztikus_EOS_NS_racs/tal_realistic_eos_ns_grid_results.json",
            "04_Fisher_GW_detektalhatosag_2PN/inputs/tal_realistic_eos_ns_grid_results.json",
            "05_parameterter_korlatok/inputs/tal_realistic_eos_ns_grid_results.json",
            "06_multipulzar_2M_korlatok/inputs/tal_realistic_eos_ns_grid_results.json",
        ],
        "T07 JSON": [
            "03_T07_harmadrendu_erzekenyseg/tal_t07_sensitivities_results.json",
            "04_Fisher_GW_detektalhatosag_2PN/inputs/tal_t07_sensitivities_results.json",
            "05_parameterter_korlatok/inputs/tal_t07_sensitivities_results.json",
            "06_multipulzar_2M_korlatok/inputs/tal_t07_sensitivities_results.json",
        ],
        "Fisher JSON": [
            "04_Fisher_GW_detektalhatosag_2PN/tal_fisher_detectability_results.json",
            "05_parameterter_korlatok/inputs/tal_fisher_detectability_results.json",
            "06_multipulzar_2M_korlatok/inputs/tal_fisher_detectability_results.json",
        ],
        "B01 Direct-BVP JSON": [
            "diagnostics/tal_b01_direct_bvp_diagnostic_results.json",
            "05_parameterter_korlatok/inputs/tal_b01_direct_bvp_diagnostic_results.json",
            "06_multipulzar_2M_korlatok/inputs/tal_b01_direct_bvp_diagnostic_results.json",
        ],
    }
    for label, rels in groups.items():
        digests = {sha256_file(ROOT / r) for r in rels}
        same = len(digests) == 1
        ok &= same
        notes.append(f"{label}: {len(rels)} copies {'identical' if same else 'DIFFER'}")
    spa = load_json("01_2PN_GW_fazis/tal_2pn_spa_phase_results.json")["input_json_sha256"]
    mapping = {
        "eih_2pn": "01_2PN_GW_fazis/tal_2pn_eih_results.json",
        "nondipole_1pn": "01_2PN_GW_fazis/tal_nondipole_flux_results.json",
        "dipole_d4_2pn": "01_2PN_GW_fazis/tal_dipole_d4_results.json",
        "sgr_v3_v2": "01_2PN_GW_fazis/inputs/tal_sigma2_bvp_g03_sgr_results.json",
    }
    hits = sum(1 for k, rel in mapping.items() if spa.get(k) == sha256_file(ROOT / rel))
    ok &= hits == 4 and set(spa) == set(mapping)
    notes.append(f"01 SPA recorded input hashes {hits}/4")
    return record("cross-module provenance", ok, "; ".join(notes))


# ---------------------------------------------------------------------------
# 3./4. Recomputation in temporary copies
# ---------------------------------------------------------------------------
def child_env() -> Dict[str, str]:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.setdefault("MPLBACKEND", "Agg")
    return env


def run_cmd(cwd: Path, args: List[str], timeout: int) -> Tuple[int, str, str, float]:
    t0 = time.perf_counter()
    proc = subprocess.run(
        [sys.executable, *args],
        cwd=str(cwd),
        capture_output=True,
        text=True,
        timeout=timeout,
        env=child_env(),
        check=False,
    )
    return proc.returncode, proc.stdout, proc.stderr, time.perf_counter() - t0


def strip_timing(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: strip_timing(v) for k, v in obj.items() if k not in TIMING_KEYS}
    if isinstance(obj, list):
        return [strip_timing(v) for v in obj]
    return obj


NUMERIC_RTOL = 1.0e-12
# Pure relative comparison for every non-zero pair. A flat absolute floor is not
# used: values such as Pdot ~ 1e-13 would otherwise accept large relative errors.
# The absolute floor 1e-30 applies only when both values are exactly zero or
# both have magnitude below 1e-30.
NUMERIC_ATOL = 0.0


def first_difference(
    a: Any,
    b: Any,
    path: str = "",
    rtol: float = NUMERIC_RTOL,
    stats: Optional[Dict[str, float]] = None,
) -> Optional[str]:
    """Compare two JSON trees with strict key, type, boolean, finiteness, and
    a pure relative floating-point tolerance (rtol=1e-12).
    For non-zero values the acceptance test is |a-b| <= rtol * max(|a|, |b|),
    with no absolute tolerance. An absolute floor of 1e-30 is applied only when
    both values are exactly zero or both satisfy |value| < 1e-30.
    Booleans are never conflated with integers; NaN/Inf are strictly rejected.
    Exact symbolic gates are audited separately and are not relaxed here.
    """
    if isinstance(a, bool) or isinstance(b, bool):
        if type(a) is not type(b):
            return f"{path}: type {type(a).__name__} vs {type(b).__name__}"
        if a != b:
            return f"{path}: {a!r} vs {b!r}"
        return None
    if isinstance(a, int) and isinstance(b, int):
        if a != b:
            return f"{path}: {a!r} vs {b!r}"
        return None
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        fa, fb = float(a), float(b)
        if not (math.isfinite(fa) and math.isfinite(fb)):
            return f"{path}: non-finite numeric value ({a!r} vs {b!r})"
        diff = abs(fa - fb)
        scale = max(abs(fa), abs(fb))
        rel = diff / scale if scale > 0.0 else 0.0
        if stats is not None and rel > stats.get("max_rel_diff", 0.0):
            stats["max_rel_diff"] = rel
        if fa == 0.0:
            if fb != 0.0:
                return f"{path}: {a!r} vs {b!r} (exact zero expected, got {fb:.3e})"
            return None
        if diff > rtol * scale:
            return f"{path}: {a!r} vs {b!r} (abs={diff:.3e}, rel={rel:.3e} > rtol={rtol:.1e}, atol={NUMERIC_ATOL:.1e})"
        return None
    if type(a) is not type(b):
        return f"{path}: type {type(a).__name__} vs {type(b).__name__}"
    if isinstance(a, dict):
        if set(a) != set(b):
            return f"{path}: keys differ {sorted(set(a) ^ set(b))[:5]}"
        for k in a:
            d = first_difference(a[k], b[k], f"{path}/{k}", rtol=rtol, stats=stats)
            if d:
                return d
        return None
    if isinstance(a, list):
        if len(a) != len(b):
            return f"{path}: length {len(a)} vs {len(b)}"
        for i, (x, y) in enumerate(zip(a, b)):
            d = first_difference(x, y, f"{path}[{i}]", rtol=rtol, stats=stats)
            if d:
                return d
        return None
    if a != b:
        return f"{path}: {a!r} vs {b!r}"
    return None


def self_check_json_comparator() -> Tuple[bool, str]:
    """Verify comparator accepts 6e-16 float rounding and rejects 1% drift, bool/int mix, NaN, and False gates."""
    base = 1.0240546426100657e-13
    ok_round = first_difference({"x": base}, {"x": 1.0240546426100653e-13}) is None
    bad_rel_1e10 = first_difference({"x": base}, {"x": base * (1.0 + 1.0e-10)}) is not None
    bad_1pct = first_difference({"x": base}, {"x": base * 1.01}) is not None
    bad_bool_int = first_difference({"x": True}, {"x": 1}) is not None
    bad_nan = first_difference({"x": float("nan")}, {"x": float("nan")}) is not None
    bad_gate = first_difference({"all_passed": True}, {"all_passed": False}) is not None
    ok_zero = first_difference({"x": 0.0}, {"x": 0.0}) is None
    bad_zero_vs_small = first_difference({"x": 0.0}, {"x": 1.0e-20}) is not None
    ok = ok_round and bad_rel_1e10 and bad_1pct and bad_bool_int and bad_nan and bad_gate and ok_zero and bad_zero_vs_small
    return ok, (
        f"round_6e-16={ok_round}, reject_rel_1e-10_on_Pdot={bad_rel_1e10}, reject_1pct_on_Pdot={bad_1pct}, "
        f"reject_bool_int={bad_bool_int}, reject_nan={bad_nan}, reject_false_gate={bad_gate}, "
        f"accept_exact_zero={ok_zero}, reject_zero_vs_1e-20={bad_zero_vs_small}"
    )


def compare_json(stored: Path, fresh: Path) -> Tuple[bool, str]:
    if not fresh.is_file():
        return False, f"fresh {fresh.name} missing"
    a = strip_timing(json.loads(stored.read_text(encoding="utf-8")))
    b = strip_timing(json.loads(fresh.read_text(encoding="utf-8")))
    stats: Dict[str, float] = {"max_rel_diff": 0.0}
    d = first_difference(a, b, stats=stats)
    if d is None:
        same_bytes = sha256_file(stored) == sha256_file(fresh)
        if same_bytes:
            return True, "fresh JSON byte-identical to stored JSON"
        return True, f"fresh JSON matches stored JSON (max_rel_diff={stats['max_rel_diff']:.2e} <= rtol={NUMERIC_RTOL:.0e})"
    return False, f"fresh JSON differs: {d}"


def compare_png(stored: Path, fresh: Path) -> Tuple[bool, str]:
    if not fresh.is_file():
        return False, f"fresh {fresh.name} missing"
    if sha256_file(stored) == sha256_file(fresh):
        return True, f"{fresh.name} byte-identical"
    try:
        from PIL import Image
    except Exception:
        return False, f"{fresh.name} bytes differ and Pillow is unavailable for pixel comparison"
    import numpy as np

    with Image.open(stored) as im_a, Image.open(fresh) as im_b:
        a = np.asarray(im_a.convert("RGBA"), dtype=np.int16)
        b = np.asarray(im_b.convert("RGBA"), dtype=np.int16)
    if a.shape != b.shape:
        return False, f"{fresh.name} size {a.shape} vs {b.shape}"
    diff = int(np.abs(a - b).max())
    return diff == 0, f"{fresh.name} pixels {'identical' if diff == 0 else 'differ'}, max channel diff {diff}"


def copy_module(tmp_root: Path, name: str) -> Path:
    dst = tmp_root / name
    shutil.copytree(ROOT / name, dst, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    return dst


def tail(text: str, n: int = 3) -> str:
    lines = [ln for ln in text.strip().splitlines() if ln.strip()]
    return " / ".join(ln.strip()[:160] for ln in lines[-n:])


def task_01(tmp_root: Path, mutations: bool) -> List[Tuple[str, bool, str]]:
    out: List[Tuple[str, bool, str]] = []
    work = copy_module(tmp_root, "01_2PN_GW_fazis")
    args = ["run_all_2pn_verifications.py"] + (["--with-mutations"] if mutations else [])
    rc, so, se, dt = run_cmd(work, args, timeout=7200)
    m = re.search(r"Symbolic summary: (\d+)/(\d+) exact rational gates passed, (\d+) Float atoms", so)
    ok = rc == 0 and m is not None and m.group(1) == m.group(2) == "218" and m.group(3) == "0" and "ALL CHECKS PASSED" in so
    detail = (m.group(0) if m else tail(so + se)) + f" | rc={rc} | {dt:.1f}s"
    out.append(("01 exact rational re-derivation (isolated scratch)", ok, detail))
    if mutations:
        mm = re.search(r"Mutation summary: (\d+)/(\d+) isolated mutations rejected", so)
        mok = rc == 0 and mm is not None and mm.group(1) == mm.group(2) == "37"
        out.append(("01 mutation suites (4 suites)", mok, (mm.group(0) if mm else tail(so + se)) + f" | rc={rc}"))
    return out


def task_plot_only(tmp_root: Path, name: str, script: str, pngs: List[str], label: str) -> List[Tuple[str, bool, str]]:
    work = copy_module(tmp_root, name)
    for p in pngs:
        (work / p).unlink()
    rc, so, se, dt = run_cmd(work, [script], timeout=1800)
    notes = []
    ok = rc == 0
    for p in pngs:
        pok, pnote = compare_png(ROOT / name / p, work / p)
        ok &= pok
        notes.append(pnote)
    return [(label, ok, f"rc={rc} | " + "; ".join(notes) + f" | {dt:.1f}s" + ("" if rc == 0 else " | " + tail(se)))]


def task_solver_and_plot(
    tmp_root: Path,
    name: str,
    solver: List[str],
    result_json: str,
    plot: str,
    pngs: List[str],
    label: str,
    timeout: int,
) -> List[Tuple[str, bool, str]]:
    work = copy_module(tmp_root, name)
    reads_own_result = any(a == result_json for a in solver[1:])
    if not reads_own_result:
        # Force a fresh output so a stale stored JSON cannot satisfy the check.
        (work / result_json).unlink()
    rc, so, se, dt = run_cmd(work, solver, timeout=timeout)
    jok, jnote = compare_json(ROOT / name / result_json, work / result_json)
    fresh_pass = False
    if (work / result_json).is_file():
        fresh_pass = json.loads((work / result_json).read_text(encoding="utf-8")).get("all_passed") is True
    ok = rc == 0 and jok and fresh_pass
    res = [(label, ok, f"rc={rc} | fresh all_passed={fresh_pass} | {jnote} | {dt:.1f}s" + ("" if rc == 0 else " | " + tail(so + se)))]
    for p in pngs:
        (work / p).unlink()
    prc, pso, pse, pdt = run_cmd(work, [plot], timeout=1800)
    notes = []
    pok_all = prc == 0
    for p in pngs:
        pok, pnote = compare_png(ROOT / name / p, work / p)
        pok_all &= pok
        notes.append(pnote)
    res.append((f"{name[:2]} figure regeneration", pok_all, f"rc={prc} | " + "; ".join(notes) + f" | {pdt:.1f}s"))
    return res


MUTATIONS: Dict[str, Tuple[str, str, int]] = {
    "02_realisztikus_EOS_NS_racs": ("run_realistic_eos_mutations.py", "TAL_REALISZTIKUS_EOS_MUTATION_LOG_2026-12-26.txt", 8),
    "03_T07_harmadrendu_erzekenyseg": ("run_t07_mutations.py", "TAL_T07_MUTATION_LOG_2026-12-26.txt", 7),
    "04_Fisher_GW_detektalhatosag_2PN": ("run_fisher_mutations.py", "TAL_FISHER_MUTATION_LOG_2026-12-26.txt", 9),
    "05_parameterter_korlatok": ("run_parameter_bounds_mutations.py", "TAL_PARAMETERTER_MUTATION_LOG_2026-12-26.txt", 9),
    "06_multipulzar_2M_korlatok": ("run_multipulsar_mutations.py", "TAL_MULTIPULZAR_2M_MUTATION_LOG_2026-12-26.txt", 9),
}


def task_mutations(tmp_root: Path, name: str) -> List[Tuple[str, bool, str]]:
    script, log_name, expected = MUTATIONS[name]
    work = tmp_root / name
    if not work.is_dir():
        work = copy_module(tmp_root, name)
    log = work / log_name
    # Remove the stored log so that only a freshly written log can satisfy the check.
    if log.exists():
        log.unlink()
    rc, so, se, dt = run_cmd(work, [script], timeout=14400)
    text = log.read_text(encoding="utf-8") if log.is_file() else ""
    m = re.findall(r"(?:Summary|SUMMARY):\s*(\d+)/(\d+)", text)
    if m:
        rej, tot = int(m[-1][0]), int(m[-1][1])
        note = f"log summary {rej}/{tot}"
    else:
        rej, tot = -1, -1
        note = "no summary line in fresh mutation log" if log.is_file() else "fresh mutation log was not written"
    ok = rc == 0 and rej == expected and tot == expected
    return [(f"{name[:2]} mutation suite", ok, f"{note}, expected {expected}/{expected} | rc={rc} | {dt:.1f}s" + ("" if rc == 0 else " | " + tail(so + se)))]


def run_tasks(tasks: List[Callable[[], List[Tuple[str, bool, str]]]], workers: int) -> bool:
    all_ok = True
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(t) for t in tasks]
        concurrent.futures.wait(futs)
        for f in futs:
            try:
                for name, ok, detail in f.result():
                    record(name, ok, detail)
                    all_ok &= ok
            except Exception as exc:  # a crashed child task is a failure
                record("recomputation task", False, f"{type(exc).__name__}: {exc}")
                all_ok = False
    return all_ok


def task_b01_diagnostic(tmp_root: Path) -> List[Tuple[str, bool, str]]:
    work = copy_module(tmp_root, "diagnostics")
    rc, so, se, dt = run_cmd(work, ["tal_b01_direct_bvp_diagnostic.py", "--verify-json"], timeout=600)
    ok = rc == 0 and "ALL_GATES_PASSED=True" in so
    n_pass = so.count(": passed=True")
    return [("B01 direct-BVP diagnostic (--verify-json)", ok, f"gates {n_pass}/5 | rc={rc} | {dt:.1f}s")]


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify the six bundled TAL modules of 2026-12-26.")
    parser.add_argument("--quick", action="store_true", help="Default mode: manifests, JSON gates, provenance and fast recomputation.")
    parser.add_argument("--with-mutations", "--full-mutations", dest="mutations", action="store_true", help="Also rerun all isolated mutation suites (79 mutations).")
    parser.add_argument("--full-recompute", action="store_true", help="Also rerun the long stellar solvers of modules 02, 03 and 06 from scratch.")
    parser.add_argument("--jobs", type=int, default=0, help="Parallel module tasks in the fast recomputation (default: up to 4).")
    parser.add_argument(
        "--mutation-jobs",
        type=int,
        default=1,
        help="Mutation suites run side by side (default: 1, one suite at a time, so the suites' own internal time limits are not exceeded on a busy machine).",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    mode = "quick (default)"
    if args.mutations:
        mode += " + mutations"
    if args.full_recompute:
        mode += " + full recompute"
    print("=== TAL 2026-12-26 unified review bundle: verification of modules 01-06 ===")
    print(f"Mode: {mode}")
    sys.stdout.reconfigure(line_buffering=True)
    print(f"Python: {sys.version.split()[0]}")

    print("\n--- 1. SHA-256 manifests ---")
    ok = verify_all_manifests()

    print("\n--- 2. JSON gate audit ---")
    for fn in (audit_01, audit_02, audit_03, audit_04, audit_05, audit_06):
        try:
            ok &= fn()
        except Exception as exc:
            ok &= record(fn.__name__, False, f"{type(exc).__name__}: {exc}")

    sc_ok, sc_note = self_check_json_comparator()
    ok &= record("JSON comparator self-check (B04 rtol=1e-12, atol=0)", sc_ok, sc_note)

    print("\n--- 3. Cross-module provenance ---")
    try:
        ok &= audit_provenance()
    except Exception as exc:
        ok &= record("cross-module provenance", False, f"{type(exc).__name__}: {exc}")

    workers = args.jobs if args.jobs > 0 else max(1, min(4, os.cpu_count() or 1))
    with tempfile.TemporaryDirectory(prefix="tal_bundle6_verify_") as tmp:
        tmp_root = Path(tmp)
        print("\n--- 4. Fast recomputation in isolated temporary copies ---")
        tasks: List[Callable[[], List[Tuple[str, bool, str]]]] = [
            lambda: task_b01_diagnostic(tmp_root),
            lambda: task_01(tmp_root, False),
            lambda: task_plot_only(tmp_root, "02_realisztikus_EOS_NS_racs", "plot_realistic_eos_figures.py", ["tal_eos_beta_kappa_vs_mass.png", "tal_eos_2pn_spa_phase_bands.png"], "02 figure regeneration"),
            lambda: task_plot_only(tmp_root, "03_T07_harmadrendu_erzekenyseg", "plot_t07_figure.py", ["tal_t07_sensitivity_impact.png"], "03 figure regeneration"),
            lambda: task_solver_and_plot(tmp_root, "04_Fisher_GW_detektalhatosag_2PN", ["compute_tal_fisher_detectability.py"], "tal_fisher_detectability_results.json", "plot_fisher_detectability.py", ["tal_fisher_detectability_bands.png"], "04 Fisher recomputation", 3600),
            lambda: task_solver_and_plot(tmp_root, "05_parameterter_korlatok", ["compute_tal_parameter_bounds.py"], "tal_parameter_bounds_results.json", "plot_tal_parameter_bounds.py", ["tal_parameter_bounds_contours.png"], "05 parameter-bounds recomputation", 3600),
            lambda: task_solver_and_plot(tmp_root, "06_multipulzar_2M_korlatok", ["compute_tal_multipulsar_2M_bounds.py", "--use-bvp-from", "tal_multipulsar_2M_bounds_results.json"], "tal_multipulsar_2M_bounds_results.json", "plot_tal_multipulsar_2M.py", ["tal_multipulsar_2M_bounds.png"], "06 post-BVP replay (stored verified BVP)", 7200),
        ]
        ok &= run_tasks(tasks, workers)

        if args.full_recompute:
            print("\n--- 5. Long stellar recomputation from scratch in isolated temporary copies ---")
            long_tasks: List[Callable[[], List[Tuple[str, bool, str]]]] = [
                lambda: task_solver_and_plot(tmp_root / "full", "02_realisztikus_EOS_NS_racs", ["solve_tal_realistic_eos_grid.py"], "tal_realistic_eos_ns_grid_results.json", "plot_realistic_eos_figures.py", ["tal_eos_beta_kappa_vs_mass.png", "tal_eos_2pn_spa_phase_bands.png"], "02 realistic-EOS grid recomputation", 14400),
                lambda: task_solver_and_plot(tmp_root / "full", "03_T07_harmadrendu_erzekenyseg", ["compute_tal_t07_sensitivities.py"], "tal_t07_sensitivities_results.json", "plot_t07_figure.py", ["tal_t07_sensitivity_impact.png"], "03 T07 recomputation", 14400),
                lambda: task_solver_and_plot(tmp_root / "full", "06_multipulzar_2M_korlatok", ["compute_tal_multipulsar_2M_bounds.py"], "tal_multipulsar_2M_bounds_results.json", "plot_tal_multipulsar_2M.py", ["tal_multipulsar_2M_bounds.png"], "06 uncached TOV/BVP recomputation", 14400),
            ]
            (tmp_root / "full").mkdir()
            ok &= run_tasks(long_tasks, workers)

        if args.mutations:
            print("\n--- 6. Isolated mutation suites of all six modules ---")
            (tmp_root / "mut").mkdir()
            mut_root = tmp_root / "mut"
            mut_tasks: List[Callable[[], List[Tuple[str, bool, str]]]] = [lambda: task_01(mut_root, True)]
            for name in MUTATIONS:
                mut_tasks.append(lambda name=name: task_mutations(mut_root, name))
            mut_workers = args.mutation_jobs if args.mutation_jobs > 0 else 1
            print(f"Mutation suites side by side: {mut_workers}")
            ok &= run_tasks(mut_tasks, mut_workers)

    print("\n--- 7. Bundle unchanged after verification ---")
    ok &= verify_manifest(ROOT, "root (after verification)")[0]

    n_ok = sum(1 for _, o, _ in RESULTS if o)
    print(f"\nChecks passed: {n_ok}/{len(RESULTS)} | wall time {time.perf_counter() - t0:.1f}s")
    if ok and n_ok == len(RESULTS):
        print("VERIFICATION PASSED: all manifests, JSON gates and recomputations agree.")
        return 0
    print("VERIFICATION FAILED: see [FAIL] lines above.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
