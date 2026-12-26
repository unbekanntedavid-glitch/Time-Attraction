#!/usr/bin/env python3
"""
F01 negative controls for the B01 direct-BVP diagnostic and the 06 production CLI.

Runs, in isolated temporary copies (package files are not modified):
  - the intact diagnostic:  python3 tal_b01_direct_bvp_diagnostic.py --verify-json --json-path ...
  - 7 diagnostic data corruptions on the same real CLI;
  - the intact 06 replay:   python3 compute_tal_multipulsar_2M_bounds.py --use-bvp-from ...
  - 1 finite production corruption on the real 06 CLI (SLy4 2.01 M_sun surviving
    benchmark star sigma_A multiplied by 10, stored checks/controls untouched).

A corruption counts as rejected only if the CLI exits non-zero (and, for 06, writes a
fresh JSON with all_passed = false).

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
from __future__ import annotations

import copy
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Callable, Dict, List

HERE = Path(__file__).resolve().parent
V2_ROOT = HERE.parent
DIAG_SCRIPT = HERE / "tal_b01_direct_bvp_diagnostic.py"
DIAG_JSON = HERE / "tal_b01_direct_bvp_diagnostic_results.json"
MOD06 = HERE.parent / "06_multipulzar_2M_korlatok" if (HERE.parent / "06_multipulzar_2M_korlatok").is_dir() else (HERE.parent / "csomag" / "06_multipulzar_2M_korlatok")
LOG = HERE / "tal_f01_negative_controls_log.txt"


def write_json(path: Path, obj: Any) -> None:
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def c1_kappa_nan(d: Dict[str, Any]) -> str:
    for s in d["surviving_benchmark_20_stars_direct_bvp"]:
        if s["eos"] == "SLy4" and abs(float(s["target_M_Msun"]) - 2.01) < 1e-6:
            s["kappa_A"] = float("nan")
            return "raw surviving benchmark star SLy4 2.01 M_sun: kappa_A -> NaN"
    raise RuntimeError("star not found")


def c2_all_sigma_zero(d: Dict[str, Any]) -> str:
    for s in d["surviving_benchmark_20_stars_direct_bvp"]:
        s["sigma_A"] = 0
    return "all 20 raw surviving benchmark stars: sigma_A -> 0"


def c3_duplicate_transfer_rows(d: Dict[str, Any]) -> str:
    t = d["sensitivity_coupling_transfer_20_stars"]
    t["per_star"] = [copy.deepcopy(t["per_star"][0]) for _ in range(20)]
    return "20 transfer rows replaced by the same single row (SLy4 1.20 M_sun) 20 times"


def c4_grid_mass_and_shooting(d: Dict[str, Any]) -> str:
    s = d["direct_bvp_grid"]["grid_slices"][20]
    s["M_Msun"] = 99
    s["rows"][3]["sigma_A_shooting"] = 99
    return (
        f"grid slice #20 ({s['eos']} {s['target_M_Msun']} M_sun, c14={s['c14']}): M_Msun -> 99 and "
        f"rows[3] (ratio {s['rows'][3]['ratio']}) sigma_A_shooting -> 99; stored summary maxima unchanged"
    )


def c5_stored_surviving_ratio(d: Dict[str, Any]) -> str:
    d["b01_controls"]["new_surviving_benchmark_1e-5_4e-6"]["by_eos"]["APR4"]["j1738"]["pdot_D_over_pdot_GR"] = 100
    return "stored surviving control APR4 J1738 pdot_D_over_pdot_GR -> 100; stored passes_* unchanged"


def c6_transfer_new_kappa(d: Dict[str, Any]) -> str:
    row = d["sensitivity_coupling_transfer_20_stars"]["per_star"][4]
    row["kappa_A"]["new_1e-5_4e-6"] = 123
    return f"transfer row #4 ({row['eos']} {row['target_M_Msun']} M_sun): raw new kappa_A -> 123"


def c7_excluded_sigma_zero(d: Dict[str, Any]) -> str:
    for s in d["excluded_control_16_stars_direct_bvp"]:
        s["sigma_A"] = 0
    return "all 16 raw excluded control stars: sigma_A -> 0; derived stored controls unchanged"


DIAG_CASES: List[Callable[[Dict[str, Any]], str]] = [
    c1_kappa_nan,
    c2_all_sigma_zero,
    c3_duplicate_transfer_rows,
    c4_grid_mass_and_shooting,
    c5_stored_surviving_ratio,
    c6_transfer_new_kappa,
    c7_excluded_sigma_zero,
]


def run_diag(json_path: Path) -> Dict[str, Any]:
    proc = subprocess.run(
        [sys.executable, "-B", str(DIAG_SCRIPT), "--verify-json", "--json-path", str(json_path)],
        cwd=str(HERE), capture_output=True, text=True, timeout=1800,
    )
    gates = {}
    for line in proc.stdout.splitlines():
        line = line.strip()
        if line.startswith("G") and ": passed=" in line:
            name, rest = line.split(":", 1)
            gates[name] = "passed=True" in rest
    return {"exit": proc.returncode, "gates": gates, "stdout": proc.stdout, "stderr": proc.stderr}


def run_comparator_unit_tests(log: Callable[[str], None]) -> bool:
    """8-case unit test for tal_b01_direct_bvp_diagnostic._derived_numeric_close (rtol=1e-12, atol=0.0)."""
    sys.path.insert(0, str(HERE))
    import tal_b01_direct_bvp_diagnostic as b01
    cmp_fn = b01._derived_numeric_close
    cases = [
        ("1_rounding_within_1e-15", cmp_fn(0.36509321875234246, 0.36509321875234263), True),
        ("2_finite_rel_err_gt_1e-12", cmp_fn(0.36509321875234246, 0.36509321875234246 * (1.0 + 2.0e-12)), False),
        ("3_exact_zero", cmp_fn(0.0, 0.0), True),
        ("4_zero_vs_tiny_nonzero", cmp_fn(0.0, 1.0e-300), False),
        ("5_bool_vs_int", (not cmp_fn(True, 1)) and (not cmp_fn(False, 0)) and cmp_fn(True, True), True),
        ("6_nan_rejected", (not cmp_fn(float("nan"), float("nan"))) and (not cmp_fn(float("nan"), 0.0)), True),
        ("7_inf_rejected", (not cmp_fn(float("inf"), float("inf"))) and (not cmp_fn(-float("inf"), -float("inf"))), True),
        ("8_tiny_scale_rel_err", (not cmp_fn(1.0e-20, 1.00001e-20)) and cmp_fn(1.0e-20, 1.0e-20 * (1.0 + 5.0e-13)), True),
    ]
    n_ok = 0
    for name, got, expected in cases:
        ok = (got is expected)
        n_ok += int(ok)
        log(f"[{'OK' if ok else 'FAIL'}] comparator case {name}: got={got} expected={expected}")
    log(f"Comparator unit tests passed: {n_ok}/{len(cases)}")
    return n_ok == len(cases)


def main() -> int:
    lines: List[str] = []
    ok_all = True

    def log(msg: str) -> None:
        lines.append(msg)
        print(msg, flush=True)

    log("F01 negative controls: B01 diagnostic --verify-json CLI and 06 --use-bvp-from CLI")
    log("License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)")
    ok_all &= run_comparator_unit_tests(log)
    base = json.loads(DIAG_JSON.read_text(encoding="utf-8"))

    with tempfile.TemporaryDirectory(prefix="tal_f01_neg_") as tmp:
        tmpd = Path(tmp)
        intact = tmpd / "intact.json"
        shutil.copy2(DIAG_JSON, intact)
        r = run_diag(intact)
        n_pass = sum(1 for v in r["gates"].values() if v)
        ok = r["exit"] == 0 and len(r["gates"]) == 5 and n_pass == 5
        ok_all &= ok
        log(f"[{'OK' if ok else 'FAIL'}] intact diagnostic: exit={r['exit']} gates={n_pass}/{len(r['gates'])} (expected exit 0, 5/5)")

        n_rej = 0
        for i, fn in enumerate(DIAG_CASES, 1):
            d = copy.deepcopy(base)
            desc = fn(d)
            p = tmpd / f"corruption_{i}.json"
            write_json(p, d)
            r = run_diag(p)
            failed = [k for k, v in r["gates"].items() if not v]
            rejected = r["exit"] != 0
            n_rej += int(rejected)
            ok_all &= rejected
            log(
                f"[{'REJECTED_OK' if rejected else 'NOT_REJECTED'}] diagnostic corruption {i}: {desc} || "
                f"exit={r['exit']} failed_gates={failed if failed else ('exception' if r['stderr'].strip() else [])}"
                + (f" stderr={r['stderr'].strip()[:200]}" if r["stderr"].strip() else "")
            )
        log(f"Diagnostic corruptions rejected: {n_rej}/{len(DIAG_CASES)}")

        # 06 production CLI
        for label, corrupt in (("intact", False), ("finite_corruption", True)):
            work = tmpd / f"m06_{label}"
            shutil.copytree(MOD06, work, ignore=shutil.ignore_patterns("__pycache__"))
            if corrupt:
                p = work / "inputs" / "tal_b01_direct_bvp_diagnostic_results.json"
                d = json.loads(p.read_text(encoding="utf-8"))
                for s in d["surviving_benchmark_20_stars_direct_bvp"]:
                    if s["eos"] == "SLy4" and abs(float(s["target_M_Msun"]) - 2.01) < 1e-6:
                        before = s["sigma_A"]
                        s["sigma_A"] = s["sigma_A"] * 10.0
                write_json(p, d)
            out = work / "tal_multipulsar_2M_bounds_results.json"
            proc = subprocess.run(
                [sys.executable, "-B", "compute_tal_multipulsar_2M_bounds.py", "--use-bvp-from", "tal_multipulsar_2M_bounds_results.json"],
                cwd=str(work), capture_output=True, text=True, timeout=7200,
            )
            fresh = json.loads(out.read_text(encoding="utf-8"))
            gs = fresh.get("gates_summary", {})
            if not corrupt:
                ok = proc.returncode == 0 and fresh.get("all_passed") is True and gs.get("gates_passed_count") == 10
                ok_all &= ok
                log(f"[{'OK' if ok else 'FAIL'}] intact 06 replay: exit={proc.returncode} all_passed={fresh.get('all_passed')} gates={gs.get('gates_passed_count')}/{gs.get('gates_total_count')} (expected exit 0, 10/10)")
            else:
                ok = proc.returncode != 0 and fresh.get("all_passed") is False
                ok_all &= ok
                audit = fresh.get("pulsar_bounds_by_eos", {}).get("SLy4", {}).get("surviving_benchmark_audit", {})
                log(
                    f"[{'REJECTED_OK' if ok else 'NOT_REJECTED'}] 06 finite production corruption 8: SLy4 2.01 M_sun surviving "
                    f"benchmark star sigma_A {before!r} -> {before * 10.0!r}; stored checks/controls untouched || "
                    f"exit={proc.returncode} fresh all_passed={fresh.get('all_passed')} "
                    f"gates={gs.get('gates_passed_count')}/{gs.get('gates_total_count')} "
                    f"gate_8_surviving_benchmark_allowed={gs.get('gate_8_surviving_benchmark_allowed')} "
                    f"recomputed_from_raw ratio_0348={audit.get('ratio_0348')} ratio_1738={audit.get('ratio_1738')}"
                )

    log("SUMMARY: " + ("ALL F01 NEGATIVE CONTROLS BEHAVE AS REQUIRED" if ok_all else "F01 NEGATIVE CONTROL FAILURE"))
    LOG.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
