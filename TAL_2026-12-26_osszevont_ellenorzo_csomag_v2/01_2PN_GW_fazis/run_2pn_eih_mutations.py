#!/usr/bin/env python3
"""Isolated scratch mutation suite for derive_and_verify_tal_2pn_eih.py.

Each mutation runs in a fresh temporary directory pre-seeded with a passing
tal_2pn_eih_results.json copy, and must exit with code 1, empty stderr, and
a fresh JSON containing all_passed=False.

License: CC BY-NC 4.0 International — (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
import concurrent.futures
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC_SCRIPT = HERE / "derive_and_verify_tal_2pn_eih.py"
SRC_JSON = HERE / "tal_2pn_eih_results.json"
LOG_PATH = HERE / "TAL_2PN_EIH_MUTATION_LOG_2026-12-26.txt"

MUTATIONS = [
    (
        "M1_GR_2PN_coeff",
        "Perturb 2PN GR kinetic coefficient 1/16 -> 3/32 in L2_st_half_circ",
        "sp.Rational(1, 16) * mA * vA**6",
        "sp.Rational(3, 32) * mA * vA**6",
    ),
    (
        "M2_ST_beta_sign",
        "Flip sign of b1_TAL (+1/2 -> -1/2)",
        "b1_TAL = sp.Rational(1, 2) * G**2 * be1 * q2**2 / (G_eff**2 * (1 + sig1))",
        "b1_TAL = -sp.Rational(1, 2) * G**2 * be1 * q2**2 / (G_eff**2 * (1 + sig1))",
    ),
    (
        "M3_drop_sigma2_worldline",
        "Drop sigma2_A term from worldline ln_m expansion",
        "+ sp.Rational(1, 2) * s2_A * lg**2",
        "+ 0 * s2_A * lg**2",
    ),
    (
        "M4_drop_1PN_CM_shift",
        "Zero out 1PN center-of-mass velocity shift dv1_sol",
        "dv1_sol = solve_linear(dL_ddv1_4, dv1)",
        "dv1_sol = sp.Integer(0)",
    ),
    (
        "M5_broken_contact_Ostrogradsky",
        "Flip sign of 2PN contact transformation delta_r_contact",
        "delta_r_contact = c2_acc * Gp * M * (r * Om)**2",
        "delta_r_contact = -c2_acc * Gp * M * (r * Om)**2",
    ),
    (
        "M6_broken_RouteB_Hamiltonian",
        "Flip sign of quadratic Legendre term in canonical 2PN Hamiltonian H_red",
        "+ sp.Rational(1, 2) * d2H_dOm2_0 * (eps**2 * Om1_sol)**2,",
        "- sp.Rational(1, 2) * d2H_dOm2_0 * (eps**2 * Om1_sol)**2,",
    ),
    (
        "M7_broken_first_law",
        "Corrupt Noether energy definition Om * dL/dOm - L -> 2 * Om * dL/dOm - L",
        "E_A = sub_r_Om(Om * sp.diff(L_harm_circ, Om) - L_harm_circ)",
        "E_A = sub_r_Om(2 * Om * sp.diff(L_harm_circ, Om) - L_harm_circ)",
    ),
    (
        "M8_NaN_overwrite_guard",
        "Inject NaN into G2_hc0.25 sigma2 benchmark with pre-existing passing JSON",
        '"sigma2": -6.372269448623888e-6,',
        '"sigma2": float("nan"),',
    ),
]


def run_one_mutation(item):
    mid, desc, old, new = item
    t0 = time.time()
    src_text = SRC_SCRIPT.read_text(encoding="utf-8")
    if old not in src_text:
        return {
            "id": mid,
            "desc": desc,
            "rejected": False,
            "reason": "patch_target_not_found",
            "wall_s": round(time.time() - t0, 3),
        }
    patched = src_text.replace(old, new, 1)
    with tempfile.TemporaryDirectory(prefix=f"tal_2pn_mut_{mid}_") as tmpdir:
        tmp = Path(tmpdir)
        script_dst = tmp / SRC_SCRIPT.name
        json_dst = tmp / SRC_JSON.name
        script_dst.write_text(patched, encoding="utf-8")
        # Pre-seed with passing JSON to verify clean overwrite on failure
        shutil.copy2(SRC_JSON, json_dst)

        proc = subprocess.run(
            [sys.executable, str(script_dst)],
            cwd=tmpdir,
            capture_output=True,
            text=True,
            timeout=180,
        )
        fresh = json.loads(json_dst.read_text(encoding="utf-8"))
        all_passed = fresh.get("all_passed", True)
        stderr_empty = (proc.stderr == "")
        failed_gates = []
        if "symbolic_gates" in fresh:
            for gk, gv in fresh["symbolic_gates"].items():
                for ck, cv in gv.items():
                    if not cv:
                        failed_gates.append(f"{gk}.{ck}")
        err_info = fresh.get("error")
        rejected = (proc.returncode == 1) and stderr_empty and (all_passed is False)
        return {
            "id": mid,
            "desc": desc,
            "rejected": rejected,
            "exit_code": proc.returncode,
            "stderr_empty": stderr_empty,
            "all_passed": all_passed,
            "failed_gates_count": len(failed_gates),
            "failed_gates_sample": failed_gates[:6],
            "error": err_info,
            "wall_s": round(time.time() - t0, 3),
        }


def main() -> int:
    if not SRC_JSON.exists():
        print("Missing baseline tal_2pn_eih_results.json; run derive_and_verify_tal_2pn_eih.py first.")
        return 1

    t0 = time.time()
    workers = min(8, len(MUTATIONS))
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        results = list(ex.map(run_one_mutation, MUTATIONS))
    wall_total = round(time.time() - t0, 2)

    rejected_count = sum(1 for r in results if r["rejected"])
    lines = [
        "TAL 2PN Conservative EIH — Isolated Scratch Mutation Log (2026-12-26)",
        f"Workers: {workers} | Total wall time: {wall_total:.2f} s | Rejected: {rejected_count}/{len(results)}",
        "=" * 88,
    ]
    for r in results:
        status = "REJECTED" if r["rejected"] else "UNEXPECTED_PASS"
        lines.append(
            f"[{status}] {r['id']}: {r['desc']} | exit={r.get('exit_code')} "
            f"stderr_empty={r.get('stderr_empty')} all_passed={r.get('all_passed')} "
            f"wall={r['wall_s']:.2f}s"
        )
        if r.get("failed_gates_count"):
            lines.append(
                f"   failed_gates ({r['failed_gates_count']}): {', '.join(r['failed_gates_sample'])}"
            )
        if r.get("error"):
            lines.append(f"   error: {r['error']['type']}: {r['error']['message']}")
    lines.append("=" * 88)

    LOG_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"MUTATION SUITE DONE: {rejected_count}/{len(results)} rejected in {wall_total:.2f}s")
    return 0 if rejected_count == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
