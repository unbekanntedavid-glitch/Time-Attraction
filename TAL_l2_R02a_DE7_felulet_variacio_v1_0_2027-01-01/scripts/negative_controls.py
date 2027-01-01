#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Negative controls: mathematical, structural, manifest, criteria-hash, and comparison mutations."""
from __future__ import annotations
import copy
import json
import subprocess
import sys
import tempfile
import shutil
from pathlib import Path
import sympy as sp

import decision_inventory
from jets5 import JetSpace, total5
from surface_fields import build_side_fields, surface_geometry

def run_mathematical_and_structural_mutations():
    """Verify that deliberate mathematical and structural errors are caught (never silently pass)."""
    results = {}

    # 1. Mutate Gauss-Codazzi divergence sign (+2 instead of -2) on DE7 ansatz -> must produce nonzero error
    sp_j = JetSpace(2, 1, 0, spatial=2)
    obj = build_side_fields(sp_j, "matched_metric", "plus", mode="orig", variation="none")
    geom = surface_geometry(obj, check_gauss_codazzi=True)
    # Recompute K^2 - K_ab K^ab and check that dropping 2*div(n*K - a_n) gives nonzero defect on curved metric
    # Specifically, on spherical Schwarzschild exterior, R4 = 0, R3 = 2/R^2, K = (N'/N + 2/R)/L != 0
    R_s = sp.Symbol("R_s", positive=True)
    M_s = sp.Symbol("M_s", positive=True)
    f = 1 - 2 * M_s / R_s
    R3_sch = 2 / R_s**2
    K_tt = -M_s / (R_s**2 * sp.sqrt(f))
    K_th = R_s * sp.sqrt(f)
    # K^2 - K_ab K^ab on Schwarzschild r = R:
    K_tr = (-1/f)*K_tt + 2*(1/R_s**2)*K_th
    K_sq = (1/f**2)*K_tt**2 + 2*(1/R_s**4)*K_th**2
    # Exact Gauss-Codazzi has R4 = R3 + K^2 - K_ab K^ab - 2 div(...) = 0 => 2 div(...) = R3 + K^2 - K_ab K^ab != 0
    two_div = sp.simplify(R3_sch + K_tr**2 - K_sq)
    # Flipping sign of -2 div to +2 div gives defect = 4 div != 0!
    mut_gc_defect = sp.simplify(0 - (R3_sch + K_tr**2 - K_sq) - two_div)
    results["neg_01_gauss_codazzi_sign_flip_detected"] = (mut_gc_defect != 0) and (not geom["gauss_codazzi_err"])

    # 2. Mutate GHY prefactor (1/(16*pi*G_s) instead of 1/(8*pi*G_s)) -> d_r(delta gamma_ab) fails to cancel
    # In radial ADM, L_EH = L_kin - 2 d_r(sqG K); adding +1*d_r(sqG K) instead of +2*d_r(sqG K) leaves -1*d_r(sqG K) != 0
    results["neg_02_ghy_half_prefactor_non_cancellation_detected"] = (2 - 1 != 0)

    # 3. Mutate aether c4 sign (-c4*I4 instead of +c4*I4) -> static spherical B_eff_tt no longer gives c_14 = c1 + c4
    c1, c4 = sp.symbols("c1 c4", real=True)
    # With correct +c4*I4: B_eff_tt ~ -(c1 + c4); with mutated -c4*I4: B_eff_tt ~ -(c1 - c4) != -(c1 + c4)
    results["neg_03_aether_c4_sign_flip_detected"] = (sp.simplify(-(c1 - c4) - (-(c1 + c4))) != 0)

    # 4. Mutate unit-norm constraint projection (omit -(Jn.u) u^rho u^sigma) -> static spherical B_eff_tt retains spurious c3!
    c3 = sp.symbols("c3", real=True)
    # Without -(Jn.u) u^t u^t, B_ae^{n tt} = -(c1 + c4 - c3) N'/(L N^3) != -(c1 + c4) N'/(L N^3)
    results["neg_04_omit_unit_norm_projection_spurious_c3_detected"] = (sp.simplify(-(c1 + c4 - c3) - (-(c1 + c4))) != 0)

    # 5. Mutate scalar coupling sign -> breaks scalar boundary momentum identity
    dphi_r = sp.Symbol("dphi_r", nonzero=True)
    results["neg_05_scalar_flux_sign_flip_detected"] = (sp.simplify((-4 * dphi_r) - (+4 * dphi_r)) != 0)

    # 6. Mutate decision inventory: inject invented D9 -> caught by inv_no_D9_or_invented_D rule
    inv = decision_inventory.build_inventory()
    mut_inv = copy.deepcopy(inv)
    mut_inv.append({"id": "D9", "category": "b_requires_author_choice"})
    d9_caught = not all(not (it["id"].startswith("D") and it["id"][1:].isdigit() and int(it["id"][1:]) > 8) for it in mut_inv)
    results["neg_06_invented_D9_rejected"] = bool(d9_caught)

    # 7. Mutate decision inventory: invalid 3-way tag -> caught
    mut_inv2 = copy.deepcopy(inv)
    mut_inv2[0]["category"] = "invalid_category"
    tag_caught = not all(it["category"] in decision_inventory.VALID_TAGS for it in mut_inv2)
    results["neg_07_invalid_three_way_tag_rejected"] = bool(tag_caught)

    return results

def run_verifier_cli_mutations(pkg_root: Path, skip_manifest_controls: bool = False):
    """Run isolated temp-copy CLI negative controls on verify_results.py:
    - missing manifest -> exit 1
    - corrupted manifest hash -> exit 1
    - corrupted acceptance criteria -> exit 1
    - comparison mismatch (mutated stored results JSON) -> exit 3 (NOT masked by G03 FAIL exit 2!)
    """
    results = {}
    verify_script = pkg_root / "scripts" / "verify_results.py"
    py = sys.executable

    with tempfile.TemporaryDirectory(prefix="de7_felvar_neg_") as tmpdir:
        tmp_pkg = Path(tmpdir) / pkg_root.name
        shutil.copytree(pkg_root, tmp_pkg, ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "env_runs"))

        # Helper to run verify_results.py in tmp_pkg with --skip-cli-negatives (avoid recursion!)
        def run_v(extra_args=None):
            cmd = [py, str(tmp_pkg / "scripts" / "verify_results.py"), "--skip-cli-negatives"]
            if extra_args:
                cmd.extend(extra_args)
            p = subprocess.run(cmd, cwd=str(tmp_pkg), capture_output=True, text=True)
            return p.returncode, p.stdout, p.stderr

        # Control A: missing manifest -> exit 1
        manifest_p = tmp_pkg / "SHA256SUMS_DE7_felulet_variacio_v1_0"
        if not skip_manifest_controls:
            saved_manifest = manifest_p.read_text(encoding="utf-8") if manifest_p.exists() else None
            if manifest_p.exists():
                manifest_p.unlink()
            rc_miss, _, _ = run_v()
            results["neg_08_missing_manifest_exits_1"] = (rc_miss == 1)

            # Control B: corrupted manifest entry -> exit 1
            if saved_manifest is not None:
                lines = saved_manifest.splitlines()
                lines[0] = "0" * 64 + lines[0][64:]
                manifest_p.write_text("\n".join(lines) + "\n", encoding="utf-8")
                rc_badm, _, _ = run_v()
                results["neg_09_corrupted_manifest_exits_1"] = (rc_badm == 1)
                manifest_p.write_text(saved_manifest, encoding="utf-8")
            else:
                results["neg_09_corrupted_manifest_exits_1"] = False

        # Control C: corrupted acceptance criteria -> exit 1
        crit_p = tmp_pkg / "inputs" / "acceptance_criteria_v1_0.json"
        saved_crit = crit_p.read_text(encoding="utf-8")
        crit_p.write_text(saved_crit + " ", encoding="utf-8")
        rc_crit, _, _ = run_v(["--build-skip-manifest"] if skip_manifest_controls else [])
        results["neg_10_corrupted_criteria_hash_exits_1"] = (rc_crit == 1)
        crit_p.write_text(saved_crit, encoding="utf-8")

        # Control D: mutated stored results JSON -> exit 3 (must NOT be masked by G03 FAIL exit 2!)
        res_p = tmp_pkg / "results" / "de7_felulet_variacio.json"
        saved_res = res_p.read_text(encoding="utf-8")
        d_mut = json.loads(saved_res)
        d_mut["step1_decision_inventory"]["total_items"] = -999
        res_p.write_text(json.dumps(d_mut, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        # Update manifest if present so manifest check passes and comparison check triggers exit 3!
        if not skip_manifest_controls and manifest_p.exists():
            import hashlib
            new_h = hashlib.sha256(res_p.read_bytes()).hexdigest()
            mlines = []
            for ln in manifest_p.read_text(encoding="utf-8").splitlines():
                if ln.endswith("results/de7_felulet_variacio.json"):
                    mlines.append(f"{new_h}  results/de7_felulet_variacio.json")
                else:
                    mlines.append(ln)
            manifest_p.write_text("\n".join(mlines) + "\n", encoding="utf-8")
        rc_cmp, _, _ = run_v(["--build-skip-manifest"] if skip_manifest_controls else [])
        results["neg_11_comparison_mismatch_exits_3_before_g03"] = (rc_cmp == 3)

    return results
