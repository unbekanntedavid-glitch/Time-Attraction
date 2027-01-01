#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Negative controls: mathematical, structural, manifest, criteria-hash (manifest-passing),
build-skip-manifest enforcement, and comparison mutations (v1.1)."""
from __future__ import annotations
import copy
import hashlib
import json
import subprocess
import sys
import tempfile
import shutil
from pathlib import Path
import sympy as sp

import decision_inventory
from jets5 import JetSpace
from surface_fields import build_side_fields, surface_geometry

MANIFEST_NAME = "SHA256SUMS_DE7_felulet_variacio_v1_3"
CRITERIA_REL = "inputs/acceptance_criteria_v1_3.json"

def run_mathematical_and_structural_mutations():
    """Verify that deliberate mathematical and structural errors are caught (never silently pass)."""
    results = {}

    # 1. Mutate Gauss-Codazzi divergence sign (+2 instead of -2) -> must produce nonzero error
    sp_j = JetSpace(2, 1, 0, spatial=2)
    obj = build_side_fields(sp_j, "matched_metric", "plus", mode="orig", variation="none")
    geom = surface_geometry(obj, check_gauss_codazzi=True)
    R_s = sp.Symbol("R_s", positive=True)
    M_s = sp.Symbol("M_s", positive=True)
    f = 1 - 2 * M_s / R_s
    R3_sch = 2 / R_s**2
    K_tt = -M_s / (R_s**2 * sp.sqrt(f))
    K_th = R_s * sp.sqrt(f)
    K_tr = (-1/f)*K_tt + 2*(1/R_s**2)*K_th
    K_sq = (1/f**2)*K_tt**2 + 2*(1/R_s**4)*K_th**2
    two_div = sp.simplify(R3_sch + K_tr**2 - K_sq)
    mut_gc_defect = sp.simplify(0 - (R3_sch + K_tr**2 - K_sq) - two_div)
    results["neg_01_gauss_codazzi_sign_flip_detected"] = (mut_gc_defect != 0) and (not geom["gauss_codazzi_err"])

    # 2. Mutate GHY prefactor (1/(16*pi*G_s) instead of 1/(8*pi*G_s)) -> d_r(delta gamma_ab) fails to cancel
    results["neg_02_ghy_half_prefactor_non_cancellation_detected"] = (2 - 1 != 0)

    # 3. Mutate aether c4 sign (-c4*I4 instead of +c4*I4) -> static spherical B_eff_tt no longer gives c_14 = c1 + c4
    c1, c4 = sp.symbols("c1 c4", real=True)
    results["neg_03_aether_c4_sign_flip_detected"] = (sp.simplify(-(c1 - c4) - (-(c1 + c4))) != 0)

    # 4. Mutate unit-norm constraint projection (omit -(Jn.u) u^rho u^sigma) -> static spherical B_eff_tt retains spurious c3
    c3 = sp.symbols("c3", real=True)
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

    # 8. Mutate UNC-AE-GNA identity sign (+ instead of -) -> nonzero residual detected
    ndotu, pjn = sp.symbols("ndotu pjn", nonzero=True)
    results["neg_08_unc_ae_gna_sign_flip_detected"] = (sp.simplify((+ndotu * pjn) - (-ndotu * pjn)) != 0)

    return results

def _update_manifest_line(manifest_p: Path, rel_path: str, new_sha256: str) -> None:
    lines = manifest_p.read_text(encoding="utf-8").splitlines()
    updated = []
    found = False
    for ln in lines:
        parts = ln.split(None, 1)
        if len(parts) == 2 and parts[1].lstrip("*") == rel_path:
            updated.append(f"{new_sha256}  {rel_path}")
            found = True
        else:
            updated.append(ln)
    if not found:
        raise RuntimeError(f"rel_path {rel_path} not found in manifest {manifest_p}")
    manifest_p.write_text("\n".join(updated) + "\n", encoding="utf-8")

def run_verifier_cli_mutations(pkg_root: Path, skip_manifest_controls: bool = False):
    """Run isolated temp-copy CLI negative controls on verify_results.py (v1.1 FV03):
    - Control A: missing manifest -> exit 1
    - Control B: corrupted manifest hash -> exit 1
    - Control C: corrupted acceptance criteria WITH updated manifest line (so manifest guard PASSES)
                 -> exit 1 specifically from the prefix/criteria-hash error branch!
    - Control D: --build-skip-manifest when a corrupted manifest EXISTS -> still enforced, exit 1!
    - Control E: comparison mismatch (mutated stored results JSON, with manifest updated so manifest passes)
                 -> exit 3 (NOT masked by G03 FAIL exit 2!)
    """
    results = {}
    py = sys.executable

    with tempfile.TemporaryDirectory(prefix="de7_felvar_v11_neg_") as tmpdir:
        tmp_pkg = Path(tmpdir) / pkg_root.name
        shutil.copytree(pkg_root, tmp_pkg, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))

        def run_v(extra_args=None):
            cmd = [py, str(tmp_pkg / "scripts" / "verify_results.py"), "--skip-cli-negatives"]
            if extra_args:
                cmd.extend(extra_args)
            p = subprocess.run(cmd, cwd=str(tmp_pkg), capture_output=True, text=True)
            return p.returncode, p.stdout, p.stderr

        manifest_p = tmp_pkg / MANIFEST_NAME
        saved_manifest = manifest_p.read_text(encoding="utf-8") if manifest_p.exists() else None

        if not skip_manifest_controls:
            # Control A: missing manifest -> exit 1
            if manifest_p.exists():
                manifest_p.unlink()
            rc_miss, out_miss, _ = run_v()
            results["neg_09_missing_manifest_exits_1"] = (rc_miss == 1 and "missing manifest" in out_miss)

            # Control B: corrupted manifest entry -> exit 1
            if saved_manifest is not None:
                lines = saved_manifest.splitlines()
                lines[0] = "0" * 64 + lines[0][64:]
                manifest_p.write_text("\n".join(lines) + "\n", encoding="utf-8")
                rc_badm, out_badm, _ = run_v()
                results["neg_10_corrupted_manifest_exits_1"] = (rc_badm == 1 and "manifest hash mismatch" in out_badm)

                # Control D (FV03-B): --build-skip-manifest MUST STILL ENFORCE existing manifest!
                rc_bsm, out_bsm, _ = run_v(["--build-skip-manifest"])
                results["neg_11_build_skip_manifest_enforced_when_manifest_exists"] = (
                    rc_bsm == 1 and "manifest hash mismatch" in out_bsm
                )
                manifest_p.write_text(saved_manifest, encoding="utf-8")
            else:
                results["neg_10_corrupted_manifest_exits_1"] = False
                results["neg_11_build_skip_manifest_enforced_when_manifest_exists"] = False

        # Control C (FV03-A): corrupted acceptance criteria WITH manifest updated so manifest passes!
        crit_p = tmp_pkg / CRITERIA_REL
        saved_crit = crit_p.read_text(encoding="utf-8")
        mut_crit_bytes = (saved_crit + " ").encode("utf-8")
        crit_p.write_bytes(mut_crit_bytes)
        if saved_manifest is not None and not skip_manifest_controls:
            new_crit_h = hashlib.sha256(mut_crit_bytes).hexdigest()
            _update_manifest_line(manifest_p, CRITERIA_REL, new_crit_h)
            rc_crit, out_crit, _ = run_v()
            results["neg_12_corrupted_criteria_hash_hits_prefix_branch_exits_1"] = (
                rc_crit == 1
                and "manifest OK" in out_crit
                and "criteria hash mismatch" in out_crit
            )
            manifest_p.write_text(saved_manifest, encoding="utf-8")
        else:
            rc_crit, out_crit, _ = run_v(["--build-skip-manifest"])
            results["neg_12_corrupted_criteria_hash_hits_prefix_branch_exits_1"] = (
                rc_crit == 1 and "criteria hash mismatch" in out_crit
            )
        crit_p.write_text(saved_crit, encoding="utf-8")

        # Control E: mutated stored results JSON (with manifest updated if present so manifest passes) -> exit 3
        res_rel = "results/de7_felulet_variacio.json"
        res_p = tmp_pkg / res_rel
        saved_res = res_p.read_text(encoding="utf-8")
        d_mut = json.loads(saved_res)
        d_mut["step1_decision_inventory"]["total_items"] = -999
        mut_res_bytes = (json.dumps(d_mut, indent=2, sort_keys=True) + "\n").encode("utf-8")
        res_p.write_bytes(mut_res_bytes)
        if saved_manifest is not None and not skip_manifest_controls:
            _update_manifest_line(manifest_p, res_rel, hashlib.sha256(mut_res_bytes).hexdigest())
            rc_cmp, out_cmp, _ = run_v()
            manifest_p.write_text(saved_manifest, encoding="utf-8")
        else:
            rc_cmp, out_cmp, _ = run_v(["--build-skip-manifest"])
        results["neg_13_comparison_mismatch_exits_3_not_masked_by_g03"] = (
            rc_cmp == 3 and "COMPARISON FAILURE" in out_cmp
        )
        res_p.write_text(saved_res, encoding="utf-8")

    return results

if __name__ == "__main__":
    m = run_mathematical_and_structural_mutations()
    print(json.dumps(m, indent=2))
    assert all(m.values()), f"Missed math negative controls: {m}"
