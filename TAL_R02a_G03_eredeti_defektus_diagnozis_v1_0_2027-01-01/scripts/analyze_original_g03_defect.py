#!/usr/bin/env python3
"""Read-only arithmetic on stored G03 diagnosis and G03-SC results.

Does not import the solver core, does not integrate an ODE or BVP, and does not
evaluate a dense interpolant. Stencil coordinates are obtained from the stored
peak coordinate t = ln(r) and the stored step h_t = 1e-3.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INP = ROOT / "inputs"
OUT = ROOT / "results" / "original_g03_defect_diagnostic_v1_0.json"

HT = 1e-3
THRESHOLD = 1e-8
R0 = 0.001
N_QUAD = 1000


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def max_record(indices, values, radii):
    if not indices:
        return {"n": 0, "max_abs": None, "index": None, "r_km": None}
    j = max(indices, key=lambda i: values[i])
    return {"n": len(indices), "max_abs": values[j], "index": j, "r_km": radii[j]}


def build() -> dict:
    diag = load(INP / "g03_diagnozis_results.json")
    ref = load(INP / "m5d_reference_star_v1_1.json")
    crit = load(INP / "acceptance_criteria_g03_diagnozis_v1_0.json")
    sc = load(INP / "sc_results" / "g03_sc_v1_1_results_primary_py3135.json")
    sc1 = load(INP / "sc_results" / "g03_sc_v1_1_results_sec1_py31216_np1264.json")
    sc2 = load(INP / "sc_results" / "g03_sc_v1_1_results_sec2_py3123_np1264.json")
    sc0 = load(INP / "sc_v1_0" / "g03_sc_results_primary_py3135.json")

    step1 = diag["step1_identification"]
    prof = diag["profile_n1000"]
    radii = prof["r_km"]
    fd = prof["fd4_ht1e3_unsplit"]
    dense = prof["exact_dense_unsplit"]
    pw = prof["exact_dense_pw_both"]
    onesided = prof["onesided_fd4_ht1e5_pw_both"]
    knots = []
    for i, k in enumerate(diag["eos_knots"], start=1):
        knots.append({
            "knot_index": i,
            "eos_boundary_index": k["eos_boundary_index"],
            "r_km": k["r_km"],
            "t_ln_r": k["t_ln_r"],
            "Gamma_outer_lower_density": k["Gamma_outer_lower_density"],
            "Gamma_inner_higher_density": k["Gamma_inner_higher_density"],
            "cs2_outer": k["cs2_outer"],
            "cs2_inner": k["cs2_inner"],
        })

    peak_idx = step1["peak_idx_in_ti_mid"]
    peak_t = step1["peak_t_ln_r"]
    peak_r = step1["peak_r_km"]
    k2 = knots[1]
    stencil = []
    for name, mult in (("t-2h", -2), ("t-h", -1), ("t", 0), ("t+h", 1), ("t+2h", 2)):
        t = peak_t + mult * HT
        r = math.exp(t)
        stencil.append({
            "label": name,
            "t_ln_r": t,
            "r_km": r,
            "side_of_knot2": "smaller_radius_side" if t < k2["t_ln_r"] else "larger_radius_side",
            "dt_minus_knot2": t - k2["t_ln_r"],
            "dr_m": (r - k2["r_km"]) * 1000.0,
            "state_value_stored": False,
        })

    R = step1["R_km"]
    t_edges = [math.log(R0)] + [k["t_ln_r"] for k in knots] + [math.log(R)]
    segments = []
    for s in range(6):
        a, b = t_edges[s], t_edges[s + 1]
        idxs = []
        for i, rr in enumerate(radii):
            t = math.log(rr)
            if s == 0:
                inside = t < b
            else:
                inside = (t > a) and (t < b)
            if inside:
                idxs.append(i)
        segments.append({
            "segment": s + 1,
            "t_left": a,
            "t_right": b,
            "width_t": b - a,
            "n_original_profile_points": len(idxs),
            "fd4_ht1e3_unsplit": max_record(idxs, fd, radii),
            "exact_dense_unsplit": max_record(idxs, dense, radii),
            "exact_dense_pw_both": max_record(idxs, pw, radii),
            "onesided_fd4_ht1e5_pw_both": max_record(idxs, onesided, radii),
        })

    straddle = []
    nonstraddle = []
    for i, rr in enumerate(radii):
        t = math.log(rr)
        hit = [k["knot_index"] for k in knots if (t - 2.0 * HT) <= k["t_ln_r"] <= (t + 2.0 * HT)]
        (straddle if hit else nonstraddle).append(i)

    knot_sides = []
    for k in knots:
        kt = k["t_ln_r"]
        left_near = [i for i, rr in enumerate(radii) if math.log(rr) < kt]
        right_near = [i for i, rr in enumerate(radii) if math.log(rr) > kt]
        left_win = [i for i, rr in enumerate(radii) if (kt - 2.0 * HT) <= math.log(rr) < kt]
        right_win = [i for i, rr in enumerate(radii) if kt < math.log(rr) <= (kt + 2.0 * HT)]

        def nearest(idxs, side):
            if not idxs:
                return {"available": False, "side": side}
            i = idxs[-1] if side == "smaller_radius_side" else idxs[0]
            t = math.log(radii[i])
            return {
                "available": True,
                "side": side,
                "index": i,
                "r_km": radii[i],
                "t_ln_r": t,
                "dt_minus_knot": t - kt,
                "dr_m": (radii[i] - k["r_km"]) * 1000.0,
                "fd4_ht1e3_unsplit_abs": fd[i],
                "exact_dense_unsplit_abs": dense[i],
                "exact_dense_pw_both_abs": pw[i],
                "onesided_fd4_ht1e5_pw_both_abs": onesided[i],
                "signed_component_residual_stored": False,
            }

        knot_sides.append({
            "knot_index": k["knot_index"],
            "r_km": k["r_km"],
            "t_ln_r": kt,
            "points_within_2ht_smaller_radius_side": max_record(left_win, fd, radii),
            "points_within_2ht_larger_radius_side": max_record(right_win, fd, radii),
            "nearest_sample_smaller_radius_side": nearest(left_near, "smaller_radius_side"),
            "nearest_sample_larger_radius_side": nearest(right_near, "larger_radius_side"),
        })

    # Original interior grid nodes excluded by ti[4:-4].
    dt = (math.log(R) - math.log(R0)) / N_QUAD
    excluded = []
    for j in list(range(0, 4)) + list(range(N_QUAD - 3, N_QUAD)):
        t = math.log(R0) + j * dt
        excluded.append({"ti_index": j, "t_ln_r": t, "r_km": math.exp(t), "end": "origin" if j < 4 else "surface"})
    surface_node = {"ti_index": N_QUAD, "t_ln_r": math.log(R), "r_km": R, "evaluated_by_original_interior_defect": False}

    last = len(radii) - 1
    counts = {
        "n_profile": len(fd),
        "above_1e-8": sum(v > 1e-8 for v in fd),
        "above_1e-9": sum(v > 1e-9 for v in fd),
        "above_1e-10": sum(v > 1e-10 for v in fd),
        "median_abs": sorted(fd)[len(fd) // 2],
        "peak_share_of_sum": fd[peak_idx] / sum(fd),
    }

    def sc_block(d):
        return {
            "environment": d["environment"]["env_label"],
            "base_bg_rtol": d["config"]["base_bg_rtol"],
            "P01_recorded_value": d["P01"]["recorded_value"],
            "P01_recorded_status": d["P01"]["recorded_status"],
            "P01_unsplit_repro_value": d["P01"]["unsplit_repro_value"],
            "P02_pass": d["P02"]["pass"],
            "P02_max_int_smooth": d["P02"]["max_int_smooth"],
            "P02_max_knot_limits": d["P02"]["max_knot_limits"],
            "P02_max_ext": d["P02"]["max_ext"],
            "P02_n_interior": d["P02"]["n_interior"],
            "P02_n_knot_limits": d["P02"]["n_knot_limits"],
            "P02_n_exterior": d["P02"]["n_exterior"],
            "P03_pass": d["P03"]["pass"],
            "P03_h_t": d["P03"]["h_t"],
            "P03_max_fd4_overall": d["P03"]["max_fd4_overall"],
            "P03_sampling_method": d["P03"]["sampling_method"],
            "P04_max_knot_continuity": d["P04"]["max_knot_continuity"],
            "P04_surface_match_res": d["P04"]["surface_match_res"],
            "P06_pass": d["P06"]["pass"],
            "P06_dR_rel": d["P06"]["dR_rel_vs_unsplit"],
            "P06_dM_rel": d["P06"]["dM_rel_vs_unsplit"],
            "P06_db1_rel": d["P06"]["db1_rel_vs_unsplit"],
            "candidate_run_outcome": d["status_statement"]["candidate_run_outcome"],
            "original_g03": d["status_statement"]["original_g03"],
        }

    kink = diag["step3f_kink_theory"][1]
    original_value = ref["reference_calibrated"]["shooting_pointwise_ode_defect"]

    out = {
        "schema": "TAL_R02a_original_G03_defect_diagnostic_v1_0",
        "version": "1.0",
        "date": "2027-01-01",
        "analysis_mode": "read_only_stored_data_arithmetic",
        "solver_or_ode_or_bvp_run": False,
        "dense_interpolant_evaluated": False,
        "input_sha256": {
            "inputs/g03_diagnozis_results.json": sha256(INP / "g03_diagnozis_results.json"),
            "inputs/acceptance_criteria_g03_diagnozis_v1_0.json": sha256(INP / "acceptance_criteria_g03_diagnozis_v1_0.json"),
            "inputs/tal_sgr_bvp_core.py": sha256(INP / "tal_sgr_bvp_core.py"),
            "inputs/m5d_reference_star_v1_1.json": sha256(INP / "m5d_reference_star_v1_1.json"),
            "inputs/sc_results/g03_sc_v1_1_results_primary_py3135.json": sha256(INP / "sc_results" / "g03_sc_v1_1_results_primary_py3135.json"),
            "inputs/sc_v1_0/g03_sc_results_primary_py3135.json": sha256(INP / "sc_v1_0" / "g03_sc_results_primary_py3135.json"),
        },
        "original_g03": {
            "metric": "shooting_pointwise_ode_defect",
            "value": original_value,
            "threshold": THRESHOLD,
            "status": "FAIL",
            "ratio_to_threshold": original_value / THRESHOLD,
            "diagnosis_repro_value": step1["repro_value"],
            "diagnosis_repro_abs_diff": step1["repro_abs_diff"],
            "criteria_expected_value": crit["immutable_originals"]["inherited_g03_expected_value"],
            "ht": HT,
            "n_quad": ref["reference_calibrated"]["n_quad"],
            "tol": ref["reference_calibrated"]["tol"],
            "rmax_over_R": ref["reference_calibrated"]["rmax_over_R"],
            "method": ref["reference_calibrated"]["method"],
            "r0_km": R0,
            "R_km": R,
            "norm": "unnormalised absolute maximum over 4 components and interior plus exterior samples",
        },
        "peak": {
            "index_in_ti_mid": peak_idx,
            "profile_argmax": max(range(len(fd)), key=lambda i: fd[i]),
            "profile_max": fd[peak_idx],
            "t_ln_r": peak_t,
            "r_km": peak_r,
            "component": step1["peak_component"],
            "signed_residual_stored": False,
            "signed_residual": None,
            "signed_residual_status": "not evaluated: stored profile is an absolute value, and the dense interpolant is not stored",
            "nearest_knot_index": step1["nearest_knot_index"],
            "nearest_knot_r_km": step1["nearest_knot_r_km"],
            "distance_to_knot2_m": step1["distance_to_knot2_m"],
            "dt_peak_minus_knot2": peak_t - k2["t_ln_r"],
            "exact_dense_at_peak_idx": step1["exact_dense_at_peak_idx"],
            "stencil": stencil,
            "stencil_crosses_knot2": stencil[0]["t_ln_r"] < k2["t_ln_r"] < stencil[-1]["t_ln_r"],
            "stencil_state_values": "not stored and not evaluated",
        },
        "profile_counts": counts,
        "stencil_classification": {
            "points_whose_closed_stencil_contains_an_eos_knot": max_record(straddle, fd, radii),
            "straddle_indices": straddle,
            "points_whose_closed_stencil_contains_no_eos_knot": max_record(nonstraddle, fd, radii),
        },
        "segments": segments,
        "knot_sides": knot_sides,
        "surface": {
            "R_km": R,
            "surface_grid_node_in_original_defect_sample": False,
            "last_interior_profile_index": last,
            "last_interior_profile_r_km": radii[last],
            "last_interior_profile_fd4_abs": fd[last],
            "last_interior_profile_dense_abs": dense[last],
            "distance_last_profile_to_surface_m": (R - radii[last]) * 1000.0,
            "dt_last_profile_to_surface": math.log(radii[last]) - math.log(R),
            "excluded_original_grid_nodes": excluded,
            "surface_node": surface_node,
            "note": "The original interior defect uses ti[4:-4], so the four nodes nearest the origin and the four nodes nearest the surface are not defect samples. The surface node itself is not an original G03 defect sample.",
        },
        "exterior": {
            "orig_fd4_ext_max": step1["orig_fd4_ext_max"],
            "exact_dense_ext_max": step1["exact_dense_ext_max"],
            "profile_stored": False,
            "note": "Only exterior maxima are stored. An exterior profile is not available.",
        },
        "stored_diagnosis_controls": {
            "grid_sweep": diag["step2a_grid_sweep"],
            "ht_sweep": diag["step2b_ht_sweep"],
            "tol_sweep": diag["step2c_tol_sweep"],
            "max_step_sweep": diag["step2d_max_step_sweep"],
            "pw_shooting_only": diag["step3a_pw_shooting_only"],
            "pw_both": diag["step3b_pw_both"],
            "near_knot_scan": diag["step3e_near_knot_scan"],
            "kink_theory_knot2": kink,
            "kink_prediction_relative_difference_vs_peak": abs(kink["pred_fd4_at_peak_t_ht1e3"] - original_value) / original_value,
        },
        "g03_sc": {
            "v1_0_primary": sc_block(sc0),
            "v1_1_primary": sc_block(sc),
            "v1_1_sec1": sc_block(sc1),
            "v1_1_sec2": sc_block(sc2),
        },
        "knots": knots,
    }
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-stored", action="store_true")
    args = ap.parse_args()
    built = build()
    if args.check_stored:
        if not OUT.exists():
            print("missing stored output", OUT.relative_to(ROOT))
            return 1
        stored = load(OUT)
        if stored != built:
            print("stored output differs from recomputed stored-data arithmetic")
            return 2
        if built["original_g03"]["value"] != 0.0006336400706937403:
            print("unexpected original value")
            return 3
        if built["peak"]["profile_argmax"] != 987:
            print("unexpected peak index")
            return 3
        print("stored-data check passed")
        print("original G03 remains FAIL:", built["original_g03"]["value"], ">", built["original_g03"]["threshold"])
        print("peak distance to knot 2 (m):", built["peak"]["distance_to_knot2_m"])
        print("stencil crosses knot 2:", built["peak"]["stencil_crosses_knot2"])
        return 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(built, indent=2) + "\n", encoding="utf-8")
    print("wrote", OUT.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
