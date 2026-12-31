#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""KA-2 combined level-2 x eps2 perturbed Israel and Einstein-aether junction conditions through O(v^6, s^2, eps2^1)."""
from __future__ import annotations
from fractions import Fraction as F
from multiprocessing import Pool
from jets5 import JetSpace
from surface_fields import build_side_fields, surface_geometry
from israel_level1 import compute_junction, JKEYS, Q_TYPE_LABEL, CONTINUOUS_LABEL

VARIATIONS = ("eps_r", "eps_rt", "Delta_tt", "all", "shift_eps_r")

def _enc(d):
    return {f"v{iv}_e{ie}_s{is_}": str(v) for (iv, ie, is_), v in sorted(d.items()) if v}

def _filter_s0(d):
    return {f"v{iv}_e{ie}": str(v) for (iv, ie, is_), v in sorted(d.items()) if v and is_ == 0 and ie <= 1}

def _filter_e0(d):
    return {f"v{iv}_e0_s{is_}": str(v) for (iv, ie, is_), v in sorted(d.items()) if v and ie == 0}

def _worker(task):
    cfg, var, mode, max_e = task
    sp = JetSpace(max_v=6, max_e=max_e, max_s=2, spatial=2)
    gp = surface_geometry(build_side_fields(sp, cfg, "plus", mode=mode, variation=var))
    gm = surface_geometry(build_side_fields(sp, cfg, "minus", mode=mode, variation=var))
    junc = compute_junction(sp, gp, gm)
    return cfg, var, mode, max_e, gp, gm, junc

def run(l1_result):
    configs = ("matched_metric", "general_jump")
    tasks = [(cfg, var, m, 1) for cfg in configs for var in VARIATIONS for m in ("orig", "tilde")]
    # Also run explicit eps2=0 spherical level-2 reduction on both configs for variation="all"
    tasks += [(cfg, "all", "orig", 0) for cfg in configs]
    with Pool(processes=min(6, len(tasks))) as pool:
        outputs = pool.map(_worker, tasks)
    grid = {(cfg, var, m, me): (gp, gm, junc) for cfg, var, m, me, gp, gm, junc in outputs}

    checks = {}
    records = {}

    for cfg in configs:
        l1_orig = l1_result["records"][cfg]["original"]
        records[cfg] = {}
        records[cfg]["quantity_label"] = Q_TYPE_LABEL if cfg == "general_jump" else CONTINUOUS_LABEL
        for var in VARIATIONS:
            gp_o, gm_o, jo = grid[(cfg, var, "orig", 1)]
            gp_t, gm_t, jt = grid[(cfg, var, "tilde", 1)]
            tag = f"l2_{cfg}_{var}"

            for m, (gp, gm) in (("orig", (gp_o, gm_o)), ("tilde", (gp_t, gm_t))):
                for sname, gside in (("plus", gp), ("minus", gm)):
                    checks[f"{tag}_{m}_{sname}_inverse"] = not gside["inv_err"]
                    checks[f"{tag}_{m}_{sname}_aether_norm"] = not bool(gside["u_norm_err"])
                    checks[f"{tag}_{m}_{sname}_normal_norm"] = not bool(gside["n_norm_err"])
                    checks[f"{tag}_{m}_{sname}_K_sym"] = not bool(gside["K_sym_err"])
                    checks[f"{tag}_{m}_{sname}_K_eq_divn"] = not bool(gside["K_vs_divn_err"])
                    checks[f"{tag}_{m}_{sname}_gauss_codazzi"] = not bool(gside["gauss_codazzi_err"])

            # Exact consistent covariance (same combined field configuration, orig vs tilde)
            checks[f"{tag}_consistent_jump_gamma_pb"] = jo["jump_gamma_pb"] == jt["jump_gamma_pb"]
            checks[f"{tag}_consistent_jump_K_ab_pb"] = jo["jump_K_ab_pb"] == jt["jump_K_ab_pb"]
            checks[f"{tag}_consistent_jump_K_trace"] = jo["jump_K_trace"] == jt["jump_K_trace"]
            checks[f"{tag}_consistent_S_ab_pb"] = jo["eight_pi_S_ab_pb"] == jt["eight_pi_S_ab_pb"]
            checks[f"{tag}_consistent_S_trace"] = jo["eight_pi_S_trace"] == jt["eight_pi_S_trace"]
            checks[f"{tag}_consistent_GHY_jump"] = jo["GHY_jump_density"] == jt["GHY_jump_density"]
            for k in JKEYS:
                checks[f"{tag}_consistent_jump_{k}_tan_pb"] = jo["jump_Jn_tan_pb"][k] == jt["jump_Jn_tan_pb"][k]
                checks[f"{tag}_consistent_jump_{k}_norm"] = jo["jump_Jn_norm"][k] == jt["jump_Jn_norm"][k]

            # Mandatory reduction #1: s = 0 reproduces level-1 through O(v^6, eps2^1)
            l1_K_e1 = {k: v for k, v in l1_orig["jump_K_trace"].items() if k.endswith("_e0") or k.endswith("_e1")}
            l1_GHY_e1 = {k: v for k, v in l1_orig["GHY_jump_density"].items() if k.endswith("_e0") or k.endswith("_e1")}
            l1_J1n_e1 = {k: v for k, v in l1_orig["jump_Jn_norm"]["J1"].items() if k.endswith("_e0") or k.endswith("_e1")}
            checks[f"{tag}_reduction_s0_K_trace"] = _filter_s0(jo["jump_K_trace"]) == l1_K_e1
            checks[f"{tag}_reduction_s0_GHY_jump"] = _filter_s0(jo["GHY_jump_density"]) == l1_GHY_e1
            checks[f"{tag}_reduction_s0_J1_norm"] = _filter_s0(jo["jump_Jn_norm"]["J1"]) == l1_J1n_e1

            if var == "all":
                # Mandatory reduction #2: eps2 = 0 reproduces spherical level-2 run (max_e=0)
                _, _, j_sph = grid[(cfg, "all", "orig", 0)]
                checks[f"{tag}_reduction_e0_K_trace"] = _filter_e0(jo["jump_K_trace"]) == _enc(j_sph["jump_K_trace"])
                checks[f"{tag}_reduction_e0_S_trace"] = _filter_e0(jo["eight_pi_S_trace"]) == _enc(j_sph["eight_pi_S_trace"])
                checks[f"{tag}_reduction_e0_GHY_jump"] = _filter_e0(jo["GHY_jump_density"]) == _enc(j_sph["GHY_jump_density"])
                checks[f"{tag}_reduction_e0_J1_norm"] = _filter_e0(jo["jump_Jn_norm"]["J1"]) == _enc(j_sph["jump_Jn_norm"]["J1"])
                # Confirm genuinely nonzero mixed s*eps2 and s^2*eps2 junction signals!
                checks[f"{tag}_mixed_s1_e1_K_trace_nonzero"] = any(ie == 1 and is_ == 1 for (_, ie, is_) in jo["jump_K_trace"])
                checks[f"{tag}_mixed_s2_e1_K_trace_nonzero"] = any(ie == 1 and is_ == 2 for (_, ie, is_) in jo["jump_K_trace"])
                checks[f"{tag}_mixed_s1_e1_J1_tan_t_nonzero"] = any(ie == 1 and is_ == 1 for (_, ie, is_) in jo["jump_Jn_tan_pb"]["J1"]["t"])

            # IJ-01 (v1.1): general_jump records store the S-labelled quantities under Q-type keys.
            q_type = (cfg == "general_jump")
            k_ab = "Q_ab_pb_formal_diagnostic" if q_type else "eight_pi_S_ab_pb"
            k_tr = "Q_trace_formal_diagnostic" if q_type else "eight_pi_S_trace"
            k_sq = "Q_sq_formal_diagnostic" if q_type else "eight_pi_S_sq"
            records[cfg][var] = dict(
                jump_gamma_pb={k: _enc(v) for k, v in jo["jump_gamma_pb"].items()},
                jump_K_ab_pb={k: _enc(v) for k, v in jo["jump_K_ab_pb"].items()},
                jump_K_trace=_enc(jo["jump_K_trace"]),
                **{k_ab: {k: _enc(v) for k, v in jo["eight_pi_S_ab_pb"].items()}},
                **{k_tr: _enc(jo["eight_pi_S_trace"])},
                **{k_sq: _enc(jo["eight_pi_S_sq"])},
                GHY_jump_density=_enc(jo["GHY_jump_density"]),
                jump_n_dot_u=_enc(jo["jump_n_dot_u"]),
                jump_Jn_tan_pb={jk: {c: _enc(v) for c, v in jo["jump_Jn_tan_pb"][jk].items()} for jk in JKEYS},
                jump_Jn_norm={jk: _enc(jo["jump_Jn_norm"][jk]) for jk in JKEYS},
                jump_Jn_u={jk: _enc(jo["jump_Jn_u"][jk]) for jk in JKEYS},
            )

    return dict(
        scope="KA-2 combined level-2 x eps2 perturbed Israel and Einstein-aether junction conditions through O(v^6, s^2, eps2^1). Quadratic s^2 entries are Taylor coefficients c (second derivative 2c).",
        reduction_caveat="The s=0 and eps2=0 reductions are necessary boundary checks; agreement on those axes does NOT by itself verify the mixed s*eps2 and s^2*eps2 coefficients.",
        records=records,
        checks=checks,
    )
