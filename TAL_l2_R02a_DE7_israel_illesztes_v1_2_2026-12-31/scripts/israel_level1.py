#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""KA-2 level-1 perturbed Israel and Einstein-aether junction conditions through O(v^6, eps2^2)."""
from __future__ import annotations
from fractions import Fraction as F
from multiprocessing import Pool
from jets5 import JetSpace, total5
from surface_fields import build_side_fields, surface_geometry, profile_spec, R_REF, N0_REF, M_REF, SIN_TH0

Q_TYPE_LABEL = dict(
    induced_metric_jump="nonzero ([gamma_tth] v1_e0 = 1/25 in level-1 general_jump)",
    stored_keys="Q_ab_pb_formal_diagnostic, Q_trace_formal_diagnostic, Q_sq_formal_diagnostic",
    definition="Q_ab = -([K_ab] - ((gamma^+_ab + gamma^-_ab)/2)[K]); same algebraic expression and same numeric values as the v1.0 eight_pi_S entries of this record",
    interpretation="Q-type formal diagnostic only; NOT an Israel surface stress-energy, because [gamma_ab] != 0 means the two sides share no induced metric, so the standard Israel thin-shell prerequisite is not met (even within bare EH+GHY)",
    trace_prescription="Q_trace = bar_gi3^{ab} Q_ab and Q_sq = Q_ab Q^{ab} use bar_gi3 = average of the two inverse induced metrics, (gamma^{+ ab} + gamma^{- ab})/2, which is not the inverse of the averaged metric; the trace and square are diagnostics of this algebraic prescription",
)
CONTINUOUS_LABEL = dict(
    induced_metric_jump="zero (continuous induced metric)",
    stored_keys="eight_pi_S_ab_pb, eight_pi_S_trace, eight_pi_S_sq",
    interpretation="bare EH+GHY Israel surface stress-energy diagnostic 8*pi*S_ab = -([K_ab] - gamma_ab[K]) for continuous induced metric; conditional on the prescribed off-shell profiles",
)

R3 = range(3)
R4 = range(4)
COMP3 = ((0, 0, "tt"), (0, 1, "tth"), (1, 1, "thth"), (2, 2, "phph"))
VEC3 = ((0, "t"), (1, "th"), (2, "ph"))
JKEYS = ("J1", "J2", "J3", "J4")

def _enc(d):
    return {f"v{iv}_e{ie}": str(v) for (iv, ie, is_), v in sorted(d.items()) if v and is_ == 0}

def _diff(a, b):
    keys = set(a) | set(b)
    return {k: a.get(k, F(0)) - b.get(k, F(0)) for k in keys if a.get(k, F(0)) - b.get(k, F(0))}

def compute_junction(sp: JetSpace, gp, gm):
    """Assemble two-sided junction quantities from exterior (+) and interior (-) surface geometries."""
    # Induced metric jump & average.
    # IJ-01 (v1.1): when [gamma_ab] == 0 (continuous induced metric) the expression below is the bare
    # EH+GHY Israel surface stress 8*pi*S_ab. When [gamma_ab] != 0 (general_jump) the same algebraic
    # expression is only a Q-type formal diagnostic Q_ab = -([K_ab] - ((gamma^+ + gamma^-)/2)[K]);
    # it is NOT an Israel surface stress, because the two sides share no induced metric.
    j_gam = [[gp["gam"][a][b] - gm["gam"][a][b] for b in R3] for a in R3]
    j_gam_pb = [[gp["gam_pb"][a][b] - gm["gam_pb"][a][b] for b in R3] for a in R3]
    bar_gam = [[(gp["gam"][a][b] + gm["gam"][a][b]) * F(1, 2) for b in R3] for a in R3]
    bar_gam_pb = [[(gp["gam_pb"][a][b] + gm["gam_pb"][a][b]) * F(1, 2) for b in R3] for a in R3]
    bar_gi3 = [[(gp["gi3"][a][b] + gm["gi3"][a][b]) * F(1, 2) for b in R3] for a in R3]

    # Extrinsic curvature jump [K_ab] = K^+_ab - K^-_ab, [K] = K^+ - K^-
    j_Kab = [[gp["K_ab"][a][b] - gm["K_ab"][a][b] for b in R3] for a in R3]
    j_Kab_pb = [[gp["K_ab_pb"][a][b] - gm["K_ab_pb"][a][b] for b in R3] for a in R3]
    j_K = gp["K_tr"] - gm["K_tr"]

    # Implied surface stress-energy 8*pi*S_ab = -([K_ab] - bar_gamma_ab * [K])
    S8 = [[-(j_Kab[a][b] - bar_gam[a][b] * j_K) for b in R3] for a in R3]
    S8_pb = [[-(j_Kab_pb[a][b] - bar_gam_pb[a][b] * j_K) for b in R3] for a in R3]

    # Scalar trace = bar_gi3^{ab} * (expression)_ab and square; bar_gi3 = average of the two INVERSE
    # induced metrics (gp["gi3"] + gm["gi3"])/2, not the inverse of the averaged metric bar_gam.
    # For [gamma_ab] != 0 the trace/square are diagnostics of this algebraic prescription (IJ-01).
    S8_tr = total5(sp, (bar_gi3[a][b] * S8[a][b] for a in R3 for b in R3 if bar_gi3[a][b] and S8[a][b]))
    S8_up = [[total5(sp, (bar_gi3[a][c] * S8[c][b] for c in R3 if bar_gi3[a][c] and S8[c][b])) for b in R3] for a in R3]
    S8_sq = total5(sp, (S8_up[a][b] * S8_up[b][a] for a in R3 for b in R3 if S8_up[a][b] and S8_up[b][a]))

    # GHY boundary action jump density: L_GHY_jump = (K^- - K^+) * sqrt(|bar_gamma|) = -[K]*sqrt(|gamma|)
    # (Using each side's own sqrt(|gamma|): K^- sqrt(|gamma^-|) - K^+ sqrt(|gamma^+|), matching two-sided GHY)
    GHY_jump = gm["GHY_density"] - gp["GHY_density"]

    # Aether jumps: [u^mu], [n_mu u^mu], [J^{(k)}_{n, a}], [n^mu J^{(k)}_{n, mu}], [u^mu J^{(k)}_{n, mu}]
    j_u = [gp["u"][m] - gm["u"][m] for m in R4]
    j_nu = gp["nu_sc"] - gm["nu_sc"]
    j_Jn_tan_pb = {k: [gp["Jn_tan_pb"][k][a] - gm["Jn_tan_pb"][k][a] for a in R3] for k in JKEYS}
    j_Jn_norm = {k: gp["Jn_norm"][k] - gm["Jn_norm"][k] for k in JKEYS}
    j_Jn_u = {k: gp["Jn_u"][k] - gm["Jn_u"][k] for k in JKEYS}

    return dict(
        jump_gamma_pb={name: j_gam_pb[a][b].point() for a, b, name in COMP3},
        jump_K_ab_pb={name: j_Kab_pb[a][b].point() for a, b, name in COMP3},
        jump_K_trace=j_K.point(),
        eight_pi_S_ab_pb={name: S8_pb[a][b].point() for a, b, name in COMP3},
        eight_pi_S_trace=S8_tr.point(),
        eight_pi_S_sq=S8_sq.point(),
        GHY_jump_density=GHY_jump.point(),
        jump_u={f"u{m}": j_u[m].point() for m in R4},
        jump_n_dot_u=j_nu.point(),
        jump_Jn_tan_pb={k: {name: j_Jn_tan_pb[k][a].point() for a, name in VEC3} for k in JKEYS},
        jump_Jn_norm={k: j_Jn_norm[k].point() for k in JKEYS},
        jump_Jn_u={k: j_Jn_u[k].point() for k in JKEYS},
    )

def _worker(task):
    cfg, mode = task
    sp = JetSpace(max_v=6, max_e=2, max_s=0, spatial=2)
    gp = surface_geometry(build_side_fields(sp, cfg, "plus", mode=mode))
    gm = surface_geometry(build_side_fields(sp, cfg, "minus", mode=mode))
    junc = compute_junction(sp, gp, gm)
    return cfg, mode, gp, gm, junc

def run():
    configs = ("flat_limit", "schwarzschild_limit", "spherical_shell_exact", "matched_metric", "general_jump")
    tasks = [(cfg, m) for cfg in configs for m in ("orig", "tilde", "naive")]
    with Pool(processes=min(6, len(tasks))) as pool:
        outputs = pool.map(_worker, tasks)
    grid = {(cfg, m): (gp, gm, junc) for cfg, m, gp, gm, junc in outputs}

    checks = {}
    records = {}

    for cfg in configs:
        gp_o, gm_o, jo = grid[(cfg, "orig")]
        gp_t, gm_t, jt = grid[(cfg, "tilde")]
        gp_n, gm_n, jn = grid[(cfg, "naive")]

        # Fundamental geometric & Gauss-Codazzi checks on both sides for orig & tilde
        for m, (gp, gm, _) in (("orig", (gp_o, gm_o, jo)), ("tilde", (gp_t, gm_t, jt))):
            for sname, gside in (("plus", gp), ("minus", gm)):
                checks[f"l1_{cfg}_{m}_{sname}_inverse"] = not gside["inv_err"]
                checks[f"l1_{cfg}_{m}_{sname}_aether_norm"] = not bool(gside["u_norm_err"])
                checks[f"l1_{cfg}_{m}_{sname}_normal_norm"] = not bool(gside["n_norm_err"])
                checks[f"l1_{cfg}_{m}_{sname}_normal_orth"] = not bool(gside["n_orth_err"])
                checks[f"l1_{cfg}_{m}_{sname}_K_sym"] = not bool(gside["K_sym_err"])
                checks[f"l1_{cfg}_{m}_{sname}_K_eq_divn"] = not bool(gside["K_vs_divn_err"])
                checks[f"l1_{cfg}_{m}_{sname}_gauss_codazzi"] = not bool(gside["gauss_codazzi_err"])

        # Exact consistent level-1 invariance (scalars) & 3D tensor covariance (pulled back to orig surface coords)
        checks[f"l1_{cfg}_consistent_jump_gamma_pb"] = jo["jump_gamma_pb"] == jt["jump_gamma_pb"]
        checks[f"l1_{cfg}_consistent_jump_K_ab_pb"] = jo["jump_K_ab_pb"] == jt["jump_K_ab_pb"]
        checks[f"l1_{cfg}_consistent_jump_K_trace"] = jo["jump_K_trace"] == jt["jump_K_trace"]
        checks[f"l1_{cfg}_consistent_S_ab_pb"] = jo["eight_pi_S_ab_pb"] == jt["eight_pi_S_ab_pb"]
        checks[f"l1_{cfg}_consistent_S_trace"] = jo["eight_pi_S_trace"] == jt["eight_pi_S_trace"]
        checks[f"l1_{cfg}_consistent_S_sq"] = jo["eight_pi_S_sq"] == jt["eight_pi_S_sq"]
        checks[f"l1_{cfg}_consistent_GHY_jump"] = jo["GHY_jump_density"] == jt["GHY_jump_density"]
        checks[f"l1_{cfg}_consistent_jump_n_dot_u"] = jo["jump_n_dot_u"] == jt["jump_n_dot_u"]
        for k in JKEYS:
            checks[f"l1_{cfg}_consistent_jump_{k}_tan_pb"] = jo["jump_Jn_tan_pb"][k] == jt["jump_Jn_tan_pb"][k]
            checks[f"l1_{cfg}_consistent_jump_{k}_norm"] = jo["jump_Jn_norm"][k] == jt["jump_Jn_norm"][k]
            checks[f"l1_{cfg}_consistent_jump_{k}_u"] = jo["jump_Jn_u"][k] == jt["jump_Jn_u"][k]

        # Exact limiting controls
        if cfg in ("flat_limit", "schwarzschild_limit"):
            all_zero = (
                all(not v for v in jo["jump_gamma_pb"].values())
                and all(not v for v in jo["jump_K_ab_pb"].values())
                and not jo["jump_K_trace"]
                and all(not v for v in jo["eight_pi_S_ab_pb"].values())
                and all(not v for v in jo["jump_u"].values())
                and all(not v for k in JKEYS for v in jo["jump_Jn_tan_pb"][k].values())
            )
            checks[f"l1_{cfg}_all_jumps_identically_zero"] = all_zero

        if cfg == "spherical_shell_exact":
            sp_p = profile_spec(cfg, "plus")
            sp_m = profile_spec(cfg, "minus")
            N0, Np, Nmp = sp_p["N"][0], sp_p["N"][1], sp_m["N"][1]
            Lp, Lm = sp_p["L"][0], sp_m["L"][0]
            exp_S8_tt = -2 * N0 * N0 / R_REF * (1 / Lp - 1 / Lm)
            exp_S8_thth = R_REF * R_REF * ((Np / Lp - Nmp / Lm) / N0 + (1 / Lp - 1 / Lm) / R_REF)
            exp_S8_phph = exp_S8_thth * SIN_TH0 * SIN_TH0
            checks["l1_spherical_shell_continuous_gamma"] = all(not v for v in jo["jump_gamma_pb"].values())
            checks["l1_spherical_shell_exact_S8_tt"] = jo["eight_pi_S_ab_pb"]["tt"].get((0, 0, 0), F(0)) == exp_S8_tt
            checks["l1_spherical_shell_exact_S8_thth"] = jo["eight_pi_S_ab_pb"]["thth"].get((0, 0, 0), F(0)) == exp_S8_thth
            checks["l1_spherical_shell_exact_S8_phph"] = jo["eight_pi_S_ab_pb"]["phph"].get((0, 0, 0), F(0)) == exp_S8_phph
            # Static spherical aether flux: only J3_{n,t} = N'/L is nonzero!
            exp_jJ3_t = Np / Lp - Nmp / Lm
            checks["l1_spherical_shell_exact_J3_t"] = jo["jump_Jn_tan_pb"]["J3"]["t"].get((0, 0, 0), F(0)) == exp_jJ3_t
            checks["l1_spherical_shell_static_J1_J2_J4_zero"] = (
                not jo["jump_Jn_tan_pb"]["J1"]["t"] and not jo["jump_Jn_tan_pb"]["J2"]["t"] and not jo["jump_Jn_tan_pb"]["J4"]["t"]
            )

        if cfg == "matched_metric":
            checks["l1_matched_metric_continuous_gamma_all_orders"] = all(not v for v in jo["jump_gamma_pb"].values())
            checks["l1_matched_metric_continuous_u_all_orders"] = all(not v for v in jo["jump_u"].values())
            checks["l1_matched_metric_nonzero_S_ab"] = bool(jo["eight_pi_S_ab_pb"]["thth"])

        if cfg == "general_jump":
            # Naive O(v^3) truncation must produce nonzero defects in K_trace, S_ab, GHY_jump, and aether flux at O(v^6, eps2^{0,1,2})
            dK_naive = _diff(jn["jump_K_trace"], jo["jump_K_trace"])
            dGHY_naive = _diff(jn["GHY_jump_density"], jo["GHY_jump_density"])
            dJ1_naive = _diff(jn["jump_Jn_norm"]["J1"], jo["jump_Jn_norm"]["J1"])
            checks["l1_general_jump_naive_K_trace_defect_nonzero"] = bool(dK_naive)
            checks["l1_general_jump_naive_K_trace_e2_defect_nonzero"] = any(ie == 2 for (_, ie, _) in dK_naive)
            checks["l1_general_jump_naive_GHY_jump_defect_nonzero"] = bool(dGHY_naive)
            checks["l1_general_jump_naive_J1_norm_defect_nonzero"] = bool(dJ1_naive)
            checks["l1_general_jump_gamma_jump_nonzero"] = bool(jo["jump_gamma_pb"]["tt"])

        # Encode records compactly.
        # IJ-01 (v1.1): general_jump has [gamma_ab] != 0, so its S-labelled quantities are stored under
        # Q-type formal diagnostic keys; numeric values are unchanged. All other level-1 configurations
        # have continuous induced metric and keep the 8*pi*S_ab names (bare EH+GHY scope).
        q_type = (cfg == "general_jump")
        k_ab = "Q_ab_pb_formal_diagnostic" if q_type else "eight_pi_S_ab_pb"
        k_tr = "Q_trace_formal_diagnostic" if q_type else "eight_pi_S_trace"
        k_sq = "Q_sq_formal_diagnostic" if q_type else "eight_pi_S_sq"

        def enc_junc(j):
            return dict(
                jump_gamma_pb={k: _enc(v) for k, v in j["jump_gamma_pb"].items()},
                jump_K_ab_pb={k: _enc(v) for k, v in j["jump_K_ab_pb"].items()},
                jump_K_trace=_enc(j["jump_K_trace"]),
                **{k_ab: {k: _enc(v) for k, v in j["eight_pi_S_ab_pb"].items()}},
                **{k_tr: _enc(j["eight_pi_S_trace"])},
                **{k_sq: _enc(j["eight_pi_S_sq"])},
                GHY_jump_density=_enc(j["GHY_jump_density"]),
                jump_u={k: _enc(v) for k, v in j["jump_u"].items()},
                jump_n_dot_u=_enc(j["jump_n_dot_u"]),
                jump_Jn_tan_pb={jk: {c: _enc(v) for c, v in j["jump_Jn_tan_pb"][jk].items()} for jk in JKEYS},
                jump_Jn_norm={jk: _enc(j["jump_Jn_norm"][jk]) for jk in JKEYS},
                jump_Jn_u={jk: _enc(j["jump_Jn_u"][jk]) for jk in JKEYS},
            )

        naive_diff = dict(
            jump_K_trace=_enc(_diff(jn["jump_K_trace"], jo["jump_K_trace"])),
            **{k_tr: _enc(_diff(jn["eight_pi_S_trace"], jo["eight_pi_S_trace"]))},
            GHY_jump_density=_enc(_diff(jn["GHY_jump_density"], jo["GHY_jump_density"])),
            jump_Jn_norm={jk: _enc(_diff(jn["jump_Jn_norm"][jk], jo["jump_Jn_norm"][jk])) for jk in JKEYS},
            jump_K_ab_pb={c: _enc(_diff(jn["jump_K_ab_pb"][c], jo["jump_K_ab_pb"][c])) for c in jo["jump_K_ab_pb"]},
        )

        records[cfg] = dict(
            original=enc_junc(jo),
            naive_difference=naive_diff,
            naive_plus_aether_norm_defect=_enc(gp_n["u_norm_err"]),
        )
        if q_type:
            records[cfg]["quantity_label"] = Q_TYPE_LABEL
        else:
            records[cfg]["quantity_label"] = CONTINUOUS_LABEL

    return dict(
        scope="KA-2 level-1 perturbed Israel and Einstein-aether junction conditions through O(v^6, eps2^2) on prescribed off-shell interior/exterior test profiles anchored at reference star R_REF, M_REF. Quadratic eps2^2 entries are Taylor coefficients c (second partial derivative is 2c).",
        surface_definition_note="Prescribed surface r_Sigma(theta) = R_REF + eps2*xi2*P2(cos(theta)) with xi2=0 (matched_metric, limits) and xi2=1/4 (general_jump); prescribed, not derived from hydrostationary equilibrium.",
        reference_anchor=dict(R_REF=str(R_REF), N0_REF=str(N0_REF), M_REF=str(M_REF)),
        records=records,
        checks=checks,
    )
