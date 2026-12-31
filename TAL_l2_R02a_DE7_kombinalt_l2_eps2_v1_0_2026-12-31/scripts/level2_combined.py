#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""KA-2 level-2 bulk and GHY responses on eps2 != 0 (l=2) background through O(v^6, s^2, eps2^1)."""
from __future__ import annotations
from fractions import Fraction as F
from multiprocessing import Pool
from jets5 import JetSpace
from fields import build_level1, build_level2, curvature_4d

DENSITY_KEYS = ("EH", "I1", "I2", "I3", "I4", "GHY", "GHY_ref_kov_diag")
DIAG_KEYS = ("K0_ref_kov_diag", "K0_ref_kov_diag_density", "gauss_tf", "R3_gamma", "sqrt_gamma")

def _diff(a, b):
    keys = set(a) | set(b)
    return {k: a.get(k, F(0)) - b.get(k, F(0)) for k in keys if a.get(k, F(0)) - b.get(k, F(0))}

def _enc(d):
    return {f"v{iv}_e{ie}_s{is_}": str(v) for (iv, ie, is_), v in sorted(d.items()) if v}

def _worker(task):
    case, comp = task
    sp = JetSpace(max_v=6, max_e=1, max_s=2, spatial=2)
    if comp == "_base":
        return case, comp, curvature_4d(build_level1(sp, case=case, mode="orig", sector="all"))
    if comp == "all_tilde":
        return case, comp, curvature_4d(build_level2(sp, case=case, component="all", sector="all", mode="tilde"))
    return case, comp, curvature_4d(build_level2(sp, case=case, component=comp, sector="all", mode="orig"))

def run(v11_ref):
    tasks = [(case, comp) for case in (0, 1) for comp in ("_base", "Delta_thth", "eps_r", "eps_rth", "all", "all_tilde")]
    with Pool(processes=min(6, len(tasks))) as pool:
        outputs = pool.map(_worker, tasks)
    grid = {(c, comp): cur for c, comp, cur in outputs}

    checks = {}
    differences = {}
    base_records = {}
    for case in (0, 1):
        base = grid[(case, "_base")]
        base_records[f"case{case}"] = {k: _enc(base[k]) for k in DENSITY_KEYS}
        # s=0 limit reproduces v1.1 level-1 orig through O(v^6, eps2^1)
        ref_l1 = v11_ref["level1"][f"case{case}_all"]["original"]
        s0_v11_ok = True
        for k in ("EH", "I1", "I2", "I3", "I4", "GHY"):
            sub = {f"v{iv}_e{ie}": str(v) for (iv, ie, is_), v in sorted(base[k].items()) if is_ == 0 and v}
            if sub != ref_l1[k]:
                s0_v11_ok = False
        checks[f"l2comb_case{case}_base_matches_v11_level1"] = s0_v11_ok

        deltas = {}
        for comp in ("Delta_thth", "eps_r", "eps_rth", "all"):
            c = grid[(case, comp)]
            label = f"case{case}_{comp}"
            checks[f"l2comb_{label}_inverse"] = not c["inverse_error"]
            checks[f"l2comb_{label}_aether_norm"] = not bool(c["norm"])
            # s=0 limit matches base
            checks[f"l2comb_{label}_s0_limit"] = all(
                {k: v for k, v in c[name].items() if k[2] == 0} == base[name] for name in DENSITY_KEYS)
            delta = {name: _diff(c[name], base[name]) for name in DENSITY_KEYS}
            diag_delta = {name: _diff(c[name], base[name]) for name in DIAG_KEYS}
            deltas[comp] = delta

            # eps2 -> 0 limit reproduces v1.1 level-2 differences identically
            ref_l2 = v11_ref["level2"]["differences"][label]
            e0_v11_ok = True
            for k in ("EH", "I1", "I2", "I3", "I4", "GHY"):
                sub = {f"v{iv}_s{is_}": str(v) for (iv, ie, is_), v in sorted(delta[k].items()) if ie == 0 and v}
                if sub != ref_l2[k]:
                    e0_v11_ok = False
            checks[f"l2comb_{label}_eps2_0_reproduces_v11_level2"] = e0_v11_ok

            # Combined O(s^1, eps2^1) and O(s^2, eps2^1) bulk responses nonzero
            checks[f"l2comb_{label}_combined_s1_e1_EH_nonzero"] = any(ie == 1 and is_ == 1 for (_, ie, is_) in delta["EH"])
            checks[f"l2comb_{label}_combined_s2_e1_EH_nonzero"] = any(ie == 1 and is_ == 2 for (_, ie, is_) in delta["EH"])

            # Intrinsic 3D boundary invariance for eps_r, eps_rth (they do not alter gamma_ab on r=const)
            if comp in ("eps_r", "eps_rth"):
                checks[f"l2comb_{label}_intrinsic_gamma_unchanged"] = all(not diag_delta[k] for k in DIAG_KEYS)
                checks[f"l2comb_{label}_GHY_ref_kov_delta_eq_bare"] = delta["GHY_ref_kov_diag"] == delta["GHY"]
            else:
                checks[f"l2comb_{label}_intrinsic_K0_diag_responds"] = bool(diag_delta["K0_ref_kov_diag"])
                checks[f"l2comb_{label}_gauss_tf_responds"] = bool(diag_delta["gauss_tf"])

            differences[label] = {
                **{name: _enc(delta[name]) for name in DENSITY_KEYS},
                "d4_diagnostics_difference": {name: _enc(diag_delta[name]) for name in DIAG_KEYS},
            }

        # Covariance identity on the SAME combined (s, eps2) field configuration: orig vs consistent tilde
        c_orig = grid[(case, "all")]
        c_tilde = grid[(case, "all_tilde")]
        checks[f"l2comb_case{case}_all_tilde_inverse"] = not c_tilde["inverse_error"]
        checks[f"l2comb_case{case}_all_tilde_aether_norm"] = not bool(c_tilde["norm"])
        for name in DENSITY_KEYS:
            checks[f"l2comb_case{case}_combined_orig_eq_tilde_{name}"] = c_orig[name] == c_tilde[name]
        for name in DIAG_KEYS:
            checks[f"l2comb_case{case}_combined_orig_eq_tilde_{name}"] = c_orig[name] == c_tilde[name]

        # Linear superposition in s at BOTH eps2^0 and eps2^1
        for ie in (0, 1):
            ok = True
            for name in DENSITY_KEYS:
                for iv in range(7):
                    key = (iv, ie, 1)
                    s_sum = sum(deltas[comp][name].get(key, F(0)) for comp in ("Delta_thth", "eps_r", "eps_rth"))
                    if s_sum != deltas["all"][name].get(key, F(0)):
                        ok = False
            checks[f"l2comb_case{case}_linear_s_superposition_e{ie}"] = ok

    return dict(
        scope="KA-2 level 2 on eps2 != 0 (l=2, all sectors) background through O(v^6, s^2, eps2^1). Stored entries are differences from the s=0 l=2 base; s^2 entries are Taylor coefficients c (second derivative is 2c).",
        aether="Contravariant spatial components held fixed; temporal component solved for unit normalization through O(v^6, s^2, eps2^1).",
        d4_note="Bare GHY (K*sqrt(|gamma|)) is D4-independent. Ref-kov reports the illustrative covariant diagnostic K0_diag=sqrt(2*R3[gamma]) (canonical Ref-K0 open). Ref-Mink is obstructed at eps2!=0 (and further deformed by Delta_thth), recorded via gauss_tf.",
        base=base_records,
        differences=differences,
        checks=checks,
    )
