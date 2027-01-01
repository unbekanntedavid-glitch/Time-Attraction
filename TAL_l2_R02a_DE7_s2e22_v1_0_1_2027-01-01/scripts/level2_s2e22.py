#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""KA-2 level 2 exact O(v^6, s^2, eps2^2) mixed-term bulk and prescribed-surface boundary bookkeeping."""
from __future__ import annotations
from fractions import Fraction as F
from jets5 import JetSpace
from fields import build_level2, curvature_4d

BULK_KEYS = ("EH", "I1", "I2", "I3", "I4")
BOUNDARY_KEYS = ("GHY", "GHY_ref_kov_diag", "K0_ref_kov_diag", "gauss_tf", "R3_gamma", "sqrt_gamma")
ALL_KEYS = BULK_KEYS + BOUNDARY_KEYS

def _fmt_es(d, only_s_pos=False):
    return {
        f"v{iv}_e{ie}_s{is_}": str(val)
        for (iv, ie, is_), val in sorted(d.items())
        if val != 0 and (not only_s_pos or is_ > 0)
    }

def _pack(c, only_s_pos=False):
    return dict(
        bulk={k: _fmt_es(c[k], only_s_pos=only_s_pos) for k in BULK_KEYS},
        boundary={k: _fmt_es(c[k], only_s_pos=only_s_pos) for k in BOUNDARY_KEYS},
    )

def _geom_checks(checks, prefix, c):
    checks[f"{prefix}_inverse"] = not c["inverse_error"]
    checks[f"{prefix}_aether_norm"] = not bool(c["norm"])
    checks[f"{prefix}_n_norm"] = not bool(c["n_norm_defect"])
    checks[f"{prefix}_ortho"] = not c["ortho_defect"]
    checks[f"{prefix}_K_sym"] = not c["K_sym_defect"]
    checks[f"{prefix}_K_vs_div"] = not bool(c["K_vs_div_defect"])
    checks[f"{prefix}_gauss_codazzi"] = not bool(c["gauss_codazzi_defect"])

def run(l1_raw_orig, v11_ref, komb_ref):
    sp = JetSpace(max_v=6, max_e=2, max_s=2, spatial=2)
    records = {}
    sector_records = {}
    checks = {}

    for case in (0, 1):
        for xi_label, xi2 in (("xi0", F(0)), ("xi1_4", F(1, 4))):
            comp_raw = {}
            for comp in ("Delta_thth", "eps_r", "eps_rth", "all"):
                tag = f"case{case}_{xi_label}_{comp}"
                c = curvature_4d(build_level2(sp, case=case, component=comp, sector="all", mode="orig", xi2=xi2))
                _geom_checks(checks, f"l2_{tag}_orig", c)
                comp_raw[comp] = c
                records[tag] = dict(
                    case=case,
                    xi2=str(xi2),
                    component=comp,
                    sector="all",
                    base_s0=_pack({k: {kk: vv for kk, vv in c[k].items() if kk[2] == 0} for k in ALL_KEYS}),
                    variations_s_ge_1=_pack(c, only_s_pos=True),
                )

            # Transformed (tilde) comparison for combined 'all'
            c_all_orig = comp_raw["all"]
            c_all_tilde = curvature_4d(build_level2(sp, case=case, component="all", sector="all", mode="tilde", xi2=xi2))
            _geom_checks(checks, f"l2_case{case}_{xi_label}_all_tilde", c_all_tilde)
            for k in ALL_KEYS:
                checks[f"l2_case{case}_{xi_label}_all_orig_eq_tilde_{k}"] = (c_all_orig[k] == c_all_tilde[k])

            # Reduction 1: s=0 equals level 1 (necessary boundary check, does NOT verify mixed terms)
            l1_base = l1_raw_orig[(case, xi_label)]
            for k in ALL_KEYS:
                s0_slice = {kk: vv for kk, vv in c_all_orig[k].items() if kk[2] == 0}
                checks[f"l2_case{case}_{xi_label}_reduction_s0_eq_level1_{k}"] = (s0_slice == l1_base[k])

            # Linear superposition in s^1 at eps2^0, eps2^1, and eps2^2
            for ie in (0, 1, 2):
                ok_bulk = True
                ok_bnd = True
                for k in BULK_KEYS:
                    for iv in range(7):
                        key = (iv, ie, 1)
                        s_sum = sum(comp_raw[cp][k].get(key, F(0)) for cp in ("Delta_thth", "eps_r", "eps_rth"))
                        if s_sum != c_all_orig[k].get(key, F(0)):
                            ok_bulk = False
                for k in BOUNDARY_KEYS:
                    for iv in range(7):
                        key = (iv, ie, 1)
                        s_sum = sum(comp_raw[cp][k].get(key, F(0)) for cp in ("Delta_thth", "eps_r", "eps_rth"))
                        if s_sum != c_all_orig[k].get(key, F(0)):
                            ok_bnd = False
                checks[f"l2_case{case}_{xi_label}_linear_s1_superposition_bulk_e{ie}"] = ok_bulk
                checks[f"l2_case{case}_{xi_label}_linear_s1_superposition_boundary_e{ie}"] = ok_bnd

            # Quadratic cross-coupling at s^2: all != sum(components) at eps2^0, eps2^1, eps2^2
            for ie in (0, 1, 2):
                has_cross = False
                for k in BULK_KEYS + ("GHY",):
                    for iv in range(7):
                        key = (iv, ie, 2)
                        s_sum = sum(comp_raw[cp][k].get(key, F(0)) for cp in ("Delta_thth", "eps_r", "eps_rth"))
                        if s_sum != c_all_orig[k].get(key, F(0)):
                            has_cross = True
                            break
                    if has_cross:
                        break
                checks[f"l2_case{case}_{xi_label}_quadratic_s2_cross_coupling_nonzero_e{ie}"] = has_cross

            # Reduction 2 & 3 at xi0: eps2=0 matches v1.1 bulk ref, eps2<=1 matches kombinalt v1.0 ref
            if xi_label == "xi0":
                v11_case = v11_ref["level2"]["differences"][f"case{case}_all"]
                for k in BULK_KEYS + ("GHY",):
                    ok_v11 = True
                    for iv in range(7):
                        for is_ in (1, 2):
                            got = c_all_orig[k].get((iv, 0, is_), F(0))
                            exp = F(v11_case[k].get(f"v{iv}_s{is_}", "0"))
                            if got != exp:
                                ok_v11 = False
                    checks[f"l2_case{case}_xi0_reduction_e0_eq_v1_1_{k}"] = ok_v11

                komb_case = komb_ref["level2_combined"]["differences"][f"case{case}_all"]
                for k in BULK_KEYS + ("GHY", "GHY_ref_kov_diag"):
                    ok_komb = True
                    for iv in range(7):
                        for ie in (0, 1):
                            for is_ in (1, 2):
                                got = c_all_orig[k].get((iv, ie, is_), F(0))
                                exp = F(komb_case[k].get(f"v{iv}_e{ie}_s{is_}", "0"))
                                if got != exp:
                                    ok_komb = False
                    checks[f"l2_case{case}_xi0_reduction_e_le_1_eq_kombinalt_v1_0_{k}"] = ok_komb

                # Individual l=2 sectors (H0, H2, KRW) for all variations at xi0
                for sector in ("H0", "H2", "KRW"):
                    stag = f"case{case}_xi0_all_{sector}"
                    cs = curvature_4d(build_level2(sp, case=case, component="all", sector=sector, mode="orig", xi2=xi2))
                    _geom_checks(checks, f"l2_{stag}_orig", cs)
                    sector_records[stag] = dict(
                        case=case,
                        xi2="0",
                        component="all",
                        sector=sector,
                        variations_s_ge_1=_pack(cs, only_s_pos=True),
                    )

    return dict(
        scope="KA-2 level 2 exact O(v^6, s^2, eps2^2) mixed-term bookkeeping (EH + aether I1-I4 + bare GHY + intrinsic 3D boundary diagnostics), bulk and boundary stored separately, both prescribed surface options xi2=0 and xi2=1/4 in parallel. Stored quadratic s^2 and eps2^2 entries are Taylor coefficients c (second partial derivative is 2c; mixed s^2 eps2^2 fourth partial derivative is 4c).",
        aether="Contravariant spatial components held fixed; temporal component solved for exact unit normalization g_{mu nu} u^mu u^nu + 1 = 0 through O(v^6, s^2, eps2^2).",
        reductions_note="Exact s=0, eps2=0, and eps2<=1 reductions are necessary boundary checks and do NOT verify the new O(s^1 eps2^2) or O(s^2 eps2^2) mixed terms.",
        records=records,
        sector_records=sector_records,
        checks=checks,
    )
