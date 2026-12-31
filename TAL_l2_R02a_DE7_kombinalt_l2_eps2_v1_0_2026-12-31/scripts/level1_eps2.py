#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""KA-2 level-1 bulk and GHY bookkeeping through O(v^6, eps2^2) with D4 Ref-kov/Ref-Mink diagnostics."""
from __future__ import annotations
from fractions import Fraction as F
from multiprocessing import Pool
from jets5 import JetSpace
from fields import build_level1, curvature_4d

DENSITY_KEYS = ("EH", "I1", "I2", "I3", "I4", "GHY", "GHY_ref_kov_diag")
DIAG_KEYS = ("K0_ref_kov_diag", "K0_ref_kov_diag_density", "gauss_tf", "R3_gamma", "sqrt_gamma")

def _diff(a, b):
    keys = set(a) | set(b)
    return {k: a.get(k, F(0)) - b.get(k, F(0)) for k in keys if a.get(k, F(0)) - b.get(k, F(0))}

def _add(*ds):
    out = {}
    for d in ds:
        for k, v in d.items():
            out[k] = out.get(k, F(0)) + v
    return {k: v for k, v in out.items() if v}

def _enc(d):
    return {f"v{iv}_e{ie}": str(v) for (iv, ie, is_), v in sorted(d.items()) if v and is_ == 0}

def _worker(task):
    case, sector = task
    sp = JetSpace(max_v=6, max_e=2, max_s=0, spatial=2)
    cur = {m: curvature_4d(build_level1(sp, case=case, mode=m, sector=sector)) for m in ("orig", "tilde", "naive")}
    return case, sector, cur

def run(v11_ref):
    tasks = [(case, sector) for case in (0, 1) for sector in ("all", "none", "H0", "H2", "KRW")]
    with Pool(processes=min(6, len(tasks))) as pool:
        outputs = pool.map(_worker, tasks)
    grid = {(c, s): cur for c, s, cur in outputs}

    checks = {}
    records = {}
    for case in (0, 1):
        for sector in ("all", "none", "H0", "H2", "KRW"):
            cur = grid[(case, sector)]
            label = f"case{case}_{sector}"
            for m in ("orig", "tilde", "naive"):
                checks[f"l1_{label}_{m}_inverse"] = not cur[m]["inverse_error"]
            for m in ("orig", "tilde"):
                checks[f"l1_{label}_{m}_aether_norm"] = not bool(cur[m]["norm"])
            for k in DENSITY_KEYS:
                checks[f"l1_{label}_consistent_{k}"] = cur["orig"][k] == cur["tilde"][k]
            # Intrinsic 3D quantities on r = const: orig == tilde == naive because naive keeps tangential gamma_ab!
            for k in DIAG_KEYS:
                checks[f"l1_{label}_intrinsic_orig_eq_tilde_{k}"] = cur["orig"][k] == cur["tilde"][k]
                checks[f"l1_{label}_intrinsic_orig_eq_naive_{k}"] = cur["orig"][k] == cur["naive"][k]

            rem = {k: _diff(cur["naive"][k], cur["orig"][k]) for k in DENSITY_KEYS}
            checks[f"l1_{label}_naive_EH_nonzero"] = bool(rem["EH"])
            checks[f"l1_{label}_naive_GHY_ref_kov_eq_bare"] = rem["GHY_ref_kov_diag"] == rem["GHY"]
            if sector == "all":
                checks[f"l1_{label}_naive_EH_e2_nonzero"] = any(ie == 2 for (_, ie, _) in rem["EH"])
                checks[f"l1_{label}_naive_GHY_e2_nonzero"] = any(ie == 2 for (_, ie, _) in rem["GHY"])
                checks[f"l1_{label}_gauss_tf_e0_zero"] = not any(ie == 0 for (_, ie, _) in cur["orig"]["gauss_tf"])
                checks[f"l1_{label}_gauss_tf_e1_nonzero"] = any(ie == 1 for (_, ie, _) in cur["orig"]["gauss_tf"])
                checks[f"l1_{label}_gauss_tf_e2_nonzero"] = any(ie == 2 for (_, ie, _) in cur["orig"]["gauss_tf"])

            # Exact regression against v1.1 stored values through O(v^6, eps2^1)
            ref_row = v11_ref["level1"][label]
            reg_ok = True
            for k in ("EH", "I1", "I2", "I3", "I4", "GHY"):
                sub_orig = {f"v{iv}_e{ie}": str(v) for (iv, ie, is_), v in sorted(cur["orig"][k].items()) if ie <= 1 and is_ == 0 and v}
                sub_naive = {f"v{iv}_e{ie}": str(v) for (iv, ie, is_), v in sorted(rem[k].items()) if ie <= 1 and is_ == 0 and v}
                if sub_orig != ref_row["original"][k] or sub_naive != ref_row["naive_difference"][k]:
                    reg_ok = False
            checks[f"l1_{label}_v11_regression_through_e1"] = reg_ok

            records[label] = dict(
                original={k: _enc(cur["orig"][k]) for k in DENSITY_KEYS},
                consistent_difference={k: _enc(_diff(cur["tilde"][k], cur["orig"][k])) for k in DENSITY_KEYS},
                naive_difference={k: _enc(rem[k]) for k in DENSITY_KEYS},
                naive_aether_norm_plus_one=_enc(cur["naive"]["norm"]),
                d4_diagnostics={
                    "K0_ref_kov_diag": _enc(cur["orig"]["K0_ref_kov_diag"]),
                    "K0_ref_kov_diag_density": _enc(cur["orig"]["K0_ref_kov_diag_density"]),
                    "gauss_obstruction_tf": _enc(cur["orig"]["gauss_tf"]),
                    "R3_gamma": _enc(cur["orig"]["R3_gamma"]),
                    "sqrt_gamma": _enc(cur["orig"]["sqrt_gamma"]),
                },
            )

        # Linear eps2^1 superposition holds; quadratic eps2^2 has sector cross-terms
        lin_ok = True
        quad_cross = False
        for k in DENSITY_KEYS:
            for which in ("orig", "naive"):
                def get(sec):
                    c = grid[(case, sec)]
                    return c["orig"][k] if which == "orig" else _diff(c["naive"][k], c["orig"][k])
                base = get("none")
                lin_sum = _add(base, *(_diff(get(s), base) for s in ("H0", "H2", "KRW")))
                full = get("all")
                for iv in range(7):
                    key1 = (iv, 1, 0)
                    if lin_sum.get(key1, F(0)) != full.get(key1, F(0)):
                        lin_ok = False
                    key2 = (iv, 2, 0)
                    if lin_sum.get(key2, F(0)) != full.get(key2, F(0)):
                        quad_cross = True
        checks[f"l1_case{case}_linear_e1_sector_superposition"] = lin_ok
        checks[f"l1_case{case}_quadratic_e2_sector_crossterms_present"] = quad_cross

    return dict(
        scope="KA-2 level 1 through O(v^6, eps2^2) on prescribed l=2 test fields; quadratic eps2^2 entries are Taylor coefficients c (second derivative is 2c).",
        d4_note="Bare GHY (K*sqrt(|gamma|)) is independent of D4. Ref-kov uses the illustrative covariant diagnostic K0_diag=sqrt(2*R3[gamma]) (canonical Ref-K0 remains open). Ref-Mink has K0=2/r at eps2=0 and is obstructed at eps2!=0 by nonzero gauss_obstruction_tf.",
        records=records,
        checks=checks,
    )
