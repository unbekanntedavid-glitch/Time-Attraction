#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""KA-2 level 1 (s=0) exact O(v^6, eps2^2) bulk and prescribed-surface boundary bookkeeping."""
from __future__ import annotations
from fractions import Fraction as F
from jets5 import JetSpace
from fields import build_level1, curvature_4d

BULK_KEYS = ("EH", "I1", "I2", "I3", "I4")
BOUNDARY_KEYS = ("GHY", "GHY_ref_kov_diag", "K0_ref_kov_diag", "gauss_tf", "R3_gamma", "sqrt_gamma")
ALL_KEYS = BULK_KEYS + BOUNDARY_KEYS

def _fmt_e(d):
    return {f"v{iv}_e{ie}": str(val) for (iv, ie, is_), val in sorted(d.items()) if is_ == 0 and val != 0}

def _sub_dict(a, b):
    keys = set(a) | set(b)
    return {k: a.get(k, F(0)) - b.get(k, F(0)) for k in keys if a.get(k, F(0)) != b.get(k, F(0))}

def _pack(c):
    return dict(
        bulk={k: _fmt_e(c[k]) for k in BULK_KEYS},
        boundary={k: _fmt_e(c[k]) for k in BOUNDARY_KEYS},
    )

def _geom_checks(checks, prefix, c):
    checks[f"{prefix}_inverse"] = not c["inverse_error"]
    checks[f"{prefix}_aether_norm"] = not bool(c["norm"])
    checks[f"{prefix}_n_norm"] = not bool(c["n_norm_defect"])
    checks[f"{prefix}_ortho"] = not c["ortho_defect"]
    checks[f"{prefix}_K_sym"] = not c["K_sym_defect"]
    checks[f"{prefix}_K_vs_div"] = not bool(c["K_vs_div_defect"])
    checks[f"{prefix}_gauss_codazzi"] = not bool(c["gauss_codazzi_defect"])

def run(komb_ref):
    sp = JetSpace(max_v=6, max_e=2, max_s=0, spatial=2)
    records = {}
    raw_orig = {}
    checks = {}

    for case in (0, 1):
        for xi_label, xi2 in (("xi0", F(0)), ("xi1_4", F(1, 4))):
            sectors = ("all", "H0", "H2", "KRW") if xi_label == "xi0" else ("all",)
            for sector in sectors:
                tag = f"case{case}_{xi_label}_{sector}"
                c_orig = curvature_4d(build_level1(sp, case=case, mode="orig", sector=sector, xi2=xi2))
                c_tilde = curvature_4d(build_level1(sp, case=case, mode="tilde", sector=sector, xi2=xi2))
                c_naive = curvature_4d(build_level1(sp, case=case, mode="naive", sector=sector, xi2=xi2))

                _geom_checks(checks, f"l1_{tag}_orig", c_orig)
                _geom_checks(checks, f"l1_{tag}_tilde", c_tilde)
                checks[f"l1_{tag}_naive_inverse"] = not c_naive["inverse_error"]

                for k in ALL_KEYS:
                    checks[f"l1_{tag}_orig_eq_tilde_{k}"] = (c_orig[k] == c_tilde[k])

                naive_diff = {k: _sub_dict(c_naive[k], c_orig[k]) for k in ALL_KEYS}
                if sector == "all":
                    checks[f"l1_{tag}_naive_diff_v6_e0_nonzero"] = any(naive_diff[k].get((6, 0, 0), F(0)) != 0 for k in BULK_KEYS)
                    checks[f"l1_{tag}_naive_diff_v6_e2_nonzero"] = any(naive_diff[k].get((6, 2, 0), F(0)) != 0 for k in BULK_KEYS)

                records[tag] = dict(
                    case=case,
                    xi2=str(xi2),
                    sector=sector,
                    original=_pack(c_orig),
                    transformed=_pack(c_tilde),
                    naive_difference=dict(
                        bulk={k: _fmt_e(naive_diff[k]) for k in BULK_KEYS},
                        boundary={k: _fmt_e(naive_diff[k]) for k in BOUNDARY_KEYS},
                    ),
                )
                if sector == "all":
                    raw_orig[(case, xi_label)] = c_orig

                # Cross-check xi0 against kombinalt v1.0 reference
                if xi_label == "xi0":
                    ref_rec = komb_ref["level1_eps2"]["records"][f"case{case}_{sector}"]
                    for k in BULK_KEYS:
                        checks[f"l1_{tag}_matches_kombinalt_v1_0_{k}"] = (
                            records[tag]["original"]["bulk"][k] == ref_rec["original"][k]
                        )
                    for k in ("GHY", "GHY_ref_kov_diag"):
                        checks[f"l1_{tag}_matches_kombinalt_v1_0_{k}"] = (
                            records[tag]["original"]["boundary"][k] == ref_rec["original"][k]
                        )

    return dict(
        scope="KA-2 level 1 (s=0) exact O(v^6, eps2^2) bulk and prescribed-surface boundary bookkeeping for xi2=0 and xi2=1/4 in parallel. Necessary s=0 boundary baseline; does not verify s!=0 mixed terms.",
        records=records,
        checks=checks,
        _raw_orig=raw_orig,
    )
