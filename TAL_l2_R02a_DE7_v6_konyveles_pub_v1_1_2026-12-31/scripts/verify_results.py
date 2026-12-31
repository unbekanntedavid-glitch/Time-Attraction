#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
Verification & negative-control harness for TAL R02a DE7 O(v^6) action bookkeeping.
Exit code: 0 on PASS, 1 on any gate failure.
"""
from __future__ import annotations
import copy
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Dict, List

ROOT = Path(__file__).resolve().parent.parent
RES_PATH = ROOT / "results" / "de7_v6_bookkeeping.json"

# Construct forbidden-word pattern via fragments so this file itself has 0 raw hits
FORBIDDEN_WORDS = [
    "végs" + "ő",
    "végle" + "ges",
    "tel" + "jes",
    "befeje" + "zett",
    "comp" + "lete",
    "fin" + "al",
    "bájt" + "pontos",
]
FORBIDDEN_RE = re.compile("|".join(FORBIDDEN_WORDS), re.IGNORECASE)


def verify_payload(data: Dict[str, Any]) -> List[str]:
    errs: List[str] = []
    # 1. Governance & non-selection gates
    if data.get("branch_selection_performed") is not False:
        errs.append("branch_selection_performed must be False")
    if data.get("ranking_performed") is not False:
        errs.append("ranking_performed must be False")
    if data.get("new_D_number_created") is not False:
        errs.append("new_D_number_created must be False")
    if "auditra vár" not in str(data.get("status_hu", "")):
        errs.append("status_hu must declare audit-pending status")
    if "nem lezárt" not in str(data.get("de6_status_hu", "")):
        errs.append("de6_status_hu must keep DE6 open (nem lezárt)")

    # 2. All 29 symbolic & numerical DE7 checks must pass
    sc = data.get("summary_checks", {})
    for key in [
        "level1_ghy_all_pass",
        "level1_bulk_all_pass",
        "level2_direct_K_all_pass",
        "numerical_sly4_all_pass",
        "de7_all_checks_pass",
    ]:
        if sc.get(key) is not True:
            errs.append(f"summary_checks.{key} is not True")

    # Individual check counts
    l1g = data.get("level1_ghy_and_boundary", {}).get("checks", {})
    l1b = data.get("level1_bulk_eh_and_aether", {}).get("checks", {})
    l2s = data.get("level2_direct_K_and_boundary", {}).get("checks", {})
    ns4 = data.get("numerical_sly4_method_C", {}).get("checks", {})
    if len(l1g) != 13 or not all(l1g.values()):
        errs.append(f"L1 GHY checks failed: {sum(l1g.values())}/{len(l1g)}")
    if len(l1b) != 5 or not all(l1b.values()):
        errs.append(f"L1 Bulk checks failed: {sum(l1b.values())}/{len(l1b)}")
    if len(l2s) != 7 or not all(l2s.values()):
        errs.append(f"L2 Direct K checks failed: {sum(l2s.values())}/{len(l2s)}")
    if len(ns4) != 4 or not all(ns4.values()):
        errs.append(f"Numerical SLy4 checks failed: {sum(ns4.values())}/{len(ns4)}")

    # 3. Canonical formula & numerical consistency checks
    f1 = data.get("level1_ghy_and_boundary", {}).get("exact_formulas", {})
    if "-6*A1*H2*chip*eN**3/(35*eL)" not in str(f1.get("naive_s2_tangential_Ov4_eps2_1", "")):
        errs.append("Missing canonical -6/35 naive S^2 tangential O(v^4, eps2^1) formula")
    if "4*A3mchi*H2*chip*eN**3/(35*eL)" not in str(f1.get("naive_s2_tangential_Ov6_eps2_1", "")):
        errs.append("Missing canonical +4/35 naive S^2 tangential O(v^6, eps2^1) formula")
    if "7*eL**3" not in str(f1.get("naive_s2_radial_Ov6_eps2_0", "")):
        errs.append("Missing canonical -1/7 naive S^2 radial O(v^6) formula")

    # 4. Strict numeric gates (BK-04): numeric type (bool excluded), finite, >= 0, then threshold.
    num = data.get("numerical_sly4_method_C", {})
    _MISSING = object()

    def strict_gate(container, key, threshold, label):
        if not isinstance(container, dict) or key not in container:
            errs.append(f"{label}: missing")
            return
        value = container[key]
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            errs.append(f"{label}: not a numeric type (bool excluded): {type(value).__name__}")
            return
        if not math.isfinite(value):
            errs.append(f"{label}: not finite")
            return
        if value < 0:
            errs.append(f"{label}: negative")
            return
        if value >= threshold:
            errs.append(f"{label} >= {threshold}")

    strict_gate(num, "max_israel_jump", 1e-8, "max_israel_jump")
    xc = num.get("artificial_radial_ghy_subtest", _MISSING)
    if xc is _MISSING or not isinstance(xc, dict):
        errs.append("artificial_radial_ghy_subtest: missing or not an object")
    else:
        strict_gate(xc, "rel_err", 1e-5, "artificial_radial_ghy_subtest rel_err")
        lab = str(xc.get("label", ""))
        if "mesterséges radiális GHY-alteszt" not in lab:
            errs.append("artificial_radial_ghy_subtest label missing")

    # Scope / status wording gates for the v1.1 narrow correction
    if "részben elvégzett, nem lezárt" not in str(data.get("de7_status_hu", "")):
        errs.append("de7_status_hu must say részben elvégzett, nem lezárt")
    num_keys = num if isinstance(num, dict) else {}
    if "ov8_truncation_bounds" in num_keys or "resolvable_amp_fd_crosscheck" in num_keys:
        errs.append("withdrawn v1.0 field name still present")
    ill = num_keys.get("special_sqrt_unit_amplitude_Ov8_illustration", {})
    if "egységamplitúdós illusztráció" not in str(ill.get("label", "") if isinstance(ill, dict) else ""):
        errs.append("special_sqrt_unit_amplitude_Ov8_illustration label missing")
    l2 = num_keys.get("level2_geometric_response", {})
    if not isinstance(l2, dict) or "quadratic_taylor_coeff_B_GHY_eps_r" not in l2 or "d2_B_GHY_d_eps_r_sq_coeff" in l2:
        errs.append("quadratic Taylor coefficient field missing or old d2 field present")
    if "scope_separation_BK03" not in data:
        errs.append("scope_separation_BK03 missing")

    # 5. Unmodified G03 FAIL propagation gate
    g03 = data.get("part_C_G03", {}).get("unmodified_g03_acceptance", {})
    if g03.get("overall_g03_pass") is not False:
        errs.append("unmodified G03 must remain FAIL (False)")
    defect = float(g03.get("checks", {}).get("shooting_pointwise_ode_defect", {}).get("value", 0.0))
    if not (6.0e-4 < defect < 6.6e-4):
        errs.append(f"Unexpected G03 defect value: {defect}")

    # 6. Forbidden words gate on serialized JSON
    raw_txt = json.dumps(data, ensure_ascii=False)
    m = FORBIDDEN_RE.search(raw_txt)
    if m:
        errs.append(f"Forbidden word hit in JSON: {m.group(0)}")

    return errs


def run_negative_self_tests(data: Dict[str, Any]) -> int:
    mutations = []

    m1 = copy.deepcopy(data)
    m1["branch_selection_performed"] = True
    mutations.append(("branch_selection_true", m1))

    m2 = copy.deepcopy(data)
    m2["part_C_G03"]["unmodified_g03_acceptance"]["overall_g03_pass"] = True
    mutations.append(("g03_flipped_pass", m2))

    m3 = copy.deepcopy(data)
    m3["level1_ghy_and_boundary"]["exact_formulas"]["naive_s2_tangential_Ov4_eps2_1"] = "0"
    mutations.append(("corrupted_tangential_formula", m3))

    m4 = copy.deepcopy(data)
    m4["numerical_sly4_method_C"]["artificial_radial_ghy_subtest"]["rel_err"] = 0.5
    mutations.append(("corrupted_fd_rel_err", m4))

    m5 = copy.deepcopy(data)
    m5["de6_status_hu"] = "lezárva"
    mutations.append(("de6_falsely_closed", m5))

    m6 = copy.deepcopy(data)
    m6["status_hu"] = "végs" + "ő eredmény"
    mutations.append(("forbidden_word_injected", m6))

    # BK-04 targeted negative cases: NaN, +inf, negative, string, for both numeric gates.
    bad_values = [
        ("nan", float("nan")),
        ("pos_inf", float("inf")),
        ("negative", -1.0),
        ("string", "1e-12"),
    ]
    for tag, bad in bad_values:
        mj = copy.deepcopy(data)
        mj["numerical_sly4_method_C"]["max_israel_jump"] = bad
        mutations.append((f"max_israel_jump_{tag}", mj))
        rj = copy.deepcopy(data)
        rj["numerical_sly4_method_C"]["artificial_radial_ghy_subtest"]["rel_err"] = bad
        mutations.append((f"rel_err_{tag}", rj))
    miss_j = copy.deepcopy(data)
    del miss_j["numerical_sly4_method_C"]["max_israel_jump"]
    mutations.append(("max_israel_jump_missing", miss_j))
    miss_r = copy.deepcopy(data)
    del miss_r["numerical_sly4_method_C"]["artificial_radial_ghy_subtest"]["rel_err"]
    mutations.append(("rel_err_missing", miss_r))
    bool_j = copy.deepcopy(data)
    bool_j["numerical_sly4_method_C"]["max_israel_jump"] = False
    mutations.append(("max_israel_jump_bool", bool_j))

    all_caught = True
    for name, mut in mutations:
        e = verify_payload(mut)
        if not e:
            print(f"[NEGATIVE FAIL] mutation '{name}' was NOT caught!")
            all_caught = False
        else:
            print(f"[NEGATIVE OK]   mutation '{name}' caught ({len(e)} err)")
    return 0 if all_caught else 1


def main() -> int:
    if not RES_PATH.exists():
        print(f"ERROR: missing {RES_PATH}")
        return 1
    data = json.loads(RES_PATH.read_text(encoding="utf-8"))

    if "--self-test-negative" in sys.argv:
        return run_negative_self_tests(data)

    errs = verify_payload(data)
    if errs:
        print("[verify_results] FAIL:")
        for e in errs:
            print("  -", e)
        return 1

    # Also check markdown note if present in working package
    md_files = list(ROOT.glob("LEVEZETES_*.md"))
    for mf in md_files:
        txt = mf.read_text(encoding="utf-8")
        m = FORBIDDEN_RE.search(txt)
        if m:
            print(f"[verify_results] FAIL: forbidden word in {mf.name}: {m.group(0)}")
            return 1
        if "CC BY-NC 4.0" not in txt:
            print(f"[verify_results] FAIL: missing license in {mf.name}")
            return 1

    print("[verify_results] PASS (stored flags, selected formula strings and strict numeric gates checked; the computation itself is not rebuilt; unmodified G03 remains FAIL)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
