#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Negative controls injecting NaN, Inf, and overflow into both running numerical crosschecks."""
from __future__ import annotations
from contextlib import ExitStack
import copy
import warnings
from pathlib import Path
import math
from fractions import Fraction
import numpy as np
import numeric_crosscheck as nc

CONTROLS = [
    ("l1_grid_NaN", "l1", "grid", complex(float("nan"), 0), "grid", 0),
    ("l1_grid_Inf", "l1", "grid", complex(float("inf"), 0), "grid", 1),
    ("l1_Fourier_NaN", "l1", "Fourier", complex(float("nan"), 0), "Fourier", 0),
    ("l1_scaled_Fourier_overflow", "l1", "scaled", complex(1e305, 0), "scaled Fourier", 0),
    ("l1_individual_error_overflow", "l1", "difference", complex(1e306, 0), "individual error", 1),
    ("l2_grid_NaN", "l2", "grid", complex(float("nan"), 0), "grid", 0),
    ("l2_grid_negative_Inf", "l2", "grid", complex(float("-inf"), 0), "grid", 1),
    ("l2_grid_imaginary_NaN", "l2", "grid", complex(0, float("nan")), "grid", 1),
    ("l2_Fourier_Inf", "l2", "Fourier", complex(float("inf"), 0), "Fourier", 0),
    ("l2_reference_coefficient_overflow", "l2", "reference", None, "reference coefficient", 0),
]

def run_controls(fresh, criteria):
    errors = []
    orig_eval1 = nc.evaluate_level1
    orig_eval2 = nc.evaluate_level2
    orig_fft2 = np.fft.fft2
    orig_fftn = np.fft.fftn
    injection_warnings = []
    cache1 = {}
    cache2 = {}

    def restore():
        nc.evaluate_level1 = orig_eval1
        nc.evaluate_level2 = orig_eval2
        np.fft.fft2 = orig_fft2
        np.fft.fftn = orig_fftn

    def actual1(case, v, e, mode="orig", xi2_val=0.0):
        key = (case, v, e, mode, xi2_val)
        if key not in cache1:
            cache1[key] = orig_eval1(case, v, e, mode=mode, xi2_val=xi2_val).copy()
        return cache1[key].copy()

    def actual2(case, v, e, s, mode="orig", xi2_val=0.0):
        key = (case, v, e, s, mode, xi2_val)
        if key not in cache2:
            cache2[key] = orig_eval2(case, v, e, s, mode=mode, xi2_val=xi2_val).copy()
        return cache2[key].copy()

    with ExitStack() as outer:
        outer.callback(restore)
        for name, level, path, value, stage, case in CONTROLS:
            injected = []
            detected = False
            detail = ""
            with ExitStack() as stack:
                stack.callback(restore)
                # Intentional NaN/Inf/overflow injections only. Record their warnings
                # and silence them solely within this injection context.
                caught_warnings = stack.enter_context(warnings.catch_warnings(record=True))
                warnings.simplefilter("always", RuntimeWarning)
                stack.enter_context(np.errstate(over="warn", invalid="warn", divide="warn"))
                if level == "l1":
                    local = copy.deepcopy(fresh["level1_s0_e2"]["records"])
                    cnt = [0]
                    # 16*8 = 128 grid points per (case, xi, mode); 2 xi * 3 modes = 6 blocks per case
                    target = case * 6 * 128 + 37

                    def inj_eval1(c, v, e, mode="orig", xi2_val=0.0):
                        sample = actual1(c, v, e, mode=mode, xi2_val=xi2_val)
                        idx = cnt[0]; cnt[0] += 1
                        if path == "grid" and idx == target:
                            sample[0] = value
                            injected.append(c)
                        return sample

                    fft_calls = [0]
                    def inj_fft2(*args, **kwargs):
                        res = orig_fft2(*args, **kwargs)
                        call_i = fft_calls[0]; fft_calls[0] += 1
                        c = call_i // 6
                        if c == case and (call_i % 6) == 0 and path in ("Fourier", "scaled", "difference"):
                            res = res.copy()
                            idx = (6, 2, 0) if path == "scaled" else (2, 1, 0)
                            res[idx] = value * 16 * 8
                            injected.append(c)
                        return res

                    if path == "difference":
                        local[f"case{case}_xi0_all"]["original"]["bulk"]["EH"]["v2_e1"] = str(-(10**308))
                        scaled = value / (.25**2 * .15)
                        ref_f = float(Fraction(local[f"case{case}_xi0_all"]["original"]["bulk"]["EH"]["v2_e1"]))
                        if not (np.isfinite(scaled) and math.isfinite(ref_f)):
                            errors.append(f"{name}: overflow test did not start from finite operands")

                    try:
                        nc.evaluate_level1 = inj_eval1
                        np.fft.fft2 = inj_fft2
                        nc.run_level1(local, criteria)
                        detail = "crosscheck returned without raising"
                    except nc.NonFiniteCrosscheckError as exc:
                        detected = (exc.stage == stage and exc.case == case)
                        detail = str(exc)
                else:
                    local = copy.deepcopy(fresh["level2_s2e22"]["records"])
                    cnt = [0]
                    # Setting A: case0 has 2 xi * 2 modes = 4 blocks (4*1024); case1 starts at 4*1024
                    target = (0 if case == 0 else 4 * 1024) + 51

                    def inj_eval2(c, v, e, s, mode="orig", xi2_val=0.0):
                        sample = actual2(c, v, e, s, mode=mode, xi2_val=xi2_val)
                        idx = cnt[0]; cnt[0] += 1
                        if path == "grid" and idx == target:
                            sample[0] = value
                            injected.append(c)
                        return sample

                    fft_calls = [0]
                    def inj_fftn(*args, **kwargs):
                        res = orig_fftn(*args, **kwargs)
                        call_i = fft_calls[0]; fft_calls[0] += 1
                        target_call = 0 if case == 0 else 4
                        if call_i == target_call and path == "Fourier":
                            res = res.copy()
                            res[2, 2, 2, 0] = value * 1024
                            injected.append(c if False else case)
                        return res

                    if path == "reference":
                        local[f"case{case}_xi0_all"]["variations_s_ge_1"]["bulk"]["EH"]["v6_e2_s2"] = str(10**400)
                        injected.append(case)

                    try:
                        nc.evaluate_level2 = inj_eval2
                        np.fft.fftn = inj_fftn
                        nc.run_level2(local, criteria, include_stability=False)
                        detail = "crosscheck returned without raising"
                    except nc.NonFiniteCrosscheckError as exc:
                        detected = (exc.stage == stage and exc.case == case)
                        detail = str(exc)
                    except OverflowError as exc:
                        detected = (path == "reference")
                        detail = str(exc)

            for w in caught_warnings:
                if issubclass(w.category, RuntimeWarning):
                    injection_warnings.append((name, Path(w.filename).name, w.lineno, str(w.message)))
                else:
                    errors.append(f"{name}: unexpected warning: {w.category.__name__}: {w.message}")
            if not injected:
                errors.append(f"{name}: injection never fired")
            if not detected:
                errors.append(f"{name}: not detected ({detail})")

        for name, fn, line, msg in injection_warnings:
            print(f"[verify] suppressed injection-only warning: {name}: {fn}:{line}: {msg}", flush=True)
        print(f"[verify] injection-only RuntimeWarnings suppressed: {len(injection_warnings)}", flush=True)

        # Unmodified numeric paths must pass after restore, without warnings.
        restore()
        nc.evaluate_level1 = actual1
        nc.evaluate_level2 = actual2
        with warnings.catch_warnings(record=True) as normal_warnings:
            warnings.simplefilter("always")
            r1, c1 = nc.run_level1(fresh["level1_s0_e2"]["records"], criteria)
            r2, c2 = nc.run_level2(fresh["level2_s2e22"]["records"], criteria, include_stability=False)
        for w in normal_warnings:
            errors.append(f"warning in restored normal path: {Path(w.filename).name}:{w.lineno}: {w.message}")
        print(f"[verify] warnings in restored normal path: {len(normal_warnings)}", flush=True)
        if not c1 or not c2 or not (all(v is True for v in c1.values()) and all(v is True for v in c2.values())):
            errors.append("unmodified numeric paths failed after restore")
        restore_errors = check_restored(r1, r2, criteria)
        errors.extend(restore_errors)

        # The restoration guard itself must reject finite deviations above the tolerances.
        tols = criteria["numeric_crosscheck_tolerances"]
        for level in (1, 2):
            tol = float(tols["level1_2d_fft_float64_max_scaled_difference" if level == 1
                             else "level2_float64_A_baseline_max_scaled_difference"])
            for field in ("max_absolute_difference", "max_scaled_difference"):
                for sec, key in (("bulk", "EH"), ("boundary", "GHY")):
                    t1 = copy.deepcopy(r1) if level == 1 else r1
                    t2 = copy.deepcopy(r2) if level == 2 else r2
                    block = t1["records"]["case0_xi0_all"]["orig"] if level == 1 else t2["settings_results"]["A_baseline"]["records"]["case0_xi0_all"]
                    rec = block[sec][key]
                    rec[field] = 10 * tol * (rec["scale"] if field == "max_absolute_difference" else 1.0)
                    if not check_restored(t1, t2, criteria):
                        errors.append(f"restoration guard missed finite excess: level {level}, {sec}, {field}")
        print(f"[verify] post-restoration guard: abs and scaled errors checked against tolerances; errors={len(restore_errors)}", flush=True)

    return len(CONTROLS), errors

def check_restored(r1, r2, criteria):
    """Check both absolute and scaled deviations of the restored, unmodified numerical paths."""
    errors = []
    tols = criteria["numeric_crosscheck_tolerances"]
    try:
        l1 = r1["records"]
        l2 = r2["settings_results"]["A_baseline"]["records"]
    except (KeyError, TypeError):
        return ["restored numerical records missing"]
    expected1 = {(f"case{c}_{x}_all", m) for c in (0, 1) for x in ("xi0", "xi1_4") for m in ("orig", "tilde", "naive")}
    expected2 = {f"case{c}_{x}_all" for c in (0, 1) for x in ("xi0", "xi1_4")} | {
        f"case0_{x}_all_tilde" for x in ("xi0", "xi1_4")}
    got1 = {(tag, m) for tag, modes in l1.items() for m in modes}
    if got1 != expected1 or set(l2) != expected2:
        errors.append("restored numerical records do not match the expected grid")
    items = []
    for tag, m in sorted(got1):
        items.append((f"l1/{tag}/{m}", l1[tag][m], float(tols["level1_2d_fft_float64_max_scaled_difference"])))
    for tag in sorted(l2):
        items.append((f"l2/{tag}", l2[tag], float(tols["level2_float64_A_baseline_max_scaled_difference"])))
    for label, recs, tol in items:
        for sec, keys in (("bulk", nc.BULK_KEYS), ("boundary", nc.BOUNDARY_KEYS)):
            for key in keys:
                try:
                    rec = recs[sec][key]
                    ab = rec["max_absolute_difference"]
                    sc = rec["scale"]
                    scaled = rec["max_scaled_difference"]
                except (KeyError, TypeError):
                    errors.append(f"restored record missing: {label}/{sec}/{key}")
                    continue
                vals = (ab, sc, scaled)
                if not all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) for v in vals):
                    errors.append(f"restored non-finite value: {label}/{sec}/{key}")
                    continue
                # Summaries are stored to six significant digits; gate the stored values with the
                # corresponding relative rounding allowance only for the consistency relation.
                if sc < 1 or ab < 0 or scaled < 0 or ab > tol * sc or scaled > tol:
                    errors.append(f"restored tolerance exceeded: {label}/{sec}/{key} abs={ab} scaled={scaled} scale={sc} tol={tol}")
                elif not math.isclose(ab / sc, scaled, rel_tol=2e-5, abs_tol=0.0):
                    errors.append(f"restored absolute/scaled inconsistency: {label}/{sec}/{key}")
    return errors
