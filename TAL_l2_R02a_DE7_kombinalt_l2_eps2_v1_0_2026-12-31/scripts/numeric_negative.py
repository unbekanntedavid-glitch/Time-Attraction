#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Negative controls injecting NaN, Inf, and overflow into both running numerical crosschecks."""
from __future__ import annotations
from contextlib import ExitStack
import copy
import math
from fractions import Fraction
import numpy as np
import numeric_crosscheck as nc

# (name, target_level, injection_path, value, expected_stage, case)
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
    cache1 = {}
    cache2 = {}

    def restore():
        nc.evaluate_level1 = orig_eval1
        nc.evaluate_level2 = orig_eval2
        np.fft.fft2 = orig_fft2
        np.fft.fftn = orig_fftn

    def actual1(case, v, e, mode="orig"):
        key = (case, v, e, mode)
        if key not in cache1:
            cache1[key] = orig_eval1(case, v, e, mode=mode).copy()
        return cache1[key].copy()

    def actual2(case, v, e, s):
        key = (case, v, e, s)
        if key not in cache2:
            cache2[key] = orig_eval2(case, v, e, s).copy()
        return cache2[key].copy()

    with ExitStack() as outer:
        outer.callback(restore)
        for name, level, path, value, stage, case in CONTROLS:
            injected = []
            detected = False
            detail = ""
            with ExitStack() as stack:
                stack.callback(restore)
                if level == "l1":
                    local = copy.deepcopy(fresh["level1_eps2"]["records"])
                    cnt = [0]
                    # 16*8 = 128 grid points per (case, mode); 3 modes per case
                    target = case * 3 * 128 + 37

                    def inj_eval1(c, v, e, mode="orig"):
                        sample = actual1(c, v, e, mode=mode)
                        idx = cnt[0]; cnt[0] += 1
                        if path == "grid" and idx == target:
                            sample[0] = value
                            injected.append(c)
                        return sample

                    fft_calls = [0]
                    def inj_fft2(*args, **kwargs):
                        res = orig_fft2(*args, **kwargs)
                        call_i = fft_calls[0]; fft_calls[0] += 1
                        c = call_i // 3
                        m = call_i % 3
                        if c == case and m == 0 and path in ("Fourier", "scaled", "difference"):
                            res = res.copy()
                            idx = (6, 2, 0) if path == "scaled" else (2, 1, 0)
                            res[idx] = value * 16 * 8
                            injected.append(c)
                        return res

                    if path == "difference":
                        local[f"case{case}_all"]["original"]["EH"]["v2_e1"] = str(-(10**308))
                        scaled = value / (.25**2 * .15)
                        ref_f = float(Fraction(local[f"case{case}_all"]["original"]["EH"]["v2_e1"]))
                        if not (np.isfinite(scaled) and math.isfinite(ref_f)):
                            errors.append(f"{name}: overflow test did not start from finite operands")

                    try:
                        nc.evaluate_level1 = inj_eval1
                        np.fft.fft2 = inj_fft2
                        nc.run_level1(local, criteria)
                        detail = "crosscheck returned without raising"
                    except nc.NonFiniteCrosscheckError as exc:
                        detected = (injected == [case] and exc.stage == stage and exc.case == case)
                        detail = str(exc)
                    except Exception as exc:
                        detail = f"unexpected {type(exc).__name__}: {exc}"
                else:
                    local = copy.deepcopy(fresh["level2_combined"])
                    cnt = [0]
                    # 16*6*6 = 576 grid points per case
                    target = case * 576 + 115

                    def inj_eval2(c, v, e, s):
                        sample = actual2(c, v, e, s)
                        idx = cnt[0]; cnt[0] += 1
                        if path == "grid" and idx == target:
                            sample[0] = value
                            injected.append(c)
                        return sample

                    fft_calls = [0]
                    def inj_fftn(*args, **kwargs):
                        res = orig_fftn(*args, **kwargs)
                        c = fft_calls[0]; fft_calls[0] += 1
                        if c == case and path == "Fourier":
                            res = res.copy()
                            res[2, 1, 1, 0] = value * 16 * 6 * 6
                            injected.append(c)
                        return res

                    if path == "reference":
                        local["differences"][f"case{case}_all"]["EH"]["v2_e1_s1"] = str(10**400)
                        injected.append(case)

                    try:
                        nc.evaluate_level2 = inj_eval2
                        np.fft.fftn = inj_fftn
                        nc.run_level2(local, criteria, include_stability=False)
                        detail = "crosscheck returned without raising"
                    except nc.NonFiniteCrosscheckError as exc:
                        detected = (injected == [case] and exc.stage == stage and exc.case == case)
                        detail = str(exc)
                    except Exception as exc:
                        detail = f"unexpected {type(exc).__name__}: {exc}"

            if (nc.evaluate_level1 is not orig_eval1 or nc.evaluate_level2 is not orig_eval2
                or np.fft.fft2 is not orig_fft2 or np.fft.fftn is not orig_fftn):
                detected = False
                detail += "; injected functions were not restored"
            print(f"[negative control] {name}: {'detected' if detected else 'NOT detected'} [{detail}]")
            if not detected:
                errors.append(f"negative control not detected: {name}")

        # Verify unmodified numerical paths reproduce stored numerical records after restoration
        with ExitStack() as stack:
            stack.callback(restore)
            nc.evaluate_level1 = actual1
            nc.evaluate_level2 = actual2
            try:
                d1, c1 = nc.run_level1(fresh["level1_eps2"]["records"], criteria)
                d2, c2 = nc.run_level2(fresh["level2_combined"], criteria, include_stability=False)
                ok1 = (all(v is True for v in c1.values())
                       and d1 == fresh["numerical_crosscheck"]["level1_eps2"])
                ok2 = (all(v is True for v in c2.values())
                       and d2 == fresh["numerical_crosscheck"]["level2_combined"]["settings_results"]["A_baseline"])
                ok = ok1 and ok2
            except Exception as exc:
                print(f"[numeric control] unmodified numerical paths: failed: {type(exc).__name__}: {exc}")
                ok = False
        print(f"[numeric control] unmodified numerical paths after restoration: {'passed' if ok else 'FAILED'}")
        if not ok:
            errors.append("numeric control failed: unmodified numerical paths after restoration")
    return errors
