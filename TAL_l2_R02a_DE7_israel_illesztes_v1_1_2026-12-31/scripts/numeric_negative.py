#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Ten running numerical negative controls (NaN, Inf, -Inf, complex NaN, overflow) across level-1 and level-2 paths."""
from __future__ import annotations
import math
import numpy as np
from numeric_crosscheck import run_level1_2d_fft, run_level2_3d_setting

def run_numeric_negative_controls(l1_result, l2_result, criteria):
    results = []

    def expect_fail(name, fn):
        try:
            fn()
        except ValueError as exc:
            msg = str(exc)
            print(f"[negative control] {name}: detected [{msg}]")
            results.append((name, True, msg))
            return
        raise RuntimeError(f"Negative control {name} was NOT detected!")

    # 5 Level-1 running numerical injections
    def h_l1_nan(stage, *args):
        if stage == "l1_grid" and args[0] == "orig":
            args[1]["jump_K_trace"][3, 2] = float("nan")
        elif stage in ("l1_scaled", "l1_err"):
            return args[-1]
    expect_fail("l1_grid_NaN", lambda: run_level1_2d_fft(l1_result, hook=h_l1_nan))

    def h_l1_inf(stage, *args):
        if stage == "l1_grid" and args[0] == "orig":
            args[1]["GHY_jump_density"][2, 1] = float("inf")
        elif stage in ("l1_scaled", "l1_err"):
            return args[-1]
    expect_fail("l1_grid_Inf", lambda: run_level1_2d_fft(l1_result, hook=h_l1_inf))

    def h_l1_fnan(stage, *args):
        if stage == "l1_fourier" and args[0] == "orig" and args[1] == "jump_K_trace":
            args[2][1, 1] = float("nan")
        elif stage in ("l1_scaled", "l1_err"):
            return args[-1]
    expect_fail("l1_Fourier_NaN", lambda: run_level1_2d_fft(l1_result, hook=h_l1_fnan))

    def h_l1_sc_ovf(stage, *args):
        if stage == "l1_scaled" and args[0] == "orig" and args[1] == "jump_K_trace" and args[2] == 6 and args[3] == 2:
            return complex(float("inf"), 0.0)
        if stage in ("l1_scaled", "l1_err"):
            return args[-1]
    expect_fail("l1_scaled_Fourier_overflow", lambda: run_level1_2d_fft(l1_result, hook=h_l1_sc_ovf))

    def h_l1_err_ovf(stage, *args):
        if stage == "l1_err" and args[0] == "orig" and args[1] == "jump_J1_norm" and args[2] == 2 and args[3] == 1:
            return float("inf")
        if stage in ("l1_scaled", "l1_err"):
            return args[-1]
    expect_fail("l1_individual_error_overflow", lambda: run_level1_2d_fft(l1_result, hook=h_l1_err_ovf))

    # 5 Level-2 running numerical injections
    def run_l2_A(hook):
        return run_level2_3d_setting(l2_result, "A_baseline", 14, 6, 6, 0.22, 0.10, 0.12, mp_dps=None, hook=hook)

    def h_l2_nan(stage, *args):
        if stage == "l2_grid":
            args[1]["jump_K_trace"][2, 1, 1] = float("nan")
        elif stage == "l2_ref":
            return args[-1]
    expect_fail("l2_grid_NaN", lambda: run_l2_A(h_l2_nan))

    def h_l2_ninf(stage, *args):
        if stage == "l2_grid":
            args[1]["Q_trace_formal_diagnostic"][2, 1, 1] = float("-inf")
        elif stage == "l2_ref":
            return args[-1]
    expect_fail("l2_grid_negative_Inf", lambda: run_l2_A(h_l2_ninf))

    def h_l2_cnan(stage, *args):
        if stage == "l2_grid":
            args[1]["jump_J3_tan_t"][1, 1, 1] = complex(1.0, float("nan"))
        elif stage == "l2_ref":
            return args[-1]
    expect_fail("l2_grid_imaginary_NaN", lambda: run_l2_A(h_l2_cnan))

    def h_l2_finf(stage, *args):
        if stage == "l2_fourier" and args[1] == "jump_K_trace":
            args[2][0, 1, 1] = float("inf")
        elif stage == "l2_ref":
            return args[-1]
    expect_fail("l2_Fourier_Inf", lambda: run_l2_A(h_l2_finf))

    def h_l2_ref_ovf(stage, *args):
        if stage == "l2_ref" and args[1] == "jump_K_trace" and args[2] == 2 and args[3] == 1 and args[4] == 1:
            return float("inf")
        if stage == "l2_ref":
            return args[-1]
    expect_fail("l2_reference_overflow", lambda: run_l2_A(h_l2_ref_ovf))

    # Verify unmodified numerical paths pass cleanly after restoration:
    # IJ-02 (v1.1): both the absolute and the scaled maximum error must be finite AND within the
    # pre-fixed scaled tolerance of the corresponding setting (level-1 2D FFT; level-2 A baseline).
    tol = criteria["numeric_crosscheck_tolerances"]
    t1 = float(tol["level1_2d_fft_float64_max_scaled_err"])
    t2 = float(tol["level2_float64_baseline_max_scaled_err"])
    ok1 = run_level1_2d_fft(l1_result)
    ok2 = run_l2_A(None)
    restore = {}
    for lab, res, t in (("level1_2d_fft", ok1, t1), ("level2_A_baseline", ok2, t2)):
        a, s = res["max_abs_err"], res["max_scaled_err"]
        finite = math.isfinite(a) and math.isfinite(s)
        restore[lab] = dict(max_abs_err=a, max_scaled_err=s, tolerance=t,
                            finite=finite, abs_within_tol=bool(finite and a <= t), scaled_within_tol=bool(finite and s <= t))
        if not (finite and a <= t and s <= t):
            raise RuntimeError(f"Unmodified numerical path {lab} failed after negative controls: {restore[lab]}")
    print("[numeric control] unmodified numerical paths after restoration: finite and within abs and scaled tolerances: passed")
    return results, restore
    raise RuntimeError("unreachable")
