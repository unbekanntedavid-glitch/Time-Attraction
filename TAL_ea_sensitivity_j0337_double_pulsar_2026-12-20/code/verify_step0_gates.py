#!/usr/bin/env python3
"""verify_eos_gate.py — Checkpoint 1A: Fail-hard EOS & Baryon-Number Verification Gate.

MUST pass BEFORE any stellar model, allowed-region, or channel-ranking calculation.
Verifies:
  1. Exact unit conversions (CGS <-> SI <-> geometric G=c=1 [km^-2]) for P, eps, rho_0, n_B, mu_B.
  2. Strict separation of mass-energy density eps vs rest-mass density rho_0 = m_B * n_B,
     with explicit m_B = m_u = 1.66053906660e-24 g and thermodynamic first-law check
     d(eps)/dn_B == (eps + P)/n_B == mu_B across the entire stellar density range.
  3. Interpolation verification: strict monotonicity of P(H), eps(H), rho_0(H), n_B(H),
     causality 0 < dP/deps <= 1 up to M_max, and CubicSpline vs PCHIP residuals on
     tabulated LALSuite EOSs (APR, DD2).
  4. Explicit fixed-baryon-number (N_B = integral 4*pi*r^2 e^Lambda n_B dr) vs fixed-hc test.
  5. Strict fail-hard negative controls (NC-01 .. NC-04) asserting exact exception subclass,
     exact error_code, and expected reason substring.

Note: Passing these positive and negative controls establishes a verified foundation ensuring
all downstream bounds apply to the exact same physical model — it is not by itself a physical
confirmation of TAL.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import gzip
import json
import math
import os
import sys
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
DATA_DIR = os.path.join(ROOT_DIR, "data", "lalsuite")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from tal_exceptions import (
    EOSUnitError,
    MissingBaryonDensityError,
    NonFiniteInputError,
    ForbiddenExtrapolationError,
    EOSThermodynamicError,
)
from unified_tal_model import (
    ThermodynamicNuclearEOS,
    solve_tov_star_full,
    compute_ns_structure_and_sensitivities,
    M_B_CGS, M_B_SI, RHO_TO_KM, P_TO_KM, G_CGS, C_CGS, RHO_TO_SI, P_TO_SI, EPS_CGS_TO_SI, FM3_PER_CM3,
)

EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]


def run_strict_negative_control(nc_id, description, fn, expected_cls, expected_code, expected_substr):
    """Execute a negative control; PASSES ONLY if exact exception subclass, error_code, and reason match."""
    try:
        fn()
    except Exception as exc:
        cls_ok = isinstance(exc, expected_cls)
        code_obs = getattr(exc, "error_code", None)
        code_ok = (code_obs == expected_code)
        reason_ok = (expected_substr.lower() in str(exc).lower())
        passed = bool(cls_ok and code_ok and reason_ok)
        record = {
            "id": nc_id,
            "description": description,
            "expected_exception": expected_cls.__name__,
            "observed_exception": type(exc).__name__,
            "expected_error_code": expected_code,
            "observed_error_code": code_obs,
            "expected_reason_substr": expected_substr,
            "observed_message": str(exc),
            "passed": passed,
        }
        if not passed:
            raise AssertionError(
                f"NEGATIVE CONTROL {nc_id} FAILED: expected ({expected_cls.__name__}, {expected_code}, '{expected_substr}') "
                f"but got ({type(exc).__name__}, {code_obs}, '{exc}')"
            )
        return record
    raise AssertionError(
        f"NEGATIVE CONTROL {nc_id} FAILED: no exception was raised (expected {expected_cls.__name__} / {expected_code})."
    )


def verify_tabulated_spline_residuals():
    """Compare CubicSpline vs PCHIP in log10 P(log10 rho) on official LALSuite tables (APR, DD2)."""
    tab_checks = {}
    for eos_name, fname in [
        ("APR", "LALSimNeutronStarEOS_APR.dat.gz"),
        ("DD2", "LALSimNeutronStarEOS_GPPVA_DD2_BSK24.dat.gz"),
    ]:
        fpath = os.path.join(DATA_DIR, fname)
        with gzip.open(fpath, "rt", encoding="utf-8") as f:
            rows = []
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.split()
                if len(parts) >= 2:
                    p_si = float(parts[0])
                    eps_si = float(parts[1])
                    if p_si > 0.0 and eps_si > 0.0:
                        rows.append((math.log10(eps_si), math.log10(p_si)))
        arr = np.array(rows, dtype=float)
        # LALSuite tables are in geometric SI [m^-2]; stellar core/crust range log10(eps [m^-2]) in [-14.0, -9.5]
        mask = (arr[:, 0] >= -14.0) & (arr[:, 0] <= -9.5)
        sub = arr[mask]
        x, y = sub[:, 0], sub[:, 1]
        # Remove any duplicate x
        _, idx = np.unique(x, return_index=True)
        x, y = x[idx], y[idx]
        cs = CubicSpline(x, y)
        pc = PchipInterpolator(x, y)
        x_mid = 0.5 * (x[:-1] + x[1:])
        max_abs_diff_dex = float(np.max(np.abs(cs(x_mid) - pc(x_mid))))
        rel_p_diff = float(10.0 ** max_abs_diff_dex - 1.0)
        tab_checks[eos_name] = {
            "table_file": fname,
            "points_in_stellar_range": int(len(x)),
            "max_cubic_vs_pchip_dex": max_abs_diff_dex,
            "max_cubic_vs_pchip_rel_P": rel_p_diff,
            "passed": bool(rel_p_diff < 5e-2),
        }
        if not tab_checks[eos_name]["passed"]:
            raise AssertionError(f"Tabulated spline residual too large for {eos_name}: {rel_p_diff}")
    return tab_checks


def run_eos_gate():
    # 1. Exact unit conversion audit
    unit_audit = {
        "m_B_definition": "CODATA 2018 atomic mass unit m_u (CompOSE / LALSuite standard)",
        "m_B_cgs_g": M_B_CGS,
        "m_B_si_kg": M_B_SI,
        "G_cgs": G_CGS,
        "c_cgs": C_CGS,
        "RHO_TO_KM_geom_per_cgs": RHO_TO_KM,
        "P_TO_KM_geom_per_cgs": P_TO_KM,
        "RHO_TO_SI_per_cgs": RHO_TO_SI,
        "P_TO_SI_per_cgs": P_TO_SI,
        "EPS_CGS_TO_SI": EPS_CGS_TO_SI,
        "exact_identity_check_P_over_RHO_times_c2": float((P_TO_KM / RHO_TO_KM) * (C_CGS ** 2)),
    }
    if abs(unit_audit["exact_identity_check_P_over_RHO_times_c2"] - 1.0) > 1e-14:
        raise EOSUnitError("Internal geometric unit conversion identity (P_TO_KM/RHO_TO_KM)*c^2 != 1.")

    eos_reports = {}
    for eos_name in EOS_LIST:
        eos = ThermodynamicNuclearEOS(eos_name, units="geom_km")
        # Check across stellar log-enthalpy grid H in [1e-3, 0.45] (covers 1.0 to >2.0 M_sun)
        H_grid = np.linspace(1e-3, 0.45, 225)
        eps_arr = np.zeros_like(H_grid)
        P_arr = np.zeros_like(H_grid)
        rho0_arr = np.zeros_like(H_grid)
        nB_arr = np.zeros_like(H_grid)
        cs2_arr = np.zeros_like(H_grid)

        for i, H in enumerate(H_grid):
            st_g = eos.state_full(float(H), units="geom_km")
            st_c = eos.state_full(float(H), units="cgs")
            st_s = eos.state_full(float(H), units="si")
            # Cross-unit identity checks
            err_p_si = abs(st_s["P"] - st_c["P"] * P_TO_SI) / max(st_s["P"], 1e-30)
            err_e_si = abs(st_s["eps"] - st_c["eps"] * EPS_CGS_TO_SI) / max(st_s["eps"], 1e-30)
            err_r_si = abs(st_s["rho_0"] - st_c["rho_0"] * RHO_TO_SI) / max(st_s["rho_0"], 1e-30)
            err_nb = abs(st_g["n_B_fm3"] * FM3_PER_CM3 - st_c["n_B_cm3"]) / max(st_c["n_B_cm3"], 1e-30)
            if max(err_p_si, err_e_si, err_r_si, err_nb) > 1e-13:
                raise EOSUnitError(f"Unit conversion mismatch in {eos_name} at H={H}")

            eps_arr[i] = st_g["eps"]
            P_arr[i] = st_g["P"]
            rho0_arr[i] = st_g["rho_0"]
            nB_arr[i] = st_g["n_B_fm3"]
            cs2_arr[i] = st_g["cs2"]

        # Monotonicity checks
        mono_P = bool(np.all(np.diff(P_arr) > 0.0))
        mono_eps = bool(np.all(np.diff(eps_arr) > 0.0))
        mono_rho0 = bool(np.all(np.diff(rho0_arr) > 0.0))
        mono_nB = bool(np.all(np.diff(nB_arr) > 0.0))
        if not (mono_P and mono_eps and mono_rho0 and mono_nB):
            raise EOSThermodynamicError(f"Monotonicity violation in {eos_name}")

        # Causality check 0 < cs2 <= 1 across [1e-3, 0.45]
        cs2_min = float(np.min(cs2_arr))
        cs2_max = float(np.max(cs2_arr))
        causal = bool((cs2_min > 0.0) and (cs2_max <= 1.0))
        if not causal:
            raise EOSThermodynamicError(f"Causality violation in {eos_name}: cs2 in [{cs2_min}, {cs2_max}]")

        # Strict separation of eps vs rho_0: at H=0.25 (typical 1.4 Msun core), eps > rho_0 strictly!
        st_core = eos.state_full(0.25, units="geom_km")
        eps_vs_rho0_diff = float((st_core["eps"] - st_core["rho_0"]) / st_core["eps"])
        if eps_vs_rho0_diff <= 0.05:
            raise EOSThermodynamicError(
                f"eps and rho_0 not separated at core H=0.25 for {eos_name}: rel_diff={eps_vs_rho0_diff}"
            )

        # Thermodynamic first-law check: d(eps)/dn_B == (eps + P)/n_B via centered finite differences
        max_thermo_err = 0.0
        for H_test in [0.02, 0.05, 0.10, 0.20, 0.30, 0.40]:
            dH = 1e-5
            sp = eos.state_full(H_test + dH, units="geom_km")
            sm = eos.state_full(H_test - dH, units="geom_km")
            s0 = eos.state_full(H_test, units="geom_km")
            deps_dnB = (sp["eps"] - sm["eps"]) / (sp["n_B_fm3"] - sm["n_B_fm3"])
            rhs = (s0["eps"] + s0["P"]) / s0["n_B_fm3"]
            rel_err = abs(deps_dnB - rhs) / abs(rhs)
            max_thermo_err = max(max_thermo_err, rel_err)
        if max_thermo_err > 1e-5:
            raise EOSThermodynamicError(f"First-law d(eps)/dn_B != (eps+P)/n_B for {eos_name}: err={max_thermo_err}")

        # Fixed-N_B vs fixed-hc diagnostic at 1.40 M_sun
        star14 = compute_ns_structure_and_sensitivities(eos_name, 1.40)
        if star14["dNb_rel_conservation"] > 1e-10:
            raise EOSThermodynamicError(f"Baryon number conservation error too large: {star14['dNb_rel_conservation']}")
        if star14["fixed_NB_vs_fixed_hc_rel_diff"] < 0.10:
            raise EOSThermodynamicError("Fixed-N_B and fixed-hc sensitivities failed to show physical distinction.")

        eos_reports[eos_name] = {
            "monotonic_P_eps_rho0_nB": True,
            "cs2_min_to_0p45": cs2_min,
            "cs2_max_to_0p45": cs2_max,
            "causal_up_to_H0p45": causal,
            "core_H0p25_eps_minus_rho0_over_eps": eps_vs_rho0_diff,
            "first_law_max_rel_err": float(max_thermo_err),
            "star_1p40_R_km": star14["R_km"],
            "star_1p40_C": star14["C"],
            "star_1p40_binding_frac": star14["binding_frac"],
            "star_1p40_sG_fixed_NB": star14["s_G_fixed_NB"],
            "star_1p40_sG_wrong_fixed_hc": star14["s_G_wrong_fixed_hc"],
            "star_1p40_dNb_rel_conservation": star14["dNb_rel_conservation"],
            "star_1p40_komar_mass_rel_err": star14["komar_mass_rel_err"],
            "passed": True,
        }

    tab_residuals = verify_tabulated_spline_residuals()

    # 5. STRICT FAIL-HARD NEGATIVE CONTROLS (NC-01 .. NC-04)
    eos_sly = ThermodynamicNuclearEOS("SLy4", units="geom_km")
    neg_controls = []

    # NC-01: Wrong units
    neg_controls.append(run_strict_negative_control(
        "NC-01",
        "Inject unrecognized unit system 'imperial_psi' into ThermodynamicNuclearEOS",
        lambda: ThermodynamicNuclearEOS("SLy4", units="imperial_psi"),
        EOSUnitError, "E_UNIT_MISMATCH", "unrecognized unit system",
    ))

    # NC-02: Missing / zeroed baryon number density n_B
    class _BrokenNoBaryonEOS:
        name = "BrokenNoNB"
        H_max_domain = 1.0
        def state_full(self, H, units="geom_km"):
            return {"eps": 1e-4, "P": 1e-5, "rho_0": None, "n_B_fm3": None, "mu_B_over_mBc2": 1.0, "cs2": 0.1, "units": units}

    neg_controls.append(run_strict_negative_control(
        "NC-02",
        "Inject missing baryon density (rho_0=None, n_B=None) into TOV solver",
        lambda: solve_tov_star_full(_BrokenNoBaryonEOS(), 0.20, g_scale=1.0, require_baryon_density=True),
        MissingBaryonDensityError, "E_MISSING_NB", "missing or non-positive baryon density",
    ))

    # NC-03: Non-finite data (NaN / +Inf)
    neg_controls.append(run_strict_negative_control(
        "NC-03a",
        "Inject NaN log-enthalpy H into EOS state_full",
        lambda: eos_sly.state_full(float("nan")),
        NonFiniteInputError, "E_NONFINITE_DATA", "non-finite value",
    ))
    neg_controls.append(run_strict_negative_control(
        "NC-03b",
        "Inject +Inf log-enthalpy H into EOS state_full",
        lambda: eos_sly.state_full(float("inf")),
        NonFiniteInputError, "E_NONFINITE_DATA", "non-finite value",
    ))

    # NC-04: Forbidden extrapolation outside tabulated domain
    neg_controls.append(run_strict_negative_control(
        "NC-04a",
        "Query EOS above H_max_domain (forbidden upper extrapolation)",
        lambda: eos_sly.state_full(eos_sly.H_max_domain + 0.5),
        ForbiddenExtrapolationError, "E_FORBIDDEN_EXTRAPOLATION", "outside tabulated domain",
    ))
    neg_controls.append(run_strict_negative_control(
        "NC-04b",
        "Query EOS at negative H = -0.05 (forbidden lower extrapolation)",
        lambda: eos_sly.state_full(-0.05),
        ForbiddenExtrapolationError, "E_FORBIDDEN_EXTRAPOLATION", "outside tabulated domain",
    ))

    report = {
        "meta": {
            "checkpoint": "Checkpoint 1A — Fail-Hard EOS & Baryon-Number Gate",
            "scope_note": "Passing these positive and negative controls establishes a verified foundation so all downstream bounds apply to the exact same physical model; it is not by itself a physical confirmation of TAL.",
            "author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "license": "CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        },
        "unit_audit": unit_audit,
        "eos_positive_gates": eos_reports,
        "tabulated_spline_residuals": tab_residuals,
        "negative_controls": neg_controls,
        "all_positive_passed": all(v["passed"] for v in eos_reports.values()) and all(v["passed"] for v in tab_residuals.values()),
        "all_negative_passed": all(nc["passed"] for nc in neg_controls),
    }

    out_path = os.path.join(RES_DIR, "checkpoint1a_eos_gate.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    print(f"[Checkpoint 1A] EOS Positive Gates: {len(eos_reports)}/4 EOSs PASSED, 2/2 LALSuite spline checks PASSED.")
    for e, r in eos_reports.items():
        print(
            f"  {e:5s}: first_law_err={r['first_law_max_rel_err']:.2e}, "
            f"(eps-rho0)/eps={r['core_H0p25_eps_minus_rho0_over_eps']:.3f}, "
            f"cs2_max={r['cs2_max_to_0p45']:.3f}, "
            f"BE/M(1.4)={r['star_1p40_binding_frac']:.4f}, "
            f"sG(N_B)={r['star_1p40_sG_fixed_NB']:.4f} vs wrong_hc={r['star_1p40_sG_wrong_fixed_hc']:.4f}"
        )
    print(f"[Checkpoint 1A] Negative Controls: {len(neg_controls)}/{len(neg_controls)} PASSED (exact class + error_code + reason).")
    for nc in neg_controls:
        print(f"  {nc['id']:6s}: {nc['observed_exception']} [{nc['observed_error_code']}] -> PASS")


if __name__ == "__main__":
    run_eos_gate()
