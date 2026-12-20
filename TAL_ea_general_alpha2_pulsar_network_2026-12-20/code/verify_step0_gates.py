#!/usr/bin/env python3
"""verify_step0_gates.py — Step 0: Fail-Hard EOS, General-alpha_2 Model & Typed-Exception Negative Controls.

Implements S03 (format-aware DD2/APR table spline audit + raw-table and wrapper-state NaN rejection)
and Rule 3 (per-EOS M_max, causal stability c_s^2 <= 1, and dM/dh_c > 0 verification at 2.01 M_sun),
plus 8/8 strict typed-exception negative controls covering all 6 required TALGateError subclasses.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq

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
    CrossBranchMismatchError,
    StabilityDomainError,
)
from eos_nuclear import load_tabulated_eos_cgs
from unified_tal_model import (
    ThermodynamicNuclearEOS,
    get_thermo_eos,
    solve_tov_star_full,
    compute_ns_structure_and_sensitivities,
    alpha2_min_ghost,
    c2_from_c14_alpha2,
    s0_sq_from_c14_alpha2,
    ea_observables_c13_zero_general,
    ea_observables_general,
    verify_cross_branch_identity,
    M_B_CGS, M_B_SI, RHO_TO_KM, P_TO_KM, G_CGS, C_CGS, RHO_TO_SI, P_TO_SI, EPS_CGS_TO_SI,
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


def verify_general_alpha2_identities():
    """Verify exact c_2(c_14, alpha_2) and s_0^2(c_14, alpha_2) = c_14/(c_14 + 2*alpha_2) across general points."""
    max_a2_err = 0.0
    max_s0_err = 0.0
    checks = []
    for c14 in (1e-8, 1e-6, 1e-4, 1e-2):
        a2_min = alpha2_min_ghost(c14)
        for frac in (0.0, 0.25, 0.5, 0.9, 0.99):
            a2 = frac * a2_min  # strictly inside Cherenkov-safe + no-ghost window (a2_min, 0]
            obs = ea_observables_c13_zero_general(c14, 3.0, a2, strict_stability=True)
            obs_gen = ea_observables_general(obs["c1"], obs["c2"], obs["c3"], obs["c4"])
            s0_closed = s0_sq_from_c14_alpha2(c14, a2)
            a2_err = abs(obs_gen["alpha2"] - a2) / max(1e-16, abs(a2), c14)
            s0_err = abs(obs_gen["s0_sq"] - s0_closed) / max(1.0, abs(s0_closed))
            max_a2_err = max(max_a2_err, a2_err)
            max_s0_err = max(max_s0_err, s0_err)
            checks.append({
                "c14": c14, "alpha2": a2, "c2": obs["c2"],
                "s0_sq": obs["s0_sq"], "a2_rel_err": a2_err, "s0_rel_err": s0_err,
            })
    assert max_a2_err < 1e-13, f"alpha2 identity error too large: {max_a2_err}"
    assert max_s0_err < 1e-13, f"s0^2 identity error too large: {max_s0_err}"
    return {
        "n_checked": len(checks),
        "max_alpha2_rel_err": float(max_a2_err),
        "max_s0_sq_rel_err": float(max_s0_err),
        "exact_s0_sq_formula": "s_0^2 = c_14 / (c_14 + 2*alpha_2)",
        "exact_c2_formula": "c_2 = c_14^2 / [(2 - c_14)*alpha_2 + c_14*(1 - 2*c_14)]",
        "cherenkov_no_ghost_window": "-(c_14*(1 - 2*c_14))/(2 - c_14) < alpha_2 <= 0 for 0 < c_14 < 0.5",
        "passed": True,
    }


def verify_tabulated_spline_residuals():
    """S03: Format-aware CubicSpline vs PCHIP check in log10 P(log10 rho_cgs) for APR (2-col) and DD2 (9-col)."""
    tab_checks = {}
    for eos_name, fname, fmt in [
        ("APR", "LALSimNeutronStarEOS_APR.dat.gz", "lalsuite_2col"),
        ("DD2", "LALSimNeutronStarEOS_GPPVA_DD2_BSK24.dat.gz", "compose_dd2"),
    ]:
        fpath = os.path.join(DATA_DIR, fname)
        rho_cgs, p_cgs = load_tabulated_eos_cgs(fpath, fmt=fmt)
        xi_raw = np.log10(rho_cgs)
        zeta_raw = np.log10(p_cgs)
        keep = [0]
        for i in range(1, len(xi_raw)):
            if xi_raw[i] > xi_raw[keep[-1]] + 1e-6 and zeta_raw[i] > zeta_raw[keep[-1]] + 1e-7:
                keep.append(i)
        xi_tab = xi_raw[keep]
        zeta_tab = zeta_raw[keep]
        # Stellar crust-to-core range log10(rho [g/cm^3]) in [11.0, 15.4]
        mask = (xi_tab >= 11.0) & (xi_tab <= 15.4)
        xi_s = xi_tab[mask]
        z_s = zeta_tab[mask]
        assert len(xi_s) >= 20, f"Too few points for {eos_name} ({fmt}): {len(xi_s)}"
        cs = CubicSpline(xi_s, z_s)
        pc = PchipInterpolator(xi_s, z_s)
        x_mid = 0.5 * (xi_s[:-1] + xi_s[1:])
        rel_diff = np.abs(10.0**cs(x_mid) - 10.0**pc(x_mid)) / (10.0**pc(x_mid))
        tab_checks[eos_name] = {
            "table_file": fname,
            "format": fmt,
            "n_points_stellar_range": int(len(xi_s)),
            "xi_range_log10_cgs": [float(xi_s[0]), float(xi_s[-1])],
            "max_rel_diff_cs_vs_pchip": float(np.max(rel_diff)),
            "median_rel_diff_cs_vs_pchip": float(np.median(rel_diff)),
            "passed": bool(np.max(rel_diff) < 0.05),
        }
        assert tab_checks[eos_name]["passed"], f"Spline check failed for {eos_name}"
    return tab_checks


def verify_eos_positive_gates():
    """Positive thermodynamic, causality, baryon-number, and Rule 3 (2.01 M_sun) gates across all 4 EOSs."""
    out = {}
    for name in EOS_LIST:
        eos = get_thermo_eos(name)
        h_grid = np.linspace(1e-4, 0.45, 300)
        eps_a, p_a, rho0_a, nB_a, cs2_a = [], [], [], [], []
        for h in h_grid:
            st = eos.state_full(float(h), units="geom_km")
            eps_a.append(st["eps"])
            p_a.append(st["P"])
            rho0_a.append(st["rho_0"])
            nB_a.append(st["n_B_fm3"])
            cs2_a.append(st["cs2"])
        eps_a, p_a, rho0_a, nB_a, cs2_a = map(np.array, (eps_a, p_a, rho0_a, nB_a, cs2_a))
        monotone = bool(
            np.all(np.diff(p_a) > 0) and np.all(np.diff(eps_a) > 0)
            and np.all(np.diff(rho0_a) > 0) and np.all(np.diff(nB_a) > 0)
        )
        # First-law residual: d(eps)/d(rho_0) == (eps + P)/rho_0 via exact central finite difference in H
        fl_errs = []
        for h in np.linspace(0.01, 0.45, 60):
            dh = 1e-5 * h
            sp_h = eos.state_full(float(h + dh), units="geom_km")
            sm_h = eos.state_full(float(h - dh), units="geom_km")
            s0_h = eos.state_full(float(h), units="geom_km")
            deps_drho0 = (sp_h["eps"] - sm_h["eps"]) / (sp_h["rho_0"] - sm_h["rho_0"])
            mu_ex = (s0_h["eps"] + s0_h["P"]) / s0_h["rho_0"]
            fl_errs.append(abs(deps_drho0 - mu_ex) / mu_ex)
        first_law_err = float(max(fl_errs))

        # Reference 1.40 M_sun fixed-N_B check
        st14 = compute_ns_structure_and_sensitivities(name, 1.40)

        # Rule 3: M_max and causal stability at 2.01 M_sun
        hc_scan = np.linspace(0.08, min(0.85, eos.H_max_domain - 1e-3), 45)
        m_scan = [solve_tov_star_full(eos, float(h), 1.0)["M_msun"] for h in hc_scan]
        idx_max = int(np.argmax(m_scan))
        m_max_gr = float(m_scan[idx_max])
        hc_mmax = float(hc_scan[idx_max])

        # Bracket 2.01 M_sun on ascending branch
        hc_lo = hc_hi = None
        for i in range(idx_max):
            if m_scan[i] <= 2.01 <= m_scan[i + 1]:
                hc_lo, hc_hi = float(hc_scan[i]), float(hc_scan[i + 1])
                break
        supports_201 = hc_lo is not None
        if supports_201:
            hc201 = float(brentq(lambda h: solve_tov_star_full(eos, h, 1.0)["M_msun"] - 2.01, hc_lo, hc_hi, xtol=1e-11))
            s201 = solve_tov_star_full(eos, hc201, 1.0)
            s201_p = solve_tov_star_full(eos, hc201 + 1e-3, 1.0)
            dM_dhc_201 = float((s201_p["M_msun"] - s201["M_msun"]) / 1e-3)
            h_prof = np.linspace(1e-4, hc201, 250)
            cs2_max_201 = float(max(eos.state_full(float(h), units="geom_km")["cs2"] for h in h_prof))
            causal_201 = bool(cs2_max_201 <= 1.0)
            stable_201 = bool(dM_dhc_201 > 0.0)
        else:
            hc201 = dM_dhc_201 = cs2_max_201 = float("nan")
            causal_201 = stable_201 = False

        passed = bool(
            monotone and first_law_err < 1e-6 and st14["dNb_rel_conservation"] < 1e-10
            and supports_201 and causal_201 and stable_201
        )
        assert passed, f"EOS positive gate failed for {name}"
        out[name] = {
            "monotonic_P_eps_rho0_nB": monotone,
            "first_law_max_rel_err": first_law_err,
            "star_1p40_R_km": st14["R_km"],
            "star_1p40_C": st14["C"],
            "star_1p40_sG_fixed_NB": st14["s_G_fixed_NB"],
            "star_1p40_dNb_rel_conservation": st14["dNb_rel_conservation"],
            "M_max_GR_Msun": m_max_gr,
            "hc_at_M_max": hc_mmax,
            "supports_2p01_Msun": supports_201,
            "hc_at_2p01_Msun": hc201,
            "R_km_at_2p01_Msun": float(s201["R_km"]),
            "C_at_2p01_Msun": float(s201["C"]),
            "dM_dhc_at_2p01_Msun": dM_dhc_201,
            "cs2_max_interior_2p01_Msun": cs2_max_201,
            "causal_at_2p01_Msun": causal_201,
            "stable_branch_at_2p01_Msun": stable_201,
            "passed": passed,
        }
    return out


def run_all_negative_controls():
    """Run all 8/8 dedicated typed-exception negative controls (including S03 raw/wrapper NaN + StabilityDomainError)."""
    eos_sly = get_thermo_eos("SLy4")
    ncs = []

    # NC-01: EOSUnitError
    ncs.append(run_strict_negative_control(
        "NC-01", "Unrecognized unit system rejected with EOSUnitError",
        lambda: ThermodynamicNuclearEOS("SLy4", units="furlongs_per_fortnight"),
        EOSUnitError, "E_UNIT_MISMATCH", "unrecognized unit system",
    ))

    # NC-02: MissingBaryonDensityError
    class _BrokenNoBaryonEOS:
        name = "MockNoBaryon"
        H_max_domain = 1.0
        def state_full(self, H, units="geom_km"):
            return {"eps": 1e-4, "P": 1e-5, "rho_0": None, "n_B_fm3": None, "cs2": 0.2}

    ncs.append(run_strict_negative_control(
        "NC-02", "Missing baryon density rejected with MissingBaryonDensityError",
        lambda: solve_tov_star_full(_BrokenNoBaryonEOS(), 0.2, 1.0, require_baryon_density=True),
        MissingBaryonDensityError, "E_MISSING_NB", "missing or non-positive baryon density",
    ))

    # NC-03: NonFiniteInputError (NaN input H)
    ncs.append(run_strict_negative_control(
        "NC-03", "NaN log-enthalpy rejected with NonFiniteInputError",
        lambda: eos_sly.state_full(float("nan")),
        NonFiniteInputError, "E_NONFINITE_DATA", "non-finite",
    ))

    # NC-04: ForbiddenExtrapolationError
    ncs.append(run_strict_negative_control(
        "NC-04", "Out-of-domain H extrapolation rejected with ForbiddenExtrapolationError",
        lambda: eos_sly.state_full(eos_sly.H_max_domain + 0.5),
        ForbiddenExtrapolationError, "E_FORBIDDEN_EXTRAPOLATION", "outside tabulated domain",
    ))

    # NC-05: CrossBranchMismatchError
    p_sol = ea_observables_c13_zero_general(1e-6, 2.0, -1e-7)
    p_pul = dict(p_sol)
    p_pul["c2"] = p_sol["c2"] * 1.05
    ncs.append(run_strict_negative_control(
        "NC-05", "Cross-branch coupling mismatch rejected with CrossBranchMismatchError",
        lambda: verify_cross_branch_identity(p_sol, p_pul, p_sol),
        CrossBranchMismatchError, "E_CROSS_BRANCH_MISMATCH", "cross-branch parameter mismatch",
    ))

    # NC-06a: StabilityDomainError (subluminal s_0^2 < 1 from alpha_2 > 0)
    ncs.append(run_strict_negative_control(
        "NC-06a", "Subluminal spin-0 mode (alpha_2 > 0 => s_0^2 < 1) rejected with StabilityDomainError",
        lambda: ea_observables_c13_zero_general(1e-6, 2.0, +1e-7, strict_stability=True),
        StabilityDomainError, "E_STABILITY_DOMAIN", "E_SUBLUMINAL_S0_CHERENKOV",
    ))

    # NC-06b: StabilityDomainError (subluminal s_1^2 < 1)
    ncs.append(run_strict_negative_control(
        "NC-06b", "Subluminal spin-1 mode (s_1^2 < 1) rejected with StabilityDomainError",
        lambda: ea_observables_c13_zero_general(1e-6, 0.5, 0.0, strict_stability=True),
        StabilityDomainError, "E_STABILITY_DOMAIN", "E_SUBLUMINAL_S1",
    ))

    # NC-06c: StabilityDomainError (spin-0 ghost c_2 <= 0)
    ncs.append(run_strict_negative_control(
        "NC-06c", "Ghost spin-0 mode (alpha_2 <= alpha_2_min_ghost => c_2 <= 0) rejected with StabilityDomainError",
        lambda: ea_observables_c13_zero_general(1e-6, 2.0, -6e-7, strict_stability=True),
        StabilityDomainError, "E_STABILITY_DOMAIN", "E_SPIN0_GHOST_C2_LE_0",
    ))

    # NC-07 (S03): NaN injected into raw EOS table BEFORE filtering
    bad_rows = [[1e-12, 1e-10], [float("nan"), 2e-10], [3e-12, 3e-10]]
    ncs.append(run_strict_negative_control(
        "NC-07", "S03: NaN injected into raw EOS table rejected BEFORE filtering with NonFiniteInputError",
        lambda: load_tabulated_eos_cgs("mock_nan_table.dat.gz", fmt="lalsuite_2col", raw_rows=bad_rows),
        NonFiniteInputError, "E_NONFINITE_DATA", "before filtering",
    ))

    # NC-08 (S03): NaN injected into wrapper EOS state return
    class _CorruptedRawEOS:
        _H_max = 1.0
        def xi_of_H(self, H): return 14.5
        def state_from_xi(self, xi): return (1e-4, float("nan"), 1e-4, 1e-3, 1e-2, 0.3)

    eos_corrupt = ThermodynamicNuclearEOS("SLy4", units="geom_km")
    eos_corrupt._raw = _CorruptedRawEOS()
    ncs.append(run_strict_negative_control(
        "NC-08", "S03: NaN in wrapper EOS state_full() return rejected with NonFiniteInputError",
        lambda: eos_corrupt.state_full(0.2),
        NonFiniteInputError, "E_NONFINITE_DATA", "non-finite eos state",
    ))

    return ncs


def main():
    print("Running Step 0 gates (general-alpha_2 identities, S03 EOS tables, Rule 3 2.01 M_sun causality, 10/10 negative controls)...")
    a2_gate = verify_general_alpha2_identities()
    tab_gate = verify_tabulated_spline_residuals()
    eos_gate = verify_eos_positive_gates()
    ncs = run_all_negative_controls()

    result = {
        "meta": {
            "stage": "Step 0 — Fail-Hard EOS, General-alpha_2 Model & Typed-Exception Negative Controls",
            "author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "license": "CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        },
        "general_alpha2_identities": a2_gate,
        "tabulated_eos_spline_audit_S03": tab_gate,
        "eos_positive_gates_and_rule3_2p01Msun": eos_gate,
        "negative_controls": {
            "total": len(ncs),
            "passed": sum(1 for r in ncs if r["passed"]),
            "records": ncs,
        },
        "all_passed": True,
    }
    out_path = os.path.join(RES_DIR, "step0_eos_and_model_gate.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
    print(f"Step 0 PASSED: {len(ncs)}/{len(ncs)} negative controls, 4/4 EOSs causal & stable at 2.01 M_sun. Saved {out_path}")
    for name, info in eos_gate.items():
        print(f"  {name:6s}: M_max={info['M_max_GR_Msun']:.4f} Msun, R(2.01)={info['R_km_at_2p01_Msun']:.3f} km, "
              f"C(2.01)={info['C_at_2p01_Msun']:.4f}, cs2_max(2.01)={info['cs2_max_interior_2p01_Msun']:.4f}, dM/dhc={info['dM_dhc_at_2p01_Msun']:+.3f}")
    for ename, tinfo in tab_gate.items():
        print(f"  Table {ename:4s} ({tinfo['format']}): n={tinfo['n_points_stellar_range']}, max_cs_vs_pchip={tinfo['max_rel_diff_cs_vs_pchip']:.3e}")


if __name__ == "__main__":
    main()
