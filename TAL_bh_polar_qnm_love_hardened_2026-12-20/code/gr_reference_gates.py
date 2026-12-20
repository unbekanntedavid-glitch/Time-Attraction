#!/usr/bin/env python3
"""Canonical General Relativity (Schwarzschild, M = 1) reference values and
mandatory fail-hard validation gates for the hardened TAL-Einstein-Aether
black-hole QNM, static Love number, and horizon-geometry pipeline.

Every solver, table builder, and verify_package.py imports this module.
Any gate failure raises GRGateFailure immediately — zero silent fallbacks,
zero swallowed exceptions, zero hardcoded passes.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List


class GRGateFailure(RuntimeError):
    """Raised whenever any mandatory GR validation gate fails."""


# ======================================================================
# Canonical Exact GR Schwarzschild (M = 1) Reference Constants
# ======================================================================
LEAVER_SCHWARZSCHILD_QNM: Dict[int, complex] = {
    2: 0.3736716844180418 - 0.0889623156889357j,
    3: 0.5994432884374901 - 0.0927030479449474j,
}

# Exact GR static tidal Love numbers (Binnington-Poisson / Hui et al. convention):
# k_ell = c_{2*ell+1} / (2 * (2M)^{2*ell+1}) = 0 identically for all ell >= 2.
GR_STATIC_LOVE: Dict[int, float] = {2: 0.0, 3: 0.0}

# Exact GR static polar tidal horizon observables (M = 1, normalized to H0(r) ~ r^ell as r -> inf):
# For ell = 2: H0(r) = r^2 (1 - 2/r), K(r) = r^2 - 2 => H0(2) = 0, K(2) = 2, Phi_inv(2) = 2,
#              dR2(2)/Y_2 = (ell-1)(ell+2)/r_MH^2 * Phi_inv(2) = (4/4)*2 = 2.0.
# For ell = 3: H0(r) = r^3 (1 - 2/r)(1 - 1/r), K(r) = r^3 - 3 r^2 + (4/3) r + ...
#              Check exact ell=3 GR polynomial: H0 = r^3 - 3 r^2 + 2 r = r(r-2)(r-1) => H0(2) = 0.
GR_HORIZON_EXACT = {
    2: {
        "r_MH": 2.0,
        "H0_rMH": 0.0,
        "K_rMH": 2.0,
        "delta_rH": 0.0,
        "Phi_inv": 2.0,
        "delta_R2_over_Y": 2.0,
        "delta_A_over_A": 0.0,
    },
}

# Canonical parameter labels that MUST all be gated at c14 = 0
CANONICAL_ELLS: List[int] = [2, 3]
CANONICAL_S1_SQ_LABELS: List[float] = [1.0, 1.5, 2.0, 4.0]

# Strict numerical tolerances for GR gates
TOL_GR_LOVE_AXIAL = 1e-8
TOL_GR_LOVE_POLAR = 1e-8
TOL_GR_QNM_REL = 1e-8
TOL_GR_ISOSPECTRALITY = 1e-8
TOL_GR_HORIZON_H0 = 1e-7
TOL_GR_HORIZON_PHI = 1e-5


def assert_gr_love_gate(
    sector: str,
    ell: int,
    s1_sq_label: float,
    k_val: float,
    tol: float | None = None,
) -> dict:
    """Fail-hard GR gate for static tidal Love number k_ell at c14 = 0."""
    if ell not in GR_STATIC_LOVE:
        raise GRGateFailure(f"Unsupported ell={ell} in GR Love gate")
    if tol is None:
        tol = TOL_GR_LOVE_AXIAL if sector == "axial" else TOL_GR_LOVE_POLAR
    err = abs(float(k_val) - GR_STATIC_LOVE[ell])
    passed = math.isfinite(err) and (err < tol)
    rec = {
        "gate": f"GR_LOVE_{sector}_ell{ell}_s1sq{s1_sq_label:.1f}",
        "sector": sector,
        "ell": int(ell),
        "s1_sq_label": float(s1_sq_label),
        "value": float(k_val),
        "reference": GR_STATIC_LOVE[ell],
        "abs_err": float(err),
        "tol": float(tol),
        "passed": bool(passed),
    }
    if not passed:
        raise GRGateFailure(
            f"MANDATORY GR LOVE GATE FAILED: {rec['gate']} "
            f"|k| = {err:.3e} >= tol {tol:.1e}"
        )
    return rec


def assert_gr_qnm_gate(
    sector: str,
    ell: int,
    s1_sq_label: float,
    w_val: complex,
    tol: float = TOL_GR_QNM_REL,
) -> dict:
    """Fail-hard GR gate for fundamental Schwarzschild QNM at c14 = 0."""
    if ell not in LEAVER_SCHWARZSCHILD_QNM:
        raise GRGateFailure(f"Unsupported ell={ell} in GR QNM gate")
    ref = LEAVER_SCHWARZSCHILD_QNM[ell]
    rel_err = abs(complex(w_val) - ref) / abs(ref)
    passed = math.isfinite(rel_err) and (rel_err < tol)
    rec = {
        "gate": f"GR_QNM_{sector}_ell{ell}_s1sq{s1_sq_label:.1f}",
        "sector": sector,
        "ell": int(ell),
        "s1_sq_label": float(s1_sq_label),
        "wR": float(complex(w_val).real),
        "wI": float(complex(w_val).imag),
        "ref_wR": float(ref.real),
        "ref_wI": float(ref.imag),
        "rel_err": float(rel_err),
        "tol": float(tol),
        "passed": bool(passed),
    }
    if not passed:
        raise GRGateFailure(
            f"MANDATORY GR QNM GATE FAILED: {rec['gate']} "
            f"rel_err = {rel_err:.3e} >= tol {tol:.1e}"
        )
    return rec


def assert_gr_isospectrality_gate(
    ell: int,
    s1_sq_label: float,
    w_axial: complex,
    w_polar: complex,
    tol: float = TOL_GR_ISOSPECTRALITY,
) -> dict:
    """Fail-hard GR gate for exact Chandrasekhar axial-polar isospectrality at c14 = 0."""
    ref = LEAVER_SCHWARZSCHILD_QNM[ell]
    rel_diff = abs(complex(w_polar) - complex(w_axial)) / abs(ref)
    passed = math.isfinite(rel_diff) and (rel_diff < tol)
    rec = {
        "gate": f"GR_ISO_ell{ell}_s1sq{s1_sq_label:.1f}",
        "ell": int(ell),
        "s1_sq_label": float(s1_sq_label),
        "rel_diff": float(rel_diff),
        "tol": float(tol),
        "passed": bool(passed),
    }
    if not passed:
        raise GRGateFailure(
            f"MANDATORY GR ISOSPECTRALITY GATE FAILED: {rec['gate']} "
            f"rel_diff = {rel_diff:.3e} >= tol {tol:.1e}"
        )
    return rec


def assert_gr_horizon_gate(
    ell: int,
    H0_rMH: float,
    K_rMH: float,
    Phi_inv: float,
    delta_R2_over_Y: float,
) -> dict:
    """Fail-hard GR gate separating gauge amplitude H0(r_MH)=0 from invariant shape Phi_inv != 0."""
    if ell not in GR_HORIZON_EXACT:
        raise GRGateFailure(f"Unsupported ell={ell} in GR horizon gate")
    ref = GR_HORIZON_EXACT[ell]
    err_H0 = abs(float(H0_rMH) - ref["H0_rMH"])
    err_K = abs(float(K_rMH) - ref["K_rMH"])
    err_Phi = abs(float(Phi_inv) - ref["Phi_inv"])
    err_R2 = abs(float(delta_R2_over_Y) - ref["delta_R2_over_Y"])
    passed = (
        err_H0 < TOL_GR_HORIZON_H0
        and err_K < TOL_GR_HORIZON_PHI
        and err_Phi < TOL_GR_HORIZON_PHI
        and err_R2 < TOL_GR_HORIZON_PHI
    )
    rec = {
        "gate": f"GR_HORIZON_ell{ell}",
        "ell": int(ell),
        "H0_rMH": float(H0_rMH),
        "K_rMH": float(K_rMH),
        "Phi_inv": float(Phi_inv),
        "delta_R2_over_Y": float(delta_R2_over_Y),
        "err_H0": float(err_H0),
        "err_K": float(err_K),
        "err_Phi": float(err_Phi),
        "err_R2": float(err_R2),
        "passed": bool(passed),
    }
    if not passed:
        raise GRGateFailure(
            f"MANDATORY GR HORIZON GATE FAILED: err_H0={err_H0:.2e}, "
            f"err_K={err_K:.2e}, err_Phi={err_Phi:.2e}, err_R2={err_R2:.2e}"
        )
    return rec


def save_and_verify_gr_report(path: Path, records: List[dict]) -> dict:
    """Persist GR gate report and enforce that EVERY record passed."""
    failed = [r for r in records if not r.get("passed", False)]
    report = {
        "n_gates": len(records),
        "n_passed": len(records) - len(failed),
        "all_passed": len(failed) == 0,
        "gates": records,
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if failed:
        names = ", ".join(r.get("gate", "?") for r in failed)
        raise GRGateFailure(f"{len(failed)}/{len(records)} GR gates FAILED: {names}")
    return report
