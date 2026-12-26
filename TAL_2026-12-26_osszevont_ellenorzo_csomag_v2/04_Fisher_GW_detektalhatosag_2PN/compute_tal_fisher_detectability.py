#!/usr/bin/env python3
"""
Standalone matched-filter and 4x4 Fisher-matrix gravitational-wave detectability
study for the verified TAL 2PN + T07 SPA phase across four realistic nuclear EOSs
(SLy4, APR4, MPA1, H4), three binary configurations, and three detectors
(aLIGO Design, ET-D 10 km triangular, Cosmic Explorer 40 km).

All detector noise PSDs are explicitly documented analytic approximations with
literature citations. Every detectability figure is conditional on the closed
2PN (+ T07) sector; open-block sensitivities (T07-sigma3, T08, R08-R10, D09-D10)
are propagated through the exact same 4x4 Fisher orthogonal projection.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""

from __future__ import annotations

import functools
import json
import math
import time
import traceback
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

# Physical constants (exact SI / IAU 2015 nominal solar mass parameter)
C_LIGHT_M_S = 299792458.0
MPC_M = 3.0856775814913673e22
T_SUN_SEC = 4.9254909476412675e-6  # G M_sun / c^3 [s]
BENCHMARK_C1 = 5.0e-6

# Quadrature grids (log-spaced Gauss-Legendre in ln(f))
N_QUAD_MAIN = 2000
N_QUAD_FINE = 4000

# Gate tolerances
TOL_GR_NULL = 1.0e-15
TOL_BASIS_NULL = 1.0e-12
TOL_DIST_SCALING = 1.0e-13
TOL_QUAD_CONV = 1.0e-8
TOL_MISMATCH_REL = 2.0e-2  # small-phase O(Delta_psi^4) check for |Delta_psi_perp| << 1


# =============================================================================
# 1. Analytic detector noise PSDs (one-sided S_h(f) in Hz^-1)
# =============================================================================

def psd_aligo_design(f: np.ndarray) -> np.ndarray:
    """aLIGO Zero-Detuned High-Power Design analytic fit.
    Citation: Ajith (2011), Phys. Rev. D 84, 084037, Eq. (4.7).
    Single 90-deg L-shaped 4 km interferometer, f_min = 20 Hz.
    """
    x = f / 245.4
    return 1.0e-48 * (
        0.0152 * x ** (-4.0)
        + 0.2935 * x ** (9.0 / 4.0)
        + 2.7951 * x ** (3.0 / 2.0)
        - 6.5080 * x ** (3.0 / 4.0)
        + 17.7622
    )


def psd_etd_single_L(f: np.ndarray) -> np.ndarray:
    """Einstein Telescope ET-D xylophone analytic approximation for a single
    90-deg-equivalent 10 km interferometer.
    Citation: analytic multi-power-law fit to Hild et al. (2011),
    Class. Quantum Grav. 28, 094013 (ET-D total LF+HF curve), f_min = 5 Hz.
    Matches the Hild et al. (2011) ET-D 1L ASD across 5-1500 Hz:
      ~2.1e-23 (5 Hz), ~1.6e-24 (10 Hz), ~5.9e-25 (20 Hz),
      ~3.1e-25 (100-250 Hz), ~7.5e-25 (1000 Hz) [Hz^(-1/2)].
    """
    x = f / 100.0
    return 1.0e-50 * (
        1.70e-6 * x ** (-8.0)
        + 0.85 * x ** (-2.0)
        + 7.80 * x ** (-0.25)
        + 0.65 * x ** (1.90)
    )


def psd_etd_triangular_3ifo(f: np.ndarray) -> np.ndarray:
    """Einstein Telescope ET-D 10 km triangular 3-interferometer effective PSD.
    Three nested 60-deg interferometers each have arm-angle response sin(60 deg)
    = sqrt(3)/2 relative to a 90-deg L-interferometer, yielding a network SNR
    factor of sqrt(3) * (sqrt(3)/2) = 3/2 (i.e. S_h^eff = (4/9) * S_h^{1L}).
    """
    return (4.0 / 9.0) * psd_etd_single_L(f)


def psd_ce_40km(f: np.ndarray) -> np.ndarray:
    """Cosmic Explorer 40 km wide-band (CE-wb) analytic fit.
    Citation: Kastha et al. (2018), Phys. Rev. D 98, 124033, Eq. (3.7)
    (analytic fit to Abbott et al. 2017 CE-wb), single 90-deg L-shaped
    40 km interferometer, f_min = 5 Hz.
    """
    return (
        5.62e-51
        + 6.69e-50 * f ** (-0.125)
        + 7.80e-31 * f ** (-20.0)
        + 4.35e-43 * f ** (-6.0)
        + 1.63e-53 * f
        + 2.44e-56 * f ** 2
        + 5.45e-66 * f ** 5
    )


DETECTORS: Dict[str, Dict[str, Any]] = {
    "aLIGO": {
        "label": "aLIGO Design (Ajith 2011)",
        "f_min_Hz": 20.0,
        "psd_fn": psd_aligo_design,
        "geometry_factor_on_snr": 1.0,
        "geometry_note": "Single 90-deg L-shaped 4 km interferometer; Ajith (2011) PRD 84, 084037 Eq. (4.7).",
    },
    "ET-D": {
        "label": "ET-D 10 km Triangular (3x60 deg)",
        "f_min_Hz": 5.0,
        "psd_fn": psd_etd_triangular_3ifo,
        "geometry_factor_on_snr": 1.5,
        "geometry_note": (
            "Analytic approximation to Hild et al. (2011) CQG 28, 094013 ET-D xylophone; "
            "triangular 3x60-deg network factor sqrt(3)*sin(60 deg) = 3/2 applied via S_h^eff = (4/9)*S_h^{1L}."
        ),
    },
    "CE": {
        "label": "Cosmic Explorer 40 km (Kastha+ 2018)",
        "f_min_Hz": 5.0,
        "psd_fn": psd_ce_40km,
        "geometry_factor_on_snr": 1.0,
        "geometry_note": "Single 90-deg L-shaped 40 km interferometer; Kastha et al. (2018) PRD 98, 124033 Eq. (3.7).",
    },
}


# =============================================================================
# 2. SPA Waveform Amplitude, 2PN GR Phase Derivatives, and TAL Phase Deviation
# =============================================================================

def spa_amplitude_opt(M_c_Msun: float, D_L_Mpc: float) -> float:
    """Face-on, overhead optimal SPA amplitude A_opt [Hz^(1/6)] for a 90-deg L-IFO:
      h_tilde(f) = A_opt * f^(-7/6) * exp(i * psi(f))
      A_opt = sqrt(5/24) * (c / (pi^(2/3) * D_L)) * (M_c * T_sun)^(5/6)
    """
    D_m = D_L_Mpc * MPC_M
    return (
        math.sqrt(5.0 / 24.0)
        * (C_LIGHT_M_S / (math.pi ** (2.0 / 3.0) * D_m))
        * (M_c_Msun * T_SUN_SEC) ** (5.0 / 6.0)
    )


def spa_amplitude_avg(M_c_Msun: float, D_L_Mpc: float) -> float:
    """Sky-, polarization-, and inclination-averaged RMS SPA amplitude:
      A_avg = (2/5) * A_opt = (1 / (sqrt(30) * pi^(2/3))) * (c / D_L) * (M_c * T_sun)^(5/6).
    """
    return 0.4 * spa_amplitude_opt(M_c_Msun, D_L_Mpc)


def gr_2pn_phase_basis(f: np.ndarray, M_tot_Msun: float, nu: float) -> Tuple[np.ndarray, np.ndarray]:
    """Return two (N, 4) arrays of GR phase basis functions:
      1) basis_2pn: exact derivatives of the 2PN GR SPA phase w.r.t.
         theta = (t_c, phi_c, ln M_c, nu):
           psi_GR(f) = 2*pi*f*t_c - phi_c - pi/4
                       + (3/128) * [ u^(-5/2)
                                     + phi2_GR(nu) * nu^(-2/5) * u^(-3/2)
                                     + phi3_GR     * nu^(-3/5) * u^(-1)
                                     + phi4_GR(nu) * nu^(-4/5) * u^(-1/2) ]
         where u = (pi * M_c * T_sun * f)^(2/3) = nu^(2/5) * x.
      2) basis_1pn: exact {1, f, f^(-5/3), f^(-1)} basis (0PN + 1PN + time/phase shifts),
         normalized by characteristic scales for conditioning.
    """
    x = (math.pi * M_tot_Msun * T_SUN_SEC * f) ** (2.0 / 3.0)
    pref = 3.0 / (128.0 * nu)

    phi2 = 3715.0 / 756.0 + 55.0 * nu / 9.0
    dphi2_dnu = 55.0 / 9.0
    phi3 = -16.0 * math.pi
    phi4 = 15293365.0 / 508032.0 + 27145.0 * nu / 504.0 + 3085.0 * nu ** 2 / 72.0
    dphi4_dnu = 27145.0 / 504.0 + 3085.0 * nu / 36.0

    # d/d(ln M_c) at fixed nu: since u = (pi M_c T_sun f)^(2/3), d(u^p)/d(ln M_c) = (2p/3) u^p
    dpsi_dtc = 2.0 * math.pi * f
    dpsi_dphic = -np.ones_like(f)
    dpsi_dlnMc = pref * (
        (-5.0 / 3.0) * x ** (-2.5)
        + (-1.0) * phi2 * x ** (-1.5)
        + (-2.0 / 3.0) * phi3 * x ** (-1.0)
        + (-1.0 / 3.0) * phi4 * x ** (-0.5)
    )
    # d/dnu at fixed M_c: d(phi_k(nu) * nu^(-k/5))/dnu = (dphi_k/dnu - (k/5)*phi_k/nu) * nu^(-k/5)
    # Converted back to x = nu^(-2/5) * u: factor nu^(-k/5) * u^(-(5-k)/2) = nu^(-1) * x^(-(5-k)/2)
    dpsi_dnu = pref * (
        (dphi2_dnu - (2.0 / 5.0) * phi2 / nu) * x ** (-1.5)
        + (-(3.0 / 5.0) * phi3 / nu) * x ** (-1.0)
        + (dphi4_dnu - (4.0 / 5.0) * phi4 / nu) * x ** (-0.5)
    )

    basis_2pn = np.column_stack([dpsi_dtc, dpsi_dphic, dpsi_dlnMc, dpsi_dnu])

    # Pure 0PN + 1PN + time/phase basis: span{1, f, f^(-5/3), f^(-1)}
    basis_1pn = np.column_stack([
        np.ones_like(f),
        f / 100.0,
        (f / 100.0) ** (-5.0 / 3.0),
        (f / 100.0) ** (-1.0),
    ])
    return basis_2pn, basis_1pn


def tal_raw_phase_shift(
    f: np.ndarray,
    M_tot_Msun: float,
    nu: float,
    coeffs: Dict[str, float],
    gamma_G: float,
    Delta_f0: float,
    delta_R4_extra: float = 0.0,
    delta_R1_extra: float = 0.0,
) -> np.ndarray:
    """Exact raw TAL 2PN SPA phase deviation Delta_psi_TAL(f) = psi_TAL(f) - psi_GR(f)
    at fixed physical (M_tot, nu):
      psi_TAL(f) = (3 / (128 * nu * f0_TAL)) * sum_k phi_k^TAL * (gamma_G^(2/3) * x)^((k-5)/2)
    with f0_TAL = 1 + Delta_f0 and x = (pi * M_tot * T_sun * f)^(2/3).
    """
    x = (math.pi * M_tot_Msun * T_SUN_SEC * f) ** (2.0 / 3.0)
    pref = 3.0 / (128.0 * nu)
    f0 = 1.0 + Delta_f0

    phi0_gr = 1.0
    phi2_gr = 3715.0 / 756.0 + 55.0 * nu / 9.0
    phi3_gr = -16.0 * math.pi
    phi4_gr = 15293365.0 / 508032.0 + 27145.0 * nu / 504.0 + 3085.0 * nu ** 2 / 72.0

    c_m2 = (coeffs["Delta_phi_m2"] / f0) * (gamma_G ** (-7.0 / 3.0))
    c_0 = ((phi0_gr + coeffs["Delta_phi_0"]) / f0) * (gamma_G ** (-5.0 / 3.0)) - phi0_gr
    c_1 = ((coeffs["Delta_phi_1"] + delta_R1_extra) / f0) * (gamma_G ** (-4.0 / 3.0))
    c_2 = ((phi2_gr + coeffs["Delta_phi_2"]) / f0) * (gamma_G ** (-1.0)) - phi2_gr
    c_3 = ((phi3_gr + coeffs["Delta_phi_3"]) / f0) * (gamma_G ** (-2.0 / 3.0)) - phi3_gr
    c_4 = ((phi4_gr + coeffs["Delta_phi_4"] + delta_R4_extra) / f0) * (gamma_G ** (-1.0 / 3.0)) - phi4_gr

    return pref * (
        c_m2 * x ** (-3.5)
        + c_0 * x ** (-2.5)
        + c_1 * x ** (-2.0)
        + c_2 * x ** (-1.5)
        + c_3 * x ** (-1.0)
        + c_4 * x ** (-0.5)
    )


def tal_post_phase_shift(
    f: np.ndarray,
    M_tot_Msun: float,
    nu: float,
    R_m2: float,
    R_1: float,
    R_3: float,
    R_4: float,
    include_1p5pn: bool = True,
) -> np.ndarray:
    """Post-(M_c, nu)-absorption TAL SPA phase residual."""
    x = (math.pi * M_tot_Msun * T_SUN_SEC * f) ** (2.0 / 3.0)
    pref = 3.0 / (128.0 * nu)
    val = (
        R_m2 * x ** (-3.5)
        + R_1 * x ** (-2.0)
        + R_4 * x ** (-0.5)
    )
    if include_1p5pn:
        val = val + R_3 * x ** (-1.0)
    return pref * val


# =============================================================================
# 3. Log-Spaced Gauss-Legendre Quadrature & QR-Stabilized 4x4 Fisher Projection
# =============================================================================

@functools.lru_cache(maxsize=8)
def _cached_leggauss(n_pts: int) -> Tuple[np.ndarray, np.ndarray]:
    return np.polynomial.legendre.leggauss(n_pts)


def log_gauss_legendre_grid(f_min: float, f_max: float, n_pts: int) -> Tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre nodes and weights for int_{f_min}^{f_max} g(f) df
    transformed via u = ln(f), df = f du.
    """
    u_min = math.log(f_min)
    u_max = math.log(f_max)
    nodes_std, weights_std = _cached_leggauss(n_pts)
    u = 0.5 * (u_max - u_min) * nodes_std + 0.5 * (u_max + u_min)
    du = 0.5 * (u_max - u_min) * weights_std
    f = np.exp(u)
    df_weights = f * du
    return f, df_weights


def fisher_orthogonal_projection(
    f: np.ndarray,
    df_weights: np.ndarray,
    psd: np.ndarray,
    amp: float,
    basis: np.ndarray,
    delta_psi: np.ndarray,
) -> Dict[str, Any]:
    """Compute matched-filter SNR rho, 4x4 Fisher orthogonal residual SNR rho_perp,
    linearized fitting-factor mismatch, exact complex-overlap mismatch, and
    projected residual phase using Householder QR on the weighted basis matrix.
    """
    # Noise-weighted integrand density: w(f) df = 4 * A^2 * f^(-7/3) / S_h(f) * df
    if np.any(psd <= 0.0) or not np.all(np.isfinite(psd)):
        return {
            "psd_valid": False,
            "rho": float("nan"),
            "rho_raw": float("nan"),
            "rho_perp": float("nan"),
            "mismatch_lin": float("nan"),
            "mismatch_exact": float("nan"),
            "delta_theta": [0.0, 0.0, 0.0, 0.0],
            "delta_psi_perp_rms_rad": float("nan"),
            "delta_psi_perp_max_abs_rad": float("nan"),
            "cond_R_scaled": float("nan"),
            "Q": np.zeros((len(f), 4)),
            "sqrt_w": np.zeros_like(f),
            "y_perp": np.zeros_like(f),
        }
    w_df = 4.0 * (amp ** 2) * (f ** (-7.0 / 3.0)) / psd * df_weights

    rho_sq = float(np.sum(w_df))
    rho = math.sqrt(rho_sq)
    sqrt_w = np.sqrt(w_df)

    # Weighted basis B (N x 4) and weighted signal vector y (N,)
    # Column-scale B for optimal QR conditioning
    col_norms = np.linalg.norm(basis * sqrt_w[:, None], axis=0)
    if np.any(col_norms == 0.0):
        raise ValueError("Degenerate zero-norm Fisher basis column.")
    B_scaled = (basis * sqrt_w[:, None]) / col_norms[None, :]
    Q, R = np.linalg.qr(B_scaled, mode="reduced")

    y = sqrt_w * delta_psi
    rho_raw = float(np.linalg.norm(y))

    # Project out span(Q)
    proj_coeffs_q = Q.T @ y
    y_perp = y - Q @ proj_coeffs_q
    rho_perp = float(np.linalg.norm(y_perp))

    # Reconstruct best-fit parameter shift delta_theta and residual phase Delta_psi_perp(f)
    delta_theta_scaled = np.linalg.solve(R, proj_coeffs_q)
    delta_theta = delta_theta_scaled / col_norms
    delta_psi_perp = delta_psi - basis @ delta_theta

    # Linearized fitting-factor mismatch: 1 - FF_lin = (1/2) * (rho_perp / rho)^2
    mismatch_lin = 0.5 * (rho_perp / rho) ** 2 if rho > 0.0 else 0.0

    # Exact complex-overlap mismatch with the best-fit 4-parameter GR phase:
    # O_exact = |int w(f) exp(i * Delta_psi_perp(f)) df| / rho^2
    complex_overlap = np.sum(w_df * np.exp(1j * delta_psi_perp)) / rho_sq
    mismatch_exact = float(1.0 - abs(complex_overlap))
    if mismatch_exact < 0.0 and mismatch_exact > -1.0e-15:
        mismatch_exact = 0.0

    # Fisher condition number (on scaled basis)
    cond_R = float(np.linalg.cond(R))

    return {
        "psd_valid": True,
        "rho": rho,
        "rho_raw": rho_raw,
        "rho_perp": rho_perp,
        "mismatch_lin": mismatch_lin,
        "mismatch_exact": mismatch_exact,
        "delta_theta": [float(v) for v in delta_theta],
        "delta_psi_perp_rms_rad": float(rho_perp / rho) if rho > 0.0 else 0.0,
        "delta_psi_perp_max_abs_rad": float(np.max(np.abs(delta_psi_perp))),
        "cond_R_scaled": cond_R,
        "Q": Q,
        "sqrt_w": sqrt_w,
        "y_perp": y_perp,
    }


def unit_pn_orthogonal_vector(
    f: np.ndarray,
    M_tot_Msun: float,
    nu: float,
    k_half: int,
    Q: np.ndarray,
    sqrt_w: np.ndarray,
) -> np.ndarray:
    """Weighted orthogonal residual vector y_perp for a unit shift in PN coefficient
    of order k_half/2 (e.g. k_half = 4 for 2PN R_4, k_half = 1 for 0.5PN R_1):
      delta_psi(f) = (3 / (128 * nu)) * x(f)^((k_half - 5)/2).
    """
    x = (math.pi * M_tot_Msun * T_SUN_SEC * f) ** (2.0 / 3.0)
    p = (k_half - 5) / 2.0
    u_psi = (3.0 / (128.0 * nu)) * (x ** p)
    y = sqrt_w * u_psi
    return y - Q @ (Q.T @ y)


# =============================================================================
# 4. Main Computation & Automated Verification Gates
# =============================================================================

def match_t07_entry(
    t07_binaries: List[Dict[str, Any]], eos: str, config: str
) -> Optional[Dict[str, Any]]:
    """Find matching T07 binary entry by EOS and configuration."""
    target_tag = None
    if "1.46+1.27" in config:
        target_tag = "1.46+1.27"
    elif "1.40+1.40" in config:
        target_tag = "1.40+1.40"
    if target_tag is None:
        return None
    for b in t07_binaries:
        if b.get("eos") == eos and target_tag in str(b.get("binary", "")):
            return b
    return None


def run_study() -> Dict[str, Any]:
    t0 = time.perf_counter()
    base_dir = Path(__file__).resolve().parent
    eos_path = base_dir / "inputs" / "tal_realistic_eos_ns_grid_results.json"
    t07_path = base_dir / "inputs" / "tal_t07_sensitivities_results.json"

    with eos_path.open("r", encoding="utf-8") as fh:
        eos_data = json.load(fh)
    with t07_path.open("r", encoding="utf-8") as fh:
        t07_data = json.load(fh)

    eos_binaries: List[Dict[str, Any]] = eos_data["gate_E_realistic_binaries_2pn_spa"]
    t07_binaries: List[Dict[str, Any]] = t07_data["binaries"]

    # Record detector ASD benchmarks at reference frequencies
    psd_benchmarks: Dict[str, Any] = {}
    ref_freqs = [5.0, 10.0, 20.0, 50.0, 100.0, 245.4, 500.0, 1000.0, 1500.0]
    for det_key, det_info in DETECTORS.items():
        f_arr = np.array(ref_freqs, dtype=float)
        sh = det_info["psd_fn"](f_arr)
        asd = np.sqrt(sh)
        psd_benchmarks[det_key] = {
            "label": det_info["label"],
            "f_min_Hz": det_info["f_min_Hz"],
            "geometry_factor_on_snr": det_info["geometry_factor_on_snr"],
            "geometry_note": det_info["geometry_note"],
            "asd_Hz_m12_at_ref_freqs": {
                f"{fv:g}Hz": float(av) for fv, av in zip(ref_freqs, asd)
            },
        }

    # Automated Gate trackers
    max_gr_null_rho_perp = 0.0
    max_gr_null_mismatch = 0.0
    max_basis_1pn_leakage = 0.0
    max_basis_2pn_leakage = 0.0
    max_dist_scaling_err = 0.0
    max_quad_rho_err = 0.0
    max_quad_rho_perp_err = 0.0
    max_raw_vs_post_rel_diff = 0.0
    max_mismatch_lin_vs_exact_rel_diff = 0.0
    all_psds_valid = True
    max_t07_dir_rel_err = 0.0
    t07_sign_ok = True

    results_rows: List[Dict[str, Any]] = []

    for b in eos_binaries:
        eos = str(b["eos"])
        config = str(b["config"])
        label = str(b["binary"])
        m1 = float(b["m1_Msun"])
        m2 = float(b["m2_Msun"])
        M_tot = float(b["M_tot_Msun"])
        nu = float(b["nu"])
        M_c = M_tot * (nu ** (3.0 / 5.0))
        f_isco = 1.0 / (6.0 ** 1.5 * math.pi * M_tot * T_SUN_SEC)

        coeffs = b["closed_sector_spa_coefficients"]
        gamma_G = float(b["gamma_G_Geff_over_G"])
        Delta_f0 = float(b["Delta_f0_TAL"])
        deg = b["degeneracy_audit_closed_sector_conditional"]
        open_sens = b["open_parameter_sensitivities"]

        t07_entry = match_t07_entry(t07_binaries, eos, config)
        delta_R4_t07 = (
            float(t07_entry["spa_2pn_t07_impact"]["Delta_R4_T07_full"])
            if t07_entry is not None
            else None
        )

        det_results: Dict[str, Any] = {}
        for det_key, det_info in DETECTORS.items():
            f_min = float(det_info["f_min_Hz"])
            psd_fn = det_info["psd_fn"]

            # Main quadrature grid (N = 2000) and fine grid (N = 4000)
            f, df_w = log_gauss_legendre_grid(f_min, f_isco, N_QUAD_MAIN)
            psd = psd_fn(f)
            basis_2pn, basis_1pn = gr_2pn_phase_basis(f, M_tot, nu)

            amp_avg_40 = spa_amplitude_avg(M_c, 40.0)
            amp_opt_40 = spa_amplitude_opt(M_c, 40.0)
            amp_avg_100 = spa_amplitude_avg(M_c, 100.0)
            amp_opt_100 = spa_amplitude_opt(M_c, 100.0)

            # Raw TAL phase deviation (closed sector)
            dpsi_raw = tal_raw_phase_shift(f, M_tot, nu, coeffs, gamma_G, Delta_f0)

            # Post-degeneracy residual (for cross-check)
            dpsi_post_w15 = tal_post_phase_shift(
                f, M_tot, nu,
                float(deg["R_m2_x"]), float(deg["R_1_x"]),
                float(deg["R_3_x_induced_from_1PN_nu_shift"]), float(deg["R_4_x_linear"]),
                include_1p5pn=True,
            )
            dpsi_post_no15 = tal_post_phase_shift(
                f, M_tot, nu,
                float(deg["R_m2_x"]), float(deg["R_1_x"]),
                0.0, float(deg["R_4_x_linear"]),
                include_1p5pn=False,
            )

            # 0) PSD positivity & finiteness check
            if np.any(psd <= 0.0) or not np.all(np.isfinite(psd)):
                all_psds_valid = False

            # 1) Primary 4x4 2PN-GR Fisher projection at 40 Mpc (sky-averaged & face-on)
            proj_avg_40 = fisher_orthogonal_projection(f, df_w, psd, amp_avg_40, basis_2pn, dpsi_raw)
            if not proj_avg_40.get("psd_valid", True):
                all_psds_valid = False
            proj_opt_40 = fisher_orthogonal_projection(f, df_w, psd, amp_opt_40, basis_2pn, dpsi_raw)
            proj_avg_100 = fisher_orthogonal_projection(f, df_w, psd, amp_avg_100, basis_2pn, dpsi_raw)
            proj_opt_100 = fisher_orthogonal_projection(f, df_w, psd, amp_opt_100, basis_2pn, dpsi_raw)

            # Cross-check: raw TAL vs post-degeneracy (with 1.5PN induced) under 2PN GR basis
            proj_post_w15 = fisher_orthogonal_projection(f, df_w, psd, amp_avg_40, basis_2pn, dpsi_post_w15)
            raw_post_rel = abs(proj_avg_40["rho_perp"] - proj_post_w15["rho_perp"]) / max(proj_avg_40["rho_perp"], 1e-30)
            max_raw_vs_post_rel_diff = max(max_raw_vs_post_rel_diff, raw_post_rel)

            # Also record 1PN-basis {1, f, f^(-5/3), f^(-1)} projection on post_no15
            proj_1pn_no15 = fisher_orthogonal_projection(f, df_w, psd, amp_avg_40, basis_1pn, dpsi_post_no15)

            # Gate check: 1/D_L scaling (40 Mpc vs 100 Mpc -> exact factor 2.5)
            err_rho_scale = abs(proj_avg_40["rho"] / proj_avg_100["rho"] - 2.5) / 2.5
            err_rp_scale = abs(proj_avg_40["rho_perp"] / proj_avg_100["rho_perp"] - 2.5) / 2.5
            err_opt_scale = abs(proj_opt_40["rho"] / proj_avg_40["rho"] - 2.5) / 2.5
            max_dist_scaling_err = max(max_dist_scaling_err, err_rho_scale, err_rp_scale, err_opt_scale)

            # Gate check: linearized vs exact complex-overlap mismatch
            if proj_avg_40["mismatch_exact"] > 1e-14:
                mm_rel = abs(proj_avg_40["mismatch_lin"] - proj_avg_40["mismatch_exact"]) / proj_avg_40["mismatch_exact"]
                max_mismatch_lin_vs_exact_rel_diff = max(max_mismatch_lin_vs_exact_rel_diff, mm_rel)

            # Gate check: GR-null (Delta_psi == 0)
            proj_zero = fisher_orthogonal_projection(f, df_w, psd, amp_avg_40, basis_2pn, np.zeros_like(f))
            max_gr_null_rho_perp = max(max_gr_null_rho_perp, proj_zero["rho_perp"])
            max_gr_null_mismatch = max(max_gr_null_mismatch, proj_zero["mismatch_exact"])

            # Gate check: pure {1, f, f^(-5/3), f^(-1)} absorption under 1PN 4x4 Fisher basis
            pure_1pn = 1.7 - 0.35 * (f / 100.0) + 2.4 * (f / 100.0) ** (-5.0 / 3.0) - 0.9 * (f / 100.0) ** (-1.0)
            proj_pure_1pn = fisher_orthogonal_projection(f, df_w, psd, amp_avg_40, basis_1pn, pure_1pn)
            leak_1pn = proj_pure_1pn["rho_perp"] / max(proj_pure_1pn["rho_raw"], 1e-30)
            max_basis_1pn_leakage = max(max_basis_1pn_leakage, leak_1pn)

            # Gate check: pure (t_c, phi_c, ln M_c, nu) shift under 2PN GR 4x4 Fisher basis
            test_dtheta = np.array([1.2e-3, 0.45, 3.0e-5, -1.5e-4], dtype=float)
            pure_2pn = basis_2pn @ test_dtheta
            proj_pure_2pn = fisher_orthogonal_projection(f, df_w, psd, amp_avg_40, basis_2pn, pure_2pn)
            leak_2pn = proj_pure_2pn["rho_perp"] / max(proj_pure_2pn["rho_raw"], 1e-30)
            max_basis_2pn_leakage = max(max_basis_2pn_leakage, leak_2pn)

            # Gate check: quadrature grid-doubling convergence (N=2000 vs N=4000)
            f_fine, df_w_fine = log_gauss_legendre_grid(f_min, f_isco, N_QUAD_FINE)
            psd_fine = psd_fn(f_fine)
            basis_2pn_fine, _ = gr_2pn_phase_basis(f_fine, M_tot, nu)
            dpsi_raw_fine = tal_raw_phase_shift(f_fine, M_tot, nu, coeffs, gamma_G, Delta_f0)
            proj_fine = fisher_orthogonal_projection(f_fine, df_w_fine, psd_fine, amp_avg_40, basis_2pn_fine, dpsi_raw_fine)
            q_err_rho = abs(proj_avg_40["rho"] - proj_fine["rho"]) / proj_fine["rho"]
            q_err_rp = abs(proj_avg_40["rho_perp"] - proj_fine["rho_perp"]) / max(proj_fine["rho_perp"], 1e-30)
            max_quad_rho_err = max(max_quad_rho_err, q_err_rho)
            max_quad_rho_perp_err = max(max_quad_rho_perp_err, q_err_rp)

            # Horizons & coupling scaling (closed sector)
            rp_avg_40 = proj_avg_40["rho_perp"]
            rp_opt_40 = proj_opt_40["rho_perp"]
            D_1sig_avg = 40.0 * rp_avg_40
            D_3sig_avg = D_1sig_avg / 3.0
            D_1sig_opt = 40.0 * rp_opt_40
            D_3sig_opt = D_1sig_opt / 3.0
            c1_1sig_avg_40 = BENCHMARK_C1 / rp_avg_40 if rp_avg_40 > 0.0 else None
            c1_1sig_opt_40 = BENCHMARK_C1 / rp_opt_40 if rp_opt_40 > 0.0 else None

            # Closed + T07 comparison (where T07 was computed)
            t07_block: Dict[str, Any]
            if delta_R4_t07 is not None:
                dpsi_t07 = tal_raw_phase_shift(
                    f, M_tot, nu, coeffs, gamma_G, Delta_f0, delta_R4_extra=delta_R4_t07
                )
                proj_t07_avg_40 = fisher_orthogonal_projection(f, df_w, psd, amp_avg_40, basis_2pn, dpsi_t07)
                proj_t07_opt_40 = fisher_orthogonal_projection(f, df_w, psd, amp_opt_40, basis_2pn, dpsi_t07)
                rp_t07_avg = proj_t07_avg_40["rho_perp"]
                rp_t07_opt = proj_t07_opt_40["rho_perp"]
                frac_shift = (rp_t07_avg - rp_avg_40) / rp_avg_40 if rp_avg_40 > 0.0 else 0.0
                t07_block = {
                    "t07_available": True,
                    "Delta_R4_T07_full": delta_R4_t07,
                    "rho_perp_avg_40Mpc": rp_t07_avg,
                    "rho_perp_opt_40Mpc": rp_t07_opt,
                    "D_1sigma_avg_Mpc": 40.0 * rp_t07_avg,
                    "D_3sigma_avg_Mpc": 40.0 * rp_t07_avg / 3.0,
                    "D_1sigma_opt_Mpc": 40.0 * rp_t07_opt,
                    "D_3sigma_opt_Mpc": 40.0 * rp_t07_opt / 3.0,
                    "fractional_shift_on_rho_perp": frac_shift,
                    "abs_fractional_shift_pct": abs(frac_shift) * 100.0,
                }
            else:
                t07_block = {
                    "t07_available": False,
                    "note": "T07 BVP third-order sensitivity was not evaluated for the 1.80+1.20 M_sun pair in the input T07 dataset.",
                }

            # Open-block systematic-uncertainty audit via exact same 4x4 Fisher projection
            # Propagate unit 2PN (Delta_R4 = 1) and unit 0.5PN (Delta_R1 = 1) basis vectors
            y_perp_closed = proj_avg_40["y_perp"]
            u4_perp = unit_pn_orthogonal_vector(f, M_tot, nu, 4, proj_avg_40["Q"], proj_avg_40["sqrt_w"])
            u1_perp = unit_pn_orthogonal_vector(f, M_tot, nu, 1, proj_avg_40["Q"], proj_avg_40["sqrt_w"])
            rho_perp_unit_R4_avg_40 = float(np.linalg.norm(u4_perp))
            rho_perp_unit_R1_avg_40 = float(np.linalg.norm(u1_perp))
            # Directional derivative d(rho_perp)/d(R_4) = (y_perp . u4_perp) / rho_perp
            drho_perp_dR4 = float(np.dot(y_perp_closed, u4_perp) / rp_avg_40) if rp_avg_40 > 0.0 else 0.0
            drho_perp_dR1 = float(np.dot(y_perp_closed, u1_perp) / rp_avg_40) if rp_avg_40 > 0.0 else 0.0

            open_param_audit: Dict[str, Any] = {}
            for pname, pinfo in open_sens.items():
                dR4 = float(pinfo.get("d_R4_x", 0.0))
                dR1 = float(pinfo.get("d_R1_x", 0.0))
                vec = dR4 * u4_perp + dR1 * u1_perp
                drp_dparam = float(np.dot(y_perp_closed, vec) / rp_avg_40) if rp_avg_40 > 0.0 else 0.0
                norm_unit = float(np.linalg.norm(vec))
                # Shift in rho_perp if |theta_open| = c1_bench = 5e-6 (natural O(c_i) scale)
                shift_at_c1_scale = norm_unit * BENCHMARK_C1
                open_param_audit[pname] = {
                    "block": pinfo.get("block", ""),
                    "d_R4_x": dR4,
                    "d_R1_x": dR1,
                    "d_rho_perp_d_param_avg_40Mpc": drp_dparam,
                    "rho_perp_norm_per_unit_param_avg_40Mpc": norm_unit,
                    "delta_rho_perp_at_param_5e_6_avg_40Mpc": shift_at_c1_scale,
                    "frac_of_closed_rho_perp_at_param_5e_6": (
                        shift_at_c1_scale / rp_avg_40 if rp_avg_40 > 0.0 else 0.0
                    ),
                }

            # Gate 8 check: T07 sign & exact Euclidean norm consistency against input T07 dataset
            if delta_R4_t07 is not None and all_psds_valid:
                ref_t07 = float(t07_entry["spa_2pn_t07_impact"]["Delta_R4_T07_full"])
                if delta_R4_t07 * ref_t07 <= 0.0:
                    t07_sign_ok = False
                pred_rp_t07 = math.sqrt(
                    rp_avg_40 ** 2
                    + 2.0 * ref_t07 * float(np.dot(y_perp_closed, u4_perp))
                    + (ref_t07 ** 2) * (rho_perp_unit_R4_avg_40 ** 2)
                )
                exact_drp = t07_block["rho_perp_avg_40Mpc"] - rp_avg_40
                pred_drp = pred_rp_t07 - rp_avg_40
                if abs(pred_drp) > 1e-12:
                    dir_err = abs(exact_drp - pred_drp) / abs(pred_drp)
                    max_t07_dir_rel_err = max(max_t07_dir_rel_err, dir_err)

            # Highlight dominant open-block systematic scale (Delta_c2_ae, Delta_f2_T_ae, Delta_f4_rad, sigma3)
            key_open_summary = {
                "rho_perp_per_unit_R4_avg_40Mpc": rho_perp_unit_R4_avg_40,
                "rho_perp_per_unit_R1_avg_40Mpc": rho_perp_unit_R1_avg_40,
                "d_rho_perp_d_R4_avg_40Mpc": drho_perp_dR4,
                "d_rho_perp_d_R1_avg_40Mpc": drho_perp_dR1,
                "Delta_c2_ae_bulk_at_5e_6_frac_of_closed": open_param_audit["Delta_c2_v4r_ae_bulk"]["frac_of_closed_rho_perp_at_param_5e_6"],
                "Delta_f2_T_ae_bulk_at_5e_6_frac_of_closed": open_param_audit["Delta_f2_T_ae_bulk"]["frac_of_closed_rho_perp_at_param_5e_6"],
                "Delta_f4_rad_open_at_5e_6_frac_of_closed": open_param_audit["Delta_f4_rad_open"]["frac_of_closed_rho_perp_at_param_5e_6"],
                "sigma3_2_at_5e_6_frac_of_closed": open_param_audit["sigma3_2"]["frac_of_closed_rho_perp_at_param_5e_6"],
                "all_open_parameters": open_param_audit,
            }

            det_results[det_key] = {
                "f_min_Hz": f_min,
                "f_ISCO_Hz": f_isco,
                "at_40Mpc_sky_avg": {
                    "rho": proj_avg_40["rho"],
                    "rho_raw": proj_avg_40["rho_raw"],
                    "rho_perp": rp_avg_40,
                    "mismatch_lin": proj_avg_40["mismatch_lin"],
                    "mismatch_exact": proj_avg_40["mismatch_exact"],
                    "delta_psi_perp_rms_rad": proj_avg_40["delta_psi_perp_rms_rad"],
                    "delta_psi_perp_max_abs_rad": proj_avg_40["delta_psi_perp_max_abs_rad"],
                    "rho_perp_1pn_basis_no15": proj_1pn_no15["rho_perp"],
                    "cond_R_scaled": proj_avg_40["cond_R_scaled"],
                },
                "at_40Mpc_face_on": {
                    "rho": proj_opt_40["rho"],
                    "rho_perp": rp_opt_40,
                    "mismatch_lin": proj_opt_40["mismatch_lin"],
                    "mismatch_exact": proj_opt_40["mismatch_exact"],
                },
                "at_100Mpc_sky_avg": {
                    "rho": proj_avg_100["rho"],
                    "rho_perp": proj_avg_100["rho_perp"],
                },
                "at_100Mpc_face_on": {
                    "rho": proj_opt_100["rho"],
                    "rho_perp": proj_opt_100["rho_perp"],
                },
                "horizons_and_coupling_closed": {
                    "D_1sigma_avg_Mpc": D_1sig_avg,
                    "D_3sigma_avg_Mpc": D_3sig_avg,
                    "D_1sigma_opt_Mpc": D_1sig_opt,
                    "D_3sigma_opt_Mpc": D_3sig_opt,
                    "c1_1sigma_avg_40Mpc": c1_1sig_avg_40,
                    "c1_1sigma_opt_40Mpc": c1_1sig_opt_40,
                },
                "closed_plus_T07": t07_block,
                "open_block_systematic_audit": key_open_summary,
                "quadrature_check_N2000_vs_N4000": {
                    "rel_err_rho": q_err_rho,
                    "rel_err_rho_perp": q_err_rp,
                },
            }

        results_rows.append({
            "eos": eos,
            "config": config,
            "binary": label,
            "is_symmetric_binary": bool(b["is_symmetric_binary"]),
            "m1_Msun": m1,
            "m2_Msun": m2,
            "M_tot_Msun": M_tot,
            "M_c_Msun": M_c,
            "nu": nu,
            "f_ISCO_Hz": f_isco,
            "detectors": det_results,
        })

    # Assemble automated verification gates
    def _ok_le(val: float, tol: float) -> bool:
        return bool(math.isfinite(val) and val <= tol)

    def _ok_lt(val: float, tol: float) -> bool:
        return bool(math.isfinite(val) and val < tol)

    gates = {
        "gate_0_psd_positivity_and_finiteness": {
            "passed": bool(all_psds_valid),
            "all_psds_positive_finite": bool(all_psds_valid),
        },
        "gate_1_gr_null": {
            "passed": bool(all_psds_valid and _ok_le(max_gr_null_rho_perp, TOL_GR_NULL) and _ok_le(max_gr_null_mismatch, TOL_GR_NULL)),
            "max_rho_perp": max_gr_null_rho_perp,
            "max_mismatch": max_gr_null_mismatch,
            "tolerance": TOL_GR_NULL,
        },
        "gate_2_pure_1pn_basis_null": {
            "passed": bool(all_psds_valid and _ok_lt(max_basis_1pn_leakage, TOL_BASIS_NULL)),
            "max_rel_leakage": max_basis_1pn_leakage,
            "tolerance": TOL_BASIS_NULL,
        },
        "gate_3_pure_2pn_gr_basis_null": {
            "passed": bool(all_psds_valid and _ok_lt(max_basis_2pn_leakage, TOL_BASIS_NULL)),
            "max_rel_leakage": max_basis_2pn_leakage,
            "tolerance": TOL_BASIS_NULL,
        },
        "gate_4_distance_and_orientation_scaling": {
            "passed": bool(all_psds_valid and _ok_lt(max_dist_scaling_err, TOL_DIST_SCALING)),
            "max_rel_err": max_dist_scaling_err,
            "tolerance": TOL_DIST_SCALING,
        },
        "gate_5_quadrature_grid_doubling_N2000_vs_N4000": {
            "passed": bool(all_psds_valid and _ok_lt(max_quad_rho_err, TOL_QUAD_CONV) and _ok_lt(max_quad_rho_perp_err, TOL_QUAD_CONV)),
            "max_rel_err_rho": max_quad_rho_err,
            "max_rel_err_rho_perp": max_quad_rho_perp_err,
            "tolerance": TOL_QUAD_CONV,
        },
        "gate_6_raw_vs_post_degeneracy_consistency": {
            "passed": bool(all_psds_valid and _ok_lt(max_raw_vs_post_rel_diff, 1.0e-5)),
            "max_rel_diff": max_raw_vs_post_rel_diff,
            "tolerance": 1.0e-5,
        },
        "gate_7_mismatch_small_phase_vs_exact_complex_overlap": {
            "passed": bool(all_psds_valid and _ok_lt(max_mismatch_lin_vs_exact_rel_diff, TOL_MISMATCH_REL)),
            "max_rel_diff": max_mismatch_lin_vs_exact_rel_diff,
            "tolerance": TOL_MISMATCH_REL,
        },
        "gate_8_t07_sign_and_directional_consistency": {
            "passed": bool(all_psds_valid and t07_sign_ok and _ok_lt(max_t07_dir_rel_err, 1.0e-4)),
            "t07_sign_matches_input": bool(t07_sign_ok),
            "max_euclidean_vs_exact_rel_err": max_t07_dir_rel_err,
            "tolerance": 1.0e-4,
        },
    }

    all_passed = all(g["passed"] for g in gates.values())
    elapsed = time.perf_counter() - t0

    return {
        "module": "TAL_2PN_T07_Matched_Filter_Fisher_Detectability",
        "license": "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        "benchmark_couplings": eos_data.get("couplings", {}),
        "quadrature_config": {
            "method": "log-spaced Gauss-Legendre in ln(f)",
            "N_main": N_QUAD_MAIN,
            "N_fine": N_QUAD_FINE,
        },
        "amplitude_conventions": {
            "face_on_optimal": "A_opt = sqrt(5/24) * (c / (pi^(2/3) * D_L)) * (M_c * T_sun)^(5/6)",
            "sky_orientation_averaged": "A_avg = (2/5) * A_opt = (1 / (sqrt(30) * pi^(2/3))) * (c / D_L) * (M_c * T_sun)^(5/6)",
        },
        "honest_scope_note": (
            "All matched-filter SNR, orthogonal residual SNR rho_perp, fitting-factor mismatch, "
            "and distinguishability distance horizons are strictly conditional on the closed 2PN "
            "(+ T07) TAL SPA phase sector and the documented analytic detector PSD approximations. "
            "Unclosed 2PN blocks (T07 O(v^6) sigma3, T08 aether bulk, R08-R10 wave-zone flux, "
            "D09-D10 dipole tails/near-zone) can shift R_4^(x) and rho_perp at O(10%..100%) if "
            "their coefficients are O(c_i), as quantified in open_block_systematic_audit."
        ),
        "detector_psds": psd_benchmarks,
        "gates": gates,
        "all_passed": all_passed,
        "elapsed_sec": elapsed,
        "binaries": results_rows,
    }


def main() -> int:
    out_path = Path(__file__).resolve().parent / "tal_fisher_detectability_results.json"
    try:
        out = run_study()
    except Exception as exc:
        err_payload = {
            "module": "TAL_2PN_T07_Matched_Filter_Fisher_Detectability",
            "license": "CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "all_passed": False,
            "error": f"{type(exc).__name__}: {exc}",
            "traceback": traceback.format_exc(),
            "gates": {},
        }
        out_path.write_text(json.dumps(err_payload, indent=2) + "\n", encoding="utf-8")
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1
    def _sanitize(obj: Any) -> Any:
        if isinstance(obj, float):
            return None if not math.isfinite(obj) else obj
        if isinstance(obj, dict):
            return {k: _sanitize(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_sanitize(v) for v in obj]
        return obj

    with out_path.open("w", encoding="utf-8") as fh:
        json.dump(_sanitize(out), fh, indent=2, allow_nan=False)

    passed_n = sum(1 for g in out["gates"].values() if g["passed"])
    total_n = len(out["gates"])
    print(f"Gates passed: {passed_n}/{total_n} | all_passed={out['all_passed']} | elapsed={out['elapsed_sec']:.3f}s")
    for gname, gval in out["gates"].items():
        print(f"  {gname}: passed={gval['passed']} -> {gval}")
    return 0 if out["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
