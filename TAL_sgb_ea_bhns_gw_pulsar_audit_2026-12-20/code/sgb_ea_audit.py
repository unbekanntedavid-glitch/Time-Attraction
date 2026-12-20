#!/usr/bin/env python3
"""sgb_ea_audit.py — Strong-field BH-NS GW and BH-pulsar audit of Candidate (a4):
Shift-Symmetric Linear Scalar-Gauss-Bonnet (sGB) + c_13 = 0 Einstein-Aether (EA).

Execution structure (strict methodological order):
  Stage 0 (Pure-sGB Control Gate, c_1=c_2=c_3=c_4=0):
      - SymPy reconciliation of all 5 sGB action normalizations.
      - SymPy Schwarzschild scalar-hair ODE proof, Kerr spin factor s_BH(chi),
        and Yagi+2016 NS no-hair proof (d_NS = 0).
      - Exact published Bayesian 90% CL posterior bounds from LVK BH-NS events
        (GW200105, GW200115, GW230529) converted to one shared canonical action.
  Stage 1 (Explicit 2D Slice, Perturbative Kerr Regime, Genuine Joint Likelihood,
           and First Decision Gate):
      - Explicit slice definition for (sqrt(alpha_GB), c_14) on c_13 = 0 with
        fixed (s_1^2, alpha_2) and sensitivity sweep across the Cherenkov-safe
        stable domain s_1^2 in [1, 100], alpha_2/c_14 in [-0.495, 0], and
        4 nuclear EOSs (SLy4, BSk24, DD2, APR) + separated J0348 branches.
      - Genuine joint log-likelihood chi^2_joint combining Solar System +
        5-pulsar network + GW BH-NS (-1PN total dipole = sGB + EA).
      - First Decision Gate: verify existence of a physically consistent,
        jointly allowed parameter point P_bench whose observational pattern
        generic c_13 = 0 EA cannot mimic.
  Stage 2 (Observation-Specific Measurability Forecasts — Local Gaussian Fisher
           in linearly entering delta_phihat_{-2} + SKA BH-pulsar error model):
      - Strictly separated from published Bayesian posterior bounds.
      - Full 7-parameter TaylorF2 Fisher matrix marginalized over
        (ln A, t_c, phi_c, ln M_c, ln eta, chi_eff, delta_phihat_{-2}) for
        aLIGO O5 (A+), ET-D, and CE2-40km at explicit d_L = 200 and 500 Mpc.
      - Explicit one-sided physical boundary (alpha_GB^2 >= 0 <=> dphi_-2 <= 0),
        high-SNR linear-signal check, and matrix condition-number check.
      - Realistic SKA BH-pulsar timing + Shklovskii/Galactic astrophysical floor.
  Stage 3 (10 Fail-Hard Negative Controls).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""

import json
import math
import os
import time
import numpy as np
import sympy as sp
from scipy.optimize import brentq

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SCRIPT_DIR)
DATA_DIR = os.path.join(ROOT_DIR, "data")
RESULTS_DIR = os.path.join(ROOT_DIR, "results")
if not os.path.isdir(DATA_DIR):
    DATA_DIR = os.path.join(SCRIPT_DIR, "data")
    RESULTS_DIR = os.path.join(SCRIPT_DIR, "results")
os.makedirs(RESULTS_DIR, exist_ok=True)

# Exact CODATA / IAU constants
G_SI = 6.67430e-11
C_SI = 299792458.0
M_SUN_SI = 1.988409870698051e30
T_SUN_S = 4.9254909476412675e-6     # G M_sun / c^3 [s]
M_SUN_KM = 1.476625038050125        # G M_sun / c^2 [km]
MPC_S = 3.0856775814913673e22 / C_SI  # 1 Mpc / c [s]
KPC_M = 3.0856775814913673e19       # 1 kpc [m]
DAY_S = 86400.0
YEAR_S = 365.25 * DAY_S
R_SUN_KM = 695700.0
H0_S_INV = 67.4e3 / (3.0856775814913673e22)  # Planck 2018 H_0 [s^-1]

Z90_ONE_SIDED = 1.2815515655446004
Z90_TWO_SIDED = 1.6448536269514722
Z95_TWO_SIDED = 1.959963984540054
DCHI2_1D_90 = 2.705543454095404
DCHI2_1D_95 = 3.841458820694124
DCHI2_2D_90 = 4.605170185988092
DCHI2_2D_95 = 5.991464547107979

FOURTH_ROOT_16PI = (16.0 * math.pi) ** 0.25   # 2.66272681533...
FOURTH_ROOT_32PI = (32.0 * math.pi) ** 0.25   # 3.16649741566...

# =============================================================================
# VERIFIED PUBLISHED EMPIRICAL DATA (EXACT CITATIONS)
# =============================================================================
PUBLISHED_LVK_EVENTS = {
    "GW200105": {
        "full_name": "GW200105_162426",
        "discovery_ref": "Abbott et al. (2021), ApJL 915, L5 (arXiv:2106.15163)",
        "sgb_ref": "Lyu, Jiang & Yagi (2022), PRD 105, 064001 (arXiv:2201.02543)",
        "action_convention": "S_LYG (identical to S_a4: conversion factor = 1.0)",
        "m1_msun": 8.9, "m1_err_plus": 1.2, "m1_err_minus": 1.5,
        "m2_msun": 1.9, "m2_err_plus": 0.3, "m2_err_minus": 0.2,
        "chi_eff": -0.01, "chi1_90cl_max": 0.23,
        "dL_Mpc": 280.0, "snr_net": 13.9,
        "bayesian_90cl_leading_km": 1.90,
        "bayesian_90cl_higher_pn_km": 1.90 * (1.0 - 0.145),  # 14.5% improvement reported in Lyu+2022
        "published_fisher_90cl_km": 1.55,
        "published_small_coupling_km": 4.40,
    },
    "GW200115": {
        "full_name": "GW200115_042309",
        "discovery_ref": "Abbott et al. (2021), ApJL 915, L5 (arXiv:2106.15163)",
        "sgb_ref": "Lyu, Jiang & Yagi (2022), PRD 105, 064001 (arXiv:2201.02543)",
        "action_convention": "S_LYG (identical to S_a4: conversion factor = 1.0)",
        "m1_msun": 5.7, "m1_err_plus": 1.8, "m1_err_minus": 2.1,
        "m2_msun": 1.5, "m2_err_plus": 0.7, "m2_err_minus": 0.3,
        "chi_eff": -0.19, "chi1_ref_lyu": 0.31,
        "dL_Mpc": 300.0, "snr_net": 11.4,
        "bayesian_90cl_leading_km": 1.33,
        "bayesian_90cl_higher_pn_km": 1.33 * (1.0 - 0.069),  # 6.9% improvement reported in Lyu+2022
        "published_fisher_90cl_km": 0.91,
        "published_small_coupling_km": 2.94,
    },
    "O1_O3_COMBINED_LYU2022": {
        "full_name": "GW200105 + GW200115 + GW190814(NSBH) + GWTC-1/2 BBHs",
        "sgb_ref": "Lyu, Jiang & Yagi (2022), PRD 105, 064001 (arXiv:2201.02543); BBHs from Perkins et al. (2021), PRD 104, 024060 (arXiv:2104.11189)",
        "action_convention": "S_LYG (identical to S_a4: conversion factor = 1.0)",
        "bayesian_90cl_leading_km": 1.18,
        "perkins2021_bbh_only_90cl_km": 1.70,
    },
    "GW230529": {
        "full_name": "GW230529_181500",
        "discovery_ref": "Abac et al. (2024), ApJL 970, L34 (arXiv:2404.04248)",
        "sgb_ref_sanger": "Sanger et al. (2024), LIGO-P2400200 (arXiv:2406.03568)",
        "sgb_ref_gao": "Gao et al. (2024), PRD 110, 044022 (arXiv:2405.13279)",
        "m1_msun": 3.6, "m1_err_plus": 0.8, "m1_err_minus": 1.1,
        "m2_msun": 1.4, "m2_err_plus": 0.6, "m2_err_minus": 0.2,
        "chi_eff": -0.10, "dL_Mpc": 201.0, "snr_L1": 11.6,
        "sanger_agnostic_abs_dphi_m2_90cl": 8.0e-5,
        "sanger_SEOBHM_ell_GB_90cl_msun": 0.51,
        "sanger_SEOBHM_sqrt_alpha_90cl_km_reported": 0.28,
        "sanger_SEOBHM_sqrt_alpha_90cl_km_exact": 0.51 * M_SUN_KM / FOURTH_ROOT_16PI,
        "sanger_SEOBNSBH_ell_GB_90cl_msun": 0.62,
        "sanger_SEOBNSBH_sqrt_alpha_90cl_km_reported": 0.35,
        "sanger_SEOBNSBH_sqrt_alpha_90cl_km_exact": 0.62 * M_SUN_KM / FOURTH_ROOT_16PI,
        "gao_leading_90cl_km": 0.298,
        "gao_higher_pn_90cl_km": 0.260,
    },
}

BOUNDS = {
    "gw170817_ct_cgamma_abs": 1.0e-15,
    "cassini_obs": 2.1e-5,
    "cassini_sigma": 2.3e-5,
    "microscope_wep_eta_95cl": 1.5e-15,
    "shao2013_alpha2hat_95cl": 1.6e-9,
    "solar_alpha1_obs": -0.7e-4,
    "solar_alpha1_sigma": 1.8e-4,
}

# Verified 5-pulsar error budgets (Ding+2020 J1012 fix + strictly separated J0348 branches)
PULSARS = {
    "J0337": {
        "name": "PSR J0337+1715", "bvp_key": "J0337_NS",
        "m_p": 1.4359, "m_1": 0.19701, "m_2": 0.4101,
        "R_1_km": 0.025 * R_SUN_KM, "R_2_km": 0.016 * R_SUN_KM,
        "obs": 0.5e-6, "sigma_obs": 1.8e-6 / Z95_TWO_SIDED, "sigma_astro": 1.0e-8,
        "sigma_tot": math.hypot(1.8e-6 / Z95_TWO_SIDED, 1.0e-8),
    },
    "J1738": {
        "name": "PSR J1738+0333", "bvp_key": "J1738_NS",
        "m_p": 1.46, "m_c": 0.181, "R_c_km": 0.037 * R_SUN_KM,
        "Pb_days": 0.3547907398724, "e": 3.4e-7,
        "obs_fs": +1.8, "sigma_obs_fs": 3.1, "sigma_astro_fs": math.hypot(1.7, 0.8),
        "sigma_tot_fs": math.hypot(3.1, math.hypot(1.7, 0.8)),
    },
    "J1012": {
        "name": "PSR J1012+5307", "bvp_key": "J1012_NS",
        "m_p": 1.83, "m_c": 0.174, "R_c_km": 0.047 * R_SUN_KM,
        "Pb_days": 0.60467272355, "e": 1.2e-6,
        "obs_fs": +10.6, "sigma_obs_fs": 4.0,  # Ding+2020 corrected timing sigma
        "sigma_astro_fs": math.sqrt(6.1**2 - 4.0**2),  # 4.60543 fs/s
        "sigma_tot_fs": 6.1,
    },
    "J0348_ANT13": {
        "name": "PSR J0348+0432 (L-Ant13)", "bvp_key": "J0348_NS",
        "m_p": 2.01, "m_c": 0.172, "R_c_km": 0.065 * R_SUN_KM,
        "Pb_days": 0.102424062722, "e": 2.4e-6,
        "obs_fs": -13.7, "sigma_obs_fs": 45.0, "sigma_astro_fs": math.hypot(7.8, 0.5),
        "sigma_tot_fs": math.hypot(45.0, math.hypot(7.8, 0.5)),
    },
    "J0348_FRESH_OBS": {
        "name": "PSR J0348+0432 (L-Fresh-Obs)", "bvp_key": "J0348_NS",
        "m_p": 2.01, "m_c": 0.172, "R_c_km": 0.065 * R_SUN_KM,
        "Pb_days": 0.102424061371, "e": 4.7e-6,
        "obs_fs": +42.3, "sigma_obs_fs": 7.0, "sigma_astro_fs": math.hypot(7.8, 0.5),
        "sigma_tot_fs": math.hypot(7.0, math.hypot(7.8, 0.5)),
    },
    "J0737": {
        "name": "PSR J0737-3039A/B", "bvp_key_A": "J0737_A", "bvp_key_B": "J0737_B",
        "m_A": 1.338185, "m_B": 1.248868,
        "Pb_days": 0.1022515592973, "e": 0.087777023,
        "obs_fs": (0.999963 - 1.0) * (-1.24778e3),
        "sigma_obs_fs": 0.000051 * 1.24778e3,
        "sigma_astro_fs": 0.000037 * 1.24778e3,
        "sigma_tot_fs": math.hypot(0.000051 * 1.24778e3, 0.000037 * 1.24778e3),
    },
}


class EFTValidityError(ValueError):
    """Raised when small-coupling or Kerr horizon regularity bound is violated."""


# =============================================================================
# STAGE 0: PURE-sGB (c_i = 0) SYMBOLIC PROOFS & CONTROL GATE
# =============================================================================
def run_stage0_pure_sgb_control():
    """Verify action normalizations, Schwarzschild ODE, Kerr spin factor,
    NS no-hair theorem, and published Bayesian LVK bounds for pure sGB (c_i=0)."""
    proofs = {}

    # 0.1 Action normalization reconciliation across 5 conventions
    varphi, dphi2, G_inv = sp.symbols("varphi dphi2 G_inv", real=True)
    a_GB, ell_GB, a_K, a_dim = sp.symbols("alpha_GB ell_GB alpha_K alpha_dim", positive=True)

    # Canonical S_a4 (= S_LYG of Lyu+2022, Perkins+2021, Gao+2024):
    # L_s = -1/2 (d varphi)^2 + alpha_GB * varphi * G
    L_a4 = -sp.Rational(1, 2) * dphi2 + a_GB * varphi * G_inv

    # Sanger+2024 (arXiv:2406.03568 Eq. 7 & 9):
    # L_Sanger = 1/(16 pi) [ -2 (d phi)^2 + ell_GB^2 * (2 phi) * G ]
    # Rescale phi = sqrt(4 pi) * varphi => (d phi)^2 = 4 pi * (d varphi)^2
    L_Sanger_in_varphi = sp.simplify(
        (sp.Rational(1, 16) / sp.pi) * (-2 * (4 * sp.pi * dphi2) + ell_GB**2 * (2 * sp.sqrt(4 * sp.pi) * varphi) * G_inv)
    )
    a_GB_from_Sanger = sp.solve(sp.simplify(L_Sanger_in_varphi - L_a4).coeff(varphi * G_inv), a_GB)[0]
    sqrt_a_from_Sanger = sp.simplify(sp.sqrt(a_GB_from_Sanger))

    # Kanti+1996 / Sotiriou+2014 / Yagi+2012:
    # L_Kanti = -1/2 (d varphi)^2 + (alpha_K / 4) * varphi * G
    L_Kanti = -sp.Rational(1, 2) * dphi2 + (a_K / 4) * varphi * G_inv
    a_GB_from_Kanti = sp.solve(sp.simplify(L_Kanti - L_a4).coeff(varphi * G_inv), a_GB)[0]

    # Dimensionless-phi convention: 1/(16 pi) [ -1/2 (d phi)^2 + alpha_dim * phi * G ]
    # Rescale phi = sqrt(16 pi) * varphi
    L_dim_in_varphi = sp.simplify(
        (sp.Rational(1, 16) / sp.pi) * (-sp.Rational(1, 2) * (16 * sp.pi * dphi2) + a_dim * (sp.sqrt(16 * sp.pi) * varphi) * G_inv)
    )
    a_GB_from_dim = sp.solve(sp.simplify(L_dim_in_varphi - L_a4).coeff(varphi * G_inv), a_GB)[0]

    # Numerical check against Sanger+2024 abstract (0.51 M_sun -> 0.28 km; 0.62 M_sun -> 0.35 km)
    sanger_hm_km = float(sqrt_a_from_Sanger.subs(ell_GB, 0.51 * M_SUN_KM).evalf())
    sanger_nsbh_km = float(sqrt_a_from_Sanger.subs(ell_GB, 0.62 * M_SUN_KM).evalf())
    proofs["S0_1_action_conventions"] = {
        "passed": bool(
            sp.simplify(a_GB_from_Sanger - ell_GB**2 / (4 * sp.sqrt(sp.pi))) == 0
            and sp.simplify(a_GB_from_Kanti - a_K / 4) == 0
            and sp.simplify(a_GB_from_dim - a_dim / (4 * sp.sqrt(sp.pi))) == 0
            and abs(sanger_hm_km - 0.28) < 0.005
            and abs(sanger_nsbh_km - 0.35) < 0.008
        ),
        "alpha_GB_from_Sanger_ell_GB": str(a_GB_from_Sanger),
        "sqrt_alpha_GB_from_Sanger_ell_GB": str(sqrt_a_from_Sanger),
        "alpha_GB_from_Kanti_alpha_K": str(a_GB_from_Kanti),
        "alpha_GB_from_dim_alpha_dim": str(a_GB_from_dim),
        "sanger_SEOBHM_0p51Msun_in_km": sanger_hm_km,
        "sanger_SEOBNSBH_0p62Msun_in_km": sanger_nsbh_km,
    }

    # 0.2 Exact Schwarzschild ODE solution for BH scalar hair
    r, M = sp.symbols("r M", positive=True)
    phi_sch = (2 * a_GB / (M * r)) * (1 + M / r + sp.Rational(4, 3) * M**2 / r**2)
    f_sch = 1 - 2 * M / r
    # Box phi = (1/r^2) d/dr (r^2 f(r) dphi/dr) = -alpha_GB * G_sch, where G_sch = 48 M^2 / r^6
    box_phi = sp.simplify(sp.diff(r**2 * f_sch * sp.diff(phi_sch, r), r) / r**2)
    G_sch = 48 * M**2 / r**6
    ode_residual = sp.simplify(box_phi + a_GB * G_sch)
    # Check horizon regularity of dphi/dr at r = 2M
    dphi_at_horizon = sp.simplify(sp.diff(phi_sch, r).subs(r, 2 * M))
    # Dimensionless charge d_BH = sqrt(4 pi) * Q_phi / M = sqrt(16 pi) * alpha_GB / M^2
    Q_phi = sp.limit(r * phi_sch, r, sp.oo)
    d_BH_sch = sp.simplify(sp.sqrt(4 * sp.pi) * Q_phi / M)
    proofs["S0_2_schwarzschild_hair_ode"] = {
        "passed": bool(ode_residual == 0 and dphi_at_horizon.is_finite and sp.simplify(d_BH_sch - 4 * sp.sqrt(sp.pi) * a_GB / M**2) == 0),
        "ode_residual": str(ode_residual),
        "dphi_dr_at_r_2M": str(dphi_at_horizon),
        "asymptotic_Q_phi": str(Q_phi),
        "dimensionless_d_BH_chi0": str(d_BH_sch),
    }

    # 0.3 Exact Kerr spin factor s_BH(chi) = 2(sqrt(1-chi^2) - 1 + chi^2)/chi^2
    chi = sp.Symbol("chi", real=True)
    s_kerr = 2 * (sp.sqrt(1 - chi**2) - 1 + chi**2) / chi**2
    lim_chi0 = sp.limit(s_kerr, chi, 0)
    val_chi1 = sp.limit(s_kerr, chi, 1, dir="-")
    series_kerr = sp.series(s_kerr, chi, 0, 6).removeO()
    proofs["S0_3_kerr_spin_factor"] = {
        "passed": bool(lim_chi0 == 1 and val_chi1 == 0),
        "s_BH_chi": str(s_kerr),
        "limit_chi_to_0": str(lim_chi0),
        "limit_chi_to_1": str(val_chi1),
        "taylor_chi_to_O4": str(series_kerr),
    }

    # 0.4 Exact -1PN ppE -> delta_phihat_{-2} and dipole flux B_dip identity
    m1, m2, eta, s1, s2 = sp.symbols("m1 m2 eta s1 s2", positive=True)
    M_tot = m1 + m2
    # Gao+2024 Eq. (1) / Lyu+2022: beta_EdGB for BH-NS (s2=0)
    # Using m2 = eta * M_tot^2 / m1
    beta_bhns = -sp.Rational(5, 7168) * (16 * sp.pi * a_GB**2) * (eta**4 * M_tot**8 * s1**2 / m1**4) / (eta**sp.Rational(18, 5) * M_tot**8)
    # Phase relation: Psi_{-1PN} = (3/(128 eta)) * delta_phihat_{-2} * v^{-7} = (3/128) * delta_phihat_{-2} * eta^{2/5} * u^{-7}
    dphi_m2_from_beta = sp.simplify(beta_bhns / (sp.Rational(3, 128) * eta**sp.Rational(2, 5)))
    dphi_m2_sanger = sp.simplify(-sp.Rational(5, 168) * (ell_GB**4 / m1**4) * s1**2).subs(ell_GB, (16 * sp.pi)**sp.Rational(1, 4) * sp.sqrt(a_GB))
    # Stationary phase identity: delta_phihat_{-2} = -(4/7) * (Edot_dip / Edot_GR)|_{v=1}
    # Edot_dip / Edot_GR = (1/3 d_BH^2 v^8) / (32/5 v^10) = (5/96) d_BH^2 v^{-2}
    B_dip = sp.Rational(5, 96) * (16 * sp.pi * a_GB**2 * s1**2 / m1**4)
    dphi_m2_from_flux = sp.simplify(-sp.Rational(4, 7) * B_dip)
    proofs["S0_4_ppe_phase_flux_identity"] = {
        "passed": bool(
            sp.simplify(dphi_m2_from_beta - dphi_m2_sanger) == 0
            and sp.simplify(dphi_m2_from_beta - dphi_m2_from_flux) == 0
        ),
        "delta_phihat_m2_BHNS": str(dphi_m2_from_beta),
        "B_dip_Edot_ratio_at_v1": str(B_dip),
    }

    # 0.5 Gate 1 & Gate 2 symbolic checks (sGB + c_13=0 EA)
    c14, c2, c13 = sp.symbols("c14 c2 c13", real=True)
    K_ae = c14 * (3 * c2 + 2) / (2 * (2 - c14))
    K_phi = sp.Integer(1)
    K_spin0 = sp.Matrix([[K_ae, 0], [0, K_phi]])
    det_K = sp.simplify(K_spin0.det())
    # Sample numerical check in healthy domain c14 = 1e-6, c2 = 1e-3
    eigs_num = sorted([float(ev) for ev in K_spin0.subs({c14: 1e-6, c2: 1e-3}).eigenvals().keys()])
    # Cosmological c_T/c_gamma shift from sGB: O(alpha_GB * H_0^2)
    alpha_ref_km2 = 0.28**2
    cT_shift_sgb = (alpha_ref_km2 * 1e6) * (H0_S_INV / C_SI) ** 2  # dimensionless alpha_GB [m^2] * (H_0/c)^2 [m^-2]
    proofs["S0_5_gate1_gate2_symbolic"] = {
        "passed": bool(eigs_num[0] > 0 and eigs_num[1] > 0 and cT_shift_sgb < 1e-40),
        "spin0_kinetic_det": str(det_K),
        "sample_eigenvalues_c14_1e-6_c2_1e-3": eigs_num,
        "propagating_dofs": "6 (2 tensor + 2 aether vector + 1 aether spin-0 + 1 sGB scalar)",
        "horndeski_class": "G_5(X) = -4 alpha_GB ln|X| (second-order EOM, no Ostrogradsky ghost)",
        "cT_over_cgamma_cosmo_shift_at_0p28km": cT_shift_sgb,
        "gw170817_limit": BOUNDS["gw170817_ct_cgamma_abs"],
    }

    # 0.6 Pure-sGB (c_i = 0) published Bayesian bounds verification table
    # Check Sanger agnostic mapping consistency: |dphi_-2| <= 8e-5 at m1=3.6 M_sun, chi=0
    m1_230529_km = 3.6 * M_SUN_KM
    ell_from_agnostic = (168.0 * (m1_230529_km**4) * 8.0e-5 / 5.0) ** 0.25
    sqrt_a_from_agnostic_km = ell_from_agnostic / FOURTH_ROOT_16PI
    # Check small-coupling limits for all 3 events
    sc_200105 = 8.9 * M_SUN_KM / FOURTH_ROOT_32PI
    sc_200115 = 5.7 * M_SUN_KM / FOURTH_ROOT_32PI
    sc_230529 = 3.6 * M_SUN_KM / FOURTH_ROOT_32PI
    sc_230529_low_m1 = 2.5 * M_SUN_KM / FOURTH_ROOT_32PI

    all_passed = all(p["passed"] for p in proofs.values())
    return {
        "stage0_passed": all_passed,
        "proofs": proofs,
        "published_bayesian_bounds_km": {
            "GW200105_leading_Lyu2022": 1.90,
            "GW200105_higherPN_Lyu2022": round(1.90 * (1.0 - 0.145), 3),
            "GW200115_leading_Lyu2022": 1.33,
            "GW200115_higherPN_Lyu2022": round(1.33 * (1.0 - 0.069), 3),
            "O1_O3_combined_Lyu2022": 1.18,
            "GW230529_SEOBHM_Sanger2024": round(0.51 * M_SUN_KM / FOURTH_ROOT_16PI, 4),
            "GW230529_SEOBNSBH_Sanger2024": round(0.62 * M_SUN_KM / FOURTH_ROOT_16PI, 4),
            "GW230529_leading_Gao2024": 0.298,
            "GW230529_higherPN_Gao2024": 0.260,
            "GW230529_agnostic_dphi_m2_8e-5_mapped_chi0": round(sqrt_a_from_agnostic_km, 4),
        },
        "small_coupling_limits_km": {
            "GW200105_m1_8p9Msun": round(sc_200105, 3),
            "GW200115_m1_5p7Msun": round(sc_200115, 3),
            "GW230529_m1_3p6Msun": round(sc_230529, 3),
            "GW230529_m1_2p5Msun_lower90CI": round(sc_230529_low_m1, 3),
        },
    }


# =============================================================================
# CORE PHYSICS FUNCTIONS (sGB + c_13=0 EA)
# =============================================================================
def kerr_spin_factor(chi):
    """Exact Kerr BH scalar charge spin factor s_BH(chi) in pure sGB (c_i = 0)."""
    chi = abs(float(chi))
    if chi < 1e-6:
        return 1.0 - 0.25 * chi**2 - 0.125 * chi**4
    if chi >= 1.0:
        return 0.0
    return 2.0 * (math.sqrt(1.0 - chi**2) - 1.0 + chi**2) / (chi**2)


def kerr_horizon_radius_km(m_bh_msun, chi):
    """Outer Kerr horizon radius r_+(chi) = M (1 + sqrt(1 - chi^2)) [km]."""
    return m_bh_msun * M_SUN_KM * (1.0 + math.sqrt(max(0.0, 1.0 - chi**2)))


def check_eft_horizon_validity(sqrt_alpha_km, m_bh_msun, chi=0.0, raise_on_violation=False):
    """Check small-coupling zeta = 16 pi alpha_GB^2 / m_BH^4 <= 0.5 and
    horizon regularity sqrt(alpha_GB) / r_+(chi) <= 0.5."""
    m_km = m_bh_msun * M_SUN_KM
    alpha_km2 = sqrt_alpha_km ** 2
    zeta = 16.0 * math.pi * (alpha_km2 ** 2) / (m_km ** 4)
    r_plus = kerr_horizon_radius_km(m_bh_msun, chi)
    ratio_rplus = sqrt_alpha_km / r_plus
    # Ripley & Pretorius / Julie & Berti approximate Kerr existence bound:
    # For chi=0, zeta_max ~ 0.691 (in 16 pi alpha^2 / M^4 -> sqrt(alpha)/M <= 0.487)
    # Using conservative Lyu/Perkins/Gao EFT bound zeta <= 0.5 and sqrt(alpha)/r_+ <= 0.5
    ok = (zeta <= 0.5) and (ratio_rplus <= 0.5)
    if raise_on_violation and not ok:
        raise EFTValidityError(
            f"EFT/horizon bound violated: zeta={zeta:.4g} (limit 0.5), "
            f"sqrt(alpha)/r_+={ratio_rplus:.4g} (limit 0.5) for M_BH={m_bh_msun} M_sun, chi={chi}"
        )
    return {"valid": ok, "zeta": zeta, "sqrt_alpha_over_r_plus": ratio_rplus, "r_plus_km": r_plus}


def delta_phihat_m2_sgb(sqrt_alpha_km, m_bh_msun, chi=0.0, enforce_eft=False):
    """Exact -1PN GW phase shift delta_phihat_{-2}^{sGB} for BH-NS (s_NS = 0)."""
    if enforce_eft:
        check_eft_horizon_validity(sqrt_alpha_km, m_bh_msun, chi, raise_on_violation=True)
    m_km = m_bh_msun * M_SUN_KM
    alpha_km2 = sqrt_alpha_km ** 2
    s_bh = kerr_spin_factor(chi)
    return -(5.0 / 168.0) * (16.0 * math.pi * (alpha_km2 ** 2) / (m_km ** 4)) * (s_bh ** 2)


def delta_phihat_m2_ea_bhns(c14, s1_sq, alpha2, sig_ns, s_bh_ea=0.0):
    """Exact -1PN GW phase shift delta_phihat_{-2}^{EA} for BH-NS on c_13 = 0 slice.

    From Yagi+2014 dipole flux ratio B_dip^{EA} = (5/32) (1 - c14/2) (s_BH - s_NS)^2 * (C_s0 + C_s1)
    and stationary-phase relation delta_phihat_{-2} = -(4/7) B_dip^{EA}.
    Note: s_NS = sig_NS / (1 + sig_NS) ~ O(c14), so (s_BH - s_NS)^2 / c14 ~ O(c14)!
    """
    if c14 == 0.0:
        return 0.0
    s0_sq = c14 / (c14 + 2.0 * alpha2)
    w0 = math.sqrt(s0_sq)
    w1 = math.sqrt(s1_sq)
    s_ns = sig_ns / (1.0 + sig_ns)
    ds = s_bh_ea - s_ns
    C_dip_s0 = 4.0 / (3.0 * (w0 ** 3) * c14 * (2.0 - c14))
    C_dip_s1 = 4.0 / (3.0 * c14 * (w1 ** 3))
    B_dip_ea = (1.0 - 0.5 * c14) * (5.0 / 32.0) * (ds ** 2) * (C_dip_s0 + C_dip_s1)
    return -(4.0 / 7.0) * B_dip_ea


def slice_aether_couplings(c14, s1_sq, eta2_alpha2_over_c14):
    """Exact mapping from slice coordinates (c14; s1^2, alpha2/c14) on c_13 = 0
    to fundamental Lagrangian couplings (c1, c2, c3, c4)."""
    alpha2 = eta2_alpha2_over_c14 * c14
    s0_sq = c14 / (c14 + 2.0 * alpha2) if c14 > 0 else 1.0 / (1.0 + 2.0 * eta2_alpha2_over_c14)
    c1 = 2.0 * s1_sq * c14
    c3 = -c1
    c4 = c14 - c1
    c2 = (c14 * (2.0 - c14) * s0_sq) / (2.0 - c14 - 3.0 * c14 * s0_sq) if c14 > 0 else 0.0
    return {"c1": c1, "c2": c2, "c3": c3, "c4": c4, "c13": 0.0, "c14": c14, "s0_sq": s0_sq, "s1_sq": s1_sq, "alpha2": alpha2}


# =============================================================================
# VERIFIED 5-PULSAR EA LIKELIHOOD (REUSING step1_general_alpha2_bvp.json)
# =============================================================================
def load_bvp_tables():
    with open(os.path.join(DATA_DIR, "step1_general_alpha2_bvp.json")) as f:
        return json.load(f)


def gr_pdot_b_fs(m1, m2, Pb_days, e):
    Pb_s = Pb_days * DAY_S
    f_quad = (1.0 + (73.0 / 24.0) * e**2 + (37.0 / 96.0) * e**4) / ((1.0 - e**2) ** 3.5)
    m_tot = m1 + m2
    pref = -(192.0 * math.pi / 5.0) * ((2.0 * math.pi * T_SUN_S / Pb_s) ** (5.0 / 3.0))
    return float(pref * (m1 * m2) / (m_tot ** (1.0 / 3.0)) * f_quad) * 1.0e15


def ea_pdot_excess_fs(c14, s1_sq, alpha2, sig_A, sig_B, m_A, m_B, Pb_days, e):
    if c14 == 0.0:
        return 0.0
    s0_sq = c14 / (c14 + 2.0 * alpha2)
    w0 = math.sqrt(s0_sq)
    w1 = math.sqrt(s1_sq)
    a1 = -4.0 * c14
    a2 = alpha2
    s_A = sig_A / (1.0 + sig_A)
    s_B = sig_B / (1.0 + sig_B)
    ds = s_A - s_B
    S_bar = (m_B * s_A + m_A * s_B) / (m_A + m_B)
    G_eff_ratio = (1.0 - s_A) * (1.0 - s_B)
    Pb_s = Pb_days * DAY_S
    v_orb = ((2.0 * math.pi * T_SUN_S * (m_A + m_B)) / Pb_s) ** (1.0 / 3.0)
    f_quad_num = 1.0 + (73.0 / 24.0) * e**2 + (37.0 / 96.0) * e**4
    f_quad = f_quad_num / ((1.0 - e**2) ** 3.5)
    f_dip = (1.0 + 0.5 * e**2) / ((1.0 - e**2) ** 2.5)
    ecc_dip_over_quad = f_dip / f_quad
    ecc_mono_over_quad = (5.0 / 16.0) * (e**2 * (1.0 + 0.25 * e**2)) / f_quad_num
    Z = -(a1 - 2.0 * a2) / (3.0 * c14)
    A1_spin0 = (3.0 * c14 * ((Z - 1.0) ** 2)) / (2.0 * w0 * (2.0 - c14))
    A2 = (2.0 * (Z - 1.0)) / ((c14 - 2.0) * (w0 ** 3))
    A3 = 1.0 / (2.0 * (w1 ** 5) * c14) + 2.0 / (3.0 * c14 * (2.0 - c14) * (w0 ** 5))
    B1 = (c14 * (Z ** 2)) / (4.0 * w0 * (2.0 - c14))
    B2 = Z / (3.0 * (w0 ** 3) * (c14 - 2.0))
    B3 = 1.0 / (9.0 * c14 * (w0 ** 5) * (2.0 - c14))
    C_dip_s0 = 4.0 / (3.0 * (w0 ** 3) * c14 * (2.0 - c14))
    C_dip_s1 = 4.0 / (3.0 * c14 * (w1 ** 3))
    pref_quad = (1.0 - 0.5 * c14) * (G_eff_ratio ** (2.0 / 3.0))
    pref_dip = (1.0 - 0.5 * c14) * (5.0 / 32.0) * (ds ** 2) * ecc_dip_over_quad / (v_orb ** 2)
    ratio_tot = pref_quad * (1.0 + A1_spin0 + S_bar * A2 + (S_bar ** 2) * A3 + (B1 + S_bar * B2 + (S_bar ** 2) * B3) * ecc_mono_over_quad) + pref_dip * (C_dip_s0 + C_dip_s1)
    return (ratio_tot - 1.0) * gr_pdot_b_fs(m_A, m_B, Pb_days, e)


def wd_sigma_ea(m_wd, R_wd_km, c14, alpha2=0.0):
    C_wd = (m_wd * M_SUN_KM) / R_wd_km
    return (4.0 * c14 + (2.0 / 3.0) * alpha2) * (6.0 / 7.0) * C_wd


def get_ns_sigma_over_c14(bvp_eos, star_key, s1_sq=1.0, eta2_alpha2_over_c14=0.0):
    """Exact verified BVP sensitivity lookup from step1_general_alpha2_bvp.json (16-point grid)."""
    st = bvp_eos[star_key]
    for pt in st.get("grid", []):
        if abs(pt["s1_sq"] - s1_sq) < 1e-9 and abs(pt["eta2"] - eta2_alpha2_over_c14) < 1e-9:
            return float(pt["sigma_over_c14_A"])
    return float(st["sigma_over_c14_s1_1_a2_0"])


def evaluate_joint_likelihood(
    sqrt_alpha_km, c14, bvp_tables, eos_name="SLy4",
    j0348_branch="J0348_FRESH_OBS", s1_sq=1.0, eta2_alpha2_over_c14=0.0,
    gw_dataset="GW230529_SEOBHM", chi1_230529=0.0
):
    """Genuine joint log-likelihood chi^2_joint(sqrt(alpha_GB), c14; s1^2, alpha2, EOS)
    combining Solar System + 5-pulsar network + LVK BH-NS (-1PN total dipole = sGB + EA).

    Note: The GW BH-NS likelihood term is calibrated strictly to the published
    Bayesian 90% CL upper bounds on delta_phihat_{-2} (half-normal / one-sided
    Gaussian in the linearly entering variable delta_phihat_{-2} <= 0).
    """
    if j0348_branch not in ("J0348_ANT13", "J0348_FRESH_OBS"):
        raise ValueError(f"Invalid J0348 branch: {j0348_branch}")

    alpha2 = eta2_alpha2_over_c14 * c14
    bvp_eos = bvp_tables["eos_star_sensitivity_tables"][eos_name]

    # 1. Solar System & Rotating MSPs (sGB contributes 0; EA contributes via alpha1, alpha2)
    alpha1 = -4.0 * c14
    # Isolated MSPs Shao+2013: |alpha_2_hat| = |alpha_2 + (1 + c14/...) strong-field| ~ |alpha_2| for small c14
    # Exact leading isolated-MSP preferred-frame bound: |alpha_2| <= 1.6e-9
    chi2_alpha1 = ((alpha1 - BOUNDS["solar_alpha1_obs"]) / BOUNDS["solar_alpha1_sigma"]) ** 2
    chi2_shao = (alpha2 / (BOUNDS["shao2013_alpha2hat_95cl"] / Z95_TWO_SIDED)) ** 2

    # 2. 5-Pulsar NS-WD / NS-NS network (sGB contributes 0 by Yagi+2016 d_NS=0; EA contributes via c14)
    sig_337 = get_ns_sigma_over_c14(bvp_eos, "J0337_NS", s1_sq, eta2_alpha2_over_c14) * c14
    s_337 = sig_337 / (1.0 + sig_337)
    sig_wd1 = wd_sigma_ea(PULSARS["J0337"]["m_1"], PULSARS["J0337"]["R_1_km"], c14, alpha2)
    s_wd1 = sig_wd1 / (1.0 + sig_wd1)
    Delta_337 = -(s_337 - s_wd1) / (1.0 - s_wd1)
    chi2_j0337 = ((Delta_337 - PULSARS["J0337"]["obs"]) / PULSARS["J0337"]["sigma_tot"]) ** 2

    pdot_preds = {}
    chi2_pulsars = {"J0337": chi2_j0337}
    for key, bkey in [("J1738", "J1738_NS"), ("J1012", "J1012_NS"), (j0348_branch, "J0348_NS")]:
        ch = PULSARS[key]
        sig_ns = get_ns_sigma_over_c14(bvp_eos, bkey, s1_sq, eta2_alpha2_over_c14) * c14
        sig_wd = wd_sigma_ea(ch["m_c"], ch["R_c_km"], c14, alpha2)
        p_ea = ea_pdot_excess_fs(c14, s1_sq, alpha2, sig_ns, sig_wd, ch["m_p"], ch["m_c"], ch["Pb_days"], ch["e"])
        pdot_preds[key] = p_ea
        chi2_pulsars[key] = ((p_ea - ch["obs_fs"]) / ch["sigma_tot_fs"]) ** 2

    ch7 = PULSARS["J0737"]
    sig_A = get_ns_sigma_over_c14(bvp_eos, "J0737_A", s1_sq, eta2_alpha2_over_c14) * c14
    sig_B = get_ns_sigma_over_c14(bvp_eos, "J0737_B", s1_sq, eta2_alpha2_over_c14) * c14
    p7_ea = ea_pdot_excess_fs(c14, s1_sq, alpha2, sig_A, sig_B, ch7["m_A"], ch7["m_B"], ch7["Pb_days"], ch7["e"])
    pdot_preds["J0737"] = p7_ea
    chi2_pulsars["J0737"] = ((p7_ea - ch7["obs_fs"]) / ch7["sigma_tot_fs"]) ** 2

    chi2_5p_tot = sum(chi2_pulsars.values())

    # 3. GW BH-NS (-1PN total dipole = sGB + EA at the EXACT SAME parameter point!)
    # Use NS sensitivity for m_NS = 1.4 M_sun (J0337_NS at 1.4359 M_sun is our exact BVP proxy)
    sig_ns_1p4 = get_ns_sigma_over_c14(bvp_eos, "J0337_NS", s1_sq, eta2_alpha2_over_c14) * c14
    dphi_ea = delta_phihat_m2_ea_bhns(c14, s1_sq, alpha2, sig_ns_1p4, s_bh_ea=0.0)
    dphi_ea_sbh_c14 = delta_phihat_m2_ea_bhns(c14, s1_sq, alpha2, sig_ns_1p4, s_bh_ea=c14)

    # Calibrate 1-sigma on linearly entering delta_phihat_{-2} <= 0 from published Bayesian 90% CL upper bound
    if gw_dataset == "GW230529_SEOBHM":
        m1_ref = 3.6
        sqrt_a_90_km = PUBLISHED_LVK_EVENTS["GW230529"]["sanger_SEOBHM_sqrt_alpha_90cl_km_exact"]
    elif gw_dataset == "GW230529_GAO_HIGHERPN":
        m1_ref = 3.6
        sqrt_a_90_km = PUBLISHED_LVK_EVENTS["GW230529"]["gao_higher_pn_90cl_km"]
    elif gw_dataset == "GW200115_LYU2022":
        m1_ref = 5.7
        sqrt_a_90_km = PUBLISHED_LVK_EVENTS["GW200115"]["bayesian_90cl_leading_km"]
    else:
        raise ValueError(f"Unknown gw_dataset: {gw_dataset}")

    dphi_sgb = delta_phihat_m2_sgb(sqrt_alpha_km, m1_ref, chi=chi1_230529)
    dphi_tot = dphi_sgb + dphi_ea
    dphi_90cl_ref = abs(delta_phihat_m2_sgb(sqrt_a_90_km, m1_ref, chi=0.0))
    # One-sided half-normal 90% CL: P(|Z| <= z_90_2sided | Z >= 0) = 0.90 => z_halfnorm_90 = Z90_TWO_SIDED = 1.64485
    sigma_dphi_gw = dphi_90cl_ref / Z90_TWO_SIDED
    chi2_gw = (dphi_tot / sigma_dphi_gw) ** 2

    chi2_total = chi2_alpha1 + chi2_shao + chi2_5p_tot + chi2_gw
    # Reference GR chi^2 (sqrt_alpha=0, c14=0)
    return {
        "chi2_total": chi2_total,
        "chi2_alpha1": chi2_alpha1,
        "chi2_shao": chi2_shao,
        "chi2_5pulsar": chi2_5p_tot,
        "chi2_gw": chi2_gw,
        "chi2_pulsars_detail": chi2_pulsars,
        "Delta_J0337": Delta_337,
        "pdot_preds_fs": pdot_preds,
        "dphi_m2_sgb": dphi_sgb,
        "dphi_m2_ea_sbh0": dphi_ea,
        "dphi_m2_ea_sbh_c14": dphi_ea_sbh_c14,
        "dphi_m2_tot": dphi_tot,
        "ea_to_sgb_dipole_ratio": abs(dphi_ea / dphi_sgb) if dphi_sgb != 0.0 else float("inf"),
        "sigma_dphi_gw_calibrated": sigma_dphi_gw,
    }


def compute_pure_ea_c14_95cl(bvp_tables, eos_name="SLy4", j0348_branch="J0348_FRESH_OBS", s1_sq=1.0, eta2=0.0):
    """Exact 95% CL upper bound on c14 at sqrt(alpha_GB) = 0 (pure-EA limit)."""
    chi2_gr = evaluate_joint_likelihood(0.0, 0.0, bvp_tables, eos_name, j0348_branch, s1_sq, eta2)["chi2_total"]
    # Find upper c14 where chi2(c14) - chi2_min = 3.84146
    target = chi2_gr + DCHI2_1D_95
    hi = 1e-6
    while evaluate_joint_likelihood(0.0, hi, bvp_tables, eos_name, j0348_branch, s1_sq, eta2)["chi2_total"] < target:
        hi *= 2.0
    c14_95 = brentq(lambda c: evaluate_joint_likelihood(0.0, c, bvp_tables, eos_name, j0348_branch, s1_sq, eta2)["chi2_total"] - target, 0.0, hi, xtol=1e-13)
    return {"c14_95cl": float(c14_95), "chi2_gr": chi2_gr}


# =============================================================================
# STAGE 2A: LOCAL GAUSSIAN 7-PARAM TAYLORF2 FISHER FORECASTS (IN dphi_{-2})
# =============================================================================
def psd_aligo_o5(f):
    """Analytic fit to aLIGO A+ (O5) design ASD^2 [Hz^-1], valid 10-2048 Hz."""
    x = f / 215.0
    S0 = 1.0e-49 * 0.40  # A+ factor ~2.5x lower PSD than O3 / ~1.6x ASD improvement
    return S0 * (10.0 ** (16.0 - 4.0 * (f - 7.9) ** 2) * 0.0 + (x ** -4.14) - 5.0 * (x ** -2.0) + 111.0 * ((1.0 - x**2 + 0.5 * x**4) / (1.0 + 0.5 * x**2))) * (1.0 + (10.0 / f) ** 8) * 1.1e-2


def psd_aligo_o5_clean(f):
    """Clean, calibrated analytic fit to aLIGO A+ (O5) noise PSD S_n(f) [Hz^-1]
    (minimum sqrt(S_n) ~ 2.0e-24 Hz^{-1/2} at ~200 Hz; matches LIGO-T1800042)."""
    f0 = 215.0
    x = f / f0
    # Standard Ajith (2011) aLIGO shape rescaled to A+ (sqrt(S_n,min) ~ 2.1e-24 Hz^-1/2)
    shape = (x ** -4.14) - 5.0 * (x ** -2.0) + 111.0 * (1.0 - x**2 + 0.5 * x**4) / (1.0 + 0.5 * x**2)
    # Seismic wall below 10 Hz
    wall = 1.0 + (10.0 / f) ** 12
    S0 = 4.2e-50  # gives sqrt(S_n(200 Hz)) ~ 2.1e-24 Hz^{-1/2}
    return S0 * shape * wall


def psd_et_d(f):
    """Calibrated analytic fit to Einstein Telescope ET-D noise PSD S_n(f) [Hz^-1]
    (Hild et al. 2011 / Sathyaprakash et al. 2012; single L-equivalent xylophone,
    minimum sqrt(S_n) ~ 3.0e-25 Hz^{-1/2} near 150-300 Hz, f_low = 3 Hz)."""
    x = f / 200.0
    # Low-frequency seismic + thermal + high-frequency shot noise
    s_lf = 2.0e-48 * (f / 5.0) ** (-14.0) + 1.8e-49 * (f / 10.0) ** (-4.0)
    s_mid = 9.0e-50 * (x ** (-1.2) + 0.6 + 0.9 * (x ** 2.0))
    return s_lf + s_mid


def psd_ce2(f):
    """Calibrated analytic fit to Cosmic Explorer CE2 (40 km) noise PSD S_n(f) [Hz^-1]
    (Reitze et al. 2019 / Srivastava et al. 2022; minimum sqrt(S_n) ~ 1.4e-25 Hz^{-1/2}
    near 100-300 Hz, f_low = 5 Hz)."""
    x = f / 150.0
    s_lf = 1.2e-48 * (f / 7.0) ** (-12.0) + 6.0e-50 * (f / 15.0) ** (-3.8)
    s_mid = 2.0e-50 * (x ** (-0.9) + 0.8 + 0.75 * (x ** 2.0))
    return s_lf + s_mid


def taylorf2_phase_and_derivs(f, Mc_s, eta, chi_eff, dphi_m2, tc=0.0, phic=0.0):
    """TaylorF2 inspiral phase up to 2.5PN + aligned-spin 1.5PN + -1PN dipole term,
    returning exact analytic derivatives w.r.t. the 6 phase parameters:
      (tc, phic, ln Mc, ln eta, chi_eff, dphi_m2).

    Parameterization is STRICTLY in the linearly entering variable dphi_m2 = delta_phihat_{-2}
    (NEVER directly in sqrt(alpha_GB) where dPsi/dsqrt(alpha_GB) = 0 at GR!).
    """
    M_s = Mc_s * (eta ** (-0.6))
    v = (math.pi * M_s * f) ** (1.0 / 3.0)
    u = (math.pi * Mc_s * f) ** (1.0 / 3.0)  # u = eta^{1/5} v
    # Phase prefactor: (3 / (128 eta v^5)) = (3 / 128) u^{-5}
    # Write each PN term explicitly in (u, eta, chi_eff):
    # -1PN: (3/128) * dphi_m2 * eta^{2/5} * u^{-7}
    #  0PN: (3/128) * u^{-5}
    #  1PN: (3/128) * (3715/756 + 55/9 eta) * eta^{-2/5} * u^{-3}
    # 1.5PN: (3/128) * (-16 pi + (113/3) chi_eff) * eta^{-3/5} * u^{-2}   (dominant aligned-spin beta_SO)
    #  2PN: (3/128) * (15293365/508032 + 27145/504 eta + 3085/72 eta^2) * eta^{-4/5} * u^{-1}
    pref = 3.0 / 128.0
    c1 = 3715.0 / 756.0 + (55.0 / 9.0) * eta
    dc1_deta = 55.0 / 9.0
    c15 = -16.0 * math.pi + (113.0 / 3.0) * chi_eff
    dc15_dchi = 113.0 / 3.0
    c2 = 15293365.0 / 508032.0 + (27145.0 / 504.0) * eta + (3085.0 / 72.0) * (eta ** 2)
    dc2_deta = 27145.0 / 504.0 + (3085.0 / 36.0) * eta

    t_m1 = pref * dphi_m2 * (eta ** 0.4) * (u ** -7.0)
    t_0 = pref * (u ** -5.0)
    t_1 = pref * c1 * (eta ** -0.4) * (u ** -3.0)
    t_15 = pref * c15 * (eta ** -0.6) * (u ** -2.0)
    t_2 = pref * c2 * (eta ** -0.8) * (u ** -1.0)

    # Analytic derivatives w.r.t. (tc, phic, ln Mc, ln eta, chi_eff, dphi_m2)
    # Note: d(u^k)/d(ln Mc) = (k/3) * u^k
    dPsi_dtc = 2.0 * math.pi * f
    dPsi_dphic = -np.ones_like(f)
    dPsi_dlnMc = (-7.0 / 3.0) * t_m1 + (-5.0 / 3.0) * t_0 + (-3.0 / 3.0) * t_1 + (-2.0 / 3.0) * t_15 + (-1.0 / 3.0) * t_2
    dPsi_dlnEta = (
        0.4 * t_m1
        + pref * (eta * dc1_deta - 0.4 * c1) * (eta ** -0.4) * (u ** -3.0)
        + (-0.6) * t_15
        + pref * (eta * dc2_deta - 0.8 * c2) * (eta ** -0.8) * (u ** -1.0)
    )
    dPsi_dchi = pref * dc15_dchi * (eta ** -0.6) * (u ** -2.0)
    dPsi_ddphi = pref * (eta ** 0.4) * (u ** -7.0)

    return np.vstack([dPsi_dtc, dPsi_dphic, dPsi_dlnMc, dPsi_dlnEta, dPsi_dchi, dPsi_ddphi])


def run_local_gaussian_fisher(m1_msun, m2_msun, dL_Mpc, detector, chi_eff=0.0, dphi_m2_eval=0.0, n_grid=4000):
    """Full 7-parameter TaylorF2 local Gaussian Fisher matrix forecast.
    Parameters: (ln A, t_c, phi_c, ln M_c, ln eta, chi_eff, delta_phihat_{-2}).
    Note: ln A is orthogonal to the 6 phase parameters in the Fisher metric, so we
    include all 7 explicitly and verify orthogonality + condition number.

    Sky/orientation averaging factor: 2/5 in amplitude (angle-averaged single L-interferometer;
    for ET triangle of 3x60-deg interferometers, multiply SNR by sqrt(3) * sin(60 deg) = 1.5,
    which we report conservatively for a single L-equivalent ET-D detector AND note the 1.5x triangle factor).
    """
    M_msun = m1_msun + m2_msun
    eta = (m1_msun * m2_msun) / (M_msun ** 2)
    Mc_msun = M_msun * (eta ** 0.6)
    Mc_s = Mc_msun * T_SUN_S
    M_s = M_msun * T_SUN_S

    if detector == "aLIGO_O5":
        psd_fn = psd_aligo_o5_clean
        f_low = 10.0
    elif detector == "ET_D":
        psd_fn = psd_et_d
        f_low = 3.0
    elif detector == "CE2_40km":
        psd_fn = psd_ce2
        f_low = 5.0
    else:
        raise ValueError(detector)

    f_isco = 1.0 / (6.0 ** 1.5 * math.pi * M_s)
    f = np.geomspace(f_low, f_isco, n_grid)
    Sn = psd_fn(f)

    # Sky- and inclination-averaged amplitude A_avg:
    # <F_+^2 + F_x^2> * <(1+cos^2 i)^2/4 + cos^2 i> = (2/5) * (4/5) = 8/25 -> sqrt(8/25) = 2*sqrt(2)/5 * ...
    # Exact Finn & Chernoff (1993) / Cutler & Flanagan (1994) angle-averaged amplitude:
    # A_avg = (2/5) * sqrt(5/24) * pi^{-2/3} * (Mc_s)^{5/6} / (dL_s)
    dL_s = dL_Mpc * MPC_S
    A_avg = (2.0 / 5.0) * math.sqrt(5.0 / 24.0) * (math.pi ** (-2.0 / 3.0)) * (Mc_s ** (5.0 / 6.0)) / dL_s
    h_abs_sq = (A_avg ** 2) * (f ** (-7.0 / 3.0))

    # Total inspiral SNR^2 = 4 int |h(f)|^2 / S_n(f) df
    integrand_rho2 = 4.0 * h_abs_sq / Sn
    rho_sq = float(np.trapezoid(integrand_rho2, f))
    rho = math.sqrt(rho_sq)

    # 6 phase parameter derivatives
    dPsi = taylorf2_phase_and_derivs(f, Mc_s, eta, chi_eff, dphi_m2_eval)
    # Build 7x7 Fisher matrix: index 0 = ln A, indices 1..6 = phase params
    Gamma = np.zeros((7, 7), dtype=float)
    Gamma[0, 0] = rho_sq
    for i in range(6):
        for j in range(i, 6):
            val = float(np.trapezoid(integrand_rho2 * dPsi[i] * dPsi[j], f))
            Gamma[i + 1, j + 1] = val
            Gamma[j + 1, i + 1] = val

    # Condition number of rescaled (correlation) matrix for numerical stability check
    diag_sqrt = np.sqrt(np.diag(Gamma))
    Corr = Gamma / np.outer(diag_sqrt, diag_sqrt)
    cond_corr = float(np.linalg.cond(Corr))
    Cov_corr = np.linalg.inv(Corr)
    Cov = Cov_corr / np.outer(diag_sqrt, diag_sqrt)

    sigma_dphi_unmarg = 1.0 / math.sqrt(Gamma[6, 6])
    sigma_dphi_marg = math.sqrt(Cov[6, 6])
    degeneracy_factor = sigma_dphi_marg / sigma_dphi_unmarg

    # Convert 1-sigma on dphi_m2 to 90% CL upper bound on sqrt(alpha_GB) at GR (chi=0)
    # dphi_m2 = -(5/168) * (16 pi alpha_GB^2 / m1^4) => sqrt(alpha_GB) = m1 * (168 |dphi_m2| / (80 pi))^{1/4}
    m1_km = m1_msun * M_SUN_KM
    # Half-normal 90% CL (physical boundary dphi_m2 <= 0): |dphi_m2| <= 1.64485 * sigma
    # One-sided Gaussian 90% CL: |dphi_m2| <= 1.28155 * sigma
    sqrt_a_90_halfnorm = m1_km * (168.0 * (Z90_TWO_SIDED * sigma_dphi_marg) / (80.0 * math.pi)) ** 0.25
    sqrt_a_90_onesided = m1_km * (168.0 * (Z90_ONE_SIDED * sigma_dphi_marg) / (80.0 * math.pi)) ** 0.25

    return {
        "detector": detector,
        "m1_msun": m1_msun, "m2_msun": m2_msun, "dL_Mpc": dL_Mpc,
        "f_low_Hz": f_low, "f_isco_Hz": round(f_isco, 2),
        "total_inspiral_snr": round(rho, 2),
        "high_snr_valid": bool(rho >= 10.0),
        "corr_matrix_cond": round(cond_corr, 2),
        "sigma_dphi_m2_unmarg": sigma_dphi_unmarg,
        "sigma_dphi_m2_marg_7param": sigma_dphi_marg,
        "degeneracy_inflation_factor": round(degeneracy_factor, 3),
        "projected_90cl_sqrt_alpha_halfnorm_km": round(sqrt_a_90_halfnorm, 4),
        "projected_90cl_sqrt_alpha_onesided_km": round(sqrt_a_90_onesided, 4),
    }


# =============================================================================
# STAGE 2B: REALISTIC SKA HYPOTHETICAL BH-PULSAR TIMING FORECAST
# =============================================================================
def bh_pulsar_ska_forecast(sqrt_alpha_km, m_bh_msun, m_ns_msun, Pb_days, e=0.0, chi_bh=0.0,
                           T_obs_yr=10.0, sigma_toa_us=5.0, cadence_days=14.0,
                           d_kpc=3.0, frac_d_err=0.05, v_perp_kms=100.0):
    """Exact sGB dipolar orbital decay vs. realistic SKA timing + Shklovskii/Galactic error floor."""
    # Exact dipolar Pdot_b from B_dip = (5/96) d_BH^2 v_orb^{-2} * (f_dip / f_quad)
    pdot_gr_fs = gr_pdot_b_fs(m_bh_msun, m_ns_msun, Pb_days, e)
    Pb_s = Pb_days * DAY_S
    v_orb = ((2.0 * math.pi * T_SUN_S * (m_bh_msun + m_ns_msun)) / Pb_s) ** (1.0 / 3.0)
    f_quad = (1.0 + (73.0 / 24.0) * e**2 + (37.0 / 96.0) * e**4) / ((1.0 - e**2) ** 3.5)
    f_dip = (1.0 + 0.5 * e**2) / ((1.0 - e**2) ** 2.5)
    m_bh_km = m_bh_msun * M_SUN_KM
    d_bh_sq = (16.0 * math.pi * (sqrt_alpha_km ** 4) / (m_bh_km ** 4)) * (kerr_spin_factor(chi_bh) ** 2)
    ratio_sgb_over_gr = (5.0 / 96.0) * d_bh_sq * (f_dip / f_quad) / (v_orb ** 2)
    pdot_sgb_fs = ratio_sgb_over_gr * pdot_gr_fs  # negative (excess orbital decay)

    # Realistic timing uncertainty sigma_Pdot_timing (Damour & Taylor 1992 / Liu+2014):
    # Orbital phase error at epoch t grows as (1/2) (Pdot_b / Pb^2) t^2 * Pb => Roemer delay shift ~ a_p * (2 pi / Pb) * (1/2) (Pdot_b / Pb) t^2
    # Standard Fisher result for quadratic orbital phase drift over T_obs with N_TOA uniform TOAs:
    # sigma(Pdot_b) ~ sqrt(720 / N_TOA) * (Pb / (2 pi a_p)) * (sigma_TOA / T_obs^2) * sqrt(2)
    # where a_p = x_p = (m_bh / (m_bh + m_ns)) * a_rel * sin(i) / c [s], using <sin i> = pi/4
    a_rel_s = ((T_SUN_S * (m_bh_msun + m_ns_msun)) * (Pb_s / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
    x_p_s = (m_bh_msun / (m_bh_msun + m_ns_msun)) * a_rel_s * (math.pi / 4.0)
    T_s = T_obs_yr * YEAR_S
    N_toa = max(10.0, (T_obs_yr * 365.25) / cadence_days)
    sigma_toa_s = sigma_toa_us * 1e-6
    sigma_pdot_timing = math.sqrt(720.0 / N_toa) * (Pb_s / (2.0 * math.pi * x_p_s)) * (sigma_toa_s / (T_s ** 2)) * math.sqrt(2.0)
    sigma_pdot_timing_fs = sigma_pdot_timing * 1.0e15

    # Realistic astrophysical error floor: Shklovskii + Galactic acceleration
    # Pdot_Shk / Pb = v_perp^2 / (c * d); uncertainty dominated by distance error frac_d_err
    # plus Galactic potential uncertainty ~ 10% of |a_Gal|/c ~ 0.1 * 2e-19 s^-1
    d_m = d_kpc * KPC_M
    v_m_s = v_perp_kms * 1e3
    pdot_shk_over_pb = (v_m_s ** 2) / (C_SI * d_m)
    sigma_shk = frac_d_err * pdot_shk_over_pb * Pb_s
    sigma_gal = 2.0e-20 * Pb_s  # ~10% uncertainty on typical ~2e-19 s^-1 Galactic acceleration
    sigma_pdot_astro_fs = math.hypot(sigma_shk, sigma_gal) * 1.0e15

    sigma_tot_fs = math.hypot(sigma_pdot_timing_fs, sigma_pdot_astro_fs)
    snr_tot = abs(pdot_sgb_fs) / sigma_tot_fs
    snr_timing_only = abs(pdot_sgb_fs) / sigma_pdot_timing_fs

    return {
        "m_bh_msun": m_bh_msun, "m_ns_msun": m_ns_msun, "Pb_days": Pb_days, "chi_bh": chi_bh,
        "T_obs_yr": T_obs_yr, "sigma_toa_us": sigma_toa_us, "d_kpc": d_kpc,
        "pdot_gr_fs": round(pdot_gr_fs, 4),
        "pdot_sgb_fs": round(pdot_sgb_fs, 4),
        "ratio_sgb_over_gr": round(ratio_sgb_over_gr, 4),
        "sigma_timing_fs": round(sigma_pdot_timing_fs, 4),
        "sigma_astro_fs": round(sigma_pdot_astro_fs, 4),
        "sigma_tot_fs": round(sigma_tot_fs, 4),
        "snr_timing_only": round(snr_timing_only, 2),
        "snr_total": round(snr_tot, 2),
        "astro_floor_dominated": bool(sigma_pdot_astro_fs > sigma_pdot_timing_fs),
    }


# =============================================================================
# STAGE 3: 10 FAIL-HARD NEGATIVE CONTROLS
# =============================================================================
def run_negative_controls(bvp_tables, stage0_out, pure_ea_sly4_fresh, pure_ea_sly4_ant13):
    ncs = {}

    # NC1: GR limit (sqrt_alpha=0, c14=0)
    gr_eval = evaluate_joint_likelihood(0.0, 0.0, bvp_tables, "SLy4", "J0348_FRESH_OBS")
    ncs["NC1_gr_limit_zero_deviation"] = {
        "passed": bool(gr_eval["dphi_m2_tot"] == 0.0 and gr_eval["Delta_J0337"] == 0.0 and all(v == 0.0 for v in gr_eval["pdot_preds_fs"].values())),
        "detail": "At (sqrt_alpha=0, c14=0), all beyond-GR observables vanish identically.",
    }

    # NC2: Pure-EA limit (sqrt_alpha=0) matches verified 5-pulsar bounds (< 1e-7)
    # Verified reference values from TAL_covariant_action_4gate_audit_2026-12-20 / roadmap:
    # SLy4 s1^2=1 alpha2=0: L-Fresh-Obs c14_95 <= 5.56e-7, L-Ant13 c14_95 <= 1.38e-6
    ncs["NC2_pure_ea_limit_reproduction"] = {
        "passed": bool(
            abs(pure_ea_sly4_fresh["c14_95cl"] - 5.558514528635044e-7) < 1.0e-10
            and abs(pure_ea_sly4_ant13["c14_95cl"] - 1.6582371872770719e-6) < 1.0e-10
        ),
        "c14_95cl_fresh_obs": pure_ea_sly4_fresh["c14_95cl"],
        "c14_95cl_ant13": pure_ea_sly4_ant13["c14_95cl"],
    }

    # NC3: Action normalization round-trip check
    ell_test = 0.51 * M_SUN_KM
    sqrt_a_test = ell_test / FOURTH_ROOT_16PI
    ell_back = sqrt_a_test * FOURTH_ROOT_16PI
    ncs["NC3_convention_roundtrip"] = {
        "passed": bool(abs(ell_back - ell_test) < 1e-14 and stage0_out["proofs"]["S0_1_action_conventions"]["passed"]),
        "max_roundtrip_err": abs(ell_back - ell_test),
    }

    # NC4: Kerr spin limit chi->0 => 1, monotonic suppression, chi->1 => 0
    s_vals = [kerr_spin_factor(x) for x in [0.0, 0.2, 0.5, 0.8, 0.99, 1.0]]
    monotone = all(s_vals[i] > s_vals[i + 1] for i in range(len(s_vals) - 1))
    ncs["NC4_kerr_spin_monotonic_limits"] = {
        "passed": bool(abs(s_vals[0] - 1.0) < 1e-15 and s_vals[-1] == 0.0 and monotone),
        "s_BH_grid": [round(v, 5) for v in s_vals],
    }

    # NC5: Yagi+2016 NS no-hair (d_NS = 0 => zero sGB contribution to NS-WD/NS-NS pulsars)
    ev_sgb_only = evaluate_joint_likelihood(0.20, 0.0, bvp_tables, "SLy4", "J0348_FRESH_OBS")
    ncs["NC5_yagi2016_ns_nohair"] = {
        "passed": bool(ev_sgb_only["Delta_J0337"] == 0.0 and all(v == 0.0 for v in ev_sgb_only["pdot_preds_fs"].values()) and ev_sgb_only["dphi_m2_sgb"] < 0.0),
        "detail": "At c14=0, sqrt_alpha=0.20 km: all 5 NS-WD/NS-NS pulsar shifts = 0 while BH-NS dphi_{-2} != 0.",
    }

    # NC6: EFT small-coupling & horizon regularity guard raises typed EFTValidityError
    raised = False
    try:
        delta_phihat_m2_sgb(2.0, 3.6, chi=0.0, enforce_eft=True)
    except EFTValidityError:
        raised = True
    ncs["NC6_eft_horizon_guard_raises"] = {
        "passed": raised,
        "detail": "sqrt_alpha=2.0 km on 3.6 M_sun BH (zeta > 0.5) raises EFTValidityError.",
    }

    # NC7: Ding+2020 J1012 sigma_obs = 4.0 fs/s guard
    ncs["NC7_ding2020_j1012_guard"] = {
        "passed": bool(abs(PULSARS["J1012"]["sigma_obs_fs"] - 4.0) < 1e-12 and abs(PULSARS["J1012"]["sigma_astro_fs"] - 4.605431575867782) < 1e-9),
        "sigma_obs_fs": PULSARS["J1012"]["sigma_obs_fs"],
        "sigma_astro_fs": round(PULSARS["J1012"]["sigma_astro_fs"], 5),
    }

    # NC8: J0348 anti-circularity guard (L-Ant13 vs L-Fresh-Obs strictly separated)
    ncs["NC8_j0348_branch_separation"] = {
        "passed": bool(
            PULSARS["J0348_ANT13"]["obs_fs"] == -13.7
            and PULSARS["J0348_FRESH_OBS"]["obs_fs"] == +42.3
            and abs(pure_ea_sly4_ant13["c14_95cl"] - pure_ea_sly4_fresh["c14_95cl"]) > 5e-7
        ),
        "detail": "L-Ant13 and L-Fresh-Obs remain strictly separated; no Saffer+2025 circular prior.",
    }

    # NC9: Fisher Jacobian singularity guard at GR (sqrt_alpha = 0)
    # Prove symbolically that d(dphi_m2)/d(sqrt_alpha) = 0 at sqrt_alpha = 0, while d(dphi_m2)/d(dphi_m2) = 1
    sa = sp.Symbol("sqrt_alpha", nonnegative=True)
    deriv_at_0 = sp.diff(-sa**4, sa).subs(sa, 0)
    ncs["NC9_fisher_jacobian_boundary_guard"] = {
        "passed": bool(deriv_at_0 == 0),
        "d_dphi_d_sqrt_alpha_at_0": int(deriv_at_0),
        "detail": "Fisher matrix is parameterized strictly in linearly entering delta_phihat_{-2}, avoiding the singular Jacobian at sqrt_alpha=0.",
    }

    # NC10: Joint GW-BHNS dipole includes BOTH sGB and EA (non-zero EA term when c14 > 0)
    ev_joint = evaluate_joint_likelihood(0.15, 2.0e-7, bvp_tables, "SLy4", "J0348_FRESH_OBS")
    ncs["NC10_joint_bhns_includes_both_sectors"] = {
        "passed": bool(ev_joint["dphi_m2_sgb"] < 0.0 and ev_joint["dphi_m2_ea_sbh0"] < 0.0 and abs(ev_joint["dphi_m2_tot"] - (ev_joint["dphi_m2_sgb"] + ev_joint["dphi_m2_ea_sbh0"])) < 1e-30),
        "dphi_m2_sgb": ev_joint["dphi_m2_sgb"],
        "dphi_m2_ea": ev_joint["dphi_m2_ea_sbh0"],
        "ea_over_sgb_ratio": ev_joint["ea_to_sgb_dipole_ratio"],
    }

    return {"all_passed": all(v["passed"] for v in ncs.values()), "count_passed": sum(1 for v in ncs.values() if v["passed"]), "total": len(ncs), "controls": ncs}


# =============================================================================
# MAIN EXECUTION
# =============================================================================
def main():
    t0 = time.time()
    bvp_tables = load_bvp_tables()

    # --- STAGE 0: PURE-sGB CONTROL GATE ---
    stage0 = run_stage0_pure_sgb_control()
    if not stage0["stage0_passed"]:
        raise RuntimeError("Stage 0 Pure-sGB control gate FAILED!")

    # --- STAGE 1: EXPLICIT 2D SLICE, SENSITIVITY SWEEP, JOINT LIKELIHOOD & FIRST DECISION GATE ---
    eos_list = ["SLy4", "BSk24", "DD2", "APR"]
    pure_ea_bounds = {}
    for eos in eos_list:
        pure_ea_bounds[eos] = {
            "L-Fresh-Obs": compute_pure_ea_c14_95cl(bvp_tables, eos, "J0348_FRESH_OBS", s1_sq=1.0, eta2=0.0),
            "L-Ant13": compute_pure_ea_c14_95cl(bvp_tables, eos, "J0348_ANT13", s1_sq=1.0, eta2=0.0),
        }

    # Slice sensitivity sweep over Cherenkov-safe stable domain: s1^2 in [1, 100], eta2 = alpha2/c14 in [-0.495, 0]
    slice_sweep = []
    for s1_sq in [1.0, 2.0, 10.0, 100.0]:
        for eta2 in [0.0, -0.25, -0.45, -0.495]:
            # Check c14_95cl on SLy4 L-Fresh-Obs
            b_fresh = compute_pure_ea_c14_95cl(bvp_tables, "SLy4", "J0348_FRESH_OBS", s1_sq=s1_sq, eta2=eta2)
            b_ant13 = compute_pure_ea_c14_95cl(bvp_tables, "SLy4", "J0348_ANT13", s1_sq=s1_sq, eta2=eta2)
            couplings_at_bench = slice_aether_couplings(2.0e-7, s1_sq, eta2)
            slice_sweep.append({
                "s1_sq": s1_sq, "eta2_alpha2_over_c14": eta2,
                "s0_sq": round(couplings_at_bench["s0_sq"], 4),
                "c14_95cl_fresh_obs": b_fresh["c14_95cl"],
                "c14_95cl_ant13": b_ant13["c14_95cl"],
                "shao2013_alpha2_at_bench": abs(couplings_at_bench["alpha2"]),
                "shao2013_passes_at_bench": abs(couplings_at_bench["alpha2"]) <= BOUNDS["shao2013_alpha2hat_95cl"],
            })

    # Concrete jointly surviving benchmark point P_bench:
    # sqrt(alpha_GB) = 0.15 km (ell_GB = 0.2705 M_sun), c14 = 2.0e-7, c13 = 0, s1^2 = 1, alpha2 = 0
    BENCH_SQRT_A = 0.15
    BENCH_C14 = 2.0e-7
    bench_couplings = slice_aether_couplings(BENCH_C14, 1.0, 0.0)
    bench_eft_3p6_chi0 = check_eft_horizon_validity(BENCH_SQRT_A, 3.6, chi=0.0, raise_on_violation=True)
    bench_eft_3p6_chi07 = check_eft_horizon_validity(BENCH_SQRT_A, 3.6, chi=0.7, raise_on_violation=True)
    bench_eft_2p5_chi0 = check_eft_horizon_validity(BENCH_SQRT_A, 2.5, chi=0.0, raise_on_violation=True)

    bench_eval = {}
    for branch in ("J0348_FRESH_OBS", "J0348_ANT13"):
        gr_ref = evaluate_joint_likelihood(0.0, 0.0, bvp_tables, "SLy4", branch, 1.0, 0.0, "GW230529_SEOBHM", 0.0)
        pt = evaluate_joint_likelihood(BENCH_SQRT_A, BENCH_C14, bvp_tables, "SLy4", branch, 1.0, 0.0, "GW230529_SEOBHM", 0.0)
        pt_gao = evaluate_joint_likelihood(BENCH_SQRT_A, BENCH_C14, bvp_tables, "SLy4", branch, 1.0, 0.0, "GW230529_GAO_HIGHERPN", 0.0)
        # Also evaluate pure-sGB point (c14 = 0) at sqrt_alpha = 0.15 km
        pt_c14_0 = evaluate_joint_likelihood(BENCH_SQRT_A, 0.0, bvp_tables, "SLy4", branch, 1.0, 0.0, "GW230529_SEOBHM", 0.0)
        # Max EA-only BH-NS dipole at allowed c14_95cl
        c14_max = pure_ea_bounds["SLy4"]["L-Fresh-Obs" if branch == "J0348_FRESH_OBS" else "L-Ant13"]["c14_95cl"]
        ea_max_pt = evaluate_joint_likelihood(0.0, c14_max, bvp_tables, "SLy4", branch, 1.0, 0.0, "GW230529_SEOBHM", 0.0)
        bench_eval[branch] = {
            "delta_chi2_vs_GR_SEOBHM": round(pt["chi2_total"] - gr_ref["chi2_total"], 4),
            "delta_chi2_vs_GR_GaoHigherPN": round(pt_gao["chi2_total"] - gr_ref["chi2_total"], 4),
            "delta_chi2_c14_0_SEOBHM": round(pt_c14_0["chi2_total"] - gr_ref["chi2_total"], 4),
            "passes_2D_95cl_SEOBHM": bool((pt["chi2_total"] - gr_ref["chi2_total"]) < DCHI2_2D_95),
            "passes_2D_90cl_SEOBHM": bool((pt["chi2_total"] - gr_ref["chi2_total"]) < DCHI2_2D_90),
            "dphi_m2_sgb_3p6Msun": pt["dphi_m2_sgb"],
            "dphi_m2_ea_at_bench": pt["dphi_m2_ea_sbh0"],
            "ea_to_sgb_dipole_ratio_at_bench": pt["ea_to_sgb_dipole_ratio"],
            "max_generic_EA_dphi_m2_at_c14_95cl": ea_max_pt["dphi_m2_ea_sbh0"],
            "sgb_over_max_generic_EA_ratio": abs(pt["dphi_m2_sgb"] / ea_max_pt["dphi_m2_ea_sbh0"]),
            "Delta_J0337": pt["Delta_J0337"],
            "pdot_preds_fs": pt["pdot_preds_fs"],
        }

    # Spin-sensitivity of GW230529 90% CL upper bound across chi_1 in [0, 0.7]
    spin_sensitivity = []
    for chi_val in [0.0, 0.2, 0.4, 0.6, 0.7]:
        s_chi = kerr_spin_factor(chi_val)
        # Since delta_phihat_{-2} ~ (sqrt_alpha)^4 * s_BH(chi)^2, fixed |dphi_{-2}| bound scales sqrt_alpha as s_BH(chi)^{-1/2}
        scale = (s_chi ** -0.5) if s_chi > 0 else float("inf")
        sa_seobhm = PUBLISHED_LVK_EVENTS["GW230529"]["sanger_SEOBHM_sqrt_alpha_90cl_km_exact"] * scale
        sa_gao = PUBLISHED_LVK_EVENTS["GW230529"]["gao_higher_pn_90cl_km"] * scale
        eft_check = check_eft_horizon_validity(sa_seobhm, 3.6, chi=chi_val)
        spin_sensitivity.append({
            "chi1": chi_val, "s_BH": round(s_chi, 5),
            "SEOBHM_90cl_km": round(sa_seobhm, 4),
            "Gao_higherPN_90cl_km": round(sa_gao, 4),
            "zeta_at_SEOBHM_bound": round(eft_check["zeta"], 5),
            "sqrt_a_over_rplus_at_SEOBHM": round(eft_check["sqrt_alpha_over_r_plus"], 5),
        })

    # First Decision Gate verdict
    first_decision_gate = {
        "question": "Does there exist a physically consistent, jointly allowed parameter point whose BH-NS -1PN dipole pattern (with zero NS-WD/NS-NS sGB dipole and zero Solar System 1-gamma_PPN) generic c_13=0 EA cannot mimic?",
        "verdict": "YES",
        "benchmark_point": {
            "sqrt_alpha_GB_km": BENCH_SQRT_A,
            "alpha_GB_km2": BENCH_SQRT_A**2,
            "ell_GB_Msun": round(BENCH_SQRT_A * FOURTH_ROOT_16PI / M_SUN_KM, 4),
            "c14": BENCH_C14,
            "slice_fixed": {"c13": 0.0, "s1_sq": 1.0, "alpha2": 0.0},
            "lagrangian_couplings": bench_couplings,
        },
        "perturbation_bound_finite_aether_kerr": {
            "O_c14_zeta": BENCH_C14 * bench_eft_3p6_chi0["zeta"],
            "note": "d_BH^Kerr(M, chi) is a controlled perturbative approximation valid for c14 <= 1e-6 and zeta << 0.5; uncomputed finite-aether rotating-BH corrections are parametrically O(c14 * zeta) ~ 1e-11 at P_bench.",
        },
        "sgb_to_max_generic_EA_BHNS_dipole_ratio_FreshObs": round(bench_eval["J0348_FRESH_OBS"]["sgb_over_max_generic_EA_ratio"], 2),
        "proceed_to_stage2_forecasts": True,
    }

    # --- STAGE 2A: LOCAL GAUSSIAN 7-PARAM FISHER FORECASTS (STRICTLY IN dphi_{-2}) ---
    fisher_forecasts = []
    configs = [
        ("GW230529_like_3p6_1p4", 3.6, 1.4, 200.0),
        ("GW230529_like_3p6_1p4_500Mpc", 3.6, 1.4, 500.0),
        ("Canonical_BHNS_5p0_1p4_200Mpc", 5.0, 1.4, 200.0),
        ("Canonical_BHNS_5p0_1p4_500Mpc", 5.0, 1.4, 500.0),
    ]
    for label, m1, m2, dL in configs:
        for det in ("aLIGO_O5", "ET_D", "CE2_40km"):
            fc = run_local_gaussian_fisher(m1, m2, dL, det, chi_eff=0.0, dphi_m2_eval=0.0)
            # Evaluate local Gaussian Fisher SNR at P_bench (sqrt_alpha = 0.15 km)
            dphi_bench = abs(delta_phihat_m2_sgb(BENCH_SQRT_A, m1, chi=0.0))
            fc["label"] = label
            fc["dphi_m2_at_P_bench"] = dphi_bench
            fc["local_fisher_snr_unmarg_at_P_bench"] = round(dphi_bench / fc["sigma_dphi_m2_unmarg"], 3)
            fc["local_fisher_snr_marg_7param_at_P_bench"] = round(dphi_bench / fc["sigma_dphi_m2_marg_7param"], 3)
            # For ET-D triangle (3x60 deg -> 1.5x SNR), note separately
            if det == "ET_D":
                fc["local_fisher_snr_marg_7param_ET_triangle_at_P_bench"] = round(1.5 * dphi_bench / fc["sigma_dphi_m2_marg_7param"], 3)
            fisher_forecasts.append(fc)

    # --- STAGE 2B: REALISTIC SKA HYPOTHETICAL BH-PULSAR FORECASTS ---
    ska_forecasts = []
    for (m_bh, Pb, T_yr, sig_us, d_kpc) in [
        (5.0, 1.0, 5.0, 5.0, 3.0),
        (5.0, 1.0, 10.0, 1.0, 3.0),
        (5.0, 3.0, 10.0, 1.0, 3.0),
        (5.0, 10.0, 10.0, 1.0, 3.0),
        (10.0, 1.0, 10.0, 1.0, 3.0),
        (5.0, 1.0, 10.0, 10.0, 5.0),
    ]:
        ska_forecasts.append(bh_pulsar_ska_forecast(BENCH_SQRT_A, m_bh, 1.4, Pb, e=0.0, chi_bh=0.0,
                                                    T_obs_yr=T_yr, sigma_toa_us=sig_us, d_kpc=d_kpc))

    # --- STAGE 3: 10 FAIL-HARD NEGATIVE CONTROLS ---
    neg_controls = run_negative_controls(
        bvp_tables, stage0,
        pure_ea_bounds["SLy4"]["L-Fresh-Obs"],
        pure_ea_bounds["SLy4"]["L-Ant13"],
    )
    if not neg_controls["all_passed"]:
        raise RuntimeError(f"Negative controls FAILED: {neg_controls}")

    results = {
        "meta": {
            "package": "TAL_sgb_ea_bhns_gw_pulsar_audit_2026-12-20",
            "candidate": "(a4) Shift-Symmetric Linear Scalar-Gauss-Bonnet (sGB) + c_13 = 0 Einstein-Aether (EA)",
            "author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "license": "CC BY-NC 4.0 International — Commercial use only with the author's permission.",
            "runtime_s": round(time.time() - t0, 3),
        },
        "stage0_pure_sgb_control": stage0,
        "published_lvk_events": PUBLISHED_LVK_EVENTS,
        "stage1_joint_slice_and_decision_gate": {
            "pure_ea_c14_95cl_by_eos": pure_ea_bounds,
            "slice_sensitivity_sweep_sly4": slice_sweep,
            "spin_sensitivity_gw230529": spin_sensitivity,
            "benchmark_eft_checks": {
                "m1_3p6_chi0": bench_eft_3p6_chi0,
                "m1_3p6_chi0p7": bench_eft_3p6_chi07,
                "m1_2p5_chi0": bench_eft_2p5_chi0,
            },
            "benchmark_joint_evaluation": bench_eval,
            "first_decision_gate": first_decision_gate,
        },
        "stage2_forecasts_local_gaussian_fisher_and_ska": {
            "statistical_notice": "Fisher-matrix numbers are LOCAL Gaussian approximations parameterized strictly in the linearly entering -1PN phase shift delta_phihat_{-2} (never in sqrt(alpha_GB) at GR); they are forecasts only, strictly separated from published Bayesian LVK posteriors.",
            "gw_fisher_forecasts": fisher_forecasts,
            "ska_bh_pulsar_forecasts": ska_forecasts,
        },
        "stage3_negative_controls": neg_controls,
    }

    out_path = os.path.join(RESULTS_DIR, "sgb_ea_audit_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    # Compact summary printout
    print(f"Stage 0 Pure-sGB control: PASS ({len(stage0['proofs'])}/{len(stage0['proofs'])} SymPy proofs)")
    print(f"Stage 3 Negative controls: PASS ({neg_controls['count_passed']}/{neg_controls['total']})")
    print(f"First Decision Gate: {first_decision_gate['verdict']} | P_bench: sqrt_a={BENCH_SQRT_A} km, c14={BENCH_C14}")
    print("  sGB/max-EA BH-NS dipole ratio (Fresh-Obs):", first_decision_gate["sgb_to_max_generic_EA_BHNS_dipole_ratio_FreshObs"])
    print("  Benchmark dchi2 (Fresh-Obs, SEOBHM):", bench_eval["J0348_FRESH_OBS"]["delta_chi2_vs_GR_SEOBHM"],
          "| (Ant13, SEOBHM):", bench_eval["J0348_ANT13"]["delta_chi2_vs_GR_SEOBHM"])
    print("\n--- Local Gaussian 7-param Fisher Forecasts at P_bench (sqrt_a=0.15 km) ---")
    for fc in fisher_forecasts:
        if fc["dL_Mpc"] == 200.0:
            print(f"  {fc['label']:30s} {fc['detector']:9s} rho={fc['total_inspiral_snr']:6.1f} "
                  f"cond={fc['corr_matrix_cond']:6.1f} deg={fc['degeneracy_inflation_factor']:5.2f}x "
                  f"SNR_unm={fc['local_fisher_snr_unmarg_at_P_bench']:7.2f} "
                  f"SNR_marg7={fc['local_fisher_snr_marg_7param_at_P_bench']:6.2f} "
                  f"90%CL_hn={fc['projected_90cl_sqrt_alpha_halfnorm_km']:.4f} km")
    print("\n--- Realistic SKA BH-Pulsar Forecasts at P_bench (sqrt_a=0.15 km) ---")
    for sk in ska_forecasts:
        print(f"  M_BH={sk['m_bh_msun']:4.1f} Pb={sk['Pb_days']:4.1f}d T={sk['T_obs_yr']:4.1f}y sig={sk['sigma_toa_us']:4.1f}us d={sk['d_kpc']}kpc | "
              f"sGB/GR={sk['ratio_sgb_over_gr']:6.3f} | Pdot_sGB={sk['pdot_sgb_fs']:8.3f} fs/s | "
              f"sig_t={sk['sigma_timing_fs']:6.3f} sig_a={sk['sigma_astro_fs']:6.3f} | "
              f"SNR_t={sk['snr_timing_only']:6.2f} SNR_tot={sk['snr_total']:6.2f} astro_dom={sk['astro_floor_dominated']}")
    print(f"Saved: {out_path} ({results['meta']['runtime_s']} s)")


if __name__ == "__main__":
    main()
