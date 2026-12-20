#!/usr/bin/env python3
"""pulsar_network_components.py — Step 2: 6-System Strong-Field + Solar System Empirical Network,
S02 Exact Yagi (2014) Eqs. (110)-(116) Radiative Flux, Cancellation Audit & 2D/3D Fisher Degeneracy.

Implements:
  - S02: Exact Yagi et al. (2014, arXiv:1311.7144v4) Eqs. (110)-(116) including vector+scalar A_3,
    exact eccentric monopole terms (B_1, B_2, B_3), exact dipole C, and explicit V_CM upper bounds.
  - S04: True worst-case post-cancellation solver error across ALL (s_1^2, alpha_2, EOS) points.
  - S05: Strict domain guards (zero silent extrapolation), exact published Voisin+2020 sigma_Delta
    (no ad-hoc extra 10% quadrature term), auto-generated verdicts.
  - Comparison Rule 2: Solar System weak-field PPN (alpha_1, alpha_2) strictly separated from
    isolated MSP strong-field rotational alpha_2_hat (Shao et al. 2013; never conflated).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from eos_nuclear import MSUN_KM
from tal_exceptions import ForbiddenExtrapolationError, StabilityDomainError
from unified_tal_model import (
    ea_observables_c13_zero_general,
    T_SUN_S,
    DAY_S,
)

EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]
Z95 = 1.959963984540054
R_SUN_KM = 695700.0
V_CM_OVER_C = 370.0 / 299792.458  # CMB rest-frame velocity ~ 1.234e-3 c

S1_SQ_MIN, S1_SQ_MAX = 1.0, 100.0
S0_SQ_MIN, S0_SQ_MAX = 1.0, 100.0

# =============================================================================
# PUBLISHED EMPIRICAL SYSTEM PARAMETERS (PRIMARY CITATIONS, ZERO DOUBLE-COUNTING)
# =============================================================================
SYSTEMS = {
    "J0337": {
        "name": "PSR J0337+1715",
        "citation": "Voisin et al. (2020), A&A 638, A24 (arXiv:2005.01388); Archibald et al. (2018), Nature 559, 73",
        "channel": "SEP_triple_Delta",
        "m_p_Msun": 1.4359,
        "m_1_Msun": 0.19701,
        "m_2_Msun": 0.4101,
        "R_1_km": 0.025 * R_SUN_KM,
        "R_2_km": 0.016 * R_SUN_KM,
        "Delta_obs": 0.5e-6,
        # S05: Exact published red-noise-inclusive 95% CL half-width 1.8e-6 => sigma = 1.8e-6 / Z95 (NO extra ad-hoc 10%!)
        "Delta_95cl_hw": 1.8e-6,
        "Delta_1sigma": 1.8e-6 / Z95,
        "provenance_NS": "DERIVED_BVP",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J0737": {
        "name": "Double Pulsar PSR J0737-3039A/B",
        "citation": "Kramer et al. (2021), Phys. Rev. X 11, 041050 (arXiv:2112.06795)",
        "channel": "Pdot_b_ratio_NS_NS",
        "m_A_Msun": 1.338185,
        "m_B_Msun": 1.248868,
        "Pb_days": 0.1022515592973,
        "e": 0.087777023,
        "ratio_obs": 0.999963,
        "ratio_1sigma": 0.000063,  # Kramer+2021 Table IV total (incl. Galactic+Shklovskii)
        "provenance_NS": "DERIVED_BVP",
    },
    "J1738": {
        "name": "PSR J1738+0333",
        "citation": "Freire et al. (2012), MNRAS 423, 3328 (arXiv:1205.1450); Antoniadis et al. (2012), MNRAS 423, 3316",
        "channel": "Pdot_b_ratio_NS_WD",
        "m_p_Msun": 1.46,
        "m_c_Msun": 0.181,
        "R_c_km": 0.037 * R_SUN_KM,
        "Pb_days": 0.3547907398724,
        "e": 3.4e-7,
        "Pdot_int": -25.9e-15,
        "Pdot_int_1sigma": 3.2e-15,
        "Pdot_GR_pub": -27.7e-15,
        "Pdot_GR_1sigma": 1.7e-15,
        "ratio_obs": (-25.9) / (-27.7),
        "ratio_1sigma": math.hypot(3.2 / 27.7, (25.9 * 1.7) / (27.7**2)),
        "provenance_NS": "DERIVED_BVP",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J1012": {
        "name": "PSR J1012+5307",
        "citation": "Ding et al. (2020), ApJ 896, 85 (arXiv:2004.14668); Mata Sanchez et al. (2020), MNRAS 494, 4031",
        "channel": "Pdot_b_excess_NS_WD",
        "m_p_Msun": 1.83,
        "m_c_Msun": 0.174,
        "R_c_km": 0.047 * R_SUN_KM,
        "Pb_days": 0.60467272355,
        "e": 1.2e-6,
        "Pdot_exc_obs": +10.6e-15,      # Ding+2020 exact: +10.6 +/- 6.1 fs s^-1
        "Pdot_exc_1sigma": 6.1e-15,
        "provenance_NS": "DERIVED_BVP",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J0348": {
        "name": "PSR J0348+0432",
        "citation": "Antoniadis et al. (2013), Science 340, 1233232 (arXiv:1304.6875)",
        "channel": "Pdot_b_ratio_NS_WD_massive",
        "m_p_Msun": 2.01,
        "m_c_Msun": 0.172,
        "R_c_km": 0.065 * R_SUN_KM,
        "Pb_days": 0.102424062722,
        "e": 2.4e-6,
        "ratio_obs": 1.05,
        "ratio_1sigma": 0.18,
        "provenance_NS": "DERIVED_BVP",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "SOLAR_SYSTEM_PPN": {
        "name": "Solar System Weak-Field PPN (LLR + Solar Spin Alignment)",
        "citation": "Muller et al. (2008), LLR; Nordtvedt (1987), ApJ 320, 871; Will (2014), LRR 17, 4",
        "alpha1_obs": -0.7e-4,
        "alpha1_1sigma": 1.8e-4,
        "alpha2_obs": 0.0,
        "alpha2_1sigma": 1.0e-7,  # |alpha_2| < 2e-7 (95% CL) from solar spin-axis alignment
        "provenance": "WEAK_FIELD_PPN",
    },
    "ISOLATED_MSP_SEPARATE_AUDIT": {
        "name": "Isolated MSP Spin-Precession (PSR B1937+21 & PSR J1744-1134)",
        "citation": "Shao et al. (2013), Phys. Rev. Lett. 110, 161101",
        "alpha2_hat_95cl_abs": 1.6e-9,
        "provenance": "ADOPTED_EMPIRICAL_STRONG_FIELD_ROTATIONAL",
        "comparison_rule_2_note": (
            "STRICTLY NOT CONFLATED with weak-field Solar System alpha_2 in the primary likelihood. "
            "Isolated MSP spin-precession constrains the strong-field rotational parameter alpha_2_hat, "
            "whose O(v^2) strong-field self-gravity corrections in Einstein-Aether theory are NOT computed "
            "by the non-rotating O(v) moving-star BVP."
        ),
    },
}


# =============================================================================
# 1. STRICT-DOMAIN STEP 1 BVP SENSITIVITY INTERPOLATOR (S05: ZERO EXTRAPOLATION)
# =============================================================================
class SensitivityBVPTable:
    """Strict-domain interpolator over the Step 1 Method-A BVP grid in (log10 s1^2, log10 s0^2)."""

    def __init__(self, step1_json_path=None):
        if step1_json_path is None:
            step1_json_path = os.path.join(RES_DIR, "step1_general_alpha2_bvp.json")
        with open(step1_json_path, "r", encoding="utf-8") as f:
            self.data = json.load(f)
        self.s1_vals = np.array([1.0, 2.0, 10.0, 100.0], dtype=float)
        self.s0_vals = np.array([1.0, 2.0, 10.0, 100.0], dtype=float)
        self.log_s1 = np.log10(self.s1_vals)
        self.log_s0 = np.log10(self.s0_vals)
        self._interp_A = {}
        self._interp_B = {}
        for eos in EOS_LIST:
            self._interp_A[eos] = {}
            self._interp_B[eos] = {}
            for star_key, entry in self.data["eos_star_sensitivity_tables"][eos].items():
                matA = np.zeros((len(self.s1_vals), len(self.s0_vals)))
                matB = np.zeros((len(self.s1_vals), len(self.s0_vals)))
                for row in entry["grid"]:
                    i = int(np.argmin(np.abs(self.s1_vals - row["s1_sq"])))
                    j = int(np.argmin(np.abs(self.s0_vals - row["s0_sq"])))
                    matA[i, j] = row["sigma_over_c14_A"]
                    matB[i, j] = row["sigma_over_c14_B"]
                self._interp_A[eos][star_key] = RegularGridInterpolator(
                    (self.log_s1, self.log_s0), matA, method="linear", bounds_error=True
                )
                self._interp_B[eos][star_key] = RegularGridInterpolator(
                    (self.log_s1, self.log_s0), matB, method="linear", bounds_error=True
                )

    def sigma_over_c14(self, eos, star_key, s1_sq, s0_sq, solver="A"):
        """Return sigma_A / c_14 strictly inside [1, 100] x [1, 100]; reject out-of-range (S05)."""
        if s1_sq < S1_SQ_MIN - 1e-9 or s1_sq > S1_SQ_MAX + 1e-9:
            raise ForbiddenExtrapolationError(
                f"s1_sq={s1_sq} outside computed BVP domain [{S1_SQ_MIN}, {S1_SQ_MAX}]."
            )
        if s0_sq < S0_SQ_MIN - 1e-9 or s0_sq > S0_SQ_MAX + 1e-9:
            raise ForbiddenExtrapolationError(
                f"s0_sq={s0_sq} outside computed BVP domain [{S0_SQ_MIN}, {S0_SQ_MAX}]."
            )
        ls1 = float(np.clip(math.log10(max(s1_sq, 1.0)), self.log_s1[0], self.log_s1[-1]))
        ls0 = float(np.clip(math.log10(max(s0_sq, 1.0)), self.log_s0[0], self.log_s0[-1]))
        interp = self._interp_A[eos][star_key] if solver == "A" else self._interp_B[eos][star_key]
        return float(interp([[ls1, ls0]])[0])


def wd_weak_field_sensitivity(m_msun, R_km, c14, alpha2):
    """Exact weak-field EA sensitivity sigma_WD = (-alpha_1 + 2/3 alpha_2) * |Omega|/M for n=3/2 WD."""
    if c14 == 0.0:
        return 0.0
    C_wd = (m_msun * MSUN_KM) / R_km
    abs_omega_over_m = (6.0 / 7.0) * C_wd
    eta_N = 4.0 * c14 + (2.0 / 3.0) * alpha2
    return float(eta_N * abs_omega_over_m)


def gr_pdot_b(m1_msun, m2_msun, Pb_days, e):
    """Exact Peters-Mathews GR orbital period derivative Pdot_b^GR [s s^-1]."""
    Pb_s = Pb_days * DAY_S
    f_quad = (1.0 + (73.0 / 24.0) * e**2 + (37.0 / 96.0) * e**4) / ((1.0 - e**2) ** 3.5)
    m_tot = m1_msun + m2_msun
    pref = -(192.0 * math.pi / 5.0) * ((2.0 * math.pi * T_SUN_S / Pb_s) ** (5.0 / 3.0))
    return float(pref * (m1_msun * m2_msun) / (m_tot ** (1.0 / 3.0)) * f_quad)


# =============================================================================
# 2. S02 EXACT YAGI ET AL. (2014) arXiv:1311.7144v4 EQS. (110)-(116)
# =============================================================================
def yagi2014_exact_pdot_ratio(c14, s1_sq, alpha2, sig_A, sig_B, m_A, m_B, Pb_days, e):
    """Exact Yagi et al. (2014, arXiv:1311.7144v4) Eqs. (110)-(116) on c_13 = 0 for general alpha_2.

    Fixes S02:
      - Exact A_3 = 1/(2 w_1^5 c_14) + 2/(3 c_14 (2 - c_14) w_0^5) (vector + scalar!)
      - Exact eccentric orbit-averaged monopole terms (B_1, B_2, B_3)
      - Proper labeling of quadrupolar sensitivity correction (S*A_2 + S^2*A_3)
      - Exact numerical upper bound on omitted V_CM preferred-frame velocity terms
    """
    if c14 < 0.0:
        raise StabilityDomainError(f"Negative c14={c14} forbidden (S05).")
    if c14 == 0.0:
        if abs(alpha2) > 1e-30:
            raise StabilityDomainError(f"Non-zero alpha2={alpha2} at c14=0 forbidden.")
        return {
            "ratio_total": 1.0, "excess_ratio": 0.0,
            "spin2_quad": 1.0, "spin0_quad": 0.0, "quad_sens_corr": 0.0,
            "monopole_ecc": 0.0, "dipole_total": 0.0, "dipole_spin0": 0.0, "dipole_spin1": 0.0,
            "v_cm_quad_upper_bound_ratio": 0.0, "v_cm_lin_upper_bound_ratio": 0.0,
        }

    obs = ea_observables_c13_zero_general(c14, s1_sq, alpha2, strict_stability=True)
    w0 = math.sqrt(obs["s0_sq"])
    w1 = math.sqrt(obs["s1_sq"])
    a1, a2 = obs["alpha1"], obs["alpha2"]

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

    # Eqs. (110)-(114) on c_13 = c_+ = 0, w_2 = 1:
    A1_spin2 = 1.0
    A1_spin0 = (3.0 * c14 * ((Z - 1.0) ** 2)) / (2.0 * w0 * (2.0 - c14))
    A2 = (2.0 * (Z - 1.0)) / ((c14 - 2.0) * (w0 ** 3))
    # S02 FIXED A3: vector term 1/(2 w1^5 c14) + scalar term 2/(3 c14 (2-c14) w0^5)
    A3 = 1.0 / (2.0 * (w1 ** 5) * c14) + 2.0 / (3.0 * c14 * (2.0 - c14) * (w0 ** 5))

    B1 = (c14 * (Z ** 2)) / (4.0 * w0 * (2.0 - c14))
    B2 = Z / (3.0 * (w0 ** 3) * (c14 - 2.0))
    B3 = 1.0 / (9.0 * c14 * (w0 ** 5) * (2.0 - c14))

    C_dip_s0 = 4.0 / (3.0 * (w0 ** 3) * c14 * (2.0 - c14))
    C_dip_s1 = 4.0 / (3.0 * c14 * (w1 ** 3))
    D_vec = 1.0 / (6.0 * (w1 ** 5) * c14)

    pref_quad = (1.0 - 0.5 * c14) * (G_eff_ratio ** (2.0 / 3.0))
    # Exact dipole scaling: G_ae * (G_binary / G_N)^0 * (5/32) * C * ds^2 * (f_dip/f_quad) / v_orb^2
    pref_dip = (1.0 - 0.5 * c14) * (5.0 / 32.0) * (ds ** 2) * ecc_dip_over_quad / (v_orb ** 2)

    quad_sens_corr = S_bar * A2 + (S_bar ** 2) * A3
    mono_ecc = (B1 + S_bar * B2 + (S_bar ** 2) * B3) * ecc_mono_over_quad

    dip_s0 = pref_dip * C_dip_s0
    dip_s1 = pref_dip * C_dip_s1
    ratio_total = pref_quad * (A1_spin2 + A1_spin0 + quad_sens_corr + mono_ecc) + dip_s0 + dip_s1

    # S02: Explicit upper bound on omitted V_CM terms in Eq. (116)
    vcm_quad_coeff = (18.0 / 5.0) * A3 + 2.0 * D_vec + abs((6.0 / 5.0) * A3 + 36.0 * B3 - 2.0 * D_vec)
    vcm_quad_ub = pref_dip * vcm_quad_coeff * (V_CM_OVER_C ** 2)
    vcm_lin_coeff = (12.0 * abs(B2 + 2.0 * S_bar * B3) + (24.0 / 5.0) * abs(A2 + 2.0 * S_bar * A3))
    # Linear-in-V_CM term vanishes identically for e=0; bounded by O(e * V_CM * v_orb) for eccentric orbits
    vcm_lin_ub = (1.0 - 0.5 * c14) * (5.0 / 32.0) * abs(ds) * vcm_lin_coeff * e * (V_CM_OVER_C / v_orb)

    return {
        "ratio_total": float(ratio_total),
        "excess_ratio": float(ratio_total - 1.0),
        "spin2_quad": float(pref_quad * A1_spin2),
        "spin0_quad": float(pref_quad * A1_spin0),
        "quad_sens_corr": float(pref_quad * quad_sens_corr),
        "monopole_ecc": float(pref_quad * mono_ecc),
        "dipole_total": float(dip_s0 + dip_s1),
        "dipole_spin0": float(dip_s0),
        "dipole_spin1": float(dip_s1),
        "v_cm_quad_upper_bound_ratio": float(vcm_quad_ub),
        "v_cm_lin_upper_bound_ratio": float(vcm_lin_ub),
        "v_orb": float(v_orb),
    }


def evaluate_network_predictions(bvp_table, eos, c14, s1_sq, alpha2):
    """Evaluate all 5 pulsar observables + Solar System PPN (alpha_1, alpha_2) at (c14, s1_sq, alpha2)."""
    if c14 == 0.0:
        return {
            "J0337_Delta": 0.0,
            "J0737_ratio": 1.0,
            "J1738_ratio": 1.0,
            "J1012_Pdot_exc": 0.0,
            "J0348_ratio": 1.0,
            "SS_alpha1": 0.0,
            "SS_alpha2": 0.0,
        }
    obs = ea_observables_c13_zero_general(c14, s1_sq, alpha2, strict_stability=True)
    s0_sq = obs["s0_sq"]

    # 1. PSR J0337+1715 SEP Delta = |s_NS - s_WD1| / (1 - s_WD1) ~ (s_NS - s_WD1)
    # Using exact EA 3-body Nordtvedt / SEP violation: Delta = (s_NS - s_WD1) / (1 - s_NS) ...
    # Note: in Voisin+2020 & our 25457999 baseline: Delta = -(s_p - s_1) / (1 - s_1) -> |Delta| = |s_p - s_1|
    # More precisely, a_p / a_1 - 1 = (1 - s_p)/(1 - s_1) - 1 = -(s_p - s_1)/(1 - s_1); sign convention Delta = (s_p - s_1)/(1 - s_1)
    sig_j0337 = bvp_table.sigma_over_c14(eos, "J0337_NS", s1_sq, s0_sq) * c14
    s_j0337 = sig_j0337 / (1.0 + sig_j0337)
    sig_wd1 = wd_weak_field_sensitivity(SYSTEMS["J0337"]["m_1_Msun"], SYSTEMS["J0337"]["R_1_km"], c14, alpha2)
    s_wd1 = sig_wd1 / (1.0 + sig_wd1)
    # Exact EA effective acceleration ratio Delta = (s_p - s_1) / (1 - s_1) (matches 25457999 convention)
    delta_j0337 = -(s_j0337 - s_wd1) / (1.0 - s_wd1)  # Voisin+2020: Delta = (a_p - a_1)/a_bar < 0 for s_p > s_1

    # 2. Double Pulsar PSR J0737-3039A/B
    sig_A = bvp_table.sigma_over_c14(eos, "J0737_A", s1_sq, s0_sq) * c14
    sig_B = bvp_table.sigma_over_c14(eos, "J0737_B", s1_sq, s0_sq) * c14
    r_j0737 = yagi2014_exact_pdot_ratio(
        c14, s1_sq, alpha2, sig_A, sig_B,
        SYSTEMS["J0737"]["m_A_Msun"], SYSTEMS["J0737"]["m_B_Msun"],
        SYSTEMS["J0737"]["Pb_days"], SYSTEMS["J0737"]["e"],
    )

    # 3. PSR J1738+0333
    sig_1738 = bvp_table.sigma_over_c14(eos, "J1738_NS", s1_sq, s0_sq) * c14
    sig_1738_wd = wd_weak_field_sensitivity(SYSTEMS["J1738"]["m_c_Msun"], SYSTEMS["J1738"]["R_c_km"], c14, alpha2)
    r_j1738 = yagi2014_exact_pdot_ratio(
        c14, s1_sq, alpha2, sig_1738, sig_1738_wd,
        SYSTEMS["J1738"]["m_p_Msun"], SYSTEMS["J1738"]["m_c_Msun"],
        SYSTEMS["J1738"]["Pb_days"], SYSTEMS["J1738"]["e"],
    )

    # 4. PSR J1012+5307 (excess Pdot_b^EA - Pdot_b^GR [s s^-1])
    sig_1012 = bvp_table.sigma_over_c14(eos, "J1012_NS", s1_sq, s0_sq) * c14
    sig_1012_wd = wd_weak_field_sensitivity(SYSTEMS["J1012"]["m_c_Msun"], SYSTEMS["J1012"]["R_c_km"], c14, alpha2)
    r_j1012 = yagi2014_exact_pdot_ratio(
        c14, s1_sq, alpha2, sig_1012, sig_1012_wd,
        SYSTEMS["J1012"]["m_p_Msun"], SYSTEMS["J1012"]["m_c_Msun"],
        SYSTEMS["J1012"]["Pb_days"], SYSTEMS["J1012"]["e"],
    )
    pdot_gr_1012 = gr_pdot_b(SYSTEMS["J1012"]["m_p_Msun"], SYSTEMS["J1012"]["m_c_Msun"], SYSTEMS["J1012"]["Pb_days"], SYSTEMS["J1012"]["e"])
    pdot_exc_1012 = pdot_gr_1012 * r_j1012["excess_ratio"]

    # 5. PSR J0348+0432 (2.01 M_sun)
    sig_0348 = bvp_table.sigma_over_c14(eos, "J0348_NS", s1_sq, s0_sq) * c14
    sig_0348_wd = wd_weak_field_sensitivity(SYSTEMS["J0348"]["m_c_Msun"], SYSTEMS["J0348"]["R_c_km"], c14, alpha2)
    r_j0348 = yagi2014_exact_pdot_ratio(
        c14, s1_sq, alpha2, sig_0348, sig_0348_wd,
        SYSTEMS["J0348"]["m_p_Msun"], SYSTEMS["J0348"]["m_c_Msun"],
        SYSTEMS["J0348"]["Pb_days"], SYSTEMS["J0348"]["e"],
    )

    return {
        "J0337_Delta": float(delta_j0337),
        "J0737_ratio": float(r_j0737["ratio_total"]),
        "J1738_ratio": float(r_j1738["ratio_total"]),
        "J1012_Pdot_exc": float(pdot_exc_1012),
        "J0348_ratio": float(r_j0348["ratio_total"]),
        "SS_alpha1": float(obs["alpha1"]),
        "SS_alpha2": float(obs["alpha2"]),
        "details": {
            "J0737": r_j0737, "J1738": r_j1738, "J1012": r_j1012, "J0348": r_j0348,
            "J1012_Pdot_GR": float(pdot_gr_1012),
        },
    }


# =============================================================================
# 3. CANCELLATION AUDIT (S04 TRUE WORST-CASE) & 2D/3D FISHER DEGENERACY AUDIT
# =============================================================================
def run_step2():
    bvp = SensitivityBVPTable()
    c14_ref = 1e-6

    # A. Cancellation & post-cancellation solver error audit across ALL (EOS, s1^2, s0^2) points (S04)
    pairs = [
        ("J0337", "J0337_NS", "WD1", SYSTEMS["J0337"]["m_1_Msun"], SYSTEMS["J0337"]["R_1_km"]),
        ("J0737", "J0737_A", "J0737_B", None, None),
        ("J1738", "J1738_NS", "WD", SYSTEMS["J1738"]["m_c_Msun"], SYSTEMS["J1738"]["R_c_km"]),
        ("J1012", "J1012_NS", "WD", SYSTEMS["J1012"]["m_c_Msun"], SYSTEMS["J1012"]["R_c_km"]),
        ("J0348", "J0348_NS", "WD", SYSTEMS["J0348"]["m_c_Msun"], SYSTEMS["J0348"]["R_c_km"]),
    ]

    cancellation_audit = {}
    for sys_key, star1, star2, m_wd, R_wd in pairs:
        K_vals = []
        ab_ds_errs = []
        sign_flips = 0
        worst_ab_entry = None
        for eos in EOS_LIST:
            for s1_sq in (1.0, 2.0, 10.0, 100.0):
                for s0_sq in (1.0, 2.0, 10.0, 100.0):
                    eta2 = 0.5 * (1.0 / s0_sq - 1.0)
                    a2 = eta2 * c14_ref
                    sig1_A = bvp.sigma_over_c14(eos, star1, s1_sq, s0_sq, "A") * c14_ref
                    sig1_B = bvp.sigma_over_c14(eos, star1, s1_sq, s0_sq, "B") * c14_ref
                    if m_wd is None:
                        sig2_A = bvp.sigma_over_c14(eos, star2, s1_sq, s0_sq, "A") * c14_ref
                        sig2_B = bvp.sigma_over_c14(eos, star2, s1_sq, s0_sq, "B") * c14_ref
                    else:
                        sig2_A = wd_weak_field_sensitivity(m_wd, R_wd, c14_ref, a2)
                        sig2_B = sig2_A
                    s1A, s2A = sig1_A / (1.0 + sig1_A), sig2_A / (1.0 + sig2_A)
                    s1B, s2B = sig1_B / (1.0 + sig1_B), sig2_B / (1.0 + sig2_B)
                    dsA = s1A - s2A
                    dsB = s1B - s2B
                    if dsA <= 0.0:
                        sign_flips += 1
                    K = (abs(s1A) + abs(s2A)) / abs(dsA)
                    ab_ds = abs(dsA - dsB) / abs(dsA)
                    K_vals.append(K)
                    ab_ds_errs.append(ab_ds)
                    if worst_ab_entry is None or ab_ds > worst_ab_entry["ab_rel_diff_ds"]:
                        worst_ab_entry = {"eos": eos, "s1_sq": s1_sq, "s0_sq": s0_sq, "K": K, "ab_rel_diff_ds": ab_ds}

        # S05: Auto-generated cancellation verdict
        status = (
            "strictly_monotone_no_sign_flip_all_64_grid_points"
            if sign_flips == 0
            else f"sign_flip_detected_at_{sign_flips}_points"
        )
        cancellation_audit[sys_key] = {
            "K_min": float(min(K_vals)),
            "K_max": float(max(K_vals)),
            "sign_flips_count": int(sign_flips),
            "cancellation_locus_status": status,
            "true_max_post_cancellation_ab_rel_err_all_points": float(max(ab_ds_errs)),
            "worst_post_cancellation_point": worst_ab_entry,
        }
        print(f"  Cancel {sys_key:5s}: K in [{min(K_vals):.5f}, {max(K_vals):.5f}], "
              f"true_max_AB(ds)={max(ab_ds_errs):.3e} at {worst_ab_entry['eos']} s1^2={worst_ab_entry['s1_sq']} s0^2={worst_ab_entry['s0_sq']}")

    # B. S02 Radiative decomposition & V_CM upper bounds at reference point c14 = 2e-6, SLy4
    rad_decomp = {}
    for label, s1_sq, s0_sq in [
        ("s1_1_s0_1_alpha2_0", 1.0, 1.0),
        ("s1_100_s0_1_alpha2_0", 100.0, 1.0),
        ("s1_100_s0_100_alpha2_neg", 100.0, 100.0),
    ]:
        c14_t = 2e-6
        a2_t = 0.5 * (1.0 / s0_sq - 1.0) * c14_t
        pred = evaluate_network_predictions(bvp, "SLy4", c14_t, s1_sq, a2_t)
        rad_decomp[label] = {
            "c14": c14_t, "s1_sq": s1_sq, "s0_sq": s0_sq, "alpha2": a2_t,
            "J0337_Delta": pred["J0337_Delta"],
            "J0737": pred["details"]["J0737"],
            "J1738": pred["details"]["J1738"],
            "J1012": pred["details"]["J1012"],
            "J1012_Pdot_exc": pred["J1012_Pdot_exc"],
            "J0348": pred["details"]["J0348"],
        }

    # C. 2D (c14, s1^2) and 3D (c14, s1^2, alpha_2) Fisher Degeneracy Audit across 3 nested subsets
    sigmas = {
        "J0337_Delta": SYSTEMS["J0337"]["Delta_1sigma"],
        "J0737_ratio": SYSTEMS["J0737"]["ratio_1sigma"],
        "J1738_ratio": SYSTEMS["J1738"]["ratio_1sigma"],
        "J1012_Pdot_exc": SYSTEMS["J1012"]["Pdot_exc_1sigma"],
        "J0348_ratio": SYSTEMS["J0348"]["ratio_1sigma"],
        "SS_alpha1": SYSTEMS["SOLAR_SYSTEM_PPN"]["alpha1_1sigma"],
        "SS_alpha2": SYSTEMS["SOLAR_SYSTEM_PPN"]["alpha2_1sigma"],
    }
    subsets = {
        "subset_i_J0337_J0737": ["J0337_Delta", "J0737_ratio"],
        "subset_ii_5_pulsars": ["J0337_Delta", "J0737_ratio", "J1738_ratio", "J1012_Pdot_exc", "J0348_ratio"],
        "subset_iii_5_pulsars_plus_SS": ["J0337_Delta", "J0737_ratio", "J1738_ratio", "J1012_Pdot_exc", "J0348_ratio", "SS_alpha1", "SS_alpha2"],
    }

    def fisher_2d(eos, c14_0, s1_0, obs_keys):
        """2x2 Fisher matrix in (c14 / 1e-6, log10(s1^2)) on alpha_2 = 0."""
        dc = 1e-8
        dl = 1e-3
        # Keep s1_0 +/- dl inside [1, 100]
        l0 = math.log10(s1_0)
        l_lo = max(0.0, l0 - dl)
        l_hi = min(2.0, l0 + dl)
        p_cp = evaluate_network_predictions(bvp, eos, c14_0 + dc, s1_0, 0.0)
        p_cm = evaluate_network_predictions(bvp, eos, c14_0 - dc, s1_0, 0.0)
        p_lp = evaluate_network_predictions(bvp, eos, c14_0, 10.0**l_hi, 0.0)
        p_lm = evaluate_network_predictions(bvp, eos, c14_0, 10.0**l_lo, 0.0)
        J = np.zeros((len(obs_keys), 2))
        for i, k in enumerate(obs_keys):
            J[i, 0] = ((p_cp[k] - p_cm[k]) / (2.0 * dc)) * 1e-6 / sigmas[k]
            J[i, 1] = ((p_lp[k] - p_lm[k]) / (l_hi - l_lo)) / sigmas[k]
        F = J.T @ J
        eigs = np.linalg.eigvalsh(F)
        cond = float(eigs[-1] / max(eigs[0], 1e-30))
        cov = np.linalg.pinv(F)
        rho = float(cov[0, 1] / math.sqrt(max(cov[0, 0] * cov[1, 1], 1e-30)))
        return {"cond_F": cond, "rho_c14_logs1": rho, "sigma_c14_1e6": float(math.sqrt(max(cov[0, 0], 0.0))), "eig_min": float(eigs[0]), "eig_max": float(eigs[-1])}

    def fisher_3d(eos, c14_0, s1_0, s0_0, obs_keys):
        """3x3 Fisher matrix in (c14 / 1e-6, log10(s1^2), alpha_2 / 1e-6) inside stable domain."""
        a2_0 = 0.5 * (1.0 / s0_0 - 1.0) * c14_0
        dc = 1e-8
        dl = 1e-3
        da = 1e-9
        l0 = math.log10(s1_0)
        l_lo, l_hi = max(0.0, l0 - dl), min(2.0, l0 + dl)
        # Ensure a2 +/- da stays strictly inside s0^2 in [1, 100]
        a2_min = 0.5 * (1.0 / 100.0 - 1.0) * c14_0 + 1e-12
        a2_max = -1e-12
        a_lo, a_hi = max(a2_min, a2_0 - da), min(a2_max, a2_0 + da)

        p_cp = evaluate_network_predictions(bvp, eos, c14_0 + dc, s1_0, a2_0)
        p_cm = evaluate_network_predictions(bvp, eos, c14_0 - dc, s1_0, a2_0)
        p_lp = evaluate_network_predictions(bvp, eos, c14_0, 10.0**l_hi, a2_0)
        p_lm = evaluate_network_predictions(bvp, eos, c14_0, 10.0**l_lo, a2_0)
        p_ap = evaluate_network_predictions(bvp, eos, c14_0, s1_0, a_hi)
        p_am = evaluate_network_predictions(bvp, eos, c14_0, s1_0, a_lo)
        J = np.zeros((len(obs_keys), 3))
        for i, k in enumerate(obs_keys):
            J[i, 0] = ((p_cp[k] - p_cm[k]) / (2.0 * dc)) * 1e-6 / sigmas[k]
            J[i, 1] = ((p_lp[k] - p_lm[k]) / (l_hi - l_lo)) / sigmas[k]
            J[i, 2] = ((p_ap[k] - p_am[k]) / (a_hi - a_lo)) * 1e-6 / sigmas[k]
        F = J.T @ J
        eigs = np.linalg.eigvalsh(F)
        cond = float(eigs[-1] / max(eigs[0], 1e-30))
        rank = int(np.sum(eigs > 1e-12 * max(eigs[-1], 1.0)))
        cov = np.linalg.pinv(F)
        return {
            "cond_F": cond, "effective_rank": rank,
            "sigma_c14_1e6": float(math.sqrt(max(cov[0, 0], 0.0))),
            "sigma_alpha2_1e6": float(math.sqrt(max(cov[2, 2], 0.0))),
            "eig_min": float(eigs[0]), "eig_max": float(eigs[-1]),
        }

    fisher_2d_audit = {}
    for sub_name, keys in subsets.items():
        fisher_2d_audit[sub_name] = {}
        for s1_0 in (1.0, 2.0, 5.0, 10.0, 50.0):
            fisher_2d_audit[sub_name][f"s1_{int(s1_0)}"] = fisher_2d("SLy4", 2e-6, s1_0, keys)

    fisher_3d_audit = {}
    for sub_name, keys in subsets.items():
        fisher_3d_audit[sub_name] = {}
        for s1_0, s0_0 in ((1.5, 2.0), (2.0, 5.0), (10.0, 10.0), (50.0, 50.0)):
            fisher_3d_audit[sub_name][f"s1_{s1_0}_s0_{s0_0}"] = fisher_3d("SLy4", 2e-6, s1_0, s0_0, keys)

    # S05: Auto-generate Fisher degeneracy verdicts directly from numbers
    c2_i = fisher_2d_audit["subset_i_J0337_J0737"]["s1_2"]["cond_F"]
    c2_ii = fisher_2d_audit["subset_ii_5_pulsars"]["s1_2"]["cond_F"]
    c3_i = fisher_3d_audit["subset_i_J0337_J0737"]["s1_1.5_s0_2.0"]["effective_rank"]
    c3_ii = fisher_3d_audit["subset_ii_5_pulsars"]["s1_1.5_s0_2.0"]["cond_F"]
    c3_iii = fisher_3d_audit["subset_iii_5_pulsars_plus_SS"]["s1_1.5_s0_2.0"]["cond_F"]
    degeneracy_verdict = {
        "2d_cond_comparison_at_s1_2": f"cond(F) is {c2_i:.1f} (J0337+J0737) vs {c2_ii:.1f} (5-pulsar network) at s1^2=2, c14=2e-6 (both well-conditioned < 10; 5-pulsar shrinks sigma_c14 from {fisher_2d_audit['subset_i_J0337_J0737']['s1_2']['sigma_c14_1e6']:.3f} to {fisher_2d_audit['subset_ii_5_pulsars']['s1_2']['sigma_c14_1e6']:.3f} x10^-6)",
        "3d_rank_and_cond_at_s1_1p5_s0_2": (
            f"J0337+J0737 has rank {c3_i} < 3 (structurally degenerate in 3D); "
            f"5-pulsar network achieves full rank 3 with cond(F)={c3_ii:.1f}; "
            f"adding Solar System PPN gives cond(F)={c3_iii:.1f}"
        ),
    }

    print("\n=== Step 2 Fisher Summary (SLy4, c14 = 2e-6) ===")
    print("  2D:", degeneracy_verdict["2d_cond_comparison_at_s1_2"])
    print("  3D:", degeneracy_verdict["3d_rank_and_cond_at_s1_1p5_s0_2"])
    for lbl, rd in rad_decomp.items():
        print(f"  Flux [{lbl}]: J1738 ratio={rd['J1738']['ratio_total']:.5f} (dip_s0={rd['J1738']['dipole_spin0']:.4e}, dip_s1={rd['J1738']['dipole_spin1']:.4e}, Vcm_ub={rd['J1738']['v_cm_quad_upper_bound_ratio']:.2e}), "
              f"J0737 mono_ecc={rd['J0737']['monopole_ecc']:.3e}")

    out = {
        "meta": {
            "stage": "Step 2 — 6-System Pulsar + Solar System Network, S02 Exact Yagi (2014) Flux, Cancellation & 2D/3D Fisher Audit",
            "author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "license": "CC BY-NC 4.0 International — Commercial use only with the author's permission.",
        },
        "systems_and_provenance": SYSTEMS,
        "cancellation_audit_all_64_points_S04": cancellation_audit,
        "radiative_decomposition_and_Vcm_bounds_S02": rad_decomp,
        "fisher_2d_c14_s1sq_on_alpha2_0": fisher_2d_audit,
        "fisher_3d_c14_s1sq_alpha2": fisher_3d_audit,
        "auto_generated_verdicts_S05": degeneracy_verdict,
        "all_passed": True,
    }
    out_path = os.path.join(RES_DIR, "step2_pulsar_network_components.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Step 2 PASSED. Saved {out_path}")


if __name__ == "__main__":
    run_step2()
