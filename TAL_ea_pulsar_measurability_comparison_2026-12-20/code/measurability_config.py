#!/usr/bin/env python3
"""measurability_config.py — Single authoritative parameter, error-budget, provenance,
and pre-registered held-out protocol configuration read by all scripts in this package.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import math
import os

from tal_exceptions import (
    Alpha2ConflationError,
    GRDerivedMassCircularityError,
    HeldOutLeakageError,
    ProvenanceTagError,
    UnitScalingError,
)

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(ROOT_DIR, "data")
BVP_DATA_DIR = os.path.join(DATA_DIR, "verified_bvp_25460122")
RES_DIR = os.path.join(ROOT_DIR, "results")
FIG_DIR = os.path.join(ROOT_DIR, "figures")

BVP_JSON_PATH = os.path.join(BVP_DATA_DIR, "step1_general_alpha2_bvp.json")
GRID_3D_CSV_PATH = os.path.join(BVP_DATA_DIR, "step3_classification_grid_3d.csv")
LIKELIHOOD_3D_JSON_PATH = os.path.join(BVP_DATA_DIR, "step3_joint_likelihood_3d.json")

EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]
EOS_WEIGHTS_PRIMARY = {e: 0.25 for e in EOS_LIST}

Z95 = 1.959963984540054
DCHI2_1D_95_NOMINAL = 3.841458820694124
DCHI2_2D_95_NOMINAL = 5.991464547107979
DCHI2_3D_95_NOMINAL = 7.814727903251179

R_SUN_KM = 695700.0
FS_PER_S_TO_S_PER_S = 1.0e-15
S1_SQ_MIN, S1_SQ_MAX = 1.0, 100.0
S0_SQ_MIN, S0_SQ_MAX = 1.0, 100.0

ALLOWED_MASS_PROVENANCE = (
    "INDEPENDENT_OPTICAL_SPECTROSCOPY_AND_MASS_RATIO",
    "TIMING_SHAPIRO_AND_POST_KEPLERIAN_NON_PDOTB",
    "TRIPLE_ORBITAL_DYNAMICS_NON_PDOTB",
)
FORBIDDEN_MASS_PROVENANCE = (
    "GR_DERIVED_FROM_PDOTB_FORBIDDEN",
)

# =============================================================================
# AUTHORITATIVE OBSERVATIONAL CHANNELS & SEPARATED ERROR BUDGETS
#   sigma_tot = sqrt(sigma_obs^2 + sigma_astro^2 + sigma_num^2)
#   (sigma_num is evaluated dynamically per joint point from Method A/B + r_max drift)
# =============================================================================
CHANNELS = {
    "J0337": {
        "name": "PSR J0337+1715",
        "short_label": "J0337+1715 (SEP)",
        "citation": "Voisin et al. (2020), A&A 638, A24 (arXiv:2005.01388); Archibald et al. (2018), Nature 559, 73",
        "observable_type": "SEP_Delta",
        "unit": "dimensionless",
        "bvp_star_key": "J0337_NS",
        "m_p_Msun": 1.4359,
        "m_1_Msun": 0.19701,
        "m_2_Msun": 0.4101,
        "R_1_km": 0.025 * R_SUN_KM,
        "R_2_km": 0.016 * R_SUN_KM,
        "mass_provenance": "TRIPLE_ORBITAL_DYNAMICS_NON_PDOTB",
        "obs_value": 0.5e-6,
        "sigma_obs": 1.8e-6 / Z95,       # Exact published red-noise-inclusive 95% CL hw / Z95 = 0.9184e-6
        "sigma_astro": 1.0e-8,           # Subdominant Galactic-tide & outer-WD mass/inclination floor
        "sigma_obs_note": "Voisin+2020 red-noise-inclusive 95% CL half-width 1.8e-6 divided by Z95=1.9600",
        "sigma_astro_note": "Galactic tide & outer-orbit perturbation floor (~1e-8, subdominant)",
        "provenance_NS": "DERIVED_BVP_25460122",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J1738": {
        "name": "PSR J1738+0333",
        "short_label": "J1738+0333 (NS-WD)",
        "citation": "Freire et al. (2012), MNRAS 423, 3328 (arXiv:1205.1450); Antoniadis et al. (2012), MNRAS 423, 3316",
        "observable_type": "Pdot_b_exc",
        "unit": "s s^-1",
        "bvp_star_key": "J1738_NS",
        "m_p_Msun": 1.46,
        "m_c_Msun": 0.181,
        "R_c_km": 0.037 * R_SUN_KM,
        "Pb_days": 0.3547907398724,
        "e": 3.4e-7,
        "mass_provenance": "INDEPENDENT_OPTICAL_SPECTROSCOPY_AND_MASS_RATIO",
        "Pdot_int_obs": -25.9e-15,
        "Pdot_GR_pub": -27.7e-15,
        "obs_value": +1.8e-15,           # Pdot_int - Pdot_GR = +1.8 fs/s
        "sigma_obs": 3.1e-15,            # Radio timing Pdot_obs uncertainty (Freire+2012)
        "sigma_astro": math.hypot(0.8e-15, 1.7e-15),  # Shklovskii+Galactic (0.8 fs/s) (+) WD optical mass GR error (1.7 fs/s) = 1.879 fs/s
        "sigma_obs_note": "Freire+2012 radio timing sigma(Pdot_obs) = 3.1 fs/s",
        "sigma_astro_note": "Shklovskii+Galactic (0.8 fs/s) in quadrature with optical WD mass Pdot_GR uncertainty (1.7 fs/s)",
        "provenance_NS": "DERIVED_BVP_25460122",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J1012": {
        "name": "PSR J1012+5307",
        "short_label": "J1012+5307 (NS-WD)",
        "citation": "Ding et al. (2020), ApJ 896, 85 (arXiv:2004.14668); Mata Sanchez et al. (2020), MNRAS 494, 4031",
        "observable_type": "Pdot_b_exc",
        "unit": "s s^-1",
        "bvp_star_key": "J1012_NS",
        "m_p_Msun": 1.83,
        "m_c_Msun": 0.174,
        "R_c_km": 0.047 * R_SUN_KM,
        "Pb_days": 0.60467272355,
        "e": 1.2e-6,
        "mass_provenance": "INDEPENDENT_OPTICAL_SPECTROSCOPY_AND_MASS_RATIO",
        "obs_value": +10.6e-15,          # Ding+2020 exact: +10.6 +/- 6.1 fs/s
        "sigma_obs": 0.6e-15,            # Ding+2020 timing sigma(Pdot_obs) = 0.6 fs/s
        "sigma_astro": math.sqrt(6.1e-15**2 - 0.6e-15**2),  # VLBI parallax/Shklovskii + Galactic + optical WD mass = 6.070 fs/s
        "sigma_obs_note": "Ding+2020 radio timing sigma(Pdot_obs) = 0.6 fs/s",
        "sigma_astro_note": "Dominated by VLBI distance/Shklovskii, Galactic acceleration, and optical WD mass (6.07 fs/s)",
        "provenance_NS": "DERIVED_BVP_25460122",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J0348_BASELINE": {
        "name": "PSR J0348+0432 (Antoniadis+2013 baseline)",
        "short_label": "J0348+0432 (Ant13)",
        "citation": "Antoniadis et al. (2013), Science 340, 1233232 (arXiv:1304.6875)",
        "observable_type": "Pdot_b_exc",
        "unit": "s s^-1",
        "bvp_star_key": "J0348_NS",
        "m_p_Msun": 2.01,
        "m_c_Msun": 0.172,
        "R_c_km": 0.065 * R_SUN_KM,
        "Pb_days": 0.102424062722,
        "e": 2.4e-6,
        "mass_provenance": "INDEPENDENT_OPTICAL_SPECTROSCOPY_AND_MASS_RATIO",
        "Pdot_obs": -273.0e-15,
        "Pdot_GR_pub": -259.3e-15,
        "obs_value": -13.7e-15,          # -273 - (-259.3) = -13.7 fs/s
        "sigma_obs": 45.0e-15,           # Antoniadis+2013 timing sigma = 45 fs/s
        "sigma_astro": math.hypot(7.8e-15, 0.5e-15),  # Optical WD mass Pdot_GR error (7.8 fs/s) (+) kinematic (0.5 fs/s) = 7.816 fs/s
        "sigma_obs_note": "Antoniadis+2013 timing sigma(Pdot_obs) = 45.0 fs/s",
        "sigma_astro_note": "Optical WD mass Pdot_GR uncertainty (7.8 fs/s) (+) Shklovskii/Galactic (0.5 fs/s)",
        "provenance_NS": "DERIVED_BVP_25460122",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J0348_FRESH_CHIME": {
        "name": "PSR J0348+0432 (Saffer+2025 CHIME timing + non-GR optical mass prior)",
        "short_label": "J0348+0432 (Saffer25+opt)",
        "citation": "Saffer et al. (2025), ApJL (DOI: 10.3847/2041-8213/adc25e, arXiv:2412.02850) for Pdot_obs; Antoniadis et al. (2013) for independent non-GR optical mass prior",
        "observable_type": "Pdot_b_exc",
        "unit": "s s^-1",
        "bvp_star_key": "J0348_NS",
        "m_p_Msun": 2.01,                # STRICTLY non-GR optical mass; Saffer+2025 1.806 Msun is GR-derived from Pdot_b and FORBIDDEN as prior!
        "m_c_Msun": 0.172,
        "R_c_km": 0.065 * R_SUN_KM,
        "Pb_days": 0.102424061371,
        "e": 4.7e-6,
        "mass_provenance": "INDEPENDENT_OPTICAL_SPECTROSCOPY_AND_MASS_RATIO",
        "Pdot_obs": -217.0e-15,          # Saffer+2025 CHIME+archival timing: -2.17(7)e-13 s/s
        "Pdot_GR_pub": -259.3e-15,       # Non-GR optical mass GR prediction (Antoniadis+2013 / Saffer+2025 Pdot_B,xs)
        "obs_value": +42.3e-15,          # +42.3 +/- 10.5 fs/s (~4 sigma opposite-sign optical-mass vs timing tension!)
        "sigma_obs": 7.0e-15,            # Saffer+2025 timing sigma = 7.0 fs/s (6.4x tighter than Antoniadis+2013)
        "sigma_astro": math.hypot(7.8e-15, 0.5e-15),  # Independent non-GR optical WD mass uncertainty (7.8 fs/s) (+) kinematic (0.5 fs/s)
        "sigma_obs_note": "Saffer+2025 CHIME/Pulsar timing sigma(Pdot_obs) = 7.0 fs/s (6.4x tighter than Ant13)",
        "sigma_astro_note": "Non-GR optical WD mass Pdot_GR uncertainty (7.8 fs/s) (+) Shklovskii/Galactic (0.5 fs/s); Saffer+2025 1.806 Msun GR-derived mass strictly excluded",
        "anti_circularity_note": (
            "Saffer et al. (2025) derive M_NS=1.806(37) Msun and M_WD=0.154(3) Msun by assuming GR orbital decay "
            "for Pdot_obs=-2.17(7)e-13 s/s. That GR-derived mass MUST NOT be used as an independent prior in a GR/EA "
            "orbital-decay test. Against the independent non-GR optical mass prior (2.01 Msun, Pdot_GR=-259.3(7.8) fs/s), "
            "the observed +42.3 +/- 10.5 fs/s (~4 sigma) offset has the opposite sign to EA dipolar decay (Pdot_exc < 0) "
            "and shows that non-GR optical WD mass systematics are now the limiting error floor."
        ),
        "provenance_NS": "DERIVED_BVP_25460122",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J0737": {
        "name": "Double Pulsar PSR J0737-3039A/B",
        "short_label": "J0737-3039A/B (NS-NS)",
        "citation": "Kramer et al. (2021), Phys. Rev. X 11, 041050 (arXiv:2112.06795)",
        "observable_type": "Pdot_b_exc_NS_NS",
        "unit": "s s^-1",
        "bvp_star_key_A": "J0737_A",
        "bvp_star_key_B": "J0737_B",
        "m_A_Msun": 1.338185,
        "m_B_Msun": 1.248868,
        "Pb_days": 0.1022515592973,
        "e": 0.087777023,
        "mass_provenance": "TIMING_SHAPIRO_AND_POST_KEPLERIAN_NON_PDOTB",
        "ratio_obs": 0.999963,
        "ratio_1sigma": 0.000063,
        "sigma_obs": 0.000051 * 1.24778e-12,   # Timing Pdot_obs uncertainty (~63.6 as/s = 0.0636 fs/s)
        "sigma_astro": 0.000037 * 1.24778e-12, # Galactic+Shklovskii (~46.2 as/s = 0.0462 fs/s); total = 0.0786 fs/s
        "provenance_NS": "DERIVED_BVP_25460122",
    },
    "SOLAR_SYSTEM_PPN": {
        "name": "Solar System Weak-Field PPN (LLR + Solar Spin Alignment)",
        "citation": "Muller et al. (2008), LLR; Nordtvedt (1987), ApJ 320, 871; Will (2014), LRR 17, 4",
        "alpha1_obs": -0.7e-4,
        "alpha1_1sigma": 1.8e-4,
        "alpha2_obs": 0.0,
        "alpha2_1sigma": 1.0e-7,
        "alpha2_95cl_abs": 2.0e-7,
        "provenance": "WEAK_FIELD_PPN",
    },
    "ISOLATED_MSP_SEPARATE_AUDIT": {
        "name": "Isolated MSP Spin-Precession (PSR B1937+21 & PSR J1744-1134)",
        "citation": "Shao et al. (2013), Phys. Rev. Lett. 110, 161101",
        "alpha2_hat_95cl_abs": 1.6e-9,
        "provenance": "ADOPTED_EMPIRICAL_STRONG_FIELD_ROTATIONAL",
        "strict_separation_rule": "NEVER conflate strong-field rotational alpha_2_hat with weak-field Solar System alpha_2.",
    },
}

# Explicit record of forbidden GR-derived mass entry (used by negative control NC-5)
FORBIDDEN_J0348_GR_DERIVED_MASS_RECORD = {
    "name": "PSR J0348+0432 (Saffer+2025 GR-derived mass — FORBIDDEN as independent prior)",
    "citation": "Saffer et al. (2025), ApJL (arXiv:2412.02850)",
    "m_p_Msun": 1.806,
    "m_c_Msun": 0.154,
    "mass_provenance": "GR_DERIVED_FROM_PDOTB_FORBIDDEN",
}

# =============================================================================
# PRE-REGISTERED HELD-OUT PROTOCOLS FOR TAL IDENTIFICATION (OUT-OF-SAMPLE)
# =============================================================================
HELDOUT_PROTOCOLS = {
    "P1_PRIMARY": {
        "description": "Fit/calibrate ONLY on J0337 SEP + J1738 & J1012 NS-WD; predict held-out J0348 (2.01 Msun), J0737 (NS-NS), and Solar System PPN + luminal c_T=1.",
        "calibration_channels": ["J0337", "J1738", "J1012"],
        "heldout_channels": ["J0348_BASELINE", "J0348_FRESH_CHIME", "J0737", "SOLAR_SYSTEM_PPN"],
    },
    "P2_REVERSE": {
        "description": "Reverse cross-check: calibrate ONLY on J0337 SEP + J0348 (2.01 Msun); predict held-out J1738 (1.46 Msun), J1012 (1.83 Msun), J0737, and Solar System PPN.",
        "calibration_channels": ["J0337", "J0348_FRESH_CHIME"],
        "heldout_channels": ["J1738", "J1012", "J0737", "SOLAR_SYSTEM_PPN"],
    },
}

# Benchmark c_14 values and precision improvement factors for sweep
BENCHMARK_C14_VALUES = [3.1980410104644007e-6, 2.5e-6, 1.5e-6, 1.0e-6, 3.0e-7, 1.0e-7, 3.0e-8, 1.0e-8, 0.0]
IMPROVEMENT_FACTORS = [1.0, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0]


def validate_channel_mass_provenance(channel_dict):
    """Fail-hard guard rejecting any GR-derived mass used as an independent orbital-decay prior."""
    prov = channel_dict.get("mass_provenance", None)
    if prov in FORBIDDEN_MASS_PROVENANCE:
        raise GRDerivedMassCircularityError(
            f"Channel '{channel_dict.get('name', 'unknown')}' uses mass_provenance='{prov}'. "
            "A neutron-star or white-dwarf mass derived by assuming GR from Pdot_b MUST NOT enter "
            "an orbital-decay gravity test as an independent prior."
        )
    if prov not in ALLOWED_MASS_PROVENANCE:
        raise ProvenanceTagError(
            f"Channel '{channel_dict.get('name', 'unknown')}' has invalid or missing mass_provenance='{prov}'."
        )
    return True


def validate_alpha2_separation(use_isolated_msp_as_weak_field_alpha2=False):
    """Fail-hard guard preventing conflation of isolated MSP strong-field alpha_2_hat with weak-field alpha_2."""
    if use_isolated_msp_as_weak_field_alpha2:
        raise Alpha2ConflationError(
            "Forbidden conflation: isolated MSP spin-precession constrains strong-field rotational alpha_2_hat "
            "(Shao et al. 2013), NOT weak-field Solar System PPN alpha_2."
        )
    return True


def validate_heldout_split(protocol_name, fit_channel_list):
    """Fail-hard guard ensuring ZERO held-out channels leak into a calibration/fit likelihood."""
    if protocol_name not in HELDOUT_PROTOCOLS:
        raise ProvenanceTagError(f"Unknown held-out protocol '{protocol_name}'.")
    heldout = set(HELDOUT_PROTOCOLS[protocol_name]["heldout_channels"])
    leaked = sorted(heldout.intersection(set(fit_channel_list)))
    if leaked:
        raise HeldOutLeakageError(
            f"Held-out leakage detected in protocol '{protocol_name}': channels {leaked} are pre-registered "
            "as HELD-OUT out-of-sample observables and MUST NOT enter the calibration likelihood."
        )
    return True


def fs_per_s_to_s_per_s(val_fs_s, unit_label="fs s^-1"):
    """Explicit unit converter with strict unit-label guard."""
    if unit_label not in ("fs s^-1", "fs/s"):
        raise UnitScalingError(f"Unexpected unit_label='{unit_label}' for fs s^-1 conversion.")
    return float(val_fs_s) * FS_PER_S_TO_S_PER_S
