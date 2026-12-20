#!/usr/bin/env python3
"""roadmap_config.py — Authoritative configuration for the TAL luminal-tensor EA (c_13 = 0)
next-generation reachability and EA consistency test in the fixed TAL realization.

Incorporates all four mandatory methodological corrections relative to 10.5281/zenodo.25461744:
  FIX 1: PSR J1012+5307 error decomposition from Ding et al. (2020) ApJ 896, 85:
         sigma_obs = 4.0 fs/s, sigma_astro = sqrt(6.1^2 - 4.0^2) = 4.6054 fs/s, sigma_tot = 6.100 fs/s.
  FIX 2: Strict likelihood / SNR self-consistency across cleanly separated J0348 branches
         (L-Ant13, L-Fresh-Obs, L-Fresh-ZeroOffset), guarded by LikelihoodSNRConsistencyError (NC-9).
  FIX 3: True leak-proof calibration-only likelihood filtering from raw channel observables,
         verified by 1000x held-out perturbation invariance (max_abs_diff == 0.0, NC-6b).
  FIX 4: Honest scientific scoping — cross-system pulsar ratios test luminal-tensor EA (c_13 = 0)
         internal consistency & TAL falsification; they do NOT uniquely distinguish TAL from
         generic c_13 = 0 EA without an additional TAL-specific action relation.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import math
import os

from tal_exceptions import (
    Alpha2ConflationError,
    GRDerivedMassCircularityError,
    HeldOutLeakageError,
    LikelihoodSNRConsistencyError,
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
Z95 = 1.959963984540054
DCHI2_1D_95_NOMINAL = 3.841458820694124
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
# CHANNELS & DECOMPOSED ERROR BUDGETS (with FIX 1 for J1012 & FIX 2 J0348 branches)
# =============================================================================
CHANNELS = {
    "J0337": {
        "name": "PSR J0337+1715",
        "short_label": "J0337+1715 (SEP)",
        "citation": (
            "Voisin et al. (2020), A&A 638, A24 (arXiv:2005.01388); "
            "Archibald et al. (2018), Nature 559, 73; "
            "Voisin et al. (2025), arXiv:2411.10066"
        ),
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
        "sigma_obs": 1.8e-6 / Z95,       # 9.1838e-7 (Voisin+2020 red-noise-inclusive 95% CL / Z95)
        "sigma_astro": 1.0e-8,           # Subdominant Galactic-tide & outer-orbit perturbation floor
        "sigma_GR_opt": 0.0,
        "sigma_kin_VLBI": 1.0e-8,
        "provenance_NS": "DERIVED_BVP_25460122",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J1738": {
        "name": "PSR J1738+0333",
        "short_label": "J1738+0333 (NS-WD)",
        "citation": (
            "Freire et al. (2012), MNRAS 423, 3328 (arXiv:1205.1450); "
            "Antoniadis et al. (2012), MNRAS 423, 3316"
        ),
        "observable_type": "Pdot_b_exc",
        "unit": "s s^-1",
        "bvp_star_key": "J1738_NS",
        "m_p_Msun": 1.46,
        "m_c_Msun": 0.181,
        "R_c_km": 0.037 * R_SUN_KM,
        "Pb_days": 0.3547907398724,
        "e": 3.4e-7,
        "mass_provenance": "INDEPENDENT_OPTICAL_SPECTROSCOPY_AND_MASS_RATIO",
        "obs_value": +1.8e-15,
        "sigma_obs": 3.1e-15,            # Radio timing (Freire+2012)
        "sigma_GR_opt": 1.7e-15,         # Optical WD mass + q (Antoniadis+2012 / Freire+2012)
        "sigma_kin_VLBI": 0.8e-15,       # Shklovskii VLBI distance + Galactic acceleration
        "sigma_astro": math.hypot(1.7e-15, 0.8e-15),  # 1.8788 fs/s
        "provenance_NS": "DERIVED_BVP_25460122",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J1012": {
        "name": "PSR J1012+5307",
        "short_label": "J1012+5307 (NS-WD)",
        "citation": (
            "Ding et al. (2020), ApJ 896, 85 (arXiv:2004.14668); "
            "Mata Sanchez et al. (2020), MNRAS 494, 4031"
        ),
        "observable_type": "Pdot_b_exc",
        "unit": "s s^-1",
        "bvp_star_key": "J1012_NS",
        "m_p_Msun": 1.83,
        "m_c_Msun": 0.174,
        "R_c_km": 0.047 * R_SUN_KM,
        "Pb_days": 0.60467272355,
        "e": 1.2e-6,
        "mass_provenance": "INDEPENDENT_OPTICAL_SPECTROSCOPY_AND_MASS_RATIO",
        "obs_value": +10.6e-15,          # Ding+2020: +10.6 +/- 6.1 fs/s
        "sigma_obs": 4.0e-15,            # FIX 1: Ding+2020 exact timing uncertainty = 4.0 fs/s (NOT 0.6 fs/s!)
        "sigma_astro": math.sqrt(6.1e-15**2 - 4.0e-15**2),  # FIX 1: sqrt(21.21) = 4.60543 fs/s
        "sigma_GR_opt": 3.5e-15,         # Parametric sub-split consistent with Ding+2020 optical WD mass + q
        "sigma_kin_VLBI": math.sqrt(6.1e-15**2 - 4.0e-15**2 - 3.5e-15**2),  # 2.9933 fs/s VLBI Shklovskii+Galactic
        "provenance_NS": "DERIVED_BVP_25460122",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J0348_ANT13": {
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
        "obs_value": -13.7e-15,          # -273.0 - (-259.3) = -13.7 fs/s
        "sigma_obs": 45.0e-15,           # Antoniadis+2013 timing sigma
        "sigma_GR_opt": 7.8e-15,         # Optical WD mass + q (Antoniadis+2013)
        "sigma_kin_VLBI": 0.5e-15,       # Shklovskii + Galactic
        "sigma_astro": math.hypot(7.8e-15, 0.5e-15),  # 7.8160 fs/s
        "provenance_NS": "DERIVED_BVP_25460122",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J0348_FRESH_OBS": {
        "name": "PSR J0348+0432 (Saffer+2025 CHIME timing + non-GR optical mass prior, real observed offset)",
        "short_label": "J0348+0432 (Saffer25 obs)",
        "citation": (
            "Saffer et al. (2025), ApJL (DOI: 10.3847/2041-8213/adc25e, arXiv:2412.02850) for Pdot_obs; "
            "Antoniadis et al. (2013), Science 340, 1233232 for independent non-GR optical mass prior"
        ),
        "observable_type": "Pdot_b_exc",
        "unit": "s s^-1",
        "bvp_star_key": "J0348_NS",
        "m_p_Msun": 2.01,
        "m_c_Msun": 0.172,
        "R_c_km": 0.065 * R_SUN_KM,
        "Pb_days": 0.102424061371,
        "e": 4.7e-6,
        "mass_provenance": "INDEPENDENT_OPTICAL_SPECTROSCOPY_AND_MASS_RATIO",
        "obs_value": +42.3e-15,          # Real observed offset (-217.0 - (-259.3) = +42.3 fs/s, opposite sign to EA!)
        "sigma_obs": 7.0e-15,            # Saffer+2025 CHIME/Pulsar + archival timing
        "sigma_GR_opt": 7.8e-15,         # Independent non-GR optical WD mass + q (Antoniadis+2013)
        "sigma_kin_VLBI": 0.5e-15,       # Shklovskii + Galactic acceleration
        "sigma_astro": math.hypot(7.8e-15, 0.5e-15),  # 7.8160 fs/s
        "provenance_NS": "DERIVED_BVP_25460122",
        "provenance_WD": "WEAK_FIELD_PPN",
    },
    "J0348_FRESH_ZERO_OFFSET": {
        "name": "PSR J0348+0432 (Saffer+2025 sigma + non-GR optical sigma, centered zero-offset sensitivity benchmark)",
        "short_label": "J0348+0432 (Saffer25 0-off)",
        "citation": (
            "Sensitivity benchmark using Saffer et al. (2025) timing sigma (7.0 fs/s) and Antoniadis et al. (2013) "
            "optical sigma (7.8 fs/s) centered at zero offset (assuming future optical-mass tension resolution)."
        ),
        "observable_type": "Pdot_b_exc",
        "unit": "s s^-1",
        "bvp_star_key": "J0348_NS",
        "m_p_Msun": 2.01,
        "m_c_Msun": 0.172,
        "R_c_km": 0.065 * R_SUN_KM,
        "Pb_days": 0.102424061371,
        "e": 4.7e-6,
        "mass_provenance": "INDEPENDENT_OPTICAL_SPECTROSCOPY_AND_MASS_RATIO",
        "obs_value": 0.0,                # Centered zero-offset sensitivity benchmark (explicitly NOT real obs!)
        "sigma_obs": 7.0e-15,
        "sigma_GR_opt": 7.8e-15,
        "sigma_kin_VLBI": 0.5e-15,
        "sigma_astro": math.hypot(7.8e-15, 0.5e-15),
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
        "obs_value": (0.999963 - 1.0) * (-1.24778e-12),  # +4.617e-17 s/s = +0.0462 fs/s
        "sigma_obs": 0.000051 * 1.24778e-12,             # 0.06364 fs/s
        "sigma_GR_opt": 0.0,
        "sigma_kin_VLBI": 0.000037 * 1.24778e-12,        # 0.04617 fs/s
        "sigma_astro": 0.000037 * 1.24778e-12,
        "provenance_NS": "DERIVED_BVP_25460122",
    },
    "SOLAR_SYSTEM_PPN": {
        "name": "Solar System Weak-Field PPN (LLR + BepiColombo / Planetary Ephemerides)",
        "short_label": "Solar System PPN (alpha_1)",
        "citation": "Muller et al. (2008), LLR; Will (2014), Living Rev. Relativ. 17, 4; Nordtvedt (1987), ApJ 320, 871",
        "alpha1_obs": -0.7e-4,
        "sigma_alpha1_curr": 1.8e-4,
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

# Three cleanly separated, self-consistent J0348 likelihood/SNR branches (FIX 2)
LIKELIHOOD_BRANCHES = {
    "L_ANT13": {
        "label": "Branch L-Ant13 (Baseline Antoniadis+2013 J0348 in BOTH likelihood & SNR)",
        "j0348_key": "J0348_ANT13",
        "network_channels": ["J0337", "J1738", "J1012", "J0348_ANT13", "J0737", "SOLAR_SYSTEM_PPN"],
        "is_real_observation": True,
    },
    "L_FRESH_OBS": {
        "label": "Branch L-Fresh-Obs (Real Saffer+2025 CHIME + Ant13 opt offset +42.3 +/- 10.49 fs/s in BOTH likelihood & SNR)",
        "j0348_key": "J0348_FRESH_OBS",
        "network_channels": ["J0337", "J1738", "J1012", "J0348_FRESH_OBS", "J0737", "SOLAR_SYSTEM_PPN"],
        "is_real_observation": True,
    },
    "L_FRESH_ZERO_OFFSET": {
        "label": "Branch L-Fresh-ZeroOffset (Sensitivity projection: Saffer+2025+opt sigma 10.49 fs/s centered at 0 offset)",
        "j0348_key": "J0348_FRESH_ZERO_OFFSET",
        "network_channels": ["J0337", "J1738", "J1012", "J0348_FRESH_ZERO_OFFSET", "J0737", "SOLAR_SYSTEM_PPN"],
        "is_real_observation": False,
    },
}

FORBIDDEN_J0348_GR_DERIVED_MASS_RECORD = {
    "name": "PSR J0348+0432 (Saffer+2025 GR-derived mass — FORBIDDEN as independent prior)",
    "citation": "Saffer et al. (2025), ApJL (arXiv:2412.02850)",
    "m_p_Msun": 1.806,
    "m_c_Msun": 0.154,
    "mass_provenance": "GR_DERIVED_FROM_PDOTB_FORBIDDEN",
}

J0337_SCENARIOS = {
    "S0_CURRENT":          {"label": "S0: Current Baseline (2020-2026, Voisin+2020)",               "basis": "LITERATURE_BACKED",   "F_obs": 1.0,   "F_astro": 1.0},
    "S1_EXTENDED_2030":    {"label": "S1: Extended Baseline (~2030, Nancay/FAST/MeerKAT T~12-15yr)", "basis": "PARAMETRIC_SCENARIO", "F_obs": 3.0,   "F_astro": 1.0},
    "S2A_SKA_MID_5X":      {"label": "S2a: Early SKA-Mid / FAST (~2033, 5x timing)",                 "basis": "PARAMETRIC_SCENARIO", "F_obs": 5.0,   "F_astro": 1.0},
    "S2_SKA_MID_10X":      {"label": "S2: SKA1-Mid / ngVLA / FAST Era (~2035, 10x timing)",          "basis": "PARAMETRIC_SCENARIO", "F_obs": 10.0,  "F_astro": 1.0},
    "S2B_SKA_MID_20X":     {"label": "S2b: Mature SKA1-Mid / ngVLA (~2037, 20x timing)",             "basis": "PARAMETRIC_SCENARIO", "F_obs": 20.0,  "F_astro": 1.0},
    "S3A_SKA2_30X":        {"label": "S3a: SKA2 / ngVLA Deep Timing (~2040, 30x timing)",            "basis": "PARAMETRIC_SCENARIO", "F_obs": 30.0,  "F_astro": 1.0},
    "S3B_NEW_TRIPLE_100X": {"label": "S3b: SKA2 / New Bright Triple Pulsar (~2045+, 100x timing)",   "basis": "PARAMETRIC_SCENARIO", "F_obs": 100.0, "F_astro": 1.0},
}

ROADMAP_SCENARIOS = {
    "S0_CURRENT": {
        "short": "S0 (2026)",
        "label": "S0: Current Baseline (2026)",
        "basis": "LITERATURE_BACKED",
        "channels": {
            "J0337": {"F_obs": 1.0, "F_astro": 1.0},
            "J1738": {"F_obs": 1.0, "F_astro": 1.0},
            "J1012": {"F_obs": 1.0, "F_astro": 1.0},
            "J0348": {"F_obs": 1.0, "F_astro": 1.0},
            "J0737": {"F_obs": 1.0, "F_astro": 1.0},
        },
        "sigma_alpha1": 1.8e-4,
    },
    "R1_NEAR_2030": {
        "short": "R1 (~2030)",
        "label": "R1: Near-Term (~2028-2030: Nancay/FAST/CHIME + VLT/Keck opt + VLBA)",
        "basis": "PARAMETRIC_SCENARIO",
        "channels": {
            "J0337": {"F_obs": 3.0, "F_astro": 1.0},
            "J1738": {"F_obs": 3.0, "F_astro": 2.0},
            "J1012": {"F_obs": 2.0, "F_astro": 2.0},
            "J0348": {"F_obs": 3.0, "F_astro": 2.0},
            "J0737": {"F_obs": 2.0, "F_astro": 1.5},
        },
        "sigma_alpha1": 3.0e-5,
    },
    "R2_MID_2035": {
        "short": "R2 (~2035)",
        "label": "R2: Mid-Term (~2032-2035: SKA1-Mid/FAST + ELT-class opt + VLBA/SKA-VLBI)",
        "basis": "PARAMETRIC_SCENARIO",
        "channels": {
            "J0337": {"F_obs": 10.0, "F_astro": 1.0},
            "J1738": {"F_obs": 10.0, "F_astro": 5.0},
            "J1012": {"F_obs": 5.0,  "F_astro": 5.0},
            "J0348": {"F_obs": 10.0, "F_astro": 5.0},
            "J0737": {"F_obs": 5.0,  "F_astro": 3.0},
        },
        "sigma_alpha1": 3.0e-6,
    },
    "R3_LONG_2040": {
        "short": "R3 (~2040)",
        "label": "R3: Long-Term (~2040: SKA2/ngVLA + ELT high-SNR opt + ngVLA-VLBI + mm-LLR)",
        "basis": "PARAMETRIC_SCENARIO",
        "channels": {
            "J0337": {"F_obs": 30.0, "F_astro": 2.0},
            "J1738": {"F_obs": 30.0, "F_astro": 15.0},
            "J1012": {"F_obs": 10.0, "F_astro": 15.0},
            "J0348": {"F_obs": 30.0, "F_astro": 15.0},
            "J0737": {"F_obs": 10.0, "F_astro": 5.0},
        },
        "sigma_alpha1": 1.0e-6,
    },
}

HELDOUT_PROTOCOLS = {
    "P1_PRIMARY": {
        "description": "Calibrate STRICTLY on {J0337, J1738, J1012} (zero J0348/J0737/PPN in calibration chi^2); out-of-sample test on held-out {J0348, J0737, SOLAR_SYSTEM_PPN}.",
        "calibration_channels": ["J0337", "J1738", "J1012"],
        "heldout_channels": ["J0348", "J0737", "SOLAR_SYSTEM_PPN"],
    },
    "P2_REVERSE": {
        "description": "Reverse cross-check: calibrate STRICTLY on {J0337, J0348} (zero J1738/J1012/J0737/PPN in calibration chi^2); out-of-sample test on held-out {J1738, J1012, J0737, SOLAR_SYSTEM_PPN}.",
        "calibration_channels": ["J0337", "J0348"],
        "heldout_channels": ["J1738", "J1012", "J0737", "SOLAR_SYSTEM_PPN"],
    },
}

REACHABLE_C14_BENCHMARKS = [1.824e-6, 1.0e-6, 5.0e-7, 3.0e-7, 1.0e-7]

ZONE_NAMES = {
    "ZONE_I": "Zone I: Undetectable (<3 sigma on calibration)",
    "ZONE_II": "Zone II: GR-Deviation Detected, Generic-EA Ambiguous (cal >= 3 sigma, all held-out < 3 sigma)",
    "ZONE_III": "Zone III: Out-of-Sample EA Consistency Test in the Fixed TAL Realization (c_13=0; Necessary for Fixed Realization, Not Sufficient vs. Generic c_13=0 EA)",
}


def validate_channel_mass_provenance(channel_dict):
    prov = channel_dict.get("mass_provenance", None)
    if prov in FORBIDDEN_MASS_PROVENANCE:
        raise GRDerivedMassCircularityError(
            f"Channel '{channel_dict.get('name', 'unknown')}' uses mass_provenance='{prov}'. "
            "GR-derived masses from Pdot_b MUST NOT enter an orbital-decay gravity test as an independent prior."
        )
    if prov not in ALLOWED_MASS_PROVENANCE:
        raise ProvenanceTagError(
            f"Channel '{channel_dict.get('name', 'unknown')}' has invalid or missing mass_provenance='{prov}'."
        )
    return True


def validate_alpha2_separation(use_isolated_msp_as_weak_field_alpha2=False):
    if use_isolated_msp_as_weak_field_alpha2:
        raise Alpha2ConflationError(
            "FORBIDDEN: Isolated MSP rotational alpha_2_hat (<1.6e-9) MUST NOT be conflated "
            "with weak-field Solar System PPN alpha_2 (<2e-7)."
        )
    return True


def validate_heldout_split(calibration_channels, heldout_channels):
    overlap = set(calibration_channels).intersection(set(heldout_channels))
    if overlap:
        raise HeldOutLeakageError(
            f"Held-out protocol leakage: channels {sorted(overlap)} appear in BOTH calibration and held-out sets."
        )
    return True


def validate_likelihood_snr_consistency(likelihood_j0348_key, snr_j0348_key):
    """FIX 2 / NC-9: Fail-hard guard ensuring identical J0348 dataset/sigma in allowed-region likelihood and SNR."""
    if likelihood_j0348_key != snr_j0348_key:
        raise LikelihoodSNRConsistencyError(
            f"LIKELIHOOD_SNR_CONSISTENCY_ERROR: Allowed-region likelihood uses '{likelihood_j0348_key}' "
            f"while SNR calculation uses '{snr_j0348_key}'. Mixing J0348 datasets/sigmas is forbidden."
        )
    return True


def validate_unit_scaling(val_s_per_s, val_fs_per_s, rtol=1e-12):
    expected = val_fs_per_s * FS_PER_S_TO_S_PER_S
    if not math.isclose(val_s_per_s, expected, rel_tol=rtol, abs_tol=1e-30):
        raise UnitScalingError(
            f"Unit scaling mismatch: {val_s_per_s} s/s != {val_fs_per_s} fs/s * 1e-15."
        )
    return True
