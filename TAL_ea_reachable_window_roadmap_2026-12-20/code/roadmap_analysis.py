#!/usr/bin/env python3
"""roadmap_analysis.py — Targeted next-generation reachability and out-of-sample luminal-tensor
EA (c_13 = 0) consistency roadmap on the physically reachable window c_14 in [1e-7, 1.824e-6]
(up to 3.198e-6 at s_1^2 = 100).

Enforces all standing methodological rules plus all four corrections relative to 10.5281/zenodo.25461744:
  FIX 1: J1012+5307 error decomposition (Ding+2020: sigma_obs=4.0 fs/s, sigma_astro=4.6054 fs/s).
  FIX 2: Strict likelihood / SNR self-consistency across L-Ant13, L-Fresh-Obs, L-Fresh-ZeroOffset (NC-9).
  FIX 3: Leak-proof calibration-only likelihood from raw channel observables (NC-6b 1000x invariance).
  FIX 4: Honest Zone III scoping (c_13=0 EA consistency / TAL falsification, NOT TAL vs generic c_13=0 EA).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import csv
import hashlib
import json
import math
import os
import sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from eos_nuclear import MSUN_KM
from roadmap_config import (
    BVP_JSON_PATH,
    CHANNELS,
    DCHI2_1D_95_NOMINAL,
    EOS_LIST,
    FS_PER_S_TO_S_PER_S,
    HELDOUT_PROTOCOLS,
    J0337_SCENARIOS,
    LIKELIHOOD_BRANCHES,
    REACHABLE_C14_BENCHMARKS,
    RES_DIR,
    ROADMAP_SCENARIOS,
    S0_SQ_MAX,
    S0_SQ_MIN,
    S1_SQ_MAX,
    S1_SQ_MIN,
    ZONE_NAMES,
    validate_alpha2_separation,
    validate_channel_mass_provenance,
    validate_heldout_split,
    validate_likelihood_snr_consistency,
)
from tal_exceptions import (
    AstrophysicalFloorError,
    ForbiddenExtrapolationError,
    GRLimitMismatchError,
    JointPointMismatchError,
    NonFiniteInputError,
    ScenarioMonotonicityError,
    StabilityDomainError,
)
from unified_tal_model import DAY_S, T_SUN_S, ea_observables_c13_zero_general

os.makedirs(RES_DIR, exist_ok=True)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


class SensitivityBVPTable:
    """Strict-domain interpolator over the verified 25460122 Method-A/B BVP grid."""

    def __init__(self, bvp_json_path=BVP_JSON_PATH):
        with open(bvp_json_path, "r", encoding="utf-8") as f:
            self.data = json.load(f)
        self.s1_vals = np.array([1.0, 2.0, 10.0, 100.0], dtype=float)
        self.s0_vals = np.array([1.0, 2.0, 10.0, 100.0], dtype=float)
        self.log_s1 = np.log10(self.s1_vals)
        self.log_s0 = np.log10(self.s0_vals)
        self.rmax_rel_drift = float(
            self.data["s04_convergence_audit"]["r_max_rel_drift_100_to_200"]
        )
        self._interp_A = {}
        self._interp_B = {}
        self._max_ab_rel = {}
        for eos in EOS_LIST:
            self._interp_A[eos] = {}
            self._interp_B[eos] = {}
            self._max_ab_rel[eos] = {}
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
                self._max_ab_rel[eos][star_key] = float(entry["max_ab_rel_diff"])

    def sigma_over_c14(self, eos, star_key, s1_sq, s0_sq, solver="A"):
        if not (math.isfinite(s1_sq) and math.isfinite(s0_sq)):
            raise NonFiniteInputError(f"Non-finite (s1_sq={s1_sq}, s0_sq={s0_sq}).")
        if eos not in EOS_LIST:
            raise ForbiddenExtrapolationError(f"Unknown EOS '{eos}'; allowed={EOS_LIST}.")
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

    def rel_num_uncertainty(self, eos, star_key):
        return math.hypot(self._max_ab_rel[eos][star_key], self.rmax_rel_drift)


def wd_weak_field_sensitivity(m_msun, R_km, c14, alpha2):
    if c14 == 0.0:
        return 0.0
    C_wd = (m_msun * MSUN_KM) / R_km
    abs_omega_over_m = (6.0 / 7.0) * C_wd
    eta_N = 4.0 * c14 + (2.0 / 3.0) * alpha2
    return float(eta_N * abs_omega_over_m)


def gr_pdot_b(m1_msun, m2_msun, Pb_days, e):
    Pb_s = Pb_days * DAY_S
    f_quad = (1.0 + (73.0 / 24.0) * e**2 + (37.0 / 96.0) * e**4) / ((1.0 - e**2) ** 3.5)
    m_tot = m1_msun + m2_msun
    pref = -(192.0 * math.pi / 5.0) * ((2.0 * math.pi * T_SUN_S / Pb_s) ** (5.0 / 3.0))
    return float(pref * (m1_msun * m2_msun) / (m_tot ** (1.0 / 3.0)) * f_quad)


def yagi2014_exact_pdot_ratio(c14, s1_sq, alpha2, sig_A, sig_B, m_A, m_B, Pb_days, e):
    """Exact Yagi et al. (2014, arXiv:1311.7144v4) Eqs. (110)-(116) on c_13 = 0 for general alpha_2."""
    if not (math.isfinite(c14) and math.isfinite(s1_sq) and math.isfinite(alpha2)):
        raise NonFiniteInputError(f"Non-finite inputs: c14={c14}, s1_sq={s1_sq}, alpha2={alpha2}.")
    if c14 < 0.0:
        raise StabilityDomainError(f"Negative c14={c14} forbidden.")
    if c14 == 0.0:
        if abs(alpha2) > 1e-30:
            raise StabilityDomainError(f"Non-zero alpha2={alpha2} at c14=0 forbidden.")
        return {"ratio_total": 1.0, "excess_ratio": 0.0, "dipole_total": 0.0}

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
    A1_spin2 = 1.0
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

    quad_sens_corr = S_bar * A2 + (S_bar ** 2) * A3
    mono_ecc = (B1 + S_bar * B2 + (S_bar ** 2) * B3) * ecc_mono_over_quad

    dip_s0 = pref_dip * C_dip_s0
    dip_s1 = pref_dip * C_dip_s1
    ratio_total = pref_quad * (A1_spin2 + A1_spin0 + quad_sens_corr + mono_ecc) + dip_s0 + dip_s1

    return {
        "ratio_total": float(ratio_total),
        "excess_ratio": float(ratio_total - 1.0),
        "dipole_total": float(dip_s0 + dip_s1),
    }


def _resolve_channel_key(ch_alias, j0348_key):
    return j0348_key if ch_alias == "J0348" else ch_alias


def evaluate_predictions_at_joint_point(bvp_table, eos, c14, s1_sq, alpha2, j0348_key="J0348_ANT13"):
    """Evaluate exact raw physical predictions at ONE joint point (c_14, s_1^2, alpha_2, EOS)."""
    if not (math.isfinite(c14) and math.isfinite(s1_sq) and math.isfinite(alpha2)):
        raise NonFiniteInputError(f"Non-finite point: c14={c14}, s1_sq={s1_sq}, alpha2={alpha2}.")
    validate_alpha2_separation(use_isolated_msp_as_weak_field_alpha2=False)
    for ck in ("J0337", "J1738", "J1012", j0348_key, "J0737"):
        validate_channel_mass_provenance(CHANNELS[ck])

    if c14 < 0.0:
        raise StabilityDomainError(f"Negative c14={c14} forbidden.")
    if c14 == 0.0:
        if abs(alpha2) > 1e-30:
            raise StabilityDomainError(f"Non-zero alpha2={alpha2} at c14=0 forbidden.")
        return {
            "eos": eos, "c14": 0.0, "s1_sq": float(s1_sq), "s0_sq": 1.0, "alpha2": 0.0,
            "J0337": 0.0, "J1738": 0.0, "J1012": 0.0, "J0348": 0.0, "J0737": 0.0,
            "alpha1": 0.0, "alpha2_ppn": 0.0,
            "s_J0337": 0.0, "s_J1738": 0.0, "s_J1012": 0.0, "s_J0348": 0.0,
        }

    obs = ea_observables_c13_zero_general(c14, s1_sq, alpha2, strict_stability=True)
    s0_sq = obs["s0_sq"]

    # J0337
    sig_0337 = bvp_table.sigma_over_c14(eos, "J0337_NS", s1_sq, s0_sq) * c14
    s_0337 = sig_0337 / (1.0 + sig_0337)
    sig_wd1 = wd_weak_field_sensitivity(CHANNELS["J0337"]["m_1_Msun"], CHANNELS["J0337"]["R_1_km"], c14, alpha2)
    s_wd1 = sig_wd1 / (1.0 + sig_wd1)
    delta_j0337 = -(s_0337 - s_wd1) / (1.0 - s_wd1)

    # NS-WD helper
    def _nswd(ch_key):
        ch = CHANNELS[ch_key]
        sig_ns = bvp_table.sigma_over_c14(eos, ch["bvp_star_key"], s1_sq, s0_sq) * c14
        s_ns = sig_ns / (1.0 + sig_ns)
        sig_wd = wd_weak_field_sensitivity(ch["m_c_Msun"], ch["R_c_km"], c14, alpha2)
        r = yagi2014_exact_pdot_ratio(
            c14, s1_sq, alpha2, sig_ns, sig_wd,
            ch["m_p_Msun"], ch["m_c_Msun"], ch["Pb_days"], ch["e"]
        )
        pdot_gr = gr_pdot_b(ch["m_p_Msun"], ch["m_c_Msun"], ch["Pb_days"], ch["e"])
        return float(pdot_gr * r["excess_ratio"]), float(s_ns)

    pdot_j1738, s_1738 = _nswd("J1738")
    pdot_j1012, s_1012 = _nswd("J1012")
    pdot_j0348, s_0348 = _nswd(j0348_key)

    # J0737 NS-NS
    sig_A = bvp_table.sigma_over_c14(eos, "J0737_A", s1_sq, s0_sq) * c14
    sig_B = bvp_table.sigma_over_c14(eos, "J0737_B", s1_sq, s0_sq) * c14
    r_0737 = yagi2014_exact_pdot_ratio(
        c14, s1_sq, alpha2, sig_A, sig_B,
        CHANNELS["J0737"]["m_A_Msun"], CHANNELS["J0737"]["m_B_Msun"],
        CHANNELS["J0737"]["Pb_days"], CHANNELS["J0737"]["e"],
    )
    pdot_gr_0737 = gr_pdot_b(
        CHANNELS["J0737"]["m_A_Msun"], CHANNELS["J0737"]["m_B_Msun"],
        CHANNELS["J0737"]["Pb_days"], CHANNELS["J0737"]["e"],
    )
    pdot_j0737 = float(pdot_gr_0737 * r_0737["excess_ratio"])

    return {
        "eos": eos, "c14": float(c14), "s1_sq": float(s1_sq), "s0_sq": float(s0_sq), "alpha2": float(alpha2),
        "J0337": float(delta_j0337),
        "J1738": pdot_j1738,
        "J1012": pdot_j1012,
        "J0348": pdot_j0348,
        "J0737": pdot_j0737,
        "alpha1": float(obs["alpha1"]),
        "alpha2_ppn": float(obs["alpha2"]),
        "s_J0337": float(s_0337), "s_J1738": s_1738, "s_J1012": s_1012, "s_J0348": s_0348,
    }


def channel_sigma_tot(bvp_table, eos, ch_alias, j0348_key, pred_val, F_obs=1.0, F_astro=1.0, channel_overrides=None):
    """Separated error budget: sigma_tot = sqrt((sigma_obs/F_obs)^2 + (sigma_astro/F_astro)^2 + sigma_num^2)."""
    if not (math.isfinite(F_obs) and math.isfinite(F_astro)):
        raise NonFiniteInputError(f"Non-finite factors F_obs={F_obs}, F_astro={F_astro}.")
    if F_obs <= 0.0 or F_astro <= 0.0:
        raise AstrophysicalFloorError(f"Improvement factors must be > 0; got F_obs={F_obs}, F_astro={F_astro}.")

    ch_key = _resolve_channel_key(ch_alias, j0348_key)
    ch = dict(CHANNELS[ch_key])
    if channel_overrides and ch_alias in channel_overrides:
        ch.update(channel_overrides[ch_alias])
    elif channel_overrides and ch_key in channel_overrides:
        ch.update(channel_overrides[ch_key])

    s_obs = ch["sigma_obs"] / F_obs
    s_astro = ch["sigma_astro"] / F_astro
    if ch_alias == "J0737":
        rel_num = math.hypot(
            bvp_table.rel_num_uncertainty(eos, "J0737_A"),
            bvp_table.rel_num_uncertainty(eos, "J0737_B"),
        )
        s_num = 2.0 * rel_num * abs(pred_val)
    else:
        rel_num = bvp_table.rel_num_uncertainty(eos, ch["bvp_star_key"])
        power = 1.0 if ch_alias == "J0337" else 2.0
        s_num = power * rel_num * abs(pred_val)

    s_tot = math.sqrt(s_obs**2 + s_astro**2 + s_num**2)
    if s_tot < s_astro - 1e-30:
        raise AstrophysicalFloorError(f"sigma_tot={s_tot} violated astrophysical floor sigma_astro={s_astro}.")
    return s_obs, s_astro, s_num, s_tot


def compute_calibration_only_likelihood(
    bvp_table, eos, c14, s1_sq, alpha2,
    calibration_channels, j0348_key="J0348_ANT13", channel_overrides=None
):
    """FIX 3: Compute chi^2_cal STRICTLY from raw observables of calibration_channels ONLY.

    NEVER reads any pre-filtered full-network ALLOWED mask and NEVER touches any channel
    outside calibration_channels. Verified by NC-6b (1000x held-out perturbation invariance).
    """
    preds = evaluate_predictions_at_joint_point(bvp_table, eos, c14, s1_sq, alpha2, j0348_key=j0348_key)
    chi2 = 0.0
    per_ch = {}
    for ch_alias in calibration_channels:
        if ch_alias == "SOLAR_SYSTEM_PPN":
            ch = dict(CHANNELS["SOLAR_SYSTEM_PPN"])
            if channel_overrides and "SOLAR_SYSTEM_PPN" in channel_overrides:
                ch.update(channel_overrides["SOLAR_SYSTEM_PPN"])
            c_a1 = ((preds["alpha1"] - ch["alpha1_obs"]) / ch["sigma_alpha1_curr"]) ** 2
            c_a2 = ((preds["alpha2_ppn"] - ch["alpha2_obs"]) / ch["alpha2_1sigma"]) ** 2
            chi2 += c_a1 + c_a2
            per_ch["SOLAR_SYSTEM_PPN"] = float(c_a1 + c_a2)
        else:
            ch_key = _resolve_channel_key(ch_alias, j0348_key)
            ch = dict(CHANNELS[ch_key])
            if channel_overrides and ch_alias in channel_overrides:
                ch.update(channel_overrides[ch_alias])
            elif channel_overrides and ch_key in channel_overrides:
                ch.update(channel_overrides[ch_key])
            _, _, _, s_tot = channel_sigma_tot(
                bvp_table, eos, ch_alias, j0348_key, preds[ch_alias],
                F_obs=1.0, F_astro=1.0, channel_overrides=channel_overrides
            )
            c_k = ((preds[ch_alias] - ch["obs_value"]) / s_tot) ** 2
            chi2 += c_k
            per_ch[ch_alias] = float(c_k)
    return float(chi2), per_ch


def find_95cl_c14_upper_bound(bvp_table, eos, s1_sq, alpha2, channels_for_chi2, j0348_key, channel_overrides=None):
    """Exact 1D 95% CL upper bound (Delta chi^2 = chi^2(c14) - chi^2_min = 3.8415) on c_14 >= 0."""
    # Evaluate chi^2 on a coarse log grid first to locate chi^2_min (handles both GR-minimum and negative-offset cases!)
    c_grid = np.concatenate(([0.0], np.geomspace(1e-9, 5e-5, 60)))
    chi2_vals = []
    for c in c_grid:
        try:
            v, _ = compute_calibration_only_likelihood(
                bvp_table, eos, float(c), s1_sq, alpha2, channels_for_chi2,
                j0348_key=j0348_key, channel_overrides=channel_overrides
            )
        except Exception:
            v = float("inf")
        chi2_vals.append(v)
    chi2_vals = np.array(chi2_vals)
    idx_min = int(np.argmin(chi2_vals))
    chi2_min = float(chi2_vals[idx_min])
    c_at_min = float(c_grid[idx_min])
    chi2_gr = float(chi2_vals[0])

    def _f(c):
        v, _ = compute_calibration_only_likelihood(
            bvp_table, eos, float(c), s1_sq, alpha2, channels_for_chi2,
            j0348_key=j0348_key, channel_overrides=channel_overrides
        )
        return v - chi2_min - DCHI2_1D_95_NOMINAL

    # Find bracket above c_at_min
    lo = c_at_min
    hi = None
    for k in range(idx_min + 1, len(c_grid)):
        if math.isfinite(chi2_vals[k]) and (chi2_vals[k] - chi2_min) >= DCHI2_1D_95_NOMINAL:
            hi = float(c_grid[k])
            lo = float(c_grid[k - 1])
            break
    if hi is None:
        return {"c14_95cl": float("nan"), "chi2_gr": chi2_gr, "chi2_min": chi2_min, "c14_at_min": c_at_min}
    root = float(brentq(_f, lo, hi, xtol=1e-13, rtol=1e-10))
    return {"c14_95cl": root, "chi2_gr": chi2_gr, "chi2_min": chi2_min, "c14_at_min": c_at_min}


def evaluate_scenario_at_joint_point(
    bvp_table, eos, c14, s1_sq, alpha2, scenario_key,
    likelihood_j0348_key, snr_j0348_key
):
    """Evaluate ALL channels at ONE joint point under a roadmap scenario with strict FIX 2 consistency."""
    validate_likelihood_snr_consistency(likelihood_j0348_key, snr_j0348_key)
    scen = ROADMAP_SCENARIOS[scenario_key]
    preds = evaluate_predictions_at_joint_point(bvp_table, eos, c14, s1_sq, alpha2, j0348_key=snr_j0348_key)

    ch_out = {}
    for ch_alias in ("J0337", "J1738", "J1012", "J0348", "J0737"):
        fac = scen["channels"][ch_alias]
        s_obs, s_astro, s_num, s_tot = channel_sigma_tot(
            bvp_table, eos, ch_alias, snr_j0348_key, preds[ch_alias],
            F_obs=fac["F_obs"], F_astro=fac["F_astro"]
        )
        snr = abs(preds[ch_alias]) / s_tot if s_tot > 0 else 0.0
        ch_out[ch_alias] = {
            "pred": float(preds[ch_alias]),
            "abs_pred": float(abs(preds[ch_alias])),
            "sigma_obs": float(s_obs),
            "sigma_astro": float(s_astro),
            "sigma_num": float(s_num),
            "sigma_tot": float(s_tot),
            "snr": float(snr),
        }

    # Weak-field Solar System PPN alpha_1 (|alpha_1| = 4 c_14)
    sig_a1 = scen["sigma_alpha1"]
    snr_a1 = abs(preds["alpha1"]) / sig_a1
    ch_out["SOLAR_SYSTEM_PPN"] = {
        "pred": float(preds["alpha1"]),
        "abs_pred": float(abs(preds["alpha1"])),
        "sigma_tot": float(sig_a1),
        "snr": float(snr_a1),
    }

    snr_joint_4ch = math.sqrt(sum(ch_out[k]["snr"] ** 2 for k in ("J0337", "J1738", "J1012", "J0348")))
    return {
        "eos": eos, "c14": float(c14), "s1_sq": float(s1_sq), "alpha2": float(alpha2),
        "scenario": scenario_key, "j0348_key": snr_j0348_key,
        "channels": ch_out,
        "snr_joint_4ch": float(snr_joint_4ch),
    }


def find_c14_for_target_snr(
    bvp_table, eos, s1_sq, alpha2, scenario_key, j0348_key,
    target_snr, mode="SINGLE", channel_name="J0337", channel_list=None
):
    """Exact root-finding for the minimum c_14 > 0 achieving target_snr (3 or 5) at fixed (eos, s1_sq, alpha2)."""
    def _snr_fn(c):
        ev = evaluate_scenario_at_joint_point(
            bvp_table, eos, float(c), s1_sq, alpha2, scenario_key,
            likelihood_j0348_key=j0348_key, snr_j0348_key=j0348_key
        )
        if mode == "SINGLE":
            return ev["channels"][channel_name]["snr"]
        elif mode == "QUAD_SUM":
            return math.sqrt(sum(ev["channels"][k]["snr"] ** 2 for k in channel_list))
        elif mode == "MAX_ANY":
            return max(ev["channels"][k]["snr"] for k in channel_list)
        else:
            raise ValueError(f"Unknown mode={mode}")

    # Bracket across [1e-10, 5e-4]
    c_grid = np.geomspace(1e-10, 5e-4, 24)
    lo = 0.0
    hi = None
    for c in c_grid:
        try:
            s = _snr_fn(c)
        except Exception:
            break
        if s >= target_snr:
            hi = float(c)
            break
        lo = float(c)
    if hi is None:
        return float("inf")
    return float(brentq(lambda c: _snr_fn(c) - target_snr, lo, hi, xtol=1e-14, rtol=1e-9))


def check_scenario_monotonicity():
    """Verify S0 <= R1 <= R2 <= R3 monotonically on every channel improvement factor and PPN sigma."""
    order = ["S0_CURRENT", "R1_NEAR_2030", "R2_MID_2035", "R3_LONG_2040"]
    for i in range(len(order) - 1):
        a = ROADMAP_SCENARIOS[order[i]]
        b = ROADMAP_SCENARIOS[order[i + 1]]
        for ch in ("J0337", "J1738", "J1012", "J0348", "J0737"):
            if b["channels"][ch]["F_obs"] < a["channels"][ch]["F_obs"]:
                raise ScenarioMonotonicityError(f"{order[i+1]} F_obs < {order[i]} F_obs on {ch}")
            if b["channels"][ch]["F_astro"] < a["channels"][ch]["F_astro"]:
                raise ScenarioMonotonicityError(f"{order[i+1]} F_astro < {order[i]} F_astro on {ch}")
        if b["sigma_alpha1"] > a["sigma_alpha1"]:
            raise ScenarioMonotonicityError(f"{order[i+1]} sigma_alpha1 > {order[i]} sigma_alpha1")
    return True


def run_roadmap_analysis():
    print("=" * 78)
    print("TAL LUMINAL-TENSOR EA (c_13=0) REACHABLE WINDOW & OUT-OF-SAMPLE ROADMAP")
    print("=" * 78)
    check_scenario_monotonicity()
    bvp = SensitivityBVPTable()

    # -------------------------------------------------------------------------
    # STEP 0: Verify exact GR limit = 0
    # -------------------------------------------------------------------------
    gr_ev = evaluate_scenario_at_joint_point(
        bvp, "SLy4", 0.0, 1.0, 0.0, "S0_CURRENT", "J0348_ANT13", "J0348_ANT13"
    )
    if gr_ev["snr_joint_4ch"] != 0.0:
        raise GRLimitMismatchError(f"Non-zero GR limit SNR={gr_ev['snr_joint_4ch']}")

    # -------------------------------------------------------------------------
    # STEP 1 (FIX 2): Self-Consistent Allowed Region Boundaries for ALL 3 J0348 Branches
    # -------------------------------------------------------------------------
    branch_bounds = {}
    for b_key, b_cfg in LIKELIHOOD_BRANCHES.items():
        j_key = b_cfg["j0348_key"]
        ch_list = ["J0337", "J1738", "J1012", "J0348", "J0737", "SOLAR_SYSTEM_PPN"]
        per_eos_s1 = {}
        for eos in EOS_LIST:
            for s1_sq in (1.0, 10.0, 100.0):
                res = find_95cl_c14_upper_bound(bvp, eos, s1_sq, 0.0, ch_list, j0348_key=j_key)
                per_eos_s1[f"{eos}_s1_{int(s1_sq)}"] = res
        branch_bounds[b_key] = {
            "label": b_cfg["label"],
            "j0348_key": j_key,
            "is_real_observation": b_cfg["is_real_observation"],
            "sly4_s1_1_c14_95cl": per_eos_s1["SLy4_s1_1"]["c14_95cl"],
            "apr_s1_100_c14_95cl": per_eos_s1["APR_s1_100"]["c14_95cl"],
            "max_across_eos_s1_1": max(per_eos_s1[f"{e}_s1_1"]["c14_95cl"] for e in EOS_LIST),
            "max_across_eos_s1_100": max(per_eos_s1[f"{e}_s1_100"]["c14_95cl"] for e in EOS_LIST),
            "chi2_gr_sly4_s1_1": per_eos_s1["SLy4_s1_1"]["chi2_gr"],
            "per_eos_s1": per_eos_s1,
        }

    # -------------------------------------------------------------------------
    # STEP 2 (FIX 3): Leak-Proof Calibration-Only Bounds + 1000x Perturbation Invariance (NC-6b)
    # -------------------------------------------------------------------------
    cal_only_audit = {}
    for p_key, p_cfg in HELDOUT_PROTOCOLS.items():
        validate_heldout_split(p_cfg["calibration_channels"], p_cfg["heldout_channels"])
        cal_chs = p_cfg["calibration_channels"]
        ho_chs = p_cfg["heldout_channels"]
        for b_key in ("L_ANT13", "L_FRESH_OBS", "L_FRESH_ZERO_OFFSET"):
            if p_key == "P1_PRIMARY" and b_key != "L_ANT13":
                continue  # P1 calibration {J0337, J1738, J1012} does not depend on J0348!
            j_key = LIKELIHOOD_BRANCHES[b_key]["j0348_key"]
            b_nom = find_95cl_c14_upper_bound(bvp, "SLy4", 1.0, 0.0, cal_chs, j0348_key=j_key)
            # Perturb EVERY held-out channel by 1000x and extreme offset
            overrides = {}
            for hch in ho_chs:
                if hch == "SOLAR_SYSTEM_PPN":
                    overrides["SOLAR_SYSTEM_PPN"] = {"alpha1_obs": 999.0, "sigma_alpha1_curr": 1e-10, "alpha2_1sigma": 1e-12}
                else:
                    rk = _resolve_channel_key(hch, j_key)
                    overrides[hch] = {
                        "obs_value": CHANNELS[rk]["obs_value"] * 1000.0 + 1e-10,
                        "sigma_obs": CHANNELS[rk]["sigma_obs"] * 1000.0,
                        "sigma_astro": CHANNELS[rk]["sigma_astro"] * 1000.0,
                    }
            b_pert = find_95cl_c14_upper_bound(
                bvp, "SLy4", 1.0, 0.0, cal_chs, j0348_key=j_key, channel_overrides=overrides
            )
            diff = abs(b_nom["c14_95cl"] - b_pert["c14_95cl"])
            if diff != 0.0:
                raise RuntimeError(f"NC-6b FAILED: held-out perturbation shifted calibration bound by {diff}!")
            tag = p_key if p_key == "P1_PRIMARY" else f"{p_key}_{b_key}"
            cal_only_audit[tag] = {
                "calibration_channels": cal_chs,
                "heldout_channels": ho_chs,
                "j0348_key": j_key,
                "c14_95cl_sly4_s1_1": b_nom["c14_95cl"],
                "heldout_1000x_perturbation_max_abs_diff": diff,
                "invariance_verified_exact_zero": (diff == 0.0),
            }

    # -------------------------------------------------------------------------
    # STEP 3: PILLAR 1 — J0337+1715 & Future Triple-Pulsar Reach (S0-S3)
    # -------------------------------------------------------------------------
    pillar1_rows = []
    for skey, scfg in J0337_SCENARIOS.items():
        s_obs = CHANNELS["J0337"]["sigma_obs"] / scfg["F_obs"]
        s_astro = CHANNELS["J0337"]["sigma_astro"] / scfg["F_astro"]
        s_tot_nom = math.hypot(s_obs, s_astro)

        c14_3s_s1_1 = {}
        c14_5s_s1_1 = {}
        c14_3s_s1_100 = {}
        for eos in EOS_LIST:
            def _j0337_snr(c, s1):
                p = evaluate_predictions_at_joint_point(bvp, eos, float(c), s1, 0.0)["J0337"]
                s_num = bvp.rel_num_uncertainty(eos, "J0337_NS") * abs(p)
                st = math.sqrt(s_obs**2 + s_astro**2 + s_num**2)
                return abs(p) / st

            c14_3s_s1_1[eos] = float(brentq(lambda c: _j0337_snr(c, 1.0) - 3.0, 1e-10, 1e-3, xtol=1e-14))
            c14_5s_s1_1[eos] = float(brentq(lambda c: _j0337_snr(c, 1.0) - 5.0, 1e-10, 1e-3, xtol=1e-14))
            c14_3s_s1_100[eos] = float(brentq(lambda c: _j0337_snr(c, 100.0) - 3.0, 1e-10, 1e-3, xtol=1e-14))

        # Exact SNRs at Pt A (1.824e-6, s1=1, SLy4) and Pt B (3.198e-6, s1=100, APR) and c14=1e-7 (SLy4, s1=1)
        pA = abs(evaluate_predictions_at_joint_point(bvp, "SLy4", 1.824e-6, 1.0, 0.0)["J0337"])
        pB = abs(evaluate_predictions_at_joint_point(bvp, "APR", 3.198e-6, 100.0, 0.0)["J0337"])
        p1e7 = abs(evaluate_predictions_at_joint_point(bvp, "SLy4", 1.0e-7, 1.0, 0.0)["J0337"])

        pillar1_rows.append({
            "scenario": skey,
            "label": scfg["label"],
            "basis": scfg["basis"],
            "F_obs": scfg["F_obs"],
            "F_astro": scfg["F_astro"],
            "sigma_obs": s_obs,
            "sigma_astro": s_astro,
            "sigma_tot": s_tot_nom,
            "c14_3sigma_SLy4_s1_1": c14_3s_s1_1["SLy4"],
            "c14_3sigma_EOS_min_s1_1": min(c14_3s_s1_1.values()),
            "c14_3sigma_EOS_max_s1_1": max(c14_3s_s1_1.values()),
            "c14_5sigma_SLy4_s1_1": c14_5s_s1_1["SLy4"],
            "c14_3sigma_APR_s1_100": c14_3s_s1_100["APR"],
            "snr_PtA_1p824e6_SLy4": pA / s_tot_nom,
            "snr_PtB_3p198e6_APR_s100": pB / s_tot_nom,
            "snr_1e7_SLy4": p1e7 / s_tot_nom,
        })

    # -------------------------------------------------------------------------
    # STEP 4: PILLAR 2 — Breaking the Astrophysical Systematics Wall in NS-WD Binaries
    # (Using FIX 1 corrected J1012: sigma_obs=4.0, sigma_astro=4.6054 fs/s!)
    # -------------------------------------------------------------------------
    nswd_decomp = {}
    for alias, ck in [("J1738", "J1738"), ("J1012", "J1012"), ("J0348_FRESH", "J0348_FRESH_OBS"), ("J0348_ANT13", "J0348_ANT13")]:
        ch = CHANNELS[ck]
        s_obs = ch["sigma_obs"] / FS_PER_S_TO_S_PER_S
        s_gr = ch["sigma_GR_opt"] / FS_PER_S_TO_S_PER_S
        s_kin = ch["sigma_kin_VLBI"] / FS_PER_S_TO_S_PER_S
        s_ast = ch["sigma_astro"] / FS_PER_S_TO_S_PER_S
        s_tot = math.hypot(s_obs, s_ast)
        nswd_decomp[alias] = {
            "sigma_obs_fs": s_obs,
            "sigma_astro_fs": s_ast,
            "sigma_GR_opt_fs": s_gr,
            "sigma_kin_VLBI_fs": s_kin,
            "sigma_tot_fs": s_tot,
            "var_frac_obs": (s_obs / s_tot) ** 2,
            "var_frac_astro": (s_ast / s_tot) ** 2,
            "astro_var_frac_GR_opt": (s_gr / s_ast) ** 2 if s_ast > 0 else 0.0,
            "astro_var_frac_kin_VLBI": (s_kin / s_ast) ** 2 if s_ast > 0 else 0.0,
        }

    # Exact required (F_obs, F_astro) for J0348 (CHIME+opt), J1738, J1012 across reachable c_14 benchmarks
    pillar2_2d_rows = []
    for c14 in REACHABLE_C14_BENCHMARKS:
        preds = evaluate_predictions_at_joint_point(bvp, "SLy4", c14, 1.0, 0.0, j0348_key="J0348_FRESH_OBS")
        for alias, ck in [("J0348_FRESH", "J0348_FRESH_OBS"), ("J1738", "J1738"), ("J1012", "J1012")]:
            ch = CHANNELS[ck]
            pred_abs = abs(preds["J0348" if alias == "J0348_FRESH" else alias])
            s_obs0 = ch["sigma_obs"]
            s_ast0 = ch["sigma_astro"]
            s_tot0 = math.hypot(s_obs0, s_ast0)
            req_3s = pred_abs / 3.0
            req_5s = pred_abs / 5.0
            # Minimum F_astro (even with infinite timing F_obs -> inf): s_ast0 / F_astro <= req
            F_ast_min_3s = max(1.0, s_ast0 / req_3s)
            F_obs_min_3s = max(1.0, s_obs0 / req_3s)
            # Balanced equal-budget point: s_obs0/F_obs = s_ast0/F_astro = req / sqrt(2)
            F_obs_bal_3s = max(1.0, (math.sqrt(2.0) * s_obs0) / req_3s)
            F_ast_bal_3s = max(1.0, (math.sqrt(2.0) * s_ast0) / req_3s)
            F_ast_min_5s = max(1.0, s_ast0 / req_5s)
            F_obs_bal_5s = max(1.0, (math.sqrt(2.0) * s_obs0) / req_5s)
            F_ast_bal_5s = max(1.0, (math.sqrt(2.0) * s_ast0) / req_5s)

            pillar2_2d_rows.append({
                "c14": c14,
                "channel": alias,
                "abs_pred_fs": pred_abs / FS_PER_S_TO_S_PER_S,
                "sigma_obs0_fs": s_obs0 / FS_PER_S_TO_S_PER_S,
                "sigma_astro0_fs": s_ast0 / FS_PER_S_TO_S_PER_S,
                "sigma_tot0_fs": s_tot0 / FS_PER_S_TO_S_PER_S,
                "sigma_req_3sigma_fs": req_3s / FS_PER_S_TO_S_PER_S,
                "sigma_req_5sigma_fs": req_5s / FS_PER_S_TO_S_PER_S,
                "F_astro_min_3sigma": F_ast_min_3s,
                "F_obs_min_3sigma": F_obs_min_3s,
                "F_obs_balanced_3sigma": F_obs_bal_3s,
                "F_astro_balanced_3sigma": F_ast_bal_3s,
                "F_astro_min_5sigma": F_ast_min_5s,
                "F_obs_balanced_5sigma": F_obs_bal_5s,
                "F_astro_balanced_5sigma": F_ast_bal_5s,
            })

    # Recompute J1012 timing-only floor vs total-budget scaling (FIX 1 check!)
    j1012_timing_only_check = {}
    for f_imp in (1.0, 2.0, 5.0, 10.0, 30.0, 100.0):
        s_obs = CHANNELS["J1012"]["sigma_obs"] / f_imp
        s_ast = CHANNELS["J1012"]["sigma_astro"]
        s_tot_timing_only = math.hypot(s_obs, s_ast)
        s_tot_both = math.hypot(CHANNELS["J1012"]["sigma_obs"], s_ast) / f_imp
        # c14 needed for 3 sigma at SLy4, s1^2=1
        p1e6 = abs(evaluate_predictions_at_joint_point(bvp, "SLy4", 1.0e-6, 1.0, 0.0)["J1012"])
        # Note Pdot_exc scales linearly with c14 to good precision, refine with brentq
        c_to = float(brentq(
            lambda c: abs(evaluate_predictions_at_joint_point(bvp, "SLy4", c, 1.0, 0.0)["J1012"]) / s_tot_timing_only - 3.0,
            1e-9, 1e-3, xtol=1e-13
        ))
        c_both = float(brentq(
            lambda c: abs(evaluate_predictions_at_joint_point(bvp, "SLy4", c, 1.0, 0.0)["J1012"]) / s_tot_both - 3.0,
            1e-9, 1e-3, xtol=1e-13
        ))
        j1012_timing_only_check[f"{int(f_imp)}x"] = {
            "sigma_tot_timing_only_fs": s_tot_timing_only / FS_PER_S_TO_S_PER_S,
            "c14_3sigma_timing_only": c_to,
            "c14_3sigma_both": c_both,
        }

    # Exact roadmap thresholds across S0, R1, R2, R3 for BOTH L-Ant13 and L-Fresh branches
    pillar2_roadmap_rows = []
    for b_key in ("L_ANT13", "L_FRESH_OBS", "L_FRESH_ZERO_OFFSET"):
        j_key = LIKELIHOOD_BRANCHES[b_key]["j0348_key"]
        for skey in ("S0_CURRENT", "R1_NEAR_2030", "R2_MID_2035", "R3_LONG_2040"):
            for s1_sq in (1.0, 100.0):
                eos = "SLy4" if s1_sq == 1.0 else "APR"
                row = {
                    "branch": b_key,
                    "scenario": skey,
                    "eos": eos,
                    "s1_sq": s1_sq,
                    "c14_allowed_95cl": branch_bounds[b_key]["per_eos_s1"][f"{eos}_s1_{int(s1_sq)}"]["c14_95cl"],
                }
                for ch in ("J0337", "J1738", "J1012", "J0348", "J0737", "SOLAR_SYSTEM_PPN"):
                    row[f"c14_3s_{ch}"] = find_c14_for_target_snr(
                        bvp, eos, s1_sq, 0.0, skey, j_key, 3.0, mode="SINGLE", channel_name=ch
                    )
                    row[f"c14_5s_{ch}"] = find_c14_for_target_snr(
                        bvp, eos, s1_sq, 0.0, skey, j_key, 5.0, mode="SINGLE", channel_name=ch
                    )
                row["c14_3s_JOINT_4CH"] = find_c14_for_target_snr(
                    bvp, eos, s1_sq, 0.0, skey, j_key, 3.0, mode="QUAD_SUM",
                    channel_list=["J0337", "J1738", "J1012", "J0348"]
                )
                row["c14_5s_JOINT_4CH"] = find_c14_for_target_snr(
                    bvp, eos, s1_sq, 0.0, skey, j_key, 5.0, mode="QUAD_SUM",
                    channel_list=["J0337", "J1738", "J1012", "J0348"]
                )
                pillar2_roadmap_rows.append(row)

    # -------------------------------------------------------------------------
    # STEP 5: PILLAR 3 — 3-Zone Discovery vs. Out-of-Sample c_13=0 EA Consistency Map
    # (With FIX 3 leak-proof calibration bounds & FIX 4 honest Zone III naming)
    # -------------------------------------------------------------------------
    pillar3_rows = []
    for p_key, p_cfg in HELDOUT_PROTOCOLS.items():
        cal_chs = p_cfg["calibration_channels"]
        ho_chs = p_cfg["heldout_channels"]
        for b_key in ("L_ANT13", "L_FRESH_OBS", "L_FRESH_ZERO_OFFSET"):
            j_key = LIKELIHOOD_BRANCHES[b_key]["j0348_key"]
            for skey in ("S0_CURRENT", "R1_NEAR_2030", "R2_MID_2035", "R3_LONG_2040"):
                for eos in EOS_LIST:
                    for s1_sq in (1.0, 100.0):
                        # Self-consistent allowed ceiling for this branch
                        c_max_allowed = branch_bounds[b_key]["per_eos_s1"][f"{eos}_s1_{int(s1_sq)}"]["c14_95cl"]
                        # Zone I / II boundary: calibration QUAD_SUM >= 3 sigma
                        c_z12_3s = find_c14_for_target_snr(
                            bvp, eos, s1_sq, 0.0, skey, j_key, 3.0, mode="QUAD_SUM", channel_list=cal_chs
                        )
                        c_z12_5s = find_c14_for_target_snr(
                            bvp, eos, s1_sq, 0.0, skey, j_key, 5.0, mode="QUAD_SUM", channel_list=cal_chs
                        )
                        # Held-out trigger: minimum c_14 where ANY held-out channel >= 3 sigma (and 5 sigma)
                        ho_3s_map = {
                            hch: find_c14_for_target_snr(
                                bvp, eos, s1_sq, 0.0, skey, j_key, 3.0, mode="SINGLE", channel_name=hch
                            )
                            for hch in ho_chs
                        }
                        ho_5s_map = {
                            hch: find_c14_for_target_snr(
                                bvp, eos, s1_sq, 0.0, skey, j_key, 5.0, mode="SINGLE", channel_name=hch
                            )
                            for hch in ho_chs
                        }
                        first_ho_3s = min(ho_3s_map, key=ho_3s_map.get)
                        c_ho_min_3s = ho_3s_map[first_ho_3s]
                        c_z23_3s = max(c_z12_3s, c_ho_min_3s)

                        first_ho_5s = min(ho_5s_map, key=ho_5s_map.get)
                        c_z23_5s = max(c_z12_5s, ho_5s_map[first_ho_5s])

                        # Compute log-window fractions inside [1e-7, c_max_allowed]
                        c_lo = 1.0e-7
                        if c_max_allowed > c_lo:
                            log_span = math.log10(c_max_allowed / c_lo)
                            z1_hi = min(max(c_z12_3s, c_lo), c_max_allowed)
                            z2_hi = min(max(c_z23_3s, z1_hi), c_max_allowed)
                            frac_z1 = math.log10(z1_hi / c_lo) / log_span
                            frac_z2 = math.log10(z2_hi / z1_hi) / log_span
                            frac_z3 = math.log10(c_max_allowed / z2_hi) / log_span
                        else:
                            frac_z1 = 1.0
                            frac_z2 = 0.0
                            frac_z3 = 0.0

                        pillar3_rows.append({
                            "protocol": p_key,
                            "branch": b_key,
                            "scenario": skey,
                            "eos": eos,
                            "s1_sq": s1_sq,
                            "c14_allowed_95cl": c_max_allowed,
                            "c14_zone_I_II_3sigma": c_z12_3s,
                            "c14_zone_II_III_3sigma": c_z23_3s,
                            "first_heldout_trigger_3sigma": first_ho_3s,
                            "c14_zone_I_II_5sigma": c_z12_5s,
                            "c14_zone_II_III_5sigma": c_z23_5s,
                            "first_heldout_trigger_5sigma": first_ho_5s,
                            "zone_II_open_in_allowed_3s": bool(c_z12_3s < c_max_allowed),
                            "zone_III_open_in_allowed_3s": bool(c_z23_3s < c_max_allowed),
                            "log_frac_zone_I_3s": frac_z1,
                            "log_frac_zone_II_3s": frac_z2,
                            "log_frac_zone_III_3s": frac_z3,
                        })

    # -------------------------------------------------------------------------
    # STEP 6: Cross-system c_13=0 EA structural consistency ratios (computed live from BVP)
    # -------------------------------------------------------------------------
    ratios_j0348_j1738 = []
    ratios_j1012_j1738 = []
    ratios_sep_j1738 = []
    for eos in EOS_LIST:
        for s1_sq in (1.0, 2.0, 10.0, 100.0):
            p = evaluate_predictions_at_joint_point(bvp, eos, 1.0e-6, s1_sq, 0.0)
            ratios_j0348_j1738.append(abs(p["J0348"]) / abs(p["J1738"]))
            ratios_j1012_j1738.append(abs(p["J1012"]) / abs(p["J1738"]))
            ratios_sep_j1738.append(abs(p["J0337"]) / (abs(p["J1738"]) / FS_PER_S_TO_S_PER_S))

    ea_consistency_ratios = {
        "scope_statement": (
            "EA consistency test in the fixed TAL realization (c_13=0, alpha_2=0 slice). "
            "Violating a ratio band can refute this specific fixed realization under its parameter, EOS, and mass assumptions "
            "(NOT the entire TAL framework); satisfying it does NOT distinguish TAL from generic c_13=0 EA."
        ),
        "J0348_over_J1738": [min(ratios_j0348_j1738), max(ratios_j0348_j1738)],
        "J1012_over_J1738": [min(ratios_j1012_j1738), max(ratios_j1012_j1738)],
        "J0337_Delta_over_J1738_fs": [min(ratios_sep_j1738), max(ratios_sep_j1738)],
        "PPN_alpha1_over_c14": -4.0,
        "GW_speed_cT_minus_1": 0.0,
    }

    # -------------------------------------------------------------------------
    # SAVE CSV & JSON OUTPUTS
    # -------------------------------------------------------------------------
    def _write_csv(path, rows):
        if not rows:
            return
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    _write_csv(os.path.join(RES_DIR, "pillar1_j0337_scenarios.csv"), pillar1_rows)
    _write_csv(os.path.join(RES_DIR, "pillar2_nswd_2d_requirements.csv"), pillar2_2d_rows)
    _write_csv(os.path.join(RES_DIR, "pillar2_roadmap_thresholds.csv"), pillar2_roadmap_rows)
    _write_csv(os.path.join(RES_DIR, "pillar3_three_zone_boundaries.csv"), pillar3_rows)

    summary = {
        "meta": {
            "package": "TAL_ea_reachable_window_roadmap_2026-12-20",
            "author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "license": "CC BY-NC 4.0 International",
            "source_bvp_doi": "10.5281/zenodo.25460122",
            "prior_comparison_doi": "10.5281/zenodo.25461744",
            "bvp_json_sha256": sha256_file(BVP_JSON_PATH),
            "zone_definitions": ZONE_NAMES,
        },
        "erratum_fixes_vs_25461744": {
            "fix_1_j1012_ding2020": "sigma_obs = 4.0 fs/s (was 0.6 fs/s), sigma_astro = sqrt(6.1^2 - 4.0^2) = 4.6054 fs/s (was 6.070 fs/s), sigma_tot = 6.100 fs/s unchanged.",
            "fix_2_likelihood_snr_consistency": "Three cleanly separated self-consistent J0348 branches (L_ANT13, L_FRESH_OBS, L_FRESH_ZERO_OFFSET), guarded by NC-9.",
            "fix_3_leakproof_heldout_calibration": "Dedicated compute_calibration_only_likelihood from raw observables, verified by 1000x held-out perturbation invariance (max_abs_diff == 0.0, NC-6b).",
            "fix_4_honest_c13_zero_ea_scoping": "Zone III renamed to Out-of-Sample Luminal-Tensor EA (c_13=0) Consistency Window (Necessary for TAL, Not Sufficient vs. Generic c_13=0 EA).",
        },
        "gr_limit_verified_zero": True,
        "self_consistent_branch_bounds": branch_bounds,
        "leakproof_calibration_only_audit": cal_only_audit,
        "nswd_error_decomposition": nswd_decomp,
        "j1012_corrected_timing_only_check": j1012_timing_only_check,
        "pillar1_j0337_scenarios": pillar1_rows,
        "pillar2_nswd_2d_requirements": pillar2_2d_rows,
        "pillar2_roadmap_thresholds": pillar2_roadmap_rows,
        "pillar3_three_zone_boundaries_sly4_s1_1": [
            r for r in pillar3_rows if r["eos"] == "SLy4" and r["s1_sq"] == 1.0
        ],
        "ea_consistency_ratios": ea_consistency_ratios,
    }
    with open(os.path.join(RES_DIR, "roadmap_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    # Concise stdout summary
    print("\n--- FIX 2: Self-Consistent 95% CL Allowed Ceilings (SLy4 s1^2=1 | APR s1^2=100) ---")
    for bk, bv in branch_bounds.items():
        print(f"  {bk:20s}: SLy4 s1^2=1 -> c14 <= {bv['sly4_s1_1_c14_95cl']:.3e} | APR s1^2=100 -> c14 <= {bv['apr_s1_100_c14_95cl']:.3e} (chi2_GR={bv['chi2_gr_sly4_s1_1']:.2f})")

    print("\n--- FIX 3: Leak-Proof Calibration-Only Audit (NC-6b 1000x perturbation diff) ---")
    for tk, tv in cal_only_audit.items():
        print(f"  {tk:30s}: c14_95cl={tv['c14_95cl_sly4_s1_1']:.3e}, diff={tv['heldout_1000x_perturbation_max_abs_diff']:.1e}")

    print("\n--- PILLAR 1: J0337+1715 Reach (SLy4 s1^2=1) ---")
    for r in pillar1_rows:
        print(f"  {r['scenario']:20s}: sigma_tot={r['sigma_tot']:.2e} | 3sig c14={r['c14_3sigma_SLy4_s1_1']:.2e} | 5sig c14={r['c14_5sigma_SLy4_s1_1']:.2e} | PtA SNR={r['snr_PtA_1p824e6_SLy4']:.2f}")

    print("\n--- PILLAR 3: 3-Zone Boundaries (P1 Primary, SLy4 s1^2=1, 3-sigma) ---")
    for r in pillar3_rows:
        if r["protocol"] == "P1_PRIMARY" and r["eos"] == "SLy4" and r["s1_sq"] == 1.0:
            print(
                f"  {r['branch']:19s} {r['scenario']:12s}: max={r['c14_allowed_95cl']:.2e} | "
                f"Z1/2={r['c14_zone_I_II_3sigma']:.2e} | Z2/3={r['c14_zone_II_III_3sigma']:.2e} ({r['first_heldout_trigger_3sigma']}) | "
                f"Z3_open={r['zone_III_open_in_allowed_3s']}"
            )
    return summary


if __name__ == "__main__":
    run_roadmap_analysis()
