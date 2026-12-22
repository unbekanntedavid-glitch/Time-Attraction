#!/usr/bin/env python3
"""common_physics.py — Shared constants, exact c_13=0 Einstein-Aether symbolic proofs,
official detector ASD loaders, 4-EOS nuclear TOV interface, clean multi-channel likelihood,
and programmatic 4-gate decision logic for the TAL signal search.

Strict conventions:
  - Geometric units G = c = 1 where noted; SI units explicit otherwise.
  - Uniform weights across the 4 nuclear EOSs (SLy4, BSk24, DD2, APR) as primary.
  - Saffer et al. (2025) GR-derived J0348+0432 mass is strictly excluded as an independent
    prior for orbital-decay tests; clean 4-pulsar baseline = J0337 + J1738 + J1012 + J0737.
  - Official bundled detector ASD curves (aLIGO A+ LIGO-T1800042-v5, ET-D, CE2 40 km
    LIGO-P1600143) plus analytic LISA SciRDv1 / Robson-Cornish-Liu (2019) PSD.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""

import json
import math
import os
import sys
import numpy as np
import sympy as sp
from scipy.interpolate import interp1d

# =============================================================================
# PATHS TO BUNDLED PACKAGE ASSETS (STRICTLY RELATIVE)
# =============================================================================
from pathlib import Path
CODE_DIR = Path(__file__).resolve().parent
PKG_ROOT = CODE_DIR.parent
PSD_DIR = str(PKG_ROOT / "data" / "asd")
BVP_JSON_PATH = str(PKG_ROOT / "data" / "step1_general_alpha2_bvp.json")

if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

# =============================================================================
# EXACT CODATA / IAU PHYSICAL CONSTANTS
# =============================================================================
G_SI = 6.67430e-11                     # m^3 kg^-1 s^-2
C_SI = 299792458.0                     # m s^-1
HBAR_SI = 1.054571817e-34              # J s
EV_J = 1.602176634e-19                 # J / eV
HBAR_C_EV_M = HBAR_SI * C_SI / EV_J    # 1.973269804e-7 eV m
HBAR_C_EV_KM = HBAR_C_EV_M * 1e-3      # 1.973269804e-10 eV km
M_SUN_SI = 1.988409870698051e30        # kg
GM_SUN_SI = 1.3271244e20               # m^3 s^-2 (IAU 2015)
T_SUN_S = GM_SUN_SI / C_SI**3          # 4.9254909476412675e-6 s
M_SUN_KM = GM_SUN_SI / C_SI**2 / 1e3   # 1.476625038050125 km
AU_KM = 1.495978707e8                  # km (exact IAU 2012)
MPC_M = 3.0856775814913673e22          # m
MPC_S = MPC_M / C_SI                   # s
DAY_S = 86400.0
YEAR_S = 365.25 * DAY_S
H0_SI = 67.4e3 / MPC_M                 # s^-1 (Planck 2018 H0 = 67.4 km/s/Mpc)
H0_PER_YR = H0_SI * YEAR_S             # ~6.893e-11 yr^-1

DCHI2_1D_90 = 2.705543454095404
DCHI2_1D_95 = 3.841458820694124
DCHI2_2D_90 = 4.605170185988092
DCHI2_2D_95 = 5.991464547107979
Z90_ONE_SIDED = 1.2815515655446004
Z95_TWO_SIDED = 1.959963984540054

EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]

# =============================================================================
# VERIFIED EMPIRICAL BOUNDS (EXACT PUBLISHED VALUES)
# =============================================================================
EMPIRICAL_BOUNDS = {
    "cassini_gamma_m1": {
        "mean": 2.1e-5, "sigma": 2.3e-5, "r_km": AU_KM,
        "ref": "Bertotti, Iess & Tortora (2003), Nature 425, 374",
    },
    "llr_gdot_over_g_per_yr": {
        "mean": 7.1e-14, "sigma": 7.6e-14,
        "ref": "Hofmann & Mueller (2018), CQG 35, 035015",
    },
    "alpha1_preferred_frame": {
        "mean": -0.4e-5, "sigma": 3.7e-5,
        "ref": "Shao & Wex (2012), CQG 29, 215018 (J1738+0333)",
    },
    "shao2013_alpha2_hat": {
        "abs_95cl": 1.6e-9, "sigma_equiv": 1.6e-9 / Z95_TWO_SIDED,
        "ref": "Shao et al. (2013), PRL 110, 161101 (isolated MSPs)",
    },
    "bbn_gcosmo_over_gn_m1": {
        "mean": 0.0, "sigma": 0.05,  # 95% CL ~ 0.10
        "ref": "Carroll & Lim (2004), PRD 70, 123525; Alvey et al. (2020), EPJC 80, 148",
    },
    "j0337_sep_delta": {
        "mean": 0.5e-6, "sigma": 1.8e-6 / Z95_TWO_SIDED,  # 9.1838e-7
        "m_ns_msun": 1.4378, "a_in_km": 6.0e5, "a_out_km": 1.24e8,
        "pb_in_s": 1.629401788 * DAY_S,
        "ref": "Voisin et al. (2020), A&A 638, A24",
    },
    "j1738_pdot_exc_fs": {
        "mean": 2.0, "sigma": 3.7,  # fs/s (1e-15 s/s)
        "m_ns_msun": 1.46, "m_wd_msun": 0.181,
        "pb_s": 0.3547907398724 * DAY_S,
        "ref": "Freire et al. (2012), MNRAS 423, 3328",
    },
    "j1012_pdot_exc_fs": {
        "mean": -0.7, "sigma_obs": 4.0, "sigma_astro": 4.6054,
        "sigma": math.hypot(4.0, 4.6054),  # 6.1000 fs/s
        "m_ns_msun": 1.72, "m_wd_msun": 0.165,
        "pb_s": 0.60467271355 * DAY_S,
        "ref": "Ding et al. (2020), ApJ 896, 85",
    },
    "j0737_pdot_ratio_m1": {
        "mean": -3.7e-5, "sigma": 6.3e-5,
        "m_a_msun": 1.338185, "m_b_msun": 1.248868,
        "pb_s": 0.1022515592973 * DAY_S, "ecc": 0.087777023,
        "ref": "Kramer et al. (2021), PRX 11, 041050",
    },
    "gw170817_cT_m1": {
        "abs_bound": 1e-15,
        "ref": "Abbott et al. (2017), ApJL 848, L13 (GW170817/GRB170817A)",
    },
    "gw230529_dipole": {
        "m1_msun": 3.6, "m2_msun": 1.4, "chi1": 0.10, "dL_Mpc": 201.0,
        "delta_phi_m2_90cl": 8.0e-3,  # Gao et al. (2024) / Sanger et al. (2024) -1PN bound
        "ref": "Abac et al. (2024), ApJL 970, L34; Sanger et al. (2024), arXiv:2406.03568",
    },
    "gw170817_dipole": {
        "m1_msun": 1.46, "m2_msun": 1.27, "dL_Mpc": 40.0,
        "delta_phi_m2_90cl": 1.2e-5,  # Abbott et al. (2019), PRL 123, 011102 (-1PN bound)
        "ref": "Abbott et al. (2019), PRL 123, 011102",
    },
}

# =============================================================================
# EXACT c_13 = 0 EINSTEIN-AETHER SPEED <-> COUPLING & PPN PROOFS
# =============================================================================
def ea_couplings_from_speeds(c14: float, s1_sq: float, s0_sq: float) -> dict:
    """Exact Jacobson-Mattingly / Foster-Jacobson mapping on the c_13 = 0 slice."""
    if not (0.0 <= c14 < 2.0):
        raise ValueError(f"c14 must satisfy 0 <= c14 < 2, got {c14}")
    if s1_sq <= 0.0 or s0_sq <= 0.0:
        raise ValueError(f"Squared mode speeds must be positive: s1_sq={s1_sq}, s0_sq={s0_sq}")
    denom_c2 = 2.0 - c14 - 3.0 * c14 * s0_sq
    if denom_c2 <= 0.0:
        raise ValueError(f"c2 denominator non-positive: {denom_c2}")
    c1 = s1_sq * c14
    c3 = -c1
    c4 = c14 - c1
    c2 = 2.0 * c14 * s0_sq / denom_c2
    return {"c1": c1, "c2": c2, "c3": c3, "c4": c4, "c13": c1 + c3, "c14": c1 + c4}


def ea_speeds_and_ppn_from_couplings(c1: float, c2: float, c3: float, c4: float) -> dict:
    """Exact inverse: squared speeds (s2^2, s1^2, s0^2), PPN (alpha1, alpha2), BBN G_cosmo/G_N."""
    c13 = c1 + c3
    c14 = c1 + c4
    c123 = c1 + c2 + c3
    s2_sq = 1.0 / (1.0 - c13)
    s1_sq = (2.0 * c1 - c1 * c1 + c3 * c3) / (2.0 * c14 * (1.0 - c13))
    s0_sq = c123 * (2.0 - c14) / (c14 * (1.0 - c13) * (2.0 + c13 + 3.0 * c2))
    alpha1 = -8.0 * (c3 * c3 + c1 * c4) / (2.0 * c1 - c1 * c1 + c3 * c3)
    alpha2 = 0.5 * alpha1 - (c1 + 2.0 * c3 - c4) * (2.0 * c1 + 3.0 * c2 + c3 + c4) / (c123 * (2.0 - c14))
    g_cosmo_over_gn = (1.0 - 0.5 * c14) / (1.0 + 0.5 * (c13 + 3.0 * c2))
    return {
        "c13": c13, "c14": c14,
        "s2_sq": s2_sq, "s1_sq": s1_sq, "s0_sq": s0_sq,
        "alpha1": alpha1, "alpha2": alpha2,
        "g_cosmo_over_gn": g_cosmo_over_gn,
    }


def verify_ea_symbolic_identities() -> dict:
    """Symbolic SymPy proofs for c_13 = 0 EA: round-trip speeds, PPN alpha1/alpha2, BBN."""
    c14, s1sq, s0sq = sp.symbols("c14 s1sq s0sq", positive=True)
    c1 = s1sq * c14
    c3 = -c1
    c4 = c14 - c1
    c2 = 2 * c14 * s0sq / (2 - c14 - 3 * c14 * s0sq)
    c13 = sp.simplify(c1 + c3)
    c123 = sp.simplify(c1 + c2 + c3)

    s2_rec = sp.simplify(1 / (1 - c13))
    s1_rec = sp.simplify((2 * c1 - c1**2 + c3**2) / (2 * (c1 + c4) * (1 - c13)))
    s0_rec = sp.simplify(c123 * (2 - (c1 + c4)) / ((c1 + c4) * (1 - c13) * (2 + c13 + 3 * c2)))

    alpha1 = sp.simplify(-8 * (c3**2 + c1 * c4) / (2 * c1 - c1**2 + c3**2))
    alpha2 = sp.simplify(
        sp.Rational(1, 2) * alpha1
        - (c1 + 2 * c3 - c4) * (2 * c1 + 3 * c2 + c3 + c4) / (c123 * (2 - (c1 + c4)))
    )
    alpha2_expected = -c14 * (s0sq - 1) / (2 * s0sq)
    g_ratio = sp.simplify((1 - sp.Rational(1, 2) * c14) / (1 + sp.Rational(1, 2) * (c13 + 3 * c2)))

    res = {
        "c13_zero": c13 == 0,
        "s2_sq_eq_1": sp.simplify(s2_rec - 1) == 0,
        "s1_sq_roundtrip": sp.simplify(s1_rec - s1sq) == 0,
        "s0_sq_roundtrip": sp.simplify(s0_rec - s0sq) == 0,
        "alpha1_eq_m4c14": sp.simplify(alpha1 + 4 * c14) == 0,
        "alpha2_formula_exact": sp.simplify(alpha2 - alpha2_expected) == 0,
        "alpha2_vanishes_at_s0sq_1": sp.simplify(alpha2.subs(s0sq, 1)) == 0,
        "alpha1_expr": str(alpha1),
        "alpha2_expr": str(sp.factor(alpha2)),
        "g_cosmo_over_gn_expr": str(sp.factor(g_ratio)),
    }
    res["all_passed"] = all(v for k, v in res.items() if isinstance(v, bool))
    return res


def ea_roundtrip_check(c14: float, s1_sq: float, s0_sq: float) -> float:
    """Numeric speed -> coupling -> speed max relative error."""
    coup = ea_couplings_from_speeds(c14, s1_sq, s0_sq)
    inv = ea_speeds_and_ppn_from_couplings(coup["c1"], coup["c2"], coup["c3"], coup["c4"])
    errs = [
        abs(inv["s2_sq"] - 1.0),
        abs(inv["s1_sq"] - s1_sq) / s1_sq,
        abs(inv["s0_sq"] - s0_sq) / s0_sq,
        abs(inv["c13"]),
        abs(inv["c14"] - c14) / max(c14, 1e-30),
    ]
    return max(errs)


# =============================================================================
# OFFICIAL DETECTOR ASD LOADERS (VERIFIED ASCII TABLES + LISA SciRDv1)
# =============================================================================
def load_ground_asd(detector: str):
    """Load official bundled detector ASD [Hz, 1/sqrt(Hz)] and return (f_min, f_max, psd_fn)."""
    mapping = {
        "aLIGO_Aplus": ("LIGO_T1800042_v5_AplusDesign_asd.txt", 10.0, 2048.0),
        "ET_D": ("ET_D_asd.txt", 3.0, 2048.0),
        "CE2_40km": ("CE_40km_asd.txt", 5.0, 2048.0),
    }
    if detector not in mapping:
        raise ValueError(f"Unknown detector: {detector}")
    fname, f_lo, f_hi = mapping[detector]
    path = os.path.join(PSD_DIR, fname)
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Official ASD table missing: {path}")
    data = np.loadtxt(path)
    freqs = data[:, 0]
    asd = data[:, 1]
    if not (np.all(np.isfinite(freqs)) and np.all(np.isfinite(asd)) and np.all(asd > 0)):
        raise ValueError(f"Non-finite or non-positive entries in {path}")
    log_interp = interp1d(np.log(freqs), np.log(asd**2), kind="linear", bounds_error=False, fill_value="extrapolate")
    def psd_fn(f):
        f_arr = np.asarray(f, dtype=float)
        return np.exp(log_interp(np.log(f_arr)))
    return max(f_lo, float(freqs[0])), min(f_hi, float(freqs[-1])), psd_fn, path


def lisa_scird_psd(f_hz, T_obs_yr: float = 4.0):
    """Official LISA SciRDv1 sky-averaged sensitivity S_n(f) [1/Hz] from
    Robson, Cornish & Liu (2019), CQG 36, 105011 (arXiv:1803.01944), Eqs. (1)-(14)."""
    f = np.asarray(f_hz, dtype=float)
    L = 2.5e9  # m
    f_star = C_SI / (2.0 * math.pi * L)  # 19.09 mHz
    P_oms = (1.5e-11)**2 * (1.0 + (2.0e-3 / f)**4)
    P_acc = (3.0e-15)**2 * (1.0 + (0.4e-3 / f)**2) * (1.0 + (f / 8.0e-3)**4)
    S_inst = (10.0 / (3.0 * L**2)) * (P_oms + 4.0 * P_acc / (2.0 * math.pi * f)**4) * (1.0 + 0.6 * (f / f_star)**2)
    # 4-year Galactic confusion noise (Table 1 of Robson, Cornish & Liu 2019)
    alpha, beta, kappa, gamma, fk = 0.138, -221.0, 521.0, 1680.0, 0.00113
    S_c = 9.0e-45 * (f**(-7.0 / 3.0)) * np.exp(-(f**alpha) + beta * f * np.sin(kappa * f)) * (1.0 + np.tanh(gamma * (fk - f)))
    return S_inst + S_c


# =============================================================================
# BVP EA SENSITIVITIES LOADER (4 NUCLEAR EOSS, 16-POINT GRID)
# =============================================================================
def load_ea_bvp_data() -> dict:
    with open(BVP_JSON_PATH, "r") as f:
        return json.load(f)


def get_eos_object(name: str):
    """Load nuclear EOS via verified eos_nuclear.py (fail-hard on bad inputs)."""
    import eos_nuclear
    return eos_nuclear.make_nuclear_eos(name)


# =============================================================================
# PROGRAMMATIC 4-GATE DECISION ENGINE
# =============================================================================
def evaluate_4gate_verdict(
    gate1_pass: bool,
    gate2_pass: bool,
    gate3_distinguishable: bool,
    gate4_joint_admissible: bool,
    measurable_snr: float,
    snr_threshold: float,
    open_conditions: list,
    extra_notes: str = "",
) -> dict:
    """Programmatic decision gate: rejected benchmarks can never receive YES or CONDITIONAL_YES."""
    reasons = []
    if not gate1_pass:
        reasons.append("FAIL_GATE1_DYNAMICS")
    if not gate2_pass:
        reasons.append("FAIL_GATE2_CT")
    if not gate3_distinguishable:
        reasons.append("FAIL_GATE3_DEGENERATE_WITH_PURE_EA_OR_ST")
    if not gate4_joint_admissible:
        reasons.append("FAIL_GATE4_JOINT_ADMISSIBILITY")

    if reasons:
        verdict = "NO"
    elif measurable_snr < snr_threshold:
        verdict = "OPEN" if measurable_snr >= 0.5 else "NO"
        reasons.append(f"BELOW_MEASURABILITY_THRESHOLD (SNR={measurable_snr:.2f} < {snr_threshold:.1f})")
    elif len(open_conditions) > 0:
        verdict = "CONDITIONAL_YES"
    else:
        verdict = "YES"

    return {
        "verdict": verdict,
        "gate1_pass": bool(gate1_pass),
        "gate2_pass": bool(gate2_pass),
        "gate3_distinguishable": bool(gate3_distinguishable),
        "gate4_joint_admissible": bool(gate4_joint_admissible),
        "measurable_snr": float(measurable_snr),
        "snr_threshold": float(snr_threshold),
        "open_conditions_count": len(open_conditions),
        "open_conditions": list(open_conditions),
        "failure_reasons": reasons,
        "notes": extra_notes,
    }


if __name__ == "__main__":
    sym = verify_ea_symbolic_identities()
    print("EA symbolic proofs:", json.dumps(sym, indent=2))
    print("Round-trip max err (s1^2=1, s0^2=1, c14=2e-7):", ea_roundtrip_check(2e-7, 1.0, 1.0))
    for det in ["aLIGO_Aplus", "ET_D", "CE2_40km"]:
        flo, fhi, psd, path = load_ground_asd(det)
        print(f"{det}: f=[{flo:.1f}, {fhi:.1f}] Hz, sqrt(Sn(100 Hz)) = {math.sqrt(float(psd(100.0))):.3e}")
    print(f"LISA SciRDv1: sqrt(Sn(3 mHz)) = {math.sqrt(float(lisa_scird_psd(3e-3))):.3e}")
