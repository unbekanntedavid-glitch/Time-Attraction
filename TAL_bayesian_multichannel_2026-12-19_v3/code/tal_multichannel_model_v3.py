#!/usr/bin/env python3
"""tal_multichannel_model_v3.py — Unified physical forward model and multi-channel log-likelihoods
for Joint Bayesian Inference of TAL-Einstein-Aether Neutron-Star Observables (v3).

Fixes the two peer-review defects identified in v2 (DOI 10.5281/zenodo.25419554) while
preserving all four v2 corrections (B01-B04):
  V3-1 (Per-EOS 2D & 1D Admixture Accuracy):
       Replaces v2's single-EOS (SLy4-only, unsigned |alpha2hat|) admixture curve with an
       EOS-specific, signed two-component decomposition
           alpha2hat_TAL^(A)(a/b, M, EOS, f) = R_{A,sc}(a/b, M, EOS, f) + R_{A,ae0}(a/b, M, EOS, f)
       built directly from tal_2d_admix_642Hz.json (SLy4, BSk24, DD2 at 642 Hz),
       branch_a_admix_nuclear.json (SLy4, DD2 at f = 0 Hz), and branch_a_o4_nuclear.json
       (all 9 smooth nuclear EOSs), with compactness-based transfer across the remaining 6 EOSs
       (APR, BSk20, BSk21, BSk22, BSk25, BSk26) and empirically calibrated leave-one-out
       (BSk24) error bounds. Eliminates the 8.93% DD2 (a/b = 1000) discrepancy and restores
       the physical sign change and cancellation root at a/b* ~ 1934-1976.

  V3-2 (Component-Level Nuisance Parameters Shifting Cancellation Roots):
       Replaces v2's net multiplicative factor (1 + delta_mod) — which cannot shift any
       cancellation root because 0 * (1 + delta_mod) == 0 — with independent component-level
       fractional nuisance parameters (delta_sc, delta_ae) applied to the separate competing
       scalar-coupled and aether-sector contributions BEFORE summing:
         Branch B: (1 + delta_sc) R_{B,sc} + (1 + delta_ae) R_{B,ae} + alpha2_PPN(c14, c2)
         Branch A: x_rel * [(1 + delta_sc) R_{A,sc} + (1 + delta_ae) R_{A,ae0}]
                   + (1 + delta_ae) R_{B,ae} + alpha2_PPN(c14, c2)
       Both the Branch B root c14* (generic c2) and the Branch A root (a/b)* shift smoothly
       under (delta_sc, delta_ae) marginalization.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import json
import math
import numpy as np
from scipy.interpolate import PchipInterpolator, Akima1DInterpolator
from scipy.optimize import brentq
from shao2013_msp_likelihood import Shao2013MSPLikelihood

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT, "data")
RES_DIR = os.path.join(ROOT, "results")

G_SI = 6.67430e-11
C_SI = 299792458.0
GM_SUN_SI = 1.3271244e20
T_SUN_S = GM_SUN_SI / (C_SI ** 3)  # 4.925490947641267e-6 s
DAY_S = 86400.0
X_B1 = 3.73965680325e-6
Z95 = 1.959963984540054
F_2D_REF_HZ = 642.0

EOS_MODERN_9 = ["SLy4", "APR", "BSk20", "BSk21", "BSk22", "BSk24", "BSk25", "BSk26", "DD2"]
ANCHOR_2D_EOS = ["DD2", "BSk24", "SLy4"]  # ordered by increasing compactness C(1.4 M_sun)


def _piecewise_linear_transfer(x_target, x_nodes, y_nodes):
    """Piecewise linear interpolation/extrapolation across ordered 1D nodes (DD2 < BSk24 < SLy4)."""
    x_nodes = np.asarray(x_nodes, dtype=float)
    y_nodes = np.asarray(y_nodes, dtype=float)
    if x_target <= x_nodes[1]:
        t = (x_target - x_nodes[0]) / (x_nodes[1] - x_nodes[0])
        return (1.0 - t) * y_nodes[0] + t * y_nodes[1]
    else:
        t = (x_target - x_nodes[1]) / (x_nodes[2] - x_nodes[1])
        return (1.0 - t) * y_nodes[1] + t * y_nodes[2]


def _extract_sc_ae_decomposition(ab_arr, a2_arr):
    """Exact asymptotic two-component decomposition of Branch A alpha2hat(a/b):
        alpha2hat(x) = R_sc(x) + C_inf * x / (1 + x)
    Solves for (C_inf, A_tail) from the two largest a/b grid points (3000, 10000) where
    R_sc(x) = A_tail / (1 + x), yielding strictly positive R_sc(x) > 0 for all x >= 0
    and negative pure-aether baseline C_inf < 0.
    """
    ab_arr = np.asarray(ab_arr, dtype=float)
    a2_arr = np.asarray(a2_arr, dtype=float)
    fr = ab_arr / (1.0 + ab_arr)
    M2 = np.array([
        [fr[-2], 1.0 / (1.0 + ab_arr[-2])],
        [fr[-1], 1.0 / (1.0 + ab_arr[-1])],
    ], dtype=float)
    c_inf, a_tail = np.linalg.solve(M2, [a2_arr[-2], a2_arr[-1]])
    r_sc = a2_arr - c_inf * fr
    if not np.all(r_sc > 0.0):
        raise ValueError(f"Non-positive R_sc encountered in decomposition: min={np.min(r_sc)}")
    return float(c_inf), float(a_tail), r_sc


class TALMultiChannelModelV3:
    """Unified physical forward model and multi-channel Bayesian log-likelihoods (v3)."""

    def __init__(self, data_dir=DATA_DIR, res_dir=RES_DIR):
        with open(os.path.join(data_dir, "observational_channels_v2.json"), "r", encoding="utf-8") as f:
            self.obs = json.load(f)
        with open(os.path.join(data_dir, "eos_nuclear_summary.json"), "r", encoding="utf-8") as f:
            self.eos_summary = json.load(f)
        with open(os.path.join(data_dir, "branch_b_route2_nuclear.json"), "r", encoding="utf-8") as f:
            self._r2_raw = json.load(f)
        with open(os.path.join(data_dir, "tal_2d_admix_642Hz.json"), "r", encoding="utf-8") as f:
            self._admix_2d_raw = json.load(f)
        with open(os.path.join(data_dir, "branch_a_admix_nuclear.json"), "r", encoding="utf-8") as f:
            self._admix_o2_raw = json.load(f)
        with open(os.path.join(data_dir, "branch_a_o4_nuclear.json"), "r", encoding="utf-8") as f:
            self._o4_raw = json.load(f)

        self.eos_names = list(EOS_MODERN_9)
        self.n_eos = len(self.eos_names)

        # Authentic Shao et al. (2013) heavy-tailed MSP likelihood evaluator (B02)
        self.shao_like = Shao2013MSPLikelihood(os.path.join(res_dir, "shao2013_likelihood_table.json"))
        ch1 = self.obs["channel_1_isolated_msps_shao2013"]
        self.f_B1937 = float(ch1["pulsars"][0]["spin_freq_Hz"])
        self.f_J1744 = float(ch1["pulsars"][1]["spin_freq_Hz"])
        self.sig_B1937_gauss = ch1["pulsars"][0]["shao2013_eq13_abs_alpha2hat_95cl"] / Z95
        self.sig_J1744_gauss = ch1["pulsars"][1]["shao2013_eq14_abs_alpha2hat_95cl"] / Z95
        self.sig_univ_gauss = ch1["shao2013_eq15_combined_universal_95cl"] / Z95

        # Channel 3: GW170817 + PSR J0740+6620 EOS weights AND uniform weights (B04)
        self.eos_logw_gw = np.array([self.eos_summary[e]["loglike_total_EOS"] for e in self.eos_names], dtype=float)
        self.eos_logw_gw -= np.max(self.eos_logw_gw)
        self.eos_weights_gw = np.exp(self.eos_logw_gw)
        self.eos_weights_gw /= np.sum(self.eos_weights_gw)
        self.eos_logw_gw = np.log(self.eos_weights_gw)

        self.eos_weights_unif = np.full(self.n_eos, 1.0 / self.n_eos, dtype=float)
        self.eos_logw_unif = np.log(self.eos_weights_unif)

        # Compactness at 1.4 M_sun for EOS transfer
        self.C_14 = {e: float(self.eos_summary[e]["masses"]["1.400000"]["C"]) for e in self.eos_names}

        # Dense 801-point mass grid (M in [1.20, 2.00], dM = 0.001 M_sun)
        self._m_min = 1.20
        self._m_inv_step = 1000.0
        m_grid = np.linspace(1.20, 2.00, 801)

        # Branch B Route 2 (kT = 0 slice): separate weak-field alpha2_PPN(c14, c2)
        # from strong-field Einstein-aether slope_AE_sf(M, EOS) (B03)
        self.r2_alpha2_tal = {}
        self.r2_slope_sf = {}
        self.r2_slope_total_c2_1e4 = {}
        self.spline_diff_branch_B = {}
        m_test_18 = np.linspace(1.20, 1.80, 121)

        for eos in self.eos_names:
            rows = sorted([r for r in self._r2_raw if r["eos"] == eos], key=lambda r: r["M_msun"])
            ms = np.array([r["M_msun"] for r in rows], dtype=float)
            a2_0 = np.array([r["alpha2_c14_0"] for r in rows], dtype=float)
            slp_tot = np.array([r["slope_at_c14_star"] for r in rows], dtype=float)
            c14s = np.array([r["c14_star"] for r in rows], dtype=float)
            c2_sl = float(rows[0]["c2_slice"])

            eps = 1e-10
            da2_ppn = np.array([
                (
                    ((c + eps) * ((c + eps) - c2_sl + 2.0 * (c + eps) * c2_sl) / ((2.0 - (c + eps)) * c2_sl))
                    - ((c - eps) * ((c - eps) - c2_sl + 2.0 * (c - eps) * c2_sl) / ((2.0 - (c - eps)) * c2_sl))
                ) / (2.0 * eps)
                for c in c14s
            ], dtype=float)
            slp_sf = slp_tot - da2_ppn

            pchip_a2 = PchipInterpolator(ms, a2_0, extrapolate=True)
            akima_a2 = Akima1DInterpolator(ms, a2_0)
            rel_diff = float(np.max(np.abs(pchip_a2(m_test_18) - akima_a2(m_test_18)) / np.maximum(np.abs(pchip_a2(m_test_18)), 1e-30)))
            self.spline_diff_branch_B[eos] = rel_diff

            self.r2_alpha2_tal[eos] = pchip_a2
            self.r2_slope_sf[eos] = PchipInterpolator(ms, slp_sf, extrapolate=True)
            self.r2_slope_total_c2_1e4[eos] = PchipInterpolator(ms, slp_tot, extrapolate=True)

        self._tbl_a2_tal_B = np.array([self.r2_alpha2_tal[e](m_grid) for e in self.eos_names], dtype=float)
        self._tbl_slope_sf = np.array([self.r2_slope_sf[e](m_grid) for e in self.eos_names], dtype=float)

        # Branch A base tables and O(Omega^4) k4_SI(EOS, M)
        self._setup_branch_a_and_o4(self._o4_raw, m_grid)

        # Binding energy & compactness interpolators for binary pulsar sensitivities (B04)
        self.bind_interp = {}
        self.comp_interp = {}
        for eos in self.eos_names:
            md = self.eos_summary[eos]["masses"]
            ms = sorted(float(k) for k in md.keys())
            bf = [md[f"{m:.6f}"]["binding_frac"] for m in ms]
            cp = [md[f"{m:.6f}"]["C"] for m in ms]
            self.bind_interp[eos] = PchipInterpolator(np.array(ms), np.array(bf), extrapolate=True)
            self.comp_interp[eos] = PchipInterpolator(np.array(ms), np.array(cp), extrapolate=True)

        self._setup_binary_pulsars()
        # V3-1: EOS-specific signed two-component Branch A admixture model (f=0 O2 + f=642 Hz 2D)
        self._setup_branch_a_admix_v3()

        # Explicit, empirically calibrated component-level error budget (V3-1 + V3-2)
        self.error_budget = self._compute_error_budget()

    def _setup_branch_a_and_o4(self, o4_raw, m_grid):
        """Build Branch A mass-scaling s_mass_A(M) and O(Omega^4) k4_SI(EOS, M) across all 9 EOSs."""
        by_eos_m_k4 = {(r["eos"], round(float(r["M"]), 2)): float(r["k4_SI_s2"]) for r in o4_raw}
        by_eos_m_a2 = {(r["eos"], round(float(r["M"]), 2)): float(r["alpha2hat_2"]) for r in o4_raw}
        self.k4_14_si = {e: by_eos_m_k4[(e, 1.40)] for e in self.eos_names}
        self.a2_branchA_14 = {e: by_eos_m_a2[(e, 1.40)] for e in self.eos_names}

        m_cal = np.array([1.20, 1.27, 1.40, 1.80, 2.00], dtype=float)
        r_127 = by_eos_m_k4[("SLy4", 1.27)] / by_eos_m_k4[("SLy4", 1.40)]
        r_180 = by_eos_m_k4[("SLy4", 1.80)] / by_eos_m_k4[("SLy4", 1.40)]
        r_200 = 0.5 * (
            by_eos_m_k4[("BSk24", 2.00)] / by_eos_m_k4[("BSk24", 1.40)]
            + by_eos_m_k4[("DD2", 2.00)] / by_eos_m_k4[("DD2", 1.40)]
        )
        r_120 = r_127 + (r_127 - 1.0) * (1.20 - 1.27) / (1.27 - 1.40)
        s_k4_grid = PchipInterpolator(m_cal, np.array([r_120, r_127, 1.0, r_180, r_200]), extrapolate=True)(m_grid)
        self._tbl_k4_si = np.array([self.k4_14_si[e] * s_k4_grid for e in self.eos_names], dtype=float)

        a_127 = by_eos_m_a2[("SLy4", 1.27)] / by_eos_m_a2[("SLy4", 1.40)]
        a_180 = by_eos_m_a2[("SLy4", 1.80)] / by_eos_m_a2[("SLy4", 1.40)]
        a_200 = 0.5 * (
            by_eos_m_a2[("BSk24", 2.00)] / by_eos_m_a2[("BSk24", 1.40)]
            + by_eos_m_a2[("DD2", 2.00)] / by_eos_m_a2[("DD2", 1.40)]
        )
        a_120 = a_127 + (a_127 - 1.0) * (1.20 - 1.27) / (1.27 - 1.40)
        self._s_mass_A_grid = PchipInterpolator(m_cal, np.array([a_120, a_127, 1.0, a_180, a_200]), extrapolate=True)(m_grid)
        self._tbl_a2_tal_A = np.array([self.a2_branchA_14[e] * self._s_mass_A_grid for e in self.eos_names], dtype=float)

    def _setup_binary_pulsars(self):
        ch2 = self.obs["channel_2_binary_pulsars_dipolar"]["systems"]
        self.binaries = []
        for s in ch2:
            Pb_s = s["P_b_days"] * DAY_S
            e = s["eccentricity"]
            if s["type"] == "NS-WD":
                M1, M2, is_ns2 = s["M_p_Msun"], s["M_c_Msun"], False
            else:
                M1, M2, is_ns2 = s["M_A_Msun"], s["M_B_Msun"], True
            M_tot = M1 + M2
            v_over_c = ((2.0 * math.pi * T_SUN_S * M_tot) / Pb_s) ** (1.0 / 3.0)
            ecc_fac = ((1.0 + 0.5 * e * e) * (1.0 - e * e)) / (
                1.0 + (73.0 / 24.0) * e * e + (37.0 / 96.0) * (e ** 4)
            )
            dbind = np.zeros(self.n_eos, dtype=float)
            for ie, eos in enumerate(self.eos_names):
                b1 = float(self.bind_interp[eos](M1))
                b2 = float(self.bind_interp[eos](M2)) if is_ns2 else 1.5e-4
                dbind[ie] = abs(b1 - b2)
            self.binaries.append({
                "name": s["name"],
                "type": s["type"],
                "v_over_c": v_over_c,
                "ecc_fac": ecc_fac,
                "ratio_obs": s["ratio_int_over_GR"],
                "ratio_sig": s["ratio_sigma"],
                "dbind": dbind,
            })

    def _setup_branch_a_admix_v3(self):
        """Build EOS-specific, signed two-component Branch A admixture interpolators for all 9 EOSs.

        For anchor EOSs (DD2, BSk24, SLy4), exact 2D 642 Hz data from tal_2d_admix_642Hz.json
        and exact f=0 O(2) data from branch_a_admix_nuclear.json (DD2, SLy4) are decomposed into:
            R_A_sc(a/b, M=1.4, EOS, f) > 0   (scalar-coupled kT, kS channel)
            R_A_ae0(a/b, M=1.4, EOS, f) < 0  (residual pure-aether baseline C_inf * fr(a/b))
        For the other 6 EOSs (APR, BSk20, BSk21, BSk22, BSk25, BSk26), dimensionless shapes
        R_sc/R_sc(0) and C_inf/R_sc(0) and spin-shift factors are transferred via compactness C(1.4).
        A dense log10(1 + a/b) table (4001 points on [0, 4.5]) is precomputed for fast MCMC evaluation.
        """
        ab_2d = np.array([r["a_over_b"] for r in self._admix_2d_raw["eos"]["SLy4"]], dtype=float)
        u_2d = np.log10(1.0 + ab_2d)
        self.admix_ab_grid = ab_2d

        # 1. Exact 2D 642 Hz decomposition for anchor EOSs: DD2, BSk24, SLy4
        C_anc = np.array([self.C_14[e] for e in ANCHOR_2D_EOS], dtype=float)
        rsc_2d_anc = {}
        cinf_2d_anc = {}
        gsc_2d_anc = {}
        rinf_2d_anc = {}
        spin0_anc = {}

        for eos in ANCHOR_2D_EOS:
            rows = sorted(self._admix_2d_raw["eos"][eos], key=lambda r: r["a_over_b"])
            a2 = np.array([r["alpha2hat"] for r in rows], dtype=float)
            c_inf, _, r_sc = _extract_sc_ae_decomposition(ab_2d, a2)
            rsc_2d_anc[eos] = r_sc
            cinf_2d_anc[eos] = c_inf
            gsc_2d_anc[eos] = r_sc / r_sc[0]
            rinf_2d_anc[eos] = c_inf / r_sc[0]
            spin0_anc[eos] = r_sc[0] / self.a2_branchA_14[eos]

        # Leave-one-out empirical verification: predict BSk24 from DD2 and SLy4 alone
        w_sly = (C_anc[1] - C_anc[0]) / (C_anc[2] - C_anc[0])
        gsc_bsk_loo = (1.0 - w_sly) * gsc_2d_anc["DD2"] + w_sly * gsc_2d_anc["SLy4"]
        rinf_bsk_loo = (1.0 - w_sly) * rinf_2d_anc["DD2"] + w_sly * rinf_2d_anc["SLy4"]
        spin0_bsk_loo = (1.0 - w_sly) * spin0_anc["DD2"] + w_sly * spin0_anc["SLy4"]
        a2_0_bsk_loo = self.a2_branchA_14["BSk24"] * spin0_bsk_loo
        fr_2d = ab_2d / (1.0 + ab_2d)
        rsc_bsk_loo = a2_0_bsk_loo * gsc_bsk_loo
        cinf_bsk_loo = a2_0_bsk_loo * rinf_bsk_loo
        a2_bsk_loo = rsc_bsk_loo + cinf_bsk_loo * fr_2d
        a2_bsk_true = np.array([r["alpha2hat"] for r in self._admix_2d_raw["eos"]["BSk24"]], dtype=float)
        self.loo_bsk24_rel_errors = {
            f"ab_{int(ab)}": float(abs(a2_bsk_loo[i] - a2_bsk_true[i]) / abs(a2_bsk_true[i]))
            for i, ab in enumerate(ab_2d)
        }
        self.loo_bsk24_rsc_max_err = float(np.max(np.abs(rsc_bsk_loo - rsc_2d_anc["BSk24"]) / np.abs(rsc_2d_anc["BSk24"])))
        self.loo_bsk24_cinf_err = float(abs(cinf_bsk_loo - cinf_2d_anc["BSk24"]) / abs(cinf_2d_anc["BSk24"]))
        self.loo_bsk24_net_max_err = float(np.max(np.abs(a2_bsk_loo - a2_bsk_true) / np.abs(a2_bsk_true)))

        # 2. Exact f = 0 Hz O(2) decomposition for DD2 and SLy4 (from branch_a_admix_nuclear.json)
        #    used to construct exact component-wise spin-shift ratios S_sc_642(a/b, EOS) and S_ae_642(EOS)
        ab_o2_map = {}
        rsc_o2_anc = {}
        cinf_o2_anc = {}
        S_sc_642_anc = {}
        S_ae_642_anc = {}
        for eos in ["DD2", "SLy4"]:
            rows_o2 = sorted([r for r in self._admix_o2_raw if r["eos"] == eos], key=lambda r: r["par"])
            ab_o2 = np.array([0.0] + [float(r["par"]) for r in rows_o2], dtype=float)
            a2_o2 = np.array([self.a2_branchA_14[eos]] + [float(r["alpha2hat_2"]) for r in rows_o2], dtype=float)
            c_inf_o2, _, r_sc_o2 = _extract_sc_ae_decomposition(ab_o2, a2_o2)
            ab_o2_map[eos] = ab_o2
            rsc_o2_anc[eos] = r_sc_o2
            cinf_o2_anc[eos] = c_inf_o2
            # Match indices in ab_2d (ab_o2 is a subset of ab_2d; only ab=30 is missing in ab_o2)
            idx_in_2d = [int(np.where(np.isclose(ab_2d, v))[0][0]) for v in ab_o2]
            ratios_sub = rsc_2d_anc[eos][idx_in_2d] / r_sc_o2
            # Interpolate smoothly onto full u_2d grid via PCHIP
            S_sc_642_anc[eos] = PchipInterpolator(np.log10(1.0 + ab_o2), ratios_sub, extrapolate=True)(u_2d)
            S_ae_642_anc[eos] = cinf_2d_anc[eos] / c_inf_o2

        # Interpolate S_sc_642 and S_ae_642 for BSk24 linearly in C between DD2 and SLy4
        S_sc_642_anc["BSk24"] = (1.0 - w_sly) * S_sc_642_anc["DD2"] + w_sly * S_sc_642_anc["SLy4"]
        # Anchor exact a/b=0 spin ratio for BSk24 from its own 2D & O2 data:
        S_sc_642_anc["BSk24"][0] = spin0_anc["BSk24"]
        S_ae_642_anc["BSk24"] = (1.0 - w_sly) * S_ae_642_anc["DD2"] + w_sly * S_ae_642_anc["SLy4"]

        # 3. Precompute dense u = log10(1 + a/b) lookup tables for ALL 9 EOSs
        #    u in [0.0, 4.5] (a/b in [0, ~31622]), 4501 points (du = 0.001)
        self._u_min = 0.0
        self._u_max = 4.5
        self._u_n = 4501
        self._u_inv_step = (self._u_n - 1) / (self._u_max - self._u_min)
        u_dense = np.linspace(self._u_min, self._u_max, self._u_n)

        # Arrays of shape (n_eos, n_u) for R_sc at f=0 and f=642 Hz, and shape (n_eos,) for C_inf at f=0 and f=642 Hz
        self._tbl_Rsc_0 = np.zeros((self.n_eos, self._u_n), dtype=float)
        self._tbl_Rsc_642 = np.zeros((self.n_eos, self._u_n), dtype=float)
        self._cinf_0 = np.zeros(self.n_eos, dtype=float)
        self._cinf_642 = np.zeros(self.n_eos, dtype=float)

        gsc_nodes = np.array([gsc_2d_anc[e] for e in ANCHOR_2D_EOS], dtype=float)   # (3, 9)
        rinf_nodes = np.array([rinf_2d_anc[e] for e in ANCHOR_2D_EOS], dtype=float) # (3,)
        spin0_nodes = np.array([spin0_anc[e] for e in ANCHOR_2D_EOS], dtype=float)  # (3,)
        Ssc_nodes = np.array([S_sc_642_anc[e] for e in ANCHOR_2D_EOS], dtype=float) # (3, 9)
        Sae_nodes = np.array([S_ae_642_anc[e] for e in ANCHOR_2D_EOS], dtype=float) # (3,)

        for ie, eos in enumerate(self.eos_names):
            if eos in ANCHOR_2D_EOS:
                rsc_642_pts = rsc_2d_anc[eos]
                cinf_642_val = cinf_2d_anc[eos]
                S_sc_pts = S_sc_642_anc[eos]
                S_ae_val = S_ae_642_anc[eos]
            else:
                C_e = self.C_14[eos]
                gsc_e = _piecewise_linear_transfer(C_e, C_anc, gsc_nodes)
                rinf_e = float(_piecewise_linear_transfer(C_e, C_anc, rinf_nodes))
                spin0_e = float(_piecewise_linear_transfer(C_e, C_anc, spin0_nodes))
                S_sc_pts = _piecewise_linear_transfer(C_e, C_anc, Ssc_nodes)
                S_ae_val = float(_piecewise_linear_transfer(C_e, C_anc, Sae_nodes))
                a2_0_642 = self.a2_branchA_14[eos] * spin0_e
                rsc_642_pts = a2_0_642 * gsc_e
                cinf_642_val = a2_0_642 * rinf_e

            rsc_0_pts = rsc_642_pts / S_sc_pts
            cinf_0_val = cinf_642_val / S_ae_val

            # Interpolate strictly positive log10(R_sc) vs u = log10(1 + a/b) via PCHIP
            # For u > u_2d[-1] (a/b > 10000), enforce exact asymptotic 1/(1 + a/b) decay so
            # log10(R_sc(u)) = log10(R_sc(u_last)) - (u - u_last)
            interp_642 = PchipInterpolator(u_2d, np.log10(rsc_642_pts), extrapolate=False)
            interp_0 = PchipInterpolator(u_2d, np.log10(rsc_0_pts), extrapolate=False)

            mask_in = u_dense <= u_2d[-1]
            log_r642 = np.empty_like(u_dense)
            log_r0 = np.empty_like(u_dense)
            log_r642[mask_in] = interp_642(u_dense[mask_in])
            log_r0[mask_in] = interp_0(u_dense[mask_in])
            # Exact 1/(1 + a/b) asymptotic continuation for a/b > 10000
            du_ext = u_dense[~mask_in] - u_2d[-1]
            log_r642[~mask_in] = math.log10(rsc_642_pts[-1]) - du_ext
            log_r0[~mask_in] = math.log10(rsc_0_pts[-1]) - du_ext

            self._tbl_Rsc_642[ie] = 10.0 ** log_r642
            self._tbl_Rsc_0[ie] = 10.0 ** log_r0
            self._cinf_642[ie] = cinf_642_val
            self._cinf_0[ie] = cinf_0_val

    def _compute_error_budget(self):
        """Explicit, empirically calibrated component-level modeling error budget (v3)."""
        max_spline_B = float(max(self.spline_diff_branch_B.values()))
        om1 = 2.0 * math.pi * self.f_B1937
        om2 = 2.0 * math.pi * self.f_J1744
        max_d42_642 = max(abs(self.k4_14_si[e]) * om1 * om1 for e in self.eos_names)
        max_d42_245 = max(abs(self.k4_14_si[e]) * om2 * om2 for e in self.eos_names)
        sig_o4_642 = math.sqrt((max_d42_642 ** 2) ** 2 + (0.15 * max_d42_642) ** 2)
        sig_o4_245 = math.sqrt((max_d42_245 ** 2) ** 2 + (0.15 * max_d42_245) ** 2)

        # Branch B component-level fractional uncertainties (delta_sc, delta_ae):
        # - Scalar TAL component R_{B,sc}: spline + O(4) truncation + 2.0% c2-slice / mass-transfer tolerance
        # - Strong-field AE component R_{B,ae}: spline + O(4) truncation + 2.5% O(c14^2) / c2-slice cross-term
        sig_sc_B = math.sqrt(max_spline_B ** 2 + sig_o4_642 ** 2 + 0.020 ** 2)
        sig_ae_B = math.sqrt(max_spline_B ** 2 + sig_o4_642 ** 2 + 0.025 ** 2)

        # Branch A component-level fractional uncertainties (delta_sc, delta_ae):
        # Grounded empirically in BSk24 leave-one-out compactness transfer + mass/spin scaling tolerances:
        # - Scalar component R_{A,sc}: LOO transfer (~0.68%) + 1.5% mass-scale + 1.0% spin-interp
        # - Aether component R_{A,ae0} + R_{B,ae}: LOO C_inf transfer (~1.63%) + 1.5% mass-scale + 1.5% spin-interp
        sig_sc_A = math.sqrt(self.loo_bsk24_rsc_max_err ** 2 + 0.015 ** 2 + 0.010 ** 2)
        sig_ae_A = math.sqrt(self.loo_bsk24_cinf_err ** 2 + 0.015 ** 2 + 0.015 ** 2)

        return {
            "max_pchip_vs_akima_branch_B_1p2_1p8": max_spline_B,
            "max_o4_shift_642Hz": max_d42_642,
            "max_o4_shift_245Hz": max_d42_245,
            "o4_truncation_and_mass_scale_642Hz": sig_o4_642,
            "o4_truncation_and_mass_scale_245Hz": sig_o4_245,
            "loo_bsk24_Rsc_max_rel_err": self.loo_bsk24_rsc_max_err,
            "loo_bsk24_Cinf_rel_err": self.loo_bsk24_cinf_err,
            "loo_bsk24_net_max_rel_err": self.loo_bsk24_net_max_err,
            "sigma_sc_branch_B": sig_sc_B,
            "sigma_ae_branch_B": sig_ae_B,
            "sigma_sc_branch_A": sig_sc_A,
            "sigma_ae_branch_A": sig_ae_A,
            "effective_root_shift_sigma_branch_A": math.hypot(sig_sc_A, sig_ae_A),
            "strong_field_sensitivity_kappa_s_sigma": 0.20,
        }

    def _interp_mass_tbl(self, tbl, M):
        x = (float(np.clip(M, 1.20, 2.00)) - self._m_min) * self._m_inv_step
        i0 = int(x)
        if i0 >= 800:
            return tbl[:, 800]
        frac = x - i0
        return tbl[:, i0] * (1.0 - frac) + tbl[:, i0 + 1] * frac

    def _interp_mass_1d(self, arr, M):
        x = (float(np.clip(M, 1.20, 2.00)) - self._m_min) * self._m_inv_step
        i0 = int(x)
        if i0 >= 800:
            return float(arr[800])
        frac = x - i0
        return float(arr[i0] * (1.0 - frac) + arr[i0 + 1] * frac)

    def _interp_u_tbl(self, tbl, a_over_b):
        u = math.log10(1.0 + max(float(a_over_b), 0.0))
        if u <= self._u_min:
            return tbl[:, 0]
        if u >= self._u_max:
            # Exact 1/(1 + a/b) scaling beyond u_max
            return tbl[:, -1] * (10.0 ** (self._u_max - u))
        x = (u - self._u_min) * self._u_inv_step
        i0 = int(x)
        if i0 >= self._u_n - 1:
            return tbl[:, -1]
        frac = x - i0
        return tbl[:, i0] * (1.0 - frac) + tbl[:, i0 + 1] * frac

    def ppn_alpha1_alpha2(self, c14, c2_mode="tuned"):
        alpha1 = -4.0 * c14
        if c2_mode == "tuned":
            c2 = c14 / (1.0 - 2.0 * c14)
            alpha2 = 0.0
        else:
            c2 = 1.0e-4
            alpha2 = c14 * (c14 - c2 + 2.0 * c14 * c2) / ((2.0 - c14) * c2)
        return alpha1, alpha2, c2

    def branch_a_components(self, a_over_b, M, f_Hz):
        """Return (R_A_sc, R_A_ae0) arrays of length n_eos at x_rel = 1, c14 = 0."""
        s_m = self._interp_mass_1d(self._s_mass_A_grid, M)
        r_sc_0 = self._interp_u_tbl(self._tbl_Rsc_0, a_over_b)
        r_sc_642 = self._interp_u_tbl(self._tbl_Rsc_642, a_over_b)
        w_f = (float(f_Hz) / F_2D_REF_HZ) ** 2 if f_Hz > 0.0 else 0.0
        r_sc = s_m * (r_sc_0 + w_f * (r_sc_642 - r_sc_0))
        ab_pos = max(float(a_over_b), 0.0)
        fr = ab_pos / (1.0 + ab_pos)
        cinf = self._cinf_0 + w_f * (self._cinf_642 - self._cinf_0)
        r_ae0 = s_m * fr * cinf
        return r_sc, r_ae0

    def unified_alpha2_hat(
        self,
        c14,
        x_rel,
        M,
        f_Hz,
        branch="B",
        c2_mode="tuned",
        a_over_b=0.0,
        delta_sc=0.0,
        delta_ae=0.0,
        nuisance_mode="component_wise_v3",
    ):
        """Unified physical response alpha2_hat(c14, c2, a/b, M, EOS, f) across all 9 EOSs (v3).

        nuisance_mode == 'component_wise_v3' (default):
            Applies separate fractional nuisance parameters (delta_sc, delta_ae) to the
            competing scalar-coupled and aether-sector contributions BEFORE summing,
            so cancellation roots shift genuinely under nuisance marginalization.
        nuisance_mode == 'multiplicative_v2_ablation':
            Applies (1 + delta_sc) multiplicatively to the net sum (reproducing v2's
            structural limitation where 0 * (1 + delta) == 0 leaves roots unshifted).
        """
        slope_sf = self._interp_mass_tbl(self._tbl_slope_sf, M)
        k4_si = self._interp_mass_tbl(self._tbl_k4_si, M)
        _, alpha2_ppn, _ = self.ppn_alpha1_alpha2(c14, c2_mode=c2_mode)

        if f_Hz > 0.0:
            om = 2.0 * math.pi * f_Hz
            o4_fac = 1.0 + k4_si * (om * om)
        else:
            o4_fac = 1.0

        r_ae_c14 = slope_sf * c14 * o4_fac

        if branch == "B":
            a2_tal = self._interp_mass_tbl(self._tbl_a2_tal_B, M)
            r_sc = x_rel * a2_tal * o4_fac
            if nuisance_mode == "component_wise_v3":
                return (1.0 + delta_sc) * r_sc + (1.0 + delta_ae) * r_ae_c14 + alpha2_ppn
            elif nuisance_mode == "multiplicative_v2_ablation":
                return (r_sc + r_ae_c14 + alpha2_ppn) * (1.0 + delta_sc)
            else:
                raise ValueError(f"Unknown nuisance_mode: {nuisance_mode}")
        elif branch == "A":
            r_a_sc, r_a_ae0 = self.branch_a_components(a_over_b, M, f_Hz)
            if nuisance_mode == "component_wise_v3":
                return (
                    x_rel * ((1.0 + delta_sc) * r_a_sc + (1.0 + delta_ae) * r_a_ae0)
                    + (1.0 + delta_ae) * r_ae_c14
                    + alpha2_ppn
                )
            elif nuisance_mode == "multiplicative_v2_ablation":
                return (x_rel * (r_a_sc + r_a_ae0) + r_ae_c14 + alpha2_ppn) * (1.0 + delta_sc)
            else:
                raise ValueError(f"Unknown nuisance_mode: {nuisance_mode}")
        else:
            raise ValueError(f"Unknown branch: {branch}")

    def find_branch_a_cancellation_root(self, eos_name, M=1.4, f_Hz=642.0, delta_sc=0.0, delta_ae=0.0, nuisance_mode="component_wise_v3"):
        """Find exact Branch A cancellation root (a/b)* where alpha2_hat = 0 (at c14 = 0, x_rel = 1)."""
        ie = self.eos_names.index(eos_name)
        def fn(ab):
            return float(self.unified_alpha2_hat(
                0.0, 1.0, M, f_Hz, branch="A", c2_mode="tuned", a_over_b=ab,
                delta_sc=delta_sc, delta_ae=delta_ae, nuisance_mode=nuisance_mode,
            )[ie])
        return float(brentq(fn, 500.0, 5000.0, xtol=1e-9, rtol=1e-12))

    def find_branch_b_cancellation_root(self, eos_name, M=1.4, f_Hz=0.0, x_rel=1.0, delta_sc=0.0, delta_ae=0.0, nuisance_mode="component_wise_v3"):
        """Find exact Branch B generic-c2 cancellation root c14* where alpha2_hat = 0."""
        ie = self.eos_names.index(eos_name)
        def fn(c14):
            return float(self.unified_alpha2_hat(
                c14, x_rel, M, f_Hz, branch="B", c2_mode="generic", a_over_b=0.0,
                delta_sc=delta_sc, delta_ae=delta_ae, nuisance_mode=nuisance_mode,
            )[ie])
        return float(brentq(fn, 1e-10, 1e-5, xtol=1e-16, rtol=1e-12))

    def binary_pulsar_loglike(self, c14, c1, c2_mode="tuned", kappa_s=1.0):
        """Exact Yagi et al. (2014) Eqs. (107), (110), (114), (116), (184) on c_13 = 0 (B04)."""
        if c14 <= 0.0 or c1 < c14 or c14 >= 1.99:
            return np.full(self.n_eos, -1e30)
        w1_sq = c1 / c14
        if w1_sq < 1.0:
            return np.full(self.n_eos, -1e30)
        w1 = math.sqrt(w1_sq)

        alpha1, alpha2, c2 = self.ppn_alpha1_alpha2(c14, c2_mode=c2_mode)
        w0_sq = c2 * (2.0 - c14) / (c14 * (2.0 + 3.0 * c2))
        if w0_sq <= 0.0:
            return np.full(self.n_eos, -1e30)
        w0 = math.sqrt(w0_sq)

        Z = -(alpha1 - 2.0 * alpha2) / (3.0 * c14)
        A1_quad = 1.0 + (3.0 * c14 * ((Z - 1.0) ** 2)) / (2.0 * w0 * (2.0 - c14))
        C_dip = 4.0 / (3.0 * (w0 ** 3) * c14 * (2.0 - c14)) + 4.0 / (3.0 * c14 * (w1 ** 3))
        s_coeff = abs(kappa_s) * abs(alpha1 - (2.0 / 3.0) * alpha2)

        ll = np.zeros(self.n_eos, dtype=float)
        for b in self.binaries:
            ds = s_coeff * b["dbind"]
            dip_ratio = (5.0 / 32.0) * C_dip * (ds ** 2) * b["ecc_fac"] / (b["v_over_c"] ** 2)
            pred_ratio = A1_quad + dip_ratio
            ll += -0.5 * ((pred_ratio - b["ratio_obs"]) / b["ratio_sig"]) ** 2
        return ll

    def ppn_loglike(self, c14, c2_mode="tuned", ppn_mode="solar_only_v2"):
        """Channel 4 weak-field Solar-System PPN log-likelihood on c_13 = 0 (B01)."""
        ppn = self.obs["channel_4_solar_system_ppn_and_gw_speed"]["solar_system_ppn_only"]
        alpha1, alpha2, _ = self.ppn_alpha1_alpha2(c14, c2_mode=c2_mode)
        sig_a1 = ppn["abs_alpha1_llr_95cl"] / Z95
        ll = -0.5 * (alpha1 / sig_a1) ** 2
        if c2_mode != "tuned":
            if ppn_mode == "solar_only_v2":
                sig_a2 = ppn["abs_alpha2_solar_spin_95cl"] / Z95
            elif ppn_mode == "solar_conservative_4e7":
                sig_a2 = ppn["abs_alpha2_solar_spin_conservative_95cl"] / Z95
            elif ppn_mode == "v1_legacy_double_counted":
                sig_a2 = ppn["v1_legacy_double_counted_alpha2_msp_95cl"] / Z95
            else:
                raise ValueError(f"Unknown ppn_mode: {ppn_mode}")
            ll += -0.5 * (alpha2 / sig_a2) ** 2
        return float(ll)

    def msp_loglike(
        self,
        c14,
        x_rel,
        M1=1.4,
        M2=1.4,
        branch="B",
        c2_mode="tuned",
        a_over_b=0.0,
        delta_sc=0.0,
        delta_ae=0.0,
        model_mode="per_object",
        like_kind="shao2013_heavy_tail",
        nuisance_mode="component_wise_v3",
    ):
        """Channel 1 solitary MSP log-likelihood array of length n_eos (B02)."""
        if model_mode == "per_object":
            a2_1 = self.unified_alpha2_hat(
                c14, x_rel, M1, self.f_B1937, branch, c2_mode, a_over_b,
                delta_sc=delta_sc, delta_ae=delta_ae, nuisance_mode=nuisance_mode,
            )
            a2_2 = self.unified_alpha2_hat(
                c14, x_rel, M2, self.f_J1744, branch, c2_mode, a_over_b,
                delta_sc=delta_sc, delta_ae=delta_ae, nuisance_mode=nuisance_mode,
            )
        elif model_mode == "universal_common_data":
            a2_u = self.unified_alpha2_hat(
                c14, x_rel, 1.4, 0.0, branch, c2_mode, a_over_b,
                delta_sc=delta_sc, delta_ae=delta_ae, nuisance_mode=nuisance_mode,
            )
            a2_1 = a2_u
            a2_2 = a2_u
        else:
            raise ValueError(f"Unknown model_mode: {model_mode}")

        if like_kind == "shao2013_heavy_tail":
            ll1 = self.shao_like.loglike("PSR B1937+21", a2_1)
            ll2 = self.shao_like.loglike("PSR J1744-1134", a2_2)
            return ll1 + ll2
        elif like_kind == "gaussian_v1_audit":
            ll1 = -0.5 * (a2_1 / self.sig_B1937_gauss) ** 2 - math.log(math.sqrt(2.0 * math.pi) * self.sig_B1937_gauss)
            ll2 = -0.5 * (a2_2 / self.sig_J1744_gauss) ** 2 - math.log(math.sqrt(2.0 * math.pi) * self.sig_J1744_gauss)
            return ll1 + ll2
        else:
            raise ValueError(f"Unknown like_kind: {like_kind}")

    def marginalize_eos(self, ll_eos, eos_weight_mode="gw170817_j0740", fixed_eos_idx=None):
        if fixed_eos_idx is not None:
            return float(ll_eos[fixed_eos_idx])
        logw = self.eos_logw_gw if eos_weight_mode == "gw170817_j0740" else self.eos_logw_unif
        x = ll_eos + logw
        m = float(np.max(x))
        return m + math.log(float(np.sum(np.exp(x - m))))

    def log_posterior_branch_b(
        self,
        theta,
        model_mode="per_object",
        c2_mode="tuned",
        ppn_mode="solar_only_v2",
        like_kind="shao2013_heavy_tail",
        eos_weight_mode="gw170817_j0740",
        use_ch1=True,
        use_ch2=True,
        use_ch4=True,
        prior_type="log_uniform",
        fixed_eos_idx=None,
        marginalize_kappa_s=True,
        marginalize_nuisance=True,
        nuisance_mode="component_wise_v3",
    ):
        log10_c14, log10_c1, log10_xrel = theta[0], theta[1], theta[2]
        if model_mode == "per_object":
            M1, M2, kappa_s, delta_sc, delta_ae = theta[3], theta[4], theta[5], theta[6], theta[7]
            if not (1.2 <= M1 <= 2.0 and 1.2 <= M2 <= 2.0):
                return -np.inf
        else:
            M1, M2 = 1.4, 1.4
            kappa_s, delta_sc, delta_ae = theta[3], theta[4], theta[5]

        if not (-11.0 <= log10_c14 <= -3.0 and -11.0 <= log10_c1 <= -1.0 and -4.0 <= log10_xrel <= 1.0):
            return -np.inf
        if log10_c1 < log10_c14:
            return -np.inf
        if not (0.5 <= kappa_s <= 1.5):
            return -np.inf

        sig_sc = self.error_budget["sigma_sc_branch_B"]
        sig_ae = self.error_budget["sigma_ae_branch_B"]
        if abs(delta_sc) > 4.0 * sig_sc or abs(delta_ae) > 4.0 * sig_ae:
            return -np.inf

        c14 = 10.0 ** log10_c14
        c1 = 10.0 ** log10_c1
        x_rel = 10.0 ** log10_xrel

        lp = 0.0
        if prior_type == "linear_uniform":
            lp += math.log(10.0) * (log10_c14 + log10_xrel)
        if model_mode == "per_object":
            lp += -0.5 * ((M1 - 1.4) / 0.2) ** 2 - 0.5 * ((M2 - 1.4) / 0.2) ** 2
        if marginalize_kappa_s:
            lp += -0.5 * ((kappa_s - 1.0) / 0.20) ** 2
        if marginalize_nuisance:
            lp += -0.5 * (delta_sc / sig_sc) ** 2 - 0.5 * (delta_ae / sig_ae) ** 2

        ll_eos = np.zeros(self.n_eos, dtype=float)
        if use_ch1:
            ll_eos += self.msp_loglike(
                c14, x_rel, M1=M1, M2=M2, branch="B", c2_mode=c2_mode, a_over_b=0.0,
                delta_sc=(delta_sc if marginalize_nuisance else 0.0),
                delta_ae=(delta_ae if marginalize_nuisance else 0.0),
                model_mode=model_mode, like_kind=like_kind, nuisance_mode=nuisance_mode,
            )
        if use_ch2:
            ll_eos += self.binary_pulsar_loglike(
                c14, c1, c2_mode=c2_mode, kappa_s=(kappa_s if marginalize_kappa_s else 1.0)
            )
        ll = self.marginalize_eos(ll_eos, eos_weight_mode=eos_weight_mode, fixed_eos_idx=fixed_eos_idx)
        if use_ch4:
            ll += self.ppn_loglike(c14, c2_mode=c2_mode, ppn_mode=ppn_mode)
        return lp + ll

    def log_posterior_branch_a(
        self,
        theta,
        model_mode="per_object",
        c2_mode="tuned",
        ppn_mode="solar_only_v2",
        like_kind="shao2013_heavy_tail",
        eos_weight_mode="gw170817_j0740",
        fix_xrel_1=False,
        nuisance_mode="component_wise_v3",
    ):
        if not fix_xrel_1:
            log10_ab, log10_xrel, log10_c14, log10_c1 = theta[0], theta[1], theta[2], theta[3]
            rest = theta[4:]
        else:
            log10_ab, log10_c14, log10_c1 = theta[0], theta[1], theta[2]
            log10_xrel = 0.0
            rest = theta[3:]

        if model_mode == "per_object":
            M1, M2, kappa_s, delta_sc, delta_ae = rest[0], rest[1], rest[2], rest[3], rest[4]
            if not (1.2 <= M1 <= 2.0 and 1.2 <= M2 <= 2.0):
                return -np.inf
        else:
            M1, M2 = 1.4, 1.4
            kappa_s, delta_sc, delta_ae = rest[0], rest[1], rest[2]

        if not (-1.0 <= log10_ab <= 4.0 and -4.0 <= log10_xrel <= 1.0):
            return -np.inf
        if not (-11.0 <= log10_c14 <= -3.0 and -11.0 <= log10_c1 <= -1.0):
            return -np.inf
        if log10_c1 < log10_c14:
            return -np.inf
        if not (0.5 <= kappa_s <= 1.5):
            return -np.inf

        sig_sc = self.error_budget["sigma_sc_branch_A"]
        sig_ae = self.error_budget["sigma_ae_branch_A"]
        if abs(delta_sc) > 4.0 * sig_sc or abs(delta_ae) > 4.0 * sig_ae:
            return -np.inf

        ab = 10.0 ** log10_ab
        x_rel = 10.0 ** log10_xrel
        c14 = 10.0 ** log10_c14
        c1 = 10.0 ** log10_c1

        lp = (
            -0.5 * ((kappa_s - 1.0) / 0.20) ** 2
            - 0.5 * (delta_sc / sig_sc) ** 2
            - 0.5 * (delta_ae / sig_ae) ** 2
        )
        if model_mode == "per_object":
            lp += -0.5 * ((M1 - 1.4) / 0.2) ** 2 - 0.5 * ((M2 - 1.4) / 0.2) ** 2

        ll_eos = self.msp_loglike(
            c14, x_rel, M1=M1, M2=M2, branch="A", c2_mode=c2_mode, a_over_b=ab,
            delta_sc=delta_sc, delta_ae=delta_ae, model_mode=model_mode,
            like_kind=like_kind, nuisance_mode=nuisance_mode,
        )
        ll_eos += self.binary_pulsar_loglike(c14, c1, c2_mode=c2_mode, kappa_s=kappa_s)
        ll = self.marginalize_eos(ll_eos, eos_weight_mode=eos_weight_mode)
        ll += self.ppn_loglike(c14, c2_mode=c2_mode, ppn_mode=ppn_mode)
        return lp + ll

    def run_accuracy_and_root_audits(self, out_dir=RES_DIR):
        """Produce results/response_accuracy_audit_v3.json and
        results/cancellation_root_sensitivity_v3.json.
        """
        os.makedirs(out_dir, exist_ok=True)

        # --- 1. Response Accuracy Audit against ALL bundled 2D & 1D reference tables ---
        audit_2d = {}
        max_err_2d_all = 0.0
        for eos in ANCHOR_2D_EOS:
            ie = self.eos_names.index(eos)
            rows = sorted(self._admix_2d_raw["eos"][eos], key=lambda r: r["a_over_b"])
            pts = []
            for r in rows:
                ab = float(r["a_over_b"])
                ref = float(r["alpha2hat"])
                pred = float(self.unified_alpha2_hat(0.0, 1.0, 1.4, F_2D_REF_HZ, branch="A", c2_mode="tuned", a_over_b=ab)[ie])
                rel = abs(pred - ref) / abs(ref)
                max_err_2d_all = max(max_err_2d_all, rel)
                pts.append({
                    "a_over_b": ab,
                    "ref_2d_642Hz": ref,
                    "v3_pred": pred,
                    "rel_err": rel,
                    "sign_match": bool(np.sign(pred) == np.sign(ref)),
                })
            audit_2d[eos] = {
                "max_rel_err": max(p["rel_err"] for p in pts),
                "all_signs_match": all(p["sign_match"] for p in pts),
                "points": pts,
            }

        # Embedded v2 reference discrepancy on DD2 at a/b=1000 (computed directly from v2 formula: SLy4-only curve + O4 factor)
        dd2_idx = self.eos_names.index("DD2")
        sly_rows = sorted(self._admix_2d_raw["eos"]["SLy4"], key=lambda r: r["a_over_b"])
        sly_ab = np.array([r["a_over_b"] for r in sly_rows], dtype=float)
        sly_abs = np.array([r["abs_alpha2hat"] for r in sly_rows], dtype=float)
        sly_ratio_1000 = float(sly_abs[sly_ab == 1000.0][0] / sly_abs[0])
        om642 = 2.0 * math.pi * F_2D_REF_HZ
        v2_dd2_1000_pred = self.a2_branchA_14["DD2"] * sly_ratio_1000 * (1.0 + self.k4_14_si["DD2"] * om642 * om642)
        dd2_1000_ref = float([r for r in self._admix_2d_raw["eos"]["DD2"] if r["a_over_b"] == 1000.0][0]["alpha2hat"])
        v2_dd2_1000_rel_err = abs(v2_dd2_1000_pred - dd2_1000_ref) / abs(dd2_1000_ref)
        v3_dd2_1000_pred = float(self.unified_alpha2_hat(0.0, 1.0, 1.4, F_2D_REF_HZ, branch="A", c2_mode="tuned", a_over_b=1000.0)[dd2_idx])
        v3_dd2_1000_rel_err = abs(v3_dd2_1000_pred - dd2_1000_ref) / abs(dd2_1000_ref)

        # Audit against 1D f=0 branch_a_admix_nuclear.json (SLy4, DD2)
        audit_1d_admix = {}
        max_err_1d_admix = 0.0
        for eos in ["SLy4", "DD2"]:
            ie = self.eos_names.index(eos)
            rows = sorted([r for r in self._admix_o2_raw if r["eos"] == eos], key=lambda r: r["par"])
            pts = []
            for r in rows:
                ab = float(r["par"])
                ref = float(r["alpha2hat_2"])
                pred = float(self.unified_alpha2_hat(0.0, 1.0, 1.4, 0.0, branch="A", c2_mode="tuned", a_over_b=ab)[ie])
                rel = abs(pred - ref) / abs(ref)
                max_err_1d_admix = max(max_err_1d_admix, rel)
                pts.append({"a_over_b": ab, "ref_o2": ref, "v3_pred": pred, "rel_err": rel})
            audit_1d_admix[eos] = {"max_rel_err": max(p["rel_err"] for p in pts), "points": pts}

        # Audit against branch_a_o4_nuclear.json (all 9 EOSs at M=1.4, a/b=0, f=0)
        audit_1d_o4 = {}
        max_err_1d_o4 = 0.0
        for eos in self.eos_names:
            ie = self.eos_names.index(eos)
            ref = self.a2_branchA_14[eos]
            pred = float(self.unified_alpha2_hat(0.0, 1.0, 1.4, 0.0, branch="A", c2_mode="tuned", a_over_b=0.0)[ie])
            rel = abs(pred - ref) / abs(ref)
            max_err_1d_o4 = max(max_err_1d_o4, rel)
            audit_1d_o4[eos] = {"ref_o2": ref, "v3_pred": pred, "rel_err": rel}

        # Audit against branch_b_route2_nuclear.json (all 9 EOSs across all masses)
        audit_branch_b = {}
        max_err_branch_b = 0.0
        for eos in self.eos_names:
            ie = self.eos_names.index(eos)
            rows = sorted([r for r in self._r2_raw if r["eos"] == eos], key=lambda r: r["M_msun"])
            errs = []
            for r in rows:
                M = float(r["M_msun"])
                if M < 1.20 or M > 2.00:
                    continue
                ref = float(r["alpha2_c14_0"])
                pred = float(self.unified_alpha2_hat(0.0, 1.0, M, 0.0, branch="B", c2_mode="tuned")[ie])
                rel = abs(pred - ref) / abs(ref)
                errs.append(rel)
                max_err_branch_b = max(max_err_branch_b, rel)
            audit_branch_b[eos] = {"max_rel_err": max(errs), "n_masses": len(errs)}

        accuracy_report = {
            "dd2_ab1000_headline_comparison": {
                "ref_2d_642Hz": dd2_1000_ref,
                "v2_pred": v2_dd2_1000_pred,
                "v2_rel_err": v2_dd2_1000_rel_err,
                "v2_quoted_sigma_mod_A": 0.0348,
                "v3_pred": v3_dd2_1000_pred,
                "v3_rel_err": v3_dd2_1000_rel_err,
                "v3_sigma_sc_A": self.error_budget["sigma_sc_branch_A"],
                "v3_sigma_ae_A": self.error_budget["sigma_ae_branch_A"],
            },
            "summary_max_rel_errors": {
                "anchor_2d_642Hz_all_27_points": max_err_2d_all,
                "branch_a_1d_admix_o2_all_14_points": max_err_1d_admix,
                "branch_a_1d_ab0_o2_all_9_eos": max_err_1d_o4,
                "branch_b_route2_all_9_eos": max_err_branch_b,
                "loo_bsk24_transfer_max_rel_err": self.loo_bsk24_net_max_err,
                "loo_bsk24_Rsc_max_rel_err": self.loo_bsk24_rsc_max_err,
                "loo_bsk24_Cinf_rel_err": self.loo_bsk24_cinf_err,
            },
            "loo_bsk24_by_ab": self.loo_bsk24_rel_errors,
            "audit_2d_642Hz": audit_2d,
            "audit_1d_admix_o2": audit_1d_admix,
            "audit_1d_o4_ab0": audit_1d_o4,
            "audit_branch_b_route2": audit_branch_b,
            "error_budget": self.error_budget,
        }
        with open(os.path.join(out_dir, "response_accuracy_audit_v3.json"), "w", encoding="utf-8") as f:
            json.dump(accuracy_report, f, indent=2)

        # --- 2. Cancellation-Root Sensitivity Audit (v2 multiplicative vs v3 component-wise) ---
        rng = np.random.default_rng(20261219)
        n_mc = 2000
        sig_sc_A = self.error_budget["sigma_sc_branch_A"]
        sig_ae_A = self.error_budget["sigma_ae_branch_A"]
        sig_sc_B = self.error_budget["sigma_sc_branch_B"]
        sig_ae_B = self.error_budget["sigma_ae_branch_B"]

        dsc_A = np.clip(rng.normal(0.0, sig_sc_A, n_mc), -4 * sig_sc_A, 4 * sig_sc_A)
        dae_A = np.clip(rng.normal(0.0, sig_ae_A, n_mc), -4 * sig_ae_A, 4 * sig_ae_A)
        dsc_B = np.clip(rng.normal(0.0, sig_sc_B, n_mc), -4 * sig_sc_B, 4 * sig_sc_B)
        dae_B = np.clip(rng.normal(0.0, sig_ae_B, n_mc), -4 * sig_ae_B, 4 * sig_ae_B)

        branch_a_roots = {}
        for eos in ["SLy4", "BSk24", "DD2", "APR"]:
            r0_642 = self.find_branch_a_cancellation_root(eos, M=1.4, f_Hz=642.0)
            r0_0 = self.find_branch_a_cancellation_root(eos, M=1.4, f_Hz=0.0)
            # v2 multiplicative ablation at +/- 2 sigma: MUST be identically zero shift!
            r_v2_plus = self.find_branch_a_cancellation_root(
                eos, M=1.4, f_Hz=642.0, delta_sc=+2 * sig_sc_A, nuisance_mode="multiplicative_v2_ablation"
            )
            r_v2_minus = self.find_branch_a_cancellation_root(
                eos, M=1.4, f_Hz=642.0, delta_sc=-2 * sig_sc_A, nuisance_mode="multiplicative_v2_ablation"
            )
            # v3 component-wise Monte Carlo root distribution
            roots_v3 = np.array([
                self.find_branch_a_cancellation_root(eos, M=1.4, f_Hz=642.0, delta_sc=float(dsc_A[i]), delta_ae=float(dae_A[i]))
                for i in range(n_mc)
            ])
            qs = np.quantile(roots_v3, [0.025, 0.16, 0.50, 0.84, 0.975])
            branch_a_roots[eos] = {
                "ab_root_nominal_642Hz": r0_642,
                "ab_root_nominal_0Hz": r0_0,
                "spin_root_shift_pct": (r0_642 / r0_0 - 1.0) * 100.0,
                "v2_multiplicative_max_abs_shift": max(abs(r_v2_plus - r0_642), abs(r_v2_minus - r0_642)),
                "v3_component_wise_mean": float(np.mean(roots_v3)),
                "v3_component_wise_std": float(np.std(roots_v3, ddof=1)),
                "v3_component_wise_rel_std_pct": float(np.std(roots_v3, ddof=1) / r0_642 * 100.0),
                "v3_q025": float(qs[0]),
                "v3_q16": float(qs[1]),
                "v3_median": float(qs[2]),
                "v3_q84": float(qs[3]),
                "v3_q975": float(qs[4]),
            }

        branch_b_roots = {}
        for eos in ["SLy4", "BSk24", "DD2", "APR"]:
            c0 = self.find_branch_b_cancellation_root(eos, M=1.4, f_Hz=0.0, x_rel=1.0)
            c_v2_plus = self.find_branch_b_cancellation_root(
                eos, M=1.4, f_Hz=0.0, x_rel=1.0, delta_sc=+2 * sig_sc_B, nuisance_mode="multiplicative_v2_ablation"
            )
            c_v2_minus = self.find_branch_b_cancellation_root(
                eos, M=1.4, f_Hz=0.0, x_rel=1.0, delta_sc=-2 * sig_sc_B, nuisance_mode="multiplicative_v2_ablation"
            )
            roots_v3 = np.array([
                self.find_branch_b_cancellation_root(eos, M=1.4, f_Hz=0.0, x_rel=1.0, delta_sc=float(dsc_B[i]), delta_ae=float(dae_B[i]))
                for i in range(n_mc)
            ])
            qs = np.quantile(roots_v3, [0.025, 0.16, 0.50, 0.84, 0.975])
            branch_b_roots[eos] = {
                "c14_root_nominal_generic_c2": c0,
                "v2_multiplicative_max_abs_shift": max(abs(c_v2_plus - c0), abs(c_v2_minus - c0)),
                "v3_component_wise_mean": float(np.mean(roots_v3)),
                "v3_component_wise_std": float(np.std(roots_v3, ddof=1)),
                "v3_component_wise_rel_std_pct": float(np.std(roots_v3, ddof=1) / c0 * 100.0),
                "v3_q025": float(qs[0]),
                "v3_q16": float(qs[1]),
                "v3_median": float(qs[2]),
                "v3_q84": float(qs[3]),
                "v3_q975": float(qs[4]),
            }

        root_report = {
            "n_mc_draws": n_mc,
            "branch_a_admix_cancellation_roots": branch_a_roots,
            "branch_b_generic_c2_cancellation_roots": branch_b_roots,
        }
        with open(os.path.join(out_dir, "cancellation_root_sensitivity_v3.json"), "w", encoding="utf-8") as f:
            json.dump(root_report, f, indent=2)

        return accuracy_report, root_report


if __name__ == "__main__":
    m = TALMultiChannelModelV3()
    acc, roots = m.run_accuracy_and_root_audits()
    print("=== V3 ACCURACY AUDIT SUMMARY ===")
    print(json.dumps(acc["dd2_ab1000_headline_comparison"], indent=2))
    print(json.dumps(acc["summary_max_rel_errors"], indent=2))
    print("=== V3 CANCELLATION-ROOT SENSITIVITY ===")
    for br in ["branch_a_admix_cancellation_roots", "branch_b_generic_c2_cancellation_roots"]:
        print(f"--- {br} ---")
        for eos, v in roots[br].items():
            if "ab_root_nominal_642Hz" in v:
                print(f"  {eos:6s}: a/b*={v['ab_root_nominal_642Hz']:.2f} (f=0: {v['ab_root_nominal_0Hz']:.2f}), v2_shift={v['v2_multiplicative_max_abs_shift']:.2e}, v3_std={v['v3_component_wise_std']:.2f} ({v['v3_component_wise_rel_std_pct']:.2f}%)")
            else:
                print(f"  {eos:6s}: c14*={v['c14_root_nominal_generic_c2']:.4e}, v2_shift={v['v2_multiplicative_max_abs_shift']:.2e}, v3_std={v['v3_component_wise_std']:.3e} ({v['v3_component_wise_rel_std_pct']:.2f}%)")
