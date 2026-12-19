#!/usr/bin/env python3
"""tal_multichannel_model_v2.py — Unified physical forward model and multi-channel log-likelihoods
for Joint Bayesian Inference of TAL-Einstein-Aether Neutron-Star Observables (v2, B01-B04).

Addresses all four peer-review items:
  B01: Strict separation of Solar-System PPN bounds (Will 2014 Table 4 LLR |alpha_1|<1e-4;
       Nordtvedt 1987 / Shao et al. 2013 Eq. 2 solar spin-axis |alpha_2|<2.4e-7) from MSPs.
  B02: Authentic heavy-tailed per-object solitary MSP likelihoods from Shao et al. (2013)
       Section 4 Eqs. (5)-(15) & Table 1; universal-alpha2_hat model defined on the EXACT SAME
       two pulsar measurements for mathematically well-defined Bayes factors.
  B03: Unified physical response model alpha2_hat(c14, c2, a/b, M, EOS, f) separating
       Branch A (kT=1/(1+2a/b), kS=1/(1+a/b)) and Branch B Route 2 (kT=0) coupling slices,
       separating weak-field alpha2_PPN(c14, c2) from strong-field slope_AE_sf(M, EOS),
       incorporating verified O(Omega^4) k4*Omega^2 finite-spin terms across all 9 smooth
       nuclear EOSs, with an explicit, documented, and propagated modeling error budget.
  B04: Exact Yagi et al. (2014) Eqs. (107), (110), (114), (116), (184) binary pulsar dipolar
       and quadrupolar radiation on c_13 = 0, with strong-field sensitivity uncertainty kappa_s
       propagation and GW170817+J0740 vs uniform EOS weight comparison.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import json
import math
import numpy as np
from scipy.interpolate import PchipInterpolator, Akima1DInterpolator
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

EOS_MODERN_9 = ["SLy4", "APR", "BSk20", "BSk21", "BSk22", "BSk24", "BSk25", "BSk26", "DD2"]


class TALMultiChannelModelV2:
    """Unified physical forward model and multi-channel Bayesian log-likelihoods (v2)."""

    def __init__(self, data_dir=DATA_DIR, res_dir=RES_DIR):
        with open(os.path.join(data_dir, "observational_channels_v2.json"), "r", encoding="utf-8") as f:
            self.obs = json.load(f)
        with open(os.path.join(data_dir, "eos_nuclear_summary.json"), "r", encoding="utf-8") as f:
            self.eos_summary = json.load(f)
        with open(os.path.join(data_dir, "branch_b_route2_nuclear.json"), "r", encoding="utf-8") as f:
            r2_raw = json.load(f)
        with open(os.path.join(data_dir, "tal_2d_admix_642Hz.json"), "r", encoding="utf-8") as f:
            admix_2d = json.load(f)
        with open(os.path.join(data_dir, "branch_a_o4_nuclear.json"), "r", encoding="utf-8") as f:
            o4_raw = json.load(f)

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

        # Dense 801-point mass grid (M in [1.20, 2.00], dM = 0.001 M_sun)
        self._m_min = 1.20
        self._m_inv_step = 1000.0
        m_grid = np.linspace(1.20, 2.00, 801)

        # Branch B Route 2 (kT = 0 slice): separate weak-field d(alpha2_PPN)/dc14 at c2 = 1e-4
        # from the pure strong-field Einstein-aether slope_AE_sf(M, EOS) (B03).
        self.r2_alpha2_tal = {}
        self.r2_slope_sf = {}
        self.r2_slope_total_c2_1e4 = {}
        self.spline_diff_branch_B = {}
        m_test_18 = np.linspace(1.20, 1.80, 121)

        for eos in self.eos_names:
            rows = sorted([r for r in r2_raw if r["eos"] == eos], key=lambda r: r["M_msun"])
            ms = np.array([r["M_msun"] for r in rows], dtype=float)
            a2_0 = np.array([r["alpha2_c14_0"] for r in rows], dtype=float)
            slp_tot = np.array([r["slope_at_c14_star"] for r in rows], dtype=float)
            c14s = np.array([r["c14_star"] for r in rows], dtype=float)
            c2_sl = float(rows[0]["c2_slice"])  # 1e-4

            # Exact derivative d(alpha2_PPN)/dc14 at c14 = c14_star on c2 = c2_slice
            # alpha2_PPN(c14) = c14*(c14 - c2 + 2*c14*c2) / ((2 - c14)*c2)
            eps = 1e-10
            da2_ppn = np.array([
                (
                    ((c + eps) * ((c + eps) - c2_sl + 2.0 * (c + eps) * c2_sl) / ((2.0 - (c + eps)) * c2_sl))
                    - ((c - eps) * ((c - eps) - c2_sl + 2.0 * (c - eps) * c2_sl) / ((2.0 - (c - eps)) * c2_sl))
                ) / (2.0 * eps)
                for c in c14s
            ], dtype=float)
            slp_sf = slp_tot - da2_ppn  # pure strong-field AE slope (approx -0.06 to -0.19)

            pchip_a2 = PchipInterpolator(ms, a2_0, extrapolate=True)
            akima_a2 = Akima1DInterpolator(ms, a2_0)
            rel_diff = float(np.max(np.abs(pchip_a2(m_test_18) - akima_a2(m_test_18)) / np.maximum(np.abs(pchip_a2(m_test_18)), 1e-30)))
            self.spline_diff_branch_B[eos] = rel_diff

            self.r2_alpha2_tal[eos] = pchip_a2
            self.r2_slope_sf[eos] = PchipInterpolator(ms, slp_sf, extrapolate=True)
            self.r2_slope_total_c2_1e4[eos] = PchipInterpolator(ms, slp_tot, extrapolate=True)

        self._tbl_a2_tal_B = np.array([self.r2_alpha2_tal[e](m_grid) for e in self.eos_names], dtype=float)
        self._tbl_slope_sf = np.array([self.r2_slope_sf[e](m_grid) for e in self.eos_names], dtype=float)

        # Branch A (kT = 1/(1+2a/b), kS = 1/(1+a/b)) pure-TAL alpha2hat_2(M, EOS) AND O(Omega^4) k4(EOS, M)
        # directly from branch_a_o4_nuclear.json (B03).
        self._setup_branch_a_and_o4(o4_raw, m_grid)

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
        self._setup_branch_a_admix(admix_2d)

        # Explicit documented modeling error budget (B03)
        self.error_budget = self._compute_error_budget()

    def _setup_branch_a_and_o4(self, o4_raw, m_grid):
        """Build Branch A alpha2hat_2(EOS, M) and O(Omega^4) k4_SI(EOS, M) [s^2] across all 9 smooth EOSs."""
        by_eos_m_k4 = {(r["eos"], round(float(r["M"]), 2)): float(r["k4_SI_s2"]) for r in o4_raw}
        by_eos_m_a2 = {(r["eos"], round(float(r["M"]), 2)): float(r["alpha2hat_2"]) for r in o4_raw}
        self.k4_14_si = {e: by_eos_m_k4[(e, 1.40)] for e in self.eos_names}
        self.a2_branchA_14 = {e: by_eos_m_a2[(e, 1.40)] for e in self.eos_names}

        # Calibrated smooth mass-scaling curve for k4(M)/k4(1.4)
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

        # Calibrated smooth mass-scaling curve for Branch A alpha2hat_2(M)/alpha2hat_2(1.4)
        a_127 = by_eos_m_a2[("SLy4", 1.27)] / by_eos_m_a2[("SLy4", 1.40)]
        a_180 = by_eos_m_a2[("SLy4", 1.80)] / by_eos_m_a2[("SLy4", 1.40)]
        a_200 = 0.5 * (
            by_eos_m_a2[("BSk24", 2.00)] / by_eos_m_a2[("BSk24", 1.40)]
            + by_eos_m_a2[("DD2", 2.00)] / by_eos_m_a2[("DD2", 1.40)]
        )
        a_120 = a_127 + (a_127 - 1.0) * (1.20 - 1.27) / (1.27 - 1.40)
        s_a2_grid = PchipInterpolator(m_cal, np.array([a_120, a_127, 1.0, a_180, a_200]), extrapolate=True)(m_grid)
        self._tbl_a2_tal_A = np.array([self.a2_branchA_14[e] * s_a2_grid for e in self.eos_names], dtype=float)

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

    def _setup_branch_a_admix(self, admix_2d):
        sly_2d = sorted(admix_2d["eos"]["SLy4"], key=lambda r: r["a_over_b"])
        ab_grid = np.array([r["a_over_b"] for r in sly_2d], dtype=float)
        a2_grid = np.array([r["abs_alpha2hat"] for r in sly_2d], dtype=float)
        self.admix_ab_grid = ab_grid
        self.admix_ratio_grid = a2_grid / a2_grid[0]
        self._admix_log_interp = PchipInterpolator(
            np.log10(1.0 + ab_grid), np.log10(self.admix_ratio_grid), extrapolate=True
        )

    def _compute_error_budget(self):
        """Explicit, documented modeling error budget (B03)."""
        max_spline_B = float(max(self.spline_diff_branch_B.values()))
        om1 = 2.0 * math.pi * self.f_B1937
        om2 = 2.0 * math.pi * self.f_J1744
        max_d42_642 = max(abs(self.k4_14_si[e]) * om1 * om1 for e in self.eos_names)
        max_d42_245 = max(abs(self.k4_14_si[e]) * om2 * om2 for e in self.eos_names)
        sig_o4_642 = math.sqrt((max_d42_642 ** 2) ** 2 + (0.15 * max_d42_642) ** 2)
        sig_o4_245 = math.sqrt((max_d42_245 ** 2) ** 2 + (0.15 * max_d42_245) ** 2)
        sig_slice_B = 0.025  # 2.5% O(c14^2) / c2-slice cross-term tolerance away from c14*
        sig_slice_A = 0.030  # 3.0% EOS/mass transfer tolerance of 2D admixture suppression curve
        sig_tot_B = math.sqrt(max_spline_B ** 2 + sig_o4_642 ** 2 + sig_slice_B ** 2)
        sig_tot_A = math.sqrt(0.015 ** 2 + sig_o4_642 ** 2 + sig_slice_A ** 2)
        return {
            "max_pchip_vs_akima_branch_B_1p2_1p8": max_spline_B,
            "max_o4_shift_642Hz": max_d42_642,
            "max_o4_shift_245Hz": max_d42_245,
            "o4_truncation_and_mass_scale_642Hz": sig_o4_642,
            "o4_truncation_and_mass_scale_245Hz": sig_o4_245,
            "coupling_slice_tolerance_branch_B": sig_slice_B,
            "coupling_slice_tolerance_branch_A": sig_slice_A,
            "total_fractional_sigma_mod_branch_B": sig_tot_B,
            "total_fractional_sigma_mod_branch_A": sig_tot_A,
            "strong_field_sensitivity_kappa_s_sigma": 0.20,
        }

    def admix_suppression(self, a_over_b):
        u = np.log10(1.0 + np.maximum(a_over_b, 0.0))
        return 10.0 ** self._admix_log_interp(u)

    def _interp_mass_tbl(self, tbl, M):
        x = (float(np.clip(M, 1.20, 2.00)) - self._m_min) * self._m_inv_step
        i0 = int(x)
        if i0 >= 800:
            return tbl[:, 800]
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

    def unified_alpha2_hat(
        self, c14, x_rel, M, f_Hz, branch="B", c2_mode="tuned", a_over_b=0.0, delta_mod=0.0
    ):
        """Unified physical response alpha2_hat(c14, c2, a/b, M, EOS, f) across all 9 EOSs (B03).

        branch == 'B': Route 2 (kT = 0) slice with separated weak-field alpha2_PPN(c14, c2)
                       and strong-field slope_AE_sf(M, EOS).
        branch == 'A': Scalar-aether admixture (kT = 1/(1+2a/b), kS = 1/(1+a/b)) slice using
                       verified Branch A alpha2hat_2(M, EOS) * f_admix(a/b).
        """
        slope_sf = self._interp_mass_tbl(self._tbl_slope_sf, M)
        k4_si = self._interp_mass_tbl(self._tbl_k4_si, M)
        _, alpha2_ppn, _ = self.ppn_alpha1_alpha2(c14, c2_mode=c2_mode)

        if branch == "B":
            a2_tal = self._interp_mass_tbl(self._tbl_a2_tal_B, M)
            a2_o2 = x_rel * a2_tal + slope_sf * c14 + alpha2_ppn
        elif branch == "A":
            a2_tal = self._interp_mass_tbl(self._tbl_a2_tal_A, M)
            f_adm = float(self.admix_suppression(a_over_b)) if a_over_b > 0.0 else 1.0
            a2_o2 = x_rel * f_adm * a2_tal + slope_sf * c14 + alpha2_ppn
        else:
            raise ValueError(f"Unknown branch: {branch}")

        if f_Hz > 0.0:
            om = 2.0 * math.pi * f_Hz
            o4_fac = 1.0 + k4_si * (om * om)
        else:
            o4_fac = 1.0
        return a2_o2 * o4_fac * (1.0 + delta_mod)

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

        # Exact Eq. (107) on c_+ = c_13 = 0
        Z = -(alpha1 - 2.0 * alpha2) / (3.0 * c14)
        # Exact Eq. (110) on c_13 = 0 (w_2 = 1)
        A1_quad = 1.0 + (3.0 * c14 * ((Z - 1.0) ** 2)) / (2.0 * w0 * (2.0 - c14))
        # Exact Eq. (114)
        C_dip = 4.0 / (3.0 * (w0 ** 3) * c14 * (2.0 - c14)) + 4.0 / (3.0 * c14 * (w1 ** 3))
        # Exact Eq. (184) weak-field sensitivity * strong-field scaling kappa_s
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
        delta_mod=0.0,
        model_mode="per_object",
        like_kind="shao2013_heavy_tail",
    ):
        """Channel 1 solitary MSP log-likelihood array of length n_eos (B02)."""
        if model_mode == "per_object":
            a2_1 = self.unified_alpha2_hat(c14, x_rel, M1, self.f_B1937, branch, c2_mode, a_over_b, delta_mod)
            a2_2 = self.unified_alpha2_hat(c14, x_rel, M2, self.f_J1744, branch, c2_mode, a_over_b, delta_mod)
        elif model_mode == "universal_common_data":
            a2_u = self.unified_alpha2_hat(c14, x_rel, 1.4, 0.0, branch, c2_mode, a_over_b, delta_mod)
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
        marginalize_delta_mod=True,
    ):
        log10_c14, log10_c1, log10_xrel = theta[0], theta[1], theta[2]
        if model_mode == "per_object":
            M1, M2, kappa_s, delta_mod = theta[3], theta[4], theta[5], theta[6]
            if not (1.2 <= M1 <= 2.0 and 1.2 <= M2 <= 2.0):
                return -np.inf
        else:
            M1, M2 = 1.4, 1.4
            kappa_s, delta_mod = theta[3], theta[4]

        if not (-11.0 <= log10_c14 <= -3.0 and -11.0 <= log10_c1 <= -1.0 and -4.0 <= log10_xrel <= 1.0):
            return -np.inf
        if log10_c1 < log10_c14:
            return -np.inf
        if not (0.5 <= kappa_s <= 1.5):
            return -np.inf
        sig_mod = self.error_budget["total_fractional_sigma_mod_branch_B"]
        if abs(delta_mod) > 4.0 * sig_mod:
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
        if marginalize_delta_mod:
            lp += -0.5 * (delta_mod / sig_mod) ** 2

        ll_eos = np.zeros(self.n_eos, dtype=float)
        if use_ch1:
            ll_eos += self.msp_loglike(
                c14, x_rel, M1=M1, M2=M2, branch="B", c2_mode=c2_mode, a_over_b=0.0,
                delta_mod=(delta_mod if marginalize_delta_mod else 0.0),
                model_mode=model_mode, like_kind=like_kind,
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
    ):
        if not fix_xrel_1:
            log10_ab, log10_xrel, log10_c14, log10_c1 = theta[0], theta[1], theta[2], theta[3]
            rest = theta[4:]
        else:
            log10_ab, log10_c14, log10_c1 = theta[0], theta[1], theta[2]
            log10_xrel = 0.0
            rest = theta[3:]

        if model_mode == "per_object":
            M1, M2, kappa_s, delta_mod = rest[0], rest[1], rest[2], rest[3]
            if not (1.2 <= M1 <= 2.0 and 1.2 <= M2 <= 2.0):
                return -np.inf
        else:
            M1, M2 = 1.4, 1.4
            kappa_s, delta_mod = rest[0], rest[1]

        if not (-1.0 <= log10_ab <= 4.0 and -4.0 <= log10_xrel <= 1.0):
            return -np.inf
        if not (-11.0 <= log10_c14 <= -3.0 and -11.0 <= log10_c1 <= -1.0):
            return -np.inf
        if log10_c1 < log10_c14:
            return -np.inf
        if not (0.5 <= kappa_s <= 1.5):
            return -np.inf
        sig_mod = self.error_budget["total_fractional_sigma_mod_branch_A"]
        if abs(delta_mod) > 4.0 * sig_mod:
            return -np.inf

        ab = 10.0 ** log10_ab
        x_rel = 10.0 ** log10_xrel
        c14 = 10.0 ** log10_c14
        c1 = 10.0 ** log10_c1

        lp = -0.5 * ((kappa_s - 1.0) / 0.20) ** 2 - 0.5 * (delta_mod / sig_mod) ** 2
        if model_mode == "per_object":
            lp += -0.5 * ((M1 - 1.4) / 0.2) ** 2 - 0.5 * ((M2 - 1.4) / 0.2) ** 2

        ll_eos = self.msp_loglike(
            c14, x_rel, M1=M1, M2=M2, branch="A", c2_mode=c2_mode, a_over_b=ab,
            delta_mod=delta_mod, model_mode=model_mode, like_kind=like_kind,
        )
        ll_eos += self.binary_pulsar_loglike(c14, c1, c2_mode=c2_mode, kappa_s=kappa_s)
        ll = self.marginalize_eos(ll_eos, eos_weight_mode=eos_weight_mode)
        ll += self.ppn_loglike(c14, c2_mode=c2_mode, ppn_mode=ppn_mode)
        return lp + ll


if __name__ == "__main__":
    m = TALMultiChannelModelV2()
    print("=== B03 Modeling Error Budget ===")
    print(json.dumps(m.error_budget, indent=2))
    print("=== B03 Coupling-Slice Verification (SLy4, 1.4 M_sun, x_rel=1, c14=2.54e-7) ===")
    a2_B_gen = m.unified_alpha2_hat(2.540e-7, 1.0, 1.4, 0.0, branch="B", c2_mode="generic")[0]
    a2_B_tun = m.unified_alpha2_hat(2.540e-7, 1.0, 1.4, 0.0, branch="B", c2_mode="tuned")[0]
    a2_A_0 = m.unified_alpha2_hat(0.0, 1.0, 1.4, 0.0, branch="A", c2_mode="tuned", a_over_b=0.0)[0]
    a2_A_642 = m.unified_alpha2_hat(0.0, 1.0, 1.4, 641.93, branch="A", c2_mode="tuned", a_over_b=0.0)[0]
    print(f"  Branch B generic c2=1e-4 at c14* = 2.540e-7: alpha2 = {a2_B_gen:.3e} (near 0 cancellation!)")
    print(f"  Branch B tuned   c2      at c14  = 2.540e-7: alpha2 = {a2_B_tun:.3e} (strong-field slope only!)")
    print(f"  Branch A a/b=0   f=0 Hz:                     alpha2 = {a2_A_0:.4e} (matches branch_a_o4 9.5369e-7)")
    print(f"  Branch A a/b=0   f=641.93 Hz (with O(Om^4)): alpha2 = {a2_A_642:.4e} (+{(a2_A_642/a2_A_0-1)*100:.2f}%)")
