#!/usr/bin/env python3
"""shao2013_msp_likelihood.py — Authentic heavy-tailed per-object solitary MSP likelihoods
derived from Shao et al. (2013, Class. Quantum Grav. 30, 165019, arXiv:1307.2552),
Section 4, Table 1, and Eqs. (5), (8), (10), (12)-(15).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import json
import math
import numpy as np
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT, "data")
RES_DIR = os.path.join(ROOT, "results")

C_KMS = 299792.458
YR_S = 365.25 * 86400.0


def gal_to_eq(l_deg, b_deg):
    l, b = math.radians(l_deg), math.radians(b_deg)
    ra_p = math.radians(192.85948)
    dec_p = math.radians(27.12825)
    l_ncp = math.radians(122.93192)
    sin_dec = math.sin(b) * math.sin(dec_p) + math.cos(b) * math.cos(dec_p) * math.cos(l_ncp - l)
    dec = math.asin(sin_dec)
    y = math.cos(b) * math.sin(l_ncp - l)
    x = math.sin(b) * math.cos(dec_p) - math.cos(b) * math.sin(dec_p) * math.cos(l_ncp - l)
    return ra_p + math.atan2(y, x), dec


def unit_vec(ra, dec):
    return np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)], dtype=float)


def sample_geometric_factor_K(pulsar, cmb, v_r_sigma, n_mc=60000, seed=42):
    rng = np.random.default_rng(seed)
    ra_cmb, dec_cmb = gal_to_eq(cmb["gal_l_deg"], cmb["gal_b_deg"])
    w_ssb = cmb["w_ssb_km_s"] * unit_vec(ra_cmb, dec_cmb)
    ra = math.radians(pulsar["ra_hours"] * 15.0)
    dec = math.radians(pulsar["dec_deg"])
    K_hat = unit_vec(ra, dec)
    e_E = np.array([-math.sin(ra), math.cos(ra), 0.0], dtype=float)
    e_N = np.array([-math.sin(dec) * math.cos(ra), -math.sin(dec) * math.sin(ra), math.cos(dec)], dtype=float)
    v_E = 4.74047 * pulsar["mu_alpha_mas_yr"] * pulsar["dist_kpc"]
    v_N = 4.74047 * pulsar["mu_delta_mas_yr"] * pulsar["dist_kpc"]
    v_r = rng.normal(0.0, v_r_sigma, size=n_mc)
    w = (v_E * e_E + v_N * e_N + w_ssb)[None, :] + v_r[:, None] * K_hat[None, :]
    w_mag = np.linalg.norm(w, axis=1)
    w_hat = w / w_mag[:, None]
    eta = (np.arange(n_mc, dtype=float) + rng.uniform(0.0, 1.0, size=n_mc)) * (2.0 * np.pi / n_mc)
    rng.shuffle(eta)
    zeta = np.radians(np.clip(rng.normal(pulsar["zeta_deg"], pulsar["zeta_sigma_deg"], size=n_mc), 5.0, 175.0))
    lam = np.pi - zeta
    alpha = np.radians(np.clip(rng.normal(pulsar["alpha_deg"], pulsar["alpha_sigma_deg"], size=n_mc), 5.0, 175.0))
    W = math.radians(pulsar["W50_deg"])
    e_perp = np.cos(eta)[:, None] * e_E[None, :] + np.sin(eta)[:, None] * e_N[None, :]
    s_hat = np.cos(lam)[:, None] * K_hat[None, :] + np.sin(lam)[:, None] * e_perp
    cos_psi = np.sum(w_hat * s_hat, axis=1)
    kxs = np.cross(K_hat[None, :], s_hat)
    kxs_hat = kxs / np.linalg.norm(kxs, axis=1)[:, None]
    cos_th = np.sum(w_hat * kxs_hat, axis=1)
    A = 0.5 * math.sin(W / 2.0) / (
        (np.cos(lam) / np.sin(lam)) * math.cos(W / 2.0) + np.cos(alpha) / np.sin(alpha)
    )
    P_s = pulsar["spin_period_ms"] * 1e-3
    pref = (2.0 * math.pi / P_s) * ((w_mag / C_KMS) ** 2) * cos_psi * cos_th
    return (pref / (-2.0 * A)) * YR_S * (180.0 / math.pi) * 1e3


def build_and_save_table(out_path=None, n_mc=60000):
    with open(os.path.join(DATA_DIR, "observational_channels_v2.json"), "r", encoding="utf-8") as f:
        obs = json.load(f)
    ch1 = obs["channel_1_isolated_msps_shao2013"]
    cmb = ch1["cmb_dipole_wmap"]
    v_r_sig = ch1["v_r_prior_sigma_km_s"]
    pos_grid = np.concatenate([np.linspace(0.0, 2.0e-9, 81), np.geomspace(2.05e-9, 1.0e-4, 240)])
    a2_grid = np.concatenate([-pos_grid[:0:-1], pos_grid])
    table = {
        "meta": {"n_mc_per_pulsar": n_mc, "grid_size": int(len(a2_grid)), "a2_min": float(a2_grid[0]), "a2_max": float(a2_grid[-1])},
        "a2_grid": a2_grid.tolist(),
        "pulsars": {},
        "verification_vs_shao2013": {}
    }
    K_dict = {}
    for idx, p in enumerate(ch1["pulsars"]):
        name = p["name"]
        K = sample_geometric_factor_K(p, cmb, v_r_sig, n_mc=n_mc, seed=101 + 101 * idx)
        K_dict[name] = K
        dW, sig = p["dW50_dt_mdeg_yr"], p["dW50_dt_sigma_mdeg_yr"]
        norm, inv2s2 = 1.0 / (math.sqrt(2.0 * math.pi) * sig), 0.5 / (sig * sig)
        L = np.zeros_like(a2_grid)
        for j in range(0, len(a2_grid), 120):
            a = a2_grid[j:j + 120][:, None]
            diff = dW - a * K[None, :]
            L[j:j + 120] = norm * np.mean(np.exp(-inv2s2 * diff * diff), axis=1)
        logL = np.log(np.maximum(L, 1e-300))
        mask_tail = np.abs(a2_grid) >= 3.0e-5
        C_tail = float(np.median(L[mask_tail] * np.abs(a2_grid[mask_tail])))
        rng_v = np.random.default_rng(777 + idx)
        a2_inv = rng_v.normal(dW, sig, size=n_mc) / K
        table["pulsars"][name] = {
            "dW_obs_mdeg_yr": dW, "dW_sigma_mdeg_yr": sig, "logL_grid": logL.tolist(),
            "logL_at_0": float(logL[len(pos_grid) - 1]), "asymptotic_C_tail": C_tail,
            "mc_inversion_q68": float(np.quantile(np.abs(a2_inv), 0.68)),
            "mc_inversion_q95": float(np.quantile(np.abs(a2_inv), 0.95)),
            "shao2013_published_95cl": p.get("shao2013_eq13_abs_alpha2hat_95cl", p.get("shao2013_eq14_abs_alpha2hat_95cl")),
        }
    g_fine = np.linspace(-2.0e-8, 2.0e-8, 4001)
    P_prod = np.ones_like(g_fine)
    for idx, p in enumerate(ch1["pulsars"]):
        K = K_dict[p["name"]][:25000]
        dW, sig = p["dW50_dt_mdeg_yr"], p["dW50_dt_sigma_mdeg_yr"]
        norm, inv2s2, absK = 1.0 / (math.sqrt(2.0 * math.pi) * sig), 0.5 / (sig * sig), np.abs(K)
        Pi = np.zeros_like(g_fine)
        for j in range(0, len(g_fine), 200):
            a = g_fine[j:j + 200][:, None]
            diff = dW - a * K[None, :]
            Pi[j:j + 200] = norm * np.mean(absK[None, :] * np.exp(-inv2s2 * diff * diff), axis=1)
        P_prod *= Pi
    dg = g_fine[1] - g_fine[0]
    P_prod /= (np.sum(P_prod) * dg)
    ord_idx = np.argsort(np.abs(g_fine))
    q95_comb = float(abs(g_fine[ord_idx[np.searchsorted(np.cumsum(P_prod[ord_idx] * dg), 0.95)]]))
    L1_f = np.exp(np.interp(g_fine, a2_grid, table["pulsars"]["PSR B1937+21"]["logL_grid"]))
    L2_f = np.exp(np.interp(g_fine, a2_grid, table["pulsars"]["PSR J1744-1134"]["logL_grid"]))
    L12 = L1_f * L2_f
    L12 /= (np.sum(L12) * dg)
    q95_L12_flat = float(abs(g_fine[ord_idx[np.searchsorted(np.cumsum(L12[ord_idx] * dg), 0.95)]]))
    table["verification_vs_shao2013"] = {
        "B1937_mc_inv_95cl": table["pulsars"]["PSR B1937+21"]["mc_inversion_q95"],
        "B1937_shao_eq13_95cl": 2.5e-8,
        "J1744_mc_inv_95cl": table["pulsars"]["PSR J1744-1134"]["mc_inversion_q95"],
        "J1744_shao_eq14_95cl": 1.5e-8,
        "combined_mc_inv_product_95cl": q95_comb,
        "combined_shao_eq15_95cl": 1.6e-9,
        "forward_likelihood_product_flat_prior_95cl": q95_L12_flat,
    }
    if out_path is None:
        out_path = os.path.join(RES_DIR, "shao2013_likelihood_table.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(table, f, indent=2)
    return table


class Shao2013MSPLikelihood:
    """Ultra-fast O(1) lookup-table evaluator (arcsinh-mapped uniform grid, < 1e-5 error vs PCHIP)."""

    def __init__(self, table_path=None):
        if table_path is None:
            table_path = os.path.join(RES_DIR, "shao2013_likelihood_table.json")
        if not os.path.exists(table_path):
            build_and_save_table(table_path)
        with open(table_path, "r", encoding="utf-8") as f:
            self.table = json.load(f)
        a2_raw = np.array(self.table["a2_grid"], dtype=float)
        self.a2_max = float(a2_raw[-1])
        # Map x -> u = arcsinh(x / scale) onto a dense 4001-point uniform table for O(1) indexing
        self._scale = 1.0e-9
        self._u_max = math.asinh(self.a2_max / self._scale)
        self._n_u = 4001
        self._u_step_inv = (self._n_u - 1) / (2.0 * self._u_max)
        u_grid = np.linspace(-self._u_max, self._u_max, self._n_u)
        x_grid = np.clip(self._scale * np.sinh(u_grid), a2_raw[0], a2_raw[-1])
        self._tbl = {}
        self._logC_tail = {}
        for name, d in self.table["pulsars"].items():
            pchip = PchipInterpolator(a2_raw, np.array(d["logL_grid"], dtype=float), extrapolate=False)
            self._tbl[name] = pchip(x_grid)
            self._logC_tail[name] = math.log(float(d["asymptotic_C_tail"]))

    def loglike(self, name, alpha2_hat):
        """Fast vectorized evaluation of log L_i(alpha2_hat)."""
        x = np.asarray(alpha2_hat, dtype=float)
        tbl = self._tbl[name]
        u = np.arcsinh(x / self._scale)
        idx_f = (u + self._u_max) * self._u_step_inv
        in_range = (idx_f >= 0.0) & (idx_f < self._n_u - 1)
        idx0 = np.clip(idx_f.astype(np.int64), 0, self._n_u - 2)
        frac = np.clip(idx_f - idx0, 0.0, 1.0)
        val = tbl[idx0] * (1.0 - frac) + tbl[idx0 + 1] * frac
        if not np.all(in_range):
            out_mask = ~in_range
            val = np.where(out_mask, self._logC_tail[name] - np.log(np.maximum(np.abs(x), 1e-30)), val)
        return val
