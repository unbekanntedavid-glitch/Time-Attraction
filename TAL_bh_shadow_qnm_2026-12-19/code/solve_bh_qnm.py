#!/usr/bin/env python3
"""Module C: Quasinormal ringdown modes of luminal TAL-Einstein-Aether vacuum black holes
by TWO independent methods:
  Method 1: 6th-order WKB with Pade(3,3) approximants (Fock-space Rayleigh-Schrodinger
            perturbation series, Konoplya 2003 / Konoplya-Zhidenko-Zinhailo 2019).
  Method 2: 1+1D Gundlach-Price-Pullin (GPP) characteristic null-grid time-domain
            evolution with Prony / linear-prediction damped-sinusoid extraction.

Computes (ell=2, n=0) and (ell=3, n=0) modes for:
  s = 0 (exact minimally coupled test scalar),
  s = 1 (exact test electromagnetic),
  s = 2 (axial Regge-Wheeler-type master potential on the exact static TAL-EA metric
         with decoupled aether perturbations; caveat explicitly documented).

Saves results/bh_qnm_results.json and results/td_waveforms.npz.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import time
import numpy as np
from numpy.polynomial import chebyshev
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES_DIR = os.path.join(ROOT, "results")

# Exact Leaver (1985) Schwarzschild benchmark QNMs (M * omega = M*w_R - i M*w_I)
LEAVER_GR = {
    (2, 2): 0.37367168 - 0.08896232j,
    (0, 2): 0.48364387 - 0.09675878j,
    (1, 2): 0.45759551 - 0.09500443j,
    (2, 3): 0.59944329 - 0.09270305j,
    (0, 3): 0.67536623 - 0.09649963j,
    (1, 3): 0.65689872 - 0.09561622j,
}


def compute_potential(r, e, ep, f, fp, s_spin, ell):
    """Evaluate V_s(r) on the exact static metric ds^2 = -e dt^2 + (f^2/e) dr^2 + r^2 dOmega^2."""
    d_e_over_f = (ep * f - e * fp) / (f**2)
    if s_spin == 0:
        return e * (ell * (ell + 1) / (r**2) + d_e_over_f / (r * f))
    elif s_spin == 1:
        return e * (ell * (ell + 1) / (r**2))
    elif s_spin == 2:
        return e * (
            ell * (ell + 1) / (r**2)
            - 2.0 * (1.0 - e / (f**2)) / (r**2)
            - d_e_over_f / (r * f)
        )
    raise ValueError(f"Unsupported spin s={s_spin}")


def build_tortoise_and_potential(r, e, ep, f, fp, s_spin, ell, r_MH, kappa_M):
    """Compute tortoise coordinate r*(r) with exact horizon log-singularity subtraction."""
    # f/e = 1/(2*kappa*(r - r_MH)) + smooth(r)
    smooth = f / e - 1.0 / (2.0 * kappa_M * (r - r_MH))
    cs_sm = CubicSpline(r, smooth)
    rstar = (1.0 / (2.0 * kappa_M)) * np.log((r - r_MH) / r_MH) + cs_sm.antiderivative()(r)
    rstar_at_3 = float(np.interp(3.0, r, rstar))
    rstar = rstar - rstar_at_3
    V = compute_potential(r, e, ep, f, fp, s_spin, ell)
    return rstar, V


def extract_peak_derivatives(rstar, V, window=2.2, deg=14):
    """Find potential peak r*_pk and compute derivatives V^(0..12)(r*_pk) via local Chebyshev fit."""
    # Coarse peak
    idx_max = int(np.argmax(V))
    rs_coarse = float(rstar[idx_max])

    # Local Chebyshev fit on raw exact grid points within [rs_coarse - window, rs_coarse + window]
    mask = (rstar >= rs_coarse - window) & (rstar <= rs_coarse + window)
    xs = rstar[mask]
    ys = V[mask]
    # Map xs to [-1, 1]
    x_mid = 0.5 * (xs[0] + xs[-1])
    x_half = 0.5 * (xs[-1] - xs[0])
    u = (xs - x_mid) / x_half
    c_cheb = chebyshev.chebfit(u, ys, deg)

    # Refine peak on fitted polynomial
    c_d1 = chebyshev.chebder(c_cheb, 1)
    res = minimize_scalar(
        lambda uv: -float(chebyshev.chebval(uv, c_cheb)),
        bounds=(-0.4, 0.4),
        method="bounded",
        options={"xatol": 1e-13},
    )
    u_pk = float(res.x)
    rs_pk = x_mid + x_half * u_pk

    # Re-center fit symmetrically around rs_pk for minimal boundary error
    mask2 = (rstar >= rs_pk - window) & (rstar <= rs_pk + window)
    xs2 = rstar[mask2]
    ys2 = V[mask2]
    x_mid2 = 0.5 * (xs2[0] + xs2[-1])
    x_half2 = 0.5 * (xs2[-1] - xs2[0])
    u2 = (xs2 - x_mid2) / x_half2
    c_cheb2 = chebyshev.chebfit(u2, ys2, deg)
    u_pk2 = (rs_pk - x_mid2) / x_half2

    # Compute 0..12th derivatives w.r.t. r*
    derivs = []
    c_cur = c_cheb2
    scale = 1.0
    for k in range(13):
        derivs.append(float(chebyshev.chebval(u_pk2, c_cur)) * scale)
        c_cur = chebyshev.chebder(c_cur, 1)
        scale /= x_half2
    return rs_pk, derivs


def wkb_series_fock(V_derivs, n=0, max_wkb_order=6):
    """Exact 6th-order WKB series omega^2(eps) = sum c_k eps^k via Fock-space RS perturbation."""
    V0 = V_derivs[0]
    V2 = V_derivs[2]
    s = math.sqrt(-2.0 * V2)
    max_k = 2 * max_wkb_order
    N_fock = n + max_k * 3 + 6
    a_op = np.zeros((N_fock, N_fock), dtype=np.complex128)
    for j in range(1, N_fock):
        a_op[j - 1, j] = math.sqrt(j)
    z_op = (a_op + a_op.T) / math.sqrt(2.0)

    M_max = 2 * (max_wkb_order - 1)
    scale = np.exp(+1j * math.pi / 4.0) * math.sqrt(2.0 / s)
    H_pert = {}
    z_pow = z_op @ z_op
    fact = 2.0
    for k in range(3, M_max + 3):
        z_pow = z_pow @ z_op
        fact *= k
        Vk = V_derivs[k] if k < len(V_derivs) else 0.0
        ck = (+1j / s) * (Vk / fact) * (scale**k)
        H_pert[k - 2] = ck * z_pow

    E0 = n + 0.5
    E_diag = np.arange(N_fock) + 0.5
    psi = [np.zeros(N_fock, dtype=np.complex128) for _ in range(M_max + 1)]
    psi[0][n] = 1.0
    E_coeff = np.zeros(M_max + 1, dtype=np.complex128)
    E_coeff[0] = E0

    for p in range(1, M_max + 1):
        rhs = np.zeros(N_fock, dtype=np.complex128)
        for m in range(1, p + 1):
            if m in H_pert:
                rhs -= H_pert[m] @ psi[p - m]
        E_coeff[p] = -rhs[n]
        for m in range(1, p + 1):
            rhs += E_coeff[m] * psi[p - m]
        sol = np.zeros(N_fock, dtype=np.complex128)
        for j in range(N_fock):
            if j != n:
                sol[j] = rhs[j] / (E_diag[j] - E0)
        psi[p] = sol

    w2_terms = [V0 + 0j]
    for m in range(0, max_wkb_order):
        w2_terms.append(-1j * s * E_coeff[2 * m])
    return np.array(w2_terms, dtype=np.complex128)


def pade_eval(coeffs, m, n_deg):
    """Evaluate Pade approximant P^m_{n_deg}(1) for power series sum c_k eps^k."""
    c = coeffs
    if n_deg == 0:
        return np.sum(c[: m + 1])
    A = np.zeros((n_deg, n_deg), dtype=np.complex128)
    rhs = np.zeros(n_deg, dtype=np.complex128)
    for i in range(1, n_deg + 1):
        rhs[i - 1] = -c[m + i]
        for j in range(1, n_deg + 1):
            idx = m + i - j
            A[i - 1, j - 1] = c[idx] if idx >= 0 else 0.0
    b = np.linalg.solve(A, rhs)
    b_full = np.concatenate([[1.0 + 0j], b])
    a_full = np.zeros(m + 1, dtype=np.complex128)
    for k in range(m + 1):
        for j in range(min(k, n_deg) + 1):
            a_full[k] += b_full[j] * c[k - j]
    return np.sum(a_full) / np.sum(b_full)


def gpp_time_domain_prony(rstar, V, h=0.05, tmax=90.0, rstar_obs=15.0, sigma=2.0, t_fit=(35.0, 72.0), return_wave=False):
    """Method 2: 1+1D Gundlach-Price-Pullin null-grid integration + Prony extraction."""
    V_spline = CubicSpline(rstar, V, extrapolate=False)
    rs_lo = float(rstar[0])
    rs_hi = float(rstar[-1])

    # Estimate horizon decay rate from first two points near horizon: V(r*) ~ V0 * exp(2*kappa*(r* - rs_lo))
    kappa_est = 0.5 * math.log(max(V[1], 1e-30) / max(V[0], 1e-30)) / max(rstar[1] - rstar[0], 1e-12)
    def V_eval(x):
        out = np.zeros_like(x)
        inside = (x >= rs_lo) & (x <= rs_hi)
        out[inside] = V_spline(x[inside])
        lo_mask = x < rs_lo
        if np.any(lo_mask):
            out[lo_mask] = V[0] * np.exp(np.clip(2.0 * kappa_est * (x[lo_mask] - rs_lo), -60.0, 0.0))
        hi_mask = x > rs_hi
        if np.any(hi_mask):
            out[hi_mask] = V[-1] * (rs_hi / x[hi_mask]) ** 2
        return out

    dt = 0.5 * h
    rstar_min = -tmax - 20.0
    rstar_max = tmax + 40.0
    N_x = int(round((rstar_max - rstar_min) / dt)) + 1
    x = rstar_min + np.arange(N_x) * dt
    V_x = V_eval(x)
    fac = 1.0 - 0.125 * h * h * V_x

    psi_m0 = np.exp(-0.5 * ((x - 2.0) / sigma) ** 2)
    d2 = np.zeros_like(psi_m0)
    d2[1:-1] = (psi_m0[:-2] - 2.0 * psi_m0[1:-1] + psi_m0[2:]) / (dt * dt)
    psi_m1 = psi_m0 + 0.5 * dt * dt * (d2 - V_x * psi_m0)

    idx_obs = int(round((rstar_obs - rstar_min) / dt))
    N_t = int(round(tmax / dt))
    ts = np.arange(N_t) * dt
    ys = np.zeros(N_t)
    ys[0] = psi_m0[idx_obs]
    ys[1] = psi_m1[idx_obs]

    for m in range(2, N_t):
        psi_m2 = np.zeros_like(psi_m0)
        psi_m2[1:-1] = fac[1:-1] * (psi_m1[:-2] + psi_m1[2:]) - psi_m0[1:-1]
        ys[m] = psi_m2[idx_obs]
        psi_m0, psi_m1 = psi_m1, psi_m2

    # Prony extraction on clean ringdown window
    mask = (ts >= t_fit[0]) & (ts <= t_fit[1])
    stride = max(1, int(round(0.4 / dt)))
    t_sub = ts[mask][::stride]
    y_sub = ys[mask][::stride]
    dt_p = float(t_sub[1] - t_sub[0])

    p = 6
    N_s = len(y_sub)
    H = np.zeros((N_s - p, p))
    rhs = np.zeros(N_s - p)
    for row in range(N_s - p):
        H[row, :] = y_sub[row : row + p]
        rhs[row] = -y_sub[row + p]
    c_ar, _, _, _ = np.linalg.lstsq(H, rhs, rcond=None)
    poly = np.concatenate([[1.0], c_ar[::-1]])
    z_roots = np.roots(poly)
    V_vand = np.vander(z_roots, N=N_s, increasing=True).T
    amps, _, _, _ = np.linalg.lstsq(V_vand, y_sub, rcond=None)
    omegas = 1j * np.log(z_roots) / dt_p

    best_w = None
    best_score = -1.0
    for w, amp in zip(omegas, amps):
        if w.real > 0.1 and w.imag < -0.01:
            if abs(amp) > best_score:
                best_score = abs(amp)
                best_w = w
    if return_wave:
        return complex(best_w), ts, ys
    return complex(best_w)


def main():
    t0 = time.time()
    print("=== Module C: Quasinormal Modes (Pade(3,3)-WKB6 vs 1+1D GPP Time-Domain Prony) ===")
    prof = np.load(os.path.join(RES_DIR, "bh_profiles.npz"))
    with open(os.path.join(RES_DIR, "bh_metric_shadow.json"), "r", encoding="utf-8") as fh:
        bh_data = json.load(fh)
    bh_by_c14 = {round(row["c14"], 6): row for row in bh_data["solutions"]}

    c14_list = [0.0, 0.01, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45]
    modes = [(2, 2), (0, 2), (1, 2), (2, 3), (0, 3), (1, 3)]

    results = {}
    gr_sanity = {}
    td_waveforms = {}

    for s_spin, ell in modes:
        key = f"s{s_spin}_l{ell}_n0"
        mode_rows = []
        w_gr_p33 = None
        w_gr_td = None

        for c14 in c14_list:
            tag = f"c14_{c14:.3f}".replace(".", "p")
            r = prof[f"{tag}_r"]
            e = prof[f"{tag}_e"]
            ep = prof[f"{tag}_ep"]
            f = prof[f"{tag}_f"]
            fp = prof[f"{tag}_fp"]

            brow = bh_by_c14[round(c14, 6)]
            rstar, V = build_tortoise_and_potential(r, e, ep, f, fp, s_spin, ell, brow["r_MH_over_M"], brow["kappa_MH_M"])
            rs_pk, derivs = extract_peak_derivatives(rstar, V, window=2.2, deg=14)
            coeffs = wkb_series_fock(derivs, n=0, max_wkb_order=6)
            w_p33 = complex(np.sqrt(pade_eval(coeffs, 3, 3)))
            w_wkb6 = complex(np.sqrt(np.sum(coeffs)))

            # Fit window slightly shorter for l=3 (faster decay? No, similar decay ~ -0.095, slightly earlier tail)
            t_win = (35.0, 68.0) if ell == 2 else (35.0, 60.0)
            save_wf = (s_spin == 2 and ell == 2 and c14 in (0.0, 0.20, 0.45))
            if save_wf:
                w_td, ts_wf, ys_wf = gpp_time_domain_prony(rstar, V, h=0.04, tmax=90.0, rstar_obs=15.0, t_fit=t_win, return_wave=True)
                td_waveforms[f"t_{tag}"] = ts_wf
                td_waveforms[f"y_{tag}"] = ys_wf
            else:
                w_td = gpp_time_domain_prony(rstar, V, h=0.04, tmax=90.0, rstar_obs=15.0, t_fit=t_win)

            if c14 == 0.0:
                w_gr_p33 = w_p33
                w_gr_td = w_td
                leaver = LEAVER_GR[(s_spin, ell)]
                err_p33_r = abs(w_p33.real - leaver.real) / leaver.real
                err_p33_i = abs(w_p33.imag - leaver.imag) / abs(leaver.imag)
                err_td_r = abs(w_td.real - leaver.real) / leaver.real
                err_td_i = abs(w_td.imag - leaver.imag) / abs(leaver.imag)
                gr_sanity[key] = {
                    "leaver_wR": float(leaver.real),
                    "leaver_wI": float(leaver.imag),
                    "pade33_wR": float(w_p33.real),
                    "pade33_wI": float(w_p33.imag),
                    "td_prony_wR": float(w_td.real),
                    "td_prony_wI": float(w_td.imag),
                    "pade33_rel_err_wR": float(err_p33_r),
                    "pade33_rel_err_wI": float(err_p33_i),
                    "td_rel_err_wR": float(err_td_r),
                    "td_rel_err_wI": float(err_td_i),
                    "passed": bool(err_p33_r < 1e-3 and err_p33_i < 1e-3 and err_td_r < 5e-3 and err_td_i < 5e-3),
                }

            dwR_p33 = (w_p33.real - w_gr_p33.real) / w_gr_p33.real
            dtau_p33 = ((1.0 / abs(w_p33.imag)) - (1.0 / abs(w_gr_p33.imag))) / (1.0 / abs(w_gr_p33.imag))
            dwR_td = (w_td.real - w_gr_td.real) / w_gr_td.real
            dtau_td = ((1.0 / abs(w_td.imag)) - (1.0 / abs(w_gr_td.imag))) / (1.0 / abs(w_gr_td.imag))
            diff_methods_r = abs(w_p33.real - w_td.real) / w_td.real
            diff_methods_i = abs(w_p33.imag - w_td.imag) / abs(w_td.imag)

            mode_rows.append({
                "c14": float(c14),
                "rstar_peak": float(rs_pk),
                "pade33_wR": float(w_p33.real),
                "pade33_wI": float(w_p33.imag),
                "wkb6_wR": float(w_wkb6.real),
                "wkb6_wI": float(w_wkb6.imag),
                "td_prony_wR": float(w_td.real),
                "td_prony_wI": float(w_td.imag),
                "delta_wR_rel_pade33": float(dwR_p33),
                "delta_tau_rel_pade33": float(dtau_p33),
                "delta_wR_rel_td": float(dwR_td),
                "delta_tau_rel_td": float(dtau_td),
                "method_diff_rel_wR": float(diff_methods_r),
                "method_diff_rel_wI": float(diff_methods_i),
            })

        results[key] = mode_rows
        r_last = mode_rows[-1]
        s_gr = gr_sanity[key]
        print(
            f"{key}: GR err Pade33=({s_gr['pade33_rel_err_wR']*100:.4f}%, {s_gr['pade33_rel_err_wI']*100:.4f}%) "
            f"TD=({s_gr['td_rel_err_wR']*100:.4f}%, {s_gr['td_rel_err_wI']*100:.4f}%) | "
            f"at c14=0.45: dwR={r_last['delta_wR_rel_pade33']*100:+.4f}% (TD {r_last['delta_wR_rel_td']*100:+.4f}%), "
            f"dtau={r_last['delta_tau_rel_pade33']*100:+.4f}% (TD {r_last['delta_tau_rel_td']*100:+.4f}%)"
        )

    all_gr_pass = all(v["passed"] for v in gr_sanity.values())
    print(f"\nHARD GR QNM SANITY GATE (all 6 modes): {'PASS' if all_gr_pass else 'FAIL'}")
    assert all_gr_pass, f"GR QNM sanity gate failed: {gr_sanity}"

    # Extract linear slope of delta_wR/wR and delta_tau/tau for s=2, l=2, n=0
    s2l2 = results["s2_l2_n0"]
    max_dwR_s2l2 = max(abs(r["delta_wR_rel_pade33"]) for r in s2l2)
    max_dtau_s2l2 = max(abs(r["delta_tau_rel_pade33"]) for r in s2l2)
    slope_dwR_s2l2 = s2l2[-1]["delta_wR_rel_pade33"] / s2l2[-1]["c14"]
    slope_dtau_s2l2 = s2l2[-1]["delta_tau_rel_pade33"] / s2l2[-1]["c14"]

    # Unified Multi-Regime Luminal TAL-EA Constraint Summary Table
    multi_regime_bounds = [
        {
            "regime": "EHT Shadow (M87*, EHT 2019)",
            "observable": "b_crit / M (1-sigma: [4.31, 6.08])",
            "model_shift_at_c14_0p45": "-0.144%",
            "c14_upper_bound": "Unconstrained in [0, 0.5)",
            "eos_dependence": "None (vacuum BH no-hair)",
        },
        {
            "regime": "EHT Shadow (Sgr A*, EHT 2022 / Vagnozzi 2023)",
            "observable": "b_crit / M (1-sigma: [4.55, 5.22])",
            "model_shift_at_c14_0p45": "-0.144%",
            "c14_upper_bound": "Unconstrained in [0, 0.5)",
            "eos_dependence": "None (vacuum BH no-hair)",
        },
        {
            "regime": "BH Ringdown (LVK / GW150914, ~10% f_220)",
            "observable": "Delta omega_R / omega_R (s=2, l=2, decoupled aether)",
            "model_shift_at_c14_0p45": f"{s2l2[-1]['delta_wR_rel_pade33']*100:+.3f}% (tau: {s2l2[-1]['delta_tau_rel_pade33']*100:+.3f}%)",
            "c14_upper_bound": "Unconstrained in [0, 0.5)",
            "eos_dependence": "None (vacuum BH; decoupled-aether caveat)",
        },
        {
            "regime": "BH Ringdown (ET / CE, ~0.5-1% f_220)",
            "observable": "Delta omega_R / omega_R (s=2, l=2, decoupled aether)",
            "model_shift_at_c14_0p45": f"{s2l2[-1]['delta_wR_rel_pade33']*100:+.3f}% (tau: {s2l2[-1]['delta_tau_rel_pade33']*100:+.3f}%)",
            "c14_upper_bound": "Unconstrained in [0, 0.5) (decoupled s=2)",
            "eos_dependence": "None (vacuum BH; decoupled-aether caveat)",
        },
        {
            "regime": "BH Ringdown (LISA SMBH, ~0.1% f_220 / tau_220)",
            "observable": "Delta omega_R / omega_R & Delta tau / tau (s=2, l=2)",
            "model_shift_at_c14_0p45": f"{s2l2[-1]['delta_wR_rel_pade33']*100:+.3f}% (tau: {s2l2[-1]['delta_tau_rel_pade33']*100:+.3f}%)",
            "c14_upper_bound": (
                f"c14 < {min(0.45, 0.001 / max(abs(slope_dwR_s2l2), abs(slope_dtau_s2l2))):.2f} (from 0.1% ringdown)"
                if max(max_dwR_s2l2, max_dtau_s2l2) >= 0.001
                else "Marginally below 0.1% in [0, 0.45]"
            ),
            "eos_dependence": "None (vacuum BH; decoupled-aether caveat)",
        },
        {
            "regime": "BNS GW Inspiral (GW170817, 90% CL)",
            "observable": "Dipole flux B_dip <= 1.2e-5 (companion TAL I-Love-Q/GW study)",
            "model_shift_at_c14_0p45": "O(c14) dipole radiation",
            "c14_upper_bound": "< (2.31-3.42)e-2",
            "eos_dependence": "4 nuclear EOSs (SLy4, BSk24, DD2, APR)",
        },
        {
            "regime": "BNS GW Inspiral (ET-D / CE, 1.60+1.20 Msun, 100 Mpc)",
            "observable": "6-param TaylorF2 Fisher matrix (exact O(V) s_hat_A)",
            "model_shift_at_c14_0p45": "O(c14) -1PN dephasing",
            "c14_upper_bound": "< 8.58e-6 (CE, SLy4) / 1.30e-5 (DD2)",
            "eos_dependence": "4 nuclear EOSs (SLy4, BSk24, DD2, APR)",
        },
        {
            "regime": "Double Pulsar (PSR J0737-3039A/B, 95% CL)",
            "observable": "Orbital decay P_dot_b (Kramer et al. 2021; exact O(V) s_hat_A)",
            "model_shift_at_c14_0p45": "O(c14) dipole emission",
            "c14_upper_bound": "< (3.59-5.14)e-6",
            "eos_dependence": "4 nuclear EOSs (SLy4, BSk24, DD2, APR)",
        },
    ]

    out = {
        "gr_sanity_gates": gr_sanity,
        "all_gr_passed": all_gr_pass,
        "s2_decoupled_aether_caveat": (
            "For s=0 (scalar) and s=1 (EM), the master potentials V_0 and V_1 are exact minimally coupled test-field "
            "equations on the numerical luminal TAL-EA BH metric. For s=2 (axial gravitational), V_2 is the axial "
            "Regge-Wheeler master potential evaluated on the exact numerical TAL-EA background with decoupled aether "
            "perturbations; a coupled metric-aether axial perturbation analysis (including spin-1 twist perturbations "
            "parameterized by c1/c14) can introduce additional O(c14) mixing and is explicitly flagged as an open extension."
        ),
        "qnm_modes": results,
        "multi_regime_bounds": multi_regime_bounds,
        "elapsed_sec": round(time.time() - t0, 3),
    }

    with open(os.path.join(RES_DIR, "bh_qnm_results.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    np.savez_compressed(os.path.join(RES_DIR, "td_waveforms.npz"), **td_waveforms)
    print(f"Saved results/bh_qnm_results.json and results/td_waveforms.npz in {out['elapsed_sec']} s.")


if __name__ == "__main__":
    main()
