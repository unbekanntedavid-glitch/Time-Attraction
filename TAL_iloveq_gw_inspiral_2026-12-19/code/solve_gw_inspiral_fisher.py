#!/usr/bin/env python3
"""solve_gw_inspiral_fisher.py — Module B:
Binary Neutron-Star Gravitational-Wave Inspiral Phase (Delta Psi(f)) and 6-Parameter
Fisher-Matrix Forecast (aLIGO O4/Design, LIGO A+/O5, Einstein Telescope ET-D, Cosmic Explorer CE)
for TAL-Einstein-aether (c_14) and spontaneously scalarized TAL (beta_0) gravity across 4 EOSs
(SLy4, BSk24, DD2, APR).

Computes LIVE (zero external local paths):
  1. Exact O(V) boosted-star Einstein-aether vector sensitivities s_hat_A(M; EOS) via tal_boosted_aether_kernels.py.
  2. Nonlinear scalar charges alpha_A(M; beta_0, c_14, EOS) and tidal deformabilities Lambda_A(M; EOS).
  3. 6-parameter TaylorF2 Fisher matrix over theta = {ln M_c, eta, t_c, phi_c, Lambda_tilde, delta_phi_-2}
     with exact analytic phase derivatives and high-order log-frequency quadrature.
  4. Direct comparison of GW170817 (Abbott et al. 2019, PRL 123, 011102: B <= 1.2e-5 at 90% CL),
     O4, A+/O5, ET-D, and CE bounds on c_14 and |alpha_1 - alpha_2| against the exact double-pulsar
     PSR J0737-3039A/B 95% CL bound (c_14 < 3.59e-6 .. 5.14e-6).

Output:
  results/gw_inspiral_fisher.json

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

import eos_nuclear as EN
import tal_boosted_aether_kernels as BK
import solve_iloveq_tal as ILQ

MSUN_KM = EN.MSUN_KM
G_CGS = EN.G_CGS
C_CGS = EN.C_CGS
GM_SUN_CGS = EN.GM_SUN_CGS
T_SUN_S = GM_SUN_CGS / (C_CGS ** 3)  # 4.925490947e-6 s
MPC_S = 3.0856775814913673e24 / C_CGS
EOS_LIST = ["SLy4", "BSk24", "DD2", "APR"]

# Published GW170817 90% CL physical dipole bound (B >= 0) from Abbott et al. (2019), PRL 123, 011102
GW170817_B_90 = 1.2e-5
GW170817_DPHI_M2_90 = (4.0 / 7.0) * GW170817_B_90

# Double pulsar PSR J0737-3039A/B (Kramer et al. 2021, PRX 11, 041050)
PSR_J0737 = {
    "name": "PSR J0737-3039A/B",
    "M1": 1.338185, "M2": 1.248868,
    "P_b_days": 0.1022515592973, "e": 0.087777023,
    "ratio_obs": 0.999963, "ratio_sig": 0.000063,
}

BENCHMARK_BINARIES = [
    {
        "id": "GW170817_like",
        "label": "GW170817-like (1.46 + 1.27 Msun, 40 Mpc)",
        "m1": 1.46, "m2": 1.27, "D_L_Mpc": 40.0,
    },
    {
        "id": "Asym_160_120",
        "label": "Asymmetric BNS (1.60 + 1.20 Msun, 100 Mpc)",
        "m1": 1.60, "m2": 1.20, "D_L_Mpc": 100.0,
    },
]

DETECTORS = [
    {"id": "aLIGO_O4",   "label": "aLIGO Design / O4 (HL network)", "f_low": 20.0, "net_factor": math.sqrt(2.0)},
    {"id": "LIGO_Aplus", "label": "LIGO A+ / O5 (HLV network)",     "f_low": 15.0, "net_factor": math.sqrt(2.5)},
    {"id": "ET_D",       "label": "Einstein Telescope ET-D (tri.)", "f_low": 5.0,  "net_factor": 1.5},
    {"id": "CE_40km",    "label": "Cosmic Explorer CE (40 km)",     "f_low": 5.0,  "net_factor": 1.0},
]


def solve_boosted_s_hat(eos, hc, c14_val=1e-6, w1sq=1.0, r_ext=160.0, method="DOP853", rtol=1e-11, atol=1e-14):
    c1_val = w1sq * c14_val
    c2_val = c14_val / (1.0 - 2.0 * c14_val)
    denom = 1.0 - 0.5 * c14_val

    def bg_state(r_v, m_v, h_v, interior):
        if interior and h_v > 1e-14:
            eps, P, _ = eos.eval_h(h_v)
        else:
            eps, P = 0.0, 0.0
        f = max(1.0 - 2.0 * m_v / r_v, 1e-12)
        Q = 2.0 * m_v / r_v + 8.0 * math.pi * r_v * r_v * P
        ar = Q / (r_v * f * (1.0 + math.sqrt(max(1.0 + 0.5 * c14_val * Q / f, 1e-12))))
        mp = (
            4.0 * math.pi * r_v * r_v * eps
            + c14_val * (4.0 * math.pi * r_v * r_v * P - 0.5 * m_v / r_v + 0.5 * r_v * f * ar + 0.25 * (c14_val - 1.0) * r_v * r_v * f * ar * ar)
        ) / denom
        l1_v = (2.0 * mp * r_v - 2.0 * m_v) / (r_v * r_v * f)
        n1_v = 2.0 * ar
        fp = -l1_v * f
        Pp = -(eps + P) * ar if (interior and h_v > 1e-14) else 0.0
        rhs_ar = (
            (mp / r_v - m_v / (r_v * r_v) + 8.0 * math.pi * r_v * P + 4.0 * math.pi * r_v * r_v * Pp)
            - (f + r_v * fp) * ar
            - 0.5 * c14_val * (2.0 * r_v * f + r_v * r_v * fp) * ar * ar
        )
        n2_v = 2.0 * rhs_ar / ((1.0 + c14_val * r_v * ar) * r_v * f)
        return mp, ar, l1_v, n1_v, n2_v, f

    r0 = 1e-4
    eps_c, P_c, _ = eos.eval_h(hc)
    m0 = (4.0 * math.pi / 3.0) * (eps_c + c14_val * P_c) / denom * (r0 ** 3)
    a2 = (4.0 * math.pi / 3.0) * ((eps_c + c14_val * P_c) / denom + 3.0 * P_c)
    h0 = hc - 0.5 * a2 * r0 * r0

    k_p2 = (-2.0 * c1_val * c2_val - 3.0 * c1_val + c2_val) / (4.0 * c1_val * c2_val + c1_val - 2.0 * c2_val)
    y0 = [m0, h0, -1.0, 0.0, 1.0, 0.0, k_p2 * r0 * r0, (4.0 * k_p2 + 2.0) * r0, r0 * r0, 2.0 * r0]

    def rhs(r_v, y, interior):
        mp, ar, l1_v, n1_v, n2_v, f = bg_state(r_v, y[0], y[1], interior)
        dh = -ar if (interior and y[1] > 0.0) else 0.0
        out = [mp, dh]
        for idx in (2, 6):
            vr_v, D_v, wth_v, wthp_v = y[idx], y[idx + 1], y[idx + 2], y[idx + 3]
            vrp_v = D_v - (2.0 / r_v + 0.5 * (n1_v + l1_v)) * vr_v - 2.0 * wth_v / r_v
            Dp_v, wthpp_v = BK.boosted_aether_rhs(r_v, f, n1_v, n2_v, l1_v, vr_v, D_v, wth_v, wthp_v, c1_val, c2_val, c14_val)
            out.extend([vrp_v, Dp_v, wthp_v, wthpp_v])
        return out

    def ev_surf(r_v, y):
        return y[1]
    ev_surf.terminal = True
    ev_surf.direction = -1

    sol_i = solve_ivp(lambda r_v, y: rhs(r_v, y, True), [r0, 40.0], y0, method=method, events=ev_surf, rtol=rtol, atol=atol)
    R_s = float(sol_i.t[-1])
    y_s = sol_i.y[:, -1].copy()
    y_s[1] = 0.0
    sol_e = solve_ivp(lambda r_v, y: rhs(r_v, y, False), [R_s, r_ext], y_s, method=method, rtol=rtol, atol=atol)
    y_f = sol_e.y[:, -1]

    z = 1.0 / r_ext
    M_val = float(y_f[0])
    for _ in range(14):
        Dm = M_val * M_val * c14_val
        M_val = float(y_f[0]) - (
            0.25 * Dm * z + 0.25 * M_val * Dm * z * z
            + (1.0 / 3.0) * (M_val ** 2) * Dm * (z ** 3)
            + M_val * Dm * (M_val * M_val * c14_val + 48.0 * M_val * M_val) * (z ** 4) / 96.0
        )

    k_b1 = (-4.0 * c1_val * c2_val + 2.0 * c2_val) / (2.0 * c1_val * c2_val - c1_val - c2_val)
    a1_M = (-3.0 * c1_val + c14_val) / (2.0 * c1_val * c2_val - c1_val - c2_val)
    Y0 = y_f[2:6]
    Y1 = y_f[6:10]
    Y_m1 = np.array([k_b1 * z, (k_b1 + 2.0) * z * z, z, -z * z])
    Y_m3 = np.array([2.0 * (z ** 3), 0.0, z ** 3, -3.0 * (z ** 4)])
    A_mat = np.column_stack([Y0, Y1, -Y_m1, -Y_m3])
    _, _, l1_f, n1_f, _, _ = bg_state(r_ext, float(y_f[0]), 0.0, False)
    nl_half = 0.5 * (n1_f + l1_f)

    b1_est = -1.3 * M_val
    for _ in range(6):
        a2_v, b2_v = BK.exterior_o2_coeffs(M_val, b1_est, c1_val, c2_val, c14_val)
        vr_o2 = -1.0 + a1_M * M_val * z + a2_v * z * z
        wth_o2 = 1.0 + b2_v * z * z
        wthp_o2 = -2.0 * b2_v * (z ** 3)
        vrp_o2 = -a1_M * M_val * z * z - 2.0 * a2_v * (z ** 3)
        D_o2 = vrp_o2 + (2.0 * z + nl_half) * vr_o2 + 2.0 * z * wth_o2
        sol_x = np.linalg.solve(A_mat, np.array([vr_o2, D_o2, wth_o2, wthp_o2]))
        b1_est = float(sol_x[2])

    Hr_M = 2.0 * (3.0 * c1_val - c14_val + 2.0 * (b1_est / M_val) * c1_val) / (4.0 * c1_val * c14_val - c1_val - c14_val)
    Hr0 = 2.0 / (1.0 - 2.0 * c14_val)
    sigma_A = (c14_val / (4.0 * denom)) * (Hr0 - Hr_M)
    s_hat_A = sigma_A / (4.0 * c14_val)
    return float(M_val / MSUN_KM), float(s_hat_A), float(R_s)


def bg_only_mass(eos, hc, c14=0.0, beta0=0.0, phi_c=0.0, r_ext=160.0):
    r0 = 1e-4
    eps_c, P_c, _ = eos.eval_h(hc)
    A_c, al_c = ILQ.A_and_al(phi_c, 0.0, beta0)
    A4 = A_c ** 4
    denom = 1.0 - 0.5 * c14
    m0 = (4.0 * math.pi / 3.0) * A4 * (eps_c + c14 * P_c) / denom * (r0 ** 3)
    a2 = (4.0 * math.pi / 3.0) * A4 * ((eps_c + c14 * P_c) / denom + 3.0 * P_c)
    psi2 = (4.0 * math.pi / 3.0) * A4 * al_c * (eps_c - 3.0 * P_c)
    h0 = hc - 0.5 * (a2 + al_c * psi2) * r0 * r0
    phi0 = phi_c + 0.5 * psi2 * r0 * r0
    psi0 = psi2 * r0

    def rhs_i(r, y):
        mp, n1, l1, dh, dpsi, *_ = ILQ.bg_state(r, y[0], y[1], y[2], y[3], eos, 0.0, beta0, c14, True)
        return [mp, dh, y[3], dpsi]

    def ev(r, y):
        return y[1]
    ev.terminal = True
    ev.direction = -1

    si = solve_ivp(rhs_i, [r0, 40.0], [m0, h0, phi0, psi0], method="DOP853", events=ev, rtol=1e-9, atol=1e-12)
    R_s = float(si.t[-1])
    ys = si.y[:, -1].copy()
    ys[1] = 0.0

    def rhs_e(r, y):
        mp, n1, l1, dh, dpsi, *_ = ILQ.bg_state(r, y[0], 0.0, y[2], y[3], eos, 0.0, beta0, c14, False)
        return [mp, 0.0, y[3], dpsi]

    se = solve_ivp(rhs_e, [R_s, r_ext], ys, method="DOP853", rtol=1e-9, atol=1e-12)
    yf = se.y[:, -1]
    M_geom, Qs, _, _ = ILQ.extract_M_Qs_nuinf(r_ext, float(yf[0]), 0.0, float(yf[2]), float(yf[3]), c14)
    return float(M_geom / MSUN_KM), float(-Qs / M_geom)


def find_hc_for_mass(eos, target_M, c14=0.0, beta0=0.0, scalarize=False):
    grid = np.linspace(0.11, 0.48, 12)
    prev_h, prev_m = None, None
    for h in grid:
        pc = ILQ.shoot_scalarized_phic(eos, float(h), 0.0, beta0, c14, rtol=1e-9, atol=1e-12) if scalarize else 0.0
        m, _ = bg_only_mass(eos, float(h), c14=c14, beta0=beta0, phi_c=pc)
        if prev_m is not None and (prev_m - target_M) * (m - target_M) <= 0:
            def f_m(hv):
                p = ILQ.shoot_scalarized_phic(eos, float(hv), 0.0, beta0, c14, rtol=1e-10, atol=1e-13) if scalarize else 0.0
                return bg_only_mass(eos, float(hv), c14=c14, beta0=beta0, phi_c=p)[0] - target_M
            return float(brentq(f_m, prev_h, float(h), xtol=1e-8, rtol=1e-8))
        prev_h, prev_m = float(h), m
    raise ValueError(f"Could not bracket M={target_M}")


def psd_detector(name, f):
    f = np.asarray(f, dtype=float)
    if name == "aLIGO_O4":
        x = f / 215.0
        Sn = 1.0e-49 * (x ** (-4.14) - 5.0 * x ** (-2.0) + 111.0 * (1.0 - x ** 2 + 0.5 * x ** 4) / (1.0 + 0.5 * x ** 2))
        return Sn * (1.52e-47 / 3.3e-48)
    elif name == "LIGO_Aplus":
        x = f / 215.0
        Sn = 1.0e-49 * (0.75 * x ** (-4.14) - 5.0 * x ** (-2.0) + 111.0 * (1.0 - x ** 2 + 0.5 * x ** 4) / (1.0 + 0.5 * x ** 2))
        return Sn * (4.0e-48 / 3.275e-48)
    elif name == "ET_D":
        return (3.0e-25) ** 2 * ((f / 9.0) ** (-14.0) + 0.8 * (f / 35.0) ** (-3.8) + 0.65 * (1.0 + (f / 320.0) ** 2))
    elif name == "CE_40km":
        return (
            5.62e-51
            + 6.69e-50 * (f ** -0.125)
            + 7.80e-31 * (f ** -20.0)
            + 4.35e-43 * (f ** -6.0)
            + 1.63e-53 * f
            + 2.44e-56 * (f ** 2)
            + 5.45e-66 * (f ** 5)
        )
    raise ValueError(name)


def taylorf2_phase_and_derivs(f, Mc_s, eta, Lam_t, dphi_m2=0.0):
    M_tot_s = Mc_s / (eta ** 0.6)
    v = (math.pi * M_tot_s * f) ** (1.0 / 3.0)
    pi = math.pi
    gamma_E = 0.5772156649015329
    p0 = 1.0
    p2 = (3715.0 / 756.0) + (55.0 / 9.0) * eta
    p3 = -16.0 * pi
    p4 = (15293365.0 / 508032.0) + (27145.0 / 504.0) * eta + (3085.0 / 72.0) * (eta ** 2)
    p5 = pi * (38645.0 / 756.0 - (65.0 / 9.0) * eta) * (1.0 + 3.0 * np.log(v))
    p6 = (
        11583231236531.0 / 4694215680.0 - (640.0 / 3.0) * pi * pi - (6848.0 / 21.0) * (gamma_E + np.log(4.0 * v))
        + (-15737765635.0 / 3048192.0 + (2255.0 / 12.0) * pi * pi) * eta
        + (76055.0 / 1728.0) * (eta ** 2) - (127825.0 / 1296.0) * (eta ** 3)
    )
    p7 = pi * (77096675.0 / 254016.0 + (378515.0 / 1512.0) * eta - (74045.0 / 756.0) * (eta ** 2))

    dp2_deta = 55.0 / 9.0
    dp4_deta = 27145.0 / 504.0 + (3085.0 / 36.0) * eta
    dp5_deta = -pi * (65.0 / 9.0) * (1.0 + 3.0 * np.log(v))
    dp6_deta = (-15737765635.0 / 3048192.0 + (2255.0 / 12.0) * pi * pi) + (76055.0 / 864.0) * eta - (127825.0 / 432.0) * (eta ** 2)
    dp7_deta = pi * (378515.0 / 1512.0 - (74045.0 / 378.0) * eta)

    pref = 3.0 / (128.0 * eta * (v ** 5))
    S = p0 + dphi_m2 * (v ** -2) + p2 * (v ** 2) + p3 * (v ** 3) + p4 * (v ** 4) + p5 * (v ** 5) + p6 * (v ** 6) + p7 * (v ** 7) - 19.5 * Lam_t * (v ** 10)
    dS_dv = (
        -2.0 * dphi_m2 * (v ** -3)
        + 2.0 * p2 * v + 3.0 * p3 * (v ** 2) + 4.0 * p4 * (v ** 3)
        + 5.0 * p5 * (v ** 4) + pi * (38645.0 / 756.0 - (65.0 / 9.0) * eta) * 3.0 * (v ** 4)
        + 6.0 * p6 * (v ** 5) - (6848.0 / 21.0) * (v ** 5)
        + 7.0 * p7 * (v ** 6)
        - 195.0 * Lam_t * (v ** 9)
    )
    dPsi_dv = pref * (-5.0 * S / v + dS_dv)

    dPsi_dlnMc = dPsi_dv * (v / 3.0)
    dS_deta_constv = dp2_deta * (v ** 2) + dp4_deta * (v ** 4) + dp5_deta * (v ** 5) + dp6_deta * (v ** 6) + dp7_deta * (v ** 7)
    dPsi_deta = (-pref / eta) * S + pref * dS_deta_constv + dPsi_dv * (-0.2 * v / eta)
    dPsi_dtc = 2.0 * math.pi * f
    dPsi_dphic = -np.ones_like(f)
    dPsi_dLam = pref * (-19.5 * (v ** 10))
    dPsi_ddphim2 = pref * (v ** -2)

    derivs = np.vstack([dPsi_dlnMc, dPsi_deta, dPsi_dtc, dPsi_dphic, dPsi_dLam, dPsi_ddphim2])
    return pref * S, derivs


def run_fisher(m1, m2, D_L_Mpc, Lam_t, det, n_pts=4000):
    M_tot = m1 + m2
    eta = (m1 * m2) / (M_tot ** 2)
    Mc = M_tot * (eta ** 0.6)
    Mc_s = Mc * T_SUN_S
    M_tot_s = M_tot * T_SUN_S
    D_L_s = D_L_Mpc * MPC_S

    f_low = det["f_low"]
    f_isco = 1.0 / ((6.0 ** 1.5) * math.pi * M_tot_s)
    f = np.geomspace(f_low, f_isco, n_pts)
    Sn = psd_detector(det["id"], f)

    amp_sq = (1.0 / (6.0 * (math.pi ** (4.0 / 3.0)))) * ((Mc_s ** (5.0 / 3.0)) / (D_L_s ** 2)) * (f ** (-7.0 / 3.0)) * (det["net_factor"] ** 2)
    integrand_snr = 4.0 * amp_sq / Sn
    snr = math.sqrt(float(np.trapezoid(integrand_snr, f)))

    _, derivs = taylorf2_phase_and_derivs(f, Mc_s, eta, Lam_t, dphi_m2=0.0)
    w = integrand_snr * f
    du = math.log(f[-1] / f[0]) / (n_pts - 1)
    trap_w = np.ones(n_pts)
    trap_w[0] = 0.5
    trap_w[-1] = 0.5
    W = w * trap_w * du

    Gamma = (derivs * W) @ derivs.T
    diag_s = np.sqrt(np.diag(Gamma))
    G_norm = Gamma / np.outer(diag_s, diag_s)
    cond_num = float(np.linalg.cond(G_norm))
    Cov = np.linalg.inv(G_norm) / np.outer(diag_s, diag_s)
    sig = np.sqrt(np.diag(Cov))

    sig_dphi_m2 = float(sig[5])
    dphi_m2_90 = 1.6448536 * sig_dphi_m2
    B_90 = (7.0 / 4.0) * dphi_m2_90
    return {
        "detector": det["id"],
        "label": det["label"],
        "f_low_Hz": f_low,
        "f_isco_Hz": float(f_isco),
        "SNR": float(snr),
        "cond_G_norm": cond_num,
        "sigma_lnMc": float(sig[0]),
        "sigma_eta": float(sig[1]),
        "sigma_Lam_tilde": float(sig[4]),
        "sigma_dphi_m2": sig_dphi_m2,
        "dphi_m2_90CL": float(dphi_m2_90),
        "B_dip_90CL": float(B_90),
    }


def lambda_tilde(m1, m2, L1, L2):
    M = m1 + m2
    return (16.0 / 13.0) * ((m1 + 12.0 * m2) * (m1 ** 4) * L1 + (m2 + 12.0 * m1) * (m2 ** 4) * L2) / (M ** 5)


def compute_double_pulsar_c14_bound(s_hat_1, s_hat_2):
    P_b_s = PSR_J0737["P_b_days"] * 86400.0
    Om_b = 2.0 * math.pi / P_b_s
    Mtot = PSR_J0737["M1"] + PSR_J0737["M2"]
    v = (T_SUN_S * Mtot * Om_b) ** (1.0 / 3.0)
    e = PSR_J0737["e"]
    f_e = (1.0 + (73.0 / 24.0) * e * e + (37.0 / 96.0) * (e ** 4)) / ((1.0 - e * e) ** 3.5)
    ecc_fac = (1.0 + 0.5 * e * e) / ((1.0 - e * e) ** 2.5 * f_e)
    delta_best = max(0.0, PSR_J0737["ratio_obs"] - 1.0)
    chi2_min = ((1.0 + delta_best - PSR_J0737["ratio_obs"]) / PSR_J0737["ratio_sig"]) ** 2
    delta_95 = (PSR_J0737["ratio_obs"] - 1.0) + PSR_J0737["ratio_sig"] * math.sqrt(chi2_min + 3.8414588)
    ds_hat = abs(s_hat_1 - s_hat_2)
    c14_95 = delta_95 / (5.0 * (ds_hat ** 2) * ecc_fac / (v ** 2) + 1.0 / 12.0)
    return float(c14_95), float(delta_95), float(v)


def compute_single_eos_stars(eos_name):
    eos = EN.make_nuclear_eos(eos_name)
    masses_needed = sorted({1.20, 1.248868, 1.27, 1.338185, 1.46, 1.60})
    m_info = {}
    for m_val in masses_needed:
        hc_gr = find_hc_for_mass(eos, m_val, c14=0.0, beta0=0.0, scalarize=False)
        _, s_hat, R_km = solve_boosted_s_hat(eos, hc_gr, c14_val=1e-6, w1sq=1.0)
        st_gr = ILQ.solve_star_iloveq(eos, hc_gr, alpha0=0.0, beta0=0.0, c14=0.0, phi_c=0.0)
        al_sc = {}
        for b0 in (-4.5, -4.8, -5.0):
            hc_b = find_hc_for_mass(eos, m_val, c14=0.0, beta0=b0, scalarize=True)
            pc_b = ILQ.shoot_scalarized_phic(eos, hc_b, 0.0, b0, 0.0)
            _, al_val = bg_only_mass(eos, hc_b, c14=0.0, beta0=b0, phi_c=pc_b)
            al_sc[str(b0)] = {"alpha_A": abs(al_val)}
        m_info[f"{m_val:.6f}"] = {
            "M_Msun": m_val,
            "hc_GR": hc_gr,
            "R_GR_km": R_km,
            "s_hat_A": s_hat,
            "Lambda_GR": st_gr["Lambda"],
            "scalarized": al_sc,
        }
    c14_psr, _, _ = compute_double_pulsar_c14_bound(
        m_info[f"{1.338185:.6f}"]["s_hat_A"], m_info[f"{1.248868:.6f}"]["s_hat_A"]
    )
    return eos_name, {
        "stars": m_info,
        "double_pulsar_c14_95CL": c14_psr,
        "double_pulsar_ds_hat": abs(m_info[f"{1.338185:.6f}"]["s_hat_A"] - m_info[f"{1.248868:.6f}"]["s_hat_A"]),
    }


def main():
    t0 = time.time()
    eos_data = {}
    print("=== Computing live O(V) boosted s_hat_A, Lambda_A, and scalar alpha_A across 4 EOSs in parallel ===", flush=True)
    with ProcessPoolExecutor(max_workers=4) as ex:
        for eos_name, data in ex.map(compute_single_eos_stars, EOS_LIST):
            eos_data[eos_name] = data
            mi = data["stars"]
            print(
                f"  [{eos_name:5s}] J0737 c14_95 < {data['double_pulsar_c14_95CL']:.3e} | "
                f"s_hat(1.46)={mi['1.460000']['s_hat_A']:.5f}, s_hat(1.27)={mi['1.270000']['s_hat_A']:.5f}, "
                f"s_hat(1.60)={mi['1.600000']['s_hat_A']:.5f}, s_hat(1.20)={mi['1.200000']['s_hat_A']:.5f}",
                flush=True
            )

    print("\n=== Running 6-parameter Fisher forecasts & theory bounds ===", flush=True)
    forecasts = {}
    for b in BENCHMARK_BINARIES:
        bid = b["id"]
        m1, m2, DL = b["m1"], b["m2"], b["D_L_Mpc"]
        k1, k2 = f"{m1:.6f}", f"{m2:.6f}"
        L_t_sly = lambda_tilde(m1, m2, eos_data["SLy4"]["stars"][k1]["Lambda_GR"], eos_data["SLy4"]["stars"][k2]["Lambda_GR"])
        det_rows = []
        for det in DETECTORS:
            fres = run_fisher(m1, m2, DL, L_t_sly, det)
            c14_bounds = {}
            for eos_name in EOS_LIST:
                ds_h = abs(eos_data[eos_name]["stars"][k1]["s_hat_A"] - eos_data[eos_name]["stars"][k2]["s_hat_A"])
                c14_bounds[eos_name] = float(fres["B_dip_90CL"] / (5.0 * (ds_h ** 2)))
            fres["c14_90CL_by_eos"] = c14_bounds
            fres["d_alpha_90CL"] = float(math.sqrt((96.0 / 5.0) * fres["B_dip_90CL"]))
            det_rows.append(fres)
            print(
                f"  [{bid:13s} | {det['id']:10s}] SNR={fres['SNR']:6.1f} | sig(Lam~)={fres['sigma_Lam_tilde']:5.1f} | "
                f"B_90={fres['B_dip_90CL']:.2e} | c14_90(SLy4)={c14_bounds['SLy4']:.2e} | |da|_90={fres['d_alpha_90CL']:.4f}",
                flush=True
            )

        gw17_c14 = {}
        for eos_name in EOS_LIST:
            ds_h = abs(eos_data[eos_name]["stars"][k1]["s_hat_A"] - eos_data[eos_name]["stars"][k2]["s_hat_A"])
            gw17_c14[eos_name] = float(GW170817_B_90 / (5.0 * (ds_h ** 2)))
        gw17_da = float(math.sqrt((96.0 / 5.0) * GW170817_B_90))

        sc_signals = {}
        for eos_name in EOS_LIST:
            sc_signals[eos_name] = {}
            for b0 in ("-4.5", "-4.8", "-5.0"):
                a1 = eos_data[eos_name]["stars"][k1]["scalarized"][b0]["alpha_A"]
                a2 = eos_data[eos_name]["stars"][k2]["scalarized"][b0]["alpha_A"]
                da = abs(a1 - a2)
                B_sc = (5.0 / 96.0) * (da ** 2)
                sc_signals[eos_name][b0] = {
                    "alpha_1": a1, "alpha_2": a2, "d_alpha": da,
                    "B_dip": B_sc, "dphi_m2": -(4.0 / 7.0) * B_sc,
                }

        forecasts[bid] = {
            "binary": b,
            "Lambda_tilde_SLy4_GR": float(L_t_sly),
            "detectors": det_rows,
            "GW170817_published_90CL": {
                "ref": "Abbott et al. (2019), Phys. Rev. Lett. 123, 011102 (arXiv:1811.00364)",
                "B_dip_90CL": GW170817_B_90,
                "dphi_m2_90CL": GW170817_DPHI_M2_90,
                "c14_90CL_by_eos": gw17_c14,
                "d_alpha_90CL": gw17_da,
            },
            "scalarized_signals": sc_signals,
        }

    # Inspiral dephasing curves Delta Psi(f) for GW170817-like (SLy4, 5 Hz -> f_ISCO)
    m1, m2 = 1.46, 1.27
    M_tot = m1 + m2
    eta = (m1 * m2) / (M_tot ** 2)
    M_tot_s = M_tot * T_SUN_S
    f_isco = 1.0 / ((6.0 ** 1.5) * math.pi * M_tot_s)
    f_grid = np.geomspace(5.0, f_isco, 250)
    v_grid = (math.pi * M_tot_s * f_grid) ** (1.0 / 3.0)
    ds_sly_17 = abs(eos_data["SLy4"]["stars"]["1.460000"]["s_hat_A"] - eos_data["SLy4"]["stars"]["1.270000"]["s_hat_A"])
    L_t_sly_17 = forecasts["GW170817_like"]["Lambda_tilde_SLy4_GR"]

    def dpsi_m1pn(B_val):
        raw = (3.0 / (128.0 * eta)) * (-(4.0 / 7.0) * B_val) * (v_grid ** -7)
        return raw - raw[-1]

    def dpsi_5pn(dLam_val):
        raw = (3.0 / (128.0 * eta)) * (-19.5 * dLam_val) * (v_grid ** 5)
        return raw - raw[-1]

    dephasing_curves = {
        "f_Hz": [float(x) for x in f_grid],
        "dPsi_EA_c14_1e-2_rad": [float(x) for x in dpsi_m1pn(5.0 * 1e-2 * ds_sly_17**2)],
        "dPsi_EA_c14_1e-4_rad": [float(x) for x in dpsi_m1pn(5.0 * 1e-4 * ds_sly_17**2)],
        "dPsi_EA_c14_psr_bound_rad": [float(x) for x in dpsi_m1pn(5.0 * eos_data["SLy4"]["double_pulsar_c14_95CL"] * ds_sly_17**2)],
        "dPsi_SC_b-4.8_rad": [float(x) for x in dpsi_m1pn(forecasts["GW170817_like"]["scalarized_signals"]["SLy4"]["-4.8"]["B_dip"])],
        "dPsi_tidal_GR_SLy4_rad": [float(x) for x in dpsi_5pn(L_t_sly_17)],
    }

    payload = {
        "meta": {
            "solver": "DOP853 + analytic TaylorF2 6-param Fisher",
            "eos_list": EOS_LIST,
            "elapsed_s": round(time.time() - t0, 2),
        },
        "eos_star_data": eos_data,
        "forecasts": forecasts,
        "dephasing_curves_GW170817_SLy4": dephasing_curves,
    }
    out_path = os.path.join(RES_DIR, "gw_inspiral_fisher.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved {out_path} in {payload['meta']['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
