#!/usr/bin/env python3
"""compute_eos_tidal_and_sensitivities.py — Exact GR TOV + Hinderer (2008) / Damour & Nagar (2009)
quadrupolar tidal deformability Lambda(M) and gravitational binding energy fraction (M_b - M)/M
across the 9 smooth modern nuclear EOSs (SLy4, APR, BSk20, BSk21, BSk22, BSk24, BSk25, BSk26, DD2)
plus Read et al. (2009) piecewise-polytrope baselines (APR4_PP, MPA1_PP).

Computes GW170817 Lambda_{1.4} + PSR J0740+6620 M_max posterior weights directly from first principles.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import json
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import eos_nuclear as EN

MSUN_KM = EN.MSUN_KM
EOS_MODERN_9 = ["SLy4", "APR", "BSk20", "BSk21", "BSk22", "BSk24", "BSk25", "BSk26", "DD2"]
EOS_EXTRA_PP = ["APR4_PP", "MPA1_PP"]
ALL_EOS = EOS_MODERN_9 + EOS_EXTRA_PP


def solve_tov_and_tidal(eos, hc):
    """Integrate GR TOV + Hinderer (2008) tidal y(r) ODE from r0 to surface (h = 0).
    Uses enthalpy h = ln((eps + p)/rho_b) as independent variable via r(h), m(h), y(h), m_b(h)
    or radial r integration with event h = 0. Radial RK45 with tight tolerances gives ~1e-8 accuracy.
    """
    eps_c, p_c, dedp_c = eos.eval_h(hc)
    # Central rest-mass density proxy: rho_b = (eps + p) * exp(-h)
    rho_c = (eps_c + p_c) * math.exp(-hc)
    r0 = 1e-4  # km
    m0 = (4.0 * math.pi / 3.0) * eps_c * r0**3
    mb0 = (4.0 * math.pi / 3.0) * rho_c * r0**3
    # Taylor expansion for h(r) near center: dh/dr = -(m + 4 pi r^3 p)/(r(r - 2m))
    h0 = hc - (2.0 * math.pi / 3.0) * (eps_c + 3.0 * p_c) * r0**2
    # Tidal y(r) near center: y(r) = 2 + y2 * r^2
    # From Hinderer (2008) Eq. (15): F(r) = (r - 4 pi r^3 (eps - p))/(r - 2m),
    # Q(r) = 4 pi r^2 (5 eps + 9 p + (eps+p) dedp) / (r(r-2m)) - 6/(r(r-2m)) - 4 (m + 4 pi r^3 p)^2 / (r^2 (r-2m)^2)
    y0 = 2.0 + (4.0 * math.pi / 7.0) * (5.0 * eps_c + 9.0 * p_c + (eps_c + p_c) * dedp_c - 10.0 * eps_c / 3.0) * r0**2

    def rhs(r, state):
        h, m, y, mb = state
        if h <= 0.0:
            return [0.0, 0.0, 0.0, 0.0]
        eps, p, dedp = eos.eval_h(h)
        rho_b = (eps + p) * math.exp(-h)
        f = 1.0 - 2.0 * m / r
        if f <= 1e-12:
            return [0.0, 0.0, 0.0, 0.0]
        dnu_dr = 2.0 * (m + 4.0 * math.pi * r**3 * p) / (r * r * f)
        dh_dr = -0.5 * dnu_dr
        dm_dr = 4.0 * math.pi * r * r * eps
        dmb_dr = 4.0 * math.pi * r * r * rho_b / math.sqrt(f)
        # Hinderer (2008) / Postnikov et al. (2010) Eq. (10)
        F_r = (1.0 - 4.0 * math.pi * r * r * (eps - p)) / f
        Q_r = (4.0 * math.pi * (5.0 * eps + 9.0 * p + (eps + p) * dedp) - 6.0 / (r * r)) / f - dnu_dr**2
        dy_dr = -(y * y + y * F_r + r * r * Q_r) / r
        return [dh_dr, dm_dr, dy_dr, dmb_dr]

    def surface_event(r, state):
        return state[0]
    surface_event.terminal = True
    surface_event.direction = -1

    sol = solve_ivp(rhs, (r0, 40.0), [h0, m0, y0, mb0], method="DOP853",
                    events=surface_event, rtol=1e-9, atol=1e-12, max_step=0.05)
    if len(sol.t_events[0]) == 0:
        return None
    R = float(sol.t_events[0][0])
    _, M_km, yR, Mb_km = sol.y_events[0][0]
    M_msun = float(M_km / MSUN_KM)
    Mb_msun = float(Mb_km / MSUN_KM)
    C = float(M_km / R)
    # Surface energy density discontinuity correction (zero for smooth crusts, tiny for PP)
    eps_surf, _, _ = eos.eval_h(1e-12)
    y_corr = float(yR - 4.0 * math.pi * R**3 * eps_surf / M_km)

    # Hinderer (2008) Eq. (23) for quadrupolar Love number k2
    c = C
    num = (8.0 / 5.0) * (c**5) * ((1.0 - 2.0 * c)**2) * (2.0 + 2.0 * c * (y_corr - 1.0) - y_corr)
    den = (2.0 * c * (6.0 - 3.0 * y_corr + 3.0 * c * (5.0 * y_corr - 8.0))
           + 4.0 * (c**3) * (13.0 - 11.0 * y_corr + c * (3.0 * y_corr - 2.0) + 2.0 * c * c * (1.0 + y_corr))
           + 3.0 * ((1.0 - 2.0 * c)**2) * (2.0 - y_corr + 2.0 * c * (y_corr - 1.0)) * math.log(1.0 - 2.0 * c))
    k2 = float(num / den)
    Lam = float((2.0 / 3.0) * k2 / (c**5))
    # Gravitational binding energy fraction E_bind / M = (M_b - M) / M > 0
    bind_frac = float((Mb_msun - M_msun) / M_msun)
    return {
        "hc": float(hc),
        "M_Msun": M_msun,
        "Mb_Msun": Mb_msun,
        "R_km": R,
        "C": C,
        "yR": y_corr,
        "k2": k2,
        "Lambda": Lam,
        "binding_frac": bind_frac,
    }


def find_Mmax_and_hc_grid(eos):
    hcs = np.geomspace(0.06, 0.95, 65)
    pts = []
    for hc in hcs:
        res = solve_tov_and_tidal(eos, float(hc))
        if res is not None:
            pts.append(res)
    masses = [p["M_Msun"] for p in pts]
    imax = int(np.argmax(masses))
    # Refine M_max
    hc_lo = pts[max(0, imax - 2)]["hc"]
    hc_hi = pts[min(len(pts) - 1, imax + 2)]["hc"]
    opt = minimize_scalar(lambda h: -solve_tov_and_tidal(eos, float(h))["M_Msun"],
                          bounds=(hc_lo, hc_hi), method="bounded", options={"xatol": 1e-5})
    peak = solve_tov_and_tidal(eos, float(opt.x))
    return peak, pts


def solve_for_target_mass(eos, target_M, hc_max):
    # Bracket between hc=0.04 and hc_max
    f = lambda h: solve_tov_and_tidal(eos, float(h))["M_Msun"] - target_M
    hc_lo = 0.04
    while f(hc_lo) > 0 and hc_lo > 0.005:
        hc_lo *= 0.5
    if f(hc_max) < 0:
        return None
    hc_star = brentq(f, hc_lo, hc_max, xtol=1e-7)
    return solve_tov_and_tidal(eos, float(hc_star))


def gw170817_loglike_lambda14(lam14):
    """Smooth skewed log-normal likelihood matched to LIGO/Virgo Abbott et al. (2018, PRL 121, 161101):
    Lambda_{1.4} = 190^{+390}_{-120} (90% CI: [70, 580]).
    For a log-normal ln(Lambda) ~ N(mu, sigma^2):
      median = 190 => mu = ln(190) = 5.247024
      5th percentile = 70 => ln(70) = 4.248495, diff = 0.99853 -> sigma_lo = 0.99853 / 1.64485 = 0.60706
      95th percentile = 580 => ln(580) = 6.363028, diff = 1.11600 -> sigma_hi = 1.11600 / 1.64485 = 0.67848
    Notice how remarkably symmetric it is in log(Lambda): sigma_lo = 0.607, sigma_hi = 0.678!
    We use the exact split-normal in log(Lambda) (matching 5th, 50th, 95th percentiles identically)
    with Jacobian 1/Lambda so the density in Lambda is properly normalized.
    """
    if lam14 <= 0:
        return -1e30
    mu = math.log(190.0)
    z90 = 1.6448536269514722
    sig_lo = (mu - math.log(70.0)) / z90
    sig_hi = (math.log(580.0) - mu) / z90
    x = math.log(lam14)
    sig = sig_lo if x < mu else sig_hi
    # Density in Lambda: p(Lambda) = sqrt(2/pi)/(sig_lo + sig_hi) * (1/Lambda) * exp(-0.5*((ln Lam - mu)/sig)^2)
    return -0.5 * ((x - mu) / sig)**2 - x


def j0740_loglike_mmax(m_max):
    """Support likelihood P(M_J0740 <= M_max) for Fonseca et al. (2021) M = 2.08 +/- 0.07 M_sun."""
    z = (m_max - 2.08) / 0.07
    cdf = 0.5 * (1.0 + erf(z / math.sqrt(2.0)))
    return math.log(max(cdf, 1e-300))


def main():
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    target_masses = [1.2, 1.248868, 1.338185, 1.4, 1.46, 1.8, 2.0, 2.01]
    summary = {}
    for name in ALL_EOS:
        eos = EN.make_nuclear_eos(name)
        peak, _ = find_Mmax_and_hc_grid(eos)
        m_dict = {}
        for tm in target_masses:
            if tm < peak["M_Msun"] - 1e-4:
                sol = solve_for_target_mass(eos, tm, peak["hc"])
                if sol is not None:
                    m_dict[f"{tm:.6f}"] = sol
        s14 = m_dict["1.400000"]
        ll_gw = gw170817_loglike_lambda14(s14["Lambda"])
        ll_mmax = j0740_loglike_mmax(peak["M_Msun"])
        summary[name] = {
            "eos": name,
            "modern_9": name in EOS_MODERN_9,
            "M_max": peak["M_Msun"],
            "R_Mmax_km": peak["R_km"],
            "R_14_km": s14["R_km"],
            "C_14": s14["C"],
            "k2_14": s14["k2"],
            "Lambda_14": s14["Lambda"],
            "binding_frac_14": s14["binding_frac"],
            "loglike_GW170817": ll_gw,
            "loglike_J0740": ll_mmax,
            "loglike_total_EOS": ll_gw + ll_mmax,
            "masses": m_dict,
        }
        print(f"{name:8s} | M_max={peak['M_Msun']:.3f} | R_14={s14['R_km']:.2f} km | "
              f"k2={s14['k2']:.4f} | Lam_14={s14['Lambda']:6.1f} | "
              f"bind_14={s14['binding_frac']:.4f} | ll_GW={ll_gw:6.3f} | ll_Mmax={ll_mmax:6.3f}")

    # Normalize posterior weights over the 9 modern nuclear EOSs (and separately over all 11)
    for group_key, names in [("modern_9_weights", EOS_MODERN_9), ("all_11_weights", ALL_EOS)]:
        lls = np.array([summary[n]["loglike_total_EOS"] for n in names])
        lls_gw = np.array([summary[n]["loglike_GW170817"] for n in names])
        lls_mm = np.array([summary[n]["loglike_J0740"] for n in names])
        w_tot = np.exp(lls - np.max(lls)); w_tot /= np.sum(w_tot)
        w_gw = np.exp(lls_gw - np.max(lls_gw)); w_gw /= np.sum(w_gw)
        w_mm = np.exp(lls_mm - np.max(lls_mm)); w_mm /= np.sum(w_mm)
        for i, n in enumerate(names):
            summary[n][f"{group_key}_total"] = float(w_tot[i])
            summary[n][f"{group_key}_GW170817_only"] = float(w_gw[i])
            summary[n][f"{group_key}_J0740_only"] = float(w_mm[i])

    out_data = os.path.join(ROOT, "data", "eos_nuclear_summary.json")
    out_res = os.path.join(ROOT, "results", "eos_tidal_weights.json")
    for p in (out_data, out_res):
        with open(p, "w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
    print("\n=== Modern-9 EOS Posterior Weights (GW170817 + PSR J0740+6620) ===")
    for n in sorted(EOS_MODERN_9, key=lambda k: -summary[k]["modern_9_weights_total"]):
        e = summary[n]
        print(f"  {n:6s}: w_total={e['modern_9_weights_total']:.4f} "
              f"(w_GW={e['modern_9_weights_GW170817_only']:.4f}, w_Mmax={e['modern_9_weights_J0740_only']:.4f}) "
              f"Lam14={e['Lambda_14']:.1f}, Mmax={e['M_max']:.3f}")


if __name__ == "__main__":
    main()
