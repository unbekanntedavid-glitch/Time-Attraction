#!/usr/bin/env python3
"""nonlinear_massive_tov.py — Exact symbolic derivation & nonlinear relativistic
Einstein-frame TOV + massive scalar BVP solver for TAL massive channels:
  - F2A: Massive Quadratic DEF (A(phi) = exp(beta0 * phi^2 / 2), alpha(phi) = beta0 * phi)
  - F1:  Massive Linear BD     (A(phi) = exp(alpha0 * phi),      alpha(phi) = alpha0)

Units: geometric (G_* = c = 1), lengths in km.
Action (Damour & Esposito-Farese 1993; Ramazanoglu & Pretorius 2016; Doneva & Yazadjiev 2016):
  S = (1 / 16 pi G_*) int d^4x sqrt(-g_*) [ R_* - 2 g_*^{ab} d_a phi d_b phi - V(phi) ]
      + S_m[Psi_m, A(phi)^2 g_*_{ab}],   with V(phi) = 2 m_phi^2 phi^2,  m_phi = 1 / lambda_phi.

Provides TWO independent ODE integration methods (DOP853 + log-r exterior vs Radau + linear-r
exterior) for mandatory cross-validation to < 1e-4 relative agreement.
"""
import math
import os
import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from pathlib import Path
_CODE_DIR = str(Path(__file__).resolve().parent)
if _CODE_DIR not in sys.path:
    sys.path.insert(0, _CODE_DIR)
from common_physics import M_SUN_KM, get_eos_object

EOS_NAMES = ("SLy4", "BSk24", "DD2", "APR")


# =============================================================================
# 1. EXACT SYMPY DERIVATION & VERIFICATION OF EINSTEIN-FRAME MASSIVE TOV ODES
# =============================================================================
def verify_nonlinear_massive_tov_symbolic() -> dict:
    """Symbolically derive and verify the exact Einstein-frame TOV + massive scalar ODEs:
      - Exact cancellation of psi^2 in (nu'/2 - lam')
      - Exact Klein-Gordon flat-space limit (Box phi - m_phi^2 phi = 0)
      - Exact GR limit (phi = 0, psi = 0 => standard TOV)
      - Exact thermodynamic identity rho_0(h) = (eps + p) * exp(-h)
    """
    r, mu, phi, psi, eps, p, mphi, A, alpha = sp.symbols(
        "r mu phi psi eps p mphi A alpha", positive=True, real=True
    )
    V = 2 * mphi**2 * phi**2
    dV = sp.diff(V, phi)

    # Mass function and metric potential ODEs from G^t_t and G^r_r
    dmu_dr = 4 * sp.pi * r**2 * A**4 * eps + sp.Rational(1, 2) * r * (r - 2 * mu) * psi**2 + sp.Rational(1, 4) * r**2 * V
    dnu_dr = (2 * mu + 8 * sp.pi * r**3 * A**4 * p - sp.Rational(1, 2) * r**3 * V) / (r * (r - 2 * mu)) + r * psi**2

    # Metric factor e^{-2 lam} = 1 - 2 mu / r => lam' = (mu' - mu/r) / (r - 2 mu)
    dlam_dr = (dmu_dr - mu / r) / (r - 2 * mu)

    # Compute (1/2) nu' - lam' and verify exact cancellation of psi^2
    half_nu_minus_lam = sp.simplify(sp.Rational(1, 2) * dnu_dr - dlam_dr)
    psi_coeff = sp.simplify(sp.diff(half_nu_minus_lam, psi))

    # Scalar ODE: psi' = -(2/r + nu'/2 - lam') psi + e^{2 lam} [4 pi A^4 alpha (eps - 3 p) + (1/4) V']
    e2lam = r / (r - 2 * mu)
    dpsi_dr = sp.simplify(
        -(2 / r + half_nu_minus_lam) * psi
        + e2lam * (4 * sp.pi * A**4 * alpha * (eps - 3 * p) + sp.Rational(1, 4) * dV)
    )
    # Expected canonical Ramazanoglu-Pretorius / Doneva-Yazadjiev form
    dpsi_expected = (
        4 * sp.pi * r * A**4 / (r - 2 * mu) * (alpha * (eps - 3 * p) + r * psi * (eps - p))
        - 2 * (r - mu) / (r * (r - 2 * mu)) * psi
        + r / (r - 2 * mu) * mphi**2 * phi * (1 + r * phi * psi)
    )
    dpsi_diff = sp.simplify(dpsi_dr - dpsi_expected)

    # Flat-space vacuum limit (mu -> 0, eps -> 0, p -> 0, phi small)
    dpsi_flat = sp.simplify(dpsi_dr.subs({mu: 0, eps: 0, p: 0}).series(phi, 0, 2).removeO())
    flat_expected = -2 * psi / r + mphi**2 * phi
    flat_diff = sp.simplify(dpsi_flat - flat_expected)

    # GR limit (phi -> 0, psi -> 0, A -> 1)
    dmu_gr = sp.simplify(dmu_dr.subs({phi: 0, psi: 0, A: 1}))
    dh_gr = sp.simplify(-sp.Rational(1, 2) * dnu_dr.subs({phi: 0, psi: 0, A: 1}))
    gr_expected_dh = -(mu + 4 * sp.pi * r**3 * p) / (r * (r - 2 * mu))
    gr_diff = sp.simplify(dh_gr - gr_expected_dh)

    # Thermodynamic identity: if dh/dn = (dp/dn)/(eps+p) and d(eps/n) = -p d(1/n),
    # then d/dn [ln((eps+p)/n) - h] == 0 identically.
    n = sp.Symbol("n", positive=True)
    eps_n = sp.Function("eps")(n)
    p_n = sp.Function("p")(n)
    # First law: d(eps)/dn = (eps + p) / n
    d_ln_ratio = sp.diff(sp.log((eps_n + p_n) / n), n)
    dh_dn = sp.diff(p_n, n) / (eps_n + p_n)
    thermo_diff = sp.simplify((d_ln_ratio - dh_dn).subs(sp.diff(eps_n, n), (eps_n + p_n) / n))

    return {
        "psi_sq_cancels_in_half_nu_minus_lam": (psi_coeff == 0),
        "dpsi_matches_ramazanoglu_pretorius": (dpsi_diff == 0),
        "flat_space_yukawa_limit_exact": (flat_diff == 0),
        "gr_tov_limit_exact": (gr_diff == 0 and dmu_gr == 4 * sp.pi * r**2 * eps),
        "baryon_density_identity_exact": (thermo_diff == 0),
        "half_nu_minus_lam_expr": str(half_nu_minus_lam),
        "dpsi_dr_expr": str(dpsi_expected),
    }


# =============================================================================
# 2. COUPLING FUNCTIONS & EXACT INTERIOR/EXTERIOR ODE INTEGRATORS
# =============================================================================
def _coupling_A_alpha(model: str, phi: float, param: float):
    """Return (A(phi), alpha(phi) = d ln A / d phi) for 'DEF' or 'BD'."""
    if model == "DEF":
        # A(phi) = exp(0.5 * beta0 * phi^2), alpha(phi) = beta0 * phi
        arg = 0.5 * param * phi * phi
        arg = max(-50.0, min(50.0, arg))
        return math.exp(arg), param * phi
    elif model == "BD":
        # A(phi) = exp(alpha0 * phi), alpha(phi) = alpha0
        arg = param * phi
        arg = max(-50.0, min(50.0, arg))
        return math.exp(arg), param
    else:
        raise ValueError(f"Unknown model: {model}")


def _integrate_star_and_exterior(
    eos_obj,
    h_c: float,
    phi_c: float,
    model: str,
    param: float,
    lambda_phi_km: float,
    method: str = "DOP853",
    exterior_coord: str = "log_r",
    rtol: float = 1e-7,
    atol: float = 1e-9,
) -> dict:
    """Integrate the exact nonlinear Einstein-frame TOV + massive scalar ODEs from r=0
    through the surface R_* and out into the vacuum exterior to r_max.

    Returns dict with surface and exterior diagnostics, including divergence flag if |phi| > 5.
    """
    mphi = 1.0 / lambda_phi_km if lambda_phi_km < 1e20 else 0.0
    mphi2 = mphi * mphi

    eps_c, p_c, _ = eos_obj.eval_h(h_c)
    A_c, alpha_c = _coupling_A_alpha(model, phi_c, param)
    A4_c = A_c**4
    A3_c = A_c**3
    rho0_c = (eps_c + p_c) * math.exp(-h_c)

    # Regular Taylor expansion at r0 = 1e-4 km
    r0 = 1.0e-4
    mu0 = (4.0 / 3.0) * math.pi * (r0**3) * (A4_c * eps_c + (mphi2 * phi_c * phi_c) / (8.0 * math.pi))
    # phi''(0) = (1/3) * [4 pi A_c^4 alpha_c (eps_c - 3 p_c) + mphi^2 phi_c]
    q0 = 4.0 * math.pi * A4_c * alpha_c * (eps_c - 3.0 * p_c) + mphi2 * phi_c
    phi0 = phi_c + (1.0 / 6.0) * q0 * (r0**2)
    psi0 = (1.0 / 3.0) * q0 * r0
    # h'(r) ~ -[(4pi/3) A4 (eps+3p) - (1/3) mphi^2 phi^2 + (1/3) alpha_c q0] r
    dh_coeff = (4.0 / 3.0) * math.pi * A4_c * (eps_c + 3.0 * p_c) - (1.0 / 3.0) * mphi2 * phi_c * phi_c + (1.0 / 3.0) * alpha_c * q0
    h0 = h_c - 0.5 * dh_coeff * (r0**2)
    mb0 = (4.0 / 3.0) * math.pi * (r0**3) * A3_c * rho0_c

    def rhs_int(r, y):
        mu, h, phi, psi, mb = y
        if h <= 1e-13:
            eps, p, rho0 = 0.0, 0.0, 0.0
        else:
            eps, p, _ = eos_obj.eval_h(h)
            rho0 = (eps + p) * math.exp(-h)
        A, alpha = _coupling_A_alpha(model, phi, param)
        A4 = A * A * A * A
        A3 = A * A * A
        f = r - 2.0 * mu
        if f <= 1e-9 * r:
            f = 1e-9 * r
        dmu = 4.0 * math.pi * r * r * A4 * eps + 0.5 * r * f * psi * psi + 0.5 * r * r * mphi2 * phi * phi
        dnu = (2.0 * mu + 8.0 * math.pi * (r**3) * A4 * p - (r**3) * mphi2 * phi * phi) / (r * f) + r * psi * psi
        dh = -(0.5 * dnu + alpha * psi)
        dpsi = (
            4.0 * math.pi * r * A4 / f * (alpha * (eps - 3.0 * p) + r * psi * (eps - p))
            - 2.0 * (r - mu) / (r * f) * psi
            + (r / f) * mphi2 * phi * (1.0 + r * phi * psi)
        )
        dmb = 4.0 * math.pi * r * r * A3 * rho0 * math.sqrt(r / f)
        return [dmu, dh, psi, dpsi, dmb]

    def surface_ev(r, y):
        return y[1] - 1.0e-10
    surface_ev.terminal = True
    surface_ev.direction = -1

    def div_int_ev(r, y):
        return 5.0 - abs(y[2])
    div_int_ev.terminal = True
    div_int_ev.direction = -1

    sol_int = solve_ivp(
        rhs_int,
        [r0, 35.0],
        [mu0, h0, phi0, psi0, mb0],
        method=method,
        events=[surface_ev, div_int_ev],
        rtol=rtol,
        atol=atol,
        max_step=0.5,
    )

    R_star = float(sol_int.t[-1])
    mu_R = float(sol_int.y[0, -1])
    phi_R = float(sol_int.y[2, -1])
    psi_R = float(sol_int.y[3, -1])
    Mb_km = float(sol_int.y[4, -1])
    A_R, _ = _coupling_A_alpha(model, phi_R, param)
    R_J = A_R * R_star

    # Check if diverged inside star
    if len(sol_int.t_events[1]) > 0 or abs(phi_R) > 4.9:
        return {
            "diverged": True,
            "phi_end": phi_R,
            "R_star_km": R_star,
            "R_J_km": R_J,
            "M_ADM_msun": mu_R / M_SUN_KM,
            "M_b_msun": Mb_km / M_SUN_KM,
            "phi_R": phi_R,
            "psi_R": psi_R,
            "omega_A_km": float("nan"),
            "alpha_NS": float("nan"),
        }

    # GR case (phi_c == 0 and model == 'DEF', or param == 0): no exterior scalar field
    if abs(phi_R) < 1e-15 and abs(psi_R) < 1e-15:
        return {
            "diverged": False,
            "phi_end": 0.0,
            "R_star_km": R_star,
            "R_J_km": R_J,
            "M_ADM_msun": mu_R / M_SUN_KM,
            "M_b_msun": Mb_km / M_SUN_KM,
            "phi_R": 0.0,
            "psi_R": 0.0,
            "omega_A_km": 0.0,
            "alpha_NS": 0.0,
        }

    # Exterior vacuum integration
    # Choose r_max = min(14 * lambda_phi, 1e8 km) for massive, or 1e6 km for massless
    if mphi > 0.0:
        r_max = min(10.0 * lambda_phi_km, 5.0e7)
        r_max = max(r_max, 50.0 * R_star)
    else:
        r_max = 1.0e6

    # Exterior divergence event: |phi| > 5.0
    def div_ext_ev(t, y):
        return 5.0 - abs(y[1])
    div_ext_ev.terminal = True
    div_ext_ev.direction = -1

    if exterior_coord == "log_r":
        def rhs_ext_log(xi, y):
            mu, phi, psi = y
            r = math.exp(xi)
            f = r - 2.0 * mu
            if f <= 1e-9 * r:
                f = 1e-9 * r
            dmu_dr = 0.5 * r * f * psi * psi + 0.5 * r * r * mphi2 * phi * phi
            dpsi_dr = -2.0 * (r - mu) / (r * f) * psi + (r / f) * mphi2 * phi * (1.0 + r * phi * psi)
            return [r * dmu_dr, r * psi, r * dpsi_dr]

        sol_ext = solve_ivp(
            rhs_ext_log,
            [math.log(R_star), math.log(r_max)],
            [mu_R, phi_R, psi_R],
            method=method,
            events=div_ext_ev,
            rtol=rtol,
            atol=atol,
            dense_output=True,
        )
        r_arr = np.exp(sol_ext.t)
    else:
        def rhs_ext_lin(r, y):
            mu, phi, psi = y
            f = r - 2.0 * mu
            if f <= 1e-9 * r:
                f = 1e-9 * r
            dmu_dr = 0.5 * r * f * psi * psi + 0.5 * r * r * mphi2 * phi * phi
            dpsi_dr = -2.0 * (r - mu) / (r * f) * psi + (r / f) * mphi2 * phi * (1.0 + r * phi * psi)
            return [dmu_dr, psi, dpsi_dr]

        sol_ext = solve_ivp(
            rhs_ext_lin,
            [R_star, r_max],
            [mu_R, phi_R, psi_R],
            method=method,
            events=div_ext_ev,
            rtol=rtol,
            atol=atol,
            dense_output=True,
        )
        r_arr = sol_ext.t

    diverged = (len(sol_ext.t_events[0]) > 0)
    mu_end = float(sol_ext.y[0, -1])
    phi_end = float(sol_ext.y[1, -1])
    psi_end = float(sol_ext.y[2, -1])

    # Extract Yukawa scalar charge omega_A from intermediate asymptotic zone:
    # For massive scalar: phi(r) ~ (omega_A / r) * exp(-r / lambda_phi)
    # Use r_ext = min(0.5 * lambda_phi, max(20 * R_star, 200 km)) where 2M/r < 0.03 and
    # growing mode is still exponentially negligible (< 1e-10).
    if not diverged and sol_ext.sol is not None:
        if mphi > 0.0:
            r_ext = min(0.5 * lambda_phi_km, max(20.0 * R_star, 200.0))
            r_ext = min(r_ext, 0.8 * float(r_arr[-1]))
        else:
            r_ext = min(5.0e4, 0.5 * float(r_arr[-1]))
        t_ext = math.log(r_ext) if exterior_coord == "log_r" else r_ext
        mu_e, phi_e, psi_e = sol_ext.sol(t_ext)
        mu_e, phi_e, psi_e = float(mu_e), float(phi_e), float(psi_e)
        if mphi > 0.0:
            # Account for exact Schwarzschild-Yukawa asymptotic r^{-M mphi} factor relative to R_star
            # Wait: standard definition is omega_A = lim r * exp(r / lambda_phi) * phi(r) in the
            # intermediate 2M << r << lambda_phi zone (before the tiny M*mphi*ln(r) shift matters).
            omega_A = r_ext * math.exp(mphi * r_ext) * phi_e
        else:
            # Massless: phi(r) = phi_inf + omega_A / r => omega_A = -r^2 * psi(r)
            omega_A = -(r_ext**2) * psi_e
        M_ADM_km = mu_end
        alpha_NS = -omega_A / M_ADM_km
    else:
        M_ADM_km = mu_end
        omega_A = float("nan")
        alpha_NS = float("nan")

    return {
        "diverged": diverged,
        "phi_end": phi_end,
        "psi_end": psi_end,
        "r_end_km": float(r_arr[-1]),
        "R_star_km": R_star,
        "R_J_km": R_J,
        "M_ADM_msun": M_ADM_km / M_SUN_KM,
        "M_b_msun": Mb_km / M_SUN_KM,
        "phi_R": phi_R,
        "psi_R": psi_R,
        "omega_A_km": omega_A,
        "alpha_NS": alpha_NS,
    }


def _shoot_residual_massive(
    eos_obj, h_c: float, phi_c: float, model: str, param: float,
    lambda_phi_km: float, method: str, exterior_coord: str,
) -> float:
    """Signed shooting residual for massive scalar BVP (vanishes when growing mode == 0).
    Uses bounded tanh(phi_end) so Brent's method stays numerically smooth even when
    phi(r) hits the +/- 5 divergence wall early.
    """
    res = _integrate_star_and_exterior(
        eos_obj, h_c, phi_c, model, param, lambda_phi_km,
        method=method, exterior_coord=exterior_coord,
    )
    return math.tanh(res["phi_end"])


def solve_nonlinear_massive_star(
    eos_obj,
    h_c: float,
    model: str,
    param: float,
    lambda_phi_km: float,
    method: str = "DOP853",
    exterior_coord: str = "log_r",
) -> dict:
    """Solve the full nonlinear relativistic Einstein-frame TOV + massive scalar BVP
    for a given central log-enthalpy h_c.

    For model == 'DEF' (param = beta0 < 0):
      Checks linear stability at small phi_c = 1e-4; if unstable (phi_end < 0), brackets
      and shoots for the exact positive ground-state scalarized branch phi_c > 0.
      If linearly stable, returns the exact GR solution (phi_c = 0, alpha_NS = 0).
    For model == 'BD' (param = alpha0):
      Shoots for the unique phi_c (negative for alpha0 > 0) satisfying phi(infty) = 0.
    """
    if model == "DEF":
        # Check linear instability at tiny phi_c = 1e-5
        r_tiny = _shoot_residual_massive(eos_obj, h_c, 1e-5, "DEF", param, lambda_phi_km, method, exterior_coord)
        if r_tiny >= 0.0:
            # Linearly stable -> GR branch (unscalarized)
            gr = _integrate_star_and_exterior(eos_obj, h_c, 0.0, "DEF", param, lambda_phi_km, method, exterior_coord)
            gr["scalarized"] = False
            gr["phi_c"] = 0.0
            gr["h_c"] = h_c
            gr["model"] = "DEF"
            gr["param"] = param
            gr["lambda_phi_km"] = lambda_phi_km
            return gr

        # Bracket sign change from negative to positive in phi_c > 0
        lo = 1e-5
        hi = 0.05
        r_hi = _shoot_residual_massive(eos_obj, h_c, hi, "DEF", param, lambda_phi_km, method, exterior_coord)
        while r_hi <= 0.0 and hi < 2.0:
            lo = hi
            hi *= 1.8
            r_hi = _shoot_residual_massive(eos_obj, h_c, hi, "DEF", param, lambda_phi_km, method, exterior_coord)
        if r_hi <= 0.0:
            raise RuntimeError(f"Could not bracket DEF scalarized branch for h_c={h_c}, beta0={param}")

        def f_shoot(pc):
            return _shoot_residual_massive(eos_obj, h_c, pc, "DEF", param, lambda_phi_km, method, exterior_coord)

        phi_c_sol = float(brentq(f_shoot, lo, hi, xtol=1e-7, rtol=1e-7, maxiter=60))
        sol = _integrate_star_and_exterior(eos_obj, h_c, phi_c_sol, "DEF", param, lambda_phi_km, method, exterior_coord)
        sol["scalarized"] = True
        sol["phi_c"] = phi_c_sol
        sol["h_c"] = h_c
        sol["model"] = "DEF"
        sol["param"] = param
        sol["lambda_phi_km"] = lambda_phi_km
        return sol

    elif model == "BD":
        if abs(param) < 1e-15:
            gr = _integrate_star_and_exterior(eos_obj, h_c, 0.0, "BD", 0.0, lambda_phi_km, method, exterior_coord)
            gr["scalarized"] = False
            gr["phi_c"] = 0.0
            gr["h_c"] = h_c
            gr["model"] = "BD"
            gr["param"] = 0.0
            gr["lambda_phi_km"] = lambda_phi_km
            return gr

        # For alpha0 > 0, phi_c < 0; bracket symmetrically around -alpha0 * 0.5
        def f_shoot(pc):
            return _shoot_residual_massive(eos_obj, h_c, pc, "BD", param, lambda_phi_km, method, exterior_coord)

        sgn = 1.0 if param > 0 else -1.0
        # At phi_c = 0, source > 0 (for alpha0 > 0) => phi bends up => residual > 0
        hi = 0.0 if sgn > 0 else 0.5 * abs(param)
        lo = -0.5 * abs(param) if sgn > 0 else 0.0
        if sgn > 0:
            while f_shoot(lo) > 0.0 and lo > -2.0:
                lo *= 2.5
        else:
            while f_shoot(hi) < 0.0 and hi < 2.0:
                hi *= 2.5
        phi_c_sol = float(brentq(f_shoot, lo, hi, xtol=1e-7, rtol=1e-7, maxiter=60))
        sol = _integrate_star_and_exterior(eos_obj, h_c, phi_c_sol, "BD", param, lambda_phi_km, method, exterior_coord)
        sol["scalarized"] = True
        sol["phi_c"] = phi_c_sol
        sol["h_c"] = h_c
        sol["model"] = "BD"
        sol["param"] = param
        sol["lambda_phi_km"] = lambda_phi_km
        return sol
    else:
        raise ValueError(f"Unknown model: {model}")


def _find_gr_hc_for_mass(eos_obj, target_mass_msun: float) -> float:
    """Fast GR-only central log-enthalpy finder (no scalar shooting)."""
    def f_gr(hc):
        return _integrate_star_and_exterior(eos_obj, hc, 0.0, "DEF", 0.0, 1e30)["M_ADM_msun"] - target_mass_msun
    h_grid = np.linspace(0.08, 0.78, 22)
    prev_h, prev_val = None, None
    for h in h_grid:
        val = f_gr(float(h))
        if prev_val is not None and prev_val <= 0.0 <= val:
            return float(brentq(f_gr, prev_h, float(h), xtol=1e-6))
        prev_h, prev_val = float(h), val
    raise RuntimeError(f"Could not bracket GR M={target_mass_msun} for {eos_obj.name}")


def solve_for_target_mass(
    eos_obj,
    target_mass_msun: float,
    model: str,
    param: float,
    lambda_phi_km: float,
    method: str = "DOP853",
    exterior_coord: str = "log_r",
) -> dict:
    """Find central log-enthalpy h_c giving target ADM mass M_ADM = target_mass_msun."""
    if model == "DEF" and abs(param) < 1e-15:
        hc_gr = _find_gr_hc_for_mass(eos_obj, target_mass_msun)
        return solve_nonlinear_massive_star(eos_obj, hc_gr, "DEF", 0.0, 1e30, method=method, exterior_coord=exterior_coord)

    def f_mass(hc):
        return solve_nonlinear_massive_star(
            eos_obj, hc, model, param, lambda_phi_km, method=method, exterior_coord=exterior_coord
        )["M_ADM_msun"] - target_mass_msun

    hc_gr = _find_gr_hc_for_mass(eos_obj, target_mass_msun)
    lo = max(0.06, 0.85 * hc_gr)
    hi = min(0.85, 1.15 * hc_gr)
    f_lo = f_mass(lo)
    f_hi = f_mass(hi)
    for _ in range(6):
        if f_lo <= 0.0 <= f_hi:
            hc_sol = float(brentq(f_mass, lo, hi, xtol=1e-4))
            return solve_nonlinear_massive_star(
                eos_obj, hc_sol, model, param, lambda_phi_km, method=method, exterior_coord=exterior_coord
            )
        if f_lo > 0.0:
            hi, f_hi = lo, f_lo
            lo = max(0.05, lo * 0.75)
            f_lo = f_mass(lo)
        elif f_hi < 0.0:
            lo, f_lo = hi, f_hi
            hi = min(0.92, hi * 1.25)
            f_hi = f_mass(hi)
    raise RuntimeError(f"Could not bracket M_ADM={target_mass_msun} Msun for {eos_obj.name}, {model}({param})")


def solve_gr_at_baryonic_mass(eos_obj, target_mb_msun: float) -> dict:
    """Find the GR star (phi=0) with exact baryonic mass M_b = target_mb_msun
    for computing the exact binding-energy difference Delta E_b = M_ADM,GR - M_ADM,scal at fixed M_b.
    """
    def f_mb(hc):
        return _integrate_star_and_exterior(eos_obj, hc, 0.0, "DEF", 0.0, 1e30)["M_b_msun"] - target_mb_msun

    h_grid = np.linspace(0.08, 0.75, 28)
    prev_h, prev_val = None, None
    for h in h_grid:
        val = f_mb(float(h))
        if prev_val is not None and prev_val <= 0.0 <= val:
            hc_sol = float(brentq(f_mb, prev_h, float(h), xtol=1e-7))
            return _integrate_star_and_exterior(eos_obj, hc_sol, 0.0, "DEF", 0.0, 1e30)
        prev_h, prev_val = float(h), val
    raise RuntimeError(f"Could not bracket GR M_b={target_mb_msun} Msun for {eos_obj.name}")


def find_m_max(eos_obj, model: str, param: float, lambda_phi_km: float) -> dict:
    """Compute maximum stable ADM mass M_max for a given EOS and model parameters."""
    h_grid = np.linspace(0.35, 0.90, 18)
    best = None
    best_idx = -1
    vals = []
    for i, h in enumerate(h_grid):
        try:
            s = solve_nonlinear_massive_star(eos_obj, float(h), model, param, lambda_phi_km)
            vals.append((float(h), s))
            if best is None or s["M_ADM_msun"] > best["M_ADM_msun"]:
                best = s
                best_idx = i
        except Exception:
            break
    # Refine around peak with golden-section search
    lo = vals[max(0, best_idx - 1)][0]
    hi = vals[min(len(vals) - 1, best_idx + 1)][0]
    gr_phi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(14):
        m1 = hi - gr_phi * (hi - lo)
        m2 = lo + gr_phi * (hi - lo)
        s1 = solve_nonlinear_massive_star(eos_obj, m1, model, param, lambda_phi_km)
        s2 = solve_nonlinear_massive_star(eos_obj, m2, model, param, lambda_phi_km)
        if s1["M_ADM_msun"] < s2["M_ADM_msun"]:
            lo = m1
            best = s2
        else:
            hi = m2
            best = s1
    return best


def cross_validate_two_methods(eos_name: str = "SLy4") -> dict:
    """Mandatory independent 2-method cross-validation:
      Method A: DOP853 + log_r exterior
      Method B: Radau  + linear_r exterior
    Tests both F2A (DEF, beta0=-4.55, lambda=5000 km, M=1.80 Msun) and
    F1 (BD, alpha0=sqrt(5e-4), lambda=5000 km, M=1.40 Msun).
    """
    eos = get_eos_object(eos_name)
    # 1. F2A scalarized 1.80 Msun star
    s_a_def = solve_for_target_mass(eos, 1.80, "DEF", -4.55, 5000.0, method="DOP853", exterior_coord="log_r")
    s_b_def = solve_nonlinear_massive_star(eos, s_a_def["h_c"], "DEF", -4.55, 5000.0, method="Radau", exterior_coord="lin_r")
    rel_def = {
        "M_ADM": abs(s_a_def["M_ADM_msun"] - s_b_def["M_ADM_msun"]) / s_a_def["M_ADM_msun"],
        "R_J": abs(s_a_def["R_J_km"] - s_b_def["R_J_km"]) / s_a_def["R_J_km"],
        "M_b": abs(s_a_def["M_b_msun"] - s_b_def["M_b_msun"]) / s_a_def["M_b_msun"],
        "alpha_NS": abs(s_a_def["alpha_NS"] - s_b_def["alpha_NS"]) / max(abs(s_a_def["alpha_NS"]), 1e-12),
        "phi_c": abs(s_a_def["phi_c"] - s_b_def["phi_c"]) / max(abs(s_a_def["phi_c"]), 1e-12),
    }

    # 2. F1 massive BD 1.40 Msun star
    alpha0 = math.sqrt(5.0e-4)
    s_a_bd = solve_for_target_mass(eos, 1.40, "BD", alpha0, 5000.0, method="DOP853", exterior_coord="log_r")
    s_b_bd = solve_nonlinear_massive_star(eos, s_a_bd["h_c"], "BD", alpha0, 5000.0, method="Radau", exterior_coord="lin_r")
    rel_bd = {
        "M_ADM": abs(s_a_bd["M_ADM_msun"] - s_b_bd["M_ADM_msun"]) / s_a_bd["M_ADM_msun"],
        "R_J": abs(s_a_bd["R_J_km"] - s_b_bd["R_J_km"]) / s_a_bd["R_J_km"],
        "M_b": abs(s_a_bd["M_b_msun"] - s_b_bd["M_b_msun"]) / s_a_bd["M_b_msun"],
        "alpha_NS": abs(s_a_bd["alpha_NS"] - s_b_bd["alpha_NS"]) / max(abs(s_a_bd["alpha_NS"]), 1e-12),
        "phi_c": abs(s_a_bd["phi_c"] - s_b_bd["phi_c"]) / max(abs(s_a_bd["phi_c"]), 1e-12),
    }

    # 3. Massless monotonicity check: alpha_NS(lambda) increases monotonically with lambda_phi
    lams = [200.0, 1000.0, 5000.0, 50000.0, 1.0e8]
    a_seq = [abs(solve_nonlinear_massive_star(eos, s_a_def["h_c"], "DEF", -4.55, lm)["alpha_NS"]) for lm in lams]
    monotone = all(a_seq[i + 1] >= a_seq[i] - 1e-7 for i in range(len(a_seq) - 1))

    return {
        "eos": eos_name,
        "def_1p8_dop853": s_a_def,
        "def_1p8_radau": s_b_def,
        "def_rel_diff": rel_def,
        "def_max_rel_diff": max(rel_def.values()),
        "bd_1p4_dop853": s_a_bd,
        "bd_1p4_radau": s_b_bd,
        "bd_rel_diff": rel_bd,
        "bd_max_rel_diff": max(rel_bd.values()),
        "lambda_monotonicity_km": lams,
        "lambda_monotonicity_abs_alpha": a_seq,
        "lambda_monotonicity_pass": monotone,
    }


if __name__ == "__main__":
    sym = verify_nonlinear_massive_tov_symbolic()
    print("Symbolic verification:", sym)
    cv = cross_validate_two_methods("SLy4")
    print("DEF 1.8 Msun (beta0=-4.55, lam=5000 km):",
          f"phi_c={cv['def_1p8_dop853']['phi_c']:.6f}",
          f"alpha_NS={cv['def_1p8_dop853']['alpha_NS']:.6f}",
          f"R_J={cv['def_1p8_dop853']['R_J_km']:.4f} km",
          f"max_rel_diff={cv['def_max_rel_diff']:.2e}")
    print("BD  1.4 Msun (alpha0^2=5e-4, lam=5000 km):",
          f"phi_c={cv['bd_1p4_dop853']['phi_c']:.6f}",
          f"alpha_NS={cv['bd_1p4_dop853']['alpha_NS']:.6f}",
          f"R_J={cv['bd_1p4_dop853']['R_J_km']:.4f} km",
          f"max_rel_diff={cv['bd_max_rel_diff']:.2e}")
    print("Lambda monotonicity:", list(zip(cv["lambda_monotonicity_km"], [round(x, 5) for x in cv["lambda_monotonicity_abs_alpha"]])),
          "PASS:", cv["lambda_monotonicity_pass"])
