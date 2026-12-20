#!/usr/bin/env python3
"""Module B (Solver A): Slowly-rotating O(chi) vacuum black holes in luminal
TAL-Einstein-Aether gravity (c13 = 0, alpha2 = 0, s1^2 = c1/c14 >= 1).

Solves:
  1. Exact static TAL-EA BH background (e, f, a) from r_UH < r_s1 <= r_MH to r_max
  2. Exact decoupled 2nd-order linear BVP for the aether twist La(r):
       P2(r) La'' + P1(r) La' + P0(r) La = SJ(r) J
     with regularity at the spin-1 horizon r_s1 (where P2(r_s1) = 0) and
     asymptotic Robin condition at r_max, using TWO independent numerical methods:
       - Method 1: DOP853 linear superposition shooting from r_s1 + delta
       - Method 2: Global Lobatto IIIA collocation (scipy.integrate.solve_bvp)
  3. Exact frame-dragging profile Om(r) via the conserved first integral
       Om'(r) = -6 J f(r) / r^4 + 2 c14 u_v'(r) La(r)
  4. Physical O(chi) observables: frame-dragging ratios, prograde/retrograde ISCO
     shifts, Novikov-Thorne radiative efficiency, and equatorial EHT shadow centroid.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp, solve_bvp
from scipy.interpolate import CubicSpline, make_interp_spline
from scipy.optimize import brentq

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODE_DIR = os.path.join(ROOT, "code")
RES_DIR = os.path.join(ROOT, "results")
sys.path.insert(0, CODE_DIR)

import tal_bh_bg_kernels as BG
import tal_bh_rot_axial_kernels as RK


# =============================================================================
# 1. Standalone static TAL-EA BH background solver (regular at r_MH = 1)
# =============================================================================

def horizon_bc(a0, c14):
    """Solve exact horizon regularity P_reg=0 & Hamiltonian constraint EL_f=0 at r=1, e=0, f=1."""
    if c14 == 0.0:
        return 1.0, -1.0 / (2.0 * a0)
    c4 = c14**2
    c3 = 12.0 * a0 * c14 - 8.0 * a0
    c2 = (
        4.0 * a0**4 * c14**2 - 16.0 * a0**4 * c14 + 8.0 * a0**4
        + 14.0 * a0**2 * c14 - 4.0 * a0**2
    )
    c1 = -8.0 * a0**5 * c14 + 8.0 * a0**3 * c14
    c0 = (
        4.0 * a0**8 * c14**2 - 8.0 * a0**8 * c14 + 4.0 * a0**8
        - 4.0 * a0**6 * c14 + 2.0 * a0**4 * c14
    )
    roots = np.roots([c4, c3, c2, c1, c0])
    real_roots = [rt.real for rt in roots if abs(rt.imag) < 1e-8 and rt.real > 0.0]
    best = None
    best_dist = 1e99
    for X in real_roots:
        e1 = X / (a0**3)
        a1 = -a0 * (-X * c14 + 2.0 * X + 2.0 * a0**3 * c14 - 2.0 * a0**3) / (c14 * (X + a0))
        res_ham = abs(BG.hamiltonian_constraint(1.0, 0.0, e1, 1.0, a0, a1, c14))
        if res_ham < 1e-8 and abs(e1 - 1.0) < best_dist:
            best_dist = abs(e1 - 1.0)
            best = (float(e1), float(a1))
    if best is None:
        raise RuntimeError(f"No physical horizon root found for a0={a0}, c14={c14}")
    return best


def solve_static_background(c14, r_max=200.0, r_in_min=0.58):
    """Solve static spherically symmetric TAL-EA BH in units r_MH = 1, then
    normalize ADM mass M = 1 and return smooth CubicSplines for (e, f, a)
    and their derivatives on [r_min, r_max_M]."""
    delta = 1e-5

    def shoot_out(a0, c14_val, r_end=r_max):
        e1, a1 = horizon_bc(a0, c14_val)
        f1, e2, a2 = BG.horizon_lhopital(a0, e1, a1, c14_val)
        y0 = [
            e1 * delta + 0.5 * e2 * delta**2,
            e1 + e2 * delta,
            1.0 + f1 * delta,
            a0 + a1 * delta + 0.5 * a2 * delta**2,
            a1 + a2 * delta,
        ]

        def rhs(r, y):
            e, ep, f, a, ap = y
            if a <= 1e-6 or f <= 1e-6 or abs(e) < 1e-15:
                return [0.0, 0.0, 0.0, 0.0, 0.0]
            epp, app, fp = BG.ode_rhs(r, e, ep, f, a, ap, c14_val)
            return [ep, epp, fp, ap, app]

        def stop_bad(r, y):
            return min(y[3] - 0.05, y[2] - 0.05, 50.0 - abs(y[3]))
        stop_bad.terminal = True

        sol = solve_ivp(rhs, (1.0 + delta, r_end), y0, method="DOP853",
                        rtol=1e-11, atol=1e-13, events=stop_bad, max_step=2.0, dense_output=True)
        return sol

    c14_eff = 1e-7 if c14 == 0.0 else float(c14)

    def asym_residual(a0, r_end):
        sol = shoot_out(a0, c14_eff, r_end=r_end)
        if sol.t[-1] < r_end * 0.99:
            return 1e3 * (1.0 if sol.y[3, -1] > 1.0 else -1.0)
        e_end, a_end = sol.y[0, -1], sol.y[3, -1]
        return e_end * a_end**2 - 1.0

    a_guess = 1.454 + 0.49 * c14_eff
    lo, hi = a_guess - 0.05, a_guess + 0.05
    for r_stage in [15.0, 50.0, r_max]:
        while asym_residual(lo, r_stage) * asym_residual(hi, r_stage) > 0:
            lo -= 0.05
            hi += 0.05
        a0_star = brentq(lambda x: asym_residual(x, r_stage), lo, hi, xtol=1e-13, rtol=1e-13)
        lo, hi = a0_star - 0.02, a0_star + 0.02

    sol_out = shoot_out(a0_star, c14_eff, r_end=r_max)
    e1, a1 = horizon_bc(a0_star, c14_eff)
    f1, e2, a2 = BG.horizon_lhopital(a0_star, e1, a1, c14_eff)
    ep0, ap0, fp0 = e1, a1, f1

    # Integrate inward from 1 - delta down to r_UH (where e*a^2 = -1) - margin
    y0_in = [
        -e1 * delta + 0.5 * e2 * delta**2,
        e1 - e2 * delta,
        1.0 - f1 * delta,
        a0_star - a1 * delta + 0.5 * a2 * delta**2,
        a1 - a2 * delta,
    ]

    def rhs_in(r, y):
        e, ep, f, a, ap = y
        if a <= 1e-6 or f <= 1e-6 or abs(e) < 1e-15:
            return [0.0, 0.0, 0.0, 0.0, 0.0]
        epp, app, fp = BG.ode_rhs(r, e, ep, f, a, ap, c14_eff)
        return [ep, epp, fp, ap, app]

    def hit_uh_margin(r, y):
        return y[0] * y[3]**2 + 1.08  # stop slightly inside r_UH (e*a^2 = -1)
    hit_uh_margin.terminal = True

    sol_in = solve_ivp(rhs_in, (1.0 - delta, r_in_min), y0_in, method="DOP853",
                       rtol=1e-11, atol=1e-13, events=hit_uh_margin, max_step=0.02, dense_output=True)

    # Rescale time so e(inf) = 1, f(inf) = 1, and radial coordinate so M = 1!
    e_inf = sol_out.y[0, -1] / (1.0 - sol_out.t[-1] * sol_out.y[1, -1] / (sol_out.y[0, -1] + sol_out.t[-1] * sol_out.y[1, -1]))
    # Even more accurate ADM mass from r^2 * e'(r) / (2 * e_inf) at r_max:
    r_end = sol_out.t[-1]
    e_end, ep_end, f_end = sol_out.y[0, -1], sol_out.y[1, -1], sol_out.y[2, -1]
    # Since e(r) = e_inf * (1 - 2M/r + O(1/r^3)), e + r*ep = e_inf + O(1/r^3)!
    e_inf = e_end + r_end * ep_end
    f_inf = f_end
    M_code = r_end**2 * ep_end / (2.0 * e_inf)

    # Rescaling: v_phys = sqrt(e_inf) * v, r_phys = r / M_code (so M_phys = 1),
    # e_phys = e / e_inf, f_phys = f / f_inf? Wait: check metric invariance!
    # ds^2 = -e dv^2 + 2 f dv dr + r^2 dOm^2
    # If v = v_phys / sqrt(e_inf), r = M_code * r_phys:
    # ds^2 / M_code^2 = -(e/e_inf) (dv_phys/M_code)^2 + 2 (f / sqrt(e_inf)) (dv_phys/M_code) dr_phys + r_phys^2 dOm^2!
    # Wait: at infinity, f_inf / sqrt(e_inf) MUST equal 1! Let's verify:
    f_scale = math.sqrt(e_inf)  # f_phys = f / f_scale -> 1 at infinity!
    a_scale = math.sqrt(e_inf)  # u^v_phys = sqrt(e_inf) * a -> 1 at infinity!

    # Sample dense_output on a clean smooth grid with NO tiny knot cluster at r_MH!
    r_in_code = np.linspace(sol_in.t[-1], 1.0 - 2e-3, 180)
    y_in = sol_in.sol(r_in_code)
    r_out_code = np.concatenate([
        np.linspace(1.0 + 2e-3, 4.0, 400),
        np.geomspace(4.02, sol_out.t[-1], 1600),
    ])
    y_out = sol_out.sol(r_out_code)

    r_MH = 1.0 / M_code
    r_all = np.concatenate([r_in_code / M_code, [r_MH], r_out_code / M_code])
    e_all = np.concatenate([y_in[0] / e_inf, [0.0], y_out[0] / e_inf])
    ep_all = np.concatenate([y_in[1] * (M_code / e_inf), [ep0 * M_code / e_inf], y_out[1] * (M_code / e_inf)])
    f_all = np.concatenate([y_in[2] / f_scale, [1.0 / f_scale], y_out[2] / f_scale])
    a_all = np.concatenate([y_in[3] * a_scale, [a0_star * a_scale], y_out[3] * a_scale])
    ap_all = np.concatenate([y_in[4] * (M_code * a_scale), [ap0 * M_code * a_scale], y_out[4] * (M_code * a_scale)])

    # For exact c14 == 0, enforce exact Schwarzschild metric e = 1 - 2/r, f = 1
    if c14 == 0.0:
        r_MH = 2.0
        e_all = 1.0 - 2.0 / r_all
        ep_all = 2.0 / r_all**2
        f_all = np.ones_like(r_all)

    spl_e = make_interp_spline(r_all, e_all, k=5)
    spl_ep = make_interp_spline(r_all, ep_all, k=5)
    spl_f = make_interp_spline(r_all, f_all, k=5)
    spl_a = make_interp_spline(r_all, a_all, k=5)
    spl_ap = make_interp_spline(r_all, ap_all, k=5)

    # Locate universal horizon r_UH where e*a^2 = -1
    r_UH = brentq(lambda rv: float(spl_e(rv) * spl_a(rv)**2 + 1.0), r_all[0] + 1e-4, r_MH)

    # Locate photon sphere r_ph and shadow radius b_crit
    r_ph = brentq(lambda rv: float(rv * spl_ep(rv) - 2.0 * spl_e(rv)), r_MH * 1.1, r_MH * 2.5)
    b_crit = r_ph / math.sqrt(float(spl_e(r_ph)))

    return {
        "c14": c14,
        "r_MH": r_MH,
        "r_UH": r_UH,
        "r_ph": r_ph,
        "b_crit": b_crit,
        "r_min": float(r_all[0]),
        "r_max": float(r_all[-1]),
        "f_inf_err": abs(f_inf / f_scale - 1.0),
        "a0_horizon": float(a0_star * a_scale),
        "spl_e": spl_e,
        "spl_ep": spl_ep,
        "spl_f": spl_f,
        "spl_a": spl_a,
        "spl_ap": spl_ap,
        "r_grid": r_all,
    }


def eval_bg(bg, r):
    """Evaluate (e, ep, epp, f, fp, fpp, a, ap, app) at scalar or array r."""
    e = bg["spl_e"](r)
    ep = bg["spl_ep"](r)
    epp = bg["spl_ep"](r, 1)
    f = bg["spl_f"](r)
    fp = bg["spl_f"](r, 1)
    fpp = bg["spl_f"](r, 2)
    a = bg["spl_a"](r)
    ap = bg["spl_ap"](r)
    app = bg["spl_ap"](r, 1)
    return e, ep, epp, f, fp, fpp, a, ap, app


# =============================================================================
# 2. Slow-rotation O(chi) BVP solvers (Method 1: DOP853 shooting, Method 2: BVP)
# =============================================================================
def solve_slow_rotation_pair(bg, s1_sq):
    """Solve coupled O(chi) aether-twist La(r) and frame-dragging Om(r) per unit chi (J = 1, M = 1)
    using BOTH Method 1 (DOP853 linear superposition) and Method 2 (Lobatto IIIA collocation)."""
    c14 = bg["c14"]
    s1 = math.sqrt(s1_sq)
    c1 = s1_sq * c14

    # Locate spin-1 horizon r_s1 where e*a^2 = -(s1 - 1)/(s1 + 1)
    x_s1 = -(s1 - 1.0) / (s1 + 1.0)
    if abs(s1 - 1.0) < 1e-12:
        r_s1 = bg["r_MH"]
    else:
        r_s1 = brentq(lambda rv: float(bg["spl_e"](rv) * bg["spl_a"](rv)**2 - x_s1),
                      bg["r_UH"] + 1e-5, bg["r_MH"])

    if c14 == 0.0:
        # Exact Kerr limit (Om = 2/r^3) + test-aether twist solved at c14_test -> 0
        # Note: in La ODE, P2, P1, P0, SJ are all proportional to c14!
        # Let's solve the c14 -> 0 test-aether twist using c14_t = 1e-8 (with c1 = s1^2 * c14_t),
        # while Om'(r) = -6 / r^4 (exact Kerr) because 2*c14*uv_p*La = 0 at c14 = 0!
        c14_ode = 1e-8
        c1_ode = s1_sq * c14_ode
    else:
        c14_ode = c14
        c1_ode = c1

    r_max = min(bg["r_max"] * 0.95, 160.0)
    delta = 1e-4  # offset from singular point r_s1

    def coeffs_at(rv):
        e, ep, epp, f, fp, fpp, a, ap, app = eval_bg(bg, rv)
        P2, P1, P0, SJ, uv_p = RK.slow_rot_ode_coeffs(
            float(rv), float(e), float(ep), float(epp), float(f), float(fp),
            float(a), float(ap), float(app), c14_ode, c1_ode
        )
        return P2, P1, P0, SJ, uv_p

    # Exact 2nd-order Frobenius expansion at r_s1 for arbitrary La(r_s1) = La0 and J_flag in {0, 1}
    P2_0, P1_0, P0_0, SJ_0, _ = coeffs_at(r_s1)
    # Numerical derivative of P2, P1, P0, SJ at r_s1 for O(delta^2) Frobenius term
    h_fd = 1e-5
    P2_p, P1_p, P0_p, SJ_p, _ = coeffs_at(r_s1 + h_fd)
    P2_m, P1_m, P0_m, SJ_m, _ = coeffs_at(r_s1 - h_fd)
    dP2 = (P2_p - P2_m) / (2 * h_fd)
    dP1 = (P1_p - P1_m) / (2 * h_fd)
    dP0 = (P0_p - P0_m) / (2 * h_fd)
    dSJ = (SJ_p - SJ_m) / (2 * h_fd)

    def frobenius_ic(La0, J_val):
        Lap0 = (SJ_0 * J_val - P0_0 * La0) / P1_0
        Lapp0 = (dSJ * J_val - (dP1 + P0_0) * Lap0 - dP0 * La0) / (dP2 + P1_0)
        return [La0 + Lap0 * delta + 0.5 * Lapp0 * delta**2, Lap0 + Lapp0 * delta]

    # --- METHOD 1: DOP853 linear superposition shooting ---
    def ode_rhs(rv, y, J_val):
        P2, P1, P0, SJ, _ = coeffs_at(rv)
        return [y[1], (SJ * J_val - P1 * y[1] - P0 * y[0]) / P2]

    sol_p = solve_ivp(lambda rv, y: ode_rhs(rv, y, 1.0), (r_s1 + delta, r_max),
                      frobenius_ic(0.0, 1.0), method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
    sol_h = solve_ivp(lambda rv, y: ode_rhs(rv, y, 0.0), (r_s1 + delta, r_max),
                      frobenius_ic(1.0, 0.0), method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)

    # Asymptotic Robin BC at r_max: r*La' + 3*La = -3/(2*s1^2 * r^4)
    rhs_bc = -1.5 / (s1_sq * r_max**4)
    res_p = r_max * sol_p.y[1, -1] + 3.0 * sol_p.y[0, -1]
    res_h = r_max * sol_h.y[1, -1] + 3.0 * sol_h.y[0, -1]
    La0_m1 = (rhs_bc - res_p) / res_h

    r_eval = np.geomspace(r_s1 + delta, r_max, 1600)
    La_m1 = sol_p.sol(r_eval)[0] + La0_m1 * sol_h.sol(r_eval)[0]
    Lap_m1 = sol_p.sol(r_eval)[1] + La0_m1 * sol_h.sol(r_eval)[1]

    # --- METHOD 2: Global Lobatto IIIA collocation (scipy.integrate.solve_bvp) ---
    # Transform to log-radius s = ln(r / r_s1) so grid resolves horizon and tail uniformly
    r_init = np.geomspace(r_s1 + delta, r_max, 1600)
    s_init = np.log(r_init / r_s1)

    def bvp_ode(s_arr, y):
        rv = r_s1 * np.exp(s_arr)
        out = np.empty_like(y)
        for i in range(len(rv)):
            P2, P1, P0, SJ, _ = coeffs_at(rv[i])
            # d/ds = r d/dr => dLa/ds = r * La', d(La')/ds = r * La''
            out[0, i] = rv[i] * y[1, i]
            out[1, i] = rv[i] * (SJ - P1 * y[1, i] - P0 * y[0, i]) / P2
        return out

    # Regularity BC at s0 (r = r_s1 + delta): y[1] - Lap(y[0]) = 0 using Frobenius relation
    # Using exact linear relation from frobenius_ic:
    ic_p = frobenius_ic(0.0, 1.0)
    ic_h = frobenius_ic(1.0, 0.0)
    # y0(La0) = ic_p[0] + La0 * ic_h[0], y1(La0) = ic_p[1] + La0 * ic_h[1]
    # => y1 - ic_p[1] - (ic_h[1]/ic_h[0]) * (y0 - ic_p[0]) = 0
    slope_bc0 = ic_h[1] / ic_h[0]
    const_bc0 = ic_p[1] - slope_bc0 * ic_p[0]

    def bvp_bc(ya, yb):
        return np.array([
            ya[1] - (slope_bc0 * ya[0] + const_bc0),
            r_max * yb[1] + 3.0 * yb[0] - rhs_bc,
        ])

    y_guess = np.vstack([
        sol_p.sol(r_init)[0] + La0_m1 * sol_h.sol(r_init)[0],
        sol_p.sol(r_init)[1] + La0_m1 * sol_h.sol(r_init)[1],
    ])
    bvp_sol = solve_bvp(bvp_ode, bvp_bc, s_init, y_guess, tol=1e-8, max_nodes=6000)
    assert bvp_sol.success, f"BVP failed for c14={c14}, s1^2={s1_sq}: {bvp_sol.message}"

    s_eval = np.log(r_eval / r_s1)
    La_m2 = bvp_sol.sol(s_eval)[0]
    max_La_diff = float(np.max(np.abs(La_m1 - La_m2)))
    rel_La_diff = max_La_diff / max(float(np.max(np.abs(La_m1))), 1e-12)

    # Integrate frame-dragging Om(r) inward from r_max using exact first integral:
    # Om'(r) = -6 * f(r) / r^4 + 2 * c14 * uv_p(r) * La(r)
    def integrate_omega(La_vals):
        spl_La = CubicSpline(r_eval, La_vals)
        # Asymptotic Om(r_max) = 2 / r_max^3 (plus O(c14 / r_max^4) from 2*c14*uv_p*La ~ -2*c14*La3/r^5 => +c14*La3/(2*r^4))
        La3_est = La_vals[-1] * r_max**3
        Om_max = 2.0 / r_max**3 + 0.5 * c14 * La3_est / r_max**4

        def om_rhs(rv, y):
            e, ep, epp, f, fp, fpp, a, ap, app = eval_bg(bg, rv)
            _, _, _, _, uv_p = RK.slow_rot_ode_coeffs(
                float(rv), float(e), float(ep), float(epp), float(f), float(fp),
                float(a), float(ap), float(app), c14_ode, c1_ode
            )
            return [-6.0 * float(f) / rv**4 + 2.0 * c14 * uv_p * float(spl_La(rv))]

        sol_om = solve_ivp(om_rhs, (r_max, r_s1 + delta), [Om_max], method="DOP853",
                           rtol=1e-11, atol=1e-13, dense_output=True)
        return sol_om.sol(r_eval)[0]

    Om_m1 = integrate_omega(La_m1)
    Om_m2 = integrate_omega(La_m2)
    rel_Om_diff = float(np.max(np.abs(Om_m1 - Om_m2)) / np.max(np.abs(Om_m1)))

    spl_Om = make_interp_spline(r_eval, Om_m1, k=5)
    spl_La = make_interp_spline(r_eval, La_m1, k=5)
    Omp_vals = np.array([
        -6.0 * float(bg["spl_f"](rv)) / rv**4 + 2.0 * c14 * RK.slow_rot_ode_coeffs(
            float(rv), float(bg["spl_e"](rv)), float(bg["spl_ep"](rv)), float(bg["spl_ep"](rv, 1)),
            float(bg["spl_f"](rv)), float(bg["spl_f"](rv, 1)),
            float(bg["spl_a"](rv)), float(bg["spl_ap"](rv)), float(bg["spl_ap"](rv, 1)),
            c14_ode, c1_ode
        )[4] * float(La_m1[i])
        for i, rv in enumerate(r_eval)
    ])
    spl_Omp = make_interp_spline(r_eval, Omp_vals, k=5)

    # =========================================================================
    # 3. Compute O(chi) Physical Observables
    # =========================================================================
    # A. Frame dragging ratios Om / Om_Kerr (where Om_Kerr = 2/r^3) at r_MH, r_ph, r_ISCO_0
    # First find static ISCO r_ISCO_0:
    def isco_func_static(rv):
        e = float(bg["spl_e"](rv))
        ep = float(bg["spl_ep"](rv))
        epp = float(bg["spl_ep"](rv, 1))
        # Circular orbit: L^2 = r^3 ep / (2e - r ep); ISCO: d(L^2)/dr = 0 =>
        # 3 e ep + r e epp - 2 r ep^2 = 0
        return 3.0 * e * ep + rv * e * epp - 2.0 * rv * ep**2

    r_isco_0 = brentq(isco_func_static, bg["r_ph"] * 1.1, 8.0)

    # Compute exact prograde (+) and retrograde (-) ISCO at small chi_test = 0.01 (and 0.1)
    # Using equatorial timelike geodesic effective potential:
    # V_eff(r) = (E^2 - 2*chi*Om*E*L)/e - L^2/r^2 - 1 = 0
    # Circular orbit (V = 0, V' = 0) gives E(r), L(r); ISCO is dL/dr = 0 (or dE/dr = 0)!
    def solve_circular_EL(rv, chi_val):
        e = float(bg["spl_e"](rv))
        ep = float(bg["spl_ep"](rv))
        om = float(spl_Om(rv))
        omp = float(spl_Omp(rv))
        # From V = 0 and V' = 0, eliminate L^2:
        # Let x = L/E (sign + for prograde, - for retrograde with chi > 0)
        # V = 0 => E^2 = e / (1 - 2*chi*om*x - e*x^2/r^2)
        # d/dr [ (1 - 2*chi*om*x)/e - x^2/r^2 ] = 0 at fixed x:
        # (-2*chi*omp*x*e - (1 - 2*chi*om*x)*ep)/e^2 + 2*x^2/r^3 = 0
        # => (2*e^2/r^3) * x^2 + 2*chi*(om*ep - e*omp)*x - ep = 0!
        A = 2.0 * e**2 / rv**3
        B = 2.0 * chi_val * (om * ep - e * omp)
        C = -ep
        disc = B**2 - 4.0 * A * C
        x_pro = (-B + math.sqrt(disc)) / (2.0 * A)
        x_ret = (-B - math.sqrt(disc)) / (2.0 * A)
        E_pro = math.sqrt(e / (1.0 - 2.0 * chi_val * om * x_pro - e * x_pro**2 / rv**2))
        E_ret = math.sqrt(e / (1.0 - 2.0 * chi_val * om * x_ret - e * x_ret**2 / rv**2))
        return E_pro, E_ret

    def find_isco_chi(chi_val, prograde=True):
        idx = 0 if prograde else 1
        sgn = 1.0 if prograde else -1.0
        def vpp_func(rv):
            e = float(bg["spl_e"](rv))
            ep = float(bg["spl_ep"](rv))
            epp = float(bg["spl_ep"](rv, 1))
            om = float(spl_Om(rv))
            omp = float(spl_Omp(rv))
            ompp = float(spl_Omp(rv, 1))
            A = 2.0 * e**2 / rv**3
            B = 2.0 * chi_val * (om * ep - e * omp)
            C = -ep
            x = (-B + sgn * math.sqrt(B**2 - 4.0 * A * C)) / (2.0 * A)
            # g1 = 1/e, g2 = om/e, g3 = 1/r^2
            g1_pp = (2.0 * ep**2 - e * epp) / e**3
            g2_pp = (ompp * e**2 - 2.0 * omp * e * ep + om * (2.0 * ep**2 - e * epp)) / e**3
            g3_pp = 6.0 / rv**4
            return g1_pp - 2.0 * chi_val * x * g2_pp - x**2 * g3_pp
        r_star = brentq(vpp_func, bg["r_ph"] * 1.15, 8.5, xtol=1e-12, rtol=1e-12)
        E_star = solve_circular_EL(r_star, chi_val)[idx]
        return r_star, E_star

    # Linear O(chi) susceptibility via 4th-order Richardson extrapolation (h=2e-3, h/2=1e-3)
    chi_eps = 1e-3
    h1, h2 = 1e-2, 5e-3
    rp1, Ep1 = find_isco_chi(+h1, True)
    rm1, Em1 = find_isco_chi(-h1, True)
    rp2, Ep2 = find_isco_chi(+h2, True)
    rm2, Em2 = find_isco_chi(-h2, True)
    D1_r = (rp1 - rm1) / (2 * h1)
    D2_r = (rp2 - rm2) / (2 * h2)
    D1_E = -(Ep1 - Em1) / (2 * h1)
    D2_E = -(Ep2 - Em2) / (2 * h2)
    dr_isco_dchi = (4.0 * D2_r - D1_r) / 3.0  # Kerr = -4*sqrt(6)/3 = -3.2659863237
    deta_dchi = (4.0 * D2_E - D1_E) / 3.0     # Kerr = 1/(18*sqrt(3)) = +0.0320750150

    r_isco_pro_01, E_isco_pro_01 = find_isco_chi(0.1, True)
    r_isco_ret_01, E_isco_ret_01 = find_isco_chi(0.1, False)
    eta_0 = 1.0 - solve_circular_EL(r_isco_0, 0.0)[0]

    # B. Equatorial EHT shadow centroid shift D_sh / chi = b_crit^2 * Om(r_ph) (Kerr = 2.0)
    dDsh_dchi_analytic = bg["b_crit"]**2 * float(spl_Om(bg["r_ph"]))
    # Independent numerical null-geodesic check at chi = 1e-3:
    def find_b_null(chi_val, prograde=True):
        # (1 - 2*chi*om*b)/e - b^2/r^2 = 0 => b(r) = (-chi*om*r^2 +/- sqrt((chi*om*r^2)^2 + r^2*e)) / e
        sgn = 1.0 if prograde else -1.0
        def b_of_r(rv):
            e = float(bg["spl_e"](rv))
            om = float(spl_Om(rv))
            return (-chi_val * om * rv**2 + sgn * math.sqrt((chi_val * om * rv**2)**2 + rv**2 * e)) / e
        def db_dr(rv):
            h = 1e-4
            return (b_of_r(rv + h) - b_of_r(rv - h)) / (2 * h)
        r_p = brentq(db_dr, bg["r_MH"] * 1.1, bg["r_MH"] * 2.5, xtol=1e-11)
        return b_of_r(r_p)

    b_p = find_b_null(chi_eps, True)
    b_m = find_b_null(chi_eps, False)
    dDsh_dchi_num = -(b_p + b_m) / (2.0 * chi_eps)

    r_MH_eval = bg["r_MH"] + (delta if abs(s1 - 1.0) < 1e-12 else 0.0)
    Om_MH = float(spl_Om(r_MH_eval))
    Om_ph = float(spl_Om(bg["r_ph"]))
    Om_isco = float(spl_Om(r_isco_0))

    return {
        "c14": c14,
        "s1_sq": s1_sq,
        "c1": c1,
        "r_MH_over_M": bg["r_MH"],
        "r_UH_over_M": bg["r_UH"],
        "r_s1_over_M": r_s1,
        "r_s1_over_r_MH": r_s1 / bg["r_MH"],
        "La_at_r_s1": float(La0_m1),
        "La3_dipole": float(La_m1[-1] * r_max**3),
        "Om_MH_over_Kerr": Om_MH / (2.0 / r_MH_eval**3),
        "Om_ph_over_Kerr": Om_ph / (2.0 / bg["r_ph"]**3),
        "Om_isco_over_Kerr": Om_isco / (2.0 / r_isco_0**3),
        "r_isco_static": r_isco_0,
        "dr_isco_dchi": dr_isco_dchi,
        "dr_isco_dchi_rel_Kerr_pct": 100.0 * (dr_isco_dchi / (-4.0 * math.sqrt(6.0) / 3.0) - 1.0),
        "eta_NT_static": eta_0,
        "deta_NT_dchi": deta_dchi,
        "deta_NT_dchi_rel_Kerr_pct": 100.0 * (deta_dchi / (1.0 / (18.0 * math.sqrt(3.0))) - 1.0),
        "r_isco_pro_chi01": r_isco_pro_01,
        "r_isco_ret_chi01": r_isco_ret_01,
        "dDsh_dchi": dDsh_dchi_analytic,
        "dDsh_dchi_num": dDsh_dchi_num,
        "dDsh_dchi_rel_Kerr_pct": 100.0 * (dDsh_dchi_analytic / 2.0 - 1.0),
        "dual_solver_rel_diff_La": rel_La_diff,
        "dual_solver_rel_diff_Om": rel_Om_diff,
        "profile": {
            "r": r_eval,
            "La": La_m1,
            "Om": Om_m1,
            "Om_Kerr": 2.0 / r_eval**3,
        },
    }


def main():
    t0 = time.time()
    c14_grid = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45]
    s1_sq_grid = [1.0, 1.5, 2.0, 4.0]

    backgrounds = {}
    for c14 in c14_grid:
        backgrounds[c14] = solve_static_background(c14)
        print(f"[bg] c14={c14:4.2f}: r_MH={backgrounds[c14]['r_MH']:.6f}, r_UH={backgrounds[c14]['r_UH']:.6f}, b_crit={backgrounds[c14]['b_crit']:.6f}", flush=True)

    rows = []
    profiles_save = {}
    max_La_diff = 0.0
    max_Om_diff = 0.0

    for c14 in c14_grid:
        for s1_sq in s1_sq_grid:
            res = solve_slow_rotation_pair(backgrounds[c14], s1_sq)
            prof = res.pop("profile")
            rows.append(res)
            max_La_diff = max(max_La_diff, res["dual_solver_rel_diff_La"])
            max_Om_diff = max(max_Om_diff, res["dual_solver_rel_diff_Om"])
            if c14 in (0.0, 0.20, 0.45):
                key = f"c14_{c14:.2f}_s1sq_{s1_sq:.1f}".replace(".", "p")
                profiles_save[f"{key}_r"] = prof["r"]
                profiles_save[f"{key}_La"] = prof["La"]
                profiles_save[f"{key}_Om"] = prof["Om"]
            if c14 in (0.0, 0.20, 0.45):
                print(
                    f"  c14={c14:.2f}, s1^2={s1_sq:.1f}: r_s1/r_MH={res['r_s1_over_r_MH']:.4f}, "
                    f"Om_MH/Kerr={res['Om_MH_over_Kerr']:.6f}, dDsh/dchi={res['dDsh_dchi']:.6f} ({res['dDsh_dchi_rel_Kerr_pct']:+.3f}%), "
                    f"dr_ISCO/dchi={res['dr_isco_dchi']:.6f} ({res['dr_isco_dchi_rel_Kerr_pct']:+.3f}%), "
                    f"dual_diff=(La:{res['dual_solver_rel_diff_La']:.2e}, Om:{res['dual_solver_rel_diff_Om']:.2e})",
                    flush=True,
                )

    # Hard Kerr GR gate at c14 = 0
    gr_row = [r for r in rows if r["c14"] == 0.0 and r["s1_sq"] == 1.0][0]
    kerr_dr_isco = -4.0 * math.sqrt(6.0) / 3.0
    kerr_deta = 1.0 / (18.0 * math.sqrt(3.0))
    kerr_gate = {
        "err_Om_MH": abs(gr_row["Om_MH_over_Kerr"] - 1.0),
        "err_dr_isco_dchi": abs(gr_row["dr_isco_dchi"] - kerr_dr_isco),
        "err_deta_NT_dchi": abs(gr_row["deta_NT_dchi"] - kerr_deta),
        "err_dDsh_dchi": abs(gr_row["dDsh_dchi"] - 2.0),
        "err_dDsh_num_vs_analytic": abs(gr_row["dDsh_dchi"] - gr_row["dDsh_dchi_num"]),
        "passed": bool(
            abs(gr_row["Om_MH_over_Kerr"] - 1.0) < 1e-6
            and abs(gr_row["dr_isco_dchi"] - kerr_dr_isco) < 1e-6
            and abs(gr_row["deta_NT_dchi"] - kerr_deta) < 1e-6
            and abs(gr_row["dDsh_dchi"] - 2.0) < 1e-6
        ),
    }

    dual_gate = {
        "max_rel_diff_La": max_La_diff,
        "max_rel_diff_Om": max_Om_diff,
        "passed": bool(max_La_diff < 1e-6 and max_Om_diff < 1e-6),
    }

    os.makedirs(RES_DIR, exist_ok=True)
    out = {
        "c14_grid": c14_grid,
        "s1_sq_grid": s1_sq_grid,
        "kerr_gr_gate": kerr_gate,
        "dual_solver_gate": dual_gate,
        "elapsed_sec": round(time.time() - t0, 2),
        "solutions": rows,
    }
    with open(os.path.join(RES_DIR, "slow_rotation_bh.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    np.savez_compressed(os.path.join(RES_DIR, "slow_rotation_profiles.npz"), **profiles_save)

    print(f"\n[{time.time()-t0:.2f}s] Kerr gate: {kerr_gate['passed']} | Dual-solver gate: {dual_gate['passed']} "
          f"(max La diff={max_La_diff:.2e}, max Om diff={max_Om_diff:.2e})", flush=True)
    assert kerr_gate["passed"], f"Kerr gate failed: {kerr_gate}"
    assert dual_gate["passed"], f"Dual solver gate failed: {dual_gate}"


if __name__ == "__main__":
    main()
