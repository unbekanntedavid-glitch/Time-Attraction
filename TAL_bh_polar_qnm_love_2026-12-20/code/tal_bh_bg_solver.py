#!/usr/bin/env python3
"""Standalone static spherically symmetric TAL-Einstein-Aether vacuum black-hole
background solver on the luminal alpha_2 = 0 slice (c13 = 0, c2 = c14/(1-2*c14)).

Provides smooth quintic B-spline representations of (e, f, a) and their derivatives
normalized to ADM mass M = 1, covering [r_UH - margin, r_max], together with exact
metric horizon r_MH, universal horizon r_UH, photon sphere r_ph, shadow radius b_crit,
and spin-1 horizon r_s1(s1^2).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq

import tal_bh_bg_kernels as BG


def horizon_bc(a0, c14):
    """Solve exact horizon regularity P_reg=0 and Hamiltonian constraint EL_f=0 at r=1, e=0, f=1."""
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
    """Solve static spherically symmetric TAL-EA BH in units r_MH = 1, normalize
    ADM mass M = 1, and return smooth quintic splines for (e, f, a) and derivatives."""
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

        return solve_ivp(rhs, (1.0 + delta, r_end), y0, method="DOP853",
                         rtol=1e-11, atol=1e-13, events=stop_bad, max_step=2.0, dense_output=True)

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
    ep0, ap0 = e1, a1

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
        return y[0] * y[3]**2 + 1.08
    hit_uh_margin.terminal = True

    sol_in = solve_ivp(rhs_in, (1.0 - delta, r_in_min), y0_in, method="DOP853",
                       rtol=1e-11, atol=1e-13, events=hit_uh_margin, max_step=0.02, dense_output=True)

    r_end = sol_out.t[-1]
    e_end, ep_end, f_end = sol_out.y[0, -1], sol_out.y[1, -1], sol_out.y[2, -1]
    e_inf = e_end + r_end * ep_end
    M_code = r_end**2 * ep_end / (2.0 * e_inf)
    f_scale = math.sqrt(e_inf)
    a_scale = math.sqrt(e_inf)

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

    r_UH = brentq(lambda rv: float(spl_e(rv) * spl_a(rv)**2 + 1.0), r_all[0] + 1e-4, r_MH)
    r_ph = brentq(lambda rv: float(rv * spl_ep(rv) - 2.0 * spl_e(rv)), r_MH * 1.1, r_MH * 2.5)
    b_crit = r_ph / math.sqrt(float(spl_e(r_ph)))

    return {
        "c14": float(c14),
        "r_MH": float(r_MH),
        "r_UH": float(r_UH),
        "r_ph": float(r_ph),
        "b_crit": float(b_crit),
        "r_min": float(r_all[0]),
        "r_max": float(r_all[-1]),
        "f_inf_err": float(abs(f_end / f_scale - 1.0)),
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


def eval_bg_ext(bg, r):
    """Evaluate (e, ep, epp, f, fp, fpp, a, ap, app) with asymptotic continuation for r > 0.98 r_max."""
    if r <= bg["r_max"] * 0.98:
        return [float(v) for v in eval_bg(bg, r)]
    c14 = bg["c14"]
    e = 1.0 - 2.0 / r - (c14 / 6.0) / r**3
    ep = 2.0 / r**2 + (c14 / 2.0) / r**4
    epp = -4.0 / r**3 - (2.0 * c14) / r**5
    f, fp, fpp = 1.0, 0.0, 0.0
    a = 1.0 / math.sqrt(e)
    ap = -0.5 * ep / e**1.5
    app = (-0.5 * epp * e + 0.75 * ep**2) / e**2.5
    return [e, ep, epp, f, fp, fpp, a, ap, app]


def find_r_s1(bg, s1_sq):
    """Locate the spin-1 horizon r_s1 where e*a^2 = -(s1 - 1)/(s1 + 1)."""
    s1 = math.sqrt(s1_sq)
    if abs(s1 - 1.0) < 1e-12:
        return bg["r_MH"]
    x_s1 = -(s1 - 1.0) / (s1 + 1.0)
    return float(brentq(lambda rv: float(bg["spl_e"](rv) * bg["spl_a"](rv)**2 - x_s1),
                        bg["r_UH"] + 1e-5, bg["r_MH"]))
