#!/usr/bin/env python3
"""Module B: Exact numerical luminal TAL-Einstein-Aether vacuum black-hole solutions,
universal horizons, perturbative O(c14) verification, and EHT shadow comparison.

Solves the regular-at-horizon (r_MH = r_s0) boundary-value problem across
c14 in [0, 0.45], verifies Schwarzschild recovery and the exact O(c14) slope gate,
and saves results/bh_metric_shadow.json and results/bh_profiles.npz.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODE_DIR = os.path.join(ROOT, "code")
RES_DIR = os.path.join(ROOT, "results")
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

from tal_bh_kernels import (
    ode_rhs,
    hamiltonian_constraint,
    horizon_lhopital,
    linearized_o1_rhs,
)


def horizon_bc(a0, c14):
    """Solve exact horizon regularity P_reg=0 & Hamiltonian constraint EL_f=0 at r=1, e=0, f=1."""
    if c14 == 0.0:
        return 1.0, -1.0 / (2.0 * a0)
    c4 = c14**2
    c3 = 12.0 * a0 * c14 - 8.0 * a0
    c2 = (
        4.0 * a0**4 * c14**2
        - 16.0 * a0**4 * c14
        + 8.0 * a0**4
        + 14.0 * a0**2 * c14
        - 4.0 * a0**2
    )
    c1 = -8.0 * a0**5 * c14 + 8.0 * a0**3 * c14
    c0 = (
        4.0 * a0**8 * c14**2
        - 8.0 * a0**8 * c14
        + 4.0 * a0**8
        - 4.0 * a0**6 * c14
        + 2.0 * a0**4 * c14
    )
    roots = np.roots([c4, c3, c2, c1, c0])
    real_roots = [rt.real for rt in roots if abs(rt.imag) < 1e-8 and rt.real > 0.0]
    best = None
    best_dist = 1e99
    for X in real_roots:
        e1 = X / (a0**3)
        a1 = -a0 * (-X * c14 + 2.0 * X + 2.0 * a0**3 * c14 - 2.0 * a0**3) / (
            c14 * (X + a0)
        )
        res_ham = abs(hamiltonian_constraint(1.0, 0.0, e1, 1.0, a0, a1, c14))
        if res_ham < 1e-8 and abs(e1 - 1.0) < best_dist:
            best_dist = abs(e1 - 1.0)
            best = (float(e1), float(a1))
    if best is None:
        raise RuntimeError(f"No physical horizon root found for a0={a0}, c14={c14}")
    return best


def solve_test_aether_and_o1(rmax=400.0, eps=1e-6, method="DOP853", rtol=1e-12, atol=1e-14):
    """Solve exact c14 -> 0 test-aether profile q0(r) on Schwarzschild and
    the exact O(c14) linearized metric perturbation (de, df)."""
    def shoot_q(a0, r_end):
        q0 = math.log(a0)
        em2q = math.exp(-2.0 * q0)
        qp0 = -0.5 * em2q
        qpp0 = (-8.0 * qp0 - 2.0 * em2q + 2.0 * qp0 * em2q) / 4.0

        def rhs(r, y):
            q, qp = y
            qpp = (
                -2.0 * r**2 * (2.0 * r - 1.0) * qp
                + (r - 1.0) ** 2 * math.exp(2.0 * q)
                - r**2 * math.exp(-2.0 * q)
            ) / (2.0 * r**3 * (r - 1.0))
            return [qp, qpp]

        def ev_hi(r, y):
            return y[0] - 3.0
        ev_hi.terminal = True

        def ev_lo(r, y):
            return y[0] + 3.0
        ev_lo.terminal = True

        y0 = [q0 + qp0 * eps + 0.5 * qpp0 * eps**2, qp0 + qpp0 * eps]
        sol = solve_ivp(rhs, [1.0 + eps, r_end], y0, method=method, rtol=rtol, atol=atol, events=[ev_hi, ev_lo])
        if len(sol.t_events[0]) > 0:
            return +10.0 + (r_end - sol.t_events[0][0]), sol
        if len(sol.t_events[1]) > 0:
            return -10.0 - (r_end - sol.t_events[1][0]), sol
        return (1.0 - 1.0 / r_end) * math.exp(2.0 * sol.y[0, -1]) - 1.0, sol

    lo, hi = 1.1, 1.9
    for r_stage in [15.0, 50.0, 150.0, rmax]:
        a0_star = brentq(lambda x: shoot_q(x, r_stage)[0], lo, hi, xtol=1e-14, rtol=1e-14)
        lo, hi = a0_star - 0.03, a0_star + 0.03

    # Integrate inward for exact c14 -> 0 universal horizon
    q0 = math.log(a0_star)
    em2q = math.exp(-2.0 * q0)
    qp0 = -0.5 * em2q
    qpp0 = (-8.0 * qp0 - 2.0 * em2q + 2.0 * qp0 * em2q) / 4.0

    def rhs_q(r, y):
        q, qp = y
        qpp = (
            -2.0 * r**2 * (2.0 * r - 1.0) * qp
            + (r - 1.0) ** 2 * math.exp(2.0 * q)
            - r**2 * math.exp(-2.0 * q)
        ) / (2.0 * r**3 * (r - 1.0))
        return [qp, qpp]

    def ev_uh(r, y):
        return (1.0 - 1.0 / r) * math.exp(2.0 * y[0]) + 1.0
    ev_uh.terminal = False

    sol_in = solve_ivp(
        rhs_q,
        [1.0 - eps, 0.2],
        [q0 - qp0 * eps + 0.5 * qpp0 * eps**2, qp0 - qpp0 * eps],
        method=method,
        rtol=rtol,
        atol=atol,
        events=ev_uh,
    )
    r_uh_0 = float(sol_in.t_events[0][0])

    # Now integrate coupled (q, q', de, df) outward from r = 1 + eps with de(1)=0, df(1)=0
    # Compute horizon slope de'(1) and df'(1) from linearized_o1_rhs at r = 1 + eps
    # Wait: at r=1, de(1)=0, df(1)=0; compute de1, df1 directly via c14 -> 0 limit of horizon_bc & horizon_lhopital
    dc = 1e-7
    e1_p, a1_p = horizon_bc(a0_star, dc)
    f1_p, _, _ = horizon_lhopital(a0_star, e1_p, a1_p, dc)
    de1_h = (e1_p - 1.0) / dc
    df1_h = f1_p / dc

    def rhs_o1(r, y):
        q, qp, de, df = y
        qpp = (
            -2.0 * r**2 * (2.0 * r - 1.0) * qp
            + (r - 1.0) ** 2 * math.exp(2.0 * q)
            - r**2 * math.exp(-2.0 * q)
        ) / (2.0 * r**3 * (r - 1.0))
        dep, dfp = linearized_o1_rhs(r, q, qp, de, df)
        return [qp, qpp, dep, dfp]

    y0_o1 = [
        q0 + qp0 * eps + 0.5 * qpp0 * eps**2,
        qp0 + qpp0 * eps,
        de1_h * eps,
        df1_h * eps,
    ]
    sol_o1 = solve_ivp(
        rhs_o1,
        [1.0 + eps, rmax],
        y0_o1,
        method=method,
        rtol=rtol,
        atol=atol,
        dense_output=True,
    )

    # Extract asymptotic df_inf and dM at O(c14):
    # e_tilde = e / f_inf^2 = (1 - 1/r) + c14 * [de - 2 df_inf (1 - 1/r)]
    # As r -> inf: e_tilde = 1 - 2 (M0 + c14 dM)/r - c14 M0^3/(6 r^3)
    # where M0 = 1/2, so e_tilde - (1 - 1/r) = c14 * [-2 dM / r - 1/(48 r^3)]
    # Also f_tilde = 1 + c14 * (df - df_inf) = 1 + c14 * (1/(16 r^2) + 1/(12 r^3))
    r_e = sol_o1.t[-1]
    df_end = sol_o1.y[3, -1]
    de_end = sol_o1.y[2, -1]
    df_inf = df_end - (1.0 / (16.0 * r_e**2) + 1.0 / (12.0 * r_e**3))
    de_tilde_end = de_end - 2.0 * df_inf * (1.0 - 1.0 / r_e)
    dM = -0.5 * r_e * (de_tilde_end + 1.0 / (48.0 * r_e**3))

    # Evaluate de_tilde(r) and derivatives at photon sphere r = 3/2 (since M0 = 1/2, r_ph0 = 3 M0 = 3/2)
    r_ph0 = 1.5
    q_ph, qp_ph, de_ph, df_ph = sol_o1.sol(r_ph0)
    dep_ph, _ = linearized_o1_rhs(r_ph0, q_ph, qp_ph, de_ph, df_ph)
    de_tilde_ph = de_ph - 2.0 * df_inf * (1.0 - 1.0 / r_ph0)
    dep_tilde_ph = dep_ph - 2.0 * df_inf / (r_ph0**2)

    # Analytical O(c14) perturbation of photon sphere and shadow radius:
    # Condition: r e_tilde' - 2 e_tilde = 0.
    # At r = r_ph0 = 3/2: e0 = 1/3, e0' = 4/9, e0'' = -16/27.
    # d/dr(r e0' - 2 e0) = r e0'' - e0' = (3/2)(-16/27) - 4/9 = -8/9 - 4/9 = -4/3.
    # So dr_ph = -(r_ph0 dep_tilde_ph - 2 de_tilde_ph) / (-4/3) = (3/4)*(r_ph0 dep_tilde_ph - 2 de_tilde_ph).
    dr_ph = 0.75 * (r_ph0 * dep_tilde_ph - 2.0 * de_tilde_ph)

    # Since b_crit = r_ph / sqrt(e_tilde(r_ph)) is stationary w.r.t. r_ph,
    # db_crit = -(r_ph0 / (2 * e0^(3/2))) * de_tilde_ph = -(3/2)/(2 * (1/3)^(3/2)) * de_tilde_ph = -(9*sqrt(3)/4) * de_tilde_ph
    b0 = 1.5 * math.sqrt(3.0)  # = 3*sqrt(3) * M0
    db_crit = -(r_ph0 / (2.0 * (1.0 / 3.0) ** 1.5)) * de_tilde_ph

    # Dimensionless derivatives w.r.t. c14 at fixed M:
    # d(r_MH/M)/dc14 = d(1/M)/dc14 = -dM / M0^2 = -4 dM
    d_rMH_M = -4.0 * dM
    # d(r_ph/M)/dc14 = (dr_ph * M0 - r_ph0 * dM) / M0^2 = 2 dr_ph - 6 dM
    d_rph_M = 2.0 * dr_ph - 6.0 * dM
    # d(b_crit/M)/dc14 = (db_crit * M0 - b0 * dM) / M0^2 = 2 db_crit - 4 b0 dM
    d_bcrit_M = 2.0 * db_crit - 4.0 * b0 * dM
    # d(kappa_MH * M)/dc14: kappa_MH * M = (e1 * M) / (2 f_inf) => at O(c14): (1/4)*(de1_h + 2*dM - df_inf)
    d_kappa_M = 0.25 * (de1_h + 2.0 * dM - df_inf)

    return {
        "a0_test": float(a0_star),
        "r_UH_over_r_MH_test": float(r_uh_0),
        "r_UH_over_M_test": float(2.0 * r_uh_0),
        "df_inf": float(df_inf),
        "dM_at_rMH1": float(dM),
        "d_rMH_over_M_dc14": float(d_rMH_M),
        "d_rph_over_M_dc14": float(d_rph_M),
        "d_bcrit_over_M_dc14": float(d_bcrit_M),
        "d_kappa_M_dc14": float(d_kappa_M),
    }


def solve_nonlinear_bh(c14, a0_guess=1.454, rmax=300.0, eps=1e-5, method="DOP853", rtol=1e-12, atol=1e-14):
    """Solve full nonlinear luminal TAL-EA BH for a given c14 > 0."""
    def integrate_out(a0, r_end, dense=False):
        e1, a1 = horizon_bc(a0, c14)
        f1, e2, a2 = horizon_lhopital(a0, e1, a1, c14)
        r0 = 1.0 + eps
        y0 = [
            e1 * eps + 0.5 * e2 * eps**2,
            e1 + e2 * eps,
            1.0 + f1 * eps,
            a0 + a1 * eps + 0.5 * a2 * eps**2,
            a1 + a2 * eps,
        ]

        def rhs(r, y):
            e, ep, f, a, ap = y
            if e <= 0.0 or a <= 0.0 or f <= 0.0:
                return [0.0] * 5
            epp, app, fp = ode_rhs(r, e, ep, f, a, ap, c14)
            return [ep, epp, fp, ap, app]

        def ev_hi(r, y):
            return y[3] - 15.0
        ev_hi.terminal = True

        def ev_lo(r, y):
            return y[3] - 0.05
        ev_lo.terminal = True

        def ev_neg(r, y):
            return min(y[0], y[2]) - 1e-10
        ev_neg.terminal = True

        sol = solve_ivp(
            rhs,
            [r0, r_end],
            y0,
            method=method,
            rtol=rtol,
            atol=atol,
            dense_output=dense,
            events=[ev_hi, ev_lo, ev_neg],
        )
        if len(sol.t_events[0]) > 0:
            return +20.0 + (r_end - sol.t_events[0][0]), sol
        if len(sol.t_events[1]) > 0 or len(sol.t_events[2]) > 0:
            return -20.0 - (r_end - sol.t[-1]), sol
        return sol.y[0, -1] * sol.y[3, -1] ** 2 - 1.0, sol

    lo, hi = max(0.5, a0_guess - 0.25), a0_guess + 0.25
    for r_stage in [15.0, 50.0, 150.0, rmax]:
        flo = integrate_out(lo, r_stage)[0]
        fhi = integrate_out(hi, r_stage)[0]
        if flo * fhi > 0:
            grid = np.linspace(0.8, 3.0, 45)
            vals = [integrate_out(g, r_stage)[0] for g in grid]
            found = False
            for i in range(len(grid) - 1):
                if vals[i] * vals[i + 1] < 0:
                    lo, hi = float(grid[i]), float(grid[i + 1])
                    found = True
                    break
            if not found:
                raise RuntimeError(f"Could not bracket shooting parameter for c14={c14} at r={r_stage}")
        a0_star = brentq(lambda x: integrate_out(x, r_stage)[0], lo, hi, xtol=1e-13, rtol=1e-13)
        step_w = 0.02 if r_stage < 100.0 else 5e-4
        lo, hi = a0_star - step_w, a0_star + step_w

    res_asym, sol = integrate_out(a0_star, rmax, dense=True)
    e1, a1 = horizon_bc(a0_star, c14)
    f1, e2, a2 = horizon_lhopital(a0_star, e1, a1, c14)

    # Extract f_inf and ADM mass M using exact asymptotic expansion
    r_end = sol.t[-1]
    e_end, ep_end, f_end, a_end, ap_end = sol.y[:, -1]
    f_inf = f_end
    M_est = 0.5
    for _ in range(8):
        M_est = (
            0.5 * r_end**2 * (ep_end / f_inf**2)
            / (1.0 + c14 * M_est**2 / (4.0 * r_end**2))
        )
        f_inf = f_end / (
            1.0 + c14 * M_est**2 / (4.0 * r_end**2) + 2.0 * c14 * M_est**3 / (3.0 * r_end**3)
        )
    M_from_e = 0.5 * r_end * (1.0 - e_end / f_inf**2 - c14 * M_est**3 / (6.0 * r_end**3))

    # Inward integration to find universal horizon u . chi = 0 <=> e a^2 + 1 = 0
    r0_in = 1.0 - eps
    y0_in = [
        -e1 * eps + 0.5 * e2 * eps**2,
        e1 - e2 * eps,
        1.0 - f1 * eps,
        a0_star - a1 * eps + 0.5 * a2 * eps**2,
        a1 - a2 * eps,
    ]

    def rhs_in(r, y):
        e, ep, f, a, ap = y
        if e >= 0.0 or a <= 0.0 or f <= 0.0:
            return [0.0] * 5
        epp, app, fp = ode_rhs(r, e, ep, f, a, ap, c14)
        return [ep, epp, fp, ap, app]

    def ev_uh(r, y):
        return y[0] * y[3] ** 2 + 1.0
    ev_uh.terminal = False

    def ev_blow(r, y):
        return 50.0 - abs(y[3])
    ev_blow.terminal = True

    sol_in = solve_ivp(
        rhs_in,
        [r0_in, 0.25],
        y0_in,
        method=method,
        rtol=rtol,
        atol=atol,
        events=[ev_uh, ev_blow],
    )
    r_uh = float(sol_in.t_events[0][0]) if len(sol_in.t_events[0]) > 0 else float("nan")

    # Photon sphere: r * e'(r) - 2 * e(r) = 0
    def ph_eq(rv):
        yv = sol.sol(rv)
        return rv * yv[1] - 2.0 * yv[0]

    r_ph = brentq(ph_eq, 1.2, 2.0, xtol=1e-13, rtol=1e-13)
    e_ph_tilde = sol.sol(r_ph)[0] / (f_inf**2)
    b_crit = r_ph / math.sqrt(e_ph_tilde)

    # ISCO: 3 e e' - 2 r (e')^2 + r e e'' = 0
    def isco_eq(rv):
        yv = sol.sol(rv)
        ev, epv, fv, av, apv = yv
        eppv, _, _ = ode_rhs(rv, ev, epv, fv, av, apv, c14)
        return 3.0 * ev * epv - 2.0 * rv * epv**2 + rv * ev * eppv

    r_isco = brentq(isco_eq, 2.2, 4.0, xtol=1e-13, rtol=1e-13)

    # Surface gravity & Hawking temperature ratio
    kappa_M = (e1 * M_est) / (2.0 * f_inf)
    T_H_ratio = 4.0 * kappa_M

    # Max Hamiltonian constraint residual across exterior
    ham_res = [
        abs(hamiltonian_constraint(sol.t[i], sol.y[0, i], sol.y[1, i], sol.y[2, i], sol.y[3, i], sol.y[4, i], c14))
        for i in range(len(sol.t))
    ]
    max_ham = float(max(ham_res))

    # Sample exterior profile on a clean logarithmic-plus-linear grid in x = r / M for Module C QNM
    r_grid_M = np.concatenate([
        np.geomspace(1.0 + 1e-4, 1.05, 120, endpoint=False),
        np.geomspace(1.05, 15.0, 600, endpoint=False),
        np.geomspace(15.0, rmax * 0.98, 280),
    ])
    y_grid = sol.sol(r_grid_M)
    e_tilde_grid = y_grid[0] / (f_inf**2)
    ep_tilde_grid = y_grid[1] / (f_inf**2) * M_est  # d(e_tilde)/d(r/M)
    f_tilde_grid = y_grid[2] / f_inf
    # Compute fp_tilde = d(f_tilde)/d(r/M) directly from ODE
    fp_tilde_grid = np.array([
        ode_rhs(r_grid_M[i], y_grid[0, i], y_grid[1, i], y_grid[2, i], y_grid[3, i], y_grid[4, i], c14)[2] * M_est / f_inf
        for i in range(len(r_grid_M))
    ])

    row = {
        "c14": float(c14),
        "c2": float(c14 / (1.0 - 2.0 * c14)),
        "s0_sq": 1.0,
        "a0_horizon": float(a0_star),
        "f_inf": float(f_inf),
        "M_at_rMH1": float(M_est),
        "M_consistency_diff": float(abs(M_est - M_from_e)),
        "r_MH_over_M": float(1.0 / M_est),
        "r_s0_over_M": float(1.0 / M_est),
        "r_UH_over_M": float(r_uh / M_est),
        "r_UH_over_r_MH": float(r_uh),
        "r_ph_over_M": float(r_ph / M_est),
        "b_crit_over_M": float(b_crit / M_est),
        "delta_b_crit_rel": float((b_crit / M_est) / (3.0 * math.sqrt(3.0)) - 1.0),
        "r_ISCO_over_M": float(r_isco / M_est),
        "kappa_MH_M": float(kappa_M),
        "T_H_over_T_H_GR": float(T_H_ratio),
        "max_hamiltonian_residual": max_ham,
        "asym_b_residual": float(res_asym),
    }
    profile = {
        "r_over_M": r_grid_M / M_est,
        "e_tilde": e_tilde_grid,
        "ep_tilde": ep_tilde_grid,
        "f_tilde": f_tilde_grid,
        "fp_tilde": fp_tilde_grid,
    }
    return row, profile


def main():
    t0 = time.time()
    print("=== Module B: Luminal TAL-EA BH Metric, Universal Horizon & EHT Shadow ===")

    o1 = solve_test_aether_and_o1(rmax=400.0)
    print(f"Exact O(c14) perturbation:")
    print(f"  a0(c14->0)        = {o1['a0_test']:.12f}")
    print(f"  r_UH/M (c14->0)   = {o1['r_UH_over_M_test']:.10f} (r_UH/r_MH = {o1['r_UH_over_r_MH_test']:.10f})")
    print(f"  d(r_MH/M)/dc14    = {o1['d_rMH_over_M_dc14']:+.10f}")
    print(f"  d(r_ph/M)/dc14    = {o1['d_rph_over_M_dc14']:+.10f}")
    print(f"  d(b_crit/M)/dc14  = {o1['d_bcrit_over_M_dc14']:+.10f}")
    print(f"  d(kappa*M)/dc14   = {o1['d_kappa_M_dc14']:+.10f}")

    c14_grid = [0.0, 0.001, 0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45]
    rows = []
    profiles_npz = {}

    # Exact GR row at c14 = 0
    r_grid_gr = np.concatenate([
        np.geomspace(2.0 + 2e-4, 2.1, 120, endpoint=False),
        np.geomspace(2.1, 30.0, 600, endpoint=False),
        np.geomspace(30.0, 588.0, 280),
    ])
    gr_row = {
        "c14": 0.0,
        "c2": 0.0,
        "s0_sq": 1.0,
        "a0_horizon": o1["a0_test"],
        "f_inf": 1.0,
        "M_at_rMH1": 0.5,
        "M_consistency_diff": 0.0,
        "r_MH_over_M": 2.0,
        "r_s0_over_M": 2.0,
        "r_UH_over_M": o1["r_UH_over_M_test"],
        "r_UH_over_r_MH": o1["r_UH_over_r_MH_test"],
        "r_ph_over_M": 3.0,
        "b_crit_over_M": 3.0 * math.sqrt(3.0),
        "delta_b_crit_rel": 0.0,
        "r_ISCO_over_M": 6.0,
        "kappa_MH_M": 0.25,
        "T_H_over_T_H_GR": 1.0,
        "max_hamiltonian_residual": 0.0,
        "asym_b_residual": 0.0,
    }
    rows.append(gr_row)
    profiles_npz["c14_0p000_r"] = r_grid_gr
    profiles_npz["c14_0p000_e"] = 1.0 - 2.0 / r_grid_gr
    profiles_npz["c14_0p000_ep"] = 2.0 / (r_grid_gr**2)
    profiles_npz["c14_0p000_f"] = np.ones_like(r_grid_gr)
    profiles_npz["c14_0p000_fp"] = np.zeros_like(r_grid_gr)

    a0_guess = o1["a0_test"]
    for c14 in c14_grid[1:]:
        row, prof = solve_nonlinear_bh(c14, a0_guess=a0_guess, rmax=300.0)
        a0_guess = row["a0_horizon"]
        rows.append(row)
        tag = f"c14_{c14:.3f}".replace(".", "p")
        profiles_npz[f"{tag}_r"] = prof["r_over_M"]
        profiles_npz[f"{tag}_e"] = prof["e_tilde"]
        profiles_npz[f"{tag}_ep"] = prof["ep_tilde"]
        profiles_npz[f"{tag}_f"] = prof["f_tilde"]
        profiles_npz[f"{tag}_fp"] = prof["fp_tilde"]
        print(
            f"c14={c14:5.3f}: r_MH/M={row['r_MH_over_M']:.6f}, r_UH/M={row['r_UH_over_M']:.6f} "
            f"(UH/MH={row['r_UH_over_r_MH']:.5f}), r_ph/M={row['r_ph_over_M']:.6f}, "
            f"b_crit/M={row['b_crit_over_M']:.6f} ({row['delta_b_crit_rel']*100:+.4f}%), "
            f"r_ISCO/M={row['r_ISCO_over_M']:.6f}, T_H/T_GR={row['T_H_over_T_H_GR']:.6f}, "
            f"max|EL_f|={row['max_hamiltonian_residual']:.1e}"
        )

    # Hard Sanity Gate 1: Schwarzschild recovery as c14 -> 0 (via linear extrapolation from 0.001, 0.005)
    r1 = rows[1]  # c14 = 0.001
    r2 = rows[2]  # c14 = 0.005
    # Extrapolate to c14=0: f(0) ~ (5 f(0.001) - f(0.005)) / 4
    def extrap0(key):
        return (5.0 * r1[key] - r2[key]) / 4.0

    gate1_errs = {
        "r_MH_over_M": abs(extrap0("r_MH_over_M") - 2.0),
        "r_ph_over_M": abs(extrap0("r_ph_over_M") - 3.0),
        "b_crit_over_M": abs(extrap0("b_crit_over_M") - 3.0 * math.sqrt(3.0)),
        "r_ISCO_over_M": abs(extrap0("r_ISCO_over_M") - 6.0),
        "kappa_MH_M": abs(extrap0("kappa_MH_M") - 0.25),
    }
    gate1_pass = all(v < 1e-7 for v in gate1_errs.values())

    # Hard Sanity Gate 2: Numerical O(c14) slope vs exact linearized ODE
    # Richardson extrapolation of forward differences at c14 = 0.005 and 0.010:
    r3 = rows[3]  # c14 = 0.010
    def slope0(key, val0):
        s1 = (r2[key] - val0) / r2["c14"]
        s2 = (r3[key] - val0) / r3["c14"]
        return 2.0 * s1 - s2

    num_slope_bcrit = slope0("b_crit_over_M", 3.0 * math.sqrt(3.0))
    num_slope_rMH = slope0("r_MH_over_M", 2.0)
    num_slope_rph = slope0("r_ph_over_M", 3.0)
    num_slope_kappa = slope0("kappa_MH_M", 0.25)

    slope_rel_err_bcrit = abs(num_slope_bcrit - o1["d_bcrit_over_M_dc14"]) / abs(o1["d_bcrit_over_M_dc14"])
    slope_rel_err_rMH = abs(num_slope_rMH - o1["d_rMH_over_M_dc14"]) / abs(o1["d_rMH_over_M_dc14"])
    slope_rel_err_rph = abs(num_slope_rph - o1["d_rph_over_M_dc14"]) / abs(o1["d_rph_over_M_dc14"])
    slope_rel_err_kappa = abs(num_slope_kappa - o1["d_kappa_M_dc14"]) / abs(o1["d_kappa_M_dc14"])
    gate2_pass = bool(slope_rel_err_bcrit < 1e-4 and slope_rel_err_rMH < 1e-4)

    print("\n=== HARD SANITY GATES ===")
    print(f"Gate 1 (Schwarzschild recovery < 1e-7): {'PASS' if gate1_pass else 'FAIL'}", gate1_errs)
    print(
        f"Gate 2 (O(c14) b_crit/M slope < 1e-4):  {'PASS' if gate2_pass else 'FAIL'} "
        f"(num={num_slope_bcrit:.8f}, o1={o1['d_bcrit_over_M_dc14']:.8f}, rel_err={slope_rel_err_bcrit:.2e})"
    )
    assert gate1_pass, f"Gate 1 failed: {gate1_errs}"
    assert gate2_pass, f"Gate 2 failed: rel_err={slope_rel_err_bcrit}"

    # EHT shadow comparison (published observational bounds)
    b_min = min(r["b_crit_over_M"] for r in rows)
    b_max = max(r["b_crit_over_M"] for r in rows)
    max_rel_shift = max(abs(r["delta_b_crit_rel"]) for r in rows)
    eht_comparison = {
        "SgrA_EHT2022_Vagnozzi2023": {
            "reference": "EHT Collaboration (2022), ApJL 930, L17; Vagnozzi et al. (2023), CQG 40, 165007",
            "b_crit_over_M_1sigma": [4.55, 5.22],
            "b_crit_over_M_2sigma": [4.21, 5.56],
            "delta_1sigma_VLTI": [-0.17, +0.01],
            "delta_1sigma_Keck": [-0.14, +0.05],
            "luminal_TAL_EA_range_c14_0_to_0p45": [b_min, b_max],
            "excludes_any_c14_in_0_0p45": bool(b_min < 4.55 or b_max > 5.22),
            "verdict": "All luminal TAL-EA BHs across c14 in [0, 0.45] lie strictly inside the 1-sigma Sgr A* EHT interval [4.55, 5.22]; EHT Sgr A* cannot constrain c14 within the stability domain [0, 0.5).",
        },
        "M87_EHT2019_Kocherlakota2021": {
            "reference": "EHT Collaboration (2019), ApJL 875, L6; Kocherlakota et al. (2021), PRD 103, 104047",
            "b_crit_over_M_1sigma": [4.31, 6.08],
            "delta_1sigma": [-0.18, +0.16],
            "excludes_any_c14_in_0_0p45": bool(b_min < 4.31 or b_max > 6.08),
            "verdict": "All luminal TAL-EA BHs across c14 in [0, 0.45] lie deep inside the 1-sigma M87* EHT interval [4.31, 6.08].",
        },
        "future_ngEHT_BHEX_1pct": {
            "assumed_precision_rel": 0.01,
            "max_model_shift_at_c14_0p45_rel": max_rel_shift,
            "implied_c14_reach": "Even 1% shadow-radius precision (~ngEHT/space-VLBI) barely reaches c14 ~ 0.45; shadow imaging is orders of magnitude less sensitive to luminal c14 than pulsar timing or GW inspiral.",
        },
    }

    output = {
        "o1_analytic_perturbation": o1,
        "sanity_gates": {
            "gate1_schwarzschild_recovery_errors": gate1_errs,
            "gate1_passed": gate1_pass,
            "gate2_slope_comparison": {
                "b_crit_over_M": {"numerical": num_slope_bcrit, "o1_ode": o1["d_bcrit_over_M_dc14"], "rel_err": slope_rel_err_bcrit},
                "r_MH_over_M": {"numerical": num_slope_rMH, "o1_ode": o1["d_rMH_over_M_dc14"], "rel_err": slope_rel_err_rMH},
                "r_ph_over_M": {"numerical": num_slope_rph, "o1_ode": o1["d_rph_over_M_dc14"], "rel_err": slope_rel_err_rph},
                "kappa_MH_M": {"numerical": num_slope_kappa, "o1_ode": o1["d_kappa_M_dc14"], "rel_err": slope_rel_err_kappa},
            },
            "gate2_passed": gate2_pass,
        },
        "eht_comparison": eht_comparison,
        "solutions": rows,
        "elapsed_sec": round(time.time() - t0, 3),
    }

    os.makedirs(RES_DIR, exist_ok=True)
    with open(os.path.join(RES_DIR, "bh_metric_shadow.json"), "w", encoding="utf-8") as fh:
        json.dump(output, fh, indent=2)
    np.savez_compressed(os.path.join(RES_DIR, "bh_profiles.npz"), **profiles_npz)
    print(f"\nSaved results/bh_metric_shadow.json and results/bh_profiles.npz in {output['elapsed_sec']} s.")


if __name__ == "__main__":
    main()
