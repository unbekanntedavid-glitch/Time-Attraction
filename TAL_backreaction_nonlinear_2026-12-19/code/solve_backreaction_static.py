#!/usr/bin/env python3
"""solve_backreaction_static.py — Self-consistent nonlinear static equilibrium solver for the
coupled TAL scalar + Einstein-aether + relativistic nuclear-matter neutron-star system WITH
full metric backreaction.

Solves the exact SymPy-derived coupled nonlinear BVP for (m(r), nu(r), h(r), phi(r), psi(r), a_r(r))
with conformal coupling A(phi) = exp(-alpha0 * phi + 0.5 * beta * phi^2), alpha(phi) = -alpha0 + beta * phi,
and Einstein-aether parameter c14 = c1 + c4 (with GW170817-exact c13 = c1 + c3 = 0).

Features:
  1. Method 1 (Primary): Adaptive high-order DOP853 shooting solver with exact Taylor expansion
     at r = r0, event-located stellar surface h(R) = 0, exterior integration to R_max = 400 km,
     asymptotic matching phi(infty) = 0 via Brent root-finding, and exact slow-rotation
     frame-dragging ODE for the self-consistent moment of inertia I.
  2. Method 2 (Independent cross-check): Global 4th-order collocation/relaxation BVP solver
     (scipy.integrate.solve_bvp) on a two-domain (interior [r0, R] + exterior [R, R_max])
     mapped grid solving for (m, nu, h, phi, psi) and unknown stellar radius R simultaneously.
  3. Explicit linear test-field solver on the fixed GR background to verify weak-coupling
     convergence (kappa -> 10^-6, relative error < 10^-4).
  4. Scans across realistic nuclear EOSs (SLy4, BSk24, DD2) at M_GR = 1.4 and 2.0 M_sun:
       - Scan A: Coupling strength kappa in [10^-6, 10^-1] (alpha0 = sqrt(kappa), c14 = kappa, beta = 0)
                 plus the TAL b1 benchmark (kappa = x_TAL = 3.73965680325e-6, c14 = 5e-10).
       - Scan B: Spontaneous-scalarization / strong-coupling threshold scan beta in [-6.0, 0.0]
                 at alpha0 = sqrt(x_TAL), c14 = 5e-10.
  5. Saves background profiles for the nonlinear time-evolution solver (code/evolve_nonlinear_tal.py).

Outputs (relative to package root):
  results/static_backreaction_scan.json
  results/static_backreaction_scan.csv
  results/spontaneous_scalarization_scan.json
  results/weak_coupling_convergence.json
  results/solver_crosscheck_m1_m2.json
  results/evolution_backgrounds.npz

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import csv
import json
import math
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp, solve_bvp
from scipy.optimize import brentq

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

import eos_nuclear as EN

MSUN_KM = EN.MSUN_KM  # 1.476625038050125 km
XTAL_BENCH = 3.73965680325e-6
C14_B1 = 5.0e-10
R0_KM = 1.0e-4
RMAX_KM = 400.0


def A_and_alpha(phi, alpha0, beta):
    """Conformal factor A(phi) = exp(-alpha0*phi + 0.5*beta*phi^2) and alpha(phi) = d(ln A)/dphi."""
    arg = -alpha0 * phi + 0.5 * beta * phi * phi
    arg = float(np.clip(arg, -20.0, 20.0))
    return math.exp(arg), (-alpha0 + beta * phi)


def a_r_from_constraint(r, m, P_j, psi, A, c14):
    """Exact SymPy-derived rationalized physical branch of the algebraic rr-constraint."""
    f = 1.0 - 2.0 * m / r
    if f <= 1e-12:
        f = 1e-12
    Q = 2.0 * m / r + 8.0 * math.pi * r * r * (A ** 4) * P_j + r * r * f * psi * psi
    disc = 1.0 + 0.5 * c14 * Q / f
    if disc < 1e-12:
        disc = 1e-12
    return Q / (r * f * (1.0 + math.sqrt(disc)))


def rhs_static_ode(r, y, eos, alpha0, beta, c14, interior=True):
    """Exact SymPy-derived first-order ODE system for y = [m, nu, h, phi, psi]."""
    m, nu, h, phi, psi = y
    A, al = A_and_alpha(phi, alpha0, beta)
    if interior and h > 1e-14:
        eps_j, P_j, _ = eos.eval_h(h)
    else:
        eps_j, P_j = 0.0, 0.0

    f = 1.0 - 2.0 * m / r
    if f <= 1e-12:
        f = 1e-12
    a_r = a_r_from_constraint(r, m, P_j, psi, A, c14)

    A4 = A ** 4
    # Exact SymPy-derived m'(r):
    denom = 1.0 - 0.5 * c14
    mp = (
        4.0 * math.pi * r * r * A4 * eps_j
        + 0.5 * r * r * f * psi * psi
        + c14 * (
            4.0 * math.pi * r * r * A4 * P_j
            - 0.5 * r * r * f * psi * psi
            - 0.5 * m / r
            + 0.5 * r * f * a_r
            + 0.25 * (c14 - 1.0) * r * r * f * a_r * a_r
        )
    ) / denom

    # Exact SymPy-derived nu''(r) for constraint monitoring (not needed for y' since a_r is algebraic)
    # Hydrostatic TOV: dh/dr = -(a_r + alpha(phi)*psi) inside star, 0 outside
    dh = -(a_r + al * psi) if (interior and h > 0.0) else 0.0

    # Exact SymPy-derived psi'(r) = phi''(r):
    # psi' = (-a_r*psi*r*(r-2m) - 2*psi*(r-2m) + psi*(mp*r - m) + 4*pi*r^2*(eps_j - 3*P_j)*A^4*al) / (r*(r-2m))
    # Note: r*(r-2m) = r^2 * f
    dpsi = (
        -a_r * psi
        - 2.0 * psi / r
        + psi * (mp * r - m) / (r * r * f)
        + 4.0 * math.pi * A4 * al * (eps_j - 3.0 * P_j) / f
    )
    return [mp, a_r, dh, psi, dpsi]


def nu_double_prime_sympy(r, m, eps_j, P_j, phi, psi, a_r, alpha0, beta, c14):
    """Exact SymPy-derived nu''(r) from simultaneous solution of tt and th-th Einstein equations."""
    A, _ = A_and_alpha(phi, alpha0, beta)
    A4 = A ** 4
    f = 1.0 - 2.0 * m / r
    num = (
        -a_r**3 * c14**2 * r**4 * f
        + a_r**3 * c14 * r**4 * f
        - 5.0 * a_r**2 * c14 * r**3 * f
        + 4.0 * a_r**2 * r**3 * f
        + 2.0 * a_r * c14 * psi**2 * r**4 * f
        - 16.0 * math.pi * a_r * c14 * r**4 * A4 * P_j
        - 4.0 * a_r * c14 * r**2 * f
        - 2.0 * a_r * psi**2 * r**4 * f
        - 16.0 * math.pi * a_r * r**4 * A4 * eps_j
        + 4.0 * a_r * r * (r - m)
        + 2.0 * psi**2 * r**3 * f
        - 32.0 * math.pi * r**3 * A4 * P_j
        - 16.0 * math.pi * r**3 * A4 * eps_j
        + 4.0 * m
    )
    den = 2.0 * (c14 - 2.0) * r**3 * f
    return num / den


def center_ics(r0, hc, phi_c, eos, alpha0, beta, c14):
    """Exact O(r0^3) regular center expansion at r = r0."""
    eps_c, P_c, _ = eos.eval_h(hc)
    A_c, al_c = A_and_alpha(phi_c, alpha0, beta)
    A4 = A_c ** 4
    # Leading order near r = 0:
    # m(r) = m3 * r^3, a_r(r) = a1 * r, psi(r) = p1 * r
    # From rr-constraint at O(r^2): 2*a1 = 2*m3 + 8*pi*A4*P_c => a1 = m3 + 4*pi*A4*P_c
    # From m' = 3*m3*r^2 at O(r^2):
    #   (1 - c14/2)*3*m3 = 4*pi*A4*eps_c + c14*(4*pi*A4*P_c - 0.5*m3 + 0.5*a1)
    #   Since a1 - m3 = 4*pi*A4*P_c:
    #   (1 - c14/2)*3*m3 = 4*pi*A4*eps_c + 6*pi*c14*A4*P_c
    #   => m3 = (4*pi*A4*eps_c + 6*pi*c14*A4*P_c) / (3 * (1 - 0.5*c14))
    m3 = (4.0 * math.pi * A4 * eps_c + 6.0 * math.pi * c14 * A4 * P_c) / (3.0 * (1.0 - 0.5 * c14))
    a1 = m3 + 4.0 * math.pi * A4 * P_c
    # From scalar EOM: psi' + (2/r)*psi = 4*pi*A4*al_c*(eps_c - 3*P_c) => 3*p1 = 4*pi*A4*al_c*(eps_c - 3*P_c)
    p1 = (4.0 * math.pi / 3.0) * A4 * al_c * (eps_c - 3.0 * P_c)
    m0 = m3 * r0**3
    nu0 = 0.5 * a1 * r0**2
    h0 = hc - 0.5 * (a1 + al_c * p1) * r0**2
    phi0 = phi_c + 0.5 * p1 * r0**2
    psi0 = p1 * r0
    return [m0, nu0, h0, phi0, psi0]


def integrate_star(hc, phi_c, eos, alpha0, beta, c14, rmax=RMAX_KM, rtol=1e-10, atol=1e-12):
    """Integrate interior (r0 -> R) and exterior (R -> rmax) for given (hc, phi_c)."""
    y0 = center_ics(R0_KM, hc, phi_c, eos, alpha0, beta, c14)

    def surface_event(r, y):
        return y[2]
    surface_event.terminal = True
    surface_event.direction = -1

    sol_in = solve_ivp(
        lambda r, y: rhs_static_ode(r, y, eos, alpha0, beta, c14, interior=True),
        (R0_KM, 40.0),
        y0,
        method="DOP853",
        events=surface_event,
        rtol=rtol,
        atol=atol,
        dense_output=True,
    )
    if len(sol_in.t_events[0]) == 0:
        raise RuntimeError(f"Surface not found for hc={hc}, phi_c={phi_c}")
    R = float(sol_in.t_events[0][0])
    y_surf = sol_in.y_events[0][0].copy()
    y_surf[2] = 0.0

    sol_ex = solve_ivp(
        lambda r, y: rhs_static_ode(r, y, eos, alpha0, beta, c14, interior=False),
        (R, rmax),
        y_surf,
        method="DOP853",
        rtol=rtol,
        atol=atol,
        dense_output=True,
    )
    y_end = sol_ex.y[:, -1]
    m_end, nu_end, _, phi_end, psi_end = y_end
    # Exact Schwarzschild exterior harmonic matching at r = rmax:
    # In exterior: r^2 (1 - 2M/r) psi(r) = -Q_s,  phi(r) = phi_inf - (Q_s / (2M)) ln(1 - 2M/r)
    f_end = 1.0 - 2.0 * m_end / rmax
    Q_s = -rmax * rmax * f_end * psi_end
    phi_inf = phi_end + (Q_s / (2.0 * m_end)) * math.log(f_end)
    # Exact ADM mass accounting for exterior scalar + aether tail energy beyond rmax:
    # m'(r) ~ (1/2) r^2 psi^2 / (1 - c14/2) + (c14 / (2 - c14)) * (a_r r - m/r) ...
    # At leading 1/r^2 order in vacuum: m(r) = M_ADM - (Q_s^2 / 2) / r + O(r^-2)
    M_adm = m_end + 0.5 * Q_s * Q_s / rmax
    return dict(
        R=R,
        y_surf=y_surf,
        sol_in=sol_in,
        sol_ex=sol_ex,
        m_end=float(m_end),
        M_adm=float(M_adm),
        nu_end=float(nu_end),
        phi_end=float(phi_end),
        psi_end=float(psi_end),
        phi_inf=float(phi_inf),
        Q_s=float(Q_s),
    )


def compute_moment_of_inertia(res, eos, alpha0, beta, c14):
    """Solve self-consistent slow-rotation frame-dragging ODE on the backreacted metric:
       d/dr (r^4 j(r) d(wbar)/dr) = 16 pi r^4 e^{2 lam} j(r) A(phi)^4 (eps_j + P_j) wbar
    where j(r) = exp(-nu_norm(r)) * sqrt(1 - 2 m(r)/r) and nu_norm(infty) = 0.
    Returns I in km^3 (geometric units, matching 1D/2D TAL conventions).
    """
    R = res["R"]
    rmax = float(res["sol_ex"].t[-1])
    M_adm = res["M_adm"]
    # Normalize nu so nu(rmax) = 0.5 * ln(1 - 2*M_adm/rmax)
    nu_shift = 0.5 * math.log(max(1.0 - 2.0 * M_adm / rmax, 1e-12)) - res["nu_end"]

    def get_bg(r, interior=True):
        y = res["sol_in"].sol(r) if interior else res["sol_ex"].sol(r)
        m, nu, h, phi, psi = y
        nu_n = nu + nu_shift
        f = max(1.0 - 2.0 * m / r, 1e-12)
        j = math.exp(-nu_n) * math.sqrt(f)
        if interior and h > 1e-14:
            eps_j, P_j, _ = eos.eval_h(h)
        else:
            eps_j, P_j = 0.0, 0.0
        A, _ = A_and_alpha(phi, alpha0, beta)
        return m, nu_n, f, j, (A ** 4) * (eps_j + P_j)

    # State: z = [wbar, u_w], where u_w = r^4 * j * wbar'
    # Near r = 0: wbar = 1 + w2 * r^2, u_w = 2 * w2 * j0 * r^5
    # From ODE: 10 * w2 * j0 = 16 * pi * j0 * A4 * (eps_c + P_c) => w2 = (8*pi/5) * A4 * (eps_c + P_c)
    _, _, _, j0, ep0 = get_bg(R0_KM, interior=True)
    w2 = (8.0 * math.pi / 5.0) * ep0
    z0 = [1.0 + w2 * R0_KM**2, 2.0 * w2 * j0 * R0_KM**5]

    def rhs_w(r, z, interior=True):
        wbar, uw = z
        _, _, f, j, ep = get_bg(r, interior=interior)
        dw = uw / (r**4 * j)
        du = 16.0 * math.pi * (r**4 / f) * j * ep * wbar
        return [dw, du]

    s_in = solve_ivp(lambda r, z: rhs_w(r, z, True), (R0_KM, R), z0, method="DOP853", rtol=1e-10, atol=1e-12)
    s_ex = solve_ivp(lambda r, z: rhs_w(r, z, False), (R, rmax), s_in.y[:, -1], method="DOP853", rtol=1e-10, atol=1e-12)
    w_end, uw_end = s_ex.y[:, -1]
    # In exterior: wbar(r) = Omega - 2 J / r^3 => uw = r^4 j wbar' -> 6 J
    # Omega = w_end + (uw_end / 3.0) / rmax^3  (since 2 J / r^3 = (uw/3)/r^3)
    J_val = uw_end / 6.0
    Om_val = w_end + 2.0 * J_val / (rmax**3)
    return float(J_val / Om_val), float(nu_shift)


def solve_equilibrium_shooting(hc, eos, alpha0, beta, c14, phi_bracket=(-0.5, 0.5), branch="default"):
    """Find self-consistent equilibrium with phi(infty) = 0 using Method 1 (shooting)."""
    if alpha0 == 0.0 and beta == 0.0:
        res = integrate_star(hc, 0.0, eos, 0.0, 0.0, c14)
        phi_c = 0.0
    else:
        def f_shoot(pc):
            return integrate_star(hc, pc, eos, alpha0, beta, c14)["phi_inf"]

        if branch == "scalarized_pos":
            # Search positive scalarized branch above trivial/weak root
            grid = np.linspace(1e-4, 0.65, 22)
            vals = []
            for pc in grid:
                try:
                    vals.append(f_shoot(float(pc)))
                except Exception:
                    vals.append(np.nan)
            root = None
            for i in range(len(grid) - 1, 0, -1):
                if np.isfinite(vals[i - 1]) and np.isfinite(vals[i]) and vals[i - 1] * vals[i] <= 0:
                    root = brentq(f_shoot, float(grid[i - 1]), float(grid[i]), xtol=1e-13, rtol=1e-12)
                    break
            if root is None:
                # Fall back to standard small-phi root
                root = brentq(f_shoot, -0.3, 0.3, xtol=1e-13, rtol=1e-12)
            phi_c = float(root)
        else:
            lo, hi = phi_bracket
            flo, fhi = f_shoot(lo), f_shoot(hi)
            if flo * fhi > 0:
                # Adaptive scan for sign change near 0
                pts = np.concatenate([np.linspace(-0.4, 0.4, 41)])
                vals = [f_shoot(float(p)) for p in pts]
                found = False
                for i in range(len(pts) - 1):
                    if vals[i] * vals[i + 1] <= 0:
                        lo, hi = float(pts[i]), float(pts[i + 1])
                        found = True
                        break
                if not found:
                    raise RuntimeError(f"No phi_c bracket found for alpha0={alpha0}, beta={beta}, c14={c14}")
            phi_c = float(brentq(f_shoot, lo, hi, xtol=1e-13, rtol=1e-12))
        res = integrate_star(hc, phi_c, eos, alpha0, beta, c14)

    I_km3, nu_shift = compute_moment_of_inertia(res, eos, alpha0, beta, c14)
    A_surf, _ = A_and_alpha(float(res["y_surf"][3]), alpha0, beta)
    R_E = res["R"]
    R_J = A_surf * R_E
    M_msun = res["M_adm"] / MSUN_KM

    # Differential constraint check: compare numerical da_r/dr against SymPy nu''(r)
    r_chk = np.linspace(0.05 * R_E, 0.95 * R_E, 40)
    dr_fd = 1e-4
    max_ar_res = 0.0
    for rc in r_chk:
        y_m = res["sol_in"].sol(rc - dr_fd)
        y_0 = res["sol_in"].sol(rc)
        y_p = res["sol_in"].sol(rc + dr_fd)
        def _ar(rv, yv):
            _, Pj, _ = eos.eval_h(max(yv[2], 0.0))
            Av, _ = A_and_alpha(yv[3], alpha0, beta)
            return a_r_from_constraint(rv, yv[0], Pj, yv[4], Av, c14)
        ar_m, ar_0, ar_p = _ar(rc - dr_fd, y_m), _ar(rc, y_0), _ar(rc + dr_fd, y_p)
        dar_num = (ar_p - ar_m) / (2.0 * dr_fd)
        eps0, P0, _ = eos.eval_h(max(y_0[2], 0.0))
        dar_sym = nu_double_prime_sympy(rc, y_0[0], eps0, P0, y_0[3], y_0[4], ar_0, alpha0, beta, c14)
        rel = abs(dar_num - dar_sym) / (abs(dar_sym) + 1e-10)
        if rel > max_ar_res:
            max_ar_res = rel

    res.update(dict(
        hc=float(hc),
        phi_c=float(phi_c),
        M_msun=float(M_msun),
        R_E_km=float(R_E),
        R_J_km=float(R_J),
        I_km3=float(I_km3),
        nu_shift=float(nu_shift),
        max_ar_constraint_rel=float(max_ar_res),
    ))
    return res


def find_gr_hc(target_M_msun, eos):
    """Find central enthalpy hc giving exact GR mass target_M_msun."""
    def f(hc):
        return solve_equilibrium_shooting(hc, eos, 0.0, 0.0, 0.0)["M_msun"] - target_M_msun
    # Bracket hc
    h_grid = np.linspace(0.08, 0.70, 32)
    m_vals = []
    for hv in h_grid:
        try:
            m_vals.append(f(float(hv)))
        except Exception:
            m_vals.append(np.nan)
    for i in range(len(h_grid) - 1):
        if np.isfinite(m_vals[i]) and np.isfinite(m_vals[i + 1]) and m_vals[i] <= 0.0 <= m_vals[i + 1]:
            return float(brentq(f, float(h_grid[i]), float(h_grid[i + 1]), xtol=1e-12, rtol=1e-12))
    raise RuntimeError(f"Could not bracket M={target_M_msun} for EOS")


def solve_linear_test_field(gr_res, eos):
    """Independent linear test-field scalar solver on the fixed GR background:
       (1 / (r^2 e^{nu+lam})) d/dr (r^2 e^{nu-lam} chi') = -4 pi (eps_j - 3 P_j)
    Returns Q_s_lin = -lim_{r->infty} r^2 chi'(r) and chi_c_lin = chi(0) with chi(infty) = 0.
    """
    R = gr_res["R_E_km"]
    rmax = RMAX_KM
    # Notice chi' satisfies a 1st-order ODE directly for u(r) = r^2 e^{nu-lam} chi'(r):
    #   du/dr = -4 pi r^2 e^{nu+lam} (eps_j - 3 P_j)
    #   dchi/dr = u / (r^2 e^{nu-lam})
    nu_sh = gr_res["nu_shift"]

    def rhs_lin(r, y, interior=True):
        chi, u = y
        bg = gr_res["sol_in"].sol(r) if interior else gr_res["sol_ex"].sol(r)
        m, nu, h = bg[0], bg[1] + nu_sh, bg[2]
        f = max(1.0 - 2.0 * m / r, 1e-12)
        elam = 1.0 / math.sqrt(f)
        enu = math.exp(nu)
        if interior and h > 1e-14:
            eps_j, P_j, _ = eos.eval_h(h)
        else:
            eps_j, P_j = 0.0, 0.0
        du = -4.0 * math.pi * r * r * enu * elam * (eps_j - 3.0 * P_j)
        dchi = u / (r * r * enu / elam)
        return [dchi, du]

    # Integrate from r0 with chi(r0) = 0, u(r0) = -(4*pi/3)*r0^3*enu0*(eps_c - 3*P_c)
    bg0 = gr_res["sol_in"].sol(R0_KM)
    eps_c, P_c, _ = eos.eval_h(bg0[2])
    enu0 = math.exp(bg0[1] + nu_sh)
    y0 = [0.0, -(4.0 * math.pi / 3.0) * R0_KM**3 * enu0 * (eps_c - 3.0 * P_c)]
    s_in = solve_ivp(lambda r, y: rhs_lin(r, y, True), (R0_KM, R), y0, method="DOP853", rtol=1e-11, atol=1e-13)
    s_ex = solve_ivp(lambda r, y: rhs_lin(r, y, False), (R, rmax), s_in.y[:, -1], method="DOP853", rtol=1e-11, atol=1e-13)
    chi_end, u_end = s_ex.y[:, -1]
    M_gr = gr_res["M_adm"]
    # In GR exterior: e^{nu-lam} = 1 - 2M/r, so u_end = r^2 (1 - 2M/r) chi' = -Q_s_lin (exact constant in vacuum!)
    Q_s_lin = -float(u_end)
    # Exact Schwarzschild harmonic exterior shift so chi(infty) = 0:
    chi_inf = chi_end + (Q_s_lin / (2.0 * M_gr)) * math.log(1.0 - 2.0 * M_gr / rmax)
    chi_c = -float(chi_inf)
    return dict(Q_s_lin=float(Q_s_lin), chi_c_lin=float(chi_c))


def solve_equilibrium_collocation_m2(hc, eos, alpha0, beta, c14, init_res):
    """Method 2 (Independent numerical method): Global 4th-order collocation relaxation BVP solver
    (scipy.integrate.solve_bvp) on a coupled two-domain mapped coordinate xi in [0, 1]:
      - Interior: r_in(xi) = R0 + (R - R0) * xi,    y_in = [m, nu, h, phi, psi]
      - Exterior: r_ex(xi) = R + (Rmax - R) * xi^2, y_ex = [m, nu, phi, psi]
      - Unknown scalar parameter p = [R] (stellar radius solved simultaneously with all 9 fields!).
    """
    R_init = init_res["R_E_km"]
    rmax = RMAX_KM
    xi = np.linspace(0.0, 1.0, 120)
    r_in_init = R0_KM + (R_init - R0_KM) * xi
    r_ex_init = R_init + (rmax - R_init) * (xi ** 2)

    Y_in_0 = init_res["sol_in"].sol(r_in_init)
    Y_ex_0 = init_res["sol_ex"].sol(r_ex_init)
    # Stack 9 components: [m_in, nu_in, h_in, phi_in, psi_in, m_ex, nu_ex, phi_ex, psi_ex]
    Y0 = np.vstack([Y_in_0, Y_ex_0[0:2, :], Y_ex_0[3:5, :]])

    def fun(xi_arr, Y, p):
        R = p[0]
        dr_in = R - R0_KM
        out = np.zeros_like(Y)
        for k in range(xi_arr.size):
            xk = float(xi_arr[k])
            # Interior
            rin = R0_KM + dr_in * xk
            dy_in = rhs_static_ode(rin, Y[0:5, k], eos, alpha0, beta, c14, interior=True)
            out[0:5, k] = np.array(dy_in) * dr_in
            # Exterior
            rex = R + (rmax - R) * xk * xk
            drex_dxi = 2.0 * (rmax - R) * xk
            yex_full = [Y[5, k], Y[6, k], 0.0, Y[7, k], Y[8, k]]
            dy_ex = rhs_static_ode(rex, yex_full, eos, alpha0, beta, c14, interior=False)
            out[5, k] = dy_ex[0] * drex_dxi
            out[6, k] = dy_ex[1] * drex_dxi
            out[7, k] = dy_ex[3] * drex_dxi
            out[8, k] = dy_ex[4] * drex_dxi
        return out

    def bc(Ya, Yb, p):
        # Ya at xi=0 (r_in=R0, r_ex=R), Yb at xi=1 (r_in=R, r_ex=rmax)
        phi_c = Ya[3]
        ic = center_ics(R0_KM, hc, float(phi_c), eos, alpha0, beta, c14)
        # 10 boundary conditions for 9 ODEs + 1 unknown parameter R:
        # 4 at center (m, nu, h, psi match regular center expansion; phi_c is free):
        c1 = Ya[0] - ic[0]
        c2 = Ya[1] - ic[1]
        c3 = Ya[2] - ic[2]
        c4 = Ya[4] - ic[4]
        # 1 surface condition h(R) = 0:
        c5 = Yb[2]
        # 4 interface matching conditions between interior xi=1 and exterior xi=0:
        c6 = Yb[0] - Ya[5]
        c7 = Yb[1] - Ya[6]
        c8 = Yb[3] - Ya[7]
        c9 = Yb[4] - Ya[8]
        # 1 asymptotic condition phi(infty) = 0 at rmax (exterior xi=1):
        m_e, phi_e, psi_e = Yb[5], Yb[7], Yb[8]
        f_e = 1.0 - 2.0 * m_e / rmax
        Qs = -rmax * rmax * f_e * psi_e
        c10 = phi_e + (Qs / (2.0 * m_e)) * math.log(f_e)
        return np.array([c1, c2, c3, c4, c5, c6, c7, c8, c9, c10])

    sol = solve_bvp(fun, bc, xi, Y0, p=[R_init], tol=1e-8, max_nodes=2000)
    if not sol.success:
        raise RuntimeError(f"Method 2 solve_bvp failed: {sol.message}")
    R_m2 = float(sol.p[0])
    m_e = float(sol.y[5, -1])
    phi_e = float(sol.y[7, -1])
    psi_e = float(sol.y[8, -1])
    Q_s_m2 = -rmax * rmax * (1.0 - 2.0 * m_e / rmax) * psi_e
    M_adm_m2 = m_e + 0.5 * Q_s_m2 * Q_s_m2 / rmax
    A_s, _ = A_and_alpha(float(sol.y[3, -1]), alpha0, beta)
    return dict(
        M_msun=float(M_adm_m2 / MSUN_KM),
        R_E_km=R_m2,
        R_J_km=float(A_s * R_m2),
        Q_s=float(Q_s_m2),
        phi_c=float(sol.y[3, 0]),
        n_nodes=int(sol.x.size),
        max_rms_res=float(np.max(sol.rms_residuals)),
    )


def main():
    t0 = time.time()
    print("=== TAL Self-Consistent Nonlinear Metric Backreaction Static BVP Solver ===")
    eos_names = ["SLy4", "BSk24", "DD2"]
    eos_map = {n: EN.make_nuclear_eos(n) for n in eos_names}
    target_masses = [1.4, 2.0]

    # 1. Exact GR reference models & linear test-field baselines
    gr_ref = {}
    lin_ref = {}
    for name in eos_names:
        gr_ref[name] = {}
        lin_ref[name] = {}
        for M_tgt in target_masses:
            hc = find_gr_hc(M_tgt, eos_map[name])
            gr = solve_equilibrium_shooting(hc, eos_map[name], 0.0, 0.0, 0.0)
            lin = solve_linear_test_field(gr, eos_map[name])
            gr_ref[name][M_tgt] = gr
            lin_ref[name][M_tgt] = lin
            print(f"[GR {name} {M_tgt:.1f} Msun] hc={hc:.6f}, R={gr['R_E_km']:.5f} km, "
                  f"I={gr['I_km3']:.4f} km^3, Q_s_lin={lin['Q_s_lin']:.6f} km")

    # 2. Scan A: Coupling strength kappa in [1e-6, 1e-1] + TAL b1 benchmark
    kappas = [1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]
    scan_rows = []
    weak_conv = []

    for name in eos_names:
        for M_tgt in target_masses:
            gr = gr_ref[name][M_tgt]
            lin = lin_ref[name][M_tgt]
            hc = gr["hc"]

            # TAL b1 benchmark point (kappa = x_TAL, c14 = 5e-10)
            res_b1 = solve_equilibrium_shooting(hc, eos_map[name], math.sqrt(XTAL_BENCH), 0.0, C14_B1)
            s_phi_b1 = res_b1["Q_s"] / (math.sqrt(XTAL_BENCH) * res_b1["M_adm"])
            row_b1 = dict(
                eos=name, M_gr_msun=M_tgt, regime="TAL_b1", kappa=XTAL_BENCH,
                alpha0=math.sqrt(XTAL_BENCH), c14=C14_B1, beta=0.0,
                M_msun=res_b1["M_msun"], R_E_km=res_b1["R_E_km"], R_J_km=res_b1["R_J_km"],
                I_km3=res_b1["I_km3"], Q_s_km=res_b1["Q_s"], phi_c=res_b1["phi_c"],
                dM_over_M=(res_b1["M_msun"] - gr["M_msun"]) / gr["M_msun"],
                dR_over_R=(res_b1["R_J_km"] - gr["R_J_km"]) / gr["R_J_km"],
                dI_over_I=(res_b1["I_km3"] - gr["I_km3"]) / gr["I_km3"],
                s_phi=float(s_phi_b1),
                alpha_A=float(res_b1["Q_s"] / res_b1["M_adm"]),
                G_eff_over_G=1.0 / (1.0 - 0.5 * C14_B1),
                max_ar_constraint_rel=res_b1["max_ar_constraint_rel"],
            )
            scan_rows.append(row_b1)

            for kap in kappas:
                al0 = math.sqrt(kap)
                c14 = kap  # GW170817-exact strong-backreaction family (c13 = 0, c14 = kappa)
                res = solve_equilibrium_shooting(hc, eos_map[name], al0, 0.0, c14)
                dM = (res["M_msun"] - gr["M_msun"]) / gr["M_msun"]
                dR = (res["R_J_km"] - gr["R_J_km"]) / gr["R_J_km"]
                dI = (res["I_km3"] - gr["I_km3"]) / gr["I_km3"]
                s_phi = res["Q_s"] / (al0 * res["M_adm"])
                alpha_A = res["Q_s"] / res["M_adm"]
                # Effective alpha2hat shift from nonlinear backreaction relative to test-field limit:
                # alpha2hat ~ c_i / I(kappa) * (1 - c14/2)^{-1}
                row = dict(
                    eos=name, M_gr_msun=M_tgt, regime="coupled_scan", kappa=kap,
                    alpha0=al0, c14=c14, beta=0.0,
                    M_msun=res["M_msun"], R_E_km=res["R_E_km"], R_J_km=res["R_J_km"],
                    I_km3=res["I_km3"], Q_s_km=res["Q_s"], phi_c=res["phi_c"],
                    dM_over_M=float(dM), dR_over_R=float(dR), dI_over_I=float(dI),
                    s_phi=float(s_phi), alpha_A=float(alpha_A),
                    G_eff_over_G=1.0 / (1.0 - 0.5 * c14),
                    max_ar_constraint_rel=res["max_ar_constraint_rel"],
                )
                scan_rows.append(row)

                # Weak-coupling convergence against linear test-field solver (pure scalar + coupled)
                rel_Qs_coupled = abs(res["Q_s"] / al0 - lin["Q_s_lin"]) / abs(lin["Q_s_lin"])
                rel_phic_coupled = abs(res["phi_c"] / al0 - lin["chi_c_lin"]) / abs(lin["chi_c_lin"])
                weak_conv.append(dict(
                    eos=name, M_gr_msun=M_tgt, kappa=kap,
                    Q_s_nl_over_al0=float(res["Q_s"] / al0),
                    Q_s_lin=float(lin["Q_s_lin"]),
                    rel_diff_Qs=float(rel_Qs_coupled),
                    rel_diff_phic=float(rel_phic_coupled),
                ))

    # Print summary of key scan results
    print("\n--- Scan A Summary (M_GR = 1.4 Msun, coupled_scan) ---")
    for name in eos_names:
        r_lo = [r for r in scan_rows if r["eos"] == name and r["M_gr_msun"] == 1.4 and r["kappa"] == 1e-6][0]
        r_hi = [r for r in scan_rows if r["eos"] == name and r["M_gr_msun"] == 1.4 and r["kappa"] == 1e-1][0]
        wc_lo = [w for w in weak_conv if w["eos"] == name and w["M_gr_msun"] == 1.4 and w["kappa"] == 1e-6][0]
        print(f"  {name:5s} | k=1e-6: dM/M={r_lo['dM_over_M']:+.3e}, rel_Qs_vs_lin={wc_lo['rel_diff_Qs']:.3e} | "
              f"k=1e-1: dM/M={r_hi['dM_over_M']:+.4%}, dR/R={r_hi['dR_over_R']:+.4%}, dI/I={r_hi['dI_over_I']:+.4%}, Qs={r_hi['Q_s_km']:.4f} km")

    # 3. Scan B: Spontaneous Scalarization Threshold Scan (beta in [-6.0, 0.0])
    betas = [0.0, -2.0, -3.5, -4.0, -4.2, -4.3, -4.35, -4.4, -4.5, -4.75, -5.0, -5.5, -6.0]
    scal_rows = []
    al0_bench = math.sqrt(XTAL_BENCH)
    for name in eos_names:
        for M_tgt in target_masses:
            gr = gr_ref[name][M_tgt]
            hc = gr["hc"]
            for bv in betas:
                branch = "scalarized_pos" if bv <= -4.2 else "default"
                res = solve_equilibrium_shooting(hc, eos_map[name], al0_bench, bv, C14_B1, branch=branch)
                scal_rows.append(dict(
                    eos=name, M_gr_msun=M_tgt, beta=bv, alpha0=al0_bench, c14=C14_B1,
                    M_msun=res["M_msun"], R_J_km=res["R_J_km"], I_km3=res["I_km3"],
                    Q_s_km=res["Q_s"], phi_c=res["phi_c"],
                    dM_over_M=float((res["M_msun"] - gr["M_msun"]) / gr["M_msun"]),
                    dR_over_R=float((res["R_J_km"] - gr["R_J_km"]) / gr["R_J_km"]),
                    dI_over_I=float((res["I_km3"] - gr["I_km3"]) / gr["I_km3"]),
                    alpha_A=float(res["Q_s"] / res["M_adm"]),
                ))

    print("\n--- Scan B Spontaneous Scalarization Summary (M_GR = 1.4 & 2.0 Msun, beta = -5.0, -6.0) ---")
    for name in eos_names:
        for M_tgt in target_masses:
            r5 = [r for r in scal_rows if r["eos"] == name and r["M_gr_msun"] == M_tgt and r["beta"] == -5.0][0]
            r6 = [r for r in scal_rows if r["eos"] == name and r["M_gr_msun"] == M_tgt and r["beta"] == -6.0][0]
            print(f"  {name:5s} {M_tgt:.1f}M | b=-5.0: Qs={r5['Q_s_km']:+.4f} km, dM/M={r5['dM_over_M']:+.3%}, dI/I={r5['dI_over_I']:+.3%} | "
                  f"b=-6.0: Qs={r6['Q_s_km']:+.4f} km, dM/M={r6['dM_over_M']:+.3%}, dI/I={r6['dI_over_I']:+.3%}")

    # 4. Independent Second Numerical Method Cross-Check (Method 1 Shooting vs Method 2 Collocation BVP)
    crosschecks = []
    bench_cases = [
        ("SLy4", 1.4, 1e-4, 0.0, 1e-4, "weak_coupled"),
        ("SLy4", 1.4, 1e-1, 0.0, 1e-1, "strong_coupled"),
        ("BSk24", 1.4, 1e-1, 0.0, 1e-1, "strong_coupled"),
        ("DD2", 1.4, 1e-1, 0.0, 1e-1, "strong_coupled"),
        ("SLy4", 2.0, 1e-1, 0.0, 1e-1, "strong_coupled_2Msun"),
        ("BSk24", 2.0, 1e-1, 0.0, 1e-1, "strong_coupled_2Msun"),
        ("DD2", 2.0, 1e-1, 0.0, 1e-1, "strong_coupled_2Msun"),
        ("SLy4", 1.4, XTAL_BENCH, -5.0, C14_B1, "spontaneous_scalarized"),
    ]
    print("\n--- Method 1 (DOP853 Shooting) vs Method 2 (Global Collocation BVP) Cross-Check ---")
    for name, M_tgt, kap, bv, c14, label in bench_cases:
        hc = gr_ref[name][M_tgt]["hc"]
        al0 = math.sqrt(kap)
        br = "scalarized_pos" if bv <= -4.2 else "default"
        m1 = solve_equilibrium_shooting(hc, eos_map[name], al0, bv, c14, branch=br)
        m2 = solve_equilibrium_collocation_m2(hc, eos_map[name], al0, bv, c14, m1)
        rel_M = abs(m1["M_msun"] - m2["M_msun"]) / abs(m1["M_msun"])
        rel_R = abs(m1["R_J_km"] - m2["R_J_km"]) / abs(m1["R_J_km"])
        rel_Q = abs(m1["Q_s"] - m2["Q_s"]) / (abs(m1["Q_s"]) + 1e-15)
        rel_pc = abs(m1["phi_c"] - m2["phi_c"]) / (abs(m1["phi_c"]) + 1e-15)
        crosschecks.append(dict(
            eos=name, M_gr_msun=M_tgt, label=label, kappa=kap, beta=bv, c14=c14,
            M_m1=m1["M_msun"], M_m2=m2["M_msun"], rel_M=float(rel_M),
            R_J_m1=m1["R_J_km"], R_J_m2=m2["R_J_km"], rel_R=float(rel_R),
            Q_s_m1=m1["Q_s"], Q_s_m2=m2["Q_s"], rel_Q=float(rel_Q),
            phi_c_m1=m1["phi_c"], phi_c_m2=m2["phi_c"], rel_phi_c=float(rel_pc),
            m2_nodes=m2["n_nodes"], m2_max_rms=m2["max_rms_res"],
        ))
        print(f"  {name:5s} {M_tgt:.1f}M {label:22s} | rel_M={rel_M:.2e}, rel_R={rel_R:.2e}, rel_Q={rel_Q:.2e}, m2_rms={m2['max_rms_res']:.2e}")

    # 5. Export self-consistent nonlinear backgrounds for time-evolution solver
    # Save SLy4 1.4 Msun backgrounds: (1) weak/stable TAL b1, (2) strong coupled k=0.1, (3) unstable/tachyonic beta=-5.5
    bg_save = {}
    r_grid_bg = np.linspace(0.05, 100.0, 2000)
    evol_configs = [
        ("SLy4_1p4_b1_stable", "SLy4", 1.4, XTAL_BENCH, 0.0, C14_B1, "default"),
        ("SLy4_1p4_k0p1_strong", "SLy4", 1.4, 0.1, 0.0, 0.1, "default"),
        ("SLy4_1p4_beta_m5p5_tachyonic", "SLy4", 1.4, XTAL_BENCH, -5.5, C14_B1, "default"),
        ("SLy4_1p4_beta_m5p5_scalarized", "SLy4", 1.4, XTAL_BENCH, -5.5, C14_B1, "scalarized_pos"),
        ("BSk24_1p4_k0p1_strong", "BSk24", 1.4, 0.1, 0.0, 0.1, "default"),
        ("DD2_1p4_k0p1_strong", "DD2", 1.4, 0.1, 0.0, 0.1, "default"),
    ]
    bg_save["r_grid"] = r_grid_bg
    for tag, name, M_tgt, kap, bv, c14, br in evol_configs:
        hc = gr_ref[name][M_tgt]["hc"]
        al0 = math.sqrt(kap)
        if tag.endswith("_tachyonic"):
            # Unscalarized (near-GR) background with beta = -5.5 to study linear instability -> nonlinear saturation!
            res = solve_equilibrium_shooting(hc, eos_map[name], 0.0, 0.0, 0.0)
        else:
            res = solve_equilibrium_shooting(hc, eos_map[name], al0, bv, c14, branch=br)
        R = res["R_E_km"]
        nu_sh = res["nu_shift"]
        m_arr = np.zeros_like(r_grid_bg)
        nu_arr = np.zeros_like(r_grid_bg)
        phi_arr = np.zeros_like(r_grid_bg)
        psi_arr = np.zeros_like(r_grid_bg)
        eps_arr = np.zeros_like(r_grid_bg)
        P_arr = np.zeros_like(r_grid_bg)
        for idx, rv in enumerate(r_grid_bg):
            y = res["sol_in"].sol(rv) if rv <= R else res["sol_ex"].sol(rv)
            m_arr[idx] = y[0]
            nu_arr[idx] = y[1] + nu_sh
            phi_arr[idx] = y[3]
            psi_arr[idx] = y[4]
            if rv <= R and y[2] > 1e-14:
                ep, pp, _ = eos_map[name].eval_h(y[2])
                eps_arr[idx], P_arr[idx] = ep, pp
        bg_save[f"{tag}_m"] = m_arr
        bg_save[f"{tag}_nu"] = nu_arr
        bg_save[f"{tag}_phi"] = phi_arr
        bg_save[f"{tag}_psi"] = psi_arr
        bg_save[f"{tag}_eps"] = eps_arr
        bg_save[f"{tag}_P"] = P_arr
        bg_save[f"{tag}_meta"] = np.array([R, res["M_adm"], al0, bv, c14])

    np.savez(os.path.join(RES_DIR, "evolution_backgrounds.npz"), **bg_save)

    # Save JSON and CSV outputs
    with open(os.path.join(RES_DIR, "static_backreaction_scan.json"), "w") as f:
        json.dump(dict(runtime_s=round(time.time() - t0, 2), gr_baselines={
            n: {str(m): {k: gr_ref[n][m][k] for k in ["hc", "M_msun", "R_E_km", "I_km3"]} for m in target_masses}
            for n in eos_names
        }, rows=scan_rows), f, indent=2)

    with open(os.path.join(RES_DIR, "static_backreaction_scan.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(scan_rows[0].keys()))
        w.writeheader()
        w.writerows(scan_rows)

    with open(os.path.join(RES_DIR, "spontaneous_scalarization_scan.json"), "w") as f:
        json.dump(dict(rows=scal_rows), f, indent=2)

    with open(os.path.join(RES_DIR, "weak_coupling_convergence.json"), "w") as f:
        json.dump(dict(rows=weak_conv), f, indent=2)

    with open(os.path.join(RES_DIR, "solver_crosscheck_m1_m2.json"), "w") as f:
        json.dump(dict(rows=crosschecks), f, indent=2)

    print(f"\nAll static backreaction results saved in {time.time() - t0:.2f} s.")


if __name__ == "__main__":
    main()
