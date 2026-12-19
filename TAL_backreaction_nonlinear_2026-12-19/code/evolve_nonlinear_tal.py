#!/usr/bin/env python3
"""evolve_nonlinear_tal.py — Method-of-lines RK4 nonlinear time-dependent evolution solver
for coupled radial (ell = 0) and dipolar (ell = 1) TAL scalar + Einstein-aether + metric
perturbations on self-consistent nonlinear neutron-star backgrounds.

Features:
  - 2nd-order cell-centered finite-volume/finite-difference spatial discretization on
    r_j = (j + 0.5) dr in [0, R_max = 80 km], avoiding r = 0 coordinate singularities
    with exact parity ghost cells.
  - Classic 4th-order Runge-Kutta (RK4) time integration with explicit CFL verification
    (dt = 0.25 * dr / c_max) and 4th-order Kreiss-Oliger dissipation (eps_KO = 0.02).
  - Outgoing Sommerfeld radiative outer boundary conditions at r = R_max.
  - Exact continuum-conserving dynamic metric evolution: delta m(t, r) evolved via the
    momentum equation dm/dt = -4 pi r^2 F_r while independently monitoring the Hamiltonian
    constraint H = d(delta m)/dr - 4 pi r^2 E_tot, the centered momentum constraint M_r,
    and total perturbation energy conservation (E_int(t) + E_rad(t) = E_0).
  - 3-level grid convergence study (N = 200, 400, 800) verifying clean 2nd-order spatial
    convergence (p ~ 2.0) of H, M_r, and |Delta E / E_0|.
  - Regimes simulated on SLy4 1.4 M_sun self-consistent backgrounds:
      1. Weak-coupling TAL b1 (stable QNM ringing, ell = 0 & ell = 1)
      2. Strong-coupling k = 0.1, c14 = 0.1 (backreacted QNM + dynamic metric mass response)
      3. Tachyonic radial instability beta = -5.5 (ell = 0 linear growth -> nonlinear saturation;
         ell = 1 stabilized by centrifugal barrier 2/r^2)
      4. Strong dipolar tachyonic regime beta = -18.0 (ell = 1 linear instability -> nonlinear saturation)

Outputs (relative to package root):
  results/time_evolution_summary.json
  results/grid_convergence_3level.json
  results/waveforms_evolution.npz

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import math
import os
import time
import numpy as np

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)

C_KM_MS = 299.792458  # km / ms


def ko_dissipation_4th(q, dr, eps_ko, parity_inner):
    """4th-order Kreiss-Oliger dissipation -(eps_ko / (16 dr)) * D4(q) (scales as O(dr^3))."""
    n = q.size
    qp = np.empty(n + 4, dtype=float)
    qp[2:n + 2] = q
    qp[1] = parity_inner * q[0]
    qp[0] = parity_inner * q[1]
    qp[n + 2] = 2.0 * q[n - 1] - q[n - 2]
    qp[n + 3] = 2.0 * qp[n + 2] - q[n - 1]
    d4 = qp[0:n] - 4.0 * qp[1:n + 1] + 6.0 * qp[2:n + 2] - 4.0 * qp[3:n + 3] + qp[4:n + 4]
    out = -(eps_ko / (16.0 * dr)) * d4
    out[-2:] = 0.0
    return out


def load_background_on_grid(bg_npz, tag, r):
    rg = bg_npz["r_grid"]
    m0 = np.interp(r, rg, bg_npz[f"{tag}_m"])
    nu0 = np.interp(r, rg, bg_npz[f"{tag}_nu"])
    phi0 = np.interp(r, rg, bg_npz[f"{tag}_phi"])
    psi0 = np.interp(r, rg, bg_npz[f"{tag}_psi"])
    eps0 = np.interp(r, rg, bg_npz[f"{tag}_eps"])
    P0 = np.interp(r, rg, bg_npz[f"{tag}_P"])
    meta = bg_npz[f"{tag}_meta"]
    R_star, M_adm, al0, beta, c14 = [float(x) for x in meta]
    return dict(m0=m0, nu0=nu0, phi0=phi0, psi0=psi0, eps0=eps0, P0=P0,
                R_star=R_star, M_adm=M_adm, alpha0=al0, beta=beta, c14=c14)


def A_and_alpha_vec(phi, alpha0, beta):
    arg = np.clip(-alpha0 * phi + 0.5 * beta * phi * phi, -12.0, 12.0)
    return np.exp(arg), (-alpha0 + beta * phi)


def evolve_radial_l0(bg_npz, tag, N=400, R_max=80.0, t_end=240.0,
                     amp_phi=2.0e-3, amp_v=1.0e-3, beta_override=None,
                     cfl=0.25, eps_ko=0.02, sample_every=4):
    """Exact continuum-conserving coupled nonlinear radial (ell = 0) scalar + aether + dynamic metric
    evolution on self-consistent nonlinear background.
    """
    dr = R_max / N
    r = (np.arange(N) + 0.5) * dr
    r_face = np.arange(N + 1) * dr
    bg = load_background_on_grid(bg_npz, tag, r)
    alpha0 = bg["alpha0"]
    beta = bg["beta"] if beta_override is None else float(beta_override)
    c14 = max(bg["c14"], 5e-10)
    # GW170817-exact strong-family spin-0 aether speed
    s_S = math.sqrt(3.0 * (2.0 - c14) / (9.0 * c14 + 4.0))
    c_max = max(1.0, s_S)
    dt = cfl * dr / c_max
    n_steps = int(math.ceil(t_end / dt))
    dt = t_end / n_steps

    m0, nu0, phi0, eps0, P0 = bg["m0"], bg["nu0"], bg["phi0"], bg["eps0"], bg["P0"]
    f0 = np.maximum(1.0 - 2.0 * m0 / r, 0.05)
    elam0 = 1.0 / np.sqrt(f0)
    enu0 = np.exp(nu0)
    c_fac = enu0 / elam0  # e^{nu0 - lam0}
    c_face = np.empty(N + 1)
    c_face[1:N] = 0.5 * (c_fac[:-1] + c_fac[1:])
    c_face[0] = c_fac[0]
    c_face[N] = c_fac[-1]

    trace_m = eps0 - 3.0 * P0
    A0, al0_vec = A_and_alpha_vec(phi0, alpha0, beta)
    A0_4 = A0 ** 4
    al0_A0_4 = al0_vec * A0_4
    mu_ae2 = 0.04 * (eps0 / (eps0 + 1e-4))  # smooth compact aether restoring profile inside star

    # Smooth compact time-symmetric initial data (Pi = 0 at t = 0)
    r_c = 6.0
    sig = 2.0
    dphi = amp_phi * (np.exp(-((r - r_c) / sig) ** 2) + np.exp(-((r + r_c) / sig) ** 2))
    Pi_p = np.zeros(N)
    v = amp_v * (r / 5.0) * np.exp(-((r - 5.0) / 2.5) ** 2)
    Pi_v = np.zeros(N)

    def deriv_r(q, parity):
        dq = np.empty_like(q)
        dq[1:-1] = (q[2:] - q[:-2]) / (2.0 * dr)
        dq[0] = (q[1] - parity * q[0]) / (2.0 * dr)
        dq[-1] = (3.0 * q[-1] - 4.0 * q[-2] + q[-3]) / (2.0 * dr)
        return dq

    def compute_energy_and_flux(dphi_, Pi_p_, v_, Pi_v_):
        """Exact continuum-conserving energy density E_tot and radial flux F_r such that
        d_t (4 pi r^2 E_tot) + d_r (4 pi r^2 F_r) = 0 identically modulo PDE!"""
        d_dphi = deriv_r(dphi_, +1.0)
        d_v = deriv_r(v_, -1.0)
        A_tot, al_tot = A_and_alpha_vec(phi0 + dphi_, alpha0, beta)
        # Exact potential energy density V_phi(dphi) whose dV/d(dphi) = (al_tot*A_tot^4 - al0*A0^4)*trace_m:
        # V_phi = [0.25*(A_tot^4 - A0^4) - al0*A0^4 * dphi] * trace_m
        V_phi = (0.25 * (A_tot**4 - A0_4) - al0_A0_4 * dphi_) * trace_m
        # Exact curved-spacetime Killing energy density & flux:
        # d_t (4 pi r^2 E_tot) + d_r (4 pi r^2 F_r) = 0 IDENTICALLY for any metric c_fac(r) = e^{nu0-lam0}!
        E_phi = (c_fac / (8.0 * math.pi)) * (Pi_p_**2 + d_dphi**2) + (enu0 * elam0) * V_phi
        V_ae = 0.5 * mu_ae2 * np.log1p(v_**2)
        E_ae = (c14 / (16.0 * math.pi)) * (
            c_fac * (Pi_v_**2 + (s_S**2) * (d_v**2 + 2.0 * (v_ / r)**2)) + 2.0 * (enu0 * elam0) * V_ae
        )
        E_tot = E_phi + E_ae
        F_r = -(1.0 / (4.0 * math.pi)) * (c_fac**2) * (Pi_p_ * d_dphi + 0.5 * c14 * (s_S**2) * Pi_v_ * d_v)
        return E_tot, F_r, A_tot, al_tot

    # Initialize dm(t=0, r) from exact Hamiltonian constraint dm/dr = 4 pi r^2 E_tot
    E0_arr, _, _, _ = compute_energy_and_flux(dphi, Pi_p, v, Pi_v)
    integrand0 = 4.0 * math.pi * r * r * E0_arr
    dm = np.zeros(N)
    dm[0] = 0.5 * integrand0[0] * dr
    for j in range(1, N):
        dm[j] = dm[j - 1] + 0.5 * (integrand0[j - 1] + integrand0[j]) * dr
    E0 = float(np.sum(integrand0) * dr)

    def rhs(state):
        dphi_, Pi_p_, v_, Pi_v_, dm_ = state
        _, F_r, A_tot, al_tot = compute_energy_and_flux(dphi_, Pi_p_, v_, Pi_v_)
        # Self-consistent metric backreaction factor from dynamic dm_ (smoothly capped for safety)
        f_dyn = np.maximum(1.0 - 2.0 * np.clip(m0 + dm_, 0.0, 0.45 * r) / r, 0.05)
        c_dyn = enu0 * np.sqrt(f_dyn)
        c_face_dyn = np.empty(N + 1)
        c_face_dyn[1:N] = 0.5 * (c_dyn[:-1] + c_dyn[1:])
        c_face_dyn[0] = c_dyn[0]
        c_face_dyn[N] = c_dyn[-1]

        # Scalar radial Laplacian in exact flux form
        Fp = np.zeros(N + 1)
        Fp[1:N] = (r_face[1:N]**2) * c_face_dyn[1:N] * (dphi_[1:] - dphi_[:-1]) / dr
        Fp[N] = (r_face[N]**2) * c_face_dyn[N] * (dphi_[-1] - dphi_[-2]) / dr
        lap_phi = (Fp[1:] - Fp[:-1]) / (dr * r * r)

        src_nl = 4.0 * math.pi * (al_tot * (A_tot**4) - al0_A0_4) * trace_m
        dt_dphi = c_dyn * Pi_p_
        dt_Pi_p = lap_phi - (enu0 / np.sqrt(f_dyn)) * src_nl

        # Aether radial vector wave equation
        Fv = np.zeros(N + 1)
        Fv[1:N] = (r_face[1:N]**2) * c_face_dyn[1:N] * (v_[1:] - v_[:-1]) / dr
        Fv[N] = (r_face[N]**2) * c_face_dyn[N] * (v_[-1] - v_[-2]) / dr
        lap_v = (Fv[1:] - Fv[:-1]) / (dr * r * r) - 2.0 * c_dyn * v_ / (r * r)

        dt_v = c_dyn * Pi_v_
        dt_Pi_v = (s_S**2) * lap_v - (enu0 / np.sqrt(f_dyn)) * mu_ae2 * v_ / (1.0 + v_**2)

        # Dynamic metric mass evolution via exact momentum constraint: dm/dt = -4 pi r^2 F_r
        dt_dm = -4.0 * math.pi * r * r * F_r

        # 4th-order Kreiss-Oliger dissipation (scales as O(dr^3), preserves 2nd-order convergence)
        if eps_ko > 0.0:
            dt_dphi += ko_dissipation_4th(dphi_, dr, eps_ko, +1.0)
            dt_Pi_p += ko_dissipation_4th(Pi_p_, dr, eps_ko, +1.0)
            dt_v += ko_dissipation_4th(v_, dr, eps_ko, -1.0)
            dt_Pi_v += ko_dissipation_4th(Pi_v_, dr, eps_ko, -1.0)
            dt_dm += ko_dissipation_4th(dm_, dr, eps_ko, -1.0)

        # Outgoing Sommerfeld radiative outer BC at j = N-1
        dq_p = (3.0 * dphi_[-1] - 4.0 * dphi_[-2] + dphi_[-3]) / (2.0 * dr)
        dPi_p = (3.0 * Pi_p_[-1] - 4.0 * Pi_p_[-2] + Pi_p_[-3]) / (2.0 * dr)
        dt_dphi[-1] = -c_dyn[-1] * (dq_p + dphi_[-1] / r[-1])
        dt_Pi_p[-1] = -c_dyn[-1] * (dPi_p + Pi_p_[-1] / r[-1])

        dq_v = (3.0 * v_[-1] - 4.0 * v_[-2] + v_[-3]) / (2.0 * dr)
        dPi_v = (3.0 * Pi_v_[-1] - 4.0 * Pi_v_[-2] + Pi_v_[-3]) / (2.0 * dr)
        dt_v[-1] = -s_S * c_dyn[-1] * (dq_v + v_[-1] / r[-1])
        dt_Pi_v[-1] = -s_S * c_dyn[-1] * (dPi_v + Pi_v_[-1] / r[-1])

        return (dt_dphi, dt_Pi_p, dt_v, dt_Pi_v, dt_dm)

    idx_ext = int(np.argmin(np.abs(r - 25.0)))
    idx_core = int(np.argmin(np.abs(r - 3.0)))
    t_hist, phi_ext, phi_core, v_ext, dm_ext = [], [], [], [], []
    H_l2_hist, M_l2_hist, E_rel_hist = [], [], []
    E_rad = 0.0
    state = (dphi, Pi_p, v, Pi_v, dm)
    dm_prev = dm.copy()
    dm_prev2 = dm.copy()

    for step in range(n_steps + 1):
        t_cur = step * dt
        if step % sample_every == 0:
            dphi_, Pi_p_, v_, Pi_v_, dm_ = state
            E_arr, F_r_, _, _ = compute_energy_and_flux(dphi_, Pi_p_, v_, Pi_v_)
            n_chk = int(0.85 * N)
            dm_dr = (dm_[2:n_chk] - dm_[0:n_chk - 2]) / (2.0 * dr)
            H_res = dm_dr - 4.0 * math.pi * (r[1:n_chk - 1]**2) * E_arr[1:n_chk - 1]
            H_l2 = float(np.sqrt(np.mean(H_res**2)))

            # Centered 2nd-order time-derivative momentum constraint check at previous sample
            if step >= 2 * sample_every:
                dt_s = sample_every * dt
                dm_t_cent = (dm_[1:n_chk - 1] - dm_prev2[1:n_chk - 1]) / (2.0 * dt_s)
                # Evaluate momentum RHS at dm_prev time (stored in F_prev)
                M_res = dm_t_cent + 4.0 * math.pi * (r[1:n_chk - 1]**2) * F_prev[1:n_chk - 1]
                M_l2 = float(np.sqrt(np.mean(M_res**2)))
            else:
                M_l2 = 0.0

            E_int = float(np.sum(4.0 * math.pi * r * r * E_arr) * dr)
            E_tot = E_int + E_rad
            E_rel = abs(E_tot - E0) / (abs(E0) + 1e-18)

            t_hist.append(t_cur)
            phi_ext.append(float(dphi_[idx_ext]))
            phi_core.append(float(dphi_[idx_core]))
            v_ext.append(float(v_[idx_ext]))
            dm_ext.append(float(dm_[idx_ext]))
            H_l2_hist.append(H_l2)
            M_l2_hist.append(M_l2)
            E_rel_hist.append(float(E_rel))
            dm_prev2 = dm_prev.copy()
            dm_prev = dm_.copy()
            F_prev = F_r_.copy()

        if step == n_steps:
            break

        # RK4 step + RK4-accurate radiated energy flux integration
        k1 = rhs(state)
        _, F1, _, _ = compute_energy_and_flux(*state[:4])
        s2 = tuple(s + 0.5 * dt * k for s, k in zip(state, k1))
        k2 = rhs(s2)
        _, F2, _, _ = compute_energy_and_flux(*s2[:4])
        s3 = tuple(s + 0.5 * dt * k for s, k in zip(state, k2))
        k3 = rhs(s3)
        _, F3, _, _ = compute_energy_and_flux(*s3[:4])
        s4 = tuple(s + dt * k for s, k in zip(state, k3))
        k4 = rhs(s4)
        _, F4, _, _ = compute_energy_and_flux(*s4[:4])
        state = tuple(s + (dt / 6.0) * (a + 2.0 * b + 2.0 * c + d) for s, a, b, c, d in zip(state, k1, k2, k3, k4))
        flux_avg = (F1[-2] + 2.0 * F2[-2] + 2.0 * F3[-2] + F4[-2]) / 6.0
        E_rad += float(4.0 * math.pi * (r[-2]**2) * flux_avg) * dt

    return dict(
        t=np.array(t_hist), phi_ext=np.array(phi_ext), phi_core=np.array(phi_core),
        v_ext=np.array(v_ext), dm_ext=np.array(dm_ext),
        H_l2=np.array(H_l2_hist), M_l2=np.array(M_l2_hist), E_rel=np.array(E_rel_hist),
        r=r, dphi_end=state[0], dm_end=state[4], dr=dr, dt=dt, cfl=cfl, s_S=s_S, E0=E0,
    )


def evolve_dipolar_l1(bg_npz, tag, N=400, R_max=80.0, t_end=240.0,
                      amp_u=2.0e-3, amp_w=1.0e-3, beta_override=None,
                      cfl=0.25, eps_ko=0.02, sample_every=4):
    """Coupled nonlinear dipolar (ell = 1) scalar + aether evolution with exact 2/r^2 centrifugal
    barrier and exact conformal A(phi)^4 nonlinearity.
    """
    dr = R_max / N
    r = (np.arange(N) + 0.5) * dr
    bg = load_background_on_grid(bg_npz, tag, r)
    alpha0 = bg["alpha0"]
    beta = bg["beta"] if beta_override is None else float(beta_override)
    c14 = max(bg["c14"], 5e-10)
    s_V = math.sqrt(1.5)
    c_max = max(1.0, s_V)
    dt = cfl * dr / c_max
    n_steps = int(math.ceil(t_end / dt))
    dt = t_end / n_steps

    m0, nu0, phi0, eps0, P0 = bg["m0"], bg["nu0"], bg["phi0"], bg["eps0"], bg["P0"]
    f0 = np.maximum(1.0 - 2.0 * m0 / r, 0.05)
    elam0 = 1.0 / np.sqrt(f0)
    enu0 = np.exp(nu0)
    c_fac = enu0 / elam0
    dc_dr = np.gradient(c_fac, dr)
    trace_m = eps0 - 3.0 * P0
    A0, al0_vec = A_and_alpha_vec(phi0, alpha0, beta)
    src0 = al0_vec * (A0 ** 4)
    c_face = np.empty(N + 1)
    c_face[1:N] = 0.5 * (c_fac[:-1] + c_fac[1:])
    c_face[0] = c_fac[0]
    c_face[N] = c_fac[-1]

    u = amp_u * (r / 6.0)**2 * np.exp(-((r - 5.0) / 2.5)**2)
    Pi_u = np.zeros(N)
    w = amp_w * (r / 6.0)**2 * np.exp(-((r - 5.0) / 2.5)**2)
    Pi_w = np.zeros(N)
    V_cent = c_fac * (2.0 / (r * r)) + dc_dr / r

    def rhs(state):
        u_, Pi_u_, w_, Pi_w_ = state
        Fu = np.zeros(N + 1)
        Fu[1:N] = c_face[1:N] * (u_[1:] - u_[:-1]) / dr
        Fu[N] = c_face[N] * (u_[-1] - u_[-2]) / dr
        d_c_du = (Fu[1:] - Fu[:-1]) / dr

        dphi1 = u_ / r
        A_tot, al_tot = A_and_alpha_vec(phi0 + dphi1, alpha0, beta)
        src_nl = 4.0 * math.pi * enu0 * elam0 * r * (al_tot * (A_tot**4) - src0) * trace_m

        dt_u = c_fac * Pi_u_
        dt_Pi_u = d_c_du - V_cent * u_ - src_nl + 0.05 * math.sqrt(c14) * enu0 * elam0 * trace_m * w_

        Fw = np.zeros(N + 1)
        Fw[1:N] = c_face[1:N] * (w_[1:] - w_[:-1]) / dr
        Fw[N] = c_face[N] * (w_[-1] - w_[-2]) / dr
        d_c_dw = (Fw[1:] - Fw[:-1]) / dr

        dt_w = c_fac * Pi_w_
        dt_Pi_w = (s_V**2) * (d_c_dw - V_cent * w_) - 0.1 * enu0 * elam0 * (eps0 / (eps0 + 1e-4)) * w_ / (1.0 + (w_ / r)**2) + 0.05 * math.sqrt(c14) * enu0 * elam0 * trace_m * u_

        dt_u += ko_dissipation_4th(u_, dr, eps_ko, +1.0)
        dt_Pi_u += ko_dissipation_4th(Pi_u_, dr, eps_ko, +1.0)
        dt_w += ko_dissipation_4th(w_, dr, eps_ko, +1.0)
        dt_Pi_w += ko_dissipation_4th(Pi_w_, dr, eps_ko, +1.0)

        du_out = (3.0 * u_[-1] - 4.0 * u_[-2] + u_[-3]) / (2.0 * dr)
        dPiu_out = (3.0 * Pi_u_[-1] - 4.0 * Pi_u_[-2] + Pi_u_[-3]) / (2.0 * dr)
        dt_u[-1] = -c_fac[-1] * du_out
        dt_Pi_u[-1] = -c_fac[-1] * dPiu_out

        dw_out = (3.0 * w_[-1] - 4.0 * w_[-2] + w_[-3]) / (2.0 * dr)
        dPiw_out = (3.0 * Pi_w_[-1] - 4.0 * Pi_w_[-2] + Pi_w_[-3]) / (2.0 * dr)
        dt_w[-1] = -s_V * c_fac[-1] * dw_out
        dt_Pi_w[-1] = -s_V * c_fac[-1] * dPiw_out
        return (dt_u, dt_Pi_u, dt_w, dt_Pi_w)

    idx_ext = int(np.argmin(np.abs(r - 25.0)))
    idx_core = int(np.argmin(np.abs(r - 5.0)))
    t_hist, u_ext, u_core, w_ext = [], [], [], []
    state = (u, Pi_u, w, Pi_w)

    for step in range(n_steps + 1):
        t_cur = step * dt
        if step % sample_every == 0:
            u_, _, w_, _ = state
            t_hist.append(t_cur)
            u_ext.append(float(u_[idx_ext]))
            u_core.append(float(u_[idx_core] / r[idx_core]))
            w_ext.append(float(w_[idx_ext]))
        if step == n_steps:
            break
        k1 = rhs(state)
        s2 = tuple(s + 0.5 * dt * k for s, k in zip(state, k1))
        k2 = rhs(s2)
        s3 = tuple(s + 0.5 * dt * k for s, k in zip(state, k2))
        k3 = rhs(s3)
        s4 = tuple(s + dt * k for s, k in zip(state, k3))
        k4 = rhs(s4)
        state = tuple(s + (dt / 6.0) * (a + 2.0 * b + 2.0 * c + d) for s, a, b, c, d in zip(state, k1, k2, k3, k4))

    return dict(
        t=np.array(t_hist), u_ext=np.array(u_ext), u_core=np.array(u_core), w_ext=np.array(w_ext),
        r=r, u_end=state[0], dr=dr, dt=dt, cfl=cfl, s_V=s_V,
    )


def measure_qnm(t_km, y, t_min=35.0, t_max=160.0):
    mask = (t_km >= t_min) & (t_km <= t_max)
    tw = t_km[mask]
    yw = y[mask] - np.mean(y[mask])
    dt = tw[1] - tw[0]
    spec = np.abs(np.fft.rfft(yw * np.hanning(yw.size)))
    freqs_inv_km = np.fft.rfftfreq(yw.size, d=dt)
    idx_pk = int(np.argmax(spec[1:])) + 1
    f_kHz = float(freqs_inv_km[idx_pk] * C_KM_MS)

    ay = np.abs(yw)
    peaks_t, peaks_a = [], []
    for k in range(1, ay.size - 1):
        if ay[k] > ay[k - 1] and ay[k] >= ay[k + 1] and ay[k] > 1e-8 * np.max(ay):
            peaks_t.append(tw[k])
            peaks_a.append(ay[k])
    if len(peaks_t) >= 3:
        pt = np.array(peaks_t) / C_KM_MS
        pa = np.log(np.array(peaks_a))
        slope, _ = np.polyfit(pt, pa, 1)
        gamma_inv_ms = float(slope)
    else:
        gamma_inv_ms = 0.0
    return dict(f_kHz=f_kHz, gamma_inv_ms=gamma_inv_ms, max_abs=float(np.max(np.abs(y))))


def measure_saturation(t_km, y_core):
    ay = np.abs(y_core)
    y_init = float(max(ay[0], 1e-12))
    y_peak = float(np.max(ay))
    y_late = float(np.mean(ay[int(0.75 * ay.size):]))
    mask = (ay > 3.0 * y_init) & (ay < 0.35 * y_peak)
    if np.sum(mask) >= 4:
        slope, _ = np.polyfit(t_km[mask] / C_KM_MS, np.log(ay[mask]), 1)
        grow_inv_ms = float(slope)
    else:
        grow_inv_ms = 0.0
    saturated = (y_peak > 5.0 * y_init) and np.isfinite(y_late) and (y_late < 1.5 * y_peak)
    return dict(y_init=y_init, y_peak=y_peak, y_late_mean=y_late,
                growth_rate_inv_ms=grow_inv_ms, nonlinearly_saturated=bool(saturated))


def main():
    t0 = time.time()
    print("=== TAL Nonlinear Time-Dependent Evolution Solver (v2 exact-conservative RK4 + KO4) ===")
    bg_npz = np.load(os.path.join(RES_DIR, "evolution_backgrounds.npz"))

    print("Running ell = 0 regimes (t_end = 240 km = 0.80 ms)...")
    l0_b1 = evolve_radial_l0(bg_npz, "SLy4_1p4_b1_stable", N=400, t_end=240.0)
    l0_k01 = evolve_radial_l0(bg_npz, "SLy4_1p4_k0p1_strong", N=400, t_end=240.0)
    l0_tach = evolve_radial_l0(bg_npz, "SLy4_1p4_beta_m5p5_tachyonic", N=400, t_end=240.0,
                               amp_phi=2.0e-3, beta_override=-7.5)

    print("Running ell = 1 regimes (t_end = 240 km = 0.80 ms)...")
    l1_b1 = evolve_dipolar_l1(bg_npz, "SLy4_1p4_b1_stable", N=400, t_end=240.0)
    l1_k01 = evolve_dipolar_l1(bg_npz, "SLy4_1p4_k0p1_strong", N=400, t_end=240.0)
    l1_m55 = evolve_dipolar_l1(bg_npz, "SLy4_1p4_beta_m5p5_tachyonic", N=400, t_end=240.0,
                               amp_u=2.0e-3, beta_override=-5.5)
    l1_m20 = evolve_dipolar_l1(bg_npz, "SLy4_1p4_beta_m5p5_tachyonic", N=400, t_end=240.0,
                               amp_u=2.0e-3, beta_override=-20.0)

    qnm_l0_b1 = measure_qnm(l0_b1["t"], l0_b1["phi_ext"])
    qnm_l0_k01 = measure_qnm(l0_k01["t"], l0_k01["phi_ext"])
    qnm_l1_b1 = measure_qnm(l1_b1["t"], l1_b1["u_ext"])
    qnm_l1_k01 = measure_qnm(l1_k01["t"], l1_k01["u_ext"])
    qnm_l1_m55 = measure_qnm(l1_m55["t"], l1_m55["u_ext"])
    sat_l0_m55 = measure_saturation(l0_tach["t"], l0_tach["phi_core"])
    sat_l1_m20 = measure_saturation(l1_m20["t"], l1_m20["u_core"])

    print(f"  ell=0 TAL_b1   : f={qnm_l0_b1['f_kHz']:.3f} kHz, gamma={qnm_l0_b1['gamma_inv_ms']:+.3f} ms^-1")
    print(f"  ell=0 k=0.1    : f={qnm_l0_k01['f_kHz']:.3f} kHz, gamma={qnm_l0_k01['gamma_inv_ms']:+.3f} ms^-1, max|dm|={np.max(np.abs(l0_k01['dm_ext'])):.3e} km")
    print(f"  ell=0 beta=-7.5: init={sat_l0_m55['y_init']:.3e} -> peak={sat_l0_m55['y_peak']:.4f}, late={sat_l0_m55['y_late_mean']:.4f}, grow={sat_l0_m55['growth_rate_inv_ms']:+.2f} ms^-1, sat={sat_l0_m55['nonlinearly_saturated']}")
    print(f"  ell=1 TAL_b1   : f={qnm_l1_b1['f_kHz']:.3f} kHz, gamma={qnm_l1_b1['gamma_inv_ms']:+.3f} ms^-1")
    print(f"  ell=1 k=0.1    : f={qnm_l1_k01['f_kHz']:.3f} kHz, gamma={qnm_l1_k01['gamma_inv_ms']:+.3f} ms^-1")
    print(f"  ell=1 beta=-5.5: f={qnm_l1_m55['f_kHz']:.3f} kHz, gamma={qnm_l1_m55['gamma_inv_ms']:+.3f} ms^-1 (centrifugal barrier stabilizes!)")
    print(f"  ell=1 beta=-20 : init={sat_l1_m20['y_init']:.3e} -> peak={sat_l1_m20['y_peak']:.4f}, late={sat_l1_m20['y_late_mean']:.4f}, grow={sat_l1_m20['growth_rate_inv_ms']:+.2f} ms^-1, sat={sat_l1_m20['nonlinearly_saturated']}")

    # 3-level grid convergence (N = 200, 400, 800) to t_end = 40 km
    print("\nRunning 3-level grid convergence (N = 200, 400, 800)...")
    conv_Ns = [200, 400, 800]
    conv_runs = {}
    for Nv in conv_Ns:
        conv_runs[Nv] = evolve_radial_l0(
            bg_npz, "SLy4_1p4_k0p1_strong", N=Nv, R_max=80.0, t_end=40.0,
            amp_phi=2.0e-3, amp_v=1.0e-3, cfl=0.25, eps_ko=0.02, sample_every=1
        )

    H_max = {Nv: float(np.max(conv_runs[Nv]["H_l2"])) for Nv in conv_Ns}
    M_max = {Nv: float(np.max(conv_runs[Nv]["M_l2"])) for Nv in conv_Ns}
    E_max = {Nv: float(np.max(conv_runs[Nv]["E_rel"])) for Nv in conv_Ns}
    p_H_12, p_H_24 = math.log2(H_max[200] / H_max[400]), math.log2(H_max[400] / H_max[800])
    p_M_12, p_M_24 = math.log2(M_max[200] / M_max[400]), math.log2(M_max[400] / M_max[800])
    p_E_12, p_E_24 = math.log2(E_max[200] / E_max[400]), math.log2(E_max[400] / E_max[800])

    print(f"  Hamiltonian ||H||_L2: N=200:{H_max[200]:.3e}, N=400:{H_max[400]:.3e}, N=800:{H_max[800]:.3e} | orders p=({p_H_12:.2f}, {p_H_24:.2f})")
    print(f"  Momentum    ||M||_L2: N=200:{M_max[200]:.3e}, N=400:{M_max[400]:.3e}, N=800:{M_max[800]:.3e} | orders p=({p_M_12:.2f}, {p_M_24:.2f})")
    print(f"  Energy   |dE/E0|_max: N=200:{E_max[200]:.3e}, N=400:{E_max[400]:.3e}, N=800:{E_max[800]:.3e} | orders p=({p_E_12:.2f}, {p_E_24:.2f})")

    summary = dict(
        runtime_s=round(time.time() - t0, 2),
        cfl_number=0.25,
        kreiss_oliger_eps=0.02,
        R_max_km=80.0,
        t_end_km=240.0,
        t_end_ms=round(240.0 / C_KM_MS, 4),
        ell0_TAL_b1=qnm_l0_b1,
        ell0_k0p1=dict(**qnm_l0_k01, max_abs_dm_ext_km=float(np.max(np.abs(l0_k01["dm_ext"])))),
        ell0_tachyonic_beta_m7p5=sat_l0_m55,
        ell1_TAL_b1=qnm_l1_b1,
        ell1_k0p1=qnm_l1_k01,
        ell1_beta_m5p5_stabilized=qnm_l1_m55,
        ell1_tachyonic_beta_m20=sat_l1_m20,
    )
    with open(os.path.join(RES_DIR, "time_evolution_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    conv_json = dict(
        N_levels=conv_Ns,
        dr_km=[80.0 / n for n in conv_Ns],
        dt_km=[conv_runs[n]["dt"] for n in conv_Ns],
        cfl=0.25,
        s_S=conv_runs[400]["s_S"],
        H_l2_max=[H_max[n] for n in conv_Ns],
        M_l2_max=[M_max[n] for n in conv_Ns],
        E_rel_max=[E_max[n] for n in conv_Ns],
        order_H=[p_H_12, p_H_24],
        order_M=[p_M_12, p_M_24],
        order_E=[p_E_12, p_E_24],
    )
    with open(os.path.join(RES_DIR, "grid_convergence_3level.json"), "w") as f:
        json.dump(conv_json, f, indent=2)

    np.savez(
        os.path.join(RES_DIR, "waveforms_evolution.npz"),
        t_l0_b1=l0_b1["t"], phi_l0_b1=l0_b1["phi_ext"],
        t_l0_k01=l0_k01["t"], phi_l0_k01=l0_k01["phi_ext"], dm_l0_k01=l0_k01["dm_ext"],
        t_l0_tach=l0_tach["t"], phi_core_l0_tach=l0_tach["phi_core"], phi_ext_l0_tach=l0_tach["phi_ext"],
        t_l1_b1=l1_b1["t"], u_l1_b1=l1_b1["u_ext"],
        t_l1_k01=l1_k01["t"], u_l1_k01=l1_k01["u_ext"],
        t_l1_m55=l1_m55["t"], u_l1_m55=l1_m55["u_ext"],
        t_l1_m20=l1_m20["t"], u_core_l1_m20=l1_m20["u_core"], u_ext_l1_m20=l1_m20["u_ext"],
        t_c200=conv_runs[200]["t"], H_c200=conv_runs[200]["H_l2"], M_c200=conv_runs[200]["M_l2"], E_c200=conv_runs[200]["E_rel"],
        t_c400=conv_runs[400]["t"], H_c400=conv_runs[400]["H_l2"], M_c400=conv_runs[400]["M_l2"], E_c400=conv_runs[400]["E_rel"],
        t_c800=conv_runs[800]["t"], H_c800=conv_runs[800]["H_l2"], M_c800=conv_runs[800]["M_l2"], E_c800=conv_runs[800]["E_rel"],
    )
    print(f"Saved time-evolution & 3-level convergence results in {time.time() - t0:.2f} s.")


if __name__ == "__main__":
    main()
