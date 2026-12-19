#!/usr/bin/env python3
"""rotstar_2d_coupled.py — Self-consistent 2D strong-coupling rotating TAL-Einstein-aether
neutron-star equilibrium solver (KEH/CST quasi-isotropic SCF + exact Hilbert T^(sc+ae)_{ab}
+ joint GLL-SEM aether U and KEH Poisson scalar chi0 iteration).

Coupling parametrization:
  Given baseline TAL scalar coupling XTAL_DEFAULT = 3.73965680325e-6 and Einstein-aether
  parameter set b1 = (5e-6, 4e-6, -5e-6, -4.9995e-6), the dimensionless multiplier x_scale
  scales both sectors jointly:
    x = x_scale * XTAL_DEFAULT,  (c1, c2, c3, c4) = x_scale * b1.
  At x_scale -> 0 (e.g. 1e-3), the solver recovers the weak-coupling test-field limit of
  10.5281/zenodo.25415027 to < 0.1%. At large x_scale (10^3 - 10^5), backreaction becomes
  O(1%-30%) up to the nonlinear branch limit.

Units: geometric (G = c = 1), lengths in km.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import math
import os
import sys
import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import root

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import eos_nuclear as EN
import rotstar_2d as R2D
import tal_2d_strong_kernels as K
import tal_aether_2d_solve as T2D

C_KM_S = R2D.C_KM_S
MSUN_KM = R2D.MSUN_KM
XTAL_DEFAULT = T2D.XTAL_DEFAULT
B1_BASE = T2D.SETS["b1"]


def _eval_field_tmunu_zamo(grid, r_e, nu, alp, bet, om, eps, P, v, U, chi0,
                           c1, c2, c3, c4, x, c0=1.0, fr=0.0, kS=1.0):
    """Evaluate exact ZAMO stress-energy components (E, S11+S22, S33, J3_over_rsin)
    for L_field = L_ae_0 + L_sc_kin via exact Hilbert Euler-Lagrange metric variation.
    """
    Ns, Nmu = grid.Ns, grid.Nmu
    s = grid.s
    mu = grid.mu
    sin_th = grid.sin_th
    th = np.arccos(np.clip(mu, 0.0, 1.0))

    # Avoid exact 0/0 at s=0, s=1, and th=0 (mu=1) during pointwise kernel evaluation
    r_km = np.where((s > 0.0) & (s < 1.0), r_e * grid.rhat, 1.0)
    r_grid = r_km[:, None] * np.ones((1, Nmu))
    th_safe = np.maximum(th, 1e-7)
    th_grid = np.ones((Ns, 1)) * th_safe[None, :]
    sin_safe = np.sin(th_grid)

    # Derivatives wrt r (in km^-1) and theta
    inv_re = 1.0 / r_e
    nu_r, nu_th, _, _, _ = grid.derivs_rhat_th(nu); nu_r *= inv_re
    al_r, al_th, _, _, _ = grid.derivs_rhat_th(alp); al_r *= inv_re
    be_r, be_th, _, _, _ = grid.derivs_rhat_th(bet); be_r *= inv_re
    om_r, om_th, _, _, _ = grid.derivs_rhat_th(om); om_r *= inv_re
    U_r, U_th, _, _, _ = grid.derivs_rhat_th(U); U_r *= inv_re
    chi_r, chi_th, _, _, _ = grid.derivs_rhat_th(chi0); chi_r *= inv_re

    dL = K.eval_hilbert_dL_dPsi(
        r_grid, th_grid,
        nu, nu_r, nu_th, alp, al_r, al_th, bet, be_r, be_th, om, om_r, om_th,
        eps, P, v, c1, c2, c3, c4, x, c0, fr, kS,
        U, U_r, U_th, chi0, chi_r, chi_th,
    )
    dL = [np.broadcast_to(np.asarray(a, dtype=float), (Ns, Nmu)).copy() for a in dL]
    # Zero out boundary rows s=0 and s=1 before differentiating
    for arr in dL:
        arr[0, :] = 0.0
        arr[-1, :] = 0.0

    # For each Psi in (nu, al, be, om):
    #   delta L / delta Psi = dL/dPsi - d_r(dL/dPsi_r) - d_th(dL/dPsi_th)
    # Divide by sqg = e^{nu + 2*al + be} * r^2 * sin(th):
    # Note: (1/sin th) * d_th(F_th) = -d_mu(F_th) (EXACT, zero 0/0 at pole mu=1!)
    # And for dL/dPsi and d_r(dL/dPsi_r), factor out sin(th) first!
    e_vol = np.exp(nu + 2.0 * alp + bet)
    inv_r2_evol = np.zeros((Ns, Nmu))
    inv_r2_evol[1:-1, :] = 1.0 / ((r_grid[1:-1, :] ** 2) * e_vol[1:-1, :])

    def el_over_sqg(idx0):
        p0 = dL[idx0] / sin_safe
        pr = dL[idx0 + 1] / sin_safe
        pt = dL[idx0 + 2]  # already includes sin(th), so -d_mu(pt) = (1/sin th) d_th(pt)
        # Fix pole column (mu = 1, last col) for p0, pr by smooth extrapolation if needed
        p0[:, -1] = p0[:, -2]
        pr[:, -1] = pr[:, -2]
        dpr_dr, _, _, _, _ = grid.derivs_rhat_th(pr)
        dpr_dr *= inv_re
        dpt_dmu = pt @ grid.Dmu.T
        out = (p0 - dpr_dr + dpt_dmu) * inv_r2_evol
        out[0, :] = 0.0
        out[-1, :] = 0.0
        return out

    E_f = -el_over_sqg(0)
    S12_f = el_over_sqg(3)
    S33_f = el_over_sqg(6)

    # For J3 / (rhat * sin th) = (1 / (r_e * rhat^2 * sin^2 th * e^{be - nu})) * (delta L / delta om) / sqg
    # Note: (delta L / delta om) / sqg is O(r^2 sin^2 th) near axis!
    raw_om = el_over_sqg(9)
    rhat_col = np.where((s > 0.0) & (s < 1.0), grid.rhat, 1.0)[:, None]
    denom_om = r_e * (rhat_col ** 2) * (sin_safe ** 2) * np.exp(bet - nu)
    J3_over_rsin = np.zeros((Ns, Nmu))
    J3_over_rsin[1:-1, :-1] = raw_om[1:-1, :-1] / denom_om[1:-1, :-1]
    # Smoothly extrapolate pole column mu=1 from interior Gauss-Lobatto nodes
    if Nmu >= 4:
        # Linear/quadratic extrapolation in (1 - mu) -> 0
        x0, x1, x2 = 1.0 - mu[-4], 1.0 - mu[-3], 1.0 - mu[-2]
        w0 = (x1 * x2) / ((x0 - x1) * (x0 - x2))
        w1 = (x0 * x2) / ((x1 - x0) * (x1 - x2))
        w2 = (x0 * x1) / ((x2 - x0) * (x2 - x1))
        J3_over_rsin[1:-1, -1] = (
            w0 * J3_over_rsin[1:-1, -4]
            + w1 * J3_over_rsin[1:-1, -3]
            + w2 * J3_over_rsin[1:-1, -2]
        )
    J3_f = J3_over_rsin * (rhat_col * sin_th[None, :])
    return E_f, S12_f, S33_f, J3_f, J3_over_rsin


def _solve_aether_U_on_keh(sol_like, c1, c2, c3, c4, x, c0, fr, kS, n_el_in=12, n_el_out=8, p_r=4, N_th=8):
    """Solve exact 2D Sector 0 (U, chi0) via GLL-SEM and interpolate U onto KEH grid (s, mu)."""
    if abs(sol_like["Omega"]) < 1e-12:
        return np.zeros_like(sol_like["rho"])
    xi_nodes, th_nodes, U_sem, _ = T2D.solve_sector0_only(
        sol_like, (c1, c2, c3, c4), x, c0, fr, kS,
        n_el_in=n_el_in, n_el_out=n_el_out, p_r=p_r, N_th=N_th,
    )
    grid = sol_like["grid"]
    n_r = len(xi_nodes)
    mu_raw = np.cos(th_nodes)
    ord_mu = np.argsort(mu_raw)
    mu_sem = mu_raw[ord_mu]
    U_mu = U_sem[:, ord_mu]
    mu_ext = np.concatenate([[0.0], mu_sem, [1.0]])
    U_eq = CubicSpline(mu_sem, U_mu, axis=1)(0.0)
    U_ext = np.column_stack([U_eq, U_mu, np.zeros(n_r)])
    s_sem = xi_nodes / (xi_nodes + 1.0)
    s_ext = np.concatenate([[0.0], s_sem, [1.0]])
    U_full = np.vstack([np.zeros((1, len(mu_ext))), U_ext, np.zeros((1, len(mu_ext)))])
    U_spl = RectBivariateSpline(s_ext, mu_ext, U_full, kx=3, ky=3)
    U_keh = U_spl(grid.s, grid.mu, grid=True)
    U_keh[0, :] = 0.0
    U_keh[-1, :] = 0.0
    U_keh[:, -1] = 0.0
    return U_keh


def solve_rotstar_coupled(
    eos, Hc, r_ratio=1.0, x_scale=1.0, setn="b1", mode="tal", par=0.0,
    grid=None, Ns=161, Nmu=25, Nl=14,
    tol=1e-9, max_iter=250, relax=0.55, init=None, include_aether_U=True, verbose=False
):
    """Solve self-consistent 2D rotating TAL-Einstein-aether neutron star equilibrium."""
    if grid is None:
        grid = R2D.KEHGrid(Ns=Ns, Nmu=Nmu, Nl=Nl)
    Ns, Nmu = grid.Ns, grid.Nmu
    s = grid.s
    mu = grid.mu
    sin_th = grid.sin_th
    s_p = r_ratio / (1.0 + r_ratio)

    cs_base = T2D.SETS[setn] if isinstance(setn, str) else tuple(setn)
    c1, c2, c3, c4 = [float(x_scale) * float(v) for v in cs_base]
    cp = T2D.admix_couplings(mode, par, float(x_scale) * XTAL_DEFAULT)
    xv, c0v, frv, kSv = cp["x"], cp["c0"], cp["fr"], cp["kS"]

    # Initial guess: start from GR solution if init not provided
    if init is None:
        gr_init = R2D.solve_rotstar(eos, Hc, r_ratio=r_ratio, grid=grid, tol=1e-9, max_iter=200)
        rho = gr_init["rho"].copy()
        gam = gr_init["gam"].copy()
        alp = gr_init["alp"].copy()
        om_hat = gr_init["om_hat"].copy()
        r_e = float(gr_init["r_e"])
        Om_hat = float(gr_init["Om_hat"])
        chi0 = np.zeros_like(rho)
        U = np.zeros_like(rho)
    else:
        rho = init["rho"].copy()
        gam = init["gam"].copy()
        alp = init["alp"].copy()
        om_hat = init["om_hat"].copy()
        r_e = float(init["r_e"])
        Om_hat = float(init["Om_hat"])
        chi0 = init["chi0"].copy() if "chi0" in init else np.zeros_like(rho)
        U = init["U"].copy() if "U" in init else np.zeros_like(rho)

    rhat_col = np.where(s < 1.0, grid.rhat, 0.0)[:, None]
    rhat_sin = rhat_col * sin_th[None, :]
    inv_r = np.where((s > 0.0) & (s < 1.0), 1.0 / np.maximum(grid.rhat, 1e-30), 0.0)[:, None]
    inv_r2 = inv_r ** 2
    ieq = (Ns - 1) // 2

    def interp_s_pole(arr_pole):
        return float(CubicSpline(s, arr_pole)(s_p))

    err = 1.0
    for it in range(1, max_iter + 1):
        nu = 0.5 * (gam + rho)
        bet = 0.5 * (gam - rho)
        nu_eff = nu - xv * c0v * chi0
        nu_eff_c = float(nu_eff[0, 0])
        nu_eff_e = float(nu_eff[ieq, 0])
        nu_eff_p = interp_s_pole(nu_eff[:, -1])

        if r_ratio >= 1.0 - 1e-12:
            Om_hat = 0.0
        else:
            dnu_eff = nu_eff_p - nu_eff_e
            ve = math.sqrt(max(0.0, 1.0 - math.exp(2.0 * dnu_eff))) if dnu_eff < 0.0 else 0.0
            arg_exp = max(-50.0, min(50.0, float(rho[ieq, 0]) - xv * c0v * float(chi0[ieq, 0])))
            Om_hat = float(om_hat[ieq, 0]) + math.exp(arg_exp) * ve

        v = np.clip((Om_hat - om_hat) * rhat_sin * np.exp(-(rho - xv * c0v * chi0)), -0.95, 0.95)
        v2 = v ** 2
        inv_1mv2 = 1.0 / (1.0 - v2)

        H = Hc + nu_eff_c - nu_eff - 0.5 * np.log(1.0 - v2)
        inside = (H > 0.0) & (s[:, None] <= 0.500001)
        H_pos = np.where(inside, H, 0.0)

        eps = np.zeros_like(H)
        P = np.zeros_like(H)
        rho0 = np.zeros_like(H)
        if np.any(inside):
            r0_v, p_v, e_v = R2D._eos_vec(eos, H_pos[inside])
            rho0[inside] = r0_v
            P[inside] = p_v
            eps[inside] = e_v

        # Metric and scalar derivatives
        rho_r, rho_th, _, _, _ = grid.derivs_rhat_th(rho)
        gam_r, gam_th, _, _, _ = grid.derivs_rhat_th(gam)
        om_r, om_th, _, _, _ = grid.derivs_rhat_th(om_hat)
        chi_r, chi_th, _, _, _ = grid.derivs_rhat_th(chi0)

        grad_gam_rho = gam_r * rho_r + inv_r2 * gam_th * rho_th
        grad_gam_om = gam_r * om_r + inv_r2 * gam_th * om_th
        grad_rho_om = rho_r * om_r + inv_r2 * rho_th * om_th
        grad_gam_chi = gam_r * chi_r + inv_r2 * gam_th * chi_th
        grad_om2 = om_r ** 2 + inv_r2 * om_th ** 2
        gam_mu = gam @ grid.Dmu.T
        cot_gam_th = -mu[None, :] * gam_mu

        e2a = np.exp(2.0 * alp)
        B = np.exp(gam)
        re2 = r_e ** 2
        f_tal = np.exp(-xv * c0v * chi0)

        # Update aether U via GLL-SEM periodically when rotating and x_scale > 0
        if include_aether_U and abs(Om_hat) > 1e-12 and (it == 1 or it % 20 == 0):
            sol_tmp = dict(
                eos=eos.name, Hc=float(Hc), x_eff=float(xv * c0v),
                grid=grid, r_e=r_e, r_ratio=r_ratio,
                R_eq=float(r_e * math.exp(float(bet[ieq, 0]))),
                R_p=float(r_e * r_ratio * math.exp(interp_s_pole(bet[:, -1]))),
                M_km=2.0, J=0.0, I=0.0,
                Omega=Om_hat / r_e, freq_Hz=(Om_hat / r_e) * C_KM_S / (2.0 * math.pi),
                rho=rho, gam=gam, nu=nu, alp=alp, bet=bet, om=om_hat / r_e,
                H=H_pos, eps=eps, P=P, v=v, chi0=chi0,
            )
            U_new = _solve_aether_U_on_keh(sol_tmp, c1, c2, c3, c4, xv, c0v, frv, kSv)
            U = 0.5 * U + 0.5 * U_new if it > 1 else U_new

        # Solve exact 2D scalar equation on KEH grid:
        # lap3(chi0) = -4 pi r_e^2 e^{2a} e^{-x c0 chi0} [ (eps - 3 fr P) + kS (eps+P)(gam0^2 - 1) ] - grad(gam).grad(chi0)
        u0_0 = np.sqrt(1.0 + U ** 2)
        gam_0 = (u0_0 - v * U) / np.sqrt(1.0 - v2)
        src_sc = (eps - 3.0 * frv * P) + kSv * (eps + P) * (gam_0 ** 2 - 1.0)
        S_chi = -re2 * 4.0 * np.pi * e2a * f_tal * src_sc - grad_gam_chi
        S_chi[0, :] = -re2 * 4.0 * np.pi * e2a[0, :] * f_tal[0, :] * src_sc[0, :]
        S_chi[-1, :] = 0.0
        chi0_new = grid.solve_poisson(S_chi, "rho")

        # Evaluate exact Hilbert stress-energy tensor T^(sc,kin + ae)_{ab}
        E_f, S12_f, S33_f, J3_f, J3_over_rsin_f = _eval_field_tmunu_zamo(
            grid, r_e, nu, alp, bet, om_hat / r_e, eps, P, v, U, chi0,
            c1, c2, c3, c4, xv, c0v, frv, kSv,
        )

        # Coupled fluid ZAMO stress-energy (exact factor f_tal = e^{-x c0 chi0})
        E_fl = f_tal * (eps + (eps + P) * v2 * inv_1mv2)
        S12_fl = f_tal * (2.0 * P)
        S33_fl = f_tal * (P + (eps + P) * v2 * inv_1mv2)
        J3_over_rsin_fl = (eps + P) * (Om_hat - om_hat) * np.exp(-(rho - xv * c0v * chi0)) * inv_1mv2

        E_tot = E_fl + E_f
        S12_tot = S12_fl + S12_f
        S33_tot = S33_fl + S33_f
        J3_over_rsin_tot = J3_over_rsin_fl + J3_over_rsin_f

        # Exact coupled KEH/CST elliptic sources
        S_rho = (
            re2 * 8.0 * np.pi * e2a * (E_tot + S33_tot)
            + (rhat_sin ** 2) * np.exp(-2.0 * rho) * grad_om2
            + inv_r * gam_r + inv_r2 * cot_gam_th
            - grad_gam_rho
        )
        S_rho[0, :] = re2 * 8.0 * np.pi * e2a[0, :] * (E_tot[0, :] + S33_tot[0, :])
        S_rho[-1, :] = 0.0

        S_B = re2 * 8.0 * np.pi * e2a * B * S12_tot
        S_B[-1, :] = 0.0

        S_om = (
            -re2 * 16.0 * np.pi * e2a * np.exp(rho) * J3_over_rsin_tot
            + 2.0 * grad_rho_om - grad_gam_om
        )
        S_om[-1, :] = 0.0

        rho_new = grid.solve_poisson(S_rho, "rho")
        B_new = np.maximum(1.0 + grid.solve_poisson(S_B, "B"), 1e-6)
        gam_new = np.log(B_new)
        om_new = grid.solve_poisson(S_om, "om")

        # Pole-center enthalpy rescaling with effective lapse nu_eff = nu - x c0 chi0
        nu_new = 0.5 * (gam_new + rho_new)
        nu_eff_new = nu_new - xv * c0v * chi0_new
        dnu_pc = interp_s_pole(nu_eff_new[:, -1]) - float(nu_eff_new[0, 0])
        if dnu_pc <= 0.0:
            raise RuntimeError(f"Branch limit reached: non-positive dnu_eff_pc={dnu_pc:.4e} at x_scale={x_scale}")
        scale2 = max(0.25, min(4.0, Hc / dnu_pc))
        scale = math.sqrt(scale2)
        r_e_new = r_e * scale
        rho_new *= scale2
        gam_new *= scale2
        chi0_new *= scale2
        om_new *= scale

        # Exact 2D Poisson equation for zeta = alpha + nu
        nu_new_r, nu_new_th, _, _, _ = grid.derivs_rhat_th(0.5 * (gam_new + rho_new))
        om_new_r, om_new_th, _, _, _ = grid.derivs_rhat_th(om_new)
        grad_nu_new2 = nu_new_r ** 2 + inv_r2 * nu_new_th ** 2
        grad_om_new2 = om_new_r ** 2 + inv_r2 * om_new_th ** 2
        S_zeta = (
            (r_e_new ** 2) * 8.0 * np.pi * e2a * S33_tot
            + 0.75 * (rhat_sin ** 2) * np.exp(-2.0 * rho_new) * grad_om_new2
            - grad_nu_new2
        )
        S_zeta[-1, :] = 0.0
        Sz_l = grid.W_zeta @ S_zeta.T
        zl = np.einsum("lij,lj->li", grid.G_zeta, Sz_l)
        zeta_new = gam_new[:, -1:] + zl.T @ (grid.P_zeta - 1.0)
        alp_new = zeta_new - 0.5 * (gam_new + rho_new)
        alp_new[-1, :] = 0.0

        err = max(
            float(np.max(np.abs(rho_new - rho))),
            float(np.max(np.abs(gam_new - gam))),
            float(np.max(np.abs(alp_new - alp))),
            float(np.max(np.abs(om_new - om_hat))),
            float(np.max(np.abs(chi0_new - chi0))),
            abs(r_e_new - r_e) / max(r_e, 1e-12),
        )

        lam = relax if it > 3 else min(relax, 0.4)
        rho = (1.0 - lam) * rho + lam * rho_new
        gam = (1.0 - lam) * gam + lam * gam_new
        alp = (1.0 - lam) * alp + lam * alp_new
        om_hat = (1.0 - lam) * om_hat + lam * om_new
        chi0 = (1.0 - lam) * chi0 + lam * chi0_new
        r_e = (1.0 - lam) * r_e + lam * r_e_new

        if verbose and (it <= 5 or it % 15 == 0 or err < tol):
            print(f"  [iter {it:3d}] err={err:.3e} r_e={r_e:.6f} chi0_c={chi0[0,0]:.5f} Om_hat={Om_hat:.6f}")
        if err < tol:
            break

    # Converged consistent evaluation of all fields, observables, and virial identities
    nu = 0.5 * (gam + rho)
    bet = 0.5 * (gam - rho)
    om = om_hat / r_e
    Omega = Om_hat / r_e
    freq_Hz = Omega * C_KM_S / (2.0 * math.pi)
    nu_eff = nu - xv * c0v * chi0
    v = np.clip((Om_hat - om_hat) * rhat_sin * np.exp(-(rho - xv * c0v * chi0)), -0.99, 0.99)
    v2 = v ** 2
    inv_1mv2 = 1.0 / (1.0 - v2)
    H = Hc + float(nu_eff[0, 0]) - nu_eff - 0.5 * np.log(1.0 - v2)
    inside = (H > 0.0) & (s[:, None] <= 0.500001)
    H_pos = np.where(inside, H, 0.0)
    eps = np.zeros_like(H)
    P = np.zeros_like(H)
    rho0 = np.zeros_like(H)
    if np.any(inside):
        r0_v, p_v, e_v = R2D._eos_vec(eos, H_pos[inside])
        rho0[inside] = r0_v
        P[inside] = p_v
        eps[inside] = e_v

    f_tal = np.exp(-xv * c0v * chi0)
    E_f, S12_f, S33_f, J3_f, J3_over_rsin_f = _eval_field_tmunu_zamo(
        grid, r_e, nu, alp, bet, om, eps, P, v, U, chi0,
        c1, c2, c3, c4, xv, c0v, frv, kSv,
    )
    E_fl = f_tal * (eps + (eps + P) * v2 * inv_1mv2)
    S12_fl = f_tal * (2.0 * P)
    S33_fl = f_tal * (P + (eps + P) * v2 * inv_1mv2)
    J3_fl = (eps + P) * v * inv_1mv2

    E_tot = E_fl + E_f
    S12_tot = S12_fl + S12_f
    S33_tot = S33_fl + S33_f
    J3_tot = J3_fl + J3_f

    I_lo, _ = grid._cumint_weights()
    w_s = I_lo[-1]
    w_mu = grid.wmu
    vol3 = np.zeros(Ns)
    vol3[1:-1] = (s[1:-1] ** 2) / (grid.om_s[1:-1] ** 4)
    W3 = 4.0 * np.pi * (r_e ** 3) * (w_s * vol3)[:, None] * w_mu[None, :]
    e2a = np.exp(2.0 * alp)
    e_gam = np.exp(gam)
    e_bet = np.exp(bet)

    # Komar mass (exact total fluid + scalar + aether)
    M_komar = float(np.sum(W3 * e2a * e_gam * (
        (E_tot + S12_tot + S33_tot) + 2.0 * rhat_sin * om_hat * np.exp(-rho) * J3_tot
    )))
    # Asymptotic ADM mass from monopole of S_rho
    S_rho_0 = grid.W_rho[0] @ S_rho.T
    M_asymp = float(0.5 * r_e * np.sum(w_s * vol3 * S_rho_0))

    # Baryon mass M0
    M0 = float(np.sum(W3 * e2a * e_bet * rho0 / np.sqrt(1.0 - v2)))

    # Komar angular momentum J (total fluid + field)
    J_komar = float(np.sum(W3 * r_e * rhat_sin * e2a * e_gam * np.exp(-rho) * J3_tot))
    vol5 = np.zeros(Ns)
    vol5[1:-1] = (s[1:-1] ** 4) / (grid.om_s[1:-1] ** 6)
    S_om_0 = grid.W_om[0] @ S_om.T
    J_asymp = float(-(1.0 / 6.0) * (r_e ** 2) * np.sum(w_s * vol5 * S_om_0))

    I_val = J_komar / Omega if Omega > 1e-15 else 0.0
    T_rot = 0.5 * Omega * J_komar
    M_p = float(np.sum(W3 * e2a * e_bet * f_tal * eps / np.sqrt(1.0 - v2)))
    W_grav = M_p + T_rot - M_komar
    T_over_W = T_rot / W_grav if W_grav > 0 else 0.0

    R_eq = float(r_e * math.exp(float(bet[ieq, 0])))
    r_p = r_e * r_ratio
    R_p_coord = float(r_p * math.exp(interp_s_pole(bet[:, -1])))

    # GRV2 virial identity INCLUDING scalar + aether S33_f
    nu_r, nu_th, _, _, _ = grid.derivs_rhat_th(nu)
    grad_nu2 = nu_r ** 2 + inv_r2 * nu_th ** 2
    om_r, om_th, _, _, _ = grid.derivs_rhat_th(om_hat)
    grad_om2 = om_r ** 2 + inv_r2 * om_th ** 2

    th_q, w_thq = np.polynomial.legendre.leggauss(120)
    th_q = 0.25 * np.pi * (th_q + 1.0)
    w_thq = 0.25 * np.pi * w_thq
    mu_q = np.cos(th_q)
    grv2_a_s = np.zeros(Ns)
    grv2_b_s = np.zeros(Ns)
    f_grv2_a = (r_e ** 2) * 8.0 * np.pi * e2a * S33_tot
    f_grv2_b = grad_nu2 - 0.75 * (rhat_sin ** 2) * np.exp(-2.0 * rho) * grad_om2
    for i in range(1, Ns - 1):
        grv2_a_s[i] = float(np.sum(w_thq * CubicSpline(mu, f_grv2_a[i])(mu_q)))
        grv2_b_s[i] = float(np.sum(w_thq * CubicSpline(mu, f_grv2_b[i])(mu_q)))
    vol2 = np.zeros(Ns)
    vol2[1:-1] = s[1:-1] / (grid.om_s[1:-1] ** 3)
    I2_A = 2.0 * float(np.sum(w_s * vol2 * grv2_a_s))
    I2_B = 2.0 * float(np.sum(w_s * vol2 * grv2_b_s))
    GRV2 = abs(1.0 - I2_B / I2_A) if abs(I2_A) > 1e-30 else 0.0

    # GRV3 virial identity INCLUDING scalar + aether (S12_f + S33_f)
    W3_s = 4.0 * np.pi * r_e * w_s[:, None] * w_mu[None, :]
    s2_col = (s ** 2)[:, None]
    inv_oms2 = np.where(s < 1.0, 1.0 / np.maximum(grid.om_s ** 2, 1e-30), 0.0)[:, None]
    nu_s = grid.Ds @ nu
    bet_s = grid.Ds @ bet
    om_s_d = grid.Ds @ om_hat
    _, bet_th, _, _, _ = grid.derivs_rhat_th(bet)
    s2_th = (grid.sin_th ** 2)[None, :]
    s4_oms2 = np.where(s < 1.0, (s ** 4) / np.maximum(grid.om_s ** 2, 1e-30), 0.0)[:, None]

    chi_s_d = grid.Ds @ chi0
    _, chi_th_d, _, _, _ = grid.derivs_rhat_th(chi0)
    chi_r_d, _, _, _, _ = grid.derivs_rhat_th(chi0)
    grad_chi_rhat2 = chi_r_d ** 2 + inv_r2 * chi_th_d ** 2
    S33_sc_kin = -(c0v * xv) / (8.0 * np.pi) * np.exp(-2.0 * alp) * grad_chi_rhat2 / (r_e ** 2)
    I3_A_sc = -0.5 * c0v * xv * float(np.sum(W3_s * (s2_col * chi_s_d ** 2 + inv_oms2 * chi_th_d ** 2)))
    I3_A = float(np.sum(W3 * 4.0 * np.pi * e2a * (S12_tot + (S33_tot - S33_sc_kin)))) + I3_A_sc
    I3_B = float(np.sum(W3_s * (
        (s2_col * nu_s ** 2 + inv_oms2 * nu_th ** 2)
        + (s2_col * nu_s * bet_s + inv_oms2 * nu_th * bet_th)
        + 0.5 * (s2_col * bet_s ** 2 + inv_oms2 * bet_th ** 2)
        - 0.375 * s2_th * np.exp(-2.0 * rho) * (s4_oms2 * om_s_d ** 2 + vol3[:, None] * om_th ** 2)
    )))
    GRV3 = abs(1.0 - I3_B / I3_A) if abs(I3_A) > 1e-30 else 0.0

    # Scalar charge Q_sc and field energy fraction
    E_field_int = float(np.sum(W3 * e2a * e_gam * E_f)) / MSUN_KM

    return dict(
        eos=eos.name, Hc=float(Hc), r_ratio=float(r_ratio), x_scale=float(x_scale),
        x_eff=float(xv), c1=c1, c2=c2, c3=c3, c4=c4,
        r_e=float(r_e), R_eq=R_eq, R_p=R_p_coord, R_p_over_R_eq=R_p_coord / R_eq,
        Omega=float(Omega), Om_hat=float(Om_hat), freq_Hz=float(freq_Hz),
        M=M_komar / MSUN_KM, M_km=M_komar, M_asymp=M_asymp / MSUN_KM,
        M_rel_diff=abs(M_komar - M_asymp) / max(M_komar, 1e-30),
        M0=M0 / MSUN_KM, M0_km=M0,
        J=J_komar, J_asymp=J_asymp,
        J_rel_diff=abs(J_komar - J_asymp) / max(abs(J_komar), 1e-30) if abs(J_komar) > 1e-15 else 0.0,
        I=I_val, T_over_W=T_over_W,
        GRV2=GRV2, GRV3=GRV3, I2_A=I2_A, I2_B=I2_B, I3_A=I3_A, I3_B=I3_B,
        chi0_c=float(chi0[0, 0]), E_field_Msun=E_field_int,
        iters=it, err=err,
        rho=rho, gam=gam, alp=alp, om_hat=om_hat, om=om, nu=nu, bet=bet,
        chi0=chi0, U=U, H=H_pos, eps=eps, P=P, rho0=rho0, v=v,
        grid=grid,
    )


def solve_coupled_M_and_freq(
    eos, M_target, freq_Hz, x_scale=1.0, setn="b1", mode="tal", par=0.0,
    grid=None, Ns=161, Nmu=25, Nl=14, Hc_guess=None, r_ratio_guess=None,
    tol_root=1e-7, tol_scf=1e-9, init_sol=None, include_aether_U=True
):
    """Find coupled (Hc, r_ratio) yielding target gravitational mass M_target [Msun] and spin freq_Hz."""
    if grid is None:
        grid = R2D.KEHGrid(Ns=Ns, Nmu=Nmu, Nl=Nl)
    if Hc_guess is None:
        Hc_guess = 0.22
    if r_ratio_guess is None:
        r_ratio_guess = 1.0 if freq_Hz <= 1e-9 else max(0.65, 1.0 - 2.5e-7 * freq_Hz ** 2)

    if init_sol is not None and abs(float(init_sol.get("freq_Hz", 0.0)) - freq_Hz) > 150.0:
        init_sol = None
    if init_sol is None and freq_Hz > 1e-9:
        gr0 = R2D.solve_for_M_and_freq(eos, M_target, freq_Hz, grid=grid)
        Hc_guess = gr0["Hc"]
        r_ratio_guess = gr0["r_ratio"]
        init_sol = gr0
    last = {"sol": init_sol}
    if freq_Hz <= 1e-9:
        from scipy.optimize import brentq
        def f_M(Hc_val):
            s_out = solve_rotstar_coupled(
                eos, Hc_val, r_ratio=1.0, x_scale=x_scale, setn=setn, mode=mode, par=par,
                grid=grid, tol=tol_scf, init=last["sol"], include_aether_U=False,
            )
            last["sol"] = s_out
            return s_out["M"] - M_target
        # Bracket around Hc_guess
        lo = max(0.03, Hc_guess * 0.65)
        hi = min(0.75, Hc_guess * 1.45)
        f_lo = f_M(lo)
        f_hi = f_M(hi)
        if f_lo * f_hi > 0:
            lo, hi = 0.04, 0.70
        Hc_sol = brentq(f_M, lo, hi, xtol=1e-8, rtol=1e-8)
        return solve_rotstar_coupled(
            eos, Hc_sol, r_ratio=1.0, x_scale=x_scale, setn=setn, mode=mode, par=par,
            grid=grid, tol=tol_scf, init=last["sol"], include_aether_U=False,
        )

    def resid(vec):
        Hc_v, rr_v = float(vec[0]), float(vec[1])
        rr_v = max(0.55, min(0.99999, rr_v))
        Hc_v = max(0.03, min(0.75, Hc_v))
        s_out = solve_rotstar_coupled(
            eos, Hc_v, r_ratio=rr_v, x_scale=x_scale, setn=setn, mode=mode, par=par,
            grid=grid, tol=tol_scf, init=last["sol"], include_aether_U=include_aether_U,
        )
        last["sol"] = s_out
        return np.array([
            (s_out["M"] - M_target) / M_target,
            (s_out["freq_Hz"] - freq_Hz) / max(freq_Hz, 1.0),
        ])

    sol_r = root(resid, np.array([Hc_guess, r_ratio_guess]), method="hybr", tol=tol_root)
    if not sol_r.success and float(np.linalg.norm(sol_r.fun)) > 1e-4:
        raise RuntimeError(f"Root failed for M={M_target}, f={freq_Hz}, x_scale={x_scale}: {sol_r.message}")
    return last["sol"]


if __name__ == "__main__":
    eos = EN.make_nuclear_eos("SLy4")
    grid = R2D.KEHGrid(Ns=161, Nmu=25, Nl=14)
    print("=== Quick self-consistency test: SLy4 1.4 Msun, 642 Hz ===", flush=True)
    gr = R2D.solve_for_M_and_freq(eos, 1.4, 642.0, grid=grid)
    print(f"GR ref:     M={gr['M']:.6f} R_eq={gr['R_eq']:.5f} I={gr['I']:.4f} GRV2={gr['GRV2']:.2e} GRV3={gr['GRV3']:.2e}")
    prev = gr
    for xs in [1e-3, 1.0, 10.0, 50.0, 1e3, 1e4, 3e4]:
        cs = tuple(xs * v for v in B1_BASE)
        sol = solve_coupled_M_and_freq(
            eos, 1.4, 642.0, x_scale=xs, grid=grid,
            Hc_guess=prev["Hc"], r_ratio_guess=prev["r_ratio"], init_sol=prev,
        )
        prev = sol
        dR = (sol["R_eq"] - gr["R_eq"]) / gr["R_eq"]
        dI = (sol["I"] - gr["I"]) / gr["I"]
        tal = T2D.solve_tal_2d(sol, setn=cs, mode="tal", x=xs * XTAL_DEFAULT, n_el_in=14, n_el_out=10, p_r=5, N_th=8)
        print(
            f"x_scale={xs:8.3g} (x={sol['x_eff']:.2e}): it={sol['iters']:3d} err={sol['err']:.1e} "
            f"dR/R={dR:+.3e} dI/I={dI:+.3e} GRV2={sol['GRV2']:.2e} GRV3={sol['GRV3']:.2e} "
            f"|a2hat|={abs(tal['alpha2hat']):.6e}",
            flush=True,
        )
