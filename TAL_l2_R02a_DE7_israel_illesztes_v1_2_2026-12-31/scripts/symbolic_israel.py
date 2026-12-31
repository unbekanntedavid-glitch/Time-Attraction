#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Exact symbolic derivations for perturbed Israel and Einstein-aether junction conditions on r = R + eps2*xi2*P2(theta)."""
from __future__ import annotations
import sympy as sp

def run():
    R, M, th, eps2, xi2 = sp.symbols("R M theta eps2 xi2", positive=True, real=True)
    N, Np, Npp, L, Lp = sp.symbols("N Np Npp L Lp", real=True, positive=True)
    Nm, Nmp, Lm = sp.symbols("Nm Nmp Lm", real=True, positive=True)
    H0, H2, KRW = sp.symbols("H0 H2 KRW", real=True)
    H0p, H2p, KRWp = sp.symbols("H0p H2p KRWp", real=True)
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4", real=True)
    u0, ur, urp = sp.symbols("u0 ur urp", real=True)

    P2 = (3 * sp.cos(th)**2 - 1) / 2
    P2p = sp.diff(P2, th)
    st = sp.sin(th)

    # 1. Exact spherical thin-shell Israel formulas (eps2=0, s=0, v=0, continuous N across r=R)
    # Outward unit normal n = (0, 1/L, 0, 0), K_tt = -N*Np/L, K_thth = R/L, K_phph = R*sin^2/L
    Ktt_p, Kthth_p, Kphph_p = -N * Np / L, R / L, R * st**2 / L
    Ktt_m, Kthth_m, Kphph_m = -N * Nmp / Lm, R / Lm, R * st**2 / Lm
    jKtt = sp.simplify(Ktt_p - Ktt_m)
    jKthth = sp.simplify(Kthth_p - Kthth_m)
    jKphph = sp.simplify(Kphph_p - Kphph_m)
    jK = sp.simplify((-1 / N**2) * jKtt + (1 / R**2) * jKthth + (1 / (R**2 * st**2)) * jKphph)
    # 8*pi*S_ab = -([K_ab] - gamma_ab [K])
    S8_tt = sp.simplify(-(jKtt - (-N**2) * jK))
    S8_thth = sp.simplify(-(jKthth - (R**2) * jK))
    S8_phph = sp.simplify(-(jKphph - (R**2 * st**2) * jK))

    expected_S8_tt = -2 * N**2 / R * (1 / L - 1 / Lm)
    expected_S8_thth = R**2 * ((Np / L - Nmp / Lm) / N + (1 / L - 1 / Lm) / R)

    # Flat & Schwarzschild checks
    flat_ok = (S8_tt.subs({N: 1, Np: 0, Nmp: 0, L: 1, Lm: 1}) == 0 and
               S8_thth.subs({N: 1, Np: 0, Nmp: 0, L: 1, Lm: 1}) == 0)
    f = sp.sqrt(1 - 2 * M / R)
    fp = M / (R**2 * f)
    sch_ok = (sp.simplify(S8_tt.subs({N: f, Np: fp, Nmp: fp, L: 1 / f, Lm: 1 / f})) == 0 and
              sp.simplify(S8_thth.subs({N: f, Np: fp, Nmp: fp, L: 1 / f, Lm: 1 / f})) == 0)

    # 2. Induced 3-metric gamma_ab on deformed surface r_Sigma(theta) = R + eps2*xi2*P2(theta) through O(eps2^2)
    # Static background (v=0): g_tt = -(N(r))^2*(1 + eps2*P2*H0(r)), g_rr = L(r)^2*(1 + eps2*P2*H2(r)),
    # g_thth = r^2*(1 + eps2*P2*KRW(r)), e_theta = (0, eps2*xi2*P2', 1, 0).
    dr = eps2 * xi2 * P2
    N_s = N + Np * dr + Npp * dr**2 / 2
    H0_s = H0 + H0p * dr
    KRW_s = KRW + KRWp * dr
    r_s = R + dr

    gam_tt = sp.series(-(N_s**2) * (1 + eps2 * P2 * H0_s), eps2, 0, 3).removeO()
    gam_thth = sp.series((r_s**2) * (1 + eps2 * P2 * KRW_s) + (L**2) * (eps2 * xi2 * P2p)**2, eps2, 0, 3).removeO()
    gam_phph = sp.series((r_s**2) * st**2 * (1 + eps2 * P2 * KRW_s), eps2, 0, 3).removeO()

    gam_tt_e1 = sp.simplify(sp.expand(gam_tt).coeff(eps2, 1))
    gam_tt_e2 = sp.simplify(sp.expand(gam_tt).coeff(eps2, 2))
    gam_thth_e1 = sp.simplify(sp.expand(gam_thth).coeff(eps2, 1))
    gam_thth_e2 = sp.simplify(sp.expand(gam_thth).coeff(eps2, 2))
    gam_phph_e1 = sp.simplify(sp.expand(gam_phph).coeff(eps2, 1))
    gam_phph_e2 = sp.simplify(sp.expand(gam_phph).coeff(eps2, 2))

    # Continuity condition at O(eps2^1) with continuous background (N, R):
    # [gam_tt_e1] = 0 <=> [H0 + 2*xi2*Np/N] = 0
    # [gam_thth_e1] = 0 <=> [KRW + 2*xi2/R] = 0
    cont_tt_ok = sp.simplify(gam_tt_e1 + N**2 * P2 * (H0 + 2 * xi2 * Np / N)) == 0
    cont_thth_ok = sp.simplify(gam_thth_e1 - R**2 * P2 * (KRW + 2 * xi2 / R)) == 0
    # Note: at O(eps2^2), gamma_thth acquires the surface-slope term L^2 * xi2^2 * (P2')^2!
    slope_term_ok = sp.simplify(gam_thth_e2.subs({KRW: 0, KRWp: 0}) - xi2**2 * (P2**2 + L**2 * P2p**2)) == 0

    # 3. Spherical static Einstein-aether normal flux J_n_mu = sum_{k=1}^4 c_k J^{(k)}_{n, mu}
    # For static spherical metric g = diag(-N^2, L^2, r^2, r^2 sin^2) and u^mu = (1/N, 0, 0, 0), n_mu = (0, L, 0, 0), n^mu = (0, 1/L, 0, 0):
    # nabla_a u^b: Gamma^t_{tr} = N'/N, Gamma^r_{tt} = N*N'/L^2 => nabla_r u^t = -N'/N^2 + (N'/N)/N = 0;
    # nabla_t u^r = Gamma^r_{tt} u^t = N'/L^2; a^r = u^t nabla_t u^r = N'/(N*L^2), a_r = N'/N; theta = nabla_a u^a = 0.
    # Therefore:
    # J1_{n, mu} = n^b nabla_b u_mu = 0 (since nabla_r u_mu = 0!)
    # J2_{n, mu} = n_mu * theta = 0
    # J3_{n, mu} = n_a nabla_mu u^a = L * nabla_mu u^r => only mu=t is nonzero: J3_{n, t} = L * (N'/L^2) = N'/L!
    # J4_{n, mu} = (n_a u^a) a_mu = 0 (since n_a u^a = 0 for static u^r = 0!)
    # With nonzero radial aether component u^r = ur (at O(v)), u^t = sqrt(1 + L^2 ur^2)/N, all four J1..J4 become active!
    J_static_t = c3 * Np / L
    J_static_r = sp.Integer(0)

    # 4. Reading-limit #4 verification: K_RW cancellation in shift-dependent EH density
    # holds specifically for the linear-in-eps2 multiplicative parametrization g_thth = r^2*(1 + eps2*P2*KRW).
    dA = sp.Symbol("dA", real=True)
    # In this parametrization, g_tt = -N^2(1+e H0), g_rr = L^2(1+e H2), g_thth = r^2(1+e KRW), g_phph = r^2 sin^2(1+e KRW):
    # sqrt(-g) * g^{rr} * g^{thth} / g_{tt} = [N L r^2 sin sqrt((1+e H0)(1+e H2))(1+e KRW)] * [1/(L^2(1+e H2))] * [1/(r^2(1+e KRW))] / [-N^2(1+e H0)]
    # Notice (1 + e*KRW) cancels identically in this linear multiplicative parametrization!
    e_sym = sp.Symbol("e_sym", real=True)
    vol_fac = sp.sqrt((1 + e_sym * H0) * (1 + e_sym * H2)) * (1 + e_sym * KRW)
    shift_fac = sp.simplify(vol_fac / ((1 + e_sym * H2) * (1 + e_sym * KRW) * (1 + e_sym * H0)))
    krw_cancels_param = (sp.diff(shift_fac, KRW) == 0)

    checks = dict(
        sym_spherical_S8_tt=sp.simplify(S8_tt - expected_S8_tt) == 0,
        sym_spherical_S8_thth=sp.simplify(S8_thth - expected_S8_thth) == 0,
        sym_flat_limit_zero=bool(flat_ok),
        sym_schwarzschild_limit_zero=bool(sch_ok),
        sym_deformed_gamma_tt_e1_continuity=bool(cont_tt_ok),
        sym_deformed_gamma_thth_e1_continuity=bool(cont_thth_ok),
        sym_deformed_gamma_thth_e2_slope_term=bool(slope_term_ok),
        sym_krw_cancellation_in_linear_mult_param=bool(krw_cancels_param),
    )

    return dict(
        spherical_thin_shell=dict(
            jump_K_tt=str(jKtt),
            jump_K_thth=str(jKthth),
            jump_K_phph=str(jKphph),
            jump_K_trace=str(jK),
            eight_pi_S_tt=str(S8_tt),
            eight_pi_S_thth=str(S8_thth),
            eight_pi_S_phph=str(S8_phph),
        ),
        deformed_surface_induced_metric=dict(
            surface_definition="r_Sigma(theta) = R + eps2 * xi2 * P2(cos(theta)) (prescribed, not derived)",
            gamma_tt_e1=str(gam_tt_e1),
            gamma_tt_e2=str(gam_tt_e2),
            gamma_thth_e1=str(gam_thth_e1),
            gamma_thth_e2=str(gam_thth_e2),
            gamma_phph_e1=str(gam_phph_e1),
            gamma_phph_e2=str(gam_phph_e2),
            continuity_O_eps2_1_note="For continuous background (N, R), [gamma_ab]=0 at O(eps2^1) iff [H0 + 2*xi2*N'/N]=0 and [KRW + 2*xi2/R]=0.",
        ),
        static_spherical_aether_flux=dict(
            Jn_t_static=str(J_static_t),
            Jn_r_static=str(J_static_r),
            note="For static spherical u^mu=(1/N,0,0,0), J1_n=J2_n=J4_n=0 and only J3_{n,t}=N'/L is nonzero (so Jn_t = c3 * N'/L). Nonzero u^r, u^theta at O(v, v^3) activate all four c1..c4 flux components.",
        ),
        krw_cancellation_scope_note="K_RW cancels to all orders in eps2 from L_EH_shift ONLY for the used linear-in-eps2 multiplicative parametrization g_thth = r^2*(1 + eps2*P2*K_RW), g_phph = g_thth*sin^2(theta).",
        checks=checks,
    )
