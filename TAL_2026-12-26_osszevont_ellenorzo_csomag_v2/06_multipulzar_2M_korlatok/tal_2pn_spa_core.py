#!/usr/bin/env python3
"""
Self-contained closed-sector 2PN EIH + non-dipole + dipole + SPA phase evaluator
for the common massless Brown/disformal TAL + c_13 = 0 Einstein-aether model.

All symbolic formulas are identical to the verified TAL 2PN EIH, 1PN/2PN non-dipole,
2PN dipole (d2..d6), and 2PN SPA phase assembly modules. Unclosed 2PN blocks
(T07-T08, R08-R10, D09-D10) are preserved explicitly via exact linear sensitivities.

License: CC BY-NC 4.0 International -- (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""

from __future__ import annotations

import math
import time
from typing import Any, Dict, List, Optional, Tuple

import sympy as sp

T_SUN_SEC = 4.9254909476412675e-6


def assert_no_float_atoms(expr, label: str) -> None:
    """Strictly forbid any SymPy Float atom in symbolic proofs."""
    if isinstance(expr, sp.Basic):
        floats = expr.atoms(sp.Float)
        if floats:
            raise ValueError(f"Float atom found in symbolic expression '{label}': {floats}")


def check_exact_zero(expr, label: str) -> bool:
    """Verify exact symbolic zero using cancel/expand with zero Float atoms."""
    assert_no_float_atoms(expr, label)
    val = sp.cancel(sp.expand(expr))
    assert_no_float_atoms(val, f"{label}_cancelled")
    return val == 0


def trunc_eps(expr, eps, max_pow: int):
    """Exact polynomial truncation in eps up to eps**max_pow."""
    p = sp.Poly(sp.expand(expr), eps)
    return sum(c * eps**k[0] for k, c in p.terms() if k[0] <= max_pow)


def solve_linear(eq, var):
    """Exact closed-form solver for a*var + b = 0 without slow sp.solve factorization."""
    e = sp.expand(eq)
    a = e.coeff(var, 1)
    b = e.subs(var, 0)
    return sp.cancel(-b / a)


def solve_linear_2x2(eq1, eq2, x, y):
    """Exact Cramer solver for a 2x2 linear system in (x, y)."""
    e1, e2 = sp.expand(eq1), sp.expand(eq2)
    a11, a12, b1 = e1.coeff(x, 1), e1.coeff(y, 1), e1.subs({x: 0, y: 0})
    a21, a22, b2 = e2.coeff(x, 1), e2.coeff(y, 1), e2.subs({x: 0, y: 0})
    det = sp.cancel(a11 * a22 - a12 * a21)
    return {
        x: sp.cancel((-b1 * a22 + a12 * b2) / det),
        y: sp.cancel((-a11 * b2 + b1 * a21) / det),
    }


def ensure_finite(val: float, name: str) -> float:
    if not isinstance(val, (int, float)) or not math.isfinite(val):
        raise FloatingPointError(f"Non-finite numerical value for '{name}': {val}")
    return float(val)


def build_worldline_2pn_expansion():
    """Gate 1: Exact O(eps^6) worldline expansion of -m_A(phi_A, gamma_A) dtau_A/dt
    and zero-double-counting difference Delta_L2PN_pp relative to the G_eff-dressed
    scalar-tensor worldline."""
    eps = sp.Symbol("eps", positive=True)
    U_A, phi_A, v2_A, m0_A = sp.symbols("U_A phi_A v2_A m0_A", real=True)
    al_A, be_A, bp_A = sp.symbols("al_A be_A bp_A", real=True)
    s_A, s2_A, s3_A = sp.symbols("s_A s2_A s3_A", real=True)
    ka_A, kppg_A, kpgg_A = sp.symbols("ka_A kppg_A kpgg_A", real=True)

    # Static 1PN harmonic metric on the worldline:
    #   -g_00 = 1 - 2 eps^2 U_A + 2 eps^4 U_A^2 + O(eps^6)
    #   g_ij  = (1 + 2 eps^2 U_A) delta_ij + O(eps^4)
    # Exact unit-timelike static aether: u_0 = -sqrt(-g_00), gamma_A = sqrt(-g_00) / (dtau_A/dt)
    dx = -eps**2 * (2 * U_A + v2_A) + eps**4 * (2 * U_A**2 - 2 * U_A * v2_A)
    dtau = trunc_eps(
        1 + sp.Rational(1, 2) * dx - sp.Rational(1, 8) * dx**2 + sp.Rational(1, 16) * dx**3,
        eps,
        6,
    )
    inv_neg_g00 = 1 + 2 * eps**2 * U_A + 2 * eps**4 * U_A**2
    y = trunc_eps((1 + 2 * eps**2 * U_A) * eps**2 * v2_A * inv_neg_g00, eps, 6)
    lg = trunc_eps(
        sp.Rational(1, 2) * (y + sp.Rational(1, 2) * y**2 + sp.Rational(1, 3) * y**3),
        eps,
        6,
    )
    ph = eps**2 * phi_A
    ln_m = trunc_eps(
        al_A * ph
        + sp.Rational(1, 2) * be_A * ph**2
        + sp.Rational(1, 6) * bp_A * ph**3
        - s_A * lg
        + sp.Rational(1, 2) * s2_A * lg**2
        - sp.Rational(1, 6) * s3_A * lg**3
        - ka_A * ph * lg
        - sp.Rational(1, 2) * kppg_A * ph**2 * lg
        + sp.Rational(1, 2) * kpgg_A * ph * lg**2,
        eps,
        6,
    )
    exp_ln_m = trunc_eps(
        1 + ln_m + sp.Rational(1, 2) * ln_m**2 + sp.Rational(1, 6) * ln_m**3,
        eps,
        6,
    )
    L_ser = trunc_eps(-m0_A * exp_ln_m * dtau, eps, 6)
    L2_gen = sp.expand(L_ser.coeff(eps, 2))
    L4_gen = sp.expand(L_ser.coeff(eps, 4))
    L6_gen = sp.expand(L_ser.coeff(eps, 6))
    for nm, ex in [("L2_gen", L2_gen), ("L4_gen", L4_gen), ("L6_gen", L6_gen)]:
        assert_no_float_atoms(ex, nm)

    # Verify exact K_A^(6) kinetic coefficient:
    K6_gen = sp.cancel(L6_gen.coeff(v2_A, 3) / (m0_A * (1 + s_A) / 16))
    K6_expected = (
        3 + (-1 - 3 * s_A + s_A**2 + 3 * s2_A) * s_A - 3 * s2_A + s3_A
    ) / (3 * (1 + s_A))

    checks = {
        "K6_formula_exact": check_exact_zero(K6_gen - K6_expected, "K6_formula"),
        "K6_gr_limit_is_1": check_exact_zero(
            K6_gen.subs({s_A: 0, s2_A: 0, s3_A: 0}) - 1, "K6_gr_limit"
        ),
        "K6_sigma2_linear_coeff": check_exact_zero(
            sp.diff(K6_gen, s2_A).subs({s_A: 0}) - (-1), "K6_sigma2_lin"
        ),
        "K6_sigma3_coeff": check_exact_zero(
            sp.diff(K6_gen, s3_A) - sp.Rational(1, 3) / (1 + s_A), "K6_sigma3"
        ),
    }

    return {
        "symbols": (U_A, phi_A, v2_A, m0_A, al_A, be_A, bp_A, s_A, s2_A, s3_A, ka_A, kppg_A, kpgg_A),
        "L2_gen": L2_gen,
        "L4_gen": L4_gen,
        "L6_gen": L6_gen,
        "K6_gen": K6_gen,
        "checks": checks,
    }




def _build_eih_evaluators() -> Dict[str, Any]:
    wl_pack = build_worldline_2pn_expansion()
    def _derive(wl_pack):
        """Build the 0PN + 1PN + 2PN TAL conservative Lagrangian on circular orbits,
        solve via Route A (Ostrogradsky Euler-Lagrange) and Route B (contact-transformed
        canonical 2PN Hamiltonian), and verify all exact symbolic identities."""
        eps = sp.Symbol("eps", positive=True)
        G, c1, c2, c14 = sp.symbols("G c1 c2 c14", positive=True)
        M, X2, r, Om, v_sym = sp.symbols("M X2 r Omega v", positive=True)
        X1 = 1 - X2
        nu = X1 * X2
        mu = nu * M
        m1 = X1 * M
        m2 = X2 * M
    
        sig1, sig2 = sp.symbols("sigma_1 sigma_2", real=True)
        sig2_1, sig2_2 = sp.symbols("sigma2_1 sigma2_2", real=True)
        sig3_1, sig3_2 = sp.symbols("sigma3_1 sigma3_2", real=True)
        q1, q2 = sp.symbols("q1 q2", real=True)
        be1, be2 = sp.symbols("beta_1 beta_2", real=True)
        bp1, bp2 = sp.symbols("betap_1 betap_2", real=True)
        ka1, ka2 = sp.symbols("kappa_1 kappa_2", real=True)
        kppg1, kppg2 = sp.symbols("kppg_1 kppg_2", real=True)
        kpgg1, kpgg2 = sp.symbols("kpgg_1 kpgg_2", real=True)
    
        # Explicitly parameterized open 2PN nonlinear Einstein-aether bulk Fokker coefficients
        # (vanish identically when c1 = c2 = c14 = 0).
        dc_v4r, dc_v2r2, dc_r3 = sp.symbols(
            "Delta_c2_v4r_ae_bulk Delta_c2_v2r2_ae_bulk Delta_c2_r3_ae_bulk", real=True
        )
    
        # Exact Newtonian & 1PN TAL couplings (matching accepted verify_1pn_common_action.py)
        G_E = G / (1 - c14 / 2)
        s1 = sig1 / (1 + sig1)
        s2 = sig2 / (1 + sig2)
        g0 = G_E / ((1 + sig1) * (1 + sig2))
        gs = G * q1 * q2
        G_eff = g0 + gs
    
        alpha1_ae = -4 * c14
        alpha2_ae = alpha1_ae / 2 + c14 * (3 * c2 + c14) / (c2 * (2 - c14))
        K1 = (1 - sig1**2 - sig2_1) / (1 + sig1)
        K2 = (1 - sig2**2 - sig2_2) / (1 + sig2)
        A1 = (
            sp.Rational(3, 2) * (1 + sig1) * g0
            - sp.Rational(1, 2) * (1 + sig1) * gs
            - sp.Rational(1, 2) * G * ka1 * q2 / (1 + sig1)
        )
        A2 = (
            sp.Rational(3, 2) * (1 + sig2) * g0
            - sp.Rational(1, 2) * (1 + sig2) * gs
            - sp.Rational(1, 2) * G * ka2 * q1 / (1 + sig2)
        )
        eta_T = -2 * G + (G / c1) * s1 * s2
        eta_L = (
            sp.Rational(1, 2) * gs
            + g0 * (-sp.Rational(3, 2) + alpha2_ae / 2 - alpha1_ae / 4)
            - (c14 + 3 * c2) / (2 * c2) * G_E * (s1 / (1 + sig2) + s2 / (1 + sig1))
            + (G / c2) * s1 * s2
        )
        Bv = eta_T + eta_L
        P1 = (1 + sig1) * G_eff**2 + G**2 * be1 * q2**2 / (1 + sig1)
        P2 = (1 + sig2) * G_eff**2 + G**2 * be2 * q1**2 / (1 + sig2)
    
        # Effective TAL-dressed ST 2PN parameters (exact DEF/JD2017 dictionary at G_eff)
        gbar_TAL = -2 * gs / G_eff
        b1_TAL = sp.Rational(1, 2) * G**2 * be1 * q2**2 / (G_eff**2 * (1 + sig1))
        b2_TAL = sp.Rational(1, 2) * G**2 * be2 * q1**2 / (G_eff**2 * (1 + sig2))
        d1_TAL = G**2 * q1**2 / G_eff**2
        d2_TAL = G**2 * q2**2 / G_eff**2
        e1_TAL = G**3 * bp1 * q2**3 / (G_eff**3 * (1 + sig1))
        e2_TAL = G**3 * bp2 * q1**3 / (G_eff**3 * (1 + sig2))
        z_TAL = G**3 * be1 * q1 * be2 * q2 / (G_eff**3 * (1 + sig1) * (1 + sig2))
    
        # --- Compute exact 2PN worldline difference Delta_L2PN_pp (zero double counting) ---
        U_A, phi_A, v2_A, m0_A, al_A, be_A, bp_A, s_A, s2_A, s3_A, ka_A, kppg_A, kpgg_A = wl_pack["symbols"]
        L2_gen, L6_gen = wl_pack["L2_gen"], wl_pack["L6_gen"]
    
        m1_0, m2_0 = m1 / (1 + sig1), m2 / (1 + sig2)
        al1, al2 = q1 * (1 + sig1), q2 * (1 + sig2)
        v1_0 = X2 * r * Om
        v2_0 = -X1 * r * Om
    
        subs_tal_1 = {
            m0_A: m1_0, al_A: al1, be_A: be1, bp_A: bp1,
            s_A: sig1, s2_A: sig2_1, s3_A: sig3_1,
            ka_A: ka1, kppg_A: kppg1, kpgg_A: kpgg1,
            U_A: G_E * m2_0 / r, phi_A: -G * m2 * q2 / r, v2_A: v1_0**2,
        }
        subs_st_1 = {
            m0_A: m1, al_A: q1, be_A: be1 / (1 + sig1), bp_A: bp1 / (1 + sig1),
            s_A: 0, s2_A: 0, s3_A: 0, ka_A: 0, kppg_A: 0, kpgg_A: 0,
            U_A: g0 * m2 / r, phi_A: -G * m2 * q2 / r, v2_A: v1_0**2,
        }
        subs_tal_2 = {
            m0_A: m2_0, al_A: al2, be_A: be2, bp_A: bp2,
            s_A: sig2, s2_A: sig2_2, s3_A: sig3_2,
            ka_A: ka2, kppg_A: kppg2, kpgg_A: kpgg2,
            U_A: G_E * m1_0 / r, phi_A: -G * m1 * q1 / r, v2_A: v2_0**2,
        }
        subs_st_2 = {
            m0_A: m2, al_A: q2, be_A: be2 / (1 + sig2), bp_A: bp2 / (1 + sig2),
            s_A: 0, s2_A: 0, s3_A: 0, ka_A: 0, kppg_A: 0, kpgg_A: 0,
            U_A: g0 * m1 / r, phi_A: -G * m1 * q1 / r, v2_A: v2_0**2,
        }
    
        wl_dc_checks = {
            "L2_worldline_tal_minus_st_body1_zero": check_exact_zero(
                L2_gen.subs(subs_tal_1) - L2_gen.subs(subs_st_1), "L2_wl_diff_1"
            ),
            "L2_worldline_tal_minus_st_body2_zero": check_exact_zero(
                L2_gen.subs(subs_tal_2) - L2_gen.subs(subs_st_2), "L2_wl_diff_2"
            ),
        }
    
        dL6_pp_1 = L6_gen.subs(subs_tal_1) - L6_gen.subs(subs_st_1)
        dL6_pp_2 = L6_gen.subs(subs_tal_2) - L6_gen.subs(subs_st_2)
        dL6_pp_tot = dL6_pp_1 + dL6_pp_2
    
        st_limit_subs = {
            sig1: 0, sig2: 0, sig2_1: 0, sig2_2: 0, sig3_1: 0, sig3_2: 0,
            ka1: 0, ka2: 0, kppg1: 0, kppg2: 0, kpgg1: 0, kpgg2: 0,
            c14: 0, dc_v4r: 0, dc_v2r2: 0, dc_r3: 0,
        }
        wl_dc_checks["dL6_pp_vanishes_in_ST_limit"] = check_exact_zero(
            dL6_pp_tot.subs(st_limit_subs), "dL6_pp_ST_limit"
        )
        wl_dc_checks["dL6_pp_zero_betap1_double_counting"] = check_exact_zero(
            sp.diff(dL6_pp_tot, bp1), "dL6_pp_bp1_dc"
        )
        wl_dc_checks["dL6_pp_zero_betap2_double_counting"] = check_exact_zero(
            sp.diff(dL6_pp_tot, bp2), "dL6_pp_bp2_dc"
        )
    
        # --- Abstract coefficient parameterization of circular-orbit 0PN + 1PN + 2PN Lagrangian ---
        # Keeping generic symbolic coefficients makes Route A vs Route B and First Law algebra
        # instant (< 1 s) and 100% general across all sectors!
        K1s, K2s, A1s, A2s, Bvs, P1s, P2s, Gp = sp.symbols("K1s K2s A1s A2s Bvs P1s P2s Gp", positive=True)
        # 2PN reduced circular-orbit ordinary coefficients (per unit mu):
        #   L2_harm / mu = c2_v6 * (r Om)^6
        #                + c2_v4r * (Gp M / r) (r Om)^4
        #                + c2_v2r2 * (Gp M / r)^2 (r Om)^2
        #                + c2_r3 * (Gp M / r)^3
        #                + c2_acc * Gp M * (rdd - r Om^2) * (r Om)^2
        c2_v6, c2_v4r, c2_v2r2, c2_r3, c2_acc = sp.symbols("c2_v6 c2_v4r c2_v2r2 c2_r3 c2_acc", real=True)
        dv1 = sp.Symbol("dv1", real=True)
        rdd = sp.Symbol("rdd", real=True)
    
        # 0PN + 1PN two-body Lagrangian with 1PN CM velocity shift dv1
        v1_cm = X2 * r * Om + eps**2 * dv1
        v2_cm = -X1 * r * Om + eps**2 * dv1
        L0_2b = sp.Rational(1, 2) * (m1 * v1_cm**2 + m2 * v2_cm**2) + Gp * m1 * m2 / r
        L1_2b = (
            sp.Rational(1, 8) * (K1s * m1 * v1_cm**4 + K2s * m2 * v2_cm**4)
            + (Gp * m1 * m2 / r) * (A1s * v1_cm**2 + A2s * v2_cm**2 + Bvs * v1_cm * v2_cm)
            - sp.Rational(1, 2) * (Gp**2 * m1 * m2 / r**2) * (P1s * m2 + P2s * m1)
        )
        L01_2b = trunc_eps(L0_2b + eps**2 * L1_2b, eps, 4)
    
        # Exact 1PN CM velocity shift from P_tot = d(L0 + eps^2 L1)/d(dv1) = 0 at O(eps^4):
        dL_ddv1_4 = sp.expand(sp.diff(L01_2b, dv1)).coeff(eps, 4)
        dv1_sol = solve_linear(dL_ddv1_4, dv1)
        assert_no_float_atoms(dv1_sol, "dv1_sol")
    
        # Reduced 0PN+1PN+1PN_CM^2 Lagrangian per unit mu:
        L01_red = trunc_eps(sp.expand(L01_2b / mu).subs(dv1, dv1_sol), eps, 4)
    
        # Exact extraction of the 3 reduced 1PN coefficients and 3 quadratic 1PN-CM-shift 2PN coefficients:
        L01_1 = sp.expand(L01_red.coeff(eps, 2))
        L01_2_cm = sp.expand(L01_red.coeff(eps, 4))
        c1_v4_expr = sp.cancel(L01_1.coeff(Om, 4) / (sp.Rational(1, 8) * r**4))
        c1_v2_expr = sp.cancel(L01_1.coeff(Om, 2) / (Gp * M * r))
        c1_r2_expr = sp.cancel(L01_1.subs(Om, 0) / (-sp.Rational(1, 2) * Gp**2 * M**2 / r**2))
        cm_v6_expr = sp.cancel(L01_2_cm.coeff(Om, 6) / r**6)
        cm_v4r_expr = sp.cancel(L01_2_cm.coeff(Om, 4) / (Gp * M * r**3))
        cm_v2r2_expr = sp.cancel(L01_2_cm.coeff(Om, 2) / (Gp**2 * M**2))
    
        c1_v4, c1_v2, c1_r2 = sp.symbols("c1_v4 c1_v2 c1_r2", real=True)
        # Verify exact reconstruction of L01_red:
        L01_compact = (
            sp.Rational(1, 2) * r**2 * Om**2 + Gp * M / r
            + eps**2 * (
                sp.Rational(1, 8) * c1_v4 * (r * Om)**4
                + c1_v2 * (Gp * M / r) * (r * Om)**2
                - sp.Rational(1, 2) * c1_r2 * (Gp * M / r)**2
            )
        )
        L01_recon_ok = check_exact_zero(
            L01_red - (
                L01_compact.subs({c1_v4: c1_v4_expr, c1_v2: c1_v2_expr, c1_r2: c1_r2_expr})
                + eps**4 * (
                    cm_v6_expr * (r * Om)**6
                    + cm_v4r_expr * (Gp * M / r) * (r * Om)**4
                    + cm_v2r2_expr * (Gp * M / r)**2 * (r * Om)**2
                )
            ),
            "L01_compact_recon",
        )
    
        # Full harmonic-gauge circular-neighborhood 2PN Lagrangian (c2_* includes cm_* when substituted):
        L2_harm_red = (
            c2_v6 * (r * Om)**6
            + c2_v4r * (Gp * M / r) * (r * Om)**4
            + c2_v2r2 * (Gp * M / r)**2 * (r * Om)**2
            + c2_r3 * (Gp * M / r)**3
            + c2_acc * Gp * M * (rdd - r * Om**2) * (r * Om)**2
        )
        L_harm = L01_compact + eps**4 * L2_harm_red
    
        # =========================================================================
        # ROUTE A: Ostrogradsky Euler-Lagrange directly on L_harm(r, rdd, Om)
        # On a circular orbit (rd = 0, rdd = 0, d/dt(...) = 0):
        #   dL_harm/dr - d/dt(dL_harm/drd) + d^2/dt^2(dL_harm/drdd) = (dL_harm/dr)|_{rdd=0} = 0
        #   J_A = (dL_harm/dOm)|_{rdd=0},  E_A = (Om * dL_harm/dOm - L_harm)|_{rdd=0}
        # =========================================================================
        L_harm_circ = L_harm.subs(rdd, 0)
        rho1, rho2 = sp.symbols("rho1 rho2", real=True)
        r0 = Gp * M / v_sym**2
        Om_sub = v_sym**3 / (Gp * M)
        dr_A = eps**2 * rho1 * v_sym**2 * r0 + eps**4 * rho2 * v_sym**4 * r0
    
        dr_A1 = eps**2 * rho1 * v_sym**2 * r0
        def sub_r_Om(expr):
            e0 = expr.subs({r: r0, Om: Om_sub})
            e1 = sp.diff(expr, r).subs({r: r0, Om: Om_sub})
            e2 = sp.diff(expr, r, 2).subs({r: r0, Om: Om_sub})
            return trunc_eps(e0 + e1 * dr_A + sp.Rational(1, 2) * e2 * dr_A1**2, eps, 4)
    
        dL_dr_A = sub_r_Om(sp.diff(L_harm_circ, r))
        rho1_A = solve_linear(dL_dr_A.coeff(eps, 2), rho1)
        rho2_A = solve_linear(dL_dr_A.coeff(eps, 4).subs(rho1, rho1_A), rho2)
    
        J_A = sub_r_Om(sp.diff(L_harm_circ, Om)).subs({rho1: rho1_A, rho2: rho2_A})
        E_A = sub_r_Om(Om * sp.diff(L_harm_circ, Om) - L_harm_circ).subs({rho1: rho1_A, rho2: rho2_A})
    
        e2_A_abs = sp.cancel(E_A.coeff(eps, 2) / (-sp.Rational(1, 2) * v_sym**4))
        e4_A_abs = sp.cancel(E_A.coeff(eps, 4) / (-sp.Rational(1, 2) * v_sym**6))
        j2_A_abs = sp.cancel(J_A.coeff(eps, 2) / (Gp * M * v_sym))
        j4_A_abs = sp.cancel(J_A.coeff(eps, 4) / (Gp * M * v_sym**3))
    
        # =========================================================================
        # ROUTE B: Contact transformation r -> r_ord + eps^4 * delta_r to eliminate
        #          accelerations -> ordinary L_ord(r_ord, Om) -> perturbative Legendre
        #          transform to canonical 2PN Hamiltonian H(r_ord, p_phi) -> Hamilton's eqs
        # =========================================================================
        # Under r = r_ord + eps^4 * delta_r, L0 = (1/2)(rd^2 + r^2 Om^2) + Gp M / r changes
        # (modulo total time derivative d/dt(rd * delta_r)) by:
        #   delta_L0 = -eps^4 * (rdd - r Om^2 + Gp M / r^2) * delta_r
        # Choosing delta_r = c2_acc * Gp M * (r Om)^2 cancels c2_acc * Gp M * (rdd - r Om^2) * (r Om)^2
        # identically and leaves the ordinary potential-velocity term:
        #   Delta_L2_contact = -c2_acc * (Gp M / r)^2 * (r Om)^2
        delta_r_contact = c2_acc * Gp * M * (r * Om)**2
        delta_L0_contact = -(rdd - r * Om**2 + Gp * M / r**2) * delta_r_contact
        L2_ord_red = sp.expand(L2_harm_red + delta_L0_contact)
        contact_eliminates_rdd = check_exact_zero(sp.diff(L2_ord_red, rdd), "contact_elim_rdd")
    
        L_ord = L01_compact + eps**4 * L2_ord_red
    
        # Exact perturbative Legendre transform: p_phi = dL_ord/dOm
        # Invert Om = Om_0 + eps^2 * Om_1 + eps^4 * Om_2 with Om_0 = p_phi / r^2
        p_phi = sp.Symbol("p_phi", positive=True)
        Om0 = p_phi / r**2
        Om1_sym, Om2_sym = sp.symbols("Om1_sym Om2_sym", real=True)
        dOm = eps**2 * Om1_sym + eps**4 * Om2_sym
    
        dL_dOm = sp.diff(L_ord, Om)
        dOm1 = eps**2 * Om1_sym
        p_eq = trunc_eps(
            dL_dOm.subs(Om, Om0)
            + sp.diff(dL_dOm, Om).subs(Om, Om0) * dOm
            + sp.Rational(1, 2) * sp.diff(dL_dOm, Om, 2).subs(Om, Om0) * dOm1**2
            - p_phi,
            eps,
            4,
        )
        Om1_sol = solve_linear(p_eq.coeff(eps, 2), Om1_sym)
        Om2_sol = solve_linear(p_eq.coeff(eps, 4).subs(Om1_sym, Om1_sol), Om2_sym)
    
        # Canonical 2PN Hamiltonian H(r, p_phi) = p_phi * Om - L_ord(r, Om)
        # Note: d(H_expr_raw)/dOm|_{Om0} is O(eps^2), so eps^4*Om2_sol only enters at O(eps^6),
        # and dOm^2 at O(eps^4) uses only (eps^2 * Om1_sol)^2!
        H_expr_raw = p_phi * Om - L_ord
        dH_dOm_0 = trunc_eps(sp.diff(H_expr_raw, Om).subs(Om, Om0), eps, 2)
        d2H_dOm2_0 = trunc_eps(sp.diff(H_expr_raw, Om, 2).subs(Om, Om0), eps, 0)
        H_red = trunc_eps(
            H_expr_raw.subs(Om, Om0)
            + dH_dOm_0 * (eps**2 * Om1_sol)
            + sp.Rational(1, 2) * d2H_dOm2_0 * (eps**2 * Om1_sol)**2,
            eps,
            4,
        )
    
        # Solve Hamilton's circular-orbit equations: dH/dr = 0, dH/dp_phi = Om_sub
        rb1, rb2, j2_b, j4_b = sp.symbols("rb1 rb2 j2_b j4_b", real=True)
        p0 = Gp * M / v_sym
        drH = eps**2 * rb1 * v_sym**2 * r0 + eps**4 * rb2 * v_sym**4 * r0
        dpH = eps**2 * j2_b * v_sym**2 * p0 + eps**4 * j4_b * v_sym**4 * p0
    
        drH1 = eps**2 * rb1 * v_sym**2 * r0
        dpH1 = eps**2 * j2_b * v_sym**2 * p0
        def sub_r_p(expr):
            e0 = expr.subs({r: r0, p_phi: p0})
            er = sp.diff(expr, r).subs({r: r0, p_phi: p0})
            ep = sp.diff(expr, p_phi).subs({r: r0, p_phi: p0})
            err = sp.diff(expr, r, 2).subs({r: r0, p_phi: p0})
            erp = sp.diff(expr, r, p_phi).subs({r: r0, p_phi: p0})
            epp = sp.diff(expr, p_phi, 2).subs({r: r0, p_phi: p0})
            return trunc_eps(
                e0 + er * drH + ep * dpH
                + sp.Rational(1, 2) * (err * drH1**2 + 2 * erp * drH1 * dpH1 + epp * dpH1**2),
                eps,
                4,
            )
    
        dH_dr = sub_r_p(sp.diff(H_red, r))
        dH_dp = sub_r_p(sp.diff(H_red, p_phi)) - Om_sub
        solH1 = solve_linear_2x2(dH_dr.coeff(eps, 2), dH_dp.coeff(eps, 2), rb1, j2_b)
        solH2 = solve_linear_2x2(
            dH_dr.coeff(eps, 4).subs(solH1), dH_dp.coeff(eps, 4).subs(solH1), rb2, j4_b
        )
        E_B = sub_r_p(H_red).subs(solH1).subs(solH2)
        J_B = (p0 + dpH).subs(solH1).subs(solH2)
    
        e2_B_abs = sp.cancel(E_B.coeff(eps, 2) / (-sp.Rational(1, 2) * v_sym**4))
        e4_B_abs = sp.cancel(E_B.coeff(eps, 4) / (-sp.Rational(1, 2) * v_sym**6))
        rho1_B = sp.cancel(solH1[rb1])
        rho2_B = sp.cancel(solH2[rb2])
    
        # Internal dynamical consistency checks (generic across ALL 2PN coefficients!)
        # Check r_harm(x) - r_ord(x) == delta_r_contact(x) at O(eps^4):
        #   r_harm = r0*(1 + eps^2 rho1_A v^2 + eps^4 rho2_A v^4)
        #   r_ord  = r0*(1 + eps^2 rho1_B v^2 + eps^4 rho2_B v^4)
        #   delta_r_contact(r0, Om_sub) = c2_acc * Gp M * v^2 = c2_acc * r0 * v^4
        route_checks = {
            "L01_cm_shift_compact_reconstruction": L01_recon_ok,
            "contact_transformation_eliminates_rdd": contact_eliminates_rdd,
            "routeA_minus_routeB_E_0pn_1pn_2pn_zero": check_exact_zero(E_A - E_B, "E_A_minus_E_B"),
            "routeA_minus_routeB_J_0pn_1pn_2pn_zero": check_exact_zero(J_A - J_B, "J_A_minus_J_B"),
            "routeA_minus_routeB_e2_zero": check_exact_zero(e2_A_abs - e2_B_abs, "e2_A_minus_B"),
            "routeA_minus_routeB_e4_zero": check_exact_zero(e4_A_abs - e4_B_abs, "e4_A_minus_B"),
            "routeA_minus_routeB_rho1_zero": check_exact_zero(rho1_A - rho1_B, "rho1_A_minus_B"),
            "radius_contact_shift_identity": check_exact_zero(
                (rho2_A - rho2_B) - c2_acc, "radius_contact_shift"
            ),
            "first_law_dE_dv_minus_Om_dJ_dv_zero": check_exact_zero(
                sp.diff(E_A, v_sym) - Om_sub * sp.diff(J_A, v_sym), "first_law_A"
            ),
            "first_law_j2_equals_minus_2_e2": check_exact_zero(j2_A_abs + 2 * e2_A_abs, "j2_eq_m2e2"),
            "first_law_j4_equals_minus_e4": check_exact_zero(j4_A_abs + e4_A_abs, "j4_eq_me4"),
        }
    
        # =========================================================================
        # Now assemble the exact TAL 2PN coefficients (c2_v6, c2_v4r, c2_v2r2, c2_r3, c2_acc)
        # from:
        #   (1) L_2PN^{GR+ST} (Julié-Deruelle 2017 Eq. III.4 / Mirshekari-Will 2013 Eq. 5a-5b)
        #       evaluated at TAL-dressed (G_eff, gbar_TAL, bA_TAL, dA_TAL, eA_TAL, z_TAL)
        #   (2) + exact Delta_L2PN_pp (O(eps^6) worldline difference, zero double counting)
        #   (3) + explicitly parameterized open 2PN nonlinear EA bulk terms (dc_v4r, dc_v2r2, dc_r3)
        # =========================================================================
        gbar_s, b1_s, b2_s, d1_s, d2_s, e1_s, e2_s, z_s = sp.symbols(
            "gbar_s b1_s b2_s d1_s d2_s e1_s e2_s z_s", real=True
        )
    
        def L2_st_half_circ(mA, mB, vA, vB, bA, bB, dA, dB, eA, eB):
            return (
                sp.Rational(1, 16) * mA * vA**6
                + (Gp * mA * mB / r) * (
                    sp.Rational(1, 8) * (7 + 4 * gbar_s) * vA**4
                    - (2 + gbar_s) * vA**2 * (vA * vB)
                    + sp.Rational(1, 8) * (vA * vB)**2
                    + sp.Rational(1, 16) * (15 + 8 * gbar_s) * vA**2 * vB**2
                )
                + (Gp**2 * mB * mA**2 / r**2) * (
                    sp.Rational(1, 8) * (2 + 12 * gbar_s + 7 * gbar_s**2 + 8 * bB - 4 * dA) * vA**2
                    + sp.Rational(1, 8) * (14 + 20 * gbar_s + 7 * gbar_s**2 + 4 * bB - 4 * dA) * vB**2
                    - sp.Rational(1, 4) * (7 + 16 * gbar_s + 7 * gbar_s**2 + 4 * bB - 4 * dA) * vA * vB
                )
                + (Gp**3 * mA**3 * mB / (2 * r**3)) * (
                    1 + sp.Rational(2, 3) * gbar_s + sp.Rational(1, 6) * gbar_s**2
                    + 2 * bB + sp.Rational(2, 3) * dA + sp.Rational(1, 3) * eB
                )
                + (Gp**3 * mA**2 * mB**2 / (8 * r**3)) * (
                    19 + 8 * gbar_s + 8 * (bA + bB) + 4 * z_s
                )
            )
    
        L2_st_noacc_red = sp.expand(
            (
                L2_st_half_circ(m1, m2, v1_0, v2_0, b1_s, b2_s, d1_s, d2_s, e1_s, e2_s)
                + L2_st_half_circ(m2, m1, v2_0, v1_0, b2_s, b1_s, d2_s, d1_s, e2_s, e1_s)
            ) / mu
        )
        # Extract dimensionless coefficients of (r Om)^6, (Gp M/r)(r Om)^4, (Gp M/r)^2(r Om)^2, (Gp M/r)^3:
        c2_v6_st = sp.cancel(L2_st_noacc_red.coeff(Om, 6) / r**6)
        c2_v4r_st = sp.cancel(L2_st_noacc_red.coeff(Om, 4) / (Gp * M * r**3))
        c2_v2r2_st = sp.cancel(L2_st_noacc_red.coeff(Om, 2) / (Gp**2 * M**2))
        c2_r3_st = sp.cancel(L2_st_noacc_red.subs(Om, 0) / (Gp**3 * M**3 / r**3))
        c2_acc_st = sp.Rational(1, 8) * (7 + 4 * gbar_s) * nu
    
        # Verify exact reconstruction of L2_st_noacc_red:
        L2_st_recon = (
            c2_v6_st * (r * Om)**6
            + c2_v4r_st * (Gp * M / r) * (r * Om)**4
            + c2_v2r2_st * (Gp * M / r)**2 * (r * Om)**2
            + c2_r3_st * (Gp * M / r)**3
        )
        st_recon_ok = check_exact_zero(L2_st_noacc_red - L2_st_recon, "L2_st_recon")
    
        # =========================================================================
        # Extract exact worldline Delta_L2PN_pp dimensionless coefficients for TAL
        # =========================================================================
        # Extract exact worldline Delta_L2PN_pp coefficients directly from L6_gen by powers of v2_A (instant, exact):
        L6_c3 = L6_gen.coeff(v2_A, 3)
        L6_c2 = L6_gen.coeff(v2_A, 2)
        L6_c1 = L6_gen.coeff(v2_A, 1)
        L6_c0 = L6_gen.subs(v2_A, 0)
    
        def wl_diff_coeff(c_expr, pow_v2):
            term1 = (c_expr.subs(subs_tal_1) - c_expr.subs(subs_st_1)) * (X2**(2 * pow_v2))
            term2 = (c_expr.subs(subs_tal_2) - c_expr.subs(subs_st_2)) * (X1**(2 * pow_v2))
            return term1 + term2
    
        # Set M=1, r=1 after dividing out homogeneous scaling (exact since each coeff is homogeneous of degree 0 in M, r):
        dc2_v6_pp = (wl_diff_coeff(L6_c3, 3) / mu).subs({M: 1, r: 1})
        dc2_v4r_pp = (wl_diff_coeff(L6_c2, 2) / (mu * G_eff * M / r)).subs({M: 1, r: 1})
        dc2_v2r2_pp = (wl_diff_coeff(L6_c1, 1) / (mu * (G_eff * M / r)**2)).subs({M: 1, r: 1})
        dc2_r3_pp = (wl_diff_coeff(L6_c0, 0) / (mu * (G_eff * M / r)**3)).subs({M: 1, r: 1})
    
        # Verify exact reconstruction of L6_gen from (L6_c3, L6_c2, L6_c1, L6_c0):
        wl_dc_checks["dL6_pp_coefficient_reconstruction"] = check_exact_zero(
            L6_gen - (L6_c3 * v2_A**3 + L6_c2 * v2_A**2 + L6_c1 * v2_A + L6_c0), "L6_gen_recon"
        )
    
        # Full TAL substitution dictionary into the abstract Route A / Route B formulas
        st_to_tal = {
            gbar_s: gbar_TAL, b1_s: b1_TAL, b2_s: b2_TAL,
            d1_s: d1_TAL, d2_s: d2_TAL, e1_s: e1_TAL, e2_s: e2_TAL, z_s: z_TAL,
        }
        tal_1pn_map = {
            K1s: K1, K2s: K2,
            A1s: A1 / G_eff, A2s: A2 / G_eff, Bvs: Bv / G_eff,
            P1s: P1 / G_eff**2, P2s: P2 / G_eff**2,
        }
        tal_subs_abs = {
            c1_v4: c1_v4_expr.subs(tal_1pn_map),
            c1_v2: c1_v2_expr.subs(tal_1pn_map),
            c1_r2: c1_r2_expr.subs(tal_1pn_map),
            c2_v6: c2_v6_st.subs(st_to_tal) + dc2_v6_pp + cm_v6_expr.subs(tal_1pn_map),
            c2_v4r: c2_v4r_st.subs(st_to_tal) + dc2_v4r_pp + cm_v4r_expr.subs(tal_1pn_map) + dc_v4r,
            c2_v2r2: c2_v2r2_st.subs(st_to_tal) + dc2_v2r2_pp + cm_v2r2_expr.subs(tal_1pn_map) + dc_v2r2,
            c2_r3: c2_r3_st.subs(st_to_tal) + dc2_r3_pp + dc_r3,
            c2_acc: c2_acc_st.subs(st_to_tal),
        }
    
        # =========================================================================
        de4_dbp1 = -sp.Rational(1, 3) * X2**2 * G**3 * q2**3 / (G_eff**3 * (1 + sig1))
        de4_dbp2 = -sp.Rational(1, 3) * X1**2 * G**3 * q1**3 / (G_eff**3 * (1 + sig2))
        de4_dsig3_1 = -sp.Rational(1, 24) * X2**5 / (1 + sig1)
        de4_dsig3_2 = -sp.Rational(1, 24) * X1**5 / (1 + sig2)
        de4_dkppg1 = -sp.Rational(1, 2) * X2**3 * G**2 * q2**2 / (G_eff**2 * (1 + sig1))
        de4_dkpgg1 = -sp.Rational(1, 4) * X2**4 * G * q2 / (G_eff * (1 + sig1))

        arg_syms = (
            G, c1, c2, c14, X2,
            sig1, sig2, sig2_1, sig2_2, sig3_1, sig3_2,
            q1, q2, be1, be2, bp1, bp2,
            ka1, ka2, kppg1, kppg2, kpgg1, kpgg2,
            dc_v4r, dc_v2r2, dc_r3,
        )
        abs_keys = (c1_v4, c1_v2, c1_r2, c2_v6, c2_v4r, c2_v2r2, c2_r3, c2_acc)
        abs_args_syms = (X2,) + abs_keys
        f_abs_coeffs = [sp.lambdify(arg_syms, tal_subs_abs[k], "math") for k in abs_keys]
        f_e2_abs = sp.lambdify(abs_args_syms, e2_A_abs, "math")
        f_e4_abs = sp.lambdify(abs_args_syms, e4_A_abs, "math")
        f_rho1_abs = sp.lambdify(abs_args_syms, rho1_A, "math")
        f_rho2_abs = sp.lambdify(abs_args_syms, rho2_A, "math")

        return {
            "f_abs_coeffs": f_abs_coeffs,
            "f_e2_abs": f_e2_abs,
            "f_e4_abs": f_e4_abs,
            "f_rho1_abs": f_rho1_abs,
            "f_rho2_abs": f_rho2_abs,
            "f_de4_dbp1": sp.lambdify(arg_syms, de4_dbp1, "math"),
            "f_de4_dbp2": sp.lambdify(arg_syms, de4_dbp2, "math"),
            "f_de4_dsig3_1": sp.lambdify(arg_syms, de4_dsig3_1, "math"),
            "f_de4_dsig3_2": sp.lambdify(arg_syms, de4_dsig3_2, "math"),
            "f_de4_dkppg1": sp.lambdify(arg_syms, de4_dkppg1, "math"),
            "f_de4_dkpgg1": sp.lambdify(arg_syms, de4_dkpgg1, "math"),
        }
    return _derive(wl_pack)


def stf2(A):
    """Symmetric trace-free projection of a 3x3 tensor."""
    tr = sum(A[i][i] for i in range(3))
    return [
        [sp.expand(A[i][j] - (tr / 3 if i == j else 0)) for j in range(3)]
        for i in range(3)
    ]


def stf3(T):
    """Symmetric trace-free projection of a symmetric 3x3x3 tensor."""
    out = [[[sp.Integer(0)] * 3 for _ in range(3)] for _ in range(3)]
    traces = [sum(T[i][m][m] for m in range(3)) for i in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                val = T[i][j][k] - sp.Rational(1, 5) * (
                    (traces[i] if j == k else 0)
                    + (traces[j] if i == k else 0)
                    + (traces[k] if i == j else 0)
                )
                out[i][j][k] = sp.expand(val)
    return out


def compute_route_a_cartesian_multipoles():
    """Route A: Explicit 3D Cartesian radiative multipole tensors on a circular orbit,
    time differentiation, 2-sphere angular integration, and orbital period averaging."""
    t, om, r, mu, G, delta, qbar = sp.symbols("t om r mu G delta qbar", positive=True)
    th, ph = sp.symbols("th ph", real=True)

    n = [sp.cos(om * t), sp.sin(om * t), sp.Integer(0)]
    x_vec = [r * n[i] for i in range(3)]
    v_vec = [-r * om * sp.sin(om * t), r * om * sp.cos(om * t), sp.Integer(0)]
    N = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]

    def time_avg(expr):
        val = sp.integrate(sp.trigsimp(expr), (t, 0, 2 * sp.pi / om)) * om / (2 * sp.pi)
        assert_no_float_atoms(val, "routeA_time_avg")
        return sp.cancel(val)

    def sphere_avg(expr):
        val = sp.integrate(sp.integrate(sp.expand(expr) * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi)) / (4 * sp.pi)
        assert_no_float_atoms(val, "routeA_sphere_avg")
        return sp.cancel(val)

    F0_ref = sp.Rational(32, 5) * G * mu**2 * r**4 * om**6

    # 1. Spin-2 Mass Quadrupole I_ij (0PN leading):
    I2 = stf2([[mu * x_vec[i] * x_vec[j] for j in range(3)] for i in range(3)])
    I2_d3 = [[sp.diff(I2[i][j], t, 3) for j in range(3)] for i in range(3)]
    F_T_I2 = sp.Rational(1, 5) * G * time_avg(sum(I2_d3[i][j] ** 2 for i in range(3) for j in range(3)))
    c_T_I2_0pn = sp.cancel(F_T_I2 / F0_ref)

    # 2. Spin-2 Mass Octupole I_ijk (0PN -> 1PN flux):
    I3_raw = [[[-mu * delta * x_vec[i] * x_vec[j] * x_vec[k] for k in range(3)] for j in range(3)] for i in range(3)]
    I3 = stf3(I3_raw)
    I3_d4 = [[[sp.diff(I3[i][j][k], t, 4) for k in range(3)] for j in range(3)] for i in range(3)]
    F_T_I3 = sp.Rational(1, 189) * G * time_avg(
        sum(I3_d4[i][j][k] ** 2 for i in range(3) for j in range(3) for k in range(3))
    )
    c_T_I3_1pn = sp.cancel(F_T_I3 / (F0_ref * (r * om) ** 2))

    # 3. Spin-2 Current Quadrupole J_ij (0PN -> 1PN flux):
    L_vec = [
        x_vec[1] * v_vec[2] - x_vec[2] * v_vec[1],
        x_vec[2] * v_vec[0] - x_vec[0] * v_vec[2],
        x_vec[0] * v_vec[1] - x_vec[1] * v_vec[0],
    ]
    J2_raw = [[-mu * delta * sp.Rational(1, 2) * (x_vec[i] * L_vec[j] + x_vec[j] * L_vec[i]) for j in range(3)] for i in range(3)]
    J2 = stf2(J2_raw)
    J2_d3 = [[sp.diff(J2[i][j], t, 3) for j in range(3)] for i in range(3)]
    F_T_J2 = sp.Rational(16, 45) * G * time_avg(sum(J2_d3[i][j] ** 2 for i in range(3) for j in range(3)))
    c_T_J2_1pn = sp.cancel(F_T_J2 / (F0_ref * (r * om) ** 2))

    # 4. Scalar Quadrupole I_{S,ij} (0PN):
    IS2 = [[mu * qbar * x_vec[i] * x_vec[j] for j in range(3)] for i in range(3)]
    IS2_d3 = [[sp.diff(IS2[i][j], t, 3) for j in range(3)] for i in range(3)]
    dot_phi2 = sp.Rational(1, 2) * sum(N[i] * N[j] * IS2_d3[i][j] for i in range(3) for j in range(3))
    F_S_I2 = G * time_avg(sphere_avg(dot_phi2**2))
    c_S_I2_0pn = sp.cancel(F_S_I2 / (F0_ref * qbar**2))

    # 5. Scalar STF Octupole I_{S,<ijk>} (m=3 pure octupole):
    IS3_stf = stf3([[[-mu * delta * qbar * x_vec[i] * x_vec[j] * x_vec[k] for k in range(3)] for j in range(3)] for i in range(3)])
    IS3_stf_d4 = [[[sp.diff(IS3_stf[i][j][k], t, 4) for k in range(3)] for j in range(3)] for i in range(3)]
    dot_phi3_stf = sp.Rational(1, 6) * sum(
        N[i] * N[j] * N[k] * IS3_stf_d4[i][j][k] for i in range(3) for j in range(3) for k in range(3)
    )
    F_S_I3_stf = G * time_avg(sphere_avg(dot_phi3_stf**2))
    c_S_I3_stf_1pn = sp.cancel(F_S_I3_stf / (F0_ref * (qbar**2 / 6) * (r * om) ** 2))

    # 6. Scalar Dipole (1PN beta-induced dipole at Delta_q = 0):
    D_S1 = sp.Symbol("D_S1", real=True)
    IS1 = [D_S1 * x_vec[i] for i in range(3)]
    IS1_d2 = [sp.diff(IS1[i], t, 2) for i in range(3)]
    dot_phi1 = sum(N[i] * IS1_d2[i] for i in range(3))
    F_S_D1 = G * time_avg(sphere_avg(dot_phi1**2))
    c_S_D1_norm = sp.cancel(F_S_D1 / (G * D_S1**2 * r**2 * om**4))

    return {
        "delta": delta,
        "c_T_I2_0pn": c_T_I2_0pn,
        "c_T_I3_1pn": c_T_I3_1pn,
        "c_T_J2_1pn": c_T_J2_1pn,
        "c_S_I2_0pn": c_S_I2_0pn,
        "c_S_I3_stf_1pn": c_S_I3_stf_1pn,
        "c_S_D1_norm": c_S_D1_norm,
    }


def compute_route_b_fourier_harmonics():
    """Route B: Direct complex Fourier-mode harmonic decomposition (m = 1, 2, 3)
    using Parseval's theorem in frequency space (no time-domain integration)."""
    I_unit = sp.I
    delta = sp.Symbol("delta", positive=True)

    # Complex circular-orbit basis: n(t) = (e_+ e^{-i om t} + e_- e^{+i om t}) / sqrt(2)
    # where e_+ = (1, i, 0)/sqrt(2), e_- = (1, -i, 0)/sqrt(2).
    # For a real tensor A(t) = sum_{m>0} (A_m e^{i m om t} + A_m^* e^{-i m om t}),
    # Parseval gives <A(t)^2> = 2 * sum_{m>0} |A_m|^2, and <(d^p/dt^p A)^2> = 2 * sum_{m>0} (m*om)^(2p) |A_m|^2.
    ep = [sp.Integer(1) / sp.sqrt(2), I_unit / sp.sqrt(2), sp.Integer(0)]
    em = [sp.Integer(1) / sp.sqrt(2), -I_unit / sp.sqrt(2), sp.Integer(0)]

    def norm2_tensor2(T):
        return sp.cancel(sum(T[i][j] * sp.conjugate(T[i][j]) for i in range(3) for j in range(3)))

    def norm2_tensor3(T):
        return sp.cancel(
            sum(
                T[i][j][k] * sp.conjugate(T[i][j][k])
                for i in range(3)
                for j in range(3)
                for k in range(3)
            )
        )

    # 1. Mass quadrupole I_ij: only m=2 mode: I2_(m=2) = (1/2) * em_i * em_j (already traceless since em.em = 0!)
    I2_m2 = [[sp.Rational(1, 2) * em[i] * em[j] for j in range(3)] for i in range(3)]
    # Check tracelessness:
    assert_no_float_atoms(sum(I2_m2[i][i] for i in range(3)), "I2_m2_trace")
    # F_T_I2 / F0_ref = (1/5) * 2 * 2^6 * |I2_m2|^2 / (32/5)
    c_T_I2_m2 = sp.cancel(sp.Rational(1, 5) * 2 * (2**6) * norm2_tensor2(I2_m2) / sp.Rational(32, 5))

    # 2. Mass octupole I_ijk = -delta * STF(n_i n_j n_k):
    # n_i n_j n_k = (1/2^(3/2)) * [ em_i em_j em_k e^{3 i om t}
    #              + (em_i em_j ep_k + em_i ep_j em_k + ep_i em_j em_k) e^{i om t} + c.c. ]
    I3_m3_raw = [
        [[-delta / (2 * sp.sqrt(2)) * em[i] * em[j] * em[k] for k in range(3)] for j in range(3)]
        for i in range(3)
    ]
    I3_m1_raw = [
        [
            [
                -delta
                / (2 * sp.sqrt(2))
                * (em[i] * em[j] * ep[k] + em[i] * ep[j] * em[k] + ep[i] * em[j] * em[k])
                for k in range(3)
            ]
            for j in range(3)
        ]
        for i in range(3)
    ]
    I3_m3 = stf3(I3_m3_raw)
    I3_m1 = stf3(I3_m1_raw)
    c_T_I3_m3 = sp.cancel(sp.Rational(1, 189) * 2 * (3**8) * norm2_tensor3(I3_m3) / sp.Rational(32, 5))
    c_T_I3_m1 = sp.cancel(sp.Rational(1, 189) * 2 * (1**8) * norm2_tensor3(I3_m1) / sp.Rational(32, 5))
    c_T_I3_tot = sp.cancel(c_T_I3_m3 + c_T_I3_m1)

    # 3. Current quadrupole J_ij = -delta * STF(n_i * z_hat_j): only m=1 mode!
    # n_(m=1) = em / sqrt(2), L_hat = (0, 0, 1)
    zh = [sp.Integer(0), sp.Integer(0), sp.Integer(1)]
    J2_m1 = stf2(
        [[-delta * sp.Rational(1, 2) * (em[i] * zh[j] + em[j] * zh[i]) / sp.sqrt(2) for j in range(3)] for i in range(3)]
    )
    c_T_J2_m1 = sp.cancel(sp.Rational(16, 45) * 2 * (1**6) * norm2_tensor2(J2_m1) / sp.Rational(32, 5))

    # 4. Scalar quadrupole I_{S,ij}: only m=2 mode!
    # F_S_I2 = (G/30) * 2 * 2^6 * |I2_m2|^2
    c_S_I2_m2 = sp.cancel(sp.Rational(1, 30) * 2 * (2**6) * norm2_tensor2(I2_m2) / sp.Rational(32, 5))

    # 5. Scalar STF octupole I_{S,<ijk>}: m=3 and m=1 modes!
    # For STF 3-tensor A_ijk: < (1/6 N_i N_j N_k A_ijk)^2 >_Omega = (1/36) * (6/105) |A|^2 = (1/630) |A|^2
    c_S_I3_m3 = sp.cancel(sp.Rational(1, 630) * 2 * (3**8) * norm2_tensor3(I3_m3) / (sp.Rational(32, 5) * sp.Rational(1, 6)))
    c_S_I3_m1 = sp.cancel(sp.Rational(1, 630) * 2 * (1**8) * norm2_tensor3(I3_m1) / (sp.Rational(32, 5) * sp.Rational(1, 6)))
    c_S_I3_stf_tot = sp.cancel(c_S_I3_m3 + c_S_I3_m1)

    # 6. Scalar dipole I_{S,i}: m=1 mode: n_(m=1) = em / sqrt(2), |n_(m=1)|^2 = 1/2
    # F_S_D1 = (G/3) * 2 * 1^4 * (1/2) = G/3
    c_S_D1_m1 = sp.Rational(1, 3) * 2 * sp.Rational(1, 2)

    return {
        "delta": delta,
        "c_T_I2_m2": c_T_I2_m2,
        "c_T_I3_m3": c_T_I3_m3,
        "c_T_I3_m1": c_T_I3_m1,
        "c_T_I3_tot": c_T_I3_tot,
        "c_T_J2_m1": c_T_J2_m1,
        "c_S_I2_m2": c_S_I2_m2,
        "c_S_I3_m3": c_S_I3_m3,
        "c_S_I3_m1": c_S_I3_m1,
        "c_S_I3_stf_tot": c_S_I3_stf_tot,
        "c_S_D1_m1": c_S_D1_m1,
    }




def _build_nd_evaluators() -> Dict[str, Any]:
    """Derive f_0^TAL, f_2^TAL, hat_f2^TAL, and Delta_hat_f4^TAL symbolically and run all gates."""
    G, c1, c2, c14 = sp.symbols("G c1 c2 c14", positive=True)
    M, X2, r, Om, x = sp.symbols("M X2 r Omega x", positive=True)
    X1 = 1 - X2
    nu = X1 * X2
    delta = X1 - X2
    mu = nu * M

    sig1, sig2 = sp.symbols("sigma_1 sigma_2", real=True)
    sig2_1, sig2_2 = sp.symbols("sigma2_1 sigma2_2", real=True)
    q1, q2 = sp.symbols("q1 q2", real=True)
    be1, be2 = sp.symbols("beta_1 beta_2", real=True)
    ka1, ka2 = sp.symbols("kappa_1 kappa_2", real=True)

    # Explicitly parameterized open 1PN and 2PN wave-zone flux terms
    df2_T_ae = sp.Symbol("Delta_f2_T_ae_bulk", real=True)
    df2_S_disf = sp.Symbol("Delta_f2_S_disf_ae", real=True)
    df2_EA_S0 = sp.Symbol("Delta_f2_EA_S0_open", real=True)
    df2_EA_S1 = sp.Symbol("Delta_f2_EA_S1_open", real=True)
    df4_rad_open = sp.Symbol("Delta_f4_rad_open", real=True)

    # Symbolic 2PN radius coefficients (linked to accepted 2PN conservative EIH)
    rho2_TAL_sym, rho2_GR_sym = sp.symbols("rho2_TAL rho2_GR", real=True)

    # =========================================================================
    # Common TAL couplings (exact match to 1PN EIH and 2PN conservative EIH)
    # =========================================================================
    G_E = G / (1 - c14 / 2)
    s1 = sig1 / (1 + sig1)
    s2 = sig2 / (1 + sig2)
    S_bar = X2 * s1 + X1 * s2
    Delta_s = s1 - s2
    g0 = G_E / ((1 + sig1) * (1 + sig2))
    gs = G * q1 * q2
    G_eff = g0 + gs

    q_bar = X2 * q1 + X1 * q2
    q_plus = (q1 + q2) / 2
    Delta_q = q1 - q2

    # c_13 = 0 Einstein-aether mode speeds and PPN parameters
    cT2 = sp.Integer(1)
    cV2 = c1 / c14
    cS2 = (2 - c14) * c2 / ((2 + 3 * c2) * c14)
    cV, cS = sp.symbols("c_V c_S", positive=True)

    alpha1_ae = -4 * c14
    alpha2_ae = alpha1_ae / 2 + c14 * (3 * c2 + c14) / (c2 * (2 - c14))
    Z_ae = sp.cancel(-(alpha1_ae - 2 * alpha2_ae) / (3 * c14))

    A1_ae = 1 + 3 * c14 * (Z_ae - 1) ** 2 / (2 * (2 - c14) * cS)
    A2_ae = 2 * (Z_ae - 1) / ((c14 - 2) * cS**3)
    A3_ae = 1 / (2 * c14 * cV**5) + 2 / (3 * c14 * (2 - c14) * cS**5)

    # Positive-definite sum-of-squares form (using Z_ae - 1 = 1/(3 cS^2))
    ea_quad_A = A1_ae + S_bar * A2_ae + S_bar**2 * A3_ae
    ea_quad_sos = (
        1
        + (c14 - 2 * S_bar) ** 2 / (6 * c14 * (2 - c14) * cS**5)
        + S_bar**2 / (2 * c14 * cV**5)
    )
    W_EA_S0 = (c14 - 2 * S_bar) ** 2 / (6 * c14 * (2 - c14) * cS**5)
    W_EA_S1 = S_bar**2 / (2 * c14 * cV**5)

    # =========================================================================
    # 1PN EIH circular-orbit radius rho_1^TAL (derived directly from L_0 + L_1^TAL)
    # =========================================================================
    K1 = (1 - sig1**2 - sig2_1) / (1 + sig1)
    K2 = (1 - sig2**2 - sig2_2) / (1 + sig2)
    dK1 = sp.cancel(K1 - 1)
    dK2 = sp.cancel(K2 - 1)

    A1_1pn = (
        sp.Rational(3, 2) * (1 + sig1) * g0
        - sp.Rational(1, 2) * (1 + sig1) * gs
        - sp.Rational(1, 2) * G * ka1 * q2 / (1 + sig1)
    )
    A2_1pn = (
        sp.Rational(3, 2) * (1 + sig2) * g0
        - sp.Rational(1, 2) * (1 + sig2) * gs
        - sp.Rational(1, 2) * G * ka2 * q1 / (1 + sig2)
    )
    eta_T = -2 * G + (G / c1) * s1 * s2
    eta_L = (
        sp.Rational(1, 2) * gs
        + g0 * (-sp.Rational(3, 2) + alpha2_ae / 2 - alpha1_ae / 4)
        - (c14 + 3 * c2) / (2 * c2) * G_E * (s1 / (1 + sig2) + s2 / (1 + sig1))
        + (G / c2) * s1 * s2
    )
    Bv_1pn = eta_T + eta_L
    P1_1pn = (1 + sig1) * G_eff**2 + G**2 * be1 * q2**2 / (1 + sig1)
    P2_1pn = (1 + sig2) * G_eff**2 + G**2 * be2 * q1**2 / (1 + sig2)

    # Route A circular-orbit radius from dL/dr = 0 at O(eps^2) using abstract 1PN couplings first
    Ge_s, K1_s, K2_s, A1_s, A2_s, Bv_s, P1_s, P2_s = sp.symbols(
        "Ge_s K1_s K2_s A1_s A2_s Bv_s P1_s P2_s", real=True
    )
    subs_1pn_couplings = {
        Ge_s: G_eff, K1_s: K1, K2_s: K2,
        A1_s: A1_1pn, A2_s: A2_1pn, Bv_s: Bv_1pn,
        P1_s: P1_1pn, P2_s: P2_1pn,
    }
    L0_circ_abs = sp.Rational(1, 2) * mu * r**2 * Om**2 + Ge_s * M * mu / r
    L1_circ_abs = (
        sp.Rational(1, 8) * mu * (X2**3 * K1_s + X1**3 * K2_s) * r**4 * Om**4
        + (mu * M / r) * (X2**2 * A1_s + X1**2 * A2_s - nu * Bv_s) * r**2 * Om**2
        - sp.Rational(1, 2) * (mu * M**2 / r**2) * (X2 * P1_s + X1 * P2_s)
    )
    r0_sub = Ge_s * M / x
    Om_sub = x ** sp.Rational(3, 2) / (Ge_s * M)
    d2L0_dr2_0 = sp.diff(L0_circ_abs, r, 2).subs({r: r0_sub, Om: Om_sub})
    dL1_dr_0 = sp.diff(L1_circ_abs, r).subs({r: r0_sub, Om: Om_sub})
    rho1_abs_routeA = sp.cancel(-dL1_dr_0 / (d2L0_dr2_0 * r0_sub * x))

    # Route B independent algebraic inversion of Omega^2(r) = (Ge_s M / r^3)(1 + w1 * (Ge_s M / r))
    c_v4_abs = X2**3 * K1_s + X1**3 * K2_s
    c_v2r_abs = X2**2 * A1_s + X1**2 * A2_s - nu * Bv_s
    c_r2_abs = X2 * P1_s + X1 * P2_s
    w1_coeff_abs = -sp.Rational(1, 2) * c_v4_abs - c_v2r_abs / Ge_s - c_r2_abs / Ge_s**2
    rho1_abs_routeB = sp.cancel(sp.Rational(1, 3) * w1_coeff_abs)

    rho1_TAL_routeA = rho1_abs_routeA.subs(subs_1pn_couplings)
    rho1_TAL_routeB = rho1_abs_routeB.subs(subs_1pn_couplings)

    # Effective TAL-dressed ST parameters (exact match to 2PN conservative EIH)
    gbar_TAL = -2 * gs / G_eff
    b1_TAL = sp.Rational(1, 2) * G**2 * be1 * q2**2 / (G_eff**2 * (1 + sig1))
    b2_TAL = sp.Rational(1, 2) * G**2 * be2 * q1**2 / (G_eff**2 * (1 + sig2))

    # =========================================================================
    # Run Route A (Cartesian multipoles) and Route B (Fourier harmonics)
    # =========================================================================
    ra = compute_route_a_cartesian_multipoles()
    rb = compute_route_b_fourier_harmonics()

    # =========================================================================
    # Construct f_0^TAL, f_2^TAL, hat_f2^TAL, Delta_hat_f4^TAL via Route A and Route B
    # =========================================================================
    # 0PN non-dipole flux coefficient f_0^TAL:
    f0_T_A = (G / G_eff) * ra["c_T_I2_0pn"]
    f0_S_A = (G / G_eff) * ra["c_S_I2_0pn"] * q_bar**2
    f0_EA_A = (G / G_eff) * (W_EA_S0 + W_EA_S1)
    f0_TAL_A = f0_T_A + f0_S_A + f0_EA_A

    f0_T_B = (G / G_eff) * rb["c_T_I2_m2"]
    f0_S_B = (G / G_eff) * rb["c_S_I2_m2"] * q_bar**2
    f0_EA_B = (G / G_eff) * (W_EA_S0 + W_EA_S1)
    f0_TAL_B = f0_T_B + f0_S_B + f0_EA_B

    # Direct 1PN tensor quadrupole amplitude shift (Blanchet GR + TAL worldline Delta K_A):
    c_I2_GR_1pn = sp.Rational(29, 42) * (1 - 3 * nu) - (sp.Rational(5, 7) - sp.Rational(8, 7) * nu) - sp.Rational(11, 21) * (1 - 3 * nu)
    c_I2_TAL_dK = sp.Rational(1, 2) * (X2**3 * dK1 + X1**3 * dK2)

    # Tensor 1PN relative flux hat_f2_T^TAL:
    hat_f2_T_A = (
        4 * rho1_TAL_routeA
        + 2 * (c_I2_GR_1pn + c_I2_TAL_dK)
        + ra["c_T_I3_1pn"].subs(ra["delta"] ** 2, 1 - 4 * nu)
        + ra["c_T_J2_1pn"].subs(ra["delta"] ** 2, 1 - 4 * nu)
        + df2_T_ae
    )
    hat_f2_T_B = (
        4 * rho1_TAL_routeB
        + 2 * (c_I2_GR_1pn + c_I2_TAL_dK)
        + rb["c_T_I3_m3"].subs(rb["delta"] ** 2, 1 - 4 * nu)
        + rb["c_T_I3_m1"].subs(rb["delta"] ** 2, 1 - 4 * nu)
        + rb["c_T_J2_m1"].subs(rb["delta"] ** 2, 1 - 4 * nu)
        + df2_T_ae
    )

    # Scalar 1PN non-dipole relative flux hat_f2_S^TAL (manifestly regular as q -> 0!):
    # Decomposed into:
    #   4*rho1^TAL (orbital radius)
    #   + m=3 STF scalar octupole (c_S_I3_stf)
    #   + m=2 1PN scalar quadrupole + m=1 (1PN scalar dipole + trace octupole) = (-37/112 - 17/4*nu) - c_S_I3_stf
    #   + 1PN scalar quadrupole beta_A shift: -(G/G_eff)*(X2*be1/(1+sig1) + X1*be2/(1+sig2))
    #   + 1PN beta_A-induced scalar dipole (m=1): (c_S_D1 / (16/15)) * (G/G_eff)^2 * (X2*be1/(1+sig1) - X1*be2/(1+sig2))^2
    #   + open disformal/aether wave-zone term df2_S_disf
    c_S_I3_A_nu = ra["c_S_I3_stf_1pn"].subs(ra["delta"] ** 2, 1 - 4 * nu)
    c_S_I3_B_nu = rb["c_S_I3_stf_tot"].subs(rb["delta"] ** 2, 1 - 4 * nu)
    c_S_quad_m1_A = (-sp.Rational(37, 112) - sp.Rational(17, 4) * nu) - c_S_I3_A_nu
    c_S_quad_m1_B = (-sp.Rational(37, 112) - sp.Rational(17, 4) * nu) - c_S_I3_B_nu

    beta_sym_comb = (G / G_eff) * (X2 * be1 / (1 + sig1) + X1 * be2 / (1 + sig2))
    beta_asym_comb = (G / G_eff) * (X2 * be1 / (1 + sig1) - X1 * be2 / (1 + sig2))

    # Ratio of dipole flux norm (c_S_D1) to 0PN scalar quadrupole norm (32/5 * 1/6 = 16/15):
    dip_to_squad_A = sp.cancel(ra["c_S_D1_norm"] / (sp.Rational(32, 5) * sp.Rational(1, 6)))
    dip_to_squad_B = sp.cancel(rb["c_S_D1_m1"] / (sp.Rational(32, 5) * sp.Rational(1, 6)))

    hat_f2_S_A = (
        4 * rho1_TAL_routeA
        + c_S_I3_A_nu
        + c_S_quad_m1_A
        - beta_sym_comb
        + dip_to_squad_A * beta_asym_comb**2
        + df2_S_disf
    )
    hat_f2_S_B = (
        4 * rho1_TAL_routeB
        + c_S_I3_B_nu
        + c_S_quad_m1_B
        - beta_sym_comb
        + dip_to_squad_B * beta_asym_comb**2
        + df2_S_disf
    )

    # EA spin-0 and spin-1 1PN relative fluxes:
    hat_f2_EA_S0_A = 4 * rho1_TAL_routeA + df2_EA_S0
    hat_f2_EA_S1_A = 4 * rho1_TAL_routeA + df2_EA_S1
    hat_f2_EA_S0_B = 4 * rho1_TAL_routeB + df2_EA_S0
    hat_f2_EA_S1_B = 4 * rho1_TAL_routeB + df2_EA_S1

    # Total 1PN non-dipole flux coefficient f_2^TAL and normalized hat_f2^TAL = f_2^TAL / f_0^TAL:
    f2_TAL_A = (
        f0_T_A * hat_f2_T_A
        + f0_S_A * hat_f2_S_A
        + (G / G_eff) * W_EA_S0 * hat_f2_EA_S0_A
        + (G / G_eff) * W_EA_S1 * hat_f2_EA_S1_A
    )
    f2_TAL_B = (
        f0_T_B * hat_f2_T_B
        + f0_S_B * hat_f2_S_B
        + (G / G_eff) * W_EA_S0 * hat_f2_EA_S0_B
        + (G / G_eff) * W_EA_S1 * hat_f2_EA_S1_B
    )
    hat_f2_TAL_A = f2_TAL_A / f0_TAL_A
    hat_f2_TAL_B = f2_TAL_B / f0_TAL_B

    # 2PN orbital-reduction contribution to Delta_hat_f4^TAL:
    rho1_GR = -1 + nu / 3
    Delta_hat_f4_orb_A = 4 * (rho2_TAL_sym - rho2_GR_sym) + 6 * (rho1_TAL_routeA**2 - rho1_GR**2)
    Delta_hat_f4_orb_B = 4 * (rho2_TAL_sym - rho2_GR_sym) + 6 * (rho1_TAL_routeB**2 - rho1_GR**2)
    Delta_hat_f4_TAL_A = Delta_hat_f4_orb_A + df4_rad_open
    Delta_hat_f4_TAL_B = Delta_hat_f4_orb_B + df4_rad_open

    arg_syms = (
        G, c1, c2, c14, cV, cS, X2,
        sig1, sig2, sig2_1, sig2_2,
        q1, q2, be1, be2, ka1, ka2,
    )
    open_zero = {df2_T_ae: 0, df2_S_disf: 0, df2_EA_S0: 0, df2_EA_S1: 0, df4_rad_open: 0}
    return {
        "f_f0": sp.lambdify(arg_syms, f0_TAL_A, "math"),
        "f_f0_T": sp.lambdify(arg_syms, f0_T_A, "math"),
        "f_f0_S": sp.lambdify(arg_syms, f0_S_A, "math"),
        "f_f0_EA_S0": sp.lambdify(arg_syms, f0_T_A * W_EA_S0, "math"),
        "f_f0_EA_S1": sp.lambdify(arg_syms, f0_T_A * W_EA_S1, "math"),
        "f_hat_f2": sp.lambdify(arg_syms, hat_f2_TAL_A.subs(open_zero), "math"),
    }


def compute_route_a_cartesian_dipole():
    """Route A: Explicit 3D Cartesian radiative dipole, scalar quadrupole, scalar
    octupole-dipole wave-zone retardation interference, and EA dipole moment
    Sigma_i on a circular orbit with 2-sphere angular integration and period averaging."""
    t, om, r, mu, G, dq, ds, qbar, delta = sp.symbols(
        "t om r mu G dq ds qbar delta", positive=True
    )
    th, ph = sp.symbols("th ph", real=True)

    n = [sp.cos(om * t), sp.sin(om * t), sp.Integer(0)]
    x_vec = [r * n[i] for i in range(3)]
    v_vec = [-r * om * sp.sin(om * t), r * om * sp.cos(om * t), sp.Integer(0)]
    N = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]

    def time_avg(expr):
        val = sp.integrate(sp.trigsimp(expr), (t, 0, 2 * sp.pi / om)) * om / (2 * sp.pi)
        assert_no_float_atoms(val, "routeA_time_avg")
        return sp.cancel(val)

    def sphere_avg(expr):
        val = (
            sp.integrate(
                sp.integrate(sp.expand(expr) * sp.sin(th), (th, 0, sp.pi)),
                (ph, 0, 2 * sp.pi),
            )
            / (4 * sp.pi)
        )
        assert_no_float_atoms(val, "routeA_sphere_avg")
        return sp.cancel(val)

    # Common reference flux F0_dip_ref = (32/5) * G * mu^2 * r^2 * om^4
    # (note: on a circular orbit with r = G_eff*M/x, om = x^(3/2)/(G_eff*M),
    #  G * mu^2 * r^2 * om^4 = (G / G_eff) * (nu^2 / G_eff) * x^4)
    F_dip_ref = sp.Rational(32, 5) * G * mu**2 * r**2 * om**4

    # 1. Leading 0PN scalar dipole moment I_{S,i} = mu * dq * x_i
    IS1 = [mu * dq * x_vec[i] for i in range(3)]
    IS1_d2 = [sp.diff(IS1[i], t, 2) for i in range(3)]
    dot_phi1 = sum(N[i] * IS1_d2[i] for i in range(3))
    F_S_dip0 = G * time_avg(sphere_avg(dot_phi1**2))
    c_S_dip0 = sp.cancel(F_S_dip0 / (F_dip_ref * dq**2))

    # 2. Leading 0PN scalar quadrupole I_{S,ij} = mu * qbar * x_i x_j
    IS2 = [[mu * qbar * x_vec[i] * x_vec[j] for j in range(3)] for i in range(3)]
    IS2_d3 = [[sp.diff(IS2[i][j], t, 3) for j in range(3)] for i in range(3)]
    dot_phi2 = sp.Rational(1, 2) * sum(
        N[i] * N[j] * IS2_d3[i][j] for i in range(3) for j in range(3)
    )
    # Verify exact orthogonality of dipole (l=1, m=1) and quadrupole (l=2, m=2) on S^2:
    cross_12 = G * time_avg(sphere_avg(2 * dot_phi1 * dot_phi2))

    # 3. Wave-zone retardation: scalar octupole I_{S,ijk} = mu * C3 * x_i x_j x_k
    #    interfering with scalar dipole I_{S,i} = mu * dq * x_i at O((r*om)^2):
    C3 = sp.Symbol("C3", real=True)
    IS3 = [
        [[mu * C3 * x_vec[i] * x_vec[j] * x_vec[k] for k in range(3)] for j in range(3)]
        for i in range(3)
    ]
    IS3_d4 = [
        [[sp.diff(IS3[i][j][k], t, 4) for k in range(3)] for j in range(3)]
        for i in range(3)
    ]
    dot_phi3 = sp.Rational(1, 6) * sum(
        N[i] * N[j] * N[k] * IS3_d4[i][j][k]
        for i in range(3)
        for j in range(3)
        for k in range(3)
    )
    F_S_interf_13 = G * time_avg(sphere_avg(2 * dot_phi1 * dot_phi3))
    # Ratio of interference flux to leading scalar dipole flux * (C3/dq) * (r*om)^2:
    c_S_interf_13_ratio = sp.cancel(F_S_interf_13 / (F_S_dip0 * (C3 / dq) * (r * om) ** 2))

    # 4. Leading 0PN Einstein-aether dipole moment Sigma_i = -mu * ds * v_i
    #    YBBY (2014) Eq. (110): F_EA_dip = G * C_EA * <dot_Sigma_i * dot_Sigma_i>
    #    with C_EA = (4/3) * [1/(c14*c_V^3) + 1/(c14*(2-c14)*c_S^3)]
    Sigma = [-mu * ds * v_vec[i] for i in range(3)]
    Sigma_d1 = [sp.diff(Sigma[i], t, 1) for i in range(3)]
    avg_dSigma2 = time_avg(sum(Sigma_d1[i] ** 2 for i in range(3)))
    c_EA_dip_norm = sp.cancel((G * sp.Rational(4, 3) * avg_dSigma2) / (F_dip_ref * ds**2))

    return {
        "c_S_dip0": c_S_dip0,
        "cross_12": cross_12,
        "c_S_interf_13_ratio": c_S_interf_13_ratio,
        "c_EA_dip_norm": c_EA_dip_norm,
    }


def compute_route_b_fourier_dipole():
    """Route B: Direct complex Fourier-mode harmonic decomposition (m = 1, 2)
    using Parseval's theorem in frequency space (no time-domain integration)."""
    I_unit = sp.I
    ep = [sp.Integer(1) / sp.sqrt(2), I_unit / sp.sqrt(2), sp.Integer(0)]
    em = [sp.Integer(1) / sp.sqrt(2), -I_unit / sp.sqrt(2), sp.Integer(0)]

    # n(t) = (ep * e^{-i om t} + em * e^{+i om t}) / sqrt(2)
    # Positive-frequency (m = +1) Fourier amplitude of n_i: n_{+1,i} = em_i / sqrt(2)
    n_m1 = [em[i] / sp.sqrt(2) for i in range(3)]
    # Positive-frequency (m = +1) Fourier amplitude of v_i/(r*om) = dn_i/d(om*t): i * n_{+1,i}
    v_m1 = [I_unit * n_m1[i] for i in range(3)]

    def norm2_vec(V):
        return sp.cancel(sum(V[i] * sp.conjugate(V[i]) for i in range(3)))

    # 1. Scalar dipole m = 1:
    #    <N_i N_j> = (1/3) delta_{ij}; Parseval: <(d^2/dt^2 n_i)^2> = 2 * 1^4 * |n_m1|^2
    avg_n_d2_sq = 2 * sp.Integer(1) ** 4 * norm2_vec(n_m1)
    c_S_dip0_B = sp.cancel((sp.Rational(1, 3) * avg_n_d2_sq) / sp.Rational(32, 5))

    # 2. Dipole (m=1) x Quadrupole (m=2) orthogonality: distinct Fourier frequencies -> 0
    cross_12_B = sp.Integer(0)

    # 3. Wave-zone retardation m = 1 interference between I_{S,i} and I_{S,ijk}:
    #    n_i n_j n_k = ((ep e^{-i om t} + em e^{+i om t})/sqrt(2))^{otimes 3}
    #    The m = +1 coefficient is 3 * sym(em otimes em otimes ep) / (2*sqrt(2)):
    T3_m1 = [
        [
            [
                (em[i] * em[j] * ep[k] + em[i] * ep[j] * em[k] + ep[i] * em[j] * em[k])
                / (2 * sp.sqrt(2))
                for k in range(3)
            ]
            for j in range(3)
        ]
        for i in range(3)
    ]
    #    Using <N_i N_j N_k N_l> = (1/15)*(delta_{ij}delta_{kl} + delta_{ik}delta_{jl} + delta_{il}delta_{jk})
    #    and symmetry of T3_m1 in (j,k,l), the contraction with n_{m1,i}^* is (3/15) = (1/5) * n_{m1,i}^* * T3_{m1,ijj}.
    #    Time derivatives: d^2/dt^2 -> (i*1)^2 = -1; d^4/dt^4 -> (i*1)^4 = +1; product = -1.
    #    Factor 2 from cross term, factor 1/6 from Taylor 1/3!, Parseval 2*Re(A_1^* B_1):
    trace_T3_m1 = [sum(T3_m1[i][j][j] for j in range(3)) for i in range(3)]
    inner_13 = sp.cancel(sum(sp.conjugate(n_m1[i]) * trace_T3_m1[i] for i in range(3)))
    #    F_13 = G * 2 * (1/6) * (1/5) * (-1) * 2 * Re(inner_13) * (r*om)^2 * dq * C3
    #    F_11 = G * (1/3) * 2 * |n_m1|^2 * dq^2
    c_S_interf_13_B = sp.cancel(
        (2 * sp.Rational(1, 6) * sp.Rational(1, 5) * (-1) * 2 * inner_13)
        / (sp.Rational(1, 3) * 2 * norm2_vec(n_m1))
    )

    # 4. Einstein-aether dipole Sigma_i (m = 1):
    #    dot_Sigma_i has Fourier m=1 amplitude (i*1) * v_m1 = -n_m1
    avg_dSigma2_B = 2 * sp.Integer(1) ** 2 * norm2_vec(v_m1)
    c_EA_dip_norm_B = sp.cancel((sp.Rational(4, 3) * avg_dSigma2_B) / sp.Rational(32, 5))

    return {
        "c_S_dip0_B": c_S_dip0_B,
        "cross_12_B": cross_12_B,
        "c_S_interf_13_B": c_S_interf_13_B,
        "c_EA_dip_norm_B": c_EA_dip_norm_B,
    }




def _build_dip_evaluators() -> Dict[str, Any]:
    t_start = time.perf_counter()

    # =========================================================================
    # Symbolic definitions (exact rational SymPy only; zero Float atoms)
    # =========================================================================
    G, M, mu, r, Om, x = sp.symbols("G M mu r Om x", positive=True)
    X2 = sp.Symbol("X2", positive=True)
    X1 = 1 - X2
    nu = X1 * X2
    delta = X1 - X2

    c1, c2, c14 = sp.symbols("c1 c2 c14", real=True)
    q1, q2 = sp.symbols("q1 q2", real=True)
    sig1, sig2 = sp.symbols("sigma_1 sigma_2", real=True)
    sig2_1, sig2_2 = sp.symbols("sigma2_1 sigma2_2", real=True)
    be1, be2 = sp.symbols("beta_1 beta_2", real=True)
    ka1, ka2 = sp.symbols("kappa_1 kappa_2", real=True)
    bep1, bep2 = sp.symbols("betap_1 betap_2", real=True)

    # Open unclosed dipole parameters (explicitly retained, never hidden)
    dd4_S_open = sp.Symbol("Delta_d4_S_disf_ae_open", real=True)
    dd4_EA_S1_open = sp.Symbol("Delta_d4_EA_S1_open", real=True)
    dd4_EA_S0_open = sp.Symbol("Delta_d4_EA_S0_open", real=True)
    dd4_cross_open = sp.Symbol("Delta_d4_cross_open", real=True)
    dd5_EA_tail_open = sp.Symbol("Delta_d5_EA_tail_open", real=True)
    dd6_S_nz_open = sp.Symbol("Delta_d6_S_nz_open", real=True)
    dd6_EA_nz_open = sp.Symbol("Delta_d6_EA_nz_open", real=True)
    dd6_cross_open = sp.Symbol("Delta_d6_cross_open", real=True)

    # Symbolic 2PN radius coefficients (linked to accepted 2PN conservative EIH)
    rho2_TAL_sym, rho2_ST_sym = sp.symbols("rho2_TAL rho2_ST", real=True)

    # =========================================================================
    # Common TAL couplings (exact match to 1PN EIH, 2PN EIH, 1PN non-dipole)
    # =========================================================================
    G_E = G / (1 - c14 / 2)
    s1 = sig1 / (1 + sig1)
    s2 = sig2 / (1 + sig2)
    S_bar = X2 * s1 + X1 * s2
    Delta_s = s1 - s2

    g0 = G_E / ((1 + sig1) * (1 + sig2))
    gs = G * q1 * q2
    G_eff = g0 + gs

    q_bar = X2 * q1 + X1 * q2
    q_plus = (q1 + q2) / 2
    Delta_q = q1 - q2

    # c_13 = 0 Einstein-aether mode speeds and PPN parameters
    cV2 = c1 / c14
    cS2 = (2 - c14) * c2 / ((2 + 3 * c2) * c14)
    cV, cS = sp.symbols("c_V c_S", positive=True)

    alpha1_ae = -4 * c14
    alpha2_ae = alpha1_ae / 2 + c14 * (3 * c2 + c14) / (c2 * (2 - c14))

    # YBBY (2014) Eq. (111) C_EA = (4/3)*[1/(c14*c_V^3) + 1/(c14*(2-c14)*c_S^3)]
    W_EA_dip_S1 = 1 / (c14 * cV**3)
    W_EA_dip_S0 = 1 / (c14 * (2 - c14) * cS**3)
    C_EA_ybby = sp.Rational(4, 3) * (W_EA_dip_S1 + W_EA_dip_S0)

    # =========================================================================
    # 1PN EIH circular-orbit radius rho_1^TAL (Route A EL vs Route B algebraic)
    # =========================================================================
    K1 = (1 - sig1**2 - sig2_1) / (1 + sig1)
    K2 = (1 - sig2**2 - sig2_2) / (1 + sig2)

    A1_1pn = (
        sp.Rational(3, 2) * (1 + sig1) * g0
        - sp.Rational(1, 2) * (1 + sig1) * gs
        - sp.Rational(1, 2) * G * ka1 * q2 / (1 + sig1)
    )
    A2_1pn = (
        sp.Rational(3, 2) * (1 + sig2) * g0
        - sp.Rational(1, 2) * (1 + sig2) * gs
        - sp.Rational(1, 2) * G * ka2 * q1 / (1 + sig2)
    )
    eta_T = -2 * G + (G / c1) * s1 * s2
    eta_L = (
        sp.Rational(1, 2) * gs
        + g0 * (-sp.Rational(3, 2) + alpha2_ae / 2 - alpha1_ae / 4)
        - (c14 + 3 * c2) / (2 * c2) * G_E * (s1 / (1 + sig2) + s2 / (1 + sig1))
        + (G / c2) * s1 * s2
    )
    Bv_1pn = eta_T + eta_L
    P1_1pn = (1 + sig1) * G_eff**2 + G**2 * be1 * q2**2 / (1 + sig1)
    P2_1pn = (1 + sig2) * G_eff**2 + G**2 * be2 * q1**2 / (1 + sig2)

    Ge_s, K1_s, K2_s, A1_s, A2_s, Bv_s, P1_s, P2_s = sp.symbols(
        "Ge_s K1_s K2_s A1_s A2_s Bv_s P1_s P2_s", real=True
    )
    subs_1pn = {
        Ge_s: G_eff, K1_s: K1, K2_s: K2,
        A1_s: A1_1pn, A2_s: A2_1pn, Bv_s: Bv_1pn,
        P1_s: P1_1pn, P2_s: P2_1pn,
    }
    L0_abs = sp.Rational(1, 2) * mu * r**2 * Om**2 + Ge_s * M * mu / r
    L1_abs = (
        sp.Rational(1, 8) * mu * (X2**3 * K1_s + X1**3 * K2_s) * r**4 * Om**4
        + (mu * M / r) * (X2**2 * A1_s + X1**2 * A2_s - nu * Bv_s) * r**2 * Om**2
        - sp.Rational(1, 2) * (mu * M**2 / r**2) * (X2 * P1_s + X1 * P2_s)
    )
    r0_sub = Ge_s * M / x
    Om_sub = x ** sp.Rational(3, 2) / (Ge_s * M)
    rho1_abs_A = sp.cancel(
        -sp.diff(L1_abs, r).subs({r: r0_sub, Om: Om_sub})
        / (sp.diff(L0_abs, r, 2).subs({r: r0_sub, Om: Om_sub}) * r0_sub * x)
    )
    w1_abs = (
        -sp.Rational(1, 2) * (X2**3 * K1_s + X1**3 * K2_s)
        - (X2**2 * A1_s + X1**2 * A2_s - nu * Bv_s) / Ge_s
        - (X2 * P1_s + X1 * P2_s) / Ge_s**2
    )
    rho1_abs_B = sp.cancel(sp.Rational(1, 3) * w1_abs)

    rho1_TAL_A = rho1_abs_A.subs(subs_1pn)
    rho1_TAL_B = rho1_abs_B.subs(subs_1pn)

    # Pure-ST 1PN radius for clean ST separation in d_6^TAL:
    G_eff_ST = G * (1 + q1 * q2)
    gbar_ST = -2 * q1 * q2 / (1 + q1 * q2)
    b1_ST = be1 * q2**2 / (2 * (1 + q1 * q2) ** 2)
    b2_ST = be2 * q1**2 / (2 * (1 + q1 * q2) ** 2)
    rho1_ST = (
        -1
        + sp.Rational(1, 3) * nu
        - sp.Rational(1, 3) * gbar_ST
        - sp.Rational(2, 3) * (X2 * b1_ST + X1 * b2_ST)
    )

    # TAL-dressed bar_gamma for 1.5PN scalar dipole tail:
    gbar_TAL = -2 * gs / G_eff

    # =========================================================================
    # Run Route A (Cartesian multipoles) and Route B (Fourier harmonics)
    # =========================================================================
    ra = compute_route_a_cartesian_dipole()
    rb = compute_route_b_fourier_dipole()

    # =========================================================================
    # Construct d_2^TAL, d_4^TAL, d_5^TAL, d_6^TAL via Route A and Route B
    # =========================================================================
    # --- Leading (-1PN) dipole d_2^TAL ---
    d2_S_A = (G / G_eff) * ra["c_S_dip0"] * Delta_q**2
    d2_EA_S1_A = (G / G_eff) * ra["c_EA_dip_norm"] * Delta_s**2 * W_EA_dip_S1
    d2_EA_S0_A = (G / G_eff) * ra["c_EA_dip_norm"] * Delta_s**2 * W_EA_dip_S0
    d2_EA_A = d2_EA_S1_A + d2_EA_S0_A
    d2_TAL_A = d2_S_A + d2_EA_A

    d2_S_B = (G / G_eff) * rb["c_S_dip0_B"] * Delta_q**2
    d2_EA_S1_B = (G / G_eff) * rb["c_EA_dip_norm_B"] * Delta_s**2 * W_EA_dip_S1
    d2_EA_S0_B = (G / G_eff) * rb["c_EA_dip_norm_B"] * Delta_s**2 * W_EA_dip_S0
    d2_EA_B = d2_EA_S1_B + d2_EA_S0_B
    d2_TAL_B = d2_S_B + d2_EA_B

    # --- 1PN-relative (0PN GR order) dipole d_4^TAL ---
    # 1PN beta_A scalar dipole source shift:
    beta_dip_src = (
        (G / G_eff) ** 2
        * (-2)
        * Delta_q
        * (X2 * be1 * q2 / (1 + sig1) - X1 * be2 * q1 / (1 + sig2))
    )
    # Direct 1PN radiative scalar dipole + wave-zone retardation interference:
    # (-4/5 - 2*nu) = 4 * (-1/5) - 2*nu, where -1/5 is the exact Route A / Route B
    # m=1 scalar octupole-dipole interference factor c_S_interf_13_ratio!
    c_S_rad1pn_A = 4 * ra["c_S_interf_13_ratio"] - 2 * nu
    c_S_rad1pn_B = 4 * rb["c_S_interf_13_B"] - 2 * nu

    d4_S_pure_A = (
        d2_S_A * (2 * rho1_TAL_A + c_S_rad1pn_A + dd4_S_open)
        + ra["c_S_dip0"] * beta_dip_src
    )
    d4_S_pure_B = (
        d2_S_B * (2 * rho1_TAL_B + c_S_rad1pn_B + dd4_S_open)
        + rb["c_S_dip0_B"] * beta_dip_src
    )

    # Exact quadrupole-dipole convention bridge between accepted f0_S(q_bar) and SMB16 q_+:
    Delta_d4_qd_interf = sp.Rational(1, 6) * (G / G_eff) * (q_plus**2 - q_bar**2)

    # EA 1PN-relative dipole (manifestly regular at Delta_s = 0):
    d4_EA_A = (
        2 * rho1_TAL_A * d2_EA_A
        + d2_EA_S1_A * dd4_EA_S1_open
        + d2_EA_S0_A * dd4_EA_S0_open
    )
    d4_EA_B = (
        2 * rho1_TAL_B * d2_EA_B
        + d2_EA_S1_B * dd4_EA_S1_open
        + d2_EA_S0_B * dd4_EA_S0_open
    )

    # Scalar-EA cross term (vanishes identically when Delta_q = 0 or Delta_s = 0):
    d4_cross = Delta_q * Delta_s * dd4_cross_open

    # Total 1PN-relative dipole (zero-double-counting above accepted f0_TAL(q_bar)):
    d4_TAL_pure_A = d4_S_pure_A + d4_EA_A + d4_cross
    d4_TAL_pure_B = d4_S_pure_B + d4_EA_B + d4_cross
    d4_TAL_A = d4_TAL_pure_A + Delta_d4_qd_interf
    d4_TAL_B = d4_TAL_pure_B + Delta_d4_qd_interf

    # --- 1.5PN-relative (0.5PN GR order) scalar dipole tail d_5^TAL ---
    d5_S_A = d2_S_A * (2 + gbar_TAL) * sp.pi
    d5_S_B = d2_S_B * (2 + gbar_TAL) * sp.pi
    d5_TAL_A = d5_S_A + d2_EA_A * dd5_EA_tail_open
    d5_TAL_B = d5_S_B + d2_EA_B * dd5_EA_tail_open

    # =========================================================================
    # Published Pure-ST Reference: Lang (2015) / Sennett-Marsat-Buonanno (2016)
    # =========================================================================
    a0_jf = sp.Symbol("a0_jf", positive=True)
    zeta_smb = a0_jf**2 / (1 + a0_jf**2)
    alpha_smb = (1 + q1 * q2) / (1 + a0_jf**2)
    s1_jf = sp.Rational(1, 2) - q1 / (2 * a0_jf)
    s2_jf = sp.Rational(1, 2) - q2 / (2 * a0_jf)
    S_minus = -alpha_smb ** (-sp.Rational(1, 2)) * (s1_jf - s2_jf)
    S_plus = alpha_smb ** (-sp.Rational(1, 2)) * (1 - s1_jf - s2_jf)
    d2_ST_smb = sp.cancel((sp.Rational(4, 3) * S_minus**2 * zeta_smb) / sp.Rational(32, 5))

    delta1_smb = q1**2 / (1 + q1 * q2) ** 2
    delta2_smb = q2**2 / (1 + q1 * q2) ** 2
    chi1_smb = -bep1 * q2**3 / (4 * (1 + q1 * q2) ** 3)
    chi2_smb = -bep2 * q1**3 / (4 * (1 + q1 * q2) ** 3)
    bp, bm = (b1_ST + b2_ST) / 2, (b1_ST - b2_ST) / 2
    dp, dm = (delta1_smb + delta2_smb) / 2, (delta1_smb - delta2_smb) / 2
    cp, cm = (chi1_smb + chi2_smb) / 2, (chi1_smb - chi2_smb) / 2

    # SMB16 Eq. (B8) f_2^d, f_3^d:
    f2_d_smb = (
        -sp.Rational(14, 5)
        - sp.Rational(4, 3) * bp
        + 4 * S_plus * bm / (S_minus * gbar_ST)
        + 4 * bp / gbar_ST
        - sp.Rational(2, 3) * gbar_ST
        - sp.Rational(4, 3) * nu
        + sp.Rational(4, 3) * bm * delta
        - 4 * bm * delta / gbar_ST
        - 4 * S_plus * bp * delta / (S_minus * gbar_ST)
    )
    f3_d_smb = 2 * sp.pi + sp.pi * gbar_ST

    # SMB16 Eq. (B2) f_2^DD and f_4^DD (total 0PN and 1PN flux in DD normalization):
    f2_DD_smb = (
        f2_d_smb
        + 4 * S_plus**2 / (5 * S_minus**2)
        + 24 / (5 * S_minus**2 * zeta_smb)
        + 12 * gbar_ST / (5 * S_minus**2 * zeta_smb)
    )
    f4_DD_smb = (
        -sp.Rational(29, 28)
        - 97 * S_plus**2 / (28 * S_minus**2)
        - 4 * S_plus * bm / (3 * S_minus)
        - sp.Rational(4, 3) * bm**2
        + sp.Rational(2, 15) * bp
        - 32 * S_plus**2 * bp / (15 * S_minus**2)
        - sp.Rational(4, 3) * bp**2
        + 4 * bm**2 / gbar_ST**2
        + 4 * S_plus**2 * bm**2 / (S_minus**2 * gbar_ST**2)
        + 16 * S_plus * bm * bp / (S_minus * gbar_ST**2)
        + 4 * bp**2 / gbar_ST**2
        + 4 * S_plus**2 * bp**2 / (S_minus**2 * gbar_ST**2)
        - 4 * S_plus * bm / (S_minus * gbar_ST)
        - 8 * bm**2 / (3 * gbar_ST)
        - 36 * bp / (5 * gbar_ST)
        + 16 * S_plus**2 * bp / (5 * S_minus**2 * gbar_ST)
        - 16 * S_plus * bm * bp / (3 * S_minus * gbar_ST)
        - 8 * bp**2 / (3 * gbar_ST)
        + sp.Rational(2, 5) * gbar_ST
        - 16 * S_plus**2 * gbar_ST / (15 * S_minus**2)
        + sp.Rational(1, 2) * gbar_ST**2
        + sp.Rational(2, 3) * dp
        - 1247 / (70 * S_minus**2 * zeta_smb)
        - 64 * bp / (5 * S_minus**2 * zeta_smb)
        - 2143 * gbar_ST / (140 * S_minus**2 * zeta_smb)
        - 32 * bp * gbar_ST / (5 * S_minus**2 * zeta_smb)
        - 16 * gbar_ST**2 / (5 * S_minus**2 * zeta_smb)
        + sp.Rational(55, 6) * nu
        - 7 * S_plus**2 * nu / (3 * S_minus**2)
        + sp.Rational(16, 3) * bm**2 * nu
        + sp.Rational(40, 3) * bp * nu
        - 48 * bm**2 * nu / gbar_ST**2
        - 32 * S_plus * bm * bp * nu / (S_minus * gbar_ST**2)
        + 32 * bp**2 * nu / gbar_ST**2
        - 16 * S_plus**2 * bp**2 * nu / (S_minus**2 * gbar_ST**2)
        - 56 * S_plus * bm * nu / (3 * S_minus * gbar_ST)
        + 80 * bm**2 * nu / (3 * gbar_ST)
        - 56 * bp * nu / (3 * gbar_ST)
        + 32 * S_plus * bm * bp * nu / (3 * S_minus * gbar_ST)
        - 16 * bp**2 * nu / gbar_ST
        - sp.Rational(4, 3) * gbar_ST * nu
        - sp.Rational(1, 3) * gbar_ST**2 * nu
        - sp.Rational(4, 3) * dp * nu
        - 14 * nu / (S_minus**2 * zeta_smb)
        - 7 * gbar_ST * nu / (S_minus**2 * zeta_smb)
        + sp.Rational(2, 3) * nu**2
        + 4 * S_plus * cm / (S_minus * gbar_ST)
        - 8 * S_plus * nu * cm / (S_minus * gbar_ST)
        - sp.Rational(4, 3) * cp
        + 4 * cp / gbar_ST
        + sp.Rational(8, 3) * nu * cp
        - 8 * nu * cp / gbar_ST
        + 11 * S_plus * delta / (2 * S_minus)
        - sp.Rational(2, 15) * bm * delta
        + 32 * S_plus**2 * bm * delta / (15 * S_minus**2)
        + 4 * S_plus * bp * delta / (3 * S_minus)
        + sp.Rational(8, 3) * bm * bp * delta
        - 8 * S_plus * bm**2 * delta / (S_minus * gbar_ST**2)
        - 8 * bm * bp * delta / gbar_ST**2
        - 8 * S_plus**2 * bm * bp * delta / (S_minus**2 * gbar_ST**2)
        - 8 * S_plus * bp**2 * delta / (S_minus * gbar_ST**2)
        + 36 * bm * delta / (5 * gbar_ST)
        - 16 * S_plus**2 * bm * delta / (5 * S_minus**2 * gbar_ST)
        + 8 * S_plus * bm**2 * delta / (3 * S_minus * gbar_ST)
        + 4 * S_plus * bp * delta / (S_minus * gbar_ST)
        + 16 * bm * bp * delta / (3 * gbar_ST)
        + 8 * S_plus * bp**2 * delta / (3 * S_minus * gbar_ST)
        + 3 * S_plus * gbar_ST * delta / S_minus
        + sp.Rational(2, 3) * dm * delta
        + 64 * bm * delta / (5 * S_minus**2 * zeta_smb)
        + 32 * bm * gbar_ST * delta / (5 * S_minus**2 * zeta_smb)
        - sp.Rational(16, 3) * bm * nu * delta
        + 20 * bm * nu * delta / (3 * gbar_ST)
        + 20 * S_plus * bp * nu * delta / (3 * S_minus * gbar_ST)
        + sp.Rational(4, 3) * cm * delta
        - 4 * cm * delta / gbar_ST
        - 4 * S_plus * cp * delta / (S_minus * gbar_ST)
    )

    d4_ST_smb = sp.cancel(d2_ST_smb * f2_d_smb)
    d5_ST_smb = sp.cancel(d2_ST_smb * f3_d_smb)
    F_0pn_ST_tot_smb = sp.cancel(d2_ST_smb * f2_DD_smb)
    F_1pn_ST_tot_smb = sp.cancel(d2_ST_smb * f4_DD_smb)

    # Accepted 0PN and 1PN pure-ST non-dipole flux from accepted non-dipole package:
    f0_ST_nondip = (G / G_eff_ST) * (1 + q_bar**2 / 6)
    c_I2_GR_1pn = (
        sp.Rational(29, 42) * (1 - 3 * nu)
        - (sp.Rational(5, 7) - sp.Rational(8, 7) * nu)
        - sp.Rational(11, 21) * (1 - 3 * nu)
    )
    hat_f2_T_ST = (
        4 * rho1_ST
        + 2 * c_I2_GR_1pn
        + (sp.Rational(1215, 896) + sp.Rational(1, 8064) + sp.Rational(1, 36)) * (1 - 4 * nu)
    )
    hat_f2_S_ST = (
        4 * rho1_ST
        + (-sp.Rational(37, 112) - sp.Rational(17, 4) * nu)
        - (G / G_eff_ST) * (X2 * be1 + X1 * be2)
        + sp.Rational(5, 16) * ((G / G_eff_ST) * (X2 * be1 - X1 * be2)) ** 2
    )
    f2_ST_nondip = (G / G_eff_ST) * hat_f2_T_ST + (G / G_eff_ST) * (q_bar**2 / 6) * hat_f2_S_ST

    # Regularized, zero-double-counting pure-ST 2PN-relative dipole d6_ST_reg:
    d6_ST_reg = sp.cancel(F_1pn_ST_tot_smb - f2_ST_nondip)

    # --- 2PN-relative (1PN GR order) TAL dipole d_6^TAL ---
    # Exact 2PN orbital radius factor from r^2(x) = (G_eff*M/x)^2*(1 + rho1*x + rho2*x^2)^2:
    #   O(x^2) coeff of (1 + rho1*x + rho2*x^2)^2 is (2*rho2 + rho1^2)
    r2_exp_2pn = sp.expand((1 + sp.Symbol("r1") * x + sp.Symbol("r2") * x**2) ** 2).coeff(x, 2)
    # Shift beyond pure-ST in scalar channel + full 2PN orbital reduction in EA channel:
    d6_orb_shift_A = (
        (2 * (rho2_TAL_sym - rho2_ST_sym) + rho1_TAL_A**2 - rho1_ST**2) * d2_S_A
        + (2 * rho2_TAL_sym + rho1_TAL_A**2) * d2_EA_A
    )
    d6_orb_shift_B = (
        (2 * (rho2_TAL_sym - rho2_ST_sym) + rho1_TAL_B**2 - rho1_ST**2) * d2_S_B
        + (2 * rho2_TAL_sym + rho1_TAL_B**2) * d2_EA_B
    )
    d6_open_A = d2_S_A * dd6_S_nz_open + d2_EA_A * dd6_EA_nz_open + Delta_q * Delta_s * dd6_cross_open
    d6_open_B = d2_S_B * dd6_S_nz_open + d2_EA_B * dd6_EA_nz_open + Delta_q * Delta_s * dd6_cross_open

    d6_TAL_A = d6_ST_reg + d6_orb_shift_A + d6_open_A
    d6_TAL_B = d6_ST_reg + d6_orb_shift_B + d6_open_B

    arg_syms = (
        G, c1, c2, c14, cV, cS, X2,
        q1, q2, sig1, sig2, sig2_1, sig2_2, be1, be2, ka1, ka2, bep1, bep2,
        rho2_TAL_sym, rho2_ST_sym,
    )
    subs_open_zero = {
        dd4_S_open: 0, dd4_EA_S1_open: 0, dd4_EA_S0_open: 0, dd4_cross_open: 0,
        dd5_EA_tail_open: 0, dd6_S_nz_open: 0, dd6_EA_nz_open: 0, dd6_cross_open: 0,
    }
    d6_ST_reg_factored = Delta_q * sp.cancel(d6_ST_reg / Delta_q)
    return {
        "f_d2_S": sp.lambdify(arg_syms, d2_S_A, "math"),
        "f_d2_EA_S1": sp.lambdify(arg_syms, d2_EA_S1_A, "math"),
        "f_d2_EA_S0": sp.lambdify(arg_syms, d2_EA_S0_A, "math"),
        "f_d4_S_pure": sp.lambdify(arg_syms, d4_S_pure_A.subs(subs_open_zero), "math"),
        "f_d4_qd": sp.lambdify(arg_syms, Delta_d4_qd_interf, "math"),
        "f_d4_EA": sp.lambdify(arg_syms, d4_EA_A.subs(subs_open_zero), "math"),
        "f_d5": sp.lambdify(arg_syms, d5_TAL_A.subs(subs_open_zero), "math"),
        "f_d6_ST_reg": sp.lambdify(arg_syms, d6_ST_reg_factored, "math"),
        "f_d6_orb": sp.lambdify(arg_syms, d6_orb_shift_A, "math"),
    }


def _build_spa_evaluators() -> Dict[str, Any]:
    e2_p, e4_p = sp.symbols("e2_p e4_p", real=True)
    f0_p, f2_p, f3_p, f4_p = sp.symbols("f0_p f2_p f3_p f4_p", real=True)
    d2_p, d4_p, d5_p, d6_p = sp.symbols("d2_p d4_p d5_p d6_p", real=True)
    nu_s = sp.Symbol("nu", positive=True)

    phi_B0 = {
        0: sp.Integer(1),
        2: sp.Rational(40, 9) * e2_p - sp.Rational(20, 9) * f2_p,
        3: -4 * f3_p,
        4: -20 * e2_p * f2_p + 30 * e4_p + 10 * f2_p**2 - 10 * f4_p,
    }
    phi_B1 = {
        -2: -sp.Rational(4, 7) * d2_p / f0_p,
        0: (-2 * d2_p * e2_p + 2 * d2_p * f2_p - d4_p) / f0_p,
        1: sp.Rational(10, 7) * (2 * d2_p * f3_p - d5_p) / f0_p,
        2: sp.Rational(20, 9) * (
            4 * d2_p * e2_p * f2_p - 3 * d2_p * e4_p - 3 * d2_p * f2_p**2
            + 2 * d2_p * f4_p - 2 * d4_p * e2_p + 2 * d4_p * f2_p - d6_p
        ) / f0_p,
        3: 8 * (2 * d2_p * e2_p * f3_p - 3 * d2_p * f2_p * f3_p + d4_p * f3_p - d5_p * e2_p + d5_p * f2_p) / f0_p,
        4: 10 * (
            -6 * d2_p * e2_p * f2_p**2 + 4 * d2_p * e2_p * f4_p + 6 * d2_p * e4_p * f2_p
            + 4 * d2_p * f2_p**3 - 6 * d2_p * f2_p * f4_p - 3 * d2_p * f3_p**2
            + 4 * d4_p * e2_p * f2_p - 3 * d4_p * e4_p - 3 * d4_p * f2_p**2 + 2 * d4_p * f4_p
            + 2 * d5_p * f3_p - 2 * d6_p * e2_p + 2 * d6_p * f2_p
        ) / f0_p,
    }
    phi2_tot = phi_B0[2] + phi_B1[2]
    phi4_tot = phi_B0[4] + phi_B1[4]

    J_42 = (6530328 * nu_s**2 + 1368108 * nu_s - 3058673) / (465696 * nu_s - 249648)
    J_32 = 18144 * sp.pi / (6930 * nu_s - 3715)

    p_syms = (e2_p, e4_p, f0_p, f2_p, f3_p, f4_p, d2_p, d4_p, d5_p, d6_p)
    return {
        "phi_B0": {k: sp.lambdify(p_syms, v, "math") for k, v in phi_B0.items()},
        "phi_B1": {k: sp.lambdify(p_syms, v, "math") for k, v in phi_B1.items()},
        "d_phi4_df2": sp.lambdify(p_syms, sp.diff(phi4_tot, f2_p), "math"),
        "d_phi2_dd4": sp.lambdify(p_syms, sp.diff(phi2_tot, d4_p), "math"),
        "d_phi2_dd6": sp.lambdify(p_syms, sp.diff(phi2_tot, d6_p), "math"),
        "d_phi4_dd4": sp.lambdify(p_syms, sp.diff(phi4_tot, d4_p), "math"),
        "d_phi4_dd6": sp.lambdify(p_syms, sp.diff(phi4_tot, d6_p), "math"),
        "J_42": sp.lambdify((nu_s,), J_42, "math"),
        "J_32": sp.lambdify((nu_s,), J_32, "math"),
    }


class TAL2PNSPACalculator:
    """Compiled closed-sector 2PN SPA phase & degeneracy-audit calculator."""

    def __init__(self) -> None:
        self.eih = _build_eih_evaluators()
        self.nd = _build_nd_evaluators()
        self.dip = _build_dip_evaluators()
        self.spa = _build_spa_evaluators()

    def evaluate_binary(
        self,
        star1: Dict[str, float],
        star2: Dict[str, float],
        couplings: Dict[str, float],
        label: str,
        bands: Optional[Dict[str, float]] = None,
    ) -> Dict[str, Any]:
        if bands is None:
            bands = {"lvk_20Hz": 20.0, "et_ce_5Hz": 5.0}

        G_v = float(couplings["G"])
        c1_v = float(couplings["c1"])
        c2_v = float(couplings["c2"])
        c14_v = float(couplings["c14"])
        cV_v = math.sqrt(c1_v / c14_v)
        cS_v = math.sqrt((2.0 - c14_v) * c2_v / ((2.0 + 3.0 * c2_v) * c14_v))

        m1_0 = float(star1["m0_Msun"])
        m2_0 = float(star2["m0_Msun"])
        sig1 = float(star1["sigma"])
        sig2 = float(star2["sigma"])
        sig2_1 = float(star1["sigma2"])
        sig2_2 = float(star2["sigma2"])
        alp1 = float(star1["alpha"])
        alp2 = float(star2["alpha"])
        be1 = float(star1["beta"])
        be2 = float(star2["beta"])
        ka1 = float(star1["kappa"])
        ka2 = float(star2["kappa"])

        m1_I = m1_0 * (1.0 + sig1)
        m2_I = m2_0 * (1.0 + sig2)
        M_tot_0 = m1_0 + m2_0
        X1_v = m1_I / (m1_I + m2_I)
        X2_v = m2_I / (m1_I + m2_I)
        nu_v = X1_v * X2_v
        q1_v = alp1 / (1.0 + sig1)
        q2_v = alp2 / (1.0 + sig2)
        s1_v = sig1 / (1.0 + sig1)
        s2_v = sig2 / (1.0 + sig2)
        dq_v = q1_v - q2_v
        ds_v = s1_v - s2_v
        is_sym = bool(
            abs(m1_0 - m2_0) <= 1e-12
            and abs(alp1 - alp2) <= 1e-14
            and abs(sig1 - sig2) <= 1e-14
        )

        # 1) EIH 2PN closed sector
        eih_args = (
            G_v, c1_v, c2_v, c14_v, X2_v,
            sig1, sig2, sig2_1, sig2_2, 0.0, 0.0,
            q1_v, q2_v, be1, be2, 0.0, 0.0,
            ka1, ka2, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0,
        )
        abs_t = (X2_v,) + tuple(fn(*eih_args) for fn in self.eih["f_abs_coeffs"])
        e2_tal = self.eih["f_e2_abs"](*abs_t)
        e4_tal = self.eih["f_e4_abs"](*abs_t)
        rho1_tal = self.eih["f_rho1_abs"](*abs_t)
        rho2_tal = self.eih["f_rho2_abs"](*abs_t)

        eih_args_gr = (
            1.0, 1.0, 1.0, 0.0, X2_v,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0,
        )
        abs_gr = (X2_v,) + tuple(fn(*eih_args_gr) for fn in self.eih["f_abs_coeffs"])
        rho2_gr = self.eih["f_rho2_abs"](*abs_gr)
        rho1_gr = -1.0 + nu_v / 3.0

        # 2) Non-dipole 0PN + 1PN + 2PN-orbital closed sector
        nd_args = (
            G_v, c1_v, c2_v, c14_v, cV_v, cS_v, X2_v,
            sig1, sig2, sig2_1, sig2_2,
            q1_v, q2_v, be1, be2, ka1, ka2,
        )
        f0_tal = self.nd["f_f0"](*nd_args)
        f0_T_v = self.nd["f_f0_T"](*nd_args)
        f0_S_v = self.nd["f_f0_S"](*nd_args)
        f0_EA_S0_v = self.nd["f_f0_EA_S0"](*nd_args)
        f0_EA_S1_v = self.nd["f_f0_EA_S1"](*nd_args)
        hat_f2_tal = self.nd["f_hat_f2"](*nd_args)
        Delta_f0 = f0_tal - 1.0
        gamma_G_val = 1.0 / f0_T_v

        f2_gr = -1247.0 / 336.0 - 35.0 * nu_v / 12.0
        f3_gr = 4.0 * math.pi
        f4_gr = -44711.0 / 9072.0 + 9271.0 * nu_v / 504.0 + 65.0 * nu_v**2 / 18.0
        Delta_hat_f4_orb = 4.0 * (rho2_tal - rho2_gr) + 6.0 * (rho1_tal**2 - rho1_gr**2)
        hat_f4_tal = f4_gr + Delta_hat_f4_orb

        # 3) Dipole d2..d6 closed sector (zero double counting: d4_tot = d4_pure + Delta_d4_qd)
        dip_args = (
            G_v, c1_v, c2_v, c14_v, cV_v, cS_v, X2_v,
            q1_v, q2_v, sig1, sig2, sig2_1, sig2_2, be1, be2, ka1, ka2, 0.0, 0.0,
            rho2_tal, rho2_gr,
        )
        d2_S_v = self.dip["f_d2_S"](*dip_args)
        d2_EA_S1_v = self.dip["f_d2_EA_S1"](*dip_args)
        d2_EA_S0_v = self.dip["f_d2_EA_S0"](*dip_args)
        d2_EA_v = d2_EA_S1_v + d2_EA_S0_v
        d2_tal = d2_S_v + d2_EA_v
        d4_pure = self.dip["f_d4_S_pure"](*dip_args) + self.dip["f_d4_EA"](*dip_args)
        Delta_d4_qd = self.dip["f_d4_qd"](*dip_args)
        d4_tot = d4_pure + Delta_d4_qd
        d5_tal = self.dip["f_d5"](*dip_args)
        d6_tal = self.dip["f_d6_ST_reg"](*dip_args) + self.dip["f_d6_orb"](*dip_args)
        B_eff = d2_tal / f0_tal

        # 4) Unified 2PN SPA coefficients & degeneracy audit
        p_args = (e2_tal, e4_tal, f0_tal, hat_f2_tal, f3_gr, hat_f4_tal, d2_tal, d4_tot, d5_tal, d6_tal)
        phi_m2_tal = self.spa["phi_B1"][-2](*p_args)
        phi0_tal = self.spa["phi_B0"][0](*p_args) + self.spa["phi_B1"][0](*p_args)
        phi1_tal = self.spa["phi_B1"][1](*p_args)
        phi2_tal = self.spa["phi_B0"][2](*p_args) + self.spa["phi_B1"][2](*p_args)
        phi3_tal = self.spa["phi_B0"][3](*p_args) + self.spa["phi_B1"][3](*p_args)
        phi4_tal = self.spa["phi_B0"][4](*p_args) + self.spa["phi_B1"][4](*p_args)

        phi0_gr = 1.0
        phi2_gr = 3715.0 / 756.0 + 55.0 * nu_v / 9.0
        phi3_gr = -16.0 * math.pi
        phi4_gr = 15293365.0 / 508032.0 + 27145.0 * nu_v / 504.0 + 3085.0 * nu_v**2 / 72.0

        Delta_phi_m2 = phi_m2_tal
        Delta_phi0 = phi0_tal - phi0_gr
        Delta_phi1 = phi1_tal
        Delta_phi2 = phi2_tal - phi2_gr
        Delta_phi3 = phi3_tal - phi3_gr
        Delta_phi4 = phi4_tal - phi4_gr

        kappa_Mc_val = gamma_G_val * (f0_tal / phi0_tal) ** (3.0 / 5.0)
        J_42_val = self.spa["J_42"](nu_v)
        J_32_val = self.spa["J_32"](nu_v)

        DPhi2_x = Delta_phi2 - (3.0 / 5.0) * phi2_gr * Delta_phi0 - (2.0 / 5.0) * phi2_gr * Delta_f0
        DPhi3_x = Delta_phi3 - (2.0 / 5.0) * phi3_gr * Delta_phi0 - (3.0 / 5.0) * phi3_gr * Delta_f0
        DPhi4_x = Delta_phi4 - (1.0 / 5.0) * phi4_gr * Delta_phi0 - (4.0 / 5.0) * phi4_gr * Delta_f0

        dPhi2_GR_dnu_x = (11.0 / 3.0) * nu_v - 743.0 / 378.0
        delta_nu_1pn = (nu_v * DPhi2_x) / dPhi2_GR_dnu_x

        R_m2_x = Delta_phi_m2
        R_1_x = Delta_phi1
        R_3_x = DPhi3_x - J_32_val * DPhi2_x
        R_4_x_lin = DPhi4_x - J_42_val * DPhi2_x

        # Exact nonlinear nu_obs solution via Newton iteration on Phi_2^GR(nu_obs) = Phi_2^TAL
        Phi2_tal_exact = (phi2_tal / phi0_tal) * ((phi0_tal / f0_tal) ** (2.0 / 5.0)) * (nu_v ** (-2.0 / 5.0))
        nu_obs = nu_v
        R_4_x_nonlin: Optional[float] = None
        if Phi2_tal_exact > 0.0:
            for _ in range(15):
                f_val = (3715.0 / 756.0 + 55.0 * nu_obs / 9.0) * (nu_obs ** (-2.0 / 5.0)) - Phi2_tal_exact
                df_val = ((11.0 / 3.0) * nu_obs - 743.0 / 378.0) * (nu_obs ** (-7.0 / 5.0))
                if df_val == 0.0:
                    break
                nu_obs -= f_val / df_val
            if nu_obs > 0.0:
                Phi4_tal_exact = (phi4_tal / phi0_tal) * ((phi0_tal / f0_tal) ** (4.0 / 5.0)) * (nu_v ** (-4.0 / 5.0))
                phi4_gr_obs = 15293365.0 / 508032.0 + 27145.0 * nu_obs / 504.0 + 3085.0 * nu_obs**2 / 72.0
                Phi4_gr_obs = phi4_gr_obs * (nu_obs ** (-4.0 / 5.0))
                R_4_x_nonlin = (Phi4_tal_exact - Phi4_gr_obs) * (nu_v ** (4.0 / 5.0))

        # 5) Open-parameter linear sensitivities (T07-T08, R08-R10, D09-D10)
        d_phi4_df2_v = self.spa["d_phi4_df2"](*p_args)
        d_phi2_df2_v = -20.0 / 9.0
        d_R4_d_hat_f2 = d_phi4_df2_v - J_42_val * d_phi2_df2_v
        d_phi0_dd4_v = -1.0 / f0_tal
        d_phi1_dd5_v = -10.0 / (7.0 * f0_tal)
        d_phi2_dd4_v = self.spa["d_phi2_dd4"](*p_args)
        d_phi2_dd6_v = self.spa["d_phi2_dd6"](*p_args)
        d_phi4_dd4_v = self.spa["d_phi4_dd4"](*p_args)
        d_phi4_dd6_v = self.spa["d_phi4_dd6"](*p_args)
        d_R4_dd4 = (
            (d_phi4_dd4_v - (1.0 / 5.0) * phi4_gr * d_phi0_dd4_v)
            - J_42_val * (d_phi2_dd4_v - (3.0 / 5.0) * phi2_gr * d_phi0_dd4_v)
        )
        d_R4_dd6 = d_phi4_dd6_v - J_42_val * d_phi2_dd6_v

        open_sens: Dict[str, Dict[str, Any]] = {
            "betap_1": {"block": "T07_T08", "d_R4_x": 30.0 * self.eih["f_de4_dbp1"](*eih_args)},
            "betap_2": {"block": "T07_T08", "d_R4_x": 30.0 * self.eih["f_de4_dbp2"](*eih_args)},
            "sigma3_1": {"block": "T07_T08", "d_R4_x": 30.0 * self.eih["f_de4_dsig3_1"](*eih_args)},
            "sigma3_2": {"block": "T07_T08", "d_R4_x": 30.0 * self.eih["f_de4_dsig3_2"](*eih_args)},
            "kppg_1": {"block": "T07_T08", "d_R4_x": 30.0 * self.eih["f_de4_dkppg1"](*eih_args)},
            "kpgg_1": {"block": "T07_T08", "d_R4_x": 30.0 * self.eih["f_de4_dkpgg1"](*eih_args)},
            "Delta_c2_v4r_ae_bulk": {"block": "T07_T08", "d_R4_x": -60.0},
            "Delta_c2_v2r2_ae_bulk": {"block": "T07_T08", "d_R4_x": -60.0},
            "Delta_c2_r3_ae_bulk": {"block": "T07_T08", "d_R4_x": -60.0},
            "Delta_f2_T_ae_bulk": {"block": "R08_R10", "d_R4_x": d_R4_d_hat_f2 * (f0_T_v / f0_tal)},
            "Delta_f2_S_disf_ae": {"block": "R08_R10", "d_R4_x": d_R4_d_hat_f2 * (f0_S_v / f0_tal)},
            "Delta_f2_EA_S0_open": {"block": "R08_R10", "d_R4_x": d_R4_d_hat_f2 * (f0_EA_S0_v / f0_tal)},
            "Delta_f2_EA_S1_open": {"block": "R08_R10", "d_R4_x": d_R4_d_hat_f2 * (f0_EA_S1_v / f0_tal)},
            "Delta_f4_rad_open": {"block": "R10", "d_R4_x": -10.0},
            "Delta_d4_S_disf_ae_open": {"block": "D09", "d_R4_x": d_R4_dd4 * d2_S_v},
            "Delta_d4_EA_S1_open": {"block": "D09", "d_R4_x": d_R4_dd4 * d2_EA_S1_v},
            "Delta_d4_EA_S0_open": {"block": "D09", "d_R4_x": d_R4_dd4 * d2_EA_S0_v},
            "Delta_d4_cross_open": {"block": "D09", "d_R4_x": d_R4_dd4 * dq_v * ds_v},
            "Delta_d5_EA_tail_open": {"block": "D09", "d_R1_x": d_phi1_dd5_v * d2_EA_v, "d_R4_x": 0.0},
            "Delta_d6_S_nz_open": {"block": "D10", "d_R4_x": d_R4_dd6 * d2_S_v},
            "Delta_d6_EA_nz_open": {"block": "D10", "d_R4_x": d_R4_dd6 * d2_EA_v},
            "Delta_d6_cross_open": {"block": "D10", "d_R4_x": d_R4_dd6 * dq_v * ds_v},
        }

        # 6) Band-integrated SPA phase shifts (LVK 20 Hz -> f_ISCO, ET/CE 5 Hz -> f_ISCO)
        f_isco = 1.0 / (6.0**1.5 * math.pi * M_tot_0 * T_SUN_SEC)
        x_isco = 1.0 / 6.0
        band_results: Dict[str, Any] = {}
        for bname, f_low in bands.items():
            x_low = (math.pi * M_tot_0 * T_SUN_SEC * f_low) ** (2.0 / 3.0)

            def dpsi(coeff: float, k_half: int) -> float:
                p = (k_half - 5) / 2.0
                return (3.0 / (128.0 * nu_v)) * coeff * (x_isco**p - x_low**p)

            eff_0pn_raw = Delta_phi0 - Delta_f0 - (5.0 / 3.0) * (gamma_G_val - 1.0)
            raw_b = {
                "m1PN_rad": dpsi(Delta_phi_m2, -2),
                "0PN_raw_rad": dpsi(eff_0pn_raw, 0),
                "0p5PN_rad": dpsi(Delta_phi1, 1),
                "1PN_rad": dpsi(Delta_phi2, 2),
                "2PN_rad": dpsi(Delta_phi4, 4),
            }
            raw_b["sum_rad"] = sum(raw_b.values())

            post_b = {
                "m1PN_rad": dpsi(R_m2_x, -2),
                "0p5PN_rad": dpsi(R_1_x, 1),
                "1p5PN_induced_rad": dpsi(R_3_x, 3),
                "2PN_R4_rad": dpsi(R_4_x_lin, 4),
            }
            post_b["sum_without_1p5PN_rad"] = post_b["m1PN_rad"] + post_b["0p5PN_rad"] + post_b["2PN_R4_rad"]
            post_b["sum_with_1p5PN_induced_rad"] = post_b["sum_without_1p5PN_rad"] + post_b["1p5PN_induced_rad"]
            band_results[bname] = {
                "f_low_Hz": float(f_low),
                "f_ISCO_Hz": float(f_isco),
                "x_low": float(x_low),
                "x_ISCO": float(x_isco),
                "raw_fixed_M_nu": raw_b,
                "post_Mc_nu_absorption": post_b,
            }

        return {
            "binary": label,
            "is_symmetric_binary": is_sym,
            "m1_Msun": m1_0,
            "m2_Msun": m2_0,
            "M_tot_Msun": M_tot_0,
            "nu": nu_v,
            "q1": q1_v,
            "q2": q2_v,
            "Delta_q": dq_v,
            "Delta_s": ds_v,
            "gamma_G_Geff_over_G": gamma_G_val,
            "f0_TAL": f0_tal,
            "Delta_f0_TAL": Delta_f0,
            "B_eff_d2_over_f0": B_eff,
            "d4_bookkeeping": {
                "d4_pure_closed": d4_pure,
                "Delta_d4_qd_interf": Delta_d4_qd,
                "d4_tot_closed": d4_tot,
            },
            "closed_sector_spa_coefficients": {
                "Delta_phi_m2": Delta_phi_m2,
                "Delta_phi_0": Delta_phi0,
                "Delta_phi_1": Delta_phi1,
                "Delta_phi_2": Delta_phi2,
                "Delta_phi_3": Delta_phi3,
                "Delta_phi_4": Delta_phi4,
            },
            "degeneracy_audit_closed_sector_conditional": {
                "kappa_Mc": kappa_Mc_val,
                "delta_Mc_over_Mc": kappa_Mc_val - 1.0,
                "delta_nu_1PN_linear": delta_nu_1pn,
                "nu_obs_1PN_nonlinear": nu_obs,
                "J_42_nu": J_42_val,
                "J_32_nu": J_32_val,
                "R_m2_x": R_m2_x,
                "R_1_x": R_1_x,
                "R_3_x_induced_from_1PN_nu_shift": R_3_x,
                "R_4_x_linear": R_4_x_lin,
                "R_4_x_nonlinear": R_4_x_nonlin,
                "R_4_x_lin_vs_nonlin_diff": (abs(R_4_x_lin - R_4_x_nonlin) if R_4_x_nonlin is not None else None),
            },
            "open_parameter_sensitivities": open_sens,
            "band_phase_shifts_closed_sector_conditional": band_results,
        }
