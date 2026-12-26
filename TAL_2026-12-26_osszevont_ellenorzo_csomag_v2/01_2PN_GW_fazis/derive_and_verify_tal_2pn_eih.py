#!/usr/bin/env python3
"""Exact symbolic derivation, two-route dynamical consistency check, physical limit
checks, and numerical benchmark evaluation of the 2PN conservative EIH two-body
dynamics (rho_2^TAL, e_4^TAL, Delta_e4^TAL) for the common TAL action:

  Brown/disformal massless scalar (m_phi = 0) + c_13 = 0 Einstein-aether
  (c_3 = -c_1, c_4 = c_14 - c_1), circular orbit, V_CM = 0, non-rotating
  spherical stars, adiabatic point-particle charges, c = 1, signature (-,+,+,+),
  x = (G_eff M omega)^(2/3).

Methodological distinction enforced in this script:
  (a) Route A (Ostrogradsky Euler-Lagrange on harmonic-gauge acceleration-dependent
      L_harm) vs. Route B (contact-transformation elimination of accelerations +
      Legendre transform to canonical 2PN Hamiltonian H(r, p_phi) + First Law
      dE/dx = omega dJ/dx) tests internal dynamical consistency starting from the
      same 2PN reduced Lagrangian; it is NOT an independent 4D bulk field-elimination
      proof.
  (b) Every 2PN term is explicitly tagged in the provenance ledger as:
      - derived_from_4d_action_in_script
      - matched_published_2pn_harmonic_result
      - open_parameterized_unclosed_2pn_term

License: CC BY-NC 4.0 International — (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)
"""
import json
import math
import sys
import time
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "tal_2pn_eih_results.json"

# Accepted SGR v3 v2 multi-star benchmark values (read-only constants from
# tal_sigma2_bvp_g03_sgr_results.json, SHA-256: 437f7964954e81ae2272dc0bfeb8659a9b99e26b43dd51b2da7578aedf73b960).
SGR_V2_BENCHMARK_SHA256 = "437f7964954e81ae2272dc0bfeb8659a9b99e26b43dd51b2da7578aedf73b960"
SGR_COUPLINGS = {
    "G": 1.0,
    "c1": 5.0e-6,
    "c2": 4.00103200026e-6,
    "c3": -5.0e-6,
    "c4": -1.0000000000000006e-6,
    "c13": 0.0,
    "c14": 4.0e-6,
    "alphaY": 4.6993913360149166e-5,
    "a": 1.9338192271383592e-3,
}
SGR_STARS = {
    "G2_hc0.25": {
        "eos": "Poly_Gamma2_K100",
        "C": 0.15448402208208575,
        "m0_Msun": 0.9812162323780698,
        "alpha": -0.0016367211569341459,
        "sigma": 2.2296223379852503e-6,
        "sigma2": -6.372269448623888e-6,
        "beta": -1.798711507617903e-6,
        "kappa": 1.8882194260828693e-3,
    },
    "G1p8_hc0.20": {
        "eos": "Poly_Gamma1p8_K30",
        "C": 0.11731127523597328,
        "m0_Msun": 1.0219940674889163,
        "alpha": -0.0017056738371302763,
        "sigma": 1.955720009589308e-6,
        "sigma2": -5.995124349617219e-6,
        "beta": -1.5503969770215087e-6,
        "kappa": 2.081069800518874e-3,
    },
}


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


def derive_tal_2pn_circular_dynamics(wl_pack):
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
    # GATE 2 & GATE 3: Exact GR 2PN limit & Mirshekari-Will (2013) / JD2017 ST 2PN limit
    # =========================================================================
    st_1pn_map = {
        K1s: 1, K2s: 1,
        A1s: sp.Rational(3, 2) + gbar_s,
        A2s: sp.Rational(3, 2) + gbar_s,
        Bvs: -sp.Rational(7, 2) - 2 * gbar_s,
        P1s: 1 + 2 * b1_s,
        P2s: 1 + 2 * b2_s,
    }
    st_subs_abs = {
        c1_v4: sp.cancel(c1_v4_expr.subs(st_1pn_map)),
        c1_v2: sp.cancel(c1_v2_expr.subs(st_1pn_map)),
        c1_r2: sp.cancel(c1_r2_expr.subs(st_1pn_map)),
        c2_v6: sp.cancel(c2_v6_st + cm_v6_expr.subs(st_1pn_map)),
        c2_v4r: sp.cancel(c2_v4r_st + cm_v4r_expr.subs(st_1pn_map)),
        c2_v2r2: sp.cancel(c2_v2r2_st + cm_v2r2_expr.subs(st_1pn_map)),
        c2_r3: c2_r3_st,
        c2_acc: c2_acc_st,
    }
    e2_ST = sp.cancel(e2_A_abs.subs(st_subs_abs))
    e4_ST = sp.cancel(e4_A_abs.subs(st_subs_abs))
    rho1_ST = sp.cancel(rho1_A.subs(st_subs_abs))
    rho2_ST = sp.cancel(rho2_A.subs(st_subs_abs))

    gr_zero = {gbar_s: 0, b1_s: 0, b2_s: 0, d1_s: 0, d2_s: 0, e1_s: 0, e2_s: 0, z_s: 0}
    e2_GR_exact = -sp.Rational(3, 4) - nu / 12
    e4_GR_exact = -sp.Rational(27, 8) + sp.Rational(19, 8) * nu - nu**2 / 24

    gr_checks = {
        "L2_st_coefficient_reconstruction": st_recon_ok,
        "e2_GR_exact_match": check_exact_zero(e2_ST.subs(gr_zero) - e2_GR_exact, "e2_GR"),
        "e4_GR_exact_match": check_exact_zero(e4_ST.subs(gr_zero) - e4_GR_exact, "e4_GR"),
        "j2_GR_exact_match": check_exact_zero(
            j2_A_abs.subs(st_subs_abs).subs(gr_zero) - (-2 * e2_GR_exact), "j2_GR"
        ),
        "j4_GR_exact_match": check_exact_zero(
            j4_A_abs.subs(st_subs_abs).subs(gr_zero) - (-e4_GR_exact), "j4_GR"
        ),
        "rho1_GR_harmonic_exact_match": check_exact_zero(
            rho1_ST.subs(gr_zero) - (-1 + nu / 3), "rho1_GR"
        ),
    }

    # Exact Mirshekari-Will (2013, PRD 87, 084070) Eq. (5a)-(5b) circular-orbit EOM check:
    psi = X1 - X2
    bp_mw, bm_mw = (b1_s + b2_s) / 2, (b1_s - b2_s) / 2
    dp_mw, dm_mw = (d1_s + d2_s) / 2, (d1_s - d2_s) / 2
    chi1_mw, chi2_mw = -e1_s / 4, -e2_s / 4
    cp_mw, cm_mw = (chi1_mw + chi2_mw) / 2, (chi1_mw - chi2_mw) / 2
    # Exact O(eps^2) and O(eps^4) expansion of f_r_st^3 - (1 - eps^2 A_PN_mw - eps^4 A_2PN_mw):
    # v2_c = v^2 * (1 + 2 eps^2 rho1_ST v^2 + O(eps^4)), u_c = v^2 * (1 - eps^2 rho1_ST v^2 + O(eps^4))
    # A_2PN_mw is multiplied by eps^4, so it only needs v2_c = u_c = v^2!
    v2_c1 = v_sym**2 * (1 + 2 * eps**2 * rho1_ST * v_sym**2)
    u_c1 = v_sym**2 * (1 - eps**2 * rho1_ST * v_sym**2)
    A_PN_mw = -(1 + 3 * nu + gbar_s) * v2_c1 + 2 * (2 + nu + gbar_s + bp_mw - psi * bm_mw) * u_c1
    A_2PN_mw_0 = (
        -nu * (3 - 4 * nu + gbar_s)
        + sp.Rational(1, 2) * (
            nu * (13 - 4 * nu + 4 * gbar_s)
            - 4 * (1 - 4 * nu) * bp_mw
            + 4 * psi * (1 - 3 * nu) * bm_mw
        )
        - (
            9 + sp.Rational(87, 4) * nu + (9 + 8 * nu) * gbar_s
            + sp.Rational(1, 4) * (9 - 2 * nu) * gbar_s**2
            + (8 + 15 * nu + 4 * gbar_s) * bp_mw
            - psi * (8 + 7 * nu + 4 * gbar_s) * bm_mw
            + (1 - 2 * nu) * (dp_mw - 2 * cp_mw)
            + psi * (dm_mw + 2 * cm_mw)
            - 24 * nu * (-z_s / 8)
        )
    ) * v_sym**4
    lhs_1pn = 3 * rho1_ST * v_sym**2
    lhs_2pn = (3 * rho2_ST + 3 * rho1_ST**2) * v_sym**4
    mw_res_1pn = lhs_1pn + sp.expand(A_PN_mw).coeff(eps, 0)
    mw_res_2pn = lhs_2pn + sp.expand(A_PN_mw).coeff(eps, 2) + A_2PN_mw_0

    # Exact Julié-Deruelle (2017) Appendix C Hamiltonian H_2PK check:
    h1_1 = sp.Rational(1, 8) * (3 * nu - 1)
    h1_4 = -Gp / 2 * (3 + nu + 2 * gbar_s)
    h1_6 = Gp**2 / 2 * (X1 * (1 + 2 * b2_s) + X2 * (1 + 2 * b1_s))
    h2_1 = sp.Rational(1, 16) * (5 * nu**2 - 5 * nu + 1)
    h2_5 = Gp / 8 * (5 + 4 * gbar_s - (22 + 16 * gbar_s) * nu - 3 * nu**2)
    h2_8 = Gp**2 / 8 * (
        22 - 4 * (X1 * b2_s + X2 * b1_s) + 4 * (X1 * d1_s + X2 * d2_s)
        + 28 * gbar_s + 9 * gbar_s**2
        + nu * (58 - 4 * (X1 * b1_s + X2 * b2_s) + 36 * gbar_s)
    )
    h2_10 = Gp**3 * (
        -sp.Rational(1, 2) - (X2 * b1_s + X1 * b2_s)
        - sp.Rational(1, 6) * (X1 * e2_s + X2 * e1_s)
        - sp.Rational(1, 3) * (X1 * d1_s + X2 * d2_s) - gbar_s / 3 - gbar_s**2 / 12
        + nu * (
            -sp.Rational(15, 4) - z_s + gbar_s**2 / 6 - sp.Rational(4, 3) * gbar_s
            + (d1_s + d2_s) / 3 + (e1_s + e2_s) / 6 - (b1_s + b2_s)
        )
    )
    P_sq = p_phi**2 / r**2
    H_jd_ref = (
        sp.Rational(1, 2) * P_sq - Gp * M / r
        + eps**2 * (h1_1 * P_sq**2 + h1_4 * M * P_sq / r + h1_6 * M**2 / r**2)
        + eps**4 * (h2_1 * P_sq**3 + h2_5 * M * P_sq**2 / r + h2_8 * M**2 * P_sq / r**2 + h2_10 * M**3 / r**3)
    )
    H_our_st = H_red.subs(st_subs_abs)
    st_checks = {
        "mw2013_circular_eom_1pn_exact_zero": check_exact_zero(mw_res_1pn, "mw2013_1pn"),
        "mw2013_circular_eom_2pn_exact_zero": check_exact_zero(mw_res_2pn, "mw2013_2pn"),
        "jd2017_H_2PK_exact_hamiltonian_match": check_exact_zero(H_our_st - H_jd_ref, "jd2017_H"),
    }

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
    # GATE 4: Exact 1PN TAL regression against accepted verify_1pn_common_action.py
    # =========================================================================
    abs_1pn_keys = (c1_v4, c1_v2, c1_r2)
    abs_2pn_keys = (c2_v6, c2_v4r, c2_v2r2, c2_r3, c2_acc)
    abs_all_keys = abs_1pn_keys + abs_2pn_keys

    def chain_diff_e2(var):
        return sum(sp.diff(e2_A_abs, k) * sp.diff(tal_subs_abs[k], var) for k in abs_1pn_keys)

    def chain_diff_e4_2pn_only(var):
        # Exact for variables appearing exclusively in 2PN coefficients (bp, sig3, kppg, kpgg, dc_*)
        for k in abs_1pn_keys:
            if sp.diff(tal_subs_abs[k], var) != 0:
                raise AssertionError(f"{var} unexpectedly appeared in 1PN coeff {k}")
        return sum(sp.diff(e4_A_abs, k) * sp.diff(tal_subs_abs[k], var) for k in abs_2pn_keys)

    def eval_subs_limit(expr_abs, limit_map):
        red_map = {k: sp.cancel(v.subs(limit_map)) for k, v in tal_subs_abs.items()}
        return expr_abs.subs(red_map)

    d_e2_dsig2_1 = sp.cancel(chain_diff_e2(sig2_1))
    d_e2_dbe1 = sp.cancel(chain_diff_e2(be1))
    d_e2_dka1 = sp.cancel(chain_diff_e2(ka1))
    reg_1pn_checks = {
        "d_e2_d_sigma2_1_exact": check_exact_zero(
            d_e2_dsig2_1 - X2**3 / (12 * (1 + sig1)), "reg_1pn_sig2"
        ),
        "d_e2_d_beta_1_exact": check_exact_zero(
            d_e2_dbe1 - X2 * G**2 * q2**2 / (3 * G_eff**2 * (1 + sig1)), "reg_1pn_be1"
        ),
        "d_e2_d_kappa_1_exact": check_exact_zero(
            d_e2_dka1 - X2**2 * G * q2 / (3 * G_eff * (1 + sig1)), "reg_1pn_ka1"
        ),
        "e2_TAL_ST_limit_matches_e2_ST": check_exact_zero(
            eval_subs_limit(e2_A_abs, st_limit_subs) - e2_ST.subs({
                gbar_s: -2 * q1 * q2 / (1 + q1 * q2),
                b1_s: sp.Rational(1, 2) * be1 * q2**2 / (1 + q1 * q2)**2,
                b2_s: sp.Rational(1, 2) * be2 * q1**2 / (1 + q1 * q2)**2,
            }),
            "e2_TAL_ST_limit",
        ),
    }

    # =========================================================================
    # GATE 5: Pure Einstein-aether limit & exact 2PN open-parameter derivatives
    # =========================================================================
    pure_ea_subs = {
        q1: 0, q2: 0, be1: 0, be2: 0, bp1: 0, bp2: 0,
        ka1: 0, ka2: 0, kppg1: 0, kppg2: 0, kpgg1: 0, kpgg2: 0,
    }
    e2_pure_ea_tp = eval_subs_limit(e2_A_abs, {**pure_ea_subs, sig1: 0, sig2: 0, sig2_1: 0, sig2_2: 0})
    e2_ea_tp_expected = -sp.Rational(3, 4) - nu / 12 - sp.Rational(1, 3) * nu * (alpha1_ae - alpha2_ae)

    de4_dc2_v6 = sp.cancel(sp.diff(e4_A_abs, c2_v6))
    de4_dc2_v4r = sp.cancel(sp.diff(e4_A_abs, c2_v4r))
    de4_dc2_v2r2 = sp.cancel(sp.diff(e4_A_abs, c2_v2r2))
    de4_dc2_r3 = sp.cancel(sp.diff(e4_A_abs, c2_r3))

    de4_dbp1 = sp.cancel(chain_diff_e4_2pn_only(bp1))
    de4_dbp2 = sp.cancel(chain_diff_e4_2pn_only(bp2))
    de4_dsig3_1 = sp.cancel(chain_diff_e4_2pn_only(sig3_1))
    de4_dsig3_2 = sp.cancel(chain_diff_e4_2pn_only(sig3_2))
    de4_dkppg1 = sp.cancel(chain_diff_e4_2pn_only(kppg1))
    de4_dkpgg1 = sp.cancel(chain_diff_e4_2pn_only(kpgg1))

    pure_ea_checks = {
        "pure_ea_1pn_test_particle_ppn_match": check_exact_zero(
            e2_pure_ea_tp - e2_ea_tp_expected, "pure_ea_1pn_tp"
        ),
        "e4_TAL_ST_limit_matches_e4_ST": check_exact_zero(
            eval_subs_limit(e4_A_abs, st_limit_subs) - e4_ST.subs({
                gbar_s: -2 * q1 * q2 / (1 + q1 * q2),
                b1_s: sp.Rational(1, 2) * be1 * q2**2 / (1 + q1 * q2)**2,
                b2_s: sp.Rational(1, 2) * be2 * q1**2 / (1 + q1 * q2)**2,
                d1_s: q1**2 / (1 + q1 * q2)**2,
                d2_s: q2**2 / (1 + q1 * q2)**2,
                e1_s: bp1 * q2**3 / (1 + q1 * q2)**3,
                e2_s: bp2 * q1**3 / (1 + q1 * q2)**3,
                z_s: be1 * q1 * be2 * q2 / (1 + q1 * q2)**3,
            }),
            "e4_TAL_ST_limit",
        ),
        "e4_TAL_GR_limit_exact": check_exact_zero(
            eval_subs_limit(e4_A_abs, {**st_limit_subs, **pure_ea_subs}) - e4_GR_exact,
            "e4_TAL_GR_limit",
        ),
        "virial_de4_d_c2_v6_equals_minus_2": check_exact_zero(de4_dc2_v6 - (-2), "vir_v6"),
        "virial_de4_d_c2_v4r_equals_minus_2": check_exact_zero(de4_dc2_v4r - (-2), "vir_v4r"),
        "virial_de4_d_c2_v2r2_equals_minus_2": check_exact_zero(de4_dc2_v2r2 - (-2), "vir_v2r2"),
        "virial_de4_d_c2_r3_equals_minus_2": check_exact_zero(de4_dc2_r3 - (-2), "vir_r3"),
        "de4_d_betap1_exact": check_exact_zero(
            de4_dbp1 - (-sp.Rational(1, 3) * X2**2 * G**3 * q2**3 / (G_eff**3 * (1 + sig1))),
            "de4_dbp1",
        ),
        "de4_d_sigma3_1_exact": check_exact_zero(
            de4_dsig3_1 - (-sp.Rational(1, 24) * X2**5 / (1 + sig1)),
            "de4_dsig3_1",
        ),
        "de4_d_kppg1_exact": check_exact_zero(
            de4_dkppg1 - (-sp.Rational(1, 2) * X2**3 * G**2 * q2**2 / (G_eff**2 * (1 + sig1))),
            "de4_dkppg1",
        ),
        "de4_d_kpgg1_exact": check_exact_zero(
            de4_dkpgg1 - (-sp.Rational(1, 4) * X2**4 * G * q2 / (G_eff * (1 + sig1))),
            "de4_dkpgg1",
        ),
    }

    # =========================================================================
    # GATE 7: SPA GW phase 2PN conservative coupling verification
    # =========================================================================
    e2_p, e4_p, p2_p, p4_p = sp.symbols("e2_p e4_p p2_p p4_p", real=True)
    B_p, b2_p, b4_p = sp.symbols("B_p b2_p b4_p", real=True)
    P_br = B_p * v_sym**(-2) * (1 + b2_p * v_sym**2 + b4_p * v_sym**4) + (1 + p2_p * v_sym**2 + p4_p * v_sym**4)
    ratio_spa = (1 + 2 * e2_p * v_sym**2 + 3 * e4_p * v_sym**4) / P_br
    ratio_B0 = sp.series(ratio_spa.subs(B_p, 0), v_sym, 0, 6).removeO()
    ratio_B1 = sp.series(sp.diff(ratio_spa, B_p).subs(B_p, 0), v_sym, 0, 6).removeO()

    def phi_c(expr, n):
        return sp.cancel(sp.Rational(40, (n - 8) * (n - 5)) * sp.expand(expr).coeff(v_sym, n))

    phi4_B0 = phi_c(ratio_B0, 4)
    phi2_B1 = phi_c(ratio_B1, 2)
    spa_checks = {
        "d_phi4_B0_d_e4_equals_30": check_exact_zero(sp.diff(phi4_B0, e4_p) - 30, "d_phi4_de4"),
        "d_phi2_B1_d_e4_equals_minus_20_over_3": check_exact_zero(
            sp.diff(phi2_B1, e4_p) - (-sp.Rational(20, 3)), "d_phi2_B1_de4"
        ),
    }

    return {
        "wl_dc_checks": wl_dc_checks,
        "route_checks": route_checks,
        "gr_checks": gr_checks,
        "st_checks": st_checks,
        "reg_1pn_checks": reg_1pn_checks,
        "pure_ea_checks": pure_ea_checks,
        "spa_checks": spa_checks,
        "expressions": {
            "K6_body_A": wl_pack["K6_gen"],
            "dv1_1pn_cm_shift_abstract": dv1_sol,
            "e2_ST": e2_ST,
            "e4_ST": e4_ST,
            "rho1_ST": rho1_ST,
            "rho2_ST": rho2_ST,
            "e2_A_abs": e2_A_abs,
            "e4_A_abs": e4_A_abs,
            "rho1_A_abs": rho1_A,
            "rho2_A_abs": rho2_A,
            "de4_dbp1": de4_dbp1,
            "de4_dbp2": de4_dbp2,
            "de4_dsig3_1": de4_dsig3_1,
            "de4_dsig3_2": de4_dsig3_2,
            "de4_dkppg1": de4_dkppg1,
            "de4_dkpgg1": de4_dkpgg1,
            "phi4_B0": phi4_B0,
        },
        "symbols": {
            "G": G, "c1": c1, "c2": c2, "c14": c14, "X2": X2,
            "sig1": sig1, "sig2": sig2, "sig2_1": sig2_1, "sig2_2": sig2_2,
            "sig3_1": sig3_1, "sig3_2": sig3_2,
            "q1": q1, "q2": q2, "be1": be1, "be2": be2, "bp1": bp1, "bp2": bp2,
            "ka1": ka1, "ka2": ka2, "kppg1": kppg1, "kppg2": kppg2, "kpgg1": kpgg1, "kpgg2": kpgg2,
            "dc_v4r": dc_v4r, "dc_v2r2": dc_v2r2, "dc_r3": dc_r3,
            "tal_subs_abs": tal_subs_abs,
            "abs_keys": abs_all_keys,
        },
    }


def evaluate_benchmarks(dyn_pack):
    """Gate 8: Numerical benchmark evaluation on accepted SGR v3 v2 multi-star parameters."""
    sym = dyn_pack["symbols"]
    ex = dyn_pack["expressions"]

    arg_syms = (
        sym["G"], sym["c1"], sym["c2"], sym["c14"], sym["X2"],
        sym["sig1"], sym["sig2"], sym["sig2_1"], sym["sig2_2"],
        sym["sig3_1"], sym["sig3_2"],
        sym["q1"], sym["q2"], sym["be1"], sym["be2"], sym["bp1"], sym["bp2"],
        sym["ka1"], sym["ka2"], sym["kppg1"], sym["kppg2"], sym["kpgg1"], sym["kpgg2"],
        sym["dc_v4r"], sym["dc_v2r2"], sym["dc_r3"],
    )

    abs_keys = sym["abs_keys"]
    tal_map = sym["tal_subs_abs"]
    abs_args_syms = (sym["X2"],) + abs_keys

    # Two-stage exact composition: evaluate abstract coefficients, then plug into abstract formulas
    f_abs_coeffs = [sp.lambdify(arg_syms, tal_map[k], "math") for k in abs_keys]
    f_e2_abs = sp.lambdify(abs_args_syms, ex["e2_A_abs"], "math")
    f_e4_abs = sp.lambdify(abs_args_syms, ex["e4_A_abs"], "math")
    f_rho1_abs = sp.lambdify(abs_args_syms, ex["rho1_A_abs"], "math")
    f_rho2_abs = sp.lambdify(abs_args_syms, ex["rho2_A_abs"], "math")

    # Exact chain-rule partial derivatives w.r.t. sigma2_1, sigma2_2:
    f_de4_dabs = [sp.lambdify(abs_args_syms, sp.diff(ex["e4_A_abs"], k), "math") for k in abs_keys]
    f_dabs_dsig2_1 = [sp.lambdify(arg_syms, sp.diff(tal_map[k], sym["sig2_1"]), "math") for k in abs_keys]
    f_dabs_dsig2_2 = [sp.lambdify(arg_syms, sp.diff(tal_map[k], sym["sig2_2"]), "math") for k in abs_keys]

    def eval_abs_tuple(args):
        return (args[4],) + tuple(fn(*args) for fn in f_abs_coeffs)

    def f_e2(*args):
        return f_e2_abs(*eval_abs_tuple(args))

    def f_e4(*args):
        return f_e4_abs(*eval_abs_tuple(args))

    def f_rho1(*args):
        return f_rho1_abs(*eval_abs_tuple(args))

    def f_rho2(*args):
        return f_rho2_abs(*eval_abs_tuple(args))

    def f_de4_dsig2_1(*args):
        at = eval_abs_tuple(args)
        return sum(df(*at) * dc(*args) for df, dc in zip(f_de4_dabs, f_dabs_dsig2_1))

    def f_de4_dsig2_2(*args):
        at = eval_abs_tuple(args)
        return sum(df(*at) * dc(*args) for df, dc in zip(f_de4_dabs, f_dabs_dsig2_2))

    f_de4_dbp1 = sp.lambdify(arg_syms, ex["de4_dbp1"], "math")
    f_de4_dbp2 = sp.lambdify(arg_syms, ex["de4_dbp2"], "math")
    f_de4_dsig3_1 = sp.lambdify(arg_syms, ex["de4_dsig3_1"], "math")
    f_de4_dsig3_2 = sp.lambdify(arg_syms, ex["de4_dsig3_2"], "math")
    f_de4_dkppg1 = sp.lambdify(arg_syms, ex["de4_dkppg1"], "math")
    f_de4_dkpgg1 = sp.lambdify(arg_syms, ex["de4_dkpgg1"], "math")

    binaries = [
        ("G2_hc0.25 + G2_hc0.25", "G2_hc0.25", "G2_hc0.25"),
        ("G2_hc0.25 + G1p8_hc0.20", "G2_hc0.25", "G1p8_hc0.20"),
        ("G1p8_hc0.20 + G1p8_hc0.20", "G1p8_hc0.20", "G1p8_hc0.20"),
    ]

    cp = SGR_COUPLINGS
    results = []
    for label, k1, k2 in binaries:
        s1 = SGR_STARS[k1]
        s2 = SGR_STARS[k2]
        # Inertial mass m_A = m_A^0 * (1 + sigma_A), reduced scalar charge q_A = alpha_A / (1 + sigma_A)
        m1_I = s1["m0_Msun"] * (1.0 + s1["sigma"])
        m2_I = s2["m0_Msun"] * (1.0 + s2["sigma"])
        X1_v = m1_I / (m1_I + m2_I)
        X2_v = m2_I / (m1_I + m2_I)
        nu_v = X1_v * X2_v
        q1_v = s1["alpha"] / (1.0 + s1["sigma"])
        q2_v = s2["alpha"] / (1.0 + s2["sigma"])

        # Open parameters set to 0 ONLY for the explicitly labeled closed-sector evaluation:
        args = (
            cp["G"], cp["c1"], cp["c2"], cp["c14"], X2_v,
            s1["sigma"], s2["sigma"], s1["sigma2"], s2["sigma2"],
            0.0, 0.0,
            q1_v, q2_v, s1["beta"], s2["beta"], 0.0, 0.0,
            s1["kappa"], s2["kappa"], 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0,
        )

        e2_gr = -0.75 - nu_v / 12.0
        e4_gr = -27.0 / 8.0 + (19.0 / 8.0) * nu_v - (nu_v**2) / 24.0
        rho1_gr = -1.0 + nu_v / 3.0

        e2_val = ensure_finite(f_e2(*args), f"{label}:e2_TAL")
        e4_val = ensure_finite(f_e4(*args), f"{label}:e4_TAL_closed")
        rho1_val = ensure_finite(f_rho1(*args), f"{label}:rho1_TAL")
        rho2_val = ensure_finite(f_rho2(*args), f"{label}:rho2_TAL_closed")

        # Also evaluate pure-GR rho2 for Delta_rho2
        args_gr = (
            1.0, 1.0, 1.0, 0.0, X2_v,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0,
        )
        rho2_gr = ensure_finite(f_rho2(*args_gr), f"{label}:rho2_GR")

        # Separate sigma2 contribution inside closed-sector Delta_e4
        args_no_sig2 = list(args)
        args_no_sig2[7] = 0.0
        args_no_sig2[8] = 0.0
        e4_no_sig2 = ensure_finite(f_e4(*args_no_sig2), f"{label}:e4_no_sig2")
        de4_from_sig2 = ensure_finite(e4_val - e4_no_sig2, f"{label}:de4_from_sig2")

        row = {
            "binary": label,
            "star_1": k1,
            "star_2": k2,
            "X1": ensure_finite(X1_v, "X1"),
            "X2": ensure_finite(X2_v, "X2"),
            "nu": ensure_finite(nu_v, "nu"),
            "q1": ensure_finite(q1_v, "q1"),
            "q2": ensure_finite(q2_v, "q2"),
            "e2_GR": ensure_finite(e2_gr, "e2_GR"),
            "e2_TAL": e2_val,
            "Delta_e2_TAL": ensure_finite(e2_val - e2_gr, "Delta_e2_TAL"),
            "e4_GR": ensure_finite(e4_gr, "e4_GR"),
            "e4_TAL_closed_sector": e4_val,
            "Delta_e4_TAL_closed_sector": ensure_finite(e4_val - e4_gr, "Delta_e4_TAL_closed"),
            "Delta_e4_from_sigma2_alone": de4_from_sig2,
            "rho1_GR_harmonic": ensure_finite(rho1_gr, "rho1_GR"),
            "rho1_TAL_harmonic": rho1_val,
            "Delta_rho1_TAL_harmonic": ensure_finite(rho1_val - rho1_gr, "Delta_rho1"),
            "rho2_GR_harmonic": rho2_gr,
            "rho2_TAL_closed_sector_harmonic": rho2_val,
            "Delta_rho2_TAL_closed_sector_harmonic": ensure_finite(rho2_val - rho2_gr, "Delta_rho2"),
            "partial_derivatives_Delta_e4": {
                "d_Delta_e4_d_sigma2_1": ensure_finite(f_de4_dsig2_1(*args), "de4_dsig2_1"),
                "d_Delta_e4_d_sigma2_2": ensure_finite(f_de4_dsig2_2(*args), "de4_dsig2_2"),
                "d_Delta_e4_d_betap_1": ensure_finite(f_de4_dbp1(*args), "de4_dbp1"),
                "d_Delta_e4_d_betap_2": ensure_finite(f_de4_dbp2(*args), "de4_dbp2"),
                "d_Delta_e4_d_sigma3_1": ensure_finite(f_de4_dsig3_1(*args), "de4_dsig3_1"),
                "d_Delta_e4_d_sigma3_2": ensure_finite(f_de4_dsig3_2(*args), "de4_dsig3_2"),
                "d_Delta_e4_d_kppg_1": ensure_finite(f_de4_dkppg1(*args), "de4_dkppg1"),
                "d_Delta_e4_d_kpgg_1": ensure_finite(f_de4_dkpgg1(*args), "de4_dkpgg1"),
                "d_Delta_e4_d_Delta_c2_v4r_ae_bulk": -2.0,
                "d_Delta_e4_d_Delta_c2_v2r2_ae_bulk": -2.0,
                "d_Delta_e4_d_Delta_c2_r3_ae_bulk": -2.0,
            },
        }
        results.append(row)

    return results


def build_provenance_ledger():
    """Structured item-by-item provenance ledger distinguishing 4D-derived terms,
    published 2PN harmonic-gauge matched terms, and open parameterized 2PN terms."""
    return [
        {
            "id": "T01_L0_L1_TAL",
            "sector": "0PN + 1PN conservative TAL Lagrangian (metric + scalar + c_13=0 aether)",
            "status": "derived_from_4d_action_in_script",
            "gauge_and_convention": "Harmonic/PN gauge, c=1, signature (-,+,+,+), inertial mass m_A = m_A^0(1+sigma_A), q_A = alpha_A/(1+sigma_A)",
            "reference": "Exact match to accepted 1PN EIH package (verify_1pn_common_action.py, 2026-12-24)",
        },
        {
            "id": "T02_L1x1_cross_and_CM_shift",
            "sector": "2PN quadratic 1PNx1PN cross-couplings (rho_1^2, rho_1*L_1) and 1PN CM velocity shift dv_cm^(1PN)",
            "status": "derived_from_4d_action_in_script",
            "gauge_and_convention": "Exact perturbative circular-orbit reduction from L_0 + eps^2 L_1^TAL with P_tot = 0 at O(eps^2)",
            "reference": "Derived directly in this script from accepted L_0 + L_1^TAL",
        },
        {
            "id": "T03_Delta_L2PN_worldline_pp",
            "sector": "2PN O(eps^6) worldline expansion of -m_A(phi_A, gamma_A) dtau_A/dt minus G_eff-dressed ST worldline (K_A^(6) and sigma_A, sigma_A^(2), sigma_A^(3), kappa_A, kppg_A, kpgg_A couplings)",
            "status": "derived_from_4d_action_in_script",
            "gauge_and_convention": "Static 1PN harmonic worldline metric -g_00 = 1 - 2U + 2U^2, g_ij = (1+2U)delta_ij, u_0 = -sqrt(-g_00); zero double counting verified symbolically (dL6_pp|_ST == 0, d(dL6_pp)/d(betap_A) == 0)",
            "reference": "Derived directly in this script from the adiabatic point-particle skeleton action",
        },
        {
            "id": "T04_contact_transform_Ostrogradsky",
            "sector": "2PN harmonic-gauge acceleration-term reduction (L_2,acc) via contact transformation delta_r = +(1/8)(7+4*gbar_TAL)*G_eff*M*nu*r^2*Omega^2",
            "status": "derived_from_4d_action_in_script",
            "gauge_and_convention": "Harmonic-gauge circular-orbit Ostrogradsky EL (Route A) matched to contact-transformed canonical 2PN Hamiltonian H(r, p_phi) (Route B); internal dynamical consistency only, not an independent 4D field elimination",
            "reference": "Damour-Schaefer / Julie-Deruelle (2017) contact transformation verified symbolically in this script",
        },
        {
            "id": "T05_L2PN_GR_harmonic",
            "sector": "2PN GR two-body metric Lagrangian (including nonlinear 2PN bulk metric Fokker integrals)",
            "status": "matched_published_2pn_harmonic_result",
            "gauge_and_convention": "Harmonic coordinates, circular-orbit limit reproducing e_4^GR = -27/8 + 19*nu/8 - nu^2/24 and j_4^GR = -e_4^GR with 0 residual",
            "reference": "Damour & Deruelle (1981); Blanchet, Faye & Ponsot (1998), PRD 58, 124002",
        },
        {
            "id": "T06_L2PN_ST_harmonic_dressed",
            "sector": "2PN Einstein-frame massless scalar-tensor Lagrangian (gbar_TAL, bA_TAL, dA_TAL, eA_TAL, z_TAL)",
            "status": "matched_published_2pn_harmonic_result",
            "gauge_and_convention": "Einstein-frame harmonic gauge (S_phi = -2 g^{mu nu} d_mu phi d_nu phi / (16 pi G)); exact DEF <-> MW2013 dictionary verified against MW2013 Eq. (5a)-(5b) and JD2017 Appendix C H_2PK with 0 residual",
            "reference": "Mirshekari & Will (2013), PRD 87, 084070; Julie & Deruelle (2017), PRD 95, 124054",
        },
        {
            "id": "T07_third_order_sensitivities",
            "sector": "Uncomputed 3rd-order adiabatic stellar sensitivities: betap_A (beta'_A), sigma3_A (sigma_A^(3)), kppg_A (kappa_A^(phi phi gamma)), kpgg_A (kappa_A^(phi gamma gamma))",
            "status": "open_parameterized_unclosed_2pn_term",
            "gauge_and_convention": "Kept as explicit symbolic parameters with exact proven partial derivatives d(e_4)/d(...) in the analytical formula; set to 0 only in the explicitly labeled closed-sector numerical column",
            "reference": "Requires 3rd-order stellar BVP / perturbed-star calculation (not yet computed)",
        },
        {
            "id": "T08_nonlinear_2pn_aether_bulk_fokker",
            "sector": "Unclosed O(c_i) 2PN nonlinear Einstein-aether bulk Fokker integrals (O(eps^8) cubic aether-metric/aether-aether bulk self-interactions and 2PN w_i, h_i, Psi bulk fields)",
            "status": "open_parameterized_unclosed_2pn_term",
            "gauge_and_convention": "Explicitly parameterized on circular orbits by Delta_c2_v4r_ae_bulk, Delta_c2_v2r2_ae_bulk, Delta_c2_r3_ae_bulk (all vanish identically at c_1=c_2=c_14=0; exact virial derivative d(e_4)/d(Delta_c2) = -2)",
            "reference": "Requires 4D O(eps^8) Einstein-aether bulk Fokker integration (not yet closed in literature or this script)",
        },
    ]


def write_failure_json(error_type: str, error_message: str, runtime_s: float) -> None:
    payload = {
        "model": "TAL_2PN_EIH_conservative_circular_2026-12-26",
        "license": "CC BY-NC 4.0 International — (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
        "all_passed": False,
        "runtime_seconds": round(runtime_s, 3),
        "error": {"type": error_type, "message": error_message},
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    t0 = time.time()
    try:
        wl_pack = build_worldline_2pn_expansion()
        dyn_pack = derive_tal_2pn_circular_dynamics(wl_pack)
        benchmarks = evaluate_benchmarks(dyn_pack)

        gate_groups = {
            "gate1_worldline_2pn_and_zero_double_counting": {
                **wl_pack["checks"],
                **dyn_pack["wl_dc_checks"],
            },
            "gate2_gr_2pn_limit": dyn_pack["gr_checks"],
            "gate3_scalar_tensor_2pn_mw2013_jd2017": dyn_pack["st_checks"],
            "gate4_1pn_tal_regression": dyn_pack["reg_1pn_checks"],
            "gate5_pure_ea_and_2pn_open_derivatives": dyn_pack["pure_ea_checks"],
            "gate6_two_route_internal_consistency_and_first_law": dyn_pack["route_checks"],
            "gate7_spa_2pn_phase_coupling": dyn_pack["spa_checks"],
        }

        total_sym_checks = sum(len(g) for g in gate_groups.values())
        passed_sym_checks = sum(sum(1 for v in g.values() if v is True) for g in gate_groups.values())
        all_sym_passed = (passed_sym_checks == total_sym_checks)
        all_passed = bool(all_sym_passed and len(benchmarks) == 3)

        ex = dyn_pack["expressions"]
        payload = {
            "model": "TAL_2PN_EIH_conservative_circular_2026-12-26",
            "license": "CC BY-NC 4.0 International — (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X)",
            "all_passed": all_passed,
            "runtime_seconds": round(time.time() - t0, 3),
            "methodological_scope": {
                "internal_dynamical_consistency_note": (
                    "Gate 6 (Route A Ostrogradsky Euler-Lagrange vs. Route B contact-transformed "
                    "canonical 2PN Hamiltonian + First Law dE/dx = omega dJ/dx) verifies internal "
                    "dynamical consistency starting from the same 2PN reduced Lagrangian. "
                    "It is NOT an independent 4D bulk field-elimination proof."
                ),
                "closed_vs_open_scope": (
                    "Closed sectors: exact 0PN+1PN TAL, exact 1PNx1PN cross-couplings and 1PN CM shift, "
                    "exact 2PN GR harmonic-gauge sector, exact 2PN Einstein-frame ST harmonic-gauge sector "
                    "(Mirshekari-Will 2013 / Julie-Deruelle 2017), and exact O(eps^6) TAL worldline "
                    "expansion (K_A^(6) and sigma_A, sigma_A^(2), kappa_A couplings). "
                    "Explicitly open/parameterized sectors: 3rd-order stellar sensitivities "
                    "(betap_A, sigma3_A, kppg_A, kpgg_A) and O(c_i) nonlinear 2PN Einstein-aether "
                    "bulk Fokker integrals (Delta_c2_v4r_ae_bulk, Delta_c2_v2r2_ae_bulk, Delta_c2_r3_ae_bulk)."
                ),
                "nonzero_denominator_conditions": [
                    "1 - c14/2 != 0",
                    "c1 != 0",
                    "c2 != 0",
                    "1 + sigma_1 != 0",
                    "1 + sigma_2 != 0",
                    "G_eff = G_E/((1+sigma_1)(1+sigma_2)) + G*q1*q2 != 0",
                    "M != 0",
                    "X1 = 1 - X2 != 0",
                    "X2 != 0",
                ],
                "sgr_v2_benchmark_source_sha256": SGR_V2_BENCHMARK_SHA256,
            },
            "provenance_ledger": build_provenance_ledger(),
            "symbolic_gates_summary": {
                "passed_checks": passed_sym_checks,
                "total_checks": total_sym_checks,
                "all_symbolic_passed": all_sym_passed,
                "by_gate": {
                    k: {"passed": sum(1 for v in g.values() if v is True), "total": len(g)}
                    for k, g in gate_groups.items()
                },
            },
            "symbolic_gates": gate_groups,
            "exact_symbolic_formulas": {
                "K_A_6_kinetic": str(ex["K6_body_A"]),
                "K_A_6_kinetic_latex": sp.latex(ex["K6_body_A"]),
                "dv_cm_1pn_abstract": str(ex["dv1_1pn_cm_shift_abstract"]),
                "e2_ST_exact": str(ex["e2_ST"]),
                "e4_ST_exact": str(ex["e4_ST"]),
                "rho1_ST_harmonic_exact": str(ex["rho1_ST"]),
                "rho2_ST_harmonic_exact": str(ex["rho2_ST"]),
                "e2_TAL_abstract": str(ex["e2_A_abs"]),
                "e4_TAL_abstract": str(ex["e4_A_abs"]),
                "d_e4_TAL_d_betap_1": str(ex["de4_dbp1"]),
                "d_e4_TAL_d_sigma3_1": str(ex["de4_dsig3_1"]),
                "d_e4_TAL_d_kppg_1": str(ex["de4_dkppg1"]),
                "d_e4_TAL_d_kpgg_1": str(ex["de4_dkpgg1"]),
                "d_e4_TAL_d_Delta_c2_ae_bulk": "-2",
                "phi4_B0_spa": str(ex["phi4_B0"]),
            },
            "benchmark_numerical_evaluations": benchmarks,
        }

        OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        if not all_passed:
            return 1
        print(
            f"TAL 2PN EIH PASSED: {passed_sym_checks}/{total_sym_checks} symbolic checks, "
            f"{len(benchmarks)} benchmark binaries, runtime={payload['runtime_seconds']:.3f}s"
        )
        return 0
    except Exception as exc:
        write_failure_json(type(exc).__name__, str(exc), time.time() - t0)
        return 1


if __name__ == "__main__":
    sys.exit(main())
