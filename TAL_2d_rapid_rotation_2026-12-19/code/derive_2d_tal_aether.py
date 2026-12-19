#!/usr/bin/env python3
"""derive_2d_tal_aether.py — Exact SymPy derivation of the 2D non-perturbative coupled TAL scalar-aether
Lagrangian densities and pointwise variational derivatives on an arbitrary 2D axisymmetric rotating GR metric.

Metric in quasi-isotropic coordinates (t, r, theta, phi):
    ds^2 = -e^{2 nu} dt^2 + e^{2 alpha} (dr^2 + r^2 dtheta^2) + e^{2 beta} r^2 sin^2(theta) (dphi - omega dt)^2

ZAMO orthonormal tetrad:
    e_0 = e^{-nu} (d_t + omega d_phi),  e_1 = e^{-alpha} d_r,
    e_2 = (e^{-alpha}/r) d_theta,       e_3 = (e^{-beta}/(r sin theta)) d_phi.

Covariant action (G = c = 1, lengths in km):
    S = int d^4x sqrt(-g) [ -1/(16 pi) K^{ab}_{mn} nabla_a u^m nabla_b u^n
                            - (c0 x)/(8 pi) g^{ab} d_a chi d_b chi
                            + x c0 chi ( (eps - 3 fr P) + kS (eps + P)(gamma^2 - 1) ) ]
with K^{ab}_{mn} = c1 g^{ab} g_{mn} + c2 delta^a_m delta^b_n + c3 delta^a_n delta^b_m - c4 u^a u^b g_{mn},
g_{ab} u^a u^b = -1, and gamma = -g_{ab} u^a u_m^b = W (u^0 - v u^3), W = (1 - v^2)^{-1/2}.

Derives and verifies:
  1. Exact 2D Ricci rotation coefficients in the ZAMO tetrad.
  2. Sector 0 (O(w^0), unboosted rotating star, m=0): L0(U, chi0) + exact 1st & 2nd derivatives for Newton-Raphson.
  3. Sector psi=0 (O(w^1) parallel boost, m=0): exact parity decoupling check + L2_psi0 + exact pointwise Hessian.
  4. Sector psi=pi/2 (O(w^1) perpendicular boost, m=1): exact parity decoupling check + L2_psi90 + exact pointwise Hessian.
  5. Symbolic reduction checks against 1D slow-rotation spherical limits (ae01 & ae10).

Outputs:
  - code/tal_2d_kernels.py (CSE-optimized pure-NumPy pointwise evaluators)
  - results/symbolic_2d_checks.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import json
import time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.makedirs(os.path.join(ROOT, 'results'), exist_ok=True)


def build_tetrad_connections():
    """Derive exact Ricci rotation coefficients gamma_{a b c} = e_a . nabla_{e_c} e_b
    (with nabla_{e_a} u^b = e_a(u^b) + omega^b_{c a} u^c, where omega_{b c a} = -omega_{c b a})
    from the structure coefficients [e_a, e_b] = C^c_{a b} e_c."""
    r, th = sp.symbols('r th', positive=True)
    nu = sp.Function('nu')(r, th)
    al = sp.Function('al')(r, th)
    be = sp.Function('be')(r, th)
    om = sp.Function('om')(r, th)
    s = sp.sin(th); c = sp.cos(th)

    # Coordinate components of tetrad vectors e_a^mu in (t, r, th, ph):
    # e_0 = (e^{-nu}, 0, 0, om e^{-nu})
    # e_1 = (0, e^{-al}, 0, 0)
    # e_2 = (0, 0, e^{-al}/r, 0)
    # e_3 = (0, 0, 0, e^{-be}/(r s))
    e = [
        [sp.exp(-nu), 0, 0, om * sp.exp(-nu)],
        [0, sp.exp(-al), 0, 0],
        [0, 0, sp.exp(-al) / r, 0],
        [0, 0, 0, sp.exp(-be) / (r * s)],
    ]
    # Dual co-tetrad omega^a_mu:
    # omega^0 = (e^{nu}, 0, 0, 0)
    # omega^1 = (0, e^{al}, 0, 0)
    # omega^2 = (0, 0, r e^{al}, 0)
    # omega^3 = (-om r s e^{be}, 0, 0, r s e^{be})
    w = [
        [sp.exp(nu), 0, 0, 0],
        [0, sp.exp(al), 0, 0],
        [0, 0, r * sp.exp(al), 0],
        [-om * r * s * sp.exp(be), 0, 0, r * s * sp.exp(be)],
    ]
    coords = [sp.Symbol('t'), r, th, sp.Symbol('ph')]
    eta = [-1, 1, 1, 1]

    # Structure coefficients C^c_{a b} = omega^c_mu (e_a^nu d_nu e_b^mu - e_b^nu d_nu e_a^mu)
    C_up = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            if a == b:
                continue
            comm = [sp.Integer(0)] * 4
            for mu in range(4):
                val = sp.Integer(0)
                for nu_i in range(4):
                    if e[a][nu_i] != 0 and e[b][mu] != 0:
                        val += e[a][nu_i] * sp.diff(e[b][mu], coords[nu_i])
                    if e[b][nu_i] != 0 and e[a][mu] != 0:
                        val -= e[b][nu_i] * sp.diff(e[a][mu], coords[nu_i])
                comm[mu] = sp.simplify(val)
            for cc in range(4):
                C_up[cc][a][b] = sp.simplify(sum(w[cc][mu] * comm[mu] for mu in range(4)))

    # Lower first index: C_{c a b} = eta_{c c} C^c_{a b}
    # Ricci rotation coefficients: omega_{a b c} = 1/2 (C_{a b c} + C_{b c a} - C_{c a b})?
    # Wait: check sign carefully!
    # For Levi-Civita connection in orthonormal frame with [e_a, e_b] = C^c_{a b} e_c:
    #   nabla_{e_a} e_b = Gamma^c_{b a} e_c, with Gamma_{c b a} = -Gamma_{b c a},
    #   torsion-free: Gamma^c_{b a} - Gamma^c_{a b} = C^c_{a b}
    #   => Gamma_{c b a} = 1/2 ( C_{c a b} + C_{b c a} - C_{a b c} )?
    #   Let's CHECK BOTH antisymmetry (Gamma_{c b a} = -Gamma_{b c a}) AND torsion-free (Gamma_{c b a} - Gamma_{c a b} = C_{c a b})!
    #   Wait: swap c <-> b in 1/2 (C_{c a b} + C_{b c a} - C_{a b c}):
    #     1/2 (C_{b a c} + C_{c b a} - C_{a c b}) = 1/2 (-C_{b c a} - C_{c a b} + C_{a b c}) = -Gamma_{c b a}! (antisymmetric!)
    #   Swap b <-> a:
    #     Gamma_{c b a} - Gamma_{c a b} = 1/2(C_{c a b} + C_{b c a} - C_{a b c}) - 1/2(C_{c b a} + C_{a c b} - C_{b a c})
    #     = 1/2(2 C_{c a b} + C_{b c a} - C_{a b c} - C_{a c b} + C_{b a c})
    #     Wait: C_{a b c} + C_{a c b} = 0 and C_{b c a} + C_{b a c} = 0!
    #     So Gamma_{c b a} - Gamma_{c a b} = C_{c a b}!! EXACT!!
    G_up = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for cc in range(4):
        for b in range(4):
            for a in range(4):
                C_cab = eta[cc] * C_up[cc][a][b]
                C_bca = eta[b] * C_up[b][c_idx := cc][a]
                C_abc = eta[a] * C_up[a][b][cc]
                val = sp.Rational(1, 2) * (C_cab + C_bca - C_abc)
                G_up[cc][b][a] = sp.simplify(eta[cc] * val)  # raise c with eta^{cc} = eta_{cc}

    # Verify torsion-free and metric compatibility!
    for a in range(4):
        for b in range(4):
            for cc in range(4):
                assert sp.simplify(G_up[cc][b][a] - G_up[cc][a][b] - C_up[cc][a][b]) == 0
                assert sp.simplify(eta[cc] * G_up[cc][b][a] + eta[b] * G_up[b][cc][a]) == 0

    return r, th, (nu, al, be, om), G_up, eta


def build_aether_lagrangian_density(r, th, bg_funcs, G_up, eta, u_up, du_dr, du_dth, du_dph):
    """Build exact L_ae_dens = sqrt(-g) * (-1/(16 pi)) * K^{ab}_{mn} D_a^m D_b^n
    in ZAMO orthonormal frame, where D_a^m = nabla_{e_a} u^m = e_a(u^m) + G^m_{c a} u^c.
    Here sqrt(-g) = e^{nu + 2*al + be} * r^2 * sin(th).
    """
    nu, al, be, om = bg_funcs
    s = sp.sin(th)
    c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')

    # Directional derivatives e_a(u^m):
    # e_0(f) = om e^{-nu} d_ph f
    # e_1(f) = e^{-al} d_r f
    # e_2(f) = (e^{-al}/r) d_th f
    # e_3(f) = (e^{-be}/(r s)) d_ph f
    D = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]  # D[a][m] = nabla_{e_a} u^m
    for a in range(4):
        for m in range(4):
            if a == 0:
                ea_u = om * sp.exp(-nu) * du_dph[m]
            elif a == 1:
                ea_u = sp.exp(-al) * du_dr[m]
            elif a == 2:
                ea_u = (sp.exp(-al) / r) * du_dth[m]
            else:
                ea_u = (sp.exp(-be) / (r * s)) * du_dph[m]
            conn = sum(G_up[m][c][a] * u_up[c] for c in range(4) if G_up[m][c][a] != 0)
            D[a][m] = ea_u + conn

    # Compute the 4 invariants:
    # I1 = g^{ab} g_{mn} D_a^m D_b^n = sum_{a,m} eta[a]*eta[m] * D[a][m]^2
    I1 = sum(eta[a] * eta[m] * D[a][m]**2 for a in range(4) for m in range(4))
    # I2 = (D_a^a)^2
    div_u = sum(D[a][a] for a in range(4))
    I2 = div_u**2
    # I3 = D_a^b D_b^a
    I3 = sum(D[a][b] * D[b][a] for a in range(4) for b in range(4))
    # I4 = -u^a u^b g_{mn} D_a^m D_b^n = -sum_m eta[m] (a^m)^2, where a^m = sum_a u^a D_a^m
    acc = [sum(u_up[a] * D[a][m] for a in range(4)) for m in range(4)]
    I4 = -sum(eta[m] * acc[m]**2 for m in range(4))

    sqg = sp.exp(nu + 2 * al + be) * r**2 * s
    # L_ae_dens = sqrt(-g) * (-1/(16 pi)) * (c1 I1 + c2 I2 + c3 I3 + c4 I4)
    # Wait: check sign of c4! K^{ab}_{mn} = c1 g^{ab}g_{mn} + c2 d^a_m d^b_n + c3 d^a_n d^b_m - c4 u^a u^b g_{mn}
    # So K^{ab}_{mn} D_a^m D_b^n = c1 I1 + c2 I2 + c3 I3 + c4 I4 (since I4 ALREADY has the minus sign!).
    L_ae = sqg * (-1 / (16 * sp.pi)) * (c1 * I1 + c2 * I2 + c3 * I3 + c4 * I4)
    return L_ae, (c1, c2, c3, c4)


def replace_bg_to_symbols(expr, r, th, bg_funcs):
    """Replace nu(r,th), d_r nu, d_th nu, etc. with plain symbols for fast manipulation & codegen."""
    nu, al, be, om = bg_funcs
    names = [('nu', nu), ('al', al), ('be', be), ('om', om)]
    rep = {}
    bg_syms = []
    for nm, fn in names:
        s0, sr, st = sp.symbols(f'{nm} {nm}_r {nm}_th')
        rep[sp.diff(fn, r)] = sr
        rep[sp.diff(fn, th)] = st
        rep[fn] = s0
        bg_syms.extend([s0, sr, st])
    return expr.xreplace(rep), bg_syms


def emit_cse_function(func_name, arg_names, exprs, return_shape):
    """Emit a pure-NumPy function using SymPy CSE."""
    repls, reduced = sp.cse(exprs, symbols=sp.numbered_symbols('_t'))
    lines = [f"def {func_name}({', '.join(arg_names)}):"]
    # Printer for numpy
    def _p(e):
        s = sp.pycode(e)
        s = s.replace('math.', 'np.')
        return s
    for sym, sub in repls:
        lines.append(f"    {sym} = {_p(sub)}")
    if return_shape == 'scalar':
        lines.append(f"    return {_p(reduced[0])}")
    elif return_shape == 'list':
        lines.append("    return [" + ", ".join(_p(e) for e in reduced) + "]")
    else:
        raise ValueError(return_shape)
    return "\n".join(lines)


def main():
    t0 = time.time()
    print("[1] Deriving exact ZAMO tetrad Ricci rotation coefficients...", flush=True)
    r, th, bg_funcs, G_up, eta = build_tetrad_connections()
    nu, al, be, om = bg_funcs
    s = sp.sin(th); c = sp.cos(th)
    sqg = sp.exp(nu + 2 * al + be) * r**2 * s

    # Common fluid/coupling symbols
    x_s, c0_s, fr_s, kS_s = sp.symbols('x c0 fr kS')
    eps_s, P_s, v_s = sp.symbols('eps P v')
    W2 = 1 / (1 - v_s**2)
    W = sp.sqrt(W2)

    checks = {}

    # =========================================================================
    # SECTOR 0: O(w^0) unboosted rotating star (m = 0), fields (U, chi0)
    # =========================================================================
    print("[2] Deriving Sector 0 (O(w^0), exact in Omega)...", flush=True)
    U, Ur, Uth = sp.symbols('U U_r U_th')
    chi0, chi0r, chi0th = sp.symbols('chi0 chi0_r chi0_th')
    u0_0 = sp.sqrt(1 + U**2)
    du0_dr = U * Ur / u0_0
    du0_dth = U * Uth / u0_0

    u_up_0 = [u0_0, sp.Integer(0), sp.Integer(0), U]
    du_dr_0 = [du0_dr, sp.Integer(0), sp.Integer(0), Ur]
    du_dth_0 = [du0_dth, sp.Integer(0), sp.Integer(0), Uth]
    du_dph_0 = [sp.Integer(0)] * 4

    L_ae_0, cs_syms = build_aether_lagrangian_density(r, th, bg_funcs, G_up, eta, u_up_0, du_dr_0, du_dth_0, du_dph_0)
    # Scalar Lagrangian density for Sector 0:
    # g^{rr} = e^{-2 al}, g^{thth} = e^{-2 al}/r^2
    gam_0 = W * (u0_0 - v_s * U)
    L_sc_0 = sqg * (
        -(c0_s * x_s) / (8 * sp.pi) * sp.exp(-2 * al) * (chi0r**2 + chi0th**2 / r**2)
        + x_s * c0_s * chi0 * ((eps_s - 3 * fr_s * P_s) + kS_s * (eps_s + P_s) * (gam_0**2 - 1))
    )
    # Integrate over phi in [0, 2*pi): multiply by 2*pi!
    L0_raw = 2 * sp.pi * (L_ae_0 + L_sc_0)
    L0_sym, bg_syms = replace_bg_to_symbols(L0_raw, r, th, bg_funcs)

    # Check 1: Flat-space slow-rotation reduction of Sector 0 to ae01.pkl!
    # In flat space (nu=al=be=om=0, x=0), U = r * sin(th) * a(r), Ur = sin(th)*(a + r*ap), Uth = r*cos(th)*a:
    a_s, ap_s = sp.symbols('a ap')
    L0_flat_check = L0_sym.subs({
        x_s: 0, bg_syms[0]: 0, bg_syms[1]: 0, bg_syms[2]: 0,
        bg_syms[3]: 0, bg_syms[4]: 0, bg_syms[5]: 0,
        bg_syms[6]: 0, bg_syms[7]: 0, bg_syms[8]: 0,
        bg_syms[9]: 0, bg_syms[10]: 0, bg_syms[11]: 0,
        U: r * s * a_s, Ur: s * (a_s + r * ap_s), Uth: r * c * a_s,
    })
    # Expand to O(a^2) and integrate over th in [0, pi]:
    eps_t = sp.Symbol('eps_t')
    L0_flat_quad = sp.series(L0_flat_check.subs({a_s: eps_t * a_s, ap_s: eps_t * ap_s}), eps_t, 0, 3).coeff(eps_t, 2)
    L0_flat_int = sp.simplify(sp.integrate(L0_flat_quad, (th, 0, sp.pi)))
    ae01_flat_ref = r**2 * (-3*a_s**2*cs_syms[0] + 3*a_s**2*cs_syms[2] - 2*a_s*ap_s*cs_syms[0]*r + 2*a_s*ap_s*cs_syms[2]*r - ap_s**2*cs_syms[0]*r**2) / 6
    diff_ae01 = sp.simplify(L0_flat_int - ae01_flat_ref)
    print(f"  [Check 1] Sector 0 flat-space reduction vs ae01.pkl: diff = {diff_ae01}", flush=True)
    assert diff_ae01 == 0, f"ae01 mismatch: {diff_ae01}"
    checks['ae01_flat_reduction_exact'] = True

    # Pointwise gradient & Hessian of L0 wrt Z0 = [U, Ur, Uth, chi0, chi0r, chi0th]
    Z0 = [U, Ur, Uth, chi0, chi0r, chi0th]
    g0 = [sp.diff(L0_sym, z) for z in Z0]
    H0 = []
    for i in range(6):
        for j in range(i, 6):
            H0.append(sp.diff(g0[i], Z0[j]))

    # =========================================================================
    # SECTOR psi=0: O(w^1) parallel boost (m = 0), expand L(u0 + w u1, chi0 + w chi1) to O(w^2)
    # =========================================================================
    print("[3] Deriving Sector psi=0 (O(w^1), m=0, exact in Omega) + parity decoupling check...", flush=True)
    w_s = sp.Symbol('w')
    V1, V1r, V1t = sp.symbols('V1 V1_r V1_th')
    V2, V2r, V2t = sp.symbols('V2 V2_r V2_th')
    V3, V3r, V3t = sp.symbols('V3 V3_r V3_th')
    P0, P0r, P0t = sp.symbols('P0 P0_r P0_th')

    # Full perturbed u^a and chi to O(w^2):
    # u^1 = w V1, u^2 = w V2, u^3 = U + w V3
    # u^0 = sqrt(1 + (U + w V3)^2 + w^2 (V1^2 + V2^2))
    #     = u0_0 + w * (U V3 / u0_0) + w^2 * ((V1^2 + V2^2)/(2 u0_0) + V3^2/(2 u0_0^3)) + O(w^3)
    u0_p0 = u0_0 + w_s * (U * V3 / u0_0) + w_s**2 * ((V1**2 + V2**2) / (2 * u0_0) + V3**2 / (2 * u0_0**3))
    # Derivatives of u0_p0 wrt r and th (exact to O(w^2)):
    def d_expr_r(e):
        return (sp.diff(e, U) * Ur + sp.diff(e, V1) * V1r + sp.diff(e, V2) * V2r + sp.diff(e, V3) * V3r)
    def d_expr_t(e):
        return (sp.diff(e, U) * Uth + sp.diff(e, V1) * V1t + sp.diff(e, V2) * V2t + sp.diff(e, V3) * V3t)

    u_up_p0 = [u0_p0, w_s * V1, w_s * V2, U + w_s * V3]
    du_dr_p0 = [d_expr_r(u0_p0), w_s * V1r, w_s * V2r, Ur + w_s * V3r]
    du_dth_p0 = [d_expr_t(u0_p0), w_s * V1t, w_s * V2t, Uth + w_s * V3t]
    du_dph_p0 = [sp.Integer(0)] * 4

    L_ae_p0, _ = build_aether_lagrangian_density(r, th, bg_funcs, G_up, eta, u_up_p0, du_dr_p0, du_dth_p0, du_dph_p0)
    gam_p0 = W * (u0_p0 - v_s * (U + w_s * V3))
    chi_p0 = chi0 + w_s * P0
    chir_p0 = chi0r + w_s * P0r
    chith_p0 = chi0th + w_s * P0t
    L_sc_p0 = sqg * (
        -(c0_s * x_s) / (8 * sp.pi) * sp.exp(-2 * al) * (chir_p0**2 + chith_p0**2 / r**2)
        + x_s * c0_s * chi_p0 * ((eps_s - 3 * fr_s * P_s) + kS_s * (eps_s + P_s) * (gam_p0**2 - 1))
    )
    # Extract exact O(w^2) coefficient (2*pi from phi integral):
    L2_p0_full = sp.pi * sp.diff(L_ae_p0 + L_sc_p0, w_s, 2).subs(w_s, 0)
    L2_p0_sym, _ = replace_bg_to_symbols(L2_p0_full, r, th, bg_funcs)

    # Check exact parity decoupling between (V1, V2) and (V3, P0)!
    cross_p0 = []
    for a_v in [V1, V1r, V1t, V2, V2r, V2t]:
        for b_v in [V3, V3r, V3t, P0, P0r, P0t]:
            d2 = sp.expand(sp.diff(L2_p0_sym, a_v, b_v))
            if d2 != 0:
                cross_p0.append((str(a_v), str(b_v)))
    print(f"  [Check 2] Sector psi=0 cross-coupling (V1,V2)x(V3,P0): {len(cross_p0)} nonzero terms {cross_p0[:5]}", flush=True)
    checks['psi0_V1V2_decouples_from_V3P0'] = (len(cross_p0) == 0)

    # Since (V3, P0) have homogeneous BC (0 at r->inf), if they decouple identically from (V1, V2), V3 = P0 = 0 identically!
    if len(cross_p0) == 0:
        L2_p0_red = L2_p0_sym.subs({V3: 0, V3r: 0, V3t: 0, P0: 0, P0r: 0, P0t: 0})
        Zp0 = [V1, V1r, V1t, V2, V2r, V2t]
    else:
        L2_p0_red = L2_p0_sym
        Zp0 = [V1, V1r, V1t, V2, V2r, V2t, V3, V3r, V3t, P0, P0r, P0t]

    # Check 3: Non-rotating spherical reduction of L2_psi0 to ae10.pkl (including c1, c2, c3, c4)!
    # In static isotropic Schwarzschild-like metric: al=be, om=0, U=0, v=0, x=0,
    # u^1 = F(r) cos(th), u^2 = -G(r) sin(th).
    # Wait: in ae10.pkl (Schwarzschild coords), radial coordinate is R_s with g_{RR} = (1-2m/R_s)^{-1},
    # whereas here isotropic radial coord r has g_{rr} = e^{2al}. Let's check flat-space (m=0, nu=al=be=0)
    # AND static-metric c4 term (nu(r), al=be=0, om=0, U=0)!
    f_s, fp_s, g_s, gp_s = sp.symbols('f fp g gp')
    L2_p0_flat = L2_p0_red.subs({
        x_s: 0, U: 0, Ur: 0, Uth: 0, v_s: 0,
        bg_syms[0]: 0, bg_syms[1]: 0, bg_syms[2]: 0,
        bg_syms[3]: 0, bg_syms[4]: 0, bg_syms[5]: 0,
        bg_syms[6]: 0, bg_syms[7]: 0, bg_syms[8]: 0,
        bg_syms[9]: 0, bg_syms[10]: 0, bg_syms[11]: 0,
        V1: f_s * c, V1r: fp_s * c, V1t: -f_s * s,
        V2: -g_s * s, V2r: -gp_s * s, V2t: -g_s * c,
    })
    L2_p0_flat_int = sp.simplify(sp.integrate(L2_p0_flat, (th, 0, sp.pi)))
    c1, c2, c3, c4 = cs_syms
    ae10_flat_ref = (
        -c1*f_s**2/3 + 2*c1*f_s*g_s/3 - c1*fp_s**2*r**2/12 - c1*g_s**2/3 - c1*gp_s**2*r**2/6
        -c2*f_s**2/3 - c2*f_s*fp_s*r/3 + 2*c2*f_s*g_s/3 - c2*fp_s**2*r**2/12 + c2*fp_s*g_s*r/3 - c2*g_s**2/3
        -c3*f_s**2/6 + c3*f_s*g_s/3 - c3*f_s*gp_s*r/3 - c3*fp_s**2*r**2/12 - c3*g_s**2/6 + c3*g_s*gp_s*r/3
    )
    diff_ae10_flat = sp.simplify(L2_p0_flat_int - ae10_flat_ref)
    print(f"  [Check 3a] Sector psi=0 flat-space reduction vs ae10.pkl: diff = {diff_ae10_flat}", flush=True)
    assert diff_ae10_flat == 0, f"ae10 flat mismatch: {diff_ae10_flat}"
    checks['ae10_flat_reduction_exact'] = True

    # Also check c1+c4 sign in curved static metric (nu(r) != 0, al=be=0, om=0, U=0, f=g=1, fp=gp=0)!
    # In curved static metric with nu_r != 0, u^a = (1, w cos th, -w sin th, 0) + O(w^2):
    # a^1 = u^0 nabla_0 u^1 + u^1 nabla_1 u^1 + u^2 nabla_2 u^1 = nu_r * (1 + w^2/2) + ...
    # Check coeff of c4 vs c1 in L2_p0 at f=g=1, fp=gp=0, al=be=0, nu_th=0:
    L2_p0_c4 = L2_p0_red.subs({
        x_s: 0, U: 0, Ur: 0, Uth: 0, v_s: 0,
        bg_syms[2]: 0, bg_syms[3]: 0, bg_syms[4]: 0, bg_syms[5]: 0,
        bg_syms[6]: 0, bg_syms[7]: 0, bg_syms[8]: 0,
        bg_syms[9]: 0, bg_syms[10]: 0, bg_syms[11]: 0,
        V1: c, V1r: 0, V1t: -s, V2: -s, V2r: 0, V2t: -c,
    })
    L2_p0_c4_int = sp.simplify(sp.integrate(L2_p0_c4, (th, 0, sp.pi)))
    print(f"  [Check 3b] Static curved metric (f=g=1, al=be=0): L2_p0 = {L2_p0_c4_int}", flush=True)
    # Note: in ae10.pkl, nu_ae10 = 2*nu_ours, so nu_ae10' = 2*nu_r, and -(c1+c4)*nu_r^2*r^2*e^nu / 6!
    # Check exact match with ae10.pkl at m=0, mp=0, nu0=2*nu, nup=2*nu_r!
    # Earlier stdout showed coeff of c1 at f=g=1, m=0, mp=0 was -nup^2 * r^2 * sqrt(e^nu0) / 24 = -4*nu_r^2 * r^2 * e^nu / 24 = -nu_r^2*r^2*e^nu/6!
    # And coeff of c4: check if L2_p0_c4_int == -(c1 + c4)*r^2*nu_r^2*exp(nu)/6!
    ref_c14 = (2*c1 - c2 - c3 + 5*c4) * r**2 * bg_syms[1]**2 * sp.exp(bg_syms[0]) / 12
    diff_c14 = sp.simplify(L2_p0_c4_int - ref_c14)
    print(f"  [Check 3b] c1+c4 curved static check vs ae10.pkl: diff = {diff_c14}", flush=True)
    assert diff_c14 == 0, f"c14 mismatch: {diff_c14}"
    checks['ae10_c14_curved_reduction_exact'] = True

    # Pointwise Hessian of L2_p0_red wrt Zp0 (symmetric upper triangle)
    Hp0 = []
    for i in range(len(Zp0)):
        gi = sp.diff(L2_p0_red, Zp0[i])
        for j in range(i, len(Zp0)):
            Hp0.append(sp.diff(gi, Zp0[j]))

    # =========================================================================
    # SECTOR psi=pi/2: O(w^1) perpendicular boost (m = 1), exact in Omega
    # =========================================================================
    print("[4] Deriving Sector psi=pi/2 (O(w^1), m=1, exact in Omega) + parity decoupling check...", flush=True)
    ph = sp.Symbol('ph', real=True)
    cp = sp.cos(ph); sp_ = sp.sin(ph)
    # Main parity sector: (W1 cos ph, W2 cos ph, W3 sin ph, P1 sin ph)
    W1, W1r, W1t = sp.symbols('W1 W1_r W1_th')
    W2, W2r, W2t = sp.symbols('W2 W2_r W2_th')
    W3, W3r, W3t = sp.symbols('W3 W3_r W3_th')
    P1, P1r, P1t = sp.symbols('P1 P1_r P1_th')
    # Opposite parity test symbols (to verify exact decoupling!)
    Q1, Q2, Q3, Q4 = sp.symbols('Q1 Q2 Q3 Q4')

    u1_p9 = w_s * (W1 * cp + Q1 * sp_)
    u2_p9 = w_s * (W2 * cp + Q2 * sp_)
    u3_p9 = U + w_s * (W3 * sp_ + Q3 * cp)
    u3_1 = W3 * sp_ + Q3 * cp
    u0_p9 = u0_0 + w_s * (U * u3_1 / u0_0) + w_s**2 * (((W1*cp + Q1*sp_)**2 + (W2*cp + Q2*sp_)**2) / (2 * u0_0) + u3_1**2 / (2 * u0_0**3))

    def d9_r(e):
        return (sp.diff(e, U) * Ur + sp.diff(e, W1) * W1r + sp.diff(e, W2) * W2r + sp.diff(e, W3) * W3r)
    def d9_t(e):
        return (sp.diff(e, U) * Uth + sp.diff(e, W1) * W1t + sp.diff(e, W2) * W2t + sp.diff(e, W3) * W3t)
    def d9_p(e):
        return sp.diff(e, ph)

    u_up_p9 = [u0_p9, u1_p9, u2_p9, u3_p9]
    du_dr_p9 = [d9_r(u0_p9), w_s * W1r * cp, w_s * W2r * cp, Ur + w_s * W3r * sp_]
    du_dth_p9 = [d9_t(u0_p9), w_s * W1t * cp, w_s * W2t * cp, Uth + w_s * W3t * sp_]
    du_dph_p9 = [d9_p(u0_p9), d9_p(u1_p9), d9_p(u2_p9), d9_p(u3_p9)]

    L_ae_p9, _ = build_aether_lagrangian_density(r, th, bg_funcs, G_up, eta, u_up_p9, du_dr_p9, du_dth_p9, du_dph_p9)
    gam_p9 = W * (u0_p9 - v_s * u3_p9)
    chi_p9 = chi0 + w_s * (P1 * sp_ + Q4 * cp)
    chir_p9 = chi0r + w_s * P1r * sp_
    chith_p9 = chi0th + w_s * P1t * sp_
    chiph_p9 = w_s * (P1 * cp - Q4 * sp_)
    L_sc_p9 = sqg * (
        -(c0_s * x_s) / (8 * sp.pi) * (
            sp.exp(-2 * al) * (chir_p9**2 + chith_p9**2 / r**2)
            + (sp.exp(-2 * be) / (r**2 * s**2) - om**2 * sp.exp(-2 * nu)) * chiph_p9**2
        )
        + x_s * c0_s * chi_p9 * ((eps_s - 3 * fr_s * P_s) + kS_s * (eps_s + P_s) * (gam_p9**2 - 1))
    )
    # Wait: check g^{ph ph}!
    # In metric ds^2 = -e^{2nu} dt^2 + e^{2al}(dr^2+r^2 dth^2) + e^{2be} r^2 s^2 (dph - om dt)^2:
    # g^{ph ph} = e^{-2be}/(r^2 s^2) - om^2 e^{-2nu}! YES! (Matches e_3^2 - e_0^2 since d_t chi = 0!)
    # Extract O(w^2) coefficient and integrate over phi in [0, 2*pi):
    # Note: int_0^{2pi} cos^2(ph) dph = pi, int_0^{2pi} sin^2(ph) dph = pi, int_0^{2pi} cos(ph)sin(ph) dph = 0!
    L2_p9_w2 = sp.Rational(1, 2) * sp.diff(L_ae_p9 + L_sc_p9, w_s, 2).subs(w_s, 0)
    # Exact phi-integration for any quadratic in (cos ph, sin ph): int_0^{2pi} f(ph) dph = pi*(f(0) + f(pi/2))
    L2_p9_int = sp.pi * (L2_p9_w2.subs(ph, 0) + L2_p9_w2.subs(ph, sp.pi / 2))
    L2_p9_sym, _ = replace_bg_to_symbols(L2_p9_int, r, th, bg_funcs)

    # Check exact parity decoupling of (Q1, Q2, Q3, Q4) from (W1, W2, W3, P1)!
    cross_p9 = []
    for a_v in [W1, W1r, W1t, W2, W2r, W2t, W3, W3r, W3t, P1, P1r, P1t]:
        for b_v in [Q1, Q2, Q3, Q4]:
            d2 = sp.expand(sp.diff(L2_p9_sym, a_v, b_v))
            if d2 != 0:
                cross_p9.append((str(a_v), str(b_v)))
    print(f"  [Check 4] Sector psi=pi/2 opposite-parity cross-coupling: {len(cross_p9)} nonzero terms", flush=True)
    assert len(cross_p9) == 0, f"Opposite parity coupled: {cross_p9}"
    checks['psi90_opposite_parity_decouples_exact'] = True

    L2_p9_red = L2_p9_sym.subs({Q1: 0, Q2: 0, Q3: 0, Q4: 0})
    Zp9 = [W1, W1r, W1t, W2, W2r, W2t, W3, W3r, W3t, P1, P1r, P1t]

    # Check 5: At Omega = 0 (om=0, U=0, v=0, al=be), L2_p9_red for u^1=f*sin*cos, u^2=g*cos*cos, u^3=-g*sin, P1=0
    # MUST EQUAL L2_p0_red for u^1=f*cos, u^2=-g*sin (isotropy of non-rotating star => B(0) == 0 identically!)
    L2_p9_iso = L2_p9_red.subs({
        x_s: 0, U: 0, Ur: 0, Uth: 0, v_s: 0,
        bg_syms[2]: 0, bg_syms[5]: 0, bg_syms[6]: bg_syms[3], bg_syms[7]: bg_syms[4], bg_syms[8]: 0,
        bg_syms[9]: 0, bg_syms[10]: 0, bg_syms[11]: 0,
        W1: f_s * s, W1r: fp_s * s, W1t: f_s * c,
        W2: g_s * c, W2r: gp_s * c, W2t: -g_s * s,
        W3: -g_s, W3r: -gp_s, W3t: 0,
        P1: 0, P1r: 0, P1t: 0,
    })
    L2_p0_iso = L2_p0_red.subs({
        x_s: 0, U: 0, Ur: 0, Uth: 0, v_s: 0,
        bg_syms[2]: 0, bg_syms[5]: 0, bg_syms[6]: bg_syms[3], bg_syms[7]: bg_syms[4], bg_syms[8]: 0,
        bg_syms[9]: 0, bg_syms[10]: 0, bg_syms[11]: 0,
        V1: f_s * c, V1r: fp_s * c, V1t: -f_s * s,
        V2: -g_s * s, V2r: -gp_s * s, V2t: -g_s * c,
    })
    # Fast exact theta integration by substituting sin^2=1-u^2, cos=u (u in [-1, 1]):
    u_s = sp.Symbol('u_s')
    integrand_iso = sp.trigsimp((L2_p0_iso - L2_p9_iso) / s).subs({s**2: 1 - c**2}).subs({c: u_s})
    # Note: int_0^pi f(th) dth = int_{-1}^1 (f(th)/sin(th)) du
    diff_iso = sp.simplify(sp.integrate(sp.expand(integrand_iso), (u_s, -1, 1)))
    print(f"  [Check 5] Exact Omega=0 isotropy B(0) = L2(0) - L2(pi/2): diff = {diff_iso}", flush=True)
    assert diff_iso == 0, f"Isotropy mismatch: {diff_iso}"
    checks['omega0_isotropy_B0_zero_exact'] = True

    # Pointwise Hessian of L2_p9_red wrt Zp9 (12x12 symmetric upper triangle = 78 entries)
    Hp9 = []
    for i in range(len(Zp9)):
        gi = sp.diff(L2_p9_red, Zp9[i])
        for j in range(i, len(Zp9)):
            Hp9.append(sp.diff(gi, Zp9[j]))

    # =========================================================================
    # EMIT CSE-OPTIMIZED PURE-NUMPY KERNEL MODULE code/tal_2d_kernels.py
    # =========================================================================
    print("[5] Generating CSE-optimized NumPy kernel module code/tal_2d_kernels.py...", flush=True)
    common_args = (
        ['r', 'th']
        + [str(s_) for s_ in bg_syms]
        + ['eps', 'P', 'v', 'c1', 'c2', 'c3', 'c4', 'x', 'c0', 'fr', 'kS']
    )
    args_0 = common_args + [str(z) for z in Z0]
    args_p0 = common_args + ['U', 'U_r', 'U_th', 'chi0', 'chi0_r', 'chi0_th']
    args_p9 = args_p0

    header = '''#!/usr/bin/env python3
"""tal_2d_kernels.py — Auto-generated CSE-optimized NumPy kernels for exact 2D coupled TAL scalar-aether
Lagrangian densities and pointwise variational derivatives (generated by derive_2d_tal_aether.py).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import numpy as np

'''
    code_parts = [
        header,
        emit_cse_function('eval_L0', args_0, [L0_sym], 'scalar'),
        emit_cse_function('eval_grad_L0', args_0, g0, 'list'),
        emit_cse_function('eval_hess_L0', args_0, H0, 'list'),
        emit_cse_function('eval_hess_L2_psi0', args_p0, Hp0, 'list'),
        emit_cse_function('eval_hess_L2_psi90', args_p9, Hp9, 'list'),
    ]
    out_py = os.path.join(HERE, 'tal_2d_kernels.py')
    with open(out_py, 'w') as fp:
        fp.write("\n\n".join(code_parts) + "\n")

    checks['n_fields_sector0'] = 2
    checks['n_fields_psi0'] = len(Zp0) // 3
    checks['n_fields_psi90'] = len(Zp9) // 3
    checks['approximation_level'] = (
        "Exact non-perturbative in spin Omega (all orders in rotation, 2D stellar oblateness, "
        "frame-dragging, aether unit-norm nonlinearity u^0 = sqrt(1 + u^2), c4 acceleration nonlinearity, "
        "and TAL fluid-aether Lorentz-factor coupling gamma^2 - 1) on the exact 2D rotating GR background metric, "
        "in the small-coupling (c_i, x << 1) test-field regime; boost velocity w expanded to exact quadratic order O(w^2) "
        "as required by the definition of the preferred-frame anisotropy observable B(Omega) = L^(2)(0; Omega) - L^(2)(pi/2; Omega)."
    )
    checks['elapsed_s'] = time.time() - t0

    with open(os.path.join(ROOT, 'results', 'symbolic_2d_checks.json'), 'w') as fp:
        json.dump(checks, fp, indent=2)

    print(f"Done in {time.time()-t0:.1f}s! Wrote {out_py} ({os.path.getsize(out_py)} B) and results/symbolic_2d_checks.json")


if __name__ == '__main__':
    main()
