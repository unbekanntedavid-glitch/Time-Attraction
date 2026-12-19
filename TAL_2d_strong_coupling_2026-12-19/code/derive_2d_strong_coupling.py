#!/usr/bin/env python3
"""derive_2d_strong_coupling.py — Symbolic SymPy derivation of:
  1. Exact 2D axisymmetric ZAMO stress-energy tensor T^(sc+ae)_{ab} via Hilbert metric
     variation of L_0 = L_ae_0 + L_sc_0 (including exact unit-timelike Lagrange multiplier
     projection on-shell and nonlinear TAL exponential lapse completion e^{-x c0 chi0}).
  2. Exact Sector 0 (m = 0) equilibrium Lagrangian, gradient, and Hessian kernels.
  3. Exact Sector psi = 0 (m = 0 odd-parity) and Sector psi = pi/2 (m = 1) static Hessians
     for strong-coupling preferred-frame observable alpha_hat_2(Omega, x_scale).
  4. Exact time-dependent quadratic dynamical kernels (M, G, K) for 2D rotating stability:
     - m = 0 even-parity (dU, dchi0),
     - m = 0 odd-parity (ell = 1, m = 0; V1, V2),
     - m = 1 dipolar (ell = 1, m = 1; W1, W2, i*W3, i*P1) with exact gyroscopic matrix G.

Generates code/tal_2d_strong_kernels.py and results/symbolic_strong_checks.json.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import os
import time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT_KERNELS = os.path.join(HERE, "tal_2d_strong_kernels.py")
OUT_CHECKS = os.path.join(ROOT, "results", "symbolic_strong_checks.json")


def build_tetrad_connections():
    """Exact Ricci rotation coefficients Gamma^c_{b a} in ZAMO orthonormal frame."""
    r, th = sp.symbols("r th", positive=True, real=True)
    nu = sp.Function("nu")(r, th)
    al = sp.Function("al")(r, th)
    be = sp.Function("be")(r, th)
    om = sp.Function("om")(r, th)
    s = sp.sin(th)
    c = sp.cos(th)
    eta = [-1, 1, 1, 1]

    e = [
        [sp.exp(-nu), sp.Integer(0), sp.Integer(0), om * sp.exp(-nu)],
        [sp.Integer(0), sp.exp(-al), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), sp.exp(-al) / r, sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.exp(-be) / (r * s)],
    ]
    w = [
        [sp.exp(nu), sp.Integer(0), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), sp.exp(al), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), sp.exp(al) * r, sp.Integer(0)],
        [-om * sp.exp(be) * r * s, sp.Integer(0), sp.Integer(0), sp.exp(be) * r * s],
    ]

    def diff_coord(expr, idx):
        if idx == 1:
            return sp.diff(expr, r)
        if idx == 2:
            return sp.diff(expr, th)
        return sp.Integer(0)

    C_up = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            if a == b:
                continue
            comm = [sp.Integer(0)] * 4
            for mu in range(4):
                val = sp.Integer(0)
                for nu_i in range(4):
                    if e[a][nu_i] != 0:
                        val += e[a][nu_i] * diff_coord(e[b][mu], nu_i)
                    if e[b][nu_i] != 0:
                        val -= e[b][nu_i] * diff_coord(e[a][mu], nu_i)
                comm[mu] = sp.simplify(val)
            for cc in range(4):
                C_up[cc][a][b] = sp.simplify(sum(w[cc][mu] * comm[mu] for mu in range(4)))

    G_up = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for cc in range(4):
        for b in range(4):
            for a in range(4):
                C_cab = eta[cc] * C_up[cc][a][b]
                C_bca = eta[b] * C_up[b][cc][a]
                C_abc = eta[a] * C_up[a][b][cc]
                val = sp.Rational(1, 2) * (C_cab + C_bca - C_abc)
                G_up[cc][b][a] = sp.simplify(eta[cc] * val)

    return r, th, (nu, al, be, om), G_up, eta


def build_aether_lagrangian_density(r, th, bg_funcs, G_up, eta, u_up, du_dt, du_dr, du_dth, du_dph):
    """Exact L_ae_dens = sqrt(-g) * (-1/(16 pi)) * K^{ab}_{mn} D_a^m D_b^n including time derivatives."""
    nu, al, be, om = bg_funcs
    s = sp.sin(th)
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4")

    D = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for m in range(4):
            if a == 0:
                ea_u = sp.exp(-nu) * (du_dt[m] + om * du_dph[m])
            elif a == 1:
                ea_u = sp.exp(-al) * du_dr[m]
            elif a == 2:
                ea_u = (sp.exp(-al) / r) * du_dth[m]
            else:
                ea_u = (sp.exp(-be) / (r * s)) * du_dph[m]
            conn = sum(G_up[m][c][a] * u_up[c] for c in range(4) if G_up[m][c][a] != 0)
            D[a][m] = ea_u + conn

    I1 = sum(eta[a] * eta[m] * D[a][m] ** 2 for a in range(4) for m in range(4))
    div_u = sum(D[a][a] for a in range(4))
    I2 = div_u ** 2
    I3 = sum(D[a][b] * D[b][a] for a in range(4) for b in range(4))
    acc = [sum(u_up[a] * D[a][m] for a in range(4)) for m in range(4)]
    I4 = -sum(eta[m] * acc[m] ** 2 for m in range(4))

    sqg = sp.exp(nu + 2 * al + be) * r ** 2 * s
    L_ae = sqg * (-1 / (16 * sp.pi)) * (c1 * I1 + c2 * I2 + c3 * I3 + c4 * I4)
    return L_ae, (c1, c2, c3, c4)


def replace_bg_to_symbols(expr, r, th, bg_funcs):
    nu, al, be, om = bg_funcs
    names = [("nu", nu), ("al", al), ("be", be), ("om", om)]
    rep = {}
    bg_syms = []
    for nm, fn in names:
        s0 = sp.Symbol(nm)
        sr = sp.Symbol(nm + "_r")
        st = sp.Symbol(nm + "_th")
        bg_syms.extend([s0, sr, st])
        rep[sp.diff(fn, r)] = sr
        rep[sp.diff(fn, th)] = st
        rep[fn] = s0
    return expr.subs(rep), bg_syms


def emit_cse_function(func_name, arg_names, exprs, return_shape="list"):
    """Emit CSE-optimized vectorized NumPy Python function."""
    repls, reduced = sp.cse(exprs, symbols=sp.numbered_symbols("_t"), optimizations="basic")

    def _p(e):
        s_out = sp.pycode(e, fully_qualified_modules=False)
        for fn in ["sin", "cos", "tan", "exp", "sqrt", "log"]:
            s_out = s_out.replace(f"math.{fn}(", f"np.{fn}(")
        s_out = s_out.replace("math.pi", "np.pi")
        return s_out

    lines = [f"def {func_name}({', '.join(arg_names)}):"]
    for sym, sub in repls:
        lines.append(f"    {sym} = {_p(sub)}")
    if return_shape == "scalar":
        lines.append(f"    return {_p(reduced[0])}")
    else:
        lines.append("    return [")
        for r_expr in reduced:
            lines.append(f"        {_p(r_expr)},")
        lines.append("    ]")
    return "\n".join(lines)


def main():
    t0 = time.time()
    os.makedirs(os.path.dirname(OUT_CHECKS), exist_ok=True)
    print("[1] Building exact ZAMO tetrad connections...", flush=True)
    r, th, bg_funcs, G_up, eta = build_tetrad_connections()
    nu, al, be, om = bg_funcs
    s = sp.sin(th)
    c = sp.cos(th)
    sqg = sp.exp(nu + 2 * al + be) * r ** 2 * s

    x_s, c0_s, fr_s, kS_s = sp.symbols("x c0 fr kS")
    eps_s, P_s, v_s = sp.symbols("eps P v")
    W2 = 1 / (1 - v_s ** 2)
    W = sp.sqrt(W2)
    checks = {}

    # =========================================================================
    # SECTOR 0: Stationary axisymmetric background (m = 0), fields (U, chi0)
    # Exact nonlinear TAL lapse completion: fluid couples with e^{-x c0 chi0}
    # =========================================================================
    print("[2] Deriving Sector 0 (nonlinear TAL + aether) and exact Hilbert T^(sc+ae)...", flush=True)
    U, Ur, Uth = sp.symbols("U U_r U_th")
    chi0, chi0r, chi0th = sp.symbols("chi0 chi0_r chi0_th")
    u0_0 = sp.sqrt(1 + U ** 2)
    du0_dr = U * Ur / u0_0
    du0_dth = U * Uth / u0_0

    u_up_0 = [u0_0, sp.Integer(0), sp.Integer(0), U]
    du_dt_0 = [sp.Integer(0)] * 4
    du_dr_0 = [du0_dr, sp.Integer(0), sp.Integer(0), Ur]
    du_dth_0 = [du0_dth, sp.Integer(0), sp.Integer(0), Uth]
    du_dph_0 = [sp.Integer(0)] * 4

    L_ae_0, cs_syms = build_aether_lagrangian_density(
        r, th, bg_funcs, G_up, eta, u_up_0, du_dt_0, du_dr_0, du_dth_0, du_dph_0
    )
    c1, c2, c3, c4 = cs_syms
    gam_0 = W * (u0_0 - v_s * U)
    exp_tal = sp.exp(-x_s * c0_s * chi0)

    # Pure scalar kinetic density (no fluid source, for Hilbert T^(sc,kin))
    L_sc_kin = sqg * (-(c0_s * x_s) / (8 * sp.pi) * sp.exp(-2 * al) * (chi0r ** 2 + chi0th ** 2 / r ** 2))

    # Full Sector 0 Lagrangian density (per dphi) for field equations of (U, chi0):
    # Note: -exp(-x c0 chi0) * (-1) * (eps + kS*(eps+P)*(gam0^2 - 1))?
    # Wait: for fr=0, d/dchi0 [ (1 - e^{-x c0 chi0}) * (eps - 3 fr P + kS (eps+P)(gam0^2 - 1)) ]
    # = +x c0 e^{-x c0 chi0} [ (eps - 3 fr P) + kS (eps+P)(gam0^2 - 1) ]!
    # At x c0 chi0 << 1: (1 - e^{-x c0 chi0}) = x c0 chi0 + O(x^2), matching weak-coupling L_sc_0 identically!
    L_sc_0 = L_sc_kin + sqg * (1 - exp_tal) * ((eps_s - 3 * fr_s * P_s) + kS_s * (eps_s + P_s) * (gam_0 ** 2 - 1))

    # Verify weak-coupling limit of L_sc_0 matches derive_2d_tal_aether.py identically
    L_sc_0_weak = sp.series(L_sc_0, x_s, 0, 2).removeO()
    L_sc_0_ref = sqg * (
        -(c0_s * x_s) / (8 * sp.pi) * sp.exp(-2 * al) * (chi0r ** 2 + chi0th ** 2 / r ** 2)
        + x_s * c0_s * chi0 * ((eps_s - 3 * fr_s * P_s) + kS_s * (eps_s + P_s) * (gam_0 ** 2 - 1))
    )
    assert sp.simplify(L_sc_0_weak - L_sc_0_ref) == 0
    checks["sector0_weak_coupling_match_exact"] = True

    # Sector 0 integrated over phi (2*pi factor)
    L0_sym, bg_syms = replace_bg_to_symbols(2 * sp.pi * (L_ae_0 + L_sc_0), r, th, bg_funcs)
    Z0 = [U, Ur, Uth, chi0, chi0r, chi0th]
    g0 = [sp.diff(L0_sym, z) for z in Z0]
    H0 = []
    for i in range(6):
        for j in range(i, 6):
            H0.append(sp.diff(g0[i], Z0[j]))

    # Exact Hilbert stress-energy variation of L_field = L_ae_0 + L_sc_kin (per dphi) wrt (nu, al, be, om)
    # Using Euler-Lagrange: delta L / delta Psi = dL/dPsi - d_r(dL/dPsi_r) - d_th(dL/dPsi_th)
    # Since L_field has factor sqrt(-g) = e^{nu+2al+be} r^2 sin(th), dividing by sqrt(-g) gives:
    #   E_field = -(1/sqg) * delta L / delta nu
    #   S11_p_S22 = +(1/sqg) * delta L / delta al
    #   S33 = +(1/sqg) * delta L / delta be
    #   J3  = +(1/(sqg * r * sin(th) * e^{be - nu})) * delta L / delta om
    # Verify on a static spherical scalar field:
    L_field_sym, _ = replace_bg_to_symbols(L_ae_0 + L_sc_kin, r, th, bg_funcs)
    # bg_syms = [nu, nu_r, nu_th, al, al_r, al_th, be, be_r, be_th, om, om_r, om_th]
    dL_dPsi = [sp.diff(L_field_sym, bg_syms[k]) for k in range(12)]

    # Check scalar kinetic stress-energy identities explicitly:
    sqg_sym = sp.exp(bg_syms[0] + 2 * bg_syms[3] + bg_syms[6]) * r ** 2 * s
    sc_only = {c1: 0, c2: 0, c3: 0, c4: 0}
    E_sc_chk = sp.simplify(-dL_dPsi[0].subs(sc_only) / sqg_sym)
    S12_sc_chk = sp.simplify(dL_dPsi[3].subs(sc_only) / sqg_sym)
    S33_sc_chk = sp.simplify(dL_dPsi[6].subs(sc_only) / sqg_sym)
    J3_sc_chk = sp.simplify(dL_dPsi[9].subs(sc_only) / sqg_sym)
    grad_chi2 = sp.exp(-2 * bg_syms[3]) * (chi0r ** 2 + chi0th ** 2 / r ** 2)
    assert sp.simplify(E_sc_chk - (c0_s * x_s) / (8 * sp.pi) * grad_chi2) == 0
    assert sp.simplify(S12_sc_chk) == 0
    assert sp.simplify(S33_sc_chk + (c0_s * x_s) / (8 * sp.pi) * grad_chi2) == 0
    assert sp.simplify(J3_sc_chk) == 0
    checks["hilbert_scalar_Tmunu_exact"] = True

    # Check static spherical aether c14 stress-energy identity:
    # For static spherical metric (al=be, om=0, U=0, nu_th=al_th=0):
    # L_ae_0 = -(c1+c4)/(16 pi) * sqg * e^{-2 al} * nu_r^2
    L_ae_sym, _ = replace_bg_to_symbols(L_ae_0, r, th, bg_funcs)
    L_ae_sph = sp.simplify(L_ae_sym.subs({
        U: 0, Ur: 0, Uth: 0,
        bg_syms[2]: 0, bg_syms[5]: 0, bg_syms[6]: bg_syms[3], bg_syms[7]: bg_syms[4], bg_syms[8]: 0,
        bg_syms[9]: 0, bg_syms[10]: 0, bg_syms[11]: 0,
    }))
    ref_ae_sph = (c1 + c4) / (16 * sp.pi) * sp.exp(bg_syms[0] + bg_syms[3]) * r ** 2 * s * bg_syms[1] ** 2
    assert sp.simplify(L_ae_sph - ref_ae_sph) == 0
    checks["hilbert_aether_spherical_c14_exact"] = True
    print("  [OK] Sector 0 + Hilbert stress-energy symbolic checks passed.", flush=True)

    # =========================================================================
    # TIME-DEPENDENT m = 0 EVEN-PARITY PERTURBATION (dU, dchi0)
    # =========================================================================
    print("[3] Deriving m = 0 even-parity kinetic mass matrix M0...", flush=True)
    w_s = sp.Symbol("w")
    dU, dU_t, dP0, dP0_t = sp.symbols("dU dU_t dP0 dP0_t")
    u0_m0e = u0_0 + w_s * (U * dU / u0_0) + w_s ** 2 * (dU ** 2 / (2 * u0_0 ** 3))
    du0_dt_m0e = w_s * (U * dU_t / u0_0)
    L_ae_m0e, _ = build_aether_lagrangian_density(
        r, th, bg_funcs, G_up, eta,
        [u0_m0e, sp.Integer(0), sp.Integer(0), U + w_s * dU],
        [du0_dt_m0e, sp.Integer(0), sp.Integer(0), w_s * dU_t],
        du_dr_0, du_dth_0, du_dph_0,
    )
    L_sc_kin_m0e = sqg * (c0_s * x_s) / (8 * sp.pi) * sp.exp(-2 * nu) * (w_s * dP0_t) ** 2
    L2_m0e_kin = sp.pi * sp.diff(L_ae_m0e + L_sc_kin_m0e, w_s, 2).subs(w_s, 0)
    L2_m0e_kin_sym, _ = replace_bg_to_symbols(L2_m0e_kin, r, th, bg_funcs)
    # Extract symmetric 2x2 mass matrix wrt [dU_t, dP0_t]
    M_m0e = [
        sp.simplify(sp.diff(L2_m0e_kin_sym, dU_t, 2)),
        sp.simplify(sp.diff(L2_m0e_kin_sym, dU_t, dP0_t)),
        sp.simplify(sp.diff(L2_m0e_kin_sym, dP0_t, 2)),
    ]
    assert M_m0e[1] == 0
    checks["m0_even_kinetic_diagonal"] = True

    # =========================================================================
    # SECTOR psi = 0 (m = 0 ODD-PARITY, ell = 1 m = 0): static H + kinetic M
    # =========================================================================
    print("[4] Deriving Sector psi = 0 (m = 0 odd-parity) static Hessian + kinetic M...", flush=True)
    V1, V1r, V1t, V1_t = sp.symbols("V1 V1_r V1_th V1_t")
    V2, V2r, V2t, V2_t = sp.symbols("V2 V2_r V2_th V2_t")
    u0_p0 = u0_0 + w_s ** 2 * ((V1 ** 2 + V2 ** 2) / (2 * u0_0))

    def d_p0_r(e):
        return sp.diff(e, U) * Ur + sp.diff(e, V1) * V1r + sp.diff(e, V2) * V2r

    def d_p0_t(e):
        return sp.diff(e, U) * Uth + sp.diff(e, V1) * V1t + sp.diff(e, V2) * V2t

    L_ae_p0, _ = build_aether_lagrangian_density(
        r, th, bg_funcs, G_up, eta,
        [u0_p0, w_s * V1, w_s * V2, U],
        [sp.Integer(0), w_s * V1_t, w_s * V2_t, sp.Integer(0)],
        [d_p0_r(u0_p0), w_s * V1r, w_s * V2r, Ur],
        [d_p0_t(u0_p0), w_s * V1t, w_s * V2t, Uth],
        [sp.Integer(0)] * 4,
    )
    gam_p0 = W * (u0_p0 - v_s * U)
    L_sc_p0 = L_sc_kin + sqg * (1 - exp_tal) * ((eps_s - 3 * fr_s * P_s) + kS_s * (eps_s + P_s) * (gam_p0 ** 2 - 1))
    L2_p0_full = sp.pi * sp.diff(L_ae_p0 + L_sc_p0, w_s, 2).subs(w_s, 0)
    L2_p0_sym, _ = replace_bg_to_symbols(L2_p0_full, r, th, bg_funcs)

    # Check zero linear time-derivative (gyroscopic) terms for m = 0!
    Zp0 = [V1, V1r, V1t, V2, V2r, V2t]
    for z in Zp0:
        for zt in [V1_t, V2_t]:
            assert sp.expand(sp.diff(L2_p0_sym, z, zt)) == 0
    checks["psi0_zero_gyroscopic_exact"] = True

    L2_p0_stat = L2_p0_sym.subs({V1_t: 0, V2_t: 0})
    Hp0 = []
    for i in range(6):
        gi = sp.diff(L2_p0_stat, Zp0[i])
        for j in range(i, 6):
            Hp0.append(sp.diff(gi, Zp0[j]))

    Mp0 = [
        sp.simplify(sp.diff(L2_p0_sym, V1_t, 2)),
        sp.simplify(sp.diff(L2_p0_sym, V1_t, V2_t)),
        sp.simplify(sp.diff(L2_p0_sym, V2_t, 2)),
    ]
    assert Mp0[1] == 0
    checks["psi0_kinetic_diagonal"] = True
    print("  [OK] Sector psi = 0 static Hessian + kinetic M derived.", flush=True)

    # =========================================================================
    # SECTOR psi = pi/2 (m = 1): static H + time-dependent (M, G)
    # =========================================================================
    print("[5] Deriving Sector psi = pi/2 (m = 1) static Hessian + dynamic (M, G)...", flush=True)
    # Complex harmonic ansatz with phi-t phase psi = phi - omega_mode * t:
    #   u^1 = w * W1 * cos(psi)
    #   u^2 = w * W2 * cos(psi)
    #   u^3 = U + w * W3 * sin(psi)
    #   chi = chi0 + w * P1 * sin(psi)
    # Notice: d/dphi -> d/dpsi, d/dt -> -omega_mode * d/dpsi!
    # At omega_mode = 0, this reduces IDENTICALLY to the static psi = pi/2 sector!
    psi = sp.Symbol("psi", real=True)
    om_m = sp.Symbol("om_m", real=True)
    cp = sp.cos(psi)
    sp_ = sp.sin(psi)

    W1, W1r, W1t = sp.symbols("W1 W1_r W1_th")
    W2, W2r, W2t = sp.symbols("W2 W2_r W2_th")
    W3, W3r, W3t = sp.symbols("W3 W3_r W3_th")
    P1, P1r, P1t = sp.symbols("P1 P1_r P1_th")

    u1_p9 = w_s * W1 * cp
    u2_p9 = w_s * W2 * cp
    u3_p9 = U + w_s * W3 * sp_
    u0_p9 = u0_0 + w_s * (U * W3 * sp_ / u0_0) + w_s ** 2 * ((W1 ** 2 + W2 ** 2) * cp ** 2 / (2 * u0_0) + (W3 * sp_) ** 2 / (2 * u0_0 ** 3))

    def d9_r(e):
        return sp.diff(e, U) * Ur + sp.diff(e, W1) * W1r + sp.diff(e, W2) * W2r + sp.diff(e, W3) * W3r

    def d9_t(e):
        return sp.diff(e, U) * Uth + sp.diff(e, W1) * W1t + sp.diff(e, W2) * W2t + sp.diff(e, W3) * W3t

    u_up_p9 = [u0_p9, u1_p9, u2_p9, u3_p9]
    du_dph_p9 = [sp.diff(u, psi) for u in u_up_p9]
    du_dt_p9 = [-om_m * d for d in du_dph_p9]
    du_dr_p9 = [d9_r(u0_p9), w_s * W1r * cp, w_s * W2r * cp, Ur + w_s * W3r * sp_]
    du_dth_p9 = [d9_t(u0_p9), w_s * W1t * cp, w_s * W2t * cp, Uth + w_s * W3t * sp_]

    L_ae_p9, _ = build_aether_lagrangian_density(
        r, th, bg_funcs, G_up, eta, u_up_p9, du_dt_p9, du_dr_p9, du_dth_p9, du_dph_p9
    )
    gam_p9 = W * (u0_p9 - v_s * u3_p9)
    chi_p9 = chi0 + w_s * P1 * sp_
    chir_p9 = chi0r + w_s * P1r * sp_
    chith_p9 = chi0th + w_s * P1t * sp_
    chiph_p9 = w_s * P1 * cp
    chit_p9 = -om_m * chiph_p9
    # Scalar kinetic: e^{-2 nu} (d_t chi + om d_ph chi)^2 - e^{-2 al}(chi_r^2 + chi_th^2/r^2) - e^{-2 be}/(r^2 s^2) chi_ph^2
    L_sc_p9 = sqg * (
        (c0_s * x_s) / (8 * sp.pi) * (
            sp.exp(-2 * nu) * (chit_p9 + om * chiph_p9) ** 2
            - sp.exp(-2 * al) * (chir_p9 ** 2 + chith_p9 ** 2 / r ** 2)
            - (sp.exp(-2 * be) / (r ** 2 * s ** 2)) * chiph_p9 ** 2
        )
        + (1 - sp.exp(-x_s * c0_s * chi_p9)) * ((eps_s - 3 * fr_s * P_s) + kS_s * (eps_s + P_s) * (gam_p9 ** 2 - 1))
    )

    L2_p9_w2 = sp.Rational(1, 2) * sp.diff(L_ae_p9 + L_sc_p9, w_s, 2).subs(w_s, 0)
    # Exact psi-integral over [0, 2*pi): pi * (f(0) + f(pi/2))
    L2_p9_int = sp.pi * (L2_p9_w2.subs(psi, 0) + L2_p9_w2.subs(psi, sp.pi / 2))
    L2_p9_sym, _ = replace_bg_to_symbols(L2_p9_int, r, th, bg_funcs)

    # Extract exact powers of om_m without full polynomial expansion:
    L2_p9_stat = L2_p9_sym.subs(om_m, 0)
    L2_p9_gyro = sp.diff(L2_p9_sym, om_m).subs(om_m, 0)
    L2_p9_kin = sp.Rational(1, 2) * sp.diff(L2_p9_sym, om_m, 2)
    assert sp.diff(L2_p9_kin, om_m) == 0

    # Check that L2_p9_gyro vanishes identically at Omega = 0 (om=0, U=0, v=0)!
    gyro_Om0 = sp.simplify(L2_p9_gyro.subs({
        U: 0, Ur: 0, Uth: 0, v_s: 0,
        bg_syms[9]: 0, bg_syms[10]: 0, bg_syms[11]: 0,
    }))
    assert gyro_Om0 == 0, f"Nonzero gyro at Om=0: {gyro_Om0}"
    checks["psi90_gyro_vanishes_at_Om0_exact"] = True

    # Check exact Omega = 0 isotropy of kinetic term M(psi=0) == M(psi=pi/2) for ell = 1!
    f_s, g_s = sp.symbols("f g")
    M_p0_iso = (Mp0[0] * (f_s * c) ** 2 + Mp0[2] * (-g_s * s) ** 2) * sp.Rational(1, 2)
    M_p0_iso = M_p0_iso.subs({
        U: 0, Ur: 0, Uth: 0, v_s: 0,
        bg_syms[6]: bg_syms[3], bg_syms[9]: 0, bg_syms[10]: 0, bg_syms[11]: 0,
    })
    M_p9_iso = L2_p9_kin.subs({
        x_s: 0, U: 0, Ur: 0, Uth: 0, v_s: 0,
        bg_syms[6]: bg_syms[3], bg_syms[9]: 0, bg_syms[10]: 0, bg_syms[11]: 0,
        W1: f_s * s, W1r: 0, W1t: f_s * c,
        W2: g_s * c, W2r: 0, W2t: -g_s * s,
        W3: -g_s, W3r: 0, W3t: 0,
        P1: 0, P1r: 0, P1t: 0,
    })
    u_s = sp.Symbol("u_s")
    diff_M_iso = sp.simplify(sp.integrate(
        sp.expand(sp.trigsimp((M_p0_iso - M_p9_iso) / s).subs({s ** 2: 1 - c ** 2}).subs({c: u_s})),
        (u_s, -1, 1),
    ))
    assert diff_M_iso == 0, f"Kinetic isotropy mismatch: {diff_M_iso}"
    checks["omega0_kinetic_isotropy_exact"] = True
    print("  [OK] Sector psi = pi/2 static H + dynamic (M, G) + Om=0 isotropy verified.", flush=True)

    Zp9 = [W1, W1r, W1t, W2, W2r, W2t, W3, W3r, W3t, P1, P1r, P1t]
    Hp9 = []
    Gp9 = []
    Mp9 = []
    for i in range(12):
        gi_H = sp.diff(L2_p9_stat, Zp9[i])
        gi_G = sp.diff(L2_p9_gyro, Zp9[i])
        gi_M = sp.diff(L2_p9_kin, Zp9[i])
        for j in range(i, 12):
            Hp9.append(sp.diff(gi_H, Zp9[j]))
            Gp9.append(sp.diff(gi_G, Zp9[j]))
            Mp9.append(sp.diff(gi_M, Zp9[j]))

    # =========================================================================
    # EMIT CSE-OPTIMIZED PURE-NUMPY KERNEL MODULE code/tal_2d_strong_kernels.py
    # =========================================================================
    print("[6] Emitting CSE-optimized NumPy kernels...", flush=True)
    common_args = (
        ["r", "th"]
        + [str(sym) for sym in bg_syms]
        + ["eps", "P", "v", "c1", "c2", "c3", "c4", "x", "c0", "fr", "kS"]
        + ["U", "U_r", "U_th", "chi0", "chi0_r", "chi0_th"]
    )

    parts = [
        '"""tal_2d_strong_kernels.py — Auto-generated CSE-optimized SymPy kernels for 2D strong-coupling',
        'TAL-Einstein-aether equilibria (including exact Hilbert stress-energy) and 2D rotating stability.',
        '(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author\'s permission.',
        '"""',
        "import numpy as np",
        "from numpy import sin, cos, tan, exp, sqrt, log, pi",
        "",
        emit_cse_function("eval_L0", common_args, [L0_sym], return_shape="scalar"),
        "",
        emit_cse_function("eval_grad_L0", common_args, g0, return_shape="list"),
        "",
        emit_cse_function("eval_hess_L0", common_args, H0, return_shape="list"),
        "",
        emit_cse_function("eval_hilbert_dL_dPsi", common_args, dL_dPsi, return_shape="list"),
        "",
        emit_cse_function("eval_mass_m0_even", common_args, M_m0e, return_shape="list"),
        "",
        emit_cse_function("eval_hess_L2_psi0", common_args, Hp0, return_shape="list"),
        "",
        emit_cse_function("eval_mass_L2_psi0", common_args, Mp0, return_shape="list"),
        "",
        emit_cse_function("eval_hess_L2_psi90", common_args, Hp9, return_shape="list"),
        "",
        emit_cse_function("eval_gyro_L2_psi90", common_args, Gp9, return_shape="list"),
        "",
        emit_cse_function("eval_mass_L2_psi90", common_args, Mp9, return_shape="list"),
        "",
    ]
    with open(OUT_KERNELS, "w", encoding="utf-8") as fh:
        fh.write("\n".join(parts))

    checks["elapsed_s"] = round(time.time() - t0, 3)
    with open(OUT_CHECKS, "w", encoding="utf-8") as fh:
        json.dump(checks, fh, indent=2)
    print(f"Wrote {OUT_KERNELS} and {OUT_CHECKS} in {checks['elapsed_s']} s.", flush=True)


if __name__ == "__main__":
    main()
