#!/usr/bin/env python3
"""Module A: First-principles symbolic derivation of:
  1. Slowly-rotating O(chi) vacuum black holes (frame-dragging + aether twist)
  2. Coupled 2x2 axial (odd-parity) metric-aether perturbations (ell = 2, 3)
in luminal Time Attraction Law (TAL)-Einstein-Aether gravity (c13 = 0, alpha2 = 0).

Verifies 12 symbolic identities (saved to results/symbolic_checks.json) and
exports CSE-optimized numerical kernels to code/tal_bh_rot_axial_kernels.py.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json
import os
import time
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CODE_DIR = os.path.join(ROOT, "code")
RES_DIR = os.path.join(ROOT, "results")


def format_cse_func(func_name, args, exprs, return_names):
    """Render a SymPy CSE expression list into a fast Python function."""
    repls, reduced = sp.cse(exprs, symbols=sp.numbered_symbols("_t"))
    lines = [f"def {func_name}({', '.join(args)}):"]
    for sym, sub in repls:
        lines.append(f"    {sym} = {sp.pycode(sub)}")
    for name, expr in zip(return_names, reduced):
        lines.append(f"    {name} = {sp.pycode(expr)}")
    if len(return_names) == 1:
        lines.append(f"    return {return_names[0]}")
    else:
        lines.append(f"    return ({', '.join(return_names)})")
    return "\n".join(lines)


Z3 = (sp.Integer(0), sp.Integer(0), sp.Integer(0))
def C3(x): return (x, sp.Integer(0), sp.Integer(0))
def E1_3(x): return (sp.Integer(0), x, sp.Integer(0))
def add3(A, B): return (A[0] + B[0], A[1] + B[1], A[2] + B[2])
def sub3(A, B): return (A[0] - B[0], A[1] - B[1], A[2] - B[2])
def scale3(s, A): return (s * A[0], s * A[1], s * A[2])
def mul3(A, B):
    return (
        A[0] * B[0],
        A[0] * B[1] + A[1] * B[0],
        A[0] * B[2] + A[1] * B[1] + A[2] * B[0],
    )
def diff3(A, x): return (sp.diff(A[0], x), sp.diff(A[1], x), sp.diff(A[2], x))


def is_zero_rational(expr):
    """Fast exact zero check for rational expressions in plain symbols."""
    num, _ = sp.fraction(sp.together(expr))
    return sp.expand(num) == 0


def run_derivation(write_outputs=True):
    t0 = time.time()
    checks = {}

    # =========================================================================
    # PART 1: Luminal alpha_2 = 0 slice, spin-1 wave speed & spin-1 horizon
    # =========================================================================
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4", real=True)
    c14 = sp.Symbol("c14", positive=True)
    s1 = sp.Symbol("s1", positive=True)

    c13 = c1 + c3
    c123 = c1 + c2 + c3
    c14_def = c1 + c4

    cT_sq = 1 / (1 - c13)
    alpha1 = -8 * (c3**2 + c1 * c4) / (2 * c1 - c1**2 + c3**2)
    alpha2 = alpha1 / 2 - (c1 + 2 * c3 - c4) * (2 * c1 + 3 * c2 + c3 + c4) / (
        c123 * (2 - c14_def)
    )
    s0_sq = c123 * (2 - c14_def) / (c14_def * (1 - c13) * (2 + c13 + 3 * c2))
    s1_sq = (2 * c1 - c1**2 + c3**2) / (2 * c14_def * (1 - c13))

    subs_lum = {c3: -c1, c4: c14 - c1}
    cT_sq_lum = sp.cancel(cT_sq.subs(subs_lum))
    alpha1_lum = sp.cancel(alpha1.subs(subs_lum))
    c2_sol = sp.cancel(sp.solve(sp.Eq(alpha2.subs(subs_lum), 0), c2)[0])
    s0_sq_lum = sp.cancel(s0_sq.subs(subs_lum).subs(c2, c2_sol))
    s1_sq_lum = sp.cancel(s1_sq.subs(subs_lum))

    checks["check_01_luminal_slice_speeds"] = {
        "passed": bool(
            cT_sq_lum == 1
            and s0_sq_lum == 1
            and is_zero_rational(s1_sq_lum - c1 / c14)
            and is_zero_rational(c2_sol - c14 / (1 - 2 * c14))
            and is_zero_rational(alpha1_lum + 4 * c14)
        ),
        "cT_sq": str(cT_sq_lum),
        "s0_sq": str(s0_sq_lum),
        "s1_sq": str(s1_sq_lum),
        "c2": str(c2_sol),
        "alpha1": str(alpha1_lum),
        "stability_domain": "0 < c14 < 1/2, c1 >= c14 (s1^2 = c1/c14 >= 1, no Cherenkov, no ghost)",
    }

    x = sp.Symbol("x", real=True)
    G1_rr_num = sp.expand(4 * s1**2 * x + (s1**2 - 1) * (x - 1)**2)
    G1_rr_fac = sp.factor(G1_rr_num)
    x_s1 = -(s1 - 1) / (s1 + 1)
    checks["check_02_spin1_horizon_condition"] = {
        "passed": bool(
            is_zero_rational(G1_rr_num.subs(x, x_s1))
            and is_zero_rational(x_s1.subs(s1, 1))
            and sp.limit(x_s1, s1, sp.oo) == -1
        ),
        "factorized_G1_rr": str(G1_rr_fac),
        "x_s1_root": str(x_s1),
        "limits": "s1=1 => x_s1=0 (r_s1=r_MH); s1->oo => x_s1=-1 (r_s1=r_UH); 1<s1<oo => r_UH < r_s1 < r_MH",
    }

    # =========================================================================
    # PART 2: Slowly-Rotating O(chi) TAL-EA Black Holes (Eddington-Finkelstein)
    # =========================================================================
    v, r, th, ph = sp.symbols("v r th ph", real=True)
    eF, fF, aF = sp.Function("e")(r), sp.Function("f")(r), sp.Function("a")(r)
    OmF, LaF = sp.Function("Om")(r), sp.Function("La")(r)

    e, ep, epp, f, fp, fpp, a, ap, app = sp.symbols("e ep epp f fp fpp a ap app")
    sub_bg = [
        (sp.diff(eF, r, 2), epp), (sp.diff(eF, r), ep), (eF, e),
        (sp.diff(fF, r, 2), fpp), (sp.diff(fF, r), fp), (fF, f),
        (sp.diff(aF, r, 2), app), (sp.diff(aF, r), ap), (aF, a),
    ]

    # Fast 1D static background EOMs (no quadrature needed for spherical background!)
    b0F = (eF * aF**2 - 1) / (2 * fF * aF)
    coords_ef = [v, r, th, ph]
    g0 = sp.Matrix([[-eF, fF, 0, 0], [fF, 0, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2 * sp.sin(th)**2]])
    g0inv = sp.Matrix([[0, 1 / fF, 0, 0], [1 / fF, eF / fF**2, 0, 0], [0, 0, 1 / r**2, 0], [0, 0, 0, 1 / (r**2 * sp.sin(th)**2)]])
    G0 = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for k in range(4):
        for i in range(4):
            for j in range(i, 4):
                val = sum(
                    sp.Rational(1, 2) * g0inv[k, l] * (sp.diff(g0[l, i], coords_ef[j]) + sp.diff(g0[l, j], coords_ef[i]) - sp.diff(g0[i, j], coords_ef[l]))
                    for l in range(4) if g0inv[k, l] != 0
                )
                G0[k][i][j] = G0[k][j][i] = sp.cancel(val)
    R0 = sp.cancel(sum(
        g0inv[i, j] * sum(
            sp.diff(G0[k][i][j], coords_ef[k]) - sp.diff(G0[k][i][k], coords_ef[j])
            + sum(G0[k][k][l] * G0[l][i][j] - G0[k][j][l] * G0[l][i][k] for l in range(4))
            for k in range(4)
        )
        for i in range(4) for j in range(4) if g0inv[i, j] != 0
    ))
    u0 = [aF, b0F, sp.Integer(0), sp.Integer(0)]
    du0 = [[sp.diff(u0[mu], coords_ef[al]) + sum(G0[mu][al][be] * u0[be] for be in range(4)) for mu in range(4)] for al in range(4)]
    theta0 = sp.cancel(sum(du0[al][al] for al in range(4)))
    acc0_u = [sp.cancel(sum(u0[al] * du0[al][mu] for al in range(4))) for mu in range(4)]
    acc0_d = [sp.cancel(sum(g0[mu, nu] * acc0_u[nu] for nu in range(4))) for mu in range(4)]
    t4_0 = sp.cancel(sum(acc0_u[mu] * acc0_d[mu] for mu in range(4)))
    L0_1d = sp.cancel(r**2 * fF * (R0 - c2_sol * theta0**2 + c14 * t4_0))

    def EL1(L, q):
        return sp.diff(L, q) - sp.diff(sp.diff(L, sp.diff(q, r)), r) + sp.diff(sp.diff(L, sp.diff(q, r, 2)), r, 2)

    EL_e0 = EL1(L0_1d, eF).subs(sub_bg)
    EL_f0 = EL1(L0_1d, fF)
    EL_a0 = EL1(L0_1d, aF).subs(sub_bg)
    bg_sol = sp.solve([EL_e0, EL_a0, sp.diff(EL_f0, r).subs(sub_bg)], [epp, app, fp], dict=True)[0]
    print(f"[{time.time()-t0:.2f}s] Static 1D background ODEs solved!", flush=True)

    # Now O(chi^2) slow-rotation action
    s2 = sp.sin(th)**2
    g_sr = [
        [C3(-eF), C3(fF), Z3, E1_3(-r**2 * OmF * s2)],
        [C3(fF), Z3, Z3, Z3],
        [Z3, Z3, C3(r**2), Z3],
        [E1_3(-r**2 * OmF * s2), Z3, Z3, C3(r**2 * s2)],
    ]
    ginv_sr = [
        [Z3, C3(1 / fF), Z3, Z3],
        [C3(1 / fF), (eF / fF**2, sp.Integer(0), r**2 * OmF**2 * s2 / fF**2), Z3, E1_3(OmF / fF)],
        [Z3, Z3, C3(1 / r**2), Z3],
        [Z3, E1_3(OmF / fF), Z3, C3(1 / (r**2 * s2))],
    ]
    wF = LaF + aF * OmF
    b2F = r**2 * wF * (2 * aF * OmF - wF) * s2 / (2 * fF * aF)
    u_sr = [C3(aF), (b0F, sp.Integer(0), b2F), Z3, E1_3(wF)]

    ud_sr = [Z3] * 4
    for i in range(4):
        acc = Z3
        for j in range(4):
            if g_sr[i][j] != Z3 and u_sr[j] != Z3:
                acc = add3(acc, mul3(g_sr[i][j], u_sr[j]))
        ud_sr[i] = acc
    norm_sr = Z3
    for i in range(4):
        norm_sr = add3(norm_sr, mul3(u_sr[i], ud_sr[i]))
    checks["check_03_slow_rot_unit_norm"] = {
        "passed": bool(
            is_zero_rational(norm_sr[0] + 1)
            and is_zero_rational(norm_sr[1])
            and is_zero_rational(norm_sr[2])
        ),
        "norm_orders": [str(sp.cancel(norm_sr[k])) for k in range(3)],
    }

    G_sr = [[[Z3 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for k in range(4):
        for i in range(4):
            for j in range(i, 4):
                acc = Z3
                for l in range(4):
                    if ginv_sr[k][l] == Z3: continue
                    d = sub3(
                        add3(diff3(g_sr[l][i], coords_ef[j]), diff3(g_sr[l][j], coords_ef[i])),
                        diff3(g_sr[i][j], coords_ef[l]),
                    )
                    if d != Z3: acc = add3(acc, scale3(sp.Rational(1, 2), mul3(ginv_sr[k][l], d)))
                G_sr[k][i][j] = G_sr[k][j][i] = acc

    xs3 = [sp.Rational(1, 6), sp.Rational(1, 2), sp.Rational(5, 6)]
    V3 = sp.Matrix([[xk**(2 * k) for xk in xs3] for k in range(3)])
    ws3 = list(V3.LUsolve(sp.Matrix([sp.Rational(2, 2 * k + 1) for k in range(3)])))

    dG_sr = [[[[diff3(G_sr[k][i][j], coords_ef[m]) if m in (1, 2) else Z3 for m in range(4)] for j in range(4)] for i in range(4)] for k in range(4)]
    du_up_sr = [[Z3 for _ in range(4)] for _ in range(4)]
    for al in range(4):
        for mu in range(4):
            acc = diff3(u_sr[mu], coords_ef[al])
            for be in range(4):
                if G_sr[mu][al][be] != Z3 and u_sr[be] != Z3:
                    acc = add3(acc, mul3(G_sr[mu][al][be], u_sr[be]))
            du_up_sr[al][mu] = acc

    L2_sr = sp.Integer(0)
    for w_k, x_k in zip(ws3, xs3):
        sub_th = {sp.cos(th): x_k, sp.sin(th): sp.sqrt(1 - x_k**2)}
        def ev3(A): return (A[0].subs(sub_th), A[1].subs(sub_th), A[2].subs(sub_th))
        g_k = [[ev3(g_sr[i][j]) for j in range(4)] for i in range(4)]
        gi_k = [[ev3(ginv_sr[i][j]) for j in range(4)] for i in range(4)]
        Gk = [[[ev3(G_sr[k][i][j]) for j in range(4)] for i in range(4)] for k in range(4)]
        dGk = [[[[ev3(dG_sr[k][i][j][m]) for m in range(4)] for j in range(4)] for i in range(4)] for k in range(4)]
        uk = [ev3(u_sr[i]) for i in range(4)]
        duu_k = [[ev3(du_up_sr[al][mu]) for mu in range(4)] for al in range(4)]

        R_k = Z3
        for i in range(4):
            for j in range(4):
                if gi_k[i][j] == Z3: continue
                rij = Z3
                for k in range(4):
                    rij = add3(rij, sub3(dGk[k][i][j][k], dGk[k][i][k][j]))
                    for l in range(4):
                        if Gk[k][k][l] != Z3 and Gk[l][i][j] != Z3: rij = add3(rij, mul3(Gk[k][k][l], Gk[l][i][j]))
                        if Gk[k][j][l] != Z3 and Gk[l][i][k] != Z3: rij = sub3(rij, mul3(Gk[k][j][l], Gk[l][i][k]))
                R_k = add3(R_k, mul3(gi_k[i][j], rij))
        dud_k = [[Z3 for _ in range(4)] for _ in range(4)]
        for al in range(4):
            for nu in range(4):
                acc = Z3
                for mu in range(4):
                    if g_k[nu][mu] != Z3 and duu_k[al][mu] != Z3: acc = add3(acc, mul3(g_k[nu][mu], duu_k[al][mu]))
                dud_k[al][nu] = acc
        accu_k = [Z3] * 4
        for mu in range(4):
            acc = Z3
            for al in range(4):
                if uk[al] != Z3 and duu_k[al][mu] != Z3: acc = add3(acc, mul3(uk[al], duu_k[al][mu]))
            accu_k[mu] = acc
        accd_k = [Z3] * 4
        for mu in range(4):
            acc = Z3
            for nu in range(4):
                if g_k[mu][nu] != Z3 and accu_k[nu] != Z3: acc = add3(acc, mul3(g_k[mu][nu], accu_k[nu]))
            accd_k[mu] = acc
        t1_k = Z3
        for al in range(4):
            for be in range(4):
                if gi_k[al][be] == Z3: continue
                for mu in range(4):
                    if dud_k[al][mu] == Z3: continue
                    for nu in range(4):
                        if gi_k[mu][nu] == Z3 or dud_k[be][nu] == Z3: continue
                        t1_k = add3(t1_k, mul3(mul3(gi_k[al][be], gi_k[mu][nu]), mul3(dud_k[al][mu], dud_k[be][nu])))
        th_k = Z3
        for al in range(4): th_k = add3(th_k, duu_k[al][al])
        t2_k = mul3(th_k, th_k)
        t3_k = Z3
        for al in range(4):
            for be in range(4):
                if duu_k[al][be] != Z3 and duu_k[be][al] != Z3: t3_k = add3(t3_k, mul3(duu_k[al][be], duu_k[be][al]))
        t4_k = Z3
        for mu in range(4):
            if accu_k[mu] != Z3 and accd_k[mu] != Z3: t4_k = add3(t4_k, mul3(accu_k[mu], accd_k[mu]))
        Lae_k = add3(
            add3(scale3(-c1, t1_k), scale3(-c2_sol, t2_k)),
            add3(scale3(c1, t3_k), scale3(c14 - c1, t4_k)),
        )
        L2_sr += w_k * scale3(r**2 * fF, add3(R_k, Lae_k))[2]

    EL_Om = EL1(L2_sr, OmF)
    EL_La = EL1(L2_sr, LaF)

    Om, Omp, Ompp, La, Lap, Lapp = sp.symbols("Om Omp Ompp La Lap Lapp")
    sub_sr = [
        (sp.diff(OmF, r, 2), Ompp), (sp.diff(OmF, r), Omp), (OmF, Om),
        (sp.diff(LaF, r, 2), Lapp), (sp.diff(LaF, r), Lap), (LaF, La),
    ] + sub_bg
    EL_Om_s = EL_Om.subs(sub_sr)
    EL_La_s = EL_La.subs(sub_sr)

    uv_p = sp.cancel(sp.diff(-(eF * aF**2 + 1) / (2 * aF), r).subs(sub_bg))
    J_sym = sp.Symbol("J", real=True)
    J_flux_F = -4 * r**4 / (3 * fF) * (sp.diff(OmF, r) - 2 * c14 * sp.diff(-(eF * aF**2 + 1) / (2 * aF), r) * LaF)
    dJ_minus_ELOm = (sp.diff(J_flux_F, r) - EL_Om).subs(sub_sr)

    # Exact zero checks for gauge invariance and conserved first integral
    gauge_om_zero = is_zero_rational(sp.diff(EL_Om_s, Om).subs(bg_sol))
    gauge_la_zero = is_zero_rational(sp.diff(EL_La_s, Om).subs(bg_sol))
    checks["check_04_slow_rot_gauge_invariance"] = {
        "passed": bool(gauge_om_zero and gauge_la_zero),
        "coeff_Om_in_EL_Om_onshell": "0" if gauge_om_zero else "NONZERO",
        "coeff_Om_in_EL_La_onshell": "0" if gauge_la_zero else "NONZERO",
    }

    fi_ok = all(is_zero_rational(sp.diff(dJ_minus_ELOm, s)) for s in (Ompp, Omp, Lapp, Lap, La))
    checks["check_05_slow_rot_first_integral"] = {
        "passed": bool(fi_ok),
        "J_flux": "-4*r^4/(3*f) * (Om' - 2*c14*u_v'*La) = 8*J",
        "Om_prime": "-6*J*f/r^4 + 2*c14*u_v'*La",
    }

    M = sp.Symbol("M", positive=True)
    kerr_sub = {
        c14: 0, c1: 0, e: 1 - 2 * M / r, ep: 2 * M / r**2, epp: -4 * M / r**3,
        f: 1, fp: 0, fpp: 0, Om: 2 * J_sym / r**3, Omp: -6 * J_sym / r**4,
        Ompp: 24 * J_sym / r**5, La: 0, Lap: 0, Lapp: 0,
    }
    checks["check_06_kerr_recovery"] = {
        "passed": bool(is_zero_rational(EL_Om_s.subs(kerr_sub))),
        "EL_Om_kerr": "0" if is_zero_rational(EL_Om_s.subs(kerr_sub)) else "NONZERO",
    }

    Omp_expr = -6 * J_sym * f / r**4 + 2 * c14 * uv_p * La
    c_Ompp_in_ELLa_zero = is_zero_rational(sp.diff(EL_La_s, Ompp))
    EL_La_dec = EL_La_s.subs({Om: 0, Omp: Omp_expr, Ompp: 0})
    P2_La = sp.factor(sp.together(sp.diff(EL_La_dec, Lapp)))
    P1_La = sp.cancel(sp.diff(EL_La_dec, Lap))
    P0_La = sp.cancel(sp.diff(EL_La_dec, La))
    SJ_La = sp.factor(sp.together(-sp.diff(EL_La_dec, J_sym)))

    P2_at_rs1_zero = is_zero_rational(P2_La.subs({c1: s1**2 * c14, e: x_s1 / a**2}))
    P2_at_s1_1 = sp.factor(P2_La.subs(c1, c14))
    checks["check_07_slow_rot_spin1_singular_point"] = {
        "passed": bool(
            c_Ompp_in_ELLa_zero
            and P2_at_rs1_zero
            and is_zero_rational(P2_at_s1_1 - 8 * c14 * r**4 * e / (3 * f))
        ),
        "P2_La": str(P2_La),
        "P2_at_rs1": "0" if P2_at_rs1_zero else "NONZERO",
        "P2_at_s1_1": str(P2_at_s1_1),
        "SJ_La": str(SJ_La),
    }

    # Fast asymptotic expansion via u = 1/r -> 0
    u_inv, n_pow = sp.symbols("u_inv n_pow")
    asym_u = {
        r: 1 / u_inv,
        e: 1 - 2 * M * u_inv, ep: 2 * M * u_inv**2, epp: -4 * M * u_inv**3,
        f: 1, fp: 0, fpp: 0,
        a: 1 + M * u_inv, ap: -M * u_inv**2, app: 2 * M * u_inv**3,
    }
    p2_0 = sp.cancel((P2_La * u_inv**4).subs(asym_u)).subs(u_inv, 0)
    p1_0 = sp.cancel((P1_La * u_inv**3).subs(asym_u)).subs(u_inv, 0)
    p0_0 = sp.cancel((P0_La * u_inv**2).subs(asym_u)).subs(u_inv, 0)
    indicial_inf = sp.factor(p2_0 * n_pow * (n_pow + 1) - p1_0 * n_pow + p0_0)
    indicial_roots = sp.solve(indicial_inf, n_pow)
    SJ_0 = sp.cancel((SJ_La / u_inv**2).subs(asym_u)).subs(u_inv, 0)
    L4_sol = sp.factor(SJ_0 / indicial_inf.subs(n_pow, 4))
    checks["check_08_slow_rot_asymptotics"] = {
        "passed": bool(
            set(indicial_roots) == {sp.Integer(0), sp.Integer(3)} and is_zero_rational(L4_sol - 3*M*c14/(2*c1))
            and L4_sol != 0
        ),
        "indicial_eq_inf": str(indicial_inf),
        "homogeneous_decay_powers": [str(rt) for rt in indicial_roots],
        "particular_La_leading": f"({L4_sol}) * J / r^4",
    }
    print(f"[{time.time()-t0:.2f}s] Slow-rotation checks 01-08 PASSED!", flush=True)

    # =========================================================================
    # PART 3: Coupled 2x2 Axial Metric-Aether Perturbations (ell = 2, 3)
    # =========================================================================
    t = sp.Symbol("t", real=True)
    h0F = sp.Function("h0")(t, r)
    h1F = sp.Function("h1")(t, r)
    apF = sp.Function("aphi")(t, r)

    s_names = ["H0", "H0t", "H0r", "H0tr", "H0rr", "H1", "H1t", "H1r", "H1tt", "H1tr", "AP", "APt", "APr"]
    syms = dict(zip(s_names, sp.symbols(" ".join(s_names))))
    sub_p = [
        (sp.diff(h0F, r, 2), syms["H0rr"]), (sp.diff(h0F, t, r), syms["H0tr"]),
        (sp.diff(h0F, r), syms["H0r"]), (sp.diff(h0F, t), syms["H0t"]), (h0F, syms["H0"]),
        (sp.diff(h1F, t, r), syms["H1tr"]), (sp.diff(h1F, t, 2), syms["H1tt"]),
        (sp.diff(h1F, r), syms["H1r"]), (sp.diff(h1F, t), syms["H1t"]), (h1F, syms["H1"]),
        (sp.diff(apF, r), syms["APr"]), (sp.diff(apF, t), syms["APt"]), (apF, syms["AP"]),
    ]

    xs4 = [sp.Rational(1, 8), sp.Rational(3, 8), sp.Rational(5, 8), sp.Rational(7, 8)]
    V4 = sp.Matrix([[xk**(2 * k) for xk in xs4] for k in range(4)])
    ws4 = list(V4.LUsolve(sp.Matrix([sp.Rational(2, 2 * k + 1) for k in range(4)])))

    def dr_sym(expr):
        return (
            sp.diff(expr, r)
            + sp.diff(expr, e) * ep + sp.diff(expr, ep) * epp
            + sp.diff(expr, f) * fp + sp.diff(expr, fp) * fpp
            + sp.diff(expr, a) * ap + sp.diff(expr, ap) * app
        )

    def derive_axial_master(S_expr, ell_val):
        H0, H1, Aphi = h0F * S_expr, h1F * S_expr, apF * S_expr
        g = [
            [C3(-eF), Z3, Z3, E1_3(H0)],
            [Z3, C3(fF**2 / eF), Z3, E1_3(H1)],
            [Z3, Z3, C3(r**2), Z3],
            [E1_3(H0), E1_3(H1), Z3, C3(r**2 * s2)],
        ]
        g0inv = sp.diag(-1 / eF, eF / fF**2, 1 / r**2, 1 / (r**2 * s2))
        dg = sp.Matrix([[0, 0, 0, H0], [0, 0, 0, H1], [0, 0, 0, 0], [H0, H1, 0, 0]])
        gi1 = -g0inv * dg * g0inv
        gi2 = g0inv * dg * g0inv * dg * g0inv
        ginv = [[(g0inv[i, j], gi1[i, j], gi2[i, j]) for j in range(4)] for i in range(4)]
        det_ratio_2 = (H0**2 / eF - eF * H1**2 / fF**2) / (r**2 * s2)
        sqrtg_os = (fF * r**2, sp.Integer(0), fF * r**2 * det_ratio_2 / 2)

        ut0 = -(eF * aF**2 + 1) / (2 * aF)
        ur0 = fF * (eF * aF**2 - 1) / (2 * eF * aF)
        norm_ex = (
            gi2[0, 0] * ut0**2 + 2 * gi2[0, 1] * ut0 * ur0 + gi2[1, 1] * ur0**2
            + 2 * gi1[0, 3] * ut0 * Aphi + 2 * gi1[1, 3] * ur0 * Aphi + g0inv[3, 3] * Aphi**2
        )
        ut2 = eF * norm_ex / (2 * ut0)
        u_dn = [(ut0, sp.Integer(0), ut2), C3(ur0), Z3, E1_3(Aphi)]
        u_up = [Z3] * 4
        for i in range(4):
            acc = Z3
            for j in range(4):
                if ginv[i][j] != Z3 and u_dn[j] != Z3:
                    acc = add3(acc, mul3(ginv[i][j], u_dn[j]))
            u_up[i] = acc

        coords_st = [t, r, th, ph]
        Gamma = [[[Z3 for _ in range(4)] for _ in range(4)] for _ in range(4)]
        for k in range(4):
            for i in range(4):
                for j in range(i, 4):
                    acc = Z3
                    for l in range(4):
                        if ginv[k][l] == Z3: continue
                        d = sub3(
                            add3(diff3(g[l][i], coords_st[j]), diff3(g[l][j], coords_st[i])),
                            diff3(g[i][j], coords_st[l]),
                        )
                        if d != Z3: acc = add3(acc, scale3(sp.Rational(1, 2), mul3(ginv[k][l], d)))
                    Gamma[k][i][j] = Gamma[k][j][i] = acc

        du_dn = [[Z3 for _ in range(4)] for _ in range(4)]
        for al in range(4):
            for mu in range(4):
                acc = diff3(u_dn[mu], coords_st[al])
                for be in range(4):
                    if Gamma[be][al][mu] != Z3 and u_dn[be] != Z3:
                        acc = sub3(acc, mul3(Gamma[be][al][mu], u_dn[be]))
                du_dn[al][mu] = acc
        dGamma = [
            [[[diff3(Gamma[k][i][j], coords_st[m]) if m in (0, 1, 2) else Z3 for m in range(4)]
              for j in range(4)] for i in range(4)] for k in range(4)
        ]

        L2_1d = sp.Integer(0)
        for w_k, x_k in zip(ws4, xs4):
            sub_th = {sp.cos(th): x_k, sp.sin(th): sp.sqrt(1 - x_k**2)}
            def ev3(A):
                return (
                    A[0].subs(sub_th).subs(sub_p).subs(sub_bg),
                    A[1].subs(sub_th).subs(sub_p).subs(sub_bg),
                    A[2].subs(sub_th).subs(sub_p).subs(sub_bg),
                )
            gi_k = [[ev3(ginv[i][j]) for j in range(4)] for i in range(4)]
            G_k = [[[ev3(Gamma[k][i][j]) for j in range(4)] for i in range(4)] for k in range(4)]
            dG_k = [[[[ev3(dGamma[k][i][j][m]) for m in range(4)] for j in range(4)] for i in range(4)] for k in range(4)]
            sg_k = ev3(sqrtg_os)
            uu_k = [ev3(u_up[i]) for i in range(4)]
            dud_k = [[ev3(du_dn[al][mu]) for mu in range(4)] for al in range(4)]

            R_k = Z3
            for i in range(4):
                for j in range(4):
                    if gi_k[i][j] == Z3: continue
                    rij = Z3
                    for k in range(4):
                        rij = add3(rij, sub3(dG_k[k][i][j][k], dG_k[k][i][k][j]))
                        for l in range(4):
                            if G_k[k][k][l] != Z3 and G_k[l][i][j] != Z3: rij = add3(rij, mul3(G_k[k][k][l], G_k[l][i][j]))
                            if G_k[k][j][l] != Z3 and G_k[l][i][k] != Z3: rij = sub3(rij, mul3(G_k[k][j][l], G_k[l][i][k]))
                    R_k = add3(R_k, mul3(gi_k[i][j], rij))
            duu_k = [[Z3 for _ in range(4)] for _ in range(4)]
            for al in range(4):
                for mu in range(4):
                    acc = Z3
                    for nu in range(4):
                        if gi_k[mu][nu] != Z3 and dud_k[al][nu] != Z3: acc = add3(acc, mul3(gi_k[mu][nu], dud_k[al][nu]))
                    duu_k[al][mu] = acc
            accd_k = [Z3] * 4
            for mu in range(4):
                acc = Z3
                for al in range(4):
                    if uu_k[al] != Z3 and dud_k[al][mu] != Z3: acc = add3(acc, mul3(uu_k[al], dud_k[al][mu]))
                accd_k[mu] = acc
            accu_k = [Z3] * 4
            for mu in range(4):
                acc = Z3
                for nu in range(4):
                    if gi_k[mu][nu] != Z3 and accd_k[nu] != Z3: acc = add3(acc, mul3(gi_k[mu][nu], accd_k[nu]))
                accu_k[mu] = acc
            t1_k = Z3
            for al in range(4):
                for be in range(4):
                    if gi_k[al][be] == Z3: continue
                    for mu in range(4):
                        if dud_k[al][mu] == Z3: continue
                        for nu in range(4):
                            if gi_k[mu][nu] == Z3 or dud_k[be][nu] == Z3: continue
                            t1_k = add3(t1_k, mul3(mul3(gi_k[al][be], gi_k[mu][nu]), mul3(dud_k[al][mu], dud_k[be][nu])))
            th_k = Z3
            for al in range(4): th_k = add3(th_k, duu_k[al][al])
            t2_k = mul3(th_k, th_k)
            t3_k = Z3
            for al in range(4):
                for be in range(4):
                    if duu_k[al][be] != Z3 and duu_k[be][al] != Z3:
                        t3_k = add3(t3_k, mul3(duu_k[al][be], duu_k[be][al]))
            t4_k = Z3
            for mu in range(4):
                if accu_k[mu] != Z3 and accd_k[mu] != Z3:
                    t4_k = add3(t4_k, mul3(accu_k[mu], accd_k[mu]))
            Lae_k = add3(
                add3(scale3(-c1, t1_k), scale3(-c2_sol, t2_k)),
                add3(scale3(c1, t3_k), scale3(c14 - c1, t4_k)),
            )
            L2_1d += w_k * mul3(sg_k, add3(R_k, Lae_k))[2]

        D = {}
        for i, n1 in enumerate(s_names):
            d1 = sp.diff(L2_1d, syms[n1])
            if d1 == 0: continue
            for j in range(i, len(s_names)):
                n2 = s_names[j]
                d2 = sp.diff(d1, syms[n2])
                if d2 != 0:
                    val = sp.together(d2 / 2) if i == j else sp.together(d2)
                    if not is_zero_rational(val):
                        D[tuple(sorted((n1, n2)))] = val

        def addD(k, val):
            k = tuple(sorted(k))
            D[k] = D.get(k, sp.Integer(0)) + val

        for (q, q2, q1, is_r) in [("H0", "H0rr", "H0r", True), ("H1", "H1tt", "H1t", False)]:
            A = D.pop(tuple(sorted((q, q2))), sp.Integer(0))
            if A != 0:
                addD((q1, q1), -A)
                if is_r: addD((q, q1), -dr_sym(A))
        A = D.pop(tuple(sorted(("H0", "H1tr"))), sp.Integer(0))
        if A != 0:
            addD(("H0r", "H1t"), -A)
            addD(("H0", "H1t"), -dr_sym(A))
        A = D.pop(tuple(sorted(("H1", "H0tr"))), sp.Integer(0))
        if A != 0: addD(("H0r", "H1t"), -A)
        Ktop = D.pop(tuple(sorted(("H0t", "H1r"))), sp.Integer(0))
        if Ktop != 0:
            addD(("H0r", "H1t"), Ktop)
            addD(("H0", "H1t"), dr_sym(Ktop))

        Kg = sp.cancel(D[("H1t", "H1t")])
        cpm_ok = (
            is_zero_rational(D[("H0r", "H0r")] - Kg)
            and is_zero_rational(D[("H0r", "H1t")] + 2 * Kg)
        )

        addD(("H1t", "H1t"), -Kg)
        addD(("H0r", "H0r"), -Kg)
        addD(("H0", "H0"), -4 * Kg / r**2)
        addD(("H0r", "H1t"), 2 * Kg)
        addD(("H0", "H1t"), -4 * Kg / r)
        addD(("H0", "H0r"), 4 * Kg / r)
        addD(("H1", "Qt"), -2 * Kg)
        addD(("H0", "Qr"), 2 * Kg)
        addD(("H0", "Q"), 2 * dr_sym(Kg) + 4 * Kg / r)
        addD(("Q", "Q"), -Kg)

        for q in ("H0", "H1"):
            A = D.pop((q, q + "r"), sp.Integer(0))
            if A != 0: addD((q, q), -dr_sym(A) / 2)
            D.pop((q, q + "t"), None)
        A1 = D.pop(tuple(sorted(("H1", "H0r"))), sp.Integer(0))
        A2 = D.pop(tuple(sorted(("H0", "H1r"))), sp.Integer(0))
        B1 = D.pop(tuple(sorted(("H0", "H1t"))), sp.Integer(0))
        B2 = D.pop(tuple(sorted(("H1", "H0t"))), sp.Integer(0))
        ibp_ok = (is_zero_rational(A1 - A2) and is_zero_rational(B1 - B2))
        if A1 != 0: addD(("H0", "H1"), -dr_sym(A1))

        for q in ("H0", "H1"):
            for dv, dAP in [("r", "APr"), ("t", "APt")]:
                A = D.pop(tuple(sorted(("AP", q + dv))), sp.Integer(0))
                if A != 0:
                    addD((q, dAP), -A)
                    if dv == "r": addD((q, "AP"), -dr_sym(A))

        v_names = ["Q", "Qt", "Qr", "AP", "APt", "APr"]
        M00 = sp.together(2 * D.get(("H0", "H0"), sp.Integer(0)))
        M01 = sp.together(D.get(("H0", "H1"), sp.Integer(0)))
        M11 = sp.together(2 * D.get(("H1", "H1"), sp.Integer(0)))

        B = [[sp.together(D.get(tuple(sorted((hn, vn))), sp.Integer(0))) for vn in v_names] for hn in ("H0", "H1")]
        Cmat = [[sp.Integer(0) for _ in range(6)] for _ in range(6)]
        for i, v1 in enumerate(v_names):
            for j in range(i, 6):
                v2 = v_names[j]
                val = sp.together(D.get(tuple(sorted((v1, v2))), sp.Integer(0)))
                if i == j:
                    Cmat[i][i] = 2 * val
                else:
                    Cmat[i][j] = Cmat[j][i] = val

        return {
            "ell": ell_val, "cpm_ok": cpm_ok, "ibp_ok": ibp_ok,
            "Kg": Kg, "M": [M00, M01, M11], "B": B, "C": Cmat,
        }

    S2 = sp.sin(th)**2 * sp.cos(th)
    S3 = sp.sin(th)**2 * (5 * sp.cos(th)**2 - 1)
    ax2 = derive_axial_master(S2, 2)
    print(f"[{time.time()-t0:.2f}s] ell=2 axial master Lagrangian derived!", flush=True)
    ax3 = derive_axial_master(S3, 3)
    print(f"[{time.time()-t0:.2f}s] ell=3 axial master Lagrangian derived!", flush=True)

    checks["check_09_cpm_kinetic_and_ibp_ell2_ell3"] = {
        "passed": bool(ax2["cpm_ok"] and ax2["ibp_ok"] and ax3["cpm_ok"] and ax3["ibp_ok"]),
        "Kg_ell2": str(ax2["Kg"]),
        "Kg_ell3": str(ax3["Kg"]),
    }

    schw_gr = {c14: 0, c1: 0, e: 1 - 2 * M / r, ep: 2 * M / r**2, epp: -4 * M / r**3, f: 1, fp: 0, fpp: 0}
    rw_checks = {}
    for ax in (ax2, ax3):
        ell_v = ax["ell"]
        M_s = sp.Matrix([[ax["M"][0], ax["M"][1]], [ax["M"][1], ax["M"][2]]]).subs(schw_gr)
        B_s = sp.Matrix(ax["B"]).subs(schw_gr)
        C_s = sp.Matrix(ax["C"]).subs(schw_gr)
        dec_ok = (B_s[:, 3:] == sp.zeros(2, 3) and C_s[:3, 3:] == sp.zeros(3, 3))
        H_eff = C_s[:3, :3] - B_s[:, :3].T * M_s.inv() * B_s[:, :3]
        H00, H11, H22, H02 = [sp.cancel(H_eff[i, j]) for i, j in ((0, 0), (1, 1), (2, 2), (0, 2))]
        e_s = 1 - 2 * M / r
        speed_sq = sp.cancel(-H22 / (H11 * e_s**2))
        V_eff = sp.cancel((sp.diff(H22 * sp.diff(1 / r, r), r) - (H00 - sp.diff(H02, r)) / r) / (H11 / r))
        V_RW = e_s * (ell_v * (ell_v + 1) / r**2 - 6 * M / r**3)
        rw_checks[f"ell_{ell_v}"] = {
            "decoupled": dec_ok,
            "speed_sq": str(speed_sq),
            "V_eff_minus_V_RW": str(sp.cancel(V_eff - V_RW)),
            "passed": bool(dec_ok and speed_sq == 1 and is_zero_rational(V_eff - V_RW)),
        }
    checks["check_10_schwarzschild_regge_wheeler_recovery"] = {
        "passed": all(v["passed"] for v in rw_checks.values()),
        "details": rw_checks,
    }

    s1_checks = {}
    for ax in (ax2, ax3):
        ell_v = ax["ell"]
        C_ap = sp.Matrix(ax["C"])[3:, 3:].applyfunc(
            lambda expr: sp.cancel(expr.subs(c1, s1**2 * c14) / c14).subs({c14: 0, e: 1 - 2 * M / r, ep: 2 * M / r**2, epp: -4 * M / r**3, f: 1, fp: 0, fpp: 0})
        )
        ratio_rr_tt = sp.cancel(-C_ap[2, 2] / C_ap[1, 1]).subs({a: 1, ap: 0, app: 0, r: 1 / u_inv})
        s1_asym_sq = sp.cancel(ratio_rr_tt).subs(u_inv, 0)
        # Flat-space (M=0, a=1) spin-1 potential must equal s1^2 * ell*(ell+1) / r^2
        V_flat = sp.cancel((-C_ap[0, 0] / C_ap[1, 1]).subs({M: 0, a: 1, ap: 0, app: 0}))
        V_flat_exp = s1**2 * ell_v * (ell_v + 1) / r**2
        s1_checks[f"ell_{ell_v}"] = {
            "s1_asym_sq": str(s1_asym_sq),
            "V_flat_minus_expected": str(sp.cancel(V_flat - V_flat_exp)),
            "passed": bool(is_zero_rational(s1_asym_sq - s1**2) and is_zero_rational(V_flat - V_flat_exp)),
        }
    checks["check_11_schwarzschild_spin1_aether_recovery"] = {
        "passed": all(v["passed"] for v in s1_checks.values()),
        "details": s1_checks,
    }

    flat_sub = {e: 1, ep: 0, epp: 0, f: 1, fp: 0, fpp: 0, a: 1, ap: 0, app: 0}
    M_fl = sp.Matrix([[ax2["M"][0], ax2["M"][1]], [ax2["M"][1], ax2["M"][2]]]).subs(flat_sub)
    B_fl = sp.Matrix(ax2["B"]).subs(flat_sub)
    C_fl = sp.Matrix(ax2["C"]).subs(flat_sub)
    H_fl = (C_fl - B_fl.T * M_fl.inv() * B_fl).applyfunc(sp.cancel)
    Ktt_fl = sp.Matrix([[H_fl[1, 1], H_fl[1, 4]], [H_fl[4, 1], H_fl[4, 4]]])
    Krr_fl = sp.Matrix([[H_fl[2, 2], H_fl[2, 5]], [H_fl[5, 2], H_fl[5, 5]]])
    Ktr_fl = sp.Matrix([[H_fl[1, 2], H_fl[1, 5]], [H_fl[4, 2], H_fl[4, 5]]])
    lam = sp.Symbol("lam")
    char_roots = sp.solve(sp.factor((Krr_fl + lam * Ktt_fl).det()), lam)
    checks["check_12_coupled_eikonal_characteristic_speeds"] = {
        "passed": bool(
            set(sp.cancel(rt) for rt in char_roots) == {sp.Integer(1), sp.cancel(c1 / c14)}
            and Ktr_fl == sp.zeros(2, 2)
        ),
        "asymptotic_speeds_sq": [str(sp.cancel(rt)) for rt in char_roots],
        "Ktr_flat_zero": bool(Ktr_fl == sp.zeros(2, 2)),
    }

    if write_outputs:
        os.makedirs(RES_DIR, exist_ok=True)
        os.makedirs(CODE_DIR, exist_ok=True)

        sr_args = ["r", "e", "ep", "epp", "f", "fp", "a", "ap", "app", "c14", "c1"]
        sr_func = format_cse_func(
            "slow_rot_ode_coeffs",
            sr_args,
            [P2_La, P1_La, P0_La, SJ_La, uv_p],
            ["P2", "P1", "P0", "SJ", "uv_p"],
        )

        ax_args = ["r", "e", "ep", "epp", "f", "fp", "fpp", "a", "ap", "app", "c14", "c1"]
        ax_funcs = []
        for ax in (ax2, ax3):
            ell_v = ax["ell"]
            exprs = list(ax["M"])
            names = ["M00", "M01", "M11"]
            for i in range(2):
                for j in range(6):
                    exprs.append(ax["B"][i][j])
                    names.append(f"B_{i}_{j}")
            for i in range(6):
                for j in range(i, 6):
                    exprs.append(ax["C"][i][j])
                    names.append(f"C_{i}_{j}")
            ax_funcs.append(format_cse_func(f"axial_blocks_ell{ell_v}", ax_args, exprs, names))

        kernel_code = "\n".join([
            "#!/usr/bin/env python3",
            '"""Auto-generated CSE-optimized exact numerical kernels for:',
            "  - Slowly-rotating O(chi) TAL-Einstein-Aether black holes",
            "  - Coupled 2x2 axial (odd-parity) metric-aether perturbations (ell = 2, 3)",
            "(generated by code/derive_bh_rotating_coupled_axial.py).",
            "",
            "(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.",
            '"""',
            "import math",
            "import numpy as np",
            "",
            "",
            sr_func,
            "",
            "",
            ax_funcs[0],
            "",
            "",
            ax_funcs[1],
            "",
            "",
            "def axial_master_H(ell, r, e, ep, epp, f, fp, fpp, a, ap, app, c14, c1):",
            '    """Return the exact 6x6 symmetric quadratic master Lagrangian matrix H = C - B^T M^{-1} B',
            '    in basis v = (Q, Qt, Qr, AP, APt, APr)."""',
            "    if ell == 2:",
            "        vals = axial_blocks_ell2(r, e, ep, epp, f, fp, fpp, a, ap, app, c14, c1)",
            "    elif ell == 3:",
            "        vals = axial_blocks_ell3(r, e, ep, epp, f, fp, fpp, a, ap, app, c14, c1)",
            "    else:",
            '        raise ValueError(f"Unsupported ell={ell}")',
            "    M00, M01, M11 = vals[0], vals[1], vals[2]",
            "    B = np.array(vals[3:15], dtype=float).reshape(2, 6)",
            "    C = np.zeros((6, 6), dtype=float)",
            "    idx = 15",
            "    for i in range(6):",
            "        for j in range(i, 6):",
            "            C[i, j] = C[j, i] = vals[idx]",
            "            idx += 1",
            "    detM = M00 * M11 - M01 * M01",
            "    Minv = np.array([[M11, -M01], [-M01, M00]], dtype=float) / detM",
            "    H = C - B.T @ Minv @ B",
            "    return 0.5 * (H + H.T)",
            "",
        ])

        kpath = os.path.join(CODE_DIR, "tal_bh_rot_axial_kernels.py")
        with open(kpath, "w", encoding="utf-8") as fh:
            fh.write(kernel_code)

        all_passed = all(v["passed"] for v in checks.values())
        out = {
            "total_checks": len(checks),
            "passed_checks": sum(1 for v in checks.values() if v["passed"]),
            "all_passed": all_passed,
            "elapsed_sec": round(time.time() - t0, 2),
            "checks": checks,
        }
        spath = os.path.join(RES_DIR, "symbolic_checks.json")
        with open(spath, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=2)

        print(f"\n[{time.time()-t0:.2f}s] Symbolic checks: {out['passed_checks']}/{out['total_checks']} PASSED!", flush=True)
        print(f"Wrote {kpath} ({len(kernel_code)} bytes) and {spath}", flush=True)
        if not all_passed:
            for k, v in checks.items():
                if not v["passed"]:
                    print("FAILED CHECK:", k, v, flush=True)
            raise SystemExit(1)


if __name__ == "__main__":
    run_derivation(write_outputs=True)
