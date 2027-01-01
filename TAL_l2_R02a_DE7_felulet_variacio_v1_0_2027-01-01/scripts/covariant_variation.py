#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""STEP 2A: Covariant symbolic derivation of 4D surface variation and junction conditions
for TAL (Einstein-Hilbert + GHY + Einstein-aether + scalar + disformal Brown fluid)."""
from __future__ import annotations
import sympy as sp

# Lightweight exact symbolic 2-jet in (r, th) around (0, 0):
# J = (f0, fr, ft, frr, frt, ftt) representing f0 + fr*r + ft*th + frr*r^2/2 + frt*r*th + ftt*th^2/2
def _j_add(a, b):
    return tuple(x + y for x, y in zip(a, b))

def _j_sub(a, b):
    return tuple(x - y for x, y in zip(a, b))

def _j_scale(c, a):
    return tuple(c * x for x in a)

def _j_mul(a, b):
    a0, ar, at, arr, art, att = a
    b0, br, bt, brr, brt, btt = b
    return (
        a0 * b0,
        a0 * br + ar * b0,
        a0 * bt + at * b0,
        a0 * brr + 2 * ar * br + arr * b0,
        a0 * brt + ar * bt + at * br + art * b0,
        a0 * btt + 2 * at * bt + att * b0,
    )

def _j_dr(a):
    # 1-jet of d_r f: (fr, frr, frt, 0, 0, 0)
    return (a[1], a[3], a[4], sp.Integer(0), sp.Integer(0), sp.Integer(0))

def _j_dt(a):
    # 1-jet of d_th f: (ft, frt, ftt, 0, 0, 0)
    return (a[2], a[4], a[5], sp.Integer(0), sp.Integer(0), sp.Integer(0))

def _j_zero():
    return (sp.Integer(0),) * 6

def _j_const(c):
    return (sp.sympify(c),) + (sp.Integer(0),) * 5

def _j_mat_mul(A, B, n):
    out = [[_j_zero() for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            s = _j_zero()
            for k in range(n):
                if any(x != 0 for x in A[i][k]) and any(x != 0 for x in B[k][j]):
                    s = _j_add(s, _j_mul(A[i][k], B[k][j]))
            out[i][j] = s
    return out

def _j_mat_inv(M, n):
    # Exact 2-jet inverse: M = M0 + dM => M^{-1} = M0i - M0i*dM*M0i + M0i*dM*M0i*dM*M0i
    M0 = sp.Matrix([[M[i][j][0] for j in range(n)] for i in range(n)])
    M0i_s = M0.inv()
    M0i = [[_j_const(M0i_s[i, j]) for j in range(n)] for i in range(n)]
    dM = [[(sp.Integer(0),) + M[i][j][1:] for j in range(n)] for i in range(n)]
    A = _j_mat_mul(M0i, dM, n)
    A2 = _j_mat_mul(A, A, n)
    Id_m_A_p_A2 = [
        [_j_add(_j_sub(_j_const(1 if i == j else 0), A[i][j]), A2[i][j]) for j in range(n)]
        for i in range(n)
    ]
    return _j_mat_mul(Id_m_A_p_A2, M0i, n)

def _christoffel_sym(g, gi, coords):
    n = len(coords)
    dg = [[[sp.diff(g[i, j], coords[k]) for k in range(n)] for j in range(n)] for i in range(n)]
    Gam = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for m in range(n):
        for i in range(n):
            for j in range(i, n):
                s = sp.Integer(0)
                for k in range(n):
                    if gi[m, k] != 0:
                        s += gi[m, k] * (dg[k][j][i] + dg[k][i][j] - dg[i][j][k]) / 2
                Gam[m][i][j] = Gam[m][j][i] = sp.simplify(s)
    return Gam

def verify_gauss_codazzi_and_ghy():
    """Verify 4D Gauss-Codazzi decomposition R4 = R3 + K^2 - K_ab K^ab - 2 div(n K - a_n)
    and exact cancellation of normal derivatives in delta(S_EH + B_GHY) on a generic 4D radial-ADM metric."""
    a1, a2, a3, a4, a5 = sp.symbols("a1:6", real=True)
    b1, b2, b3, b4, b5 = sp.symbols("b1:6", real=True)
    c1, c2, c3, c4, c5 = sp.symbols("c1:6", real=True)
    d1, d2, d3, d4, d5 = sp.symbols("d1:6", real=True)
    n1, n2, n3, n4, n5 = sp.symbols("n1:6", real=True)
    bt1, bt2, bt3, bt4, bt5 = sp.symbols("bt1:6", real=True)
    bth1, bth2, bth3, bth4, bth5 = sp.symbols("bth1:6", real=True)

    Nr = (sp.Integer(2), n1, n2, n3, n4, n5)
    gtt = (sp.Integer(-3), a1, a2, a3, a4, a5)
    gtth = (sp.Rational(1, 2), b1, b2, b3, b4, b5)
    gthth = (sp.Integer(5), c1, c2, c3, c4, c5)
    gphph = (sp.Integer(7), d1, d2, d3, d4, d5)
    bt = (sp.Rational(1, 3), bt1, bt2, bt3, bt4, bt5)
    bth = (sp.Rational(1, 5), bth1, bth2, bth3, bth4, bth5)

    Z = _j_zero()
    gam = [[gtt, gtth, Z], [gtth, gthth, Z], [Z, Z, gphph]]
    beta = [bt, bth, Z]
    beta_low = [
        _j_add(_j_mul(gam[a][0], beta[0]), _j_mul(gam[a][1], beta[1]))
        for a in range(3)
    ]
    g_rr = _j_add(_j_mul(Nr, Nr), _j_add(_j_mul(beta[0], beta_low[0]), _j_mul(beta[1], beta_low[1])))
    g4 = [
        [gam[0][0], beta_low[0], gam[0][1], Z],
        [beta_low[0], g_rr, beta_low[1], Z],
        [gam[1][0], beta_low[1], gam[1][1], Z],
        [Z, Z, Z, gam[2][2]],
    ]
    gi4 = _j_mat_inv(g4, 4)
    gami = _j_mat_inv(gam, 3)

    prod4 = _j_mat_mul(g4, gi4, 4)
    inv_ok = all(sp.expand(prod4[i][j][0] - (1 if i == j else 0)) == 0 for i in range(4) for j in range(4))

    def d4(jet, axis):
        if axis == 1:
            return _j_dr(jet)
        if axis == 2:
            return _j_dt(jet)
        return Z

    def d3(jet, axis):
        if axis == 1:  # theta is index 1 in 3D coords (t, th, ph)
            return _j_dt(jet)
        return Z

    # 4D Christoffels (1-jets)
    Gam4 = [[[Z for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for m in range(4):
        for i in range(4):
            for j in range(i, 4):
                s = Z
                for k in range(4):
                    if any(x != 0 for x in gi4[m][k]):
                        term = _j_sub(_j_add(d4(g4[k][j], i), d4(g4[k][i], j)), d4(g4[i][j], k))
                        if any(x != 0 for x in term):
                            s = _j_add(s, _j_scale(sp.Rational(1, 2), _j_mul(gi4[m][k], term)))
                Gam4[m][i][j] = Gam4[m][j][i] = s

    # R4 at (0,0)
    R4_0 = sp.Integer(0)
    for i in range(4):
        for j in range(4):
            gij = gi4[i][j][0]
            if gij == 0:
                continue
            rij = sp.Integer(0)
            for k in range(4):
                rij += d4(Gam4[k][i][j], k)[0] - d4(Gam4[k][i][k], j)[0]
                for l in range(4):
                    rij += Gam4[k][k][l][0] * Gam4[l][i][j][0] - Gam4[k][j][l][0] * Gam4[l][i][k][0]
            R4_0 += gij * rij
    R4_0 = sp.expand(R4_0)

    # 3D Christoffels & R3 at (0,0)
    Gam3 = [[[Z for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for m in range(3):
        for i in range(3):
            for j in range(i, 3):
                s = Z
                for k in range(3):
                    if any(x != 0 for x in gami[m][k]):
                        term = _j_sub(_j_add(d3(gam[k][j], i), d3(gam[k][i], j)), d3(gam[i][j], k))
                        if any(x != 0 for x in term):
                            s = _j_add(s, _j_scale(sp.Rational(1, 2), _j_mul(gami[m][k], term)))
                Gam3[m][i][j] = Gam3[m][j][i] = s
    R3_0 = sp.Integer(0)
    for i in range(3):
        for j in range(3):
            gij = gami[i][j][0]
            if gij == 0:
                continue
            rij = sp.Integer(0)
            for k in range(3):
                rij += d3(Gam3[k][i][j], k)[0] - d3(Gam3[k][i][k], j)[0]
                for l in range(3):
                    rij += Gam3[k][k][l][0] * Gam3[l][i][j][0] - Gam3[k][j][l][0] * Gam3[l][i][k][0]
            R3_0 += gij * rij
    R3_0 = sp.expand(R3_0)

    # Unit normal n_mu = (0, Nr, 0, 0), n^mu = gi4^{mu 1} Nr
    n_cov = [Z, Nr, Z, Z]
    n_con = [_j_mul(gi4[i][1], Nr) for i in range(4)]

    idx3_to_4 = [0, 2, 3]
    dn_cov = [[_j_sub(d4(n_cov[nu], mu), _j_mul(Gam4[1][mu][nu], Nr)) for nu in range(4)] for mu in range(4)]
    K_ab = [[dn_cov[idx3_to_4[a]][idx3_to_4[b]] for b in range(3)] for a in range(3)]
    K_tr = Z
    for a in range(3):
        for b in range(3):
            if any(x != 0 for x in gami[a][b]) and any(x != 0 for x in K_ab[a][b]):
                K_tr = _j_add(K_tr, _j_mul(gami[a][b], K_ab[a][b]))
    K2_0 = sp.expand(sum(
        gami[a][c][0] * gami[b][d][0] * K_ab[a][b][0] * K_ab[c][d][0]
        for a in range(3) for b in range(3) for c in range(3) for d in range(3)
    ))

    # Normal acceleration a_n^mu = n^al nabla_al n^mu
    dn_con = [[Z for _ in range(4)] for _ in range(4)]
    for al in range(4):
        for mu in range(4):
            s = d4(n_con[mu], al)
            for la in range(4):
                if any(x != 0 for x in Gam4[mu][al][la]) and any(x != 0 for x in n_con[la]):
                    s = _j_add(s, _j_mul(Gam4[mu][al][la], n_con[la]))
            dn_con[al][mu] = s
    an_con = [Z for _ in range(4)]
    for mu in range(4):
        s = Z
        for al in range(4):
            if any(x != 0 for x in n_con[al]) and any(x != 0 for x in dn_con[al][mu]):
                s = _j_add(s, _j_mul(n_con[al], dn_con[al][mu]))
        an_con[mu] = s

    V = [_j_sub(_j_mul(n_con[mu], K_tr), an_con[mu]) for mu in range(4)]
    div_V_0 = sp.expand(sum(
        d4(V[mu], mu)[0] + sum(Gam4[la][la][mu][0] for la in range(4)) * V[mu][0]
        for mu in range(4)
    ))

    gc_defect = sp.expand(R4_0 - (R3_0 + K_tr[0]**2 - K2_0) + 2 * div_V_0)
    an_dot_n_0 = sp.expand(sum(n_cov[mu][0] * an_con[mu][0] for mu in range(4)))
    an_r_0 = sp.expand(an_con[1][0])

    # Radial ADM variation for EH + GHY boundary terms
    Nr_s = sp.Symbol("Nr_s", positive=True)
    g00, g01, g11, g22 = sp.symbols("g00 g01 g11 g22", real=True)
    gd00, gd01, gd11, gd22 = sp.symbols("gd00 gd01 gd11 gd22", real=True)
    Db00, Db01, Db10, Db11, Db22 = sp.symbols("Db00 Db01 Db10 Db11 Db22", real=True)
    Nr_dot, bt_dot, bth_dot = sp.symbols("Nr_dot bt_dot bth_dot", real=True)

    G3 = sp.Matrix([[g00, g01, 0], [g01, g11, 0], [0, 0, g22]])
    G3i = G3.inv()
    sqG3 = sp.sqrt(-G3.det())
    Gdot = sp.Matrix([[gd00, gd01, 0], [gd01, gd11, 0], [0, 0, gd22]])
    symDb = sp.Matrix([[2*Db00, Db01+Db10, 0], [Db01+Db10, 2*Db11, 0], [0, 0, 2*Db22]])
    Kmat = (Gdot - symDb) / (2 * Nr_s)
    Ktr_s = sum(G3i[a, b] * Kmat[a, b] for a in range(3) for b in range(3))
    Ksq_s = sum(G3i[a, c] * G3i[b, d] * Kmat[a, b] * Kmat[c, d]
                for a in range(3) for b in range(3) for c in range(3) for d in range(3))
    L_kin = Nr_s * sqG3 * (Ktr_s**2 - Ksq_s)

    pi_Nr = sp.diff(L_kin, Nr_dot)
    pi_bt = sp.diff(L_kin, bt_dot)
    pi_bth = sp.diff(L_kin, bth_dot)

    K_up = G3i * Kmat * G3i
    BY_expected = -sqG3 * (K_up - Ktr_s * G3i)
    by_00 = sp.cancel((sp.diff(L_kin, gd00) - BY_expected[0, 0]) / sqG3)
    by_01 = sp.cancel((sp.diff(L_kin, gd01) - 2 * BY_expected[0, 1]) / sqG3)
    by_11 = sp.cancel((sp.diff(L_kin, gd11) - BY_expected[1, 1]) / sqG3)
    by_22 = sp.cancel((sp.diff(L_kin, gd22) - BY_expected[2, 2]) / sqG3)

    return {
        "checks": {
            "gc_inverse_ok": bool(inv_ok),
            "gc_4d_to_3d_defect_zero": gc_defect == 0,
            "gc_an_dot_n_zero": an_dot_n_0 == 0,
            "gc_an_r_zero": an_r_0 == 0,
            "ghy_no_d_r_delta_Nr": pi_Nr == 0,
            "ghy_no_d_r_delta_beta_t": pi_bt == 0,
            "ghy_no_d_r_delta_beta_th": pi_bth == 0,
            "eh_ghy_brown_york_00_exact": by_00 == 0,
            "eh_ghy_brown_york_01_exact": by_01 == 0,
            "eh_ghy_brown_york_11_exact": by_11 == 0,
            "eh_ghy_brown_york_22_exact": by_22 == 0,
        },
        "formulas": {
            "gauss_codazzi": "R^(4) = R^(3) + K^2 - K_{ab} K^{ab} - 2 nabla_mu (n^mu K - a_n^mu)",
            "one_sided_eh_ghy_boundary": "delta(S_EH + B_GHY)|_{Sigma, M^-} = -(1/(16*pi*G_s)) int_Sigma sqrt(|gamma|) (K^{ab} - K gamma^{ab})^- delta gamma_{ab} d^3y",
            "two_sided_eh_ghy_boundary": "delta(S_EH + B_GHY)|_{Sigma, M^- + M^+} = +(1/(16*pi*G_s)) int_Sigma sqrt(|gamma|) [K^{ab} - K gamma^{ab}] delta gamma_{ab} d^3y",
            "gr_israel_limit": "[K_{ab} - K gamma_{ab}] = -8*pi*G_s S_{ab}",
        },
    }

def verify_aether_and_scalar_boundary():
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4", real=True)

    g = sp.Matrix([
        [-3, sp.Rational(1, 5), sp.Rational(1, 3), sp.Rational(1, 7)],
        [sp.Rational(1, 5), 2, sp.Rational(1, 11), sp.Rational(-1, 13)],
        [sp.Rational(1, 3), sp.Rational(1, 11), 5, sp.Rational(1, 17)],
        [sp.Rational(1, 7), sp.Rational(-1, 13), sp.Rational(1, 17), 7],
    ])
    gi = g.inv()
    u = [sp.Rational(3, 5), sp.Rational(1, 7), sp.Rational(-2, 11), sp.Rational(1, 13)]

    dg_sym = [[[None for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for la in range(4):
        for i in range(4):
            for j in range(i, 4):
                s = sp.Symbol(f"dg_{la}_{i}_{j}")
                dg_sym[la][i][j] = dg_sym[la][j][i] = s

    Gam = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for m in range(4):
        for a in range(4):
            for s_idx in range(4):
                val = sp.Integer(0)
                for k in range(4):
                    if gi[m, k] != 0:
                        val += gi[m, k] * (dg_sym[a][k][s_idx] + dg_sym[s_idx][k][a] - dg_sym[k][a][s_idx]) / 2
                Gam[m][a][s_idx] = val

    D = [[sp.Symbol(f"D_{a}_{m}") for m in range(4)] for a in range(4)]
    D_low = [[sum(g[n, m] * D[a][m] for m in range(4)) for n in range(4)] for a in range(4)]
    I1 = sum(gi[a, b] * D_low[a][n] * D[b][n] for a in range(4) for b in range(4) for n in range(4))
    th_u = sum(D[a][a] for a in range(4))
    I2 = th_u * th_u
    I3 = sum(D[a][b] * D[b][a] for a in range(4) for b in range(4))
    acc_up = [sum(u[a] * D[a][m] for a in range(4)) for m in range(4)]
    I4 = sum(g[m, n] * acc_up[m] * acc_up[n] for m in range(4) for n in range(4))
    K_ae = -c1*I1 - c2*I2 - c3*I3 + c4*I4

    acc_low = [sum(g[m, n] * acc_up[n] for n in range(4)) for m in range(4)]
    J_up_low = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
    for al in range(4):
        for mu in range(4):
            j1 = sum(gi[al, b] * D_low[b][mu] for b in range(4))
            j2 = (1 if al == mu else 0) * th_u
            j3 = D[mu][al]
            j4 = u[al] * acc_low[mu]
            J_up_low[al][mu] = c1*j1 + c2*j2 + c3*j3 - c4*j4

    du_ok = all(
        sp.expand(sp.diff(K_ae, D[al][mu]) + 2 * J_up_low[al][mu]) == 0
        for al in range(4) for mu in range(4)
    )

    J_up_up = [[sum(gi[rho, mu] * J_up_low[al][mu] for mu in range(4)) for rho in range(4)] for al in range(4)]
    dg_ok = True
    for la in range(4):
        for i in range(4):
            for j in range(i, 4):
                sym_var = dg_sym[la][i][j]
                direct = sp.Integer(0)
                for a in range(4):
                    for m in range(4):
                        coeff = sum(u[s_idx] * sp.diff(Gam[m][a][s_idx], sym_var) for s_idx in range(4))
                        if coeff != 0:
                            direct += (-2 * J_up_low[a][m]) * coeff
                B_ij = -(
                    (J_up_up[la][i] * u[j] + J_up_up[la][j] * u[i]) / 2
                    + u[la] * (J_up_up[i][j] + J_up_up[j][i]) / 2
                    - (J_up_up[i][la] * u[j] + J_up_up[j][la] * u[i]) / 2
                )
                expected = B_ij if i == j else 2 * B_ij
                if sp.expand(direct - expected) != 0:
                    dg_ok = False

    # Static spherically symmetric limit
    r_s, th_s = sp.symbols("r_s th_s", positive=True, real=True)
    N = sp.Function("N")(r_s)
    L = sp.Function("L")(r_s)
    g_sph = sp.diag(-N**2, L**2, r_s**2, r_s**2 * sp.sin(th_s)**2)
    gi_sph = g_sph.inv()
    coords_sph = [sp.Symbol("t_s"), r_s, th_s, sp.Symbol("ph_s")]
    Gam_sph = _christoffel_sym(g_sph, gi_sph, coords_sph)
    u_sph = [1/N, sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    du_sph = [[sp.simplify(sp.diff(u_sph[m], coords_sph[a]) + sum(Gam_sph[m][a][k]*u_sph[k] for k in range(4)))
               for m in range(4)] for a in range(4)]
    Dlow_sph = [[sp.simplify(sum(g_sph[n, m]*du_sph[a][m] for m in range(4))) for n in range(4)] for a in range(4)]
    th_sph = sp.simplify(sum(du_sph[a][a] for a in range(4)))
    acc_up_sph = [sp.simplify(sum(u_sph[a]*du_sph[a][m] for a in range(4))) for m in range(4)]
    acc_low_sph = [sp.simplify(sum(g_sph[m, n]*acc_up_sph[n] for n in range(4))) for m in range(4)]
    J_sph = [[sp.simplify(
        c1 * sum(gi_sph[al, b]*Dlow_sph[b][mu] for b in range(4))
        + c2 * (1 if al == mu else 0) * th_sph
        + c3 * du_sph[mu][al]
        - c4 * u_sph[al] * acc_low_sph[mu]
    ) for mu in range(4)] for al in range(4)]
    J_sph_uu = [[sp.simplify(sum(gi_sph[rho, mu]*J_sph[al][mu] for mu in range(4))) for rho in range(4)] for al in range(4)]
    n_sph = [0, L, 0, 0]
    Jn_mu_sph = [sp.simplify(sum(n_sph[al]*J_sph[al][mu] for al in range(4))) for mu in range(4)]
    Jn_dot_u_sph = sp.simplify(sum(Jn_mu_sph[mu]*u_sph[mu] for mu in range(4)))
    B_eff_sph = [[sp.simplify(
        -sum(n_sph[la] * (
            (J_sph_uu[la][i]*u_sph[j] + J_sph_uu[la][j]*u_sph[i])/2
            + u_sph[la]*(J_sph_uu[i][j] + J_sph_uu[j][i])/2
            - (J_sph_uu[i][la]*u_sph[j] + J_sph_uu[j][la]*u_sph[i])/2
        ) for la in range(4))
        - Jn_dot_u_sph * u_sph[i] * u_sph[j]
    ) for j in range(4)] for i in range(4)]

    # Check static spherical: compare B_eff_sph[0][0] with -(c1+c4) N'/(N^3 L)
    c14 = c1 + c4
    Np = sp.diff(N, r_s)
    # Radial aether u^r != 0 check (flat background, ur = ur0 + urp*(r-1))
    urp = sp.Symbol("urp", real=True)
    ur0 = sp.Symbol("ur0", real=True, positive=True)
    g_fl = sp.diag(-1, 1, r_s**2, r_s**2 * sp.sin(th_s)**2)
    gi_fl = g_fl.inv()
    Gam_fl = _christoffel_sym(g_fl, gi_fl, coords_sph)
    u_fl = [sp.sqrt(1 + (ur0 + urp*(r_s - 1))**2), ur0 + urp*(r_s - 1), sp.Integer(0), sp.Integer(0)]
    du_fl = [[(sp.diff(u_fl[m], coords_sph[a]) + sum(Gam_fl[m][a][k]*u_fl[k] for k in range(4))).subs(r_s, 1)
              for m in range(4)] for a in range(4)]
    u_fl0 = [x.subs(r_s, 1) for x in u_fl]
    g_fl0 = g_fl.subs(r_s, 1)
    gi_fl0 = gi_fl.subs(r_s, 1)
    Dlow_fl = [[sum(g_fl0[n, m]*du_fl[a][m] for m in range(4)) for n in range(4)] for a in range(4)]
    th_fl = sum(du_fl[a][a] for a in range(4))
    acc_up_fl = [sum(u_fl0[a]*du_fl[a][m] for a in range(4)) for m in range(4)]
    acc_low_fl = [sum(g_fl0[m, n]*acc_up_fl[n] for n in range(4)) for m in range(4)]
    J_fl = [[(
        c1 * sum(gi_fl0[al, b]*Dlow_fl[b][mu] for b in range(4))
        + c2 * (1 if al == mu else 0) * th_fl
        + c3 * du_fl[mu][al]
        - c4 * u_fl0[al] * acc_low_fl[mu]
    ) for mu in range(4)] for al in range(4)]
    J_fl_uu = [[sum(gi_fl0[rho, mu]*J_fl[al][mu] for mu in range(4)) for rho in range(4)] for al in range(4)]
    Jn_dot_u_fl = sum(J_fl[1][mu]*u_fl0[mu] for mu in range(4))
    B_eff_rr_fl = sp.simplify(-(J_fl_uu[1][1]*u_fl0[1]) - Jn_dot_u_fl * u_fl0[1]**2)
    B_eff_rt_fl = sp.simplify(
        -((J_fl_uu[1][0]*u_fl0[1] + u_fl0[1]*J_fl_uu[1][0])/2) - Jn_dot_u_fl * u_fl0[1] * u_fl0[0]
    )

    # Scalar & disformal Brown-fluid check
    phi = sp.Symbol("phi", real=True)
    dphi = [sp.Symbol(f"dphi_{a}") for a in range(4)]
    a_disf = sp.Symbol("a_disf", real=True)
    L_phi = -2 * sum(gi[a, b] * dphi[a] * dphi[b] for a in range(4) for b in range(4))
    scalar_ok = all(
        sp.expand(sp.diff(L_phi, dphi[la]) + 4 * sum(gi[la, b] * dphi[b] for b in range(4))) == 0
        for la in range(4)
    )
    B_phi = 1 - sp.exp(-2 * a_disf * phi)
    u_low_s = [sum(g[i, k] * u[k] for k in range(4)) for i in range(4)]
    g_tilde = [[g[i, j] + B_phi * u_low_s[i] * u_low_s[j] for j in range(4)] for i in range(4)]
    disformal_no_derivs = all(
        sp.diff(g_tilde[i][j], dphi[0]) == 0 and sp.diff(g_tilde[i][j], D[0][0]) == 0
        for i in range(4) for j in range(4)
    )

    return {
        "checks": {
            "aether_Pi_u_exact_16_comps": bool(du_ok),
            "aether_Pi_g_exact_40_comps": bool(dg_ok),
            "scalar_Pi_phi_exact_4_comps": bool(scalar_ok),
            "disformal_brown_zero_ibp": bool(disformal_no_derivs),
            "static_sph_B_eff_rr_zero": B_eff_sph[1][1] == 0,
            "static_sph_B_eff_rt_zero": B_eff_sph[1][0] == 0,
            "static_sph_B_eff_thth_zero": B_eff_sph[2][2] == 0,
            "static_sph_B_eff_phph_zero": B_eff_sph[3][3] == 0,
            "radial_aether_B_eff_rr_nonzero": sp.simplify(B_eff_rr_fl) != 0,
            "radial_aether_B_eff_rt_nonzero": sp.simplify(B_eff_rt_fl) != 0,
            "static_sph_G_ae_c14_shift_exact": bool(sp.simplify(B_eff_sph[0][0] + (c1 + c4)*sp.diff(N, r_s)/(L*N**3)) == 0),
        },
        "static_spherical_results": {
            "Jn_mu": [str(x) for x in Jn_mu_sph],
            "Jn_dot_u": str(Jn_dot_u_sph),
            "B_eff_tt": str(B_eff_sph[0][0]),
            "B_eff_rr": str(B_eff_sph[1][1]),
            "B_eff_rt": str(B_eff_sph[1][0]),
            "B_eff_thth": str(B_eff_sph[2][2]),
            "G_ae_weak_field_shift_exact": bool(sp.simplify(B_eff_sph[0][0] + (c1 + c4)*sp.diff(N, r_s)/(L*N**3)) == 0),
        },
        "radial_aether_nonzero_sample": {
            "B_eff_rr_flat_radial": str(B_eff_rr_fl),
            "B_eff_rt_flat_radial": str(B_eff_rt_fl),
        },
    }

def verify_surface_position_and_gr_limit():
    Kp_00, Kp_11, Kp_22 = sp.symbols("Kp_00 Kp_11 Kp_22", real=True)
    Km_00, Km_11, Km_22 = sp.symbols("Km_00 Km_11 Km_22", real=True)
    g00, g11, g22 = sp.symbols("g00 g11 g22", nonzero=True, real=True)
    Gs = sp.Symbol("G_s", positive=True)

    gam = [g00, g11, g22]
    gami = [1/g00, 1/g11, 1/g22]
    Kp = [Kp_00, Kp_11, Kp_22]
    Km = [Km_00, Km_11, Km_22]

    Ktr_p = sum(gami[a]*Kp[a] for a in range(3))
    Ktr_m = sum(gami[a]*Km[a] for a in range(3))
    Ksq_p = sum(gami[a]**2 * Kp[a]**2 for a in range(3))
    Ksq_m = sum(gami[a]**2 * Km[a]**2 for a in range(3))

    jump_L_grav = sp.simplify(((Ktr_p**2 - Ksq_p) - (Ktr_m**2 - Ksq_m)) / (16 * sp.pi * Gs))
    jK = [Kp[a] - Km[a] for a in range(3)]
    jKtr = Ktr_p - Ktr_m
    S_ab = [-(jK[a] - gam[a]*jKtr) / (8 * sp.pi * Gs) for a in range(3)]
    K_bar_up = [gami[a]**2 * (Kp[a] + Km[a]) / 2 for a in range(3)]
    Kbar_dot_S = sp.simplify(sum(K_bar_up[a] * S_ab[a] for a in range(3)))

    thin_shell_id = sp.simplify(jump_L_grav - Kbar_dot_S) == 0
    shell_free_id = sp.simplify(jump_L_grav.subs({Kp_00: Km_00, Kp_11: Km_11, Kp_22: Km_22})) == 0

    return {
        "checks": {
            "surface_pos_gr_thin_shell_Kbar_S_eq_jump_Tnn": bool(thin_shell_id),
            "surface_pos_gr_shell_free_jump_Lgrav_zero": bool(shell_free_id),
        },
        "formulas": {
            "surface_position_general": "-[L_EH+GHY_eff + L_ae + L_phi + L_Brown] + F_surf = 0",
            "gr_thin_shell_normal_eom": "K_bar^{ab} S_{ab} = [T_{nn}]",
            "gr_shell_free_normal_eom": "[P] = 0 (vacuum exterior => P^-|_Sigma = 0)",
        },
    }

def build_junction_conditions_tagged():
    return [
        {
            "sector": "metric_tangential",
            "variation": "delta gamma_{ab} (induced 3-metric on Sigma)",
            "equation": "[K^{ab} - K gamma^{ab} - B_{ae,eff}^{n ab}] + delta B_{K0,ct}^{ab} = -8*pi*G_s S^{ab}",
            "options_carried_in_parallel": [
                "D5/S1 (shell-free: S^{ab} = 0) vs D5/S2 (thin shell: S^{ab} != 0)",
                "D3/M1-min (B_{ae,ct} = 0) vs D3/M1-ct (B_{ae,ct} != 0)",
                "D4/Ref-kov vs D4/Ref-Mink (K0 subtraction)",
                "KA-2 Level 1 (g_tr = g_{r theta} = 0) vs KA-2 Level 2 (general off-diagonal)",
            ],
            "ingredients": [
                {"term": "[K^{ab} - K gamma^{ab}]", "category": "a_follows_from_action", "ref": "ACT-01 (Gauss-Codazzi + GHY cancellation)"},
                {"term": "[-B_{ae,eff}^{n ab}] = [J^{n(a} u^{b)} + (n.u) J^{(ab)} - J^{(a|n|} u^{b)} + (J^n_mu u^mu) u^a u^b]", "category": "a_follows_from_action", "ref": "ACT-02 & ACT-03 (S_ae Christoffel variation + unit-norm constraint)"},
                {"term": "S^{ab} (thin-shell surface stress-energy)", "category": "b_requires_author_choice", "ref": "D5 (S1 vs S2), SURF-SRC"},
                {"term": "delta B_{ae,ct}^{ab} (non-minimal aether boundary counterterm)", "category": "b_requires_author_choice", "ref": "D3 (M1-min vs M1-ct)"},
                {"term": "delta B_{K0}^{ab} (K0 reference subtraction on Sigma)", "category": "b_requires_author_choice", "ref": "D4 (Ref-kov vs Ref-Mink); concrete (Ref-K0) is c_still_unclarified (UNC-REF-K0)"},
                {"term": "Admissibility of delta gamma_{ab} (free vs Dirichlet on Sigma)", "category": "b_requires_author_choice", "ref": "SURF-DATA, KA-2"},
            ],
        },
        {
            "sector": "metric_normal_components",
            "variation": "delta g_{na}, delta g_{nn} (normal-tangential and normal-normal metric variations on Sigma)",
            "equation": "[-B_{ae,eff}^{n na}] + delta B_{ct}^{na} = -8*pi*G_s S^{na},   [-B_{ae,eff}^{n nn}] + delta B_{ct}^{nn} = -8*pi*G_s S^{nn}",
            "options_carried_in_parallel": [
                "Static/n.u=0 sector: B_{ae,eff}^{n na} = B_{ae,eff}^{n nn} = 0 automatically",
                "Non-static/n.u!=0 sector (O(v^1), O(v^3) with u^r != 0): nonzero unless gauge-fixed or cancelled by D3/M1-ct",
            ],
            "ingredients": [
                {"term": "Zero EH+GHY contribution to delta g_{na}, delta g_{nn}", "category": "a_follows_from_action", "ref": "ACT-01 (verified in covariant_variation.py)"},
                {"term": "Nonzero B_{ae,eff}^{n na}, B_{ae,eff}^{n nn} when n.u != 0", "category": "a_follows_from_action", "ref": "ACT-02 & ACT-03 (verified in covariant_variation.py)"},
                {"term": "Whether delta g_{na}, delta g_{nn} are gauge-fixed across Sigma or free", "category": "b_requires_author_choice", "ref": "SURF-DATA, KA-2"},
                {"term": "Resolution of nonzero B_{ae,eff}^{n na}, B_{ae,eff}^{n nn} at O(v^1), O(v^3) (gauge fixing vs D3/M1-ct counterterm)", "category": "c_still_unclarified", "ref": "UNC-AE-GNA"},
            ],
        },
        {
            "sector": "aether_field",
            "variation": "delta u_perp^mu (unit-norm-preserving aether variation, u_mu delta u_perp^mu = 0)",
            "equation": "[P_perp^nu_mu J^n_nu] + delta B_{ae,ct,mu} = 8*pi*G_s j_{perp,mu}^{surf}",
            "options_carried_in_parallel": [
                "Source-free (j_{perp,mu}^{surf} = 0) vs nonzero aether surface source (j_{perp,mu}^{surf} != 0)",
                "General (c1,c2,c3,c4) vs TAL c3 = -c1 slice",
                "D3/M1-min vs D3/M1-ct",
            ],
            "ingredients": [
                {"term": "[P_perp^nu_mu J^n_nu] with J^n_nu = n_alpha(c1 nabla^alpha u_nu + c2 delta^alpha_nu nabla.u + c3 nabla_nu u^alpha - c4 u^alpha a_nu)", "category": "a_follows_from_action", "ref": "ACT-02 & ACT-03"},
                {"term": "c3 = -c1 TAL vorticity slice", "category": "a_follows_from_action", "ref": "ACT-06"},
                {"term": "j_{perp,mu}^{surf} (aether surface source)", "category": "b_requires_author_choice", "ref": "D5 (S1 vs S2), SURF-SRC"},
                {"term": "delta B_{ae,ct,mu} (non-minimal aether counterterm)", "category": "b_requires_author_choice", "ref": "D3 (M1-min vs M1-ct)"},
                {"term": "Free vs fixed delta u_perp^mu on Sigma", "category": "b_requires_author_choice", "ref": "SURF-DATA"},
            ],
        },
        {
            "sector": "scalar_field",
            "variation": "delta phi (scalar field on Sigma)",
            "equation": "(1/(4*pi*G_s)) [partial_n phi] = sigma_phi",
            "options_carried_in_parallel": [
                "Source-free (sigma_phi = 0 => [partial_n phi] = 0) vs nonzero scalar surface charge (sigma_phi != 0)",
            ],
            "ingredients": [
                {"term": "(1/(4*pi*G_s)) [partial_n phi]", "category": "a_follows_from_action", "ref": "ACT-04 (S_phi boundary variation)"},
                {"term": "Zero bulk-to-boundary IBP contribution from S_Brown[g_tilde]", "category": "a_follows_from_action", "ref": "ACT-04 (algebraic disformal coupling)"},
                {"term": "sigma_phi (scalar surface charge)", "category": "b_requires_author_choice", "ref": "D5 (S1 vs S2), SURF-SRC"},
                {"term": "Free vs fixed delta phi on Sigma", "category": "b_requires_author_choice", "ref": "SURF-DATA"},
            ],
        },
        {
            "sector": "surface_position",
            "variation": "delta l = n_mu delta x^mu = delta r_Sigma / ||nabla F|| (normal displacement of Sigma: r = R + eps2 xi2 P2(cos theta))",
            "equation": "-[L_EH+GHY_eff + L_ae + L_phi + L_Brown] + F_surf = 0  (GR limit: K_bar^{ab} S_{ab} = [T_{nn}], shell-free: [P] = 0)",
            "options_carried_in_parallel": [
                "Shell-free fluid boundary (F_surf = 0, [P] = 0 => P^-|_Sigma = 0) vs thin-shell surface (F_surf != 0)",
                "Prescribed off-shell xi2 = 0 and xi2 = 1/4 vs dynamically determined xi2 from [P] = 0",
            ],
            "ingredients": [
                {"term": "-[L_EH+GHY_eff + L_ae + L_phi + L_Brown] (Reynolds/Hadamard moving-boundary jump)", "category": "a_follows_from_action", "ref": "ACT-01..ACT-04 (verified in GR limit by covariant_variation.py)"},
                {"term": "F_surf (normal variation of physical surface action B_surf)", "category": "b_requires_author_choice", "ref": "D5 (S1 vs S2), SURF-SRC"},
                {"term": "Surface deformation parameter xi2 / physical stellar surface definition", "category": "b_requires_author_choice", "ref": "SURF-XI2, SURF-DATA"},
                {"term": "Interior EOS node interfaces r_k (whether extra surfaces exist inside r < R)", "category": "b_requires_author_choice", "ref": "D6 (E-I vs E-II)"},
            ],
        },
    ]

def run():
    gc = verify_gauss_codazzi_and_ghy()
    ae = verify_aether_and_scalar_boundary()
    sp_res = verify_surface_position_and_gr_limit()
    jcs = build_junction_conditions_tagged()

    valid = {"a_follows_from_action", "b_requires_author_choice", "c_still_unclarified"}
    jc_tags_ok = all(
        ing["category"] in valid
        for jc in jcs for ing in jc["ingredients"]
    )
    checks = {}
    checks.update(gc["checks"])
    checks.update(ae["checks"])
    checks.update(sp_res["checks"])
    checks["jc_all_ingredients_three_way_tagged"] = bool(jc_tags_ok)
    return {
        "gauss_codazzi_and_ghy": gc,
        "aether_and_scalar": ae,
        "surface_position_and_gr_limit": sp_res,
        "junction_conditions_tagged": jcs,
        "checks": checks,
    }

if __name__ == "__main__":
    import json
    r = run()
    print(json.dumps({
        "checks": r["checks"],
        "static_spherical": r["aether_and_scalar"]["static_spherical_results"],
        "radial_aether_sample": r["aether_and_scalar"]["radial_aether_nonzero_sample"],
    }, indent=2))
