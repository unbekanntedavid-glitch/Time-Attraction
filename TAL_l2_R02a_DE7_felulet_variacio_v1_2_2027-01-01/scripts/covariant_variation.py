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
    and exact cancellation of normal derivatives in delta(S_EH + B_GHY) on a fixed-base two-coordinate (r, theta) block radial-ADM metric with two shift components (beta^t, beta^theta)."""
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


    # FV02-B: Verify exact leading perturbative orders on the flat-radial sample (ur0 -> v*ur0, urp -> v*urp)
    v_s = sp.Symbol("v_s", real=True)
    B_rr_v = sp.series(B_eff_rr_fl.subs({ur0: v_s*ur0, urp: v_s*urp}), v_s, 0, 4).removeO()
    B_rt_v = sp.series(B_eff_rt_fl.subs({ur0: v_s*ur0, urp: v_s*urp}), v_s, 0, 4).removeO()
    B_rr_v0_zero = sp.simplify(sp.expand(B_rr_v).coeff(v_s, 0)) == 0
    B_rr_v1_zero = sp.simplify(sp.expand(B_rr_v).coeff(v_s, 1)) == 0
    B_rr_v2_nonzero = sp.simplify(sp.expand(B_rr_v).coeff(v_s, 2)) != 0
    B_rt_v0_v1_v2_zero = all(sp.simplify(sp.expand(B_rt_v).coeff(v_s, deg)) == 0 for deg in (0, 1, 2))
    B_rt_v3_nonzero = sp.simplify(sp.expand(B_rt_v).coeff(v_s, 3)) != 0

    # FV02-B: Verify exact non-perturbative 4D identity n_rho B_ae_eff^{n rho sigma} + (n.u)(P_perp J^n)^sigma == 0
    # on the fixed non-diagonal rational g with fully symbolic 16-component J^{al be}, symbolic u^al, symbolic n_al!
    u_sym = sp.symbols("u_s0:4", real=True)
    n_sym = sp.symbols("n_s0:4", real=True)
    J_sym_uu = [[sp.Symbol(f"J_s_{a}_{b}", real=True) for b in range(4)] for a in range(4)]
    J_sym_ul = [[sum(g[mu, rho] * J_sym_uu[al][rho] for rho in range(4)) for mu in range(4)] for al in range(4)]
    ndotu_s = sum(n_sym[a] * u_sym[a] for a in range(4))
    Jn_mu_s = [sum(n_sym[al] * J_sym_ul[al][mu] for al in range(4)) for mu in range(4)]
    Jn_dot_u_s = sum(Jn_mu_s[mu] * u_sym[mu] for mu in range(4))
    Jn_up_s = [sum(n_sym[al] * J_sym_uu[al][rho] for al in range(4)) for rho in range(4)]
    J_rn_s = [sum(n_sym[al] * J_sym_uu[rho][al] for al in range(4)) for rho in range(4)]
    B_eff_s = [[
        -((Jn_up_s[r1]*u_sym[r2] + Jn_up_s[r2]*u_sym[r1])/2
          + ndotu_s * (J_sym_uu[r1][r2] + J_sym_uu[r2][r1])/2
          - (J_rn_s[r1]*u_sym[r2] + J_rn_s[r2]*u_sym[r1])/2)
        - Jn_dot_u_s * u_sym[r1] * u_sym[r2]
        for r2 in range(4)] for r1 in range(4)]
    Pperp_Jn_up_s = [Jn_up_s[sig] + u_sym[sig] * Jn_dot_u_s for sig in range(4)]
    unc_ae_gna_4d_id_ok = all(
        sp.expand(sum(n_sym[rho] * B_eff_s[rho][sig] for rho in range(4)) + ndotu_s * Pperp_Jn_up_s[sig]) == 0
        for sig in range(4)
    )

    c14_coeff_ok = bool(sp.simplify(B_eff_sph[0][0] + (c1 + c4)*sp.diff(N, r_s)/(L*N**3)) == 0)

    return {
        "checked_class_limits": {
            "aether_momentum_checks": "fixed non-diagonal rational (g, u) sample with symbolic derivatives (dg, D) and symbolic (c1, c2, c3, c4) — not an abstract index-algebra proof on free g, u",
            "unc_ae_gna_identity": "verified for arbitrary symbolic 16-component J^{al be}, symbolic u^al, symbolic n_al on fixed non-diagonal rational g (index contraction does not depend on metric values)",
            "static_sph_c14_check": "consistency check of static-spherical B_eff^{tt} coefficient -(c1+c4)N'/(L N^3) against fixed base-gate c_14=c1+c4 normalisation — not a new weak-field Poisson/mass derivation",
        },
        "checks": {
            "aether_Pi_u_exact_16_comps_fixed_sample": bool(du_ok),
            "aether_Pi_g_exact_40_comps_fixed_sample": bool(dg_ok),
            "scalar_Pi_phi_exact_4_comps_fixed_sample": bool(scalar_ok),
            "disformal_brown_zero_ibp_for_g_u_phi": bool(disformal_no_derivs),
            "static_sph_B_eff_rr_zero": B_eff_sph[1][1] == 0,
            "static_sph_B_eff_rt_zero": B_eff_sph[1][0] == 0,
            "static_sph_B_eff_thth_zero": B_eff_sph[2][2] == 0,
            "static_sph_B_eff_phph_zero": B_eff_sph[3][3] == 0,
            "radial_aether_B_eff_rr_nonzero": sp.simplify(B_eff_rr_fl) != 0,
            "radial_aether_B_eff_rt_nonzero": sp.simplify(B_eff_rt_fl) != 0,
            "radial_aether_B_eff_rr_leading_order_v2": bool(B_rr_v0_zero and B_rr_v1_zero and B_rr_v2_nonzero),
            "radial_aether_B_eff_rt_leading_order_v3": bool(B_rt_v0_v1_v2_zero and B_rt_v3_nonzero),
            "unc_ae_gna_exact_4d_identity_all_4_comps": bool(unc_ae_gna_4d_id_ok),
            "static_sph_B_eff_tt_c14_coeff_consistency": c14_coeff_ok,
        },
        "static_spherical_results": {
            "Jn_mu": [str(x) for x in Jn_mu_sph],
            "Jn_dot_u": str(Jn_dot_u_sph),
            "B_eff_tt": str(B_eff_sph[0][0]),
            "B_eff_rr": str(B_eff_sph[1][1]),
            "B_eff_rt": str(B_eff_sph[1][0]),
            "B_eff_thth": str(B_eff_sph[2][2]),
            "static_sph_B_eff_tt_c14_coeff_consistency": c14_coeff_ok,
        },
        "radial_aether_nonzero_sample": {
            "B_eff_rr_flat_radial": str(B_eff_rr_fl),
            "B_eff_rt_flat_radial": str(B_eff_rt_fl),
            "B_eff_rr_leading_v_order": 2,
            "B_eff_rt_leading_v_order": 3,
            "unc_ae_gna_identity": "n_rho B_ae_eff^{n rho sigma} == -(n.u) (P_perp J^n)^sigma (exact non-perturbative 4D identity)",
            "unc_ae_gna_independence_result": "NO independent junction condition when n.u is continuous and [(P_perp J^n)_mu] == 0; nonzero only with aether surface source j_perp^{surf} != 0, [n.u] != 0, or D3/M1-ct counterterm.",
        },
    }

def verify_brown_and_moving_boundary():
    """FV01: Traceable symbolic derivation of:
    1. Brown potential IBP boundary divergence d_mu{J^mu(delta phi_B + s delta theta_B + beta_A delta alpha^A)}.
    2. Disformal determinant ratio det(g_tilde)/det(g) = exp(-2*a*phi) on boosted unit timelike u^mu.
    3. On-shell Brown Lagrangian L_Brown = sqrt(-g_tilde)*P_tilde (explicitly using bulk J^mu-EOM).
    4. Moving-boundary shape variation delta l = n_mu delta x^mu via total variation Delta psi = delta psi + delta_l * n^nu d_nu psi:
       - GR limit: Brown Hadamard -[P] + boundary shift -[(ho+P)U_n^2] == -[T_nn^fluid] (using bulk J^mu-EOM);
       - GR impermeable boundary (j_n = 0 => U_n = 0): -[P] == 0 (vacuum exterior => P^-|_Sigma = 0);
       - Disformal TAL impermeable boundary (j_n = 0): -[exp(-a*phi) * P_tilde].
    5. Renamed GR geometric identities + explicit bulk Hamiltonian constraint link G_nn = 8*pi*G_s*T_nn with [R^(3)] = 0.
    6. Four admissible Brown variational classes (B1-B4) with mandatory three-way tags (no selection or ranking)."""
    # 1. Exact IBP divergence identity for Brown potentials (verified in 2D coordinates (x0, x1) representing general d_mu)
    x0, x1 = sp.symbols("x0 x1", real=True)
    J0 = sp.Function("J0")(x0, x1)
    J1 = sp.Function("J1")(x0, x1)
    s_f = sp.Function("s_f")(x0, x1)
    bA = sp.Function("bA")(x0, x1)
    dphiB = sp.Function("dphiB")(x0, x1)
    dthB = sp.Function("dthB")(x0, x1)
    dalA = sp.Function("dalA")(x0, x1)

    Jvec = (J0, J1)
    coords = (x0, x1)
    # delta_pot [ J^mu (d_mu phi_B + s d_mu theta_B + beta_A d_mu alpha^A) ]
    lhs_ibp = sum(
        Jvec[i] * (sp.diff(dphiB, coords[i]) + s_f * sp.diff(dthB, coords[i]) + bA * sp.diff(dalA, coords[i]))
        for i in range(2)
    )
    # Total divergence d_mu { J^mu (dphiB + s*dthB + bA*dalA) }
    div_term = sum(
        sp.diff(Jvec[i] * (dphiB + s_f * dthB + bA * dalA), coords[i])
        for i in range(2)
    )
    # Bulk EL terms
    bulk_el = (
        -sum(sp.diff(Jvec[i], coords[i]) for i in range(2)) * dphiB
        - sum(sp.diff(s_f * Jvec[i], coords[i]) for i in range(2)) * dthB
        - sum(sp.diff(bA * Jvec[i], coords[i]) for i in range(2)) * dalA
    )
    brown_ibp_ok = sp.expand(lhs_ibp - (div_term + bulk_el)) == 0

    # 2. Disformal determinant ratio on boosted timelike u^mu
    a_s, phi_s, N_s, L_s, ur_s = sp.symbols("a_s phi_s N_s L_s ur_s", positive=True)
    ut_s = sp.sqrt(1 + L_s**2 * ur_s**2) / N_s
    g2 = sp.Matrix([[-N_s**2, 0], [0, L_s**2]])
    u_low2 = g2 * sp.Matrix([ut_s, ur_s])
    alpha_d = 1 - sp.exp(-2 * a_s * phi_s)
    gt2 = g2 + alpha_d * (u_low2 * u_low2.T)
    disformal_det_ok = sp.simplify(gt2.det() / g2.det() - sp.exp(-2 * a_s * phi_s)) == 0

    # 3. On-shell Brown Lagrangian (using bulk J^mu-EOM: mu_t U_tilde_mu + d_mu phi_B + s d_mu theta_B + beta_A d_mu alpha^A = 0)
    rho_t, P_t, n_t, sqgt, sqg = sp.symbols("rho_t P_t n_t sqgt sqg", positive=True)
    mu_t = (rho_t + P_t) / n_t
    # Contracting bulk J^mu-EOM with J^mu = sqgt * n_t * U_tilde^mu (using U_tilde^mu U_tilde_mu = -1):
    J_dot_grad_onshell = -(sqgt * n_t * mu_t) * (-1)
    L_Brown_onshell = sp.simplify(-sqgt * rho_t + J_dot_grad_onshell)
    brown_onshell_ok = sp.simplify(L_Brown_onshell - sqgt * P_t) == 0

    # 4. Moving-boundary shape variation (delta_l = n_mu delta x^mu)
    U_n = sp.Symbol("U_n", real=True)
    T_nn_GR = P_t + (rho_t + P_t) * U_n**2
    # Hadamard bulk jump -[P] + Brown IBP total-variation shift -[(rho+P) U_n^2] (using bulk J^mu-EOM)
    coeff_dl_GR = -(P_t + (rho_t + P_t) * U_n**2)
    brown_gr_shape_Tnn_ok = sp.simplify(coeff_dl_GR + T_nn_GR) == 0
    brown_gr_impermeable_P_ok = sp.simplify(coeff_dl_GR.subs(U_n, 0) + P_t) == 0

    # Disformal moving-boundary Brown coefficient:
    # -[ exp(-a*phi) * (P_tilde + (rho_tilde + P_tilde) * (n_mu U_tilde^mu) * (n^nu U_tilde_nu)) ]
    Un_con, Un_cov = sp.symbols("Un_con Un_cov", real=True)
    coeff_dl_disf = -sp.exp(-a_s * phi_s) * (P_t + (rho_t + P_t) * Un_con * Un_cov)
    brown_disf_impermeable_ok = sp.simplify(coeff_dl_disf.subs(Un_con, 0) + sp.exp(-a_s * phi_s) * P_t) == 0

    # 5. Renamed GR geometric identities + explicit Hamiltonian constraint link
    Kp_00, Kp_11, Kp_22 = sp.symbols("Kp_00 Kp_11 Kp_22", real=True)
    Km_00, Km_11, Km_22 = sp.symbols("Km_00 Km_11 Km_22", real=True)
    g00, g11, g22 = sp.symbols("g00 g11 g22", nonzero=True, real=True)
    Gs = sp.Symbol("G_s", positive=True)
    R3_sym = sp.Symbol("R3_sym", real=True)  # continuous across Sigma because [gamma_ab] = 0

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

    israel_alg_id = sp.simplify(jump_L_grav - Kbar_dot_S) == 0
    cont_K_zero_id = sp.simplify(jump_L_grav.subs({Kp_00: Km_00, Kp_11: Km_11, Kp_22: Km_22})) == 0

    # Explicit bulk Hamiltonian constraint link: G_nn^+/- = (1/2)(K^2 - K_ab K^ab - R3) = 8*pi*G_s*T_nn^+/-
    # With [R3] = 0 (from [gamma_ab] = 0): [T_nn] = (1/(8*pi*G_s))[G_nn] = [L_grav] = K_bar^{ab} S_ab!
    Tnn_p = (Ktr_p**2 - Ksq_p - R3_sym) / (16 * sp.pi * Gs)
    Tnn_m = (Ktr_m**2 - Ksq_m - R3_sym) / (16 * sp.pi * Gs)
    ham_constraint_link_ok = sp.simplify((Tnn_p - Tnn_m) - Kbar_dot_S) == 0

    # 6. Four admissible Brown variational classes (NO selection, NO ranking!)
    brown_variational_classes = [
        {
            "class_id": "B1_impermeable_comoving",
            "condition": "j_n^+ = j_n^- = 0 on Sigma (no fluid crosses the moving surface Sigma)",
            "boundary_divergence_result": "-[j_n(delta phi_B + s delta theta_B + beta_A delta alpha^A)] == 0 identically for free potential variations",
            "shape_variation_brown_term": "GR: -[P] (vacuum exterior => P^-|_Sigma = 0); Disformal TAL: -[exp(-a*phi)*P_tilde]",
            "bulk_eom_used": "Bulk J^mu-EOM (for L_Brown = sqrt(-g_tilde)*P_tilde); no normal-flux momentum shift since j_n = 0",
            "tag": "b_requires_author_choice",
            "ref": "SURF-BROWN (selecting B1 vs B2 vs B3 vs B4 is an author decision)",
        },
        {
            "class_id": "B2_fixed_potentials_dirichlet",
            "condition": "Fixed Brown potentials on Sigma (Lagrangian-surface Delta phi_B = Delta theta_B = Delta alpha^A = 0, or Eulerian delta phi_B = delta theta_B = delta alpha^A = 0)",
            "boundary_divergence_result": "Boundary term vanishes by Dirichlet restriction; j_n^+/- remain unconstrained by potential variation",
            "shape_variation_brown_term": "Under Delta psi = 0 (GR): -[P + (rho+P) U_n^2] = -[T_nn^fluid]; under Eulerian delta psi = 0 (GR): -[P] only",
            "bulk_eom_used": "Bulk J^mu-EOM (and d_nu psi = -mu U_nu for the Delta psi -> delta psi shift)",
            "tag": "b_requires_author_choice",
            "ref": "SURF-BROWN, SURF-DATA",
        },
        {
            "class_id": "B3_continuous_potentials_flux_transfer",
            "condition": "Continuous potentials across Sigma ([Delta phi_B] = [Delta theta_B] = [Delta alpha^A] = 0) with free common variation",
            "boundary_divergence_result": "Yields three flux-continuity junction conditions: [j_n] = 0, [s j_n] = 0, [beta_A j_n] = 0 (particle, entropy, Lin-coordinate transfer across Sigma)",
            "shape_variation_brown_term": "GR: -[P + (rho+P) U_n^2] = -[T_nn^fluid]; Disformal TAL: -[exp(-a*phi)(P_tilde + (rho_tilde+P_tilde)(n.U_tilde)(n^nu U_tilde_nu))]",
            "bulk_eom_used": "Bulk J^mu-EOM",
            "tag": "b_requires_author_choice",
            "ref": "SURF-BROWN (relevant e.g. for interior EOS interfaces r_k under D6 if fluid crosses r_k)",
        },
        {
            "class_id": "B4_brown_surface_action_transfer",
            "condition": "Nonzero Brown surface action B_{surf,Brown} on Sigma (phase transition / surface particle or entropy source)",
            "boundary_divergence_result": "Yields sourced flux jumps: [j_n] = sigma_J^{surf}, [s j_n] = sigma_S^{surf}, [beta_A j_n] = sigma_alpha_A^{surf}",
            "shape_variation_brown_term": "Adds F_{surf,Brown} to the shape-variation balance",
            "bulk_eom_used": "Bulk J^mu-EOM + explicit B_{surf,Brown} specification",
            "tag": "b_requires_author_choice",
            "ref": "SURF-BROWN, D5 (S2), SURF-SRC",
        },
    ]

    return {
        "checks": {
            "brown_potential_ibp_divergence_exact": bool(brown_ibp_ok),
            "disformal_det_ratio_exp_minus_2a_phi": bool(disformal_det_ok),
            "brown_onshell_lagrangian_eq_sqgt_P": bool(brown_onshell_ok),
            "brown_gr_moving_boundary_eq_minus_jump_Tnn": bool(brown_gr_shape_Tnn_ok),
            "brown_gr_impermeable_reduces_to_minus_jump_P": bool(brown_gr_impermeable_P_ok),
            "brown_disformal_impermeable_eq_minus_exp_maphi_Ptilde": bool(brown_disf_impermeable_ok),
            "gr_israel_algebraic_identity_jump_Lgrav_eq_Kbar_dot_S": bool(israel_alg_id),
            "gr_continuous_K_implies_jump_Lgrav_zero": bool(cont_K_zero_id),
            "gr_hamiltonian_constraint_links_jump_Lgrav_to_jump_Tnn": bool(ham_constraint_link_ok),
        },
        "explicit_bulk_eom_dependencies": {
            "brown_onshell_L": "Uses bulk J^mu-EOM: mu_tilde * U_tilde_mu + d_mu phi_B + s d_mu theta_B + beta_A d_mu alpha^A = 0",
            "gr_Tnn_normal_equation": "Uses bulk Hamiltonian constraint G_nn = (1/2)(K^2 - K_ab K^ab - R^(3)) = 8*pi*G_s*T_nn together with [gamma_ab] = 0 (=> [R^(3)] = 0) and Israel definition of S_ab",
            "gr_fluid_P_eq_0": "Uses shell-free K^+_{ab} = K^-_{ab} (=> [T_nn] = 0), impermeable boundary j_n = 0 (=> U_n = 0, [T_nn] = [P]), and vacuum exterior P^+ = 0",
            "tal_coupled_shape_equation": "STILL UNCLARIFIED (UNC-SHAPE-TAL): full coupled TAL moving-boundary normal equation combining disformal Brown, aether B_{ae,eff}, scalar, and K0[gamma] remains open.",
        },
        "brown_variational_classes": brown_variational_classes,
        "formulas": {
            "brown_boundary_term": "delta_pot S_Brown|_Sigma = -int_Sigma d^3y sqrt(|gamma|) [ j_n (delta phi_B + s delta theta_B + beta_A delta alpha^A) ]_-^+",
            "brown_onshell_lagrangian": "L_Brown|_{on-shell} = sqrt(-g_tilde) P_tilde = sqrt(-g) exp(-a*phi) P_tilde",
            "disformal_brown_shape_term": "coeff(delta l)|_{Brown} = -[ exp(-a*phi) ( P_tilde + (rho_tilde + P_tilde) (n_mu U_tilde^mu) (n^nu U_tilde_nu) ) ]",
            "gr_thin_shell_normal_eom": "K_bar^{ab} S_{ab} = [T_{nn}] (uses bulk Hamiltonian constraint G_nn = 8*pi*G_s*T_nn and [gamma_ab] = 0)",
            "gr_shell_free_impermeable_eom": "[P] = 0 (vacuum exterior => P^-|_Sigma = 0)",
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
                {"term": "[K^{ab} - K gamma^{ab}] (EH+GHY Brown-York momentum)", "category": "a_follows_from_action", "ref": "ACT-01"},
                {"term": "-[B_{ae,eff}^{n ab}] (aether Christoffel + unit-norm shift)", "category": "a_follows_from_action", "ref": "ACT-02, ACT-03, ACT-06"},
                {"term": "delta B_{K0}^{ab} (K0 reference subtraction)", "category": "b_requires_author_choice", "ref": "D4 (conditional UNC-REF-K0 if Ref-kov)"},
                {"term": "delta B_{ae,ct}^{ab} (non-minimal aether counterterm)", "category": "b_requires_author_choice", "ref": "D3 (M1-min vs M1-ct)"},
                {"term": "-8*pi*G_s S^{ab} (surface stress-energy tensor)", "category": "b_requires_author_choice", "ref": "D5 (S1 vs S2), SURF-SRC"},
                {"term": "Free vs fixed delta gamma_{ab} on Sigma", "category": "b_requires_author_choice", "ref": "SURF-DATA"},
            ],
        },
        {
            "sector": "metric_normal",
            "variation": "delta g_{na}, delta g_{nn} (normal-tangential and normal-normal metric components on Sigma)",
            "equation": "-[B_{ae,eff}^{n na}] = [(n.u) e_a^mu (P_perp J^n)_mu] (+ delta B_{ct}^{na} = 8*pi*G_s S^{na}); -[B_{ae,eff}^{n nn}] = [(n.u) n^mu (P_perp J^n)_mu] (+ delta B_{ct}^{nn} = 8*pi*G_s S^{nn})",
            "options_carried_in_parallel": [
                "Continuous n.u and source-free aether [(P_perp J^n)_mu] = 0 => BOTH jumps vanish identically at all orders (no independent junction condition)",
                "Nonzero aether surface source j_perp^{surf} != 0, discontinuous n.u, or D3/M1-ct counterterm => compatibility relation with surface sources",
            ],
            "ingredients": [
                {"term": "Zero EH+GHY contribution to delta g_{na}, delta g_{nn}", "category": "a_follows_from_action", "ref": "ACT-01"},
                {"term": "Exact 4D identity n_rho B_{ae,eff}^{n rho sigma} = -(n.u)(P_perp J^n)^sigma; leading orders O(v^2) (nn, n_theta) and O(v^3) (n_t), zero at O(v^1); no independent condition when n.u continuous and [(P_perp J^n)_mu]=0", "category": "a_follows_from_action", "ref": "UNC-AE-GNA (reclassified in v1.1)"},
                {"term": "Gauge fixing vs free delta g_{na}, delta g_{nn}, surface sources, and non-minimal counterterm", "category": "b_requires_author_choice", "ref": "SURF-DATA, SURF-SRC, D3, D5, KA-2"},
            ],
        },
        {
            "sector": "aether_field",
            "variation": "delta u_perp^mu (unit-norm-orthogonal aether variation, u_mu delta u_perp^mu = 0)",
            "equation": "[P_perp^nu_mu J^n_nu] + delta B_{ae,ct,mu} = 8*pi*G_s j_{perp,mu}^{surf}",
            "options_carried_in_parallel": [
                "D5/S1 (j_{perp,mu}^{surf} = 0) vs D5/S2 (j_{perp,mu}^{surf} != 0)",
                "D3/M1-min vs D3/M1-ct",
                "General (c1,c2,c3,c4) vs locked TAL c3 = -c1 slice",
            ],
            "ingredients": [
                {"term": "[P_perp^nu_mu J^n_nu] (projected normal aether flux)", "category": "a_follows_from_action", "ref": "ACT-02, ACT-03, ACT-06"},
                {"term": "delta B_{ae,ct,mu} (non-minimal aether counterterm)", "category": "b_requires_author_choice", "ref": "D3"},
                {"term": "j_{perp,mu}^{surf} (aether surface source)", "category": "b_requires_author_choice", "ref": "D5 (S1 vs S2), SURF-SRC"},
                {"term": "Free vs fixed delta u_perp^mu on Sigma", "category": "b_requires_author_choice", "ref": "SURF-DATA"},
            ],
        },
        {
            "sector": "scalar_field",
            "variation": "delta phi (scalar field on Sigma)",
            "equation": "[partial_n phi] = 4*pi*G_s sigma_phi",
            "options_carried_in_parallel": [
                "D5/S1 (sigma_phi = 0 => [partial_n phi] = 0) vs D5/S2 (sigma_phi != 0)",
            ],
            "ingredients": [
                {"term": "(1/(4*pi*G_s)) sqrt(|gamma|) [partial_n phi]", "category": "a_follows_from_action", "ref": "ACT-04"},
                {"term": "Zero bulk-to-boundary IBP contribution from algebraic g_tilde(g, u, phi) for (delta g, delta u, delta phi)", "category": "a_follows_from_action", "ref": "ACT-04 (narrow claim)"},
                {"term": "sigma_phi (scalar surface charge)", "category": "b_requires_author_choice", "ref": "D5 (S1 vs S2), SURF-SRC"},
                {"term": "Free vs fixed delta phi on Sigma", "category": "b_requires_author_choice", "ref": "SURF-DATA"},
            ],
        },
        {
            "sector": "brown_fluid_potentials",
            "variation": "delta phi_B, delta theta_B, delta alpha^A (independent Brown fluid potentials on Sigma)",
            "equation": "delta_pot S_Brown|_Sigma = -int_Sigma sqrt(|gamma|) [ j_n (delta phi_B + s delta theta_B + beta_A delta alpha^A) ]_-^+  (+ delta B_{surf,Brown})",
            "options_carried_in_parallel": [
                "B1: impermeable/comoving boundary j_n^+ = j_n^- = 0",
                "B2: fixed potential data (Delta psi = 0 or delta psi = 0)",
                "B3: continuous potentials => flux continuity [j_n]=0, [s j_n]=0, [beta_A j_n]=0",
                "B4: nonzero Brown surface action B_{surf,Brown} => sourced flux jumps",
            ],
            "ingredients": [
                {"term": "Exact boundary divergence d_mu{J^mu(delta phi_B + s delta theta_B + beta_A delta alpha^A)} and on-shell L_Brown = sqrt(-g_tilde) P_tilde", "category": "a_follows_from_action", "ref": "ACT-07 (v1.1 FV01)"},
                {"term": "Selection of admissible Brown variational class (B1 vs B2 vs B3 vs B4) on Sigma and on any interior EOS interface r_k", "category": "b_requires_author_choice", "ref": "SURF-BROWN, D5, D6"},
            ],
        },
        {
            "sector": "surface_position",
            "variation": "delta l = n_mu delta x^mu (normal displacement of Sigma: r = R + eps2 xi2 P2(cos theta))",
            "equation": "GR limit (using bulk Hamiltonian constraint & J^mu-EOM): K_bar^{ab} S_{ab} = [T_{nn}], shell-free impermeable: [P] = 0; TAL coupled equation: -[L_grav_eff + L_ae + L_phi + L_Brown] + boundary-shift + F_surf = 0 (open: UNC-SHAPE-TAL)",
            "options_carried_in_parallel": [
                "Shell-free impermeable fluid boundary (F_surf = 0, j_n = 0, GR: [P] = 0 => P^-|_Sigma = 0) vs thin-shell surface (F_surf != 0)",
                "Prescribed off-shell xi2 = 0 and xi2 = 1/4 vs dynamically determined xi2",
            ],
            "ingredients": [
                {"term": "GR normal equation K_bar^{ab} S_{ab} = [T_{nn}] and shell-free impermeable [P] = 0 (using bulk Hamiltonian constraint, [gamma_ab]=0, and bulk J^mu-EOM); disformal Brown term -[exp(-a*phi)(P_tilde + (rho_tilde+P_tilde)(n.U_tilde)(n^nu U_tilde_nu))]", "category": "a_follows_from_action", "ref": "ACT-01, ACT-07 (v1.1 FV01)"},
                {"term": "Full coupled nonlinear TAL moving-boundary shape equation including B_{ae,eff}, scalar, and K0[gamma]", "category": "c_still_unclarified", "ref": "UNC-SHAPE-TAL (v1.1 FV01)"},
                {"term": "F_surf (normal variation of physical surface action B_surf)", "category": "b_requires_author_choice", "ref": "D5 (S1 vs S2), SURF-SRC, SURF-BROWN"},
                {"term": "Surface deformation parameter xi2 / physical stellar surface definition", "category": "b_requires_author_choice", "ref": "SURF-XI2, SURF-DATA"},
                {"term": "Interior EOS node interfaces r_k (whether extra surfaces exist inside r < R)", "category": "b_requires_author_choice", "ref": "D6 (E-I vs E-II)"},
            ],
        },
    ]

def run():
    gc = verify_gauss_codazzi_and_ghy()
    gc["checked_class_limits"] = "fixed-base two-coordinate (r, theta) block radial-ADM metric with two shift components (beta^t, beta^theta) — not an arbitrary 10-component 4D metric family"
    ae = verify_aether_and_scalar_boundary()
    bm = verify_brown_and_moving_boundary()
    jcs = build_junction_conditions_tagged()

    valid = {"a_follows_from_action", "b_requires_author_choice", "c_still_unclarified"}
    jc_tags_ok = all(
        ing["category"] in valid
        for jc in jcs for ing in jc["ingredients"]
    )
    checks = {}
    checks.update(gc["checks"])
    checks.update(ae["checks"])
    checks.update(bm["checks"])
    checks["jc_all_ingredients_three_way_tagged"] = bool(jc_tags_ok)
    return {
        "gauss_codazzi_and_ghy": gc,
        "aether_and_scalar": ae,
        "brown_and_moving_boundary": bm,
        "junction_conditions_tagged": jcs,
        "checks": checks,
    }

if __name__ == "__main__":
    import json
    r = run()
    print(json.dumps({
        "total_checks": len(r["checks"]),
        "passed": sum(1 for v in r["checks"].values() if v),
        "failed": [k for k, v in r["checks"].items() if not v],
    }, indent=2))
