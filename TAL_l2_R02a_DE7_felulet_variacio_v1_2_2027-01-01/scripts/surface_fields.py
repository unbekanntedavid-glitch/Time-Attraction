#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Prescribed interior/exterior fields and exact 4D/3D surface geometry for perturbed Israel and aether junction conditions."""
from __future__ import annotations
from fractions import Fraction as F
from jets5 import JetSpace, total5, mat_zero, mulmm, transpose, invert_series, invert_3x3, determinant

R3 = range(3)
R4 = range(4)

# Reference star surface anchor from inputs/m5d_reference_star_v1_1.json:
# R_km = 11.706074277470979, M_metric_km = 2.0672673224134996.
# Exact rational anchor: R_REF = 11.706074, N0_REF = 0.804241 -> M_REF = R*(1-N0^2)/2 = 2.06727167... km
# (within 2.1e-6 relative of M_metric_km and makes Schwarzschild N_+(R) = N0_REF, L_+(R) = 1/N0_REF exact rationals).
R_REF = F(11706074, 1000000)
N0_REF = F(804241, 1000000)
M_REF = R_REF * (1 - N0_REF * N0_REF) / 2
# Evaluation polar angle: cos(theta0) = 3/5, sin(theta0) = 4/5 (exact Pythagorean triple, P2 != 0, P2' != 0, P3 != 0, Q3 != 0)
COS_TH0 = F(3, 5)
SIN_TH0 = F(4, 5)

def _schwarzschild_jets(r_val: F, n0: F):
    """Exact Schwarzschild background values and first/second radial derivatives at r = r_val
    where f(r) = 1 - 2M/r = n0^2, N = sqrt(f), L = 1/sqrt(f)."""
    f0 = n0 * n0
    m = r_val * (1 - f0) / 2
    # f' = 2M/r^2, f'' = -4M/r^3
    fp = 2 * m / (r_val * r_val)
    fpp = -4 * m / (r_val * r_val * r_val)
    # N = f^(1/2): N' = f'/(2N), N'' = (f'' - 2 N'^2)/(2N)
    N0 = n0
    N1 = fp / (2 * N0)
    N2 = (fpp - 2 * N1 * N1) / (2 * N0)
    # L = f^(-1/2) = 1/N: L' = -N'/N^2, L'' = (-N''*N + 2*N'^2)/N^3
    L0 = 1 / N0
    L1 = -N1 / (N0 * N0)
    L2 = (-N2 * N0 + 2 * N1 * N1) / (N0 * N0 * N0)
    return (N0, N1, N2), (L0, L1, L2)

def _poly_r(sp: JetSpace, coeffs, dr):
    """Evaluate c0 + c1*dr + (c2/2)*dr^2 + (c3/6)*dr^3 where dr = (rho - R) + eps2*xi2*P2(theta)."""
    out = sp.const(coeffs[0])
    if len(coeffs) > 1 and coeffs[1]:
        out = out + dr * coeffs[1]
    if len(coeffs) > 2 and coeffs[2]:
        out = out + (dr * dr) * (coeffs[2] * F(1, 2))
    if len(coeffs) > 3 and coeffs[3]:
        out = out + (dr * dr * dr) * (coeffs[3] * F(1, 6))
    return out

def _trig_jets(sp: JetSpace, c0: F = COS_TH0, s0: F = SIN_TH0):
    """Exact Taylor jets of cos(theta), sin(theta), P2, P2', P3, Q3 around theta0."""
    dt = sp.var(qt=1)
    ct = sp.const(c0) - dt * s0 - (dt * dt) * (c0 * F(1, 2))
    st = sp.const(s0) + dt * c0 - (dt * dt) * (s0 * F(1, 2))
    P2 = (ct * ct * 3 - 1) * F(1, 2)
    # dP2/dtheta = -3 cos(theta) sin(theta)
    P2p = -(ct * st) * 3
    P3 = (ct * ct * ct * 5 - ct * 3) * F(1, 2)
    # Q3 = -dP3/dtheta = 3/2 sin(theta) (5 cos^2(theta) - 1)
    Q3 = st * (ct * ct * 5 - 1) * F(3, 2)
    Q1 = st
    return ct, st, P2, P2p, P3, Q3, Q1

def profile_spec(config: str, side: str):
    """Return exact rational prescribed interior ('minus') and exterior ('plus') profile coefficients.
    All profiles are prescribed off-shell test fields anchored at R_REF, M_REF, NOT stellar BVP solutions.
    """
    N_sch, L_sch = _schwarzschild_jets(R_REF, N0_REF)
    zero3 = (F(0), F(0), F(0))
    # Shared C^1 gauge function chi(r) across Sigma (required for a single C^1 chart across the surface)
    chi_shared = (F(1, 5), F(1, 12), F(-1, 40))

    if config == "flat_limit":
        return dict(
            R=R_REF, xi2=F(0),
            N=(F(1), F(0), F(0)), L=(F(1), F(0), F(0)),
            H0=zero3, H2=zero3, KRW=zero3,
            A1=zero3, A3=zero3,
            ur1=zero3, ur3=zero3, uth1=zero3, uth3=zero3,
            chi=chi_shared,
            eps_r=zero3, eps_rt=zero3, Delta_tt=zero3,
        )
    if config == "schwarzschild_limit":
        return dict(
            R=R_REF, xi2=F(0),
            N=N_sch, L=L_sch,
            H0=zero3, H2=zero3, KRW=zero3,
            A1=zero3, A3=zero3,
            ur1=zero3, ur3=zero3, uth1=zero3, uth3=zero3,
            chi=chi_shared,
            eps_r=zero3, eps_rt=zero3, Delta_tt=zero3,
        )
    if config == "spherical_shell_exact":
        # Continuous N across r=R; jump in N' and L across r=R (exact analytic spherical thin-shell control)
        N_int = (N_sch[0], N_sch[1] * F(3, 5), N_sch[2] * F(1, 2))
        L_int = (L_sch[0] * F(11, 10), L_sch[1] * F(4, 5), L_sch[2] * F(1, 2))
        return dict(
            R=R_REF, xi2=F(0),
            N=N_sch if side == "plus" else N_int,
            L=L_sch if side == "plus" else L_int,
            H0=zero3, H2=zero3, KRW=zero3,
            A1=zero3, A3=zero3,
            ur1=zero3, ur3=zero3, uth1=zero3, uth3=zero3,
            chi=chi_shared,
            eps_r=zero3, eps_rt=zero3, Delta_tt=zero3,
        )

    # Exterior (+) Schwarzschild + prescribed decaying l=2 vacuum-type test fields
    ext = dict(
        R=R_REF,
        xi2=F(0) if config == "matched_metric" else F(1, 4),
        N=N_sch,
        L=L_sch,
        H0=(F(3, 20), F(-9, 200), F(9, 1000)),
        H2=(F(3, 20), F(-11, 200), F(11, 1000)),
        KRW=(F(7, 40), F(-7, 200), F(7, 1000)),
        A1=(F(1, 4), F(-3, 50), F(3, 250)),
        A3=(F(1, 20), F(-1, 80), F(1, 400)),
        ur1=(F(1, 15), F(-1, 100), F(1, 500)),
        ur3=(F(1, 50), F(-1, 250), F(1, 1250)),
        uth1=(F(1, 25), F(-1, 120), F(1, 600)),
        uth3=(F(1, 80), F(-1, 400), F(1, 2000)),
        chi=chi_shared,
        eps_r=(F(1, 10), F(-1, 60), F(1, 300)),
        eps_rt=(F(1, 16), F(-1, 80), F(1, 400)),
        Delta_tt=(F(1, 8), F(-1, 50), F(1, 250)),
    )
    if side == "plus":
        return ext

    if config == "matched_metric":
        # Continuous induced metric gamma_ab and continuous u^mu across r=R (xi2 = 0),
        # with prescribed interior radial-derivative jumps mimicking a stellar surface.
        return dict(
            R=R_REF,
            xi2=F(0),
            N=(N_sch[0], N_sch[1] * F(7, 10), N_sch[2] * F(1, 2)),
            L=(L_sch[0], L_sch[1] * F(6, 10), L_sch[2] * F(1, 2)),
            H0=(ext["H0"][0], F(2, 100), F(-3, 1000)),
            H2=(ext["H2"][0], F(3, 100), F(-4, 1000)),
            KRW=(ext["KRW"][0], F(5, 200), F(-2, 1000)),
            A1=(ext["A1"][0], F(1, 40), F(-1, 200)),
            A3=(ext["A3"][0], F(1, 100), F(-1, 500)),
            ur1=(ext["ur1"][0], F(1, 120), F(-1, 600)),
            ur3=(ext["ur3"][0], F(1, 300), F(-1, 1500)),
            uth1=(ext["uth1"][0], F(1, 150), F(-1, 750)),
            uth3=(ext["uth3"][0], F(1, 500), F(-1, 2500)),
            chi=chi_shared,
            eps_r=(ext["eps_r"][0], F(1, 80), F(-1, 400)),
            eps_rt=(ext["eps_rt"][0], F(1, 100), F(-1, 500)),
            Delta_tt=(ext["Delta_tt"][0], F(1, 60), F(-1, 300)),
        )

    if config == "general_jump":
        # Prescribed interior with distinct surface values, derivatives, and nonzero l=2 surface displacement xi2=1/4.
        return dict(
            R=R_REF,
            xi2=F(1, 4),
            N=(N_sch[0], N_sch[1] * F(7, 10), N_sch[2] * F(1, 2)),
            L=(L_sch[0] * F(21, 20), L_sch[1] * F(6, 10), L_sch[2] * F(1, 2)),
            H0=(F(1, 10), F(2, 100), F(-3, 1000)),
            H2=(F(1, 8), F(3, 100), F(-4, 1000)),
            KRW=(F(3, 25), F(5, 200), F(-2, 1000)),
            A1=(F(1, 5), F(1, 40), F(-1, 200)),
            A3=(F(1, 25), F(1, 100), F(-1, 500)),
            ur1=(F(1, 20), F(1, 120), F(-1, 600)),
            ur3=(F(1, 60), F(1, 300), F(-1, 1500)),
            uth1=(F(1, 30), F(1, 150), F(-1, 750)),
            uth3=(F(1, 100), F(1, 500), F(-1, 2500)),
            chi=chi_shared,
            eps_r=(F(3, 40), F(1, 80), F(-1, 400)),
            eps_rt=(F(1, 20), F(1, 100), F(-1, 500)),
            Delta_tt=(F(1, 10), F(1, 60), F(-1, 300)),
        )
    raise ValueError(f"unknown config: {config}")

def build_side_fields(sp: JetSpace, config: str, side: str, mode: str = "orig",
                      variation: str = "none", sector: str = "all", xi2_override=None):
    """Build 4D metric g, inverse gi, unit aether u, and surface embedding data at
    r_Sigma(theta) = R + eps2 * xi2 * P2(cos(theta)).
    Uses surface-adapted radial jet coordinate rho = r - eps2*xi2*P2(theta) so that
    rho = R is exact on Sigma, and recovers exact (r, theta) partial derivatives via chain rule:
      d_r f = d_rho F,   d_theta f|_r = d_theta F|_rho - (d_theta Delta) * d_rho F.
    """
    spec = profile_spec(config, side)
    v = sp.var(iv=1)
    e = sp.var(ie=1) if sp.max_e else sp.zero()
    s = sp.var(is_=1) if sp.max_s else sp.zero()
    drho = sp.var(pr=1)

    ct, st, P2, P2p, P3, Q3, Q1 = _trig_jets(sp)
    xi2 = spec["xi2"] if xi2_override is None else xi2_override
    Delta = e * P2 * xi2 if (sp.max_e and xi2) else sp.zero()
    Delta_th = e * P2p * xi2 if (sp.max_e and xi2) else sp.zero()
    dr = drho + Delta
    r = sp.const(spec["R"]) + dr

    N = _poly_r(sp, spec["N"], dr)
    L = _poly_r(sp, spec["L"], dr)
    H0 = _poly_r(sp, spec["H0"], dr) if sector in ("all", "H0") else sp.zero()
    H2 = _poly_r(sp, spec["H2"], dr) if sector in ("all", "H2") else sp.zero()
    KRW = _poly_r(sp, spec["KRW"], dr) if sector in ("all", "KRW") else sp.zero()
    A1 = _poly_r(sp, spec["A1"], dr)
    A3 = _poly_r(sp, spec["A3"], dr)
    ur1 = _poly_r(sp, spec["ur1"], dr)
    ur3 = _poly_r(sp, spec["ur3"], dr)
    uth1 = _poly_r(sp, spec["uth1"], dr)
    uth3 = _poly_r(sp, spec["uth3"], dr)
    chi = _poly_r(sp, spec["chi"], dr)

    # Exact (r, theta) partial derivative operator on F(rho, theta):
    def d_r(f):
        return f.diff(1)
    def d_th(f):
        return f.diff(2) - Delta_th * f.diff(1) if Delta_th else f.diff(2)

    # Base l=2 metric with linear-in-eps2 multiplicative parametrization
    eP2 = e * P2 if sp.max_e else sp.zero()
    g00_0 = -(N * N) * (1 + eP2 * H0)
    g11_0 = (L * L) * (1 + eP2 * H2)
    g22_0 = (r * r) * (1 + eP2 * KRW)
    g33_0 = g22_0 * st * st

    sh = (A1 * Q1) * v + (A3 * Q3) * (v ** 3)
    # Level-2 variations (when sp.max_s > 0)
    er = sp.zero()
    ert = sp.zero()
    dtt = sp.zero()
    if sp.max_s and variation != "none":
        er_f = _poly_r(sp, spec["eps_r"], dr)
        ert_f = _poly_r(sp, spec["eps_rt"], dr)
        dtt_f = _poly_r(sp, spec["Delta_tt"], dr)
        if variation in ("eps_r", "all", "shift_eps_r"):
            er = er_f * P3 * (v ** 3)
        if variation in ("eps_rt", "all"):
            ert = ert_f * Q3 * (v ** 3)
        if variation in ("Delta_tt", "all"):
            dtt = dtt_f * P2
        if variation == "shift_eps_r":
            sh = sh + (er_f * Q1) * (v * s)

    g = mat_zero(sp, 4)
    g[0][0] = g00_0
    g[0][2] = g[2][0] = sh
    g[0][1] = g[1][0] = s * er if sp.max_s else sp.zero()
    g[1][1] = g11_0
    g[1][2] = g[2][1] = s * ert if sp.max_s else sp.zero()
    g[2][2] = g22_0 + (s * dtt if sp.max_s else sp.zero())
    g[3][3] = g33_0

    # Exact diagonal seed inverse at (v=0, e=0, s=0)
    g0i = mat_zero(sp, 4)
    g0i[0][0] = -(sp.const(1) / (N * N))
    g0i[1][1] = sp.const(1) / (L * L)
    g0i[2][2] = sp.const(1) / (r * r)
    g0i[3][3] = sp.const(1) / (r * r * st * st)
    max_ord = sp.max_v + sp.max_e + sp.max_s
    gi = invert_series(sp, g, g0i, max_ord)
    vol = (-determinant(sp, g)).sqrt()

    # Combined aether unit norm solved directly on the combined metric g
    ur = ur1 * (ct * v) + ur3 * (P3 * (v ** 3))
    uth = uth1 * (Q1 * v) + uth3 * (Q3 * (v ** 3))
    A = -g[0][0]
    lin = g[0][1] * ur + g[0][2] * uth
    spatial = g[1][1] * ur * ur + g[2][2] * uth * uth + g[1][2] * ur * uth * 2
    ut = (lin + (lin * lin + A * (spatial + 1)).sqrt()) / A
    u = [ut, ur, uth, sp.zero()]

    # Level-1 coordinate transformation: t_tilde = t + v^3 * chi(r) * P3(theta)
    # Note: d_r(chi*P3) = chi'(r)*P3, d_theta(chi*P3)|_r = -chi(r)*Q3.
    Cr = d_r(chi) * P3 * (v ** 3)
    Cth = chi * Q3 * (v ** 3)  # = -d_theta(chi*P3)|_r * v^3
    # On Sigma (r = R + Delta(theta)), d/dtheta [chi(r_Sigma(theta)) * P3(theta)] = Cr * Delta_th - Cth.
    C_sigma_th = Cr * Delta_th - Cth if Delta_th else -Cth

    if mode == "tilde":
        JT = mat_zero(sp, 4)
        JTi = mat_zero(sp, 4)
        for i in R4:
            JT[i][i] = sp.const(1)
            JTi[i][i] = sp.const(1)
        JT[0][1] = -Cr
        JT[0][2] = Cth
        JTi[0][1] = Cr
        JTi[0][2] = -Cth
        g = mulmm(sp, transpose(JT), mulmm(sp, g, JT))
        gi = mulmm(sp, JTi, mulmm(sp, gi, transpose(JTi)))
        u = [total5(sp, (JTi[i][k] * u[k] for k in R4 if JTi[i][k] and u[k])) for i in R4]
    elif mode == "naive":
        # Naive O(v^3) truncation of the level-1 transformation: drops O(v^6) quadratic terms in g_{ab}, u^0.
        g_t = mat_zero(sp, 4)
        for i in R4:
            for j in R4:
                g_t[i][j] = g[i][j]
        g_t[0][1] = g_t[1][0] = g[0][1] - g[0][0] * Cr
        g_t[0][2] = g_t[2][0] = g[0][2] + g[0][0] * Cth
        # Naive drops g_00 Cr^2, -g_00 Cr Cth, g_00 Cth^2, -2 g_02 Cr, +2 g_02 Cth at O(v^4..v^6)
        g = g_t
        gi = invert_series(sp, g, g0i, max_ord)
        vol = (-determinant(sp, g)).sqrt()
        u = [u[0] + Cr * u[1] - Cth * u[2], u[1], u[2], u[3]]
    elif mode != "orig":
        raise ValueError(mode)

    return dict(
        sp=sp, g=g, gi=gi, u=u, vol=vol, r=r, sin=st, cos=ct,
        Delta=Delta, Delta_th=Delta_th, C_sigma_th=C_sigma_th,
        d_r=d_r, d_th=d_th, mode=mode,
    )

def surface_geometry(obj, check_gauss_codazzi: bool = True):
    """Compute induced 3-metric gamma_ab, extrinsic curvature K_ab, trace K,
    aether flux basis J^{(1..4)}_{n,mu} (normal & tangential projections),
    and exact Gauss-Codazzi bulk/boundary decomposition on Sigma."""
    sp = obj["sp"]
    g, gi, u, vol = obj["g"], obj["gi"], obj["u"], obj["vol"]
    d_r, d_th = obj["d_r"], obj["d_th"]
    Delta_th = obj["Delta_th"]
    C_sigma_th = obj["C_sigma_th"]

    # Check metric inverse
    prod = mulmm(sp, g, gi)
    inv_err = False
    for i in R4:
        for j in R4:
            if (prod[i][j] - (1 if i == j else 0)).point():
                inv_err = True

    def d4(f, axis):
        if axis == 1:
            return d_r(f)
        if axis == 2:
            return d_th(f)
        return sp.zero()

    # 4D Christoffel symbols Gamma^m_{ij}
    low = {}
    for k in R4:
        for i in R4:
            for j in range(i, 4):
                z = (d4(g[k][j], i) + d4(g[k][i], j) - d4(g[i][j], k)) * F(1, 2)
                low[k, i, j] = low[k, j, i] = z
    Gam = [[[None] * 4 for _ in R4] for _ in R4]
    for m in R4:
        for i in R4:
            for j in range(i, 4):
                z = total5(sp, (gi[m][k] * low[k, i, j] for k in R4 if gi[m][k] and low[k, i, j]))
                Gam[m][i][j] = Gam[m][j][i] = z

    # Surface tangent vectors e^mu_a for intrinsic coords y^a = (t_or_ttilde, theta, phi)
    # e_0 = (1, 0, 0, 0), e_1 = (0, Delta_th, 1, 0), e_2 = (0, 0, 0, 1)
    e_vec = [[sp.zero() for _ in R4] for _ in R3]
    e_vec[0][0] = sp.const(1)
    e_vec[1][1] = Delta_th
    e_vec[1][2] = sp.const(1)
    e_vec[2][3] = sp.const(1)

    # Outward unit normal covector n_mu proportional to d_mu Phi = (0, 1, -Delta_th, 0)
    dPhi = [sp.zero(), sp.const(1), -Delta_th, sp.zero()]
    norm2 = total5(sp, (gi[i][j] * dPhi[i] * dPhi[j] for i in R4 for j in R4 if gi[i][j] and dPhi[i] and dPhi[j]))
    inv_norm = sp.const(1) / norm2.sqrt()
    n_cov = [dPhi[i] * inv_norm for i in R4]
    n_con = [total5(sp, (gi[i][j] * n_cov[j] for j in R4 if gi[i][j] and n_cov[j])) for i in R4]

    # Normal unit norm & orthogonality checks
    n_norm_err = (total5(sp, (g[i][j] * n_con[i] * n_con[j] for i in R4 for j in R4 if g[i][j] and n_con[i] and n_con[j])) - 1).point()
    n_orth_err = {}
    for a in R3:
        val = total5(sp, (n_cov[m] * e_vec[a][m] for m in R4 if n_cov[m] and e_vec[a][m])).point()
        if val:
            n_orth_err[a] = val

    # Induced 3-metric gamma_ab = g_{mu nu} e^mu_a e^nu_b
    gam = [[sp.zero() for _ in R3] for _ in R3]
    for a in R3:
        for b in range(a, 3):
            z = total5(sp, (g[m][n] * e_vec[a][m] * e_vec[b][n] for m in R4 for n in R4 if g[m][n] and e_vec[a][m] and e_vec[b][n]))
            gam[a][b] = gam[b][a] = z
    gi3, det3 = invert_3x3(sp, gam)
    sq_gam = (-det3).sqrt()

    # Covariant derivative of n_nu: dn_cov[mu][nu] = nabla_mu n_nu
    dn_cov = [[None] * 4 for _ in R4]
    for m in R4:
        for n in R4:
            terms = [d4(n_cov[n], m)]
            for l in R4:
                if Gam[l][m][n] and n_cov[l]:
                    terms.append(-(Gam[l][m][n] * n_cov[l]))
            dn_cov[m][n] = total5(sp, terms)

    # Extrinsic curvature K_ab = e^mu_a e^nu_b nabla_mu n_nu
    K_ab = [[sp.zero() for _ in R3] for _ in R3]
    for a in R3:
        for b in R3:
            K_ab[a][b] = total5(sp, (e_vec[a][m] * e_vec[b][n] * dn_cov[m][n]
                                     for m in R4 for n in R4 if e_vec[a][m] and e_vec[b][n] and dn_cov[m][n]))
    K_sym_err = {}
    for a in R3:
        for b in range(a + 1, 3):
            d = (K_ab[a][b] - K_ab[b][a]).point()
            if d:
                K_sym_err[(a, b)] = d

    K_tr = total5(sp, (gi3[a][b] * K_ab[a][b] for a in R3 for b in R3 if gi3[a][b] and K_ab[a][b]))
    div_n = total5(sp, (gi[m][n] * dn_cov[m][n] for m in R4 for n in R4 if gi[m][n] and dn_cov[m][n]))
    K_vs_divn_err = (K_tr - div_n).point()

    # Aether unit norm and covariant derivative du[a][m] = nabla_a u^m
    u_norm_err = (total5(sp, (g[i][j] * u[i] * u[j] for i in R4 for j in R4 if g[i][j] and u[i] and u[j])) + 1).point()
    du = [[None] * 4 for _ in R4]
    for a in R4:
        for m in R4:
            terms = [d4(u[m], a)]
            for k in R4:
                if Gam[m][a][k] and u[k]:
                    terms.append(Gam[m][a][k] * u[k])
            du[a][m] = total5(sp, terms)

    # Four canonical Einstein-aether flux basis tensors J^{(k) alpha}_mu (c_1..c_4 kept symbolic):
    # J1^a_m = nabla^a u_m = gi^{ab} g_{mc} du[b][c]
    # J2^a_m = delta^a_m (nabla_l u^l)
    # J3^a_m = nabla_m u^a = du[m][a]
    # J4^a_m = u^a a_m,  a_m = g_{mc} u^b du[b][c]
    V_low = [[total5(sp, (g[m][c] * du[b][c] for c in R4 if g[m][c] and du[b][c])) for m in R4] for b in R4]
    theta_u = total5(sp, (du[a][a] for a in R4))
    acc_low = [total5(sp, (u[b] * V_low[b][m] for b in R4 if u[b] and V_low[b][m])) for m in R4]

    # Normal aether flux covectors J^{(k)}_{n, mu} = n_alpha J^{(k) alpha}_mu
    Jn = {}
    Jn["J1"] = [total5(sp, (n_con[b] * V_low[b][m] for b in R4 if n_con[b] and V_low[b][m])) for m in R4]
    Jn["J2"] = [n_cov[m] * theta_u for m in R4]
    Jn["J3"] = [total5(sp, (n_cov[a] * du[m][a] for a in R4 if n_cov[a] and du[m][a])) for m in R4]
    nu_sc = total5(sp, (n_cov[a] * u[a] for a in R4 if n_cov[a] and u[a]))
    Jn["J4"] = [nu_sc * acc_low[m] for m in R4]

    # Pullback to surface 3-covectors J^{(k)}_{n, a} = e^mu_a J^{(k)}_{n, mu}, plus normal/aether scalar contractions
    Jn_tan = {k: [total5(sp, (e_vec[a][m] * Jn[k][m] for m in R4 if e_vec[a][m] and Jn[k][m])) for a in R3] for k in Jn}
    Jn_norm = {k: total5(sp, (n_con[m] * Jn[k][m] for m in R4 if n_con[m] and Jn[k][m])) for k in Jn}
    Jn_u = {k: total5(sp, (u[m] * Jn[k][m] for m in R4 if u[m] and Jn[k][m])) for k in Jn}

    # Pullback of 3D surface tensors from tilde coords back to orig (t, theta, phi) coords on Sigma
    # On Sigma: t_tilde = t + C_Sigma(theta) => dy^b / d y_tilde^a has (0,1) = -C_sigma_th,
    # so d y_tilde^b / d y^a (pushback from tilde -> orig) has (0,1) = +C_sigma_th!
    # Wait: omega_orig_a = (d y_tilde^b / d y^a) omega_tilde_b.
    P = [[sp.const(1 if i == j else 0) for j in R3] for i in R3]
    if obj["mode"] in ("tilde", "naive"):
        P[0][1] = C_sigma_th

    def pull_cov2(T):
        # T_orig_{ab} = P^c_a P^d_b T_tilde_{cd}
        return [[total5(sp, (P[c][a] * P[d][b] * T[c][d] for c in R3 for d in R3 if P[c][a] and P[d][b] and T[c][d]))
                 for b in R3] for a in R3]

    def pull_cov1(V):
        return [total5(sp, (P[c][a] * V[c] for c in R3 if P[c][a] and V[c])) for a in R3]

    gam_pb = pull_cov2(gam)
    K_ab_pb = pull_cov2(K_ab)
    Jn_tan_pb = {k: pull_cov1(Jn_tan[k]) for k in Jn_tan}

    # Optional exact Gauss-Codazzi bulk/boundary identity check:
    # sqrt(-g)*R4 == sqrt(-g)*(R3 + K^2 - K_ab K^ab) - 2 * d_mu(sqrt(-g)*(n^mu K - a_n^mu))
    gc_err = None
    if check_gauss_codazzi and sp.spatial >= 2:
        trG = [total5(sp, (Gam[m][m][l] for m in R4)) for l in R4]
        Ric4 = [[None] * 4 for _ in R4]
        for i in R4:
            for j in range(i, 4):
                terms = [d4(Gam[k][i][j], k) for k in (1, 2)]
                terms.append(-d4(trG[i], j))
                for l in R4:
                    if trG[l] and Gam[l][i][j]:
                        terms.append(trG[l] * Gam[l][i][j])
                for m in R4:
                    for l in R4:
                        if Gam[m][j][l] and Gam[l][i][m]:
                            terms.append(-(Gam[m][j][l] * Gam[l][i][m]))
                Ric4[i][j] = Ric4[j][i] = total5(sp, terms)
        R4_sc = total5(sp, (gi[i][j] * Ric4[i][j] for i in R4 for j in R4 if gi[i][j] and Ric4[i][j]))

        # Intrinsic 3D Ricci scalar on Sigma (only theta-derivative along Sigma, i.e. d_rho=0, d_theta at fixed rho!)
        def d3(f, a):
            return f.diff(2) if a == 1 else sp.zero()
        Gam3 = [[[None] * 3 for _ in R3] for _ in R3]
        for m in R3:
            for i in R3:
                for j in range(i, 3):
                    val = total5(sp, (gi3[m][k] * (d3(gam[k][j], i) + d3(gam[k][i], j) - d3(gam[i][j], k))
                                      for k in R3 if gi3[m][k])) * F(1, 2)
                    Gam3[m][i][j] = Gam3[m][j][i] = val
        Ric3 = [[sp.zero() for _ in R3] for _ in R3]
        for i in R3:
            for j in range(i, 3):
                terms = []
                for k in R3:
                    terms.append(d3(Gam3[k][i][j], k))
                    terms.append(-d3(Gam3[k][i][k], j))
                    for m in R3:
                        if Gam3[k][k][m] and Gam3[m][i][j]:
                            terms.append(Gam3[k][k][m] * Gam3[m][i][j])
                        if Gam3[k][j][m] and Gam3[m][i][k]:
                            terms.append(-(Gam3[k][j][m] * Gam3[m][i][k]))
                Ric3[i][j] = Ric3[j][i] = total5(sp, terms)
        R3_sc = total5(sp, (gi3[i][j] * Ric3[i][j] for i in R3 for j in R3 if gi3[i][j] and Ric3[i][j]))

        # K_ab K^ab
        K_up = [[total5(sp, (gi3[a][c] * K_ab[c][b] for c in R3 if gi3[a][c] and K_ab[c][b])) for b in R3] for a in R3]
        K2_tr = total5(sp, (K_up[a][b] * K_up[b][a] for a in R3 for b in R3 if K_up[a][b] and K_up[b][a]))

        # Normal acceleration a_n^mu = n^nu nabla_nu n^mu = g^{mu alpha} n^nu dn_cov[nu][alpha]
        a_n_low = [total5(sp, (n_con[nu] * dn_cov[nu][al] for nu in R4 if n_con[nu] and dn_cov[nu][al])) for al in R4]
        a_n = [total5(sp, (gi[mu][al] * a_n_low[al] for al in R4 if gi[mu][al] and a_n_low[al])) for mu in R4]

        # Divergence term: 2 * d_mu(vol * (n^mu * K - a_n^mu))
        W = [vol * (n_con[mu] * K_tr - a_n[mu]) for mu in R4]
        div_term = (d4(W[1], 1) + d4(W[2], 2)) * 2
        lhs = vol * R4_sc
        rhs = vol * (R3_sc + K_tr * K_tr - K2_tr) - div_term
        gc_err = (lhs - rhs).point()

    return dict(
        inv_err=inv_err,
        u_norm_err=u_norm_err,
        n_norm_err=n_norm_err,
        n_orth_err=n_orth_err,
        K_sym_err=K_sym_err,
        K_vs_divn_err=K_vs_divn_err,
        gauss_codazzi_err=gc_err,
        gam=gam, gi3=gi3, sq_gam=sq_gam,
        K_ab=K_ab, K_tr=K_tr,
        GHY_density=K_tr * sq_gam,
        u=u, nu_sc=nu_sc,
        Jn=Jn, Jn_tan=Jn_tan, Jn_norm=Jn_norm, Jn_u=Jn_u,
        gam_pb=gam_pb, K_ab_pb=K_ab_pb, Jn_tan_pb=Jn_tan_pb,
    )
