#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Prescribed length-dimension test fields, 4D bulk curvature/aether, and 3D prescribed-surface boundary geometry."""
from __future__ import annotations
from fractions import Fraction as F
from jets5 import JetSpace, J5, total5, mat_zero, transpose, mulmm, determinant, invert_series, invert_3x3

R4 = range(4)
R3 = range(3)

def point_config(case: int):
    if case == 0:
        return dict(r0=F(3), sc=F(4, 5), cc=F(3, 5))
    if case == 1:
        return dict(r0=F(4), sc=F(5, 13), cc=F(-12, 13))
    raise ValueError(case)

def base_profiles(sp: JetSpace, case: int, xi2: F = F(0)):
    """Prescribed smooth off-shell test profiles matching DE7 l=2 bulk v1.1 and combined v1.0,
    evaluated in surface-adapted radial jet coordinate rho = r - eps2*xi2*P2(cos(theta))."""
    cfg = point_config(case)
    sc, cc = cfg["sc"], cfg["cc"]
    sin = J5(sp, {(0,0,0,0,0): sc, (0,0,0,0,1): cc, (0,0,0,0,2): -sc/2})
    cos = J5(sp, {(0,0,0,0,0): cc, (0,0,0,0,1): -sc, (0,0,0,0,2): -cc/2})
    P1 = cos
    P2 = (cos*cos*3 - 1)/2
    P2p = -(cos*sin)*3
    P3 = (cos**3*5 - cos*3)/2
    Q1 = sin
    Q3 = sin*(cos*cos*5 - 1)*F(3, 2)

    e = sp.var(ie=1) if sp.max_e else sp.zero()
    Delta = e * P2 * xi2 if (sp.max_e and xi2) else sp.zero()
    Delta_th = e * P2p * xi2 if (sp.max_e and xi2) else sp.zero()
    r = sp.var(pr=1) + cfg["r0"] + Delta
    x = r / cfg["r0"]
    ell = cfg["r0"]

    if case == 0:
        N = F(5,6) + (x-1)/7 + (x-1)**2/11
        L = F(4,3) - (x-1)/5 + (x-1)**2/9
        A1 = (x + x**2/3) * (ell/5)
        A3 = (F(1,2) - x/4 + x**2/8) * ell
        chi = (x**2/3 + x/5 - F(1,7)) * ell
        w1, b1 = F(1,3) + x/5, F(-1,4) + x**2/7
        w3, b3 = F(1,5) - x**2/8, F(2,7) + x/9
        H0 = F(1,3) + x/5 + x**2/13
        H2 = F(-1,4) + x**2/6 - x/8
        KR = F(1,5) + x/7 - x**2/10
    else:
        N = F(3,4) - (x-1)/6 + (x-1)**2/8
        L = F(5,4) + (x-1)/7 - (x-1)**2/12
        A1 = (F(-1,3) + x**2/4) * (ell/3)
        A3 = (F(1,4) + x/3 - x**2/9) * ell
        chi = (F(-1,5) + x**2/4 + x/11) * ell
        w1, b1 = F(-1,5) + x**2/6, F(1,3) - x/8
        w3, b3 = F(2,5) + x/7, F(-1,6) + x**2/9
        H0 = F(-1,5) + x**2/8 + x/9
        H2 = F(1,3) - x/6 + x**2/11
        KR = F(-1,6) + x/5 + x**2/14
    return dict(r=r, x=x, sin=sin, cos=cos, P1=P1, P2=P2, P2p=P2p, P3=P3, Q1=Q1, Q3=Q3,
                Delta=Delta, Delta_th=Delta_th, xi2=xi2,
                N=N, L=L, A1=A1, A3=A3, chi=chi, w1=w1, b1=b1, w3=w3, b3=b3,
                H0=H0, H2=H2, KR=KR, cfg=cfg)

def build_level1(sp: JetSpace, case: int = 0, mode: str = "orig", sector: str = "all", xi2: F = F(0)):
    """KA-2 level-1 metric and aether on l=2 background through sp.max_v, sp.max_e."""
    f = base_profiles(sp, case, xi2=xi2)
    v = sp.var(iv=1)
    e = sp.var(ie=1) if sp.max_e else sp.zero()
    if sector not in ("all", "none", "H0", "H2", "KRW"):
        raise ValueError(sector)
    gains = {k: (1 if sector in ("all", k) else 0) for k in ("H0", "H2", "KRW")}
    fa = 1 + e*f["H0"]*f["P2"]*gains["H0"]
    fr = 1 + e*f["H2"]*f["P2"]*gains["H2"]
    fb = 1 + e*f["KR"]*f["P2"]*gains["KRW"]
    A = f["N"]*f["N"]*fa
    L2s = f["L"]*f["L"]*fr
    B = f["r"]*f["r"]*fb
    C = B*f["sin"]*f["sin"]
    sh = f["A1"]*f["Q1"]*v + f["A3"]*f["Q3"]*v**3
    Cr = f["chi"].diff(1)*f["P3"]*v**3
    Cth = f["chi"]*f["Q3"]*v**3

    g = mat_zero(sp, 4)
    g[0][0] = -A
    g[1][1] = L2s
    g[0][2] = g[2][0] = A*sh
    g[2][2] = B - A*sh*sh
    g[3][3] = C

    gi = mat_zero(sp, 4)
    gi[0][0] = -A.inv() + sh*sh/B
    gi[0][2] = gi[2][0] = sh/B
    gi[1][1] = L2s.inv()
    gi[2][2] = B.inv()
    gi[3][3] = C.inv()

    ur = -(f["w1"]*f["P1"]*v + f["w3"]*f["P3"]*v**3)/f["L"]
    uth = -(f["b1"]*f["Q1"]*v + f["b3"]*f["Q3"]*v**3)/f["r"]
    Sigma = L2s*ur*ur + B*uth*uth
    ut = sh*uth + (1 + Sigma).sqrt()/A.sqrt()
    u = [ut, ur, uth, sp.zero()]
    vol = f["N"]*f["L"]*fa.sqrt()*fr.sqrt()*f["r"]*f["r"]*fb*f["sin"]

    if mode != "orig":
        JT = mat_zero(sp, 4)
        for i in R4: JT[i][i] = sp.const(1)
        JT[0][1] = -Cr
        JT[0][2] = Cth
        JTi = mat_zero(sp, 4)
        for i in R4: JTi[i][i] = sp.const(1)
        JTi[0][1] = Cr
        JTi[0][2] = -Cth
        gt = mulmm(sp, transpose(JT), mulmm(sp, g, JT))
        git = mulmm(sp, JTi, mulmm(sp, gi, transpose(JTi)))
        uut = [total5(sp, (JTi[i][k]*u[k] for k in R4 if JTi[i][k] and u[k])) for i in R4]
        if mode == "tilde":
            g, gi, u = gt, git, uut
        elif mode == "naive":
            sh_t = sh - Cth
            gn = mat_zero(sp, 4)
            gn[0][0] = -A
            gn[0][1] = gn[1][0] = A*Cr
            gn[0][2] = gn[2][0] = A*sh_t
            gn[1][1] = L2s
            gn[2][2] = B - A*sh_t*sh_t
            gn[3][3] = C
            diag_inv = mat_zero(sp, 4)
            diag_inv[0][0] = (-A).inv()
            diag_inv[1][1] = L2s.inv()
            diag_inv[2][2] = B.inv()
            diag_inv[3][3] = C.inv()
            gin = invert_series(sp, gn, diag_inv, sp.max_v)
            vol = (-determinant(sp, gn)).sqrt()
            g, gi, u = gn, gin, uut
        else:
            raise ValueError(mode)
    return dict(sp=sp, g=g, gi=gi, u=u, vol=vol, r=f["r"], sin=f["sin"],
                Delta_th=f["Delta_th"], xi2=xi2, fields=f)

def build_level2(sp: JetSpace, case: int = 0, component: str = "all", sector: str = "all",
                 mode: str = "orig", xi2: F = F(0)):
    """KA-2 level-2 metric variations (Delta_thth, eps_r, eps_rth) on l=2 background through sp.max_v, sp.max_e, sp.max_s."""
    base = build_level1(sp, case=case, mode="orig", sector=sector, xi2=xi2)
    f = base["fields"]
    s = sp.var(is_=1) if sp.max_s else sp.zero()
    delta = f["r"]*f["r"]*f["P2"]*(F(1, 3) + f["x"]/7)/4
    er = f["P3"]*(F(1, 4) + f["x"]/9)/3
    erth = f["r"]*f["sin"]*(F(1, 5) - f["x"]/11)/3
    if component not in ("Delta_thth", "eps_r", "eps_rth", "all"):
        raise ValueError(component)
    dt = delta if component in ("Delta_thth", "all") else sp.zero()
    ev = er if component in ("eps_r", "all") else sp.zero()
    ert = erth if component in ("eps_rth", "all") else sp.zero()

    g = [row[:] for row in base["g"]]
    g[0][1] = g[1][0] = g[0][1] + s*ev
    g[1][2] = g[2][1] = g[1][2] + s*ert
    g[2][2] = g[2][2] + s*dt

    gi = invert_series(sp, g, base["gi"], sp.max_s)
    vol = (-determinant(sp, g)).sqrt()

    ur, uth = base["u"][1], base["u"][2]
    A = -g[0][0]
    lin = g[0][1]*ur + g[0][2]*uth
    spatial = g[1][1]*ur*ur + g[2][2]*uth*uth + g[1][2]*ur*uth*2
    ut = (lin + (lin*lin + A*(spatial + 1)).sqrt())/A
    u = [ut, ur, uth, sp.zero()]
    if mode == "tilde":
        v = sp.var(iv=1)
        Cr = f["chi"].diff(1)*f["P3"]*v**3
        Cth = f["chi"]*f["Q3"]*v**3
        JT = mat_zero(sp, 4)
        for i in R4: JT[i][i] = sp.const(1)
        JT[0][1] = -Cr
        JT[0][2] = Cth
        JTi = mat_zero(sp, 4)
        for i in R4: JTi[i][i] = sp.const(1)
        JTi[0][1] = Cr
        JTi[0][2] = -Cth
        g = mulmm(sp, transpose(JT), mulmm(sp, g, JT))
        gi = mulmm(sp, JTi, mulmm(sp, gi, transpose(JTi)))
        u = [total5(sp, (JTi[i][k]*u[k] for k in R4 if JTi[i][k] and u[k])) for i in R4]
    elif mode != "orig":
        raise ValueError(mode)
    return dict(sp=sp, g=g, gi=gi, u=u, vol=vol, r=f["r"], sin=f["sin"],
                Delta_th=f["Delta_th"], xi2=xi2, fields=f)

def intrinsic_3d(sp: JetSpace, gam, sin):
    """Intrinsic 3D geometry on prescribed surface Sigma (rho = r0) with coordinates (t, theta, phi)."""
    gi3, det = invert_3x3(sp, gam)
    sq = (-det).sqrt()

    def d3(f, a):
        return f.diff(2) if a == 1 else sp.zero()

    Gam = [[[None]*3 for _ in R3] for _ in R3]
    for m in R3:
        for i in R3:
            for j in range(i, 3):
                val = total5(sp, (
                    gi3[m][k]*(d3(gam[k][j], i) + d3(gam[k][i], j) - d3(gam[i][j], k))
                    for k in R3 if gi3[m][k]
                )) * F(1, 2)
                Gam[m][i][j] = Gam[m][j][i] = val

    def R_up(a, b, c, d):
        z = d3(Gam[a][b][d], c) - d3(Gam[a][b][c], d)
        terms = [z]
        for m in R3:
            if Gam[a][c][m] and Gam[m][b][d]:
                terms.append(Gam[a][c][m]*Gam[m][b][d])
            if Gam[a][d][m] and Gam[m][b][c]:
                terms.append(-(Gam[a][d][m]*Gam[m][b][c]))
        return total5(sp, terms)

    Ric3 = [[sp.zero() for _ in R3] for _ in R3]
    for i in R3:
        for j in range(i, 3):
            z = total5(sp, (R_up(k, i, k, j) for k in R3))
            Ric3[i][j] = Ric3[j][i] = z
    R3_scalar = total5(sp, (gi3[i][j]*Ric3[i][j] for i in R3 for j in R3 if gi3[i][j] and Ric3[i][j]))

    R_tthth = total5(sp, (gam[0][a]*R_up(a, 1, 0, 1) for a in R3 if gam[0][a]))
    R_tphitphi = total5(sp, (gam[0][a]*R_up(a, 2, 0, 2) for a in R3 if gam[0][a]))
    gauss_tf = (R_tthth - R_tphitphi/(sin*sin)) * F(1, 2)
    K0_diag = (R3_scalar * 2).sqrt()
    return dict(gi3=gi3, sq=sq, R3=R3_scalar, K0_diag=K0_diag, K0_diag_density=K0_diag*sq, gauss_tf=gauss_tf)

def curvature_4d(obj):
    """Direct 4D bulk EH + four aether invariants, and separate 3D prescribed-surface boundary GHY + Gauss-Codazzi checks."""
    sp = obj["sp"]
    g, gi, u, vol, sin = obj["g"], obj["gi"], obj["u"], obj["vol"], obj["sin"]
    Delta_th = obj.get("Delta_th", sp.zero())

    prod = mulmm(sp, g, gi)
    inv_err = False
    for i in R4:
        for j in R4:
            e = prod[i][j] - (1 if i == j else 0)
            if e.point():
                inv_err = True

    def d(f, axis):
        if axis == 1:
            return f.diff(1)
        if axis == 2:
            return f.diff(2) - Delta_th * f.diff(1) if Delta_th else f.diff(2)
        return sp.zero()

    low = {}
    for k in R4:
        for i in R4:
            for j in range(i, 4):
                z = (d(g[k][j], i) + d(g[k][i], j) - d(g[i][j], k)) * F(1, 2)
                low[k, i, j] = low[k, j, i] = z

    Gam = [[[None]*4 for _ in R4] for _ in R4]
    for m in R4:
        for i in R4:
            for j in range(i, 4):
                z = total5(sp, (gi[m][k]*low[k, i, j] for k in R4 if gi[m][k] and low[k, i, j]))
                Gam[m][i][j] = Gam[m][j][i] = z

    tr = [total5(sp, (Gam[m][m][l] for m in R4)) for l in R4]
    Ric = [[None]*4 for _ in R4]
    for i in R4:
        for j in range(i, 4):
            terms = [d(Gam[k][i][j], k) for k in (1, 2)]
            terms.append(-d(tr[i], j))
            for l in R4:
                if tr[l] and Gam[l][i][j]:
                    terms.append(tr[l]*Gam[l][i][j])
            for m in R4:
                for l in R4:
                    if Gam[m][j][l] and Gam[l][i][m]:
                        terms.append(-(Gam[m][j][l]*Gam[l][i][m]))
            Ric[i][j] = Ric[j][i] = total5(sp, terms)

    R4_sc = total5(sp, (gi[i][j]*Ric[i][j] for i in R4 for j in R4 if gi[i][j] and Ric[i][j]))
    EH = (vol * R4_sc).point()

    # Covariant derivative dn[a][m] = nabla_a u^m
    dn = [[None]*4 for _ in R4]
    for a in R4:
        for m in R4:
            terms = [d(u[m], a)]
            for k in R4:
                if Gam[m][a][k] and u[k]:
                    terms.append(Gam[m][a][k]*u[k])
            dn[a][m] = total5(sp, terms)

    V = [[total5(sp, (g[b][c]*dn[a][c] for c in R4 if g[b][c] and dn[a][c])) for b in R4] for a in R4]
    N_mat = [[total5(sp, (gi[b][d]*V[a][b] for b in R4 if gi[b][d] and V[a][b])) for d in R4] for a in R4]
    M_mat = [[total5(sp, (gi[a][c]*V[c][d] for c in R4 if gi[a][c] and V[c][d])) for d in R4] for a in R4]
    I1_s = total5(sp, (M_mat[a][d]*N_mat[a][d] for a in R4 for d in R4 if M_mat[a][d] and N_mat[a][d]))
    theta_tr = total5(sp, (dn[a][a] for a in R4))
    I2_s = theta_tr * theta_tr
    I3_s = total5(sp, (dn[a][b]*dn[b][a] for a in R4 for b in R4 if dn[a][b] and dn[b][a]))
    acc = [total5(sp, (u[a]*dn[a][m] for a in R4 if u[a] and dn[a][m])) for m in R4]
    I4_s = total5(sp, (g[i][j]*acc[i]*acc[j] for i in R4 for j in R4 if g[i][j] and acc[i] and acc[j]))
    norm = total5(sp, (g[i][j]*u[i]*u[j] for i in R4 for j in R4 if g[i][j] and u[i] and u[j])) + 1

    # Prescribed surface Sigma: F(r, theta) = r - r0 - Delta(theta) = 0
    dF = [sp.zero(), sp.const(1), -Delta_th, sp.zero()]
    S_norm = total5(sp, (gi[a][b]*dF[a]*dF[b] for a in (1, 2) for b in (1, 2) if gi[a][b] and dF[a] and dF[b]))
    norm_F = S_norm.sqrt()
    n_cov = [dF[a] / norm_F for a in R4]
    n_vec = [total5(sp, (gi[m][a]*n_cov[a] for a in (1, 2) if gi[m][a] and n_cov[a])) for m in R4]
    n_norm_def = total5(sp, (g[i][j]*n_vec[i]*n_vec[j] for i in R4 for j in R4 if g[i][j] and n_vec[i] and n_vec[j])) - 1

    # Tangent basis e[a][mu] for a in (0:t, 1:theta, 2:phi)
    eb = [
        [sp.const(1), sp.zero(), sp.zero(), sp.zero()],
        [sp.zero(), Delta_th, sp.const(1), sp.zero()],
        [sp.zero(), sp.zero(), sp.zero(), sp.const(1)],
    ]
    ortho_def = False
    for a in R3:
        dot = total5(sp, (n_cov[m]*eb[a][m] for m in R4 if n_cov[m] and eb[a][m]))
        if dot.point():
            ortho_def = True

    gam = [[total5(sp, (eb[a][m]*eb[b][n]*g[m][n] for m in R4 for n in R4 if eb[a][m] and eb[b][n] and g[m][n]))
            for b in R3] for a in R3]
    b3 = intrinsic_3d(sp, gam, sin)

    # Extrinsic curvature K_{ab} = e_a^mu e_b^nu nabla_mu n_nu
    nab_n = [[total5(sp, [d(n_cov[nu], mu)] + [-(Gam[l][mu][nu]*n_cov[l]) for l in (1, 2) if Gam[l][mu][nu] and n_cov[l]])
              for nu in R4] for mu in R4]
    K_ab = [[total5(sp, (eb[a][mu]*eb[b][nu]*nab_n[mu][nu] for mu in R4 for nu in R4 if eb[a][mu] and eb[b][nu] and nab_n[mu][nu]))
             for b in R3] for a in R3]
    K_sym_def = False
    for a in R3:
        for b in range(a + 1, 3):
            if (K_ab[a][b] - K_ab[b][a]).point():
                K_sym_def = True

    K_extr = total5(sp, (b3["gi3"][a][b]*K_ab[a][b] for a in R3 for b in R3 if b3["gi3"][a][b] and K_ab[a][b]))
    flux = [vol * n_vec[m] for m in R4]
    div_flux = total5(sp, (d(flux[m], m) for m in (1, 2)))
    div_n = div_flux / vol
    K_vs_div_def = (K_extr - div_n).point()

    GHY_bare_jet = K_extr * b3["sq"]
    GHY_div_jet = div_flux * norm_F
    gc_no_double_def = (GHY_bare_jet - GHY_div_jet).point()
    GHY_ref_kov_diag_jet = GHY_bare_jet - b3["K0_diag_density"]

    return dict(
        inverse_error=inv_err,
        norm=norm.point(),
        n_norm_defect=n_norm_def.point(),
        ortho_defect=ortho_def,
        K_sym_defect=K_sym_def,
        K_vs_div_defect=K_vs_div_def,
        gauss_codazzi_defect=gc_no_double_def,
        EH=EH,
        I1=(vol*I1_s).point(),
        I2=(vol*I2_s).point(),
        I3=(vol*I3_s).point(),
        I4=(vol*I4_s).point(),
        GHY=GHY_bare_jet.point(),
        K0_ref_kov_diag=b3["K0_diag"].point(),
        K0_ref_kov_diag_density=b3["K0_diag_density"].point(),
        GHY_ref_kov_diag=GHY_ref_kov_diag_jet.point(),
        gauss_tf=b3["gauss_tf"].point(),
        R3_gamma=b3["R3"].point(),
        sqrt_gamma=b3["sq"].point(),
    )

def limiting_cases():
    """Flat space and Schwarzschild checks for 4D bulk curvature, bare GHY, Gauss-Codazzi, Ref-kov diag, and Ref-Mink."""
    sp = JetSpace(max_v=0, max_e=0, max_s=0, spatial=2)
    out = {}
    r0 = F(3)
    r = sp.var(pr=1) + r0
    sin = J5(sp, {(0,0,0,0,0): F(4,5), (0,0,0,0,1): F(3,5), (0,0,0,0,2): F(-2,5)})
    for name, mass2 in (("flat", F(0)), ("schwarzschild", F(5, 3))):
        fa = 1 - mass2/r
        g = mat_zero(sp, 4)
        gi = mat_zero(sp, 4)
        diag = [-fa, fa.inv(), r*r, r*r*sin*sin]
        for i in R4:
            g[i][i] = diag[i]
            gi[i][i] = diag[i].inv()
        vol = r*r*sin
        u = [fa.sqrt().inv(), sp.zero(), sp.zero(), sp.zero()]
        c = curvature_4d(dict(sp=sp, g=g, gi=gi, u=u, vol=vol, r=r, sin=sin, Delta_th=sp.zero()))
        out[f"limiting_{name}_inverse"] = not c["inverse_error"]
        out[f"limiting_{name}_EH_zero"] = not bool(c["EH"])
        out[f"limiting_{name}_n_norm"] = not bool(c["n_norm_defect"])
        out[f"limiting_{name}_ortho"] = not c["ortho_defect"]
        out[f"limiting_{name}_K_sym"] = not c["K_sym_defect"]
        out[f"limiting_{name}_K_vs_div"] = not bool(c["K_vs_div_defect"])
        out[f"limiting_{name}_gauss_codazzi"] = not bool(c["gauss_codazzi_defect"])
        expected_ghy = (fa*r*r*sin*((fa.diff(1)/2)/fa + 2/r)).point()
        out[f"limiting_{name}_GHY_bare"] = c["GHY"] == expected_ghy
        expected_k0 = (sp.const(2)/r).point()
        out[f"limiting_{name}_K0_diag_equals_2_over_r"] = c["K0_ref_kov_diag"] == expected_k0
        expected_sub = (fa*r*r*sin*((fa.diff(1)/2)/fa + 2/r) - (sp.const(2)/r)*fa.sqrt()*r*r*sin).point()
        out[f"limiting_{name}_GHY_ref_kov_equals_ref_mink"] = c["GHY_ref_kov_diag"] == expected_sub
        out[f"limiting_{name}_gauss_obstruction_zero"] = not bool(c["gauss_tf"])
        out[f"limiting_{name}_norm"] = not bool(c["norm"])
    return out
