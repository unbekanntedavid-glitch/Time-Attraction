#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Off-shell test fields on the M1 v2 section 3.2 metric, and direct 4D curvature."""
from fractions import Fraction as F
from math import factorial
from jets import J, var, total

R = range(4)

def linspace_fields(case):
    if case == 0:
        return dict(r0=F(3), sc=F(4,5), cc=F(3,5))
    if case == 1:
        return dict(r0=F(4), sc=F(5,13), cc=F(-12,13))
    raise ValueError(case)

def build(case=0, mode="orig", sector="all", zero_shift=False):
    """sector: all, H0, H2, KRW, none. Test profiles are not stellar solutions."""
    cfg = linspace_fields(case)
    v = var(i=1)
    e = var(j=1)
    r = var(p=1) + cfg["r0"]
    th = var(q=1)
    sc, cc = cfg["sc"], cfg["cc"]
    sin = J({(0,0,0,0):sc, (0,0,0,1):cc, (0,0,0,2):-sc/2})
    cos = J({(0,0,0,0):cc, (0,0,0,1):-sc, (0,0,0,2):-cc/2})
    x = r / cfg["r0"]
    P1 = cos
    P2 = (cos*cos*3 - 1)/2
    P3 = (cos**3*5 - cos*3)/2
    Q1 = sin
    Q3 = sin*(cos*cos*5 - 1)*F(3,2)

    # Rational length scale ell = r0; all shift functions below have length units.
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

    if zero_shift:
        A1 = J(); A3 = J()
    gains = {k: (1 if sector in ("all", k) else 0) for k in ("H0","H2","KRW")}
    if sector not in ("all","none","H0","H2","KRW"):
        raise ValueError(sector)
    fa = 1 + e*H0*P2*gains["H0"]
    fr = 1 + e*H2*P2*gains["H2"]
    fb = 1 + e*KR*P2*gains["KRW"]
    A = N*N*fa
    L2s = L*L*fr
    B = r*r*fb
    C = B*sin*sin
    sh = A1*Q1*v + A3*Q3*v**3
    Cr = chi.diff(1)*P3*v**3
    Cth = chi*Q3*v**3

    def mat(): return [[J() for _ in R] for _ in R]
    g = mat()
    g[0][0] = -A
    g[1][1] = L2s
    g[0][2] = g[2][0] = A*sh
    g[2][2] = B - A*sh*sh
    g[3][3] = C

    # Inverse of ds^2 = -A (dt-sh dtheta)^2 + L2s dr^2 + B dtheta^2 + C dphi^2.
    gi = mat()
    gi[0][0] = -A.inv() + sh*sh/B
    gi[0][2] = gi[2][0] = sh/B
    gi[1][1] = L2s.inv()
    gi[2][2] = B.inv()
    gi[3][3] = C.inv()

    JT = mat()
    for i in R: JT[i][i] = J.c(1)
    JT[0][1] = -Cr
    JT[0][2] = Cth
    JTi = mat()
    for i in R: JTi[i][i] = J.c(1)
    JTi[0][1] = Cr
    JTi[0][2] = -Cth

    ur = -(w1*P1*v + w3*P3*v**3)/L
    uth = -(b1*Q1*v + b3*Q3*v**3)/r
    Sigma = L2s*ur*ur + B*uth*uth
    ut = sh*uth + (1 + Sigma).sqrt()/A.sqrt()
    u = [ut, ur, uth, J()]
    vol = N*L*fa.sqrt()*fr.sqrt()*r*r*fb*sin

    if mode != "orig":
        gt = mulmm(transpose(JT), mulmm(g, JT))
        git = mulmm(JTi, mulmm(gi, transpose(JTi)))
        uut = [total(JTi[i][k]*u[k] for k in R if JTi[i][k] and u[k]) for i in R]
        if mode == "tilde":
            g, gi, u = gt, git, uut
        elif mode == "naive":
            sh_t = sh - Cth
            gn = mat()
            gn[0][0] = -A
            gn[0][1] = gn[1][0] = A*Cr
            gn[0][2] = gn[2][0] = A*sh_t
            gn[1][1] = L2s
            gn[2][2] = B-A*sh_t*sh_t
            gn[3][3] = C
            # Series inversion about the v=0 diagonal metric.
            base_inv = mat()
            base_inv[0][0] = -A.inv()
            base_inv[1][1] = L2s.inv()
            base_inv[2][2] = B.inv()
            base_inv[3][3] = C.inv()
            delta = mat()
            for i in R:
                for j in R:
                    delta[i][j] = J({k:val for k,val in gn[i][j].d.items() if k[0] > 0})
            X = mulmm(base_inv, delta)
            term = base_inv
            inv = [row[:] for row in base_inv]
            for _ in range(6):
                term = mulmm(X, term)
                for i in R:
                    for j in R:
                        term[i][j] = -term[i][j]
                        inv[i][j] = inv[i][j] + term[i][j]
                if not any(term[i][j] for i in R for j in R):
                    break
            # Exact determinant through arbitrary order before truncation:
            # -det = A L2s B C * (1 + A Cr^2/L2s - A^2 Cr^2 sh_t^2/(B L2s)).
            voln = vol*(1 + A*Cr*Cr/L2s - A*A*Cr*Cr*sh_t*sh_t/(B*L2s)).sqrt()
            g, gi, u, vol = gn, inv, uut, voln
        else:
            raise ValueError(mode)
    return dict(g=g, gi=gi, u=u, vol=vol, r=r, sin=sin, JT=JT,
                fields=dict(A=A,L2s=L2s,B=B,C=C,sh=sh,Cr=Cr,Cth=Cth,Sigma=Sigma))

def transpose(a):
    return [[a[j][i] for j in R] for i in R]

def mulmm(a,b):
    out = [[J() for _ in R] for _ in R]
    for i in R:
        for j in R:
            out[i][j] = total(a[i][k]*b[k][j] for k in R if a[i][k] and b[k][j])
    return out

def dcoord(f, a):
    if a in (1,2) and f:
        return f.diff(a)
    return J()

def curvature(s):
    g, gi, u, vol = s["g"], s["gi"], s["u"], s["vol"]
    dg = [[[dcoord(g[i][j], a) for j in R] for i in R] for a in R]
    Gam = [[[J() for _ in R] for _ in R] for _ in R]
    for m in R:
        for i in R:
            for j in range(i,4):
                acc = []
                for k in R:
                    if gi[m][k]:
                        t = dg[i][k][j] + dg[j][k][i] - dg[k][i][j]
                        if t:
                            acc.append(gi[m][k]*t)
                q = total(acc)/2
                Gam[m][i][j] = q
                Gam[m][j][i] = q
    tr = [total(Gam[m][m][l] for m in R) for l in R]
    Ric = [[J() for _ in R] for _ in R]
    for i in R:
        for j in range(i,4):
            acc = [dcoord(Gam[k][i][j], k) for k in (1,2)]
            acc.append(-dcoord(tr[i], j))
            for l in R:
                if tr[l] and Gam[l][i][j]:
                    acc.append(tr[l]*Gam[l][i][j])
            for m in R:
                for l in R:
                    if Gam[m][j][l] and Gam[l][i][m]:
                        acc.append(-(Gam[m][j][l]*Gam[l][i][m]))
            Ric[i][j] = Ric[j][i] = total(acc)
    Ricc = total(gi[i][j]*Ric[i][j] for i in R for j in R if gi[i][j] and Ric[i][j])

    Du = [[J() for _ in R] for _ in R]
    for a in R:
        for m in R:
            Du[a][m] = total([dcoord(u[m],a)] + [Gam[m][a][k]*u[k] for k in R if Gam[m][a][k] and u[k]])
    U = [[total(gi[b][k]*Du[k][m] for k in R if gi[b][k] and Du[k][m]) for m in R] for b in R]
    V = [[total(g[m][k]*Du[b][k] for k in R if g[m][k] and Du[b][k]) for m in R] for b in R]
    I1 = total(U[b][m]*V[b][m] for b in R for m in R if U[b][m] and V[b][m])
    I2 = total(Du[a][a] for a in R)**2
    I3 = total(Du[b][m]*Du[m][b] for b in R for m in R if Du[b][m] and Du[m][b])
    acc = [total(u[a]*Du[a][m] for a in R if u[a] and Du[a][m]) for m in R]
    I4 = total(g[m][n]*acc[m]*acc[n] for m in R for n in R if g[m][n] and acc[m] and acc[n])

    # GHY via divergence of the outward unit normal.
    n = [gi[m][1]/gi[1][1].sqrt() for m in R]
    flux = [vol*nm for nm in n]
    K = total(dcoord(flux[m],m) for m in (1,2))/vol
    gamma_det_guard = None
    # Induced determinant for the stationary metric classes used here:
    # sqrt(|gamma|) = vol * sqrt(g^rr), because vol^2 = |det gamma| / g^rr.
    sqg = vol*gi[1][1].sqrt()
    ghy = K*sqg

    norm = total(g[i][j]*u[i]*u[j] for i in R for j in R if g[i][j] and u[i] and u[j])
    prod = mulmm(g,gi)
    inv_err = any( (prod[i][j] - (1 if i == j else 0)) for i in R for j in R)
    return dict(EH=(vol*Ricc).point(),
                I1=(vol*I1).point(), I2=(vol*I2).point(),
                I3=(vol*I3).point(), I4=(vol*I4).point(),
                GHY=ghy.point(), norm=(norm+1).point(), inverse_error=inv_err,
                mixing=dict(gt_theta=bool(g[0][2]), gr_theta=bool(g[1][2]), gt_r=bool(g[0][1])))
