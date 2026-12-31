#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Generic symbolic Einstein-Hilbert density for the original stationary metric and its consistent transform."""
import sympy as sp

def ricci_scalar(g, coords, gi=None):
    n = len(coords)
    if gi is None:
        gi = g.inv(method="ADJ")
    gi = gi.applyfunc(sp.cancel)
    low = {}
    for k in range(n):
        for i in range(n):
            for j in range(i, n):
                z = (sp.diff(g[k,j],coords[i]) + sp.diff(g[k,i],coords[j]) - sp.diff(g[i,j],coords[k]))/2
                low[k,i,j] = low[k,j,i] = z
    Gam = [[[0]*n for _ in range(n)] for _ in range(n)]
    for m in range(n):
        for i in range(n):
            for j in range(i,n):
                z = sum(gi[m,k]*low[k,i,j] for k in range(n) if gi[m,k] != 0 and low[k,i,j] != 0)
                Gam[m][i][j] = Gam[m][j][i] = sp.cancel(z)
    tr = [sp.cancel(sum(Gam[m][m][l] for m in range(n))) for l in range(n)]
    Ric = sp.zeros(n)
    for i in range(n):
        for j in range(i,n):
            z = sum(sp.diff(Gam[k][i][j],coords[k]) for k in range(n)) - sp.diff(tr[i],coords[j])
            z += sum(tr[l]*Gam[l][i][j] for l in range(n) if tr[l] != 0 and Gam[l][i][j] != 0)
            z -= sum(Gam[m][j][l]*Gam[l][i][m] for m in range(n) for l in range(n)
                     if Gam[m][j][l] != 0 and Gam[l][i][m] != 0)
            Ric[i,j] = Ric[j,i] = sp.cancel(z)
    return sp.cancel(sum(gi[i,j]*Ric[i,j] for i in range(n) for j in range(n)
                         if gi[i,j] != 0 and Ric[i,j] != 0))

def generic():
    t,r,th,ph,v,e = sp.symbols("t r theta phi v eps2", real=True)
    A,D,B,C,s = [sp.Function(n)(r,th) for n in ("A","D","B","C","s")]
    g = sp.Matrix([[-A,0,A*s,0],[0,D,0,0],[A*s,0,B-A*s*s,0],[0,0,0,C]])
    R4 = ricci_scalar(g,[t,r,th,ph])
    h = sp.diag(D,B,C)
    R3 = ricci_scalar(h,[r,th,ph])
    hv = sp.sqrt(D*B*C)
    alpha = sp.sqrt(A)
    divergence = sp.diff(hv/D*sp.diff(alpha,r),r) + sp.diff(hv/B*sp.diff(alpha,th),th)
    vol = alpha*hv
    rhs = vol*R3 - 2*divergence + vol*A*sp.diff(s,r)**2/(2*D*B)
    residual = sp.cancel(sp.expand_power_base(sp.simplify((vol*R4-rhs)/vol)))

    # Transformed shift and radial mixing: show invariance of the two-form d(omega).
    chi = sp.Function("chi")(r)
    P3 = sp.Function("P3")(th)
    wr = v**3*sp.diff(chi,r)*P3
    wt = s + v**3*chi*sp.diff(P3,th)
    # omega = d(t_new) - wr*dr - wt*d(theta)
    two_form = -sp.diff(wt,r) + sp.diff(wr,th)
    form_residual = sp.simplify(two_form + sp.diff(s,r))

    J = sp.Matrix([[1,-wr,-v**3*chi*sp.diff(P3,th),0],[0,1,0,0],[0,0,1,0],[0,0,0,1]])
    gt = (J.T*g*J).applyfunc(sp.expand)
    s_t = wt
    wr_s = wr
    expected = sp.Matrix([
        [-A, A*wr_s, A*s_t, 0],
        [A*wr_s, D-A*wr_s**2, -A*s_t*wr_s, 0],
        [A*s_t, -A*s_t*wr_s, B-A*s_t**2, 0],
        [0,0,0,C]])
    transform_residual = (gt-expected).applyfunc(sp.simplify)

    # Linear l=2 coefficient of the shift-dependent EH density.
    N,L = sp.symbols("N L", positive=True)
    H0,H2,KR,P2,sr = sp.symbols("H0 H2 K_RW P2 s_r", real=True)
    st = sp.Symbol("sin_theta", positive=True)
    ae = N**2*(1+e*H0*P2)
    de = L**2*(1+e*H2*P2)
    be = r**2*(1+e*KR*P2)
    ve = N*L*r**2*st*sp.sqrt((1+e*H0*P2)*(1+e*H2*P2))*(1+e*KR*P2)
    shift_density = ve*ae*sr**2/(2*de*be)
    base = sp.simplify(shift_density.subs(e,0))
    linear = sp.simplify(sp.diff(shift_density,e).subs(e,0))
    total_base = sp.simplify(sp.diff(ve,e).subs(e,0))
    return dict(residual=str(residual), form_residual=str(form_residual),
                transform_zero=bool(transform_residual == sp.zeros(4)),
                EH_shift_spherical=str(base), EH_shift_l2_linear=str(linear),
                volume_l2_linear=str(total_base), R4=R4, symbols=(A,D,B,C,s,r,th))
