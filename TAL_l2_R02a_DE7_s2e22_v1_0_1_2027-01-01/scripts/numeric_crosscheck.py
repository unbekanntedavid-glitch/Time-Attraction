#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Separate float64 (NumPy) and high-precision mpmath (wp=30/40/60) complex-circle Fourier crosschecks
for both KA-2 levels and both prescribed surface options (xi2=0, xi2=1/4), with bulk and boundary
tracked separately, multi-setting stability sweeps, raw deviations, and finiteness enforced before every max."""
from __future__ import annotations
import cmath
import itertools
import math
from fractions import Fraction
from multiprocessing import Pool
import mpmath as mp
import numpy as np

CAPTURE = {}

BULK_KEYS = ("EH", "I1", "I2", "I3", "I4")
BOUNDARY_KEYS = ("GHY", "GHY_ref_kov_diag")
KEYS = BULK_KEYS + BOUNDARY_KEYS
E00 = np.zeros((3, 3), dtype=complex); E00[0, 0] = 1

class NonFiniteCrosscheckError(FloatingPointError):
    """Raised before aggregation when a numerical crosscheck value is not finite."""
    def __init__(self, path_name, stage, case, detail=""):
        self.path_name = path_name
        self.stage = stage
        self.case = case
        suffix = f" ({detail})" if detail else ""
        super().__init__(f"non-finite {stage} in {path_name} crosscheck, case {case}{suffix}")

def require_finite(values, path_name, stage, case, detail=""):
    if not bool(np.all(np.isfinite(values))):
        raise NonFiniteCrosscheckError(path_name, stage, case, detail)

def require_finite_mp(val, path_name, stage, case, detail=""):
    if isinstance(val, (list, tuple)):
        for x in val:
            require_finite_mp(x, path_name, stage, case, detail)
        return
    if not (mp.isfinite(mp.re(val)) and mp.isfinite(mp.im(val))):
        raise NonFiniteCrosscheckError(path_name, stage, case, detail)

def _mul(a, b):
    out = np.zeros((3, 3), dtype=complex)
    for p in range(3):
        for q in range(3 - p):
            for i in range(p + 1):
                for j in range(q + 1):
                    out[p, q] += a[i, j] * b[p - i, q - j]
    return out

class T:
    __slots__ = ("a",)
    def __init__(self, a=0):
        if isinstance(a, np.ndarray):
            self.a = a.copy()
        else:
            self.a = np.zeros((3, 3), dtype=complex)
            self.a[0, 0] = a
    def __add__(self, o):
        return T(self.a + (o.a if isinstance(o, T) else o * E00))
    __radd__ = __add__
    def __neg__(self): return T(-self.a)
    def __sub__(self, o): return self + (-o if isinstance(o, T) else -T(o))
    def __rsub__(self, o): return T(o) + (-self)
    def __mul__(self, o):
        return T(_mul(self.a, o.a)) if isinstance(o, T) else T(self.a * o)
    __rmul__ = __mul__
    def reciprocal(self):
        c = self.a[0, 0]
        d = self.a / c; d[0, 0] = 0
        d2 = _mul(d, d)
        return T((E00 - d + d2) / c)
    def __truediv__(self, o):
        return self * (o.reciprocal() if isinstance(o, T) else 1 / o)
    def __rtruediv__(self, o): return self.reciprocal() * o
    def __pow__(self, n):
        if n == 0.5:
            c = self.a[0, 0]
            d = self.a / c; d[0, 0] = 0
            d2 = _mul(d, d)
            return T(cmath.sqrt(c) * (E00 + d/2 - d2/8))
        out = T(1)
        for _ in range(n): out = out * self
        return out
    def derivative(self, axis):
        out = np.zeros((3, 3), dtype=complex)
        for p in range(3):
            for q in range(3 - p):
                if axis == 1 and p:
                    out[p - 1, q] = p * self.a[p, q]
                elif axis == 2 and q:
                    out[p, q - 1] = q * self.a[p, q]
        return T(out)
    @property
    def value(self): return self.a[0, 0]

def _invert_4x4(g):
    R = range(4)
    num = np.array([[g[i][j].value for j in R] for i in R])
    invnum = np.linalg.inv(num)
    gi = [[T(invnum[i, j]) for j in R] for i in R]
    for _ in range(2):
        err = [[T(1 if i == j else 0) - sum((g[i][k] * gi[k][j] for k in R), T(0))
                for j in R] for i in R]
        gi = [[gi[i][j] + sum((gi[i][k] * err[k][j] for k in R), T(0))
               for j in R] for i in R]
    return gi

def _invert_3x3(gam):
    R3 = range(3)
    num = np.array([[gam[i][j].value for j in R3] for i in R3])
    invnum = np.linalg.inv(num)
    gi3 = [[T(invnum[i, j]) for j in R3] for i in R3]
    for _ in range(2):
        err = [[T(1 if i == j else 0) - sum((gam[i][k] * gi3[k][j] for k in R3), T(0))
                for j in R3] for i in R3]
        gi3 = [[gi3[i][j] + sum((gi3[i][k] * err[k][j] for k in R3), T(0))
                for j in R3] for i in R3]
    return gi3

def _eval_quantities(g, u, Delta_th):
    R = range(4)
    gi = _invert_4x4(g)
    has_dth = isinstance(Delta_th, T) and np.any(Delta_th.a != 0)
    def d(f, a):
        if a == 1:
            return f.derivative(1)
        if a == 2:
            return f.derivative(2) - Delta_th * f.derivative(1) if has_dth else f.derivative(2)
        return T(0)

    Gam = [[[None]*4 for _ in R] for _ in R]
    for m in R:
        for i in R:
            for j in range(i, 4):
                val = sum((gi[m][k]*(d(g[k][j], i) + d(g[k][i], j) - d(g[i][j], k))
                           for k in R), T(0)) * 0.5
                Gam[m][i][j] = Gam[m][j][i] = val
    Ric = np.zeros((4, 4), dtype=complex)
    for i in R:
        for j in range(i, 4):
            val = T(0)
            for k in R:
                val += d(Gam[k][i][j], k) - d(Gam[k][i][k], j)
                for l in R:
                    val += Gam[k][k][l]*Gam[l][i][j] - Gam[k][j][l]*Gam[l][i][k]
            Ric[i, j] = Ric[j, i] = val.value

    # Block-diagonal determinant: g[3][3] * det(3x3 upper-left)
    det3u = (g[0][0]*(g[1][1]*g[2][2] - g[1][2]*g[2][1])
           - g[0][1]*(g[1][0]*g[2][2] - g[1][2]*g[2][0])
           + g[0][2]*(g[1][0]*g[2][1] - g[1][1]*g[2][0]))
    vol = (-(det3u * g[3][3])) ** 0.5

    dn = [[d(u[m], a) + sum((Gam[m][a][k]*u[k] for k in R), T(0)) for m in R] for a in R]
    Du = np.array([[dn[a][m].value for m in R] for a in R])
    G = np.array([[g[i][j].value for j in R] for i in R])
    GI = np.array([[gi[i][j].value for j in R] for i in R])
    U = np.array([x.value for x in u])
    V = Du @ G
    I1 = np.einsum("ac,bd,ab,cd->", GI, GI, V, V)
    I2 = np.trace(Du) ** 2
    I3 = np.trace(Du @ Du)
    acc = U @ Du
    I4 = acc @ G @ acc

    # Prescribed surface Sigma: F(r, theta) = r - r0 - Delta(theta) = 0
    dF = [T(0), T(1), -Delta_th, T(0)]
    S_norm = sum((gi[a][b]*dF[a]*dF[b] for a in (1, 2) for b in (1, 2)), T(0))
    norm_F = S_norm ** 0.5
    n_cov = [dF[a] / norm_F for a in R]
    n_vec = [sum((gi[m][a]*n_cov[a] for a in (1, 2)), T(0)) for m in R]
    flux = [vol * n_vec[m] for m in R]
    div_flux = d(flux[1], 1) + d(flux[2], 2)
    GHY_bare = (div_flux * norm_F).value

    # Induced 3-metric on Sigma
    eb = [
        [T(1), T(0), T(0), T(0)],
        [T(0), Delta_th, T(1), T(0)],
        [T(0), T(0), T(0), T(1)],
    ]
    R3 = range(3)
    gam = [[sum((eb[a][m]*eb[b][n]*g[m][n] for m in R for n in R), T(0)) for b in R3] for a in R3]
    gi3 = _invert_3x3(gam)
    det3 = (gam[0][0]*(gam[1][1]*gam[2][2] - gam[1][2]*gam[2][1])
          - gam[0][1]*(gam[1][0]*gam[2][2] - gam[1][2]*gam[2][0])
          + gam[0][2]*(gam[1][0]*gam[2][1] - gam[1][1]*gam[2][0]))
    sq3 = ((-det3)**0.5).value
    def d3(f, a): return f.derivative(2) if a == 1 else T(0)
    G3 = [[[None]*3 for _ in R3] for _ in R3]
    for m in R3:
        for i in R3:
            for j in range(i, 3):
                val = sum((gi3[m][k]*(d3(gam[k][j], i) + d3(gam[k][i], j) - d3(gam[i][j], k))
                           for k in R3), T(0)) * 0.5
                G3[m][i][j] = G3[m][j][i] = val
    R3_val = 0j
    for i in R3:
        for j in R3:
            rij = T(0)
            for k in R3:
                rij += d3(G3[k][i][j], k) - d3(G3[k][i][k], j)
                for l in R3:
                    rij += G3[k][k][l]*G3[l][i][j] - G3[k][j][l]*G3[l][i][k]
            R3_val += gi3[i][j].value * rij.value
    GHY_sub = GHY_bare - cmath.sqrt(2 * R3_val) * sq3
    V0 = vol.value
    return np.array([V0*np.einsum("ij,ij->", GI, Ric), V0*I1, V0*I2, V0*I3, V0*I4, GHY_bare, GHY_sub], dtype=complex)

def _build_fields(case, e, xi2_val):
    r0, sc, cc = (3., .8, .6) if case == 0 else (4., 5/13, -12/13)
    sn = T(sc); sn.a[0, 1] = cc; sn.a[0, 2] = -sc/2
    cs = T(cc); cs.a[0, 1] = -sc; cs.a[0, 2] = -cc/2
    P2 = (3*cs**2 - 1)/2
    P2p = -3*cs*sn
    P3 = (5*cs**3 - 3*cs)/2
    Q1 = sn; Q3 = 1.5*sn*(5*cs**2 - 1)
    Delta = P2 * (e * xi2_val)
    Delta_th = P2p * (e * xi2_val)
    r = T(r0) + Delta; r.a[1, 0] += 1
    x = r / r0
    if case == 0:
        N = 5/6 + (x-1)/7 + (x-1)**2/11
        L = 4/3 - (x-1)/5 + (x-1)**2/9
        A1 = (x + x**2/3)*(r0/5)
        A3 = (.5 - x/4 + x**2/8)*r0
        chi = (x**2/3 + x/5 - 1/7)*r0
        w1, b1 = 1/3 + x/5, -1/4 + x**2/7
        w3, b3 = 1/5 - x**2/8, 2/7 + x/9
        H0, H2, KR = 1/3 + x/5 + x**2/13, -1/4 + x**2/6 - x/8, 1/5 + x/7 - x**2/10
    else:
        N = .75 - (x-1)/6 + (x-1)**2/8
        L = 1.25 + (x-1)/7 - (x-1)**2/12
        A1 = (-1/3 + x**2/4)*(r0/3)
        A3 = (.25 + x/3 - x**2/9)*r0
        chi = (-1/5 + x**2/4 + x/11)*r0
        w1, b1 = -1/5 + x**2/6, 1/3 - x/8
        w3, b3 = 2/5 + x/7, -1/6 + x**2/9
        H0, H2, KR = -1/5 + x**2/8 + x/9, 1/3 - x/6 + x**2/11, -1/6 + x/5 + x**2/14
    return dict(r=r, x=x, sn=sn, cs=cs, P2=P2, P3=P3, Q1=Q1, Q3=Q3, Delta_th=Delta_th,
                N=N, L=L, A1=A1, A3=A3, chi=chi, w1=w1, b1=b1, w3=w3, b3=b3, H0=H0, H2=H2, KR=KR)

def _apply_tilde(g, u, f, v):
    Cr = f["chi"].derivative(1)*f["P3"]*v**3
    Cth = f["chi"]*f["Q3"]*v**3
    R = range(4)
    JT = [[T(1 if i == j else 0) for j in R] for i in R]
    JT[0][1] = -Cr; JT[0][2] = Cth
    JTi = [[T(1 if i == j else 0) for j in R] for i in R]
    JTi[0][1] = Cr; JTi[0][2] = -Cth
    tmp = [[sum((g[i][k]*JT[k][j] for k in R), T(0)) for j in R] for i in R]
    gt = [[sum((JT[k][i]*tmp[k][j] for k in R), T(0)) for j in R] for i in R]
    ut = [sum((JTi[i][k]*u[k] for k in R), T(0)) for i in R]
    return gt, ut

def evaluate_level1(case, v, e, mode="orig", xi2_val=0.0):
    f = _build_fields(case, e, xi2_val)
    A = f["N"]**2 * (1 + e*f["H0"]*f["P2"])
    L2s = f["L"]**2 * (1 + e*f["H2"]*f["P2"])
    B = f["r"]**2 * (1 + e*f["KR"]*f["P2"])
    C = B * f["sn"]**2
    sh = f["A1"]*f["Q1"]*v + f["A3"]*f["Q3"]*v**3
    z = T(0)
    ur = -(f["w1"]*f["cs"]*v + f["w3"]*f["P3"]*v**3)/f["L"]
    uth = -(f["b1"]*f["Q1"]*v + f["b3"]*f["Q3"]*v**3)/f["r"]
    Sigma = L2s*ur**2 + B*uth**2
    ut = sh*uth + (1 + Sigma)**0.5 / A**0.5
    g = [[-A, z, A*sh, z], [z, L2s, z, z], [A*sh, z, B - A*sh**2, z], [z, z, z, C]]
    u = [ut, ur, uth, z]
    if mode == "tilde":
        g, u = _apply_tilde(g, u, f, v)
    elif mode == "naive":
        Cr = f["chi"].derivative(1)*f["P3"]*v**3
        Cth = f["chi"]*f["Q3"]*v**3
        sh_t = sh - Cth
        g = [[-A, A*Cr, A*sh_t, z],
             [A*Cr, L2s, z, z],
             [A*sh_t, z, B - A*sh_t**2, z],
             [z, z, z, C]]
        u = [ut + Cr*ur - Cth*uth, ur, uth, z]
    elif mode != "orig":
        raise ValueError(mode)
    return _eval_quantities(g, u, f["Delta_th"])

def evaluate_level2(case, v, e, s, mode="orig", xi2_val=0.0, component="all", sector="all"):
    f = _build_fields(case, e, xi2_val)
    if sector not in ("all", "H0", "H2", "KRW"):
        raise ValueError(sector)
    if component not in ("all", "Delta_thth", "eps_r", "eps_rth"):
        raise ValueError(component)
    gH0 = 1 if sector in ("all", "H0") else 0
    gH2 = 1 if sector in ("all", "H2") else 0
    gKR = 1 if sector in ("all", "KRW") else 0
    A = f["N"]**2 * (1 + e*f["H0"]*f["P2"]*gH0)
    L2s = f["L"]**2 * (1 + e*f["H2"]*f["P2"]*gH2)
    B = f["r"]**2 * (1 + e*f["KR"]*f["P2"]*gKR)
    C = B * f["sn"]**2
    sh = f["A1"]*f["Q1"]*v + f["A3"]*f["Q3"]*v**3
    er = f["P3"]*(.25 + f["x"]/9)/3
    erth = f["r"]*f["sn"]*(.2 - f["x"]/11)/3
    dt = f["r"]**2*f["P2"]*(1/3 + f["x"]/7)/4
    if component not in ("all", "eps_r"):
        er = er * 0
    if component not in ("all", "eps_rth"):
        erth = erth * 0
    if component not in ("all", "Delta_thth"):
        dt = dt * 0
    z = T(0)
    g = [[-A, s*er, A*sh, z],
         [s*er, L2s, s*erth, z],
         [A*sh, s*erth, B - A*sh**2 + dt*s, z],
         [z, z, z, C]]
    ur = -(f["w1"]*f["cs"]*v + f["w3"]*f["P3"]*v**3)/f["L"]
    uth = -(f["b1"]*f["Q1"]*v + f["b3"]*f["Q3"]*v**3)/f["r"]
    lin = g[0][1]*ur + g[0][2]*uth
    sp = g[1][1]*ur**2 + g[2][2]*uth**2 + 2*g[1][2]*ur*uth
    ut = (lin + (lin**2 + A*(sp + 1))**0.5)/A
    u = [ut, ur, uth, z]
    if mode == "tilde":
        g, u = _apply_tilde(g, u, f, v)
    elif mode != "orig":
        raise ValueError(mode)
    return _eval_quantities(g, u, f["Delta_th"])

# ---- High-precision mpmath spatial Taylor jet ----
class TM:
    __slots__ = ("a",)
    def __init__(self, a=0):
        if isinstance(a, list):
            self.a = a
        else:
            z = mp.mpc(0)
            self.a = [[mp.mpc(a), z, z], [z, z, z], [z, z, z]]
    def __add__(self, o):
        if isinstance(o, TM):
            return TM([[self.a[p][q] + o.a[p][q] for q in range(3)] for p in range(3)])
        r = [row[:] for row in self.a]; r[0][0] += o; return TM(r)
    __radd__ = __add__
    def __neg__(self):
        return TM([[-self.a[p][q] for q in range(3)] for p in range(3)])
    def __sub__(self, o):
        return self + (-o if isinstance(o, TM) else -TM(o))
    def __rsub__(self, o):
        return TM(o) + (-self)
    def __mul__(self, o):
        if not isinstance(o, TM):
            return TM([[self.a[p][q]*o for q in range(3)] for p in range(3)])
        z = mp.mpc(0)
        out = [[z, z, z], [z, z, z], [z, z, z]]
        a, b = self.a, o.a
        a00, a01, a02 = a[0]
        a10, a11 = a[1][0], a[1][1]
        a20 = a[2][0]
        b00, b01, b02 = b[0]
        b10, b11 = b[1][0], b[1][1]
        b20 = b[2][0]
        out[0][0] = a00*b00
        out[0][1] = a00*b01 + a01*b00
        out[0][2] = a00*b02 + a01*b01 + a02*b00
        out[1][0] = a00*b10 + a10*b00
        out[1][1] = a00*b11 + a01*b10 + a10*b01 + a11*b00
        out[2][0] = a00*b20 + a10*b10 + a20*b00
        return TM(out)
    __rmul__ = __mul__
    def reciprocal(self):
        c = self.a[0][0]
        ic = 1 / c
        d = TM([[self.a[p][q]*ic if (p or q) else mp.mpc(0) for q in range(3)] for p in range(3)])
        d2 = d * d
        return (TM(1) - d + d2) * ic
    def __truediv__(self, o):
        return self * (o.reciprocal() if isinstance(o, TM) else 1 / o)
    def __rtruediv__(self, o):
        return self.reciprocal() * o
    def __pow__(self, n):
        if n == 0.5:
            c = self.a[0][0]
            ic = 1 / c
            d = TM([[self.a[p][q]*ic if (p or q) else mp.mpc(0) for q in range(3)] for p in range(3)])
            d2 = d * d
            return (TM(1) + d * mp.mpf("0.5") - d2 * mp.mpf("0.125")) * mp.sqrt(c)
        out = TM(1)
        for _ in range(n): out = out * self
        return out
    def derivative(self, axis):
        z = mp.mpc(0)
        out = [[z, z, z], [z, z, z], [z, z, z]]
        for p in range(3):
            for q in range(3 - p):
                if axis == 1 and p:
                    out[p - 1][q] = p * self.a[p][q]
                elif axis == 2 and q:
                    out[p][q - 1] = q * self.a[p][q]
        return TM(out)
    @property
    def value(self): return self.a[0][0]

def _eval_level2_mp(case, v, e, s, xi2_frac, component="all", sector="all"):
    R = range(4)
    def Q(a, b): return mp.mpf(a) / mp.mpf(b)
    r0, sc, cc = (mp.mpf(3), Q(4, 5), Q(3, 5)) if case == 0 else (mp.mpf(4), Q(5, 13), Q(-12, 13))
    sn = TM(sc); sn.a[0][1] = mp.mpc(cc); sn.a[0][2] = mp.mpc(-sc / 2)
    cs = TM(cc); cs.a[0][1] = mp.mpc(-sc); cs.a[0][2] = mp.mpc(-cc / 2)
    P2 = (cs**2 * 3 - 1) * Q(1, 2)
    P2p = -(cs * sn) * 3
    P3 = (cs**3 * 5 - cs * 3) * Q(1, 2)
    Q1 = sn; Q3 = sn * (cs**2 * 5 - 1) * Q(3, 2)
    xi2_mp = Q(xi2_frac.numerator, xi2_frac.denominator)
    has_xi = (xi2_frac != 0)
    Delta = P2 * (e * xi2_mp) if has_xi else TM(0)
    Delta_th = P2p * (e * xi2_mp) if has_xi else TM(0)
    r = TM(r0) + Delta; r.a[1][0] += mp.mpc(1)
    x = r / r0
    if case == 0:
        N = Q(5,6) + (x-1)*Q(1,7) + (x-1)**2*Q(1,11)
        L = Q(4,3) - (x-1)*Q(1,5) + (x-1)**2*Q(1,9)
        A1 = (x + x**2*Q(1,3))*(r0*Q(1,5))
        A3 = (Q(1,2) - x*Q(1,4) + x**2*Q(1,8))*r0
        w1, b1 = Q(1,3) + x*Q(1,5), Q(-1,4) + x**2*Q(1,7)
        w3, b3 = Q(1,5) - x**2*Q(1,8), Q(2,7) + x*Q(1,9)
        H0, H2, KR = Q(1,3) + x*Q(1,5) + x**2*Q(1,13), Q(-1,4) + x**2*Q(1,6) - x*Q(1,8), Q(1,5) + x*Q(1,7) - x**2*Q(1,10)
    else:
        N = Q(3,4) - (x-1)*Q(1,6) + (x-1)**2*Q(1,8)
        L = Q(5,4) + (x-1)*Q(1,7) - (x-1)**2*Q(1,12)
        A1 = (Q(-1,3) + x**2*Q(1,4))*(r0*Q(1,3))
        A3 = (Q(1,4) + x*Q(1,3) - x**2*Q(1,9))*r0
        w1, b1 = Q(-1,5) + x**2*Q(1,6), Q(1,3) - x*Q(1,8)
        w3, b3 = Q(2,5) + x*Q(1,7), Q(-1,6) + x**2*Q(1,9)
        H0, H2, KR = Q(-1,5) + x**2*Q(1,8) + x*Q(1,9), Q(1,3) - x*Q(1,6) + x**2*Q(1,11), Q(-1,6) + x*Q(1,5) + x**2*Q(1,14)
    if sector not in ("all", "H0", "H2", "KRW"):
        raise ValueError(sector)
    if component not in ("all", "Delta_thth", "eps_r", "eps_rth"):
        raise ValueError(component)
    gH0 = 1 if sector in ("all", "H0") else 0
    gH2 = 1 if sector in ("all", "H2") else 0
    gKR = 1 if sector in ("all", "KRW") else 0
    A = N**2 * (1 + e*H0*P2*gH0)
    L2s = L**2 * (1 + e*H2*P2*gH2)
    B = r**2 * (1 + e*KR*P2*gKR)
    C = B * sn**2
    sh = A1*Q1*v + A3*Q3*v**3
    er = P3*(Q(1,4) + x*Q(1,9))*Q(1,3)
    erth = r*sn*(Q(1,5) - x*Q(1,11))*Q(1,3)
    dt = r**2*P2*(Q(1,3) + x*Q(1,7))*Q(1,4)
    if component not in ("all", "eps_r"):
        er = er * 0
    if component not in ("all", "eps_rth"):
        erth = erth * 0
    if component not in ("all", "Delta_thth"):
        dt = dt * 0
    z = TM(0)
    g = [[-A, s*er, A*sh, z],
         [s*er, L2s, s*erth, z],
         [A*sh, s*erth, B - A*sh**2 + dt*s, z],
         [z, z, z, C]]
    ur = -(w1*cs*v + w3*P3*v**3)/L
    uth = -(b1*Q1*v + b3*Q3*v**3)/r
    lin = g[0][1]*ur + g[0][2]*uth
    sp = g[1][1]*ur**2 + g[2][2]*uth**2 + g[1][2]*ur*uth*2
    ut = (lin + (lin**2 + A*(sp + 1))**0.5)/A
    u = [ut, ur, uth, z]

    M0 = mp.matrix([[g[i][j].value for j in R] for i in R])
    I0 = M0**-1
    gi = [[TM(I0[i, j]) for j in R] for i in R]
    for _ in range(2):
        err = [[TM(1 if i == j else 0) - sum((g[i][k]*gi[k][j] for k in R), TM(0)) for j in R] for i in R]
        gi = [[gi[i][j] + sum((gi[i][k]*err[k][j] for k in R), TM(0)) for j in R] for i in R]

    def dm(f, a):
        if a == 1:
            return f.derivative(1)
        if a == 2:
            return f.derivative(2) - Delta_th * f.derivative(1) if has_xi else f.derivative(2)
        return TM(0)

    Gam = [[[None]*4 for _ in R] for _ in R]
    for m in R:
        for i in R:
            for j in range(i, 4):
                val = sum((gi[m][k]*(dm(g[k][j], i) + dm(g[k][i], j) - dm(g[i][j], k))
                           for k in R), TM(0)) * Q(1, 2)
                Gam[m][i][j] = Gam[m][j][i] = val
    R4_val = mp.mpc(0)
    for i in R:
        for j in R:
            val = mp.mpc(0)
            for k in R:
                val += dm(Gam[k][i][j], k).value - dm(Gam[k][i][k], j).value
                for l in R:
                    val += Gam[k][k][l].value*Gam[l][i][j].value - Gam[k][j][l].value*Gam[l][i][k].value
            R4_val += gi[i][j].value * val

    det3u = (g[0][0]*(g[1][1]*g[2][2] - g[1][2]*g[2][1])
           - g[0][1]*(g[1][0]*g[2][2] - g[1][2]*g[2][0])
           + g[0][2]*(g[1][0]*g[2][1] - g[1][1]*g[2][0]))
    vol = (-(det3u * g[3][3])) ** 0.5
    V0 = vol.value
    dn = [[(dm(u[m], a) + sum((Gam[m][a][k]*u[k] for k in R), TM(0))).value for m in R] for a in R]
    G0 = [[g[i][j].value for j in R] for i in R]
    GI0 = [[gi[i][j].value for j in R] for i in R]
    U0 = [x.value for x in u]
    Vmat = [[sum(dn[a][c]*G0[b][c] for c in R) for b in R] for a in R]
    N_m = [[sum(GI0[b][d]*Vmat[a][b] for b in R) for d in R] for a in R]
    M_m = [[sum(GI0[a][c]*Vmat[c][d] for c in R) for d in R] for a in R]
    I1 = sum(M_m[a][d]*N_m[a][d] for a in R for d in R)
    I2 = sum(dn[a][a] for a in R)**2
    I3 = sum(dn[a][b]*dn[b][a] for a in R for b in R)
    acc = [sum(U0[a]*dn[a][m] for a in R) for m in R]
    I4 = sum(G0[i][j]*acc[i]*acc[j] for i in R for j in R)

    dF = [TM(0), TM(1), -Delta_th, TM(0)]
    S_norm = sum((gi[a][b]*dF[a]*dF[b] for a in (1, 2) for b in (1, 2)), TM(0))
    norm_F = S_norm ** 0.5
    n_cov = [dF[a] / norm_F for a in R]
    n_vec = [sum((gi[m][a]*n_cov[a] for a in (1, 2)), TM(0)) for m in R]
    flux = [vol * n_vec[m] for m in R]
    div_flux = dm(flux[1], 1) + dm(flux[2], 2)
    GHY_bare = (div_flux * norm_F).value

    eb = [
        [TM(1), TM(0), TM(0), TM(0)],
        [TM(0), Delta_th, TM(1), TM(0)],
        [TM(0), TM(0), TM(0), TM(1)],
    ]
    R3 = range(3)
    gam = [[sum((eb[a][m]*eb[b][n]*g[m][n] for m in R for n in R), TM(0)) for b in R3] for a in R3]
    M3 = mp.matrix([[gam[i][j].value for j in R3] for i in R3])
    I3m = M3**-1
    gi3 = [[TM(I3m[i, j]) for j in R3] for i in R3]
    for _ in range(2):
        err3 = [[TM(1 if i == j else 0) - sum((gam[i][k]*gi3[k][j] for k in R3), TM(0)) for j in R3] for i in R3]
        gi3 = [[gi3[i][j] + sum((gi3[i][k]*err3[k][j] for k in R3), TM(0)) for j in R3] for i in R3]
    det3 = (gam[0][0]*(gam[1][1]*gam[2][2] - gam[1][2]*gam[2][1])
          - gam[0][1]*(gam[1][0]*gam[2][2] - gam[1][2]*gam[2][0])
          + gam[0][2]*(gam[1][0]*gam[2][1] - gam[1][1]*gam[2][0]))
    sq3 = ((-det3)**0.5).value
    def d3m(f, a): return f.derivative(2) if a == 1 else TM(0)
    G3 = [[[None]*3 for _ in R3] for _ in R3]
    for m in R3:
        for i in R3:
            for j in range(i, 3):
                val = sum((gi3[m][k]*(d3m(gam[k][j], i) + d3m(gam[k][i], j) - d3m(gam[i][j], k))
                           for k in R3), TM(0)) * Q(1, 2)
                G3[m][i][j] = G3[m][j][i] = val
    R3_val = mp.mpc(0)
    for i in R3:
        for j in R3:
            rij = mp.mpc(0)
            for k in R3:
                rij += d3m(G3[k][i][j], k).value - d3m(G3[k][i][k], j).value
                for l in R3:
                    rij += G3[k][k][l].value*G3[l][i][j].value - G3[k][j][l].value*G3[l][i][k].value
            R3_val += gi3[i][j].value * rij
    GHY_sub = GHY_bare - mp.sqrt(2 * R3_val) * sq3
    return [V0*R4_val, V0*I1, V0*I2, V0*I3, V0*I4, GHY_bare, GHY_sub]

def _get_l1_exact(rec, k, key_s):
    sec = "bulk" if k in BULK_KEYS else "boundary"
    return rec[sec][k].get(key_s, "0")

def _get_l2_exact(rec, k, key_s, r_ord):
    sec = "bulk" if k in BULK_KEYS else "boundary"
    blk = rec["base_s0"] if r_ord == 0 else rec["variations_s_ge_1"]
    return blk[sec][k].get(key_s, "0")

def run_level1(l1_records, criteria):
    cfg = criteria["settings_spec"]["level1_2d_fft"]
    nv, ne = int(cfg["nv"]), int(cfg["ne"])
    rv, re_ = float(cfg["rv"]), float(cfg["re"])
    tol = float(criteria["numeric_crosscheck_tolerances"]["level1_2d_fft_float64_max_scaled_difference"])
    wv = np.exp(2j * np.pi * np.arange(nv) / nv)
    we = np.exp(2j * np.pi * np.arange(ne) / ne)

    out = {}
    checks = {}
    CAPTURE["ext1"] = {}
    CAPTURE["scale1"] = {}
    for case in (0, 1):
        for xi_label, xi2_val in (("xi0", 0.0), ("xi1_4", 0.25)):
            tag = f"case{case}_{xi_label}_all"
            ref_rec = l1_records[tag]
            out[tag] = {}
            for mode in ("orig", "tilde", "naive"):
                grid = np.zeros((nv, ne, len(KEYS)), dtype=complex)
                for i in range(nv):
                    for j in range(ne):
                        sample = evaluate_level1(case, rv*wv[i], re_*we[j], mode=mode, xi2_val=xi2_val)
                        require_finite(sample, f"level1_{xi_label}_{mode}", "grid", case, f"i={i}, j={j}")
                        grid[i, j] = sample
                coeff = np.fft.fft2(grid, axes=(0, 1)) / (nv * ne)
                require_finite(coeff, f"level1_{xi_label}_{mode}", "Fourier", case)
                worst = {k: 0.0 for k in KEYS}
                scale = {k: 1.0 for k in KEYS}
                for p in range(7):
                    for q in range(3):
                        scaled = coeff[p, q] / ((rv**p) * (re_**q))
                        require_finite(scaled, f"level1_{xi_label}_{mode}", "scaled Fourier", case, f"p={p}, q={q}")
                        key_s = f"v{p}_e{q}"
                        for n, k in enumerate(KEYS):
                            if mode == "naive":
                                ex_f = float(Fraction(_get_l1_exact(ref_rec["original"], k, key_s))
                                             + Fraction(_get_l1_exact(ref_rec["naive_difference"], k, key_s)))
                            else:
                                ex_f = float(Fraction(_get_l1_exact(ref_rec["original"], k, key_s)))
                            require_finite(ex_f, f"level1_{xi_label}_{mode}", "reference coefficient", case, f"{key_s}, {k}")
                            indiv = abs(scaled[n] - ex_f)
                            require_finite(indiv, f"level1_{xi_label}_{mode}", "individual error", case, f"{key_s}, {k}")
                            worst[k] = max(worst[k], float(indiv))
                            scale[k] = max(scale[k], abs(ex_f))
                ext1 = {}
                # Recompute extracted coefficients for per-monomial gates without changing the aggregate path.
                for p in range(7):
                    for q in range(3):
                        scaled = coeff[p, q] / ((rv**p) * (re_**q))
                        key_s = f"v{p}_e{q}"
                        for n, k in enumerate(KEYS):
                            ext1[(k, key_s)] = complex(scaled[n])
                CAPTURE["ext1"][(tag, mode)] = ext1
                CAPTURE["scale1"][(tag, mode)] = dict(scale)
                out[tag][mode] = dict(
                    bulk={k: dict(max_absolute_difference=float(f"{worst[k]:.6g}"),
                                  scale=float(f"{scale[k]:.6g}"),
                                  max_scaled_difference=float(f"{worst[k]/scale[k]:.6g}")) for k in BULK_KEYS},
                    boundary={k: dict(max_absolute_difference=float(f"{worst[k]:.6g}"),
                                      scale=float(f"{scale[k]:.6g}"),
                                      max_scaled_difference=float(f"{worst[k]/scale[k]:.6g}")) for k in BOUNDARY_KEYS},
                )
                for k in KEYS:
                    checks[f"num_l1_{tag}_{mode}_{k}"] = bool(math.isfinite(worst[k]) and worst[k] <= tol * scale[k])
    return dict(settings=cfg, records=out), checks

def _scales_from_records(records):
    out = {}
    for tag, rec in records.items():
        if tag.endswith("_tilde"):
            continue
        out[tag] = {}
        for sec in ("bulk", "boundary"):
            for k, item in rec[sec].items():
                out[tag][k] = item["scale"]
    return out

def _run_l2_float_setting(l2_records, cfg, path_name, modes_for_c0=("orig",), save_raw=False):
    nv, ne, ns = int(cfg["nv"]), int(cfg["ne"]), int(cfg["ns"])
    rv, re_, rs = float(cfg["rv"]), float(cfg["re"]), float(cfg["rs"])
    wv = np.exp(2j * np.pi * np.arange(nv) / nv)
    we = np.exp(2j * np.pi * np.arange(ne) / ne)
    ws = np.exp(2j * np.pi * np.arange(ns) / ns)

    recs = {}
    extracted = {}
    raw_dev = {}
    for case in (0, 1):
        for xi_label, xi2_val in (("xi0", 0.0), ("xi1_4", 0.25)):
            tag = f"case{case}_{xi_label}_all"
            ref_rec = l2_records[tag]
            modes = modes_for_c0 if case == 0 else ("orig",)
            for mode in modes:
                mtag = tag if mode == "orig" else f"{tag}_{mode}"
                grid = np.zeros((nv, ne, ns, len(KEYS)), dtype=complex)
                for i in range(nv):
                    for j in range(ne):
                        for m in range(ns):
                            sample = evaluate_level2(case, rv*wv[i], re_*we[j], rs*ws[m], mode=mode, xi2_val=xi2_val)
                            require_finite(sample, f"{path_name}_{mtag}", "grid", case, f"i={i}, j={j}, m={m}")
                            grid[i, j, m] = sample
                coeff = np.fft.fftn(grid, axes=(0, 1, 2)) / (nv * ne * ns)
                require_finite(coeff, f"{path_name}_{mtag}", "Fourier", case)
                worst = {k: 0.0 for k in KEYS}
                scale = {k: 1.0 for k in KEYS}
                ext_map = {}
                raw_map = {k: {} for k in KEYS} if (save_raw and mode == "orig") else None
                for p in range(7):
                    for q in range(3):
                        for r_ord in range(3):
                            scaled = coeff[p, q, r_ord] / ((rv**p) * (re_**q) * (rs**r_ord))
                            require_finite(scaled, f"{path_name}_{mtag}", "scaled Fourier", case, f"p={p}, q={q}, r={r_ord}")
                            key_s = f"v{p}_e{q}_s{r_ord}"
                            for n, k in enumerate(KEYS):
                                ex_f = float(Fraction(_get_l2_exact(ref_rec, k, key_s, r_ord)))
                                require_finite(ex_f, f"{path_name}_{mtag}", "reference coefficient", case, f"{key_s}, {k}")
                                indiv = abs(scaled[n] - ex_f)
                                require_finite(indiv, f"{path_name}_{mtag}", "individual error", case, f"{key_s}, {k}")
                                worst[k] = max(worst[k], float(indiv))
                                scale[k] = max(scale[k], abs(ex_f))
                                ext_map[(k, key_s)] = complex(scaled[n])
                                if raw_map is not None and q == 2 and r_ord >= 1:
                                    raw_map[k][key_s] = dict(
                                        abs_err=float(f"{float(indiv):.6g}"),
                                        scaled_err=float(f"{float(indiv)/max(abs(ex_f), 1.0):.6g}"),
                                    )
                recs[mtag] = dict(
                    bulk={k: dict(max_absolute_difference=float(f"{worst[k]:.6g}"),
                                  scale=float(f"{scale[k]:.6g}"),
                                  max_scaled_difference=float(f"{worst[k]/scale[k]:.6g}")) for k in BULK_KEYS},
                    boundary={k: dict(max_absolute_difference=float(f"{worst[k]:.6g}"),
                                      scale=float(f"{scale[k]:.6g}"),
                                      max_scaled_difference=float(f"{worst[k]/scale[k]:.6g}")) for k in BOUNDARY_KEYS},
                )
                if mode == "orig":
                    extracted[tag] = ext_map
                    if raw_map is not None:
                        raw_dev[tag] = dict(
                            bulk={k: raw_map[k] for k in BULK_KEYS},
                            boundary={k: raw_map[k] for k in BOUNDARY_KEYS},
                        )
    out = dict(settings=cfg, records=recs)
    if save_raw:
        out["raw_deviations_e2_s_ge_1"] = raw_dev
    return out, extracted

def _mp_worker(args):
    case, xi_label, xi2_frac, dps, cfg, ref_rec = args
    nv, ne, ns = int(cfg["nv"]), int(cfg["ne"]), int(cfg["ns"])
    with mp.workdps(dps):
        rv = mp.mpf(str(cfg["rv"]))
        re_ = mp.mpf(str(cfg["re"]))
        rs = mp.mpf(str(cfg["rs"]))
        path_name = f"level2_mpmath{dps}_{xi_label}"
        wv = [mp.exp(2j * mp.pi * i / nv) for i in range(nv)]
        we = [mp.exp(2j * mp.pi * j / ne) for j in range(ne)]
        ws = [mp.exp(2j * mp.pi * m / ns) for m in range(ns)]
        grid = [[[None]*ns for _ in range(ne)] for _ in range(nv)]
        for i in range(nv):
            for j in range(ne):
                for m in range(ns):
                    sample = _eval_level2_mp(case, rv*wv[i], re_*we[j], rs*ws[m], xi2_frac)
                    require_finite_mp(sample, path_name, "grid", case, f"i={i}, j={j}, m={m}")
                    grid[i][j][m] = sample
        norm = mp.mpf(nv * ne * ns)
        worst = {k: mp.mpf(0) for k in KEYS}
        scale = {k: mp.mpf(1) for k in KEYS}
        extracted_mp = {}
        for p in range(7):
            pv = [mp.exp(-2j * mp.pi * p * i / nv) for i in range(nv)]
            for q in range(3):
                pe = [mp.exp(-2j * mp.pi * q * j / ne) for j in range(ne)]
                for r_ord in range(3):
                    ps = [mp.exp(-2j * mp.pi * r_ord * m / ns) for m in range(ns)]
                    sums = [mp.mpc(0)] * len(KEYS)
                    for i in range(nv):
                        for j in range(ne):
                            wve = pv[i] * pe[j]
                            for m in range(ns):
                                w = wve * ps[m]
                                g_ijm = grid[i][j][m]
                                for n in range(len(KEYS)):
                                    sums[n] += g_ijm[n] * w
                    denom = norm * (rv**p) * (re_**q) * (rs**r_ord)
                    vals = [s_n / denom for s_n in sums]
                    require_finite_mp(vals, path_name, "scaled Fourier", case, f"p={p}, q={q}, r={r_ord}")
                    key_s = f"v{p}_e{q}_s{r_ord}"
                    for n, k in enumerate(KEYS):
                        fr = Fraction(_get_l2_exact(ref_rec, k, key_s, r_ord))
                        ex = mp.mpf(fr.numerator) / mp.mpf(fr.denominator)
                        require_finite_mp(ex, path_name, "reference coefficient", case, f"{key_s}, {k}")
                        indiv = abs(vals[n] - ex)
                        require_finite_mp(indiv, path_name, "individual error", case, f"{key_s}, {k}")
                        if indiv > worst[k]:
                            worst[k] = indiv
                        if abs(ex) > scale[k]:
                            scale[k] = abs(ex)
                        # Retain the mpmath coefficient itself (no decimal or binary64 rounding).
                        extracted_mp[(k, key_s)] = vals[n]
        rec = dict(
            bulk={k: dict(max_absolute_difference=float(f"{float(worst[k]):.6g}"),
                          scale=float(f"{float(scale[k]):.6g}"),
                          max_scaled_difference=float(f"{float(worst[k]/scale[k]):.6g}")) for k in BULK_KEYS},
            boundary={k: dict(max_absolute_difference=float(f"{float(worst[k]):.6g}"),
                              scale=float(f"{float(scale[k]):.6g}"),
                              max_scaled_difference=float(f"{float(worst[k]/scale[k]):.6g}")) for k in BOUNDARY_KEYS},
        )
        return (xi_label, dps, rec, extracted_mp, dict(scale))

def run_level2(l2_records, criteria, include_stability=True):
    spec = criteria["settings_spec"]
    tols = criteria["numeric_crosscheck_tolerances"]
    checks = {}

    recA, extA = _run_l2_float_setting(
        l2_records, spec["level2_A_baseline"], "level2_A",
        modes_for_c0=("orig", "tilde"), save_raw=True,
    )
    CAPTURE["extA"] = extA
    CAPTURE["scale_float"] = {"float64_A": _scales_from_records(recA["records"])}
    tolA = float(tols["level2_float64_A_baseline_max_scaled_difference"])
    for mtag, r in recA["records"].items():
        for sec, ks in (("bulk", BULK_KEYS), ("boundary", BOUNDARY_KEYS)):
            for k in ks:
                v = r[sec][k]["max_scaled_difference"]
                checks[f"num_l2_A_{mtag}_{k}"] = bool(math.isfinite(v) and v <= tolA)

    if not include_stability:
        return dict(settings_results=dict(A_baseline=recA)), checks

    recB, extB = _run_l2_float_setting(l2_records, spec["level2_B_higher_samples"], "level2_B")
    CAPTURE["extB"] = extB
    tolB = float(tols["level2_float64_B_higher_samples_max_scaled_difference"])
    for mtag, r in recB["records"].items():
        for sec, ks in (("bulk", BULK_KEYS), ("boundary", BOUNDARY_KEYS)):
            for k in ks:
                v = r[sec][k]["max_scaled_difference"]
                checks[f"num_l2_B_{mtag}_{k}"] = bool(math.isfinite(v) and v <= tolB)

    recC, extC = _run_l2_float_setting(l2_records, spec["level2_C_shifted_radii"], "level2_C")
    CAPTURE["extC"] = extC
    CAPTURE["scale_float"]["float64_B"] = _scales_from_records(recB["records"])
    CAPTURE["scale_float"]["float64_C"] = _scales_from_records(recC["records"])
    tolC = float(tols["level2_float64_C_shifted_radii_max_scaled_difference"])
    for mtag, r in recC["records"].items():
        for sec, ks in (("bulk", BULK_KEYS), ("boundary", BOUNDARY_KEYS)):
            for k in ks:
                v = r[sec][k]["max_scaled_difference"]
                checks[f"num_l2_C_{mtag}_{k}"] = bool(math.isfinite(v) and v <= tolC)

    # High-precision mpmath isolated precision sweep (wp=30, 40, 60) on case0 for both xi0 and xi1_4
    cfgD = spec["level2_D_mpmath"]
    jobs = []
    for xi_label, xi2_frac in (("xi0", Fraction(0)), ("xi1_4", Fraction(1, 4))):
        ref_rec = l2_records[f"case0_{xi_label}_all"]
        for dps in cfgD["dps_list"]:
            jobs.append((0, xi_label, xi2_frac, int(dps), cfgD, ref_rec))
    with Pool(processes=min(6, len(jobs))) as pool:
        mp_results = pool.map(_mp_worker, jobs)

    recD = {f"wp{dps}": dict(settings=dict(cfgD, dps=dps), records={}) for dps in cfgD["dps_list"]}
    extD = {}
    scaleD = {}
    CAPTURE["extD"] = extD
    CAPTURE["scaleD"] = scaleD
    for xi_label, dps, rec, emp, sc_emp in mp_results:
        scaleD[(xi_label, dps)] = sc_emp
        tag = f"case0_{xi_label}_all"
        recD[f"wp{dps}"]["records"][tag] = rec
        extD[(xi_label, dps)] = emp
        tolD = float(tols[f"level2_mpmath_wp{dps}_max_scaled_difference"])
        for sec, ks in (("bulk", BULK_KEYS), ("boundary", BOUNDARY_KEYS)):
            for k in ks:
                v = rec[sec][k]["max_scaled_difference"]
                checks[f"num_l2_D_wp{dps}_{tag}_{k}"] = bool(math.isfinite(v) and v <= tolD)

    # Inter-setting stability sweeps
    stab_cfg = criteria["stability_between_settings"]
    stability = {}

    for label, other_ext, tol_key in (
        ("A_vs_B_sample_sweep", extB, "float64_A_vs_B_sample_sweep_max_scaled_difference"),
        ("A_vs_C_radius_sweep", extC, "float64_A_vs_C_radius_sweep_max_scaled_difference"),
    ):
        tol_s = float(stab_cfg[tol_key])
        srec = {}
        for tag, mapA in extA.items():
            worst_s = {k: 0.0 for k in KEYS}
            for (k, key_s), vA in mapA.items():
                diff_v = abs(vA - other_ext[tag][(k, key_s)])
                require_finite(diff_v, f"stability_{label}", "inter-setting diff", tag, f"{key_s}, {k}")
                worst_s[k] = max(worst_s[k], float(diff_v))
            sc_map = {k: recA["records"][tag]["bulk" if k in BULK_KEYS else "boundary"][k]["scale"] for k in KEYS}
            srec[tag] = dict(
                bulk={k: dict(max_absolute_difference=float(f"{worst_s[k]:.6g}"),
                              max_scaled_difference=float(f"{worst_s[k]/sc_map[k]:.6g}")) for k in BULK_KEYS},
                boundary={k: dict(max_absolute_difference=float(f"{worst_s[k]:.6g}"),
                                  max_scaled_difference=float(f"{worst_s[k]/sc_map[k]:.6g}")) for k in BOUNDARY_KEYS},
            )
            for k in KEYS:
                checks[f"stability_{label}_{tag}_{k}"] = bool(math.isfinite(worst_s[k]) and worst_s[k] <= tol_s * sc_map[k])
        stability[label] = srec

    # A vs mpmath40 (case0, xi0 and xi1_4)
    tol_AD = float(stab_cfg["float64_A_vs_mpmath40_max_scaled_difference"])
    srec_AD = {}
    for xi_label in ("xi0", "xi1_4"):
        tag = f"case0_{xi_label}_all"
        worst_s = {k: 0.0 for k in KEYS}
        emp40 = extD[(xi_label, 40)]
        for (k, key_s), vA in extA[tag].items():
            require_finite(vA, "stability_A_vs_mpmath40", "inter-setting float64 value", tag, f"{key_s}, {k}")
            with mp.workdps(60):
                dv_mp = abs(mp.mpc(mp.mpf(vA.real), mp.mpf(vA.imag)) - emp40[(k, key_s)])
                require_finite_mp(dv_mp, "stability_A_vs_mpmath40", "inter-setting diff", tag, f"{key_s}, {k}")
                diff_v = float(dv_mp)
            require_finite(diff_v, "stability_A_vs_mpmath40", "inter-setting diff", tag, f"{key_s}, {k}")
            worst_s[k] = max(worst_s[k], diff_v)
        sc_map = {k: recA["records"][tag]["bulk" if k in BULK_KEYS else "boundary"][k]["scale"] for k in KEYS}
        srec_AD[tag] = dict(
            bulk={k: dict(max_absolute_difference=float(f"{worst_s[k]:.6g}"),
                          max_scaled_difference=float(f"{worst_s[k]/sc_map[k]:.6g}")) for k in BULK_KEYS},
            boundary={k: dict(max_absolute_difference=float(f"{worst_s[k]:.6g}"),
                              max_scaled_difference=float(f"{worst_s[k]/sc_map[k]:.6g}")) for k in BOUNDARY_KEYS},
        )
        for k in KEYS:
            checks[f"stability_A_vs_mpmath40_{tag}_{k}"] = bool(math.isfinite(worst_s[k]) and worst_s[k] <= tol_AD * sc_map[k])
    stability["A_vs_mpmath40"] = srec_AD

    # Isolated working-precision sweeps: wp30 vs wp40 and wp40 vs wp60 at identical radii and samples
    for label, d1, d2, tol_key in (
        ("isolated_precision_wp30_vs_wp40", 30, 40, "isolated_precision_wp30_vs_wp40_max_scaled_difference"),
        ("isolated_precision_wp40_vs_wp60", 40, 60, "isolated_precision_wp40_vs_wp60_max_scaled_difference"),
    ):
        prec_rec = {}
        # Use the highest precision of the whole precision sweep plus 10 guard digits.
        cmp_dps = max([d1, d2] + [int(x) for x in cfgD["dps_list"]]) + 10
        with mp.workdps(cmp_dps):
            tol_p = mp.mpf(str(stab_cfg[tol_key]))
            for xi_label in ("xi0", "xi1_4"):
                tag = f"case0_{xi_label}_all"
                worst_p = {k: mp.mpf(0) for k in KEYS}
                m1 = extD[(xi_label, d1)]
                m2 = extD[(xi_label, d2)]
                if set(m1) != set(m2) or not m1:
                    raise ValueError(f"precision comparison coefficient sets differ or are empty: {label}, {tag}")
                for (k, key_s), z1 in m1.items():
                    z2 = m2[(k, key_s)]
                    if not isinstance(z1, mp.mpc) or not isinstance(z2, mp.mpc):
                        raise TypeError("cross-precision comparison requires retained mpmath coefficients")
                    dv = abs(z1 - z2)
                    require_finite_mp(dv, f"stability_{label}", "precision diff", tag, f"{key_s}, {k}")
                    if dv > worst_p[k]:
                        worst_p[k] = dv
                sc_map = scaleD[(xi_label, d2)]
                scaled_p = {k: worst_p[k] / sc_map[k] for k in KEYS}
                require_finite_mp(list(scaled_p.values()), f"stability_{label}", "scaled precision diff", tag)
                def summary(k):
                    return dict(max_absolute_difference=float(f"{float(worst_p[k]):.6g}"),
                                max_scaled_difference=float(f"{float(scaled_p[k]):.6g}"))
                prec_rec[tag] = dict(
                    bulk={k: summary(k) for k in BULK_KEYS},
                    boundary={k: summary(k) for k in BOUNDARY_KEYS},
                )
                for k in KEYS:
                    checks[f"stability_{label}_{tag}_{k}"] = bool(
                        mp.isfinite(worst_p[k]) and mp.isfinite(scaled_p[k])
                        and worst_p[k] <= tol_p * sc_map[k] and scaled_p[k] <= tol_p)
        stability[label] = prec_rec

    return dict(
        method="Multi-setting complex-circle Fourier extraction through O(v^6, eps2^2, s^2) for both xi2=0 and xi2=1/4: float64 baseline A, higher sample count B, shifted radii C, and isolated mpmath precision sweep (wp=30/40/60) D. Bulk and boundary reported separately; raw deviations preserved; finiteness enforced before every maximum. Cross-precision differences use retained mpmath coefficients at 70 decimal digits; only summaries are converted to float.",
        settings_results=dict(
            A_baseline=recA,
            B_higher_samples=recB,
            C_shifted_radii=recC,
            D_mpmath=recD,
        ),
        inter_setting_stability=stability,
    ), checks
