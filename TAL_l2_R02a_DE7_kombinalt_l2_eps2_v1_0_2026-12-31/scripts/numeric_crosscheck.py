#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Separate floating-point and 40-digit mpmath crosschecks (Newton inversion + complex-circle FFT/DFT)
for both KA-2 levels, with multi-setting stability and finiteness enforced before every maximum."""
from __future__ import annotations
import cmath
import itertools
import math
from fractions import Fraction
from multiprocessing import Pool
import mpmath as mp
import numpy as np

KEYS = ("EH", "I1", "I2", "I3", "I4", "GHY", "GHY_ref_kov_diag")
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
        d2 = _mul(d, d); d3 = _mul(d2, d); d4 = _mul(d3, d)
        return T((E00 - d + d2 - d3 + d4) / c)
    def __truediv__(self, o):
        return self * (o.reciprocal() if isinstance(o, T) else 1 / o)
    def __rtruediv__(self, o): return self.reciprocal() * o
    def __pow__(self, n):
        if n == 0.5:
            c = self.a[0, 0]
            d = self.a / c; d[0, 0] = 0
            d2 = _mul(d, d); d3 = _mul(d2, d); d4 = _mul(d3, d)
            return T(cmath.sqrt(c) * (E00 + d/2 - d2/8 + d3/16 - 5*d4/128))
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

def _d(f, a):
    return f.derivative(a) if a in (1, 2) else T(0)

def _invert_4x4(g):
    R = range(4)
    num = np.array([[g[i][j].value for j in R] for i in R])
    invnum = np.linalg.inv(num)
    gi = [[T(invnum[i, j]) for j in R] for i in R]
    for _ in range(3):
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
    for _ in range(3):
        err = [[T(1 if i == j else 0) - sum((gam[i][k] * gi3[k][j] for k in R3), T(0))
                for j in R3] for i in R3]
        gi3 = [[gi3[i][j] + sum((gi3[i][k] * err[k][j] for k in R3), T(0))
                for j in R3] for i in R3]
    return gi3

def _eval_quantities(g, u):
    R = range(4)
    gi = _invert_4x4(g)
    Gam = [[[None]*4 for _ in R] for _ in R]
    for m in R:
        for i in R:
            for j in R:
                Gam[m][i][j] = sum((gi[m][k]*(_d(g[k][j], i) + _d(g[k][i], j) - _d(g[i][j], k))
                                    for k in R), T(0)) * 0.5
    Ric = np.zeros((4, 4), dtype=complex)
    for i in R:
        for j in R:
            val = T(0)
            for k in R:
                val += _d(Gam[k][i][j], k) - _d(Gam[k][i][k], j)
                for l in R:
                    val += Gam[k][k][l]*Gam[l][i][j] - Gam[k][j][l]*Gam[l][i][k]
            Ric[i, j] = val.value

    det = T(0)
    for perm in itertools.permutations(R):
        inv_cnt = sum(perm[i] > perm[j] for i in R for j in range(i + 1, 4))
        term = T(-1 if inv_cnt % 2 else 1)
        for i in R:
            term *= g[i][perm[i]]
        det += term
    vol = (-det) ** 0.5
    dn = [[_d(u[m], a) + sum((Gam[m][a][k]*u[k] for k in R), T(0)) for m in R] for a in R]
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

    n_vec = [gi[m][1] / gi[1][1]**0.5 for m in R]
    flux = [vol * n_vec[m] for m in R]
    K_flux = sum((_d(flux[m], m) for m in (1, 2)), T(0))
    GHY_bare = (K_flux * gi[1][1]**0.5).value

    idx3 = (0, 2, 3)
    gam = [[g[i][j] for j in idx3] for i in idx3]
    gi3 = _invert_3x3(gam)
    det3 = (gam[0][0]*(gam[1][1]*gam[2][2] - gam[1][2]*gam[2][1])
          - gam[0][1]*(gam[1][0]*gam[2][2] - gam[1][2]*gam[2][0])
          + gam[0][2]*(gam[1][0]*gam[2][1] - gam[1][1]*gam[2][0]))
    sq3 = ((-det3)**0.5).value
    def d3(f, a): return f.derivative(2) if a == 1 else T(0)
    R3 = range(3)
    G3 = [[[None]*3 for _ in R3] for _ in R3]
    for m in R3:
        for i in R3:
            for j in R3:
                G3[m][i][j] = sum((gi3[m][k]*(d3(gam[k][j], i) + d3(gam[k][i], j) - d3(gam[i][j], k))
                                   for k in R3), T(0)) * 0.5
    R3_val = 0j
    for i in R3:
        for j in R3:
            rij = T(0)
            for k in R3:
                rij += d3(G3[k][i][j], k) - d3(G3[k][i][k], j)
                for l in R3:
                    rij += G3[k][k][l]*G3[l][i][j] - G3[k][j][l]*G3[l][i][k]
            R3_val += gi3[i][j].value * rij.value
    K0_diag = cmath.sqrt(2 * R3_val)
    GHY_sub = GHY_bare - K0_diag * sq3

    V0 = vol.value
    return np.array([V0*np.einsum("ij,ij->", GI, Ric), V0*I1, V0*I2, V0*I3, V0*I4, GHY_bare, GHY_sub], dtype=complex)

def _build_fields(case):
    r0, sc, cc = (3., .8, .6) if case == 0 else (4., 5/13, -12/13)
    r = T(r0); r.a[1, 0] = 1
    sn = T(sc); sn.a[0, 1] = cc; sn.a[0, 2] = -sc/2
    cs = T(cc); cs.a[0, 1] = -sc; cs.a[0, 2] = -cc/2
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
    P2 = (3*cs**2 - 1)/2
    P3 = (5*cs**3 - 3*cs)/2
    Q1 = sn; Q3 = 1.5*sn*(5*cs**2 - 1)
    return dict(r=r, x=x, sn=sn, cs=cs, P2=P2, P3=P3, Q1=Q1, Q3=Q3,
                N=N, L=L, A1=A1, A3=A3, chi=chi, w1=w1, b1=b1, w3=w3, b3=b3, H0=H0, H2=H2, KR=KR)

def evaluate_level1(case, v, e, mode="orig"):
    f = _build_fields(case)
    A = f["N"]**2 * (1 + e*f["H0"]*f["P2"])
    L2s = f["L"]**2 * (1 + e*f["H2"]*f["P2"])
    B = f["r"]**2 * (1 + e*f["KR"]*f["P2"])
    C = B * f["sn"]**2
    sh = f["A1"]*f["Q1"]*v + f["A3"]*f["Q3"]*v**3
    Cr = f["chi"].derivative(1)*f["P3"]*v**3
    Cth = f["chi"]*f["Q3"]*v**3
    z = T(0)
    ur = -(f["w1"]*f["cs"]*v + f["w3"]*f["P3"]*v**3)/f["L"]
    uth = -(f["b1"]*f["Q1"]*v + f["b3"]*f["Q3"]*v**3)/f["r"]
    Sigma = L2s*ur**2 + B*uth**2
    ut = sh*uth + (1 + Sigma)**0.5 / A**0.5
    if mode == "orig":
        g = [[-A, z, A*sh, z], [z, L2s, z, z], [A*sh, z, B - A*sh**2, z], [z, z, z, C]]
        u = [ut, ur, uth, z]
    elif mode == "tilde":
        sh_t = sh - Cth
        g = [[-A, A*Cr, A*sh_t, z],
             [A*Cr, L2s - A*Cr**2, -A*sh_t*Cr, z],
             [A*sh_t, -A*sh_t*Cr, B - A*sh_t**2, z],
             [z, z, z, C]]
        u = [ut + Cr*ur - Cth*uth, ur, uth, z]
    elif mode == "naive":
        sh_t = sh - Cth
        g = [[-A, A*Cr, A*sh_t, z],
             [A*Cr, L2s, z, z],
             [A*sh_t, z, B - A*sh_t**2, z],
             [z, z, z, C]]
        u = [ut + Cr*ur - Cth*uth, ur, uth, z]
    else:
        raise ValueError(mode)
    return _eval_quantities(g, u)

def evaluate_level2(case, v, e, s):
    f = _build_fields(case)
    A = f["N"]**2 * (1 + e*f["H0"]*f["P2"])
    L2s = f["L"]**2 * (1 + e*f["H2"]*f["P2"])
    B = f["r"]**2 * (1 + e*f["KR"]*f["P2"])
    C = B * f["sn"]**2
    sh = f["A1"]*f["Q1"]*v + f["A3"]*f["Q3"]*v**3
    er = f["P3"]*(.25 + f["x"]/9)/3
    erth = f["r"]*f["sn"]*(.2 - f["x"]/11)/3
    dt = f["r"]**2*f["P2"]*(1/3 + f["x"]/7)/4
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
    return _eval_quantities(g, u)

# ---- 40-digit mpmath spatial Taylor jet for Setting D (high-precision stability) ----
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
        for p in range(3):
            for q in range(3 - p):
                s = z
                for i in range(p + 1):
                    for j in range(q + 1):
                        s += self.a[i][j] * o.a[p - i][q - j]
                out[p][q] = s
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

def _eval_level2_mp(case, v, e, s):
    R = range(4)
    def Q(a, b): return mp.mpf(a) / mp.mpf(b)
    r0, sc, cc = (mp.mpf(3), Q(4, 5), Q(3, 5)) if case == 0 else (mp.mpf(4), Q(5, 13), Q(-12, 13))
    r = TM(r0); r.a[1][0] = mp.mpc(1)
    sn = TM(sc); sn.a[0][1] = mp.mpc(cc); sn.a[0][2] = mp.mpc(-sc / 2)
    cs = TM(cc); cs.a[0][1] = mp.mpc(-sc); cs.a[0][2] = mp.mpc(-cc / 2)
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
    P2 = (cs**2 * 3 - 1) * Q(1, 2)
    P3 = (cs**3 * 5 - cs * 3) * Q(1, 2)
    Q1 = sn; Q3 = sn * (cs**2 * 5 - 1) * Q(3, 2)
    A = N**2 * (1 + e*H0*P2)
    L2s = L**2 * (1 + e*H2*P2)
    B = r**2 * (1 + e*KR*P2)
    C = B * sn**2
    sh = A1*Q1*v + A3*Q3*v**3
    er = P3*(Q(1,4) + x*Q(1,9))*Q(1,3)
    erth = r*sn*(Q(1,5) - x*Q(1,11))*Q(1,3)
    dt = r**2*P2*(Q(1,3) + x*Q(1,7))*Q(1,4)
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

    # Newton inversion of 4x4 spatial jet (2 iterations suffice for degree <= 2!)
    M0 = mp.matrix([[g[i][j].value for j in R] for i in R])
    I0 = M0**-1
    gi = [[TM(I0[i, j]) for j in R] for i in R]
    for _ in range(2):
        err = [[TM(1 if i == j else 0) - sum((g[i][k]*gi[k][j] for k in R), TM(0)) for j in R] for i in R]
        gi = [[gi[i][j] + sum((gi[i][k]*err[k][j] for k in R), TM(0)) for j in R] for i in R]

    def dm(f, a): return f.derivative(a) if a in (1, 2) else TM(0)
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
    # Block-diagonal determinant: g[3][3] * det(3x3 upper-left)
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
    I1 = sum(GI0[a][c]*GI0[b][d]*Vmat[a][b]*Vmat[c][d] for a in R for b in R for c in R for d in R)
    I2 = sum(dn[a][a] for a in R)**2
    I3 = sum(dn[a][b]*dn[b][a] for a in R for b in R)
    acc = [sum(U0[a]*dn[a][m] for a in R) for m in R]
    I4 = sum(G0[i][j]*acc[i]*acc[j] for i in R for j in R)

    n_vec = [gi[m][1] / gi[1][1]**0.5 for m in R]
    flux = [vol * n_vec[m] for m in R]
    K_flux = dm(flux[1], 1) + dm(flux[2], 2)
    GHY_bare = (K_flux * gi[1][1]**0.5).value

    idx3 = (0, 2, 3)
    gam = [[g[i][j] for j in idx3] for i in idx3]
    R3 = range(3)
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

def _mp_case_worker(args):
    case, cfg, base_case, diff_case = args
    dps = int(cfg["dps"])
    nv, ne, ns = int(cfg["nv"]), int(cfg["ne"]), int(cfg["ns"])
    with mp.workdps(dps):
        rv, re_, rs = mp.mpf(str(cfg["rv"])), mp.mpf(str(cfg["re"])), mp.mpf(str(cfg["rs"]))
        path_name = "level2_mpmath40_D"
        wv = [mp.exp(2j * mp.pi * i / nv) for i in range(nv)]
        we = [mp.exp(2j * mp.pi * j / ne) for j in range(ne)]
        ws = [mp.exp(2j * mp.pi * m / ns) for m in range(ns)]
        grid = [[[None]*ns for _ in range(ne)] for _ in range(nv)]
        for i in range(nv):
            for j in range(ne):
                for m in range(ns):
                    sample = _eval_level2_mp(case, rv*wv[i], re_*we[j], rs*ws[m])
                    require_finite_mp(sample, path_name, "grid", case, f"i={i}, j={j}, m={m}")
                    grid[i][j][m] = sample
        # Direct 3D DFT for p in 0..6, q in 0..1, r_ord in 0..2
        norm = mp.mpf(nv * ne * ns)
        worst = {k: mp.mpf(0) for k in KEYS}
        scale = {k: mp.mpf(1) for k in KEYS}
        extracted = {}
        for p in range(7):
            # Precompute v-phase
            pv = [mp.exp(-2j * mp.pi * p * i / nv) for i in range(nv)]
            for q in range(2):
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
                    for n, k in enumerate(KEYS):
                        key_s = f"v{p}_e{q}_s{r_ord}"
                        ex_s = base_case[k].get(key_s, "0") if r_ord == 0 else diff_case[k].get(key_s, "0")
                        fr = Fraction(ex_s)
                        ex = mp.mpf(fr.numerator) / mp.mpf(fr.denominator)
                        require_finite_mp(ex, path_name, "reference coefficient", case, f"{key_s}, {k}")
                        indiv = abs(vals[n] - ex)
                        require_finite_mp(indiv, path_name, "individual error", case, f"{key_s}, {k}")
                        if indiv > worst[k]:
                            worst[k] = indiv
                        if abs(ex) > scale[k]:
                            scale[k] = abs(ex)
                        extracted[(k, key_s)] = complex(float(mp.re(vals[n])), float(mp.im(vals[n])))
        rec = {
            k: dict(
                max_absolute_difference=float(f"{float(worst[k]):.6g}"),
                scale=float(f"{float(scale[k]):.6g}"),
                max_scaled_difference=float(f"{float(worst[k] / scale[k]):.6g}"),
            ) for k in KEYS}
        return case, rec, extracted

def run_level1(level1_records, criteria):
    cfg = criteria["numeric_crosscheck_settings"]["level1_float64_baseline"]
    tol = float(cfg["max_scaled_deviation"])
    nv, ne = int(cfg["nv"]), int(cfg["ne"])
    rv, re_ = float(cfg["rv"]), float(cfg["re"])
    records = {}
    checks = {}
    for case in (0, 1):
        records[f"case{case}"] = {}
        ref_orig = level1_records[f"case{case}_all"]["original"]
        ref_naive_diff = level1_records[f"case{case}_all"]["naive_difference"]
        for mode in ("orig", "tilde", "naive"):
            path_name = f"level1_{mode}"
            grid = np.zeros((nv, ne, len(KEYS)), dtype=complex)
            for i in range(nv):
                v = rv * cmath.exp(2j * math.pi * i / nv)
                for j in range(ne):
                    e = re_ * cmath.exp(2j * math.pi * j / ne)
                    sample = evaluate_level1(case, v, e, mode=mode)
                    require_finite(sample, path_name, "grid", case, f"i={i}, j={j}")
                    grid[i, j] = sample
            require_finite(grid, path_name, "grid", case)
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                co = np.fft.fft2(grid, axes=(0, 1)) / (nv * ne)
            require_finite(co, path_name, "Fourier", case)
            worst = {k: 0. for k in KEYS}
            scale = {k: 1. for k in KEYS}
            for p in range(7):
                for q in range(3):
                    where = f"p={p}, q={q}"
                    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                        vals = co[p, q] / (rv**p * re_**q)
                    require_finite(vals, path_name, "scaled Fourier", case, where)
                    for n, k in enumerate(KEYS):
                        detail = f"{where}, {k}"
                        base_s = ref_orig[k].get(f"v{p}_e{q}", "0")
                        expected_frac = (Fraction(base_s) + Fraction(ref_naive_diff[k].get(f"v{p}_e{q}", "0"))
                                         if mode == "naive" else Fraction(base_s))
                        try:
                            ex = float(expected_frac)
                        except OverflowError as exc:
                            raise NonFiniteCrosscheckError(path_name, "reference coefficient", case, detail) from exc
                        require_finite(ex, path_name, "reference coefficient", case, detail)
                        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                            diff_val = vals[n] - ex
                            require_finite(diff_val, path_name, "individual error", case, detail)
                            indiv = float(abs(diff_val))
                        require_finite(indiv, path_name, "individual error", case, detail)
                        worst[k] = max(worst[k], indiv)
                        scale[k] = max(scale[k], abs(ex))
            records[f"case{case}"][mode] = {
                k: dict(
                    max_absolute_difference=float(f"{worst[k]:.6g}"),
                    scale=float(f"{scale[k]:.6g}"),
                    max_scaled_difference=float(f"{worst[k]/scale[k]:.6g}"),
                ) for k in KEYS}
            for k in KEYS:
                checks[f"num_l1_case{case}_{mode}_{k}"] = bool(
                    math.isfinite(worst[k]) and worst[k] <= tol * scale[k])
    return dict(
        settings=cfg,
        method="Separate floating-point local Taylor calculation; Newton metric inversion; 2D Fourier extraction. Finiteness enforced before every maximum.",
        records=records,
    ), checks

def _run_level2_float_setting(level2_data, setting_name, cfg):
    tol = float(cfg["max_scaled_deviation"])
    nv, ne, ns = int(cfg["nv"]), int(cfg["ne"]), int(cfg["ns"])
    rv, re_, rs = float(cfg["rv"]), float(cfg["re"]), float(cfg["rs"])
    records = {}
    checks = {}
    extracted = {}
    for case in (0, 1):
        grid = np.zeros((nv, ne, ns, len(KEYS)), dtype=complex)
        for i in range(nv):
            v = rv * cmath.exp(2j * math.pi * i / nv)
            for j in range(ne):
                e = re_ * cmath.exp(2j * math.pi * j / ne)
                for m in range(ns):
                    s = rs * cmath.exp(2j * math.pi * m / ns)
                    sample = evaluate_level2(case, v, e, s)
                    require_finite(sample, setting_name, "grid", case, f"i={i}, j={j}, m={m}")
                    grid[i, j, m] = sample
        require_finite(grid, setting_name, "grid", case)
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            co = np.fft.fftn(grid, axes=(0, 1, 2)) / (nv * ne * ns)
        require_finite(co, setting_name, "Fourier", case)
        worst = {k: 0. for k in KEYS}
        scale = {k: 1. for k in KEYS}
        base_case = level2_data["base"][f"case{case}"]
        diff_case = level2_data["differences"][f"case{case}_all"]
        ext_c = {}
        for p in range(7):
            for q in range(2):
                for r_ord in range(3):
                    where = f"p={p}, q={q}, r={r_ord}"
                    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                        vals = co[p, q, r_ord] / (rv**p * re_**q * rs**r_ord)
                    require_finite(vals, setting_name, "scaled Fourier", case, where)
                    for n, k in enumerate(KEYS):
                        detail = f"{where}, {k}"
                        key_s = f"v{p}_e{q}_s{r_ord}"
                        expected_s = base_case[k].get(key_s, "0") if r_ord == 0 else diff_case[k].get(key_s, "0")
                        try:
                            ex = float(Fraction(expected_s))
                        except OverflowError as exc:
                            raise NonFiniteCrosscheckError(setting_name, "reference coefficient", case, detail) from exc
                        require_finite(ex, setting_name, "reference coefficient", case, detail)
                        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                            diff_val = vals[n] - ex
                            require_finite(diff_val, setting_name, "individual error", case, detail)
                            indiv = float(abs(diff_val))
                        require_finite(indiv, setting_name, "individual error", case, detail)
                        worst[k] = max(worst[k], indiv)
                        scale[k] = max(scale[k], abs(ex))
                        ext_c[(k, key_s)] = complex(vals[n])
        extracted[case] = ext_c
        records[f"case{case}"] = {
            k: dict(
                max_absolute_difference=float(f"{worst[k]:.6g}"),
                scale=float(f"{scale[k]:.6g}"),
                max_scaled_difference=float(f"{worst[k]/scale[k]:.6g}"),
            ) for k in KEYS}
        for k in KEYS:
            checks[f"num_{setting_name}_case{case}_{k}"] = bool(
                math.isfinite(worst[k]) and worst[k] <= tol * scale[k])
    return dict(settings=cfg, records=records), checks, extracted

def run_level2(level2_data, criteria, include_stability=True):
    """Run baseline Setting A; optionally run B (higher samples), C (shifted radii), D (40-digit mpmath) and stability checks."""
    settings_map = criteria["numeric_crosscheck_settings"]
    recA, checks, extA = _run_level2_float_setting(level2_data, "level2_float64_A_baseline", settings_map["level2_float64_A_baseline"])
    if not include_stability:
        return recA, checks

    recB, chkB, extB = _run_level2_float_setting(level2_data, "level2_float64_B_higher_samples", settings_map["level2_float64_B_higher_samples"])
    checks.update(chkB)
    recC, chkC, extC = _run_level2_float_setting(level2_data, "level2_float64_C_shifted_radii", settings_map["level2_float64_C_shifted_radii"])
    checks.update(chkC)

    # Setting D: 40-digit mpmath complex-circle DFT (parallel across 2 cases)
    cfgD = settings_map["level2_mpmath40_D_high_precision"]
    tolD = float(cfgD["max_scaled_deviation"])
    mp_tasks = [(c, cfgD, level2_data["base"][f"case{c}"], level2_data["differences"][f"case{c}_all"]) for c in (0, 1)]
    with Pool(processes=2) as pool:
        mp_out = pool.map(_mp_case_worker, mp_tasks)
    recD_cases = {}
    extD = {}
    for c, rec_c, ext_c in mp_out:
        recD_cases[f"case{c}"] = rec_c
        extD[c] = ext_c
        for k in KEYS:
            checks[f"num_level2_mpmath40_D_high_precision_case{c}_{k}"] = bool(
                math.isfinite(rec_c[k]["max_scaled_difference"]) and rec_c[k]["max_scaled_difference"] <= tolD)
    recD = dict(settings=cfgD, records=recD_cases)

    # Inter-setting stability (A vs B, A vs C, A vs D)
    stab_cfg = criteria["stability_between_settings"]
    stability = {}
    for label, other_ext, tol_key in (
        ("A_vs_B", extB, "float64_A_vs_B_max_scaled_difference"),
        ("A_vs_C", extC, "float64_A_vs_C_max_scaled_difference"),
        ("A_vs_D_mpmath40", extD, "float64_A_vs_mpmath40_D_max_scaled_difference"),
    ):
        tol_s = float(stab_cfg[tol_key])
        stab_rec = {}
        for case in (0, 1):
            worst_s = {k: 0. for k in KEYS}
            for (k, key_s), vA in extA[case].items():
                vO = other_ext[case][(k, key_s)]
                diff_v = abs(vA - vO)
                require_finite(diff_v, f"stability_{label}", "inter-setting diff", case, f"{key_s}, {k}")
                worst_s[k] = max(worst_s[k], float(diff_v))
            scales_c = recA["records"][f"case{case}"]
            stab_rec[f"case{case}"] = {
                k: dict(
                    max_absolute_difference=float(f"{worst_s[k]:.6g}"),
                    max_scaled_difference=float(f"{worst_s[k]/scales_c[k]['scale']:.6g}"),
                ) for k in KEYS}
            for k in KEYS:
                checks[f"stability_{label}_case{case}_{k}"] = bool(
                    math.isfinite(worst_s[k]) and worst_s[k] <= tol_s * scales_c[k]["scale"])
        stability[label] = stab_rec

    return dict(
        method="Multi-setting complex-circle Fourier extraction (float64 baseline A, higher sample count B, shifted radii C, and 40-digit mpmath DFT D). Finiteness enforced before every maximum.",
        settings_results=dict(
            A_baseline=recA,
            B_higher_samples=recB,
            C_shifted_radii=recC,
            D_mpmath40=recD,
        ),
        inter_setting_stability=stability,
    ), checks
