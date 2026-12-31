#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Exact rational multivariate jets in (v, eps2, s, dr, dtheta) with configurable truncation."""
from __future__ import annotations
import math
from fractions import Fraction as F

Z5 = (0, 0, 0, 0, 0)

class JetSpace:
    """Truncation specification (max_v, max_e, max_s, spatial) for exact rational jets."""
    __slots__ = ("max_v", "max_e", "max_s", "spatial")
    def __init__(self, max_v=6, max_e=2, max_s=0, spatial=2):
        self.max_v = max_v
        self.max_e = max_e
        self.max_s = max_s
        self.spatial = spatial
    def zero(self):
        return J5(self)
    def const(self, x):
        if isinstance(x, J5):
            if x.sp is not self:
                raise ValueError("Mismatched JetSpace")
            return x
        return J5(self, {Z5: F(x)}) if x else J5(self)
    def var(self, iv=0, ie=0, is_=0, pr=0, qt=0):
        return J5(self, {(iv, ie, is_, pr, qt): F(1)})

class J5:
    __slots__ = ("sp", "d")
    def __init__(self, sp: JetSpace, d=None):
        self.sp = sp
        self.d = {k: v for k, v in (d or {}).items() if v != 0}
    def __bool__(self):
        return bool(self.d)
    def __add__(self, o):
        if not isinstance(o, J5):
            o = self.sp.const(o)
        d = dict(self.d)
        for k, v in o.d.items():
            n = d.get(k, 0) + v
            if n:
                d[k] = n
            elif k in d:
                del d[k]
        out = J5.__new__(J5); out.sp = self.sp; out.d = d
        return out
    __radd__ = __add__
    def __neg__(self):
        out = J5.__new__(J5); out.sp = self.sp; out.d = {k: -v for k, v in self.d.items()}
        return out
    def __sub__(self, o):
        if not isinstance(o, J5):
            o = self.sp.const(o)
        d = dict(self.d)
        for k, v in o.d.items():
            n = d.get(k, 0) - v
            if n:
                d[k] = n
            elif k in d:
                del d[k]
        out = J5.__new__(J5); out.sp = self.sp; out.d = d
        return out
    def __rsub__(self, o):
        return self.sp.const(o) - self
    def __mul__(self, o):
        sp = self.sp
        if not isinstance(o, J5):
            if o == 0:
                return J5(sp)
            o = F(o)
            out = J5.__new__(J5); out.sp = sp; out.d = {k: v*o for k, v in self.d.items() if v*o}
            return out
        if not self.d or not o.d:
            return J5(sp)
        mv, me, ms, mp = sp.max_v, sp.max_e, sp.max_s, sp.spatial
        d = {}
        get = d.get
        oi = list(o.d.items())
        for (av, ae, as_, ar, at), x in self.d.items():
            for (bv, be, bs, br, bt), y in oi:
                iv = av + bv
                if iv > mv: continue
                ie = ae + be
                if ie > me: continue
                is_ = as_ + bs
                if is_ > ms: continue
                pr = ar + br
                qt = at + bt
                if pr + qt > mp: continue
                k = (iv, ie, is_, pr, qt)
                d[k] = get(k, 0) + x*y
        out = J5.__new__(J5); out.sp = sp; out.d = {k: v for k, v in d.items() if v}
        return out
    __rmul__ = __mul__
    def __truediv__(self, o):
        if isinstance(o, J5):
            return self * o.inv()
        return self * (1 / F(o))
    def __rtruediv__(self, o):
        return self.inv() * o
    def __pow__(self, n):
        if n < 0:
            return self.inv() ** (-n)
        out = self.sp.const(1); base = self
        while n:
            if n & 1: out = out * base
            n >>= 1
            if n: base = base * base
        return out
    def compose(self, coefficients):
        c = self.d.get(Z5, F(0))
        nil = dict(self.d); nil.pop(Z5, None)
        y = J5(self.sp, nil)
        out = self.sp.const(coefficients(0))
        power = self.sp.const(1)
        n = 0
        while y and power:
            power = power * y
            n += 1
            if not power:
                break
            co = coefficients(n)
            if co:
                out = out + power * co
        return out
    def inv(self):
        c = self.d.get(Z5, F(0))
        if c == 0:
            raise ZeroDivisionError("Jet with zero constant term is not invertible.")
        return self.compose(lambda n: F((-1)**n) / c**(n+1))
    def sqrt(self):
        c = self.d.get(Z5, F(0))
        if c <= 0:
            raise ValueError("Square root requires a positive constant term.")
        sn, sd = math.isqrt(c.numerator), math.isqrt(c.denominator)
        if sn*sn != c.numerator or sd*sd != c.denominator:
            raise ValueError(f"Constant term {c} is not a rational square.")
        root = F(sn, sd)
        cache = [root]
        def co(n):
            while len(cache) <= n:
                k = len(cache)
                cache.append(cache[-1] * (F(1, 2) - (k-1)) / k / c)
            return cache[n]
        return self.compose(co)
    def diff(self, axis):
        """axis 1 = r, 2 = theta."""
        out = {}
        for (iv, ie, is_, pr, qt), v in self.d.items():
            if axis == 1 and pr:
                out[(iv, ie, is_, pr-1, qt)] = v*pr
            elif axis == 2 and qt:
                out[(iv, ie, is_, pr, qt-1)] = v*qt
        return J5(self.sp, out)
    def point(self):
        return {(iv, ie, is_): v for (iv, ie, is_, pr, qt), v in self.d.items() if pr == 0 and qt == 0}

def total5(sp: JetSpace, items):
    d = {}
    for it in items:
        if it is None: continue
        for k, v in it.d.items():
            d[k] = d.get(k, 0) + v
    return J5(sp, d)

def mat_zero(sp: JetSpace, n=4):
    return [[sp.zero() for _ in range(n)] for _ in range(n)]

def transpose(M):
    n = len(M)
    return [[M[j][i] for j in range(n)] for i in range(n)]

def mulmm(sp: JetSpace, A, B):
    n = len(A)
    return [[total5(sp, (A[i][k]*B[k][j] for k in range(n) if A[i][k] and B[k][j]))
             for j in range(n)] for i in range(n)]

def determinant(sp: JetSpace, M):
    n = len(M)
    if n == 3:
        return (M[0][0]*(M[1][1]*M[2][2] - M[1][2]*M[2][1])
              - M[0][1]*(M[1][0]*M[2][2] - M[1][2]*M[2][0])
              + M[0][2]*(M[1][0]*M[2][1] - M[1][1]*M[2][0]))
    if n == 4:
        # Cofactor expansion along row 3 (sparse in our metrics: often only M[3][3] != 0)
        out = sp.zero()
        for j in range(4):
            if not M[3][j]: continue
            sub = [[M[r][c] for c in range(4) if c != j] for r in range(3)]
            cof = determinant(sp, sub)
            out = out + (cof*M[3][j] if (3 + j) % 2 == 0 else -(cof*M[3][j]))
        return out
    raise ValueError(n)

def invert_series(sp: JetSpace, M, base_inv, max_order):
    """Exact Neumann series inversion of M = M0 + delta using base_inv = M0^{-1}."""
    n = len(M)
    # X = I - base_inv @ M
    prod = mulmm(sp, base_inv, M)
    X = [[(sp.const(1) - prod[i][j] if i == j else -prod[i][j]) for j in range(n)] for i in range(n)]
    term = [row[:] for row in base_inv]
    inv = [row[:] for row in base_inv]
    for _ in range(max_order):
        term = mulmm(sp, X, term)
        if not any(term[i][j] for i in range(n) for j in range(n)):
            break
        inv = [[inv[i][j] + term[i][j] for j in range(n)] for i in range(n)]
    return inv

def invert_3x3(sp: JetSpace, M):
    """Exact adjugate inversion of a 3x3 jet matrix."""
    det = determinant(sp, M)
    idet = det.inv()
    adj = [[sp.zero() for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r = [k for k in range(3) if k != i]
            c = [k for k in range(3) if k != j]
            minor = M[r[0]][c[0]]*M[r[1]][c[1]] - M[r[0]][c[1]]*M[r[1]][c[0]]
            adj[j][i] = (minor if (i + j) % 2 == 0 else -minor) * idet
    return adj, det
