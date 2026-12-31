#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Exact rational multivariate jets: formal v, first-order eps2, and local Taylor series in (r, theta)."""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from math import comb

MAXV = 6
MAXE = 1
SPATIAL = 2

@lru_cache(maxsize=None)
def combine(a, b):
    i = a[0] + b[0]
    j = a[1] + b[1]
    p = a[2] + b[2]
    q = a[3] + b[3]
    if i <= MAXV and j <= MAXE and p + q <= SPATIAL:
        return (i, j, p, q)
    return None

Z4 = (0, 0, 0, 0)

class J:
    __slots__ = ("d",)
    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}
    @staticmethod
    def c(x):
        if isinstance(x, J):
            return x
        return J({Z4: F(x)}) if x else J()
    def __bool__(self):
        return bool(self.d)
    def __add__(self, o):
        if not isinstance(o, J):
            o = J.c(o)
        d = dict(self.d)
        for k, v in o.d.items():
            n = d.get(k, 0) + v
            if n:
                d[k] = n
            elif k in d:
                del d[k]
        out = J.__new__(J); out.d = d
        return out
    __radd__ = __add__
    def __neg__(self):
        out = J.__new__(J); out.d = {k: -v for k, v in self.d.items()}
        return out
    def __sub__(self, o):
        return self + (-J.c(o))
    def __rsub__(self, o):
        return J.c(o) - self
    def __mul__(self, o):
        if not isinstance(o, J):
            if o == 0:
                return J()
            o = F(o)
            out = J.__new__(J); out.d = {k: v*o for k, v in self.d.items() if v*o}
            return out
        d = {}
        get = d.get
        oi = list(o.d.items())
        for a, x in self.d.items():
            av, ae, ar, at = a
            for b, y in oi:
                i = av + b[0]
                if i > MAXV: continue
                j = ae + b[1]
                if j > MAXE: continue
                p = ar + b[2]
                q = at + b[3]
                if p + q > SPATIAL: continue
                k = (i, j, p, q)
                d[k] = get(k, 0) + x*y
        out = J.__new__(J); out.d = {k: v for k, v in d.items() if v}
        return out
    __rmul__ = __mul__
    def __truediv__(self, o):
        if isinstance(o, J):
            return self * o.inv()
        return self * (1 / F(o))
    def __rtruediv__(self, o):
        return self.inv() * o
    def __pow__(self, n):
        if n < 0:
            return self.inv() ** (-n)
        out = J.c(1); base = self
        while n:
            if n & 1: out = out * base
            n >>= 1
            if n: base = base * base
        return out
    def compose(self, coefficients):
        """coefficients(n) returns the n-th Taylor coefficient of a scalar function at the constant term."""
        c = self.d.get(Z4, F(0))
        nil = dict(self.d); nil.pop(Z4, None)
        y = J(nil)
        out = J.c(coefficients(0))
        power = J.c(1)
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
        c = self.d.get(Z4, F(0))
        if c == 0:
            raise ZeroDivisionError("Jet with zero constant term is not invertible.")
        return self.compose(lambda n: F((-1)**n) / c**(n+1))
    def sqrt(self):
        c = self.d.get(Z4, F(0))
        if c <= 0:
            raise ValueError("Square root requires a positive constant term.")
        import math
        sn, sd = math.isqrt(c.numerator), math.isqrt(c.denominator)
        if sn*sn != c.numerator or sd*sd != c.denominator:
            raise ValueError(f"Constant term {c} is not a rational square.")
        root = F(sn, sd)
        cache = [root]
        def co(n):
            while len(cache) <= n:
                k = len(cache)
                # binomial coefficient for exponent 1/2
                cache.append(cache[-1] * (F(1, 2) - (k-1)) / k / c)
            return cache[n]
        return self.compose(co)
    def diff(self, axis):
        """axis 1 = r, 2 = theta. Taylor coefficients: d/dr (x^p y^q) = p x^(p-1) y^q."""
        out = {}
        for (i, j, p, q), v in self.d.items():
            if axis == 1 and p:
                out[(i, j, p-1, q)] = v*p
            elif axis == 2 and q:
                out[(i, j, p, q-1)] = v*q
        return J(out)
    def point(self):
        return {(i, j): v for (i, j, p, q), v in self.d.items() if p == 0 and q == 0}

def jj(x):
    return J.c(x)

def var(i=0, j=0, p=0, q=0):
    return J({(i, j, p, q): F(1)})

def total(items):
    d = {}
    for it in items:
        if it is None: continue
        for k, v in it.d.items():
            d[k] = d.get(k, 0) + v
    return J(d)
