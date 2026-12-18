"""Truncated power series in the rotation parameter Omega (order N), sympy coefficients.
Written for this study; no external TAL code used."""
import sympy as sp

class TS:
    N = 4
    def __init__(self, c):
        c = list(c) + [0]*(TS.N+1-len(c))
        self.c = [sp.sympify(x) for x in c[:TS.N+1]]
    @staticmethod
    def const(x):
        return TS([x])
    def __add__(self, o):
        o = o if isinstance(o, TS) else TS.const(o)
        return TS([a+b for a, b in zip(self.c, o.c)])
    __radd__ = __add__
    def __neg__(self):
        return TS([-a for a in self.c])
    def __sub__(self, o):
        return self + (-(o if isinstance(o, TS) else TS.const(o)))
    def __rsub__(self, o):
        return (-self) + o
    def __mul__(self, o):
        if not isinstance(o, TS):
            o = sp.sympify(o)
            return TS([a*o for a in self.c])
        out = [0]*(TS.N+1)
        for i, a in enumerate(self.c):
            if a == 0: continue
            for j, b in enumerate(o.c[:TS.N+1-i]):
                if b == 0: continue
                out[i+j] += a*b
        return TS(out)
    __rmul__ = __mul__
    def inv(self):
        a0 = self.c[0]
        x = [1/a0] + [0]*TS.N
        for n in range(1, TS.N+1):
            s = 0
            for k in range(1, n+1):
                s += self.c[k]*x[n-k]
            x[n] = -s/a0
        return TS(x)
    def diff(self, v):
        return TS([sp.diff(a, v) for a in self.c])
    def expand(self):
        return TS([sp.expand(a) for a in self.c])
    def subs(self, d):
        return TS([a.subs(d) for a in self.c])
    def __repr__(self):
        return "TS(%s)" % self.c

def ts_log1p(x):
    """log(1+x) for a series x with x.c[0]==0."""
    assert x.c[0] == 0
    out = TS([0]); p = TS([1])
    for k in range(1, TS.N+1):
        p = p*x
        out = out + p*sp.Rational((-1)**(k+1), k)
    return out

def ts_pow1p(x, a):
    """(1+x)^a for x.c[0]==0."""
    assert x.c[0] == 0
    out = TS([1]); p = TS([1]); coef = sp.Integer(1)
    for k in range(1, TS.N+1):
        p = p*x
        coef = coef*(a-k+1)/k
        out = out + p*coef
    return out
