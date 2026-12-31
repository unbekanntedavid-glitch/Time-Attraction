#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Evaluate generic SymPy formulas on the same exact local test fields."""
from fractions import Fraction as F
import sympy as sp
from geometry import linspace_fields

def local(field,case):
    r,th=sp.symbols("r theta",real=True)
    v,e=sp.symbols("v eps2",real=True)
    r0=sp.Rational(str(linspace_fields(case)["r0"]))
    return sum((sp.Rational(val.numerator,val.denominator)
                *v**i*e**j*(r-r0)**p*th**q
                for (i,j,p,q),val in field.d.items()),sp.Integer(0)),r0

def evaluate(expr,mapping,case):
    """mapping: SymPy function application -> jet. Replace derivatives first."""
    r,th=sp.symbols("r theta",real=True)
    polys={}; r0=None
    for fn,jet in mapping.items():
        polys[fn],r0=local(jet,case)
    reps={}
    for d in expr.atoms(sp.Derivative):
        base=d.expr
        if base in polys:
            z=polys[base]
            for var,n in d.variable_count:
                z=sp.diff(z,var,n)
            reps[d]=z.xreplace({r:r0,th:sp.Integer(0)})
    z=expr.xreplace(reps)
    z=z.xreplace({fn:p.xreplace({r:r0,th:sp.Integer(0)}) for fn,p in polys.items()})
    # Some generic expressions may retain explicit coordinates; none are expected.
    if z.has(r,th):
        raise ValueError("Unsubstituted coordinate in generic expression.")
    v,e=sp.symbols("v eps2",real=True)
    z=sp.expand(z)
    # Expand rational dependence to first order in eps2 and through v^6.
    z=z.subs(e,0) + e*sp.diff(z,e).subs(e,0)
    z=sp.series(z,v,0,7).removeO()
    z=sp.expand(z)
    out={}
    if z==0:
        return out
    poly=sp.Poly(z,v,e)
    for (i,j),co in poly.terms():
        if i<=6 and j<=1:
            co=sp.simplify(co)
            if not co.is_Rational:
                raise ValueError(f"Non-rational cross-check coefficient: {co}")
            if co:
                out[(i,j)]=F(int(co.p),int(co.q))
    return out
