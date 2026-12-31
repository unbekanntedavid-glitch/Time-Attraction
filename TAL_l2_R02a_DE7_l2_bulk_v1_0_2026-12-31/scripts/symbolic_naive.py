#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Weighted symbolic expansion of the naive Einstein-Hilbert density."""
import sympy as sp
import time

MAX=6
class P:
    __slots__=("d",)
    def __init__(self,d=None):
        self.d={k:v for k,v in (d or {}).items() if v != 0}
    @staticmethod
    def c(x):
        if isinstance(x,P): return x
        return P({0:sp.sympify(x)})
    def __bool__(self): return bool(self.d)
    def __add__(self,o):
        o=P.c(o); d=dict(self.d)
        for k,v in o.d.items():
            q=d.get(k,0)+v
            if q != 0: d[k]=q
            elif k in d: del d[k]
        return P(d)
    __radd__=__add__
    def __neg__(self): return P({k:-v for k,v in self.d.items()})
    def __sub__(self,o): return self + (-P.c(o))
    def __rsub__(self,o): return P.c(o) + (-self)
    def __mul__(self,o):
        if not isinstance(o,P):
            if o == 0: return P()
            return P({k:v*o for k,v in self.d.items()})
        d={}
        for i,x in self.d.items():
            for j,y in o.d.items():
                if i+j<=MAX:
                    d[i+j]=d.get(i+j,0)+x*y
        out={}
        for k,v in d.items():
            q=sp.expand(v)
            if q != 0: out[k]=q
        return P(out)
    __rmul__=__mul__
    def diff(self,var):
        return P({k:sp.diff(v,var) for k,v in self.d.items()})

ZERO=P()
def sm(items):
    d={}
    for a in items:
        for k,v in a.d.items():
            d[k]=d.get(k,0)+v
    return P({k:sp.expand(v) for k,v in d.items()})

def compute(mode="naive", spherical=False, verbose=False):
    global MAX
    t,r,th,ph=sp.symbols("t r theta phi",real=True)
    coords=[t,r,th,ph]
    A,D,B,C,s,c=[sp.Function(n)(r,th) for n in ("A","D","B","C","s","c")]
    if spherical:
        A,D=[sp.Function(n)(r) for n in ("A","D")]
        B=r**2
        C=r**2*sp.sin(th)**2
    R=range(4)
    S=P({1:s}); Cr=P({3:c})
    g=[[ZERO for _ in R] for _ in R]
    g[0][0]=P.c(-A)
    g[0][2]=g[2][0]=S*A
    g[3][3]=P.c(C)
    if mode=="orig":
        g[1][1]=P.c(D)
        g[2][2]=P.c(B)-S*S*A
    else:
        g[0][1]=g[1][0]=Cr*A
        g[1][1]=P.c(D)
        g[2][2]=P.c(B)-S*S*A

    if mode == "tilde":
        g[1][1] = P.c(D) - Cr*Cr*A
        g[1][2] = g[2][1] = -(S*Cr*A)
    elif mode not in ("orig","naive"):
        raise ValueError(mode)

    # Inverse by Neumann series around the weight-zero diagonal metric.
    base=[ -1/A, 1/D, 1/B, 1/C ]
    delta=[[P({k:v for k,v in g[i][j].d.items() if k}) for j in R] for i in R]
    def mm(a,b):
        return [[sm(a[i][k]*b[k][j] for k in R if a[i][k] and b[k][j]) for j in R] for i in R]
    bi=[[P.c(base[i]) if i==j else ZERO for j in R] for i in R]
    X=mm(bi,delta)
    X=[[-z for z in row] for row in X]
    gi=[[z for z in row] for row in bi]
    term=[[z for z in row] for row in bi]
    for n in range(MAX):
        term=mm(X,term)
        if not any(term[i][j] for i in R for j in R): break
        gi=[[gi[i][j]+term[i][j] for j in R] for i in R]

    def der(f,a):
        return f.diff(coords[a]) if a in (1,2) and f else ZERO

    t0=time.time()
    dg=[[[der(g[i][j],a) for j in R] for i in R] for a in R]
    Gam=[[[ZERO for _ in R] for _ in R] for _ in R]
    for m in R:
        for i in R:
            for j in range(i,4):
                acc=[]
                for k in R:
                    if gi[m][k]:
                        q=dg[i][k][j]+dg[j][k][i]-dg[k][i][j]
                        if q: acc.append(gi[m][k]*q*sp.Rational(1,2))
                Gam[m][i][j]=Gam[m][j][i]=sm(acc)
    if verbose: print("Christoffel",time.time()-t0,flush=True)
    tr=[sm(Gam[m][m][l] for m in R) for l in R]
    Ric=[[ZERO for _ in R] for _ in R]
    for i in R:
        for j in range(i,4):
            acc=[der(Gam[k][i][j],k) for k in (1,2)] + [-der(tr[i],j)]
            for l in R:
                if tr[l] and Gam[l][i][j]:
                    acc.append(tr[l]*Gam[l][i][j])
            for m in R:
                for l in R:
                    if Gam[m][j][l] and Gam[l][i][m]:
                        acc.append(-(Gam[m][j][l]*Gam[l][i][m]))
            Ric[i][j]=Ric[j][i]=sm(acc)
    if verbose: print("Ricci",time.time()-t0,flush=True)
    Rs=sm(gi[i][j]*Ric[i][j] for i in R for j in R if gi[i][j] and Ric[i][j])
    vol0=sp.sqrt(A*D*B*C)
    if mode in ("orig","tilde"):
        vol=P.c(vol0)
    else:
        vol=P({0:vol0,6:vol0*A*c**2/(2*D)})
    L=vol*Rs
    if verbose: print("density",time.time()-t0,sorted(L.d),flush=True)
    return L,dict(A=A,D=D,B=B,C=C,s=s,c=c,r=r,th=th)

