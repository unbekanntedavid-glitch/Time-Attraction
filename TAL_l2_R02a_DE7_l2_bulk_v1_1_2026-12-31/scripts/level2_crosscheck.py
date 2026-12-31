#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Separate floating-point evaluation of the level-2 bulk, with numerical inversion and Fourier extraction."""
import cmath
import math
from fractions import Fraction
import numpy as np

def mul(a,b):
    out=np.zeros((3,3),dtype=complex)
    for p in range(3):
        for q in range(3-p):
            for i in range(p+1):
                for j in range(q+1):
                    out[p,q]+=a[i,j]*b[p-i,q-j]
    return out

class T:
    def __init__(self,a=0):
        self.a=np.zeros((3,3),dtype=complex)
        if isinstance(a,np.ndarray):
            self.a=a.copy()
        else:
            self.a[0,0]=a
    def __add__(self,o):
        return T(self.a+(o.a if isinstance(o,T) else o*E00))
    __radd__=__add__
    def __neg__(self): return T(-self.a)
    def __sub__(self,o): return self+(-o if isinstance(o,T) else -T(o))
    def __rsub__(self,o): return T(o)+(-self)
    def __mul__(self,o):
        return T(mul(self.a,o.a)) if isinstance(o,T) else T(self.a*o)
    __rmul__=__mul__
    def reciprocal(self):
        c=self.a[0,0]
        d=self.a/c; d[0,0]=0
        d2=mul(d,d); d3=mul(d2,d); d4=mul(d3,d)
        return T((E00-d+d2-d3+d4)/c)
    def __truediv__(self,o):
        return self*(o.reciprocal() if isinstance(o,T) else 1/o)
    def __rtruediv__(self,o): return self.reciprocal()*o
    def __pow__(self,n):
        if n==0.5:
            c=self.a[0,0]
            d=self.a/c; d[0,0]=0
            d2=mul(d,d); d3=mul(d2,d); d4=mul(d3,d)
            return T(cmath.sqrt(c)*(E00+d/2-d2/8+d3/16-5*d4/128))
        out=T(1)
        for _ in range(n): out=out*self
        return out
    def derivative(self,axis):
        out=np.zeros((3,3),dtype=complex)
        for p in range(3):
            for q in range(3-p):
                if axis==1 and p:
                    out[p-1,q]=p*self.a[p,q]
                elif axis==2 and q:
                    out[p,q-1]=q*self.a[p,q]
        return T(out)
    @property
    def value(self): return self.a[0,0]

E00=np.zeros((3,3),dtype=complex); E00[0,0]=1

def evaluate(case,v,s):
    r0,sc,cc=(3.,.8,.6) if case==0 else (4.,5/13,-12/13)
    r=T(r0); r.a[1,0]=1
    sn=T(sc); sn.a[0,1]=cc; sn.a[0,2]=-sc/2
    cs=T(cc); cs.a[0,1]=-sc; cs.a[0,2]=-cc/2
    x=r/r0
    if case==0:
        N=5/6+(x-1)/7+(x-1)**2/11
        L=4/3-(x-1)/5+(x-1)**2/9
        A1=(x+x**2/3)*(r0/5)
        A3=(.5-x/4+x**2/8)*r0
        w1=(1/3+x/5)
        w3=(1/5-x**2/8)
        b1=-1/4+x**2/7
        b3=2/7+x/9
    else:
        N=.75-(x-1)/6+(x-1)**2/8
        L=1.25+(x-1)/7-(x-1)**2/12
        A1=(-1/3+x**2/4)*(r0/3)
        A3=(.25+x/3-x**2/9)*r0
        w1=(-1/5+x**2/6)
        w3=(2/5+x/7)
        b1=1/3-x/8
        b3=-1/6+x**2/9
    P2=(3*cs**2-1)/2
    P3=(5*cs**3-3*cs)/2
    Q1=sn; Q3=1.5*sn*(5*cs**2-1)
    A=N**2; B=r**2
    sh=A1*Q1*v+A3*Q3*v**3
    er=P3*(.25+x/9)/3
    erth=r*sn*(.2-x/11)/3
    dt=r**2*P2*(1/3+x/7)/4
    z=T(0)
    g=[[-A,s*er,A*sh,z],
       [s*er,L**2,s*erth,z],
       [A*sh,s*erth,B-A*sh**2+dt*s,z],
       [z,z,z,B*sn**2]]
    ur=-(w1*cs*v+w3*P3*v**3)/L
    uth=-(b1*Q1*v+b3*Q3*v**3)/r
    lin=g[0][1]*ur+g[0][2]*uth
    sp=g[1][1]*ur**2+g[2][2]*uth**2+2*g[1][2]*ur*uth
    ut=(lin+(lin**2+A*(sp+1))**0.5)/A
    u=[ut,ur,uth,z]

    # Newton inversion of the metric polynomial: X <- X + X (I - g X).
    R=range(4)
    num=np.array([[g[i][j].value for j in R] for i in R])
    invnum=np.linalg.inv(num)
    gi=[[T(invnum[i,j]) for j in R] for i in R]
    for _ in range(3):
        err=[[T(1 if i==j else 0)-sum((g[i][k]*gi[k][j] for k in R),T(0))
              for j in R] for i in R]
        gi=[[gi[i][j]+sum((gi[i][k]*err[k][j] for k in R),T(0))
             for j in R] for i in R]

    def d(f,a):
        return f.derivative(a) if a in (1,2) else T(0)
    Gam=[[[None]*4 for _ in R] for _ in R]
    for m in R:
        for i in R:
            for j in R:
                Gam[m][i][j]=sum((gi[m][k]*(d(g[k][j],i)+d(g[k][i],j)-d(g[i][j],k))
                                  for k in R),T(0))*0.5
    Ric=np.zeros((4,4),dtype=complex)
    for i in R:
        for j in R:
            val=T(0)
            for k in R:
                val+=d(Gam[k][i][j],k)-d(Gam[k][i][k],j)
                for l in R:
                    val+=Gam[k][k][l]*Gam[l][i][j]-Gam[k][j][l]*Gam[l][i][k]
            Ric[i,j]=val.value

    # Determinant by the Leibniz expansion.
    import itertools
    det=T(0)
    for perm in itertools.permutations(R):
        inversions=sum(perm[i]>perm[j] for i in R for j in range(i+1,4))
        term=T(-1 if inversions%2 else 1)
        for i in R:
            term*=g[i][perm[i]]
        det+=term
    vol=(-det)**0.5
    dn=[[d(u[m],a)+sum((Gam[m][a][k]*u[k] for k in R),T(0))
         for m in R] for a in R]
    Du=np.array([[dn[a][m].value for m in R] for a in R])
    G=np.array([[g[i][j].value for j in R] for i in R])
    GI=np.array([[gi[i][j].value for j in R] for i in R])
    U=np.array([x.value for x in u])
    # Fully covariant tensor V[a,b] = g[b,c] nabla_a u^c.
    V=Du@G
    I1=np.einsum("ac,bd,ab,cd->",GI,GI,V,V)
    I2=np.trace(Du)**2
    I3=np.trace(Du@Du)
    a=U@Du
    I4=a@G@a
    n=[gi[m][1]/gi[1][1]**0.5 for m in R]
    flux=[vol*n[m] for m in R]
    K=sum((d(flux[m],m) for m in (1,2)),T(0))
    V0=vol.value
    return np.array([V0*np.einsum("ij,ij->",GI,Ric),V0*I1,V0*I2,V0*I3,V0*I4,
                     (K*gi[1][1]**0.5).value],dtype=complex)

class NonFiniteCrosscheckError(FloatingPointError):
    """Raised before aggregation when a numerical crosscheck value is not finite."""
    def __init__(self,stage,case,detail=""):
        self.stage=stage
        self.case=case
        suffix=f" ({detail})" if detail else ""
        super().__init__(f"non-finite {stage} in level-2 crosscheck, case {case}{suffix}")

def require_finite(values,stage,case,detail=""):
    if not bool(np.all(np.isfinite(values))):
        raise NonFiniteCrosscheckError(stage,case,detail)

def run(level2):
    keys=("EH","I1","I2","I3","I4","GHY")
    records={}
    checks={}
    nv,ns=16,6
    rv,rs=.25,.2
    for case in (0,1):
        grid=np.zeros((nv,ns,6),dtype=complex)
        for i in range(nv):
            v=rv*cmath.exp(2j*math.pi*i/nv)
            for j in range(ns):
                s=rs*cmath.exp(2j*math.pi*j/ns)
                sample=evaluate(case,v,s)
                require_finite(sample,"grid",case,f"i={i}, j={j}")
                grid[i,j]=sample
        require_finite(grid,"grid",case)
        with np.errstate(over="ignore",invalid="ignore",divide="ignore"):
            co=np.fft.fft2(grid,axes=(0,1))/(nv*ns)
        require_finite(co,"Fourier",case)
        worst={k:0. for k in keys}
        scale={k:1. for k in keys}
        for p in range(7):
            for q in range(3):
                where=f"p={p}, q={q}"
                with np.errstate(over="ignore",invalid="ignore",divide="ignore"):
                    vals=co[p,q]/(rv**p*rs**q)
                require_finite(vals,"scaled Fourier",case,where)
                for n,k in enumerate(keys):
                    row=level2["differences"][f"case{case}_all"][k]
                    if q==0:
                        expected=level2["_base"][case][k].get(f"v{p}_e0","0")
                    else:
                        expected=row.get(f"v{p}_s{q}","0")
                    detail=f"{where}, {k}"
                    try:
                        ex=float(Fraction(expected))
                    except OverflowError as exc:
                        raise NonFiniteCrosscheckError("reference coefficient",case,detail) from exc
                    require_finite(ex,"reference coefficient",case,detail)
                    with np.errstate(over="ignore",invalid="ignore",divide="ignore"):
                        difference=vals[n]-ex
                        require_finite(difference,"individual error",case,detail)
                        individual=float(abs(difference))
                    require_finite(individual,"individual error",case,detail)
                    worst[k]=max(worst[k],individual)
                    scale[k]=max(scale[k],abs(ex))
        records[f"case{case}"]={k:dict(max_absolute_difference=float(f"{worst[k]:.6g}"),
                                      scale=float(f"{scale[k]:.6g}")) for k in keys}
        for k in keys:
            checks[f"level2_case{case}_separate_numeric_{k}"]=bool(
                math.isfinite(worst[k]) and worst[k] <= 1e-7*scale[k])
    return dict(method="Separate floating-point local Taylor calculation; Newton metric inversion; Fourier extraction on complex circles |v|=0.25 (16 points), |s|=0.2 (6 points). Combined level-2 variations.",
                records=records),checks
