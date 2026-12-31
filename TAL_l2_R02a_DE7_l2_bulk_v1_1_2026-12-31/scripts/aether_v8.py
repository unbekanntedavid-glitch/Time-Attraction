#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""Eighth-order expansion of the aether normalization built from both spatial components."""
import sympy as sp
import mpmath as mp

def run():
    v,e=sp.symbols("v eps2",real=True)
    x1,x3,y1,y3=sp.symbols("X1 X3 Y1 Y3",real=True)
    h2,k=sp.symbols("H2 K_RW")
    P2=sp.symbols("P2")
    # X = L*u^r, Y=r*u^theta; include the linear l=2 spatial perturbation.
    X=x1*v+x3*v**3
    Y=y1*v+y3*v**3
    Sigma=sp.expand((1+e*h2*P2)*X**2+(1+e*k*P2)*Y**2)
    exact=sp.series(sp.sqrt(1+Sigma),v,0,12).removeO()
    def lin(z):
        z=sp.expand(z)
        return sp.expand(sum(term for term in sp.Add.make_args(z) if sp.degree(sp.Poly(term,e))<=1)) if z!=0 else z
    exact=lin(exact)
    S={n:lin(Sigma.coeff(v,n)) for n in (2,4,6,8,12)}
    compact={
        2:S[2]/2,
        4:S[4]/2-S[2]**2/8,
        6:S[6]/2-S[2]*S[4]/4+S[2]**3/16,
        8:S[8]/2-S[2]*S[6]/4-S[4]**2/8+3*S[2]**2*S[4]/16-sp.Rational(5,128)*S[2]**4,
        10:sp.expand(exact).coeff(v,10),
    }
    checks={}
    checks["v8_compact_matches_direct_series"]=sp.expand(lin(compact[8])-exact.coeff(v,8))==0
    for n in (2,4,6):
        checks[f"v{n}_compact_matches_direct_series"]=sp.expand(lin(compact[n])-exact.coeff(v,n))==0

    # Separate route: differentiate the normalization identity order by order.
    # q^2=1+Sigma, q(0)=1.
    q=sp.Integer(1)
    coeffs={0:q}
    for n in range(2,11,2):
        rest=Sigma.coeff(v,n)-sum(coeffs[j]*coeffs[n-j] for j in range(2,n,2))
        coeffs[n]=lin(rest/2)
    checks["recursive_normalization_matches_through_v10"]=all(sp.expand(coeffs[n]-exact.coeff(v,n))==0 for n in range(2,11,2))

    special=sp.series(sp.sqrt(1+S[2]*v**2),v,0,9).removeO().coeff(v,8)
    omitted=sp.expand(lin(compact[8])-lin(special))
    checks["special_limit_recovered"]=sp.expand((lin(compact[8]).subs({x3:0,y3:0,e:0}))-special.subs(e,0))==0

    # Rigorous remainder bound for Sigma>=0:
    # sqrt(1+Sigma)-sum_{n=0}^3 binom(1/2,n) Sigma^n
    # equals the Taylor remainder, whose sign alternates.
    z=sp.symbols("z",nonnegative=True)
    P3z=1+z/2-z**2/8+z**3/16
    # Fourth derivative: f^(4)(z) = -15/16 (1+z)^(-7/2).
    deriv4=sp.simplify(sp.diff(sp.sqrt(1+z),z,4))
    checks["fourth_derivative_for_remainder"]=sp.simplify(deriv4+sp.Rational(15,16)*(1+z)**sp.Rational(-7,2))==0

    subs={x1:sp.Rational(1,2),x3:sp.Rational(1,3),y1:-sp.Rational(2,5),y3:sp.Rational(1,4),
          h2:sp.Rational(1,3),k:-sp.Rational(1,4),P2:sp.Rational(1,5),e:sp.Rational(1,10)}
    # Compare against the exact-in-v normalization, linearized in eps2,
    # separately recording the nonlinear eps2 contribution.
    rows=[]
    with mp.workdps(50):
        s0=Sigma.subs(e,0).subs(subs)
        s1=sp.diff(Sigma,e).subs(e,0).subs(subs)
        ev=mp.mpf(subs[e].p)/mp.mpf(subs[e].q)
        tr=sp.expand(sum(exact.coeff(v,n).subs(subs)*v**n for n in range(0,7,2)))

        def linpoly(expr):
            expr=sp.expand(expr)
            return sp.expand(expr.coeff(e,0)+e*expr.coeff(e,1))

        def convert(expr):
            return mp.mpf(str(sp.N(expr,55)))

        local_sig=Sigma.subs({x:y for x,y in subs.items() if x != e})
        p3lin=linpoly(P3z.subs(z,local_sig))
        discard=sp.expand(p3lin-tr)
        discard=sp.expand(discard.subs(e,subs[e]))
        for vv in ("0.05","0.1","0.2","0.4"):
            vn=mp.mpf(vv); vr=sp.Rational(vv)
            a0=convert(s0.subs(v,vr)); a1=convert(s1.subs(v,vr))
            sg=a0+ev*a1
            ex=mp.sqrt(1+a0)+ev*a1/(2*mp.sqrt(1+a0))
            nonlinear=mp.sqrt(1+sg)
            trunc=convert(tr.subs(v,vr))
            c8=convert(exact.coeff(v,8).subs(subs))
            remainder=ex-trunc
            bound_poly=sum(abs(convert(c0))*abs(vn)**int(mon[0])
                           for mon,c0 in sp.Poly(discard,v).terms())
            bd=mp.mpf(5)/128*a0**4+abs(ev*a1)*mp.mpf(5)/32*a0**3+bound_poly
            rel=abs(remainder-c8*vn**8)/abs(remainder)
            rows.append(dict(v=vv,Sigma=mp.nstr(sg,20),
                             exact_linear_eps2=mp.nstr(ex,25),
                             exact_nonlinear_eps2=mp.nstr(nonlinear,25),
                             nonlinear_eps2_difference=mp.nstr(nonlinear-ex,12),
                             truncated_v6=mp.nstr(trunc,25),remainder=mp.nstr(remainder,20),
                             leading_v8=mp.nstr(c8*vn**8,20),
                             relative_difference_to_leading_v8=mp.nstr(rel,10),
                             absolute_bound=mp.nstr(bd,20),
                             bound_holds=bool(abs(remainder)<=bd)))
            checks[f"aether_bound_v_{vv.replace('.','p')}"]=bool(mp.isfinite(remainder) and abs(remainder)<=bd)
            checks[f"aether_leading_v8_v_{vv.replace('.','p')}"]=bool(mp.isfinite(rel) and rel < mp.mpf("0.1"))
    return dict(
        definition="Sigma=(1+eps2*H2*P2)*(X1*v+X3*v**3)**2+(1+eps2*K_RW*P2)*(Y1*v+Y3*v**3)**2; X=L*u**r, Y=r*u**theta. Coefficients truncated at eps2**1.",
        Sigma_coefficients={f"v{n}":str(sp.factor(S[n])) for n in (2,4,6)},
        sqrt_coefficients={f"v{n}":str(sp.factor(lin(compact[n]))) for n in (2,4,6,8,10)},
        compact_v8="Sigma8/2 - Sigma2*Sigma6/4 - Sigma4**2/8 + 3*Sigma2**2*Sigma4/16 - 5*Sigma2**4/128",
        special_v8=str(sp.factor(lin(special))),
        difference_actual_minus_special_v8=str(omitted),
        bound="For linearized eps2 and Sigma0 >= 0: |L[sqrt(1+Sigma)]-L[P3(Sigma)]| <= 5*Sigma0**4/128 + |eps2*Sigma1|*5*Sigma0**3/32. Add the absolute-coefficient bound of L[P3(Sigma)]-T6. P3=1+Sigma/2-Sigma**2/8+Sigma**3/16.",
        numerical_test=rows,
        checks={a:bool(b) for a,b in checks.items()})
