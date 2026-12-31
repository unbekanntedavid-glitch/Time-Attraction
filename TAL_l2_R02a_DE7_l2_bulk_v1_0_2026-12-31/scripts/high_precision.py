#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""High-precision GHY test retaining every angular component of the level-1 transformation."""
import mpmath as mp

def run(m5d):
    with mp.workdps(60):
        return _run(m5d)

def _run(m5d):
    ref=m5d["reference_calibrated"]
    bm=m5d["benchmark"]
    M=mp.mpf(str(ref["M_metric_km"]))
    R=mp.mpf(str(ref["R_km"]))
    a=mp.mpf(str(ref["a_km"]))
    Gs=mp.mpf(str(bm["G0_calibrated"]))
    rows=[]
    checks={}
    idx=[0,2,3]

    def legendre(n):
        # Newton iteration for Gauss-Legendre nodes at working precision.
        import numpy as np
        xs,_=np.polynomial.legendre.leggauss(n)
        out=[]
        for x0 in xs:
            x=mp.mpf(float(x0))
            for _ in range(100):
                p0=mp.mpf(1); p1=x
                for k in range(2,n+1):
                    p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
                dp=n*(x*p1-p0)/(x*x-1)
                dx=p1/dp
                x-=dx
                if abs(dx)<mp.mpf("1e-55"):
                    break
            p0=mp.mpf(1);p1=x
            for k in range(2,n+1):
                p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
            dp=n*(x*p1-p0)/(x*x-1)
            w=2/((1-x*x)*dp*dp)
            out.append((x,w))
        return out

    def metric(r,th,mode,amp,ell_profile,eps):
        co=mp.cos(th); si=mp.sin(th)
        P1=co; P2=(3*co**2-1)/2; P3=(5*co**3-3*co)/2
        Q1=si; Q3=mp.mpf(3)/2*si*(5*co**2-1)
        F=1-2*M/r
        H0=M/(r+M); H2=-M/(2*r); KR=M/(3*r+M)
        A=F*(1+eps*H0*P2)
        D=(1+eps*H2*P2)/F
        B=r*r*(1+eps*KR*P2)
        C=B*si*si
        if ell_profile=="reference":
            # Dimensionally consistent sample profiles; not derived stellar shift profiles.
            A1=M*(R/r)
            A3=a*mp.log(r/R)
            chi=amp*mp.log(r/R)
            chip=amp/r
        else:
            A1=M*(R/r)*mp.mpf("0.3")
            A3=M*mp.mpf("0.2")*(R/r)**2
            chi=amp*(r/r0holder[0] + mp.mpf("0.5")*(r/r0holder[0])**2)
            chip=amp/r0holder[0]*(1+r/r0holder[0])
        sh=A1*Q1+A3*Q3
        st=A1*Q1+(A3-chi)*Q3
        cr=chip*P3
        g=mp.zeros(4)
        g[0,0]=-A; g[3,3]=C
        if mode=="orig":
            g[1,1]=D
            g[0,2]=g[2,0]=A*sh
            g[2,2]=B-A*sh*sh
        elif mode=="tilde":
            # Construct from the original metric and the coordinate Jacobian.
            go=metric(r,th,"orig",amp,ell_profile,eps)
            Jac=mp.eye(4)
            Jac[0,1]=-cr
            Jac[0,2]=chi*Q3
            g=Jac.T*go*Jac
        elif mode=="naive":
            g[0,1]=g[1,0]=A*cr
            g[0,2]=g[2,0]=A*st
            g[1,1]=D
            g[2,2]=B-A*st*st
        else:
            raise ValueError(mode)
        return g

    def quantities(r,th,mode,amp,prof,eps):
        g=metric(r,th,mode,amp,prof,eps)
        gi=g**-1
        gam=mp.matrix([[g[i,j] for j in idx] for i in idx])
        det=-mp.det(gam)
        if det<=0 or gi[1,1]<=0:
            raise ValueError("Non-Lorentzian or degenerate test metric.")
        sq=mp.sqrt(det)
        return g,gi,sq

    def derivative(fun,x,h):
        return (fun(x-2*h)-8*fun(x-h)+8*fun(x+h)-fun(x+2*h))/(12*h)

    def evaluate(r,th,mode,amp,prof,eps,step=mp.mpf("1e-8"),christoffel=False):
        hr=step*r; ht=step
        g,gi,sq=quantities(r,th,mode,amp,prof,eps)
        dr=derivative(lambda x: quantities(x,th,mode,amp,prof,eps)[2],r,hr)
        def flux(angle):
            _,inv,s=quantities(r,angle,mode,amp,prof,eps)
            return inv[2,1]/inv[1,1]*s
        dt=derivative(flux,th,ht)
        root=mp.sqrt(gi[1,1])
        rad=root*dr
        tang=root*dt
        result={"rad":rad,"tang":tang,"total":rad+tang,"g":g}
        if christoffel:
            # Separate route: K = partial_mu n^mu + Gamma^mu_{mu nu} n^nu.
            def normal(rr,aa,mu):
                _,inv,_=quantities(rr,aa,mode,amp,prof,eps)
                return inv[mu,1]/mp.sqrt(inv[1,1])
            n=[gi[mu,1]/root for mu in range(4)]
            K=mp.mpf(0)
            for nu,h in [(1,hr),(2,ht)]:
                if nu==1:
                    dg=derivative(lambda x: metric(x,th,mode,amp,prof,eps),r,h)
                else:
                    dg=derivative(lambda x: metric(r,x,mode,amp,prof,eps),th,h)
                trace=sum(gi[i,j]*dg[i,j] for i in range(4) for j in range(4))/2
                K += trace*n[nu]
                if nu==1:
                    K += derivative(lambda x: normal(x,th,nu),r,h)
                else:
                    K += derivative(lambda x: normal(r,x,nu),th,h)
            result["christoffel"]=K*sq
        return result

    r0holder=[2*R]
    quad=legendre(16)
    configs=[
        ("near_resolvable",2*R,M/mp.mpf(20),"test",mp.mpf("0.1")),
        ("intermediate_resolvable",10*R,M/mp.mpf(20),"test",mp.mpf("-0.1")),
        ("far_resolvable",2400*R,M/mp.mpf(20),"test",mp.mpf("0.1")),
        ("far_reference_small",2400*R,a,"reference",mp.mpf("0.1")),
    ]

    def st(x):
        return mp.nstr(x,25,strip_zeros=False)

    for name,r0,amp,prof,eps in configs:
        r0holder[0]=r0
        max_cons=mp.mpf(0); max_b=mp.mpf(0); max_step=mp.mpf(0)
        integ_t=mp.mpf(0); integ_r=mp.mpf(0)
        max_t=mp.mpf(0); max_mix=mp.mpf(0)
        scale=mp.mpf(0)
        for k,(mu,w) in enumerate(quad):
            th=mp.acos(mu)
            cr=k in (3,7,11)
            o=evaluate(r0,th,"orig",amp,prof,eps,christoffel=cr)
            t=evaluate(r0,th,"tilde",amp,prof,eps,christoffel=cr)
            n=evaluate(r0,th,"naive",amp,prof,eps,christoffel=cr)
            scale=max(scale,abs(o["total"]))
            max_cons=max(max_cons,abs(t["total"]-o["total"]))
            integ_t += w*(n["tang"]-o["tang"])/mp.sin(th)
            integ_r += w*(n["rad"]-o["rad"])/mp.sin(th)
            max_t=max(max_t,abs(n["tang"]-o["tang"]))
            max_mix=max(max_mix,abs(t["g"][1,2]),abs(t["g"][0,2]))
            if cr:
                for z in (o,t,n):
                    max_b=max(max_b,abs(z["christoffel"]-z["total"]))
                nn=evaluate(r0,th,"naive",amp,prof,eps,step=mp.mpf("5e-9"))
                # Difference between consistent and naive terms, checking step stability.
                max_step=max(max_step,abs(nn["tang"]-n["tang"]),abs(nn["rad"]-n["rad"]))

        # Explicit analytic leading tangential integrated remainder.
        F=1-2*M/r0
        en=mp.sqrt(F); el=1/en
        if prof=="reference":
            A1=M*R/r0
            A3=a*mp.log(r0/R)
            chi=amp*mp.log(r0/R); chip=amp/r0
        else:
            A1=M*(R/r0)*mp.mpf("0.3")
            A3=M*mp.mpf("0.2")*(R/r0)**2
            chi=amp*mp.mpf("1.5")
            chip=amp/r0*2
        H2=-M/(2*r0)
        # These previously reported coefficients refer to constant amplitude H2 at linear eps2.
        leading=eps*(-mp.mpf(6)/35*A1*H2*chip + mp.mpf(4)/35*(A3-chi)*H2*chip)*en**3/el

        row=dict(name=name,r_km=st(r0),amplitude_km=st(amp),eps2=st(eps),profile=prof,
                 background_scale=st(scale),
                 max_consistent_difference=st(max_cons),
                 max_christoffel_difference=st(max_b),
                 max_step_difference=st(max_step),
                 max_angular_mixing=st(max_mix),
                 integrated_naive_tangential=st(integ_t),
                 integrated_naive_radial=st(integ_r),
                 leading_linear_eps2_tangential=st(leading),
                 max_local_naive_tangential=st(max_t))
        rows.append(row)
        tol=mp.mpf("1e-25")
        def finite(*xs): return all(mp.isfinite(x) for x in xs)
        checks[name+"_consistent_invariance"]=bool(finite(max_cons,scale) and max_cons <= tol*scale)
        checks[name+"_christoffel_agreement"]=bool(finite(max_b,scale) and max_b <= tol*scale)
        checks[name+"_step_stability"]=bool(finite(max_step,max_t) and max_step <= mp.mpf("1e-6")*max_t+mp.mpf("1e-30")*scale)
        checks[name+"_tangential_resolved"]=bool(finite(integ_t,leading) and integ_t != 0 and leading != 0 and abs(integ_t-leading)<abs(leading)*mp.mpf("0.02"))
        checks[name+"_angular_components_retained"]=bool(max_mix>0)
        print("[high precision]",name,"tangential",mp.nstr(integ_t,8),"consistent",mp.nstr(max_cons,5),flush=True)

    # Zero transformation limit.
    r0=2*R; r0holder[0]=r0
    th=mp.mpf("0.8")
    o=evaluate(r0,th,"orig",mp.mpf(0),"test",mp.mpf("0.1"))
    n=evaluate(r0,th,"naive",mp.mpf(0),"test",mp.mpf("0.1"))
    checks["zero_amplitude_limit"]=bool(o["total"]==n["total"])
    # Angular quadrature refinement at one near-field configuration.
    q=legendre(24)
    r0holder[0]=r0
    amp=M/20
    it=mp.mpf(0); ir=mp.mpf(0)
    for mu,w in q:
        th=mp.acos(mu)
        o=evaluate(r0,th,"orig",amp,"test",mp.mpf("0.1"))
        n=evaluate(r0,th,"naive",amp,"test",mp.mpf("0.1"))
        it += w*(n["tang"]-o["tang"])/mp.sin(th); ir += w*(n["rad"]-o["rad"])/mp.sin(th)
    prev_t=mp.mpf(rows[0]["integrated_naive_tangential"])
    prev_r=mp.mpf(rows[0]["integrated_naive_radial"])
    qt=abs(it-prev_t)/max(abs(it),mp.mpf("1e-200"))
    qr=abs(ir-prev_r)/max(abs(ir),mp.mpf("1e-200"))
    checks["angular_quadrature_16_vs_24"]=bool(qt<mp.mpf("1e-15") and qr<mp.mpf("1e-15"))
    return dict(decimal_precision=60,
                geometry="Schwarzschild exterior constructed from the stored reference mass and radius, with explicitly prescribed test perturbations; no new stellar solution.",
                rows=rows,
                quadrature_refinement=dict(points_24_tangential=st(it),points_24_radial=st(ir),relative_difference_tangential=st(qt),relative_difference_radial=st(qr)),
                checks=checks)
