#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""TAL R02a DE7: l=2 bulk calculation, aether normalization and boundary tests."""
from __future__ import annotations
import sys
sys.dont_write_bytecode=True
import hashlib
import importlib.util
import json
from fractions import Fraction as F
from pathlib import Path
import sympy as sp

import geometry as geo
import symbolic_naive
import high_precision
import aether_v8
import level2_bulk
from symbolic_eh import generic
from crosscheck import evaluate,local

ROOT=Path(__file__).resolve().parent.parent
KEYS=("EH","I1","I2","I3","I4","GHY")

def add(*ds):
    out={}
    for d in ds:
        for k,v in d.items():
            out[k]=out.get(k,F(0))+v
    return {k:v for k,v in out.items() if v}

def neg(d): return {k:-v for k,v in d.items()}
def diff(a,b): return add(a,neg(b))

def mul(a,b):
    out={}
    for (i,j),x in a.items():
        for (k,l),y in b.items():
            if i+k<=6 and j+l<=1:
                key=(i+k,j+l)
                out[key]=out.get(key,F(0))+x*y
    return {k:v for k,v in out.items() if v}

def enc(d):
    return {f"v{i}_e{j}":str(d[i,j]) for i,j in sorted(d) if d[i,j]}

def _regression_worker(task):
    case,mode=task
    checks={}
    path=ROOT/"inputs"/"de7_v1_1_reference.py"
    spec=importlib.util.spec_from_file_location("de7_v1_1_reference",path)
    old=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    r,th=sp.symbols("r theta",real=True)
    c=sp.symbols("c1 c2 c3 c4")
    def series(field,case):
        poly,_=local(field,case)
        v,e=sp.symbols("v eps2",real=True)
        if poly==0:return {}
        p=sp.Poly(sp.expand(poly),v,e)
        out={}
        for (i,j),co in p.terms():
            if j:
                raise ValueError("Regression requires spherical input.")
            out[i]=co
        return out
    s=geo.build(case,mode,sector="none")
    g=[[series(s["g"][i][j],case) for j in range(4)] for i in range(4)]
    gi=[[series(s["gi"][i][j],case) for j in range(4)] for i in range(4)]
    u=[series(s["u"][i],case) for i in range(4)]
    vol=series(s["vol"],case)
    eh,ae=old.compute_4d_bulk_eh_and_aether(g,gi,u,vol,r,th,c,max_v=6)
    r0=sp.Rational(str(geo.linspace_fields(case)["r0"]))
    cur=geo.curvature(s)
    expected_ae={}
    for coupling,key,sign in zip(c,("I1","I2","I3","I4"),(-1,-1,-1,1)):
        for (i,j),val in cur[key].items():
            expected_ae[i]=expected_ae.get(i,0)+sign*coupling*sp.Rational(val.numerator,val.denominator)
    errors=[]
    for i in range(7):
        a=sp.simplify(sp.sympify(eh.get(i,0)).subs({r:r0,th:0}))
        b=sp.simplify(sp.sympify(ae.get(i,0)).subs({r:r0,th:0}))
        x=sp.Rational(str(cur["EH"].get((i,0),F(0))))
        y=sp.expand(expected_ae.get(i,0))
        if sp.simplify(a-x)!=0 or sp.simplify(b-y)!=0:
            errors.append(i)
    checks[f"previous_DE7_spherical_case{case}_{mode}"]=not errors
    print("[regression]",case,mode,errors,flush=True)
    return case,mode,checks,errors

def spherical_regression(checks):
    from multiprocessing import Pool
    tasks=[(case,mode) for case in (0,1) for mode in ("orig","tilde","naive")]
    with Pool(processes=min(6,len(tasks))) as pool:
        outputs=pool.map(_regression_worker,tasks)
    result={}
    for case,mode,ck,errors in outputs:
        checks.update(ck)
        result[f"case{case}_{mode}"]={"mismatched_v_orders":errors}
    return result

def linear_unshifted(g):
    A,D,B,C,s,r,th=g["symbols"]
    e=sp.symbols("eps2",real=True)
    N,L,H0,H2,K=[sp.Function(n)(r) for n in ("N","L","H0","H2","K_RW")]
    P2=(3*sp.cos(th)**2-1)/2
    sub={A:N**2*(1+e*H0*P2),D:L**2*(1+e*H2*P2),
         B:r**2*(1+e*K*P2),C:r**2*sp.sin(th)**2*(1+e*K*P2),s:0}
    RR=g["R4"].subs(sub).doit()
    st=sp.sin(th)
    vol=N*L*r**2*st*sp.sqrt((1+e*H0*P2)*(1+e*H2*P2))*(1+e*K*P2)
    R0=RR.subs(e,0).doit()
    R1=sp.diff(RR,e).subs(e,0).doit()
    v0=N*L*r**2
    v1=P2*(H0/2+H2/2+K)
    mu,sn=sp.symbols("mu sn")
    def reduce_trig(poly):
        poly=sp.Poly(sp.expand(poly),sn)
        out=sp.Integer(0)
        for (k,),co in poly.terms():
            out+=co*(1-mu**2)**(k//2)*sn**(k%2)
        return sp.expand(out)
    def clean(x):
        num,den=sp.fraction(sp.cancel(x.doit()))
        tr={sp.sin(th):sn,sp.cos(th):mu}
        num=num.xreplace(tr); den=den.xreplace(tr)
        return sp.factor(sp.cancel(reduce_trig(num)/reduce_trig(den))).subs(
            {mu:sp.cos(th),sn:sp.sin(th)})
    z0=clean(v0*R0)
    z1=clean(v0*(R1+v1*R0))
    ratio=sp.cancel(z1/P2)
    independent=not ratio.has(th)
    return dict(
        spherical_over_sin=str(z0),
        linear_l2_over_sin=str(z1),
        linear_l2_proportional_to_P2=bool(independent)), (z0,z1,N,L,H0,H2,K,r,th)

def integrated_shift():
    r,mu,v,e=sp.symbols("r mu v eps2",real=True)
    N=sp.Function("N",positive=True)(r)
    L=sp.Function("L",positive=True)(r)
    H0,H2,A1,A3=[sp.Function(n)(r) for n in ("H0","H2","A1","A3")]
    P2=(3*mu**2-1)/2
    P3=(5*mu**3-3*mu)/2
    sr=sp.diff(A1,r)*v+sp.diff(A3,r)*v**3*sp.diff(P3,mu)
    dens=N**3/(2*L)*(1-mu**2)*sr**2*(1+e*P2*(3*H0-H2)/2)
    integrated=sp.expand(sp.integrate(sp.expand(dens),(mu,-1,1)))
    return {f"v{k}_e{j}":str(sp.factor(integrated.coeff(v,k).coeff(e,j)))
            for k in range(7) for j in range(2)
            if integrated.coeff(v,k).coeff(e,j)!=0}

def main():
    m5d=json.loads((ROOT/"inputs"/"m5d_reference_star_v1_1.json").read_text(encoding="utf-8"))
    checks={}
    g=generic()
    checks["generic_EH_decomposition"]=g["residual"]=="0"
    checks["generic_shift_two_form_invariance"]=g["form_residual"]=="0"
    checks["generic_metric_transformation"]=g["transform_zero"]
    A,D,B,C,sh,r,th=g["symbols"]

    linear,lin_objects=linear_unshifted(g)
    checks["linear_unshifted_EH_integrates_to_zero_over_sphere"]=linear["linear_l2_proportional_to_P2"]
    print("[symbolic] generic decomposition",flush=True)

    na,_=symbolic_naive.compute("naive")
    nt,sy=symbolic_naive.compute("tilde")
    vol0=sp.sqrt(A*D*B*C)
    naive_scalar={}
    for k in range(7):
        q=sp.cancel(sp.expand((na.d.get(k,0)-nt.d.get(k,0))/vol0))
        if q!=0:
            naive_scalar[k]=q
    checks["generic_naive_EH_no_remainder_below_weight4"]=all(k>=4 for k in naive_scalar)
    print("[symbolic] naive remainders",flush=True)

    cases={}
    for case in (0,1):
        base={}
        for sector in ("all","none","H0","H2","KRW"):
            objs={mode:geo.build(case,mode,sector=sector) for mode in ("orig","tilde","naive")}
            cur={mode:geo.curvature(obj) for mode,obj in objs.items()}
            label=f"case{case}_{sector}"
            for mode in cur:
                checks[f"{label}_{mode}_inverse"]=not cur[mode]["inverse_error"]
            for mode in ("orig","tilde"):
                checks[f"{label}_{mode}_aether_norm"]=not cur[mode]["norm"]
            for key in KEYS:
                checks[f"{label}_consistent_{key}"]=cur["orig"][key]==cur["tilde"][key]
            rem={key:diff(cur["naive"][key],cur["orig"][key]) for key in KEYS}
            checks[f"{label}_naive_EH_detected"]=bool(rem["EH"])
            checks[f"{label}_transformed_angular_components"]=all(cur["tilde"]["mixing"].values())
            base[sector]=(objs,cur,rem)
            cases[label]=dict(
                original={k:enc(cur["orig"][k]) for k in KEYS},
                consistent_difference={k:enc(diff(cur["tilde"][k],cur["orig"][k])) for k in KEYS},
                naive_difference={k:enc(rem[k]) for k in KEYS},
                naive_aether_norm_plus_one=enc(cur["naive"]["norm"]))

        ok=True
        for key in KEYS:
            for which in ("original","naive"):
                def get(sector):
                    objs,cur,rem=base[sector]
                    return cur["orig"][key] if which=="original" else rem[key]
                expected=get("none")
                for sector in ("H0","H2","KRW"):
                    expected=add(expected,diff(get(sector),get("none")))
                if expected!=get("all"):
                    ok=False
        checks[f"case{case}_l2_sector_superposition"]=ok

        o=base["all"][0]["orig"]; f=o["fields"]
        mapping={A:f["A"],D:f["L2s"],B:f["B"],C:f["C"]}
        scalar=evaluate(g["R4"],{**mapping,sh:f["sh"]},case)
        checks[f"case{case}_symbolic_vs_jet_original_EH"]=mul(scalar,o["vol"].point())==base["all"][1]["orig"]["EH"]
        st=f["sh"]-f["Cth"]
        acc={}
        for k,q in naive_scalar.items():
            acc=add(acc,evaluate(q,{**mapping,sh:st,sy["c"]:f["Cr"]},case))
        checks[f"case{case}_symbolic_vs_jet_naive_EH"]=mul(acc,o["vol"].point())==base["all"][2]["EH"]
        print("[exact jets]",case,flush=True)

    regression=spherical_regression(checks)
    normalized=aether_v8.run()
    checks.update({"aether_"+k:v for k,v in normalized.pop("checks").items()})
    level2=level2_bulk.run()
    checks.update(level2.pop("checks"))
    import level2_crosscheck
    temporary=dict(level2)
    temporary["_base"]={i:cases[f"case{i}_none"]["original"] for i in (0,1)}
    separate,separate_checks=level2_crosscheck.run(temporary)
    level2["separate_numerical_crosscheck"]=separate
    checks.update(separate_checks)
    print("[level 2] done",flush=True)
    hp=high_precision.run(m5d)
    checks.update({"boundary_"+k:v for k,v in hp.pop("checks").items()})

    # Schwarzschild and flat-space limiting cases of the direct curvature implementation.
    checks.update(limiting_cases())

    g03=m5d["g03_acceptance"]
    input_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in sorted((ROOT/"inputs").iterdir()) if p.is_file()}
    result=dict(
        version="1.1",date="2026-12-31",
        author="Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)",
        license="CC BY-NC 4.0",
        scope=dict(de6="partially carried out, not closed",de7="partially carried out, not closed",
                   branch_selection=False,ranking=False,new_D_number=False,
                   role="internal control, not external independent validation"),
        conventions=dict(
            density="Each stored bulk density includes sin(theta). I1-I4 are density-weighted aether invariants; K_ae=-c1*I1-c2*I2-c3*I3+c4*I4.",
            level1_aether="Contravariant spatial components are those of the spherical DE7 calculation; the temporal component is determined by normalization on the perturbed metric.",
            naive_aether="The naive metric uses the same transformed aether vector as the consistent transformed metric, matching DE7 v1.1; its normalization defect is recorded.",
            coefficient_keys="vN_eM denotes the coefficient of v**N * eps2**M; vN_sM denotes v**N * s**M.",
            test_fields="Off-shell test profiles, not derived stellar shift or perturbation profiles."),
        generic_EH=dict(
            decomposition="sqrt(-g)*R[g] = sqrt(-g)*R3[h] - 2*partial_a(sqrt(h)*h**ab*partial_b(sqrt(A))) + sqrt(-g)*A*(partial_r(s))**2/(2*D*B)",
            EH_shift_spherical=g["EH_shift_spherical"],
            EH_shift_l2_linear=g["EH_shift_l2_linear"],
            unshifted=linear,
            integrated_shift_dmu=integrated_shift(),
            naive_scalar_remainders_div_volume={f"weight{k}":str(v) for k,v in naive_scalar.items()},
            naive_definition="s = transformed shift A1*Q1*v+(A3-chi)*Q3*v**3; c=chi'(r)*P3*v**3. Multiply by the consistent volume and truncate through v**6."),
        level1=cases,
        spherical_regression=regression,
        aether_normalization=normalized,
        level2=level2,
        high_precision_boundary=hp,
        inherited_g03=g03,
        input_sha256=input_hashes,
        checks={k:bool(v) for k,v in checks.items()})
    out=ROOT/"results"/"de7_l2_bulk.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    failed=[k for k,v in checks.items() if not v]
    print(f"[compute] checks: {len(checks)-len(failed)}/{len(checks)}; failed: {failed}",flush=True)
    if failed:return 1
    return 0 if g03["overall_g03_pass"] else 2

def limiting_cases():
    from jets import J,var
    out={}
    r0=F(3)
    r=var(p=1)+r0
    # Flat space and Schwarzschild at r=3; 2M=5/3 gives A=4/9.
    sin=J({(0,0,0,0):F(4,5),(0,0,0,1):F(3,5),(0,0,0,2):F(-2,5)})
    for name,mass2 in (("flat",F(0)),("schwarzschild",F(5,3))):
        fa=1-mass2/r
        g=[[J() for _ in range(4)] for _ in range(4)]
        gi=[[J() for _ in range(4)] for _ in range(4)]
        diag=[-fa,fa.inv(),r*r,r*r*sin*sin]
        # fa(3)=4/9 for Schwarzschild.
        for i in range(4):
            g[i][i]=diag[i]
            gi[i][i]=diag[i].inv()
        vol=r*r*sin
        u=[fa.sqrt().inv(),J(),J(),J()]
        c=geo.curvature(dict(g=g,gi=gi,u=u,vol=vol))
        out[f"limiting_{name}_EH_zero"]=not bool(c["EH"])
        expected_ghy=fa*r*r*sin*( (fa.diff(1)/2)/fa + 2/r )
        out[f"limiting_{name}_GHY"]=c["GHY"]==expected_ghy.point()
        out[f"limiting_{name}_norm"]=not bool(c["norm"])
    return out

if __name__=="__main__":
    raise SystemExit(main())
