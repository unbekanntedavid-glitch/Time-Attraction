#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""KA-2 level 2: bulk response on the previously used extended metric, truncated at s^2."""
from fractions import Fraction as F
from itertools import permutations
import jets
from jets import J, var, total
from geometry import R, build, mulmm, curvature

class second_parameter_order:
    def __init__(self,n):
        self.n=n
    def __enter__(self):
        self.old=jets.MAXE
        jets.MAXE=self.n
        jets.combine.cache_clear()
    def __exit__(self,exc_type,exc,tb):
        jets.MAXE=self.old
        jets.combine.cache_clear()
        return False

def determinant(g):
    out=J()
    for p in permutations(R):
        if any(not g[i][p[i]] for i in R):
            continue
        inv=sum(1 for i in R for j in range(i+1,4) if p[i]>p[j])
        term=g[0][p[0]]
        for i in range(1,4):
            term=term*g[i][p[i]]
        out=out+(term if inv%2==0 else -term)
    return out

def run_case(case,component):
    with second_parameter_order(2):
        base=build(case,mode="orig",sector="none")
        f=base["fields"]
        r=base["r"]; sn=base["sin"]
        cfg=3 if case==0 else 4
        x=r/cfg
        s=var(j=1)
        # c = cos(theta); recover from derivative: d(sin)/dtheta = cos,
        # but derivatives lose the highest spatial order. Determine cos from geometry construction.
        from geometry import linspace_fields
        c0=linspace_fields(case)
        cos=J({(0,0,0,0):c0["cc"],(0,0,0,1):-c0["sc"],(0,0,0,2):-c0["cc"]/2})
        P2=(3*cos*cos-1)/2
        P3=(5*cos**3-3*cos)/2

        # Dimensionally appropriate test variations.
        delta=r*r*P2*(F(1,3)+x/7)/4
        er=P3*(F(1,4)+x/9)/3
        erth=r*sn*(F(1,5)-x/11)/3
        active={
            "Delta_thth":(delta if component in ("Delta_thth","all") else J()),
            "eps_r":(er if component in ("eps_r","all") else J()),
            "eps_rth":(erth if component in ("eps_rth","all") else J()),
        }
        dt,er,erth=active["Delta_thth"],active["eps_r"],active["eps_rth"]
        g=[row[:] for row in base["g"]]
        g[0][1]=g[1][0]=g[0][1]+s*er
        g[1][2]=g[2][1]=g[1][2]+s*erth
        g[2][2]=g[2][2]+s*dt

        pert=[[g[i][j]-base["g"][i][j] for j in R] for i in R]
        X=mulmm(base["gi"],pert)
        term=[row[:] for row in base["gi"]]
        gi=[row[:] for row in base["gi"]]
        for _ in range(2):
            term=mulmm(X,term)
            term=[[-z for z in row] for row in term]
            gi=[[gi[i][j]+term[i][j] for j in R] for i in R]
        vol=(-determinant(g)).sqrt()

        # Keep the original contravariant aether's r, theta, phi components.
        # Solve the quadratic g_{mu nu} u^mu u^nu + 1 = 0 for u^t,
        # choosing the future-directed root, through s^2.
        ur,uth=base["u"][1],base["u"][2]
        A=-g[0][0]
        lin=g[0][1]*ur+g[0][2]*uth
        spatial=g[1][1]*ur*ur+g[2][2]*uth*uth+2*g[1][2]*ur*uth
        ut=(lin+(lin*lin+A*(spatial+1)).sqrt())/A
        u=[ut,ur,uth,J()]
        out=curvature(dict(g=g,gi=gi,u=u,vol=vol))
        return out

def encode(d):
    return {f"v{i}_s{j}":str(d.get((i,j),F(0))) for i in range(7) for j in range(3) if d.get((i,j),F(0))}

def run():
    rows={}
    checks={}
    for case in (0,1):
        base=curvature(build(case,"orig",sector="none"))
        computed={}
        for comp in ("Delta_thth","eps_r","eps_rth","all"):
            c=run_case(case,comp)
            computed[comp]=c
            checks[f"level2_case{case}_{comp}_inverse"]=not c["inverse_error"]
            checks[f"level2_case{case}_{comp}_aether_norm"]=not bool(c["norm"])
            keys=("EH","I1","I2","I3","I4","GHY")
            checks[f"level2_case{case}_{comp}_s0_limit"]=all(
                {k:v for k,v in c[name].items() if k[1]==0}==base[name] for name in keys)
            delta={name:{k:c[name].get(k,F(0))-base[name].get(k,F(0))
                         for k in set(c[name])|set(base[name])
                         if c[name].get(k,F(0))-base[name].get(k,F(0))}
                   for name in keys}
            rows[f"case{case}_{comp}"]={name:encode(val) for name,val in delta.items()}
            checks[f"level2_case{case}_{comp}_bulk_response_nonzero"]=any(delta["EH"].values())
        # Linear responses must add; quadratic cross terms may differ.
        ok=True
        for name in ("EH","I1","I2","I3","I4","GHY"):
            for i in range(7):
                k=(i,1)
                total_i=sum(computed[c][name].get(k,F(0)) for c in ("Delta_thth","eps_r","eps_rth"))
                if total_i != computed["all"][name].get(k,F(0)):
                    ok=False
        checks[f"level2_case{case}_linear_superposition"]=ok
    return dict(
        scope="KA-2 level 2; spherical base (eps2=0), independent test variations of Delta_thth, eps_r and eps_rth; stored values are differences from the base. Quadratic coefficients are Taylor coefficients.",
        aether="Contravariant spatial components held fixed; temporal component solved for unit normalization.",
        differences=rows,checks=checks)

if __name__=="__main__":
    import time,json
    t=time.time()
    d=run()
    print(time.time()-t)
    print({k:v for k,v in d["checks"].items() if not v},len(d["checks"]))
    print(json.dumps(d["differences"]["case0_Delta_thth"],indent=1)[:2000])
