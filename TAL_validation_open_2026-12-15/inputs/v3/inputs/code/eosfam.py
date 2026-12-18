#!/usr/bin/env python3
"""Equation-of-state families for the TAL neutron-star degeneracy study (2026-12-03).

All EOSs are piecewise polytropes (PP) on top of the fixed four-piece SLy crust of
Read et al. 2009 (PRD 79, 124032, arXiv:0812.2163, Table II), in the exact array convention of
sources/stellar_tal_v21.py (rho in g cm^-3, p/c^2 in g cm^-3, CONV -> km^-2 with G_lab),
so that the SAME object can be used by (i) the coupled TAL solver (code/model.py),
(ii) the radial-pulsation solver (code/pulsation.py, Gamma taken from the piece index) and
(iii) the fast GR solver (code/fastgr.c).

Families
  READ4 : Read et al. 4-parameter family theta = (log10 p1 [dyn cm^-2] at 10^14.7 g cm^-3, G1, G2, G3),
          dividing densities 10^14.7 and 10^15 g cm^-3 (Read Table III parameters for SLy, AP4=APR4, MPA1).
  EFT6  : flexible family with a nuclear-theory low-density part (declared in notes/model_branch_EN.md):
          theta = (alpha, G1..G5).
          * crust (SLy, fixed) up to a match density rho_m;
          * piece 0 is the single power law through (rho_a, P_a(alpha)) and (rho_C, P_C(alpha)), with
            rho_a = rho(0.5792 n0), rho_C = rho(1.1 n0) from the chiral-EFT table of Hebeler et al. 2013
            (ApJ 773, 11; arXiv:1303.4662) and log P_X(alpha) = (1-alpha) log P_lo,X + alpha log P_hi,X;
            rho_m is where it meets the crust;
          * core pieces with Gamma_j on [rho_C,10^14.7], [10^14.7,10^14.9], [10^14.9,10^15.1],
            [10^15.1,10^15.3], [>10^15.3].
          Admissibility (checked, never silently relaxed): band membership at every table row in
          [rho_a, rho_C] (tolerance 1e-3, table rounding), c_s^2 <= 1 up to the centre of the maximum-mass
          star, M_max >= 2.0 Msun (observable mass, see notes), 1.05 <= Gamma_j <= 9.
(c) 2026 Szabolcsi David, ORCID 0009-0005-6300-074X; CC BY-NC 4.0 International.
"""
import json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
G=6.67430e-11; C=299792458.; MS=1.988409870698051e30
GM=G*MS/C**2/1000.          # km (G_lab Msun/c^2); numerically = IAU nominal (GM)sun/c^2 to 2e-6 rel.
CONV=G/C**2*1e9             # g cm^-3 -> km^-2
CCGS=(C*100.)**2
# Read et al. 2009 Table II (SLy crust), verified against the arXiv source (data/provenance/literature_sources)
CRUST_G=np.array([1.58425,1.28733,.62223,1.35692])
CRUST_B=np.array([2.44034e7,3.78358e11,2.62780e12])
CRUST_K0=6.80110e-9
# Read et al. 2009 Table III best-fit parameters (log10 p1, G1, G2, G3), verified against the arXiv source
READ_TABLE={'SLy':(34.384,3.005,2.988,2.851),'APR4':(34.269,2.830,3.445,3.348),'MPA1':(34.495,3.446,3.572,2.887),'H4':(34.669,2.909,2.246,2.144)}
# Published comparison values (Read Table III: tabulated-EOS value and fit deviation in %)
READ_OBS={'SLy':dict(Mmax=2.049,dMmax=0.02,R14=11.736,dR14=-0.21),'APR4':dict(Mmax=2.213,dMmax=-1.08,R14=11.428,dR14=-0.90),
          'MPA1':dict(Mmax=2.461,dMmax=-0.16,R14=12.473,dR14=-0.26),'H4':dict(Mmax=2.032,dMmax=-0.85,R14=13.774,dR14=1.34)}

def crust_k():
 kc=[CRUST_K0]
 for i,b in enumerate(CRUST_B):kc.append(kc[-1]*b**(CRUST_G[i]-CRUST_G[i+1]))
 return np.array(kc)

class PP:
 """Generic piecewise polytrope with the stellar_tal_v21.EOS interface (b, g, k, a, hb, at, h_of_rho, h_causal)."""
 def __init__(self,b,g,k,name='PP'):
  self.name=name;self.b=np.asarray(b,float);self.g=np.asarray(g,float);self.k=np.asarray(k,float)
  n=len(self.g);assert len(self.b)==n-1 and len(self.k)==n
  if np.any(np.diff(self.b)<=0):raise ValueError('dividing densities not increasing')
  if np.any(np.abs(self.g-1.0)<1e-9):raise ValueError('Gamma = 1 not representable')
  self.a=np.zeros(n)
  for i,bb in enumerate(self.b):
   self.a[i+1]=self.a[i]+self.k[i]*bb**(self.g[i]-1)/(self.g[i]-1)-self.k[i+1]*bb**(self.g[i+1]-1)/(self.g[i+1]-1)
  self.hb=np.log(1+self.a[:-1]+self.g[:-1]/(self.g[:-1]-1)*self.k[:-1]*self.b**(self.g[:-1]-1))
  if np.any(np.diff(self.hb)<=0):raise ValueError('enthalpy boundaries not increasing')
 def h_of_rho(self,rho):
  i=np.searchsorted(self.b,rho)
  return np.log(1+self.a[i]+self.g[i]/(self.g[i]-1)*self.k[i]*rho**(self.g[i]-1))
 def at(self,h):
  h=np.maximum(h,1e-14)
  i=np.searchsorted(self.hb,h);g=self.g[i];k=self.k[i];a=self.a[i]
  rho=((np.expm1(h)-a)*(g-1)/(g*k))**(1/(g-1))
  p=k*rho**g;e=(1+a)*rho+p/(g-1)
  return e*CONV,p*CONV,rho,g*p/(e+p)
 def p_of_rho(self,rho):
  """pressure in dyn cm^-2 at rest-mass density rho [g cm^-3]."""
  i=np.searchsorted(self.b,rho);return self.k[i]*rho**self.g[i]*CCGS
 def cs2_of_rho(self,rho):
  return self.at(self.h_of_rho(rho))[3]
 def max_cs2_below_h(self,hc):
  """max c_s^2 on [0,hc]; c_s^2 is monotone inside each polytropic piece, so piece tops + hc suffice."""
  hs=[h for h in self.hb if h<hc]+[hc]
  vals=[]
  for h in hs:
   i=int(np.searchsorted(self.hb,h))
   e,p,rho,_=self.at(h);vals.append(self.g[i]*p/(e+p))
  return float(max(vals))
 def h_causal(self,lo=5.,hi=16.5,n=20001):
  lr=np.linspace(lo,hi,n);hh=self.h_of_rho(10**lr);cs=self.at(hh)[3];k=np.flatnonzero(cs>1.)
  return float(hh[k[0]]) if k.size else np.nan

def read4(theta,name='READ4'):
 lp,g1,g2,g3=theta
 kc=crust_k();k1=10**lp/CCGS/(10**14.7)**g1
 match=(kc[-1]/k1)**(1/(g1-CRUST_G[-1]))
 if not (CRUST_B[-1]<match<10**14.7):raise ValueError('READ4 crust match outside range')
 b=np.r_[CRUST_B,match,10**14.7,1e15];g=np.r_[CRUST_G,g1,g2,g3]
 k=np.r_[kc,k1,k1*(10**14.7)**(g1-g2),k1*(10**14.7)**(g1-g2)*(1e15)**(g2-g3)]
 return PP(b,g,k,name)

def read_named(name):return read4(READ_TABLE[name],name)

# ---------------- chiral-EFT band (Hebeler et al. 2013, appendix table, soft/stiff columns) -------------
_BAND=None
def band():
 global _BAND
 if _BAND is None:
  d=json.loads((ROOT/'data/raw/eft_band_hebeler2013_from_prior_package.json').read_text())
  rows=d['rows'];rho=np.array([r['rho_gcc'] for r in rows]);plo=np.array([r['P_lo_Pa'] for r in rows])*10.;phi=np.array([r['P_hi_Pa'] for r in rows])*10.
  _BAND=dict(rho=rho,plo=plo,phi=phi,n=np.array([r['n_over_n0'] for r in rows]))   # pressures in dyn cm^-2
 return _BAND

EFT_NODES=np.array([14.7,14.9,15.1,15.3])
def eft6(theta,name='EFT6'):
 al,g1,g2,g3,g4,g5=theta
 B=band();ra,rc=B['rho'][0],B['rho'][-1]
 pa=np.exp((1-al)*np.log(B['plo'][0])+al*np.log(B['phi'][0]))/CCGS
 pc=np.exp((1-al)*np.log(B['plo'][-1])+al*np.log(B['phi'][-1]))/CCGS
 g0=np.log(pc/pa)/np.log(rc/ra);k0=pc/rc**g0
 kc=crust_k()
 match=(kc[-1]/k0)**(1/(g0-CRUST_G[-1]))
 if not (CRUST_B[-1]<match<ra):raise ValueError('EFT6 crust match outside (rho_crust, rho_a)')
 gs=[g1,g2,g3,g4,g5];divs=np.r_[rc,10**EFT_NODES]
 b=np.r_[CRUST_B,match,divs];g=np.r_[CRUST_G,g0,gs]
 ks=[k0];kk=k0;gprev=g0
 for d,gn in zip(divs,gs):
  kk=kk*d**(gprev-gn);ks.append(kk);gprev=gn
 k=np.r_[kc,ks]
 return PP(b,g,k,name)

def band_check(eos,tol=1e-3):
 """returns (ok, min margin) : P must lie in [P_lo(1-tol), P_hi(1+tol)] at every table row (all rows lie in [rho_a, rho_C])."""
 B=band();p=eos.p_of_rho(B['rho'])
 lo=p/B['plo']-1+tol;hi=1+tol-p/B['phi']
 m=float(min(lo.min(),hi.min()));return m>=0,m

def make(fam,theta,name=None):
 if fam=='READ4':return read4(theta,name or 'READ4')
 if fam=='EFT6':return eft6(theta,name or 'EFT6')
 raise ValueError(fam)

EFT6_BOUNDS=np.array([[0.,1.],[1.05,9.],[1.05,9.],[1.05,9.],[1.05,9.],[1.05,9.]])

# ---------------- admissibility and prior sampling ----------------
M_MAX_FLOOR=2.0
CS2_MAX=1.0
def admissible(fam,theta,fg=None):
 """dict(ok, why, M_max, hc_max, cs2max, band_margin). Uses the fast GR solver (observable mass; in TAL the EOS factor
 G*/G_lab changes M_max by <= 2e-4 relative, which is checked separately for the TAL truths)."""
 if fg is None:
  import fastgr as fg
 try:
  e=make(fam,theta)
 except ValueError as ex:return dict(ok=False,why=str(ex))
 if fam=='EFT6':
  th=np.asarray(theta,float)
  if np.any(th<EFT6_BOUNDS[:,0])or np.any(th>EFT6_BOUNDS[:,1]):return dict(ok=False,why='bounds')
 if fam=='EFT10':
  th=np.asarray(theta,float)
  if np.any(th<EFT10_BOUNDS[:,0])or np.any(th>EFT10_BOUNDS[:,1]):return dict(ok=False,why='bounds')
 bok,bm=band_check(e) if fam in ('EFT6','EFT10') else (True,np.nan)
 ev=fg.evaluate(e,[1.0])
 cs=e.max_cs2_below_h(ev['hc_max'])
 ok=bok and ev['M_max']>=M_MAX_FLOOR and cs<=CS2_MAX
 why='' if ok else ('band ' if not bok else '')+('Mmax ' if ev['M_max']<M_MAX_FLOOR else '')+('acausal' if cs>CS2_MAX else '')
 return dict(ok=bool(ok),why=why,M_max=float(ev['M_max']),hc_max=float(ev['hc_max']),cs2max=float(cs),band_margin=float(bm))

def sample_prior(fam,n,rng,gmax=6.0,max_tries=200000):
 """Uniform draws in (alpha, Gammas in [1.05,gmax]) kept only if admissible."""
 out=[];tries=0
 nb={'EFT6':5,'EFT10':9}[fam]
 while len(out)<n and tries<max_tries:
  tries+=1;th=np.r_[rng.uniform(0,1),rng.uniform(1.05,gmax,nb)]
  ad=admissible(fam,th)
  if ad['ok']:out.append((th,ad))
 return out,tries

# ---------------- richer family EFT10 (robustness of the degeneracy verdict) ----------------
EFT10_NODES=np.array([14.6,14.7,14.8,14.9,15.0,15.1,15.2,15.3])
EFT10_BOUNDS=np.array([[0.,1.]]+[[1.05,9.]]*9)
def eft10(theta,name='EFT10'):
 """Same low-density part as EFT6; 9 core Gammas on 0.1-dex pieces from rho_C to 10^15.3 (top piece open)."""
 al=theta[0];gs=list(theta[1:])
 B=band();ra,rc=B['rho'][0],B['rho'][-1]
 pa=np.exp((1-al)*np.log(B['plo'][0])+al*np.log(B['phi'][0]))/CCGS
 pc=np.exp((1-al)*np.log(B['plo'][-1])+al*np.log(B['phi'][-1]))/CCGS
 g0=np.log(pc/pa)/np.log(rc/ra);k0=pc/rc**g0
 kc=crust_k();match=(kc[-1]/k0)**(1/(g0-CRUST_G[-1]))
 if not (CRUST_B[-1]<match<ra):raise ValueError('EFT10 crust match outside (rho_crust, rho_a)')
 divs=np.r_[rc,10**EFT10_NODES]
 b=np.r_[CRUST_B,match,divs];g=np.r_[CRUST_G,g0,gs]
 ks=[k0];kk=k0;gprev=g0
 for d,gn in zip(divs,gs):
  kk=kk*d**(gprev-gn);ks.append(kk);gprev=gn
 return PP(b,g,np.r_[kc,ks],name)
def eft6_as_eft10(theta6):
 """exact embedding of an EFT6 member in EFT10 (EFT6 nodes 14.7, 14.9, 15.1, 15.3 are EFT10 nodes)."""
 al,g1,g2,g3,g4,g5=theta6
 # EFT10 pieces: [rc,14.6],[14.6,14.7],[14.7,14.8],[14.8,14.9],[14.9,15.0],[15.0,15.1],[15.1,15.2],[15.2,15.3],[>15.3]
 return np.array([al,g1,g1,g2,g2,g3,g3,g4,g4,g5])
_make_old=make
def make(fam,theta,name=None):
 if fam=='EFT10':return eft10(theta,name or 'EFT10')
 return _make_old(fam,theta,name)
