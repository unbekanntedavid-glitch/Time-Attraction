#!/usr/bin/env python3
"""rescue_core.py - shared helpers for the TAL alpha2-hat rescue study (2026-12-14).
Reuses the validated solvers of the package root (parent folder) (sp_core, sigma_prime, gaps_2026-12-14/stab.py,
gaps_scan.a2hat) read-only. Geometric units G = c = 1, lengths in km inside the solver; SI / cgs only for reported numbers.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math, os, sys, json
import numpy as np
TOP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, "gaps_2026-12-14"))
import sigma_prime as SPm, sp_core as S, stab
from gaps_scan import a2hat, cp, BENCH_NEW
PI = math.pi
X_B = SPm.X_B; ALPHA_Y = SPm.ALPHA_Y
EOS = ["SLy", "APR4", "T1", "T2", "MPA1", "H4"]; MASSES = [1.2, 1.4, 1.6, 2.0]
BOUND = 1.6e-9; BOUND_ORB = 1.8e-4
CPL = cp(BENCH_NEW["c14"], BENCH_NEW["c2"], BENCH_NEW["c1"])
GCC_TO_KM2 = 6.67430e-11 / 2.99792458e8 ** 2 * 1e3 * 1e6      # 1 g/cm^3 -> km^-2 (G rho / c^2)
_L = {}
def L():
    if not _L:
        _L["L"] = SPm.sym()["L"]
    return _L["L"]

def star(e, m):
    st = S.StarEOS(SPm.make_eos(e), m, ALPHA_Y, name=e); st.E = SPm.make_eos(e); return st

class PhiStar:
    """Same GR background as st, interior scalar replaced by phi_fn(r) (r in km, interior only).
    The TAL density in sp_core uses only the interior phi (the TAL term carries eps + p)."""
    def __init__(self, st, phi_fn):
        self.__dict__.update({k: v for k, v in st.__dict__.items()})
        self._st = st; self._phi = phi_fn
    def fields(self, r):
        out = list(self._st.fields(r)); r = np.asarray(r, float); ins = r <= self.R
        ph = np.array(out[6], float, copy=True)
        if ins.any():
            ph[ins] = self._phi(np.clip(r[ins], self.r_start, self.R))
        out[6] = ph; return out

def interior(st, n=20001):
    """dense interior grid: r, m, nu, nu1, lam, lam1, eps, p, phi_lin, y (linear scalar flux r^2 e^{(nu-lam)/2} phi')."""
    r = np.geomspace(st.r_start, st.R, n)
    nu, nu1, lam, lam1, eps, p, ph = st.fields(r)
    so = st.sol.sol(r); m = so[0]
    y = math.sqrt(1 - 2 * st.C) * so[2]
    return dict(r=r, m=m, nu=nu, nu1=nu1, lam=lam, lam1=lam1, eps=eps, p=p, phi=ph, y=y)

def solve(stx, cplx=None, kT=1.0, N=1600):
    """Ritz/FEM sigma, sigma' with r_out Richardson (stab.fem_rich, validated to 1e-4 against shooting)."""
    return stab.fem_rich(stx, L(), cplx or CPL, kT, N)

def a2(res, m, cpl=None):
    c = BENCH_NEW if cpl is None else cpl
    return a2hat(res["sigma"], res["sigma_prime"], m, c["c14"], c["c2"], c["c1"])

def sha256(path):
    import hashlib
    h = hashlib.sha256(); h.update(open(path, "rb").read()); return h.hexdigest()
