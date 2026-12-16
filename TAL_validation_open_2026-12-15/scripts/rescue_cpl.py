#!/usr/bin/env python3
"""rescue_cpl.py - coupling models of the rescue study (/workspace/tal_rescue_route2_2026-12-15, r2ext.py / admix_sym.py),
ported to the O(Omega^4) code o4_route2.py.

  tal    : S = int sqrt(-g) [ -(d phi)^2 / (8 pi x) + phi J ],  J = (eps + p) gamma^2 - p
  admix  : matter metric e^{-2 a phi} [ g + (1 - e^{-2 b phi}) u u ], a/b = ab.  To first order in phi:
           J_ad = c0 (eps - 3 fr p) + kT (eps + p)(gamma^2 - 1),  kinetic term with x' = x / c0,
           fr = ab/(1+ab), kT = 1/(1+2ab), kS = 1/(1+ab), c0 = (1+ab)/(1+2ab)
           -> static source x (eps - 3 fr p), response to the TAL-type (aether) source x kS, phi11 cross terms kT kS
           (the same couplings as r2ext.py: TAL density scaled by kT, phi11 by kS, phi02 source (dedp - 3 fr)(eps+p)p2 + ...).
  gal    : cubic galileon S_phi = int sqrt(-g) (X + k X box phi) / alphaY, alphaY = 4 pi x, X = -1/2 (d phi)^2,
           k = -3 / (8 alphaY rho_V)  (rho_V in g/cm^3 converted to km^-2 with G/c^2, as in r2ext.py).
           Static background from the flux equation (healthy branch):
           phi0' = 2 (Y/a) / (1 + sqrt(1 + 4 K Y/a)),  a = r^2 e^{(nu-lam)/2},  K = k e^{-lam} (nu'/2 + 2/r),
           Y = flux of the TAL source (Y = -4 pi x int vol eps), Vainshtein radius r_V = (3 M / (4 pi rho_V))^{1/3}.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math
import numpy as np
from scipy.integrate import solve_ivp
PI = math.pi
GCC_TO_KM2 = 6.67430e-11 / 2.99792458e8 ** 2 * 1e3 * 1e6      # 1 g/cm^3 -> km^-2 (G rho / c^2), as in r2ext.py

def gal_k(rhoV, x):
    return -3.0 / (8 * 4 * PI * x * rhoV * GCC_TO_KM2)

def couplings(mode, par, x):
    if mode == "admix":
        ab = float(par)
        return dict(c0=(1 + ab) / (1 + 2 * ab), fr=ab / (1 + ab), kT=1 / (1 + 2 * ab), kS=1 / (1 + ab), kgal=0.0)
    if mode == "gal":
        return dict(c0=1.0, fr=0.0, kT=1.0, kS=1.0, kgal=gal_k(float(par), x))
    if mode == "tal":
        return dict(c0=1.0, fr=0.0, kT=1.0, kS=1.0, kgal=0.0)
    raise ValueError(mode)

def r_vainshtein(st, rhoV):
    return (3 * st.M / (4 * PI * rhoV * GCC_TO_KM2)) ** (1 / 3)

class Phi0:
    """static scalar phi0, phi0', phi0'' of the model on arbitrary radii (st = ind_background.Star)."""
    def __init__(self, st, mode="tal", par=0.0):
        self.st, self.mode = st, mode; x = st.x; cp = couplings(mode, par, x); self.cp = cp
        self.fr, self.k = cp["fr"], cp["kgal"]
        st._scalar() if not hasattr(st, "_sc") else None
        if self.fr != 0.0:      # admixture: flux of the source x (eps - 3 fr p)
            fr = self.fr
            def rhs(r, y):
                nu, nu1, lam, lam1, e, p, _ = st.bg(r)
                return [-4 * PI * x * r * r * math.exp((nu + lam) / 2) * (e - 3 * fr * p), y[0] * math.exp((lam - nu) / 2) / (r * r)]
            ec, pc = st.E(st.pc)[0], st.pc
            s = solve_ivp(rhs, [st.r0, st.R], [-4 * PI * x * (ec - 3 * fr * pc) * st.r0 ** 3 / 3, 0.0], method="LSODA", rtol=1e-12, atol=1e-25, dense_output=True)
            self.sc = s; self.YR = s.y[0, -1]
            self.shift = self.YR / (2 * st.M) * math.log(1 - 2 * st.C) - s.y[1, -1]
        else:
            self.sc = st._sc; self.YR = st.YR; self.shift = st._phi_shift
        if self.k != 0.0:
            self.rV = r_vainshtein(st, par); self.rmax = 1e6 * max(self.rV, st.R)
            umax, umin = math.log(self.rmax), math.log(st.r0)
            f = 1 - 2 * st.M / self.rmax; ph_far = self.YR / (2 * st.M) * math.log(f)
            s = solve_ivp(lambda u, y: [math.exp(u) * self.d1(math.exp(u))], [umax, umin], [ph_far], method="LSODA", rtol=1e-12, atol=1e-30, dense_output=True)
            self.gsol = s
        else:
            self.rV = 0.0
    def Y(self, r):
        if r >= self.st.R: return self.YR, 0.0
        r_ = max(r, self.st.r0); nu, nu1, lam, lam1, e, p, _ = self.st.bg(r_)
        return float(self.sc.sol(r_)[0]), -4 * PI * self.st.x * r_ * r_ * math.exp((nu + lam) / 2) * (e - 3 * self.fr * p)
    def d1(self, r):
        st = self.st; r_ = max(r, st.r0); nu, nu1, lam, lam1 = st.bg(r_)[:4]
        ys = self.Y(r_)[0] * math.exp((lam - nu) / 2) / (r_ * r_)
        if self.k == 0.0: return ys
        K = self.k * math.exp(-lam) * (nu1 / 2 + 2 / r_); disc = 1 + 4 * K * ys
        assert disc > 0, "galileon: no healthy-branch solution"
        return 2 * ys / (1 + math.sqrt(disc))
    def d2(self, r):
        st = self.st; r_ = max(r, st.r0)
        if self.k == 0.0:
            nu, nu1, lam, lam1 = st.bg(r_)[:4]; Y, Y1 = self.Y(r_); e_ = math.exp((lam - nu) / 2) / (r_ * r_)
            return Y1 * e_ + Y * e_ * ((lam1 - nu1) / 2 - 2 / r_)
        h = 1e-5 * r_
        if r_ < st.R < r_ + h: return (self.d1(r_) - self.d1(r_ - h)) / h
        if r_ - h < st.R <= r_: return (self.d1(r_ + h) - self.d1(r_)) / h
        return (self.d1(r_ + h) - self.d1(r_ - h)) / (2 * h)
    def val(self, r):
        st = self.st
        if self.k != 0.0: return float(self.gsol.sol(math.log(max(r, st.r0)))[0])
        if r >= st.R: return self.YR / (2 * st.M) * math.log(1 - 2 * st.M / r)
        return float(self.sc.sol(max(r, st.r0))[1]) + self.shift
    def arrays(self, rr):
        return (np.array([self.val(r) for r in rr]), np.array([self.d1(r) for r in rr]), np.array([self.d2(r) for r in rr]))
