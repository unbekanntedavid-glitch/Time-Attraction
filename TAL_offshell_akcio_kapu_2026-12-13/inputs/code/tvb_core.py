#!/usr/bin/env python3
# SPDX-License-Identifier: CC-BY-NC-4.0
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X). Commercial use only with the author's permission.
"""Stellar-structure core for the TAL vs Brans-Dicke separation study (2026-12-13).

Three models, one solver family, one unit system (G = c = 1, km; masses in units of GM_KM = G Msun/c^2):
  GR       : Tolman-Oppenheimer-Volkoff star (enthalpy form, as in Step A), with tidal Love number (Hinderer 2008)
             and the Tolman integral P = 4 pi int p e^{(nu+lambda)/2} r^2 dr.
  BD/conf  : TAL branch II-Conf = Damour-Esposito-Farese with A(phi) = exp(a0 phi), beta0 = 0 (JFBD).  Matter couples
             to A^2 g: weight A^4 on (eps, p), scalar source A^4 (eps - 3p), baryon weight A^3.  This is the coupled
             solver of Step A (tal_pulsar_sensitivity.py, def_star), unchanged in its equations.
  TAL/fluid: TAL branch II-Fluid, matter Lagrangian L_m = -exp(-phi_TAL) eps(n) = -A eps(n) in the gravity frame.
             Weight A on (eps, p), scalar source A eps (no -3p), baryon weight 1.  Hydrostatics
             p' = -(eps + p)(nu'/2 + a0 psi), the same form as in II-Conf (derived in the report, Part 1).
phi is the canonical DEF field, phi = sqrt(4 pi / alpha_Y) phi_TAL, a0 = -sqrt(alpha_Y / 4 pi).
"""
import math, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
PI = math.pi

class Eos:
    """enthalpy -> (eps, p, rho, cs2) in km^-2 (eps, p, rho) for a piecewise polytrope of eosfam.PP."""
    def __init__(s, pp, conv): s.e = pp; s.conv = conv
    def at(s, h):
        e = s.e; h = max(h, 1e-14); i = int(np.searchsorted(e.hb, h)); g = e.g[i]; k = e.k[i]; a = e.a[i]
        rho = ((math.expm1(h) - a) * (g - 1) / (g * k)) ** (1 / (g - 1)); p = k * rho ** g; eps = (1 + a) * rho + p / (g - 1)
        return eps * s.conv, p * s.conv, rho * s.conv, g * p / (eps + p)

def love_k2(C, y):
    num = (8 * C ** 5 / 5) * (1 - 2 * C) ** 2 * (2 + 2 * C * (y - 1) - y)
    den = (2 * C * (6 - 3 * y + 3 * C * (5 * y - 8)) + 4 * C ** 3 * (13 - 11 * y + C * (3 * y - 2) + 2 * C * C * (1 + y))
           + 3 * (1 - 2 * C) ** 2 * (2 - y + 2 * C * (y - 1)) * math.log(1 - 2 * C))
    return num / den

def gr_star(E, hc, rtol=1e-12, dh0=1e-9, hs=1e-12):
    """returns dict(R, M, Mb, P, y, k2, Lam, C, z) ; GR TOV + Tolman integral + tidal y-equation, in enthalpy form."""
    ec, pc, rc, _ = E.at(hc); r0 = math.sqrt(3 * dh0 / (2 * PI * (ec + 3 * pc)))
    def f(h, Y):
        r, m, mb, I, y = Y; e, p, rho, cs2 = E.at(h)
        el = r / (r - 2 * m); nup = 2 * (m + 4 * PI * r ** 3 * p) / (r * (r - 2 * m))
        drdh = -2.0 / nup
        Q = 4 * PI * el * (5 * e + 9 * p + (e + p) / cs2) - 6 * el / r ** 2 - nup ** 2
        dy = -(y * y + y * el * (1 + 4 * PI * r * r * (p - e)) + r * r * Q) / r
        return [drdh, 4 * PI * r * r * e * drdh, 4 * PI * r * r * rho * math.sqrt(el) * drdh,
                p * math.exp(-h) * r * r * math.sqrt(el) * drdh, dy * drdh]
    s = solve_ivp(f, (hc - dh0, hs), [r0, 4 * PI / 3 * ec * r0 ** 3, 4 * PI / 3 * rc * r0 ** 3, pc * r0 ** 3 / 3, 2.0],
                  method="DOP853", rtol=rtol, atol=1e-30)
    if not s.success: raise RuntimeError("GR integration failed")
    R, M, Mb, I, y = s.y[:, -1]; C = M / R
    P = 4 * PI * math.sqrt(1 - 2 * C) * I
    k2 = love_k2(C, y)
    return dict(R=R, M=M, Mb=Mb, P=P, y=y, k2=k2, Lam=2 * k2 / (3 * C ** 5), C=C, z=1 / math.sqrt(1 - 2 * C) - 1)

MODELS = ("conf", "fluid")
def st_star(E, hc, a0, phic, model, rtol=1e-12, dh0=1e-9, hs=1e-12, tidal=True):
    """coupled Einstein-frame star; metric -e^nu dt^2 + dr^2/(1-2mu/r) + r^2 dOmega^2; DEF field phi, A = exp(a0 phi)."""
    if model not in MODELS: raise ValueError(model)
    fl = (model == "fluid")
    ec, pc, rc, _ = E.at(hc); Ac = math.exp(a0 * phic)
    Wc = Ac if fl else Ac ** 4; Sc = (Ac * ec) if fl else Ac ** 4 * (ec - 3 * pc); Bc = 1.0 if fl else Ac ** 3
    k = (2 * PI / 3) * (Wc * (ec + 3 * pc) + a0 * a0 * Sc); r0 = math.sqrt(dh0 / k)
    y0 = [r0, 4 * PI / 3 * Wc * ec * r0 ** 3, phic + (2 * PI / 3) * a0 * Sc * r0 ** 2, (4 * PI / 3) * a0 * Sc * r0,
          4 * PI / 3 * Bc * rc * r0 ** 3, 0.0, 2.0]
    def f(h, Y):
        r, mu, phi, psi, mb, nu, y = Y; e, p, rho, cs2 = E.at(h); A = math.exp(a0 * phi)
        if fl: W = A; S = A * e; B = 1.0
        else: W = A ** 4; S = W * (e - 3 * p); B = A ** 3
        el = r / (r - 2 * mu)
        nup = 8 * PI * r * r * W * p / (r - 2 * mu) + 2 * mu / (r * (r - 2 * mu)) + r * psi * psi
        drdh = -1.0 / (nup / 2 + a0 * psi)
        dmu = 4 * PI * r * r * W * e + 0.5 * r * (r - 2 * mu) * psi * psi
        dpsi = 4 * PI * r / (r - 2 * mu) * (a0 * S + r * psi * W * (e - p)) - 2 * (r - mu) * psi / (r * (r - 2 * mu))
        dmb = 4 * PI * r * r * B * rho * math.sqrt(el)
        if tidal:
            We, Wp = W * e, W * p
            Q = 4 * PI * el * (5 * We + 9 * Wp + (We + Wp) / cs2) - 6 * el / r ** 2 - nup ** 2
            dy = -(y * y + y * el * (1 + 4 * PI * r * r * (Wp - We)) + r * r * Q) / r
        else: dy = 0.0
        return [drdh, dmu * drdh, psi * drdh, dpsi * drdh, dmb * drdh, nup * drdh, dy * drdh]
    s = solve_ivp(f, (hc - dh0, hs), y0, method="DOP853", rtol=rtol, atol=1e-30)
    if not s.success: raise RuntimeError("coupled integration failed")
    R, mu, phis, psis, mb, nus_int, y = s.y[:, -1]
    nus = R * (2 * mu / (R * (R - 2 * mu)) + R * psis ** 2)
    Q1 = math.sqrt(nus ** 2 + 4 * (R * psis) ** 2); Q2 = math.sqrt(1 - 2 * mu / R); at = math.atanh(Q1 / (nus + 2))
    M = R * nus / 2 * Q2 * math.exp(-nus / Q1 * at)
    out = dict(R=R, mu=mu, phis=phis, psis=psis, Mb=mb, aA=2 * R * psis / nus, phi0=phis + 2 * R * psis / Q1 * at, M=M, y=y)
    return out

def exterior_nu(d, rmax=1e11):
    """vacuum exterior from the surface to rmax [km]; returns nu(inf) - nu(R) and the scalar at infinity."""
    def f(t, Y):
        r = math.exp(t); m, phi, psi, nu = Y
        return [r * 0.5 * r * (r - 2 * m) * psi * psi, r * psi, r * (-2 * (r - m) * psi / (r * (r - 2 * m))),
                r * (2 * m / (r * (r - 2 * m)) + r * psi * psi)]
    s = solve_ivp(f, (math.log(d["R"]), math.log(rmax)), [d["mu"], d["phis"], d["psis"], 0.0], method="DOP853", rtol=1e-13, atol=1e-30)
    m, phi, psi, nu = s.y[:, -1]
    return dict(dnu=nu + 2 * m / rmax, phi_inf=phi + rmax * psi, M_ext=m)

def st_at_phi0_zero(E, hc, a0, model, tidal=True):
    phic = 0.0
    for _ in range(4):
        d = st_star(E, hc, a0, phic, model, tidal=tidal); phic -= d["phi0"]
    return st_star(E, hc, a0, phic, model, tidal=tidal), phic

def st_observables(E, hc, a0, model):
    """observables of the coupled star at phi_0 = 0: M (Einstein-frame ADM), R (areal; Jordan radius for conf), z_s,
       background-only Lambda estimate, alpha_A / a0, s = (1 - alpha_A/a0)/2."""
    d, phic = st_at_phi0_zero(E, hc, a0, model)
    x = exterior_nu(d)
    A_s = math.exp(a0 * d["phis"])
    if model == "conf":
        Rphys = A_s * d["R"]; z = math.exp(0.5 * x["dnu"]) / A_s - 1.0     # photons follow A^2 g; A(phi_inf) = 1
    else:
        Rphys = d["R"]; z = math.exp(0.5 * x["dnu"]) - 1.0                 # II-Fluid: clocks and light follow g (corpus H0)
    C = d["M"] / d["R"]; k2 = love_k2(C, d["y"])
    return dict(M=d["M"], R=Rphys, R_E=d["R"], z=z, Lam=2 * k2 / (3 * C ** 5), K=d["aA"] / a0, s=(1 - d["aA"] / a0) / 2,
                Mb=d["Mb"], phic=phic, phi0_resid=d["phi0"], M_ext_minus_M=x["M_ext"] - d["M"])

def m_of_hc(E, hc): return gr_star(E, hc, rtol=1e-10)["M"]
def hc_max(E, lo=0.05, hi=1.8):
    r = minimize_scalar(lambda h: -m_of_hc(E, h), bounds=(lo, hi), method="bounded", options=dict(xatol=1e-7))
    return float(r.x), -float(r.fun)
def hc_for_mass(E, m_km, hmax, lo=0.01):
    return brentq(lambda h: m_of_hc(E, h) - m_km, lo, hmax, xtol=1e-13, rtol=1e-13, maxiter=200)
