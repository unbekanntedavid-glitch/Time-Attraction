"""Matched shooting for the (0,1) rotation field (replaces solve_bvp, which stalled for rout > ~300R because of the scale disparity).
Linear ODE in canonical form y = (A, P_A). Interior: regular family y = yp + alpha*yh from r0 (A'(r0)=0), integrated outward to R.
Exterior: integrated INWARD from r_far (growing-outward mode decays inward -> stable): ye = yq + beta*yd, yq started at A=0, A'=0
(its decaying-mode error is absorbed by beta), yd started on the flat decaying power law r^s-. Match A and P_A at R."""
import numpy as np
from scipy.integrate import solve_ivp, simpson
import solve_ae01 as S1

def shoot(bgd, drag, cs, r0fac=2e-3, rfarfac=1e4, rtol=1e-12):
    R = bgd.star.R; cs = tuple(cs)
    sneg = 0.5 - np.sqrt(0.25 + 3*(cs[0]-cs[2])/cs[0])
    def coef(rv):
        rv = np.atleast_1d(rv); nupv, m, mpv, nu = bgd.at(rv); wv, wpv = drag.at(rv); return wv, wpv, nupv, m, mpv, nu
    def f(s, y, src):
        rv = np.exp(s); wv, wpv, nupv, m, mpv, nu = coef(rv)
        if not src:
            wv = wv*0; wpv = wpv*0
        Aa = (rv, y[0], y[1], wv[0], wpv[0], nupv[0], m[0], mpv[0], nu[0]) + cs
        return rv*np.array([S1._ap(*Aa), S1._E(*Aa)])
    def P_of(rv, A, ap, src=True):
        wv, wpv, nupv, m, mpv, nu = coef(rv)
        if not src:
            wv = wv*0; wpv = wpv*0
        return float(S1._P(rv, A, ap, wv[0], wpv[0], nupv[0], m[0], mpv[0], nu[0], *cs))
    s0, sR, sF = np.log(r0fac*R), np.log(R), np.log(rfarfac*R)
    r0 = np.exp(s0); rF = np.exp(sF)
    pscale = abs(cs[0])*R**2.5
    kw = dict(method='DOP853', rtol=rtol, atol=np.array([1e-16, 1e-16*pscale]), dense_output=True)
    ip = solve_ivp(f, (s0, sR), [0.0, P_of(r0, 0.0, 0.0)], args=(True,), **kw)
    ih = solve_ivp(f, (s0, sR), [1.0, P_of(r0, 1.0, 0.0, False)], args=(False,), **kw)
    eq = solve_ivp(f, (sF, sR), [0.0, P_of(rF, 0.0, 0.0)], args=(True,), **kw)
    Ad = rF**sneg; Adp = sneg*rF**(sneg-1)
    ed = solve_ivp(f, (sF, sR), [Ad, P_of(rF, Ad, Adp, False)], args=(False,), **kw)
    for nm, so in (('ip', ip), ('ih', ih), ('eq', eq), ('ed', ed)):
        if not so.success: raise RuntimeError(nm + ' ' + so.message)
    # match: yp + a yh = yq + b yd at R
    Mx = np.array([[ih.y[0, -1], -ed.y[0, -1]], [ih.y[1, -1], -ed.y[1, -1]]])
    rhs = np.array([eq.y[0, -1] - ip.y[0, -1], eq.y[1, -1] - ip.y[1, -1]])
    al, be = np.linalg.solve(Mx, rhs)
    cond = np.linalg.cond(Mx)
    def ysol(s):
        s = np.atleast_1d(s); out = np.zeros((2, s.size))
        ins = s <= sR
        if np.any(ins): out[:, ins] = ip.sol(s[ins]) + al*ih.sol(s[ins])
        if np.any(~ins): out[:, ~ins] = eq.sol(s[~ins]) + be*ed.sol(s[~ins])
        return out
    def lint(sa, sb, n=100001, scale=1.0):
        xs = np.linspace(sa, sb, n); rv = np.exp(xs); y = ysol(xs)
        nupv, m, mpv, nu = bgd.at(rv); wv, wpv = drag.at(rv)
        Aa = (rv, y[0], y[1], wv, wpv, nupv, m, mpv, nu) + cs
        ap = S1._ap(*Aa)
        return simpson(S1._L(rv, scale*y[0], scale*ap, wv, wpv, nupv, m, mpv, nu, *cs)*rv, x=xs)
    LA = lint(s0, sR) + lint(sR, sF)
    h = 1e-4
    dlam = ((lint(s0, sR, scale=1+h) + lint(sR, sF, scale=1+h)) - (lint(s0, sR, scale=1-h) + lint(sR, sF, scale=1-h)))/(2*h)
    # boundary term of the lam-variation (Euler): d/dlam L(lam A) = [P A]_{r0}^{rF} for a solution; report it for comparison
    yF = ysol(sF)[:, 0]; y0 = ysol(s0)[:, 0]
    bterm = yF[0]*yF[1] - y0[0]*y0[1]
    return dict(LA=LA, dlam=dlam, bterm=bterm, A0=float(y0[0]), AR=float(ysol(sR)[0, 0]), cond=cond, alpha=al, beta=be, ysol=ysol, sneg=sneg)
