#!/usr/bin/env python3
"""ind_jets.py - truncated bivariate Taylor arithmetic ("jets" in s = w and t = Omega, degrees <= 2 each) and the pointwise
Lagrangian density of Einstein-aether + TAL on the slowly rotating Hartle-Thorne metric, written from scratch for the
2026-12-15 validation. Independent of the v3 route2_full code: no sympy aether density, no Richardson extrapolation; the
w^i Omega^j coefficients are carried exactly by jet arithmetic.
Action (G = c = 1, signature -+++):  S = int sqrt(-g) [ (R + L_ae)/(16 pi) - (grad phi)^2/(8 pi x) + phi J ],
  L_ae = -[c1 g^ac g_bd Du^b_a Du^d_c + c2 (Du^a_a)^2 + c3 Du^b_a Du^a_b - c4 a_b a^b],  a^b = u^a Du^b_a,
  J = T^{mn} u_m u_n = (eps + P) gamma_rel^2 - P,  gamma_rel = -g(u, U)   (first order of g~ = g + (1 - e^{-2 phi}) u u).
Aether u = N (d_t + V), V = s Vw + t a(r) d_phi,  Vw = -[G(r) w + (F(r) - G(r)) (w.n) n] (coordinate components), |w| = 1;
fluid U = U^t (d_t + t d_phi); w = (sin psi, 0, cos psi), spin along z.
--check: jet algebra identities and flat-space limits (uniform aether: zero density; rigid rotation through a uniform aether:
TAL density = phi (eps + P) [(w.v)^2 + ...] reproduced to round-off).
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math, sys
import numpy as np
NS = NT = 3
def jzero(n): return np.zeros((NS, NT, n))
def jconst(v):
    v = np.asarray(v, float); out = np.zeros((NS, NT) + v.shape); out[0, 0] = v; return out
def jmul(a, b):
    if a is None or b is None: return None
    out = np.zeros(np.broadcast_shapes(a.shape, b.shape))
    for i in range(NS):
        for j in range(NT):
            ai = a[i, j]
            if not np.any(ai): continue
            for k in range(NS - i):
                for l in range(NT - j):
                    out[i + k, j + l] += ai * b[k, l]
    return out
def jadd(*xs):
    xs = [x for x in xs if x is not None]
    if not xs: return None
    out = xs[0].copy()
    for x in xs[1:]: out = out + x
    return out
def jscale(a, c):
    return None if a is None else a * c
def jpow_series(x, coeffs):
    """f(x) with f(x0 (1 + y)) = x0^p sum c_n y^n ; coeffs = (p, [c0, c1, ...])."""
    p, cs = coeffs; x0 = x[0, 0]; y = x / x0; y[0, 0] = 0.0
    out = jconst(np.ones_like(x0)) * cs[0]; yn = jconst(np.ones_like(x0))
    for n in range(1, len(cs)):
        yn = jmul(yn, y); out = out + cs[n] * yn
    return out * (x0 ** p)
def binom_series(p, nmax=4):
    cs = [1.0]
    for n in range(1, nmax + 1): cs.append(cs[-1] * (p - n + 1) / n)
    return (p, cs)
def jinv(x): return jpow_series(x, binom_series(-1.0))
def jsqrt(x): return jpow_series(x, binom_series(0.5))
def jrsqrt(x): return jpow_series(x, binom_series(-0.5))
def jshift(a, ds, dt):
    """multiply by s^ds t^dt."""
    out = np.zeros_like(a)
    out[ds:, dt:] = a[:NS - ds, :NT - dt]
    return out

CPL = dict(active=False, c0=1.0, fr=0.0, kT=1.0)    # admixture coupling (rescue study); defaults = TAL
def set_coupling(c0=1.0, fr=0.0, kT=1.0, **kw):
    CPL.update(active=bool(c0 != 1.0 or fr != 0.0 or kT != 1.0), c0=float(c0), fr=float(fr), kT=float(kT))

def density(P, cpl, psi, parts=("ae", "tal"), want=(), param="coord"):
    """P: dict of numpy arrays at the points (keys below). Returns dict of jets: 'ae' = sqrt(-g) L_ae/(16 pi), 'tal' = sqrt(-g) phi0 J,
    plus optional 'J' (= J), 'sqrtg' and 'sg_grr' (= sqrt(-g) g^rr) for the scalar equations."""
    r, th, ph = P["r"], P["th"], P["ph"]; n = r.size
    S, Cc = np.sin(th), np.cos(th); P2 = 1.5 * Cc * Cc - 0.5; dP2 = -3 * Cc * S
    enu, elam = np.exp(P["nu"]), np.exp(P["lam"])
    l2 = P.get("l2", 1.0)
    h2, k2, m2 = l2 * P["h2"], l2 * P["k2"], l2 * P["m2"]; h1, k1, m21 = l2 * P["h1"], l2 * P["k1"], l2 * P["m21"]
    om, om1 = P["om"], P["om1"]
    def T(arr, dt): out = jzero(n); out[0, dt] = arr; return out
    # metric g_ab and derivatives (index order t, r, th, ph)
    g = {}; dr = {}; dth = {}
    g[(0, 0)] = T(-enu, 0) + T(-2 * enu * h2 * P2 + om * om * r * r * S * S, 2)
    dr[(0, 0)] = T(-enu * P["nu1"], 0) + T(-2 * enu * (P["nu1"] * h2 + h1) * P2 + (2 * om * om1 * r * r + 2 * om * om * r) * S * S, 2)
    dth[(0, 0)] = T(-2 * enu * h2 * dP2 + om * om * r * r * 2 * S * Cc, 2)
    g[(0, 3)] = T(-om * r * r * S * S, 1); dr[(0, 3)] = T(-(om1 * r * r + 2 * om * r) * S * S, 1); dth[(0, 3)] = T(-om * r * r * 2 * S * Cc, 1)
    g[(1, 1)] = T(elam, 0) + T(2 * elam * elam * m2 * P2 / r, 2)
    dr[(1, 1)] = T(elam * P["lam1"], 0) + T(2 * P2 * (2 * P["lam1"] * elam * elam * m2 / r + elam * elam * m21 / r - elam * elam * m2 / r ** 2), 2)
    dth[(1, 1)] = T(2 * elam * elam * m2 * dP2 / r, 2)
    g[(2, 2)] = T(r * r, 0) + T(2 * r * r * k2 * P2, 2); dr[(2, 2)] = T(2 * r, 0) + T(2 * P2 * (2 * r * k2 + r * r * k1), 2); dth[(2, 2)] = T(2 * r * r * k2 * dP2, 2)
    g[(3, 3)] = T(r * r * S * S, 0) + T(2 * r * r * S * S * k2 * P2, 2)
    dr[(3, 3)] = T(2 * r * S * S, 0) + T(2 * S * S * P2 * (2 * r * k2 + r * r * k1), 2)
    dth[(3, 3)] = T(r * r * 2 * S * Cc, 0) + T(2 * r * r * k2 * (2 * S * Cc * P2 + S * S * dP2), 2)
    for (a, b) in list(g.keys()):
        if a != b: g[(b, a)] = g[(a, b)]; dr[(b, a)] = dr[(a, b)]; dth[(b, a)] = dth[(a, b)]
    def G(a, b): return g.get((a, b))
    def dG(c, a, b):   # d_c g_ab
        if c == 1: return dr.get((a, b))
        if c == 2: return dth.get((a, b))
        return None
    # inverse metric: g0 diagonal at t^0; Neumann series
    g0i = {a: 1.0 / g[(a, a)][0, 0] for a in range(4)}
    dl = {}
    for (a, b), v in g.items():
        vv = v.copy()
        if a == b: vv[0, 0] = 0.0
        if np.any(vv): dl[(a, b)] = vv
    gi = {}
    for a in range(4): gi[(a, a)] = jconst(g0i[a])
    # first order: - g0i d g0i
    t1 = {}
    for (a, b), v in dl.items(): t1[(a, b)] = -v * g0i[a] * g0i[b]
    # second order: + g0i d g0i d g0i
    t2 = {}
    for (a, c), v in dl.items():
        for (c2, b), w_ in dl.items():
            if c2 != c: continue
            t2[(a, b)] = jadd(t2.get((a, b)), jmul(v, w_) * (g0i[a] * g0i[c] * g0i[b]))
    for dct in (t1, t2):
        for k_, v in dct.items(): gi[k_] = jadd(gi.get(k_), v)
    def GI(a, b): return gi.get((a, b))
    # Christoffels Gam[b][(a, c)] = 1/2 g^bd (d_a g_dc + d_c g_da - d_d g_ac)
    Gam = {}
    for b in range(4):
        for a in range(4):
            for c in range(a, 4):
                acc = None
                for d in range(4):
                    gbd = GI(b, d)
                    if gbd is None: continue
                    s_ = jadd(dG(a, d, c), dG(c, d, a), jscale(dG(d, a, c), -1.0))
                    if s_ is None: continue
                    acc = jadd(acc, jmul(gbd, s_))
                if acc is not None:
                    Gam[(b, a, c)] = acc * 0.5; Gam[(b, c, a)] = Gam[(b, a, c)]
    # aether W = (1, V) and derivatives d_a W^mu (a = r, th, ph)
    sp_, cp_ = math.sin(psi), math.cos(psi)
    Cph, Sph = np.cos(ph), np.sin(ph)
    wn = sp_ * S * Cph + cp_ * Cc; wth = sp_ * Cc * Cph - cp_ * S; wph = -sp_ * Sph
    d_wn = {1: 0 * r, 2: wth, 3: S * wph}
    d_wth = {1: 0 * r, 2: -wn, 3: -sp_ * Cc * Sph}
    d_wph = {1: 0 * r, 2: 0 * r, 3: -sp_ * Cph}
    F_, F1, G_, G1, a_, a1 = P["F"], P["F1"], P["G"], P["G1"], P["a"], P["a1"]
    Vr = -F_ * wn; Vth = -G_ * wth / r; Vph = -G_ * wph / (r * S)
    dV = {1: {}, 2: {}, 3: {}}
    dV[1][1] = -F1 * wn; dV[2][1] = -F_ * d_wn[2]; dV[3][1] = -F_ * d_wn[3]
    dV[1][2] = -(G1 / r - G_ / r ** 2) * wth; dV[2][2] = -G_ * d_wth[2] / r; dV[3][2] = -G_ * d_wth[3] / r
    dV[1][3] = -(G1 / r - G_ / r ** 2) * wph / S; dV[2][3] = -G_ * (d_wph[2] / S - wph * Cc / S ** 2) / r; dV[3][3] = -G_ * d_wph[3] / (r * S)
    W = {0: jconst(np.ones(n)), 1: T(Vr, 0), 2: T(Vth, 0), 3: T(Vph, 0) if False else None}
    W[1] = jzero(n); W[1][1, 0] = Vr
    W[2] = jzero(n); W[2][1, 0] = Vth
    W[3] = jzero(n); W[3][1, 0] = Vph; W[3][0, 1] = a_
    dW = {c: {0: None} for c in (1, 2, 3)}
    for c in (1, 2, 3):
        for m in (1, 2, 3):
            z = jzero(n); z[1, 0] = dV[c][m]
            if m == 3 and c == 1: z[0, 1] = a1
            dW[c][m] = z
    def lower(vec):
        return {a: jadd(*[jmul(G(a, b), vec[b]) for b in range(4) if G(a, b) is not None and vec.get(b) is not None]) for a in range(4)}
    if param == "coord":
        Wl = lower(W)
        X = jscale(jadd(*[jmul(Wl[a], W[a]) for a in range(4)]), -1.0)
        N = jrsqrt(X)
        # d_c X = -(d_c g_ab W^a W^b + 2 g_ab W^a d_c W^b)
        dN = {}
        for c in (1, 2, 3):
            acc = None
            for (a, b) in g.keys():
                d_ = dG(c, a, b)
                if d_ is not None: acc = jadd(acc, jmul(d_, jmul(W[a], W[b])))
            for b in (1, 2, 3):
                if dW[c][b] is not None: acc = jadd(acc, jscale(jmul(Wl[b], dW[c][b]), 2.0))
            dX = jscale(acc, -1.0)
            dN[c] = jscale(jmul(jmul(N, jmul(N, N)), dX), -0.5)
        u = {a: jmul(N, W[a]) for a in range(4)}
        du = {c: {a: jadd(jmul(dN[c], W[a]), jmul(N, dW[c].get(a))) for a in range(4)} for c in (1, 2, 3)}
    else:
        # v3-type parametrisation: u^i sqrt(g_ii) = Wh^i (given linearly by the profiles), u^t from the normalisation
        en2 = np.exp(-P["nu"] / 2); el2 = np.exp((P["lam"] - P["nu"]) / 2)
        Wh = {1: jzero(n), 2: jzero(n), 3: jzero(n)}
        Wh[1][1, 0] = -el2 * F_ * wn; Wh[2][1, 0] = -en2 * G_ * wth; Wh[3][1, 0] = -en2 * G_ * wph; Wh[3][0, 1] = r * S * en2 * a_
        dWh = {c: {} for c in (1, 2, 3)}
        lam1, nu1 = P["lam1"], P["nu1"]
        for c in (1, 2, 3):
            for m in (1, 2, 3): dWh[c][m] = jzero(n)
        dWh[1][1][1, 0] = -el2 * ((lam1 - nu1) / 2 * F_ + F1) * wn; dWh[2][1][1, 0] = -el2 * F_ * d_wn[2]; dWh[3][1][1, 0] = -el2 * F_ * d_wn[3]
        dWh[1][2][1, 0] = -en2 * (G1 - nu1 * G_ / 2) * wth; dWh[2][2][1, 0] = -en2 * G_ * d_wth[2]; dWh[3][2][1, 0] = -en2 * G_ * d_wth[3]
        dWh[1][3][1, 0] = -en2 * (G1 - nu1 * G_ / 2) * wph; dWh[2][3][1, 0] = -en2 * G_ * d_wph[2]; dWh[3][3][1, 0] = -en2 * G_ * d_wph[3]
        dWh[1][3][0, 1] = S * en2 * (a_ + r * a1 - r * nu1 * a_ / 2); dWh[2][3][0, 1] = r * Cc * en2 * a_
        u = {}; du = {c: {} for c in (1, 2, 3)}
        for i in (1, 2, 3):
            gi_m12 = jrsqrt(G(i, i)); gi_m32 = jmul(gi_m12, jmul(gi_m12, gi_m12))
            u[i] = jmul(Wh[i], gi_m12)
            for c in (1, 2, 3):
                dgc = dG(c, i, i)
                du[c][i] = jadd(jmul(dWh[c][i], gi_m12), jscale(jmul(Wh[i], jmul(gi_m32, dgc)), -0.5) if dgc is not None else None)
        W2 = jadd(*[jmul(Wh[i], Wh[i]) for i in (1, 2, 3)])
        gtt, gtp = G(0, 0), G(0, 3)
        b_ = jmul(gtp, u[3]); disc = jadd(jmul(b_, b_), jscale(jmul(gtt, jadd(jconst(np.ones(n)), W2)), -1.0))
        tau = jscale(jmul(jadd(b_, jsqrt(disc)), jinv(gtt)), -1.0)
        u[0] = tau
        den = jinv(jscale(jadd(jmul(gtt, tau), jmul(gtp, u[3])), 2.0))
        for c in (1, 2, 3):
            num = jadd(jmul(dG(c, 0, 0), jmul(tau, tau)) if dG(c, 0, 0) is not None else None,
                       jscale(jmul(dG(c, 0, 3), jmul(tau, u[3])), 2.0) if dG(c, 0, 3) is not None else None,
                       jscale(jmul(gtp, jmul(tau, du[c][3])), 2.0),
                       jscale(jadd(*[jmul(Wh[i], dWh[c][i]) for i in (1, 2, 3)]), 2.0))
            du[c][0] = jscale(jmul(num, den), -1.0)
    # nabla_c u^b
    Du = {}
    for c in range(4):
        for b in range(4):
            acc = du[c][b] if c in du else None
            for d in range(4):
                gm = Gam.get((b, c, d))
                if gm is not None: acc = jadd(acc, jmul(gm, u[d]))
            Du[(c, b)] = acc
    # sqrt(-g)
    det = jmul(jadd(jmul(g[(0, 3)], g[(0, 3)]), jscale(jmul(g[(0, 0)], g[(3, 3)]), -1.0)), jmul(g[(1, 1)], g[(2, 2)]))
    sqrtg = jsqrt(det)
    out = {}
    if "ae" in parts:
        c1, c2, c3, c4 = cpl
        # c1: g^ac g_bd Du(a,b) Du(c,d)
        Dl = {}   # Du_{a b} lowered second index: (nabla_a u)_b = g_bd Du(a,d)
        for a in range(4):
            for b in range(4):
                Dl[(a, b)] = jadd(*[jmul(G(b, d), Du[(a, d)]) for d in range(4) if G(b, d) is not None and Du[(a, d)] is not None])
        Dup = {}  # nabla^a u^b = g^ac Du(c, b)
        for a in range(4):
            for b in range(4):
                Dup[(a, b)] = jadd(*[jmul(GI(a, c), Du[(c, b)]) for c in range(4) if GI(a, c) is not None and Du[(c, b)] is not None])
        t_c1 = jadd(*[jmul(Dup[(a, b)], Dl[(a, b)]) for a in range(4) for b in range(4) if Dup[(a, b)] is not None and Dl[(a, b)] is not None])
        div = jadd(*[Du[(a, a)] for a in range(4) if Du[(a, a)] is not None])
        t_c2 = jmul(div, div)
        t_c3 = jadd(*[jmul(Du[(a, b)], Du[(b, a)]) for a in range(4) for b in range(4) if Du[(a, b)] is not None and Du[(b, a)] is not None])
        acc_up = {b: jadd(*[jmul(u[a], Du[(a, b)]) for a in range(4) if Du[(a, b)] is not None]) for b in range(4)}
        acc_lo = lower(acc_up)
        t_c4 = jadd(*[jmul(acc_up[b], acc_lo[b]) for b in range(4) if acc_up[b] is not None and acc_lo[b] is not None])
        Lae = jscale(jadd(jscale(t_c1, c1), jscale(t_c2, c2), jscale(t_c3, c3), jscale(t_c4, -c4)), -1.0)
        out["ae"] = jmul(sqrtg, Lae) / (16 * math.pi)
    if "tal" in parts or "J" in want:
        # fluid
        Wf = {0: jconst(np.ones(n)), 1: None, 2: None, 3: T(np.ones(n), 1)}
        Wfl = lower(Wf)
        Xf = jscale(jadd(*[jmul(Wfl[a], Wf[a]) for a in range(4) if Wf[a] is not None]), -1.0)
        Ut = jrsqrt(Xf)
        gam = jscale(jmul(Ut, jadd(*[jmul(Wfl[a], u[a]) for a in range(4) if Wf[a] is not None])), -1.0)
        # deformed eps, P (l = 2 Hartle-Thorne)
        epsj = T(P["eps"], 0) + T(l2 * P["dedp"] * (P["eps"] + P["p"]) * P["p2s"] * P2, 2)
        pj = T(P["p"], 0) + T(l2 * (P["eps"] + P["p"]) * P["p2s"] * P2, 2)
        if CPL["active"]:      # admixture: J = c0 (eps - 3 fr p) + kT (eps + p)(gamma^2 - 1)
            ep = jadd(epsj, pj)
            Jj = jadd(jscale(jadd(epsj, jscale(pj, -3.0 * CPL["fr"])), CPL["c0"]), jscale(jadd(jmul(ep, jmul(gam, gam)), jscale(ep, -1.0)), CPL["kT"]))
        else:
            Jj = jadd(jmul(jadd(epsj, pj), jmul(gam, gam)), jscale(pj, -1.0))
        if "J" in want: out["J"] = Jj
        if "tal" in parts: out["tal"] = jmul(sqrtg, Jj) * P["phi0"]
    if "sqrtg" in want: out["sqrtg"] = sqrtg
    if "sg_grr" in want: out["sg_grr"] = jmul(sqrtg, GI(1, 1))
    return out

if __name__ == "__main__":
    if "--check" in sys.argv:
        ok = True
        x = np.random.default_rng(1).normal(size=(3, 3, 5)); x[0, 0] = 1.7 + np.abs(x[0, 0])
        e1 = np.max(np.abs(jmul(jsqrt(x), jsqrt(x)) - x)); e2 = np.max(np.abs(jmul(jinv(x), x) - jconst(np.ones(5))))
        ok &= e1 < 1e-12 and e2 < 1e-12
        # flat space, phi0 = 1, eps = 1, P = 0: uniform aether F = G = 1, rotation a = 0 ->
        # gamma_rel = U^t u^t (1 - V.v); J = gamma^2; w^2 Omega^2 coefficient at a point = exact expansion
        n = 7; rng = np.random.default_rng(3)
        Pp = dict(r=rng.uniform(0.5, 2, n), th=rng.uniform(0.2, 2.9, n), ph=rng.uniform(0, 6.2, n))
        z = np.zeros(n); o = np.ones(n)
        Pp.update(nu=z, nu1=z, lam=z, lam1=z, h2=z, k2=z, m2=z, h1=z, k1=z, m21=z, om=z, om1=z, F=o, F1=z, G=o, G1=z, a=z, a1=z,
                  eps=o, p=z, dedp=z, p2s=z, phi0=1.0)
        for psi in (0.0, 1.1):
            dd = density(Pp, (1e-3, 2e-3, -1e-3, 5e-4), psi, parts=("ae", "tal"))
            e3 = np.max(np.abs(dd["ae"])) / 1e-3      # uniform aether in flat space: zero density
            # exact: v = Omega z x x, V = -w; gamma = (1 - V.v)/sqrt((1-V^2)(1-v^2)); coefficient of s^2 t^2 of gamma^2 * sqrt(-g)
            r, th, ph = Pp["r"], Pp["th"], Pp["ph"]
            xv = np.stack([r * np.sin(th) * np.cos(ph), r * np.sin(th) * np.sin(ph), r * np.cos(th)])
            vrot = np.stack([-xv[1], xv[0], 0 * r]); wv = np.array([math.sin(psi), 0, math.cos(psi)])
            Vdotv = -(wv[:, None] * vrot).sum(0); v2 = (vrot ** 2).sum(0)
            # gamma^2 = (1 + s t Vv')^2 / ((1 - s^2)(1 - t^2 v2)), Vv' = -Vdotv/(s t) ... coefficient s^2 t^2:
            # expand: (1 + 2 s t q + s^2 t^2 q^2)(1 + s^2 + ...)(1 + t^2 v2 + ...), q = w.v (since V = -w): s^2 t^2: q^2 + v2
            q = (wv[:, None] * vrot).sum(0)
            exact = (q * q + v2) * r * r * np.sin(th)
            e4 = np.max(np.abs(dd["tal"][2, 2] - exact) / np.abs(exact))
            ok &= e3 < 1e-14 and e4 < 1e-12
            print("psi %.2f: uniform-aether density %.1e, TAL s2t2 rel err %.1e" % (psi, e3, e4))
        print("jet algebra err %.1e %.1e" % (e1, e2)); print("ind_jets check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
