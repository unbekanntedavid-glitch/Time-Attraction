#!/usr/bin/env python3
"""ht4_core.py - numerical Einstein-tensor engine for the Hartle-Thorne expansion to fourth order in Omega (item 1 of the
2026-12-15 open-items study).  No symbolic algebra: the metric components are built as "hyperjets" = truncated Taylor
polynomials in t = Omega (degree < NT) whose coefficients carry the value and the first and second partial derivatives in
(r, theta) at each point.  From them the Christoffel symbols, their derivatives, the Ricci tensor and the mixed Einstein
tensor are formed exactly (up to round-off) for each power of Omega.  The perfect fluid is rigidly rotating, u = u^t (d_t + Omega d_phi),
with the first integral  H = H0 + dH,  dH = ln u^t + nu/2 + c2 t^2 + c4 t^4,  p(H), eps(H) expanded to second order in dH
(smooth part; the delta-function part of eps'' at EOS piece boundaries is handled by the caller as a jump condition).
Metric (Hartle 1967 / Hartle-Thorne 1968 gauge, k_0 = 0):
  g_tt = -e^nu (1 + 2h) + r^2 (1 + 2k) sin^2 th w^2,  g_tph = -r^2 (1 + 2k) sin^2 th w,  g_rr = e^lam + 2 e^{2 lam} m / r,
  g_thth = r^2 (1 + 2k),  g_phph = r^2 (1 + 2k) sin^2 th
  h = t^2 (h0 + h2 P2) + t^4 (h40 + h42 P2 + h44 P4),  m likewise,  k = t^2 k2 P2 + t^4 (k42 P2 + k44 P4)
  w = t w1 + t^3 (w31 + w33 B3),  B3 = -(1/sin th) dP3/dth = (15 cos^2 th - 3)/2.
Units G = c = 1, km.  (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math
import numpy as np
PI = math.pi
NT = 5
# ---------------------------------------------------------------- t-jets: arrays (NT, n)
def tmul(a, b):
    out = np.zeros(np.broadcast_shapes(a.shape, b.shape))
    for i in range(NT):
        ai = a[i]
        if not np.any(ai): continue
        for j in range(NT - i): out[i + j] += ai * b[j]
    return out
def tconst(v, n):
    o = np.zeros((NT, n)); o[0] = v; return o
def tser(x, coeffs):
    x0 = x[0]; y = x / x0; y[0] = 0.0; out = np.zeros_like(x); out[0] = coeffs[0]; yn = np.zeros_like(x); yn[0] = 1.0
    for c in coeffs[1:]:
        yn = tmul(yn, y); out = out + c * yn
    return out, x0
def tpow(x, p):
    cs = [1.0]
    for k in range(1, NT): cs.append(cs[-1] * (p - k + 1) / k)
    s, x0 = tser(x, cs); return s * x0 ** p
def tlog(x):
    cs = [0.0] + [(-1) ** (k + 1) / k for k in range(1, NT)]
    s, x0 = tser(x, cs); s[0] = s[0] + np.log(x0); return s
# ---------------------------------------------------------------- hyperjets: (6, NT, n): val, dr, dth, drr, drth, dthth
class HJ:
    __slots__ = ("d",)
    def __init__(self, d): self.d = d
    @staticmethod
    def zero(n): return HJ(np.zeros((6, NT, n)))
    def __add__(self, o): return HJ(self.d + (o.d if isinstance(o, HJ) else _c(o, self.d)))
    __radd__ = __add__
    def __sub__(self, o): return HJ(self.d - (o.d if isinstance(o, HJ) else _c(o, self.d)))
    def __rsub__(self, o): return HJ(_c(o, self.d) - self.d)
    def __neg__(self): return HJ(-self.d)
    def __mul__(self, o):
        if not isinstance(o, HJ): return HJ(self.d * o)
        a, b = self.d, o.d; m = tmul
        out = np.empty(np.broadcast_shapes(a.shape, b.shape))
        out[0] = m(a[0], b[0]); out[1] = m(a[0], b[1]) + m(a[1], b[0]); out[2] = m(a[0], b[2]) + m(a[2], b[0])
        out[3] = m(a[0], b[3]) + 2 * m(a[1], b[1]) + m(a[3], b[0]); out[4] = m(a[0], b[4]) + m(a[1], b[2]) + m(a[2], b[1]) + m(a[4], b[0])
        out[5] = m(a[0], b[5]) + 2 * m(a[2], b[2]) + m(a[5], b[0]); return HJ(out)
    __rmul__ = __mul__
def _c(v, like):
    o = np.zeros_like(like); o[0, 0] = v; return o
def prim(n, tpow_, val, dr=0.0, dth=0.0, drr=0.0, drth=0.0, dthth=0.0):
    """field c(r, th) t^tpow_ given its value and partial derivatives (arrays or scalars)."""
    d = np.zeros((6, NT, n))
    if tpow_ >= NT: return HJ(d)          # beyond the truncation order
    for k, v in enumerate((val, dr, dth, drr, drth, dthth)): d[k, tpow_] = v
    return HJ(d)
def radial(n, tp, f, f1, f2, ang=None):
    """f(r) A(th) t^tp, ang = (A, A', A'') or None (A = 1)."""
    if ang is None: return prim(n, tp, f, f1, 0.0, f2, 0.0, 0.0)
    A, A1, A2 = ang
    return prim(n, tp, f * A, f1 * A, f * A1, f2 * A, f1 * A1, f * A2)
def legendre(l, th):
    c, s = np.cos(th), np.sin(th)
    if l == 0: return np.ones_like(th), 0 * th, 0 * th
    if l == 2: P = 1.5 * c * c - 0.5; dP = -3 * c * s; d2 = -3 * (c * c - s * s)
    elif l == 4:
        P = (35 * c ** 4 - 30 * c * c + 3) / 8; dPdc = (140 * c ** 3 - 60 * c) / 8; d2Pdc = (420 * c * c - 60) / 8
        dP = -s * dPdc; d2 = s * s * d2Pdc - c * dPdc
    else: raise ValueError(l)
    return P, dP, d2
def b3(th):
    c, s = np.cos(th), np.sin(th)
    return (15 * c * c - 3) / 2, -15 * c * s, -15 * (c * c - s * s)
# ---------------------------------------------------------------- Einstein - 8 pi T
UNK = ["w1", "h0", "m0", "h2", "k2", "m2", "w31", "w33", "h40", "m40", "h42", "k42", "m42", "h44", "k44", "m44"]
ORDER = dict(w1=1, h0=2, m0=2, h2=2, k2=2, m2=2, w31=3, w33=3, h40=4, m40=4, h42=4, k42=4, m42=4, h44=4, k44=4, m44=4)
def einstein(r, th, B, F, c2=0.0, c4=0.0, delta_eps=None):
    """r, th: arrays (n,).  B: static background arrays nu, nu1, nu2, lam, lam1, lam2, eps, p, dedp, ddedp (d dedp / dp).
    F: dict name -> (f, f1, f2) arrays for the radial functions in UNK (missing = 0).  Returns dict of mixed components
    E^a_b = G^a_b - 8 pi T^a_b as t-jets (NT, n) for keys tt, rr, thth, phph, rth, tph, plus the fluid jets eps, p, dH."""
    n = r.size; z = np.zeros(n)
    def f(name):
        return F.get(name, (z, z, z))
    S, C = np.sin(th), np.cos(th)
    P2, P4, B3 = legendre(2, th), legendre(4, th), b3(th)
    h = radial(n, 2, *f("h0")) + radial(n, 2, *f("h2"), ang=P2) + radial(n, 4, *f("h40")) + radial(n, 4, *f("h42"), ang=P2) + radial(n, 4, *f("h44"), ang=P4)
    m = radial(n, 2, *f("m0")) + radial(n, 2, *f("m2"), ang=P2) + radial(n, 4, *f("m40")) + radial(n, 4, *f("m42"), ang=P2) + radial(n, 4, *f("m44"), ang=P4)
    k = radial(n, 2, *f("k2"), ang=P2) + radial(n, 4, *f("k42"), ang=P2) + radial(n, 4, *f("k44"), ang=P4)
    w = radial(n, 1, *f("w1")) + radial(n, 3, *f("w31")) + radial(n, 3, *f("w33"), ang=B3)
    nu, nu1, nu2, lam, lam1, lam2 = B["nu"], B["nu1"], B["nu2"], B["lam"], B["lam1"], B["lam2"]
    enu = prim(n, 0, np.exp(nu), np.exp(nu) * nu1, 0, np.exp(nu) * (nu2 + nu1 ** 2))
    elam = prim(n, 0, np.exp(lam), np.exp(lam) * lam1, 0, np.exp(lam) * (lam2 + lam1 ** 2))
    e2lam_r = prim(n, 0, np.exp(2 * lam) / r, np.exp(2 * lam) * (2 * lam1 / r - 1 / r ** 2), 0,
                   np.exp(2 * lam) * ((2 * lam1) ** 2 / r + 2 * lam2 / r - 4 * lam1 / r ** 2 + 2 / r ** 3))
    r2 = prim(n, 0, r * r, 2 * r, 0, 2.0)
    s2 = prim(n, 0, S * S, 0, 2 * S * C, 0, 0, 2 * (C * C - S * S))
    one2k = 1.0 + 2.0 * k
    gtt = -1.0 * (enu * (1.0 + 2.0 * h)) + r2 * s2 * one2k * w * w
    gtp = -1.0 * (r2 * s2 * one2k * w)
    grr = elam + 2.0 * (e2lam_r * m)
    gqq = r2 * one2k
    gpp = r2 * s2 * one2k
    G = {(0, 0): gtt, (0, 3): gtp, (3, 0): gtp, (1, 1): grr, (2, 2): gqq, (3, 3): gpp}
    # value, first and second derivatives (index 1 = r, 2 = th)
    gv = {k_: v.d[0] for k_, v in G.items()}
    dg = {c: {k_: v.d[c] for k_, v in G.items()} for c in (1, 2)}
    ddg = {(1, 1): {k_: v.d[3] for k_, v in G.items()}, (1, 2): {k_: v.d[4] for k_, v in G.items()}, (2, 2): {k_: v.d[5] for k_, v in G.items()}}
    ddg[(2, 1)] = ddg[(1, 2)]
    def gg(dct, a, b): return dct.get((a, b))
    # inverse metric by Neumann series around the diagonal t^0 part
    g0 = np.array([gv[(a, a)][0] for a in range(4)])
    D = {k_: v.copy() for k_, v in gv.items()}
    for a in range(4): D[(a, a)][0] = 0.0
    def matmul(X, Y):
        out = {}
        for (a, c), x in X.items():
            for (c2_, b), y in Y.items():
                if c2_ != c: continue
                v = tmul(x, y); out[(a, b)] = out[(a, b)] + v if (a, b) in out else v
        return out
    Ainv = {(a, a): np.vstack([1.0 / g0[a][None, :], np.zeros((NT - 1, n))]) for a in range(4)}
    M1 = {k_: -v / g0[k_[0]][None, :] for k_, v in D.items() if np.any(v)}     # -g0^-1 D
    gi = dict(Ainv); term = dict(Ainv)
    for _ in range(NT - 1):
        term = matmul(M1, term)
        for k_, v in term.items(): gi[k_] = gi[k_] + v if k_ in gi else v
    def GI(a, b): return gi.get((a, b))
    idx = range(4)
    def dG(c, a, b):
        if c in (1, 2): return dg[c].get((a, b))
        return None
    def ddG(c, e, a, b):
        if c in (1, 2) and e in (1, 2): return ddg[(c, e)].get((a, b))
        return None
    def acc(x, y): return y if x is None else (x if y is None else x + y)
    # Gamma^a_{bc} and its derivatives d_e Gamma^a_{bc}
    low = {}      # Gamma_{d bc} = 1/2 (d_b g_dc + d_c g_db - d_d g_bc)
    dlow = {}     # d_e Gamma_{d bc}
    for d_ in idx:
        for b in idx:
            for c in idx:
                v = None
                for (x, s_) in ((dG(b, d_, c), 1), (dG(c, d_, b), 1), (dG(d_, b, c), -1)):
                    if x is not None: v = acc(v, s_ * x)
                if v is not None: low[(d_, b, c)] = 0.5 * v
                for e in (1, 2):
                    v = None
                    for (x, s_) in ((ddG(e, b, d_, c), 1), (ddG(e, c, d_, b), 1), (ddG(e, d_, b, c), -1)):
                        if x is not None: v = acc(v, s_ * x)
                    if v is not None: dlow[(e, d_, b, c)] = 0.5 * v
    dgi = {}      # d_e g^{ad} = - g^{af} d_e g_fh g^{hd}
    for e in (1, 2):
        X = {k_: v for k_, v in dg[e].items()}
        dgi[e] = {k_: -v for k_, v in matmul(matmul(gi, X), gi).items()}
    Gam = {}; dGam = {}
    for a in idx:
        for b in idx:
            for c in idx:
                v = None
                for d_ in idx:
                    if GI(a, d_) is not None and (d_, b, c) in low: v = acc(v, tmul(GI(a, d_), low[(d_, b, c)]))
                if v is not None: Gam[(a, b, c)] = v
                for e in (1, 2):
                    v = None
                    for d_ in idx:
                        if (a, d_) in dgi[e] and (d_, b, c) in low: v = acc(v, tmul(dgi[e][(a, d_)], low[(d_, b, c)]))
                        if GI(a, d_) is not None and (e, d_, b, c) in dlow: v = acc(v, tmul(GI(a, d_), dlow[(e, d_, b, c)]))
                    if v is not None: dGam[(e, a, b, c)] = v
    Ric = {}
    for b in idx:
        for c in idx:
            v = None
            for a in idx:
                if (a, a, b, c) in dGam: v = acc(v, dGam[(a, a, b, c)])
                if (c, a, a, b) in dGam: v = acc(v, -dGam[(c, a, a, b)])
                for d_ in idx:
                    if (a, a, d_) in Gam and (d_, b, c) in Gam: v = acc(v, tmul(Gam[(a, a, d_)], Gam[(d_, b, c)]))
                    if (a, c, d_) in Gam and (d_, a, b) in Gam: v = acc(v, -tmul(Gam[(a, c, d_)], Gam[(d_, a, b)]))
            if v is not None: Ric[(b, c)] = v
    Rmix = {}
    for a in idx:
        for b in idx:
            v = None
            for c in idx:
                if GI(a, c) is not None and (c, b) in Ric: v = acc(v, tmul(GI(a, c), Ric[(c, b)]))
            if v is not None: Rmix[(a, b)] = v
    Rs = sum(Rmix[(a, a)] for a in idx)
    # fluid
    X = -(gv[(0, 0)] + 2 * _tshift(gv[(0, 3)], 1) + _tshift(gv[(3, 3)], 2))
    ut = tpow(X, -0.5)
    dH = tlog(ut); dH[0] = dH[0] + nu / 2; dH[2] = dH[2] + c2; dH[4] = dH[4] + c4
    dH[0] = 0.0 * dH[0]           # dH has no t^0 part by construction (u^t_static = e^{-nu/2})
    eps0, p0, dedp, dd = B["eps"], B["p"], B["dedp"], B["ddedp"]
    A = eps0 + p0
    dH2 = tmul(dH, dH)
    pj = tconst(p0, n) + A * dH + 0.5 * A * (1 + dedp) * dH2
    ej = tconst(eps0, n) + A * dedp * dH + 0.5 * A * (dedp * (1 + dedp) + A * dd) * dH2
    if delta_eps is not None: ej = ej + delta_eps
    uu = {0: ut, 3: _tshift(ut, 1)}
    ul = {a: sum(tmul(gv[(a, b)], uu[b]) for b in (0, 3) if (a, b) in gv) for a in (0, 3)}
    epp = ej + pj
    def T(a, b):
        v = tconst(0.0, n)
        if a in uu and b in ul: v = v + tmul(epp, tmul(uu[a], ul[b]))
        if a == b: v = v + pj
        return v
    out = {}
    for key, (a, b) in dict(tt=(0, 0), rr=(1, 1), thth=(2, 2), phph=(3, 3), rth=(1, 2), tph=(0, 3)).items():
        Gv = Rmix.get((a, b), tconst(0.0, n)) - (0.5 * Rs if a == b else 0.0)
        out[key] = Gv - 8 * PI * T(a, b)
    out["eps"] = ej; out["p"] = pj; out["dH"] = dH; out["ut"] = ut
    return out
def _tshift(x, k):
    o = np.zeros_like(x); o[k:] = x[:NT - k]; return o
