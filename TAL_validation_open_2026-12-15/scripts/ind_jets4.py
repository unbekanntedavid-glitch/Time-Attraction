#!/usr/bin/env python3
"""ind_jets4.py - Einstein-aether + TAL action density on the fourth-order Hartle-Thorne background (item 1, O(Omega^4)).
Generalises ind_jets.py: jets in s = w (degree < NS) and t = Omega (degree < NT) with NS, NT set at run time; the metric to
O(Omega^4) comes from the ht4_core functions (h, k, m to Omega^4, frame dragging to Omega^3); the aether coordinate velocity
V and the TAL scalar phi are arbitrary jets supplied by the caller together with their partial derivatives; the scalar enters
with its kinetic term, so the density is the full matter-sector action density
    D = sqrt(-g) [ L_ae / (16 pi) - g^{ij} d_i phi d_j phi / (8 pi x) + phi J ],   J = (eps + p) gamma^2 - p,
with L_ae and the conventions of ind_jets.py (signature -+++, u = N (d_t + V)).  The geometry (metric, inverse, Christoffels,
sqrt(-g), fluid four-velocity, eps and p from the first integral to O(Omega^4)) is computed once per point set and reused.
--check: (i) with the Omega^4 functions set to zero and NT = 3 the density reproduces ind_jets.density to round-off;
(ii) flat-space limits as in ind_jets.py.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math, sys
import numpy as np
import ht4_core as HC
PI = math.pi
NS, NT = 3, 5
# coupling models of the rescue study (admixture metric, cubic galileon); defaults = TAL
CPL = dict(active=False, c0=1.0, fr=0.0, kT=1.0, kgal=0.0)
def set_coupling(c0=1.0, fr=0.0, kT=1.0, kgal=0.0):
    CPL.update(active=bool(c0 != 1.0 or fr != 0.0 or kT != 1.0), c0=float(c0), fr=float(fr), kT=float(kT), kgal=float(kgal))
def set_orders(ns, nt):
    global NS, NT
    NS, NT = ns, nt; HC.NT = nt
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
                bk = b[k]
                for l in range(NT - j):
                    out[i + k, j + l] += ai * bk[l]
    return out
def jadd(*xs):
    xs = [x for x in xs if x is not None]
    if not xs: return None
    out = xs[0].copy()
    for x in xs[1:]: out = out + x
    return out
def jscale(a, c): return None if a is None else a * c
def jpow(x, p):
    cs = [1.0]
    for n in range(1, NS + NT): cs.append(cs[-1] * (p - n + 1) / n)
    x0 = x[0, 0]; y = x / x0; y[0, 0] = 0.0
    out = jconst(np.ones_like(x0)) * cs[0]; yn = jconst(np.ones_like(x0))
    for c in cs[1:]:
        yn = jmul(yn, y)
        if not np.any(yn): break
        out = out + c * yn
    return out * (x0 ** p)
def jlog(x):
    x0 = x[0, 0]; y = x / x0; y[0, 0] = 0.0; out = jconst(np.log(x0)); yn = jconst(np.ones_like(x0))
    for n in range(1, NS + NT):
        yn = jmul(yn, y)
        if not np.any(yn): break
        out = out + ((-1) ** (n + 1) / n) * yn
    return out
def lift(tj):
    """t-jet (NTc, n) -> (NS, NT, n) jet."""
    out = np.zeros((NS, NT, tj.shape[-1])); m = min(NT, tj.shape[0]); out[0, :m] = tj[:m]; return out
# ---------------------------------------------------------------- geometry
def geometry(r, th, B, F, c2=0.0, c4=0.0, delta_eps=None):
    """B: static background arrays (nu, nu1, nu2, lam, lam1, lam2, eps, p, dedp, ddedp); F: HT functions name -> (f, f1, f2)
    (names of ht4_core.UNK; missing = 0).  Returns geometry dict of (NS, NT, n) jets."""
    n = r.size; z = np.zeros(n)
    def f(name): return F.get(name, (z, z, z))
    S, C = np.sin(th), np.cos(th)
    P2, P4, B3 = HC.legendre(2, th), HC.legendre(4, th), HC.b3(th)
    R_ = HC.radial
    h = R_(n, 2, *f("h0")) + R_(n, 2, *f("h2"), ang=P2) + R_(n, 4, *f("h40")) + R_(n, 4, *f("h42"), ang=P2) + R_(n, 4, *f("h44"), ang=P4) 
    m = R_(n, 2, *f("m0")) + R_(n, 2, *f("m2"), ang=P2) + (R_(n, 4, *f("m40")) + R_(n, 4, *f("m42"), ang=P2) + R_(n, 4, *f("m44"), ang=P4))
    k = R_(n, 2, *f("k2"), ang=P2) + (R_(n, 4, *f("k42"), ang=P2) + R_(n, 4, *f("k44"), ang=P4))
    w = R_(n, 1, *f("w1")) + (R_(n, 3, *f("w31")) + R_(n, 3, *f("w33"), ang=B3))
    nu, nu1, nu2, lam, lam1, lam2 = B["nu"], B["nu1"], B["nu2"], B["lam"], B["lam1"], B["lam2"]
    prim = HC.prim
    enu = prim(n, 0, np.exp(nu), np.exp(nu) * nu1, 0, np.exp(nu) * (nu2 + nu1 ** 2))
    elam = prim(n, 0, np.exp(lam), np.exp(lam) * lam1, 0, np.exp(lam) * (lam2 + lam1 ** 2))
    e2lam_r = prim(n, 0, np.exp(2 * lam) / r, np.exp(2 * lam) * (2 * lam1 / r - 1 / r ** 2), 0, 0 * r)
    r2 = prim(n, 0, r * r, 2 * r, 0, 2.0)
    s2 = prim(n, 0, S * S, 0, 2 * S * C, 0, 0, 2 * (C * C - S * S))
    one2k = 1.0 + 2.0 * k
    G = {(0, 0): -1.0 * (enu * (1.0 + 2.0 * h)) + r2 * s2 * one2k * w * w, (0, 3): -1.0 * (r2 * s2 * one2k * w),
         (1, 1): elam + 2.0 * (e2lam_r * m), (2, 2): r2 * one2k, (3, 3): r2 * s2 * one2k}
    G[(3, 0)] = G[(0, 3)]
    g = {kk: lift(v.d[0]) for kk, v in G.items()}
    dg = {1: {kk: lift(v.d[1]) for kk, v in G.items()}, 2: {kk: lift(v.d[2]) for kk, v in G.items()}, 3: {}}
    # inverse metric (Neumann series around the diagonal static part)
    g0i = {a: 1.0 / g[(a, a)][0, 0] for a in range(4)}
    dl = {}
    for (a, b), v in g.items():
        vv = v.copy()
        if a == b: vv[0, 0] = 0.0
        if np.any(vv): dl[(a, b)] = vv
    gi = {(a, a): jconst(g0i[a]) for a in range(4)}
    term = {kk: v for kk, v in gi.items()}
    for _ in range(NT - 1):
        new = {}
        for (a, c), x in term.items():
            for (c2_, b), y in dl.items():
                if c2_ != c: continue
                v = -jmul(x, y) * g0i[b]; new[(a, b)] = new[(a, b)] + v if (a, b) in new else v
        term = new
        for kk, v in term.items(): gi[kk] = gi[kk] + v if kk in gi else v
    def GI(a, b): return gi.get((a, b))
    def dG(c, a, b): return dg[c].get((a, b)) if c in (1, 2) else None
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
    det = jmul(jadd(jmul(g[(0, 3)], g[(0, 3)]), jscale(jmul(g[(0, 0)], g[(3, 3)]), -1.0)), jmul(g[(1, 1)], g[(2, 2)]))
    sqrtg = jpow(det, 0.5)
    # fluid: U = U^t (1, 0, 0, t)
    Wf = {0: jconst(np.ones(n)), 3: np.zeros((NS, NT, n))}
    if NT > 1: Wf[3][0, 1] = 1.0
    Wfl = {a: jadd(*[jmul(g[(a, b)], Wf[b]) for b in (0, 3) if (a, b) in g]) for a in (0, 3)}
    Xf = jscale(jadd(jmul(Wfl[0], Wf[0]), jmul(Wfl[3], Wf[3])), -1.0)
    Ut = jpow(Xf, -0.5)
    dH = jlog(Ut); dH[0, 0] = 0.0          # ln u^t + nu/2 (the static part cancels)
    if NT > 2: dH[0, 2] += c2
    if NT > 4: dH[0, 4] += c4
    A = B["eps"] + B["p"]; dH2 = jmul(dH, dH)
    eps = jconst(B["eps"]) + A * B["dedp"] * dH + 0.5 * A * (B["dedp"] * (1 + B["dedp"]) + A * B["ddedp"]) * dH2
    p = jconst(B["p"]) + A * dH + 0.5 * A * (1 + B["dedp"]) * dH2
    if delta_eps is not None: eps = eps + delta_eps
    Ul = {a: jmul(Ut, Wfl[a]) for a in (0, 3)}       # U_a (lower), a = t, phi
    return dict(n=n, r=r, th=th, g=g, dg=dg, gi=gi, Gam=Gam, sqrtg=sqrtg, Ul=Ul, eps=eps, p=p, dH=dH)
# ---------------------------------------------------------------- matter density
def density(geo, W, dW, phi, dphi, cpl, x, parts=("ae", "tal", "kin"), d2phi=None):
    """W: dict mu -> jet of the coordinate vector (1, V^r, V^th, V^ph) (W[0] = 1); dW[c][mu] = d_c W^mu (c = 1, 2, 3).
    phi: jet of the scalar; dphi[c]: d_c phi.  Returns dict of jets for the requested parts."""
    n = geo["n"]; g = geo["g"]; gi = geo["gi"]; Gam = geo["Gam"]; dg = geo["dg"]
    def G(a, b): return g.get((a, b))
    def GI(a, b): return gi.get((a, b))
    def dG(c, a, b): return dg[c].get((a, b)) if c in (1, 2) else None
    out = {}
    def lower(vec):
        return {a: jadd(*[jmul(G(a, b), vec[b]) for b in range(4) if G(a, b) is not None and vec.get(b) is not None]) for a in range(4)}
    Wl = lower(W)
    X = jscale(jadd(*[jmul(Wl[a], W[a]) for a in range(4) if W.get(a) is not None and Wl[a] is not None]), -1.0)
    N = jpow(X, -0.5)
    u = {a: jmul(N, W[a]) if W.get(a) is not None else None for a in range(4)}
    if "ae" in parts:
        N3 = jmul(N, jmul(N, N)); du = {}
        for c in (1, 2, 3):
            acc = None
            for (a, b) in g.keys():
                d_ = dG(c, a, b)
                if d_ is not None and W.get(a) is not None and W.get(b) is not None: acc = jadd(acc, jmul(d_, jmul(W[a], W[b])))
            for b in (1, 2, 3):
                if dW[c].get(b) is not None and Wl[b] is not None: acc = jadd(acc, jscale(jmul(Wl[b], dW[c][b]), 2.0))
            dN = jscale(jmul(N3, jscale(acc, -1.0)), -0.5) if acc is not None else None
            du[c] = {a: jadd(jmul(dN, W[a]) if (dN is not None and W.get(a) is not None) else None, jmul(N, dW[c].get(a)) if dW[c].get(a) is not None else None) for a in range(4)}
        Du = {}
        for c in range(4):
            for b in range(4):
                acc = du[c][b] if c in du else None
                for d in range(4):
                    gm = Gam.get((b, c, d))
                    if gm is not None and u[d] is not None: acc = jadd(acc, jmul(gm, u[d]))
                Du[(c, b)] = acc
        c1, c2, c3, c4 = cpl
        Dl = {(a, b): jadd(*[jmul(G(b, d), Du[(a, d)]) for d in range(4) if G(b, d) is not None and Du[(a, d)] is not None]) for a in range(4) for b in range(4)}
        Dup = {(a, b): jadd(*[jmul(GI(a, c), Du[(c, b)]) for c in range(4) if GI(a, c) is not None and Du[(c, b)] is not None]) for a in range(4) for b in range(4)}
        t_c1 = jadd(*[jmul(Dup[(a, b)], Dl[(a, b)]) for a in range(4) for b in range(4) if Dup[(a, b)] is not None and Dl[(a, b)] is not None])
        div = jadd(*[Du[(a, a)] for a in range(4) if Du[(a, a)] is not None]); t_c2 = jmul(div, div)
        t_c3 = jadd(*[jmul(Du[(a, b)], Du[(b, a)]) for a in range(4) for b in range(4) if Du[(a, b)] is not None and Du[(b, a)] is not None])
        acc_up = {b: jadd(*[jmul(u[a], Du[(a, b)]) for a in range(4) if Du[(a, b)] is not None and u[a] is not None]) for b in range(4)}
        acc_lo = lower(acc_up)
        t_c4 = jadd(*[jmul(acc_up[b], acc_lo[b]) for b in range(4) if acc_up[b] is not None and acc_lo[b] is not None])
        Lae = jscale(jadd(jscale(t_c1, c1), jscale(t_c2, c2), jscale(t_c3, c3), jscale(t_c4, -c4)), -1.0)
        out["ae"] = jmul(geo["sqrtg"], Lae) / (16 * PI)
    if "tal" in parts or "J" in parts:
        gam = jscale(jadd(*[jmul(geo["Ul"][a], u[a]) for a in (0, 3) if u[a] is not None]), -1.0)
        if CPL["active"]:      # admixture: J = c0 (eps - 3 fr p) + kT (eps + p)(gamma^2 - 1)
            ep = jadd(geo["eps"], geo["p"])
            Jj = jadd(jscale(jadd(geo["eps"], jscale(geo["p"], -3.0 * CPL["fr"])), CPL["c0"]),
                      jscale(jadd(jmul(ep, jmul(gam, gam)), jscale(ep, -1.0)), CPL["kT"]))
        else:
            Jj = jadd(jmul(jadd(geo["eps"], geo["p"]), jmul(gam, gam)), jscale(geo["p"], -1.0))
        if "J" in parts: out["J"] = Jj
        if "tal" in parts: out["tal"] = jmul(geo["sqrtg"], jmul(phi, Jj))
    if "kin" in parts:
        acc = None
        for i in (1, 2, 3):
            for j in (1, 2, 3):
                gij = GI(i, j)
                if gij is None or dphi.get(i) is None or dphi.get(j) is None: continue
                acc = jadd(acc, jmul(gij, jmul(dphi[i], dphi[j])))
        out["kin"] = jscale(jmul(geo["sqrtg"], acc), -1.0 / (8 * PI * x))
    if "gal" in parts and CPL["kgal"] != 0.0 and d2phi is not None:
        # cubic galileon  sqrt(-g) k X box(phi) / (4 pi x),  X = -1/2 g^ij d_i phi d_j phi,
        # box(phi) = g^ij d_i d_j phi - g^mn Gamma^l_mn d_l phi   (stationary fields: no t derivatives)
        acc = None
        for i in (1, 2, 3):
            for j in (1, 2, 3):
                gij = GI(i, j)
                if gij is None or dphi.get(i) is None or dphi.get(j) is None: continue
                acc = jadd(acc, jmul(gij, jmul(dphi[i], dphi[j])))
        box = None
        for i in (1, 2, 3):
            for j in (1, 2, 3):
                gij = GI(i, j); d2 = d2phi.get((i, j))
                if gij is None or d2 is None: continue
                box = jadd(box, jmul(gij, d2))
        for m_ in range(4):
            for n_ in range(4):
                gmn = GI(m_, n_)
                if gmn is None: continue
                for l_ in (1, 2, 3):
                    gm = Gam.get((l_, m_, n_))
                    if gm is None or dphi.get(l_) is None: continue
                    box = jadd(box, jscale(jmul(gmn, jmul(gm, dphi[l_])), -1.0))
        if acc is not None and box is not None:
            out["gal"] = jscale(jmul(geo["sqrtg"], jmul(acc, box)), -0.5 * CPL["kgal"] / (4 * PI * x))
    return out
# ---------------------------------------------------------------- field construction helpers
def triad(th, ph):
    S, C, Sp, Cp = np.sin(th), np.cos(th), np.sin(ph), np.cos(ph)
    er = np.stack([S * Cp, S * Sp, C]); et = np.stack([C * Cp, C * Sp, -S]); ep = np.stack([-Sp, Cp, 0 * th])
    return er, et, ep
def ang_parts(Tfun, th, ph):
    """Cartesian vector field T(n) (function of th, ph, may be complex) -> angular factors of the coordinate components
    A_r = T.e_r, A_th = T.e_th, A_ph = T.e_ph / sin th and their th, ph derivatives (complex step, exact to round-off)."""
    h = 1e-30
    def comps(t_, p_):
        T = Tfun(t_, p_); er, et, ep = triad(t_, p_)
        return np.stack([(T * er).sum(0), (T * et).sum(0), (T * ep).sum(0) / np.sin(t_)])
    A = np.real(comps(th + 0j, ph + 0j))
    At = np.imag(comps(th + 1j * h, ph + 0j)) / h
    Ap = np.imag(comps(th + 0j, ph + 1j * h)) / h
    return A, At, Ap
def add_vec(W, dW, ds, dt, r, fr, fr1, A, At, Ap):
    """add f(r) * structure at order s^ds t^dt: V^r = f A_r, V^th = f A_th / r, V^ph = f A_ph / r."""
    rad = {1: (fr, fr1), 2: (fr / r, fr1 / r - fr / r ** 2), 3: (fr / r, fr1 / r - fr / r ** 2)}
    for i, mu in enumerate((1, 2, 3)):
        v, v1 = rad[mu]
        W[mu][ds, dt] += v * A[i]; dW[1][mu][ds, dt] += v1 * A[i]; dW[2][mu][ds, dt] += v * At[i]; dW[3][mu][ds, dt] += v * Ap[i]
def empty_aether(n):
    W = {0: jconst(np.ones(n)), 1: jzero(n), 2: jzero(n), 3: jzero(n)}
    dW = {c: {0: None, 1: jzero(n), 2: jzero(n), 3: jzero(n)} for c in (1, 2, 3)}
    return W, dW
def add_scalar(phi, dphi, ds, dt, fr, fr1, Y, Yt, Yp):
    phi[ds, dt] += fr * Y; dphi[1][ds, dt] += fr1 * Y; dphi[2][ds, dt] += fr * Yt; dphi[3][ds, dt] += fr * Yp
def ang_scalar2(Yfun, th, ph, h2=1e-5):
    """second angular derivatives (Ytt, Ytp, Ypp): central differences of the complex-step first derivatives."""
    h = 1e-30
    Yt = lambda t_, p_: np.imag(Yfun(t_ + 1j * h, p_ + 0j)) / h
    Yp = lambda t_, p_: np.imag(Yfun(t_ + 0j, p_ + 1j * h)) / h
    Ytt = (Yt(th + h2, ph) - Yt(th - h2, ph)) / (2 * h2); Ytp = (Yt(th, ph + h2) - Yt(th, ph - h2)) / (2 * h2)
    Ypp = (Yp(th, ph + h2) - Yp(th, ph - h2)) / (2 * h2)
    return Ytt, Ytp, Ypp
def ang_scalar(Yfun, th, ph):
    h = 1e-30
    Y = np.real(Yfun(th + 0j, ph + 0j)); Yt = np.imag(Yfun(th + 1j * h, ph + 0j)) / h; Yp = np.imag(Yfun(th + 0j, ph + 1j * h)) / h
    return Y, Yt, Yp
