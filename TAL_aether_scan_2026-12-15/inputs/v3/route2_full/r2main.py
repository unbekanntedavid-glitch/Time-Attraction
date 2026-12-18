#!/usr/bin/env python3
"""r2main.py - Route 2 (Foutch-type spin precession) alpha2-hat of TAL + Einstein-aether neutron stars at O(w^2 Omega^2):
terms (a) kinematic, (b) l = 2 Hartle-Thorne deformation, (c) aether / scalar response, summed.
Method: the body Lagrangian L(w, Omega, psi) = int [ TAL density - ell_aether / 16 pi ] d^3x (+ scalar on-shell part) is evaluated
pointwise in 3D (r, theta, phi Gauss / uniform quadrature) with the exact nonlinear densities (sympy: r2f_sym for the aether,
explicit gamma_rel for TAL) on the O(Omega^2) metric.  By the two-parameter 2n+1 rule (T-symmetry: spatial aether velocity has no
(w Omega)^{even} parts) the w^2 Omega^2 coefficient needs only the fields of order (1,0) [dipole aether f, g], (0,1) [fluid rotation,
frame dragging, aether rotation a = Omega_ae / Omega], (1,1) [scalar phi11, l = 1] and (0,2) [Hartle-Thorne l = 2 metric h2, k2, m2,
fluid p2, scalar phi02]; l = 0 parts of (0,2) are isotropic in psi and drop out.  Metric responses at (1,1), (2,0) and fluid responses
to the aether enter at second order in the small couplings (x^2, x c, c^2) and are omitted.
alpha2-hat = 4 [L(0) - L(pi/2)] / (I Omega^2 w^2)  (Foutch definition, same sign convention as route2_tal.py).
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, "gaps_2026-12-14"))
import sigma_prime as SPm, sp_core as S, stab, r2f_sym, scalar_boost as SB
import ht as HTm
PI = math.pi
FE = {}
def r2f():
    if not FE:
        fe, fg, fh, Ssym = r2f_sym.lambdified(); FE.update(fe=fe, fg=fg, fh=fh)
    return FE

def gl_panels(a, b, npan, k=4):
    x, w = np.polynomial.legendre.leggauss(k); e = np.linspace(a, b, npan + 1); T, Wt = [], []
    for i in range(npan):
        T.append(e[i] + (e[i + 1] - e[i]) * (x + 1) / 2); Wt.append(w * (e[i + 1] - e[i]) / 2)
    return np.concatenate(T), np.concatenate(Wt)

class Model:
    def __init__(self, eos, M, bench, rout_fac=100.0, nth=16, nph=16, npan=(64, 48)):
        self.st = st = S.StarEOS(SPm.make_eos(eos), M, SPm.ALPHA_Y, name=eos); self.eos, self.M = eos, M
        self.cpl = SB.BENCH[bench]; self.bench = bench; self.L = SPm.sym()["L"]
        self.ht = HTm.HT(st); self.I = self.ht.I
        R = st.R; edges = np.unique(np.r_[np.geomspace(st.r_start, 0.05 * R, 17), np.linspace(0.05 * R, 0.8 * R, npan[0] // 2 + 1), np.linspace(0.8 * R, R, npan[0] + 1)])
        T, Wt = [], []
        for a_, b_ in zip(edges[:-1], edges[1:]):          # interior panels resolve the crust (de/dP peaks near 0.9 R)
            x_, w_ = gl_panels(math.log(a_), math.log(b_), 1); T.append(x_); Wt.append(w_)
        t3, t4 = gl_panels(math.log(R), math.log(rout_fac * R), npan[1])
        self.t = np.r_[np.concatenate(T), t3]; self.wt = np.r_[np.concatenate(Wt), t4]; self.r = np.exp(self.t); self.inside = self.r < R
        th, wth = np.polynomial.legendre.leggauss(nth); self.th = PI * (th + 1) / 2; self.wth = wth * PI / 2
        self.ph = np.linspace(0, 2 * PI, nph, endpoint=False); self.wph = 2 * PI / nph
        r = self.r; fl = st.fields(r); self.nu, self.nu1, self.lam, self.lam1, self.eps, self.p, self.phi0 = fl
        self.eps = np.where(self.inside, self.eps, 0.0); self.p = np.where(self.inside, self.p, 0.0)
        w = np.array([self.ht.wbar(x) for x in r]); self.wb, self.wb1 = w[:, 0], w[:, 1]
        hf = [self.ht.fields(x) for x in r]
        for k in ("h2", "k2", "m2", "p2", "h1", "k1", "dedp"):
            setattr(self, k, np.array([q[k] for q in hf]))
        e = 1e-4; self.m21 = np.array([(self.ht.fields(x * (1 + e))["m2"] - self.ht.fields(x * (1 - e))["m2"]) / (2 * e * x) for x in r])
        self.dedp = np.where(self.inside, self.dedp, 0.0); self.p2 = np.where(self.inside, self.p2, 0.0)
        self.prof = {}

    # ---------------------------------------------------------------- (1,0): dipole aether profile
    def profile(self, kT):
        if kT not in self.prof:
            tw, f, g = SB.W1(self.st, self.L, self.cpl, kT, 1600)
            rw = np.exp(tw); f1 = np.gradient(f, tw) / rw; g1 = np.gradient(g, tw) / rw
            self.prof[kT] = (tw, f, g, f1, g1)
        tw, f, g, f1, g1 = self.prof[kT]
        return [np.interp(self.t, tw, q) for q in (f, g, f1, g1)]

    # ---------------------------------------------------------------- (0,1): aether rotation a(r) = Omega_ae / Omega
    def solve_a(self, kT, rout_fac=1e3, n=(300, 300), mode="self"):
        st = self.st; R = st.R
        tn = np.unique(np.r_[np.linspace(math.log(st.r_start), math.log(R), n[0]), np.linspace(math.log(R), math.log(rout_fac * R), n[1])])
        if mode == "static": return tn, np.zeros_like(tn)
        if mode == "zamo": return tn, np.array([self.ht.wbar(x)[0] for x in np.exp(tn)])
        F = r2f(); Ne = tn.size - 1; K = np.zeros((tn.size, tn.size)); b = np.zeros(tn.size)
        thq, wthq = self.th, self.wth; s, c = np.sin(thq), np.cos(thq); c1, c2, c3, c4 = [self.cpl[k] for k in ("c1", "c2", "c3", "c4")]
        for gq in (0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3)):
            tm = tn[:-1] + gq * np.diff(tn); dt = np.diff(tn); r = np.exp(tm)
            fl = st.fields(r); nu, nu1, lam, lam1, eps, p, phi = fl; ins = r < R; eps = np.where(ins, eps, 0); p = np.where(ins, p, 0)
            wb = np.array([self.ht.wbar(x) for x in r]); w0, w1 = wb[:, 0], wb[:, 1]
            for j in range(thq.size):
                S_, C_ = s[j], c[j]; z = np.zeros_like(r)
                Aa = -np.exp(nu); Ar = -nu1 * np.exp(nu); B = np.exp(lam); Br = lam1 * np.exp(lam); Ct = r * r; Ctr = 2 * r
                D = r * r * S_ ** 2; Dr = 2 * r * S_ ** 2; Dth = 2 * r * r * S_ * C_
                args0 = [z] * 12
                met = lambda Ev, Er, Eth: [Aa, Ar, z, B, Br, z, Ct, Ctr, z, D, Dr, Dth + z, Ev, Er, Eth]
                Hf = F["fh"](*args0, *met(z, z, z), c1, c2, c3, c4)
                idx = lambda i, j_: (i * 12 - i * (i - 1) // 2) + (j_ - i) if j_ >= i else (j_ * 12 - j_ * (j_ - 1) // 2) + (i - j_)
                Hm = {(i, k): np.broadcast_to(Hf[idx(i, k)], r.shape) for i in (2, 5, 8) for k in (2, 5, 8)}
                d = 1e-6; E1 = -r * r * S_ ** 2 * w0; E1r = -(2 * r * w0 + r * r * w1) * S_ ** 2; E1th = -2 * r * r * S_ * C_ * w0
                gp = F["fg"](*args0, *met(d * E1, d * E1r, d * E1th), c1, c2, c3, c4); gm = F["fg"](*args0, *met(-d * E1, -d * E1r, -d * E1th), c1, c2, c3, c4)
                G = {i: (np.broadcast_to(gp[i], r.shape) - np.broadcast_to(gm[i], r.shape)) / (2 * d) for i in (2, 5, 8)}
                c0 = r * S_ * np.exp(-nu / 2); c0r = S_ * np.exp(-nu / 2) * (1 - r * nu1 / 2); c0t = r * C_ * np.exp(-nu / 2)
                # W locals as linear maps of (a_left, a_right) via shape functions
                N0, N1 = 1 - gq, gq; d0, d1 = -1 / (r * dt), 1 / (r * dt)
                loc = {2: (c0 * N0, c0 * N1), 5: (c0r * N0 + c0 * d0, c0r * N1 + c0 * d1), 8: (c0t * N0, c0t * N1)}
                wq = 0.5 * dt * r * wthq[j] * 2 * PI * (-1.0 / (16 * PI))     # Lagrangian = - ell / 16 pi
                for ia in range(2):
                    for ib in range(2):
                        val = sum(Hm[(i, k)] * loc[i][ia] * loc[k][ib] for i in (2, 5, 8) for k in (2, 5, 8))
                        np.add.at(K, (np.arange(Ne) + ia, np.arange(Ne) + ib), wq * val)
                    np.add.at(b, np.arange(Ne) + ia, -wq * sum(G[i] * loc[i][ia] for i in (2, 5, 8)))
            # TAL: + int sqrt(-g) phi (e+P) e^-nu r^2 sin^2 th (1 - a)^2 ; angular int sin^3 = 4/3, times 2 pi
            vol = np.exp((nu + lam) / 2) * r * r; T = kT * (8 * PI / 3) * vol * phi * (eps + p) * np.exp(-nu) * r * r * 0.5 * dt * r
            N = (1 - gq, gq)
            for ia in range(2):
                for ib in range(2):
                    np.add.at(K, (np.arange(Ne) + ia, np.arange(Ne) + ib), 2 * T * N[ia] * N[ib])
                np.add.at(b, np.arange(Ne) + ia, 2 * T * N[ia])
        # Lagrangian = 1/2 a K a - b a (+ const); stationary: K a = b, Dirichlet a = 0 at r_out
        a = np.zeros(tn.size); a[:-1] = np.linalg.solve(K[:-1, :-1], b[:-1])
        return tn, a

    # ---------------------------------------------------------------- (0,2) scalar phi02 (l = 2) and (1,1) scalar phi11 (l = 1)
    def scalars(self, a_prof, kT_prof, kT=1.0):
        st = self.st; tn, an = a_prof; tg = SB.grid(st, 1600, 1e3)
        def a_of(tm): return np.interp(tm, tn, an)
        def phi0p(r):
            e = 1e-5; return (st.fields(r * (1 + e))[6] - st.fields(r * (1 - e))[6]) / (2 * e * r)
        def htf(r):
            q = [self.ht.fields(x) for x in np.atleast_1d(r)]; return {k: np.array([z[k] for z in q]) for k in q[0]}
        def ds_minus(r):
            q = htf(r); fl = st.fields(r); el = np.exp(fl[2]); return q["h2"] + q["m2"] * el / r + 2 * q["k2"] - 2 * q["m2"] * el / r
        def src02(r, tm):
            fl = st.fields(r); nu, lam, eps, p = fl[0], fl[2], fl[4], fl[5]; ins = r < st.R; eps = np.where(ins, eps, 0); p = np.where(ins, p, 0)
            q = htf(r); dedp = np.where(ins, q["dedp"], 0); p2 = np.where(ins, q["p2"], 0)
            J02 = dedp * (eps + p) * p2 + kT * (eps + p) * np.exp(-nu) * r * r * (1 - a_of(tm)) ** 2 * (-2.0 / 3)
            e = 1e-4; dsp = (ds_minus(r * (1 + e)) - ds_minus(r * (1 - e))) / (2 * e * r)
            dbox = np.exp(-lam) * phi0p(r) * dsp + (2 * q["m2"] * np.exp(lam) / r) * SPm.ALPHA_Y * eps
            return J02 + dbox / SPm.ALPHA_Y
        phi02 = SB.solve_l(st, 2, src02, tg)
        f, g, f1, g1 = None, None, None, None
        self.profile(kT_prof); tw, fw, gw, _, _ = self.prof[kT_prof]
        def src11(r, tm):
            fl = st.fields(r); nu, eps, p = fl[0], fl[4], fl[5]; ins = r < st.R
            return np.where(ins, -2 * (eps + p) * np.exp(-nu / 2) * r * (1 - a_of(tm)) * np.interp(tm, tw, gw), 0.0)
        phi11 = SB.solve_l(st, 1, src11, tg)
        # on-shell scalar (1,1) Lagrangian at psi = pi/2 per w^2 Omega^2: + 1/2 int vol (4 pi / 3) phi1 S1 dr
        tot = 0.0
        for s_, wq in ((0.5 - math.sqrt(15) / 10, 5 / 18), (0.5, 8 / 18), (0.5 + math.sqrt(15) / 10, 5 / 18)):
            tm = tg[:-1] + s_ * np.diff(tg); dt = np.diff(tg); r = np.exp(tm); fl = st.fields(r); vol = np.exp((fl[0] + fl[2]) / 2) * r * r
            P1 = (1 - s_) * phi11[:-1] + s_ * phi11[1:]
            tot += float(np.sum(wq * dt * r * 0.5 * vol * (4 * PI / 3) * P1 * src11(r, tm)))
        return (tg, phi02), tot

    # ---------------------------------------------------------------- 3D Lagrangian
    def lagr(self, w, Om, psi, cfg):
        F = r2f(); r = self.r[:, None, None]; th = self.th[None, :, None]; ph = self.ph[None, None, :]
        s, c = np.sin(th), np.cos(th); P2 = (3 * c * c - 1) / 2; P2t = -3 * s * c
        use = cfg["ht"]; O2 = Om * Om * use
        g_ = lambda a: a[:, None, None]
        nu, nu1, lam, lam1 = g_(self.nu), g_(self.nu1), g_(self.lam), g_(self.lam1)
        h2, k2, m2, h1, k1, m21 = [g_(getattr(self, q)) for q in ("h2", "k2", "m2", "h1", "k1", "m21")]
        wb, wb1 = g_(self.wb), g_(self.wb1)
        Ct = r * r * (1 + 2 * O2 * k2 * P2); Ctr = 2 * r * (1 + 2 * O2 * k2 * P2) + 2 * O2 * r * r * k1 * P2; Ctt = 2 * O2 * r * r * k2 * P2t
        D = Ct * s * s; Dr = Ctr * s * s; Dt = Ctt * s * s + 2 * Ct * s * c
        en = np.exp(nu); el = np.exp(lam)
        A = -en * (1 + 2 * O2 * h2 * P2) + D * Om ** 2 * wb ** 2
        Ar = -en * (nu1 * (1 + 2 * O2 * h2 * P2) + 2 * O2 * h1 * P2) + Om ** 2 * (Dr * wb ** 2 + 2 * D * wb * wb1)
        At = -en * 2 * O2 * h2 * P2t + Om ** 2 * Dt * wb ** 2
        E = -D * Om * wb; Er = -Om * (Dr * wb + D * wb1); Et = -Om * Dt * wb
        mm = m2 * el / r
        B = el * (1 + 2 * O2 * mm * P2); Br = el * lam1 * (1 + 2 * O2 * mm * P2) + el * 2 * O2 * P2 * (m21 * el / r + m2 * el * lam1 / r - m2 * el / r ** 2); Bt = el * 2 * O2 * mm * P2t
        f, g, f1, g1 = [g_(q) for q in self.profile(cfg["kT_prof"])]
        tn, an = cfg["a"]; a = g_(np.interp(self.t, tn, an)); a1 = g_(np.gradient(np.interp(self.t, tn, an), self.t) / self.r)
        wv = np.array([math.sin(psi), 0.0, math.cos(psi)])
        n = (s * np.cos(ph), s * np.sin(ph), c + 0 * ph); tv = (c * np.cos(ph), c * np.sin(ph), -s + 0 * ph); pv = (-np.sin(ph) + 0 * th, np.cos(ph) + 0 * th, 0 * ph + 0 * th)
        wn = sum(wv[i] * n[i] for i in range(3)); wt = sum(wv[i] * tv[i] for i in range(3)); wp = sum(wv[i] * pv[i] for i in range(3))
        c0 = r * s * np.exp(-nu / 2); c0r = s * np.exp(-nu / 2) * (1 - r * nu1 / 2); c0t = r * c * np.exp(-nu / 2)
        Wr = w * f * wn; Wt = w * g * wt; Wp = w * g * wp + Om * c0 * a
        Wr_r = w * f1 * wn; Wt_r = w * g1 * wt; Wp_r = w * g1 * wp + Om * (c0r * a + c0 * a1)
        Wr_th = w * f * wt; Wt_th = -w * g * wn; Wp_th = Om * c0t * a
        Wr_ph = w * f * s * wp; Wt_ph = w * g * c * wp; Wp_ph = -w * g * (s * wn + c * wt)
        shp = np.broadcast_shapes(Wr.shape, D.shape, wn.shape)
        bc = lambda q: np.broadcast_to(q, shp)
        loc = [bc(q) for q in (Wr, Wt, Wp, Wr_r, Wt_r, Wp_r, Wr_th, Wt_th, Wp_th, Wr_ph, Wt_ph, Wp_ph)]
        met = [bc(q) for q in (A, Ar, At, B, Br, Bt, Ct, Ctr, Ctt, D, Dr, Dt, E, Er, Et)]
        wgt = (self.wt * self.r)[:, None, None] * self.wth[None, :, None] * self.wph
        tot = 0.0
        if cfg["ae"]:
            ell = F["fe"](*loc, *met, *[self.cpl[k] for k in ("c1", "c2", "c3", "c4")])
            tot += -float(np.sum(ell * wgt)) / (16 * PI)
        if cfg["tal"]:
            ins = self.inside
            Ai, Ei, Di, Bi, Cti = [q[ins] for q in (met[0], met[12], met[9], met[3], met[6])]
            Wri, Wti, Wpi = [q[ins] for q in loc[:3]]
            up = Wpi / np.sqrt(Di); W2 = Wri ** 2 + Wti ** 2 + Wpi ** 2
            tau = (-Ei * up - np.sqrt(Ei ** 2 * up ** 2 - Ai * (1 + W2))) / Ai
            uft = 1 / np.sqrt(-(Ai + 2 * Ei * Om + Di * Om ** 2)); ufp = uft * Om
            gam = -(Ai * tau * uft + Ei * (tau * ufp + up * uft) + Di * up * ufp)
            sqg = np.sqrt(-(Ai * Di - Ei ** 2) * Bi * Cti)
            P2i = bc(P2)[ins]; eps = bc(g_(self.eps))[ins]; p = bc(g_(self.p))[ins]
            dP = O2 * (eps + p) * bc(g_(self.p2))[ins] * P2i; dE = bc(g_(self.dedp))[ins] * dP
            phi = bc(g_(self.phi0))[ins] + O2 * bc(g_(np.interp(self.t, cfg["phi02"][0], cfg["phi02"][1])))[ins] * P2i
            e_, p_ = eps + dE, p + dP
            tot += float(np.sum(wgt[np.broadcast_to(ins[:, None, None], shp)] * sqg * phi * ((e_ + p_) * gam ** 2 - p_))) if False else float(np.sum(bc(wgt)[ins] * sqg * phi * ((e_ + p_) * gam ** 2 - p_)))
        return tot

    def coef(self, cfg, h=0.02, k=None):
        """[L(0) - L(pi/2)] / (w^2 Omega^2) extrapolated to w, Omega -> 0 (4-point Richardson in w^2, Omega^2)."""
        k = k if k else 0.02 / self.st.R
        Dd = lambda w, O: self.lagr(w, O, 0.0, cfg) - self.lagr(w, O, PI / 2, cfg)
        G = {}
        for w in (h, 2 * h):
            d0 = Dd(w, 0.0)
            for O in (k, 2 * k):
                G[(w, O)] = (Dd(w, O) - d0) / (w * w * O * O)
        X = np.array([[1, w * w, O * O, w * w * O * O] for (w, O) in G]); y = np.array(list(G.values()))
        return float(np.linalg.solve(X, y)[0])
