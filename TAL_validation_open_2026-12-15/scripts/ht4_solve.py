#!/usr/bin/env python3
"""ht4_solve.py - Hartle-Thorne rotating-star background to fourth order in Omega with the ht4_core engine (item 1).
Orders: Omega^1 (frame dragging w1, from ind_background), Omega^2 (l = 0: h0, m0, c2; l = 2: h2, k2, m2), Omega^3 (w31, w33),
Omega^4 (l = 0: h40, m40, c4; l = 2: h42, k42, m42; l = 4: h44, k44, m44).  Fixed central enthalpy (dH(0) = 0); asymptotic
normalisation h -> 0, w -> 0 at large r.  For every order the static linear operator is extracted from the engine by probing
(unknown value / first / second derivative set to 1) and the source by setting the unknowns to 0; the angular dependence is
projected by least squares at Gauss nodes in cos(theta) (residuals reported).  l >= 2: (h', k', m) from the rr, r-theta and
theta-theta minus phi-phi equations, a 2-dimensional linear ODE in (h, k); the tt and theta-theta plus phi-phi equations are
residual checks.  l = 0: m' from tt, h' from rr; at Omega^4 the eps(H) kink at every EOS piece boundary gives a delta function
1/2 (eps+p) Delta(deps/dp) dH2^2 / |H0'| in eps, applied as a jump of m40 (and the l = 2, 4 parts as a check).  Omega^3:
w'' from the t-phi equation (l = 1, 3).  Radial variable: per segment (EOS piece) a mapped coordinate s in [0, 1].
Matching at R: interior particular + A * regular homogeneous, exterior inward particular from r_far + B * decaying homogeneous.
Usage: python3 ht4_solve.py --check  (SLy 1.4: Omega^2 sector against ind_background / item1 Hartle values; Omega^4 residuals)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, math, time, argparse
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); RES = os.path.join(HERE, "..", "results")
import ind_background as BG
import ht4_core as HC
PI = math.pi
def gauss01(n):
    x, w = np.polynomial.legendre.leggauss(2 * n); m = x > 0; return x[m], w[m]
class HT4:
    def __init__(self, st, nseg=300, next_=500, rfar_fac=400.0, nth=8, r0=0.05):
        self.st = st; self.M, self.R = st.M, st.R; self.r0 = r0
        E = st.E
        # EOS boundary radii inside the star
        pb = E.pb * BG.CONV
        rb = []
        from scipy.optimize import brentq
        for P in pb:
            if P < st.pc and P > st.sol.sol(st.R)[1] * 10:
                f = lambda r: st.sol.sol(r)[1] - P
                rb.append(brentq(f, r0 * 1.01, st.R * 0.999999, xtol=1e-14))
        rb = sorted(rb)
        self.rb = rb
        edges = [r0] + rb + [st.R]
        self.segs = []
        for i in range(len(edges) - 1):
            a, b = edges[i], edges[i + 1]
            kind = "last" if i == len(edges) - 2 else "mid"
            self.segs.append(dict(a=a, b=b, kind=kind, n=nseg))
        self.segs.append(dict(a=st.R, b=st.R * rfar_fac, kind="ext", n=next_))
        mu, _ = gauss01(nth); self.th = np.arccos(mu); self.nth = nth
        for sg in self.segs:
            s = np.linspace(0, 1, sg["n"]); sg["s"] = s; sg["r"] = self.rmap(sg, s); sg["drds"] = self.drds(sg, s)
        self._proj_mats()
        self.F = {}      # name -> list per segment of (f, f1, f2) arrays on the segment grid
        self.const = dict(c2=0.0, c4=0.0)
    # ------------------------------------------------------------ radial maps
    @staticmethod
    def rmap(sg, s):
        a, b = sg["a"], sg["b"]
        if sg["kind"] == "mid": return a + (b - a) * (1 - np.cos(PI * s)) / 2
        if sg["kind"] == "last": return a + (b - a) * (1 - (1 - s) ** 4)
        return a * np.exp(s * math.log(b / a))
    @staticmethod
    def drds(sg, s):
        a, b = sg["a"], sg["b"]
        if sg["kind"] == "mid": return (b - a) * PI * np.sin(PI * s) / 2
        if sg["kind"] == "last": return (b - a) * 4 * (1 - s) ** 3
        return a * math.log(b / a) * np.exp(s * math.log(b / a))
    # ------------------------------------------------------------ background arrays
    def bgarr(self, r, nudge=None):
        """static background; nudge[i] = -1 / +1 evaluates the EOS derivatives (deps/dp, d2eps/dp2) just below / above the
        pressure at r[i] (segment ends at EOS boundaries take the derivative of their own piece)."""
        st = self.st; E = st.E; n = r.size
        out = {k: np.zeros(n) for k in ("nu", "nu1", "nu2", "lam", "lam1", "lam2", "eps", "p", "dedp", "ddedp")}
        for i, rr in enumerate(r):
            nu, nu1, lam, lam1, e, p, dedp = st.bg(rr)
            if nudge is not None and nudge[i] != 0 and rr < st.R and p > 0:
                dedp = E(p * (1 + 1e-9 * nudge[i]))[1]
            if rr >= st.R:
                M = st.M; f = 1 - 2 * M / rr
                nu2 = -2 * M * (2 * rr - 2 * M) / (rr * rr * f) ** 2; lam2 = -nu2; dd = 0.0
            else:
                m = rr * (1 - math.exp(-lam)) / 2; dm = 4 * PI * rr * rr * e; dp = -(e + p) * nu1 / 2; de = dedp * dp
                N = 2 * (m + 4 * PI * rr ** 3 * p); dN = 2 * (dm + 12 * PI * rr * rr * p + 4 * PI * rr ** 3 * dp)
                Dn = rr * (rr - 2 * m); dDn = 2 * rr - 2 * m - 2 * rr * dm
                nu2 = (dN * Dn - N * dDn) / Dn ** 2
                N2 = 2 * (4 * PI * rr ** 3 * e - m); dN2 = 2 * (12 * PI * rr * rr * e + 4 * PI * rr ** 3 * de - dm)
                lam2 = (dN2 * Dn - N2 * dDn) / Dn ** 2
                dd = self.ddedp(p * (1 + 1e-9 * nudge[i]) if (nudge is not None and nudge[i] != 0) else p)
            for k, v in zip(("nu", "nu1", "nu2", "lam", "lam1", "lam2", "eps", "p", "dedp", "ddedp"), (nu, nu1, nu2, lam, lam1, lam2, e, p, dedp, dd)):
                out[k][i] = v
        return out
    def ddedp(self, p_geo):
        E = self.st.E; p = max(p_geo, 0.0) / BG.CONV
        if p <= 0: return 0.0
        i = int(np.searchsorted(E.pb, p)); g, k, a = E.g[i], E.k[i], E.a[i]; rho = (p / k) ** (1.0 / g)
        return (1 + a) / g * rho / p ** 2 * (1.0 / g - 1) / BG.CONV
    def dedp_jumps(self):
        """(r_b, Delta deps/dp = outer-side minus inner-side ... sign: value just outside (lower p) minus just inside)."""
        E = self.st.E; out = []
        for rb in self.rb:
            p = self.st.sol.sol(rb)[1] / BG.CONV
            i = int(np.searchsorted(E.pb, p * (1 - 1e-9)))
            vals = []
            for j in (i, i + 1):
                g, k, a = E.g[j], E.k[j], E.a[j]; rho = (p / k) ** (1.0 / g); vals.append((1 + a) * rho / (g * p) + 1.0 / (g - 1))
            out.append((rb, vals))
        return out
    # ------------------------------------------------------------ angular projection
    def _proj_mats(self):
        th = self.th
        P0 = np.ones_like(th); P2, dP2, d2P2 = HC.legendre(2, th); P4, dP4, d2P4 = HC.legendre(4, th)
        cot = np.cos(th) / np.sin(th)
        W2 = d2P2 - cot * dP2; W4 = d2P4 - cot * dP4
        B3 = HC.b3(th)[0]; s2 = np.sin(th) ** 2
        self.basis = dict(sc=np.vstack([P0, P2, P4]).T, rth=np.vstack([dP2, dP4]).T, dif=np.vstack([W2, W4]).T, tph=np.vstack([s2, s2 * B3]).T)
        self.pinv = {k: np.linalg.pinv(v) for k, v in self.basis.items()}
    def project(self, E, order):
        """E: output of einstein on (nr*nth) points; returns dict comp -> (ncoef, nr) and residual norms."""
        nth = self.nth; out = {}; res = {}
        def P(arr, key):
            A = arr[order].reshape(-1, nth)          # (nr, nth)
            c = self.pinv[key] @ A.T                  # (ncoef, nr)
            rr = A.T - self.basis[key] @ c
            return c, np.sqrt(np.mean(rr ** 2, axis=0)) / (np.sqrt(np.mean(A ** 2, axis=1)) + 1e-300)
        for comp, key in (("tt", "sc"), ("rr", "sc"), ("rth", "rth"), ("tph", "tph")):
            out[comp], res[comp] = P(E[comp], key)
        out["sum"], res["sum"] = P(E["thth"] + E["phph"], "sc")
        out["dif"], res["dif"] = P(E["thth"] - E["phph"], "dif")
        return out, res
    # ------------------------------------------------------------ engine evaluation on all grid points
    def allr(self):
        return np.concatenate([sg["r"] for sg in self.segs])
    def evaluate(self, F, c2=0.0, c4=0.0, order=4, chunk=250):
        r = self.allr(); nr = r.size; nth = self.nth
        if not hasattr(self, "_B"):
            nud = []
            for sg in self.segs:
                v = np.zeros(sg["n"])
                if sg["kind"] != "ext":
                    if sg["a"] in self.rb: v[0] = -1.0       # inner end of the segment: own piece has lower pressure
                    if sg["b"] in self.rb: v[-1] = +1.0      # outer end: own piece has higher pressure
                nud.append(v)
            self._B = self.bgarr(r, np.concatenate(nud))
        outs = []; ress = []
        for i0 in range(0, nr, chunk):
            sl = slice(i0, min(nr, i0 + chunk)); rr = r[sl]; m = rr.size
            R2 = np.repeat(rr, nth); TH = np.tile(self.th, m)
            B = {k: np.repeat(v[sl], nth) for k, v in self._B.items()}
            Fl = {k: tuple(np.repeat(x[sl], nth) for x in v) for k, v in F.items()}
            E = HC.einstein(R2, TH, B, Fl, c2=c2, c4=c4)
            o, rs = self.project(E, order); outs.append(o); ress.append(rs)
        return {k: np.concatenate([o[k] for o in outs], axis=1) for k in outs[0]}, {k: np.concatenate([o[k] for o in ress]) for k in ress[0]}
    def lowerF(self):
        """known functions on the full grid as name -> (f, f1, f2)."""
        return {k: tuple(np.concatenate([seg[j] for seg in v]) for j in range(3)) for k, v in self.F.items()}
    # ------------------------------------------------------------ operators (static, order independent)
    def operators(self):
        """coefficients of the linear operator for l = 0, 2, 4 scalar sectors and l = 1, 3 frame dragging, by probing order-4/3 slots."""
        nr = self.allr().size; one = np.ones(nr); z = np.zeros(nr)
        ops = {}
        def probe(name, j, order):
            v = [z, z, z]; v[j] = one; e = self.evaluate({name: tuple(v)}, order=order)[0]
            b = base4 if order == 4 else base3
            return {k: e[k] - b[k] for k in e}
        base4 = self.evaluate({}, order=4)[0]; base3 = self.evaluate({}, order=3)[0]
        self.base_max = max(float(np.abs(base4[k]).max()) for k in base4)
        for l, names in ((0, ("h40", "m40")), (2, ("h42", "k42", "m42")), (4, ("h44", "k44", "m44"))):
            for nm in names:
                for j in range(3): ops[(l, nm[0], j)] = probe(nm, j, 4)
        e = self.evaluate({}, c4=1.0, order=4)[0]; ops[(0, "c", 0)] = {k: e[k] - base4[k] for k in e}
        for l, nm in ((1, "w31"), (3, "w33")):
            for j in range(3): ops[(l, "w", j)] = probe(nm, j, 3)
        self.ops = ops; return ops
    # ------------------------------------------------------------ scalar sector solve
    @staticmethod
    def lidx(l, comp):
        if comp in ("tt", "rr", "sum"): return {0: 0, 2: 1, 4: 2}[l]
        if comp in ("rth", "dif"): return {2: 0, 4: 1}[l]
        if comp == "tph": return {1: 0, 3: 1}[l]
    def coef(self, l, comp, var, j):
        return self.ops[(l, var, j)][comp][self.lidx(l, comp)]
    def solve_l(self, l, src, tag):
        """l >= 2.  src: projected sources dict comp -> (ncoef, nr).  Returns per-segment (h, k, m) with derivatives."""
        comps = ("rr", "rth", "dif"); nr = self.allr().size
        A = np.zeros((nr, 3, 3)); Bh = np.zeros((nr, 3, 2)); s = np.zeros((nr, 3)); bad = 0.0
        for i, c in enumerate(comps):
            A[:, i, 0] = self.coef(l, c, "h", 1); A[:, i, 1] = self.coef(l, c, "k", 1); A[:, i, 2] = self.coef(l, c, "m", 0)
            Bh[:, i, 0] = self.coef(l, c, "h", 0); Bh[:, i, 1] = self.coef(l, c, "k", 0)
            s[:, i] = src[c][self.lidx(l, c)]
            for v, j in (("h", 2), ("k", 2), ("m", 1), ("m", 2)):
                bad = max(bad, float(np.max(np.abs(self.coef(l, c, v, j)) / (np.abs(A[:, i]).max(axis=1) + 1e-300))))
        Ai = np.linalg.inv(A)
        alpha = -np.einsum("nij,njk->nik", Ai, Bh)      # (h', k', m) = alpha (h, k) + beta
        beta = -np.einsum("nij,nj->ni", Ai, s)
        return self._integrate2(l, alpha, beta, tag), bad
    def _split(self, arr):
        out = []; i = 0
        for sg in self.segs:
            n = sg["n"]; out.append(arr[i:i + n]); i += n
        return out
    def _integrate2(self, l, alpha, beta, tag):
        al = self._split(alpha); be = self._split(beta)
        segs = self.segs; nin = len(segs) - 1
        def run(i, y0, with_src, direction=1):
            sg = segs[i]; s = sg["s"]; d = sg["drds"]
            ca = CubicSpline(s, al[i][:, :2, :] * d[:, None, None], axis=0); cb = CubicSpline(s, be[i][:, :2] * d[:, None], axis=0)
            f = lambda x, y: ca(x) @ y + (cb(x) if with_src else 0.0)
            span = (0.0, 1.0) if direction == 1 else (1.0, 0.0)
            so = solve_ivp(f, span, y0, method="DOP853", rtol=1e-12, atol=1e-30, dense_output=True)
            return so
        sols = {}
        r0 = self.r0; r1 = segs[0]["r"][1]
        C = r0 * al[0][0][:2, :]; ev, V = np.linalg.eig(C); jl = int(np.argmin(np.abs(ev - l)))
        vh = np.real(V[:, jl]); vh = vh / vh[0] * r0 ** l
        b0, b1 = be[0][0][:2], be[0][1][:2]
        q = math.log(abs(b1[0]) / abs(b0[0])) / math.log(r1 / r0) if b0[0] != 0 and b1[0] != 0 else 1.0
        up = np.linalg.solve((q + 1) * np.eye(2) - C, r0 * b0) if np.any(b0) else np.zeros(2)
        self.frob = dict(l=l, ev=ev.real.tolist(), q=q)
        for kind, y0, src in (("p", up, True), ("h", vh, False)):
            y = np.array(y0, float); lst = []
            for i in range(nin):
                so = run(i, y, src); lst.append(so); y = so.y[:, -1]
            sols[kind] = lst
        M_ = self.M; rf = segs[-1]["b"]
        ext = {}
        for kind, y0, src in (("p", [0.0, 0.0], True), ("d", [rf ** (-l - 1), rf ** (-l - 1)], False)):
            ext[kind] = run(nin, np.array(y0, float), src, direction=-1)
        yp, yh = sols["p"][-1].y[:, -1], sols["h"][-1].y[:, -1]
        ep, ed = ext["p"].y[:, -1], ext["d"].y[:, -1]
        Mat = np.array([[yh[0], -ed[0]], [yh[1], -ed[1]]]); rhs = np.array([ep[0] - yp[0], ep[1] - yp[1]])
        Acoef, Bcoef = np.linalg.solve(Mat, rhs)
        out = []
        for i, sg in enumerate(segs):
            s = sg["s"]
            if i < nin: Y = sols["p"][i].sol(s) + Acoef * sols["h"][i].sol(s)
            else: Y = ext["p"].sol(s) + Bcoef * ext["d"].sol(s)
            hk = Y.T
            d1 = np.einsum("nij,nj->ni", al[i], hk) + be[i]       # h', k', m
            out.append(dict(h=hk[:, 0], k=hk[:, 1], h1=d1[:, 0], k1=d1[:, 1], m=d1[:, 2]))
        self._add_derivs(out, ("h1", "k1", "m"))
        return out
    def _add_derivs(self, out, keys):
        """d/dr of tabulated quantities via a cubic spline in s; where dr/ds = 0 (segment ends of the mapped grids) the value is
        extrapolated quadratically in r from the three nearest interior points."""
        for i, (sg, o) in enumerate(zip(self.segs, out)):
            for key in keys:
                cs = CubicSpline(sg["s"], o[key]); d = sg["drds"]; ok = d > 1e-14 * (sg["b"] - sg["a"])
                v = np.empty_like(d); v[ok] = cs(sg["s"][ok], 1) / d[ok]
                for j in np.where(~ok)[0]:
                    nb = [q for q in (range(j + 1, j + 4) if j == 0 else range(j - 1, j - 4, -1))]
                    v[j] = np.polyval(np.polyfit(sg["r"][nb] - sg["r"][j], v[nb], 2), 0.0)
                o["d" + key] = v
    # ------------------------------------------------------------ l = 0
    def solve_l0(self, src, order, jumps=None):
        """m' from tt, h' from rr; returns per segment dict and the constant c (enthalpy normalisation)."""
        cm1 = self.coef(0, "tt", "m", 1); cm0 = self.coef(0, "tt", "m", 0); ch0 = self.coef(0, "tt", "h", 0); cc_tt = self.coef(0, "tt", "c", 0)
        for v, j in (("h", 1), ("h", 2), ("m", 2)):
            assert np.max(np.abs(self.coef(0, "tt", v, j))) <= 1e-9 * np.max(np.abs(cm1)), (v, j)
        rh1 = self.coef(0, "rr", "h", 1); rm0 = self.coef(0, "rr", "m", 0); rh0 = self.coef(0, "rr", "h", 0); rc = self.coef(0, "rr", "c", 0)
        stt = src["tt"][0]; srr = src["rr"][0]
        # tt: cm1 m' + cm0 m + ch0 h + cc c + stt = 0  (ch0, cc only through the fluid: dH = -h + c)
        segs = self.segs; nin = len(segs) - 1
        def seg_arr(a): return self._split(a)
        A1 = seg_arr(cm1); A0 = seg_arr(cm0); Ah = seg_arr(ch0); Ac = seg_arr(cc_tt); S1 = seg_arr(stt)
        R1 = seg_arr(rh1); R0 = seg_arr(rm0); Rh = seg_arr(rh0); Rc = seg_arr(rc); S2 = seg_arr(srr)
        def integrate(c):
            y = np.array([0.0, 0.0]); out = []
            for i, sg in enumerate(segs):
                s = sg["s"]; d = sg["drds"]
                sp = {k: CubicSpline(s, v[i]) for k, v in dict(A1=A1, A0=A0, Ah=Ah, Ac=Ac, S1=S1, R1=R1, R0=R0, Rh=Rh, Rc=Rc, S2=S2).items()}
                def f(x, Y):
                    m, h = Y
                    dm = -(sp["A0"](x) * m + sp["Ah"](x) * h + sp["Ac"](x) * c + sp["S1"](x)) / sp["A1"](x)
                    dh = -(sp["R0"](x) * m + sp["Rh"](x) * h + sp["Rc"](x) * c + sp["S2"](x)) / sp["R1"](x)
                    return [dm * d_(x), dh * d_(x)]
                d_ = CubicSpline(s, d)
                so = solve_ivp(f, (0.0, 1.0), y, method="DOP853", rtol=1e-12, atol=1e-30, dense_output=True)
                Y = so.sol(s).T; out.append(Y); y = so.y[:, -1].copy()
                if jumps is not None and i < nin - 1: y[0] += jumps[i]
            return out
        # dH(0) = -h(0) + c = 0 with h(r0) = 0 -> c = 0 ; then shift h and c by -h(inf)
        out = integrate(0.0)
        sg = segs[-1]; rr = sg["r"][-40:]; hh = out[-1][-40:, 1]
        X = np.vstack([np.ones_like(rr), 1 / rr, 1 / rr ** 2, 1 / rr ** 3]).T; K = np.linalg.lstsq(X, hh, rcond=None)[0][0]
        res = []
        for i, (sg, Y) in enumerate(zip(segs, out)):
            m, h = Y[:, 0], Y[:, 1] - K
            dm = -(A0[i] * m + Ah[i] * h + Ac[i] * (-K) + S1[i]) / A1[i]
            dh = -(R0[i] * m + Rh[i] * h + Rc[i] * (-K) + S2[i]) / R1[i]
            res.append(dict(m=m, h=h, m1=dm, h1=dh))
        self._add_derivs(res, ("h1", "m1"))
        return res, -K
    # ------------------------------------------------------------ frame dragging at Omega^3
    def solve_w(self, l, src):
        c2_ = self.coef(l, "tph", "w", 2); c1_ = self.coef(l, "tph", "w", 1); c0_ = self.coef(l, "tph", "w", 0); s = src["tph"][self.lidx(l, "tph")]
        a1 = self._split(-c1_ / c2_); a0 = self._split(-c0_ / c2_); b = self._split(-s / c2_)
        segs = self.segs; nin = len(segs) - 1
        def run(i, y0, with_src, direction=1):
            sg = segs[i]; sv = sg["s"]; d = sg["drds"]
            A1s, A0s, Bs, ds = (CubicSpline(sv, v) for v in (a1[i], a0[i], b[i], d))
            def f(x, Y):
                dd = ds(x); w, w1 = Y
                return [w1 * dd, (A1s(x) * w1 + A0s(x) * w + (Bs(x) if with_src else 0.0)) * dd]
            return solve_ivp(f, (0.0, 1.0) if direction == 1 else (1.0, 0.0), y0, method="DOP853", rtol=1e-12, atol=1e-30, dense_output=True)
        lead = 0 if l == 1 else 2
        sols = {}
        for kind, y0, src_ in (("p", [0.0, 0.0], True), ("h", [self.r0 ** lead, lead * self.r0 ** (lead - 1) if lead else 0.0], False)):
            y = np.array(y0, float); lst = []
            for i in range(nin):
                so = run(i, y, src_); lst.append(so); y = so.y[:, -1]
            sols[kind] = lst
        rf = segs[-1]["b"]; p_ = l + 2
        ext = dict(p=run(nin, np.zeros(2), True, -1), d=run(nin, np.array([rf ** (-p_), -p_ * rf ** (-p_ - 1)]), False, -1))
        yp, yh = sols["p"][-1].y[:, -1], sols["h"][-1].y[:, -1]; ep, ed = ext["p"].y[:, -1], ext["d"].y[:, -1]
        Ac, Bc = np.linalg.solve(np.array([[yh[0], -ed[0]], [yh[1], -ed[1]]]), np.array([ep[0] - yp[0], ep[1] - yp[1]]))
        out = []
        for i, sg in enumerate(segs):
            sv = sg["s"]
            Y = (sols["p"][i].sol(sv) + Ac * sols["h"][i].sol(sv)) if i < nin else (ext["p"].sol(sv) + Bc * ext["d"].sol(sv))
            w, w1 = Y; w2 = a1[i] * w1 + a0[i] * w + b[i]
            out.append(dict(w=w, w1=w1, w2=w2))
        return out
    # ------------------------------------------------------------ driver
    def set_F(self, name, per_seg):
        self.F[name] = per_seg
    def run(self, upto=4, verbose=False):
        t0 = time.time(); st = self.st; info = {}
        # Omega^1
        L = BG.l2_funcs(); w1 = []
        for sg in self.segs:
            f, f1, f2 = [], [], []
            for rr in sg["r"]:
                om, om1 = st.omega(rr); nu, nu1, lam, lam1, e, p, _ = st.bg(rr)
                f.append(om); f1.append(om1); f2.append(float(L["fom2"](rr, nu, nu1, lam, lam1, om, om1, e, p)) if rr < st.R else 24 * st.J / rr ** 5)
            w1.append((np.array(f), np.array(f1), np.array(f2)))
        self.set_F("w1", w1)
        self.operators(); info["t_ops"] = time.time() - t0
        # Omega^2: sources at order 2 use the order-4 operator slots -> re-evaluate with order-2 names
        src2, res2 = self.evaluate(self.lowerF(), order=2)
        info["proj_res2"] = {k: float(np.max(v)) for k, v in res2.items()}
        l0, c2 = self.solve_l0(src2, 2); self.const["c2"] = c2
        l2, bad2 = self.solve_l(2, src2, "o2")
        self.set_F("h0", [(o["h"], o["h1"], o["dh1"]) for o in l0]); self.set_F("m0", [(o["m"], o["m1"], o["dm1"]) for o in l0])
        self.set_F("h2", [(o["h"], o["h1"], o["dh1"]) for o in l2]); self.set_F("k2", [(o["k"], o["k1"], o["dk1"]) for o in l2])
        self._add_derivs(l2, ("dm",)); self.set_F("m2", [(o["m"], o["dm"], o["ddm"]) for o in l2])
        self.l0, self.l2 = l0, l2; info["bad2"] = bad2
        if upto < 3: self.info = info; return info
        src3, res3 = self.evaluate(self.lowerF(), c2=c2, order=3); info["proj_res3"] = {k: float(np.max(v)) for k, v in res3.items()}
        w31 = self.solve_w(1, src3); w33 = self.solve_w(3, src3)
        self.set_F("w31", [(o["w"], o["w1"], o["w2"]) for o in w31]); self.set_F("w33", [(o["w"], o["w1"], o["w2"]) for o in w33])
        self.w31, self.w33 = w31, w33
        if upto < 4: self.info = info; return info
        src4, res4 = self.evaluate(self.lowerF(), c2=c2, order=4); info["proj_res4"] = {k: float(np.max(v)) for k, v in res4.items()}
        self.src4 = src4
        jumps = self.l0_jumps()
        l40, c4 = self.solve_l0(src4, 4, jumps=jumps); self.const["c4"] = c4
        l42, bad42 = self.solve_l(2, src4, "o4"); l44, bad44 = self.solve_l(4, src4, "o4")
        self.l40, self.l42, self.l44 = l40, l42, l44; info["bad4"] = max(bad42, bad44)
        for nm, lst, keys in (("h40", l40, ("h", "h1", "dh1")), ("m40", l40, ("m", "m1", "dm1")), ("h42", l42, ("h", "h1", "dh1")), ("k42", l42, ("k", "k1", "dk1")),
                              ("h44", l44, ("h", "h1", "dh1")), ("k44", l44, ("k", "k1", "dk1"))):
            self.set_F(nm, [tuple(o[k_] for k_ in keys) for o in lst])
        for nm, lst in (("m42", l42), ("m44", l44)):
            self._add_derivs(lst, ("dm",)); self.set_F(nm, [(o["m"], o["dm"], o["ddm"]) for o in lst])
        info["t"] = time.time() - t0
        self.info = info; return info
    def residuals(self):
        """relative residuals of every projected equation at orders 2, 3, 4 with all solved functions inserted:
        |E_l| / (|source_l| + |E_l with only the lower orders|), max and median over grid points away from segment ends."""
        F = self.lowerF(); out = {}
        mask = np.concatenate([(np.arange(sg["n"]) > 2) & (np.arange(sg["n"]) < sg["n"] - 3) for sg in self.segs])
        rr = self.allr(); inside = rr < self.R
        own = {2: ("h0", "m0", "h2", "k2", "m2"), 3: ("w31", "w33"), 4: ("h40", "m40", "h42", "k42", "m42", "h44", "k44", "m44")}
        for order in (2, 3, 4):
            Ef, _ = self.evaluate(F, c2=self.const["c2"], c4=self.const["c4"], order=order)
            Fs = {k: v for k, v in F.items() if k not in own[order]}
            Es, _ = self.evaluate(Fs, c2=self.const["c2"] if order != 2 else 0.0, c4=0.0, order=order)
            for comp in Ef:
                for li in range(Ef[comp].shape[0]):
                    sc = np.abs(Es[comp][li]); res = np.abs(Ef[comp][li])
                    big = sc > 1e-6 * sc[mask].max() if sc[mask].max() > 0 else mask
                    m_ = mask & big
                    if not m_.any(): continue
                    rel = res[m_] / sc[m_]
                    out["o%d_%s_%d" % (order, comp, li)] = dict(max=float(rel.max()), median=float(np.median(rel)), r_at_max=float(rr[m_][np.argmax(rel)]))
        self.resid = out; return out
    def l0_jumps(self):
        """jump of m40 at each interior boundary: tt has cm1 m' + ... - 8 pi (-eps_delta) ... ; eps_delta = 1/2 A Ddedp dH2^2/|H0'| delta."""
        out = []; F = self.lowerF(); r_all = self.allr()
        nin = len(self.segs) - 1
        for i, (rb, vals) in enumerate(self.dedp_jumps()):
            # dH at Omega^2 at rb (the boundary is the end of segment i)
            sg = self.segs[i]; j = sum(s_["n"] for s_ in self.segs[:i]) + sg["n"] - 1
            sl = slice(j, j + 1); B = {k: np.repeat(v[sl], self.nth) for k, v in self._B.items()}
            Fl = {k: tuple(np.repeat(x[sl], self.nth) for x in v) for k, v in F.items()}
            E = HC.einstein(np.repeat(r_all[sl], self.nth), self.th, B, Fl, c2=self.const["c2"])
            dH = E["dH"][2]                 # Omega^2 coefficient at the nth nodes
            nu1 = B["nu1"][0]; A = B["eps"][0] + B["p"][0]
            # inner side = higher pressure = segment i (vals[0] is the piece index found at p(1-1e-9) -> lower p side? determine by order)
            d_out_minus_in = vals[0] - vals[1]
            # eps delta strength (per unit r) at nodes: 1/2 A (dedp_in - dedp_out)?  eps(H) kink: eps'(H) = A dedp; moving outward H decreases.
            strength = 0.5 * A * (vals[1] - vals[0]) * dH ** 2 / (nu1 / 2)
            c = self.pinv["sc"] @ strength            # l = 0, 2, 4 components
            cm1 = self.coef(0, "tt", "m", 1)[j]
            # tt ... -8 pi T^t_t, T^t_t = -eps  -> +8 pi eps_delta ; integrate across: cm1 Delta m + 8 pi c0 = 0
            out.append(-8 * PI * c[0] / cm1)
        self.jump_info = out
        return out
