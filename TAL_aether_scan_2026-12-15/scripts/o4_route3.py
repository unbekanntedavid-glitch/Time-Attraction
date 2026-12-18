#!/usr/bin/env python3
"""o4_route2.py - item 1: Route 2 spin precession alpha2-hat to O(Omega^4) for Einstein-aether + TAL.
L(psi) = action of the matter sector (aether, TAL scalar with kinetic term, TAL coupling phi J) on the Hartle-Thorne background
to O(Omega^4) (ht4_solve.HT4), expanded in s = w and t = Omega with ind_jets4 jets.  Fields (two-parameter 2n+1 rule):
  aether   (1,0) dipole F, G and (0,1) rotation a(r): ind_route2.Model (unchanged);
           (1,2) V = s t^2 sum_k b_k(r) T_k,  T1 = (O.n)^2 w, T2 = (w.n)(O.n)^2 n, T3 = (w.O)(O.n) n, T4 = (w.O) O,
                 T5 = (w.n)(O.n) O, T6 = w, T7 = (w.n) n   (O = spin axis);
           (0,3) V^phi = t^3 (a31(r) + a33(r) cos^2 th);
  scalar   phi0; (1,1) phi11 (l = 1..3, Green's function); (0,2) phi02 with l = 0 and l = 2 (operator change included);
           (2,0) phi20 (l = 0, 2 about w).
New aether fields: stationarity of the s^2 t^4 (b_k) and t^6 (a3) parts of the action, which are quadratic in the new field with
a linear source; the pointwise quadratic form in (field values, radial derivatives) is obtained by polarisation of the density,
then solved with cubic B-splines (knots at the radial panel edges = EOS boundaries, surface), Dirichlet at r_out.
Observable: L(0) - L(pi/2) = B2 Omega^2 + B4 Omega^4 (w = 1); precession rate 2 B(Omega) cos(psi) / J(Omega) with
J = Omega (I + J3 Omega^2) gives alpha2-hat(Omega) = 4 B(Omega) / (Omega J(Omega)) = alpha2-hat_2 [1 + Omega^2 (B4/B2 - J3/I)],
at fixed central enthalpy; ind_route2 normalisation alpha2-hat_2 = 4 B2 / I.
The eps(H) kink at each EOS boundary gives a delta-function term at Omega^4 that is added explicitly.
Usage: python3 o4_route2.py --eos SLy --M 1.4 --bench new [grid options] -> results/item1_o4/<eos>_<M>_<bench>[_tag].json
       python3 o4_route2.py --check   (coarse SLy 1.4: s^2 t^2 value against ind_route2 at the same grid)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, math, time, argparse
import numpy as np
from scipy.interpolate import CubicSpline, BSpline
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); RES = os.path.join(HERE, "..", "results", "item1_o4")
import ind_background as BG, ind_route2 as R2, ind_jets4 as J4, ht4_solve as HS, ht4_core as HC, ind_jets as JT, rescue_cpl as RC
PI = math.pi
# ---------------------------------------------------------------- angular structures
def nvec(t_, p_): return np.stack([np.sin(t_) * np.cos(p_), np.sin(t_) * np.sin(p_), np.cos(t_)])
def structures(psi):
    w = np.array([math.sin(psi), 0.0, math.cos(psi)]); O = np.array([0.0, 0.0, 1.0])
    def mk(fn):
        def T(t_, p_):
            n = nvec(t_, p_); wn = (w[:, None] * n).sum(0); On = n[2]; wO = w[2]
            return fn(n, wn, On, wO, w[:, None] + 0 * n, O[:, None] + 0 * n)
        return T
    return [mk(lambda n, wn, On, wO, W_, O_: On ** 2 * W_), mk(lambda n, wn, On, wO, W_, O_: wn * On ** 2 * n),
            mk(lambda n, wn, On, wO, W_, O_: wO * On * n), mk(lambda n, wn, On, wO, W_, O_: wO * O_),
            mk(lambda n, wn, On, wO, W_, O_: wn * On * O_), mk(lambda n, wn, On, wO, W_, O_: W_ + 0 * n),
            mk(lambda n, wn, On, wO, W_, O_: wn * n)]
def ylm_c(l, m, t_, p_):
    """real orthonormal Y_lm (same convention as ind_route2.real_ylm) for complex arguments (complex-step derivatives)."""
    from math import factorial
    x = np.cos(t_); s = np.sin(t_)
    am = abs(m)
    # associated Legendre P_l^m(x) without Condon-Shortley phase, explicit for l <= 3 (enough here)
    P = {(0, 0): 1 + 0 * x, (1, 0): x, (1, 1): s, (2, 0): 1.5 * x * x - 0.5, (2, 1): 3 * x * s, (2, 2): 3 * s * s,
         (3, 0): 2.5 * x ** 3 - 1.5 * x, (3, 1): 1.5 * (5 * x * x - 1) * s, (3, 2): 15 * x * s * s, (3, 3): 15 * s ** 3}[(l, am)]
    N = math.sqrt((2 * l + 1) / (4 * PI) * factorial(l - am) / factorial(l + am))
    if m == 0: return N * P
    if m > 0: return math.sqrt(2) * N * P * np.cos(m * p_)
    return math.sqrt(2) * N * P * np.sin(am * p_)
def refine_list(bi, k):
    """o4_route3: subdivide every interior panel [bi_j, bi_j+1] into k equal panels (k = 1: unchanged)."""
    if k <= 1: return list(bi)
    out = []
    for a, b in zip(bi[:-1], bi[1:]): out += [a + (b - a) * i / k for i in range(k)]
    return out + [bi[-1]]
def radial_nodes_refined(st, npan, rout, nout, k):
    """o4_route3: ind_route2.radial_nodes with every panel subdivided k times (same EOS-boundary edges)."""
    R = st.R
    bi = [1e-4, 3e-3, 0.02, 0.06, 0.15, 0.3, 0.5, 0.65, 0.78, 0.87, 0.93, 0.965, 0.983, 0.992, 0.996, 0.998, 0.999, 0.9995, 0.99975, 0.9999, 1.0]
    rb = R2.eos_boundary_radii(st)
    bi = sorted(set([round(x, 12) for x in bi] + [x / R for x in rb]))
    bi = [x for i, x in enumerate(bi) if i == 0 or x - bi[i - 1] > 1e-9]
    bi = refine_list(bi, k)
    xg, wg = np.polynomial.legendre.leggauss(npan)
    rs, ws = [], []
    for a, b in zip(bi[:-1], bi[1:]):
        a *= R; b *= R; rs.append((a + b) / 2 + (b - a) / 2 * xg); ws.append((b - a) / 2 * wg)
    lb = np.linspace(math.log(R), math.log(rout), nout * k + 1)
    for a, b in zip(lb[:-1], lb[1:]):
        u = (a + b) / 2 + (b - a) / 2 * xg; rs.append(np.exp(u)); ws.append((b - a) / 2 * wg * np.exp(u))
    return np.concatenate(rs), np.concatenate(ws)
class O4:
    def __init__(self, eos, M, bench, nth=16, nph=8, rout=200.0, npan=8, nout=30, nseg=200, next_=300, verbose=True, cpl=None, aether_only=False,
                 mode="tal", par=0.0, far_dec=6, ht=None, refine=1, c0_eos=True, gf_eps=1e-6, spline_k=5):
        t0 = time.time(); self.verbose = verbose; self.aether_only = aether_only; self.mode, self.par = mode, float(par)
        self.refine = int(refine); self.c0_eos = bool(c0_eos); self.spline_k = int(spline_k)
        # aether-only: TAL coupling and scalar switched off; gal: cubic galileon term added to the scalar sector
        self.parts = ("ae",) if aether_only else (("ae", "tal", "kin", "gal") if mode == "gal" else ("ae", "tal", "kin"))
        _rn = R2.radial_nodes
        if self.refine > 1: R2.radial_nodes = lambda st, npan=8, rout=2e4, nin=None, nout=30: radial_nodes_refined(st, npan, rout, nout, self.refine)
        try: self.m = R2.Model(eos, M, bench, nth=nth, nph=nph, rout=rout, npan=npan, nout=nout)
        except BaseException: R2.radial_nodes = _rn; raise
        R2.radial_nodes = _rn
        if cpl is not None: self.m.cpl = tuple(float(c) for c in cpl)     # other aether couplings (c1, c2, c3, c4), same x
        self.st = self.m.st; self.r = self.m.r; self.wr = self.m.wr; self.n = self.r.size; self.cpl = self.m.cpl
        # o4_route3 gauge fixing: in the sector c13 = c1 + c3 = 0, c14 = c1 + c4 = 0 the aether Lagrangian is -2 c1 (twist)^2
        # - c2 (expansion)^2 and the solution (hypersurface orthogonal, expansion free) does not depend on c1, c2.  If c1 or c2
        # vanishes there, the field operators are singular (undetermined twist or expansion modes); the fields are then solved
        # with the stabilising weights c1 = c2 = gf_eps (c3 = c4 = -gf_eps added, so the sector is kept), which selects the
        # twist- and expansion-free representative.  The observable is always evaluated with the true couplings.
        c1_, c2_, c3_, c4_ = self.cpl; self.cpl_true = tuple(self.cpl); self.cpl_solve = tuple(self.cpl); self.gauge_fixed = False
        sector = abs(c1_ + c3_) <= 1e-15 and abs(c1_ + c4_) <= 1e-15
        if sector and (c1_ == 0.0 or c2_ == 0.0):
            e_ = float(gf_eps); self.cpl_solve = (c1_ + e_, c2_ + e_, c3_ - e_, c4_ - e_); self.gauge_fixed = True
        self.m.cpl = self.cpl_solve; self.cpl = self.cpl_solve
        # coupling model (rescue study): admixture J and x' = x / c0, galileon k; TAL: c0 = kT = 1, fr = k = 0
        self.cp = RC.couplings(mode, par, self.st.x)
        J4.set_coupling(self.cp["c0"], self.cp["fr"], self.cp["kT"], self.cp["kgal"]); JT.set_coupling(self.cp["c0"], self.cp["fr"], self.cp["kT"])
        self.x = self.st.x / self.cp["c0"]
        self.nth, self.nph = nth, nph; self._d2 = None
        self.P0 = RC.Phi0(self.st, mode if not aether_only else "tal", par)
        p0, p1, p2 = self.P0.arrays(self.r)
        if mode != "tal" and not aether_only: self.m.bg["phi0"], self.m.bg["phi01"] = p0, p1
        self.m.bg["phi02"] = p2
        if ht is not None: self.h, self.hinfo = ht          # HT4 background of the same star reused (model independent)
        else: self.h = HS.HT4(self.st, nseg=nseg, next_=next_, rfar_fac=max(400.0, 1.5 * rout)); self.hinfo = self.h.run(4)
        self.edges = self._edges(npan, rout, nout); self.nmain = self.n; self.edges_sc = self.edges; self.rfar = rout * self.st.R
        self.dip = self.m.dipole(not aether_only); self.rot = self.m.rotation(not aether_only)
        R_ = self.st.R; self.rb_c0 = list(R2.eos_boundary_radii(self.st)) + [R_]
        if self.c0_eos:     # C0 B-splines (knot multiplicity 3) at the EOS boundaries and the surface: the O(Omega^4) aether fields
            self.knot_mult = lambda x: self.spline_k if any(abs(x - b_) < 1e-9 * R_ for b_ in self.rb_c0) else 1   # derivative jumps there
        if mode == "gal" and not aether_only:
            # far zone for the screened scalar: log panels from rout R to max(1e4 R, 1e3 r_V); static Schwarzschild metric there,
            # rotation corrections of the metric (falling as (R/r)^3) and the aether fields are set to zero beyond rout R
            R = self.st.R; rfar = max(1e4 * R, 1e3 * self.P0.rV); npf = max(4, int(math.ceil(far_dec * math.log10(rfar / (rout * R)))))
            fe = np.exp(np.linspace(math.log(rout * R), math.log(rfar), npf + 1)); xg, wg = np.polynomial.legendre.leggauss(npan)
            rf, wf = [], []
            for a_, b_ in zip(np.log(fe[:-1]), np.log(fe[1:])):
                u = (a_ + b_) / 2 + (b_ - a_) / 2 * xg; rf.append(np.exp(u)); wf.append((b_ - a_) / 2 * wg * np.exp(u))
            rf, wf = np.concatenate(rf), np.concatenate(wf); nm = self.nmain
            pad = lambda d: {k: (np.concatenate([v, np.zeros(rf.size)]) if isinstance(v, np.ndarray) and v.shape == (nm,) else v) for k, v in d.items()}
            self.dip = pad(self.dip); self.rot = pad(self.rot)
            q0, q1, q2 = self.P0.arrays(rf)
            self.m.bg = dict(phi0=np.concatenate([p0, q0]), phi01=np.concatenate([p1, q1]), phi02=np.concatenate([p2, q2]))
            self.r = np.concatenate([self.r, rf]); self.wr = np.concatenate([self.wr, wf]); self.n = self.r.size
            self.edges_sc = np.concatenate([self.edges, fe[1:]]); self.rfar = rfar
        self.B = self.h.bgarr(self.r); self.HF = self._ht_interp(self.r)
        self.log("setup %.1f s" % (time.time() - t0))
    def log(self, s):
        if self.verbose: print(s, flush=True)
    def _edges(self, npan, rout, nout):
        st = self.st; R = st.R
        bi = [1e-4, 3e-3, 0.02, 0.06, 0.15, 0.3, 0.5, 0.65, 0.78, 0.87, 0.93, 0.965, 0.983, 0.992, 0.996, 0.998, 0.999, 0.9995, 0.99975, 0.9999, 1.0]
        rb = R2.eos_boundary_radii(st)
        bi = sorted(set([round(x, 12) for x in bi] + [x / R for x in rb])); bi = [x for i, x in enumerate(bi) if i == 0 or x - bi[i - 1] > 1e-9]
        bi = refine_list(bi, self.refine)
        e = [x * R for x in bi] + list(np.exp(np.linspace(math.log(R), math.log(rout * R), nout * self.refine + 1)))[1:]
        return np.array(e)
    # ------------------------------------------------------------ HT4 functions at arbitrary radii
    def _ht_interp(self, r):
        h = self.h; out = {}
        for name, segs in h.F.items():
            vals = [np.zeros(r.size) for _ in range(3)]
            for i, sg in enumerate(h.segs):
                lo, hi = sg["a"], sg["b"]
                sel = (r >= lo) & (r <= hi) if i > 0 else (r <= hi)
                if not sel.any(): continue
                rr = np.clip(r[sel], lo, hi)
                if sg["kind"] == "mid": s = np.arccos(np.clip(1 - 2 * (rr - lo) / (hi - lo), -1, 1)) / PI
                elif sg["kind"] == "last": s = 1 - np.clip(1 - (rr - lo) / (hi - lo), 0, 1) ** 0.25
                else: s = np.log(rr / lo) / math.log(hi / lo)
                for j in range(3):
                    v = CubicSpline(sg["s"], segs[i][j])(s)
                    if i == 0:      # below r0: Taylor extrapolation from r0
                        below = r[sel] < lo
                        if below.any():
                            f0, f1, f2 = (segs[0][q][0] for q in range(3)); dr = r[sel][below] - lo
                            v[below] = [f0 + f1 * dr + 0.5 * f2 * dr * dr, f1 + f2 * dr, f2 + 0 * dr][j]
                    vals[j][sel] = v
            out[name] = tuple(vals)
        return out
    # ------------------------------------------------------------ point sets
    def chunks(self, nA, size=3000, full=False):
        step = max(1, size // nA); N = self.n if full else self.nmain
        for i0 in range(0, N, step): yield np.arange(i0, min(N, i0 + step))
    def pointset(self, idx, TH, PH):
        nA = TH.size; r = np.repeat(self.r[idx], nA); th = np.tile(TH, idx.size); ph = np.tile(PH, idx.size)
        B = {k: np.repeat(v[idx], nA) for k, v in self.B.items()}
        F = {k: tuple(np.repeat(x[idx], nA) for x in v) for k, v in self.HF.items()}
        return r, th, ph, B, F
    # ------------------------------------------------------------ fields
    def build(self, cfg, idx, nA, r, th, ph, angc):
        """cfg: dict of radial arrays on self.r (full length) for the field components; angc: cached angular parts."""
        n = r.size; rep = lambda a: np.repeat(np.asarray(a)[idx], nA)
        W, dW = J4.empty_aether(n)
        if "F" in cfg and J4.NS > 1:
            F, F1, G, G1 = (rep(cfg[k]) for k in ("F", "F1", "G", "G1"))
            J4.add_vec(W, dW, 1, 0, r, -G, -G1, *angc["T"][5]); J4.add_vec(W, dW, 1, 0, r, -(F - G), -(F1 - G1), *angc["T"][6])
        if "a" in cfg and J4.NT > 1:
            a, a1 = rep(cfg["a"]), rep(cfg["a1"]); J4.add_vec(W, dW, 0, 1, r, r * a, a + r * a1, *angc["phi1"])
        if "a31" in cfg and J4.NT > 3:
            for key, A in (("a31", angc["phi1"]), ("a33", angc["phic2"])):
                v, v1 = rep(cfg[key]), rep(cfg[key + "_1"]); J4.add_vec(W, dW, 0, 3, r, r * v, v + r * v1, *A)
        if "b" in cfg and J4.NT > 2 and J4.NS > 1:
            for k in range(7):
                v, v1 = rep(cfg["b"][k]), rep(cfg["b1"][k])
                if np.any(v) or np.any(v1): J4.add_vec(W, dW, 1, 2, r, v, v1, *angc["T"][k])
        if "bslot" in cfg:          # quadratic-form probe: b structures placed in the (ds, dt) slot given
            ds, dt = cfg["bslot"]
            for k in range(7):
                v, v1 = rep(cfg["b"][k]), rep(cfg["b1"][k])
                if np.any(v) or np.any(v1): J4.add_vec(W, dW, ds, dt, r, v, v1, *angc["T"][k])
        if "a3slot" in cfg:
            ds, dt = cfg["a3slot"]
            for key, A in (("a31", angc["phi1"]), ("a33", angc["phic2"])):
                v, v1 = rep(cfg[key]), rep(cfg[key + "_1"]); J4.add_vec(W, dW, ds, dt, r, r * v, v + r * v1, *A)
        phi = J4.jzero(n); dphi = {1: J4.jzero(n), 2: J4.jzero(n), 3: J4.jzero(n)}
        d2 = {(i, j): J4.jzero(n) for i in (1, 2, 3) for j in (1, 2, 3)} if self.mode == "gal" else None
        self._d2 = d2
        def add2(ds, dt, f, f1, f2, A, A2):
            if d2 is None or f2 is None: return
            Y, Yt, Yp = A; Ytt, Ytp, Ypp = A2
            d2[(1, 1)][ds, dt] += f2 * Y; d2[(2, 2)][ds, dt] += f * Ytt; d2[(3, 3)][ds, dt] += f * Ypp
            for (i, j), v in (((1, 2), f1 * Yt), ((1, 3), f1 * Yp), ((2, 3), f * Ytp)):
                d2[(i, j)][ds, dt] += v; d2[(j, i)][ds, dt] += v
        g2 = lambda key: rep(cfg[key]) if key in cfg else None
        if cfg.get("phi", True):
            phi[0, 0] = rep(self.m.bg["phi0"]); dphi[1][0, 0] = rep(self.m.bg["phi01"])
            if d2 is not None: d2[(1, 1)][0, 0] = rep(self.m.bg["phi02"])
        if "sslot" in cfg:          # scalar quadratic-form probe (f, f', f'') with angular part angc[key] at (ds, dt)
            ds, dt, key = cfg["sslot"]; f, f1, f2 = (rep(v) for v in cfg["sv"])
            J4.add_scalar(phi, dphi, ds, dt, f, f1, *angc[key]); add2(ds, dt, f, f1, f2, angc[key], angc.get(key + "_2"))
        if cfg.get("phi", True):
            for (ds, dt, key) in (("02", 0, None),):
                pass
            if J4.NT > 2:
                for l in (0, 2):
                    if ("phi02_%d" % l) in cfg:
                        J4.add_scalar(phi, dphi, 0, 2, rep(cfg["phi02_%d" % l]), rep(cfg["phi02_%d_1" % l]), *angc["Y%d0" % l])
                        add2(0, 2, rep(cfg["phi02_%d" % l]), rep(cfg["phi02_%d_1" % l]), g2("phi02_%d_2" % l), angc["Y%d0" % l], angc.get("Y%d0_2" % l))
            if J4.NS > 1 and J4.NT > 1 and "phi11" in cfg:
                for (l, mm), vv in cfg["phi11"].items():
                    sp_ = angc["sinpsi"]; J4.add_scalar(phi, dphi, 1, 1, rep(vv[0]) * sp_, rep(vv[1]) * sp_, *angc["Y11"][(l, mm)])
                    if len(vv) > 2: add2(1, 1, rep(vv[0]) * sp_, rep(vv[1]) * sp_, rep(vv[2]) * sp_, angc["Y11"][(l, mm)], angc["Y11_2"][(l, mm)])
            if J4.NS > 2:
                for l in (0, 2):
                    if ("phi20_%d" % l) in cfg:
                        J4.add_scalar(phi, dphi, 2, 0, rep(cfg["phi20_%d" % l]), rep(cfg["phi20_%d_1" % l]), *angc["Yw%d" % l])
                        add2(2, 0, rep(cfg["phi20_%d" % l]), rep(cfg["phi20_%d_1" % l]), g2("phi20_%d_2" % l), angc["Yw%d" % l], angc.get("Yw%d_2" % l))
        return W, dW, phi, dphi
    def angcache(self, psi, TH, PH, idx):
        nA = TH.size; th = np.tile(TH, idx.size); ph = np.tile(PH, idx.size)
        Ts = structures(psi)
        c = dict(T=[J4.ang_parts(T, th, ph) for T in Ts])
        z3 = np.zeros((3, th.size))
        c["phi1"] = (np.stack([0 * th, 0 * th, 1 + 0 * th]), z3, z3)
        c["phic2"] = (np.stack([0 * th, 0 * th, np.cos(th) ** 2]), np.stack([0 * th, 0 * th, -2 * np.cos(th) * np.sin(th)]), z3)
        for l in (0, 1, 2, 3): c["Y%d0" % l] = J4.ang_scalar(lambda t_, p_, l=l: ylm_c(l, 0, t_, p_), th, ph)
        if self.mode == "gal":
            for l in (0, 1, 2, 3): c["Y%d0_2" % l] = J4.ang_scalar2(lambda t_, p_, l=l: ylm_c(l, 0, t_, p_), th, ph)
        w = np.array([math.sin(psi), 0.0, math.cos(psi)])
        def Yw(l):
            def f(t_, p_):
                n = nvec(t_, p_); x = (w[:, None] * n).sum(0)
                return math.sqrt((2 * l + 1) / (4 * PI)) * (1 + 0 * x if l == 0 else 1.5 * x * x - 0.5)
            return f
        for l in (0, 2): c["Yw%d" % l] = J4.ang_scalar(Yw(l), th, ph)
        if self.mode == "gal":
            for l in (0, 2): c["Yw%d_2" % l] = J4.ang_scalar2(Yw(l), th, ph)
        # phi11 is linear in w and vanishes for w along the spin: phi11(psi) = sin(psi) * phi11(pi/2), expanded in Y_lm of the
        # spin frame with the w direction rotated to the x-axis at psi = pi/2 (the x-z plane contains w for every psi)
        c["Y11"] = {(l, mm): J4.ang_scalar(lambda t_, p_, l=l, mm=mm: ylm_c(l, mm, t_, p_), th, ph) for l in (1, 2, 3) for mm in range(-l, l + 1)}
        if self.mode == "gal":
            c["Y11_2"] = {(l, mm): J4.ang_scalar2(lambda t_, p_, l=l, mm=mm: ylm_c(l, mm, t_, p_), th, ph) for l in (1, 2, 3) for mm in range(-l, l + 1)}
        c["sinpsi"] = math.sin(psi)
        return c
    # ------------------------------------------------------------ generic multi-configuration evaluation
    def evaluate(self, cfgs, psi, ns, nt, nph, orders, parts=None, want_J=False, full=False):
        parts = self.parts if parts is None else parts
        """returns dict cfg_index -> {order: radial array of the angle-integrated density coefficient}."""
        J4.set_orders(ns, nt)
        TH, PH, W = R2.ang_grid(self.nth, nph, psi); nA = TH.size
        out = [{o: np.zeros(self.n) for o in orders} for _ in cfgs]
        for idx in self.chunks(nA, full=full):
            r, th, ph, B, F = self.pointset(idx, TH, PH)
            geo = J4.geometry(r, th, B, F, c2=self.h.const["c2"], c4=self.h.const["c4"])
            angc = self.angcache(psi, TH, PH, idx); s_ = np.sin(th)
            for ci, cfg in enumerate(cfgs):
                Wv, dW, phi, dphi = self.build(cfg, idx, nA, r, th, ph, angc)
                d = J4.density(geo, Wv, dW, phi, dphi, self.cpl, self.x, parts=parts, d2phi=self._d2)
                tot = sum(d[p_] for p_ in parts if d.get(p_) is not None)
                for o in orders: out[ci][o][idx] = R2.ang_int(tot[o] / s_, W, idx.size)
        return out
    # ------------------------------------------------------------ scalar Green's function (values and derivatives)
    def green(self, l, f):
        st = self.st; M = st.M; m = self.m
        def pq(r):
            nu, nu1, lam, lam1 = st.bg(r)[:4]; return r * r * math.exp((nu - lam) / 2), l * (l + 1) * math.exp((nu + lam) / 2)
        def rhs(r, y):
            p, q = pq(r); return [y[1] / p, q * y[0]]
        r0 = self.r.min()
        sin_ = solve_ivp(rhs, [r0, self.r.max()], [r0 ** l, pq(r0)[0] * l * r0 ** (l - 1) if l else 0.0], method="LSODA", rtol=1e-11, atol=1e-30, dense_output=True)
        def Ql(zz, der=False):
            Lg = 0.5 * math.log((zz + 1) / (zz - 1))
            if l == 0: return Lg if not der else -1.0 / (zz * zz - 1)
            if l == 1: return zz * Lg - 1 if not der else Lg - zz / (zz * zz - 1)
            if l == 2: return (1.5 * zz * zz - 0.5) * Lg - 1.5 * zz if not der else 3 * zz * Lg - (1.5 * zz * zz - 0.5) / (zz * zz - 1) - 1.5
            if l == 3: return (2.5 * zz ** 3 - 1.5 * zz) * Lg - 2.5 * zz * zz + 2.0 / 3.0 if not der else (7.5 * zz * zz - 1.5) * Lg - (2.5 * zz ** 3 - 1.5 * zz) / (zz * zz - 1) - 5 * zz
            raise ValueError(l)
        rR = st.R * 1.0000001; zR = rR / M - 1
        sout = solve_ivp(rhs, [rR, r0], [Ql(zR), pq(rR)[0] * Ql(zR, True) / M], method="LSODA", rtol=1e-11, atol=1e-40, dense_output=True)
        def uout(r):
            if r >= rR: zz = r / M - 1; return Ql(zz), pq(r)[0] * Ql(zz, True) / M
            return tuple(sout.sol(r))
        ui = np.array([sin_.sol(r) for r in self.r]).T; uo = np.array([uout(r) for r in self.r]).T
        Wc = ui[0] * uo[1] - ui[1] * uo[0]; sel = self.r > 0.05 * st.R; Wm = float(np.median(Wc[sel])); wsp = float(np.max(np.abs(Wc[sel] / Wm - 1)))
        order = np.argsort(self.r); w = self.wr
        a = np.cumsum((ui[0] * f * w)[order]) - 0.5 * (ui[0] * f * w)[order]
        b = np.cumsum(((uo[0] * f * w)[order])[::-1])[::-1] - 0.5 * (uo[0] * f * w)[order]
        p = np.array([pq(r)[0] for r in self.r])
        phi = np.empty(self.n); dphi = np.empty(self.n)
        phi[order] = (uo[0][order] * a + ui[0][order] * b) / Wm
        dphi[order] = ((uo[1] / p)[order] * a + (ui[1] / p)[order] * b) / Wm
        return phi, dphi, wsp
    # ------------------------------------------------------------ scalar fields
    def scalar_fields(self):
        if self.mode == "gal" and not self.aether_only: return self.scalar_fields_gal()
        return self.scalar_fields_green()
    def scalar_fields_green(self):
        """phi11 (l = 1..3, from J at s t, psi = pi/2), phi02 (l = 0, 2: Omega^2 part of sqrt(-g) J and of sqrt(-g) g^rr acting on
        phi0), phi20 (l = 0, 2 about w: s^2 part of sqrt(-g) J, psi = 0)."""
        t0 = time.time(); x = self.x; nu, lam = self.B["nu"], self.B["lam"]; vol = self.r ** 2 * np.exp((nu + lam) / 2)
        base = dict(F=self.dip["F"], F1=self.dip["F1"], G=self.dip["G"], G1=self.dip["G1"], a=self.rot["a"], a1=self.rot["a1"], phi=False)
        res = {}; self.wsp = []
        def proj(psi, nph, getter, Ylist):
            J4.set_orders(3, 3); TH, PH, W = R2.ang_grid(self.nth, nph, psi); nA = TH.size
            out = {k: np.zeros(self.n) for k in Ylist}
            for idx in self.chunks(nA):
                r, th, ph, B, F = self.pointset(idx, TH, PH)
                geo = J4.geometry(r, th, B, F, c2=self.h.const["c2"])
                angc = self.angcache(psi, TH, PH, idx); s_ = np.sin(th)
                Wv, dW, phi, dphi = self.build(base, idx, nA, r, th, ph, angc)
                d = J4.density(geo, Wv, dW, phi, dphi, self.cpl, self.x, parts=("J",))
                vals = getter(d, geo, s_)
                for k, Yf in Ylist.items():
                    Y = Yf(th, ph); out[k][idx] = R2.ang_int(vals * Y / (1 if k[0] != "w" else 1), W, idx.size)
            return out
        # phi11 at psi = pi/2 (J at s^1 t^1, flat measure: J itself, no sqrt(-g))
        Y11 = {(l, mm): (lambda th, ph, l=l, mm=mm: np.real(ylm_c(l, mm, th + 0j, ph + 0j))) for l in (1, 2, 3) for mm in range(-l, l + 1)}
        J11 = proj(PI / 2, max(self.nph, 8), lambda d, geo, s_: d["J"][1, 1], Y11)
        pw = {k: float(np.sqrt(np.sum(v ** 2 * self.wr))) for k, v in J11.items()}; pmax = max(pw.values())
        phi11 = {}; e11 = 0.0
        for k, Jl in J11.items():
            if pw[k] <= 1e-9 * pmax: continue
            ph_, dph_, wsp = self.green(k[0], -4 * PI * x * vol * Jl); self.wsp.append(wsp); phi11[k] = (ph_, dph_)
            e11 += 0.5 * float(np.sum(vol * ph_ * Jl * self.wr))
        res["phi11"] = phi11; res["e11"] = e11
        # phi20 at psi = 0 (w = z): l = 0, 2 projections of J at s^2 t^0
        Y20 = {(l, 0): (lambda th, ph, l=l: np.real(ylm_c(l, 0, th + 0j, ph + 0j))) for l in (0, 2)}
        J20 = proj(0.0, 1, lambda d, geo, s_: d["J"][2, 0], Y20)
        for l in (0, 2):
            ph_, dph_, wsp = self.green(l, -4 * PI * x * vol * J20[(l, 0)]); self.wsp.append(wsp)
            res["phi20_%d" % l], res["phi20_%d_1" % l] = ph_, dph_
        # phi02: sqrt(-g) J and sqrt(-g) g^rr at t^2 (divided by sin th as the jets carry it), psi = 0
        sJ = proj(0.0, 1, lambda d, geo, s_: J4.jmul(geo["sqrtg"], d["J"])[0, 2] / s_, Y20)
        sg = proj(0.0, 1, lambda d, geo, s_: J4.jmul(geo["sqrtg"], geo["gi"][(1, 1)])[0, 2] / s_, Y20)
        for l in (0, 2):
            g_ = sg[(l, 0)] * self.m.bg["phi01"]; dg = np.zeros(self.n); o_ = np.argsort(self.r)
            for mask in (self.r[o_] < self.st.R, self.r[o_] >= self.st.R):
                ii = o_[mask]; dg[ii] = CubicSpline(self.r[ii], g_[ii])(self.r[ii], 1)
            ph_, dph_, wsp = self.green(l, -4 * PI * x * sJ[(l, 0)] - dg); self.wsp.append(wsp)
            res["phi02_%d" % l], res["phi02_%d_1" % l] = ph_, dph_
        self.sc = res; self.log("scalar fields %.1f s, wronskian spread %.1e" % (time.time() - t0, max(self.wsp)))
        return res
    # ------------------------------------------------------------ galileon: scalar fields by FEM in (f, f', f'') on the long grid
    def basis2(self, edges, k=3):
        t = np.concatenate([[edges[0]] * k, edges, [edges[-1]] * k]); nb = len(t) - k - 1
        Bv, Bd, Bdd = (np.zeros((self.n, nb)) for _ in range(3))
        for j in range(nb):
            c = np.zeros(nb); c[j] = 1.0; sp_ = BSpline(t, c, k, extrapolate=False)
            Bv[:, j] = np.nan_to_num(sp_(self.r)); Bd[:, j] = np.nan_to_num(sp_.derivative()(self.r)); Bdd[:, j] = np.nan_to_num(sp_.derivative(2)(self.r))
        return Bv[:, :-1], Bd[:, :-1], Bdd[:, :-1]
    def fem3(self, Q, g):
        if not hasattr(self, "_B3"): self._B3 = np.stack(self.basis2(self.edges_sc), axis=1)
        Mq = self._B3
        Kmat = np.einsum("q,qai,abq,qbj->ij", self.wr, Mq, Q, Mq, optimize=True); Gv = np.einsum("q,qai,aq->i", self.wr, Mq, g, optimize=True)
        c = np.linalg.solve(Kmat, -Gv); y = np.einsum("qai,i->aq", Mq, c)
        return y[0], y[1], y[2], dict(cond=float(np.linalg.cond(Kmat)), S_star=float(0.5 * Gv @ c))
    def scalar_Q(self, l):
        """pointwise quadratic form of the scalar operator for multipole l (static geometry, phi0 background, kin + gal)."""
        E = np.eye(3); one = np.ones(self.n); cq = []; keys = []
        mk = lambda y: dict(phi=True, sslot=(0, 1, "Y%d0" % l), sv=tuple(y[k] * one for k in range(3)))
        for i in range(3):
            for sg in (1.0, -1.0): cq.append(mk(sg * E[i])); keys.append((i, i))
            for j in range(i + 1, 3):
                for sg in (1.0, -1.0): cq.append(mk(sg * (E[i] + E[j]))); keys.append((i, j))
        cq.append(mk(0 * E[0]))       # even part S(y) = v(y) + v(-y) - 2 v(0) = y^T Q y (field-independent and linear parts removed)
        vq = self.evaluate(cq, 0.0, 1, 3, 1, [(0, 2)], parts=("kin", "gal"), full=True); v0 = vq[-1][(0, 2)]; vq = vq[:-1]
        Sv = {}
        for k, v in zip(keys, vq): Sv[k] = Sv.get(k, -2 * v0) + v[(0, 2)]
        Q = np.zeros((3, 3, self.n))
        for i in range(3): Q[i, i] = Sv[(i, i)]
        for i in range(3):
            for j in range(i + 1, 3): Q[i, j] = Q[j, i] = 0.5 * (Sv[(i, j)] - Sv[(i, i)] - Sv[(j, j)])
        return Q
    def scalar_fields_gal(self):
        t0 = time.time(); nu, lam = self.B["nu"], self.B["lam"]; vol = self.r ** 2 * np.exp((nu + lam) / 2)
        base = dict(F=self.dip["F"], F1=self.dip["F1"], G=self.dip["G"], G1=self.dip["G1"], a=self.rot["a"], a1=self.rot["a1"], phi=False)
        res = {}; self.wsp = [0.0]; self.fem_info = {}
        def proj(psi, nph, getter, Ylist):
            J4.set_orders(3, 3); TH, PH, W = R2.ang_grid(self.nth, nph, psi); nA = TH.size
            out = {k: np.zeros(self.n) for k in Ylist}
            for idx in self.chunks(nA):
                r, th, ph, B, F = self.pointset(idx, TH, PH)
                geo = J4.geometry(r, th, B, F, c2=self.h.const["c2"])
                angc = self.angcache(psi, TH, PH, idx)
                Wv, dW, phi, dphi = self.build(base, idx, nA, r, th, ph, angc)
                d = J4.density(geo, Wv, dW, phi, dphi, self.cpl, self.x, parts=("J",))
                vals = getter(d)
                for k, Yf in Ylist.items(): out[k][idx] = R2.ang_int(vals * Yf(th, ph), W, idx.size)
            return out
        self.Qs = {l: self.scalar_Q(l) for l in range(4)}
        z = np.zeros(self.n)
        Y11 = {(l, mm): (lambda th, ph, l=l, mm=mm: np.real(ylm_c(l, mm, th + 0j, ph + 0j))) for l in (1, 2, 3) for mm in range(-l, l + 1)}
        J11 = proj(PI / 2, max(self.nph, 8), lambda d: d["J"][1, 1], Y11)
        pw = {k: float(np.sqrt(np.sum(v ** 2 * self.wr))) for k, v in J11.items()}; pmax = max(pw.values())
        phi11 = {}; e11 = 0.0
        for k, Jl in J11.items():
            if pw[k] <= 1e-9 * pmax: continue
            f, f1, f2, info = self.fem3(self.Qs[k[0]], np.array([vol * Jl, z, z])); phi11[k] = (f, f1, f2)
            e11 += 0.5 * float(np.sum(vol * f * Jl * self.wr)); self.fem_info["phi11_%d_%d" % k] = info
        res["phi11"] = phi11; res["e11"] = e11
        Y20 = {(l, 0): (lambda th, ph, l=l: np.real(ylm_c(l, 0, th + 0j, ph + 0j))) for l in (0, 2)}
        J20 = proj(0.0, 1, lambda d: d["J"][2, 0], Y20)
        for l in (0, 2):
            f, f1, f2, info = self.fem3(self.Qs[l], np.array([vol * J20[(l, 0)], z, z]))
            res["phi20_%d" % l], res["phi20_%d_1" % l], res["phi20_%d_2" % l] = f, f1, f2; self.fem_info["phi20_%d" % l] = info
        # phi02: linear part from the full t^4 density (tal + kin + gal) with phi02 placed at t^2 (+/- unit polarisation)
        E = np.eye(3); one = np.ones(self.n)
        for l in (0, 2):
            cl = []
            for i in range(3):
                for sg_ in (1.0, -1.0):
                    c = dict(a=self.rot["a"], a1=self.rot["a1"], phi=True)
                    c["phi02_%d" % l], c["phi02_%d_1" % l], c["phi02_%d_2" % l] = (sg_ * E[i][k] * one for k in range(3)); cl.append(c)
            vl = self.evaluate(cl, 0.0, 1, 5, 1, [(0, 4)], parts=("tal", "kin", "gal"), full=True)
            g = np.array([(vl[2 * i][(0, 4)] - vl[2 * i + 1][(0, 4)]) / 2 for i in range(3)])
            f, f1, f2, info = self.fem3(self.Qs[l], g)
            res["phi02_%d" % l], res["phi02_%d_1" % l], res["phi02_%d_2" % l] = f, f1, f2; self.fem_info["phi02_%d" % l] = info
        self.sc = res; self.log("scalar fields (galileon FEM) %.1f s" % (time.time() - t0))
        return res
    # ------------------------------------------------------------ B-spline FEM for a set of radial fields
    def basis(self, k=None):
        k = self.spline_k if k is None else k
        e = self.edges; mult = getattr(self, "knot_mult", None)
        if mult is None: inner = list(e[1:-1])
        else:       # o4_route3: repeated interior knots (multiplicity m -> C^(k-m) continuity) at the radii selected by knot_mult(r)
            inner = []
            for x in e[1:-1]: inner += [x] * int(mult(x))
        t = np.concatenate([[e[0]] * (k + 1), inner, [e[-1]] * (k + 1)]); nb = len(t) - k - 1
        Bv = np.zeros((self.n, nb)); Bd = np.zeros((self.n, nb))
        for j in range(nb):
            c = np.zeros(nb); c[j] = 1.0; sp_ = BSpline(t, c, k, extrapolate=False)
            v = sp_(self.r); d = sp_.derivative()(self.r); Bv[:, j] = np.nan_to_num(v); Bd[:, j] = np.nan_to_num(d)
        return Bv[:, :-1], Bd[:, :-1]          # Dirichlet at r_out: drop the last function
    def fem(self, Q, g):
        """Q: (2K, 2K, n) pointwise quadratic form (L = 1/2 y^T Q y + g^T y) in y = (f_1..f_K, f_1'..f_K'); g: (2K, n)."""
        K2 = Q.shape[0]; K = K2 // 2; Bv, Bd = self.basis(); nb = Bv.shape[1]
        Mq = np.zeros((self.n, K2, K * nb))
        for k in range(K): Mq[:, k, k * nb:(k + 1) * nb] = Bv; Mq[:, K + k, k * nb:(k + 1) * nb] = Bd
        Kmat = np.einsum("q,qai,abq,qbj->ij", self.wr, Mq, Q, Mq, optimize=True); Gv = np.einsum("q,qai,aq->i", self.wr, Mq, g, optimize=True)
        # o4_route3: symmetric Jacobi scaling before the solve (the unscaled B-spline matrix spans ~17 decades because of the
        # r-powers of the coefficients; the scaled matrix is well conditioned), symmetric eigen-solve of the scaled system
        Ks = 0.5 * (Kmat + Kmat.T); dd = 1 / np.sqrt(np.abs(np.diag(Ks))); Kss = Ks * dd[:, None] * dd[None, :]
        ew, ev_ = np.linalg.eigh(Kss); keep = np.abs(ew) > 1e-13 * np.max(np.abs(ew))       # pseudo-inverse (exact null modes dropped)
        iw = np.where(keep, 1 / np.where(keep, ew, 1.0), 0.0)
        c = dd * (ev_ @ ((ev_.T @ (-Gv * dd)) * iw)); y = np.einsum("qai,i->aq", Mq, c)
        self.last_scaled_cond = float(np.max(np.abs(ew)) / np.min(np.abs(ew[keep]))); self.last_null = int(np.sum(~keep))
        cond = float(np.linalg.cond(Kmat)); cond_scaled = self.last_scaled_cond
        dsc = 1 / np.sqrt(np.abs(np.diag(Kmat))); ev = np.linalg.eigvalsh(0.5 * (Kmat + Kmat.T) * dsc[:, None] * dsc[None, :])
        return y[:K], y[K:], dict(cond=cond, cond_scaled=cond_scaled, n_null=self.last_null, S_star=float(0.5 * Gv @ c), eig_min_abs=float(np.min(np.abs(ev))), n_neg=int(np.sum(ev < 0)), n=int(ev.size))
    def quad_form(self, mk_cfg, nvar, psi, ns, nt, nph, order_q, order_l, full_base):
        """pointwise polarisation. mk_cfg(vals, ders, slot) -> cfg. Quadratic part from the cheap slot evaluation,
        linear part from +/- unit evaluations of the full configuration."""
        K2 = 2 * nvar; E = np.eye(K2); one = np.ones(self.n)
        def vecs(y): return [y[i] * one for i in range(nvar)], [y[nvar + i] * one for i in range(nvar)]
        # quadratic: slot evaluations (field at the slot order, only the new field present). The slot density at the order oq
        # can also hold a field-independent part and a part linear in the field (static-aether, phi0 and frame-dragging terms of
        # the rotating background), so the quadratic form is taken from the even part: S(y) = v(y) + v(-y) - 2 v(0) = y^T Q y.
        cq = []; keys = []
        for i in range(K2):
            for sg in (1.0, -1.0): cq.append(mk_cfg(*vecs(sg * E[i]), slot=True)); keys.append((i, i, sg))
            for j in range(i + 1, K2):
                for sg in (1.0, -1.0): cq.append(mk_cfg(*vecs(sg * (E[i] + E[j])), slot=True)); keys.append((i, j, sg))
        cq.append(mk_cfg(*vecs(0 * E[0]), slot=True))
        ns_q, nt_q, oq = order_q
        vq = self.evaluate(cq, psi, ns_q, nt_q, nph, [oq]); v0 = vq[-1][oq]; vq = vq[:-1]; self.slot_const = v0
        Sv = {}
        for (i, j, sg), v in zip(keys, vq): Sv[(i, j)] = Sv.get((i, j), -2 * v0) + v[oq]
        self.slot_lin = max(float(np.max(np.abs(v[oq] - v0 - 0.5 * Sv[(i, j)]))) for (i, j, sg), v in zip(keys, vq))
        Q = np.zeros((K2, K2, self.n))
        for i in range(K2): Q[i, i] = Sv[(i, i)]
        for i in range(K2):
            for j in range(i + 1, K2): Q[i, j] = Q[j, i] = 0.5 * (Sv[(i, j)] - Sv[(i, i)] - Sv[(j, j)])
        # linear: full configuration with +/- unit field
        cl = []
        for i in range(K2): cl.append(mk_cfg(*vecs(E[i]), slot=False)); cl.append(mk_cfg(*vecs(-E[i]), slot=False))
        vl = self.evaluate(cl, psi, ns, nt, nph, [order_l])
        g = np.array([(vl[2 * i][order_l] - vl[2 * i + 1][order_l]) / 2 for i in range(K2)])
        return Q, g
    def cfg_known(self):
        c = dict(F=self.dip["F"], F1=self.dip["F1"], G=self.dip["G"], G1=self.dip["G1"], a=self.rot["a"], a1=self.rot["a1"])
        c.update({k: v for k, v in self.sc.items() if k.startswith("phi02") or k.startswith("phi20")}); c["phi11"] = self.sc["phi11"]
        return c
    def solve_a3(self):
        t0 = time.time(); base = self.cfg_known()
        def mk(vals, ders, slot):
            c = dict(base) if not slot else dict(phi=True)
            c.update(a31=vals[0], a33=vals[1], a31_1=ders[0], a33_1=ders[1])
            if slot: c["a3slot"] = (0, 1); c.pop("a31_x", None)
            return c
        # slot evaluation: put a3 at t^1 (static geometry, NT = 3, coefficient t^2); full: NT = 7, NS = 1, coefficient t^6
        def mk2(vals, ders, slot):
            c = mk(vals, ders, slot)
            if slot:
                c = dict(phi=True, a3slot=(0, 1), a31=vals[0], a33=vals[1], a31_1=ders[0], a33_1=ders[1])
            return c
        Q, g = self.quad_form(mk2, 2, 0.0, 1, 7, 1, (1, 3, (0, 2)), (0, 6), base)
        a3v, a3d, info = self.fem(Q, g)
        self.a3 = dict(a31=a3v[0], a33=a3v[1], a31_1=a3d[0], a33_1=a3d[1]); self.a3info = info
        self.log("a3 solve %.1f s cond %.1e" % (time.time() - t0, info["cond"])); return self.a3
    def solve_b(self, psi=PI / 3):
        t0 = time.time(); base = self.cfg_known(); base.update(self.a3)
        def mk(vals, ders, slot):
            if slot: return dict(phi=True, bslot=(1, 0), b=vals, b1=ders)
            c = dict(base); c.update(b=vals, b1=ders); return c
        Q, g = self.quad_form(mk, 7, psi, 3, 5, self.nph, (3, 1, (2, 0)), (2, 4), base)
        bv, bd, info = self.fem(Q, g)
        self.b = dict(b=list(bv), b1=list(bd)); self.binfo = info
        self.log("b solve %.1f s cond %.1e" % (time.time() - t0, info["cond"])); return self.b
    def delta_term(self, cfg, psi, nph):
        """Omega^4 delta-function part of eps at the EOS boundaries: sum_b int dOmega [sqrt(-g) phi gamma^2]_{s^2} eps_delta."""
        if self.aether_only: return 0.0
        J4.set_orders(3, 5); TH, PH, W = R2.ang_grid(self.nth, nph, psi); nA = TH.size; tot = 0.0
        for rb, vals in self.h.dedp_jumps():
            r = np.full(nA, rb); th, ph = TH, PH
            Bp = self.h.bgarr(np.array([rb])); B = {k: np.repeat(v, nA) for k, v in Bp.items()}
            Hf = self._ht_interp(np.array([rb])); F = {k: tuple(np.repeat(x, nA) for x in v) for k, v in Hf.items()}
            geo0 = J4.geometry(r, th, B, F, c2=self.h.const["c2"], c4=self.h.const["c4"])
            dH2 = geo0["dH"][0, 2]; A = B["eps"] + B["p"]
            strength = 0.5 * A * (vals[1] - vals[0]) * dH2 ** 2 / (B["nu1"] / 2)
            de = J4.jzero(nA); de[0, 4] = strength
            geo1 = dict(geo0); geo1["eps"] = geo0["eps"] + de
            # field arrays at the single radius: interpolate cfg radial arrays to rb
            c1 = {}
            for k, v in cfg.items():
                if isinstance(v, np.ndarray): c1[k] = np.array([np.interp(rb, self.r[np.argsort(self.r)], v[np.argsort(self.r)])])
                elif k == "phi11": c1[k] = {kk: tuple(np.array([np.interp(rb, np.sort(self.r), q[np.argsort(self.r)])]) for q in vv) for kk, vv in v.items()}
                elif k in ("b", "b1"): c1[k] = [np.array([np.interp(rb, np.sort(self.r), q[np.argsort(self.r)])]) for q in v]
                else: c1[k] = v
            saved = (self.r, self.m.bg)
            self.r = np.array([rb]); self.m.bg = {kk: np.array([np.interp(rb, np.sort(saved[0]), vv[np.argsort(saved[0])])]) if isinstance(vv, np.ndarray) and vv.size == saved[0].size else vv for kk, vv in saved[1].items()}
            angc = self.angcache(psi, TH, PH, np.array([0])); s_ = np.sin(th)
            Wv, dW, phi, dphi = self.build(c1, np.array([0]), nA, r, th, ph, angc)
            self.r, self.m.bg = saved
            d1 = J4.density(geo1, Wv, dW, phi, dphi, self.cpl, self.x, parts=("tal",))["tal"]
            d0 = J4.density(geo0, Wv, dW, phi, dphi, self.cpl, self.x, parts=("tal",))["tal"]
            tot += float(((d1 - d0)[2, 4] / s_ * W).sum())
        return tot
    def observable(self):
        self.cpl = self.cpl_true      # o4_route3: field solves may use gauge-fixing weights, the observable never does
        t0 = time.time(); cfg = self.cfg_known(); cfg.update(self.a3); cfg.update(self.b)
        L = {}; Ld = {}
        for psi, nph in ((0.0, 1), (PI / 2, self.nph)):
            v = self.evaluate([cfg], psi, 3, 5, nph, [(2, 2), (2, 4)], full=True)[0]
            L[psi] = {o: float(np.sum(v[o] * self.wr)) for o in v}; Ld[psi] = self.delta_term(cfg, psi, nph)
            L[(psi, "main")] = {o: float(np.sum(v[o][:self.nmain] * self.wr[:self.nmain])) for o in v}
        B2 = L[0.0][(2, 2)] - L[PI / 2][(2, 2)]; B4_smooth = L[0.0][(2, 4)] - L[PI / 2][(2, 4)]; B4d = Ld[0.0] - Ld[PI / 2]
        I = self.st.I; J3 = self.J3()
        B2m = L[(0.0, "main")][(2, 2)] - L[(PI / 2, "main")][(2, 2)]; B4m = L[(0.0, "main")][(2, 4)] - L[(PI / 2, "main")][(2, 4)] + B4d
        out = dict(B2=B2, B4_smooth=B4_smooth, B4_delta=B4d, B4=B4_smooth + B4d, I=I, J3=J3, alpha2hat_2=4 * B2 / I,
                   B2_main=B2m, B4_main=B4m, k4_main=(B4m / B2m - J3 / I) if B2m else float("nan"),
                   k4=((B4_smooth + B4d) / B2 - J3 / I) if B2 else float("nan"), k4_B=((B4_smooth + B4d) / B2) if B2 else float("nan"), k4_J=-J3 / I)
        self.log("observable %.1f s" % (time.time() - t0)); return out
    def J3(self):
        h = self.h; sg = h.segs[-1]; r = sg["r"][-80:-20]; w = h.w31[-1]["w"][-80:-20]
        X = np.vstack([2 / r ** 3, 1 / r ** 4, 1 / r ** 5, 1 / r ** 6]).T; return float(np.linalg.lstsq(X, w, rcond=None)[0][0])
def run(eos, M, bench, tag="", cpl=None, aether_only=False, **grid):
    t0 = time.time(); o = O4(eos, M, bench, cpl=cpl, aether_only=aether_only, **grid)
    o.scalar_fields(); o.solve_a3(); o.solve_b(); res = o.observable()
    res.update(eos=eos, M=M, bench=bench, cpl=list(o.m.cpl), aether_only=aether_only, C=o.st.C, R=o.st.R, Mkm=o.st.M, grid=grid, e11=o.sc["e11"], wsp=max(o.wsp),
               a3_cond=o.a3info["cond"], b_cond=o.binfo["cond"], a3_eig=[o.a3info["eig_min_abs"], o.a3info["n_neg"], o.a3info["n"]], b_eig=[o.binfo["eig_min_abs"], o.binfo["n_neg"], o.binfo["n"]], ht4=dict(c2=o.h.const["c2"], c4=o.h.const["c4"], dM2=float(o.h.l0[-1]["m"][-1]), dM4=float(o.h.l40[-1]["m"][-1])),
               t=time.time() - t0)
    os.makedirs(RES, exist_ok=True)
    ms = ("%.1f" % M) if abs(round(M, 1) - M) < 1e-12 else ("%.3f" % M)
    fn = os.path.join(RES, "%s_%s_%s%s.json" % (eos, ms, bench, ("_" + tag) if tag else ""))
    json.dump(res, open(fn, "w"), indent=1); print(json.dumps({k: v for k, v in res.items() if not isinstance(v, dict)}), flush=True)
    return res
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--eos", default="SLy"); ap.add_argument("--M", type=float, default=1.4); ap.add_argument("--bench", default="new")
    ap.add_argument("--nth", type=int, default=16); ap.add_argument("--nph", type=int, default=8); ap.add_argument("--npan", type=int, default=8)
    ap.add_argument("--nout", type=int, default=30); ap.add_argument("--rout", type=float, default=200.0); ap.add_argument("--nseg", type=int, default=200)
    ap.add_argument("--tag", default=""); ap.add_argument("--check", action="store_true"); ap.add_argument("--write-ref", action="store_true")
    ap.add_argument("--cpl", default="", help="c1,c2,c3,c4 (overrides the benchmark couplings; x unchanged)")
    ap.add_argument("--aether_only", action="store_true", help="TAL coupling and scalar off (pure Einstein-aether part)")
    a = ap.parse_args()
    if a.check:
        res = run("SLy", 1.4, "new", tag="check", nth=8, nph=8, npan=4, nout=12, rout=200.0, nseg=120)
        if "--write-ref" in sys.argv: json.dump(res, open(os.path.join(RES, "check_ref.json"), "w"), indent=1)
        ref = json.load(open(os.path.join(RES, "check_ref.json")))
        ok = abs(res["k4"] / ref["k4"] - 1) < 1e-6 and abs(res["B2"] / ref["B2"] - 1) < 1e-8
        print("o4_route2 check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    run(a.eos, a.M, a.bench, tag=a.tag, aether_only=a.aether_only, cpl=[float(v) for v in a.cpl.split(",")] if a.cpl else None, nth=a.nth, nph=a.nph, npan=a.npan, nout=a.nout, rout=a.rout, nseg=a.nseg)
