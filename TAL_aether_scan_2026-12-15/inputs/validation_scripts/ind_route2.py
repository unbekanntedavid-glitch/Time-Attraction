#!/usr/bin/env python3
"""ind_route2.py - independent computation of the spin-precession alpha2-hat (Route 2) for Einstein-aether + TAL.
Pipeline (all from scratch; only the EOS tables are shared with v3):
  ind_background.Star   GR star, frame dragging, Hartle-Thorne l = 2 sector, static scalar phi0
  (1,0)  dipole aether profile F, G: Euler-Lagrange equations of the w^2 part of the action, coefficients obtained exactly
         from the jet density (quadratic form), solved as a two-point BVP in ln r (scipy solve_bvp, collocation)
  (0,1)  aether rotation a(r) (coordinate angular velocity per Omega): same method on the Omega^2 part
  (1,1)  scalar phi11: Green's function of the static scalar operator, source = w Omega part of sqrt(-g) J
  (0,2)  scalar phi02 (l = 2): source = Omega^2 part of sqrt(-g) J plus the O(Omega^2) change of the operator acting on phi0
  L(psi) at w^2 Omega^2 = int [sqrt(-g)(L_ae/16pi + phi0 J)]_{s2t2} + int sqrt(-g0) phi02 J20 + 1/2 int sqrt(-g0) phi11 J11
  (two-parameter 2n+1 rule; phi20 is not needed and not added; l = 0 parts at O(Omega^2) are isotropic and dropped)
  alpha2-hat = 4 [L(0) - L(pi/2)] / (I Omega^2 w^2)  (Foutch's normalisation; see observable.py for the torque derivation).
Usage: python3 ind_route2.py --eos SLy --M 1.4 --bench new [--nth 16 --nph 8 --rout 2e4 --npan 8]  -> results/ind_route2_<eos>_<M>_<bench>[_tag].json
       python3 ind_route2.py --check   (fast: SLy 1.4 new at a coarse grid, must reproduce the stored reference within 1e-6)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, math, time, argparse
import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.special import sph_harm_y
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "results"); sys.path.insert(0, HERE)
import ind_background as BG, ind_jets as JT
PI = math.pi
BENCH = {"new": (5e-6, 4e-6, -5e-6, -4.9995e-6), "old": (5e-06, 4.00103200026e-06, -4.9999999995e-06, -1e-06)}

def eos_boundary_radii(st):
    from scipy.optimize import brentq
    pb = st.E.pb * BG.CONV; out = []
    f = lambda r, P: st.sol.sol(r)[1] - P
    for P in pb:
        if P >= st.pc or P <= st.sol.sol(st.R)[1]: continue
        try: out.append(brentq(f, st.r0 * 10, st.R * (1 - 1e-12), args=(P,), xtol=1e-13))
        except ValueError: pass
    return out

def radial_nodes(st, npan=8, rout=2e4, nin=None, nout=30):
    R = st.R
    bi = [1e-4, 3e-3, 0.02, 0.06, 0.15, 0.3, 0.5, 0.65, 0.78, 0.87, 0.93, 0.965, 0.983, 0.992, 0.996, 0.998, 0.999, 0.9995, 0.99975, 0.9999, 1.0]
    # panel edges also at the radii where the pressure crosses an EOS piece boundary (de/dp is discontinuous there)
    rb = eos_boundary_radii(st)
    bi = sorted(set([round(x, 12) for x in bi] + [x / R for x in rb]))
    bi = [x for i, x in enumerate(bi) if i == 0 or x - bi[i - 1] > 1e-9]
    xg, wg = np.polynomial.legendre.leggauss(npan)
    rs, ws = [], []
    for a, b in zip(bi[:-1], bi[1:]):
        a *= R; b *= R; rs.append((a + b) / 2 + (b - a) / 2 * xg); ws.append((b - a) / 2 * wg)
    lb = np.linspace(math.log(R), math.log(rout), nout + 1)
    for a, b in zip(lb[:-1], lb[1:]):
        u = (a + b) / 2 + (b - a) / 2 * xg; rs.append(np.exp(u)); ws.append((b - a) / 2 * wg * np.exp(u))
    return np.concatenate(rs), np.concatenate(ws)

def bg_at(st, rr):
    keys = ["nu", "nu1", "lam", "lam1", "eps", "p", "dedp", "om", "om1", "h2", "k2", "m2", "h1", "k1", "m21", "p2s", "phi0", "phi01"]
    out = {k: np.zeros(rr.size) for k in keys}
    for i, r in enumerate(rr):
        nu, nu1, lam, lam1, e, p, dedp = st.bg(r); om, om1 = st.omega(r); f = st.l2fields(r)
        d = 1e-6 * r
        if abs(r - st.R) < 2 * d: d = 0.25 * abs(r - st.R) if r != st.R else 1e-9
        m21 = (st.l2fields(r + d)["m2"] - st.l2fields(r - d)["m2"]) / (2 * d)
        ph, ph1 = st.phi0(r)
        for k, v in zip(keys, (nu, nu1, lam, lam1, e, p, dedp, om, om1, f["h2"], f["k2"], f["m2"], f["h1"], f["k1"], m21, f["p2s"], ph, ph1)):
            out[k][i] = v
    return out

def ang_grid(nth, nph, psi):
    x, w = np.polynomial.legendre.leggauss(nth); th = np.arccos(x)
    if nph == 1: ph = np.array([0.0]); wp = np.array([2 * PI])
    else: ph = np.arange(nph) * 2 * PI / nph; wp = np.full(nph, 2 * PI / nph)
    TH, PH = np.meshgrid(th, ph, indexing="ij"); W = np.outer(w, wp)
    return TH.ravel(), PH.ravel(), W.ravel()   # weights for d(cos th) d ph (the jet densities already contain sin th via sqrt(-g))

def points(bgr, ridx, TH, PH, fields):
    """expand radial arrays (index ridx) times angular grid into point dict."""
    nA = TH.size; P = {}
    rr = bgr["r"][ridx]
    P["r"] = np.repeat(rr, nA); P["th"] = np.tile(TH, rr.size); P["ph"] = np.tile(PH, rr.size)
    for k, v in bgr.items():
        if k == "r": continue
        P[k] = np.repeat(v[ridx], nA)
    for k, v in fields.items(): P[k] = np.repeat(np.asarray(v)[ridx] if np.ndim(v) else np.full(rr.size, v), nA)
    return P

def ang_int(vals, W, nr):
    """integrate over angles: vals shape (nr*nA,), W angular weights for dmu dphi; jets have sqrt(-g) with sin(theta) -> divide."""
    return (vals.reshape(nr, -1) * W[None, :]).sum(1)

class Model:
    def __init__(self, eos, M, bench, nth=16, nph=8, rout=200.0, npan=8, nout=30, l2=True):
        self.eos, self.M, self.bench = eos, M, bench; self.cpl = BENCH[bench]
        t0 = time.time(); self.st = BG.Star(eos, M); self.t_bg = time.time() - t0
        self.nth, self.nph, self.rout = nth, nph, rout
        self.r, self.wr = radial_nodes(self.st, npan, rout * self.st.R, nout=nout)
        self.bg = bg_at(self.st, self.r); self.bg["r"] = self.r
        self.n = self.r.size
    # ---------- generic: radial reduced Lagrangian from the jet density
    def red_lag(self, fields, order, parts, phi_on=True, psi=0.0, nph=1):
        TH, PH, W = ang_grid(self.nth, nph, psi)
        bgr = dict(self.bg)
        if not phi_on: bgr = dict(bgr); bgr["phi0"] = np.zeros(self.n)
        out = np.zeros(self.n)
        chunk = max(1, 4000 // TH.size)
        for i0 in range(0, self.n, chunk):
            idx = np.arange(i0, min(self.n, i0 + chunk))
            P = points(bgr, idx, TH, PH, fields)
            P["phi0"] = P["phi0"]
            d = JT.density(P, self.cpl, psi, parts=parts)
            v = sum(d[p][order] for p in parts)
            # density = sqrt(-g) * ...; sqrt(-g) contains r^2 sin(theta); integrate dtheta dphi = dmu dphi / sin(theta)
            v = v / np.sin(P["th"])
            out[idx] = ang_int(v, W, idx.size)
        return out
    # ---------- (1,0) dipole profile
    def dipole(self, coupled=True):
        z = np.zeros(self.n); o = np.ones(self.n); base = dict(a=z, a1=z)
        names = ["F", "G", "F1", "G1"]; parts = ("ae", "tal") if coupled else ("ae",)
        def ev(vec):
            f = dict(base); f.update({k: v * o for k, v in zip(names, vec)}); return self.red_lag(f, (2, 0), parts, phi_on=coupled)
        E = np.eye(4); diag = [ev(E[i]) for i in range(4)]
        Q = np.zeros((4, 4, self.n))
        for i in range(4):
            Q[i, i] = diag[i]
            for j in range(i + 1, 4):
                Q[i, j] = Q[j, i] = (ev(E[i] + E[j]) - diag[i] - diag[j]) / 2
        self.Qdip = Q
        lr = np.log(self.r); sp_ = CubicSpline(lr, Q, axis=2)
        def rhs(xi, Y):
            r = np.exp(xi); q = sp_(xi)      # (4,4,m)
            y = Y[:2]; Pi = Y[2:]
            A = q[:2, :2]; B = q[:2, 2:]; C = q[2:, 2:]
            Ci = np.linalg.inv(np.moveaxis(C, 2, 0))
            yp = np.einsum("mij,jm->im", Ci, Pi / 2 - np.einsum("jim,jm->im", B, y))
            Pip = 2 * (np.einsum("ijm,jm->im", A, y) + np.einsum("ijm,jm->im", B, yp))
            return np.vstack([r * yp, r * Pip])
        def bc(Ya, Yb):
            ra = self.r[0]; q = sp_(math.log(ra)); B = q[:2, 2:]; C = q[2:, 2:]
            yp = np.linalg.solve(C, Ya[2:] / 2 - B.T @ Ya[:2])
            rb = self.r[-1]; qb = sp_(math.log(rb)); Bb = qb[:2, 2:]; Cb = qb[2:, 2:]
            ypb = np.linalg.solve(Cb, Yb[2:] / 2 - Bb.T @ Yb[:2])
            # Robin condition from the 1/r tail of the profile: (F - 1) + r F' = 0, (G - 1) + r G' = 0
            return np.array([Ya[0] - Ya[1], yp[0], Yb[0] - 1.0 + rb * ypb[0], Yb[1] - 1.0 + rb * ypb[1]])
        xi = np.log(self.r); Y0 = np.zeros((4, xi.size)); Y0[0] = 1; Y0[1] = 1
        sol = solve_bvp(rhs, bc, xi, Y0, tol=1e-9, max_nodes=200000)
        if not sol.success: raise RuntimeError("dipole BVP: " + sol.message)
        Y = sol.sol(xi); q = Q
        yp = np.array([np.linalg.solve(q[2:, 2:, k], Y[2:, k] / 2 - q[:2, 2:, k].T @ Y[:2, k]) for k in range(self.n)]).T
        return dict(F=Y[0], G=Y[1], F1=yp[0], G1=yp[1], bvp_rms=float(np.max(sol.rms_residuals)), nodes=int(sol.x.size))
    # ---------- (0,1) aether rotation
    def rotation(self, coupled=True):
        z = np.zeros(self.n); o = np.ones(self.n); base = dict(F=z, F1=z, G=z, G1=z)
        parts = ("ae", "tal") if coupled else ("ae",)
        def ev(a, a1):
            f = dict(base); f.update(a=a * o, a1=a1 * o); return self.red_lag(f, (0, 2), parts, phi_on=coupled)
        l00 = ev(0, 0); lp0 = ev(1, 0); lm0 = ev(-1, 0); l0p = ev(0, 1); l0m = ev(0, -1); l11 = ev(1, 1)
        al = (lp0 + lm0) / 2 - l00; de = (lp0 - lm0) / 4; ga = (l0p + l0m) / 2 - l00; ep = (l0p - l0m) / 4
        be = (l11 - l00 - al - ga - 2 * de - 2 * ep) / 2
        self.Qrot = np.array([al, be, ga, de, ep])
        lr = np.log(self.r); sp_ = CubicSpline(lr, self.Qrot, axis=1)
        def rhs(xi, Y):
            r = np.exp(xi); q = sp_(xi); al, be, ga, de, ep = q
            a, Pi = Y; a1 = (Pi / 2 - be * a - ep) / ga
            return np.vstack([r * a1, r * 2 * (al * a + be * a1 + de)])
        def bc(Ya, Yb):
            q = sp_(math.log(self.r[0])); al, be, ga, de, ep = q
            qb = sp_(math.log(self.r[-1])); alb, beb, gab, deb, epb = qb; a1b = (Yb[1] / 2 - beb * Yb[0] - epb) / gab
            return np.array([(Ya[1] / 2 - be * Ya[0] - ep) / ga, self.r[-1] * a1b + 3 * Yb[0]])   # a ~ r^-3 tail
        xi = np.log(self.r); Y0 = np.zeros((2, xi.size)); Y0[0] = 0.2
        sol = solve_bvp(rhs, bc, xi, Y0, tol=1e-9, max_nodes=200000)
        if not sol.success: raise RuntimeError("rotation BVP: " + sol.message)
        Y = sol.sol(xi); al, be, ga, de, ep = self.Qrot
        a1 = (Y[1] / 2 - be * Y[0] - ep) / ga
        return dict(a=Y[0], a1=a1, bvp_rms=float(np.max(sol.rms_residuals)))
    # ---------- scalar Green's function for (p phi')' - l(l+1) e^{(nu+lam)/2} phi = f
    def green(self, l, f):
        st = self.st; M = st.M
        def pq(r):
            nu, nu1, lam, lam1 = st.bg(r)[:4]; return r * r * math.exp((nu - lam) / 2), l * (l + 1) * math.exp((nu + lam) / 2)
        def rhs(r, y):
            p, q = pq(r); return [y[1] / p, q * y[0]]
        r0 = self.r[0]
        sin_ = solve_ivp(rhs, [r0, self.r[-1]], [r0 ** l, pq(r0)[0] * l * r0 ** (l - 1)], method="LSODA", rtol=1e-11, atol=1e-30, dense_output=True)
        # outer solution: Q_l(r/M - 1) in the exterior, integrated inward
        def Ql(zz, der=False):
            Lg = 0.5 * math.log((zz + 1) / (zz - 1))
            if l == 1: return zz * Lg - 1 if not der else Lg - zz / (zz * zz - 1)
            if l == 2: return (1.5 * zz * zz - 0.5) * Lg - 1.5 * zz if not der else 3 * zz * Lg - (1.5 * zz * zz - 0.5) / (zz * zz - 1) - 1.5
            if l == 3: return (2.5 * zz ** 3 - 1.5 * zz) * Lg - 2.5 * zz * zz + 2.0 / 3.0 if not der else (7.5 * zz * zz - 1.5) * Lg - (2.5 * zz ** 3 - 1.5 * zz) / (zz * zz - 1) - 5 * zz
            raise ValueError(l)
        rR = st.R * 1.0000001; zR = rR / M - 1
        yR = [Ql(zR), pq(rR)[0] * Ql(zR, True) / M]
        sout_in = solve_ivp(rhs, [rR, r0], yR, method="LSODA", rtol=1e-11, atol=1e-40, dense_output=True)
        def uout(r):
            if r >= rR: zz = r / M - 1; return Ql(zz), pq(r)[0] * Ql(zz, True) / M
            return tuple(sout_in.sol(r))
        ui = np.array([sin_.sol(r) for r in self.r]).T; uo = np.array([uout(r) for r in self.r]).T
        Wc = ui[0] * uo[1] - ui[1] * uo[0]       # p (u_in u_out' - u_in' u_out), constant
        sel = self.r > 0.05 * st.R; Wm = float(np.median(Wc[sel])); wsp = float(np.max(np.abs(Wc[sel] / Wm - 1)))
        # phi(r) = [u_out(r) int_0^r u_in f + u_in(r) int_r^inf u_out f] / W  (quadrature on the Gauss nodes, cumulative)
        order = np.argsort(self.r); w = self.wr
        a = np.cumsum((ui[0] * f * w)[order]); b = np.cumsum(((uo[0] * f * w)[order])[::-1])[::-1]
        # half-weight correction for the self node
        a = a - 0.5 * (ui[0] * f * w)[order]; b = b - 0.5 * (uo[0] * f * w)[order]
        phi = np.empty(self.n); phi[order] = (uo[0][order] * a + ui[0][order] * b) / Wm
        return phi, wsp
    # ---------- assemble
    def run(self, a_mode="self", prof_mode="coupled"):
        res = {}
        t0 = time.time()
        dip_c = self.dipole(True); dip_0 = self.dipole(False)
        rot_c = self.rotation(True); rot_0 = self.rotation(False)
        res["t_fields"] = time.time() - t0
        self.f = dict(dip_c=dip_c, dip_0=dip_0, rot_c=rot_c, rot_0=rot_0)
        a_var = {"self": (rot_c["a"], rot_c["a1"]), "static": (np.zeros(self.n), np.zeros(self.n)), "zamo": (self.bg["om"], self.bg["om1"]), "self_phi0off": (rot_0["a"], rot_0["a1"])}
        out = {}
        for param, psi in [(pa, ps) for pa in ("coord", "v3") for ps in (0.0, PI / 2)]:
            nph = 1 if psi == 0.0 else self.nph
            for prof, dp in (("coupled", dip_c), ("phi0", dip_0)):
                for av, (a, a1) in a_var.items():
                    for l2 in (1.0, 0.0):
                        fields = dict(F=dp["F"], F1=dp["F1"], G=dp["G"], G1=dp["G1"], a=a, a1=a1)
                        TH, PH, W = ang_grid(self.nth, nph, psi)
                        bgr = dict(self.bg); bgr["l2"] = np.full(self.n, l2)
                        tal = np.zeros(self.n); ae = np.zeros(self.n)
                        chunk = max(1, 4000 // TH.size)
                        for i0 in range(0, self.n, chunk):
                            idx = np.arange(i0, min(self.n, i0 + chunk)); P = points(bgr, idx, TH, PH, fields)
                            d = JT.density(P, self.cpl, psi, parts=("ae", "tal"), param=param)
                            s_ = np.sin(P["th"])
                            tal[idx] = ang_int(d["tal"][2, 2] / s_, W, idx.size); ae[idx] = ang_int(d["ae"][2, 2] / s_, W, idx.size)
                        out[(param, psi, prof, av, l2)] = (float(np.sum(tal * self.wr)), float(np.sum(ae * self.wr)))
        # scalar phi11 (from the w Omega part of sqrt(-g) J at psi = pi/2; psi = 0 gives zero by symmetry, checked)
        sc = {}
        for prof, dp in (("coupled", dip_c), ("phi0", dip_0)):
            for av, (a, a1) in a_var.items():
                vals = {}
                for psi in (0.0, PI / 2):
                    nph = 1 if psi == 0.0 else max(self.nph, 8)
                    TH, PH, W = ang_grid(self.nth, nph, psi)
                    fields = dict(F=dp["F"], F1=dp["F1"], G=dp["G"], G1=dp["G1"], a=a, a1=a1)
                    bgr = dict(self.bg); bgr["l2"] = np.ones(self.n)
                    J11 = np.zeros((self.n, TH.size)); J20 = np.zeros((self.n, TH.size)); sJ02 = np.zeros((self.n, TH.size)); sg = np.zeros((self.n, TH.size))
                    chunk = max(1, 4000 // TH.size)
                    for i0 in range(0, self.n, chunk):
                        idx = np.arange(i0, min(self.n, i0 + chunk)); P = points(bgr, idx, TH, PH, fields)
                        d = JT.density(P, self.cpl, psi, parts=(), want=("J", "sqrtg", "sg_grr"))
                        s_ = np.sin(P["th"])
                        J11[idx] = d["J"][1, 1].reshape(idx.size, -1); J20[idx] = d["J"][2, 0].reshape(idx.size, -1)
                        sJ = JT.jmul(d["sqrtg"], d["J"]); sJ02[idx] = (sJ[0, 2] / s_).reshape(idx.size, -1)
                        sg[idx] = (d["sg_grr"][0, 2] / s_).reshape(idx.size, -1)
                    vals[psi] = (TH, PH, W, J11, J20, sJ02, sg)
                nu, lam = self.bg["nu"], self.bg["lam"]; vol = self.r ** 2 * np.exp((nu + lam) / 2)
                x = self.st.x
                # phi11: project J11 (psi = pi/2) on real Y_lm, l = 1..3
                TH, PH, W, J11, J20, sJ02, sg = vals[PI / 2]
                e11 = 0.0; pw = {}; wsps = []; Jls = {}
                for l in (1, 2, 3):
                    for m in range(-l, l + 1):
                        Y = real_ylm(l, m, TH, PH); Jl = (J11 * Y[None, :] * W[None, :]).sum(1)
                        pw[(l, m)] = float(np.sqrt(np.sum(Jl ** 2 * self.wr))); Jls[(l, m)] = Jl
                pmax = max(pw.values())
                for (l, m), Jl in Jls.items():
                        nrm = pw[(l, m)]
                        if nrm <= 1e-9 * pmax: continue
                        phi_l, wsp = self.green(l, -4 * PI * x * vol * Jl); wsps.append(wsp)
                        e11 += 0.5 * float(np.sum(vol * phi_l * Jl * self.wr))
                tot_pw = math.sqrt(sum(v ** 2 for v in pw.values())); l1_frac = math.sqrt(sum(pw[(1, m)] ** 2 for m in (-1, 0, 1))) / tot_pw if tot_pw else 0
                # J11 total power check (recon): integral of J11^2 vs sum of projections
                full = float(np.sum((J11 ** 2 * W[None, :]).sum(1) * self.wr)); recon = sum(v ** 2 for v in pw.values())
                # phi02: l = 2 part of the Omega^2 source and of the operator change (psi-independent; take psi = 0 grid)
                TH0, PH0, W0, J11_0, J20_0, sJ02_0, sg_0 = vals[0.0]
                Y20_0 = real_ylm(2, 0, TH0, PH0)
                s20 = (sJ02_0 * Y20_0[None, :] * W0[None, :]).sum(1); D20 = (sg_0 * Y20_0[None, :] * W0[None, :]).sum(1)
                # (D20 phi0')' by spline in r, separately inside and outside the star
                g_ = D20 * self.bg["phi01"]; dg = np.zeros(self.n); o_ = np.argsort(self.r)
                for mask in (self.r[o_] < self.st.R, self.r[o_] >= self.st.R):
                    ii = o_[mask]; dg[ii] = CubicSpline(self.r[ii], g_[ii])(self.r[ii], 1)
                phi2, wsp2 = self.green(2, -4 * PI * x * s20 - dg); wsps.append(wsp2)
                e02 = {}
                for psi in (0.0, PI / 2):
                    TH_, PH_, W_, _, J20p, _, _ = vals[psi]; Y = real_ylm(2, 0, TH_, PH_)
                    J20l = (J20p * Y[None, :] * W_[None, :]).sum(1)
                    e02[psi] = float(np.sum(vol * phi2 * J20l * self.wr))
                J11_psi0 = float(np.max(np.abs(vals[0.0][3])))
                sc[(prof, av)] = dict(e11=e11, l1_frac=l1_frac, recon=recon / full if full else 1.0, e02_0=e02[0.0], e02_90=e02[PI / 2], wronskian_spread=max(wsps), J11_psi0_max=J11_psi0)
        I = self.st.I; rows = {}
        for param, prof in [(pa, pr) for pa in ("coord", "v3") for pr in ("coupled", "phi0")]:
            for av in a_var:
                L0 = out[(param, 0.0, prof, av, 1.0)]; L9 = out[(param, PI / 2, prof, av, 1.0)]; L0n = out[(param, 0.0, prof, av, 0.0)]; L9n = out[(param, PI / 2, prof, av, 0.0)]
                s = sc[(prof, av)]
                k = lambda a0, a9: 4 * (a0 - a9) / I
                rows[param + "/" + prof + "/" + av] = dict(
                    tal=k(L0[0], L9[0]), ae=k(L0[1], L9[1]), tal_l2off=k(L0n[0], L9n[0]), ae_l2off=k(L0n[1], L9n[1]),
                    phi02=k(s["e02_0"], s["e02_90"]), phi11=k(0.0, s["e11"]),
                    phi11_l1_fraction=s["l1_frac"], phi11_projection_recon=s["recon"], wronskian_spread=s["wronskian_spread"], J11_at_psi0_max=s["J11_psi0_max"])
                rr = rows[param + "/" + prof + "/" + av]; rr["total"] = rr["tal"] + rr["ae"] + rr["phi02"] + rr["phi11"]
        # v3-style decomposition (same definitions as route2_full/r2run.py run_case), evaluated with these independent fields
        dec = {}
        for param in ("coord", "v3"):
            for av in ("self", "static", "zamo"):
                c_ = rows[param + "/coupled/" + av]; z_ = rows[param + "/phi0/" + av]
                a_kin = z_["tal_l2off"]; T_tal = c_["tal_l2off"]; H_tal = c_["tal"] + c_["phi02"]; T_ae = c_["ae_l2off"]; H_ae = c_["ae"]; p11 = c_["phi11"]
                b = (H_tal - T_tal) + (H_ae - T_ae); tot = H_tal + H_ae + p11
                dec[param + "/" + av] = dict(a=a_kin, b=b, b_tal=H_tal - T_tal, b_ae=H_ae - T_ae, c=tot - a_kin - b, c_profile=T_tal - a_kin, c_aether=T_ae, c_phi11=p11, total=tot)
            dec[param + "/aether_only_total"] = rows[param + "/phi0/self_phi0off"]["ae"]
        res.update(eos=self.eos, M=self.M, bench=self.bench, C=self.st.C, R_km=self.st.R, Ibar=self.st.Ibar, Qbar=self.st.Qbar, I=I,
                   grid=dict(nr=self.n, nth=self.nth, nph=self.nph, rout_R=self.rout), rows=rows, decomposition=dec,
                   a_centre=float(rot_c["a"][np.argmin(self.r)]), a_surface=float(np.interp(self.st.R, np.sort(self.r), rot_c["a"][np.argsort(self.r)])),
                   om_surface=float(self.st.omega(self.st.R)[0]),
                   F_centre=float(dip_c["F"][np.argmin(self.r)]), F_centre_phi0=float(dip_0["F"][np.argmin(self.r)]),
                   bvp=dict(dip_c=dip_c["bvp_rms"], dip_0=dip_0["bvp_rms"], rot_c=rot_c["bvp_rms"], rot_0=rot_0["bvp_rms"]))
        return res

def real_ylm(l, m, th, ph):
    if m == 0: return np.real(sph_harm_y(l, 0, th, ph))
    if m > 0: return math.sqrt(2) * (-1) ** m * np.real(sph_harm_y(l, m, th, ph))
    return math.sqrt(2) * (-1) ** m * np.imag(sph_harm_y(l, -m, th, ph))

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--eos", default="SLy"); ap.add_argument("--M", type=float, default=1.4); ap.add_argument("--bench", default="new")
    ap.add_argument("--nth", type=int, default=16); ap.add_argument("--nph", type=int, default=8); ap.add_argument("--rout", type=float, default=200.0, help="outer radius in units of R")
    ap.add_argument("--npan", type=int, default=8); ap.add_argument("--nout", type=int, default=30); ap.add_argument("--tag", default=""); ap.add_argument("--check", action="store_true"); ap.add_argument("--make-check-ref", action="store_true")
    a = ap.parse_args()
    if "--make-check-ref" in sys.argv:
        m = Model("SLy", 1.4, "new", nth=8, nph=8, rout=100.0, npan=6, nout=12); r = m.run()
        json.dump(dict(total=r["decomposition"]["coord/self"]["total"], note="regression reference of the coarse check grid (nth 8, nph 8, rout 100 R, npan 6, nout 12); produced by --make-check-ref"), open(os.path.join(RES, "ind_route2_check_ref.json"), "w"), indent=1)
        print("check reference written"); sys.exit(0)
    if a.check:
        ref = json.load(open(os.path.join(RES, "ind_route2_check_ref.json")))
        m = Model("SLy", 1.4, "new", nth=8, nph=8, rout=100.0, npan=6, nout=12); r = m.run()
        v = r["decomposition"]["coord/self"]["total"]; ok = abs(v / ref["total"] - 1) < 1e-6
        print("ind_route2 check", "PASS" if ok else "FAIL", v, ref["total"]); sys.exit(0 if ok else 1)
    t0 = time.time(); m = Model(a.eos, a.M, a.bench, nth=a.nth, nph=a.nph, rout=a.rout, npan=a.npan, nout=a.nout); r = m.run(); r["runtime_s"] = time.time() - t0
    fn = os.path.join(RES, "ind_route2_%s_%.2f_%s%s.json" % (a.eos, a.M, a.bench, ("_" + a.tag) if a.tag else ""))
    json.dump(r, open(fn, "w"), indent=1)
    cs = r["rows"]["coord/coupled/self"]; dv = r["decomposition"]
    print("%s %.2f %s C %.4f Ibar %.4f | coord: tal %.4e ae %.4e phi02 %.4e phi11 %.4e TOTAL %.5e | v3-param TOTAL %.5e a %.4e b %.4e c %.4e | ae-only %.3e | %.0fs" % (a.eos, a.M, a.bench, r["C"], r["Ibar"], cs["tal"], cs["ae"], cs["phi02"], cs["phi11"], cs["total"], dv["v3/self"]["total"], dv["v3/self"]["a"], dv["v3/self"]["b"], dv["v3/self"]["c"], dv["v3/aether_only_total"], r["runtime_s"]))
if __name__ == "__main__":
    main()
