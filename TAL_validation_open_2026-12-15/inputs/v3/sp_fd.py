#!/usr/bin/env python3
"""sp_fd.py - independent cross-check of sigma and sigma' by finite differences in the boost: the exact (unexpanded)
aether Lagrangian with u^0 = sqrt(1 + w^2) is integrated over angle by Gauss-Legendre quadrature, the dipole profile
(f, g) is discretised by linear finite elements in ln r, the nonlinear stationarity equations are solved by Newton's
method at several finite boosts p, and Q2, Q4 are read off a polynomial fit of E(p) - E(0) in p^2.
This uses neither the sympy series, nor the Hamiltonian ODE, nor the 2n+1 theorem.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X); CC BY-NC 4.0 International.
"""
import math, time
import numpy as np
import scipy.sparse as spm
import scipy.sparse.linalg as spl
from sp_core import SCALE, PI

def exact_lagrangian():
    import sympy as sp
    r, th, ep = sp.symbols("r theta p", positive=True)
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4", real=True)
    nu = sp.Function("nu")(r); lam = sp.Function("lam")(r); f = sp.Function("f")(r); g = sp.Function("g")(r)
    X = [sp.Symbol("t"), r, th, sp.Symbol("ph")]
    Gm = sp.diag(-sp.exp(nu), sp.exp(lam), r ** 2, r ** 2 * sp.sin(th) ** 2); Gi = Gm.inv()
    def d(e, a):
        return 0 if a in (0, 3) else sp.diff(e, X[a])
    Gam = [[[sp.simplify(sum(Gi[m, k] * (d(Gm[k, a], b) + d(Gm[k, b], a) - d(Gm[a, b], k)) for k in range(4)) / 2)
             for b in range(4)] for a in range(4)] for m in range(4)]
    wr = ep * f * sp.cos(th); wt = -ep * g * sp.sin(th)
    U = [sp.exp(-nu / 2) * sp.sqrt(1 + wr ** 2 + wt ** 2), sp.exp(-lam / 2) * wr, wt / r, 0]
    D = [[d(U[m], a) + sum(Gam[m][a][b] * U[b] for b in range(4)) for m in range(4)] for a in range(4)]
    T1 = sum(Gi[a, a] * Gm[m, m] * D[a][m] ** 2 for a in range(4) for m in range(4))
    T2 = sum(D[a][a] for a in range(4)) ** 2
    T3 = sum(D[a][m] * D[m][a] for a in range(4) for m in range(4))
    T4 = sum(Gm[m, m] * (sum(U[a] * D[a][m] for a in range(4))) ** 2 for m in range(4))
    Lae = c1 * T1 + c2 * T2 + c3 * T3 - c4 * T4
    nu1, lam1, f0, g0, f1, g1, lamv, nuv = sp.symbols("nu1 lam1 f0 g0 f1 g1 lam nu", real=True)
    rep = {sp.Derivative(nu, r): nu1, sp.Derivative(lam, r): lam1, sp.Derivative(f, r): f1, sp.Derivative(g, r): g1}
    Lx = Lae.subs(rep).subs({f: f0, g: g0, lam: lamv, nu: nuv})
    return sp.lambdify([r, th, nuv, nu1, lamv, lam1, f0, g0, f1, g1, c1, c2, c3, c4, ep], Lx, "numpy")

class FD:
    def __init__(self, star, Lfun, cpl, kT, N=3000, r0=None, rout_fac=1e5, nx=24):
        self.star, self.L = star, Lfun
        self.c = [cpl["c1"] / SCALE, cpl["c2"] / SCALE, cpl["c3"] / SCALE, cpl["c4"] / SCALE]; self.kT = kT / SCALE
        r0 = r0 if r0 is not None else star.r_start
        tR = math.log(star.R); t0 = math.log(r0); t1 = math.log(rout_fac * star.R)
        n_in = int(N * (tR - t0) / (t1 - t0)) + 1
        self.t = np.unique(np.r_[np.linspace(t0, tR, n_in), np.linspace(tR, t1, N - n_in + 2)])
        self.N = self.t.size - 1
        tm = 0.5 * (self.t[1:] + self.t[:-1]); self.dt = np.diff(self.t); self.rm = np.exp(tm)
        fl = star.fields(self.rm)
        self.nu, self.nu1, self.lam, self.lam1, self.eps, self.p, self.phi = fl
        x, wq = np.polynomial.legendre.leggauss(nx); self.th = np.arccos(x); self.wq = wq
        self.vol = np.exp((self.nu + self.lam) / 2) * self.rm ** 2
        self.w = self.dt * self.rm          # dr = r dt
    def ell(self, fm, gm, f1, g1, p):
        """radial density (1/8) vol int L dx - TAL; arrays over elements (complex allowed)."""
        R = self.rm[:, None]; TH = self.th[None, :]
        a = lambda z: z[:, None]
        Lv = self.L(R, TH, a(self.nu), a(self.nu1), a(self.lam), a(self.lam1), a(fm), a(gm), a(f1), a(g1), *self.c, p)
        Lv = np.broadcast_to(Lv, (self.rm.size, self.th.size))
        L0 = self.L(R, TH, a(self.nu), a(self.nu1), a(self.lam), a(self.lam1), a(fm * 0 + 1), a(gm * 0 + 1), a(f1 * 0), a(g1 * 0), *self.c, 0.0)
        L0 = np.broadcast_to(L0, (self.rm.size, self.th.size))
        ang = ((Lv - L0) * self.wq[None, :]).sum(axis=1)
        tal = -self.kT * 2 * PI * self.vol * (self.eps + self.p) * self.phi * p * p * (2 * fm ** 2 / 3 + 4 * gm ** 2 / 3)
        return self.vol * ang / 8 + tal
    def local(self, y):
        f = np.r_[y[0::2], 1.0]; g = np.r_[y[1::2], 1.0]
        fm = 0.5 * (f[1:] + f[:-1]); gm = 0.5 * (g[1:] + g[:-1])
        f1 = np.diff(f) / (self.rm * self.dt); g1 = np.diff(g) / (self.rm * self.dt)
        return fm, gm, f1, g1
    def energy(self, y, p):
        fm, gm, f1, g1 = self.local(y)
        return float(np.sum(self.w * self.ell(fm, gm, f1, g1, p).real))
    def grad_local(self, q, p):
        h = 1e-20; out = []
        for k in range(4):
            qq = [z.astype(complex) for z in q]; qq[k] = qq[k] + 1j * h
            out.append(self.ell(*qq, p).imag / h)
        return np.array(out)
    def newton(self, p, y=None, tol=1e-13, maxit=30):
        N = self.N
        if y is None:
            y = np.ones(2 * N)
        a = 1.0 / (self.rm * self.dt)
        # T maps local dofs (f_i, g_i, f_i+1, g_i+1) -> (fm, gm, f1, g1)
        T = np.zeros((N, 4, 4)); T[:, 0, 0] = T[:, 0, 2] = 0.5; T[:, 1, 1] = T[:, 1, 3] = 0.5
        T[:, 2, 0] = -a; T[:, 2, 2] = a; T[:, 3, 1] = -a; T[:, 3, 3] = a
        idx = np.stack([2 * np.arange(N), 2 * np.arange(N) + 1, 2 * np.arange(N) + 2, 2 * np.arange(N) + 3], axis=1)
        for it in range(maxit):
            q = self.local(y); G = self.grad_local(q, p) * self.w            # (4, N)
            hs = 1e-5; H = np.zeros((N, 4, 4))
            for k in range(4):
                qp = list(q); qm = list(q); qp[k] = qp[k] + hs; qm[k] = qm[k] - hs
                H[:, :, k] = ((self.grad_local(qp, p) - self.grad_local(qm, p)) * self.w / (2 * hs)).T
            gd = np.einsum("nji,jn->ni", T, G)                                 # T^T G
            Hd = np.einsum("nji,njk,nkl->nil", T, H, T)
            mask = idx < 2 * N
            res = np.zeros(2 * N); np.add.at(res, idx[mask], gd[mask])
            rows = np.repeat(idx[:, :, None], 4, axis=2); cols = np.repeat(idx[:, None, :], 4, axis=1)
            mk = (rows < 2 * N) & (cols < 2 * N)
            J = spm.csr_matrix((Hd[mk], (rows[mk], cols[mk])), shape=(2 * N, 2 * N))
            dy = spl.spsolve(J.tocsc(), -res); y = y + dy
            if np.max(np.abs(dy)) < tol:
                break
        return y, it
    def fit(self, ps=(0.05, 0.1, 0.15, 0.2, 0.25, 0.3), deg=4):
        E = []; y = None
        for p in ps:
            y, it = self.newton(p, y)
            E.append(self.energy(y, p))
        P2 = np.array(ps) ** 2; E = np.array(E)
        Vm = np.vstack([P2 ** (k + 1) for k in range(deg)]).T
        coef = np.linalg.lstsq(Vm, E, rcond=None)[0]
        M = self.star.M
        Q2, Q4 = coef[0] * SCALE, coef[1] * SCALE
        return dict(Q2=Q2, Q4=Q4, sigma=-2 * Q2 / M, sigma_prime=2 * Q2 / M + 8 * Q4 / M, E=E.tolist(), ps=list(ps), coef=coef.tolist())
