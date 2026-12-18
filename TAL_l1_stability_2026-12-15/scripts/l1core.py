#!/usr/bin/env python3
"""l1core.py - linear l = 1 dynamics of the aether tilt in the TAL U2-Y neutron star (frozen GR background, linear order in c_i and x).
Potential energy: the scan's static quadratic form E2 = (1/2) y.H.y (v3 stab.assemble, imported read-only, identical to what the scan's
Morse index uses).  Kinetic energy: T = (1/2) ydot.M.ydot with T = (c14/12) int vol e^{-nu} (f_t^2 + 2 g_t^2) dr, derived independently
in derive_l1_dynamics.py (D1).  Matter, metric and scalar responses enter at second order in the small couplings (derive_l1_dynamics.py
D3, D4 and coupled_matter.py) and are not part of this operator.
Outer boundary conditions at r_out: 'dirichlet' (the scan's choice), 'neumann' (natural, free end), 'robin' (flux = -(A/r) y),
'sommerfeld' (flux = -Z ydot - (A/r) y, Z = sqrt(A m) per component: first-order outgoing condition) and 'sponge' (Dirichlet plus an
absorbing layer, damping 2 gamma(r) M for r > r_out / 30).
Units: geometric (G = c = 1), lengths and times in km; growth rates are converted to 1/s with c = 299792.458 km/s.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math, os, sys
sys.dont_write_bytecode = True
import numpy as np, scipy.linalg as sla, scipy.sparse as sps, scipy.sparse.linalg as spla
V3 = os.environ.get("TAL_V3_DIR", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "inputs", "v3"))
for p in (V3, os.path.join(V3, "gaps_2026-12-14")):
    if p not in sys.path: sys.path.insert(0, p)
import sigma_prime as SPm, sp_core as S, stab
SCALE = S.SCALE
C_KM = 299792.458
_CACHE = {}

def sym():
    if "L" not in _CACHE: _CACHE["L"] = SPm.sym()["L"]
    return _CACHE["L"]

def star(eos, M):
    k = (eos, float(M))
    if k not in _CACHE: _CACHE[k] = S.StarEOS(SPm.make_eos(eos), M, SPm.ALPHA_Y, name=eos)
    return _CACHE[k]

def cpl_from(c1, c14, c2, c13=0.0):
    return dict(c1=c1, c2=c2, c3=c13 - c1, c4=c14 - c1)

def mass_matrix(st, t, c14):
    """consistent linear-element mass matrix in t = ln r, 2-point Gauss (the same quadrature as stab.assemble); scaled like H
    (couplings divided by SCALE).  m_ff = (c14/6) e^{(lam-nu)/2} r^2, m_gg = (c14/3) e^{(lam-nu)/2} r^2 per unit r."""
    n = 2 * t.size; rows, cols, vals = [], [], []
    dt = np.diff(t); idx = np.arange(t.size - 1)
    for s in (0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3)):
        r = np.exp(t[:-1] + s * dt); fl = st.fields(r); nu, lam = fl[0], fl[2]
        base = (c14 / SCALE) * np.exp(0.5 * (lam - nu)) * r * r * (0.5 * dt * r)
        Nf = (1 - s, s)
        for a in range(2):
            for b in range(2):
                for comp, fac in ((0, 1.0 / 6.0), (1, 1.0 / 3.0)):
                    rows.append(2 * (idx + a) + comp); cols.append(2 * (idx + b) + comp); vals.append(fac * base * Nf[a] * Nf[b])
    return sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).toarray()

def kinetic_density(st, r, c14):
    fl = st.fields(np.atleast_1d(r)); nu, lam = fl[0], fl[2]; base = (c14 / SCALE) * np.exp(0.5 * (lam - nu)) * r * r
    return np.array([base / 6.0, base / 3.0])

class System:
    """assembled l = 1 system  M y'' + C y' + H y = 0  for one star, coupling point, grid and outer boundary condition."""
    def __init__(self, eos, M, cpl, kT=1.0, N=1200, rout_fac=1e5, bc="dirichlet", frac_in=0.6, sponge_start=1.0 / 30, sponge_gamma=None):
        self.st = st = star(eos, M); self.eos, self.M = eos, M; self.cpl = cpl; self.kT = kT; self.N = N; self.rout_fac = rout_fac; self.bc = bc
        L = sym(); H, t = stab.assemble(st, L, cpl, kT, N, rout_fac, frac_in); self.t = t; self.r = np.exp(t)
        c14 = cpl["c1"] + cpl["c4"]; Mm = mass_matrix(st, t, c14); C = np.zeros_like(H)
        rout = self.r[-1]; A, B, _ = stab.coefs(st, L, cpl, kT, np.array([rout])); A = np.diag(A[:, :, 0]); m = kinetic_density(st, rout, c14)[:, 0]
        self.A_out, self.m_out = A, m; self.v_out = np.sqrt(A / m)          # far-field wave speeds of the f and g components (units of c)
        nb = H.shape[0] - 2
        if bc in ("robin", "sommerfeld"):
            H[nb:, nb:] += np.diag(A / rout)
        if bc == "sommerfeld":
            C[nb:, nb:] += np.diag(np.sqrt(A * m))
        if bc == "sponge":
            rs = sponge_start * rout; g0 = sponge_gamma if sponge_gamma is not None else 3.0 * float(np.max(self.v_out)) / rout
            node_g = np.where(self.r > rs, g0 * ((self.r - rs) / (rout - rs)) ** 2, 0.0)
            gam = np.repeat(node_g, 2); C = 2.0 * np.sqrt(gam)[:, None] * Mm * np.sqrt(gam)[None, :]
            self.sponge_gamma0 = g0
        keep = slice(0, nb) if bc in ("dirichlet", "sponge") else slice(0, H.shape[0])
        self.H, self.Mm, self.C = H[keep, keep], Mm[keep, keep], C[keep, keep]
        d = 1.0 / np.sqrt(np.diag(self.Mm)); self.d = d
        self.Hs = self.H * d[:, None] * d[None, :]; self.Ms = self.Mm * d[:, None] * d[None, :]; self.Cs = self.C * d[:, None] * d[None, :]
        self.Hs = 0.5 * (self.Hs + self.Hs.T); self.Ms = 0.5 * (self.Ms + self.Ms.T)
        self.damped = bool(np.any(self.Cs))

    # ------------------------------------------------------------------ static and modal analysis
    # Note: dense eigensolvers (eigh on the M-scaled pencil, QZ) are NOT used for the growth rates: H spans ~1e18 in scale across the
    # graded ln r grid, and an orthogonal-transformation solver then has absolute errors ~1e-3 km^-2 in omega^2, the size of the growth
    # rates themselves (measured in work/t1.py: spurious degenerate +-5.5e-4).  Counting and bisection use the block-tridiagonal LDL^T
    # Sturm count below, whose rounding is local to each 2x2 block row.
    def morse(self):
        """Morse index of H exactly as the scan computes it (inertia of the Jacobi-scaled dense H, stab.inertia)."""
        dh = np.sqrt(np.abs(np.diag(self.H))); ev = sla.eigvalsh(self.H / dh[:, None] / dh[None, :])
        return int(np.sum(ev < -1e-9)), float(ev[0])

    def sturm(self, s2):
        """number of generalised eigenvalues omega^2 < s2 of H v = omega^2 M v, from the inertia of H - s2 M (Sylvester's law)
        by block LDL^T on the 2x2 block-tridiagonal structure (no pivoting; the pivots are the discrete Jacobi fields)."""
        K = self.H - s2 * self.Mm; n = K.shape[0] // 2; neg = 0; Dprev = None
        for k in range(n):
            i = 2 * k; Dk = K[i:i + 2, i:i + 2].copy()
            if k > 0:
                Bk = K[i:i + 2, i - 2:i]; Dk -= Bk @ np.linalg.solve(Dprev, Bk.T)
            Dk = 0.5 * (Dk + Dk.T); e = np.linalg.eigvalsh(Dk); neg += int(np.sum(e < 0)); Dprev = Dk
        return neg

    def lowest_omega2(self, nmodes=None, rel=1e-10):
        """the negative generalised eigenvalues (all of them, by Sturm bisection), or the lowest one if none is negative."""
        n0 = self.sturm(0.0); nm = n0 if nmodes is None else nmodes
        if nm == 0: nm = 1
        lo = -1.0
        while self.sturm(lo) > 0: lo *= 4.0
        out = []
        for j in range(nm):                                   # j-th eigenvalue: smallest s with sturm(s) > j
            a, b = lo, 0.0 if j < n0 else 1.0
            while self.sturm(b) <= j: b = b * 4 if b > 0 else 1.0
            while b - a > rel * max(abs(a), abs(b), 1e-30):
                c = 0.5 * (a + b)
                if self.sturm(c) > j: b = c
                else: a = c
            out.append(0.5 * (a + b))
        return n0, out

    def eigvec(self, s2, iters=8):
        """eigenvector for the generalised eigenvalue s2 by inverse iteration (sparse LU of H - s2' M, s2' just below s2)."""
        sh = s2 - 1e-6 * max(abs(s2), 1e-12)
        lu = spla.splu(sps.csc_matrix(self.H - sh * self.Mm)); n = self.H.shape[0]
        x = np.ones(n) / math.sqrt(n)
        for _ in range(iters):
            x = lu.solve(self.Mm @ x); x /= math.sqrt(x @ (self.Mm @ x))
        rq = (x @ (self.H @ x)) / (x @ (self.Mm @ x))
        res = np.linalg.norm(self.H @ x - rq * (self.Mm @ x)) / np.linalg.norm(self.H @ x)
        return x, float(rq), float(res)

    def sturm_matrix(self, K):
        """number of negative eigenvalues of a symmetric 2x2-block-tridiagonal matrix K (block LDL^T, as in sturm)."""
        n = K.shape[0] // 2; neg = 0; Dprev = None
        for k in range(n):
            i = 2 * k; Dk = K[i:i + 2, i:i + 2].copy()
            if k > 0:
                Bk = K[i:i + 2, i - 2:i]; Dk -= Bk @ np.linalg.solve(Dprev, Bk.T)
            Dk = 0.5 * (Dk + Dk.T); neg += int(np.sum(np.linalg.eigvalsh(Dk) < 0)); Dprev = Dk
        return neg

    def damped_rates(self, rel=1e-11):
        """real growth rates s > 0 of (s^2 M + s C + H) v = 0 with the damping C >= 0 of the Sommerfeld / sponge conditions.
        For real s, Q(s) = H + s C + s^2 M is symmetric and increasing in s, so the number of negative eigenvalues of Q(s) counts the
        real eigenvalues above s; bisection on that count (block LDL^T Sturm, no Arnoldi).  A real growing root obeys
        s^2 m + s c + h = 0 with m > 0, c >= 0, so it cannot exceed the undamped rate."""
        Q = lambda s: self.H + s * self.C + s * s * self.Mm
        n0 = self.sturm_matrix(self.H); out = []
        hi = 1.0
        while self.sturm_matrix(Q(hi)) > 0: hi *= 2.0
        for j in range(n0):                       # j-th largest real root: largest s with count(s) > j
            a_, b_ = 0.0, hi
            while b_ - a_ > rel * b_:
                c_ = 0.5 * (a_ + b_)
                if self.sturm_matrix(Q(c_)) > j: a_ = c_
                else: b_ = c_
            out.append(0.5 * (a_ + b_))
        return out

    def mode_profile(self, V):
        """physical f, g profiles of the eigenvector V (unscaled dofs) and the fraction of its kinetic norm inside r <= R and r <= 2 R."""
        y = V; n = y.size // 2; f, g = y[0::2], y[1::2]; r = self.r[:n]
        Mv = self.Mm @ y; dens = y * Mv; dn = dens[0::2] + dens[1::2]; tot = dn.sum()
        return dict(r=r, f=f, g=g, frac_in_R=float(dn[r <= self.st.R].sum() / tot), frac_in_2R=float(dn[r <= 2 * self.st.R].sum() / tot),
                    frac_beyond_100R=float(dn[r > 100 * self.st.R].sum() / tot))

    # ------------------------------------------------------------------ time domain
    def evolve(self, z0, v0, dt, nsteps, every=10):
        """Newmark average-acceleration (trapezoidal) integration of Ms z'' + Cs z' + Hs z = 0 (implicit, no numerical damping,
        second order).  Returns times, log of the norm sqrt(z.Ms.z), and the change of the energy 1/2 v.Ms.v + 1/2 z.Hs.z relative to the
        energy scale (1/2 v.Ms.v + |1/2 z.Hs.z| + |E0|), at every 'every' steps (undamped systems: rounding level only)."""
        Ms, Cs, Hs = sps.csc_matrix(self.Ms), sps.csc_matrix(self.Cs), sps.csc_matrix(self.Hs)
        Keff = (Hs + (2.0 / dt) * Cs + (4.0 / dt ** 2) * Ms).tocsc(); lu = spla.splu(Keff)
        z = z0.copy(); v = v0.copy(); a = spla.spsolve(Ms, -(Cs @ v) - (Hs @ z))
        E0 = 0.5 * v @ (Ms @ v) + 0.5 * z @ (Hs @ z)
        T, Nrm, En = [0.0], [math.sqrt(z @ (Ms @ z))], [0.0]
        logscale = 0.0
        for i in range(1, nsteps + 1):
            rhs = Ms @ ((4.0 / dt ** 2) * z + (4.0 / dt) * v + a) + Cs @ ((2.0 / dt) * z + v)
            zn = lu.solve(rhs); an = (4.0 / dt ** 2) * (zn - z) - (4.0 / dt) * v - a; vn = v + 0.5 * dt * (a + an)
            z, v, a = zn, vn, an
            nz = math.sqrt(z @ (Ms @ z))
            if nz > 1e100:                       # rescale to avoid overflow; the log of the norm is tracked exactly
                z /= nz; v /= nz; a /= nz; logscale += math.log(nz); nz = 1.0
            if i % every == 0:
                T.append(i * dt); Nrm.append(math.log(nz) + logscale)
                ek = 0.5 * v @ (Ms @ v); ep = 0.5 * z @ (Hs @ z); sc = math.exp(2 * logscale)
                En.append(((ek + ep) * sc - E0) / ((ek + abs(ep)) * sc + abs(E0)))   # energy change relative to the energy scale
        return np.array(T), np.array(Nrm), np.array(En)

def newmark_correct(s_num, dt):
    """exact inverse of the trapezoidal amplification for a real growing mode: per-step factor (1 + s dt/2)/(1 - s dt/2)."""
    return (2.0 / dt) * math.tanh(0.5 * s_num * dt)

def fit_rate(T, logN, frac=0.3):
    """least-squares slope of log||z|| over the last 'frac' of the run, and the slope over the preceding window (constancy test)."""
    n = len(T); i0 = int(n * (1 - frac)); i1 = int(n * (1 - 2 * frac))
    s1 = np.polyfit(T[i0:], logN[i0:], 1)[0]; s0 = np.polyfit(T[i1:i0], logN[i1:i0], 1)[0]
    return float(s1), float(s0)

def initial_data(sysm, seed=1):
    """deterministic smooth random initial displacement concentrated inside 3 R (zero velocity), in scaled variables."""
    rng = np.random.default_rng(seed); n = sysm.Hs.shape[0] // 2; r = sysm.r[:n]; R = sysm.st.R
    y = np.zeros(2 * n)
    for k in range(1, 7):
        a, b = rng.normal(size=2); w = np.exp(-(r / (3 * R)) ** 2)
        y[0::2] += a * w * np.cos(k * np.pi * np.minimum(r / (3 * R), 1)); y[1::2] += b * w * np.sin(k * np.pi * np.minimum(r / (3 * R), 1) + 0.3)
    z = y / sysm.d
    return z / math.sqrt(z @ (sysm.Ms @ z)), np.zeros_like(z)
