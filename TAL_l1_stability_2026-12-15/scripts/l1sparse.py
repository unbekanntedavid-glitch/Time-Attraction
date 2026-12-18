#!/usr/bin/env python3
"""l1sparse.py - sparse (banded) version of the l1core frozen-metric operator, for N = 9600 and 19200 (written for this study).
Same Galerkin assembly as v3 stab.assemble (linear elements in t = ln r, 2-point Gauss, identical coefficients stab.coefs) and the same
consistent mass matrix as l1core.mass_matrix, stored as scipy.sparse CSR (block-tridiagonal, bandwidth 3 blocks of 2x2), Dirichlet at
r_out.  Sturm count by the same block LDL^T recursion on the extracted 2x2 blocks; eigenvector by sparse LU inverse iteration.
check: python3 l1sparse.py --check compares H, M, Sturm counts and omega^2 with the dense l1core.System at N = 1200.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math, os, sys
sys.dont_write_bytecode = True
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spla
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import l1core as C, stab
SCALE = C.SCALE

def grid(st, N, rout_fac, frac_in=0.6):
    t0, tR, t1 = math.log(st.r_start), math.log(st.R), math.log(rout_fac * st.R); nin = int(N * frac_in)
    return np.unique(np.r_[np.linspace(t0, tR, nin), np.linspace(tR, t1, N - nin + 1)])

def assemble_sparse(st, L, cpl, kT, t):
    Ne = t.size - 1; nd = 2 * (Ne + 1); rows, cols, vals = [], [], []
    loc = np.arange(4); I, J = np.meshgrid(loc, loc, indexing="ij")
    base = 2 * np.arange(Ne)
    for s in (0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3)):
        tm = t[:-1] + s * np.diff(t); r = np.exp(tm); dt = np.diff(t)
        A, B, Cc = stab.coefs(st, L, cpl, kT, r)
        K = np.zeros((Ne, 4, 4))
        K[:, 0:2, 0:2] = np.moveaxis(Cc, 2, 0); K[:, 2:4, 2:4] = np.moveaxis(A, 2, 0)
        K[:, 2:4, 0:2] = np.moveaxis(B, 2, 0); K[:, 0:2, 2:4] = np.transpose(np.moveaxis(B, 2, 0), (0, 2, 1))
        T = np.zeros((Ne, 4, 4)); a = 1.0 / (r * dt)
        T[:, 0, 0] = 1 - s; T[:, 0, 2] = s; T[:, 1, 1] = 1 - s; T[:, 1, 3] = s
        T[:, 2, 0] = -a; T[:, 2, 2] = a; T[:, 3, 1] = -a; T[:, 3, 3] = a
        He = np.einsum("nji,njk,nkl->nil", T, K, T) * (0.5 * dt * r)[:, None, None]
        rows.append((base[:, None, None] + I[None]).ravel()); cols.append((base[:, None, None] + J[None]).ravel()); vals.append(He.ravel())
    return sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nd, nd))

def mass_sparse(st, t, c14):
    n = 2 * t.size; rows, cols, vals = [], [], []
    dt = np.diff(t); idx = np.arange(t.size - 1)
    for s in (0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3)):
        r = np.exp(t[:-1] + s * dt); fl = st.fields(r); nu, lam = fl[0], fl[2]
        base = (c14 / SCALE) * np.exp(0.5 * (lam - nu)) * r * r * (0.5 * dt * r); Nf = (1 - s, s)
        for a in range(2):
            for b in range(2):
                for comp, fac in ((0, 1.0 / 6.0), (1, 1.0 / 3.0)):
                    rows.append(2 * (idx + a) + comp); cols.append(2 * (idx + b) + comp); vals.append(fac * base * Nf[a] * Nf[b])
    return sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))

class SparseSystem:
    def __init__(self, eos, M, cpl, kT=1.0, N=1200, rout_fac=1e5, frac_in=0.6, t=None):
        self.st = st = C.star(eos, M); self.cpl = cpl; self.N = N
        t = grid(st, N, rout_fac, frac_in) if t is None else t; self.t = t; self.r = np.exp(t)
        H = assemble_sparse(st, C.sym(), cpl, kT, t); Mm = mass_sparse(st, t, cpl["c1"] + cpl["c4"])
        nb = H.shape[0] - 2
        self.H = H[:nb, :nb].tocsr(); self.Mm = Mm[:nb, :nb].tocsr()
        n = nb // 2; i = 2 * np.arange(n)
        Hd = self.H.todense if False else None
        def blocks(A):
            A = A.tocsr(); D = np.zeros((n, 2, 2)); Bl = np.zeros((n, 2, 2))
            for a in range(2):
                for b in range(2):
                    D[:, a, b] = np.asarray(A[i + a, i + b]).ravel()
                    Bl[1:, a, b] = np.asarray(A[i[1:] + a, i[1:] - 2 + b]).ravel()
            return D, Bl
        self.HD, self.HB = blocks(self.H); self.MD, self.MB = blocks(self.Mm)

    def sturm(self, s2):
        D = self.HD - s2 * self.MD; B = self.HB - s2 * self.MB; neg = 0; Dp = None
        for k in range(D.shape[0]):
            Dk = D[k].copy()
            if k > 0:
                Bk = B[k]; Dk -= Bk @ np.linalg.solve(Dp, Bk.T)
            Dk = 0.5 * (Dk + Dk.T)
            a, b, c = Dk[0, 0], Dk[0, 1], Dk[1, 1]; tr = a + c; det = a * c - b * b
            neg += (2 if (det > 0 and tr < 0) else (1 if det < 0 else 0)); Dp = Dk
        return neg

    def lowest_omega2(self, nmodes=None, rel=1e-11):
        n0 = self.sturm(0.0); nm = n0 if nmodes is None else nmodes
        if nm == 0: nm = 1
        lo = -1.0
        while self.sturm(lo) > 0: lo *= 4.0
        out = []
        for j in range(nm):
            a, b = lo, 0.0 if j < n0 else 1.0
            while self.sturm(b) <= j: b = b * 4 if b > 0 else 1.0
            # bisection to 1e-6 relative, then shift-invert refinement (Rayleigh quotient) to rel
            while b - a > 1e-6 * max(abs(a), abs(b), 1e-30):
                c = 0.5 * (a + b)
                if self.sturm(c) > j: b = c
                else: a = c
            x, rq, res = self.eigvec(0.5 * (a + b))
            out.append(rq if a - 1e-6 * abs(a) <= rq <= b + 1e-6 * abs(b) else 0.5 * (a + b))
        return n0, out

    def eigvec(self, s2, iters=10):
        sh = s2 - 1e-7 * max(abs(s2), 1e-12)
        lu = spla.splu(sps.csc_matrix(self.H - sh * self.Mm)); n = self.H.shape[0]
        x = np.ones(n) / math.sqrt(n)
        for _ in range(iters):
            x = lu.solve(self.Mm @ x); x /= math.sqrt(x @ (self.Mm @ x))
        rq = (x @ (self.H @ x)) / (x @ (self.Mm @ x))
        res = np.linalg.norm(self.H @ x - rq * (self.Mm @ x)) / np.linalg.norm(self.H @ x)
        return x, float(rq), float(res)

if __name__ == "__main__":
    if "--check" in sys.argv:
        ok = True
        for p in (("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), ("SLy", 1.4, 1e-5, 1e-8, 1.228741e-7)):
            cpl = C.cpl_from(*p[2:]); d = C.System(p[0], p[1], cpl); s = SparseSystem(p[0], p[1], cpl)
            dH = float(abs(s.H.toarray() - d.H).max() / abs(d.H).max()); dM = float(abs(s.Mm.toarray() - d.Mm).max() / abs(d.Mm).max())
            nd, od = d.lowest_omega2(rel=1e-11); ns, os_ = s.lowest_omega2()
            rel = max(abs(a - b) / abs(a) for a, b in zip(od, os_))
            print(p, "dH", dH, "dM", dM, "sturm", nd, ns, "omega2 rel diff", rel); ok &= dH < 1e-12 and dM < 1e-12 and nd == ns and rel < 1e-8
        print("l1sparse check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
