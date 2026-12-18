#!/usr/bin/env python3
"""l1metric.py - metric-coupled l = 1 polar system (written for this study).
Reads results/l1_metric_derivation.json (derive_l1_metric.py parts A and B) and builds, in the Laplace domain (all fields ~ e^{s t}):
  GR + fluid operator   E_X[y](s)  for X in (H0, H1, H2, K, h0, h1),  y = (H0, H1, H2, W, Vh)  in the gauge K = h0 = h1 = 0, V = Vh / r
  aether source         S_X[x](s) = 16 pi EL_X(L11)          (linearised aether stress incl. the unit-norm multiplier, and TAL)
  back-reaction         F[y](s)   = EL_(f,g)(L11)            (force of the metric and fluid response on the aether)
Linearised field equations  E_X[y] = S_X[x]  (six equations for five functions; overdetermined, solved by least squares; the residual is
the constraint violation).  First-order shift of the eigenvalue:  delta(s^2) = <x, F[y_x]> / <x, M x>,  M = kinetic metric of l1core.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spla
import sympy as sp
from sympy import *  # for eval of srepr
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, HERE)
DER = os.path.join(TOP, "results", "l1_metric_derivation.json")
t, r = sp.symbols("t r", real=True); s = sp.Symbol("s")
FN = ["H0", "H1", "H2", "K", "h0", "h1", "W", "V", "f", "g"]
BG = ["nu", "lam", "eps", "p", "phis", "cs2"]
CPL = sp.symbols("c1 c2 c3 c4 kT", real=True)
YF = ["H0", "H1", "H2", "W", "Vh"]; XF = ["f", "g"]; EQ = ["H0", "H1", "H2", "K", "h0", "h1"]
MAXD = 3

def _load():
    D = json.load(open(DER)); A = D["A"]["E_X"]; B = D["B"]
    EX = {k: eval(v) for k, v in A.items()}
    L11 = eval(B["L11_ae"]) + eval(B["L11_tal"])
    return EX, L11

def _funcs():
    F = {n: sp.Function(n)(t, r) for n in FN}
    Fr = {n: sp.Function(n + "_r")(r) for n in FN + ["Vh"]}
    return F, Fr

def _laplace(e, F, Fr):
    """F(t,r) -> Fr(r) e^{s t}, gauge K = h0 = h1 = 0, V = Vh / r"""
    rep = {}
    for n in FN:
        if n in ("K", "h0", "h1"): rep[F[n]] = 0
        elif n == "V": rep[F[n]] = Fr["Vh"] / r * sp.exp(s * t)
        else: rep[F[n]] = Fr[n] * sp.exp(s * t)
    e = e.subs(rep).doit()
    return sp.expand(sp.simplify(e * sp.exp(-s * t))) if e != 0 else sp.Integer(0)

def _symbolise(e, Fr):
    """replace derivatives of unknown radial functions and background functions by symbols; returns expr, map"""
    bgf = {n: sp.Function(n)(r) for n in BG}
    rep = {}
    for n, fn in list(Fr.items()):
        for k in range(MAXD + 2, 0, -1): rep[sp.Derivative(fn, (r, k))] = sp.Symbol(f"{n}_d{k}")
        rep[fn] = sp.Symbol(f"{n}_d0")
    for n, fn in bgf.items():
        for k in range(MAXD + 2, 0, -1): rep[sp.Derivative(fn, (r, k))] = sp.Symbol(f"{n}{k}")
        rep[fn] = sp.Symbol(f"{n}0")
    ks = sorted(rep.keys(), key=lambda q: -sp.count_ops(q))
    out = e
    for k in ks: out = out.subs(k, rep[k])
    return out

def build_symbolic(verbose=True):
    t0 = time.time(); EX, L11 = _load(); F, Fr = _funcs()
    EL = {}
    for n in FN:
        if n in ("K", "h0", "h1"):
            pass
    # Euler-Lagrange of L11 for metric, fluid and aether functions (before gauge fixing)
    from sympy.calculus.euler import euler_equations
    eqs = euler_equations(L11, [F[n] for n in FN], [t, r])
    for n, eq in zip(FN, eqs): EL[n] = eq.lhs
    ops = {}
    for X in EQ:
        ops["E_" + X] = _symbolise(_laplace(EX[X], F, Fr), Fr)
        ops["S_" + X] = _symbolise(_laplace(16 * sp.pi * EL[X], F, Fr), Fr)
    for n in XF:
        ops["F_" + n] = _symbolise(_laplace(EL[n], F, Fr), Fr)
    # the fluid force from TAL (for the explicit fluid check)
    for n in ("W", "V"):
        ops["T_" + n] = _symbolise(_laplace(EL[n], F, Fr), Fr)
    if verbose: print("symbolic ops built", round(time.time() - t0, 1), "s", flush=True)
    return ops

def coeff_table(ops, funcs):
    """for each op: {(func, k): coefficient expr} (linear in the symbols func_dk)"""
    tab = {}
    for name, e in ops.items():
        e = sp.expand(e); d = {}
        for fnm in funcs:
            for k in range(MAXD + 3):
                sym = sp.Symbol(f"{fnm}_d{k}")
                c = e.coeff(sym)
                if c != 0: d[(fnm, k)] = sp.simplify(c)
        tab[name] = d
    return tab


# ============================================================================================ numerics
import l1core as C
SCALE = C.SCALE

def fd_mats(tg):
    """second-order first and second derivative matrices in t = ln r on a nonuniform grid (one-sided at the ends)"""
    n = tg.size; D1 = sps.lil_matrix((n, n)); D2 = sps.lil_matrix((n, n))
    for i in range(n):
        j = min(max(i, 1), n - 2); i0, i1, i2 = j - 1, j, j + 1
        x = tg[[i0, i1, i2]] - tg[i]
        V = np.vander(x, 3, increasing=True)          # rows [1, x, x^2]
        w = np.linalg.solve(V.T, np.eye(3))          # columns: weights for value, d1, d2*... (Lagrange)
        D1[i, [i0, i1, i2]] = w[:, 1]; D2[i, [i0, i1, i2]] = 2 * w[:, 2]
    return D1.tocsr(), D2.tocsr()

def rder(tg, rg):
    D1, D2 = fd_mats(tg); Ri = sps.diags(1.0 / rg); Ri2 = sps.diags(1.0 / rg ** 2)
    return [sps.identity(tg.size, format="csr"), (Ri @ D1).tocsr(), (Ri2 @ (D2 - D1)).tocsr()]

def background(st, rg, R):
    fl = st.fields(rg); nu0, nu1, lam0, lam1, eps0, p0, phi0 = fl
    dl = 1e-5
    up = st.fields(rg * (1 + dl)); dn = st.fields(rg * (1 - dl)); h = 2 * dl * rg
    nu2 = (up[1] - dn[1]) / h; lam2 = (up[3] - dn[3]) / h
    eps1 = (up[4] - dn[4]) / h
    inside = rg < R * (1 - 1e-9)
    eps1 = np.where(inside, eps1, 0.0)
    p1 = -(eps0 + p0) * nu1 / 2
    cs2 = np.where(inside & (np.abs(eps1) > 0), p1 / np.where(eps1 == 0, 1, eps1), 0.0)
    return dict(nu0=nu0, nu1=nu1, nu2=nu2, lam0=lam0, lam1=lam1, lam2=lam2, eps0=eps0, eps1=eps1, p0=p0, p1=p1, phis0=phi0, cs20=cs2)

class MetricSystem:
    def __init__(self, tab):
        self.tab = tab; self.fn = {}
        args0 = [sp.Symbol("r"), s] + [sp.Symbol(k) for k in ("nu0","nu1","nu2","lam0","lam1","lam2","eps0","eps1","p0","p1","phis0","cs20")] + list(CPL)
        self.argnames = [str(a) for a in args0]
        for nm, d in tab.items():
            self.fn[nm] = {key: sp.lambdify(args0, sp.sympify(c).subs(sp.Symbol("r", real=True), sp.Symbol("r")), "numpy") for key, c in d.items()}

    def coef(self, nm, key, rg, sv, bg, cpl, kT):
        f = self.fn[nm][key]
        v = f(rg, sv, bg["nu0"], bg["nu1"], bg["nu2"], bg["lam0"], bg["lam1"], bg["lam2"], bg["eps0"], bg["eps1"], bg["p0"], bg["p1"], bg["phis0"], bg["cs20"],
              cpl["c1"], cpl["c2"], cpl["c3"], cpl["c4"], kT)
        dt = complex if np.iscomplexobj(sv) or isinstance(sv, complex) else float
        return np.broadcast_to(np.asarray(v, dt), rg.shape).copy()


class Point:
    """one star + coupling point: frozen mode (l1core), grid, background, and the coupled response machinery"""
    def __init__(self, MS, eos, M, c1, c14, c2, N=1200, rout_fac=1e5, kT=1.0, mode=0):
        self.MS = MS; self.cpl = C.cpl_from(c1, c14, c2); self.kT = kT
        if N > int(os.environ.get("TAL_SPARSE_ABOVE", "4800")):
            import l1sparse; self.sysm = l1sparse.SparseSystem(eos, M, self.cpl, kT=kT, N=N, rout_fac=rout_fac)   # banded; dense l1core runs out of memory
        else:
            self.sysm = C.System(eos, M, self.cpl, kT=kT, N=N, rout_fac=rout_fac)
        n0, om = self.sysm.lowest_omega2(rel=1e-11); self.n0 = n0; self.om = om
        self.st = self.sysm.st; R = self.st.R; self.R = R
        self.rg = self.sysm.r; self.tg = self.sysm.t
        self.set_mode(mode)
        self.bg = background(self.st, self.rg, R)
        self.D = rder(self.tg, self.rg)
        self.ns = int(np.sum(self.rg < R * (1 - 1e-9)))          # fluid nodes strictly inside (eps + p > 0); W, Vh enter only with eps, p factors
        self.Ds = rder(self.tg[:self.ns], self.rg[:self.ns])
        self.nH = self.rg.size

    def set_mode(self, j):
        self.s2_0 = self.om[j]; x, rq, res = self.sysm.eigvec(self.s2_0); self.eig_res = res; n = self.rg.size
        xf = np.zeros(n); xg = np.zeros(n); xf[:x.size // 2] = x[0::2]; xg[:x.size // 2] = x[1::2]
        self.xf, self.xg = xf, xg

    def xnorm(self, xf=None, xg=None):
        xf = self.xf if xf is None else xf; xg = self.xg if xg is None else xg
        c14 = self.cpl["c1"] + self.cpl["c4"]; fl = self.bg
        m = c14 * np.exp(0.5 * (fl["lam0"] - fl["nu0"])) * self.rg ** 2
        return np.trapezoid(m / 6 * xf ** 2 + m / 3 * xg ** 2, self.rg)

    def blocks(self, sv):
        """operator A (rows: 6 equations at every node; cols: H0,H1,H2 on all nodes, W,Vh on star nodes)"""
        n, ns = self.nH, self.ns; cols = {"H0": (0, n), "H1": (n, n), "H2": (2 * n, n), "W": (3 * n, ns), "Vh": (3 * n + ns, ns)}
        ncol = 3 * n + 2 * ns; rows = []
        for X in EQ:
            blk = sps.lil_matrix((n, ncol)).tocsr() * 0
            parts = []
            for (fnm, k), _ in self.MS.tab["E_" + X].items():
                c = self.MS.coef("E_" + X, (fnm, k), self.rg, sv, self.bg, self.cpl, self.kT)
                off, m = cols[fnm]
                if fnm in ("W", "Vh"):
                    Dk = self.Ds[k]; Cm = sps.diags(c[:ns]) @ Dk
                    Cm = sps.vstack([Cm, sps.csr_matrix((n - ns, ns))])
                else:
                    Cm = sps.diags(c) @ self.D[k]
                parts.append((off, m, Cm.tocsr()))
            Bl = sps.lil_matrix((n, ncol))
            Bl = sps.csr_matrix((n, ncol))
            for off, m, Cm in parts:
                Bl = Bl + sps.hstack([sps.csr_matrix((n, off)), Cm, sps.csr_matrix((n, ncol - off - m))]).tocsr()
            rows.append(Bl)
        return sps.vstack(rows).tocsr(), cols

    def source(self, sv, xf=None, xg=None):
        xf = self.xf if xf is None else xf; xg = self.xg if xg is None else xg
        out = []
        for X in EQ:
            b = np.zeros(self.nH, complex if isinstance(sv, complex) else float)
            for (fnm, k), _ in self.MS.tab["S_" + X].items():
                c = self.MS.coef("S_" + X, (fnm, k), self.rg, sv, self.bg, self.cpl, self.kT)
                b += c * (self.D[k] @ (xf if fnm == "f" else xg))
            out.append(b)
        return np.concatenate(out)

    def force(self, sv, y, cols):
        """F_f, F_g = EL_(f,g)(L11)[y] at the nodes"""
        n, ns = self.nH, self.ns
        fld = {}
        for nm, (off, m) in cols.items():
            v = y[off:off + m]
            if nm in ("W", "Vh"):
                fld[nm] = [np.r_[self.Ds[k] @ v, np.zeros(n - ns)] for k in range(3)]
            else:
                fld[nm] = [self.D[k] @ v for k in range(3)]
        F = {}
        for xn in XF:
            acc = np.zeros(n, complex if isinstance(sv, complex) else float)
            for (fnm, k), _ in self.MS.tab["F_" + xn].items():
                acc += self.MS.coef("F_" + xn, (fnm, k), self.rg, sv, self.bg, self.cpl, self.kT) * fld[fnm][k]
            F[xn] = acc
        return F

    def solve(self, sv, xf=None, xg=None, tik=1e-12, bc_w=1.0, cw=None):
        A, cols = self.blocks(sv); b = self.source(sv, xf, xg)
        n = self.nH
        # outer boundary rows: H0 = H1 = H2 = 0 at r_out
        extra = []
        for nm in ("H0", "H1", "H2"):
            e = sps.csr_matrix(([1.0], ([0], [cols[nm][0] + n - 1])), shape=(1, A.shape[1])); extra.append(e)
        # row scaling by row norms (the equations have different weights); boundary rows get the median scale
        rn = np.sqrt(np.asarray(A.multiply(A).sum(axis=1)).ravel()); rn[rn == 0] = 1.0
        wrow = np.ones(A.shape[0])
        if cw:
            for i, X in enumerate(EQ): wrow[i * n:(i + 1) * n] = cw.get(X, 1.0)
        As = sps.diags(wrow / rn) @ A; bs = b * wrow / rn
        As = sps.vstack([As] + [bc_w * e for e in extra]).tocsr(); bs = np.r_[bs, np.zeros(len(extra))]
        cn = np.sqrt(np.asarray(As.multiply(As).sum(axis=0)).ravel()); cn[cn == 0] = 1.0
        Ac = As @ sps.diags(1.0 / cn)
        m, k = Ac.shape
        K = sps.bmat([[sps.identity(m), Ac], [Ac.T, -tik * sps.identity(k)]], format="csc")
        sol = spla.spsolve(K.astype(complex) if np.iscomplexobj(bs) or np.iscomplexobj(Ac.data) else K, np.r_[bs, np.zeros(k)])
        self._K = K; self._Ac = Ac; self._bs = bs; self._cn = cn
        z = sol[m:]; y = z / cn
        res = Ac @ z - bs
        info = dict(rel_residual=float(np.linalg.norm(res) / np.linalg.norm(bs)), rows=m, cols=k)
        # per-equation residual (constraint violation) relative to the source size in that block
        per = {}
        for i, X in enumerate(EQ):
            sl = slice(i * n, (i + 1) * n); per[X] = float(np.linalg.norm(res[sl]) / np.linalg.norm(bs))
        info["per_eq"] = per
        self._last = (Ac, cn, bs)
        return y, cols, info

    def dshift(self, sv, **kw):
        y, cols, info = self.solve(sv, **kw)
        if kw.get("cw"):   # report the residual without the extra weights
            w = np.ones(len(EQ) * self.nH)
            for i, X in enumerate(EQ): w[i * self.nH:(i + 1) * self.nH] = kw["cw"].get(X, 1.0)
            Ac, cn, bs = self._last; rr = (Ac @ (y * cn) - bs)[:w.size] / w; bb = bs[:w.size] / w
            info["rel_residual_unweighted"] = float(np.linalg.norm(rr) / np.linalg.norm(bb))
        F = self.force(sv, y, cols)
        num = np.trapezoid(self.xf * F["f"] + self.xg * F["g"], self.rg)
        return num / self.xnorm(), y, cols, info, F


def check_B0(MS, eos="SLy", M=1.4, cpl=None, kT=1.0, nr=7, seed=3):
    """B0: frozen static part of L20 (this derivation) = - v3 energy density (stab.coefs A, B, C) at random (f, g, f', g')"""
    import stab
    D = json.load(open(DER))["B"]; L20 = eval(D["L20_ae"]) + eval(D["L20_tal"])
    F, Fr = _funcs(); fs = {n: sp.Symbol(n + "_v") for n in ("f", "g", "f1", "g1", "ft", "gt")}
    e = L20.subs({sp.Derivative(F["f"], t): 0, sp.Derivative(F["g"], t): 0}).doit()
    e = e.subs({sp.Derivative(F["f"], r): fs["f1"], sp.Derivative(F["g"], r): fs["g1"]}).subs({F["f"]: fs["f"], F["g"]: fs["g"]})
    e = _symbolise(e, Fr)
    args = [sp.Symbol("r")] + [sp.Symbol(k) for k in ("nu0", "lam0", "nu1", "eps0", "p0", "phis0")] + list(CPL) + [fs[k] for k in ("f", "g", "f1", "g1")]
    fn = sp.lambdify(args, e.subs(sp.Symbol("r", real=True), sp.Symbol("r")), "numpy")
    cpl = cpl or C.cpl_from(1e-4, 1e-7, 1e-7); st = C.star(eos, M); Ls = C.sym()
    rng = np.random.default_rng(seed); out = []
    for rr in np.r_[np.linspace(0.1, 0.95, nr - 2) * st.R, 1.5 * st.R, 7 * st.R]:
        fl = st.fields(np.array([rr])); v = rng.normal(size=4)
        mine = fn(rr, fl[0][0], fl[2][0], fl[1][0], fl[4][0], fl[5][0], fl[6][0], cpl["c1"], cpl["c2"], cpl["c3"], cpl["c4"], kT, *v)
        A, B, Cc = stab.coefs(st, Ls, cpl, kT, np.array([rr])); A, B, Cc = A[:, :, 0], B[:, :, 0], Cc[:, :, 0]
        val = v[:2]; der = v[2:]
        en = 0.5 * SCALE * (der @ A @ der + 2 * der @ B @ val + val @ Cc @ val)
        out.append(dict(r=float(rr), L20=float(mine), minus_v3_energy=float(-en), rel_diff=float(abs(mine + en) / max(abs(en), 1e-300))))
    return out

def gr_nullspace(MS, eos, M, svals, N=400):
    """V1: singular values of the source-free GR + fluid operator (gauge K = h0 = h1 = 0, outer rows H = 0) at real s"""
    P = Point.__new__(Point); P.MS = MS; P.cpl = C.cpl_from(1e-5, 1e-8, 1e-7); P.kT = 1.0
    P.sysm = C.System(eos, M, P.cpl, N=N); P.st = P.sysm.st; P.R = P.st.R; P.rg = P.sysm.r; P.tg = P.sysm.t; P.nH = P.rg.size
    P.bg = background(P.st, P.rg, P.R); P.D = rder(P.tg, P.rg); P.ns = int(np.sum(P.rg < P.R * (1 - 1e-9))); P.Ds = rder(P.tg[:P.ns], P.rg[:P.ns])
    P.xf = np.zeros(P.nH); P.xg = np.zeros(P.nH)
    out = []
    for sv in svals:
        A, cols = P.blocks(sv); n = P.nH
        rn = np.sqrt(np.asarray(A.multiply(A).sum(axis=1)).ravel()); rn[rn == 0] = 1.0
        As = (sps.diags(1.0 / rn) @ A).toarray()
        bcr = np.zeros((3, As.shape[1]))
        for i, nm in enumerate(("H0", "H1", "H2")): bcr[i, cols[nm][0] + n - 1] = 1.0
        As = np.vstack([As, bcr]); cn = np.linalg.norm(As, axis=0); cn[cn == 0] = 1.0; As = As / cn
        U, S, Vt = np.linalg.svd(As, full_matrices=False)
        tol = 1e-9 * S[0]; null = Vt[S < tol]
        # metric content of each null vector (fraction of its norm in H0, H1, H2 outside the star)
        ext = np.zeros(As.shape[1], bool)
        for nm in ("H0", "H1", "H2"): ext[cols[nm][0]:cols[nm][0] + n] = P.rg >= P.R
        mfrac = [float(np.linalg.norm(v[ext]) / np.linalg.norm(v)) for v in null]
        out.append(dict(s=float(sv), smin=[float(x / S[0]) for x in S[-6:][::-1]], n_null=int(null.shape[0]), n_null_with_exterior_metric=int(sum(m > 1e-3 for m in mfrac)),
                        exterior_metric_fractions=sorted(mfrac, reverse=True)[:4]))
    return out

def reciprocity(P, sv, x2f, x2g):
    """V2 (energy / action symmetry): <x1, F_s[y_s(x2)]> = <x2, F_-s[y_-s(x1)]>"""
    y2, cols, _ = P.solve(sv, x2f, x2g); F2 = P.force(sv, y2, cols)
    y1, cols1, _ = P.solve(-sv); F1 = P.force(-sv, y1, cols1)
    a = np.trapezoid(P.xf * F2["f"] + P.xg * F2["g"], P.rg); b = np.trapezoid(x2f * F1["f"] + x2g * F1["g"], P.rg)
    return dict(lhs=float(a), rhs=float(b), rel_diff=float(abs(a - b) / max(abs(a), abs(b))))

def exchange_identity(P, sv):
    """V2b: aether-side work <x, F_s[y_s]> equals the response-side work (1/16 pi) sum_X <y_s,X , S_X(-s)[x]> + <W, T_W(-s)> + <V, T_V(-s)>
    (integration-by-parts identity of the bilinear action; it fails if the pairing of source and back-reaction is inconsistent)"""
    y, cols, _ = P.solve(sv); F = P.force(sv, y, cols); n, ns = P.nH, P.ns
    a = np.trapezoid(P.xf * F["f"] + P.xg * F["g"], P.rg)
    Sm = P.source(-sv)
    b = sum(np.trapezoid(y[cols[nm][0]:cols[nm][0] + n] * Sm[i * n:(i + 1) * n], P.rg) for i, nm in enumerate(("H0", "H1", "H2"))) / (16 * math.pi)
    for nm, tn in (("W", "T_W"), ("Vh", "T_V")):
        v = np.r_[y[cols[nm][0]:cols[nm][0] + ns], np.zeros(n - ns)]
        if nm == "Vh": v = v / P.rg
        T = np.zeros(n)
        for (fnm, k), _ in P.MS.tab[tn].items():
            T = T + P.MS.coef(tn, (fnm, k), P.rg, -sv, P.bg, P.cpl, P.kT) * (P.D[k] @ (P.xf if fnm == "f" else P.xg))
        b += np.trapezoid(v * T, P.rg)
    return dict(aether_side=float(a), response_side=float(b), rel_diff=float(abs(a - b) / max(abs(a), abs(b))))


def translation_residual(MS, eos, M, N):
    """the GR translation written in the gauge K = h0 = h1 = 0: chi^r = R(r) cos th, chi^th = -R sin th / r with R'/R = (1 - e^lam)/r,
    h = L_chi g0 (H0 = -nu' R, H2 = lam' R + 2 R', H1 = 0), fluid xi = -chi (W = Vh = -R).  Returns the row-scaled residual of the
    discrete s = 0 operator relative to the size of the individual terms (-> 0 with N if the translation is the s = 0 solution)."""
    P = Point.__new__(Point); P.MS = MS; P.cpl = C.cpl_from(1e-5, 1e-8, 1e-7); P.kT = 1.0
    P.sysm = C.System(eos, M, P.cpl, N=N); P.st = P.sysm.st; P.R = P.st.R; P.rg = P.sysm.r; P.tg = P.sysm.t; P.nH = P.rg.size
    P.bg = background(P.st, P.rg, P.R); P.D = rder(P.tg, P.rg); P.ns = int(np.sum(P.rg < P.R * (1 - 1e-9))); P.Ds = rder(P.tg[:P.ns], P.rg[:P.ns])
    rg = P.rg; lam0 = P.bg["lam0"]; integ = (1 - np.exp(lam0)) / rg
    # ln R(r) = - int_r^rout (1 - e^lam)/r' dr'  (trapezoid on the grid, R(rout) = 1)
    cum = np.r_[0, np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(rg))]; lnR = cum - cum[-1]; Rr = np.exp(lnR); R1 = integ * Rr
    H0 = -P.bg["nu1"] * Rr; H2 = P.bg["lam1"] * Rr + 2 * R1; H1 = np.zeros_like(rg)
    y = np.r_[H0, H1, H2, -Rr[:P.ns], -Rr[:P.ns]]
    A, cols = P.blocks(0.0)
    Aa = abs(A) @ np.abs(y); res = A @ y
    q = np.where(Aa > 0, res / np.where(Aa > 0, Aa, 1.0), 0.0); rr = np.tile(rg, len(EQ))
    j = int(np.argmax(np.abs(q)))
    return dict(N=N, rms_interior_r_lt_0p85R=float(np.sqrt(np.mean(q[rr < 0.85 * P.R] ** 2))), rms_exterior_r_gt_1p1R=float(np.sqrt(np.mean(q[rr > 1.1 * P.R] ** 2))),
                rms_all=float(np.sqrt(np.mean(q ** 2))), max_abs=float(abs(q[j])), r_over_R_at_max=float(rr[j] / P.R),
                note="the maximum sits at the crust-core junction of the tabulated EOS (jump in eps'), where the finite-difference eps' is not smooth")

POINTS = [  # (label, eos, M, c1, c14, c2)
    ("morse_side_H4_unstable", "H4", 1.4, 1e-5, 1e-8, 2.279507e-7), ("morse_side_H4_stable", "H4", 1.4, 1e-5, 1e-8, 2.441524e-7),
    ("morse_side_SLy_unstable", "SLy", 1.4, 1e-5, 1e-8, 2.4843e-7), ("morse_side_SLy_stable", "SLy", 1.4, 1e-5, 1e-8, 3.2e-7),
    ("even_SLy1.4", "SLy", 1.4, 1e-5, 1e-8, 1.228741e-7), ("even_SLy2.0", "SLy", 2.0, 1e-5, 1e-8, 1e-7),
    ("reclass_H4_c1=1e-3", "H4", 1.4, 1e-3, 2e-7, 2e-7), ("reclass_SLy_c1=1e-4", "SLy", 1.4, 1e-4, 1e-10, 3e-7), ("reclass_SLy_c1=1e-2", "SLy", 1.4, 1e-2, 2e-7, 2e-7),
    ("grid_H4_c2=2.128e-7", "H4", 1.4, 1e-5, 1e-8, 2.128241e-7), ("grid_H4_c2=1.737e-7", "H4", 1.4, 1e-5, 1e-8, 1.7366e-7),
    ("grid_SLy_c1=1e-4", "SLy", 1.4, 1e-4, 1e-7, 1e-7)]

def run_point(MS, eos, M, c1, c14, c2, N=1200):
    P = Point(MS, eos, M, c1, c14, c2, N=N)
    o = dict(eos=eos, M=M, c1=c1, c14=c14, c2=c2, N=N, sturm_n0=P.n0, modes=[])
    idx = list(range(P.n0)) if P.n0 > 0 else [0]
    for j in idx:
        P.set_mode(j); w2 = P.s2_0
        if w2 < 0:
            s0 = math.sqrt(-w2); d0, y, cols, info, F = P.dshift(s0)
            s1 = math.sqrt(max(s0 ** 2 + d0, 0.0)); d1, _, _, info1, _ = P.dshift(s1)
            s_new = math.sqrt(max(s0 ** 2 + d1, 0.0))
            o["modes"].append(dict(mode=j, omega2_frozen=w2, sigma_frozen_per_km=s0, dS2_first=float(d0), dS2_iterated=float(d1), omega2_coupled=float(w2 - d1),
                                   sigma_coupled_per_km=s_new, rel_shift_sigma=float(s_new / s0 - 1), rel_shift_omega2=float(-d1 / w2),
                                   ls_rel_residual=info["rel_residual"], per_eq_residual=info["per_eq"], eig_res=P.eig_res, unstable=bool(w2 - d1 < 0)))
        else:
            sv = complex(0.0, math.sqrt(w2)); d0, y, cols, info, F = P.dshift(sv)
            o["modes"].append(dict(mode=j, omega2_frozen=w2, dS2_first=float(np.real(d0)), dS2_imag=float(np.imag(d0)), omega2_coupled=float(w2 - np.real(d0)),
                                   rel_shift_omega2=float(-np.real(d0) / w2), ls_rel_residual=info["rel_residual"], eig_res=P.eig_res, unstable=bool(w2 - np.real(d0) < 0)))
    o["n_unstable_coupled"] = int(sum(m["unstable"] for m in o["modes"]))
    o["classification_changed"] = bool((o["n_unstable_coupled"] > 0) != (P.n0 > 0) or o["n_unstable_coupled"] != P.n0)
    return o, P

def scalar_estimate(eos, M):
    """size of the scalar stress against the fluid inertia in the background (test-field scalar, v3): max phi'^2 / (8 pi (eps + p))"""
    st = C.star(eos, M); rg = np.linspace(0.02, 0.98, 400) * st.R; fl = st.fields(rg); dl = 1e-5
    ph1 = (st.fields(rg * (1 + dl))[6] - st.fields(rg * (1 - dl))[6]) / (2 * dl * rg)
    return dict(eos=eos, M=M, max_phi=float(np.max(np.abs(fl[6]))), max_ratio_phi1sq_over_8pi_rho=float(np.max(ph1 ** 2 / (8 * math.pi * (fl[4] + fl[5])))))

OUTJ = os.path.join(TOP, "results", "metric_coupled.json")

def _save(D):
    json.dump(D, open(OUTJ + ".tmp", "w"), indent=1); os.replace(OUTJ + ".tmp", OUTJ)

def main(stage):
    D = json.load(open(OUTJ)) if os.path.exists(OUTJ) else {}
    t0 = time.time(); ops = build_symbolic(False); tab = coeff_table(ops, YF + XF); MS = MetricSystem(tab)
    der = json.load(open(DER))
    if stage == "checks" and "checks" not in D:
        ck = {}
        ck["B0_static_L20_equals_minus_v3_energy"] = check_B0(MS)
        ck["unit_norm_residual_by_order"] = der["B"]["unit_norm_residual"]
        ck["V1_gr_nullspace_N300"] = gr_nullspace(MS, "H4", 1.4, [0.0, 1e-3, 1e-2, 0.08], N=300)
        ck["V1_translation_residual"] = [translation_residual(MS, "H4", 1.4, N) for N in (300, 600, 1200, 2400)]
        ex = []
        for N in (600, 1200, 2400):
            P = Point(MS, "H4", 1.4, 1e-5, 1e-8, 2.128241e-7, N=N); s0 = math.sqrt(-P.s2_0)
            e = exchange_identity(P, s0); dp = P.dshift(s0); dm = P.dshift(-s0)
            ex.append(dict(N=N, exchange=e, dS2_plus_s=float(dp[0]), dS2_minus_s=float(dm[0]), ls_rel_residual=dp[3]["rel_residual"], per_eq=dp[3]["per_eq"],
                           s2_frozen=-P.s2_0))
            print("exchange N", N, e, dp[0], dm[0], dp[3]["rel_residual"], flush=True)
        ck["V2_V3_convergence_H4_1.4_c1=1e-5"] = ex
        ck["scalar"] = [scalar_estimate("SLy", 1.4), scalar_estimate("H4", 1.4), scalar_estimate("SLy", 2.0)]
        D["checks"] = ck; _save(D); print("checks saved", round(time.time() - t0, 1), flush=True)
    if stage == "conv2" and "conv2" not in D:
        out = []
        for N in (600, 1200, 2400):
            P = Point(MS, "H4", 1.4, 1e-3, 2e-7, 2e-7, N=N)
            if P.n0 == 0: out.append(dict(N=N, sturm_n0=0)); continue
            s0 = math.sqrt(-P.s2_0); dp = P.dshift(s0)
            out.append(dict(N=N, sturm_n0=P.n0, s2_frozen=-P.s2_0, dS2=float(dp[0]), rel=float(dp[0] / -P.s2_0), ls_rel_residual=dp[3]["rel_residual"]))
            print(out[-1], flush=True)
        D["conv2"] = out; _save(D)
    if stage == "highN":
        D.setdefault("highN", {})
        for lab, eos, M, c1, c14, c2 in POINTS:
            if not lab.startswith("reclass"): continue
            for N in ((2400, 4800, 9600, 19200, 38400) if lab.endswith("1e-2") else (2400, 4800, 9600)):
                k = lab + "_N%d" % N
                if k in D["highN"]: continue
                o, _ = run_point(MS, eos, M, c1, c14, c2, N=N); D["highN"][k] = o; _save(D)
                print(k, o["sturm_n0"], [(m["omega2_frozen"], m.get("rel_shift_omega2"), m["ls_rel_residual"]) for m in o["modes"]], round(time.time() - t0, 1), flush=True)
    if stage == "points":
        D.setdefault("points", {})
        for lab, eos, M, c1, c14, c2 in POINTS:
            if lab in D["points"] or c2 is None: continue
            o, _ = run_point(MS, eos, M, c1, c14, c2); D["points"][lab] = o; _save(D)
            print(lab, o["sturm_n0"], [(m["omega2_frozen"], m.get("rel_shift_omega2")) for m in o["modes"]], round(time.time() - t0, 1), flush=True)

if __name__ == "__main__":
    if "--check" in sys.argv:
        D = json.load(open(OUTJ)); ops = build_symbolic(False); tab = coeff_table(ops, YF + XF); MS = MetricSystem(tab)
        b0 = max(x["rel_diff"] for x in check_B0(MS))
        o, _ = run_point(MS, "H4", 1.4, 1e-5, 1e-8, 2.128241e-7, N=1200); ref = D["points"]["grid_H4_c2=2.128e-7"]["modes"][0]["dS2_iterated"]
        rel = abs(o["modes"][0]["dS2_iterated"] / ref - 1)
        ok = b0 < 1e-10 and rel < 1e-6
        print("B0", b0, "dS2 recomputed rel diff", rel); print("l1metric check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    st = sys.argv[sys.argv.index("--stage") + 1] if "--stage" in sys.argv else "checks"
    main(st)
