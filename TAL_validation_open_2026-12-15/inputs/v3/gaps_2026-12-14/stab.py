#!/usr/bin/env python3
"""stab.py - stability of the static dipole aether mode in the coupled (aether + TAL) star.
The second-order energy E2[W] = int l2(W, W') dr (sp_core, sympy-derived) is a quadratic form. The static solution with W -> 1
at infinity is a minimum only if the form is positive definite on perturbations that vanish at r_out and are regular at the
centre. Method 1: Hessian of the form, linear finite elements in ln r, 2-point Gauss quadrature, Dirichlet at r_out; its inertia
(number of negative eigenvalues, Sylvester's law) is the Morse index. Method 2: Jacobi conjugate points of the Euler-Lagrange
system (regular solutions from the centre, QR re-orthonormalisation, sign of det of the (f, g) block).
Critical TAL strength: H = H_ae + kT H_T is linear in kT; kT* = 1/max eig(-H_T, H_ae) (generalised eigenproblem) gives the
x at which the first negative mode appears, x* = kT* x_bench.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import math, os, sys
import numpy as np, scipy.linalg as sla
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import sp_core as S
SC = S.SCALE

def coefs(star, L, cpl, kT, r):
    c = [cpl["c1"] / SC, cpl["c2"] / SC, cpl["c3"] / SC, cpl["c4"] / SC, kT / SC]
    args = [r] + list(star.fields(r))
    M = lambda K: np.array([[np.broadcast_to(L[K][i][j](*args, *c), r.shape) for j in range(2)] for i in range(2)], float)
    return M("A"), M("B"), M("C")

def hessian(star, L, cpl, kT, N=1200, rout_fac=1e5):
    t0, tR, t1 = math.log(star.r_start), math.log(star.R), math.log(rout_fac * star.R)
    nin = int(N * 0.6)
    t = np.unique(np.r_[np.linspace(t0, tR, nin), np.linspace(tR, t1, N - nin + 1)]); Ne = t.size - 1
    g = np.array([0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3)])
    nd = 2 * Ne                                    # dofs f_i, g_i, i = 0..Ne-1 (node Ne at r_out fixed)
    H = np.zeros((nd + 2, nd + 2))
    for s in g:
        tm = t[:-1] + s * np.diff(t); r = np.exp(tm); dt = np.diff(t)
        A, B, C = coefs(star, L, cpl, kT, r)
        K = np.zeros((Ne, 4, 4))
        K[:, 0:2, 0:2] = np.moveaxis(C, 2, 0); K[:, 2:4, 2:4] = np.moveaxis(A, 2, 0)
        K[:, 2:4, 0:2] = np.moveaxis(B, 2, 0); K[:, 0:2, 2:4] = np.transpose(np.moveaxis(B, 2, 0), (0, 2, 1))
        T = np.zeros((Ne, 4, 4)); a = 1.0 / (r * dt)
        T[:, 0, 0] = 1 - s; T[:, 0, 2] = s; T[:, 1, 1] = 1 - s; T[:, 1, 3] = s
        T[:, 2, 0] = -a; T[:, 2, 2] = a; T[:, 3, 1] = -a; T[:, 3, 3] = a
        He = np.einsum("nji,njk,nkl->nil", T, K, T) * (0.5 * dt * r)[:, None, None]
        for e in range(Ne):
            i = 2 * e; H[i:i + 4, i:i + 4] += He[e]
    return H[:nd, :nd]

def inertia(H):
    d = np.sqrt(np.abs(np.diag(H))); Hs = H / d[:, None] / d[None, :]
    ev = sla.eigvalsh(Hs)
    return int(np.sum(ev < -1e-9)), float(ev[0])

def kT_crit(star, L, cpl, N=1200):
    Ha = hessian(star, L, cpl, 0.0, N); Ht = hessian(star, L, cpl, 1.0, N) - Ha
    d = np.sqrt(np.abs(np.diag(Ha))); Ha = Ha / d[:, None] / d[None, :]; Ht = Ht / d[:, None] / d[None, :]
    nneg_ae = inertia(Ha)[0]
    if nneg_ae:
        return float("nan"), nneg_ae
    mu = sla.eigh(-Ht, Ha, eigvals_only=True, subset_by_index=[Ha.shape[0] - 1, Ha.shape[0] - 1])[0]
    return (1.0 / mu if mu > 0 else float("inf")), 0

def jacobi(star, L, cpl, kT, rout_fac=1e5, nseg=400):
    """number of conjugate points in (r0, r_out) of the Euler-Lagrange system with regular-centre data."""
    c = [cpl["c1"] / SC, cpl["c2"] / SC, cpl["c3"] / SC, cpl["c4"] / SC, kT / SC]
    def rhs(tt, Y):
        r = np.array([math.exp(tt)]); A, B, C = coefs(star, L, cpl, kT, r); A, B, C = A[:, :, 0], B[:, :, 0], C[:, :, 0]
        Y = Y.reshape(2, 4); out = np.empty_like(Y)
        for k in range(2):
            y0 = Y[k, :2]; P = Y[k, 2:]; z = P - B @ y0; y1 = np.array([z[0] / A[0, 0], z[1] / A[1, 1]])
            out[k, :2] = r[0] * y1; out[k, 2:] = r[0] * (B.T @ y1 + C @ y0)
        return out.ravel()
    t0, t1 = math.log(star.r_start), math.log(rout_fac * star.R)
    r0 = np.array([star.r_start]); A, B, C = coefs(star, L, cpl, kT, r0)
    Y = np.array([np.r_[1.0, 0.0, B[:, :, 0] @ [1.0, 0.0]], np.r_[0.0, 1.0, B[:, :, 0] @ [0.0, 1.0]]])
    tg = np.linspace(t0, t1, nseg + 1); zeros = 0; sgn = np.sign(np.linalg.det(Y[:, :2]))
    for a_, b_ in zip(tg[:-1], tg[1:]):
        so = solve_ivp(rhs, [a_, b_], Y.ravel(), method="DOP853", rtol=1e-10, atol=1e-30, dense_output=True)
        for tt in np.linspace(a_, b_, 9)[1:]:
            Yt = so.sol(tt).reshape(2, 4); s = np.sign(np.linalg.det(Yt[:, :2]))
            if s != sgn and s != 0:
                zeros += 1; sgn = s
        Yb = so.y[:, -1].reshape(2, 4)
        Q, R = np.linalg.qr(Yb.T); Dg = np.sign(np.diag(R)); Q = Q * Dg[None, :]   # positive diag(R): det sign preserved
        Y = Q.T
    return zeros


def assemble(star, L, cpl, kT, N=1200, rout_fac=1e5, frac_in=0.6):
    """full Hessian including the r_out node; returns (H, t)."""
    t0, tR, t1 = math.log(star.r_start), math.log(star.R), math.log(rout_fac * star.R)
    nin = int(N * frac_in)
    t = np.unique(np.r_[np.linspace(t0, tR, nin), np.linspace(tR, t1, N - nin + 1)]); Ne = t.size - 1
    gp = np.array([0.5 - 0.5 / math.sqrt(3), 0.5 + 0.5 / math.sqrt(3)])
    nd = 2 * (Ne + 1); H = np.zeros((nd, nd))
    for s in gp:
        tm = t[:-1] + s * np.diff(t); r = np.exp(tm); dt = np.diff(t)
        A, B, C = coefs(star, L, cpl, kT, r)
        K = np.zeros((Ne, 4, 4))
        K[:, 0:2, 0:2] = np.moveaxis(C, 2, 0); K[:, 2:4, 2:4] = np.moveaxis(A, 2, 0)
        K[:, 2:4, 0:2] = np.moveaxis(B, 2, 0); K[:, 0:2, 2:4] = np.transpose(np.moveaxis(B, 2, 0), (0, 2, 1))
        T = np.zeros((Ne, 4, 4)); a = 1.0 / (r * dt)
        T[:, 0, 0] = 1 - s; T[:, 0, 2] = s; T[:, 1, 1] = 1 - s; T[:, 1, 3] = s
        T[:, 2, 0] = -a; T[:, 2, 2] = a; T[:, 3, 1] = -a; T[:, 3, 3] = a
        He = np.einsum("nji,njk,nkl->nil", T, K, T) * (0.5 * dt * r)[:, None, None]
        for e in range(Ne):
            i = 2 * e; H[i:i + 4, i:i + 4] += He[e]
    return H, t

def fem_solve(star, L, cpl, kT, N=1200, rout_fac=1e5, frac_in=0.6):
    """Galerkin (Ritz) solution of the dipole problem: W = 1 at r_out, natural condition at the centre.
    Independent of the shooting and collocation schemes. Returns sigma, sigma' (2n+1 rule) and the Morse index."""
    H, t = assemble(star, L, cpl, kT, N, rout_fac, frac_in); nd = H.shape[0]
    Hff = H[:nd - 2, :nd - 2]; Hfb = H[:nd - 2, nd - 2:]
    yf = np.linalg.solve(Hff, -Hfb @ np.ones(2)); y = np.r_[yf, 1.0, 1.0]
    Q2 = 0.5 * y @ H @ y
    c = [cpl["c1"] / SC, cpl["c2"] / SC, cpl["c3"] / SC, cpl["c4"] / SC, kT / SC]
    f = y[0::2]; g = y[1::2]; Q4 = 0.0
    for s, wq in ((0.5 - math.sqrt(15) / 10, 5 / 18), (0.5, 8 / 18), (0.5 + math.sqrt(15) / 10, 5 / 18)):
        tm = t[:-1] + s * np.diff(t); r = np.exp(tm); dt = np.diff(t)
        args = [r] + list(star.fields(r))
        f0 = (1 - s) * f[:-1] + s * f[1:]; g0 = (1 - s) * g[:-1] + s * g[1:]
        f1 = np.diff(f) / (r * dt); g1 = np.diff(g) / (r * dt)
        Q4 += float(np.sum(wq * dt * r * L["l4"](*args, *c, f0, g0, f1, g1)))
    M = star.M; Q2 *= SC; Q4 *= SC
    d = np.sqrt(np.abs(np.diag(Hff))); nneg = int(np.sum(sla.eigvalsh(Hff / d[:, None] / d[None, :]) < -1e-9))
    return dict(sigma=-2 * Q2 / M, sigma_prime=2 * Q2 / M + 8 * Q4 / M, Q2=Q2, Q4=Q4, f0=float(f[0]), morse=nneg)

def fem_rich(star, L, cpl, kT, N=1200):
    """r_out Richardson (truncation error linear in R/r_out) as in sigma_prime.shoot_rich, plus a grid-doubling estimate."""
    a = fem_solve(star, L, cpl, kT, N, 1e5); b = fem_solve(star, L, cpl, kT, N * 6 // 5, 1e6)
    out = {k: b[k] + (b[k] - a[k]) / 9.0 for k in ("sigma", "sigma_prime")}
    out["morse"] = max(a["morse"], b["morse"]); out["a"] = a; out["b"] = b
    return out


def unit_tests():
    """Fast checks (about one minute): inertia rule, linearity in kT, Morse index = Jacobi count, kT* and stored values."""
    import json, time
    import sigma_prime as SPm
    t0 = time.time(); L = SPm.sym()["L"]; n = 0
    assert inertia(np.diag([-1.0, 2.0, -3.0, 4.0]))[0] == 2; n += 1
    st = S.StarEOS(SPm.make_eos("SLy"), 2.0, SPm.ALPHA_Y, name="SLy")
    cp = lambda c14, c2, c1: dict(c1=c1, c2=c2, c3=-c1, c4=c14 - c1)
    c = cp(1e-7, 1e-7 / 3, 5e-6)
    H0 = hessian(st, L, c, 0.0, 400); H1 = hessian(st, L, c, 1.0, 400); Hh = hessian(st, L, c, 0.5, 400)
    assert np.max(np.abs(Hh - 0.5 * (H0 + H1))) <= 1e-9 * np.max(np.abs(H1)); n += 1          # H linear in kT
    assert np.max(np.abs(H1 - H1.T)) <= 1e-12 * np.max(np.abs(H1)); n += 1                     # symmetric
    m = inertia(hessian(st, L, c, 1.0, 1200))[0]; j = jacobi(st, L, c, 1.0)
    assert m == j == 7, (m, j); n += 1                                                          # stored jacobi entry: 7/7
    assert inertia(hessian(st, L, c, 0.0, 800))[0] == 0; n += 1                                 # aether only is stable
    cb = cp(1e-9, 4e-6, 5e-6); k, _ = kT_crit(st, L, cb, 600)
    ref = [q for q in json.load(open(os.path.join(HERE, "stab_results.json")))["kT_vs_c14"] if q["c14"] == 1e-9 and q["N"] == 600][0]["kTstar"]
    assert abs(k / ref - 1) < 1e-8, (k, ref); n += 1
    assert inertia(hessian(st, L, cb, 0.98 * k, 600))[0] == 0 and inertia(hessian(st, L, cb, 1.02 * k, 600))[0] >= 1; n += 1   # index changes at kT*
    # proposed aether benchmark (c14/c1 = 1e-4): E2 = c1*Qvort + c2*Qdiv + c14*Qacc is a 1e-4 near-cancellation (Qvort, Qdiv are exact
    # squares that vanish on the limiting flow).  The FEM discretisation error of the two square terms (~c1 h^2) exceeds the c14 term, so the
    # direct FEM value is NOT converged (route2_full/logs/stab_conv.json: 10-50 % with N and r_out), and rounding differences of the
    # Jacobi-scaled solve (scaled condition number 6.5e7, raw 1e17 from the graded grid; measured route2_full/_cond.py) are amplified
    # by c1/c14 = 1e4.  v2 compared that value with a stored one at 1e-8; this passed only in the environment that produced it (an
    # external run found 0.35 % / 0.15 %).  v3 checks instead:
    # (i) the FEM at c14/c1 = 0.01 against its stored value, relative tolerance 1e-5: expected rounding level 6.5e7 * 2.2e-16 * (c1/c14 = 100)
    #     = 1.4e-6, margin 7 (the discretisation error N = 1600 -> 3200, 1.2e-3, is not what this assertion tests);
    # (ii) the c14 -> 0 constrained-flow value (route2_full/bench_pf.py, no cancellation) against its stored value, relative 1e-6;
    # (iii) the ill-conditioned FEM only inside its documented band |sigma_FEM(N=1600)/sigma_limit - 1| <= 0.25 (study: -18 % at N = 1600).
    s = S.StarEOS(SPm.make_eos("SLy"), 1.4, SPm.ALPHA_Y, name="SLy")
    r1 = fem_rich(s, L, cp(5e-8, 4e-6, 5e-6), 0.0, 1600)
    assert abs(r1["sigma"] / 1.777166e-08 - 1) < 1e-5 and abs(r1["sigma_prime"] / -3.675213e-08 - 1) < 1e-5, (r1["sigma"], r1["sigma_prime"]); n += 1
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "route2_full")); import bench_pf
    ref = [q for q in json.load(open(os.path.join(os.path.dirname(HERE), "route2_full", "bench_pf.json")))["rows"] if q["eos"] == "SLy" and q["M"] == 1.4][0]
    lim = bench_pf.sigma_pf(s, L)["sigma"]; assert abs(lim / ref["sigma_pf"] - 1) < 1e-6, (lim, ref["sigma_pf"]); n += 1
    r = fem_rich(s, L, cp(5e-10, 4e-6, 5e-6), 0.0, 1600); assert abs(r["sigma"] / lim - 1) <= 0.25, (r["sigma"], lim); n += 1
    print("stab unit tests passed (%d assertions, %.0f s)" % (n, time.time() - t0))

if __name__ == "__main__":
    if "--unit-test" in sys.argv:
        unit_tests()
    else:
        print("usage: python3 stab.py --unit-test   (library module; the scans are run by gaps_scan.py)")
