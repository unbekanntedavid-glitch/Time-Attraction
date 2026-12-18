#!/usr/bin/env python3
"""gate2_residual.py - why is the constraint violation of the metric-coupled system sourced by the shooting profile larger than the one
sourced by the finite-element eigenvector?  (written for this study; SLy 1.4, c1 = 1e-2, r_out = 1e4 R, common Dirichlet condition)
Variants of the shooting-sourced residual on the finite-difference grid of l1metric (N = 9600, 19200, 38400):
  cubic      cubic spline of the shooting values in ln r, derivatives in the source by the grid's finite-difference matrices (as before)
  hermite    cubic Hermite interpolation with y and y_t = r A^-1 (P - B y) from the shooting state (y, flux P), FD derivatives
  exact      the shooting ODE's own derivatives at the grid nodes: y (Hermite), y_t from the flux, y_tt from a spline of y_t, i.e. no
             finite differencing of the source; the residual then measures only the discretisation of the metric/fluid operator
  exact_s    as exact, with s taken from the shooting eigenvalue instead of the finite-element one
Controls: the FE eigenvector of the next finer grid interpolated onto the grid (fe_fine); the discrete aether-equation residual
||(H - w2 M) x|| / ||H x|| of each source on the FE grid; the residual split by radius (r<0.9R, 0.9R..1.1R, >1.1R).
Results: results/gate2_residual.json.  --check recomputes the exact variant at N = 9600 and compares.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
import numpy as np, scipy.sparse as sps
from scipy.interpolate import CubicSpline, CubicHermiteSpline
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
OUT = os.path.join(TOP, "results", "gate2_residual.json")
P1 = ("SLy", 1.4, 1e-2, 2e-7, 2e-7); RF = 1e4

def load(): return json.load(open(OUT)) if os.path.exists(OUT) else {}
def save(D): json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)

def shoot_full(s2, nsteps=20000):
    """two-sided balanced shooting as extra_checks.shoot_profile, but keeping the full state (y, P) at every node"""
    import shooting_scaled as SS, l1core as C, shooting as S
    from scipy.linalg import expm, matrix_balance
    sh = SS.ScaledShooter(P1[0], P1[1], C.cpl_from(*P1[2:5]), nsteps=nsteps, rout_fac=RF)
    (F1, G1), (F2, G2) = sh.parts; A1 = F1 + s2 * G1; A2 = F2 + s2 * G2; h = sh.h[:, None, None]
    Om = 0.5 * h * (A1 + A2) + (math.sqrt(3.0) / 12.0) * h * h * (A2 @ A1 - A1 @ A2)
    rn = np.exp(sh.tn); n = Om.shape[0]; m = int(np.argmin(np.abs(rn - sh.st.R)))
    def path(idx, sign, Y0):
        Y = Y0 / np.linalg.norm(Y0, axis=0); Ys = [Y]; Rs = []; ws = []
        for k in idx:
            Bm, dd = matrix_balance(Om[k], permute=False, separate=True); dv = dd[0]
            Z = (expm(sign * Bm) @ (Y / dv[:, None])) * dv[:, None]
            w = np.r_[1.0, 1.0, dv[0] / dv[2], dv[1] / dv[3]][:, None]
            Q, R = np.linalg.qr(w * Z); sg = np.sign(np.diag(R)); Y = (Q * sg[None, :]) / w; Rs.append(R * sg[:, None]); Ys.append(Y); ws.append(w)
        return Ys, Rs, ws
    Yo, Ro, wo = path(range(0, m), +1, sh.Y0.copy())
    Yi, Ri, wi = path(range(n - 1, m - 1, -1), -1, np.array([[0.0, 0.0], [0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]))
    w = wo[-1]; Mt = np.hstack([w * Yo[-1], w * Yi[-1]]); U, Sv, Vt = np.linalg.svd(Mt); v = Vt[-1]; a, b = v[:2], -v[2:]
    def recon(Ys, Rs, c):
        k = len(Ys) - 1; prof = np.zeros((k + 1, 4)); ls = np.zeros(k + 1); prof[k] = Ys[k] @ c; acc = 0.0
        for j in range(k - 1, -1, -1):
            c = np.linalg.solve(Rs[j], c); nc = np.linalg.norm(c); acc += math.log(nc); c = c / nc; prof[j] = Ys[j] @ c; ls[j] = acc
        return prof, ls
    po, lo = recon(Yo, Ro, a); pi, li = recon(Yi, Ri, b)
    prof = np.zeros((n + 1, 4)); lsc = np.zeros(n + 1); prof[:m + 1] = po; lsc[:m + 1] = lo; prof[m:] = pi[::-1]; lsc[m:] = li[::-1]
    ref = np.log(np.abs(prof[:, :2]).max(axis=1) + 1e-300) + lsc
    prof = prof * np.exp(lsc - ref[rn < 10 * sh.st.R].max())[:, None]
    L = C.sym(); An, Bn, _ = S.coefs(sh.st, L, C.cpl_from(*P1[2:5]), 1.0, rn)
    An = np.moveaxis(An, 2, 0); Bn = np.moveaxis(Bn, 2, 0)
    y = prof[:, :2]; Pf = prof[:, 2:]
    yt = rn[:, None] * np.linalg.solve(An, (Pf - np.einsum("nij,nj->ni", Bn, y))[:, :, None])[:, :, 0]
    return dict(t=sh.tn, r=rn, y=y, yt=yt, match=float(Sv[-1] / Sv[0]))

def residual_split(P, info_res_vec, n):
    pass

def run_variant(P, s0, src, name):
    """src: dict with node arrays f, g and optionally their r-derivatives (f1, f2, g1, g2)"""
    if "f1" in src:
        b = []
        import l1metric as LM
        for X in LM.EQ:
            bb = np.zeros(P.nH)
            for (fnm, k), _ in P.MS.tab["S_" + X].items():
                c = P.MS.coef("S_" + X, (fnm, k), P.rg, s0, P.bg, P.cpl, P.kT)
                bb += c * src[fnm + ("" if k == 0 else str(k))]
            b.append(bb)
        b = np.concatenate(b)
        orig = P.source; P.source = lambda sv, xf=None, xg=None: b
        y, cols, info = P.solve(s0); P.source = orig
    else:
        y, cols, info = P.solve(s0, src["f"], src["g"])
    Ac, cn, bs = P._last; z = y * cn; res = Ac @ z - bs; n = P.nH; rg = P.rg; R = P.R
    nb6 = 6 * n; rr = res[:nb6].reshape(6, n); nrm = np.linalg.norm(bs)
    reg = {"r<0.9R": rg < 0.9 * R, "0.9R..1.1R": (rg >= 0.9 * R) & (rg <= 1.1 * R), "r>1.1R": rg > 1.1 * R}
    split = {k: float(np.linalg.norm(rr[:, m]) / nrm) for k, m in reg.items()}
    imax = int(np.argmax(np.abs(rr).max(axis=0)))
    return dict(variant=name, rel_residual=info["rel_residual"], per_eq=info["per_eq"], by_region=split, worst_node_r_over_R=float(rg[imax] / R))

def aether_residual(P, f, g):
    S = P.sysm; nb = S.H.shape[0]; x = np.zeros(nb); x[0::2] = f[:nb // 2]; x[1::2] = g[:nb // 2]
    return float(np.linalg.norm(S.H @ x - P.s2_0 * (S.Mm @ x)) / np.linalg.norm(S.H @ x))

def main(Ns=(9600, 19200, 38400), check=False):
    import l1metric as LM, extra_checks as EC
    D = load(); MS = EC.MS_()
    ex = json.load(open(os.path.join(TOP, "results", "shooting_scaled.json")))
    s2s = ex["SLy_c1=1e-2_rout1e4"]["runs"]["20000"]["omega2"]
    t0 = time.time(); sp_ = shoot_full(s2s); D["shoot"] = dict(omega2=s2s, nsteps=20000, match_residual=sp_["match"], seconds=round(time.time() - t0, 1))
    print("shoot done", D["shoot"], flush=True)
    tS = sp_["t"]; prev = None
    for N in Ns:
        key = str(N)
        if key in D.get("grids", {}) and not check: prev = None; continue
        t1 = time.time(); P = LM.Point(MS, *P1, N=N, rout_fac=RF); rg = P.rg; tg = np.log(rg); s0 = math.sqrt(-P.s2_0)
        sc = max(np.abs(P.xf).max(), np.abs(P.xg).max()); xf, xg = P.xf / sc, P.xg / sc
        def norm_sign(f, g):
            i = int(np.argmax(np.abs(xf))); sg = np.sign(xf[i] * f[i]) if f[i] != 0 else 1.0; m = max(np.abs(f).max(), np.abs(g).max())
            return sg / m
        fC = CubicSpline(tS, sp_["y"][:, 0])(tg); gC = CubicSpline(tS, sp_["y"][:, 1])(tg); k = norm_sign(fC, gC); fC, gC = k * fC, k * gC
        Hf = CubicHermiteSpline(tS, sp_["y"][:, 0], sp_["yt"][:, 0]); Hg = CubicHermiteSpline(tS, sp_["y"][:, 1], sp_["yt"][:, 1])
        fH, gH = Hf(tg), Hg(tg); k2 = norm_sign(fH, gH); fH, gH = k2 * fH, k2 * gH
        ft = k2 * CubicSpline(tS, sp_["yt"][:, 0])(tg); gt = k2 * CubicSpline(tS, sp_["yt"][:, 1])(tg)
        ftt = k2 * CubicSpline(tS, sp_["yt"][:, 0]).derivative()(tg); gtt = k2 * CubicSpline(tS, sp_["yt"][:, 1]).derivative()(tg)
        ex_src = dict(f=fH, g=gH, f1=ft / rg, g1=gt / rg, f2=(ftt - ft) / rg ** 2, g2=(gtt - gt) / rg ** 2)
        V = []
        V.append(run_variant(P, s0, dict(f=xf * sc, g=xg * sc), "fe_own"))
        V.append(run_variant(P, s0, dict(f=fC * sc, g=gC * sc), "cubic"))
        V.append(run_variant(P, s0, dict(f=fH * sc, g=gH * sc), "hermite"))
        V.append(run_variant(P, s0, {kk: vv * sc for kk, vv in ex_src.items()}, "exact"))
        V.append(run_variant(P, math.sqrt(-s2s), {kk: vv * sc for kk, vv in ex_src.items()}, "exact_s"))
        # FE eigenvector derivatives by FD, for comparison of the source itself: max rel difference of the exact source vs FD source
        aeth = dict(fe_own=aether_residual(P, xf, xg), cubic=aether_residual(P, fC, gC), hermite=aether_residual(P, fH, gH))
        o = dict(N=N, omega2_fe=P.s2_0, variants=V, aether_residual=aeth, seconds=round(time.time() - t1, 1))
        if prev is not None:
            pr, pf, pg = prev; fF = CubicSpline(np.log(pr), pf)(tg); gF = CubicSpline(np.log(pr), pg)(tg); k3 = norm_sign(fF, gF); fF, gF = k3 * fF, k3 * gF
            o["variants"].append(run_variant(P, s0, dict(f=fF * sc, g=gF * sc), "fe_coarser_interp"))
            o["aether_residual"]["fe_coarser_interp"] = aether_residual(P, fF, gF)
        prev = (rg, xf, xg)
        for v in o["variants"]: print(N, v["variant"], "%.3e" % v["rel_residual"], {a: "%.2e" % b for a, b in v["by_region"].items()}, "worst r/R %.3f" % v["worst_node_r_over_R"], flush=True)
        print(N, "aether", o["aether_residual"], flush=True)
        if check: return o
        D.setdefault("grids", {})[key] = o; save(D)
    return D

def linear_stage(Ns=(9600, 19200, 38400)):
    """adds the variant 'linear' (piecewise-linear interpolation of the shooting values in ln r, FD derivatives), the interpolation used
    by the first profiles run, to show where the earlier large shooting-sourced residual came from"""
    import l1metric as LM, extra_checks as EC
    D = load(); MS = EC.MS_(); sp_ = shoot_full(D["shoot"]["omega2"]); tS = sp_["t"]
    for N in Ns:
        o = D["grids"][str(N)]
        if any(v["variant"] == "linear" for v in o["variants"]): continue
        P = LM.Point(MS, *P1, N=N, rout_fac=RF); tg = np.log(P.rg); s0 = math.sqrt(-P.s2_0)
        sc = max(np.abs(P.xf).max(), np.abs(P.xg).max()); xf = P.xf / sc
        fL = np.interp(tg, tS, sp_["y"][:, 0]); gL = np.interp(tg, tS, sp_["y"][:, 1]); i = int(np.argmax(np.abs(xf)))
        k = np.sign(xf[i] * fL[i]) / max(np.abs(fL).max(), np.abs(gL).max()); fL, gL = k * fL, k * gL
        v = run_variant(P, s0, dict(f=fL * sc, g=gL * sc), "linear"); o["variants"].append(v); o["aether_residual"]["linear"] = aether_residual(P, fL, gL)
        print(N, "linear", v["rel_residual"], v["by_region"], flush=True); save(D)
    summarise()

def summarise():
    D = load(); Ns = sorted(D["grids"], key=int); out = {}
    names = sorted({v["variant"] for N in Ns for v in D["grids"][N]["variants"]})
    for nm in names:
        r = [next((v["rel_residual"] for v in D["grids"][N]["variants"] if v["variant"] == nm), None) for N in Ns]
        p = [math.log2(r[i] / r[i + 1]) if r[i] and r[i + 1] else None for i in range(len(r) - 1)]
        out[nm] = dict(N=[int(N) for N in Ns], residual=r, observed_order=p)
    D["orders"] = out; D["expected_order_fd"] = 2; save(D); print(json.dumps(out, indent=0))

if __name__ == "__main__":
    if "--linear" in sys.argv: linear_stage(); sys.exit(0)
    if "--check" in sys.argv:
        D = load(); o = main(Ns=(9600,), check=True)
        a = {v["variant"]: v["rel_residual"] for v in o["variants"]}; b = {v["variant"]: v["rel_residual"] for v in D["grids"]["9600"]["variants"]}
        ok = all(abs(a[k] / b[k] - 1) < 1e-6 for k in a if k in b); print("gate2_residual check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    main()
