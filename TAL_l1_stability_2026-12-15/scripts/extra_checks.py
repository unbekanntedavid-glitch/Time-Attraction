#!/usr/bin/env python3
"""extra_checks.py - three targeted checks requested for the metric-coupled and the re-classified points (written for this study).
  --stage mem       peak memory (ru_maxrss of a fresh process, tracemalloc peak) and LU fill-in nnz(L+U)/nnz(A) of the sparse
                    eigen-solve (H - s2 M) and of the least-squares augmented system, SLy 1.4 c1=1e-2, N = 9600, 19200, 38400;
                    matrix-free cross-check of the least-squares response by LSMR at N = 9600
  --stage profiles  shooting (balanced Magnus, 20000 steps) against the finite-element eigenvector (sparse, N = 19200 and 38400):
                    normalised radial profiles (max abs difference), node counts, boundary residual and the constraint violation of
                    the metric-coupled system sourced by each profile; SLy 1.4 c1=1e-2 and the control H4 1.4 c1=1e-3
  --stage rout      N convergence at an identical physical r_out (= 1e5 R) and an r_out scan (1e3 .. 1e7 R) at fixed resolution
                    (interior grid and exterior element density in ln r of the N = 19200 grid)
  --stage tdwindow  time-domain growth fits only after the initial transient, with the fit window shifted (stored traces)
Results: results/extra_checks.json.  --check re-tests stored items quickly.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import glob, json, math, os, resource, subprocess, sys, time, tracemalloc
sys.dont_write_bytecode = True
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spla
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
OUT = os.path.join(TOP, "results", "extra_checks.json")
P1 = ("SLy", 1.4, 1e-2, 2e-7, 2e-7); P0 = ("H4", 1.4, 1e-3, 2e-7, 2e-7)

def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else {}
def save(D):
    json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)
def MS_():
    import l1metric as LM
    ops = LM.build_symbolic(False); tab = LM.coeff_table(ops, LM.YF + LM.XF); return LM.MetricSystem(tab)

def mem_one(N):
    import l1metric as LM, l1sparse as SP
    tracemalloc.start(); t0 = time.time(); MS = MS_()
    P = LM.Point(MS, *P1, N=N); S = P.sysm
    A = sps.csc_matrix(S.H - P.s2_0 * S.Mm); lu = spla.splu(A)
    fill_eig = (lu.L.nnz + lu.U.nnz) / A.nnz
    s0 = math.sqrt(-P.s2_0); d, y, cols, info, F = P.dshift(s0)
    K = P._K; luK = spla.splu(sps.csc_matrix(K)); fill_ls = (luK.L.nnz + luK.U.nnz) / K.nnz
    o = dict(N=N, r_out_km=float(P.rg[-1]), n_dof_eig=int(A.shape[0]), nnz_eig=int(A.nnz), fill_eig=float(fill_eig),
             n_ls_augmented=int(K.shape[0]), nnz_ls=int(K.nnz), fill_ls=float(fill_ls), dS2=float(d), rel=float(d / -P.s2_0), ls_rel_residual=info["rel_residual"])
    if N == 9600:
        Ac, bs, cn = P._Ac, P._bs, P._cn
        t1 = time.time(); res = spla.lsmr(Ac, bs, atol=1e-12, btol=1e-12, maxiter=20000)
        z = res[0]; yit = z / cn; Fi = P.force(s0, yit, cols)
        di = np.trapezoid(P.xf * Fi["f"] + P.xg * Fi["g"], P.rg) / P.xnorm()
        o["lsmr"] = dict(istop=int(res[1]), iters=int(res[2]), rel_residual=float(np.linalg.norm(Ac @ z - bs) / np.linalg.norm(bs)), dS2=float(di),
                         rel_diff_to_direct=float(abs(di / d - 1)), seconds=round(time.time() - t1, 1))
    cur, peak = tracemalloc.get_traced_memory()
    o["tracemalloc_peak_MB"] = peak / 2**20; o["ru_maxrss_MB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024; o["seconds"] = round(time.time() - t0, 1)
    print("MEMJSON " + json.dumps(o), flush=True)

def shoot_profile(p, s2, nsteps=20000, rout_fac=1e5, r_match_over_R=1.0):
    """eigenfunction from two-sided balanced shooting: a frame regular at the centre is carried outward to r_m, a frame with
    y(r_out) = 0 is carried inward to r_m (each direction keeps its own wanted solution dominant), the 4 x 4 matching matrix gives the
    combination, and each side is reconstructed backward along its stored QR factors (stable: the reconstruction runs against the
    direction in which the wanted solution was dominant).  A one-sided reconstruction from r_out loses the mode in the far zone."""
    import shooting_scaled as SS, l1core as C
    from scipy.linalg import expm, matrix_balance
    sh = SS.ScaledShooter(p[0], p[1], C.cpl_from(*p[2:5]), nsteps=nsteps, rout_fac=rout_fac)
    (F1, G1), (F2, G2) = sh.parts; A1 = F1 + s2 * G1; A2 = F2 + s2 * G2; h = sh.h[:, None, None]
    Om = 0.5 * h * (A1 + A2) + (math.sqrt(3.0) / 12.0) * h * h * (A2 @ A1 - A1 @ A2)
    rn = np.exp(sh.tn); n = Om.shape[0]; m = int(np.argmin(np.abs(rn - r_match_over_R * sh.st.R)))
    def path(idx, sign, Y0):
        Y = Y0 / np.linalg.norm(Y0, axis=0); Ys = [Y]; Rs = []; dvs = []
        for k in idx:
            Bm, dd = matrix_balance(Om[k], permute=False, separate=True); dv = dd[0]
            Z = (expm(sign * Bm) @ (Y / dv[:, None])) * dv[:, None]
            w = np.r_[1.0, 1.0, dv[0] / dv[2], dv[1] / dv[3]][:, None]
            Q, R = np.linalg.qr(w * Z); sg = np.sign(np.diag(R)); Y = (Q * sg[None, :]) / w; Rs.append(R * sg[:, None]); Ys.append(Y); dvs.append(w)
        return Ys, Rs, dvs
    Yo, Ro, wo = path(range(0, m), +1, sh.Y0.copy())
    Yi, Ri, wi = path(range(n - 1, m - 1, -1), -1, np.array([[0.0, 0.0], [0.0, 0.0], [1.0, 0.0], [0.0, 1.0]]))
    w = wo[-1] if wo else np.ones((4, 1))
    Mt = np.hstack([w * Yo[-1], w * Yi[-1]]); U, S, Vt = np.linalg.svd(Mt); v = Vt[-1]; a, b = v[:2], -v[2:]
    match_res = float(S[-1] / S[0])
    def recon(Ys, Rs, c):
        k = len(Ys) - 1; prof = np.zeros((k + 1, 2)); ls = np.zeros(k + 1); prof[k] = Ys[k][:2] @ c; acc = 0.0
        for j in range(k - 1, -1, -1):
            c = np.linalg.solve(Rs[j], c); nc = np.linalg.norm(c); acc += math.log(nc); c = c / nc; prof[j] = Ys[j][:2] @ c; ls[j] = acc
        return prof, ls
    po, lo = recon(Yo, Ro, a)        # index j <-> node j (0..m)
    pi, li = recon(Yi, Ri, b)        # index j <-> node n - j (n..m)
    prof = np.zeros((n + 1, 2)); lsc = np.zeros(n + 1)
    prof[:m + 1] = po; lsc[:m + 1] = lo; prof[m:] = pi[::-1]; lsc[m:] = li[::-1]
    ref = np.log(np.abs(prof).max(axis=1) + 1e-300) + lsc
    prof = prof * np.exp(lsc - ref[rn < 10 * sh.st.R].max())[:, None]
    zeros = sh.propagate(s2)[0]
    return rn, prof, zeros, match_res

def nodes(r, f, R, cut=1e-6):
    m = np.abs(f) > cut * np.abs(f).max(); fs = np.sign(f[m]); return int(np.sum(fs[1:] != fs[:-1]))

def profiles_point(MS, p, s2_shoot, Ns, rout_fac=1e5):
    import l1metric as LM
    rs, prof, zeros, bres = shoot_profile(p, s2_shoot, rout_fac=rout_fac)
    pm = np.abs(prof).max()
    out = dict(point=list(p), rout_fac=rout_fac, omega2_shoot=s2_shoot, shoot_zero_count_at_root_frame=zeros, shoot_matching_residual=bres, shoot_boundary_residual=0.0,
               shoot_outer_value_rel=float(np.abs(prof[-1]).max() / pm), shoot_centre_f_minus_g_rel=float(np.abs(prof[:5, 0] - prof[:5, 1]).max() / pm), fem={})
    for N in Ns:
        P = LM.Point(MS, *p, N=N, rout_fac=rout_fac); rg = P.rg
        from scipy.interpolate import CubicSpline     # smooth interpolation: the source contains g'' of the profile
        ff = CubicSpline(np.log(rs), prof[:, 0])(np.log(rg)); gg = CubicSpline(np.log(rs), prof[:, 1])(np.log(rg))
        sc = max(np.abs(P.xf).max(), np.abs(P.xg).max()); xf, xg = P.xf / sc, P.xg / sc
        i = np.argmax(np.abs(xf)); sgn = np.sign(xf[i] * ff[i]) if ff[i] != 0 else 1.0
        ff, gg = sgn * ff, sgn * gg; sc2 = max(np.abs(ff).max(), np.abs(gg).max()); ff, gg = ff / sc2, gg / sc2
        diff = float(max(np.abs(ff - xf).max(), np.abs(gg - xg).max()))
        m2 = rg < 2 * P.R; kin = lambda a, b: np.trapezoid((a ** 2 / 6 + b ** 2 / 3) * np.exp(0.5 * (P.bg["lam0"] - P.bg["nu0"])) * rg ** 2, rg)
        s0 = math.sqrt(-P.s2_0); y, cols, info = P.solve(s0); yS, colsS, infoS = P.solve(s0, ff * sc, gg * sc)
        out["fem"][str(N)] = dict(omega2_fem=P.s2_0, rel_diff_omega2=float(abs(P.s2_0 / s2_shoot - 1)), max_abs_profile_diff=diff,
                                 nodes_fem_f=nodes(rg, xf, P.R), nodes_fem_g=nodes(rg, xg, P.R), nodes_shoot_f=nodes(rg, ff, P.R), nodes_shoot_g=nodes(rg, gg, P.R),
                                 fem_eig_residual=P.eig_res, fem_boundary_value=0.0, fem_centre_f_minus_g_rel=float(np.abs(xf[:5] - xg[:5]).max()), frac_kin_in_2R_fem=float(kin(xf * m2, xg * m2) / kin(xf, xg)),
                                 frac_kin_in_2R_shoot=float(kin(ff * m2, gg * m2) / kin(ff, gg)),
                                 constraint_violation_fem_source=info["rel_residual"], constraint_violation_shoot_source=infoS["rel_residual"])
        print(p[0], p[2], N, out["fem"][str(N)], flush=True)
    return out

def rout_scan(MS):
    import l1sparse as SP, l1core as C
    cpl = C.cpl_from(*P1[2:]); st = C.star(P1[0], P1[1]); N = 19200; nin = int(N * 0.6)
    t0, tR = math.log(st.r_start), math.log(st.R); dens = (N - nin) / math.log(1e5)
    out = {"fixed_rout_N": {}, "fixed_resolution_rout": {}}
    D = json.load(open(os.path.join(TOP, "results", "metric_coupled.json")))
    for k, v in D["highN"].items():
        if k.startswith("reclass_SLy_c1=1e-2"): out["fixed_rout_N"][k.rsplit("_N", 1)[1]] = dict(omega2=v["modes"][0]["omega2_frozen"], rel_shift_metric=v["modes"][0]["rel_shift_omega2"], r_out_over_R=1e5)
    for fac in (1e3, 1e4, 1e5, 1e6, 1e7):
        ne = int(round(dens * math.log(fac)))
        t = np.unique(np.r_[np.linspace(t0, tR, nin), np.linspace(tR, tR + math.log(fac), ne + 1)])
        S = SP.SparseSystem(P1[0], P1[1], cpl, t=t); n0, om = S.lowest_omega2()
        out["fixed_resolution_rout"]["%g" % fac] = dict(n_elements=int(t.size - 1), sturm_n0=n0, omega2=om[0], r_out_km=float(math.exp(t[-1])))
        print(fac, out["fixed_resolution_rout"]["%g" % fac], flush=True)
    return out

def tdwindow():
    import l1core as C
    res = {}
    js = {}
    for fn in ("time_domain_row.json", "time_domain_grid.json", "time_domain_bc.json"):
        js.update(json.load(open(os.path.join(TOP, "results", fn))))
    for f in sorted(glob.glob(os.path.join(TOP, "results", "time_traces", "*.npz"))):
        k = os.path.basename(f)[:-4]; o = js.get(k)
        if o is None or o["sigma_static_per_km"] <= 0: continue
        z = np.load(f); T = z["t"]; y = z["lnN"]; run = min(o["runs"], key=lambda q: abs(q["T"] - T[-1])); dt = run["dt"]; sig = o["sigma_static_per_km"]
        # local rate over sliding windows of 10 % of the run; transient end = first time after which it stays within 1 % of the last window
        n = len(T); w = max(int(0.1 * n), 5)
        loc = np.array([np.polyfit(T[i:i + w], y[i:i + w], 1)[0] for i in range(0, n - w)]); ref = loc[-1]
        bad = np.where(np.abs(loc / ref - 1) > 0.01)[0]; i_tr = int(bad[-1] + 1) if bad.size else 0
        t_tr = float(T[i_tr]); rem = n - i_tr; L = max(int(0.3 * rem), 5); fits = []
        for j in range(5):
            a = i_tr + int(j * (rem - L) / 4); b = a + L
            s = np.polyfit(T[a:b], y[a:b], 1)[0]; fits.append(dict(window=[float(T[a]), float(T[b - 1])], rate_corrected=float(C.newmark_correct(s, dt)), rel_to_static=float(C.newmark_correct(s, dt) / sig - 1)))
        rr = [q["rate_corrected"] for q in fits]
        res[k] = dict(sigma_static_per_km=sig, transient_end=t_tr, transient_end_frac=float(t_tr / T[-1]), run_T=float(T[-1]), fits=fits,
                      window_spread_rel=float((max(rr) - min(rr)) / sig), max_rel_to_static=float(max(abs(q["rel_to_static"]) for q in fits)))
    return res

def timedomain(p, N, seed=1):
    """frozen-metric l = 1 system, sparse, Newmark average acceleration; observables: energy norm sqrt(y.M.y) and the local tilt f(R/2)
    (the frozen system has no gauge freedom and no translation mode: the metric and the fluid are not dynamical in it, and w is the
    aether velocity relative to the static fluid, w - v with v = 0).  Signs: M positive definite (block LDL pivot count), H has
    sturm_n0 negative directions; without gyroscopic terms E = 1/2 v.M.v + 1/2 y.H.y is conserved and growth needs y.H.y < 0."""
    import l1sparse as SP, l1core as C
    S = SP.SparseSystem(p[0], p[1], C.cpl_from(*p[2:5]), N=N); n0, om = S.lowest_omega2(); sig = math.sqrt(-om[0])
    HD, HB = S.HD, S.HB; S.HD, S.HB = S.MD, S.MB; negM = S.sturm(0.0); S.HD, S.HB = HD, HB
    mdiag = S.Mm.diagonal(); n = S.H.shape[0]; r = S.r[:n // 2]; R = S.st.R
    rng = np.random.default_rng(seed); y = np.zeros(n)
    for k in range(1, 7):
        a, b = rng.normal(size=2); w = np.exp(-(r / (3 * R)) ** 2)
        y[0::2] += a * w * np.cos(k * np.pi * np.minimum(r / (3 * R), 1)); y[1::2] += b * w * np.sin(k * np.pi * np.minimum(r / (3 * R), 1) + 0.3)
    y /= math.sqrt(y @ (S.Mm @ y)); v = np.zeros(n)
    dt = 0.02 / sig; nst = int(26.0 / (sig * dt)) + 1
    Kmat = sps.csc_matrix(S.Mm + 0.25 * dt * dt * S.H); lu = spla.splu(Kmat)
    acc = spla.splu(sps.csc_matrix(S.Mm)).solve(-(S.H @ y))
    ih = int(np.argmin(np.abs(r - R / 2)))
    E0 = 0.5 * v @ (S.Mm @ v) + 0.5 * y @ (S.H @ y); T, lnN, lnf, Erel = [0.0], [0.5 * math.log(y @ (S.Mm @ y))], [math.log(abs(y[2 * ih]) + 1e-300)], [0.0]
    for k in range(nst):
        rhs = -(S.H @ (y + dt * v + 0.25 * dt * dt * acc)); a1 = lu.solve(rhs)
        y = y + dt * v + 0.25 * dt * dt * (acc + a1); v = v + 0.5 * dt * (acc + a1); acc = a1
        if (k + 1) % 10 == 0:
            T.append((k + 1) * dt); nrm = math.sqrt(y @ (S.Mm @ y)); lnN.append(math.log(nrm)); lnf.append(math.log(abs(y[2 * ih]) + 1e-300))
            E = 0.5 * v @ (S.Mm @ v) + 0.5 * y @ (S.H @ y); Erel.append(abs(E - E0) / (0.5 * (v @ (S.Mm @ v)) + 1e-300))
    T = np.array(T); out = dict(N=N, sigma_eig_per_km=sig, omega2=om[0], sturm_n0=n0, M_negative_pivots=negM, M_min_diag=float(mdiag.min()), c14=p[3],
                                dt=dt, steps=nst, energy_drift_rel_to_kinetic_max=float(max(Erel[len(Erel) // 2:])))
    for nm, yv in (("energy_norm", np.array(lnN)), ("tilt_f_at_R/2", np.array(lnf))):
        m = len(T); w = max(int(0.1 * m), 5)
        loc = np.array([np.polyfit(T[i:i + w], yv[i:i + w], 1)[0] for i in range(0, m - w)]); ref = loc[-1]
        bad = np.where(np.abs(loc / ref - 1) > 0.01)[0]; i_tr = int(bad[-1] + 1) if bad.size else 0
        rem = m - i_tr; L = max(int(0.3 * rem), 5); fits = []
        for j in range(5):
            a = i_tr + int(j * (rem - L) / 4); b = a + L; s = np.polyfit(T[a:b], yv[a:b], 1)[0]; sc = C.newmark_correct(s, dt)
            fits.append(dict(window=[float(T[a]), float(T[b - 1])], rate=float(sc), rel_to_sigma=float(sc / sig - 1)))
        out[nm] = dict(transient_end=float(T[i_tr]), transient_end_frac=float(T[i_tr] / T[-1]), fits=fits,
                       window_spread_rel=float((max(q["rate"] for q in fits) - min(q["rate"] for q in fits)) / sig), max_rel_to_sigma=float(max(abs(q["rel_to_sigma"]) for q in fits)))
    return out

def surface(p, N):
    """flux matching at the stellar surface and at the EOS piece boundaries for the finite-element mode; where the kinetic density peaks"""
    import l1sparse as SP, l1core as C, stab
    cpl = C.cpl_from(*p[2:5]); S = SP.SparseSystem(p[0], p[1], cpl, N=N); n0, om = S.lowest_omega2(); x, rq, res = S.eigvec(om[0])
    st = S.st; R = st.R; t = S.t; r = S.r; f = np.r_[x[0::2], 0.0]; g = np.r_[x[1::2], 0.0]
    # flux P = A y' + B y on each element midpoint (y' from the element), compared across a node
    tm = 0.5 * (t[1:] + t[:-1]); rm = np.exp(tm); A, Bc, _ = stab.coefs(st, C.sym(), cpl, 1.0, rm)
    yp = np.stack([np.diff(f) / np.diff(r), np.diff(g) / np.diff(r)]); ym = np.stack([0.5 * (f[1:] + f[:-1]), 0.5 * (g[1:] + g[:-1])])
    Pf = np.einsum("ijn,jn->in", A, yp) + np.einsum("ijn,jn->in", Bc, ym)
    def jump(i):   # flux difference between the two elements sharing node i, relative to the flux scale nearby
        sc = np.abs(Pf[:, max(i - 20, 0):i + 20]).max(); return float(np.abs(Pf[:, i] - Pf[:, i - 1]).max() / sc)
    iR = int(np.argmin(np.abs(r - R)))
    # EOS piece boundaries: radii where d eps / dr jumps (second difference spikes of eps inside the star)
    rr = np.linspace(0.02 * R, 0.999 * R, 20000); e = st.fields(rr)[4]; de = np.gradient(e, rr); dde = np.abs(np.gradient(de, rr))
    med = np.median(dde); cand = np.where(dde > 50 * med)[0]
    js = []
    for c in cand:
        if not js or rr[c] - js[-1] > 0.005 * R: js.append(float(rr[c]))
    kin = (f[:-1] ** 2 / 6 + g[:-1] ** 2 / 3) * np.exp(0.5 * (st.fields(r[:-1])[2] - st.fields(r[:-1])[0])) * r[:-1] ** 2
    ipk = int(np.argmax(kin))
    jumps = {"surface_r=R": jump(iR)}
    for rj in js[:8]:
        i = int(np.argmin(np.abs(r - rj))); jumps["eos_r/R=%.4f" % (rj / R)] = jump(i)
    typical = float(np.median([jump(i) for i in range(5, iR - 5, max(iR // 200, 1))]))
    near = lambda rj: float(np.trapezoid(kin[np.abs(r[:-1] - rj) < 0.01 * R], r[:-1][np.abs(r[:-1] - rj) < 0.01 * R]) / np.trapezoid(kin, r[:-1]))
    return dict(N=N, omega2=om[0], flux_jump_rel=jumps, flux_jump_rel_typical_interior_node=typical, eos_boundaries_r_over_R=[x_ / R for x_ in js[:8]],
                kinetic_peak_r_over_R=float(r[ipk] / R), kin_frac_within_1pc_of_R=near(R), kin_frac_within_1pc_of_eos_boundaries=[near(x_) for x_ in js[:8]],
                kin_frac_in_2R=float(np.trapezoid(kin[r[:-1] < 2 * R], r[:-1][r[:-1] < 2 * R]) / np.trapezoid(kin, r[:-1])))

if __name__ == "__main__":
    if "--mem" in sys.argv:
        mem_one(int(sys.argv[sys.argv.index("--mem") + 1])); sys.exit(0)
    D = load(); st = sys.argv[sys.argv.index("--stage") + 1] if "--stage" in sys.argv else ""
    if "--check" in sys.argv:
        ok = all(k in D for k in ("mem", "profiles", "rout", "tdwindow"))
        ok &= all(v["fill_ls"] < 50 and v["fill_eig"] < 50 for v in D["mem"].values())
        ok &= all(q["max_abs_profile_diff"] < 0.05 for pp in D["profiles"].values() for q in list(pp["fem"].values())[-1:])
        ok &= all(v["window_spread_rel"] < 1e-2 for v in D["tdwindow"].values())
        T = tdwindow(); ok &= all(abs(T[k]["window_spread_rel"] - D["tdwindow"][k]["window_spread_rel"]) < 1e-12 for k in T)
        print("extra_checks check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    if st == "mem":
        D.setdefault("mem", {})
        for N in (9600, 19200, 38400):
            if str(N) in D["mem"]: continue
            p = subprocess.run([sys.executable, __file__, "--mem", str(N)], capture_output=True, text=True, cwd=HERE)
            line = [l for l in p.stdout.splitlines() if l.startswith("MEMJSON ")]
            D["mem"][str(N)] = json.loads(line[0][8:]) if line else dict(error=p.stderr[-600:]); save(D); print(N, D["mem"][str(N)], flush=True)
    if st == "tdwindow":
        D["tdwindow"] = tdwindow(); save(D); print("tdwindow", len(D["tdwindow"]), max(v["window_spread_rel"] for v in D["tdwindow"].values()))
    if st == "rout" and "rout" not in D:
        D["rout"] = rout_scan(None); save(D)
    if st == "profiles":
        MS = MS_(); D.setdefault("profiles", {})
        sh = json.load(open(os.path.join(TOP, "results", "shooting_scaled.json")))
        for name, p, Ns, rf, key in (("H4_c1=1e-3", P0, (9600, 19200), 1e5, "validate_H4_c1=1e-3"), ("SLy_c1=1e-2_rout1e4", P1, (19200, 38400), 1e4, "SLy_c1=1e-2_rout1e4")):
            if name in D["profiles"]: continue
            runs = {k: v for k, v in sh[key]["runs"].items() if "omega2" in v}; s2 = runs["20000"]["omega2"]   # root of the same 20000-step shooter as the profile (a root from another step count leaves a flux mismatch at the matching radius)
            D["profiles"][name] = profiles_point(MS, p, s2, Ns, rf); save(D)
    if st == "errbudget":
        MS = MS_(); D.setdefault("errbudget", {})
        import l1metric as LM
        for name, p, Ns in (("SLy_c1=1e-2", P1, (9600, 19200, 38400)), ("H4_c1=1e-3", P0, (4800, 9600, 19200)), ("H4_c2=2.128e-7", ("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), (1200, 2400, 4800))):
            if name in D["errbudget"]: continue
            rows = []
            for N in Ns:
                P = LM.Point(MS, *p, N=N); s0 = math.sqrt(-P.s2_0); o = dict(N=N, omega2=P.s2_0)
                for vn, kw in (("base", {}), ("tik1e-14", dict(tik=1e-14)), ("constraints_x100", dict(cw={"H0": 100.0, "H1": 100.0, "h0": 100.0})),
                               ("constraints_x1e4", dict(cw={"H0": 1e4, "H1": 1e4, "h0": 1e4}))):
                    d, y, cols, info, F = P.dshift(s0, **kw)
                    o[vn] = dict(rel_shift=float(-d / P.s2_0), residual=info["rel_residual"], residual_unweighted=info.get("rel_residual_unweighted", info["rel_residual"]),
                                 hamiltonian_res=info["per_eq"]["H0"], momentum_res=max(info["per_eq"]["H1"], info["per_eq"]["h0"]))
                rows.append(o); print(name, o, flush=True)
            b = [q["base"]["rel_shift"] for q in rows]
            d1, d2 = b[1] - b[0], b[2] - b[1]; ratio = d1 / d2 if d2 else float("inf")
            pobs = math.log2(abs(ratio)) if ratio > 1 else float("nan")
            extrap = b[2] + d2 / (ratio - 1) if ratio > 1 else float("nan")
            e_grid = abs(d2 / (ratio - 1)) if ratio > 1 else abs(d2)
            e_cons = max(abs(rows[-1][v]["rel_shift"] - b[2]) for v in ("tik1e-14", "constraints_x100", "constraints_x1e4"))
            D["errbudget"][name] = dict(rows=rows, observed_order=pobs, richardson_rel_shift=extrap, err_grid=e_grid, err_constraint=e_cons,
                                        err_total=e_grid + e_cons, rel_shift_finest=b[2]); save(D)
    if st == "timedomain":
        D.setdefault("timedomain", {})
        for name, p, N in (("SLy_c1=1e-2", P1, 19200), ("H4_c1=1e-3", P0, 9600)):
            if name in D["timedomain"]: continue
            D["timedomain"][name] = timedomain(p, N); save(D); print(name, {k: v for k, v in D["timedomain"][name].items() if k != "fits"}, flush=True)
    if st == "surface":
        D.setdefault("surface", {})
        for name, p, N in (("SLy_c1=1e-2", P1, 38400), ("H4_c1=1e-3", P0, 19200)):
            if name in D["surface"]: continue
            D["surface"][name] = surface(p, N); save(D); print(name, D["surface"][name], flush=True)
