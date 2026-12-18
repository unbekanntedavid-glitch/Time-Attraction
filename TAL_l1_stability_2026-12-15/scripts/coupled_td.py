#!/usr/bin/env python3
"""coupled_td.py - coupled metric-matter-aether time evolution of the l = 1 polar system (not the frozen metric; written for this study).
Unknowns: aether x = (f, g) on the finite-element nodes (l1sparse), metric H0, H1, H2 and fluid W, Vh on the finite-difference grid of
l1metric, gauge K = h0 = h1 = 0.  Equations, all six Einstein equations (E_H0, E_H1, E_H2 and the constraints E_K, E_h0, E_h1) with the
aether/TAL source, and the aether equation  M x_tt + H x - kappa^-1 P^T W_q F(d_t)[y] = 0  (kappa = <x,m x>_continuum / x.M.x, fixed
numerically, so that the coupling reproduces delta(s^2) = <x,F>/<x,m x> of l1metric).  Every operator is a polynomial of degree <= 2 in
d_t (checked symbolically); the time discretisation is BDF2 applied to every time derivative: d_t u_n -> alpha (u_n - h(u)_n), alpha =
3/(2 dt), h(u)_n = (4/3) u_{n-1} - (1/3) u_{n-2}, d_t^2 = (d_t)^2 applied to the stored first derivatives.  Each step solves the
overdetermined system (aether rows + 6 Einstein-equation rows + outer H = 0) by weighted least squares through one sparse LU of the
augmented matrix (constant in time).  The least-squares residual of the Einstein-equation rows is the constraint violation, monitored
at every step.  Observables: aether energy norm sqrt(x.M.x); the gauge-invariant aether-fluid relative radial velocity
q = f - e^{(lam-nu)/2} W_t at r = R/2 (aether and fluid have the same background 4-velocity, so their perturbations change by the same
Lie derivative under a gauge transformation); H0 at r = R.  The BDF2 growth factor z per step maps exactly to s = (3 - 4/z + 1/z^2)/(2 dt).
Reference: s_coupled from the Laplace-domain iteration of l1metric at the same grid (and the frozen sigma).
Results: results/coupled_td.json (attempts; see attempts()).  --check reruns the H4 N = 1200 square-system attempt (E_H0, E_H2, E_h1, dt 5 km) and compares the growth rate.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spla
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
OUT = os.path.join(TOP, "results", "coupled_td.json")
CASES = {"SLy_c1=1e-2": (("SLy", 1.4, 1e-2, 2e-7, 2e-7), 19200), "H4_c1=1e-3": (("H4", 1.4, 1e-3, 2e-7, 2e-7), 9600)}

def load(): return json.load(open(OUT)) if os.path.exists(OUT) else {}
def save(D): json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)

def source_mat(P, sv):
    import l1metric as LM
    n = P.nH; rows = []
    for X in LM.EQ:
        B = {"f": sps.csr_matrix((n, n)), "g": sps.csr_matrix((n, n))}
        for (fnm, k), _ in P.MS.tab["S_" + X].items():
            c = P.MS.coef("S_" + X, (fnm, k), P.rg, sv, P.bg, P.cpl, P.kT); B[fnm] = B[fnm] + sps.diags(c) @ P.D[k]
        rows.append(sps.hstack([B["f"], B["g"]]))
    return sps.vstack(rows).tocsr()

def force_mat(P, sv, cols, ncol):
    import l1metric as LM
    n, ns = P.nH, P.ns; out = []
    for xn in LM.XF:
        Fm = sps.csr_matrix((n, ncol))
        for (fnm, k), _ in P.MS.tab["F_" + xn].items():
            c = P.MS.coef("F_" + xn, (fnm, k), P.rg, sv, P.bg, P.cpl, P.kT); off, m = cols[fnm]
            Dk = sps.vstack([P.Ds[k], sps.csr_matrix((n - ns, ns))]) if fnm in ("W", "Vh") else P.D[k]
            Fm = Fm + sps.hstack([sps.csr_matrix((n, off)), sps.diags(c) @ Dk, sps.csr_matrix((n, ncol - off - m))])
        out.append(Fm.tocsr())
    return sps.vstack(out).tocsr()

def split3(f):
    """operator polynomial c0 + c1 s + c2 s^2 from values at s = 0, 1, -1"""
    L0, Lp, Lm = f(0.0), f(1.0), f(-1.0)
    return L0, 0.5 * (Lp - Lm), 0.5 * (Lp + Lm) - L0

def build(P):
    S = P.sysm; nb = S.H.shape[0]; n = P.nH; nx = nb // 2
    A0, cols = P.blocks(0.0); ncol = A0.shape[1]
    A = split3(lambda s: P.blocks(s)[0]); B = split3(lambda s: source_mat(P, s)); F = split3(lambda s: force_mat(P, s, cols, ncol))
    # nodal map: (f, g) on all n nodes from the FE dofs (interleaved, outer node fixed)
    I = np.arange(nx); Pm = sps.csr_matrix((np.ones(2 * nx), (np.r_[I, n + I], np.r_[2 * I, 2 * I + 1])), shape=(2 * n, nb))
    wq = np.zeros(n); dr = np.diff(P.rg); wq[:-1] += 0.5 * dr; wq[1:] += 0.5 * dr; Wq = sps.diags(np.r_[wq, wq])
    bg = euler_bg(P); Eu = split3(lambda s: euler_mat(P, s, cols, ncol, bg)); Tl = split3(lambda s: tal_mat(P, s))
    x = np.zeros(nb); x[0::2] = P.xf[:nx]; x[1::2] = P.xg[:nx]; kappa = P.xnorm() / (x @ (S.Mm @ x))
    G = (Pm.T @ Wq / kappa).tocsr()
    return dict(nb=nb, ncol=ncol, cols=cols, A=A, B=B, F=F, Eu=Eu, Tl=Tl, Pm=Pm, G=G, kappa=kappa, H=S.H, M=S.Mm, n=n, ns=P.ns, D1s0=P.Ds[1][0].tocsr())

def stepper(O, dt, tik=1e-12, wa=1e3, euler=True):
    al = 1.5 / dt; A0, A1, A2 = O["A"]; B0, B1, B2 = O["B"]; F0, F1, F2 = O["F"]; n = O["n"]
    Aa = A0 + al * A1 + al ** 2 * A2; Ba = B0 + al * B1 + al ** 2 * B2; Fa = F0 + al * F1 + al ** 2 * F2
    top = sps.hstack([al ** 2 * O["M"] + O["H"], -(O["G"] @ Fa)]); mid = sps.hstack([-(Ba @ O["Pm"]), Aa])
    if euler:     # fluid Euler rows with the TAL force (kappa_T = +1: delta S_f / delta xi = sqrt(-g) nabla_a T^a_b)
        E0, E1, E2 = O["Eu"]; T0, T1, T2 = O["Tl"]
        mid = sps.vstack([mid, sps.hstack([(T0 + al * T1 + al ** 2 * T2) @ O["Pm"], E0 + al * E1 + al ** 2 * E2])])
    nb, ncol = O["nb"], O["ncol"]; bc = []
    for nm in ("H0", "H1", "H2"): bc.append(sps.csr_matrix(([1.0], ([0], [nb + O["cols"][nm][0] + n - 1])), shape=(1, nb + ncol)))
    Mt = sps.vstack([top, mid]).tocsr()
    rn = np.sqrt(np.asarray(Mt.multiply(Mt).sum(axis=1)).ravel()); rn[rn == 0] = 1.0
    rw = np.r_[np.full(nb, wa), np.ones(Mt.shape[0] - nb)] / rn; rn = 1.0 / rw     # aether rows weighted by wa (the dynamical equation)
    Ms = sps.vstack([sps.diags(rw) @ Mt] + bc).tocsr()
    cn = np.sqrt(np.asarray(Ms.multiply(Ms).sum(axis=0)).ravel()); cn[cn == 0] = 1.0
    Ac = (Ms @ sps.diags(1.0 / cn)).tocsr(); m, k = Ac.shape
    K = sps.bmat([[sps.identity(m), Ac], [Ac.T, -tik * sps.identity(k)]], format="csc"); lu = spla.splu(K)
    return dict(al=al, Ac=Ac, cn=cn, rn=rn, lu=lu, m=m, k=k, nb=nb, fill=(lu.L.nnz + lu.U.nnz) / K.nnz, euler=euler)

def evolve(P, O, sigma_ref, nsteps=None, dt_fac=0.05, span=22.0, seed=1, every=1, wa=1e3, tik=1e-12, y_seed=0.0, euler=True):
    dt = dt_fac / sigma_ref; ST = stepper(O, dt, tik=tik, wa=wa, euler=euler); al = ST["al"]; nb, ncol, n = O["nb"], O["ncol"], O["n"]
    A0, A1, A2 = O["A"]; B0, B1, B2 = O["B"]; F0, F1, F2 = O["F"]; M = O["M"]; G = O["G"]; Pm = O["Pm"]
    nsteps = nsteps or int(span / (sigma_ref * dt)) + 1
    r = P.rg; R = P.R; nx = nb // 2; rng = np.random.default_rng(seed); x = np.zeros(nb)
    for kk in range(1, 7):     # generic smooth initial data (as the frozen-metric runs), not the eigenvector
        a, b = rng.normal(size=2); w = np.exp(-(r[:nx] / (3 * R)) ** 2); ph = np.minimum(r[:nx] / (3 * R), 1)
        x[0::2] += a * w * np.cos(kk * np.pi * ph); x[1::2] += b * w * np.sin(kk * np.pi * ph + 0.3)
    x /= math.sqrt(x @ (M @ x)); y = y_seed * rng.normal(size=ncol)
    hx = [x.copy(), x.copy()]; hv = [np.zeros(nb), np.zeros(nb)]; hy = [y.copy(), y.copy()]; hvy = [np.zeros(ncol), np.zeros(ncol)]
    ih = int(np.argmin(np.abs(r - R / 2))); iR = int(np.argmin(np.abs(r - R))); offW = O["cols"]["W"][0]; offH0 = O["cols"]["H0"][0]
    ex = math.exp(0.5 * (P.bg["lam0"][ih] - P.bg["nu0"][ih]))
    T, lnE, lnq, lnH, cv, av, ev = [], [], [], [], [], [], []
    t0 = time.time()
    for st in range(nsteps):
        hX = (4 * hx[0] - hx[1]) / 3; hV = (4 * hv[0] - hv[1]) / 3; hY = (4 * hy[0] - hy[1]) / 3; hVY = (4 * hvy[0] - hvy[1]) / 3
        hXn = Pm @ hX; hVn = Pm @ hV
        rt = M @ (al ** 2 * hX + al * hV) - G @ (F1 @ (al * hY) + F2 @ (al ** 2 * hY + al * hVY))
        rm = A1 @ (al * hY) + A2 @ (al ** 2 * hY + al * hVY) - (B1 @ (al * hXn) + B2 @ (al ** 2 * hXn + al * hVn))
        if euler:
            E1, E2 = O["Eu"][1], O["Eu"][2]; T1, T2 = O["Tl"][1], O["Tl"][2]
            rm = np.r_[rm, E1 @ (al * hY) + E2 @ (al ** 2 * hY + al * hVY) + T1 @ (al * hXn) + T2 @ (al ** 2 * hXn + al * hVn)]
        bs = np.r_[np.r_[rt, rm] / ST["rn"], np.zeros(3)]
        sol = ST["lu"].solve(np.r_[bs, np.zeros(ST["k"])]); z = sol[ST["m"]:]; u = z / ST["cn"]
        res = ST["Ac"] @ z - bs; xm = u[:nb]; ym = u[nb:]
        vx = al * (xm - hX); vy = al * (ym - hY)
        hx = [xm, hx[0]]; hv = [vx, hv[0]]; hy = [ym, hy[0]]; hvy = [vy, hvy[0]]
        if (st + 1) % every == 0:
            Az = ST["Ac"] @ z
            T.append((st + 1) * dt); lnE.append(0.5 * math.log(xm @ (M @ xm)))
            q = xm[2 * ih] - ex * vy[offW + ih]; lnq.append(math.log(abs(q) + 1e-300)); lnH.append(math.log(abs(ym[offH0 + iR]) + 1e-300))
            sl = slice(nb, nb + 6 * n)
            cv.append(float(np.linalg.norm(res[sl]) / max(np.linalg.norm(Az[sl]), 1e-300))); av.append(float(np.linalg.norm(res[:nb]) / max(np.linalg.norm(Az[:nb]), 1e-300)))
            if euler: se = slice(nb + 6 * n, len(bs) - 3); ev.append(float(np.linalg.norm(res[se]) / max(np.linalg.norm(Az[se]), 1e-300)))
        if st % 50 == 0: print("step", st, "t", round((st + 1) * dt, 2), "lnE", round(lnE[-1], 4) if lnE else None, "cv", "%.2e" % cv[-1] if cv else None, round(time.time() - t0), "s", flush=True)
    return dict(dt=dt, steps=nsteps, fill=ST["fill"], T=np.array(T), obs={"aether_energy_norm": np.array(lnE), "q_rel_velocity_R/2": np.array(lnq), "H0_at_R": np.array(lnH)},
                constraint_violation=np.array(cv), aether_row_residual=np.array(av), euler_row_residual=np.array(ev), seconds=round(time.time() - t0, 1))

def bdf2_s(slope, dt):
    z = math.exp(slope * dt); return (3 - 4 / z + 1 / z ** 2) / (2 * dt)

def fit(T, yv, dt, s_ref):
    m = len(T); w = max(int(0.08 * m), 5)
    loc = np.array([bdf2_s(np.polyfit(T[i:i + w], yv[i:i + w], 1)[0], dt) for i in range(0, m - w)]); ref = loc[-1]
    bad = np.where(np.abs(loc / ref - 1) > 1e-3)[0]; i_tr = int(bad[-1] + 1) if bad.size else 0
    rem = m - i_tr; L = max(int(0.3 * rem), 5); fits = []
    for j in range(5):
        a = i_tr + int(j * (rem - L) / 4); b = a + L; s = bdf2_s(np.polyfit(T[a:b], yv[a:b], 1)[0], dt)
        fits.append(dict(window=[float(T[a]), float(T[b - 1])], rate=float(s), rel_to_s_coupled=float(s / s_ref - 1)))
    return dict(transient_end=float(T[i_tr]), transient_end_frac=float(T[i_tr] / T[-1]), fits=fits,
                window_spread_rel=float((max(q["rate"] for q in fits) - min(q["rate"] for q in fits)) / s_ref),
                max_abs_rel_to_s_coupled=float(max(abs(q["rel_to_s_coupled"]) for q in fits)))

def run_case(name, MS):
    import l1metric as LM
    p, N = CASES[name]; t0 = time.time(); P = LM.Point(MS, *p, N=N); w2 = P.s2_0; s0 = math.sqrt(-w2)
    d0 = P.dshift(s0)[0]; s1 = math.sqrt(s0 ** 2 + d0); d1 = P.dshift(s1)[0]; s_c = math.sqrt(s0 ** 2 + d1)
    O = build(P); print(name, "built", round(time.time() - t0), "s kappa", O["kappa"], "s0", s0, "s_coupled", s_c, flush=True)
    E = evolve(P, O, s_c)
    o = dict(point=list(p), N=N, r_out_over_R=1e5, omega2_frozen=w2, sigma_frozen=s0, sigma_coupled_laplace=s_c, rel_shift_sigma_laplace=s_c / s0 - 1,
             kappa=O["kappa"], dt=E["dt"], steps=E["steps"], lu_fill=E["fill"], seconds=E["seconds"], n_unknowns=O["nb"] + O["ncol"])
    o["fits"] = {k: fit(E["T"], v, E["dt"], s_c) for k, v in E["obs"].items()}
    for k in o["fits"]: o["fits"][k]["max_abs_rel_to_s_frozen"] = float(max(abs(q["rate"] / s0 - 1) for q in o["fits"][k]["fits"]))
    cv = E["constraint_violation"]; av = E["aether_row_residual"]; i_tr = int(np.searchsorted(E["T"], o["fits"]["aether_energy_norm"]["transient_end"]))
    o["constraint_violation"] = dict(max_all=float(cv.max()), max_after_transient=float(cv[i_tr:].max()), median_after_transient=float(np.median(cv[i_tr:])), last=float(cv[-1]),
                                     samples=[[float(E["T"][i]), float(cv[i])] for i in np.linspace(0, len(cv) - 1, 12).astype(int)])
    o["aether_row_residual"] = dict(max_after_transient=float(av[i_tr:].max()), last=float(av[-1]))
    np.savez_compressed(os.path.join(TOP, "results", "time_traces", "coupled_td_" + name.replace("=", "_") + ".npz"), T=E["T"], cv=cv, av=av, **{k.replace("/", "_"): v for k, v in E["obs"].items()})
    return o


# ---------------------------------------------------------------- fluid Euler equations (derive_fluid_euler.py)
_EU = None
def euler_ops():
    """coefficient tables of Eu_W, Eu_V (conservative form, with the Eulerian perturbations De, Pd as own functions) and of the
    Lagrangian density perturbation Delta eps (derive_fluid_euler.py), lambdified with the background"""
    global _EU
    if _EU is None:
        import sympy as sp, l1metric as L1
        ns_ = dict(sp.__dict__)
        D = json.load(open(os.path.join(TOP, "results", "l1_fluid_euler.json"))); F, Fr = L1._funcs()
        Fr = dict(Fr); Fr["De"] = sp.Function("De_r")(L1.r); Fr["Pd"] = sp.Function("Pd_r")(L1.r)
        tt = L1.t; rr = L1.r
        pre = {sp.Function("De")(tt, rr): Fr["De"] * sp.exp(L1.s * tt), sp.Function("Pd")(tt, rr): Fr["Pd"] * sp.exp(L1.s * tt)}
        ops = {k: L1._symbolise(L1._laplace(eval(v, ns_).subs(pre), F, Fr), Fr) for k, v in D.items()}
        tab = L1.coeff_table(ops, L1.YF + L1.XF + ["De", "Pd"])
        names = ["nu0", "nu1", "lam0", "lam1", "lam2", "eps0", "eps1", "p0", "p1", "cs20"]
        args = [sp.Symbol("r"), L1.s] + [sp.Symbol(k) for k in names]
        for nm, d in tab.items():
            fs = set().union(*[sp.sympify(c).free_symbols for c in d.values()]) if d else set()
            extra = {str(q) for q in fs} - set(names) - {"r", "s"}
            assert not extra, (nm, extra)
        fn = {nm: {key: sp.lambdify(args, sp.sympify(c).subs(sp.Symbol("r", real=True), sp.Symbol("r")), "numpy") for key, c in d.items()} for nm, d in tab.items()}
        _EU = (tab, fn, names)
    return _EU

def euler_bg(P):
    return dict(P.bg)

def euler_coef(P, bg, nm, key, sv):
    tab, fn, names = euler_ops(); v = fn[nm][key](P.rg, sv, *[bg[k] for k in names])
    return np.broadcast_to(np.asarray(v, float), P.rg.shape).copy()

def _fieldmat(P, cols, ncol, fnm, k):
    n, ns = P.nH, P.ns; off, m = cols[fnm]
    Dk = P.Ds[k] if fnm in ("W", "Vh") else P.D[k][:ns, :]
    return sps.hstack([sps.csr_matrix((ns, off)), Dk, sps.csr_matrix((ns, ncol - off - m))]).tocsr()

def euler_mat(P, sv, cols, ncol, bg):
    """rows: Eu_W, Eu_V at the ns fluid nodes; columns: y.  De = Delta eps - W eps', Pd = cs2 Delta eps - W p' as node operators,
    the pressure gradient as the finite-difference derivative of Pd on the fluid grid"""
    tab, fn, names = euler_ops(); n, ns = P.nH, P.ns
    Dl = sps.csr_matrix((ns, ncol))
    for key in tab["DeltaEps"]:
        Dl = Dl + sps.diags(euler_coef(P, bg, "DeltaEps", key, sv)[:ns]) @ _fieldmat(P, cols, ncol, *key)
    Wm = _fieldmat(P, cols, ncol, "W", 0)
    Dem = Dl - sps.diags(bg["eps1"][:ns]) @ Wm; Pdm = sps.diags(bg["cs20"][:ns]) @ Dl - sps.diags(bg["p1"][:ns]) @ Wm
    aux = {("De", 0): Dem, ("Pd", 0): Pdm, ("Pd", 1): (P.Ds[1] @ Pdm).tocsr()}
    out = []
    for nm in ("Eu_W", "Eu_V"):
        Fm = sps.csr_matrix((ns, ncol))
        for key in tab[nm]:
            c = sps.diags(euler_coef(P, bg, nm, key, sv)[:ns])
            Fm = Fm + c @ (aux[key] if key[0] in ("De", "Pd") else _fieldmat(P, cols, ncol, *key))
        out.append(Fm.tocsr())
    return sps.vstack(out).tocsr()

def tal_mat(P, sv):
    """TAL force on the fluid, rows (W, V) at the ns fluid nodes, columns nodal (f, g)"""
    n, ns = P.nH, P.ns; out = []
    for tn in ("T_W", "T_V"):
        B = {"f": sps.csr_matrix((ns, n)), "g": sps.csr_matrix((ns, n))}
        for (fnm, k), _ in P.MS.tab[tn].items():
            c = P.MS.coef(tn, (fnm, k), P.rg, sv, P.bg, P.cpl, P.kT)[:ns]; B[fnm] = B[fnm] + sps.diags(c) @ P.D[k][:ns, :]
        out.append(sps.hstack([B["f"], B["g"]]))
    return sps.vstack(out).tocsr()



# ---------------------------------------------------------------- square formulation: fluid Euler + 3 Einstein equations
def stepper_sq(O, dt, use=(0, 1, 5), outer_bc=("H2", None, "H0"), center_bc=True):
    """square system per step: aether rows (FE), fluid Euler rows (W, V) with the TAL force, and three of the six Einstein equations
    (default E_H0, E_H1, E_h1: Hamiltonian, radial momentum, and the h1 equation); in the E_H0 and E_h1 blocks the row at r_out is
    replaced by H2(r_out) = 0 and H0(r_out) = 0.  The other three (E_H2, E_K, E_h0) are not imposed and are monitored as the
    constraint violation."""
    al = 1.5 / dt; n = O["n"]; nb, ncol = O["nb"], O["ncol"]
    L = lambda trip: trip[0] + al * trip[1] + al ** 2 * trip[2]
    Aa, Ba, Fa, Ea, Ta = L(O["A"]), L(O["B"]), L(O["F"]), L(O["Eu"]), L(O["Tl"])
    top = sps.hstack([al ** 2 * O["M"] + O["H"], -(O["G"] @ Fa)])
    full = sps.hstack([-(Ba @ O["Pm"]), Aa]).tocsr()
    sel = np.concatenate([np.arange(i * n, (i + 1) * n) for i in use])
    blk = full[sel].tolil()
    for j, (i, bcn) in enumerate(zip(use, outer_bc)):
        if bcn is None: continue
        rrow = j * n + n - 1; blk[rrow, :] = 0; blk[rrow, nb + O["cols"][bcn][0] + n - 1] = 1.0
    eu = sps.hstack([Ta @ O["Pm"], Ea]).tolil()
    if center_bc:     # regularity at the centre (l = 1: the displacement is a uniform vector there): W'(r0) = 0, Vh(r0) = W(r0)
        ns = O["ns"]; oW = nb + O["cols"]["W"][0]; oV = nb + O["cols"]["Vh"][0]; D1 = O["D1s0"]
        eu[0, :] = 0; eu[ns, :] = 0
        for jj, w in zip(D1.indices, D1.data): eu[0, oW + jj] = w
        eu[ns, oV] = 1.0; eu[ns, oW] = -1.0
    eu = eu.tocsr()
    Mt = sps.vstack([top, blk.tocsr(), eu]).tocsr()
    rn = np.sqrt(np.asarray(Mt.multiply(Mt).sum(axis=1)).ravel()); rn[rn == 0] = 1.0; Ms = (sps.diags(1.0 / rn) @ Mt).tocsr()
    cn = np.sqrt(np.asarray(Ms.multiply(Ms).sum(axis=0)).ravel()); cn[cn == 0] = 1.0; Ac = (Ms @ sps.diags(1.0 / cn)).tocsc()
    assert Ac.shape[0] == Ac.shape[1], Ac.shape
    lu = spla.splu(Ac)
    return dict(al=al, Ac=Ac, cn=cn, rn=rn, lu=lu, sel=sel, use=use, outer_bc=outer_bc, full=full, fill=(lu.L.nnz + lu.U.nnz) / Ac.nnz, center_bc=center_bc)

def evolve_sq(P, O, sigma_ref, nsteps=None, dt_fac=0.05, span=22.0, seed=1, y_seed=0.0, use=(0, 1, 5), log=True, outer_bc=("H2", None, "H0"), center_bc=True):
    dt = dt_fac / sigma_ref; ST = stepper_sq(O, dt, use=use, outer_bc=outer_bc, center_bc=center_bc); al = ST["al"]; nb, ncol, n = O["nb"], O["ncol"], O["n"]
    A1, A2 = O["A"][1], O["A"][2]; B1, B2 = O["B"][1], O["B"][2]; F1, F2 = O["F"][1], O["F"][2]; E1, E2 = O["Eu"][1], O["Eu"][2]; T1, T2 = O["Tl"][1], O["Tl"][2]
    M = O["M"]; G = O["G"]; Pm = O["Pm"]; A0, B0 = O["A"][0], O["B"][0]
    nsteps = nsteps or int(span / (sigma_ref * dt)) + 1
    r = P.rg; R = P.R; nx = nb // 2; rng = np.random.default_rng(seed); x = np.zeros(nb)
    for kk in range(1, 7):
        a, b = rng.normal(size=2); w = np.exp(-(r[:nx] / (3 * R)) ** 2); ph = np.minimum(r[:nx] / (3 * R), 1)
        x[0::2] += a * w * np.cos(kk * np.pi * ph); x[1::2] += b * w * np.sin(kk * np.pi * ph + 0.3)
    x /= math.sqrt(x @ (M @ x)); y = y_seed * rng.normal(size=ncol)
    hx = [x.copy(), x.copy()]; hv = [np.zeros(nb), np.zeros(nb)]; hy = [y.copy(), y.copy()]; hvy = [np.zeros(ncol), np.zeros(ncol)]
    ih = int(np.argmin(np.abs(r - R / 2))); iR = int(np.argmin(np.abs(r - R))); offW = O["cols"]["W"][0]; offH0 = O["cols"]["H0"][0]
    ex = math.exp(0.5 * (P.bg["lam0"][ih] - P.bg["nu0"][ih]))
    out = {k: [] for k in ("T", "lnE", "lnq", "lnH", "cv", "cv_used", "per_unused")}; t0 = time.time()
    unused = [i for i in range(6) if i not in use]
    for st in range(nsteps):
        hX = (4 * hx[0] - hx[1]) / 3; hV = (4 * hv[0] - hv[1]) / 3; hY = (4 * hy[0] - hy[1]) / 3; hVY = (4 * hvy[0] - hvy[1]) / 3
        hXn = Pm @ hX; hVn = Pm @ hV
        rt = M @ (al ** 2 * hX + al * hV) - G @ (F1 @ (al * hY) + F2 @ (al ** 2 * hY + al * hVY))
        rfull = A1 @ (al * hY) + A2 @ (al ** 2 * hY + al * hVY) - (B1 @ (al * hXn) + B2 @ (al ** 2 * hXn + al * hVn))
        rb = rfull[ST["sel"]].copy()
        for j, bcn in enumerate(ST["outer_bc"]):
            if bcn is not None: rb[j * n + n - 1] = 0.0
        re = E1 @ (al * hY) + E2 @ (al ** 2 * hY + al * hVY) + T1 @ (al * hXn) + T2 @ (al ** 2 * hXn + al * hVn)
        if ST["center_bc"]: re[0] = 0.0; re[O["ns"]] = 0.0
        bs = np.r_[rt, rb, re] / ST["rn"]
        z = ST["lu"].solve(bs); u = z / ST["cn"]; xm = u[:nb]; ym = u[nb:]
        vx = al * (xm - hX); vy = al * (ym - hY)
        hx = [xm, hx[0]]; hv = [vx, hv[0]]; hy = [ym, hy[0]]; hvy = [vy, hvy[0]]
        # constraint monitor: all six Einstein equations with the BDF2 time derivatives of this step
        lhs = ST["full"] @ u; res = (lhs - rfull).reshape(6, n); scale = (abs(ST["full"]) @ abs(u)).reshape(6, n)
        inner = slice(1, n - 1)
        cvu = float(np.linalg.norm(res[unused][:, inner]) / max(np.linalg.norm(scale[unused][:, inner]), 1e-300))
        cvs = float(np.linalg.norm(res[list(use)][:, inner]) / max(np.linalg.norm(scale[list(use)][:, inner]), 1e-300))
        out["T"].append((st + 1) * dt); out["lnE"].append(0.5 * math.log(xm @ (M @ xm)))
        q = xm[2 * ih] - ex * vy[offW + ih]; out["lnq"].append(math.log(abs(q) + 1e-300)); out["lnH"].append(math.log(abs(ym[offH0 + iR]) + 1e-300))
        out["cv"].append(cvu); out["cv_used"].append(cvs)
        out["per_unused"].append([float(np.linalg.norm(res[i][inner]) / max(np.linalg.norm(scale[i][inner]), 1e-300)) for i in unused])
        if log and st % 100 == 0: print("step", st, "lnE %.4f cv %.2e used %.1e" % (out["lnE"][-1], cvu, cvs), round(time.time() - t0), "s", flush=True)
    T = np.array(out["T"])
    return dict(dt=dt, steps=nsteps, fill=ST["fill"], T=T, obs={"aether_energy_norm": np.array(out["lnE"]), "q_rel_velocity_R/2": np.array(out["lnq"]), "H0_at_R": np.array(out["lnH"])},
                constraint_violation=np.array(out["cv"]), used_rows_residual=np.array(out["cv_used"]), per_unused=np.array(out["per_unused"]), unused=[["H0", "H1", "H2", "K", "h0", "h1"][i] for i in unused],
                seconds=round(time.time() - t0, 1), x_last=xm, y_last=ym)

def attempts():
    """record of the coupled time-evolution attempts.  Test of the metric + fluid sector without the aether source (a static GR star
    must not grow there, apart from the secular l = 1 translation): growth rates of H0(R) and q(R/2) in the second half of each run.
    Schemes: least squares over the six Einstein equations (BDF2), the same with the fluid Euler rows, the square system fluid Euler +
    three Einstein equations (outer H2 = H0 = 0, centre regularity).  Plus the coupled H4 run with the square scheme."""
    import warnings; warnings.filterwarnings("ignore")
    import l1metric as L1, extra_checks as EC
    MS = EC.MS_(); out = []
    def rate(E):
        T = E["T"]; m = len(T); h = E["obs"]["H0_at_R"]; q = E["obs"]["q_rel_velocity_R/2"]
        f = lambda v: float(np.polyfit(T[m // 2:], v[m // 2:], 1)[0]) if np.all(np.isfinite(v)) else float("inf")
        return f(h), f(q), float(E["constraint_violation"][-1])
    for star, Ns in (("H4_c1=1e-3", (1200, 2400, 4800)), ("SLy_c1=1e-2", (2400, 4800))):
        p = CASES[star][0]
        for N in Ns:
            P = L1.Point(MS, *p, N=N); O = build(P); O["G"] = O["G"] * 0; O["B"] = tuple(b * 0 for b in O["B"])
            if star.startswith("H4"):
                for lab, kw in (("LS-BDF2, six Einstein equations", dict(euler=False)), ("LS-BDF2, six Einstein equations + fluid Euler", dict(euler=True))):
                    E = evolve(P, O, 0.01, span=0.05 * 300, y_seed=1e-3, **kw); g = rate(E)
                    out.append(dict(star=star, scheme=lab, N=N, dt_km=5.0, growth_H0_per_km=g[0], growth_q_per_km=g[1], constraint_violation_last=g[2])); print(out[-1], flush=True)
                if N <= 2400:
                    Of = dict(O); off = O["cols"]["W"][0]; mask = np.ones(O["ncol"]); mask[off:] = 0.0; Dm = sps.diags(mask)
                    Of["A"] = tuple((a @ Dm).tocsr() for a in O["A"]); E = evolve(P, Of, 0.01, span=0.05 * 300, y_seed=1e-3, euler=False); g = rate(E)
                    out.append(dict(star=star, scheme="LS-BDF2, fluid frozen (W = Vh = 0)", N=N, dt_km=5.0, growth_H0_per_km=g[0], growth_q_per_km=g[1], constraint_violation_last=g[2])); print(out[-1], flush=True)
            for use in ((0, 2, 5), (0, 1, 5)):
                for dt in ((0.6, 2.0) if star.startswith("SLy") else (2.0, 5.0)):
                    E = evolve_sq(P, O, 0.05 / dt, dt_fac=0.05, span=0.05 * 200, y_seed=1e-3, use=use, log=False, outer_bc=("H2", None, "H0")); g = rate(E)
                    out.append(dict(star=star, scheme="square BDF2: fluid Euler + E_" + ", E_".join(["H0", "H1", "H2", "K", "h0", "h1"][i] for i in use), N=N, dt_km=dt,
                                    growth_H0_per_km=g[0], growth_q_per_km=g[1], constraint_violation_last=g[2])); print(out[-1], flush=True)
    # coupled run (aether on), H4 c1=1e-3, N = 2400, square scheme E_H0, E_H2, E_h1
    P = L1.Point(MS, *CASES["H4_c1=1e-3"][0], N=2400); O = build(P)
    s0 = math.sqrt(-P.s2_0); d0 = P.dshift(s0)[0]; s1 = math.sqrt(s0 ** 2 + d0); d1 = P.dshift(s1)[0]; sc = math.sqrt(s0 ** 2 + d1)
    E = evolve_sq(P, O, sc, use=(0, 2, 5), log=False, outer_bc=("H2", None, "H0"))
    cpl = dict(star="H4_c1=1e-3", N=2400, sigma_frozen=s0, sigma_coupled_laplace=sc, dt=E["dt"], fits={k: fit(E["T"], v, E["dt"], sc) for k, v in E["obs"].items()},
               constraint_violation_max_after_half=float(np.max(E["constraint_violation"][len(E["T"]) // 2:])))
    D = load(); D["attempts_no_aether"] = out; D["coupled_H4_N2400_square"] = cpl
    D["sigma_reference_per_km"] = {"H4_c1=1e-3": 0.01205, "SLy_c1=1e-2": 0.0887}; D.pop("attempts_no_aether_H4", None); save(D)
    print("coupled H4", {k: v["max_abs_rel_to_s_coupled"] for k, v in cpl["fits"].items()}, flush=True)

if __name__ == "__main__":
    if "--attempts" in sys.argv: attempts(); sys.exit(0)
    if "--check-attempts" in sys.argv or "--check" in sys.argv:
        import warnings; warnings.filterwarnings("ignore")
        import l1metric as L1, extra_checks as EC
        D = load(); ref = [a for a in D["attempts_no_aether"] if a["star"].startswith("H4") and a["N"] == 1200 and a["scheme"].startswith("square") and "E_H0, E_H2, E_h1" in a["scheme"] and a["dt_km"] == 5.0][0]
        MS = EC.MS_(); P = L1.Point(MS, *CASES["H4_c1=1e-3"][0], N=1200); O = build(P); O["G"] = O["G"] * 0; O["B"] = tuple(b * 0 for b in O["B"])
        E = evolve_sq(P, O, 0.01, dt_fac=0.05, span=0.05 * 200, y_seed=1e-3, use=(0, 2, 5), log=False, outer_bc=("H2", None, "H0"))
        T = E["T"]; m = len(T); g = float(np.polyfit(T[m // 2:], E["obs"]["H0_at_R"][m // 2:], 1)[0])
        ok = abs(g / ref["growth_H0_per_km"] - 1) < 1e-6; print("coupled_td check", "PASS" if ok else "FAIL", g, ref["growth_H0_per_km"]); sys.exit(0 if ok else 1)
    print("usage: coupled_td.py --attempts | --check (= --check-attempts)"); sys.exit(2)
