#!/usr/bin/env python3
"""coupled_mol.py - coupled metric-fluid-aether time evolution of the l = 1 polar system, constrained formulation (written for this study).
Formulation (all operators from the same action as l1metric: E_X from derive_l1_metric, fluid Euler from derive_fluid_euler, aether
and TAL from L11):  unknowns aether x = (f, g) (finite elements), metric H0, H1, H2 and fluid W, Vh (finite differences), gauge
K = h0 = h1 = 0.  For l = 1 there is no radiative metric degree of freedom: the metric is fixed by the constraint equations
E_H0 (Hamiltonian; H2' with W, W', Vh), E_H1 (radial momentum; H1 from d_t H2, d_t W) and E_h1 (H0' from d_t H1, H2), while the
fluid carries its own inertia through the relativistic Euler equations (radial and angular) with the TAL force, and the aether
through M x_tt + H x = kappa^-1 P^T W_q F[y].  The remaining Einstein equations E_H2, E_K, E_h0 are not imposed and are the monitored
constraint violation (they follow from the Bianchi identity in the continuum).
Boundary conditions:  H2(r_out) = H0(r_out) = 0; centre regularity of the l = 1 displacement (a uniform vector at r = 0, so W and
Vh are even in r): W'(r0) = Vh'(r0) = 0.  The earlier square scheme (coupled_td.py) imposed Vh(r0) = W(r0) instead; the spectrum of
the discrete no-aether pencil shows that this condition creates one real spurious eigenvalue localised at the innermost fluid node
(H4: s = 2.4e-2 at N = 200, 2.6e-2 at N = 300 km^-1), the source of the spurious growth recorded there (see --spectrum).
Time discretisation: the system is a differential-algebraic one (the constraint rows contain no second time derivatives, so an
explicit Runge-Kutta method of lines does not apply without an index reduction); BDF2 (A-stable, with z -> 0 for |s dt| -> inf,
so the infinite eigenvalues of the algebraic part are annihilated) with one sparse LU per run.  The BDF2 factor z per step maps to
s = (3 - 4/z + 1/z^2) / (2 dt).
Tests:  (a) aether off (G = B = T = 0): metric + fluid from a smooth random fluid seed must not grow, for every N and dt;
(b) aether on: fitted growth rate of gauge-invariant q = f - e^{(lam-nu)/2} W_t at R/2 (and of the aether norm, H0(R)) against the
Laplace-domain s_coupled of l1metric at the same N, for several N and dt.
Results: results/coupled_mol.json.  --check reruns the H4 N = 1200 no-aether case and compares.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time, warnings
sys.dont_write_bytecode = True
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spla
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
OUT = os.path.join(TOP, "results", "coupled_mol.json")
CASES = {"SLy_c1=1e-2": ("SLy", 1.4, 1e-2, 2e-7, 2e-7), "H4_c1=1e-3": ("H4", 1.4, 1e-3, 2e-7, 2e-7)}
USE = (0, 1, 5)   # E_H0, E_H1, E_h1

def load(): return json.load(open(OUT)) if os.path.exists(OUT) else {}
def save(D): json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)

def dl_mat(P, sv, cols, ncol, bg):
    import coupled_td as CT
    tab, fn, names = CT.euler_ops(); ns = P.ns; Dl = sps.csr_matrix((ns, ncol))
    for key in tab["DeltaEps"]: Dl = Dl + sps.diags(CT.euler_coef(P, bg, "DeltaEps", key, sv)[:ns]) @ CT._fieldmat(P, cols, ncol, *key)
    return Dl.tocsr()

SURF = os.environ.get("TAL_SURF", "dp"); UD = os.environ.get("TAL_UD", "0") == "1"   # one-sided variant (tested, rejected: centre-localised real modes, see progress.md)

def d1_onesided(tg, rg, mode):
    """second-order three-point one-sided first derivative d/dr on the (log) grid: mode 'b' backward, 'f' forward"""
    n = tg.size; D = sps.lil_matrix((n, n))
    for i in range(n):
        if mode == "b": idx = [i - 2, i - 1, i] if i >= 2 else [0, 1, 2]
        else: idx = [i, i + 1, i + 2] if i <= n - 3 else [n - 3, n - 2, n - 1]
        x = tg[idx] - tg[i]; V = np.vander(x, 3, increasing=True); w = np.linalg.solve(V.T, np.eye(3)); D[i, idx] = w[:, 1]
    return (sps.diags(1.0 / rg) @ D.tocsr()).tocsr()

def euler_mat_ud(P, sv, cols, ncol, bg, Db, Df):
    """fluid Euler rows as coupled_td.euler_mat, but W' inside Delta eps by the backward and the pressure gradient (Pd)' by the forward
    three-point stencil: the composite acoustic operator is then D_f c D_b (D_f ~ -D_b^T), which has no odd-even null space; the
    centred-centred composite of coupled_td has one (checkerboard W, zero frequency), whose discrete splitting gave real s > 0"""
    import coupled_td as CT
    tab, fn, names = CT.euler_ops(); n, ns = P.nH, P.ns
    def fm(fnm, k):
        if (fnm, k) == ("W", 1):
            off, m = cols["W"]; return sps.hstack([sps.csr_matrix((ns, off)), Db, sps.csr_matrix((ns, ncol - off - m))]).tocsr()
        return CT._fieldmat(P, cols, ncol, fnm, k)
    Dl = sps.csr_matrix((ns, ncol))
    for key in tab["DeltaEps"]: Dl = Dl + sps.diags(CT.euler_coef(P, bg, "DeltaEps", key, sv)[:ns]) @ fm(*key)
    Wm = fm("W", 0)
    Dem = Dl - sps.diags(bg["eps1"][:ns]) @ Wm; Pdm = sps.diags(bg["cs20"][:ns]) @ Dl - sps.diags(bg["p1"][:ns]) @ Wm
    aux = {("De", 0): Dem, ("Pd", 0): Pdm, ("Pd", 1): (Df @ Pdm).tocsr()}
    out = []
    for nm in ("Eu_W", "Eu_V"):
        Fm = sps.csr_matrix((ns, ncol))
        for key in tab[nm]:
            Fm = Fm + sps.diags(CT.euler_coef(P, bg, nm, key, sv)[:ns]) @ (aux[key] if key[0] in ("De", "Pd") else fm(*key))
        out.append(Fm.tocsr())
    return sps.vstack(out).tocsr(), Dl.tocsr()

UPC = os.environ.get("TAL_UPC", "1") == "1"

def eq_block(P, X, sv, cols, ncol, Dover):
    """rows of Einstein equation E_X at all nodes, with the d/dr of selected metric functions replaced (Dover[(field, 1)])"""
    n, ns = P.nH, P.ns; Bl = sps.csr_matrix((n, ncol))
    for (fnm, k), _ in P.MS.tab["E_" + X].items():
        c = P.MS.coef("E_" + X, (fnm, k), P.rg, sv, P.bg, P.cpl, P.kT); off, m = cols[fnm]
        if fnm in ("W", "Vh"): Cm = sps.vstack([sps.diags(c[:ns]) @ P.Ds[k], sps.csr_matrix((n - ns, ns))])
        else: Cm = sps.diags(c) @ Dover.get((fnm, k), P.D[k])
        Bl = Bl + sps.hstack([sps.csr_matrix((n, off)), Cm, sps.csr_matrix((n, ncol - off - m))]).tocsr()
    return Bl.tocsr()

CREG = float(os.environ.get("TAL_CREG", "0"))   # 0.01 tested, see progress.md 22:58

def fix_first_node(P):
    """the background derivatives of l1metric.background at the first node are one-sided (nu'', lam'', eps' halved, cs2 = p'/eps'
    doubled).  Regular centre: nu' = nu2_c r, lam' = lam2_c r to O(r^3), so nu'' = nu'/r, lam'' = lam'/r there; cs2 from the next
    node and eps' = p'/cs2 (hydrostatic p' exact)."""
    bg = P.bg; r0 = P.rg[0]
    bg["nu2"][0] = bg["nu1"][0] / r0; bg["lam2"][0] = bg["lam1"][0] / r0
    bg["cs20"][0] = bg["cs20"][1]; bg["eps1"][0] = bg["p1"][0] / bg["cs20"][0]

FIX0 = os.environ.get("TAL_FIX0", "1") == "1"

def regularise_centre(P, rc=CREG):
    """background at the centre: the finite-difference eps' of l1metric.background is one-sided at the first node (half the value, so
    cs2 = p'/eps' doubles there) and p'/eps' carries interpolation noise where both vanish like r.  For r < rc R the sound speed is set
    to its value at rc R (the core is homogeneous to O(r^2)) and eps' = p'/cs2 with the exact hydrostatic p' = -(eps + p) nu'/2"""
    if rc <= 0: return
    bg = P.bg; r = P.rg; i0 = int(np.searchsorted(r, rc * P.R)); c = bg["cs20"][i0]
    bg["cs20"][:i0] = c; bg["eps1"][:i0] = bg["p1"][:i0] / c

ADJ = os.environ.get("TAL_ADJ", "0") == "1"   # adjoint force: tested (adjoint_attempt), not adopted, see progress.md

def adjoint_force(P, O):
    """force of the metric and fluid on the aether as the exact discrete adjoint of the aether source in the metric equations
    (S_H0, S_H1, S_H2) and of the TAL force on the fluid (T_W, T_V), with the same nodal trapezoid quadrature:
        F_k[:, X] = (-1)^k Wq^-1 S_k[X]^T W_n / (16 pi),  F_k[:, W] = (-1)^k Wq^-1 T_k[W]^T W_s,  F_k[:, Vh] = (-1)^k Wq^-1 T_k[V]^T W_s / r.
    The continuum relation <x, F(s) y> = sum_X <y_X, S_X(-s) x>/(16 pi) + <W, T_W(-s) x> + <Vh/r, T_V(-s) x> (one action L11) was
    verified numerically with smooth fields (ratios +1 for k = 0, 2 and -1 for k = 1, to 1e-3; work/adj_test.py); the separately
    discretised F of coupled_td satisfies it only to that accuracy for smooth fields and not at the grid scale."""
    n, ns = O["n"], O["ns"]; r = P.rg; cols = O["cols"]; ncol = O["ncol"]
    wn = np.zeros(n); dr = np.diff(r); wn[:-1] += 0.5 * dr; wn[1:] += 0.5 * dr
    ws = np.zeros(ns); d2 = np.diff(r[:ns]); ws[:-1] += 0.5 * d2; ws[1:] += 0.5 * d2
    Wi = sps.diags(1.0 / np.r_[wn, wn]); Fn = []
    for k in range(3):
        sg = (-1.0) ** k; B = O["B"][k]; T = O["Tl"][k]; blocks = {}
        for i, X in enumerate(("H0", "H1", "H2")): blocks[X] = sg * (Wi @ B[i * n:(i + 1) * n].T @ sps.diags(wn)) / (16 * math.pi)
        blocks["W"] = sg * (Wi @ T[:ns].T @ sps.diags(ws)); blocks["Vh"] = sg * (Wi @ T[ns:2 * ns].T @ sps.diags(ws / r[:ns]))
        Fn.append(sps.hstack([blocks[X] for X in ("H0", "H1", "H2", "W", "Vh")]).tocsr())
    assert all(cols[X][0] == o for X, o in zip(("H0", "H1", "H2", "W", "Vh"), (0, n, 2 * n, 3 * n, 3 * n + ns)))
    O["F_separate"] = O["F"]; O["F"] = tuple(Fn)

def point(star, N):
    import l1metric as L1, extra_checks as EC, coupled_td as CT
    P = L1.Point(EC.MS_(), *CASES[star], N=N); regularise_centre(P)
    if FIX0: fix_first_node(P)
    O = CT.build(P)
    bg = CT.euler_bg(P); O["Dl"] = CT.split3(lambda s: dl_mat(P, s, O["cols"], O["ncol"], bg))
    D1 = P.Ds[1][0].tocsr(); ns_ = P.ns; oW_, oV_ = O["cols"]["W"][0], O["cols"]["Vh"][0]
    O["eu_bc"] = [(0, [(oW_ + j, w) for j, w in zip(D1.indices, D1.data)]), (ns_, [(oV_ + j, w) for j, w in zip(D1.indices, D1.data)])]
    O["nW"] = ns_; O["rW"] = P.rg[:ns_]
    O["bc"] = [(0, "H2", -1), (2, "H0", -1)]       # (block in USE, field, node): row replaced by field(node) = 0
    if UPC:     # the first-order constraint ODEs integrated one-sidedly: E_H0 (H2') outward from the centre, E_h1 (H0') inward from r_out
        n = P.nH; Db = d1_onesided(P.tg, P.rg, "b"); Df = d1_onesided(P.tg, P.rg, "f"); A = [a.tolil() for a in O["A"]]
        for i, X, Dov in ((0, "H0", {("H2", 1): Db}), (5, "h1", {("H0", 1): Df})):
            tr = CT.split3(lambda s: eq_block(P, X, s, O["cols"], O["ncol"], Dov))
            for k in range(3): A[k][i * n:(i + 1) * n, :] = tr[k]
        O["A"] = tuple(a.tocsr() for a in A); O["bc"] = [(0, "H2", 0), (2, "H0", -1)]
    if ADJ: adjoint_force(P, O)
    if STAG: staggerize(P, O)
    if REG: regularize(P, O)
    if STAG and CORE > 0: core_regular(P, O)
    if STAG and CMC: cm_condition(P, O)
    if UD:
        ns = P.ns; Db = d1_onesided(P.tg[:ns], P.rg[:ns], "b"); Df = d1_onesided(P.tg[:ns], P.rg[:ns], "f")
        if os.environ.get("TAL_SWAP") == "1": Db, Df = Df, Db
        O["Eu"] = CT.split3(lambda s: euler_mat_ud(P, s, O["cols"], O["ncol"], bg, Db, Df)[0])
        O["Dl"] = CT.split3(lambda s: euler_mat_ud(P, s, O["cols"], O["ncol"], bg, Db, Df)[1])
    if SURF == "dp" and not STAG:     # surface: Delta p = cs2 Delta eps = 0 at the last fluid node, in place of the radial Euler row
        ns = O["ns"]; Eu = []
        for k in range(3):
            e = O["Eu"][k].tolil(); e[ns - 1, :] = O["Dl"][k][ns - 1, :]; Eu.append(e.tocsr())
        O["Eu"] = tuple(Eu)
        Tl = []
        for k in range(3):
            tm = O["Tl"][k].tolil(); tm[ns - 1, :] = 0; Tl.append(tm.tocsr())
        O["Tl"] = tuple(Tl)
    return P, O

def stepper(O, dt, aether=True):
    al = 1.5 / dt; n = O["n"]; ns = O["ns"]; nb, ncol = O["nb"], O["ncol"]
    L = lambda trip: trip[0] + al * trip[1] + al ** 2 * trip[2]
    Aa, Ba, Fa, Ea, Ta = L(O["A"]), L(O["B"]), L(O["F"]), L(O["Eu"]), L(O["Tl"])
    g = 1.0 if aether else 0.0
    top = sps.hstack([al ** 2 * O["M"] + O["H"], -g * (O["G"] @ Fa)])
    full = sps.hstack([-g * (Ba @ O["Pm"]), Aa]).tocsr()
    sel = np.concatenate([np.arange(i * n, (i + 1) * n) for i in USE])
    blk = full[sel].tolil()
    for bc in O["bc"]:
        j, bcn, node = bc[:3]; ent = bc[3] if len(bc) > 3 else [(node % n, 1.0)]
        nd = node % n; rr = j * n + nd; blk[rr, :] = 0
        for c_, w in ent: blk[rr, nb + O["cols"][bcn][0] + c_ % n] = w
    eu = sps.hstack([g * (Ta @ O["Pm"]), Ea]).tolil()
    for row, ent in O["eu_bc"]:
        eu[row, :] = 0
        for c_, w in ent: eu[row, nb + c_] = w
    Mt = sps.vstack([top, blk.tocsr(), eu.tocsr()]).tocsr()
    if "cm_c" in O:
        b = np.r_[np.zeros(nb), O["cm_b"]]; c = np.r_[np.zeros(nb), O["cm_c"]]
        Mt = sps.bmat([[Mt, sps.csr_matrix(b[:, None])], [sps.csr_matrix(c[None, :]), sps.csr_matrix((1, 1))]], format="csr")
    rn = np.sqrt(np.asarray(Mt.multiply(Mt).sum(axis=1)).ravel()); rn[rn == 0] = 1.0; Ms = (sps.diags(1.0 / rn) @ Mt).tocsr()
    cn = np.sqrt(np.asarray(Ms.multiply(Ms).sum(axis=0)).ravel()); cn[cn == 0] = 1.0; Ac = (Ms @ sps.diags(1.0 / cn)).tocsc()
    assert Ac.shape[0] == Ac.shape[1], Ac.shape
    return dict(al=al, lu=spla.splu(Ac), cn=cn, rn=rn, sel=sel, full=full, g=g)

def seed_fields(P, O, seed):
    r = P.rg; R = P.R; nb, ncol = O["nb"], O["ncol"]; nx = nb // 2; rng = np.random.default_rng(seed); x = np.zeros(nb); y = np.zeros(ncol)
    for kk in range(1, 7):
        a, b = rng.normal(size=2); w = np.exp(-(r[:nx] / (3 * R)) ** 2); ph = np.minimum(r[:nx] / (3 * R), 1)
        x[0::2] += a * w * np.cos(kk * np.pi * ph); x[1::2] += b * w * np.sin(kk * np.pi * ph + 0.3)
    x /= math.sqrt(x @ (O["M"] @ x))
    rs = r[:O["ns"]] / R; oW = O["cols"]["W"][0]; oV = O["cols"]["Vh"][0]
    for kk in range(4):     # smooth fluid seed, even at the centre
        a, b = rng.normal(size=2); y[oW:oW + O["nW"]] += a * np.cos((kk + 0.5) * np.pi * (O["rW"] / R) ** 2); y[oV:oV + O["ns"]] += b * np.cos((kk + 0.5) * np.pi * rs ** 2)
    return x, y

def evolve(P, O, dt, nsteps, aether=True, seed=1, fluid_seed=1.0, log_every=0):
    ST = stepper(O, dt, aether); al = ST["al"]; g = ST["g"]; nb, ncol, n, ns = O["nb"], O["ncol"], O["n"], O["ns"]
    A1, A2 = O["A"][1], O["A"][2]; B1, B2 = O["B"][1], O["B"][2]; F1, F2 = O["F"][1], O["F"][2]; E1, E2 = O["Eu"][1], O["Eu"][2]; T1, T2 = O["Tl"][1], O["Tl"][2]
    M = O["M"]; G = O["G"]; Pm = O["Pm"]
    x, y = seed_fields(P, O, seed); y = fluid_seed * y
    if not aether: x = np.zeros(nb)
    hx = [x.copy(), x.copy()]; hv = [np.zeros(nb)] * 2; hy = [y.copy(), y.copy()]; hvy = [np.zeros(ncol)] * 2
    r = P.rg; R = P.R; ih = int(np.argmin(np.abs(r - R / 2))); iR = int(np.argmin(np.abs(r - R)))
    co = O.get("cols_old", O["cols"]); oW = co["W"][0]; oV = co["Vh"][0]; oH0 = co["H0"][0]; Tm = O.get("Tm")
    ex = math.exp(0.5 * (P.bg["lam0"][ih] - P.bg["nu0"][ih]))
    wq = np.zeros(ns); dr = np.diff(r[:ns]); wq[:-1] += 0.5 * dr; wq[1:] += 0.5 * dr; rho = (P.bg["eps0"][:ns] + P.bg["p0"][:ns]) * r[:ns] ** 2 * wq
    cv_each = []; out = {k: [] for k in ("lnE", "lnq", "lnH", "lnF", "cv")}; unused = [i for i in range(6) if i not in USE]; t0 = time.time()
    for st in range(nsteps):
        hX = (4 * hx[0] - hx[1]) / 3; hV = (4 * hv[0] - hv[1]) / 3; hY = (4 * hy[0] - hy[1]) / 3; hVY = (4 * hvy[0] - hvy[1]) / 3
        hXn = Pm @ hX; hVn = Pm @ hV
        rt = M @ (al ** 2 * hX + al * hV) - g * (G @ (F1 @ (al * hY) + F2 @ (al ** 2 * hY + al * hVY)))
        rfull = A1 @ (al * hY) + A2 @ (al ** 2 * hY + al * hVY) - g * (B1 @ (al * hXn) + B2 @ (al ** 2 * hXn + al * hVn))
        rb = rfull[ST["sel"]].copy()
        for bc in O["bc"]: rb[bc[0] * n + bc[2] % n] = 0.0
        re = E1 @ (al * hY) + E2 @ (al ** 2 * hY + al * hVY) + g * (T1 @ (al * hXn) + T2 @ (al ** 2 * hXn + al * hVn)); re[[row for row, _ in O["eu_bc"]]] = 0.0
        rhs = np.r_[rt, rb, re, 0.0] if "cm_c" in O else np.r_[rt, rb, re]
        z = ST["lu"].solve(rhs / ST["rn"]); u = (z / ST["cn"])[:nb + ncol]; xm = u[:nb]; ym = u[nb:]
        vx = al * (xm - hX); vy = al * (ym - hY)
        hx = [xm, hx[0]]; hv = [vx, hv[0]]; hy = [ym, hy[0]]; hvy = [vy, hvy[0]]
        res = (ST["full"] @ u - rfull).reshape(6, n); sc = (abs(ST["full"]) @ abs(u)).reshape(6, n); inner = slice(1, n - 1)
        out["cv"].append(float(np.linalg.norm(res[unused][:, inner]) / max(np.linalg.norm(sc[unused][:, inner]), 1e-300)))
        cv_each.append([float(np.linalg.norm(res[i_, inner]) / max(np.linalg.norm(sc[i_, inner]), 1e-300)) for i_ in unused])
        if Tm is not None: ym, vy = Tm @ ym, Tm @ vy        # nodal (old-layout) values for the diagnostics only
        Wn = ym[oW:oW + ns]; Vn = ym[oV:oV + ns]; Wt = vy[oW:oW + ns]; Vt = vy[oV:oV + ns]
        out["lnF"].append(0.5 * math.log(float(rho @ (Wn ** 2 + Vn ** 2 + Wt ** 2 / max(al, 1e-30) ** 0 * 0 + 0)) + 1e-300))
        out["lnE"].append(0.5 * math.log(max(float(xm @ (M @ xm)), 1e-300)))
        q = xm[2 * ih] - ex * vy[oW + ih]; out["lnq"].append(math.log(abs(q) + 1e-300)); out["lnH"].append(math.log(abs(ym[oH0 + iR]) + 1e-300))
        if log_every and st % log_every == 0: print("  step", st, "lnF %.3f lnE %.3f cv %.1e" % (out["lnF"][-1], out["lnE"][-1], out["cv"][-1]), round(time.time() - t0), "s", flush=True)
    T = dt * np.arange(1, nsteps + 1)
    return dict(dt=dt, T=T, obs={k: np.array(v) for k, v in out.items() if k != "cv"}, cv=np.array(out["cv"]), cv_each=np.array(cv_each), unused=unused, seconds=round(time.time() - t0, 1), x_last=xm, y_last=ym, vy_last=vy)

def bdf2_s(slope, dt):
    z = math.exp(slope * dt); return (3 - 4 / z + 1 / z ** 2) / (2 * dt)

def rate(T, v, dt, a=0.5, b=1.0):
    m = len(T); i, j = int(a * m), int(b * m); return bdf2_s(float(np.polyfit(T[i:j], v[i:j], 1)[0]), dt)

def s_coupled(P):
    s0 = math.sqrt(-P.s2_0); d0 = P.dshift(s0)[0]; s1 = math.sqrt(s0 ** 2 + d0); d1 = P.dshift(s1)[0]; return s0, math.sqrt(s0 ** 2 + d1)


def pencil(O, aether=False):
    """Q0 + s Q1 + s^2 Q2 of the square system (same rows and boundary conditions as stepper)"""
    n = O["n"]; ns = O["ns"]; nb, ncol = O["nb"], O["ncol"]; g = 1.0 if aether else 0.0
    sel = np.concatenate([np.arange(i * n, (i + 1) * n) for i in USE]); Q = []
    Mk = [O["H"], sps.csr_matrix(O["M"].shape), O["M"]]
    for k in range(3):
        top = sps.hstack([Mk[k], -g * (O["G"] @ O["F"][k])])
        blk = sps.hstack([-g * (O["B"][k] @ O["Pm"]), O["A"][k]]).tocsr()[sel].tolil()
        for bc in O["bc"]:
            j, bcn, node = bc[:3]; ent = bc[3] if len(bc) > 3 else [(node % n, 1.0)]
            nd = node % n; rr = j * n + nd; blk[rr, :] = 0
            if k == 0:
                for c_, w in ent: blk[rr, nb + O["cols"][bcn][0] + c_ % n] = w
        eu = sps.hstack([g * (O["Tl"][k] @ O["Pm"]), O["Eu"][k]]).tolil()
        for row, ent in O["eu_bc"]:
            eu[row, :] = 0
            if k == 0:
                for c_, w in ent: eu[row, nb + c_] = w
        Q.append(sps.vstack([top, blk.tocsr(), eu.tocsr()]).tocsr())
    if not aether:     # drop the (decoupled) aether block
        Q = [q[nb:, nb:].tocsr() for q in Q]
    if "cm_c" in O:    # centre-of-mass condition (Lagrange multiplier, attempt 6)
        o = 0 if not aether else nb; b = np.r_[np.zeros(o), O["cm_b"]]; c = np.r_[np.zeros(o), O["cm_c"]]
        Q = [sps.bmat([[q, sps.csr_matrix(b[:, None]) if k == 0 else None], [sps.csr_matrix(c[None, :]) if k == 0 else None, sps.csr_matrix((1, 1))]], format="csr") for k, q in enumerate(Q)]
    return Q

def eig_near(Q, target, k=6):
    m = Q[0].shape[0]; I = sps.identity(m, format="csr"); Z = sps.csr_matrix((m, m))
    A = sps.bmat([[Z, I], [-Q[0], -Q[1]]], format="csc"); B = sps.bmat([[I, Z], [Z, Q[2]]], format="csc")
    lu = spla.splu((A - target * B).tocsc())
    op = spla.LinearOperator(A.shape, matvec=lambda v: lu.solve(B @ v), dtype=complex if np.iscomplexobj(target) else float)
    mu, V = spla.eigs(op, k=k, which="LM", v0=np.random.default_rng(20261216).normal(size=A.shape[0]))   # fixed start vector: reproducible
    return target + 1.0 / mu, V[:m]



def late_fit(T, v, frac=0.5):
    """ln-amplitude fit a + p ln t + s t over the last part (secular translation/boost of l = 1 is polynomial in t, not exponential)"""
    m = len(T); i = int((1 - frac) * m); A = np.c_[np.ones(m - i), np.log(T[i:]), T[i:]]
    c = np.linalg.lstsq(A, v[i:], rcond=None)[0]; return float(c[1]), float(c[2])

def top_eigs(O, targets=(0.003, 0.02), k=8):
    Q = pencil(O); out = []
    for tg in targets:
        try:
            s, V = eig_near(Q, tg, k=k); out += [complex(z) for z in s]
        except Exception as e: out.append(complex("nan"))
    out = sorted(out, key=lambda z: -z.real if np.isfinite(z.real) else 1e9); return [[z.real, z.imag] for z in out[:4]]

def run_noaether(D, star, N, dts=(5.0, 2.0), span=4000.0, eig=True):
    P, O = point(star, N); key = "noaether/%s/N=%d" % (star, N)
    if key in D: return
    o = dict(N=N, runs=[])
    for dt in dts:
        E = evolve(P, O, dt, int(span / dt), aether=False); T = E["T"]
        rr = dict(dt=dt, steps=len(T), seconds=E["seconds"], cv_median=float(np.median(E["cv"])), cv_last=float(E["cv"][-1]))
        for nm in ("lnF", "lnH"):
            v = E["obs"][nm]; p_, s_ = late_fit(T, v)
            rr[nm] = dict(rate_late_half=rate(T, v, dt), rate_last_quarter=rate(T, v, dt, 0.75), power_t=p_, exp_rate=s_, growth_total=float(v[-1] - v[0]), max_rise=float(v.max() - v[0]))
        o["runs"].append(rr); print(key, json.dumps(rr), flush=True)
    if eig: o["top_eigs_no_aether"] = top_eigs(O); print(key, "eigs", o["top_eigs_no_aether"], flush=True)
    D[key] = o; save(D)

def run_coupled(D, star, N, dfacs=(0.05, 0.025), span=40.0):
    key = "coupled/%s/N=%d" % (star, N)
    if key in D: return
    P, O = point(star, N); s0, sc = s_coupled(P); o = dict(N=N, sigma_frozen=s0, s_coupled_laplace=sc, runs=[])
    try:
        Q = pencil(O, aether=True); s, V = eig_near(Q, sc, k=4); i = int(np.argmin(np.abs(s - sc))); o["pencil_eig_near_s_coupled"] = [float(s[i].real), float(s[i].imag)]
    except Exception as e: o["pencil_eig_near_s_coupled"] = None
    for f in dfacs:
        dt = f / sc; E = evolve(P, O, dt, int(span / f) + 1, aether=True, fluid_seed=0.0); T = E["T"]; m = len(T)
        rr = dict(dt=dt, steps=m, seconds=E["seconds"], cv_median_last_quarter=float(np.median(E["cv"][3 * m // 4:])), cv_max_last_quarter=float(E["cv"][3 * m // 4:].max()),
                  cv_max=float(E["cv"].max()))
        for nm, v in E["obs"].items():
            w = max(int(0.05 * m), 5); loc = np.array([bdf2_s(np.polyfit(T[i:i + w], v[i:i + w], 1)[0], dt) for i in range(0, m - w, max(w // 5, 1))])
            bad = np.where(np.abs(loc / loc[-1] - 1) > 1e-3)[0]; te = float((bad[-1] + 1) * max(w // 5, 1) * dt / T[-1]) if bad.size else 0.0
            win = [rate(T, v, dt, a, a + 0.1) for a in (0.7, 0.8, 0.9)]
            rr[nm] = dict(transient_end_frac=te, windows=win, rate=float(np.mean(win)), spread=float(max(win) - min(win)), rel_to_s_coupled=float(np.mean(win) / sc - 1))
        o["runs"].append(rr); print(key, json.dumps({k: (v if not isinstance(v, dict) else [round(v["rel_to_s_coupled"], 8), round(v["transient_end_frac"], 2)]) for k, v in rr.items()}), flush=True)
    D[key] = o; save(D)

def adjoint_attempt(D):
    """the coupled runs with the adjoint force (adjoint_force) at H4 N = 2400 and 9600, dt = 0.05/s and 0.025/s, plus the coupled eigenvalue"""
    if "adjoint_attempt" in D: return
    out = {}
    for N in (2400, 9600):
        P, O = point("H4_c1=1e-3", N); adjoint_force(P, O); s0, sc = s_coupled(P)
        Q = pencil(O, aether=True); s, V = eig_near(Q, sc, k=4); i = int(np.argmin(np.abs(s - sc)))
        o = dict(sigma_frozen=s0, s_coupled_laplace=sc, pencil_eig_near_s_coupled=float(s[i].real), runs=[])
        for f in (0.05, 0.025):
            dt = f / sc; E = evolve(P, O, dt, int(40 / f) + 1, aether=True, fluid_seed=0.0); T = E["T"]; m = len(T)
            o["runs"].append(dict(dt=dt, cv_median_last_quarter=float(np.median(E["cv"][3 * m // 4:])),
                                  rel_to_s_coupled={k: float(rate(T, v, dt, 0.8, 1.0) / sc - 1) for k, v in E["obs"].items()}))
        out["H4_c1=1e-3/N=%d" % N] = o; print("adjoint", N, json.dumps(o), flush=True)
    D["adjoint_attempt"] = out; save(D)

def campaign():
    import warnings; warnings.filterwarnings("ignore")
    D = load()
    for star in ("H4_c1=1e-3", "SLy_c1=1e-2"):
        for N in (1200, 2400, 4800): run_noaether(D, star, N)
    for N in (2400, 4800, 9600): run_coupled(D, "H4_c1=1e-3", N)
    for N in (4800, 9600, 19200): run_coupled(D, "SLy_c1=1e-2", N)
    for star in ("H4_c1=1e-3", "SLy_c1=1e-2"): run_noaether(D, star, 9600, dts=(5.0,), span=3000.0, eig=False)
    print("campaign done", flush=True)


# ---------------------------------------------------------------- staggered fluid (third attempt)
STAG = os.environ.get("TAL_STAG", "1") == "1"

def staggerize(P, O):
    """Fluid on a staggered (MAC-type) grid built as a summation-by-parts pair.
    Unknowns: H0, H1, H2 at all nodes; W at the ns faces (t_{i+1/2} = (t_i + t_{i+1})/2 for i < ns-1, and the last face between the
    outermost fluid node and the surface R, where the free-surface condition Delta p_L = 0 gives the ghost h(R) = nu1(R)/2 W); Vh and h = Pd/(eps+p) at the nodes.
    Continuum (barotropic background, p1 = cs20 eps1):  h = -cs2 Div + nu1/2 W + cs2 c_H2 H2/(eps+p),  Div = (bW)'/b - 2Vh/r,
    and with B = (eps+p) r^2 e^{(lam+nu)/2}:  (B W)' - 2 B Vh / r = -B (h_fluid)/cs2  (exact identity).
    Discrete:  E_i = [(B W)_{i+1/2} - (B W)_{i-1/2}] / w_i - 2 B_i Vh_i / r_i,  h_i = -(cs2_i/B_i) E_i + (H2 term),
    radial Euler at the faces with the compact difference (h_{i+1} - h_i)/dr_f, angular Euler at the nodes.
    With the face weight B_f dr_f / a_f and node weight w_i the fluid operator is symmetric and its quadratic form is
    -sum w_i B_i h_i^2/cs2_i <= 0: no growing fluid mode and no odd-even null space by construction (D_+ and D_- are exact adjoints).
    Centre: zero flux at r = 0 and w_0 chosen so that the l = 1 translation W = Vh = const is reproduced.
    All metric/aether operators are composed with the face->node map Tm (node value = mean of the two adjacent faces)."""
    import coupled_td as CT
    n, ns = O["n"], O["ns"]; r = P.rg[:ns]; t = P.tg[:ns]; R = P.R; bg = P.bg
    oc = O["cols"]; ncol = O["ncol"]
    assert oc == {"H0": (0, n), "H1": (n, n), "H2": (2 * n, n), "W": (3 * n, ns), "Vh": (3 * n + ns, ns)}, oc
    assert R > r[-1]
    O["cols_old"] = dict(oc); cols = oc
    assert np.max(np.abs(bg["cs20"][:ns] * bg["eps1"][:ns] / bg["p1"][:ns] - 1)) < 1e-6
    e0, p0, l0, n0, cs2 = (bg[k][:ns] for k in ("eps0", "p0", "lam0", "nu0", "cs20")); w0 = e0 + p0
    tf = np.r_[0.5 * (t[1:] + t[:-1]), 0.5 * (t[-1] + math.log(R))]; rf = np.exp(tf)          # ns faces
    rn = np.r_[r, R]                                                                              # nodes + surface ghost (h = 0)
    names_ = list(bg.keys())
    ext = lambda a: np.r_[a, a[-1]]
    bgf = {}
    tab, fn, names = CT.euler_ops()
    for k in names:
        a = bg[k][:ns]; bgf[k] = 0.5 * (a[:-1] + a[1:]); bgf[k] = np.r_[bgf[k], a[-1]]
    hf = np.r_[np.sqrt(w0[1:] * w0[:-1]), 0.5 * w0[-1]]          # eps+p at the faces (last face: halfway to 0 at R)
    bgf["eps0"] = hf - bgf["p0"]
    Bn = w0 * r ** 2 * np.exp((l0 + n0) / 2)
    Bf = hf * rf ** 2 * np.exp((bgf["lam0"] + bgf["nu0"]) / 2)
    drf = np.diff(rn)                                                  # face cell lengths (node i -> i+1, last: to R)
    wn = np.r_[0.0, np.diff(rf)]; wn[0] = Bf[0] / (2 * Bn[0] / r[0])   # node weights; centre: translation exact to leading order
    # E = (DE_W) W + (DE_V) Vh
    DEW = sps.diags([np.r_[0.0, -Bf[:-1]][: ns] * 0 + np.r_[-Bf[:ns - 1]], Bf], [-1, 0], shape=(ns, ns)).tocsr() if False else None
    DEW = sps.lil_matrix((ns, ns))
    for i in range(ns):
        DEW[i, i] += Bf[i] / wn[i]
        if i > 0: DEW[i, i - 1] -= Bf[i - 1] / wn[i]
    DEW = DEW.tocsr(); DEV = sps.diags(-2 * Bn / r)
    Gf = sps.lil_matrix((ns, ns))     # face j <- (h_{j+1} - h_j)/dr_j, h_ns = 0
    for j in range(ns):
        Gf[j, j] = -1 / drf[j]
        if j + 1 < ns: Gf[j, j + 1] = 1 / drf[j]
    Gf = Gf.tocsr()
    Iw = sps.lil_matrix((ns, ns)); Iw[0, 0] = 1.0
    for i in range(1, ns): Iw[i, i - 1] = 0.5; Iw[i, i] = 0.5
    Iw = Iw.tocsr()
    Af = sps.lil_matrix((ns, ns))
    for j in range(ns - 1): Af[j, j] = 0.5; Af[j, j + 1] = 0.5
    Af[ns - 1, ns - 1] = 0.5; Af = Af.tocsr()        # last face: halfway to the surface (fluid quantities -> 0 at R)
    I = sps.identity(n, format="csr"); Is = sps.identity(ns, format="csr")
    Tm = sps.block_diag([I, I, I, Iw, Is]).tocsr()
    def place(rows, X, Mx):
        off, m = cols[X]; return sps.hstack([sps.csr_matrix((rows, off)), Mx, sps.csr_matrix((rows, ncol - off - m))]).tocsr()
    cN = lambda nm, key, sv: np.broadcast_to(np.asarray(fn[nm][key](r, sv, *[bg[k][:ns] for k in names]), float), r.shape)
    cF = lambda nm, key, sv: np.broadcast_to(np.asarray(fn[nm][key](rf, sv, *[bgf[k] for k in names]), float), rf.shape)
    Hn = lambda X: place(ns, X, sps.identity(n, format="csr")[:ns])
    Hf = lambda X: place(ns, X, (Af @ sps.identity(n, format="csr")[:ns]).tocsr())
    E = place(ns, "W", DEW) + place(ns, "Vh", DEV)
    h = sps.diags(-cs2 / Bn) @ E + (0 if os.environ.get("TAL_DIAG_NOH2") == "1" else 1) * (sps.diags(cs2 * cN("DeltaEps", ("H2", 0), 0.0) / w0) @ Hn("H2"))
    O["h_stag"] = h
    H0f1 = place(ns, "H0", (Gf @ sps.identity(n, format="csr")[:ns]).tocsr())     # H0' at the faces (H0 at R: own node value)
    # H0' needs H0 at R, not 0: use the metric node value at the surface by linear interpolation
    iR = int(np.searchsorted(P.rg, R)); aR = (R - P.rg[iR - 1]) / (P.rg[iR] - P.rg[iR - 1])
    Mlast = sps.lil_matrix((ns, n)); Mlast[ns - 1, ns - 1] = -1 / drf[-1]; Mlast[ns - 1, iR - 1] += (1 - aR) / drf[-1]; Mlast[ns - 1, iR] += aR / drf[-1]
    G0 = (Gf @ sps.identity(n, format="csr")[:ns]).tolil(); G0[ns - 1, :] = Mlast[ns - 1, :]
    H0f1 = place(ns, "H0", G0.tocsr())
    Hf_ = {}
    for X in ("H1", "H2"):
        M_ = (Af @ sps.identity(n, format="csr")[:ns]).tolil(); M_[ns - 1, :] = 0; M_[ns - 1, iR - 1] = 1 - aR; M_[ns - 1, iR] = aR
        M_[ns - 1, :] = 0.5 * (sps.identity(n, format="csr")[ns - 1] + M_[ns - 1, :]); Hf_[X] = place(ns, X, M_.tocsr())
    # free surface: Lagrangian Delta p = 0 at R  ->  Eulerian h(R) = -p' W/(eps+p) = nu1(R)/2 W(R)  (ghost value, W(R) ~ last face W)
    nu1R = float(np.interp(R, P.rg, bg["nu1"])); gh = sps.lil_matrix((ns, ncol)); gh[ns - 1, cols["W"][0] + ns - 1] = 0.5 * nu1R / drf[-1]
    ghost = gh.tocsr(); O["nu1R"] = nu1R
    def eu(sv):
        face = {("H0", 1): H0f1, ("H1", 0): Hf_["H1"], ("H2", 0): Hf_["H2"], ("W", 0): place(ns, "W", Is)}
        RW = sps.diags(cF("Eu_W", ("Pd", 1), sv) * hf) @ (Gf @ h + ghost)
        for key in tab["Eu_W"]:
            if key[0] in ("Pd", "De"): continue
            RW = RW + sps.diags(cF("Eu_W", key, sv)) @ face[key]
        node = {("H0", 0): Hn("H0"), ("Pd", 0): sps.diags(w0) @ h, ("Vh", 0): place(ns, "Vh", Is)}
        RV = sps.csr_matrix((ns, ncol))
        for key in tab["Eu_V"]: RV = RV + sps.diags(cN("Eu_V", key, sv)) @ node[key]
        return sps.vstack([RW, RV]).tocsr()
    Tl = CT.split3(lambda s: CT.tal_mat(P, s))
    O["Tl"] = tuple(sps.vstack([Af @ T[:ns], T[ns:2 * ns]]).tocsr() for T in Tl)
    O["Eu"] = CT.split3(eu)
    O["A"] = tuple((a @ Tm).tocsr() for a in O["A"]); O["F"] = tuple((f @ Tm).tocsr() for f in O["F"])
    O["Tm"] = Tm; O["nW"] = ns; O["rW"] = rf; O["eu_bc"] = []
    O["stag_weights"] = dict(face=Bf * drf / np.exp(bgf["nu0"] - bgf["lam0"]), node=wn)


# ---------------------------------------------------------------- regular-centre metric variables (attempt 4)
REG = os.environ.get("TAL_REG", "1") == "1"
REGP = {"H0": 1, "H1": 2, "H2": 1}     # l = 1 regular-centre variables (H0 ~ r, H1 ~ r^2; H2 ~ r^3 in this gauge, see gate3_frobenius.py, so H2^ ~ r^2)

def regularize(P, O):
    """Metric unknowns replaced by the regular-centre variables  H0 = r Hh0, H1 = r^2 Hh1, H2 = r Hh2  (l = 1).
    Every Einstein row is re-assembled with the product rule applied analytically to the discrete derivative:
        (r^p Y)' -> r^p (D1 Y + p Y / r),   (r^p Y)'' -> r^p (D2 Y + 2 p D1 Y / r + p (p-1) Y / r^2),
    so the 1/r, 1/r^2 terms of the l = 1 operators act on fields that stay O(1) at the centre (no cancellation of large
    terms between neighbouring nodes); the one-sided constraint rows (E_H0 outward, E_h1 inward) use the same rule with the
    one-sided stencils.  Centre condition: regularity Hh2'(r0) = 0 (even expansion) in place of H2(r0) = 0.
    Fluid rows and the aether force keep their discretisation and are composed with the diagonal map S = diag(r^p)."""
    import coupled_td as CT, l1metric as L1
    n, ns = O["n"], O["ns"]; r = P.rg; co = O.get("cols_old", O["cols"]); ncol_old = 3 * n + 2 * ns
    Ri, Ri2 = sps.diags(1 / r), sps.diags(1 / r ** 2); D1, D2 = P.D[1], P.D[2]
    def dreg(p, k, D1x=None):
        Rp = sps.diags(r ** p); d1 = D1 if D1x is None else D1x
        if k == 0: return Rp.tocsr()
        if k == 1: return (Rp @ (d1 + p * Ri)).tocsr()
        return (Rp @ (D2 + 2 * p * Ri @ D1 + p * (p - 1) * Ri2)).tocsr()
    base = {(X, k): dreg(REGP[X], k) for X in REGP for k in range(3)}
    Db = d1_onesided(P.tg, P.rg, "b"); Df = d1_onesided(P.tg, P.rg, "f")
    over = {}
    if UPC: over = {0: {("H2", 1): dreg(1, 1, Db)}, 5: {("H0", 1): dreg(1, 1, Df)}}
    A = []
    for k in range(3): A.append([None] * len(L1.EQ))
    for i, X in enumerate(L1.EQ):
        Dov = dict(base); Dov.update(over.get(i, {}))
        tr = CT.split3(lambda s: eq_block(P, X, s, co, ncol_old, Dov))
        for k in range(3): A[k][i] = tr[k]
    Tm = O.get("Tm")
    A = [sps.vstack(a).tocsr() for a in A]
    if Tm is not None: A = [(a @ Tm).tocsr() for a in A]
    ncol = O["ncol"]; sdiag = np.ones(ncol)
    for X, p in REGP.items(): off, m = O["cols"][X]; sdiag[off:off + m] = r ** p
    S = sps.diags(sdiag).tocsr()
    O["A"] = tuple(A); O["F"] = tuple((f @ S).tocsr() for f in O["F"]); O["Eu"] = tuple((e @ S).tocsr() for e in O["Eu"])
    O["S_reg"] = S
    O["bc"] = [(0, "H2", 0, [(0, 1.0), (1, -1.0)]), (2, "H0", -1)]


# ---------------------------------------------------------------- centre regularity of the fluid (attempt 5)
CORE = float(os.environ.get("TAL_CORE", "1e-3"))   # attempt 5, adopted (l = 1 regularity in r < 1e-3 R)

def core_regular(P, O):
    """l = 1 regularity of the fluid at the centre: W - Vh = O(r^2) (rigid translation to leading order).  For the nodes with
    r < CORE * R the angular Euler row is replaced by Vh_i = W_i (W_i the face-averaged nodal value).  The Frobenius analysis of
    E_H0 (alpha r H2' + c0 H2 = S, c0/alpha = 2) shows that a single-node violation of W = Vh at the centre is a source S that
    drives the irregular r^-2 branch of H2 outward of it; this removes that source by the regularity condition."""
    ns = O["ns"]; ic = int(np.searchsorted(P.rg[:ns], CORE * P.R)); oW, oV = O["cols"]["W"][0], O["cols"]["Vh"][0]
    Iw = O["Tm"][oW:oW + ns, oW:oW + ns].tocsr(); add = []
    for i in range(ic):
        row = Iw[i]; ent = [(oV + i, 1.0)] + [(oW + j, -w) for j, w in zip(row.indices, row.data)]
        add.append((ns + i, ent))
    O["eu_bc"] = list(O["eu_bc"]) + add; O["core_nodes"] = ic


# ---------------------------------------------------------------- centre-of-mass condition (attempt 6)
CMC = os.environ.get("TAL_CM", "1") == "1"
def translation_vector(P, O):
    """GR translation in the gauge K = h0 = h1 = 0 (l1metric.translation_residual), pencil layout: chi^r = R cos th, R'/R = (1 - e^lam)/r,
    H0 = -nu' R, H2 = lam' R + 2 R' (the O(r) parts cancel: H2 ~ r^3), H1 = 0, fluid W = Vh = -R; metric in the regular variables."""
    rg = P.rg; integ = (1 - np.exp(P.bg["lam0"])) / rg
    cum = np.r_[0, np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(rg))]; Rr = np.exp(cum - cum[-1]); R1 = integ * Rr
    H = dict(H0=-P.bg["nu1"] * Rr, H1=0 * rg, H2=P.bg["lam1"] * Rr + 2 * R1); y = np.zeros(O["ncol"])
    for X in ("H0", "H1", "H2"):
        off, m = O["cols"][X]; y[off:off + m] = H[X][:m] / rg[:m] ** (REGP.get(X, 0) if REG else 0)
    oW, mW = O["cols"]["W"]; oV, mV = O["cols"]["Vh"]; y[oW:oW + mW] = -np.interp(O["rW"], rg, Rr); y[oV:oV + mV] = -Rr[:mV]
    return y
def cm_condition(P, O):
    """l = 1 centre-of-mass condition.  The rigid translation of the star (with its gauge metric) is an exact s = 0 solution of the
    continuum l = 1 system (a translation/boost Jordan pair); the discretisation splits it into a pair s ~ +-sqrt(residual), real or
    imaginary depending on the sign (results/gate3_cm.json: overlap of the largest real no-aether eigenvector with the translation).
    Momentum conservation fixes the centre of mass; it is imposed by a Lagrange multiplier mu: the mass-weighted dipole of the
    displacement D = int (eps+p) e^(lam/2) r^2 (W + 2 Vh) dr = 0 as an extra row, and a reaction force mu Q2 y_tr (inertia times
    the translation) in the fluid rows.  This removes only the translation direction; no other mode is altered by construction
    (the physical coupled eigenvalues are compared in gate3_cm.json).  The condition uses the fluid momentum only, which is the
    conserved quantity with the aether off (the control); with the aether on the aether carries l = 1 momentum as well."""
    y = translation_vector(P, O); oW, mW = O["cols"]["W"]; oV, mV = O["cols"]["Vh"]; yf = np.zeros_like(y)
    yf[oW:oW + mW] = y[oW:oW + mW]; yf[oV:oV + mV] = y[oV:oV + mV]
    O.pop("cm_c", None); Q2 = pencil(O)[2]; ns = O["ns"]; rg = P.rg
    mu = lambda r: np.interp(r, rg[:ns], (P.bg["eps0"][:ns] + P.bg["p0"][:ns]) * np.exp(0.5 * P.bg["lam0"][:ns]) * rg[:ns] ** 2)
    c = np.zeros(O["ncol"]); c[oW:oW + mW] = mu(O["rW"]) * np.gradient(O["rW"]); c[oV:oV + mV] = 2 * mu(rg[:mV]) * np.gradient(rg[:mV])
    O["cm_b"] = Q2 @ yf; O["cm_c"] = c

if __name__ == "__main__":
    if "--run" in sys.argv: campaign(); sys.exit(0)
    if "--check" in sys.argv:
        import warnings; warnings.filterwarnings("ignore")
        # (1) results/coupled_mol.json was produced by the colocated scheme of attempt 2 (STAG, REG, FIX0 off)
        STAG = REG = FIX0 = False; CORE = 0.0; CMC = False
        D = load(); ref = D["noaether/H4_c1=1e-3/N=1200"]["runs"][0]
        P, O = point("H4_c1=1e-3", 1200); E = evolve(P, O, ref["dt"], ref["steps"], aether=False)
        g = rate(E["T"], E["obs"]["lnF"], ref["dt"]); ok = abs(g - ref["lnF"]["rate_late_half"]) <= 1e-9 + 1e-6 * abs(ref["lnF"]["rate_late_half"])
        print("coupled_mol colocated", "PASS" if ok else "FAIL", g, ref["lnF"]["rate_late_half"])
        # (2) results/noaether_control.json (attempts 3+4: SBP staggered fluid + regular-centre metric), from work/control.py
        STAG = REG = FIX0 = True; CORE = 1e-3; CMC = True
        C = json.load(open(os.path.join(TOP, "results", "noaether_control.json")))["H4_c1=1e-3/N=1200"]["runs"][0]
        P, O = point("H4_c1=1e-3", 1200); E = evolve(P, O, C["dt"], C["steps"], aether=False)
        g2 = rate(E["T"], E["obs"]["lnF"], C["dt"]); ok2 = abs(g2 - C["lnF_rate_late_half"]) <= 1e-9 + 1e-6 * abs(C["lnF_rate_late_half"])
        print("coupled_mol check", "PASS" if ok and ok2 else "FAIL", "control", g2, C["lnF_rate_late_half"]); sys.exit(0 if ok and ok2 else 1)
    print("usage: coupled_mol.py --run | --check"); sys.exit(2)

