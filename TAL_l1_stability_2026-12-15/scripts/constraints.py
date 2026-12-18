#!/usr/bin/env python3
"""constraints.py - constraint, gauge and zero-mode checks of the l = 1 dynamical problem (added on request: a static negative mode
alone does not prove time growth).
  killing   sympy: Killing equations for a general polar l = 1 vector xi on the static star metric. Result: the only solution is xi = 0
            unless r lam'/2 = e^lam - 1 holds, i.e. m' = 3 m / r, which fails in the vacuum exterior of any star with M > 0. With the
            metric frozen (h = 0) a gauge transformation must keep h = 0, so it must be Killing: no polar l = 1 tilt is pure gauge.
            Also prints the gauge change of the tilt, delta w^i = -u^t d_t xi^i (needs a time-dependent xi, which changes h).
  evolve    time evolution (same Newmark scheme as time_domain.py) with monitors: the aether unit-norm residual |g(u,u) + 1| of the
            nonlinear field rebuilt from (f, g) at amplitude 1e-3, the discrete energy change, the projection on the static negative
            eigenvector and the overlap with the uniform relative flow f = g = 1 (the moving-star / boost direction of the l = 1 sector).
            Grids N = 1200, 2400 and time steps dt, dt/2 for convergence; outer conditions Dirichlet (as the static operator), Robin,
            Sommerfeld.
  zeromode  eigenvector overlap with the uniform flow for r_out = 1e4..1e7 R (Dirichlet), the same for the Neumann-only boundary mode
            of a stable point, and a Sturm count of eigenvalues in a window around omega^2 = 0.
Results: results/constraints.json (written after every case, resumable).
Usage: python3 constraints.py [--only killing|evolve|zeromode]    python3 constraints.py --check (re-runs killing and one short case)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import l1core as C
OUT = os.path.join(TOP, "results", "constraints.json")
CKM = 299792.458
EV = [(("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), "dirichlet", 1200, 1), (("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), "dirichlet", 1200, 2),
      (("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), "dirichlet", 2400, 1), (("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), "robin", 1200, 1),
      (("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), "sommerfeld", 1200, 1), (("H4", 1.4, 1e-5, 1e-8, 2.279507e-7), "dirichlet", 1200, 1),
      (("H4", 1.4, 1e-5, 1e-8, 2.279507e-7), "dirichlet", 2400, 1), (("SLy", 1.4, 1e-5, 1e-8, 1.228741e-7), "dirichlet", 1200, 1),
      (("H4", 1.4, 1e-3, 2e-7, 2e-7), "dirichlet", 1200, 1), (("H4", 1.4, 1e-5, 1e-8, 2.441524e-7), "dirichlet", 1200, 1),
      (("H4", 1.4, 1e-5, 1e-8, 2.441524e-7), "dirichlet", 2400, 1)]
ZM = [("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), ("H4", 1.4, 1e-5, 1e-8, 2.279507e-7), ("SLy", 1.4, 1e-5, 1e-8, 1.228741e-7), ("H4", 1.4, 1e-5, 1e-8, 2.441524e-7)]

def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else {}
def save(D):
    json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)
def key(p): return "%s_%.1f_c1=%.3e_c14=%.3e_c2=%.6e" % p

def killing():
    import sympy as sp
    t, r, th, ph = sp.symbols("t r theta phi"); nu = sp.Function("nu")(r); la = sp.Function("lam")(r)
    X, Y, Z = [sp.Function(n)(t, r) for n in "XYZ"]; Y0 = sp.Function("Y0")(t)
    x = [t, r, th, ph]; g = sp.diag(-sp.exp(nu), sp.exp(la), r ** 2, r ** 2 * sp.sin(th) ** 2); gi = g.inv()
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d])) for d in range(4)) / 2 for c in range(4)] for b in range(4)] for a in range(4)]
    xi = [X * sp.cos(th), Y * sp.cos(th), -Z * sp.sin(th), 0]
    E = {}
    for a in range(4):
        for b in range(a, 4):
            e = sp.simplify(sp.diff(xi[b], x[a]) + sp.diff(xi[a], x[b]) - 2 * sum(Gam[c][a][b] * xi[c] for c in range(4)))
            if e != 0: E["%d%d" % (a, b)] = e
    # (2,2): Z = r Y e^{-lam};  (1,1): Y = Y0(t) e^{lam/2};  then (1,2) leaves a condition on the background
    sol = {Y: Y0 * sp.exp(la / 2), Z: r * Y0 * sp.exp(-la / 2)}
    sub = lambda e: sp.simplify(e.subs(sol).doit())
    res11, res22 = sub(E["11"]), sub(E["22"])
    cond = sp.simplify(sub(E["12"]) / (Y0 * sp.sin(th)))
    target = sp.exp(-la / 2) * (r * sp.diff(la, r) / 2 - sp.exp(la) + 1)        # expected: cond = -2/r * target (up to a nonzero factor)
    ratio = sp.simplify(cond / target)
    # Schwarzschild exterior, e^lam = 1/(1-2M/r): value of r lam'/2 - e^lam + 1
    M_ = sp.symbols("M", positive=True); lam_s = -sp.log(1 - 2 * M_ / r)
    ext = sp.simplify((r * sp.diff(lam_s, r) / 2 - sp.exp(lam_s) + 1))
    # interior: e^{-lam} = 1 - 2 m(r)/r  ->  condition  m' = 3 m / r
    m = sp.Function("m")(r); lam_m = -sp.log(1 - 2 * m / r)
    intc = sp.simplify((r * sp.diff(lam_m, r) / 2 - sp.exp(lam_m) + 1) * (1 - 2 * m / r))
    # gauge change of the tilt: (L_xi u)^i = -u^t d_t xi^i for static u = e^{-nu/2} d_t and a spatial xi
    u = [sp.exp(-nu / 2), 0, 0, 0]; xs = [0, sp.Function("A")(t, r), sp.Function("B")(t, r), 0]
    Lu = [sp.simplify(sum(xs[b] * sp.diff(u[a], x[b]) - u[b] * sp.diff(xs[a], x[b]) for b in range(4))) for a in range(4)]
    o = dict(killing_equations={k: str(v) for k, v in E.items()}, after_11_22_residuals=[str(res11), str(res22)],
             condition_from_12=str(cond), condition_over_expected=str(ratio), exterior_value=str(ext), interior_condition_times_e_minus_lam=str(intc),
             lie_u_spatial_xi=[str(v) for v in Lu])
    o["only_trivial_solution"] = bool(ratio.free_symbols <= {r} and sp.simplify(ext) != 0 and res11 == 0 and res22 == 0)
    return o

def unit_norm_residual(y, amp=1e-3, nth=33):
    """max |g(u,u)+1| of u = e^{-nu/2} sqrt(1+|w|^2) d_t + w, w = amp*(f cos th e_r - g sin th e_th) (orthonormal), rebuilt in floating point."""
    f, g = y[0::2], y[1::2]; s = amp / max(np.max(np.abs(f)), np.max(np.abs(g)), 1e-300)
    th = np.linspace(0, np.pi, nth)[:, None]; wr = s * f[None, :] * np.cos(th); wt = -s * g[None, :] * np.sin(th)
    w2 = wr * wr + wt * wt; ut_hat = np.sqrt(1.0 + w2)            # e^{nu/2} u^t
    return float(np.max(np.abs(-ut_hat * ut_hat + w2 + 1.0)))

def evolve_case(p, bc, N, dtdiv):
    eos, M, c1, c14, c2 = p; t0 = time.time()
    s = C.System(eos, M, C.cpl_from(c1, c14, c2), N=N, bc=bc)
    n0, ev = s.lowest_omega2(None, rel=1e-11); sig = math.sqrt(-ev[0]) if ev[0] < 0 else 0.0
    T = 30.0 / sig if sig else 2.0e4; base = 0.02 / sig if sig else T / 4000.0; dt = base / dtdiv; nst = int(round(T / dt))
    if ev[0] < 0: x, rq, res = s.eigvec(ev[0])
    else: x = None
    nfull = s.H.shape[0]; U = np.ones(nfull)
    z0, v0 = C.initial_data(s)
    # run in chunks so the monitors see the field itself (the norm is rescaled inside evolve only above 1e100)
    Ms = s.Ms; d = s.d; z, v = z0.copy(), v0.copy(); mon = []; lnN0 = 0.0
    nch = 20; per = max(1, nst // nch); En_max = 0.0; lnN = 0.0
    for k in range(nch):
        tt, ln, En = s.evolve(z, v, dt, per, every=per)
        # re-run state: evolve() does not return the state, so rebuild it with the same scheme here
        z, v = _advance(s, z, v, dt, per)
        nz = math.sqrt(z @ (Ms @ z)); lnN += math.log(nz); z /= nz; v /= nz
        En_max = max(En_max, float(np.max(np.abs(En))))
        y = d * z
        Mphys = s.Mm
        ov_U = abs(y @ (Mphys @ U)) / math.sqrt((y @ (Mphys @ y)) * (U @ (Mphys @ U)))
        pr = abs(y @ (Mphys @ x)) / math.sqrt((y @ (Mphys @ y)) * (x @ (Mphys @ x))) if x is not None else None
        mon.append(dict(t=(k + 1) * per * dt, lnN=lnN, unit_norm_residual=unit_norm_residual(y), proj_on_static_mode=pr, overlap_uniform_flow=float(ov_U)))
    sl = np.polyfit([m["t"] for m in mon[-6:]], [m["lnN"] for m in mon[-6:]], 1)[0]
    return dict(eos=eos, M=M, c1=c1, c14=c14, c2=c2, bc=bc, N=N, dt=dt, T=nst * dt, sturm_n0=n0, sigma_static_per_km=sig,
                fit_rate_corrected_per_km=C.newmark_correct(sl, dt) if sig else float(sl), energy_rel_change_max=En_max,
                unit_norm_residual_max=max(m["unit_norm_residual"] for m in mon), proj_on_static_mode_end=mon[-1]["proj_on_static_mode"],
                overlap_uniform_flow_end=mon[-1]["overlap_uniform_flow"], overlap_uniform_flow_max=max(m["overlap_uniform_flow"] for m in mon),
                monitors=mon, runtime_s=time.time() - t0)

def _advance(s, z, v, dt, nsteps):
    import scipy.sparse as sps, scipy.sparse.linalg as spla
    Ms, Cs, Hs = sps.csc_matrix(s.Ms), sps.csc_matrix(s.Cs), sps.csc_matrix(s.Hs)
    key_ = ("lu", dt)
    if getattr(s, "_lu_key", None) != key_:
        s._lu = spla.splu((Hs + (2.0 / dt) * Cs + (4.0 / dt ** 2) * Ms).tocsc()); s._lu_key = key_
    a = spla.spsolve(Ms, -(Cs @ v) - (Hs @ z)); z = z.copy(); v = v.copy()
    for i in range(nsteps):
        rhs = Ms @ ((4.0 / dt ** 2) * z + (4.0 / dt) * v + a) + Cs @ ((2.0 / dt) * z + v)
        zn = s._lu.solve(rhs); an = (4.0 / dt ** 2) * (zn - z) - (4.0 / dt) * v - a; v = v + 0.5 * dt * (a + an); z = zn; a = an
    return z, v

def zeromode_case(p):
    eos, M, c1, c14, c2 = p; o = dict(eos=eos, M=M, c1=c1, c14=c14, c2=c2, dirichlet={}, neumann={})
    for lg in (4, 5, 6, 7):
        N = 720 + 96 * lg; fr = 720.0 / N
        for bc in ("dirichlet", "neumann"):
            s = C.System(eos, M, C.cpl_from(c1, c14, c2), N=N, rout_fac=10.0 ** lg, bc=bc, frac_in=fr)
            n0, ev = s.lowest_omega2(None, rel=1e-11); U = np.ones(s.H.shape[0]); q = dict(N=N, n0=n0, omega2=ev)
            if ev[0] < 0:
                ovs = []
                for e in ev[:max(n0, 1)]:
                    x, rq, res = s.eigvec(e); ovs.append(abs(x @ (s.Mm @ U)) / math.sqrt((x @ (s.Mm @ x)) * (U @ (s.Mm @ U))))
                q["overlap_uniform_flow"] = ovs
                w = 1e-3 * abs(ev[0]) if ev[0] < 0 else 1e-3 * abs(ev[0])
                # eigenvalues near omega^2 = 0 (other than the ones listed): count in [-w, w] with w = 1e-3 |lowest|
                q["count_near_zero"] = s.sturm(w) - s.sturm(-w); q["window"] = w
            else:
                q["count_near_zero"] = s.sturm(1e-3 * ev[0]) - s.sturm(-1e-3 * ev[0]); q["window"] = 1e-3 * ev[0]
            o[bc][str(lg)] = q
    return o

if __name__ == "__main__":
    D = load(); only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else None
    if "--check" in sys.argv:
        k = killing(); ok = k["only_trivial_solution"] and k == D["killing"]
        o = evolve_case(*EV[0][:3], EV[0][3]); ref = D["evolve"]["%s_%s_N%d_dt%d" % (key(EV[0][0]), EV[0][1], EV[0][2], EV[0][3])]
        ok &= abs(o["fit_rate_corrected_per_km"] / ref["fit_rate_corrected_per_km"] - 1) < 1e-9
        print("constraints check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    if only in (None, "killing") and "killing" not in D:
        D["killing"] = killing(); save(D); print("killing done", D["killing"]["only_trivial_solution"], flush=True)
    if only in (None, "evolve"):
        D.setdefault("evolve", {})
        for p, bc, N, dv in EV:
            kk = "%s_%s_N%d_dt%d" % (key(p), bc, N, dv)
            if kk in D["evolve"]: continue
            D["evolve"][kk] = evolve_case(p, bc, N, dv); save(D)
            q = D["evolve"][kk]; print(kk, q["sigma_static_per_km"], q["fit_rate_corrected_per_km"], q["unit_norm_residual_max"], q["energy_rel_change_max"], q["proj_on_static_mode_end"], q["overlap_uniform_flow_end"], round(q["runtime_s"]), flush=True)
    if only in (None, "zeromode"):
        D.setdefault("zeromode", {})
        for p in ZM:
            if key(p) in D["zeromode"]: continue
            D["zeromode"][key(p)] = zeromode_case(p); save(D); print("zeromode", key(p), flush=True)
