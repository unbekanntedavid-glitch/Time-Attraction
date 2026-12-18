#!/usr/bin/env python3
"""route2_tal.py - Route 2 (strong-field spin precession, Foutch 2026 definition alpha2-hat^spin = (2/T_rot) dL_PF/d(s.v)^2)
extended to matter on g~ = g + (1 - e^{-2 phi}) u u (TAL).

Theorem part (sympy, --symbolic): first-order expansion of the matter action, first-order (Hellmann-Feynman) value of a
stationary action, khronon source, comoving corollary, kinematic identity for the relative Lorentz factor, angular averages.
Numerical part: the kinematic term of the first-order TAL contribution (matter rotation through the static, phi = 0 aether
profile W1 = (f, g) of the boosted star) on Hartle-Thorne O(Omega) stars (frame dragging, moment of inertia), for 6 EOS x
{1.2, 1.4, 1.6, 2.0} Msun at both aether benchmarks, with the aether at rest relative to static observers or to ZAMOs;
method 1 radial integral with analytic angular averages, method 2 direct 3D quadrature of the exact gamma_rel^2.
The deformation (O(Omega^2) l = 2) term and the aether-response terms (O(w Omega), O(w Omega^2)) are NOT computed here.

Usage: python3 route2_tal.py [--symbolic] [--unit-test] [--check [--check-tol 1e-6]]
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
import numpy as np
from scipy.integrate import solve_ivp
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, HERE)
PI = math.pi
BENCHES = {"old": None, "new": dict(c1=5e-6, c2=4e-6, c3=-5e-6, c4=-4.9995e-6)}
MASSES = [1.2, 1.4, 1.6, 2.0]
BOUND = 1.6e-9
OUT = os.path.join(HERE, "route2_tal_results.json")

def symbolic():
    import sympy as sp
    ok = {}
    def chk(c, k):
        if not bool(c):
            raise AssertionError("sympy assertion failed: " + k)
        ok[k] = True
    # R1: delta S_m = 1/2 int sqrt(-g) T^{mn} dg_mn with dg = (1 - e^{-2 phi}) u u, T = (e+P) v v + P g, in a local orthonormal frame
    e, P, phi, g_, ax, ay, az, ux, uy, uz = sp.symbols("epsilon P phi gamma a_x a_y a_z u_x u_y u_z", real=True)
    eta = sp.diag(-1, 1, 1, 1)
    def four(vx, vy, vz):
        G = 1 / sp.sqrt(1 - vx ** 2 - vy ** 2 - vz ** 2); return sp.Matrix([G, G * vx, G * vy, G * vz])
    U = four(ax, ay, az); Vm = four(ux, uy, uz)
    Ul = eta * U; Vl = eta * Vm
    T = (e + P) * Vm * Vm.T + P * eta.inv()
    dS = sp.Rational(1, 2) * (1 - sp.exp(-2 * phi)) * (Ul.T * T * Ul)[0]
    grel = -(Ul.T * Vm)[0]
    lin = sp.series(dS, phi, 0, 2).removeO()
    chk(sp.simplify(lin - phi * ((e + P) * grel ** 2 - P)) == 0, "R1_S_TAL=int_sqrt(-g)_phi[(e+P)gamma_rel^2-P]+O(phi^2)")
    # R2: relative Lorentz factor gamma_rel = gamma_a gamma_u (1 - a.u) (exact)
    ga = 1 / sp.sqrt(1 - ax ** 2 - ay ** 2 - az ** 2); gu = 1 / sp.sqrt(1 - ux ** 2 - uy ** 2 - uz ** 2)
    chk(sp.simplify(grel - ga * gu * (1 - ax * ux - ay * uy - az * uz)) == 0, "R2_gamma_rel=gamma_a_gamma_u(1-a.u)")
    # R3: comoving aether (a = u): gamma_rel = 1, S_TAL density = phi*eps (no velocity, hence no orientation dependence)
    chk(sp.simplify(grel.subs({ax: ux, ay: uy, az: uz}) - 1) == 0, "R3_comoving_gamma_rel=1")
    # R4: first-order value of a stationary action (finite-dimensional model of the field system): d/dphi S[q*(phi); phi] = S1[q*(0)]
    q1, q2, k = sp.symbols("q1 q2 k", real=True)
    A = sp.Matrix([[2, sp.Rational(1, 3)], [sp.Rational(1, 3), 5]]); b = sp.Matrix([1, -2]); Cm = sp.Matrix([[1, 2], [2, -3]]); d = sp.Matrix([sp.Rational(1, 2), 4])
    q = sp.Matrix([q1, q2])
    S0 = (q.T * A * q)[0] / 2 - (b.T * q)[0]; S1 = (q.T * Cm * q)[0] / 2 + (d.T * q)[0]
    sol = sp.solve([sp.diff(S0 + k * S1, v) for v in (q1, q2)], [q1, q2])
    Son = (S0 + k * S1).subs(sol); q0 = sp.solve([sp.diff(S0, v) for v in (q1, q2)], [q1, q2])
    chk(sp.simplify(sp.diff(Son, k).subs(k, 0) - S1.subs(q0)) == 0, "R4_first_order_on_shell_action=S1_on_unperturbed_solution")
    # R5: linear scalar sector: on-shell value of int(phi J) - (1/2k) int(grad phi)^2 is (1/2) int phi J; its change under dJ is int phi0 dJ
    J0, dJ, Gk = sp.symbols("J0 dJ G_k", positive=True)
    W = lambda J: (Gk * J) * J - (Gk * J) ** 2 / (2 * Gk)
    chk(sp.simplify(sp.diff(W(J0 + k * dJ), k).subs(k, 0) - (Gk * J0) * dJ) == 0, "R5_scalar_sector_dW=phi0_dJ")
    # R6: khronon/aether source from S_TAL: derivative of phi (e+P) gamma_rel^2 w.r.t. the aether 3-velocity vanishes when a = u
    src = [sp.diff(grel ** 2, v).subs({ax: ux, ay: uy, az: uz}) for v in (ax, ay, az)]
    chk(all(sp.simplify(s) == 0 for s in src), "R6_TAL_source_on_aether_vanishes_when_comoving")
    # R7: angular averages over n (unit sphere), spin s = z, boost w in the x-z plane at angle psi
    th, ph_, ps = sp.symbols("theta varphi psi", real=True)
    n = sp.Matrix([sp.sin(th) * sp.cos(ph_), sp.sin(th) * sp.sin(ph_), sp.cos(th)]); s = sp.Matrix([0, 0, 1]); w = sp.Matrix([sp.sin(ps), 0, sp.cos(ps)])
    avg = lambda ex: sp.simplify(sp.integrate(sp.integrate(ex * sp.sin(th), (ph_, 0, 2 * sp.pi)), (th, 0, sp.pi)) / (4 * sp.pi))
    A1 = avg((w.dot(n)) ** 2 * (1 - (s.dot(n)) ** 2)); A2 = avg((w.dot(s.cross(n))) ** 2)
    chk(sp.simplify(A1 - (sp.Rational(1, 3) - (1 + 2 * sp.cos(ps) ** 2) / 15)) == 0, "R7a_<(w.n)^2(1-(s.n)^2)>=1/3-(1+2cos^2psi)/15")
    chk(sp.simplify(A2 - sp.sin(ps) ** 2 / 3) == 0, "R7b_<(w.(s x n))^2>=sin^2psi/3")
    # R8: kinematic orientation term: gamma_rel^2 at O(w^2 Omega^2) with a = -[g w + (f-g)(w.n)n], u = Om r (s x n)
    f, gg, wv, Om, r = sp.symbols("f g w Omega r", positive=True)
    av = -(gg * wv * w + (f - gg) * wv * (w.dot(n)) * n); uv = Om * r * s.cross(n)
    G2 = (1 / (1 - av.dot(av))) * (1 / (1 - uv.dot(uv))) * (1 - av.dot(uv)) ** 2
    ser = sp.series(sp.series(G2, wv, 0, 3).removeO(), Om, 0, 3).removeO()
    c22 = sp.expand(ser).coeff(wv, 2).coeff(Om, 2)
    ang = avg(c22)
    target = -sp.cos(ps) ** 2 * r ** 2 * (sp.Rational(2, 15) * (f ** 2 - gg ** 2) + sp.Rational(1, 3) * gg ** 2)
    chk(sp.simplify(sp.expand(ang - ang.subs(ps, sp.pi / 2)) - target) == 0, "R8_orientation_part=-cos^2psi r^2[(2/15)(f^2-g^2)+(1/3)g^2]")
    return ok

def background(e, m, alphaY):
    import sigma_prime as SPm, sp_core as S
    st = S.StarEOS(SPm.make_eos(e), m, alphaY, name=e); st.E = SPm.make_eos(e); return st

def frame_drag(st, n=4000):
    """Hartle O(Omega): (r^4 j varpi')' + 4 r^3 j' varpi = 0, j = e^{-(nu+lam)/2}; returns r grid, varpi/Omega, I = J/Omega."""
    def rhs(r, y):
        fl = st.fields(np.array([r])); nu1, lam1 = fl[1][0], fl[3][0]; s = nu1 + lam1
        return [y[1], -(4.0 / r - s / 2.0) * y[1] + (2.0 * s / r) * y[0]]
    r0 = st.r_start
    so = solve_ivp(rhs, [r0, st.R], [1.0, 0.0], method="DOP853", rtol=1e-11, atol=1e-14, dense_output=True)
    vR, dvR = so.y[0, -1], so.y[1, -1]
    J = st.R ** 4 * dvR / 6.0; Om = vR + 2 * J / st.R ** 3
    return (lambda r: so.sol(r)[0] / Om), J / Om

def aether_profile(st, cpl, N=1600):
    """phi = 0 aether profile (the theorem's unperturbed solution): Ritz/FEM solution of the dipole problem with kT = 0."""
    import sigma_prime as SPm, stab
    L = SPm.sym()["L"]; H, t = stab.assemble(st, L, cpl, 0.0, N, 1e5); nd = H.shape[0]
    y = np.r_[np.linalg.solve(H[:nd - 2, :nd - 2], -H[:nd - 2, nd - 2:] @ np.ones(2)), 1.0, 1.0]
    r = np.exp(t); return r, y[0::2], y[1::2]

def kin_method1(st, prof, varpi, I, mode, nr=6001):
    r = np.linspace(st.r_start, st.R, nr); fl = st.fields(r); nu, lam, eps, p, phi = fl[0], fl[2], fl[4], fl[5], fl[6]
    f = np.interp(r, prof[0], prof[1]); g = np.interp(r, prof[0], prof[2])
    om = np.ones_like(r) if mode == "static" else varpi(r)
    v2 = np.exp(-nu) * om ** 2 * r ** 2                     # (local speed / r sin theta)^2 r^2 for Omega = 1
    integrand = 4 * PI * np.exp((nu + lam) / 2) * r ** 2 * (eps + p) * phi * v2 * (2.0 / 15.0 * (f ** 2 - g ** 2) + g ** 2 / 3.0)
    K = float(np.trapezoid(integrand, r))
    wphi = float(np.trapezoid(4 * PI * r ** 4 * (eps + p) * phi, r) / np.trapezoid(4 * PI * r ** 4 * (eps + p), r))
    return dict(K=K, alpha2hat=-4 * K / I, phi_weighted=wphi, weak_field_reference=-2 * wphi)

def kin_method2(st, prof, varpi, mode, wv=1e-3, Om=1e-3, nr=1200, nth=48, nph=64):
    """direct 3D quadrature of sqrt(-g) phi (e+P) gamma_rel^2 with the exact gamma_rel; K = [L(pi/2) - L(0)] / (w^2 Om^2)."""
    r = np.linspace(st.r_start, st.R, nr); fl = st.fields(r); nu, lam, eps, p, phi = fl[0], fl[2], fl[4], fl[5], fl[6]
    f = np.interp(r, prof[0], prof[1]); g = np.interp(r, prof[0], prof[2]); om = np.ones_like(r) if mode == "static" else varpi(r)
    x, wq = np.polynomial.legendre.leggauss(nth); phs = np.linspace(0, 2 * PI, nph, endpoint=False)
    CT, PH = np.meshgrid(x, phs, indexing="ij"); ST = np.sqrt(1 - CT ** 2)
    n = np.stack([ST * np.cos(PH), ST * np.sin(PH), CT])
    def Lpsi(ps):
        wvec = wv * np.array([math.sin(ps), 0.0, math.cos(ps)])
        tot = 0.0
        wdn = np.einsum("i,ijk->jk", wvec, n)
        sxn = np.stack([-n[1], n[0], np.zeros_like(n[0])])            # s x n with s = z
        vals = np.empty(r.size)
        for i in range(r.size):
            a = -(g[i] * wvec[:, None, None] + (f[i] - g[i]) * wdn[None] * n)
            u = Om * om[i] * math.exp(-nu[i] / 2) * r[i] * sxn
            gr2 = (1 - (a * u).sum(0)) ** 2 / ((1 - (a * a).sum(0)) * (1 - (u * u).sum(0)))
            vals[i] = (gr2 * wq[:, None]).sum() * (2 * PI / nph)
        return float(np.trapezoid(np.exp((nu + lam) / 2) * r ** 2 * (eps + p) * phi * vals, r))
    L0, L90, L45 = Lpsi(0.0), Lpsi(PI / 2), Lpsi(PI / 4)
    K = (L90 - L0) / (wv ** 2 * Om ** 2)
    return dict(K=K, shape_check=(L45 - L0) / (L90 - L0))

def I_checks(st, I):
    C = st.C; Ib = I / st.M ** 3
    br = 0.8134 / C + 0.2101 / C ** 2 + 0.003175 / C ** 3 - 0.0002717 / C ** 4      # Breu & Rezzolla 2016 universal fit
    ls = 0.237 * st.M * st.R ** 2 * (1 + 2.844 * C + 18.91 * C ** 4)                 # Lattimer & Schutz 2005 fit
    return dict(Ibar=Ib, Ibar_BR16=br, rel_BR16=Ib / br - 1, rel_LS05=I / ls - 1)

def run():
    import sigma_prime as SPm
    BENCHES["old"] = SPm.BENCH
    rows = []
    for e in SPm.EOS:
        for m in MASSES:
            st = background(e, m, SPm.ALPHA_Y); varpi, I = frame_drag(st); ic = I_checks(st, I)
            for b, cpl in BENCHES.items():
                prof = aether_profile(st, cpl)
                for mode in ("static", "zamo"):
                    k1 = kin_method1(st, prof, varpi, I, mode)
                    row = dict(eos=e, M=m, C=st.C, bench=b, mode=mode, I=I, **ic, **k1, over_bound=abs(k1["alpha2hat"]) / BOUND)
                    if m in (1.4, 2.0) and mode == "static":
                        k2 = kin_method2(st, prof, varpi, mode); row.update(K_method2=k2["K"], rel_m1_m2=k1["K"] / k2["K"] - 1, shape_check=k2["shape_check"])
                    rows.append(row)
                SPm.log("route2", e, m, b, "alpha2hat_kin static %.3e zamo %.3e" % (rows[-2]["alpha2hat"], rows[-1]["alpha2hat"]))
    # weak-field limit: Tolman VII stars, uniform-aether reference -2 <phi>
    import sp_core as S
    wf = []
    for C in (0.001, 0.004, 0.01, 0.03):
        st = S.StarTolman(C, SPm.ALPHA_Y); varpi, I = frame_drag(st)
        prof = aether_profile(st, BENCHES["new"])
        k1 = kin_method1(st, prof, varpi, I, "static")
        wf.append(dict(C=C, alpha2hat=k1["alpha2hat"], ref=k1["weak_field_reference"], ratio=k1["alpha2hat"] / k1["weak_field_reference"], I_newton_ratio=I / (8 * PI / 3 * st.ec * (1 / 5 - 1 / 7))))
        SPm.log("weak field C", C, "ratio %.5f" % wf[-1]["ratio"], "I/I_N %.5f" % wf[-1]["I_newton_ratio"])
    out = dict(rows=rows, weak_field=wf, bound=BOUND,
               summary=dict(min_over_bound=min(r["over_bound"] for r in rows), max_over_bound=max(r["over_bound"] for r in rows),
                            max_rel_m1_m2=max(abs(r["rel_m1_m2"]) for r in rows if "rel_m1_m2" in r),
                            max_rel_BR16=max(abs(r["rel_BR16"]) for r in rows), max_rel_LS05=max(abs(r["rel_LS05"]) for r in rows),
                            range_alpha2hat_kin={b: [min(r["alpha2hat"] for r in rows if r["bench"] == b), max(r["alpha2hat"] for r in rows if r["bench"] == b)] for b in BENCHES},
                            verdict="open", reason="kinematic term computed; deformation and aether-response terms of the same order not computed"))
    return json.loads(json.dumps(out, default=float))

def compare(a, b, tol, path=""):
    """strict comparison (keys, lengths, numbers with relative tolerance, strings exactly); see gaps_check.py"""
    import gaps_check
    return gaps_check.compare(a, b, tol, path)

def unit_tests():
    import sigma_prime as SPm, sp_core as S
    t0 = time.time()
    ok = symbolic(); assert len(ok) == 9, ok
    st = S.StarTolman(0.001, SPm.ALPHA_Y); varpi, I = frame_drag(st)
    IN = 8 * PI / 3 * st.ec * (1 / 5 - 1 / 7); assert abs(I / IN - 1) < 5e-3, I / IN                 # Newtonian moment of inertia
    st = background("SLy", 1.4, SPm.ALPHA_Y); varpi, I = frame_drag(st); ic = I_checks(st, I)
    assert abs(ic["rel_BR16"]) < 0.05 and abs(ic["rel_LS05"]) < 0.06, ic                           # universal relations
    prof = aether_profile(st, BENCHES["new"])
    k1 = kin_method1(st, prof, varpi, I, "static"); k2 = kin_method2(st, prof, varpi, "static")
    assert abs(k1["K"] / k2["K"] - 1) < 2e-3 and abs(k2["shape_check"] - 0.5) < 1e-3, (k1, k2)      # two methods, cos^2 psi shape
    print("route2 unit tests passed (%d sympy assertions), %.0f s" % (len(ok), time.time() - t0))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--symbolic", action="store_true"); ap.add_argument("--unit-test", action="store_true")
    ap.add_argument("--check", action="store_true"); ap.add_argument("--check-tol", type=float, default=1e-6)
    a = ap.parse_args()
    if a.symbolic:
        print(symbolic()); sys.exit(0)
    if a.unit_test:
        unit_tests(); sys.exit(0)
    import sigma_prime as SPm
    BENCHES["old"] = SPm.BENCH
    R = run(); R["sympy"] = symbolic()
    if a.check:
        bad = compare(json.load(open(OUT)), R, a.check_tol)
        print(("ROUTE2 CHECK FAILED (%d): %s" % (len(bad), bad[:5])) if bad else "ROUTE2 CHECK PASSED within relative tolerance %g" % a.check_tol)
        sys.exit(1 if bad else 0)
    json.dump(R, open(OUT, "w"), indent=1, sort_keys=True); print("written", OUT)
