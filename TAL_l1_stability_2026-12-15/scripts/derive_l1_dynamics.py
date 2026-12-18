#!/usr/bin/env python3
"""derive_l1_dynamics.py - independent sympy derivation of the time-dependent l = 1 aether Lagrangian on the static star.
Written from scratch for this study (it does not call the v3 symbolic code). Aether u = e^{-nu/2} sqrt(1+|w|^2) d_t + orthonormal tilt
w = eps [f(t,r) cos(th) e_r - g(t,r) sin(th) e_th]; K-tensor density K = c1 T1 + c2 T2 + c3 T3 - c4 T4 (same convention as the scan);
the aether Lagrangian density is -K sqrt(-g) / (16 pi), the energy of a static configuration +K sqrt(-g) / (16 pi).
Results (each one an exact sympy identity, asserted):
  D1  after the angle integral, the eps^2 part of K contains time derivatives only as -c14 e^{-nu} (2/3 f_t^2 + 4/3 g_t^2)
      (no f_t g_t, no f_t f', no f f_t, no gyroscopic f g_t - g f_t term)
  D2  its static part equals the v3 coefficient q2 used by the scan (sp_core.symbolic), term by term
  D3  TAL matter coupling (point mass on g~ = g + (1 - e^{-2 phi}) u u, matter 4-velocity with small velocity v):
      energy shift at O(phi), quadratic order: -m phi |w - v|^2 + (m phi / 2) |v|^2 (the e^{-phi} rescaling of the matter inertia)
      - (m phi / 2) dphi^2; the aether tilt therefore couples to the matter velocity only through w - v
  D4  a scalar perturbation delta phi has no term linear in w at quadratic order (delta phi * w is absent); delta phi decouples from
      the l = 1 aether tilt at quadratic order
Consequence (used by l1core.py): with l2 = vol q2 / 8 (angle factor 2 pi / 16 pi), T = (c14/12) vol e^{-nu} (f_t^2 + 2 g_t^2).
Usage: python3 derive_l1_dynamics.py [--check]   writes results/derivation.json; --check re-runs and compares the stored identities.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys, time
sys.dont_write_bytecode = True
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
V3 = os.environ.get("TAL_V3_DIR", os.path.join(TOP, "inputs", "v3"))

def derive():
    t0 = time.time(); res = {}
    tt, r, th, ph, ep = sp.symbols("t r theta ph epsilon", real=True)
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4", real=True)
    nu = sp.Function("nu")(r); lam = sp.Function("lam")(r)
    f = sp.Function("f")(tt, r); g = sp.Function("g")(tt, r)
    X = [tt, r, th, ph]
    G = sp.diag(-sp.exp(nu), sp.exp(lam), r**2, r**2 * sp.sin(th)**2); Gi = G.inv()
    Gam = [[[sp.simplify(sum(Gi[m, k] * (sp.diff(G[k, a], X[b]) + sp.diff(G[k, b], X[a]) - sp.diff(G[a, b], X[k])) for k in range(4)) / 2)
             for b in range(4)] for a in range(4)] for m in range(4)]
    wr = ep * f * sp.cos(th); wt = -ep * g * sp.sin(th)
    U = [sp.exp(-nu / 2) * sp.sqrt(1 + wr**2 + wt**2), sp.exp(-lam / 2) * wr, wt / r, sp.Integer(0)]
    assert sp.simplify(sum(G[m, m] * U[m]**2 for m in range(4)) + 1) == 0
    D = [[sp.diff(U[m], X[a]) + sum(Gam[m][a][b] * U[b] for b in range(4)) for m in range(4)] for a in range(4)]
    T1 = sum(Gi[a, a] * G[m, m] * D[a][m]**2 for a in range(4) for m in range(4))
    T2 = sum(D[a][a] for a in range(4))**2
    T3 = sum(D[a][m] * D[m][a] for a in range(4) for m in range(4))
    T4 = sum(G[m, m] * sum(U[a] * D[a][m] for a in range(4))**2 for m in range(4))
    K = c1 * T1 + c2 * T2 + c3 * T3 - c4 * T4
    ft, gt, f0, g0, f1, g1, nu1, lam1, nuv, lamv, xx = sp.symbols("f_t g_t f0 g0 f1 g1 nu1 lam1 nu lam x", real=True)
    K2 = sp.series(K, ep, 0, 3).removeO().coeff(ep, 2)
    rep = [(sp.Derivative(f, tt), ft), (sp.Derivative(g, tt), gt), (sp.Derivative(f, r), f1), (sp.Derivative(g, r), g1),
           (sp.Derivative(nu, r), nu1), (sp.Derivative(lam, r), lam1)]
    K2 = sp.expand(K2.subs(rep).subs({f: f0, g: g0, nu: nuv, lam: lamv}))
    K2 = sp.expand(sp.expand_trig(K2).subs(sp.cos(th), xx).subs(sp.sin(th), sp.sqrt(1 - xx**2)))
    assert th not in K2.free_symbols
    q = sp.expand(sp.integrate(K2, (xx, -1, 1)))
    poly = sp.Poly(q, ft, gt)
    kin = {str(mon): sp.simplify(cf) for mon, cf in zip(poly.monoms(), poly.coeffs()) if sum(mon) > 0}
    expect = {(2, 0): -sp.Rational(2, 3) * (c1 + c4) * sp.exp(-nuv), (0, 2): -sp.Rational(4, 3) * (c1 + c4) * sp.exp(-nuv)}
    got = {mon: sp.simplify(cf) for mon, cf in zip(poly.monoms(), poly.coeffs()) if sum(mon) > 0}
    assert set(got) == set(expect), got
    for mon in expect:
        assert sp.simplify(got[mon] - expect[mon]) == 0, (mon, got[mon])
    res["D1_time_derivative_monomials"] = {str(k): str(v) for k, v in got.items()}
    res["D1_kinetic_part_of_K"] = "-c14 e^{-nu} (2/3 f_t^2 + 4/3 g_t^2)  (angle-integrated over x = cos th in [-1, 1])"
    q_static = sp.expand(q.subs({ft: 0, gt: 0}))
    # D2: compare with the v3 static coefficient (read-only import of the published code)
    sys.path.insert(0, V3)
    import sp_core as S
    ex, sy, ck = S.symbolic()
    mp = {sy[k]: v for k, v in dict(f0=f0, g0=g0, f1=f1, g1=g1, nu1=nu1, lam1=lam1, lam=lamv, nu=nuv, r=r, c1=c1, c2=c2, c3=c3, c4=c4).items()}
    q2v3 = sp.expand(ex["q2"].subs(mp, simultaneous=True))
    diff = sp.simplify(q_static - q2v3)
    assert diff == 0, diff
    res["D2_static_part_equals_v3_q2"] = True
    # D3 / D4: point mass with 4-velocity V (local orthonormal frame), aether u, both with small spatial velocities
    m, phi, dphi = sp.symbols("m phi dphi", real=True)
    wx, wy, vx, vy, s = sp.symbols("w_x w_y v_x v_y s", real=True)
    def four(ax, ay): return sp.Matrix([sp.sqrt(1 + ax**2 + ay**2), ax, ay])
    eta = sp.diag(-1, 1, 1)
    uu = four(s * wx, s * wy); gv = 1 / sp.sqrt(1 - s**2 * (vx**2 + vy**2)); V = gv * sp.Matrix([1, s * vx, s * vy])
    P = phi + s * dphi
    gt_VV = (V.T * eta * V)[0] + (1 - sp.exp(-2 * P)) * ((uu.T * eta * V)[0])**2
    Lm = -m * sp.sqrt(-gt_VV) / gv                       # per unit coordinate time (dtau = dt / gamma_v)
    E = sp.series(-Lm, s, 0, 3).removeO()
    E2 = sp.expand(E.coeff(s, 2))
    E2phi = sp.expand(sp.series(E2, phi, 0, 2).removeO())
    E2_phi1 = sp.expand(E2phi.coeff(phi, 1))          # O(phi^1) part of the quadratic energy
    res["D3_O_phi_quadratic_energy"] = str(sp.factor(E2_phi1))
    d3 = sp.simplify(E2_phi1 + m * ((wx - vx)**2 + (wy - vy)**2) - m * (vx**2 + vy**2) / 2 + m * dphi**2 / 2)
    assert d3 == 0, d3
    res["D3_residual_after_subtracting_expected_form"] = str(d3)
    # D4: terms linear in dphi and linear in w (first order in s for dphi, first order in s for w -> s^2 coefficient)
    lin = sp.expand(E2.diff(dphi).subs(dphi, 0))
    lin_w = [sp.simplify(sp.diff(lin, a).subs({wx: 0, wy: 0, vx: 0, vy: 0})) for a in (wx, wy)]
    assert all(z == 0 for z in lin_w), lin_w
    res["D4_dphi_times_w_coefficients"] = [str(z) for z in lin_w]
    res["D4_dphi_terms_at_s2"] = str(sp.factor(lin))
    res["runtime_s"] = round(time.time() - t0, 1)
    return res, d3

if __name__ == "__main__":
    out = os.path.join(TOP, "results", "derivation.json")
    res, d3 = derive()
    res["D3_pass"] = bool(d3 == 0)
    if "--check" in sys.argv:
        ref = json.load(open(out)); keys = [k for k in ref if k != "runtime_s"]
        ok = all(ref[k] == res[k] for k in keys) and res["D3_pass"]
        print("derive_l1_dynamics check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(res, open(out, "w"), indent=1); print(json.dumps(res, indent=1))
