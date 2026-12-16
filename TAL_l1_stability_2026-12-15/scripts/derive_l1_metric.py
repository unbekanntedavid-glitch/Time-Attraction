#!/usr/bin/env python3
"""derive_l1_metric.py - sympy derivation of the metric-coupled l = 1 polar perturbation system (written for this study).
Background: static GR star ds^2 = -e^nu dt^2 + e^lam dr^2 + r^2 dOmega^2, perfect fluid (eps, p), static aether u0 = e^{-nu/2} d_t,
TAL scalar phi(r) (test field, as in the v3 background).  Perturbations (first order, bookkeeping eta), Y = cos(theta):
  metric  h_tt = e^nu H0 Y, h_tr = H1 Y, h_rr = e^lam H2 Y, h_AB = r^2 K Y gamma_AB, h_tA = h0 d_A Y, h_rA = h1 d_A Y
          (the gauge K = h0 = h1 = 0 is imposed after the field equations are formed; the K, h0, h1 equations are kept as constraints)
  fluid   Lagrangian displacement xi^r = W Y, xi^th = V d_th Y / r^2 ... (coordinate components xi^r = W cos th, xi^th = -V sin th),
          barotropic: Delta eps = -(eps+p) q^{ab} Delta g_ab / 2, Delta g_ab = h_ab + nabla_a xi_b + nabla_b xi_a,
          Eulerian d eps = Delta eps - xi^r eps', d p = c_s^2 d eps with c_s^2 = p'/eps'
  aether  u^a = N (e^{-nu/2}, e^{-lam/2} f Y, -g sin th / r, 0) with N fixed by g(u,u) = -1 for the FULL metric (the unit-norm
          constraint is solved exactly, so its multiplier and the multiplier perturbation are eliminated; the stress tensor obtained by
          varying this action with respect to the metric is the on-shell aether stress including the multiplier term)
  TAL     L_TAL = kT (eps+p) phi [ (u.U)^2 - 1 ] sqrt(-g) (fluid 4-velocity U; at w-only order this is the v3 term -kT (eps+p) phi |w|^2 energy)
Outputs (results/l1_metric_derivation.json, sympy srepr strings, lambdified by l1metric.py):
  A  E_X = d/d eta of  Int dOmega sqrt(-g0) [G^{ab} - 8 pi T_f^{ab}] dh_ab/dX   for X in (H0, H1, H2, K, h0, h1)  (Einstein + fluid)
  B  the angle-integrated aether and TAL Lagrangian: frozen part (eps^2 eta^0) and the bilinear part (eps^1 eta^1) in (f, g) x (H, K, h0, h1, W, V)
  checks: B0 the frozen static part equals the v3 l2 (aether q2/8 and the TAL term) with opposite sign (L = -energy);
          B1 the frozen kinetic part equals (c14/12) vol e^{-nu}(f_t^2 + 2 g_t^2) used by l1core
Usage: python3 derive_l1_metric.py [--part A|B] [--check]
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys, time
sys.dont_write_bytecode = True
import sympy as sp
from sympy import *  # eval of stored srepr strings
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
OUT = os.path.join(TOP, "results", "l1_metric_derivation.json")
t, r, th, ph = sp.symbols("t r theta phi_", real=True)
eta, ep = sp.symbols("eta epsilon", real=True)
X = [t, r, th, ph]
nu = sp.Function("nu")(r); lam = sp.Function("lam")(r); E = sp.Function("eps")(r); P = sp.Function("p")(r); PHI = sp.Function("phis")(r)
cs2 = sp.Function("cs2")(r)
H0, H1, H2, KK, h0, h1, W, V = [sp.Function(n)(t, r) for n in ("H0", "H1", "H2", "K", "h0", "h1", "W", "V")]
f = sp.Function("f")(t, r); g = sp.Function("g")(t, r)
c1, c2, c3, c4, kT = sp.symbols("c1 c2 c3 c4 kT", real=True)
Y = sp.cos(th); dY = sp.diff(Y, th)
G0 = sp.diag(-sp.exp(nu), sp.exp(lam), r**2, r**2 * sp.sin(th)**2)
hm = sp.zeros(4, 4)
hm[0, 0] = sp.exp(nu) * H0 * Y; hm[0, 1] = hm[1, 0] = H1 * Y; hm[1, 1] = sp.exp(lam) * H2 * Y
hm[2, 2] = r**2 * KK * Y; hm[3, 3] = r**2 * sp.sin(th)**2 * KK * Y
hm[0, 2] = hm[2, 0] = h0 * dY; hm[1, 2] = hm[2, 1] = h1 * dY
METRIC_FUNCS = {"H0": H0, "H1": H1, "H2": H2, "K": KK, "h0": h0, "h1": h1}

def tr1(e, s=eta):
    """keep orders s^0 and s^1 of e"""
    e0 = e.subs(s, 0); e1 = sp.diff(e, s).subs(s, 0)
    return e0 + s * e1


CS, SN = sp.symbols("c_th s_th")
def _I(a, b):
    """Int_0^pi cos^a sin^b sin(theta) d theta"""
    if a % 2: return sp.Integer(0)
    return sp.gamma(sp.Rational(a + 1, 2)) * sp.gamma(sp.Rational(b + 2, 2)) / sp.gamma(sp.Rational(a + b + 3, 2))

def angint(e):
    """Int dOmega e  (azimuth gives 2 pi); e is a polynomial in cos, sin (sin^-1 allowed) with r,t-dependent coefficients"""
    e = sp.expand(sp.expand(e).subs({sp.cos(th): CS, sp.sin(th): SN}))
    if th in e.free_symbols: raise AssertionError("theta left after substitution")
    acc = {}
    for term in sp.Add.make_args(e):
        pd = term.as_powers_dict(); a = int(pd.get(CS, 0)); b = int(pd.get(SN, 0))
        if b < -1: raise AssertionError("non-integrable angular term")
        acc[(a, b)] = acc.get((a, b), 0) + term / (CS**a * SN**b)
    out = sum(sp.expand(c) * _I(a, b) for (a, b), c in acc.items()) * 2 * sp.pi
    return sp.expand(out)

# ---- two-parameter order bookkeeping: dicts {(i, j): coefficient} in eps^i eta^j, kept orders below
ORD = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1)]
def oadd(*ds):
    out = {}
    for d in ds:
        for k, v in d.items(): out[k] = out.get(k, 0) + v
    return out
def omul(A, B):
    out = {}
    for (i, j), a in A.items():
        if a == 0: continue
        for (k, l), b in B.items():
            if b == 0: continue
            o = (i + k, j + l)
            if o in ORD: out[o] = out.get(o, 0) + a * b
    return out
def oscale(A, c): return {k: c * v for k, v in A.items()}
def odiff(A, x): return {k: sp.diff(v, x) for k, v in A.items()}
def osum(lst): return oadd(*lst) if lst else {}
def oexp(A):
    return {k: sp.expand(v) for k, v in A.items()}

def christoffel(Gm, Gi):
    return [[[sum(Gi[a, d] * (sp.diff(Gm[d, b], X[c]) + sp.diff(Gm[d, c], X[b]) - sp.diff(Gm[b, c], X[d])) for d in range(4)) / 2
              for c in range(4)] for b in range(4)] for a in range(4)]

def part_A():
    t0 = time.time()
    Gm = G0 + eta * hm; G0i = G0.inv()
    Gi = (G0i - eta * G0i * hm * G0i).applyfunc(sp.expand)
    Gam = [[[tr1(sp.expand(x)) for x in row] for row in pl] for pl in christoffel(Gm, Gi)]
    print("Gamma", round(time.time() - t0, 1), flush=True)
    Ric = sp.zeros(4, 4)
    for b in range(4):
        for c in range(b, 4):
            e = sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c]) + sum(Gam[a][a][d] * Gam[d][b][c] - Gam[a][c][d] * Gam[d][b][a] for d in range(4)) for a in range(4))
            Ric[b, c] = Ric[c, b] = tr1(sp.expand(e))
    print("Ricci", round(time.time() - t0, 1), flush=True)
    Rs = tr1(sp.expand(sum(Gi[a, b] * Ric[a, b] for a in range(4) for b in range(4))))
    Gdn = (Ric - Rs * Gm / 2).applyfunc(lambda e: tr1(sp.expand(e)))
    Gup = sp.zeros(4, 4)
    for a in range(4):
        for b in range(a, 4):
            Gup[a, b] = Gup[b, a] = tr1(sp.expand(sum(Gi[a, c] * Gi[b, d] * Gdn[c, d] for c in range(4) for d in range(4))))
    print("G^ab", round(time.time() - t0, 1), flush=True)
    # fluid
    xi_up = [sp.Integer(0), eta * W * Y, -eta * V * sp.sin(th), sp.Integer(0)]
    Ut_sym = sp.Symbol("Ut")
    U = [Ut_sym, Ut_sym * sp.diff(xi_up[1], t), Ut_sym * sp.diff(xi_up[2], t), sp.Integer(0)]
    nrm = tr1(sp.expand(sum(Gm[a, b] * U[a] * U[b] for a in range(4) for b in range(4))))
    # U^t = e^{-nu/2} (1 + eta u1): solve the normalisation to first order
    u1 = sp.Symbol("u1"); Utx = sp.exp(-nu / 2) * (1 + eta * u1)
    eq = tr1(sp.expand(nrm.subs(Ut_sym, Utx) + 1))
    u1s = sp.solve(sp.diff(eq, eta).subs(eta, 0), u1)[0]
    Ut = sp.exp(-nu / 2) * (1 + eta * u1s); U = [tr1(sp.expand(x.subs(Ut_sym, Ut))) for x in U]
    # Lagrangian change of the metric and the density perturbation
    G0c = christoffel(G0, G0i)
    xi_dn = [sum(G0[a, b] * xi_up[b] for b in range(4)) for a in range(4)]
    nab = [[sp.diff(xi_dn[b], X[a]) - sum(G0c[c][a][b] * xi_dn[c] for c in range(4)) for b in range(4)] for a in range(4)]
    Dg = [[eta * hm[a, b] + nab[a][b] + nab[b][a] for b in range(4)] for a in range(4)]
    U0 = [sp.exp(-nu / 2), 0, 0, 0]
    q = [[G0i[a, b] + U0[a] * U0[b] for b in range(4)] for a in range(4)]
    Deps = -(E + P) * sum(q[a][b] * Dg[a][b] for a in range(4) for b in range(4)) / 2
    deps = sp.expand(Deps - xi_up[1] * sp.diff(E, r)); dp = cs2 * deps
    Tup = sp.zeros(4, 4)
    for a in range(4):
        for b in range(a, 4):
            Tup[a, b] = Tup[b, a] = tr1(sp.expand((E + P + deps + dp) * U[a] * U[b] + (P + dp) * Gi[a, b]))
    print("T_f", round(time.time() - t0, 1), flush=True)
    sg0 = sp.exp((nu + lam) / 2) * r**2          # sqrt(-g0) / sin(theta); the sin(theta) of dOmega is inside angint
    EX = {}
    for nm, Fn in METRIC_FUNCS.items():
        dh = hm.applyfunc(lambda e: sp.diff(e, Fn))
        dens = sum((sp.diff(Gup[a, b] - 8 * sp.pi * Tup[a, b], eta)) * dh[a, b] for a in range(4) for b in range(4))
        EX[nm] = angint(sg0 * dens)
        print("E_" + nm, round(time.time() - t0, 1), flush=True)
    bg0 = sp.diff(Gup[0, 0] - 8 * sp.pi * Tup[0, 0], eta, 0).subs(eta, 0)
    return dict(E_X={k: sp.srepr(v) for k, v in EX.items()}, background_tt=sp.srepr(sp.simplify(bg0)), runtime_s=round(time.time() - t0, 1),
                angle_measure="Int dOmega = 2 pi Int_0^pi sin(theta) d theta (exact Beta-function moments)")

def part_B():
    """angle-integrated aether + TAL Lagrangian at orders eps^2 eta^0 (frozen) and eps^1 eta^1 (cross); eta carries metric AND fluid"""
    t0 = time.time()
    G0i = G0.inv()
    gm = {(0, 0): G0, (0, 1): hm}
    gi = {(0, 0): G0i, (0, 1): -G0i * hm * G0i}
    Gc0 = christoffel(G0, G0i)
    # first-order Christoffel: dGamma^a_bc = (1/2) g0^{ad} (d_b h_dc + d_c h_db - d_d h_bc) - g0^{ad} h_de Gamma0^e_bc
    G1 = [[[sp.expand(sum(G0i[a, d] * (sp.diff(hm[d, b], X[c]) + sp.diff(hm[d, c], X[b]) - sp.diff(hm[b, c], X[d])) for d in range(4)) / 2
                      - sum(G0i[a, d] * hm[d, e] * Gc0[e][b][c] for d in range(4) for e in range(4)))
            for c in range(4)] for b in range(4)] for a in range(4)]
    Gam = [[[{(0, 0): Gc0[a][b][c], (0, 1): G1[a][b][c]} for c in range(4)] for b in range(4)] for a in range(4)]
    print("B Gamma", round(time.time() - t0, 1), flush=True)
    def gcomp(M, a, b): return {k: v[a, b] for k, v in M.items()}
    # unnormalised aether vector and its normalisation by the FULL metric (unit-norm constraint solved exactly)
    vv = [{(0, 0): sp.exp(-nu / 2)}, {(1, 0): sp.exp(-lam / 2) * f * Y}, {(1, 0): -g * sp.sin(th) / r}, {}]
    Q = oscale(osum([omul(gcomp(gm, a, b), omul(vv[a], vv[b])) for a in range(4) for b in range(4)]), -1)
    dl = oexp(oadd(Q, {(0, 0): -1}))
    dl2 = omul(dl, dl)
    Nn = oadd({(0, 0): 1}, oscale(dl, -sp.Rational(1, 2)), oscale(dl2, sp.Rational(3, 8)))
    u = [oexp(omul(Nn, vv[a])) for a in range(4)]
    chk = oexp(oadd(osum([omul(gcomp(gm, a, b), omul(u[a], u[b])) for a in range(4) for b in range(4)]), {(0, 0): 1}))
    nres = {k: sp.simplify(v) for k, v in chk.items()}
    print("B unit norm residual by order", {str(k): str(v) for k, v in nres.items()}, flush=True)
    assert all(v == 0 for v in nres.values()), "unit norm not satisfied"
    # nabla_a u^m
    D = [[oexp(oadd(odiff(u[m], X[a]), osum([omul(Gam[m][a][c], u[c]) for c in range(4)]))) for m in range(4)] for a in range(4)]
    Dl = [[oexp(osum([omul(gcomp(gm, n, m), D[a][m]) for m in range(4)])) for n in range(4)] for a in range(4)]
    print("B nabla u", round(time.time() - t0, 1), flush=True)
    T1 = osum([omul(gcomp(gi, a, b), omul(D[a][m], Dl[b][m])) for a in range(4) for b in range(4) for m in range(4)])
    div = osum([D[a][a] for a in range(4)]); T2 = omul(div, div)
    T3 = osum([omul(D[a][m], D[m][a]) for a in range(4) for m in range(4)])
    acc = [osum([omul(u[a], D[a][m]) for a in range(4)]) for m in range(4)]
    accl = [osum([omul(u[a], Dl[a][m]) for a in range(4)]) for m in range(4)]
    T4 = osum([omul(acc[m], accl[m]) for m in range(4)])
    Kd = oadd(oscale(T1, c1), oscale(T2, c2), oscale(T3, c3), oscale(T4, -c4))
    print("B K", round(time.time() - t0, 1), flush=True)
    trh = sp.expand(sum(G0i[a, b] * hm[a, b] for a in range(4) for b in range(4)) / 2)
    sg = {(0, 0): sp.exp((nu + lam) / 2) * r**2, (0, 1): sp.exp((nu + lam) / 2) * r**2 * trh}
    Lae = oscale(omul(Kd, sg), -1 / (16 * sp.pi))
    # TAL: kT (eps+p) phi [ (u.U)^2 - 1 ] sqrt(-g), fluid 4-velocity from the displacement (eta order)
    vf = [{(0, 0): sp.Integer(1)}, {(0, 1): sp.diff(W, t) * Y}, {(0, 1): -sp.diff(V, t) * sp.sin(th)}, {}]
    Qf = oscale(osum([omul(gcomp(gm, a, b), omul(vf[a], vf[b])) for a in range(4) for b in range(4)]), -1)
    # Qf = e^nu (1 + eta qf1) + O(eta^2): U^t = e^{-nu/2} (1 - eta qf1 / 2)
    qf1 = sp.expand(Qf.get((0, 1), 0) * sp.exp(-nu))
    Ut = {(0, 0): sp.exp(-nu / 2), (0, 1): -sp.exp(-nu / 2) * qf1 / 2}
    U = [oexp(omul(Ut, vf[a])) for a in range(4)]
    uU = oexp(osum([omul(gcomp(gm, a, b), omul(u[a], U[b])) for a in range(4) for b in range(4)]))
    print("B u.U orders", sorted(uU.keys()), "u.U(0,0) =", sp.simplify(uU.get((0, 0), 0)), flush=True)
    tal = oadd(omul(uU, uU), {(0, 0): -1})
    Ltal = oscale(omul(tal, sg), kT * (E + P) * PHI)
    out = {}
    for o in [(2, 0), (1, 1)]:
        out[o] = {"ae": angint(Lae.get(o, 0)), "tal": angint(Ltal.get(o, 0))}
        print("B angint", o, round(time.time() - t0, 1), flush=True)
    lower = {}
    for o in [(0, 0), (1, 0), (0, 1)]:
        lower[str(o)] = sp.srepr(sp.simplify(angint(oadd(Lae, Ltal).get(o, 0))))
    return dict(L20_ae=sp.srepr(out[(2, 0)]["ae"]), L20_tal=sp.srepr(out[(2, 0)]["tal"]),
                L11_ae=sp.srepr(out[(1, 1)]["ae"]), L11_tal=sp.srepr(out[(1, 1)]["tal"]), lower_orders=lower,
                unit_norm_residual={str(k): str(v) for k, v in nres.items()}, runtime_s=round(time.time() - t0, 1))

if __name__ == "__main__":
    if "--check" in sys.argv:
        D = json.load(open(OUT)); ok = True
        A = part_A(); B = part_B()
        for k in A["E_X"]: ok &= sp.simplify(eval(A["E_X"][k]) - eval(D["A"]["E_X"][k])) == 0
        for k in ("L20_ae", "L20_tal", "L11_ae", "L11_tal"): ok &= sp.simplify(eval(B[k]) - eval(D["B"][k])) == 0
        print("derive_l1_metric check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    part = sys.argv[sys.argv.index("--part") + 1] if "--part" in sys.argv else "A"
    D = json.load(open(OUT)) if os.path.exists(OUT) else {}
    if part == "A":
        D["A"] = part_A()
    elif part == "B":
        D["B"] = part_B()
    D = {**(json.load(open(OUT)) if os.path.exists(OUT) else {}), part: D[part]}
    json.dump(D, open(OUT + ".tmp", "w")); os.replace(OUT + ".tmp", OUT); print("saved part", part)
