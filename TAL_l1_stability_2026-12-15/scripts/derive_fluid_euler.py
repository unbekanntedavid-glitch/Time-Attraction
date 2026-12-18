#!/usr/bin/env python3
"""derive_fluid_euler.py - sympy derivation of the l = 1 relativistic Euler equations of the perturbed perfect fluid in the conventions of
derive_l1_metric.py (written for this study).  The Einstein-equation set used in l1metric contains the fluid acceleration only through
the Bianchi identity; for a time evolution the fluid needs its own inertia, so the first-order part of the fluid stress divergence is
formed explicitly:  Eu_b = (nabla_a T_f^a_b)^(1),  projected with the displacement directions and angle-integrated:
  Eu_W = Int dOmega sqrt(-g0) Eu_r cos(theta),   Eu_V = Int dOmega sqrt(-g0) Eu_theta (-sin(theta)),
in the gauge K = h0 = h1 = 0 with V = Vh / r, Laplace transformed (d_t -> s) and symbolised like the l1metric operators.
The fluid equation of motion with the TAL force is Eu + kappa_T T = 0 (T_W, T_V from l1metric); kappa_T is fixed and validated
numerically in coupled_td.py on the Laplace-domain responses (which satisfy the Bianchi identity of the six Einstein equations).
Output: results/l1_fluid_euler.json.   --check re-derives and compares.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys, time
sys.dont_write_bytecode = True
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
OUT = os.path.join(TOP, "results", "l1_fluid_euler.json")
import derive_l1_metric as DM
from derive_l1_metric import t, r, th, eta, X, nu, lam, E, P, cs2, H0, H1, H2, KK, h0, h1, W, V, Y, G0, hm, tr1, christoffel, angint

def derive():
    t0 = time.time()
    sub0 = {KK: 0, h0: 0, h1: 0}
    hmg = hm.subs(sub0)
    Gm = G0 + eta * hmg; G0i = G0.inv(); Gi = (G0i - eta * G0i * hmg * G0i).applyfunc(sp.expand)
    Gam = [[[tr1(sp.expand(x)) for x in row] for row in pl] for pl in christoffel(Gm, Gi)]
    print("Gamma", round(time.time() - t0, 1), flush=True)
    xi_up = [sp.Integer(0), eta * W * Y, -eta * V * sp.sin(th), sp.Integer(0)]
    Ut_sym = sp.Symbol("Ut"); U = [Ut_sym, Ut_sym * sp.diff(xi_up[1], t), Ut_sym * sp.diff(xi_up[2], t), sp.Integer(0)]
    nrm = tr1(sp.expand(sum(Gm[a, b] * U[a] * U[b] for a in range(4) for b in range(4))))
    u1 = sp.Symbol("u1"); Utx = sp.exp(-nu / 2) * (1 + eta * u1)
    eq = tr1(sp.expand(nrm.subs(Ut_sym, Utx) + 1)); u1s = sp.solve(sp.diff(eq, eta).subs(eta, 0), u1)[0]
    Ut = sp.exp(-nu / 2) * (1 + eta * u1s); U = [tr1(sp.expand(x.subs(Ut_sym, Ut))) for x in U]
    G0c = christoffel(G0, G0i)
    xi_dn = [sum(G0[a, b] * xi_up[b] for b in range(4)) for a in range(4)]
    nab = [[sp.diff(xi_dn[b], X[a]) - sum(G0c[c][a][b] * xi_dn[c] for c in range(4)) for b in range(4)] for a in range(4)]
    Dg = [[eta * hmg[a, b] + nab[a][b] + nab[b][a] for b in range(4)] for a in range(4)]
    U0 = [sp.exp(-nu / 2), 0, 0, 0]; q = [[G0i[a, b] + U0[a] * U0[b] for b in range(4)] for a in range(4)]
    Deps = -(E + P) * sum(q[a][b] * Dg[a][b] for a in range(4) for b in range(4)) / 2
    # conservative form: the Eulerian density and pressure perturbations enter as their own functions De, Pd (first order), so that
    # the pressure gradient is formed as d_r(Pd) on the grid, Pd = cs2 Delta eps - W p' (no eps'' or cs2' of the tabulated EOS)
    De = sp.Function("De")(t, r); Pd = sp.Function("Pd")(t, r)
    Tup = sp.zeros(4, 4)
    for a in range(4):
        for b in range(a, 4):
            Tup[a, b] = Tup[b, a] = tr1(sp.expand((E + P + eta * De * Y + eta * Pd * Y) * U[a] * U[b] + (P + eta * Pd * Y) * Gi[a, b]))
    print("T_f", round(time.time() - t0, 1), flush=True)
    div = []
    for b in (1, 2):
        e = sum(sp.diff(Tup[a, b], X[a]) for a in range(4)) + sum(Gam[a][a][c] * Tup[c, b] for a in range(4) for c in range(4)) \
            + sum(Gam[b][a][c] * Tup[a, c] for a in range(4) for c in range(4))
        div.append(sp.diff(sp.expand(e), eta).subs(eta, 0))
    print("div", round(time.time() - t0, 1), flush=True)
    sg0 = sp.exp((nu + lam) / 2) * r**2
    EuW = angint(sp.expand(sg0 * G0[1, 1] * div[0] * sp.cos(th)))
    EuV = angint(sp.expand(sg0 * G0[2, 2] * div[1] * (-sp.sin(th))))
    print("angint", round(time.time() - t0, 1), flush=True)
    DL = sp.diff(sp.expand(Deps), eta).subs(eta, 0)       # Lagrangian density perturbation (coefficient of cos theta below)
    DLc = sp.simplify(sp.expand(DL / sp.cos(th)))
    return {"Eu_W": sp.srepr(sp.simplify(EuW)), "Eu_V": sp.srepr(sp.simplify(EuV)), "DeltaEps": sp.srepr(DLc)}

if __name__ == "__main__":
    res = derive()
    if "--check" in sys.argv:
        D = json.load(open(OUT)); ok = all(sp.simplify(eval(res[k], sp.__dict__) - eval(D[k], sp.__dict__)) == 0 for k in res)
        print("derive_fluid_euler check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(res, open(OUT, "w"), indent=1); print("saved")
