#!/usr/bin/env python3
"""sp_weak.py - analytic weak-field (first post-Newtonian order in the compactness) values of sigma and sigma' at
linear order in the aether couplings, derived in sympy from the same radial Lagrangian as the numerical solver.
Background: n1 = nu' = 2 m/r^2, lam = 2 m/r (R = 1, M = C); f = 1 + C F(r), g = 1 + C G(r).
The Euler-Lagrange equations for (F, G) are solved exactly with a power/log ansatz inside and outside the star and
matched at r = 1; Q2 and Q4 follow by exact integration. Two density profiles (Tolman VII and uniform) are used to
show that sigma/(Omega/M) and sigma'/(Omega/M) are profile independent.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X); CC BY-NC 4.0 International.
"""
import sympy as sp

PROFILES = {
    "TolmanVII": (lambda r: sp.Rational(5, 2) * r ** 3 - sp.Rational(3, 2) * r ** 5, sp.Rational(-5, 7)),   # m/C, Omega/(M C)
    "uniform": (lambda r: r ** 3, sp.Rational(-3, 5)),
}

def _orders(exprs, syms):
    r = syms["r"]; eta = sp.Symbol("eta")
    f0, g0, f1, g1 = [syms[k] for k in ("f0", "g0", "f1", "g1")]
    n1, l, l1, n, e, pp, ph = [sp.Function(s)(r) for s in ("n1", "l", "l1", "n", "e", "pp", "ph")]
    F, G = sp.Function("F")(r), sp.Function("G")(r)
    sub = {syms["nu1"]: eta * n1, syms["lam"]: eta * l, syms["lam1"]: eta * l1, syms["nu"]: eta * n, syms["eps"]: eta * e,
           syms["p"]: eta ** 2 * pp, syms["phi"]: eta * ph, f0: 1 + eta * F, g0: 1 + eta * G, f1: eta * sp.diff(F, r), g1: eta * sp.diff(G, r)}
    s2 = sp.series(exprs["l2"].subs(sub), eta, 0, 3).removeO()
    s4 = sp.series(exprs["l4"].subs(sub), eta, 0, 3).removeO()
    return dict(o2_1=sp.expand(s2.coeff(eta, 1)), o2=sp.expand(s2.coeff(eta, 2)), o4_01=sp.expand(s4.coeff(eta, 0) + s4.coeff(eta, 1)),
                o4=sp.expand(s4.coeff(eta, 2)), F=F, G=G, n1=n1, l=l, l1=l1, e=e, ph=ph)

def weak_field(exprs, syms, c13_zero=True):
    """returns dict profile -> (sigma/C, sigma'/C, sigma/(Omega/M), sigma'/(Omega/M)) as exact sympy expressions, plus checks."""
    r = syms["r"]; c1, c2, c3, c4, kT = [syms[k] for k in ("c1", "c2", "c3", "c4", "kT")]
    O = _orders(exprs, syms); F, G, n1, l, l1 = O["F"], O["G"], O["n1"], O["l"], O["l1"]
    checks = {}
    def chk(cond, key, info=True):
        if not bool(cond):
            raise AssertionError("weak-field assertion failed: " + key)
        checks[key] = info
    chk(sp.simplify(O["o2_1"]) == 0, "W1_no_O(C)_term_in_l2_for_uniform_flow")
    chk(sp.simplify(O["o4_01"]) == 0, "W2_no_O(1),O(C)_term_in_l4")
    sub0 = {c3: -c1} if c13_zero else {}
    o2a = O["o2"].subs(kT, 0).subs(sub0); o4 = O["o4"].subs(sub0)
    EL = [sp.expand(q.lhs) for q in sp.euler_equations(o2a, [F, G], r)]
    chk(all(O["e"] not in q.atoms(sp.Function) and O["ph"] not in q.atoms(sp.Function) for q in EL), "W3_TAL_term_absent_from_O(C)_field_equations")
    LL = sp.Symbol("LL"); out = {}
    for name, (mfun, Om) in PROFILES.items():
        m_in = mfun(r)
        bg = lambda m: {n1: 2 * m / r ** 2, l: 2 * m / r, l1: sp.diff(2 * m / r, r)}
        A = sp.symbols("A0:11"); B = sp.symbols("B0:11"); lg = sp.log(r)
        Fi = A[0] + A[1] * r ** 2 + A[2] * r ** 2 * lg + A[3] * r ** 4 + A[4] * r ** 6 + A[5] * r ** 4 * lg
        Gi = B[0] + B[1] * r ** 2 + B[2] * r ** 2 * lg + B[3] * r ** 4 + B[4] * r ** 6 + B[5] * r ** 4 * lg
        Fo = A[6] / r + A[7] * lg / r + A[8] / r ** 3 + A[9] / r ** 2 + A[10] * lg / r ** 3
        Go = B[6] / r + B[7] * lg / r + B[8] / r ** 3 + B[9] / r ** 2 + B[10] * lg / r ** 3
        eqs = []
        for (Fx, Gx, m) in ((Fi, Gi, m_in), (Fo, Go, sp.Integer(1))):
            for q in EL:
                res = sp.expand((q.subs(bg(m)).subs({F: Fx, G: Gx}).doit()) * r ** 8).subs(sp.log(r), LL)
                eqs += list(sp.Poly(sp.expand(res), r, LL).coeffs())
        for X, Y in ((Fi, Fo), (Gi, Go)):
            eqs.append(sp.expand((X - Y).subs(r, 1))); eqs.append(sp.expand(sp.diff(X - Y, r).subs(r, 1)))
        unk = list(A) + list(B)
        sol = sp.solve(eqs, unk, dict=True)
        chk(len(sol) == 1, "W4_unique_solution_" + name)
        sol = sol[0]
        chk(all(sp.simplify(sol.get(s, 0)) == 0 for s in (A[2], A[5], A[7], A[10], B[2], B[5], B[7], B[10])), "W5_no_logarithmic_terms_" + name)
        free = [u for u in unk if u not in sol]
        Fi_, Gi_, Fo_, Go_ = [sp.expand(z.subs(sol).subs({u: 0 for u in free})) for z in (Fi, Gi, Fo, Go)]
        ok = True
        for (Fx, Gx, m) in ((Fi_, Gi_, m_in), (Fo_, Go_, sp.Integer(1))):
            for q in EL:
                ok &= sp.simplify(sp.expand(q.subs(bg(m)).subs({F: Fx, G: Gx}).doit())) == 0
        chk(ok, "W6_field_equations_satisfied_" + name)
        def integ(o):
            Ii = sp.integrate(sp.expand(o.subs(bg(m_in)).subs({F: Fi_, G: Gi_}).doit()), (r, 0, 1))
            Io = sp.integrate(sp.expand(o.subs(bg(sp.Integer(1))).subs({F: Fo_, G: Go_}).doit()), (r, 1, sp.oo))
            return sp.simplify(Ii + Io)
        Q2 = integ(o2a); Q4 = integ(o4)
        sig = sp.factor(-2 * Q2); sigp = sp.factor(-sig + 8 * Q4)
        out[name] = dict(sig_C=sig, sigp_C=sigp, sig_Om=sp.factor(sig / Om), sigp_Om=sp.factor(sigp / Om), Om=Om)
    tv, un = out["TolmanVII"], out["uniform"]
    chk(sp.simplify(tv["sig_Om"] - un["sig_Om"]) == 0 and sp.simplify(tv["sigp_Om"] - un["sigp_Om"]) == 0, "W7_profile_independent_sigma_and_sigma'_per_Omega/M")
    c14 = c1 + c4
    a1 = -4 * c14; a2 = -(c14 / 2) * (1 - c14 / (c1 + c2 + c3).subs(sub0))
    chk(sp.simplify(tv["sig_Om"] - (a1 - 2 * a2 / 3)) == 0, "W8_sigma_weak_equals_(alpha1-2alpha2/3)Omega/M_(Foster)")
    target = c14 * (227 * c2 ** 2 + 61 * c14 * c2 + 12 * c14 ** 2) / (15 * c2 ** 2)
    chk(sp.simplify(tv["sigp_Om"] - target) == 0, "W9_sigma'_weak=c14(227c2^2+61c14c2+12c14^2)/(15c2^2)Omega/M")
    y = sp.Symbol("y"); al1, al2 = sp.symbols("alpha1 alpha2")
    alt = -(al1 / 60) * (227 + 61 * y + 12 * y ** 2)
    chk(sp.simplify(alt.subs({al1: a1, y: c14 / c2}) - target) == 0, "W10_alpha_form_-(alpha1/60)(227+61y+12y^2),y=c14/c2")
    # TAL self-field term at O(C^2): Q2_T = -int 4 pi r^2 eps x U dr = 2 x Omega  ->  sigma_T = -4 x Omega/M
    x = sp.Symbol("x", positive=True); s = sp.Symbol("s", positive=True)
    eps_in = sp.Rational(15, 8) / sp.pi * (1 - r ** 2); m_in = PROFILES["TolmanVII"][0](r)
    U_in = m_in / r + sp.integrate((4 * sp.pi * s * eps_in.subs(r, s)), (s, r, 1))
    Q2T = sp.integrate(-4 * sp.pi * r ** 2 * eps_in * x * U_in, (r, 0, 1))
    Om_tv = -sp.integrate(m_in * 4 * sp.pi * r * eps_in, (r, 0, 1))
    chk(sp.simplify(Om_tv - PROFILES["TolmanVII"][1]) == 0, "W11_TolmanVII_Omega=-(5/7)M^2/R")
    chk(sp.simplify(Q2T - 2 * x * Om_tv) == 0, "W12_TAL_Q2=2xOmega_->_sigma_T=-4xOmega/M,_sigma'_T=-sigma_T")
    return out, checks
