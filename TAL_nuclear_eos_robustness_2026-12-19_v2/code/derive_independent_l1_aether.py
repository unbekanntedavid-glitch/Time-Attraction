#!/usr/bin/env python3
"""derive_independent_l1_aether.py — From-scratch SymPy derivation of:
  (A) Time-dependent l = 1 polar Einstein-aether + TAL perturbation dynamics (kinetic M, potential A, B, C),
  (B) O(Omega) axial aether rotation functional & ODE for a(r) = Omega_ae / Omega,
  (C) Exact O(w^2 Omega^2) analytically angle-integrated 1D radial integrands for Route 2 alpha2-hat
      (both TAL matter and Einstein-aether sectors, zero finite-difference extraction).

All expressions are derived directly from the 4D covariant action in spherical coordinates (t, r, theta, phi).
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import json, math, os, sys, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE_PATH = os.path.join(HERE, "derived_formulas.json")


class Biv:
    """Fast truncated bivariate polynomial in (w, Om) stored as dict {(pw, po): expr}."""
    __slots__ = ("d", "mw", "mo")

    def __init__(self, d=None, mw=2, mo=2):
        self.d = {k: v for k, v in (d or {}).items() if v != 0 and k[0] <= mw and k[1] <= mo}
        self.mw = mw
        self.mo = mo

    @staticmethod
    def const(expr, mw=2, mo=2):
        return Biv({(0, 0): expr}, mw, mo) if expr != 0 else Biv({}, mw, mo)

    def __add__(self, other):
        out = dict(self.d)
        for k, v in other.d.items():
            nv = out.get(k, sp.Integer(0)) + v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return Biv(out, self.mw, self.mo)

    def __sub__(self, other):
        out = dict(self.d)
        for k, v in other.d.items():
            nv = out.get(k, sp.Integer(0)) - v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return Biv(out, self.mw, self.mo)

    def __neg__(self):
        return Biv({k: -v for k, v in self.d.items()}, self.mw, self.mo)

    def scale(self, c):
        if c == 0 or not self.d:
            return Biv({}, self.mw, self.mo)
        return Biv({k: c * v for k, v in self.d.items()}, self.mw, self.mo)

    def __mul__(self, other):
        if not self.d or not other.d:
            return Biv({}, self.mw, self.mo)
        out = {}
        mw, mo = self.mw, self.mo
        for (wa, oa), ca in self.d.items():
            for (wb, ob), cb in other.d.items():
                if wa + wb <= mw and oa + ob <= mo:
                    key = (wa + wb, oa + ob)
                    out[key] = out.get(key, sp.Integer(0)) + ca * cb
        return Biv(out, mw, mo)

    def diff(self, var):
        return Biv({k: sp.diff(v, var) for k, v in self.d.items()}, self.mw, self.mo)

    def subs(self, rep):
        return Biv({k: v.subs(rep) for k, v in self.d.items()}, self.mw, self.mo)

    def expand(self):
        return Biv({k: sp.expand(v) for k, v in self.d.items()}, self.mw, self.mo)

    def coeff(self, pw, po):
        return self.d.get((pw, po), sp.Integer(0))

    def inv(self):
        """1 / (c0 * (1 + delta)) = (1/c0) * (1 - delta + delta^2 - ...) up to (mw, mo)."""
        c0 = self.d[(0, 0)]
        inv_c0 = 1 / c0
        delta = Biv({k: v * inv_c0 for k, v in self.d.items() if k != (0, 0)}, self.mw, self.mo)
        res = Biv({(0, 0): sp.Integer(1)}, self.mw, self.mo)
        term = Biv({(0, 0): sp.Integer(1)}, self.mw, self.mo)
        for k in range(1, self.mw + self.mo + 1):
            term = -(term * delta)
            if not term.d:
                break
            res = res + term
        return res.scale(inv_c0)

    def sqrt_unit(self):
        """sqrt(1 + delta) = 1 + (1/2) delta - (1/8) delta^2 + (1/16) delta^3 - (5/128) delta^4."""
        delta = Biv({k: v for k, v in self.d.items() if k != (0, 0)}, self.mw, self.mo)
        coefs = [sp.Integer(1), sp.Rational(1, 2), sp.Rational(-1, 8), sp.Rational(1, 16), sp.Rational(-5, 128)]
        res = Biv({(0, 0): sp.Integer(1)}, self.mw, self.mo)
        p = Biv({(0, 0): sp.Integer(1)}, self.mw, self.mo)
        for k in range(1, min(len(coefs), self.mw + self.mo + 1)):
            p = p * delta
            if not p.d:
                break
            res = res + p.scale(coefs[k])
        return res

    def inv_sqrt_unit(self):
        """(1 + delta)^(-1/2) = 1 - (1/2) delta + (3/8) delta^2 - (5/16) delta^3 + (35/128) delta^4."""
        delta = Biv({k: v for k, v in self.d.items() if k != (0, 0)}, self.mw, self.mo)
        coefs = [sp.Integer(1), sp.Rational(-1, 2), sp.Rational(3, 8), sp.Rational(-5, 16), sp.Rational(35, 128)]
        res = Biv({(0, 0): sp.Integer(1)}, self.mw, self.mo)
        p = Biv({(0, 0): sp.Integer(1)}, self.mw, self.mo)
        for k in range(1, min(len(coefs), self.mw + self.mo + 1)):
            p = p * delta
            if not p.d:
                break
            res = res + p.scale(coefs[k])
        return res


# Exact Beta-function trig integral cache for fast analytic integration
_PHI_CACHE = {}
_TH_CACHE = {}


def _int_phi(mc, ms):
    if mc % 2 == 1 or ms % 2 == 1:
        return sp.Integer(0)
    k = (mc, ms)
    if k not in _PHI_CACHE:
        _PHI_CACHE[k] = 2 * sp.gamma(sp.Rational(mc + 1, 2)) * sp.gamma(sp.Rational(ms + 1, 2)) / sp.gamma(sp.Rational(mc + ms, 2) + 1)
    return _PHI_CACHE[k]


def _int_th(mc, ms):
    if mc % 2 == 1:
        return sp.Integer(0)
    k = (mc, ms)
    if k not in _TH_CACHE:
        _TH_CACHE[k] = sp.gamma(sp.Rational(mc + 1, 2)) * sp.gamma(sp.Rational(ms + 1, 2)) / sp.gamma(sp.Rational(mc + ms, 2) + 1)
    return _TH_CACHE[k]


def trig_int_th_ph(expr, th, ph):
    """Exact analytic integration of trigonometric rational functions in (th, ph) over [0, pi] x [0, 2*pi].
    Handles coordinate-singularity cancellations (cos^2 th + sin^2 th = 1) identically before integrating."""
    if expr == 0:
        return sp.Integer(0)
    cp, sp_ = sp.Symbol("_cp"), sp.Symbol("_sp")
    ct, st = sp.Symbol("_ct"), sp.Symbol("_st")
    e = sp.expand(expr.subs({sp.cos(ph): cp, sp.sin(ph): sp_, sp.cos(th): ct, sp.sin(th): st}))
    if not ({cp, sp_, ct, st} & e.atoms()):
        return sp.expand(4 * sp.pi * e)
    num, den = sp.fraction(sp.together(e))
    p_den = sp.Poly(den, st)
    deg_st = p_den.total_degree() if (p_den.is_monomial and p_den.total_degree() > 0) else 0
    den_rem = den / st**deg_st if deg_st > 0 else den

    # 1. Exact phi integration over [0, 2*pi]
    p_phi = sp.Poly(sp.expand(num), cp, sp_)
    num_th = sp.Integer(0)
    for (mc_p, ms_p), c_p in p_phi.terms():
        vp = _int_phi(mc_p, ms_p)
        if vp != 0:
            num_th += vp * c_p
    if num_th == 0:
        return sp.Integer(0)

    # 2. Reduce even powers of cos(th) via ct^2 = 1 - st^2 (odd powers integrate to 0 over [0, pi])
    #    This cancels every coordinate singularity (ct^2 + st^2 - 1) / st^k identically!
    p_ct = sp.Poly(sp.expand(num_th), ct)
    num_st = sp.Integer(0)
    for (mc_t,), c_t in p_ct.terms():
        if mc_t % 2 == 0:
            num_st += c_t * (1 - st**2)**(mc_t // 2)
    if num_st == 0:
        return sp.Integer(0)

    # 3. Exact theta integration over [0, pi]
    p_st = sp.Poly(sp.expand(num_st), st)
    total = sp.Integer(0)
    for (ms_t,), coef in p_st.terms():
        ms_net = ms_t - deg_st
        if ms_net < 0:
            raise ValueError(f"Non-integrable sin(th)^{ms_net} in angular integrand after trig reduction!")
        vt = _int_th(0, ms_net)
        if vt != 0:
            total += vt * coef
    return sp.expand(total / den_rem)

def derive_part_A_l1():
    """Derive time-dependent l = 1 polar aether + TAL quadratic Lagrangian from the 4D covariant action."""
    t, r, th, ph, ep = sp.symbols("t r theta phi epsilon", positive=True)
    c1, c2, c3, c4, kT = sp.symbols("c1 c2 c3 c4 kT", real=True)
    nu = sp.Function("nu")(r)
    lam = sp.Function("lam")(r)
    f = sp.Function("f")(t, r)
    g = sp.Function("g")(t, r)

    X = [t, r, th, ph]
    G = sp.diag(-sp.exp(nu), sp.exp(lam), r**2, r**2 * sp.sin(th)**2)
    Gi = G.inv()

    def d(e, a):
        return sp.diff(e, X[a])

    Gam = [[[sp.simplify(sum(Gi[m, k] * (d(G[k, a], b) + d(G[k, b], a) - d(G[a, b], k)) for k in range(4)) / 2)
             for b in range(4)] for a in range(4)] for m in range(4)]

    Wr = ep * f * sp.cos(th)
    Wt = -ep * g * sp.sin(th)
    U = [sp.exp(-nu / 2) * sp.sqrt(1 + Wr**2 + Wt**2), sp.exp(-lam / 2) * Wr, Wt / r, sp.Integer(0)]

    u_norm = sp.simplify(sum(G[m, m] * U[m]**2 for m in range(4)) + 1)

    D = [[d(U[m], a) + sum(Gam[m][a][b] * U[b] for b in range(4)) for m in range(4)] for a in range(4)]
    T1 = sum(Gi[a, a] * G[m, m] * D[a][m]**2 for a in range(4) for m in range(4))
    T2 = sum(D[a][a] for a in range(4))**2
    T3 = sum(D[a][m] * D[m][a] for a in range(4) for m in range(4))
    T4 = sum(G[m, m] * (sum(U[a] * D[a][m] for a in range(4)))**2 for m in range(4))
    K_ae = c1 * T1 + c2 * T2 + c3 * T3 - c4 * T4

    Dl = [[G[b, b] * D[a][b] for b in range(4)] for a in range(4)]
    F2 = sum(Gi[a, a] * Gi[b, b] * (Dl[a][b] - Dl[b][a])**2 for a in range(4) for b in range(4))

    nuv, lamv, nu1, lam1 = sp.symbols("nu lam nu1 lam1", real=True)
    f0, g0, f1, g1, ft, gt = sp.symbols("f0 g0 f1 g1 ft gt", real=True)
    epsv, pv, phiv = sp.symbols("eps p phi0", real=True)
    rep = {
        sp.Derivative(nu, r): nu1, sp.Derivative(lam, r): lam1,
        sp.Derivative(f, r): f1, sp.Derivative(g, r): g1,
        sp.Derivative(f, t): ft, sp.Derivative(g, t): gt,
        nu: nuv, lam: lamv, f: f0, g: g0,
    }

    ser_K = sp.series(K_ae, ep, 0, 3).removeO()
    K0 = sp.expand(ser_K.coeff(ep, 0).subs(rep))
    K1 = sp.expand(ser_K.coeff(ep, 1).subs(rep))
    K2 = sp.expand(ser_K.coeff(ep, 2).subs(rep))

    ser_M = sp.series(c1 * (T1 - T3) - c1 * F2 / 2, ep, 0, 3).removeO()
    M0 = sp.simplify(ser_M.coeff(ep, 0).subs(rep))
    M2_int = sp.simplify(trig_int_th_ph(sp.expand(ser_M.coeff(ep, 2).subs(rep)) * sp.sin(th), th, ph))

    vol = sp.exp((nuv + lamv) / 2) * r**2
    L_ae_2 = sp.simplify(-vol / (16 * sp.pi) * trig_int_th_ph(K2 * sp.sin(th), th, ph))
    L_tal_2 = sp.simplify(kT * vol * phiv * (epsv + pv) * trig_int_th_ph((f0**2 * sp.cos(th)**2 + g0**2 * sp.sin(th)**2) * sp.sin(th), th, ph))
    L_tot_2 = sp.expand(L_ae_2 + L_tal_2)

    T_kin = sp.expand(L_tot_2 - L_tot_2.subs({ft: 0, gt: 0}))
    cross_check = sp.simplify(
        sum(sp.diff(L_tot_2, v1, v2) for v1 in (ft, gt) for v2 in (f0, g0, f1, g1))
    )
    E2 = sp.expand(-L_tot_2.subs({ft: 0, gt: 0}))

    y0 = [f0, g0]
    y1 = [f1, g1]
    yd = [ft, gt]
    M_mat = [[sp.simplify(sp.diff(T_kin, a, b)) for b in yd] for a in yd]
    A_mat = [[sp.simplify(sp.diff(E2, a, b)) for b in y1] for a in y1]
    B_mat = [[sp.simplify(sp.diff(E2, a, b)) for b in y0] for a in y1]
    C_mat = [[sp.simplify(sp.diff(E2, a, b)) for b in y0] for a in y0]

    q0 = sp.simplify(trig_int_th_ph(K0 * sp.sin(th), th, ph) / (2 * sp.pi))

    return dict(
        u_norm=str(u_norm),
        K1=str(sp.simplify(K1)),
        M0=str(M0),
        M2_int=str(M2_int),
        cross_check=str(cross_check),
        q0=str(q0),
        M_mat=[[str(x) for x in row] for row in M_mat],
        A_mat=[[str(x) for x in row] for row in A_mat],
        B_mat=[[str(x) for x in row] for row in B_mat],
        C_mat=[[str(x) for x in row] for row in C_mat],
    )


def derive_part_B_C_route2():
    """Fast dict-based Biv derivation of O(Om^2) axial aether functional and O(w^2 Om^2) Route 2 alpha2-hat."""
    r, th, ph = sp.symbols("r theta phi", positive=True)
    c1, c2, c3, c4, kT = sp.symbols("c1 c2 c3 c4 kT", real=True)
    nu, nu1, lam, lam1 = sp.symbols("nu nu1 lam lam1", real=True)
    wb, wb1 = sp.symbols("wb wb1", real=True)
    h2, h2_1, k2, k2_1, m2, m2_1 = sp.symbols("h2 h2_1 k2 k2_1 m2 m2_1", real=True)
    p2, dedp, eps, p, phi0, phi02 = sp.symbols("p2 dedp eps p phi0 phi02", real=True)
    f, f1, g, g1, a, a1 = sp.symbols("f f1 g g1 a a1", real=True)

    f_r = sp.Function("_f")(r); g_r = sp.Function("_g")(r); a_r = sp.Function("_a")(r)
    nu_r = sp.Function("_nu")(r); lam_r = sp.Function("_lam")(r); wb_r = sp.Function("_wb")(r)
    h2_r = sp.Function("_h2")(r); k2_r = sp.Function("_k2")(r); m2_r = sp.Function("_m2")(r)
    sub_r = {
        sp.Derivative(nu_r, r): nu1, sp.Derivative(lam_r, r): lam1, sp.Derivative(wb_r, r): wb1,
        sp.Derivative(h2_r, r): h2_1, sp.Derivative(k2_r, r): k2_1, sp.Derivative(m2_r, r): m2_1,
        sp.Derivative(f_r, r): f1, sp.Derivative(g_r, r): g1, sp.Derivative(a_r, r): a1,
        nu_r: nu, lam_r: lam, wb_r: wb, h2_r: h2, k2_r: k2, m2_r: m2, f_r: f, g_r: g, a_r: a,
    }

    s, c = sp.sin(th), sp.cos(th)
    P2 = (3 * c**2 - 1) / 2
    en = sp.exp(nu_r)
    el = sp.exp(lam_r)
    mm = m2_r * el / r

    # Metric as Biv(mw=2, mo=2) — metric only has w=0 terms
    g00 = Biv({(0, 0): -en, (0, 2): -2 * en * h2_r * P2 + r**2 * s**2 * wb_r**2})
    g03 = Biv({(0, 1): -r**2 * s**2 * wb_r})
    g11 = Biv({(0, 0): el, (0, 2): 2 * el * mm * P2})
    g22 = Biv({(0, 0): r**2, (0, 2): 2 * r**2 * k2_r * P2})
    g33 = Biv({(0, 0): r**2 * s**2, (0, 2): 2 * r**2 * s**2 * k2_r * P2})

    Z = Biv({})
    Gmat = [[g00, Z, Z, g03], [Z, g11, Z, Z], [Z, Z, g22, Z], [g03, Z, Z, g33]]

    det03 = g00 * g33 - g03 * g03
    inv_det03 = det03.inv()
    gi00 = g33 * inv_det03
    gi33 = g00 * inv_det03
    gi03 = (-g03) * inv_det03
    gi11 = g11.inv()
    gi22 = g22.inv()
    Gimat = [[gi00, Z, Z, gi03], [Z, gi11, Z, Z], [Z, Z, gi22, Z], [gi03, Z, Z, gi33]]

    sqg = Biv({
        (0, 0): sp.exp((nu + lam) / 2) * r**2 * s,
        (0, 2): sp.exp((nu + lam) / 2) * r**2 * s * (h2 + m2 * sp.exp(lam) / r + 2 * k2) * P2,
    })

    X = [sp.Symbol("_t"), r, th, ph]
    dG = [[[Z if (k in (0, 3) or not Gmat[i][j].d) else Gmat[i][j].diff(X[k]) for k in range(4)]
           for j in range(4)] for i in range(4)]

    Gam = [[Z for _ in range(4)] for _ in range(4)]
    Gam3 = [[[Z for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for m_ in range(4):
        for a_ in range(4):
            for b_ in range(a_, 4):
                val = Z
                for k_ in range(4):
                    if not Gimat[m_][k_].d:
                        continue
                    br = dG[k_][a_][b_] + dG[k_][b_][a_] - dG[a_][b_][k_]
                    if br.d:
                        val = val + (Gimat[m_][k_] * br).scale(sp.Rational(1, 2))
                val = val.subs(sub_r)
                Gam3[m_][a_][b_] = val
                Gam3[m_][b_][a_] = val

    G_s = [[Gmat[i][j].subs(sub_r) for j in range(4)] for i in range(4)]
    Gi_s = [[Gimat[i][j].subs(sub_r) for j in range(4)] for i in range(4)]

    # Precompute 1/sqrt(g11), 1/sqrt(g22), 1/sqrt(g33)
    inv_sq_g11 = Biv({(0, 0): sp.Integer(1), (0, 2): 2 * mm * P2}).inv_sqrt_unit().scale(sp.exp(-lam_r / 2))
    inv_sq_g22 = Biv({(0, 0): sp.Integer(1), (0, 2): 2 * k2_r * P2}).inv_sqrt_unit().scale(1 / r)
    inv_sq_g33 = Biv({(0, 0): sp.Integer(1), (0, 2): 2 * k2_r * P2}).inv_sqrt_unit().scale(1 / (r * s))
    inv_neg_g00 = (-g00).inv()

    def eval_psi(psi_val):
        if psi_val == 0:
            wn, wt, wp = c, -s, sp.Integer(0)
        else:
            wn, wt, wp = s * sp.cos(ph), c * sp.cos(ph), -sp.sin(ph)

        c0 = r * s * sp.exp(-nu_r / 2)
        Wr = Biv({(1, 0): f_r * wn})
        Wt = Biv({(1, 0): g_r * wt})
        Wp = Biv({(1, 0): g_r * wp, (0, 1): c0 * a_r})

        u1 = Wr * inv_sq_g11
        u2 = Wt * inv_sq_g22
        u3 = Wp * inv_sq_g33
        W2 = Wr * Wr + Wt * Wt + Wp * Wp
        one = Biv({(0, 0): sp.Integer(1)})
        disc = g03 * g03 * u3 * u3 - g00 * (one + W2)
        disc_unit = disc.scale(sp.exp(-nu_r))
        sq_disc = disc_unit.sqrt_unit().scale(sp.exp(nu_r / 2))
        u0 = (g03 * u3 + sq_disc) * inv_neg_g00

        U_fn = [u0, u1, u2, u3]
        U_s = [u.subs(sub_r) for u in U_fn]

        D = [[Z for _ in range(4)] for _ in range(4)]
        for a_ in range(4):
            for m_ in range(4):
                term = Z if a_ == 0 else U_fn[m_].diff(X[a_]).subs(sub_r)
                for b_ in range(4):
                    if Gam3[m_][a_][b_].d and U_s[b_].d:
                        term = term + Gam3[m_][a_][b_] * U_s[b_]
                D[a_][m_] = term

        T1 = Z
        for a_ in range(4):
            for b_ in range(4):
                if not Gi_s[a_][b_].d:
                    continue
                for m_ in range(4):
                    for n_ in range(4):
                        if G_s[m_][n_].d and D[a_][m_].d and D[b_][n_].d:
                            T1 = T1 + (Gi_s[a_][b_] * G_s[m_][n_]) * (D[a_][m_] * D[b_][n_])

        trD = D[0][0] + D[1][1] + D[2][2] + D[3][3]
        T2 = trD * trD

        T3 = Z
        for a_ in range(4):
            for m_ in range(4):
                if D[a_][m_].d and D[m_][a_].d:
                    T3 = T3 + D[a_][m_] * D[m_][a_]

        acc_u = [Z for _ in range(4)]
        for m_ in range(4):
            for a_ in range(4):
                if U_s[a_].d and D[a_][m_].d:
                    acc_u[m_] = acc_u[m_] + U_s[a_] * D[a_][m_]
        T4 = Z
        for m_ in range(4):
            for n_ in range(4):
                if G_s[m_][n_].d and acc_u[m_].d and acc_u[n_].d:
                    T4 = T4 + G_s[m_][n_] * (acc_u[m_] * acc_u[n_])

        ae_02 = {}
        ae_22 = {}
        for name, T_term, sign in (("c1", T1, -1), ("c2", T2, -1), ("c3", T3, -1), ("c4", T4, +1)):
            dens = sqg * T_term
            if psi_val == 0:
                ae_02[name] = sp.expand(sign * trig_int_th_ph(dens.coeff(0, 2), th, ph) / (16 * sp.pi))
            ae_22[name] = sp.expand(sign * trig_int_th_ph(dens.coeff(2, 2), th, ph) / (16 * sp.pi))

        # TAL matter Lagrangian
        neg_norm_fl = -(G_s[0][0] + G_s[0][3] * Biv({(0, 1): sp.Integer(2)}) + G_s[3][3] * Biv({(0, 2): sp.Integer(1)}))
        uf_t = neg_norm_fl.scale(sp.exp(-nu)).inv_sqrt_unit().scale(sp.exp(-nu / 2))
        uf_p = uf_t * Biv({(0, 1): sp.Integer(1)})
        gam_rel = -((G_s[0][0] * U_s[0] + G_s[0][3] * U_s[3]) * uf_t + (G_s[0][3] * U_s[0] + G_s[3][3] * U_s[3]) * uf_p)
        gam2 = gam_rel * gam_rel
        dP_b = Biv({(0, 2): (eps + p) * p2 * P2})
        dE_b = dP_b.scale(dedp)
        e_b = Biv({(0, 0): eps}) + dE_b
        p_b = Biv({(0, 0): p}) + dP_b
        phi_b = Biv({(0, 0): phi0, (0, 2): phi02 * P2})
        tal_dens = sqg * phi_b * ((e_b + p_b) * gam2 - p_b)

        tal_02 = sp.expand(trig_int_th_ph(tal_dens.coeff(0, 2), th, ph)) if psi_val == 0 else None
        tal_22 = sp.expand(trig_int_th_ph(tal_dens.coeff(2, 2), th, ph))
        return ae_02, ae_22, tal_02, tal_22

    t0 = time.time()
    ae02_0, ae22_0, tal02_0, tal22_0 = eval_psi(0)
    print(f"  psi=0 derived in {time.time() - t0:.1f}s", flush=True)
    t1 = time.time()
    _, ae22_pi2, _, tal22_pi2 = eval_psi(sp.pi / 2)
    print(f"  psi=pi/2 derived in {time.time() - t1:.1f}s", flush=True)

    L_ax_ae = c1 * ae02_0["c1"] + c2 * ae02_0["c2"] + c3 * ae02_0["c3"] + c4 * ae02_0["c4"]
    L_ax_tot = sp.expand(L_ax_ae + kT * tal02_0)
    ax_K = sp.simplify(sp.diff(L_ax_tot, a1, 2))
    ax_B = sp.simplify(sp.diff(L_ax_tot, a1, a))
    ax_Q = sp.simplify(sp.diff(L_ax_tot, a, 2))
    ax_S0 = sp.simplify(sp.diff(L_ax_tot, a).subs({a: 0, a1: 0}))
    ax_S1 = sp.simplify(sp.diff(L_ax_tot, a1).subs({a: 0, a1: 0}))

    dL_ae = {k: sp.expand(ae22_0[k] - ae22_pi2[k]) for k in ("c1", "c2", "c3", "c4")}
    dL_tal = sp.expand(tal22_0 - tal22_pi2)

    return dict(
        axial=dict(
            ae_c1=str(sp.simplify(ae02_0["c1"])), ae_c2=str(sp.simplify(ae02_0["c2"])),
            ae_c3=str(sp.simplify(ae02_0["c3"])), ae_c4=str(sp.simplify(ae02_0["c4"])),
            tal=str(sp.simplify(tal02_0)),
            K=str(ax_K), B=str(ax_B), Q=str(ax_Q), S0=str(ax_S0), S1=str(ax_S1),
        ),
        dL_ae={k: str(v) for k, v in dL_ae.items()},
        dL_tal=str(dL_tal),
    )


def derive_all(save=True):
    t0 = time.time()
    print("[1/2] Deriving time-dependent l=1 polar dynamics from 4D covariant action...", flush=True)
    partA = derive_part_A_l1()
    print(f"  Part A done in {time.time() - t0:.1f}s", flush=True)
    t1 = time.time()
    print("[2/2] Deriving exact O(Om^2) axial aether & O(w^2 Om^2) Route 2 alpha2-hat radial integrands...", flush=True)
    partBC = derive_part_B_C_route2()
    print(f"  Part B+C done in {time.time() - t1:.1f}s", flush=True)
    out = dict(part_A_l1=partA, part_BC_route2=partBC)
    if save:
        with open(CACHE_PATH, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=2)
        print(f"Saved derived formulas to {CACHE_PATH} ({os.path.getsize(CACHE_PATH)} bytes)", flush=True)
    return out


if __name__ == "__main__":
    derive_all(save=True)
