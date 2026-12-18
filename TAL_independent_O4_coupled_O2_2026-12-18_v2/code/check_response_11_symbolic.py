#!/usr/bin/env python3
"""check_response_11_symbolic.py - Live SymPy verification that the O(w Omega) (1,1) aether
response fields (D for psi=0; Pp, Qq, Kk for psi=90) have identically vanishing linear source
in both the aether Lagrangian densities (derivation/b2v2_psi0.pkl, derivation/b2v2_psi90.pkl)
and the TAL scalar coupling j = sqrt(-g) * ((eps + P) * gamma^2 - P).

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
"""
import json
import os
import pickle
import sys
import time
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def exact_sphere_integral(expr, th, ph):
    """Exact symbolic integral over ph in [0, 2*pi] and th in [0, pi].
    Uses sin(th) > 0 on (0, pi) so Abs(sin(th)) = sin(th); odd trig powers integrate to 0,
    even powers are evaluated analytically via the Beta function.
    """
    if expr == 0:
        return sp.Integer(0)
    st = sp.Symbol("_st", positive=True)
    ct, sp_, cp = sp.symbols("_ct _sp _cp", real=True)
    e = expr.xreplace({
        sp.Abs(sp.sin(th)): st,
        sp.sin(th): st,
        sp.cos(th): ct,
        sp.sin(ph): sp_,
        sp.cos(ph): cp,
    })
    e = e.xreplace({sp.Abs(st): st})
    assert th not in e.free_symbols and ph not in e.free_symbols, (
        f"Unexpected remaining angular symbols: {e.free_symbols}"
    )
    num, den = sp.fraction(sp.together(e))
    den_pow = 0
    if den != 1 and st in den.free_symbols:
        p_den = sp.Poly(den, st)
        if len(p_den.terms()) == 1:
            den_pow = p_den.terms()[0][0][0]
            den_rest = p_den.terms()[0][1]
        else:
            raise ValueError(f"Unexpected angular denominator: {den}")
    else:
        den_rest = den
    poly = sp.Poly(sp.expand(num), st, ct, sp_, cp)
    total = sp.Integer(0)
    for (a, b, c, d), coeff in poly.terms():
        if c % 2 == 1 or d % 2 == 1 or b % 2 == 1:
            continue
        a_eff = a - den_pow
        assert a_eff >= 0, f"Singular sin(th)^{a_eff} in surviving even term"
        iph = 2 * sp.beta(sp.Rational(c + 1, 2), sp.Rational(d + 1, 2))
        ith = sp.beta(sp.Rational(a_eff + 1, 2), sp.Rational(b + 1, 2))
        total += coeff * iph * ith
    return sp.simplify(total / den_rest)


def _check_aether_pickles(root_dir, th, ph):
    out = {}
    for psi, rfs in (("0", ["D"]), ("90", ["Pp", "Qq", "Kk"])):
        pkl_path = os.path.join(root_dir, "derivation", f"b2v2_psi{psi}.pkl")
        with open(pkl_path, "rb") as f:
            d = pickle.load(f)
        e22 = d["dens"][(2, 2)]
        rf_atoms = sorted(
            [
                a for a in e22.atoms(sp.Function, sp.Derivative)
                if any(
                    str(a).startswith(rf + "(") or str(a).startswith("Derivative(" + rf + "(")
                    for rf in rfs
                )
            ],
            key=str,
        )
        assert rf_atoms, f"No response-field atoms found in b2v2_psi{psi}.pkl"
        subs_zero = {a: 0 for a in rf_atoms}
        per_atom = {}
        for a in rf_atoms:
            dum = sp.Symbol("__dum__")
            deriv = sp.diff(e22.xreplace({a: dum}), dum).xreplace({**subs_zero, dum: 0})
            val = exact_sphere_integral(deriv, th, ph)
            assert val == 0, f"Nonzero aether (1,1) linear source for psi={psi}, {a}: {val}"
            per_atom[str(a)] = str(val)
        out[f"psi{psi}"] = per_atom
    return out


def _check_scalar_coupling(r, th, ph):
    fn = lambda n: sp.Function(n)(r)
    nu, m, wb, F, G, A = [fn(n) for n in ("nu", "m", "wb", "F", "G", "A")]
    h0, h2, k2, m0, m2 = [fn(n) for n in ("h0", "h2", "k2", "m0", "m2")]
    e0, P0, E1 = fn("e0"), fn("P0"), fn("E1")
    C2 = sp.Symbol("C2")
    NW, NO = 2, 2

    class PD:
        def __init__(self, d=None):
            self.d = {k: v for k, v in (d or {}).items() if v != 0}
        @staticmethod
        def c(x):
            return PD({(0, 0): x})
        def __add__(self, o):
            o = o if isinstance(o, PD) else PD.c(o)
            d = dict(self.d)
            for k, v in o.d.items():
                d[k] = d.get(k, 0) + v
            return PD(d)
        __radd__ = __add__
        def __neg__(self):
            return PD({k: -v for k, v in self.d.items()})
        def __sub__(self, o):
            return self + (-(o if isinstance(o, PD) else PD.c(o)))
        def __rsub__(self, o):
            return PD.c(o) - self
        def __mul__(self, o):
            if not isinstance(o, PD):
                return PD({k: v * o for k, v in self.d.items()})
            d = {}
            for (i, j), a in self.d.items():
                for (k, l), b in o.d.items():
                    if i + k <= NW and j + l <= NO:
                        d[(i + k, j + l)] = d.get((i + k, j + l), 0) + a * b
            return PD(d)
        __rmul__ = __mul__
        def split(self):
            x0 = self.d.get((0, 0), 0)
            rest = PD({k: v for k, v in self.d.items() if k != (0, 0)})
            return x0, rest

    def pd_pow(x, p):
        x0, dl = x.split()
        out = PD.c(x0 ** p)
        term = PD.c(1)
        coef = sp.Integer(1)
        for n in range(1, NW + NO + 1):
            coef = coef * (p - n + 1) / n
            term = term * dl
            out = out + term * (coef * x0 ** (p - n))
        return out

    W_ = lambda e: PD({(0, 1): e})
    W2 = lambda e: PD({(0, 2): e})
    Wv = lambda e: PD({(1, 0): e})
    WW = lambda e: PD({(1, 1): e})
    P2 = (3 * sp.cos(th) ** 2 - 1) / 2
    s2 = sp.sin(th) ** 2
    h = W2(h0 + h2 * P2)
    k = W2(k2 * P2)
    mt = W2(m0 + m2 * P2)
    om = W_(wb)
    Z = PD()
    g = [[Z] * 4 for _ in range(4)]
    g[0][0] = PD.c(-sp.exp(nu)) + h * (-2 * sp.exp(nu)) + om * om * (r ** 2 * s2)
    g[0][3] = g[3][0] = om * (-r ** 2 * s2)
    g[1][1] = pd_pow(PD.c(1) - mt * (2 / (r - 2 * m)), -1) * (1 / (1 - 2 * m / r))
    g[2][2] = (PD.c(1) + 2 * k) * r ** 2
    g[3][3] = (PD.c(1) + 2 * k) * (r ** 2 * s2)
    bdet = g[0][0] * g[3][3] - g[0][3] * g[0][3]
    sqg = pd_pow(-(bdet * g[1][1] * g[2][2]), sp.Rational(1, 2))
    W1 = PD({(0, 1): 1})
    mg = -(g[0][0] + W1 * g[0][3] * 2 + W1 * W1 * g[3][3])
    utm = pd_pow(mg, -sp.Rational(1, 2))
    Xs = mg * sp.exp(-nu) - 1
    _, Xd = Xs.split()
    dH = Xd * (-sp.Rational(1, 2)) + Xd * Xd * sp.Rational(1, 4) - W2(C2)
    eps = PD.c(e0) + dH * E1
    P = PD.c(P0) + dH * (e0 + P0)

    out = {}
    for psi in ("0", "90"):
        if psi == "0":
            D = fn("D")
            rf_funcs = [D]
            Ur = Wv(F * sp.cos(th))
            Uth = Wv(-G * sp.sin(th) / r)
            Uph = W_(A) + WW(D * sp.cos(th))
        else:
            Pp, Qq, Kk = fn("Pp"), fn("Qq"), fn("Kk")
            rf_funcs = [Pp, Qq, Kk]
            Y = sp.sin(th) * sp.cos(th) * sp.cos(ph)
            Ur = Wv(F * sp.sin(th) * sp.cos(ph)) + WW(Pp * sp.sin(th) * sp.sin(ph))
            Uth = Wv(G * sp.cos(th) * sp.cos(ph) / r) + WW(
                Qq * sp.cos(th) * sp.sin(ph) / r - Kk * sp.diff(Y, ph) / (r ** 2 * sp.sin(th))
            )
            Uph = Wv(-G * sp.sin(ph) / (r * sp.sin(th))) + W_(A) + WW(
                Qq * sp.cos(ph) / (r * sp.sin(th)) + Kk * sp.diff(Y, th) / (r ** 2 * sp.sin(th))
            )
        a_ = g[0][0]
        b_ = g[0][3] * Uph * 2
        c_ = g[1][1] * Ur * Ur + g[2][2] * Uth * Uth + g[3][3] * Uph * Uph + 1
        disc = b_ * b_ - a_ * c_ * 4
        Ut = (-(b_) - pd_pow(disc, sp.Rational(1, 2))) * pd_pow(a_ * 2, -1)
        gam = -((g[0][0] + W1 * g[0][3]) * Ut + (g[0][3] + W1 * g[3][3]) * Uph) * utm
        j = sqg * ((eps + P) * gam * gam - P)

        subs_zero = {f: 0 for f in rf_funcs}
        per_key = {}
        for key in ((1, 1), (2, 2)):
            jk = j.d.get(key, sp.Integer(0))
            rec = {}
            for f in rf_funcs:
                dum = sp.Symbol("__dum__")
                deriv = (
                    sp.diff(jk.xreplace({f: dum}), dum).xreplace({**subs_zero, dum: 0})
                    if jk != 0
                    else sp.Integer(0)
                )
                v_l0 = exact_sphere_integral(deriv, th, ph)
                v_p2 = exact_sphere_integral(deriv * P2, th, ph)
                v_22 = exact_sphere_integral(deriv * s2 * sp.cos(2 * ph), th, ph)
                assert v_l0 == 0 and v_p2 == 0 and v_22 == 0, (
                    f"Nonzero scalar (1,1) linear source psi={psi} key={key} {f}: "
                    f"l0={v_l0}, P2={v_p2}, cos2ph={v_22}"
                )
                rec[str(f)] = {"l0": str(v_l0), "P2": str(v_p2), "s2_cos2ph": str(v_22)}
            per_key[f"{key[0]}_{key[1]}"] = rec
        out[f"psi{psi}"] = per_key
    return out


def run_symbolic_check(root_dir=ROOT):
    t0 = time.time()
    r, th, ph = sp.symbols("r th ph", positive=True)
    ae = _check_aether_pickles(root_dir, th, ph)
    sc = _check_scalar_coupling(r, th, ph)
    dt = time.time() - t0
    return {
        "computed_live_with_sympy": True,
        "sympy_version": sp.__version__,
        "elapsed_secs": round(dt, 3),
        "b2v2_psi0_D_linear_source_zero": all(v == "0" for v in ae["psi0"].values()),
        "b2v2_psi90_Pp_Qq_Kk_linear_source_zero": all(v == "0" for v in ae["psi90"].values()),
        "scalar_j_psi0_D_linear_source_zero": all(
            all(v == "0" for v in proj.values())
            for rec in sc["psi0"].values()
            for proj in rec.values()
        ),
        "scalar_j_psi90_Pp_Qq_Kk_linear_source_zero": all(
            all(v == "0" for v in proj.values())
            for rec in sc["psi90"].values()
            for proj in rec.values()
        ),
        "aether_integrals": ae,
        "scalar_integrals": sc,
    }


if __name__ == "__main__":
    res = run_symbolic_check(ROOT)
    print(json.dumps(res, indent=2))
    assert res["b2v2_psi0_D_linear_source_zero"]
    assert res["b2v2_psi90_Pp_Qq_Kk_linear_source_zero"]
    assert res["scalar_j_psi0_D_linear_source_zero"]
    assert res["scalar_j_psi90_Pp_Qq_Kk_linear_source_zero"]
    print("check_response_11_symbolic: PASS")
