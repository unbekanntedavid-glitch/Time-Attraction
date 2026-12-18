#!/usr/bin/env python3
"""c3_reading.py - which reading of the C^3 coefficient of Gupta et al. 2021 Eq. (80) is right.
Algebraic route: Eq. (82) is Eq. (80) re-expressed in u = Omega/M with Eq. (81), C = -7u/5 + k u^3, k = 35819 alpha1/85800.
Then s_3(82) = a k - (343/125) c_3(80) with a = 5(-3 alpha1 + 2 alpha2)/21, so c_3 implied by Eq. (82) is (a k - s_3(82)) 125/343.
Numerical route: the C^3 coefficient fitted from the validation runs V1, V2, V4 (validation_*.json of the package).
Usage: python3 c3_reading.py [--check [--check-tol T]]  (--check recomputes and compares with c3_reading_results.json).
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys
import sympy as sp
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
a1, a2, cw = sp.symbols("alpha1 alpha2 c_omega")
P = (36773030 * a1 ** 2 - 39543679 * a1 * a2 + 11403314 * a2 ** 2)
def c80(pre, sgn):
    br = pre * (8 + a1) * P + cw * (-1970100 * a1 ** 5 + 13995878400 * a2 ** 3 + 640 * a1 * a2 ** 2 * (-49528371 + 345040 * a2)
         + 5 * a1 ** 4 * (-19596941 + 788040 * a2) + a1 ** 3 * (-2699192440 + 440184934 * a2 - 5974000 * a2 ** 2)
         + sgn * 16 * a1 ** 2 * a2 * (1294533212 - 29152855 * a2 + 212350 * a2 ** 2))
    return br / (1801079280 * cw * a1 ** 2)
s3_82 = (-4 * a1 ** 2 * (a1 + 8) * P + cw * (1970100 * a1 ** 5 - 13995878400 * a2 ** 3 - 640 * a1 * a2 ** 2 * (-49528371 + 345040 * a2)
         - 5 * a1 ** 4 * (19548109 + 788040 * a2) - 16 * a1 ** 2 * a2 * (1294533212 - 29152855 * a2 + 212350 * a2 ** 2)
         + a1 ** 3 * (2699192440 - 309701434 * a2 + 5974000 * a2 ** 2))) / (656370000 * cw * a1 ** 2)
a = sp.Rational(5, 21) * (-3 * a1 + 2 * a2); k = sp.Rational(35819, 85800) * a1
assert sp.Rational(1801079280 * 125, 343) == 656370000
c_impl = sp.simplify((a * k - s3_82) * sp.Rational(125, 343))
out = {}
for name, pre, sgn in (("eq80_(4a1)^2_minus", (4 * a1) ** 2, -1), ("eq80_(4a1)^2_plus", (4 * a1) ** 2, 1), ("4a1^2_minus", 4 * a1 ** 2, -1), ("4a1^2_plus", 4 * a1 ** 2, 1)):
    d = sp.expand(sp.simplify((c80(pre, sgn) - c_impl) * 1801079280 * cw * a1 ** 2))
    out[name] = dict(difference_times_denominator=str(d), identical=bool(d == 0))
    print(name, "identical" if d == 0 else "differs: " + str(sp.factor(d))[:200])
# numerical route
num = {}
for V, cv in dict(V1=dict(c1=5e-6, c2=2e-6, c3=-5e-6, c4=-1e-6), V2=dict(c1=2e-6, c2=4e-6, c3=-2e-6, c4=2e-6), V4=dict(c1=10e-6, c2=1e-6, c3=-10e-6, c4=-7e-6)).items():
    rows = [d for d in json.load(open(os.path.join(TOP, "validation_%s.json" % V))) if "C" in d]
    c14 = cv["c1"] + cv["c4"]; c2 = cv["c1"] + cv["c2"] + cv["c3"]; A1 = -4 * c14; A2 = -(c14 / 2) * (1 - c14 / c2); CW = cv["c1"] - cv["c3"]
    C = np.array([d["C"] for d in rows]); sg = np.array([d["sig"] for d in rows])
    av = float(a.subs({a1: A1, a2: A2})); b = 5 * (573 * A1 ** 3 + A1 ** 2 * (67669 - 764 * A2) + 96416 * A2 ** 2 + 68 * A1 * A2 * (-2632 + 9 * A2)) / (252252 * A1)
    # sigma = s with the package normalisation (validated: a and b agree with Eq. (80) to 1e-4 - 1e-7)
    r3 = (sg - av * C - b * C ** 2) / C ** 3
    fits = {}
    for deg in (0, 1, 2):
        for drop in (0, 1, 2):
            cc, rr = C[drop:], r3[drop:]
            if len(cc) > deg + 1:
                fits["deg%d_drop%d" % (deg, drop)] = float(np.polyfit(cc, rr, deg)[-1])
    pred = {n: float(c80(pre, sgn).subs({a1: A1, a2: A2, cw: CW})) for n, pre, sgn in (("eq80_(4a1)^2_minus", (4 * a1) ** 2, -1), ("eq80_(4a1)^2_plus", (4 * a1) ** 2, 1), ("4a1^2_minus", 4 * a1 ** 2, -1), ("4a1^2_plus", 4 * a1 ** 2, 1))}
    pred["implied_by_eq82"] = float(c_impl.subs({a1: A1, a2: A2, cw: CW}))
    vals = np.array(list(fits.values()))
    num[V] = dict(C=C.tolist(), fits=fits, fit_median=float(np.median(vals)), fit_spread=float(vals.max() - vals.min()), predictions=pred,
                  rel_dev={n: float(np.median(vals) / p - 1) for n, p in pred.items()})
    print(V, "fit median %.6g spread %.3g" % (np.median(vals), vals.max() - vals.min()), {n: "%.4g" % v for n, v in num[V]["rel_dev"].items()})
RES = json.loads(json.dumps(dict(algebraic=out, numerical=num)))
FN = os.path.join(HERE, "c3_reading_results.json")
# unit tests: only the reading 4 alpha1^2 with + is identical to Eq. (82); the fit of V2 lies within 1 % of it
assert out["4a1^2_plus"]["identical"] and not any(out[n]["identical"] for n in out if n != "4a1^2_plus")
assert abs(num["V2"]["rel_dev"]["4a1^2_plus"]) < 0.01
print("c3_reading unit tests passed (2 assertions)")
if "--check" in sys.argv:
    sys.path.insert(0, HERE); import gaps_check
    sys.exit(0 if gaps_check.check(FN, RES, gaps_check.tol_from_argv(1e-9), "C3") else 1)
json.dump(RES, open(FN, "w"), indent=1)
