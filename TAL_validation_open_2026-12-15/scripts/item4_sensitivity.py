#!/usr/bin/env python3
"""item4_sensitivity.py - item 4 of the 2026-12-15 open-items study: literature reproduction with the independent code.
Einstein-aether (TAL coupling off) neutron-star sensitivity s = sigma/(1+sigma), sigma = -dln m~/dln gamma (Foster 2007, eq. 6),
to first order in the c_i, from the w^2 part of the on-shell aether Lagrangian of a star moving through the aether:
L(w) = -m~(gamma) => L_{w^2} = sigma m/2  (star rest frame, gamma = 1 + w^2/2).  L_{w^2} uses the (1,0) dipole profile solved as a
BVP (ind_route2.Model.dipole, TAL off).  Compared with
  (a) Foster 2007 (arXiv:0706.0704) eq. (70) / Yagi et al. 2014 (arXiv:1311.7144) eq. (184): s_wf = (alpha1 - 2 alpha2/3) Omega/M,
      alpha1, alpha2 from Foster 2007 eqs. (25)-(26), Omega = Newtonian binding energy (Yagi et al. eq. 185);
  (b) Yagi et al. 2014, text to Fig. 3: |s - s_wf|/|s| is "roughly 15-30 %" for 0.1 < C < 0.3 (APR EOS, c+ = c- = 1e-4,
      alpha1, alpha2 saturating the Solar-System bounds).
Usage: python3 item4_sensitivity.py --eos APR4 --masses 0.3,0.6,1.0,1.4,2.0 --alpha1 1e-4 --alpha2 1e-7  -> results/item4/<tag>.json
       python3 item4_sensitivity.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, math, argparse
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); OUTD = os.path.join(HERE, "..", "results", "item4")
import ind_route2 as R2
PI = math.pi
def ppn(c1, c2, c3, c4):
    cp, cm = c1 + c3, c1 - c3; c14, c123 = c1 + c4, c1 + c2 + c3
    a1 = -8 * (c3 ** 2 + c1 * c4) / (2 * c1 - cp * cm)
    a2 = a1 / 2 - (c1 + 2 * c3 - c4) * (2 * c1 + 3 * c2 + c3 + c4) / ((2 - c14) * c123)
    return a1, a2
def couplings(cp, cm, a1, a2):
    c1, c3 = (cp + cm) / 2, (cp - cm) / 2
    c4 = brentq(lambda c4: ppn(c1, 1.0, c3, c4)[0] - a1, -1, 1, xtol=1e-18)
    f = lambda c2: ppn(c1, c2, c3, c4)[1] - a2
    xs = np.r_[-np.logspace(-8, 0, 200)[::-1], np.logspace(-8, 0, 200)]; v = [f(x) for x in xs]
    roots = [brentq(f, xs[i], xs[i + 1], xtol=1e-20) for i in range(len(xs) - 1) if np.isfinite(v[i]) and np.isfinite(v[i + 1]) and v[i] * v[i + 1] < 0 and abs(xs[i] + c1 + c3) > 1e-12 and abs(xs[i + 1] + c1 + c3) > 1e-12]
    roots = [x for x in roots if abs(f(x)) < 1e-12 * max(1, abs(a2))]
    c2 = min(roots, key=abs)
    return c1, c2, c3, c4
def sens(eos, M, cpl, grid):
    m = R2.Model(eos, M, "new", **grid); m.cpl = tuple(cpl)
    dp = m.dipole(coupled=False); z = np.zeros(m.n)
    f = dict(F=dp["F"], F1=dp["F1"], G=dp["G"], G1=dp["G1"], a=z, a1=z)
    L20 = float(np.sum(m.red_lag(f, (2, 0), ("ae",), phi_on=False) * m.wr))
    st = m.st; Mk = st.M; sigma = 2 * L20 / Mk; s = sigma / (1 + sigma)
    # Newtonian binding energy with the energy density: Omega = - int m(r) eps / r dV
    rr = np.linspace(st.r0 if hasattr(st, "r0") else 1e-4, st.R, 20001); eps = np.array([st.bg(x)[4] for x in rr])
    mr = np.concatenate([[0], np.cumsum(0.5 * (eps[1:] * rr[1:] ** 2 + eps[:-1] * rr[:-1] ** 2) * np.diff(rr))]) * 4 * PI
    Om = -float(np.trapezoid(mr * eps * 4 * PI * rr, rr))
    a1, a2 = ppn(*cpl); swf = (a1 - 2 * a2 / 3) * Om / Mk
    return dict(eos=eos, M=M, C=st.C, L20=L20, sigma=sigma, s=s, Omega_over_M=Om / Mk, alpha1=a1, alpha2=a2, s_wf=swf,
                frac_diff=abs(s - swf) / abs(s), ratio=s / swf, bvp_rms=dp["bvp_rms"])
GRID = dict(nth=12, nph=1, rout=200.0, npan=8, nout=30)
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--eos", default="APR4"); ap.add_argument("--masses", default="1.4")
    ap.add_argument("--cp", type=float, default=1e-4); ap.add_argument("--cm", type=float, default=1e-4)
    ap.add_argument("--alpha1", type=float, default=1e-4); ap.add_argument("--alpha2", type=float, default=1e-7)
    ap.add_argument("--cpl", default=""); ap.add_argument("--tag", default=""); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    os.makedirs(OUTD, exist_ok=True)
    if a.check:
        cpl = couplings(1e-4, 1e-4, 1e-4, 1e-7); a1, a2 = ppn(*cpl); ok = abs(a1 - 1e-4) < 1e-12 and abs(a2 - 1e-7) < 1e-15
        fn = os.path.join(OUTD, "check_ref.json"); r = sens("APR4", 1.4, cpl, dict(GRID, npan=6, nout=12, nth=8))
        if not os.path.exists(fn): json.dump(r, open(fn, "w"), indent=1)
        ref = json.load(open(fn)); ok &= abs(r["s"] / ref["s"] - 1) < 1e-6
        print("item4 check:", "PASS" if ok else "FAIL", "alpha1 %.3e alpha2 %.3e s %.6e" % (a1, a2, r["s"])); sys.exit(0 if ok else 1)
    cpl = tuple(float(x) for x in a.cpl.split(",")) if a.cpl else couplings(a.cp, a.cm, a.alpha1, a.alpha2)
    rows = []
    for M in [float(x) for x in a.masses.split(",")]:
        try: r = sens(a.eos, M, cpl, GRID)
        except Exception as ex: print("fail", M, ex); continue
        rows.append(r); print("%s M %.3f C %.4f s % .5e s_wf % .5e ratio %.4f frac %.4f" % (a.eos, M, r["C"], r["s"], r["s_wf"], r["ratio"], r["frac_diff"]), flush=True)
    tag = a.tag or "%s_cp%g_cm%g_a1_%g_a2_%g" % (a.eos, a.cp, a.cm, a.alpha1, a.alpha2)
    json.dump(dict(cpl=cpl, rows=rows), open(os.path.join(OUTD, tag + ".json"), "w"), indent=1)
