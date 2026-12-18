#!/usr/bin/env python3
"""item4_weakfield.py - item 4: origin of the weak-field offset of s / s_wf.  Repeats the sensitivity calculation of
item4_sensitivity.py on a Gamma = 2 polytrope (p = K rho^2, eps = rho + p, K chosen so that the Newtonian radius is 12 km)
over a sequence of central pressures, so that the compactness goes to zero with a self-similar (Newtonian n = 1) profile.
Also evaluates Omega with the rest-mass density and with the energy density, and the Newtonian n = 1 value Omega/M = -3C/4.
Usage: python3 item4_weakfield.py [--check | --low | --rout]  -> results/item4/weakfield_polytrope.json
  --rout: outer-boundary test at lpc = -8 (C = 0.0019), Yagi couplings, r_out = 200 R and 800 R -> weakfield_rout.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); OUTD = os.path.join(HERE, "..", "results", "item4")
import ind_background as BG, ind_route2 as R2, item4_sensitivity as S
PI = math.pi; KGEO = 2 * 12.0 ** 2 / PI
class PolyE:   # mimics the eosfam object interface used by ind_background.EOSP
    def __init__(self):
        self.b = np.array([]); self.g = np.array([2.0]); self.k = np.array([KGEO * BG.CONV]); self.a = np.array([0.0])
_orig_star = BG.Star
def poly_star(eos, lpc):
    st = _orig_star.__new__(_orig_star); st.eos = "POLY2"; st.E = BG.EOSP(PolyE()); st.x = BG.X_BENCH; st.r0 = 1e-4
    st.pc = 10 ** lpc; st.sol, st.R, st.M = BG.tov(st.E, st.pc); st.C = st.M / st.R
    st.nu_shift = math.log(1 - 2 * st.C) - st.sol.sol(st.R)[2]; st._frame(); st._scalar(); st._l2(); return st
def omegas(st):
    rr = np.linspace(st.r0, st.R, 20001); p = np.array([st.sol.sol(x)[1] for x in rr]); eps = np.array([st.E(max(q, 0))[0] for q in p])
    rho = np.sqrt(np.maximum(p, 0) / KGEO)        # rest-mass density, geometric
    out = {}
    for nm, d in (("eps", eps), ("rho", rho)):
        m = np.concatenate([[0], np.cumsum(0.5 * (d[1:] * rr[1:] ** 2 + d[:-1] * rr[:-1] ** 2) * np.diff(rr))]) * 4 * PI
        out[nm] = (-float(np.trapezoid(m * d * 4 * PI * rr, rr)), float(m[-1]))
    return out
def run(lpcs, cpl, grid):
    BG.Star = poly_star; rows = []
    for lp in lpcs:
        r = S.sens("POLY2", lp, cpl, grid); st = R2.Model.__dict__  # noqa
        st = poly_star("POLY2", lp); om = omegas(st)
        r.update(Omega_eps_over_M=om["eps"][0] / st.M, Omega_rho_over_Mrho=om["rho"][0] / om["rho"][1], newton_n1=-0.75 * st.C)
        rows.append(r); print("lpc %.2f C %.5f s/s_wf %.5f  Om_eps/M %.5e Om_rho/Mb %.5e -3C/4 %.5e" % (lp, r["C"], r["ratio"], r["Omega_eps_over_M"], r["Omega_rho_over_Mrho"], r["newton_n1"]), flush=True)
    BG.Star = _orig_star; return rows
SETS = {"yagi_fig3": S.couplings(1e-4, 1e-4, 1e-4, 4e-7), "generic": S.couplings(2e-4, 5e-5, -3e-5, 4e-6), "tal_new": (5e-6, 4e-6, -5e-6, -4.9995e-6)}
if __name__ == "__main__":
    os.makedirs(OUTD, exist_ok=True); fn = os.path.join(OUTD, "weakfield_polytrope.json")
    if "--check" in sys.argv:
        r = run([-6.0], SETS["yagi_fig3"], dict(S.GRID, npan=6, nout=12, nth=8)); ref = json.load(open(fn))["check"]
        ok = abs(r[0]["ratio"] / ref - 1) < 1e-6; print("item4_weakfield check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    if "--rout" in sys.argv:     # finite outer radius test
        g = [dict(S.GRID), dict(S.GRID, rout=800.0, nout=45)]
        out = [dict(grid=x, ratio=run([-8.0], SETS["yagi_fig3"], x)[0]["ratio"]) for x in g]
        json.dump(dict(rows=out), open(os.path.join(OUTD, "weakfield_rout.json"), "w"), indent=1); sys.exit(0)
    if "--low" in sys.argv:      # extension towards C -> 0
        out = {k: run([-9.0, -8.5, -8.0, -7.5], v, S.GRID) for k, v in SETS.items()}
        json.dump(out, open(os.path.join(OUTD, "weakfield_polytrope_low.json"), "w"), indent=1); sys.exit(0)
    out = {k: run([-7.0, -6.5, -6.0, -5.5, -5.0, -4.5], v, S.GRID) for k, v in SETS.items()}
    out["check"] = run([-6.0], SETS["yagi_fig3"], dict(S.GRID, npan=6, nout=12, nth=8))[0]["ratio"]
    json.dump(out, open(fn, "w"), indent=1)
