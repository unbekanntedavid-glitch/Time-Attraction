#!/usr/bin/env python3
"""o4_rescue.py - O(Omega^4) correction of the rescue-study models (admixture metric a/b, cubic galileon rho_V) with the couplings
ported into o4_route2.py (rescue_cpl.py). New benchmark aether couplings, x = x_bench.
  python3 o4_rescue.py --eos SLy --M 1.4 --models admix:227,gal:30000 [--grid g3] [--redo]
      one process per star; the HT4 background is computed once and reused for every model of the list.
      -> results/item1_rescue/<mode>_<par>_<eos>_<M>.json  (B2, B4, I, J3, k4, alpha2hat_2; galileon: B2_main/B4_main = part from r <= 200 R)
  python3 o4_rescue.py --check     coarse SLy 1.4 grid:
      (1) admixture a/b = 1e-12 (admixture code path) equals TAL (o4_route2 check reference),
      (2) galileon rho_V = 1e30 g/cm^3 (k -> 0) equals TAL: inner part (r <= 200 R) and whole grid,
      (3) regression of admixture a/b = 227 and galileon rho_V = 3e4 against results/item1_rescue/check_ref.json.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, time, argparse
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import o4_route3 as O, ht4_solve as HS, ind_background as BG
RES = os.path.join(HERE, "..", "results", "item1_rescue")
GRIDS = dict(g3=dict(nth=16, nph=8, npan=8, nout=30, rout=200.0, nseg=200), g4=dict(nth=20, nph=12, npan=10, nout=40, rout=200.0, nseg=260), chk=dict(nth=8, nph=8, npan=4, nout=12, rout=200.0, nseg=120))
def fname(mode, par, eos, M, tag=""):
    ms = ("%.1f" % M) if abs(round(M, 1) - M) < 1e-12 else ("%.3f" % M)
    return os.path.join(RES, "%s_%g_%s_%s%s.json" % (mode, par, eos, ms, ("_" + tag) if tag else ""))
def run_star(eos, M, models, grid="g3", tag="", bench="new", skip_done=True):
    os.makedirs(RES, exist_ok=True); g = dict(GRIDS[grid]); ht = None; out = {}
    for mode, par in models:
        fn = fname(mode, par, eos, M, tag)
        if skip_done and os.path.exists(fn): out[(mode, par)] = json.load(open(fn)); continue
        t0 = time.time()
        o = O.O4(eos, M, bench, mode=mode, par=par, ht=ht, verbose=False, **g)
        ht = (o.h, o.hinfo)
        o.scalar_fields(); o.solve_a3(); o.solve_b(); res = o.observable()
        res.update(mode=mode, par=par, eos=eos, M=M, bench=bench, grid=grid, cpl=list(o.m.cpl), C=o.st.C, R=o.st.R, Mkm=o.st.M,
                   couplings=o.cp, x_kin=o.x, rV_km=o.P0.rV, rfar_km=o.rfar, n_main=int(o.nmain), n_all=int(o.n), e11=o.sc["e11"],
                   a3_cond=o.a3info["cond"], b_cond=o.binfo["cond"], fem=getattr(o, "fem_info", {}), t=time.time() - t0)
        json.dump(res, open(fn, "w"), indent=1); out[(mode, par)] = res
        print("%s %s %g  B2 %.6e B4 %.6e k4 %.6e  %.0f s" % (eos, M, par, res["B2"], res["B4"], res["k4"], res["t"]), flush=True)
    return out
def parse_models(s):
    out = []
    for it in s.split(","):
        m, p = it.split(":"); out.append((m, float(p)))
    return out
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--eos", default="SLy"); ap.add_argument("--M", type=float, default=1.4)
    ap.add_argument("--models", default="admix:227"); ap.add_argument("--grid", default="g3"); ap.add_argument("--tag", default="")
    ap.add_argument("--check", action="store_true"); ap.add_argument("--write-ref", action="store_true")
    ap.add_argument("--redo", action="store_true", help="recompute models whose result file exists")
    a = ap.parse_args()
    if a.check:
        ref = json.load(open(os.path.join(HERE, "..", "results", "item1_o4", "check_ref.json")))
        R = run_star("SLy", 1.4, [("admix", 1e-12), ("gal", 1e30), ("admix", 227.0), ("gal", 3e4)], grid="chk", tag="check", skip_done=False)
        rel = lambda x, y: abs(x / y - 1)
        a0 = R[("admix", 1e-12)]; g0 = R[("gal", 1e30)]
        c1 = rel(a0["B2"], ref["B2"]) < 1e-8 and rel(a0["k4"], ref["k4"]) < 1e-6
        c2m = rel(g0["B2_main"], ref["B2"]) < 2e-3 and rel(g0["k4_main"], ref["k4"]) < 2e-3
        c2 = rel(g0["B2"], ref["B2"]) < 2e-3 and rel(g0["k4"], ref["k4"]) < 2e-3
        print("admixture a/b = 1e-12 vs TAL: dB2 %.1e dk4 %.1e %s" % (rel(a0["B2"], ref["B2"]), rel(a0["k4"], ref["k4"]), "PASS" if c1 else "FAIL"))
        print("galileon rho_V = 1e30 vs TAL (r <= 200 R): dB2 %.1e dk4 %.1e %s" % (rel(g0["B2_main"], ref["B2"]), rel(g0["k4_main"], ref["k4"]), "PASS" if c2m else "FAIL"))
        print("galileon rho_V = 1e30 vs TAL (whole grid): dB2 %.1e dk4 %.1e %s" % (rel(g0["B2"], ref["B2"]), rel(g0["k4"], ref["k4"]), "PASS" if c2 else "FAIL"))
        fr = os.path.join(RES, "check_ref.json")
        cur = {"%s_%g" % k: dict(B2=v["B2"], B4=v["B4"], k4=v["k4"]) for k, v in R.items()}
        if a.write_ref: json.dump(cur, open(fr, "w"), indent=1)
        rr = json.load(open(fr)); c3 = all(rel(cur[k]["B2"], rr[k]["B2"]) < 1e-6 and rel(cur[k]["B4"], rr[k]["B4"]) < 1e-6 for k in rr)
        print("regression admix 227 / gal 3e4:", "PASS" if c3 else "FAIL")
        ok = c1 and c2m and c2 and c3; print("o4_rescue check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    run_star(a.eos, a.M, parse_models(a.models), grid=a.grid, tag=a.tag, skip_done=not a.redo)
