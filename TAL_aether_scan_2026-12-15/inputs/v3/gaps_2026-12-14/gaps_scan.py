#!/usr/bin/env python3
"""gaps_scan.py - gap closing runs for the TAL neutron-star sigma' package (results only; the package itself is not rebuilt).
  --part stab        Morse index of the coupled dipole problem at the 30 points of region_scan.json (5 stars), the critical TAL
                     strength kT* = x*/x_bench over (c1, c2) and the critical c2 at the benchmark x            -> stab_results.json
  --part cpl --c2 V  Ritz/FEM sigma, sigma' (aether only and aether + TAL) over c14 and c1 at fixed c2 (5 stars) -> cpl_c2_V.json
  --part bench       proposed aether benchmark over 6 EOS x masses                                              -> bench_results.json
  --check [--check-tol T]  recompute the chosen part in a temporary folder and compare with the stored JSON.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, HERE)
import sigma_prime as SPm, sp_core as S, stab
STARS = [("H4", 1.2), ("SLy", 1.2), ("SLy", 1.4), ("SLy", 1.6), ("SLy", 2.0)]
C1S = [3.6e-6, 5e-6]; C14S = [1e-9, 1e-8, 1e-7, 1e-6, 4e-6]
BENCH_NEW = dict(c1=5e-6, c2=4e-6, c3=-5e-6, c14=5e-10)
OUTDIR = HERE                      # --check writes to a temporary folder and compares

def cp(c14, c2, c1):
    return dict(c1=c1, c2=c2, c3=-c1, c4=c14 - c1)

def load_stars(lst):
    out = []
    for e, m in lst:
        st = S.StarEOS(SPm.make_eos(e), m, SPm.ALPHA_Y, name=e); st.E = SPm.make_eos(e); out.append((e, m, st))
    return out

def a2hat(sig, sigp, m, c14, c2, c1):
    a1 = -4 * c14; a2 = -(c14 / 2) * (1 - c14 / c2)
    return SPm.a1hat_strong(sig, 0.0, m, 1e12, a1, a2, c14, 2 * c1, 0.0, 3 * c2, sp1=sigp)[1]

def part_stab(L):
    stars = load_stars(STARS); R = dict(old_points=[], crit=[], kT_vs_c14=[])
    old = json.load(open(os.path.join(TOP, "region_scan.json")))["points"]
    for p in old:
        c = cp(p["c14"], p["c2"], p["c1"]); row = dict(c1=p["c1"], c14=p["c14"], y=p["y"], c2=p["c2"], speed_ok=int(p["c1"] >= p["c14"]))
        row["morse_cpl"] = [stab.inertia(stab.hessian(st, L, c, 1.0, 800))[0] for e, m, st in stars]
        row["morse_ae"] = [stab.inertia(stab.hessian(st, L, c, 0.0, 800))[0] for e, m, st in stars]
        row["kTstar"] = [stab.kT_crit(st, L, c, 800)[0] for e, m, st in stars]
        row["coupled_resolved_old"] = int(p.get("coupled_resolved", -1)) if "coupled_resolved" in p else None
        R["old_points"].append(row); SPm.log("old", row["c1"], row["c14"], row["y"], row["morse_cpl"], ["%.3g" % k for k in row["kTstar"]])
    for c14 in (1e-9, 4e-6):
        for c1 in (3.6e-6, 5e-6, 1e-5, 2e-5):
            for e, m, st in stars:
                f = lambda lc2: math.log(stab.kT_crit(st, L, cp(c14, 10 ** lc2, c1), 800)[0])
                try:
                    lc = brentq(f, -9.0, -4.0, xtol=1e-4); c2c = 10 ** lc
                except Exception as ex:
                    c2c = float("nan")
                R["crit"].append(dict(c14=c14, c1=c1, eos=e, M=m, C=st.C, c2_crit=c2c)); SPm.log("crit", c14, c1, e, m, "%.4g" % c2c)
    st = stars[-1][2]
    for c14 in (1e-9, 1e-8, 1e-7, 1e-6, 4e-6):
        for N in (600, 1200):
            R["kT_vs_c14"].append(dict(c14=c14, N=N, kTstar=stab.kT_crit(st, L, cp(c14, 4e-6, 5e-6), N)[0]))
    # Jacobi cross-check of the Morse index at four points (SLy 2.0)
    R["jacobi"] = []
    for (c14, c2) in ((1e-7, 1e-7 / 3), (1e-7, 1e-7), (1e-6, 1e-6), (1e-9, 4e-6)):
        c = cp(c14, c2, 5e-6)
        R["jacobi"].append(dict(c14=c14, c2=c2, jacobi_cpl=stab.jacobi(st, L, c, 1.0), morse_cpl=stab.inertia(stab.hessian(st, L, c, 1.0, 1200))[0]))
    json.dump(R, open(os.path.join(OUTDIR, "stab_results.json"), "w"), indent=1, default=float)

def part_cpl(L, c2):
    stars = load_stars(STARS); pts = []
    for c1 in C1S:
        for c14 in C14S:
            if c14 > min(c1, c2):
                continue
            c = cp(c14, c2, c1); row = dict(c1=c1, c2=c2, c14=c14)
            wa = wc = 0.0
            for e, m, st in stars:
                ra = stab.fem_rich(st, L, c, 0.0, 1600); rc = stab.fem_rich(st, L, c, 1.0, 1600)
                k = "%s%g" % (e, m)
                row["sigma_ae_" + k] = ra["sigma"]; row["sigma_prime_ae_" + k] = ra["sigma_prime"]
                row["sigma_cpl_" + k] = rc["sigma"]; row["sigma_prime_cpl_" + k] = rc["sigma_prime"]; row["morse_cpl_" + k] = rc["morse"]
                aa = a2hat(ra["sigma"], ra["sigma_prime"], m, c14, c2, c1); ac = a2hat(rc["sigma"], rc["sigma_prime"], m, c14, c2, c1)
                row["a2hat_ae_" + k] = aa; row["a2hat_cpl_" + k] = ac; wa = max(wa, abs(aa)); wc = max(wc, abs(ac))
            row["worst_a2hat_ae"] = wa; row["worst_a2hat_cpl"] = wc; row["stable_cpl"] = int(all(row[q] == 0 for q in row if q.startswith("morse_cpl_")))
            pts.append(row); SPm.log("cpl c2=%g c1=%g c14=%g ae %.3e cpl %.3e stable %d" % (c2, c1, c14, wa, wc, row["stable_cpl"]))
    json.dump(pts, open(os.path.join(OUTDIR, "cpl_c2_%g.json" % c2), "w"), indent=1, default=float)

def part_bench(L):
    b = BENCH_NEW; c = cp(b["c14"], b["c2"], b["c1"]); rows = []
    for e in SPm.EOS:
        for m in (1.2, 1.4, 1.6, 2.0):
            try:
                st = S.StarEOS(SPm.make_eos(e), m, SPm.ALPHA_Y, name=e); st.E = SPm.make_eos(e)
            except Exception as ex:
                SPm.log("skip", e, m, ex); continue
            ra = stab.fem_rich(st, L, c, 0.0, 1600); rc = stab.fem_rich(st, L, c, 1.0, 1600)
            r = dict(eos=e, M=m, C=st.C, sigma_ae=ra["sigma"], sigma_prime_ae=ra["sigma_prime"], sigma_cpl=rc["sigma"], sigma_prime_cpl=rc["sigma_prime"],
                     morse_cpl=rc["morse"], kTstar=stab.kT_crit(st, L, c, 800)[0])
            r["a2hat_ae"] = a2hat(r["sigma_ae"], r["sigma_prime_ae"], m, b["c14"], b["c2"], b["c1"])
            r["a2hat_cpl"] = a2hat(r["sigma_cpl"], r["sigma_prime_cpl"], m, b["c14"], b["c2"], b["c1"])
            rows.append(r); SPm.log("bench", e, m, "%.3e %.3e kT* %.3g" % (r["a2hat_ae"], r["a2hat_cpl"], r["kTstar"]))
    json.dump(dict(bench=b, rows=rows), open(os.path.join(OUTDIR, "bench_results.json"), "w"), indent=1, default=float)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--part", required=True); ap.add_argument("--c2", type=float, default=4e-6)
    ap.add_argument("--check", action="store_true"); ap.add_argument("--check-tol", type=float, default=1e-6)
    a = ap.parse_args(); L = SPm.sym()["L"]
    if a.check:
        import tempfile, gaps_check
        OUTDIR = tempfile.mkdtemp(prefix="gaps_check_")
    {"stab": lambda: part_stab(L), "cpl": lambda: part_cpl(L, a.c2), "bench": lambda: part_bench(L)}[a.part]()
    SPm.log("done", a.part)
    if a.check:
        ok = True
        for fn in os.listdir(OUTDIR):
            ok &= gaps_check.check(os.path.join(HERE, fn), json.load(open(os.path.join(OUTDIR, fn))), a.check_tol, "GAPS_SCAN %s" % fn)
        sys.exit(0 if ok else 1)
