#!/usr/bin/env python3
"""r2run.py - driver for r2main: Route 2 alpha2-hat terms (a), (b), (c) and the sum for 6 EOS x 4 masses x 2 benchmarks,
three aether (0,1) states: 'static' (aether at rest in the static frame), 'zamo' (aether co-rotating with the frame dragging,
hypersurface orthogonal), 'self' (aether rotation solved from the coupled action, the physical state).
Definitions (all alpha2-hat = 4 [L(0) - L(pi/2)] / (I Omega^2 w^2)):
  (a)  kinematic TAL term, phi = 0 dipole profile (kT = 0), no l = 2 deformation (the v2 definition; frame dragging now included);
  (b)  change from switching on the Hartle-Thorne l = 2 deformation (metric h2, k2, m2; fluid p2; scalar phi02), TAL + aether densities;
  (c)  everything else at the same order: coupled dipole profile (kT = 1) instead of kT = 0, aether Lagrangian terms, scalar (1,1) term;
  total = (a) + (b) + (c).
Usage: python3 r2run.py [--stars SLy:1.4,...] [--bench new,old] [--check]   -> r2full.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import r2main as RM
OUT = os.path.join(HERE, "r2full.json")
GRID = dict(nth=20, nph=20, npan=(96, 64))

def run_case(eos, M, bench):
    t0 = time.time(); m = RM.Model(eos, M, bench, **GRID); I = m.I; A = lambda k: 4 * k / I
    zero = (m.t, np.zeros_like(m.t)); row = dict(eos=eos, M=M, bench=bench, C=m.st.C, I=I, Ibar=m.ht.Ibar, Qbar=m.ht.Qbar,
                                                  Ibar_YY13_rel=m.ht.Ibar / m.ht.Ibar_YY - 1, HT_K_spread=m.ht.K_spread)
    a_self1 = m.solve_a(1.0, mode="self"); a_self0 = m.solve_a(0.0, mode="self")
    row["a_self_centre"] = float(a_self1[1][0]); row["a_self_R"] = float(np.interp(math.log(m.st.R), *a_self1)); row["wbar_R"] = float(m.wb[np.searchsorted(m.r, m.st.R)])
    row["a_self_kT0_R"] = float(np.interp(math.log(m.st.R), *a_self0))
    for fr, aprof in (("static", m.solve_a(1.0, mode="static")), ("zamo", m.solve_a(1.0, mode="zamo")), ("self", a_self1)):
        phi02, phi11L = m.scalars(aprof, 1.0)
        base = dict(a=aprof, phi02=zero)
        a_kin = A(m.coef(dict(base, ht=0, ae=0, tal=1, kT_prof=0.0)))
        T_tal = A(m.coef(dict(base, ht=0, ae=0, tal=1, kT_prof=1.0)))
        H_tal = A(m.coef(dict(base, ht=1, ae=0, tal=1, kT_prof=1.0, phi02=phi02)))
        T_ae = A(m.coef(dict(base, ht=0, ae=1, tal=0, kT_prof=1.0)))
        H_ae = A(m.coef(dict(base, ht=1, ae=1, tal=0, kT_prof=1.0)))
        p11 = A(-phi11L)                                  # L(0) - L(pi/2) = 0 - (+1/2 <phi11, J11>)
        b = (H_tal - T_tal) + (H_ae - T_ae); total = H_tal + H_ae + p11; c = total - a_kin - b
        row[fr] = dict(a=a_kin, b=b, b_tal=H_tal - T_tal, b_ae=H_ae - T_ae, c=c, c_profile=T_tal - a_kin, c_aether=T_ae, c_phi11=p11, total=total)
    # aether-only Route 2 (no TAL anywhere: kT = 0 profile and rotation), for the comparison with Foutch 2026
    m.prof.pop(0.0, None)
    base = dict(a=a_self0, phi02=zero)
    row["aether_only_total"] = A(m.coef(dict(base, ht=1, ae=1, tal=0, kT_prof=0.0)))
    row["runtime_s"] = time.time() - t0
    return row

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--stars", default=""); ap.add_argument("--bench", default="new,old"); ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    if a.check:
        ref = [q for q in json.load(open(OUT))["rows"] if q["eos"] == "SLy" and q["M"] == 1.4 and q["bench"] == "new"][0]
        m = RM.Model("SLy", 1.4, "new", **GRID); zero = (m.t, np.zeros_like(m.t)); st = m.solve_a(1.0, mode="static")
        k = 4 * m.coef(dict(a=st, phi02=zero, ht=0, ae=0, tal=1, kT_prof=0.0)) / m.I
        ok = abs(k / ref["static"]["a"] - 1) < 1e-6
        print("r2run check", "PASS" if ok else "FAIL", k, ref["static"]["a"]); sys.exit(0 if ok else 1)
    import sigma_prime as SPm
    stars = [tuple(s.split(":")) for s in a.stars.split(",")] if a.stars else [(e, m_) for e in SPm.EOS for m_ in (1.2, 1.4, 1.6, 2.0)]
    rows = json.load(open(OUT))["rows"] if os.path.exists(OUT) else []
    done = {(q["eos"], q["M"], q["bench"]) for q in rows}
    for e, m_ in stars:
        for b in a.bench.split(","):
            if (e, float(m_), b) in done: continue
            r = run_case(e, float(m_), b); rows.append(r)
            json.dump(dict(rows=rows), open(OUT, "w"), indent=1, default=float)
            print(time.strftime("%H:%M:%S"), e, m_, b, " ".join("%s a %.3e b %.3e c %.3e tot %.3e |" % (f, r[f]["a"], r[f]["b"], r[f]["c"], r[f]["total"]) for f in ("static", "zamo", "self")),
                  "ae-only %.3e  %.0fs" % (r["aether_only_total"], r["runtime_s"]), flush=True)
