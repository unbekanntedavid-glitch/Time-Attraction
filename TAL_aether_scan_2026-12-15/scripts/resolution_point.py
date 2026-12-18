#!/usr/bin/env python3
"""resolution_point.py - diagnosis of the scan-code / independent-code discrepancy at the former smallest stable scan point
(H4 1.4 M_sun, c1 = 1e-2, c14 = 4e-6, c2 = 4.105296665093531e-6, c13 = 0) and at H4 1.4, c1 = 1e-2, c14 = 1e-8, c2 = 3e-7.
Three numerical tests with the v3 Route 2 machinery (read-only):
  kstep : the finite (w, Omega) steps of r2main.Model.coef are varied (k R = 0.02 ... 0.000625, h = 0.02, 0.005);
  zeroa : alpha2-hat (aether-only) recomputed with the aether rotation a(r) set to zero, to show the size of the O(c1) pieces that cancel;
  res   : radial quadrature panels npan, dipole-profile mesh W1 and aether-rotation mesh n raised step by step (total and aether-only).
Reference: independent ind_route2 code (validation folder, read-only) at the same couplings: total -8.777e-7, aether-only -8.545e-7.
Output results/resolution_point.json.  Usage: python3 resolution_point.py [--only kstep,zeroa,res] ;  python3 resolution_point.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import functools, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results"); sys.path.insert(0, HERE)
import numpy as np
OUT = os.path.join(RES, "resolution_point.json")
P_SCAN = ("H4", 1.4, 1e-2, 4e-6, 4.105296665093531e-06); P_SMALL = ("H4", 1.4, 1e-2, 1e-8, 3e-7)
LADDER = [((64, 48), 1600, (300, 300)), ((128, 96), 1600, (2400, 2400)), ((256, 192), 1600, (2400, 2400)), ((256, 192), 3200, (2400, 2400)), ((512, 384), 3200, (2400, 2400)), ((256, 192), 3200, (4000, 4000))]
def star(p, npan=(64, 48), w1=1600, n=(300, 300)):
    import scan_core as SC
    s = SC.Star(p[0], p[1], dict(nth=12, nph=12, npan=npan), w1=w1, a_n=n); s.m.cpl = SC.cpl_from(*p[2:]); s._profiles(); return s
def ae_only(s, a=None):
    m = s.m; a = a if a is not None else s.solve_a(0.0)
    return lambda **kw: 4 * m.coef(dict(a=a, phi02=s.zero, ht=1, ae=1, tal=0, kT_prof=0.0), **kw) / m.I
def kstep():
    s = star(P_SCAN); f = ae_only(s); R = s.m.st.R; out = []
    for kf in (0.02, 0.01, 0.005, 0.0025, 0.00125, 0.000625):
        for h in (0.02, 0.005): out.append(dict(kR=kf, h=h, aether_only=f(h=h, k=kf / R)))
    return out
def zeroa():
    out = []
    for p in (P_SCAN, P_SMALL):
        s = star(p); z = (s.m.t, np.zeros_like(s.m.t))
        out.append(dict(c1=p[2], c14=p[3], c2=p[4], with_a=ae_only(s)(), a_zero=ae_only(s, z)()))
    return out
def res():
    import scan_core as SC
    out = []
    for p in (P_SMALL, P_SCAN):
        for npan, w1, n in LADDER:
            t0 = time.time(); s = star(p, npan, w1, n); rec = dict(c1=p[2], c14=p[3], c2=p[4], npan=list(npan), w1=w1, n=list(n), aether_only=ae_only(s)())
            if p is P_SCAN:
                o = s.eval(SC.cpl_from(*p[2:]), want_ae_only=False, want_terms=False, want_stab=False); rec["total"] = o["total"]
            rec["t"] = time.time() - t0; out.append(rec); print(rec, flush=True)
    return out
if __name__ == "__main__":
    if "--check" in sys.argv:
        d = json.load(open(OUT)); s = star(P_SCAN); v = ae_only(s)()
        ref = [r for r in d["kstep"] if r["kR"] == 0.02 and r["h"] == 0.02][0]["aether_only"]
        hr = [r for r in d["res"] if r["c14"] == 4e-6 and r["npan"] == [512, 384]][0]["total"]
        ok = abs(v / ref - 1) < 1e-9 and abs(hr / d["independent"]["total"] - 1) < 0.01
        print("resolution_point check", "PASS" if ok else "FAIL", v, ref, hr); sys.exit(0 if ok else 1)
    only = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else ["kstep", "zeroa", "res"]
    d = json.load(open(OUT)) if os.path.exists(OUT) else {}
    d["independent"] = dict(total=-8.777251205e-07, aether_only=-8.545031358e-07, source="ind_route2.Model.run at the same couplings (default grid), computed read-only; matches the validation folder progress.md (-8.777e-7)")
    for k in only:
        d[k] = {"kstep": kstep, "zeroa": zeroa, "res": res}[k](); json.dump(d, open(OUT, "w"), indent=1, default=float)
    json.dump(d, open(OUT, "w"), indent=1, default=float)
