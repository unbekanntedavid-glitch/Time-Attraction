#!/usr/bin/env python3
"""zero_surface.py - locates the zero-crossing surface of the Route 2 total alpha2-hat inside the linearly stable region.
For one star (EOS, M) and each c1, it solves alpha2-hat(c1, c14, c2(c14)) = 0 for c14 with Brent's method, where c2 is placed in the
middle of the weak-field alpha2 window, c2 = c2_min + 0.5 (c2(alpha2 = -1e-7) - c2_min).  At the root it records the slopes
d alpha2-hat / d c14 and d alpha2-hat / d c2, the widths of the windows |alpha2-hat| < 1.6e-9, 1.5e-8, 2.5e-8 along c14,
and the stability data (polar Morse index, kT*).  Every evaluation is appended to results/zero_surface_<eos>_<M>.jsonl.
Usage: python3 zero_surface.py --eos SLy --M 1.4 [--c1 3.6e-6,1e-5,1e-4,1e-3,1e-2] [--lo 1e-6 --hi 4e-6]
       python3 zero_surface.py --check   (re-evaluates the first stored evaluation of an existing file and compares, rel. 1e-9)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, glob, json, math, os, sys
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
import scan_core as SC, constraints as CN
def c2_of(c14): lo = CN.c2_min(c14); hi = CN.c2_for_alpha2(c14, -1e-7); return lo + 0.5 * (hi - lo)
def main(eos, M, c1s, lo, hi):
    star = SC.Star(eos, M, grid=SC.GRID_FAST); out = os.path.join(TOP, "results", "zero_surface_%s_%.1f.jsonl" % (eos, M))
    f = open(out, "a")
    def ev(c1, c14, c2=None, stab=False):
        c2 = c2_of(c14) if c2 is None else c2
        o = star.eval(SC.cpl_from(c1, c14, c2), want_ae_only=False, want_terms=False, want_stab=stab); o.update(c14=c14, kind="eval")
        f.write(json.dumps(o, default=float) + "\n"); f.flush(); return o
    for c1 in c1s:
        lo_ = max(lo, 1e-9); hi_ = min(hi, c1, CN.C14_ROOM)
        flo, fhi = ev(c1, lo_)["total"], ev(c1, hi_)["total"]
        if flo * fhi > 0:
            f.write(json.dumps(dict(kind="root", eos=eos, M=M, c1=c1, bracket=[lo_, hi_], f=[flo, fhi], root=None, note="no sign change in bracket")) + "\n"); f.flush(); continue
        r = brentq(lambda z: ev(c1, z)["total"], lo_, hi_, xtol=1e-12, rtol=1e-10, maxiter=40)
        h = 1e-9; o0 = ev(c1, r, stab=True); op = ev(c1, r + h); om = ev(c1, r - h)
        s14 = (op["total"] - om["total"]) / (2 * h)
        c2r = c2_of(r); dc2 = 0.25 * (CN.c2_for_alpha2(r, -1e-7) - CN.c2_min(r))
        s2 = (ev(c1, r, c2r + dc2)["total"] - ev(c1, r, c2r - dc2)["total"]) / (2 * dc2)
        rec = dict(kind="root", eos=eos, M=M, c1=c1, root_c14=r, c2_at_root=c2r, total_at_root=o0["total"], slope_dc14=s14, slope_dc2=s2,
                   width_c14={str(b): 2 * b / abs(s14) for b in (1.6e-9, 1.5e-8, 2.5e-8)}, polar_morse_kT1=o0["polar_morse_kT1"], polar_kT_crit=o0["polar_kT_crit"],
                   axial_n_neg=o0["axial_n_neg"], axial_n=o0["axial_n"])
        f.write(json.dumps(rec, default=float) + "\n"); f.flush(); print(json.dumps(rec, default=float), flush=True)
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--eos"); ap.add_argument("--M", type=float); ap.add_argument("--c1", default="3.6e-6,1e-5,1e-4,1e-3,1e-2")
    ap.add_argument("--lo", type=float, default=1e-6); ap.add_argument("--hi", type=float, default=4e-6); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    if a.check:
        fn = sorted(glob.glob(os.path.join(TOP, "results", "zero_surface_*.jsonl")))[0]
        q = [json.loads(l) for l in open(fn) if '"kind": "eval"' in l][0]
        o = SC.Star(q["eos"], q["M"], grid=SC.GRID_FAST).eval(SC.cpl_from(q["c1"], q["c14"], q["c2"]), want_ae_only=False, want_terms=False, want_stab=False)
        ok = abs(o["total"] / q["total"] - 1) < 1e-9; print("zero_surface check", "PASS" if ok else "FAIL", o["total"], q["total"]); sys.exit(0 if ok else 1)
    main(a.eos, a.M, [float(v) for v in a.c1.split(",")], a.lo, a.hi)
