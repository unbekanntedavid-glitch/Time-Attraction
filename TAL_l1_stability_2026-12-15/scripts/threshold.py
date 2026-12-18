#!/usr/bin/env python3
"""threshold.py - the c1 = 1e-5, c14 = 1e-8 row: growth rate across the static Morse-index change and its relation to the alpha2-hat pole.
  1. c2 sweep 1.0e-7 .. 4.0e-7 (H4 1.4, SLy 1.4): Sturm count n0 and lowest omega^2 at N = 1200 and 2400 (Dirichlet, r_out = 1e5 R).
  2. c2_crit: the c2 where the count drops to 0 (and, for SLy 1.4, from 2 to 1), by bisection at N = 1200, 2400, 4800; Richardson.
  3. sigma^2 near c2_crit: linear fit sigma^2 = k (c2_crit - c2) (a simple eigenvalue crossing zero) on points within 5 % of c2_crit.
  4. alpha2-hat divergence: the scan's own evaluator (aether scan scan_core.Star.eval, GRID_FAST as in the scan, imported read-only) at
     c2 = c2_crit(N = 1600) (1 + delta); power-law exponent of the divergence on each side and the sign on each side.
  5. the sign changes of alpha2-hat next to the divergence: located, with stability, window width and profile size.
Usage: python3 threshold.py [--part 1|2|3|4|5]  -> results/threshold.json (each part saved when done)
       python3 threshold.py --check  (recomputes c2_crit for H4 1.4 at N = 1200, compares with stored, relative 1e-9)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
import numpy as np
import l1core as C
OUT = os.path.join(TOP, "results", "threshold.json")
SCAN_SCRIPTS = os.environ.get("TAL_SCAN_SCRIPTS", os.path.join(TOP, "inputs", "aether_scan", "scripts"))
STARS = [("H4", 1.4), ("SLy", 1.4)]; C1, C14 = 1e-5, 1e-8
BRACKET = {("H4", 1.4): (2.279507e-7, 2.441524e-7), ("SLy", 1.4): (3.0e-7, 3.6e-7)}
BRACKET_21 = {("SLy", 1.4): (1.228741e-7, 1.316074e-7)}

def load(): return json.load(open(OUT)) if os.path.exists(OUT) else {}
def save(D):
    tmp = OUT + ".tmp"; json.dump(D, open(tmp, "w"), indent=1); os.replace(tmp, OUT)

def count(eos, M, c2, N): return C.System(eos, M, C.cpl_from(C1, C14, c2), N=N).sturm(0.0)

def crit(eos, M, lo, hi, N, target_hi, rel=1e-10):
    """c2 in (lo, hi) where the Sturm count changes; count(lo) > target_hi >= count(hi)."""
    clo, chi = count(eos, M, lo, N), count(eos, M, hi, N)
    assert clo > target_hi >= chi, (clo, chi)
    while (hi - lo) > rel * hi:
        mid = 0.5 * (lo + hi)
        if count(eos, M, mid, N) > target_hi: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def part1(D):
    out = {}
    for eos, M in STARS:
        rows = []
        for c2 in np.geomspace(1.0e-7, 4.0e-7, 31):
            row = dict(c2=float(c2))
            for N in (1200, 2400):
                s = C.System(eos, M, C.cpl_from(C1, C14, float(c2)), N=N); n0, ev = s.lowest_omega2(None, rel=1e-10)
                row["n0_%d" % N] = n0; row["omega2_%d" % N] = ev
                row["sigma_per_s_%d" % N] = math.sqrt(-ev[0]) * C.C_KM if ev[0] < 0 else 0.0
            rows.append(row); print(eos, M, row, flush=True)
        out["%s %.1f" % (eos, M)] = rows
    D["sweep"] = out

def part2(D):
    out = {}
    for (eos, M) in STARS:
        r = {}
        for N in (1200, 2400, 4800):
            lo, hi = BRACKET[(eos, M)]; r["crit_1to0_N%d" % N] = crit(eos, M, lo, hi, N, 0)
            if (eos, M) in BRACKET_21:
                lo, hi = BRACKET_21[(eos, M)]; r["crit_2to1_N%d" % N] = crit(eos, M, lo, hi, N, 1)
            print(eos, M, N, r, flush=True)
        for kind in ("1to0", "2to1"):
            k = ["crit_%s_N%d" % (kind, N) for N in (1200, 2400, 4800)]
            if all(x in r for x in k):
                a, b, c = (r[x] for x in k); p = math.log(abs(a - b) / abs(b - c), 2); r["crit_%s_order" % kind] = p
                r["crit_%s_richardson" % kind] = c + (c - b) / (2 ** p - 1)
        out["%s %.1f" % (eos, M)] = r
    D["crit"] = out

def part3(D):
    out = {}
    for (eos, M) in STARS:
        cc = D["crit"]["%s %.1f" % (eos, M)]["crit_1to0_N1200"]; pts = []
        for d in (0.05, 0.03, 0.02, 0.01, 0.005, 0.002, 0.001):
            c2 = cc * (1 - d); s = C.System(eos, M, C.cpl_from(C1, C14, c2), N=1200); n0, ev = s.lowest_omega2(1, rel=1e-12)
            pts.append(dict(delta=d, c2=c2, n0=n0, omega2=ev[0]))
        x = np.array([cc - q["c2"] for q in pts]); y = np.array([-q["omega2"] for q in pts])
        k1 = float(np.sum(x * y) / np.sum(x * x)); pfit = np.polyfit(np.log(x), np.log(y), 1)
        out["%s %.1f" % (eos, M)] = dict(c2_crit_N1200=cc, points=pts, slope_sigma2_per_dc2=k1, loglog_exponent=float(pfit[0]))
        print(eos, M, out["%s %.1f" % (eos, M)], flush=True)
    D["near_crit"] = out

def part4(D):
    """alpha2-hat near the threshold.  The scan's profile solver (v3 scalar_boost.W1) inverts the same Dirichlet operator with N = 1600,
    so its divergence must sit at c2_crit(N = 1600).  alpha2-hat is evaluated at c2 = c2_crit(1600) (1 + delta), delta = +-1e-2, +-1e-3,
    +-1e-4, and the power law |alpha2-hat| ~ |delta|^-k is fitted on each side."""
    sys.path.insert(0, SCAN_SCRIPTS); import scan_core as SC
    out = {}
    for (eos, M) in STARS:
        lo, hi = BRACKET[(eos, M)]; cc = crit(eos, M, lo, hi, 1600, 0)
        star = SC.Star(eos, M, grid=SC.GRID_FAST)
        ev = lambda c2: star.eval(SC.cpl_from(C1, C14, c2), want_ae_only=False, want_terms=False, want_stab=False)["total"]
        rows = []
        for d in (-1e-2, -1e-3, -1e-4, 1e-4, 1e-3, 1e-2):
            rows.append(dict(delta=d, c2=cc * (1 + d), alpha2hat=ev(cc * (1 + d)), n0_N1600=count(eos, M, cc * (1 + d), 1600)))
            print(eos, M, rows[-1], flush=True)
        fit = {}
        for side, sg in (("below", -1), ("above", 1)):
            q = [r for r in rows if np.sign(r["delta"]) == sg]
            x = np.log([abs(r["delta"]) for r in q]); y = np.log([abs(r["alpha2hat"]) for r in q]); fit[side] = float(-np.polyfit(x, y, 1)[0])
        out["%s %.1f" % (eos, M)] = dict(c2_crit_N1600=cc, rows=rows, divergence_exponent=fit,
                                         sign_below=float(np.sign(rows[2]["alpha2hat"])), sign_above=float(np.sign(rows[3]["alpha2hat"])))
    D["pole"] = out

def part5(D):
    """the sign changes of alpha2-hat next to the divergence (part 4 shows alpha2-hat < 0 at |delta| <= 1e-3 on both sides and > 0 at
    |delta| = 1e-2): Brent root on each side, the static count there (N = 1600, 2400) and growth rate, the slope and the width of the
    window |alpha2-hat| <= 1.6e-9 in c2, and the size of the dipole profile (max |f|, |g| of the W -> 1 solution, v3 W1 at N = 1600),
    which measures how far the O(w^2) truncation is stretched there."""
    from scipy.optimize import brentq
    sys.path.insert(0, SCAN_SCRIPTS); import scan_core as SC
    out = {}
    for (eos, M) in STARS:
        cc = D["pole"]["%s %.1f" % (eos, M)]["c2_crit_N1600"]; star = SC.Star(eos, M, grid=SC.GRID_FAST)
        ev = lambda c2: float(star.eval(SC.cpl_from(C1, C14, c2), want_ae_only=False, want_terms=False, want_stab=False)["total"])
        res = {}
        for side, (d0, d1) in (("unstable_side", (-1e-2, -1e-3)), ("stable_side", (1e-3, 1e-2))):
            root = brentq(lambda c2: ev(c2), cc * (1 + d0), cc * (1 + d1), xtol=1e-22, rtol=1e-13, maxiter=60)
            h = root * 1e-9; slope = (ev(root + h) - ev(root - h)) / (2 * h)
            prof = star.m.profile(1.0); amp = float(max(np.max(np.abs(prof[1])), np.max(np.abs(prof[2]))))
            s16 = C.System(eos, M, C.cpl_from(C1, C14, root), N=1600); s24 = C.System(eos, M, C.cpl_from(C1, C14, root), N=2400)
            n16 = s16.sturm(0.0); n24, ev24 = s24.lowest_omega2(1, rel=1e-10)
            res[side] = dict(c2_root=root, delta_rel_crit=root / cc - 1, slope_dalpha_dc2=slope, window_width_c2_1p6e9=2 * 1.6e-9 / abs(slope),
                             window_rel=2 * 1.6e-9 / abs(slope) / root, n0_N1600=n16, n0_N2400=n24, omega2_N2400=ev24[0],
                             sigma_per_s_N2400=(math.sqrt(-ev24[0]) * C.C_KM if ev24[0] < 0 else 0.0), profile_max_abs=amp)
            print(eos, M, side, res[side], flush=True)
        out["%s %.1f" % (eos, M)] = res
    D["near_pole_zeros"] = out

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--part"); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    if a.check:
        D = load(); ref = D["crit"]["H4 1.4"]["crit_1to0_N1200"]; lo, hi = BRACKET[("H4", 1.4)]; v = crit("H4", 1.4, lo, hi, 1200, 0)
        ok = abs(v / ref - 1) < 1e-9; print("threshold check", "PASS" if ok else "FAIL", v, ref); sys.exit(0 if ok else 1)
    D = load()
    for k, fn in (("1", part1), ("2", part2), ("3", part3), ("4", part4), ("5", part5)):
        if a.part in (None, k):
            fn(D); save(D)
