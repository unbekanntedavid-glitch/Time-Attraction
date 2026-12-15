#!/usr/bin/env python3
"""region_scan.py - alpha2-hat over (c14, y = c14/c2, c1) with c13 = 0 (c3 = -c1, c4 = c14 - c1), c1 at or above the tilt-stability
minimum of the micro-action package (3.544e-6), for five stars across the compactness range (H4 1.2; SLy 1.2, 1.4, 1.6, 2.0 Msun),
aether only and aether + TAL (benchmark x).
Route 1: Gupta et al. 2021 (A.14), m2 -> infinity, with the computed sigma, sigma'. Route 2: eta F(x, C) of Foutch 2026 (aether part).
Usage: python3 region_scan.py --part K   (K = 0, 1, 2: one c1 value; writes region_part_K.json; the three parts can run in parallel)
       python3 region_scan.py            (merges the parts, computing missing ones; writes region_scan.json, region_scan.csv, fig6_*_EN/HU.png)
       python3 region_scan.py --check [--check-tol 1e-6]   (recomputes and compares with region_scan.json)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, csv, json, math, os, sys, time
import numpy as np
import sigma_prime as SPm
import sp_core as S
HERE = os.path.dirname(os.path.abspath(__file__))
C1S = [3.6e-6, 5e-6]               # tilt stability needs c1 >= 3.544e-6 (micro-action package, row 'tilt')
C14S = [1e-8, 1e-7, 1e-6, 4e-6, 2.5e-5]   # c14 < 1e-8 with c1 >= 3.6e-6 is numerically stiff for the shooting scheme (not computed; see the PDFs)
YS = [0.3, 1.0, 3.0]                     # y = c14 / c2
STARS = [("H4", 1.2), ("SLy", 1.2), ("SLy", 1.4), ("SLy", 1.6), ("SLy", 2.0)]
ALPHA2_WEAK = 4e-7                       # weak-field |alpha2| bound used in the micro-action package

def couplings(c14, y, c1):
    c2 = c14 / y
    return dict(c1=c1, c2=c2, c3=-c1, c4=c14 - c1)

def alpha12(c14, c2):
    a1 = -4 * c14; a2 = -(c14 / 2) * (1 - c14 / c2)      # c13 = 0, linear order (as in sigma_prime.validation_summary)
    return a1, a2

def run(c1s):
    L = SPm.sym()["L"]; stars = []
    for e, m in STARS:
        st = S.StarEOS(SPm.make_eos(e), m, SPm.ALPHA_Y, name=e); st.E = SPm.make_eos(e); stars.append((e, m, st))
    pts = []
    for c1 in c1s:
      for c14 in C14S:
        for y in YS:
            cv = couplings(c14, y, c1); c2 = c14 / y; a1, a2 = alpha12(c14, c2)
            row = dict(c1=c1, c14=c14, c2=c2, y=y, alpha1=a1, alpha2=a2, alpha2_weak_ok=int(abs(a2) < ALPHA2_WEAK))
            worst_ae = 0.0; worst_cpl = 0.0
            for e, m, st in stars:
                ra = S.solve_star_shoot(st, L, cv, 0.0, rout_fac=1e5); rc = S.solve_star_shoot(st, L, cv, 1.0, rout_fac=1e5)
                for tag, r in (("ae", ra), ("cpl", rc)):
                    a2h = SPm.a1hat_strong(r["sigma"], 0.0, m, 1e12, a1, a2, c14, 2 * c1, 0.0, 3 * c2, sp1=r["sigma_prime"])[1]
                    row["sigma_%s_%s%g" % (tag, e, m)] = r["sigma"]; row["sigma_prime_%s_%s%g" % (tag, e, m)] = r["sigma_prime"]
                    row["alpha2hat_%s_%s%g" % (tag, e, m)] = a2h
                    if tag == "ae":
                        worst_ae = max(worst_ae, abs(a2h))
                    else:
                        worst_cpl = max(worst_cpl, abs(a2h))
            row["worst_alpha2hat_ae"] = worst_ae; row["worst_alpha2hat_cpl"] = worst_cpl
            row["route1_pass_ae"] = int(worst_ae < SPm.A2HAT_SPIN); row["route1_pass_cpl"] = int(worst_cpl < SPm.A2HAT_SPIN)
            row["route2_alpha2hat_max"] = c14 * abs(min(SPm.FOUTCH_F)) if abs(y - 1) < 1e-9 else float("nan")
            pts.append(row); SPm.log("c1=%.1e c14=%.2e y=%.1f worst ae %.2e cpl %.2e" % (c1, c14, y, worst_ae, worst_cpl))
    return pts

def summarize(pts):
    # derived thresholds (aether only): largest c14 with route-1 pass, per y
    thr = {}
    for c1 in C1S:
        for y in YS:
            ok = [p["c14"] for p in pts if p["y"] == y and p["c1"] == c1 and p["route1_pass_ae"]]
            thr["c1=%g,y=%g" % (c1, y)] = max(ok) if ok else 0.0
    for p in pts:
        sc = [p[k] for k in p if k.startswith("sigma_cpl_")]; scs = [p[k] for k in p if k.startswith("sigma_cpl_SLy")]
        p["speed_ok"] = int(p["c1"] >= p["c14"])     # spin-1 speed^2 ~ c1/c14 >= 1 (no gravitational Cherenkov), c13 = 0
        p["coupled_resolved"] = int(all(s > 0 for s in sc) and max(scs) / min(scs) < 3.0) if all(s > 0 for s in scs) else 0
    lin = [SPm.A2HAT_SPIN * p["c14"] / p["worst_alpha2hat_ae"] for p in pts if p["speed_ok"]]
    slope = [p["worst_alpha2hat_ae"] / p["c14"] for p in pts if p["speed_ok"]]
    res = [p for p in pts if p["coupled_resolved"] and p["speed_ok"]]
    out = dict(c14_max_route1_aether_only_linear=min(lin), alpha2hat_ae_over_c14_range=[min(slope), max(slope)],
               n_points=len(pts), n_speed_ok=sum(p["speed_ok"] for p in pts), n_coupled_resolved=len(res),
               min_worst_alpha2hat_cpl_resolved=min(p["worst_alpha2hat_cpl"] for p in res) if res else float("nan"),
               c14_min_coupled_resolved=min(p["c14"] for p in res) if res else float("nan"),
               route2_eta_max_region_S=3.925e-9,
               points=pts, c14_grid=C14S, y_grid=YS, c1_grid=C1S, stars=["%s %g" % s for s in STARS],
               c14_max_route1_aether_only=thr, any_route1_pass_aether_only=int(any(p["route1_pass_ae"] for p in pts)),
               min_worst_alpha2hat_aether_only=min(p["worst_alpha2hat_ae"] for p in pts), any_route1_pass_with_TAL=int(any(p["route1_pass_cpl"] for p in pts)),
               
               route2_eta_max_line_L=SPm.FOUTCH_ETA_MAX, route2_note="Foutch 2026 gives F only on line L (x ~ 1) and region S (x << 1); eta < 3.925e-9 needed in region S")
    return out

def figure(R):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    meta = {"Author": "David Szabolcsi (ORCID: 0009-0005-6300-074X)", "Copyright": "CC BY-NC 4.0 International"}
    T = {"EN": dict(t="alpha2-hat (solitary pulsars, bound 1.6e-9) against c14; c13 = 0",
                    x="c14", y="largest |alpha2-hat| over five stars (C = 0.126-0.278)", ae="Route 1, aether only, c1 = 5e-6, c14/c2 = ", c1="Route 1, aether only, c14/c2 = 1, c1 = ", cpl="Route 1, aether + TAL (benchmark x)",
                    b="bound 1.6e-9", r2="Route 2 (Foutch 2026, aether part, line L)", bm="benchmark c14 = 4e-6"),
         "HU": dict(t="alpha2-kalap (magányos pulzárok, korlát 1,6e-9) c14 függvényében; c13 = 0",
                    x="c14", y="legnagyobb |alpha2-kalap| öt csillagon (C = 0,126-0,278)", ae="1. út, csak éter, c1 = 5e-6, c14/c2 = ", c1="1. út, csak éter, c14/c2 = 1, c1 = ", cpl="1. út, éter + TAL (benchmark x)",
                    b="korlát 1,6e-9", r2="2. út (Foutch 2026, éter-rész, L egyenes)", bm="benchmark c14 = 4e-6")}
    P = R["points"]
    for lang, L in T.items():
        fig, ax = plt.subplots(figsize=(8, 5))
        for i, y in enumerate(R["y_grid"]):
            pp = [p for p in P if p["y"] == y and p["c1"] == 5e-6]
            ax.loglog([p["c14"] for p in pp], [p["worst_alpha2hat_ae"] for p in pp], "-o", ms=3, color="C%d" % i, label=L["ae"] + "%g" % y)
            ax.loglog([p["c14"] for p in pp], [p["worst_alpha2hat_cpl"] for p in pp], ":", color="C%d" % i, lw=1)
        ax.plot([], [], "k:", label=L["cpl"])
        for j, c1 in enumerate(R["c1_grid"]):
            if c1 == 5e-6:
                continue
            pp = [p for p in P if p["y"] == 1.0 and p["c1"] == c1]
            ax.loglog([p["c14"] for p in pp], [p["worst_alpha2hat_ae"] for p in pp], "-s", ms=2.5, lw=0.8, color="C%d" % (5 + j), label=L["c1"] + "%g" % c1)
        cc = np.array(R["c14_grid"]); ax.loglog(cc, cc * abs(min(SPm.FOUTCH_F)), "k--", lw=1.2, label=L["r2"])
        ax.axhline(SPm.A2HAT_SPIN, color="r", lw=1.2, label=L["b"]); ax.axvline(4e-6, color="grey", ls="-.", lw=1, label=L["bm"])
        ax.set_xlabel(L["x"]); ax.set_ylabel(L["y"]); ax.set_title(L["t"], fontsize=8.5); ax.legend(fontsize=6.5)
        fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig6_alpha2hat_region_%s.png" % lang), dpi=150, metadata=meta); plt.close(fig)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); ap.add_argument("--check-tol", type=float, default=1e-6)
    ap.add_argument("--part", type=int, default=None)
    a = ap.parse_args()
    if a.part is not None:
        pts = run([C1S[a.part]]); json.dump(json.loads(json.dumps(pts, default=float)), open(os.path.join(HERE, "region_part_%d.json" % a.part), "w"), indent=1); return
    if a.check:
        R = summarize(run(C1S)); R = json.loads(json.dumps(R, default=float))
        ref = json.load(open(os.path.join(HERE, "region_scan.json"))); bad = SPm.compare(ref, R, a.check_tol)
        if bad:
            print("REGION CHECK FAILED (%d), first: %s" % (len(bad), bad[:5])); sys.exit(1)
        print("REGION CHECK PASSED within relative tolerance %g" % a.check_tol); return
    pts = []
    for k in range(len(C1S)):
        pp = os.path.join(HERE, "region_part_%d.json" % k)
        pts += json.load(open(pp)) if os.path.exists(pp) else json.loads(json.dumps(run([C1S[k]]), default=float))
    R = summarize(pts); R = json.loads(json.dumps(R, default=float))
    json.dump(R, open(os.path.join(HERE, "region_scan.json"), "w"), indent=1, sort_keys=True)
    with open(os.path.join(HERE, "region_scan.csv"), "w", newline="", encoding="utf-8") as fh:
        keys = ["c1", "c14", "c2", "y", "alpha1", "alpha2", "alpha2_weak_ok", "worst_alpha2hat_ae", "worst_alpha2hat_cpl", "route1_pass_ae", "route1_pass_cpl"]
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader()
        for p in R["points"]:
            w.writerow({k: ("%.10g" % p[k]) if isinstance(p[k], float) else p[k] for k in keys})
    figure(R); SPm.log("region scan written")

if __name__ == "__main__":
    main()
