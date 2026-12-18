#!/usr/bin/env python3
"""make_figures.py - figures fig1..fig6 in English and Hungarian from the stored results (no recomputation).
  fig1  time evolution ln||y|| on the c1 = 1e-5 row (H4 1.4) and the SLy 1.4 point with Morse index 2, against the static rates
  fig2  growth rate along the c1 = 1e-5, c14 = 1e-8 row (H4 1.4, SLy 1.4) with the static thresholds and the alpha2-hat zeros
  fig3  convergence: finite elements vs shooting (grid), time-domain fit vs time step
  fig4  outer boundary: growth rate vs r_out for four conditions (fixed interior grid); the Neumann-only mode vs r_out
  fig5  re-classification of the 472 scan points: scan's Jacobi eigenvalue vs dynamical growth rate
  fig6  radial profiles of the unstable mode
  fig7  metric-coupled l = 1 system: shift of omega^2 and constraint residual against N
  fig8  constraint violation against N for finite-element and shooting sources (gate 2)
Usage: python3 make_figures.py ; python3 make_figures.py --check (all fourteen PNG files exist and are newer than their inputs)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import glob, json, math, os, sys
sys.dont_write_bytecode = True
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results"); FIG = os.path.join(TOP, "figures")
CKM = 299792.458
T = {"EN": dict(t="time t [ms]", lnN="ln ||y(t)|| - ln ||y(0)||", static="static rate (dashed)", c2="$c_2$", sig="growth rate $\\sigma$ [s$^{-1}$]",
                crit="static threshold (Morse index -> 0)", zero="$\\hat\\alpha_2=0$ (aether scan)", zeronp="$\\hat\\alpha_2=0$ next to the divergence",
                N="number of elements N", relerr="|$\\omega^2_N/\\omega^2_{shoot}-1$|", sdt="$\\sigma\\,\\Delta t$", fiterr="|fit/$\\sigma$ - 1| (raw Newmark fit)",
                rout="$r_{out}/R$", relsig="$\\sigma/\\sigma_{Dirichlet}(10^5R)$", neu="extra mode (Neumann only) $\\sigma$ [s$^{-1}$]", slope="$\\propto r_{out}^{-3/2}$",
                evmin="scan: lowest eigenvalue of the Jacobi-scaled H", stab="scan: stable, growth = 0", unst="unstable (both)", hidden="scan 'stable', growth > 0",
                rR="$r/R$", prof="mode amplitude (normalised)", t1="Time evolution (Dirichlet, $r_{out}=10^5R$, N = 1200)", t2="Growth rate along $c_1=10^{-5}$, $c_{14}=10^{-8}$ (N = 2400)",
                t3a="Grid convergence (finite elements vs shooting)", t3b="Time-step convergence (order 2)", t4a="Outer boundary (interior grid fixed)", t4b="Neumann: boundary mode",
                t5="Scan points: static eigenvalue vs growth rate", t6="Unstable mode profiles (N = 2400)", dash="dashed: Robin, dotted: Sommerfeld"),
     "HU": dict(t="idő t [ms]", lnN="ln ||y(t)|| - ln ||y(0)||", static="statikus ráta (szaggatott)", c2="$c_2$", sig="növekedési ráta $\\sigma$ [s$^{-1}$]",
                crit="statikus küszöb (Morse-index -> 0)", zero="$\\hat\\alpha_2=0$ (éter-scan)", zeronp="$\\hat\\alpha_2=0$ a divergencia mellett",
                N="elemek száma N", relerr="|$\\omega^2_N/\\omega^2_{lövés}-1$|", sdt="$\\sigma\\,\\Delta t$", fiterr="|illesztés/$\\sigma$ - 1| (nyers Newmark)",
                rout="$r_{out}/R$", relsig="$\\sigma/\\sigma_{Dirichlet}(10^5R)$", neu="többlet-módus (csak Neumann) $\\sigma$ [s$^{-1}$]", slope="$\\propto r_{out}^{-3/2}$",
                evmin="scan: a Jacobi-skálázott H legkisebb sajátértéke", stab="scan: stabil, növekedés = 0", unst="instabil (mindkettő)", hidden="scan szerint 'stabil', növekedés > 0",
                rR="$r/R$", prof="módus-amplitúdó (normált)", t1="Időfejlődés (Dirichlet, $r_{out}=10^5R$, N = 1200)", t2="Növekedési ráta a $c_1=10^{-5}$, $c_{14}=10^{-8}$ soron (N = 2400)",
                t3a="Rácskonvergencia (végeselem és lövés)", t3b="Időlépés-konvergencia (másodrend)", t4a="Külső perem (belső rács rögzítve)", t4b="Neumann: peremmódus",
                t5="Scan-pontok: statikus sajátérték és növekedési ráta", t6="Az instabil módus profiljai (N = 2400)", dash="szaggatott: Robin, pontozott: Sommerfeld")}
def J(fn): return json.load(open(os.path.join(RES, fn)))
def lab(p): return "%s %.1f, $c_2$=%.4g" % (p["eos"], p["M"], p["c2"])
def save(fig, name, lang): fig.tight_layout(); fig.savefig(os.path.join(FIG, "%s_%s.png" % (name, lang)), dpi=150); plt.close(fig)

def fig1(L):
    tr = J("time_domain_row.json"); fig, ax = plt.subplots(figsize=(7.2, 4.4))
    sel = [k for k, o in tr.items() if o["eos"] == "H4"] + [k for k, o in tr.items() if o["eos"] == "SLy" and o["sturm_n0"] == 2]
    for k in sel:
        o = tr[k]; z = np.load(os.path.join(RES, "time_traces", k + ".npz")); t = z["t"] / CKM * 1e3; y = z["lnN"] - z["lnN"][0]
        l, = ax.plot(t, y, lw=1.4, label="%s (Morse %d)" % (lab(o), o["sturm_n0"]))
        if o["sigma_static_per_km"] > 0:
            s = o["sigma_static_per_km"] * CKM / 1e3; ax.plot(t, y[-1] + s * (t - t[-1]), "--", color=l.get_color(), lw=0.8)
    ax.set_xscale("log"); ax.set_xlabel(T[L]["t"]); ax.set_ylabel(T[L]["lnN"]); ax.set_title(T[L]["t1"] + "; " + T[L]["static"], fontsize=9); ax.legend(fontsize=7); ax.grid(alpha=0.3)
    save(fig, "fig1_time_evolution", L)

def fig2(L):
    th = J("threshold.json"); fig, ax = plt.subplots(figsize=(7.2, 4.4)); z0 = {"H4 1.4": 1.7366e-7, "SLy 1.4": 2.4843e-7}
    for st, col in (("H4 1.4", "C0"), ("SLy 1.4", "C3")):
        rows = th["sweep"][st]; c2 = np.array([r["c2"] for r in rows]); s = np.array([r["sigma_per_s_2400"] for r in rows])
        ax.plot(c2, np.where(s > 0, s, np.nan), "o-", ms=3, color=col, label=st)
        cr = th["crit"][st]["crit_1to0_richardson"]; ax.axvline(cr, color=col, ls=":", lw=1.2)
        ax.plot([z0[st]], [np.interp(z0[st], c2, s)], "*", ms=12, color=col, mec="k")
        npz = th.get("near_pole_zeros", {}).get(st, {})
        for side in npz.values(): ax.axvline(side["c2_root"], color=col, ls="-.", lw=0.8)
    ax.plot([], [], "k:", label=T[L]["crit"]); ax.plot([], [], "k*", ls="", label=T[L]["zero"])
    if th.get("near_pole_zeros"): ax.plot([], [], "k-.", lw=0.8, label=T[L]["zeronp"])
    ax.set_yscale("log"); ax.set_xlabel(T[L]["c2"]); ax.set_ylabel(T[L]["sig"]); ax.set_title(T[L]["t2"], fontsize=9); ax.legend(fontsize=7); ax.grid(alpha=0.3)
    save(fig, "fig2_row_growth", L)

def fig3(L):
    cv = J("convergence.json"); sh = J("shooting.json"); fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.2))
    for k, o in cv.items():
        if k in sh and sh[k]["runs"]["160000"]["omega2"]:
            ref = sh[k]["runs"]["160000"]["omega2"][0]; Ns = [600, 1200, 2400, 4800]
            e = [abs(o["N%d" % N]["omega2"][0] / ref - 1) if o["N%d" % N]["omega2"][0] < 0 else np.nan for N in Ns]
            a.loglog(Ns, e, "o-", ms=4, label=lab(o))
    a.loglog([600, 4800], [0.05, 0.05 / 64], "k--", lw=0.8, label="$N^{-2}$"); a.set_xlabel(T[L]["N"]); a.set_ylabel(T[L]["relerr"]); a.set_title(T[L]["t3a"], fontsize=9); a.legend(fontsize=6); a.grid(alpha=0.3)
    tr = J("time_domain_row.json")
    for k, o in tr.items():
        s = o["sigma_static_per_km"]
        if s > 0:
            x = [r["dt"] * s for r in o["runs"]]; y = [abs(r["fit_last30"] / s - 1) for r in o["runs"]]; b.loglog(x, y, "o-", ms=4, label=lab(o))
    xx = np.array([0.01, 0.05]); b.loglog(xx, xx ** 2 / 12, "k--", lw=0.8, label="$(\\sigma\\Delta t)^2/12$")
    b.set_xlabel(T[L]["sdt"]); b.set_ylabel(T[L]["fiterr"]); b.set_title(T[L]["t3b"], fontsize=9); b.legend(fontsize=6); b.grid(alpha=0.3)
    save(fig, "fig3_convergence", L)

def fig4(L):
    ro = J("rout_study.json"); fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.2))
    for i, (k, o) in enumerate(ro.items()):
        d = o["dirichlet"]
        if d["5"]["omega2"][0] >= 0: continue
        ref = math.sqrt(-d["5"]["omega2"][0]); col = "C%d" % i; xs = sorted(int(x) for x in d)
        for bc, ls in (("dirichlet", "-"), ("robin", "--"), ("sommerfeld", ":")):
            if bc == "sommerfeld":
                y = [o[bc][str(x)]["damped_real_rates"][0] / ref if o[bc][str(x)].get("damped_real_rates") else np.nan for x in xs]
            else:
                y = [math.sqrt(-o[bc][str(x)]["omega2"][0]) / ref if o[bc][str(x)]["omega2"][0] < 0 else np.nan for x in xs]
            a.semilogx([10.0 ** x for x in xs], y, ls, marker="o", ms=3, color=col, label=lab(o) if bc == "dirichlet" else None)
        # the Neumann condition adds a slow boundary mode; its rate is the smallest negative eigenvalue
        neu = [o["neumann"][str(x)]["omega2"] for x in xs]
        r = [math.sqrt(-min(w, key=lambda q: abs(q))) * CKM if len(w) > o["dirichlet"][str(x)]["n0"] else np.nan for w, x in zip(neu, xs)]
        b.loglog([10.0 ** x for x in xs], r, "o-", ms=3, color=col, label=lab(o))
    for k, o in ro.items():
        d = o["dirichlet"]
        if d["5"]["omega2"][0] >= 0:
            xs = sorted(int(x) for x in d); r = [math.sqrt(-o["neumann"][str(x)]["omega2"][0]) * CKM if o["neumann"][str(x)]["omega2"][0] < 0 else np.nan for x in xs]
            b.loglog([10.0 ** x for x in xs], r, "s-", ms=4, color="k", label=lab(o) + " (stable)")
            x0 = 10.0 ** xs[0]; b.loglog([x0, 10.0 ** xs[-1]], [r[0], r[0] * (10.0 ** (xs[-1] - xs[0])) ** -1.5], "k--", lw=0.8, label=T[L]["slope"])
    a.set_xlabel(T[L]["rout"]); a.set_ylabel(T[L]["relsig"]); a.set_title(T[L]["t4a"] + "; " + T[L]["dash"], fontsize=8); a.legend(fontsize=6); a.grid(alpha=0.3)
    b.set_xlabel(T[L]["rout"]); b.set_ylabel(T[L]["neu"]); b.set_title(T[L]["t4b"], fontsize=9); b.legend(fontsize=6); b.grid(alpha=0.3)
    save(fig, "fig4_boundary", L)

def fig5(L):
    S = [json.loads(l) for l in open(os.path.join(RES, "stability_all.jsonl"))]; S = [q for q in S if q["ok"] and q["src"] == "scan_main.jsonl"]
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    sg = lambda q: q["sigma_per_s_2400"] if q.get("sigma_per_s_2400") is not None else q["sigma_per_s_1200"]
    A = [q for q in S if q["scan_morse"] == 0 and q["sturm_1200"] == 0]; B = [q for q in S if q["scan_morse"] > 0]; Cc = [q for q in S if q["scan_morse"] == 0 and q["sturm_1200"] > 0]
    ax.scatter([q["scan_evmin"] for q in A], [1.0] * len(A), s=8, c="C2", label=T[L]["stab"] + " (%d)" % len(A))
    ax.scatter([q["scan_evmin"] for q in B], [sg(q) for q in B], s=8, c="C3", label=T[L]["unst"] + " (%d)" % len(B))
    ax.scatter([q["scan_evmin"] for q in Cc], [sg(q) for q in Cc], s=60, marker="*", c="C1", edgecolors="k", label=T[L]["hidden"] + " (%d)" % len(Cc))
    ax.axvline(-1e-9, color="k", ls=":", lw=0.8); ax.set_xscale("symlog", linthresh=1e-11); ax.set_yscale("log")
    ax.set_xlabel(T[L]["evmin"]); ax.set_ylabel(T[L]["sig"] + " (1 = 0)"); ax.set_title(T[L]["t5"], fontsize=9); ax.legend(fontsize=7); ax.grid(alpha=0.3)
    save(fig, "fig5_reclassification", L)

def fig6(L):
    z = np.load(os.path.join(RES, "mode_profiles.npz")); keys = list(z["keys"]); fig, ax = plt.subplots(figsize=(7.2, 4.4))
    for i, k in enumerate(keys):
        if "r_%d" % i not in z: continue
        l, = ax.semilogx(z["r_%d" % i], z["f_%d" % i], lw=1.2, label=k.replace("_", " ")); ax.semilogx(z["r_%d" % i], z["g_%d" % i], "--", lw=0.9, color=l.get_color())
    ax.axvline(1.0, color="k", lw=0.6); ax.set_xlim(1e-3, 1e5); ax.set_xlabel(T[L]["rR"]); ax.set_ylabel(T[L]["prof"] + " (f -, g --)"); ax.set_title(T[L]["t6"], fontsize=9); ax.legend(fontsize=6); ax.grid(alpha=0.3)
    save(fig, "fig6_mode_profiles", L)

def fig7(L):
    """metric-coupled l = 1 system: |relative shift of omega^2| and the least-squares constraint residual against N (re-classified points)"""
    D = J("metric_coupled.json"); H = D["highN"]; P = D["points"]
    tl = {"EN": ("number of elements N", "|metric shift of $\\omega^2$| (relative)", "LS residual (constraint violation)", "Metric-coupled $\\ell=1$: shift and residual vs N"),
          "HU": ("elemszám N", "|a metrika okozta $\\omega^2$-eltolás| (relatív)", "LS-maradék (kényszersértés)", "Metrikával csatolt $\\ell=1$: eltolás és maradék N függvényében")}[L]
    fig, ax = plt.subplots(1, 2, figsize=(9.0, 3.8))
    for lab, nm in (("reclass_H4_c1=1e-3", "H4 1.4, $c_1=10^{-3}$"), ("reclass_SLy_c1=1e-4", "SLy 1.4, $c_1=10^{-4}$"), ("reclass_SLy_c1=1e-2", "SLy 1.4, $c_1=10^{-2}$")):
        rows = [(1200, P[lab]["modes"][0])] + sorted((int(k.rsplit("_N", 1)[1]), v["modes"][0]) for k, v in H.items() if k.startswith(lab + "_N"))
        Ns = [a for a, _ in rows]; sh = [abs(m["rel_shift_omega2"]) for _, m in rows]; rs = [m["ls_rel_residual"] for _, m in rows]
        l, = ax[0].loglog(Ns, sh, "o-", label=nm); ax[1].loglog(Ns, rs, "s-", color=l.get_color(), label=nm)
    for a, yl in zip(ax, tl[1:3]): a.set_xlabel(tl[0]); a.set_ylabel(yl); a.grid(alpha=0.3, which="both"); a.legend(fontsize=7)
    fig.suptitle(tl[3], fontsize=9)
    save(fig, "fig7_metric_coupling", L)

def fig8(L):
    """gate 2: constraint violation of the metric-coupled system against N for the different sources (SLy 1.4, c1 = 1e-2, r_out = 1e4 R)"""
    D = J("gate2_residual.json"); O = D["orders"]
    tl = {"EN": ("number of elements N", "constraint violation (rel. LS residual)", "Constraint violation vs N, SLy 1.4, $c_1=10^{-2}$", {"fe_own": "FE eigenvector", "cubic": "shooting, cubic spline", "exact": "shooting, ODE derivatives", "linear": "shooting, linear interp.", "root_mismatch": "shooting at another step count's root"}, "slope 2"),
          "HU": ("elemszám N", "kényszersértés (relatív LS-maradék)", "Kényszersértés N függvényében, SLy 1,4, $c_1=10^{-2}$", {"fe_own": "végeselemes sajátvektor", "cubic": "lövés, köbös spline", "exact": "lövés, ODE-deriváltak", "linear": "lövés, lineáris interp.", "root_mismatch": "lövés más lépésszám gyökével"}, "2-es meredekség")}[L]
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    rows = [(k, O[k]["N"], O[k]["residual"]) for k in ("fe_own", "cubic", "exact", "linear")] + [("root_mismatch", D["root_mismatch"]["N"], D["root_mismatch"]["residual"])]
    for k, Ns, rs in rows:
        ax.loglog(Ns, rs, "o-" if k != "root_mismatch" else "x--", label=tl[3][k])
    Ns = np.array([9600, 38400]); ax.loglog(Ns, 3e-4 * (Ns / 9600.0) ** -2, "k:", lw=0.8, label=tl[4])
    ax.set_xlabel(tl[0]); ax.set_ylabel(tl[1]); ax.set_title(tl[2], fontsize=9); ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=7)
    save(fig, "fig8_constraint_convergence", L)

NAMES = ["fig1_time_evolution", "fig2_row_growth", "fig3_convergence", "fig4_boundary", "fig5_reclassification", "fig6_mode_profiles", "fig7_metric_coupling", "fig8_constraint_convergence"]
if __name__ == "__main__":
    if "--check" in sys.argv:
        newest = max(os.path.getmtime(p) for p in glob.glob(os.path.join(RES, "*")) if os.path.isfile(p) and not p.endswith(("checks.json", ".tmp")))
        ok = all(os.path.exists(os.path.join(FIG, "%s_%s.png" % (n, L))) and os.path.getmtime(os.path.join(FIG, "%s_%s.png" % (n, L))) >= newest for n in NAMES for L in ("EN", "HU"))
        print("make_figures check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    os.makedirs(FIG, exist_ok=True)
    for L in ("EN", "HU"):
        for f in (fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig8): f(L)
    print("figures written")
