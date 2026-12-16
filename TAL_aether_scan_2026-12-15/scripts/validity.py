#!/usr/bin/env python3
"""validity.py - validity range of the scan and corrected scan conclusions (written after the resolution correction of
2026-12-15).  Inputs (all in results/): scan_main.jsonl (scan settings), scan_hr.jsonl (raised resolution, scan_core.MID_RES),
convergence_hr.jsonl, a_resolution.jsonl (v3 at scan settings vs the independent ind_route2 code), o4_crosscheck3.jsonl
(O(Omega^4) coefficient from the fixed o4 code of this package, scripts/o4_route3.py), zero_surface_*.jsonl, minimax.json; read-only: the o4 minimax / zero-surface runs of
/workspace/tal_validation_open_2026-12-15/results/item1_o4.
Criteria:
  (R) resolution: the scan-setting error of alpha2-hat is measured against ind_route2 at representative points as
      E = kappa * max(c1, c2); points with E above the bound 1.6e-9 by a factor 6 (max(c1, c2) >= 1e-4) are 'resolution-affected';
  (S) slow rotation: the O(Omega^4) coefficient must satisfy |k4| (Omega/c)^2 <= 0.3 for PSR J1744-1134 at representative points;
      the largest scan c1 level for which every o4 point at or below it passes is c1_valid.
Writes results/validity.json and figures fig3_min_map, fig4_zero_surface, fig6_validity (EN, HU).
Usage: python3 validity.py ;  python3 validity.py --check  (re-derives validity.json and compares)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import glob, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
BENCH = {}
_bf = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "o4_bench3.jsonl")
if os.path.exists(_bf):
    for _l in open(_bf):
        if _l.strip(): _b = json.loads(_l); BENCH[(_b["case"], _b["eos"], round(_b["M"], 3))] = _b
VALO4 = "/workspace/tal_validation_open_2026-12-15/results/item1_o4"; O4CODE = "/workspace/tal_validation_open_2026-12-15/scripts/o4_route2.py"
B = 1.6e-9; B1, B2 = 1.5e-8, 2.5e-8; REL_MAX = 0.3; MAXC_RES = 1e-4
def load(fn): return [json.loads(l) for l in open(os.path.join(RES, fn))] if os.path.exists(os.path.join(RES, fn)) else []
def stable(q): return q.get("polar_morse_kT1", 1) == 0 and q.get("axial_n_neg") in (q.get("axial_n"), 0)
def k(q): return (q["eos"], q["M"], round(q["c1"], 12), round(q["c14"], 14), round(q["c2"], 13))
def build():
    V = {}
    # (R) resolution error of the scan settings, measured against ind_route2
    A = load("a_resolution.jsonl"); ind = {k(r): r for r in A if r["code"] != "v3" and r.get("total") is not None}
    sc = {k(r): r for r in A if r["code"] == "v3" and r["n"] == [300, 300]}
    meas = []
    for kk, s in sc.items():
        i = ind.get(kk)
        if i is None or abs(i["total"]) > 1e-5: continue           # points next to a divergence are excluded from the fit
        mc = max(s["c1"], s["c2"]); meas.append(dict(eos=s["eos"], c1=s["c1"], c14=s["c14"], c2=s["c2"], scan=s["total"], ind=i["total"], diff=s["total"] - i["total"], maxc=mc, ratio=abs(s["total"] - i["total"]) / mc))
    big = [m for m in meas if m["maxc"] >= MAXC_RES]; small = [m for m in meas if m["maxc"] < MAXC_RES]
    V["resolution"] = dict(points=meas, kappa_max_affected=max(m["ratio"] for m in big), kappa_median_affected=float(np.median([m["ratio"] for m in big])),
                           floor_unaffected_max_abs=max(abs(m["diff"]) for m in small), criterion="resolution-affected if max(c1, c2) >= %g" % MAXC_RES)
    C = load("convergence_hr.jsonl"); conv = {}
    for r in C: conv.setdefault("%s %.1f c1=%g c14=%g c2=%.4g" % (r["eos"], r["M"], r["c1"], r["c14"], r["c2"]), {})[r["level"]] = dict(total=r["total"], aether_only=r["aether_only"])
    V["convergence"] = conv
    V["convergence_mid_high_max_abs_c1_le_1e-4"] = max([abs(v["MID"]["total"] - v["HIGH"]["total"]) for kk, v in conv.items() if "MID" in v and "HIGH" in v and float(kk.split("c1=")[1].split()[0]) <= 1e-4] or [float("nan")])
    # (S) slow-rotation validity from the o4 code
    O = load("o4_crosscheck3.jsonl")
    V["o4"] = [dict(eos=r["eos"], M=r["M"], c1=r["c1"], c14=r["c14"], c2=r["c2"], alpha2hat_2=r["alpha2hat_2"], k4_km2=r["k4_km2"], rel_J1744=r["rel_O4"]["J1744-1134"], rel_B1937=r["rel_O4"]["B1937+21"],
                    abs_J1744=r["alpha2hat_2"] * r["rel_O4"]["J1744-1134"], abs_B1937=r["alpha2hat_2"] * r["rel_O4"]["B1937+21"]) for r in O]
    levels = sorted({q["c1"] for q in load("scan_main.jsonl")}); c1v = None
    for c1 in levels:
        sub = [o for o in V["o4"] if o["c1"] <= c1 * (1 + 1e-9) and o["c2"] < MAXC_RES]
        if sub and all(abs(o["rel_J1744"]) <= REL_MAX for o in sub): c1v = c1
        else: break
    V["c1_valid"] = c1v
    bad = [o for o in V["o4"] if abs(o["rel_J1744"]) > REL_MAX]
    V["c1_first_failing_o4"] = min([o["c1"] for o in bad if o["c2"] < MAXC_RES], default=None)
    lc2 = [o for o in V["o4"] if o["c2"] >= MAXC_RES]
    V["large_c2_o4"] = lc2; V["large_c2_valid"] = all(abs(o["rel_J1744"]) <= REL_MAX for o in lc2) if lc2 else None
    # classification and corrected values
    M = [q for q in load("scan_main.jsonl") if q["ok"]]; H = {k(q): q for q in load("scan_hr.jsonl")}
    rows = []
    for q in M:
        mc = max(q["c1"], q["c2"]); hr = H.get(k(q))
        if c1v is None or q["c1"] > c1v * (1 + 1e-9): cls = "outside slow-rotation validity (c1 > c1_valid)"
        elif mc >= MAXC_RES and not V["large_c2_valid"]: cls = "outside slow-rotation validity (c2 >= 1e-4)"
        elif mc >= MAXC_RES: cls = "valid, recomputed at MID_RES" if hr else "valid range, resolution-affected, not recomputed"
        else: cls = "valid, scan settings adequate"
        val = hr["total"] if cls.startswith("valid, recomputed") else (q["total"] if cls == "valid, scan settings adequate" else None)
        rows.append(dict(eos=q["eos"], M=q["M"], c1=q["c1"], c14=q["c14"], c2=q["c2"], stable=stable(q), scan_total=q["total"], hr_total=hr["total"] if hr else None, value=val, cls=cls))
    V["rows"] = rows
    from collections import Counter
    V["counts"] = {c: n for c, n in Counter(r["cls"] for r in rows).items()}
    V["counts_stable"] = {c: n for c, n in Counter(r["cls"] for r in rows if r["stable"]).items()}
    V["n_resolution_affected"] = sum(max(r["c1"], r["c2"]) >= MAXC_RES for r in rows); V["n_resolution_affected_stable"] = sum(max(r["c1"], r["c2"]) >= MAXC_RES and r["stable"] for r in rows)
    ok = [r for r in rows if r["stable"] and r["value"] is not None]; ok.sort(key=lambda r: abs(r["value"]))
    V["valid_stable_n"] = len(ok); V["valid_stable_min"] = ok[:8]
    V["valid_pass_1.6e-9"] = sum(abs(r["value"]) <= B for r in ok); V["valid_pass_1.5e-8"] = sum(abs(r["value"]) <= B1 for r in ok); V["valid_pass_2.5e-8"] = sum(abs(r["value"]) <= B2 for r in ok)
    by = {}
    for r in rows: by.setdefault((r["c1"], r["c14"], r["c2"]), []).append(r)
    both = [v for v in by.values() if len(v) == 2 and all(x["stable"] and x["value"] is not None for x in v)]
    V["valid_couplings_both_stable"] = len(both); V["valid_couplings_both_pass_2.5e-8"] = sum(all(abs(x["value"]) <= B2 for x in v) for v in both)
    V["recomputed_shift_max_abs"] = max([abs(r["hr_total"] - r["scan_total"]) for r in rows if r["hr_total"] is not None and r["cls"].startswith("outside slow-rotation validity (c2")] or [0.0])
    V["recomputed_shift_max_abs_c1_1e-4"] = max([abs(r["hr_total"] - r["scan_total"]) for r in rows if r["hr_total"] is not None and abs(r["c1"] / 1e-4 - 1) < 1e-9] or [0.0])
    # zero surface and minimax
    Z = []
    for fn in sorted(glob.glob(os.path.join(RES, "zero_surface_*.jsonl"))): Z += [json.loads(l) for l in open(fn) if '"kind": "root"' in l]
    V["zero_surface_valid"] = [dict(eos=z["eos"], M=z["M"], c1=z["c1"], root_c14=z["root_c14"], c2=z["c2_at_root"]) for z in Z if c1v is not None and z["c1"] <= c1v * (1 + 1e-9)]
    V["zero_surface_flagged"] = [dict(eos=z["eos"], M=z["M"], c1=z["c1"], root_c14=z["root_c14"]) for z in Z if c1v is None or z["c1"] > c1v * (1 + 1e-9)]
    mm = json.load(open(os.path.join(RES, "minimax.json"))); xo = {}
    for tag in ("mm", "zs"):
        # o4_route3 values (o4_bench3.jsonl) at the o4 code's own minimax / zero-crossing couplings (taken from the O(Omega^2) part)
        for (cs, e_, m_), d in sorted(BENCH.items()):
            if cs != tag: continue
            xo.setdefault(tag, []).append(dict(eos=e_, M=m_, c14=d["cpl"][3] + d["cpl"][0], alpha2hat_2=d["alpha2hat_2"], B4=d["B4"], I=d["I"], fixed=True))
    V["minimax_c1"] = mm["c1"]; V["minimax_this"] = mm["all_24"]
    if xo.get("mm"):
        V["minimax_o4_max_abs"] = max(abs(r["alpha2hat_2"]) for r in xo["mm"]); V["minimax_o4_ratio"] = V["minimax_o4_max_abs"] / B
    if xo.get("zs"):
        V["zero_surface_o4_at_our_roots_abs_range"] = [min(abs(r["alpha2hat_2"]) for r in xo["zs"]), max(abs(r["alpha2hat_2"]) for r in xo["zs"])]
        # B4 (O(Omega^4)) from o4_route3 (o4_bench3.jsonl)
        zf = [r for r in xo["zs"] if r["fixed"]]; V["zero_surface_o4_B4_n_fixed"] = len(zf); V["zero_surface_o4_B4_n_prefix_superseded"] = len(xo["zs"]) - len(zf)
        OJ = (2 * math.pi / 4.0748e-3 / 299792.458) ** 2; OB = (2 * math.pi / 1.5578e-3 / 299792.458) ** 2     # (Omega/c)^2 in km^-2
        if zf:
            V["zero_surface_o4_B4_range"] = [min(r["B4"] for r in zf), max(r["B4"] for r in zf)]
            a4 = [abs(4 * r["B4"] / r["I"]) for r in zf]
            V["zero_surface_o4_abs_Omega4_J1744_range"] = [min(a4) * OJ, max(a4) * OJ]; V["zero_surface_o4_abs_Omega4_B1937_range"] = [min(a4) * OB, max(a4) * OB]
        else:
            V["zero_surface_o4_B4_range"] = None; V["zero_surface_o4_abs_Omega4_J1744_range"] = None; V["zero_surface_o4_abs_Omega4_B1937_range"] = None
    V["o4_source"] = "scripts/o4_route3.py (this package; o4_route2.py of the validation folder with C0 quintic B-splines at the EOS boundaries and the surface, scaled solve, gauge fixing; it uses the ind_route2 field solvers for the O(Omega^2) fields)"
    return V
def figs(V):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    rows = V["rows"]; c1v = V["c1_valid"]
    T = {"EN": dict(f3t="min over c2 of |alpha2-hat| / 1.6e-9, stable points; hatched: outside validity", f4t="zero-crossing surface c14*(c1); open: outside validity", f4y="c14 at alpha2-hat = 0",
                    a="|scan - ind_route2| vs max(c1, c2)", ax="max(c1, c2)", ay="|alpha2-hat difference|", b="O(Omega^4) size from the o4 code", bx="c1", by="|k4| (Omega/c)^2", lim="0.3"),
         "HU": dict(f3t="c2 szerinti minimum |alpha2-kalap| / 1,6e-9, stabil pontok; sraffozott: érvényességen kívül", f4t="zérus-átmeneti felület c14*(c1); üres: érvényességen kívül", f4y="c14 ott, ahol alpha2-kalap = 0",
                    a="|scan - ind_route2| a max(c1, c2) függvényében", ax="max(c1, c2)", ay="|alpha2-kalap eltérés|", b="az O(Omega^4) tag nagysága (o4 kód)", bx="c1", by="|k4| (Omega/c)^2", lim="0,3")}
    for lg, t in T.items():
        dec = (lambda s: s.replace(".", ",")) if lg == "HU" else (lambda s: s)
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for a, eos in zip(ax, ("SLy", "H4")):
            c14s = sorted({r["c14"] for r in rows}); c1s = sorted({r["c1"] for r in rows}); Z = np.full((len(c1s), len(c14s)), np.nan); Hh = np.zeros_like(Z, dtype=bool)
            for i, c1 in enumerate(c1s):
                for j, c14 in enumerate(c14s):
                    L = [r for r in rows if r["eos"] == eos and r["c1"] == c1 and r["c14"] == c14 and r["stable"]]
                    v = [abs(r["value"]) / B for r in L if r["value"] is not None]
                    if v: Z[i, j] = math.log10(min(v))
                    elif L: Hh[i, j] = True
            im = a.imshow(Z, origin="lower", aspect="auto", cmap="viridis", vmin=0, vmax=4)
            for i in range(len(c1s)):
                for j in range(len(c14s)):
                    if not np.isnan(Z[i, j]): a.text(j, i, dec("%.1f" % Z[i, j]), ha="center", va="center", fontsize=6, color="w")
                    elif Hh[i, j]: a.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, hatch="///", color="0.5", lw=0))
            a.set_xticks(range(len(c14s))); a.set_xticklabels([dec("%.0e" % v) for v in c14s], rotation=60, fontsize=7); a.set_yticks(range(len(c1s))); a.set_yticklabels([dec("%.1e" % v) for v in c1s], fontsize=7)
            a.set_xlabel("c14"); a.set_ylabel("c1"); a.set_title(("%s 1.4: " if lg == "EN" else "%s 1,4: ") % eos + t["f3t"], fontsize=7)
        fig.colorbar(im, ax=ax, label="log10"); fig.savefig(os.path.join(TOP, "fig3_min_map_%s.png" % lg), dpi=150, bbox_inches="tight"); plt.close(fig)
        Z = []
        for fn in sorted(glob.glob(os.path.join(RES, "zero_surface_*.jsonl"))): Z += [json.loads(l) for l in open(fn) if '"kind": "root"' in l]
        fig, ax = plt.subplots(figsize=(7.5, 4.5)); G = {}
        for z in Z: G.setdefault("%s %.1f" % (z["eos"], z["M"]), []).append(z)
        for i, (kk, L) in enumerate(sorted(G.items())):
            L.sort(key=lambda z: z["c1"]); col = "C%d" % i
            ax.plot([z["c1"] for z in L], [z["root_c14"] for z in L], "-", color=col, alpha=0.4)
            v = [z for z in L if c1v is not None and z["c1"] <= c1v * (1 + 1e-9)]; w = [z for z in L if z not in v]
            ax.plot([z["c1"] for z in v], [z["root_c14"] for z in v], "o", color=col, label=kk if lg == "EN" else dec(kk)); ax.plot([z["c1"] for z in w], [z["root_c14"] for z in w], "o", mfc="none", color=col)
        if c1v: ax.axvline(c1v, color="k", ls=":", lw=0.8)
        ax.set_xscale("log"); ax.set_xlabel("c1"); ax.set_ylabel(t["f4y"]); ax.set_title(t["f4t"], fontsize=9); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(TOP, "fig4_zero_surface_%s.png" % lg), dpi=150); plt.close(fig)
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2)); P = V["resolution"]["points"]
        ax[0].loglog([p["maxc"] for p in P], [abs(p["diff"]) for p in P], "o"); xs = np.geomspace(1e-6, 1e-1, 20)
        ax[0].loglog(xs, V["resolution"]["kappa_max_affected"] * xs, "k--", lw=0.8); ax[0].axhline(B, color="r", ls=":"); ax[0].axvline(MAXC_RES, color="0.5", ls=":")
        ax[0].set_xlabel(t["ax"]); ax[0].set_ylabel(t["ay"]); ax[0].set_title(t["a"], fontsize=9)
        O = [o for o in V["o4"] if o["c2"] < MAXC_RES]
        ax[1].loglog([o["c1"] for o in O], [abs(o["rel_J1744"]) for o in O], "s", label="PSR J1744-1134"); ax[1].loglog([o["c1"] for o in O], [abs(o["rel_B1937"]) for o in O], "o", label="PSR B1937+21")
        ax[1].axhline(REL_MAX, color="k", ls="--", lw=0.8); ax[1].set_xlabel(t["bx"]); ax[1].set_ylabel(t["by"]); ax[1].set_title(t["b"], fontsize=9); ax[1].legend(fontsize=8)
        fig.tight_layout(); fig.savefig(os.path.join(TOP, "fig6_validity_%s.png" % lg), dpi=150); plt.close(fig)
if __name__ == "__main__":
    V = build(); fn = os.path.join(RES, "validity.json")
    if "--check" in sys.argv:
        ok = json.dumps(json.load(open(fn)), sort_keys=True, default=float) == json.dumps(json.loads(json.dumps(V, default=float)), sort_keys=True, default=float)
        print("validity check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(V, open(fn, "w"), indent=1, default=float); figs(V)
    print(json.dumps({q: V[q] for q in ("c1_valid", "c1_first_failing_o4", "large_c2_valid", "counts_stable", "n_resolution_affected", "n_resolution_affected_stable", "valid_stable_n", "valid_pass_1.6e-9", "valid_pass_1.5e-8", "valid_pass_2.5e-8", "valid_couplings_both_stable", "valid_couplings_both_pass_2.5e-8", "recomputed_shift_max_abs")}, indent=1, default=float))
    print("kappa", V["resolution"]["kappa_max_affected"], V["resolution"]["kappa_median_affected"], "floor", V["resolution"]["floor_unaffected_max_abs"]); print("min", V["valid_stable_min"][:3])
