#!/usr/bin/env python3
"""analyze.py - reads the scan results and writes results/scan_summary.json (raw scan settings) and the EN/HU figures fig1, fig2, fig5.
  fig1  alpha2-hat along c2 (c14 = 1e-8, several c1) with the stability edge          (results/scan_main.jsonl)
  fig2  the c1 = 1e-5, c14 = 1e-8 row in fine c2 steps: divergences at Morse-index changes (results/scan_fine_c2.jsonl)
  (fig3 and fig4 are drawn by validity.py with the corrected values and the validity flags)
  fig5  solitary-pulsar limits vs the aether-frame velocity (CMB frame scale)             (results/pulsar_mc.json)
Usage: python3 analyze.py ; python3 analyze.py --check (re-derives the summary and compares it with the stored one)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import glob, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
B = 1.6e-9; B1, B2 = 1.5e-8, 2.5e-8
def load(fn): return [json.loads(l) for l in open(os.path.join(RES, fn))] if os.path.exists(os.path.join(RES, fn)) else []
def stable(q): return q.get("polar_morse_kT1", 1) == 0 and q.get("axial_n_neg") in (q.get("axial_n"), 0)
def summary():
    M = [q for q in load("scan_main.jsonl") if q["ok"]]; S = {}
    S["n_points"] = len(M); S["stars"] = sorted({"%s %.1f" % (q["eos"], q["M"]) for q in M})
    st = [q for q in M if stable(q)]; S["n_stable"] = len(st); S["n_unstable"] = len(M) - len(st)
    S["axial_definite_all"] = all(q["axial_n_neg"] in (q["axial_n"], 0) for q in M)
    st.sort(key=lambda q: abs(q["total"]))
    S["stable_min_abs"] = [dict(eos=q["eos"], M=q["M"], c1=q["c1"], c14=q["c14"], c2=q["c2"], total=q["total"], ratio=abs(q["total"]) / B) for q in st[:10]]
    S["grid_pass_1.6e-9"] = sum(abs(q["total"]) <= B for q in st); S["grid_pass_1.5e-8"] = sum(abs(q["total"]) <= B1 for q in st); S["grid_pass_2.5e-8"] = sum(abs(q["total"]) <= B2 for q in st)
    S["aether_only_stable_range"] = [min(q["aether_only"] for q in st), max(q["aether_only"] for q in st)]
    # same coupling, both stars stable: does any coupling pass for both?
    by = {}
    for q in M: by.setdefault((q["c1"], q["c14"], q["c2"]), {})["%s %.1f" % (q["eos"], q["M"])] = q
    both = [v for v in by.values() if len(v) == len(S["stars"]) and all(stable(x) for x in v.values())]
    S["couplings_all_stars_stable"] = len(both)
    S["couplings_all_stars_pass_1.6e-9"] = sum(all(abs(x["total"]) <= B for x in v.values()) for v in both)
    S["couplings_all_stars_pass_2.5e-8"] = sum(all(abs(x["total"]) <= B2 for x in v.values()) for v in both)
    # sign changes along the grid lines between neighbouring points, classified
    lines = []
    for axis in ("c2", "c1", "c14"):
        keyf = {"c2": lambda q: (q["eos"], q["M"], q["c1"], q["c14"]), "c1": lambda q: (q["eos"], q["M"], q["c14"], q["c2"]), "c14": lambda q: (q["eos"], q["M"], q["c1"], round(q["c2"] / max(q["c14"], 1e-30), 3))}[axis]
        G = {}
        for q in M: G.setdefault(keyf(q), []).append(q)
        for k, L in G.items():
            L.sort(key=lambda q: q[axis])
            for p, n in zip(L[:-1], L[1:]):
                if p["total"] * n["total"] < 0:
                    kind = "next to a divergence (|alpha2-hat| > 1e-5 at an end point)" if max(abs(p["total"]), abs(n["total"])) > 1e-5 else "both stable" if stable(p) and stable(n) else ("Morse index changes (divergence)" if p["polar_morse_kT1"] != n["polar_morse_kT1"] else "both unstable")
                    lines.append(dict(axis=axis, eos=p["eos"], M=p["M"], frm={a: p[a] for a in ("c1", "c14", "c2", "total", "polar_morse_kT1")}, to={a: n[a] for a in ("c1", "c14", "c2", "total", "polar_morse_kT1")}, kind=kind))
    S["sign_changes"] = lines
    F = load("scan_fine_c2.jsonl") + load("scan_zero_refine.jsonl"); fine = {}
    for q in F: fine.setdefault("%s %.1f" % (q["eos"], q["M"]), []).append(q)
    S["fine_c2_row"] = {}
    for k, L in fine.items():
        L.sort(key=lambda q: q["c2"]); zeros = []; poles = []
        for p, n in zip(L[:-1], L[1:]):
            if p["polar_morse_kT1"] != n["polar_morse_kT1"]: poles.append([p["c2"], n["c2"]])
            elif p["total"] * n["total"] < 0 and abs(p["total"]) < 1e-5 and abs(n["total"]) < 1e-5:
                s = (n["total"] - p["total"]) / (n["c2"] - p["c2"]); z = p["c2"] - p["total"] / s
                zeros.append(dict(c2_zero=z, slope=s, width_1p6e9=2 * B / abs(s), morse=p["polar_morse_kT1"]))
        S["fine_c2_row"][k] = dict(n=len(L), morse_change_brackets=poles, zeros=zeros, stable_from_c2=min([q["c2"] for q in L if stable(q)], default=None))
    Z = []
    for fn in sorted(glob.glob(os.path.join(RES, "zero_surface_*.jsonl"))):
        Z += [json.loads(l) for l in open(fn) if '"kind": "root"' in l]
    S["zero_surface"] = Z
    return S
def figs(S):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    M = [q for q in load("scan_main.jsonl") if q["ok"]]
    T = {"EN": dict(f1t="alpha2-hat along c2 (c14 = 1e-8, c13 = 0)", f1y="Route 2 total alpha2-hat", st="stable", un="unstable (Morse index > 0)", bound="|alpha2-hat| = 1.6e-9",
                    f2t="c1 = 1e-5, c14 = 1e-8: fine c2 steps", f2y="|alpha2-hat|", f2b="Morse index of the static l = 1 mode",
                    f3t="min over c2 of |alpha2-hat| / 1.6e-9 (stable points)", f4t="zero-crossing surface c14*(c1), six stars", f4y="c14 at alpha2-hat = 0",
                    f5t="solitary-pulsar 95 % limits vs aether-frame velocity", f5x="aether-frame velocity / CMB dipole velocity", f5y="95 % limit on |alpha2-hat|", tal="TAL range (proposed benchmark)", comb="combined", unst="unstable"),
         "HU": dict(f1t="alpha2-kalap c2 mentén (c14 = 1e-8, c13 = 0)", f1y="2. út összeg alpha2-kalap", st="stabil", un="instabil (Morse-index > 0)", bound="|alpha2-kalap| = 1,6e-9",
                    f2t="c1 = 1e-5, c14 = 1e-8: finom c2-lépések", f2y="|alpha2-kalap|", f2b="a statikus l = 1 módus Morse-indexe",
                    f3t="c2 szerinti minimum |alpha2-kalap| / 1,6e-9 (stabil pontok)", f4t="zérushely-felület c14*(c1), hat csillag", f4y="c14 ott, ahol alpha2-kalap = 0",
                    f5t="magányos pulzárok 95 %-os korlátja az éter-rendszer sebességének függvényében", f5x="éter-rendszer sebessége / CMB-dipólus sebessége", f5y="95 %-os korlát |alpha2-kalap|-ra", tal="TAL tartomány (javasolt benchmark)", comb="együttes", unst="instabil")}
    for lg, t in T.items():
        dec = (lambda s: s.replace(".", ",")) if lg == "HU" else (lambda s: s)
        # fig1
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
        for a, eos in zip(ax, ("SLy", "H4")):
            for c1, col in zip((3.6e-6, 1e-5, 1e-4, 1e-3, 1e-2), ("C0", "C1", "C2", "C3", "C4")):
                L = sorted([q for q in M if q["eos"] == eos and q["c14"] == 1e-8 and q["c1"] == c1], key=lambda q: q["c2"])
                if not L: continue
                x = np.array([q["c2"] for q in L]); y = np.array([q["total"] for q in L]); s = np.array([stable(q) for q in L])
                a.plot(x, np.sign(y) * np.log10(np.maximum(np.abs(y) / B, 1)), "-", color=col, alpha=0.5)
                a.plot(x[s], (np.sign(y) * np.log10(np.maximum(np.abs(y) / B, 1)))[s], "o", color=col, label="c1 = %s" % dec("%.1e" % c1))
                a.plot(x[~s], (np.sign(y) * np.log10(np.maximum(np.abs(y) / B, 1)))[~s], "x", color=col)
            a.set_xscale("log"); a.axhline(0, color="k", lw=0.8); a.set_title("%s 1.4: %s" % (eos, t["f1t"]) if lg == "EN" else "%s 1,4: %s" % (eos, t["f1t"]), fontsize=9); a.set_xlabel("c2")
        ax[0].set_ylabel("sign x log10(|alpha2-hat| / 1.6e-9)" if lg == "EN" else "előjel x log10(|alpha2-kalap| / 1,6e-9)"); ax[0].legend(fontsize=7, title="o %s, x %s" % (t["st"], t["unst"]), title_fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(TOP, "fig1_c2_lines_%s.png" % lg), dpi=150); plt.close(fig)
        # fig2
        F = load("scan_fine_c2.jsonl") + load("scan_zero_refine.jsonl")
        fig, ax = plt.subplots(2, 1, figsize=(8, 6.5), sharex=True)
        for (eos, m), col in zip((("H4", 1.4), ("SLy", 1.4), ("SLy", 2.0)), ("C0", "C1", "C2")):
            L = sorted([q for q in F if q["eos"] == eos and q["M"] == m], key=lambda q: q["c2"])
            ax[0].semilogy([q["c2"] for q in L], [abs(q["total"]) for q in L], "o-", color=col, ms=3, label=("%s %.1f" % (eos, m)) if lg == "EN" else dec("%s %.1f" % (eos, m)))
            ax[1].step([q["c2"] for q in L], [q["polar_morse_kT1"] for q in L], where="mid", color=col)
        ax[0].axhline(B, color="k", ls="--", label=t["bound"]); ax[0].set_ylabel(t["f2y"]); ax[0].set_title(t["f2t"]); ax[0].legend(fontsize=8)
        ax[1].set_ylabel(t["f2b"], fontsize=8); ax[1].set_xlabel("c2"); fig.tight_layout(); fig.savefig(os.path.join(TOP, "fig2_fine_c2_%s.png" % lg), dpi=150); plt.close(fig)
        # fig3 and fig4 are drawn by validity.py (corrected values, validity flags)
        # fig5
        P = json.load(open(os.path.join(RES, "pulsar_mc.json"))); fs = P["frame_scan"]
        fig, ax = plt.subplots(figsize=(7, 4.3)); x = [r["frame_scale"] for r in fs]
        ax.semilogy(x, [r["B1937_limit95"] for r in fs], "o-", label="PSR B1937+21"); ax.semilogy(x, [r["J1744_limit95"] for r in fs], "s-", label="PSR J1744-1134")
        ax.semilogy(x, [r["combined"] for r in fs], "^-", label=t["comb"]); ax.axhspan(7.758e-7, 1.050e-6, color="r", alpha=0.25, label=t["tal"])
        ax.set_xlabel(t["f5x"]); ax.set_ylabel(t["f5y"]); ax.set_title(t["f5t"], fontsize=9); ax.legend(fontsize=8); ax.invert_xaxis()
        fig.tight_layout(); fig.savefig(os.path.join(TOP, "fig5_frame_%s.png" % lg), dpi=150); plt.close(fig)
if __name__ == "__main__":
    S = summary(); fn = os.path.join(RES, "scan_summary.json")
    if "--check" in sys.argv:
        old = json.load(open(fn)); ok = json.dumps(old, sort_keys=True, default=float) == json.dumps(json.loads(json.dumps(S, default=float)), sort_keys=True, default=float)
        print("analyze check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(S, open(fn, "w"), indent=1, default=float); figs(S)
    print({k: S[k] for k in ("n_points", "n_stable", "grid_pass_1.6e-9", "grid_pass_1.5e-8", "grid_pass_2.5e-8", "couplings_all_stars_stable", "couplings_all_stars_pass_1.6e-9", "couplings_all_stars_pass_2.5e-8")})
