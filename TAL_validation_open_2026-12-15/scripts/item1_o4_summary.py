#!/usr/bin/env python3
"""item1_o4_summary.py - item 1: O(Omega^4) corrections, convergence and verdicts from results/item1_o4/*.json (o4_route3.py).
Per star:  alpha2-hat(Omega) = alpha2-hat_2 (1 + k4 Omega^2) at fixed central enthalpy (Omega = 2 pi f / c in 1/km), plus the shift
to fixed observed gravitational mass, Delta_M = -(d alpha2-hat_2/dM) dM(Omega), dM = (dM/dOmega^2) Omega^2 (item1_rotation_order4.json).
Absolute O(Omega^4) part: 4 B4 Omega^2 / I - alpha2-hat_2 J3 Omega^2 / I  (= alpha2-hat_2 k4 Omega^2).
Pulsars: PSR B1937+21 (641.928 Hz) and PSR J1744-1134 (245.426 Hz).  Limits: combined 1.6e-9 (Shao et al. 2013, same alpha2-hat
for both pulsars); with unequal values aB = k aJ the combined 95 % limit on |aJ| is recomputed with the Monte Carlo of
pulsar_mc_shao.py (1e6 draws per pulsar); single-pulsar limits 2.61e-8 (B1937+21) and 1.64e-8 (J1744-1134): 95 % limits of the
Monte Carlo reimplementation (4e6 draws, aether-scan study 2026-12-15); Shao et al. 2013 publish 2.5e-8 and 1.5e-8.
'Expansion reliable' requires |k4 Omega^2| <= 0.3 (the unknown O(Omega^6) term is then expected below ~0.1 relative).
Usage: python3 item1_o4_summary.py [--check]  -> results/item1_o4/summary.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); D = os.path.join(HERE, "..", "results", "item1_o4")
C_KMS = 299792.458; MSUN_KM = 1.4766250614046494
FHZ = {"B1937+21": 641.928, "J1744-1134": 245.426}; OM2 = {k: (2 * math.pi * f / C_KMS) ** 2 for k, f in FHZ.items()}
LIM = {"combined": 1.6e-9, "B1937+21": 2.61e-8, "J1744-1134": 1.64e-8}   # r3: 95 % limits of the Monte Carlo reimplementation (aether-scan study, 4e6 draws: 1.641e-8, 2.610e-8); Shao et al. 2013 publish 1.5e-8, 2.5e-8
EOS = ["APR4", "H4", "MPA1", "SLy", "T1", "T2"]; MS = [1.2, 1.4, 1.6, 2.0]
def load(tag):
    out = {}
    for fn in glob.glob(os.path.join(D, "*_%s.json" % tag)):
        if os.path.basename(fn).startswith(("resonance", "moments")): continue
        d = json.load(open(fn))
        if tag == "aeonly" and d["M"] not in (1.2, 1.4, 1.6, 2.0): continue     # pulsar-mass aether-only runs: used by item1_rescue_summary.py only
        out[(d["eos"], d["M"], d["bench"])] = d
    return out
def dM_table():
    rows = json.load(open(os.path.join(HERE, "..", "results", "item1_rotation_order4.json")))["rows"]
    return {(r["eos"], r["M"]): r["dM_per_Om2"] for r in rows}
_MC = {}
def combined_limit_ratio(k):
    """95 % limit on |aJ| when aB = k aJ (Monte Carlo of Shao et al. 2013, reimplemented in pulsar_mc_shao.py)."""
    import pulsar_mc_shao as PM
    if "X" not in _MC:
        rng = np.random.default_rng(20261215); _MC["X"] = {n: PM.draws(n, 1000000, rng)[0] for n in ("B1937+21", "J1744-1134")}
    key = round(float(k), 4)
    if key not in _MC:
        _MC[key] = PM.combined_limit(_MC["X"]["B1937+21"], _MC["X"]["J1744-1134"], kB=float(k), kJ=1.0, half=2e-6)
    return _MC[key]
def corrections(res, dMt):
    """per star: corrected values for both pulsars (fixed observed mass)."""
    out = {}
    for eos in EOS:
        pts = [(m, res[(eos, m, b)]) for m in MS for b in ("new",) if (eos, m, b) in res]
        if not pts: continue
        ms = np.array([p[0] for p in pts]); a2 = np.array([p[1]["alpha2hat_2"] for p in pts])
        dadm = np.gradient(a2, ms) if len(ms) > 1 else np.zeros_like(a2)
        for (m, d), g in zip(pts, dadm):
            row = dict(eos=eos, M=m, alpha2hat_2=d["alpha2hat_2"], k4=d["k4"], k4_B=d["k4_B"], k4_J=d["k4_J"], B2=d["B2"], B4=d["B4"], I=d["I"], J3=d["J3"])
            for p, om2 in OM2.items():
                o4 = d["alpha2hat_2"] * d["k4"] * om2
                dm = -g * dMt[(eos, m)] * om2 / MSUN_KM
                row[p] = dict(k4Om2=d["k4"] * om2, o4_abs=o4, massshift_abs=dm, total=d["alpha2hat_2"] + o4 + dm,
                              reliable=bool(abs(d["k4"] * om2) <= 0.3))
            out["%s %.1f" % (eos, m)] = row
    return out
def corr_bench(res, dMt):
    out = {}
    for b in ("new", "old"):
        sub = {(k[0], k[1], "new"): v for k, v in res.items() if k[2] == b}
        out[b] = corrections(sub, dMt)
    return out
def verdict_rows(rows, label):
    """combined, B1937-only, J1744-only verdicts over a set of stars (worst case)."""
    if not rows: return None
    v = dict(label=label, n=len(rows))
    aB = np.array([r["B1937+21"]["total"] for r in rows.values()]); aJ = np.array([r["J1744-1134"]["total"] for r in rows.values()])
    a2 = np.array([r["alpha2hat_2"] for r in rows.values()])
    relB = [r["B1937+21"]["reliable"] for r in rows.values()]; relJ = [r["J1744-1134"]["reliable"] for r in rows.values()]
    v["O2_max_abs"] = float(np.max(np.abs(a2))); v["O2_min_abs"] = float(np.min(np.abs(a2)))
    v["B1937_max_abs"] = float(np.max(np.abs(aB))); v["B1937_min_abs"] = float(np.min(np.abs(aB)))
    v["J1744_max_abs"] = float(np.max(np.abs(aJ))); v["J1744_min_abs"] = float(np.min(np.abs(aJ)))
    v["B1937_reliable_all"] = bool(all(relB)); v["J1744_reliable_all"] = bool(all(relJ))
    v["n_unreliable_B1937"] = int(sum(1 for x in relB if not x)); v["n_unreliable_J1744"] = int(sum(1 for x in relJ if not x))
    v["J1744_only_ratio_min"] = float(np.min(np.abs(aJ)) / LIM["J1744-1134"]); v["J1744_only_ratio_max"] = float(np.max(np.abs(aJ)) / LIM["J1744-1134"])
    comb = []
    for name, r in rows.items():
        aj = r["J1744-1134"]["total"]; ab = r["B1937+21"]["total"]
        if aj == 0: continue
        k = ab / aj; L = combined_limit_ratio(k) if abs(k) < 50 else float("nan")
        comb.append(dict(star=name, k_B_over_J=k, limit_on_J=L, ratio=abs(aj) / L if L == L and L > 0 else float("nan"), reliable=r["B1937+21"]["reliable"]))
    v["combined"] = comb
    rr = [c["ratio"] for c in comb if c["ratio"] == c["ratio"]]
    v["combined_ratio_min"] = float(min(rr)) if rr else None; v["combined_ratio_max"] = float(max(rr)) if rr else None
    return v
def convergence():
    out = []
    for fn in sorted(glob.glob(os.path.join(D, "*_new_g3.json"))):
        d3 = json.load(open(fn)); key = (d3["eos"], d3["M"])
        row = dict(star="%s %.1f" % key, g3=d3["k4"], a2_g3=d3["alpha2hat_2"])
        for t in ("g2", "g4", "g3r400"):
            f2 = fn.replace("_g3.json", "_%s.json" % t)
            if os.path.exists(f2): d = json.load(open(f2)); row[t] = d["k4"]; row["a2_" + t] = d["alpha2hat_2"]
        if len(row) > 3: out.append(row)
    return out
def build():
    dMt = dM_table()
    g3 = load("g3"); cb = corr_bench(g3, dMt)
    S = dict(Omega2_per_km2=OM2, limits=LIM, convergence=convergence(), bench=cb)
    S["verdict_bench_new"] = verdict_rows(cb["new"], "TAL new benchmark (alpha2-hat_2 7.75e-7..1.05e-6)")
    S["verdict_bench_old"] = verdict_rows(cb["old"], "TAL old benchmark")
    for tag, lab in (("mm", "minimax c14 at c1 = 3.6e-6 (aether scan)"), ("zs", "per-star zero-surface roots at c1 = 3.6e-6"), ("aeonly", "pure aether part, new-benchmark couplings")):
        res = load(tag)
        if res:
            # mass shift: use d alpha2-hat/dM across the masses of each EOS at this coupling set (zs: per-star couplings -> omitted)
            rows = corrections(res, dMt)
            if tag == "zs":
                for r in rows.values():
                    for p in OM2: r[p]["total"] -= r[p]["massshift_abs"]; r[p]["massshift_abs"] = 0.0
            S["rows_" + tag] = rows; S["verdict_" + tag] = verdict_rows(rows, lab)
    sp = glob.glob(os.path.join(D, "H4_1.4_new_scanH4.json"))
    if sp:
        d = json.load(open(sp[0]))
        S["scan_point_H4_1.4"] = dict(cpl=d["cpl"], alpha2hat_2=d["alpha2hat_2"], scan_code_value=-1.1197894769341634e-08, B2=d["B2"], B4=d["B4"], k4=d["k4"],
                                     k4Om2_B1937=d["k4"] * OM2["B1937+21"], k4Om2_J1744=d["k4"] * OM2["J1744-1134"])
    return S
def _clean(o):
    if isinstance(o, dict): return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, list): return [_clean(v) for v in o]
    if isinstance(o, float) and not math.isfinite(o): return None
    return o
if __name__ == "__main__":
    fn = os.path.join(D, "summary.json")
    if "--check" in sys.argv:
        ref = json.load(open(fn)); dMt = dM_table(); cb = corr_bench(load("g3"), dMt)
        ok = all(abs(cb[b][s]["B1937+21"]["total"] / ref["bench"][b][s]["B1937+21"]["total"] - 1) < 1e-12 for b in cb for s in cb[b])
        print("item1_o4_summary check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    S = _clean(build()); json.dump(S, open(fn, "w"), indent=1)
    for k in [k for k in S if k.startswith("verdict")]:
        v = S[k]
        if v: print(k, {kk: vv for kk, vv in v.items() if kk != "combined"})
