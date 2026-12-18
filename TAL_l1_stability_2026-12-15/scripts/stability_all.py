#!/usr/bin/env python3
"""stability_all.py - re-classifies every point of the aether scan (scan_main, scan_fine_c2, scan_zero_refine) with a threshold-free
inertia count and the dynamical growth rate of the l = 1 aether tilt.
For each point: scan Morse index (stored), dense Jacobi-scaled count of this run (same as stab.inertia), Sturm count n(0) of H at
N = 1200 and N = 2400 (r_out = 1e5 R, Dirichlet), at r_out = 1e6 R, with Neumann and Robin outer conditions, and the lowest generalised
eigenvalue omega^2 of H v = omega^2 M v (Dirichlet, N = 1200; N = 2400 for unstable or near-marginal points) -> growth rate sigma = sqrt(-omega^2) when negative.
Usage: python3 stability_all.py [--workers 4]  -> results/stability_all.jsonl (resumable)
       python3 stability_all.py --check        (recomputes two stored points and compares, relative 1e-8 on omega^2)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time, multiprocessing as mp
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
SCAN = os.environ.get("TAL_SCAN_RESULTS", os.path.join(TOP, "inputs", "aether_scan", "results"))
OUT = os.path.join(TOP, "results", "stability_all.jsonl")

def points():
    P = []
    for fn in ("scan_main.jsonl", "scan_fine_c2.jsonl", "scan_zero_refine.jsonl"):
        for ln in open(os.path.join(SCAN, fn)):
            q = json.loads(ln)
            if q.get("ok"):
                P.append(dict(src=fn, eos=q["eos"], M=q["M"], c1=q["c1"], c14=q["c14"], c2=q["c2"], total=q["total"],
                              scan_morse=q["polar_morse_kT1"], scan_evmin=q["polar_evmin_kT1"]))
    return P

def key(p): return "%s|%s|%.1f|%.6e|%.6e|%.6e" % (p["src"], p["eos"], p["M"], p["c1"], p["c14"], p["c2"])

def work(p):
    import l1core as C
    t0 = time.time(); cpl = C.cpl_from(p["c1"], p["c14"], p["c2"]); o = dict(p)
    try:
        s = C.System(p["eos"], p["M"], cpl, N=1200)
        o["dense_morse"], o["dense_evmin"] = s.morse(); o["sturm_1200"] = s.sturm(0.0)
        n0, ev = s.lowest_omega2(1, rel=1e-9); o["omega2_1200"] = ev[0]
        s2 = C.System(p["eos"], p["M"], cpl, N=2400); o["sturm_2400"] = s2.sturm(0.0)
        # the N = 2400 eigenvalue is bisected for unstable or near-marginal points (dense Jacobi eigenvalue below 1e-8)
        o["omega2_2400"] = s2.lowest_omega2(1, rel=1e-9)[1][0] if (o["sturm_1200"] > 0 or o["sturm_2400"] > 0 or o["dense_evmin"] < 1e-8) else None
        o["sturm_rout1e6"] = C.System(p["eos"], p["M"], cpl, N=1440, rout_fac=1e6).sturm(0.0)
        sn = C.System(p["eos"], p["M"], cpl, N=1200, bc="neumann"); o["sturm_neumann"] = sn.sturm(0.0)
        o["omega2_neumann"] = sn.lowest_omega2(1, rel=1e-8)[1][0]
        o["sturm_robin"] = C.System(p["eos"], p["M"], cpl, N=1200, bc="robin").sturm(0.0)
        for k in ("1200", "2400"):
            w2 = o["omega2_" + k]; o["sigma_per_s_" + k] = None if w2 is None else (math.sqrt(-w2) * C.C_KM if w2 < 0 else 0.0)
        o["ok"] = True
    except Exception as e:
        o["ok"] = False; o["err"] = repr(e)
    o["runtime_s"] = time.time() - t0
    return o

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=4); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    if a.check:
        ref = [json.loads(l) for l in open(OUT)]; ref = [q for q in ref if q["ok"]]
        pick = [min(ref, key=lambda q: q["omega2_1200"]), max(ref, key=lambda q: q["omega2_1200"] if q["omega2_1200"] < 0 else -1e9)]
        ok = True
        for q in pick:
            o = work({k: q[k] for k in ("src", "eos", "M", "c1", "c14", "c2", "total", "scan_morse", "scan_evmin")})
            good = o["sturm_1200"] == q["sturm_1200"] and abs(o["omega2_1200"] / q["omega2_1200"] - 1) < 1e-8
            ok &= good; print(q["eos"], q["M"], q["c1"], q["c14"], q["c2"], o["omega2_1200"], q["omega2_1200"], good)
        print("stability_all check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    P = points(); done = set()
    if os.path.exists(OUT):
        done = {key(json.loads(l)) for l in open(OUT)}
    todo = [p for p in P if key(p) not in done]; todo.sort(key=lambda p: (p["eos"], p["M"]))
    print("points", len(P), "to do", len(todo), flush=True)
    with mp.Pool(a.workers) as pool, open(OUT, "a") as f:
        for o in pool.imap_unordered(work, todo, chunksize=2):
            f.write(json.dumps(o) + "\n"); f.flush()
            print(time.strftime("%H:%M:%S"), o["eos"], o["M"], "c1 %.1e c14 %.1e c2 %.3e" % (o["c1"], o["c14"], o["c2"]),
                  "scan %d sturm %s/%s w2 %s" % (o["scan_morse"], o.get("sturm_1200"), o.get("sturm_2400"), o.get("omega2_1200")), "%.0fs" % o["runtime_s"], flush=True)
