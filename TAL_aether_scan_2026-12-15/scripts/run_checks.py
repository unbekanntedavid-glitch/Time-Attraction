#!/usr/bin/env python3
"""run_checks.py - runs every --check mode of this package and writes results/checks.json (command, exit code, last line).
Usage: python3 run_checks.py [--check]  (--check: verifies that results/checks.json lists every script with exit code 0)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(os.path.dirname(HERE), "results", "checks.json")
CMDS = ["constraints.py --check", "make_grid.py --check", "normalisation_check.py --check", "pulsar_mc.py --check", "novelty_search.py --check",
        "analyze.py --check", "minimax.py --check", "uncertainty.py --check", "scan_core.py --check", "scan_run.py --check", "zero_surface.py --check",
        "a_resolution.py --check", "o4_crosscheck.py --check", "resolution_point.py --check", "convergence_hr.py --check", "scan_hr.py --check", "validity.py --check", "omega4_verdicts.py --check", "o4_bench.py --check", "b4_null_test.py --check", "b4_diag.py --check", "b4_res.py --check", "o4_aeonly_xcheck.py --check", "b4_null_test3.py --check", "o4_aeonly_xcheck3.py --check", "o4_crosscheck3.py --check", "o4_bench3.py --check", "o4_grid3.py --check", "verdict_changes_o4.py --check", "o4_route3_equiv.py --check"]
if __name__ == "__main__":
    if "--check" in sys.argv:
        d = json.load(open(OUT)); ok = len(d["runs"]) == len(CMDS) and all(r["exit"] == 0 for r in d["runs"])
        print("run_checks check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    runs = []
    for c in CMDS:
        t = time.time(); p = subprocess.run([sys.executable] + c.split(), cwd=HERE, capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
        last = (p.stdout.strip().splitlines() or [""])[-1][:300]
        runs.append(dict(cmd="python3 " + c, exit=p.returncode, last_line=last, seconds=round(time.time() - t, 1))); print(runs[-1], flush=True)
    json.dump(dict(when=time.strftime("%Y-%m-%d %H:%M:%S %Z"), runs=runs), open(OUT, "w"), indent=1)
