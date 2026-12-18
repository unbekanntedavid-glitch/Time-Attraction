#!/usr/bin/env python3
"""run_checks.py - runs every --check mode of the scripts (each re-computes a stored number and compares) and writes results/checks.json.
make_package.py --check is run separately after packaging (it checks the ZIP itself).
Usage: cd scripts; python3 run_checks.py
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
SCRIPTS = ["derive_l1_dynamics.py", "stability_all.py", "time_domain.py", "threshold.py", "shooting.py", "convergence.py", "rout_study.py",
           "mode_profiles.py", "coupled_matter.py", "constraints.py", "derive_l1_metric.py", "l1sparse.py", "l1metric.py",
           "shooting_scaled.py", "extra_checks.py", "gate2_residual.py", "derive_fluid_euler.py", "euler_shift.py", "coupled_td.py", "coupled_mol.py", "gate3_attempts.py", "gate3_frobenius.py", "gate3_core_sensitivity.py", "gate3_cm.py", "gate3_topeigs.py", "scoupled_convergence.py", "gate3_classify.py",
           "make_figures.py", "build_docs.py"]
if __name__ == "__main__":
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1"); out = []
    for s in SCRIPTS:
        t0 = time.time(); p = subprocess.run([sys.executable, os.path.join(HERE, s), "--check"], capture_output=True, text=True, env=env, cwd=HERE)
        last = [l for l in p.stdout.splitlines() if "check" in l][-1:] or p.stdout.splitlines()[-1:]
        out.append(dict(script=s, exit_code=p.returncode, line=last[0] if last else p.stderr[-300:], seconds=round(time.time() - t0, 1)))
        print(out[-1], flush=True)
    json.dump(dict(checks=out, all_pass=all(o["exit_code"] == 0 for o in out)), open(os.path.join(TOP, "results", "checks.json"), "w"), indent=1)
    print("all pass" if all(o["exit_code"] == 0 for o in out) else "some checks did not pass"); sys.exit(0 if all(o["exit_code"] == 0 for o in out) else 1)
