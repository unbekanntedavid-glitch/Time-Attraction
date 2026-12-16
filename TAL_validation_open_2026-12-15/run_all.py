#!/usr/bin/env python3
"""run_all.py - reproducibility driver for the 2026-12-15 open-items study (TAL Route 2 validation follow-up).
  python3 run_all.py          every script in its --check mode; prints each exit code; exit 0 only if all pass
  python3 run_all.py --full   re-runs the production calculations listed in README_EN_HU.txt (several hours on 4 cores)
item3_v3_panels.py re-runs the published v3 code; it needs the v3 package (DOI 10.5281/zenodo.25229897) unpacked at the path
in the environment variable TAL_V3_DIR (default /workspace/tal_ns_sigma_prime_2026-12-14_v3); without it that check is SKIPPED.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(HERE, "scripts")
CHECKS = ["ind_jets.py", "ind_route2.py", "item1_rotation_order4.py", "item2_aether_only.py", "item2_summary.py", "item3_analyse.py", "item3_v3_panels.py", "item4_sensitivity.py", "make_figures.py",
          "ht4_moments.py", "o4_route3.py", "item1_o4_summary.py", "item3_remainder_summary.py", "item4_weakfield.py", "item4_weakfield_summary.py", "make_figures_o4.py",
          "o4_resonance.py", "o4_rescue.py", "item1_rescue_summary.py", "o4_h4_g4.py", "item1_verdict_changes_r3.py"]
FULL = [["item1_rotation_order4.py"], ["item2_aether_only.py", "--c14=-5e-10"], ["item2_aether_only.py", "--c14", "0"], ["item2_aether_only.py", "--c14", "5e-10"], ["item2_aether_only.py", "--c14", "1e-9"], ["item2_aether_only.py", "--c14", "2e-9"],
        ["item2_aether_only.py", "--c14", "5e-10", "--grid", "fine"], ["item2_summary.py"], ["item3_analyse.py"],
        ["item4_sensitivity.py", "--eos", "APR4", "--masses", "0.15,0.2,0.3,0.5,0.7,1.0,1.2,1.4,1.6,1.8,2.0,2.1", "--alpha2", "4e-7", "--tag", "APR4_yagi_fig3"], ["make_figures.py"],
        ["o4_route3.py", "--eos", "SLy", "--M", "1.4", "--bench", "new", "--tag", "g3"], ["ht4_moments.py", "--eos", "SLy", "--M", "1.4"], ["item3_remainder.py", "--case", "SLy:1.4:new", "--rstart", "1e-4"],
        ["item4_weakfield.py", "--low"], ["item4_weakfield.py", "--rout"], ["item4_weakfield_summary.py"], ["item3_remainder_summary.py"], ["item1_o4_summary.py"], ["make_figures_o4.py"],
        ["o4_resonance.py", "--eos", "APR4", "--M", "1.415"],
        ["o4_route3.py", "--eos", "SLy", "--M", "1.4", "--bench", "new", "--nth", "8", "--nph", "8", "--npan", "4", "--nout", "12", "--nseg", "120", "--tag", "aeonly_c", "--aether_only"], ["o4_rescue.py", "--eos", "SLy", "--M", "1.4", "--grid", "chk", "--tag", "c", "--models", "admix:227,gal:30000", "--redo"], ["item1_rescue_summary.py"], ["o4_h4_g4.py"], ["o4_h4_g4.py", "--g3tol8"], ["item1_verdict_changes_r3.py"]]
def main():
    bad = 0
    if "--full" in sys.argv:
        for job in FULL:
            rc = subprocess.run([sys.executable, os.path.join(S, job[0])] + job[1:], cwd=S).returncode; print("FULL", " ".join(job), "exit", rc); bad += rc != 0
    for c in CHECKS:
        if c == "item3_v3_panels.py" and not os.path.isdir(os.environ.get("TAL_V3_DIR", "/workspace/tal_ns_sigma_prime_2026-12-14_v3")):
            print("%-28s SKIPPED (v3 package not found)" % c); continue
        t0 = time.time(); p = subprocess.run([sys.executable, os.path.join(S, c), "--check"], cwd=S, capture_output=True, text=True)
        last = (p.stdout.strip().splitlines() or [""])[-1]
        print("%-28s exit %d  %5.0f s  %s" % (c, p.returncode, time.time() - t0, last), flush=True); bad += p.returncode != 0
    print("ALL CHECKS PASS" if bad == 0 else "%d CHECK(S) FAILED" % bad); sys.exit(1 if bad else 0)
if __name__ == "__main__":
    main()
