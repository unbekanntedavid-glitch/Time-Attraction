#!/usr/bin/env python3
"""runq.py - small job queue: runq.py <jobfile> <log> <nproc> <script>; each line of jobfile = arguments for script."""
import sys, subprocess, shlex
from concurrent.futures import ThreadPoolExecutor
jobs = [l.strip() for l in open(sys.argv[1]) if l.strip()]; log = open(sys.argv[2], "a")
def run(j):
    p = subprocess.run([sys.executable, sys.argv[4]] + shlex.split(j), capture_output=True, text=True)
    log.write("### " + j + "\n" + p.stdout + p.stderr[-3000:] + "\n"); log.flush()
with ThreadPoolExecutor(int(sys.argv[3])) as ex: list(ex.map(run, jobs))
