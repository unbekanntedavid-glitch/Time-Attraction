import sys, subprocess, shlex, os
from concurrent.futures import ThreadPoolExecutor
jobs = [l.strip() for l in open(sys.argv[1]) if l.strip()]; log = open(sys.argv[2], "a"); S = os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), "..", "..", "scripts")
def run(j):
    a = shlex.split(j); p = subprocess.run([sys.executable, os.path.join(S, a[0])] + a[1:], capture_output=True, text=True)
    log.write("### " + j + "\n" + p.stdout + p.stderr[-3000:] + "\n"); log.flush()
with ThreadPoolExecutor(int(sys.argv[3])) as ex: list(ex.map(run, jobs))
