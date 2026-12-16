#!/usr/bin/env python3
"""item3_v3_panels.py - item 3 of the 2026-12-15 open-items study: cause of the 0.1-0.4 % b_tal difference between v3 and the
independent route. Runs the published v3 Route 2 code (copied read-only from the v3 package, DOI 10.5281/zenodo.25229897, into
work/v3copy; the only change is an optional set of extra radial panel edges at the EOS piece boundaries, switched by EOSB=1, and
an optional Richardson step factor) and compares b_tal with the independent route.
Usage: python3 item3_v3_panels.py --case SLy:1.4:new [--eosb 0|1] [--hfac 1] [--grid v3|fine]  -> results/item3/<tag>.json
       python3 item3_v3_panels.py --check   (verifies the stored runs: EOSB=0 reproduces r2full.json to 1e-6 relative)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, argparse, shutil, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.join(HERE, ".."); OUTD = os.path.join(TOP, "results", "item3")
V3 = os.environ.get("TAL_V3_DIR", "/workspace/tal_ns_sigma_prime_2026-12-14_v3"); WK = os.path.join(TOP, "work", "v3copy")
def prepare():
    if not os.path.exists(os.path.join(WK, "route2_full", "r2main_b.py")):
        subprocess.run("mkdir -p %s && cd %s && tar --exclude='*.zip' --exclude='*.png' --exclude='*.pdf' --exclude='__pycache__' -cf - . | (cd %s && tar xf -)" % (WK, V3, WK), shell=True, check=True)
        s = open(os.path.join(WK, "route2_full", "r2main.py")).read()
        old = "        T, Wt = [], []\n        for a_, b_ in zip(edges[:-1], edges[1:]):"
        assert old in s
        new = ("        if os.environ.get(\"EOSB\", \"0\") == \"1\":\n            from scipy.optimize import brentq as _bq\n            _hr = lambda rr: st.sol.sol(rr)[1]\n            _rb = []\n"
               "            for _hb in np.atleast_1d(st.E.hb):\n                if _hb < _hr(st.R * (1 - 1e-12)) or _hb > _hr(st.r_start): continue\n"
               "                _rb.append(_bq(lambda rr: _hr(rr) - _hb, st.r_start * 1.0001, st.R * (1 - 1e-12), xtol=1e-14))\n"
               "            self.eos_radii = _rb\n            edges = np.unique(np.r_[edges, _rb])\n" + old)
        s = s.replace(old, new).replace("    def coef(self, cfg, h=0.02, k=None):", "    def coef(self, cfg, h=0.02 * float(os.environ.get('HFAC', '1')), k=None):")
        s = s.replace("k = k if k else 0.02 / self.st.R", "k = k if k else 0.02 * float(os.environ.get('HFAC', '1')) / self.st.R")
        open(os.path.join(WK, "route2_full", "r2main_b.py"), "w").write(s)
        t = open(os.path.join(WK, "route2_full", "r2run.py")).read().replace("import r2main as RM", "import r2main_b as RM")
        t = t.replace('OUT = os.path.join(HERE, "r2full.json")', 'OUT = os.path.join(HERE, "r2full_b_unused.json")')
        open(os.path.join(WK, "route2_full", "r2run_b.py"), "w").write(t)
def run(case, eosb, hfac, grid):
    prepare(); os.makedirs(OUTD, exist_ok=True)
    e, M, b = case.split(":"); tag = "%s_%s_%s_eosb%d_h%s_%s" % (e, M, b, eosb, hfac, grid)
    env = dict(os.environ, EOSB=str(eosb), HFAC=str(hfac))
    code = ("import sys,json; sys.path.insert(0,'%s'); import r2run_b as R\n" % os.path.join(WK, "route2_full") +
            ("R.GRID=dict(nth=26,nph=26,npan=(128,80))\n" if grid == "fine" else "") +
            "r=R.run_case('%s',%s,'%s'); print(json.dumps(r,default=float))" % (e, M, b))
    t0 = time.time(); p = subprocess.run([sys.executable, "-c", code], cwd=os.path.join(WK, "route2_full"), env=env, capture_output=True, text=True)
    if p.returncode: print(p.stderr[-3000:]); sys.exit(1)
    row = json.loads(p.stdout.strip().splitlines()[-1]); row["eosb"] = eosb; row["hfac"] = hfac; row["grid"] = grid; row["wall_s"] = time.time() - t0
    json.dump(row, open(os.path.join(OUTD, tag + ".json"), "w"), indent=1); print(tag, row["self"]["b_tal"], row["self"]["total"]); return row
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--case", default="SLy:1.4:new"); ap.add_argument("--eosb", type=int, default=0)
    ap.add_argument("--hfac", default="1"); ap.add_argument("--grid", default="v3"); ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    if a.check:
        ref = {(q["eos"], q["M"], q["bench"]): q for q in json.load(open(os.path.join(V3, "route2_full", "r2full.json")))["rows"]}
        ok = True; n = 0
        for fn in sorted(os.listdir(OUTD)):
            d = json.load(open(os.path.join(OUTD, fn)))
            if d["eosb"] == 0 and d["hfac"] == "1" and d["grid"] == "v3":
                q = ref[(d["eos"], d["M"], d["bench"])]; rel = abs(d["self"]["total"] / q["self"]["total"] - 1); ok &= rel < 1e-6; n += 1
        print("item3 check:", "PASS" if ok and n > 0 else "FAIL", "reproduced v3 cases:", n); sys.exit(0 if ok and n > 0 else 1)
    run(a.case, a.eosb, a.hfac, a.grid)
