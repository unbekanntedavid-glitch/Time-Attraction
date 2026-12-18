#!/usr/bin/env python3
"""item3_remainder.py - item 3 remainder: (a) innermost-node test of the v3 code (TOV start radius r_start = 1e-3 km in v3;
re-run with 1e-4 km and 1e-2 km), (b) split of b_tal into its Hartle-Thorne (metric + fluid) part and its phi02 part in both
codes, (c) direct comparison of the radial ingredients (h2, k2, m2, p2, phi0, dipole profile F, G) on a common radial grid.
v3 side runs a working copy of the published code (work/v3copy, EOS-aligned panels, EOSB=1); nothing in the v3 folder is changed.
Usage: python3 item3_remainder.py --case APR4:1.4:new [--rstart 1e-3]  -> results/item3_remainder/<case>_<rstart>.json
       python3 item3_remainder.py --mine APR4:1.4:new                 -> results/item3_remainder/<case>_mine.json
       python3 item3_remainder.py --check
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, subprocess, argparse, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.join(HERE, ".."); OUTD = os.path.join(TOP, "results", "item3_remainder")
WK = os.path.join(TOP, "work", "v3copy", "route2_full"); sys.path.insert(0, HERE)
FR = [0.02, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.93, 0.95, 0.97, 0.98, 0.99, 0.995]
V3CODE = r'''
import sys, json, math, os
import numpy as np
sys.path.insert(0, "%(wk)s")
import r2main_b as RM, r2run_b as r2run
import sp_core as S
_orig = S.StarEOS.__init__
def _init(self, E, M, aY, r_start=1e-3, rtol=1e-12, name=""):
    _orig(self, E, M, aY, r_start=float(os.environ.get("RSTART", "1e-3")), rtol=rtol, name=name)
S.StarEOS.__init__ = _init
e, M, b = "%(e)s", %(M)s, "%(b)s"
m = RM.Model(e, M, b, **r2run.GRID); st = m.st
row = r2run.run_case(e, M, b)
a = m.solve_a(1.0, mode="self"); phi02, _ = m.scalars(a, 1.0); zero = (m.t, np.zeros_like(m.t))
c = lambda **k: m.coef(dict(dict(a=a, ae=0, tal=1, kT_prof=1.0), **k))
c00 = c(ht=0, phi02=zero)
b_ht = 4 * (c(ht=1, phi02=zero) - c00) / m.I; b_p02 = 4 * (c(ht=0, phi02=phi02) - c00) / m.I
r = np.array(%(fr)s) * st.R; fl = st.fields(r); hf = [m.ht.fields(x) for x in r]
tw, f, g, _, _ = m.prof[1.0]
out = dict(total=row["self"]["total"], b_tal=row["self"]["b_tal"], c_aether=row["self"]["c_aether"], b_ht=b_ht, b_phi02=b_p02, I=m.I, R=st.R, r_start=st.r_start,
           fields=dict(r=list(r), h2=[q["h2"] for q in hf], k2=[q["k2"] for q in hf], m2=[q["m2"] for q in hf], p2=[q["p2"] for q in hf], phi0=list(fl[6]),
                       eps=list(fl[4]), F=list(np.interp(np.log(r), tw, f)), G=list(np.interp(np.log(r), tw, g)), phi02=list(np.interp(np.log(r), phi02[0], phi02[1])),
                       a=list(np.interp(np.log(r), a[0], a[1]))))
print("JSON" + json.dumps(out, default=float))
'''
def v3(case, rstart):
    e, M, b = case.split(":")
    code = V3CODE % dict(wk=WK, e=e, M=M, b=b, fr=FR)
    env = dict(os.environ, EOSB="1", HFAC="1", RSTART=str(rstart))
    p = subprocess.run([sys.executable, "-c", code], cwd=WK, env=env, capture_output=True, text=True)
    if p.returncode: print(p.stderr[-3000:]); sys.exit(1)
    d = json.loads([l for l in p.stdout.splitlines() if l.startswith("JSON")][-1][4:]); d["case"] = case; d["rstart"] = rstart
    json.dump(d, open(os.path.join(OUTD, "%s_v3_rs%s.json" % (case.replace(":", "_"), rstart)), "w"), indent=1)
    print(case, "rstart", rstart, "total %.6e b_tal %.6e b_ht %.6e b_phi02 %.6e c_aether %.6e" % (d["total"], d["b_tal"], d["b_ht"], d["b_phi02"], d["c_aether"]), flush=True)
def mine(case, r0=1e-4):
    import ind_background as BG, ind_route2 as R2
    e, M, b = case.split(":"); M = float(M)
    orig = BG.Star.__init__
    def init(self, eos, Msun, x=BG.X_BENCH, r0_=r0): orig(self, eos, Msun, x, r0_)
    BG.Star.__init__ = init
    m = R2.Model(e, M, b); res = m.run(); st = m.st; cs = res["rows"]["coord/coupled/self"]; I = st.I
    dip = m.dipole(True); r = np.array(FR) * st.R
    fl = [st.l2fields(x) for x in r]; o = np.argsort(m.r)
    d = dict(case=case, r0=r0, total=res["decomposition"]["coord/self"]["total"], b_tal=res["decomposition"]["coord/self"]["b_tal"], c_aether=res["decomposition"]["coord/self"]["c_aether"],
             b_ht=cs["tal"] - cs["tal_l2off"], b_phi02=cs["phi02"], I=I, R=st.R,
             fields=dict(r=list(r), h2=[q["h2"] for q in fl], k2=[q["k2"] for q in fl], m2=[q["m2"] for q in fl], p2=[q["p2s"] for q in fl],
                         phi0=[st.phi0(x)[0] for x in r], eps=[st.bg(x)[4] for x in r], F=list(np.interp(r, m.r[o], dip["F"][o])), G=list(np.interp(r, m.r[o], dip["G"][o]))))
    BG.Star.__init__ = orig
    json.dump(d, open(os.path.join(OUTD, "%s_mine_r0%s.json" % (case.replace(":", "_"), r0)), "w"), indent=1)
    print(case, "mine r0", r0, "total %.6e b_tal %.6e b_ht %.6e b_phi02 %.6e c_aether %.6e" % (d["total"], d["b_tal"], d["b_ht"], d["b_phi02"], d["c_aether"]), flush=True)
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--case"); ap.add_argument("--mine"); ap.add_argument("--rstart", type=float, default=1e-3); ap.add_argument("--r0", type=float, default=1e-4)
    ap.add_argument("--check", action="store_true"); a = ap.parse_args(); os.makedirs(OUTD, exist_ok=True)
    if a.check:
        import glob
        fs = glob.glob(os.path.join(OUTD, "*.json")); ok = len(fs) >= 4 and all("b_ht" in json.load(open(f)) for f in fs)
        print("item3_remainder check:", "PASS" if ok else "FAIL", len(fs)); sys.exit(0 if ok else 1)
    if a.case: v3(a.case, a.rstart)
    if a.mine: mine(a.mine, a.r0)
