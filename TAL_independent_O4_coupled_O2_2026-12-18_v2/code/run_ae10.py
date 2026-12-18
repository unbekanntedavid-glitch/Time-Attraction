import os
"""run_ae10.py EOS (M|Hc=val) SET r0fac routfac -> appends a JSON line to results/ae10_runs.jsonl"""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ht4_solve as HS
from solve_ae10 import Background, solve
SETS = {
 'b1': (5e-6, 4e-6, -5e-6, -4.9995e-6),                       # r3 'new' benchmark (text)
 'b2': (5e-6, 4.00103200026e-6, -4.9999999995e-6, -1e-6),     # r3 'old' benchmark (text)
 'yagi3': (1e-4, -4.3348e-5, 0.0, -2.49988e-5),               # r3 Item 4: c+=c-=1e-4, alpha1=1e-4, alpha2=4e-7
 'gen13': (1e-4, 1e-4, -1e-4, -5e-5),                         # c13=0, c14=5e-5 (own test set)
}
eos, mspec, setn, r0, ro = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
scale = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
t0 = time.time()
st = HS.Star(eos, Hc=float(mspec[3:])) if mspec.startswith('Hc=') else HS.Star(eos, float(mspec))
bg = Background(st)
cs = tuple(scale*c for c in SETS[setn])
o = solve(bg, cs, r0fac=r0, routfac=ro)
from scipy.integrate import simpson
ri = bg.ri; Om = -simpson(4*np.pi*bg.mi*bg.ei*ri, x=ri)     # Newtonian binding energy with the energy density
rec = dict(eos=eos, mspec=mspec, set=setn, scale=scale, r0=r0, rout=ro, M=st.M, R=st.R, C=st.M/st.R, Hc=st.Hc, Lq=o['Lq'], Lb=o['Lb'],
           sigma=2*o['Lq']/st.M, OmN=Om, nodes=o['nodes'], rms=o['rms'], F0=o['F0'], secs=time.time()-t0)
print(json.dumps(rec))
with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results', 'ae10_runs.jsonl'), 'a') as fh:
    fh.write(json.dumps(rec) + '\n')
