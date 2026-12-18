import os
import sys, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ht4_solve as HS
from solve_ae10 import Background
from solve_ae01 import Drag, solve
SETS = {'b1': (5e-6, 4e-6, -5e-6, -4.9995e-6), 'b2': (5e-6, 4.00103200026e-6, -4.9999999995e-6, -1e-6),
        'yagi3': (1e-4, -4.3348e-5, 0.0, -2.49988e-5), 'gen13': (1e-4, 1e-4, -1e-4, -5e-5)}
eos, Mt, setn, r0, ro = sys.argv[1], float(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5])
scale = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
t0 = time.time()
st = HS.Star(eos, Mt); bg = Background(st)
ht = HS.HT4(st, verbose=False); ht.solve_order(1)
dr = Drag(st, ht)
cs = tuple(scale*c for c in SETS[setn])
o = solve(bg, dr, cs, r0fac=r0, routfac=ro)
rec = dict(eos=eos, M=Mt, set=setn, scale=scale, r0=r0, rout=ro, I=dr.J, LA=o['LA'], dlam=o['dlam'], dbump=o['dbump'], A0=o['A0'],
           w1c=float(dr.w[0]), nodes=o['nodes'], secs=time.time()-t0)
print(json.dumps(rec))
open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results', 'ae01_runs.jsonl'), 'a').write(json.dumps(rec) + '\n')
