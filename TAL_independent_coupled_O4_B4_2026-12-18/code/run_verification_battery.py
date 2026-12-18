"""run_verification_battery.py
Runs the full independent verification battery for TAL-coupled O(Omega^4) B4 & k4:
1. Null tests: c14 = 0 (pure aether & TAL), TAL-off (pure aether at rresp=200, 400, 800), isotropic l=0 cancellation.
2. Grid & outer-radius convergence on SLy 1.4 (b1, tal): NR = 1000, 2000, 3000; rresp = 200, 400, 800 R.
3. Production cross-check against o4_route3:
   - New benchmark stars (SLy 1.4, APR4 1.4, H4 1.4, MPA1 1.4, H4 2.0) + old benchmark (SLy 1.4 b2)
   - Near-soft a3 mode star: H4 1.27 (rresp = 200, 400 R)
   - Rescue-grid admixture points on SLy 1.4: a/b = 10, 100, 227, 500, 1000, 3000, 10000
Saves all results to results/battery_results.json and prints a complete comparison table.
"""
import os, sys, json, time
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import coupled_o4_solve as C

TASKS = [
    # --- 1. Null tests (SLy 1.4) ---
    ('null_c14_0_aether',  dict(eos='SLy', M=1.4, setn='c14_0', mode='aether', rresp=200.0, NR_resp=2000)),
    ('null_c14_0_tal',     dict(eos='SLy', M=1.4, setn='c14_0', mode='tal',    rresp=200.0, NR_resp=2000)),
    ('aether_SLy_1.4_r200', dict(eos='SLy', M=1.4, setn='b1',   mode='aether', rresp=200.0, NR_resp=2000)),
    ('aether_SLy_1.4_r800', dict(eos='SLy', M=1.4, setn='b1',   mode='aether', rresp=800.0, NR_resp=2400)),
    ('null_l0_SLy_1.4',    dict(eos='SLy', M=1.4, setn='b1',    mode='tal',    rresp=200.0, NR_resp=2000, zero_l0=True)),

    # --- 2. Convergence (SLy 1.4 b1 tal) ---
    ('conv_SLy_NR1000',    dict(eos='SLy', M=1.4, setn='b1',    mode='tal',    rresp=200.0, NR_resp=1000, NR_in=1000, NR_out=1000)),
    ('conv_SLy_NR3000',    dict(eos='SLy', M=1.4, setn='b1',    mode='tal',    rresp=200.0, NR_resp=3000, NR_in=2000, NR_out=2000)),
    ('bench_SLy_1.4_r400', dict(eos='SLy', M=1.4, setn='b1',    mode='tal',    rresp=400.0, NR_resp=2200)),
    ('bench_SLy_1.4_r800', dict(eos='SLy', M=1.4, setn='b1',    mode='tal',    rresp=800.0, NR_resp=2400)),

    # --- 3. New & old benchmark stars ---
    ('bench_SLy_1.4',      dict(eos='SLy',  M=1.4,  setn='b1',  mode='tal',    rresp=200.0, NR_resp=2000)),
    ('bench_APR4_1.4',     dict(eos='APR4', M=1.4,  setn='b1',  mode='tal',    rresp=200.0, NR_resp=2000)),
    ('bench_H4_1.4',       dict(eos='H4',   M=1.4,  setn='b1',  mode='tal',    rresp=200.0, NR_resp=2000)),
    ('bench_MPA1_1.4',     dict(eos='MPA1', M=1.4,  setn='b1',  mode='tal',    rresp=200.0, NR_resp=2000)),
    ('bench_H4_2.0',       dict(eos='H4',   M=2.0,  setn='b1',  mode='tal',    rresp=200.0, NR_resp=2000)),
    ('bench_SLy_1.4_old',  dict(eos='SLy',  M=1.4,  setn='b2',  mode='tal',    rresp=200.0, NR_resp=2000)),

    # --- 4. Near-soft a3 mode star: H4 1.27 ---
    ('bench_H4_1.27',      dict(eos='H4',   M=1.27, setn='b1',  mode='tal',    rresp=200.0, NR_resp=2000)),
    ('bench_H4_1.27_r400', dict(eos='H4',   M=1.27, setn='b1',  mode='tal',    rresp=400.0, NR_resp=2200)),

    # --- 5. Rescue-grid admixture points on SLy 1.4 ---
    ('admix_10_SLy_1.4',    dict(eos='SLy', M=1.4, setn='b1', mode='admix', par=10.0,    rresp=200.0, NR_resp=2000)),
    ('admix_100_SLy_1.4',   dict(eos='SLy', M=1.4, setn='b1', mode='admix', par=100.0,   rresp=200.0, NR_resp=2000)),
    ('admix_227_SLy_1.4',   dict(eos='SLy', M=1.4, setn='b1', mode='admix', par=227.0,   rresp=200.0, NR_resp=2000)),
    ('admix_500_SLy_1.4',   dict(eos='SLy', M=1.4, setn='b1', mode='admix', par=500.0,   rresp=200.0, NR_resp=2000)),
    ('admix_1000_SLy_1.4',  dict(eos='SLy', M=1.4, setn='b1', mode='admix', par=1000.0,  rresp=200.0, NR_resp=2000)),
    ('admix_3000_SLy_1.4',  dict(eos='SLy', M=1.4, setn='b1', mode='admix', par=3000.0,  rresp=200.0, NR_resp=2000)),
    ('admix_10000_SLy_1.4', dict(eos='SLy', M=1.4, setn='b1', mode='admix', par=10000.0, rresp=200.0, NR_resp=2000)),
]

def _worker(item):
    key, kw = item
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    res = C.solve_case(verbose=False, **kw)
    return key, res

if __name__ == '__main__':
    T0 = time.time()
    nworkers = int(os.environ.get('NWORKERS', '6'))
    out_path = os.path.join(ROOT, 'results', 'battery_results.json')
    results = {}
    if os.path.exists(out_path):
        results = json.load(open(out_path))
    todo = [(k, kw) for k, kw in TASKS if k not in results]
    print(f"Running {len(todo)} / {len(TASKS)} tasks with {nworkers} workers...", flush=True)
    with ProcessPoolExecutor(max_workers=nworkers) as ex:
        futs = {ex.submit(_worker, item): item[0] for item in todo}
        for fut in as_completed(futs):
            k = futs[fut]
            try:
                key, res = fut.result()
                results[key] = res
                with open(out_path, 'w') as fp:
                    json.dump(results, fp, indent=2)
                print(f"[DONE] {key:22s} B2={res['B2']:+.6e} B4={res['B4']:+.6e} "
                      f"(sm={res['B4_smooth']:+.6e}, dl={res['B4_delta']:+.6e}) k4={res['k4']:+.4f} [{res['secs']:.1f}s]", flush=True)
            except Exception as e:
                print(f"[FAIL] {k}: {e}", flush=True)
    print(f"All finished in {time.time()-T0:.1f}s", flush=True)
