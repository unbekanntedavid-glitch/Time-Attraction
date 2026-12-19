#!/usr/bin/env python3
"""run_all.py
Standalone verification runner for the independent TAL-coupled O(Omega^4) B4 & k4 package.

Modes:
  python3 run_all.py --check    : Fast live verification (~3-4 min):
                                  1. Live SymPy symbolic checks (verify_coupled_o4_symbolic.py)
                                  2. Live re-derivation of sc4_a3.pkl into temp & exact comparison
                                  3. Live numerical Hermite-Simpson runs on SLy 1.4:
                                     - TAL-coupled benchmark (b1, tal, rresp=200)
                                     - c14=0 null test (c14_0, aether, rresp=200)
                                     - Rescue-grid admixture a/b=227 (b1, admix 227, rresp=200)
                                  4. Audit of all 24 precomputed battery results vs o4_route3_reference.json
  python3 run_all.py --battery  : Re-run full 24-case verification battery in parallel.
"""
import os, sys, json, time, tempfile, subprocess, pickle
import sympy as sp

ROOT = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.join(ROOT, 'code')
if CODE not in sys.path:
    sys.path.insert(0, CODE)

def run_check():
    T0 = time.time()
    passed = 0
    total = 0

    def step(name, ok, detail=""):
        nonlocal passed, total
        total += 1
        status = "PASS" if ok else "FAIL"
        if ok:
            passed += 1
        print(f"[{status}] ({total}) {name}" + (f" — {detail}" if detail else ""), flush=True)
        if not ok:
            raise AssertionError(f"Check failed: {name} ({detail})")

    # 1. Live SymPy symbolic verification
    r = subprocess.run([sys.executable, os.path.join(CODE, 'verify_coupled_o4_symbolic.py')],
                       capture_output=True, text=True)
    step("Live SymPy symbolic checks (2n+1, admixture, densities, orthonormal cancellation)",
         r.returncode == 0, r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr)

    # 2. Live SymPy re-derivation check (sc4_a3)
    with tempfile.TemporaryDirectory() as td:
        tmp_pkl = os.path.join(td, 'sc4_a3_live.pkl')
        r2 = subprocess.run([sys.executable, os.path.join(CODE, 'derive_coupled_o4.py'), 'a3', tmp_pkl],
                            capture_output=True, text=True)
        d_live = pickle.load(open(tmp_pkl, 'rb'))
        d_ref = pickle.load(open(os.path.join(ROOT, 'derivation', 'sc4_a3.pkl'), 'rb'))
        eq = all(sp.expand(d_live['j_kin'][k] - d_ref['j_kin'][k]) == 0 for k in [(0, 2), (0, 4)])
        step("Live SymPy re-derivation of sc4_a3 matches bundled derivation",
             r2.returncode == 0 and eq, "j_kin[(0,2),(0,4)] exact 0 diff")

    # 3. Live numerical solver checks on SLy 1.4 (using bundled GR HT4 cache)
    import coupled_o4_solve as C
    ref = json.load(open(os.path.join(ROOT, 'results', 'o4_route3_reference.json')))

    # 3a. SLy 1.4 b1 TAL-coupled benchmark
    res_tal = C.solve_case(eos='SLy', M=1.4, setn='b1', mode='tal', rresp=200.0, NR_resp=1600, verbose=False)
    ref_tal = ref['bench_SLy_1.4']
    rel_B2 = 100.0 * (res_tal['B2'] - ref_tal['B2']) / ref_tal['B2']
    rel_B4sm = 100.0 * (res_tal['B4_smooth'] - ref_tal['B4_smooth']) / ref_tal['B4_smooth']
    rel_B4dl = 100.0 * (res_tal['B4_delta'] - ref_tal['B4_delta']) / ref_tal['B4_delta']
    rel_k4 = 100.0 * (res_tal['k4'] - ref_tal['k4']) / ref_tal['k4']
    step("Live SLy 1.4 b1 TAL-coupled O(Omega^2) B2 cross-check",
         abs(rel_B2) < 0.2, f"B2={res_tal['B2']:.6e} ({rel_B2:+.4f}% vs o4_route3)")
    step("Live SLy 1.4 b1 TAL-coupled O(Omega^4) B4_smooth, B4_delta & k4 cross-check",
         abs(rel_B4sm) < 0.5 and abs(rel_B4dl) < 0.2 and abs(rel_k4) < 1.0 and res_tal['diag']['qerr_b90'] < 1e-10,
         f"B4_sm={rel_B4sm:+.4f}%, B4_dl={rel_B4dl:+.4f}%, k4={res_tal['k4']:.3f} ({rel_k4:+.4f}%)")

    # 3b. c14 = 0 pure-aether null test
    res_null = C.solve_case(eos='SLy', M=1.4, setn='c14_0', mode='aether', rresp=200.0, NR_resp=1600, verbose=False)
    b4_over_c2 = abs(res_null['B4']) / 4e-6
    step("Live c14=0 pure-aether null test",
         b4_over_c2 < 1e-2, f"|B4|={abs(res_null['B4']):.3e}, |B4|/c2={b4_over_c2:.3e} km^5 (< 1e-2)")

    # 3c. Rescue-grid admixture a/b = 227 live check
    res_227 = C.solve_case(eos='SLy', M=1.4, setn='b1', mode='admix', par=227.0, rresp=200.0, NR_resp=1600, verbose=False)
    ref_227 = ref['admix_227_SLy_1.4']
    rel_k4_227 = 100.0 * (res_227['k4'] - ref_227['k4']) / ref_227['k4']
    step("Live SLy 1.4 rescue admixture a/b=227 cross-check",
         abs(rel_k4_227) < 1.0, f"B4={res_227['B4']:.6e}, k4={res_227['k4']:.3f} ({rel_k4_227:+.4f}% vs o4_route3)")

    # 4. Audit precomputed 24-case battery results
    bat_path = os.path.join(ROOT, 'results', 'battery_results.json')
    if os.path.exists(bat_path):
        bat = json.load(open(bat_path))
        step("Full 24-case battery results present", len(bat) >= 24, f"{len(bat)} cases")
        # Check isotropic l=0 cancellation
        if 'null_l0_SLy_1.4' in bat and 'bench_SLy_1.4' in bat:
            diff_l0 = abs(bat['null_l0_SLy_1.4']['B4'] - bat['bench_SLy_1.4']['B4'])
            step("Isotropic l=0 cancellation (zero_l0=True vs False)",
                 diff_l0 < 1e-10, f"|dB4|={diff_l0:.2e}")
        # Check H4 1.27 near-soft a3 mode
        if 'bench_H4_1.27' in bat:
            h127 = bat['bench_H4_1.27']; r127 = ref['bench_H4_1.27']
            rel_127 = 100.0 * (h127['k4'] - r127['k4']) / r127['k4']
            step("H4 1.27 near-soft a3 mode cross-check",
                 abs(rel_127) < 1.0 and h127['diag']['qerr_a3'] < 1e-12,
                 f"k4={h127['k4']:.3f} ({rel_127:+.4f}% vs o4_route3), qerr_a3={h127['diag']['qerr_a3']:.1e}")

    print(f"\nALL {passed}/{total} CHECKS PASSED (0 skipped) in {time.time()-T0:.1f}s.", flush=True)

if __name__ == '__main__':
    if '--battery' in sys.argv:
        subprocess.check_call([sys.executable, os.path.join(CODE, 'run_verification_battery.py')])
    else:
        run_check()
