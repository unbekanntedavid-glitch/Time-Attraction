#!/usr/bin/env python3
"""euler_shift.py - the metric shift delta(s^2) recomputed with the fluid Euler equations (derive_fluid_euler.py) appended to the six
Einstein equations of the least-squares response (written for this study).  Without them the fluid enters the response only through
the Bianchi identity and the least-squares solution can carry near-null fluid/metric components; with them the fluid has its own
inertia.  Same iteration as l1metric.run_point (first order, one iteration in s).  Results: results/euler_shift.json.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, time
sys.dont_write_bytecode = True
import numpy as np, scipy.sparse as sps
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
OUT = os.path.join(TOP, "results", "euler_shift.json")
CASES = [("H4_c1=1e-3", ("H4", 1.4, 1e-3, 2e-7, 2e-7), (2400, 4800, 9600)), ("SLy_c1=1e-2", ("SLy", 1.4, 1e-2, 2e-7, 2e-7), (9600, 19200, 38400)),
         ("H4_c2=2.128e-7", ("H4", 1.4, 1e-5, 1e-8, 2.128241e-7), (1200, 2400, 4800)), ("SLy_c1=1e-4", ("SLy", 1.4, 1e-4, 2e-7, 2e-7), (2400, 4800, 9600))]
def load(): return json.load(open(OUT)) if os.path.exists(OUT) else {}
def save(D): json.dump(D, open(OUT + ".tmp", "w"), indent=1); os.replace(OUT + ".tmp", OUT)

def with_euler(P):
    import coupled_td as CT
    bg = CT.euler_bg(P); ob, os_ = P.blocks, P.source
    def blocks(sv):
        A, cols = ob(sv); return sps.vstack([A, CT.euler_mat(P, sv, cols, A.shape[1], bg)]).tocsr(), cols
    def source(sv, xf=None, xg=None):
        return np.r_[os_(sv, xf, xg), np.zeros(2 * P.ns)]
    P.blocks, P.source = blocks, source
    return ob, os_

def shift(P):
    w2 = P.s2_0; s0 = math.sqrt(-w2); d0, y, cols, info, F = P.dshift(s0); s1 = math.sqrt(max(s0 ** 2 + d0, 0)); d1, _, _, info1, _ = P.dshift(s1)
    return dict(dS2=float(d1), rel_shift_omega2=float(-d1 / w2), ls_rel_residual=info1["rel_residual"], einstein_rows_residual=float(sum(v ** 2 for v in info1["per_eq"].values()) ** 0.5))

def main(which=None):
    import l1metric as L1, extra_checks as EC
    D = load(); MS = EC.MS_()
    for name, p, Ns in CASES:
        if which and name != which: continue
        for N in Ns:
            key = f"{name}/N={N}"
            if key in D: continue
            t0 = time.time(); P = L1.Point(MS, *p, N=N); o = dict(N=N, omega2_frozen=P.s2_0)
            o["einstein_only"] = shift(P); with_euler(P); o["with_euler"] = shift(P); o["seconds"] = round(time.time() - t0, 1)
            D[key] = o; save(D); print(key, o, flush=True)

def check():
    import l1metric as L1, extra_checks as EC
    D = load(); MS = EC.MS_(); name, p, Ns = CASES[0]; key = f"{name}/N={Ns[0]}"; ref = D[key]
    P = L1.Point(MS, *p, N=Ns[0]); a = shift(P); with_euler(P); b = shift(P)
    ok = json.dumps(a, sort_keys=True) == json.dumps(ref["einstein_only"], sort_keys=True) or _close(a, ref["einstein_only"])
    ok = ok and _close(b, ref["with_euler"]); print("euler_shift check", key, "PASS" if ok else "FAIL"); return ok

def _close(a, b):
    if isinstance(a, dict): return set(a) == set(b) and all(_close(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)): return len(a) == len(b) and all(_close(x, y) for x, y in zip(a, b))
    if isinstance(a, float): return abs(a - b) <= 1e-6 * max(1.0, abs(b))
    return a == b

if __name__ == "__main__":
    if "--check" in sys.argv: sys.exit(0 if check() else 1)
    main(sys.argv[1] if len(sys.argv) > 1 else None)
