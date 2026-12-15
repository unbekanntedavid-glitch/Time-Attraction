#!/usr/bin/env python3
"""r2first.py - Route 2 at strictly first order in the TAL coupling x (the decoupling theorem of v2, section 'Route 2 extended to TAL'):
alpha2-hat = [aether only, phi = 0 solution] + [TAL action + on-shell scalar evaluated on the phi = 0 aether solution]
(dipole profile kT = 0, aether rotation solved with kT = 0, Hartle-Thorne l = 2 deformation and phi02, phi11 included).
The aether-only part is read from r2full.json; the TAL part is computed here with the same 3D machinery (r2main).
Usage: python3 r2first.py [--check]  -> r2first.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import r2main as RM, r2run
OUT = os.path.join(HERE, "r2first.json")

def tal_first(eos, M, bench):
    m = RM.Model(eos, M, bench, **r2run.GRID); a0 = m.solve_a(0.0, mode="self"); zero = (m.t, np.zeros_like(m.t))
    phi02, p11 = m.scalars(a0, 0.0)
    A = lambda cfg: 4 * m.coef(cfg) / m.I; base = dict(a=a0, phi02=zero)
    kin = A(dict(base, ht=0, ae=0, tal=1, kT_prof=0.0)); full = A(dict(base, ht=1, ae=0, tal=1, kT_prof=0.0, phi02=phi02))
    return dict(tal_kin=kin, tal_b=full - kin, tal_phi11=4 * (-p11) / m.I, tal_total=full + 4 * (-p11) / m.I)

if __name__ == "__main__":
    import sigma_prime as SPm
    if "--check" in sys.argv:
        ref = [q for q in json.load(open(OUT))["rows"] if q["eos"] == "SLy" and q["M"] == 1.4 and q["bench"] == "new"][0]
        r = tal_first("SLy", 1.4, "new"); ok = abs(r["tal_total"] / ref["tal_total"] - 1) < 1e-6
        print("r2first check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    rows = json.load(open(OUT))["rows"] if os.path.exists(OUT) else []; done = {(q["eos"], q["M"], q["bench"]) for q in rows}
    for e in SPm.EOS:
        for M in (1.2, 1.4, 1.6, 2.0):
            for b in ("new", "old"):
                if (e, M, b) in done: continue
                t0 = time.time(); r = tal_first(e, M, b); r.update(eos=e, M=M, bench=b); rows.append(r)
                json.dump(dict(rows=rows), open(OUT, "w"), indent=1, default=float)
                print(time.strftime("%H:%M:%S"), e, M, b, "TAL first order: kin %.3e b %.3e phi11 %.3e total %.3e  %.0fs" % (r["tal_kin"], r["tal_b"], r["tal_phi11"], r["tal_total"], time.time() - t0), flush=True)
