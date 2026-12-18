#!/usr/bin/env python3
"""item4_weakfield_summary.py - item 4: why the strong-field / weak-field sensitivity ratio s / s_wf of the low-mass neutron-star
sequence tends to 1.0135 (Yagi couplings), ~1.07 (generic) and ~0.96 (TAL benchmark) instead of 1.
Inputs: results/item4/weakfield_polytrope.json (Gamma = 2 polytrope, item4_weakfield.py) and the APR4 low-mass sequences.
Result: on the polytrope the ratio tends to 1 for all three coupling sets (so the weak-field formula s_wf = (alpha1 - 2 alpha2/3) Omega/M,
the PPN conventions and the c14 combination are consistent with the code); the neutron-star offset is the size of the true expansion
parameter, the binding energy |Omega|/M, which stays >= 0.0134 along the neutron-star sequence (minimum-mass stars have a dense core
inside a very extended crust: |Omega|/(M C) = 3.1 at M = 0.11 Msun) although C -> 0.004.  At equal |Omega|/M the neutron-star and
polytrope ratios agree.  Linear fits ratio - 1 = k |Omega|/M on the polytrope give k per coupling set.
The small residual intercept of the polytrope fit (0.996-0.9995 at r_out = 200 R) is the finite outer radius of the field solve:
at C = 0.0019 the ratio moves from 0.99786 (r_out = 200 R) to 1.00096 (r_out = 800 R) (weakfield_rout.json); low-C points
(lpc -9..-7.5) are in weakfield_polytrope_low.json when present.
Usage: python3 item4_weakfield_summary.py [--check]  -> results/item4/weakfield_summary.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R4 = os.path.join(HERE, "..", "results", "item4")
SETS = (("yagi_fig3", "APR4_yagi_fig3_low.json"), ("generic", "APR4_generic_low.json"), ("tal_new", "APR4_TALnewbench_aether.json"))
def build():
    P = json.load(open(os.path.join(R4, "weakfield_polytrope.json"))); out = {}
    for key, fn in SETS:
        rows = json.load(open(os.path.join(R4, fn)))
        if isinstance(rows, dict): rows = rows.get("rows") or list(rows.values())[0]
        po = np.array([abs(x["Omega_over_M"]) for x in P[key]]); pr = np.array([x["ratio"] for x in P[key]]); pc = np.array([x["C"] for x in P[key]])
        cf = np.polyfit(po[:3], pr[:3], 2); k_lin = float(cf[1]); icpt = float(cf[2])
        ns = []
        for x in rows[:5]:
            o = abs(x["Omega_over_M"])
            ns.append(dict(M=x["M"], C=x["C"], Omega_over_M=o, ratio_ns=x["ratio"], ratio_poly_same_C=float(np.interp(x["C"], pc, pr)) if x["C"] >= pc[0] else None,
                           ratio_poly_same_Omega=float(np.interp(o, po, pr)), diff_same_Omega=float(x["ratio"] - np.interp(o, po, pr))))
        out[key] = dict(poly_C=pc.tolist(), poly_ratio=pr.tolist(), poly_absOmega_over_M=po.tolist(), poly_intercept_at_Omega0=icpt, slope_k=k_lin, ns_low_mass=ns)
    fr = os.path.join(R4, "weakfield_rout.json")
    if os.path.exists(fr): out["rout_test"] = json.load(open(fr))
    fl = os.path.join(R4, "weakfield_polytrope_low.json")
    if os.path.exists(fl):
        L = json.load(open(fl)); out["low_C"] = {k: [dict(C=x["C"], ratio=x["ratio"], Omega_over_M=x["Omega_over_M"]) for x in v] for k, v in L.items()}
    return out
if __name__ == "__main__":
    out = build(); fn = os.path.join(R4, "weakfield_summary.json")
    if "--check" in sys.argv:
        ref = json.load(open(fn)); keys = [k for k, _ in SETS]
        ok = all(abs(out[k]["poly_intercept_at_Omega0"] - ref[k]["poly_intercept_at_Omega0"]) < 1e-12 for k in keys)
        ok &= all(abs(out[k]["poly_intercept_at_Omega0"] - 1) < 5e-3 for k in keys)
        if "rout_test" in out: ok &= abs(out["rout_test"]["rows"][-1]["ratio"] - 1) < 2e-3
        print("item4_weakfield_summary check:", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    json.dump(out, open(fn, "w"), indent=1)
    for k, v in [(k, out[k]) for k, _ in SETS]: print(k, "poly intercept %.5f slope %.3f" % (v["poly_intercept_at_Omega0"], v["slope_k"]), [(round(n["ratio_ns"], 5), round(n["ratio_poly_same_Omega"], 5)) for n in v["ns_low_mass"][:3]])
