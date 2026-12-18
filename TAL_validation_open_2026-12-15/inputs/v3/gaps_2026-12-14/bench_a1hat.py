#!/usr/bin/env python3
"""bench_a1hat.py - alpha1-hat rows (J1738+0333, J1909-3744) and the weak-field rows at the proposed aether benchmark,
with the same formulas as sigma_prime.py (TAL part -4k/(1+k) unchanged) and sigma, sigma' from the Ritz/FEM scheme.
Usage: python3 bench_a1hat.py [--check [--check-tol T]]  (--check recomputes and compares with bench_rows.json).
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, TOP); sys.path.insert(0, HERE)
import sigma_prime as SPm, sp_core as S, stab
from gaps_scan import BENCH_NEW, cp
L = SPm.sym()["L"]; b = BENCH_NEW; c14, c2, c1, c13 = b["c14"], b["c2"], b["c1"], 0.0
BN = cp(c14, c2, c1); a1 = -4 * c14; a2 = -(c14 / 2) * (1 - c14 / c2); ca, cw, cs, ct = c14, 2 * c1, 0.0, 3 * c2
WD = SPm.GATE["white_dwarfs"]; rows = []
for nm, mp, mc, wdk, lo, hi in (("J1738+0333", 1.46, 0.181, "WD_0.181", SPm.A1_J1738[0], SPm.A1_J1738[1]), ("J1909-3744", 1.492, 0.209, "WD_0.209", -SPm.A1_J1909, SPm.A1_J1909)):
    Kc = 1 - WD[wdk]["threeP_over_Mc2"]; Omwd = -WD[wdk]["Omega_over_Mc2"]
    s_wd = (a1 - 2 * a2 / 3) * Omwd; sp_wd = SPm.sigma_wf(BN, Omwd)[1]
    for e in SPm.EOS:
        st = S.StarEOS(SPm.make_eos(e), mp, SPm.ALPHA_Y, name=e); st.E = SPm.make_eos(e)
        kk = SPm.X_B * SPm.ns_K(e, mp) * Kc; tal = -4 * kk / (1 + kk); res = {}
        for var, kT in (("ae", 0.0), ("cpl", 1.0)):
            r = stab.fem_rich(st, L, BN, kT, 1600)
            res[var] = tal + SPm.a1hat_strong(r["sigma"], s_wd, mp, mc, a1, a2, ca, cw, cs, ct, sp1=r["sigma_prime"], sp2=sp_wd)[0]
        rows.append(dict(system=nm, eos=e, alpha1hat_TAL=tal, total_ae_sigma=res["ae"], total_cpl_sigma=res["cpl"], lo=lo, hi=hi, passes=int(all(lo <= v <= hi for v in res.values()))))
        SPm.log(nm, e, "%.4e %.4e" % (res["ae"], res["cpl"]))
eft = SPm.eft_scales(c1, c2, c13, c14); beta = SPm.beta_grav(eft["Lambda_ae"])
sp1 = (2 * c1 - c1 ** 2 + (-c1) ** 2) / (2 * c14 * (1 - c13)); c123 = c2
sp0 = c123 * (2 - c14) / (c14 * (1 - c13) * (2 + c13 + 3 * c2))
out = dict(bench=b, c4=c14 - c1, alpha1=a1, alpha2=a2, alpha1hat_rows=rows, eft=eft, beta=beta, beta_margin=SPm.BETA_MAX / beta,
           speed2_spin1=sp1, speed2_spin0=sp0, speed2_spin2=1 / (1 - c13), Gcosmo_over_G=1 / (1 + (c13 + 3 * c2) / 2), GN_over_G=1 / (1 - c14 / 2))
FN = os.path.join(HERE, "bench_rows.json")
if "--check" in sys.argv:
    import gaps_check
    sys.exit(0 if gaps_check.check(FN, out, gaps_check.tol_from_argv(1e-6), "BENCH_A1HAT") else 1)
json.dump(out, open(FN, "w"), indent=1, default=float); SPm.log("done")
