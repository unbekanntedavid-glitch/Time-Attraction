#!/usr/bin/env python3
"""summarize.py - thresholds, windows and verdict table from results/*.json -> results/summary.json (no new physics runs,
except cheap profile evaluations for the J1738+0333 dipole check of the saturated coupling).
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys, csv
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import rescue_core as RC
OUT = os.path.join(HERE, "results"); J = lambda n: json.load(open(os.path.join(OUT, n + ".json")))
B = RC.BOUND
def worst(rows, key, v):
    rr = [r for r in rows if r[key] == v]; return max(abs(r["a2_cpl"]) for r in rr), len(rr)
def crossing(xs, ws, logx=True):
    """parameter value where worst |a2| crosses the bound, log-linear interpolation between grid points (None if no crossing)."""
    for i in range(len(xs) - 1):
        if (ws[i] - B) * (ws[i + 1] - B) < 0:
            x0, x1 = (math.log(xs[i]), math.log(xs[i + 1])) if logx else (xs[i], xs[i + 1])
            y0, y1 = math.log(ws[i]), math.log(ws[i + 1]); xc = x0 + (math.log(B) - y0) * (x1 - x0) / (y1 - y0)
            return math.exp(xc) if logx else xc
    return None
def main():
    S = {}
    base = J("base"); S["route1"] = dict(a2_ae=[min(r["a2_ae"] for r in base), max(r["a2_ae"] for r in base)],
        a2_cpl=[min(r["a2_cpl"] for r in base), max(r["a2_cpl"] for r in base)],
        factor_spin=[min(r["a2_cpl"] for r in base) / B, max(r["a2_cpl"] for r in base) / B],
        factor_orbital=max(r["a2_cpl"] for r in base) / RC.BOUND_ORB)
    m1 = J("m1"); S["m1"] = dict(ratio=m1["ratio_dE_over_mU_1mgamma"], one_minus_gamma=m1["one_minus_gamma"], d_a2_over_x=m1["d_alpha2hat_over_x_range"])
    y = J("yukawa"); S["yukawa"] = dict(lambda_needed_max_m=y["lambda_needed_max_m"], lambda_min_m=y["lambda_min_m"], ratio=y["lambda_min_m"] / y["lambda_needed_max_m"],
        max_rel_change_at_lambda_min=max(abs(r["rel_change_at_lambda_min"]) for r in y["rows"]), max_R_over_lambda_sq=max(r["R_over_lambda_min_sq"] for r in y["rows"]))
    sun = J("sun")
    # admixture: worst |a2| is close to linear in kT = 1/(2 a/b + 1)
    ad = J("admix")["rows"]; abv = sorted(set(r["a_over_b"] for r in ad)); wa = [worst(ad, "a_over_b", v)[0] for v in abv]
    kts = [1 / (2 * v + 1) for v in abv]; kc = crossing(kts[::-1], wa[::-1]); abc = (1 / kc - 1) / 2 if kc else None
    alpha0sq = [RC.X_B * (v + 1) / (2 * v + 1) for v in abv]
    gate = json.load(open(os.path.join(RC.TOP, "inputs", "micro", "offshell_gate_numbers.json")))
    capC = gate["pulsar_caps"]["C|r2"]["zeta"]; sepC = gate["sep_J0337_bench"]["C"]; capF1a = gate["pulsar_caps"]["F1a|r2"]["alphaY"]
    S["admix"] = dict(grid=abv, worst=wa, a_over_b_min=abc, alpha0sq_eff=alpha0sq, J1738_cap_alpha0sq_conformal=capC,
        J1738_margin=[capC / q for q in alpha0sq[1:]], J0337_Delta_scaled=[sepC["min"] * 0.5, sepC["max"] * 0.5], J0337_bound=2.3e-6,
        note="dipole and SEP rows scaled from the conformal row C of the off-shell gate package (alpha0^2 = x) by alpha0^2_eff/x ~ 1/2; not recomputed")
    g = J("galileon")["rows"]; gv = sorted(set(r["rhoV"] for r in g)); wg = [worst(g, "rhoV", v)[0] for v in gv]
    S["galileon"] = dict(grid=gv, worst=wg, rhoV_max=crossing(gv, wg), sun=sun["galileon_sun"], rhoV_min_1pc_surface=1.41 / 0.04,
        rV_range_km=[[min(r["r_V_km"] for r in g if r["rhoV"] == v), max(r["r_V_km"] for r in g if r["rhoV"] == v)] for v in gv],
        J1738_dipole="far-field scalar charges equal to the linear ones (conserved flux) -> same as pure TAL: alphaY cap %.4g vs bench %.4g (margin %.2f)" % (capF1a, RC.ALPHA_Y, capF1a / RC.ALPHA_Y))
    # Lambda of the canonically normalised cubic term: Lambda^3 = M_pl sqrt(8 pi/alphaY)/|k|, k in eV^-2
    KM_EV = 1e3 / 1.973269804e-7; MPL = 2.435e27
    S["galileon"]["Lambda_eV"] = {str(v): (MPL * math.sqrt(8 * math.pi / RC.ALPHA_Y) / (abs(3 / (8 * RC.ALPHA_Y * v * RC.GCC_TO_KM2)) * KM_EV ** 2)) ** (1 / 3) for v in gv}
    st = J("saturation")["rows"]; sv = sorted(set(r["s"] for r in st)); ws = [worst(st, "s", v)[0] for v in sv]
    S["saturation"] = dict(grid=sv, worst=ws, s_max=crossing(sv, ws), sun=sun["saturation_sun"], phi_sun_c=sun["phi_sun_c"])
    th = J("thin")["rows"]; fv = sorted(set(r["f"] for r in th)); wt = [worst(th, "f", v)[0] for v in fv]
    fmax = crossing(fv, wt); Cmin = min(r["C"] for r in base)
    U_WD = 2.12e-6 * 0.181 / 0.037   # J1738+0333 companion, M = 0.181 Msun, R = 0.037 Rsun (Antoniadis et al. 2012, arXiv:1204.3948)
    K14 = [float(r["K_fluid"]) for r in csv.DictReader(open(os.path.join(RC.TOP, "inputs", "micro", "ns_charges.csv"))) if abs(float(r["M"]) - 1.46) < 1e-6]
    oneK = 1 - max(K14); marg = capF1a / RC.ALPHA_Y
    S["thin"] = dict(grid=fv, worst=wt, f_max=fmax, Phi_th_max_alpha2=fmax * Cmin if fmax else None, Phi_sun=2.12e-6, U_WD_J1738=U_WD,
        Phi_th_max_dipole=U_WD * oneK * math.sqrt(marg), note="J1738 dipole: NS screened, WD charge f_WD = Phi_th/U_WD; pure-TAL charge difference 1-K = %.3f; margin %.2f" % (oneK, marg))
    q = J("quad")["rows"]; S["quad"] = dict(worst_at_phistar_1p4e7=worst(q, "s", 1.4e-7)[0], factor=worst(q, "s", 1.4e-7)[0] / B, beta=sun["quad_beta"])
    try:
        c = J("cancel")["rows"]; wc = {}
        for r in c:
            k = (r["c14"], r["c2"]); wc[k] = max(wc.get(k, 0), abs(r["a2_cpl"]))
        kbest = min(wc, key=wc.get); S["cancel"] = dict(min_worst=wc[kbest], at=kbest, n_points=len(wc), any_pass=any(v < B for v in wc.values()),
            unstable_points=sum(1 for r in c if r["morse"] > 0))
    except FileNotFoundError:
        S["cancel"] = None
    try:
        bc = J("bcoup")["rows"]; a0 = np.array([r["a2_b0"] for r in bc]); d = np.array([r["da2_db"] for r in bc])
        bs = np.linspace(min(r["b_cancel"] for r in bc), max(r["b_cancel"] for r in bc), 20001); wv = np.max(np.abs(a0[None, :] + bs[:, None] * d[None, :]), axis=1)
        i = int(np.argmin(wv)); S["bcoup"] = dict(b_cancel_range=[min(r["b_cancel"] for r in bc), max(r["b_cancel"] for r in bc)], best_b=float(bs[i]), worst_at_best_b=float(wv[i]),
            factor=float(wv[i] / B))
    except FileNotFoundError:
        S["bcoup"] = None
    json.dump(S, open(os.path.join(OUT, "summary.json"), "w"), indent=1, default=float); print(json.dumps(S, indent=1, default=float)[:6000])
if __name__ == "__main__":
    main()
