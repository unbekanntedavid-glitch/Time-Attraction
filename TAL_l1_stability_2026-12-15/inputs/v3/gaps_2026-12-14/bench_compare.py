#!/usr/bin/env python3
"""bench_compare.py - side-by-side test rows at the old aether benchmark (micro-action package) and the proposed aether benchmark
(c1 = 5e-6, c2 = 4e-6, c3 = -5e-6, c4 = -4.9995e-6). Weak-field rows from the exact Foster & Jacobson 2006 expressions
(micro_action.aether_obs, read-only import), the dc2-window rows recomputed with micro_action.c2_for_alpha2, strong-field rows
from this package (sigma_prime_results.json for the old point, bench_results.json / bench_rows.json for the new point),
dipole stability from stab.py, Route 2 rows from Foutch 2026 (aether part) and route2_tal_results.json (TAL kinematic term).
Usage: python3 bench_compare.py [--check [--check-tol 1e-6]]   -> bench_compare.json, bench_compare.csv
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, csv, json, math, os, sys
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, HERE)
MICRO = os.path.join(os.path.dirname(TOP), "tal_micro_action_2026-12-14")
if not os.path.isdir(MICRO):
    MICRO = os.path.join(TOP, "inputs", "micro")

def micro_funcs():
    """exact Foster & Jacobson expressions; copied verbatim from micro_action.py (aether_obs, c2_for_alpha2) so the package is self-contained."""
    def aether_obs(c1, c13, c14, c2):
        c3 = c13 - c1; c4 = c14 - c1; c123 = c13 + c2
        den = 2 * c1 - c1 ** 2 + c3 ** 2
        a1 = -8 * (c3 ** 2 + c1 * c4) / den
        a2 = (2 * c13 - c14) ** 2 / (c123 * (2 - c14)) - (12 * c3 * c13 + 2 * c1 * c14 * (1 - 2 * c14) + (c1 ** 2 - c3 ** 2) * (4 - 6 * c13 + 7 * c14)) / ((2 - c14) * den)
        s2 = 1 / (1 - c13); s1 = (c1 - c1 ** 2 / 2 + c3 ** 2 / 2) / (c14 * (1 - c13)); s0 = c123 * (2 - c14) / (c14 * (1 - c13) * (2 + c13 + 3 * c2))
        e1 = den / (1 - c13); e0 = c14 * (2 - c14)
        GN = 1 / (1 - c14 / 2); Gc = 1 / (1 + (c13 + 3 * c2) / 2)
        return dict(c1=c1, c2=c2, c3=c3, c4=c4, c13=c13, c14=c14, c123=c123, alpha1=a1, alpha2=a2, speed2_spin2=s2, speed2_spin1=s1, speed2_spin0=s0,
                    energy_spin1=e1, energy_spin0=e0, GN_over_G=GN, Gcosmo_over_G=Gc, Gcosmo_over_GN=Gc / GN)
    def c2_for_alpha2(c14, A):
        return c14 / ((1 - 2 * c14) - A * (2 - c14) / c14)
    return aether_obs, c2_for_alpha2

def build():
    import sigma_prime as SPm, sp_core as S, stab
    aether_obs, c2_for_alpha2 = micro_funcs()
    MN = SPm.MN; AE = MN["aether"]; R = MN.get("results", MN)
    P = dict(old=dict(c1=Fr(5, 10 ** 6), c13=Fr(5, 10 ** 16), c14=Fr(4, 10 ** 6)), new=dict(c1=Fr(5, 10 ** 6), c13=Fr(0), c14=Fr(5, 10 ** 10)))
    P["old"]["c2"] = P["old"]["c14"] / (1 - 2 * P["old"]["c14"]) + Fr(1, 10 ** 9); P["new"]["c2"] = Fr(4, 10 ** 6)
    res = json.load(open(os.path.join(TOP, "sigma_prime_results.json")))
    BR = json.load(open(os.path.join(HERE, "bench_results.json"))); BW = json.load(open(os.path.join(HERE, "bench_rows.json")))
    R2 = json.load(open(os.path.join(HERE, "route2_tal_results.json")))
    STB = json.load(open(os.path.join(HERE, "stab_results.json")))
    crit_sly2 = [q["c2_crit"] for q in STB["crit"] if q["c14"] == 1e-9 and q["c1"] == 5e-6 and q["eos"] == "SLy" and q["M"] == 2.0][0]
    a1_tal_weak = MN["aether"]["alpha1_weak_total"] - MN["aether"]["alpha1"]
    # Oost 2018 alpha2 bound used for dc2_max_alpha2_oost in the micro package, recovered from its stored window
    c14o = P["old"]["c14"]; c20 = c14o / (1 - 2 * c14o)
    def A_from_window(dc2):
        c2 = c20 + Fr(str(dc2)); return float(c14o * ((1 - 2 * c14o) - c14o / c2) / (2 - c14o))
    A_oost = A_from_window(AE["dc2_max_alpha2_oost"]); A_weak = A_from_window(AE["dc2_max_alpha2_weak"]); A_hat = A_from_window(AE["dc2_max_alpha2hat"])
    out = {}
    L = SPm.sym()["L"]
    stars = [S.StarEOS(SPm.make_eos(e), m, SPm.ALPHA_Y, name=e) for e, m in (("H4", 1.2), ("SLy", 1.2), ("SLy", 1.4), ("SLy", 1.6), ("SLy", 2.0))]
    for k, p in P.items():
        ob = {q: float(v) for q, v in aether_obs(p["c1"], p["c13"], p["c14"], p["c2"]).items()}
        c20k = p["c14"] / (1 - 2 * p["c14"])
        def win(A):
            c2m = c2_for_alpha2(p["c14"], Fr(str(A)))
            return float(c2m - c20k) if c2m > 0 else float("inf")
        cpl = dict(c1=ob["c1"], c2=ob["c2"], c3=ob["c3"], c4=ob["c4"])
        kts = [stab.kT_crit(st, L, cpl, 800)[0] for st in stars]
        row = dict(ob)
        row.update(c2_spin0_luminal=float(c20k), dc2=float(p["c2"] - c20k), dc2_max_alpha2hat=win(A_hat), dc2_max_alpha2_oost=win(A_oost), dc2_max_alpha2_weak=win(A_weak),
                   alpha2_max_any_c2=float(p["c14"] * (1 - 2 * p["c14"]) / (2 - p["c14"])), alpha1_weak_total=a1_tal_weak + ob["alpha1"],
                   kTstar_min_5stars=min(kts), c123_over_crit_SLy2=ob["c123"] / crit_sly2)
        row["dc2_rel_window_alpha2hat"] = row["dc2_max_alpha2hat"] / float(c20k)
        eft = SPm.eft_scales(ob["c1"], ob["c2"], ob["c13"], ob["c14"]); row.update(Lambda_ae_GeV=eft["Lambda_ae"], beta=SPm.beta_grav(eft["Lambda_ae"]))
        row["beta_margin"] = SPm.BETA_MAX / row["beta"]
        eta = ob["c14"] / (1 - ob["c13"]); row["route2_aether_alpha2hat_max"] = eta * 0.209; row["route2_aether_over_bound"] = eta * 0.209 / 1.6e-9
        r2 = [r for r in R2["rows"] if r["bench"] == k]
        row["route2_TAL_kin_range"] = [min(r["alpha2hat"] for r in r2), max(r["alpha2hat"] for r in r2)]
        if k == "old":
            a2 = res["alpha2hat_rows"]; row["route1_ae_range"] = [min(x["alpha2hat"] for x in a2 if x["variant"] == "ae"), max(x["alpha2hat"] for x in a2 if x["variant"] == "ae")]
            row["route1_cpl_range"] = [min(x["alpha2hat"] for x in a2 if x["variant"] == "cpl"), max(x["alpha2hat"] for x in a2 if x["variant"] == "cpl")]
            row["orbital_max_factor"] = res["alpha2hat"]["max_factor_over_orbital_bound"]
            a1 = res["alpha1hat_rows"]
        else:
            row["route1_ae_range"] = [min(r["a2hat_ae"] for r in BR["rows"]), max(r["a2hat_ae"] for r in BR["rows"])]
            row["route1_cpl_range"] = [min(r["a2hat_cpl"] for r in BR["rows"]), max(r["a2hat_cpl"] for r in BR["rows"])]
            row["orbital_max_factor"] = max(abs(r["a2hat_cpl"]) for r in BR["rows"]) / 1.8e-4
            a1 = BW["alpha1hat_rows"]
        for sysn in ("J1738+0333", "J1909-3744"):
            sel = [x for x in a1 if x["system"] == sysn]
            row["alpha1hat_%s_range" % sysn[:5]] = [min(min(x["total_ae_sigma"], x["total_cpl_sigma"]) for x in sel), max(max(x["total_ae_sigma"], x["total_cpl_sigma"]) for x in sel)]
            row["alpha1hat_%s_pass" % sysn[:5]] = int(all(x["passes"] for x in sel))
        out[k] = row
    out["bounds"] = dict(alpha2hat_spin=1.6e-9, alpha2_weak_A_from_micro=A_weak, alpha2_oost_A_from_micro=A_oost, alpha2hat_A_from_micro=A_hat, orbital=1.8e-4,
                         c14_oost=2.5e-5, c13=1e-15, c_tilt_min=3.54412736871e-06, c123_crit_SLy2=crit_sly2, beta_max=SPm.BETA_MAX)
    return json.loads(json.dumps(out, default=lambda o: float(o)))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--check", action="store_true"); ap.add_argument("--check-tol", type=float, default=1e-6)
    ap.add_argument("--unit-test", action="store_true")
    a = ap.parse_args(); R = build(); fn = os.path.join(HERE, "bench_compare.json")
    if a.unit_test:
        import sigma_prime as SPm
        AE = SPm.MN["aether"]; n = 0
        for k in ("dc2_max_alpha2hat", "dc2_max_alpha2_oost", "dc2_max_alpha2_weak"):     # recomputation reproduces the micro package
            assert abs(R["old"][k] / AE[k] - 1) < 1e-6, (k, R["old"][k], AE[k]); n += 1
        for k in ("alpha1", "alpha2", "alpha1_weak_total"):
            assert abs(R["old"][k] / AE[k] - 1) < 1e-6, (k, R["old"][k], AE[k]); n += 1
        c14 = R["new"]["c14"]
        assert abs(R["new"]["alpha2_max_any_c2"] - c14 * (1 - 2 * c14) / (2 - c14)) < 1e-20 and abs(R["new"]["alpha2"]) <= R["new"]["alpha2_max_any_c2"]; n += 1
        assert R["new"]["dc2_max_alpha2hat"] == float("inf"); n += 1
        assert min(R["new"]["speed2_spin0"], R["new"]["speed2_spin1"], R["new"]["speed2_spin2"]) >= 1 and R["new"]["energy_spin0"] > 0; n += 1
        print("bench_compare unit tests passed (%d assertions)" % n); sys.exit(0)
    if a.check:
        import gaps_check
        sys.exit(0 if gaps_check.check(fn, R, a.check_tol, "BENCH_COMPARE") else 1)
    json.dump(R, open(fn, "w"), indent=1, sort_keys=True)
    with open(os.path.join(HERE, "bench_compare.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh); w.writerow(["row", "old_benchmark", "new_benchmark"])
        for kk in sorted(R["old"]):
            w.writerow([kk, json.dumps(R["old"][kk]), json.dumps(R["new"][kk])])
    for kk in sorted(R["old"]):
        print("%-34s %-40s %s" % (kk, R["old"][kk], R["new"][kk]))
