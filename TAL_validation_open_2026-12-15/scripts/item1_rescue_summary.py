#!/usr/bin/env python3
"""item1_rescue_summary.py - item 1: O(Omega^4) totals and per-pulsar verdicts for EVERY grid point of the rescue study
(admixture a/b = 10 ... 1e4, galileon rho_V = 35 ... 1e5 g/cm^3), computed with the couplings ported into o4_route2.py, run with o4_route3.py.
  O(Omega^2): aether-only floor (converged, rescue package) + TAL-induced part (rescue r2ext.py), as in the rescue study
              (24 stars: inputs/rescue/route2_ext_table.csv; 1.46 / 1.492 Msun on 6 EOS: inputs/rescue/pulsar_mass*.json*).
              Port check: own TAL-induced part 4 (B2 - B2_ae) / I against the rescue value.
  O(Omega^4): aether-only  ae4 = (4 B4_ae / I - a2_ae J3 / I) Omega^2           (results/item1_o4/*_new_aeonly.json, g3)
              TAL-induced  ti4 = (4 (B4 - B4_ae) / I - (a2 - a2_ae) J3 / I) Omega^2   (results/item1_rescue/*.json, g3)
  total(pulsar) = floor + TAL-induced(O(Omega^2)) + ae4 + ti4.
  Expansion test (as for the benchmark): |k4_TI Omega^2| <= 0.3 with k4_TI = (B4 - B4_ae)/(B2 - B2_ae) - J3/I.
Verdicts per grid point and star set: J1744-1134 alone (1.64e-8), B1937+21 alone (2.61e-8), combined (Monte Carlo limit with
unequal values, pulsar_mc_shao.py, 1.6e-9 for equal values). The single-pulsar tests come first; the combined test is a separate
statement, conditional on the combination assumptions of Shao et al. 2013 (independent pulsars, approximately equal alpha2-hat, eta uniform,
radial velocity Gaussian with 100 km/s spread, CMB frame). Each row gives O(Omega^2), the rotation correction d_rot = ae4 + ti4 and the total
in the same convention (fixed gravitational mass, the pulsar's own Omega). A grid point passes a test if every star passes it with the
aether-floor uncertainty added (|a| + unc below the limit), fails if some star exceeds it with the uncertainty subtracted, else undecided.
Usage: python3 item1_rescue_summary.py [--check]  -> results/item1_rescue/summary.json, figures/{en,hu}/fig9_item1_rescue.png
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, csv, glob, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import item1_o4_summary as SM
ROOT = os.path.join(HERE, ".."); RD = os.path.join(ROOT, "results", "item1_rescue"); INP = os.path.join(ROOT, "inputs", "rescue")
PARS = {"admix": [10.0, 100.0, 227.0, 500.0, 1000.0, 3000.0, 10000.0], "gal": [35.0, 100.0, 1000.0, 10000.0, 20000.0, 30000.0, 100000.0]}
EOS = ["SLy", "APR4", "T1", "T2", "MPA1", "H4"]
STARS24 = [(e, m) for e in EOS for m in (1.2, 1.4, 1.6, 2.0)]; STARSP = [(e, m) for e in EOS for m in (1.46, 1.492)]
O2_PASS = {"admix": [500.0, 1000.0, 3000.0, 10000.0], "gal": [35.0, 100.0, 1000.0, 10000.0, 20000.0]}   # rescue O(Omega^2) pass regions
def o2_inputs():
    out = {}
    for r in csv.DictReader(open(os.path.join(INP, "route2_ext_table.csv"))):
        if r["bench"] != "new" or r["mode"] not in PARS: continue
        out[(r["mode"], float(r["par"]), r["eos"], float(r["M"]))] = dict(ti2=float(r["tal_induced"]), floor=float(r["aether_floor"]), unc=float(r["aether_floor_unc"]))
    pm = json.load(open(os.path.join(INP, "pulsar_mass.json"))); fl = {(s["eos"], s["M"]): s for s in pm["stars"]}
    for l in open(os.path.join(INP, "pulsar_mass_rows.jsonl")):
        r = json.loads(l)
        if r["mode"] not in PARS or r.get("grid") != "default": continue
        s = fl[(r["eos"], r["M"])]
        out[(r["mode"], float(r["par"]), r["eos"], float(r["M"]))] = dict(ti2=r["total"] - s["ae_default"], floor=s["floor"], unc=s["unc"])
    return out
def ms(M): return ("%.1f" % M) if abs(round(M, 1) - M) < 1e-12 else ("%.3f" % M)
RT = "c"   # production grid of the rescue runs: coarse grid 'chk' of o4_rescue.py (tag c); g3 runs are the grid check
def load_ae(e, M, tag="aeonly"):
    fn = os.path.join(ROOT, "results", "item1_o4", "%s_%s_new_%s.json" % (e, ms(M), tag))
    return json.load(open(fn)) if os.path.exists(fn) else None
def load_run(mode, par, e, M, tag=RT):
    fn = os.path.join(RD, "%s_%g_%s_%s%s.json" % (mode, par, e, ms(M), ("_" + tag) if tag else ""))
    return json.load(open(fn)) if os.path.exists(fn) else None
def star_row(mode, par, e, M, o2):
    d, a, ag = load_run(mode, par, e, M), load_ae(e, M, "aeonly_c"), load_ae(e, M)   # ti: same grid (chk) for model and aether-only; ae4: g3
    if d is None or a is None or ag is None or (mode, par, e, M) not in o2: return None
    I = d["I"]; J3 = d["J3"]; x = o2[(mode, par, e, M)]
    ti2_own = 4 * (d["B2"] - a["B2"]) / I
    k4TI = (d["B4"] - a["B4"]) / (d["B2"] - a["B2"]) - J3 / I
    row = dict(eos=e, M=M, ti2=x["ti2"], ti2_own=ti2_own, floor=x["floor"], unc=x["unc"], alpha2hat_2=x["floor"] + x["ti2"], k4_TI=k4TI,
               B2=d["B2"], B4=d["B4"], B2_ae=a["B2"], B4_ae=a["B4"], I=I, J3=J3, rV_km=d.get("rV_km", 0.0))
    for p, om2 in SM.OM2.items():
        ae4 = (4 * ag["B4"] / ag["I"] - ag["alpha2hat_2"] * ag["J3"] / ag["I"]) * om2
        ti4 = (4 * (d["B4"] - a["B4"]) / I - (d["alpha2hat_2"] - a["alpha2hat_2"]) * J3 / I) * om2
        # same convention for both orders: fixed gravitational mass M, the pulsar's own Omega, alpha2-hat read from the same multipole fit
        row[p] = dict(O2=row["alpha2hat_2"], ae4=ae4, ti4=ti4, d_rot=ae4 + ti4, k4TI_Om2=k4TI * om2, total=row["alpha2hat_2"] + ae4 + ti4, total_noae4=row["alpha2hat_2"] + ti4, reliable=bool(abs(k4TI * om2) <= 0.3))
    aJ, aB = row["J1744-1134"]["total"], row["B1937+21"]["total"]
    row["rel_diff_JB"] = abs(aJ - aB) / max(abs(aJ), abs(aB), 1e-300)   # how far the 'same alpha2-hat' assumption of the combined limit is from this star
    return row
def point_verdict(rows):
    if not rows: return None
    v = SM.verdict_rows(rows, "")
    out = dict(n=len(rows))
    for p, key in (("J1744-1134", "J1744"), ("B1937+21", "B1937")):
        L = SM.LIM[p]; t = [(r[p]["total"], r["unc"], r[p]["reliable"]) for r in rows.values()]
        out[key + "_max_ratio"] = max(abs(a) for a, u, rl in t) / L; out[key + "_min_ratio"] = min(abs(a) for a, u, rl in t) / L
        out[key + "_n_over"] = sum(1 for a, u, rl in t if abs(a) - u > L); out[key + "_n_band"] = sum(1 for a, u, rl in t if abs(abs(a) - L) <= u)
        out[key + "_n_over_reliable"] = sum(1 for a, u, rl in t if abs(a) - u > L and rl); out[key + "_n_unreliable"] = sum(1 for a, u, rl in t if not rl)
        # no verdict on a star where the expansion fails (|k4_TI Omega^2| > 0.3); the point status uses the reliable stars only
        tr = [(a, u) for a, u, rl in t if rl]; nun = len(t) - len(tr)
        if any(abs(a) - u > L for a, u in tr): st = "fail"
        elif not tr: st = "no verdict"
        elif all(abs(a) + u <= L for a, u in tr): st = "pass" if nun == 0 else "pass on reliable stars"
        else: st = "undecided"
        out[key + "_status"] = st; out[key + "_n_reliable"] = len(tr)
        out[key + "_ae4_alone_n_over"] = sum(1 for r in rows.values() if abs(r[p]["ae4"]) > L)
        ws = max(rows, key=lambda s: abs(rows[s][p]["total"]))
        out[key + "_worst"] = dict(star=ws, O2=rows[ws][p]["O2"], d_rot=rows[ws][p]["d_rot"], total=rows[ws][p]["total"], unc=rows[ws]["unc"], reliable=rows[ws][p]["reliable"])
    cr, chi, clo = [], [], []
    for c in v["combined"]:
        r = rows[c["star"]]; L = c["limit_on_J"]
        if not (L == L and L > 0): continue
        if not (r["J1744-1134"]["reliable"] and r["B1937+21"]["reliable"]): continue   # no combined verdict where an expansion fails
        aj = abs(r["J1744-1134"]["total"]); cr.append(aj / L); chi.append((aj + r["unc"]) / L); clo.append((aj - r["unc"]) / L)
    out["comb_n"] = len(cr); out["comb_max_ratio"] = max(cr) if cr else None; out["comb_min_ratio"] = min(cr) if cr else None
    out["comb_n_over"] = sum(1 for x in clo if x > 1)
    out["comb_n_excluded"] = len(rows) - len(cr)
    # sensitivity variant: the aether-only O(Omega^4) term left out (open item: its B4 does not follow c14, see the docs)
    cn, cnhi, cnlo = [], [], []
    for s_, r in rows.items():
        if not (r["J1744-1134"]["reliable"] and r["B1937+21"]["reliable"]): continue
        aj, ab = r["J1744-1134"]["total_noae4"], r["B1937+21"]["total_noae4"]
        if aj == 0: continue
        k = ab / aj; L = SM.combined_limit_ratio(k) if abs(k) < 50 else float("nan")
        if not (L == L and L > 0): continue
        cn.append(abs(aj) / L); cnhi.append((abs(aj) + r["unc"]) / L); cnlo.append((abs(aj) - r["unc"]) / L)
    out["comb_noae4_min_ratio"] = min(cn) if cn else None; out["comb_noae4_max_ratio"] = max(cn) if cn else None
    out["comb_noae4_status"] = ("pass" if all(x <= 1 for x in cnhi) else ("fail" if any(x > 1 for x in cnlo) else "undecided")) if cn else "no verdict"
    for p_, key in (("J1744-1134", "J1744"), ("B1937+21", "B1937")):
        out[key + "_noae4_max_ratio"] = max(abs(r[p_]["total_noae4"]) for r in rows.values()) / SM.LIM[p_]
    out["max_abs_ae4_J1744"] = max(abs(r["J1744-1134"]["ae4"]) for r in rows.values()); out["max_abs_ae4_B1937"] = max(abs(r["B1937+21"]["ae4"]) for r in rows.values())
    out["comb_status"] = (("pass" if out["comb_n_excluded"] == 0 else "pass on reliable stars") if all(x <= 1 for x in chi) else ("fail" if any(x > 1 for x in clo) else "undecided")) if cr else "no verdict"
    out["O2_max_abs"] = max(abs(r["alpha2hat_2"]) for r in rows.values())
    out["O2_status_rescue_rule"] = "pass" if all(abs(r["alpha2hat_2"]) + r["unc"] < 0.7 * 1.6e-9 for r in rows.values()) else ("fail" if any(abs(r["alpha2hat_2"]) - r["unc"] > 1.3 * 1.6e-9 for r in rows.values()) else "conditional")
    out["comb_condition"] = ("conditional on the combination assumptions of Shao et al. 2013: the two pulsars independent, eta uniform in (0, 360 deg), "
                             "radial velocity Gaussian (mean 0, spread 100 km/s), CMB frame; the 'approximately the same alpha2-hat' assumption is replaced "
                             "by the predicted ratio alpha2-hat(B1937)/alpha2-hat(J1744) of the same star (pulsar_mc_shao.py)")
    out["max_rel_diff_JB"] = max(r["rel_diff_JB"] for r in rows.values())
    out["survives_single"] = bool(out["J1744_status"] == "pass" and out["B1937_status"] == "pass")
    out["survives_J1744"] = bool(out["J1744_status"] == "pass")
    out["survives_combined_conditional"] = bool(out["survives_single"] and out["comb_status"] == "pass")
    out["survives"] = out["survives_combined_conditional"]
    out["max_abs_ti4_J1744"] = max(abs(r["J1744-1134"]["ti4"]) for r in rows.values()); out["max_abs_ti4_B1937"] = max(abs(r["B1937+21"]["ti4"]) for r in rows.values())
    out["max_abs_k4TI_Om2_B1937"] = max(abs(r["B1937+21"]["k4TI_Om2"]) for r in rows.values()); out["max_abs_k4TI_Om2_J1744"] = max(abs(r["J1744-1134"]["k4TI_Om2"]) for r in rows.values())
    out["unreliable_stars_B1937"] = sorted(s for s, r in rows.items() if not r["B1937+21"]["reliable"]); out["unreliable_stars_J1744"] = sorted(s for s, r in rows.items() if not r["J1744-1134"]["reliable"])
    return out
def build():
    o2 = o2_inputs(); S = dict(note=__doc__.split("Usage")[0].strip(), limits=SM.LIM, Omega2_per_km2=SM.OM2, rescue_O2_pass=O2_PASS, points={}, missing=[])
    port = []
    for mode, pars in PARS.items():
        for par in pars:
            sets = {}
            for name, stars in (("stars24", STARS24), ("pulsar_masses", STARSP)):
                rows = {}
                for e, M in stars:
                    r = star_row(mode, par, e, M, o2)
                    if r is None: S["missing"].append("%s %g %s %s" % (mode, par, e, ms(M))); continue
                    rows["%s %s" % (e, ms(M))] = r
                    if abs(r["ti2"]) > 1e-11: port.append(dict(mode=mode, par=par, star="%s %s" % (e, ms(M)), own=r["ti2_own"], rescue=r["ti2"], rel=r["ti2_own"] / r["ti2"] - 1))
                sets[name] = dict(rows=rows, verdict=point_verdict(rows))
            allrows = dict(sets["stars24"]["rows"]); allrows.update(sets["pulsar_masses"]["rows"])
            sets["all36"] = dict(verdict=point_verdict(allrows))
            S["points"]["%s %g" % (mode, par)] = sets
    rel = np.array([p["rel"] for p in port]) if port else np.array([0.0])
    S["port_O2"] = dict(n=len(port), rel_median=float(np.median(rel)), rel_max_abs=float(np.max(np.abs(rel))),
                        worst=max(port, key=lambda p: abs(p["rel"])) if port else None, threshold_abs=1e-11)
    surv = {}
    for mode in PARS:
        surv[mode] = dict(rescue_O2_pass=O2_PASS[mode], O4_survive_stars24=[p for p in PARS[mode] if (S["points"]["%s %g" % (mode, p)]["stars24"]["verdict"] or {}).get("survives")],
                          O4_survive_single_all36=[p for p in PARS[mode] if (S["points"]["%s %g" % (mode, p)]["all36"]["verdict"] or {}).get("survives_single")],
                          O4_survive_J1744_all36=[p for p in PARS[mode] if (S["points"]["%s %g" % (mode, p)]["all36"]["verdict"] or {}).get("survives_J1744")],
                          O4_survive_combined_conditional_all36=[p for p in PARS[mode] if (S["points"]["%s %g" % (mode, p)]["all36"]["verdict"] or {}).get("survives_combined_conditional")],
                          O4_survive_pulsar_masses=[p for p in PARS[mode] if (S["points"]["%s %g" % (mode, p)]["pulsar_masses"]["verdict"] or {}).get("survives")])
    S["survival"] = surv
    # grid check: production grid chk (tag c) against g3 (SLy 1.4, APR4 1.4: all 14 models) and g4 (SLy 1.4, T2 1.6: 4 models), each
    # TAL-induced part taken with the aether-only run of the same grid
    GT = {"chk": ("c", "aeonly_c"), "g3": ("", "aeonly"), "g4": ("g4", "aeonly_g4")}
    conv = []
    for e, M in (("SLy", 1.4), ("APR4", 1.4), ("T2", 1.6)):
        for mode, pars in PARS.items():
            for par in pars:
                row = dict(star="%s %s" % (e, ms(M)), mode=mode, par=par)
                for gname, (rt, at) in GT.items():
                    d, a = load_run(mode, par, e, M, rt), load_ae(e, M, at)
                    if d is None or a is None: continue
                    I = d["I"]; J3 = d["J3"]; row["ti2_" + gname] = 4 * (d["B2"] - a["B2"]) / I
                    for p, om2 in SM.OM2.items():
                        row["ti4_%s_%s" % (p[:5], gname)] = (4 * (d["B4"] - a["B4"]) / I - (d["alpha2hat_2"] - a["alpha2hat_2"]) * J3 / I) * om2
                        row["ae4_%s_%s" % (p[:5], gname)] = (4 * a["B4"] / a["I"] - a["alpha2hat_2"] * a["J3"] / a["I"]) * om2
                if "ti2_chk" in row and len([k for k in row if k.startswith("ti2_")]) > 1: conv.append(row)
    def gstat(g):
        out = {}
        for p in ("J1744", "B1937"):
            dd = [abs(r["ti4_%s_chk" % p] - r["ti4_%s_%s" % (p, g)]) for r in conv if "ti4_%s_%s" % (p, g) in r]
            rr = [abs(r["ti4_%s_chk" % p] / r["ti4_%s_%s" % (p, g)] - 1) for r in conv if "ti4_%s_%s" % (p, g) in r and abs(r["ti4_%s_%s" % (p, g)]) > 1e-13]
            out[p] = dict(n=len(dd), max_abs_diff=max(dd) if dd else None, max_rel=max(rr) if rr else None, max_abs_diff_over_limit=(max(dd) / SM.LIM[p.replace("J1744", "J1744-1134").replace("B1937", "B1937+21")]) if dd else None)
        d2 = [abs(r["ti2_chk"] / r["ti2_" + g] - 1) for r in conv if ("ti2_" + g) in r and abs(r["ti2_" + g]) > 1e-11]
        out["ti2_max_rel"] = max(d2) if d2 else None
        return out
    S["grid_check"] = dict(rows=conv, chk_vs_g3=gstat("g3"), chk_vs_g4=gstat("g4"))
    S["grid_g3_g4"] = conv
    tl = load_run("gal", 1e30, "SLy", 1.4, ""); tr = json.load(open(os.path.join(ROOT, "results", "item1_o4", "SLy_1.4_new_g3.json")))
    ac = os.path.join(RD, "admix_1e-12_SLy_1.4_check.json"); cr = json.load(open(os.path.join(ROOT, "results", "item1_o4", "check_ref.json")))
    if os.path.exists(ac):
        d = json.load(open(ac)); S["admix_limit_check"] = dict(dB2_rel=d["B2"] / cr["B2"] - 1, dk4_rel=d["k4"] / cr["k4"] - 1, grid="chk (o4_rescue.py --check)")
    if not tl:
        gc_ = os.path.join(RD, "gal_1e+30_SLy_1.4_check.json")
        if os.path.exists(gc_):
            d = json.load(open(gc_)); S["tal_limit_chk"] = dict(dB2_rel=d["B2"] / cr["B2"] - 1, dk4_rel=d["k4"] / cr["k4"] - 1, grid="chk (o4_rescue.py --check)")
    if tl: S["tal_limit_g3"] = dict(dB2_rel=tl["B2"] / tr["B2"] - 1, dk4_rel=tl["k4"] / tr["k4"] - 1, B2=tl["B2"], B2_tal=tr["B2"], k4=tl["k4"], k4_tal=tr["k4"])
    return S
def figure(S):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    T = dict(en=dict(t=("admixture metric", "cubic galileon"), x=("a/b", r"$\rho_V$ [g/cm$^3$]"), y="worst |alpha2-hat| / limit (24 stars)",
                     J="J1744-1134 alone, O(Omega^4)", B="B1937+21 alone, O(Omega^4)", C="combined (conditional: Shao et al. 2013 assumptions), O(Omega^4)", O="O(Omega^2) (rescue study) / 1.6e-9"),
             hu=dict(t=("admixtúra-metrika", "köbös galileon"), x=("a/b", r"$\rho_V$ [g/cm$^3$]"), y="legrosszabb |alpha2-kalap| / korlát (24 csillag)",
                     J="csak J1744-1134, O(Omega^4)", B="csak B1937+21, O(Omega^4)", C="kombinált (feltételes: Shao és mtsai 2013 feltevései), O(Omega^4)", O="O(Omega^2) (mentési vizsgálat) / 1,6e-9"))
    for lang, t in T.items():
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
        for i, mode in enumerate(PARS):
            ps = PARS[mode]; V = [S["points"]["%s %g" % (mode, p)]["stars24"]["verdict"] for p in ps]
            ok = [j for j, v in enumerate(V) if v]
            xs = [ps[j] for j in ok]
            ax[i].plot(xs, [V[j]["J1744_max_ratio"] for j in ok], "o-", color="tab:red", label=t["J"])
            ax[i].plot(xs, [V[j]["B1937_max_ratio"] for j in ok], "s-", color="tab:blue", label=t["B"])
            ax[i].plot(xs, [V[j]["comb_max_ratio"] for j in ok], "^-", color="tab:purple", label=t["C"])
            ax[i].plot(xs, [V[j]["O2_max_abs"] / 1.6e-9 for j in ok], "d--", color="0.4", label=t["O"])
            ax[i].axhline(1.0, color="k", lw=0.8); ax[i].set_xscale("log"); ax[i].set_yscale("log")
            ax[i].set_title(t["t"][i]); ax[i].set_xlabel(t["x"][i]); ax[i].set_ylabel(t["y"]); ax[i].grid(alpha=0.3, which="both")
        ax[0].legend(fontsize=7.5, loc="best"); fig.tight_layout()
        os.makedirs(os.path.join(ROOT, "figures", lang), exist_ok=True)
        fig.savefig(os.path.join(ROOT, "figures", lang, "fig9_item1_rescue.png"), dpi=150); plt.close(fig)
if __name__ == "__main__":
    S = build(); fn = os.path.join(RD, "summary.json")
    if "--check" in sys.argv:
        ref = json.load(open(fn)); ok = not S["missing"]
        for k, pt in S["points"].items():
            for sn in ("stars24", "pulsar_masses"):
                for s, r in pt[sn]["rows"].items():
                    for p in SM.OM2:
                        x, y = r[p]["total"], ref["points"][k][sn]["rows"][s][p]["total"]; ok &= abs(x - y) <= 1e-9 * max(abs(y), 1e-15)
        ok &= S["port_O2"]["rel_max_abs"] < 0.02
        print("item1_rescue_summary check:", "PASS" if ok else "FAIL", "(port O(Omega^2) max rel. dev. %.2e over %d points)" % (S["port_O2"]["rel_max_abs"], S["port_O2"]["n"])); sys.exit(0 if ok else 1)
    json.dump(SM._clean(S), open(fn, "w"), indent=1); figure(S)
    print("missing", len(S["missing"]), "port n %d median %.2e max %.2e" % (S["port_O2"]["n"], S["port_O2"]["rel_median"], S["port_O2"]["rel_max_abs"]))
    for k, pt in S["points"].items():
        for sn in ("stars24", "pulsar_masses"):
            v = pt[sn]["verdict"]
            if not v: continue
            print("%-14s %-13s n%2d O2 %.2e (%s) | J %5.2f..%6.2f %s nover %d | B %5.2f..%6.2f %s nover %d unrel %d | comb %s..%s %s | surv %s" % (k, sn, v["n"], v["O2_max_abs"], v["O2_status_rescue_rule"],
                  v["J1744_min_ratio"], v["J1744_max_ratio"], v["J1744_status"], v["J1744_n_over"], v["B1937_min_ratio"], v["B1937_max_ratio"], v["B1937_status"], v["B1937_n_over"], v["B1937_n_unreliable"],
                  "%.1f" % v["comb_min_ratio"] if v["comb_min_ratio"] is not None else "-", "%.1f" % v["comb_max_ratio"] if v["comb_max_ratio"] is not None else "-", v["comb_status"], v["survives"]))
    print(json.dumps(S["survival"]))
