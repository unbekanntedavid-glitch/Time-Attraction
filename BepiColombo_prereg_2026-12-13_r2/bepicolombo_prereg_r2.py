#!/usr/bin/env python3
# TAL H-noV: pre-registered BepiColombo MORE PPN gamma prediction, revision r2 (2026-12-13, UTC).
# (c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International.
# r2 replaces the r1 conditional Brans-Dicke placeholder (PSR J0337+1715, omega_BD > 140000) with the
# TAL-derived joint 6-pulsar strong-field bounds of Step A (inputs/tal_pulsar_numbers.json, unchanged copy).
# Deterministic: no random numbers, no clock, no network. Needs python3, matplotlib (numpy via matplotlib).
# Run:    python3 bepicolombo_prereg_r2.py            (writes bepicolombo_prereg_r2_numbers.json + fig_bepicolombo_prereg_r2.png here)
# Check:  python3 bepicolombo_prereg_r2.py --check    (regenerates into a temp folder, compares byte by byte)
import csv, hashlib, json, math, os, sys, tempfile, filecmp

HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.path.join(HERE, "inputs")
PI = math.pi
C = 299792458.0            # m s^-1   (CODATA 2018, as in r1 / r2 / Step A)
G = 6.67430e-11            # m^3 kg^-1 s^-2
AU = 149597870700.0        # m
CASSINI_B2S = 2.5e-5       # r1 / r2 rule: one-sided 2-sigma edge on 1 - gamma from Cassini (Bertotti+2003)

def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

# ---------------- inputs (every Step A number is read, none is typed) ----------------
A = json.load(open(os.path.join(IN, "tal_pulsar_numbers.json"), encoding="utf-8"))
def need(d, *path):
    for k in path:
        if not isinstance(d, dict) or k not in d: sys.exit("missing key in Step A JSON: " + " > ".join(map(str, path)))
        d = d[k]
    return d

# exact TAL H-noV -> Damour-Esposito-Farese map (Step A, sympy-checked)
for k in ("check_alphaY_from_zeta", "check_omega", "check_one_minus_gamma", "check_zeta_omega", "kinetic_match"):
    if need(A, "sympy", k) is not True: sys.exit("Step A symbolic check failed: " + k)

def zeta_of_aY(aY): return aY / (4 * PI + aY)
def aY_of_zeta(z):  return 4 * PI * z / (1 - z)
def b_of_aY(aY):    return 2 * zeta_of_aY(aY)                 # 1 - gamma = 2 zeta
def aY_of_b(b):     return aY_of_zeta(b / 2)
def omega_of_zeta(z): return 1 / (2 * z) - 2
def alpha0_of_aY(aY): return -math.sqrt(aY / (4 * PI))
def lam_of(aY, rho): return C / math.sqrt(aY * G * rho)

BETA0 = 0.0
def cap_block(key):
    h = need(A, "joint_EOS_robust", key)
    z = h["zeta"]
    aY = aY_of_zeta(z); b = 2 * z
    # internal consistency of the Step A values with the exact map
    assert abs(aY / h["alphaY"] - 1) < 1e-9 and abs(b / h["one_minus_gamma"] - 1) < 1e-9, key
    assert abs(omega_of_zeta(z) / h["omegaBD"] - 1) < 1e-9, key
    return {"key": key, "eos": h["eos"], "zeta": z, "alpha0_sq": z / (1 - z), "alphaY": h["alphaY"],
            "one_minus_gamma": h["one_minus_gamma"], "omegaBD_min": h["omegaBD"]}

CAPS = {
    "std_R271_all": cap_block("std_R271_all"),     # standard, Delta chi^2 = 2.71, all 6 EOS (weakest: H4)  -> primary r2 cap
    "std_R271_noH4": cap_block("std_R271_noH4"),   # same, H4 excluded (T2)
    "std_R384_all": cap_block("std_R384_all"),
    "std_R384_noH4": cap_block("std_R384_noH4"),
    "cons_C384_all": cap_block("cons_C384_all"),   # conservative: no credit for favourable sign, masses -1 sigma, max WD s
    "cons_C384_noH4": cap_block("cons_C384_noH4"),
}
# EOS span of the standard Delta chi^2 = 2.71 joint cap
eos_std = {}
for e in ("SLy", "APR4", "T1", "T2", "MPA1", "H4"):
    eos_std[e] = need(A, "joint_by_eos", "std|" + e, "conv_R271", "one_minus_gamma")
span_lo_eos = min(eos_std, key=eos_std.get); span_hi_eos = max(eos_std, key=eos_std.get)

# ---------------- cross-check against the Step A CSV (joint rows) ----------------
csv_rows = [r for r in csv.DictReader(open(os.path.join(IN, "pulsar_bounds_summary.csv"), encoding="utf-8")) if r["system"] == "JOINT(6)"]
csv_dev = 0.0; n_csv = 0
for r in csv_rows:
    j = need(A, "joint_by_eos", r["variant"] + "|" + r["eos"])
    for col in ("zeta_hat", "sigma_zeta", "zeta_R271", "zeta_R384", "zeta_C384"):
        csv_dev = max(csv_dev, abs(float(r[col]) / j[col] - 1)); n_csv += 1
assert len(csv_rows) == 12 and csv_dev < 1e-8, (len(csv_rows), csv_dev)

# ---------------- Cassini (unconditional) and r1 placeholder ----------------
aY_cass = aY_of_b(CASSINI_B2S)
assert abs(aY_cass / 1.5708159619944213e-4 - 1) < 1e-15
assert abs(need(A, "bepicolombo", "cassini_cap") - CASSINI_B2S) < 1e-18
B_R1 = need(A, "bepicolombo", "conditional_BD_cap")          # r1 placeholder, 7.142755103498521e-06

comparison = {}
for k, c in CAPS.items():
    comparison[k] = {"ratio_to_r1_placeholder": c["one_minus_gamma"] / B_R1, "ratio_to_cassini": c["one_minus_gamma"] / CASSINI_B2S}
for k, c in CAPS.items():   # cross-check against Step A's own BepiColombo ratios where stored
    st = need(A, "bepicolombo", "caps").get(k)
    if st:
        assert abs(st["vs_conditional_BD"] / comparison[k]["ratio_to_r1_placeholder"] - 1) < 1e-12
        assert abs(st["vs_cassini"] / comparison[k]["ratio_to_cassini"] - 1) < 1e-12

# ---------------- H-noV ranges ----------------
RHOS = [("earth_mean", "Earth (mean)"), ("lab_granite", "laboratory granite"), ("sun_mean", "Sun (mean)"),
        ("interplanetary_1AU", "interplanetary, 1 AU")]
ranges = []
for rid, lab in RHOS:
    rho = need(A, "range_validity", "lambda_HnoV", rid, "rho")
    row = {"id": rid, "label": lab, "rho_kg_m3": rho}
    for nm, aY in (("cassini", aY_cass), ("std", CAPS["std_R271_all"]["alphaY"]), ("cons", CAPS["cons_C384_all"]["alphaY"])):
        L = lam_of(aY, rho); row["lambda_min_" + nm + "_m"] = L; row["lambda_min_" + nm + "_AU"] = L / AU
    key = {"cassini": "at_cassini", "std": "at_std", "cons": "at_cons"}
    for nm in key: assert abs(row["lambda_min_" + nm + "_m"] / need(A, "range_validity", "lambda_HnoV", rid, key[nm]) - 1) < 1e-9
    ranges.append(row)

# ---------------- MORE sigma_gamma projections and S/N at each cap ----------------
SIG_SRC = {
    "DMC2020": "De Marchi & Cascioli 2020, CQG 37, 095007, Table 3 (BepiColombo, 2 yr, formal covariance)",
    "IESS2021": "Iess et al. 2021, SSR 217, 21 (hermean phase, quoting Imperi+2018 and De Marchi & Cascioli 2020)",
    "MIL2002": "Milani et al. 2002, PRD 66, 082001 (realistic accuracy, dedicated superior-conjunction experiment)",
    "IMP2017_ALL": "Imperi & Iess 2017, CQG 34, 075002 (all cruise conjunctions combined)",
    "IMP2017_ONE": "Imperi & Iess 2017, CQG 34, 075002 (single conjunction, July 2022)",
    "DIS2021_LO": "di Stefano, Cappuccio & Iess 2021, CQG 38, 055002 (lower end of 6-13e-6, solar-irradiance noise)",
    "DIS2021_HI": "di Stefano, Cappuccio & Iess 2021, CQG 38, 055002 (upper end of 6-13e-6, solar-irradiance noise)",
}
SN_CAPS = [("cassini", CASSINI_B2S), ("cons_C384_all", CAPS["cons_C384_all"]["one_minus_gamma"]),
           ("cons_C384_noH4", CAPS["cons_C384_noH4"]["one_minus_gamma"]),
           ("std_R271_all", CAPS["std_R271_all"]["one_minus_gamma"]), ("std_R271_noH4", CAPS["std_R271_noH4"]["one_minus_gamma"])]
sigmas = need(A, "bepicolombo", "sigma")
sn_rows = []
for sid in sorted(sigmas, key=lambda s: (sigmas[s], s)):
    s = sigmas[sid]
    row = {"id": sid, "sigma_gamma": s, "source": SIG_SRC[sid], "three_sigma": 3 * s}
    for nm, bcap in SN_CAPS: row["SN_" + nm] = bcap / s
    sn_rows.append(row)
for k in ("std_R271_all", "cons_C384_all"):
    for sid, v in need(A, "bepicolombo", "caps", k, "SN_at").items():
        assert abs([r for r in sn_rows if r["id"] == sid][0]["SN_" + k] / v - 1) < 1e-12

# ---------------- decision rule (r2) ----------------
B_CASS = CASSINI_B2S
B_STD = CAPS["std_R271_all"]["one_minus_gamma"]
B_CONS = CAPS["cons_C384_all"]["one_minus_gamma"]
TOL = 1e-15   # absolute tolerance for the inclusive boundaries (floating-point rounding of 1 - gamma_hat)

def classify(gamma_hat, sigma):
    """d = 1 - gamma_hat. Outcomes 1-4 are exhaustive; Outcome 1 carries a pulsar-compatibility label."""
    d = 1.0 - gamma_hat
    t3 = 3 * sigma - TOL
    if -d >= t3:
        return 2, "wrong sign", "gamma_hat > 1 at >= 3 sigma: attractive long-range scalar H-noV branch falsified"
    if d >= t3:
        if d > B_CASS + TOL:
            return 4, "above Cassini cap", "right sign at >= 3 sigma but 1 - gamma_hat above the Cassini cap: not producible by the long-range H-noV coupling; no TAL claim"
        if d <= B_STD + TOL:
            lab = "pulsar-compatible (at or below the standard 6-pulsar cap)"
        elif d <= B_CONS + TOL:
            lab = "between the standard and the conservative 6-pulsar caps"
        else:
            lab = "above the conservative 6-pulsar cap: in tension with the Step A 6-pulsar bound"
        return 1, lab, "gamma < 1 at >= 3 sigma inside the Cassini-allowed interval"
    return 3, "null", "no detection; TAL not falsified; upper limit alpha_Y <= 4 pi b/(2 - b), b = (1 - gamma_hat) + 2 sigma_gamma"

def aY_upper(gamma_hat, sigma):
    b = (1.0 - gamma_hat) + 2 * sigma
    return aY_of_b(b) if b > 0 else None

S = 2.0e-6
tests = []
for name, gh, want, want_lab in [
        ("inside_std", 1 - 6.0e-6, 1, "pulsar-compatible (at or below the standard 6-pulsar cap)"),
        ("std_edge", 1 - B_STD, 1, "pulsar-compatible (at or below the standard 6-pulsar cap)"),
        ("between_std_cons", 1 - 1.0e-5, 1, "between the standard and the conservative 6-pulsar caps"),
        ("cons_edge", 1 - B_CONS, 1, "between the standard and the conservative 6-pulsar caps"),
        ("above_cons_below_cassini", 1 - 2.0e-5, 1, "above the conservative 6-pulsar cap: in tension with the Step A 6-pulsar bound"),
        ("cassini_edge", 1 - B_CASS, 1, "above the conservative 6-pulsar cap: in tension with the Step A 6-pulsar bound"),
        ("above_cassini", 1 - 4.0e-5, 4, "above Cassini cap"),
        ("exactly_3sigma", 1 - 3 * S, 1, "pulsar-compatible (at or below the standard 6-pulsar cap)"),
        ("just_below_3sigma", 1 - 3 * S + 1e-9, 3, "null"),
        ("null", 1.0, 3, "null"), ("positive_2sigma", 1 + 2 * S, 3, "null"),
        ("wrong_sign_3sigma", 1 + 3 * S, 2, "wrong sign"), ("wrong_sign_large", 1 + 4e-5, 2, "wrong sign")]:
    o, lab, note = classify(gh, S)
    assert o == want and lab == want_lab, (name, o, lab)
    tests.append({"case": name, "gamma_hat": gh, "sigma_gamma": S, "outcome": o, "label": lab, "note": note})

null_rows = []
for r in sn_rows:
    s = r["sigma_gamma"]; b = 2 * s; aYn = aY_of_b(b)
    null_rows.append({"id": r["id"], "sigma_gamma": s, "null_b_at_gamma_hat_1": b, "null_alphaY_upper_exact": aYn,
                      "improvement_vs_cassini": aY_cass / aYn,
                      "improvement_vs_std_R271_all": CAPS["std_R271_all"]["alphaY"] / aYn,
                      "improvement_vs_cons_C384_all": CAPS["cons_C384_all"]["alphaY"] / aYn,
                      "lambda_min_earth_m": lam_of(aYn, need(A, "range_validity", "lambda_HnoV", "earth_mean", "rho"))})

out = {
    "package": "TAL H-noV BepiColombo PPN gamma pre-registration r2", "date_utc": "2026-12-13",
    "inputs": {"tal_pulsar_numbers.json": sha(os.path.join(IN, "tal_pulsar_numbers.json")),
               "pulsar_bounds_summary.csv": sha(os.path.join(IN, "pulsar_bounds_summary.csv"))},
    "constants": {"G_m3_kg-1_s-2": G, "c_m_s-1": C, "AU_m": AU},
    "mapping": {"alpha0": "-sqrt(alpha_Y/(4 pi))", "beta0": BETA0, "zeta": "alpha_Y/(4 pi + alpha_Y) = alpha_0^2/(1 + alpha_0^2)",
                "one_minus_gamma": "2 zeta = 2 alpha_Y/(alpha_Y + 4 pi)", "alphaY_from_b": "4 pi b/(2 - b)",
                "omega_BD": "1/(2 zeta) - 2", "range": "lambda = c/sqrt(alpha_Y G rho)",
                "assumption": "r2 operational long-range PPN assumption exp(-phi) ~ 1, homogeneous density estimate"},
    "cassini": {"gamma_minus_1": 2.1e-5, "sigma": 2.3e-5, "sigma_units_from_GR": 2.1e-5 / 2.3e-5,
                "b_2sigma": CASSINI_B2S, "alphaY_cap": aY_cass},
    "r1_placeholder": {"one_minus_gamma": B_R1, "definition": "conditional Brans-Dicke-like cap from PSR J0337+1715 (Voisin+2020, omega_BD > 140000), r1"},
    "caps_6pulsar": CAPS,
    "eos_span_std_R271": {"by_eos": eos_std, "lowest_eos": span_lo_eos, "lowest": eos_std[span_lo_eos],
                          "highest_eos": span_hi_eos, "highest": eos_std[span_hi_eos]},
    "comparison": comparison,
    "ranges": ranges,
    "sigma_scenarios_SN": sn_rows,
    "null_limits": null_rows,
    "decision_rule": {"primary_caps": {"cassini_unconditional": B_CASS, "six_pulsar_standard_all_EOS": B_STD,
                                       "six_pulsar_conservative_all_EOS": B_CONS},
                      "outcome1_window_exists_if": {"vs_cassini_cap_sigma_gamma_max": B_CASS / 3,
                                                    "pulsar_compatible_sigma_gamma_max": B_STD / 3}},
    "decision_rule_selftests": tests,
    "csv_crosscheck": {"joint_rows": len(csv_rows), "values_compared": n_csv, "max_rel_dev": csv_dev},
}

def write_json(path):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1, sort_keys=True, ensure_ascii=True); fh.write("\n")

def make_figure(path):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    plt.rcParams.update({"font.size": 8.0, "axes.linewidth": 0.8})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 5.0), gridspec_kw={"width_ratios": [1.25, 1.0]})
    u = 1e-5
    # Panel A
    ax.set_xlim(-3.2, 7.0); ax.set_ylim(-0.2, 5.3)
    ax.axvline(0.0, color="k", lw=1.4, zorder=3)
    ax.text(0.0, 5.15, r"GR: $\gamma-1=0$", ha="center", va="top", fontsize=8.5)
    lo, hi = eos_std[span_lo_eos] / u, eos_std[span_hi_eos] / u
    ax.add_patch(Rectangle((-CASSINI_B2S / u, 4.05), CASSINI_B2S / u, 0.36, fc="#fdd0a2", ec="#d94801", lw=1.0, zorder=2))
    ax.text(0.2, 4.23, r"Cassini $2\sigma$ cap (unconditional): $-2.5\times10^{-5}\leq\gamma-1<0$", ha="left", va="center", fontsize=7.5)
    ax.add_patch(Rectangle((-B_CONS / u, 3.55), B_CONS / u, 0.36, fc="#fdae6b", ec="#a63603", lw=1.0, zorder=2))
    ax.text(0.2, 3.73, r"TAL 6-pulsar conservative cap: $-%.2f\times10^{-5}\leq\gamma-1<0$" % (B_CONS / u), ha="left", va="center", fontsize=7.5)
    ax.add_patch(Rectangle((-hi, 3.05), hi - lo, 0.36, fc="#d94801", ec="#7f2704", lw=0.8, alpha=0.55, zorder=2))
    ax.plot([-B_STD / u, -B_STD / u], [3.00, 3.46], color="#7f2704", lw=1.6, zorder=3)
    ax.text(0.2, 3.23, r"TAL 6-pulsar standard cap ($\Delta\chi^2=2.71$): $\leq%.2f\times10^{-6}$, EOS band %.2f–%.2f" % (B_STD / 1e-6, lo * 10, hi * 10), ha="left", va="center", fontsize=7.5)
    ax.plot([-B_R1 / u], [2.72], marker="x", color="#555555", ms=6, mew=1.4, zorder=4)
    ax.text(0.2, 2.72, r"r1 conditional Brans–Dicke placeholder: $7.14\times10^{-6}$ (replaced in r2)", ha="left", va="center", fontsize=7.5, color="#555555")
    ax.errorbar([2.1], [2.05], xerr=[[4.6], [4.6]], fmt="none", ecolor="#4d4d4d", elinewidth=1.0, capsize=3, zorder=4)
    ax.errorbar([2.1], [2.05], xerr=[[2.3], [2.3]], fmt="s", color="#1b1b1b", elinewidth=3.2, ms=5, zorder=5)
    ax.text(0.2, 2.38, r"Cassini 2003: $(+2.1\pm2.3)\times10^{-5}$ (1$\sigma$ thick, 2$\sigma$ thin)", ha="left", va="center", fontsize=7.5)
    for yy, s, col in [(1.40, 2.0e-6, "#2166ac"), (0.75, 1.0e-6, "#67a9cf")]:
        ax.errorbar([0.0], [yy], xerr=[[3 * s / u], [3 * s / u]], fmt="none", ecolor=col, elinewidth=1.0, capsize=3, zorder=4)
        ax.errorbar([0.0], [yy], xerr=[[s / u], [s / u]], fmt="o", color=col, elinewidth=3.6, ms=4, zorder=5)
        ax.text(3 * s / u + 0.12, yy, r"MORE projection, $\sigma_\gamma=%g\times10^{-6}$: $\pm1\sigma$ / $\pm3\sigma$" % (s / 1e-6), ha="left", va="center", fontsize=7.5)
    ax.annotate("", xy=(-2.9, 0.02), xytext=(-0.15, 0.02), arrowprops=dict(arrowstyle="->", color="#b2182b", lw=1.0))
    ax.text(-1.5, 0.12, r"$\gamma<1$ (TAL H-noV)", ha="center", va="bottom", fontsize=7.5, color="#b2182b")
    ax.annotate("", xy=(6.8, 0.02), xytext=(0.15, 0.02), arrowprops=dict(arrowstyle="->", color="#555555", lw=1.0))
    ax.text(3.5, 0.12, r"$\gamma>1$ (excluded sign for H-noV)", ha="center", va="bottom", fontsize=7.5, color="#555555")
    ax.set_yticks([]); ax.set_xlabel(r"$\gamma-1$  [$10^{-5}$]")
    ax.set_title("A   Pre-registered window, r2 caps", loc="left", fontsize=9.5, fontweight="bold")
    # Panel B: S/N = cap / sigma
    sg = [r["sigma_gamma"] for r in sn_rows]
    xs = list(range(len(sg)))
    labels = {"DMC2020": "DMC20", "IESS2021": "I21", "MIL2002": "M02", "IMP2017_ALL": "I17a", "DIS2021_LO": "dS21 lo",
              "IMP2017_ONE": "I17b", "DIS2021_HI": "dS21 hi"}
    series = [("cassini", CASSINI_B2S, "#d94801", "o", "-", "Cassini cap $2.5\\times10^{-5}$"),
              ("cons", B_CONS, "#a63603", "s", "--", "TAL 6-pulsar conservative $%.2f\\times10^{-5}$" % (B_CONS / 1e-5)),
              ("std", B_STD, "#7f2704", "D", "-", "TAL 6-pulsar standard $%.2f\\times10^{-6}$" % (B_STD / 1e-6))]
    for nm, bcap, col, mk, ls, lab in series:
        bx.plot(xs, [bcap / s for s in sg], marker=mk, ls=ls, color=col, lw=1.4, ms=5, label=lab)
    bx.axhline(3.0, color="k", lw=0.9, ls=":")
    bx.text(len(xs) - 1, 3.15, r"3$\sigma$", ha="right", va="bottom", fontsize=7.5)
    bx.set_yscale("log"); bx.set_xticks(xs)
    bx.set_xticklabels(["%s\n%g" % (labels[r["id"]], r["sigma_gamma"] / 1e-6) for r in sn_rows], fontsize=7)
    bx.set_xlabel(r"published MORE $\sigma_\gamma$ projection [$10^{-6}$] (simulations)")
    bx.set_ylabel(r"S/N = cap on $1-\gamma$ / $\sigma_\gamma$")
    bx.set_ylim(0.4, 40); bx.grid(True, which="major", axis="y", alpha=0.25)
    bx.legend(loc="upper right", fontsize=7.0, framealpha=0.95)
    bx.set_title("B   Projected MORE significance at each cap", loc="left", fontsize=9.5, fontweight="bold")
    fig.text(0.008, 0.006, "\u00a9 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) \u00b7 CC BY-NC 4.0 International \u00b7 Pre-registration r2, 2026-12-13 (UTC)", fontsize=6.5, color="#555555")
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(path, dpi=200, metadata={"Software": None})
    plt.close(fig)

OUTS = ("bepicolombo_prereg_r2_numbers.json", "fig_bepicolombo_prereg_r2.png")
def build(outdir):
    write_json(os.path.join(outdir, OUTS[0])); make_figure(os.path.join(outdir, OUTS[1]))

if __name__ == "__main__":
    if "--check" in sys.argv:
        ok = True
        with tempfile.TemporaryDirectory() as td:
            build(td)
            for n in OUTS:
                same = filecmp.cmp(os.path.join(td, n), os.path.join(HERE, n), shallow=False)
                print(("IDENTICAL  " if same else "DIFFERENT  ") + n + "  " + sha(os.path.join(td, n))); ok &= same
        sys.exit(0 if ok else 1)
    build(HERE)
    print("Cassini cap 1-gamma <= %.3e, alpha_Y <= %.16e" % (CASSINI_B2S, aY_cass))
    for k, c in CAPS.items(): print("%-16s EOS %-4s 1-gamma <= %.6e  alpha_Y <= %.6e  omega_BD >= %.6e  /r1 = %.4f" % (k, c["eos"], c["one_minus_gamma"], c["alphaY"], c["omegaBD_min"], c["one_minus_gamma"] / B_R1))
    print("EOS span std R271: %s %.4e .. %s %.4e" % (span_lo_eos, eos_std[span_lo_eos], span_hi_eos, eos_std[span_hi_eos]))
    for r in sn_rows: print("sigma %.2e  S/N cass %.2f cons %.2f std %.2f std_noH4 %.2f" % (r["sigma_gamma"], r["SN_cassini"], r["SN_cons_C384_all"], r["SN_std_R271_all"], r["SN_std_R271_noH4"]))
    print("CSV cross-check: %d values, max rel dev %.2e; self-tests %d passed" % (n_csv, csv_dev, len(tests)))
