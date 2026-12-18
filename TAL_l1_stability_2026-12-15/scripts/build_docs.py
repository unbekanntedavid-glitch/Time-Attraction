#!/usr/bin/env python3
"""build_docs.py - writes docs_src/TAL_l1_stability_2026-12-15_EN.tex and _HU.tex from the stored results (every number in the text is read
from results/*.json here, none is typed by hand) and compiles them with pdflatex into docs/.  The HU document uses the HU figures.
Usage: python3 build_docs.py ; python3 build_docs.py --check (re-generates the LaTeX in memory and compares it with docs_src/)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, shutil, subprocess, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
CKM = 299792.458
LIC = {"EN": "\\textcopyright{} 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) $\\cdot$ License: CC BY-NC 4.0 International --- Commercial use only with the author's permission.",
       "HU": "\\textcopyright{} 2026 Szabolcsi Dávid (ORCID: 0009-0005-6300-074X) $\\cdot$ Licenc: CC BY-NC 4.0 International --- Kereskedelmi hasznosítás kizárólag a szerző engedélyével."}
def J(fn): return json.load(open(os.path.join(RES, fn)))
def L(lang, en, hu): return en if lang == "EN" else hu
def num(x, d=3, lang="EN"):
    if x == 0: return "0"
    e = int(math.floor(math.log10(abs(x)))); m = x / 10 ** e; s = ("%." + str(d - 1) + "f") % m
    if s.startswith("10"): e += 1; s = ("%." + str(d - 1) + "f") % (x / 10 ** e)
    if lang == "HU": s = s.replace(".", "{,}")
    return "%s\\times10^{%d}" % (s, e) if e != 0 else s
def fx(x, d=2, lang="EN"):
    s = ("%." + str(d) + "f") % x
    return s.replace(".", "{,}") if lang == "HU" else s
def key(eos, M, c1, c14, c2): return "%s_%.1f_c1=%.3e_c14=%.3e_c2=%.6e" % (eos, M, c1, c14, c2)
def find(dct, eos, M, c1, c14, c2):
    k = key(eos, M, c1, c14, c2); return [v for kk, v in dct.items() if kk.startswith(k)][0]

def data():
    D = {}
    D["der"] = J("derivation.json"); D["row"] = J("time_domain_row.json"); D["grid"] = J("time_domain_grid.json"); D["bc"] = J("time_domain_bc.json")
    D["thr"] = J("threshold.json"); D["conv"] = J("convergence.json"); D["shoot"] = J("shooting.json"); D["rout"] = J("rout_study.json")
    D["modes"] = J("mode_profiles.json"); D["cm"] = J("coupled_matter.json"); D["cons"] = J("constraints.json")
    D["all"] = [json.loads(l) for l in open(os.path.join(RES, "stability_all.jsonl"))]
    import docs_metric; D["dm"] = docs_metric.data()
    return D

def td_table(D, lang):
    rows = []
    for part in ("row", "grid"):
        for k, o in D[part].items():
            s = o["sigma_static_per_km"]; r = o["runs"][1]
            fit = r["fit_corrected"] if s > 0 else r["fit_last30"]
            rel = ("$" + num(abs(fit / s - 1), 2, lang) + "$") if s > 0 else ("$" + num(abs(fit) * CKM, 2, lang) + "$\\,s$^{-1}$")
            rows.append("%s %s & $%s$ & $%s$ & $%s$ & %d & %s & %s & %s\\\\" % (o["eos"], fx(o["M"], 1, lang), num(o["c1"], 2, lang), num(o["c14"], 2, lang), num(o["c2"], 5, lang), o["sturm_n0"],
                        ("$" + num(s * CKM, 5, lang) + "$") if s > 0 else "0", rel, ("$" + fx(1e3 / (s * CKM) * 1e3, 2, lang) + "$") if s > 0 else "--"))
    head = L(lang, "Star & $c_1$ & $c_{14}$ & $c_2$ & Morse & $\\sigma_{static}$ [s$^{-1}$] & time domain & $1/\\sigma$ [$\\mu$s]\\\\",
                   "Csillag & $c_1$ & $c_{14}$ & $c_2$ & Morse & $\\sigma_{stat}$ [s$^{-1}$] & időtartomány & $1/\\sigma$ [$\\mu$s]\\\\")
    return "\\begin{center}\\resizebox{\\textwidth}{!}{\\begin{tabular}{lllllrll}\\toprule " + head + "\\midrule\n" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}}\\end{center}"

def conv_table(D, lang):
    rows = []
    for k, o in D["conv"].items():
        sh = D["shoot"].get(k); ref = sh["omega2_160000"][0] if sh and sh.get("omega2_160000") else None
        w = [o["N%d" % N]["omega2"][0] for N in (600, 1200, 2400, 4800)]
        cells = " & ".join(("$" + num(x, 4, lang) + "$") if x < 0 else ("$+" + num(x, 2, lang) + "$") for x in w)
        rich = "$" + num(o["richardson"][0], 5, lang) + "$ (p=" + fx(o["order"][0], 2, lang) + ")"
        rows.append("%s %s, $c_1=%s$, $c_2=%s$ & %s & %s & %s\\\\" % (o["eos"], fx(o["M"], 1, lang), num(o["c1"], 1, lang), num(o["c2"], 5, lang), cells, rich,
                    ("$" + num(ref, 6, lang) + "$") if ref is not None else L(lang, "not run", "nem futott")))
    head = L(lang, "Point & N=600 & N=1200 & N=2400 & N=4800 & Richardson & shooting\\\\", "Pont & N=600 & N=1200 & N=2400 & N=4800 & Richardson & lövés\\\\")
    return "\\begin{center}\\resizebox{\\textwidth}{!}{\\begin{tabular}{lllllll}\\toprule " + head + "\\midrule\n" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}}\\end{center}"

def numbers(D):
    N = {}
    S = [q for q in D["all"] if q["ok"]]; M = [q for q in S if q["src"] == "scan_main.jsonl"]
    N["n_all"] = len(S); N["n_main"] = len(M)
    N["agree"] = sum((q["scan_morse"] == 0) == (q["sturm_1200"] == 0) for q in M)
    N["hidden"] = [q for q in M if q["scan_morse"] == 0 and q["sturm_1200"] > 0]
    N["hidden_robust"] = all(q["sturm_2400"] > 0 and q["sturm_rout1e6"] > 0 and q["sturm_robin"] > 0 for q in N["hidden"])
    st = [q for q in M if q["sturm_1200"] == 0 and q["sturm_2400"] == 0]; N["n_stable"] = len(st)
    N["minstable"] = min(st, key=lambda q: abs(q["total"]))
    N["neu_extra"] = sum(q["sturm_neumann"] > q["sturm_1200"] for q in M)
    N["neu_range"] = (min(q["omega2_neumann"] for q in st), max(q["omega2_neumann"] for q in st))
    N["fine_agree"] = all((q["scan_morse"] == 0) == (q["sturm_1200"] == 0) for q in S if q["src"] != "scan_main.jsonl")
    allr = [o for p in ("row", "grid", "bc") for o in D[p].values() if o["sigma_static_per_km"] > 0 and o["bc"] in ("dirichlet", "neumann", "robin")]
    N["td_maxdev"] = max(abs(o["runs"][1]["fit_corrected"] / o["sigma_static_per_km"] - 1) for o in allr)
    ordl = [o["dt_order_observed"] for o in allr if o.get("dt_order_observed") and o["sigma_static_per_km"] > 1e-5]
    N["td_order"] = (min(ordl), max(ordl))
    stab = [o for p in ("row", "grid") for o in D[p].values() if o["sigma_static_per_km"] == 0]
    N["td_stable_maxfit"] = max(abs(o["runs"][1]["fit_last30"]) for o in stab) * CKM
    N["td_stable_maxgrowth"] = max(o["runs"][1]["max_lnN"] for o in stab)
    N["td_emax"] = max(r["energy_rel_change_max"] for p in ("row", "grid") for o in D[p].values() for r in o["runs"])
    damped = [o for o in D["bc"].values() if o["bc"] in ("sommerfeld", "sponge") and o["sigma_static_per_km"] > 0]
    N["damped_maxdev"] = max(abs(o["sigma_damped_per_km"] / o["sigma_static_per_km"] - 1) for o in damped)
    N["damped_fit_dev"] = max(abs(o["runs"][1]["fit_corrected"] / o["sigma_damped_per_km"] - 1) for o in damped)
    # rout study: interior fixed
    dev = []
    for k, o in D["rout"].items():
        d5 = o["dirichlet"]["5"]["omega2"][0]
        if d5 < 0:
            for bc in ("dirichlet", "neumann", "robin"):
                for x in ("4", "5", "6", "7"): dev.append(abs(o[bc][x]["omega2"][0] / d5 - 1))
            for x in ("4", "5", "6", "7"): dev.append(abs(o["sommerfeld"][x]["damped_real_rates"][0] / math.sqrt(-d5) - 1))
    N["rout_maxdev_ge1e4"] = max(dev)
    dev3 = []
    for k, o in D["rout"].items():
        d5 = o["dirichlet"]["5"]["omega2"][0]
        if d5 < 0:
            for bc in ("dirichlet", "neumann", "robin"): dev3.append(abs(o[bc]["3"]["omega2"][0] / d5 - 1))
    N["rout_maxdev_1e3"] = max(dev3)
    stab_r = [o for o in D["rout"].values() if o["dirichlet"]["5"]["omega2"][0] > 0][0]
    N["neu_mode"] = {x: math.sqrt(-stab_r["neumann"][x]["omega2"][0]) * CKM for x in ("3", "4", "5", "6", "7")}
    N["neu_slope"] = math.log10(N["neu_mode"]["7"] / N["neu_mode"]["3"]) / 4.0
    th = D["thr"]; N["crit"] = th["crit"]; N["near"] = th["near_crit"]; N["pole"] = th["pole"]; N["npz"] = th.get("near_pole_zeros", {})
    cm = D["cm"]; N["cm_maxrel"] = max(abs(q["rel_shift"]) for o in cm.values() for q in o["first_order"])
    N["cm_dir_dev"] = max(abs(q["rel_shift_direct"] / q["rel_shift_first_order"] - 1) for o in cm.values() for q in o["direct"] if q["boost"] <= 10)
    N["cm_phi"] = max(o["phi_max_in_star"] for o in cm.values())
    N["cm_stable_ok"] = all(v == 0 for o in cm.values() if not o["sigma_uncoupled_per_km"] for v in o["neg_T_on_s_grid"].values())
    cs = D["cons"]; ev = list(cs["evolve"].values()); evu = [o for o in ev if o["sigma_static_per_km"] > 0]
    N["c_unit"] = max(o["unit_norm_residual_max"] for o in ev); N["c_en"] = max(o["energy_rel_change_max"] for o in ev)
    N["c_proj"] = min(o["proj_on_static_mode_end"] for o in evu); N["c_ovU"] = max(o["overlap_uniform_flow_end"] for o in evu)
    N["c_rate"] = max(abs(o["fit_rate_corrected_per_km"] / o["sigma_static_per_km"] - 1) for o in evu); N["c_nrun"] = len(ev)
    N["c_killing"] = cs["killing"]["only_trivial_solution"]
    zm = cs["zeromode"]; ovs = []; neu = None; dirst = None
    for k, o in zm.items():
        for lg, q in o["dirichlet"].items():
            if q.get("overlap_uniform_flow"): ovs.append((int(lg), max(q["overlap_uniform_flow"])))
        if o["dirichlet"]["5"]["omega2"][0] > 0: neu = o["neumann"]; dirst = o["dirichlet"]
    N["c_ov4"] = max(v for lg, v in ovs if lg == 4); N["c_ov7"] = max(v for lg, v in ovs if lg == 7)
    N["c_neu_ov"] = min(min(q["overlap_uniform_flow"]) for q in neu.values()); N["c_neu_w"] = (neu["4"]["omega2"][0], neu["7"]["omega2"][0])
    N["c_dir_w"] = (dirst["4"]["omega2"][0], dirst["7"]["omega2"][0])
    N["c_cm0"] = max(abs(q["rel_shift"]) for o in D["cm"].values() for q in o["first_order"] if q["Omega_f"] == 0.0)
    sh = D["shoot"]; N["shoot_n"] = len(sh); dv = []; cnt_ok = True; spread = 0
    for k, o in sh.items():
        if o.get("omega2_160000"):
            spread = max(spread, max(o["step_spread_rel"]))
            if k in D["conv"]: dv.append(abs(D["conv"][k]["richardson"][0] / o["omega2_160000"][0] - 1))
        cnt_ok &= (o["runs"]["40000"]["count_at_0"] if "runs" in o and o["runs"] else o.get("count_at_0")) == o.get("expected_morse", o.get("fem_N2400_sturm"))
    N["shoot_dev_rich"] = dv; N["shoot_count_ok"] = cnt_ok; N["shoot_spread"] = spread
    return N

def doc(lang, D, N):
    e = lambda en, hu: L(lang, en, hu); n = lambda x, d=3: num(x, d, lang); f = lambda x, d=2: fx(x, d, lang)
    hid = N["hidden"]; ms = N["minstable"]
    fig = lambda name, cap: "\\begin{figure}[htbp]\\centering\\includegraphics[width=0.92\\textwidth]{%s_%s.png}\\caption{%s}\\end{figure}\n" % (name, lang, cap)
    cH, cS = N["crit"]["H4 1.4"], N["crit"]["SLy 1.4"]
    zH = N["npz"].get("H4 1.4", {}); zS = N["npz"].get("SLy 1.4", {})
    title = e("Time-domain test of the static $\\ell=1$ negative mode in the TAL U2-Y neutron-star aether scan",
              "Az $\\ell=1$ statikus negatív módus időtartománybeli ellenőrzése a TAL U2-Y neutroncsillag éter-scanben")
    T = []
    T.append("\\documentclass[10pt,a4paper]{article}\n\\usepackage[utf8]{inputenc}\\usepackage[T1]{fontenc}\\usepackage{lmodern}" + ("\\usepackage[magyar]{babel}" if lang == "HU" else "\\usepackage[english]{babel}") +
             "\n\\usepackage[margin=2.0cm]{geometry}\\usepackage{amsmath,amssymb,graphicx,booktabs}\\graphicspath{{../figures/}{../../figures/}}\n\\usepackage[hidelinks,pdftitle={%s},pdfauthor={%s}]{hyperref}\n" % (
                 e("Time-domain test of the static l=1 negative mode, TAL U2-Y aether scan", "Az l=1 statikus negativ modus idotartomanybeli ellenorzese, TAL U2-Y eter-scan"),
                 e("David Szabolcsi (ORCID: 0009-0005-6300-074X)", "Szabolcsi David (ORCID: 0009-0005-6300-074X)")) +
             "\\usepackage{fancyhdr}\\pagestyle{fancy}\\fancyhf{}\\renewcommand{\\headrulewidth}{0pt}\\fancyfoot[C]{\\scriptsize " + LIC[lang] + "}\\fancyhead[R]{\\small\\thepage}\n\\begin{document}\n")
    T.append("\\begin{center}{\\Large\\bfseries %s}\\\\[6pt]%s\\\\ %s\\\\ %s\\\\[4pt]\\small %s\\end{center}\n" % (title,
             e("David Szabolcsi (ORCID: 0009-0005-6300-074X)", "Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)"), e("independent researcher, Unterterzen, Switzerland", "független kutató, Unterterzen, Svájc"),
             e("15 December 2026", "2026. december 15."), e("Follows the v3 study, DOI \\href{https://doi.org/10.5281/zenodo.25229897}{10.5281/zenodo.25229897}, and the aether scan of 2026-12-15 (both read-only).",
                                                       "Előzmény: v3 tanulmány, DOI \\href{https://doi.org/10.5281/zenodo.25229897}{10.5281/zenodo.25229897}, és a 2026-12-15-i éter-scan (mindkettő csak olvasva).")))
    o_ex = find(D["row"], "H4", 1.4, 1e-5, 1e-8, 2.128241e-7); sig_row = o_ex["sigma_static_per_km"] * CKM; tau_row = 1e6 / sig_row
    f2R = (o_ex["mode_frac_in_2R"], find(D["row"], "H4", 1.4, 1e-5, 1e-8, 2.279507e-7)["mode_frac_in_2R"])
    hidev = [q["scan_evmin"] for q in hid]; hidal = [q["total"] for q in hid]
    zst = [z["stable_side"]["delta_rel_crit"] for z in (zH, zS)]; zwin = [z[s_]["window_rel"] for z in (zH, zS) for s_ in ("unstable_side", "stable_side")]
    zprof = [z[s_]["profile_max_abs"] for z in (zH, zS) for s_ in ("unstable_side", "stable_side")]
    kdiv = [N["pole"][st]["divergence_exponent"][sd] for st in ("H4 1.4", "SLy 1.4") for sd in ("below", "above")]
    PR = "%s--%s" % (f(min(zprof), 0), f(max(zprof), 0)); WR = "$%s$--$%s$" % (n(min(zwin), 2), n(max(zwin), 2)); DR = "$+%s$--$+%s$" % (n(min(zst), 2), n(max(zst), 2))
    KR = "%s--%s" % (f(min(kdiv), 2), f(max(kdiv), 2))
    convk = [k for k in D["conv"] if any(k.startswith(key("H4", 1.4, 1e-5, 1e-8, c)) for c in (2.128241e-7, 2.279507e-7))]
    under = sorted(abs(D["conv"][k]["N1200"]["omega2"][0] / D["conv"][k]["richardson"][0] - 1) for k in convk)
    hord = sorted(o["order"][0] for o in D["conv"].values() if any(o["eos"] == q["eos"] and o["M"] == q["M"] and abs(o["c1"] / q["c1"] - 1) < 1e-6 and abs(o["c14"] / q["c14"] - 1) < 1e-6 and abs(o["c2"] / q["c2"] - 1) < 1e-5 for q in hid))
    assert len(hord) == len(hid), hord
    conv_pts = [o for o in D["bc"].values() if o["c1"] == 1e-5 and o["sigma_static_per_km"] > 0 and o["bc"] == "dirichlet"]
    base = {(o["eos"], o["c2"]): o["sigma_static_per_km"] for o in conv_pts if o["N"] == 1200}
    bcdiff = max(abs(o["sigma_static_per_km"] / base[(o["eos"], o["c2"])] - 1) for o in conv_pts if (o["eos"], o["c2"]) in base)
    hid_bc = [o for o in D["bc"].values() if o["c1"] > 1e-5 and o["sigma_static_per_km"] > 0 and o["bc"] == "dirichlet"]
    hbase = {(o["eos"], o["c1"]): o["sigma_static_per_km"] for o in hid_bc if o["N"] == 1200}
    hbcdiff = max(abs(o["sigma_static_per_km"] / hbase[(o["eos"], o["c1"])] - 1) for o in hid_bc)
    nin = D["rout"][list(D["rout"])[0]]["dirichlet"]["5"]["nin"]
    hidT = "$%s$, $%s$, $%s$" % tuple(n(x, 2) for x in hidev); hidA = "$%s$, $%s$, $%s$" % tuple(n(x, 2) for x in hidal)
    nsc = sum(1 for q in D["all"] if q["ok"] and q["src"] == "scan_main.jsonl" and q["scan_morse"] == 0)
    nsrc = {}
    for q in D["all"]:
        if q["ok"]: nsrc[q["src"]] = nsrc.get(q["src"], 0) + 1
    T.append("\\begin{abstract}\n" + e(
        "The aether scan classified its points as stable or unstable by a static Morse index (negative eigenvalues of the second variation of the energy, outer Dirichlet condition). Here that criterion is tested dynamically. The time-dependent $\\ell=1$ aether-tilt equations are derived independently (sympy); the kinetic term is $T\\propto c_{14}\\int \\mathrm{vol}\\,e^{-\\nu}(\\dot f^2+2\\dot g^2)\\,dr$, the static part reproduces the scan's operator exactly, the scalar perturbation decouples at quadratic order and the matter velocity enters only through $w-v$. The linear system is evolved in time (Newmark), its spectrum is computed by a Sturm count, and an independent ODE shooting method (Magnus integrator, Morse index theorem) checks the eigenvalues. Results: exponential growth appears exactly where the Sturm count is positive and nowhere else; the time-domain rates agree with $\\sigma=\\sqrt{-\\omega^2_{\\min}}$ to $%s$ (relative); the rates do not depend on the outer condition (Dirichlet, Neumann, Robin, Sommerfeld, absorbing layer; $r_{out}=10^4$--$10^7R$) to $%s$, except for one extra slow mode that exists only with a Neumann condition and vanishes as $r_{out}^{-3/2}$; the matter response shifts the rates by at most $%s$ (relative). Example: H4 1.4\\,M$_\\odot$, $c_1=10^{-5}$, $c_{14}=10^{-8}$, $c_2=2.128\\times10^{-7}$ grows at $%s$\\,s$^{-1}$. Two findings change details of the scan: (i) %d of its %d 'stable' points are unstable (the scan's threshold $-10^{-9}$ on the Jacobi-scaled eigenvalue hid them); (ii) on the $c_1=10^{-5}$ row $\\hat\\alpha_2$ also vanishes on the stable side, at a relative distance of %s above the threshold, inside windows of relative width %s next to the divergence, where the dipole profile is %s times its asymptotic value. Neither finding produces a stable grid point with $|\\hat\\alpha_2|\\le1.6\\times10^{-9}$; the smallest stable grid value stays $%s$. All statements are at leading order in $\\Omega^2$, at linear order in the small couplings and on the frozen metric, @MCA_EN@; the $O(\\Omega^4)$ term is not computed, so near-bound verdicts stay conditional." % (
            n(N["td_maxdev"], 1), n(N["rout_maxdev_ge1e4"], 1), n(N["cm_maxrel"], 1), n(sig_row, 3), len(hid), nsc, DR, WR, PR, n(abs(ms["total"]), 3)),
        "Az éter-scan a pontjait statikus Morse-indexszel (az energia második variációjának negatív sajátértékei, külső Dirichlet-feltétel) sorolta stabilra vagy instabilra. Itt ezt a kritériumot dinamikusan ellenőrizzük. Az időfüggő $\\ell=1$ éterdőlés-egyenleteket függetlenül vezetjük le (sympy): a kinetikus tag $T\\propto c_{14}\\int \\mathrm{vol}\\,e^{-\\nu}(\\dot f^2+2\\dot g^2)\\,dr$, a statikus rész pontosan a scan operátora, a skalárperturbáció másodrendben lecsatolódik, az anyag sebessége csak $w-v$ alakban lép be. A lineáris rendszert időben fejlesztjük (Newmark), a spektrumot Sturm-számlálással számoljuk, és egy független közönséges differenciálegyenlet-lövéses módszer (Magnus-integrátor, Morse-indextétel) ellenőrzi a sajátértékeket. Eredmények: exponenciális növekedés pontosan ott jelenik meg, ahol a Sturm-szám pozitív, máshol sehol; az időtartománybeli ráták $%s$ relatív pontossággal egyeznek $\\sigma=\\sqrt{-\\omega^2_{\\min}}$-nel; a ráták nem függnek a külső feltételtől (Dirichlet, Neumann, Robin, Sommerfeld, elnyelő réteg; $r_{out}=10^4$--$10^7R$), az eltérés legfeljebb $%s$, kivéve egy lassú többlet-módust, amely csak Neumann-feltétellel létezik és $r_{out}^{-3/2}$ szerint eltűnik; az anyag válasza legfeljebb $%s$ relatív eltolódást okoz. Példa: H4 1,4\\,M$_\\odot$, $c_1=10^{-5}$, $c_{14}=10^{-8}$, $c_2=2{,}128\\times10^{-7}$ esetén a növekedési ráta $%s$\\,s$^{-1}$. Két eredmény a scan részleteit módosítja: (i) a %d 'stabil' pontjából %d instabil (a scan $-10^{-9}$-es küszöbe a Jacobi-skálázott sajátértéken elrejtette őket); (ii) a $c_1=10^{-5}$ soron $\\hat\\alpha_2$ a stabil oldalon is nullára megy, a küszöb felett %s relatív távolságra, %s relatív szélességű ablakokban, a divergencia mellett, ahol a dipólprofil az aszimptotikus érték %s-szorosa. Egyik eredmény sem ad olyan stabil rácspontot, ahol $|\\hat\\alpha_2|\\le1{,}6\\times10^{-9}$; a legkisebb stabil rácsérték továbbra is $%s$. Minden állítás $\\Omega^2$-ben vezető, a kis csatolásokban lineáris rendű és rögzített metrikára vonatkozik, @MCA_HU@; az $O(\\Omega^4)$ tag nincs kiszámítva, ezért a korlát közeli ítéletek feltételesek maradnak." % (
            n(N["td_maxdev"], 1), n(N["rout_maxdev_ge1e4"], 1), n(N["cm_maxrel"], 1), n(sig_row, 3), nsc, len(hid), DR, WR, PR, n(abs(ms["total"]), 3))) + "\n\\end{abstract}\n")
    # 1 question
    T.append("\\section{%s}\n" % e("Question and scope", "Kérdés és hatókör") + e(
        "The aether scan (@NMAIN@ grid points, couplings $c_{13}=0$, TAL coupling fixed at the benchmark, stars SLy 1.4 and H4 1.4\\,M$_\\odot$) called a point stable when the dense, Jacobi-scaled Hessian of the $\\ell=1$ aether-tilt energy (v3 \\texttt{stab.py}, $N=1200$ elements in $\\ln r$, Dirichlet at $r_{out}=10^5R$) had no eigenvalue below $-10^{-9}$. On the $c_1=10^{-5}$, $c_{14}=10^{-8}$ row it reported a sign change of $\\hat\\alpha_2$ at a change of this index and true zeros only on unstable stars (H4 1.4 at $c_2^*=1.7366\\times10^{-7}$, SLy 1.4 at $c_2^*=2.4843\\times10^{-7}$). Questions: is the static negative mode a dynamical instability; is the growth rate robust against the outer boundary and the discretisation; does the classification of any scan point change; does the scan's conclusion (no stable point with $|\\hat\\alpha_2|\\le1.6\\times10^{-9}$ at leading order in $\\Omega^2$) change. Units: geometric $G=c=1$ inside the codes (km), growth rates reported in s$^{-1}$ with $c=299\\,792.458$\\,km/s.",
        "Az éter-scan (@NMAIN@ rácspont, $c_{13}=0$, a TAL csatolás a benchmark értéken, SLy 1,4 és H4 1,4\\,M$_\\odot$ csillagok) akkor nevezett stabilnak egy pontot, ha az $\\ell=1$ éterdőlés energiájának sűrű, Jacobi-skálázott Hesse-mátrixában (v3 \\texttt{stab.py}, $N=1200$ elem $\\ln r$-ben, Dirichlet $r_{out}=10^5R$-nél) nem volt $-10^{-9}$ alatti sajátérték. A $c_1=10^{-5}$, $c_{14}=10^{-8}$ soron $\\hat\\alpha_2$ előjelváltását ennek az indexnek a változásánál találta, valódi zérushelyet pedig csak instabil csillagon (H4 1,4: $c_2^*=1{,}7366\\times10^{-7}$, SLy 1,4: $c_2^*=2{,}4843\\times10^{-7}$). Kérdések: dinamikus instabilitás-e a statikus negatív módus; robusztus-e a növekedési ráta a külső peremre és a diszkretizációra; változik-e valamely scan-pont besorolása; változik-e a scan következtetése (nincs stabil pont $|\\hat\\alpha_2|\\le1{,}6\\times10^{-9}$-cel $\\Omega^2$-ben vezető rendben). Egységek: a kódokban geometriai $G=c=1$ (km), a növekedési rátákat s$^{-1}$-ben adjuk meg, $c=299\\,792{,}458$\\,km/s.") + "\n")
    # 2 system
    T.append("\\section{%s}\n" % e("The dynamical system", "A dinamikai rendszer") + e(
        "\\textbf{Derivation} (\\texttt{derive\\_l1\\_dynamics.py}, written for this study). Aether $u=e^{-\\nu/2}\\sqrt{1+|w|^2}\\,\\partial_t+w$ with orthonormal tilt $w=\\epsilon[f(t,r)\\cos\\theta\\,e_r-g(t,r)\\sin\\theta\\,e_\\theta]$ on the static GR star; $K=c_1T_1+c_2T_2+c_3T_3-c_4T_4$; Lagrangian density $-K\\sqrt{-g}/16\\pi$. Exact sympy identities: (D1) after the angle integral the $\\epsilon^2$ part of $K$ contains time derivatives only as $-c_{14}e^{-\\nu}(\\tfrac23\\dot f^2+\\tfrac43\\dot g^2)$, with no $\\dot f\\dot g$, $\\dot f f'$ or gyroscopic $f\\dot g-g\\dot f$ term; (D2) its static part equals the v3 coefficient used by the scan, term by term; (D3) for a fluid element on $\\tilde g=g+(1-e^{-2\\varphi})uu$ moving with velocity $v$ the quadratic $O(\\varphi)$ energy is $-m\\varphi|w-v|^2+\\tfrac12 m\\varphi|v|^2-\\tfrac12m\\varphi\\,\\delta\\varphi^2$; (D4) a scalar perturbation $\\delta\\varphi$ has no term linear in $w$. Hence $T=\\tfrac12\\dot y^{T}M\\dot y\\propto c_{14}\\int\\mathrm{vol}\\,e^{-\\nu}(\\dot f^2+2\\dot g^2)dr$, positive for $c_{14}>0$, and the potential is the scan's quadratic form $\\tfrac12y^{T}Hy$. Metric and matter responses enter at second order in the small couplings (the matter cross term $-2m\\varphi\\,w\\cdot v$ is gyroscopic; its effect is computed in Sec.~3.5).\n\n"
        "\\textbf{Methods.} (a) Spectrum: generalised problem $Hv=\\omega^2Mv$ (same finite elements as the scan); counting by a block-$LDL^{T}$ Sturm sequence of $H-sM$ (Sylvester's law), eigenvalues by bisection, eigenvectors by inverse iteration. Dense orthogonal solvers were not used for the rates: $H$ spans many orders of magnitude on the graded grid and gave spurious values of the size of the rates. (b) Time domain: Newmark average acceleration (implicit, second order, energy conserving), from smooth random initial data, rate fitted on the last 30\\,\\%% of $\\ln\\|y\\|$ and corrected by the exact amplification $(1+\\sigma\\Delta t/2)/(1-\\sigma\\Delta t/2)$. (c) Independent eigenvalues: shooting of the Euler--Lagrange system with $C\\to C-\\omega^2m$, fourth-order Magnus steps, weighted QR re-orthonormalisation, conjugate-point count and Brent root of the boundary determinant; no finite-element matrix. (d) Outer conditions: Dirichlet (scan), Neumann (free end), Robin (flux $=-(A/r)y$), Sommerfeld (flux $=-Z\\dot y-(A/r)y$, $Z=\\sqrt{Am}$), absorbing layer; damped real rates by a Sturm count of $H+sC+s^2M$.",
        "\\textbf{Levezetés} (\\texttt{derive\\_l1\\_dynamics.py}, ehhez a munkához írva). Éter $u=e^{-\\nu/2}\\sqrt{1+|w|^2}\\,\\partial_t+w$, ortonormált dőlés $w=\\epsilon[f(t,r)\\cos\\theta\\,e_r-g(t,r)\\sin\\theta\\,e_\\theta]$ a statikus ÁR-csillagon; $K=c_1T_1+c_2T_2+c_3T_3-c_4T_4$; Lagrange-sűrűség $-K\\sqrt{-g}/16\\pi$. Egzakt sympy-azonosságok: (D1) a szögintegrál után $K$ $\\epsilon^2$-es része időderiváltat csak $-c_{14}e^{-\\nu}(\\tfrac23\\dot f^2+\\tfrac43\\dot g^2)$ alakban tartalmaz, nincs $\\dot f\\dot g$, $\\dot f f'$ vagy giroszkopikus $f\\dot g-g\\dot f$ tag; (D2) statikus része tagonként egyezik a scan által használt v3 együtthatóval; (D3) a $\\tilde g=g+(1-e^{-2\\varphi})uu$ metrikán $v$ sebességgel mozgó folyadékelem másodrendű $O(\\varphi)$ energiája $-m\\varphi|w-v|^2+\\tfrac12 m\\varphi|v|^2-\\tfrac12m\\varphi\\,\\delta\\varphi^2$; (D4) a $\\delta\\varphi$ skalárperturbációnak nincs $w$-ben lineáris tagja. Ezért $T=\\tfrac12\\dot y^{T}M\\dot y\\propto c_{14}\\int\\mathrm{vol}\\,e^{-\\nu}(\\dot f^2+2\\dot g^2)dr$, ami $c_{14}>0$-ra pozitív, a potenciál pedig a scan $\\tfrac12y^{T}Hy$ kvadratikus alakja. A metrika és az anyag válasza a kis csatolásokban másodrendben lép be (az anyagi kereszttag, $-2m\\varphi\\,w\\cdot v$, giroszkopikus; hatását a 3.5 pont számolja).\n\n"
        "\\textbf{Módszerek.} (a) Spektrum: $Hv=\\omega^2Mv$ általánosított feladat (ugyanazok a végeselemek, mint a scanben); számlálás a $H-sM$ blokk-$LDL^{T}$ Sturm-sorozatával (Sylvester-tétel), sajátértékek felezéssel, sajátvektorok inverz iterációval. Sűrű ortogonális megoldót a rátákhoz nem használtunk: $H$ a fokozatos rácson sok nagyságrendet fog át, és a ráták méretű hamis értékeket adott. (b) Időtartomány: Newmark-féle átlaggyorsulás (implicit, másodrendű, energiamegtartó), sima véletlen kezdőadatból, a ráta $\\ln\\|y\\|$ utolsó 30\\,\\%%-ára illesztve, az egzakt $(1+\\sigma\\Delta t/2)/(1-\\sigma\\Delta t/2)$ erősítéssel korrigálva. (c) Független sajátértékek: az Euler--Lagrange-rendszer lövéses megoldása $C\\to C-\\omega^2m$-mel, negyedrendű Magnus-lépésekkel, súlyozott QR-ortonormálással, konjugált pontok számlálásával és a peremdetermináns Brent-gyökével; végeselem-mátrix nélkül. (d) Külső feltételek: Dirichlet (scan), Neumann (szabad vég), Robin (fluxus $=-(A/r)y$), Sommerfeld (fluxus $=-Z\\dot y-(A/r)y$, $Z=\\sqrt{Am}$), elnyelő réteg; a csillapított valós ráták a $H+sC+s^2M$ Sturm-számából.") + "\n")
    # 3 results
    T.append("\\section{%s}\n\\subsection{%s}\n" % (e("Results", "Eredmények"), e("Time evolution against the static spectrum", "Időfejlődés és statikus spektrum")) + e(
        "Table~1 lists the representative points (Dirichlet, $N=1200$, $r_{out}=10^5R$). For every point with a positive Sturm count the norm grows exponentially, and the corrected fit agrees with the static rate to at most $%s$ (relative), with observed time-step order %s--%s. For every point with count zero the norm stays bounded (largest late-time slope $%s$\\,s$^{-1}$, largest growth of $\\ln\\|y\\|$ over the run $%s$) and the discrete energy is conserved to $%s$ of its scale. The Sturm count equals the scan's dense count on all %d re-evaluated points when no threshold is applied." % (
            n(N["td_maxdev"], 2), f(N["td_order"][0], 3), f(N["td_order"][1], 3), n(N["td_stable_maxfit"], 2), f(N["td_stable_maxgrowth"], 2), n(N["td_emax"], 1), N["n_all"]),
        "Az 1. táblázat a reprezentatív pontokat sorolja fel (Dirichlet, $N=1200$, $r_{out}=10^5R$). Minden pozitív Sturm-számú pontnál a norma exponenciálisan nő, a korrigált illesztés legfeljebb $%s$ relatív eltéréssel egyezik a statikus rátával, a mért időlépés-rend %s--%s. Minden nulla Sturm-számú pontnál a norma korlátos marad (legnagyobb késői meredekség $%s$\\,s$^{-1}$, $\\ln\\|y\\|$ legnagyobb növekedése a futás alatt $%s$), a diszkrét energia a skálájának $%s$ részéig megmarad. Küszöb nélkül a Sturm-szám mind a %d újraszámolt ponton egyezik a scan sűrű számlálásával." % (
            n(N["td_maxdev"], 2), f(N["td_order"][0], 3), f(N["td_order"][1], 3), n(N["td_stable_maxfit"], 2), f(N["td_stable_maxgrowth"], 2), n(N["td_emax"], 1), N["n_all"])) + "\n")
    T.append(e("\\noindent Table 1. Growth rates, static and time domain (last column of the time-domain block: relative deviation for unstable points, late-time slope for stable points).",
               "\\noindent 1. táblázat. Növekedési ráták, statikus és időtartománybeli (az időtartomány oszlop: instabil pontoknál relatív eltérés, stabil pontoknál a késői meredekség).") + td_table(D, lang))
    T.append(fig("fig1_time_evolution", e("Time evolution of $\\ln\\|y\\|$; dashed: slope of the static rate.", "$\\ln\\|y\\|$ időfejlődése; szaggatott: a statikus ráta meredeksége.")))
    nH, nS = N["near"]["H4 1.4"], N["near"]["SLy 1.4"]; pH, pS = N["pole"]["H4 1.4"], N["pole"]["SLy 1.4"]
    T.append("\\subsection{%s}\n" % e("The threshold on the $c_1=10^{-5}$ row and the $\\hat\\alpha_2$ divergence", "A küszöb a $c_1=10^{-5}$ soron és a $\\hat\\alpha_2$-divergencia") + e(
        "The growth rate falls continuously to zero at the static threshold (Fig.~2). Thresholds where the count drops to zero, $N=1200/2400/4800$ and Richardson: H4 1.4: $%s$, $%s$, $%s$, $%s$; SLy 1.4: $%s$, $%s$, $%s$, $%s$ (SLy 1.4 also changes from 2 to 1 at $%s$). Near the threshold $\\sigma^2\\propto(c_2^{crit}-c_2)^{p}$ with $p=%s$ (H4) and $%s$ (SLy) measured between 0.1\\,\\%% and 5\\,\\%% below it; the mode spreads outward as it approaches the threshold (kinetic norm inside $2R$: @F2R0@\\,\\%% at $c_2=2.128\\times10^{-7}$, @F2R1@\\,\\%% at $2.2795\\times10^{-7}$ for H4, $N=1200$). There is no growth on the stable side. The scan's own $\\hat\\alpha_2$ evaluator diverges at the threshold of its profile solver ($N=1600$: H4 $%s$, SLy $%s$), as $|\\delta|^{-k}$ with $k=$ @KR@ (both stars, both sides; fitted from $|\\delta|=10^{-4}$ and $10^{-3}$), with the same (negative) sign on both sides for $|\\delta|\\le10^{-3}$, where $\\delta$ is the relative distance from the threshold. The sign changes lie next to the divergence on both sides:" % (
            n(cH["crit_1to0_N1200"], 5), n(cH["crit_1to0_N2400"], 5), n(cH["crit_1to0_N4800"], 5), n(cH["crit_1to0_richardson"], 5), n(cS["crit_1to0_N1200"], 5), n(cS["crit_1to0_N2400"], 5), n(cS["crit_1to0_N4800"], 5), n(cS["crit_1to0_richardson"], 5), n(cS["crit_2to1_richardson"], 5),
            f(nH["loglog_exponent"], 2), f(nS["loglog_exponent"], 2), n(pH["c2_crit_N1600"], 5), n(pS["c2_crit_N1600"], 5)),
        "A növekedési ráta a statikus küszöbnél folytonosan nullára csökken (2. ábra). A küszöbök, ahol a szám nullára esik, $N=1200/2400/4800$ és Richardson: H4 1,4: $%s$, $%s$, $%s$, $%s$; SLy 1,4: $%s$, $%s$, $%s$, $%s$ (SLy 1,4-nél 2-ről 1-re is vált: $%s$). A küszöb közelében $\\sigma^2\\propto(c_2^{krit}-c_2)^{p}$, $p=%s$ (H4) és $%s$ (SLy), 0,1--5\\,\\%%-kal a küszöb alatt mérve; a módus a küszöbhöz közeledve kifelé terjed (a kinetikus norma $2R$-en belüli része H4-re: @F2R0@\\,\\%% $c_2=2{,}128\\times10^{-7}$-nél, @F2R1@\\,\\%% $2{,}2795\\times10^{-7}$-nél, $N=1200$). A stabil oldalon nincs növekedés. A scan saját $\\hat\\alpha_2$-kiértékelője a profilmegoldó küszöbénél divergál ($N=1600$: H4 $%s$, SLy $%s$), $|\\delta|^{-k}$ szerint, $k=$ @KR@ (mindkét csillag, mindkét oldal; $|\\delta|=10^{-4}$ és $10^{-3}$ alapján illesztve), $|\\delta|\\le10^{-3}$-nál mindkét oldalon azonos (negatív) előjellel, ahol $\\delta$ a küszöbtől mért relatív távolság. Az előjelváltások a divergencia mellett, mindkét oldalon vannak:" % (
            n(cH["crit_1to0_N1200"], 5), n(cH["crit_1to0_N2400"], 5), n(cH["crit_1to0_N4800"], 5), n(cH["crit_1to0_richardson"], 5), n(cS["crit_1to0_N1200"], 5), n(cS["crit_1to0_N2400"], 5), n(cS["crit_1to0_N4800"], 5), n(cS["crit_1to0_richardson"], 5), n(cS["crit_2to1_richardson"], 5),
            f(nH["loglog_exponent"], 2), f(nS["loglog_exponent"], 2), n(pH["c2_crit_N1600"], 5), n(pS["c2_crit_N1600"], 5))) + "\n")
    rowsz = []
    for st, z in (("H4 1.4", zH), ("SLy 1.4", zS)):
        for side in ("unstable_side", "stable_side"):
            q = z[side]
            rowsz.append("%s & %s & $%s$ & $%s$ & %d/%d & %s & $%s$ & %s\\\\" % (st.replace(".", "," if lang == "HU" else "."), e("unstable" if side == "unstable_side" else "stable", "instabil" if side == "unstable_side" else "stabil"),
                         n(q["c2_root"], 6), n(q["delta_rel_crit"], 2), q["n0_N1600"], q["n0_N2400"], ("$" + n(q["sigma_per_s_N2400"], 3) + "$") if q["sigma_per_s_N2400"] > 0 else "0", n(q["window_rel"], 2), f(q["profile_max_abs"], 0)))
    T.append("\\begin{center}\\resizebox{\\textwidth}{!}{\\begin{tabular}{llllllll}\\toprule " + e("Star & side & $c_2$ at $\\hat\\alpha_2=0$ & $\\delta$ & count N1600/2400 & $\\sigma$ [s$^{-1}$] & window width / $c_2$ & max $|W|$\\\\",
             "Csillag & oldal & $c_2$, ahol $\\hat\\alpha_2=0$ & $\\delta$ & szám N1600/2400 & $\\sigma$ [s$^{-1}$] & ablakszélesség / $c_2$ & max $|W|$\\\\") + "\\midrule\n" + "\n".join(rowsz) + "\n\\bottomrule\\end{tabular}}\\end{center}\n")
    T.append(e("So on this row $\\hat\\alpha_2$ does vanish on statically and dynamically stable stars, at $\\delta=$ @DRT@, contrary to the scan's statement that the true zeros lie only on unstable stars. The window $|\\hat\\alpha_2|\\le1.6\\times10^{-9}$ is @WR@ of $c_2$ wide, and there the dipole profile $W$ (asymptotically 1) reaches @PR@, so the $O(w^2)$ truncation behind $\\hat\\alpha_2$ is stretched far beyond its checked range; this zero is therefore conditional on higher orders in $w$, on $O(\\Omega^4)$ and on the profile discretisation, and it is not a rescue.\n",
               "Ezen a soron tehát $\\hat\\alpha_2$ statikusan és dinamikusan stabil csillagon is nullára megy, $\\delta=$ @DRT@-nál, ellentétben a scan azon állításával, hogy valódi zérushely csak instabil csillagon van. A $|\\hat\\alpha_2|\\le1{,}6\\times10^{-9}$ ablak $c_2$-nek @WR@ része, és ott a $W$ dipólprofil (aszimptotikusan 1) @PR@-ig nő, így a $\\hat\\alpha_2$ mögötti $O(w^2)$ csonkítás messze az ellenőrzött tartományán túl van; ez a zérushely ezért a $w$ magasabb rendjeitől, az $O(\\Omega^4)$ tagtól és a profil diszkretizációjától függ, és nem mentőöv.\n"))
    T.append(fig("fig2_row_growth", e("Growth rate along the row; dotted: static thresholds (Richardson); stars: the scan's zeros; dash-dotted: zeros next to the divergence.", "Növekedési ráta a sor mentén; pontozott: statikus küszöbök (Richardson); csillag: a scan zérushelyei; pont-vonal: zérushelyek a divergencia mellett.")))
    T.append("\\subsection{%s}\n" % e("Outer boundary condition", "Külső peremfeltétel") + e(
        "With the interior grid fixed (@NIN@ nodes inside the star), the growth rates of six points change by at most $%s$ (relative) between Dirichlet, Neumann, Robin and Sommerfeld conditions and $r_{out}=10^4$--$10^7R$; at $r_{out}=10^3R$ the largest change is $%s$ (the near-threshold mode reaches that far). The absorbing layer and the Sommerfeld condition give real growth rates equal to the undamped ones to $%s$, and their time-domain fits agree to $%s$. The only boundary effect is an extra negative mode with the Neumann condition, present at %d of %d scan points: the uniform aether flow relative to the star (the moving-star configuration) becomes a free degree of freedom; its rate scales as $r_{out}^{%s}$ (expected $-3/2$: energy fixed, inertia $\\propto r_{out}^3$), from $%s$ to $%s$\\,s$^{-1}$ for $r_{out}=10^3$--$10^7R$ at the stable H4 point, so it is an artefact of the finite box. Dirichlet, Robin and Sommerfeld do not have it. In the time-domain runs with larger $r_{out}$ (\\texttt{time\\_domain\\_bc.json}) the total node count grows and the interior is resolved differently; this changes the rates by up to @BCD@ for the converged points and by up to @HBCD@ for the three points of Sec.~3.6, i.e. by the discretisation error, not by the boundary." % (
            n(N["rout_maxdev_ge1e4"], 1), n(N["rout_maxdev_1e3"], 1), n(N["damped_maxdev"], 1), n(N["damped_fit_dev"], 1), N["neu_extra"], N["n_main"], f(N["neu_slope"], 3), n(N["neu_mode"]["3"], 2), n(N["neu_mode"]["7"], 2)),
        "Rögzített belső ráccsal (@NIN@ csomópont a csillagban) hat pont növekedési rátája legfeljebb $%s$ relatív mértékben változik a Dirichlet-, Neumann-, Robin- és Sommerfeld-feltétel, valamint $r_{out}=10^4$--$10^7R$ között; $r_{out}=10^3R$-nél a legnagyobb változás $%s$ (a küszöb közeli módus eddig ér). Az elnyelő réteg és a Sommerfeld-feltétel valós növekedési rátái $%s$ pontossággal egyeznek a csillapítatlanokkal, időtartománybeli illesztésük $%s$-ig egyezik. Az egyetlen pereffektus egy többlet negatív módus Neumann-feltétellel, a %d scan-pontból %d-n: az éter csillaghoz viszonyított egyenletes áramlása (a mozgó csillag konfiguráció) szabad szabadsági fokká válik; rátája $r_{out}^{%s}$ szerint skálázik (várt: $-3/2$, rögzített energia, $\\propto r_{out}^3$ tehetetlenség), a stabil H4 ponton $%s$-tól $%s$\\,s$^{-1}$-ig $r_{out}=10^3$--$10^7R$ között, tehát a véges doboz műterméke. Dirichlet-, Robin- és Sommerfeld-feltétellel nincs ilyen módus. A nagyobb $r_{out}$-ú időtartománybeli futásokban (\\texttt{time\\_domain\\_bc.json}) a csomópontszám nő és a belső tartomány felbontása változik; ez a konvergált pontoknál legfeljebb @BCD@, a 3.6 pont három pontjánál legfeljebb @HBCD@ eltérést okoz, vagyis a diszkretizációs hibát méri, nem a perem hatását." % (
            n(N["rout_maxdev_ge1e4"], 1), n(N["rout_maxdev_1e3"], 1), n(N["damped_maxdev"], 1), n(N["damped_fit_dev"], 1), N["n_main"], N["neu_extra"], f(N["neu_slope"], 3), n(N["neu_mode"]["3"], 2), n(N["neu_mode"]["7"], 2))) + "\n")
    T.append(fig("fig4_boundary", e("Left: growth rate vs $r_{out}$ for four outer conditions, interior grid fixed. Right: the Neumann-only boundary mode.", "Bal: növekedési ráta $r_{out}$ függvényében négy külső feltétellel, rögzített belső ráccsal. Jobb: a csak Neumann-feltétellel létező peremmódus.")))
    T.append("\\subsection{%s}\n" % e("Convergence and the independent eigenvalue check", "Konvergencia és független sajátérték-ellenőrzés") + e(
        "Table~2 gives $\\omega^2$ [km$^{-2}$] for $N=600$--$4800$ with Richardson extrapolation (observed order $p$) and the shooting value (no finite elements; step sizes $4\\times10^4$, $8\\times10^4$, $1.6\\times10^5$ agree to $%s$). Where the order is close to 2, Richardson and shooting agree to %s. The scan's $N=1200$ underestimates $|\\omega^2|$ by @UNDER@\\,\\%% (H4, $c_2=2.128\\times10^{-7}$ and, nearer the threshold, $2.2795\\times10^{-7}$). The conjugate-point counts of the shooting equal the finite-element counts at all shot points.",
        "A 2. táblázat $\\omega^2$-et [km$^{-2}$] adja $N=600$--$4800$-ra Richardson-extrapolációval (mért rend $p$) és a lövéses értékkel (végeselem nélkül; a $4\\times10^4$, $8\\times10^4$, $1{,}6\\times10^5$ lépésszám $%s$-ig egyezik). Ahol a rend 2 közeli, Richardson és lövés %s-ig egyezik. A scan $N=1200$-as rácsa $|\\omega^2|$-et @UNDER@\\,\\%%-kal alábecsüli (H4, $c_2=2{,}128\\times10^{-7}$ és a küszöbhöz közelebbi $2{,}2795\\times10^{-7}$). A lövés konjugáltpont-számai minden számolt ponton egyeznek a végeselemes számokkal.") % (
            n(N["shoot_spread"], 1), ", ".join("$" + n(x, 1) + "$" for x in N["shoot_dev_rich"])) + "\n")
    T.append(e("\\noindent Table 2. Grid convergence of $\\omega^2_{\\min}$ (km$^{-2}$).", "\\noindent 2. táblázat. $\\omega^2_{\\min}$ rácskonvergenciája (km$^{-2}$).") + conv_table(D, lang))
    hidtxt = "; ".join("%s %s, $c_1=%s$, $c_{14}=%s$, $c_2=%s$" % (q["eos"], fx(q["M"], 1, lang), n(q["c1"], 1), n(q["c14"], 1), n(q["c2"], 2)) for q in hid)
    T.append(e("For the @NH@ points of Sec.~3.6 ($c_{14}/c_1\\le2\\times10^{-4}$) the finite elements do not converge: count 0 at $N=600$, count 1 from $N=1200$ on with $|\\omega^2|$ still growing at $N=4800$ (order @HORD@), and the kinetic distribution of the mode still shifts with $N$ (fraction inside $2R$ at $N=2400$ / $4800$: @HFR@). The sign of the count is stable for $N\\ge1200$, $r_{out}=10^6R$, Robin and redistributed grids, but the finite-element rate is not converged. The shooting method, which has no finite-element grid, gives @HSH_EN@; this is the near-cancellation regime that v3 \\texttt{stab.py} already documents for small $c_{14}/c_1$.\n",
               "A 3.6 pont @NH@ pontjánál ($c_{14}/c_1\\le2\\times10^{-4}$) a végeselemes eredmény nem konvergál: $N=600$-nál a szám 0, $N=1200$-tól 1, $|\\omega^2|$ $N=4800$-nál is nő (rend @HORD@), és a módus kinetikus eloszlása $N$-nel még változik (a $2R$-en belüli rész $N=2400$ / $4800$-nál: @HFR@). A szám előjele $N\\ge1200$-ra, $r_{out}=10^6R$-re, Robin-feltételre és átrendezett rácsra stabil, a végeselemes ráta viszont nem konvergált. A végeselem-rács nélküli lövéses módszer eredménye: @HSH_HU@; ez az a közel-kioltásos tartomány, amelyet a v3 \\texttt{stab.py} kis $c_{14}/c_1$-re már dokumentál.\n"))
    T.append(fig("fig3_convergence", e("Left: relative deviation of the finite-element $\\omega^2$ from the shooting value. Right: time-step error of the raw Newmark fit.", "Bal: a végeselemes $\\omega^2$ relatív eltérése a lövéses értéktől. Jobb: a nyers Newmark-illesztés időlépés-hibája.")))
    T.append(fig("fig6_mode_profiles", e("Radial profiles of the unstable mode ($f$ solid, $g$ dashed).", "Az instabil módus radiális profiljai ($f$ folytonos, $g$ szaggatott).")))
    T.append("\\subsection{%s}\n" % e("Matter response", "Az anyag válasza") + e(
        "With the gyroscopic cross term $-2m\\varphi\\,w\\cdot v$ and a model fluid (inertia $(\\varepsilon+p)e^{-\\nu}$, restoring frequency $\\Omega_f=0$--$1$\\,km$^{-1}$; the true $\\ell=1$ fluid operator is not built) the real growth rate solves $\\det T(s)=0$, $T(s)=H+s^2M+s^2K^{T}(s^2M_m+V_m)^{-1}K$. The largest relative shift over four points and all $\\Omega_f$ is $%s$ (first order in $K^2$; a direct bisection agrees to $%s$ for boosts of $K$ up to 10, and the shift scales as $K^2$). $\\varphi\\le%s$ in the stars. At a stable point $T(s)$ has no negative eigenvalue for any tested $s$, as required: with $H>0$ the energy is positive and gyroscopic forces do no work. With an odd Morse index the instability cannot be removed by any gyroscopic coupling (Kelvin--Tait--Chetaev); with an even index a strong coupling could in principle do it, but here the coupling is of order $\\varphi\\sim10^{-6}$ and the computed shifts are of order $10^{-5}$.",
        "A $-2m\\varphi\\,w\\cdot v$ giroszkopikus kereszttaggal és egy modellfolyadékkal (tehetetlenség $(\\varepsilon+p)e^{-\\nu}$, visszatérítő frekvencia $\\Omega_f=0$--$1$\\,km$^{-1}$; a valódi $\\ell=1$ folyadékoperátort nem építjük fel) a valós növekedési ráta a $\\det T(s)=0$ egyenletből adódik, $T(s)=H+s^2M+s^2K^{T}(s^2M_m+V_m)^{-1}K$. A legnagyobb relatív eltolódás négy ponton és minden $\\Omega_f$-re $%s$ ($K^2$-ben elsőrendű; a közvetlen felezés $K$ legfeljebb 10-szeres felnagyításáig $%s$-ig egyezik, és az eltolódás $K^2$ szerint skálázik). A csillagokban $\\varphi\\le%s$. Stabil ponton $T(s)$-nek egyetlen vizsgált $s$-re sincs negatív sajátértéke, ahogy kell: $H>0$ mellett az energia pozitív, a giroszkopikus erők nem végeznek munkát. Páratlan Morse-indexnél az instabilitást semmilyen giroszkopikus csatolás nem szünteti meg (Kelvin--Tait--Csetajev); páros indexnél erős csatolás elvben megtehetné, itt azonban a csatolás $\\varphi\\sim10^{-6}$ rendű, a számolt eltolódások $10^{-5}$ rendűek.") % (
            n(N["cm_maxrel"], 2), n(N["cm_dir_dev"], 1), n(N["cm_phi"], 2)) + "\n")
    T.append("\\subsection{%s}\n" % e("Re-classification of the scan points", "A scan-pontok újrabesorolása") + e(
        "All %d scan points (@NMAIN@ grid, @NFINE@ fine, @NREF@ refinement) were re-evaluated. Without a threshold the Sturm count equals the dense count everywhere. Of the @NSC@ points the scan called stable, %d have one negative mode at $N=1200$ and $N=2400$, at $r_{out}=10^6R$ and with a Robin condition, and grow in the time domain: %s. Their Jacobi-scaled eigenvalues (@HIDT@) were above the scan's threshold $-10^{-9}$. Their $\\hat\\alpha_2$ values are @HIDA@, far from the bound, so removing them from the stable set does not touch the scan's conclusion. All points the scan called unstable are unstable (positive count, growth). The smallest stable $|\\hat\\alpha_2|$ remains $%s$ (%s %s, $c_1=%s$, $c_{14}=%s$), @RATIO@ times the bound." % (
            N["n_all"], len(hid), hidtxt, n(abs(ms["total"]), 3), ms["eos"], f(ms["M"], 1), n(ms["c1"], 1), n(ms["c14"], 1)),
        "Mind a %d scan-pontot újraszámoltuk (@NMAIN@ rács, @NFINE@ finom, @NREF@ finomítás). Küszöb nélkül a Sturm-szám mindenütt egyezik a sűrű számlálással. A scan által stabilnak nevezett @NSC@ pontból %d-nak $N=1200$-nál és $N=2400$-nál, $r_{out}=10^6R$-nél és Robin-feltétellel is egy negatív módusa van, és az időtartományban nő: %s. Jacobi-skálázott sajátértékük (@HIDT@) a scan $-10^{-9}$-es küszöbe felett volt. $\\hat\\alpha_2$ értékük @HIDA@, messze a korláttól, így a stabil halmazból való kivételük a scan következtetését nem érinti. Minden pont, amelyet a scan instabilnak nevezett, instabil (pozitív szám, növekedés). A legkisebb stabil $|\\hat\\alpha_2|$ továbbra is $%s$ (%s %s, $c_1=%s$, $c_{14}=%s$), a korlát @RATIO@-szerese." % (
            N["n_all"], len(hid), hidtxt, n(abs(ms["total"]), 3), ms["eos"], f(ms["M"], 1), n(ms["c1"], 1), n(ms["c14"], 1))) + "\n")
    T.append(fig("fig5_reclassification", e("Scan points: the scan's lowest Jacobi-scaled eigenvalue against the growth rate; dotted: the scan's threshold.", "Scan-pontok: a scan legkisebb Jacobi-skálázott sajátértéke és a növekedési ráta; pontozott: a scan küszöbe.")))
    T.append("\\subsection{%s}\n" % e("Constraints, gauge and zero modes", "Kényszerek, mérték és zérusmódusok") + e(
        "A static negative mode alone does not prove growth, so the dynamical problem was checked for constraint-violating, gauge and zero modes (\\texttt{constraints.py}). (i) \\emph{Unit norm.} $u\\cdot u=-1$ is solved exactly by $u=e^{-\\nu/2}\\sqrt{1+|w|^2}\\,\\partial_t+w$ in both the static operator and the evolution; at linear order $u_0\\cdot\\delta u=0$ identically. Rebuilding the nonlinear $u$ from the evolving $(f,g)$ at amplitude $10^{-3}$, $|g(u,u)+1|\\le%s$ in all %d monitored runs (Dirichlet, Robin, Sommerfeld; $N=1200$, $2400$; $\\Delta t$, $\\Delta t/2$): round-off, independent of resolution, so no unit-norm violation can grow. The discrete energy changes by at most $%s$ of its scale. (ii) \\emph{Same and varied boundary conditions.} The evolution uses the static operator with its outer Dirichlet condition and, separately, Robin, Sommerfeld, Neumann and an absorbing layer (Sec.~3.3); the rates agree with the static ones to $%s$, and at the end of every unstable run the solution lies on the static negative eigenvector (normalised projection $\\ge%s$). (iii) \\emph{Gauge.} With the metric frozen ($h=0$) a gauge transformation must keep $h=0$, so its generator must be a Killing vector. Solving the Killing equations for a general polar $\\ell=1$ vector (sympy) leaves only $\\xi=0$ unless $r\\lambda'/2=e^{\\lambda}-1$, i.e. $m'=3m/r$; in the vacuum exterior this quantity equals $3M/(2M-r)\\neq0$. Hence no polar $\\ell=1$ tilt is pure gauge in this system. (A spatial $\\xi$ changes the tilt only through $\\delta w^i=-u^t\\partial_t\\xi^i$, which needs a time-dependent $\\xi$ and therefore a nonzero $h_{ti}$.) (iv) \\emph{Translation and boost.} A static translation generates no tilt (the same Lie derivative has no spatial part for $\\partial_t\\xi=0$). The boost, i.e. the star moving through the aether, is the uniform relative flow $f=g=\\mathrm{const}$. With the Neumann condition it appears as a mode with $\\omega^2=%s\\to%s$\\,km$^{-2}$ for $r_{out}=10^4\\to10^7R$ ($\\propto r_{out}^{-3}$) and overlap $\\ge%s$ with the uniform flow; Dirichlet removes it (the lowest Dirichlet eigenvalue of the stable point, $%s\\to%s$, scales as $r_{out}^{-2}$, a box level). The growing modes have overlap $\\le%s$ with the uniform flow at $r_{out}=10^4R$ and $\\le%s$ at $10^7R$ (falling as $r_{out}^{-3/2}$), and $\\omega^2$ independent of $r_{out}$; at the end of the time evolutions the overlap is $\\le%s$. In the matter model with zero restoring force ($\\Omega_f=0$, free fluid translation) the rate shifts by at most $%s$. So the growing solution is neither gauge nor the translation or boost zero mode. @MCV_EN@" % (
            n(N["c_unit"], 1), N["c_nrun"], n(N["c_en"], 1), n(N["c_rate"], 1), "1-" + n(max(1 - N["c_proj"], 1e-16), 1), n(N["c_neu_w"][0], 2), n(N["c_neu_w"][1], 2), n(N["c_neu_ov"], 3) if N["c_neu_ov"] < 0.9995 else "0.999",
            n(N["c_dir_w"][0], 2), n(N["c_dir_w"][1], 2), n(N["c_ov4"], 1), n(N["c_ov7"], 1), n(N["c_ovU"], 1), n(N["c_cm0"], 1)),
        "A statikus negatív módus egymagában nem bizonyít növekedést, ezért a dinamikai feladatot kényszersértő, mérték- és zérusmódusokra is ellenőriztük (\\texttt{constraints.py}). (i) \\emph{Egységnorma.} Az $u\\cdot u=-1$ feltételt az $u=e^{-\\nu/2}\\sqrt{1+|w|^2}\\,\\partial_t+w$ alak egzaktul kielégíti a statikus operátorban és az időfejlődésben is; lineáris rendben $u_0\\cdot\\delta u=0$ azonosan. A fejlődő $(f,g)$-ből $10^{-3}$ amplitúdóval visszaépített nemlineáris $u$-ra $|g(u,u)+1|\\le%s$ mind a %d monitorozott futásban (Dirichlet, Robin, Sommerfeld; $N=1200$, $2400$; $\\Delta t$, $\\Delta t/2$): kerekítési szint, a felbontástól független, tehát egységnorma-sértés nem nőhet. A diszkrét energia legfeljebb a skálája $%s$ részével változik. (ii) \\emph{Azonos és változtatott peremfeltételek.} Az időfejlődés a statikus operátort használja annak külső Dirichlet-feltételével, külön Robin-, Sommerfeld-, Neumann-feltétellel és elnyelő réteggel is (3.3 pont); a ráták $%s$ pontossággal egyeznek a statikusakkal, és minden instabil futás végén a megoldás a statikus negatív sajátvektoron fekszik (normált vetület $\\ge%s$). (iii) \\emph{Mérték.} Rögzített metrikánál ($h=0$) egy mértéktranszformációnak meg kell őriznie $h=0$-t, tehát generátora Killing-vektor. A Killing-egyenletek általános poláris $\\ell=1$ vektorra (sympy) csak $\\xi=0$-t engednek, hacsak nem $r\\lambda'/2=e^{\\lambda}-1$, azaz $m'=3m/r$; a vákuumkülsőben ez a mennyiség $3M/(2M-r)\\neq0$. Ebben a rendszerben tehát egyetlen poláris $\\ell=1$ dőlés sem tiszta mérték. (Térszerű $\\xi$ a dőlést csak $\\delta w^i=-u^t\\partial_t\\xi^i$ révén változtatja, ehhez időfüggő $\\xi$ és így nemnulla $h_{ti}$ kell.) (iv) \\emph{Eltolás és boost.} A statikus eltolás nem kelt dőlést (ugyanannak a Lie-deriváltnak $\\partial_t\\xi=0$-nál nincs térszerű része). A boost, vagyis az éterben mozgó csillag, az egyenletes relatív áramlás, $f=g=\\mathrm{const}$. Neumann-feltétellel ez módusként jelenik meg: $\\omega^2=%s\\to%s$\\,km$^{-2}$ $r_{out}=10^4\\to10^7R$ között ($\\propto r_{out}^{-3}$), az egyenletes áramlással vett átfedése $\\ge%s$; Dirichlet-feltétel eltávolítja (a stabil pont legalsó Dirichlet-sajátértéke, $%s\\to%s$, $r_{out}^{-2}$ szerint skálázik: dobozszint). A növekvő módusok átfedése az egyenletes áramlással $r_{out}=10^4R$-nél $\\le%s$, $10^7R$-nél $\\le%s$ ($r_{out}^{-3/2}$ szerint csökken), $\\omega^2$ pedig független $r_{out}$-tól; az időfejlődések végén az átfedés $\\le%s$. A nulla visszatérítő erejű anyagmodellben ($\\Omega_f=0$, szabad folyadékeltolás) a ráta legfeljebb $%s$ relatív mértékben tolódik el. A növekvő megoldás tehát nem mérték, és nem az eltolási vagy boost-zérusmódus. @MCV_HU@" % (
            n(N["c_unit"], 1), N["c_nrun"], n(N["c_en"], 1), n(N["c_rate"], 1), "1-" + n(max(1 - N["c_proj"], 1e-16), 1), n(N["c_neu_w"][0], 2), n(N["c_neu_w"][1], 2), n(N["c_neu_ov"], 3) if N["c_neu_ov"] < 0.9995 else "0{,}999",
            n(N["c_dir_w"][0], 2), n(N["c_dir_w"][1], 2), n(N["c_ov4"], 1), n(N["c_ov7"], 1), n(N["c_ovU"], 1), n(N["c_cm0"], 1))) + "\n")
    T.append("\\subsection{%s}\n" % e("Additional controls", "További ellenőrzések") + e("@XC_EN@", "@XC_HU@") + "\n")
    T.append(fig("fig7_metric_coupling", e("Metric-coupled $\\ell=1$ system, re-classified points: relative shift of $\\omega^2$ caused by the metric (left) and the least-squares constraint residual (right) against the number of elements.", "Metrikával csatolt $\\ell=1$ rendszer, újrabesorolt pontok: a metrika okozta relatív $\\omega^2$-eltolás (bal) és a legkisebb négyzetes kényszermaradék (jobb) az elemszám függvényében.")))
    T.append(fig("fig8_constraint_convergence", e("Gate 2: constraint violation of the metric-coupled system against $N$ for SLy 1.4, $c_1=10^{-2}$ ($r_{out}=10^4R$), sourced by the finite-element eigenvector and by the shooting profile (cubic spline; with the shooting ODE's own derivatives; linear interpolation; and at the root of another step count, the cause of the earlier large values).", "2. kapu: a metrikával csatolt rendszer kényszersértése $N$ függvényében, SLy 1,4, $c_1=10^{-2}$ ($r_{out}=10^4R$), végeselemes sajátvektorral és lövéses profillal forrásolva (köbös spline; a lövési ODE saját deriváltjaival; lineáris interpolációval; illetve más lépésszám gyökénél, ez okozta a korábbi nagy értékeket).")))
    T.append("\\section{%s}\n\\begin{itemize}\n" % e("Conclusion (narrow)", "Következtetés (szűken)") + "\n".join("\\item " + x for x in e([
        "The static negative $\\ell=1$ mode is a real dynamical instability of the linearised aether-tilt system (frozen GR background, linear order in the couplings): growth appears exactly where the Sturm count is positive, with $\\sigma=\\sqrt{-\\omega^2_{\\min}}$, and nowhere else. It is not an artefact of the outer Dirichlet condition, not a unit-norm violation, not pure gauge and not the translation or boost mode (Sec.~3.7)@MCC_EN@",
        "Typical growth times are microseconds to milliseconds (e.g. $1/\\sigma=@TAU@\\,\\mu$s for H4 1.4 at $c_2=2.128\\times10^{-7}$); such stars cannot exist in these configurations.",
        "@NH@ scan points move from stable to unstable (threshold artefact). No point moves the other way.",
        "On the $c_1=10^{-5}$ row the $\\hat\\alpha_2$ divergence sits at the threshold, and zeros exist on both sides of it, also on stable stars, in windows @WR@ (relative) wide where the $O(w^2)$ expansion is stretched ($|W|=$ @PR@). The scan's statement 'true zeros only on unstable stars' does not hold there; these zeros are conditional, not a rescue.",
        "The scan's conclusion stands: no statically and dynamically stable grid point reaches $|\\hat\\alpha_2|\\le1.6\\times10^{-9}$ at leading order in $\\Omega^2$; the smallest stable grid value is $%s$. Because $O(\\Omega^4)$ is not computed (and $\\Omega/\\Omega_K$ is not small for the fastest pulsars), every near-bound or near-zero verdict stays conditional." % n(abs(ms["total"]), 3)],
        ["A statikus negatív $\\ell=1$ módus a linearizált éterdőlés-rendszer (rögzített ÁR-háttér, a csatolásokban lineáris rend) valódi dinamikus instabilitása: növekedés pontosan ott van, ahol a Sturm-szám pozitív, $\\sigma=\\sqrt{-\\omega^2_{\\min}}$ rátával, máshol nincs. Nem a külső Dirichlet-feltétel műterméke, nem egységnorma-sértés, nem tiszta mérték, és nem az eltolási vagy boost-módus (3.7 pont)@MCC_HU@",
         "A tipikus növekedési idők mikroszekundumtól ezredmásodpercig terjednek (pl. $1/\\sigma=@TAU@\\,\\mu$s H4 1,4-re $c_2=2{,}128\\times10^{-7}$-nél); ilyen konfigurációban csillag nem létezhet.",
         "@NH@ scan-pont stabilból instabilba kerül (küszöb-műtermék). Fordított irányban egyetlen pont sem mozdul.",
         "A $c_1=10^{-5}$ soron a $\\hat\\alpha_2$-divergencia a küszöbnél van, és mindkét oldalán vannak zérushelyek, stabil csillagon is, @WR@ (relatív) széles ablakokban, ahol az $O(w^2)$ sorfejtés túlfeszített ($|W|=$ @PR@). A scan 'valódi zérushely csak instabil csillagon' állítása ott nem áll; ezek a zérushelyek feltételesek, nem mentőövek.",
         "A scan következtetése áll: egyetlen statikusan és dinamikusan stabil rácspont sem éri el a $|\\hat\\alpha_2|\\le1{,}6\\times10^{-9}$ értéket $\\Omega^2$-ben vezető rendben; a legkisebb stabil rácsérték $%s$. Mivel az $O(\\Omega^4)$ tag nincs kiszámítva (és $\\Omega/\\Omega_K$ a leggyorsabb pulzároknál nem kicsi), minden korlát közeli vagy zérus közeli ítélet feltételes marad." % n(abs(ms["total"]), 3)])) + "\n\\end{itemize}\n")
    T.append("\\section{%s}\n\\begin{itemize}\n" % e("Credibility gaps and open items", "Hitelességi hiányok és nyitott pontok") + "\n".join("\\item " + x for x in e([
        "Independent validation: the kinetic term, the decoupling of the scalar and the matter structure were derived independently; the static operator (the scan's) and its symbolic coefficients come from the same v3 code base, checked against a fresh derivation (D2) but not re-implemented by another person.",
        "@MCG_EN@",
        "@MCF_EN@",
        "@MCR_EN@",
        "The zeros next to the divergence depend on the $O(w^2)$ truncation, on $O(\\Omega^4)$ and on the profile discretisation; they were located with the scan's own evaluator only.",
        "$O(\\Omega^4)$ is not computed; aether--CMB frame alignment in TAL cosmology not shown; only $\\ell=1$ polar perturbations were studied; stars: SLy 1.4, H4 1.4 and, at the re-evaluated scan points, SLy 2.0."],
        ["Független validálás: a kinetikus tagot, a skalár lecsatolódását és az anyagi szerkezetet függetlenül vezettük le; a statikus operátor (a scané) és szimbolikus együtthatói ugyanabból a v3 kódbázisból származnak, egy új levezetéssel ellenőrizve (D2), de nem egy másik személy implementálta újra.",
         "@MCG_HU@",
         "@MCF_HU@",
         "@MCR_HU@",
         "A divergencia melletti zérushelyek az $O(w^2)$ csonkítástól, az $O(\\Omega^4)$ tagtól és a profil diszkretizációjától függenek; csak a scan saját kiértékelőjével kerestük meg őket.",
         "Az $O(\\Omega^4)$ tag nincs kiszámítva; az éter és a CMB-keret egybeesése a TAL kozmológiában nincs megmutatva; csak $\\ell=1$ poláris perturbációkat vizsgáltunk; csillagok: SLy 1,4, H4 1,4, az újraszámolt scan-pontokon SLy 2,0 is."])) + "\n\\end{itemize}\n")
    T.append("\\section{%s}\n" % e("Reproduction", "Reprodukálás") + e(
        "Python 3 with numpy, scipy, sympy, matplotlib (see \\texttt{ENVIRONMENT.txt}). Version v6 (18 December 2026) bundles the read-only v3 and aether-scan subsets under \\texttt{inputs/} (fixing v5, DOI 10.5281/zenodo.25285887, with zero changes to physics numbers or verdicts) and removes all hardcoded workspace paths. \\texttt{cd scripts; python3 run\\_checks.py} runs all 29 \\texttt{-{}-check} modes standalone (results in \\texttt{results/checks.json}); \\texttt{sha256sum -c SHA256SUMS.txt}.",
        "Python 3 (numpy, scipy, sympy, matplotlib; lásd \\texttt{ENVIRONMENT.txt}). A v6 változat (2026.\\ december 18.) a csak olvasható v3 és éter-scan részhalmazokat az \\texttt{inputs/} mappában mellékeli (a v5, DOI 10.5281/zenodo.25285887 újrafuttathatósági javítása, a fizikai számok és ítéletek változtatása nélkül), és eltávolít minden beégetett munkakönyvtár-útvonalat. \\texttt{cd scripts; python3 run\\_checks.py} mind a 29 \\texttt{-{}-check} módot önállóan lefuttatja (eredmény: \\texttt{results/checks.json}); \\texttt{sha256sum -c SHA256SUMS.txt}.") + "\n")
    T.append("\\section{%s}\n{\\small\\begin{itemize}\n" % e("References", "Hivatkozások") + "\n".join("\\item " + x for x in [
        "D. Szabolcsi, TAL neutron-star $\\sigma'$ / Route 2 study v3, Zenodo, DOI 10.5281/zenodo.25229897.",
        "T. Jacobson, D. Mattingly, Einstein-aether waves, Phys. Rev. D 70, 024003 (2004), arXiv:gr-qc/0402005.",
        "T. Jacobson, Einstein-aether gravity: a status report, arXiv:0801.1547.",
        "L. Shao et al., A new limit on local Lorentz invariance violation of gravity from solitary pulsars, Class. Quantum Grav. 30, 165019 (2013), arXiv:1307.2552.",
        "N. M. Newmark, A method of computation for structural dynamics, J. Eng. Mech. Div. ASCE 85(3), 67--94 (1959), doi:10.1061/JMCEA3.0000098.",
        "S. Blanes, F. Casas, J. A. Oteo, J. Ros, The Magnus expansion and some of its applications, Phys. Rep. 470, 151 (2009), arXiv:0810.5488.",
        "O. N. Kirillov, Nonconservative Stability Problems of Modern Physics, De Gruyter (2013), doi:10.1515/9783110270433."]) + "\n\\end{itemize}}\n")
    T.append("\\vspace{6pt}\\noindent " + e("Signed: David Szabolcsi (ORCID: 0009-0005-6300-074X)", "Aláírás: Szabolcsi Dávid (ORCID: 0009-0005-6300-074X)") + "\\\\\n{\\scriptsize " + LIC[lang] + "}\n\\end{document}\n")
    def hsh(lg):
        out = []
        for q in hid:
            m = [o for o in D["shoot"].values() if o["eos"] == q["eos"] and abs(o["c1"] / q["c1"] - 1) < 1e-6 and abs(o["c14"] / q["c14"] - 1) < 1e-6 and abs(o["c2"] / q["c2"] - 1) < 1e-5]
            nm = "%s %s, $c_1=%s$" % (q["eos"], fx(q["M"], 1, lg), num(q["c1"], 1, lg))
            if m and m[0].get("omega2_160000"):
                w = m[0]["omega2_160000"][0]
                out.append(nm + ": $\\omega^2=%s$\\,km$^{-2}$, $\\sigma=%s$\\,s$^{-1}$" % (num(w, 4, lg), num(math.sqrt(-w) * CKM, 3, lg)))
            elif q["eos"] == "SLy" and abs(q["c1"] / 1e-2 - 1) < 1e-6 and "SLy_c1=1e-2_rout1e4" in D["dm"]["shs"]:
                rr = D["dm"]["shs"]["SLy_c1=1e-2_rout1e4"]["runs"]; w = rr[max(rr, key=int)]["omega2"]
                out.append(nm + ": $\\omega^2=%s$\\,km$^{-2}$, $\\sigma=%s$\\,s$^{-1}$ (%s)" % (num(w, 4, lg), num(math.sqrt(-w) * CKM, 3, lg), "balanced shooting, $r_{out}=10^4R$, Sec.~3.8" if lg == "EN" else "kiegyensúlyozott lövés, $r_{out}=10^4R$, 3.8 pont"))
            else:
                out.append(nm + (": no shooting value" if lg == "EN" else ": nincs lövéses érték"))
        return "; ".join(out)
    TOK = {"@NMAIN@": str(nsrc["scan_main.jsonl"]), "@F2R0@": f(100 * f2R[0], 1), "@F2R1@": f(100 * f2R[1], 1), "@KR@": KR, "@DRT@": DR, "@WR@": WR, "@PR@": PR,
           "@TAU@": f(tau_row, 1), "@UNDER@": "%s--%s" % (f(100 * under[0], 1), f(100 * under[-1], 1)), "@HORD@": "%s--%s" % (f(hord[0], 2), f(hord[-1], 2)),
           "@BCD@": "$" + n(bcdiff, 1) + "$", "@HBCD@": "$" + n(hbcdiff, 1) + "$", "@NIN@": str(nin), "@HIDT@": hidT, "@HIDA@": hidA, "@NSC@": str(nsc), "@NH@": str(len(hid)),
           "@RATIO@": f(abs(ms["total"]) / 1.6e-9, 1), "@HSH_EN@": hsh("EN"), "@HSH_HU@": hsh("HU"), "@HFR@": "; ".join("%s / %s" % (f(100 * D["modes"][k]["N2400"]["frac_in_2R"], 0) + "\\,\\%", f(100 * D["modes"][k]["N4800"]["frac_in_2R"], 0) + "\\,\\%") for k in D["modes"] if any(k.startswith(key(q["eos"], q["M"], q["c1"], q["c14"], round(q["c2"], 11))) for q in hid)), "@NFINE@": str(nsrc.get("scan_fine_c2.jsonl", 0)), "@NREF@": str(nsrc.get("scan_zero_refine.jsonl", 0))}
    import docs_metric as DM
    for lg in ("EN", "HU"):
        TOK["@MCV_%s@" % lg] = DM.mcv(D["dm"], lg); TOK["@XC_%s@" % lg] = DM.xc(D["dm"], lg)
        for k_, v_ in DM.short(D["dm"], lg).items(): TOK["@%s_%s@" % (k_, lg)] = v_
    out = "".join(T)
    for k_, v_ in TOK.items(): out = out.replace(k_, v_)
    assert "@" not in out.replace("\\@", ""), [x for x in TOK if x in out]
    return out

import re as _re
_NUM = _re.compile(r"(?<![\\\w{])(-?\d+(?:\.\d+|\{,\}\d+)?\\times10\^\{-?\d+\})")
_EQ = _re.compile(r"(?<![\\\w])E_([A-Za-z]+[0-9]?)\b")
_FILE = _re.compile(r"[A-Za-z0-9_/.\\-]*[A-Za-z0-9]_[A-Za-z0-9_/.\\-]*\.(?:py|json|txt|md)\b")
def mathsafe(t):
    """generated text blocks give some numbers (a\\times10^{e}) and constraint names (E_H2) without $...$; wrap those that stand
    outside math mode in the document body (an unwrapped one makes pdflatex insert $ and shift math mode over the following text)."""
    a = t.index("\\begin{document}"); b = t.rindex("\\end{document}"); seg = t[a:b].split("$")
    for i in range(0, len(seg), 2): seg[i] = _FILE.sub(lambda m: _re.sub(r"(?<!\\)_", r"\\_", m.group(0)), seg[i])
    for i in range(0, len(seg), 2): seg[i] = _EQ.sub(lambda m: "$E_{" + m.group(1) + "}$", _NUM.sub(r"$\1$", seg[i]))
    return t[:a] + "$".join(seg) + t[b:]

def names(lang): return os.path.join(TOP, "docs_src", "TAL_l1_stability_2026-12-15_%s.tex" % lang)
if __name__ == "__main__":
    D = data(); N = numbers(D); texs = {lang: doc(lang, D, N) for lang in ("EN", "HU")}
    if "--check" in sys.argv:
        ok = all(open(names(l), encoding="utf-8").read() == mathsafe(texs[l]) for l in texs);   # docs_src holds the mathsafe-processed text
        print("build_docs check", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    os.makedirs(os.path.join(TOP, "docs_src"), exist_ok=True); os.makedirs(os.path.join(TOP, "docs"), exist_ok=True); wd = os.path.join(TOP, "work", "latex"); os.makedirs(wd, exist_ok=True)
    for lang, t in texs.items():
        t = mathsafe(t); open(names(lang), "w", encoding="utf-8").write(t); shutil.copy(names(lang), wd)
        for _ in range(2):
            p = subprocess.run(["pdflatex", "-interaction=nonstopmode", os.path.basename(names(lang))], cwd=wd, capture_output=True, text=True, errors="replace")
        pdf = os.path.join(wd, os.path.basename(names(lang)).replace(".tex", ".pdf"))
        if not os.path.exists(pdf): print(p.stdout[-3000:]); sys.exit(1)
        shutil.copy(pdf, os.path.join(TOP, "docs")); print("built", lang, os.path.getsize(pdf))
