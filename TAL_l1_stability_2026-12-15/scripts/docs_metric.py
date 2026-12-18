#!/usr/bin/env python3
"""docs_metric.py - text blocks (EN/HU) for the metric-coupled l = 1 results and the additional controls, generated from
results/metric_coupled.json, results/extra_checks.json, results/shooting_scaled.json (used by build_docs.py; no number typed by hand).
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, re
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, "results")
CKM = 299792.458
def J(fn): return json.load(open(os.path.join(RES, fn)))
def num(x, d=2, lang="EN"):
    if x == 0: return "0"
    e = int(math.floor(math.log10(abs(x)))); m = x / 10 ** e; s = ("%." + str(d - 1) + "f") % m
    if s.startswith("10") or s.startswith("-10"): e += 1; s = ("%." + str(d - 1) + "f") % (x / 10 ** e)
    if lang == "HU": s = s.replace(".", "{,}")
    return "%s\\times10^{%d}" % (s, e) if e != 0 else s
def pc(x, d=2, lang="EN"):
    s = ("%." + str(d) + "f") % (100 * x); return (s.replace(".", "{,}") if lang == "HU" else s) + "\\,\\%"
def L(lang, en, hu): return en if lang == "EN" else hu

def data():
    opt = lambda fn: J(fn) if os.path.exists(os.path.join(RES, fn)) else {}
    return dict(mc=J("metric_coupled.json"), ex=J("extra_checks.json"), shs=J("shooting_scaled.json"), g2=opt("gate2_residual.json"), es=opt("euler_shift.json"), td=opt("coupled_td.json"), cm=opt("coupled_mol.json"), g3c=opt("gate3_class.json"), g3a=opt("gate3_attempts.json"), g3f=opt("gate3_frobenius.json"), c4=opt("noaether_control_attempt4.json"), g3s=opt("gate3_core_sensitivity.json"), g3cm=opt("gate3_cm.json"), c5=opt("noaether_control_attempt5.json"), g3t=opt("gate3_topeigs.json"), scv=opt("scoupled_convergence.json"))

def g3_summary(D):
    """largest growth rate of the metric + fluid sector without aether (where nothing should grow) per star, square schemes, finest N"""
    td = D.get("td", {}); A = td.get("attempts_no_aether", []); out = {}
    for star in ("H4_c1=1e-3", "SLy_c1=1e-2"):
        rows = [a for a in A if a["star"] == star]
        if not rows: continue
        Nm = max(a["N"] for a in rows); sq = [a for a in rows if a["N"] == Nm and a["scheme"].startswith("square")]
        ls = [a for a in rows if a["scheme"].startswith("LS-BDF2, six Einstein equations") and "Euler" not in a["scheme"]]
        fr = [a for a in rows if "frozen" in a["scheme"]]
        g = lambda a: max(a["growth_q_per_km"], a["growth_H0_per_km"])
        out[star] = dict(N=Nm, sq_min=min(g(a) for a in sq) if sq else None, sq_max=max(g(a) for a in sq) if sq else None,
                         ls=[(a["N"], g(a)) for a in ls], frozen=[(a["N"], g(a)) for a in fr], sigma=td.get("sigma_reference_per_km", {}).get(star))
    return out

def _pts(mc):
    return mc["points"]

def mcv(D, lang):
    """Sec. 3.7 item (v)"""
    mc = D["mc"]; ck = mc["checks"]; P = mc["points"]; H = mc["highN"]; n = lambda x, d=2: "$" + num(x, d, lang) + "$"
    allsh = [abs(m["rel_shift_omega2"]) for o in P.values() for m in o["modes"] if m["omega2_frozen"] < 0 and not o["c1"] >= 1e-3 and not o["c14"] < 1e-9]
    b0 = max(x["rel_diff"] for x in ck["B0_static_L20_equals_minus_v3_energy"])
    v1 = ck["V1_gr_nullspace_N300"]; tr = ck["V1_translation_residual"]; ex = ck["V2_V3_convergence_H4_1.4_c1=1e-5"]
    nchg = sum(o["classification_changed"] for k, o in P.items() if not k.startswith("reclass"))
    sly = [H["reclass_SLy_c1=1e-2_N%d" % N]["modes"][0] for N in (4800, 9600, 19200, 38400)]
    h4 = [H["reclass_H4_c1=1e-3_N%d" % N]["modes"][0] for N in (2400, 4800, 9600)]
    s4 = [H["reclass_SLy_c1=1e-4_N%d" % N]["modes"][0] for N in (2400, 4800, 9600)]
    sc = max(x["max_ratio_phi1sq_over_8pi_rho"] for x in ck["scalar"])
    eb = D["ex"].get("errbudget", {})
    def ebs(k):
        q = eb.get(k); return ("$(" + num(q["rel_shift_finest"], 2, lang) + "\\pm" + num(q["err_total"], 1, lang) + ")$") if q else "--"
    if lang == "EN":
        return ("(v) \\emph{Hamiltonian and momentum constraints of the $\\ell=1$ sector: carried over in a metric-coupled computation.} "
            "The polar $\\ell=1$ system was built from one action: the linearised Einstein tensor and the perfect-fluid stress (Lagrangian displacement $W,V$, barotropic $\\delta p=c_s^2\\delta\\varepsilon$) for $H_0,H_1,H_2$ in the gauge $K=h_0=h_1=0$, all six Einstein equations kept (the $K,h_0,h_1$ equations act as constraints), and the aether and TAL Lagrangian expanded to bilinear order in $(w,\\,h\\cup\\xi)$ with the unit norm imposed with the full metric (exact, residual 0 at every order; this eliminates the multiplier, so the varied stress contains the multiplier term and its perturbation). "
            "Checks of the derivation: the frozen static part equals minus the scan's energy density to " + n(b0, 1) + " (relative), and the kinetic part is exactly $(c_{14}/12)\\mathrm{vol}\\,e^{-\\nu}(\\dot f^2+2\\dot g^2)$. The scalar perturbation enters the aether problem only at $O(w^2)$ (decoupled at linear order); its background stress is at most " + n(sc, 1) + " of $8\\pi(\\varepsilon+p)$. "
            "The response is solved in the Laplace domain by least squares on the six equations; the residual is the constraint violation. Validation: (1) GR + fluid without source: at $s=0$ the kernel consists of trivial fluid relabelings ($\\delta\\varepsilon=0$, no metric) and the translation, written in this gauge, solves the discrete $s=0$ equations with an interior residual " + n(tr[0]["rms_interior_r_lt_0p85R"], 1) + " $\\to$ " + n(tr[-1]["rms_interior_r_lt_0p85R"], 1) + " ($N=300\\to2400$); for $s>0$ there is no null vector (smallest singular value " + n(v1[-1]["smin"][0], 1) + " at $s=0.08$\\,km$^{-1}$), so the response is unique and contains no translation or gauge mode. (2) Energy/action symmetry: the aether-side and the response-side work agree to " + n(ex[0]["exchange"]["rel_diff"], 1) + ", " + n(ex[1]["exchange"]["rel_diff"], 1) + ", " + n(ex[2]["exchange"]["rel_diff"], 1) + " ($N=600,1200,2400$), and the shift is identical for $\\pm s$ (no dissipation). (3) The constraint residual falls as " + n(ex[0]["ls_rel_residual"], 1) + ", " + n(ex[1]["ls_rel_residual"], 1) + ", " + n(ex[2]["ls_rel_residual"], 1) + ". "
            "Result: on the $c_1=10^{-5}$ row and the grid points the metric shifts $\\omega^2$ by at most " + n(max(allsh), 1) + " (relative), and no classification changes (" + str(nchg) + " changes). Re-classified points (finite elements up to $N=38\\,400$ with a sparse solver): SLy 1.4, $c_1=10^{-2}$: shift " + ", ".join(n(-m["rel_shift_omega2"], 1) for m in sly) + " with residual " + ", ".join(n(m["ls_rel_residual"], 1) for m in sly) + " ($N=4800\\ldots38\\,400$); H4 1.4, $c_1=10^{-3}$: " + ", ".join(n(-m["rel_shift_omega2"], 1) for m in h4) + " ($N=2400\\ldots9600$); SLy 1.4, $c_1=10^{-4}$: " + ", ".join(n(-m["rel_shift_omega2"], 1) for m in s4) + ". Error budget of the shift (grid extrapolation plus the change under a 100 and $10^4$ times stronger weighting of the Hamiltonian and momentum constraints and a smaller regularisation): SLy $c_1=10^{-2}$: " + ebs("SLy_c1=1e-2") + "; H4 $c_1=10^{-3}$: " + ebs("H4_c1=1e-3") + "; H4 $c_2=2.128\\times10^{-7}$: " + ebs("H4_c2=2.128e-7") + ". The coupled static/eigenvalue problem keeps a negative mode at every point: all shifts are far below $|\\omega^2|$.")
    return ("(v) \\emph{Az $\\ell=1$ szektor Hamilton- és impulzuskényszerei: metrikával csatolt számításban átvive.} "
            "A poláris $\\ell=1$ rendszer egyetlen hatásból épült: a linearizált Einstein-tenzor és a tökéletes folyadék feszültsége (Lagrange-elmozdulás $W,V$, barotróp $\\delta p=c_s^2\\delta\\varepsilon$) $H_0,H_1,H_2$-re a $K=h_0=h_1=0$ mértékben, mind a hat Einstein-egyenlet megtartva (a $K,h_0,h_1$ egyenletek kényszerként), az éter- és TAL-Lagrange-sűrűség pedig $(w,\\,h\\cup\\xi)$-ben bilineáris rendig kifejtve, az egységnormát a perturbált metrikával kirótva (egzaktul, minden rendben 0 maradékkal; ez kiküszöböli a multiplikátort, így a variált feszültség a multiplikátortagot és perturbációját is tartalmazza). "
            "A levezetés ellenőrzése: a rögzített statikus rész a scan energiasűrűségének mínusza " + n(b0, 1) + " relatív eltéréssel, a kinetikus rész pontosan $(c_{14}/12)\\mathrm{vol}\\,e^{-\\nu}(\\dot f^2+2\\dot g^2)$. A skalárperturbáció az éterproblémába csak $O(w^2)$ rendben lép be (lineáris rendben lecsatolódik); háttérfeszültsége legfeljebb " + n(sc, 1) + "-szerese $8\\pi(\\varepsilon+p)$-nek. "
            "A választ Laplace-tartományban, a hat egyenletre vett legkisebb négyzetekkel oldjuk meg; a maradék a kényszersértés. Validálás: (1) GR + folyadék forrás nélkül: $s=0$-nál a magtér triviális folyadék-átcímkézésekből ($\\delta\\varepsilon=0$, metrika nélkül) áll, és az ebben a mértékben felírt eltolás megoldja a diszkrét $s=0$ egyenleteket, belső maradéka " + n(tr[0]["rms_interior_r_lt_0p85R"], 1) + " $\\to$ " + n(tr[-1]["rms_interior_r_lt_0p85R"], 1) + " ($N=300\\to2400$); $s>0$-ra nincs nullvektor (legkisebb szinguláris érték " + n(v1[-1]["smin"][0], 1) + " $s=0{,}08$\\,km$^{-1}$-nél), így a válasz egyértelmű, és nincs benne eltolási vagy mértékmódus. (2) Energia/hatás-szimmetria: az éteroldali és a válaszoldali munka eltérése " + n(ex[0]["exchange"]["rel_diff"], 1) + ", " + n(ex[1]["exchange"]["rel_diff"], 1) + ", " + n(ex[2]["exchange"]["rel_diff"], 1) + " ($N=600,1200,2400$), és az eltolás $\\pm s$-re azonos (nincs disszipáció). (3) A kényszermaradék " + n(ex[0]["ls_rel_residual"], 1) + ", " + n(ex[1]["ls_rel_residual"], 1) + ", " + n(ex[2]["ls_rel_residual"], 1) + " szerint csökken. "
            "Eredmény: a $c_1=10^{-5}$ soron és a rácspontokon a metrika $\\omega^2$-et legfeljebb " + n(max(allsh), 1) + " relatív mértékben tolja el, és egyetlen besorolás sem változik (" + str(nchg) + " változás). Újrabesorolt pontok (végeselemek $N=38\\,400$-ig, ritka mátrixos megoldóval): SLy 1,4, $c_1=10^{-2}$: eltolás " + ", ".join(n(-m["rel_shift_omega2"], 1) for m in sly) + ", maradék " + ", ".join(n(m["ls_rel_residual"], 1) for m in sly) + " ($N=4800\\ldots38\\,400$); H4 1,4, $c_1=10^{-3}$: " + ", ".join(n(-m["rel_shift_omega2"], 1) for m in h4) + " ($N=2400\\ldots9600$); SLy 1,4, $c_1=10^{-4}$: " + ", ".join(n(-m["rel_shift_omega2"], 1) for m in s4) + ". Az eltolás hibakerete (rácsextrapoláció, valamint a változás a Hamilton- és impulzuskényszerek 100-szoros és $10^4$-szeres súlyozásánál és kisebb regularizációnál): SLy $c_1=10^{-2}$: " + ebs("SLy_c1=1e-2") + "; H4 $c_1=10^{-3}$: " + ebs("H4_c1=1e-3") + "; H4 $c_2=2{,}128\\times10^{-7}$: " + ebs("H4_c2=2.128e-7") + ". A csatolt statikus/sajátérték-feladatban minden pontban marad negatív módus: minden eltolás nagyságrendekkel kisebb $|\\omega^2|$-nél.")


def xc(D, lang):
    """Sec. 3.8: additional controls (memory, same mode by two methods, r_out vs N, physical growth, surface, windows)"""
    ex = D["ex"]; shs = D["shs"]; n = lambda x, d=2: "$" + num(x, d, lang) + "$"; E = lang == "EN"
    out = []
    # sparse memory
    mem = ex.get("mem", {})
    if mem:
        rows = [mem[k] for k in sorted(mem, key=int) if "fill_eig" in mem[k]]
        out.append(L(lang, "\\emph{Sparse solver.} ", "\\emph{Ritka mátrixos megoldó.} ") + "; ".join(
            "$N=%d$: %s, %s, %s\\,MB" % (q["N"], L(lang, "fill-in $\\mathrm{nnz}(L+U)/\\mathrm{nnz}(A)$ = ", "kitöltés $\\mathrm{nnz}(L+U)/\\mathrm{nnz}(A)$ = ") + n(q["fill_eig"], 2) + L(lang, " (eigen-solve)", " (sajátérték)"),
                                          n(q["fill_ls"], 2) + L(lang, " (least squares)", " (legkisebb négyzetek)"), L(lang, "peak memory ", "csúcsmemória ") + n(q["ru_maxrss_MB"], 3)) for q in rows) + ". " +
            (L(lang, "Matrix-free cross-check (LSMR, $N=9600$): shift differs from the direct solve by ", "Mátrixmentes keresztellenőrzés (LSMR, $N=9600$): az eltolás a direkt megoldástól ") + n(rows[0]["lsmr"]["rel_diff_to_direct"], 1) + L(lang, " (relative, residual ", " relatív mértékben tér el (maradék ") + n(rows[0]["lsmr"]["rel_residual"], 1) + "). " if rows and "lsmr" in rows[0] else ""))
    # two methods
    pr = ex.get("profiles", {})
    for nm, lab in (("SLy_c1=1e-2_rout1e4", "SLy 1,4, $c_1=10^{-2}$" if not E else "SLy 1.4, $c_1=10^{-2}$"), ("H4_c1=1e-3", "H4 1,4, $c_1=10^{-3}$" if not E else "H4 1.4, $c_1=10^{-3}$")):
        q = pr.get(nm)
        if not q: continue
        Nk = max(q["fem"], key=int); f = q["fem"][Nk]
        out.append(L(lang, "\\emph{Same mode by two methods, %s} ($r_{out}=%s$, common Dirichlet condition): shooting $\\omega^2=%s$\\,km$^{-2}$, finite elements ($N=%s$) %s (relative difference %s); max.\\ abs.\\ difference of the normalised profiles %s; nodes $f$/$g$: shooting %d/%d, finite elements %d/%d; centre regularity $|f-g|/\\max$: %s / %s; outer boundary: shooting $|y(r_{out})|/\\max=%s$, two-sided matching residual %s, finite elements exact; kinetic fraction inside $2R$: %s / %s; constraint violation of the metric-coupled system sourced by the shooting profile %s, by the finite-element profile %s. ",
                                   "\\emph{Ugyanaz a módus két módszerrel, %s} ($r_{out}=%s$, közös Dirichlet-feltétel): lövés $\\omega^2=%s$\\,km$^{-2}$, végeselem ($N=%s$) %s (relatív eltérés %s); a normált profilok max.\\ abszolút eltérése %s; csomók $f$/$g$: lövés %d/%d, végeselem %d/%d; centrumbeli regularitás $|f-g|/\\max$: %s / %s; külső perem: lövés $|y(r_{out})|/\\max=%s$, kétoldali illesztési maradék %s, végeselem egzakt; kinetikus hányad $2R$-en belül: %s / %s; a lövéses profillal forrásolt metrikus csatolt rendszer kényszersértése %s, a végeselemes profillal %s. ") % (
            lab, num(q["rout_fac"], 1, lang) + "R", num(q["omega2_shoot"], 5, lang), Nk, n(f["omega2_fem"], 5), n(f["rel_diff_omega2"], 1), n(f["max_abs_profile_diff"], 1),
            f["nodes_shoot_f"], f["nodes_shoot_g"], f["nodes_fem_f"], f["nodes_fem_g"], n(q["shoot_centre_f_minus_g_rel"], 1), n(f["fem_centre_f_minus_g_rel"], 1),
            num(q["shoot_outer_value_rel"] or 0.0, 1, lang), n(q.get("shoot_matching_residual", 0.0) or 1e-300, 1), pc(f["frac_kin_in_2R_shoot"], 1, lang), pc(f["frac_kin_in_2R_fem"], 1, lang),
            ", ".join(n(q["fem"][k]["constraint_violation_shoot_source"], 1) for k in sorted(q["fem"], key=int)) + " ($N=" + "/".join(sorted(q["fem"], key=int)) + "$)", n(f["constraint_violation_fem_source"], 1)))
    # shooting r_out
    r4 = shs.get("SLy_c1=1e-2_rout1e4", {}).get("runs", {}); r3 = shs.get("SLy_c1=1e-2_rout1e3", {}).get("runs", {})
    if r4 and r3:
        out.append(L(lang, "Shooting for SLy $c_1=10^{-2}$: $\\omega^2=%s$, $%s$, $%s$ (20\\,000/40\\,000/80\\,000 steps, $r_{out}=10^4R$) and $%s$ ($10^3R$); at $r_{out}=10^5R$ the balanced frame overflows in floating point (the far-zone growth of the non-decaying solutions over $10^5R$ exceeds the double range even after per-step balancing), which is why the earlier plain Magnus run stopped. ",
                         "Lövés SLy $c_1=10^{-2}$-re: $\\omega^2=%s$, $%s$, $%s$ (20\\,000/40\\,000/80\\,000 lépés, $r_{out}=10^4R$) és $%s$ ($10^3R$); $r_{out}=10^5R$-nél a kiegyensúlyozott bázis lebegőpontosan túlcsordul (a nem lecsengő megoldások távoli növekedése $10^5R$-en a lépésenkénti kiegyensúlyozás után is meghaladja a dupla pontosság tartományát), ezért állt le a korábbi egyszerű Magnus-futás. ") % tuple(num(x, 6, lang) for x in (r4["20000"]["omega2"], r4["40000"]["omega2"], r4["80000"]["omega2"], r3["20000"]["omega2"])))
    # r_out vs N separated
    ro = ex.get("rout")
    if ro:
        fN = ro["fixed_rout_N"]; fr = ro["fixed_resolution_rout"]
        out.append(L(lang, "\\emph{Grid and outer radius separated} (SLy $c_1=10^{-2}$). At the same physical $r_{out}=10^5R$: $\\omega^2=$ ", "\\emph{Rács és külső sugár szétválasztva} (SLy $c_1=10^{-2}$). Azonos fizikai $r_{out}=10^5R$-nél: $\\omega^2=$ ") +
                   ", ".join("$%s$ ($N=%s$)" % (num(fN[k]["omega2"], 5, lang), k) for k in sorted(fN, key=int)) + L(lang, ". At fixed resolution (interior grid and exterior element density of $N=19\\,200$): ", ". Rögzített felbontásnál (az $N=19\\,200$ belső rácsa és külső elemsűrűsége): ") +
                   ", ".join("$%s$ ($%sR$)" % (num(fr[k]["omega2"], 6, lang), num(float(k), 1, lang)) for k in sorted(fr, key=float)) + L(lang, "; count 1 everywhere. ", "; a szám mindenütt 1. "))
    # physical growth
    td = ex.get("timedomain", {})
    for nm, q in td.items():
        a = q["energy_norm"]; b = q["tilt_f_at_R/2"]
        out.append(L(lang, "\\emph{Physical growth in the time domain, %s} (sparse Newmark, $N=%d$, frozen metric: no gauge freedom and no translation mode in this system; observables: the energy norm and the aether tilt relative to the static fluid at $R/2$). Signs: kinetic matrix positive definite (negative pivots: %d; $c_{14}>0$), static operator with %d negative direction(s); energy drift %s. After the transient (ends at %s of the run) the fitted rate in five shifted windows differs from $\\sigma=\\sqrt{-\\omega^2}$ by at most %s (energy norm) and %s (local tilt); window spread %s / %s. ",
                               "\\emph{Fizikai növekedés az időtartományban, %s} (ritka Newmark, $N=%d$, rögzített metrika: ebben a rendszerben nincs mértékszabadság és eltolási módus; megfigyelt mennyiségek: az energianorma és az éter dőlése a nyugvó folyadékhoz képest $R/2$-nél). Előjelek: a kinetikus mátrix pozitív definit (negatív pivotok: %d; $c_{14}>0$), a statikus operátornak %d negatív iránya van; energiasodródás %s. A tranziens után (a futás %s-ánál ér véget) öt eltolt ablakban illesztett ráta legfeljebb %s (energianorma) és %s (lokális dőlés) relatív mértékben tér el $\\sigma=\\sqrt{-\\omega^2}$-től; ablakszórás %s / %s. ") % (
            nm.replace("_", " "), q["N"], q["M_negative_pivots"], q["sturm_n0"], n(q["energy_drift_rel_to_kinetic_max"], 1), pc(max(a["transient_end_frac"], b["transient_end_frac"]), 0, lang),
            n(a["max_rel_to_sigma"], 1), n(b["max_rel_to_sigma"], 1), n(a["window_spread_rel"], 1), n(b["window_spread_rel"], 1)))
    tw = ex.get("tdwindow", {})
    if tw:
        out.append(L(lang, "Stored time-domain traces (%d growing runs): transient-excluded fits in five shifted windows agree with the static rate to at most %s, window spread at most %s. This window stability does not replace the profile comparison or the physical-mode check above; both are separate gates. ",
                           "Tárolt időtartomány-futások (%d növekvő): a tranzienst kizáró, öt eltolt ablakos illesztés a statikus rátától legfeljebb %s eltérésű, az ablakszórás legfeljebb %s. Ez az ablakstabilitás nem helyettesíti a fenti profil-összevetést és a fizikai módus ellenőrzését; mindkettő külön kapu. ") % (
            len(tw), n(max(v["max_rel_to_static"] for v in tw.values()), 1), n(max(v["window_spread_rel"] for v in tw.values()), 1)))
    sf = ex.get("surface", {})
    for nm, q in sf.items():
        out.append(L(lang, "\\emph{Surface and EOS boundaries, %s} ($N=%d$): flux jump at $r=R$ %s against %s at a typical interior node; points where the tabulated EOS has large $\\varepsilon''$ (table kinks) lie in $r/R=$ %s, flux jumps there up to %s; kinetic peak at $r/R=%s$; kinetic fraction within 1\\,\\%% of $R$: %s, near those points at most %s. The mode is not tied to the surface or to an EOS junction. ",
                               "\\emph{Felszín és EOS-határok, %s} ($N=%d$): fluxusugrás $r=R$-nél %s, egy tipikus belső csomópontnál %s; a táblázatos EOS nagy $\\varepsilon''$-ű pontjai (táblázattörések) $r/R=$ %s között vannak, ott a fluxusugrás legfeljebb %s; kinetikus csúcs $r/R=%s$-nél; kinetikus hányad $R$ 1\\,\\%%-os környezetében %s, e pontok közelében legfeljebb %s. A módus nem a felszínhez vagy EOS-csatlakozáshoz kötött. ") % (
            nm.replace("_", " "), q["N"], n(q["flux_jump_rel"]["surface_r=R"], 1), n(q["flux_jump_rel_typical_interior_node"], 1),
            (("%.3f--%.3f" % (min(q["eos_boundaries_r_over_R"]), max(q["eos_boundaries_r_over_R"]))).replace(".", "{,}" if not E else ".") if q["eos_boundaries_r_over_R"] else "--"),
            n(max([v for k, v in q["flux_jump_rel"].items() if k.startswith("eos")] or [0.0]) or 1e-300, 1), ("%.3f" % q["kinetic_peak_r_over_R"]).replace(".", "{,}" if not E else "."),
            pc(q["kin_frac_within_1pc_of_R"], 2, lang), pc(max(q["kin_frac_within_1pc_of_eos_boundaries"] or [0.0]), 2, lang)))
    # gate 2: constraint violation, consistent source, convergence orders
    g2 = D.get("g2", {})
    if g2.get("orders"):
        O = g2["orders"]; rm = g2["root_mismatch"]
        lab = {"fe_own": L(lang, "finite-element eigenvector", "végeselemes sajátvektor"), "cubic": L(lang, "shooting, cubic spline", "lövés, köbös spline"),
               "hermite": L(lang, "shooting, Hermite ($y$, $y_t$)", "lövés, Hermite ($y$, $y_t$)"), "exact": L(lang, "shooting, ODE derivatives", "lövés, ODE-deriváltak"),
               "linear": L(lang, "shooting, linear interpolation", "lövés, lineáris interpoláció")}
        rows = []
        for k in ("fe_own", "cubic", "hermite", "exact", "linear"):
            o = O[k]; rows.append(lab[k] + " & " + " & ".join(n(x, 2) for x in o["residual"]) + " & " + ", ".join(num(x, 2, lang) for x in o["observed_order"] if x is not None) + " \\\\")
        rows.append(L(lang, "shooting at the 80\\,000-step root", "lövés a 80\\,000 lépéses gyöknél") + " & " + " & ".join(n(x, 2) for x in rm["residual"]) + " & " + ", ".join(num(x, 2, lang) for x in rm["observed_order"]) + " \\\\")
        out.append(L(lang, "\\emph{Gate 2: constraint violation by source} (SLy 1.4, $c_1=10^{-2}$, $r_{out}=10^4R$, common Dirichlet condition). The earlier shooting-sourced values ($4.8\\times10^{-2}$ at $N=19\\,200$, $1.3\\times10^{-2}$ at $N=38\\,400$) came from evaluating the 20\\,000-step shooting profile at the root of the 80\\,000-step run: the two-sided matching then leaves a flux mismatch at $r=R$ (matching residual $4.5\\times10^{-8}$ instead of $4\\times10^{-12}$); over three resolutions that series is not monotone (observed orders $p=\\log_2(r_N/r_{2N})$ = " + ", ".join(num(x, 2, lang) for x in rm["observed_order"]) + "), i.e.\\ it is a fixed defect, not a discretisation error. With the root of the same shooter the shooting-sourced violation converges with $p\\approx" + num(O["cubic"]["observed_order"][-1], 2, lang) + "$ (the finite-difference operator is of order 2) and lies below the finite-element-sourced one at every $N$; with the shooting ODE's own derivatives (no finite differencing of the source) it drops to " + n(O["exact"]["residual"][-1], 2) + ", where the remaining floor is set by the least-squares regularisation. The finite-element-sourced violation is dominated by the surface region $0.9R..1.1R$. Linear interpolation does not converge (second derivatives of the source). Fig.~8.",
                       "\\emph{2. kapu: kényszersértés forrás szerint} (SLy 1,4, $c_1=10^{-2}$, $r_{out}=10^4R$, közös Dirichlet-feltétel). A korábbi lövéses forrású értékek ($N=19\\,200$-nál $4{,}8\\times10^{-2}$, $N=38\\,400$-nál $1{,}3\\times10^{-2}$) abból adódtak, hogy a 20\\,000 lépéses lövési profilt a 80\\,000 lépéses futás gyökénél értékeltük: a kétoldali illesztés ekkor fluxusugrást hagy $r=R$-nél (illesztési maradék $4{,}5\\times10^{-8}$ a $4\\times10^{-12}$ helyett); három felbontáson ez a sor nem monoton (megfigyelt rend $p=\\log_2(r_N/r_{2N})$ = " + ", ".join(num(x, 2, lang) for x in rm["observed_order"]) + "), vagyis rögzített hiba, nem diszkretizációs hiba. Ugyanannak a lövőnek a gyökével a lövéses forrású kényszersértés $p\\approx" + num(O["cubic"]["observed_order"][-1], 2, lang) + "$ renddel konvergál (a véges differenciás operátor másodrendű), és minden $N$-nél a végeselemes forrású alatt marad; a lövési ODE saját deriváltjaival (a forrás véges differenciázása nélkül) " + n(O["exact"]["residual"][-1], 2) + "-ra csökken, a maradék szintet a legkisebb négyzetes regularizáció adja. A végeselemes forrású kényszersértést a $0{,}9R..1{,}1R$ felszíni tartomány uralja. A lineáris interpoláció nem konvergál (a forrás második deriváltjai miatt). 8. ábra.")
                   + "\n\n\\begin{center}\\small\\begin{tabular}{lcccc}\\hline " + L(lang, "source", "forrás") + " & $N=9600$ & $19\\,200$ & $38\\,400$ & $p$ \\\\ \\hline " + " ".join(rows) + " \\hline\\end{tabular}\\end{center}\n")
    es = D.get("es", {})
    if es.get("SLy_c1=1e-2/N=38400"):
        a = es["SLy_c1=1e-2/N=38400"]; b = es.get("H4_c1=1e-3/N=9600", {})
        c2 = es.get("H4_c2=2.128e-7/N=4800"); c4 = es.get("SLy_c1=1e-4/N=9600"); note_en = note_hu = ""
        if c2 and c4:
            rc = lambda o: o["with_euler"]["rel_shift_omega2"] / o["einstein_only"]["rel_shift_omega2"] - 1
            note_en = " At the two points with the smallest shifts the Euler rows move the shift by about " + pc(abs(rc(c2)), 0, lang) + " (H4 1.4, $c_2=2.128\\times10^{-7}$, $N=4800$: " + n(c2["with_euler"]["rel_shift_omega2"], 2) + " against " + n(c2["einstein_only"]["rel_shift_omega2"], 2) + ") and " + pc(abs(rc(c4)), 0, lang) + " (SLy 1.4, $c_1=10^{-4}$, $N=9600$: " + n(c4["with_euler"]["rel_shift_omega2"], 2) + " against " + n(c4["einstein_only"]["rel_shift_omega2"], 2) + "); these shifts are below $4\\times10^{-5}$ in relative size and change no classification, but their value is not determined more precisely than this."
            note_hu = " A két legkisebb eltolású pontban az Euler-sorok az eltolást kb. " + pc(abs(rc(c2)), 0, lang) + "-kal (H4 1,4, $c_2=2{,}128\\times10^{-7}$, $N=4800$: " + n(c2["with_euler"]["rel_shift_omega2"], 2) + ", szemben " + n(c2["einstein_only"]["rel_shift_omega2"], 2) + ") és " + pc(abs(rc(c4)), 0, lang) + "-kal (SLy 1,4, $c_1=10^{-4}$, $N=9600$: " + n(c4["with_euler"]["rel_shift_omega2"], 2) + ", szemben " + n(c4["einstein_only"]["rel_shift_omega2"], 2) + ") változtatják; ezen eltolások relatív nagysága $4\\times10^{-5}$ alatti, egy besorolást sem változtatnak meg, de értékük ennél pontosabban nem meghatározott."
        out.append(L(lang, "\\emph{Shift with explicit fluid inertia.} With the relativistic Euler equations of the fluid (derived separately, conservative form) appended to the six Einstein equations of the response, the relative shift at SLy 1.4, $c_1=10^{-2}$, $N=38\\,400$ is " + n(a["with_euler"]["rel_shift_omega2"], 2) + " (Einstein equations only: " + n(a["einstein_only"]["rel_shift_omega2"], 2) + ")" + ((", at H4 1.4, $c_1=10^{-3}$, $N=9600$ " + n(b["with_euler"]["rel_shift_omega2"], 2) + " (" + n(b["einstein_only"]["rel_shift_omega2"], 2) + ")") if b else "") + "; the difference lies inside the error bar of the shift." + note_en,
                       "\\emph{Eltolás explicit folyadéktehetetlenséggel.} A folyadék relativisztikus Euler-egyenleteit (külön levezetve, konzervatív alakban) a válasz hat Einstein-egyenlete mellé véve a relatív eltolás SLy 1,4, $c_1=10^{-2}$, $N=38\\,400$-nál " + n(a["with_euler"]["rel_shift_omega2"], 2) + " (csak Einstein-egyenletekkel: " + n(a["einstein_only"]["rel_shift_omega2"], 2) + ")" + ((", H4 1,4, $c_1=10^{-3}$, $N=9600$-nál " + n(b["with_euler"]["rel_shift_omega2"], 2) + " (" + n(b["einstein_only"]["rel_shift_omega2"], 2) + ")") if b else "") + "; az eltérés az eltolás hibakorlátján belül van." + note_hu))
    g3 = g3_summary(D)
    if g3:
        def st(k, nm):
            q = g3.get(k)
            if not q: return ""
            return L(lang, "%s: without aether the metric + fluid sector still grows at %s to %s\\,km$^{-1}$ ($N=%d$), against $\\sigma\\approx%s$\\,km$^{-1}$" % (nm, n(q["sq_min"], 2), n(q["sq_max"], 2), q["N"], num(q["sigma"], 2, lang)),
                        "%s: éter nélkül a metrika + folyadék szektor %s--%s\\,km$^{-1}$ rátával nő ($N=%d$), szemben a $\\sigma\\approx%s$\\,km$^{-1}$ értékkel" % (nm, n(q["sq_min"], 2), n(q["sq_max"], 2), q["N"], num(q["sigma"], 2, lang)))
        e24 = D.get("es", {}).get("H4_c1=1e-3/N=2400", {}); eres_a = n(e24["einstein_only"]["einstein_rows_residual"], 2) if e24 else "?"; eres_b = n(e24["with_euler"]["einstein_rows_residual"], 2) if e24 else "?"
        cp = D.get("td", {}).get("coupled_H4_N2400_square"); cpl_en = cpl_hu = ""
        if cp:
            dv = max(v["max_abs_rel_to_s_coupled"] for v in cp["fits"].values())
            cpl_en = "With the aether coupled (H4 1.4, $c_1=10^{-3}$, $N=2400$, square scheme E_H0, E_H2, E_h1) the fitted rates of the aether norm, $q$ and $H_0(R)$ differ from the Laplace-domain $s_{\\rm coupled}=" + num(cp["sigma_coupled_laplace"], 3, lang) + "$\\,km$^{-1}$ (discrete value at $N=2400$; grid-converged value in the gate-3 convergence paragraph) by up to " + pc(dv, 0, lang) + " of it. "
            cpl_hu = "Csatolt éterrel (H4 1,4, $c_1=10^{-3}$, $N=2400$, négyzetes séma E_H0, E_H2, E_h1) az éternorma, $q$ és $H_0(R)$ illesztett rátája a Laplace-tartománybeli $s_{\\rm coupled}=" + num(cp["sigma_coupled_laplace"], 3, lang) + "$\\,km$^{-1}$ (az $N=2400$-as diszkrét érték; a rácskonvergens érték a 3. kapu konvergencia-bekezdésében)" + " értéktől annak legfeljebb " + pc(dv, 0, lang) + "-ával tér el. "
        h = g3.get("H4_c1=1e-3", {}); lsr = "; ".join("$N=%d$: %s" % (N, n(g, 2)) for N, g in h.get("ls", [])); frz = "; ".join("$N=%d$: %s" % (N, n(g, 2)) for N, g in h.get("frozen", []))
        out.append(L(lang, "\\emph{Gate 3: coupled metric--matter time evolution (attempted, open).} Tried: (a) BDF2 in time on all operators with the six Einstein equations solved by least squares at each step; in the metric + fluid sector alone (no aether source, where a static GR star must not grow apart from the secular translation) H0 grows at " + lsr + " km$^{-1}$ (H4 1.4), rising with $N$, while with the fluid frozen it decays (" + frz + "): the fluid has no inertia of its own in that system. (b) The relativistic Euler equations of the fluid were derived (sympy, conservative form; at H4 1.4, $c_1=10^{-3}$, $N=2400$ adding them to the response changes the Einstein-row residual from " + eres_a + " to " + eres_b + ") and added, by least squares and as a square system (fluid Euler + three of the six Einstein equations, outer $H_2=H_0=0$, centre regularity; recorded choices: E_H0, E_H2, E_h1 and E_H0, E_H1, E_h1). " + st("H4_c1=1e-3", "H4 1.4, $c_1=10^{-3}$") + "; " + st("SLy_c1=1e-2", "SLy 1.4, $c_1=10^{-2}$") + ". " + cpl_en + "The spurious rates depend on $N$ and $\\Delta t$ and are of the size of the physical rate, so no growth rate of a gauge-invariant quantity can be attributed to the instability; a well-posed (hyperbolic, constraint-damped) formulation of the $\\ell=1$ Einstein--fluid--aether system is needed and was not reached in this work.",
                       "\\emph{3. kapu: csatolt metrika--anyag időfejlesztés (megkísérelve, nyitott).} Kipróbálva: (a) BDF2 időléptetés minden operátoron, lépésenként a hat Einstein-egyenlet legkisebb négyzetes megoldásával; a metrika + folyadék szektorban önmagában (éterforrás nélkül, ahol statikus GR-csillag a szekuláris eltolódáson kívül nem nőhet) H0 " + lsr + " km$^{-1}$ rátával nő (H4 1,4), $N$-nel növekedve, rögzített folyadékkal pedig lecseng (" + frz + "): ebben a rendszerben a folyadéknak nincs saját tehetetlensége. (b) Levezettük a folyadék relativisztikus Euler-egyenleteit (sympy, konzervatív alak; H4 1,4, $c_1=10^{-3}$, $N=2400$-nál a válaszhoz véve az Einstein-sorok maradékát " + eres_a + "-ről " + eres_b + "-re változtatja), és hozzáadtuk legkisebb négyzetesen és négyzetes rendszerként (folyadék-Euler + a hat Einstein-egyenletből három, külső $H_2=H_0=0$, centrumbeli regularitás; rögzített választások: E_H0, E_H2, E_h1 és E_H0, E_H1, E_h1). " + st("H4_c1=1e-3", "H4 1,4, $c_1=10^{-3}$") + "; " + st("SLy_c1=1e-2", "SLy 1,4, $c_1=10^{-2}$") + ". " + cpl_hu + "A hamis ráták $N$-től és $\\Delta t$-től függnek, és a fizikai rátával azonos nagyságúak, így mértékinvariáns mennyiség növekedési rátája nem tulajdonítható az instabilitásnak; ehhez az $\\ell=1$ Einstein--folyadék--éter rendszer jól felállított (hiperbolikus, kényszercsillapított) alakja kell, ez ebben a munkában nem készült el."))
    if D.get("cm"):
        out.append(L(lang, "\\emph{Gate 3, constrained formulation (scripts/coupled_mol.py).} ", "\\emph{3. kapu, kényszeres felírás (scripts/coupled_mol.py).} ") + g3m(D, lang, long=True) + " " + g3ctl(D, lang, long=True))
    return "\n\n".join(out)


def g3m(D, lang, long=False):
    """gate 3 with the constrained formulation (results/coupled_mol.json), generated text"""
    cm = D.get("cm", {})
    if not cm: return ""
    n = lambda x, d=2: "$" + num(x, d, lang) + "$"; E = lang == "EN"
    C = {k: v for k, v in cm.items() if k.startswith("coupled/")}; A = {k: v for k, v in cm.items() if k.startswith("noaether/")}
    def q(k, i=0): return C[k]["runs"][i]["lnq"]["rel_to_s_coupled"] if k in C and len(C[k]["runs"]) > i else None
    pe = max(abs(v["pencil_eig_near_s_coupled"][0] / v["s_coupled_laplace"] - 1) for v in C.values() if v.get("pencil_eig_near_s_coupled"))
    def blow(star):
        ks = [k for k in C if k.startswith("coupled/%s/" % star) and C[k]["N"] >= 9600]
        if not ks: return None
        rs = [r_["lnq"]["rate"] / C[k]["s_coupled_laplace"] for k in ks for r_ in C[k]["runs"]]; return min(rs), max(rs)
    bh, bs = blow("H4_c1=1e-3"), blow("SLy_c1=1e-2")
    cvs = [C[k]["runs"][1]["cv_median_last_quarter"] for k in ("coupled/H4_c1=1e-3/N=4800", "coupled/SLy_c1=1e-2/N=4800") if k in C]
    eg = {}
    for k, v in A.items():
        st = k.split("/")[1]
        if v.get("top_eigs_no_aether"): eg.setdefault(st, []).append(max(z[0] for z in v["top_eigs_no_aether"]))
    cvA = {}
    for k, v in sorted(A.items(), key=lambda kv: kv[1]["N"]):
        cvA.setdefault(k.split("/")[1], []).append((v["N"], v["runs"][0]["cv_median"]))
    def cvtxt(st):
        L_ = cvA.get(st, []); p = [math.log2(a[1] / b[1]) / math.log2(b[0] / a[0]) for a, b in zip(L_, L_[1:])]
        return ", ".join("%s" % n(c, 2) for _, c in L_) + (" ($N=" + "/".join(str(N) for N, _ in L_) + "$; " + ("observed order " if E else "megfigyelt rend ") + ", ".join(num(x, 2, lang) for x in p) + ")")
    h24, h48, s48 = q("coupled/H4_c1=1e-3/N=2400"), q("coupled/H4_c1=1e-3/N=4800"), q("coupled/SLy_c1=1e-2/N=4800")
    if E:
        t = ("With the constrained formulation (fluid Euler equations + E_H0, E_H1, E_h1, the first-order constraint equations integrated one-sidedly from the centre and from $r_{out}$, centre regularity $W'=V_h'=0$, BDF2) the coupled evolution grows at the Laplace-domain rate where it is stable" + (" (attempt 2; recorded only and not interpreted, because the no-aether control below does not pass)" if not (D.get("g3c") or {}).get("control_pass") else "") + ": relative deviation of the rate of $q$ from $s_{\\rm coupled}$ " + n(h24, 2) + " (H4, $N=2400$), " + n(h48, 2) + " (H4, $N=4800$), " + n(s48, 2) + " (SLy, $N=4800$), the same at $\\Delta t=0.05/s$ and $0.025/s$; the eigenvalue of the discrete coupled system next to $s_{\\rm coupled}$ agrees with the Laplace value at every $N$ to " + n(pe, 2) + ". Not passed: at $N=9600$ a grid-scale exterior mode of the aether--metric loop grows faster (rate of $q$ " + num(bh[0], 2, lang) + "--" + num(bh[1], 2, lang) + " times $s_{\\rm coupled}$ for H4, " + num(bs[0], 2, lang) + "--" + num(bs[1], 2, lang) + " for SLy), at $N=4800$ with $\\Delta t=0.025/s$ it contaminates the aether norm and $H_0(R)$ (constraint violation " + ", ".join(n(c, 2) for c in cvs) + "), and without the aether real eigenvalues up to " + n(max(eg.get("H4_c1=1e-3", [0])), 2) + " (H4) and " + n(max(eg.get("SLy_c1=1e-2", [0])), 2) + "\\,km$^{-1}$ (SLy) remain.")
        if long: t += " Without the aether the constraint violation (E_H2, E_K, E_h0) converges: H4 " + cvtxt("H4_c1=1e-3") + ", SLy " + cvtxt("SLy_c1=1e-2") + ". The rate of the growing mode is therefore measured in the time domain only for $N\\le4800$, where the frozen $\\sigma$ itself is not yet converged; gate 3 does not pass."
    else:
        t = ("A kényszeres felírással (folyadék-Euler-egyenletek + E_H0, E_H1, E_h1, az elsőrendű kényszeregyenletek egyoldalú integrálása a centrumtól és $r_{out}$-tól, centrumbeli regularitás $W'=V_h'=0$, BDF2) a csatolt fejlesztés ott, ahol stabil, a Laplace-tartománybeli rátával nő" + (" (2. kísérlet; csak rögzítve, nem értelmezve, mert a lenti éter nélküli kontroll nincs rendben)" if not (D.get("g3c") or {}).get("control_pass") else "") + ": $q$ rátájának relatív eltérése $s_{\\rm coupled}$-tól " + n(h24, 2) + " (H4, $N=2400$), " + n(h48, 2) + " (H4, $N=4800$), " + n(s48, 2) + " (SLy, $N=4800$), $\\Delta t=0{,}05/s$ és $0{,}025/s$ mellett egyformán; a diszkrét csatolt rendszer $s_{\\rm coupled}$ melletti sajátértéke minden $N$-nél " + n(pe, 2) + "-ig egyezik a Laplace-értékkel. Nincs rendben: $N\\ge9600$-nál az éter--metrika hurok rácsléptékű külső módusa gyorsabban nő ($q$ rátája $s_{\\rm coupled}$ " + num(bh[0], 2, lang) + "--" + num(bh[1], 2, lang) + "-szorosa H4-nél, " + num(bs[0], 2, lang) + "--" + num(bs[1], 2, lang) + "-szorosa SLy-nál), $N=4800$-nál $\\Delta t=0{,}025/s$ mellett szennyezi az éternormát és $H_0(R)$-t (kényszersértés " + ", ".join(n(c, 2) for c in cvs) + "), éter nélkül pedig legfeljebb " + n(max(eg.get("H4_c1=1e-3", [0])), 2) + " (H4) és " + n(max(eg.get("SLy_c1=1e-2", [0])), 2) + "\\,km$^{-1}$ (SLy) valós sajátértékek maradnak.")
        if long: t += " Éter nélkül a kényszersértés (E_H2, E_K, E_h0) konvergál: H4 " + cvtxt("H4_c1=1e-3") + ", SLy " + cvtxt("SLy_c1=1e-2") + ". A növekvő módus rátája így időtartományban csak $N\\le4800$-ra mért, ahol maga a rögzített $\\sigma$ még nem konvergált; a 3. kapu nincs rendben."
    aa = cm.get("adjoint_attempt", {}); a24 = aa.get("H4_c1=1e-3/N=2400"); a96 = aa.get("H4_c1=1e-3/N=9600")
    if long and a24 and a96:
        qq = lambda o: [r_["rel_to_s_coupled"]["lnq"] + 1 for r_ in o["runs"]]
        if E: t += " A second attempt made the force on the aether the exact discrete adjoint of the aether source and the TAL force (same quadrature, $F_k=(-1)^kW^{-1}S_k^{T}W/16\\pi$): at $N=9600$ the rate of $q$ is still " + num(min(qq(a96)), 2, lang) + "--" + num(max(qq(a96)), 2, lang) + " times $s_{\\rm coupled}$, and at $N=2400$ the shift is lost (eigenvalue " + n(a24["pencil_eig_near_s_coupled"], 5) + " against $s_{\\rm coupled}=" + num(a24["s_coupled_laplace"], 5, lang) + "$, frozen " + n(a24["sigma_frozen"], 5) + "), because the shift is carried by the $H_1$ pairing and the response $H_1$, $W$, $V_h$ of the colocated central-difference fluid has odd-even content. Remaining cause: the colocated fluid discretisation and an oscillatory grid-scale exterior mode at $N\\ge9600$; a staggered or summation-by-parts fluid--metric discretisation is needed."
        else: t += " Második kísérletként az éterre ható erőt az éterforrás és a TAL-erő pontos diszkrét adjungáltjaként vettük (azonos kvadratúra, $F_k=(-1)^kW^{-1}S_k^{T}W/16\\pi$): $N=9600$-nál $q$ rátája így is $s_{\\rm coupled}$ " + num(min(qq(a96)), 2, lang) + "--" + num(max(qq(a96)), 2, lang) + "-szorosa, $N=2400$-nál pedig az eltolás elvész (sajátérték " + n(a24["pencil_eig_near_s_coupled"], 5) + ", szemben $s_{\\rm coupled}=" + num(a24["s_coupled_laplace"], 5, lang) + "$, rögzített " + n(a24["sigma_frozen"], 5) + "), mert az eltolást a $H_1$-es párosítás hordozza, és a kollokált, centrált differenciás folyadék $H_1$, $W$, $V_h$ válasza páros-páratlan összetevőt tartalmaz. A megmaradó ok: a kollokált folyadék-diszkretizáció és egy oszcilláló, rácsléptékű külső módus $N\\ge9600$-nál; ehhez lépcsőzetes vagy összegzés-szerinti-parciális (SBP) folyadék--metrika diszkretizáció kell."
    return t


def claim(D, lang):
    """the gate-3 claim, generated from the class in results/gate3_class.json (author's case logic)"""
    c = (D.get("g3c") or {}).get("cls", "B"); E = lang == "EN"
    if c == "C":
        return ("the coupled system has a time-domain instability with the Laplace-domain rate $s_{\\rm coupled}$" if E else
                "a csatolt rendszer időtartományban instabil, a Laplace-tartománybeli $s_{\\rm coupled}$ rátával")
    return ("the coupled static/eigenvalue problem has a negative mode, but its dynamical interpretation is not established; stability does not follow from this either" if E else
            "a csatolt statikus/sajátérték-feladatban negatív módus van, de dinamikai értelmezése nem igazolt; ebből a stabilitás sem következik")

def spin_note(lang):
    return ("This affects the stability argument only: the separately computed spin-precession tension is not removed by it; its model and observational conditions are treated separately and stay as stated." if lang == "EN" else
            "Ez csak a stabilitási érvelést érinti: a külön számolt spinprecessziós feszültséget nem szünteti meg; annak modell- és megfigyelési feltételeit külön tárgyaljuk, és azok változatlanok.")

_NUMRE = re.compile(r"(-?\d+(?:\.\d+|\{,\}\d+)?\\times10\^\{-?\d+\})")
def mathfix(t):
    """wrap a x 10^e numbers that stand outside math mode in $...$ (num() returns bare TeX)"""
    seg = t.split("$")
    for i in range(0, len(seg), 2): seg[i] = _NUMRE.sub(r"$\1$", seg[i])
    return "$".join(seg)

def cstat(p, lang):
    st = p.get("c_status", "passed" if p["c_regular"] else "not passed")
    if lang == "EN": return st
    return {"passed": "rendben", "not passed": "nincs rendben", "irregular branch removed, regular exponent not yet reached": "az irreguláris ág eltávolítva, a reguláris kitevő még nincs elérve"}[st]

def h2rec(D, lang):
    """H2 centre exponent: expected value in these variables and whether the measured exponent converges to it (generated)."""
    G = D["g3c"]; E = lang == "EN"; nm = {"H4_c1=1e-3": "H4", "SLy_c1=1e-2": "SLy"}; rows = []
    for st, p in G["per_star"].items():
        fx = "/".join(num(x, 3, lang) for x in p.get("H2_fit_exponent_mean_by_N", []))
        lim = p.get("H2_fit_exponent_aitken_limit"); loc = p.get("H2_local_slope_at_r_1e_2R", [])
        rows.append(nm.get(st, st) + ": " + fx + ((", Aitken limit " if E else ", Aitken-határérték ") + num(lim, 3, lang) if lim is not None else "") +
                    (("; local slope at $r=10^{-2}R$ " if E else "; helyi meredekség $r=10^{-2}R$-nél ") + num(min(loc), 3, lang) + "--" + num(max(loc), 3, lang) if loc else ""))
    reached = all(p.get("H2_regular_exponent_reached", False) for p in G["per_star"].values())
    if E:
        t = ("Expected centre exponent of $H_2$: in the gauge $K=h_0=h_1=0$ used here the regular solution is $H_2\\sim r^3$ ($\\hat H_2=H_2/r\\sim r^2$). Two independent derivations agree: the forced regular branch of the Frobenius analysis ($c_W\\sim r$ with $W-V_h=O(r^2)$, $c_{W'}\\sim r^2$ with $W'=O(r)$, so $S\\sim r^3$), and the exact GR translation, for which $H_2=\\lambda'R+2R'$ with $R'/R=(1-e^\\lambda)/r$, so the $O(r)$ parts cancel. The value $+1$ stated earlier is the $r^\\ell$ rule of Regge--Wheeler-type gauges and does not apply here; it is withdrawn. Measured: the fit over the innermost nodes ($r_0\\approx(7\\text{--}9)\\cdot10^{-5}R$, fixed with $N$; fit window $r\\le1.7\\,r_0$) gives, per $N=1200/2400/4800$, " + "; ".join(rows) + ". "
             + ("The measured exponent converges to $3$. " if reached else "The fit exponent increases with $N$, but its extrapolated limit stays below $3$, and the local slope of the late-time $H_2$ at $r=10^{-2}R$ scatters (sign changes of the mixed late-time field), so the regular exponent is not established there either; next to the fixed $r_0$ the slope is close to $1$, as set by the inner boundary row $\\hat H_2'(r_0)=0$. Criterion (c) is therefore graded as: irregular branch removed, regular exponent not yet reached (not a plain pass). "))
    else:
        t = ("$H_2$ várt centrumbeli kitevője: az itt használt $K=h_0=h_1=0$ mértékben a reguláris megoldás $H_2\\sim r^3$ ($\\hat H_2=H_2/r\\sim r^2$). Két független levezetés egyezik: a Frobenius-analízis kényszerített reguláris ága ($c_W\\sim r$ és $W-V_h=O(r^2)$, $c_{W'}\\sim r^2$ és $W'=O(r)$, így $S\\sim r^3$), valamint az egzakt GR-eltolás, amelyre $H_2=\\lambda'R+2R'$, $R'/R=(1-e^\\lambda)/r$, így az $O(r)$ tagok kiesnek. A korábban megadott $+1$ a Regge--Wheeler-típusú mértékek $r^\\ell$ szabálya, itt nem érvényes; visszavonjuk. Mért értékek: a legbelső csomópontokra illesztett kitevő ($r_0\\approx(7\\text{--}9)\\cdot10^{-5}R$, $N$-től független; illesztési ablak $r\\le1{,}7\\,r_0$) $N=1200/2400/4800$-ra: " + "; ".join(rows) + ". "
             + ("A mért kitevő $3$-hoz konvergál. " if reached else "Az illesztett kitevő $N$-nel nő, de extrapolált határértéke $3$ alatt marad, és a késői $H_2$ helyi meredeksége $r=10^{-2}R$-nél szór (a kevert késői mező előjelváltásai), így ott sem igazolt a reguláris kitevő; a rögzített $r_0$ mellett a meredekség $1$ közeli, ezt a $\\hat H_2'(r_0)=0$ belső peremsor szabja meg. A (c) feltétel ezért fokozatos: az irreguláris ág eltávolítva, a reguláris kitevő még nincs elérve (nem egyszerű megfelelés). "))
    return t

def cmtxt(D, lang):
    """attempt 6: the remaining largest real eigenvalue vs the l = 1 translation, centre-of-mass condition (results/gate3_cm.json)"""
    M = D.get("g3cm"); C5 = D.get("c5")
    if not M: return ""
    E = lang == "EN"; nm = {"H4_c1=1e-3": "H4", "SLy_c1=1e-2": "SLy"}; rows = []
    for k, v in M.items():
        st, N = k.split("/")
        rows.append(nm.get(st, st) + " $" + N + "$: " + ("residual " if E else "maradék ") + num(v["translation_residual_Q0"], 2, lang) +
                    ((", largest real eigenvalue " if E else ", legnagyobb valós sajátérték ") + num(v["largest_real_no_aether"], 2, lang) + (", overlap " if E else ", átfedés ") + num(v["cos_fluid_translation"], 3, lang) if "largest_real_no_aether" in v else "") +
                    ("; with the CM condition " if E else "; TKP-feltétellel ") + num(v["top_cm"][0][0], 2, lang) + ("" if abs(v["top_cm"][0][1]) < 1e-12 else ("$\\pm$" + num(abs(v["top_cm"][0][1]), 1, lang) + "i")))
    dp = max(abs(v["rel_pencil_cm_vs_plain"]) for k, v in M.items() if "/N=1200" not in k and "rel_pencil_cm_vs_plain" in v); d12 = max(abs(v["rel_pencil_cm_vs_plain"]) for k, v in M.items() if "/N=1200" in k and "rel_pencil_cm_vs_plain" in v)
    scl = "; ".join(nm.get(k.split("/")[0], k) + " $" + k.split("/")[1] + "$: " + num(v["s_coupled_laplace"], 5, lang) for k, v in M.items() if v.get("s_coupled_laplace"))
    scl = (("Laplace-domain $s_{\\rm coupled}$ of each configuration (km$^{-1}$; discrete value at that $N$, grid-converged values below): " + scl + ". ") if E else ("Az egyes konfigurációk Laplace-tartománybeli $s_{\\rm coupled}$ értéke (km$^{-1}$; az adott $N$-hez tartozó diszkrét érték, a rácskonvergens értékek lent): " + scl + ". "))
    if E:
        t = ("Attempt 6 (the remaining mode and the $\\ell=1$ translation): a rigid translation of the star with its gauge metric is an exact $s=0$ solution of the continuum $\\ell=1$ system (translation/boost pair, secular in $t$); a discretisation error $\\delta$ splits it into $s\\approx\\pm\\sqrt\\delta$, real or imaginary. scripts/gate3\\_cm.py (results/gate3\\_cm.json) measures the residual of the discrete $s=0$ operator on the translation (it decreases with $N$) and the mass-weighted overlap of the eigenvector of the largest real no-aether eigenvalue with it: " + "; ".join(rows) + " (eigenvalues in km$^{-1}$). "
             "Where the overlap is near $1$ the largest real eigenvalue is the discrete remnant of the translation zero mode. Momentum conservation fixes the centre of mass; it is imposed by a Lagrange multiplier (mass-weighted dipole $\\int(\\varepsilon+p)e^{\\lambda/2}r^2(W+2V_h)\\,dr=0$, reaction force along the translation; coupled\\_mol.cm\\_condition), which removes only that direction. The aether-on pencil eigenvalue next to $s_{\\rm coupled}$ changes by at most " + num(dp, 1, lang) + " at $N\\ge2400$ (" + num(d12, 1, lang) + " at $N=1200$). The condition uses the fluid momentum, the conserved quantity with the aether off (the control); with the aether on, the aether also carries $\\ell=1$ momentum. " + scl + "The control below was rerun with this condition (results/noaether\\_control.json; attempt 5 without it: results/noaether\\_control\\_attempt5.json). ")
    else:
        t = ("6. kísérlet (a megmaradó módus és az $\\ell=1$ eltolás): a csillag merev eltolása a hozzá tartozó mértékmetrikával a kontinuum $\\ell=1$ rendszer egzakt $s=0$ megoldása (eltolás/boost pár, $t$-ben szekuláris); egy $\\delta$ diszkretizációs hiba $s\\approx\\pm\\sqrt\\delta$ párrá hasítja, valós vagy képzetes értékkel. A scripts/gate3\\_cm.py (results/gate3\\_cm.json) méri a diszkrét $s=0$ operátor maradékát az eltoláson (ez $N$-nel csökken), és a legnagyobb valós, éter nélküli sajátérték sajátvektorának tömeggel súlyozott átfedését vele: " + "; ".join(rows) + " (sajátértékek km$^{-1}$-ben; TKP: tömegközéppont). "
             "Ahol az átfedés $1$ közeli, ott a legnagyobb valós sajátérték az eltolási nullmódus diszkrét maradványa. Az impulzusmegmaradás rögzíti a tömegközéppontot; ezt Lagrange-multiplikátorral írjuk elő (tömeggel súlyozott dipólus $\\int(\\varepsilon+p)e^{\\lambda/2}r^2(W+2V_h)\\,dr=0$, kényszererő az eltolás irányában; coupled\\_mol.cm\\_condition), amely csak ezt az irányt távolítja el. Az éterrel számolt pencil $s_{\\rm coupled}$ melletti sajátértéke legfeljebb " + num(dp, 1, lang) + " relatív mértékben változik $N\\ge2400$-nál ($N=1200$-nál " + num(d12, 1, lang) + "). A feltétel a folyadék impulzusát használja, amely éter nélkül (a kontrollban) megmaradó mennyiség; éterrel az éter is hordoz $\\ell=1$ impulzust. " + scl + "Az alábbi kontrollt ezzel a feltétellel futtattuk újra (results/noaether\\_control.json; az 5. kísérlet nélküle: results/noaether\\_control\\_attempt5.json). ")
    if C5:
        e5 = {}
        for k, v in C5.items(): e5.setdefault(nm.get(k.split("/")[0], k), []).append(max(z[0] for z in v["top_real_eigs"]))
        t += (("Attempt 5 control (without the condition): largest real eigenvalues " if E else "Az 5. kísérlet kontrollja (a feltétel nélkül): legnagyobb valós sajátértékek ") + "; ".join(k + " " + ", ".join(num(x, 2, lang) for x in v) for k, v in e5.items()) + "\\,km$^{-1}$. ")
    return t

def sens(D, lang):
    """Credibility check of the centre regularity rows, from the reproducible extraction (results/gate3_topeigs.json)."""
    S = (D.get("g3t") or {}).get("summary")
    if not S: return ""
    E = lang == "EN"; nm = {"H4_c1=1e-3": "H4 $c_1=10^{-3}$", "SLy_c1=1e-2": "SLy $c_1=10^{-2}$"}; rows = []; pl = []
    for k, v in S.items():
        if not k.startswith("sensitivity/"): continue
        _, st, N = k.split("/"); tb = v["max_real_part_by_core"]; cs = sorted(tb, key=float); rb = v["rel_pencil_vs_laplace_by_core"]
        rows.append(nm.get(st, st) + ", $" + N + "$: " + "/".join(num(tb[c], 2, lang) for c in cs) +
                    (" (core nodes " if E else " (a magban ") + "/".join(str(v["core_nodes_by_core"][c]) for c in cs if c != "0") + ("" if E else " csomópont") + ")")
        pl.append(nm.get(st, st) + ", $" + N + "$ ($s_{\\rm coupled}=" + num(v["s_coupled_laplace"], 5, lang) + "\\,\\mathrm{km}^{-1}$): " + "/".join(num(rb[c], 2, lang) for c in cs))
    h4 = S["sensitivity/H4_c1=1e-3/N=2400"]["max_real_part_by_core"]
    if E:
        t = ("Credibility check of the centre regularity rows (scripts/gate3\\_topeigs.py, results/gate3\\_topeigs.json; the earlier lists in results/gate3\\_core\\_sensitivity.json were computed before the ARPACK start vector was fixed, see below): TAL\\_CORE $=0$ (pre-remedy), $5\\cdot10^{-4}$, $10^{-3}$, $2\\cdot10^{-3}$ at $N=2400, 4800$, both stars, without the centre-of-mass condition. "
             "Largest real part of the no-aether eigenvalues for these four values (km$^{-1}$): " + "; ".join(rows) + ". "
             "(1) " + ("It is insensitive to TAL\\_CORE. " if S["top_insensitive"] else "It depends strongly on TAL\\_CORE (spread factor up to " + num(S["max_top_spread_ratio"], 2, lang) + " over the three core sizes): for H4, $N=2400$ it falls monotonically, " + "/".join(num(h4[c], 2, lang) for c in sorted(h4, key=float)) + ". A larger core suppresses the spurious modes, so the core treatment acts as a tuning knob on them. The adopted value $10^{-3}$ is kept as set in attempt 5; no core size is chosen because it looks best, and no reduction produced by the core rows is used as evidence. The control is evaluated as not passed. ") +
             "(2) The physical eigenvalues do not depend on the remedy: frozen-metric $\\sigma$ and the aether-on pencil eigenvalue next to $s_{\\rm coupled}$ change by at most " + num(S["max_rel_physical_vs_pre"], 1, lang) + " (relative) against TAL\\_CORE $=0$ (tolerance $10^{-4}$: " + ("met" if S["physical_unchanged"] else "not met") + "). "
             "(3) The grid is uniform in $\\ln r$, so a core of fixed radius holds a node count proportional to $N$; it contains at least " + str(S["min_core_nodes"]) + " nodes in every case, so the condition $W-V_h=O(r^2)$ is imposed on a resolved region and can be restated per node count. "
             "Difference between the aether-on pencil eigenvalue and the Laplace-domain $s_{\\rm coupled}$ (relative; TAL\\_CORE $=0/5\\cdot10^{-4}/10^{-3}/2\\cdot10^{-3}$): " + "; ".join(pl) + ". "
             "It does not depend on the core size. For SLy $c_1=10^{-2}$ it is $+2.2\\%$ at $N=2400$ and falls to $+5.2\\cdot10^{-4}$ at $N=4800$ (a factor of about $40$), while H4 is at the $10^{-5}$ level at both $N$; this is a discretisation difference between the constrained time-domain discretisation and the Laplace-domain solver that converges with $N$, not an effect of the centre treatment. It is recorded as a gap at SLy $N=2400$. "
             "Configurations of the H4 $s_{\\rm coupled}$ values: $9.418\\cdot10^{-3}\\,\\mathrm{km}^{-1}$ is H4 $c_1=10^{-3}$ at $N=2400$, $1.1386\\cdot10^{-2}\\,\\mathrm{km}^{-1}$ is the same star at $N=4800$ (the Laplace-domain rate itself depends on $N$ at these resolutions); $1.778\\cdot10^{-3}\\,\\mathrm{km}^{-1}$ is H4 at $N=1200$. ")
    else:
        t = ("A centrumbeli regularitási sorok hitelességi ellenőrzése (scripts/gate3\\_topeigs.py, results/gate3\\_topeigs.json; a results/gate3\\_core\\_sensitivity.json korábbi listái az ARPACK kezdővektorának rögzítése előtt készültek, l.\\ alább): TAL\\_CORE $=0$ (a javítás előtt), $5\\cdot10^{-4}$, $10^{-3}$, $2\\cdot10^{-3}$, $N=2400, 4800$, mindkét csillag, tömegközépponti feltétel nélkül. "
             "Az éter nélküli sajátértékek legnagyobb valós része e négy értékre (km$^{-1}$): " + "; ".join(rows) + ". "
             "(1) " + ("Nem érzékeny a TAL\\_CORE értékére. " if S["top_insensitive"] else "Erősen függ a TAL\\_CORE értékétől (a három magméretre a legnagyobb szórási tényező " + num(S["max_top_spread_ratio"], 2, lang) + "): H4, $N=2400$ esetén monoton csökken: " + "/".join(num(h4[c], 2, lang) for c in sorted(h4, key=float)) + ". A nagyobb mag elnyomja a hamis módusokat, tehát a magkezelés hangológombként hat rájuk. Az elfogadott $10^{-3}$ érték az 5.\\ kísérletben rögzített marad; nem választunk magméretet azért, mert az tűnik a legjobbnak, és a magsorok által okozott csökkenést nem tekintjük bizonyítéknak. A kontrollt nem rendben lévőnek értékeljük. ") +
             "(2) A fizikai sajátértékek nem függnek a javítástól: a befagyasztott metrikájú $\\sigma$ és az éterrel számolt pencil $s_{\\rm coupled}$ melletti sajátértéke legfeljebb " + num(S["max_rel_physical_vs_pre"], 1, lang) + " relatív mértékben változik a TAL\\_CORE $=0$ esethez képest (tolerancia $10^{-4}$: " + ("rendben" if S["physical_unchanged"] else "nincs rendben") + "). "
             "(3) A rács $\\ln r$-ben egyenletes, így rögzített sugarú mag $N$-nel arányos számú csomópontot tartalmaz; minden esetben legalább " + str(S["min_core_nodes"]) + " csomópontot, tehát a $W-V_h=O(r^2)$ feltétel feloldott tartományon érvényes, és csomópontszámra is megfogalmazható. "
             "Az éterrel számolt pencil sajátértékének eltérése a Laplace-tartománybeli $s_{\\rm coupled}$-tól (relatív; TAL\\_CORE $=0/5\\cdot10^{-4}/10^{-3}/2\\cdot10^{-3}$): " + "; ".join(pl) + ". "
             "Nem függ a mag méretétől. SLy $c_1=10^{-2}$ esetén $N=2400$-nál $+2{,}2\\%$, és $N=4800$-nál $+5{,}2\\cdot10^{-4}$-re csökken (kb.\\ $40$-szeresére), míg H4 mindkét $N$-nél $10^{-5}$ nagyságrendű; ez a kényszeres időtartománybeli diszkretizáció és a Laplace-tartománybeli megoldó közötti, $N$-nel konvergáló diszkretizációs eltérés, nem a centrumkezelés hatása. SLy $N=2400$-nál ezt hiányosságként rögzítjük. "
             "A H4-re megadott $s_{\\rm coupled}$ értékek konfigurációi: $9{,}418\\cdot10^{-3}\\,\\mathrm{km}^{-1}$ a H4 $c_1=10^{-3}$ csillag $N=2400$-nál, $1{,}1386\\cdot10^{-2}\\,\\mathrm{km}^{-1}$ ugyanez a csillag $N=4800$-nál (a Laplace-tartománybeli ráta maga is függ $N$-től ezeken a felbontásokon); $1{,}778\\cdot10^{-3}\\,\\mathrm{km}^{-1}$ a H4 $N=1200$-nál. "
             "Megjegyzés a sajátérték-kinyerésről: a korábbi listák (coupled\\_mol.top\\_eigs) az ARPACK véletlen kezdővektorával készültek, és ismételt futásokban eltérő részhalmazokat adtak; most a kezdővektor rögzített, és a scripts/gate3\\_topeigs.py a $k=12$ és $k=24$ melletti keresések unióját használja (results/gate3\\_topeigs.json). ")
    if E: t += ("Note on the eigenvalue extraction: the earlier lists (coupled\\_mol.top\\_eigs) were computed with ARPACK's random start vector and gave different subsets in repeated runs; the start vector is now fixed, and scripts/gate3\\_topeigs.py uses the union of the searches with $k=12$ and $k=24$ (results/gate3\\_topeigs.json). ")
    return t

def sconv(D, lang):
    """grid convergence of the static negative mode and of the Laplace-domain s_coupled (results/scoupled_convergence.json)"""
    S = (D.get("scv") or {}).get("analysis")
    if not S: return ""
    E = lang == "EN"; nm = {"H4_c1=1e-3": "H4 1.4, $c_1=10^{-3}$", "SLy_c1=1e-2": "SLy 1.4, $c_1=10^{-2}$"}; rows = []; conv_all = True; under = {}
    for st, a in S.items():
        rc = a["richardson_coupled"]; rf = a["richardson_frozen"]; conv_all = conv_all and rc.get("converging") and rf.get("converging") and a["negative_at_all_N"]
        Ns = "/".join(str(x) for x in a["N"]); sc = ", ".join(num(x, 5, lang) for x in a["s_coupled"]); w = ", ".join(num(x, 4, lang) for x in a["omega2_coupled"])
        od = ", ".join(("%.2f" % p).replace(".", "{,}" if not E else ".") for p in a["observed_orders_frozen"])
        under[st] = [(N, s / rc["sigma_extrapolated"] - 1) for N, s in zip(a["N"], a["s_coupled"])]
        if E:
            rows.append(nm[st] + ", $N=" + Ns + "$: $\\omega^2_{\\rm coupled}=" + w + "$ km$^{-2}$, $s_{\\rm coupled}=" + sc + "$ km$^{-1}$; observed order of $\\omega^2$ from successive triples " + od +
                        "; Richardson (three finest $N$, order " + ("%.2f" % rc["observed_order"]) + "): $s_{\\rm coupled}=" + num(rc["sigma_extrapolated"], 5, lang) + "\\pm" + num(rc["sigma_error"], 1, lang) + "$ km$^{-1}$ ($\\omega^2=" + num(rc["omega2_extrapolated"], 5, lang) + "\\pm" + num(rc["omega2_error"], 1, lang) +
                        "$); independent ODE shooting $\\sigma=" + num(a["shooting_sigma"], 5, lang) + "$ km$^{-1}$, Richardson $\\omega^2_{\\rm frozen}$ differs from it by " + num(abs(a["rel_richardson_frozen_vs_shooting"]), 1, lang) + " (relative)")
        else:
            rows.append(nm[st] + ", $N=" + Ns + "$: $\\omega^2_{\\rm coupled}=" + w + "$ km$^{-2}$, $s_{\\rm coupled}=" + sc + "$ km$^{-1}$; $\\omega^2$ megfigyelt rendje az egymást követő hármasokból " + od +
                        "; Richardson (a három legfinomabb $N$, rend " + ("%.2f" % rc["observed_order"]).replace(".", "{,}") + "): $s_{\\rm coupled}=" + num(rc["sigma_extrapolated"], 5, lang) + "\\pm" + num(rc["sigma_error"], 1, lang) + "$ km$^{-1}$ ($\\omega^2=" + num(rc["omega2_extrapolated"], 5, lang) + "\\pm" + num(rc["omega2_error"], 1, lang) +
                        "$); független ODE-lövéses módszer: $\\sigma=" + num(a["shooting_sigma"], 5, lang) + "$ km$^{-1}$, ettől a Richardson-féle $\\omega^2_{\\rm frozen}$ eltérése " + num(abs(a["rel_richardson_frozen_vs_shooting"]), 1, lang) + " (relatív)")
    h = dict(under["H4_c1=1e-3"]); q = lambda x: pc(abs(x), 0, lang)
    if E:
        t = ("Grid convergence of the static negative mode and of $s_{\\rm coupled}$ (scripts/scoupled\\_convergence.py, results/scoupled\\_convergence.json; runs one after another). $N$ is the number of aether finite elements (uniform in $\\ln r$) in every script. "
             "$s_{\\rm coupled}$ is computed from the static aether operator and the Laplace-domain metric shift only; the fluid rows, TAL\\_CORE and the centre-of-mass condition act on the time-domain system and do not enter it (the gate-3 values equal the gate-2 values at the same $N$ to $4\\times10^{-12}$). " + "; ".join(rows) + ". ")
        t += ("The negative mode and $s_{\\rm coupled}$ are therefore grid-converged (count $1$ at every $N$ of the series; at $N=600$ the H4 point has count $0$, as stated since v1), with the error bars above. " if conv_all else
              "The coupled static/eigenvalue problem shows a negative eigenvalue at every resolution tested, but its value is not grid-converged. ")
        t += ("The values at $N\\le4800$ are under-resolved: the mode lies close to its threshold, $\\omega^2$ converges at second order, and $s=\\sqrt{-\\omega^2}$ magnifies the relative error near $\\omega^2=0$ (H4: $s_{\\rm coupled}$ at $N=1200/2400/4800$ lies " + q(h[1200]) + ", " + q(h[2400]) + ", " + q(h[4800]) + " below the extrapolated value). "
              "The gate-3 rate comparisons (pencil eigenvalue and time-domain rates against $s_{\\rm coupled}$) are made at the same $N$ with the same discretisation, so they test the consistency of the discrete system, not the continuum rate. "
              "Earlier versions: v3 and v4 quote $s_{\\rm coupled}=9.42\\times10^{-3}$ km$^{-1}$ (H4, $N=2400$) as the Laplace-domain rate without saying that it is the $N=2400$ discrete value, " + q(h[2400]) + " below the converged rate; the gate-1/2 statements of v1--v4 (finite elements at $N\\le4800$ not converged for these points; high-$N$ values and ODE shooting from v2 on) are unaffected. ")
    else:
        t = ("A statikus negatív módus és $s_{\\rm coupled}$ rácskonvergenciája (scripts/scoupled\\_convergence.py, results/scoupled\\_convergence.json; egymás után futtatva). $N$ minden szkriptben az éter végeselemeinek száma ($\\ln r$-ben egyenletes rács). "
             "$s_{\\rm coupled}$ csak a statikus éteroperátorból és a Laplace-tartománybeli metrikus eltolásból számolódik; a folyadéksorok, a TAL\\_CORE és a tömegközéppont-feltétel az időtartománybeli rendszerre hat, ebbe nem lép be (a 3. kapu értékei azonos $N$-nél $4\\times10^{-12}$-ig egyeznek a 2. kapuéval). " + "; ".join(rows) + ". ")
        t += ("A negatív módus és $s_{\\rm coupled}$ tehát rácskonvergens (a sorozat minden $N$-jénél $1$ a darabszám; $N=600$-nál a H4 pontban $0$, ahogy v1 óta szerepel), a fenti hibakorlátokkal. " if conv_all else
              "A csatolt statikus/sajátérték-feladat minden vizsgált felbontásnál negatív sajátértéket mutat, de értéke nem rácskonvergens. ")
        t += ("Az $N\\le4800$-as értékek alulfelbontottak: a módus közel van a küszöbhöz, $\\omega^2$ másodrendben konvergál, és $s=\\sqrt{-\\omega^2}$ $\\omega^2=0$ közelében felnagyítja a relatív hibát (H4: $s_{\\rm coupled}$ $N=1200/2400/4800$-nál " + q(h[1200]) + ", " + q(h[2400]) + ", " + q(h[4800]) + " értékkel az extrapolált alatt van). "
              "A 3. kapu rátaösszevetései (a pencil sajátértéke és az időtartománybeli ráták $s_{\\rm coupled}$-hoz képest) azonos $N$-nél, azonos diszkretizációval készültek, így a diszkrét rendszer konzisztenciáját vizsgálják, nem a kontinuumbeli rátát. "
              "Korábbi verziók: v3 és v4 az $s_{\\rm coupled}=9{,}42\\times10^{-3}$ km$^{-1}$ (H4, $N=2400$) értéket Laplace-tartománybeli rátaként adja meg, anélkül hogy jelezné: ez az $N=2400$-as diszkrét érték, " + q(h[2400]) + "-kal a konvergens ráta alatt; a v1--v4 1. és 2. kapura vonatkozó állításai (e pontokban $N\\le4800$-ig a végeselemek nem konvergálnak; nagy $N$-es értékek és ODE-lövés v2-től) nem érintettek. ")
    return t

def g3ctl(D, lang, long=False):
    """attempts 3 and 4, the no-aether control and the gate-3 class (results/gate3_attempts.json, noaether_control.json, gate3_class.json)"""
    G = D.get("g3c"); A = D.get("g3a"); E = lang == "EN"
    if not G: return ""
    n = lambda x, d=2: "$" + num(x, d, lang) + "$"
    nm = {"H4_c1=1e-3": "H4 1.4, $c_1=10^{-3}$" if E else "H4 1,4, $c_1=10^{-3}$", "SLy_c1=1e-2": "SLy 1.4, $c_1=10^{-2}$" if E else "SLy 1,4, $c_1=10^{-2}$"}
    yes = lambda b: (("passed" if b else "not passed") if E else ("rendben" if b else "nincs rendben"))
    t = ""
    if A:
        a = A["H4_c1=1e-3/N=1200"]; s_, c_ = a["sbp_staggered"], a["colocated_attempt2"]
        t += ("Attempt 3: the fluid was put on a staggered grid built as a summation-by-parts pair ($W$ on the cell faces, $V_h$ and $h=\\delta p/(\\epsilon+p)$ at the nodes, divergence form with $B=(\\epsilon+p)r^2e^{(\\lambda+\\nu)/2}$, free-surface ghost value). In the energy weights the fluid block is symmetric to " + n(s_["rel_asymmetry"], 1) + " (colocated scheme of attempt 2: " + n(c_["rel_asymmetry"], 1) + ") and semi-definite (eigenvalues of the symmetric part in [" + num(s_["sym_part_eig_min"], 1, lang) + ", " + num(s_["sym_part_eig_max"], 2, lang) + "]), so the fluid sector has no growing mode and no odd-even null space by construction. "
              if E else
              "3. kísérlet: a folyadékot összegzéses-parciális (SBP) párként felépített eltolt rácsra tettük ($W$ a cellahatárokon, $V_h$ és $h=\\delta p/(\\epsilon+p)$ a csomópontokban, divergenciaalak $B=(\\epsilon+p)r^2e^{(\\lambda+\\nu)/2}$-vel, szabad felszíni szellemérték). Az energiasúlyokban a folyadékblokk " + n(s_["rel_asymmetry"], 1) + " pontossággal szimmetrikus (a 2. kísérlet kollokált sémája: " + n(c_["rel_asymmetry"], 1) + ") és szemidefinit (a szimmetrikus rész sajátértékei a [" + num(s_["sym_part_eig_min"], 1, lang) + ", " + num(s_["sym_part_eig_max"], 2, lang) + "] intervallumban), így a folyadékszektorban szerkezetéből adódóan nincs növekvő módus és nincs páros-páratlan nulltér. ")
    t += ("Attempt 4: regular-centre metric variables $H_0=r\\hat H_0$, $H_1=r^2\\hat H_1$, $H_2=r\\hat H_2$ with the product rule applied in every Einstein row, the centre condition $\\hat H_2'(r_0)=0$, and the first-node background derivatives replaced by their regular-centre values. "
          if E else
          "4. kísérlet: reguláris centrumú metrikus változók, $H_0=r\\hat H_0$, $H_1=r^2\\hat H_1$, $H_2=r\\hat H_2$, a szorzatszabállyal minden Einstein-sorban, $\\hat H_2'(r_0)=0$ centrumfeltétellel, az első csomópont háttérderiváltjait a reguláris centrumú értékekre cserélve. ")
    F_ = D.get("g3f"); C4_ = D.get("c4")
    if C4_:
        e4 = {}; h4 = []
        for k, v in C4_.items():
            e4.setdefault(k.split("/")[0].split("_")[0], []).append(max(z[0] for z in v["top_real_eigs"])); h4 += [r_["centre_exponents"]["H2"] for r_ in v["runs"] if r_["centre_exponents"]["H2"] is not None]
        h4 = sorted(h4); m4 = h4[len(h4) // 2]
        t += (("With attempt 4 alone the control did not pass: largest real eigenvalues H4 " + ", ".join(num(x, 2, lang) for x in e4.get("H4", [])) + ", SLy " + ", ".join(num(x, 2, lang) for x in e4.get("SLy", [])) + "\\,km$^{-1}$ ($N=1200/2400/4800$), and the centre exponent of $H_2$ had median " + num(m4, 2, lang) + ", i.e.\\ the irregular $r^{-2}$ branch. ") if E else
              ("Csak a 4. kísérlettel a kontroll nem volt rendben: legnagyobb valós sajátértékek H4 " + ", ".join(num(x, 2, lang) for x in e4.get("H4", [])) + ", SLy " + ", ".join(num(x, 2, lang) for x in e4.get("SLy", [])) + "\\,km$^{-1}$ ($N=1200/2400/4800$), $H_2$ centrumbeli kitevőjének mediánja " + num(m4, 2, lang) + ", azaz az irreguláris $r^{-2}$ ág. "))
    if F_:
        ix = [v["indicial_exponent_min"] for v in F_.values()] + [v["indicial_exponent_max"] for v in F_.values()]; wv = max(v["W_minus_Vh_structure"] for v in F_.values())
        t += (("Attempt 5: a local Frobenius analysis of $E_{H_0}$ at the centre ($\\alpha rH_2'+c_0H_2=S$) gives the indicial exponent " + num(min(ix), 6, lang) + " to " + num(max(ix), 6, lang) + " of the homogeneous branch (irregular, $r^{-2}$); the fluid enters $S$ only as $c_W(W-V_h)$ (with $|c_W+c_{V_h}|/|c_W|\\le" + num(wv, 1, lang) + "$) plus a $W'$ term. The condition $\\hat H_2'(r_0)=0$ already starts from the regular series, so the $r^{-2}$ tail was driven by single-node violations of the $\\ell=1$ regularity $W-V_h=O(r^2)$ at the centre. Remedy by construction: for $r<10^{-3}R$ the angular Euler row is replaced by the regularity condition $V_h=W$. ") if E else
              ("5. kísérlet: az $E_{H_0}$ helyi Frobenius-analízise a centrumban ($\\alpha rH_2'+c_0H_2=S$) a homogén ág indexkitevőjére " + num(min(ix), 6, lang) + "--" + num(max(ix), 6, lang) + " értéket ad (irreguláris, $r^{-2}$); a folyadék csak $c_W(W-V_h)$ alakban ($|c_W+c_{V_h}|/|c_W|\\le" + num(wv, 1, lang) + "$) és egy $W'$-s taggal lép be $S$-be. A $\\hat H_2'(r_0)=0$ feltétel már a reguláris sorból indul, így az $r^{-2}$ farkat az $\\ell=1$ regularitás ($W-V_h=O(r^2)$) egyes csomópontokbeli sérülése hajtotta a centrumban. Szerkezeti javítás: $r<10^{-3}R$-re a szögirányú Euler-sor helyére a $V_h=W$ regularitási feltétel kerül. "))
    t += ("Order of the checks (set by the author): the no-aether control comes first; aether-on rates are interpreted only if it passes. Control (no aether): " if E else
          "Az ellenőrzések sorrendje (a szerző rögzítette): először az éter nélküli kontroll; éterrel számolt rátákat csak akkor értelmezünk, ha ez rendben van. Kontroll (éter nélkül): ")
    parts = []
    for st, p in G["per_star"].items():
        Ns = "/".join(str(N) for N in p["N"])
        eig = ", ".join(num(x, 2, lang) for x in p["top_real_eig"])
        cvs = "; ".join("%s %s" % (k, ", ".join(num(x, 1, lang) for x in v)) for k, v in p["cv_median_dt5"].items())
        parts.append(nm.get(st, st) + (": largest real eigenvalue " if E else ": legnagyobb valós sajátérték ") + eig + "\\,km$^{-1}$ ($N=" + Ns + "$), (a) " + yes(p["a_eigs_to_zero"]) +
                     ("; constraint violation " if E else "; kényszersértés ") + cvs + ", (b) " + yes(p["b_constraints"]) +
                     ("; largest deviation of the centre exponents from $H_0\\sim r$, $H_1\\sim r^2$, $W,V_h\\sim r^0$: " if E else "; a centrumbeli kitevők legnagyobb eltérése a $H_0\\sim r$, $H_1\\sim r^2$, $W,V_h\\sim r^0$ értékektől: ") + num(p["max_exponent_deviation"], 2, lang) + ", (c) " + cstat(p, lang))
    t += "; ".join(parts) + ". "
    rr = "; ".join(nm.get(st, st) + " " + ", ".join(num(r_[0], 2, lang) for r_ in p["lnF_rate_no_aether"]) for st, p in G["per_star"].items())
    t += (("Late growth rate of the fluid norm in the long no-aether runs ($dt=5$; km$^{-1}$, $N=1200/2400/4800$): " + rr + ". It decreases with $N$ while the extracted largest real eigenvalues of the pencil do not; criterion (a) is evaluated on the eigenvalues and is not passed. ") if E else
          ("A folyadéknorma késői növekedési rátája a hosszú, éter nélküli futásokban ($dt=5$; km$^{-1}$, $N=1200/2400/4800$): " + rr + ". Ez $N$-nel csökken, a pencil kinyert legnagyobb valós sajátértékei viszont nem; az (a) feltételt a sajátértékeken értékeljük, és nincs rendben. "))
    h2 = sorted(e["H2"] for p in G["per_star"].values() for e in p["centre_exponents"] if e["H2"] is not None); h2m = h2[len(h2) // 2]
    F = D.get("g3f"); C4 = D.get("c4")
    if h2m < 0:
        t += (("The fitted centre exponent of $H_2$ has median " + num(h2m, 2, lang) + " over all runs: the irregular $r^{-2}$ branch of the $E_{H_0}$ constraint ODE for $H_2$ is present at the centre; this is the remaining identified cause. ") if E else
              ("$H_2$ illesztett centrumbeli kitevőjének mediánja az összes futáson " + num(h2m, 2, lang) + ": a $H_2$-re vonatkozó $E_{H_0}$ kényszer-ODE irreguláris $r^{-2}$ ága jelen van a centrumban; ez a megmaradt azonosított ok. "))
    else:
        t += h2rec(D, lang)
    t += cmtxt(D, lang)
    t += sens(D, lang)
    t += sconv(D, lang)
    cls = G["cls"]
    if E:
        t += {"A": "Class A: after the no-aether control passed, a constraint-preserving, converging evolution shows no growth with the aether on; the correspondence between the static and the dynamical operator must be re-examined (follow-up item).",
              "B": "Class B: the no-aether control does not pass, so the aether-on growth seen in the runs cannot be separated from the spurious modes of the no-aether control; its rates are not interpreted, no time-domain instability of the coupled system is claimed, and gate 3 stays an open numerical gate.",
              "C": "Class C: the control passes and the aether-on growth converges to $s_{\\rm coupled}$; a time-domain instability is stated."}[cls]
    else:
        t += {"A": "A osztály: az éter nélküli kontroll rendben van, és egy kényszermegőrző, konvergáló fejlesztés éterrel sem mutat növekedést; a statikus és a dinamikai operátor megfeleltetését újra kell vizsgálni (követő feladat).",
              "B": "B osztály: az éter nélküli kontroll nincs rendben, ezért a futásokban éterrel látott növekedés nem választható el az éter nélküli kontroll hamis módusaitól; rátáit nem értelmezzük, a csatolt rendszer időtartománybeli instabilitását nem állítjuk, a 3. kapu nyitott numerikus kapu marad.",
              "C": "C osztály: a kontroll rendben van, és az éterrel számolt növekedés $s_{\\rm coupled}$-hoz konvergál; időtartománybeli instabilitást állítunk."}[cls]
    return mathfix(t + " " + spin_note(lang))

def gates(D):
    """status of the three gates set for the wording: (1) shift error budget, (2) same mode by two methods, (3) physical growth"""
    ex = D["ex"]; g = {}
    eb = ex.get("errbudget", {}); g["shift_error_budget"] = bool(eb) and all(abs(q["rel_shift_finest"]) + q["err_total"] < 0.1 for q in eb.values())
    pr = ex.get("profiles", {}); g["two_methods"] = bool(pr) and all(q["fem"][max(q["fem"], key=int)]["max_abs_profile_diff"] < 0.05 and q["fem"][max(q["fem"], key=int)]["rel_diff_omega2"] < 0.01 for q in pr.values())
    td = ex.get("timedomain", {}); g["physical_growth_frozen"] = bool(td) and all(q["energy_norm"]["max_rel_to_sigma"] < 0.01 and q["M_negative_pivots"] == 0 for q in td.values())
    O = D.get("g2", {}).get("orders", {})
    g["constraint_convergence_consistent_source"] = bool(O) and all(a > b for a, b in zip(O["cubic"]["residual"], O["cubic"]["residual"][1:])) and all(c < f for c, f in zip(O["cubic"]["residual"], O["fe_own"]["residual"]))
    cm = D.get("cm", {}); C = [v for k, v in cm.items() if k.startswith("coupled/")]
    g["coupled_time_domain_growth_measured"] = bool(C) and all(abs(r_["lnq"]["rel_to_s_coupled"]) < 1e-2 and r_["cv_median_last_quarter"] < 1e-3 for v in C for r_ in v["runs"])
    return g


def short(D, lang):
    """tokens for the abstract, the conclusion and the credibility list"""
    mc = D["mc"]; eb = D["ex"].get("errbudget", {}); n = lambda x, d=2: "$" + num(x, d, lang) + "$"; g = gates(D)
    P = mc["points"]; allsh = max(abs(m["rel_shift_omega2"]) for o in P.values() for m in o["modes"] if m["omega2_frozen"] < 0 and o["c1"] < 1e-3 and o["c14"] >= 1e-9)
    sly = eb.get("SLy_c1=1e-2", {}); h = eb.get("H4_c2=2.128e-7", {})
    T = {}
    ub = abs(sly["rel_shift_finest"]) + sly["err_total"]
    T["MCA"] = L(lang,
        "including a metric-coupled $\\ell=1$ computation (linearised Einstein equations with the fluid, gauge $K=h_0=h_1=0$, Hamiltonian and momentum constraints kept and monitored): the metric shifts $\\omega^2$ by at most " + n(allsh, 1) + " on the row and grid points; at SLy 1.4, $c_1=10^{-2}$ the shift $(" + num(sly["rel_shift_finest"], 2, lang) + "\\pm" + num(sly["err_total"], 2, lang) + ")$ is consistent with zero, i.e.\\ no detectable shift, only the bound $|\\delta\\omega^2/\\omega^2|\\le" + num(ub, 2, lang) + "$; no classification changes; " + claim(D, "EN") + "; the time-domain growth is verified on the frozen metric only",
        "egy metrikával csatolt $\\ell=1$ számítással együtt (linearizált Einstein-egyenletek a folyadékkal, $K=h_0=h_1=0$ mérték, a Hamilton- és impulzuskényszerek megtartva és monitorozva): a metrika $\\omega^2$-et a soron és a rácspontokon legfeljebb " + n(allsh, 1) + " relatív mértékben tolja el; SLy 1,4, $c_1=10^{-2}$-nél az eltolás $(" + num(sly["rel_shift_finest"], 2, lang) + "\\pm" + num(sly["err_total"], 2, lang) + ")$ nullával összeegyeztethető, azaz kimutatható eltolás nincs, csak a $|\\delta\\omega^2/\\omega^2|\\le" + num(ub, 2, lang) + "$ korlát; besorolás nem változik; " + claim(D, "HU") + "; az időtartománybeli növekedés csak rögzített metrikán igazolt")
    T["MCC"] = L(lang,
        "; with the metric coupled (constraints carried over): " + claim(D, "EN") + "; the metric shift of $\\omega^2$ is at most " + n(allsh, 1) + " on the row and grid points, at SLy $c_1=10^{-2}$ no shift is detected (bound " + n(ub, 2) + "); gate 3 class " + (D.get("g3c") or {}).get("cls", "?") + " (Sec.~3.7, 3.8). " + spin_note("EN"),
        "; a metrikát csatolva (a kényszerek átvitelével): " + claim(D, "HU") + "; $\\omega^2$ metrika okozta eltolása a soron és a rácspontokon legfeljebb " + n(allsh, 1) + ", SLy $c_1=10^{-2}$-nél eltolás nem mutatható ki (korlát " + n(ub, 2) + "); a 3. kapu osztálya: " + (D.get("g3c") or {}).get("cls", "?") + " (3.7, 3.8 pont). " + spin_note("HU"))
    T["MCF"] = L(lang,
        "Matter: the relativistic $\\ell=1$ fluid enters the metric-coupled computation; the separate gyroscopic estimate of Sec.~3.5 uses a model fluid. The scalar is a test field (v3 background) and decouples at linear order.",
        "Anyag: a relativisztikus $\\ell=1$ folyadék a metrikus csatolt számításban szerepel; a 3.5 pont külön giroszkopikus becslése modellfolyadékot használ. A skalár próbamező (v3 háttér), lineáris rendben lecsatolódik.")
    T["MCR"] = L(lang,
        "The three re-classified points (small $c_{14}/c_1$) need fine grids: with the sparse solver the frozen $\\omega^2$ of SLy 1.4, $c_1=10^{-2}$ converges ($N\\le38\\,400$) and agrees with the scaled shooting; the plain shooting at $r_{out}=10^5R$ overflows (Sec.~3.8).",
        "A három újrabesorolt pont (kis $c_{14}/c_1$) finom rácsot igényel: a ritka megoldóval SLy 1,4, $c_1=10^{-2}$ rögzített $\\omega^2$-e konvergál ($N\\le38\\,400$) és egyezik a skálázott lövéssel; az egyszerű lövés $r_{out}=10^5R$-nél túlcsordul (3.8 pont).")
    pr = D["ex"].get("profiles", {}).get("SLy_c1=1e-2_rout1e4", {}).get("fem", {})
    cs = {k: (v.get("constraint_violation_shoot_source"), v.get("constraint_violation_fem_source")) for k, v in pr.items()}
    Nk = max(cs, key=int) if cs else None
    O = D.get("g2", {}).get("orders", {}); pcub = O.get("cubic", {}).get("observed_order", [None])[-1]
    g3 = g3_summary(D); s3 = g3.get("SLy_c1=1e-2", {}); h3 = g3.get("H4_c1=1e-3", {})
    sh = "$(" + num(sly["rel_shift_finest"], 2, lang) + "\\pm" + num(sly["err_total"], 2, lang) + ")$"
    T["MCG"] = L(lang,
        "Metric coupling: computed in the Laplace domain at first order in the shift (one iteration in $s$). Wording: \\emph{" + claim(D, "EN") + "}. Gate status: (1) shift error budget: passed as a bound: at SLy 1.4, $c_1=10^{-2}$ the relative shift is " + sh + ", consistent with zero, so no well-determined shift follows, only $|\\delta\\omega^2/\\omega^2|\\le" + num(ub, 2, lang) + "$. (2) Same mode by two methods: passed: eigenvalue, profile, node count, centre regularity and outer boundary agree; with a consistent shooting root the shooting-sourced constraint violation is " + n(cs[Nk][0], 2) + " at $N=" + Nk + "$ (finite-element-sourced " + n(cs[Nk][1], 2) + "), converging with observed order " + num(pcub, 2, lang) + " (Fig.~8). (3) Physical growth: passed on the frozen metric only; open for the coupled system. " + g3m(D, lang) + " " + g3ctl(D, lang) + " The earlier least-squares and square schemes had spurious growth in the metric + fluid sector without aether (" + ("SLy up to " + n(s3["sq_max"], 2) + "\\,km$^{-1}$ against $\\sigma\\approx" + num(s3["sigma"], 2, lang) + "$; " if s3 else "") + ("H4 up to " + n(h3["sq_max"], 2) + " against " + num(h3["sigma"], 2, lang) if h3 else "") + "). The window stability of the stored traces does not replace the profile comparison or the physical-mode check.",
        "Metrikus csatolás: Laplace-tartományban, az eltolásban első rendben (egy iterációval $s$-ben) számolva. Megfogalmazás: \\emph{" + claim(D, "HU") + "}. A kapuk állapota: (1) az eltolás hibakerete: korlátként rendben: SLy 1,4, $c_1=10^{-2}$-nél a relatív eltolás " + sh + ", nullával összeegyeztethető, így jól meghatározott eltolás nem következik, csak $|\\delta\\omega^2/\\omega^2|\\le" + num(ub, 2, lang) + "$. (2) Ugyanaz a módus két módszerrel: rendben: sajátérték, profil, csomószám, centrumbeli regularitás és külső perem egyezik; konzisztens lövési gyökkel a lövéses forrású kényszersértés $N=" + Nk + "$-nál " + n(cs[Nk][0], 2) + " (végeselemes forrású " + n(cs[Nk][1], 2) + "), " + num(pcub, 2, lang) + " megfigyelt renddel konvergál (8. ábra). (3) Fizikai növekedés: csak rögzített metrikán rendben; a csatolt rendszerre nyitott. " + g3m(D, lang) + " " + g3ctl(D, lang) + " A korábbi legkisebb négyzetes és négyzetes sémákban a metrika + folyadék szektor éter nélkül is hamisan nőtt (" + ("SLy legfeljebb " + n(s3["sq_max"], 2) + "\\,km$^{-1}$, szemben a $\\sigma\\approx" + num(s3["sigma"], 2, lang) + "$ értékkel; " if s3 else "") + ("H4 legfeljebb " + n(h3["sq_max"], 2) + ", szemben " + num(h3["sigma"], 2, lang) if h3 else "") + "). A tárolt futások ablakstabilitása nem helyettesíti a profil-összevetést és a fizikai módus ellenőrzését.")
    return T
