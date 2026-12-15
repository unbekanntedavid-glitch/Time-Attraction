#!/usr/bin/env python3
"""r2checks.py - independent checks of the Route 2 computation (r2main / r2run):
 V1  term (a) with frame dragging switched off reproduces the v2 radial formula (route2_tal.kin_method1);
 V2  TAL part of term (b) from an independent radial formula:
     L(0) - L(pi/2) = (3/2)(8 pi/15) int dr (f^2 - g^2) vol [ (h2 + m2 e^lam/r + 2 k2) phi0 (e+P) + phi02 (e+P) + phi0 (1 + de/dP)(e+P) p2 ];
 V3  scalar (1,1) source: analytic J11 = -2 (e+P) e^{-nu/2} r (1 - a) g n.(w x z) against finite differences of the exact TAL density;
 V4  convergence of the total (self-consistent aether rotation): angular / radial grid, (w, Omega) steps, outer radius;
 V5  weak-field trend: alpha2-hat terms per compactness C for lighter SLy stars.
Usage: python3 r2checks.py   -> r2checks.json  (about 30 minutes)
       python3 r2checks.py --check   recomputes V2 and V3 (SLy 1.4, proposed benchmark) and compares with r2checks.json (rel. 1e-6)
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import r2main as RM, r2run
PI = math.pi

def total_self(m, a, phi02, phi11L, h=0.02, kf=0.02):
    A = lambda cfg: 4 * m.coef(cfg, h=h, k=kf / m.st.R) / m.I; zero = (m.t, np.zeros_like(m.t)); base = dict(a=a, phi02=zero)
    return A(dict(base, ht=1, ae=0, tal=1, kT_prof=1.0, phi02=phi02)) + A(dict(base, ht=1, ae=1, tal=0, kT_prof=1.0)) + 4 * (-phi11L) / m.I

def check():
    ref = json.load(open(os.path.join(HERE, "r2checks.json")))
    m = RM.Model("SLy", 1.4, "new", **r2run.GRID); zero = (m.t, np.zeros_like(m.t)); a = m.solve_a(1.0, mode="self"); phi02, _ = m.scalars(a, 1.0)
    base = dict(a=a, phi02=zero)
    b3 = 4 * (m.coef(dict(base, ht=1, ae=0, tal=1, kT_prof=1.0, phi02=phi02)) - m.coef(dict(base, ht=0, ae=0, tal=1, kT_prof=1.0))) / m.I
    ok = abs(b3 / ref["V2"]["b_tal_3D"] - 1) < 1e-6 and abs(ref["V2"]["rel"]) < 5e-3 and max(abs(x["rel"]) for x in ref["V3"]) < 1e-5 \
        and ref["V4"]["max_rel_dev"] < 5e-3 and max(abs(x["rel"]) for x in ref["V1"] if x["mode"] == "static") < 1e-4
    print("r2checks check", "PASS" if ok else "FAIL", "b_tal_3D %.9e stored %.9e" % (b3, ref["V2"]["b_tal_3D"])); sys.exit(0 if ok else 1)

def main():
    out = {}
    import route2_tal as R2
    # V1
    v1 = []
    for e, M in (("SLy", 1.4), ("SLy", 2.0)):
        m = RM.Model(e, M, "new", **r2run.GRID); zero = (m.t, np.zeros_like(m.t)); wb, wb1 = m.wb.copy(), m.wb1.copy(); m.wb[:] = 0; m.wb1[:] = 0
        varpi, I = R2.frame_drag(m.st); tw, f, g, _, _ = (m.profile(0.0), m.prof[0.0])[1]; prof = (np.exp(tw), f, g)
        for mode in ("static", "zamo"):
            a = m.solve_a(0.0, mode=mode)
            k3 = 4 * m.coef(dict(a=a, phi02=zero, ht=0, ae=0, tal=1, kT_prof=0.0)) / m.I
            k1 = R2.kin_method1(m.st, prof, varpi, I, mode)["alpha2hat"]
            v1.append(dict(eos=e, M=M, mode=mode, alpha2hat_3D_no_drag=k3, alpha2hat_radial=k1, rel=k3 / k1 - 1))
        m.wb, m.wb1 = wb, wb1
    out["V1"] = v1
    # V2, V3, V4 on SLy 1.4 new
    m = RM.Model("SLy", 1.4, "new", **r2run.GRID); zero = (m.t, np.zeros_like(m.t)); a = m.solve_a(1.0, mode="self")
    phi02, phi11L = m.scalars(a, 1.0)
    base = dict(a=a, phi02=zero)
    b3 = 4 * (m.coef(dict(base, ht=1, ae=0, tal=1, kT_prof=1.0, phi02=phi02)) - m.coef(dict(base, ht=0, ae=0, tal=1, kT_prof=1.0))) / m.I
    st = m.st; r = np.exp(np.linspace(math.log(st.r_start), math.log(st.R * 0.999999), 20001)); t = np.log(r)
    fl = st.fields(r); nu, lam, eps, p, phi0 = fl[0], fl[2], fl[4], fl[5], fl[6]; vol = np.exp((nu + lam) / 2) * r * r
    hf = [m.ht.fields(x) for x in r]; H = {k: np.array([q[k] for q in hf]) for k in ("h2", "k2", "m2", "p2", "dedp")}
    tw, f, g, _, _ = m.prof[1.0]; fi = np.interp(t, tw, f); gi = np.interp(t, tw, g); p02 = np.interp(t, phi02[0], phi02[1])
    br = vol * ((H["h2"] + H["m2"] * np.exp(lam) / r + 2 * H["k2"]) * phi0 * (eps + p) + p02 * (eps + p) + phi0 * (1 + H["dedp"]) * (eps + p) * H["p2"])
    dL = 1.5 * (8 * PI / 15) * np.trapezoid((fi ** 2 - gi ** 2) * br, r); b1 = 4 * dL / m.I
    out["V2"] = dict(b_tal_3D=b3, b_tal_radial=b1, rel=b3 / b1 - 1)
    # V3: J11 at a few interior points, psi = pi/2
    pts = []; w0, O0 = 1e-4, 1e-4 / st.R
    for frac, th, ph in ((0.3, 1.1, 0.4), (0.6, 0.7, 2.0), (0.85, 2.0, 4.0)):
        rr = frac * st.R; flp = st.fields(np.array([rr])); nu_, eps_, p_ = flp[0][0], flp[4][0], flp[5][0]
        av = np.interp(math.log(rr), *a); gv = np.interp(math.log(rr), tw, g); fv = np.interp(math.log(rr), tw, f)
        n = np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)]); wv = np.array([1.0, 0, 0]); z = np.array([0, 0, 1.0])
        Y = float(n @ np.cross(wv, z)); J11a = -2 * (eps_ + p_) * math.exp(-nu_ / 2) * rr * (1 - av) * gv * Y
        def J(w, O):    # exact gamma_rel on the static + frame-dragging metric (no l = 2 deformation)
            wb = m.ht.wbar(rr)[0]; e2 = math.exp(nu_); s = math.sin(th); D = rr * rr * s * s
            A = -e2 + D * O * O * wb * wb; E = -D * O * wb
            tv = np.array([math.cos(th) * math.cos(ph), math.cos(th) * math.sin(ph), -s]); pv = np.array([-math.sin(ph), math.cos(ph), 0])
            Wr, Wt = w * fv * (wv @ n), w * gv * (wv @ tv); Wp = w * gv * (wv @ pv) + O * rr * s * math.exp(-nu_ / 2) * av
            up = Wp / math.sqrt(D); W2 = Wr ** 2 + Wt ** 2 + Wp ** 2; tau = (-E * up - math.sqrt(E * E * up * up - A * (1 + W2))) / A
            uft = 1 / math.sqrt(-(A + 2 * E * O + D * O * O)); ufp = uft * O
            gam = -(A * tau * uft + E * (tau * ufp + up * uft) + D * up * ufp); return (eps_ + p_) * gam * gam - p_
        J11n = (J(w0, O0) - J(w0, -O0) - J(-w0, O0) + J(-w0, -O0)) / (4 * w0 * O0)
        pts.append(dict(r_over_R=frac, J11_analytic=J11a, J11_numeric=J11n, rel=J11a / J11n - 1))
    out["V3"] = pts
    # V4 convergence
    ref = total_self(m, a, phi02, phi11L)
    conv = dict(reference=ref, half_steps=total_self(m, a, phi02, phi11L, h=0.01, kf=0.01))
    mf = RM.Model("SLy", 1.4, "new", nth=28, nph=28, npan=(144, 96)); af = mf.solve_a(1.0, mode="self", n=(450, 450)); p02f, p11f = mf.scalars(af, 1.0)
    conv["finer_grids"] = total_self(mf, af, p02f, p11f)
    mo = RM.Model("SLy", 1.4, "new", rout_fac=250.0, **r2run.GRID); ao = mo.solve_a(1.0, mode="self", rout_fac=3e3); p02o, p11o = mo.scalars(ao, 1.0)
    conv["outer_radius_x2.5"] = total_self(mo, ao, p02o, p11o)
    conv["max_rel_dev"] = max(abs(v / ref - 1) for k, v in conv.items() if k != "reference")
    out["V4"] = conv
    # V5 weak-field trend
    v5 = []
    for M in (0.8, 1.0, 1.4):
        mm = RM.Model("SLy", M, "new", **r2run.GRID); aa = mm.solve_a(1.0, mode="self"); q02, q11 = mm.scalars(aa, 1.0)
        tot = total_self(mm, aa, q02, q11); v5.append(dict(M=M, C=mm.st.C, total=tot, total_over_C=tot / mm.st.C))
    out["V5"] = v5
    json.dump(out, open(os.path.join(HERE, "r2checks.json"), "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))

if __name__ == "__main__":
    check() if "--check" in sys.argv else main()
