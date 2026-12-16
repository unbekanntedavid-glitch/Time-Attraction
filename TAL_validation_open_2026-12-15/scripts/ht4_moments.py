#!/usr/bin/env python3
"""ht4_moments.py - item 1, GR check of the O(Omega^4) Hartle-Thorne background: Geroch-Hansen multipole moments
M0, S1, M2, S3, M4 from the exterior solution, extracted gauge-invariantly from the Ernst potential on the symmetry axis
(Fodor, Hoenselaers, Perjes 1989 algorithm, as quoted in Yagi et al. 2014, arXiv:1403.6243, Sec. IV.D):
  on the axis (theta = 0):  f = -g_tt,  Weyl coordinate dz = sqrt(f g_rr) dr  (gamma = 0 on the axis),
  twist potential d psi/dz = 2 omega_drag  (omega_drag = -g_tphi/g_phiphi; from d psi/dz = -(f^2/rho) d w/d rho, w = g_tphi/f,
  rho^2 = f g_phiphi near the axis),  E = f + i psi,  xi = (1 - E)/(1 + E) = sum_j m_j / z^(j+1),
  P0..P3 = m0..m3,  P4 = m4 - m0* (m2 m0 - m1^2)/7;  the origin of z is fixed by Re m1 = 0 (centre of mass).
Conventions mapped to Yagi et al. 2014 (their Sec. I conventions list and eq. (59), Table I):
  mass M0 = Geroch-Hansen monopole (includes the Omega^2 and Omega^4 mass corrections), sequence at fixed central energy
  density (same as their slow-rotation construction, Sec. II);  chi = S1/M0^2;  GH sign convention (Kerr: M2 = -M a^2,
  S3 = -M a^3, M4 = +M a^4);  Mbar2 = -M2/(chi^2 M0^3), Sbar3 = -S3/(chi^3 M0^4), Mbar4 = M4/(chi^4 M0^5), all = 1 for Kerr;
  leading order in spin (the barred quantities at O(Omega^0)).
Validation of the extraction itself: exact Kerr on the axis in Boyer-Lindquist coordinates (m_j = M (i a)^j).
Usage: python3 ht4_moments.py [--check] [--eos SLy --M 1.4]  -> results/item1_o4/moments_<eos>_<M>.json
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import os, sys, json, math, argparse
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); RES = os.path.join(HERE, "..", "results", "item1_o4")
NO = 5   # t-series orders 0..4
# ------------------------------------------------------------ truncated power series in t (arrays shape (NO, N), complex)
def smul(a, b):
    out = np.zeros(np.broadcast_shapes(a.shape, b.shape), dtype=complex)
    for i in range(NO):
        for j in range(NO - i): out[i + j] += a[i] * b[j]
    return out
def sinv(a):
    out = np.zeros(a.shape, dtype=complex); out[0] = 1 / a[0]
    for k in range(1, NO): out[k] = -sum(a[j] * out[k - j] for j in range(1, k + 1)) / a[0]
    return out
def ssqrt(a):
    out = np.zeros(a.shape, dtype=complex); out[0] = np.sqrt(a[0])
    for k in range(1, NO): out[k] = (a[k] - sum(out[j] * out[k - j] for j in range(1, k))) / (2 * out[0])
    return out
def spow(a, n):
    out = np.zeros(a.shape, dtype=complex); out[0] = 1.0
    for _ in range(n): out = smul(out, a)
    return out
def cumint(fr, r):
    """int_r^inf of a series on a grid ending far out; the tail beyond the last node uses the local power law f ~ r^-p."""
    x = np.log(r); I = np.zeros(fr.shape, dtype=complex)
    for k in range(fr.shape[0]):
        for part, unit in ((fr[k].real, 1.0), (fr[k].imag, 1j)):
            if not np.any(part): continue
            A = CubicSpline(x, part * r).antiderivative()(x); I[k] += unit * (A[-1] - A)
    tail = np.zeros(fr.shape[0], dtype=complex)
    for k in range(fr.shape[0]):
        a, b = fr[k, -2], fr[k, -1]
        if abs(b) == 0 or abs(a) == 0: continue
        p = -np.log(abs(b / a)) / np.log(r[-1] / r[-2])
        tail[k] = b * r[-1] / (p - 1) if p > 1.05 else 0.0
    return I + tail[:, None]
def extract(r, f, grr, wdrag, M, J=8, fit_lo=None):
    """f, grr, wdrag: series (NO, N) on increasing exterior radii r. Returns m[j][k] (complex) and GH P_n series."""
    s = ssqrt(smul(f, grr))
    # z~(r) = r + int_r^inf (1 - s) dr' : the free constant is the origin shift c(t), fixed below by Re m1 = 0
    one = np.zeros_like(s); one[0] = 1.0
    zt = -cumint(s - one, r); zt[0] = zt[0] + r
    psi = -cumint(2 * smul(wdrag, s), r)          # psi(inf) = 0, dpsi/dr = 2 w s
    E = f + 1j * psi
    xi = smul(one - E, sinv(one + E))
    sel = slice(None) if fit_lo is None else (r >= fit_lo)
    m = np.zeros((J + 1, NO), dtype=complex); c = np.zeros(NO)
    for k in range(NO):
        for it in range(2):
            z = zt.copy(); z[0] = z[0] + c[0]
            for q in range(1, NO): z[q] = z[q] + c[q]
            u = sinv(z)
            upow = [spow(u, j + 1) for j in range(J + 1)]
            res = xi[k].copy()
            for j in range(J + 1):
                for kk in range(k): res = res - m[j, kk] * upow[j][k - kk]
            A = np.vstack([upow[j][0] for j in range(J + 1)]).T
            sc = np.array([M ** (j + 1) for j in range(J + 1)])
            sol = np.linalg.lstsq((A / sc)[sel], res[sel], rcond=None)[0] / sc
            m[:, k] = sol
            if k == 0 and it == 0:
                c[0] = c[0] - m[1, 0].real / m[0, 0].real
            elif it == 0:
                c[k] = c[k] - m[1, k].real / m[0, 0].real
    # GH moments as t-series
    P = [m[0], m[1], m[2], m[3]]
    M20 = smul(m[2][:, None], m[0][:, None])[:, 0] - smul(m[1][:, None], m[1][:, None])[:, 0]
    P4 = m[4] - smul(np.conj(m[0])[:, None], M20[:, None])[:, 0] / 7
    return m, P + [P4], c
def kerr_test(M=1.0, J=10, fit_lo=None):
    """exact Kerr on the axis (Boyer-Lindquist), expanded as a power series in the spin a = t (the same bookkeeping as the
    star): f = 1 - 2 M r/(r^2 + a^2), g_rr = (r^2 + a^2)/(r^2 - 2 M r + a^2), omega_drag = 2 M a r/(r^2 + a^2)^2.
    Exact GH moments: P_n = M (i a)^n, i.e. only the t^n coefficient of P_n is nonzero."""
    r = np.exp(np.linspace(math.log(6.0), math.log(6000.0), 4000))
    def ser(*c):
        x = np.zeros((NO, r.size), dtype=complex)
        for k, v in c: x[k] = v
        return x
    inv = ser((0, 1 / r ** 2), (2, -1 / r ** 4), (4, 1 / r ** 6))      # 1/(r^2 + a^2)
    one = ser((0, np.ones_like(r)))
    f = one - 2 * M * r * inv
    grr = sinv(f)
    wd = ser((1, 2 * M / r ** 3), (3, -4 * M / r ** 5))
    m, P, c = extract(r, f, grr, wd, M, J=J, fit_lo=fit_lo)
    got = [P[n][n] for n in range(5)]; exact = [M * (1j) ** n for n in range(5)]
    errs = [abs(got[n] - exact[n]) / M for n in range(5)]
    leak = max(abs(P[n][k]) for n in range(1, 5) for k in range(NO) if k != n)
    return dict(P=[[g.real, g.imag] for g in got], exact=[[e.real, e.imag] for e in exact], abs_err_over_M=errs, max_rel_err=max(errs), other_orders_max=leak)
def star_moments(eos, M, nseg=200, next_=800, rfar=2000.0):
    import ind_background as BG, ht4_solve as HS
    st = BG.Star(eos, M); h = HS.HT4(st, nseg=nseg, next_=next_, rfar_fac=rfar); h.run(4)
    sg = h.segs[-1]; r = sg["r"][1:]; F = {k: np.asarray(v[-1][0])[1:] for k, v in h.F.items()}
    Mk = st.M; f0 = 1 - 2 * Mk / r
    def ser(*c):
        x = np.zeros((NO, r.size), dtype=complex)
        for k, v in c: x[k] = v
        return x
    f = ser((0, f0), (2, 2 * f0 * (F["h0"] + F["h2"])), (4, 2 * f0 * (F["h40"] + F["h42"] + F["h44"])))
    grr = ser((0, 1 / f0), (2, 2 * (F["m0"] + F["m2"]) / (r * f0 ** 2)), (4, 2 * (F["m40"] + F["m42"] + F["m44"]) / (r * f0 ** 2)))
    # omega_drag = -g_tphi/g_phiphi = omega on the axis (k cancels); B3(1) = 6
    wd = ser((1, F["w1"]), (3, F["w31"] + 6 * F["w33"]))
    m, P, c = extract(r, f, grr, wd, Mk, J=10, fit_lo=3 * st.R)
    sgn = 1.0 if P[1][1].imag >= 0 else -1.0
    M0 = [P[0][k].real for k in range(NO)]; S1 = sgn * P[1][1].imag; M2 = P[2][2].real; S3 = sgn * P[3][3].imag; M4 = P[4][4].real
    chi = S1 / Mk ** 2          # per unit Omega (Omega in 1/km); barred moments are Omega-independent at leading order
    out = dict(eos=eos, M=M, Mkm=Mk, R=st.R, C=st.C, I=st.I, J3=None, M0_t0=M0[0], dM0_t2=M0[2], dM0_t4=M0[4], S1=S1, I_check=S1 / 1.0,
               M2=M2, S3=S3, M4=M4, Mbar2=-M2 / (chi ** 2 * Mk ** 3), Sbar3=-S3 / (chi ** 3 * Mk ** 4), Mbar4=M4 / (chi ** 4 * Mk ** 5),
               Ibar=st.I / Mk ** 3, odd_leak=dict(ReP1=abs(P[1][1].real), ImP2=abs(P[2][2].imag), ReP3=abs(P[3][3].real), ImP4=abs(P[4][4].imag)),
               c_shift=[float(x) for x in c])
    # Yagi et al. 2014 Table I fits (Eq. 90): Sbar3^(1/3) = -0.925 + 1.98 Mbar2^0.273 ; Mbar4^(1/4) = -0.413 + 1.50 Mbar2^0.466
    out["Sbar3_fit"] = (-0.925 + 1.98 * out["Mbar2"] ** 0.273) ** 3; out["Mbar4_fit"] = (-0.413 + 1.50 * out["Mbar2"] ** 0.466) ** 4
    out["Sbar3_rel_dev"] = out["Sbar3"] / out["Sbar3_fit"] - 1; out["Mbar4_rel_dev"] = out["Mbar4"] / out["Mbar4_fit"] - 1
    return out
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--eos", default="SLy"); ap.add_argument("--M", type=float, default=1.4)
    ap.add_argument("--check", action="store_true"); ap.add_argument("--kerr", action="store_true"); ap.add_argument("--write-ref", action="store_true")
    ap.add_argument("--nseg", type=int, default=200); ap.add_argument("--next", type=int, default=800); ap.add_argument("--rfar", type=float, default=2000.0)
    a = ap.parse_args(); os.makedirs(RES, exist_ok=True)
    if a.kerr or a.check:
        res = [kerr_test()]
        for x in res: print("Kerr (series in a): |P_n - M (i a)^n|/(M a^n) for n = 0..4:", ["%.1e" % e for e in x["abs_err_over_M"]], "other orders max %.1e" % x["other_orders_max"])
        ok = all(x["max_rel_err"] < 1e-5 for x in res)
        json.dump(res, open(os.path.join(RES, "moments_kerr_test.json"), "w"), indent=1)
        print("ht4_moments Kerr test:", "PASS" if ok else "FAIL")
        if a.check:     # plus a coarse SLy 1.4 star (HT4 orders 1-4 + extraction) against the stored reference
            fr = os.path.join(RES, "moments_check_ref.json"); o = star_moments("SLy", 1.4, 100, 300, 1000.0)
            if "--write-ref" in sys.argv: json.dump(o, open(fr, "w"), indent=1)
            ref = json.load(open(fr))
            ok2 = all(abs(o[k] / ref[k] - 1) < 1e-8 for k in ("dM0_t2", "Mbar2", "Sbar3", "Mbar4"))
            print("ht4_moments check:", "PASS" if (ok and ok2) else "FAIL"); sys.exit(0 if (ok and ok2) else 1)
        sys.exit(0)
    out = star_moments(a.eos, a.M, a.nseg, a.next, a.rfar)
    json.dump(out, open(os.path.join(RES, "moments_%s_%.1f%s.json" % (a.eos, a.M, "" if (a.nseg, a.next, a.rfar) == (200, 800, 2000.0) else "_n%d_e%d_f%g" % (a.nseg, a.next, a.rfar))), "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if not isinstance(v, (dict, list))}))
