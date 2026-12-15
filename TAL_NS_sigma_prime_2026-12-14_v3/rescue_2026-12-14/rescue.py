#!/usr/bin/env python3
"""rescue.py - TAL alpha2-hat rescue study: mechanisms that could reconcile the Route-1 coupled alpha2-hat with the
solitary-pulsar bound |alpha2-hat| < 1.6e-9 while keeping x = 3.74e-6 in the solar system.

Usage:
  python3 rescue.py --part NAME [--np 4]     NAME in: m1 yukawa thin galileon saturation quad cancel bcoup sun
  python3 rescue.py --all [--np 4]           every part (about 1-2 h on 4 cores) -> results/*.json
  python3 rescue.py --check                  fast re-computation of a reduced subset and comparison with results/*.json
Every number is computed with the validated Ritz/FEM solver (stab.fem_rich) of the sigma' package, on the GR background,
at linear order in the couplings (as in that package). Geometric units G = c = 1, km.
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) - CC BY-NC 4.0 International."""
import argparse, json, math, os, sys, time
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import rescue_core as RC
OUT = os.path.join(HERE, "results"); os.makedirs(OUT, exist_ok=True)
PI = math.pi; STARS = [(e, m) for e in RC.EOS for m in RC.MASSES]
MSUN_KM = 1.4766250614; RSUN_KM = 6.957e5; RHO_SUN = 1.41          # g/cm^3 mean
def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)
_ST = {}
def getstar(e, m):
    if (e, m) not in _ST:
        _ST[(e, m)] = RC.star(e, m)
    return _ST[(e, m)]
def save(name, obj):
    json.dump(obj, open(os.path.join(OUT, name + ".json"), "w"), indent=1, default=float)

# ------------------------------------------------------------------ base rows (aether only and linear TAL)
def base_task(a):
    e, m = a; st = getstar(e, m); ra = RC.solve(st, kT=0.0); rc = RC.solve(st)
    I = RC.interior(st)
    return dict(eos=e, M=m, C=st.C, R_km=st.R, phi_c=float(I["phi"][0]), phi_R=float(I["phi"][-1]),
                a2_ae=RC.a2(ra, m), a2_cpl=RC.a2(rc, m), sp_ae=ra["sigma_prime"], sp_cpl=rc["sigma_prime"], s_cpl=rc["sigma"])

# ------------------------------------------------------------------ M1: coupling-family invariance (sympy)
def part_m1():
    """weak field, matter metric g~ = e^{-2a phi}[g + (1 - e^{-2b phi}) u u] (b alone = TAL). A body at rest, aether streaming with
    speed w. Gives the scalar charge, G_eff, 1 - gamma and the velocity-dependent energy dE = c_w phi w^2."""
    import sympy as sp
    a, b, kap, U, w, m, ph = sp.symbols("a b kappa U w m phi", real=True)
    g00 = -(1 - 2 * U); gij = 1 + 2 * U
    E = m * sp.sqrt(sp.exp(-2 * a * ph) * (-g00 - (1 - sp.exp(-2 * b * ph)) * (1 + w ** 2)))   # -g~(V,V) with (u.V)^2 = 1 + w^2
    q = sp.simplify(sp.diff(E.subs({U: 0, w: 0}), ph).subs(ph, 0) / m)
    phiU = -q * kap * U                                                                          # attractive normalisation, kappa > 0
    gt00 = sp.series((sp.exp(-2 * a * ph) * (g00 + (1 - sp.exp(-2 * b * ph)))).subs(ph, phiU), U, 0, 2).removeO()
    gtij = sp.series((sp.exp(-2 * a * ph) * gij).subs(ph, phiU), U, 0, 2).removeO()
    Geff = sp.simplify(sp.diff(gt00, U) / 2); gam = sp.diff(gtij, U) / 2 / Geff
    omg = sp.factor(sp.simplify(sp.series(1 - gam, kap, 0, 2).removeO()))
    cw = sp.simplify(sp.diff(sp.diff(E.subs(U, 0), w, 2).subs(w, 0) / 2, ph).subs(ph, 0))
    ratio = sp.simplify(cw * phiU / (m * U * omg))
    assert sp.simplify(ratio + b / (2 * a + b)) == 0, ratio
    assert sp.simplify(omg.subs(a, 0) - kap * b ** 2) == 0 and sp.simplify(omg.subs(b, 0) - 2 * kap * a ** 2) == 0
    res = dict(scalar_charge_per_mass=str(q), G_eff=str(Geff), one_minus_gamma=str(omg), dE_over_phi_w2=str(cw), dE_w=str(sp.factor(cw * phiU)),
               ratio_dE_over_mU_1mgamma=str(ratio),
               statement=("dE_w = -[b/(2a+b)] (1-gamma) m U w^2. Pure TAL (a = 0): the preferred-frame energy is fixed by 1-gamma (ratio -1); "
                          "a frame change cannot remove it. A conformal admixture a reduces it at fixed 1-gamma by b/(2a+b)."))
    base = json.load(open(os.path.join(OUT, "base.json")))
    res["d_alpha2hat_over_x"] = [dict(eos=r["eos"], M=r["M"], C=r["C"], val=(r["a2_cpl"] - r["a2_ae"]) / RC.X_B) for r in base]
    v = [q_["val"] for q_ in res["d_alpha2hat_over_x"]]; res["d_alpha2hat_over_x_range"] = [min(v), max(v)]
    save("m1", res); log("m1", res["one_minus_gamma"], res["dE_w"], "ratio", res["ratio_dE_over_mU_1mgamma"], res["d_alpha2hat_over_x_range"])

# ------------------------------------------------------------------ M1b: conformal admixture a/b at fixed 1 - gamma = x
def profile_admix(st, ab):
    """phi (normalised so that the weak field gives 1 - gamma = x) sourced by (a+b) eps - 3 a p, i.e. eps - 3 p a/(a+b)."""
    I = RC.interior(st, 20001); r = I["r"]; fr = ab / (1 + ab)
    src = -RC.ALPHA_Y * r ** 2 * np.exp((I["nu"] + I["lam"]) / 2) * (I["eps"] - 3 * fr * I["p"])
    y = cumulative_trapezoid(src, r, initial=0) + I["y"][0]
    dphi = y * np.exp((I["lam"] - I["nu"]) / 2) / r ** 2
    phiR = (y[-1] / (2 * st.M)) * math.log(1 - 2 * st.C)
    phi = phiR + cumulative_trapezoid(dphi[::-1], r[::-1], initial=0)[::-1]
    return r, phi
def admix_task(t):
    e, m, ab = t; st = getstar(e, m); r, ph = profile_admix(st, ab); kT = 1.0 / (2 * ab + 1)
    ps = RC.PhiStar(st, lambda rr: np.interp(rr, r, ph)); rc = RC.solve(ps, kT=kT)
    return dict(eos=e, M=m, a_over_b=ab, kT=kT, a2_cpl=RC.a2(rc, m), phi_c=float(ph[0]))

# ------------------------------------------------------------------ M2a: Yukawa range
def part_yukawa():
    """flat screened-Poisson ratio of the TAL energy integral I(mu) = int (eps+p) phi_mu r^2 dr / I(0) on the NS density;
    the range needed for the required suppression, compared with the TAL Yukawa window lambda >= 1.008e14 m."""
    base = {(r["eos"], r["M"]): r for r in json.load(open(os.path.join(OUT, "base.json")))}
    rows = []
    for e, m in STARS:
        st = getstar(e, m); I = RC.interior(st, 1501); r = I["r"]; rho = I["eps"]; w = (I["eps"] + I["p"]) * r ** 2
        RR, RP = np.meshgrid(r, r, indexing="ij"); wq = np.gradient(r)
        def phi_mu(mu):
            # flat screened-Poisson Green function, spherical average: phi(r) = (1/(2 mu r)) int rho r' [e^{-mu|r-r'|} - e^{-mu(r+r')}] dr'
            if mu == 0:
                K = np.minimum(RR, RP) * RP / RR
            else:
                K = -np.exp(-mu * np.abs(RR - RP)) * np.expm1(-mu * (RR + RP - np.abs(RR - RP))) * RP / (2 * mu * RR)
            return K @ (rho * wq)
        I0 = np.trapezoid(w * phi_mu(0), r)
        need = abs(base[(e, m)]["a2_cpl"] - base[(e, m)]["a2_ae"]) / (RC.BOUND - abs(base[(e, m)]["a2_ae"]))
        f = lambda lmu: math.log(np.trapezoid(w * phi_mu(10 ** lmu), r) / I0) + math.log(need)
        lmu = brentq(f, -3, 3, xtol=1e-6); lam_need_m = 1e3 / 10 ** lmu
        lam_min = 1.00825222931e14; supp_at_min = 1 - np.trapezoid(w * phi_mu(1e3 / lam_min), r) / I0
        rows.append(dict(eos=e, M=m, suppression_needed=need, lambda_needed_m=lam_need_m, rel_change_at_lambda_min=float(supp_at_min),
                         R_over_lambda_min_sq=(st.R * 1e3 / lam_min) ** 2))
    save("yukawa", dict(rows=rows, lambda_min_m=1.00825222931e14, lambda_needed_max_m=max(r["lambda_needed_m"] for r in rows)))
    log("yukawa lambda needed <= %.3g m ; TAL lambda_min 1.0e14 m" % max(r["lambda_needed_m"] for r in rows))

# ------------------------------------------------------------------ profiles
def profile_thin(st, f):
    """thin-shell model: only the outer shell carrying the fraction f of the linear scalar flux sources phi; core phi constant."""
    I = RC.interior(st); r, y = I["r"], I["y"]; yR = y[-1]
    J = np.where(y <= (1 - f) * yR, y - (1 - f) * yR, 0.0)               # y < 0, decreasing
    dphi = J * np.exp((I["lam"] - I["nu"]) / 2) / r ** 2
    phiR = (f * yR / (2 * st.M)) * math.log(1 - 2 * st.C)
    phi = phiR + cumulative_trapezoid(dphi[::-1], r[::-1], initial=0)[::-1]
    return r, phi

def gal_k(rhoV_gcc):
    return -3.0 / (8 * RC.ALPHA_Y * rhoV_gcc * RC.GCC_TO_KM2)

def profile_galileon(st, rhoV):
    """covariant cubic galileon L = sqrt(-g)[X + k X box phi] as a test field on the GR star; conserved flux (sympy, part sun):
    r^2 e^{(nu-lam)/2} phi' [1 + k e^{-lam} phi' (nu'/2 + 2/r)] = y(r) (linear flux of the same source). Healthy branch.
    k fixed by the flat-space threshold: nonlinearity parameter z = rho_mean / rho_V."""
    k = gal_k(rhoV); I = RC.interior(st)
    def grad(r, y, nu, nu1, lam):
        ys = y * np.exp((lam - nu) / 2) / r ** 2; K = k * np.exp(-lam) * (nu1 / 2 + 2 / r)
        return 2 * ys / (1 + np.sqrt(1 + 4 * K * ys))
    dphi_in = grad(I["r"], I["y"], I["nu"], I["nu1"], I["lam"])
    # exterior, Schwarzschild, flux = y_R constant, out to z < 1e-12
    M = st.M; yR = I["y"][-1]
    rbar = 3 * M / (4 * PI * rhoV * RC.GCC_TO_KM2); rV = rbar ** (1 / 3)
    rfar = max(st.R, rV) * 1e5
    ro = np.geomspace(st.R, rfar, 200001); fo = 1 - 2 * M / ro
    dphi_out = grad(ro, yR, np.log(fo), 2 * M / (ro * (ro - 2 * M)), -np.log(fo))
    phi_far = (yR / (2 * M)) * math.log(1 - 2 * M / rfar)
    phiR = phi_far - np.trapezoid(dphi_out, ro)
    phi = phiR + cumulative_trapezoid(dphi_in[::-1], I["r"][::-1], initial=0)[::-1]
    return I["r"], phi, dict(r_V_km=rV, phiR_lin=float(I["phi"][-1]), phiR=float(phiR))

def profile_saturation(st, s, mode="tanh"):
    """matter metric g~ = g + B(phi) u u with B/2 = s tanh(phi/s) (mode tanh) or B/2 = phi - phi^2/(2 s) (mode quad, s = phi_*).
    Scalar: (r^2 e^{(nu-lam)/2} phi')' = -alphaY r^2 e^{(nu+lam)/2} eps B'(phi)/2. Shooting on phi_c. Returns r, B/2 (the
    function entering the TAL energy at O(w^2)), phi."""
    I = RC.interior(st, 8001); lr = np.log(I["r"])
    ip = lambda q: (lambda rr: np.interp(math.log(rr), lr, I[q]))
    nu, lam, eps = ip("nu"), ip("lam"), ip("eps")
    Sf = (lambda p: 1 / np.cosh(min(abs(p / s), 300.0)) ** 2) if mode == "tanh" else (lambda p: max(1 - p / s, -1.0))
    def rhs(r, Y):
        p, y = Y; return [y * math.exp((lam(r) - nu(r)) / 2) / r ** 2, -RC.ALPHA_Y * r ** 2 * math.exp((nu(r) + lam(r)) / 2) * eps(r) * Sf(p)]
    r0 = I["r"][0]
    def shoot(pc, dense=False):
        so = solve_ivp(rhs, [r0, st.R], [pc, -RC.ALPHA_Y * I["eps"][0] * r0 ** 3 / 3 * Sf(pc)], method="LSODA", rtol=1e-10, atol=1e-22, dense_output=dense)
        return so
    def mis(pc):
        so = shoot(pc); p, y = so.y[:, -1]
        return p - (y / (2 * st.M)) * math.log(1 - 2 * st.C)
    pl = float(I["phi"][0]); lo, hi = 0.0, pl * 1.0001
    pc = brentq(mis, lo, hi, xtol=pl * 1e-12)
    so = shoot(pc, True); r = I["r"]; p = so.sol(r)[0]
    B2 = s * np.tanh(p / s) if mode == "tanh" else p - p ** 2 / (2 * s)
    return r, B2, p

def run_profile(st, m, r, prof):
    ps = RC.PhiStar(st, lambda rr: np.interp(rr, r, prof)); rc = RC.solve(ps); return RC.a2(rc, m), rc

def gal_task(a):
    e, m, rhoV = a; st = getstar(e, m); r, ph, info = profile_galileon(st, rhoV); a2c, rc = run_profile(st, m, r, ph)
    return dict(eos=e, M=m, rhoV=rhoV, a2_cpl=a2c, phi_c=float(ph[0]), **info)
def thin_task(a):
    e, m, f = a; st = getstar(e, m); r, ph = profile_thin(st, f); a2c, rc = run_profile(st, m, r, ph)
    return dict(eos=e, M=m, f=f, a2_cpl=a2c, phi_c=float(ph[0]))
def sat_task(a):
    e, m, s, mode = a; st = getstar(e, m); r, B2, p = profile_saturation(st, s, mode); a2c, rc = run_profile(st, m, r, B2)
    return dict(eos=e, M=m, s=s, mode=mode, a2_cpl=a2c, B2_c=float(B2[0]), phi_c=float(p[0]))

# ------------------------------------------------------------------ Sun (n = 3 polytrope) for the weak-field side of each mechanism
def sun():
    """Lane-Emden n = 3; returns dict with xi, theta, mean density profile, central/surface Newtonian potential."""
    def le(xi, Y):
        t, d = Y; return [d, -max(t, 0) ** 3 - 2 * d / xi]
    x0 = 1e-6; ev = lambda xi, Y: Y[0]; ev.terminal = True
    so = solve_ivp(le, [x0, 20], [1 - x0 ** 2 / 6, -x0 / 3], events=ev, rtol=1e-12, atol=1e-14, dense_output=True)
    x1 = so.t_events[0][0]; xi = np.linspace(x0, x1, 20001); th, dth = so.sol(xi)
    mfrac = -xi ** 2 * dth / (-x1 ** 2 * so.sol(x1)[1]); rr = xi / x1
    U_R = 2.12e-6                                             # GM_sun/(R_sun c^2)
    U_c = U_R * (1 + np.trapezoid(mfrac / rr ** 2, rr))
    rho_mean_ratio = mfrac / rr ** 3                           # rho_mean(r)/rho_mean(R)
    return dict(x1=float(x1), U_c=float(U_c), U_R=U_R, rr=rr, mfrac=mfrac, rho=np.maximum(th, 0) ** 3, rhomr=rho_mean_ratio)

def part_sun():
    """weak-field side: galileon flux (sympy re-derivation), solar distortion of each mechanism vs its parameter."""
    import sympy as sp
    r, k = sp.symbols("r k", positive=True); nu = sp.Function("nu")(r); lam = sp.Function("lam")(r); ph = sp.Function("phi")(r)
    sqg = sp.exp((nu + lam) / 2) * r ** 2; X = -sp.exp(-lam) * sp.diff(ph, r) ** 2 / 2
    box = sp.diff(sqg * sp.exp(-lam) * sp.diff(ph, r), r) / sqg; Lag = sqg * (X + k * X * box)
    p1, p2 = sp.symbols("p1 p2"); Ls = Lag.subs(sp.Derivative(ph, (r, 2)), p2).subs(sp.Derivative(ph, r), p1)
    J = sp.diff(Ls, p1) - sp.diff(sp.diff(Ls, p2).subs({p1: sp.diff(ph, r), p2: sp.diff(ph, r, 2)}), r)
    J = sp.simplify(J.subs(sp.Derivative(ph, (r, 2)), p2).subs(sp.Derivative(ph, r), p1))
    target = -sp.exp((nu - lam) / 2) * r ** 2 * p1 * (1 + k * p1 * sp.exp(-lam) * (sp.Derivative(nu, r) / 2 + 2 / r))
    assert sp.simplify(J - target) == 0 and not J.has(p2)
    S_ = sun(); out = dict(galileon_flux="J = -r^2 e^{(nu-lam)/2} phi' [1 + k e^{-lam} phi' (nu'/2 + 2/r)] (sympy, no phi'')", U_c=S_["U_c"])
    # galileon: fractional change of phi' just outside the Sun and at the Shapiro impact parameter 1.6 R_sun
    out["galileon_sun"] = []
    for rv in (1e1, 1e2, 1e3, 1e4, 1e5, 1e6):
        z = RHO_SUN / rv; zb = z / 1.6 ** 3
        out["galileon_sun"].append(dict(rhoV=rv, z_surface=z, dgrad_surface=1 - 2 / (1 + math.sqrt(1 + z)), dgrad_b16=1 - 2 / (1 + math.sqrt(1 + zb))))
    # saturation: Sun nonlinear charge loss (flat, polytrope): phi_sun(r) = x U(r); fractional loss of the source int rho (1 - S(phi))
    xs = RC.X_B; rr, rho = S_["rr"], S_["rho"]
    U = S_["U_R"] * (1 - cumulative_trapezoid((S_["mfrac"] / rr ** 2)[::-1], rr[::-1], initial=0)[::-1])
    phis = xs * U; out["phi_sun_c"] = float(phis[0]); out["saturation_sun"] = []
    for s in (1e-10, 3e-10, 5e-10, 1e-9, 2e-9, 3e-9, 1e-8):
        loss = 1 - np.trapezoid(rho * rr ** 2 / np.cosh(phis / s) ** 2, rr) / np.trapezoid(rho * rr ** 2, rr)
        out["saturation_sun"].append(dict(s=s, charge_loss=float(loss), phi_c_over_s=float(phis[0] / s)))
    # quadratic coupling B/2 = phi - phi^2/(2 phi*): PPN beta shift from g~00 at O(U^2): -B -> +x^2 U^2/phi*  => |beta - 1| ~ x^2/(2 phi*)
    out["quad_beta"] = [dict(phistar=q, dbeta=xs ** 2 / (2 * q)) for q in (1e-10, 1e-9, 1e-8, 1e-7, 1.4e-7, 1e-6)]
    save("sun", out); log("sun", out["phi_sun_c"], out["saturation_sun"][:3])

# ------------------------------------------------------------------ M3: aether choice (cancellation) scan
def cancel_task(a):
    e, m, c14, c2, c1 = a; st = getstar(e, m); c = RC.cp(c14, c2, c1); cc = dict(c14=c14, c2=c2, c1=c1)
    rc = RC.solve(st, cplx=c); ra = RC.solve(st, cplx=c, kT=0.0)
    return dict(eos=e, M=m, c14=c14, c2=c2, c1=c1, a2_cpl=RC.a2(rc, m, cc), a2_ae=RC.a2(ra, m, cc), morse=rc["morse"])
CANCEL_STARS = [("H4", 1.2), ("SLy", 1.2), ("SLy", 1.4), ("SLy", 2.0), ("MPA1", 2.0), ("APR4", 1.6)]

# ------------------------------------------------------------------ M3b: aether-scalar coupling c_i -> c_i (1 + b phi)
def fem_b(st, cpl, kT, b, N=1600, rout_fac=1e5):
    import scipy.linalg as sla
    L = RC.L(); SC = RC.S.SCALE; Qs = st.Qs; M = st.M
    def phi_full(r):
        r = np.asarray(r, float); ph = np.array(st.fields(r)[6], float); out = ~(r <= st.R)
        ph[out] = -(Qs / (2 * M)) * np.log(1 - 2 * M / r[out]); return ph
    def cvec(r):
        fac = 1 + b * phi_full(r)
        return [cpl["c1"] / SC * fac, cpl["c2"] / SC * fac, cpl["c3"] / SC * fac, cpl["c4"] / SC * fac, kT / SC + 0 * fac]
    orig = RC.stab.coefs
    def coefs(star, L_, cpl_, kT_, r):
        c = cvec(r); args = [r] + list(star.fields(r))
        Mx = lambda K: np.array([[np.broadcast_to(L_[K][i][j](*args, *c), r.shape) for j in range(2)] for i in range(2)], float)
        return Mx("A"), Mx("B"), Mx("C")
    RC.stab.coefs = coefs
    H, t = RC.stab.assemble(st, L, cpl, kT, N, rout_fac)
    RC.stab.coefs = orig
    nd = H.shape[0]; yf = np.linalg.solve(H[:nd - 2, :nd - 2], -H[:nd - 2, nd - 2:] @ np.ones(2)); y = np.r_[yf, 1.0, 1.0]
    Q2 = 0.5 * y @ H @ y; f = y[0::2]; g = y[1::2]; Q4 = 0.0
    for s, wq in ((0.5 - math.sqrt(15) / 10, 5 / 18), (0.5, 8 / 18), (0.5 + math.sqrt(15) / 10, 5 / 18)):
        tm = t[:-1] + s * np.diff(t); r = np.exp(tm); dt = np.diff(t); args = [r] + list(st.fields(r)); c = cvec(r)
        f0 = (1 - s) * f[:-1] + s * f[1:]; g0 = (1 - s) * g[:-1] + s * g[1:]; f1 = np.diff(f) / (r * dt); g1 = np.diff(g) / (r * dt)
        Q4 += float(np.sum(wq * dt * r * L["l4"](*args, *c, f0, g0, f1, g1)))
    Q2 *= SC; Q4 *= SC
    return dict(sigma=-2 * Q2 / M, sigma_prime=2 * Q2 / M + 8 * Q4 / M)
def fem_b_rich(st, cpl, kT, b, N=1600):
    a = fem_b(st, cpl, kT, b, N, 1e5); c = fem_b(st, cpl, kT, b, N * 6 // 5, 1e6)
    return {k: c[k] + (c[k] - a[k]) / 9.0 for k in ("sigma", "sigma_prime")}
def bcoup_task(a):
    e, m = a; st = getstar(e, m); out = dict(eos=e, M=m)
    r0 = fem_b_rich(st, RC.CPL, 1.0, 0.0); r1 = fem_b_rich(st, RC.CPL, 1.0, 1e5)
    out["a2_b0"] = RC.a2(r0, m); out["a2_b1e5"] = RC.a2(r1, m); out["da2_db"] = (out["a2_b1e5"] - out["a2_b0"]) / 1e5
    out["b_cancel"] = -out["a2_b0"] / out["da2_db"]; return out

# ------------------------------------------------------------------ drivers
def pmap(fn, tasks, npr):
    if npr <= 1:
        return [fn(t) for t in tasks]
    import multiprocessing as mp
    with mp.get_context("fork").Pool(npr) as P:
        return P.map(fn, tasks, chunksize=1)

def summarize_need(rows, key, base):
    """per star, the parameter value at which |alpha2-hat| crosses the bound (log interpolation in the parameter)."""
    out = {}
    for e, m in STARS:
        rr = sorted([r for r in rows if r["eos"] == e and r["M"] == m], key=lambda r: r[key])
        out["%s%.1f" % (e, m)] = [(r[key], r["a2_cpl"], abs(r["a2_cpl"]) < RC.BOUND) for r in rr]
    return out

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--part"); ap.add_argument("--all", action="store_true"); ap.add_argument("--np", type=int, default=4)
    ap.add_argument("--check", action="store_true"); a = ap.parse_args()
    if a.check:
        return check()
    parts = ["base", "m1", "yukawa", "sun", "admix", "thin", "galileon", "saturation", "quad", "cancel", "bcoup"] if a.all else a.part.split(",")
    for p in parts:
        t0 = time.time()
        if p == "base":
            save("base", pmap(base_task, STARS, a.np))
        elif p == "m1":
            part_m1()
        elif p == "yukawa":
            part_yukawa()
        elif p == "sun":
            part_sun()
        elif p == "admix":
            rows = pmap(admix_task, [(e, m, ab) for e, m in STARS for ab in (0.0, 300.0, 1000.0, 3000.0)], a.np); save("admix", dict(rows=rows, by_star=summarize_need(rows, "a_over_b", None)))
        elif p == "thin":
            rows = pmap(thin_task, [(e, m, f) for e, m in STARS for f in (3e-3, 1e-3, 3e-4, 1e-4)], a.np); save("thin", dict(rows=rows, by_star=summarize_need(rows, "f", None)))
        elif p == "galileon":
            rows = pmap(gal_task, [(e, m, rv) for e, m in STARS for rv in (1e2, 1e3, 1e4, 1e5, 3e5, 1e6)], a.np); save("galileon", dict(rows=rows, by_star=summarize_need(rows, "rhoV", None)))
        elif p == "saturation":
            rows = pmap(sat_task, [(e, m, s, "tanh") for e, m in STARS for s in (1e-10, 3e-10, 5e-10, 1e-9, 2e-9)], a.np); save("saturation", dict(rows=rows, by_star=summarize_need(rows, "s", None)))
        elif p == "quad":
            rows = pmap(sat_task, [(e, m, s, "quad") for e, m in STARS for s in (1.4e-7, 1e-9)], a.np); save("quad", dict(rows=rows))
        elif p == "cancel":
            tasks = [(e, m, c14, c2, max(5e-6, c14)) for e, m in CANCEL_STARS for c14 in (1e-9, 1e-8, 1e-7, 3e-7, 1e-6, 2e-6, 3e-6, 4e-6, 5.5e-6)
                     for c2 in (4e-6, 2.5e-5, 1e-4)]
            save("cancel", dict(rows=pmap(cancel_task, tasks, a.np)))
        elif p == "bcoup":
            save("bcoup", dict(rows=pmap(bcoup_task, STARS, a.np)))
        log("part", p, "done in %.0f s" % (time.time() - t0))

def check():
    """reduced recomputation (SLy 1.4 and H4 1.2) compared with the stored results; relative tolerance 1e-6 on alpha2-hat."""
    bad = []
    def cmp(name, new, old, tol=1e-6):
        rel = abs(new - old) / max(abs(old), 1e-30); ok = rel < tol
        print("%-44s new %.9e stored %.9e rel %.1e %s" % (name, new, old, rel, "ok" if ok else "MISMATCH"))
        if not ok:
            bad.append(name)
    base = {(r["eos"], r["M"]): r for r in json.load(open(os.path.join(OUT, "base.json")))}
    for e, m in (("SLy", 1.4), ("H4", 1.2)):
        b = base_task((e, m)); cmp("base a2_cpl %s %.1f" % (e, m), b["a2_cpl"], base[(e, m)]["a2_cpl"])
        g = {(r["eos"], r["M"], r["rhoV"]): r for r in json.load(open(os.path.join(OUT, "galileon.json")))["rows"]}
        n = gal_task((e, m, 1e3)); cmp("galileon rhoV=1e3 %s %.1f" % (e, m), n["a2_cpl"], g[(e, m, 1e3)]["a2_cpl"])
        s = {(r["eos"], r["M"], r["s"]): r for r in json.load(open(os.path.join(OUT, "saturation.json")))["rows"]}
        n = sat_task((e, m, 2e-9, "tanh")); cmp("saturation s=2e-9 %s %.1f" % (e, m), n["a2_cpl"], s[(e, m, 2e-9)]["a2_cpl"], 1e-5)
        t = {(r["eos"], r["M"], r["f"]): r for r in json.load(open(os.path.join(OUT, "thin.json")))["rows"]}
        n = thin_task((e, m, 1e-3)); cmp("thin f=1e-3 %s %.1f" % (e, m), n["a2_cpl"], t[(e, m, 1e-3)]["a2_cpl"])
    part_m1()
    print("CHECK", "PASSED" if not bad else "FAILED: " + ", ".join(bad)); sys.exit(1 if bad else 0)

if __name__ == "__main__":
    main()
