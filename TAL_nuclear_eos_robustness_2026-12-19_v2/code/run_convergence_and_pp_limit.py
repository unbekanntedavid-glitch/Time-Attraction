#!/usr/bin/env python3
"""run_convergence_and_pp_limit.py (v2) — Targeted convergence study for APR and BSk25
(spatial mesh resolution + EOS interpolation scale & spline order) and controlled
one-parameter C^2 tanh-smoothed piecewise-polytrope (PP) limit test (delta -> 0)
for SLy_PP and APR4_PP at 1.4 M_sun.

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import csv
import json
import math
import time
import gzip
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator, make_interp_spline

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("HT4_RSTART", "2e-3")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS_DIR = os.path.join(ROOT, "results")
BG_CACHE_DIR = os.path.join(RESULTS_DIR, "bg_cache_conv")
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import eos_nuclear as EN
import eos_read2009 as ER

C_CGS = 2.99792458e10
C_KM_S = 299792.458
RHO_TO_KM = EN.RHO_TO_KM
P_TO_KM = EN.P_TO_KM
LN10 = math.log(10.0)


def _make_apr_custom(dxi_u=0.10, interp_kind="cubic", n_grid=5000):
    """Build APR tabulated EOS with controllable uniform knot spacing dxi_u and spline order."""
    table_path = os.path.join(EN.EOS_DATA_DIR, "LALSimNeutronStarEOS_APR.dat.gz")
    rows = []
    with gzip.open(table_path, "rt") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            rows.append([float(x) for x in s.split()])
    arr = np.array(rows, dtype=float)
    p_m2, e_m2 = arr[:, 0], arr[:, 1]
    mask = (p_m2 > 0) & (e_m2 > 0)
    p_cgs = (p_m2[mask] * 1e6) / P_TO_KM
    rho_cgs = (e_m2[mask] * 1e6) / RHO_TO_KM
    xi_raw = np.log10(rho_cgs)
    zeta_raw = np.log10(p_cgs)
    keep = [0]
    for i in range(1, len(xi_raw)):
        if xi_raw[i] > xi_raw[keep[-1]] + 1e-6 and zeta_raw[i] > zeta_raw[keep[-1]] + 1e-7:
            keep.append(i)
    xi_tab = xi_raw[keep]
    zeta_tab = zeta_raw[keep]

    pchip_raw = PchipInterpolator(xi_tab, zeta_tab)
    if dxi_u is None:
        # Use raw filtered knots directly (min spacing 0.015)
        xi_clean = [xi_tab[0]]
        z_clean = [zeta_tab[0]]
        for xk, zk in zip(xi_tab[1:], zeta_tab[1:]):
            if xk - xi_clean[-1] >= 0.015 and zk > z_clean[-1] + 1e-5:
                xi_clean.append(xk)
                z_clean.append(zk)
        if xi_tab[-1] - xi_clean[-1] > 1e-4:
            xi_clean.append(xi_tab[-1])
            z_clean.append(zeta_tab[-1])
        xi_u = np.array(xi_clean)
        zeta_u = np.array(z_clean)
    else:
        n_u = int(round((xi_tab[-1] - xi_tab[0]) / dxi_u)) + 1
        xi_u = np.linspace(xi_tab[0], xi_tab[-1], n_u)
        zeta_u = pchip_raw(xi_u)

    if interp_kind == "cubic":
        spl = CubicSpline(xi_u, zeta_u, bc_type="not-a-knot")
        spl_d1 = spl.derivative(1)
        spl_d2 = spl.derivative(2)
    elif interp_kind == "quintic":
        spl = make_interp_spline(xi_u, zeta_u, k=5)
        spl_d1 = spl.derivative(1)
        spl_d2 = spl.derivative(2)
    elif interp_kind == "pchip":
        spl = PchipInterpolator(xi_u, zeta_u)
        spl_d1 = spl.derivative(1)
        spl_d2 = spl.derivative(2)
    else:
        raise ValueError(interp_kind)

    x_lo, x_hi = float(xi_u[0]), float(xi_u[-1])

    def zeta_fn(xi):
        if np.ndim(xi) == 0:
            xv = min(max(float(xi), x_lo), x_hi)
            return float(spl(xv)), float(spl_d1(xv)), float(spl_d2(xv))
        xc = np.clip(np.asarray(xi, dtype=float), x_lo, x_hi)
        return spl(xc), spl_d1(xc), spl_d2(xc)

    tag = f"APR_{interp_kind}_dxi{dxi_u if dxi_u is not None else 'raw'}_ng{n_grid}"
    return EN.SmoothBarotropicEOS(tag, zeta_fn, xi_min=max(5.0, x_lo), xi_max=x_hi, n_grid=n_grid)


def _make_bsk25_custom(n_grid=5000):
    a = EN.P18_PARAMS["BSk25"]
    return EN.SmoothBarotropicEOS(
        f"BSk25_ng{n_grid}",
        lambda xi, a=a: EN._zeta_bsk(xi, a, pearson_order=True),
        xi_min=6.5,
        xi_max=16.5,
        n_grid=n_grid,
    )


class SmoothedRead2009EOS:
    """One-parameter C^infty tanh-smoothed version of a Read et al. (2009) piecewise polytrope.

    Replaces the 6 step discontinuities in Gamma(x) = d ln P / d ln rho (x = log10(rho [g/cm^3]))
    with smooth transitions of width delta = Delta(log10 rho):
        Gamma_delta(x) = Gamma_0 + sum_{k=0}^5 (Delta Gamma_k / 2) * (1 + tanh((x - x_k) / delta)).
    Analytically integrates ln P(x) (anchored at core dividing density rho1 = 10^14.7 g/cm^3),
    thermodynamically integrates eps(rho) = rho * (1 + integral_0^rho P(r)/r^2 dr),
    and evaluates exact smooth (rho, p, eps, E1, E2) with B_{4,delta} = 0 identically.
    """

    def __init__(self, pp_name, delta):
        self.pp_name = pp_name
        self.delta = float(delta)
        self.name = f"{pp_name}_smooth_d{delta:.4f}"
        pp = EN.Read2009Polytrope(pp_name)
        self._pp = pp
        self._G = np.array(pp.G, dtype=float)           # length 7
        self._dG = np.diff(self._G)                     # length 6
        self._xk = np.log10(np.array(pp.rb, dtype=float))  # 6 transition log10(rho)
        self._x_ref = 14.7                              # anchor at rho1 = 10^14.7 g/cm^3
        # Exact Read2009 P(rho1)/c^2 in g/cm^3
        key = pp_name if pp_name in EN.READ_CORE else pp_name + "_PP"
        lp1 = EN.READ_CORE[key][0]
        self._ln_p_ref = math.log(10.0**lp1 / C_CGS**2) # ln(P/c^2 [g/cm^3])

        # Build clustered x-grid covering [4.0, 16.5] with dense points around every transition x_k
        x_lo, x_hi = 4.0, 16.5
        pts = [np.linspace(x_lo, x_hi, 2400)]
        for xk in self._xk:
            # Cluster tightly inside +-12*delta around each transition
            w = max(self.delta, 1e-4)
            pts.append(np.linspace(max(x_lo, xk - 12.0 * w), min(x_hi, xk + 12.0 * w), 360))
            pts.append(np.linspace(max(x_lo, xk - 3.0 * w), min(x_hi, xk + 3.0 * w), 240))
        x_grid = np.unique(np.concatenate(pts))
        # Ensure minimum separation so splines stay well-conditioned
        keep = [0]
        for i in range(1, len(x_grid)):
            if x_grid[i] - x_grid[keep[-1]] >= 1e-7:
                keep.append(i)
        self._x_grid = x_grid[keep]

        # Exact ln(P/c^2) at x_lo and along x_grid
        # First law: d(eps/rho)/dx = ln(10) * (P/c^2) / rho
        # Low-density tail below x_lo: exact polytrope P = K_0 * rho^{G_0} => u(x_lo) = P(x_lo)/((G_0-1)*rho(x_lo))
        p_lo = math.exp(self._ln_p_of_x(x_lo))
        rho_lo = 10.0**x_lo
        u_lo = p_lo / ((self._G[0] - 1.0) * rho_lo)

        # 8-point Gauss-Legendre integration of du/dx = ln(10) * P(x)/rho(x) across every subinterval
        gl_x, gl_w = np.polynomial.legendre.leggauss(8)
        a = self._x_grid[:-1, None]
        b = self._x_grid[1:, None]
        mid = 0.5 * (a + b)
        half = 0.5 * (b - a)
        xq = mid + half * gl_x[None, :]
        ln_pq = self._ln_p_of_x(xq)
        integrand = LN10 * np.exp(ln_pq - LN10 * xq)
        du = half[:, 0] * np.sum(gl_w[None, :] * integrand, axis=1)
        u_grid = np.empty_like(self._x_grid)
        u_grid[0] = u_lo
        u_grid[1:] = u_lo + np.cumsum(du)

        self._u_grid = u_grid
        ln_p_grid = self._ln_p_of_x(self._x_grid)
        p_over_rho = np.exp(ln_p_grid - LN10 * self._x_grid)
        # Relativistic specific enthalpy H = ln((eps + P)/rho) = ln(1 + u + P/rho)
        H_grid = np.log1p(u_grid + p_over_rho)
        self._H_grid = H_grid
        self._H_min = float(H_grid[0])
        self._H_max = float(H_grid[-1])

        self._logH_grid = np.log(H_grid)
        self._x_of_logH = CubicSpline(self._logH_grid, self._x_grid)
        self._u_of_x = CubicSpline(self._x_grid, self._u_grid)
        self._lh_x = self._logH_grid
        self._lh_c = self._x_of_logH.c
        self._lh_n = len(self._logH_grid) - 2
        self._ux_x = self._x_grid
        self._ux_c = self._u_of_x.c
        self._ux_n = len(self._x_grid) - 2

        # Set radial segment breakpoints bracketing every smooth transition layer so the BVP grid
        # resolves the sech^2( (x - x_k)/delta ) spike cleanly with zero E1 jumps!
        bpts = []
        for xk in self._xk:
            xx = float(np.clip(xk, x_lo + 1e-4, x_hi - 1e-4))
            Hk = float(np.interp(xx, self._x_grid, self._H_grid))
            if Hk > self._H_min * 1.1:
                bpts.append(Hk)
        bpts = sorted(bpts)
        # Deduplicate close breakpoints
        clean_bpts = []
        for Hk in bpts:
            if not clean_bpts or Hk > clean_bpts[-1] * 1.0005:
                clean_bpts.append(Hk)
        self.Hb = np.array(clean_bpts, dtype=float)
        self.hb = self.Hb

    @staticmethod
    def _log_2cosh(z):
        az = np.abs(z)
        return az + np.log1p(np.exp(-2.0 * az))

    def _int_gamma(self, x):
        """Exact antiderivative of Gamma_delta(x) up to a constant."""
        # int (1 + tanh((x-xk)/d))/2 dx = 0.5*(x - xk) + 0.5*d*ln(cosh((x-xk)/d))
        # Using log(2*cosh(z)) - ln(2) avoids overflow for arbitrary z
        xa = np.asarray(x, dtype=float)
        res = self._G[0] * xa
        d = self.delta
        for dG, xk in zip(self._dG, self._xk):
            z = (xa - xk) / d
            res = res + 0.5 * dG * ((xa - xk) + d * (self._log_2cosh(z) - math.log(2.0)))
        return res

    def _ln_p_of_x(self, x):
        return self._ln_p_ref + LN10 * (self._int_gamma(x) - float(self._int_gamma(self._x_ref)))

    def _gamma_and_deriv(self, x):
        g = float(self._G[0])
        dg_dx = 0.0
        d = self.delta
        for dG, xk in zip(self._dG, self._xk):
            z = (x - xk) / d
            if z > 40.0:
                th = 1.0
                sech2 = 0.0
            elif z < -40.0:
                th = -1.0
                sech2 = 0.0
            else:
                th = math.tanh(z)
                ch = math.cosh(z)
                sech2 = 1.0 / (ch * ch)
            g += 0.5 * float(dG) * (1.0 + th)
            dg_dx += 0.5 * float(dG) * sech2 / d
        return g, dg_dx

    def state(self, H):
        H = float(H)
        if H <= 1e-18:
            return 0.0, 0.0, 0.0, 0.0, 0.0
        if H <= self._H_min:
            # Exact low-density polytrope tail
            K = self._pp.Kkm[0]
            Gm = self._pp.G[0]
            hh = math.exp(H)
            rho = ((hh - 1.0) * (Gm - 1.0) / (Gm * K))**(1.0 / (Gm - 1.0))
            p = K * rho**Gm
            eps = rho + p / (Gm - 1.0)
            E1 = hh**2 * rho**(2.0 - Gm) / (Gm * K)
            drho_dH = hh / (Gm * K * rho**(Gm - 2.0))
            E2 = (2.0 * hh**2 * rho**(2.0 - Gm) + hh**2 * (2.0 - Gm) * rho**(1.0 - Gm) * drho_dH) / (Gm * K)
            return rho, p, eps, E1, E2

        Hc = H if H < self._H_max else self._H_max
        lh = math.log(Hc)
        idx = int(np.searchsorted(self._lh_x, lh, side="right")) - 1
        if idx < 0: idx = 0
        elif idx > self._lh_n: idx = self._lh_n
        dlh = lh - float(self._lh_x[idx])
        c = self._lh_c
        x = ((float(c[0, idx]) * dlh + float(c[1, idx])) * dlh + float(c[2, idx])) * dlh + float(c[3, idx])

        ln_p = float(self._ln_p_of_x(x))
        p_over_rho = math.exp(ln_p - LN10 * x)
        iu = int(np.searchsorted(self._ux_x, x, side="right")) - 1
        if iu < 0: iu = 0
        elif iu > self._ux_n: iu = self._ux_n
        dux = x - float(self._ux_x[iu])
        cu = self._ux_c
        u = ((float(cu[0, iu]) * dux + float(cu[1, iu])) * dux + float(cu[2, iu])) * dux + float(cu[3, iu])
        rho_cgs = 10.0**x
        p_cgs_c2 = math.exp(ln_p)
        eps_cgs = rho_cgs * (1.0 + u)
        rho_km = rho_cgs * RHO_TO_KM
        p_km = p_cgs_c2 * RHO_TO_KM
        eps_km = eps_cgs * RHO_TO_KM

        g, dg_dx = self._gamma_and_deriv(x)
        ep = eps_km + p_km
        # c_s^2 = dP/deps = Gamma * P / (eps + P)
        cs2 = g * p_km / ep
        # E1 = (eps + P) / c_s^2 = (eps + P)^2 / (Gamma * P)
        E1 = ep / cs2
        # Exact dE1/dH via chain rule:
        # d(ln E1)/dH = 2*(E1 + ep)/ep - (d(ln Gamma)/dH + d(ln P)/dH)
        # Since dP/dH = ep, d(ln P)/dH = ep / P; and dH/dx = LN10 * cs2 => dx/dH = 1 / (LN10 * cs2)
        dlnE1_dH = 2.0 * (E1 + ep) / ep - ep / p_km - (dg_dx / g) / (LN10 * cs2)
        E2 = E1 * dlnE1_dH
        return rho_km, p_km, eps_km, E1, E2

    def E1_jumps(self):
        return [(float(Hk), 0.0) for Hk in self.Hb]


def _run_o4_worker(spec):
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["HT4_RSTART"] = "2e-3"
    if HERE not in sys.path:
        sys.path.insert(0, HERE)

    import ht4_solve as HS
    import ht4_cache as HC
    import coupled_o4_solve as CO4

    kind = spec["kind"]
    tag = spec["tag"]
    M = spec["M"]
    NR_resp = spec.get("NR_resp", 2000)
    min_seg = spec.get("min_seg", 65)
    rresp = spec.get("rresp", 200.0)

    def make_custom(_name):
        if kind == "apr":
            return _make_apr_custom(dxi_u=spec["dxi_u"], interp_kind=spec["interp_kind"], n_grid=spec.get("n_grid", 5000))
        elif kind == "bsk25":
            return _make_bsk25_custom(n_grid=spec["n_grid"])
        elif kind == "pp_smooth":
            return SmoothedRead2009EOS(spec["pp_name"], spec["delta"])
        elif kind == "pp_sharp":
            return EN.Read2009Polytrope(spec["pp_name"])
        raise ValueError(kind)

    HS.make_eos = make_custom
    HC.CACHE_DIR = BG_CACHE_DIR
    os.makedirs(BG_CACHE_DIR, exist_ok=True)

    def make_seg_grid_custom(st, R0, rmax, NR_in, NR_out=0, min_seg_arg=min_seg):
        R = st.R
        rk = sorted([st.r_of_H(Hk) for Hk in st.kinks if st.r_of_H(Hk) > R0 and st.r_of_H(Hk) < R])
        edges_in = [R0] + rk + [R]
        parts, segs = [], []
        i0 = 0
        for a_, b_ in zip(edges_in[:-1], edges_in[1:]):
            npt = max(min_seg_arg, int(NR_in * np.log(b_ / a_) / np.log(R / R0)) | 1) | 1
            sa = np.log(a_) + (1e-12 if a_ != R0 else 0.0)
            sb = np.log(b_) - 1e-12
            parts.append(np.linspace(sa, sb, npt))
            segs.append((i0, i0 + npt))
            i0 += npt
        if NR_out > 0 and rmax > R:
            sa = np.log(R) + 1e-12
            sb = np.log(rmax)
            npt = max(21, int(NR_out) | 1)
            parts.append(np.linspace(sa, sb, npt))
            segs.append((i0, i0 + npt))
            i0 += npt
        sg = np.concatenate(parts)
        rg = np.exp(sg)
        smid = np.concatenate([0.5 * (sg[a:b - 1] + sg[a + 1:b]) for a, b in segs])
        rmid = np.exp(smid)
        return sg, rg, smid, rmid, segs

    CO4.make_seg_grid = make_seg_grid_custom

    t0 = time.time()
    # Use unique tag as EOS name so cache never collides across convergence variants
    bg_tag = spec.get("bg_tag", tag)
    res = CO4.solve_case(
        eos=bg_tag, M=M, setn="b1", mode="tal", par=0.0,
        NR_resp=NR_resp, rresp=rresp, verbose=False,
    )
    k4_B = float(res["k4_B"])
    k4 = float(res["k4"])
    f_break_B = (C_KM_S / (2.0 * math.pi)) / math.sqrt(abs(k4_B)) if abs(k4_B) > 0 else float("inf")
    f_break_tot = (C_KM_S / (2.0 * math.pi)) / math.sqrt(abs(k4)) if abs(k4) > 0 else float("inf")

    out = {
        "tag": tag,
        "group": spec["group"],
        "eos_family": spec.get("eos_family", kind),
        "M": M,
        "dxi_u": spec.get("dxi_u"),
        "interp_kind": spec.get("interp_kind"),
        "n_grid": spec.get("n_grid"),
        "NR_resp": NR_resp,
        "min_seg": min_seg,
        "delta": spec.get("delta"),
        "R": float(res["R"]),
        "C": float(res["C"]),
        "I": float(res["I"]),
        "J3": float(res["J3"]),
        "B2": float(res["B2"]),
        "B4_smooth": float(res["B4_smooth"]),
        "B4_delta": float(res["B4_delta"]),
        "B4": float(res["B4"]),
        "k4_B": k4_B,
        "k4_J": float(res["k4_J"]),
        "k4": k4,
        "f_break_B_Hz": f_break_B,
        "f_break_tot_Hz": f_break_tot,
        "dlam_a3": float(res["diag"]["dlam_a3"]),
        "dlam_b0": float(res["diag"]["dlam_b0"]),
        "dlam_b90": float(res["diag"]["dlam_b90"]),
        "elapsed_s": round(time.time() - t0, 2),
    }
    return out


def _run_l1_conv_worker(spec):
    """Check Branch B c2_crit convergence for APR (dxi_u) and BSk25 (n_grid)."""
    os.environ["OMP_NUM_THREADS"] = "1"
    if HERE not in sys.path:
        sys.path.insert(0, HERE)
    import eos_and_bg_independent as BG
    import l1_stability_independent as L1

    kind = spec["kind"]
    tag = spec["tag"]

    def make_c(_name):
        if kind == "apr":
            return _make_apr_custom(dxi_u=spec["dxi_u"], interp_kind=spec["interp_kind"], n_grid=spec.get("n_grid", 5000))
        return _make_bsk25_custom(n_grid=spec["n_grid"])

    BG.make_eos = make_c
    l1_ops = L1.load_l1_lambdas()
    star = BG.IndependentStar(tag, 1.4)

    def is_unstab(log10_c2):
        cpl = L1.cpl_from(1e-6, 1e-6, 10.0**log10_c2, 0.0)
        sys_ = L1.L1SpectralSystem(star, l1_ops, cpl, kT=1.0, ne_in=20, ne_out=18, p=8, rout_fac=1e5, bc="dirichlet")
        return sys_.sturm_count(0.0) >= 1

    lo, hi = -8.0, -4.0
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        if is_unstab(mid):
            lo = mid
        else:
            hi = mid
    return {
        "tag": tag,
        "R_km": float(star.R),
        "c2_crit": float(10.0**(0.5 * (lo + hi))),
    }



def run_part_a(n_workers):
    t0 = time.time()
    conv_specs = [
        dict(tag="APR_cub_dxi0.20", group="apr_interp", eos_family="APR", kind="apr", M=1.4, dxi_u=0.20, interp_kind="cubic", NR_resp=2000, min_seg=65),
        dict(tag="APR_cub_dxi0.15", group="apr_interp", eos_family="APR", kind="apr", M=1.4, dxi_u=0.15, interp_kind="cubic", NR_resp=2000, min_seg=65),
        dict(tag="APR_cub_dxi0.10_v1", group="apr_interp", eos_family="APR", kind="apr", M=1.4, dxi_u=0.10, interp_kind="cubic", NR_resp=2000, min_seg=65),
        dict(tag="APR_cub_dxi0.075", group="apr_interp", eos_family="APR", kind="apr", M=1.4, dxi_u=0.075, interp_kind="cubic", NR_resp=2000, min_seg=65),
        dict(tag="APR_cub_dxi0.025", group="apr_interp", eos_family="APR", kind="apr", M=1.4, dxi_u=0.025, interp_kind="cubic", NR_resp=2000, min_seg=65),
        dict(tag="APR_qui_dxi0.10", group="apr_interp", eos_family="APR", kind="apr", M=1.4, dxi_u=0.10, interp_kind="quintic", NR_resp=2000, min_seg=65),
        dict(tag="APR_pchip_dxi0.10", group="apr_interp", eos_family="APR", kind="apr", M=1.4, dxi_u=0.10, interp_kind="pchip", NR_resp=2000, min_seg=65),
        dict(tag="APR_pchip_raw", group="apr_interp", eos_family="APR", kind="apr", M=1.4, dxi_u=None, interp_kind="pchip", NR_resp=2000, min_seg=65),
        dict(tag="APR_mesh_NR1000", bg_tag="APR_cub_dxi0.10_v1", group="apr_mesh", eos_family="APR", kind="apr", M=1.4, dxi_u=0.10, interp_kind="cubic", NR_resp=1000, min_seg=33),
        dict(tag="APR_mesh_NR3000", bg_tag="APR_cub_dxi0.10_v1", group="apr_mesh", eos_family="APR", kind="apr", M=1.4, dxi_u=0.10, interp_kind="cubic", NR_resp=3000, min_seg=97),
        dict(tag="BSk25_ng1000", group="bsk25_interp", eos_family="BSk25", kind="bsk25", M=1.4, n_grid=1000, NR_resp=2000, min_seg=65),
        dict(tag="BSk25_ng2500", group="bsk25_interp", eos_family="BSk25", kind="bsk25", M=1.4, n_grid=2500, NR_resp=2000, min_seg=65),
        dict(tag="BSk25_ng5000_v1", group="bsk25_interp", eos_family="BSk25", kind="bsk25", M=1.4, n_grid=5000, NR_resp=2000, min_seg=65),
        dict(tag="BSk25_ng10000", group="bsk25_interp", eos_family="BSk25", kind="bsk25", M=1.4, n_grid=10000, NR_resp=2000, min_seg=65),
        dict(tag="BSk25_mesh_NR1000", bg_tag="BSk25_ng5000_v1", group="bsk25_mesh", eos_family="BSk25", kind="bsk25", M=1.4, n_grid=5000, NR_resp=1000, min_seg=33),
        dict(tag="BSk25_mesh_NR3000", bg_tag="BSk25_ng5000_v1", group="bsk25_mesh", eos_family="BSk25", kind="bsk25", M=1.4, n_grid=5000, NR_resp=3000, min_seg=97),
    ]

    print(f"[Step 3A] Running {len(conv_specs)} APR & BSk25 O(Omega^4) convergence cases...", flush=True)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        conv_rows = list(ex.map(_run_o4_worker, conv_specs))

    l1_conv_specs = [
        dict(tag="APR_cub_dxi0.20", kind="apr", dxi_u=0.20, interp_kind="cubic"),
        dict(tag="APR_cub_dxi0.10_v1", kind="apr", dxi_u=0.10, interp_kind="cubic"),
        dict(tag="APR_cub_dxi0.075", kind="apr", dxi_u=0.075, interp_kind="cubic"),
        dict(tag="APR_cub_dxi0.025", kind="apr", dxi_u=0.025, interp_kind="cubic"),
        dict(tag="BSk25_ng1000", kind="bsk25", n_grid=1000),
        dict(tag="BSk25_ng5000_v1", kind="bsk25", n_grid=5000),
        dict(tag="BSk25_ng10000", kind="bsk25", n_grid=10000),
    ]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        l1_conv_rows = list(ex.map(_run_l1_conv_worker, l1_conv_specs))
    l1_conv_map = {r["tag"]: r["c2_crit"] for r in l1_conv_rows}
    for r in conv_rows:
        r["c2_crit_1p4"] = l1_conv_map.get(r["tag"])

    with open(os.path.join(RESULTS_DIR, "convergence_apr_bsk25.json"), "w") as f:
        json.dump(conv_rows, f, indent=2)
    with open(os.path.join(RESULTS_DIR, "convergence_apr_bsk25.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
        w.writeheader()
        w.writerows(conv_rows)

    print(f"=== APR & BSk25 CONVERGENCE SUMMARY ({time.time()-t0:.1f}s) ===")
    for r in conv_rows:
        c2s = f" c2={r['c2_crit_1p4']:.5e}" if r["c2_crit_1p4"] else ""
        print(f"  {r['tag']:20s} R={r['R']:.4f} B2={r['B2']:.4e} B4={r['B4']:+.5e} k4={r['k4']:+8.2f} dlam={r['dlam_a3']:+.1e}{c2s}", flush=True)


def run_part_b(n_workers, which="both"):
    t0 = time.time()
    deltas = [0.20, 0.10, 0.05, 0.02, 0.01, 0.005, 0.002]
    fams = ["SLy_PP", "APR4_PP"] if which == "both" else ([which])
    pp_specs = []
    for pp_name in fams:
        pp_specs.append(dict(tag=f"{pp_name}_sharp", group=f"pp_limit_{pp_name}", eos_family=pp_name, kind="pp_sharp", pp_name=pp_name, M=1.4, delta=0.0, NR_resp=2000, min_seg=65))
        for d in deltas:
            nr = 2400 if d <= 0.01 else 2000
            ms = 97 if d <= 0.01 else 65
            pp_specs.append(dict(tag=f"{pp_name}_d{d:.4f}", group=f"pp_limit_{pp_name}", eos_family=pp_name, kind="pp_smooth", pp_name=pp_name, M=1.4, delta=d, NR_resp=nr, min_seg=ms))

    print(f"[Step 3B-{which}] Running {len(pp_specs)} controlled PP-smoothing limit cases on {n_workers} workers...", flush=True)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        new_rows = list(ex.map(_run_o4_worker, pp_specs))

    # Merge with any existing rows for other families
    out_json = os.path.join(RESULTS_DIR, "pp_smoothing_limit.json")
    existing = []
    if os.path.exists(out_json) and which != "both":
        existing = [r for r in json.load(open(out_json)) if r["eos_family"] not in fams]
    pp_rows = existing + new_rows

    sharp_map = {r["eos_family"]: r for r in pp_rows if r["delta"] == 0.0}
    for r in pp_rows:
        sh = sharp_map[r["eos_family"]]
        r["B4_sharp_total"] = sh["B4"]
        r["B4_sharp_smooth"] = sh["B4_smooth"]
        r["B4_sharp_delta"] = sh["B4_delta"]
        r["B4_diff_from_sharp"] = r["B4"] - sh["B4"]
        r["k4_diff_from_sharp"] = r["k4"] - sh["k4"]
        r["k4_rel_diff_from_sharp_pct"] = 100.0 * (r["k4"] - sh["k4"]) / abs(sh["k4"])

    with open(out_json, "w") as f:
        json.dump(pp_rows, f, indent=2)
    with open(os.path.join(RESULTS_DIR, "pp_smoothing_limit.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pp_rows[0].keys()))
        w.writeheader()
        w.writerows(pp_rows)

    print(f"=== CONTROLLED PP-SMOOTHING LIMIT SUMMARY ({which}, {time.time()-t0:.1f}s) ===")
    for r in new_rows:
        print(f"  {r['tag']:20s} d={r['delta']:6.4f} R={r['R']:.4f} B4_sm={r['B4_smooth']:+.5e} B4_dl={r['B4_delta']:+.3e} B4={r['B4']:+.5e} k4={r['k4']:+8.2f} (dk4={r['k4_rel_diff_from_sharp_pct']:+6.2f}%)", flush=True)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["a", "b", "b_sly", "b_apr4", "all"], default="all")
    args = ap.parse_args()
    os.makedirs(RESULTS_DIR, exist_ok=True)
    os.makedirs(BG_CACHE_DIR, exist_ok=True)
    n_workers = int(os.environ.get("CONV_WORKERS", "8"))
    if args.part in ("a", "all"):
        run_part_a(n_workers)
    if args.part in ("b", "all"):
        run_part_b(n_workers, "both")
    elif args.part == "b_sly":
        run_part_b(n_workers, "SLy_PP")
    elif args.part == "b_apr4":
        run_part_b(n_workers, "APR4_PP")


if __name__ == "__main__":
    main()
