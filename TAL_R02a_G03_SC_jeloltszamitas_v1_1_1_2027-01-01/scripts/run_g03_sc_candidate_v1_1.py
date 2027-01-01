#!/usr/bin/env python3
# © 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
Frozen candidate computation runner for TAL R02a G03-SC (v1.1).
Implements G03-SC specification v1.2 (tightened base_bg_rtol=3e-13 test with
all spec v1.1 thresholds and gate definitions P01-P08 unchanged, plus
pre-registered 8-level diagnostic convergence ladder) on the existing M5-d benchmark.

Original G03 remains FAIL (0.0006336400706937403 > 1e-8).
G03-SC is a proposed replacement gate; a PASS means the candidate criteria were
met in this run, not authorial adoption of the gate.

Exit codes (per specification P09):
  0: PASS — all checks satisfied.
  1: RUNTIME_OR_IO_ERROR — execution or manifest integrity error.
  2: COMPARISON_MISMATCH — structural or tolerance comparison discrepancy.
  3: GATE_OR_CONTROL_FAIL — acceptance criterion or control failure.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime
import hashlib
import json
import math
import os
import platform
import sys
import time
import traceback
import warnings
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np
import scipy
from scipy.integrate import DOP853, quad, solve_ivp
from scipy.integrate._ivp.common import validate_tol
from scipy.linalg import null_space
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_NAME = "SHA256SUMS_G03_SC_jeloltszamitas_v1_1"

EXPECTED_INPUT_HASHES = {
    "inputs/tal_sgr_bvp_core.py": "e05e8cf7e71900b84fbdc98594c93e12e8fccf45ab1665e5cc92da555289c207",
    "inputs/m5d_reference_star_v1_1.json": "25cfb5c25ebe4cfe190ae0d5ac984d7aa5501bf70dc40e30f175ca22fa170240",
    "inputs/g03_diagnozis_results.json": "bc092e8d575f9a3cea3e5f0bf4efce9e70656c289c218343c025bc7d2f882630",
    "inputs/acceptance_criteria_g03_diagnozis_v1_0.json": "c713bc9655399c7c291c3296b85fd1e02a0b31d80bd4515e4ef5a392e7de0f86",
    "spec/g03_sc_spec_and_criteria_v1_0.json": "7cdc45484005342b1d46de84850d80fed174a8abaed5f433aaa143b7d8d6e488",
    "spec/g03_sc_spec_and_criteria_v1_1.json": "2031fbf52f866273619e5ec418eed7bbd4acaf8e4cd09c0fb93d43458f2b77e9",
    "spec/g03_sc_spec_and_criteria_v1_2.json": "7cb6f0b0f754a64286c8cd67a2ea99b29a432f2d1eaa01656c5221b29e556bc7",
    "scripts/run_g03_sc_candidate.py": "2e8f7e9e789dbb39f4ee6acfa66e72dc6a348a63d3dadc1b2ab44c8ea2f32674",
}

RUNNER_CONFIG = {
    "runner_version": "1.1",
    "spec_version": "1.2",
    "operative_supplement_timestamp": "18:58 CET = 17:58 UTC",
    "benchmark": "M5-d (SLy4, 1.4 Msun, G0_calibrated)",
    "r0_km": 1e-3,
    "rmax_mult": 2400.0,
    "n_quad_ext": 1000,
    "n_seg_interior_pts_each": 999,
    "base_bg_rtol": 3e-13,
    "base_boost_tol": 1e-12,
    "base_boost_max_step": 0.005,
    "fd4_ht": 1e-5,
    "p05_tol_sweep": [1e-8, 1e-9, 1e-10, 1e-11, 1e-12],
    "p05_tol_sweep_fixed_max_step": 0.005,
    "p05_step_sweep": [0.08, 0.04, 0.02, 0.01, 0.005],
    "p05_step_sweep_fixed_tol": 1e-12,
    "p05_step_sweep_ref": 0.005,
    "p06_knot_perturb_dt": 1e-12,
    "p07_bg_rtols": [3e-10, 3e-11, 3e-12, 1e-12, 3e-13, 1e-13, 3e-14, 1e-14],
    "p07_boost_tols": [1e-10, 1e-11, 1e-12],
    "thresholds": {
        "p02_defect": 1e-8,
        "p03_fd4_defect": 1e-8,
        "p03_pointwise_agreement": 5e-10,
        "p04_knot_continuity": 1e-14,
        "p04_surface_matching": 1e-11,
        "p05_tol_reduction_factor": 100.0,
        "p05_step_stability": 1e-9,
        "p06_dR_rel": 1e-9,
        "p06_dM_rel": 1e-10,
        "p06_db1_rel": 1e-8,
        "p06_knot_perturb_defect": 1e-8,
        "p06_knot_perturb_shift": 1e-9,
    },
    "comparison_tolerances": {
        "defect_abs": 1e-10,
        "defect_rel": 0.25,
        "observable_rel": 1e-9,
        "observable_abs": 1e-12,
    },
}


class GuardRejection(Exception):
    """Named structural, coverage, knot, or threshold guard rejection."""

    def __init__(self, guard_id: str, error_category: str, message: str):
        super().__init__(f"[{guard_id} / {error_category}] {message}")
        self.guard_id = guard_id
        self.error_category = error_category
        self.message = message


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_input_hashes() -> Dict[str, Any]:
    actuals = {}
    mismatches = []
    for rel, expected in EXPECTED_INPUT_HASHES.items():
        p = ROOT / rel
        if not p.is_file():
            actuals[rel] = "MISSING"
            mismatches.append(rel)
        else:
            act = sha256_file(p)
            actuals[rel] = act
            if act != expected:
                mismatches.append(rel)
    return {"ok": len(mismatches) == 0, "actual": actuals, "mismatches": mismatches}


def verify_manifest() -> Tuple[bool, str]:
    mf = ROOT / MANIFEST_NAME
    if not mf.is_file():
        return False, f"Missing manifest {MANIFEST_NAME}"
    lines = [ln.strip() for ln in mf.read_text(encoding="utf-8").splitlines() if ln.strip()]
    entries: Dict[str, str] = {}
    for ln in lines:
        parts = ln.split("  ", 1)
        if len(parts) != 2:
            return False, f"Malformed manifest line: {ln}"
        h, rel = parts
        if rel in entries:
            return False, f"Duplicate manifest entry: {rel}"
        entries[rel] = h
    disk_files = {
        p.relative_to(ROOT).as_posix()
        for p in ROOT.rglob("*")
        if p.is_file() and p != mf and "__pycache__" not in p.parts
    }
    missing = sorted(disk_files - set(entries.keys()))
    extra = sorted(set(entries.keys()) - disk_files)
    if missing or extra:
        return False, f"Manifest set mismatch: missing={missing}, extra={extra}"
    bad = [rel for rel, exp in sorted(entries.items()) if sha256_file(ROOT / rel) != exp]
    if bad:
        return False, f"Hash mismatch: {bad}"
    return True, f"{len(entries)}/{len(entries)} files verified"


def load_core():
    sys.dont_write_bytecode = True
    inp_dir = str(ROOT / "inputs")
    if inp_dir not in sys.path:
        sys.path.insert(0, inp_dir)
    import tal_sgr_bvp_core as bvp
    return bvp


def tol_mapping_info(tol: float) -> Dict[str, float]:
    req_rtol = float(0.02 * tol)
    req_atol = float(1e-5 * tol)
    eps_100 = float(100.0 * np.finfo(float).eps)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        app_rtol, app_atol = validate_tol(req_rtol, req_atol, 4)
    return {
        "tol": float(tol),
        "requested_rtol": req_rtol,
        "requested_atol": req_atol,
        "library_rtol_floor_100eps": eps_100,
        "applied_rtol": float(app_rtol),
        "applied_atol": float(app_atol),
        "rtol_clamped_by_floor": bool(req_rtol < eps_100),
    }


def bg_tol_mapping_info(bg_rtol: float) -> Dict[str, Any]:
    req_rtol = float(bg_rtol)
    req_atol = float(bg_rtol * 1e-3)
    eps_100 = float(100.0 * np.finfo(float).eps)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        app_rtol, app_atol = validate_tol(req_rtol, req_atol, 6)
    return {
        "requested_rtol": req_rtol,
        "requested_atol": req_atol,
        "library_rtol_floor_100eps": eps_100,
        "applied_rtol": float(app_rtol),
        "applied_atol": float(app_atol),
        "rtol_clamped_by_floor": bool(req_rtol < eps_100),
    }


def eval_ode_sol_and_deriv(ode_sol: Any, t_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Exact evaluation of DOP853 dense polynomial and its analytic dY/dt."""
    t_arr = np.atleast_1d(np.asarray(t_arr, dtype=float))
    ts = ode_sol.ts
    interps = ode_sol.interpolants
    ascending = bool(ode_sol.ascending)
    ts_sorted = ode_sol.ts_sorted
    n_dim = int(interps[0].y_old.shape[0])
    Y = np.empty((n_dim, t_arr.size), dtype=float)
    dY = np.empty((n_dim, t_arr.size), dtype=float)

    if ascending:
        idx = np.searchsorted(ts_sorted, t_arr, side="right") - 1
        idx = np.clip(idx, 0, len(interps) - 1)
    else:
        idx = np.searchsorted(ts_sorted, t_arr, side="left")
        idx = np.clip(len(interps) - idx, 0, len(interps) - 1)

    for seg_id in np.unique(idx):
        mask = idx == seg_id
        t_sub = t_arr[mask]
        ip = interps[int(seg_id)]
        x = (t_sub - ip.t_old) / ip.h
        x2 = x[:, None]
        y = np.zeros((t_sub.size, n_dim), dtype=float)
        dy_dx = np.zeros((t_sub.size, n_dim), dtype=float)
        for i, f in enumerate(reversed(ip.F)):
            y = y + f
            if i % 2 == 0:
                dy_dx = dy_dx * x2 + y
                y = y * x2
            else:
                dy_dx = dy_dx * (1.0 - x2) - y
                y = y * (1.0 - x2)
        y = y + ip.y_old
        Y[:, mask] = y.T
        dY[:, mask] = (dy_dx / ip.h).T
    return Y, dY


class PiecewiseBackground:
    """Knot-split static background using event detection at SLy4 h_bounds."""

    def __init__(self, bvp_mod: Any, eos: Any, hc: float, phic: float, cp: Any, r0: float = 1e-3, rtol: float = 3e-12):
        self.bvp = bvp_mod
        self.eos = eos
        self.hc = float(hc)
        self.phic = float(phic)
        self.cp = cp
        self.r0 = float(r0)
        self.rtol = float(rtol)
        ec, pc, bc, _ = eos.values(hc)
        ec, pc, bc = float(ec), float(pc), float(bc)
        rhoc = math.exp(-cp.a * phic) * ec
        Pc = math.exp(-cp.a * phic) * pc
        self.an = 8.0 * bvp_mod.PI * cp.G * (rhoc + 3.0 * Pc) / (3.0 * (1.0 - cp.c14 / 2.0))
        self.bl = self.an - 8.0 * bvp_mod.PI * cp.G * Pc
        self.q1 = -4.0 * bvp_mod.PI * cp.G * cp.a * rhoc / 3.0
        y0 = [
            self.an * r0 * r0 / 2.0, self.an * r0,
            hc + (-self.an / 2.0 + cp.a * self.q1) * r0 * r0 / 2.0,
            phic + self.q1 * r0 * r0 / 2.0, self.q1 * r0,
            4.0 * bvp_mod.PI * bc * r0**3 / 3.0,
        ]

        hb_list = [float(hb) for hb in eos.h_bounds[1:] if 0.0 < hb < hc]
        hb_desc = sorted(hb_list, reverse=True) + [0.0]

        def make_rhs(seg_idx: int):
            g = float(eos.gammas[seg_idx])
            K = float(eos.K_geom[seg_idx])
            a_c = float(eos.a_consts[seg_idx])

            def rhs(r_val, y_val):
                nu, n, h, phi, psi, _ = y_val
                if h <= 0.0:
                    e, p, b = 0.0, 0.0, 0.0
                else:
                    w_m = math.expm1(h) if seg_idx == 0 else (math.exp(h) - 1.0 - a_c)
                    term = max(((g - 1.0) / g) * w_m / K, 1e-300)
                    b = term ** (1.0 / (g - 1.0))
                    p = K * (b ** g)
                    e = (1.0 + a_c) * b + p / (g - 1.0)
                npp, _, psip, _, el, _, _ = bvp_mod.static_coeff(r_val, n, phi, psi, e, p, cp)
                return [n, npp, -n / 2.0 + cp.a * psi, psi, psip, 4.0 * bvp_mod.PI * r_val * r_val * math.sqrt(float(el)) * b]

            return rhs

        self.segs = []
        self.knot_radii = []
        r_curr = r0
        y_curr = y0
        seg_idx = int(np.clip(np.searchsorted(eos.h_bounds, hc, side="right") - 1, 0, 6))

        for h_target in hb_desc:
            def ev(r_val, y_val, ht=h_target):
                return y_val[2] - ht
            ev.terminal = True
            ev.direction = -1
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                sol_s = solve_ivp(
                    make_rhs(seg_idx), (r_curr, 500.0), y_curr, method="DOP853",
                    rtol=rtol, atol=rtol * 1e-3, events=ev, dense_output=True, max_step=0.5,
                )
            if not sol_s.success or not len(sol_s.t_events[0]):
                raise RuntimeError(f"Piecewise background failed at h_target={h_target}")
            r_end = float(sol_s.t_events[0][0])
            y_end = sol_s.y_events[0][0].copy()
            self.segs.append((r_curr, r_end, seg_idx, sol_s))
            if h_target > 0.0:
                self.knot_radii.append(r_end)
            r_curr = r_end
            y_curr = y_end
            seg_idx -= 1

        self.R = r_curr
        nu, n, h, phi, psi, mb = y_curr
        yR = self.R * n
        self.k = float(psi / n)
        self.A = cp.c14 / 8.0 - self.k**2
        I = math.log1p(yR) if self.A == 0.0 else quad(lambda t: 1.0 / (1.0 + t + self.A * t * t), 0.0, yR, epsabs=2e-14, epsrel=2e-14)[0]
        H = 1.0 + yR + self.A * yR * yR
        self.nuinf = float(nu + I)
        self.phiinf = float(phi + self.k * I)
        self.phi_inf = self.phiinf
        self.Mmetric = float(self.R * yR / 2.0 * math.exp(-I / 2.0) / math.sqrt(H))
        self.m0 = self.Mmetric / cp.GE
        self.omega = -2.0 * self.k * self.Mmetric
        self.Mb = float(mb)
        self.yR = float(yR)
        self.I_R = float(I)
        self.ext = None

    def ensure_ext(self, rmax: float) -> None:
        if rmax <= self.R:
            return
        if self.ext is not None and self.ext.t[-1] >= math.log(rmax) - 1e-12:
            return

        def erhs(_, z):
            y, _ = z
            H = 1.0 + y + self.A * y * y
            return [-y * H, -y]

        ext_rtol = min(3e-13, self.rtol)
        ext_atol = min(1e-15, self.rtol * 1e-3)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            self.ext = solve_ivp(
                erhs, (math.log(self.R), math.log(rmax * 1.00001)), [self.yR, self.I_R],
                rtol=ext_rtol, atol=ext_atol, method="DOP853", dense_output=True, max_step=0.1,
            )

    def state_on_grid(self, r_grid: np.ndarray) -> np.ndarray:
        """Evaluate 6-component background state [nu, n, h, phi, psi, mb] on common interior grid."""
        rr = np.asarray(r_grid, dtype=float)
        out = np.empty((6, rr.size), dtype=float)
        for seg_idx_pos, (ra, rb, _, sol_s) in enumerate(self.segs):
            if seg_idx_pos == 0:
                mask = rr <= rb
            elif seg_idx_pos == len(self.segs) - 1:
                mask = rr > ra
            else:
                mask = (rr > ra) & (rr <= rb)
            if np.any(mask):
                out[:, mask] = sol_s.sol(rr[mask])
        return out

    def fields_in_seg(self, r: np.ndarray, seg_pos: int):
        rr = np.atleast_1d(np.asarray(r, dtype=float))
        _, _, eos_idx, sol_s = self.segs[seg_pos]
        st = sol_s.sol(rr)
        nu, n, h, phi, psi = st[:5]
        g = float(self.eos.gammas[eos_idx])
        K = float(self.eos.K_geom[eos_idx])
        a_c = float(self.eos.a_consts[eos_idx])
        hp = np.maximum(h, 0.0)
        w_m = np.expm1(hp) if eos_idx == 0 else (np.exp(hp) - 1.0 - a_c)
        term = np.maximum(((g - 1.0) / g) * w_m / K, 1e-300)
        nb = np.where(h > 0.0, term ** (1.0 / (g - 1.0)), 0.0)
        p = np.where(h > 0.0, K * (nb ** g), 0.0)
        e = np.where(h > 0.0, (1.0 + a_c) * nb + p / (g - 1.0), 0.0)
        cs2 = np.where(h > 0.0, g * p / np.maximum(e + p, 1e-300), 0.0)
        npp, lp, _, _, el, rho, P = self.bvp.static_coeff(rr, n, phi, psi, e, p, self.cp)
        eN_norm = np.exp((nu - self.nuinf) / 2.0)
        return n, npp, np.sqrt(el), lp, phi, rho, P, psi, eN_norm, cs2

    def fields_ext(self, r: np.ndarray):
        ro = np.atleast_1d(np.asarray(r, dtype=float))
        self.ensure_ext(float(np.max(ro)) * 1.001)
        y, Iy = self.ext.sol(np.log(ro))
        H = 1.0 + y + self.A * y * y
        n = y / ro
        npp = -y * (H + 1.0) / (ro * ro)
        lp = -y * (1.0 + 2.0 * self.A * y) / ro
        eN_norm = np.exp(-Iy / 2.0)
        ph = self.phi_inf - self.k * Iy
        zeros = np.zeros_like(n)
        return n, npp, np.sqrt(H), lp, ph, zeros, zeros, self.k * n, eN_norm, zeros


def solve_piecewise_phiinf_zero(bvp_mod: Any, eos: Any, hc: float, cp: Any, r0: float = 1e-3, rtol: float = 3e-12) -> PiecewiseBackground:
    if cp.a == 0.0:
        return PiecewiseBackground(bvp_mod, eos, hc, 0.0, cp, r0=r0, rtol=rtol)

    def f(phic: float) -> float:
        return PiecewiseBackground(bvp_mod, eos, hc, phic, cp, r0=r0, rtol=rtol).phi_inf

    phic_star = brentq(f, -0.05, 0.05, xtol=1e-13, rtol=1e-13)
    return PiecewiseBackground(bvp_mod, eos, hc, phic_star, cp, r0=r0, rtol=rtol)


def build_boost_data(bvp_mod: Any, bg: Any, rmax_mult: float = 2400.0) -> Dict[str, Any]:
    cp = bg.cp
    R = bg.R
    r0 = bg.r0
    rm = R * rmax_mult
    bg.ensure_ext(rm)

    ec, pc, _, _ = bg.eos.values(bg.hc)
    rhoc = math.exp(-cp.a * bg.phic) * float(ec)
    Pc = math.exp(-cp.a * bg.phic) * float(pc)
    Dw = -8.0 * bvp_mod.PI * cp.G * (rhoc + Pc) * math.expm1(2.0 * cp.a * bg.phic) / cp.c2
    c1, c2, c14 = cp.c1, cp.c2, cp.c14
    cw = 2.0 * (4 * c1 * c2 + c1 - 2 * c2) / (c2 * (2 * c1 - 1.0))
    cb = 2.0 * (2 * c1 * c2 + 3 * c1 - c2) / (c2 * (2 * c1 - 1.0))
    c0 = 0.5 * (
        4 * Dw * c1 * c2 - 2 * Dw * c2 + 6 * bg.an * c1 * c14 - 2 * bg.an * c1 * c2 - 2 * bg.an * c1
        - bg.an * c14 + bg.an * c2 + 4 * bg.bl * c1 * c2 - 2 * bg.bl * c1 - 2 * bg.bl * c2
    ) / (c2 * (2 * c1 - 1.0))

    z = bvp_mod.ea_asymptotic_coeffs(bg.Mmetric, c1, c2, c14)
    z["b2_0"] += -0.5 * bg.omega**2
    v0 = np.array([
        1.0 + z["wt1_0"] / rm + z["wt2_0"] / rm**2,
        -z["wt1_0"] / rm - 2 * z["wt2_0"] / rm**2,
        -1.0 + z["b2_0"] / rm**2,
        -2 * z["b2_0"] / rm**2,
    ])
    vb = np.array([
        z["wt1_b"] / rm + z["wt2_b"] / rm**2,
        -z["wt1_b"] / rm - 2 * z["wt2_b"] / rm**2,
        1.0 / rm + z["b2_b"] / rm**2,
        -1.0 / rm - 2 * z["b2_b"] / rm**2,
    ])
    v3 = np.array([2.0, -6.0, 1.0, -3.0])

    nn = cw * cw + cb * cb
    w2 = c0 * cw / nn
    b2 = c0 * cb / nn
    ic1 = np.array([1.0 + w2 * r0 * r0, 2 * w2 * r0 * r0, -1.0 + b2 * r0 * r0, 2 * b2 * r0 * r0])
    ic2 = np.array([-cb * r0 * r0, -2 * cb * r0 * r0, cw * r0 * r0, 2 * cw * r0 * r0]) / math.sqrt(nn)

    B0 = np.array([[1.0, -0.5, 1.0, -0.5], [-c0, cw / (2 * r0 * r0) + c0 / 2.0, 0.0, cb / (2 * r0 * r0)]])
    B0[1] /= np.linalg.norm([cw, cb])
    Ns = null_space(np.column_stack([vb, v3]).T).T

    def make_seg_fun(seg_pos: int):
        def fun_seg(t, Y):
            rr = np.exp(t)
            n, npp, eL, lp, phi, rho, P, psi, eN, cs2 = bg.fields_in_seg(rr, seg_pos)
            co = bvp_mod.stable_log_coeffs(c1, c2, c14, rr * n, rr * rr * npp, rr * lp, eL - 1.0)
            pot = 8.0 * bvp_mod.PI * cp.G * rr * rr * eL**2 * (rho + P) * np.expm1(2.0 * cp.a * phi)
            (A, D, B, C, E, H, J, K) = co
            pw = -pot / c2
            pb = -pot * (1.0 - 2.0 * c1) / c1
            w, p, b, q = Y
            tot = w + b
            return np.array([p, A * tot + D * b + (1 + B) * p + C * q + pw * w, q, E * tot + H * w + J * p + (1 + K) * q + pb * b])
        return fun_seg

    def fun_ext(t, Y):
        rr = np.exp(t)
        n, npp, eL, lp, phi, rho, P, psi, eN, cs2 = bg.fields_ext(rr)
        co = bvp_mod.stable_log_coeffs(c1, c2, c14, rr * n, rr * rr * npp, rr * lp, eL - 1.0)
        pot = 8.0 * bvp_mod.PI * cp.G * rr * rr * eL**2 * (rho + P) * np.expm1(2.0 * cp.a * phi)
        (A, D, B, C, E, H, J, K) = co
        pw = -pot / c2
        pb = -pot * (1.0 - 2.0 * c1) / c1
        w, p, b, q = Y
        tot = w + b
        return np.array([p, A * tot + D * b + (1 + B) * p + C * q + pw * w, q, E * tot + H * w + J * p + (1 + K) * q + pb * b])

    return {
        "r0": r0, "R": R, "rm": rm, "c1": c1, "c2": c2, "c14": c14,
        "v0": v0, "vb": vb, "v3": v3, "ic1": ic1, "ic2": ic2,
        "B0": B0, "Ns": Ns,
        "make_seg_fun": make_seg_fun, "fun_ext": fun_ext,
    }


def validate_partition_guards(
    canonical_knot_t: List[float],
    provided_knot_t: Optional[List[float]],
    sensitivity_case: Optional[str] = None,
) -> List[float]:
    """Enforce PARTITION_STRUCTURE_GUARD and PARTITION_TRUE_KNOT_GUARD per section 3.5."""
    if provided_knot_t is None or len(provided_knot_t) != len(canonical_knot_t):
        raise GuardRejection(
            "PARTITION_STRUCTURE_GUARD",
            "STRUCTURAL_PARTITION_REJECTION",
            f"Expected {len(canonical_knot_t)} interior EOS knots; got {0 if provided_knot_t is None else len(provided_knot_t)}.",
        )
    prov = sorted(float(x) for x in provided_knot_t)
    canon = sorted(float(x) for x in canonical_knot_t)
    max_diff = max(abs(a - b) for a, b in zip(prov, canon))
    if sensitivity_case == "KNOT_SENSITIVITY_PROBE_PM_1E-12":
        if max_diff > 1.0001e-12:
            raise GuardRejection(
                "PARTITION_TRUE_KNOT_GUARD",
                "PARTITION_KNOT_MISMATCH",
                f"Sensitivity probe KNOT_SENSITIVITY_PROBE_PM_1E-12 exceeded +/-1e-12: max_diff={max_diff:.3e}.",
            )
        return prov
    if max_diff > 1e-14:
        raise GuardRejection(
            "PARTITION_TRUE_KNOT_GUARD",
            "PARTITION_KNOT_MISMATCH",
            f"Partition knots differ from canonical EOS knots by max_diff={max_diff:.3e} (> 1e-14).",
        )
    return prov


def build_point_set(r0: float, R: float, rm: float, knot_t: List[float]) -> Dict[str, Any]:
    """Construct section 3.1 point set: 6x999=5994 interior, 993 exterior, 10 knot limits."""
    t_edges = [math.log(r0)] + sorted(knot_t) + [math.log(R)]
    seg_points = []
    for s_idx, (a_s, b_s) in enumerate(zip(t_edges[:-1], t_edges[1:])):
        j = np.arange(1, 1000, dtype=float)
        pts = a_s + (j / 1000.0) * (b_s - a_s)
        seg_points.append({"seg": s_idx + 1, "a": float(a_s), "b": float(b_s), "t": pts})
    te_full = np.linspace(math.log(R), math.log(rm), 1001)
    te_mid = te_full[4:-4]
    return {
        "t_edges": t_edges,
        "segments": seg_points,
        "n_interior": int(sum(sp["t"].size for sp in seg_points)),
        "ext_a": float(math.log(R)),
        "ext_b": float(math.log(rm)),
        "ext_t": te_mid,
        "n_exterior": int(te_mid.size),
        "knot_t": sorted(knot_t),
        "n_knot_limits": 2 * len(knot_t),
    }


def plan_fd4_stencils(t_pts: np.ndarray, a_s: float, b_s: float, h_t: float, seg_label: str) -> Dict[str, Any]:
    """
    Section 3.2 deterministic stencil selection:
      1. central 5-pt if all nodes strictly in (a_s, b_s)
      2. forward 5-pt if it fits strictly in (a_s, b_s)
      3. backward 5-pt if it fits strictly in (a_s, b_s)
      4. else STENCIL_COVERAGE_GUARD / STENCIL_COVERAGE_REJECTION.
    """
    # Exact strict containment check
    kind = []
    nodes_list = []
    counts = {"central": 0, "forward": 0, "backward": 0}
    for i, t in enumerate(t_pts):
        t = float(t)
        if (t - 2.0 * h_t > a_s) and (t + 2.0 * h_t < b_s):
            kind.append("central")
            counts["central"] += 1
            nodes_list.append((t - 2.0 * h_t, t - h_t, t, t + h_t, t + 2.0 * h_t))
        elif (t > a_s) and (t + 4.0 * h_t < b_s):
            kind.append("forward")
            counts["forward"] += 1
            nodes_list.append((t, t + h_t, t + 2.0 * h_t, t + 3.0 * h_t, t + 4.0 * h_t))
        elif (t - 4.0 * h_t > a_s) and (t < b_s):
            kind.append("backward")
            counts["backward"] += 1
            nodes_list.append((t - 4.0 * h_t, t - 3.0 * h_t, t - 2.0 * h_t, t - h_t, t))
        else:
            raise GuardRejection(
                "STENCIL_COVERAGE_GUARD",
                "STENCIL_COVERAGE_REJECTION",
                f"Point {i} (t={t:.12f}) in {seg_label} ({a_s:.12f}, {b_s:.12f}), width={b_s - a_s:.6e}, cannot fit 5-pt FD4 at h_t={h_t:.1e}.",
            )
    all_nodes = np.unique(np.asarray(nodes_list, dtype=float).ravel())
    return {
        "kind": kind,
        "nodes_per_pt": nodes_list,
        "unique_nodes": all_nodes,
        "counts": counts,
    }


def apply_fd4_from_samples(
    t_pts: np.ndarray,
    stencil_plan: Dict[str, Any],
    node_to_y: Dict[float, np.ndarray],
    h_t: float,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute Y(t) and standard 4th-order 5-pt FD4 dY/dt from endpoint-sampled values."""
    n_pts = t_pts.size
    Y0 = np.empty((4, n_pts), dtype=float)
    dY = np.empty((4, n_pts), dtype=float)
    inv_12h = 1.0 / (12.0 * h_t)
    for i, (knd, nds) in enumerate(zip(stencil_plan["kind"], stencil_plan["nodes_per_pt"])):
        ys = [node_to_y[float(u)] for u in nds]
        if knd == "central":
            # nds = (t-2h, t-h, t, t+h, t+2h)
            Y0[:, i] = ys[2]
            dY[:, i] = (-ys[4] + 8.0 * ys[3] - 8.0 * ys[1] + ys[0]) * inv_12h
        elif knd == "forward":
            # nds = (t, t+h, t+2h, t+3h, t+4h)
            Y0[:, i] = ys[0]
            dY[:, i] = (-25.0 * ys[0] + 48.0 * ys[1] - 36.0 * ys[2] + 16.0 * ys[3] - 3.0 * ys[4]) * inv_12h
        else:
            # backward: nds = (t-4h, t-3h, t-2h, t-h, t)
            Y0[:, i] = ys[4]
            dY[:, i] = (25.0 * ys[4] - 48.0 * ys[3] + 36.0 * ys[2] - 16.0 * ys[1] + 3.0 * ys[0]) * inv_12h
    return Y0, dY


def solve_dense_piecewise_boost(
    sys_d: Dict[str, Any],
    knot_t: List[float],
    tol: float,
    max_step: float,
) -> Dict[str, Any]:
    """Solve piecewise DOP853 boost BVP with dense output on 6 interior segments + exterior."""
    t_info = tol_mapping_info(tol)
    t_edges = [math.log(sys_d["r0"])] + sorted(knot_t) + [math.log(sys_d["R"])]

    def integ_int(y_init: np.ndarray):
        segs_sol = []
        yc = y_init.copy()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            for seg_pos, (ta, tb) in enumerate(zip(t_edges[:-1], t_edges[1:])):
                f_seg = sys_d["make_seg_fun"](seg_pos)
                rhs = lambda t, y, fs=f_seg: fs(np.array([t]), y[:, None])[:, 0]
                s = solve_ivp(
                    rhs, (ta, tb), yc, method="DOP853",
                    rtol=t_info["requested_rtol"], atol=t_info["requested_atol"],
                    max_step=max_step, dense_output=True,
                )
                if not s.success:
                    raise RuntimeError(f"Dense interior shooting failed seg {seg_pos}: {s.message}")
                segs_sol.append((ta, tb, s, f_seg))
                yc = s.y[:, -1].copy()
        return yc, segs_sol

    y1_R, s1_segs = integ_int(sys_d["ic1"])
    y2_R, s2_segs = integ_int(sys_d["ic2"])

    f_ext = sys_d["fun_ext"]
    rhs_ext = lambda t, y: f_ext(np.array([t]), y[:, None])[:, 0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        se0 = solve_ivp(rhs_ext, (math.log(sys_d["rm"]), math.log(sys_d["R"])), sys_d["v0"], method="DOP853",
                        rtol=t_info["requested_rtol"], atol=t_info["requested_atol"], max_step=max_step, dense_output=True)
        seb = solve_ivp(rhs_ext, (math.log(sys_d["rm"]), math.log(sys_d["R"])), sys_d["vb"], method="DOP853",
                        rtol=t_info["requested_rtol"], atol=t_info["requested_atol"], max_step=max_step, dense_output=True)
        se3 = solve_ivp(rhs_ext, (math.log(sys_d["rm"]), math.log(sys_d["R"])), sys_d["v3"], method="DOP853",
                        rtol=t_info["requested_rtol"], atol=t_info["requested_atol"], max_step=max_step, dense_output=True)
    for s_obj in (se0, seb, se3):
        if not s_obj.success:
            raise RuntimeError(f"Dense exterior shooting failed: {s_obj.message}")

    MM = np.column_stack([y1_R, y2_R, -seb.y[:, -1], -se3.y[:, -1]])
    norms = np.linalg.norm(MM, axis=0)
    MM_norm = MM / norms
    cs = np.linalg.solve(MM_norm, se0.y[:, -1]) / norms
    match_res = float(np.max(np.abs(MM @ cs - se0.y[:, -1])))

    # Boundary residuals at origin and asymptotic outer radius
    Y_origin = cs[0] * sys_d["ic1"] + cs[1] * sys_d["ic2"]
    origin_bc_res = float(np.max(np.abs(sys_d["B0"] @ Y_origin)))
    Y_rm = sys_d["v0"] + cs[2] * sys_d["vb"] + cs[3] * sys_d["v3"]
    asym_bc_res = float(np.max(np.abs(sys_d["Ns"] @ (Y_rm - sys_d["v0"]))))

    return {
        "tol_info": t_info,
        "max_step": float(max_step),
        "s1_segs": s1_segs,
        "s2_segs": s2_segs,
        "se0": se0, "seb": seb, "se3": se3,
        "MM": MM, "MM_norm": MM_norm, "norms": norms,
        "cs": cs, "b1": float(cs[2]),
        "surface_match_res": match_res,
        "origin_bc_res": origin_bc_res,
        "asym_bc_res": asym_bc_res,
    }


def evaluate_p02_and_p04(
    dense_res: Dict[str, Any],
    pt_set: Dict[str, Any],
    sys_d: Dict[str, Any],
    corrupt_q_first_pt: float = 0.0,
) -> Dict[str, Any]:
    """Evaluate P02 signed residual vectors & L_inf norms on all 3 channels + P04 continuity."""
    cs = dense_res["cs"]
    s1_segs = dense_res["s1_segs"]
    s2_segs = dense_res["s2_segs"]

    seg_res_vecs = []
    seg_max_list = []
    for sp_d, seg1, seg2 in zip(pt_set["segments"], s1_segs, s2_segs):
        t_pts = sp_d["t"]
        _, _, s1, f_seg = seg1
        _, _, s2, _ = seg2
        Y1, dY1 = eval_ode_sol_and_deriv(s1.sol, t_pts)
        Y2, dY2 = eval_ode_sol_and_deriv(s2.sol, t_pts)
        Y = cs[0] * Y1 + cs[1] * Y2
        dY = cs[0] * dY1 + cs[1] * dY2
        R_vec = dY - f_seg(t_pts, Y)
        if sp_d["seg"] == 1 and corrupt_q_first_pt != 0.0:
            # P08-d: add +5e-8 to raw residual of q_t (index 3) at first evaluation point of first interior segment
            R_vec[3, 0] += corrupt_q_first_pt
        seg_res_vecs.append(R_vec)
        seg_max_list.append({
            "seg": sp_d["seg"],
            "n_pts": int(t_pts.size),
            "max_abs": float(np.max(np.abs(R_vec))),
        })

    # 10 explicit one-sided knot limits (left from seg k, right from seg k+1) + knot continuity
    knot_limit_vecs = []
    knot_limit_details = []
    knot_continuity = []
    for k_idx, tk in enumerate(pt_set["knot_t"]):
        tk_arr = np.array([tk], dtype=float)
        # Left limit: segment k_idx (ending at tk)
        _, _, s1L, fL = s1_segs[k_idx]
        _, _, s2L, _ = s2_segs[k_idx]
        Y1L, dY1L = eval_ode_sol_and_deriv(s1L.sol, tk_arr)
        Y2L, dY2L = eval_ode_sol_and_deriv(s2L.sol, tk_arr)
        YL = cs[0] * Y1L + cs[1] * Y2L
        dYL = cs[0] * dY1L + cs[1] * dY2L
        RL = dYL - fL(tk_arr, YL)

        # Right limit: segment k_idx + 1 (starting at tk)
        _, _, s1R, fR = s1_segs[k_idx + 1]
        _, _, s2R, _ = s2_segs[k_idx + 1]
        Y1R, dY1R = eval_ode_sol_and_deriv(s1R.sol, tk_arr)
        Y2R, dY2R = eval_ode_sol_and_deriv(s2R.sol, tk_arr)
        YR = cs[0] * Y1R + cs[1] * Y2R
        dYR = cs[0] * dY1R + cs[1] * dY2R
        RR = dYR - fR(tk_arr, YR)

        knot_limit_vecs.append(RL[:, 0])
        knot_limit_vecs.append(RR[:, 0])
        knot_limit_details.append({
            "knot": k_idx + 1, "t_k": float(tk),
            "left_max_abs": float(np.max(np.abs(RL))),
            "right_max_abs": float(np.max(np.abs(RR))),
        })
        cont_err = float(np.max(np.abs(YL[:, 0] - YR[:, 0])))
        knot_continuity.append({"knot": k_idx + 1, "t_k": float(tk), "state_jump_inf": cont_err})

    # Exterior 993 points
    te = pt_set["ext_t"]
    Y0e, dY0e = eval_ode_sol_and_deriv(dense_res["se0"].sol, te)
    Ybe, dYbe = eval_ode_sol_and_deriv(dense_res["seb"].sol, te)
    Y3e, dY3e = eval_ode_sol_and_deriv(dense_res["se3"].sol, te)
    Ye = Y0e + cs[2] * Ybe + cs[3] * Y3e
    dYe = dY0e + cs[2] * dYbe + cs[3] * dY3e
    R_ext = dYe - sys_d["fun_ext"](te, Ye)

    max_int_smooth = max(x["max_abs"] for x in seg_max_list)
    max_knot_limits = max(max(x["left_max_abs"], x["right_max_abs"]) for x in knot_limit_details)
    max_ext = float(np.max(np.abs(R_ext)))
    D_overall = max(max_int_smooth, max_knot_limits, max_ext)
    max_knot_cont = max(x["state_jump_inf"] for x in knot_continuity)

    # Concatenate all P02 residual vectors in fixed deterministic order (4 x 6997)
    all_R = np.hstack(seg_res_vecs + [np.column_stack(knot_limit_vecs), R_ext])

    return {
        "seg_res_vecs": seg_res_vecs,
        "ext_res_vec": R_ext,
        "all_R": all_R,
        "seg_summary": seg_max_list,
        "knot_limits": knot_limit_details,
        "knot_continuity": knot_continuity,
        "max_int_smooth": float(max_int_smooth),
        "max_knot_limits": float(max_knot_limits),
        "max_ext": float(max_ext),
        "D_overall": float(D_overall),
        "max_knot_continuity": float(max_knot_cont),
        "surface_match_res": float(dense_res["surface_match_res"]),
        "origin_bc_res": float(dense_res["origin_bc_res"]),
        "asym_bc_res": float(dense_res["asym_bc_res"]),
    }


def _endpoint_integrate_interior_worker(args):
    """Worker: separate DOP853 native endpoint integration across 6 interior segments."""
    y_init, seg_nodes_list, t_edges, tol_info, max_step, bench_params, bg_phic, bg_rtol = args
    bvp_mod = load_core()
    eos = bvp_mod.PiecewisePolytropeEOS.from_read2009(bench_params["eos"])
    cp = bvp_mod.Couplings(
        c1=bench_params["c1"], c2=bench_params["c2"], c14=bench_params["c14"],
        alphaY=bench_params["alphaY"], G=bench_params["G0_calibrated"],
    )
    bg = PiecewiseBackground(bvp_mod, eos, bench_params["hc_calibrated"], bg_phic, cp, r0=1e-3, rtol=bg_rtol)
    sys_d = build_boost_data(bvp_mod, bg, rmax_mult=2400.0)

    yc = y_init.copy()
    seg_samples = []
    applied_rtol = None
    applied_atol = None
    total_subintervals = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for seg_pos, ((ta, tb), u_nodes) in enumerate(zip(zip(t_edges[:-1], t_edges[1:]), seg_nodes_list)):
            f_seg = sys_d["make_seg_fun"](seg_pos)
            rhs = lambda t, y, fs=f_seg: fs(np.array([t]), y[:, None])[:, 0]
            samples = {}
            t_curr = float(ta)
            for u in u_nodes:
                u = float(u)
                if u <= t_curr:
                    raise RuntimeError(f"Non-increasing interior node {u} <= {t_curr}")
                solver = DOP853(
                    rhs, t_curr, yc, t_bound=u,
                    rtol=tol_info["requested_rtol"], atol=tol_info["requested_atol"],
                    max_step=max_step,
                )
                if applied_rtol is None:
                    applied_rtol = float(solver.rtol)
                    applied_atol = float(solver.atol)
                while solver.status == "running":
                    solver.step()
                if solver.status != "finished" or solver.t != u:
                    raise RuntimeError(f"DOP853 endpoint failed at u={u}: status={solver.status}, t={solver.t}")
                yc = solver.y.copy()
                t_curr = u
                samples[u] = yc
                total_subintervals += 1
            # Advance from last stencil node to segment end tb
            if tb > t_curr:
                solver = DOP853(
                    rhs, t_curr, yc, t_bound=float(tb),
                    rtol=tol_info["requested_rtol"], atol=tol_info["requested_atol"],
                    max_step=max_step,
                )
                while solver.status == "running":
                    solver.step()
                if solver.status != "finished" or solver.t != float(tb):
                    raise RuntimeError(f"DOP853 segment end failed at tb={tb}")
                yc = solver.y.copy()
                total_subintervals += 1
            seg_samples.append(samples)
    return {
        "y_end": yc,
        "seg_samples": seg_samples,
        "applied_rtol": applied_rtol,
        "applied_atol": applied_atol,
        "total_subintervals": total_subintervals,
    }


def _endpoint_integrate_exterior_worker(args):
    """Worker: separate DOP853 native endpoint integration backwards across exterior."""
    y_init, u_nodes_desc, t_start, t_end, tol_info, max_step, bench_params, bg_phic, bg_rtol = args
    bvp_mod = load_core()
    eos = bvp_mod.PiecewisePolytropeEOS.from_read2009(bench_params["eos"])
    cp = bvp_mod.Couplings(
        c1=bench_params["c1"], c2=bench_params["c2"], c14=bench_params["c14"],
        alphaY=bench_params["alphaY"], G=bench_params["G0_calibrated"],
    )
    bg = PiecewiseBackground(bvp_mod, eos, bench_params["hc_calibrated"], bg_phic, cp, r0=1e-3, rtol=bg_rtol)
    sys_d = build_boost_data(bvp_mod, bg, rmax_mult=2400.0)

    f_ext = sys_d["fun_ext"]
    rhs = lambda t, y: f_ext(np.array([t]), y[:, None])[:, 0]
    yc = y_init.copy()
    t_curr = float(t_start)
    samples = {}
    applied_rtol = None
    applied_atol = None
    total_subintervals = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for u in u_nodes_desc:
            u = float(u)
            if u >= t_curr:
                raise RuntimeError(f"Non-decreasing exterior node {u} >= {t_curr}")
            solver = DOP853(
                rhs, t_curr, yc, t_bound=u,
                rtol=tol_info["requested_rtol"], atol=tol_info["requested_atol"],
                max_step=max_step,
            )
            if applied_rtol is None:
                applied_rtol = float(solver.rtol)
                applied_atol = float(solver.atol)
            while solver.status == "running":
                solver.step()
            if solver.status != "finished" or solver.t != u:
                raise RuntimeError(f"DOP853 ext endpoint failed at u={u}")
            yc = solver.y.copy()
            t_curr = u
            samples[u] = yc
            total_subintervals += 1
        if t_end < t_curr:
            solver = DOP853(
                rhs, t_curr, yc, t_bound=float(t_end),
                rtol=tol_info["requested_rtol"], atol=tol_info["requested_atol"],
                max_step=max_step,
            )
            while solver.status == "running":
                solver.step()
            if solver.status != "finished" or solver.t != float(t_end):
                raise RuntimeError(f"DOP853 ext end failed at t_end={t_end}")
            yc = solver.y.copy()
            total_subintervals += 1
    return {
        "y_end": yc,
        "samples": samples,
        "applied_rtol": applied_rtol,
        "applied_atol": applied_atol,
        "total_subintervals": total_subintervals,
    }


def run_p03_fd4_crosscheck(
    pt_set: Dict[str, Any],
    sys_d: Dict[str, Any],
    p02_res: Dict[str, Any],
    h_t: float,
    tol: float,
    max_step: float,
    bench_params: Dict[str, Any],
    bg_phic: float,
    bg_rtol: float,
    n_workers: int = 5,
) -> Dict[str, Any]:
    """
    Section 3.2 & 3.3:
      - Plan stencils for all 5994 interior + 993 exterior points (raises STENCIL_COVERAGE_GUARD if any point cannot fit).
      - Obtain FD4 Y-values from separate DOP853 endpoint-integration sampling (never calling the tested dense solution).
      - Compute FD4 defects and pointwise agreement max_{t,j} |R_FD4,j(t) - R_dense,j(t)|.
    """
    t0 = time.perf_counter()
    seg_plans = []
    for sp_d in pt_set["segments"]:
        plan = plan_fd4_stencils(sp_d["t"], sp_d["a"], sp_d["b"], h_t, f"interior_segment_{sp_d['seg']}")
        seg_plans.append(plan)
    ext_plan = plan_fd4_stencils(pt_set["ext_t"], pt_set["ext_a"], pt_set["ext_b"], h_t, "exterior")

    t_info = tol_mapping_info(tol)
    seg_nodes_list = [pl["unique_nodes"].tolist() for pl in seg_plans]
    ext_nodes_desc = ext_plan["unique_nodes"][::-1].tolist()
    t_edges = pt_set["t_edges"]

    int_args_1 = (sys_d["ic1"], seg_nodes_list, t_edges, t_info, max_step, bench_params, bg_phic, bg_rtol)
    int_args_2 = (sys_d["ic2"], seg_nodes_list, t_edges, t_info, max_step, bench_params, bg_phic, bg_rtol)
    ext_args_0 = (sys_d["v0"], ext_nodes_desc, pt_set["ext_b"], pt_set["ext_a"], t_info, max_step, bench_params, bg_phic, bg_rtol)
    ext_args_b = (sys_d["vb"], ext_nodes_desc, pt_set["ext_b"], pt_set["ext_a"], t_info, max_step, bench_params, bg_phic, bg_rtol)
    ext_args_3 = (sys_d["v3"], ext_nodes_desc, pt_set["ext_b"], pt_set["ext_a"], t_info, max_step, bench_params, bg_phic, bg_rtol)

    if n_workers > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(n_workers, 5)) as ex:
            f_i1 = ex.submit(_endpoint_integrate_interior_worker, int_args_1)
            f_i2 = ex.submit(_endpoint_integrate_interior_worker, int_args_2)
            f_e0 = ex.submit(_endpoint_integrate_exterior_worker, ext_args_0)
            f_eb = ex.submit(_endpoint_integrate_exterior_worker, ext_args_b)
            f_e3 = ex.submit(_endpoint_integrate_exterior_worker, ext_args_3)
            res_i1, res_i2, res_e0, res_eb, res_e3 = f_i1.result(), f_i2.result(), f_e0.result(), f_eb.result(), f_e3.result()
    else:
        res_i1 = _endpoint_integrate_interior_worker(int_args_1)
        res_i2 = _endpoint_integrate_interior_worker(int_args_2)
        res_e0 = _endpoint_integrate_exterior_worker(ext_args_0)
        res_eb = _endpoint_integrate_exterior_worker(ext_args_b)
        res_e3 = _endpoint_integrate_exterior_worker(ext_args_3)

    # Surface matching strictly from the separate endpoint integration
    MM_sep = np.column_stack([res_i1["y_end"], res_i2["y_end"], -res_eb["y_end"], -res_e3["y_end"]])
    norms_sep = np.linalg.norm(MM_sep, axis=0)
    cs_sep = np.linalg.solve(MM_sep / norms_sep, res_e0["y_end"]) / norms_sep
    match_sep = float(np.max(np.abs(MM_sep @ cs_sep - res_e0["y_end"])))

    seg_fd4_summary = []
    max_fd4_int = 0.0
    max_agree_int = 0.0
    total_counts = {"central": 0, "forward": 0, "backward": 0}
    for s_idx, (sp_d, pl, r_dense) in enumerate(zip(pt_set["segments"], seg_plans, p02_res["seg_res_vecs"])):
        node_to_y = {}
        s1_d = res_i1["seg_samples"][s_idx]
        s2_d = res_i2["seg_samples"][s_idx]
        for u in pl["unique_nodes"]:
            uf = float(u)
            node_to_y[uf] = cs_sep[0] * s1_d[uf] + cs_sep[1] * s2_d[uf]
        Y0, dY = apply_fd4_from_samples(sp_d["t"], pl, node_to_y, h_t)
        f_seg = sys_d["make_seg_fun"](s_idx)
        R_fd4 = dY - f_seg(sp_d["t"], Y0)
        def_s = float(np.max(np.abs(R_fd4)))
        agr_s = float(np.max(np.abs(R_fd4 - r_dense)))
        max_fd4_int = max(max_fd4_int, def_s)
        max_agree_int = max(max_agree_int, agr_s)
        for k in total_counts:
            total_counts[k] += pl["counts"][k]
        seg_fd4_summary.append({
            "seg": sp_d["seg"],
            "n_pts": int(sp_d["t"].size),
            "stencil_counts": pl["counts"],
            "fd4_max_abs": def_s,
            "pointwise_agreement_max_abs": agr_s,
        })

    # Exterior FD4
    ext_node_to_y = {}
    for u in ext_plan["unique_nodes"]:
        uf = float(u)
        ext_node_to_y[uf] = res_e0["samples"][uf] + cs_sep[2] * res_eb["samples"][uf] + cs_sep[3] * res_e3["samples"][uf]
    Y0e, dYe = apply_fd4_from_samples(pt_set["ext_t"], ext_plan, ext_node_to_y, h_t)
    R_fd4_ext = dYe - sys_d["fun_ext"](pt_set["ext_t"], Y0e)
    max_fd4_ext = float(np.max(np.abs(R_fd4_ext)))
    max_agree_ext = float(np.max(np.abs(R_fd4_ext - p02_res["ext_res_vec"])))

    max_fd4_overall = max(max_fd4_int, max_fd4_ext)
    max_agree_overall = max(max_agree_int, max_agree_ext)
    max_dense_on_fd4_pts = max(p02_res["max_int_smooth"], p02_res["max_ext"])

    elapsed = time.perf_counter() - t0
    return {
        "h_t": float(h_t),
        "integrator": "DOP853",
        "tested_dense_solution_called": False,
        "sampling_method": "separate_native_endpoint_integration_no_t_eval_no_dense_output",
        "tol_info": t_info,
        "worker_applied_rtol": float(res_i1["applied_rtol"]),
        "worker_applied_atol": float(res_i1["applied_atol"]),
        "separate_surface_match_res": match_sep,
        "separate_b1": float(cs_sep[2]),
        "n_interior_fd4_pts": int(pt_set["n_interior"]),
        "n_exterior_fd4_pts": int(pt_set["n_exterior"]),
        "n_knot_limits_excluded_from_fd4_set": int(pt_set["n_knot_limits"]),
        "n_points_dropped": 0,
        "interior_stencil_counts": total_counts,
        "exterior_stencil_counts": ext_plan["counts"],
        "interior_segments": seg_fd4_summary,
        "max_fd4_int": float(max_fd4_int),
        "max_fd4_ext": float(max_fd4_ext),
        "max_fd4_overall": float(max_fd4_overall),
        "max_dense_on_fd4_pts": float(max_dense_on_fd4_pts),
        "max_pointwise_agreement_int": float(max_agree_int),
        "max_pointwise_agreement_ext": float(max_agree_ext),
        "max_pointwise_agreement_overall": float(max_agree_overall),
        "elapsed_sec": float(elapsed),
    }


def _sweep_point_worker(args):
    """Worker for one (tau, max_step) point in P05 sweeps."""
    tau, max_step, bench_params, bg_phic, knot_t, bg_rtol = args
    bvp_mod = load_core()
    eos = bvp_mod.PiecewisePolytropeEOS.from_read2009(bench_params["eos"])
    cp = bvp_mod.Couplings(
        c1=bench_params["c1"], c2=bench_params["c2"], c14=bench_params["c14"],
        alphaY=bench_params["alphaY"], G=bench_params["G0_calibrated"],
    )
    bg = PiecewiseBackground(bvp_mod, eos, bench_params["hc_calibrated"], bg_phic, cp, r0=1e-3, rtol=bg_rtol)
    sys_d = build_boost_data(bvp_mod, bg, rmax_mult=2400.0)
    pt_set = build_point_set(sys_d["r0"], sys_d["R"], sys_d["rm"], knot_t)
    dense = solve_dense_piecewise_boost(sys_d, knot_t, tol=tau, max_step=max_step)
    p02 = evaluate_p02_and_p04(dense, pt_set, sys_d)
    return {
        "tau": float(tau),
        "max_step": float(max_step),
        "tol_info": dense["tol_info"],
        "D_overall": p02["D_overall"],
        "max_int_smooth": p02["max_int_smooth"],
        "max_knot_limits": p02["max_knot_limits"],
        "max_ext": p02["max_ext"],
        "b1": dense["b1"],
        "all_R": p02["all_R"],
    }


def run_p05_sweeps(
    bench_params: Dict[str, Any],
    bg_phic: float,
    knot_t: List[float],
    base_all_R: np.ndarray,
    base_D: float,
    base_tol_info: Dict[str, Any],
    base_p02: Dict[str, Any],
    base_b1: float,
    bg_rtol: float,
    n_workers: int = 8,
) -> Dict[str, Any]:
    """Section 3.4 P05 tolerance and step sweeps on the fixed background and fixed point set."""
    t0 = time.perf_counter()
    tol_list = RUNNER_CONFIG["p05_tol_sweep"]
    s_fixed = RUNNER_CONFIG["p05_tol_sweep_fixed_max_step"]
    step_list = RUNNER_CONFIG["p05_step_sweep"]
    tau_fixed = RUNNER_CONFIG["p05_step_sweep_fixed_tol"]

    # Build tasks excluding (tau=1e-12, s=0.005) which is already the base run
    tasks = []
    for tau in tol_list:
        if not (math.isclose(tau, tau_fixed, rel_tol=0.0, abs_tol=1e-30) and math.isclose(s_fixed, 0.005, rel_tol=0.0, abs_tol=1e-30)):
            tasks.append(("tol", tau, s_fixed))
    for s_val in step_list:
        if not math.isclose(s_val, 0.005, rel_tol=0.0, abs_tol=1e-30):
            tasks.append(("step", tau_fixed, s_val))

    worker_args = [(tau, sv, bench_params, bg_phic, knot_t, bg_rtol) for _, tau, sv in tasks]
    results_map: Dict[Tuple[float, float], Dict[str, Any]] = {}
    if n_workers > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(n_workers, len(tasks))) as ex:
            for out in ex.map(_sweep_point_worker, worker_args):
                results_map[(out["tau"], out["max_step"])] = out
    else:
        for wa in worker_args:
            out = _sweep_point_worker(wa)
            results_map[(out["tau"], out["max_step"])] = out

    results_map[(tau_fixed, 0.005)] = {
        "tau": float(tau_fixed),
        "max_step": 0.005,
        "tol_info": base_tol_info,
        "D_overall": float(base_D),
        "max_int_smooth": float(base_p02["max_int_smooth"]),
        "max_knot_limits": float(base_p02["max_knot_limits"]),
        "max_ext": float(base_p02["max_ext"]),
        "b1": float(base_b1),
        "all_R": base_all_R,
    }

    # Evaluate tolerance sweep
    tol_rows = []
    D_seq = []
    for tau in tol_list:
        r = results_map[(tau, s_fixed)]
        D_seq.append(r["D_overall"])
        tol_rows.append({
            "tau": float(tau),
            "max_step": float(s_fixed),
            "requested_rtol": r["tol_info"]["requested_rtol"],
            "applied_rtol": r["tol_info"]["applied_rtol"],
            "requested_atol": r["tol_info"]["requested_atol"],
            "applied_atol": r["tol_info"]["applied_atol"],
            "D_overall": r["D_overall"],
            "max_int_smooth": r["max_int_smooth"],
            "max_knot_limits": r["max_knot_limits"],
            "max_ext": r["max_ext"],
            "is_zero": bool(r["D_overall"] == 0.0),
        })
    monotonic_non_increasing = all(D_seq[i + 1] <= D_seq[i] for i in range(len(D_seq) - 1))
    D_1e8 = results_map[(1e-8, s_fixed)]["D_overall"]
    D_1e11 = results_map[(1e-11, s_fixed)]["D_overall"]
    if D_1e8 == 0.0:
        reduction_ok = False
        ratio_1e8_over_1e11 = None
    else:
        reduction_ok = bool(D_1e11 <= D_1e8 / 100.0)
        ratio_1e8_over_1e11 = float(D_1e8 / D_1e11) if D_1e11 > 0.0 else None

    # Evaluate step sweep against s = 0.005 reference
    ref_R = results_map[(tau_fixed, 0.005)]["all_R"]
    step_rows = []
    for s_val in step_list:
        r = results_map[(tau_fixed, s_val)]
        diff_max = float(np.max(np.abs(r["all_R"] - ref_R)))
        step_rows.append({
            "tau": float(tau_fixed),
            "max_step": float(s_val),
            "requested_rtol": r["tol_info"]["requested_rtol"],
            "applied_rtol": r["tol_info"]["applied_rtol"],
            "requested_atol": r["tol_info"]["requested_atol"],
            "applied_atol": r["tol_info"]["applied_atol"],
            "D_overall": r["D_overall"],
            "pointwise_residual_diff_vs_ref_max_abs": diff_max,
            "within_1e9": bool(diff_max <= 1e-9),
        })
    step_all_ok = all(row["within_1e9"] for row in step_rows)
    step_max_diff = max(row["pointwise_residual_diff_vs_ref_max_abs"] for row in step_rows)

    p05_pass = bool(monotonic_non_increasing and reduction_ok and step_all_ok)
    return {
        "pass": p05_pass,
        "tolerance_sweep": {
            "s_fixed": float(s_fixed),
            "rows": tol_rows,
            "monotonic_non_increasing": bool(monotonic_non_increasing),
            "D_1e8": float(D_1e8),
            "D_1e11": float(D_1e11),
            "D_1e8_over_100": float(D_1e8 / 100.0),
            "ratio_1e8_over_1e11": ratio_1e8_over_1e11,
            "reduction_100x_ok": bool(reduction_ok),
            "zero_over_zero_rejected": bool(D_1e8 == 0.0),
        },
        "step_sweep": {
            "tau_fixed": float(tau_fixed),
            "reference_s": 0.005,
            "rows": step_rows,
            "max_pointwise_diff_vs_ref": float(step_max_diff),
            "all_within_1e9": bool(step_all_ok),
        },
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def run_p06_checks(
    sys_d: Dict[str, Any],
    bg_pw: PiecewiseBackground,
    base_dense: Dict[str, Any],
    base_p02: Dict[str, Any],
    canonical_knot_t: List[float],
    unsplit_ref: Dict[str, float],
) -> Dict[str, Any]:
    """P06: observable stability vs unsplit reference + +/-1e-12 knot sensitivity probe."""
    dR_rel = abs(bg_pw.R - unsplit_ref["R_km"]) / abs(unsplit_ref["R_km"])
    dM_rel = abs(bg_pw.Mmetric - unsplit_ref["M_metric_km"]) / abs(unsplit_ref["M_metric_km"])
    db1_rel = abs(base_dense["b1"] - unsplit_ref["b1"]) / abs(unsplit_ref["b1"])

    dt = RUNNER_CONFIG["p06_knot_perturb_dt"]
    probe_results = {}
    for sign_label, delta in (("plus_1e-12", +dt), ("minus_1e-12", -dt)):
        pert_knots = [tk + delta for tk in canonical_knot_t]
        validated = validate_partition_guards(
            canonical_knot_t, pert_knots, sensitivity_case="KNOT_SENSITIVITY_PROBE_PM_1E-12"
        )
        pt_pert = build_point_set(sys_d["r0"], sys_d["R"], sys_d["rm"], validated)
        dense_pert = solve_dense_piecewise_boost(
            sys_d, validated,
            tol=RUNNER_CONFIG["base_boost_tol"],
            max_step=RUNNER_CONFIG["base_boost_max_step"],
        )
        p02_pert = evaluate_p02_and_p04(dense_pert, pt_pert, sys_d)
        shift_D = abs(p02_pert["D_overall"] - base_p02["D_overall"])
        shift_vec = float(np.max(np.abs(p02_pert["all_R"] - base_p02["all_R"])))
        probe_results[sign_label] = {
            "case_name": "KNOT_SENSITIVITY_PROBE_PM_1E-12",
            "delta_t": float(delta),
            "D_overall": float(p02_pert["D_overall"]),
            "D_shift_abs": float(shift_D),
            "pointwise_residual_shift_max_abs": float(shift_vec),
            "defect_ok": bool(p02_pert["D_overall"] <= 1e-8),
            "shift_ok": bool(shift_D <= 1e-9),
        }

    ok = (
        dR_rel <= 1e-9
        and dM_rel <= 1e-10
        and db1_rel <= 1e-8
        and all(v["defect_ok"] and v["shift_ok"] for v in probe_results.values())
    )
    def _obs_cmp(pw_val: float, uns_val: float) -> Dict[str, float]:
        sdiff = float(pw_val - uns_val)
        adiff = float(abs(sdiff))
        rdiff = float(adiff / abs(uns_val))
        return {
            "piecewise": float(pw_val),
            "unsplit": float(uns_val),
            "signed_diff": sdiff,
            "abs_diff": adiff,
            "rel_diff": rdiff,
        }
    return {
        "pass": bool(ok),
        "dR_rel_vs_unsplit": float(dR_rel),
        "dM_rel_vs_unsplit": float(dM_rel),
        "db1_rel_vs_unsplit": float(db1_rel),
        "piecewise_R_km": float(bg_pw.R),
        "piecewise_M_metric_km": float(bg_pw.Mmetric),
        "piecewise_b1": float(base_dense["b1"]),
        "unsplit_R_km": float(unsplit_ref["R_km"]),
        "unsplit_M_metric_km": float(unsplit_ref["M_metric_km"]),
        "unsplit_b1": float(unsplit_ref["b1"]),
        "observable_comparisons": {
            "R_km": _obs_cmp(bg_pw.R, unsplit_ref["R_km"]),
            "M_metric_km": _obs_cmp(bg_pw.Mmetric, unsplit_ref["M_metric_km"]),
            "b1": _obs_cmp(base_dense["b1"], unsplit_ref["b1"]),
        },
        "knot_sensitivity_probe": probe_results,
    }


def _p07_bg_worker(args):
    bg_rtol, bench_params, common_r_grid = args
    bvp_mod = load_core()
    eos = bvp_mod.PiecewisePolytropeEOS.from_read2009(bench_params["eos"])
    cp = bvp_mod.Couplings(
        c1=bench_params["c1"], c2=bench_params["c2"], c14=bench_params["c14"],
        alphaY=bench_params["alphaY"], G=bench_params["G0_calibrated"],
    )
    tol_info = bg_tol_mapping_info(bg_rtol)
    bg = solve_piecewise_phiinf_zero(bvp_mod, eos, bench_params["hc_calibrated"], cp, r0=1e-3, rtol=bg_rtol)
    state_grid = bg.state_on_grid(common_r_grid)
    sys_d = build_boost_data(bvp_mod, bg, rmax_mult=2400.0)
    knot_t = [math.log(r) for r in bg.knot_radii]
    dense = solve_dense_piecewise_boost(sys_d, knot_t, tol=1e-12, max_step=0.005)
    sigma = bvp_mod.sigma_from_b1(dense["b1"], bg.Mmetric, cp.c1, cp.c2, cp.c14)
    return {
        "bg_rtol": float(bg_rtol),
        "bg_tol_info": tol_info,
        "R_km": float(bg.R),
        "M_metric_km": float(bg.Mmetric),
        "b1": float(dense["b1"]),
        "sigma": float(sigma),
        "phic": float(bg.phic),
        "state_grid": state_grid,
    }


def run_p07_global_error_estimate(
    bench_params: Dict[str, Any],
    base_dense: Dict[str, Any],
    base_p02: Dict[str, Any],
    p05_res: Dict[str, Any],
    unsplit_ref: Dict[str, float],
    base_bg_rtol: float,
    base_R_km: float,
    n_workers: int = 8,
) -> Dict[str, Any]:
    """
    P07: Pre-registered diagnostic convergence ladder + linear BVP conditioning.
    Explicitly labelled as a finite heuristic estimate with a stability argument,
    NOT a proven global error bound.
    """
    t0 = time.perf_counter()
    rtols = RUNNER_CONFIG["p07_bg_rtols"]
    # Common interior radial grid inside [r0, R_common_max] for direct state comparison
    r_common_max = float(base_R_km * (1.0 - 1e-6))
    common_r_grid = np.linspace(1e-3, r_common_max, 500)
    args = [(rt, bench_params, common_r_grid) for rt in rtols]
    if n_workers > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(n_workers, len(rtols))) as ex:
            raw_rows = list(ex.map(_p07_bg_worker, args))
    else:
        raw_rows = [_p07_bg_worker(a) for a in args]

    def _obs_cmp(pw_val: float, uns_val: float) -> Dict[str, float]:
        sdiff = float(pw_val - uns_val)
        adiff = float(abs(sdiff))
        rdiff = float(adiff / abs(uns_val))
        return {
            "piecewise": float(pw_val),
            "unsplit": float(uns_val),
            "signed_diff": sdiff,
            "abs_diff": adiff,
            "rel_diff": rdiff,
        }

    bg_rows = []
    states = []
    for r in raw_rows:
        states.append(r["state_grid"])
        r_cmp = _obs_cmp(r["R_km"], unsplit_ref["R_km"])
        m_cmp = _obs_cmp(r["M_metric_km"], unsplit_ref["M_metric_km"])
        b1_cmp = _obs_cmp(r["b1"], unsplit_ref["b1"])
        bg_rows.append({
            "bg_rtol": r["bg_rtol"],
            "bg_tol_info": r["bg_tol_info"],
            "R_km": r["R_km"],
            "M_metric_km": r["M_metric_km"],
            "b1": r["b1"],
            "sigma": r["sigma"],
            "phic": r["phic"],
            "p06_vs_unsplit": {
                "R_km": r_cmp,
                "M_metric_km": m_cmp,
                "b1": b1_cmp,
                "dR_rel_ok": bool(r_cmp["rel_diff"] <= 1e-9),
                "dM_rel_ok": bool(m_cmp["rel_diff"] <= 1e-10),
                "db1_rel_ok": bool(b1_cmp["rel_diff"] <= 1e-8),
                "all_observable_thresholds_ok": bool(
                    r_cmp["rel_diff"] <= 1e-9 and m_cmp["rel_diff"] <= 1e-10 and b1_cmp["rel_diff"] <= 1e-8
                ),
            },
        })

    ref = bg_rows[-1]  # finest requested bg_rtol in ladder
    bg_diffs_vs_finest = []
    for r in bg_rows[:-1]:
        bg_diffs_vs_finest.append({
            "bg_rtol": r["bg_rtol"],
            "applied_rtol": r["bg_tol_info"]["applied_rtol"],
            "dR_rel_vs_finest": abs(r["R_km"] - ref["R_km"]) / abs(ref["R_km"]),
            "dM_rel_vs_finest": abs(r["M_metric_km"] - ref["M_metric_km"]) / abs(ref["M_metric_km"]),
            "db1_rel_vs_finest": abs(r["b1"] - ref["b1"]) / abs(ref["b1"]),
            "dsigma_rel_vs_finest": abs(r["sigma"] - ref["sigma"]) / abs(ref["sigma"]),
        })

    # Successive-level state and observable differences (Point B)
    comp_names = ["nu", "n", "h", "phi", "psi", "mb"]
    successive_diffs = []
    for idx in range(len(bg_rows) - 1):
        ra = bg_rows[idx]
        rb = bg_rows[idx + 1]
        st_diff = np.abs(states[idx + 1] - states[idx])
        st_scale = np.maximum(np.maximum(np.abs(states[idx + 1]), np.abs(states[idx])), 1e-30)
        per_comp_abs = {comp_names[c]: float(np.max(st_diff[c])) for c in range(6)}
        per_comp_rel = {comp_names[c]: float(np.max(st_diff[c] / st_scale[c])) for c in range(6)}
        successive_diffs.append({
            "from_bg_rtol": ra["bg_rtol"],
            "to_bg_rtol": rb["bg_rtol"],
            "from_applied_rtol": ra["bg_tol_info"]["applied_rtol"],
            "to_applied_rtol": rb["bg_tol_info"]["applied_rtol"],
            "max_abs_state_diff_common_grid": float(np.max(st_diff)),
            "max_rel_state_diff_common_grid": float(np.max(st_diff / st_scale)),
            "per_component_max_abs_diff": per_comp_abs,
            "per_component_max_rel_diff": per_comp_rel,
            "dR_abs": float(abs(rb["R_km"] - ra["R_km"])),
            "dR_rel": float(abs(rb["R_km"] - ra["R_km"]) / abs(rb["R_km"])),
            "dM_abs": float(abs(rb["M_metric_km"] - ra["M_metric_km"])),
            "dM_rel": float(abs(rb["M_metric_km"] - ra["M_metric_km"]) / abs(rb["M_metric_km"])),
            "db1_abs": float(abs(rb["b1"] - ra["b1"])),
            "db1_rel": float(abs(rb["b1"] - ra["b1"]) / abs(rb["b1"])),
            "dsigma_abs": float(abs(rb["sigma"] - ra["sigma"])),
            "dsigma_rel": float(abs(rb["sigma"] - ra["sigma"]) / abs(rb["sigma"])),
            "p06_dM_rel_from": ra["p06_vs_unsplit"]["M_metric_km"]["rel_diff"],
            "p06_dM_rel_to": rb["p06_vs_unsplit"]["M_metric_km"]["rel_diff"],
        })

    state_abs_seq = [d["max_abs_state_diff_common_grid"] for d in successive_diffs]
    dM_rel_seq = [d["dM_rel"] for d in successive_diffs]
    monotonicity = {
        "state_max_abs_diff_strictly_decreasing": bool(all(state_abs_seq[i + 1] < state_abs_seq[i] for i in range(len(state_abs_seq) - 1))),
        "state_max_abs_diff_non_increasing": bool(all(state_abs_seq[i + 1] <= state_abs_seq[i] for i in range(len(state_abs_seq) - 1))),
        "dM_rel_diff_strictly_decreasing": bool(all(dM_rel_seq[i + 1] < dM_rel_seq[i] for i in range(len(dM_rel_seq) - 1))),
        "dM_rel_diff_non_increasing": bool(all(dM_rel_seq[i + 1] <= dM_rel_seq[i] for i in range(len(dM_rel_seq) - 1))),
        "caveat": "A smaller solver rtol alone does not guarantee a smaller global error; actual successive state and observable differences are reported above.",
    }

    # Linear BVP conditioning & stability metrics from base shooting matrix MM
    MM = base_dense["MM"]
    MM_norm = base_dense["MM_norm"]
    cond2_MM_norm = float(np.linalg.cond(MM_norm, p=2))
    condinf_MM_norm = float(np.linalg.cond(MM_norm, p=np.inf))
    cond2_MM_raw = float(np.linalg.cond(MM, p=2))
    inv_MM_norm_inf = float(np.linalg.norm(np.linalg.inv(MM_norm), ord=np.inf))

    max_basis_norm_int = max(
        float(np.max(np.abs(s.y)))
        for seg_list in (base_dense["s1_segs"], base_dense["s2_segs"])
        for (_, _, s, _) in seg_list
    )
    max_basis_norm_ext = max(
        float(np.max(np.abs(s.y)))
        for s in (base_dense["se0"], base_dense["seb"], base_dense["se3"])
    )
    t_span = float(math.log(2400.0 * base_R_km) - math.log(1e-3))
    K_stab_estimate = float(t_span * condinf_MM_norm * max(1.0, max_basis_norm_int / max(float(np.min(base_dense["norms"])), 1e-30)))
    est_state_err_from_defect = float(K_stab_estimate * base_p02["D_overall"])
    est_b1_err_from_matching = float(inv_MM_norm_inf * base_p02["surface_match_res"] / max(float(base_dense["norms"][2]), 1e-30))

    finite_ok = all(
        math.isfinite(x) for x in (
            cond2_MM_norm, condinf_MM_norm, cond2_MM_raw,
            K_stab_estimate, est_state_err_from_defect, est_b1_err_from_matching,
        )
    )
    return {
        "pass": bool(finite_ok),
        "epistemological_label": "ESTIMATE_WITH_STABILITY_ARGUMENT_NOT_EXACT_PROOF",
        "historical_pass_flag_caveat": "pass=true checks finiteness of heuristic diagnostics only; it is NOT a proven global error bound.",
        "common_grid_info": {
            "n_points": int(common_r_grid.size),
            "r_min_km": float(common_r_grid[0]),
            "r_max_km": float(common_r_grid[-1]),
            "state_components": comp_names,
        },
        "background_refinement_table": bg_rows,
        "background_refinement_diffs_vs_finest": bg_diffs_vs_finest,
        "successive_level_diffs": successive_diffs,
        "convergence_monotonicity_summary": monotonicity,
        "linear_bvp_conditioning": {
            "cond2_MM_normalized": cond2_MM_norm,
            "condinf_MM_normalized": condinf_MM_norm,
            "cond2_MM_unnormalized": cond2_MM_raw,
            "inv_MM_normalized_inf_norm": inv_MM_norm_inf,
            "column_norms_MM": [float(x) for x in base_dense["norms"]],
            "max_basis_norm_int": max_basis_norm_int,
            "max_basis_norm_ext": max_basis_norm_ext,
            "domain_t_span": t_span,
            "stability_factor_K_stab_estimate": K_stab_estimate,
            "estimated_global_state_error_from_defect": est_state_err_from_defect,
            "estimated_b1_error_from_surface_matching": est_b1_err_from_matching,
        },
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def run_p08_negative_controls(
    prereq_map: Dict[str, bool],
    canonical_knot_t: List[float],
    pt_set: Dict[str, Any],
    sys_d: Dict[str, Any],
    base_dense: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Section 3.5 P08 targeted negative controls.
    Evaluated as discrimination evidence ONLY if base run passed P02-P06;
    otherwise marked 'not evaluable'. Being evaluable is NOT a PASS.
    An arbitrary Exception or ValueError is NOT a control success.
    """
    failed_prereqs = [k for k in ("P02", "P03", "P04", "P05", "P06") if not prereq_map.get(k, False)]
    if failed_prereqs:
        return {
            "evaluable": False,
            "evaluable_is_not_pass": True,
            "prerequisites": prereq_map,
            "failed_prerequisites": failed_prereqs,
            "status": "NOT_EVALUABLE_BASE_P02_P06_FAILED",
            "pass": False,
            "controls": [],
        }

    controls_out = []

    def check_guard(cid: str, desc: str, exp_guard: str, exp_cat: str, fn: Callable[[], None]):
        try:
            fn()
            controls_out.append({
                "id": cid, "description": desc,
                "expected_guard": exp_guard, "expected_category": exp_cat,
                "actual_guard": None, "actual_category": None,
                "triggered_expected_guard": False,
                "detail": "Control did NOT trigger any guard rejection.",
            })
        except GuardRejection as gr:
            matched = (gr.guard_id == exp_guard and gr.error_category == exp_cat)
            controls_out.append({
                "id": cid, "description": desc,
                "expected_guard": exp_guard, "expected_category": exp_cat,
                "actual_guard": gr.guard_id, "actual_category": gr.error_category,
                "triggered_expected_guard": bool(matched),
                "detail": gr.message,
            })
        except Exception as exc:
            controls_out.append({
                "id": cid, "description": desc,
                "expected_guard": exp_guard, "expected_category": exp_cat,
                "actual_guard": f"UNEXPECTED_{type(exc).__name__}",
                "actual_category": "ARBITRARY_EXCEPTION_NOT_SUCCESS",
                "triggered_expected_guard": False,
                "detail": str(exc),
            })

    # P08-a: EOS-knot integration partition omitted
    def ctrl_a():
        validate_partition_guards(canonical_knot_t, [])

    check_guard(
        "P08-a", "EOS-knot integration partition omitted",
        "PARTITION_STRUCTURE_GUARD", "STRUCTURAL_PARTITION_REJECTION", ctrl_a,
    )

    # P08-b: FD4 step h_t = 1e-3
    def ctrl_b():
        for sp_d in pt_set["segments"]:
            plan_fd4_stencils(sp_d["t"], sp_d["a"], sp_d["b"], 1e-3, f"interior_segment_{sp_d['seg']}")

    check_guard(
        "P08-b", "FD4 step h_t = 1e-3",
        "STENCIL_COVERAGE_GUARD", "STENCIL_COVERAGE_REJECTION", ctrl_b,
    )

    # P08-c: second interior knot shifted by +1e-3 in t
    def ctrl_c():
        bad_knots = list(canonical_knot_t)
        bad_knots[1] = bad_knots[1] + 1e-3
        validate_partition_guards(canonical_knot_t, bad_knots)

    check_guard(
        "P08-c", "Second interior knot shifted by +1e-3 in t",
        "PARTITION_TRUE_KNOT_GUARD", "PARTITION_KNOT_MISMATCH", ctrl_c,
    )

    # P08-d: +5e-8 added to raw residual of q_t at first evaluation point of first interior segment
    def ctrl_d():
        p02_corrupt = evaluate_p02_and_p04(base_dense, pt_set, sys_d, corrupt_q_first_pt=5e-8)
        if p02_corrupt["max_int_smooth"] > 1e-8 or p02_corrupt["D_overall"] > 1e-8:
            raise GuardRejection(
                "P02_RESIDUAL_THRESHOLD_GUARD",
                "P02_THRESHOLD_REJECTION",
                f"Corrupted raw residual triggered P02 threshold: max_int_smooth={p02_corrupt['max_int_smooth']:.6e} > 1e-8.",
            )

    check_guard(
        "P08-d", "+5e-8 added to raw q_t residual at first evaluation point of first interior segment",
        "P02_RESIDUAL_THRESHOLD_GUARD", "P02_THRESHOLD_REJECTION", ctrl_d,
    )

    all_ok = all(c["triggered_expected_guard"] for c in controls_out)
    return {
        "evaluable": True,
        "evaluable_is_not_pass": True,
        "prerequisites": prereq_map,
        "failed_prerequisites": [],
        "status": "EVALUATED_AFTER_POSITIVE_P02_P06",
        "pass": bool(all_ok),
        "controls": controls_out,
        "caveat": "Three structural/suitability controls plus one numerical control are not four independent numerical failure proofs.",
    }


def compute_unsplit_reference(bvp_mod: Any, eos: Any, cp: Any, hc: float) -> Dict[str, Any]:
    """Reproduce original unsplit M5-d shooting (tol=1e-11, FD4 h_t=1e-3) for P01 & P06."""
    bg_u = bvp_mod.solve_phiinf_zero(eos, hc, cp, rtol=3e-12)
    rm = 2400.0 * bg_u.R
    bg_u.ensure_ext(rm)

    ec, pc, _, _ = bg_u.eos.values(bg_u.hc)
    rhoc = math.exp(-cp.a * bg_u.phic) * float(ec)
    Pc = math.exp(-cp.a * bg_u.phic) * float(pc)
    Dw = -8.0 * bvp_mod.PI * cp.G * (rhoc + Pc) * math.expm1(2.0 * cp.a * bg_u.phic) / cp.c2
    c1, c2, c14 = cp.c1, cp.c2, cp.c14
    cw = 2.0 * (4 * c1 * c2 + c1 - 2 * c2) / (c2 * (2 * c1 - 1.0))
    cb = 2.0 * (2 * c1 * c2 + 3 * c1 - c2) / (c2 * (2 * c1 - 1.0))
    c0 = 0.5 * (
        4 * Dw * c1 * c2 - 2 * Dw * c2 + 6 * bg_u.an * c1 * c14 - 2 * bg_u.an * c1 * c2 - 2 * bg_u.an * c1
        - bg_u.an * c14 + bg_u.an * c2 + 4 * bg_u.bl * c1 * c2 - 2 * bg_u.bl * c1 - 2 * bg_u.bl * c2
    ) / (c2 * (2 * c1 - 1.0))
    z = bvp_mod.ea_asymptotic_coeffs(bg_u.Mmetric, c1, c2, c14)
    z["b2_0"] += -0.5 * bg_u.omega**2
    v0 = np.array([1.0 + z["wt1_0"] / rm + z["wt2_0"] / rm**2, -z["wt1_0"] / rm - 2 * z["wt2_0"] / rm**2,
                   -1.0 + z["b2_0"] / rm**2, -2 * z["b2_0"] / rm**2])
    vb = np.array([z["wt1_b"] / rm + z["wt2_b"] / rm**2, -z["wt1_b"] / rm - 2 * z["wt2_b"] / rm**2,
                   1.0 / rm + z["b2_b"] / rm**2, -1.0 / rm - 2 * z["b2_b"] / rm**2])
    v3 = np.array([2.0, -6.0, 1.0, -3.0])
    nn = cw * cw + cb * cb
    w2 = c0 * cw / nn
    b2 = c0 * cb / nn
    r0 = bg_u.r0
    ic1 = np.array([1.0 + w2 * r0 * r0, 2 * w2 * r0 * r0, -1.0 + b2 * r0 * r0, 2 * b2 * r0 * r0])
    ic2 = np.array([-cb * r0 * r0, -2 * cb * r0 * r0, cw * r0 * r0, 2 * cw * r0 * r0]) / math.sqrt(nn)

    def fun(t, Y):
        rr = np.exp(t)
        n, npp, eL, lp, phi, rho, P, psi, eN, cs2 = bg_u.fields(rr)
        co = bvp_mod.stable_log_coeffs(c1, c2, c14, rr * n, rr * rr * npp, rr * lp, eL - 1.0)
        pot = 8.0 * bvp_mod.PI * cp.G * rr * rr * eL**2 * (rho + P) * np.expm1(2.0 * cp.a * phi)
        (A, D, B, C, E, H, J, K) = co
        pw = -pot / c2
        pb = -pot * (1.0 - 2.0 * c1) / c1
        w, p, b, q = Y
        tot = w + b
        return np.array([p, A * tot + D * b + (1 + B) * p + C * q + pw * w, q, E * tot + H * w + J * p + (1 + K) * q + pb * b])

    rhs = lambda t, y: fun(np.array([t]), y[:, None])[:, 0]
    tol = 1e-11
    si1 = solve_ivp(rhs, (math.log(r0), math.log(bg_u.R)), ic1, method="DOP853", rtol=tol * 0.02, atol=tol * 1e-5, dense_output=True)
    si2 = solve_ivp(rhs, (math.log(r0), math.log(bg_u.R)), ic2, method="DOP853", rtol=tol * 0.02, atol=tol * 1e-5, dense_output=True)
    se0 = solve_ivp(rhs, (math.log(rm), math.log(bg_u.R)), v0, method="DOP853", rtol=tol * 0.02, atol=tol * 1e-5, dense_output=True)
    seb = solve_ivp(rhs, (math.log(rm), math.log(bg_u.R)), vb, method="DOP853", rtol=tol * 0.02, atol=tol * 1e-5, dense_output=True)
    se3 = solve_ivp(rhs, (math.log(rm), math.log(bg_u.R)), v3, method="DOP853", rtol=tol * 0.02, atol=tol * 1e-5, dense_output=True)
    MM = np.column_stack([si1.y[:, -1], si2.y[:, -1], -seb.y[:, -1], -se3.y[:, -1]])
    norms = np.linalg.norm(MM, axis=0)
    cs = np.linalg.solve(MM / norms, se0.y[:, -1]) / norms
    ti = np.linspace(math.log(r0), math.log(bg_u.R), 1001)
    te = np.linspace(math.log(bg_u.R), math.log(rm), 1001)
    ht = 1e-3
    ti_m = ti[4:-4]
    Yi = cs[0] * si1.sol(ti_m) + cs[1] * si2.sol(ti_m)
    dYi = (
        -(cs[0] * si1.sol(ti_m + 2 * ht) + cs[1] * si2.sol(ti_m + 2 * ht))
        + 8.0 * (cs[0] * si1.sol(ti_m + ht) + cs[1] * si2.sol(ti_m + ht))
        - 8.0 * (cs[0] * si1.sol(ti_m - ht) + cs[1] * si2.sol(ti_m - ht))
        + (cs[0] * si1.sol(ti_m - 2 * ht) + cs[1] * si2.sol(ti_m - 2 * ht))
    ) / (12.0 * ht)
    def_i = float(np.max(np.abs(dYi - fun(ti_m, Yi))))
    te_m = te[4:-4]
    Ye = se0.sol(te_m) + cs[2] * seb.sol(te_m) + cs[3] * se3.sol(te_m)
    dYe = (
        -(se0.sol(te_m + 2 * ht) + cs[2] * seb.sol(te_m + 2 * ht) + cs[3] * se3.sol(te_m + 2 * ht))
        + 8.0 * (se0.sol(te_m + ht) + cs[2] * seb.sol(te_m + ht) + cs[3] * se3.sol(te_m + ht))
        - 8.0 * (se0.sol(te_m - ht) + cs[2] * seb.sol(te_m - ht) + cs[3] * se3.sol(te_m - ht))
        + (se0.sol(te_m - 2 * ht) + cs[2] * seb.sol(te_m - 2 * ht) + cs[3] * se3.sol(te_m - 2 * ht))
    ) / (12.0 * ht)
    def_e = float(np.max(np.abs(dYe - fun(te_m, Ye))))
    return {
        "R_km": float(bg_u.R),
        "M_metric_km": float(bg_u.Mmetric),
        "b1": float(cs[2]),
        "original_g03_repro_defect": float(max(def_i, def_e)),
        "original_g03_repro_int": def_i,
        "original_g03_repro_ext": def_e,
    }


def compare_against_reference(current: Dict[str, Any], ref: Dict[str, Any]) -> Dict[str, Any]:
    """Compare floating-point outputs by tolerance (never exact float equality)."""
    tols = RUNNER_CONFIG["comparison_tolerances"]
    checks = []

    def cmp_val(name: str, a: float, b: float, abs_tol: float, rel_tol: float):
        diff = abs(a - b)
        scale = max(abs(a), abs(b), 1e-300)
        ok = bool(diff <= max(abs_tol, rel_tol * scale))
        checks.append({"name": name, "current": a, "reference": b, "abs_diff": diff, "rel_diff": diff / scale, "ok": ok})

    cmp_val("P02.D_overall", current["P02"]["D_overall"], ref["P02"]["D_overall"], tols["defect_abs"], tols["defect_rel"])
    cmp_val("P02.max_int_smooth", current["P02"]["max_int_smooth"], ref["P02"]["max_int_smooth"], tols["defect_abs"], tols["defect_rel"])
    cmp_val("P02.max_knot_limits", current["P02"]["max_knot_limits"], ref["P02"]["max_knot_limits"], tols["defect_abs"], tols["defect_rel"])
    cmp_val("P02.max_ext", current["P02"]["max_ext"], ref["P02"]["max_ext"], tols["defect_abs"], tols["defect_rel"])
    cmp_val("P03.max_fd4_overall", current["P03"]["max_fd4_overall"], ref["P03"]["max_fd4_overall"], tols["defect_abs"], tols["defect_rel"])
    cmp_val("P03.max_pointwise_agreement_overall", current["P03"]["max_pointwise_agreement_overall"], ref["P03"]["max_pointwise_agreement_overall"], tols["defect_abs"], tols["defect_rel"])
    cmp_val("P06.piecewise_R_km", current["P06"]["piecewise_R_km"], ref["P06"]["piecewise_R_km"], tols["observable_abs"], tols["observable_rel"])
    cmp_val("P06.piecewise_M_metric_km", current["P06"]["piecewise_M_metric_km"], ref["P06"]["piecewise_M_metric_km"], tols["observable_abs"], tols["observable_rel"])
    cmp_val("P06.piecewise_b1", current["P06"]["piecewise_b1"], ref["P06"]["piecewise_b1"], tols["observable_abs"], tols["observable_rel"])

    # Also compare gate boolean verdicts
    gate_mismatch = []
    for g in ("P01", "P02", "P03", "P04", "P05", "P06", "P07", "P08"):
        if current["gate_summary"][g] != ref["gate_summary"][g]:
            gate_mismatch.append(g)

    all_ok = all(c["ok"] for c in checks) and len(gate_mismatch) == 0
    return {"ok": bool(all_ok), "checks": checks, "gate_verdict_mismatches": gate_mismatch}


def run_verify_stored(stored_path: Path, skip_manifest: bool) -> int:
    inp = verify_input_hashes()
    if not inp["ok"]:
        print(f"[ERROR] Input hash mismatch: {inp['mismatches']}")
        return 1
    if not skip_manifest:
        ok_m, msg_m = verify_manifest()
        print(f"[{'PASS' if ok_m else 'FAIL'}] manifest: {msg_m}")
        if not ok_m:
            return 1
    if not stored_path.is_file():
        print(f"[ERROR] Missing stored results JSON: {stored_path}")
        return 1
    data = json.loads(stored_path.read_text(encoding="utf-8"))
    # Re-verify every threshold & structural invariant on stored JSON
    checks = []
    checks.append(("P01_original_g03_fail", data["P01"]["recorded_value"] > 1e-8 and data["P01"]["recorded_status"] == "FAIL"))
    checks.append(("P02_thresholds", (
        data["P02"]["max_int_smooth"] <= 1e-8
        and data["P02"]["max_knot_limits"] <= 1e-8
        and data["P02"]["max_ext"] <= 1e-8
        and data["P02"]["n_interior"] == 5994
        and data["P02"]["n_knot_limits"] == 10
        and data["P02"]["n_exterior"] == 993
    )))
    checks.append(("P03_thresholds", (
        data["P03"]["max_fd4_overall"] <= 1e-8
        and data["P03"]["max_dense_on_fd4_pts"] <= 1e-8
        and data["P03"]["max_pointwise_agreement_overall"] <= 5e-10
        and data["P03"]["n_points_dropped"] == 0
        and data["P03"]["tested_dense_solution_called"] is False
    )))
    checks.append(("P04_thresholds", (
        data["P04"]["max_knot_continuity"] <= 1e-14
        and data["P04"]["surface_match_res"] <= 1e-11
    )))
    checks.append(("P05_verdict_consistent", data["P05"]["pass"] == (
        data["P05"]["tolerance_sweep"]["monotonic_non_increasing"]
        and data["P05"]["tolerance_sweep"]["reduction_100x_ok"]
        and data["P05"]["step_sweep"]["all_within_1e9"]
    )))
    checks.append(("P06_verdict_consistent", data["P06"]["pass"] == (
        data["P06"]["dR_rel_vs_unsplit"] <= 1e-9
        and data["P06"]["dM_rel_vs_unsplit"] <= 1e-10
        and data["P06"]["db1_rel_vs_unsplit"] <= 1e-8
        and all(v["defect_ok"] and v["shift_ok"] for v in data["P06"]["knot_sensitivity_probe"].values())
    )))
    checks.append(("P07_label", data["P07"]["epistemological_label"] == "ESTIMATE_WITH_STABILITY_ARGUMENT_NOT_EXACT_PROOF"))
    p02_p06_ok = all(data["gate_summary"][k] for k in ("P02", "P03", "P04", "P05", "P06"))
    checks.append(("P08_evaluable_rule", data["P08"]["evaluable"] == p02_p06_ok))

    for name, ok in checks:
        print(f"[{'PASS' if ok else 'FAIL'}] stored:{name}")
    env_str = f"Python {sys.version.split()[0]} / NumPy {np.__version__} / SciPy {scipy.__version__}"
    print(f"Stored-data verification in {env_str}: {sum(1 for _, ok in checks if ok)}/{len(checks)} structural checks passed.")
    if not all(ok for _, ok in checks):
        return 2
    overall_gate = all(data["gate_summary"][k] for k in ("P01", "P02", "P03", "P04", "P05", "P06", "P07", "P08"))
    print(f"Stored candidate gate outcome: {'PASS' if overall_gate else 'FAIL'} (original G03 remains FAIL).")
    return 0 if overall_gate else 3


def main() -> int:
    ap = argparse.ArgumentParser(description="TAL R02a G03-SC candidate computation runner (v1.1).")
    ap.add_argument("--mode", choices=["recompute", "verify-stored"], default="recompute")
    ap.add_argument("--env-label", default="primary")
    ap.add_argument("--bg-rtol", type=float, default=RUNNER_CONFIG["base_bg_rtol"], help="Piecewise background DOP853 rtol (default 3e-13 per spec v1.2).")
    ap.add_argument("--output", default=None, help="Path to write results JSON (recompute mode).")
    ap.add_argument("--stored-results", default=None, help="Path to stored results JSON (verify-stored mode).")
    ap.add_argument("--reference-results", default=None, help="Optional primary results JSON for tolerance comparison.")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--skip-manifest", action="store_true")
    args = ap.parse_args()

    try:
        if args.mode == "verify-stored":
            sp = Path(args.stored_results) if args.stored_results else (ROOT / "results/g03_sc_v1_1_results_primary_py3135.json")
            return run_verify_stored(sp, args.skip_manifest)

        t_start_wall = time.perf_counter()
        now_local = datetime.datetime.now().astimezone()
        now_utc = now_local.astimezone(datetime.timezone.utc)

        inp_check = verify_input_hashes()
        if not inp_check["ok"]:
            print(f"[ERROR] Frozen input hash mismatch: {inp_check['mismatches']}")
            return 1
        if not args.skip_manifest:
            ok_m, msg_m = verify_manifest()
            print(f"[{'PASS' if ok_m else 'FAIL'}] manifest: {msg_m}")
            if not ok_m:
                return 1

        bvp_mod = load_core()
        m5d = json.loads((ROOT / "inputs/m5d_reference_star_v1_1.json").read_text(encoding="utf-8"))
        bm = m5d["benchmark"]
        eos = bvp_mod.PiecewisePolytropeEOS.from_read2009(bm["eos"])
        cp = bvp_mod.Couplings(
            c1=bm["c1"], c2=bm["c2"], c14=bm["c14"],
            alphaY=bm["alphaY"], G=bm["G0_calibrated"],
        )
        hc = float(bm["hc_calibrated"])

        env_info = {
            "env_label": args.env_label,
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "platform": platform.platform(),
            "cpu_count": os.cpu_count(),
            "timestamp_local": now_local.isoformat(timespec="seconds"),
            "timestamp_utc": now_utc.isoformat(timespec="seconds"),
        }
        base_bg_rtol = float(args.bg_rtol)
        base_bg_tol_info = bg_tol_mapping_info(base_bg_rtol)
        run_config = dict(RUNNER_CONFIG)
        run_config["base_bg_rtol"] = base_bg_rtol
        run_config["base_bg_tol_info"] = base_bg_tol_info
        print(f"=== G03-SC Candidate Runner v1.1 [{args.env_label}] (base_bg_rtol={base_bg_rtol:.3e}) ===")
        print(f"Environment: Python {env_info['python']} / NumPy {env_info['numpy']} / SciPy {env_info['scipy']}")

        # Stage 2: Base configuration (P01, P02, P03, P04)
        print(f"[Stage 2] Computing unsplit reference (P01, rtol=3e-12) and piecewise background (rtol={base_bg_rtol:.3e})...")
        unsplit_ref = compute_unsplit_reference(bvp_mod, eos, cp, hc)
        recorded_orig = float(m5d["reference_calibrated"]["shooting_pointwise_ode_defect"])
        p01_out = {
            "pass": bool(recorded_orig > 1e-8),
            "recorded_value": recorded_orig,
            "recorded_status": "FAIL",
            "threshold": 1e-8,
            "unsplit_repro_value": unsplit_ref["original_g03_repro_defect"],
            "unsplit_repro_abs_diff_vs_recorded": abs(unsplit_ref["original_g03_repro_defect"] - recorded_orig),
            "note": "Original G03 remains FAIL and is never relabelled as pass.",
        }
        print(f"  P01 original G03 recorded={recorded_orig:.16g} (FAIL), repro={unsplit_ref['original_g03_repro_defect']:.16g}")

        bg_pw = solve_piecewise_phiinf_zero(bvp_mod, eos, hc, cp, r0=1e-3, rtol=base_bg_rtol)
        canonical_knot_t = [math.log(r) for r in bg_pw.knot_radii]
        validated_knots = validate_partition_guards(canonical_knot_t, canonical_knot_t)
        sys_d = build_boost_data(bvp_mod, bg_pw, rmax_mult=RUNNER_CONFIG["rmax_mult"])
        pt_set = build_point_set(sys_d["r0"], sys_d["R"], sys_d["rm"], validated_knots)

        print("[Stage 2] Solving base piecewise dense boost (tol=1e-12, max_step=0.005) and evaluating P02 & P04...")
        base_dense = solve_dense_piecewise_boost(
            sys_d, validated_knots,
            tol=RUNNER_CONFIG["base_boost_tol"],
            max_step=RUNNER_CONFIG["base_boost_max_step"],
        )
        p02_full = evaluate_p02_and_p04(base_dense, pt_set, sys_d)
        p02_pass = bool(
            p02_full["max_int_smooth"] <= 1e-8
            and p02_full["max_knot_limits"] <= 1e-8
            and p02_full["max_ext"] <= 1e-8
        )
        p04_pass = bool(
            p02_full["max_knot_continuity"] <= 1e-14
            and p02_full["surface_match_res"] <= 1e-11
        )
        p02_out = {
            "pass": p02_pass,
            "n_interior": pt_set["n_interior"],
            "n_knot_limits": pt_set["n_knot_limits"],
            "n_exterior": pt_set["n_exterior"],
            "tol_info": base_dense["tol_info"],
            "max_step": base_dense["max_step"],
            "max_int_smooth": p02_full["max_int_smooth"],
            "max_knot_limits": p02_full["max_knot_limits"],
            "max_ext": p02_full["max_ext"],
            "D_overall": p02_full["D_overall"],
            "interior_segments": p02_full["seg_summary"],
            "knot_limits": p02_full["knot_limits"],
        }
        p04_out = {
            "pass": p04_pass,
            "max_knot_continuity": p02_full["max_knot_continuity"],
            "knot_continuity": p02_full["knot_continuity"],
            "surface_match_res": p02_full["surface_match_res"],
            "origin_bc_res": p02_full["origin_bc_res"],
            "asym_bc_res": p02_full["asym_bc_res"],
        }
        print(f"  P02 ({'PASS' if p02_pass else 'FAIL'}): int={p02_out['max_int_smooth']:.3e}, knots={p02_out['max_knot_limits']:.3e}, ext={p02_out['max_ext']:.3e}")
        print(f"  P04 ({'PASS' if p04_pass else 'FAIL'}): knot_cont={p04_out['max_knot_continuity']:.3e}, surf_match={p04_out['surface_match_res']:.3e}, orig_bc={p04_out['origin_bc_res']:.3e}, asym_bc={p04_out['asym_bc_res']:.3e}")

        print("[Stage 2] Running P03 separate DOP853 endpoint-integration FD4 cross-check (h_t=1e-5)...")
        p03_raw = run_p03_fd4_crosscheck(
            pt_set, sys_d, p02_full,
            h_t=RUNNER_CONFIG["fd4_ht"],
            tol=RUNNER_CONFIG["base_boost_tol"],
            max_step=RUNNER_CONFIG["base_boost_max_step"],
            bench_params=bm, bg_phic=bg_pw.phic,
            bg_rtol=base_bg_rtol,
            n_workers=min(args.workers, 5),
        )
        p03_pass = bool(
            p03_raw["max_fd4_overall"] <= 1e-8
            and p03_raw["max_dense_on_fd4_pts"] <= 1e-8
            and p03_raw["max_pointwise_agreement_overall"] <= 5e-10
            and p03_raw["n_points_dropped"] == 0
        )
        p03_out = {"pass": p03_pass, **p03_raw}
        print(f"  P03 ({'PASS' if p03_pass else 'FAIL'}): fd4={p03_out['max_fd4_overall']:.3e}, agree={p03_out['max_pointwise_agreement_overall']:.3e}, dropped=0 ({p03_out['elapsed_sec']:.1f}s)")

        # Stage 3: P05 sweeps, P06 checks, P07 global error estimate
        print("[Stage 3] Running P05 tolerance and max_step sweeps...")
        p05_out = run_p05_sweeps(
            bm, bg_pw.phic, validated_knots,
            p02_full["all_R"], p02_full["D_overall"],
            base_dense["tol_info"], p02_full, base_dense["b1"],
            bg_rtol=base_bg_rtol,
            n_workers=args.workers,
        )
        print(f"  P05 ({'PASS' if p05_out['pass'] else 'FAIL'}): mono={p05_out['tolerance_sweep']['monotonic_non_increasing']}, 100x={p05_out['tolerance_sweep']['reduction_100x_ok']}, D(1e-8)={p05_out['tolerance_sweep']['D_1e8']:.3e}, D(1e-11)={p05_out['tolerance_sweep']['D_1e11']:.3e}, step_max_diff={p05_out['step_sweep']['max_pointwise_diff_vs_ref']:.3e} ({p05_out['elapsed_sec']:.1f}s)")

        print("[Stage 3] Running P06 observable & +/-1e-12 knot stability checks...")
        p06_out = run_p06_checks(sys_d, bg_pw, base_dense, p02_full, canonical_knot_t, unsplit_ref)
        print(f"  P06 ({'PASS' if p06_out['pass'] else 'FAIL'}): dR/R={p06_out['dR_rel_vs_unsplit']:.3e}, dM/M={p06_out['dM_rel_vs_unsplit']:.3e}, db1/b1={p06_out['db1_rel_vs_unsplit']:.3e}")

        print("[Stage 3] Running P07 global error estimate + linear BVP conditioning...")
        p07_out = run_p07_global_error_estimate(
            bm, base_dense, p02_full, p05_out, unsplit_ref,
            base_bg_rtol=base_bg_rtol, base_R_km=bg_pw.R,
            n_workers=min(args.workers, 8),
        )
        print(f"  P07 ({'PASS' if p07_out['pass'] else 'FAIL'}): cond2(MM_norm)={p07_out['linear_bvp_conditioning']['cond2_MM_normalized']:.3e}, est_err={p07_out['linear_bvp_conditioning']['estimated_global_state_error_from_defect']:.3e} ({p07_out['elapsed_sec']:.1f}s)")

        # Stage 4: P08 controls ONLY after positive P02-P06
        p08_prereqs = {
            "P02": p02_pass,
            "P03": p03_pass,
            "P04": p04_pass,
            "P05": p05_out["pass"],
            "P06": p06_out["pass"],
        }
        p02_to_p06_ok = all(p08_prereqs.values())
        print(f"[Stage 4] P02-P06 aggregate: {'PASS' if p02_to_p06_ok else 'FAIL'} -> running P08...")
        p08_out = run_p08_negative_controls(p08_prereqs, canonical_knot_t, pt_set, sys_d, base_dense)
        print(f"  P08 ({'PASS' if p08_out['pass'] else 'FAIL'}): status={p08_out['status']}")

        gate_summary = {
            "P01": p01_out["pass"],
            "P02": p02_out["pass"],
            "P03": p03_out["pass"],
            "P04": p04_out["pass"],
            "P05": p05_out["pass"],
            "P06": p06_out["pass"],
            "P07": p07_out["pass"],
            "P08": p08_out["pass"],
        }
        overall_pass = all(gate_summary.values())

        result = {
            "schema": "TAL_R02a_G03_SC_candidate_results_v1_1",
            "runner_version": run_config["runner_version"],
            "runner_sha256": sha256_file(Path(__file__).resolve()),
            "spec_version": run_config["spec_version"],
            "operative_supplement_timestamp": RUNNER_CONFIG["operative_supplement_timestamp"],
            "status_statement": {
                "original_g03": "FAIL",
                "g03_sc_gate_status": "PROPOSED_NOT_ACCEPTED",
                "candidate_run_outcome": "PASS" if overall_pass else "FAIL",
                "meaning": "PASS means the candidate gate criteria were met in this run; gate adoption remains the author's separate decision.",
                "credibility": "Same-author internal numerical check; background, EOS and core are shared; not independent validation.",
            },
            "environment": env_info,
            "input_hashes": inp_check["actual"],
            "config": run_config,
            "canonical_knots_t": canonical_knot_t,
            "canonical_knots_r_km": [float(r) for r in bg_pw.knot_radii],
            "P01": p01_out,
            "P02": p02_out,
            "P03": p03_out,
            "P04": p04_out,
            "P05": p05_out,
            "P06": p06_out,
            "P07": p07_out,
            "P08": p08_out,
            "gate_summary": gate_summary,
            "overall_candidate_pass": bool(overall_pass),
            "total_elapsed_sec": float(time.perf_counter() - t_start_wall),
        }

        cmp_ok = True
        if args.reference_results:
            ref_data = json.loads(Path(args.reference_results).read_text(encoding="utf-8"))
            cmp_res = compare_against_reference(result, ref_data)
            result["comparison_vs_reference"] = cmp_res
            cmp_ok = cmp_res["ok"]
            print(f"  Comparison vs reference: {'PASS' if cmp_ok else 'MISMATCH'}")

        if args.output:
            out_p = Path(args.output)
            out_p.parent.mkdir(parents=True, exist_ok=True)
            out_p.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
            print(f"Wrote results JSON: {out_p} (SHA-256 {sha256_file(out_p)})")

        print(f"=== Outcome [{args.env_label}]: {'PASS' if overall_pass else 'FAIL'} | total {result['total_elapsed_sec']:.1f}s ===")
        if not cmp_ok:
            return 2
        return 0 if overall_pass else 3
    except Exception as exc:
        print(f"[RUNTIME_ERROR] {type(exc).__name__}: {exc}", file=sys.stderr)
        traceback.print_exc()
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
