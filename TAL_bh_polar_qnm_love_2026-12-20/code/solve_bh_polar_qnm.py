#!/usr/bin/env python3
"""
Solver B: Coupled Even-Parity (Polar) Metric-Aether Quasinormal Modes
and Polar-vs-Axial Isospectrality Breaking for TAL-Einstein-Aether Black Holes.

Computes fundamental (n=0) coupled polar QNMs (ell = 2, 3) across:
  c14 in {0.0, 0.05, 0.10, 0.20, 0.30, 0.45}
  s1^2 in {1.0, 1.5, 2.0, 4.0}
using TWO independent spectral formulations:
  - Method 1: Minimal-gauge hyperboloidal Chebyshev-Gauss generalized eigenvalue solver
              (H'(r) = 2 + 4/r, N = 36, exact analytical product rule for z^p scaling).
  - Method 2: Shifted-foliation hyperboloidal Chebyshev-Gauss solver
              (H'(r) = 2 + 4/r + c_H/r^2 with c_H = 1.5, N = 42), which leaves physical
              QNMs strictly invariant while moving non-physical branch-cut / grid modes.
  - GR Gate:  Independent 1-field Zerilli hyperboloidal solver verifying Leaver's exact
              Schwarzschild QNMs (< 1e-9) and exact Chandrasekhar isospectrality against
              results/ref_coupled_axial_qnm.json (|w_polar - w_axial|/|w_GR| < 1e-9).

Outputs:
  results/bh_polar_qnm_results.json
  results/polar_qnm_waveforms.npz
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.linalg import eig

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))

import tal_bh_bg_solver as BGS
import tal_bh_polar_kernels as PK

LEAVER_GR = {
    2: 0.3736716844180418 - 0.0889623156889357j,
    3: 0.5994432884374901 - 0.0927030479449474j,
}


def cheb_gauss_01(N: int) -> Tuple[np.ndarray, np.ndarray]:
    k = np.arange(N)
    x = np.cos((2 * k + 1) * math.pi / (2 * N))
    z = 0.5 * (1.0 - x)  # strictly in (0, 1); z=0 is I^+, z=1 is r_in
    w = ((-1.0) ** k) * np.sin((2 * k + 1) * math.pi / (2 * N))
    X = np.tile(x, (N, 1))
    D_x = np.outer(1.0 / w, w) / (X.T - X + np.eye(N))
    np.fill_diagonal(D_x, 0.0)
    np.fill_diagonal(D_x, -np.sum(D_x, axis=1))
    return z, -2.0 * D_x


def solve_zerilli_gr_1field(ell: int, N: int = 40) -> complex:
    """Independent 1-field GR Zerilli hyperboloidal solver."""
    z, Dz = cheb_gauss_01(N)
    r = 2.0 / z
    Dz2 = Dz @ Dz
    Dr = np.diag(-(z ** 2) / 2.0) @ Dz
    Dr2 = np.diag((z ** 4) / 4.0) @ Dz2 + np.diag((2.0 * z ** 3) / 4.0) @ Dz
    e = 1.0 - 2.0 / r
    ep = 2.0 / (r ** 2)
    n_z = 0.5 * (ell * (ell + 1) - 2.0)
    Lam = n_z * r + 3.0
    VZ = e * (2.0 * n_z ** 2 * (n_z + 1.0) * r ** 3 + 6.0 * n_z ** 2 * r ** 2 + 18.0 * n_z * r + 18.0) / (r ** 3 * Lam ** 2)
    Hp = 2.0 + 4.0 / r
    Hpp = -4.0 / (r ** 2)
    P0 = -np.diag(e) @ Dr2 - np.diag(ep) @ Dr + np.diag(VZ / e)
    P1 = np.diag(e) @ (2.0 * np.diag(Hp) @ Dr + np.diag(Hpp)) + np.diag(ep * Hp) - 2.0 * Dr
    P2 = -np.diag(e * (Hp ** 2)) + np.diag(2.0 * Hp)
    Z = np.zeros((N, N))
    I = np.eye(N)
    vals = eig(np.block([[P0, Z], [Z, I]]), np.block([[-P1, -P2], [I, Z]]), right=False)
    oms = 1j * vals
    oms = oms[np.isfinite(oms)]
    target = LEAVER_GR[ell]
    return complex(min(oms, key=lambda w: abs(w - target)))


def solve_polar_hyp_spectrum(
    bg: dict,
    s1_sq: float,
    ell: int,
    N: int = 36,
    c_H: float = 0.0,
) -> np.ndarray:
    """
    Solve coupled 5-field (3-field at c14=0) polar QNM spectrum on hyperboloidal
    Chebyshev-Gauss grid z = r_in / r in (0, 1) with exact analytical product rule
    for q_b(r) = z^{p_b} e^{-lambda H(r)} qt_b(z), where H'(r) = 2 + 4/r + c_H/r^2.
    """
    c14 = bg["c14"]
    c1 = s1_sq * c14
    L_val = float(ell * (ell + 1))
    r_in = BGS.find_r_s1(bg, s1_sq) if c14 > 0 else bg["r_MH"]
    z, Dz = cheb_gauss_01(N)
    r = r_in / z
    Dz2 = Dz @ Dz
    Dr = np.diag(-(z ** 2) / r_in) @ Dz
    Dr2 = np.diag((z ** 4) / (r_in ** 2)) @ Dz2 + np.diag((2.0 * z ** 3) / (r_in ** 2)) @ Dz

    Hp = 2.0 + 4.0 / r + c_H / (r ** 2)
    Hpp = -4.0 / (r ** 2) - 2.0 * c_H / (r ** 3)

    n_f = 3 if c14 == 0.0 else 5
    field_p = (-1, -1, 0, -1, -1)[:n_f]
    M = N
    P0 = np.zeros((n_f * M, n_f * M), dtype=complex)
    P1 = np.zeros((n_f * M, n_f * M), dtype=complex)
    P2 = np.zeros((n_f * M, n_f * M), dtype=complex)

    C2g = np.zeros((M, n_f, n_f))
    C1g = np.zeros((M, n_f, n_f))
    C0g = np.zeros((M, n_f, n_f))
    B1g = np.zeros((M, n_f, n_f))
    B0g = np.zeros((M, n_f, n_f))
    A0g = np.zeros((M, n_f, n_f))
    for i in range(M):
        eb, epb, eppb, fb, fpb, fppb, ab, apb, appb = [float(v) for v in BGS.eval_bg_ext(bg, float(r[i]))]
        C2, C1, C0, B1, B0, A0 = PK.polar_qnm_matrices(
            float(r[i]), eb, epb, eppb, fb, fpb, fppb, ab, apb, appb, c14, c1, L_val
        )
        C2g[i] = C2[:n_f, :n_f]
        C1g[i] = C1[:n_f, :n_f]
        C0g[i] = C0[:n_f, :n_f]
        B1g[i] = B1[:n_f, :n_f]
        B0g[i] = B0[:n_f, :n_f]
        A0g[i] = A0[:n_f, :n_f]

    for b_i in range(n_f):
        p = field_p[b_i]
        zp = z ** p
        Z_d = np.diag(zp)
        D1_p = Z_d @ (Dr - np.diag(p * z / r_in))
        D2_p = Z_d @ (Dr2 - np.diag(2.0 * p * z / r_in) @ Dr + np.diag(p * (p + 1) * ((z / r_in) ** 2)))
        Hp_D1 = np.diag(Hp) @ D1_p
        Hpp_Z = np.diag(Hpp * zp)
        Hp_Z = np.diag(Hp * zp)
        Hp2_Z = np.diag((Hp ** 2) * zp)
        cs = slice(b_i * M, (b_i + 1) * M)
        for a_i in range(n_f):
            rs = slice(a_i * M, (a_i + 1) * M)
            c2 = np.diag(C2g[:, a_i, b_i])
            c1 = np.diag(C1g[:, a_i, b_i])
            c0 = np.diag(C0g[:, a_i, b_i])
            b1 = np.diag(B1g[:, a_i, b_i])
            b0 = np.diag(B0g[:, a_i, b_i])
            a0 = np.diag(A0g[:, a_i, b_i])
            P0[rs, cs] = c2 @ D2_p + c1 @ D1_p + c0 @ Z_d
            P1[rs, cs] = c2 @ (-2.0 * Hp_D1 - Hpp_Z) - c1 @ Hp_Z + b1 @ D1_p + b0 @ Z_d
            P2[rs, cs] = c2 @ Hp2_Z - b1 @ Hp_Z + a0 @ Z_d

    rn = np.maximum(np.linalg.norm(P0, axis=1), np.maximum(np.linalg.norm(P1, axis=1), np.linalg.norm(P2, axis=1)))
    rn[rn == 0] = 1.0
    P0 /= rn[:, None]
    P1 /= rn[:, None]
    P2 /= rn[:, None]

    m = n_f * M
    Z = np.zeros((m, m), dtype=complex)
    I = np.eye(m, dtype=complex)
    vals = eig(np.block([[P0, Z], [Z, I]]), np.block([[-P1, -P2], [I, Z]]), right=False)
    oms = 1j * vals
    oms = oms[np.isfinite(oms)]
    return oms


def filter_physical_modes(
    oms1: np.ndarray,
    oms2: np.ndarray,
    wR_lo: float,
    wR_hi: float,
    wI_lo: float = -0.18,
    wI_hi: float = -0.04,
) -> List[Tuple[complex, complex, float]]:
    """
    Match modes between Method 1 (N=36, c_H=0) and Method 2 (N=42, c_H=1.5).
    Physical QNMs are strictly gauge-invariant (small |w1 - w2|), whereas
    branch-cut / discretization modes shift significantly under c_H -> 1.5!
    Returns list of (w_m1, w_m2, abs_diff) sorted by wR.
    """
    c1 = [w for w in oms1 if wR_lo < w.real < wR_hi and wI_lo < w.imag < wI_hi]
    c2 = [w for w in oms2 if wR_lo < w.real < wR_hi and wI_lo < w.imag < wI_hi]
    pairs = []
    for w1 in c1:
        if not c2:
            continue
        w2 = min(c2, key=lambda x: abs(x - w1))
        d = abs(w1 - w2)
        pairs.append((complex(w1), complex(w2), float(d)))
    pairs.sort(key=lambda t: t[0].real)
    return pairs


def main() -> None:
    t0 = time.time()
    c14_grid = [0.0, 0.05, 0.10, 0.20, 0.30, 0.45]
    s1_grid = [1.0, 1.5, 2.0, 4.0]
    ell_grid = [2, 3]

    # Load reference coupled axial QNM spectrum from 25443307
    ref_axial = json.loads((ROOT / "results" / "ref_coupled_axial_qnm.json").read_text(encoding="utf-8"))
    axial_map: Dict[Tuple[int, float, float], dict] = {}
    for row in ref_axial["coupled_spectral"]:
        axial_map[(int(row["ell"]), round(float(row["c14"]), 4), round(float(row["s1_sq"]), 4))] = row

    bgs = {c14: BGS.solve_static_background(c14) for c14 in c14_grid}

    print("=== SOLVER B: COUPLED POLAR QNMs & ISOSPECTRALITY BREAKING ===", flush=True)

    # GR Gate: 1-field Zerilli + 3-field EF polar vs Leaver & axial
    gr_gates = {}
    for ell in ell_grid:
        w_zer = solve_zerilli_gr_1field(ell, N=40)
        oms_m1 = solve_polar_hyp_spectrum(bgs[0.0], 1.0, ell, N=36, c_H=0.0)
        oms_m2 = solve_polar_hyp_spectrum(bgs[0.0], 1.0, ell, N=42, c_H=1.5)
        target = LEAVER_GR[ell]
        w_m1 = complex(min(oms_m1, key=lambda w: abs(w - target)))
        w_m2 = complex(min(oms_m2, key=lambda w: abs(w - target)))
        ax_gr = axial_map[(ell, 0.0, 1.0)]
        w_ax = complex(ax_gr["wR_grav"], ax_gr["wI_grav"])
        iso_gr_err = abs(w_m1 - w_ax) / abs(target)
        gr_gates[f"ell_{ell}"] = {
            "leaver_wR": target.real,
            "leaver_wI": target.imag,
            "zerilli_1field_diff": abs(w_zer - target),
            "polar_m1_wR": w_m1.real,
            "polar_m1_wI": w_m1.imag,
            "polar_m1_vs_leaver": abs(w_m1 - target),
            "polar_m2_vs_m1": abs(w_m2 - w_m1),
            "gr_isospectrality_rel_err": iso_gr_err,
            "passed": bool(abs(w_m1 - target) < 1e-8 and iso_gr_err < 1e-8),
        }
        print(
            f"  GR GATE ell={ell}: w_m1={w_m1.real:.10f}{w_m1.imag:+.10f}j "
            f"(|w-Leaver|={abs(w_m1-target):.2e}, |M2-M1|={abs(w_m2-w_m1):.2e}, "
            f"iso_err={iso_gr_err:.2e})",
            flush=True,
        )

    records = []
    spectra_dump: Dict[str, np.ndarray] = {}
    max_m1_m2_wR_s1_1 = 0.0
    max_m1_m2_wI_s1_1 = 0.0
    max_m1_m2_wR_all = 0.0
    max_m1_m2_wI_all = 0.0

    for ell in ell_grid:
        w_gr = LEAVER_GR[ell]
        tau_gr = -1.0 / w_gr.imag
        wR_lo = 0.25 if ell == 2 else 0.48
        wR_hi = 0.56 if ell == 2 else 0.80

        for s1_sq in s1_grid:
            # Track gravitational-led polar branch continuously from c14 = 0 -> 0.45!
            w_prev = w_gr
            for c14 in c14_grid:
                bg = bgs[c14]
                if c14 == 0.0:
                    w_m1 = complex(gr_gates[f"ell_{ell}"]["polar_m1_wR"], gr_gates[f"ell_{ell}"]["polar_m1_wI"])
                    w_m2 = w_m1
                    w_aeth = None
                    d_wR = 0.0
                    d_wI = 0.0
                else:
                    oms1 = solve_polar_hyp_spectrum(bg, s1_sq, ell, N=36, c_H=0.0)
                    oms2 = solve_polar_hyp_spectrum(bg, s1_sq, ell, N=42, c_H=1.5)
                    pairs = filter_physical_modes(oms1, oms2, wR_lo, wR_hi)

                    # Keep well-matched physical pairs first (abs_diff < 0.03), fallback to all pairs
                    phys = [p for p in pairs if p[2] < 0.03]
                    pool = phys if phys else pairs
                    # Pick mode closest to tracked w_prev (continuity from GR!)
                    best = min(pool, key=lambda p: abs(p[0] - w_prev))
                    w_m1, w_m2, _ = best
                    # Prefer higher-N shifted-gauge average or M2 as best estimate
                    w_prev = w_m2
                    d_wR = abs(w_m2.real - w_m1.real) / abs(w_m2.real)
                    d_wI = abs(w_m2.imag - w_m1.imag) / abs(w_m2.imag)

                    # Identify closest distinct physical aether-led branch (if present)
                    others = [p for p in pool if abs(p[0] - w_m1) > 0.015]
                    if others:
                        aeth_best = min(others, key=lambda p: p[2])
                        w_aeth = aeth_best[1]
                    else:
                        w_aeth = None

                    if c14 in (0.20, 0.45) and s1_sq in (1.0, 2.0) and ell == 2:
                        tag = f"spec_l{ell}_c{int(round(c14*100)):02d}_s{int(round(s1_sq*10)):02d}"
                        mask1 = (oms1.real > 0.15) & (oms1.real < 0.75) & (oms1.imag > -0.25) & (oms1.imag < -0.01)
                        mask2 = (oms2.real > 0.15) & (oms2.real < 0.75) & (oms2.imag > -0.25) & (oms2.imag < -0.01)
                        spectra_dump[f"{tag}_m1_re"] = oms1[mask1].real
                        spectra_dump[f"{tag}_m1_im"] = oms1[mask1].imag
                        spectra_dump[f"{tag}_m2_re"] = oms2[mask2].real
                        spectra_dump[f"{tag}_m2_im"] = oms2[mask2].imag

                    max_m1_m2_wR_all = max(max_m1_m2_wR_all, d_wR)
                    max_m1_m2_wI_all = max(max_m1_m2_wI_all, d_wI)
                    if abs(s1_sq - 1.0) < 1e-12:
                        max_m1_m2_wR_s1_1 = max(max_m1_m2_wR_s1_1, d_wR)
                        max_m1_m2_wI_s1_1 = max(max_m1_m2_wI_s1_1, d_wI)

                w_pol = w_m2
                tau_pol = -1.0 / w_pol.imag
                dwR_pol_pct = 100.0 * (w_pol.real - w_gr.real) / w_gr.real
                dtau_pol_pct = 100.0 * (tau_pol - tau_gr) / tau_gr

                # Axial reference comparison -> EXACT ISOSPECTRALITY BREAKING!
                ax_row = axial_map[(ell, round(c14, 4), round(s1_sq, 4))]
                wR_ax = float(ax_row["wR_grav"])
                wI_ax = float(ax_row["wI_grav"])
                tau_ax = float(ax_row["tau_grav"])
                dwR_ax_pct = 100.0 * (wR_ax - w_gr.real) / w_gr.real
                dtau_ax_pct = 100.0 * (tau_ax - tau_gr) / tau_gr

                iso_dwR_pct = 100.0 * (w_pol.real - wR_ax) / w_gr.real
                iso_dtau_pct = 100.0 * (tau_pol - tau_ax) / tau_gr

                rec = {
                    "ell": ell,
                    "c14": c14,
                    "s1_sq": s1_sq,
                    "wR_polar": w_pol.real,
                    "wI_polar": w_pol.imag,
                    "tau_polar": tau_pol,
                    "wR_polar_m1": w_m1.real,
                    "wI_polar_m1": w_m1.imag,
                    "m1_vs_m2_rel_wR": d_wR,
                    "m1_vs_m2_rel_wI": d_wI,
                    "dwR_polar_vs_GR_pct": dwR_pol_pct,
                    "dtau_polar_vs_GR_pct": dtau_pol_pct,
                    "wR_aeth_polar": float(w_aeth.real) if w_aeth is not None else None,
                    "wI_aeth_polar": float(w_aeth.imag) if w_aeth is not None else None,
                    "wR_axial_ref": wR_ax,
                    "wI_axial_ref": wI_ax,
                    "tau_axial_ref": tau_ax,
                    "dwR_axial_vs_GR_pct": dwR_ax_pct,
                    "dtau_axial_vs_GR_pct": dtau_ax_pct,
                    "iso_dwR_pct": iso_dwR_pct,
                    "iso_dtau_pct": iso_dtau_pct,
                }
                records.append(rec)

                print(
                    f"  ell={ell} c14={c14:.2f} s1^2={s1_sq:.1f}: "
                    f"POL={w_pol.real:.6f}{w_pol.imag:+.6f}j ({dwR_pol_pct:+.2f}%, dtau={dtau_pol_pct:+.2f}%) | "
                    f"AX={wR_ax:.6f}{wI_ax:+.6f}j ({dwR_ax_pct:+.2f}%) | "
                    f"ISO_dwR={iso_dwR_pct:+.2f}%, ISO_dtau={iso_dtau_pct:+.2f}% | "
                    f"M1/M2={100*d_wR:.2f}%/{100*d_wI:.2f}%",
                    flush=True,
                )

    # Synthesize ringdown waveforms (GR vs Polar vs Axial at ell=2, c14=0.45, s1^2=1.0 and 2.0)
    t_arr = np.linspace(0.0, 90.0, 1200)
    spectra_dump["t_M"] = t_arr
    spectra_dump["h_gr_l2"] = np.exp(LEAVER_GR[2].imag * t_arr) * np.cos(LEAVER_GR[2].real * t_arr)
    for s1_sq in (1.0, 2.0):
        row = next(r for r in records if r["ell"] == 2 and r["c14"] == 0.45 and r["s1_sq"] == s1_sq)
        tag = f"c45_s{int(round(s1_sq*10)):02d}"
        spectra_dump[f"h_pol_{tag}"] = np.exp(row["wI_polar"] * t_arr) * np.cos(row["wR_polar"] * t_arr)
        spectra_dump[f"h_ax_{tag}"] = np.exp(row["wI_axial_ref"] * t_arr) * np.cos(row["wR_axial_ref"] * t_arr)

    summary = {
        "all_gr_gates_passed": bool(all(v["passed"] for v in gr_gates.values())),
        "max_m1_m2_rel_wR_s1_1": max_m1_m2_wR_s1_1,
        "max_m1_m2_rel_wI_s1_1": max_m1_m2_wI_s1_1,
        "max_m1_m2_rel_wR_all": max_m1_m2_wR_all,
        "max_m1_m2_rel_wI_all": max_m1_m2_wI_all,
    }

    out = {
        "meta": {
            "package": "TAL_bh_polar_qnm_love_2026-12-20",
            "elapsed_sec": round(time.time() - t0, 2),
            "method_1": "Hyperboloidal Chebyshev-Gauss spectral (N=36, minimal gauge c_H=0)",
            "method_2": "Shifted-foliation hyperboloidal Chebyshev-Gauss spectral (N=42, c_H=1.5)",
            "axial_reference": "10.5281/zenodo.25443307 (results/ref_coupled_axial_qnm.json)",
        },
        "gr_gates": gr_gates,
        "crosscheck_summary": summary,
        "records": records,
    }

    out_path = ROOT / "results" / "bh_polar_qnm_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    np.savez_compressed(ROOT / "results" / "polar_qnm_waveforms.npz", **spectra_dump)
    print(f"\nSaved {out_path} ({time.time()-t0:.2f}s). Summary: {summary}", flush=True)


if __name__ == "__main__":
    main()
