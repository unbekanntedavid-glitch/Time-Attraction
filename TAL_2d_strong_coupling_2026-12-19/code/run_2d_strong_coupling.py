#!/usr/bin/env python3
"""run_2d_strong_coupling.py — Parallel production computation suite for:
  Self-Consistent 2D Strong-Coupling Rotating TAL-Einstein-Aether Neutron Stars
  and 2D Axisymmetric (m = 0) / Non-Axisymmetric (m = 1) Dynamical Stability Analysis.

Generates all JSON and CSV datasets in results/:
  - strong_coupling_642Hz.{json,csv}
  - strong_coupling_spin_sequences.{json,csv}
  - stability_2d_rotating.{json,csv}
  - validation_2d_strong.json

(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import concurrent.futures as cf
import csv
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES_DIR = os.path.join(ROOT, "results")
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import eos_nuclear as EN
import rotstar_2d as R2D
import rotstar_2d_coupled as RC
import stability_2d_rotating as S2D
import tal_aether_2d_solve as T2D

os.makedirs(RES_DIR, exist_ok=True)

EOS_NAMES = ["SLy4", "BSk24", "DD2"]
ZENODO_REF_642 = {
    "SLy4": 9.647155e-07,
    "BSk24": 9.213535e-07,
    "DD2": 8.990553e-07,
}
RAPID_FREQS = {
    "SLy4": [0.0, 190.0, 400.0, 642.0, 850.0, 950.0],
    "BSk24": [0.0, 190.0, 400.0, 642.0, 760.0, 840.0],
    "DD2": [0.0, 190.0, 400.0, 642.0, 730.0, 810.0],
}
X_SCALES_642 = [1e-3, 1.0, 10.0, 50.0, 500.0, 1e3, 3e3, 1e4, 3e4, 5e4, 1e5, 2e5]


def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def _worker_coupling_sweep_642(ename):
    grid = R2D.KEHGrid(Ns=161, Nmu=25, Nl=14)
    eos = EN.make_nuclear_eos(ename)
    gr = R2D.solve_for_M_and_freq(eos, 1.4, 642.0, grid=grid)
    Hc_gr, rr_gr = gr["Hc"], gr["r_ratio"]
    prev = gr
    rows = []
    for xs in X_SCALES_642:
        cs = tuple(xs * v for v in RC.B1_BASE)
        sol = RC.solve_coupled_M_and_freq(
            eos, 1.4, 642.0, x_scale=xs, grid=grid,
            Hc_guess=prev["Hc"], r_ratio_guess=prev["r_ratio"], init_sol=prev,
        )
        prev = sol
        sol_fix = RC.solve_rotstar_coupled(
            eos, Hc_gr, r_ratio=rr_gr, x_scale=xs, grid=grid, tol=1e-9, init=gr,
        )
        dM_rel = (sol_fix["M"] - gr["M"]) / gr["M"]
        dR_rel = (sol["R_eq"] - gr["R_eq"]) / gr["R_eq"]
        dI_rel = (sol["I"] - gr["I"]) / gr["I"]
        tal = T2D.solve_tal_2d(
            sol, setn=cs, mode="tal", x=xs * RC.XTAL_DEFAULT,
            n_el_in=16, n_el_out=10, p_r=5, N_th=8, surface_fitted=False,
        )
        a2_signed = float(tal["alpha2hat"])
        a2 = abs(a2_signed)
        a2_norm = a2 / xs
        rows.append(dict(
            eos=ename,
            freq_Hz=float(sol["freq_Hz"]),
            x_scale=float(xs),
            x_eff=float(sol["x_eff"]),
            c1=float(sol["c1"]),
            M_Msun=float(sol["M"]),
            M_rel_diff=float(sol["M_rel_diff"]),
            Hc=float(sol["Hc"]),
            R_eq_km=float(sol["R_eq"]),
            R_p_over_R_eq=float(sol["R_p_over_R_eq"]),
            I_km3=float(sol["I"]),
            T_over_W=float(sol["T_over_W"]),
            GRV2=float(sol["GRV2"]),
            GRV3=float(sol["GRV3"]),
            chi0_c=float(sol["chi0_c"]),
            dM_over_M_fixed_Hc=float(dM_rel),
            dR_over_R_fixed_M=float(dR_rel),
            dI_over_I_fixed_M=float(dI_rel),
            alpha2hat_signed=a2_signed,
            abs_alpha2hat=a2,
            abs_alpha2hat_over_xscale=a2_norm,
            rel_shift_vs_zenodo_ref=(a2_norm - ZENODO_REF_642[ename]) / ZENODO_REF_642[ename],
            scf_iters=int(sol["iters"]),
            scf_err=float(sol["err"]),
        ))
        print(
            f"  [S1 {ename:5s}] xs={xs:8.3g}: dM/M={dM_rel:+.3e} dR/R={dR_rel:+.3e} dI/I={dI_rel:+.3e} "
            f"GRV2={sol['GRV2']:.2e} GRV3={sol['GRV3']:.2e} a2/xs={a2_signed/xs:+.6e}",
            flush=True,
        )
    return rows


def _worker_spin_seq(ename):
    grid = R2D.KEHGrid(Ns=161, Nmu=25, Nl=14)
    eos = EN.make_nuclear_eos(ename)
    rows = []
    for xs in [1.0, 1e4, 3e4, 1e5]:
        cs = tuple(xs * v for v in RC.B1_BASE)
        prev = None
        for f_hz in RAPID_FREQS[ename]:
            Hc_g = prev["Hc"] if prev is not None else 0.22
            rr_g = prev["r_ratio"] if prev is not None else (1.0 if f_hz == 0 else max(0.65, 1.0 - 2.5e-7 * f_hz ** 2))
            sol = RC.solve_coupled_M_and_freq(
                eos, 1.4, f_hz, x_scale=xs, grid=grid,
                Hc_guess=Hc_g, r_ratio_guess=rr_g, init_sol=prev,
            )
            prev = sol
            if f_hz > 0.0:
                tal = T2D.solve_tal_2d(
                    sol, setn=cs, mode="tal", x=xs * RC.XTAL_DEFAULT,
                    n_el_in=16, n_el_out=10, p_r=5, N_th=8, surface_fitted=False,
                )
                a2_signed = float(tal["alpha2hat"])
                a2 = abs(a2_signed)
            else:
                a2_signed, a2 = 0.0, 0.0
            rows.append(dict(
                eos=ename,
                x_scale=float(xs),
                x_eff=float(sol["x_eff"]),
                freq_Hz=float(sol["freq_Hz"]),
                M_Msun=float(sol["M"]),
                R_eq_km=float(sol["R_eq"]),
                R_p_over_R_eq=float(sol["R_p_over_R_eq"]),
                I_km3=float(sol["I"]),
                T_over_W=float(sol["T_over_W"]),
                GRV2=float(sol["GRV2"]),
                GRV3=float(sol["GRV3"]),
                alpha2hat_signed=a2_signed,
                abs_alpha2hat=a2,
                abs_alpha2hat_over_xscale=a2 / xs,
            ))
            print(
                f"  [S2 {ename:5s}] xs={xs:6.1g} f={f_hz:5.0f} Hz: R_eq={sol['R_eq']:.4f} Rp/Re={sol['R_p_over_R_eq']:.4f} "
                f"I={sol['I']:7.3f} GRV2={sol['GRV2']:.2e} a2/xs={a2_signed/xs:+.6e}",
                flush=True,
            )
    return rows


def _worker_stability(ename):
    grid = R2D.KEHGrid(Ns=161, Nmu=25, Nl=14)
    eos = EN.make_nuclear_eos(ename)
    rows = []
    # Spin scan at x_scale = 1 (b1 stable + u1 unstable benchmark)
    for set_label, cs in [("b1", "b1"), ("u1", S2D.U1_BENCH)]:
        prev = None
        for f_hz in RAPID_FREQS[ename]:
            Hc_g = prev["Hc"] if prev is not None else 0.22
            rr_g = prev["r_ratio"] if prev is not None else (1.0 if f_hz == 0 else max(0.65, 1.0 - 2.5e-7 * f_hz ** 2))
            sol = RC.solve_coupled_M_and_freq(
                eos, 1.4, f_hz, x_scale=1.0, setn=cs, grid=grid,
                Hc_guess=Hc_g, r_ratio_guess=rr_g, init_sol=prev,
            )
            prev = sol
            tp = S2D.compute_turning_point_m0(eos, sol) if set_label == "b1" else None
            sp = S2D.solve_2d_stability_spectrum(sol, x_scale=1.0, setn=cs, n_el_in=12, n_el_out=8, p_r=5, N_th=6, verbose=True)
            rows.append(dict(
                scan="spin",
                eos=ename,
                set_label=set_label,
                x_scale=1.0,
                freq_Hz=float(sol["freq_Hz"]),
                Omega_km=float(sol["Omega"]),
                R_p_over_R_eq=float(sol["R_p_over_R_eq"]),
                dlnM_dlnrhoc_J=float(tp["dlnM_dlnrhoc_J"]) if tp else float("nan"),
                m0_turning_point_stable=bool(tp["m0_turning_point_stable"]) if tp else True,
                m0_even_omega2_min=float(sp["m0_even_omega2_min"]),
                m0_odd_n_neg=int(sp["m0_odd_n_neg"]),
                m0_odd_omega2_min=float(sp["m0_odd_omega2_min"]),
                m0_odd_sigma_s=float(sp["m0_odd_sigma_s"]),
                m1_re_omega_km=float(sp["m1_re_omega_km"]),
                m1_im_omega_km=float(sp["m1_im_omega_km"]),
                m1_re_omega_s=float(sp["m1_re_omega_s"]),
                m1_im_omega_s=float(sp["m1_im_omega_s"]),
            ))
    # Coupling scan at 642 Hz (b1 + u1)
    for set_label, cs in [("b1", "b1"), ("u1", S2D.U1_BENCH)]:
        prev = None
        for xs in [1.0, 1e3, 1e4, 3e4, 5e4]:
            Hc_g = prev["Hc"] if prev is not None else 0.22
            rr_g = prev["r_ratio"] if prev is not None else 0.88
            sol = RC.solve_coupled_M_and_freq(
                eos, 1.4, 642.0, x_scale=xs, setn=cs, grid=grid,
                Hc_guess=Hc_g, r_ratio_guess=rr_g, init_sol=prev,
            )
            prev = sol
            tp = S2D.compute_turning_point_m0(eos, sol) if set_label == "b1" else None
            sp = S2D.solve_2d_stability_spectrum(sol, x_scale=xs, setn=cs, n_el_in=12, n_el_out=8, p_r=5, N_th=6, verbose=True)
            rows.append(dict(
                scan="coupling_642Hz",
                eos=ename,
                set_label=set_label,
                x_scale=float(xs),
                freq_Hz=float(sol["freq_Hz"]),
                Omega_km=float(sol["Omega"]),
                R_p_over_R_eq=float(sol["R_p_over_R_eq"]),
                dlnM_dlnrhoc_J=float(tp["dlnM_dlnrhoc_J"]) if tp else float("nan"),
                m0_turning_point_stable=bool(tp["m0_turning_point_stable"]) if tp else True,
                m0_even_omega2_min=float(sp["m0_even_omega2_min"]),
                m0_odd_n_neg=int(sp["m0_odd_n_neg"]),
                m0_odd_omega2_min=float(sp["m0_odd_omega2_min"]),
                m0_odd_sigma_s=float(sp["m0_odd_sigma_s"]),
                m1_re_omega_km=float(sp["m1_re_omega_km"]),
                m1_im_omega_km=float(sp["m1_im_omega_km"]),
                m1_re_omega_s=float(sp["m1_re_omega_s"]),
                m1_im_omega_s=float(sp["m1_im_omega_s"]),
            ))
    return rows


def run_validation_suite():
    print("\n=== [4/4] Weak-Coupling Recovery, Coordinate Cross-Check & Grid Convergence ===", flush=True)
    val = {}
    grid161 = R2D.KEHGrid(Ns=161, Nmu=25, Nl=14)

    wc_rows = []
    for ename in EOS_NAMES:
        eos = EN.make_nuclear_eos(ename)
        sol = RC.solve_coupled_M_and_freq(eos, 1.4, 642.0, x_scale=1e-3, grid=grid161)
        cs = tuple(1e-3 * v for v in RC.B1_BASE)
        tal = T2D.solve_tal_2d(sol, setn=cs, mode="tal", x=1e-3 * RC.XTAL_DEFAULT, n_el_in=18, n_el_out=12, p_r=5, N_th=10, surface_fitted=False)
        a2_rec = abs(float(tal["alpha2hat"])) / 1e-3
        ref = ZENODO_REF_642[ename]
        rel_diff = abs(a2_rec - ref) / ref
        wc_rows.append(dict(eos=ename, x_scale=1e-3, recovered_alpha2hat=a2_rec, zenodo_ref=ref, rel_diff=rel_diff, passed=bool(rel_diff < 1e-3)))
        print(f"  [Weak recovery] {ename:5s}: rec={a2_rec:.6e} ref={ref:.6e} rel_diff={rel_diff:.3e}", flush=True)
    val["weak_coupling_recovery"] = wc_rows

    eos_sly = EN.make_nuclear_eos("SLy4")
    coord_rows = []
    for xs in [1.0, 3e4]:
        sol = RC.solve_coupled_M_and_freq(eos_sly, 1.4, 642.0, x_scale=xs, grid=grid161)
        cs = tuple(xs * v for v in RC.B1_BASE)
        t_sph = T2D.solve_tal_2d(sol, setn=cs, mode="tal", x=xs * RC.XTAL_DEFAULT, n_el_in=18, n_el_out=12, p_r=5, N_th=10, surface_fitted=False)
        t_lor = T2D.solve_tal_2d(sol, setn=cs, mode="tal", x=xs * RC.XTAL_DEFAULT, n_el_in=18, n_el_out=12, p_r=5, N_th=10, surface_fitted=True)
        a_sph = abs(float(t_sph["alpha2hat"]))
        a_lor = abs(float(t_lor["alpha2hat"]))
        rel = abs(a_sph - a_lor) / max(a_lor, 1e-30)
        coord_rows.append(dict(eos="SLy4", freq_Hz=642.0, x_scale=xs, alpha2hat_sph=a_sph, alpha2hat_lorene=a_lor, rel_diff=rel))
        print(f"  [Sph vs LORENE] xs={xs:6.1g}: sph={a_sph:.6e} lorene={a_lor:.6e} rel_diff={rel:.3e}", flush=True)
    val["coordinate_xcheck"] = coord_rows

    eq_conv = []
    for Ns, Nmu in [(121, 19), (161, 25), (201, 29), (241, 33)]:
        g = R2D.KEHGrid(Ns=Ns, Nmu=Nmu, Nl=14)
        s = RC.solve_coupled_M_and_freq(eos_sly, 1.4, 642.0, x_scale=3e4, grid=g)
        eq_conv.append(dict(Ns=Ns, Nmu=Nmu, R_eq_km=float(s["R_eq"]), I_km3=float(s["I"]), GRV2=float(s["GRV2"]), GRV3=float(s["GRV3"]), chi0_c=float(s["chi0_c"])))
        print(f"  [KEH conv] ({Ns},{Nmu}): R_eq={s['R_eq']:.6f} I={s['I']:.5f} GRV2={s['GRV2']:.2e} GRV3={s['GRV3']:.2e}", flush=True)
    val["equilibrium_grid_convergence"] = eq_conv

    sol_u1_642 = RC.solve_coupled_M_and_freq(eos_sly, 1.4, 642.0, x_scale=1.0, setn=S2D.U1_BENCH, grid=grid161)
    stab_conv = []
    for n_in, n_out, p_r, N_th in [(8, 6, 4, 5), (12, 8, 5, 6), (16, 10, 5, 8), (18, 12, 6, 8)]:
        sp = S2D.solve_2d_stability_spectrum(sol_u1_642, x_scale=1.0, setn=S2D.U1_BENCH, n_el_in=n_in, n_el_out=n_out, p_r=p_r, N_th=N_th)
        stab_conv.append(dict(
            n_el_in=n_in, n_el_out=n_out, p_r=p_r, N_th=N_th,
            m0_odd_omega2=float(sp["m0_odd_omega2_min"]),
            m1_re_omega_km=float(sp["m1_re_omega_km"]),
            m1_im_omega_km=float(sp["m1_im_omega_km"]),
        ))
        print(f"  [Stab conv] ({n_in},{n_out},p={p_r},Nth={N_th}): m0_om2={sp['m0_odd_omega2_min']:.6f} m1=({sp['m1_re_omega_km']:.6f}, {sp['m1_im_omega_km']:.6f})", flush=True)
    val["stability_grid_convergence"] = stab_conv

    sol_u1_0 = RC.solve_coupled_M_and_freq(eos_sly, 1.4, 0.0, x_scale=1.0, setn=S2D.U1_BENCH, grid=grid161)
    sp0 = S2D.solve_2d_stability_spectrum(sol_u1_0, x_scale=1.0, setn=S2D.U1_BENCH, n_el_in=16, n_el_out=10, p_r=5, N_th=8)
    iso_diff = abs(sp0["m0_odd_sigma_km"] - sp0["m1_im_omega_km"]) / max(sp0["m0_odd_sigma_km"], 1e-30)
    val["f0_isotropy_check"] = dict(
        eos="SLy4", set_label="u1",
        m0_odd_sigma_km=float(sp0["m0_odd_sigma_km"]),
        m1_im_omega_km=float(sp0["m1_im_omega_km"]),
        rel_diff=float(iso_diff),
        passed=bool(iso_diff < 1e-5),
    )
    print(f"  [f=0 isotropy] m0_sig={sp0['m0_odd_sigma_km']:.8f} m1_im={sp0['m1_im_omega_km']:.8f} rel_diff={iso_diff:.2e}", flush=True)

    with open(os.path.join(RES_DIR, "validation_2d_strong.json"), "w", encoding="utf-8") as fh:
        json.dump(val, fh, indent=2)
    return val


def main():
    t0 = time.time()
    resume = ("--resume" in sys.argv)
    s1_path = os.path.join(RES_DIR, "strong_coupling_642Hz.json")
    if not (resume and os.path.exists(s1_path)):
        print("=== [1/4] 2D Strong-Coupling Sweep at M = 1.4 Msun, f = 642 Hz (3 EOS parallel) ===", flush=True)
        with cf.ProcessPoolExecutor(max_workers=3) as ex:
            s1_parts = list(ex.map(_worker_coupling_sweep_642, EOS_NAMES))
        s1_rows = [r for part in s1_parts for r in part]
        with open(s1_path, "w", encoding="utf-8") as fh:
            json.dump({"rows": s1_rows, "zenodo_ref_642": ZENODO_REF_642}, fh, indent=2)
        write_csv(os.path.join(RES_DIR, "strong_coupling_642Hz.csv"), s1_rows)

    s2_path = os.path.join(RES_DIR, "strong_coupling_spin_sequences.json")
    if not (resume and os.path.exists(s2_path)):
        print("\n=== [2/4] 2D Rapid-Rotation Spin Sequences (3 EOS parallel) ===", flush=True)
        with cf.ProcessPoolExecutor(max_workers=3) as ex:
            s2_parts = list(ex.map(_worker_spin_seq, EOS_NAMES))
        s2_rows = [r for part in s2_parts for r in part]
        with open(s2_path, "w", encoding="utf-8") as fh:
            json.dump({"rows": s2_rows}, fh, indent=2)
        write_csv(os.path.join(RES_DIR, "strong_coupling_spin_sequences.csv"), s2_rows)

    print("\n=== [3/4] 2D Axisymmetric (m = 0) & Dipolar (m = 1) Dynamical Stability Suite (3 EOS parallel) ===", flush=True)
    with cf.ProcessPoolExecutor(max_workers=3) as ex:
        s3_parts = list(ex.map(_worker_stability, EOS_NAMES))
    s3_rows = [r for part in s3_parts for r in part]
    with open(os.path.join(RES_DIR, "stability_2d_rotating.json"), "w", encoding="utf-8") as fh:
        json.dump({"rows": s3_rows}, fh, indent=2)
    write_csv(os.path.join(RES_DIR, "stability_2d_rotating.csv"), s3_rows)

    run_validation_suite()
    print(f"\nAll 2D strong-coupling computations finished in {time.time() - t0:.1f} s.", flush=True)


if __name__ == "__main__":
    main()
