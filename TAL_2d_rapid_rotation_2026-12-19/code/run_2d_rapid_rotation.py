#!/usr/bin/env python3
"""
Production Stage 2 driver: exact 2D non-perturbative coupled TAL-aether
preferred-frame calculations across nuclear EOSs (SLy4, BSk24, DD2) from
slow rotation up to millisecond-pulsar frequencies (190, 642, 716 Hz) and
near Keplerian breakup (~0.95 f_K).

Outputs (relative to the package root):
  results/tal_2d_benchmark_1d_2d.json
  results/tal_2d_rapid_rotation.json
  results/tal_2d_rapid_rotation.csv
  results/tal_2d_admix_642Hz.json
  results/tal_2d_admix_642Hz.csv
  results/tal_2d_validation.json
"""
import csv
import json
import math
import os
import sys
import time
import numpy as np

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, 'results')
os.makedirs(RES_DIR, exist_ok=True)
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

import eos_nuclear as EN
import rotstar_2d as RS
import tal_aether_2d_solve as T2D

SHAO_BOUND = 1.6e-9  # Shao et al. (2013) millisecond-pulsar |alpha2hat| bound

# Exact 1D Hartle-Thorne O(Omega^4) fixed-Hc reference values (SLy4, BSk24, DD2 at 1.4 M_sun, b1, tal)
# from TAL_nuclear_eos_robustness_2026-12-19 (branch_a_o4_nuclear.json).
REF_1D = {
    'SLy4': dict(
        R_km=11.70124, I0=101.4078, J3=70814.1,
        B2=2.4177849593418413e-5, B4=2.1461368280661558e-2,
        k4_B=887.6458700161318, k4=189.3352753717112,
        alpha2hat_2=9.53688205596335e-7, f_K_approx_Hz=986.0,
    ),
    'BSk24': dict(
        R_km=12.59053, I0=117.3934, J3=110681.7,
        B2=2.6752451120296045e-5, B4=3.216793731701858e-2,
        k4_B=1202.4295343343832, k4=259.60208135361084,
        alpha2hat_2=9.115487792154572e-7, f_K_approx_Hz=875.0,
    ),
    'DD2': dict(
        R_km=13.19777, I0=126.4794, J3=138615.3,
        B2=2.8056527999113037e-5, B4=3.962437927664024e-2,
        k4_B=1412.305173790665, k4=316.35366194225464,
        alpha2hat_2=8.873075006822464e-7, f_K_approx_Hz=835.0,
    ),
}


def freq_to_omega_km(f_Hz):
    """Convert spin frequency f [Hz] to geometric angular velocity Omega [km^-1]."""
    return 2.0 * math.pi * float(f_Hz) / RS.C_KM_S


def omega_km_to_freq(Om):
    return float(Om) * RS.C_KM_S / (2.0 * math.pi)


def run_all():
    t_start = time.time()
    grid = RS.KEHGrid(Ns=201, Nmu=25, Nl=14)

    eos_list = ['SLy4', 'BSk24', 'DD2']
    eos_objs = {name: EN.make_nuclear_eos(name) for name in eos_list}

    # Frequency schedules for constant-M = 1.4 M_sun sequences
    freq_sched_M = {
        'SLy4':  [0.0, 50.0, 100.0, 150.0, 190.0, 200.0, 300.0, 400.0, 500.0, 642.0, 716.0, 850.0, 950.0],
        'BSk24': [0.0, 50.0, 100.0, 150.0, 190.0, 200.0, 300.0, 400.0, 500.0, 642.0, 716.0, 800.0, 840.0],
        'DD2':   [0.0, 50.0, 100.0, 150.0, 190.0, 200.0, 300.0, 400.0, 500.0, 642.0, 716.0, 780.0, 810.0],
    }
    freq_sched_M0 = [0.0, 190.0, 400.0, 642.0, 716.0]

    # Store 642 Hz & 716 Hz star solutions for reuse in admix & validation
    sols_642 = {}
    sols_716 = {}
    sols_0 = {}

    # ------------------------------------------------------------------
    # 1. NON-PERTURBATIVE 2D SPIN CURVES (const M and const M0; tal & aether)
    # ------------------------------------------------------------------
    print("=== [1/4] Computing 2D non-perturbative spin curves (SLy4, BSk24, DD2) ===", flush=True)
    rapid_data = {'constant_M': {}, 'constant_M0': {}}
    csv_rows = []

    for name in eos_list:
        eos = eos_objs[name]
        rf = REF_1D[name]
        rapid_data['constant_M'][name] = []
        last = None
        for f_tgt in freq_sched_M[name]:
            sol = RS.solve_for_M_and_freq(eos, 1.4, f_tgt, grid=grid, init=last)
            last = sol
            if f_tgt == 0.0:
                sols_0[name] = sol
            if abs(f_tgt - 642.0) < 1e-6:
                sols_642[name] = sol
            if abs(f_tgt - 716.0) < 1e-6:
                sols_716[name] = sol

            # Use surface_fitted=True for f >= 300 Hz (oblate) and False for low spin (spherical cancellation),
            # and verify both agree to ~0.01-0.1% in validation below.
            use_sf = bool(f_tgt >= 300.0)
            r_tal = T2D.solve_tal_2d(sol, setn='b1', mode='tal', n_el_in=20, n_el_out=12, p_r=5, N_th=10, surface_fitted=use_sf)
            r_aet = T2D.solve_tal_2d(sol, setn='b1', mode='aether', n_el_in=20, n_el_out=12, p_r=5, N_th=10, surface_fitted=use_sf)

            Om = float(sol['Omega'])
            Om2 = Om * Om
            a2_o2 = rf['alpha2hat_2']
            a2_o4 = a2_o2 * (1.0 + rf['k4'] * Om2)
            B_over_Om2_o4 = rf['B2'] + rf['B4'] * Om2

            rec = dict(
                sequence='constant_M', eos=name,
                freq_Hz=float(sol['freq_Hz']), Omega_km=Om, Omega2_km2=Om2,
                M_Msun=float(sol['M']), M0_Msun=float(sol['M0']),
                R_eq_km=float(sol['R_eq']), R_p_over_R_eq=float(sol['R_p'] / sol['R_eq']),
                I_km3=float(sol['I']), J_km2=float(sol['J']),
                GRV2=float(sol['GRV2']), GRV3=float(sol['GRV3']),
                surface_fitted=use_sf,
                tal_B=float(r_tal['B']),
                tal_B_over_Om2=float(r_tal['B_over_Om2']),
                tal_alpha2hat=float(r_tal['alpha2hat']),
                tal_abs_alpha2hat=abs(float(r_tal['alpha2hat'])),
                tal_ratio_to_shao=abs(float(r_tal['alpha2hat'])) / SHAO_BOUND,
                tal_rel_diff_vs_O2=(abs(float(r_tal['alpha2hat'])) - a2_o2) / a2_o2 if f_tgt > 0 else 0.0,
                tal_rel_diff_vs_O4=(abs(float(r_tal['alpha2hat'])) - a2_o4) / a2_o4 if f_tgt > 0 else 0.0,
                aether_B=float(r_aet['B']),
                aether_B_over_Om2=float(r_aet['B_over_Om2']),
                aether_alpha2hat=float(r_aet['alpha2hat']),
                aether_abs_alpha2hat=abs(float(r_aet['alpha2hat'])),
                pert_O2_alpha2hat=a2_o2,
                pert_O4_alpha2hat=a2_o4,
                pert_O4_B_over_Om2=B_over_Om2_o4,
                pert_O4_B_ratio_dimless=abs(rf['k4_B']) * Om2,
                pert_O4_a2_ratio_dimless=abs(rf['k4']) * Om2,
                res0=float(r_tal['diag']['res0']),
                res_p0=float(r_tal['diag']['res_p0']),
                res_p9=float(r_tal['diag']['res_p9']),
            )
            rapid_data['constant_M'][name].append(rec)
            csv_rows.append(rec)
            print(f"  [const M] {name:5s} f={sol['freq_Hz']:5.1f} Hz Rp/Re={rec['R_p_over_R_eq']:.4f} "
                  f"B/Om2={rec['tal_B_over_Om2']:.5e} |a2hat|={rec['tal_abs_alpha2hat']:.4e} "
                  f"(aet={rec['aether_abs_alpha2hat']:.3e})", flush=True)

        # Constant baryon mass M0 sequence (matching non-rotating 1.4 M_sun star)
        M0_tgt = float(sols_0[name]['M0'])
        rapid_data['constant_M0'][name] = []
        last_m0 = sols_0[name]
        for f_tgt in freq_sched_M0:
            sol = sols_0[name] if f_tgt == 0.0 else RS.solve_for_M0_and_freq(eos, M0_tgt, f_tgt, grid=grid, init=last_m0)
            last_m0 = sol
            use_sf = bool(f_tgt >= 300.0)
            r_tal = T2D.solve_tal_2d(sol, setn='b1', mode='tal', n_el_in=20, n_el_out=12, p_r=5, N_th=10, surface_fitted=use_sf)
            Om = float(sol['Omega'])
            Om2 = Om * Om
            rec0 = dict(
                sequence='constant_M0', eos=name,
                freq_Hz=float(sol['freq_Hz']), Omega_km=Om, Omega2_km2=Om2,
                M_Msun=float(sol['M']), M0_Msun=float(sol['M0']),
                R_eq_km=float(sol['R_eq']), R_p_over_R_eq=float(sol['R_p'] / sol['R_eq']),
                I_km3=float(sol['I']), J_km2=float(sol['J']),
                GRV2=float(sol['GRV2']), GRV3=float(sol['GRV3']),
                surface_fitted=use_sf,
                tal_B=float(r_tal['B']),
                tal_B_over_Om2=float(r_tal['B_over_Om2']),
                tal_alpha2hat=float(r_tal['alpha2hat']),
                tal_abs_alpha2hat=abs(float(r_tal['alpha2hat'])),
                tal_ratio_to_shao=abs(float(r_tal['alpha2hat'])) / SHAO_BOUND,
            )
            rapid_data['constant_M0'][name].append(rec0)
            print(f"  [const M0] {name:5s} f={sol['freq_Hz']:5.1f} Hz M={sol['M']:.5f} "
                  f"|a2hat|={rec0['tal_abs_alpha2hat']:.4e}", flush=True)

    # ------------------------------------------------------------------
    # 2. 1D-VS-2D BENCHMARK & EXACT DIMENSIONLESS FREQUENCY SCALING
    # ------------------------------------------------------------------
    print("\n=== [2/4] 1D-vs-2D low-spin benchmark & dimensionless frequency scaling ===", flush=True)
    bench = {'eos': {}}
    for name in eos_list:
        rf = REF_1D[name]
        f_break_B = omega_km_to_freq(1.0 / math.sqrt(abs(rf['k4_B'])))
        f_break_a2 = omega_km_to_freq(1.0 / math.sqrt(abs(rf['k4'])))

        # Extract 2D values at 50, 100, 190, 642, 716 Hz from constant_M sequence
        by_f = {int(round(r['freq_Hz'])): r for r in rapid_data['constant_M'][name]}

        # Low-spin fixed-Hc 2D check at f ~ 60 Hz for clean I0 and B2 comparison
        eos = eos_objs[name]
        s_low = RS.solve_rotstar(eos, sols_0[name]['Hc'], r_ratio=0.9990, grid=grid, init=sols_0[name])
        r_low = T2D.solve_tal_2d(s_low, setn='b1', mode='tal', n_el_in=24, n_el_out=12, p_r=5, N_th=10, surface_fitted=False)

        freq_table = {}
        for f_eval in [190.0, 642.0, 716.0, rf['f_K_approx_Hz']]:
            Om_e = freq_to_omega_km(f_eval)
            Om2_e = Om_e * Om_e
            key_f = f"{int(round(f_eval))}Hz" if f_eval != rf['f_K_approx_Hz'] else "f_K"
            freq_table[key_f] = dict(
                freq_Hz=f_eval,
                Omega_km=Om_e,
                Omega2_km2=Om2_e,
                B4Om4_over_B2Om2=abs(rf['k4_B']) * Om2_e,
                k4_Om2=abs(rf['k4']) * Om2_e,
            )

        bench['eos'][name] = dict(
            ref_1d=rf,
            f_break_B_Hz=f_break_B,
            f_break_alpha2hat_Hz=f_break_a2,
            f_break_B_over_f_K=f_break_B / rf['f_K_approx_Hz'],
            low_spin_2d_fixed_Hc=dict(
                freq_Hz=float(s_low['freq_Hz']),
                I_2d=float(s_low['I']),
                I_1d=rf['I0'],
                I_rel_diff=(float(s_low['I']) - rf['I0']) / rf['I0'],
                B_over_Om2_2d=float(r_low['B_over_Om2']),
                B2_1d=rf['B2'],
                B2_rel_diff=(float(r_low['B_over_Om2']) - rf['B2']) / rf['B2'],
                alpha2hat_2d=abs(float(r_low['alpha2hat'])),
                alpha2hat_1d=rf['alpha2hat_2'],
                alpha2hat_rel_diff=(abs(float(r_low['alpha2hat'])) - rf['alpha2hat_2']) / rf['alpha2hat_2'],
            ),
            dimensionless_ratios_at_freqs=freq_table,
            pulsar_2d_summary={
                '190Hz': dict(
                    a2_2d=by_f[190]['tal_abs_alpha2hat'],
                    a2_O2=rf['alpha2hat_2'],
                    a2_O4=by_f[190]['pert_O4_alpha2hat'],
                    rel_vs_O2=by_f[190]['tal_rel_diff_vs_O2'],
                    rel_vs_O4=by_f[190]['tal_rel_diff_vs_O4'],
                    ratio_to_shao=by_f[190]['tal_ratio_to_shao'],
                ),
                '642Hz': dict(
                    a2_2d=by_f[642]['tal_abs_alpha2hat'],
                    a2_O2=rf['alpha2hat_2'],
                    a2_O4=by_f[642]['pert_O4_alpha2hat'],
                    rel_vs_O2=by_f[642]['tal_rel_diff_vs_O2'],
                    rel_vs_O4=by_f[642]['tal_rel_diff_vs_O4'],
                    ratio_to_shao=by_f[642]['tal_ratio_to_shao'],
                ),
                '716Hz': dict(
                    a2_2d=by_f[716]['tal_abs_alpha2hat'],
                    a2_O2=rf['alpha2hat_2'],
                    a2_O4=by_f[716]['pert_O4_alpha2hat'],
                    rel_vs_O2=by_f[716]['tal_rel_diff_vs_O2'],
                    rel_vs_O4=by_f[716]['tal_rel_diff_vs_O4'],
                    ratio_to_shao=by_f[716]['tal_ratio_to_shao'],
                ),
            },
        )
        print(f"  {name:5s}: B2_2d={r_low['B_over_Om2']:.6e} vs 1D={rf['B2']:.6e} "
              f"(rel={(r_low['B_over_Om2']-rf['B2'])/rf['B2']:+.3e}); "
              f"f_break_B={f_break_B:.1f} Hz (f_break/f_K={f_break_B/rf['f_K_approx_Hz']:.2f})", flush=True)

    # ------------------------------------------------------------------
    # 3. FINITE-SPIN ADMIX SCAN AT 642 Hz (SLy4, BSk24, DD2)
    # ------------------------------------------------------------------
    print("\n=== [3/4] Finite-spin admix scan at 642 Hz (PSR B1937+21) ===", flush=True)
    ab_vals = [0.0, 10.0, 30.0, 100.0, 227.0, 500.0, 1000.0, 3000.0, 10000.0]
    admix_data = {'freq_Hz': 642.0, 'set': 'b1', 'shao_bound': SHAO_BOUND, 'eos': {}}
    admix_csv_rows = []

    for name in eos_list:
        sol = sols_642[name]
        admix_data['eos'][name] = []
        for ab in ab_vals:
            mode_use = 'tal' if ab == 0.0 else 'admix'
            r = T2D.solve_tal_2d(sol, setn='b1', mode=mode_use, par=ab, n_el_in=20, n_el_out=12, p_r=5, N_th=10, surface_fitted=True)
            row = dict(
                eos=name, freq_Hz=float(sol['freq_Hz']), a_over_b=ab,
                c0=float(r['couplings']['c0']),
                fr=float(r['couplings']['fr']),
                kS=float(r['couplings']['kS']),
                kT=float(r['couplings']['kT']),
                B=float(r['B']),
                B_over_Om2=float(r['B_over_Om2']),
                alpha2hat=float(r['alpha2hat']),
                abs_alpha2hat=abs(float(r['alpha2hat'])),
                ratio_to_shao=abs(float(r['alpha2hat'])) / SHAO_BOUND,
                passes_shao=bool(abs(float(r['alpha2hat'])) <= SHAO_BOUND),
            )
            admix_data['eos'][name].append(row)
            admix_csv_rows.append(row)
        # Estimate crossing a/b where |alpha2hat| = SHAO_BOUND via log-linear interpolation
        rows_e = admix_data['eos'][name]
        ab_cross = None
        for i in range(len(rows_e) - 1):
            y0, y1 = rows_e[i]['abs_alpha2hat'], rows_e[i + 1]['abs_alpha2hat']
            if (y0 >= SHAO_BOUND >= y1) or (y0 <= SHAO_BOUND <= y1):
                x0, x1 = math.log10(max(rows_e[i]['a_over_b'], 1e-6)), math.log10(rows_e[i + 1]['a_over_b'])
                ly0, ly1, lyt = math.log10(y0), math.log10(y1), math.log10(SHAO_BOUND)
                ab_cross = 10.0 ** (x0 + (lyt - ly0) * (x1 - x0) / (ly1 - ly0))
                break
        admix_data['eos'][name + '_ab_crossing_shao'] = ab_cross
        print(f"  {name:5s} @ 642 Hz: a/b=0 -> {rows_e[0]['abs_alpha2hat']:.3e}, "
              f"a/b=227 -> {rows_e[4]['abs_alpha2hat']:.3e}, "
              f"a/b=1000 -> {rows_e[6]['abs_alpha2hat']:.3e}, "
              f"crossing a/b ~ {ab_cross:.1f}" if ab_cross else f"  {name:5s}: no crossing", flush=True)

    # ------------------------------------------------------------------
    # 4. PROACTIVE VALIDATION, NULL & CONVERGENCE BATTERY
    # ------------------------------------------------------------------
    print("\n=== [4/4] Validation, null tests & 2D mesh/grid convergence ===", flush=True)
    val = {}

    # 4a. Exact f=0 isotropy on all 3 EOSs
    val['isotropy_f0'] = {}
    for name in eos_list:
        r0 = T2D.solve_tal_2d(sols_0[name], setn='b1', mode='tal', n_el_in=20, n_el_out=12, p_r=5, N_th=10, surface_fitted=False)
        val['isotropy_f0'][name] = dict(B_at_f0=float(r0['B']), abs_B_at_f0=abs(float(r0['B'])))
        print(f"  [f=0 isotropy] {name:5s}: |B(0)| = {abs(r0['B']):.3e}", flush=True)

    # 4b. Null & c14=0 checks on SLy4 at 642 Hz
    s_sly_642 = sols_642['SLy4']
    r_c14_tal = T2D.solve_tal_2d(s_sly_642, setn='c14_0', mode='tal', n_el_in=20, n_el_out=12, p_r=5, N_th=10, surface_fitted=True)
    r_c14_aet = T2D.solve_tal_2d(s_sly_642, setn='c14_0', mode='aether', n_el_in=20, n_el_out=12, p_r=5, N_th=10, surface_fitted=True)
    val['null_and_c14_0_SLy4_642Hz'] = dict(
        c14_0_tal_B=float(r_c14_tal['B']),
        c14_0_tal_abs_alpha2hat=abs(float(r_c14_tal['alpha2hat'])),
        c14_0_aether_B=float(r_c14_aet['B']),
        c14_0_aether_abs_alpha2hat=abs(float(r_c14_aet['alpha2hat'])),
        ratio_c14_0_aether_to_b1_tal=abs(float(r_c14_aet['alpha2hat'])) / abs(float(rapid_data['constant_M']['SLy4'][9]['tal_alpha2hat'])),
    )
    print(f"  [c14=0 @ 642 Hz SLy4] tal |a2hat|={abs(r_c14_tal['alpha2hat']):.4e}, "
          f"aether |a2hat|={abs(r_c14_aet['alpha2hat']):.4e}", flush=True)

    # 4c. Independent coordinate-system cross-check (spherical vs surface-fitted) at 642 & 716 Hz
    val['coordinate_crosscheck'] = {}
    for name in eos_list:
        val['coordinate_crosscheck'][name] = {}
        for f_lbl, s_obj in [('642Hz', sols_642[name]), ('716Hz', sols_716[name])]:
            r_sp = T2D.solve_tal_2d(s_obj, setn='b1', mode='tal', n_el_in=20, n_el_out=12, p_r=5, N_th=10, surface_fitted=False)
            r_sf = T2D.solve_tal_2d(s_obj, setn='b1', mode='tal', n_el_in=20, n_el_out=12, p_r=5, N_th=10, surface_fitted=True)
            rel = abs(r_sp['alpha2hat'] - r_sf['alpha2hat']) / abs(r_sf['alpha2hat'])
            val['coordinate_crosscheck'][name][f_lbl] = dict(
                spherical_abs_alpha2hat=abs(float(r_sp['alpha2hat'])),
                surface_fitted_abs_alpha2hat=abs(float(r_sf['alpha2hat'])),
                rel_diff=float(rel),
            )
            print(f"  [coord check] {name:5s} {f_lbl}: sp={abs(r_sp['alpha2hat']):.6e} vs sf={abs(r_sf['alpha2hat']):.6e} (rel={rel:.3e})", flush=True)

    # 4d. 2D spectral-element mesh convergence at SLy4 642 Hz
    val['mesh_convergence_SLy4_642Hz'] = []
    for (n_in, n_out, pr, nth) in [(14, 10, 4, 8), (20, 12, 5, 10), (26, 14, 6, 12)]:
        rm = T2D.solve_tal_2d(s_sly_642, setn='b1', mode='tal', n_el_in=n_in, n_el_out=n_out, p_r=pr, N_th=nth, surface_fitted=True)
        val['mesh_convergence_SLy4_642Hz'].append(dict(
            n_el_in=n_in, n_el_out=n_out, p_r=pr, N_th=nth,
            n_r=int(rm['diag']['n_r']),
            B=float(rm['B']),
            B_over_Om2=float(rm['B_over_Om2']),
            abs_alpha2hat=abs(float(rm['alpha2hat'])),
            elapsed_s=float(rm['diag']['elapsed_s']),
        ))
        print(f"  [SEM conv] ({n_in},{n_out},p={pr},Nth={nth}): |a2hat|={abs(rm['alpha2hat']):.7e} (t={rm['diag']['elapsed_s']:.2f}s)", flush=True)

    # 4e. KEH background resolution convergence at SLy4 642 Hz
    val['keh_grid_convergence_SLy4_642Hz'] = []
    for Ns_v in [161, 201, 241]:
        g_v = RS.KEHGrid(Ns=Ns_v, Nmu=25, Nl=14)
        s_v = RS.solve_for_M_and_freq(eos_objs['SLy4'], 1.4, 642.0, grid=g_v)
        r_v = T2D.solve_tal_2d(s_v, setn='b1', mode='tal', n_el_in=20, n_el_out=12, p_r=5, N_th=10, surface_fitted=True)
        val['keh_grid_convergence_SLy4_642Hz'].append(dict(
            Ns=Ns_v, Nmu=25, Nl=14,
            R_eq_km=float(s_v['R_eq']), I_km3=float(s_v['I']),
            GRV2=float(s_v['GRV2']), GRV3=float(s_v['GRV3']),
            abs_alpha2hat=abs(float(r_v['alpha2hat'])),
        ))
        print(f"  [KEH conv] Ns={Ns_v}: R_eq={s_v['R_eq']:.5f} I={s_v['I']:.4f} |a2hat|={abs(r_v['alpha2hat']):.7e}", flush=True)

    val['total_elapsed_s'] = time.time() - t_start

    # Save all outputs
    with open(os.path.join(RES_DIR, 'tal_2d_rapid_rotation.json'), 'w') as f:
        json.dump(rapid_data, f, indent=2)

    with open(os.path.join(RES_DIR, 'tal_2d_rapid_rotation.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)

    with open(os.path.join(RES_DIR, 'tal_2d_benchmark_1d_2d.json'), 'w') as f:
        json.dump(bench, f, indent=2)

    with open(os.path.join(RES_DIR, 'tal_2d_admix_642Hz.json'), 'w') as f:
        json.dump(admix_data, f, indent=2)

    with open(os.path.join(RES_DIR, 'tal_2d_admix_642Hz.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(admix_csv_rows[0].keys()))
        w.writeheader()
        w.writerows(admix_csv_rows)

    with open(os.path.join(RES_DIR, 'tal_2d_validation.json'), 'w') as f:
        json.dump(val, f, indent=2)

    print(f"\nDONE in {val['total_elapsed_s']:.1f} s. All 6 Stage 2 result files written to {RES_DIR}", flush=True)


if __name__ == '__main__':
    run_all()
