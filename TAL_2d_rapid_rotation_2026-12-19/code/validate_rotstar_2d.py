#!/usr/bin/env python3
"""validate_rotstar_2d.py — Stage 1 validation & equilibrium sequences for the 2D relativistic rotating NS solver.

Validates:
  1. Omega -> 0 limit vs 1D TOV (M, R agreement < 1e-4) on SLy4, BSk24, DD2 at 1.4 M_sun.
  2. Slow-rotation limit (50-100 Hz) vs 1D Hartle-Thorne (I, J3, R_p/R_eq).
  3. GRV2 & GRV3 virial identities from 0 Hz up to ~0.95 f_K (< 1e-4).
  4. 2D resolution convergence across (Ns, Nmu, Nl) at f = 642 Hz.
  5. Equilibrium sequences (constant M = 1.4 M_sun and constant M0) for SLy4, BSk24, DD2.

Outputs:
  - results/rotstar_2d_validation.json
  - results/rotstar_2d_sequences.json
  - results/rotstar_2d_sequences.csv
(c) 2026 David Szabolcsi (ORCID: 0009-0005-6300-074X) · License: CC BY-NC 4.0 International — Commercial use only with the author's permission.
"""
import os
import sys
import csv
import json
import time
import math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import eos_nuclear as EN
import rotstar_2d as RS

# 1D reference values from TAL nuclear-EOS study (10.5281/zenodo.25411391, branch_a_o4_nuclear.json)
REF_1D = {
    'SLy4':  dict(M=1.4, R=11.70123819480701, I=101.40777437129009, J3=70814.12298451833),
    'BSk24': dict(M=1.4, R=12.59052993908825, I=117.39340629662638, J3=110681.71074541283),
    'DD2':   dict(M=1.4, R=13.19776986807975, I=126.47939376522570, J3=138615.27753604844),
}


def find_kepler_limit(eos, M_target, grid, init_sol):
    """Find approximate Kepler mass-shedding frequency f_K for constant M_target by decreasing r_ratio
    until the equatorial shedding condition Omega_eq >= Omega_K (where dH/ds|_{eq} -> 0) is reached."""
    # Compute orbital Kepler frequency at equator: v_K from geodesic condition on equator
    def shedding_margin(sol):
        ieq = (grid.Ns - 1) // 2
        # Equatorial radial derivative of H just inside the surface (s = 0.5):
        # Shedding occurs when (dH/ds)|_{s=0.5^-, mu=0} -> 0!
        # Also compute exact equatorial Kepler velocity v_K (CST 1992 Eq. 29):
        nu_s = (grid.Ds @ sol['nu'])[ieq, 0]
        bet_s = (grid.Ds @ sol['bet'])[ieq, 0]
        om_s = (grid.Ds @ sol['om_hat'])[ieq, 0]
        # Convert to rhat derivatives at rhat = 1 (s = 0.5 => (1-s)^2 = 0.25):
        nu_r = 0.25 * nu_s
        bet_r = 0.25 * bet_s
        om_r = 0.25 * om_s
        rho_e = sol['rho'][ieq, 0]
        # Exact geodesic circular-orbit velocity v_K at equator rhat=1:
        # (1 + bet_r) v_K^2 - e^{-rho_e} om_r v_K - nu_r = 0
        a = 1.0 + bet_r
        b = -math.exp(-rho_e) * om_r
        c = -nu_r
        disc = b * b - 4.0 * a * c
        v_K = (-b + math.sqrt(max(0.0, disc))) / (2.0 * a)
        Om_K_hat = sol['om_hat'][ieq, 0] + math.exp(rho_e) * v_K
        f_K_loc = (Om_K_hat / sol['r_e']) * RS.C_KM_S / (2.0 * math.pi)
        return f_K_loc - sol['freq_Hz'], f_K_loc

    # March down in r_ratio at constant M_target
    last = init_sol
    best_f = last['freq_Hz']
    f_K_est = best_f
    for rr in np.linspace(last['r_ratio'] - 0.03, 0.52, 20):
        try:
            # 1D root-find in Hc for M = M_target at fixed r_ratio
            from scipy.optimize import brentq
            state = {'last': last}
            def rM(Hc):
                s_ = RS.solve_rotstar(eos, Hc, r_ratio=float(rr), grid=grid, tol=1e-9, init=state['last'])
                state['last'] = s_
                return s_['M'] - M_target
            Hc0 = last['Hc']
            Hc_sol = brentq(rM, max(0.06, Hc0 * 0.75), min(0.65, Hc0 * 1.25), xtol=1e-7)
            sol = RS.solve_rotstar(eos, Hc_sol, r_ratio=float(rr), grid=grid, tol=1e-10, init=state['last'])
            margin, f_K_loc = shedding_margin(sol)
            last = sol
            best_f = sol['freq_Hz']
            f_K_est = f_K_loc
            if margin <= 15.0:
                break
        except Exception:
            break
    return best_f, f_K_est, last


def main():
    t0 = time.time()
    os.makedirs(os.path.join(ROOT, 'results'), exist_ok=True)
    grid = RS.KEHGrid(Ns=161, Nmu=25, Nl=14)
    eos_names = ['SLy4', 'BSk24', 'DD2']

    val_out = {
        'grid': dict(Ns=161, Nmu=25, Nl=14),
        'tov_limit': {},
        'slow_rotation_ht': {},
        'resolution_convergence_SLy4_642Hz': [],
        'kepler_limits': {},
        'virial_summary': {},
    }
    seq_rows = []
    seq_json = {'constant_M': {}, 'constant_M0': {}}

    # 1. TOV limit, slow-rotation HT comparison, Kepler limits, and sequences for SLy4, BSk24, DD2
    base_freqs = [0.0, 50.0, 100.0, 150.0, 200.0, 300.0, 400.0, 500.0, 642.0, 716.0]

    for ename in eos_names:
        print(f"\n=== EOS: {ename} (1.4 M_sun) ===", flush=True)
        eos = EN.make_nuclear_eos(ename)
        ref = REF_1D[ename]

        # Non-rotating star (f = 0)
        s0 = RS.solve_for_M_and_freq(eos, 1.4, 0.0, grid=grid)
        R_rel = abs(s0['R_eq'] - ref['R']) / ref['R']
        val_out['tov_limit'][ename] = dict(
            M_2d=s0['M'], R_2d=s0['R_eq'], R_1d=ref['R'], R_rel_err=R_rel,
            M0_2d=s0['M0'], M_komar_asymp_diff=s0['M_rel_diff'],
            GRV2=s0['GRV2'], GRV3=s0['GRV3'],
        )
        print(f"  TOV: R_2d={s0['R_eq']:.5f} vs R_1d={ref['R']:.5f} (rel={R_rel:.2e}) GRV2={s0['GRV2']:.2e} GRV3={s0['GRV3']:.2e}")

        # Constant gravitational mass sequence M = 1.4 M_sun
        cm_list = []
        last = s0
        for f in base_freqs:
            sol = s0 if f == 0.0 else RS.solve_for_M_and_freq(eos, 1.4, f, grid=grid, init=last)
            last = sol
            row = dict(
                eos=ename, seq='const_M', freq_Hz=sol['freq_Hz'], Omega=sol['Omega'],
                M=sol['M'], M0=sol['M0'], R_eq=sol['R_eq'], R_p=sol['R_p'],
                R_p_over_R_eq=sol['R_p'] / sol['R_eq'], r_ratio=sol['r_ratio'],
                Hc=sol['Hc'], I=sol['I'], J=sol['J'], T_over_W=sol['T_over_W'],
                M_rel_diff=sol['M_rel_diff'], J_rel_diff=sol['J_rel_diff'],
                GRV2=sol['GRV2'], GRV3=sol['GRV3'],
            )
            cm_list.append(row)
            seq_rows.append(row)
            print(f"  [const_M] f={f:6.1f} Hz: R_eq={sol['R_eq']:.4f} Rp/Re={sol['R_p']/sol['R_eq']:.4f} I={sol['I']:.3f} GRV2={sol['GRV2']:.2e} GRV3={sol['GRV3']:.2e}")

        # Near-Kepler limit
        f_max, f_K_est, sK = find_kepler_limit(eos, 1.4, grid, last)
        f_95 = 0.95 * f_K_est
        if f_95 > 730.0:
            try:
                s95 = RS.solve_for_M_and_freq(eos, 1.4, f_95, grid=grid, init=last)
                row95 = dict(
                    eos=ename, seq='const_M', freq_Hz=s95['freq_Hz'], Omega=s95['Omega'],
                    M=s95['M'], M0=s95['M0'], R_eq=s95['R_eq'], R_p=s95['R_p'],
                    R_p_over_R_eq=s95['R_p'] / s95['R_eq'], r_ratio=s95['r_ratio'],
                    Hc=s95['Hc'], I=s95['I'], J=s95['J'], T_over_W=s95['T_over_W'],
                    M_rel_diff=s95['M_rel_diff'], J_rel_diff=s95['J_rel_diff'],
                    GRV2=s95['GRV2'], GRV3=s95['GRV3'],
                )
                cm_list.append(row95)
                seq_rows.append(row95)
                print(f"  [const_M] f={s95['freq_Hz']:6.1f} Hz (~0.95 f_K): R_eq={s95['R_eq']:.4f} Rp/Re={s95['R_p']/s95['R_eq']:.4f} I={s95['I']:.3f} GRV2={s95['GRV2']:.2e} GRV3={s95['GRV3']:.2e}")
            except Exception as exc:
                print(f"  [note] 0.95 f_K solve skipped: {exc}")

        val_out['kepler_limits'][ename] = dict(
            f_K_est_Hz=f_K_est, f_max_solved_Hz=f_max,
            R_eq_at_fmax=sK['R_eq'], Rp_over_Req_at_fmax=sK['R_p'] / sK['R_eq'],
            GRV2_at_fmax=sK['GRV2'], GRV3_at_fmax=sK['GRV3'],
        )
        seq_json['constant_M'][ename] = cm_list

        # Slow-rotation Hartle-Thorne comparison using f = 50, 100 Hz
        r50 = cm_list[1]; r100 = cm_list[2]
        # Extrapolate I(Omega) = I0 + J3_constM * Omega^2 to Omega -> 0
        Om50 = r50['Omega']; Om100 = r100['Omega']
        I0_ext = (r50['I'] * Om100**2 - r100['I'] * Om50**2) / (Om100**2 - Om50**2)
        J3_est = (r100['I'] - r50['I']) / (Om100**2 - Om50**2)
        I_rel = abs(I0_ext - ref['I']) / ref['I']
        val_out['slow_rotation_ht'][ename] = dict(
            I_50Hz=r50['I'], I_100Hz=r100['I'],
            I0_2d_extrap=I0_ext, I0_1d_HT=ref['I'], I0_rel_err=I_rel,
            J3_2d_constM=J3_est, J3_1d_HT_constM=ref['J3'],
            J3_rel_diff=abs(J3_est - ref['J3']) / ref['J3'],
        )
        print(f"  HT check: I0_2d={I0_ext:.4f} vs I0_1d={ref['I']:.4f} (rel={I_rel:.2e}); J3_2d={J3_est:.1f} vs J3_1d={ref['J3']:.1f}")

        # Constant baryon mass sequence M0 = M0(1.4 M_sun, f=0)
        M0_target = s0['M0']
        cm0_list = []
        last0 = s0
        for f in [0.0, 100.0, 300.0, 500.0, 642.0, 716.0]:
            sol = s0 if f == 0.0 else RS.solve_for_M0_and_freq(eos, M0_target, f, grid=grid, init=last0)
            last0 = sol
            row = dict(
                eos=ename, seq='const_M0', freq_Hz=sol['freq_Hz'], Omega=sol['Omega'],
                M=sol['M'], M0=sol['M0'], R_eq=sol['R_eq'], R_p=sol['R_p'],
                R_p_over_R_eq=sol['R_p'] / sol['R_eq'], r_ratio=sol['r_ratio'],
                Hc=sol['Hc'], I=sol['I'], J=sol['J'], T_over_W=sol['T_over_W'],
                M_rel_diff=sol['M_rel_diff'], J_rel_diff=sol['J_rel_diff'],
                GRV2=sol['GRV2'], GRV3=sol['GRV3'],
            )
            cm0_list.append(row)
            seq_rows.append(row)
        seq_json['constant_M0'][ename] = cm0_list

    # 2. 2D Resolution convergence at SLy4 1.4 M_sun, f = 642 Hz
    print("\n=== 2D Resolution Convergence (SLy4, 1.4 M_sun, 642 Hz) ===", flush=True)
    eos_sly = EN.make_nuclear_eos('SLy4')
    for Ns, Nmu, Nl in [(81, 15, 8), (121, 19, 10), (161, 25, 14), (241, 31, 18)]:
        g_ = RS.KEHGrid(Ns=Ns, Nmu=Nmu, Nl=Nl)
        sol = RS.solve_for_M_and_freq(eos_sly, 1.4, 642.0, grid=g_)
        entry = dict(
            Ns=Ns, Nmu=Nmu, Nl=Nl,
            R_eq=sol['R_eq'], R_p_over_R_eq=sol['R_p'] / sol['R_eq'],
            I=sol['I'], M0=sol['M0'], GRV2=sol['GRV2'], GRV3=sol['GRV3'],
            M_rel_diff=sol['M_rel_diff'], J_rel_diff=sol['J_rel_diff'],
        )
        val_out['resolution_convergence_SLy4_642Hz'].append(entry)
        print(f"  ({Ns:3d}, {Nmu:2d}, {Nl:2d}): R_eq={sol['R_eq']:.6f} I={sol['I']:.5f} GRV2={sol['GRV2']:.2e} GRV3={sol['GRV3']:.2e}")

    # Virial summary across all sequence points
    max_grv2 = max(r['GRV2'] for r in seq_rows)
    max_grv3 = max(r['GRV3'] for r in seq_rows)
    val_out['virial_summary'] = dict(
        n_models=len(seq_rows),
        max_GRV2=max_grv2,
        max_GRV3=max_grv3,
        all_below_1e4=(max_grv2 < 1e-4 and max_grv3 < 1e-4),
        elapsed_s=time.time() - t0,
    )

    with open(os.path.join(ROOT, 'results', 'rotstar_2d_validation.json'), 'w') as fp:
        json.dump(val_out, fp, indent=2)
    with open(os.path.join(ROOT, 'results', 'rotstar_2d_sequences.json'), 'w') as fp:
        json.dump(seq_json, fp, indent=2)
    with open(os.path.join(ROOT, 'results', 'rotstar_2d_sequences.csv'), 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=list(seq_rows[0].keys()))
        w.writeheader()
        w.writerows(seq_rows)

    print(f"\nStage 1 validation done in {time.time()-t0:.1f}s: max_GRV2={max_grv2:.2e}, max_GRV3={max_grv3:.2e}")


if __name__ == '__main__':
    main()
