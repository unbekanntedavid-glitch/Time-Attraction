#!/usr/bin/env python3
"""
Generate 4 publication-grade figures (300 DPI PNG + vector PDF) for the
2D rapid-rotation TAL neutron-star study from JSON outputs in results/.
"""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(CODE_DIR)
RES_DIR = os.path.join(ROOT_DIR, 'results')
FIG_DIR = os.path.join(ROOT_DIR, 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    'font.family': 'DejaVu Sans',
    'font.size': 9.5,
    'axes.titlesize': 10.5,
    'axes.labelsize': 9.5,
    'legend.fontsize': 8.2,
    'xtick.labelsize': 8.5,
    'ytick.labelsize': 8.5,
    'axes.grid': True,
    'grid.alpha': 0.25,
    'lines.linewidth': 1.8,
})

COLORS = {'SLy4': '#1f77b4', 'BSk24': '#d95f02', 'DD2': '#1b9e77'}
MARKERS = {'SLy4': 'o', 'BSk24': 's', 'DD2': '^'}
SHAO = 1.6e-9
C_KM_S = 299792.458


def load_json(name):
    with open(os.path.join(RES_DIR, name), 'r') as f:
        return json.load(f)


def save_fig(fig, stem):
    fig.savefig(os.path.join(FIG_DIR, stem + '.png'), dpi=300, bbox_inches='tight')
    fig.savefig(os.path.join(FIG_DIR, stem + '.pdf'), bbox_inches='tight')
    plt.close(fig)


def make_all():
    rapid = load_json('tal_2d_rapid_rotation.json')
    bench = load_json('tal_2d_benchmark_1d_2d.json')
    admix = load_json('tal_2d_admix_642Hz.json')
    val = load_json('tal_2d_validation.json')
    eos_list = ['SLy4', 'BSk24', 'DD2']

    # ------------------------------------------------------------------
    # FIG 1: 2D Rotating Relativistic Neutron-Star Backgrounds
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8))
    ax0, ax1, ax2 = axes
    for name in eos_list:
        rows = rapid['constant_M'][name]
        f = np.array([r['freq_Hz'] for r in rows])
        rp_re = np.array([r['R_p_over_R_eq'] for r in rows])
        I_M = np.array([r['I_km3'] for r in rows])
        grv2 = np.array([max(abs(r['GRV2']), 1e-10) for r in rows])
        grv3 = np.array([max(abs(r['GRV3']), 1e-10) for r in rows])

        ax0.plot(f, rp_re, color=COLORS[name], marker=MARKERS[name], ms=4.2, label=name)
        m_pos = f > 0
        ax1.plot(f[m_pos], I_M[m_pos], color=COLORS[name], marker=MARKERS[name], ms=4.2, label=f'{name} (const $M$)')

        rows0 = rapid['constant_M0'][name]
        f0 = np.array([r['freq_Hz'] for r in rows0 if r['freq_Hz'] > 0])
        I0 = np.array([r['I_km3'] for r in rows0 if r['freq_Hz'] > 0])
        ax1.plot(f0, I0, color=COLORS[name], ls='--', marker=MARKERS[name], ms=3.5, alpha=0.8, label=f'{name} (const $M_0$)')

        ax2.semilogy(f, grv2, color=COLORS[name], marker=MARKERS[name], ms=3.8, label=f'{name} |GRV2|')
        ax2.semilogy(f, grv3, color=COLORS[name], ls=':', lw=1.4, label=f'{name} |GRV3|')

    for ax in (ax0, ax1):
        for fp in (190, 642, 716):
            ax.axvline(fp, color='0.55', ls=':', lw=0.9)
    ax0.set_xlabel('Spin frequency $f$ [Hz]')
    ax0.set_ylabel(r'Axis ratio $R_p / R_{\mathrm{eq}}$')
    ax0.set_title(r'(a) 2D Oblateness ($M = 1.4\,M_\odot$)')
    ax0.legend(loc='lower left')

    ax1.set_xlabel('Spin frequency $f$ [Hz]')
    ax1.set_ylabel(r'Moment of inertia $I$ [$\mathrm{km}^3$]')
    ax1.set_title('(b) Centrifugal Expansion of $I(f)$')
    ax1.legend(loc='upper left', ncol=1, fontsize=7.3)

    ax2.set_xlabel('Spin frequency $f$ [Hz]')
    ax2.set_ylabel('Virial residual')
    ax2.set_title('(c) Relativistic Virial Checks')
    ax2.set_ylim(1e-7, 2e-2)
    ax2.legend(loc='lower right', ncol=2, fontsize=7.0)

    fig.tight_layout()
    save_fig(fig, 'fig1_rotstar_2d')

    # ------------------------------------------------------------------
    # FIG 2: B(Omega)/Omega^2 vs O(Omega^4) & Dimensionless Ratios
    # ------------------------------------------------------------------
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(11.2, 4.1))
    for name in eos_list:
        rows = [r for r in rapid['constant_M'][name] if r['freq_Hz'] > 0]
        f = np.array([r['freq_Hz'] for r in rows])
        B_om2 = np.array([r['tal_B_over_Om2'] for r in rows]) * 1e5
        B_o4 = np.array([r['pert_O4_B_over_Om2'] for r in rows]) * 1e5
        B2_1d = bench['eos'][name]['ref_1d']['B2'] * 1e5

        ax0.plot(f, B_om2, color=COLORS[name], marker=MARKERS[name], ms=4.5, label=f'{name} 2D exact (const $M$)')
        ax0.plot(f, B_o4, color=COLORS[name], ls='--', lw=1.3, alpha=0.85, label=rf'{name} 1D $O(\Omega^4)$ (fixed $H_c$)')
        ax0.axhline(B2_1d, color=COLORS[name], ls=':', lw=1.0, alpha=0.6)

        rf = bench['eos'][name]['ref_1d']
        f_grid = np.linspace(50.0, 1700.0, 300)
        Om2_g = (2.0 * math.pi * f_grid / C_KM_S) ** 2
        ax1.semilogy(f_grid, abs(rf['k4_B']) * Om2_g, color=COLORS[name], label=rf'{name} $|B_4\Omega^4 / B_2\Omega^2|$')
        ax1.semilogy(f_grid, abs(rf['k4']) * Om2_g, color=COLORS[name], ls='--', lw=1.3, label=rf'{name} $|k_4\Omega^2|$')
        fb = bench['eos'][name]['f_break_B_Hz']
        ax1.plot([fb], [1.0], color=COLORS[name], marker='*', ms=8.5)

    for fp in (190, 642, 716):
        ax0.axvline(fp, color='0.55', ls=':', lw=0.9)
        ax1.axvline(fp, color='0.55', ls=':', lw=0.9)
    ax1.axhline(1.0, color='k', ls='-.', lw=1.0, label=r'Unity ($f_{\mathrm{break}}$)')
    ax0.set_xlabel('Spin frequency $f$ [Hz]')
    ax0.set_ylabel(r'$B(\Omega) / \Omega^2$ [$10^{-5}\,\mathrm{km}^2$]')
    ax0.set_title(r'(a) Non-Perturbative 2D $B(\Omega)/\Omega^2$ vs 1D Expansions')
    ax0.legend(loc='upper left', fontsize=7.2, ncol=1)

    ax1.set_xlabel('Spin frequency $f$ [Hz]')
    ax1.set_ylabel(r'Dimensionless $O(\Omega^4)$ ratio')
    ax1.set_title(r'(b) Frequency-Dependent Perturbative Ratios ($f_{\mathrm{break}} > f_K$)')
    ax1.set_ylim(1e-3, 3.0)
    ax1.set_xlim(50, 1700)
    ax1.legend(loc='lower right', fontsize=7.2, ncol=1)

    fig.tight_layout()
    save_fig(fig, 'fig2_1d_2d_benchmark')

    # ------------------------------------------------------------------
    # FIG 3: Exact 2D Non-Perturbative |alpha2hat(Omega)| Across Spin
    # ------------------------------------------------------------------
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(11.4, 4.1))
    for name in eos_list:
        rows = [r for r in rapid['constant_M'][name] if r['freq_Hz'] > 0]
        f = np.array([r['freq_Hz'] for r in rows])
        a2_2d = np.array([r['tal_abs_alpha2hat'] for r in rows])
        a2_o4 = np.array([r['pert_O4_alpha2hat'] for r in rows])
        a2_aet = np.array([r['aether_abs_alpha2hat'] for r in rows])
        a2_o2 = bench['eos'][name]['ref_1d']['alpha2hat_2']

        ax0.plot(f, a2_2d * 1e7, color=COLORS[name], marker=MARKERS[name], ms=4.5, label=f'{name} 2D (const $M$)')
        ax0.plot(f, a2_o4 * 1e7, color=COLORS[name], ls='--', lw=1.2, alpha=0.8, label=rf'{name} 1D $O(\Omega^4)$')
        ax0.axhline(a2_o2 * 1e7, color=COLORS[name], ls=':', lw=1.0, alpha=0.6)

        rows0 = [r for r in rapid['constant_M0'][name] if r['freq_Hz'] > 0]
        f0 = np.array([r['freq_Hz'] for r in rows0])
        a2_m0 = np.array([r['tal_abs_alpha2hat'] for r in rows0])
        ax0.plot(f0, a2_m0 * 1e7, color=COLORS[name], marker='x', ms=5.5, ls='none', label=f'{name} 2D (const $M_0$)')

        ax1.semilogy(f, a2_2d, color=COLORS[name], marker=MARKERS[name], ms=4.2, label=f'{name} TAL (b1)')
        ax1.semilogy(f, a2_aet, color=COLORS[name], ls='--', marker=MARKERS[name], ms=3.2, alpha=0.75, label=f'{name} aether ($x=0$)')

    for fp in (190, 642, 716):
        ax0.axvline(fp, color='0.55', ls=':', lw=0.9)
        ax1.axvline(fp, color='0.55', ls=':', lw=0.9)
    ax1.axhline(SHAO, color='crimson', ls='-', lw=1.8, label=r'Shao et al. (2013): $1.6\times 10^{-9}$')
    ax1.axhspan(1e-11, SHAO, color='crimson', alpha=0.07)

    ax0.set_xlabel('Spin frequency $f$ [Hz]')
    ax0.set_ylabel(r'$|\hat{\alpha}_2(\Omega)|$ [$10^{-7}$]')
    ax0.set_title(r'(a) Centrifugal Cancellation in $|\hat{\alpha}_2(\Omega)|$ (Linear Zoom)')
    ax0.set_ylim(8.6, 10.4)
    ax0.legend(loc='upper left', fontsize=6.9, ncol=2)

    ax1.set_xlabel('Spin frequency $f$ [Hz]')
    ax1.set_ylabel(r'$|\hat{\alpha}_2(\Omega)|$')
    ax1.set_title('(b) Pure TAL vs Pure Aether & Pulsar Bound')
    ax1.set_ylim(5e-11, 3e-6)
    ax1.legend(loc='center right', fontsize=7.3)

    fig.tight_layout()
    save_fig(fig, 'fig3_nonperturbative_spin')

    # ------------------------------------------------------------------
    # FIG 4: Finite-Spin Admix Scan at 642 Hz & Validation Summary
    # ------------------------------------------------------------------
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(11.4, 4.1))
    for name in eos_list:
        rows = admix['eos'][name]
        ab = np.array([max(r['a_over_b'], 0.3) for r in rows])
        y = np.array([r['abs_alpha2hat'] for r in rows])
        ab_c = admix['eos'][name + '_ab_crossing_shao']
        ax0.loglog(ab, y, color=COLORS[name], marker=MARKERS[name], ms=4.5, label=rf'{name} ($a/b_\times\approx {ab_c:.1f}$)')
    ax0.axhline(SHAO, color='crimson', ls='--', lw=1.6, label=r'Shao et al. (2013): $1.6\times 10^{-9}$')
    ax0.axhspan(1e-11, SHAO, color='crimson', alpha=0.07)
    ax0.set_xlabel('Admixture parameter $a/b$ (pure TAL plotted at $0.3$)')
    ax0.set_ylabel(r'$|\hat{\alpha}_2(642\,\mathrm{Hz}; a/b)|$')
    ax0.set_title('(a) Finite-Spin Admix Scan at 642 Hz (PSR B1937+21)')
    ax0.set_ylim(5e-12, 3e-6)
    ax0.legend(loc='lower left', fontsize=8.0)

    # Panel (b): Validation & convergence metrics
    cc = val['coordinate_crosscheck']
    sem = val['mesh_convergence_SLy4_642Hz']
    keh = val['keh_grid_convergence_SLy4_642Hz']
    labels = [
        'f=0 isotropy\nmax |B(0)|',
        'Coord check\nDD2 716 Hz',
        'Coord check\nSLy4 716 Hz',
        'Coord check\nSLy4 642 Hz',
        'Coord check\nBSk24 642 Hz',
        'SEM mesh\nmed vs fine',
        'KEH Ns\n201 vs 241',
    ]
    vals = [
        max(v['abs_B_at_f0'] for v in val['isotropy_f0'].values()),
        cc['DD2']['716Hz']['rel_diff'],
        cc['SLy4']['716Hz']['rel_diff'],
        cc['SLy4']['642Hz']['rel_diff'],
        cc['BSk24']['642Hz']['rel_diff'],
        abs(sem[1]['abs_alpha2hat'] - sem[2]['abs_alpha2hat']) / sem[2]['abs_alpha2hat'],
        abs(keh[1]['abs_alpha2hat'] - keh[2]['abs_alpha2hat']) / keh[2]['abs_alpha2hat'],
    ]
    y_pos = np.arange(len(labels))
    bar_colors = ['#2ca02c', '#1f77b4', '#1f77b4', '#1f77b4', '#1f77b4', '#d95f02', '#9467bd']
    ax1.barh(y_pos, vals, color=bar_colors, alpha=0.85)
    ax1.set_xscale('log')
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=8.0)
    ax1.invert_yaxis()
    ax1.set_xlabel('Absolute residual (isotropy) or relative difference')
    ax1.set_title('(b) 2D Solver Validation & Convergence Summary')
    ax1.set_xlim(1e-18, 1e-1)
    for i, v in enumerate(vals):
        ax1.text(v * 1.4, i, f'{v:.2e}', va='center', fontsize=7.6)

    fig.tight_layout()
    save_fig(fig, 'fig4_admix_and_validation')
    print("Generated 4 figures (PNG + PDF) in", FIG_DIR)


if __name__ == '__main__':
    make_all()
