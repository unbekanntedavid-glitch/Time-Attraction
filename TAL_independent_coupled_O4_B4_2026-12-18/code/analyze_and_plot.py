"""analyze_and_plot.py
Reads results/battery_results.json and results/o4_route3_reference.json,
produces comparison CSV/JSON tables and bilingual EN + HU figures (300 DPI).
"""
import os, sys, json, csv, math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

def rel_pct(a, b):
    if b is None or abs(b) < 1e-30:
        return float('nan')
    return 100.0 * (a - b) / b

def main():
    res = json.load(open(os.path.join(ROOT, 'results', 'battery_results.json')))
    ref = json.load(open(os.path.join(ROOT, 'results', 'o4_route3_reference.json')))

    # Build structured comparison rows
    bench_keys = ['bench_SLy_1.4', 'bench_APR4_1.4', 'bench_H4_1.4', 'bench_MPA1_1.4',
                  'bench_H4_2.0', 'bench_H4_1.27', 'bench_SLy_1.4_old']
    admix_keys = ['admix_10_SLy_1.4', 'admix_100_SLy_1.4', 'admix_227_SLy_1.4',
                  'admix_500_SLy_1.4', 'admix_1000_SLy_1.4', 'admix_3000_SLy_1.4', 'admix_10000_SLy_1.4']

    rows = []
    print("=== BENCHMARK & H4 1.27 CROSS-CHECK (ind vs o4_route3) ===")
    print(f"{'Case':20s} {'B2_rel%':>9s} {'B4_sm_rel%':>11s} {'B4_dl_rel%':>11s} {'B4_ind':>13s} {'B4_ref':>13s} {'B4_rel%':>9s} {'k4_ind':>10s} {'k4_ref':>10s} {'k4_rel%':>9s}")
    for k in bench_keys + admix_keys:
        if k not in res or k not in ref:
            continue
        a = res[k]; b = ref[k]
        row = dict(
            case=k, eos=a['eos'], M=a['M'], mode=a['mode'], par=a['par'],
            B2_ind=a['B2'], B2_ref=b['B2'], B2_rel_pct=rel_pct(a['B2'], b['B2']),
            B4_sm_ind=a['B4_smooth'], B4_sm_ref=b['B4_smooth'], B4_sm_rel_pct=rel_pct(a['B4_smooth'], b['B4_smooth']),
            B4_dl_ind=a['B4_delta'], B4_dl_ref=b['B4_delta'], B4_dl_rel_pct=rel_pct(a['B4_delta'], b['B4_delta']),
            B4_ind=a['B4'], B4_ref=b['B4'], B4_rel_pct=rel_pct(a['B4'], b['B4']),
            k4_ind=a['k4'], k4_ref=b['k4'], k4_rel_pct=rel_pct(a['k4'], b['k4']),
            qerr_a3=a['diag']['qerr_a3'], dlam_a3=a['diag']['dlam_a3'],
            dlam_b0=a['diag']['dlam_b0'], dlam_b90=a['diag']['dlam_b90'],
        )
        rows.append(row)
        print(f"{k:20s} {row['B2_rel_pct']:+9.4f} {row['B4_sm_rel_pct']:+11.4f} {row['B4_dl_rel_pct']:+11.4f} "
              f"{a['B4']:+13.5e} {b['B4']:+13.5e} {row['B4_rel_pct']:+9.4f} "
              f"{a['k4']:+10.4f} {b['k4']:+10.4f} {row['k4_rel_pct']:+9.4f}")

    # Save CSV
    csv_path = os.path.join(ROOT, 'results', 'crosscheck_table.csv')
    with open(csv_path, 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {csv_path} ({len(rows)} rows)")

    # Print Null Tests & Convergence
    print("\n=== NULL TESTS ===")
    for k in ('null_c14_0_aether', 'null_c14_0_tal', 'aether_SLy_1.4_r200', 'aether_SLy_1.4_r800', 'null_l0_SLy_1.4'):
        if k in res:
            a = res[k]
            print(f"{k:22s} B2={a['B2']:+.6e} B4={a['B4']:+.6e} B4/c2={a['B4']/4e-6:+.6e} k4={a['k4']:+.4f}")

    print("\n=== CONVERGENCE (SLy 1.4 b1 tal) ===")
    for k in ('conv_SLy_NR1000', 'bench_SLy_1.4', 'conv_SLy_NR3000', 'bench_SLy_1.4_r400', 'bench_SLy_1.4_r800'):
        if k in res:
            a = res[k]
            g = a['grid']
            print(f"{k:22s} rresp={g['rresp']:5.0f} NR={g['NR_resp']:4d} B2={a['B2']:+.8e} B4={a['B4']:+.8e} k4={a['k4']:+.5f}")

    # Generate EN and HU figures
    for lang in ('en', 'hu'):
        fdir = os.path.join(ROOT, 'figures', lang)
        os.makedirs(fdir, exist_ok=True)
        is_hu = (lang == 'hu')

        # --- Fig 1: Benchmark & H4 1.27 Cross-check ---
        b_rows = [r for r in rows if r['case'] in bench_keys]
        labels = [r['case'].replace('bench_', '').replace('_', ' ') for r in b_rows]
        x_idx = np.arange(len(b_rows))
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.5, 6.8), sharex=True, gridspec_kw={'height_ratios': [1.3, 1.0]})
        ax1.bar(x_idx - 0.18, [r['k4_ind'] for r in b_rows], 0.35, label='Független HS kód' if is_hu else 'Independent HS code', color='#1f77b4')
        ax1.bar(x_idx + 0.18, [r['k4_ref'] for r in b_rows], 0.35, label='o4_route3 (B-spline)', color='#ff7f0e', alpha=0.85)
        ax1.axhline(0, color='k', lw=0.7)
        ax1.set_ylabel(r'$k_4\;[\mathrm{km}^2]$')
        ax1.set_title('TAL-csatolt O(Ω⁴) keresztellenőrzés: benchmark csillagok és H4 1,27' if is_hu
                      else 'TAL-coupled O(Ω⁴) cross-check: benchmark stars and H4 1.27')
        ax1.legend(loc='best', frameon=True)
        ax1.grid(axis='y', alpha=0.3)

        ax2.bar(x_idx - 0.18, [r['B4_rel_pct'] for r in b_rows], 0.35, label=r'$\Delta B_4 / B_4$ (%)', color='#2ca02c')
        ax2.bar(x_idx + 0.18, [r['k4_rel_pct'] for r in b_rows], 0.35, label=r'$\Delta k_4 / k_4$ (%)', color='#d62728')
        ax2.axhline(0, color='k', lw=0.7)
        ax2.set_ylabel('Relatív eltérés (%)' if is_hu else 'Relative difference (%)')
        ax2.set_xticks(x_idx)
        ax2.set_xticklabels(labels, rotation=20, ha='right')
        ax2.legend(loc='best', frameon=True)
        ax2.grid(axis='y', alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(fdir, 'fig1_benchmark_crosscheck.png'), dpi=300)
        plt.close(fig)

        # --- Fig 2: Rescue-grid admixture on SLy 1.4 ---
        a_rows = [r for r in rows if r['case'] in admix_keys]
        a_rows.sort(key=lambda r: r['par'])
        abs_v = [r['par'] for r in a_rows]
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.5, 6.8), sharex=True, gridspec_kw={'height_ratios': [1.3, 1.0]})
        ax1.plot(abs_v, [r['B4_ind'] for r in a_rows], 'o-', lw=1.8, ms=6, label=r'$B_4$ (független)' if is_hu else r'$B_4$ (independent)', color='#1f77b4')
        ax1.plot(abs_v, [r['B4_ref'] for r in a_rows], 's--', lw=1.4, ms=5, label=r'$B_4$ (o4\_route3)', color='#ff7f0e')
        ax1.axhline(0, color='k', lw=0.7)
        ax1.set_xscale('log')
        ax1.set_yscale('symlog', linthresh=1e-7)
        ax1.set_ylabel(r'$B_4\;[\mathrm{km}^5]$')
        ax1.set_title('Mentőrács (SLy 1,4 keverési sor, a/b = 10 – 10⁴): független vs. o4_route3' if is_hu
                      else 'Rescue grid (SLy 1.4 admixture sequence, a/b = 10 – 10⁴): independent vs. o4_route3')
        ax1.legend(loc='best', frameon=True)
        ax1.grid(True, alpha=0.3)

        ax2.plot(abs_v, [r['B4_rel_pct'] for r in a_rows], 'o-', lw=1.6, ms=6, label=r'$\Delta B_4 / B_4$ (%)', color='#2ca02c')
        ax2.plot(abs_v, [r['k4_rel_pct'] for r in a_rows], 's--', lw=1.4, ms=5, label=r'$\Delta k_4 / k_4$ (%)', color='#d62728')
        ax2.axhline(0, color='k', lw=0.7)
        ax2.set_xscale('log')
        ax2.set_xlabel('Keverési arány $a/b$' if is_hu else 'Admixture ratio $a/b$')
        ax2.set_ylabel('Relatív eltérés (%)' if is_hu else 'Relative difference (%)')
        ax2.legend(loc='best', frameon=True)
        ax2.grid(True, alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(fdir, 'fig2_rescue_admix.png'), dpi=300)
        plt.close(fig)

        # --- Fig 3: Convergence (NR & r_resp) on SLy 1.4 ---
        nr_keys = ['conv_SLy_NR1000', 'bench_SLy_1.4', 'conv_SLy_NR3000']
        rr_keys = ['bench_SLy_1.4', 'bench_SLy_1.4_r400', 'bench_SLy_1.4_r800']
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.4))
        if all(k in res for k in nr_keys):
            nrs = [res[k]['grid']['NR_resp'] for k in nr_keys]
            b4s = [res[k]['B4'] * 1e4 for k in nr_keys]
            ax1.plot(nrs, b4s, 'o-', lw=1.8, ms=7, color='#1f77b4')
            ax1.set_xlabel('Rácspontszám $N_R$' if is_hu else 'Grid points $N_R$')
            ax1.set_ylabel(r'$B_4 \times 10^4\;[\mathrm{km}^5]$')
            ax1.set_title('Rácsfinomítás ($r_{\\rm resp}=200\\,R$)' if is_hu else 'Grid refinement ($r_{\\rm resp}=200\\,R$)')
            ax1.grid(True, alpha=0.3)
        if all(k in res for k in rr_keys):
            rrs = [res[k]['grid']['rresp'] for k in rr_keys]
            b4r = [res[k]['B4'] * 1e4 for k in rr_keys]
            ax2.plot(rrs, b4r, 's-', lw=1.8, ms=7, color='#d62728', label='Független HS' if is_hu else 'Independent HS')
            if 'bench_SLy_1.4' in ref and 'bench_SLy_1.4_r400' in ref:
                ax2.plot([200, 400], [ref['bench_SLy_1.4']['B4']*1e4, ref['bench_SLy_1.4_r400']['B4']*1e4],
                         '^--', lw=1.4, ms=7, color='#ff7f0e', label='o4_route3')
            ax2.set_xlabel(r'Külső sugár $r_{\rm resp}/R$' if is_hu else r'Outer radius $r_{\rm resp}/R$')
            ax2.set_ylabel(r'$B_4 \times 10^4\;[\mathrm{km}^5]$')
            ax2.set_title('Külső sugár konvergencia (SLy 1,4)' if is_hu else 'Outer-radius convergence (SLy 1.4)')
            ax2.legend(loc='best', frameon=True)
            ax2.grid(True, alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(fdir, 'fig3_convergence.png'), dpi=300)
        plt.close(fig)
    print("Generated EN and HU figures.")

if __name__ == '__main__':
    main()
