import os
"""b4_summary.py: pair psi = 0 / 90 rows of results/b4_runs.jsonl -> B4 = L24(0) - L24(90), B2 (same run, L22 with b = 0),
k_{4,B} = B4/B2 and k4 = B4/B2 - J3/I (r3 / scan v2 definition, fixed central enthalpy); parts: no response, no response and no a3."""
import json, collections
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
G = collections.defaultdict(dict)
for l in open(ROOT + '/results/b4_runs.jsonl'):
    v = json.loads(l); G[(v.get('grid','uni')+'/'+v.get('bvp','glob'), v['eos'], v['M'], v['set'], v['rout10'], v['rresp'], v['r0'], v['NR'], v['zero_l0'])][v['psi']] = v
out = []
for k, v in sorted(G.items()):
    if '0' not in v or '90' not in v: continue
    a, b = v['0'], v['90']
    B4 = a['L24'] - b['L24']; B4n = a['L24_noresp'] - b['L24_noresp']; B4na = a['L24_noresp_noa3'] - b['L24_noresp_noa3']
    B2 = a['L22_check'] - b['L22_check']; J3I = a['J3']/a['I']
    out.append('%s %s %s %s rout10=%g rresp=%g r0=%g NR=%d zl0=%d | B2=%.8e B4=%.8e (no resp %.6e, no resp/no a3 %.6e) shell(0-90)=%.3e '
               'k4B=%.3f k4=%.3f J3/I=%.3f | dlam %.1e %.1e d22_b %.2e %.2e (rel to L22 %.1e) qerr %.0e %.0e ok %s %s a3ok %s'
               % (k + (B2, B4, B4n, B4na, a['shell'] - b['shell'], B4/B2, B4/B2 - J3I, J3I, a['dlam'], b['dlam'], a['d22_b'], b['d22_b'],
                       max(abs(a['d22_b']), abs(b['d22_b']))/abs(a['L22_check']), a['qerr'], b['qerr'], a['ok'], b['ok'], a['ok_a3'])))
txt = '\n'.join(out); print(txt); open(ROOT + '/results/b4_summary.txt', 'w').write(txt + '\n')
