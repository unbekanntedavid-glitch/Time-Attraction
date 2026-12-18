import os
"""b2_summary.py: pair psi=0 / psi=90 runs of results/b2_runs.jsonl -> B2 = L22(0) - L22(90), alpha2hat^(2) = 4 B2 / I,
ratio to the PPN alpha2 (Foster/Yagi formula)."""
import json, collections
S = {'b1': (5e-6, 4e-6, -5e-6, -4.9995e-6), 'b2': (5e-6, 4.00103200026e-6, -4.9999999995e-6, -1e-6),
     'yagi3': (1e-4, -4.3348e-5, 0.0, -2.49988e-5), 'gen13': (1e-4, 1e-4, -1e-4, -5e-5)}
S.update({
 'c14_2e-9': (5e-6, 4e-6, -5e-6, -5e-6 + 2e-9),                     # r3 own test 'c14 = 2e-9' around b1 (text); c1,c2,c3 of b1 = inference
 'c14_2e-6_c1_1e-3': (1e-3, 2e-6/(1-4e-6), -1e-3, 2e-6 - 1e-3),      # scan v2 case name; c13 = 0 (scan); c2 = c14/(1-2c14) = INFERENCE
 'c14_2e-6_c1_1e-4': (1e-4, 2e-6/(1-4e-6), -1e-4, 2e-6 - 1e-4),
 'c14_2e-6_c1_1e-5': (1e-5, 2e-6/(1-4e-6), -1e-5, 2e-6 - 1e-5),
 'b1_c2x25': (5e-6, 1e-4, -5e-6, -4.9995e-6),                         # own test: b1 with c2 changed (c13, c14 fixed)
 'b1_c1x10': (5e-5, 4e-6, -5e-5, -5e-5 + 5e-10),                      # own test: b1 with c1 changed (c13 = 0, c14 = 5e-10 fixed)
 'c14_0': (5e-6, 4e-6, -5e-6, -5e-6),                                   # r3 own test 'c14 = 0' around b1 (c1,c2,c3 of b1 = inference)
})
def a12(c):
    c1, c2, c3, c4 = c; c14 = c1+c4; c13 = c1+c3; cm = c1-c3; c123 = c2+c13
    a1 = -8*(c1*c14 - cm*c13)/(2*c1 - cm*c13); a2 = a1/2 + (c14-2*c13)*(3*c2+c13+c14)/(c123*(2-c14)); return a1, a2
G = collections.defaultdict(dict)
for l in open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results', 'b2_runs.jsonl')):
    d = json.loads(l); key = (d['eos'] + ('/' + d['tab'] if d.get('tab', 'uni') != 'uni' else ''), str(d['M']), d['set'], d.get('scale', 1.0), d['rout10'], d['rresp'], d['r0'], d.get('NR', 3000))
    G[key][d['psi']] = d
lines = []
for key, v in sorted(G.items(), key=lambda kv: str(kv[0])):
    if '0' in v and '90' in v:
        B2 = v['0']['L22'] - v['90']['L22']; I = v['0'].get('I') or v['90'].get('I') or 101.28240351378074
        C = (v['0'].get('Mstar', 0) / v['0'].get('R', 1)) if 'Mstar' in v['0'] else None
        a2h = 4*B2/I; a1, a2 = a12(tuple(key[3]*x for x in S[key[2]]))
        lines.append('%s %s %s sc=%g rout10=%g rresp=%g r0=%g NR=%d | C=%s I=%.6f L22(0)=%.10e L22(90)=%.10e B2=%.8e alpha2hat=%.6e alpha2(PPN)=%.4e ratio=%.5f'
                     % (key + (('%.5f' % C) if C else 'n/a', I, v['0']['L22'], v['90']['L22'], B2, a2h, a2, (a2h/a2 if a2 != 0 else float("nan")))))
txt = '\n'.join(lines); print(txt)
open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results', 'b2_summary.txt'), 'w').write(txt + '\n')
