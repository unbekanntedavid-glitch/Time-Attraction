import os
"""ae10_summary.py: rout -> infinity Richardson (1/rout) for every (eos, mspec, set, scale, r0) group in results/ae10_runs.jsonl,
plus s/s_wf with the Foster/Yagi PPN alpha1, alpha2."""
import json, collections
S = {'b1': (5e-6, 4e-6, -5e-6, -4.9995e-6), 'b2': (5e-6, 4.00103200026e-6, -4.9999999995e-6, -1e-6),
     'yagi3': (1e-4, -4.3348e-5, 0.0, -2.49988e-5), 'gen13': (1e-4, 1e-4, -1e-4, -5e-5)}
def a12(c):
    c1, c2, c3, c4 = c; c14 = c1+c4; c13 = c1+c3; cm = c1-c3; c123 = c2+c13
    a1 = -8*(c1*c14 - cm*c13)/(2*c1 - cm*c13); a2 = a1/2 + (c14-2*c13)*(3*c2+c13+c14)/(c123*(2-c14)); return a1, a2
G = collections.defaultdict(dict)
for l in open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results', 'ae10_runs.jsonl')):
    d = json.loads(l); key = (d['eos'], d['mspec'], d['set'], d.get('scale', 1.0)); G[key][d['rout']] = d
out = []
for key, runs in sorted(G.items()):
    ro = sorted(runs); d = runs[ro[-1]]
    a1, a2 = a12(tuple(key[3]*x for x in S[key[2]])); swf = (a1 - 2*a2/3)*d['OmN']/d['M']
    line = '%s %s %s sc=%g C=%.5f Om/M=%.5e | ' % (key + (d['C'], d['OmN']/d['M']))
    line += ' '.join('rout%g:%.8e' % (x, runs[x]['sigma']) for x in ro)
    if len(ro) >= 2:
        x1, x2 = ro[-2], ro[-1]; s1, s2 = runs[x1]['sigma'], runs[x2]['sigma']
        sinf = (x2*s2 - x1*s1)/(x2 - x1)                     # 1/rout Richardson
        line += ' | sigma_inf=%.6e (last-step change %.1e rel)' % (sinf, abs(sinf - s2)/abs(sinf))
        if len(ro) >= 3:
            x0 = ro[-3]; s0 = runs[x0]['sigma']; sinf0 = (x1*s1 - x0*s0)/(x1 - x0)
            line += ' prev-pair %.6e (spread %.1e rel)' % (sinf0, abs(sinf0 - sinf)/abs(sinf))
        line += ' s/s_wf=%.5f' % ((sinf/(1+sinf))/swf)
    else:
        line += ' s/s_wf(finite rout)=%.5f' % ((d['sigma']/(1+d['sigma']))/swf)
    out.append(line)
txt = '\n'.join(out); print(txt)
open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'results', 'ae10_summary.txt'), 'w').write(txt + '\n')
