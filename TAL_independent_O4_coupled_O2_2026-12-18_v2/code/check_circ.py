import pickle, sys, numpy as np, sympy as sp
D = pickle.load(open(sys.argv[1], 'rb'))['dens']
EPS = sp.Symbol('EPS'); r, th = sp.symbols('r th', positive=True)
rng = np.random.default_rng(3)
for key in [(0, 2), (0, 4)]:
    e = sp.sympify(D[key])
    lin = sp.diff(e, EPS).subs(EPS, 0)
    quad = sp.diff(e, EPS, 2).subs(EPS, 0)
    fl = sorted({f for f in lin.atoms(sp.Function) if f.args == (r,)}, key=str)
    for trial in range(3):
        rep = {}
        for f in fl:
            v = [rng.uniform(0.2, 0.9) for _ in range(3)]
            rep[sp.Derivative(f, (r, 2))] = v[2]; rep[sp.Derivative(f, r)] = v[1]
        x = lin.xreplace(rep); x = x.xreplace({f: rng.uniform(0.2, 0.9) for f in fl})
        x = x.subs({sp.Symbol('c1'): 0.3, sp.Symbol('c2'): 0.2, sp.Symbol('c3'): -0.25, sp.Symbol('c4'): 0.1, r: 7.0})
        vals = [float(x.subs(th, t)) for t in (0.3, 0.9, 1.4)]
        print(key, 'linear-in-meridional coefficient at 3 angles:', ['%.3e' % v for v in vals], flush=True)
    print(key, 'quadratic part nonzero:', quad != 0, flush=True)
