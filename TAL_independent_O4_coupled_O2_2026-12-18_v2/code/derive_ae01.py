"""Session 6: (0,1) aether rotation sector. Metric to O(Omega): -e^nu dt^2 + dr^2/(1-2m/r) + r^2[dth^2 + sin^2 th (dph - W wb(r) dt)^2]
(O(Omega^2) metric terms h2,k2,m2 do not enter the A-equation; they add A-independent Omega^2 terms, NOT included here).
Aether u^ph = W A(r), u^r = u^th = 0, u^t from the exact unit norm. Output: Omega^2 part of the theta-integrated density, l_A(A, A', wb, wb')."""
import sympy as sp, pickle, sys
r, th, W = sp.symbols('r th W', positive=True)
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
nu = sp.Function('nu')(r); m = sp.Function('m')(r); wb = sp.Function('wb')(r); A = sp.Function('A')(r)
t, ph = sp.symbols('t ph')
X = [t, r, th, ph]
s2 = sp.sin(th)**2
om = W*wb
g = sp.Matrix([[-sp.exp(nu) + r**2*s2*om**2, 0, 0, -om*r**2*s2], [0, 1/(1-2*m/r), 0, 0], [0, 0, r**2, 0], [-om*r**2*s2, 0, 0, r**2*s2]])
gi = sp.simplify(g.inv())
uph = W*A
# unit norm: g_tt ut^2 + 2 g_tph ut uph + g_phph uph^2 = -1 -> ut (positive root)
a_ = g[0, 0]; b_ = 2*g[0, 3]*uph; c_ = g[3, 3]*uph**2 + 1
ut = (-b_ - sp.sqrt(b_**2 - 4*a_*c_))/(2*a_)
U = [ut, 0, 0, uph]
def ser(e): return sp.series(e, W, 0, 3).removeO()
Gam = [[[sum(gi[a, d]*(sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(4))/2
         for c in range(4)] for b in range(4)] for a in range(4)]
Gam = [[[ser(Gam[a][b][c]) for c in range(4)] for b in range(4)] for a in range(4)]
Us = [ser(e) for e in U]
D = [[ser(sp.diff(Us[mu], X[a]) + sum(Gam[mu][a][b]*Us[b] for b in range(4))) for mu in range(4)] for a in range(4)]
gs = g.applyfunc(ser); gis = gi.applyfunc(ser)
t1 = sum(gis[a, b]*gs[mu, n]*D[a][mu]*D[b][n] for a in range(4) for b in range(4) for mu in range(4) for n in range(4))
t2 = sum(D[a][a] for a in range(4))**2
t3 = sum(D[a][b]*D[b][a] for a in range(4) for b in range(4))
acc = [sum(Us[a]*D[a][mu] for a in range(4)) for mu in range(4)]
t4 = sum(gs[mu, n]*acc[mu]*acc[n] for mu in range(4) for n in range(4))
lag = -(c1*t1 + c2*t2 + c3*t3 - c4*t4)/(16*sp.pi)
sqrtg = sp.exp(nu/2)*sp.sqrt(1/(1-2*m/r))*r**2*sp.sin(th)      # det g exact for this metric form
dens = sp.expand(ser(sp.expand(lag*sqrtg)))
d1 = dens.coeff(W, 1); d2 = dens.coeff(W, 2)
print('W^1 part:', sp.simplify(sp.integrate(d1, (th, 0, sp.pi))))
l2 = sp.simplify(2*sp.pi*sp.integrate(sp.expand(d2), (th, 0, sp.pi)))
a, ap, w, wp, n1, mm, mp = sp.symbols('a ap w wp nup mm mp')
rep = {sp.Derivative(A, r): ap, sp.Derivative(wb, r): wp, sp.Derivative(nu, r): n1, sp.Derivative(m, r): mp}
L = sp.simplify(l2.subs(rep).subs({A: a, wb: w, m: mm, nu: sp.Symbol('nu0')}))
print('free:', L.free_symbols)
print('L =', sp.factor(L))
print('dL/dap =', sp.factor(sp.diff(L, ap)))
print('dL/da  =', sp.factor(sp.diff(L, a)))
pickle.dump(dict(L=L), open(sys.argv[1] if len(sys.argv) > 1 else 'derivation/ae01.pkl', 'wb'))
