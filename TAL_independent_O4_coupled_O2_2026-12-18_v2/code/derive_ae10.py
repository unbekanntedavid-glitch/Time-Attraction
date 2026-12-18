"""Session 6: Einstein-aether (1,0) sector on a static spherical star, derived from the action text
(tal_micro_action_EN.tex S_ae; equals r3 'Setting' L_ae):  16 pi L_ae = -[c1 Du.Du + c2 (div u)^2 + c3 D_a u^b D_b u^a - c4 a^2].
Metric ds^2 = -e^nu dt^2 + dr^2/(1-2m/r) + r^2 dOmega^2 (GR background, first order in couplings).
Star frame; aether boosted with velocity eps (=w) along +z at infinity:
   u^r = eps F(r) cos th,  u^th = -eps G(r) sin th / r,  u^ph = 0,  u^t from the exact unit norm.
Far boundary F,G -> 1 (u^z = eps).  Output: reduced quadratic density l(F,G,F',G';r) (theta and phi integrated),
Euler-Lagrange equations, saved to derivation/ae10.pkl."""
import sympy as sp, pickle, sys
r, th, eps = sp.symbols('r th eps', positive=True)
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
nu = sp.Function('nu')(r); m = sp.Function('m')(r)
F = sp.Function('F')(r); G = sp.Function('G')(r)
X = [sp.Symbol('t'), r, th, sp.Symbol('ph')]
glam = 1/(1-2*m/r)
g = sp.diag(-sp.exp(nu), glam, r**2, r**2*sp.sin(th)**2)
gi = g.inv()
ur = eps*F*sp.cos(th); uth = -eps*G*sp.sin(th)/r
ut = sp.sqrt((1 + glam*ur**2 + r**2*uth**2)/sp.exp(nu))
U = [ut, ur, uth, 0]
# Christoffels
Gam = [[[sum(gi[a, d]*(sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(4))/2
         for c in range(4)] for b in range(4)] for a in range(4)]
# D[a][mu] = nabla_a u^mu
D = [[sp.diff(U[mu], X[a]) + sum(Gam[mu][a][b]*U[b] for b in range(4)) for mu in range(4)] for a in range(4)]
# series in eps to order 2 of each component first (cheap)
def ser(e):
    return sp.series(e, eps, 0, 3).removeO()
D = [[sp.simplify(ser(D[a][mu])) for mu in range(4)] for a in range(4)]
Ul = [sum(g[mu, nn]*U[nn] for nn in range(4)) for mu in range(4)]
Ul = [ser(e) for e in Ul]
Us = [ser(e) for e in U]
t1 = sum(gi[a, b]*g[mu, nn]*D[a][mu]*D[b][nn] for a in range(4) for b in range(4) for mu in range(4) for nn in range(4))
t2 = sum(D[a][a] for a in range(4))**2
t3 = sum(D[a][b]*D[b][a] for a in range(4) for b in range(4))
acc = [sum(Us[a]*D[a][mu] for a in range(4)) for mu in range(4)]
t4 = sum(g[mu, nn]*acc[mu]*acc[nn] for mu in range(4) for nn in range(4))
lag = -(c1*t1 + c2*t2 + c3*t3 - c4*t4)/(16*sp.pi)
sqrtg = sp.exp(nu/2)*sp.sqrt(glam)*r**2*sp.sin(th)
dens = sp.expand(ser(sp.expand(lag*sqrtg)))
d0 = dens.coeff(eps, 0); d1 = dens.coeff(eps, 1); d2 = dens.coeff(eps, 2)
print('eps^1 part (must vanish after theta integration):', sp.simplify(sp.integrate(d1, (th, 0, sp.pi))))
l2 = sp.simplify(2*sp.pi*sp.integrate(sp.expand(d2), (th, 0, sp.pi)))
l0 = sp.simplify(2*sp.pi*sp.integrate(sp.expand(d0), (th, 0, sp.pi)))
print('l0 =', l0)
# replace functions by symbols
f, fp, gg, gp, n1, n2, mm, mp = sp.symbols('f fp g gp nup nupp mm mp')
rep = {sp.Derivative(F, r): fp, sp.Derivative(G, r): gp, sp.Derivative(nu, (r, 2)): n2, sp.Derivative(nu, r): n1,
       sp.Derivative(m, r): mp}
def sym(e):
    e = e.subs(rep)
    return e.subs({F: f, G: gg, m: mm, nu: sp.Symbol('nu0')})
L2 = sp.simplify(sym(l2))
print('l2 free symbols:', L2.free_symbols)
# check quadratic homogeneity
lam = sp.Symbol('lam')
print('homogeneous quadratic:', sp.simplify(L2.subs({f: lam*f, fp: lam*fp, gg: lam*gg, gp: lam*gp}) - lam**2*L2) == 0)
pickle.dump(dict(L2=L2, l0=sym(l0)), open(sys.argv[1] if len(sys.argv) > 1 else 'derivation/ae10.pkl', 'wb'))
for v in (fp, gp, f, gg):
    print(v, ':', sp.factor(sp.diff(L2, v)))
