"""derive_sc22.py psi(0|90) out.pkl : scalar (TAL) sector of the r3 'Setting' action, S_phi = int sqrt(-g)[-(dphi)^2/(8 pi x) + phi J],
J = (eps+P) gamma^2 - P, gamma = -u_ae.u_m, with phi = x chi. Frame co-rotating with the star (same metric/aether ansatz as
derive_b2_v2.py; the O(w Omega) aether response fields set to 0: their source is exactly 0, B2 runs). Matter static in this frame:
u_m = (-g_tt)^(-1/2) d_t. Fluid at O(Omega^2) as in derive_ht4.py: dH = -1/2 ln(-g_tt e^-nu) - C2 Omega^2, eps = e0 + dH E1,
P = P0 + dH (e0+P0). Output parts of j = sqrt(-g) J and of K_rr = sqrt(-g) g^rr, K_thth, K_phph."""
import sympy as sp, pickle, sys, time
T0 = time.time()
psi = sys.argv[1]
psi = sys.argv[1]
r, th, ph = sp.symbols('r th ph', positive=True)
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
fn = lambda n: sp.Function(n)(r)
nu, m, wb, F, G, A = [fn(n) for n in ('nu', 'm', 'wb', 'F', 'G', 'A')]
h0, h2, k2, m0, m2 = [fn(n) for n in ('h0', 'h2', 'k2', 'm0', 'm2')]
X = [sp.Symbol('t'), r, th, ph]
NW, NO = 2, 2
class PD:
    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}
    @staticmethod
    def c(x): return PD({(0, 0): x})
    def __add__(self, o):
        o = o if isinstance(o, PD) else PD.c(o); d = dict(self.d)
        for k, v in o.d.items(): d[k] = d.get(k, 0) + v
        return PD(d)
    __radd__ = __add__
    def __neg__(self): return PD({k: -v for k, v in self.d.items()})
    def __sub__(self, o): return self + (-(o if isinstance(o, PD) else PD.c(o)))
    def __rsub__(self, o): return PD.c(o) - self
    def __mul__(self, o):
        if not isinstance(o, PD):
            return PD({k: v*o for k, v in self.d.items()})
        d = {}
        for (i, j), a in self.d.items():
            for (k, l), b in o.d.items():
                if i+k <= NW and j+l <= NO:
                    d[(i+k, j+l)] = d.get((i+k, j+l), 0) + a*b
        return PD(d)
    __rmul__ = __mul__
    def diff(self, x): return PD({k: sp.diff(v, x) for k, v in self.d.items()})
    def split(self):
        x0 = self.d.get((0, 0), 0); rest = PD({k: v for k, v in self.d.items() if k != (0, 0)}); return x0, rest
def pd_pow(x, p):
    """(x0 + delta)^p, delta of total degree >= 1 -> series to delta^4"""
    x0, dl = x.split()
    out = PD.c(x0**p); term = PD.c(1); coef = sp.Integer(1)
    for n in range(1, NW+NO+1):
        coef = coef*(p-n+1)/n; term = term*dl
        out = out + term*(coef*x0**(p-n))
    return out
W_ = lambda e: PD({(0, 1): e}); W2 = lambda e: PD({(0, 2): e}); Wv = lambda e: PD({(1, 0): e}); WW = lambda e: PD({(1, 1): e})
P2 = (3*sp.cos(th)**2 - 1)/2
s2 = sp.sin(th)**2
h = W2(h0 + h2*P2); k = W2(k2*P2); mt = W2(m0 + m2*P2); om = W_(wb)
Z = PD()
g = [[Z]*4 for _ in range(4)]
g[0][0] = PD.c(-sp.exp(nu)) + h*(-2*sp.exp(nu)) + om*om*(r**2*s2)
g[0][3] = g[3][0] = om*(-r**2*s2)
g[1][1] = pd_pow(PD.c(1) - mt*(2/(r-2*m)), -1)*(1/(1-2*m/r))
g[2][2] = (PD.c(1) + 2*k)*r**2
g[3][3] = (PD.c(1) + 2*k)*(r**2*s2)
bdet = g[0][0]*g[3][3] - g[0][3]*g[0][3]
ib = pd_pow(bdet, -1)
gi = [[Z]*4 for _ in range(4)]
gi[0][0] = g[3][3]*ib; gi[3][3] = g[0][0]*ib; gi[0][3] = gi[3][0] = -(g[0][3]*ib)
gi[1][1] = pd_pow(g[1][1], -1); gi[2][2] = pd_pow(g[2][2], -1)
sqg = pd_pow(-(bdet*g[1][1]*g[2][2]), sp.Rational(1, 2))
print('metric %.1f' % (time.time()-T0), flush=True)
if psi == '0':
    D = fn('D'); RF = ['D']
    Ur = Wv(F*sp.cos(th)); Uth = Wv(-G*sp.sin(th)/r); Uph = W_(A) + WW(D*sp.cos(th))
else:
    Pp, Qq, Kk = fn('Pp'), fn('Qq'), fn('Kk'); RF = ['Pp', 'Qq', 'Kk']
    Y = sp.sin(th)*sp.cos(th)*sp.cos(ph)
    Ur = Wv(F*sp.sin(th)*sp.cos(ph)) + WW(Pp*sp.sin(th)*sp.sin(ph))
    Uth = Wv(G*sp.cos(th)*sp.cos(ph)/r) + WW(Qq*sp.cos(th)*sp.sin(ph)/r - Kk*sp.diff(Y, ph)/(r**2*sp.sin(th)))
    Uph = Wv(-G*sp.sin(ph)/(r*sp.sin(th))) + W_(A) + WW(Qq*sp.cos(ph)/(r*sp.sin(th)) + Kk*sp.diff(Y, th)/(r**2*sp.sin(th)))
# unit norm: a ut^2 + b ut + c = 0, ut = (-b - sqrt(b^2 - 4ac))/(2a) with a = g_tt < 0
a_ = g[0][0]; b_ = g[0][3]*Uph*2; c_ = g[1][1]*Ur*Ur + g[2][2]*Uth*Uth + g[3][3]*Uph*Uph + 1
disc = b_*b_ - a_*c_*4
inv2a = pd_pow(a_*2, -1)
# ---- aether (O(w Omega) response fields = 0)
if psi == '0':
    Ur = Wv(F*sp.cos(th)); Uth = Wv(-G*sp.sin(th)/r); Uph = W_(A)
else:
    Ur = Wv(F*sp.sin(th)*sp.cos(ph)); Uth = Wv(G*sp.cos(th)*sp.cos(ph)/r); Uph = Wv(-G*sp.sin(ph)/(r*sp.sin(th))) + W_(A)
a_ = g[0][0]; b_ = g[0][3]*Uph*2; c_ = g[1][1]*Ur*Ur + g[2][2]*Uth*Uth + g[3][3]*Uph*Uph + 1
disc = b_*b_ - a_*c_*4
Ut = (-(b_) - pd_pow(disc, sp.Rational(1, 2)))*pd_pow(a_*2, -1)
# ---- matter and fluid
e0, P0, E1 = fn('e0'), fn('P0'), fn('E1'); C2 = sp.Symbol('C2')
W1 = PD({(0, 1): 1})
mg = -(g[0][0] + W1*g[0][3]*2 + W1*W1*g[3][3])
utm = pd_pow(mg, -sp.Rational(1, 2))
gam = -((g[0][0] + W1*g[0][3])*Ut + (g[0][3] + W1*g[3][3])*Uph)*utm
Xs = mg*sp.exp(-nu) - 1
x0, Xd = Xs.split(); x0 = sp.simplify(x0); assert x0 == 0, x0
dH = Xd*(-sp.Rational(1, 2)) + Xd*Xd*sp.Rational(1, 4) - W2(C2)       # -1/2 ln(1+X), X >= O(Omega^2) (X^2 term drops at NO=2)
eps = PD.c(e0) + dH*E1; P = PD.c(P0) + dH*(e0+P0)
J = (eps+P)*gam*gam - P
j = sqg*J
Krr = sqg*gi[1][1]; Ktt = sqg*gi[2][2]; Kpp = sqg*gi[3][3]
keys = [(0, 0), (2, 0), (0, 2), (1, 1), (2, 2)]
out = dict(j={k: j.d.get(k, 0) for k in keys}, Krr={k: Krr.d.get(k, 0) for k in [(0, 0), (0, 2)]},
           Ktt={(0, 0): Ktt.d.get((0, 0), 0)}, Kpp={(0, 0): Kpp.d.get((0, 0), 0)}, psi=psi)
pickle.dump(out, open(sys.argv[2], 'wb'))
print('saved %.1f' % (time.time()-T0), {k: (sp.count_ops(v) if v != 0 else 0) for k, v in out['j'].items()}, flush=True)
