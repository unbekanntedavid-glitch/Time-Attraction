"""derive_b4_v2.py MODE OUT : MODE = psi0 | psi90 (density coefficients up to w^2 Omega^4) or a3 (w=0, Omega^6 part, metric truncated at
Omega^3, used ONLY for the terms that depend on the (0,3) aether field a31, a33).
Metric = step-1 HT gauge to Omega^4 (derive_ht4.py): g_tt = -e^nu(1+2h) + r^2 s^2 K om^2, g_tph = -r^2 s^2 K om, g_phph = r^2 s^2 K,
g_thth = r^2 K, g_rr = 1/(1-2(m+mt)/r), K = 1+2k; h = W^2(h0+h2 P2) + W^4(h40+h42 P2+h44 P4), k = W^2 k2 P2 + W^4(k40+k42 P2+k44 P4),
mt likewise, om = W w1 + W^3 (w31 + w33 dP3/dmu).
Aether: u^ph = W A + W^3 (a31 + a33 cos^2 th) + boost (1,0) + w W^2 V, V = sum_k b_k T_k (Cartesian polar fields linear in w,
quadratic in Omega: T1 = W^2 w, T2 = W^2 n(n.w), T3 = (W.n)^2 w, T4 = (W.n)^2 n(n.w), T6 = W (W.n)(n.w); for psi=0 T5,T6,T7 are
degenerate with T1,T3,T4 and dropped, for psi=90 T5 = T7 = 0)."""
import sympy as sp, pickle, sys, time
T0 = time.time()
MODE = 'circ'; psi = 'a3'
r, th, ph = sp.symbols('r th ph', positive=True)
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
fn = lambda n: sp.Function(n)(r)
nu, m, wb, F, G, A = [fn(n) for n in ('nu', 'm', 'wb', 'F', 'G', 'A')]
h0, h2, k2, m0, m2 = [fn(n) for n in ('h0', 'h2', 'k2', 'm0', 'm2')]
h40, h42, h44, k40, k42, k44, m40, m42, m44, w31, w33, a31, a33 = [fn(n) for n in ('h40','h42','h44','k40','k42','k44','m40','m42','m44','w31','w33','a31','a33')]
p0, p2, q2 = [fn(n) for n in ('p0', 'p2', 'q2')]
X = [sp.Symbol('t'), r, th, ph]
NW, NO = (0, 4)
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
W_ = lambda e: PD({(0, 1): e}); W2 = lambda e: PD({(0, 2): e}); W3 = lambda e: PD({(0, 3): e}); W4 = lambda e: PD({(0, 4): e})
Wv = lambda e: PD({(1, 0): e}); WW2 = lambda e: PD({(1, 2): e})
P2 = (3*sp.cos(th)**2 - 1)/2
s2 = sp.sin(th)**2
mu = sp.cos(th); P4 = (35*mu**4 - 30*mu**2 + 3)/8; dP3 = (15*mu**2 - 3)/2
FULL4 = psi != 'a3'
h = W2(h0 + h2*P2) + (W4(h40 + h42*P2 + h44*P4) if FULL4 else PD())
k = W2(k2*P2) + (W4(k40 + k42*P2 + k44*P4) if FULL4 else PD())
mt = W2(m0 + m2*P2) + (W4(m40 + m42*P2 + m44*P4) if FULL4 else PD())
om = W_(wb) + W3(w31 + w33*dP3)
EPS = sp.Symbol('EPS')
Kf = PD.c(1) + k*2
Z = PD()
g = [[Z]*4 for _ in range(4)]
g[0][0] = PD.c(-sp.exp(nu)) + h*(-2*sp.exp(nu)) + Kf*om*om*(r**2*s2)
g[0][3] = g[3][0] = Kf*om*(-r**2*s2)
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
ex, ey, ez = sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])
nvec = sp.Matrix([sp.sin(th)*sp.cos(ph), sp.sin(th)*sp.sin(ph), sp.cos(th)])
thvec = sp.Matrix([sp.cos(th)*sp.cos(ph), sp.cos(th)*sp.sin(ph), -sp.sin(th)])
phvec = sp.Matrix([-sp.sin(ph), sp.cos(ph), 0])
def comps(V):
    """Cartesian vector field -> coordinate components (u^r, u^th, u^ph)"""
    return (V.dot(nvec), V.dot(thvec)/r, V.dot(phvec)/(r*sp.sin(th)))
Om = ez
U3 = W3(a31 + a33*sp.cos(th)**2)
if psi == 'a3':
    RF = ['p0', 'p2', 'q2']
    Ur = W2(EPS*(p0 + p2*(3*sp.cos(th)**2 - 1)/2)); Uth = W2(EPS*q2*sp.sin(th)*sp.cos(th)); Uph = W_(A) + U3
else:
    wv = ez if psi == '0' else ex
    Fr, Fth, Fph = comps(F*wv + (G - F)*0*wv)          # placeholder replaced below
    # boost (1,0) in the convention of derive_ae10: u^r = F (w.n), tangential part G: V0 = G w + (F - G) n (n.w)
    V0 = G*wv + (F - G)*nvec*(nvec.dot(wv))
    names = ['b1', 'b2', 'b3', 'b4'] + ([] if psi == '0' else ['b6'])
    bs = [fn(nm) for nm in names]
    Tn = [wv, nvec*(nvec.dot(wv)), (Om.dot(nvec))**2*wv, (Om.dot(nvec))**2*nvec*(nvec.dot(wv))]
    if psi != '0':
        Tn.append(Om*(Om.dot(nvec))*(nvec.dot(wv)))
    V2 = sp.zeros(3, 1)
    for bk, T in zip(bs, Tn):
        V2 += bk*T
    c0 = comps(V0); c2_ = comps(V2)
    RF = names
    Ur = Wv(sp.simplify(c0[0])) + WW2(sp.simplify(c2_[0]))
    Uth = Wv(sp.simplify(c0[1])) + WW2(sp.simplify(c2_[1]))
    Uph = Wv(sp.simplify(c0[2])) + W_(A) + U3 + WW2(sp.simplify(c2_[2]))
# unit norm: a ut^2 + b ut + c = 0, ut = (-b - sqrt(b^2 - 4ac))/(2a) with a = g_tt < 0
a_ = g[0][0]; b_ = g[0][3]*Uph*2; c_ = g[1][1]*Ur*Ur + g[2][2]*Uth*Uth + g[3][3]*Uph*Uph + 1
disc = b_*b_ - a_*c_*4
inv2a = pd_pow(a_*2, -1)
Ut = (-(b_) - pd_pow(disc, sp.Rational(1, 2)))*inv2a
U = [Ut, Ur, Uth, Uph]
print('ut %.1f' % (time.time()-T0), flush=True)
Gam = [[[None]*4 for _ in range(4)] for _ in range(4)]
for a in range(4):
    for b in range(4):
        for c in range(b, 4):
            s = PD()
            for d in range(4):
                if gi[a][d].d:
                    s = s + gi[a][d]*(g[d][b].diff(X[c]) + g[d][c].diff(X[b]) - g[b][c].diff(X[d]))*sp.Rational(1, 2)
            Gam[a][b][c] = Gam[a][c][b] = s
Dd = [[U[mu].diff(X[a]) + sum((Gam[mu][a][b]*U[b] for b in range(4)), PD()) for mu in range(4)] for a in range(4)]
print('Du %.1f' % (time.time()-T0), flush=True)
t1 = PD()
for a in range(4):
    for b in range(4):
        if not gi[a][b].d: continue
        for mu in range(4):
            for n_ in range(4):
                if not g[mu][n_].d: continue
                t1 = t1 + gi[a][b]*g[mu][n_]*Dd[a][mu]*Dd[b][n_]
div = sum((Dd[a][a] for a in range(4)), PD()); t2 = div*div
t3 = sum((Dd[a][b]*Dd[b][a] for a in range(4) for b in range(4)), PD())
acc = [sum((U[a]*Dd[a][mu] for a in range(4)), PD()) for mu in range(4)]
t4 = sum((g[mu][n_]*acc[mu]*acc[n_] for mu in range(4) for n_ in range(4) if g[mu][n_].d), PD())
lag = (t1*c1 + t2*c2 + t3*c3 - t4*c4)*(-1/(16*sp.pi))
dens = lag*sqg
print('density %.1f' % (time.time()-T0), flush=True)
keys = [(0, 4), (0, 2)] if psi == 'a3' else [(2, 4), (2, 2), (2, 0), (2, 3), (1, 3), (0, 4)]
out = {k: dens.d.get(k, 0) for k in keys}
pickle.dump(dict(dens=out, RF=RF, psi=psi), open(sys.argv[2], 'wb'))
print('saved %.1f' % (time.time()-T0), {k: (v != 0) for k, v in out.items()}, flush=True)
