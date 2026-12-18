"""derive_coupled_o4.py MODE OUT
Independent SymPy derivation of the TAL + admixture scalar sector to O(w^2 Omega^4) and O(Omega^6) (for a3).

Covariant action (G = c = 1, km):
  S = int d^4x sqrt(-g) [ (R + L_ae)/(16 pi) - (c0 / (8 pi)) x g^{ab} d_a chi d_b chi
                          + x c0 chi ( (eps - 3 fr P) + kS (eps + P)(gamma^2 - 1) ) ]
with phi = x chi, gamma = -u_ae . u_m, u_m = (-g_tt - 2 Omega g_tph - Omega^2 g_phph)^{-1/2} (d_t + Omega d_ph).
Pure TAL: ab = 0 => c0 = 1, fr = 0, kS = 1.
Admixture (a/b = ab): c0 = (1+ab)/(1+2ab), fr = ab/(1+ab), kS = 1/(1+ab).
Pure aether: x = 0.

MODE = psi0 | psi90 | a3.
Saves j_stat = sqrt(-g)(eps - 3 fr P), j_kin = sqrt(-g)(eps + P)(gamma^2 - 1),
and Krr = sqrt(-g) g^{rr}, Ktt = sqrt(-g) g^{thth}, Kpp = sqrt(-g) g^{phph}
at all required (w, Omega) orders, plus exact d(j)/dE2 for EOS kink delta shells.
"""
import sympy as sp, pickle, sys, time

T0 = time.time()
MODE = sys.argv[1]
OUT = sys.argv[2]
psi = {'psi0': '0', 'psi90': '90', 'a3': 'a3'}[MODE]

r, th, ph = sp.symbols('r th ph', positive=True)
fr, C2, C4 = sp.symbols('fr C2 C4')
fn = lambda n: sp.Function(n)(r)
nu, m, wb, F, G, A = [fn(n) for n in ('nu', 'm', 'wb', 'F', 'G', 'A')]
h0, h2, k2, m0, m2 = [fn(n) for n in ('h0', 'h2', 'k2', 'm0', 'm2')]
h40, h42, h44, k40, k42, k44, m40, m42, m44, w31, w33, a31, a33 = [
    fn(n) for n in ('h40', 'h42', 'h44', 'k40', 'k42', 'k44', 'm40', 'm42', 'm44', 'w31', 'w33', 'a31', 'a33')
]
e0, P0, E1, E2 = [fn(n) for n in ('e0', 'P0', 'E1', 'E2')]

NW, NO = (0, 6) if psi == 'a3' else (2, 4)

class PD:
    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v != 0}
    @staticmethod
    def c(x): return PD({(0, 0): x})
    def __add__(self, o):
        o = o if isinstance(o, PD) else PD.c(o)
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) + v
        return PD(d)
    __radd__ = __add__
    def __neg__(self): return PD({k: -v for k, v in self.d.items()})
    def __sub__(self, o): return self + (-(o if isinstance(o, PD) else PD.c(o)))
    def __rsub__(self, o): return PD.c(o) - self
    def __mul__(self, o):
        if not isinstance(o, PD):
            return PD({k: v * o for k, v in self.d.items()})
        d = {}
        for (i, j), a in self.d.items():
            for (k, l), b in o.d.items():
                if i + k <= NW and j + l <= NO:
                    d[(i + k, j + l)] = d.get((i + k, j + l), 0) + a * b
        return PD(d)
    __rmul__ = __mul__
    def split(self):
        x0 = self.d.get((0, 0), 0)
        rest = PD({k: v for k, v in self.d.items() if k != (0, 0)})
        return x0, rest

def pd_pow(x, p):
    x0, dl = x.split()
    out = PD.c(x0**p)
    term = PD.c(1)
    coef = sp.Integer(1)
    for n in range(1, NW + NO + 1):
        coef = coef * (p - n + 1) / n
        term = term * dl
        if not term.d:
            break
        out = out + term * (coef * x0**(p - n))
    return out

W_ = lambda e: PD({(0, 1): e})
W2 = lambda e: PD({(0, 2): e})
W3 = lambda e: PD({(0, 3): e})
W4 = lambda e: PD({(0, 4): e})
Wv = lambda e: PD({(1, 0): e})
WW2 = lambda e: PD({(1, 2): e})

mu = sp.cos(th)
s2 = sp.sin(th)**2
P2 = (3 * mu**2 - 1) / 2
P4 = (35 * mu**4 - 30 * mu**2 + 3) / 8
dP3 = (15 * mu**2 - 3) / 2

FULL4 = (psi != 'a3')
h = W2(h0 + h2 * P2) + (W4(h40 + h42 * P2 + h44 * P4) if FULL4 else PD())
k = W2(k2 * P2) + (W4(k40 + k42 * P2 + k44 * P4) if FULL4 else PD())
mt = W2(m0 + m2 * P2) + (W4(m40 + m42 * P2 + m44 * P4) if FULL4 else PD())
om = W_(wb) + W3(w31 + w33 * dP3)
Kf = PD.c(1) + k * 2

Z = PD()
g = [[Z] * 4 for _ in range(4)]
g[0][0] = PD.c(-sp.exp(nu)) + h * (-2 * sp.exp(nu)) + Kf * om * om * (r**2 * s2)
g[0][3] = g[3][0] = Kf * om * (-r**2 * s2)
g[1][1] = pd_pow(PD.c(1) - mt * (2 / (r - 2 * m)), -1) * (1 / (1 - 2 * m / r))
g[2][2] = Kf * (r**2)
g[3][3] = Kf * (r**2 * s2)

bdet = g[0][0] * g[3][3] - g[0][3] * g[0][3]
ib = pd_pow(bdet, -1)
gi = [[Z] * 4 for _ in range(4)]
gi[0][0] = g[3][3] * ib
gi[3][3] = g[0][0] * ib
gi[0][3] = gi[3][0] = -(g[0][3] * ib)
gi[1][1] = pd_pow(g[1][1], -1)
gi[2][2] = pd_pow(g[2][2], -1)
sqg = pd_pow(-(bdet * g[1][1] * g[2][2]), sp.Rational(1, 2))
print(f'[{MODE}] metric {time.time()-T0:.1f}s', flush=True)

ex, ey, ez = sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])
nvec = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
thvec = sp.Matrix([sp.cos(th) * sp.cos(ph), sp.cos(th) * sp.sin(ph), -sp.sin(th)])
phvec = sp.Matrix([-sp.sin(ph), sp.cos(ph), 0])

def comps(V):
    return (V.dot(nvec), V.dot(thvec) / r, V.dot(phvec) / (r * sp.sin(th)))

Om = ez
U3 = W3(a31 + a33 * mu**2)
if psi == 'a3':
    RF = ['a31', 'a33']
    Ur = PD(); Uth = PD(); Uph = W_(A) + U3
else:
    wv = ez if psi == '0' else ex
    V0 = G * wv + (F - G) * nvec * (nvec.dot(wv))
    names = ['b1', 'b2', 'b3', 'b4'] + ([] if psi == '0' else ['b6'])
    bs = [fn(nm) for nm in names]
    Tn = [wv, nvec * (nvec.dot(wv)), (Om.dot(nvec))**2 * wv, (Om.dot(nvec))**2 * nvec * (nvec.dot(wv))]
    if psi != '0':
        Tn.append(Om * (Om.dot(nvec)) * (nvec.dot(wv)))
    V2 = sp.zeros(3, 1)
    for bk, T in zip(bs, Tn):
        V2 += bk * T
    c0_ = comps(V0); c2_ = comps(V2)
    RF = names
    Ur = Wv(sp.simplify(c0_[0])) + WW2(sp.simplify(c2_[0]))
    Uth = Wv(sp.simplify(c0_[1])) + WW2(sp.simplify(c2_[1]))
    Uph = Wv(sp.simplify(c0_[2])) + W_(A) + U3 + WW2(sp.simplify(c2_[2]))

# Unit norm for u_ae
a_ = g[0][0]
b_ = g[0][3] * Uph * 2
c_ = g[1][1] * Ur * Ur + g[2][2] * Uth * Uth + g[3][3] * Uph * Uph + 1
disc = b_ * b_ - a_ * c_ * 4
Ut = (-(b_) - pd_pow(disc, sp.Rational(1, 2))) * pd_pow(a_ * 2, -1)

# Matter 4-velocity u_m = mg^{-1/2} (d_t + Omega d_ph)
W1 = PD({(0, 1): 1})
mg = -(g[0][0] + W1 * g[0][3] * 2 + W1 * W1 * g[3][3])
utm = pd_pow(mg, -sp.Rational(1, 2))
gam = -((g[0][0] + W1 * g[0][3]) * Ut + (g[0][3] + W1 * g[3][3]) * Uph) * utm
gam2m1 = gam * gam - PD.c(1)
print(f'[{MODE}] gamma {time.time()-T0:.1f}s', flush=True)

# Fluid enthalpy expansion to O(Omega^4)
Xs = mg * sp.exp(-nu) - PD.c(1)
x0, Xd = Xs.split()
assert sp.simplify(x0) == 0, f"Xs(0,0) = {x0}"
# -1/2 ln(1 + Xd) = -1/2 Xd + 1/4 Xd^2 - 1/6 Xd^3 (Xd >= O(Omega^2); Xd^3 is O(Omega^6))
dH = Xd * (-sp.Rational(1, 2)) + Xd * Xd * sp.Rational(1, 4) - W2(C2) - (W4(C4) if FULL4 else PD())
eps = PD.c(e0) + dH * E1 + dH * dH * (E2 * sp.Rational(1, 2))
P = PD.c(P0) + dH * (e0 + P0) + dH * dH * ((E1 + e0 + P0) * sp.Rational(1, 2))

j_stat = sqg * (eps - P * (3 * fr))
j_kin = sqg * (eps + P) * gam2m1

Krr = sqg * gi[1][1]
Ktt = sqg * gi[2][2]
Kpp = sqg * gi[3][3]

if psi == 'a3':
    # Extract ONLY terms in j_kin[(0,6)] and j_kin[(0,4)] (and check E2 does not enter a3)
    out = dict(
        j_stat={k_: j_stat.d.get(k_, 0) for k_ in [(0, 0), (0, 2), (0, 4)]},
        j_kin={k_: j_kin.d.get(k_, 0) for k_ in [(0, 2), (0, 4), (0, 6)]},
        RF=RF, psi=psi,
    )
else:
    keys_stat = [(0, 0), (0, 2), (0, 4)]
    keys_kin = [(2, 0), (1, 1), (0, 2), (2, 2), (1, 3), (0, 4), (2, 4)]
    j_stat_d = {k_: j_stat.d.get(k_, 0) for k_ in keys_stat}
    j_kin_d = {k_: j_kin.d.get(k_, 0) for k_ in keys_kin}
    # Exact E2 derivatives for EOS kink delta shells
    dE2_stat04 = sp.diff(j_stat_d[(0, 4)], E2)
    dE2_kin24 = sp.diff(j_kin_d[(2, 4)], E2)
    # Verify E2 enters linearly and not anywhere else at <= (2,4)
    assert sp.diff(dE2_stat04, E2) == 0
    assert sp.diff(dE2_kin24, E2) == 0
    for k_ in [(2, 0), (1, 1), (0, 2), (2, 2), (1, 3)]:
        assert sp.diff(j_kin_d[k_], E2) == 0, f"Unexpected E2 in j_kin[{k_}]"
    out = dict(
        j_stat=j_stat_d,
        j_kin=j_kin_d,
        dE2=dict(stat04=dE2_stat04, kin24=dE2_kin24),
        Krr={k_: Krr.d.get(k_, 0) for k_ in [(0, 0), (0, 2), (0, 4)]},
        Ktt={k_: Ktt.d.get(k_, 0) for k_ in [(0, 0), (0, 2), (0, 4)]},
        Kpp={k_: Kpp.d.get(k_, 0) for k_ in [(0, 0), (0, 2), (0, 4)]},
        RF=RF, psi=psi,
    )

with open(OUT, 'wb') as fp:
    pickle.dump(out, fp)

print(f'[{MODE}] saved {OUT} in {time.time()-T0:.1f}s', flush=True)
if psi != 'a3':
    print(f'[{MODE}] j_kin[(1,1)] = {sp.simplify(out["j_kin"][(1, 1)])}', flush=True)
    print(f'[{MODE}] ops j_kin: ' + str({k_: sp.count_ops(v) if v != 0 else 0 for k_, v in out['j_kin'].items()}), flush=True)
    print(f'[{MODE}] ops dE2: stat04={sp.count_ops(out["dE2"]["stat04"])}, kin24={sp.count_ops(out["dE2"]["kin24"])}', flush=True)
else:
    print(f'[{MODE}] ops j_kin: ' + str({k_: sp.count_ops(v) if v != 0 else 0 for k_, v in out['j_kin'].items()}), flush=True)
