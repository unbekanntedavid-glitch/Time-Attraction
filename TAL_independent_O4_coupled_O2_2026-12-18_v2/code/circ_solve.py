"""circ_solve.py EOS M SET rresp : numerical circularity test. Meridional aether fields at O(Omega^2):
u^r = Omega^2 (p0 + p2 P2), u^th = Omega^2 q2 sin cos (derive_circ.py), their equations from the (0,4) density (quadratic form by exact
polarization), solved as a BVP (regular centre, 0 at rresp). Reports: max|linear source| / quadratic scale, the solution, and the
operator response to a unit test source (invertibility, no resonance). B2 change: the fields enter the (2,2) problem only through
their own value (no w-dependence), so dB2 = 0 if p = q = 0; checked by the size of the solution."""
import os; os.environ.setdefault('HT4_RSTART', '2e-3')
import sys, pickle, json, time, numpy as np, sympy as sp
from scipy.integrate import solve_bvp, simpson
from scipy.interpolate import CubicSpline
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.abspath(__file__)).rsplit('/', 1)[0]
import ht4_solve as HS, solve_ae01 as S01
from solve_ae10 import Background
from solve_ae01 import Drag
from shoot_ae01 import shoot
from b2_common import HT2Tab
from b2v2_solve_sets import SETS
eos, Mt, setn, rresp = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]); cs = SETS[setn]; T0 = time.time()
D = pickle.load(open(ROOT + '/derivation/circ.pkl', 'rb'))['dens']
EPS = sp.Symbol('EPS'); r = sp.Symbol('r', positive=True); th, ph = sp.symbols('th ph', positive=True)
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
e = sp.sympify(D[(0, 4)]).subs({c1: cs[0], c2: cs[1], c3: cs[2], c4: cs[3], EPS: 1})
fs = sorted({f.func.__name__ for f in e.atoms(sp.Function) if f.args == (r,)})
rep = {}
for nm in fs:
    f = sp.Function(nm)(r); rep[sp.Derivative(f, (r, 2))] = sp.Symbol(nm + '_rr'); rep[sp.Derivative(f, r)] = sp.Symbol(nm + '_r')
e = e.xreplace(rep).xreplace({sp.Function(nm)(r): sp.Symbol(nm) for nm in fs})
assert not [s for s in e.free_symbols if s.name.endswith('_rr')]
ZERO = [n for n in fs if n in ('w31', 'w33', 'a31', 'a33')]      # cannot couple to p, q at Omega^4 (orders >= 5)
e = e.subs({sp.Symbol(n): 0 for n in ZERO} | {sp.Symbol(n + '_r'): 0 for n in ZERO})
RF = ['p0', 'p2', 'q2']; BG = ['nu', 'm', 'wb', 'h0', 'h2', 'k2', 'm0', 'm2', 'A']
ARGS = [r, th] + [sp.Symbol(n + s) for n in BG for s in ('', '_r')]
VARS = [sp.Symbol(n + '_r') for n in RF] + [sp.Symbol(n) for n in RF]
extra = [s for s in e.free_symbols if s not in ARGS + VARS + [ph]]
assert not extra, extra
fden = sp.lambdify(ARGS + VARS, e, 'numpy', cse=True)
print('lambdify %.1fs' % (time.time()-T0), flush=True)
st = HS.Star(eos, float(Mt)); bg = Background(st); R = st.R
ht = HS.HT4(st, verbose=False); ht.solve_order(1); ht.solve_order(2)
dr = Drag(st, ht); tab = HT2Tab(st, ht); o01 = shoot(bg, dr, cs, r0fac=2e-3, rfarfac=1e4)
xg, wg = np.polynomial.legendre.leggauss(24); thv = np.arccos(xg)
def bgv(rv):
    nupv, m, mpv, nu = bg.at(rv); wv, wpv = dr.at(rv); T = tab.at(rv)
    YA = o01['ysol'](np.log(rv)); Ap = S01._ap(rv, YA[0], YA[1], wv, wpv, nupv, m, mpv, nu, *cs)
    return [nu, nupv, m, mpv, wv, wpv, T[0], T[1], T[4], T[5], T[6], T[7], T[2], T[3], T[8], T[9], YA[0], Ap]
def lred(rv, Z, bv):
    args = [rv[:, None], thv[None]] + [np.asarray(x)[:, None] for x in bv] + [z[:, None] for z in Z]
    val = np.broadcast_to(np.asarray(fden(*args), float), (rv.size, thv.size))
    return 2*np.pi*np.sum(val*(wg/np.sin(thv))[None], axis=1)
NRc = int(sys.argv[5]) if len(sys.argv) > 5 else 3000
R0 = 2e-3*R; sg = np.unique(np.concatenate([np.linspace(np.log(R0), np.log(R), NRc//2), np.linspace(np.log(R), np.log(rresp*R), NRc//2)]))
rg = np.exp(sg); N = rg.size; nv = 6; n = 3; bv = bgv(rg)
f0 = lred(rg, np.zeros((nv, N)), bv); fp_, fm_ = [], []
for i in range(nv):
    Z = np.zeros((nv, N)); Z[i] = 1; fp_.append(lred(rg, Z, bv)); Z[i] = -1; fm_.append(lred(rg, Z, bv))
H = np.zeros((nv, nv, N)); gl = np.zeros((nv, N))
for i in range(nv):
    H[i, i] = fp_[i] + fm_[i] - 2*f0; gl[i] = (fp_[i] - fm_[i])/2
for i in range(nv):
    for j in range(i+1, nv):
        Z = np.zeros((nv, N)); Z[i] = 1; Z[j] = 1; H[i, j] = H[j, i] = lred(rg, Z, bv) - f0 - gl[i] - gl[j] - 0.5*(H[i, i] + H[j, j])
scaleH = np.max(np.abs(H)); src_rel = np.max(np.abs(gl))/scaleH
print('max|linear source| = %.3e, max|H| = %.3e, ratio %.2e' % (np.max(np.abs(gl)), scaleH, src_rel), flush=True)
np.savez(ROOT + '/results/circ_H_%s_%s_%g_%d.npz' % (eos, setn, rresp, N), sg=sg, H=H, gl=gl)
if os.environ.get('CIRC_SAVE_ONLY'):
    sys.exit(0)
Hs = CubicSpline(sg, H, axis=-1)
def solve(gsrc):
    gs_ = CubicSpline(sg, gsrc, axis=-1)
    def parts(s):
        Hh = Hs(s); g_ = gs_(s); return Hh[:n, :n], Hh[:n, n:], Hh[n:, n:], g_[:n], g_[n:]
    def rhs(s, Y):
        K, B, C, b, ee = parts(s); out = np.zeros_like(Y)
        for k in range(s.size):
            yr = np.linalg.solve(K[:, :, k], Y[n:, k] - B[:, :, k] @ Y[:n, k] - b[:, k])
            out[:n, k] = yr; out[n:, k] = B[:, :, k].T @ yr + C[:, :, k] @ Y[:n, k] + ee[:, k]
        return out*np.exp(s)
    def bc(ya, yb):
        K, B, C, b, ee = parts(np.array([sg[0]])); d = np.linalg.solve(K[:, :, 0], ya[n:] - B[:, :, 0] @ ya[:n] - b[:, 0])
        return np.array([ya[0] - R0*d[0], ya[1] - R0*d[1], d[2]] + list(yb[:n]))   # p0 ~ r, p2 ~ r, q2 ~ const
    mesh = sg[::3]
    return solve_bvp(rhs, bc, mesh, np.zeros((2*n, mesh.size)), tol=1e-9, max_nodes=400000)
s1 = solve(gl)
Y1 = s1.sol(sg)
print('physical problem: status', s1.status, s1.message, 'max|p0|,|p2|,|q2| = %.3e %.3e %.3e' % tuple(np.max(np.abs(Y1[:3]), axis=1)), flush=True)
# invertibility: unit test source in each field (compact Gaussian in s around the surface)
test = np.zeros((nv, N)); bump = np.exp(-((sg - np.log(R))/0.3)**2)
res = []
for i in range(3):
    t = np.zeros((nv, N)); t[3+i] = bump*np.max(np.abs(H[3+i, 3+i]))
    s2 = solve(t); Y2 = s2.sol(sg); res.append((s2.status, float(np.max(np.abs(Y2[:3])))))
print('test sources (status, max|field|):', res, flush=True)
# A-field size for comparison (O(Omega) aether), defines the 'noise' scale
rec = dict(eos=eos, M=Mt, set=setn, rresp=rresp, src_rel=float(src_rel), max_lin=float(np.max(np.abs(gl))), maxH=float(scaleH),
           sol_max=[float(x) for x in np.max(np.abs(Y1[:3]), axis=1)], status=int(s1.status), test=res, A_max=float(np.max(np.abs(bv[16]))), secs=time.time()-T0)
print(json.dumps(rec), flush=True)
open(ROOT + '/results/circ_runs.jsonl', 'a').write(json.dumps(rec) + '\n')
