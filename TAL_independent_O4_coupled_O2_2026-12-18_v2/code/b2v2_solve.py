"""b2v2_solve.py EOS M SET psi(0|90) rout10 rresp [r0] [scale] [NR] -> results/b2_runs.jsonl
L_{w^2 Omega^2}(psi): v2 density (derive_b2_v2.py), angular Gauss quadrature, quadratic form in the response fields by exact
polarization (f(0), f(+-e_i), f(e_i+e_j); exact for a quadratic, constant and linear parts removed explicitly), tabulated on a log-r grid
and splined; response fields by solve_bvp (Dirichlet 0 at rresp, regular centre)."""
import os, sys, pickle, json, time, numpy as np, sympy as sp
from scipy.integrate import solve_bvp, simpson
from scipy.interpolate import CubicSpline
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import ht4_solve as HS
import solve_ae10 as S10, solve_ae01 as S01
from solve_ae10 import Background
from solve_ae01 import Drag
from shoot_ae01 import shoot
from b2_common import to_symbols, HT2Tab, HT2TabSeg, BGF, LOW
SETS = {'b1': (5e-6, 4e-6, -5e-6, -4.9995e-6), 'b2': (5e-6, 4.00103200026e-6, -4.9999999995e-6, -1e-6),
        'yagi3': (1e-4, -4.3348e-5, 0.0, -2.49988e-5), 'gen13': (1e-4, 1e-4, -1e-4, -5e-5)}
SETS.update({
 'c14_2e-9': (5e-6, 4e-6, -5e-6, -5e-6 + 2e-9),                     # r3 own test 'c14 = 2e-9' around b1 (text); c1,c2,c3 of b1 = inference
 'c14_2e-6_c1_1e-3': (1e-3, 2e-6/(1-4e-6), -1e-3, 2e-6 - 1e-3),      # scan v2 case name; c13 = 0 (scan); c2 = c14/(1-2c14) = INFERENCE
 'c14_2e-6_c1_1e-4': (1e-4, 2e-6/(1-4e-6), -1e-4, 2e-6 - 1e-4),
 'c14_2e-6_c1_1e-5': (1e-5, 2e-6/(1-4e-6), -1e-5, 2e-6 - 1e-5),
 'b1_c2x25': (5e-6, 1e-4, -5e-6, -4.9995e-6),                         # own test: b1 with c2 changed (c13, c14 fixed)
 'b1_c1x10': (5e-5, 4e-6, -5e-5, -5e-5 + 5e-10),                      # own test: b1 with c1 changed (c13 = 0, c14 = 5e-10 fixed)
 'c14_0': (5e-6, 4e-6, -5e-6, -5e-6),                                   # r3 own test 'c14 = 0' around b1 (c1,c2,c3 of b1 = inference)
})
a = sys.argv
eos, Mt, setn, psi, rout10, rresp = a[1], a[2], a[3], a[4], float(a[5]), float(a[6])
r0f = float(a[7]) if len(a) > 7 else 2e-3; scale = float(a[8]) if len(a) > 8 else 1.0; NR = int(a[9]) if len(a) > 9 else 3000
cs = tuple(scale*c for c in SETS[setn]); T0 = time.time()
Dd = pickle.load(open(ROOT + '/derivation/b2v2_psi%s.pkl' % psi, 'rb')); RF = Dd['RF']; n = len(RF)
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4'); th, ph = sp.symbols('th ph', positive=True)
e, S = to_symbols(sp.sympify(Dd['dens'][(2, 2)]).subs({c1: cs[0], c2: cs[1], c3: cs[2], c4: cs[3]}), RF)
rs = sp.Symbol('r', positive=True)
ARGS = [rs, th, ph]
for nm in BGF + LOW: ARGS += [S[nm][0], S[nm][1]]
VARS = [S[nm][1] for nm in RF] + [S[nm][0] for nm in RF]          # z = (y_r, y)
extra = [s_ for s_ in e.free_symbols if s_ not in ARGS + VARS]
assert not extra, extra
fden = sp.lambdify(ARGS + VARS, e, 'numpy', cse=True)
print('lambdify %.1fs' % (time.time()-T0), flush=True)
xg, wg = np.polynomial.legendre.leggauss(24); thv = np.arccos(xg)
NP = 1 if psi == '0' else 16; phv = 2*np.pi*np.arange(NP)/NP; wph = 2*np.pi/NP
st = HS.Star(eos, Hc=float(Mt[3:])) if Mt.startswith('Hc=') else HS.Star(eos, float(Mt)); bg = Background(st); R = st.R
ht = HS.HT4(st, verbose=False); ht.solve_order(1); ht.solve_order(2)
dr = Drag(st, ht); TABK = os.environ.get('B2_TAB', 'uni'); tab = (HT2TabSeg if TABK == 'seg' else HT2Tab)(st, ht)   # B2_TAB=seg: post-freeze option (20:23 CET)
o10 = S10.solve(bg, cs, r0fac=1e-3, routfac=rout10)
o01 = shoot(bg, dr, cs, r0fac=r0f, rfarfac=1e4)
print('lower fields %.1fs L_w2 %.6e L_A %.6e' % (time.time()-T0, o10['Lq'], o01['LA']), flush=True)
s10max = np.log(rout10*R)
def bgvals(rv):
    nupv, m, mpv, nu = bg.at(rv); wv, wpv = dr.at(rv); T = tab.at(rv)
    sl = np.log(rv); ins = sl <= s10max
    Fv = np.ones_like(rv); Gv = np.ones_like(rv); Fp = np.zeros_like(rv); Gp = np.zeros_like(rv)
    if np.any(ins):
        Y = o10['sol'].sol(sl[ins]); a10 = (rv[ins], Y[0], Y[1], Y[2], Y[3], nupv[ins], m[ins], mpv[ins], nu[ins]) + cs
        Fv[ins] = Y[0]; Gv[ins] = Y[1]; Fp[ins] = S10._fp(*a10); Gp[ins] = S10._gp(*a10)
    YA = o01['ysol'](sl); Av = YA[0]; Ap = S01._ap(rv, YA[0], YA[1], wv, wpv, nupv, m, mpv, nu, *cs)
    vals = {'nu': (nu, nupv), 'm': (m, mpv), 'wb': (wv, wpv), 'h0': (T[0], T[1]), 'm0': (T[2], T[3]), 'h2': (T[4], T[5]),
            'k2': (T[6], T[7]), 'm2': (T[8], T[9]), 'F': (Fv, Fp), 'G': (Gv, Gp), 'A': (Av, Ap)}
    out = []
    for nm in BGF + LOW: out += [vals[nm][0], vals[nm][1]]
    return out
def lred(rv, Z):
    """angle-integrated density at radii rv (N,) for response values Z (2n, N)"""
    bv = bgvals(rv); N = rv.size
    TT, PP = np.meshgrid(thv, phv, indexing='ij')
    args = [rv[:, None, None], TT[None], PP[None]] + [np.asarray(x)[:, None, None] for x in bv] + [Z[i][:, None, None] for i in range(2*n)]
    val = np.broadcast_to(np.asarray(fden(*args), float), (N, thv.size, NP))
    return np.sum(val*(wg/np.sin(thv))[None, :, None], axis=(1, 2))*wph
R0 = r0f*R; RR = rresp*R
GRIDK = os.environ.get('B2_GRID', 'uni')
if GRIDK == 'seg':      # post-freeze option: nodes at the EOS kinks and at R, Simpson per segment
    rk_ = sorted([st.r_of_H(Hk) for Hk in st.kinks]); edges = [R0] + rk_ + [R, RR]; parts_ = []; SEGS = []; i0 = 0
    for a_, b_ in zip(edges[:-1], edges[1:]):
        npt = max(9, int(NR*np.log(b_/a_)/np.log(RR/R0)) | 1)
        sa = np.log(a_) + (1e-12 if a_ != R0 else 0.0); sb = np.log(b_) - (1e-12 if b_ != RR else 0.0)
        parts_.append(np.linspace(sa, sb, npt)); SEGS.append((i0, i0 + npt)); i0 += npt
    sg = np.concatenate(parts_)
else:
    sg = np.unique(np.concatenate([np.linspace(np.log(R0), np.log(R), NR//2), np.linspace(np.log(R), np.log(RR), NR//2)]))
    SEGS = [(0, sg.size)]
integ = lambda f: sum(simpson(f[i0:i1], x=sg[i0:i1]) for i0, i1 in SEGS)
rg = np.exp(sg); N = rg.size; nv = 2*n
f0 = lred(rg, np.zeros((nv, N)))
fp_ = []; fm_ = []
for i in range(nv):
    Z = np.zeros((nv, N)); Z[i] = 1.0; fp_.append(lred(rg, Z)); Z[i] = -1.0; fm_.append(lred(rg, Z))
H = np.zeros((nv, nv, N)); gl = np.zeros((nv, N))
for i in range(nv):
    H[i, i] = fp_[i] + fm_[i] - 2*f0; gl[i] = (fp_[i] - fm_[i])/2
for i in range(nv):
    for j in range(i+1, nv):
        Z = np.zeros((nv, N)); Z[i] = 1.0; Z[j] = 1.0
        H[i, j] = H[j, i] = lred(rg, Z) - f0 - gl[i] - gl[j] - 0.5*(H[i, i] + H[j, j])
# test of exact quadraticity at a random point
Zt = np.random.default_rng(0).normal(size=(nv, N))
pred = f0 + np.einsum('in,in->n', gl, Zt) + 0.5*np.einsum('in,ijn,jn->n', Zt, H, Zt)
qerr = np.max(np.abs(lred(rg, Zt) - pred))/np.max(np.abs(pred))
print('tables %.1fs quadraticity err %.1e' % (time.time()-T0, qerr), flush=True)
spl = lambda arr: CubicSpline(sg, arr, axis=-1)
Hs, gs_, f0s = spl(H), spl(gl), spl(f0)
QREG = {'D': 1, 'Kk': 3}
def parts(s):
    Hh = Hs(s); g_ = gs_(s)
    K = Hh[:n, :n]; B = Hh[:n, n:]; C = Hh[n:, n:]; b = g_[:n]; ee = g_[n:]
    return K, B, C, b, ee
def rhs(s, Y):
    K, B, C, b, ee = parts(s); out = np.zeros_like(Y)
    for k in range(s.size):
        yr = np.linalg.solve(K[:, :, k], Y[n:, k] - B[:, :, k] @ Y[:n, k] - b[:, k])
        out[:n, k] = yr; out[n:, k] = B[:, :, k].T @ yr + C[:, :, k] @ Y[:n, k] + ee[:, k]
    return out*np.exp(s)
def dy_at(s, Y):
    K, B, C, b, ee = parts(np.array([s]))
    return np.linalg.solve(K[:, :, 0], Y[n:] - B[:, :, 0] @ Y[:n] - b[:, 0])
s0, s1 = sg[0], sg[-1]
def bc(ya, yb):
    d = dy_at(s0, ya); res = []
    if psi == '0': res.append(ya[0] - R0*d[0]/QREG['D'])
    else: res += [ya[0] - ya[1], d[0], ya[2] - R0*d[2]/QREG['Kk']]
    return np.array(res + list(yb[:n]))
ZERO_SRC = GRIDK == 'seg' and np.max(np.abs(gl)) == 0.0     # O(w Omega) response has an exactly zero source (session 7) -> skip
if not ZERO_SRC:
    mesh = sg[::max(1, N//1200)]
    sol = solve_bvp(rhs, bc, mesh, np.zeros((2*n, mesh.size)), tol=1e-9, max_nodes=400000)
else:
    class _S: status = 0; message = 'zero source: response = 0 exactly'; success = True; x = sg[:1]
    sol = _S()
print('response', sol.status, sol.message, sol.x.size, '%.1fs' % (time.time()-T0), flush=True)
def Lval(fac=1.0):
    if ZERO_SRC: return integ(f0*rg)
    Y = sol.sol(sg); K, B, C, b, ee = parts(sg)
    yr = np.array([np.linalg.solve(K[:, :, k], Y[n:, k] - B[:, :, k] @ Y[:n, k] - b[:, k]) for k in range(N)]).T
    Z = fac*np.vstack([yr, Y[:n]])
    l = f0 + np.einsum('in,in->n', gl, Z) + 0.5*np.einsum('in,ijn,jn->n', Z, H, Z)
    return integ(l*rg)
L = Lval(); h = 1e-3; dl = (Lval(1+h) - Lval(1-h))/(2*h); L0 = integ(f0*rg)
rec = dict(tab=TABK + ('+grid' if GRIDK == 'seg' else ''), eos=eos, M=Mt, Mstar=st.M, R=st.R, I=dr.J, set=setn, scale=scale, psi=psi, rout10=rout10, rresp=rresp, r0=r0f, NR=NR, L22=L, L22_noresp=L0, dlam=dl,
           qerr=qerr, ok=bool(sol.success), nodes=int(sol.x.size), Lw2=o10['Lq'], LA=o01['LA'], secs=time.time()-T0)
print(json.dumps(rec), flush=True)
open(ROOT + '/results/b2_runs.jsonl', 'a').write(json.dumps(rec) + '\n')
