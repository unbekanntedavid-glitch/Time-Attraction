"""b4_solve.py EOS M SET psi(0|90) rout10 rresp [r0] [NR] [zero_l0(0|1)] -> results/b4_runs.jsonl
L_{w^2 Omega^4}(psi) from the v2 densities derivation/b4v2_psi*.pkl (key (2,4)); (0,3) aether field a31, a33 from the 'a3' density
(key (0,6), quadratic + linear in a3); (1,2) response b_k from stationarity of the (2,4) density (quadratic form by exact
polarization as in b2v2_solve). Background: HT to O(Omega^4) (ht4_solve, fixed central enthalpy), tables ht4tab.HT4Tab.
B4 = L24(0) - L24(90) (b4_summary.py). The l=0 O(Omega^4) functions h40,k40,m40 are isotropic and must cancel in B4
(option zero_l0 = 1 sets them to 0: check). m40 delta shells (EOS kinks) are added explicitly to L24 (they also cancel in B4)."""
import os; os.environ.setdefault('HT4_RSTART', '2e-3')   # step-1 fix of the order-4 stall (STATUS 16:50 CET)
import sys, pickle, json, time, numpy as np, sympy as sp
from scipy.integrate import solve_bvp, simpson
from scipy.interpolate import CubicSpline
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.abspath(__file__)).rsplit('/', 1)[0]
import ht4_solve as HS
import solve_ae10 as S10, solve_ae01 as S01
from solve_ae10 import Background
from solve_ae01 import Drag
from shoot_ae01 import shoot
from b2_common import HT2Tab, HT2TabSeg, BGF, LOW
from ht4tab import HT4Tab, NAMES as H4N
from b2v2_solve_sets import SETS
a = sys.argv
eos, Mt, setn, psi, rout10, rresp = a[1], a[2], a[3], a[4], float(a[5]), float(a[6])
r0f = float(a[7]) if len(a) > 7 else 2e-3; NR = int(a[8]) if len(a) > 8 else 3000; ZL0 = int(a[9]) if len(a) > 9 else 0
cs = SETS[setn]; T0 = time.time()
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4'); th, ph = sp.symbols('th ph', positive=True); rs = sp.Symbol('r', positive=True)
ALLF = BGF + H4N + LOW + ['a31', 'a33']
def symb(expr, resp):
    r = sp.Symbol('r', positive=True)
    rep = {}; S = {}
    for nm in ALLF + resp:
        f = sp.Function(nm)(r); s0, s1, s2 = sp.symbols(nm + ' ' + nm + '_r ' + nm + '_rr')
        rep[sp.Derivative(f, (r, 2))] = s2; rep[sp.Derivative(f, r)] = s1; S[nm] = (s0, s1, s2)
    e = expr.xreplace(rep).xreplace({sp.Function(nm)(r): S[nm][0] for nm in S})
    assert not e.atoms(sp.Derivative)
    sec = [nm for nm in S if S[nm][2] in e.free_symbols]
    assert not sec, ('second derivatives', sec)
    return e, S
def prep(path, key, resp_from_file=True, resp=None):
    Dd = pickle.load(open(ROOT + '/derivation/' + path, 'rb'))
    RF = Dd['RF'] if resp is None else resp
    e, S = symb(sp.sympify(Dd['dens'][key]).subs({c1: cs[0], c2: cs[1], c3: cs[2], c4: cs[3]}), [x for x in RF if x not in ALLF])
    ARGS = [rs, th, ph] + [x for nm in ALLF if nm not in RF for x in (S[nm][0], S[nm][1])]
    VARS = [S[nm][1] for nm in RF] + [S[nm][0] for nm in RF]
    extra = [s_ for s_ in e.free_symbols if s_ not in ARGS + VARS]
    assert not extra, extra
    return sp.lambdify(ARGS + VARS, e, 'numpy', cse=True), RF, e, ARGS, VARS
xg, wg = np.polynomial.legendre.leggauss(24); thv = np.arccos(xg)
st = HS.Star(eos, Hc=float(Mt[3:])) if Mt.startswith('Hc=') else HS.Star(eos, float(Mt)); bg = Background(st); R = st.R
ht = HS.HT4(st, verbose=False)
for n in (1, 2, 3, 4): ht.solve_order(n)
dr = Drag(st, ht); tab = (HT2TabSeg if os.environ.get('B4_GRID', 'uni') == 'seg' else HT2Tab)(st, ht); tab4 = HT4Tab(st, ht)
print('background %.1fs' % (time.time()-T0), flush=True)
o10 = S10.solve(bg, cs, r0fac=1e-3, routfac=rout10)
o01 = shoot(bg, dr, cs, r0fac=r0f, rfarfac=1e4)
s10max = np.log(rout10*R)
print('lower fields %.1fs' % (time.time()-T0), flush=True)
A3 = {'y': None}
def bgvals(rv, a3=True, excl=()):
    nupv, m, mpv, nu = bg.at(rv); wv, wpv = dr.at(rv); T = tab.at(rv); T4 = tab4.at(rv)
    if ZL0:
        T4[4:10] = 0.0
    sl = np.log(rv); ins = sl <= s10max
    Fv = np.ones_like(rv); Gv = np.ones_like(rv); Fp = np.zeros_like(rv); Gp = np.zeros_like(rv)
    if np.any(ins):
        Y = o10['sol'].sol(sl[ins]); a10 = (rv[ins], Y[0], Y[1], Y[2], Y[3], nupv[ins], m[ins], mpv[ins], nu[ins]) + cs
        Fv[ins] = Y[0]; Gv[ins] = Y[1]; Fp[ins] = S10._fp(*a10); Gp[ins] = S10._gp(*a10)
    YA = o01['ysol'](sl); Av = YA[0]; Ap = S01._ap(rv, YA[0], YA[1], wv, wpv, nupv, m, mpv, nu, *cs)
    vals = {'nu': (nu, nupv), 'm': (m, mpv), 'wb': (wv, wpv), 'h0': (T[0], T[1]), 'm0': (T[2], T[3]), 'h2': (T[4], T[5]),
            'k2': (T[6], T[7]), 'm2': (T[8], T[9]), 'F': (Fv, Fp), 'G': (Gv, Gp), 'A': (Av, Ap)}
    for j, nm in enumerate(H4N):
        vals[nm] = (T4[2*j], T4[2*j+1])
    z = np.zeros_like(rv)
    if a3 and A3['y'] is not None:
        Ya = A3['y'](rv)
        vals['a31'] = (Ya[0], Ya[2]); vals['a33'] = (Ya[1], Ya[3])
    else:
        vals['a31'] = (z, z); vals['a33'] = (z, z)
    out = []
    for nm in ALLF:
        if nm not in excl: out += [vals[nm][0], vals[nm][1]]
    return out
def make_lred(fden, nv, NP, nth=24):
    phv = 2*np.pi*np.arange(NP)/NP; wph = 2*np.pi/NP
    xg, wg = np.polynomial.legendre.leggauss(nth); thv = np.arccos(xg)
    def lred(rv, Z, a3=True, bv=None):
        bv = bgvals(rv, a3) if bv is None else bv; N = rv.size
        TT, PP = np.meshgrid(thv, phv, indexing='ij')
        args = [rv[:, None, None], TT[None], PP[None]] + [np.asarray(x)[:, None, None] for x in bv] + [Z[i][:, None, None] for i in range(nv)]
        val = np.broadcast_to(np.asarray(fden(*args), float), (N, thv.size, NP))
        return np.sum(val*(wg/np.sin(thv))[None, :, None], axis=(1, 2))*wph
    return lred
def qform(lred, rg, nv, bv):
    N = rg.size; f0 = lred(rg, np.zeros((nv, N)), bv=bv); fp_ = []; fm_ = []
    for i in range(nv):
        Z = np.zeros((nv, N)); Z[i] = 1.0; fp_.append(lred(rg, Z, bv=bv)); Z[i] = -1.0; fm_.append(lred(rg, Z, bv=bv))
    H = np.zeros((nv, nv, N)); gl = np.zeros((nv, N))
    for i in range(nv):
        H[i, i] = fp_[i] + fm_[i] - 2*f0; gl[i] = (fp_[i] - fm_[i])/2
    for i in range(nv):
        for j in range(i+1, nv):
            Z = np.zeros((nv, N)); Z[i] = 1.0; Z[j] = 1.0
            H[i, j] = H[j, i] = lred(rg, Z, bv=bv) - f0 - gl[i] - gl[j] - 0.5*(H[i, i] + H[j, j])
    Zt = np.random.default_rng(0).normal(size=(nv, N))
    pred = f0 + np.einsum('in,in->n', gl, Zt) + 0.5*np.einsum('in,ijn,jn->n', Zt, H, Zt)
    qerr = np.max(np.abs(lred(rg, Zt, bv=bv) - pred))/np.max(np.abs(pred))
    return f0, gl, H, qerr
def bvp(sg, f0, gl, H, n, qreg, R0):
    """stationary point of int (f0 + g.Z + Z.H.Z/2) e^s ds, Z = (y_r, y); regular centre y = R0 y_r / q (q = 0: y_r = 0); y = 0 outside"""
    spl = lambda arr: PSpl(SEGS, sg, arr)
    Hs, gs_ = spl(H), spl(gl)
    def parts(s):
        Hh = Hs(s); g_ = gs_(s); return Hh[:n, :n], Hh[:n, n:], Hh[n:, n:], g_[:n], g_[n:]
    def rhs(s, Y):
        K, B, C, b, ee = parts(s); out = np.zeros_like(Y)
        for k in range(s.size):
            yr = np.linalg.solve(K[:, :, k], Y[n:, k] - B[:, :, k] @ Y[:n, k] - b[:, k])
            out[:n, k] = yr; out[n:, k] = B[:, :, k].T @ yr + C[:, :, k] @ Y[:n, k] + ee[:, k]
        return out*np.exp(s)
    def dy(s, Y):
        K, B, C, b, ee = parts(np.array([s])); return np.linalg.solve(K[:, :, 0], Y[n:] - B[:, :, 0] @ Y[:n] - b[:, 0])
    def bc(ya, yb):
        d = dy(sg[0], ya); res = []
        for i, q in enumerate(qreg):
            res.append(d[i] if q == 0 else ya[i] - R0*d[i]/q)
        return np.array(res + list(yb[:n]))
    mesh = np.unique(np.concatenate([sg[::max(1, sg.size//1200)], sg[[seg_[0] for seg_ in SEGS]], [sg[-1]]]))
    sol = solve_bvp(rhs, bc, mesh, np.zeros((2*n, mesh.size)), tol=1e-9, max_nodes=400000)
    Y = sol.sol(sg); K, B, C, b, ee = parts(sg)
    yr = np.array([np.linalg.solve(K[:, :, k], Y[n:, k] - B[:, :, k] @ Y[:n, k] - b[:, k]) for k in range(sg.size)]).T
    return sol, yr, Y[:n]
def bvp_seg(sg, f0, gl, H, n, qreg, R0):
    """same stationary-point problem as bvp(), solved as a stacked multi-segment BVP: each grid segment (between EOS kinks, R, rresp)
    mapped to t in [0,1]; coefficients only from that segment's spline (no interpolation across a kink); continuity of (y, p) at joins"""
    m = len(SEGS); A_ = np.array([sg[i0] for i0, i1 in SEGS]); L_ = np.array([sg[i1-1] - sg[i0] for i0, i1 in SEGS])
    HS = [CubicSpline(sg[i0:i1], H[..., i0:i1], axis=-1) for i0, i1 in SEGS]
    GS = [CubicSpline(sg[i0:i1], gl[..., i0:i1], axis=-1) for i0, i1 in SEGS]
    def parts(j, s):
        Hh = np.moveaxis(HS[j](s), -1, 0); g_ = np.moveaxis(GS[j](s), -1, 0)
        return Hh[:, :n, :n], Hh[:, :n, n:], Hh[:, n:, n:], g_[:, :n], g_[:, n:]
    def f_one(j, s, Y):
        K, B, C, b, ee = parts(j, s); y = Y[:n].T; p = Y[n:].T
        yr = np.linalg.solve(K, (p - np.einsum('kij,kj->ki', B, y) - b)[..., None])[..., 0]
        pr = np.einsum('kji,kj->ki', B, yr) + np.einsum('kij,kj->ki', C, y) + ee
        return np.vstack([yr.T, pr.T]), yr
    def rhs(t, Yall):
        out = np.zeros_like(Yall)
        for j in range(m):
            s = A_[j] + t*L_[j]; f, _ = f_one(j, s, Yall[2*n*j:2*n*(j+1)])
            out[2*n*j:2*n*(j+1)] = f*np.exp(s)*L_[j]
        return out
    def bc(ya, yb):
        Y0 = ya[:2*n]; _, d = f_one(0, np.array([A_[0]]), Y0[:, None]); d = d[0]; res = []
        for i, q in enumerate(qreg):
            res.append(d[i] if q == 0 else Y0[i] - R0*d[i]/q)
        for j in range(m-1):
            res += list(yb[2*n*j:2*n*(j+1)] - ya[2*n*(j+1):2*n*(j+2)])
        res += list(yb[2*n*(m-1):2*n*(m-1)+n])
        return np.array(res)
    t0 = np.linspace(0.0, 1.0, 400)
    sol = solve_bvp(rhs, bc, t0, np.zeros((2*n*m, t0.size)), tol=1e-9, max_nodes=200000)
    Yo = np.zeros((2*n, sg.size)); yr = np.zeros((n, sg.size))
    for j, (i0, i1) in enumerate(SEGS):
        t = (sg[i0:i1] - A_[j])/L_[j]; Yj = sol.sol(t)[2*n*j:2*n*(j+1)]; Yo[:, i0:i1] = Yj
        _, yrj = f_one(j, sg[i0:i1], Yj); yr[:, i0:i1] = yrj.T
    return sol, yr, Yo[:n]
class _FDSol:
    def __init__(self, x, msg): self.x = x; self.status = 0; self.success = True; self.message = msg
def bvp_fd(sg, f0, gl, H, n, qreg, R0):
    """same stationary-point problem as bvp(): linear ODE system Y' = M(s) Y + c(s), Y = (y, p), solved directly on the fixed seg grid
    with Hermite-Simpson (Lobatto IIIA, 4th order) per interval, coefficients from the segment's own spline (midpoints too), continuity
    of Y at segment joins, centre regularity, y = 0 at rresp; one sparse linear solve (no adaptivity: convergence via NR)"""
    import scipy.sparse as sps, scipy.sparse.linalg as spl_
    d = 2*n; N_ = sg.size
    def coef(Hh, g_, s):
        K = Hh[:, :n, :n]; B = Hh[:, :n, n:]; C = Hh[:, n:, n:]; b = g_[:, :n]; ee = g_[:, n:]
        Ki = np.linalg.inv(K); KiB = Ki @ B; BT = np.transpose(B, (0, 2, 1))
        M = np.zeros((s.size, d, d)); c = np.zeros((s.size, d))
        M[:, :n, :n] = -KiB; M[:, :n, n:] = Ki; M[:, n:, :n] = C - BT @ KiB; M[:, n:, n:] = BT @ Ki
        Kib = np.einsum('kij,kj->ki', Ki, b); c[:, :n] = -Kib; c[:, n:] = ee - np.einsum('kij,kj->ki', BT, Kib)
        e = np.exp(s)[:, None]; return M*e[..., None], c*e, Ki, KiB, Kib
    Hn = np.moveaxis(H, -1, 0); gn = np.moveaxis(gl, -1, 0)
    Mn, cn, Kin, KiBn, Kibn = coef(Hn, gn, sg)
    rows = []; cols = []; vals = []; rhs = np.zeros(d*N_); eq = 0; I_ = np.eye(d)
    def put(r0_, c0_, Mat):
        rr, cc = np.nonzero(np.ones_like(Mat, dtype=bool)); rows.extend(r0_ + rr); cols.extend(c0_ + cc); vals.extend(Mat[rr, cc])
    for j, (i0, i1) in enumerate(SEGS):
        sp_H = CubicSpline(sg[i0:i1], H[..., i0:i1], axis=-1); sp_g = CubicSpline(sg[i0:i1], gl[..., i0:i1], axis=-1)
        sm = 0.5*(sg[i0:i1-1] + sg[i0+1:i1]); h = np.diff(sg[i0:i1])
        Mm, cm, *_ = coef(np.moveaxis(sp_H(sm), -1, 0), np.moveaxis(sp_g(sm), -1, 0), sm)
        for q in range(i1 - i0 - 1):
            k = i0 + q; hh = h[q]; Ak, Ak1, Am = Mn[k], Mn[k+1], Mm[q]
            Lk = -I_ - hh/6*Ak - (4*hh/6)*Am @ (0.5*I_ + hh/8*Ak)
            Lk1 = I_ - hh/6*Ak1 - (4*hh/6)*Am @ (0.5*I_ - hh/8*Ak1)
            cst = -hh/6*(cn[k] + 4*cm[q] + cn[k+1]) - (4*hh/6)*Am @ (hh/8*(cn[k] - cn[k+1]))
            put(eq, d*k, Lk); put(eq, d*(k+1), Lk1); rhs[eq:eq+d] = -cst; eq += d
        if j < len(SEGS) - 1:
            put(eq, d*(i1-1), I_); put(eq, d*i1, -I_); eq += d
    # centre: yr = Ki (p - B y - b) at node 0
    Ki0, KiB0, Kib0 = Kin[0], KiBn[0], Kibn[0]
    for i, q in enumerate(qreg):
        row = np.zeros(d)
        if q == 0: row[:n] = -KiB0[i]; row[n:] = Ki0[i]; r_ = Kib0[i]
        else: row[:n] = -(R0/q)*(-KiB0[i]); row[i] += 1.0; row[n:] = -(R0/q)*Ki0[i]; r_ = -(R0/q)*Kib0[i]
        put(eq, 0, row[None, :]); rhs[eq] = r_; eq += 1
    for i in range(n):
        put(eq, d*(N_-1) + i, np.ones((1, 1))); eq += 1
    assert eq == d*N_, (eq, d*N_)
    A = sps.csc_matrix((vals, (rows, cols)), shape=(d*N_, d*N_))
    Y = spl_.spsolve(A, rhs).reshape(N_, d).T
    res = np.max(np.abs(A @ Y.T.ravel() - rhs))/max(1e-300, np.max(np.abs(rhs)))
    yr = (np.einsum('kij,kj->ki', Kin, Y[n:].T) - np.einsum('kij,kj->ki', KiBn, Y[:n].T) - Kibn).T
    return _FDSol(sg, 'fd hermite-simpson, lin res %.1e' % res), yr, Y[:n]
R0 = r0f*R; RR = rresp*R
GRID = os.environ.get('B4_GRID', 'uni')      # 'uni' (original) or 'seg' (nodes at EOS kinks and R, per-segment splines/Simpson)
class PSpl:
    """piecewise cubic spline in s over segments (no spline crosses a segment boundary)"""
    def __init__(self, segs_idx, sg, arr):
        self.b = []; self.sp = []
        for i0, i1 in segs_idx:
            self.b.append(sg[i0]); self.sp.append(CubicSpline(sg[i0:i1], arr[..., i0:i1], axis=-1))
        self.b = np.array(self.b)
    def __call__(self, s):
        s = np.atleast_1d(s); k = np.clip(np.searchsorted(self.b, s, side='right') - 1, 0, len(self.sp)-1)
        out = None
        for j in np.unique(k):
            v = self.sp[j](s[k == j])
            if out is None: out = np.zeros(v.shape[:-1] + (s.size,))
            out[..., k == j] = v
        return out
def integ(f):
    return sum(simpson(f[i0:i1], x=sg[i0:i1]) for i0, i1 in SEGS)
if os.environ.get('B4_DIAG_GRID'):
    # integration-grid diagnostic of the no-response, no-a3 part of L24 for this psi: uniform-in-s grids vs grids with nodes at
    # the EOS kink radii and at R (Simpson per segment); saves the integrand profiles
    from scipy.integrate import simpson as _simp
    f24d, RFd, *_ = prep('b4v2_psi%s.pkl' % psi, (2, 4)); nbd = len(RFd); NPd = 1 if psi == '0' else 8
    l24d = make_lred(f24d, 2*nbd, NPd, 16)
    rk = sorted([st.r_of_H(Hk) for Hk in st.kinks])
    def uni(NRx):
        s = np.unique(np.concatenate([np.linspace(np.log(R0), np.log(R), NRx//2), np.linspace(np.log(R), np.log(RR), NRx//2)])); return [s]
    def seg(NRx):
        edges = [R0] + rk + [R, RR]; out = []
        tot = np.log(RR/R0)
        for a_, b_ in zip(edges[:-1], edges[1:]):
            npt = max(9, int(NRx*np.log(b_/a_)/tot) | 1)
            out.append(np.linspace(np.log(a_*(1+1e-12)), np.log(b_*(1-1e-12)), npt))
        return out
    res = {}
    for kind, fn_ in [(k_, {'uni': uni, 'seg': seg}[k_]) for k_ in os.environ.get('B4_DIAG_KINDS', 'uni,seg').split(',')]:
        for NRx in (1500, 3000, 6000, 12000):
            segs = fn_(NRx); tot = 0.0
            for s_ in segs:
                rr_ = np.exp(s_); f = l24d(rr_, np.zeros((2*nbd, rr_.size)), bv=bgvals(rr_, a3=False)); tot += _simp(f*rr_, x=s_)
            res['%s_%d' % (kind, NRx)] = tot
            print('DIAG', psi, kind, NRx, '%.12e' % tot, flush=True)
    s_ = np.linspace(np.log(R0), np.log(RR), 20000); rr_ = np.exp(s_)
    np.savez(ROOT + '/results/b4diag_profile_%s_%s.npz' % (setn, psi), s=s_, f=l24d(rr_, np.zeros((2*nbd, rr_.size)), bv=bgvals(rr_, a3=False)), rk=np.array(rk), R=R)
    open(ROOT + '/results/b4_diag_grid.jsonl', 'a').write(json.dumps(dict(eos=eos, set=setn, psi=psi, res=res)) + '\n')
    sys.exit(0)
if GRID == 'seg':
    rk_ = sorted([st.r_of_H(Hk) for Hk in st.kinks]); edges = [R0] + rk_ + [R, RR]; parts_ = []; SEGS = []; i0 = 0
    for a_, b_ in zip(edges[:-1], edges[1:]):
        npt = max(9, int(NR*np.log(b_/a_)/np.log(RR/R0)) | 1)
        sa = np.log(a_) + (1e-12 if a_ != R0 else 0.0); sb = np.log(b_) - (1e-12 if b_ != RR else 0.0)
        parts_.append(np.linspace(sa, sb, npt)); SEGS.append((i0, i0 + npt)); i0 += npt
    sg = np.concatenate(parts_)
else:
    sg = np.unique(np.concatenate([np.linspace(np.log(R0), np.log(R), NR//2), np.linspace(np.log(R), np.log(RR), NR//2)]))
    SEGS = [(0, sg.size)]
rg = np.exp(sg); N = rg.size
# ---- (0,3) aether field
fa3, RFa, *_ = prep('b4v2_a3.pkl', (0, 6))
la3 = make_lred(fa3, 4, 1)
bv0 = bgvals(rg, a3=False, excl=('a31', 'a33'))
f0a, gla, Ha, qa = qform(la3, rg, 4, bv0)
BVP = {'seg': bvp_seg, 'fd': bvp_fd}.get(os.environ.get('B4_BVP', ''), bvp)
sola, yra, ya = BVP(sg, f0a, gla, Ha, 2, [0, 2], R0)
print('a3 field', sola.status, sola.message, 'qerr %.1e' % qa, 'a31(R0) %.4e a33(R) %.4e' % (ya[0, 0], np.interp(np.log(R), sg, ya[1])), '%.1fs' % (time.time()-T0), flush=True)
_sa = PSpl(SEGS, sg, np.vstack([ya, yra]))
A3['y'] = lambda rv: np.where(np.log(rv) <= sg[-1], _sa(np.clip(np.log(rv), sg[0], sg[-1])), 0.0)
# ---- (2,4) density, response b
f24, RF, *_ = prep('b4v2_psi%s.pkl' % psi, (2, 4))
nb = len(RF); NP = 1 if psi == '0' else 8      # angular quadrature of the (2,4) density exact already at 16 x 8 (check_b4v2_fast)
l24 = make_lred(f24, 2*nb, NP, 16)
bv = bgvals(rg)
f0, gl, H, qerr = qform(l24, rg, 2*nb, bv)
QB = {'b1': 0, 'b2': 2, 'b3': 2, 'b4': 4, 'b6': 2}
solb, yrb, yb = BVP(sg, f0, gl, H, nb, [QB[x] for x in RF], R0)
print('response', solb.status, solb.message, 'qerr %.1e' % qerr, '%.1fs' % (time.time()-T0), flush=True)
def Lval(fac=1.0):
    Z = fac*np.vstack([yrb, yb]); l = f0 + np.einsum('in,in->n', gl, Z) + 0.5*np.einsum('in,ijn,jn->n', Z, H, Z)
    return integ(l*rg)
L = Lval(); hh = 1e-3; dl = (Lval(1+hh) - Lval(1-hh))/(2*hh); L0 = integ(f0*rg)
# a3 contribution alone (b = 0): L0 includes it; L0 without a3:
f0_noa3 = l24(rg, np.zeros((2*nb, N)), bv=bgvals(rg, a3=False)); L0_noa3 = integ(f0_noa3*rg)
# m40 delta shells: L gets sum_k [m40]_k * d l / d m40_r at r_k (linear)
shell = 0.0; im = 2*(ALLF.index('m40')) + 1
for (xk, jm) in tab4.jumps:
    rk = np.array([xk]); b1_ = bgvals(rk); Zk = np.vstack([PSpl(SEGS, sg, yrb)(np.log(xk)), PSpl(SEGS, sg, yb)(np.log(xk))]).reshape(2*nb, 1)
    b2_ = [x.copy() for x in b1_]; b2_[im] = b2_[im] + 1.0
    shell += jm*float(l24(rk, Zk, bv=b2_)[0] - l24(rk, Zk, bv=b1_)[0])
# check: b enters the (2,2) density linearly through the (1,0) field; its integral must vanish on shell
f22, RF22, *_ = prep('b4v2_psi%s.pkl' % psi, (2, 2))
l22 = make_lred(f22, 2*nb, NP, 16)
d22 = integ((l22(rg, np.vstack([yrb, yb]), bv=bv) - l22(rg, np.zeros((2*nb, N)), bv=bv))*rg)
L22 = integ(l22(rg, np.zeros((2*nb, N)), bv=bv)*rg)
rec = dict(grid=GRID, eos=eos, M=Mt, Mstar=st.M, R=st.R, I=dr.J, set=setn, psi=psi, rout10=rout10, rresp=rresp, r0=r0f, NR=NR, zero_l0=ZL0,
           L24=L, L24_noresp=L0, L24_noresp_noa3=L0_noa3, shell=shell, dlam=dl, qerr=qerr, qerr_a3=qa, ok=bool(solb.success), ok_a3=bool(sola.success), bvp=os.environ.get('B4_BVP', 'glob'), nodes_a3=int(sola.x.size), nodes_b=int(solb.x.size),
           L22_check=L22, d22_b=d22, a31_0=float(ya[0, 0]), J3=float(ht.J_of(3)[0]), secs=time.time()-T0)
print(json.dumps(rec), flush=True)
open(ROOT + '/results/b4_runs.jsonl', 'a').write(json.dumps(rec) + '\n')
