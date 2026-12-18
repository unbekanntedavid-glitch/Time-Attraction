"""sc22_solve.py EOS M SET psi(0|90) [NR] [rout10] -> results/sc22_runs.jsonl
Scalar (TAL, r3 'Setting' action, linear in phi) part of L at w^2 Omega^2, per unit x: S22 = int d^3x [ -(1/4pi) K02_rr chi0' d_r chi20
+ chi0 j22 + 1/2 chi11 j11 + chi20 j02 ]  (two-parameter 2n+1 form with chi02 = 0; chi20 solves its own equation, chi11 stationary).
chi0 (l=0), chi20 (l=0,2 about w), chi11 (psi=90: l=1,3, m=1) from (a f')' - b f + 4 pi s = 0 per angular function, a = int K00_rr Y^2,
b = int (K_thth Y_th^2 + K_phph Y_ph^2), s = int Y j; sources are zero outside the star, so the interior problem ends at R with the exact
Schwarzschild exterior (Legendre Q_l(r/M - 1)) as Robin condition. Hermite-Simpson on a kink-aligned grid."""
import os, sys, pickle, json, time, numpy as np, sympy as sp, mpmath as mpm
from scipy.integrate import simpson
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import ht4_solve as HS
import solve_ae10 as S10, solve_ae01 as S01
from solve_ae10 import Background
from solve_ae01 import Drag
from shoot_ae01 import shoot
from b2_common import to_symbols, HT2TabSeg, BGF, LOW
from b2v2_solve_sets import SETS
XTAL = 3.73965680325e-6
a = sys.argv
eos, Mt, setn, psi = a[1], a[2], a[3], a[4]
NR = int(a[5]) if len(a) > 5 else 3000; rout10 = float(a[6]) if len(a) > 6 else 3200.0
cs = SETS[setn]; T0 = time.time()
D = pickle.load(open(ROOT + '/derivation/sc22_psi%s.pkl' % psi, 'rb'))
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4'); th, ph = sp.symbols('th ph', positive=True); C2s = sp.Symbol('C2')
st = HS.Star(eos, Hc=float(Mt[3:])) if Mt.startswith('Hc=') else HS.Star(eos, float(Mt)); bg = Background(st); R = st.R; M = st.M
ht = HS.HT4(st, verbose=False); ht.solve_order(1); ht.solve_order(2); C2v = float(ht.C[2])
dr = Drag(st, ht); tab = HT2TabSeg(st, ht)
o10 = S10.solve(bg, cs, r0fac=1e-3, routfac=rout10)
o01 = shoot(bg, dr, cs, r0fac=2e-3, rfarfac=1e4)
print('lower fields %.1fs C2 %.6e' % (time.time()-T0, C2v), flush=True)
rs = sp.Symbol('r', positive=True)
FL = ['e0', 'P0', 'E1']
def lam(expr):
    e, S = to_symbols(sp.sympify(expr).subs({C2s: C2v}), FL)
    ARGS = [rs, th, ph]
    for nm in BGF + LOW + FL: ARGS += [S[nm][0], S[nm][1]]
    extra = [s_ for s_ in e.free_symbols if s_ not in ARGS]; assert not extra, extra
    return sp.lambdify(ARGS, e, 'numpy', cse=True)
FJ = {k: lam(v) for k, v in D['j'].items() if v != 0}
FK = {'rr00': lam(D['Krr'][(0, 0)]), 'rr02': lam(D['Krr'][(0, 2)]), 'tt00': lam(D['Ktt'][(0, 0)]), 'pp00': lam(D['Kpp'][(0, 0)])}
s10max = np.log(rout10*R)
def fluid(rv):
    out = np.zeros((3, rv.size))
    for i, x in enumerate(rv):
        if x < R:
            _, p, e_, E1, _ = st.eos.state(st.H_of_r(x)); out[:, i] = (e_, p, E1)
    return out
def bgvals(rv):
    nupv, m, mpv, nu = bg.at(rv); wv, wpv = dr.at(rv); T = tab.at(rv)
    sl = np.log(rv); ins = sl <= s10max
    Fv = np.ones_like(rv); Gv = np.ones_like(rv); Fp = np.zeros_like(rv); Gp = np.zeros_like(rv)
    if np.any(ins):
        Y = o10['sol'].sol(sl[ins]); a10 = (rv[ins], Y[0], Y[1], Y[2], Y[3], nupv[ins], m[ins], mpv[ins], nu[ins]) + cs
        Fv[ins] = Y[0]; Gv[ins] = Y[1]; Fp[ins] = S10._fp(*a10); Gp[ins] = S10._gp(*a10)
    YA = o01['ysol'](sl); Av = YA[0]; Ap = S01._ap(rv, YA[0], YA[1], wv, wpv, nupv, m, mpv, nu, *cs)
    fl = fluid(rv); z = np.zeros_like(rv)
    vals = {'nu': (nu, nupv), 'm': (m, mpv), 'wb': (wv, wpv), 'h0': (T[0], T[1]), 'm0': (T[2], T[3]), 'h2': (T[4], T[5]),
            'k2': (T[6], T[7]), 'm2': (T[8], T[9]), 'F': (Fv, Fp), 'G': (Gv, Gp), 'A': (Av, Ap), 'e0': (fl[0], z), 'P0': (fl[1], z), 'E1': (fl[2], z)}
    out = []
    for nm in BGF + LOW + FL: out += [vals[nm][0], vals[nm][1]]
    return out
xg, wg = np.polynomial.legendre.leggauss(32); thv = np.arccos(xg)
NP = 1 if psi == '0' else 24; phv = 2*np.pi*(np.arange(NP) + 0.5)/NP; wph = 2*np.pi/NP
TT, PP = np.meshgrid(thv, phv, indexing='ij'); WA = (wg/np.sin(thv))[:, None]*wph*np.ones((1, NP))     # int dth dph
def ev(f, rv, bv):
    args = [rv[:, None, None], TT[None], PP[None]] + [np.asarray(x)[:, None, None] for x in bv]
    return np.broadcast_to(np.asarray(f(*args), float), (rv.size,) + TT.shape)
P2 = lambda x: 1.5*x*x - 0.5
ct, stt, cp, sp_ = np.cos(TT), np.sin(TT), np.cos(PP), np.sin(PP)
# angular functions (Y, Y_th, Y_ph) on the angular grid
if psi == '0':
    Y20 = [(0, np.ones_like(TT), 0*TT, 0*TT), (2, P2(ct), -3*ct*stt, 0*TT)]
    Y11 = []
else:
    u = stt*cp
    Y20 = [(0, np.ones_like(TT), 0*TT, 0*TT), (2, P2(u), 3*u*ct*cp, -3*u*stt*sp_)]
    Y11 = [(1, stt*sp_, ct*sp_, stt*cp), (3, stt*(5*ct**2 - 1)*sp_, (ct*(5*ct**2 - 1) - 10*stt**2*ct)*sp_, stt*(5*ct**2 - 1)*cp)]
Y00 = [(0, np.ones_like(TT), 0*TT, 0*TT)]
# grid (kink-aligned, interior only) + midpoints
R0 = 2e-3*R
rk = sorted([st.r_of_H(Hk) for Hk in st.kinks]); edges = [R0] + rk + [R]; parts_ = []; SEGS = []; i0 = 0
for a_, b_ in zip(edges[:-1], edges[1:]):
    npt = max(9, int(NR*np.log(b_/a_)/np.log(R/R0)) | 1)
    sa = np.log(a_) + (1e-12 if a_ != R0 else 0.0); sb = np.log(b_) - 1e-12
    parts_.append(np.linspace(sa, sb, npt)); SEGS.append((i0, i0 + npt)); i0 += npt
sg = np.concatenate(parts_); rg = np.exp(sg)
smid = np.concatenate([0.5*(sg[i0:i1-1] + sg[i0+1:i1]) for i0, i1 in SEGS]); rmid = np.exp(smid)
def tabulate(rv):
    bv = bgvals(rv)
    out = {k: ev(f, rv, bv) for k, f in FJ.items()}
    for k, f in FK.items(): out['K' + k] = ev(f, rv, bv)
    return out
TN = tabulate(rg); TM = tabulate(rmid)
print('tables %.1fs' % (time.time()-T0), flush=True)
def kappa(l):
    z = mpm.mpf(R)/M - 1
    q = lambda zz: mpm.legenq(l, 0, zz, type=3)
    val = mpm.diff(q, z)/q(z); assert abs(mpm.im(val)) < 1e-12, val; return float(mpm.re(val))/M
def coeffs(T, Yt, src):
    l, Y, Yth, Yph = Yt
    A_ = np.sum(T['Krr00']*Y**2*WA, axis=(1, 2)); B_ = np.sum((T['Ktt00']*Yth**2 + T['Kpp00']*Yph**2)*WA, axis=(1, 2))
    S_ = np.sum(T[src]*Y*WA, axis=(1, 2)) if src in T else np.zeros(A_.size)
    return A_, B_, S_
def radial(Yt, src):
    """(a f')' - b f + 4 pi s = 0 on [R0, R], Hermite-Simpson; returns f, f' at nodes"""
    l = Yt[0]
    an, bn, sn = coeffs(TN, Yt, src); am, bm, smv = coeffs(TM, Yt, src)
    N = rg.size; d = 2
    def MC(r_, a_, b_, s_):
        M_ = np.zeros((r_.size, 2, 2)); c = np.zeros((r_.size, 2))
        M_[:, 0, 1] = r_/a_; M_[:, 1, 0] = r_*b_; c[:, 1] = -4*np.pi*r_*s_
        return M_, c
    Mn, cn = MC(rg, an, bn, sn); Mm, cm = MC(rmid, am, bm, smv)
    import scipy.sparse as sps
    A = sps.lil_matrix((d*N, d*N)); rhs = np.zeros(d*N); eq = 0; I2 = np.eye(2); q = 0
    for j, (i0, i1) in enumerate(SEGS):
        for k in range(i0, i1-1):
            h = sg[k+1] - sg[k]; Ak, Ak1, Am = Mn[k], Mn[k+1], Mm[q]
            A[eq:eq+2, 2*k:2*k+2] = -I2 - h/6*Ak - (4*h/6)*Am @ (0.5*I2 + h/8*Ak)
            A[eq:eq+2, 2*k+2:2*k+4] = I2 - h/6*Ak1 - (4*h/6)*Am @ (0.5*I2 - h/8*Ak1)
            rhs[eq:eq+2] = h/6*(cn[k] + 4*cm[q] + cn[k+1]) + (4*h/6)*Am @ (h/8*(cn[k] - cn[k+1])); eq += 2; q += 1
        if j < len(SEGS) - 1:
            A[eq:eq+2, 2*(i1-1):2*i1] = I2; A[eq:eq+2, 2*i1:2*i1+2] = -I2; eq += 2
    if l == 0:
        A[eq, 1] = 1.0; rhs[eq] = -4*np.pi*sn[0]*R0/3
    else:
        A[eq, 0] = 1.0; A[eq, 1] = -R0/(an[0]*l)
    eq += 1
    kap = kappa(l); A[eq, 2*(N-1)+1] = 1.0; A[eq, 2*(N-1)] = -an[-1]*kap; eq += 1
    assert eq == d*N
    import scipy.sparse.linalg as spl
    Y = spl.spsolve(A.tocsc(), rhs).reshape(N, 2).T
    return Y[0], Y[1]/an, kap
def integ(f):
    return sum(simpson(f[i0:i1], x=sg[i0:i1]) for i0, i1 in SEGS)
# chi0
f0, f0p, k0 = radial(Y00[0], (0, 0))
# chi20 and chi11 assembled on the angular grid
chi20 = np.zeros_like(TN[(2, 2)]); chi20r = np.zeros_like(chi20); ext20 = []
for Yt in Y20:
    f, fp, kap = radial(Yt, (2, 0)); chi20 += f[:, None, None]*Yt[1][None]; chi20r += fp[:, None, None]*Yt[1][None]; ext20.append((Yt, f[-1]))
chi11 = np.zeros_like(chi20)
for Yt in Y11:
    f, fp, kap = radial(Yt, (1, 1)); chi11 += f[:, None, None]*Yt[1][None]
# completeness of the angular sets: residual of the sources after projection
dO = wg[:, None]*wph*np.ones((1, NP))
def resid(src, Ys):
    if src not in TN: return 0.0
    s = TN[src]/stt[None]; rec = np.zeros_like(s)
    for Yt in Ys:
        nrm = np.sum(Yt[1]**2*dO); rec += (np.sum(s*Yt[1][None]*dO[None], axis=(1, 2))/nrm)[:, None, None]*Yt[1][None]
    return float(np.sqrt(np.sum((s-rec)**2*dO[None])/max(1e-300, np.sum(s**2*dO[None]))))
res20 = resid((2, 0), Y20); res11 = resid((1, 1), Y11) if Y11 else 0.0
z_ = lambda k: TN[k] if k in TN else 0.0
dens = (-(1/(4*np.pi))*TN['Krr02']*f0p[:, None, None]*chi20r + f0[:, None, None]*z_((2, 2)) + 0.5*chi11*z_((1, 1)) + chi20*z_((0, 2)))
lin = np.sum(dens*WA[None], axis=(1, 2))
S_in = integ(lin*rg)
parts = {nm: integ(np.sum(v*WA[None], axis=(1, 2))*rg) for nm, v in [('K02', -(1/(4*np.pi))*TN['Krr02']*f0p[:, None, None]*chi20r),
          ('chi0_j22', f0[:, None, None]*z_((2, 2))), ('chi11_j11', 0.5*chi11*z_((1, 1))), ('chi20_j02', chi20*z_((0, 2)))]}
# exterior: only the K02 term (sources vanish); exact exterior chi0, chi20 (Legendre Q)
so = np.linspace(np.log(R) + 1e-12, np.log(1e4*R), 4001); ro = np.exp(so)
def qext(l, rv, fR):
    zR = mpm.mpf(R)/M - 1; qR = mpm.legenq(l, 0, zR, type=3)
    v = np.array([float(mpm.re(mpm.legenq(l, 0, mpm.mpf(x)/M - 1, type=3)/qR)) for x in rv])
    dv = np.array([float(mpm.re(mpm.diff(lambda zz: mpm.legenq(l, 0, zz, type=3), mpm.mpf(x)/M - 1)/qR))/M for x in rv])
    return fR*v, fR*dv
_, c0p = qext(0, ro, f0[-1])
bvo = bgvals(ro); K02o = ev(FK['rr02'], ro, bvo)
c20r = np.zeros_like(K02o)
for Yt, fR in ext20:
    _, dv = qext(Yt[0], ro, fR); c20r += dv[:, None, None]*Yt[1][None]
lo = np.sum(-(1/(4*np.pi))*K02o*c0p[:, None, None]*c20r*WA[None], axis=(1, 2))
S_out = simpson(lo*ro, x=so)
S22 = S_in + S_out
rec = dict(eos=eos, M=Mt, Mstar=M, R=R, I=dr.J, set=setn, psi=psi, NR=NR, rout10=rout10, S22=S22, S_in=S_in, S_out=S_out, parts=parts,
           res20=res20, res11=res11, chi0R=float(f0[-1]), chi0c=float(f0[0]), C2=C2v, x=XTAL, secs=time.time()-T0)
print(json.dumps(rec), flush=True)
open(ROOT + '/results/sc22_runs.jsonl', 'a').write(json.dumps(rec) + '\n')
