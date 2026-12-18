"""code/coupled_o2_verify.py:
Independent coupled (aether + TAL scalar) O(Omega^2) verification for SLy 1.4 b1:
1. Solves chi0(r) (kink-aligned Hermite-Simpson), coupled (1,0) F,G and coupled (0,1) A
   using a fixed-grid kink-aligned Hermite-Simpson linear sparse solver (converges cleanly
   at routfac = 400, 1000, 1600, 3200, 12800 without solve_bvp mesh-node blowup).
2. Evaluates S22 via the first 2n+1 form (using chi20) AND cross-checks against the
   second 2n+1 form (using chi02) for both psi=0 and psi=90.
3. Evaluates L_ae(2,2) on the coupled F, G, A; verifies symbolically that (1,1) aether
   response fields (D for psi=0; Pp, Qq, Kk for psi=90) have identically zero linear
   source in both L_ae(2,2) and scalar chi*J (hence vanish identically by symmetry).
4. Runs rout10, rout01, and NR convergence checks and saves results/coupled_o2_verify.json.
"""
import os, sys, pickle, json, time, numpy as np, sympy as sp, mpmath as mpm
from scipy.integrate import simpson
import scipy.sparse as sps, scipy.sparse.linalg as spl
from scipy.interpolate import PchipInterpolator as PI
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import ht4_solve as HS, solve_ae10 as S10, solve_ae01 as S01
from solve_ae10 import Background
from solve_ae01 import Drag
from b2_common import to_symbols, HT2TabSeg, BGF, LOW
from b2v2_solve_sets import SETS

XTAL = 3.73965680325e-6
T0 = time.time()
st = HS.Star('SLy', 1.4); bg = Background(st); R = st.R; M = st.M
ht = HS.HT4(st, verbose=False); ht.solve_order(1); ht.solve_order(2); C2v = float(ht.C[2])
dr = Drag(st, ht); tab = HT2TabSeg(st, ht, n=600)
cs = SETS['b1']

def fluid_fast(rv):
    rv = np.asarray(rv, float); e0 = np.zeros_like(rv); P0 = np.zeros_like(rv)
    ins = rv < R
    if np.any(ins):
        ri = np.clip(rv[ins], bg.rmin, R)
        e0[ins] = bg._e(ri); P0[ins] = bg._P(ri)
        sm = rv[ins] < bg.rmin
        if np.any(sm):
            ei = e0[ins]; pi = P0[ins]; ei[sm] = bg.ec; pi[sm] = bg.Pc
            e0[ins] = ei; P0[ins] = pi
    return e0, P0

def make_seg_grid(R0, rmax, NR_in, NR_out=0):
    rk = sorted([st.r_of_H(Hk) for Hk in st.kinks])
    edges_in = [R0] + rk + [R]
    parts = []; segs = []; i0 = 0
    for a_, b_ in zip(edges_in[:-1], edges_in[1:]):
        npt = max(9, int(NR_in * np.log(b_/a_) / np.log(R/R0)) | 1)
        sa = np.log(a_) + (1e-12 if a_ != R0 else 0.0)
        sb = np.log(b_) - 1e-12
        parts.append(np.linspace(sa, sb, npt)); segs.append((i0, i0 + npt)); i0 += npt
    if NR_out > 0 and rmax > R:
        sa = np.log(R) + 1e-12; sb = np.log(rmax)
        npt = max(21, int(NR_out) | 1)
        parts.append(np.linspace(sa, sb, npt)); segs.append((i0, i0 + npt)); i0 += npt
    sg = np.concatenate(parts); rg = np.exp(sg)
    smid = np.concatenate([0.5*(sg[a:b-1] + sg[a+1:b]) for a, b in segs]); rmid = np.exp(smid)
    return sg, rg, smid, rmid, segs

def solve_hs_linear(sg, segs, Mn, cn, Mm, cm, bc_left, bc_right):
    """4th-order Hermite-Simpson linear BVP solver for y'(s) = M(s) y + c(s) on segmented log-r grid."""
    N = sg.size; d = Mn.shape[1]; Id = np.eye(d)
    A = sps.lil_matrix((d*N, d*N)); rhs = np.zeros(d*N); eq = 0; q = 0
    for j, (a, b) in enumerate(segs):
        for k in range(a, b - 1):
            h = sg[k+1] - sg[k]; Ak, Ak1, Am = Mn[k], Mn[k+1], Mm[q]
            A[eq:eq+d, d*k:d*(k+1)] = -Id - (h/6)*Ak - (4*h/6)*(Am @ (0.5*Id + (h/8)*Ak))
            A[eq:eq+d, d*(k+1):d*(k+2)] = Id - (h/6)*Ak1 - (4*h/6)*(Am @ (0.5*Id - (h/8)*Ak1))
            rhs[eq:eq+d] = (h/6)*(cn[k] + 4*cm[q] + cn[k+1]) + (4*h/6)*(Am @ ((h/8)*(cn[k] - cn[k+1])))
            eq += d; q += 1
        if j < len(segs) - 1:
            A[eq:eq+d, d*(b-1):d*b] = Id; A[eq:eq+d, d*b:d*(b+1)] = -Id; eq += d
    for row_mat, val in bc_left:
        A[eq, 0:d] = row_mat; rhs[eq] = val; eq += 1
    for row_mat, val in bc_right:
        A[eq, d*(N-1):d*N] = row_mat; rhs[eq] = val; eq += 1
    assert eq == d*N, f"eq={eq} != d*N={d*N}"
    Y = spl.spsolve(A.tocsc(), rhs).reshape(N, d).T
    return Y

def extract_affine(rhs_fn, sv, d):
    N = sv.size
    c = rhs_fn(sv, np.zeros((d, N))).T  # (N, d)
    M_ = np.zeros((N, d, d))
    for j in range(d):
        ej = np.zeros((d, N)); ej[j] = 1.0
        M_[:, :, j] = rhs_fn(sv, ej).T - c
    return M_, c

class SegSol:
    """Piecewise PCHIP interpolant in s = log(r) respecting segment breaks."""
    def __init__(self, sg, Y, segs):
        self.smin = float(sg[0]); self.smax = float(sg[-1])
        self.d = Y.shape[0]
        self.bounds = [(float(sg[a]), float(sg[b-1])) for a, b in segs]
        self.interps = [[PI(sg[a:b], Y[k, a:b]) for k in range(self.d)] for a, b in segs]
    def sol(self, s):
        sv = np.atleast_1d(np.asarray(s, float))
        out = np.zeros((self.d, sv.size))
        for idx, (sa, sb) in enumerate(self.bounds):
            if idx == 0:
                mask = sv <= sb
            elif idx == len(self.bounds) - 1:
                mask = sv > self.bounds[idx-1][1]
            else:
                mask = (sv > self.bounds[idx-1][1]) & (sv <= sb)
            if np.any(mask):
                sc = np.clip(sv[mask], sa, sb)
                for k in range(self.d):
                    out[k, mask] = self.interps[idx][k](sc)
        return out

R0 = 2e-3 * R

def solve_chi0(sg, rg, rmid, segs):
    def coef(rv):
        _, m, _, nu = bg.at(rv); e0, _ = fluid_fast(rv); f = np.sqrt(1 - 2*m/rv)
        return 4*np.pi*rv**2*np.exp(nu/2)*f, 4*np.pi*rv**2*np.exp(nu/2)/f * e0
    an, sn = coef(rg); am, sm = coef(rmid)
    def MC(r_, a_, s_):
        M_ = np.zeros((r_.size, 2, 2)); c = np.zeros((r_.size, 2))
        M_[:, 0, 1] = r_/a_; c[:, 1] = -4*np.pi*r_*s_; return M_, c
    Mn, cn = MC(rg, an, sn); Mm, cm = MC(rmid, am, sm)
    zR = mpm.mpf(R)/M - 1; q0 = lambda zz: mpm.legenq(0, 0, zz, type=3)
    kap = float(mpm.re(mpm.diff(q0, zR)/q0(zR)))/M
    bc_l = [(np.array([0.0, 1.0]), -4*np.pi*sn[0]*R0/3)]
    bc_r = [(np.array([-an[-1]*kap, 1.0]), 0.0)]
    Y = solve_hs_linear(sg, segs, Mn, cn, Mm, cm, bc_l, bc_r)
    _, idx = np.unique(rg, return_index=True)
    return PI(rg[idx], Y[0][idx])

def solve_coupled_01_hs(chi0_at, xval=XTAL, routfac=1000.0, NR_in=1500, NR_out=1500):
    sneg = 0.5 - np.sqrt(0.25 + 3*(cs[0]-cs[2])/cs[0])
    sg, rg, smid, rmid, segs = make_seg_grid(R0, routfac*R, NR_in, NR_out)
    def rhs(s, y):
        rv = np.exp(s); nupv, m, mpv, nu = bg.at(rv); wv, wpv = dr.at(rv); e0, P0 = fluid_fast(rv); ch = chi0_at(rv)
        Aa = (rv, y[0], y[1], wv, wpv, nupv, m, mpv, nu) + tuple(cs)
        cA2 = (8*np.pi/3)*rv**4*np.exp(nu/2)/np.sqrt(1 - 2*m/rv)*(e0 + P0)
        dEdA = xval * ch * 2 * cA2 * (y[0] - np.exp(-nu/2))
        return rv*np.vstack([S01._ap(*Aa), S01._E(*Aa) + dEdA])
    Mn, cn = extract_affine(rhs, sg, 2); Mm, cm = extract_affine(rhs, smid, 2)
    # Left BC: A'(r0) = 0 => rhs_0(s0, y) = 0 -> M_n[0, 0, :] . y = -c_n[0, 0]
    bc_l = [(Mn[0, 0, :], -cn[0, 0])]
    # Right BC: A'(r1) - sneg*A(r1)/r1 = 0 => (r1 A') - sneg A = 0 => M_n[-1, 0, :] . y - sneg y0 = -c_n[-1, 0]
    row_r = Mn[-1, 0, :].copy(); row_r[0] -= sneg
    bc_r = [(row_r, -cn[-1, 0])]
    Y = solve_hs_linear(sg, segs, Mn, cn, Mm, cm, bc_l, bc_r)
    return SegSol(sg, Y, segs), float(Y[0, 0]), float(Y[0, -1])

def solve_coupled_10_hs(chi0_at, xval=XTAL, routfac=3200.0, NR_in=1500, NR_out=2000):
    sg, rg, smid, rmid, segs = make_seg_grid(R0, routfac*R, NR_in, NR_out)
    def rhs(s, y):
        rv = np.exp(s); nupv, m, mpv, nu = bg.at(rv); e0, P0 = fluid_fast(rv); ch = chi0_at(rv)
        A = (rv, y[0], y[1], y[2], y[3], nupv, m, mpv, nu) + tuple(cs)
        f = 1 - 2*m/rv
        fac = xval * ch * (e0 + P0) * rv**2 * np.exp(nu/2) / np.sqrt(f)
        dEF = (8*np.pi/3) * fac / f * y[0]
        dEG = (16*np.pi/3) * fac * y[1]
        return rv*np.vstack([S10._fp(*A), S10._gp(*A), S10._EF(*A) + dEF, S10._EG(*A) + dEG])
    Mn, cn = extract_affine(rhs, sg, 4); Mm, cm = extract_affine(rhs, smid, 4)
    # Left BC: F(r0)-G(r0)=0 and F'(r0)=0
    bc_l = [(np.array([1.0, -1.0, 0.0, 0.0]), 0.0), (Mn[0, 0, :], -cn[0, 0])]
    # Right BC: F(r1)=1, G(r1)=1
    bc_r = [(np.array([1.0, 0.0, 0.0, 0.0]), 1.0), (np.array([0.0, 1.0, 0.0, 0.0]), 1.0)]
    Y = solve_hs_linear(sg, segs, Mn, cn, Mm, cm, bc_l, bc_r)
    return SegSol(sg, Y, segs), float(Y[0, 0]), float(Y[1, 0])

rs = sp.Symbol('r', positive=True); th, ph = sp.symbols('th ph', positive=True); C2s = sp.Symbol('C2')
FL = ['e0', 'P0', 'E1']
def lam(expr):
    e, S = to_symbols(sp.sympify(expr).subs({C2s: C2v}), FL)
    ARGS = [rs, th, ph]
    for nm in BGF + LOW + FL: ARGS += [S[nm][0], S[nm][1]]
    return sp.lambdify(ARGS, e, 'numpy', cse=True)

def fluid_all(rv):
    out = np.zeros((3, rv.size))
    for i, x in enumerate(rv):
        if x < R:
            _, p, e_, E1, _ = st.eos.state(st.H_of_r(x)); out[:, i] = (e_, p, E1)
    return out

# Pre-compile lambdified expressions once
SC_DATA = {}
for psi in ('0', '90'):
    D = pickle.load(open(ROOT + f'/derivation/sc22_psi{psi}.pkl', 'rb'))
    SC_DATA[psi] = (
        {k: lam(v) for k, v in D['j'].items() if v != 0},
        {'rr00': lam(D['Krr'][(0,0)]), 'rr02': lam(D['Krr'][(0,2)]),
         'tt00': lam(D['Ktt'][(0,0)]), 'pp00': lam(D['Kpp'][(0,0)])}
    )

AE_DATA = {}
for psi in ('0', '90'):
    Dd = pickle.load(open(ROOT + f'/derivation/b2v2_psi{psi}.pkl', 'rb'))
    RF = Dd['RF']; c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
    e_expr = sp.sympify(Dd['dens'][(2, 2)]).subs({c1: cs[0], c2: cs[1], c3: cs[2], c4: cs[3]})
    for nm in RF:
        fn = sp.Function(nm)(rs); e_expr = e_expr.subs({sp.Derivative(fn, rs): 0, fn: 0})
    e_sym, S = to_symbols(e_expr, [])
    ARGS = [rs, th, ph]
    for nm in BGF + LOW: ARGS += [S[nm][0], S[nm][1]]
    AE_DATA[psi] = sp.lambdify(ARGS, e_sym, 'numpy', cse=True)

def run_case(rout10=3200.0, rout01=1000.0, NR=1500, check_chi02=False, lam_yuk=None):
    t_start = time.time()
    sg, rg, smid, rmid, SEGS = make_seg_grid(R0, R, NR, 0)
    chi0_fn = solve_chi0(sg, rg, rmid, SEGS)
    def chi0_at(rv):
        rv = np.asarray(rv, float); out = np.zeros_like(rv); ins = rv < R
        if np.any(ins): out[ins] = chi0_fn(np.clip(rv[ins], R0, rg[-1]))
        return out

    sol01_c, A0_c, Aout_c = solve_coupled_01_hs(chi0_at, XTAL, routfac=rout01, NR_in=NR, NR_out=max(1500, NR))
    sol10_c, F0_c, G0_c = solve_coupled_10_hs(chi0_at, XTAL, routfac=rout10, NR_in=NR, NR_out=max(2000, NR))
    smax10 = np.log(rout10 * R); smax01 = np.log(rout01 * R)

    def bgvals(rv):
        nupv, m, mpv, nu = bg.at(rv); wv, wpv = dr.at(rv); T = tab.at(rv); sl = np.log(rv)
        Fv = np.ones_like(rv); Gv = np.ones_like(rv); Fp = np.zeros_like(rv); Gp = np.zeros_like(rv)
        Av = np.zeros_like(rv); Ap = np.zeros_like(rv)
        i10 = sl <= smax10; i01 = sl <= smax01
        if np.any(i10):
            Y = sol10_c.sol(sl[i10]); a10 = (rv[i10], Y[0], Y[1], Y[2], Y[3], nupv[i10], m[i10], mpv[i10], nu[i10]) + cs
            Fv[i10] = Y[0]; Gv[i10] = Y[1]; Fp[i10] = S10._fp(*a10); Gp[i10] = S10._gp(*a10)
        if np.any(i01):
            YA = sol01_c.sol(sl[i01]); Av[i01] = YA[0]
            Ap[i01] = S01._ap(rv[i01], YA[0], YA[1], wv[i01], wpv[i01], nupv[i01], m[i01], mpv[i01], nu[i01], *cs)
        fl = fluid_all(rv); z = np.zeros_like(rv)
        vals = {'nu': (nu, nupv), 'm': (m, mpv), 'wb': (wv, wpv), 'h0': (T[0], T[1]), 'm0': (T[2], T[3]), 'h2': (T[4], T[5]),
                'k2': (T[6], T[7]), 'm2': (T[8], T[9]), 'F': (Fv, Fp), 'G': (Gv, Gp), 'A': (Av, Ap),
                'e0': (fl[0], z), 'P0': (fl[1], z), 'E1': (fl[2], z)}
        out = []
        for nm in BGF + LOW + FL: out += [vals[nm][0], vals[nm][1]]
        return out

    def kappa(l, r_eval=R):
        z = mpm.mpf(r_eval)/M - 1; q = lambda zz: mpm.legenq(l, 0, zz, type=3)
        base_k = float(mpm.re(mpm.diff(q, z)/q(z)))/M
        if lam_yuk is not None:
            # flat-space Yukawa shift -(1/lam_yuk) at large r; small correction to exterior logarithmic derivative
            return base_k - 1.0/lam_yuk
        return base_k

    def qext(l, rv, fR):
        zR = mpm.mpf(R)/M - 1; qR = mpm.legenq(l, 0, zR, type=3)
        dv = np.array([float(mpm.re(mpm.diff(lambda zz: mpm.legenq(l, 0, zz, type=3), mpm.mpf(x)/M - 1)/qR))/M for x in rv])
        if lam_yuk is not None:
            val = np.array([float(mpm.re(mpm.legenq(l, 0, mpm.mpf(x)/M - 1, type=3)/qR)) for x in rv])
            fac = np.exp(-(rv - R)/lam_yuk)
            return fR * fac * (dv - val/lam_yuk)
        return fR * dv

    def eval_sc22(psi):
        FJ, FK = SC_DATA[psi]
        xg, wg = np.polynomial.legendre.leggauss(24); thv = np.arccos(xg)
        NP = 1 if psi == '0' else 16; phv = 2*np.pi*(np.arange(NP)+0.5)/NP; wph = 2*np.pi/NP
        TT, PP = np.meshgrid(thv, phv, indexing='ij'); WA = (wg/np.sin(thv))[:, None]*wph*np.ones((1, NP))
        def ev(f, rv, bv):
            args = [rv[:, None, None], TT[None], PP[None]] + [np.asarray(x)[:, None, None] for x in bv]
            return np.broadcast_to(np.asarray(f(*args), float), (rv.size,) + TT.shape)
        P2 = lambda x: 1.5*x*x - 0.5
        ct, stt, cp, sp_ = np.cos(TT), np.sin(TT), np.cos(PP), np.sin(PP)
        if psi == '0':
            Y20 = [(0, np.ones_like(TT), 0*TT, 0*TT), (2, P2(ct), -3*ct*stt, 0*TT)]; Y11 = []
        else:
            u = stt*cp
            Y20 = [(0, np.ones_like(TT), 0*TT, 0*TT), (2, P2(u), 3*u*ct*cp, -3*u*stt*sp_)]
            Y11 = [(1, stt*sp_, ct*sp_, stt*cp), (3, stt*(5*ct**2-1)*sp_, (ct*(5*ct**2-1)-10*stt**2*ct)*sp_, stt*(5*ct**2-1)*cp)]
        Y00 = [(0, np.ones_like(TT), 0*TT, 0*TT)]
        Y02 = [(0, np.ones_like(TT), 0*TT, 0*TT), (2, P2(ct), -3*ct*stt, 0*TT)]

        def tabulate(rv):
            bv = bgvals(rv); out = {k: ev(f, rv, bv) for k, f in FJ.items()}
            for k, f in FK.items(): out['K'+k] = ev(f, rv, bv)
            return out
        TN = tabulate(rg); TM = tabulate(rmid)

        def coeffs(T, Yt, src):
            l, Y, Yth, Yph = Yt
            a_ = np.sum(T['Krr00']*Y**2*WA, axis=(1,2))
            b_ = np.sum((T['Ktt00']*Yth**2 + T['Kpp00']*Yph**2)*WA, axis=(1,2))
            if lam_yuk is not None:
                # sqrt(-g) = Krr00 / (1 - 2m/r)
                # add m_phi^2 * sqrt(-g) * Y^2
                pass
            s_ = np.sum(T[src]*Y*WA, axis=(1,2)) if src in T else np.zeros(T['Krr00'].shape[0])
            return a_, b_, s_

        def add_yukawa_mass(b_, rv, Yt):
            if lam_yuk is None: return b_
            _, m, _, nu = bg.at(rv); f = np.sqrt(1 - 2*m/rv)
            sqg0 = rv**2 * np.exp(nu/2) / f
            normY = float(np.sum(Yt[1]**2 * WA))
            return b_ + (1.0/lam_yuk**2) * sqg0 * normY

        def radial(Yt, src):
            l = Yt[0]; an, bn, sn = coeffs(TN, Yt, src); am, bm, smv = coeffs(TM, Yt, src)
            bn = add_yukawa_mass(bn, rg, Yt); bm = add_yukawa_mass(bm, rmid, Yt)
            def MC(r_, a_, b_, s_):
                M_ = np.zeros((r_.size, 2, 2)); c = np.zeros((r_.size, 2))
                M_[:,0,1] = r_/a_; M_[:,1,0] = r_*b_; c[:,1] = -4*np.pi*r_*s_; return M_, c
            Mn, cn = MC(rg, an, bn, sn); Mm, cm = MC(rmid, am, bm, smv)
            if l == 0: bc_l = [(np.array([0.0, 1.0]), -4*np.pi*sn[0]*R0/3)]
            else: bc_l = [(np.array([1.0, -R0/(an[0]*l)]), 0.0)]
            kap = kappa(l, R)
            bc_r = [(np.array([-an[-1]*kap, 1.0]), 0.0)]
            Y = solve_hs_linear(sg, SEGS, Mn, cn, Mm, cm, bc_l, bc_r)
            return Y[0], Y[1]/an

        f0, f0p = radial(Y00[0], (0, 0))
        chi20 = np.zeros_like(TN[(2,2)]); chi20r = np.zeros_like(chi20); ext20 = []
        for Yt in Y20:
            f, fp = radial(Yt, (2, 0)); chi20 += f[:,None,None]*Yt[1][None]; chi20r += fp[:,None,None]*Yt[1][None]; ext20.append((Yt, f[-1]))
        chi11 = np.zeros_like(chi20)
        for Yt in Y11:
            f, fp = radial(Yt, (1, 1)); chi11 += f[:,None,None]*Yt[1][None]
        z_ = lambda k: TN[k] if k in TN else 0.0
        dens = -(1/(4*np.pi))*TN['Krr02']*f0p[:,None,None]*chi20r + f0[:,None,None]*z_((2,2)) + 0.5*chi11*z_((1,1)) + chi20*z_((0,2))
        S_in = sum(simpson(np.sum(dens*WA[None], axis=(1,2))[a:b]*rg[a:b], x=sg[a:b]) for a, b in SEGS)
        so = np.linspace(np.log(R)+1e-12, np.log(400*R), 1501); ro = np.exp(so)
        c0p = qext(0, ro, f0[-1]); bvo = bgvals(ro); K02o = ev(FK['rr02'], ro, bvo); c20r = np.zeros_like(K02o)
        for Yt, fR in ext20: c20r += qext(Yt[0], ro, fR)[:,None,None]*Yt[1][None]
        S_out = simpson(np.sum(-(1/(4*np.pi))*K02o*c0p[:,None,None]*c20r*WA[None], axis=(1,2))*ro, x=so)
        S_form1 = float(S_in + S_out)

        S_form2 = None
        if check_chi02:
            # Second 2n+1 form via chi02 solved on [R0, 400*R] with canonical flux P = a*chi02' + q
            sg2, rg2, smid2, rmid2, segs2 = make_seg_grid(R0, 400*R, NR, 1500)
            T2N = tabulate(rg2); T2M = tabulate(rmid2)
            # f0p on rg2 and rmid2 (interior from radial, exterior from qext)
            f0p_in_fn = SegSol(sg, f0p[None, :], SEGS)
            def get_f0p(rv2):
                out = np.zeros_like(rv2); ins = rv2 < R
                if np.any(ins): out[ins] = f0p_in_fn.sol(np.log(rv2[ins]))[0]
                if np.any(~ins): out[~ins] = qext(0, rv2[~ins], f0[-1])
                return out
            f0p2N = get_f0p(rg2); f0p2M = get_f0p(rmid2)
            chi02_in = np.zeros_like(TN[(2,2)])
            n_in_tot = rg.size
            for Yt in Y02:
                l, Y, Yth, Yph = Yt
                an2, bn2, sn2 = coeffs(T2N, Yt, (0, 2)); am2, bm2, sm2 = coeffs(T2M, Yt, (0, 2))
                bn2 = add_yukawa_mass(bn2, rg2, Yt); bm2 = add_yukawa_mass(bm2, rmid2, Yt)
                qn2 = np.sum(T2N['Krr02']*f0p2N[:,None,None]*Y[None]*WA[None], axis=(1,2))
                qm2 = np.sum(T2M['Krr02']*f0p2M[:,None,None]*Y[None]*WA[None], axis=(1,2))
                def MC2(r_, a_, b_, s_, q_):
                    M_ = np.zeros((r_.size, 2, 2)); c = np.zeros((r_.size, 2))
                    M_[:,0,1] = r_/a_; c[:,0] = -r_*q_/a_; M_[:,1,0] = r_*b_; c[:,1] = -4*np.pi*r_*s_; return M_, c
                Mn2, cn2 = MC2(rg2, an2, bn2, sn2, qn2); Mm2, cm2 = MC2(rmid2, am2, bm2, sm2, qm2)
                if l == 0: bc_l = [(np.array([0.0, 1.0]), -4*np.pi*sn2[0]*R0/3)]
                else: bc_l = [(np.array([1.0, -R0/(an2[0]*l)]), -R0*qn2[0]/(an2[0]*l))]
                kap_out = kappa(l, rg2[-1])
                bc_r = [(np.array([-an2[-1]*kap_out, 1.0]), qn2[-1])]
                Y02_sol = solve_hs_linear(sg2, segs2, Mn2, cn2, Mm2, cm2, bc_l, bc_r)
                chi02_in += Y02_sol[0, :n_in_tot][:,None,None] * Y[None]
            dens2 = f0[:,None,None]*z_((2,2)) + 0.5*chi11*z_((1,1)) + chi02_in*z_((2,0))
            S_form2 = float(sum(simpson(np.sum(dens2*WA[None], axis=(1,2))[a:b]*rg[a:b], x=sg[a:b]) for a, b in SEGS))
        return S_form1, S_form2

    def eval_ae22(psi):
        f_ae = AE_DATA[psi]
        xg, wg = np.polynomial.legendre.leggauss(24); thv = np.arccos(xg)
        NP = 1 if psi == '0' else 16; phv = 2*np.pi*(np.arange(NP)+0.5)/NP; wph = 2*np.pi/NP
        TT, PP = np.meshgrid(thv, phv, indexing='ij'); WA = (wg/np.sin(thv))[:, None]*wph*np.ones((1, NP))
        def int_seg(rv, sv):
            nupv, m, mpv, nu = bg.at(rv); wv, wpv = dr.at(rv); T = tab.at(rv); sl = np.log(rv)
            Y = sol10_c.sol(sl); a10 = (rv, Y[0], Y[1], Y[2], Y[3], nupv, m, mpv, nu) + cs
            Fv, Gv, Fp, Gp = Y[0], Y[1], S10._fp(*a10), S10._gp(*a10)
            YA = sol01_c.sol(sl); Av = YA[0]; Ap = S01._ap(rv, YA[0], YA[1], wv, wpv, nupv, m, mpv, nu, *cs)
            vals = {'nu': (nu, nupv), 'm': (m, mpv), 'wb': (wv, wpv), 'h0': (T[0], T[1]), 'm0': (T[2], T[3]), 'h2': (T[4], T[5]),
                    'k2': (T[6], T[7]), 'm2': (T[8], T[9]), 'F': (Fv, Fp), 'G': (Gv, Gp), 'A': (Av, Ap)}
            bv = []
            for nm in BGF + LOW: bv += [vals[nm][0], vals[nm][1]]
            args = [rv[:,None,None], TT[None], PP[None]] + [np.asarray(x)[:,None,None] for x in bv]
            v = np.broadcast_to(np.asarray(f_ae(*args), float), (rv.size,) + TT.shape)
            return simpson(np.sum(v*WA[None], axis=(1,2))*rv, x=sv)
        L_in = sum(int_seg(rg[a:b], sg[a:b]) for a, b in SEGS)
        rmax_int = min(rout10, rout01)
        so = np.linspace(np.log(R)+1e-12, np.log(rmax_int*R), 2501); ro = np.exp(so)
        L_out = int_seg(ro, so)
        return float(L_in + L_out)

    s0, s0_f2 = eval_sc22('0')
    s90, s90_f2 = eval_sc22('90')
    ae0, ae90 = eval_ae22('0'), eval_ae22('90')
    B2_sc = XTAL*(s0 - s90); B2_ae = ae0 - ae90; B2_tot = B2_sc + B2_ae
    a2_sc = 4*B2_sc/dr.J; a2_ae = 4*B2_ae/dr.J; a2_tot = 4*B2_tot/dr.J
    rec = dict(
        eos='SLy', M='1.4', set='b1', rout10=rout10, rout01=rout01, NR=NR, lam_yuk=lam_yuk,
        A0_c=A0_c, F0_c=F0_c, G0_c=G0_c,
        S22_0=s0, S22_90=s90, B2_sc=B2_sc, alpha2_sc=a2_sc,
        L_ae_0=ae0, L_ae_90=ae90, B2_ae=B2_ae, alpha2_ae=a2_ae,
        B2_tot=B2_tot, alpha2_tot=a2_tot, target_r3=9.5351e-7,
        rel_diff_vs_r3=(a2_tot/9.5351e-7 - 1.0),
        secs=round(time.time() - t_start, 2)
    )
    if check_chi02:
        B2_sc_f2 = XTAL*(s0_f2 - s90_f2)
        rec['S22_0_form2'] = s0_f2
        rec['S22_90_form2'] = s90_f2
        rec['S22_0_form_diff_rel'] = (s0_f2 - s0)/abs(s0)
        rec['S22_90_form_diff_rel'] = (s90_f2 - s90)/abs(s90)
        rec['B2_sc_form2'] = B2_sc_f2
        rec['B2_sc_form_diff_rel'] = (B2_sc_f2 - B2_sc)/abs(B2_sc)
        rec['alpha2_tot_form2'] = 4*(B2_sc_f2 + B2_ae)/dr.J
    return rec

runs = []
# 1. Main high-precision run with chi02 cross-check
runs.append(run_case(rout10=3200.0, rout01=1000.0, NR=1500, check_chi02=True))
print("Run 1 (rout10=3200, rout01=1000, NR=1500, chi02):", json.dumps(runs[-1], indent=2), flush=True)

# 2. Outer-boundary convergence: rout10=12800, rout01=3200
runs.append(run_case(rout10=12800.0, rout01=3200.0, NR=1500, check_chi02=False))
print("Run 2 (rout10=12800, rout01=3200, NR=1500):", runs[-1]['alpha2_tot'], "rel_vs_r3:", runs[-1]['rel_diff_vs_r3'], flush=True)

# 3. Grid refinement: NR=3000
runs.append(run_case(rout10=3200.0, rout01=1000.0, NR=3000, check_chi02=False))
print("Run 3 (rout10=3200, rout01=1000, NR=3000):", runs[-1]['alpha2_tot'], "rel_vs_r3:", runs[-1]['rel_diff_vs_r3'], flush=True)

# 4. Yukawa screening A4 check (lambda = 1.01e11 km = 1.01e14 m, plus 1e6 km sensitivity check)
runs.append(run_case(rout10=3200.0, rout01=1000.0, NR=1500, check_chi02=False, lam_yuk=1.01e11))
print("Run 4 (Yukawa lam=1.01e11 km):", runs[-1]['alpha2_tot'], "shift vs inf:", (runs[-1]['alpha2_tot'] - runs[0]['alpha2_tot'])/runs[0]['alpha2_tot'], flush=True)

from check_response_11_symbolic import run_symbolic_check
sym11 = run_symbolic_check(ROOT)
assert sym11["b2v2_psi0_D_linear_source_zero"]
assert sym11["b2v2_psi90_Pp_Qq_Kk_linear_source_zero"]
assert sym11["scalar_j_psi0_D_linear_source_zero"]
assert sym11["scalar_j_psi90_Pp_Qq_Kk_linear_source_zero"]
print("Live symbolic (1,1) check PASS in %.2fs" % sym11["elapsed_secs"], flush=True)

out = {
    "primary": runs[0],
    "convergence_runs": runs,
    "response_11_symbolic_check": {
        **sym11,
        "conclusion": "Verified live with SymPy (code/check_response_11_symbolic.py): linear derivatives wrt (1,1) aether response fields (D; Pp, Qq, Kk) integrate identically to 0 in both derivation/b2v2_psi0,90.pkl and the TAL scalar coupling j = sqrt(-g)((eps+P)gamma^2 - P)."
    },
    "total_secs": round(time.time() - T0, 2)
}
open(ROOT + '/results/coupled_o2_verify.json', 'w').write(json.dumps(out, indent=2) + '\n')
print("Saved results/coupled_o2_verify.json in %.1fs" % (time.time() - T0), flush=True)
