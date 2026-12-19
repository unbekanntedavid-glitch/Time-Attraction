"""Hartle-Thorne slow-rotation background to O(Omega^4), solved by radial ODE integration
(scipy DOP853, independent variable: log-enthalpy H inside, r outside), matched at the surface.
Equations: derivation/ht4_equations.pkl (derive_ht4.py) and their per-l reduction
derivation/ht4_reduced.pkl (reduce_ht4.py). Written for this study; no other TAL code used.
Units G = c = 1, km. Omega is the expansion parameter (km^-1)."""
import sys, pickle, time, os
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss, Legendre
HERE = __file__.rsplit('/', 1)[0]
sys.path.insert(0, HERE)
from eos_read2009 import PiecewisePolytrope, MSUN_KM, make_eos
ROOT = HERE.rsplit('/', 1)[0]
RT = 1e-12

# ---------------------------------------------------------------- TOV in H
class Star:
    def __init__(self, eos_name, Mtarget_msun=None, Hc=None):
        self.eos = make_eos(eos_name)
        Star.P_OUT = getattr(self.eos, 'P_OUT', Star.P_OUT_READ)
        self.name = eos_name
        if Hc is None:
            f = lambda H: self._tov(H)[0] - Mtarget_msun*MSUN_KM
            Hc = brentq(f, 0.05, 0.6, xtol=1e-14, rtol=1e-14)
        self.Hc = Hc
        self.M, self.R, self.segs = self._tov(Hc, keep=True)
        self.nuR = np.log(1-2*self.M/self.R)
        self.kinks = [Hk for Hk in self.eos.Hb if Hk < Hc]
        self.rk = [self.r_of_H(Hk) for Hk in self.kinks]

    def seg_bounds(self, Hc):
        b = [Hc] + [Hk for Hk in sorted(self.eos.Hb, reverse=True) if Hk < Hc] + [0.0]
        return [(b[i], b[i+1]) for i in range(len(b)-1)]

    # outermost crust piece (Gamma0 of Read Table II): H = q^P_OUT makes d^2eps/dH^2 dH/dq ~ q^1
    P_OUT_READ = 2.0/(1.0/(1.58425-1.0)-1.0)
    P_OUT = P_OUT_READ
    @staticmethod
    def var_of(H, outer):
        return H**(1.0/Star.P_OUT) if outer else H

    @staticmethod
    def dHdv(v, outer):
        return Star.P_OUT*v**(Star.P_OUT-1) if outer else 1.0

    def _tov(self, Hc, keep=False):
        eos = self.eos
        _, pc, ec, _, _ = eos.state(Hc)
        dH0 = 1e-9*Hc
        r0 = np.sqrt(3*dH0/(2*np.pi*(ec+3*pc)))
        y = np.array([r0, 4*np.pi/3*ec*r0**3])
        segs = []
        bounds = self.seg_bounds(Hc)
        for i, (Ha, Hb_) in enumerate(bounds):
            outer = (i == len(bounds)-1)
            Hs = Ha - dH0 if i == 0 else Ha
            def rhs(v, y, outer=outer):
                H = v**self.P_OUT if outer else v
                if H <= 0:
                    return np.zeros(2)
                _, p, e, _, _ = eos.state(H)
                r, m = y
                drdH = -r*(r-2*m)/(m+4*np.pi*r**3*p)
                return np.array([drdH, 4*np.pi*r**2*e*drdH])*self.dHdv(v, outer)
            sol = solve_ivp(rhs, (self.var_of(Hs, outer), self.var_of(Hb_, outer)), y, method='DOP853',
                            rtol=RT, atol=1e-30, dense_output=True)
            y = sol.y[:, -1]
            segs.append((Ha, Hb_, outer, sol.sol))
        return y[1], y[0], (segs if keep else None)

    def seg_index(self, H):
        for i, (Ha, Hb_, outer, s) in enumerate(self.segs):
            if Hb_ <= H <= Ha:
                return i
        raise ValueError(H)

    def rm_of_H(self, H):
        Ha, Hb_, outer, s = self.segs[self.seg_index(H)]
        return s(self.var_of(H, outer))

    def r_of_H(self, H):
        return self.rm_of_H(H)[0]

    def H_of_r(self, r):
        if r >= self.R:
            return 0.0
        return brentq(lambda H: self.r_of_H(H) - r, 0.0, self.Hc*(1-1e-9), xtol=1e-15, rtol=1e-15)

    def bg(self, H=None, r=None):
        """Background scalars at interior H or exterior r."""
        if H is not None and H > 0:
            rr, m = self.rm_of_H(H)
            _, p, e, E1, E2 = self.eos.state(H)
            return dict(r=rr, M=m, e0=e, P0=p, E1=E1, E2=E2, nu=self.nuR-2*H, H=H)
        rr = r if r is not None else self.R
        return dict(r=rr, M=self.M, e0=0.0, P0=0.0, E1=0.0, E2=0.0, nu=np.log(1-2*self.M/rr), H=0.0)

# ---------------------------------------------------------------- equations
EQ = pickle.load(open(ROOT+'/derivation/ht4_equations.pkl', 'rb'))
RED = pickle.load(open(ROOT+'/derivation/ht4_reduced.pkl', 'rb'))
r_, th_ = sp.symbols('r th', positive=True)
BGS = sp.symbols('nu M e0 P0 E1 E2')
CS = sp.symbols('C2 C4')
def jn(n):
    return [n+s for s in ['', '_r', '_rr', '_t', '_tt', '_rt']]
LOW = {2: ['w1', 'w1_r', 'w1_rr'],
       3: ['w1', 'w1_r', 'w1_rr'] + jn('h2') + jn('k2') + jn('m2'),
       4: ['w1', 'w1_r', 'w1_rr'] + jn('h2') + jn('k2') + jn('m2') + jn('w3')}
ARGS = [r_, th_] + list(BGS) + list(CS)
KEYS_EVEN = [('G', 0, 0), ('G', 1, 1), ('G', 1, 2), 'TL', ('R', 0, 0), ('R', 1, 1), 'RTR', ('R', 1, 2)]

def _expr(key, n):
    E = EQ['eqs']
    if key == 'TL':
        return E[('G', 2, 2)][n] - E[('G', 3, 3)][n]/sp.sin(th_)**2
    if key == 'RTR':
        return E[('R', 2, 2)][n] + E[('R', 3, 3)][n]/sp.sin(th_)**2
    return E[key][n]

_SRC = {}
def src_fun(n, key):
    """Lower-order part of the order-n equation (order-n unknowns set to zero), lambdified."""
    if (n, key) in _SRC:
        return _SRC[(n, key)]
    ex = _expr(key, n)
    own = {2: ['h2', 'k2', 'm2'], 3: ['w3'], 4: ['h4', 'k4', 'm4']}[n]
    z = {sp.Symbol(x): 0 for nm in own for x in jn(nm)}
    if n == 2:
        z.update({sp.Symbol(x): 0 for x in jn('w3')})
    ex = ex.xreplace(z)
    args = ARGS + [sp.Symbol(x) for x in LOW[n]]
    f = sp.lambdify(args, ex, 'numpy')
    _SRC[(n, key)] = f
    return f

_E2C = None
def e2coef_fun():
    """d(G_tt order 4)/dE2: multiplies the delta shells of d^2 eps/dH^2."""
    global _E2C
    if _E2C is None:
        ex = sp.diff(EQ['eqs'][('G', 0, 0)][4], BGS[5])
        _E2C = sp.lambdify(ARGS + [sp.Symbol(x) for x in LOW[4]], ex, 'numpy')
    return _E2C

_LC = {}
def lin_coefs(par, l, key):
    if (par, l, key) in _LC:
        return _LC[(par, l, key)]
    q = RED[(par, l)][key]
    if q is None or q == 0:
        _LC[(par, l, key)] = None
        return None
    js = [s for s in sorted(q.free_symbols, key=str) if str(s) in
          ('H', 'H_r', 'H_rr', 'K', 'K_r', 'K_rr', 'M_', 'M_r', 'M_rr', 'Wf', 'W_r', 'W_rr')]
    fs = {str(s): sp.lambdify([r_] + list(BGS), sp.diff(q, s), 'numpy') for s in js}
    _LC[(par, l, key)] = fs
    return fs

def coefs(par, l, key, b):
    fs = lin_coefs(par, l, key)
    if fs is None:
        return None
    a = [b['r'], b['nu'], b['M'], b['e0'], b['P0'], b['E1'], b['E2']]
    return {k: float(f(*a)) for k, f in fs.items()}

_LSF = {}
LSOLVED = pickle.load(open(ROOT + '/derivation/ht4_lsolved.pkl', 'rb'))
def lsolved_fun(l):
    """Exact symbolic solution of (G_rtheta, G_rr, TL) for h_l', (h_l+k_l)' -- see reduce_ht4_solved.py."""
    if l not in _LSF:
        syms = sp.symbols('r M e0 P0 H K S_rt S_rr S_tl')
        rp = sp.Symbol('r', positive=True)
        d = {}
        for key in ('H_r', 'V_r', 'M_'):
            ex = LSOLVED[l][key].xreplace({rp: syms[0]})
            ex = ex.xreplace({s_: sp.Symbol(str(s_)) for s_ in ex.free_symbols})
            d[key] = sp.lambdify(syms, ex, 'numpy')
        _LSF[l] = d
    return _LSF[l]

import os
SHELL_SCALE = float(os.environ.get('HT4_SHELL_SCALE', '1'))   # diagnostics only
SIGK = ['SH', 'SV']
def sig_terms(b, P, ls):
    """Source parts of h_l' and (h_l+k_l)' (exact symbolic solution with h = k = 0)."""
    out = {'SH': {}, 'SV': {}}
    for l in ls:
        if l == 0:
            out['SH'][l] = out['SV'][l] = 0.0; continue
        f = lsolved_fun(l)
        a = (b['r'], b['M'], b['e0'], b['P0'], 0.0, 0.0, P[('G', 1, 2)][l], P[('G', 1, 1)][l], P['TL'][l])
        out['SH'][l] = float(f['H_r'](*a)); out['SV'][l] = float(f['V_r'](*a))
    return out

# ---------------------------------------------------------------- angular machinery
NTH = 24
XG, WG = leggauss(NTH)        # mu nodes
TH = np.arccos(XG)
ST = np.sqrt(1-XG**2)
def leg(l, d=0):
    c = np.zeros(l+1); c[l] = 1
    P = Legendre(c)
    for _ in range(d):
        P = P.deriv()
    return P(XG)
ANG = {}
for l in range(0, 7):
    P, P1, P2, P3 = leg(l), leg(l, 1), leg(l, 2), leg(l, 3)
    ANG[l] = dict(P=P, Pt=-ST*P1, Ptt=ST**2*P2-XG*P1,
                  B=P1, Bt=-ST*P2, Btt=ST**2*P3-XG*P2)    # B: omega basis dP_l/dmu
def proj(S, kind, l):
    if kind == 'P':
        return (2*l+1)/2*np.sum(WG*S*ANG[l]['P'])
    if kind == 'Pt':
        if l == 0:
            return 0.0
        b = ANG[l]['Pt']; return np.sum(WG*S*b)/np.sum(WG*b*b)
    if kind == 'TL':
        if l < 2:
            return 0.0
        b = ST**2*leg(l, 2); return np.sum(WG*S*b)/np.sum(WG*b*b)
    if kind == 'tphi':
        return np.sum(WG*S*leg(l, 1))/np.sum(WG*ST**2*leg(l, 1)**2)
    raise ValueError(kind)
KIND = {('G', 0, 0): 'P', ('G', 1, 1): 'P', ('G', 1, 2): 'Pt', 'TL': 'TL', ('R', 0, 0): 'P', ('R', 1, 1): 'P',
        'RTR': 'P', ('R', 1, 2): 'Pt', ('G', 0, 3): 'tphi'}
LS_EVEN = {2: [0, 2], 4: [0, 2, 4]}
LS_ODD = {1: [1], 3: [1, 3]}

# ---------------------------------------------------------------- solution container
class Sol:
    """Piecewise solution of one order: per segment dense outputs of the state for all l;
    exterior dense output in r. Provides radial values and derivatives per l."""
    def __init__(self):
        self.int = []; self.ext = None; self.coef = {}

class HT4:
    def __init__(self, star, rmax_fac=300.0, verbose=True):
        self.s = star
        self.rmax = rmax_fac*star.R
        self.verbose = verbose
        self.sol = {}
        self.C = {2: 0.0, 4: 0.0}

    # ---- jets of lower orders at a point -----------------------------------------
    def lower_jets(self, n, pt):
        """Return dict of lower-order jets (arrays over theta) at point pt (dict with H or r)."""
        out = {}
        if n >= 2:
            w = self.radial(1, pt)    # {1: (w, w_r, w_rr)}
            out['w1'], out['w1_r'], out['w1_rr'] = w[1]
            for k in ('w1', 'w1_r', 'w1_rr'):
                out[k] = out[k]*np.ones(NTH)
        if n >= 3:
            rad = self.radial(2, pt)
            for f in ('h2', 'k2', 'm2'):
                v = {s: np.zeros(NTH) for s in jn(f)}
                for l, d in rad.items():
                    a = ANG[l]
                    v0, v1, v2 = d[f[0]]
                    v[f] += v0*a['P']; v[f+'_r'] += v1*a['P']; v[f+'_rr'] += v2*a['P']
                    v[f+'_t'] += v0*a['Pt']; v[f+'_tt'] += v0*a['Ptt']; v[f+'_rt'] += v1*a['Pt']
                out.update(v)
        if n >= 4:
            rad = self.radial(3, pt)
            v = {s: np.zeros(NTH) for s in jn('w3')}
            for l, (w0, w1, w2) in rad.items():
                a = ANG[l]
                v['w3'] += w0*a['B']; v['w3_r'] += w1*a['B']; v['w3_rr'] += w2*a['B']
                v['w3_t'] += w0*a['Bt']; v['w3_tt'] += w0*a['Btt']; v['w3_rt'] += w1*a['Bt']
            out.update(v)
        return out

    def sources(self, n, b, pt, keys):
        low = self.lower_jets(n, pt)
        args = [b['r'], TH, b['nu'], b['M'], b['e0'], b['P0'], b['E1'], b['E2'], self.C[2], self.C[4]] + \
               [low[x] for x in LOW[n]]
        out = {}
        for key in keys:
            S = src_fun(n, key)(*args)
            out[key] = np.broadcast_to(S, (NTH,)).astype(float)
        return out

    # ---- per-point linear solve: state derivatives -----------------------------
    def deriv_even(self, n, b, Y, S, with_second=False):
        """Y = [l=0: h, m] + [l>=2: h, k] ...; S: projected sources dict key->{l: val}.
        Returns dY/dr and per-l dict of (value, r-derivative, second derivative) for h, k, m."""
        dY = np.zeros_like(Y); info = {}
        for i, l in enumerate(LS_EVEN[n]):
            if l == 0:
                h, m = Y[2*i], Y[2*i+1]; k = 0.0
                c = coefs('even', 0, ('G', 0, 0), b)
                mr = -(c.get('H', 0)*h + c.get('M_', 0)*m + S[('G', 0, 0)][l])/c['M_r']
                c = coefs('even', 0, ('G', 1, 1), b)
                hr = -(c.get('H', 0)*h + c.get('M_', 0)*m + S[('G', 1, 1)][l])/c['H_r']
                dY[2*i], dY[2*i+1] = hr, mr
                kr = 0.0
            else:
                h, k = Y[2*i], Y[2*i+1]
                c = coefs('even', l, 'TL', b)
                m = -(c.get('H', 0)*h + c.get('K', 0)*k + S['TL'][l])/c['M_']
                f = lsolved_fun(l)
                a = (b['r'], b['M'], b['e0'], b['P0'], h, k, S[('G', 1, 2)][l], S[('G', 1, 1)][l], S['TL'][l])
                if 'SH' in S:     # source parts evaluated pointwise before tabulation (no cancellation)
                    a0 = (b['r'], b['M'], b['e0'], b['P0'], h, k, 0.0, 0.0, 0.0)
                    hr = float(f['H_r'](*a0)) + S['SH'][l]; kr = float(f['V_r'](*a0)) + S['SV'][l] - hr
                else:
                    hr = float(f['H_r'](*a)); kr = float(f['V_r'](*a)) - hr
                dY[2*i], dY[2*i+1] = hr, kr
                mr = None
            info[l] = dict(h=(h, hr, np.nan), k=(k, kr, np.nan), m=(m, (mr if l == 0 else np.nan), 0.0), resid=0.0)
            if False:
                unk = ['H_rr', 'K_rr', 'M_r'] if l > 0 else ['H_rr', 'M_r']
                rows, rr = [], []
                for key in [('R', 0, 0), ('R', 1, 1), 'RTR', ('R', 1, 2)]:
                    c = coefs('even', l, key, b)
                    if c is None:
                        continue
                    known = c.get('H', 0)*h + c.get('H_r', 0)*hr + c.get('K', 0)*k + c.get('K_r', 0)*kr + \
                        c.get('M_', 0)*m + S[key][l]
                    if l == 0:
                        known += 0.0
                    rows.append([c.get(u, 0) for u in unk]); rr.append(-known)
                A = np.array(rows); rr = np.array(rr)
                x, *_ = np.linalg.lstsq(A, rr, rcond=None)
                resid = np.max(np.abs(A @ x - rr))/(np.max(np.abs(rr))+1e-300)
                if l == 0:
                    hrr, mr2 = x; krr = 0.0
                else:
                    hrr, krr, mr2 = x
                if l == 0:
                    mr2 = mr
                info[l] = dict(h=(h, hr, hrr), k=(k, kr, krr), m=(m, mr2, 0.0), resid=resid)
        return dY, info

    def deriv_odd(self, n, b, Y, S):
        dY = np.zeros_like(Y); info = {}
        for i, l in enumerate(LS_ODD[n]):
            w, wr = Y[2*i], Y[2*i+1]
            c = coefs('odd', l, ('G', 0, 3), b)
            wrr = -(c.get('Wf', 0)*w + c.get('W_r', 0)*wr + S[('G', 0, 3)][l])/c['W_rr']
            dY[2*i], dY[2*i+1] = wr, wrr
            info[l] = (w, wr, wrr)
        return dY, info

    def proj_sources(self, n, b, pt, keys, ls, zero=False):
        if zero:
            return {k: {l: 0.0 for l in ls} for k in keys}
        tab = getattr(self, 'tab', {}).get(n)
        if tab is not None and not self._near_centre(pt):
            return self._tab_eval(tab, pt, keys, ls)
        real = [k for k in keys if k not in SIGK]
        S = self.sources(n, b, pt, real)
        P = {k: {l: proj(S[k], KIND[k], l) for l in ls} for k in real}
        if any(k in SIGK for k in keys):
            P.update(sig_terms(b, P, ls))
        return P

    # ---- Chebyshev tables of projected sources (speed); accuracy tested in build_table
    NCHEB_INT = int(os.environ.get("HT4_NCHEB", "40"))
    # the first segment's tables start at RFIT0*R: closer to the centre the start data of the
    # outward integration (r0 ~ 3e-4 km) carry a decaying non-regular admixture; there the tables
    # are extrapolated (a region of relative volume 1e-5).
    RFIT0 = float(os.environ.get("HT4_RFIT0", "0.02"))
    NCHEB_EXT = 80
    def _keys(self, n):
        return [('G', 0, 3)] if n % 2 else KEYS_EVEN + SIGK

    def _ls(self, n):
        return LS_ODD[n] if n % 2 else LS_EVEN[n]

    def _seg_x(self, i, H):
        Ha, Hb_, outer, _ = self.s.segs[i]
        if outer:
            return H**(1.0/self.s.P_OUT)
        return self.s.r_of_H(H)

    def build_table(self, n, test=True):
        from numpy.polynomial import chebyshev as C
        t0 = time.time()
        keys, ls = self._keys(n), self._ls(n)
        def vec(pt):
            b = self.s.bg(H=pt.get('H'), r=pt.get('r'))
            real = [k for k in keys if k not in SIGK]
            S = self.sources(n, b, pt, real)
            P = {k: {l: proj(S[k], KIND[k], l) for l in ls} for k in real}
            if n % 2 == 0:
                P.update(sig_terms(b, P, ls))
            return np.array([P[k][l] for k in keys for l in ls])
        segs = []
        for i, (Ha, Hb_, outer, _) in enumerate(self.s.segs):
            hi = self.s.H_of_r(self.RFIT0*self.s.R) if i == 0 else Ha*(1-1e-13)
            lo = Hb_*(1+1e-13)
            xa, xb = self._seg_x(i, hi), self._seg_x(i, lo)
            N = self.NCHEB_INT
            tk = np.cos(np.pi*np.arange(N+1)/N)
            xs = 0.5*(xa+xb) + 0.5*(xb-xa)*tk
            vals = []
            for x in xs:
                H = x**self.s.P_OUT if outer else self.s.H_of_r(x)
                H = min(max(H, lo), hi)
                vals.append(vec({'H': H})*(self.s.dHdv(x, True) if outer else 1.0))
            cf = C.chebfit(tk, np.array(vals), N)
            segs.append((xa, xb, cf))
        R, rmax = self.s.R, self.rmax
        N = self.NCHEB_EXT
        tk = np.cos(np.pi*np.arange(N+1)/N)
        ua, ub = R/rmax, 1.0
        us = 0.5*(ua+ub) + 0.5*(ub-ua)*tk
        vals = [vec({'r': R/u}) for u in us]
        cfe = C.chebfit(tk, np.array(vals), N)
        tab = dict(segs=segs, ext=(ua, ub, cfe), keys=keys, ls=ls)
        self._attach_near(tab)
        if test:
            errs = []
            rng = np.random.default_rng(1)
            for i, (Ha, Hb_, outer, _) in enumerate(self.s.segs):
                for f in rng.uniform(0.05, 0.95, 2):
                    H = Hb_ + f*(Ha-Hb_)
                    d = vec({'H': H}); t = self._tab_vec(tab, {'H': H})
                    if outer:
                        d = d*self.s.dHdv(self._seg_x(i, H), True)
                    errs.append(np.max(np.abs(d-t))/(np.max(np.abs(d))+1e-300))
            for f in rng.uniform(0.0, 1.0, 4):
                rr = R/(ua+f*(ub-ua))
                d = vec({'r': rr}); t = self._tab_vec(tab, {'r': rr})
                errs.append(np.max(np.abs(d-t))/(np.max(np.abs(d))+1e-300))
            tab['test_err'] = float(np.max(errs))
        self.tab = getattr(self, 'tab', {}); self.tab[n] = tab
        if self.verbose:
            print('table order', n, '%.1fs' % (time.time()-t0), 'max rel interp err', tab.get('test_err'), flush=True)
        return tab


    NEAR_DEG = 6
    def _attach_near(self, tab):
        """Below r_fit = RFIT0 R the Chebyshev tables are not evaluated (high-degree extrapolation amplified
        coefficient noise near the centre); instead a degree-NEAR_DEG polynomial in r, fitted to the table on
        [r_fit, 5 r_fit], is used."""
        from numpy.polynomial import chebyshev as C
        if self.s.segs[0][2]:
            return
        xa, xb, cf = tab['segs'][0]
        rf = min(xa, xb)
        rs = np.linspace(rf, 5*rf, 31)
        t = (2*rs-(xa+xb))/(xb-xa)
        vals = C.chebval(t, cf).T
        tab['near'] = (rf, np.polyfit(rs, vals, self.NEAR_DEG))

    def _tab_vec(self, tab, pt):
        from numpy.polynomial import chebyshev as C
        if pt.get('H', 0) > 0:
            H = pt['H']; i = self.s.seg_index(H)
            xa, xb, cf = tab['segs'][i]
            x = self.s.r_of_H(H) if tab.get('rvar') else self._seg_x(i, H)
            if i == 0 and 'near' in tab and x < tab['near'][0]:
                c = tab['near'][1]
                return np.array([np.polyval(c[:, j], x) for j in range(c.shape[1])])
        else:
            xa, xb, cf = tab['ext']
            x = self.s.R/(pt.get('r') or self.s.R)
        t = (2*x-(xa+xb))/(xb-xa)
        return C.chebval(t, cf)

    def _tab_eval(self, tab, pt, keys, ls):
        v = self._tab_vec(tab, pt)
        if pt.get('H', 0) > 0:
            i = self.s.seg_index(pt['H'])
            if self.s.segs[i][2]:
                q = max(self._seg_x(i, pt['H']), 1e-30)
                v = v/self.s.dHdv(q, True)
        nl = len(tab['ls'])
        out = {}
        for k in keys:
            j = tab['keys'].index(k)
            out[k] = {l: v[j*nl+tab['ls'].index(l)] for l in ls}
        return out

    def rhs_point(self, n, pt, Y, zero_src=False, with_second=False):
        b = self.s.bg(H=pt.get('H'), r=pt.get('r'))
        if n % 2 == 1:
            S = self.proj_sources(n, b, pt, [('G', 0, 3)], LS_ODD[n], zero_src) if n > 1 else \
                {('G', 0, 3): {1: float(self._o1_src(b))}}
            if zero_src and n == 1:
                S = {('G', 0, 3): {1: 0.0}}
            return self.deriv_odd(n, b, Y, S)
        keys = (KEYS_EVEN if with_second else [('G', 0, 0), ('G', 1, 1), ('G', 1, 2), 'TL']) + SIGK
        S = self.proj_sources(n, b, pt, keys, LS_EVEN[n], zero_src)
        return self.deriv_even(n, b, Y, S, with_second)

    def _o1_src(self, b):
        f = src_fun1()
        return f(b['r'], b['nu'], b['M'], b['e0'], b['P0'])

    # ---- integration --------------------------------------------------------------
    def integrate_interior(self, n, Y0, zero_src=False, jump=None, atol=None):
        if atol is None:
            _, Yt = self.integrate_interior(n, Y0, zero_src, jump, atol=1e-6)
            atol = 1e-15*max(np.max(np.abs(Yt)), 1e-300)
        s = self.s; segs = []; Y = np.array(Y0, float)
        for i, (Ha, Hb_, outer, tov) in enumerate(s.segs):
            Hs = self.H_start() if i == 0 else Ha
            def f(v, Y, outer=outer):
                H = v**s.P_OUT if outer else v
                if H <= 0:
                    H = 1e-300
                rr, m = s.rm_of_H(H)
                _, p, e, _, _ = s.eos.state(H)
                drdH = -rr*(rr-2*m)/(m+4*np.pi*rr**3*p)
                dY, _ = self.rhs_point(n, {'H': H}, Y, zero_src)
                return dY*drdH*s.dHdv(v, outer)
            sol = solve_ivp(f, (s.var_of(Hs, outer), s.var_of(Hb_, outer)), Y, method='DOP853',
                            rtol=(RT if atol < 1e-6*max(1.0, np.max(np.abs(Y))) else 1e-6), atol=atol, dense_output=True)
            if not sol.success:
                raise RuntimeError(sol.message)
            Y = sol.y[:, -1].copy()
            if jump is not None and Hb_ > 0:
                Y = Y + jump(Hb_, Y)
            segs.append((Ha, Hb_, outer, sol.sol))
        return segs, Y

    def integrate_exterior(self, n, Yend, zero_src=False, atol=None):
        if atol is None:
            _, Yt = self.integrate_exterior(n, Yend, zero_src, atol=1e-3)
            atol = 1e-12*max(np.max(np.abs(Yt)), 1e-300)
        def f(rr, Y):
            dY, _ = self.rhs_point(n, {'r': rr}, Y, zero_src)
            return dY
        sol = solve_ivp(f, (self.rmax, self.s.R), Yend, method='DOP853', rtol=(RT if atol < 1e-3 else 1e-6),
                        atol=atol, dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.sol, sol.y[:, -1]

    # ---- start data ------------------------------------------------------------------
    FAR = 40.0
    FIT0, FIT1 = 4.0, 30.0
    def far_start(self, n, Yd, i):
        """Decaying homogeneous data at rmax: start the asymptotic form at FAR*rmax and integrate inward,
        so the growing-mode admixture at r is suppressed by (r/(FAR*rmax))^(2l+1)."""
        r1 = self.FAR*self.rmax
        Y = np.array(Yd, float)
        l = (LS_ODD[n] if n % 2 else LS_EVEN[n])[i]
        if n % 2:
            Y[2*i+1] = -(l+2)/r1
        def f(rr, Y):
            dY, _ = self.rhs_point(n, {'r': rr}, Y, True)
            return dY
        sol = solve_ivp(f, (r1, self.rmax), Y, method='DOP853', rtol=1e-12, atol=1e-30)
        if not sol.success:
            raise RuntimeError(sol.message)
        y = sol.y[:, -1]
        return y/np.max(np.abs(y))

    def r0(self):
        return self.s.r_of_H(self.H_start())

    R_START = float(os.environ.get('HT4_RSTART', '2e-4'))   # start radius / R of the outward integrations
    def H_start(self):
        if not hasattr(self, '_Hst'):
            self._Hst = self.s.H_of_r(self.R_START*self.s.R)
        return self._Hst

    def solve_order(self, n):
        t0 = time.time()
        if n > 1:
            self.build_table(n)
        s = self.s; R = s.R; rmax = self.rmax
        ls = LS_ODD[n] if n % 2 else LS_EVEN[n]
        nst = 2*len(ls)
        r0 = self.r0()
        jump = self._delta_jump if n == 4 else None
        # particular
        segP, YP = self.integrate_interior(n, np.zeros(nst), jump=jump)
        extP, XP = self.integrate_exterior(n, np.zeros(nst))
        homs = []; decs = []
        for i, l in enumerate(ls):
            Y0 = np.zeros(nst)
            if n % 2:
                Y0[2*i], Y0[2*i+1] = 1.0, ((l-1)/r0 if l > 1 else 0.0)
                Yd = np.zeros(nst); Yd[2*i], Yd[2*i+1] = 1.0, -(l+2)/rmax
            elif l == 0:
                Y0 = None
                Yd = np.zeros(nst); Yd[2*i], Yd[2*i+1] = -1/(rmax-2*s.M), 1.0
            else:
                Y0[2*i], Y0[2*i+1] = 1.0, -1.0     # regular branch: h ~ r^2, h+k ~ r^4
                Yd = np.zeros(nst); Yd[2*i], Yd[2*i+1] = 1.0, 1.0
            if Y0 is not None:
                homs.append((i, self.integrate_interior(n, Y0, zero_src=True)))
            else:
                homs.append((i, None))
            if not (n % 2 == 0 and l == 0):
                Yd = self.far_start(n, Yd, i)
            decs.append((i, self.integrate_exterior(n, Yd, zero_src=True)))
        # matching: per l block (operators decouple in l)
        coef = {}
        for (i, hom), (_, dec) in zip(homs, decs):
            l = ls[i]
            sl = slice(2*i, 2*i+2)
            if hom is None:
                # l = 0 even: interior h0 + c (gauge shift), exterior part + D*dec
                # h: YP_h + c = XP_h + D*dec_h ; m: YP_m = XP_m + D*dec_m
                dh, dm = dec[1][2*i], dec[1][2*i+1]
                D = (YP[2*i+1]-XP[2*i+1])/dm
                c = XP[2*i] + D*dh - YP[2*i]
                coef[l] = ('l0', c, D)
            else:
                Yh = hom[1][sl]; Xd = dec[1][sl]
                A = np.array([[Yh[0], -Xd[0]], [Yh[1], -Xd[1]]])
                a, d = np.linalg.solve(A, XP[sl]-YP[sl])
                coef[l] = ('lin', a, d)
        S = Sol(); S.segP = segP; S.extP = extP; S.homs = homs; S.decs = decs; S.coef = coef; S.ls = ls
        self.sol[n] = S
        if n % 2 == 0 and 0 in coef:
            c = coef[0][1]
            if n == 2:
                self.C[2] = -c
            else:
                self.C[4] = self.C[4] - c
        if n % 2 == 0:
            self._rc = {}
            if n > 1:
                self.build_table(n)     # sources with the matched central-enthalpy constant
            self.build_dtab(n)
        if self.verbose:
            print('order', n, 'solved in %.1fs' % (time.time()-t0), {l: coef[l][1:] for l in coef}, flush=True)
        return S

    def build_dtab(self, n):
        """Second radial derivatives h_rr, k_rr and m_r (l >= 2) by Chebyshev differentiation of the
        ODE-derived first derivatives h_r, k_r and of m on each segment (smooth between EOS boundaries)
        and on the exterior (variable u = R/r)."""
        from numpy.polynomial import chebyshev as C
        ls = LS_EVEN[n]
        def raw(pt):
            Y = self._state(n, pt)
            _, info = self.rhs_point(n, pt, Y)
            return np.array([[info[l]['h'][1], info[l]['k'][1], info[l]['m'][0]] for l in ls]).ravel()
        segs = []
        for i, (Ha, Hb_, outer, _) in enumerate(self.s.segs):
            hi = self.s.H_of_r(self.RFIT0*self.s.R) if i == 0 else Ha*(1-1e-13)
            lo = Hb_*(1+1e-13)
            # all segments in the variable r (the outer variable v = H^(1/P_OUT) has dr/dv -> 0 at the
            # surface, which made d/dr = (d/dv)/(dr/dv) blow up there)
            xa, xb = self.s.r_of_H(hi), (self.s.r_of_H(lo) if lo > 0 else self.s.R)
            outer = False
            N = self.NCHEB_INT
            # Chebyshev points of the first kind (no end points: at the surface dr/dv = 0 in the outer variable)
            tk = np.cos(np.pi*(np.arange(N+1)+0.5)/(N+1))
            xs = 0.5*(xa+xb) + 0.5*(xb-xa)*tk
            vals = []; drdx = []
            for x in xs:
                H = self.s.H_of_r(x)
                H = min(max(H, lo if lo > 0 else 1e-300), hi)
                vals.append(raw({'H': H}))
                if outer:
                    rr, m = self.s.rm_of_H(H); _, p, e, _, _ = self.s.eos.state(H)
                    drdH = -rr*(rr-2*m)/(m+4*np.pi*rr**3*p)
                    drdx.append(drdH*self.s.dHdv(x, True))
                else:
                    drdx.append(1.0)
            cf = C.chebfit(tk, np.array(vals), N)
            dcf = C.chebder(cf)*2.0/(xb-xa)        # d/dx
            dv = C.chebval(tk, dcf).T/np.array(drdx)[:, None]   # d/dr at nodes
            segs.append((xa, xb, C.chebfit(tk, dv, N)))
        R, rmax = self.s.R, self.rmax
        N = self.NCHEB_EXT
        tk = np.cos(np.pi*np.arange(N+1)/N)
        ua, ub = R/rmax, 1.0
        us = 0.5*(ua+ub) + 0.5*(ub-ua)*tk
        vals = np.array([raw({'r': R/u}) for u in us])
        cf = C.chebfit(tk, vals, N)
        dcf = C.chebder(cf)*2.0/(ub-ua)
        dv = C.chebval(tk, dcf).T*(-(us**2)/R)[:, None]    # du/dr = -u^2/R
        self.dtab = getattr(self, 'dtab', {})
        self.dtab[n] = dict(segs=segs, ext=(ua, ub, C.chebfit(tk, dv, N)), ls=ls, rvar=True)
        self._attach_near(self.dtab[n])

    def _state(self, n, pt):
        """Matched state vector (all l of order n) at a point."""
        S = self.sol[n]; s = self.s
        if pt.get('H', 0) > 0:
            H = pt['H']; i = s.seg_index(H); Ha, Hb_, outer, _ = s.segs[i]
            v = s.var_of(H, outer)
            Y = S.segP[i][3](v).copy()
            for j, hom in S.homs:
                l = S.ls[j]
                if hom is not None:
                    Y += S.coef[l][1]*hom[0][i][3](v)
                else:
                    Y[2*j] += S.coef[l][1]
            return Y
        rr = pt.get('r', s.R) or s.R
        Y = S.extP(rr).copy()
        for (j, dec) in S.decs:
            l = S.ls[j]
            Y += S.coef[l][2]*dec[0](rr)
        return Y

    def _near_centre(self, pt):
        """Points inside r_fit = RFIT0 R: tables are not used there (no extrapolation); sources are evaluated
        directly and second radial derivatives by a 5-point stencil of the ODE first derivatives."""
        H = pt.get('H', 0)
        return H > 0 and self.s.seg_index(H) == 0 and not self.s.segs[0][2] and self.s.r_of_H(H) < self.RFIT0*self.s.R

    def _d2_near(self, n, rr):
        d = 0.1*rr
        out = []
        for k in (0, 1, 2, 3, 4):      # forward stencil (points below r0 do not exist)
            Hq = self.s.H_of_r(rr + k*d)
            _, info = self.rhs_point(n, {'H': Hq}, self._state(n, {'H': Hq}))
            out.append(info)
        res = {}
        for l in out[0]:
            f = lambda key, j: [o[l][key][j] for o in out]
            def st(v):
                return (-25*v[0] + 48*v[1] - 36*v[2] + 16*v[3] - 3*v[4])/(12*d)
            res[l] = (st(f('h', 1)), st(f('k', 1)), (st(f('m', 0)) if l > 0 else None))
        return res

    def radial(self, n, pt):
        """Per-l radial values and derivatives at a point (matched solution of order n)."""
        key = (n, pt.get('H', None), pt.get('r', None))
        cache = getattr(self, '_rc', None)
        if cache is None:
            self._rc = cache = {}
        if key in cache:
            return cache[key]
        Y = self._state(n, pt)
        _, info = self.rhs_point(n, pt, Y)
        if n % 2 == 0 and self._near_centre(pt):
            dd = self._d2_near(n, self.s.r_of_H(pt['H']))
            for l, (hrr, krr, mr) in dd.items():
                d = info[l]
                info[l] = dict(h=(d['h'][0], d['h'][1], hrr), k=(d['k'][0], d['k'][1], krr),
                               m=(d['m'][0], (d['m'][1] if l == 0 else mr), 0.0), resid=0.0)
        elif n % 2 == 0:
            dt = self.dtab[n]
            v = self._tab_vec(dt, pt)
            nl = len(dt['ls'])
            for j, l in enumerate(dt['ls']):
                hrr, krr, mr = v[3*j], v[3*j+1], v[3*j+2]
                d = info[l]
                info[l] = dict(h=(d['h'][0], d['h'][1], hrr), k=(d['k'][0], d['k'][1], krr),
                               m=(d['m'][0], (d['m'][1] if l == 0 else mr), 0.0), resid=0.0)
        if len(cache) > 200000:
            cache.clear()
        cache[key] = info
        return info

    # ---- delta shells at EOS boundaries (order 4, l = 0): jump of m0 ------------------
    def _delta_jump(self, Hk, Y):
        s = self.s
        jumps = dict(s.eos.E1_jumps())
        dE1 = jumps.get(Hk)
        if dE1 is None:
            for kk, vv in jumps.items():
                if abs(kk-Hk) < 1e-14:
                    dE1 = vv
        b = s.bg(H=Hk*(1+1e-12))
        low = self.lower_jets(4, {'H': Hk*(1+1e-12)})
        args = [b['r'], TH, b['nu'], b['M'], b['e0'], b['P0'], b['E1'], b['E2'], self.C[2], self.C[4]] + \
               [low[x] for x in LOW[4]]
        cE2 = np.broadcast_to(e2coef_fun()(*args), (NTH,))
        # E2 = d E1/dH contains dE1 delta(H - Hk), dE1 = E1(H>Hk) - E1(H<Hk), and
        # delta(H0(r) - Hk) = delta(r - rk)/|dH0/dr|.  Integrating G_tt: c_Mr m0' + cE2 E2 + ... = 0
        # across the shell gives [m0](outer - inner) = -(proj0 cE2) dE1 / |dH0/dr| / c_Mr.
        rr, m = b['r'], b['M']
        dHdr = -(m+4*np.pi*rr**3*b['P0'])/(rr*(rr-2*m))
        c = coefs('even', 0, ('G', 0, 0), b)
        p0 = proj(cE2, 'P', 0)
        jump_m = -p0*dE1/abs(dHdr)/c['M_r']*SHELL_SCALE
        out = np.zeros_like(Y); out[1] = jump_m
        self.shell_log = getattr(self, 'shell_log', []) + [(Hk, rr, jump_m)]
        return out

    # ---- observables ----------------------------------------------------------------
    def J_of(self, n, l=1, rs=None):
        """J in omega_l -> 2 J / r^3: fit r^3 omega_l / 2 = J + a/r + b/r^2 (+ c/r^3) on 12 radii in
        [0.2, 0.8] rmax; returns (J, |difference between the two fits|)."""
        rs = rs if rs is not None else self.s.R*np.linspace(self.FIT0, self.FIT1, 16)
        idx = self.sol[n].ls.index(l)
        vals = np.array([self._state(n, {'r': rr})[2*idx]*rr**3/2 for rr in rs])
        out = []
        for k in (3, 4):
            A = np.vstack([rs**(-j) for j in range(k)]).T
            c, *_ = np.linalg.lstsq(A, vals, rcond=None)
            out.append(c[0])
        return out[1], abs(out[1]-out[0])

    def mass_of(self, n, rs=None):
        """Monopole mass shift: m_0 -> M_n + a/r^3 + b/r^4 (+ c/r^5) at large r (fit)."""
        rs = rs if rs is not None else self.s.R*np.linspace(self.FIT0, self.FIT1, 16)
        vals = np.array([self._state(n, {'r': rr})[1] for rr in rs])
        out = []
        for k in (2, 3):
            A = np.vstack([np.ones_like(rs)] + [rs**(-3.0-j) for j in range(k)]).T
            c, *_ = np.linalg.lstsq(A, vals, rcond=None)
            out.append(c[0])
        return out[1], abs(out[1]-out[0])

_S1 = None
def src_fun1():
    global _S1
    if _S1 is None:
        ex = EQ['eqs'][('G', 0, 3)][1]
        z = {sp.Symbol(x): 0 for x in ['w1', 'w1_r', 'w1_rr']}
        ex = sp.simplify(ex.xreplace(z)/sp.sin(th_)**2)
        assert th_ not in ex.free_symbols
        _S1 = sp.lambdify([r_, BGS[0], BGS[1], BGS[2], BGS[3]], ex, 'numpy')
    return _S1

if __name__ == '__main__':
    eos = sys.argv[1] if len(sys.argv) > 1 else 'SLy'
    Mt = float(sys.argv[2]) if len(sys.argv) > 2 else 1.4
    t0 = time.time()
    st = Star(eos, Mt)
    print('TOV', eos, Mt, 'Hc', st.Hc, 'R', st.R, 'M', st.M, 'C', st.M/st.R, 'kinks r', st.rk, '%.1fs' % (time.time()-t0))
    ht = HT4(st)
    ht.solve_order(1)
    J1, _ = ht.J_of(1)
    print('I = J1 =', J1, 'km^3', ' Ibar=I/M^3', J1/st.M**3, flush=True)
    ht.solve_order(2)
    M2, _ = ht.mass_of(2)
    print('M2 (mass shift per Omega^2) =', M2, ' C2 =', ht.C[2], flush=True)
    ht.solve_order(3)
    J3, v = ht.J_of(3)
    print('J3 =', J3, v, ' -J3/I =', -J3/J1, flush=True)
    ht.solve_order(4)
    M4, v = ht.mass_of(4)
    print('M4 =', M4, v, ' C4 =', ht.C[4], 'shells', getattr(ht, 'shell_log', None), '%.1fs' % (time.time()-t0), flush=True)
    pickle.dump(dict(I=J1, M2=M2, J3=J3, M4=M4), open(ROOT+'/results/ht4_%s_%s.pkl' % (eos, Mt), 'wb'))
